module linear_solver_mod
  use grid_types
  use advec_diff_solver_mod
  use geometry_mod
  use simulation_utils
  use parameters, only: dp, nx, ny, npts, xmin, xmax, ymin, ymax, vco, ylength, ymid, tupi, kc, kw, scc
  implicit none
  private
  public :: LinearSolver, jmp_func

  type :: LinearSolver
    ! Solver parameters
    integer :: max_iter
    integer :: restart_m ! Restart parameter (Krylov subspace size)
    real(dp) :: tol
    
    ! Storage for GMRES (Krylov subspace vectors)
    ! v: Basis vectors (n_dof, restart_m+1)
    ! h: Hessenberg matrix (restart_m+1, restart_m)
    real(dp), allocatable :: v(:,:) 
    real(dp), allocatable :: h(:,:) 
    
    ! Auxiliary vectors
    real(dp), allocatable :: c(:), s(:), g(:), y(:)
    
    ! Workspace buffers to avoid repeated allocations
    real(dp), allocatable :: f_grid(:,:), u_grid(:,:)
    real(dp), allocatable :: bc_n(:), bc_s(:), mask_real(:,:)
    real(dp), allocatable :: vx_tmp(:,:), vy_tmp(:,:)
    real(dp), allocatable :: Cxcoef_local(:,:), Cxcoefo(:,:)
    real(dp), allocatable :: eulerian_field(:,:)  ! External field for multigrid solver
    real(dp), allocatable :: u_prev(:,:)  ! Frozen previous step solution (for BDF1 u^n/dt term)
    real(dp) :: dt_step  ! Time step for current solve (frozen during GMRES)
    real(dp), allocatable :: h_zero_work(:)  ! Workspace for caching H(0) during a GMRES solve

  contains
    procedure :: init => init_solver
    procedure :: clean => clean_solver
    procedure :: solve => gmres_solve_restart
    procedure :: matvec => matrix_vector_product
    procedure :: compute_H => compute_H_impl
    procedure :: update_history => update_solver_history
    procedure :: set_u_prev => set_previous_step_solution
  end type LinearSolver

contains

  subroutine init_solver(self, max_iter, restart_m, tol, n_dof)
    class(LinearSolver), intent(inout) :: self
    integer, intent(in) :: max_iter, restart_m, n_dof
    real(dp), intent(in) :: tol
    
    self%max_iter = max_iter
    self%restart_m = restart_m
    self%tol = tol
    
    allocate(self%v(n_dof, restart_m + 1))
    allocate(self%h(restart_m + 1, restart_m))
    allocate(self%c(restart_m))
    allocate(self%s(restart_m))
    allocate(self%g(restart_m + 1))
    allocate(self%y(restart_m))
    
    self%v = 0.0_dp
    self%h = 0.0_dp
    self%c = 0.0_dp
    self%s = 0.0_dp
    self%g = 0.0_dp
    self%y = 0.0_dp
    
    ! Allocate workspace buffers
    ! Grid dimensions from parameters module
    allocate(self%f_grid(nx, ny))
    allocate(self%u_grid(nx, ny))
    allocate(self%bc_n(nx))
    allocate(self%bc_s(nx))
    allocate(self%mask_real(nx, ny))
    allocate(self%vx_tmp(nx+1, ny))
    allocate(self%vy_tmp(nx, ny+1))
    allocate(self%Cxcoef_local(npts, 6))
    allocate(self%Cxcoefo(npts, 6))
    allocate(self%eulerian_field(nx, ny))
    allocate(self%u_prev(nx, ny))
    allocate(self%h_zero_work(n_dof))

    self%f_grid = 0.0_dp
    self%u_grid = 0.0_dp
    self%mask_real = 0.0_dp
    self%vx_tmp = 0.0_dp
    self%vy_tmp = 0.0_dp
    self%Cxcoef_local = 0.0_dp
    self%Cxcoefo = 0.0_dp
    self%eulerian_field = 0.0_dp
    self%u_prev = 0.0_dp
    self%h_zero_work = 0.0_dp
    self%dt_step = 1.0_dp  ! Default, will be set by caller
  end subroutine init_solver

  subroutine clean_solver(self)
    class(LinearSolver), intent(inout) :: self
    if (allocated(self%v)) deallocate(self%v)
    if (allocated(self%h)) deallocate(self%h)
    if (allocated(self%c)) deallocate(self%c)
    if (allocated(self%s)) deallocate(self%s)
    if (allocated(self%g)) deallocate(self%g)
    if (allocated(self%y)) deallocate(self%y)
    
    ! Deallocate workspace buffers
    if (allocated(self%f_grid)) deallocate(self%f_grid)
    if (allocated(self%u_grid)) deallocate(self%u_grid)
    if (allocated(self%bc_n)) deallocate(self%bc_n)
    if (allocated(self%bc_s)) deallocate(self%bc_s)
    if (allocated(self%mask_real)) deallocate(self%mask_real)
    if (allocated(self%vx_tmp)) deallocate(self%vx_tmp)
    if (allocated(self%vy_tmp)) deallocate(self%vy_tmp)
    if (allocated(self%Cxcoef_local)) deallocate(self%Cxcoef_local)
    if (allocated(self%Cxcoefo)) deallocate(self%Cxcoefo)
    if (allocated(self%eulerian_field)) deallocate(self%eulerian_field)
    if (allocated(self%u_prev)) deallocate(self%u_prev)
    if (allocated(self%h_zero_work)) deallocate(self%h_zero_work)
  end subroutine clean_solver

  ! Restarted GMRES solver
  ! Solves Ax = b where A is the matrix-free operator
  subroutine gmres_solve_restart(self, lag_grid, eul_grid, rhs, solution, kappa, dt, time, isel, first_step, iside_interp, fjmp_in, pde_velocity_zero, steady_state, linear_only)
    class(LinearSolver), intent(inout) :: self
    type(LagrangianGrid), intent(inout) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    real(dp), intent(in) :: rhs(:)
    real(dp), intent(inout) :: solution(:)
    real(dp), intent(in) :: kappa, dt, time
    integer, intent(in) :: isel
    logical, intent(in) :: first_step
    integer, intent(in) :: iside_interp  ! +1=inside, -1=outside
    real(dp), intent(in), optional :: fjmp_in(:)
    logical, intent(in), optional :: pde_velocity_zero
    logical, intent(in), optional :: steady_state
    logical, intent(in), optional :: linear_only
    
    integer :: i, j, k, n, iter, m, total_inner_iters
    real(dp) :: beta, beta_0, w_norm, temp, resid, resid_rel
    real(dp), allocatable :: w(:)
    
    n = size(rhs)
    allocate(w(n))

    ! Compute H(0) once at the start of this GMRES solve.
    ! H(0) is constant throughout the solve because all inputs other than
    ! the Krylov vector p are frozen (geometry, time, dt, boundary conditions, etc.)
    block
      real(dp), allocatable :: zero_vec(:)
      allocate(zero_vec(n))
      zero_vec = 0.0_dp
      call self%compute_H(lag_grid, eul_grid, zero_vec, self%h_zero_work, &
           kappa, dt, time, isel, first_step, iside_interp, fjmp_in, &
           pde_velocity_zero, steady_state)
      deallocate(zero_vec)
    end block

    solution = 0.0_dp ! Initial guess
    m = 0
    total_inner_iters = 0
    beta_0 = -1.0_dp  ! Sentinel: set on first restart
    ! Outer loop for restarts
    do iter = 1, self%max_iter
        
        ! r0 = b - Ax0
        call self%matvec(lag_grid, eul_grid, solution, w, kappa, dt, time, isel, first_step, iside_interp, fjmp_in, pde_velocity_zero, steady_state, .false.)
        w = rhs - w
        
        beta = norm2(w)
        resid = beta

        ! Capture initial residual norm on first restart for relative tolerance
        if (beta_0 < 0.0_dp) then
            beta_0 = beta
            if (beta_0 < 1.0e-300_dp) beta_0 = 1.0_dp  ! Guard against zero RHS
        endif
        resid_rel = resid / beta_0
        
        if (resid_rel < self%tol) then
            print *, "GMRES converged at start of restart ", iter, " (rel resid=", resid_rel, ")"
            exit
        endif
        
        self%v(:, 1) = w / beta
        self%g = 0.0_dp
        self%g(1) = beta
        
        ! Inner Arnoldi loop
        m = self%restart_m
        do j = 1, m
            ! w = A * v_j
            call self%matvec(lag_grid, eul_grid, self%v(:, j), w, kappa, dt, time, isel, first_step, iside_interp, fjmp_in, pde_velocity_zero, steady_state, linear_only=.true.)
            
            ! Arnoldi Process (Modified Gram-Schmidt)
            do i = 1, j
                self%h(i, j) = dot_product(self%v(:, i), w)
                w = w - self%h(i, j) * self%v(:, i)
            end do
            
            self%h(j+1, j) = norm2(w)
            
            if (self%h(j+1, j) > 1.0e-14_dp) then
                self%v(:, j+1) = w / self%h(j+1, j)
            else
                ! Breakdown, but we can still solve
                ! self%h(j+1, j) = 0.0_dp ! Already close to 0
            endif
            
            ! Apply Givens Rotations
            do i = 1, j-1
                temp = self%c(i)*self%h(i, j) + self%s(i)*self%h(i+1, j)
                self%h(i+1, j) = -self%s(i)*self%h(i, j) + self%c(i)*self%h(i+1, j)
                self%h(i, j) = temp
            end do
            
            ! Compute new rotation
            beta = sqrt(self%h(j, j)**2 + self%h(j+1, j)**2)
            if (beta < 1.0e-20_dp) then
                 self%c(j) = 1.0_dp
                 self%s(j) = 0.0_dp
            else
                 self%c(j) = self%h(j, j) / beta
                 self%s(j) = self%h(j+1, j) / beta
            endif
            
            self%h(j, j) = beta
            self%h(j+1, j) = 0.0_dp
            
            ! Update residual vector g
            self%g(j+1) = -self%s(j) * self%g(j)
            self%g(j) = self%c(j) * self%g(j)
            
            resid = abs(self%g(j+1))
            resid_rel = resid / beta_0
            ! print *, "Iter:", (iter-1)*self%restart_m + j, " Rel Resid:", resid_rel
            
            ! Check convergence (relative tolerance)
            if (resid_rel < self%tol) then
                m = j
                goto 222 ! Break inner loop
            endif
        end do
        
222     continue

        ! Solve upper triangular system Hy = g
        k = m
        self%y(k) = self%g(k) / self%h(k, k)
        do i = k-1, 1, -1
            self%y(i) = (self%g(i) - dot_product(self%h(i, i+1:k), self%y(i+1:k))) / self%h(i, i)
        end do
        
        ! Update solution: x = x + V_k * y
        do i = 1, k
            solution = solution + self%y(i) * self%v(:, i)
        end do

        total_inner_iters = (iter-1)*self%restart_m + k
        
        if (resid_rel < self%tol) exit
        
    end do
    
    ! Check if converged
    if (resid_rel >= self%tol) then
        print *, '***********************************************************'
        print *, 'WARNING: GMRES did not converge to tolerance'
        print *, '  Target tolerance (relative): ', self%tol
        print *, '  Initial residual:            ', beta_0
        print *, '  Final absolute residual:     ', resid
        print *, '  Final relative residual:     ', resid_rel
        print *, '  Iterations used:             ', self%max_iter * self%restart_m
        print *, '***********************************************************'
    else
        print *, 'GMRES converged. Rel resid: ', resid_rel, ' Abs resid: ', resid, ' iterations: ', total_inner_iters
    endif
    
    deallocate(w)

  end subroutine gmres_solve_restart

  ! Compute H(psi): The full affine operator
  ! H(psi) = A_linear(psi) + constant_term
  subroutine compute_H_impl(self, lag_grid, eul_grid, psi, h_out, kappa, dt, time, isel, first_step, iside_interp, fjmp_in, pde_velocity_zero, steady_state, u_at_interface_in, u_at_interface_out)
    class(LinearSolver), intent(inout) :: self
    type(LagrangianGrid), intent(inout) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    real(dp), intent(in) :: psi(:) 
    real(dp), intent(out) :: h_out(:)
    real(dp), intent(in) :: kappa, dt, time
    integer, intent(in) :: isel
    logical, intent(in) :: first_step
    integer, intent(in) :: iside_interp
    real(dp), intent(in) :: fjmp_in(:)
    logical, intent(in), optional :: pde_velocity_zero
    logical, intent(in), optional :: steady_state
    ! Optional output: one-sided field values at interface (for coupling optimization)
    real(dp), intent(out), optional :: u_at_interface_in(:)   ! Interior-side values (iside=+1)
    real(dp), intent(out), optional :: u_at_interface_out(:)  ! Exterior-side values (iside=-1)

    
    integer :: iter_cpp, i, j
    integer :: nx_local, ny_local
    real(dp) :: avec(6), tp1, tp2, kappa_solve
    real(dp) :: jmp_coef, coef_u, coef_grad
    real(dp) :: val_in, val_out  ! Store one-sided values temporarily

    nx_local = eul_grid%nx_grid
    ny_local = eul_grid%ny_grid
    
    ! 0. CRITICAL: Recompute correction coefficients for this psi value
    !    This is the key step that makes the matrix-free matvec work correctly.
    !    Without this, the PDE solution doesn't depend on psi, so A*p ≈ 0.5*p.
    
    ! DEBUG MODE (commented out - testing Option 3):
    ! Analytical correction: crc(i,j) = u_in(x,y) - u_out(x,y) = [u] at irregular points
!    block
!        integer :: ii, jj
!        real(dp) :: xx, yy, u_in_val, u_out_val
!        eul_grid%crc = 0.0_dp
!        do jj = 1, ny_local
!            yy = eul_grid%y_min + (real(jj, dp) - 0.5_dp) * eul_grid%dy
!            do ii = 1, nx_local
!                xx = eul_grid%x_min + (real(ii, dp) - 0.5_dp) * eul_grid%dx
!                if (eul_grid%id(ii, jj) == 1 .or. eul_grid%id(ii, jj) == -1) then
!                    u_in_val = cos(tupi * xx) * sin(tupi * yy)  ! get_u_exact
!                    u_out_val = cos(tupi * xx) * sin(yy)         ! get_u_out
!                    eul_grid%crc(ii, jj) = u_in_val - u_out_val
!                endif
!            enddo
!        enddo
!    end block
    
    ! NORMAL MODE: Use getCorrection to compute correction coefficients
!    if (present(fjmp_in)) then
        call getCorrection(lag_grid, lag_grid%phi, psi, fjmp_in, dt, time, &
                          self%Cxcoef_local, self%Cxcoefo, kappa, pde_velocity_zero, steady_state)
!    else
!        call getCorrection(lag_grid, lag_grid%phi, psi, self%fjmp, dt, time, &
!                          self%Cxcoef_local, self%Cxcoefo, kappa, pde_velocity_zero, steady_state)
!    endif
    call apply_full_correction(lag_grid, eul_grid, self%Cxcoef_local, &
                              self%Cxcoefo, iside_interp, steady_state, dt)
    
    ! 1. Set source from external Eulerian field + u_prev/dt for time-dependent
    !    u_prev is FROZEN during all GMRES iterations within a time step
    if (allocated(self%u_prev) .and. self%dt_step > 0.0_dp .and. .not. steady_state) then
    !if (allocated(self%u_prev) .and. self%dt_step > 0.0_dp) then
        self%f_grid = self%eulerian_field + self%u_prev / self%dt_step
    else
        self%f_grid = self%eulerian_field
    endif
    
    ! 2. Apply freshly cleared correction to f_grid (RHS)
    !    This accounts for points that changed status due to interface movement
    if (allocated(self%Cxcoefo)) then
        call apply_fresh_cleared_correction(lag_grid, eul_grid, self%Cxcoefo, self%f_grid, &
                                           iside_interp, steady_state, dt)
    endif
    
    eul_grid%u = 0.0_dp ! initial guess for u
    
    ! 2. Solve Eulerian PDE: -Δu + v\cdot \nabla u = f_eulerian + corrections
    self%u_grid = 0.0_dp
    ! NOTE: bc_n and bc_s should be set by the caller (test program) - do not reset here
    ! self%bc_n = 0.0_dp
    ! self%bc_s = 0.0_dp
    ! C++ interface expects a 0/1 mask (1 = interior), so convert idf (+/-1) accordingly.
    self%mask_real = 0.5_dp * (real(eul_grid%idf(1:nx_local, 1:ny_local), dp) + 1.0_dp)
    
    if (present(pde_velocity_zero) .and. pde_velocity_zero) then
        self%vx_tmp = 0.0_dp
        self%vy_tmp = 0.0_dp
    else ! velocity field on face center of edges
        do j = 1, ny_local
            do i = 1, nx_local+1
                call velocityFCN(self%vx_tmp(i,j), eul_grid%x_min + (real(i,dp)-1.0_dp)*eul_grid%dx, &
                                 eul_grid%y_min + (real(j,dp)-0.5_dp)*eul_grid%dy, time, 0, vco, ylength, ymid)
            enddo
        enddo
        do j = 1, ny_local+1
            do i = 1, nx_local
                call velocityFCN(self%vy_tmp(i,j), eul_grid%x_min + (real(i,dp)-0.5_dp)*eul_grid%dx, &
                                 eul_grid%y_min + (real(j,dp)-1.0_dp)*eul_grid%dy, time, 1, vco, ylength, ymid)
            enddo
        enddo
    endif
    
    ! 3. Solve advection-diffusion equation with correction terms
    if (present(steady_state) .and. (.not.steady_state)) then
        kappa_solve = 1.0_dp/dt
    else
        kappa_solve = kappa
    endif
    call solve_advec_diff(xmin, ymin, xmax, ymax, nx_local, ny_local, &
                          self%vx_tmp, self%vy_tmp, &
                          kappa_solve, self%f_grid, self%bc_n, self%bc_s, &
                          self%mask_real, eul_grid%crc, &
                          self%u_grid, iter_cpp)
    
    ! 5. Interpolate Eulerian solution to Lagrangian grid for averaged jump in value and normal gradient
    eul_grid%u(1:nx_local, 1:ny_local) = self%u_grid 
    
    do i = 1, npts
        call valatIBpt(avec, i, self%Cxcoef_local, lag_grid, eul_grid, eul_grid%u, 1)
        val_in = avec(1)
        tp1 = avec(1)
        tp2 = lag_grid%normal(i,1)*avec(2) + lag_grid%normal(i,2)*avec(3)
        
        call valatIBpt(avec, i, self%Cxcoef_local, lag_grid, eul_grid, eul_grid%u, -1)
        val_out = avec(1)
        tp1 = tp1 + avec(1)
        tp2 = tp2 + lag_grid%normal(i,1)*avec(2) + lag_grid%normal(i,2)*avec(3)
        
        ! Save one-sided values if requested
        if (present(u_at_interface_in)) u_at_interface_in(i) = val_in
        if (present(u_at_interface_out)) u_at_interface_out(i) = val_out
        
        ! Compute jmp coefficient (active pump term)
        jmp_coef = jmp_func(scc(i), time)
        
        ! Apply Robin BC coefficients based on domain
        ! Interior (iside_interp=1):  LHS = -(kc + max(jmp,0))*u - dif*(n·∇u)
        ! Exterior (iside_interp=-1): LHS = (kc - min(jmp,0))*u - dif*(n·∇u)
        ! dif = 1.0 (diffusion coefficient)
        if (iside_interp == 1) then
            ! Interior: coef_u = -(kc + max(jmp,0)), coef_grad = -1.0
            coef_u = -(kc + max(jmp_coef, 0.0_dp))
            coef_grad = -1.0_dp
            h_out(i) = coef_u * (0.5_dp * tp1) + coef_grad * (0.5_dp * tp2) - 0.5_dp*psi(i) - lag_grid%rhs(i) 
            ! DEBUG: Print for first interface point
            !if (i == 1) then
            !    print *, "DEBUG INTERIOR i=1: tp1=", tp1, "tp2=", tp2
            !    print *, "  coef_u=", coef_u, "psi=", psi(i), "rhs=", lag_grid%rhs(i)
            !    print *, "  h_out=", h_out(i)
            !endif
        else
            ! Exterior: coef_u = (kc - min(jmp,0)), coef_grad = -1.0
            coef_u = (kc - min(jmp_coef, 0.0_dp))
            coef_grad = -1.0_dp
            h_out(i) = coef_u * (0.5_dp * tp1) + coef_grad * (0.5_dp * tp2) + 0.5_dp*psi(i) - lag_grid%rhs(i)
            ! DEBUG: Print for first interface point
            !if (i == 1) then
            !    print *, "DEBUG EXTERIOR i=1: tp1=", tp1, "tp2=", tp2
            !    print *, "  coef_u=", coef_u, "psi=", psi(i), "rhs=", lag_grid%rhs(i)
            !    print *, "  h_out=", h_out(i)
            !endif
        endif
    enddo
    
  end subroutine compute_H_impl

  ! Matrix-Free Matrix-Vector Product: w = A * p
  ! Constructed using H(psi): w = H(p) - H(0)
  ! H(0) is precomputed once at the start of gmres_solve_restart and stored
  ! in self%h_zero_work, since all inputs other than p are frozen during the solve.
  subroutine matrix_vector_product(self, lag_grid, eul_grid, p, w, kappa, dt, time, isel, first_step, iside_interp, fjmp_in, pde_velocity_zero, steady_state, linear_only)
    class(LinearSolver), intent(inout) :: self
    type(LagrangianGrid), intent(inout) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    real(dp), intent(in) :: p(:) ! Input vector (on Lagrangian grid)
    real(dp), intent(out) :: w(:) ! Output vector (on Lagrangian grid)
    real(dp), intent(in) :: kappa, dt, time
    integer, intent(in) :: isel
    logical, intent(in) :: first_step
    integer, intent(in) :: iside_interp  ! +1=inside, -1=outside
    real(dp), intent(in), optional :: fjmp_in(:)
    logical, intent(in), optional :: pde_velocity_zero
    logical, intent(in), optional :: steady_state
    logical, intent(in), optional :: linear_only

    real(dp), allocatable :: h_psi(:)

    allocate(h_psi(size(p)))

    ! Compute H(p)
    call self%compute_H(lag_grid, eul_grid, p, h_psi, kappa, dt, time, isel, first_step, iside_interp, fjmp_in, pde_velocity_zero, steady_state)

    ! w = H(p) - H(0), using precomputed H(0) from self%h_zero_work
    w = h_psi - self%h_zero_work

    deallocate(h_psi)

  end subroutine matrix_vector_product

  subroutine update_solver_history(self)
    class(LinearSolver), intent(inout) :: self
    
    if (allocated(self%Cxcoef_local) .and. allocated(self%Cxcoefo)) then
        self%Cxcoefo = self%Cxcoef_local
    endif
    
  end subroutine update_solver_history

  ! Set the previous step solution (frozen during GMRES iterations)
  ! This should be called ONCE at the start of each time step
  subroutine set_previous_step_solution(self, u_prev_in, dt_in)
    class(LinearSolver), intent(inout) :: self
    real(dp), intent(in) :: u_prev_in(:,:)
    real(dp), intent(in) :: dt_in
    
    ! Store frozen values - these won't change during GMRES iterations
    self%u_prev(1:nx,1:ny) = u_prev_in(1:nx,1:ny)
    self%dt_step = dt_in
    
  end subroutine set_previous_step_solution

  ! Active pump coefficient function
  ! Computes the spatially-varying jmp coefficient at arc-length s and time t
  pure function jmp_func(s, t) result(val)
    real(dp), intent(in) :: s, t
    real(dp) :: val, tp1, tp2, dfac
    
    !dfac = 1.00_dp
    !tp1 = (s*s*s*s*s*s) / dfac
    !tp2 = ((tupi-s)*(tupi-s)*(tupi-s)*(tupi-s)*(tupi-s)*(tupi-s)) / dfac
    !val = kw * (tanh(tp1) + tanh(tp2) - 2.0_dp)
    dfac = 4.50_dp
    tp1 = (s*s) / dfac
    tp2 = ((tupi-s)*(tupi-s)) / dfac
    val = kw * (tanh(tp1) + tanh(tp2) - 1.5_dp)
  end function jmp_func

end module linear_solver_mod
