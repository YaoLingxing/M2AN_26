program test_spacetime
  use parameters, only: dp, nx, ny, npts, xmin, xmax, ymin, ymax, hg, tupi, scc, vco, pi, ylength, ymid, mu
  use grid_types
  use geometry_mod
  use linear_solver_mod
  use simulation_utils
  implicit none

  type(LagrangianGrid) :: lag_grid
  type(EulerianGrid) :: eul_grid
  type(LinearSolver) :: solver

  real(dp), allocatable :: p(:), rhs(:), w(:), fjmp(:)
  real(dp), allocatable :: h0(:), zeros(:)
  real(dp), allocatable :: u_prev(:,:)  ! Solution at previous time step

  integer :: i, j
  real(dp) :: kappa, dt, error_norm, max_err, rel_err_norm, rel_max_err
  real(dp) :: sol_norm2, sol_max
  real(dp) :: x, y, val
  real(dp) :: lag_error_norm, lag_max_err, lag_rel_l2, lag_rel_lmax

  logical :: pde_velocity_zero, steady_state, first_step
  integer, parameter :: iside = 1
  integer :: nsteps, istep, nfreq, isel
  real(dp) :: time
  character(len=64) :: arg

  if (command_argument_count() /= 3) error stop "Usage: test_spacetime DT STEPS SAVE_EVERY"
  call get_command_argument(1, arg)
  read(arg, *) dt
  call get_command_argument(2, arg)
  read(arg, *) nsteps
  call get_command_argument(3, arg)
  read(arg, *) nfreq
  if (dt <= 0 .or. nsteps <= 0 .or. nfreq <= 0) error stop "Run parameters must be positive"

  print *, "=============================================="
  print *, "    SPACETIME ALGORITHM TEST"
  print *, "    Time-Dependent Moving Interface"
  print *, "=============================================="
  print *, "Nx =", nx, " Ny =", ny, " Npts =", npts

  do i = 1, npts
     scc(i) = (real(i, dp) - 1.0_dp) * tupi / real(npts, dp)
  enddo

  call lag_grid%init(npts)
  call eul_grid%init(nx, ny, xmin, xmax, ymin, ymax)

  call setup_circle(lag_grid)
  call update_geometry_wrapper(lag_grid, eul_grid, 0.01_dp, -1)

  vco = .05_dp
  time = 0.0_dp

  kappa = 0.0_dp  ! Initialize kappa (physical reaction term, not BDF1 kappa_eff)

  print *, "dt =", dt, " nsteps =", nsteps
  print *, "mu =", mu, " kappa (physical) =", kappa

  pde_velocity_zero = .false.
  steady_state = .false.  ! KEY: Time-dependent mode with \partial c/\partial t term in PDE row

  allocate(rhs(npts), p(npts), w(npts), fjmp(npts))
  allocate(u_prev(nx, ny))
  allocate(zeros(npts), h0(npts))
  zeros = 0.0_dp

  p = 0.0_dp

  do j = 1, ny
      y = ymin + (real(j, dp) - 0.5_dp) * hg
      do i = 1, nx
          x = xmin + (real(i, dp) - 0.5_dp) * hg
          u_prev(i, j) = get_u_in(x, y, 0.0_dp)  ! u(x,y,t=0)
      enddo
  enddo
  print *, "Initial u_prev set from exact solution at t=0"

  call solver%init(max_iter=100, restart_m=50, tol=1.0e-6_dp, n_dof=npts)

  solver%bc_s = 0.0_dp
  solver%bc_n = 0.0_dp

  print *, "=============================================="
  print *, "Starting Time Loop"
  print *, "=============================================="

  do istep = 1, nsteps
      time = time + dt
      print *, ""
      print *, "Step", istep, " Time =", time

      do i = 1, npts
          x = lag_grid%x(i)
          y = lag_grid%y(i)
          call velocityFCN(solver%vel_ib(i, 1), x, y, time, 0, vco, ylength, ymid)
          call velocityFCN(solver%vel_ib(i, 2), x, y, time, 1, vco, ylength, ymid)
      end do

      call lag_grid%advance(dt, solver%vel_ib)

      call lag_grid%check_bounds(xmin + 2.0_dp*hg, xmax - 2.0_dp*hg, &
                                  ymin + 2.0_dp*hg, ymax - 2.0_dp*hg, istep)

      first_step = istep == 1
      isel = merge(-1, 0, first_step)
      call update_geometry_wrapper(lag_grid, eul_grid, dt, isel)

      call solver%set_u_prev(u_prev, dt)

      do i = 1, npts
          x = lag_grid%x(i)
          y = lag_grid%y(i)

          lag_grid%rhs(i) = get_u_BC(x, y, lag_grid%normal(i,1), lag_grid%normal(i,2), time)

          lag_grid%phi(i) = 0.0_dp

          fjmp(i) = get_f_in(x, y, time)
      end do

      do j = 1, ny
          y = ymin + (real(j, dp) - 0.5_dp) * hg
          do i = 1, nx
              x = xmin + (real(i, dp) - 0.5_dp) * hg

              if (eul_grid%idf(i, j) == 1) then
                  solver%eulerian_field(i, j) = get_f_in(x, y, time)
              else
                  solver%eulerian_field(i, j) = 0.0_dp
              endif
          enddo
      enddo

      ! Freeze the previous correction coefficients throughout the GMRES solve.
      call solver%compute_H(lag_grid, eul_grid, zeros, h0, kappa, dt, time, &
                            isel, first_step, iside, fjmp, pde_velocity_zero, steady_state)
      rhs = -h0
      call solver%solve(lag_grid, eul_grid, rhs, p, kappa, dt, time, &
                        isel, first_step, iside, fjmp, pde_velocity_zero, steady_state)
      print '(1x, A, I5)', 'GMRES Iterations: ', solver%iter_count

      ! Evaluate the converged solution on the Eulerian grid.
      call solver%compute_H(lag_grid, eul_grid, p, w, kappa, dt, time, &
                            isel, first_step, iside, fjmp, pde_velocity_zero, steady_state)

      error_norm = 0.0_dp
      max_err = 0.0_dp
      sol_norm2 = 0.0_dp
      sol_max = 0.0_dp

      do j = 1, ny
          y = ymin + (real(j, dp) - 0.5_dp) * hg
          do i = 1, nx
              x = xmin + (real(i, dp) - 0.5_dp) * hg

              if (eul_grid%idf(i, j) == 1) then
                  val = get_u_in(x, y, time)
                  error_norm = error_norm + (eul_grid%u(i, j) - val)**2
                  sol_norm2 = sol_norm2 + val**2
                  if (abs(eul_grid%u(i, j) - val) > max_err) then
                      max_err = abs(eul_grid%u(i, j) - val)
                  endif
                  if (abs(val) > sol_max) sol_max = abs(val)
              endif
          enddo
      enddo
      error_norm = sqrt(error_norm * hg * hg)
      sol_norm2 = sqrt(sol_norm2 * hg * hg)

      rel_err_norm = error_norm / max(sol_norm2, 1e-16_dp)
      rel_max_err = max_err / max(sol_max, 1e-16_dp)

      print '(1x, A, ES16.8, A, ES16.8, A, ES16.8, A, ES16.8)', 'Interior Error: L2=', error_norm, ' Max=', max_err, ' Rel_L2=', rel_err_norm, ' Rel_Max=', rel_max_err

      call compute_lagrangian_errors(time, lag_error_norm, lag_max_err, lag_rel_l2, lag_rel_lmax)
      print '(1x, A, ES16.8, A, ES16.8, A, ES16.8, A, ES16.8)', 'Lagrangian Value Error: L2=', lag_error_norm, ' Max=', lag_max_err, ' Rel_L2=', lag_rel_l2, ' Rel_Max=', lag_rel_lmax

      u_prev = eul_grid%u(1:nx, 1:ny)

      call solver%update_history()

      if (mod(istep, nfreq) == 0) then
          call save_simulation_data(lag_grid, eul_grid, istep)
      endif

  end do

  print *, ""
  print *, "=============================================="
  print *, "Time Loop Completed"
  print *, "=============================================="

  call solver%clean()
  call lag_grid%clean()
  call eul_grid%clean()
  deallocate(rhs, p, w, fjmp, u_prev, zeros, h0)

contains
  subroutine compute_lagrangian_errors(time_in, lag_l2, lag_lmax, lag_rel_l2, lag_rel_lmax)
    real(dp), intent(in) :: time_in
    real(dp), intent(out) :: lag_l2, lag_lmax, lag_rel_l2, lag_rel_lmax

    real(dp) :: avec(6), exact_value, seg_prev, seg_next, ds_weight, diff
    integer :: k, iprev, inext
    real(dp) :: lag_sol_l2, lag_sol_lmax

    lag_l2 = 0.0_dp
    lag_lmax = 0.0_dp
    lag_sol_l2 = 0.0_dp
    lag_sol_lmax = 0.0_dp

    do k = 1, lag_grid%npts
        iprev = k - 1
        if (iprev < 1) iprev = lag_grid%npts
        inext = k + 1
        if (inext > lag_grid%npts) inext = 1

        seg_prev = sqrt((lag_grid%x(k) - lag_grid%x(iprev))**2 + (lag_grid%y(k) - lag_grid%y(iprev))**2)
        seg_next = sqrt((lag_grid%x(inext) - lag_grid%x(k))**2 + (lag_grid%y(inext) - lag_grid%y(k))**2)
        ds_weight = 0.5_dp * (seg_prev + seg_next)

        call valatIBpt(avec, k, solver%Cxcoef_local, lag_grid, eul_grid, eul_grid%u, 1)

        exact_value = get_u_in(lag_grid%x(k), lag_grid%y(k), time_in)
        diff = avec(1) - exact_value
        lag_l2 = lag_l2 + diff * diff * ds_weight
        lag_lmax = max(lag_lmax, abs(diff))
        lag_sol_l2 = lag_sol_l2 + exact_value * exact_value * ds_weight
        lag_sol_lmax = max(lag_sol_lmax, abs(exact_value))
    enddo

    lag_l2 = sqrt(lag_l2)
    lag_sol_l2 = sqrt(lag_sol_l2)
    lag_rel_l2 = lag_l2 / max(lag_sol_l2, 1e-16_dp)
    lag_rel_lmax = lag_lmax / max(lag_sol_lmax, 1e-16_dp)
  end subroutine compute_lagrangian_errors

  subroutine setup_circle(grid)
    type(LagrangianGrid), intent(inout) :: grid
    integer :: i
    real(dp) :: theta, dtheta, r, xc, yc

    r = 0.6_dp
    dtheta = 2.0_dp * pi / real(grid%npts, dp)

    xc = (xmax - xmin) *0.40_dp + xmin
    yc = (ymax - ymin) / 2.0_dp + ymin

    do i = 1, grid%npts
        theta = real(i-1, dp) * dtheta
        grid%x(i) = xc + r * cos(theta)
        grid%y(i) = yc + r * sin(theta)

    end do
  end subroutine setup_circle

  function get_u_in(x, y, t) result(val)
    real(dp), intent(in) :: x, y, t
    real(dp) :: val
    val = cos(pi*x) * sin(pi*y) * sin(t)
  end function get_u_in

  function get_ux_in(x, y, t) result(val)
    real(dp), intent(in) :: x, y, t
    real(dp) :: val
    val = -pi * sin(pi*x) * sin(pi*y) * sin(t)
  end function get_ux_in

  function get_uy_in(x, y, t) result(val)
    real(dp), intent(in) :: x, y, t
    real(dp) :: val
    val = pi * cos(pi*x) * cos(pi*y) * sin(t)
  end function get_uy_in

  function get_u_BC(x, y, nx_in, ny_in, t) result(val)
    real(dp), intent(in) :: x, y, nx_in, ny_in, t
    real(dp) :: val
    val = get_ux_in(x, y, t)*nx_in + get_uy_in(x, y, t)*ny_in + get_u_in(x, y, t)
  end function get_u_BC

  function get_f_in(x, y, t) result(val)
    real(dp), intent(in) :: x, y, t
    real(dp) :: val
      real(dp) :: u_hat, u_x, u_y, lap_u_hat, vx, vy

      u_hat = cos(pi*x) * sin(pi*y)
      u_x = -pi * sin(pi*x) * sin(pi*y)
      u_y = pi * cos(pi*x) * cos(pi*y)
      lap_u_hat = -2.0_dp * pi**2 * u_hat

    call velocityFCN(vx, x, y, t, 0, vco, ylength, ymid)
    call velocityFCN(vy, x, y, t, 1, vco, ylength, ymid)

    val = u_hat * cos(t) + sin(t) * ( &
        -mu * lap_u_hat + vx * u_x + vy * u_y)
  end function get_f_in

end program test_spacetime
