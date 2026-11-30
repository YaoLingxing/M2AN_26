program coupled_chemicals
   use parameters
   use grid_types, only: LagrangianGrid, EulerianGrid
   use geometry_mod, only: update_geometry_wrapper
   use linear_solver_mod, only: LinearSolver, jmp_func
   use simulation_utils, only: velocityFCN
   implicit none

   real(dp), parameter :: c0 = 1.0_dp, kappa = 0.0_dp
   logical, parameter :: pde_velocity_zero = .false., steady_state = .false.
   type(LagrangianGrid) :: lag_in, lag_out
   type(EulerianGrid) :: eul_in, eul_out
   type(LinearSolver) :: solver_in, solver_out
   real(dp) :: trace_in(npts), trace_out(npts), velocity(npts, 2)
   real(dp) :: dt, time, pump
   integer :: i, step, nsteps, save_every, isel
   logical :: first_step
   character(len=64) :: arg

   if (command_argument_count() /= 3) error stop "Usage: coupled_chemicals DT STEPS SAVE_EVERY"
   call get_command_argument(1, arg)
   read(arg, *) dt
   call get_command_argument(2, arg)
   read(arg, *) nsteps
   call get_command_argument(3, arg)
   read(arg, *) save_every
   if (dt <= 0 .or. nsteps <= 0 .or. save_every <= 0) error stop "Run parameters must be positive"

   do i = 1, npts
      scc(i) = (real(i, dp) - 1.0_dp) * tupi / real(npts, dp)
   enddo
   call lag_in%init(npts)
   call lag_out%init(npts)
   call eul_in%init()
   call eul_out%init()
   call setup_circle(lag_in)
   call copy_lagrangian_geometry(lag_in, lag_out)
   call update_geometry_wrapper(lag_in, eul_in, dt, -1)
   call copy_eulerian_geometry(eul_in, eul_out)

   call solver_in%init(max_iter=100, restart_m=50, tol=1.0e-6_dp, n_dof=npts)
   call solver_out%init(max_iter=100, restart_m=50, tol=1.0e-6_dp, n_dof=npts)
   solver_in%bc_s = 0.0_dp
   solver_in%bc_n = 0.0_dp
   solver_out%bc_s = 0.0_dp
   solver_out%bc_n = 0.0_dp
   trace_in = 0.0_dp
   trace_out = 0.0_dp
   time = 0.0_dp

   print '(A,I0)', "Running Nx=", nx
   do step = 1, nsteps
      time = time + dt
      first_step = step == 1
      isel = merge(-1, 0, first_step)
      print *, "Step", step, " Time =", time

      do i = 1, npts
         call velocityFCN(velocity(i, 1), lag_in%x(i), lag_in%y(i), time, 0, vco, ylength, ymid)
         call velocityFCN(velocity(i, 2), lag_in%x(i), lag_in%y(i), time, 1, vco, ylength, ymid)
      enddo
      call lag_in%advance(dt, velocity)
      call lag_in%check_bounds(xmin + 2.0_dp*hg, xmax - 2.0_dp*hg, &
                               ymin + 2.0_dp*hg, ymax - 2.0_dp*hg, step)
      call update_geometry_wrapper(lag_in, eul_in, dt, isel)
      call copy_eulerian_geometry(eul_in, eul_out)
      call copy_lagrangian_geometry(lag_in, lag_out)

      ! The exterior solve uses the previous interior trace.
      do i = 1, npts
         pump = jmp_func(scc(i), time)
         lag_out%rhs(i) = (kc + max(pump, 0.0_dp)) * (trace_in(i) + c0) &
                          + (-kc + min(pump, 0.0_dp)) * c0
      enddo
      call advance_concentration(solver_out, lag_out, eul_out, -1, trace_out)

      ! The interior solve uses the updated exterior trace.
      do i = 1, npts
         pump = jmp_func(scc(i), time)
         lag_in%rhs(i) = (-kc + min(pump, 0.0_dp)) * (trace_out(i) + c0) &
                         + (kc + max(pump, 0.0_dp)) * c0
      enddo
      call advance_concentration(solver_in, lag_in, eul_in, 1, trace_in)
      call solver_in%update_history()
      call solver_out%update_history()

      if (mod(step, save_every) == 0) call save_snapshot()
   enddo
   print '(A)', "Coupled solver completed."

contains

   subroutine advance_concentration(solver, lag, eul, side, trace)
      type(LinearSolver), intent(inout) :: solver
      type(LagrangianGrid), intent(inout) :: lag
      type(EulerianGrid), intent(inout) :: eul
      integer, intent(in) :: side
      real(dp), intent(out) :: trace(npts)
      real(dp) :: zeros(npts), h0(npts), psi(npts), work(npts)

      zeros = 0.0_dp
      call solver%set_u_prev(eul%u(1:nx, 1:ny), dt)
      call solver%compute_H(lag, eul, zeros, h0, kappa, dt, time, &
                            isel, first_step, side, zeros, pde_velocity_zero, steady_state)
      call solver%solve(lag, eul, -h0, psi, kappa, dt, time, &
                        isel, first_step, side, zeros, pde_velocity_zero, steady_state)
      if (side == 1) then
         call solver%compute_H(lag, eul, psi, work, kappa, dt, time, &
                               isel, first_step, side, zeros, pde_velocity_zero, steady_state, &
                               u_at_interface_in=trace)
      else
         call solver%compute_H(lag, eul, psi, work, kappa, dt, time, &
                               isel, first_step, side, zeros, pde_velocity_zero, steady_state, &
                               u_at_interface_out=trace)
      endif
   end subroutine advance_concentration

   subroutine save_snapshot()
      character(len=16) :: suffix
      integer :: unit, marker

      write(suffix, '(I0)') step
      call write_volume("u_in_step" // trim(suffix) // ".bin", eul_in)
      call write_volume("u_out_step" // trim(suffix) // ".bin", eul_out)

      open(newunit=unit, file="interface_step" // trim(suffix) // ".txt", status="replace")
      write(unit, *) npts
      do marker = 1, npts
         write(unit, '(2(E20.12, 1x))') lag_in%x(marker), lag_in%y(marker)
      enddo
      close(unit)

      call write_trace("u_in_at_interface_step" // trim(suffix) // ".bin", trace_in)
      call write_trace("u_out_at_interface_step" // trim(suffix) // ".bin", trace_out)
   end subroutine save_snapshot

   subroutine write_volume(filename, grid)
      character(len=*), intent(in) :: filename
      type(EulerianGrid), intent(in) :: grid
      integer :: unit

      open(newunit=unit, file=filename, form="unformatted", access="stream", status="replace")
      write(unit) nx, ny, grid%u(1:nx, 1:ny), grid%idf(1:nx, 1:ny)
      close(unit)
   end subroutine write_volume

   subroutine write_trace(filename, values)
      character(len=*), intent(in) :: filename
      real(dp), intent(in) :: values(npts)
      integer :: unit

      open(newunit=unit, file=filename, form="unformatted", access="stream", status="replace")
      write(unit) npts, values
      close(unit)
   end subroutine write_trace

   subroutine setup_circle(grid)
      type(LagrangianGrid), intent(inout) :: grid
      integer :: i
      real(dp) :: theta, dtheta, r, xc, yc

      r = 0.6_dp
      xc = (xmax - xmin) / 2.0_dp + xmin
      yc = (ymax - ymin) / 2.0_dp + ymin
      dtheta = 2.0_dp * pi / real(grid%npts, dp)

      do i = 1, grid%npts
         theta = real(i-1, dp) * dtheta
         grid%x(i) = xc + r * cos(theta)
         grid%y(i) = yc + r * sin(theta)
      end do
   end subroutine setup_circle

   subroutine copy_eulerian_geometry(src, dest)
      type(EulerianGrid), intent(in) :: src
      type(EulerianGrid), intent(inout) :: dest

      ! Copy geometric integer tags/masks
      dest%id = src%id
      dest%idf = src%idf
      dest%idn = src%idn

      ! Copy distance maps and indices
      dest%dmapc = src%dmapc
      dest%dmapo = src%dmapo
      dest%kaic = src%kaic
      dest%kaio = src%kaio

      ! Copy history/status arrays
      dest%chkero = src%chkero
      dest%chkerc = src%chkerc
      dest%oid = src%oid
      dest%qid = src%qid

   end subroutine copy_eulerian_geometry

   subroutine copy_lagrangian_geometry(src, dest)
      type(LagrangianGrid), intent(in) :: src
      type(LagrangianGrid), intent(inout) :: dest

      ! 1. Copy Coordinates
      dest%x = src%x
      dest%y = src%y
      dest%x_old = src%x_old
      dest%y_old = src%y_old

      ! 2. Copy Derived Geometry
      dest%normal = src%normal
      dest%tangent = src%tangent
      dest%mk = src%mk

      ! 3. Copy Grid Links
      dest%plinkij = src%plinkij

      ! The two solves set their own boundary data.
   end subroutine copy_lagrangian_geometry

end program coupled_chemicals
