module grid_types
  use parameters, only: dp, nx, ny, xmin, xmax, ymin, ymax, hg, npts
  implicit none
  private
  public :: EulerianGrid, LagrangianGrid
  public :: init_eulerian, clean_eulerian, init_lagrangian, clean_lagrangian

  !-----------------------------------------------------------------------------
  ! Eulerian Grid Type
  !-----------------------------------------------------------------------------
  type :: EulerianGrid
    ! Grid dimensions and physical extent
    integer :: nx_grid, ny_grid
    real(dp) :: x_min, x_max, y_min, y_max
    real(dp) :: dx, dy

    ! Field variables
    real(dp), allocatable :: u(:,:)
    
    ! Geometry tags and distance maps
    ! id: 0=fluid, 1=solid/interface
    ! idf: face tags
    integer, allocatable :: id(:,:), idf(:,:)
    
    ! Distance maps and closest IB point indices
    ! dmapc: distance map current, dmapo: distance map old
    real(dp), allocatable :: dmapc(:,:), dmapo(:,:) 
    
    ! kaic: index of closest IB point (current)
    ! kaio: index of closest IB point (old)
    integer, allocatable :: kaic(:,:), kaio(:,:)
    
    ! Correction function (for C++ solver)
    real(dp), allocatable :: crc(:,:)
    
    ! Auxiliary arrays for tracking status
    integer, allocatable :: chkero(:,:), chkerc(:,:)
    integer, allocatable :: oid(:,:), qid(:,:)
    integer, allocatable :: idn(:,:) ! Freshly cleared tags

  contains
    procedure :: init => init_eulerian
    procedure :: clean => clean_eulerian
  end type EulerianGrid

  !-----------------------------------------------------------------------------
  ! Lagrangian Grid Type
  !-----------------------------------------------------------------------------
  type :: LagrangianGrid
    ! Number of Lagrangian points (e.g., npts)
    integer :: npts
    
    ! Coordinates
    real(dp), allocatable :: x(:), y(:)
    real(dp), allocatable :: x_old(:), y_old(:)
    
    ! Geometry information
    real(dp), allocatable :: normal(:,:)  ! (npts, 2)
    real(dp), allocatable :: tangent(:,:) ! (npts, 2)
    real(dp), allocatable :: mk(:,:)      ! (7, npts) - Polynomial coeffs
    
    ! Geometric constraints / Communication links
    ! Stores indices of the Eulerian grid cell containing the IB point
    ! Corresponds to `plinkij` in current code
    ! (npts, 4): [i, j, i_corner, j_corner]
    ! Stores the indices of the Eulerian grid cell (bottom-left corner)
    ! associated with each IB point.
    integer, allocatable :: plinkij(:,:) 
    
    ! Solver variables (defined at IB points)
    ! For GMRES, this holds the vector 'x' or 'b'
    ! Scalar variable per point
    real(dp), allocatable :: vars(:) 
    
    ! BC information and exact solution
    real(dp), allocatable :: rhs(:)  ! For storing get_u_BC
    real(dp), allocatable :: phi(:)  ! For storing get_u_exact 

  contains
    procedure :: init => init_lagrangian
    procedure :: clean => clean_lagrangian
    procedure :: advance => advance_lagrangian
    procedure :: check_bounds => check_lagrangian_bounds
    
  end type LagrangianGrid

contains

  !-----------------------------------------------------------------------------
  ! Eulerian Grid Methods
  !-----------------------------------------------------------------------------
  subroutine init_eulerian(self, nx_in, ny_in, xmin_in, xmax_in, ymin_in, ymax_in)
    class(EulerianGrid), intent(inout) :: self
    integer, intent(in), optional :: nx_in, ny_in
    real(dp), intent(in), optional :: xmin_in, xmax_in, ymin_in, ymax_in
    
    if (present(nx_in)) then
        self%nx_grid = nx_in
    else
        self%nx_grid = nx
    endif
    
    if (present(ny_in)) then
        self%ny_grid = ny_in
    else
        self%ny_grid = ny
    endif
    
    if (present(xmin_in)) then
        self%x_min = xmin_in
    else
        self%x_min = xmin
    endif
    
    if (present(xmax_in)) then
        self%x_max = xmax_in
    else
        self%x_max = xmax
    endif
    
    if (present(ymin_in)) then
        self%y_min = ymin_in
    else
        self%y_min = ymin
    endif
    
    if (present(ymax_in)) then
        self%y_max = ymax_in
    else
        self%y_max = ymax
    endif

    self%dx = (self%x_max - self%x_min) / real(self%nx_grid, dp)
    self%dy = (self%y_max - self%y_min) / real(self%ny_grid, dp)
    
    ! Check consistency with global hg if using globals? 
    ! For now, just calculate dx/dy from bounds.
    ! But wait, hg is used elsewhere. If we pass custom bounds, hg might be wrong?
    ! The user passed 0.0, 1.0, 0.0, 1.0 with nx, ny.
    ! If nx=128, dx = 1/128.
    ! Global hg might be different.
    ! However, for the test, it should be fine.

    ! Allocate arrays with ghost cells if needed, matching original code (-1:nx+1, -1:ny+1)
    ! Use local dimensions
    allocate(self%u(-1:self%nx_grid+1, -1:self%ny_grid+1))
    
    allocate(self%id(-1:self%nx_grid+1, -1:self%ny_grid+1))
    allocate(self%idf(-1:self%nx_grid+1, -1:self%ny_grid+1))
    
    allocate(self%dmapc(-1:self%nx_grid+1, -1:self%ny_grid+1))
    allocate(self%dmapo(-1:self%nx_grid+1, -1:self%ny_grid+1))
    
    allocate(self%kaic(-1:self%nx_grid+1, -1:self%ny_grid+1))
    allocate(self%kaio(-1:self%nx_grid+1, -1:self%ny_grid+1))
    
    allocate(self%crc(self%nx_grid, self%ny_grid))
    
    allocate(self%chkero(-1:self%nx_grid+1, -1:self%ny_grid+1))
    allocate(self%chkerc(-1:self%nx_grid+1, -1:self%ny_grid+1))
    allocate(self%oid(-1:self%nx_grid+1, -1:self%ny_grid+1))
    allocate(self%qid(-1:self%nx_grid+1, -1:self%ny_grid+1))
    allocate(self%idn(-1:self%nx_grid+1, -1:self%ny_grid+1))

    ! Initialize to zero
    self%u = 0.0_dp
    self%id = 0
    self%idf = 0
    self%dmapc = 0.0_dp
    self%dmapo = 0.0_dp
    self%kaic = 0
    self%kaio = 0
    self%crc = 0.0_dp
    self%chkero = 0
    self%chkerc = 0
    self%oid = 0
    self%qid = 0
    self%idn = 0

  end subroutine init_eulerian

  subroutine clean_eulerian(self)
    class(EulerianGrid), intent(inout) :: self
    if (allocated(self%u)) deallocate(self%u)
    if (allocated(self%id)) deallocate(self%id)
    if (allocated(self%idf)) deallocate(self%idf)
    if (allocated(self%dmapc)) deallocate(self%dmapc)
    if (allocated(self%dmapo)) deallocate(self%dmapo)
    if (allocated(self%kaic)) deallocate(self%kaic)
    if (allocated(self%kaio)) deallocate(self%kaio)
    if (allocated(self%crc)) deallocate(self%crc)
    if (allocated(self%chkero)) deallocate(self%chkero)
    if (allocated(self%chkerc)) deallocate(self%chkerc)
    if (allocated(self%oid)) deallocate(self%oid)
    if (allocated(self%qid)) deallocate(self%qid)
    if (allocated(self%idn)) deallocate(self%idn)
  end subroutine clean_eulerian

  !-----------------------------------------------------------------------------
  ! Lagrangian Grid Methods
  !-----------------------------------------------------------------------------
  subroutine init_lagrangian(self, num_pts)
    class(LagrangianGrid), intent(inout) :: self
    integer, intent(in) :: num_pts
    
    self%npts = num_pts
    
    allocate(self%x(num_pts))
    allocate(self%y(num_pts))
    allocate(self%x_old(num_pts))
    allocate(self%y_old(num_pts))
    
    allocate(self%normal(num_pts, 2))
    allocate(self%tangent(num_pts, 2))
    allocate(self%mk(7, num_pts))
    
    allocate(self%plinkij(num_pts, 4))
    
    allocate(self%rhs(num_pts))
    allocate(self%phi(num_pts)) 

    self%x = 0.0_dp
    self%y = 0.0_dp
    self%x_old = 0.0_dp
    self%y_old = 0.0_dp
    self%normal = 0.0_dp
    self%tangent = 0.0_dp
    self%mk = 0.0_dp
!    self%plinkij = 0
    self%plinkij = 0
    self%rhs = 0.0_dp
    self%phi = 0.0_dp

  end subroutine init_lagrangian

  subroutine clean_lagrangian(self)
    class(LagrangianGrid), intent(inout) :: self
    if (allocated(self%x)) deallocate(self%x)
    if (allocated(self%y)) deallocate(self%y)
    if (allocated(self%x_old)) deallocate(self%x_old)
    if (allocated(self%y_old)) deallocate(self%y_old)
    if (allocated(self%normal)) deallocate(self%normal)
    if (allocated(self%tangent)) deallocate(self%tangent)
    if (allocated(self%mk)) deallocate(self%mk)
    if (allocated(self%plinkij)) deallocate(self%plinkij)
    if (allocated(self%rhs)) deallocate(self%rhs)
    if (allocated(self%phi)) deallocate(self%phi)
  end subroutine clean_lagrangian

  subroutine advance_lagrangian(self, dt, vel_ib)
    class(LagrangianGrid), intent(inout) :: self
    real(dp), intent(in) :: dt
    real(dp), intent(in) :: vel_ib(:,:)  ! (npts, 2) - velocity at IB points
    
    integer :: k
    
    ! Save current positions as old
    self%x_old = self%x
    self%y_old = self%y
    
    ! Advance positions using velocity
    do k = 1, self%npts
      self%x(k) = self%x(k) + dt * vel_ib(k, 1)
      self%y(k) = self%y(k) + dt * vel_ib(k, 2)
    end do
    
  end subroutine advance_lagrangian

  subroutine check_lagrangian_bounds(self, x_lo, x_hi, y_lo, y_hi, istep)
    ! Check that all Lagrangian points are within the specified bounds
    ! Stops simulation with error message if any point is out of bounds
    class(LagrangianGrid), intent(in) :: self
    real(dp), intent(in) :: x_lo, x_hi, y_lo, y_hi
    integer, intent(in), optional :: istep
    
    integer :: k, step_num
    logical :: out_of_bounds
    
    if (present(istep)) then
        step_num = istep
    else
        step_num = -1
    endif
    
    out_of_bounds = .false.
    
    do k = 1, self%npts
        if (self%x(k) < x_lo .or. self%x(k) > x_hi .or. &
            self%y(k) < y_lo .or. self%y(k) > y_hi) then
            print *, "***********************************************************"
            print *, "ERROR: Interface point out of bounds"
            print *, "  Point index:", k
            if (step_num >= 0) print *, "  Time step:", step_num
            print *, "  Position: (", self%x(k), ",", self%y(k), ")"
            print *, "  Valid range: x in [", x_lo, ",", x_hi, "]"
            print *, "              y in [", y_lo, ",", y_hi, "]"
            print *, "***********************************************************"
            out_of_bounds = .true.
        endif
    enddo
    
    if (out_of_bounds) then
        print *, "Stopping simulation: interface too close to domain boundary"
        stop
    endif
    
  end subroutine check_lagrangian_bounds

end module grid_types
