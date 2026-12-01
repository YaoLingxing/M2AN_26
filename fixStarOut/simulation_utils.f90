module simulation_utils
  use parameters
  use grid_types
  implicit none
  private
  public :: velocityFCN, save_simulation_data

contains

  

  subroutine velocityFCN(velout, x, y, t, info, vco, ylength, ymid)
    real(dp), intent(in) :: x, y, t
    real(dp), intent(out) :: velout
    integer, intent(in) :: info
    real(dp), intent(in) :: vco, ylength, ymid

    select case (info)
    case (0)
      ! Parabolic profile vanishing at ymin and ymax, peak vco at ymid
      velout = vco * (one - (two * (y - ymid) / ylength)**2.0_dp)
      !velout = vco*(1.0_dp - (two*y - one)*(two*y - one))
      !velout = cos(y) * sin(x)
    case (1)
      velout = zero
      !velout = -cos(x) * sin(y)
    case default
      print *, 'velocityFCN: invalid component selector'
      velout = zero
    end select
  end subroutine velocityFCN

  subroutine save_simulation_data(lag_grid, eul_grid, step_num)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(in) :: eul_grid
    integer, intent(in) :: step_num
    
    character(len=128) :: filename
    integer :: i
    
    
    ! 1. Save Interface Data (ASCII)
    !    Format: x y nx ny
    write(filename, '("frun_interface_data_", i4.4, ".dat")') step_num
    open(unit=20, file=trim(filename), status='replace', action='write')
    do i = 1, lag_grid%npts
        write(20, '(4(e22.14,1x))') lag_grid%x(i), lag_grid%y(i), lag_grid%normal(i,1), lag_grid%normal(i,2)
    enddo
    close(20)
    
    ! 2. Save Eulerian Field (Binary)
    !    Format: nx, ny (integers), u (real array)
    write(filename, '("frun_eulerian_field_", i4.4, ".bin")') step_num
    open(unit=21, file=trim(filename), form='unformatted', access='stream', status='replace', action='write')
    write(21) eul_grid%nx_grid
    write(21) eul_grid%ny_grid
    write(21) eul_grid%u
    write(21) eul_grid%idf
    close(21)

    
  end subroutine save_simulation_data

end module simulation_utils
