module simulation_utils
  use parameters, only: dp, cpi, zero
  implicit none
  private
  public :: velocityFCN

contains

  subroutine velocityFCN(velout, x, y, t, info, vco, ylength, ymid)
    real(dp), intent(in) :: x, y, t
    real(dp), intent(out) :: velout
    integer, intent(in) :: info
    real(dp), intent(in) :: vco, ylength, ymid

    select case (info)
    case (0)
      velout = vco*(-y+cos(cpi*t)*cos(y)*sin(x))
    case (1)
      velout = vco*(x-cos(cpi*t)*sin(y)*cos(x))
    case default
      print *, 'velocityFCN: invalid component selector'
      velout = zero
    end select
  end subroutine velocityFCN

end module simulation_utils
