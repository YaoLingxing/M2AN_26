! Parameters for the moving star-shaped exterior experiment (Lingxing Yao).
module parameters
  implicit none
  integer, parameter :: dp = selected_real_kind(p=15, r=300)
  real(dp), parameter :: cpi = 3.141592653589793238_dp
  real(dp), parameter :: zero = 0.0_dp, half = 0.5_dp, one = 1.0_dp, two = 2.0_dp
  real(dp) :: pi = cpi, tupi = two*cpi

  integer, parameter :: nx = STAR_GRID, ny = nx
  integer, parameter :: npts = 5*nx/2
  real(dp), parameter :: xmin = -1.0_dp, xmax = 1.0_dp, ymin = -1.0_dp, ymax = 1.0_dp
  real(dp), parameter :: ylength = ymax-ymin, ymid = half*(ymin+ymax)
  real(dp), parameter :: hg = (xmax-xmin)/real(nx, dp)
  real(dp), parameter :: xshift = half, yshift = half, mu = one

  real(dp) :: vco
  real(dp) :: scc(npts)
end module parameters
