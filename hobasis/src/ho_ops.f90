!> Radial integrals of oscillator functions with spherical Bessel functions, and reduced matrix elements of Y_L.
!> Used by the reduced two-nucleon densities (module rdens).
module ho_ops
  use kinds
  use quadrature, only: gauleg
  use ho_lib
  implicit none
  private
  public :: ng, xg, wg, rad, lmx, fpi
  integer, parameter :: ng = 900
  real(dp), parameter :: fpi = 4.0_dp * pi
  integer :: lmx = -1                              !< largest l of the tabulated radial functions
  real(dp), allocatable :: xg(:), wg(:), rad(:, :, :)   !< grid, weights, R_nl(xg): rad(0:nm, ng, 0:lmx)
contains

end module ho_ops
