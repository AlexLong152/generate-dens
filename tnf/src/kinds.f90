!> Kinds and constants for the test suite.
module kinds
  implicit none
  integer, parameter :: dp = selected_real_kind(15, 300)
  real(dp), parameter :: pi = 3.14159265358979323846264338_dp
  real(dp), parameter :: hbarc = 197.327_dp            ! MeV fm, as in DensityScattering (constants.def)
  complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)
end module kinds
