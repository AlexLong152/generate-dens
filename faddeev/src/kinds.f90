!> Kinds and physical constants shared by all programs of the repository.
module kinds
  use, intrinsic :: iso_fortran_env, only: int32, int64, real32
  implicit none
  public
  integer, parameter :: dp = selected_real_kind(15, 300)   !< double precision
  integer, parameter :: i8 = int64                     !< sizes of large arrays, integers of the 64-bit BLAS
  real(dp), parameter :: pi = 3.14159265358979323846264338_dp
  real(dp), parameter :: hbarc = 197.327_dp            !< MeV fm, as in DensityScattering (constants.def)
  real(dp), parameter :: mnuc = 938.918_dp             !< nucleon mass in MeV (mean of proton and neutron)
  real(dp), parameter :: alpha_em = 1.0_dp / 137.035999_dp   !< fine-structure constant (SPEC.md, nn/smsnn.py)
  complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)   !< imaginary unit
end module kinds
