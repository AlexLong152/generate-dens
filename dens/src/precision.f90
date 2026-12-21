!> Stand-in for the module `precision` of the MANTLE density modules (common-densities/density-modules/precision.F90):
!> only the real kind, which is all that clebsch.F takes from it.  The original needs LAPACK and the build macros.
module precision
  implicit none
  public
  integer, parameter :: dpreal = selected_real_kind(12)
end module precision
