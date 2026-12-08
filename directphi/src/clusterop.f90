!> Operators and densities of a cluster of m nucleons carried through the tower of jtower.
!>
!> A scalar, isoscalar operator of the nucleons 1 .. m has in every channel c of level m a matrix O_m(c; i', i),
!> independent of the projections.  Between the antisymmetric states of level n = m + 1 it is
!>   O_n(c) = B^T [O_m(parent channel) x 1(nucleon n)] B                                   (op_lift),
!> and the density rho_m defined by <O> = sum_c Tr[rho_m(c) O_m(c)] follows from rho_n by the transposed rule
!>   rho_m(parent channel) = sum over c and over the states of nucleon n of  B rho_n(c) B^T    (rho_lower).
!> rho_lower repeated from level A down to m is the density of m nucleons obtained by removing A - m nucleons one
!> after the other with the tables of fractional parentage; it holds for one cluster (trace 1).
!>
!> Work is split into tasks (channel, quanta of the bra block, quanta of the ket block); with many tasks they run in
!> parallel with one BLAS thread each, otherwise one after the other with all BLAS threads.
module clusterop
  use kinds, only: dp
  implicit none
  private
  public :: dmat, opset

  type dmat
    real(dp), allocatable :: m(:, :)
  end type dmat

  !> One matrix (d, d) per channel of a level
  type opset
    integer :: n = 0
    type(dmat), allocatable :: c(:)
  end type opset

contains

end module clusterop
