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
  use kinds, only: dp, i8
  use, intrinsic :: iso_fortran_env, only: sp => real32
  use fastla, only: scipy_dgemm_64
  implicit none
  private
  public :: dmat, opset, tblk, topset, opblk_mm, topset_single

  type dmat
    real(dp), allocatable :: m(:, :)
    real(sp), allocatable :: s(:, :)          !< m rounded to single precision (topset_single); m is then not kept
  end type dmat

  !> One matrix (d, d) per channel of a level
  type opset
    integer :: n = 0
    type(dmat), allocatable :: c(:)
  end type opset

  !> Symmetric operator of one channel as blocks between the states with N and N' quanta: b(N, N') is kept for
  !> N <= N' <= nmx only (b(N', N) is its transpose); blocks above nmx are not needed and not kept.
  type tblk
    integer :: nmx = -1
    type(dmat), allocatable :: b(:, :)   !< (0:nmx, 0:nmx), allocated for N <= N' of the parity of the channel
  end type tblk

  !> Symmetric operator of a level as upper triangles of blocks, one tblk per channel
  type topset
    integer :: n = 0
    type(tblk), allocatable :: c(:)
  end type topset

contains

  !> y(1:mb, 1:nc) += O(nb, nk) x(1:k, 1:nc) with the block (nb, nk) of the triangle t (mb x k), transposed when it
  !> lies below the diagonal.
  subroutine opblk_mm(t, nb, nk, mb, nc, k, x, ldx, y, ldy)
    type(tblk), intent(in) :: t
    integer, intent(in) :: nb, nk
    integer(i8), intent(in) :: mb, nc, k, ldx, ldy
    real(dp), intent(in) :: x(ldx, *)
    real(dp), intent(inout) :: y(ldy, *)
    integer(i8), parameter :: chunk = 262144    !< single precision: elements converted at a time
    integer(i8) :: q0, q1, qc
    if (nb <= nk) then
      if (allocated(t%b(nb, nk)%s)) then
        ! single precision: the rows of the block in chunks, converted to double precision
        qc = max(1_i8, chunk / max(1_i8, k))
        do q0 = 0, mb - 1, qc
          q1 = min(mb, q0 + qc)
          call scipy_dgemm_64('N', 'N', q1 - q0, nc, k, 1.0_dp, real(t%b(nb, nk)%s(q0 + 1:q1, :), dp), q1 - q0, x, ldx, &
                              1.0_dp, y(q0 + 1, 1), ldy)
        end do
      else
        call scipy_dgemm_64('N', 'N', mb, nc, k, 1.0_dp, t%b(nb, nk)%m, mb, x, ldx, 1.0_dp, y, ldy)
      end if
    else
      if (allocated(t%b(nk, nb)%s)) then
        qc = max(1_i8, chunk / max(1_i8, mb))
        do q0 = 0, k - 1, qc
          q1 = min(k, q0 + qc)
          call scipy_dgemm_64('T', 'N', mb, nc, q1 - q0, 1.0_dp, real(t%b(nk, nb)%s(q0 + 1:q1, :), dp), q1 - q0, x(q0 + 1, 1), &
                              ldx, 1.0_dp, y, ldy)
        end do
      else
        call scipy_dgemm_64('T', 'N', mb, nc, k, 1.0_dp, t%b(nk, nb)%m, k, x, ldx, 1.0_dp, y, ldy)
      end if
    end if
  end subroutine opblk_mm

  !> Every kept block of the triangles of o in single precision (s in place of m), one block at a time.  The users
  !> convert a block back to double precision just before its matrix product.
  subroutine topset_single(o)
    type(topset), intent(inout) :: o
    integer :: ic, i, j
    if (.not. allocated(o%c)) return
    do ic = 1, size(o%c)
      if (.not. allocated(o%c(ic)%b)) cycle
      do j = 0, o%c(ic)%nmx
        do i = 0, j
          if (.not. allocated(o%c(ic)%b(i, j)%m)) cycle
          o%c(ic)%b(i, j)%s = real(o%c(ic)%b(i, j)%m, sp); deallocate (o%c(ic)%b(i, j)%m)
        end do
      end do
    end do
  end subroutine topset_single
end module clusterop
