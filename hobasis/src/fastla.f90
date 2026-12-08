!> Dense linear algebra through the OpenBLAS library shipped with numpy (64-bit integers, names scipy_*_64_).
!> The reference BLAS of the system is single-threaded and too slow for the matrices of this folder.
module fastla
  use kinds
  implicit none
  private
  public :: mm, mmt, tmm, symeig, la_threads
  public :: scipy_dgemm_64, scipy_dsyrk_64, scipy_dpotrf_64, scipy_dtrsm_64, scipy_dsyevd_64
  interface
    subroutine scipy_dgemm_64(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      import :: dp, i8
      character :: ta, tb
      integer(i8) :: m, n, k, lda, ldb, ldc
      real(dp) :: alpha, beta, a(lda, *), b(ldb, *), c(ldc, *)
    end subroutine scipy_dgemm_64
    subroutine scipy_dsyrk_64(uplo, tr, n, k, alpha, a, lda, beta, c, ldc)
      import :: dp, i8
      character :: uplo, tr
      integer(i8) :: n, k, lda, ldc
      real(dp) :: alpha, beta, a(lda, *), c(ldc, *)
    end subroutine scipy_dsyrk_64
    subroutine scipy_dpotrf_64(uplo, n, a, lda, info)
      import :: dp, i8
      character :: uplo
      integer(i8) :: n, lda, info
      real(dp) :: a(lda, *)
    end subroutine scipy_dpotrf_64
    subroutine scipy_dtrsm_64(side, uplo, ta, diag, m, n, alpha, a, lda, b, ldb)
      import :: dp, i8
      character :: side, uplo, ta, diag
      integer(i8) :: m, n, lda, ldb
      real(dp) :: alpha, a(lda, *), b(ldb, *)
    end subroutine scipy_dtrsm_64
    subroutine scipy_dsyevd_64(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
      import :: dp, i8
      character :: jobz, uplo
      integer(i8) :: n, lda, lwork, liwork, info, iwork(*)
      real(dp) :: a(lda, *), w(*), work(*)
    end subroutine scipy_dsyevd_64
    subroutine scipy_openblas_set_num_threads_64(n)
      import :: i8
      integer(i8) :: n
    end subroutine scipy_openblas_set_num_threads_64
  end interface
contains

  subroutine la_threads(n)
    integer, intent(in) :: n
    call scipy_openblas_set_num_threads_64(int(n, i8))
  end subroutine la_threads

  !> c = a b
  subroutine mm(a, b, c)
    real(dp), intent(in) :: a(:, :), b(:, :)
    real(dp), intent(out) :: c(:, :)
    if (size(a, 2) /= size(b, 1) .or. size(c, 1) /= size(a, 1) .or. size(c, 2) /= size(b, 2)) stop 'mm: shapes'
    if (size(c) == 0) return
    if (size(a, 2) == 0) then; c = 0.0_dp; return; end if
    call scipy_dgemm_64('N', 'N', int(size(a, 1), i8), int(size(b, 2), i8), int(size(a, 2), i8), 1.0_dp, a, &
                        int(size(a, 1), i8), b, int(size(b, 1), i8), 0.0_dp, c, int(size(c, 1), i8))
  end subroutine mm

  !> c = a b^T
  subroutine mmt(a, b, c)
    real(dp), intent(in) :: a(:, :), b(:, :)
    real(dp), intent(out) :: c(:, :)
    if (size(a, 2) /= size(b, 2) .or. size(c, 1) /= size(a, 1) .or. size(c, 2) /= size(b, 1)) stop 'mmt: shapes'
    if (size(c) == 0) return
    if (size(a, 2) == 0) then; c = 0.0_dp; return; end if
    call scipy_dgemm_64('N', 'T', int(size(a, 1), i8), int(size(b, 1), i8), int(size(a, 2), i8), 1.0_dp, a, &
                        int(size(a, 1), i8), b, int(size(b, 1), i8), 0.0_dp, c, int(size(c, 1), i8))
  end subroutine mmt

  !> c = a^T b
  subroutine tmm(a, b, c)
    real(dp), intent(in) :: a(:, :), b(:, :)
    real(dp), intent(out) :: c(:, :)
    if (size(a, 1) /= size(b, 1) .or. size(c, 1) /= size(a, 2) .or. size(c, 2) /= size(b, 2)) stop 'tmm: shapes'
    if (size(c) == 0) return
    if (size(a, 1) == 0) then; c = 0.0_dp; return; end if
    call scipy_dgemm_64('T', 'N', int(size(a, 2), i8), int(size(b, 2), i8), int(size(a, 1), i8), 1.0_dp, a, &
                        int(size(a, 1), i8), b, int(size(b, 1), i8), 0.0_dp, c, int(size(c, 1), i8))
  end subroutine tmm

  !> Eigenvalues (ascending) and eigenvectors (columns of a on return) of the symmetric matrix a.
  subroutine symeig(a, w)
    real(dp), intent(inout) :: a(:, :)
    real(dp), intent(out) :: w(:)
    integer(i8) :: n, lwork, liwork, info, iq(1)
    real(dp) :: q(1)
    real(dp), allocatable :: work(:)
    integer(i8), allocatable :: iwork(:)
    n = size(a, 1)
    if (n == 0) return
    call scipy_dsyevd_64('V', 'U', n, a, n, w, q, -1_i8, iq, -1_i8, info)
    lwork = int(q(1), i8) + 1; liwork = iq(1) + 1
    allocate (work(lwork), iwork(liwork))
    call scipy_dsyevd_64('V', 'U', n, a, n, w, work, lwork, iwork, liwork, info)
    if (info /= 0) stop 'symeig: dsyevd failed'
  end subroutine symeig
end module fastla

!> The BLAS name used by ../srg/src/srg_flow.f90, redirected to the fast library.
subroutine dgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  use kinds
  use fastla, only: scipy_dgemm_64
  implicit none
  character :: ta, tb
  integer :: m, n, k, lda, ldb, ldc
  real(dp) :: alpha, beta, a(lda, *), b(ldb, *), c(ldc, *)
  call scipy_dgemm_64(ta, tb, int(m, i8), int(n, i8), int(k, i8), alpha, a, int(lda, i8), b, int(ldb, i8), beta, c, &
                      int(ldc, i8))
end subroutine dgemm
