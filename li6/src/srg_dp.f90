!> SRG flow of ../../srg/src/srg_flow.f90 (same equations, units and representation) with a cheaper integrator:
!>
!>   dv_ij/ds = -(T_i - T_j)^2 v_ij + N_ij(v),  N_ij = sum_k (T_i + T_j - 2 T_k) v_ik v_kj,   du/ds = eta u,
!>   eta_ij = (T_i - T_j) v_ij,
!>
!> integrated with the embedded Dormand-Prince 5(4) pair in integrating-factor (Lawson) form: every stage carries
!> the exact factors exp(-(T_i - T_j)^2 tau) with tau >= 0 only; first stage = last stage of the step before (FSAL),
!> so 6 evaluations of the right-hand side per step (srg_flow: 12, step doubling with classical Runge-Kutta).
!> v stays symmetric, so N needs two symmetric rank-n products (dsyrk; T_k >= 0): v v and (T^1/2 v)^T (T^1/2 v).
!> Error per step: max(|dv|/max|v(0)|, |du|) <= tol, as in srg_flow.
module srg_dp
  use kinds
  use omp_lib
  implicit none
  private
  public :: srg_evolve_dp
  integer, parameter :: i8 = selected_int_kind(18)
  integer, parameter :: maxstep = 100000
  real(dp), parameter :: c(7) = [0.0_dp, 0.2_dp, 0.3_dp, 0.8_dp, 8.0_dp / 9.0_dp, 1.0_dp, 1.0_dp]
  real(dp), parameter :: e(7) = [71.0_dp / 57600.0_dp, 0.0_dp, -71.0_dp / 16695.0_dp, 71.0_dp / 1920.0_dp, &
                                 -17253.0_dp / 339200.0_dp, 22.0_dp / 525.0_dp, -1.0_dp / 40.0_dp]
  real(dp) :: a(7, 7)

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
  end interface
contains

  subroutine set_tableau()
    a = 0.0_dp
    a(2, 1) = 0.2_dp
    a(3, 1:2) = [3.0_dp / 40.0_dp, 9.0_dp / 40.0_dp]
    a(4, 1:3) = [44.0_dp / 45.0_dp, -56.0_dp / 15.0_dp, 32.0_dp / 9.0_dp]
    a(5, 1:4) = [19372.0_dp / 6561.0_dp, -25360.0_dp / 2187.0_dp, 64448.0_dp / 6561.0_dp, -212.0_dp / 729.0_dp]
    a(6, 1:5) = [9017.0_dp / 3168.0_dp, -355.0_dp / 33.0_dp, 46732.0_dp / 5247.0_dp, 49.0_dp / 176.0_dp, -5103.0_dp / 18656.0_dp]
    a(7, 1:6) = [35.0_dp / 384.0_dp, 0.0_dp, 500.0_dp / 1113.0_dp, 125.0_dp / 192.0_dp, -2187.0_dp / 6784.0_dp, 11.0_dp / 84.0_dp]
  end subroutine set_tableau

  !> Evolve v (n x n, symmetric) from s = 0 to s = sfin; u returns U_s.  t(n) >= 0: kinetic energies.
  subroutine srg_evolve_dp(n, t, v, u, sfin, tol, nstep, nrej)
    integer, intent(in) :: n
    real(dp), intent(in) :: t(n), sfin, tol
    real(dp), intent(inout) :: v(n, n)
    real(dp), intent(out) :: u(n, n)
    integer, intent(out) :: nstep, nrej
    real(dp), allocatable :: nk(:, :, :), kk(:, :, :), vs(:, :), us(:, :), lin(:, :)
    real(dp) :: s, h, err, errv, erru, vscale, fac, x, val
    integer :: i, j, p, q
    if (any(t < 0.0_dp)) stop 'srg_evolve_dp: negative kinetic energy'
    call set_tableau()
    allocate (nk(n, n, 7), kk(n, n, 7), vs(n, n), us(n, n), lin(n, n))
    !$omp parallel do private(p, q)
    do q = 1, n
      do p = 1, n
        lin(p, q) = -(t(p) - t(q))**2
      end do
    end do
    !$omp end parallel do
    u = 0.0_dp
    do i = 1, n
      u(i, i) = 1.0_dp
    end do
    vscale = max(maxval(abs(v)), tiny(1.0_dp))
    call rhs(n, t, v, u, nk(:, :, 1), kk(:, :, 1))
    s = 0.0_dp; h = min(sfin, 1.0e-6_dp); nstep = 0; nrej = 0
    do while (s < sfin * (1.0_dp - 1.0e-14_dp))
      if (nstep + nrej > maxstep .or. h /= h .or. h < 1.0e-30_dp) stop 'srg_evolve_dp: no convergence of the step control'
      h = min(h, sfin - s)
      do i = 2, 7
        !$omp parallel do private(p, q, x, val, j)
        do q = 1, n
          do p = 1, n
            x = h * lin(p, q)
            val = exp(c(i) * x) * v(p, q)
            do j = 1, i - 1
              if (a(i, j) /= 0.0_dp) val = val + h * a(i, j) * exp((c(i) - c(j)) * x) * nk(p, q, j)
            end do
            vs(p, q) = val
            val = u(p, q)
            do j = 1, i - 1
              if (a(i, j) /= 0.0_dp) val = val + h * a(i, j) * kk(p, q, j)
            end do
            us(p, q) = val
          end do
        end do
        !$omp end parallel do
        call rhs(n, t, vs, us, nk(:, :, i), kk(:, :, i))
      end do
      ! vs, us: stage 7 = the new values; error estimate from the embedded pair
      errv = 0.0_dp; erru = 0.0_dp
      !$omp parallel do private(p, q, x, val, j) reduction(max: errv, erru)
      do q = 1, n
        do p = 1, n
          x = h * lin(p, q)
          val = 0.0_dp
          do j = 1, 7
            if (e(j) /= 0.0_dp) val = val + e(j) * exp((1.0_dp - c(j)) * x) * nk(p, q, j)
          end do
          errv = max(errv, abs(h * val))
          val = 0.0_dp
          do j = 1, 7
            if (e(j) /= 0.0_dp) val = val + e(j) * kk(p, q, j)
          end do
          erru = max(erru, abs(h * val))
        end do
      end do
      !$omp end parallel do
      err = max(errv / vscale, erru)
      if (err /= err) stop 'srg_evolve_dp: not a number in the flow'
      if (err <= tol) then
        v = 0.5_dp * (vs + transpose(vs)); u = us
        nk(:, :, 1) = nk(:, :, 7); kk(:, :, 1) = kk(:, :, 7)
        s = s + h; nstep = nstep + 1
      else
        nrej = nrej + 1
      end if
      fac = 0.9_dp * (tol / max(err, 1.0e-300_dp))**0.2_dp
      h = h * min(4.0_dp, max(0.2_dp, fac))
    end do
  end subroutine srg_evolve_dp

  !> r = N(v) (symmetric), k = eta u
  subroutine rhs(n, t, v, u, r, k)
    integer, intent(in) :: n
    real(dp), intent(in) :: t(n), v(n, n), u(n, n)
    real(dp), intent(out) :: r(n, n), k(n, n)
    real(dp), allocatable :: vv(:, :), w(:, :), wtw(:, :), eta(:, :)
    integer :: p, q
    integer(i8) :: n8
    n8 = n
    allocate (vv(n, n), w(n, n), wtw(n, n), eta(n, n))
    !$omp parallel do private(p, q)
    do q = 1, n
      do p = 1, n
        w(p, q) = sqrt(t(p)) * v(p, q)
        eta(p, q) = (t(p) - t(q)) * v(p, q)
      end do
    end do
    !$omp end parallel do
    call scipy_dsyrk_64('U', 'T', n8, n8, 1.0_dp, v, n8, 0.0_dp, vv, n8)
    call scipy_dsyrk_64('U', 'T', n8, n8, 1.0_dp, w, n8, 0.0_dp, wtw, n8)
    !$omp parallel do private(p, q)
    do q = 1, n
      do p = 1, q
        r(p, q) = (t(p) + t(q)) * vv(p, q) - 2.0_dp * wtw(p, q)
        r(q, p) = r(p, q)
      end do
    end do
    !$omp end parallel do
    call scipy_dgemm_64('N', 'N', n8, n8, n8, 1.0_dp, eta, n8, u, n8, 0.0_dp, k, n8)
  end subroutine rhs
end module srg_dp
