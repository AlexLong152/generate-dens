!> Similarity renormalisation group flow of a two-nucleon partial-wave block on a momentum mesh,
!>
!>   dH_s/ds = [eta_s, H_s],   eta_s = [T, H_s],   H_s = T + V_s = U_s H_0 U_s^dagger,   dU_s/ds = eta_s U_s,
!>
!> in units hbar^2/m = 1 (T = p^2 in fm^-2, s in fm^4, lambda = s^(-1/4) in fm^-1), as in Bogner, Furnstahl, Perry,
!> Phys. Rev. C 75, 061001 (2007).  The equation for U is the one that belongs to H_s = U H_0 U^dagger and to eq. (8)
!> of the supplement of Sun, Le, Meissner, Nogga, arXiv:2512.15454 (d U^dagger/ds = -U^dagger eta); eq. (3) of the
!> supplement prints the factors in the other order.
!>
!> Representation: the orthonormal discrete states |i> = |p_i l_i> p_i sqrt(w_i), so that with f_i = p_i sqrt(w_i)
!>   v(i, j) = f_i V(p_i l_i, p_j l_j) f_j / (hbar^2/m),   <p_i l_i| U |p_j l_j> = u(i, j) / (f_i f_j),
!> and v, u are ordinary real matrices (v symmetric, u orthogonal).  Elementwise the flow of the potential is
!>   dv_ij/ds = -(T_i - T_j)^2 v_ij + sum_k (T_i + T_j - 2 T_k) v_ik v_kj,     eta_ij = (T_i - T_j) v_ij.
!> The first (linear, stiff) term is integrated exactly (integrating-factor Runge-Kutta of fourth order); the step
!> is controlled by step doubling.
module srg_flow
  use kinds, only: dp
  use lapack_interfaces, only: dgemm
  implicit none
  private
  public :: srg_evolve

  integer :: srg_rhs_count = 0          !< evaluations of the right-hand side in the current srg_evolve of this thread
  integer, parameter :: maxstep = 1000000   !< limit of the number of accepted and rejected steps
  !$omp threadprivate(srg_rhs_count)

contains

  !> Evolve v (n x n, symmetric) from s = 0 to s = sfin; u returns U_s (u = 1 at s = 0).  t(n): kinetic energies.  The
  !> basis may be any one in which T is diagonal: ../../directphi/src/a3_srg_t.f90 evolves three-nucleon matrices with it.
  !> tol: bound of the estimated error of a step, relative to the largest |v| at s = 0 for v, absolute for u.
  !> nstep, nrej: accepted and rejected steps; nrhs: evaluations of the right-hand side.
  subroutine srg_evolve(n, t, v, u, sfin, tol, nstep, nrej, nrhs)
    integer, intent(in) :: n
    real(dp), intent(in) :: t(n), sfin, tol
    real(dp), intent(inout) :: v(n, n)
    real(dp), intent(out) :: u(n, n)
    integer, intent(out) :: nstep, nrej
    integer, intent(out), optional :: nrhs
    real(dp), allocatable :: lin(:, :), v1(:, :), u1(:, :), vh(:, :), uh(:, :), v2(:, :), u2(:, :)
    real(dp) :: s, h, err, vscale, fac
    integer :: i, j
    allocate (lin(n, n), v1(n, n), u1(n, n), vh(n, n), uh(n, n), v2(n, n), u2(n, n))
    srg_rhs_count = 0
    do j = 1, n
      do i = 1, n
        lin(i, j) = -(t(i) - t(j))**2
      end do
    end do
    u = 0.0_dp
    do i = 1, n
      u(i, i) = 1.0_dp
    end do
    vscale = max(maxval(abs(v)), tiny(1.0_dp))
    s = 0.0_dp; h = min(sfin, 1.0e-6_dp); nstep = 0; nrej = 0
    do while (s < sfin * (1.0_dp - 1.0e-14_dp))
      if (nstep + nrej > maxstep .or. h /= h .or. h < 1.0e-30_dp) error stop 'srg_evolve: no convergence of the step control'
      h = min(h, sfin - s)
      ! one step of length h and two of length h/2; their difference gives the error of the step
      call step(n, t, lin, v, u, h, v1, u1)
      call step(n, t, lin, v, u, 0.5_dp * h, vh, uh)
      call step(n, t, lin, vh, uh, 0.5_dp * h, v2, u2)
      err = max(maxval(abs(v2 - v1)) / vscale, maxval(abs(u2 - u1)))
      if (err /= err) error stop 'srg_evolve: not a number in the flow'
      if (err <= tol) then
        ! accepted; (v2 - v1)/15 is the leading error of v2 for a method of fourth order
        v = v2 + (v2 - v1) / 15.0_dp
        u = u2 + (u2 - u1) / 15.0_dp
        s = s + h; nstep = nstep + 1
      else
        nrej = nrej + 1
      end if
      ! the error of a step grows as h^5; the step length changes by a factor between 0.2 and 4
      fac = 0.9_dp * (tol / max(err, 1.0e-300_dp))**0.2_dp
      h = h * min(4.0_dp, max(0.2_dp, fac))
    end do
    ! remove the rounding asymmetry of v
    v = 0.5_dp * (v + transpose(v))
    if (present(nrhs)) nrhs = srg_rhs_count
  end subroutine srg_evolve

  !> One step of length h for (v, u); lin(i, j) = -(T_i - T_j)^2, results vn, un.
  subroutine step(n, t, lin, v, u, h, vn, un)
    integer, intent(in) :: n
    real(dp), intent(in) :: t(n), lin(n, n), v(n, n), u(n, n), h
    real(dp), intent(out) :: vn(n, n), un(n, n)
    real(dp), allocatable :: e1(:, :), e2(:, :), a(:, :), b(:, :), c(:, :), d(:, :), va(:, :), vb(:, :), vc(:, :)
    real(dp), allocatable :: k1(:, :), k2(:, :), k3(:, :), k4(:, :), w(:, :)
    allocate (e1(n, n), e2(n, n), a(n, n), b(n, n), c(n, n), d(n, n), va(n, n), vb(n, n), vc(n, n))
    allocate (k1(n, n), k2(n, n), k3(n, n), k4(n, n), w(n, n))
    ! integrating factors exp(lin h/2), exp(lin h) of the elements; a ... d: quadratic term at the four stages
    e1 = exp(0.5_dp * h * lin); e2 = e1 * e1
    call nonlin(n, t, v, a)
    va = e1 * (v + 0.5_dp * h * a)
    call nonlin(n, t, va, b)
    vb = e1 * v + 0.5_dp * h * b
    call nonlin(n, t, vb, c)
    vc = e2 * v + h * e1 * c
    call nonlin(n, t, vc, d)
    vn = e2 * v + (h / 6.0_dp) * (e2 * a + 2.0_dp * e1 * (b + c) + d)
    ! transformation: classical Runge-Kutta with the stage values of v
    call eta_times(n, t, v, u, k1)
    w = u + 0.5_dp * h * k1
    call eta_times(n, t, va, w, k2)
    w = u + 0.5_dp * h * k2
    call eta_times(n, t, vb, w, k3)
    w = u + h * k3
    call eta_times(n, t, vc, w, k4)
    un = u + (h / 6.0_dp) * (k1 + 2.0_dp * (k2 + k3) + k4)
  end subroutine step

  !> r_ij = sum_k (T_i + T_j - 2 T_k) v_ik v_kj
  subroutine nonlin(n, t, v, r)
    integer, intent(in) :: n
    real(dp), intent(in) :: t(n), v(n, n)
    real(dp), intent(out) :: r(n, n)
    real(dp), allocatable :: vv(:, :), vt(:, :), vtv(:, :)
    integer :: i, j
    allocate (vv(n, n), vt(n, n), vtv(n, n))
    ! vv = V V, vtv = V T V
    do j = 1, n
      vt(:, j) = v(:, j) * t(j)
    end do
    call dgemm('N', 'N', n, n, n, 1.0_dp, v, n, v, n, 0.0_dp, vv, n)
    call dgemm('N', 'N', n, n, n, 1.0_dp, vt, n, v, n, 0.0_dp, vtv, n)
    do j = 1, n
      do i = 1, n
        r(i, j) = (t(i) + t(j)) * vv(i, j) - 2.0_dp * vtv(i, j)
      end do
    end do
    srg_rhs_count = srg_rhs_count + 1
  end subroutine nonlin

  !> r = eta u with eta_ij = (T_i - T_j) v_ij
  subroutine eta_times(n, t, v, u, r)
    integer, intent(in) :: n
    real(dp), intent(in) :: t(n), v(n, n), u(n, n)
    real(dp), intent(out) :: r(n, n)
    real(dp), allocatable :: eta(:, :)
    integer :: i, j
    allocate (eta(n, n))
    do j = 1, n
      do i = 1, n
        eta(i, j) = (t(i) - t(j)) * v(i, j)
      end do
    end do
    call dgemm('N', 'N', n, n, n, 1.0_dp, eta, n, u, n, 0.0_dp, r, n)
  end subroutine eta_times

end module srg_flow
