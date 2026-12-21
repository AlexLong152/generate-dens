!> Tools for the Jacobi oscillator basis: Wigner coefficients, radial functions, and the matrices of orthogonal
!> transformations of two Jacobi momenta.
!>
!> Basis functions (momentum space, SPEC Sec. 2: Y_lm of the momentum direction, no factors i^l):
!>   phi_nlm(k) = b^(3/2) R_nl(k b) Y_lm(k^),   R_nl(x) = sqrt(2 n!/Gamma(n+l+3/2)) x^l exp(-x^2/2) L_n^(l+1/2)(x^2),
!> positive at small x.  Its coordinate-space partner is i^l (-1)^n b^(-3/2) R_nl(r/b) Y_lm(r^).
!>
!> Two coordinates: states |(n1 l1, n2 l2) L> of the dimensionless momenta (pi_1, pi_2).  For the rotation
!> R(theta) = ((c, -s), (s, c)) one has f(R pi) = exp(theta G) f(pi) with G = pi_1.grad_2 - pi_2.grad_1
!> = a_1^+.a_2 - a_2^+.a_1, which conserves the quanta N = 2 n1 + l1 + 2 n2 + l2 and L.
module ho_lib
  use kinds, only: dp
  use fastla, only: mm
  implicit none
  private
  public :: ho_init, tri, cgc, sixj, ninej, ho_radial, twoblock, twoblock_make, twoblock_gen, expm_skew, phase
  integer, parameter :: qp = selected_real_kind(30)  !< quadruple precision
  integer, parameter :: nfac = 600                   !< largest factorial of the table
  real(qp) :: lf(0:nfac)                             !< logarithms of the factorials
  logical :: ready = .false.                         !< .true. after ho_init

  !> States (n1 l1 n2 l2) with 2 n1 + l1 + 2 n2 + l2 = N coupled to L
  type twoblock
    integer :: N = 0, L = 0, d = 0                      !< quanta, total orbital angular momentum, number of states
    integer, allocatable :: n1(:), l1(:), n2(:), l2(:)  !< (d): the states
  end type twoblock
contains

  !> Table of the logarithms of the factorials (done once).
  subroutine ho_init()
    integer :: i
    if (ready) return
    lf(0) = 0.0_qp
    do i = 1, nfac
      lf(i) = lf(i - 1) + log(real(i, qp))
    end do
    ready = .true.
  end subroutine ho_init

  !> (-1)^k.
  pure real(dp) function phase(k) result(p)
    integer, intent(in) :: k
    p = 1.0_dp; if (mod(abs(k), 2) == 1) p = -1.0_dp
  end function phase

  !> Triangle condition for twice the angular momenta
  pure logical function tri(a, b, c) result(ok)
    integer, intent(in) :: a, b, c
    ok = c >= abs(a - b) .and. c <= a + b .and. mod(a + b + c, 2) == 0
  end function tri

  !> Logarithm of the triangle coefficient Delta(a b c)^2 (twice the quantum numbers).
  real(qp) function ldelta(a, b, c) result(d)
    integer, intent(in) :: a, b, c
    d = lf((a + b - c) / 2) + lf((a - b + c) / 2) + lf((-a + b + c) / 2) - lf((a + b + c) / 2 + 1)
  end function ldelta

  !> Clebsch-Gordan coefficient <j1 m1 j2 m2 | j m>; all arguments are twice the quantum numbers.  Racah's sum over k, in
  !> quadruple precision because its terms alternate in sign.  Like sixj and ninej it needs the table of ho_init.
  real(dp) function cgc(j1, m1, j2, m2, j, m) result(c)
    integer, intent(in) :: j1, m1, j2, m2, j, m
    integer :: k, k1, k2
    real(qp) :: s, pre
    c = 0.0_dp
    if (m1 + m2 /= m .or. .not. tri(j1, j2, j)) return
    if (abs(m1) > j1 .or. abs(m2) > j2 .or. abs(m) > j) return
    if (mod(j1 + m1, 2) /= 0 .or. mod(j2 + m2, 2) /= 0 .or. mod(j + m, 2) /= 0) return
    pre = 0.5_qp * (log(real(j + 1, qp)) + ldelta(j1, j2, j) + lf((j + m) / 2) + lf((j - m) / 2) + lf((j1 - m1) / 2) &
          + lf((j1 + m1) / 2) + lf((j2 - m2) / 2) + lf((j2 + m2) / 2))
    k1 = max(0, (j2 - j - m1) / 2, (j1 - j + m2) / 2)
    k2 = min((j1 + j2 - j) / 2, (j1 - m1) / 2, (j2 + m2) / 2)
    s = 0.0_qp
    do k = k1, k2
      s = s + (1 - 2 * mod(k, 2)) * exp(pre - lf(k) - lf((j1 + j2 - j) / 2 - k) - lf((j1 - m1) / 2 - k) &
          - lf((j2 + m2) / 2 - k) - lf((j - j2 + m1) / 2 + k) - lf((j - j1 - m2) / 2 + k))
    end do
    c = real(s, dp)
  end function cgc

  !> 6j symbol {a b c; d e f}; twice the quantum numbers.
  real(dp) function sixj(a, b, c, d, e, f) result(w)
    integer, intent(in) :: a, b, c, d, e, f
    integer :: k, k1, k2
    real(qp) :: s, pre
    w = 0.0_dp
    if (.not. (tri(a, b, c) .and. tri(a, e, f) .and. tri(d, b, f) .and. tri(d, e, c))) return
    pre = 0.5_qp * (ldelta(a, b, c) + ldelta(a, e, f) + ldelta(d, b, f) + ldelta(d, e, c))
    k1 = max(a + b + c, a + e + f, d + b + f, d + e + c) / 2
    k2 = min(a + b + d + e, b + c + e + f, a + c + d + f) / 2
    s = 0.0_qp
    do k = k1, k2
      s = s + (1 - 2 * mod(k, 2)) * exp(pre + lf(k + 1) - lf(k - (a + b + c) / 2) - lf(k - (a + e + f) / 2) &
          - lf(k - (d + b + f) / 2) - lf(k - (d + e + c) / 2) - lf((a + b + d + e) / 2 - k) &
          - lf((b + c + e + f) / 2 - k) - lf((a + c + d + f) / 2 - k))
    end do
    w = real(s, dp)
  end function sixj

  !> 9j symbol {a b c; d e f; g h i}; twice the quantum numbers.  Sum over x of (-1)^(2x) (2x + 1) times three 6j symbols;
  !> the loop variable is 2x.
  real(dp) function ninej(a, b, c, d, e, f, g, h, i) result(w)
    integer, intent(in) :: a, b, c, d, e, f, g, h, i
    integer :: x, x1, x2
    w = 0.0_dp
    if (.not. (tri(a, b, c) .and. tri(d, e, f) .and. tri(g, h, i) .and. tri(a, d, g) .and. tri(b, e, h) .and. tri(c, f, i))) return
    x1 = max(abs(a - i), abs(d - h), abs(b - f)); x2 = min(a + i, d + h, b + f)
    do x = x1, x2, 2
      w = w + phase(x) * (x + 1) * sixj(a, b, c, f, i, x) * sixj(d, e, f, b, x, h) * sixj(g, h, i, x, a, d)
    end do
  end function ninej

  !> R_nl(x), n = 0 .. nmax, by upward recurrence in n of the normalised functions
  subroutine ho_radial(nmax, l, x, r)
    integer, intent(in) :: nmax, l
    real(dp), intent(in) :: x
    real(dp), intent(out) :: r(0:nmax)
    real(dp) :: al, y
    integer :: n
    al = l + 0.5_dp; y = x * x
    ! only R_n0 is not zero at x = 0; there R_n0/R_(n-1)0 = sqrt((n + 1/2)/n)
    if (x <= 0.0_dp) then
      r = 0.0_dp
      if (l == 0) then
        r(0) = sqrt(2.0_dp / gamma(1.5_dp))
        do n = 1, nmax
          r(n) = r(n - 1) * sqrt((n + al) / n)
        end do
      end if
      return
    end if
    r(0) = exp(0.5_dp * (log(2.0_dp) - log_gamma(al + 1.0_dp)) + l * log(x) - 0.5_dp * y)
    if (nmax >= 1) r(1) = (1.0_dp + al - y) / sqrt(al + 1.0_dp) * r(0)
    do n = 1, nmax - 1
      r(n + 1) = ((2 * n + 1 + al - y) * r(n) - sqrt(n * (n + al)) * r(n - 1)) / sqrt((n + 1) * (n + al + 1.0_dp))
    end do
  end subroutine ho_radial

  !> States (n1 l1, n2 l2) L of two oscillators with 2 n1 + l1 + 2 n2 + l2 = N; l1max and l2max limit l1 and l2.
  subroutine twoblock_make(N, L, b, l1max, l2max)
    integer, intent(in) :: N, L
    type(twoblock), intent(out) :: b
    integer, intent(in), optional :: l1max, l2max
    integer :: pass, l1, l2, n1, k, m1, m2
    m1 = N; m2 = N
    if (present(l1max)) m1 = min(N, l1max)
    if (present(l2max)) m2 = min(N, l2max)
    b%N = N; b%L = L
    do pass = 1, 2
      k = 0
      do l1 = 0, m1
        do l2 = abs(l1 - L), min(l1 + L, N - l1, m2)
          if (mod(N - l1 - l2, 2) /= 0) cycle
          do n1 = 0, (N - l1 - l2) / 2
            k = k + 1
            if (pass == 2) then
              b%n1(k) = n1; b%l1(k) = l1; b%l2(k) = l2; b%n2(k) = (N - l1 - l2) / 2 - n1
            end if
          end do
        end do
      end do
      if (pass == 1) then
        b%d = k
        allocate (b%n1(k), b%l1(k), b%n2(k), b%l2(k))
      end if
    end do
  end subroutine twoblock_make

  !> Reduced matrix element <n' l' || x || n l> of the dimensionless momentum (Edmonds), 0 unless the quanta differ by one
  pure real(dp) function redx(np, lp, n, l) result(x)
    integer, intent(in) :: np, lp, n, l
    x = 0.0_dp
    if (lp == l + 1) then
      if (np == n) x = sqrt(l + 1.0_dp) * sqrt(n + l + 1.5_dp)
      if (np == n - 1) x = -sqrt(l + 1.0_dp) * sqrt(real(n, dp))
    else if (lp == l - 1) then
      if (np == n) x = -sqrt(real(l, dp)) * sqrt(n + l + 0.5_dp)
      if (np == n + 1) x = sqrt(real(l, dp)) * sqrt(n + 1.0_dp)
    end if
  end function redx

  !> Generator G = a_1^+.a_2 - a_2^+.a_1 in the block b (needs the complete block, no cut in l1, l2)
  subroutine twoblock_gen(b, g)
    type(twoblock), intent(in) :: b
    real(dp), intent(out) :: g(b%d, b%d)
    integer :: i, f, e1i, e1f
    real(dp) :: v
    ! elements of a_1^+.a_2, which moves one quantum from the second momentum to the first; between such states a^+ and a
    ! are sqrt(2) times the momentum, hence the factor 2
    g = 0.0_dp
    !$omp parallel do private(i, f, e1i, e1f, v) schedule(dynamic, 16)
    do i = 1, b%d
      e1i = 2 * b%n1(i) + b%l1(i)
      do f = 1, b%d
        e1f = 2 * b%n1(f) + b%l1(f)
        if (e1f /= e1i + 1) cycle
        if (abs(b%l1(f) - b%l1(i)) /= 1 .or. abs(b%l2(f) - b%l2(i)) /= 1) cycle
        v = 2.0_dp * phase(b%l1(i) + b%l2(f) + b%L) * sixj(2 * b%l1(f), 2 * b%l2(f), 2 * b%L, 2 * b%l2(i), 2 * b%l1(i), 2) &
            * redx(b%n1(f), b%l1(f), b%n1(i), b%l1(i)) * redx(b%n2(f), b%l2(f), b%n2(i), b%l2(i))
        g(f, i) = v
      end do
    end do
    !$omp end parallel do
    ! a_2^+.a_1 is the transpose
    g = g - transpose(g)
  end subroutine twoblock_gen

  !> e = exp(theta g) for an antisymmetric matrix g (scaling and squaring, Taylor series)
  subroutine expm_skew(theta, g, e)
    real(dp), intent(in) :: theta, g(:, :)
    real(dp), intent(out) :: e(:, :)
    real(dp), allocatable :: a(:, :), t(:, :), w(:, :)
    real(dp) :: nrm
    integer :: d, s, k, i
    d = size(g, 1)
    if (d == 0) return
    allocate (a(d, d), t(d, d), w(d, d))
    ! the scaled matrix has a norm of at most 1/4, for which 16 terms of the series are converged in double precision
    nrm = abs(theta) * maxval(sum(abs(g), dim=1))
    s = 0
    do while (nrm / 2.0_dp**s > 0.25_dp)
      s = s + 1
    end do
    a = theta / 2.0_dp**s * g
    e = 0.0_dp; t = 0.0_dp
    do i = 1, d
      e(i, i) = 1.0_dp; t(i, i) = 1.0_dp
    end do
    do k = 1, 16
      call mm(t, a, w)
      t = w / k
      e = e + t
    end do
    do k = 1, s
      call mm(e, e, w)
      e = w
    end do
  end subroutine expm_skew
end module ho_lib
