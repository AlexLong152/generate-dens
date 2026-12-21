!> Angular momentum: Clebsch-Gordan coefficients (arguments are twice the quantum numbers) and spherical
!> harmonics with the Condon-Shortley phase.
module angmom
  use kinds, only: dp, pi, ci
  implicit none
  private
  public :: angmom_init, cg, ylm, direction
  real(dp) :: fac(0:60)   !< fac(n) = n!; it limits cg to (j1 + j2 + j)/2 + 1 <= 60 and ylm to l + |m| <= 60
  logical :: ready = .false.  !< table fac filled
contains

  !> Table of factorials.  cg and ylm call it on first use; a program with OpenMP regions calls it once before them.
  subroutine angmom_init()
    integer :: i
    !$omp critical (angmom_factorials)
    if (.not. ready) then
      fac(0) = 1.0_dp
      do i = 1, 60
        fac(i) = fac(i - 1) * i
      end do
      ready = .true.
    end if
    !$omp end critical (angmom_factorials)
  end subroutine angmom_init

  !> <j1 m1 j2 m2 | j m> from the sum formula of Racah; every argument is twice the physical value.  Zero if a
  !> selection rule is violated.
  real(dp) function cg(j1, m1, j2, m2, j, m) result(c)
    integer, intent(in) :: j1, m1, j2, m2, j, m
    integer :: k, kmin, kmax
    real(dp) :: s
    c = 0.0_dp
    if (.not. ready) call angmom_init()
    if (m1 + m2 /= m) return
    if (j < abs(j1 - j2) .or. j > j1 + j2 .or. mod(j1 + j2 + j, 2) /= 0) return
    if (abs(m1) > j1 .or. abs(m2) > j2 .or. abs(m) > j) return
    if (mod(j1 + m1, 2) /= 0 .or. mod(j2 + m2, 2) /= 0 .or. mod(j + m, 2) /= 0) return
    ! terms without a factorial of a negative number
    kmin = max(0, (j2 - j - m1) / 2, (j1 - j + m2) / 2)
    kmax = min((j1 + j2 - j) / 2, (j1 - m1) / 2, (j2 + m2) / 2)
    s = 0.0_dp
    do k = kmin, kmax
      s = s + (-1.0_dp)**k / (fac(k) * fac((j1 + j2 - j) / 2 - k) * fac((j1 - m1) / 2 - k) * fac((j2 + m2) / 2 - k) &
              * fac((j - j2 + m1) / 2 + k) * fac((j - j1 - m2) / 2 + k))
    end do
    c = s * sqrt((j + 1.0_dp) * fac((j + j1 - j2) / 2) * fac((j - j1 + j2) / 2) * fac((j1 + j2 - j) / 2) &
                 / fac((j1 + j2 + j) / 2 + 1)) &
          * sqrt(fac((j + m) / 2) * fac((j - m) / 2) * fac((j1 - m1) / 2) * fac((j1 + m1) / 2) &
                 * fac((j2 - m2) / 2) * fac((j2 + m2) / 2))
  end function cg

  !> Spherical harmonic Y_lm for the direction (cos(theta), phi); l, m are the physical values.
  complex(dp) function ylm(l, m, cth, phi) result(y)
    integer, intent(in) :: l, m
    real(dp), intent(in) :: cth, phi
    integer :: ma, ll, i
    real(dp) :: pmm, pmmp1, pll, st, nrm
    if (.not. ready) call angmom_init()
    y = (0.0_dp, 0.0_dp)
    ma = abs(m)
    if (ma > l) return
    ! associated Legendre function by the recurrence in l, started with P_m^m = (2m - 1)!! sin^m(theta)
    st = sqrt(max(0.0_dp, 1.0_dp - cth * cth))
    pmm = 1.0_dp
    do i = 1, ma
      pmm = pmm * (2 * i - 1) * st
    end do
    if (l == ma) then
      pll = pmm
    else
      pmmp1 = cth * (2 * ma + 1) * pmm
      pll = pmmp1
      do ll = ma + 2, l
        pll = (cth * (2 * ll - 1) * pmmp1 - (ll + ma - 1) * pmm) / (ll - ma)
        pmm = pmmp1; pmmp1 = pll
      end do
    end if
    ! the factor (-1)^m is the Condon-Shortley phase; Y_l,-m = (-1)^m conjg(Y_lm)
    nrm = sqrt((2 * l + 1) / (4.0_dp * pi) * fac(l - ma) / fac(l + ma))
    y = (-1.0_dp)**ma * nrm * pll * exp(ci * ma * phi)
    if (m < 0) y = (-1.0_dp)**ma * conjg(y)
  end function ylm

  !> Magnitude and direction of a vector; for the null vector the direction is the z axis.
  subroutine direction(v, r, cth, phi)
    real(dp), intent(in) :: v(3)
    real(dp), intent(out) :: r, cth, phi
    r = sqrt(sum(v * v))
    if (r > 0.0_dp) then
      cth = max(-1.0_dp, min(1.0_dp, v(3) / r))
      phi = atan2(v(2), v(1))
    else
      cth = 1.0_dp; phi = 0.0_dp
    end if
  end subroutine direction
end module angmom
