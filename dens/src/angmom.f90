!> Angular momentum: Clebsch-Gordan coefficients (arguments are twice the quantum numbers; from the MANTLE module
!> clebsch) and spherical harmonics with the Condon-Shortley phase.
module angmom
  use kinds
  use clebsch, only: mantle_cg => CG, initclebsch
  implicit none
  private
  public :: angmom_init, cg, ylm, ylm_table, direction, lmax_y
  integer, parameter :: lmax_y = 16                    ! largest l of ylm_table
  real(dp) :: fac(0:60), ynrm(0:lmax_y, 0:lmax_y)
  logical :: ready = .false.
contains

  subroutine angmom_init()
    integer :: i, l, m
    fac(0) = 1.0_dp
    do i = 1, 60
      fac(i) = fac(i - 1) * i
    end do
    ynrm = 0.0_dp
    do l = 0, lmax_y
      do m = 0, l
        ynrm(l, m) = sqrt((2 * l + 1) / (4.0_dp * pi) * fac(l - m) / fac(l + m))
      end do
    end do
    call initclebsch()
    ready = .true.
  end subroutine angmom_init

  !> <j1 m1 j2 m2 | j m>; every argument is twice the physical value.  The value is that of the function CG of the
  !> MANTLE density modules (common-densities/density-modules/clebsch.F); the selection rules are tested here, since
  !> CG does not test that j1 + m1, j2 + m2, j + m and j1 + j2 + j are even.
  real(dp) function cg(j1, m1, j2, m2, j, m) result(c)
    integer, intent(in) :: j1, m1, j2, m2, j, m
    c = 0.0_dp
    if (.not. ready) call angmom_init()
    if (m1 + m2 /= m) return
    if (j < abs(j1 - j2) .or. j > j1 + j2 .or. mod(j1 + j2 + j, 2) /= 0) return
    if (abs(m1) > j1 .or. abs(m2) > j2 .or. abs(m) > j) return
    if (mod(j1 + m1, 2) /= 0 .or. mod(j2 + m2, 2) /= 0 .or. mod(j + m, 2) /= 0) return
    c = mantle_cg(j1, j2, j, m1, m2, m)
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
    nrm = sqrt((2 * l + 1) / (4.0_dp * pi) * fac(l - ma) / fac(l + ma))
    y = (-1.0_dp)**ma * nrm * pll * exp(ci * ma * phi)
    if (m < 0) y = (-1.0_dp)**ma * conjg(y)
  end function ylm

  !> All Y_lm with l <= lmax (<= lmax_y) for one direction: y(l, m) = ylm(l, m, cth, phi).  angmom_init must have
  !> been called (the routine is meant for inner loops and does not test it).
  subroutine ylm_table(lmax, cth, phi, y)
    integer, intent(in) :: lmax
    real(dp), intent(in) :: cth, phi
    complex(dp), intent(out) :: y(0:lmax, -lmax:lmax)
    real(dp) :: st, pmm, p0, p1, pll, sgn
    complex(dp) :: e, em
    integer :: l, m
    y = (0.0_dp, 0.0_dp)
    st = sqrt(max(0.0_dp, 1.0_dp - cth * cth))
    e = cmplx(cos(phi), sin(phi), dp); em = (1.0_dp, 0.0_dp)
    pmm = 1.0_dp; sgn = 1.0_dp
    do m = 0, lmax
      if (m > 0) then
        pmm = pmm * (2 * m - 1) * st; em = em * e; sgn = -sgn
      end if
      p0 = 0.0_dp; p1 = 0.0_dp
      do l = m, lmax
        if (l == m) then
          pll = pmm
        else if (l == m + 1) then
          pll = cth * (2 * m + 1) * p1
        else
          pll = (cth * (2 * l - 1) * p1 - (l + m - 1) * p0) / (l - m)
        end if
        p0 = p1; p1 = pll
        y(l, m) = sgn * ynrm(l, m) * pll * em
        if (m > 0) y(l, -m) = sgn * conjg(y(l, m))
      end do
    end do
  end subroutine ylm_table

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
