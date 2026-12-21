!> Angular momentum for the densities: Clebsch-Gordan coefficients with the values of the MANTLE module clebsch
!> (arguments are twice the quantum numbers) and tables of spherical harmonics (Condon-Shortley phase).  ylm and
!> direction are those of module angmom (../../faddeev/src) and are passed on.
module angmom_mantle
  use kinds, only: dp, pi
  use angmom, only: ylm, direction, angmom_base_init => angmom_init
  use clebsch, only: mantle_cg => CG, initclebsch
  implicit none
  private
  public :: angmom_init, cg, ylm, ylm_table, direction, lmax_y
  integer, parameter :: lmax_y = 16                     !< largest l of ylm_table
  real(dp) :: ynrm(0:lmax_y, 0:lmax_y)   !< ynrm(l, m) = sqrt((2l+1)/(4 pi) (l-m)!/(l+m)!), m >= 0
  logical :: ready = .false.             !< .true. after angmom_init
contains

  !> Tables of this module and of the MANTLE module.  cg calls it on first use; a program calls it once before
  !> its OpenMP regions (ylm_table does not test it).
  subroutine angmom_init()
    integer :: i, l, m
    real(dp) :: fac(0:60)
    call angmom_base_init()
    !$omp critical (angmom_mantle_tables)
    if (.not. ready) then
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
    end if
    !$omp end critical (angmom_mantle_tables)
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
    ! associated Legendre functions by upward recurrence in l from (2m-1)!! sin^m(theta); sgn = (-1)^m is the
    ! Condon-Shortley phase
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
        ! Y_{l,-m} = (-1)^m conj(Y_lm)
        if (m > 0) y(l, -m) = sgn * conjg(y(l, m))
      end do
    end do
  end subroutine ylm_table

end module angmom_mantle
