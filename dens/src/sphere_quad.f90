!> Grids on the sphere (Lebedev-Laikov, or a product grid) and the evaluation of cubic splines.  The Lebedev-Laikov
!> grids are those of the MANTLE code (LebedevLaikovWts).  Gauss-Legendre points, the radial mesh of the kernel code
!> (map of its routine TRNS) and the spline coefficients are those of module quadrature (../../faddeev/src).
module sphere_quad
  use kinds, only: dp, pi
  use quadrature, only: gauleg
  implicit none
  private
  public :: sphere_grid, sphere_lebedev, locate, spline_eval

  !> Routine of MANTLE (compiled with 8-byte reals, ../Makefile)
  interface
    subroutine LebedevLaikovWts(thq, phiq, angwgth, nanggrid, verbosity)
      import :: dp
      real(dp), intent(out) :: thq(*), phiq(*), angwgth(*)
      integer, intent(in out) :: nanggrid
      integer, intent(in) :: verbosity
    end subroutine LebedevLaikovWts
  end interface
contains

  !> Product grid on the sphere: Gauss-Legendre in cos(theta) (nth points), equidistant in phi (nph points).
  !> Exact for spherical harmonics up to degree min(2 nth - 1, nph - 1). The weights sum to 4 pi.
  subroutine sphere_grid(nth, nph, dir, cth, phi, w)
    integer, intent(in) :: nth, nph
    real(dp), intent(out) :: dir(3, nth * nph), cth(nth * nph), phi(nth * nph), w(nth * nph)
    real(dp) :: x(nth), a(nth), st
    integer :: i, k, n
    call gauleg(nth, x, a)
    n = 0
    do i = 1, nth
      st = sqrt(max(0.0_dp, 1.0_dp - x(i)**2))
      do k = 1, nph
        n = n + 1
        cth(n) = x(i); phi(n) = 2.0_dp * pi * (k - 1) / nph
        w(n) = a(i) * 2.0_dp * pi / nph
        dir(:, n) = [st * cos(phi(n)), st * sin(phi(n)), x(i)]
      end do
    end do
  end subroutine sphere_grid

  !> Lebedev-Laikov grid with n points on the sphere: routine LebedevLaikovWts of the MANTLE code
  !> (DensityScattering/common-densities/LebedevLaikov.f, compiled here with its real constants in double
  !> precision).  n = 6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350, 434, 590, 770 or 974; the
  !> grid with n points integrates polynomials up to degree 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31,
  !> 35, 41, 47, 53.  The weights sum to 4 pi.
  subroutine sphere_lebedev(n, dir, cth, phi, w)
    integer, intent(in) :: n
    real(dp), intent(out) :: dir(3, n), cth(n), phi(n), w(n)
    integer, parameter :: nmax = 1000                    ! Nangmax of common-densities/params.def
    real(dp) :: th(nmax), ph(nmax), wt(nmax)
    integer :: ng, i
    if (n < 1 .or. n > nmax) then
      write (*, '(a,i0)') ' sphere_lebedev: no grid with this number of points: ', n
      error stop 1
    end if
    ng = n
    call LebedevLaikovWts(th, ph, wt, ng, 0)
    if (ng /= n) then
      write (*, '(a,i0,a,i0)') ' sphere_lebedev: no grid with ', n, ' points; the next one has ', ng
      error stop 1
    end if
    do i = 1, n
      cth(i) = cos(th(i)); phi(i) = ph(i); w(i) = wt(i)
      dir(:, i) = [sin(th(i)) * cos(ph(i)), sin(th(i)) * sin(ph(i)), cos(th(i))]
    end do
  end subroutine sphere_lebedev

  !> Interval index klo with x(klo) <= xv < x(klo+1) (clamped to 1..n-1).
  integer function locate(n, x, xv) result(klo)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n), xv
    integer :: khi, k
    klo = 1; khi = n
    do while (khi - klo > 1)
      k = (khi + klo) / 2
      if (x(k) > xv) then
        khi = k
      else
        klo = k
      end if
    end do
  end function locate

  !> Value of the natural cubic spline at xv, given the interval klo; y2: second derivatives from spline_setup.
  real(dp) function spline_eval(n, x, y, y2, klo, xv) result(v)
    integer, intent(in) :: n, klo
    real(dp), intent(in) :: x(n), y(n), y2(n), xv
    real(dp) :: h, a, b
    h = x(klo + 1) - x(klo)
    a = (x(klo + 1) - xv) / h; b = (xv - x(klo)) / h
    v = a * y(klo) + b * y(klo + 1) + ((a**3 - a) * y2(klo) + (b**3 - b) * y2(klo + 1)) * h * h / 6.0_dp
  end function spline_eval
end module sphere_quad
