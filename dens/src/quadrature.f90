!> Quadrature: the radial mesh of the kernel code (Gauss-Legendre with a hyperbolic + linear map) and grids on the
!> sphere (Lebedev-Laikov, or a product grid); cubic splines.  The Lebedev-Laikov grids are those of the MANTLE code
!> (LebedevLaikovWts); the radial map is that of its routine TRNS, which can also be called directly.
module quadrature
  use kinds
  implicit none
  private
  public :: radial_mesh, sphere_grid, sphere_lebedev, spline_setup, locate, spline_eval
  logical :: radial_mantle = .false.     ! radial_mesh: .true. = routine TRNS of MANTLE as it is (its Gauss-Legendre
                                         ! iteration stops at 1e-8: weights accurate to about 1e-7)

  !> The two routines of MANTLE (compiled with 8-byte reals, ../Makefile)
  interface
    subroutine TRNS(np1, np2, np, p1, p2, p3, xp, ap)
      import :: dp
      integer :: np1, np2, np
      real(dp) :: p1, p2, p3, xp(np), ap(np)
    end subroutine TRNS
    subroutine LebedevLaikovWts(thq, phiq, angwgth, nanggrid, verbosity)
      import :: dp
      real(dp), intent(out) :: thq(*), phiq(*), angwgth(*)
      integer, intent(inout) :: nanggrid
      integer, intent(in) :: verbosity
    end subroutine LebedevLaikovWts
  end interface
contains

  !> Gauss-Legendre points x and weights w on [-1,1].
  subroutine gauleg(n, x, w)
    integer, intent(in) :: n
    real(dp), intent(out) :: x(n), w(n)
    integer :: i, j, it
    real(dp) :: z, z1, p1, p2, p3, pp
    do i = 1, (n + 1) / 2
      z = cos(pi * (i - 0.25_dp) / (n + 0.5_dp))
      do it = 1, 100
        p1 = 1.0_dp; p2 = 0.0_dp
        do j = 1, n
          p3 = p2; p2 = p1
          p1 = ((2.0_dp * j - 1.0_dp) * z * p2 - (j - 1.0_dp) * p3) / j
        end do
        pp = n * (z * p1 - p2) / (z * z - 1.0_dp)
        z1 = z; z = z1 - p1 / pp
        if (abs(z - z1) < 1.0e-15_dp) exit
      end do
      x(i) = -z; x(n + 1 - i) = z
      w(i) = 2.0_dp / ((1.0_dp - z * z) * pp * pp); w(n + 1 - i) = w(i)
    end do
  end subroutine gauleg

  !> With radial_mantle = .true. the mesh is that of the routine TRNS itself (common-densities/andreasquads.f).
  !> Radial mesh with the mapping used by the kernel code (routine TRNS): np1 points on (0,p2) by the
  !> hyperbolic map x -> (1+x)/(1/p1-(1/p1-2/p2)x), half of them below p1, and np2 points on (p2,p3) linearly.
  subroutine radial_mesh(np1, np2, p1, p2, p3, xp, ap)
    integer, intent(in) :: np1, np2
    real(dp), intent(in) :: p1, p2, p3
    real(dp), intent(out) :: xp(np1 + np2), ap(np1 + np2)
    real(dp) :: x(max(np1, np2)), a(max(np1, np2)), xx
    integer :: i
    if (radial_mantle) then
      call TRNS(np1, np2, np1 + np2, p1, p2, p3, xp, ap)
      return
    end if
    call gauleg(np1, x, a)
    do i = 1, np1
      xx = 1.0_dp / p1 - (1.0_dp / p1 - 2.0_dp / p2) * x(i)
      xp(i) = (1.0_dp + x(i)) / xx
      ap(i) = (2.0_dp / p1 - 2.0_dp / p2) * a(i) / xx**2
    end do
    if (np2 > 0) then
      call gauleg(np2, x, a)
      do i = 1, np2
        xp(np1 + i) = 0.5_dp * (p3 + p2) + 0.5_dp * (p3 - p2) * x(i)
        ap(np1 + i) = 0.5_dp * (p3 - p2) * a(i)
      end do
    end if
  end subroutine radial_mesh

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
  !> (DensityScattering/twobodyvia2Ndensity/LebedevLaikov.f, compiled here with its real constants in double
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
      stop 1
    end if
    ng = n
    call LebedevLaikovWts(th, ph, wt, ng, 0)
    if (ng /= n) then
      write (*, '(a,i0,a,i0)') ' sphere_lebedev: no grid with ', n, ' points; the next one has ', ng
      stop 1
    end if
    do i = 1, n
      cth(i) = cos(th(i)); phi(i) = ph(i); w(i) = wt(i)
      dir(:, i) = [sin(th(i)) * cos(ph(i)), sin(th(i)) * sin(ph(i)), cos(th(i))]
    end do
  end subroutine sphere_lebedev

  !> Natural cubic spline: second derivatives y2 of y(x), x ascending.
  subroutine spline_setup(n, x, y, y2)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n), y(n)
    real(dp), intent(out) :: y2(n)
    real(dp) :: u(n), sig, p
    integer :: i
    y2(1) = 0.0_dp; u(1) = 0.0_dp
    do i = 2, n - 1
      sig = (x(i) - x(i - 1)) / (x(i + 1) - x(i - 1))
      p = sig * y2(i - 1) + 2.0_dp
      y2(i) = (sig - 1.0_dp) / p
      u(i) = (6.0_dp * ((y(i + 1) - y(i)) / (x(i + 1) - x(i)) - (y(i) - y(i - 1)) / (x(i) - x(i - 1))) &
              / (x(i + 1) - x(i - 1)) - sig * u(i - 1)) / p
    end do
    y2(n) = 0.0_dp
    do i = n - 1, 1, -1
      y2(i) = y2(i) * y2(i + 1) + u(i)
    end do
  end subroutine spline_setup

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

  !> Value of the spline at xv, given the interval klo.
  real(dp) function spline_eval(n, x, y, y2, klo, xv) result(v)
    integer, intent(in) :: n, klo
    real(dp), intent(in) :: x(n), y(n), y2(n), xv
    real(dp) :: h, a, b
    h = x(klo + 1) - x(klo)
    a = (x(klo + 1) - xv) / h; b = (xv - x(klo)) / h
    v = a * y(klo) + b * y(klo + 1) + ((a**3 - a) * y2(klo) + (b**3 - b) * y2(klo + 1)) * h * h / 6.0_dp
  end function spline_eval
end module quadrature
