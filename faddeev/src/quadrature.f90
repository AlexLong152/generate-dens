!> Quadrature: Gauss-Legendre points and the radial mesh of the kernel code (hyperbolic + linear map); second
!> derivatives of the natural cubic spline.
module quadrature
  use kinds, only: dp, pi
  implicit none
  private
  public :: gauleg, radial_mesh, spline_setup
contains

  !> Gauss-Legendre points x and weights w on [-1,1].
  subroutine gauleg(n, x, w)
    integer, intent(in) :: n
    real(dp), intent(out) :: x(n), w(n)
    integer :: i, j, it
    real(dp) :: z, z1, p1, p2, p3, pp
    ! Newton iteration for the i-th zero of P_n (p1 = P_n, p2 = P_(n-1), pp = derivative); the zeros are symmetric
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

  !> Radial mesh with the mapping used by the kernel code (routine TRNS): np1 points on (0,p2) by the
  !> hyperbolic map x -> (1+x)/(1/p1-(1/p1-2/p2)x), half of them below p1, and np2 points on (p2,p3) linearly.
  subroutine radial_mesh(np1, np2, p1, p2, p3, xp, ap)
    integer, intent(in) :: np1, np2
    real(dp), intent(in) :: p1, p2, p3
    real(dp), intent(out) :: xp(np1 + np2), ap(np1 + np2)
    real(dp) :: x(max(np1, np2)), a(max(np1, np2)), xx
    integer :: i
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

  !> Natural cubic spline: second derivatives y2 of y(x), x ascending.
  subroutine spline_setup(n, x, y, y2)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n), y(n)
    real(dp), intent(out) :: y2(n)
    real(dp) :: u(n), sig, p
    integer :: i
    ! tridiagonal system of the continuity conditions: elimination, then back substitution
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

end module quadrature
