!> Local interpolation on a non-uniform mesh. A value f(xv) is represented as sum_k w(k) f(x(i0+k-1)), k = 1..ns.
!> mode = 1: cubic Hermite polynomial on the interval with the derivatives at its ends taken from the
!>           parabola through three neighbouring points (4 points);
!>        4, 6, 8: Lagrange polynomial through that many neighbouring points (interp_default = 6).
!> The mode is an argument of every routine: the module holds no state.  The routines do not test it: a program that reads
!> the mode from its input asks interp_known first.
!> Beyond the last mesh point the function is taken to be zero (i0 = 0); below the first point the polynomial of
!> the first interval is continued.  The mesh must have at least as many points as the stencil.
module interp
  use kinds, only: dp
  implicit none
  private
  public :: interp_known, stencil_size, stencil, deriv_stencil, nsmax, interp_default
  integer, parameter :: nsmax = 8           !< points of the largest stencil
  integer, parameter :: interp_default = 6  !< mode used if the input does not set another one
contains

  !> True for the modes that are implemented: 1, 4, 6, 8.
  pure logical function interp_known(mode) result(known)
    integer, intent(in) :: mode
    known = any(mode == [1, 4, 6, 8])
  end function interp_known

  !> Number of mesh points of the interpolation stencil: 6 or 8 for the modes 6 and 8, otherwise 4.
  pure integer function stencil_size(mode) result(ns)
    integer, intent(in) :: mode
    ns = 4
    if (mode == 6 .or. mode == 8) ns = mode
  end function stencil_size

  !> Interval index i with x(i) <= xv < x(i+1), clamped to 1..n-1.
  pure integer function bracket(n, x, xv) result(klo)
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
  end function bracket

  !> Derivative at xe of the three Lagrange polynomials of the parabola through xa, xb, xc.
  pure subroutine dparab(xa, xb, xc, xe, d)
    real(dp), intent(in) :: xa, xb, xc, xe
    real(dp), intent(out) :: d(3)
    d(1) = (2.0_dp * xe - xb - xc) / ((xa - xb) * (xa - xc))
    d(2) = (2.0_dp * xe - xa - xc) / ((xb - xa) * (xb - xc))
    d(3) = (2.0_dp * xe - xa - xb) / ((xc - xa) * (xc - xb))
  end subroutine dparab

  !> Stencil for the point xv: first index i0 (0 if xv lies beyond the mesh) and ns weights.
  pure subroutine stencil(mode, n, x, xv, i0, w)
    integer, intent(in) :: mode, n
    real(dp), intent(in) :: x(n), xv
    integer, intent(out) :: i0
    real(dp), intent(out) :: w(nsmax)
    integer :: i, ns, k, m, ka, kb
    real(dp) :: h, t, f1, f2, f3, f4, d(3), prod
    w = 0.0_dp
    if (xv > x(n)) then
      i0 = 0; return
    end if
    i = bracket(n, x, xv)
    ns = stencil_size(mode)
    if (mode == 1) then
      i0 = min(max(i - 1, 1), n - 3)
      h = x(i + 1) - x(i); t = (xv - x(i)) / h
      ! Hermite polynomials: f1, f2 multiply the values at x(i), x(i+1), f3, f4 the derivatives there
      f1 = (1.0_dp - t)**2 * (1.0_dp + 2.0_dp * t); f2 = t * t * (3.0_dp - 2.0_dp * t)
      f3 = t * (1.0_dp - t)**2 * h; f4 = t * t * (t - 1.0_dp) * h
      w(i - i0 + 1) = w(i - i0 + 1) + f1
      w(i - i0 + 2) = w(i - i0 + 2) + f2
      ! derivative at x(i)
      ka = min(max(i - 1, 1), n - 2)
      call dparab(x(ka), x(ka + 1), x(ka + 2), x(i), d)
      do k = 1, 3
        w(ka + k - i0) = w(ka + k - i0) + f3 * d(k)
      end do
      ! derivative at x(i+1)
      kb = min(max(i, 1), n - 2)
      call dparab(x(kb), x(kb + 1), x(kb + 2), x(i + 1), d)
      do k = 1, 3
        w(kb + k - i0) = w(kb + k - i0) + f4 * d(k)
      end do
    else
      ! ns points around the interval (i, i+1), shifted at the ends of the mesh
      i0 = min(max(i - ns / 2 + 1, 1), n - ns + 1)
      do k = 1, ns
        prod = 1.0_dp
        do m = 1, ns
          if (m /= k) prod = prod * (xv - x(i0 + m - 1)) / (x(i0 + k - 1) - x(i0 + m - 1))
        end do
        w(k) = prod
      end do
    end if
  end subroutine stencil

  !> Weights of the first derivative at the mesh point x(i): f'(x(i)) = sum_k d(k) f(x(i0+k-1)), k = 1..nd,
  !> from the Lagrange polynomial through nd neighbouring points.
  pure subroutine deriv_stencil(n, x, i, nd, i0, d)
    integer, intent(in) :: n, i, nd
    real(dp), intent(in) :: x(n)
    integer, intent(out) :: i0
    real(dp), intent(out) :: d(nd)
    integer :: k, m, mm, ii
    real(dp) :: s, prod
    i0 = min(max(i - nd / 2, 1), n - nd + 1)
    ! ii: position of x(i) in the stencil; d(k) is the derivative of the k-th Lagrange polynomial at x(i)
    ii = i - i0 + 1
    do k = 1, nd
      if (k == ii) then
        s = 0.0_dp
        do m = 1, nd
          if (m /= k) s = s + 1.0_dp / (x(i) - x(i0 + m - 1))
        end do
        d(k) = s
      else
        prod = 1.0_dp / (x(i0 + k - 1) - x(i))
        do mm = 1, nd
          if (mm /= k .and. mm /= ii) prod = prod * (x(i) - x(i0 + mm - 1)) / (x(i0 + k - 1) - x(i0 + mm - 1))
        end do
        d(k) = prod
      end if
    end do
  end subroutine deriv_stencil
end module interp
