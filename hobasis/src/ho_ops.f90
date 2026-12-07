!> Radial integrals of oscillator functions with spherical Bessel functions, and reduced matrix elements of Y_L.
!> Used by he4_back and by the inductive two-nucleon densities (ind2n).
module ho_ops
  use kinds
  use quadrature, only: gauleg
  use ho_lib
  implicit none
  private
  public :: ng, xg, wg, rad, lmx, fpi, ho_ops_init, sbes, redy, radtab
  integer, parameter :: ng = 900
  real(dp), parameter :: fpi = 4.0_dp * pi
  integer :: lmx = -1                              !< largest l of the tabulated radial functions
  real(dp), allocatable :: xg(:), wg(:), rad(:, :, :)   !< grid, weights, R_nl(xg): rad(0:nm, ng, 0:lmx)
contains

  !> Radial functions R_nl, n <= nm, l <= lm, on a Gauss-Legendre grid that is adequate for nq oscillator quanta
  subroutine ho_ops_init(nm, lm, nq)
    integer, intent(in) :: nm, lm, nq
    real(dp) :: sc
    integer :: l1, ig
    if (allocated(xg)) deallocate (xg, wg, rad)
    lmx = lm
    allocate (xg(ng), wg(ng), rad(0:nm, ng, 0:lmx))
    call gauleg(ng, xg, wg)
    sc = sqrt(2.0_dp * nq + 3.0_dp) + 8.0_dp
    xg = 0.5_dp * sc * (xg + 1.0_dp); wg = 0.5_dp * sc * wg
    do l1 = 0, lmx
      do ig = 1, ng
        call ho_radial(nm, l1, xg(ig), rad(:, ig, l1))
      end do
    end do
  end subroutine ho_ops_init

  !> spherical Bessel function j_L(x)
  pure real(dp) function sbes(L, x) result(y)
    integer, intent(in) :: L
    real(dp), intent(in) :: x
    real(dp) :: term, j0, j1, jn
    integer :: kk
    if (x < 3.0_dp) then
      term = 1.0_dp
      do kk = 1, L
        term = term * x / (2 * kk + 1)
      end do
      y = term
      do kk = 1, 60
        term = -term * 0.5_dp * x * x / (kk * (2 * L + 2 * kk + 1))
        y = y + term
        if (abs(term) < 1.0e-18_dp * abs(y)) exit
      end do
    else
      j0 = sin(x) / x; j1 = sin(x) / x**2 - cos(x) / x
      if (L == 0) then
        y = j0
      else
        do kk = 1, L - 1
          jn = (2 * kk + 1) / x * j1 - j0; j0 = j1; j1 = jn
        end do
        y = j1
      end if
    end if
  end function sbes

  !> <l'|| Y_L ||l> (Edmonds)
  real(dp) function redy(lp, lk, l0) result(y)
    integer, intent(in) :: lp, lk, l0
    y = phase(lk) * sqrt((2 * lp + 1) * (2 * lk + 1) / fpi) * cgc(2 * lp, 0, 2 * lk, 0, 2 * l0, 0)
  end function redy

  !> r(n', n, l, id) = (-1)^(n + n') int R_n'l'(x) j_L(scale x) R_nl(x) x^2 dx,   l' = l - L + 2 id,  n, n' <= nm, l <= lm
  subroutine radtab(L, scale, nm, lm, r, overx)
    integer, intent(in) :: L, nm, lm
    real(dp), intent(in) :: scale
    real(dp), allocatable, intent(out) :: r(:, :, :, :)
    logical, intent(in), optional :: overx       !< .true. (with L = 0): the function j_1(scale x)/x instead of j_0
    real(dp), allocatable :: bw(:), a1(:, :), a2(:, :), c(:, :)
    integer :: l1, id, lp, i1, i2, ig1
    allocate (r(0:nm, 0:nm, 0:lm, 0:L), bw(ng)); r = 0.0_dp
    do ig1 = 1, ng
      bw(ig1) = wg(ig1) * xg(ig1)**2 * sbes(L, scale * xg(ig1))
      if (present(overx)) then
        if (overx) bw(ig1) = wg(ig1) * xg(ig1) * sbes(1, scale * xg(ig1))
      end if
    end do
    !$omp parallel do private(l1, id, lp, a1, a2, c, i1, i2, ig1) schedule(dynamic)
    do l1 = 0, lm
      allocate (a1(0:nm, ng), a2(0:nm, ng), c(0:nm, 0:nm))
      do id = 0, L
        lp = l1 - L + 2 * id
        if (lp < 0 .or. lp > lmx) cycle
        do ig1 = 1, ng
          a1(:, ig1) = rad(0:nm, ig1, lp) * bw(ig1); a2(:, ig1) = rad(0:nm, ig1, l1)
        end do
        c = matmul(a1, transpose(a2))
        do i1 = 0, nm; do i2 = 0, nm
          r(i2, i1, l1, id) = phase(i1 + i2) * c(i2, i1)
        end do; end do
      end do
      deallocate (a1, a2, c)
    end do
    !$omp end parallel do
  end subroutine radtab
end module ho_ops
