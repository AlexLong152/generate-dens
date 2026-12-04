!> Checks of the routines taken from the MANTLE code against independent implementations (make check):
!>   1. CG of clebsch.F (through angmom.cg) against the explicit sum over factorials (cg_own);
!>   2. the radial mesh TRNS / gausleg of andreasquads.f against the converged Gauss-Legendre points with the same map;
!>   3. the Lebedev-Laikov grids: sum of the weights and orthonormality of the spherical harmonics up to the degree
!>      that the grid integrates exactly; the same for the product grids used before.
program check_extern
  use kinds
  use quadrature
  use angmom
  implicit none
  real(dp) :: fac(0:60), d, dmax, c1, c2
  integer :: i, j1, j2, j, m1, m2, n, nz
  integer, parameter :: nl(15) = [6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 974]
  integer, parameter :: deg(15) = [3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 53]
  real(dp), allocatable :: xp(:), ap(:), xo(:), ao(:), dir(:, :), cth(:), phi(:), w(:)
  integer, parameter :: ma(4) = [20, 28, 14, 48], mb(4) = [6, 8, 2, 12]
  real(dp), parameter :: pa(4) = [1.0_dp, 1.0_dp, 1.1_dp, 1.0_dp], pb(4) = [4.0_dp, 4.0_dp, 5.0_dp, 4.0_dp], pc(4) = [10.0_dp, 10.0_dp, 15.0_dp, 10.0_dp]

  fac(0) = 1.0_dp
  do i = 1, 60
    fac(i) = fac(i - 1) * i
  end do
  call angmom_init()

  dmax = 0.0_dp; n = 0; nz = 0
  do j1 = 0, 14
    do j2 = 0, 14
      do j = 0, 28
        do m1 = -j1 - 1, j1 + 1
          do m2 = -j2 - 1, j2 + 1
            c1 = cg(j1, m1, j2, m2, j, m1 + m2); c2 = cg_own(j1, m1, j2, m2, j, m1 + m2)
            n = n + 1; if (c2 /= 0.0_dp) nz = nz + 1
            dmax = max(dmax, abs(c1 - c2))
          end do
        end do
      end do
    end do
  end do
  write (*, '(a,i0,a,i0,a,es9.2)') ' 1. Clebsch-Gordan, j1, j2 <= 7: ', n, ' coefficients (', nz, ' nonzero), max |CG - own| =', dmax

  dmax = 0.0_dp
  do i = 1, 4
    j1 = ma(i); j2 = mb(i)
    allocate (xp(j1 + j2), ap(j1 + j2), xo(j1 + j2), ao(j1 + j2))
    radial_mantle = .true.; call radial_mesh(j1, j2, pa(i), pb(i), pc(i), xp, ap)
    radial_mantle = .false.; call radial_mesh(j1, j2, pa(i), pb(i), pc(i), xo, ao)
    write (*, '(a,i2,a,i2,a,2es9.2,a,2es10.2)') ' 2. radial mesh ', j1, ' +', j2, ': max relative deviation TRNS - converged, points and weights =', &
      maxval(abs(xp - xo) / xo), maxval(abs(ap - ao) / ao), ';  sum(w)/p3 - 1, TRNS and converged =', sum(ap) / pc(i) - 1, sum(ao) / pc(i) - 1
    deallocate (xp, ap, xo, ao)
  end do

  write (*, '(a)') ' 3. grids on the sphere:   points   degree   sum(w)/4pi - 1   max |<Y_l''m''|Y_lm> - delta|, l + l'' <= degree'
  do i = 1, size(nl)
    n = nl(i)
    allocate (dir(3, n), cth(n), phi(n), w(n))
    call sphere_lebedev(n, dir, cth, phi, w)
    call ortho(n, cth, phi, w, min(deg(i), 30), d)
    write (*, '(a,i6,i9,2es17.2)') '    Lebedev-Laikov      ', n, deg(i), sum(w) / (4 * pi) - 1, d
    deallocate (dir, cth, phi, w)
  end do
  do i = 1, 2
    j1 = 4 + 4 * i; j2 = 2 * j1; n = j1 * j2
    allocate (dir(3, n), cth(n), phi(n), w(n))
    call sphere_grid(j1, j2, dir, cth, phi, w)
    call ortho(n, cth, phi, w, 2 * j1 - 1, d)
    write (*, '(a,i2,a,i2,a,i6,i9,2es17.2)') '    product ', j1, ' x ', j2, '     ', n, 2 * j1 - 1, sum(w) / (4 * pi) - 1, d
    deallocate (dir, cth, phi, w)
  end do

contains

  !> max over l + l' <= ld of | sum_i w_i conj(Y_l'm'(i)) Y_lm(i) - delta |
  subroutine ortho(n, cth, phi, w, ld, d)
    integer, intent(in) :: n, ld
    real(dp), intent(in) :: cth(n), phi(n), w(n)
    real(dp), intent(out) :: d
    complex(dp), allocatable :: y(:, :)
    complex(dp) :: s
    integer :: l, m, lp, mp, k, a, b, lm
    lm = ld
    allocate (y(n, (lm + 1)**2))
    do l = 0, lm
      do m = -l, l
        do k = 1, n
          y(k, l * l + l + m + 1) = ylm(l, m, cth(k), phi(k))
        end do
      end do
    end do
    d = 0.0_dp
    do l = 0, lm
      do lp = 0, ld - l
        do m = -l, l
          do mp = -lp, lp
            a = l * l + l + m + 1; b = lp * lp + lp + mp + 1
            s = sum(w * conjg(y(:, b)) * y(:, a))
            if (a == b) s = s - 1.0_dp
            d = max(d, abs(s))
          end do
        end do
      end do
    end do
  end subroutine ortho

  !> <j1 m1 j2 m2 | j m>; every argument is twice the physical value.
  real(dp) function cg_own(j1, m1, j2, m2, j, m) result(c)
    integer, intent(in) :: j1, m1, j2, m2, j, m
    integer :: k, kmin, kmax
    real(dp) :: s
    c = 0.0_dp
    if (m1 + m2 /= m) return
    if (j < abs(j1 - j2) .or. j > j1 + j2 .or. mod(j1 + j2 + j, 2) /= 0) return
    if (abs(m1) > j1 .or. abs(m2) > j2 .or. abs(m) > j) return
    if (mod(j1 + m1, 2) /= 0 .or. mod(j2 + m2, 2) /= 0 .or. mod(j + m, 2) /= 0) return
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
  end function cg_own

end program check_extern
