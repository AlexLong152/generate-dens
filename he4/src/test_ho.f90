!> Unit tests of ho_lib: Wigner coefficients, radial functions, generator and rotation matrices.
program test_ho
  use kinds
  use quadrature
  use angmom, only: ylm, angmom_init
  use fastla
  use ho_lib
  implicit none
  integer, parameter :: ng = 400
  real(dp) :: xg(ng), wg(ng), r1(0:40), r2(0:40), err, s, th, v1(3), v2(3), w1(3), w2(3), c, sn
  real(dp), allocatable :: g(:, :), e(:, :), e2(:, :), p(:, :), t(:, :)
  complex(dp), allocatable :: f0(:), f1(:)
  type(twoblock) :: b
  integer :: i, j, n, l, a, bb, cc, d, ee, ff, N0, L0, k, M, it
  integer, parameter :: nlist(6) = [1, 2, 4, 5, 8, 11], llist(6) = [1, 0, 2, 1, 3, 2]
  call ho_init(); call angmom_init()
  call gauleg(ng, xg, wg); xg = 10.0_dp * (xg + 1.0_dp); wg = 10.0_dp * wg

  ! 1. radial functions: orthonormality and the matrix elements of x used in the generator
  err = 0.0_dp
  do l = 0, 12, 3
    do i = 0, 20; do j = 0, 20
      s = 0.0_dp
      do k = 1, ng
        call ho_radial(20, l, xg(k), r1(0:20)); s = s + wg(k) * xg(k)**2 * r1(i) * r1(j)
      end do
      if (i == j) s = s - 1.0_dp
      err = max(err, abs(s))
    end do; end do
  end do
  write (*, '(a,es10.2)') ' 1a. orthonormality of R_nl, n <= 20, l = 0,3,..,12: max deviation', err
  err = 0.0_dp
  do l = 0, 9
    do n = 0, 15
      s = 0.0_dp
      do k = 1, ng
        call ho_radial(20, l, xg(k), r1(0:20)); call ho_radial(20, l + 1, xg(k), r2(0:20))
        s = s + wg(k) * xg(k)**3 * r2(n) * r1(n)
      end do
      err = max(err, abs(s - sqrt(n + l + 1.5_dp)))
      if (n > 0) then
        s = 0.0_dp
        do k = 1, ng
          call ho_radial(20, l, xg(k), r1(0:20)); call ho_radial(20, l + 1, xg(k), r2(0:20))
          s = s + wg(k) * xg(k)**3 * r2(n - 1) * r1(n)
        end do
        err = max(err, abs(s + sqrt(real(n, dp))))
      end if
    end do
  end do
  write (*, '(a,es10.2)') ' 1b. <n l+1|x|n l> = sqrt(n+l+3/2), <n-1 l+1|x|n l> = -sqrt(n): max deviation', err

  ! 2. Wigner coefficients: orthogonality of 6j, 9j against Clebsch-Gordan sums
  err = 0.0_dp
  do a = 1, 7, 2; do bb = 0, 8, 2; do d = 1, 5, 2; do ee = 0, 6, 2
    do cc = abs(a - bb), a + bb, 2; do i = abs(a - bb), a + bb, 2
      if (.not. (tri(d, ee, cc) .and. tri(d, ee, i))) cycle
      s = 0.0_dp
      do ff = max(abs(a - ee), abs(d - bb)), min(a + ee, d + bb), 2
        s = s + (ff + 1) * sixj(a, bb, cc, d, ee, ff) * sixj(a, bb, i, d, ee, ff)
      end do
      if (cc == i) s = s - 1.0_dp / (cc + 1)
      err = max(err, abs(s))
    end do; end do
  end do; end do; end do; end do
  write (*, '(a,es10.2)') ' 2a. orthogonality of the 6j symbols: max deviation', err
  err = max(abs(sixj(2, 0, 2, 2, 0, 2) - 1.0_dp / 3.0_dp), abs(sixj(2, 2, 2, 2, 2, 2) - 1.0_dp / 6.0_dp), &
            abs(sixj(1, 1, 2, 1, 1, 0) - 0.5_dp), abs(cgc(1, 1, 1, -1, 0, 0) - sqrt(0.5_dp)), abs(cgc(2, 0, 2, 0, 4, 0) - sqrt(2.0_dp / 3.0_dp)))
  write (*, '(a,es10.2)') ' 2b. {1 0 1;1 0 1} = 1/3, {1 1 1;1 1 1} = 1/6, {1/2 1/2 1;1/2 1/2 0} = 1/2, two CG: max deviation', err
  err = 0.0_dp
  ! <(l1 l2)L (s1 s2)S; J M|(l1 s1)j1 (l2 s2)j2; J M> = Lh Sh j1h j2h {9j}, from explicit Clebsch-Gordan sums
  do a = 0, 6, 2; do bb = 2, 4, 2; do cc = abs(a - bb), a + bb, 2; do d = 0, 2, 2; do i = abs(d - 1), d + 1, 2
    do ee = abs(a - d), a + d, 2; do ff = abs(bb - 1), bb + 1, 2; do j = abs(ee - ff), ee + ff, 2
      if (.not. tri(cc, i, j)) cycle
      s = nine_cg(a, bb, cc, d, 1, i, ee, ff, j)
      err = max(err, abs(s - sqrt(real((cc + 1) * (i + 1) * (ee + 1) * (ff + 1), dp)) * ninej(a, bb, cc, d, 1, i, ee, ff, j)))
    end do; end do; end do
  end do; end do; end do; end do; end do
  write (*, '(a,es10.2)') ' 2c. 9j recoupling coefficient against Clebsch-Gordan sums: max deviation', err

  ! <j1 (j2 j3)J23; J | (j1 j2)J12 j3; J> = (-1)^(j1+j2+j3+J) J12h J23h {j1 j2 J12; j3 J J23}, from Clebsch-Gordan sums
  err = 0.0_dp
  do a = 0, 6, 2; do bb = 1, 5, 2; do cc = 0, 4, 2; do d = abs(a - bb), a + bb, 2; do ee = abs(bb - cc), bb + cc, 2
    do j = max(abs(d - cc), abs(a - ee)), min(d + cc, a + ee), 2
      s = 0.0_dp
      do i = -a, a, 2; do k = -bb, bb, 2; do M = -cc, cc, 2
        if (i + k + M /= j) cycle
        s = s + cgc(bb, k, cc, M, ee, k + M) * cgc(a, i, ee, k + M, j, j) * cgc(a, i, bb, k, d, i + k) * cgc(d, i + k, cc, M, j, j)
      end do; end do; end do
      err = max(err, abs(s - phase((a + bb + cc + j) / 2) * sqrt(real((d + 1) * (ee + 1), dp)) * sixj(a, bb, d, cc, j, ee)))
    end do
  end do; end do; end do; end do; end do
  write (*, '(a,es10.2)') ' 2d. 6j recoupling coefficient against Clebsch-Gordan sums: max deviation', err

  ! 3. rotation matrices exp(theta G): f(R pi) = sum_f E(f, i) f_f(pi), pointwise at random momenta
  th = -pi / 3.0_dp; c = cos(th); sn = sin(th)
  do it = 1, 6
    N0 = nlist(it); L0 = llist(it)
    call twoblock_make(N0, L0, b)
    allocate (g(b%d, b%d), e(b%d, b%d), e2(b%d, b%d), f0(b%d), f1(b%d))
    call twoblock_gen(b, g); call expm_skew(th, g, e)
    call tmm(e, e, e2)
    err = 0.0_dp
    do i = 1, b%d
      e2(i, i) = e2(i, i) - 1.0_dp
    end do
    err = maxval(abs(e2)); s = 0.0_dp
    do k = 1, 5
      call random_number(v1); call random_number(v2); v1 = 2.0_dp * v1 - 0.7_dp; v2 = 1.5_dp * v2 - 0.9_dp
      w1 = c * v1 - sn * v2; w2 = sn * v1 + c * v2
      do M = -L0, L0
        call coupled(b, M, w1, w2, f1); call coupled(b, M, v1, v2, f0)
        s = max(s, maxval(abs(f1 - matmul(transpose(e), f0))))
      end do
    end do
    write (*, '(a,i3,a,i2,a,i5,a,es9.2,a,es9.2)') ' 3. N =', N0, ', L =', L0, ', dimension', b%d, ': E^T E - 1', err, &
      ', f(R pi) - sum E f(pi)', s
    ! spatial permutations: P12 = (-1)^l1, P23 = (-1)^l2 exp(theta G); (P12 P23)^3 = 1, P23^2 = 1
    allocate (p(b%d, b%d), t(b%d, b%d))
    do i = 1, b%d
      p(i, :) = phase(b%l2(i)) * e(i, :)
    end do
    call mm(p, p, t)
    do i = 1, b%d
      t(i, i) = t(i, i) - 1.0_dp
    end do
    err = maxval(abs(t))
    do i = 1, b%d
      p(i, :) = phase(b%l1(i)) * p(i, :)
    end do
    call mm(p, p, t); call mm(t, p, e2)
    do i = 1, b%d
      e2(i, i) = e2(i, i) - 1.0_dp
    end do
    write (*, '(a,es9.2,a,es9.2)') '    P23^2 - 1', err, ', (P12 P23)^3 - 1', maxval(abs(e2))
    deallocate (g, e, e2, f0, f1, p, t)
  end do
contains

  real(dp) function nine_cg(l1, l2, L, s1, s2, S, j1, j2, J) result(v)
    integer, intent(in) :: l1, l2, L, s1, s2, S, j1, j2, J
    integer :: m1, m2, n1, n2, MM
    v = 0.0_dp; MM = J
    do m1 = -l1, l1, 2; do m2 = -l2, l2, 2; do n1 = -s1, s1, 2; do n2 = -s2, s2, 2
      if (m1 + m2 + n1 + n2 /= MM) cycle
      v = v + cgc(l1, m1, l2, m2, L, m1 + m2) * cgc(s1, n1, s2, n2, S, n1 + n2) * cgc(L, m1 + m2, S, n1 + n2, J, MM) &
            * cgc(l1, m1, s1, n1, j1, m1 + n1) * cgc(l2, m2, s2, n2, j2, m2 + n2) * cgc(j1, m1 + n1, j2, m2 + n2, J, MM)
    end do; end do; end do; end do
  end function nine_cg

  !> all states of the block evaluated at the momenta (u1, u2): R R [Y_l1 Y_l2]_LM
  subroutine coupled(b, M, u1, u2, f)
    type(twoblock), intent(in) :: b
    integer, intent(in) :: M
    real(dp), intent(in) :: u1(3), u2(3)
    complex(dp), intent(out) :: f(b%d)
    real(dp) :: x1, x2, c1, c2, p1, p2, ra(0:40), rb(0:40)
    integer :: i, m1
    x1 = sqrt(sum(u1**2)); x2 = sqrt(sum(u2**2)); c1 = u1(3) / x1; c2 = u2(3) / x2
    p1 = atan2(u1(2), u1(1)); p2 = atan2(u2(2), u2(1))
    do i = 1, b%d
      call ho_radial(b%n1(i), b%l1(i), x1, ra(0:b%n1(i))); call ho_radial(b%n2(i), b%l2(i), x2, rb(0:b%n2(i)))
      f(i) = 0.0_dp
      do m1 = -b%l1(i), b%l1(i)
        if (abs(M - m1) > b%l2(i)) cycle
        f(i) = f(i) + cgc(2 * b%l1(i), 2 * m1, 2 * b%l2(i), 2 * (M - m1), 2 * b%L, 2 * M) * ylm(b%l1(i), m1, c1, p1) * ylm(b%l2(i), M - m1, c2, p2)
      end do
      f(i) = f(i) * ra(b%n1(i)) * rb(b%n2(i))
    end do
  end subroutine coupled
end program test_ho
