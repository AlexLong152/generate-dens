!> Check of the pair transformation in the oscillator basis: with U(n', n) = pair_get(u, j, s, l', n', l, n),
!> is  [U (T + V_bare) U^T]  or  [U^T (T + V_bare) U]  equal to  T + V_evolved  between the low states (2n + l <= NLOW)?
!>   pair_ucheck OMEGA NPAIR NLOW UFILE POTBARE POTEVOLVED
program pair_ucheck
  use kinds
  use fastla
  use ho_lib
  use pairme
  implicit none
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
  character(400) :: arg, fu, fb, fe
  real(dp) :: omega
  integer :: npair, nlow, j, s, par, l, lp, n, np, nb, nl, i, k, nlst
  integer :: ll(2), bl(4000), bn(4000)
  type(pairop) :: ot, ob, oe, ou
  real(dp), allocatable :: u(:, :), hb(:, :), he(:, :), a(:, :), c(:, :), id(:, :)
  call get_command_argument(1, arg); read (arg, *) omega
  call get_command_argument(2, arg); read (arg, *) npair
  call get_command_argument(3, arg); read (arg, *) nlow
  call get_command_argument(4, fu); call get_command_argument(5, fb); call get_command_argument(6, fe)
  call ho_init()
  call pair_kinetic(omega, npair, ot)
  call pair_from_file(trim(fb), mesh, omega, npair, [0.0_dp, 1.0_dp, 0.0_dp], ob)
  call pair_from_file(trim(fe), mesh, omega, npair, [0.0_dp, 1.0_dp, 0.0_dp], oe)
  call pair_from_ufile(trim(fu), mesh, omega, npair, ou)
  write (*, '(a,f7.2,a,i4,a,i3,a,i2)') ' omega =', omega, ' MeV, pair quanta <=', npair, ', low states: quanta <=', nlow, ', j <=', ou%jmax
  write (*, '(a)') '  j s par  states   |U U^T - 1| low   |U H U^T - H_lam| low   |U^T H U - H_lam| low  (MeV)   largest |H_lam| low'
  do j = 0, min(ou%jmax, 3); do s = 0, 1; do par = 0, 1
    nlst = 0
    do l = abs(j - s), j + s
      if (mod(l, 2) == par) then
        nlst = nlst + 1; ll(nlst) = l
      end if
    end do
    if (nlst == 0) cycle
    nb = 0; nl = 0
    do k = 1, nlst
      do n = 0, (npair - ll(k)) / 2
        nb = nb + 1; bl(nb) = ll(k); bn(nb) = n
      end do
    end do
    allocate (u(nb, nb), hb(nb, nb), he(nb, nb), a(nb, nb), c(nb, nb), id(nb, nb))
    do i = 1, nb; do k = 1, nb
      lp = bl(i); np = bn(i); l = bl(k); n = bn(k)
      u(i, k) = pair_get(ou, j, s, lp, np, l, n)
      hb(i, k) = pair_get(ob, j, s, lp, np, l, n); he(i, k) = pair_get(oe, j, s, lp, np, l, n)
      if (lp == l) then
        ! pair_kinetic is hbar omega x^2 = 2 p^2/m (the kinetic energy of three nucleons per pair); here p^2/m
        hb(i, k) = hb(i, k) + 0.5_dp * pair_get(ot, j, s, lp, np, l, n); he(i, k) = he(i, k) + 0.5_dp * pair_get(ot, j, s, lp, np, l, n)
      end if
    end do; end do
    call mmt(u, u, id)
    do i = 1, nb
      id(i, i) = id(i, i) - 1.0_dp
    end do
    call mm(u, hb, a); call mmt(a, u, c); c = c - he
    call tmm(u, hb, a); call mm(a, u, id(:, :)); a = id; a = a - he      ! second ordering (id reused)
    call mmt(u, u, id)
    do i = 1, nb
      id(i, i) = id(i, i) - 1.0_dp
    end do
    write (*, '(3i3,i7,es16.3,2es24.3,es22.3)') j, s, par, nb, lowmax(id), lowmax(c), lowmax(a), lowmax(he)
    deallocate (u, hb, he, a, c, id)
  end do; end do; end do
contains
  real(dp) function lowmax(m) result(x)
    real(dp), intent(in) :: m(:, :)
    integer :: i1, i2
    x = 0.0_dp
    do i1 = 1, nb; do i2 = 1, nb
      if (2 * bn(i1) + bl(i1) <= nlow .and. 2 * bn(i2) + bl(i2) <= nlow) x = max(x, abs(m(i1, i2)))
    end do; end do
  end function lowmax
end program pair_ucheck
