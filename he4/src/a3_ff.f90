!> Check of the three-nucleon transformation: point form factor F(q) = <j_0(q |r3 - R|)> of the lowest state of the
!> evolved three-nucleon Hamiltonian in the low space (file of a3_srg), with the bare operator and with the state
!> transformed back (U^T).  r3 - R = (2/3) x2.
!>   a3_ff SRGFILE QFILE
program a3_ff
  use kinds
  use quadrature, only: gauleg
  use fastla
  use ho_lib
  use pairme, only: hb2m
  use a3basis
  implicit none
  integer, parameter :: ng = 900
  character(400) :: fsrg, fq
  integer(4) :: hd6(6)
  integer(4), allocatable :: lab(:)
  real(dp) :: rhd(4), omega, b, q, sc, f0, f1, r0, r1
  integer :: u, d, dl, nbig, twoJ, par, ios, g, gp, n2, n2p, nm, ig, pass
  type(a3set) :: set
  type(chan) :: ch
  real(dp), allocatable :: hl(:, :), tl(:, :), uu(:, :), w(:), v(:, :), wb(:, :), x(:, :), x0(:, :), xg(:), wg(:), rad(:, :, :), rr(:, :, :), bw(:)
  call get_command_argument(1, fsrg); call get_command_argument(2, fq)
  call ho_init()
  open (newunit=u, file=trim(fsrg), access='stream', form='unformatted', status='old', action='read')
  read (u) hd6, rhd
  twoJ = hd6(1); par = hd6(2); nbig = hd6(3); d = hd6(5); dl = hd6(6); omega = rhd(1); b = sqrt(hb2m / omega)
  allocate (lab(4 * d), hl(dl, dl), tl(dl, dl), uu(dl, d), w(dl)); read (u) lab, hl, tl, uu
  close (u)
  call a3_build(set, nbig, min(nbig, (twoJ + 3) / 2), 1, .false.)
  call a3_chan(set, twoJ, par, nbig, ch)
  if (ch%d /= d .or. any(lab(1:d) /= ch%aN) .or. any(lab(3 * d + 1:4 * d) /= ch%ai)) stop 'a3_ff: states of the file differ'
  call symeig(hl, w)
  allocate (v(dl, 1), wb(d, 1), x(ch%dj, 1), x0(ch%dj, 1)); v(:, 1) = hl(:, 1)
  call tmm(uu, v, wb); call mm(ch%B, wb, x); call mm(ch%B(:, 1:dl), v, x0)
  write (*, '(a,i2,a,a,a,f7.2,a,i3,a,i3,a,f6.3,a)') ' J = ', twoJ, '/2', '+-'(par + 1:par + 1), ', omega =', omega, ' MeV, N <=', nbig, ', low space N <=', hd6(4), ', lambda =', rhd(2), ' fm^-1'
  write (*, '(a,f13.8,a,f13.8,a,f13.8,a,f12.9)') ' E (low space) =', w(1), ' MeV; file: bare', rhd(3), ', evolved', rhd(4), '; norm of U^T psi', sum(wb**2)
  nm = nbig / 2
  allocate (xg(ng), wg(ng), rad(0:nm, ng, 0:nbig), rr(0:nm, 0:nm, 0:nbig), bw(ng))
  call gauleg(ng, xg, wg); sc = sqrt(2.0_dp * nbig + 3.0_dp) + 8.0_dp
  xg = 0.5_dp * sc * (xg + 1.0_dp); wg = 0.5_dp * sc * wg
  do g = 0, nbig
    do ig = 1, ng
      call ho_radial(nm, g, xg(ig), rad(:, ig, g))
    end do
  end do
  write (*, '(a)') '   q (fm^-1)    F evolved      F transformed back'
  open (newunit=u, file=trim(fq), status='old', action='read')
  do pass = 0, 100000
    if (pass == 0) then
      q = 0.02_dp
    else
      read (u, *, iostat=ios) q
      if (ios /= 0) exit
    end if
    sc = q * (2.0_dp / 3.0_dp) * b * sqrt(1.5_dp)
    do ig = 1, ng
      bw(ig) = wg(ig) * xg(ig)**2
      if (sc * xg(ig) > 1.0e-8_dp) bw(ig) = bw(ig) * sin(sc * xg(ig)) / (sc * xg(ig))
    end do
    !$omp parallel do private(g, n2, n2p)
    do g = 0, nbig
      do n2 = 0, nm; do n2p = 0, nm
        rr(n2p, n2, g) = phase(n2 + n2p) * sum(bw * rad(n2p, :, g) * rad(n2, :, g))
      end do; end do
    end do
    !$omp end parallel do
    f0 = 0.0_dp; f1 = 0.0_dp
    !$omp parallel do private(g, gp, n2p) reduction(+:f0, f1)
    do g = 1, ch%dj
      do n2p = 0, (nbig - 2 * ch%n1(g) - ch%l1(g) - ch%l2(g)) / 2
        gp = ch%idx(ch%n1(g), ch%l1(g), ch%s(g), ch%j1(g) - ch%l1(g), n2p, ch%l2(g), (ch%twoI(g) - 2 * ch%l2(g) + 3) / 2)
        if (gp == 0) cycle
        f0 = f0 + x0(gp, 1) * rr(n2p, ch%n2(g), ch%l2(g)) * x0(g, 1); f1 = f1 + x(gp, 1) * rr(n2p, ch%n2(g), ch%l2(g)) * x(g, 1)
      end do
    end do
    !$omp end parallel do
    if (pass == 0) then
      r0 = sqrt(6.0_dp * (1.0_dp - f0) / q**2); r1 = sqrt(6.0_dp * (sum(wb**2) - f1) / q**2)
      write (*, '(a,f10.6,a,f10.6,a)') ' point radius: evolved', r0, ' fm, transformed back', r1, ' fm'
    else
      write (*, '(f10.5,2f16.10)') q, f0, f1
    end if
  end do
end program a3_ff
