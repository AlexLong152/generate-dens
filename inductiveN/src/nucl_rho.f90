!> Nucleus with A nucleons (J, parity, T) in the antisymmetric Jacobi oscillator basis, N <= NTOT, and the density of
!> NACT active nucleons from the successor chain Phi_1 -> ... -> Phi_NACT (module sstep).
!>
!>   nucl_rho INPUT        INPUT: namelist &run (see the variables below; example in ../input)
!>
!> Steps: tower of antisymmetric states (jtower) -> three-nucleon cluster Hamiltonian (h3mod), carried to level A
!> (clusterop) -> eigenstate -> Phi_1 .. Phi_NACT -> scalar density rho(a', a; MT_a) at zero momentum transfer.
!> Checks printed: norm of every Phi_n; kinetic energy from rho_2 and rho_3; energy from rho_3; rho_NACT against
!> the density obtained by removing A - NACT nucleons one after the other (rho_lower), an independent route.
!>
!> Files: OUT_wf.bin    int32 A, twoJ, par, twoT, ntot, d;  float64 omega, E;  float64 c(d)
!>        OUT_phi.bin   int32 nact, ns;  int32 lab(7, ns)  (cs, N_s, n_r, l_r, 2G, ca, N_a);  per sector:
!>                      int32 d_a, d_s;  float64 m(d_a, d_s)
!>        OUT_phi<n>.bin  Phi_n, n = 1 .. NACT - 1, same layout
!>        OUT_rho.bin   density in the basis of the tower (evolved states), layout of INTERFACE.md
!>        OUT_rhoq_n<n>.bin   (qmom = .true.) density of n active nucleons at momentum transfer q as q-independent
!>                      moments, n = 1 .. NACT (module rhoq; multipoles L <= lmaxq, default 2 ntot)
program nucl_rho
  use kinds
  use fastla
  use ho_lib
  use a3basis, only: a3_cache
  use jtower
  use clusterop
  use h3mod
  use sstep
  use rhoq
  use pairme, only: hb2m
  implicit none
  integer, parameter :: i8 = selected_int_kind(18)
  integer :: ma = 6, twoJ = 2, par = 0, twoT = 0, twoMT = 0, ntot = 8, nact = 3, istate = 1
  real(dp) :: omega = 32.0_dp, wcoul = 1.0_dp / 3.0_dp
  character(400) :: fpot = '', srg1 = 'none', srg3 = 'none', out = 'out'
  character(400) :: cfpdir = GENDENS_ROOT//'/directphi/output/cfp'
  character(400) :: towerdir = GENDENS_ROOT//'/inductiveN/output/tower'
  logical :: qmom = .false.
  integer :: lmaxq = -1
  namelist /run/ ma, twoJ, par, twoT, twoMT, ntot, nact, istate, omega, wcoul, fpot, srg1, srg3, out, cfpdir, towerdir, &
                 qmom, lmaxq
  type(tower) :: tw
  type(opset) :: h3, t3, o1, o2, k1, k2, t2, r1, r2, riso
  type(phiset) :: ph, ph2
  type(rhoset) :: rho, rho2
  character(400) :: arg
  character(16) :: ptag
  real(dp), allocatable :: hm(:, :), tk(:, :), hs(:, :), w(:), cvec(:), rad(:)
  real(dp) :: e0, ekin, bin3, alpha, x, dev, tr
  integer :: u, ica, d, n, nfile, ncut, dcut, ib, ic, k, l, nn, nq, i, nblk
  integer(i8) :: na8, nz8
  integer(8) :: c0, c1, rate
  call get_command_argument(1, arg)
  open (newunit=u, file=trim(arg), status='old', action='read')
  read (u, nml=run)
  close (u)
  if (ma < 3 .or. nact < 1 .or. nact > ma) stop 'nucl_rho: needs A >= 3 and 1 <= NACT <= A'
  call system_clock(c0, rate)
  a3_cache = cfpdir; tower_dir = towerdir
  write (*, '(a,i2,a,i2,a,a,a,i2,a,i2,a,i3,a,f7.2,a)') ' A =', ma, ', J = ', twoJ, '/2', '+-'(par + 1:par + 1), ', T = ', twoT, &
    '/2, MT = ', twoMT, '/2, N <=', ntot, ', omega =', omega, ' MeV'
  ! ---- basis
  if (ma >= 4) then
    call tower_build(tw, ma, twoT, ntot, .true., twoJ, par)
  else
    call tower_build(tw, ma, twoT, ntot, .true.)
  end if
  ica = tw%lev(ma)%idx(twoJ, par, twoT)
  if (ica == 0) stop 'nucl_rho: the channel has no states'
  d = tw%lev(ma)%c(ica)%d
  call system_clock(c1)
  write (*, '(a,i8,a,es9.2,a,f8.1,a)') ' basis: dimension', d, ', largest deviation of the antisymmetrisers', tower_dev, &
    ' (', real(c1 - c0, dp) / rate, ' s)'
  ! ---- Hamiltonian
  call h3_build(tw, ma, omega, fpot, wcoul, [srg1, srg3], h3, t3, nfile)
  call system_clock(c1); write (*, '(a,f8.1,a)') ' three-nucleon cluster Hamiltonian (', real(c1 - c0, dp) / rate, ' s)'
  bin3 = ma * (ma - 1.0_dp) * (ma - 2.0_dp) / 6.0_dp
  alpha = 3.0_dp / (ma * (ma - 2.0_dp))
  write (*, '(a,a)') ' NN potential ', trim(fpot)
  write (*, '(a,i4,a,i4,a,f7.4)') ' three-nucleon channels:', tw%lev(3)%nch, ', with a three-nucleon file:', nfile, &
    ', Coulomb weight', wcoul
  allocate (hm(d, d), tk(d, d))
  if (ma == 3) then
    hm = h3%c(ica)%m; tk = t3%c(ica)%m
  else
    o1 = h3; k1 = t3
    do n = 4, ma
      if (n == ma) then
        call op_lift(tw, n, o1, o2, ica); call op_lift(tw, n, k1, k2, ica)
      else
        call op_lift(tw, n, o1, o2); call op_lift(tw, n, k1, k2)
      end if
      call move_alloc(o2%c, o1%c); o1%n = o2%n; call move_alloc(k2%c, k1%c); k1%n = k2%n
    end do
    hm = bin3 * o1%c(ica)%m; tk = bin3 * alpha * k1%c(ica)%m
    deallocate (o1%c, k1%c)
  end if
  hm = 0.5_dp * (hm + transpose(hm))
  call system_clock(c1); write (*, '(a,f8.1,a)') ' Hamiltonian built (', real(c1 - c0, dp) / rate, ' s)'
  write (*, '(a)') '    N    states          E (MeV)'
  do ncut = tw%lev(ma)%c(ica)%par, tw%lev(ma)%c(ica)%nmax, 2
    dcut = tw%lev(ma)%c(ica)%off(ncut + 1)
    if (dcut == 0) cycle
    allocate (hs(dcut, dcut), w(dcut))
    hs = hm(1:dcut, 1:dcut); call symeig(hs, w)
    write (*, '(i5,i10,3f17.8)') ncut, dcut, w(1:min(3, dcut))
    if (ncut == tw%lev(ma)%c(ica)%nmax) then
      allocate (cvec(d)); cvec = hs(:, istate); e0 = w(istate)
    end if
    deallocate (hs, w)
  end do
  ekin = dot_product(cvec, matmul(tk, cvec))
  write (*, '(a,i2,a,f14.8,a,f12.6,a)') ' state', istate, ': E =', e0, ' MeV, <T> =', ekin, ' MeV'
  open (newunit=u, file=trim(out) // '_wf.bin', access='stream', form='unformatted', status='replace', action='write')
  write (u) int([ma, twoJ, par, twoT, ntot, d], 4); write (u) omega, e0; write (u) cvec
  close (u)
  ! ---- kinetic energy of a pair, hbar omega x^2 (pairme), in the pair channels of the tower
  allocate (t2%c(tw%lev(2)%nch)); t2%n = 2
  do ic = 1, tw%lev(2)%nch
    associate (c => tw%lev(2)%c(ic))
      allocate (t2%c(ic)%m(c%d, c%d)); t2%c(ic)%m = 0.0_dp
      do k = 1, c%d
        do i = 1, c%d
          if (c%ql(k) /= c%ql(i) .or. c%qs(k) /= c%qs(i)) cycle
          nn = c%qn(i); l = c%ql(i)
          if (c%qn(k) == nn) t2%c(ic)%m(k, i) = omega * (2 * nn + l + 1.5_dp)
          if (c%qn(k) == nn + 1) t2%c(ic)%m(k, i) = -omega * sqrt((nn + 1) * (nn + l + 1.5_dp))
          if (c%qn(k) == nn - 1) t2%c(ic)%m(k, i) = -omega * sqrt(nn * (nn + l + 0.5_dp))
        end do
      end do
    end associate
  end do
  ! ---- successor chain
  if (nact == ma) then
    rho%n = ma; rho%nb = 1
    allocate (rho%b(1)); rho%b(1)%cb = ica; rho%b(1)%ck = ica; rho%b(1)%twoMTa = twoMT
    allocate (rho%b(1)%m(d, d))
    do i = 1, d
      rho%b(1)%m(:, i) = cvec * cvec(i)
    end do
    write (*, '(a)') ' NACT = A: the density is the projector on the state'
  else
    call phi_first(tw, twoJ, par, twoT, cvec, ph)
    call phi_count(ph, na8, nz8)
    call system_clock(c1)
    write (*, '(a,i2,a,i9,a,i10,a,i10,a,es9.2,a,f8.1,a)') ' Phi_', 1, ':', ph%ns, ' sectors,', na8, ' amplitudes,', nz8, &
      ' not zero; norm - 1 =', phi_norm(ph) - 1.0_dp, ' (', real(c1 - c0, dp) / rate, ' s)'
    call write_phi(ph, trim(out) // '_phi1.bin')
    if (qmom) call qdens(ph)
    do n = 1, nact - 1
      call phi_step(tw, twoJ, par, twoT, ph, ph2)
      ph = ph2
      call phi_count(ph, na8, nz8)
      call system_clock(c1)
      write (*, '(a,i2,a,i9,a,i10,a,i10,a,es9.2,a,f8.1,a)') ' Phi_', n + 1, ':', ph%ns, ' sectors,', na8, ' amplitudes,', nz8, &
        ' not zero; norm - 1 =', phi_norm(ph) - 1.0_dp, ' (', real(c1 - c0, dp) / rate, ' s)'
      if (n + 1 < nact) then
        write (ptag, '(a,i1,a)') '_phi', n + 1, '.bin'
        call write_phi(ph, trim(out) // trim(ptag))
      end if
      if (n + 1 == 2) then
        call rho_from_phi(tw, twoT, twoMT, ph, rho2)
        x = 0.5_dp * (ma - 1) * rho_expect(rho2, t2)
        write (*, '(a,f12.6,a,es9.2,a)') '    <T> from rho_2:', x, ' MeV (difference', x - ekin, ')'
      end if
      if (qmom) call qdens(ph)
    end do
    call rho_from_phi(tw, twoT, twoMT, ph, rho)
    call write_phi(ph, trim(out) // '_phi.bin')
  end if
  tr = 0.0_dp
  do ib = 1, rho%nb
    if (rho%b(ib)%cb /= rho%b(ib)%ck) cycle
    do i = 1, size(rho%b(ib)%m, 1)
      tr = tr + rho%b(ib)%m(i, i)
    end do
  end do
  write (*, '(a,i1,a,es9.2)') ' rho_', nact, ': trace - 1 =', tr - 1.0_dp
  if (nact == 3) then
    x = bin3 * rho_expect(rho, h3)
    write (*, '(a,f14.8,a,es9.2,a)') '    E from rho_3:  ', x, ' MeV (difference', x - e0, ')'
    x = bin3 * alpha * rho_expect(rho, t3)
    write (*, '(a,f12.6,a,es9.2,a)') '    <T> from rho_3:', x, ' MeV (difference', x - ekin, ')'
  end if
  ! ---- independent route: remove A - NACT nucleons one after the other
  if (nact < ma) then
    r1%n = ma; allocate (r1%c(tw%lev(ma)%nch)); allocate (r1%c(ica)%m(d, d))
    do i = 1, d
      r1%c(ica)%m(:, i) = cvec * cvec(i)
    end do
    do n = ma, nact + 1, -1
      call rho_lower(tw, n, r1, r2)
      call move_alloc(r2%c, r1%c); r1%n = r2%n
    end do
    call rho_iso(tw, rho, riso)
    dev = 0.0_dp; x = 0.0_dp
    do ic = 1, tw%lev(nact)%nch
      dev = max(dev, maxval(abs(riso%c(ic)%m - r1%c(ic)%m))); x = max(x, maxval(abs(r1%c(ic)%m)))
    end do
    call system_clock(c1)
    write (*, '(a,es9.2,a,es9.2,a,f8.1,a)') ' chain against removal one by one (sum over MT_a): largest difference', dev, &
      ', largest element', x, ' (', real(c1 - c0, dp) / rate, ' s)'
  end if
  ! ---- density file
  nblk = 0
  do ib = 1, rho%nb
    if (any(rho%b(ib)%m /= 0.0_dp)) nblk = nblk + 1
  end do
  open (newunit=u, file=trim(out) // '_rho.bin', access='stream', form='unformatted', status='replace', action='write')
  write (u) int([27182, 1, ma, nact, twoJ, par, twoT, twoMT, ntot, tw%lev(nact)%nch, nblk], 4)
  write (u) omega, e0, merge(bin3, 1.0_dp, nact == 3)
  do ic = 1, tw%lev(nact)%nch
    write (u) int([tw%lev(nact)%c(ic)%twoJ, tw%lev(nact)%c(ic)%par, tw%lev(nact)%c(ic)%twoT, tw%lev(nact)%c(ic)%d], 4)
  end do
  do ib = 1, rho%nb
    if (.not. any(rho%b(ib)%m /= 0.0_dp)) cycle
    write (u) int([rho%b(ib)%cb, rho%b(ib)%ck, rho%b(ib)%twoMTa], 4); write (u) rho%b(ib)%m
  end do
  close (u)
  call system_clock(c1)
  write (*, '(a,a,a,i5,a,f8.1,a)') ' wrote ', trim(out) // '_rho.bin', ':', nblk, ' blocks; total time', real(c1 - c0, dp) / rate, ' s'
contains

  !> Moments of the density at momentum transfer q of Phi_n; checks: q = 0 against rho(a', a) summed over MT_a,
  !> scalar form factor at a few q.
  subroutine qdens(p)
    type(phiset), intent(in) :: p
    type(rqset) :: rq
    type(rhoset) :: rr
    type(opset) :: ri
    real(dp), allocatable :: r(:, :), s0(:, :)
    real(dp) :: bosc, dv, f
    integer :: ibq, icq, iq
    character(8) :: tag
    bosc = sqrt(hb2m / omega)
    call rhoq_moments(tw, twoJ, p, bosc, merge(lmaxq, 2 * ntot, lmaxq >= 0), rq)
    call rho_from_phi(tw, twoT, twoMT, p, rr); call rho_iso(tw, rr, ri)
    dv = 0.0_dp
    do icq = 1, tw%lev(p%n)%nch
      allocate (s0(tw%lev(p%n)%c(icq)%d, tw%lev(p%n)%c(icq)%d)); s0 = 0.0_dp
      do ibq = 1, rq%nb
        associate (bq => rq%b(ibq))
          if (bq%cb /= icq .or. bq%ck /= icq .or. bq%K /= 0 .or. bq%L /= 0 .or. bq%kk /= 0) cycle
        end associate
        call rhoq_eval(rq, ibq, 0.0_dp, r); s0 = s0 + r
      end do
      dv = max(dv, maxval(abs(s0 * sqrt(4.0_dp * pi * (tw%lev(p%n)%c(icq)%twoJ + 1) / (twoJ + 1)) - ri%c(icq)%m)))
      deallocate (s0)
    end do
    call system_clock(c1)
    write (*, '(a,i1,a,es9.2,a,f8.1,a)') '    rho_', p%n, '(q = 0) against rho (sum over MT_a): largest difference', dv, &
      ' (', real(c1 - c0, dp) / rate, ' s)'
    write (*, '(a,i1,a)', advance='no') '    <exp(i q.(R_', p%n, ' - R))> at q = 0, 0.5, 1, 2, 3 fm^-1:'
    do iq = 0, 4
      f = rhoq_ff(tw, rq, merge(0.5_dp * iq, real(iq - 1, dp), iq <= 2))
      write (*, '(f15.10)', advance='no') f
    end do
    write (*, *)
    write (tag, '(a,i1)') '_rhoq_n', p%n
    call rhoq_write(trim(out) // trim(tag) // '.bin', tw, rq, par, twoT, twoMT, omega, bosc, e0)
  end subroutine qdens
  !> Phi_n in the layout of OUT_phi.bin: int32 n, ns; int32 lab(7, ns); per sector int32 d_a, d_s; float64 m(d_a, d_s)
  subroutine write_phi(p, fn)
    type(phiset), intent(in) :: p
    character(*), intent(in) :: fn
    integer :: uu, kk
    open (newunit=uu, file=fn, access='stream', form='unformatted', status='replace', action='write')
    write (uu) int([p%n, p%ns], 4); write (uu) int(p%lab, 4)
    do kk = 1, p%ns
      write (uu) int(shape(p%s(kk)%m), 4); write (uu) p%s(kk)%m
    end do
    close (uu)
  end subroutine write_phi
end program nucl_rho
