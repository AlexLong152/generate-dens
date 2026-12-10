!> Densities of the active nucleons from the amplitude Phi_3 of phi3_solve (OUT_phi.bin),
!> at zero and at non-zero momentum transfer, without the wave function and without Phi_1.
!>
!>   phi3_dens INPUT        INPUT: namelist &run (variables below; examples in ../input)
!>
!> Always: rho_3 at q = 0 (OUT_rho.bin), its trace, the energy 20 <h_3> and the kinetic energy from it.
!> qmom = .true.: density of the three active nucleons at momentum transfer q as q-independent moments
!>                (OUT_rhoq_n3.bin), with the modules clusterdens and rhoq.
!>                stream = .true.: the same moments written one outgoing channel after the other (module
!>                rhoq_stream), for model spaces whose moments do not fit into the memory.
!> pair = .true.: Phi_2 = S^T Phi_3, where S is the step Phi_2 -> Phi_3 (S^T S = 1, so this is exact; module step3
!>                with nfrom = 2).  Printed: norm of Phi_2, |S Phi_2 - Phi_3|, <T> from rho_2.  Files: OUT_phi2.bin
!>                and OUT_rhoq_n2.bin.  This needs level 4 of the tower (the table of the four spectators); without
!>                it the levels 2 and 3 are enough.
!> single = .true. (needs pair): Phi_1 = S^T Phi_2, S the step Phi_1 -> Phi_2.  A = 6: with the five spectators in the
!>                product basis [antisymmetric state of four nucleons] x [nucleon] (level 5 of the tower built with
!>                product = .true.; the table of level 5 is then the unit matrix, ../src/jtower.f90).  The amplitudes
!>                are those of the antisymmetric spectator basis multiplied by the (isometric) table of level 5, so
!>                every density is the same; no antisymmetric five-nucleon states are computed.  Printed: norm,
!>                |S Phi_1 - Phi_2|, <T> from Phi_1.  Files: OUT_phi1.bin (spectator index = product states of
!>                level 5, in the order of the rows of a level-5 block) and OUT_rhoq_n1.bin.
!> Nuclei: 3 <= A <= 7 for rho_3; Phi_2 and Phi_1 for A <= 6 (the spectators need the tables of at most four
!> nucleons; A - 1 = 5 spectators take the product basis).  A = 3: Phi_3 is the wave function, rho_3 does not
!> depend on q and its moments are not written.
!> rho3_export, rho2_from3 and tools/rhoq_to_rd.py read these files (layouts: INTERFACE.md, tools/read_rhoq.py).
program phi3_dens
  use, intrinsic :: iso_fortran_env, only: output_unit
  use kinds, only: int32, int64, dp, pi
  use a3basis, only: a3_set_cache
  use jtower, only: tower, tower_build, tower_set_dir
  use clusterop, only: opset
  use h3mod, only: h3_build
  use phiamp, only: phiset, phi_find, phi_norm
  use clusterdens, only: rhoset, rho_from_phi, rho_iso, rho_expect
  use step3, only: vspace, vs_make, vs_pack, vs_unpack, stepctx, ctx_make, s_apply, st_apply
  use rhoq, only: rqset, rhoq_moments, rhoq_eval, rhoq_write, rhoq_ff
  use rhoq_stream, only: rhoq_to_file
  use pairme, only: hb2m
  use omp_lib, only: omp_set_num_threads
  implicit none
  integer :: ma = 6, twoJ = 2, par = 0, twoT = 0, twoMT = 0, ntot = 8, lmaxq = -1, nthreads = 0
  real(dp) :: omega = 24.0_dp, wcoul = 1.0_dp / 3.0_dp
  character(400) :: fpot = '', srg1 = 'none', srg3 = 'none', out = 'out', phi = ''
  character(400) :: cfpdir = 'output/cfp', towerdir = 'output/tower'
  logical :: qmom = .true., pair = .false., stream = .false., single = .false.
  namelist /run/ ma, twoJ, par, twoT, twoMT, ntot, omega, wcoul, fpot, srg1, srg3, out, phi, cfpdir, towerdir, qmom, &
                 pair, lmaxq, nthreads, stream, single
  type(tower) :: tw
  type(opset) :: h3, t3, t2
  type(vspace) :: v3
  type(stepctx) :: cx, cx1
  type(phiset) :: p3, p2, p1
  type(rhoset) :: rho, rho2
  character(400) :: arg
  real(dp), allocatable :: x3(:), x2(:), y3(:), m(:, :), x1(:), y2(:)
  real(dp) :: bin3, alpha, e0, ekin, tr, x, dev
  integer(int32) :: h2(2), sh(2)
  integer(int32), allocatable :: lab(:, :)
  integer :: u, nfile, k, ks, nplaced, ic, ib, i, nn, l, nblk, top
  integer(int64) :: c0, c1, rate
  call get_command_argument(1, arg)
  open (newunit=u, file=trim(arg), status='old', action='read')
  read (u, nml=run)
  close (u)
  if (nthreads > 0) call omp_set_num_threads(nthreads)
  call system_clock(c0, rate)
  call a3_set_cache(cfpdir); call tower_set_dir(towerdir)
  write (*, '(a,i2,a,i2,a,a,a,i2,a,i2,a,i3,a,f7.2,a)') ' A =', ma, ', J = ', twoJ, '/2', '+-'(par + 1:par + 1), ', T = ', twoT, &
    '/2, MT = ', twoMT, '/2, N <=', ntot, ', omega =', omega, ' MeV'
  ! ---- tower: levels up to 3 (or 4 for Phi_2, and 5 as product level for Phi_1) with the isospins of the A-nucleon
  !      tower, then A for the kinematics
  if (single .and. .not. pair) error stop 'phi3_dens: single = .true. needs pair = .true. (Phi_1 = S^T Phi_2)'
  if (ma < 3 .or. ma > 7) error stop 'phi3_dens: A = 3 .. 7'
  ! highest level: the three active nucleons, the A - 2 spectators of Phi_2, the A - 1 spectators of Phi_1
  top = 3
  if (pair) top = max(top, ma - 2)
  if (single) top = max(top, ma - 1)
  if (top > 5 .or. (top == 5 .and. .not. single)) error stop 'phi3_dens: Phi_2 and Phi_1 are made for A <= 6'
  if (top == 5) then
    call tower_build(tw, 5, twoT + ma - 5, ntot, .true., product=.true.)
  else
    call tower_build(tw, top, twoT + ma - top, ntot, .true.)
  end if
  tw%amax = ma
  call tick('tables')
  ! ---- Phi_3 from the file, placed in the sectors of the tower
  call vs_make(tw, 3, twoJ, par, twoT, v3)
  do k = 1, v3%ps%ns
    v3%ps%s(k)%m = 0.0_dp
  end do
  open (newunit=u, file=trim(phi), access='stream', form='unformatted', status='old', action='read')
  read (u) h2
  if (h2(1) /= 3) error stop 'phi3_dens: the file is not a Phi_3'
  allocate (lab(7, h2(2))); read (u) lab
  nplaced = 0
  do k = 1, h2(2)
    read (u) sh
    allocate (m(sh(1), sh(2))); read (u) m
    ks = phi_find(v3%ps, lab(1, k), lab(2, k), lab(3, k), lab(4, k), lab(5, k), lab(6, k), lab(7, k))
    if (ks == 0) then
      if (any(m /= 0.0_dp)) error stop 'phi3_dens: a sector of the file is not in the space of the tower'
    else
      if (any(shape(v3%ps%s(ks)%m) /= sh)) error stop 'phi3_dens: a sector of the file has another shape'
      v3%ps%s(ks)%m = m; nplaced = nplaced + 1
    end if
    deallocate (m)
  end do
  close (u)
  p3 = v3%ps
  write (*, '(a,a)') ' Phi_3 from ', trim(phi)
  write (*, '(a,i8,a,i8,a,i10,a,es9.2)') '    sectors: file', h2(2), ', tower', v3%ps%ns, '; amplitudes', v3%dim, &
    '; norm - 1 =', phi_norm(p3) - 1.0_dp
  if (nplaced /= v3%ps%ns) write (*, '(a,i8)') '    sectors of the tower without a sector in the file:', v3%ps%ns - nplaced
  ! ---- rho_3 at q = 0, energy and kinetic energy from it
  call h3_build(tw, ma, omega, fpot, wcoul, [srg1, srg3], h3, t3, nfile)
  bin3 = ma * (ma - 1.0_dp) * (ma - 2.0_dp) / 6.0_dp
  alpha = 3.0_dp / (ma * (ma - 2.0_dp))
  call rho_from_phi(tw, twoT, twoMT, p3, rho)
  tr = 0.0_dp
  do ib = 1, rho%nb
    if (rho%b(ib)%cb /= rho%b(ib)%ck) cycle
    do i = 1, size(rho%b(ib)%m, 1)
      tr = tr + rho%b(ib)%m(i, i)
    end do
  end do
  e0 = bin3 * rho_expect(rho, h3); ekin = bin3 * alpha * rho_expect(rho, t3)
  write (*, '(a,es9.2)') ' rho_3: trace - 1 =', tr - 1.0_dp
  write (*, '(a,f16.10,a,f12.6,a)') '    E from rho_3:', e0, ' MeV, <T> from rho_3:', ekin, ' MeV'
  nblk = 0
  do ib = 1, rho%nb
    if (any(rho%b(ib)%m /= 0.0_dp)) nblk = nblk + 1
  end do
  open (newunit=u, file=trim(out) // '_rho.bin', access='stream', form='unformatted', status='replace', action='write')
  write (u) int([27182, 1, ma, 3, twoJ, par, twoT, twoMT, ntot, tw%lev(3)%nch, nblk], int32)
  write (u) omega, e0, bin3
  do ic = 1, tw%lev(3)%nch
    write (u) int([tw%lev(3)%c(ic)%twoJ, tw%lev(3)%c(ic)%par, tw%lev(3)%c(ic)%twoT, tw%lev(3)%c(ic)%d], int32)
  end do
  do ib = 1, rho%nb
    if (.not. any(rho%b(ib)%m /= 0.0_dp)) cycle
    write (u) int([rho%b(ib)%cb, rho%b(ib)%ck, rho%b(ib)%twoMTa], int32); write (u) rho%b(ib)%m
  end do
  close (u)
  call tick('rho_3 at q = 0, ' // trim(out) // '_rho.bin')
  ! ---- Phi_2 = S^T Phi_3 and the density of the pair
  if (pair) then
    call ctx_make(tw, twoJ, par, twoT, cx, 2)
    if (cx%w%dim /= v3%dim) error stop 'phi3_dens: the spaces of Phi_3 differ'
    allocate (x3(cx%w%dim), x2(cx%v%dim), y3(cx%w%dim))
    call vs_pack(v3, x3)
    call st_apply(tw, cx, x3, x2)
    call s_apply(tw, cx, x2, y3)
    dev = maxval(abs(y3 - x3))
    call vs_unpack(cx%v, x2)
    p2 = cx%v%ps
    write (*, '(a,i8,a,i10,a,es9.2,a,es9.2)') ' Phi_2 = S^T Phi_3:', p2%ns, ' sectors,', cx%v%dim, ' amplitudes; norm - 1 =', &
      phi_norm(p2) - 1.0_dp, '; largest |S Phi_2 - Phi_3| =', dev
    if (single) then
      allocate (y2(cx%v%dim)); call vs_pack(cx%v, y2)   ! Phi_2 kept for Phi_1
    end if
    deallocate (x3, x2, y3)
    ! kinetic energy of a pair, hbar omega x^2, in the pair channels of the tower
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
    call rho_from_phi(tw, twoT, twoMT, p2, rho2)
    x = 0.5_dp * (ma - 1) * rho_expect(rho2, t2)
    write (*, '(a,f12.6,a,es9.2,a)') '    <T> from rho_2:', x, ' MeV (difference to rho_3', x - ekin, ')'
    open (newunit=u, file=trim(out) // '_phi2.bin', access='stream', form='unformatted', status='replace', action='write')
    write (u) int([p2%n, p2%ns], int32); write (u) int(p2%lab, int32)
    do k = 1, p2%ns
      write (u) int(shape(p2%s(k)%m), int32); write (u) p2%s(k)%m
    end do
    close (u)
    call tick('Phi_2')
    call qdens(p2)
    if (single) call phi1()
  end if
  ! ---- density of the three active nucleons at q /= 0
  if (qmom .and. ma == 3) then
    write (*, '(a)') ' rho_3(q): three nucleons, no spectator; rho_3 does not depend on q (' // trim(out) // '_rho.bin)'
  else if (qmom .and. stream) then
    call qstream(p3)
  else if (qmom) then
    call qdens(p3)
  end if
  call tick('total')
contains

  !> Prints the wall time since the start under the label what.
  subroutine tick(what)
    character(*), intent(in) :: what
    call system_clock(c1)
    write (*, '(a,a,a,f9.1,a)') ' [', what, '] wall', real(c1 - c0, dp) / rate, ' s'
    flush (output_unit)
  end subroutine tick

  !> Phi_1 = S^T Phi_2 (A = 6: with the product spectator basis of level 5); checks; rho_1 at q = 0 and rho_1(q)
  subroutine phi1()
    real(dp), allocatable :: z2(:)
    real(dp) :: tk, nrm
    integer :: k1, k2, nr1, lr
    call ctx_make(tw, twoJ, par, twoT, cx1, 1)
    if (cx1%w%dim /= size(y2)) error stop 'phi3_dens: the spaces of Phi_2 differ'
    allocate (x1(cx1%v%dim), z2(cx1%w%dim))
    call st_apply(tw, cx1, y2, x1)
    call s_apply(tw, cx1, x1, z2)
    dev = maxval(abs(z2 - y2))
    call vs_unpack(cx1%v, x1)
    p1 = cx1%v%ps
    nrm = phi_norm(p1)
    if (top == 5) then
      write (*, '(a,i8,a,i11,a,es9.2,a,es9.2)') ' Phi_1 = S^T Phi_2 (five spectators in the product basis):', p1%ns, &
        ' sectors,', cx1%v%dim, ' amplitudes; norm - 1 =', nrm - 1.0_dp, '; largest |S Phi_1 - Phi_2|', dev
    else
      write (*, '(a,i8,a,i11,a,es9.2,a,es9.2)') ' Phi_1 = S^T Phi_2:', p1%ns, ' sectors,', cx1%v%dim, &
        ' amplitudes; norm - 1 =', nrm - 1.0_dp, '; largest |S Phi_1 - Phi_2|', dev
    end if
    ! <T> = (A - 1)/2 hbar omega <v^2>, v: oscillator variable of the active nucleon against the spectators
    tk = 0.0_dp
    do k1 = 1, p1%ns
      nr1 = p1%lab(3, k1); lr = p1%lab(4, k1)
      tk = tk + (2 * nr1 + lr + 1.5_dp) * sum(p1%s(k1)%m**2)
      ! n_r + 1 (twice: the matrix is symmetric)
      k2 = phi_find(cx1%v%ps, p1%lab(1, k1), p1%lab(2, k1), nr1 + 1, lr, p1%lab(5, k1), p1%lab(6, k1), p1%lab(7, k1))
      if (k2 > 0) tk = tk - 2.0_dp * sqrt((nr1 + 1) * (nr1 + lr + 1.5_dp)) * sum(p1%s(k1)%m * p1%s(k2)%m)
    end do
    tk = 0.5_dp * (ma - 1) * omega * tk
    write (*, '(a,f12.6,a,es9.2,a)') '    <T> from Phi_1:', tk, ' MeV (difference to rho_3', tk - ekin, ')'
    open (newunit=u, file=trim(out) // '_phi1.bin', access='stream', form='unformatted', status='replace', action='write')
    write (u) int([p1%n, p1%ns], int32); write (u) int(p1%lab, int32)
    do k = 1, p1%ns
      write (u) int(shape(p1%s(k)%m), int32); write (u) p1%s(k)%m
    end do
    close (u)
    deallocate (x1, z2)
    call tick('Phi_1')
    call qdens(p1)
  end subroutine phi1

  !> The moments of Phi_n written channel by channel; scalar form factor from the traces.
  subroutine qstream(p)
    type(phiset), intent(in) :: p
    real(dp) :: bosc, ff(5), gbmax, gbfile
    integer :: nb
    character(8) :: tag
    bosc = sqrt(hb2m / omega)
    write (tag, '(a,i1)') '_rhoq_n', p%n
    call rhoq_to_file(trim(out) // trim(tag) // '.bin', tw, twoJ, par, twoT, twoMT, p, bosc, merge(lmaxq, 2 * ntot, lmaxq >= 0), &
                      omega, e0, [0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp], ff, gbmax, gbfile, nb)
    write (*, '(a,i1,a,i7,a,f9.3,a,f8.3,a)') '    rho_', p%n, '(q): ', nb, ' blocks written,', gbfile, &
      ' GB; largest outgoing channel', gbmax, ' GB in memory'
    write (*, '(a,i1,a,5f15.10)') '    <exp(i q.(R_', p%n, ' - R))> at q = 0, 0.5, 1, 2, 3 fm^-1:', ff
    call tick('rho_' // tag(8:8) // '(q), ' // trim(out) // trim(tag) // '.bin')
  end subroutine qstream

  !> Moments of the density at momentum transfer q of Phi_n: q = 0 against rho(a', a) summed
  !> over MT_a, scalar form factor at a few q, file OUT_rhoq_n<n>.bin.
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
    write (*, '(a,i1,a,es9.2)') '    rho_', p%n, '(q = 0) against rho (sum over MT_a): largest difference', dv
    write (*, '(a,i1,a)', advance='no') '    <exp(i q.(R_', p%n, ' - R))> at q = 0, 0.5, 1, 2, 3 fm^-1:'
    do iq = 0, 4
      f = rhoq_ff(tw, rq, merge(0.5_dp * iq, real(iq - 1, dp), iq <= 2))
      write (*, '(f15.10)', advance='no') f
    end do
    write (*, *)
    write (tag, '(a,i1)') '_rhoq_n', p%n
    call rhoq_write(trim(out) // trim(tag) // '.bin', tw, rq, par, twoT, twoMT, omega, bosc, e0)
    call tick('rho_' // tag(8:8) // '(q), ' // trim(out) // trim(tag) // '.bin')
  end subroutine qdens
end program phi3_dens
