!> Densities of the active nucleons from the amplitude Phi_3 of phi3_solve (OUT_phi.bin),
!> at zero and at non-zero momentum transfer.  The wave function of the A nucleons is not needed.
!>
!>   phi3_dens INPUT        INPUT: namelist &run (examples: dens*.nml in the work folders of generateDens.py)
!>
!> Namelist: ma, twoJ, par (0: +, 1: -), twoT, twoMT: A, 2J, parity, 2T, 2MT of the nucleus; ntot: the cut N <= ntot of
!> the model space; omega: oscillator energy (MeV); fpot, wcoul, srg1, srg3: the forces, as fpot, wcoul, pre of
!> h3_build; phi: file of Phi_3; out: prefix OUT of the files written; cfpdir, towerdir: folders of the three-nucleon
!> blocks and of the tables, those of the run of phi3_solve; lmaxq: largest multipole L of the densities at q (default
!> -1: 2 ntot, all of them); nthreads: number of threads (0: default of OpenMP).  The switches:
!>
!> Always: rho_3 at q = 0 (OUT_rho.bin), its trace, the energy C(A,3) <h_3> and the kinetic energy from it.
!> qmom = .true.: density of the three active nucleons at momentum transfer q as q-independent moments
!>                (OUT_rhoq_n3.bin), with the modules clusterdens and rhoq.
!>                stream = .true.: the same moments written one outgoing channel after the other (module
!>                rhoq_stream), for model spaces whose moments do not fit into the memory.
!>                natq = .true. (with stream): the moments are formed between the natural states of rho_3 (eigenvectors
!>                of rho_3 at q = 0 per channel with weight > nateps, default 1e-12) and written as OUT_nat_rho3q.bin,
!>                the file that rho3_export writes from OUT_rhoq_n3.bin; the states go to OUT_natvec.bin, which
!>                rho3_export then reads in place of OUT_rhoq_n3.bin.  The moments in the basis of the tower are
!>                not written (29 GB at N <= 12 against 2.6 GB).
!> pair = .true.: Phi_2 = S^T Phi_3 with the step S: Phi_2 -> Phi_3 (exact: S^T S Phi_2 = Phi_2 for a nucleus; module step3
!>                with nfrom = 2).  Printed: norm of Phi_2, |S Phi_2 - Phi_3|, <T> from rho_2.  Files: OUT_phi2.bin
!>                and OUT_rhoq_n2.bin.  The A - 2 spectators are written in the product basis [antisymmetric state of
!>                three nucleons] x [nucleon] x ... (levels A - 2 and up of the tower built as product levels, whose
!>                tables are unit matrices; tower_build with nprod, ../src/jtower.f90).  Phi_3 is antisymmetric, so
!>                S^T Phi_3 lies in the antisymmetric part of these rows by itself: the amplitudes are those of the
!>                antisymmetric spectator basis multiplied by the (isometric) table, and every density summed over
!>                the spectators is the same.  No table of four or more nucleons is built beyond the one of the
!>                spectators of Phi_3 (A = 7), and Phi_2 no longer depends on the random vectors of such a table.
!>                antispec = .true.: the spectators of Phi_2 in their antisymmetric basis instead, with the table of
!>                level A - 2 (built when missing; A = 6: 4.0 GB at N <= 12), and those of Phi_1 as below.
!> single = .true. (needs pair): Phi_1 = S^T Phi_2, S the step Phi_1 -> Phi_2, with the A - 1 spectators in the product
!>                basis one nucleon further (A = 6: [three nucleons] x [nucleon] x [nucleon]; with antispec
!>                [antisymmetric state of four nucleons] x [nucleon], level 5 alone as the product level).  Printed:
!>                norm, |S Phi_1 - Phi_2|, <T> from Phi_1.  Files: OUT_phi1.bin (spectator index = product states of
!>                level A - 1, in the order of the rows of its blocks) and OUT_rhoq_n1.bin.
!> Nuclei: 3 <= A <= 7 for rho_3, Phi_2 and Phi_1 (antispec: Phi_2 and Phi_1 for A <= 6).  A = 3: Phi_3 is the wave
!> function, rho_3 does not depend on q and its moments are not written.
!> rho3_export, rho2_from3 and tools/rhoq_to_rd.py read these files (layouts: INTERFACE.md, tools/read_rhoq.py).
program phi3_dens
  use, intrinsic :: iso_fortran_env, only: output_unit
  use kinds, only: int32, int64, dp, pi
  use a3basis, only: a3_set_cache
  use jtower, only: tower, tower_build, tower_set_dir
  use clusterop, only: opset, dmat
  use h3mod, only: h3_build
  use phiamp, only: phiset, phi_find, phi_norm, phi_read_chans
  use sysutil, only: part_name, rename_file
  use clusterdens, only: rhoset, rho_from_phi, rho_iso, rho_expect
  use step3, only: vspace, vs_make, vs_pack, vs_unpack, stepctx, ctx_make, s_apply, st_apply
  use rhoq, only: rqset, rhoq_moments, rhoq_eval, rhoq_write, rhoq_ff
  use rhoq_stream, only: rhoq_to_file, natvec
  use fastla, only: symeig
  use pairme, only: hb2m
  use omp_lib, only: omp_set_num_threads
  implicit none
  integer :: ma = 6, twoJ = 2, par = 0, twoT = 0, twoMT = 0, ntot = 8, lmaxq = -1, nthreads = 0
  real(dp) :: omega = 24.0_dp, wcoul = 1.0_dp / 3.0_dp
  character(400) :: fpot = '', srg1 = 'none', srg3 = 'none', out = 'out', phi = ''
  character(400) :: cfpdir = 'output/cfp', towerdir = 'output/tower'
  logical :: qmom = .true., pair = .false., stream = .false., single = .false., natq = .false., antispec = .false.
  real(dp) :: nateps = 1.0e-12_dp
  namelist /run/ ma, twoJ, par, twoT, twoMT, ntot, omega, wcoul, fpot, srg1, srg3, out, phi, cfpdir, towerdir, qmom, &
                 pair, lmaxq, nthreads, stream, single, natq, nateps, antispec
  type(tower) :: tw
  type(opset) :: h3, t3, t2
  type(vspace) :: v3
  type(stepctx) :: cx, cx1
  type(phiset) :: p3, p2, p1
  type(rhoset) :: rho, rho2
  character(400) :: arg
  real(dp), allocatable :: x3(:), x2(:), y3(:), x1(:), y2(:)
  real(dp) :: bin3, alpha, e0, ekin, tr, x, dev
  integer(int32) :: h2(2), sh(2)
  integer(int32), allocatable :: lab(:, :)
  type(dmat), allocatable :: sec(:)            ! the sectors of the file of Phi_3
  integer :: u, nfile, k, ks, nplaced, ic, ib, i, nn, l, nblk, top, nprod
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
  ! ---- tower: levels up to 3, A - 2 for Phi_2 and A - 1 for Phi_1, with the isospins of the A-nucleon tower, then A
  !      for the kinematics.  Antisymmetric tables up to the spectators of Phi_3 (level A - 3); the levels above are
  !      product levels (antispec: level 5 only)
  if (single .and. .not. pair) error stop 'phi3_dens: single = .true. needs pair = .true. (Phi_1 = S^T Phi_2)'
  if (ma < 3 .or. ma > 7) error stop 'phi3_dens: A = 3 .. 7'
  ! highest level: also the A - 2 spectators of Phi_2 and the A - 1 spectators of Phi_1
  top = max(3, ma - 3)                         ! the active nucleons, the spectators of Phi_3
  if (pair) top = max(top, ma - 2)
  if (single) top = max(top, ma - 1)
  if (antispec) then
    if (top > 5 .or. (top == 5 .and. .not. single)) error stop 'phi3_dens: with antispec, Phi_2 and Phi_1 are made for A <= 6'
    nprod = 5
  else
    nprod = max(4, ma - 2)
  end if
  if (top >= nprod) then
    call tower_build(tw, top, twoT + ma - top, ntot, .true., nprod=nprod)
  else
    call tower_build(tw, top, twoT + ma - top, ntot, .true.)
  end if
  tw%amax = ma
  call tick('tables')
  ! ---- Phi_3 from the file, placed in the sectors of the tower
  call vs_make(tw, 3, twoJ, par, twoT, v3)
  ! sectors without a counterpart in the file stay zero
  do k = 1, v3%ps%ns
    v3%ps%s(k)%m = 0.0_dp
  end do
  open (newunit=u, file=trim(phi), access='stream', form='unformatted', status='old', action='read')
  read (u) h2
  if (h2(1) /= 3) error stop 'phi3_dens: the file is not a Phi_3'
  allocate (lab(7, h2(2)), sec(h2(2))); read (u) lab
  do k = 1, h2(2)
    read (u) sh
    allocate (sec(k)%m(sh(1), sh(2))); read (u) sec(k)%m
  end do
  ! the channel numbers of the labels (cs, N_s, n_r, l_r, 2G, ca, N_a) are those of the tower of phi3_solve: they are
  ! replaced by the numbers of this tower
  call phi_read_chans(u, tw, ma - 3, 3, lab)
  close (u)
  nplaced = 0
  do k = 1, h2(2)
    ks = phi_find(v3%ps, lab(1, k), lab(2, k), lab(3, k), lab(4, k), lab(5, k), lab(6, k), lab(7, k))
    if (ks == 0) then
      if (any(sec(k)%m /= 0.0_dp)) error stop 'phi3_dens: a sector of the file is not in the space of the tower'
    else
      if (any(shape(v3%ps%s(ks)%m) /= shape(sec(k)%m))) error stop 'phi3_dens: a sector of the file has another shape'
      v3%ps%s(ks)%m = sec(k)%m; nplaced = nplaced + 1
    end if
    deallocate (sec(k)%m)
  end do
  p3 = v3%ps
  write (*, '(a,a)') ' Phi_3 from ', trim(phi)
  write (*, '(a,i8,a,i8,a,i10,a,es9.2)') '    sectors: file', h2(2), ', tower', v3%ps%ns, '; amplitudes', v3%dim, &
    '; norm - 1 =', phi_norm(p3) - 1.0_dp
  if (nplaced /= v3%ps%ns) write (*, '(a,i8)') '    sectors of the tower without a sector in the file:', v3%ps%ns - nplaced
  ! ---- rho_3 at q = 0, energy and kinetic energy from it
  call h3_build(tw, ma, omega, fpot, wcoul, [srg1, srg3], h3, t3, nfile)
  ! C(A,3) triples, and the weight alpha of T3 in h3 (h3mod)
  bin3 = ma * (ma - 1.0_dp) * (ma - 2.0_dp) / 6.0_dp
  alpha = 3.0_dp / (ma * (ma - 2.0_dp))
  call rho_from_phi(tw, twoT, twoMT, p3, rho)
  ! trace over the states and MT_a: 1 for a normalised Phi_3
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
  ! OUT_rho.bin: int32 27182, version 1, A, 3, twoJ, par, twoT, twoMT, ntot, channels, blocks;  float64 omega, E,
  ! C(A,3);  per channel of level 3 int32 twoJ, par, twoT, d;  per block that is not zero int32 cb, ck, 2 MT_a, float64
  ! rho(d_cb, d_ck)
  nblk = 0
  do ib = 1, rho%nb
    if (any(rho%b(ib)%m /= 0.0_dp)) nblk = nblk + 1
  end do
  open (newunit=u, file=part_name(trim(out) // '_rho.bin'), access='stream', form='unformatted', status='replace', action='write')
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
  call rename_file(part_name(trim(out) // '_rho.bin'), trim(out) // '_rho.bin')
  call tick('rho_3 at q = 0, ' // trim(out) // '_rho.bin')
  ! ---- Phi_2 = S^T Phi_3 and the density of the pair
  if (pair) then
    call ctx_make(tw, twoJ, par, twoT, cx, 2)
    if (cx%w%dim /= v3%dim) error stop 'phi3_dens: the spaces of Phi_3 differ'
    allocate (x3(cx%w%dim), x2(cx%v%dim), y3(cx%w%dim))
    call vs_pack(v3, x3)
    call st_apply(tw, cx, x3, x2)
    ! test of the step and its transpose: S S^T Phi_3 = Phi_3 for the Phi_3 of a nucleus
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
    ! hbar omega x^2 = 2 p^2/m of a pair (x = p b sqrt(2)), twice its kinetic energy, in the pair channels of the
    ! tower; it couples n to n and n +- 1 at equal l and s.  <T> is (A - 1)/2 times its mean value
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
    ! layout of OUT_phi.bin (phi3_solve)
    open (newunit=u, file=part_name(trim(out) // '_phi2.bin'), access='stream', form='unformatted', status='replace', &
          action='write')
    write (u) int([p2%n, p2%ns], int32); write (u) int(p2%lab, int32)
    do k = 1, p2%ns
      write (u) int(shape(p2%s(k)%m), int32); write (u) p2%s(k)%m
    end do
    close (u)
    call rename_file(part_name(trim(out) // '_phi2.bin'), trim(out) // '_phi2.bin')
    call tick('Phi_2')
    call qdens(p2)
    if (single) call phi1()
  end if
  ! ---- density of the three active nucleons at q /= 0
  if (qmom .and. ma == 3) then
    write (*, '(a)') ' rho_3(q): three nucleons, no spectator; rho_3 does not depend on q (' // trim(out) // '_rho.bin)'
  else if (qmom .and. stream .and. natq) then
    call qnat(p3)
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

  !> Phi_1 = S^T Phi_2 (spectators in the product basis if level A - 1 is a product level); test S Phi_1 = Phi_2 and
  !> <T>; file OUT_phi1.bin; moments of rho_1(q).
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
    if (ma - 1 >= nprod) then
      write (*, '(a,i8,a,i11,a,es9.2,a,es9.2)') ' Phi_1 = S^T Phi_2 (spectators in the product basis):', p1%ns, &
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
    open (newunit=u, file=part_name(trim(out) // '_phi1.bin'), access='stream', form='unformatted', status='replace', &
          action='write')
    write (u) int([p1%n, p1%ns], int32); write (u) int(p1%lab, int32)
    do k = 1, p1%ns
      write (u) int(shape(p1%s(k)%m), int32); write (u) p1%s(k)%m
    end do
    close (u)
    call rename_file(part_name(trim(out) // '_phi1.bin'), trim(out) // '_phi1.bin')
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
    ! oscillator length b = hbar / sqrt(m omega) in fm
    bosc = sqrt(hb2m / omega)
    write (tag, '(a,i1)') '_rhoq_n', p%n
    call rhoq_to_file(trim(out) // trim(tag) // '.bin', tw, twoJ, par, twoT, twoMT, p, bosc, merge(lmaxq, 2 * ntot, lmaxq >= 0), &
                      omega, e0, [0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp], ff, gbmax, gbfile, nb)
    write (*, '(a,i1,a,i7,a,f9.3,a,f8.3,a)') '    rho_', p%n, '(q): ', nb, ' blocks written,', gbfile, &
      ' GB; largest outgoing channel', gbmax, ' GB in memory'
    write (*, '(a,i1,a,5f15.10)') '    <exp(i q.(R_', p%n, ' - R))> at q = 0, 0.5, 1, 2, 3 fm^-1:', ff
    call tick('rho_' // tag(8:8) // '(q), ' // trim(out) // trim(tag) // '.bin')
  end subroutine qstream

  !> Natural states of rho_3 as rho3_export forms them (sum of the blocks of all MT_a of a channel, symmetrised,
  !> eigenvectors with weight > nateps, largest first; channels numbered by T_a, then by their place), written to
  !> OUT_natvec.bin; then the moments of rho_3(q) between them (OUT_nat_rho3q.bin).
  subroutine qnat(p)
    type(phiset), intent(in) :: p
    type(natvec), allocatable :: nv(:)
    real(dp), allocatable :: r(:, :), w(:), occ(:)
    real(dp) :: bosc, ff(5), gbmax, gbfile
    integer :: nch3, nb, nused, it3, ic3, d, nst, i3
    logical, allocatable :: used(:)
    nch3 = tw%lev(3)%nch
    allocate (nv(nch3), used(nch3)); used = .false.
    ! channels with a block of rho_3 that is not zero
    do ib = 1, rho%nb
      if (.not. any(rho%b(ib)%m /= 0.0_dp)) cycle
      if (rho%b(ib)%cb /= rho%b(ib)%ck) error stop 'phi3_dens: natq needs a density diagonal in the channels'
      used(rho%b(ib)%cb) = .true.
    end do
    ! their numbers in the files: first T_a = 1/2, then 3/2, in the order of the tower
    nused = 0
    do it3 = 1, 3, 2
      do ic3 = 1, nch3
        if (used(ic3) .and. tw%lev(3)%c(ic3)%twoT == it3) then
          nused = nused + 1; nv(ic3)%newidx = nused
        end if
      end do
    end do
    ! OUT_natvec.bin: int32 27185, channels of level 3, channels used;  float64 nateps;  per channel of level 3 int32
    ! d, number of states nst, number in the files (0: not used), and for nst > 0 float64 occ(nst), v(d, nst)
    open (newunit=u, file=part_name(trim(out) // '_natvec.bin'), access='stream', form='unformatted', status='replace', &
          action='write')
    write (u) int([27185, nch3, nused], int32); write (u) nateps
    do ic3 = 1, nch3
      d = tw%lev(3)%c(ic3)%d; nst = 0
      if (used(ic3)) then
        ! r: density of the channel summed over MT_a; its eigenvalues are the weights occ of the natural states
        allocate (r(d, d), w(d)); r = 0.0_dp
        do ib = 1, rho%nb
          if (rho%b(ib)%cb == ic3 .and. any(rho%b(ib)%m /= 0.0_dp)) r = r + rho%b(ib)%m
        end do
        r = 0.5_dp * (r + transpose(r))
        call symeig(r, w)
        nst = count(w > nateps)
        allocate (nv(ic3)%v(d, nst), occ(nst))
        ! symeig orders the eigenvalues ascending: read from the end, largest weight first
        do i3 = 1, nst
          nv(ic3)%v(:, i3) = r(:, d + 1 - i3); occ(i3) = w(d + 1 - i3)
        end do
        deallocate (r, w)
      else
        allocate (nv(ic3)%v(d, 0), occ(0))
      end if
      write (u) int([d, nst, nv(ic3)%newidx], int32)
      if (nst > 0) write (u) occ, nv(ic3)%v
      deallocate (occ)
    end do
    close (u)
    bosc = sqrt(hb2m / omega)
    call rhoq_to_file(trim(out) // '_nat_rho3q.bin', tw, twoJ, par, twoT, twoMT, p, bosc, merge(lmaxq, 2 * ntot, lmaxq >= 0), &
                      omega, e0, [0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp], ff, gbmax, gbfile, nb, nv)
    ! last, so that the two files with their final names belong together
    call rename_file(part_name(trim(out) // '_natvec.bin'), trim(out) // '_natvec.bin')
    write (*, '(a,i6,a,i7,a,f9.3,a,f8.3,a)') '    rho_3(q) between', sum([(size(nv(ic3)%v, 2), ic3 = 1, nch3)]), &
      ' natural states: ', nb, ' blocks written,', gbfile, ' GB; largest outgoing channel', gbmax, ' GB in memory'
    write (*, '(a,5f15.10)') '    <exp(i q.(R_3 - R))> at q = 0, 0.5, 1, 2, 3 fm^-1:', ff
    call tick('rho_3(q) between the natural states, ' // trim(out) // '_nat_rho3q.bin')
  end subroutine qnat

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
    ! sum_{T_s} R^{000}_{T_s}(a', a; q = 0) = J^/(J_a^ sqrt(4 pi)) rho(a', a), rho summed over MT_a (module rhoq)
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
