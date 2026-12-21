!> Three-nucleon density of phi3_dens -> the two files of INTERFACE.md for the evaluation of three-nucleon operators:
!> the three-nucleon states in the jj oscillator basis of a3basis with the SRG transformation undone, and the
!> density between these states.
!>
!>   rho3_export RHO SRG1 SRG3 OUT [MODE [EPS [CFPDIR|- [RHOQ|none [NXS]]]]]
!>
!> RHO: OUT_rho.bin of phi3_dens.  SRG1, SRG3: prefixes of the three-nucleon evolution files for
!> T3 = 1/2 and 3/2 (PREFIX_J<2J><p|m>.bin; 'none': no transformation).  A state a of a channel with a file becomes
!>   |a, bare> = sum_a~ U(a, a~) |a~>      (U: rows of the low space; H(lambda) = U H U^T),
!> expanded in the jj states of the full space of the file; other channels are written as they are.
!> Files converted from another oscillator energy (a3_freqconv, version 2 of srg3file) lead to bare states at their
!> omega_bare: U(a, a~) has the target states as rows and the source states as columns.  The states file is then
!> written in the oscillator basis of omega_bare (version 2 of the states file, which also gives the omega of the
!> density): the channels with a file through U, the channels without one (J_a >= 11/2) by the dilation of their
!> jj states (module dilation), truncated at N <= NXS (default: the largest N of the files; NXS > 0 asks for this
!> way of writing also for files of the same omega, as a check).  The weight of the states outside the space written
!> is printed.  All files must share one omega_bare, and each must carry its
!> transformation (ukind = 1); a file of version 1 with U = 1 (a Hamiltonian-only conversion) is refused as well.
!> The states of a file are compared with those of the channel by their labels (N, L, 2S, i) only, which do not show a
!> rotation inside a block: CFPDIR must be the folder of three-nucleon blocks the files were made with.
!> MODE = nat (default): natural states, the eigenvectors of the density of every channel, kept if their weight
!> (summed over MT_a) exceeds EPS (default 1e-12); the density is then diagonal.  This needs a density that is
!> diagonal in the channel with the same matrix for every MT_a up to a factor (true for T = 0 and for A = 3);
!> otherwise, and with MODE = full, all states and the full matrices are written.
!> Output: OUT_states.bin, OUT_rho3.bin.
!> RHOQ: OUT_rhoq_n3.bin of phi3_dens (qmom = .true.), the density at momentum transfer q as moments in the basis of
!> the tower; with MODE = nat it is written between the same states, OUT_rho3q.bin (layout of INTERFACE.md):
!>   C_p(i', i) = v_i'^T C_p v_i.  At every q the density lies in the space of the natural states of q = 0
!>   (rho(q) = sum_beta Phi_beta' <beta'|exp(i q.R)|beta> Phi_beta^T); printed: the largest part outside.
!> RHOQ may instead be OUT_natvec.bin of phi3_dens (natq = .true.): the natural states are then taken from it, so that
!> they are those between which phi3_dens has written OUT_nat_rho3q.bin, and no density at q is read or written.
program rho3_export
  use kinds, only: int32, int64, dp
  use fastla, only: mm, mmt, tmm, symeig
  use ho_lib, only: ho_init
  use pairme, only: hb2m, pairop, pair_kinetic
  use a3basis, only: a3set, a3_build, chan, a3_chan, a3_pair_matrix, a3_free_chan, a3_set_cache
  use srg3file, only: srg3hd, srg3_open, srg3_check_states, srg3_source
  use sysutil, only: part_name, rename_file
  use dilation, only: dil_radial, dil_jj, jj_labels
  implicit none
  !> One block of rho_3: outgoing channel cb, channel ck, mta = 2 MT_a
  type blk
    integer :: cb = 0, ck = 0, mta = 0
    real(dp), allocatable :: m(:, :)   !< (d of channel cb, d of channel ck)
  end type blk
  !> One channel (2J, parity, 2T) of level 3 of the tower and what is written for it.  d: its states with N <= ntot;
  !> nst: states written; dj, nfull: number and largest N of the jj states they are expanded in; isrg = 1: SRG
  !> transformation undone; newidx: number of the channel in the files (0: not written).
  type cdat
    integer :: twoJ = 0, par = 0, twoT = 0, d = 0, nst = 0, dj = 0, nfull = 0, isrg = 0, newidx = 0
    logical :: used = .false.   !< the channel has a block of rho_3
    ! the states: v(d, nst) in the basis of the tower, c(dj, nst) in the jj basis; occ(nst): their weights (-1 if all
    ! states are written); vf(d, nvf), occf(nvf): natural states and weights read from OUT_natvec.bin
    real(dp), allocatable :: v(:, :), occ(:), c(:, :), vf(:, :), occf(:)
    integer :: nvf = 0
    integer, allocatable :: lab(:, :)   !< (dj, 8): n1 l1 s j1 t n2 l2 2I of the jj states
  end type cdat
  character(500) :: frho, pre(2), fout, mode, arg, cfpdir, fn, frq
  integer(int32) :: hd(11), ch4(4), b4(3)
  ! rh: omega (MeV), E (MeV) and C(A,3) of the density file; omb: omega of the bare states (MeV); dev, devn: largest
  ! element off the diagonal of the density, deviation from orthonormality; wout: weight outside the space written
  real(dp) :: rh(3), eps, lambda, tr, trk, dev, devn, x, omb, wout
  type(srg3hd) :: sh
  type(blk), allocatable :: bl(:)
  type(cdat), allocatable, target :: cd(:)
  type(a3set) :: set
  type(chan) :: ch, chl      ! the space of the file; its part N <= nlow
  type(pairop) :: opt
  integer(int32), allocatable :: slab(:)
  real(dp), allocatable :: r(:, :), w(:), uu(:, :), tmp(:, :), skip(:), g(:, :), tf(:, :), tm(:, :)
  integer :: u, nchan, nblk, ic, ib, i, k, ntot, nm, nused, nstat, twoT, lmax, nxs, nfile
  logical :: nat, ex, vfile, conv
  integer, allocatable :: jl(:, :)
  real(dp), allocatable :: rad(:, :, :)
  integer(int32) :: vh(3), v3(3)
  integer :: uv
  integer(int64) :: c0, c1, rate, crc, crc1       ! crc, crc1: checksum of the bare NN potential (-1: not known)
  call get_command_argument(1, frho); call get_command_argument(2, pre(1)); call get_command_argument(3, pre(2))
  call get_command_argument(4, fout)
  mode = 'nat'; eps = 1.0e-12_dp; cfpdir = GENDENS_ROOT//'/directphi/output/cfp'
  if (command_argument_count() >= 5) call get_command_argument(5, mode)
  if (command_argument_count() >= 6) then
    call get_command_argument(6, arg); read (arg, *) eps
  end if
  if (command_argument_count() >= 7) then
    call get_command_argument(7, arg)
    if (trim(arg) /= '-') cfpdir = arg
  end if
  frq = 'none'
  if (command_argument_count() >= 8) call get_command_argument(8, frq)
  nxs = 0
  if (command_argument_count() >= 9) then
    call get_command_argument(9, arg); read (arg, *) nxs
  end if
  call a3_set_cache(cfpdir)
  call system_clock(c0, rate)
  call ho_init()
  ! ---- density in the basis of the tower
  open (newunit=u, file=trim(frho), access='stream', form='unformatted', status='old', action='read')
  ! hd: 27182, version, A, 3, twoJ, par, twoT, twoMT, ntot, channels, blocks (written by phi3_dens)
  read (u) hd, rh
  if (hd(1) /= 27182 .or. hd(4) /= 3) error stop 'rho3_export: not a three-nucleon density file'
  if (hd(11) < 1) error stop 'rho3_export: the density file has no blocks (incomplete)'
  ntot = hd(9); nchan = hd(10); nblk = hd(11)
  allocate (cd(nchan), bl(nblk))
  do ic = 1, nchan
    read (u) ch4
    cd(ic)%twoJ = ch4(1); cd(ic)%par = ch4(2); cd(ic)%twoT = ch4(3); cd(ic)%d = ch4(4)
  end do
  do ib = 1, nblk
    read (u) b4
    bl(ib)%cb = b4(1); bl(ib)%ck = b4(2); bl(ib)%mta = b4(3)
    allocate (bl(ib)%m(cd(b4(1))%d, cd(b4(2))%d)); read (u) bl(ib)%m
    cd(b4(1))%used = .true.; cd(b4(2))%used = .true.
  end do
  close (u)
  write (*, '(a,i2,a,i2,a,a,a,i2,a,i2,a,i3,a,i4,a,i5,a)') ' A =', hd(3), ', J = ', hd(5), '/2', &
    '+-'(hd(6) + 1:hd(6) + 1), ', T = ', &
    hd(7), '/2, MT = ', hd(8), '/2, N <=', ntot, ';', count(cd%used), ' three-nucleon channels,', nblk, ' blocks'
  ! ---- natural states?
  nat = trim(mode) == 'nat'
  if (nat) then
    do ib = 1, nblk
      if (bl(ib)%cb /= bl(ib)%ck) nat = .false.
    end do
  end if
  if (nat) then
    ! r: sum of the blocks of all MT_a; each block must be proportional to it, m / tr m = r / tr r
    do ic = 1, nchan
      if (.not. cd(ic)%used) cycle
      allocate (r(cd(ic)%d, cd(ic)%d)); r = 0.0_dp
      do ib = 1, nblk
        if (bl(ib)%cb == ic) r = r + bl(ib)%m
      end do
      tr = 0.0_dp
      do i = 1, cd(ic)%d
        tr = tr + r(i, i)
      end do
      do ib = 1, nblk
        if (bl(ib)%cb /= ic) cycle
        trk = 0.0_dp
        do i = 1, cd(ic)%d
          trk = trk + bl(ib)%m(i, i)
        end do
        if (maxval(abs(bl(ib)%m * tr - r * trk)) > 1.0e-10_dp * tr * max(tr, 1.0e-30_dp)) nat = .false.
      end do
      deallocate (r)
    end do
    if (.not. nat) write (*, '(a)') ' the density is not the same for all MT_a: full matrices are written'
  end if
  ! ---- natural states from phi3_dens?
  vfile = .false.
  if (trim(frq) /= 'none') then
    open (newunit=uv, file=trim(frq), access='stream', form='unformatted', status='old', action='read')
    read (uv) vh(1)
    vfile = vh(1) == 27185
    if (vfile) then
      if (.not. nat) error stop 'rho3_export: natural states from a file need MODE = nat and a density diagonal in the channels'
      read (uv, pos=1) vh; read (uv) x
      if (vh(2) /= nchan) error stop 'rho3_export: channels of the file of the natural states differ'
      write (*, '(a,a,a,es9.2,a)') ' natural states from ', trim(frq), ' (weight cut', x, ')'
      do ic = 1, nchan
        read (uv) v3
        if (v3(1) /= cd(ic)%d) error stop 'rho3_export: dimension of a channel of the natural states differs'
        if ((v3(3) > 0) .neqv. cd(ic)%used) error stop 'rho3_export: channels of the natural states differ'
        cd(ic)%nvf = v3(2)
        allocate (cd(ic)%vf(v3(1), v3(2)), cd(ic)%occf(v3(2)))
        if (v3(2) > 0) read (uv) cd(ic)%occf, cd(ic)%vf
      end do
      close (uv)
    else
      close (uv)
    end if
  end if
  ! ---- three-nucleon files: one bare space for all, each with its transformation
  omb = rh(1); nfile = 0; k = 0; crc = -1
  do ic = 1, nchan
    if (.not. cd(ic)%used) cycle
    fn = srg_file(cd(ic)%twoT, cd(ic)%twoJ, cd(ic)%par)
    inquire (file=trim(fn), exist=ex)
    if (.not. ex) cycle
    call srg3_open(fn, u, sh)
    close (u)
    if (sh%twoJ /= cd(ic)%twoJ .or. sh%par /= cd(ic)%par .or. sh%dlow < cd(ic)%d) &
      error stop 'rho3_export: three-nucleon file does not fit'
    if (abs(sh%omega - rh(1)) > 1.0e-9_dp) error stop 'rho3_export: omega of the three-nucleon file differs'
    if (sh%ukind /= 1) then
      write (*, '(a,a)') ' no transformation in ', trim(fn)
      error stop 'rho3_export: a three-nucleon file holds the Hamiltonian only; the transformation cannot be undone with it'
    end if
    if (nfile > 0 .and. abs(sh%omb - omb) > 1.0e-9_dp) error stop 'rho3_export: the files have bare spaces of different omega'
    call srg3_source(fn, sh, crc1, i)
    if (i /= 0 .and. i /= cd(ic)%twoT) error stop 'rho3_export: isospin of a three-nucleon file differs'
    if (crc >= 0 .and. crc1 >= 0 .and. crc /= crc1) &
      error stop 'rho3_export: the three-nucleon files were made with different NN potentials'
    crc = max(crc, crc1)
    omb = sh%omb; nfile = nfile + 1; k = max(k, sh%nmax)
  end do
  ! conv: the states are written in the jj basis of omega_bare
  conv = abs(omb - rh(1)) > 1.0e-9_dp .or. nxs > 0
  if (conv) then
    if (nxs <= 0) nxs = k
    write (*, '(a,f7.2,a,f7.2,a,i3)') ' bare three-nucleon states at omega =', omb, ' MeV (density at', rh(1), &
      ' MeV); channels without a file: jj states with N <=', nxs
    allocate (rad(0:ntot / 2, 0:nxs / 2, 0:ntot))
    ! radial overlaps of omega and omega_bare for the channels without a file
    call dil_radial(ntot / 2, nxs / 2, ntot, sqrt(rh(1) / omb), rad)
  end if
  ! ---- states
  wout = 0.0_dp
  tr = 0.0_dp; trk = 0.0_dp; nused = 0; nstat = 0
  lambda = 0.0_dp; dev = 0.0_dp; devn = 0.0_dp
  ! channels numbered by T_a, then by their place in the tower (as in qnat of phi3_dens)
  do twoT = 1, 3, 2
    do ic = 1, nchan
      associate (c => cd(ic))
        if (.not. c%used .or. c%twoT /= twoT) cycle
        nused = nused + 1; c%newidx = nused
        ! the states to be written in the basis of the tower, v(d, nst), and their weights occ
        if (nat .and. vfile) then
          allocate (r(c%d, c%d), w(c%d)); r = 0.0_dp
          do ib = 1, nblk
            if (bl(ib)%cb == ic) r = r + bl(ib)%m
          end do
          tr = tr + sum([(r(i, i), i = 1, c%d)])
          deallocate (r, w)
          c%nst = c%nvf; allocate (c%v(c%d, c%nst), c%occ(c%nst))
          c%v = c%vf; c%occ = c%occf
          trk = trk + sum(c%occ)
        else if (nat) then
          allocate (r(c%d, c%d), w(c%d)); r = 0.0_dp
          do ib = 1, nblk
            if (bl(ib)%cb == ic) r = r + bl(ib)%m
          end do
          r = 0.5_dp * (r + transpose(r))
          call symeig(r, w)
          c%nst = count(w > eps)
          allocate (c%v(c%d, c%nst), c%occ(c%nst))
          ! symeig orders the eigenvalues ascending: read from the end, largest weight first
          do i = 1, c%nst
            c%v(:, i) = r(:, c%d + 1 - i); c%occ(i) = w(c%d + 1 - i)
          end do
          tr = tr + sum(w); trk = trk + sum(c%occ)
          deallocate (r, w)
        else
          c%nst = c%d
          allocate (c%v(c%d, c%d), c%occ(c%d)); c%v = 0.0_dp; c%occ = -1.0_dp
          do i = 1, c%d
            c%v(i, i) = 1.0_dp
          end do
        end if
        nstat = nstat + c%nst
        ! expansion in jj states, with the transformation undone where a file exists
        nm = ntot; if (mod(ntot, 2) /= c%par) nm = ntot - 1   ! largest N of the parity of the channel
        fn = srg_file(twoT, c%twoJ, c%par)
        inquire (file=trim(fn), exist=ex)
        if (.not. ex .and. trim(fn) /= 'none' .and. c%twoJ <= 9) then
          write (*, '(a,a)') ' missing: ', trim(fn)
          error stop 'rho3_export: a three-nucleon file is missing (J <= 9/2 needs one per channel)'
        end if
        if (ex) then
          call srg3_open(fn, u, sh)
          if (lambda > 0.0_dp .and. abs(lambda - sh%lambda) > 1.0e-9_dp) error stop 'rho3_export: the files differ in lambda'
          lambda = sh%lambda
          allocate (slab(4 * sh%d), skip(int(sh%dlow, int64) * sh%dlow), tf(sh%dlow, sh%dlow), uu(sh%dlow, sh%d))
          ! labels of the bare states; H(lambda) is skipped; T; U (rows: evolved states, columns: bare states)
          read (u) slab, skip, tf, uu
          close (u)
          deallocate (skip)
          ! a Hamiltonian-only conversion of an earlier tool wrote U = 1 into a file of version 1
          if (sh%dlow == sh%d .and. count(uu /= 0.0_dp) == sh%d) then
            if (all([(uu(i, i) == 1.0_dp, i = 1, sh%d)])) then
              write (*, '(a,a)') ' U = 1 in ', trim(fn)
              error stop 'rho3_export: the three-nucleon file carries no transformation (U = 1)'
            end if
          end if
          c%nfull = sh%nmax; c%isrg = 1
          ! L <= J + 3/2: all L that couple with S <= 3/2 to J
          lmax = min(c%nfull, (c%twoJ + 3) / 2)
          call a3_build(set, c%nfull, lmax, twoT, .false.)
          call a3_chan(set, c%twoJ, c%par, c%nfull, ch)
          if (ch%d /= sh%d) error stop 'rho3_export: dimension of the full space differs'
          if (any(slab(1:ch%d) /= ch%aN) .or. any(slab(sh%d + 1:sh%d + ch%d) /= ch%aL) .or. &
              any(slab(2 * sh%d + 1:2 * sh%d + ch%d) /= ch%aS) .or. any(slab(3 * sh%d + 1:3 * sh%d + ch%d) /= ch%ai)) &
            error stop 'rho3_export: states of the three-nucleon file differ'
          if (count(ch%aN <= nm) /= c%d) error stop 'rho3_export: low space differs from the density file'
          ! the kinetic energy of the file against that between the states of this folder of blocks, N <= nlow
          call a3_chan(set, c%twoJ, c%par, sh%nlow, chl)
          if (chl%d /= sh%dlow) error stop 'rho3_export: dimension of the low space differs'
          call pair_kinetic(sh%omega, sh%nlow, opt)
          allocate (tm(chl%d, chl%d)); call a3_pair_matrix(chl, opt, tm)
          call srg3_check_states(fn, tf, tm)
          deallocate (tf, tm); call a3_free_chan(chl)
          ! bare states in the full space of the file, v^T U(1:d, :), then in its jj states, c = B U^T v
          allocate (tmp(c%nst, ch%d))
          call tmm(c%v, uu(1:c%d, :), tmp)
          allocate (c%c(ch%dj, c%nst))
          call mmt(ch%B, tmp, c%c)
          deallocate (slab, uu, tmp)
        else
          c%nfull = nm; c%isrg = 0
          call a3_build(set, nm, min(nm, (c%twoJ + 3) / 2), twoT, .false.)
          call a3_chan(set, c%twoJ, c%par, nm, ch)
          if (ch%d /= c%d) error stop 'rho3_export: dimension differs from the density file'
          allocate (c%c(ch%dj, c%nst))
          call mm(ch%B, c%v, c%c)
          if (conv) then
            ! the jj states of omega dilated into those of omega_bare with N <= nxs (l1 + l2 <= nm: the others get nothing)
            call jj_labels(c%twoJ, c%par, twoT, nxs, nm, jl)
            allocate (tmp(size(jl, 1), c%nst))
            call dil_jj(ch, c%c, jl, rad, tmp)
            deallocate (c%c); call move_alloc(tmp, c%c)
            c%nfull = nxs
          end if
        end if
        ! labels of the jj states: of the dilated basis, or of the channel of a3basis
        if (allocated(jl)) then
          c%dj = size(jl, 1)
          call move_alloc(jl, c%lab)
        else
          c%dj = ch%dj
          allocate (c%lab(ch%dj, 8))
          c%lab(:, 1) = ch%n1; c%lab(:, 2) = ch%l1; c%lab(:, 3) = ch%s
          c%lab(:, 4) = ch%j1; c%lab(:, 5) = ch%t
          c%lab(:, 6) = ch%n2; c%lab(:, 7) = ch%l2; c%lab(:, 8) = ch%twoI
        end if
        ! weight outside the space written: 1 - |c_a|^2, weighted with occ (natural states) or summed
        do i = 1, c%nst
          wout = wout + merge(c%occ(i), 1.0_dp, c%occ(i) >= 0.0_dp) * (1.0_dp - sum(c%c(:, i)**2))
        end do
        ! orthonormality of the states written
        allocate (g(c%nst, c%nst))
        call tmm(c%c, c%c, g)
        do i = 1, c%nst
          g(i, i) = g(i, i) - 1.0_dp
        end do
        if (c%nst > 0) devn = max(devn, maxval(abs(g)))
        deallocate (g)
        call a3_free_chan(ch)
        call system_clock(c1)
        write (*, '(a,i3,a,a,a,i1,a,i5,a,i5,a,i7,a,i3,a,i2,a,f7.1,a)') '   J = ', c%twoJ, '/2', &
          '+-'(c%par + 1:c%par + 1), ', T = ', &
          c%twoT, '/2:', c%d, ' states,', c%nst, ' written,', c%dj, ' jj states, N <=', c%nfull, ', transformed: ', c%isrg, &
          ' (', real(c1 - c0, dp) / rate, ' s)'
      end associate
    end do
  end do
  if (nat) write (*, '(a,es9.2,a,es10.3)') ' natural states: weight cut', eps, ', weight left out', tr - trk
  write (*, '(a,i6,a,es9.2)') ' states written:', nstat, ', largest deviation from orthonormality', devn
  write (*, '(a,es10.3)') ' weight outside the space of the states written (sum of occ (1 - |c|^2)):', wout
  ! ---- states file
  ! layout: INTERFACE.md, version 2 if the states are in the basis of omega_bare
  open (newunit=u, file=part_name(trim(fout) // '_states.bin'), access='stream', form='unformatted', status='replace', &
        action='write')
  if (conv) then
    write (u) int([31415, 2, 1, nused], int32)
    write (u) omb, hb2m, sqrt(hb2m / omb), lambda, rh(1), sqrt(hb2m / rh(1))
  else
    write (u) int([31415, 1, 1, nused], int32)
    write (u) rh(1), hb2m, sqrt(hb2m / rh(1)), lambda
  end if
  do k = 1, nused
    do ic = 1, nchan
      if (cd(ic)%newidx /= k) cycle
      write (u) int([cd(ic)%twoJ, cd(ic)%par, cd(ic)%twoT, cd(ic)%nst, cd(ic)%dj, cd(ic)%nfull, cd(ic)%isrg], int32)
      write (u) int(cd(ic)%lab, int32)
      write (u) cd(ic)%occ
      write (u) cd(ic)%c
    end do
  end do
  close (u)
  ! ---- density file
  open (newunit=u, file=part_name(trim(fout) // '_rho3.bin'), access='stream', form='unformatted', status='replace', action='write')
  write (u) int([27182, 1, int(hd(3)), 3, int(hd(5)), int(hd(6)), int(hd(7)), int(hd(8)), ntot, nused, nblk], int32)
  write (u) rh
  do k = 1, nused
    do ic = 1, nchan
      if (cd(ic)%newidx == k) write (u) int([cd(ic)%twoJ, cd(ic)%par, cd(ic)%twoT, cd(ic)%nst], int32)
    end do
  end do
  ! blocks between the states written, v'^T rho v; x: trace over all MT_a
  x = 0.0_dp
  do ib = 1, nblk
    associate (cb => cd(bl(ib)%cb), ck => cd(bl(ib)%ck))
      allocate (tmp(cb%nst, ck%d), r(cb%nst, ck%nst))
      call tmm(cb%v, bl(ib)%m, tmp); call mm(tmp, ck%v, r)
      write (u) int([cb%newidx, ck%newidx, bl(ib)%mta], int32); write (u) r
      if (bl(ib)%cb == bl(ib)%ck) then
        do i = 1, cb%nst
          x = x + r(i, i)
        end do
      end if
      if (nat) then
        do i = 1, cb%nst
          r(i, i) = 0.0_dp
        end do
        if (cb%nst > 0) dev = max(dev, maxval(abs(r)))
      end if
      deallocate (tmp, r)
    end associate
  end do
  close (u)
  call rename_file(part_name(trim(fout) // '_rho3.bin'), trim(fout) // '_rho3.bin')
  write (*, '(a,f16.12)') ' trace of the density written (all MT_a):', x
  if (nat) write (*, '(a,es9.2)') ' largest element off the diagonal:', dev
  call system_clock(c1)
  write (*, '(a,a,a,a,a,f8.1,a)') ' wrote ', trim(fout) // '_states.bin', ', ', trim(fout) // '_rho3.bin', ' (', &
    real(c1 - c0, dp) / rate, ' s)'
  if (trim(frq) /= 'none' .and. .not. vfile) then
    if (.not. nat) error stop 'rho3_export: the density at q is written between natural states only (MODE = nat)'
    call export_q()
  end if
  ! last: run_rho2.sh takes the states file as the sign that the export is complete
  call rename_file(part_name(trim(fout) // '_states.bin'), trim(fout) // '_states.bin')
contains

  !> PREFIX_J<2J><p|m>.bin of the three-nucleon files for T3 = twoT / 2 ('none' without a prefix)
  function srg_file(twoT, twoJ, par) result(fn)
    integer, intent(in) :: twoT, twoJ, par
    character(500) :: fn
    fn = 'none'
    if (trim(pre((twoT + 1) / 2)) /= 'none') write (fn, '(a,a,i0,a,a)') trim(pre((twoT + 1) / 2)), '_J', twoJ, &
      'pm'(par + 1:par + 1), '.bin'
  end function srg_file

  !> Moments of the density at q between the natural states, C_p(i', i) = v_i'^T C_p v_i, for every block of RHOQ; file
  !> OUT_rho3q.bin (INTERFACE.md).  Printed: the largest part of a moment outside the space of the natural states.
  subroutine export_q()
    integer(int32) :: qh(11), b7(7), c4(4)
    real(dp) :: qr(4), outside, big, x2
    real(dp), allocatable :: cm(:, :, :), cn(:, :, :), t1(:, :), t2(:, :)
    integer :: uq, uo, nb, ibq, ip, nbw, nchq
    integer(int64) :: nel
    open (newunit=uq, file=trim(frq), access='stream', form='unformatted', status='old', action='read')
    read (uq) qh, qr
    ! the file must have the channels of the density file (layout: rhoq_write of rhoq); qr: omega, b, scale, E
    if (qh(1) /= 27183 .or. qh(4) /= 3) error stop 'rho3_export: not a file of the three-nucleon density at q'
    nchq = qh(10); nb = qh(11)
    if (nb < 1) error stop 'rho3_export: the file at q has no blocks (incomplete)'
    if (nchq /= nchan .or. qh(9) /= ntot) error stop 'rho3_export: the file at q does not fit the density file'
    do ic = 1, nchq
      read (uq) c4
      if (c4(1) /= cd(ic)%twoJ .or. c4(2) /= cd(ic)%par .or. c4(3) /= cd(ic)%twoT .or. c4(4) /= cd(ic)%d) &
        error stop 'rho3_export: channels of the file at q differ'
    end do
    open (newunit=uo, file=part_name(trim(fout) // '_rho3q.bin'), access='stream', form='unformatted', status='replace', &
          action='write')
    ! the last word, the number of blocks, is written at the end
    write (uo) int([27184, 1, int(qh(3)), 3, int(qh(5)), int(qh(6)), int(qh(7)), int(qh(8)), ntot, nused, 0], int32)
    write (uo) qr
    do k = 1, nused
      do ic = 1, nchan
        if (cd(ic)%newidx == k) write (uo) int([cd(ic)%twoJ, cd(ic)%par, cd(ic)%twoT, cd(ic)%nst], int32)
      end do
    end do
    outside = 0.0_dp; big = 0.0_dp; nbw = 0; nel = 0
    do ibq = 1, nb
      ! b7: cb, ck, K, L, k, 2 T_s, number of moments
      read (uq) b7
      allocate (cm(cd(b7(1))%d, cd(b7(2))%d, b7(7))); read (uq) cm
      associate (cb => cd(b7(1)), ck => cd(b7(2)))
        ! a channel without a block of rho_3 at q = 0 has no states: all of it counts as part outside
        if (.not. cb%used .or. .not. ck%used) then
          outside = max(outside, maxval(abs(cm))); big = max(big, maxval(abs(cm)))
          deallocate (cm); cycle
        end if
        allocate (cn(cb%nst, ck%nst, b7(7)), t1(cb%nst, ck%d), t2(cb%d, ck%d))
        do ip = 1, b7(7)
          call tmm(cb%v, cm(:, :, ip), t1); call mm(t1, ck%v, cn(:, :, ip))
          ! part outside the natural states: C - v v^T C v v^T
          allocate (tmp(cb%d, ck%nst)); call mm(cb%v, cn(:, :, ip), tmp); call mmt(tmp, ck%v, t2); deallocate (tmp)
          x2 = maxval(abs(cm(:, :, ip) - t2)); outside = max(outside, x2); big = max(big, maxval(abs(cm(:, :, ip))))
        end do
        if (cb%nst > 0 .and. ck%nst > 0) then
          write (uo) int([cb%newidx, ck%newidx, b7(3), b7(4), b7(5), b7(6), b7(7)], int32); write (uo) cn
          nbw = nbw + 1; nel = nel + size(cn, kind=int64)
        end if
        deallocate (cn, t1, t2)
      end associate
      deallocate (cm)
    end do
    close (uq)
    ! number of blocks into the header (word 11, byte 41)
    write (uo, pos=41) int(nbw, int32)
    close (uo)
    call rename_file(part_name(trim(fout) // '_rho3q.bin'), trim(fout) // '_rho3q.bin')
    call system_clock(c1)
    write (*, '(a,a,a,i6,a,f8.3,a,es9.2,a,es9.2,a,f8.1,a)') ' wrote ', trim(fout) // '_rho3q.bin', ':', nbw, ' blocks,', &
      nel * 8.0_dp / 1.0e6_dp, ' MB; largest part outside the natural states', outside, ' (largest moment', big, ') (', &
      real(c1 - c0, dp) / rate, ' s)'
  end subroutine export_q
end program rho3_export
