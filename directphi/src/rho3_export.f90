!> Three-nucleon density of phi3_dens -> the two files of INTERFACE.md for the evaluation of three-nucleon operators:
!> the three-nucleon states in the jj oscillator basis of a3basis with the SRG transformation undone, and the
!> density between these states.
!>
!>   rho3_export RHO SRG1 SRG3 OUT [MODE [EPS [CFPDIR|- [RHOQ]]]]
!>
!> RHO: OUT_rho.bin of phi3_dens.  SRG1, SRG3: prefixes of the three-nucleon evolution files for
!> T3 = 1/2 and 3/2 (PREFIX_J<2J><p|m>.bin; 'none': no transformation).  A state a of a channel with a file becomes
!>   |a, bare> = sum_a~ U(a, a~) |a~>      (U: rows of the low space; H(lambda) = U H U^T),
!> expanded in the jj states of the full space of the file; other channels are written as they are.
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
  use pairme, only: hb2m
  use a3basis, only: a3set, a3_build, chan, a3_chan, a3_free_chan, a3_set_cache
  implicit none
  type blk
    integer :: cb = 0, ck = 0, mta = 0
    real(dp), allocatable :: m(:, :)
  end type blk
  type cdat
    integer :: twoJ = 0, par = 0, twoT = 0, d = 0, nst = 0, dj = 0, nfull = 0, isrg = 0, newidx = 0
    logical :: used = .false.
    real(dp), allocatable :: v(:, :), occ(:), c(:, :), vf(:, :), occf(:)
    integer :: nvf = 0
    integer, allocatable :: lab(:, :)
  end type cdat
  character(500) :: frho, pre(2), fout, mode, arg, cfpdir, fn, frq
  integer(int32) :: hd(11), ch4(4), b4(3), shd(6)
  real(dp) :: rh(3), eps, lambda, srhd(4), tr, trk, dev, devn, x, f
  type(blk), allocatable :: bl(:)
  type(cdat), allocatable, target :: cd(:)
  type(a3set) :: set
  type(chan) :: ch
  integer(int32), allocatable :: slab(:)
  real(dp), allocatable :: r(:, :), w(:), uu(:, :), tmp(:, :), skip(:), g(:, :)
  integer :: u, nchan, nblk, ic, ib, i, k, ntot, nm, nused, nstat, twoT, lmax
  logical :: nat, ex, vfile
  integer(int32) :: vh(3), v3(3)
  integer :: uv
  integer(int64) :: c0, c1, rate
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
  call a3_set_cache(cfpdir)
  call system_clock(c0, rate)
  call ho_init()
  ! ---- density in the basis of the tower
  open (newunit=u, file=trim(frho), access='stream', form='unformatted', status='old', action='read')
  read (u) hd, rh
  if (hd(1) /= 27182 .or. hd(4) /= 3) error stop 'rho3_export: not a three-nucleon density file'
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
  ! ---- states
  tr = 0.0_dp; trk = 0.0_dp; nused = 0; nstat = 0; lambda = 0.0_dp; dev = 0.0_dp; devn = 0.0_dp
  do twoT = 1, 3, 2
    do ic = 1, nchan
      associate (c => cd(ic))
        if (.not. c%used .or. c%twoT /= twoT) cycle
        nused = nused + 1; c%newidx = nused
        ! transformation of the states: v(d, nst), weights occ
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
        nm = ntot; if (mod(ntot, 2) /= c%par) nm = ntot - 1
        fn = 'none'
        if (trim(pre((twoT + 1) / 2)) /= 'none') write (fn, '(a,a,i0,a,a)') trim(pre((twoT + 1) / 2)), '_J', c%twoJ, &
          'pm'(c%par + 1:c%par + 1), '.bin'
        inquire (file=trim(fn), exist=ex)
        if (ex) then
          open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read')
          read (u) shd, srhd
          if (shd(1) /= c%twoJ .or. shd(2) /= c%par .or. shd(6) < c%d) error stop 'rho3_export: three-nucleon file does not fit'
          if (abs(srhd(1) - rh(1)) > 1.0e-9_dp) error stop 'rho3_export: omega of the three-nucleon file differs'
          lambda = srhd(2)
          allocate (slab(4 * shd(5)), skip(2 * int(shd(6), int64) * shd(6)), uu(shd(6), shd(5)))
          read (u) slab, skip, uu
          close (u)
          deallocate (skip)
          c%nfull = shd(3); c%isrg = 1
          lmax = min(c%nfull, (c%twoJ + 3) / 2)
          call a3_build(set, c%nfull, lmax, twoT, .false.)
          call a3_chan(set, c%twoJ, c%par, c%nfull, ch)
          if (ch%d /= shd(5)) error stop 'rho3_export: dimension of the full space differs'
          if (any(slab(1:ch%d) /= ch%aN) .or. any(slab(shd(5) + 1:shd(5) + ch%d) /= ch%aL) .or. &
              any(slab(2 * shd(5) + 1:2 * shd(5) + ch%d) /= ch%aS) .or. any(slab(3 * shd(5) + 1:3 * shd(5) + ch%d) /= ch%ai)) &
            error stop 'rho3_export: states of the three-nucleon file differ'
          if (count(ch%aN <= nm) /= c%d) error stop 'rho3_export: low space differs from the density file'
          ! rows of the natural states in the full space: v^T U(1:d, :)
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
        end if
        c%dj = ch%dj
        allocate (c%lab(ch%dj, 8))
        c%lab(:, 1) = ch%n1; c%lab(:, 2) = ch%l1; c%lab(:, 3) = ch%s; c%lab(:, 4) = ch%j1; c%lab(:, 5) = ch%t
        c%lab(:, 6) = ch%n2; c%lab(:, 7) = ch%l2; c%lab(:, 8) = ch%twoI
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
  ! ---- states file
  open (newunit=u, file=trim(fout) // '_states.bin', access='stream', form='unformatted', status='replace', action='write')
  write (u) int([31415, 1, 1, nused], int32)
  write (u) rh(1), hb2m, sqrt(hb2m / rh(1)), lambda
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
  open (newunit=u, file=trim(fout) // '_rho3.bin', access='stream', form='unformatted', status='replace', action='write')
  write (u) int([27182, 1, int(hd(3)), 3, int(hd(5)), int(hd(6)), int(hd(7)), int(hd(8)), ntot, nused, nblk], int32)
  write (u) rh
  do k = 1, nused
    do ic = 1, nchan
      if (cd(ic)%newidx == k) write (u) int([cd(ic)%twoJ, cd(ic)%par, cd(ic)%twoT, cd(ic)%nst], int32)
    end do
  end do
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
        f = 0.0_dp
        do i = 1, cb%nst
          f = f + abs(r(i, i))
          r(i, i) = 0.0_dp
        end do
        if (cb%nst > 0) dev = max(dev, maxval(abs(r)))
      end if
      deallocate (tmp, r)
    end associate
  end do
  close (u)
  write (*, '(a,f16.12)') ' trace of the density written (all MT_a):', x
  if (nat) write (*, '(a,es9.2)') ' largest element off the diagonal:', dev
  call system_clock(c1)
  write (*, '(a,a,a,a,a,f8.1,a)') ' wrote ', trim(fout) // '_states.bin', ', ', trim(fout) // '_rho3.bin', ' (', &
    real(c1 - c0, dp) / rate, ' s)'
  if (trim(frq) /= 'none' .and. .not. vfile) then
    if (.not. nat) error stop 'rho3_export: the density at q is written between natural states only (MODE = nat)'
    call export_q()
  end if
contains

  !> moments of the density at q between the natural states
  subroutine export_q()
    integer(int32) :: qh(11), b7(7), c4(4)
    real(dp) :: qr(4), outside, big, x2
    real(dp), allocatable :: cm(:, :, :), cn(:, :, :), t1(:, :), t2(:, :)
    integer :: uq, uo, nb, ibq, ip, nbw, nchq
    integer(int64) :: nel
    open (newunit=uq, file=trim(frq), access='stream', form='unformatted', status='old', action='read')
    read (uq) qh, qr
    if (qh(1) /= 27183 .or. qh(4) /= 3) error stop 'rho3_export: not a file of the three-nucleon density at q'
    nchq = qh(10); nb = qh(11)
    if (nchq /= nchan .or. qh(9) /= ntot) error stop 'rho3_export: the file at q does not fit the density file'
    do ic = 1, nchq
      read (uq) c4
      if (c4(1) /= cd(ic)%twoJ .or. c4(2) /= cd(ic)%par .or. c4(3) /= cd(ic)%twoT .or. c4(4) /= cd(ic)%d) &
        error stop 'rho3_export: channels of the file at q differ'
    end do
    open (newunit=uo, file=trim(fout) // '_rho3q.bin', access='stream', form='unformatted', status='replace', action='write')
    write (uo) int([27184, 1, int(qh(3)), 3, int(qh(5)), int(qh(6)), int(qh(7)), int(qh(8)), ntot, nused, 0], int32)
    write (uo) qr
    do k = 1, nused
      do ic = 1, nchan
        if (cd(ic)%newidx == k) write (uo) int([cd(ic)%twoJ, cd(ic)%par, cd(ic)%twoT, cd(ic)%nst], int32)
      end do
    end do
    outside = 0.0_dp; big = 0.0_dp; nbw = 0; nel = 0
    do ibq = 1, nb
      read (uq) b7
      allocate (cm(cd(b7(1))%d, cd(b7(2))%d, b7(7))); read (uq) cm
      associate (cb => cd(b7(1)), ck => cd(b7(2)))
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
    ! number of blocks into the header
    write (uo, pos=41) int(nbw, int32)
    close (uo)
    call system_clock(c1)
    write (*, '(a,a,a,i6,a,f8.3,a,es9.2,a,es9.2,a,f8.1,a)') ' wrote ', trim(fout) // '_rho3q.bin', ':', nbw, ' blocks,', &
      nel * 8.0_dp / 1.0e6_dp, ' MB; largest part outside the natural states', outside, ' (largest moment', big, ') (', &
      real(c1 - c0, dp) / rate, ' s)'
  end subroutine export_q
end program rho3_export
