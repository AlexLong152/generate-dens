!> Two-nucleon density by the inductive construction C(Phi_1, Phi_1) = Phi_2 (module ind2n), for any nucleus for which
!> a provider supplies Phi_1 (cluster states of A-1 nucleons x nucleon) and the table Phi_1[beta] of the cluster states.
!>
!>   rho2_ind INPUT.nml
!>
!> &run
!>   provider = 'he4'      4He of he4_solve: cluster states = antisymmetric oscillator states of three nucleons (a3basis)
!>            = 'faddeev'  3H, 3He of ../faddeev (momentum space), expanded in oscillator functions (homega, nho);
!>                         cluster states = pair states, table Phi_1[beta] = recoupling of the pair
!>   wf       wave-function file
!>   jdens    largest j of the pair partial waves of the density (5)
!>   lmaxq    largest multipole of the shift of the spectators (default 2 jdens + 2 J: all)
!>   dump     downloaded density file converted by tools/dump_2N.py: kinematics, momenta and reference values
!>   energy, angle   photon energy (MeV) and angle (deg) in the c.m. frame, if there is no dump
!>   kinfile  list of points, one per line: energy angle [dump [fnorm]]  (text after # is a comment; replaces dump, energy, angle; with a dump the
!>            kinematics stored in it are used and one line of deviations is printed, frame 'k ')
!>   save     write the reduced densities to the store (default .false.);  wftag: name of the wave function in the file names
!>   load     store file to read instead of a calculation (with dump: comparison)
!>   table    prefix: for every point with a dump the densities are written on the momenta and in the channel layout
!>            of the dump, frame 'k ' (files PREFIX_<energy>MeV_<angle>deg_<evolved|back3N|backpairs>.bin, and the same
!>            with _m0: entries with m12' /= m12 or M' /= M set to zero if tablem0 = .true.); layout of the dump
!>            (tools/dump_2N.py) with rho as real64; tools/write_2N_h5.py makes an HDF5 file of the downloaded form
!> Store: $DENS_SAVED (default ~/.dens-saved), files
!>   rho/Rho_n=2_Z=<Z>_N=<N>_energy=<E>MeV_Theta=<angle>deg_wf=<WFTAG>_gen=<GEN>_<time>.bin,  GEN = inductive (no SRG),
!>   srg<lambda>-evolved, srg<lambda>-back3N; content: ind2n, rd_write (reduced densities R^{K L k} in the oscillator
!>   basis of the pair, from which every entry of the density at any pair momenta follows: rd_momentum, geom, isof).
!>   A point whose file exists is not computed again.
!>   srg      (he4) prefix of the three-nucleon transformations of a3_srg (files PREFIX_J<2J><p|m>.bin); with ufile:
!>            the density is transformed back, rho = 2 rho[U3^T Psi; pair inside the triple] - rho[U2^T Psi; pair]
!>   ufile    pair transformation of ../srg/srg_nn (mesh 200 48 5 10 36);  npair: quanta of the pair basis (80)
!>   fnorm    the values of the dump are divided by fnorm (norm of the wave function behind the file; default 1)
!>   checkswap  (he4) also compute the density of the pair 1 2 with the nucleons 3 4 as spectators from the wave
!>            function itself; it must agree with the density of the pair 3 4
!> /
!> The comparison with a dump is made in four frames: 'k ': k along z, k' in the xz-plane, q = k - k'; 'q ': q along z;
!> a trailing '-': q reversed.
program rho2_ind
  use kinds
  use quadrature, only: radial_mesh, gauleg, spline_setup
  use fastla
  use ho_lib
  use ho_ops
  use pairme, only: hb2m, pairop, pair_from_ufile
  use a3basis
  use he4_wf
  use ind2n
  use omp_lib
  implicit none
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
  character(400) :: provider, wf, dump, arg, srg, ufile, kinfile, wftag, load, store, line, stem, gen, table
  logical :: tablem0
  character(400), allocatable :: kdump(:)
  real(dp), allocatable :: ken(:), kan(:), kfn(:)
  integer :: nkin, ik, stat, zz, nn
  logical :: save, brief, found
  integer :: jdens, lmaxq, nho, u, ios, npair
  real(dp) :: homega, energy, angle, t0, qabs, omv, thv, dmx, xmx
  logical :: checkswap, back
  real(dp) :: fnorm
  namelist /run/ provider, wf, jdens, lmaxq, dump, energy, angle, homega, nho, srg, ufile, npair, checkswap, fnorm, kinfile, save, wftag, load, table, tablem0
  type(chain_t) :: ch, ch3
  type(phi2_t) :: p2, p3, ps
  type(rdens_t) :: rd, rd3, rd2, rdb, rds
  type(pbasis_t) :: pbb
  type(pairop) :: uop
  ! reference
  integer :: nchf = 0, npg = 0, nidx = 0
  integer(4), allocatable :: qn(:, :), fidx(:, :)
  real(dp), allocatable :: pg(:), wpg(:)
  real(4), allocatable :: rho(:, :, :)
  real(dp) :: qvf, thqf

  provider = 'he4'; wf = ''; dump = ''; srg = 'none'; ufile = ''; npair = 80; checkswap = .false.; fnorm = 1.0_dp; kinfile = ''; save = .false.; wftag = 'wf'; load = ''; table = ''; tablem0 = .false.; jdens = 5; lmaxq = -1; energy = 0.0_dp; angle = 0.0_dp; homega = 24.0_dp; nho = 40
  call get_command_argument(1, arg)
  open (newunit=u, file=trim(arg), status='old', action='read'); read (u, nml=run, iostat=ios); close (u)
  if (ios /= 0) stop 'rho2_ind: cannot read the namelist run'
  back = trim(provider) == 'he4' .and. trim(srg) /= 'none' .and. len_trim(ufile) > 0
  t0 = omp_get_wtime()
  call ho_init()
  call get_environment_variable('HOME', arg, status=stat)
  store = '.dens-saved'; if (stat == 0 .and. len_trim(arg) > 0) store = trim(arg)//'/.dens-saved'
  call get_environment_variable('DENS_SAVED', arg, status=stat)
  if (stat == 0 .and. len_trim(arg) > 0) store = arg
  if (save) call execute_command_line('mkdir -p "'//trim(store)//'/rho"')

  ! ---- a stored density
  if (len_trim(load) > 0) then
    call rd_read(trim(load), rd, zz, nn, energy, angle)
    write (*, '(a,a)') ' read ', trim(load)
    write (*, '(a,i2,a,i2,a,f9.3,a,f8.3,a,f10.7,a,i5,a,i3,a)') ' Z =', zz, ', N =', nn, ', energy', energy, ' MeV, angle', angle, ' deg, q =', rd%q, ' fm^-1,', rd%nb, &
      ' blocks, pair basis with', rd%pb%nq, ' quanta'
    if (len_trim(dump) > 0) then
      call read_dump(trim(dump)); call rd_momentum(rd, pg); call compare(rd, 'stored', .false.)
      if (len_trim(table) > 0) call write_table(rd, 'stored')      ! table of a stored density in the layout of the dump
      if (len_trim(ufile) > 0) then                                 ! pair transformation of the stored (evolved) density
        if (abs(sqrt(hb2m / homega) - rd%b) > 1e-6_dp * rd%b) stop 'rho2_ind: homega does not give the b of the stored density'
        call pair_from_ufile(trim(ufile), mesh, homega, npair, uop)
        call rd_pairu(rd, uop, npair, rd2)
        write (*, '(a,i3,a,f7.2,a,f12.9,a,f12.9)') ' pair transformation U2 (', npair, ' quanta, hbar omega', homega, &
          ' MeV): trace of the K = 0 part / (2J+1)', rd_trace(rd), ' ->', rd_trace(rd2)
        call rd_momentum(rd2, pg); call compare(rd2, 'stored, back (pairs)', .false.)
        if (len_trim(table) > 0) call write_table(rd2, 'backpairs')
      end if
    end if
    stop
  end if

  ! ---- kinematic points
  if (len_trim(kinfile) > 0) then
    open (newunit=u, file=trim(kinfile), status='old', action='read')
    nkin = 0
    do
      read (u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '#') > 0) line = line(:index(line, '#') - 1)     ! text after # is a comment
      if (len_trim(line) > 0) nkin = nkin + 1
    end do
    rewind (u)
    allocate (ken(nkin), kan(nkin), kdump(nkin), kfn(nkin)); kdump = ''; kfn = 1.0_dp; ik = 0
    do
      read (u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '#') > 0) line = line(:index(line, '#') - 1)
      if (len_trim(line) == 0) cycle
      ik = ik + 1
      read (line, *) ken(ik), kan(ik)
      call token(line, 3, kdump(ik)); call token(line, 4, arg)
      if (len_trim(arg) > 0) read (arg, *) kfn(ik)
    end do
    close (u)
    brief = .true.
  else
    nkin = 1; allocate (ken(1), kan(1), kdump(1), kfn(1)); ken = energy; kan = angle; kdump(1) = dump; kfn = fnorm; brief = .false.
  end if

  ! ---- Phi_1 of the nucleus and the successor step
  select case (trim(provider))
  case ('he4'); call provide_he4()
  case ('faddeev'); call provide_faddeev()
  case default; stop 'rho2_ind: unknown provider'
  end select
  write (*, '(a,i2,a,i2,a,i2,a,i3,a,f8.5,a,i7,a,f12.9,a,f7.1,a)') ' chain amplitudes Phi_2(x_A, x_A-1 | gamma): A =', ch%A, ', 2J =', ch%twoJ, ', 2MT =', ch%twoMT, &
    ', N <=', ch%nmax, ', b =', ch%b, ' fm,', ch%nst, ' strands, norm', chain_norm(ch), ' (', omp_get_wtime() - t0, ' s)'
  flush (6)

  if (lmaxq < 0) lmaxq = 2 * jdens + ch%twoJ

  ! ---- coupling of the two active nucleons
  call couple(ch, jdens, p2)
  write (*, '(a,i5,a,f12.9,a,i2,a,es9.2,a,f7.1,a)') ' Phi_2 in pair partial waves:', p2%nb, ' blocks, weight', p2%wkept, ' in j <=', jdens, &
    ', weight of pair states forbidden by the Pauli principle', p2%wforb, ' (', omp_get_wtime() - t0, ' s)'
  flush (6)
  call ho_ops_init(max(ch%nmax, ch3%nmax, npair) / 2 + 1, max(ch%nmax, ch3%nmax) + lmaxq + 1, max(ch%nmax, ch3%nmax, npair))
  if (checkswap) call couple(ch, jdens, ps, swap=.true.)
  gen = 'inductive'
  if (back) then
    call couple(ch3, jdens, p3, swap=.true.)
    write (*, '(a,i3,a,i6,a,f12.9,a,es9.2,a,f7.1,a)') ' Phi_2 of U3^T Psi, pair inside the triple: N <=', ch3%nmax, ',', p3%nb, ' blocks, weight', p3%wkept, &
      ' of 1 in j <= jdens; weight of states of the pair 3 4 forbidden by the Pauli principle', p3%wforb, ' (', omp_get_wtime() - t0, ' s)'
    flush (6)
    call pair_from_ufile(trim(ufile), mesh, homega_he4(), npair, uop)
    call pbasis_make(pbb, jdens, npair, .false.)
    write (gen, '(a,f4.2)') 'srg', lambda
  end if
  if (brief) write (*, '(a)') ' point: energy (MeV), angle (deg), q (fm^-1) | density: deviation from the file in the frame k: max |ours - file| / largest value, the same' &
    //' without the first momentum point, rms, max with the weight p p'' sqrt(w w'') | weighted max of the entries with m'' = m | diagonal sums / (2J+1): file, ours'

  do ik = 1, nkin
    if (len_trim(kdump(ik)) > 0) then
      fnorm = kfn(ik); call read_dump(trim(kdump(ik)))
      qabs = qvf; energy = omv * hbarc; angle = thv * 180.0_dp / pi
    else
      energy = ken(ik); angle = kan(ik)
      omv = energy / hbarc; thv = angle * pi / 180.0_dp; qabs = 2.0_dp * omv * sin(0.5_dp * thv)
    end if
    if (brief) then
      write (*, '(a,f9.3,f8.2,f11.7,a,f8.1,a)') ' point', energy, angle, qabs, ' (', omp_get_wtime() - t0, ' s)'
    else
      write (*, '(a,f10.4,a,f9.4,a,f10.7,a)') ' kinematics: energy', energy, ' MeV, angle', angle, ' deg, q =', qabs, ' fm^-1'
    end if
    if (save) then
      if (back) then
        call lookup(trim(gen)//'-evolved', found)
        if (found) call lookup(trim(gen)//'-back3N', found)
      else
        call lookup(trim(gen), found)
      end if
      if (found .and. len_trim(kdump(ik)) == 0) then
        write (*, '(a)') '   in the store, not computed again'
        cycle
      end if
    end if

    call rho2_cluster(p2, qabs, lmaxq, rd)
    if (.not. brief) write (*, '(a,i6,a,f12.9,a,f7.1,a)') ' reduced densities:', rd%nb, ' blocks; trace of the K = 0 part / (2J+1):', rd_trace(rd), ' (', omp_get_wtime() - t0, ' s)'
    if (checkswap) then
      call rho2_cluster(ps, qabs, lmaxq, rds)
      call rd_maxdiff(rd, rds, dmx, xmx)
      write (*, '(a,es10.3,a,es10.3,a,f7.1,a)') ' pair 1 2 with the spectators 3 4 - pair 3 4 with the spectators 1 2: largest difference', dmx, &
        ', largest value', xmx, ' (', omp_get_wtime() - t0, ' s)'
    end if
    if (back) then
      call rho2_cluster(p3, qabs, lmaxq, rd3)
      call rd_pairu(rd, uop, npair, rd2)
      call rd_init(rdb, rd%A, rd%twoJ, rd%twoMT, rd%b, rd%q, pbb, lmaxq)
      call rd_axpy(real(rd%A - 2, dp), rd3, rdb); call rd_axpy(-real(rd%A - 3, dp), rd2, rdb)
      if (.not. brief) write (*, '(a,f12.9,a,f12.9,a,f12.9,a,f7.1,a)') ' traces: triple term', rd_trace(rd3), ', pair term', rd_trace(rd2), &
        ', transformed back (three-nucleon clusters)', rd_trace(rdb), ' (', omp_get_wtime() - t0, ' s)'
    end if
    flush (6)
    if (len_trim(kdump(ik)) > 0) then
      call rd_momentum(rd, pg); call compare(rd, 'evolved     ', brief)
      if (len_trim(table) > 0) call write_table(rd, 'evolved')
      if (back) then
        call rd_momentum(rdb, pg); call compare(rdb, 'back (3N)   ', brief)
        if (len_trim(table) > 0) call write_table(rdb, 'back3N')
        call rd_momentum(rd2, pg); call compare(rd2, 'back (pairs)', brief)
        if (len_trim(table) > 0) call write_table(rd2, 'backpairs')
      end if
    end if
    if (save) then
      if (back) then
        call put_store(rd, trim(gen)//'-evolved'); call put_store(rdb, trim(gen)//'-back3N')
      else
        call put_store(rd, trim(gen))
      end if
    end if
    flush (6)
  end do
  write (*, '(a,f8.1,a)') ' done (', omp_get_wtime() - t0, ' s)'
contains

  !> k-th blank-separated word of a line ('' if there is none)
  subroutine token(str, k, word)
    character(*), intent(in) :: str
    integer, intent(in) :: k
    character(*), intent(out) :: word
    integer :: i, n, i0
    word = ''; n = 0; i = 1
    do while (i <= len_trim(str))
      if (str(i:i) == ' ') then
        i = i + 1; cycle
      end if
      i0 = i
      do while (i <= len_trim(str))
        if (str(i:i) == ' ') exit
        i = i + 1
      end do
      n = n + 1
      if (n == k) then
        word = str(i0:i - 1); return
      end if
    end do
  end subroutine token

  subroutine store_stem(g)
    character(*), intent(in) :: g
    character(24) :: se, sa
    write (se, '(f16.3)') energy; write (sa, '(f16.3)') angle
    write (stem, '(a,i0,a,i0,a)') 'Rho_n=2_Z=', (ch%A + ch%twoMT) / 2, '_N=', (ch%A - ch%twoMT) / 2, '_energy='//trim(adjustl(se))//'MeV_Theta='//trim(adjustl(sa)) &
      //'deg_wf='//trim(wftag)//'_gen='//g
  end subroutine store_stem

  subroutine lookup(g, ok)
    character(*), intent(in) :: g
    logical, intent(out) :: ok
    character(600) :: tmp
    integer :: ul, io
    call store_stem(g)
    write (tmp, '(a,i0)') trim(store)//'/rho/.lookup_rho2_', getpid()
    call execute_command_line('ls -1 "'//trim(store)//'/rho/'//trim(stem)//'_"*.bin 2>/dev/null | tail -1 > "'//trim(tmp)//'"')
    open (newunit=ul, file=trim(tmp), status='old', action='read', iostat=io)
    ok = .false.
    if (io == 0) then
      read (ul, '(a)', iostat=io) line
      ok = io == 0 .and. len_trim(line) > 0
      close (ul, status='delete')
    end if
  end subroutine lookup

  subroutine put_store(r, g)
    type(rdens_t), intent(in) :: r
    character(*), intent(in) :: g
    character(15) :: st
    integer :: v8(8)
    logical :: ok
    call lookup(g, ok)
    if (ok) then
      write (*, '(a,a)') '   in the store: ', trim(stem); return
    end if
    call date_and_time(values=v8)
    write (st, '(i4.4,2i2.2,a,3i2.2)') v8(1), v8(2), v8(3), 'T', v8(5), v8(6), v8(7)
    call execute_command_line('mkdir -p "'//trim(store)//'/rho"')
    call rd_write(trim(store)//'/rho/'//trim(stem)//'_'//st//'.bin', r, (ch%A + ch%twoMT) / 2, (ch%A - ch%twoMT) / 2, energy, angle)
    write (*, '(a,a)') '   saved ', trim(stem)//'_'//st//'.bin'
  end subroutine put_store

  real(dp) function homega_he4() result(x)
    x = omega
  end function homega_he4

  !> 4He: Phi_1 = wave function in (antisymmetric three-nucleon states) x (nucleon 4); Phi_1[beta] = matrix B of a3basis.
  !> ch: chain amplitudes of Psi;  ch3 (with srg): of U3^T Psi, U3 the transformation of the nucleons 1 2 3.
  subroutine provide_he4()
    type(pbasis_t) :: pbg
    type(chan) :: c3
    real(dp), allocatable :: v(:, :), w(:, :), x(:, :)
    integer(4) :: hd6(6)
    character(500) :: fn
    logical :: lsrg, ex
    integer :: k, ic, is, i, dl, nqg, uh
    call he4_read_wf(trim(wf))
    nqg = nmax
    if (back) then
      do k = 1, nk
        write (fn, '(a,a,i0,a,a)') trim(srg), '_J', kc(k)%twoJ, 'pm'(kc(k)%par + 1:kc(k)%par + 1), '.bin'
        inquire (file=fn, exist=ex)
        if (.not. ex) cycle
        open (newunit=uh, file=fn, access='stream', form='unformatted', status='old', action='read'); read (uh) hd6; close (uh)
        nqg = max(nqg, int(hd6(3)))
      end do
    end if
    call pbasis_make(pbg, nqg + 1, nqg, .false.)
    ch%A = 4; ch%twoJ = 0; ch%par = 0; ch%twoMT = 0; ch%nmax = 0; ch%b = b; ch%gpair = .true.; ch%gpb = pbg
    ch%ngc = pbg%npc; allocate (ch%gc(ch%ngc))
    do ic = 1, pbg%npc
      associate (c => pbg%c(ic), gcl => ch%gc(ic))
        gcl%twoj = 2 * c%j; gcl%par = c%par; gcl%twot = 2 * c%t; gcl%ns = c%np; allocate (gcl%nq(c%np))
        do i = 1, c%nl
          do is = 1, c%nn(i)
            gcl%nq(c%off(i) + is) = 2 * (is - 1) + c%ls(i)
          end do
        end do
      end associate
    end do
    if (back) ch3 = ch
    do k = 1, nk
      call he4_channel(k, merge(srg, 'none' // repeat(' ', len(srg) - 4), back), c3, v, w, lsrg)
      dl = size(v, 1)
      allocate (x(c3%dj, 0:n4max))
      call successor(c3%B(:, 1:dl), v, x)           ! Phi_2(x4, x3 | pair 12) = sum_beta Phi_1[beta](x3 | pair) Phi_1(x4 | beta)
      call strands(ch, c3, x, kc(k)%twoJ, kc(k)%l4)
      if (back) then
        call successor(c3%B, w, x)
        call strands(ch3, c3, x, kc(k)%twoJ, kc(k)%l4)
      end if
      deallocate (x, v, w)
      call a3_free_chan(c3)
    end do
  end subroutine provide_he4

  !> strands of the chain from the amplitudes x(jj state of the three nucleons, n4) of one channel (J3, l4)
  subroutine strands(c, c3, x, twoJ3, l4)
    type(chain_t), intent(inout) :: c
    type(chan), intent(in) :: c3
    real(dp), intent(in) :: x(:, 0:)
    integer, intent(in) :: twoJ3, l4
    integer, allocatable :: smap(:, :, :, :), sic(:), sis(:), sl2(:), sI(:)
    real(dp), allocatable :: buf(:, :, :)
    integer :: g, ic, is, iI, nloc, loc, n2m, n4, n4m, n2x
    allocate (smap(maxval(c%gpb%c%np), 0:c3%nmax, 2, c%gpb%npc), sic(c3%dj), sis(c3%dj), sl2(c3%dj), sI(c3%dj))
    smap = 0; nloc = 0
    do g = 1, c3%dj
      ic = c%gpb%idx(c3%j1(g), c3%s(g), mod(c3%l1(g), 2), c3%t(g)); is = ppos(c%gpb%c(ic), c3%l1(g), c3%n1(g)); iI = (c3%twoI(g) - 2 * c3%l2(g) + 3) / 2
      if (ic == 0 .or. is == 0) stop 'rho2_ind: pair state outside the basis of the spectator cluster'
      if (smap(is, c3%l2(g), iI, ic) == 0) then
        nloc = nloc + 1; smap(is, c3%l2(g), iI, ic) = nloc; sic(nloc) = ic; sis(nloc) = is; sl2(nloc) = c3%l2(g); sI(nloc) = c3%twoI(g)
      end if
    end do
    allocate (buf(0:c3%nmax / 2, 0:ubound(x, 2), nloc)); buf = 0.0_dp
    do g = 1, c3%dj
      ic = c%gpb%idx(c3%j1(g), c3%s(g), mod(c3%l1(g), 2), c3%t(g)); is = ppos(c%gpb%c(ic), c3%l1(g), c3%n1(g)); iI = (c3%twoI(g) - 2 * c3%l2(g) + 3) / 2
      buf(c3%n2(g), :, smap(is, c3%l2(g), iI, ic)) = x(g, :)
    end do
    do loc = 1, nloc
      if (all(buf(:, :, loc) == 0.0_dp)) cycle
      n2m = max(0, (c3%nmax - c%gc(sic(loc))%nq(sis(loc)) - sl2(loc)) / 2)
      n4m = 0; n2x = 0
      do n4 = 0, ubound(x, 2)
        if (any(buf(0:n2m, n4, loc) /= 0.0_dp)) then
          n4m = n4; n2x = max(n2x, findloc(buf(0:n2m, n4, loc) /= 0.0_dp, .true., 1, back=.true.) - 1)
        end if
      end do
      c%nmax = max(c%nmax, c%gc(sic(loc))%nq(sis(loc)) + sl2(loc) + 2 * n2x + l4, c%gc(sic(loc))%nq(sis(loc)) + sl2(loc) + l4 + 2 * n4m)
      call chain_add(c, sic(loc), sis(loc), sl2(loc), sI(loc), twoJ3, 1, l4, twoJ3, 0, buf(0:n2m, 0:n4m, loc))
    end do
    ! largest number of quanta of a strand: n2 and n4 together
    do loc = 1, nloc
      if (all(buf(:, :, loc) == 0.0_dp)) cycle
      n2m = max(0, (c3%nmax - c%gc(sic(loc))%nq(sis(loc)) - sl2(loc)) / 2)
      do n4 = 0, ubound(x, 2)
        if (.not. any(buf(0:n2m, n4, loc) /= 0.0_dp)) cycle
        n2x = findloc(buf(0:n2m, n4, loc) /= 0.0_dp, .true., 1, back=.true.) - 1
        c%nmax = max(c%nmax, c%gc(sic(loc))%nq(sis(loc)) + sl2(loc) + 2 * n2x + l4 + 2 * n4)
      end do
    end do
  end subroutine strands

  !> 3H, 3He: wave function of the Faddeev solver psi(p12, p3, channel), channels |[(l s) j, (l3 1/2) I3] J = 1/2; (t 1/2) T>,
  !> expanded in oscillator functions with hbar omega = homega, quanta <= nho (integrals of the cubic spline through the
!> mesh values on a fine mesh: on the mesh of the wave function itself the functions with many nodes are not
!> orthonormal).  Phi_1(x3 | pair state) are the expansion
  !> coefficients; Phi_1[pair state](x2 | x1) = (-1)^(s + 3/2 - I) s^ I^ {1/2 1/2 s; l j I} for [1/2_1 x (l 1/2_2) I] j, with the
  !> coordinate of nucleon 2 relative to nucleon 1 (opposite to the pair momentum: (-1)^l included).
  subroutine provide_faddeev()
    integer :: twoMT, np, nq, nch, c, ip, iq, n1, n3, l1, l3, nm, twoIa
    real(dp) :: eb(4), b12, b3, cp, wn
    real(dp), allocatable :: p(:), wp(:), qq(:), wq(:), psi(:, :, :), f12(:, :, :), f3(:, :, :), a(:, :), t1(:, :)
    integer, allocatable :: cl(:), cs(:), cj(:), ct(:), clam(:), ctwoI(:), ctwoT(:)
    open (newunit=u, file=trim(wf), access='stream', form='unformatted', status='old', action='read')
    read (u) twoMT, np, nq, nch
    read (u) eb
    allocate (p(np), wp(np), qq(nq), wq(nq), psi(np, nq, nch), cl(nch), cs(nch), cj(nch), ct(nch), clam(nch), ctwoI(nch), ctwoT(nch))
    read (u) p, wp, qq, wq
    read (u) cl, cs, cj, ct, clam, ctwoI, ctwoT
    read (u) psi
    close (u)
    ch%A = 3; ch%twoJ = 1; ch%par = 0; ch%twoMT = twoMT; ch%nmax = nho; ch%b = sqrt(hb2m / homega)
    ch%ngc = 1; allocate (ch%gc(1)); ch%gc(1)%twoj = 1; ch%gc(1)%par = 0; ch%gc(1)%twot = 1; ch%gc(1)%ns = 1; allocate (ch%gc(1)%nq(1)); ch%gc(1)%nq = 0
    b12 = ch%b * sqrt(2.0_dp); b3 = ch%b * sqrt(1.5_dp); nm = nho / 2
    allocate (f12(np, 0:nm, 0:min(nho, maxval(cl))), f3(nq, 0:nm, 0:min(nho, maxval(clam))))
    call proj_table(np, p, b12, nm, min(nho, maxval(cl)), f12)
    call proj_table(nq, qq, b3, nm, min(nho, maxval(clam)), f3)
    wn = 0.0_dp
    do c = 1, nch
      wn = wn + sum(matmul(wp * p**2, psi(:, :, c)**2) * wq * qq**2)
      l1 = cl(c); l3 = clam(c)
      if (l1 + l3 > nho) cycle
      allocate (a(0:(nho - l1 - l3) / 2, 0:(nho - l1 - l3) / 2), t1(0:(nho - l1 - l3) / 2, nq))
      t1 = matmul(transpose(f12(:, 0:(nho - l1 - l3) / 2, l1)), psi(:, :, c))
      a = matmul(t1, f3(:, 0:(nho - l1 - l3) / 2, l3))
      do n1 = 0, (nho - l1 - l3) / 2; do n3 = 0, (nho - l1 - l3) / 2
        if (n1 + n3 > (nho - l1 - l3) / 2) a(n1, n3) = 0.0_dp
      end do; end do
      do twoIa = abs(2 * l1 - 1), 2 * l1 + 1, 2
        cp = phase(cs(c) + (3 - twoIa) / 2) * sqrt(real((2 * cs(c) + 1) * (twoIa + 1), dp)) * sixj(1, 1, 2 * cs(c), 2 * l1, 2 * cj(c), twoIa)
        if (cp == 0.0_dp) cycle
        call chain_add(ch, 1, 1, l1, twoIa, 2 * cj(c), 2 * ct(c), l3, ctwoI(c), ctwoT(c), cp * a)
      end do
      deallocate (a, t1)
    end do
    write (*, '(a,a)') ' wave function ', trim(wf)
    write (*, '(a,i3,a,i3,a,f12.8,a,f7.2,a,i3)') ' 2MT =', twoMT, ',', nch, ' channels, norm', wn, '; oscillator functions: hbar omega =', homega, ' MeV, quanta <=', nho
  end subroutine provide_faddeev

  !> f(i, n, l) = int dp p^2 phi_nl(p) S_i(p):  S_i = natural cubic spline through the unit vector e_i on the mesh x
  !> (zero beyond the last point), phi_nl(p) = bl^(3/2) R_nl(p bl); Gauss-Legendre points in every interval of the mesh
  subroutine proj_table(n, x, bl, nm, lm, f)
    integer, intent(in) :: n, nm, lm
    real(dp), intent(in) :: x(n), bl
    real(dp), intent(out) :: f(n, 0:nm, 0:lm)
    integer, parameter :: ng = 32
    real(dp) :: xg(ng), wg(ng), e(n), y2c(n, n), c(n), r(0:nm), lo, hi, pf, wt, h, aa, bb
    integer :: i, k, g, l, klo
    call gauleg(ng, xg, wg)
    do i = 1, n
      e = 0.0_dp; e(i) = 1.0_dp
      call spline_setup(n, x, e, y2c(:, i))
    end do
    f = 0.0_dp
    do k = 0, n - 1
      lo = 0.0_dp; if (k > 0) lo = x(k)
      hi = x(k + 1); klo = max(k, 1); h = x(klo + 1) - x(klo)
      do g = 1, ng
        pf = 0.5_dp * (hi + lo) + 0.5_dp * (hi - lo) * xg(g); wt = 0.5_dp * (hi - lo) * wg(g) * pf**2 * bl**1.5_dp
        aa = (x(klo + 1) - pf) / h; bb = (pf - x(klo)) / h
        c = ((aa**3 - aa) * y2c(klo, :) + (bb**3 - bb) * y2c(klo + 1, :)) * h**2 / 6.0_dp
        c(klo) = c(klo) + aa; c(klo + 1) = c(klo + 1) + bb
        do l = 0, lm
          call ho_radial(nm, l, pf * bl, r)
          do i = 0, nm
            f(:, i, l) = f(:, i, l) + wt * r(i) * c
          end do
        end do
      end do
    end do
  end subroutine proj_table

  subroutine read_dump(fn)
    character(*), intent(in) :: fn
    integer(4) :: h(3)
    real(dp) :: r4(4)
    integer :: ud
    open (newunit=ud, file=fn, access='stream', form='unformatted', status='old', action='read')
    read (ud) h, r4
    nchf = h(1); npg = h(2); nidx = h(3); omv = r4(1); thv = r4(2); qvf = r4(3); thqf = r4(4)
    if (allocated(qn)) deallocate (qn, fidx, pg, wpg, rho)
    allocate (qn(7, nchf), fidx(nchf, nchf), pg(npg), wpg(npg), rho(npg, npg, nidx))
    read (ud) qn, fidx, pg, wpg, rho
    if (fnorm /= 1.0_dp) rho = rho / real(fnorm, 4)
    close (ud)
    if (.not. brief) write (*, '(a,a,a,i4,a,i3,a,i6,a)') ' reference ', fn, ':', nchf, ' channels,', npg, ' momenta,', nidx, ' index pairs'
  end subroutine read_dump

  !> The density r (after rd_momentum) in the layout of the dump last read, frame 'k ': files of the namelist entry table
  subroutine write_table(r, label)
    type(rdens_t), intent(in) :: r
    character(*), intent(in) :: label
    integer, allocatable :: lst(:, :, :), nl(:, :)
    real(dp), allocatable :: tab(:, :, :)
    character(600) :: fn
    character(24) :: se, sa
    real(dp) :: cth, ph, f
    complex(dp) :: gg
    integer :: ib, a1, a2, ii, pcp, pc, ilp, il, k, ut, pass
    allocate (nl(r%pb%npc, r%pb%npc)); nl = 0
    do ib = 1, r%nb
      nl(r%blk(ib)%pcp, r%blk(ib)%pc) = nl(r%blk(ib)%pcp, r%blk(ib)%pc) + 1
    end do
    allocate (lst(maxval(nl), r%pb%npc, r%pb%npc)); nl = 0
    do ib = 1, r%nb
      nl(r%blk(ib)%pcp, r%blk(ib)%pc) = nl(r%blk(ib)%pcp, r%blk(ib)%pc) + 1
      lst(nl(r%blk(ib)%pcp, r%blk(ib)%pc), r%blk(ib)%pcp, r%blk(ib)%pc) = ib
    end do
    cth = sin(0.5_dp * thv); ph = pi
    allocate (tab(npg, npg, nidx)); tab = 0.0_dp
    !$omp parallel do private(a1, a2, ii, pcp, pc, ilp, il, k, ib, gg, f) schedule(dynamic, 8)
    do a2 = 1, nchf
      do a1 = 1, nchf
        ii = fidx(a1, a2)
        if (ii == 0) cycle
        if (.not. (qn(5, a1) == qn(5, a2) .and. qn(3, a1) <= r%pb%jd .and. qn(3, a2) <= r%pb%jd .and. mod(qn(1, a1) + qn(2, a1) + qn(4, a1), 2) == 1 &
                   .and. mod(qn(1, a2) + qn(2, a2) + qn(4, a2), 2) == 1)) cycle
        pcp = r%pb%idx(qn(3, a1), qn(2, a1), mod(qn(1, a1), 2), qn(4, a1)); pc = r%pb%idx(qn(3, a2), qn(2, a2), mod(qn(1, a2), 2), qn(4, a2))
        ilp = pil(r%pb%c(pcp), qn(1, a1)); il = pil(r%pb%c(pc), qn(1, a2))
        do k = 1, nl(pcp, pc)
          ib = lst(k, pcp, pc)
          f = isof(r, r%blk(ib)%iso, qn(4, a1), qn(4, a2), qn(5, a1))
          if (f == 0.0_dp) cycle
          gg = geom(r%twoJ, qn(7, a1), qn(7, a2), qn(3, a1), qn(6, a1), qn(3, a2), qn(6, a2), r%blk(ib)%K, r%blk(ib)%L, r%blk(ib)%kk, cth, ph)
          if (gg == (0.0_dp, 0.0_dp)) cycle
          tab(:, :, ii) = tab(:, :, ii) + real(gg, dp) * f * r%blk(ib)%mp(:, :, ilp, il)
        end do
      end do
    end do
    !$omp end parallel do
    write (se, '(f16.3)') energy; write (sa, '(f16.2)') angle
    do pass = 1, merge(2, 1, tablem0)
      if (pass == 2) then
        do a2 = 1, nchf; do a1 = 1, nchf
          if (fidx(a1, a2) /= 0 .and. (qn(6, a1) /= qn(6, a2) .or. qn(7, a1) /= qn(7, a2))) tab(:, :, fidx(a1, a2)) = 0.0_dp
        end do; end do
      end if
      fn = trim(table)//'_'//trim(adjustl(se))//'MeV_'//trim(adjustl(sa))//'deg_'//label//trim(merge('_m0', '   ', pass == 2))//'.bin'
      open (newunit=ut, file=trim(fn), access='stream', form='unformatted', status='replace')
      write (ut) int(nchf, 4), int(npg, 4), int(nidx, 4), omv, thv, qvf, thqf
      write (ut) qn, fidx, pg, wpg, tab
      close (ut)
      write (*, '(a,a)') '   table ', trim(fn)
    end do
  end subroutine write_table

  !> Entries of the density in the layout of the reference file and their deviations from it
  subroutine compare(r, label, short)
    type(rdens_t), intent(in) :: r
    character(*), intent(in) :: label
    logical, intent(in) :: short
    character(2), parameter :: fr(4) = ['k ', 'k-', 'q ', 'q-']
    integer, allocatable :: lst(:, :, :), nl(:, :)
    real(dp), allocatable :: ours(:, :)
    real(dp) :: cth, ph, gmax, dmax, ssq, f, trf(-1:1), tro(-1:1), dev(4), gmx(4), wim, d, dw, gw
    real(dp), allocatable :: pw(:, :)
    complex(dp) :: gg
    integer :: ib, ifr, a1, a2, ii, pcp, pc, ilp, il, k, i, nused, ibest, loc(4), ml(2)
    real(dp) :: dloc, vloc(2), dwloc, vwloc(2), dww, dsame, dwsame, odiff, fdiff, d2
    integer :: locw(4)
    allocate (pw(npg, npg))
    do i = 1, npg
      pw(:, i) = pg * sqrt(wpg) * pg(i) * sqrt(wpg(i))
    end do
    allocate (nl(r%pb%npc, r%pb%npc)); nl = 0
    do ib = 1, r%nb
      nl(r%blk(ib)%pcp, r%blk(ib)%pc) = nl(r%blk(ib)%pcp, r%blk(ib)%pc) + 1
    end do
    allocate (lst(maxval(nl), r%pb%npc, r%pb%npc)); nl = 0
    do ib = 1, r%nb
      nl(r%blk(ib)%pcp, r%blk(ib)%pc) = nl(r%blk(ib)%pcp, r%blk(ib)%pc) + 1
      lst(nl(r%blk(ib)%pcp, r%blk(ib)%pc), r%blk(ib)%pcp, r%blk(ib)%pc) = ib
    end do
    do ifr = 1, merge(1, 4, short)
      select case (ifr)
      case (1); cth = sin(0.5_dp * thv); ph = pi
      case (2); cth = -sin(0.5_dp * thv); ph = 0.0_dp
      case (3); cth = 1.0_dp; ph = 0.0_dp
      case (4); cth = -1.0_dp; ph = 0.0_dp
      end select
      gmax = 0.0_dp; dmax = 0.0_dp; ssq = 0.0_dp; trf = 0.0_dp; tro = 0.0_dp; wim = 0.0_dp; nused = 0; dloc = -1.0_dp; loc = 0; vloc = 0.0_dp; dw = 0.0_dp; gw = 0.0_dp; dwloc = -1.0_dp; locw = 0; vwloc = 0.0_dp; dsame = 0.0_dp; dwsame = 0.0_dp; odiff = 0.0_dp; fdiff = 0.0_dp; d2 = 0.0_dp
      !$omp parallel do private(a1, a2, ii, ours, pcp, pc, ilp, il, k, ib, gg, f, i, d, ml, dww) reduction(max:gmax, dmax, wim, dw, gw, dsame, dwsame, odiff, fdiff, d2) reduction(+:ssq, trf, tro, nused) schedule(dynamic, 8)
      do a2 = 1, nchf
        allocate (ours(npg, npg))
        do a1 = 1, nchf
          ii = fidx(a1, a2)
          if (ii == 0) cycle
          ours = 0.0_dp
          if (qn(5, a1) == qn(5, a2) .and. qn(3, a1) <= r%pb%jd .and. qn(3, a2) <= r%pb%jd .and. mod(qn(1, a1) + qn(2, a1) + qn(4, a1), 2) == 1 &
              .and. mod(qn(1, a2) + qn(2, a2) + qn(4, a2), 2) == 1) then
            pcp = r%pb%idx(qn(3, a1), qn(2, a1), mod(qn(1, a1), 2), qn(4, a1)); pc = r%pb%idx(qn(3, a2), qn(2, a2), mod(qn(1, a2), 2), qn(4, a2))
            ilp = pil(r%pb%c(pcp), qn(1, a1)); il = pil(r%pb%c(pc), qn(1, a2))
            do k = 1, nl(pcp, pc)
              ib = lst(k, pcp, pc)
              f = isof(r, r%blk(ib)%iso, qn(4, a1), qn(4, a2), qn(5, a1))
              if (f == 0.0_dp) cycle
              gg = geom(r%twoJ, qn(7, a1), qn(7, a2), qn(3, a1), qn(6, a1), qn(3, a2), qn(6, a2), r%blk(ib)%K, r%blk(ib)%L, r%blk(ib)%kk, cth, ph)
              if (gg == (0.0_dp, 0.0_dp)) cycle
              ours = ours + real(gg, dp) * f * r%blk(ib)%mp(:, :, ilp, il)
              wim = max(wim, abs(aimag(gg)))
            end do
          end if
          nused = nused + 1
          d = maxval(abs(ours - rho(:, :, ii)))
          if (d > dloc) then
            !$omp critical
            if (d > dloc) then
              ml = maxloc(abs(ours - rho(:, :, ii))); dloc = d; loc = [a1, a2, ml(1), ml(2)]; vloc = [ours(ml(1), ml(2)), real(rho(ml(1), ml(2), ii), dp)]
            end if
            !$omp end critical
          end if
          dww = maxval(abs(ours - rho(:, :, ii)) * pw)
          if (dww > dwloc) then
            !$omp critical
            if (dww > dwloc) then
              ml = maxloc(abs(ours - rho(:, :, ii)) * pw); dwloc = dww; locw = [a1, a2, ml(1), ml(2)]; vwloc = [ours(ml(1), ml(2)), real(rho(ml(1), ml(2), ii), dp)]
            end if
            !$omp end critical
          end if
          if (qn(6, a1) == qn(6, a2) .and. qn(7, a1) == qn(7, a2)) then
            dsame = max(dsame, d); dwsame = max(dwsame, dww)
          else
            odiff = max(odiff, maxval(abs(ours))); fdiff = max(fdiff, real(maxval(abs(rho(:, :, ii))), dp))
          end if
          dw = max(dw, dww); gw = max(gw, maxval(abs(rho(:, :, ii)) * pw), maxval(abs(ours) * pw))
          d2 = max(d2, maxval(abs(ours(2:, 2:) - rho(2:, 2:, ii))))
          dmax = max(dmax, d); gmax = max(gmax, maxval(abs(ours)), real(maxval(abs(rho(:, :, ii))), dp))
          ssq = ssq + sum((ours - rho(:, :, ii))**2)
          if (a1 == a2) then
            do i = 1, npg
              trf(qn(5, a1)) = trf(qn(5, a1)) + wpg(i) * pg(i)**2 * rho(i, i, ii); tro(qn(5, a1)) = tro(qn(5, a1)) + wpg(i) * pg(i)**2 * ours(i, i)
            end do
          end if
        end do
        deallocate (ours)
      end do
      !$omp end parallel do
      dev(ifr) = dmax; gmx(ifr) = gmax
      if (short) then
        write (*, '(3x,a,a,4es10.2,a,es10.2,a,2f11.7)') label, ':', dmax / gmax, d2 / gmax, sqrt(ssq / (real(nused, dp) * npg * npg)) / gmax, dw / gw, ' |', dwsame / gw, ' |', &
          sum(trf) / (r%twoJ + 1), sum(tro) / (r%twoJ + 1)
        return
      end if
      write (*, '(1x,a,a,a,a,es10.3,a,es10.3,a,f9.5,a,es10.3,a,es8.1)') label, ', frame ', fr(ifr), ': max |ours - file| / largest value =', dmax / gmax, ', rms =', &
        sqrt(ssq / (real(nused, dp) * npg * npg)) / gmax, ', largest value', gmax, '; with the weight p p'' sqrt(w w''):', dw / gw, ', imaginary part of the geometry', wim
      write (*, '(a,7i3,a,7i3,a,2f9.4,a,2es14.6)') '   largest deviation: outgoing (l s j t mt m 2M)', qn(:, loc(1)), ', incoming', qn(:, loc(2)), &
        ', p'', p =', pg(loc(3)), pg(loc(4)), ' fm^-1, ours, file', vloc
      write (*, '(a,es10.3)') '   max without the first momentum point (both indices):', d2 / gmax
      write (*, '(a,es10.3,a,es10.3,a,es10.3,a,es10.3)') '   entries with m'' = m, M'' = M only: max =', dsame / gmax, ', weighted', dwsame / gw, &
        '; other entries: largest |ours| / largest value =', odiff / gmax, ', largest |file| / largest value =', fdiff / gmax
      write (*, '(a,7i3,a,7i3,a,2f9.4,a,2es14.6)') '   largest weighted deviation: outgoing (l s j t mt m 2M)', qn(:, locw(1)), ', incoming', qn(:, locw(2)), &
        ', p'', p =', pg(locw(3)), pg(locw(4)), ' fm^-1, ours, file', vwloc
      if (ifr == 1) then
        write (*, '(a,3f12.8,a,f12.8)') '   diagonal sums / (2J+1) by mt = -1, 0, 1: file', trf / (r%twoJ + 1), '  total', sum(trf) / (r%twoJ + 1)
        write (*, '(a,3f12.8,a,f12.8)') '                                           ours', tro / (r%twoJ + 1), '  total', sum(tro) / (r%twoJ + 1)
      end if
    end do
    ibest = minloc(dev, 1)
    write (*, '(1x,a,a,a,a,es10.3)') label, ': best frame ', fr(ibest), ', deviation', dev(ibest) / gmx(ibest)
  end subroutine compare
end program rho2_ind
