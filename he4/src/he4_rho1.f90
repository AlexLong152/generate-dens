!> One-nucleon density of 4He in the form of the density files (32 entries) from the functions F(q) and S(q) of he4_back,
!> for the evolved state (F_lambda, S_lambda) and with the transformation undone up to three-nucleon clusters
!> (F_back(3N), S_back(3N)).
!>
!> Entries (2ms, 2mt, 2M, 2ms', 2mt', 2M', kappa, K), M = M' = 0, mt' = mt; photon momenta k = omega z,
!> k' = omega (sin theta, 0, cos theta), q = k - k'; e_kappa: spherical unit vectors (e_0 = z, e_+-1 = -+(x +- i y)/sqrt 2):
!>   K = 0:  delta(ms, ms') F/4
!>   K = 1:  delta(ms, ms') (F/4) e_kappa.(-k/4 - 3 q/8)  -  (i/8) S <ms| sigma |ms'>.(e_kappa x qhat)
!> Order of the entries as in the files: (K, kappa) = (0, 0), (1, -1), (1, 0), (1, 1); then mt, ms', ms = -1/2, 1/2.
!>
!>   he4_rho1 BACKFILE WFTAG [save|nosave [FILELIST DENSDIR]]
!>     BACKFILE: output of he4_back for a list of photon energies and angles; WFTAG: name of the wave function in the
!>     file names; save: write the densities to the store (default: not saved);
!>     FILELIST, DENSDIR: list "lambda energy angle hash name" of downloaded files in DENSDIR to compare with
!>     (lambda > 0: evolved, lambda = 0: transformed back).
!> Store: $DENS_SAVED (default ~/.dens-saved), files
!>   rho/Rho_n=1_Z=2_N=2_energy=<E>MeV_Theta=<angle>deg_wf=<WFTAG>_gen=<srg<lambda>-evolved|srg<lambda>-back3N>_<time>.bin
!>   (srg<lambda>-back3N-noSO if he4_back ran without the spin-orbit multipoles: S of the evolved state)
!>   int32: 1, Z, N, 32;  real64: energy (MeV), angle (deg), omega (fm^-1), theta (rad), q (fm^-1), F, S (fm^-1);
!>   int32: index(8, 32);  real64: rho(32).
!> Deviations are quoted as max |ours - file| / max(|file|, |ours|) with the maxima over all 32 entries; "n": the file
!> divided by the norm of its set (ratio file/ours of F at the smallest q of the set).  The entries with S are at most
!> 4 % of the largest entry, so S is also compared directly: S of the file = projection of its K = 1 entries, after
!> subtraction of the term with F, on the entries of S = 1.
program he4_rho1
  use kinds
  implicit none
  integer, parameter :: ne = 32, mrow = 2000
  character(len=600) :: fback, wftag, arg, flist, ddir, line, name, hash, store, fn, stem
  character(len=24) :: se, sa, sl
  character(len=15) :: st
  logical :: dosave, cmp
  integer :: u, ios, idx(8, ne), i, nrow, ir, ig, lso, stat, nf, is, ifl, v8(8)
  real(dp) :: q(mrow), fl(mrow), fb3(mrow), fb2(mrow), en(mrow), an(mrow), sl0(mrow), sb3(mrow), sb2(mrow)
  integer :: nlist
  real(dp) :: pat(ne), cnv(ne), sfile, sours, sworst(2)
  real(dp) :: rl(ne), rb(ne), rf(ne), lam, lamf, om, th, d(4), dn(4), nrm(2), qmin(2), gmax, omf, thf, qqf, thq, worst(2, 2)
  integer :: maxrho1bindex, rho1bindx(8 * 4 * ne)
  namelist /book1ndim/ maxrho1bindex
  namelist /book1ndata/ rho1bindx

  call get_command_argument(1, fback); call get_command_argument(2, wftag)
  dosave = .false.; cmp = .false.
  if (command_argument_count() >= 3) then; call get_command_argument(3, arg); dosave = (trim(arg) == 'save'); end if
  if (command_argument_count() >= 5) then; call get_command_argument(4, flist); call get_command_argument(5, ddir); cmp = .true.; end if
  call get_environment_variable('HOME', arg, status=stat)
  store = '.dens-saved'; if (stat == 0 .and. len_trim(arg) > 0) store = trim(arg)//'/.dens-saved'
  call get_environment_variable('DENS_SAVED', arg, status=stat)
  if (stat == 0 .and. len_trim(arg) > 0) store = arg

  ! ---- functions F and S
  open (newunit=u, file=trim(fback), status='old', action='read')
  read (u, '(a)') line
  i = index(line, 'lambda ='); read (line(i + 8:), *) lam
  i = index(line, 'LSO ='); read (line(i + 5:), *) lso
  nrow = 0
  do
    read (u, '(a)', iostat=ios) line
    if (ios /= 0) exit
    if (line(1:1) == '#' .or. len_trim(line) == 0) cycle
    nrow = nrow + 1
    if (nrow > mrow) stop 'he4_rho1: too many rows in BACKFILE'
    read (line, *) q(nrow), fl(nrow), fb3(nrow), fb2(nrow), en(nrow), an(nrow), sl0(nrow), sb3(nrow), sb2(nrow)
    if (en(nrow) < 0.0_dp) nrow = nrow - 1          ! rows without photon energy and angle
  end do
  close (u)
  write (*, '(a,i4,a,f6.3,a,i2)') ' he4_rho1:', nrow, ' kinematic points, lambda =', lam, ' fm^-1, LSO =', lso
  if (lso < 1) write (*, '(a)') ' S was not transformed back: the spin-flip entries of the back-transformed density are those of the evolved state'

  ! ---- comparison with downloaded files
  if (cmp) then
    ! norms of the two sets: file/ours of F at the smallest q
    nrm = 1.0_dp; qmin = huge(1.0_dp)
    do ir = 1, nrow
      open (newunit=u, file=trim(flist), status='old', action='read')
      do
        read (u, '(a)', iostat=ios) line
        if (ios /= 0) exit
        read (line, *, iostat=ios) lamf, om, th, hash, name
        if (ios /= 0) cycle
        if (abs(om - en(ir)) > 2.0e-3_dp .or. abs(th - an(ir)) > 2.0e-3_dp) cycle
        is = merge(1, 2, lamf > 0.0_dp)
        if (is == 1 .and. abs(lamf - lam) > 1.0e-3_dp) cycle
        if (q(ir) >= qmin(is)) cycle
        call readfile(trim(ddir)//'/'//trim(name), rf, omf, thf, qqf, thq, ifl)
        if (ifl /= 0) cycle
        qmin(is) = q(ir); nrm(is) = 4.0_dp * rf(1) / merge(fl(ir), fb3(ir), is == 1)
      end do
      close (u)
    end do
    write (*, '(a,f12.9,a,f9.6,a,f12.9,a,f9.6,a)') ' norm of the downloaded sets (F file / F ours at the smallest q): evolved', nrm(1), ' (q =', qmin(1), &
      ' fm^-1), bare', nrm(2), ' (q =', qmin(2), ' fm^-1)'
    write (*, '(a)') ' max |ours - file| / max over all entries;  columns: all entries, K = 0, K = 1 without spin flip, K = 1 with spin flip;  n: file divided by its norm'
    write (*, '(a)') '   E(MeV)   theta  q(fm^-1)  set       largest entry   all      K=0      K=1 nf   K=1 flip | n: all   K=0      K=1 nf   K=1 flip |  S ours (fm^-1)  S file      ours/file - 1'
    worst = 0.0_dp; nf = 0; sworst = 0.0_dp
    nlist = 0
    open (newunit=u, file=trim(flist), status='old', action='read')
    do
      read (u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      read (line, *, iostat=ios) lamf, om, th, hash, name
      if (ios == 0) nlist = nlist + 1
    end do
    close (u)
    do ir = 1, nrow
      open (newunit=u, file=trim(flist), status='old', action='read')
      hash = ''
      do
        read (u, '(a)', iostat=ios) line
        if (ios /= 0) exit
        read (line, *, iostat=ios) lamf, om, th, arg, name
        if (ios /= 0) cycle
        if (abs(om - en(ir)) > 2.0e-3_dp .or. abs(th - an(ir)) > 2.0e-3_dp) cycle
        is = merge(1, 2, lamf > 0.0_dp)
        if (is == 1 .and. abs(lamf - lam) > 1.0e-3_dp) cycle
        if (trim(arg) == trim(hash)) cycle           ! the same file listed twice
        hash = arg
        call readfile(trim(ddir)//'/'//trim(name), rf, omf, thf, qqf, thq, ifl)
        if (ifl /= 0) then
          write (*, '(a,a)') '   cannot read ', trim(name); cycle
        end if
        ! the photon energy and angle of the file (the list has them rounded); F and S at the q of the list
        if (abs(omf - en(ir) / hbarc) > 1.0e-4_dp .or. abs(thf - an(ir) * pi / 180.0_dp) > 1.0e-4_dp) write (*, '(a,a)') '   kinematics of the file differ: ', trim(name)
        call entries(omf, thf, fl(ir), sl0(ir), idx, rl)
        call entries(omf, thf, fb3(ir), sb3(ir), idx, rb)
        if (is == 1) then
          call devs(rl, rf, 1.0_dp, d, gmax); call devs(rl, rf, nrm(1), dn, gmax)
        else
          call devs(rb, rf, 1.0_dp, d, gmax); call devs(rb, rf, nrm(2), dn, gmax)
        end if
        nf = nf + 1; worst(1, is) = max(worst(1, is), d(1)); worst(2, is) = max(worst(2, is), dn(1))
        ! S of the file
        call entries(omf, thf, 0.0_dp, 1.0_dp, idx, pat)
        call entries(omf, thf, 4.0_dp * rf(1), 0.0_dp, idx, cnv)
        sours = merge(sl0(ir), sb3(ir), is == 1); sfile = 0.0_dp
        if (sum(pat**2) > 0.0_dp) sfile = sum(pat * (rf - cnv)) / sum(pat**2)
        if (abs(sfile) > 0.0_dp) then
          sworst(is) = max(sworst(is), abs(sours / sfile - 1.0_dp))
          write (*, '(f9.3,f8.2,f10.6,2x,a,es12.4,4es9.1,a,4es9.1,a,2es14.5,es10.1)') en(ir), an(ir), q(ir), merge('evolved     ', 'back vs bare', is == 1), gmax, d, ' |', dn, &
            ' |', sours, sfile, sours / sfile - 1.0_dp
        else
          write (*, '(f9.3,f8.2,f10.6,2x,a,es12.4,4es9.1,a,4es9.1,a)') en(ir), an(ir), q(ir), merge('evolved     ', 'back vs bare', is == 1), gmax, d, ' |', dn, ' |'
        end if
      end do
      close (u)
    end do
    write (*, '(a,i4,a,i4,a,2es9.1,a,2es9.1)') ' files compared:', nf, ' of', nlist, ' in the list (the others have no kinematic point in BACKFILE or are listed twice);  largest deviation: evolved', &
      worst(:, 1), ' (as is, n), transformed back vs bare', worst(:, 2)
    write (*, '(a,es9.1,a,es9.1)') ' largest |S ours / S file - 1|: evolved', sworst(1), ', transformed back vs bare', sworst(2)
  end if

  ! ---- store
  if (dosave) then
    call execute_command_line('mkdir -p "'//trim(store)//'/rho"')
    call date_and_time(values=v8)
    write (st, '(i4.4,2i2.2,a,3i2.2)') v8(1), v8(2), v8(3), 'T', v8(5), v8(6), v8(7)
    write (sl, '(f16.2)') lam
    do ir = 1, nrow
      write (se, '(f16.3)') en(ir); write (sa, '(f16.3)') an(ir)
      stem = trim(store)//'/rho/Rho_n=1_Z=2_N=2_energy='//trim(adjustl(se))//'MeV_Theta='//trim(adjustl(sa))//'deg_wf='//trim(wftag)//'_gen=srg'//trim(adjustl(sl))
      do ig = 1, 2
        if (ig == 1) then
          call entries(en(ir) / hbarc, an(ir) * pi / 180.0_dp, fl(ir), sl0(ir), idx, rl)
          fn = trim(stem)//'-evolved_'//st//'.bin'
        else
          call entries(en(ir) / hbarc, an(ir) * pi / 180.0_dp, fb3(ir), sb3(ir), idx, rl)
          fn = trim(stem)//merge('-back3N     ', '-back3N-noSO', lso >= 1)
          fn = trim(fn)//'_'//st//'.bin'
        end if
        open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='replace', iostat=ios)
        if (ios /= 0) then
          write (*, '(a,a)') ' cannot write ', trim(fn); stop 1
        end if
        write (u) 1_4, 2_4, 2_4, int(ne, 4)
        write (u) en(ir), an(ir), en(ir) / hbarc, an(ir) * pi / 180.0_dp, q(ir), merge(fl(ir), fb3(ir), ig == 1), merge(sl0(ir), sb3(ir), ig == 1)
        write (u) int(idx, 4)
        write (u) rl
        close (u)
      end do
    end do
    write (*, '(a,i4,a,a,a,a)') ' saved', 2 * nrow, ' files in ', trim(store), '/rho, time stamp ', st
  else
    write (*, '(a)') ' not saved (third argument "save" writes the densities to the store)'
  end if
contains

  !> The 32 entries for photon energy omega (fm^-1), scattering angle theta (rad), and the functions F, S
  subroutine entries(omega, theta, f, s, idx, rho)
    real(dp), intent(in) :: omega, theta, f, s
    integer, intent(out) :: idx(8, ne)
    real(dp), intent(out) :: rho(ne)
    complex(dp) :: sig(3, 2, 2), ek(3, -1:1), c(3), z
    real(dp) :: kv(3), qv(3), qh(3), v(3), qn
    integer :: ib, kap, bk, mt, msp, ms, n, mu
    sig = (0.0_dp, 0.0_dp)
    sig(1, 1, 2) = 1.0_dp; sig(1, 2, 1) = 1.0_dp
    sig(2, 1, 2) = (0.0_dp, -1.0_dp); sig(2, 2, 1) = (0.0_dp, 1.0_dp)
    sig(3, 1, 1) = 1.0_dp; sig(3, 2, 2) = -1.0_dp                      ! index 1: spin up
    ek(:, 0) = [(0.0_dp, 0.0_dp), (0.0_dp, 0.0_dp), (1.0_dp, 0.0_dp)]
    ek(:, 1) = -[(1.0_dp, 0.0_dp), (0.0_dp, 1.0_dp), (0.0_dp, 0.0_dp)] / sqrt(2.0_dp)
    ek(:, -1) = [(1.0_dp, 0.0_dp), (0.0_dp, -1.0_dp), (0.0_dp, 0.0_dp)] / sqrt(2.0_dp)
    kv = omega * [0.0_dp, 0.0_dp, 1.0_dp]
    qv = kv - omega * [sin(theta), 0.0_dp, cos(theta)]
    qn = sqrt(sum(qv**2)); qh = 0.0_dp
    if (qn > 0.0_dp) qh = qv / qn
    v = -0.25_dp * kv - 0.375_dp * qv
    n = 0
    do ib = 0, 3
      bk = min(ib, 1); kap = merge(0, ib - 2, ib == 0)
      do mt = -1, 1, 2; do msp = -1, 1, 2; do ms = -1, 1, 2
        n = n + 1
        idx(:, n) = [ms, mt, 0, msp, mt, 0, kap, bk]
        if (bk == 0) then
          rho(n) = merge(0.25_dp * f, 0.0_dp, ms == msp)
        else
          c = [ek(2, kap) * qh(3) - ek(3, kap) * qh(2), ek(3, kap) * qh(1) - ek(1, kap) * qh(3), ek(1, kap) * qh(2) - ek(2, kap) * qh(1)]
          z = (0.0_dp, 0.0_dp)
          do mu = 1, 3
            z = z + sig(mu, (3 - ms) / 2, (3 - msp) / 2) * c(mu)
          end do
          rho(n) = real((0.0_dp, -0.125_dp) * s * z, dp)
          if (ms == msp) rho(n) = rho(n) + 0.25_dp * f * real(sum(ek(:, kap) * v), dp)
        end if
      end do; end do; end do
    end do
  end subroutine entries

  !> Downloaded one-nucleon density file (two namelists, then omega, theta, q, theta_q and the entries); the order of
  !> the entries must be the one of this program.
  subroutine readfile(fname, rho, omega, theta, qq, thq, ifl)
    character(len=*), intent(in) :: fname
    real(dp), intent(out) :: rho(ne), omega, theta, qq, thq
    integer, intent(out) :: ifl
    integer :: uf, jx(8, ne), ii(8, ne)
    real(dp) :: dum(ne)
    ifl = 1; rho = 0.0_dp; omega = 0.0_dp; theta = 0.0_dp; qq = 0.0_dp; thq = 0.0_dp
    open (newunit=uf, file=fname, status='old', action='read', iostat=ios)
    if (ios /= 0) return
    maxrho1bindex = 0; rho1bindx = 0
    read (uf, nml=book1ndim, iostat=ios)
    if (ios /= 0 .or. maxrho1bindex /= ne) then
      close (uf); return
    end if
    read (uf, nml=book1ndata, iostat=ios)
    if (ios == 0) read (uf, *, iostat=ios) omega, theta, qq, thq, rho
    close (uf)
    if (ios /= 0) return
    ii = reshape(rho1bindx(1:8 * ne), [8, ne])
    call entries(1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, jx, dum)
    if (any(ii /= jx)) return
    ifl = 0
  end subroutine readfile

  !> d(1): all entries, d(2): K = 0, d(3): K = 1 without spin flip, d(4): K = 1 with spin flip; file divided by fnorm
  subroutine devs(ours, file, fnorm, d, gmax)
    real(dp), intent(in) :: ours(ne), file(ne), fnorm
    real(dp), intent(out) :: d(4), gmax
    integer :: n, g
    gmax = max(maxval(abs(file)) / fnorm, maxval(abs(ours)))
    d = 0.0_dp
    do n = 1, ne
      g = 2
      if (idx(8, n) == 1) g = merge(3, 4, idx(1, n) == idx(4, n))
      d(g) = max(d(g), abs(ours(n) - file(n) / fnorm) / gmax)
    end do
    d(1) = maxval(d(2:4))
  end subroutine devs
end program he4_rho1
