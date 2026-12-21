!> SRG evolution of the three-nucleon Hamiltonian of one channel (J, parity, T) in the antisymmetric Jacobi
!> oscillator basis with N <= NMAX, for either isospin of the three nucleons (T = 3/2 is needed for A > 4), with a
!> choice of the integrator:
!>   dH/ds = [[T, H], H],  dU/ds = [T, H] U,  s = lambda^-4,  H(0) = T + V_NN (+ V_3N from TNFFILE, a3_tnf, T = 1/2).
!>
!>   a3_srg_t OMEGA NMAX TWOJ PAR TWOT LAMBDA POTBARE NLOW OUT [TNFFILE|none [TOL [dp5|rk4d [CFPDIR]]]]
!>
!>   a3_srg_t check FILE TWOT POTBARE [TNFFILE|none [CFPDIR]]
!>
!> The second form tests whether the file FILE of a set (also a converted one) was made with POTBARE: the lowest
!> eigenvalue of the bare Hamiltonian of its channel is calculated and compared with the one in its header; exit status 0
!> if they agree to 1e-7 MeV.  For T = 1/2 it needs the TNFFILE of the set at the omega of the bare states.
!>
!> OMEGA in MeV; PAR 0 (+) or 1 (-); LAMBDA in fm^-1; POTBARE: bare charge-averaged NN potential on the momentum mesh;
!> NLOW: largest N of the evolved states written (NMAX: all, as a3_freqconv needs them for the transformation);
!> TNFFILE: matrix of the three-nucleon force in the same states; TOL: error per step (default 1e-9).
!> dp5 (default): srg_dp (Dormand-Prince 5(4), integrating factor, symmetric products); rk4d: srg_flow of ../srg.
!> CFPDIR: folder of the three-nucleon states (a3_cache; default output/cfp of this folder), that of TNFFILE.
!> The trailer of TNFFILE (header of ../../hobasis/src/a3_tnf.f90) must have the same OMEGA, NMAX, TWOJ and PAR.  Of a
!> file without trailer, made before 21 Dec 2026, only the dimension is tested, and a line says so.
!>
!> Layout of OUT:
!>   int32 twoJ, par, nmax, nlow, d, dlow;  float64 omega, lambda, E0(bare), E0(lambda);
!>   int32 aN(d), aL(d), aS(d), ai(d);  float64 hlam(dlow, dlow), t(dlow, dlow), u(dlow, d);
!>   trailer with the checksum of POTBARE and 2T (srg3_write_source of srg3file)
!> The states are those of a3basis.  OUT is written under the name of part_name (module sysutil) and gets its name when
!> it is complete.
program a3_srg_t
  use kinds, only: int32, int64, dp
  use sysutil, only: part_name, rename_file, file_crc32
  use srg3file, only: srg3hd, srg3_open, srg3_source, srg3_write_source
  use fastla, only: mm, mmt, tmm, symeig
  use ho_lib, only: ho_init
  use pairme, only: pairop, pair_kinetic, pair_from_file, hb2m
  use a3basis, only: a3set, a3_build, chan, a3_chan, a3_pair_matrix, a3_maxdev, a3_free_chan, a3_set_cache
  use srg_flow, only: srg_evolve
  use srg_dp, only: srg_evolve_dp
  implicit none
  character(400) :: arg, fpot, fout, ftnf, meth, cfpdir
  real(dp) :: omega, lambda, tol, sfin, e0, e0l, err1, err2
  ! Momentum mesh of the NN potential files (arguments of radial_mesh, fm^-1): 200 points on (0, 10), half of them
  ! below 5, and 48 points on (10, 36)
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
  integer :: nmax, twoJ, par, twoT, nlow, d, dl, i, nstep, nrej, u
  type(a3set) :: set
  type(chan) :: ch
  type(pairop) :: opt, opv
  real(dp), allocatable :: tm(:, :), vm(:, :), h(:, :), w(:), q(:, :), te(:), x(:, :), uu(:, :), hl(:, :), y(:, :)
  integer(int64) :: c0, c1, rate, crc
  type(srg3hd) :: hd             !< header of FILE (second form)
  logical :: test                !< second form
  tol = 1.0e-9_dp; ftnf = 'none'; meth = 'dp5'
  cfpdir = GENDENS_ROOT//'/directphi/output/cfp'
  call get_command_argument(1, arg)
  test = trim(arg) == 'check'
  if (test) then
    call check_arguments()
  else
    call arguments()
  end if
  call a3_set_cache(trim(cfpdir))
  call system_clock(c0, rate)
  call ho_init()
  ! operators of one pair in the oscillator basis; the charge average is the state mt = 0 of the isospin-1 pairs
  call pair_kinetic(omega, nmax, opt)
  call pair_from_file(trim(fpot), mesh, omega, nmax, [0.0_dp, 1.0_dp, 0.0_dp], opv)
  call a3_build(set, nmax, min(nmax, (twoJ + 3) / 2), twoT, .false.)
  call a3_chan(set, twoJ, par, nmax, ch)
  ! d: all states; dl: those with N <= NLOW, which come first (the states are ordered in N)
  d = ch%d; dl = count(ch%aN <= nlow)
  write (*, '(a,f7.2,a,i3,a,i2,a,a,a,i1,a,f6.3,a)') ' omega =', omega, ' MeV, N <=', nmax, ', J = ', twoJ, '/2', &
    '+-'(par + 1:par + 1), ', T = ', twoT, '/2, lambda =', lambda, ' fm^-1'
  write (*, '(a,a)') ' NN potential ', trim(fpot)
  write (*, '(a,i6,a,i6,a,i3,a,es9.2)') ' dimension', d, ' (', dl, ' with N <=', nlow, &
    '), antisymmetriser max |e(e-1)| =', a3_maxdev
  allocate (tm(d, d), vm(d, d), h(d, d), w(d))
  ! between antisymmetric states the pair 1 2 gives T3 = hbar omega x_12^2 (x = p b sqrt(2)) and V_NN = 3 V_12
  call a3_pair_matrix(ch, opt, tm); call a3_pair_matrix(ch, opv, vm)
  vm = 3.0_dp * vm
  call a3_free_chan(ch)
  if (trim(ftnf) /= 'none') then
    if (twoT /= 1) error stop 'a3_srg_t: the three-nucleon force file is for T = 1/2'
    call read_tnf(h)
    vm = vm + 0.5_dp * (h + transpose(h))
  end if
  tm = 0.5_dp * (tm + transpose(tm)); vm = 0.5_dp * (vm + transpose(vm))
  h = tm + vm
  call symeig(h, w); e0 = w(1)
  write (*, '(a,f14.8,a)') ' bare Hamiltonian: lowest eigenvalue', e0, ' MeV'
  if (test) then
    write (*, '(a,f14.8,a,es9.2)') ' in the file', hd%e0, ' MeV, difference', e0 - hd%e0
    if (d /= hd%d .or. abs(e0 - hd%e0) > 1.0e-7_dp) error stop 'a3_srg_t: the file was made with another NN potential'
    stop
  end if
  allocate (q(d, d), te(d), x(d, d), uu(d, d), hl(d, d), y(d, d))
  ! the flow runs in the eigenbasis q of T, where T is diagonal (te), for x = q^T V q in units hbar^2/m = 1: te in
  ! fm^-2, s = lambda^-4 in fm^4
  q = tm; call symeig(q, te)
  call mm(vm, q, y); call tmm(q, y, x)
  x = x / hb2m; te = te / hb2m
  sfin = lambda**(-4)
  if (trim(meth) == 'rk4d') then
    call srg_evolve(d, te, x, uu, sfin, tol, nstep, nrej)
  else
    call srg_evolve_dp(d, te, x, uu, sfin, tol, nstep, nrej)
  end if
  call system_clock(c1)
  write (*, '(a,i6,a,i4,a,f9.1,a)') ' flow (' // trim(meth) // '):', nstep, ' steps,', nrej, ' rejected,', &
    real(c1 - c0, dp) / rate, ' s'
  ! back to the oscillator states and MeV: H(lambda) = q (T + V_s) q^T, U = q U_s q^T
  do i = 1, d
    x(i, i) = x(i, i) + te(i)
  end do
  x = hb2m * x
  call mm(q, x, y); call mmt(y, q, hl); hl = 0.5_dp * (hl + transpose(hl))
  call mm(q, uu, y); call mmt(y, q, uu)
  ! tests: U U^T = 1 and U H(0) U^T = H(lambda)
  call mmt(uu, uu, y)
  do i = 1, d
    y(i, i) = y(i, i) - 1.0_dp
  end do
  err1 = maxval(abs(y))
  h = tm + vm
  call mm(uu, h, y); call mmt(y, uu, x); err2 = maxval(abs(x - hl))
  write (*, '(a,es9.2,a,es9.2,a)') ' |U U^T - 1| =', err1, ',  |U H(0) U^T - H(lambda)| =', err2, ' MeV'
  h = hl; call symeig(h, w); e0l = w(1)
  write (*, '(a,f14.8,a,es9.2,a)') ' evolved Hamiltonian: lowest eigenvalue', e0l, ' MeV (difference', e0l - e0, ')'
  ! hlam, t and the rows of U between the first dl states; the columns of U are all d bare states
  open (newunit=u, file=part_name(fout), access='stream', form='unformatted', status='replace', action='write')
  write (u) int([twoJ, par, nmax, nlow, d, dl], int32)
  write (u) omega, lambda, e0, e0l
  write (u) int(ch%aN, int32), int(ch%aL, int32), int(ch%aS, int32), int(ch%ai, int32)
  write (u) hl(1:dl, 1:dl), tm(1:dl, 1:dl), uu(1:dl, :)
  crc = file_crc32(fpot)
  call srg3_write_source(u, crc, twoT)
  close (u)
  call rename_file(part_name(fout), fout)
  call system_clock(c1); write (*, '(a,a,a,f9.1,a)') ' wrote ', trim(fout), ', total time', real(c1 - c0, dp) / rate, ' s'
contains

  !> Arguments of the first form (header of the program).
  subroutine arguments()
    call get_command_argument(1, arg); read (arg, *) omega
    call get_command_argument(2, arg); read (arg, *) nmax
    call get_command_argument(3, arg); read (arg, *) twoJ
    call get_command_argument(4, arg); read (arg, *) par
    call get_command_argument(5, arg); read (arg, *) twoT
    call get_command_argument(6, arg); read (arg, *) lambda
    call get_command_argument(7, fpot)
    call get_command_argument(8, arg); read (arg, *) nlow
    call get_command_argument(9, fout)
    if (command_argument_count() >= 10) call get_command_argument(10, ftnf)
    if (command_argument_count() >= 11) then
      call get_command_argument(11, arg); read (arg, *) tol
    end if
    if (command_argument_count() >= 12) call get_command_argument(12, meth)
    if (command_argument_count() >= 13) call get_command_argument(13, cfpdir)
  end subroutine arguments

  !> Arguments of the second form; channel, N cut and omega of the bare states from the header of FILE.  A checksum in the
  !> file decides at once.
  subroutine check_arguments()
    integer :: uf, tfile
    call get_command_argument(2, fout)
    call get_command_argument(3, arg); read (arg, *) twoT
    call get_command_argument(4, fpot)
    if (command_argument_count() >= 5) call get_command_argument(5, ftnf)
    if (command_argument_count() >= 6) call get_command_argument(6, cfpdir)
    call srg3_open(fout, uf, hd)
    close (uf)
    omega = hd%omb; nmax = hd%nmax; twoJ = hd%twoJ; par = hd%par; lambda = hd%lambda; nlow = hd%nlow
    call srg3_source(fout, hd, crc, tfile)
    if (tfile /= 0 .and. tfile /= twoT) error stop 'a3_srg_t: the file has another isospin'
    if (crc >= 0 .and. crc /= file_crc32(fpot)) error stop 'a3_srg_t: the file was made with another NN potential'
  end subroutine check_arguments

  !> Reads the matrix w of the three-nucleon force from the file ftnf of a3_tnf and stops if it is not that of the channel
  !> (dimension d; omega, nmax, twoJ and par of the trailer).
  subroutine read_tnf(w3)
    real(dp), intent(out) :: w3(:, :)
    integer(int32) :: dfile, ih(4)
    character(8) :: tag
    real(dp) :: rh(4)
    integer :: ut, ios
    open (newunit=ut, file=trim(ftnf), access='stream', form='unformatted', status='old', action='read')
    read (ut) dfile
    if (dfile /= d) error stop 'a3_srg_t: dimension of the 3N force file differs'
    read (ut) w3
    write (*, '(a,a)') ' 3N force ', trim(ftnf)
    read (ut, iostat=ios) tag, ih, rh
    close (ut)
    if (ios /= 0) then
      write (*, '(a)') ' Note: the file has no trailer with its parameters; only its dimension was compared'
      return
    end if
    if (tag /= 'TNF-par1') error stop 'a3_srg_t: unknown trailer of the 3N force file'
    write (*, '(a,f7.2,a,i3,a,i2,a,a,a,f10.6,a,f9.5,a,f8.2,a)') '   made for omega =', rh(1), ' MeV, N <=', ih(1), ', J = ', &
      ih(2), '/2', merge('-', '+', ih(3) == 1), ': c_E =', rh(2), ', c_D =', rh(3), ', Lambda =', rh(4), ' MeV'
    if (any(ih(1:3) /= [nmax, twoJ, par]) .or. abs(rh(1) - omega) > 1.0e-9_dp) &
      error stop 'a3_srg_t: the 3N force file was made for another N, J, parity or omega'
  end subroutine read_tnf
end program a3_srg_t
