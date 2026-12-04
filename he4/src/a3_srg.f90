!> SRG evolution of the three-nucleon Hamiltonian of one channel (J, parity, T = 1/2) in the antisymmetric Jacobi
!> oscillator basis with N <= NMAX:   dH/ds = [[T, H], H],  dU/ds = [T, H] U,  s = lambda^-4  (units hbar^2/m = 1),
!> H(0) = T + V_NN (+ V_3N).  T is diagonalised first; the flow is integrated by ../srg/src/srg_flow.f90.
!>
!>   a3_srg OMEGA NMAX TWOJ PAR LAMBDA POTBARE NLOW OUT [TNFFILE|none [TOL]]
!>
!> POTBARE: charge-averaged bare potential (vnn_avg) on radial_mesh(200, 48, 5, 10, 36).  TNFFILE: matrix of the bare
!> three-nucleon force in the same basis (a3_tnf).  OUT: H(lambda) and T for N <= NLOW, and the rows N <= NLOW of U
!> (H(lambda) = U H(0) U^T), stream file:
!>   int32 twoJ, par, nmax, nlow, d, dlow;  float64 omega, lambda, E0(bare), E0(lambda);
!>   int32 aN(d), aL(d), aS(d), ai(d);  float64 hlam(dlow, dlow), t(dlow, dlow), u(dlow, d)
program a3_srg
  use kinds
  use fastla
  use ho_lib
  use pairme
  use a3basis
  use srg_flow
  implicit none
  character(400) :: arg, fpot, fout, ftnf
  real(dp) :: omega, lambda, tol, sfin, e0, e0l, err1, err2
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
  integer :: nmax, twoJ, par, nlow, d, dl, i, n, nstep, nrej, u
  integer(4) :: dchk
  type(a3set) :: set
  type(chan) :: ch
  type(pairop) :: opt, opv
  real(dp), allocatable :: tm(:, :), vm(:, :), h(:, :), w(:), q(:, :), te(:), x(:, :), uu(:, :), hl(:, :), y(:, :)
  integer(8) :: c0, c1, rate
  call get_command_argument(1, arg); read (arg, *) omega
  call get_command_argument(2, arg); read (arg, *) nmax
  call get_command_argument(3, arg); read (arg, *) twoJ
  call get_command_argument(4, arg); read (arg, *) par
  call get_command_argument(5, arg); read (arg, *) lambda
  call get_command_argument(6, fpot)
  call get_command_argument(7, arg); read (arg, *) nlow
  call get_command_argument(8, fout)
  ftnf = 'none'; tol = 1.0e-9_dp
  if (command_argument_count() >= 9) call get_command_argument(9, ftnf)
  if (command_argument_count() >= 10) then
    call get_command_argument(10, arg); read (arg, *) tol
  end if
  call system_clock(c0, rate)
  call ho_init()
  call pair_kinetic(omega, nmax, opt)
  call pair_from_file(trim(fpot), mesh, omega, nmax, [0.0_dp, 1.0_dp, 0.0_dp], opv)
  call a3_build(set, nmax, min(nmax, (twoJ + 3) / 2), 1, .false.)
  call a3_chan(set, twoJ, par, nmax, ch)
  d = ch%d; dl = count(ch%aN <= nlow)
  write (*, '(a,f7.2,a,i3,a,i2,a,a,a,f6.3,a)') ' omega =', omega, ' MeV, N <=', nmax, ', J = ', twoJ, '/2', '+-'(par + 1:par + 1), &
    ', lambda =', lambda, ' fm^-1'
  write (*, '(a,a,a,a)') ' NN potential ', trim(fpot), ', 3N force ', trim(ftnf)
  write (*, '(a,i6,a,i6,a,i3,a,es9.2)') ' dimension', d, ' (', dl, ' with N <=', nlow, '), antisymmetriser max |e(e-1)| =', a3_maxdev
  allocate (tm(d, d), vm(d, d), h(d, d), w(d))
  call a3_pair_matrix(ch, opt, tm); call a3_pair_matrix(ch, opv, vm)
  vm = 3.0_dp * vm
  call a3_free_chan(ch)
  if (trim(ftnf) /= 'none') then
    open (newunit=u, file=trim(ftnf), access='stream', form='unformatted', status='old', action='read')
    read (u) dchk
    if (dchk /= d) stop 'a3_srg: dimension of the 3N force file differs'
    read (u) h
    close (u)
    write (*, '(a,es10.3,a,es9.2)') ' 3N force: largest element', maxval(abs(h)), ' MeV, asymmetry', maxval(abs(h - transpose(h)))
    vm = vm + 0.5_dp * (h + transpose(h))
  end if
  tm = 0.5_dp * (tm + transpose(tm)); vm = 0.5_dp * (vm + transpose(vm))
  h = tm + vm
  call symeig(h, w); e0 = w(1)
  write (*, '(a,f14.8,a,f12.6)') ' bare Hamiltonian: lowest eigenvalue', e0, ' MeV; <T> =', dot_product(h(:, 1), matmul(tm, h(:, 1)))
  do n = max(par, nlow - 8), nmax, 4
    i = count(ch%aN <= n)
    if (i == d .or. i == 0) cycle
    call low_e(tm(1:i, 1:i) + vm(1:i, 1:i), e0l); write (*, '(a,i3,a,f14.8)') '    bare, N <=', n, ':', e0l
  end do
  ! eigenbasis of T
  allocate (q(d, d), te(d), x(d, d), uu(d, d), hl(d, d), y(d, d))
  q = tm; call symeig(q, te)
  call mm(vm, q, y); call tmm(q, y, x)
  x = x / hb2m; te = te / hb2m
  sfin = lambda**(-4)
  call system_clock(c1); write (*, '(a,f8.1,a,f10.4,a)') ' set up in', real(c1 - c0, dp) / rate, ' s; largest T eigenvalue', te(d), ' fm^-2'
  call srg_evolve(d, te, x, uu, sfin, tol, nstep, nrej)
  call system_clock(c1); write (*, '(a,i6,a,i4,a,f9.1,a)') ' flow:', nstep, ' steps,', nrej, ' rejected,', real(c1 - c0, dp) / rate, ' s'
  ! back to the oscillator basis
  do i = 1, d
    x(i, i) = x(i, i) + te(i)
  end do
  x = hb2m * x
  call mm(q, x, y); call mmt(y, q, hl); hl = 0.5_dp * (hl + transpose(hl))
  call mm(q, uu, y); call mmt(y, q, uu)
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
  do n = max(par, nlow - 12), nmax, 4
    i = count(ch%aN <= n)
    if (i == d .or. i == 0) cycle
    call low_e(hl(1:i, 1:i), err1); write (*, '(a,i3,a,f14.8)') '    evolved, N <=', n, ':', err1
  end do
  open (newunit=u, file=trim(fout), access='stream', form='unformatted', status='replace', action='write')
  write (u) int([twoJ, par, nmax, nlow, d, dl], 4)
  write (u) omega, lambda, e0, e0l
  write (u) int(ch%aN, 4), int(ch%aL, 4), int(ch%aS, 4), int(ch%ai, 4)
  write (u) hl(1:dl, 1:dl), tm(1:dl, 1:dl), uu(1:dl, :)
  close (u)
  call system_clock(c1); write (*, '(a,a,a,f9.1,a)') ' wrote ', trim(fout), ', total time', real(c1 - c0, dp) / rate, ' s'
contains
  subroutine low_e(a, e)
    real(dp), intent(in) :: a(:, :)
    real(dp), intent(out) :: e
    real(dp), allocatable :: b(:, :), ev(:)
    allocate (b(size(a, 1), size(a, 1)), ev(size(a, 1)))
    b = a; call symeig(b, ev); e = ev(1)
  end subroutine low_e
end program a3_srg
