!> Three nucleons in the antisymmetric Jacobi oscillator basis: energies of the channel J = 1/2+, T = 1/2 with an NN
!> force (and the Coulomb force), for the model spaces N <= 0, 2, ..., NMAX.
!>
!>   a3_energy OMEGA NMAX POTFILE WNN WNP WPP [WCOUL [NP1 NP2 PA PB PC]]    weights of the nn, np, pp blocks in t = 1
!>   a3_energy OMEGA NMAX test C        oscillator force C hbar omega (r/b12)^2 per pair: E = 3 hbar omega sqrt(3 C)
program a3_energy
  use kinds
  use fastla
  use ho_lib
  use pairme
  use a3basis
  implicit none
  character(400) :: arg, fn
  real(dp) :: omega, wt(-1:1), wc, mesh(5), c, t0
  integer :: nmax, i, n, d, k
  type(a3set) :: set
  type(chan) :: ch
  type(pairop) :: opt, opv, opc
  real(dp), allocatable :: tm(:, :), vm(:, :), h(:, :), w(:)
  integer(8) :: c0, c1, rate
  call get_command_argument(1, arg); read (arg, *) omega
  call get_command_argument(2, arg); read (arg, *) nmax
  call get_command_argument(3, fn)
  call system_clock(c0, rate)
  call ho_init()
  call pair_kinetic(omega, nmax, opt)
  if (trim(fn) == 'test') then
    call get_command_argument(4, arg); read (arg, *) c
    call pair_r2(nmax, opv); opv%v = c * omega * opv%v
    write (*, '(a,f8.3,a,f10.6,a,f14.8,a)') ' oscillator force, omega =', omega, ' MeV, C =', c, ': exact E =', 3.0_dp * omega * sqrt(3.0_dp * c), ' MeV'
  else
    do i = -1, 1
      call get_command_argument(5 + i, arg); read (arg, *) wt(i)
    end do
    wc = 0.0_dp; mesh = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
    if (command_argument_count() >= 7) then
      call get_command_argument(7, arg); read (arg, *) wc
    end if
    if (command_argument_count() >= 12) then
      do i = 1, 5
        call get_command_argument(7 + i, arg); read (arg, *) mesh(i)
      end do
    end if
    call pair_from_file(trim(fn), mesh, omega, nmax, wt, opv)
    if (wc /= 0.0_dp) then
      call pair_coulomb(omega, nmax, wc, opc); call pair_add(opv, 1.0_dp, opc)
    end if
    write (*, '(a,a)') ' potential ', trim(fn)
    write (*, '(a,f8.3,a,3f8.4,a,f8.4,a,i2)') ' omega =', omega, ' MeV, weights nn np pp', wt, ', Coulomb', wc, ', j <=', opv%jmax
    write (*, '(a,3f14.8)') ' <0s|V|0s> 1S0, 3S1, <0s|V|0d> 3S1-3D1 (MeV):', pair_get(opv, 0, 0, 0, 0, 0, 0), pair_get(opv, 1, 1, 0, 0, 0, 0), pair_get(opv, 1, 1, 0, 0, 2, 0)
  end if
  call a3_build(set, nmax, 2, 1, .false.)
  call a3_chan(set, 1, 0, nmax, ch)
  call system_clock(c1); t0 = real(c1 - c0, dp) / rate
  write (*, '(a,i6,a,i6,a,es9.2,a,f7.1,a)') ' J = 1/2+, T = 1/2: ', ch%d, ' antisymmetric states of', ch%dj, &
    ' pair-antisymmetric ones; antisymmetriser eigenvalues: max |e(e-1)| =', a3_maxdev, ' (', t0, ' s)'
  allocate (tm(ch%d, ch%d), vm(ch%d, ch%d))
  call a3_pair_matrix(ch, opt, tm); call a3_pair_matrix(ch, opv, vm)
  write (*, '(a,es9.2)') ' asymmetry of T and V:', max(maxval(abs(tm - transpose(tm))), maxval(abs(vm - transpose(vm))))
  write (*, '(a)') '   N    states        E (MeV)          <T>          <V>'
  do n = merge(0, max(0, nmax - 16), trim(fn) == 'test' .and. nmax <= 16), nmax, 2
    d = count(ch%aN <= n)
    allocate (h(d, d), w(d))
    h = tm(1:d, 1:d) + 3.0_dp * vm(1:d, 1:d)
    call symeig(h, w)
    write (*, '(i4,i10,3f17.8)') n, d, w(1), dot_product(h(:, 1), matmul(tm(1:d, 1:d), h(:, 1))), 3.0_dp * dot_product(h(:, 1), matmul(vm(1:d, 1:d), h(:, 1)))
    deallocate (h, w)
  end do
  k = 0
  call system_clock(c1); write (*, '(a,f8.1,a)') ' time', real(c1 - c0, dp) / rate, ' s'
end program a3_energy
