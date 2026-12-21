!> Command-line driver for constructPhi and constructRho (construct.f90).
!>
!>   construct --energy MeV --angle deg --Z z --N n [--n 1] [--n 2] [--save] [--save-phi] [--save-rho] [--fresh]
!>             [--wfset fit|pub] [--leb NLEB] [--mesh NTH NPH] [--store DIR] [--out FILE] [--quiet]
!>             [--inductive] [--omega NOMEGA] [--jdens J] [--allpairs]
!>
!>   --inductive  Phi from the successor step C(Phi_1, Phi_1) (active pair (2,3), spectator 1) instead of the wave function
!>                with the pair (1,2)
!>   --omega      inductive route: Lebedev-Laikov points for the direction of the relative momentum of the new pair (434)
!>   --jdens      pair partial waves of the densities: j12 <= J (5)
!>   --allpairs   also the pair states forbidden by the Pauli principle (for a state that is not antisymmetric, ../srg);
!>                the store is not read, and --save, --save-phi or --save-rho with it is an error
!>   --n          number of active nucleons of the density; may be given twice; default 1
!>   --save       write Phi and the densities to the store (--save-phi, --save-rho: only those); default: nothing is written
!>   --fresh      do not read results from the store.  The names of the stored files carry the arguments, a fingerprint
!>                of the wave-function file and --jdens, but not the version of this program
!>   --wfset      label of the wave-function file (fit);  --store: folder of the store ($DENS_SAVED, else ~/.dens-saved)
!>   --leb        number of points of the Lebedev-Laikov grid for the direction of p3 (default: chosen from |q|)
!>   --mesh       product grid NTH x NPH instead (Gauss-Legendre in cos(theta), equidistant in phi)
!>   --out FILE   write the densities for ../dens/compare.py and write_densfiles.py; implies --n 1.  Layout: int32 2 M_T,
!>                np, na2, nc2, largest j12, 1 if rho_2 follows (else 0); float64 omega (fm^-1), theta (rad), q(3), p12(np),
!>                w12(np); int32 l, s, j, t of the pair channels, channel, 2 m12, 2 mt12 of alpha_2; complex r1, r1k;
!>                float64 r2 (rho_t of construct_mod)
!>   --quiet      no messages from constructPhi and constructRho
program construct_main
  use kinds, only: dp
  use construct_mod, only: phi_t, rho_t, constructPhi, constructRho, construct_settings, construct_configure
  implicit none
  real(dp) :: energy = -1.0_dp, angle = -1.0_dp
  integer :: Z = -1, N = -1, nb, i, ia, ip, iM, ip3, u, ios, row
  logical :: want(2) = .false., save_phi = .false., save_rho = .false.
  character(len=600) :: arg, outfile = ''
  type(phi_t) :: Phi
  type(rho_t) :: rho1, rho2
  type(construct_settings) :: s          !< defaults of construct_mod, changed by the options
  real(dp) :: nrm(2), f2(-1:1), wsh

  ! ---- options; real_arg and int_arg move i on to the value they read
  i = 1
  do while (i <= command_argument_count())
    call get_command_argument(i, arg)
    select case (trim(arg))
    case ('--energy'); energy = real_arg(i)
    case ('--angle'); angle = real_arg(i)
    case ('--Z'); Z = int_arg(i)
    case ('--N'); N = int_arg(i)
    case ('--n')
      nb = int_arg(i)
      if (nb < 1 .or. nb > 2) call usage('--n: 1 or 2')
      want(nb) = .true.
    case ('--save'); save_phi = .true.; save_rho = .true.
    case ('--save-phi'); save_phi = .true.
    case ('--save-rho'); save_rho = .true.
    case ('--fresh'); s%lookup = .false.
    case ('--quiet'); s%verbose = .false.
    case ('--wfset'); i = i + 1; call get_command_argument(i, s%wfset)
    case ('--store'); i = i + 1; call get_command_argument(i, s%store)
    case ('--out'); i = i + 1; call get_command_argument(i, outfile)
    case ('--leb'); s%mesh_nleb = int_arg(i)
    case ('--inductive'); s%route = 'inductive'
    case ('--omega'); s%succ_nomega = int_arg(i)
    case ('--jdens'); s%jdens = int_arg(i)
    case ('--allpairs'); s%pauli_forbidden_pairs = .true.
    case ('--mesh'); s%mesh_nth = int_arg(i); s%mesh_nph = int_arg(i)
    case default; call usage('unknown argument '//trim(arg))
    end select
    i = i + 1
  end do
  if (energy < 0.0_dp .or. angle < 0.0_dp .or. Z < 0 .or. N < 0) call usage('--energy, --angle, --Z and --N are required')
  if (s%pauli_forbidden_pairs .and. (save_phi .or. save_rho)) &
    call usage('--allpairs cannot be combined with --save, --save-phi or --save-rho')
  if (len_trim(outfile) > 0) want(1) = .true.
  if (.not. any(want)) want(1) = .true.

  ! ---- amplitudes, and their norm: int d^3p3 int dp12 p12^2 |Phi|^2 at the shift 0, summed over alpha_2 and ms3
  call construct_configure(s)
  call constructPhi(energy, angle, Z, N, Phi, save=save_phi)
  write (*, '(a,a)') ' generation: ', trim(s%route)
  write (*, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)') ' Z = ', Z, ', N = ', N, ':  alpha_2 ', Phi%wf%na2, ', p12 ', &
    Phi%wf%np, ', p3 ', Phi%np3, &
    ', directions ', Phi%nang, merge(' (Lebedev-Laikov)', ' (product grid)  ', Phi%nleb > 0)
  write (*, '(a,f10.7,a,f8.3,a,3f11.7,a,f10.7,a)') ' omega = ', Phi%omega, ' fm^-1,  angle = ', Phi%angle, ' deg,  q = ', Phi%q, &
    ',  |q| = ', sqrt(sum(Phi%q**2)), ' fm^-1'
  nrm = 0.0_dp
  !$omp parallel do private(ip3, wsh, iM, ia, ip) reduction(+:nrm)
  do ip3 = 1, Phi%np3
    wsh = Phi%w3(ip3) * Phi%p3(ip3)**2
    do iM = 1, 2
      do ip = 1, Phi%wf%np
        do ia = 1, Phi%wf%na2
          nrm(iM) = nrm(iM) + wsh * Phi%wf%wpg(ip) * Phi%wf%pg(ip)**2 &
                    * sum(Phi%wang * (abs(Phi%phi(ia, ip, :, 1, iM, 1, ip3))**2 + abs(Phi%phi(ia, ip, :, 2, iM, 1, ip3))**2))
        end do
      end do
    end do
  end do
  !$omp end parallel do
  write (*, '(a,2f13.9)') ' norm of Phi on the mesh (M = +1/2, -1/2) :', nrm

  ! ---- rho_1; its diagonal sums for proton and neutron are averaged over M and at q = 0 add up to the norm
  if (want(1)) then
    call constructRho(energy, angle, Z, N, Phi, 1, rho1, save=save_rho)
    write (*, '(a,f12.8,a,f12.8)') ' rho_1: sum over ms3 of the diagonal / (2J+1):  proton f1bp =', &
      0.5_dp * real(rho1%r1(1, 1, 1, 1, 1) + rho1%r1(2, 2, 1, 1, 1) + rho1%r1(1, 1, 1, 2, 2) + rho1%r1(2, 2, 1, 2, 2), dp), &
      '   neutron f1bn =', 0.5_dp * real(rho1%r1(1, 1, 2, 1, 1) + rho1%r1(2, 2, 2, 1, 1) + rho1%r1(1, 1, 2, 2, 2) &
      + rho1%r1(2, 2, 2, 2, 2), dp)
  end if
  ! ---- rho_2; its diagonal sums for the charge states mt12 of the pair, averaged over M
  if (want(2)) then
    call constructRho(energy, angle, Z, N, Phi, 2, rho2, save=save_rho)
    f2 = 0.0_dp
    do iM = 1, 2
      do ia = 1, rho2%na2
        do ip = 1, rho2%np
          row = (ia - 1) * rho2%np + ip
          f2(rho2%twomt12(ia) / 2) = f2(rho2%twomt12(ia) / 2) + 0.5_dp * rho2%w12(ip) * rho2%p12(ip)**2 * rho2%r2(row, row, iM, iM)
        end do
      end do
    end do
    write (*, '(a,f12.8,a,f12.8,a,f12.8)') ' rho_2: diagonal sums / (2J+1):  np f2bnp =', f2(0), '   pp f2bpp =', &
      f2(1), '   nn f2bnn =', f2(-1)
  end if

  ! ---- output file, layout as above; mesh and labels are those of rho_1
  if (len_trim(outfile) > 0) then
    open (newunit=u, file=trim(outfile), access='stream', form='unformatted', status='replace', iostat=ios)
    if (ios /= 0) call usage('cannot write '//trim(outfile))
    write (u) rho1%twoMT, rho1%np, rho1%na2, rho1%nc2, maxval(rho1%j12), merge(1, 0, want(2))
    write (u) rho1%omega, rho1%theta_rad, rho1%q
    write (u) rho1%p12, rho1%w12
    write (u) rho1%l12, rho1%s12, rho1%j12, rho1%t12
    write (u) rho1%chan, rho1%twom12, rho1%twomt12
    write (u) rho1%r1
    write (u) rho1%r1k
    if (want(2)) write (u) rho2%r2
    close (u)
    write (*, '(a,a)') ' written: ', trim(outfile)
  end if

contains

  !> The command-line argument after number i as a real number; i is advanced.
  real(dp) function real_arg(i) result(x)
    integer, intent(inout) :: i
    character(len=100) :: a
    integer :: ios
    i = i + 1
    call get_command_argument(i, a)
    read (a, *, iostat=ios) x
    if (ios /= 0) call usage('number expected, found "'//trim(a)//'"')
  end function real_arg

  !> The command-line argument after number i as an integer; i is advanced.
  integer function int_arg(i) result(k)
    integer, intent(inout) :: i
    character(len=100) :: a
    integer :: ios
    i = i + 1
    call get_command_argument(i, a)
    read (a, *, iostat=ios) k
    if (ios /= 0) call usage('integer expected, found "'//trim(a)//'"')
  end function int_arg

  !> Prints msg and the command line of the program, and stops.
  subroutine usage(msg)
    character(len=*), intent(in) :: msg
    write (*, '(a,a)') ' construct: ', trim(msg)
    write (*, '(a)') ' usage: construct --energy MeV --angle deg --Z z --N n [--n 1] [--n 2] [--save] [--save-phi] [--save-rho]'
    write (*, '(a)') '                  [--fresh] [--wfset fit|pub] [--leb NLEB] [--mesh NTH NPH] [--store DIR] &
      &[--out FILE] [--quiet]'
    write (*, '(a)') '                  [--inductive] [--omega NOMEGA] [--jdens J] [--allpairs]'
    error stop 1
  end subroutine usage

end program construct_main
