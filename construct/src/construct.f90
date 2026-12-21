!> constructPhi and constructRho: amplitudes Phi and densities rho_n of a three-nucleon bound state for given kinematics.
!>
!>     call constructPhi(energy, angle, Z, N, Phi [, save])
!>     call constructRho(energy, angle, Z, N, Phi, nbody, rho [, save])        nbody = 1 or 2
!>
!> energy : photon energy omega in MeV (centre-of-mass frame, the `omega` of the density files)
!> angle  : scattering angle in degrees (the `theta` of the density files; the angle, not the amplitude)
!> Z, N   : proton and neutron number; (2, 1) = 3He and (1, 2) = 3H are available
!> nbody  : number of active nucleons n of the density rho_n (Fortran does not distinguish n from N)
!> save   : .true. writes the result to the store; default .false.
!> Everything else (store, wave function, meshes, route, ...) is a component of the type construct_settings; a
!> program changes the defaults with one call of construct_configure(settings) before the first constructPhi.
!>
!> Integration over p3: radial Gauss-Legendre points with the map TRNS of the kernel code (20 + 6 points up to
!> 10 fm^-1), directions on a Lebedev-Laikov grid (routine of the kernel code; mesh_nleb points).
!>
!> Store: directory `store` (if not set: $DENS_SAVED, else ~/.dens-saved; sub-directories phi/ and rho/).  File names
!> carry Z=, N=, energy=, Theta= (the angle), n= (densities), the label of the wave function with a fingerprint of the
!> bytes of its file (id=), the p3 mesh, jdens and the route if they are not the default ones, and a time stamp
!> (make_tag).  Each call first looks there (unless lookup = .false.): the newest file with the name for the same
!> arguments is read, not recomputed; a changed wave-function file has another name.  The wave-function file is
!> therefore needed also for a result that is in the store.  Nothing is written unless save = .true.
!> Energy and angle are rounded to three decimals in the names; a file is used only if the omega and the angle stored in
!> it agree with the arguments to 1e-9 (fm^-1, rad), otherwise the result is computed.  With pauli_forbidden_pairs the
!> store is not read, and save = .true. is an error.
!>
!> Conventions (../../SPEC.md): pair (1,2), spectator 3; k along z, k' at the angle in the
!> xz-plane, q = k - k' = omega (-sin(angle), 0, 1 - cos(angle)); momenta in fm^-1; hbar c = 197.327 MeV fm.
!>
!>   Phi%phi(alpha_2, p12, direction, ms3, M, shift, ip3)                 (ms3, M: index 1 = +1/2, 2 = -1/2)
!>       = Phi_2^M(p12 alpha_2 | p3 + s q, ms3 mt3) = Phi_1^M(ms3 mt3 | p3 + s q; p12 alpha_2),  eq. (uncoupled),
!>         s = 0, 1/3, 2/3 for shift = 1, 2, 3;  mt3 = M_T - mt12;  p3 = Phi%p3(ip3) * Phi%dir(:, direction)
!>   rho%r1(ms3', ms3, mt3, M', M), rho%r1k(kappa, ms3', ms3, mt3, M', M)   eq. (A3a) and its K = 1 part; mt3 index 1 = proton
!>   rho%r2(row', row, M', M),  row = (alpha_2 - 1) * np + p12 index        eq. (A3b), real part
!> Primed = outgoing.  Both densities are normalised to the norm of the wave function at q = 0.
!>
!> The amplitudes on a shell of p3 and the contributions of a shell to the densities come from ../../dens/src/phi_rho.f90.
!>
!> route = 'classic':   Phi is eq. (uncoupled), the wave function with the pair (1,2) and nucleon 3; rho_1 and rho_2 are
!>                      two contractions of this one array.
!> route = 'inductive': Phi is built with the successor step, eq. (succ): Phi_2 = C(Phi_1, Phi_1), from the one-nucleon
!>                      amplitude Phi_1 of the nucleus (nucleon 3 active, pair (1,2) in the states beta of the wave
!>                      function) and the Phi_1 of the pair states; the active pair is (2,3), the spectator nucleon 1
!>                      (../../dens/src/successor.f90).  The array has the same layout and the same contractions apply.
!>                      succ_nomega: points of the grid for the direction of the relative momentum of the new pair.
!> jdens: the pair partial waves of the densities are those with j12 <= jdens; a wave-function file with more channels
!>        (wfset 'fitj10': j12 <= 10) enters the inductive route with all its pair states.
module construct_mod
  use kinds, only: int64, dp, pi, hbarc
  use sysutil, only: part_name, process_id, rename_file
  use quadrature, only: radial_mesh
  use sphere_quad, only: sphere_grid, sphere_lebedev
  use angmom_mantle, only: angmom_init
  use phi_rho, only: wf_read, wf_channels, wf_splines, phi_shell, k1_components, rho1_shell, rho2_shell, wf_t
  use successor, only: succ_t, succ_setup, phi_shell_successor
  use omp_lib, only: omp_get_wtime
  implicit none
  private
  public :: phi_t, rho_t, constructPhi, constructRho
  public :: construct_settings, construct_configure, cfg

  integer, parameter :: jdens_default = 5            !< the largest j12 of the downloaded densities; not named in the store

  !> Settings of constructPhi and constructRho.  They are set as a whole with construct_configure before the first
  !> call; without that call the defaults below hold.
  type construct_settings
    character(len=400) :: store = ''                 !< store; '' = $DENS_SAVED, else $HOME/.dens-saved
    character(len=400) :: wfdir = ''                 !< folder of the wave functions; '' = $GENDENS_WFDIR, else run/output
                                                     !< of the repository (GENDENS_ROOT, set by the Makefile)
    character(len=16) :: wfset = 'fit'               !< wave function sms450_<nucleus>_<wfset>_full.wf ('fit' or 'pub')
    integer :: mesh_nleb = 0                         !< directions of p3: Lebedev-Laikov grid with mesh_nleb points;
                                                     !< 0: nleb_coarse points for |q| <= qmax_coarse, nleb_fine above
    integer :: mesh_nth = 0, mesh_nph = 0            !< both > 0: product grid instead (Gauss-Legendre x equidistant)
    character(len=16) :: route = 'classic'           !< 'classic' or 'inductive' (successor step)
    integer :: succ_nomega = 434                     !< inductive route: Lebedev-Laikov points of the inner integral
    integer :: jdens = jdens_default                 !< pair partial waves of the densities: j12 <= jdens
    logical :: lookup = .true.                       !< .false.: do not read results from the store, compute
    logical :: verbose = .true.                      !< messages of constructPhi and constructRho
    logical :: pauli_forbidden_pairs = .false.       !< also the pair states with (-1)^(l+s+t) = +1 (wf_channels);
                                                     !< nothing is read from the store or saved
  end type construct_settings
  type(construct_settings), protected :: cfg         !< the settings in force (read-only outside this module)
  real(dp), parameter :: qmax_coarse = 0.70_dp       !< fm^-1
  integer, parameter :: nleb_coarse = 110, nleb_fine = 194            !< directions for |q| up to and above qmax_coarse
  integer, parameter :: np3a = 20, np3b = 6          !< radial mesh of p3: Gauss-Legendre, map TRNS of the kernel code
  real(dp), parameter :: p3a = 1.0_dp, p3b = 4.0_dp, p3c = 10.0_dp     !< fm^-1: np3a points to p3b, half below p3a; np3b to p3c

  !> Amplitudes of a nucleus with their kinematics and meshes (constructPhi)
  type phi_t
    integer :: Z = 0, N = 0                                        !< numbers of protons and neutrons
    real(dp) :: energy = 0.0_dp, angle = 0.0_dp                    !< MeV, degrees
    real(dp) :: omega = 0.0_dp, theta_rad = 0.0_dp, q(3) = 0.0_dp  !< fm^-1, rad, fm^-1
    integer :: nleb = 0, nth = 0, nph = 0, np3 = 0, nang = 0      !< Lebedev-Laikov (nleb > 0) or product grid (nth x nph)
    real(dp), allocatable :: p3(:), w3(:), dir(:, :), wang(:)      !< int d^3p3 -> sum w3 p3^2 wang; dir: unit vectors
    type(wf_t) :: wf        !< p12 mesh (pg, wpg), pair channels (c2l, c2s, c2j, c2t), alpha_2 (a2c, a2m, a2mt), twoMT
    complex(dp), allocatable :: phi(:, :, :, :, :, :, :)           !< (alpha_2, p12, direction, ms3, M, shift, ip3), fm^3
    character(len=600) :: file = ''                                !< file of the store (read or written), or ''
    logical :: loaded = .false.                                    !< taken from the store
    character(len=16) :: route = ''                                !< 'classic' or 'inductive'
    character(len=8) :: wfid = ''                                  !< fingerprint of the wave-function file (file_id)
  end type phi_t

  !> Density of a nucleus with its kinematics and labels (constructRho)
  type rho_t
    integer :: nbody = 0, Z = 0, N = 0, twoMT = 0                  !< active nucleons; nucleus; 2 M_T
    real(dp) :: energy = 0.0_dp, angle = 0.0_dp, omega = 0.0_dp, theta_rad = 0.0_dp, q(3) = 0.0_dp !< as in phi_t
    integer :: np = 0, na2 = 0, nc2 = 0                            !< numbers of p12 points, alpha_2, pair channels
    real(dp), allocatable :: p12(:), w12(:)                        !< mesh of p12 in fm^-1
    integer, allocatable :: l12(:), s12(:), j12(:), t12(:), chan(:), twom12(:), twomt12(:) !< (nc2); alpha_2: channel, 2 m12, 2 mt12
    complex(dp) :: r1(2, 2, 2, 2, 2) = (0.0_dp, 0.0_dp)            !< nbody = 1: (ms3', ms3, mt3, M', M)
    complex(dp) :: r1k(-1:1, 2, 2, 2, 2, 2) = (0.0_dp, 0.0_dp)     !< its K = 1 part (kappa, ms3', ms3, mt3, M', M), fm^-1
    real(dp), allocatable :: r2(:, :, :, :)                        !< nbody = 2: (row', row, M', M), fm^3
    character(len=600) :: file = ''                                !< as in phi_t
    logical :: loaded = .false.                                    !< taken from the store
  end type rho_t

contains

  ! ====================================================================================================== Phi
  !> Amplitudes of the nucleus (Z, N) at the momenta that the densities at (energy, angle) need: p3, p3 + q/3, p3 + 2q/3.
  subroutine constructPhi(energy, angle, Z, N, Phi, save)
    real(dp), intent(in) :: energy, angle
    integer, intent(in) :: Z, N
    type(phi_t), intent(out) :: Phi
    logical, intent(in), optional :: save
    character(len=600) :: fn, wffile
    character(len=200) :: tag
    character(len=8) :: nuc
    real(dp) :: zero3(3), t0
    real(dp), allocatable :: acth(:), aphi(:)
    integer :: ios, nfile, ip3, iM, nleb, nth, nph, ish
    logical :: dosave, lookup, ok
    type(succ_t) :: sc

    dosave = .false.
    if (present(save)) dosave = save
    call store_use('constructPhi', dosave, lookup)
    call default_folders()
    if (trim(cfg%route) /= 'classic' .and. trim(cfg%route) /= 'inductive') then
      write (*, '(a,a)') ' constructPhi: route is classic or inductive, not ', trim(cfg%route)
      error stop 1
    end if
    Phi%route = cfg%route
    ! ---- kinematics, directions, and the part of the file names that follows from them
    call kinematics(energy, angle, Phi%omega, Phi%theta_rad, Phi%q)
    call choose_mesh(Phi%q, nleb, nth, nph)
    Phi%Z = Z; Phi%N = N; Phi%energy = energy; Phi%angle = angle
    Phi%nleb = nleb; Phi%nth = nth; Phi%nph = nph
    Phi%nang = merge(nleb, nth * nph, nleb > 0)
    call nucleus_name(Z, N, nuc)
    wffile = wf_file(nuc)
    Phi%wfid = file_id(wffile)
    tag = make_tag(Z, N, energy, angle, nleb, nth, nph, Phi%wfid)

    ! ---- a result in the store; phi_read leaves nothing allocated if it rejects the file, and the sizes that it has set
    !      are set again below
    fn = ''
    if (lookup) call find_newest(trim(cfg%store)//'/phi', 'Phi_'//trim(tag), '.bin', fn)
    if (len_trim(fn) > 0) then
      call phi_read(fn, Phi, ok)
      if (ok) then
        Phi%file = fn; Phi%loaded = .true.
        if (cfg%verbose) write (*, '(a,a)') ' constructPhi: read ', trim(fn)
        return
      end if
      if (cfg%verbose) write (*, '(a,a)') ' constructPhi: not usable (incomplete or other kinematics), recomputing: ', trim(fn)
    end if

    ! ---- wave function: all channels of the file (99: no cut), pair channels with j12 <= jdens
    t0 = omp_get_wtime()
    call angmom_init()
    call wf_read(wffile, Phi%wf, ios, 99, 99, 99, 99, nfile)
    if (ios /= 0) then
      write (*, '(a,a)') ' constructPhi: cannot open the wave-function file ', trim(wffile)
      error stop 1
    end if
    call wf_channels(Phi%wf, cfg%jdens, cfg%pauli_forbidden_pairs)
    ! ---- mesh of p3 and splines of the wave function in p3
    Phi%np3 = np3a + np3b
    allocate (Phi%p3(Phi%np3), Phi%w3(Phi%np3), Phi%dir(3, Phi%nang), Phi%wang(Phi%nang), acth(Phi%nang), aphi(Phi%nang))
    call radial_mesh(np3a, np3b, p3a, p3b, p3c, Phi%p3, Phi%w3)
    if (nleb > 0) then
      call sphere_lebedev(nleb, Phi%dir, acth, aphi, Phi%wang)
    else
      call sphere_grid(nth, nph, Phi%dir, acth, aphi, Phi%wang)
    end if
    call wf_splines(Phi%wf)
    ! ---- the three arguments p3, p3 + q/3, p3 + 2q/3: rho_1 needs the first (incoming) and the third (outgoing), rho_2
    !      the first (outgoing) and the second (incoming).  At q = 0 a shift that is not computed is copied from the first
    allocate (Phi%phi(Phi%wf%na2, Phi%wf%np, Phi%nang, 2, 2, 3, Phi%np3))
    zero3 = 0.0_dp
    if (trim(cfg%route) == 'inductive') then
      ! mode 1: active pair (2,3), spectator 1; the sum runs over all pair states of the file
      call succ_setup(Phi%wf, cfg%succ_nomega, 1, sc)
      if (cfg%verbose) write (*, '(a,i0,a,i0,a,i0,a)') ' constructPhi: successor step with ', Phi%wf%nch, ' channels, ', sc%nb, &
        ' pair states (channel, m12, mt12) and ', cfg%succ_nomega, ' directions of the relative momentum of the new pair'
      do ip3 = 1, Phi%np3
        do ish = 1, 3
          if (ish > 1 .and. sum(Phi%q**2) == 0.0_dp) then
            Phi%phi(:, :, :, :, :, ish, ip3) = Phi%phi(:, :, :, :, :, 1, ip3)
          else
            call phi_shell_successor(Phi%wf, sc, Phi%nang, Phi%dir, Phi%p3(ip3), (ish - 1) * Phi%q / 3.0_dp, &
              Phi%phi(:, :, :, :, :, ish, ip3))
          end if
        end do
      end do
    else
      do ip3 = 1, Phi%np3
        do iM = 1, 2
          call phi_shell(Phi%wf, Phi%nang, Phi%dir, Phi%p3(ip3), zero3, iM, Phi%phi(:, :, :, :, iM, 1, ip3))
          call phi_shell(Phi%wf, Phi%nang, Phi%dir, Phi%p3(ip3), Phi%q / 3.0_dp, iM, Phi%phi(:, :, :, :, iM, 2, ip3))
          if (sum(Phi%q**2) > 0.0_dp) then
            call phi_shell(Phi%wf, Phi%nang, Phi%dir, Phi%p3(ip3), 2.0_dp * Phi%q / 3.0_dp, iM, Phi%phi(:, :, :, :, iM, 3, ip3))
          else
            Phi%phi(:, :, :, :, iM, 3, ip3) = Phi%phi(:, :, :, :, iM, 1, ip3)
          end if
        end do
      end do
    end if
    deallocate (Phi%wf%psi, Phi%wf%ps, Phi%wf%y2)        ! the wave function itself is not needed any more
    if (cfg%verbose) write (*, '(a,a,a,a,a,f7.1,a,i0,a,i0,a,i0,a,i0,a)') ' constructPhi: ', trim(nuc), ' (', &
      trim(cfg%route), ') computed in', &
      omp_get_wtime() - t0, ' s  (alpha_2 ', Phi%wf%na2, ', p12 ', Phi%wf%np, ', p3 ', Phi%np3, ', directions ', Phi%nang, ')'
    if (dosave) then
      call phi_write(tag, Phi)
    else if (cfg%verbose) then
      write (*, '(a)') ' constructPhi: not saved (save = .false.)'
    end if
  end subroutine constructPhi

  !> Writes Phi with its meshes and kinematics to STORE/phi/Phi_<tag>_<date and time>.bin (through a .part file).
  subroutine phi_write(tag, Phi)
    character(len=*), intent(in) :: tag
    type(phi_t), intent(inout) :: Phi
    character(len=600) :: fn
    integer :: u, ip3, ios
    call execute_command_line('mkdir -p "'//trim(cfg%store)//'/phi"')
    fn = trim(cfg%store)//'/phi/Phi_'//trim(tag)//'_'//stamp()//'.bin'
    open (newunit=u, file=part_name(fn), access='stream', form='unformatted', status='replace', iostat=ios)
    if (ios /= 0) then
      write (*, '(a,a)') ' constructPhi: cannot write ', trim(fn)
      return
    end if
    ! int32 sizes, float64 meshes, int32 labels, float64 kinematics, complex amplitudes; the length is tested in phi_read
    write (u) Phi%wf%twoMT, Phi%wf%np, Phi%wf%na2, Phi%wf%nc2, Phi%np3, Phi%nang
    write (u) Phi%wf%pg, Phi%wf%wpg, Phi%p3, Phi%w3, Phi%dir, Phi%wang
    write (u) Phi%wf%c2l(1:Phi%wf%nc2), Phi%wf%c2s(1:Phi%wf%nc2), Phi%wf%c2j(1:Phi%wf%nc2), Phi%wf%c2t(1:Phi%wf%nc2), &
      Phi%wf%a2c, Phi%wf%a2m, Phi%wf%a2mt
    write (u) Phi%omega, Phi%theta_rad, Phi%q
    do ip3 = 1, Phi%np3
      write (u) Phi%phi(:, :, :, :, :, :, ip3)
    end do
    close (u)
    call rename_file(part_name(fn), fn)
    Phi%file = fn
    if (cfg%verbose) write (*, '(a,a)') ' constructPhi: saved ', trim(fn)
  end subroutine phi_write

  !> Read a Phi file of the store; ok = .false. if it is incomplete or belongs to other kinematics.  Phi has the kinematics
  !> and the number of directions wanted on entry.
  subroutine phi_read(fn, Phi, ok)
    character(len=*), intent(in) :: fn
    type(phi_t), intent(inout) :: Phi
    logical, intent(out) :: ok
    integer :: u, ios, ip3, nc2, nang
    integer(int64) :: fsize, need
    real(dp) :: omega, theta_rad, q(3)
    ok = .false.
    open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) return
    inquire (unit=u, size=fsize)
    read (u, iostat=ios) Phi%wf%twoMT, Phi%wf%np, Phi%wf%na2, Phi%wf%nc2, Phi%np3, nang
    if (ios /= 0 .or. nang /= Phi%nang) then
      close (u); return
    end if
    nc2 = Phi%wf%nc2
    ! bytes of a complete file, record by record as in phi_write; 12 = 2 (ms3) x 2 (M) x 3 (shifts)
    need = 24_int64 + 8_int64 * (2 * Phi%wf%np + 2 * Phi%np3 + 4 * Phi%nang) + 4_int64 * (4 * nc2 + 3 * Phi%wf%na2) + 40_int64 &
           + 16_int64 * Phi%wf%na2 * Phi%wf%np * Phi%nang * 12_int64 * Phi%np3
    if (fsize /= need) then
      close (u); return
    end if
    allocate (Phi%wf%pg(Phi%wf%np), Phi%wf%wpg(Phi%wf%np), Phi%p3(Phi%np3), Phi%w3(Phi%np3), Phi%dir(3, Phi%nang), &
      Phi%wang(Phi%nang))
    allocate (Phi%wf%c2l(nc2), Phi%wf%c2s(nc2), Phi%wf%c2j(nc2), Phi%wf%c2t(nc2), Phi%wf%a2c(Phi%wf%na2), Phi%wf%a2m(Phi%wf%na2), &
              Phi%wf%a2mt(Phi%wf%na2))
    read (u) Phi%wf%pg, Phi%wf%wpg, Phi%p3, Phi%w3, Phi%dir, Phi%wang
    read (u) Phi%wf%c2l, Phi%wf%c2s, Phi%wf%c2j, Phi%wf%c2t, Phi%wf%a2c, Phi%wf%a2m, Phi%wf%a2mt
    read (u) omega, theta_rad, q
    if (abs(omega - Phi%omega) > 1.0e-9_dp .or. abs(theta_rad - Phi%theta_rad) > 1.0e-9_dp) then
      close (u)
      deallocate (Phi%wf%pg, Phi%wf%wpg, Phi%p3, Phi%w3, Phi%dir, Phi%wang, Phi%wf%c2l, Phi%wf%c2s, Phi%wf%c2j, Phi%wf%c2t, &
                  Phi%wf%a2c, Phi%wf%a2m, Phi%wf%a2mt)
      return
    end if
    allocate (Phi%phi(Phi%wf%na2, Phi%wf%np, Phi%nang, 2, 2, 3, Phi%np3))
    do ip3 = 1, Phi%np3
      read (u) Phi%phi(:, :, :, :, :, :, ip3)
    end do
    close (u)
    ok = .true.
  end subroutine phi_read

  ! ====================================================================================================== rho
  !> Density rho_nbody of the nucleus (Z, N) at (energy, angle) from the amplitudes Phi of constructPhi.
  !> If the density is in the store it is read and Phi is not used.  If it is not and Phi is empty (never constructed),
  !> Phi is constructed here.  A Phi for another nucleus, kinematics (5e-4 MeV, 5e-4 degrees) or route is refused.
  subroutine constructRho(energy, angle, Z, N, Phi, nbody, rho, save)
    real(dp), intent(in) :: energy, angle
    integer, intent(in) :: Z, N, nbody
    type(phi_t), intent(inout) :: Phi
    type(rho_t), intent(out) :: rho
    logical, intent(in), optional :: save
    character(len=600) :: fn
    character(len=200) :: tag
    character(len=24) :: stem
    character(len=8) :: nuc, wfid
    real(dp) :: omega, theta_rad, q(3), wsh, tr2(-1:1, 2, 2), nrm(2), t0
    complex(dp), allocatable :: sphk(:, :)
    real(dp), allocatable :: av(:, :), bv(:, :)
    integer :: nleb, nth, nph, ip3, nrow
    logical :: dosave, lookup, ok

    dosave = .false.
    if (present(save)) dosave = save
    call store_use('constructRho', dosave, lookup)
    if (nbody /= 1 .and. nbody /= 2) then
      write (*, '(a)') ' constructRho: nbody = 1 and nbody = 2 only (A = 3)'
      error stop 1
    end if
    call default_folders()
    call kinematics(energy, angle, omega, theta_rad, q)
    ! the directions and the wave function of a Phi that is passed are kept, also in the file name
    if (allocated(Phi%phi)) then
      if (Phi%Z /= Z .or. Phi%N /= N .or. abs(Phi%energy - energy) > 5.0e-4_dp .or. abs(Phi%angle - angle) > 5.0e-4_dp &
          .or. trim(Phi%route) /= trim(cfg%route)) then
        write (*, '(a)') ' constructRho: Phi was constructed for other arguments or by the other route'
        error stop 1
      end if
      nleb = Phi%nleb; nth = Phi%nth; nph = Phi%nph
      wfid = Phi%wfid
    else
      call choose_mesh(q, nleb, nth, nph)
      call nucleus_name(Z, N, nuc)
      wfid = file_id(wf_file(nuc))
    end if
    tag = make_tag(Z, N, energy, angle, nleb, nth, nph, wfid)
    write (stem, '(a,i0,a)') 'Rho_n=', nbody, '_'

    ! ---- a result in the store
    fn = ''
    if (lookup) call find_newest(trim(cfg%store)//'/rho', trim(stem)//trim(tag), '.bin', fn)
    if (len_trim(fn) > 0) then
      call rho_read(fn, rho, ok)
      if (ok .and. rho%nbody == nbody .and. abs(rho%omega - omega) < 1.0e-9_dp &
        .and. abs(rho%theta_rad - theta_rad) < 1.0e-9_dp) then
        rho%file = fn; rho%loaded = .true.
        if (cfg%verbose) write (*, '(a,a)') ' constructRho: read ', trim(fn)
        return
      end if
      if (cfg%verbose) write (*, '(a,a)') ' constructRho: not usable, recomputing: ', trim(fn)
      ! rho holds what was read; the shells are added to rho%r1 and rho%r1k below, and rho%r2 must not be allocated
      rho = rho_t()
    end if

    if (.not. allocated(Phi%phi)) call constructPhi(energy, angle, Z, N, Phi)
    t0 = omp_get_wtime()
    ! ---- kinematics and labels of the pair states, from Phi
    rho%nbody = nbody; rho%Z = Z; rho%N = N; rho%twoMT = Phi%wf%twoMT
    rho%energy = energy; rho%angle = angle; rho%omega = Phi%omega
    rho%theta_rad = Phi%theta_rad; rho%q = Phi%q
    rho%np = Phi%wf%np; rho%na2 = Phi%wf%na2; rho%nc2 = Phi%wf%nc2
    rho%p12 = Phi%wf%pg; rho%w12 = Phi%wf%wpg
    rho%l12 = Phi%wf%c2l(1:rho%nc2); rho%s12 = Phi%wf%c2s(1:rho%nc2); rho%j12 = Phi%wf%c2j(1:rho%nc2)
    rho%t12 = Phi%wf%c2t(1:rho%nc2)
    rho%chan = Phi%wf%a2c; rho%twom12 = Phi%wf%a2m; rho%twomt12 = Phi%wf%a2mt
    if (nbody == 1) then
      ! ---- rho_1: sum over the shells of p3; tr2 and nrm of rho1_shell are not used
      allocate (sphk(-1:1, Phi%nang))
      tr2 = 0.0_dp; nrm = 0.0_dp
      do ip3 = 1, Phi%np3
        wsh = Phi%w3(ip3) * Phi%p3(ip3)**2
        call k1_components(Phi%nang, Phi%dir, Phi%p3(ip3), Phi%omega, sphk)
        call rho1_shell(Phi%wf, Phi%nang, Phi%wang, sphk, wsh, Phi%phi(:, :, :, :, :, 1, ip3), Phi%phi(:, :, :, :, :, 2, ip3), &
                        Phi%phi(:, :, :, :, :, 3, ip3), .false., rho%r1, rho%r1k, tr2, nrm)
      end do
    else
      ! ---- rho_2: sum over the shells of p3, matrix in (alpha_2, p12) with row = (alpha_2 - 1) * np + p12 index
      nrow = rho%na2 * rho%np
      allocate (rho%r2(nrow, nrow, 2, 2), av(4 * Phi%nang, nrow), bv(4 * Phi%nang, nrow))
      rho%r2 = 0.0_dp
      do ip3 = 1, Phi%np3
        wsh = Phi%w3(ip3) * Phi%p3(ip3)**2
        call rho2_shell(Phi%wf, Phi%nang, Phi%wang, wsh, Phi%phi(:, :, :, :, :, 1, ip3), &
          Phi%phi(:, :, :, :, :, 2, ip3), rho%r2, av, bv)
      end do
    end if
    if (cfg%verbose) write (*, '(a,i0,a,f7.1,a)') ' constructRho: n = ', nbody, ' computed in', omp_get_wtime() - t0, ' s'
    if (dosave) then
      call rho_write(trim(stem)//trim(tag), rho)
    else if (cfg%verbose) then
      write (*, '(a)') ' constructRho: not saved (save = .false.)'
    end if
  end subroutine constructRho

  !> Writes a density with its meshes, quantum numbers and kinematics to STORE/rho/<stem>_<date and time>.bin.
  subroutine rho_write(stem, rho)
    character(len=*), intent(in) :: stem
    type(rho_t), intent(inout) :: rho
    character(len=600) :: fn
    integer :: u, ios
    call execute_command_line('mkdir -p "'//trim(cfg%store)//'/rho"')
    fn = trim(cfg%store)//'/rho/'//trim(stem)//'_'//stamp()//'.bin'
    open (newunit=u, file=part_name(fn), access='stream', form='unformatted', status='replace', iostat=ios)
    if (ios /= 0) then
      write (*, '(a,a)') ' constructRho: cannot write ', trim(fn)
      return
    end if
    write (u) rho%nbody, rho%Z, rho%N, rho%twoMT, rho%np, rho%na2, rho%nc2
    write (u) rho%energy, rho%angle, rho%omega, rho%theta_rad, rho%q
    write (u) rho%p12, rho%w12
    write (u) rho%l12, rho%s12, rho%j12, rho%t12, rho%chan, rho%twom12, rho%twomt12
    if (rho%nbody == 1) then
      write (u) rho%r1, rho%r1k
    else
      write (u) rho%r2
    end if
    close (u)
    call rename_file(part_name(fn), fn)
    rho%file = fn
    if (cfg%verbose) write (*, '(a,a)') ' constructRho: saved ', trim(fn)
  end subroutine rho_write

  !> Reads a density written by rho_write; ok = .false. if the file is missing or incomplete.  The caller compares the
  !> kinematics.
  subroutine rho_read(fn, rho, ok)
    character(len=*), intent(in) :: fn
    type(rho_t), intent(inout) :: rho
    logical, intent(out) :: ok
    integer :: u, ios, nrow
    ok = .false.
    open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) return
    read (u, iostat=ios) rho%nbody, rho%Z, rho%N, rho%twoMT, rho%np, rho%na2, rho%nc2
    if (ios /= 0 .or. rho%np < 1 .or. rho%na2 < 1 .or. rho%nc2 < 1) then
      close (u); return
    end if
    allocate (rho%p12(rho%np), rho%w12(rho%np), rho%l12(rho%nc2), rho%s12(rho%nc2), rho%j12(rho%nc2), rho%t12(rho%nc2), &
              rho%chan(rho%na2), rho%twom12(rho%na2), rho%twomt12(rho%na2))
    read (u, iostat=ios) rho%energy, rho%angle, rho%omega, rho%theta_rad, rho%q
    if (ios == 0) read (u, iostat=ios) rho%p12, rho%w12
    if (ios == 0) read (u, iostat=ios) rho%l12, rho%s12, rho%j12, rho%t12, rho%chan, rho%twom12, rho%twomt12
    if (ios == 0) then
      if (rho%nbody == 1) then
        read (u, iostat=ios) rho%r1, rho%r1k
      else
        nrow = rho%na2 * rho%np
        allocate (rho%r2(nrow, nrow, 2, 2))
        read (u, iostat=ios) rho%r2
      end if
    end if
    close (u)
    ok = ios == 0
  end subroutine rho_read

  ! ====================================================================================================== helpers
  !> Photon momentum omega = energy / (hbar c) in fm^-1, angle in rad, and q = k - k' in fm^-1 for k along z and k' at the
  !> angle in the xz-plane; energy in MeV, angle in degrees.
  subroutine kinematics(energy, angle, omega, theta_rad, q)
    real(dp), intent(in) :: energy, angle
    real(dp), intent(out) :: omega, theta_rad, q(3)
    omega = energy / hbarc
    theta_rad = angle * pi / 180.0_dp
    q = omega * [-sin(theta_rad), 0.0_dp, 1.0_dp - cos(theta_rad)]
  end subroutine kinematics

  !> Angular mesh for the momentum transfer q: the product mesh (nth, nph) or the Lebedev order of the options if
  !> given, otherwise the coarse Lebedev order up to |q| = qmax_coarse and the fine one above.
  subroutine choose_mesh(q, nleb, nth, nph)
    real(dp), intent(in) :: q(3)
    integer, intent(out) :: nleb, nth, nph
    nleb = 0; nth = 0; nph = 0
    if (cfg%mesh_nth > 0 .and. cfg%mesh_nph > 0) then
      nth = cfg%mesh_nth; nph = cfg%mesh_nph
    else if (cfg%mesh_nleb > 0) then
      nleb = cfg%mesh_nleb
    else if (sqrt(sum(q**2)) <= qmax_coarse) then
      nleb = nleb_coarse
    else
      nleb = nleb_fine
    end if
  end subroutine choose_mesh

  !> Name of the nucleus with Z protons and N neutrons (3He or 3H); stops for any other.
  subroutine nucleus_name(Z, N, nuc)
    integer, intent(in) :: Z, N
    character(len=*), intent(out) :: nuc
    if (Z == 2 .and. N == 1) then
      nuc = '3He'
    else if (Z == 1 .and. N == 2) then
      nuc = '3H'
    else
      write (*, '(a,i0,a,i0,a)') ' no wave function for Z = ', Z, ', N = ', N, '; available: (2, 1) = 3He, (1, 2) = 3H'
      error stop 1
    end if
  end subroutine nucleus_name

  !> Whether the store is read (lookup), for the routine caller.  A result with the pair states forbidden by the Pauli
  !> principle is neither read from the store nor saved, because the names of the files do not tell it: stops if it is to
  !> be saved.
  subroutine store_use(caller, dosave, lookup)
    character(len=*), intent(in) :: caller
    logical, intent(in) :: dosave
    logical, intent(out) :: lookup
    lookup = cfg%lookup .and. .not. cfg%pauli_forbidden_pairs
    if (dosave .and. cfg%pauli_forbidden_pairs) then
      write (*, '(3a)') ' ', caller, ': a result with the forbidden pair states (pauli_forbidden_pairs) is not saved'
      error stop 1
    end if
  end subroutine store_use

  !> Wave-function file of the nucleus nuc ('3He' or '3H'): sms450_<nucleus>_<wfset>_full.wf in the folder wfdir.
  function wf_file(nuc) result(fn)
    character(len=*), intent(in) :: nuc
    character(len=600) :: fn
    fn = trim(cfg%wfdir)//'/sms450_'//trim(nuc)//'_'//trim(cfg%wfset)//'_full.wf'
  end function wf_file

  !> Fingerprint of the bytes of the wave-function file fn, 8 hexadecimal digits: the 32-bit hash FNV-1a,
  !> h = (h xor byte) * 16777619 mod 2^32 for one byte after the other, with 64-bit integers (the product is below 2^57).
  function file_id(fn) result(id)
    character(len=*), intent(in) :: fn
    character(len=8) :: id
    integer(int64), parameter :: start = 2166136261_int64, prime = 16777619_int64, low32 = 4294967295_int64
    character(len=1), allocatable :: bytes(:)
    integer(int64) :: h, i, nbytes
    integer :: u, ios
    open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write (*, '(a,a)') ' construct: cannot open the wave-function file ', trim(fn)
      error stop 1
    end if
    inquire (unit=u, size=nbytes)
    allocate (bytes(nbytes))
    read (u) bytes
    close (u)
    h = start
    do i = 1, nbytes
      h = iand(ieor(h, int(ichar(bytes(i)), int64)) * prime, low32)
    end do
    write (id, '(z8.8)') h
  end function file_id

  !> Part of the file names that identifies the arguments, e.g.
  !> Z=1_N=2_energy=60.000MeV_Theta=180.000deg_wf=sms450-fit_id=0A1B2C3D_mesh=20+6xLL110   (Theta = scattering angle;
  !> id = wfid, fingerprint of the wave-function file; LL110 = Lebedev-Laikov grid with 110 directions; a product grid
  !> appears as 8x16).  _jdens=4 follows if jdens is not jdens_default, and the inductive route adds _gen=inductive-LL434
  !> (grid of the inner integral), the classic route nothing.  Energy (MeV) and angle (degrees) are rounded to three
  !> decimals.
  function make_tag(Z, N, energy, angle, nleb, nth, nph, wfid) result(tag)
    integer, intent(in) :: Z, N, nleb, nth, nph
    real(dp), intent(in) :: energy, angle
    character(len=*), intent(in) :: wfid
    character(len=200) :: tag
    character(len=24) :: se, sa, sm
    write (se, '(f16.3)') energy; write (sa, '(f16.3)') angle
    if (nleb > 0) then
      write (sm, '(a,i0)') 'LL', nleb
    else
      write (sm, '(i0,a,i0)') nth, 'x', nph
    end if
    write (tag, '(a,i0,a,i0,a,a,a,a,a,a,a,a,a,i0,a,i0,a,a)') 'Z=', Z, '_N=', N, '_energy=', trim(adjustl(se)), 'MeV_Theta=', &
      trim(adjustl(sa)), 'deg_wf=sms450-', trim(cfg%wfset), '_id=', wfid, '_mesh=', np3a, '+', np3b, 'x', trim(sm)
    if (cfg%jdens /= jdens_default) then
      write (sm, '(a,i0)') '_jdens=', cfg%jdens
      tag = trim(tag)//trim(sm)
    end if
    if (trim(cfg%route) == 'inductive') then
      write (sm, '(a,i0)') '_gen=inductive-LL', cfg%succ_nomega
      tag = trim(tag)//trim(sm)
    end if
  end function make_tag

  !> Date and time as yyyymmddThhmmss, for the names of the stored files.
  function stamp() result(s)
    character(len=15) :: s
    integer :: v(8)
    call date_and_time(values=v)
    write (s, '(i4.4,2i2.2,a,3i2.2)') v(1), v(2), v(3), 'T', v(5), v(6), v(7)
  end function stamp

  !> The newest file dir/stem_<yyyymmddThhmmss>ext, or '' if there is none.  Only the time stamp may stand behind the stem:
  !> names that go on otherwise (_jdens=..., _gen=inductive-..., make_tag) belong to other arguments and do not fit.
  subroutine find_newest(dir, stem, ext, fn)
    character(len=*), intent(in) :: dir, stem, ext
    character(len=*), intent(out) :: fn
    character(len=300) :: tmp
    integer :: u, ios, clock
    fn = ''
    call system_clock(clock)
    write (tmp, '(a,i0,a,i0)') '/tmp/gendens_lookup_', process_id(), '_', clock
    call execute_command_line('ls -1 "'//trim(dir)//'/'//trim(stem)//'_"????????T??????"'//trim(ext)// &
      '" 2>/dev/null | tail -1 > '//trim(tmp))
    open (newunit=u, file=trim(tmp), status='old', action='read', iostat=ios)
    if (ios == 0) then
      read (u, '(a)', iostat=ios) fn
      if (ios /= 0) fn = ''
      close (u, status='delete')
    end if
  end subroutine find_newest

  !> Settings as a whole (construct_settings() gives the defaults).  Before the first constructPhi: a Phi that was
  !> constructed with other settings is refused by constructRho only if the route differs.
  subroutine construct_configure(settings)
    type(construct_settings), intent(in) :: settings
    cfg = settings
  end subroutine construct_configure

  !> The folders that the settings leave open: store = $DENS_SAVED, else $HOME/.dens-saved; wfdir = $GENDENS_WFDIR,
  !> else run/output of the repository.
  subroutine default_folders()
    character(len=400) :: val
    integer :: stat
    if (len_trim(cfg%store) == 0) then
      call get_environment_variable('DENS_SAVED', val, status=stat)
      if (stat == 0 .and. len_trim(val) > 0) then
        cfg%store = val
      else
        call get_environment_variable('HOME', val, status=stat)
        cfg%store = '.dens-saved'; if (stat == 0 .and. len_trim(val) > 0) cfg%store = trim(val)//'/.dens-saved'
      end if
    end if
    if (len_trim(cfg%wfdir) == 0) then
      call get_environment_variable('GENDENS_WFDIR', val, status=stat)
      cfg%wfdir = GENDENS_ROOT//'/run/output'; if (stat == 0 .and. len_trim(val) > 0) cfg%wfdir = val
    end if
  end subroutine default_folders

end module construct_mod
