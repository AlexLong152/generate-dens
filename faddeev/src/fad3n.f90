!> Three-nucleon bound state (3H, 3He; J = 1/2, positive parity) from the Faddeev equation in momentum space.
!> Usage:  fad3n input.nml     (namelist &input, see README.md)
!>
!> The energy is the zero of eta(E) - 1, found by the secant method from the start energies e1 and e2.  The search ends
!> when E changes by less than etol, or after itmax steps; it has converged if |eta - 1| is then below the larger one of
!> etol |d eta/dE| and 100 atol, the accuracy of eta.  A run that has not converged, or whose result is not a bound
!> state, ends like any other one: it writes its files and has the exit status 0.  It says so in lines that start with
!>   ' WARNING: not converged:'      energy search or Arnoldi iteration (at the last energy) ended above its tolerance;
!>   ' WARNING: not a bound state:'  E >= 0, or E not below the lowest two-body bound state of two_body_report,
!> printed after the energy search, at the end of the output and on standard error.  Wrong input is an error.
!>
!> The three-nucleon force (tnf = .true.) is that of the module tnf_mod linked to the program: the test force of
!> tnf_dummy.f90, proportional to the NN potential, unless the Makefile is called with TNF_SRC = ../tnf/src/tnf_mod.f90.
!> The Makefile hands the name of the file to this source (preprocessor symbol TNF_FILE); the program prints which force
!> it is, and a warning if the test force is used.
program fad3n
  use, intrinsic :: iso_fortran_env, only: error_unit
  use kinds, only: dp
  use sysutil, only: part_name, rename_file
  use quadrature, only: radial_mesh
  use interp, only: interp_default, interp_known
  use channels, only: istate, setup_blocks, build_chset, find_channel, write_channel_table, chset_t
  use potential, only: pot_model, pot_setup, pot_set_hb2m, pot_restrict, pot_np_in_all_pairs, pot_reverse_tensor, &
      two_body_report, hb2m
  use perm_mod, only: perm_setup, perm_apply, remesh, eval3d, perm_t
  use tnf_mod, only: tnf_init, tnf_apply
  use faddeev, only: papply, fad_channels, fad_init, fad_perm, fad_tnf_channels, tmatrix, vnn_apply, tnf_wave, dotw, &
      Arnoldi, np, nq, twoMT, P, wp, q, wq, wpq, G0, fset, tset, pff, use_tnf, tnf_same, nkernel
  use observ, only: ls_probs, radii, write_wf
  use omp_lib, only: omp_get_max_threads, omp_get_wtime
  implicit none

  ! ---- input
  character(8) :: nucleus = '3H'   !< 3H (M_T = -1/2) or 3He (M_T = +1/2)
  character(8) :: pot = 'MT13'   !< FILE or the name of a built-in model (pot_setup)
  character(512) :: potfile = '', meshfile = '', prefix = 'output/run'   !< NN potential; text file of the p mesh; output files
  real(dp) :: hb2m_in = -1.0_dp   !< hbar^2/m in MeV fm^2; not positive: value of module potential
  integer :: j12max = 1, l12max = 99, lammax = 99, lsummax = 99   !< largest j, l, lam, l + lam of the Faddeev channels
  ! t32: channels with T = 3/2; coulomb: pp Coulomb force in 3He; cib_np: np force in all pairs; mesh_only: stop after
  ! meshfile is written (an error without meshfile); write_files: wave-function files (only together with full_wf)
  logical :: t32 = .false., coulomb = .true., cib_np = .false., mesh_only = .false., write_files = .true.
  ! solver meshes: radial_mesh(np1, np2, pa, pb, pc) for p, which must be the mesh of the potential file, and
  ! radial_mesh(nq1, nq2, qa, qb, qc) for q, limits in fm^-1; nx: angular points of the permutation operator
  integer :: np1 = 44, np2 = 20, nq1 = 52, nq2 = 12, nx = 24
  real(dp) :: pa = 1.0_dp, pb = 7.0_dp, pc = 35.0_dp, qa = 1.0_dp, qb = 5.0_dp, qc = 18.0_dp
  ! output meshes in the same notation, largest j, lam, l + lam of the output channels
  integer :: npo1 = 44, npo2 = 12, nqo1 = 52, nqo2 = 12, nxo = 24, jout = 5, lamout = 7, lsumout = 8
  real(dp) :: poa = 1.0_dp, pob = 5.0_dp, poc = 18.0_dp, qoa = 1.0_dp, qob = 5.0_dp, qoc = 18.0_dp
  real(dp) :: e1 = -8.0_dp, e2 = -7.5_dp, etol = 1.0e-6_dp, atol = 1.0e-9_dp   !< e1, e2, etol in MeV; atol: tolerance of arnoldi
  integer :: kmax = 40, check3d = 0, itmax = 20   !< Arnoldi steps; momentum sets of the antisymmetry test; secant steps
  ! tnf: three-nucleon force; full_wf: Psi on the output meshes; check_p: test of P Psi = 2 Psi (with full_wf);
  ! check_h: expectation values with another discretisation of P (nx_alt points, interpolation mode interp_alt)
  logical :: tnf = .false., check_p = .false., full_wf = .true., check_h = .false.
  integer :: nx_alt = 40, interp_alt = 8, tensor_sign = 1   !< tensor_sign < 0: pot_reverse_tensor
  integer :: interp_mode = interp_default     !< interpolation in the permutation operator (module interp)
  logical :: smooth_interp = .true.           !< interpolate (E - H0) psi instead of psi
  ! test factors and parameters of the built-in potentials: the components of pot_model (module potential), with
  ! its defaults
  type(pot_model), parameter :: m0 = pot_model()
  real(dp) :: vscale = m0%vscale, cd_like = m0%cd_like, rcoul = m0%rcoul, coul_scale = m0%coul_scale
  real(dp) :: mtv_va = m0%mtv_va, mtv_vr = m0%mtv_vr, mt13_vat = m0%mt13_vat, mt13_vas = m0%mt13_vas, &
              mt13_vr = m0%mt13_vr, mt_mua = m0%mt_mua, mt_mur = m0%mt_mur
  real(dp) :: og_vpi = m0%og_vpi, og_mu = m0%og_mu, og_b = m0%og_b, og_vr = m0%og_vr, og_kr = m0%og_kr, &
              og_vt = m0%og_vt, og_kt = m0%og_kt, og_vs = m0%og_vs, og_ks = m0%og_ks, og_vodd = m0%og_vodd, &
              og_kodd = m0%og_kodd, og_vls = m0%og_vls, og_kls = m0%og_kls
  ! channels of Psi given to the three-nucleon force (tnf_jmax < 0: the Faddeev channels); cut-off in MeV, c_i in
  ! GeV^-1, c_D and c_E dimensionless
  integer :: tnf_jmax = -1, tnf_lammax = 99, tnf_lsummax = 99
  real(dp) :: tnf_lambda = 450.0_dp, tnf_c1 = -1.23_dp, tnf_c3 = -4.65_dp, tnf_c4 = 3.28_dp, tnf_cd = 0.8918_dp, &
              tnf_ce = -0.38595_dp
  namelist /input/ nucleus, pot, potfile, meshfile, prefix, hb2m_in, j12max, l12max, lammax, lsummax, t32, coulomb, &
    cib_np, mesh_only, write_files, np1, np2, nq1, nq2, nx, pa, pb, pc, qa, qb, qc, npo1, npo2, nqo1, nqo2, nxo, &
    jout, lamout, lsumout, poa, pob, poc, qoa, qob, qoc, e1, e2, etol, atol, kmax, check3d, itmax, tnf, check_p, &
    check_h, nx_alt, interp_alt, tensor_sign, &
    full_wf, tnf_jmax, tnf_lammax, tnf_lsummax, tnf_lambda, tnf_c1, tnf_c3, tnf_c4, tnf_cd, tnf_ce, &
    interp_mode, smooth_interp, vscale, cd_like, coul_scale, rcoul, mtv_va, mtv_vr, mt13_vat, mt13_vas, mt13_vr, mt_mua, mt_mur, &
    og_vpi, og_mu, og_b, og_vr, og_kr, og_vt, og_kt, og_vs, og_ks, og_vodd, og_kodd, og_vls, og_kls

  character(512) :: inpfile
  integer :: u, ios, k, a, it, niter, npm, nqm, npo, nqo, i, twoMT_in
  ! pm, qm: solver meshes, po, qo: output meshes, wpqo = w_p p^2 w_q q^2 and g0o = G0 on the output meshes
  real(dp), allocatable :: pm(:), wpm(:), qm(:), wqm(:), po(:), wpo(:), qo(:), wqo(:), wpqo(:, :)
  ! psi: Faddeev component, chi = P psi, big = Psi = (1 + P) psi, vpsi = V_12 Psi, bigt and w3 = V^(3) bigt: Psi and
  ! result of the three-nucleon force, psio: Psi on the output meshes
  real(dp), allocatable :: psi(:, :, :), chi(:, :, :), big(:, :, :), vpsi(:, :, :), w3(:, :, :), bigt(:, :, :)
  real(dp), allocatable :: psio(:, :, :), tmp(:, :, :), g0o(:, :)
  type(chset_t) :: oset   !< output channels
  type(perm_t) :: pfo, poo, palt   !< P from solver to output meshes, within the output meshes, of check_h
  real(dp) :: n_alt, t_alt, v_alt, ev1s0
  real(dp) :: ea, eb, etaa, etab, enew, resid, t0, t1, tstart, enorm, ekin, evs, evc, ev3, norm_f, norm_o, &
              ekin_o, pls(0:2, 2, 2), psym, rp, rn, zp, zn, pt32, sgn, dev, dmax, amax, k1(3), k2(3), k3(3), rr(9)
  complex(dp) :: c123(8, 8), c132(8, 8), c321(8, 8), c231(8, 8)
  integer :: m1, m2, m3, t1i, t2i, t3i, twoM, ipt
  character(*), parameter :: tnf_file = TNF_FILE   !< source of the module tnf_mod linked to the program
  real(dp), parameter :: stepmax = 1.0e4_dp   !< largest step of the energy search (MeV)
  real(dp) :: e2b   !< energy of the lowest two-body bound state (MeV), 0 if there is none
  real(dp) :: slope, etatol   !< |d eta/dE| from two energies that differ by etol or more; tolerance of |eta - 1|
  logical :: flat, arn_ok   !< no next energy; Arnoldi iteration at the last energy converged
  character(200) :: warnings(5), line   !< the warnings of this run, printed again at the end
  integer :: nwarn = 0, nstep = 0   !< number of warnings; of steps of the energy search

  call get_command_argument(1, inpfile)
  if (len_trim(inpfile) == 0) error stop 'usage: fad3n input.nml'
  open (newunit=u, file=trim(inpfile), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'cannot open the input file'
  read (u, nml=input)
  close (u)
  tstart = omp_get_wtime()
  if (hb2m_in > 0.0_dp) call pot_set_hb2m(hb2m_in)
  select case (trim(nucleus))
  case ('3H'); twoMT_in = -1
  case ('3He'); twoMT_in = 1
  case default; error stop 'nucleus must be 3H or 3He'
  end select
  if (.not. interp_known(interp_mode)) error stop 'interp_mode must be 1, 4, 6 or 8'
  if (check_h .and. .not. interp_known(interp_alt)) error stop 'interp_alt must be 1, 4, 6 or 8'
  if (mesh_only .and. len_trim(meshfile) == 0) error stop 'mesh_only = .true. needs the name of the mesh file, meshfile'
  if (kmax < 1) error stop 'kmax must be at least 1'

  write (*, '(a)') ' fad3n: Faddeev equation for the three-nucleon bound state'
  write (*, '(a,a,a,i2,a,a)') ' nucleus ', trim(nucleus), ' (2 M_T = ', twoMT_in, '), potential ', trim(pot)
  write (*, '(a,f12.7,a,i3)') ' hbar^2/m =', hb2m, ' MeV fm^2,  threads:', omp_get_max_threads()
  write (*, '(a,i2,a,i3,a,i3,a,i3,a,l2,a,l2,a,l2)') ' j12max =', j12max, ', l12max =', l12max, ', lammax =', lammax, &
    ', lsummax =', lsummax, ', T=3/2:', t32, ', Coulomb:', coulomb .and. twoMT_in == 1, ', np force in all pairs:', cib_np
  write (*, '(a,i2,a,l2)') ' interpolation mode:', interp_mode, ',  interpolation of (E - H0) psi:', smooth_interp
  call report_tnf()

  ! ---- meshes
  npm = np1 + np2; nqm = nq1 + nq2
  allocate (pm(npm), wpm(npm), qm(nqm), wqm(nqm))
  call radial_mesh(np1, np2, pa, pb, pc, pm, wpm)
  call radial_mesh(nq1, nq2, qa, qb, qc, qm, wqm)
  write (*, '(a,i4,a,i3,a,3f8.3,a,i4,a,i3,a,3f8.3,a,i3)') ' p mesh:', np1, ' +', np2, ' (', pa, pb, pc, '),  q mesh:', nq1, &
    ' +', nq2, ' (', qa, qb, qc, '),  nx =', nx
  if (len_trim(meshfile) > 0) then
    open (newunit=u, file=part_name(meshfile), status='replace', action='write')
    do i = 1, npm
      write (u, '(es24.16)') pm(i)
    end do
    close (u)
    call rename_file(part_name(meshfile), meshfile)
    write (*, '(a,a)') ' p mesh written to ', trim(meshfile)
    if (mesh_only) stop
  end if

  ! ---- channels and potential
  ! the pair blocks have to cover the channels of the solver, of the output and of the three-nucleon force
  call setup_blocks(max(j12max, jout, tnf_jmax), 99)
  call fad_channels(j12max, l12max, lammax, lsummax, t32)
  call pot_setup(trim(pot), trim(potfile), twoMT_in, npm, pm, wpm, coulomb, 6, j12max, &
                 pot_model(vscale=vscale, cd_like=cd_like, rcoul=rcoul, coul_scale=coul_scale, mtv_va=mtv_va, &
                           mtv_vr=mtv_vr, mt13_vat=mt13_vat, mt13_vas=mt13_vas, mt13_vr=mt13_vr, mt_mua=mt_mua, &
                           mt_mur=mt_mur, og_vpi=og_vpi, og_mu=og_mu, og_b=og_b, og_vr=og_vr, og_kr=og_kr, og_vt=og_vt, &
                           og_kt=og_kt, og_vs=og_vs, og_ks=og_ks, og_vodd=og_vodd, og_kodd=og_kodd, og_vls=og_vls, &
                           og_kls=og_kls))
  ! fad_channels leaves out the channels with l > l12max; the potential in these partial waves is removed as well, because
  ! it would still act in the t-matrix of the coupled blocks
  call pot_restrict(l12max, j12max)
  if (cib_np) call pot_np_in_all_pairs()
  if (tensor_sign < 0) then
    call pot_reverse_tensor()
    write (*, '(a)') ' DIAGNOSTIC: sign of the tensor coupling reversed'
  end if
  write (*, '(a,i4,a,i4,a,i4)') ' Faddeev channels:', fset%nch, ' (space-spin channels:', fset%nss, '), groups:', fset%ngrp
  call two_body_report(6, e2b)
  call fad_init(npm, pm, wpm, nqm, qm, wqm, twoMT_in, smooth_interp)

  ! ---- permutation operator on the solver meshes
  t0 = omp_get_wtime()
  call fad_perm(nx, interp_mode)
  t1 = omp_get_wtime()
  write (*, '(a,f8.2,a,f8.1,a)') ' permutation operator set up in', t1 - t0, ' s (', &
    8.0e-6_dp * size(pff%b), ' MB)'

  ! ---- three-nucleon force
  if (tnf) then
    call fad_tnf_channels(tnf_jmax, tnf_lammax, tnf_lsummax, t32, nx, interp_mode)
    t0 = omp_get_wtime()
    call tnf_init(tnf_lambda, tnf_c1, tnf_c3, tnf_c4, tnf_cd, tnf_ce, np, p, wp, nq, q, wq, &
                  tset%nch, chq(tset, 1), chq(tset, 2), chq(tset, 3), chq(tset, 4), chq(tset, 5), chq(tset, 6), chq(tset, 7), &
                  fset%nch, chq(fset, 1), chq(fset, 2), chq(fset, 3), chq(fset, 4), chq(fset, 5), chq(fset, 6), chq(fset, 7), &
                  twoMT)
    write (*, '(a,i4,a,f8.2,a)') ' three-nucleon force initialised (', tset%nch, ' input channels) in', &
      omp_get_wtime() - t0, ' s'
  end if

  ! ---- energy search: secant iteration on eta(E) = 1
  ! start vector with the threshold behaviour p^l q^lam; every later energy starts from the last eigenvector
  allocate (psi(np, nq, fset%nch))
  do k = 1, fset%nch
    a = fset%ch_ss(k)
    do i = 1, nq
      psi(:, i, k) = p**fset%l(a) * q(i)**fset%lam(a) / ((1.0_dp + p**2)**(2 + fset%l(a) / 2) &
        * (1.0_dp + q(i)**2)**(2 + fset%lam(a) / 2))
    end do
  end do
  write (*, '(a)') ' energy search:   E (MeV)            eta          Arnoldi steps   residual    time (s)'
  call eta_of_e(e1, etaa); ea = e1
  call eta_of_e(e2, etab); eb = e2
  slope = 0.0_dp; flat = .false.
  if (abs(eb - ea) >= etol) slope = abs((etab - etaa) / (eb - ea))
  do it = 1, itmax
    ! flat: the line through the last two points has no zero, or one that is farther than stepmax away
    flat = abs(etab - etaa) * stepmax <= abs((1.0_dp - etab) * (eb - ea))
    if (flat) exit
    ! zero of the straight line through the last two points (E, eta - 1)
    enew = eb + (1.0_dp - etab) * (eb - ea) / (etab - etaa)
    ea = eb; etaa = etab
    eb = enew
    call eta_of_e(eb, etab)
    nstep = it
    if (abs(eb - ea) < etol) exit
    slope = abs((etab - etaa) / (eb - ea))
  end do
  etatol = max(etol * slope, 100.0_dp * atol)
  enorm = eb
  write (*, '(a,f14.7,a,es10.2,a,i5)') ' E =', enorm, ' MeV   (eta - 1 =', etab - 1.0_dp, '),  kernel applications:', nkernel
  if (.not. abs(etab - 1.0_dp) < etatol) then
    write (line, '(a,i0,a,i0,a,es9.2,a,es9.2)') 'not converged: energy search ended after ', nstep, ' steps (itmax = ', itmax, &
      ') with |eta - 1| =', abs(etab - 1.0_dp), ', tolerance', etatol
    if (flat) line = trim(line)//', no zero of the line through the last two energies'
    call warn(line)
  end if
  if (.not. arn_ok) then
    write (line, '(a,i0,a,i0,a,es9.2,a,es9.2)') 'not converged: Arnoldi iteration at the last energy ended after ', niter, &
      ' steps (kmax = ', kmax, ') with the residual', resid, ', tolerance', 100.0_dp * atol
    call warn(line)
  end if
  if (.not. enorm < 0.0_dp) then
    write (line, '(a,f16.6,a)') 'not a bound state: E =', enorm, ' MeV is not negative'
    call warn(line)
  else if (.not. enorm < e2b) then
    write (line, '(a,f16.6,a,f16.6,a)') 'not a bound state: E =', enorm, ' MeV is not below the two-body bound state at', &
      e2b, ' MeV'
    call warn(line)
  end if

  ! ---- full wave function in the Faddeev channels, normalisation, expectation values
  allocate (chi(np, nq, fset%nch), big(np, nq, fset%nch), vpsi(np, nq, fset%nch))
  call papply(pff, psi, chi, g0, g0)
  big = psi + chi
  ! 3 <psi|Psi> = <Psi|Psi> summed over all partial waves; sign: 3S1 channel with lam = 0, T = 1/2 positive at the
  ! smallest momenta
  norm_f = 3.0_dp * dotw(psi, big)
  if (.not. norm_f > 0.0_dp) then
    ! possible only far from a solution: the norm is that of an antisymmetric function up to the errors of P
    call warn('not converged: 3 <psi|Psi> is not positive, its absolute value is used for the normalisation')
    norm_f = max(abs(norm_f), tiny(1.0_dp))
  end if
  psi = psi / sqrt(norm_f)
  k = find_channel(fset, 0, 1, 1, 0, 1, 1)
  if (k == 0) k = 1
  sgn = sign(1.0_dp, psi(1, 1, k))
  psi = sgn * psi
  call papply(pff, psi, chi, g0, g0)
  big = psi + chi
  norm_f = dotw(big, big)
  ! <T> = 3 <psi|H0|Psi>,  H0 = (hbar^2/m) (p^2 + 3 q^2/4)
  ekin = 0.0_dp
  do k = 1, fset%nch
    do i = 1, nq
      ekin = ekin + 3.0_dp * hb2m * sum(wpq(:, i) * (p**2 + 0.75_dp * q(i)**2) * psi(:, i, k) * big(:, i, k))
    end do
  end do
  ! three equal pairs: <V> = 3 <Psi|V_12|Psi> in the Faddeev channels
  call vnn_apply(fset, big, vpsi, 1)
  evs = 3.0_dp * dotw(big, vpsi)
  call vnn_apply(fset, big, vpsi, 2)
  evc = 3.0_dp * dotw(big, vpsi)
  call vnn_apply(fset, big, vpsi, 3)
  ev1s0 = 3.0_dp * dotw(big, vpsi)
  ev3 = 0.0_dp
  if (use_tnf) then
    allocate (bigt(np, nq, tset%nch), w3(np, nq, fset%nch))
    call tnf_wave(psi, chi, bigt)
    call tnf_apply(bigt, w3)
    ev3 = 3.0_dp * dotw(big, w3)
    deallocate (bigt, w3)
  end if
  write (*, '(a)') ' expectation values with Psi = (1 + P) psi, normalised to 3 <psi|Psi> = 1:'
  write (*, '(a,f14.7)') '   <Psi|Psi> in the Faddeev channels      ', norm_f
  write (*, '(a,f14.6,a)') '   <T> = 3 <psi|H0|Psi>                   ', ekin, ' MeV'
  write (*, '(a,f14.6,a)') '   <V_NN> strong                          ', evs, ' MeV'
  write (*, '(a,f14.6,a)') '   <V_C>  pp Coulomb                      ', evc, ' MeV'
  write (*, '(a,f14.6,a)') '   (part of <V_NN>: 1S0, pp or nn pair    ', ev1s0, ' MeV)'
  write (*, '(a,f14.6,a)') '   <V_3N> = 3 <Psi|V^(3)|Psi>             ', ev3, ' MeV'
  write (*, '(a,f14.6,a)') '   <H>                                    ', ekin + evs + evc + ev3, ' MeV'
  write (*, '(a,f14.6,a)') '   E                                      ', enorm, ' MeV'
  write (*, '(a,f14.6,a)') '   <H> - E                                ', (ekin + evs + evc + ev3 - enorm) * 1000.0_dp, ' keV'
  write (*, '(a,f14.6,a)') '   E - <T>  (potential energy from E)     ', enorm - ekin, ' MeV'

  ! ---- the same expectation values with an independent discretisation of P (other angular points, other
  !      interpolation, psi itself interpolated): with the P of the kernel <H> = E holds identically
  if (check_h) then
    call perm_setup(palt, fset, np, p, nq, q, fset, np, p, nq, q, nx_alt, interp_alt)
    call perm_apply(palt, psi, chi)
    big = psi + chi
    n_alt = 3.0_dp * dotw(psi, big)
    t_alt = 0.0_dp
    do k = 1, fset%nch
      do i = 1, nq
        t_alt = t_alt + 3.0_dp * hb2m * sum(wpq(:, i) * (p**2 + 0.75_dp * q(i)**2) * psi(:, i, k) * big(:, i, k))
      end do
    end do
    call vnn_apply(fset, big, vpsi, 1)
    v_alt = 3.0_dp * dotw(big, vpsi)
    call vnn_apply(fset, big, vpsi, 2)
    v_alt = v_alt + 3.0_dp * dotw(big, vpsi)
    if (use_tnf) then
      allocate (bigt(np, nq, tset%nch), w3(np, nq, fset%nch))
      ! with separate channels of the three-nucleon force tnf_wave still uses the P of the solver, not palt
      if (tnf_same) then
        bigt = big
      else
        call tnf_wave(psi, chi, bigt)
      end if
      call tnf_apply(bigt, w3)
      v_alt = v_alt + 3.0_dp * dotw(big, w3)
      deallocate (bigt, w3)
    end if
    write (*, '(a,i3,a,i2,a)') ' independent discretisation of P (nx =', nx_alt, ', interpolation mode', interp_alt, &
      ', psi interpolated directly):'
    write (*, '(a,f14.9)') '   3 <psi|Psi>                            ', n_alt
    write (*, '(a,f14.6,a)') '   <T>                                    ', t_alt / n_alt, ' MeV'
    write (*, '(a,f14.6,a)') '   <V>                                    ', v_alt / n_alt, ' MeV'
    write (*, '(a,f14.6,a)') '   <H> - E                                ', ((t_alt + v_alt) / n_alt - enorm) * 1000.0_dp, ' keV'
    ! chi and big again with the P of the kernel
    call papply(pff, psi, chi, g0, g0)
    big = psi + chi
  end if

  if (full_wf) then
    ! ---- full wave function on the output meshes in the output channels
    npo = npo1 + npo2; nqo = nqo1 + nqo2
    allocate (po(npo), wpo(npo), qo(nqo), wqo(nqo), wpqo(npo, nqo), g0o(npo, nqo))
    call radial_mesh(npo1, npo2, poa, pob, poc, po, wpo)
    call radial_mesh(nqo1, nqo2, qoa, qob, qoc, qo, wqo)
    do i = 1, nqo
      wpqo(:, i) = wpo * po**2 * wqo(i) * qo(i)**2
      g0o(:, i) = 1.0_dp / (enorm - hb2m * (po**2 + 0.75_dp * qo(i)**2))
    end do
    ! Psi = P psi + psi: P leads from the solver meshes directly to the output meshes, psi itself is interpolated
    call build_chset(oset, jout, 99, lamout, lsumout, .true.)
    t0 = omp_get_wtime()
    call perm_setup(pfo, fset, np, p, nq, q, oset, npo, po, nqo, qo, nxo, interp_mode)
    allocate (psio(npo, nqo, oset%nch), tmp(npo, nqo, oset%nch))
    call papply(pfo, psi, psio, g0, g0o)
    ! as in papply: (E - H0) psi is smoother than psi
    if (smooth_interp) then
      do k = 1, fset%nch
        chi(:, :, k) = psi(:, :, k) / g0
      end do
      call remesh(fset, np, p, nq, q, chi, oset, npo, po, nqo, qo, tmp, interp_mode)
      do k = 1, oset%nch
        tmp(:, :, k) = g0o * tmp(:, :, k)
      end do
    else
      call remesh(fset, np, p, nq, q, psi, oset, npo, po, nqo, qo, tmp, interp_mode)
    end if
    psio = psio + tmp
    write (*, '(a,i4,a,i3,a,i3,a,i4,a,f7.2,a)') ' full wave function on the output meshes (', npo, ' x', nqo, ', nx =', nxo, &
      ',', oset%nch, ' channels) in', omp_get_wtime() - t0, ' s'
    ! norm, weight of T = 3/2 and kinetic energy <Psi|H0|Psi> in the output channels
    norm_o = 0.0_dp; ekin_o = 0.0_dp; pt32 = 0.0_dp
    do k = 1, oset%nch
      norm_o = norm_o + sum(wpqo * psio(:, :, k)**2)
      if (oset%ch_twoT(k) == 3) pt32 = pt32 + sum(wpqo * psio(:, :, k)**2)
      do i = 1, nqo
        ekin_o = ekin_o + hb2m * sum(wpqo(:, i) * (po**2 + 0.75_dp * qo(i)**2) * psio(:, i, k)**2)
      end do
    end do
    call ls_probs(oset, npo, nqo, wpqo, psio, pls, psym)
    call radii(oset, twoMT, npo, po, wpo, nqo, qo, wqo, psio, rp, rn, zp, zn)
    write (*, '(a,i2,a,i2,a,i2,a)') ' properties of Psi in the output basis (j <=', jout, ', lam <=', lamout, ', l + lam <=', &
      lsumout, '):'
    write (*, '(a,f14.7)') '   <Psi|Psi>                              ', norm_o
    write (*, '(a,f14.6,a)') '   <Psi|H0|Psi>                           ', ekin_o, ' MeV'
    write (*, '(a,f14.6,a)') '   (<Psi|H0|Psi> + <V>) / <Psi|Psi>       ', (ekin_o + evs + evc + ev3) / norm_o, ' MeV'
    write (*, '(a,f12.5,a)') '   P(L=0) total                           ', 100 * sum(pls(0, :, :)), ' %'
    write (*, '(a,f12.5,a)') '   P_S  (L=0, symmetric space part)       ', 100 * psym, ' %'
    write (*, '(a,f12.5,a)') "   P_S' (L=0, rest)                       ", 100 * (sum(pls(0, :, :)) - psym), ' %'
    write (*, '(a,f12.5,a)') '   P_P  (L=1)                             ', 100 * sum(pls(1, :, :)), ' %'
    write (*, '(a,f12.5,a)') '   P_D  (L=2)                             ', 100 * sum(pls(2, :, :)), ' %'
    write (*, '(a,es14.5,a)') '   P(T=3/2)                               ', 100 * pt32, ' %'
    write (*, '(a,f12.5,a,f10.6,a)') '   point proton radius                    ', rp, ' fm   (3 <Pi_p> =', zp, ')'
    write (*, '(a,f12.5,a,f10.6,a)') '   point neutron radius                   ', rn, ' fm   (3 <Pi_n> =', zn, ')'

    ! ---- antisymmetry of Psi evaluated in three dimensions
    if (check3d > 0) then
      ! fixed seed; components of k1 and k2 between -0.8 and 0.8 fm^-1, k3 = -k1 - k2
      call random_seed(size=k)
      call random_seed(put=[(4711 + 13 * i, i=1, k)])
      dmax = 0.0_dp; amax = 0.0_dp
      do ipt = 1, check3d
        call random_number(rr)
        k1 = 1.6_dp * (rr(1:3) - 0.5_dp); k2 = 1.6_dp * (rr(4:6) - 0.5_dp); k3 = -k1 - k2
        twoM = 1; if (rr(7) > 0.5_dp) twoM = -1
        call eval3d(oset, npo, po, nqo, qo, psio, k1, k2, k3, twoM, twoMT, c123, interp_mode)
        call eval3d(oset, npo, po, nqo, qo, psio, k1, k3, k2, twoM, twoMT, c132, interp_mode)
        call eval3d(oset, npo, po, nqo, qo, psio, k3, k2, k1, twoM, twoMT, c321, interp_mode)
        call eval3d(oset, npo, po, nqo, qo, psio, k2, k3, k1, twoM, twoMT, c231, interp_mode)
        ! momenta, spins and isospins are permuted together: Psi changes sign under the exchange of two nucleons and is
        ! unchanged under a cyclic permutation
        do m3 = 1, -1, -2
          do m2 = 1, -1, -2
            do m1 = 1, -1, -2
              do t3i = 1, -1, -2
                do t2i = 1, -1, -2
                  do t1i = 1, -1, -2
                    amax = max(amax, abs(c123(istate(m1, m2, m3), istate(t1i, t2i, t3i))))
                    dev = abs(c123(istate(m1, m2, m3), istate(t1i, t2i, t3i)) + c132(istate(m1, m3, m2), istate(t1i, t3i, t2i)))
                    dmax = max(dmax, dev)
                    dev = abs(c123(istate(m1, m2, m3), istate(t1i, t2i, t3i)) + c321(istate(m3, m2, m1), istate(t3i, t2i, t1i)))
                    dmax = max(dmax, dev)
                    dev = abs(c123(istate(m1, m2, m3), istate(t1i, t2i, t3i)) - c231(istate(m2, m3, m1), istate(t2i, t3i, t1i)))
                    dmax = max(dmax, dev)
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      write (*, '(a,i5,a)') ' antisymmetry in three dimensions (', check3d, ' random momentum sets, all spin-isospin components):'
      write (*, '(a,es10.3,a,es10.3,a,es10.3)') '   max |Psi(perm) -+ Psi| =', dmax, ',  max |Psi| =', amax, &
        ',  ratio =', dmax / amax
    end if
    if (check_p) then
      call perm_setup(poo, oset, npo, po, nqo, qo, oset, npo, po, nqo, qo, nxo, interp_mode)
      call papply(poo, psio, tmp, g0o, g0o)
      dmax = 0.0_dp
      do k = 1, oset%nch
        dmax = dmax + sum(wpqo * (tmp(:, :, k) - 2.0_dp * psio(:, :, k))**2)
      end do
      write (*, '(a,es10.3,a,es10.3)') ' P Psi = 2 Psi in the output basis:  ||P Psi - 2 Psi|| / ||2 Psi|| =', &
        sqrt(dmax / (4.0_dp * norm_o)), ',  max |P Psi - 2 Psi| =', maxval(abs(tmp - 2.0_dp * psio))
    end if

    if (write_files) then
      ! energies in the header: E, <T>, <V_NN> with the Coulomb force, <V_3N>, the same in both files
      call write_wf(trim(prefix)//'_faddeev.wf', twoMT, np, p, wp, nq, q, wq, fset, psi, enorm, ekin, evs + evc, ev3)
      call write_wf(trim(prefix)//'_full.wf', twoMT, npo, po, wpo, nqo, qo, wqo, oset, psio, enorm, ekin, evs + evc, ev3)
      open (newunit=u, file=part_name(trim(prefix)//'_channels.txt'), status='replace', action='write')
      call write_channel_table(fset, u, 'channels of the Faddeev component ('//trim(prefix)//'_faddeev.wf)')
      call write_channel_table(oset, u, 'channels of the full wave function ('//trim(prefix)//'_full.wf)')
      close (u)
      call rename_file(part_name(trim(prefix)//'_channels.txt'), trim(prefix)//'_channels.txt')
      write (*, '(a,a,a)') ' files written: ', trim(prefix), '_faddeev.wf, _full.wf, _channels.txt'
    end if
  end if
  write (*, '(a,f9.2,a)') ' total time', omp_get_wtime() - tstart, ' s'
  do i = 1, nwarn
    write (*, '(2a)') ' WARNING: ', trim(warnings(i))
    write (error_unit, '(2a)') ' WARNING: ', trim(warnings(i))
  end do

contains

  !> Prints a warning and keeps it for the end of the output, where all of them are printed again.
  subroutine warn(text)
    character(*), intent(in) :: text
    write (*, '(2a)') ' WARNING: ', trim(text)
    nwarn = nwarn + 1
    warnings(nwarn) = text
  end subroutine warn

  !> Prints which three-nucleon force is linked to the program and, if it is used, its constants.
  subroutine report_tnf()
    character(80) :: name
    select case (tnf_file)
    case ('tnf_dummy.f90'); name = 'test force c_E V_NN(12)'
    case ('tnf_mod.f90'); name = 'N2LO'
    case default; name = 'module tnf_mod'
    end select
    write (*, '(6a)') ' three-nucleon force linked: ', trim(name), ' (', tnf_file, ')', trim(merge(', used    ', ', not used', tnf))
    if (.not. tnf) return
    write (*, '(a,f8.2,a,3f9.4,a,f9.5,a,f10.6)') '   Lambda =', tnf_lambda, ' MeV,  c1 c3 c4 =', tnf_c1, tnf_c3, tnf_c4, &
      ' GeV^-1,  c_D =', tnf_cd, ',  c_E =', tnf_ce
    if (tnf_file == 'tnf_dummy.f90') call warn('the three-nucleon force is the test force c_E V_NN(12) of tnf_dummy.f90, ' &
      //'Lambda, c_i and c_D have no effect')
  end subroutine report_tnf

  !> Column iq of the channel table: 1 l, 2 s, 3 j, 4 t, 5 lam, 6 2I, 7 2T.
  function chq(set, iq) result(v)
    type(chset_t), intent(in) :: set
    integer, intent(in) :: iq
    integer :: v(set%nch), kk, aa
    do kk = 1, set%nch
      aa = set%ch_ss(kk)
      select case (iq)
      case (1); v(kk) = set%l(aa)
      case (2); v(kk) = set%s(aa)
      case (3); v(kk) = set%j(aa)
      case (4); v(kk) = set%t(aa)
      case (5); v(kk) = set%lam(aa)
      case (6); v(kk) = set%twoI(aa)
      case (7); v(kk) = set%ch_twoT(kk)
      end select
    end do
  end function chq

  !> Largest real eigenvalue eta of the Faddeev kernel at the energy e in MeV (t matrix, then Arnoldi iteration); prints
  !> one line.  psi of the program is the start vector and returns the eigenvector; niter, resid and arn_ok of the program
  !> return the steps, the residual and the convergence of the Arnoldi iteration.
  subroutine eta_of_e(e, etav)
    real(dp), intent(in) :: e
    real(dp), intent(out) :: etav
    real(dp) :: ta
    ta = omp_get_wtime()
    call tmatrix(e)
    call arnoldi(psi, etav, kmax, atol, niter, resid, arn_ok)
    write (*, '(a,f16.8,f18.10,i10,es16.2,f10.2)') '               ', e, etav, niter, resid, omp_get_wtime() - ta
  end subroutine eta_of_e
end program fad3n
