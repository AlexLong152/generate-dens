!> Ground state of A nucleons, split n | A - n into n = nact active nucleons and A - n spectators (3 <= n <= A),
!> solved directly for the amplitude Phi_n.  6Li as 3 | 3 is the case the program was written for and the default;
!> 4He is 3 | 1, 8Be 4 | 4, 10B 5 | 5.
!>
!>   phi3_solve INPUT        INPUT: namelist &run (examples: solve.nml in the work folders of generateDens.py)
!>
!> Namelist: ma, nact, twoJ, par (0: +, 1: -), twoT: A, n, 2J, parity, 2T; ntot: the cut N <= ntot of the model space;
!> omega: oscillator energy (MeV); fpot, wcoul, srg1, srg3: the forces, as fpot, wcoul, pre of h3_build; cfpdir,
!> towerdir: folders of the three-nucleon blocks and of the tables; out: prefix OUT of the files written; refphi, eref:
!> file of Phi_n and energy (MeV) to compare with; nlanc: largest number of Lanczos steps; every: steps between two
!> tests of the convergence; tol: residual in MeV at which the iteration stops; cache: the coefficients of the step are
!> kept (ctx_cache of step3); the others are explained below.
!>
!> V: arrays Phi_n(a | s, n_r l_r) with a, s antisymmetric states of n and of A - n nucleons (modules phiamp, step3).
!> S: successor step Phi_n -> Phi_(n+1) with projection on antisymmetric states of n + 1 nucleons.
!> Q = S^T S has the eigenvalues
!>   Q_k = 1 - k (A - k + 1) / ((n + 1)(A - n)),  k = 0 .. min(n, A - n),
!> on V (k labels the representations of S_A with two columns, [2^k 1^(A-2k)], that occur in V; Q = (1 - X/(A-n))/(n+1)
!> with X the sum of the exchanges between active nucleons and spectators).  Q_0 = 1 is the space of the antisymmetric
!> A-nucleon states, and the projector on it is  P = prod_(k>=1) (Q - Q_k)/(1 - Q_k)  (n = 3, A = 6: 1, 1/2, 1/6, 0 and
!> P = Q (1 - 2Q)(1 - 6Q) / 5;  A = 5: 1, 3/8, 0;  A = 7: 1, 9/16, 1/4, 1/16).  On that space
!>   H = C(A,n) P (h_n x 1) P,
!> h_n: cluster Hamiltonian of the n active nucleons.  h_3 is the three-nucleon cluster Hamiltonian of h3mod.f90, and
!>   h_(m+1) = (m + 1)/(A - m) B^T (h_m x 1) B   (op_lift_tri of h3mod.f90, B: table of level m + 1),
!> so that the sum of h_n over the clusters of n nucleons is the sum of h_3 over the triples.  The energy does not
!> depend on n.  h_n is symmetric and couples only sectors of V that differ in N_a: it is kept as the blocks
!> (N_a, N_a') with N_a <= N_a' <= the largest N_a of its channel in V, and every lower h_m as the blocks these are
!> made of.  hlazy = .true.: h_(n-1) is kept and h_n x = n/(A - n + 1) B^T (h_(n-1) x 1) B x is formed in every
!> application (less memory, about ten times the work of H, which is small against that of P).
!> A = 2 n (swap): the exchange W of the two clusters (swap_apply of step3) commutes with Q and is (-1)^(n+k) on k, so
!>   P = (1 + (-1)^n W)/2 prod_(k even, >= 2) (Q - Q_k)/(1 - Q_k):  about half the applications of Q.
!> Tables: antisymmetric states of up to max(n, A - n) nucleons (the two clusters).  capn: only with N <= ntot minus
!> the smallest number of quanta of the other min(n, A - n) nucleons; no state of the model space has more.  capch
!> (with capn): every channel of a table level only up to the N that a sector of V (or of W, where level n + 1 has a
!> table) can reach with the lowest state of a channel of the other cluster, and the parents only as far as these
!> blocks need them (tower_caps of jtower); V, W and the energy are the same, the tables and h_n smaller.  Level
!> n + 1, where it lies above both, is used by Q only and is then the product level [n nucleons] x [nucleon] without
!> a table, antisymmetrised in Q (qrows_apply of step3; mode lanczos with cache and qrows, unless toptable = .true.).
!> A = n + 1: one spectator; Phi_(n+1) is the wave function, and only its channel (J, T) of level n + 1 is built.
!> Q has the eigenvalues 1 and 0, P = Q.  A = n: no spectator and no step; Phi_n is the wave function, V the
!> antisymmetric states of (J, T), Q = P = 1 and H = h_n.
!>
!> mode = 'dense':   Q and H as matrices (applied to unit vectors): spectrum of Q, multiplicities, P^2 - P,
!>                   lowest eigenvalues of H on the space Q = 1; also the test S^T = transpose of S.
!> mode = 'lanczos': Lanczos iteration for P H P started inside the space (vector P r); orthogonalisation: lbasis.
!> pcut:             (default .true.) inside the iteration P with the roots Q_k of k <= 3 only (and the even ones of
!>                   them with W): h_n x 1 is a sum of operators on the triples of the active cluster, and such an
!>                   operator takes an antisymmetric state into the representations k <= 3 only (the functions on
!>                   the triples of A nucleons carry the two-row representations [A-k, k], k <= 3, of S_A; times the
!>                   sign representation these are [2^k 1^(A-2k)]).  One Q per step for every A = 2 n (two for
!>                   4 | 4 and 5 | 5 and three for 6 | 6 without it); start vector and checks with the full P.
!>                   Rounding leaves parts in k > 3, which grow from step to step (about 3.6 times per step for
!>                   8Be): the last two vectors are cleaned by the factors of k > 3 first after pclean (6) steps,
!>                   then at intervals that keep these parts between 1e-13 and 1e-12; the eigenvector gets the full P.
!> lbasis:           'disk' (default) writes the Lanczos vectors to a temporary file and reads them back once for the
!>                   eigenvector; 'memory' keeps them and reorthogonalises against all of them; 'twopass'
!>                   keeps none and repeats the iteration for the eigenvector (twice the applications of P and H).
!>                   Both keep four vectors of V in memory and orthogonalise against the last two only.
!> Both: test <y, S x> = <S^T y, x> with random vectors, if level n + 1 has a table; eigenvector against a reference
!> file of Phi_n (refphi).
!> qrows:            Q with one projection per block of level n + 1 (qrows_apply of step3) instead of S^T S.
!> single:           storage in single precision of large arrays that only matrix products read; letters: t tables
!>                   (a level is converted where it is loaded for the iteration, the files stay in double precision),
!>                   h cluster Hamiltonian h_n (every block as soon as it is lifted), c coefficients of the step,
!>                   l Lanczos basis with lbasis = 'memory' (the two vectors of the recurrence stay in double precision
!>                   and the eigenvector is projected with P once more), a accepted without effect (the factorised
!>                   antisymmetrisers of the top level are small).  Every block is converted to double precision just
!>                   before its product, all sums are in double precision.  E moves by a few 1e-6 MeV, |Q phi - phi|
!>                   rises to about 1e-8.  With t or c, Q and P carry the rounding: the iteration stops at a residual
!>                   of max(tol, 1e-5 MeV), and the cleaning of pcut aims at 1e-7 .. 1e-6.  Default '': everything in
!>                   double precision.
!>
!> Files: OUT_phi.bin  the eigenvector:
!>                     int32 nact, ns;  int32 lab(7, ns);  per sector int32 d_a, d_s;  float64 m(d_a, d_s);
!>                     then the channel tables of the two clusters (phi_write_chans of phiamp)
!>                     lab: cs, N_s, n_r, l_r, 2G, ca, N_a (module phiamp).  cs and ca, the channels of the spectators
!>                     and of the active cluster, count the channels of the tower of this run.  The numbering depends
!>                     on ntot, A and T, and from four nucleons on also on capn and capch: a program that reads the
!>                     file finds the channels by the tables (phi_read_chans).
program phi3_solve
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use kinds, only: int32, int64, dp, i8
  use fastla, only: mm, tmm, symeig, scipy_dgemm_64
  use a3basis, only: a3_set_cache
  use jtower, only: tower, tower_build, tower_dev, tower_set_dir, chan_dimn, tower_caps, tower_load, tower_free, &
                    tower_single, sp
  use clusterop, only: opset, topset, topset_single
  use h3mod, only: h3_build, op_need, op_tri, op_lift_tri
  use phiamp, only: phi_find, phi_write_chans, phi_read_chans
  use sysutil, only: part_name, process_id, rename_file
  use step3, only: ctx_cache, stepctx, ctx_make, s_apply, st_apply, h_apply, swap_apply, qrows_apply
  use omp_lib, only: omp_set_num_threads
  implicit none
  integer :: ma = 6, nact = 3, twoJ = 2, par = 0, twoT = 0, ntot = 4, nlanc = 300, every = 5, nthreads = 0
  real(dp) :: omega = 24.0_dp, wcoul = 1.0_dp / 3.0_dp, tol = 1.0e-7_dp, eref = 0.0_dp
  character(400) :: fpot = '', srg1 = 'none', srg3 = 'none', out = 'out', cfpdir = 'output/cfp', towerdir = 'output/tower'
  character(400) :: refphi = '', mode = 'lanczos'
  logical :: cache = .true., swap = .true., qrows = .true., toptable = .false., capn = .true., hlazy = .false.
  logical :: capch = .true., pcut = .true.
  integer :: pclean = 6
  character(16) :: lbasis = 'disk'
  character(16) :: single = ''
  namelist /run/ ma, twoJ, par, twoT, ntot, omega, wcoul, fpot, srg1, srg3, out, cfpdir, towerdir, mode, refphi, nlanc, &
                 every, tol, eref, nthreads, cache, swap, qrows, toptable, nact, capn, hlazy, capch, pcut, lbasis, &
                 pclean, single
  type(tower) :: tw
  type(opset) :: h3, t3
  type(topset) :: hc, hl   !< hc: h_n of the iteration (hlazy: h_(n-1)); hl: next level while h is lifted
  type(stepctx) :: cx
  character(400) :: arg
  integer :: u, nfile, k, nstates, ltop, lev, n, ncap, lh
  integer, allocatable :: need(:, :)   !< (channel, level): largest N at which h of this level is used (op_need)
  real(dp) :: hfac   !< factor of h_apply: C(A,n), with hlazy also that of the last lift
  ! chcap: largest N per channel and level (tower_caps); keep: levels whose matrices B the iteration reads
  integer, allocatable :: seed(:), chcap(:, :, :, :), keep(:)
  integer(i8) :: nv, nw
  ! fac = C(A,n), wsign = (-1)^n
  real(dp) :: fac, x1, x2, tq0, tq1, wsign
  ! roots Q_k of the projector: qk all k >= 1; qp in use by p_apply; qfull of the full P; qi of P inside the iteration;
  ! qh those with k > 3 (clean_apply)
  real(dp), allocatable :: x(:), y(:), z(:), phi(:), cx_tmp(:), qk(:), qp(:), qz(:), qi(:), qfull(:), qh(:)
  ! stab, sham, scoef, sbas: single holds t, h, c, l
  logical :: useswap, prodtop, stab, sham, scoef, sbas
  character(200) :: smsg, warning = ''           ! warning: the vector is not a converged bound state (lanczos)
  real(dp) :: e0
  integer(int64) :: c0, c1, cs, rate
  call get_command_argument(1, arg)
  open (newunit=u, file=trim(arg), status='old', action='read')
  read (u, nml=run)
  close (u)
  if (nthreads > 0) call omp_set_num_threads(nthreads)
  if (nact < 3 .or. nact > ma) error stop 'phi3_solve: nact = 3 .. A (the Hamiltonian is a sum over the triples)'
  if (verify(trim(single), 'thcal') /= 0) error stop 'phi3_solve: single takes the letters t, h, c, a, l'
  stab = index(single, 't') > 0; sham = index(single, 'h') > 0; scoef = index(single, 'c') > 0
  sbas = index(single, 'l') > 0 .and. trim(lbasis) == 'memory'
  call system_clock(c0, rate)
  call a3_set_cache(cfpdir); call tower_set_dir(towerdir)
  ! eigenvalues of Q other than 1
  n = nact
  allocate (qk(min(n, ma - n)))
  do k = 1, size(qk)
    qk(k) = 1.0_dp - real(k * (ma - k + 1), dp) / real((n + 1) * (ma - n), dp)
  end do
  ! A = 2 n: the exchange W of the two clusters is (-1)^(n+k) on the representation k and (-1)^n on the nucleus, so
  ! that (1 + (-1)^n W)/2 removes the odd k and the polynomial in Q needs the roots Q_k of the even k >= 2 only (qp)
  useswap = swap .and. ma == 2 * n
  wsign = merge(1.0_dp, -1.0_dp, mod(n, 2) == 0)
  if (useswap) then
    qp = [qk(2:size(qk):2)]
  else
    qp = qk
  end if
  ! inside the iteration, P acts on P (h_n x 1) P x, which has no part in the representations k > 3 (pcut): the
  ! roots of k <= 3 (qi) suffice there
  if (pcut) then
    if (useswap) then
      qi = [qk(2:min(3, size(qk)):2)]
    else
      qi = [qk(1:min(3, size(qk)))]
    end if
  else
    qi = qp
  end if
  qfull = qp
  ! the roots left out (k > 3): rounding puts small parts there, which P (h_n x 1) grows from step to step; every
  ! pclean steps the last two vectors are cleaned by the factors of these roots
  if (useswap) then
    qh = [qk(4:size(qk):2)]      ! constructors: gfortran leaves qh unallocated for an empty section
  else
    qh = [qk(4:size(qk))]
  end if
  if (.not. pcut) qh = [qk(1:0)]
  ! Tables are needed for the active cluster (level n) and for the spectators (level A - n).  Level n + 1 above both
  ! is used by Q only: in the Lanczos mode with the kept coefficients it is the product level, [n nucleons] x
  ! [nucleon], antisymmetrised in Q (qrows_apply of step3), and has no table unless toptable = .true.
  ltop = max(n + 1, ma - n); if (ma == n) ltop = n
  prodtop = ma > n .and. n + 1 > ma - n .and. .not. toptable .and. cache .and. qrows .and. trim(mode) == 'lanczos'
  ! number of clusters of n nucleons, C(A,n)
  fac = 1.0_dp
  do k = 1, n
    fac = fac * (ma - n + k) / k
  end do
  write (*, '(a,i2,a,i2,a,i2,a,i2,a,a,a,i2,a,i3,a,f7.2,a,a)') ' A =', ma, ' = ', n, ' active + ', ma - n, ' spectators, J = ', &
    twoJ, '/2', '+-'(par + 1:par + 1), ', T = ', twoT, '/2, N <=', ntot, ', omega =', omega, ' MeV, mode ', trim(mode)
  ! ---- tower: levels 1 .. ltop with the isospins of the A-nucleon tower, then A for the step.  The largest cluster
  !      with a table has ltop nucleons (ltop - 1 below a product level); the other nucleons carry at least nzero
  !      quanta, which caps its N and that of its parents (ncap)
  ncap = ntot - nzero(ma - merge(ltop - 1, ltop, prodtop))
  if (.not. capn) ncap = ntot
  ! capch: the largest N of every channel separately (tower_caps)
  if (capn .and. capch .and. ma > n .and. ltop > 3) then
    call tower_caps(ma, n, twoJ, par, twoT, ntot, ltop, prodtop, chcap)
  else
    allocate (chcap(0:2 * ntot + ltop, 0:1, 0:ltop, 0:ltop)); chcap = ntot
  end if
  ! Matrices B in memory during the iteration: those the step reads, the spectators (level A - n, both directions of
  ! the step) and level n + 1 (the projection on its antisymmetric states), or for a product level n + 1 its parents,
  ! level n (the antisymmetriser, apply_a).  The tables are built with release = .true.: a level is in memory only
  ! while the level above is computed, while it lifts the cluster Hamiltonian, and (keep) from then on.
  if (ma == n) then
    allocate (keep(0))
  else
    keep = [ma - n, merge(n, n + 1, prodtop)]
  end if
  if (ltop == 3) then
    call tower_build(tw, 3, twoT, ntot, .true.)
  else if (ltop == ma) then
    ! the top level is the nucleus: its channel only
    call tower_build(tw, ltop, twoT, ntot, .true., twoJ, par, product=prodtop, ncap=ncap, chcap=chcap, release=.true.)
  else
    call tower_build(tw, ltop, twoT + ma - ltop, ntot, .true., product=prodtop, ncap=ncap, chcap=chcap, release=.true.)
  end if
  nstates = 0
  do k = 1, tw%lev(ltop)%nch
    nstates = nstates + tw%lev(ltop)%c(k)%d
  end do
  tw%amax = ma
  call stage('tables')
  write (*, '(a,i2,a,i9,a,i2,a,i9,a,es9.2)') '    states: level', n, ':', sum(tw%lev(n)%c(1:tw%lev(n)%nch)%d), ', level', ltop, &
    ':', nstates, '; largest deviation of the antisymmetrisers', tower_dev
  ! ---- spaces (before the cluster Hamiltonian: V tells which blocks of h_n are used); they need the row groups and
  !      dimensions of the tables only, not the matrices B
  call ctx_make(tw, twoJ, par, twoT, cx, n)
  nv = cx%v%dim; nw = 0
  if (nv == 0) error stop 'phi3_solve: no state with these quantum numbers in the model space'
  if (cx%step) then
    nw = cx%w%dim
    write (*, '(a,i10,a,i8,a,i10,a,i8,a)') '    dim V (Phi_n)', nv, ' (', cx%v%ps%ns, ' sectors), dim W (Phi_n+1)', nw, ' (', &
      cx%w%ps%ns, ' sectors)'
  else
    write (*, '(a,i10,a,i8,a)') '    dim V (Phi_n)', nv, ' (', cx%v%ps%ns, ' sectors); all nucleons active: no step, P = 1'
  end if
  call stage('spaces V and W')
  ! ---- h3, and the cluster Hamiltonian of the n active nucleons from it:
  !      sum over the triples of h3 = sum over the clusters of m + 1 nucleons of (m + 1)/(A - m) B^T (h_m x 1) B.
  !      h_n is symmetric and acts between the sectors of V that differ only in N_a: kept are the blocks
  !      N_a <= N_a' <= need(c), need(c) the largest N_a of channel c in V, and at the levels below the blocks these
  !      are made of (op_need).  hlazy: h_(n-1) only, h_n applied as B^T (h_(n-1) x 1) B in h_apply.
  call h3_build(tw, ma, omega, fpot, wcoul, [srg1, srg3], h3, t3, nfile)
  write (*, '(a,a)') '    NN potential ', trim(fpot)
  write (*, '(a,i4,a,i4,a,f7.4)') '    three-nucleon channels:', tw%lev(3)%nch, ', with a three-nucleon file:', nfile, &
    ', Coulomb weight', wcoul
  lh = n; if (hlazy .and. n > 3) lh = n - 1
  allocate (need(maxval(tw%lev(3:n)%nch), 3:n)); need = -1
  do k = 1, cx%v%ps%ns
    need(cx%v%ps%lab(6, k), n) = max(need(cx%v%ps%lab(6, k), n), cx%v%ps%lab(7, k))
  end do
  do lev = n - 1, 3, -1
    call op_need(tw, lev, need(:, lev + 1), need(:, lev))
  end do
  call op_tri(tw, 3, h3, need(:, 3), hc)
  deallocate (h3%c, t3%c)
  ! the table of level m + 1 is in memory for its lift only, unless the iteration reads it (keep).  single with t:
  ! a kept level is read in single precision already for its lift (h_(m+1) then carries the rounding of the table,
  ! and the level is never in memory in double precision), the other kept levels as they are read for the
  ! iteration; single with h: the blocks of the last lift go to single precision one by one, as they are made
  do lev = 3, lh - 1
    call tower_load(tw, lev + 1, stab .and. any(keep == lev + 1))
    call op_lift_tri(tw, lev, real(lev + 1, dp) / real(ma - lev, dp), hc, need(:, lev + 1), hl, single=sham .and. lev == lh - 1)
    call move_alloc(hl%c, hc%c); hc%n = hl%n
    if (.not. any(keep == lev + 1)) call tower_free(tw, lev + 1)
  end do
  if (sham .and. lh == 3) call topset_single(hc)
  do k = 1, size(keep)
    call tower_load(tw, keep(k), stab)
  end do
  if (lh < n) call tower_load(tw, n, stab)
  if (stab) then
    ! the levels below 4 are never released; they are small but read by the step as well
    do lev = 1, min(3, ltop)
      call tower_single(tw, lev)
    end do
  end if
  if (len_trim(single) > 0) then
    smsg = ''
    if (stab) smsg = trim(smsg) // ' tables'
    if (sham) smsg = trim(smsg) // ' h_n'
    if (scoef) smsg = trim(smsg) // ' coefficients'
    if (sbas) smsg = trim(smsg) // ' Lanczos-basis'
    if (index(single, 'a') > 0) smsg = trim(smsg) // '; a has no effect'
    if (index(single, 'l') > 0 .and. .not. sbas) smsg = trim(smsg) // '; l acts with lbasis = memory only'
    write (*, '(a,a)') '    kept in single precision:', trim(smsg)
  end if
  ! hlazy: h_apply makes the last lift and needs its factor n/(A - n + 1)
  hfac = fac
  if (lh < n) hfac = fac * real(n, dp) / real(ma - n + 1, dp)
  write (*, '(a,i2,a,f10.1,a,f10.1,a,f10.1,a)') '    cluster Hamiltonian of level', lh, ':', op_mb(hc), &
    ' MB kept (full matrices', full_mb(lh, .false.), ' MB, upper triangles of all blocks', full_mb(lh, .true.), ' MB)'
  call stage('cluster Hamiltonian')
  ! ---- adjoint test with random vectors
  ! fixed seed: every run draws the same test and start vectors
  call random_seed(size=k)
  allocate (seed(k)); seed = [(12345 + 7 * u, u = 1, k)]
  call random_seed(put=seed)
  allocate (x(nv), z(nv), phi(nv))
  call random_number(x); x = x - 0.5_dp
  if (cx%step .and. .not. prodtop) then
    allocate (y(nw), cx_tmp(nw))
    call random_number(y); y = y - 0.5_dp
  else
    ! y (dimension of W) is needed by the test of the transpose only; the same random numbers are drawn and dropped
    ! so that the start vector of the iteration does not change
    call skip_random(nw)
  end if
  if (cx%step .and. .not. prodtop) then
    call step_tests()
  else if (cx%step) then
    ! level n + 1 is the product level: S and S^T are not used one by one, Q is formed on its rows
    call ctx_cache(tw, cx, x1, x2, csingle=scoef)
    write (*, '(a,f10.1,a,f10.1,a)') '    coefficients of the step kept:', x1, ' MB; antisymmetrisers of the top level:', x2, ' MB'
    call stage('coefficients of the step')
    call system_clock(cs)
    call qrows_apply(tw, cx, x, z)
    call system_clock(c1)
    write (*, '(a,f9.3,a)') '    one application of Q:', real(c1 - cs, dp) / rate, ' s'
  end if
  if (trim(mode) == 'dense') then
    call dense()
  else
    deallocate (x, z)
    if (allocated(y)) deallocate (y)
    call lanczos(phi, e0)
    if (len_trim(refphi) > 0) call compare(phi)
    call write_phi(phi)
  end if
  call stage('end')
  ! on the screen or in the log, and on the standard error
  if (len_trim(warning) > 0) then
    write (*, '(a,a)') ' WARNING: ', trim(warning)
    write (error_unit, '(a,a)') ' phi3_solve: WARNING: ', trim(warning)
  end if
contains

  !> MB of the blocks kept in the triangles of o
  real(dp) function op_mb(o) result(mb)
    type(topset), intent(in) :: o
    integer :: ic, i, j
    mb = 0.0_dp
    do ic = 1, size(o%c)
      if (.not. allocated(o%c(ic)%b)) cycle
      do j = 0, o%c(ic)%nmx
        do i = 0, j
          if (allocated(o%c(ic)%b(i, j)%m)) mb = mb + 8.0_dp * size(o%c(ic)%b(i, j)%m, kind=i8) / 1048576.0_dp
          if (allocated(o%c(ic)%b(i, j)%s)) mb = mb + 4.0_dp * size(o%c(ic)%b(i, j)%s, kind=i8) / 1048576.0_dp
        end do
      end do
    end do
  end function op_mb

  !> MB of one full matrix (d, d) per channel of level m, or (tri) of its blocks N <= N'
  real(dp) function full_mb(m, tri) result(mb)
    integer, intent(in) :: m
    logical, intent(in) :: tri
    integer :: ic, i, j
    mb = 0.0_dp
    do ic = 1, tw%lev(m)%nch
      associate (c => tw%lev(m)%c(ic))
        if (.not. tri) then
          mb = mb + 8.0_dp * real(c%d, dp)**2 / 1048576.0_dp
        else
          do j = c%par, c%nmax, 2
            do i = c%par, j, 2
              mb = mb + 8.0_dp * real(chan_dimn(c, i), dp) * chan_dimn(c, j) / 1048576.0_dp
            end do
          end do
        end if
      end associate
    end do
  end function full_mb

  !> Smallest number of oscillator quanta of k nucleons: the shell N holds 2 (N + 1)(N + 2) of them.
  pure integer function nzero(k) result(q)
    integer, intent(in) :: k
    integer :: left, sh, take
    q = 0; left = k; sh = 0
    do while (left > 0)
      take = min(left, 2 * (sh + 1) * (sh + 2))
      q = q + take * sh; left = left - take; sh = sh + 1
    end do
  end function nzero

  !> Draws k random numbers and drops them (blocks of at most 2^20).
  subroutine skip_random(k)
    integer(i8), intent(in) :: k
    real(dp), allocatable :: buf(:)
    integer(i8) :: left, m
    allocate (buf(min(k, 1048576_i8)))
    left = k
    do while (left > 0)
      m = min(left, int(size(buf), i8))
      call random_number(buf(1:m))
      left = left - m
    end do
  end subroutine skip_random

  !> <y, S x> = <S^T y, x> with random vectors, computed and (cache = .true.) with the kept coefficients
  subroutine step_tests()
    call system_clock(cs)
    call s_apply(tw, cx, x, cx_tmp)
    call system_clock(c1); tq0 = real(c1 - cs, dp) / rate
    x1 = dot_product(y, cx_tmp)
    call system_clock(cs)
    call st_apply(tw, cx, y, z)
    call system_clock(c1); tq1 = real(c1 - cs, dp) / rate
    x2 = dot_product(z, x)
    write (*, '(a,2es23.15,a,es9.2)') '    <y, S x>, <S^T y, x>:', x1, x2, ', relative difference', abs(x1 - x2) / abs(x1)
    write (*, '(a,f9.3,a,f9.3,a)') '    one application: S', tq0, ' s, S^T', tq1, ' s'
    call stage('test of the transpose')
    if (cache) then
      call ctx_cache(tw, cx, x1, csingle=scoef)
      write (*, '(a,f10.1,a)') '    coefficients of the step kept:', x1, ' MB'
      call stage('coefficients of the step')
      call system_clock(cs)
      call s_apply(tw, cx, x, cx_tmp)
      call system_clock(c1); tq0 = real(c1 - cs, dp) / rate
      x1 = dot_product(y, cx_tmp)
      call system_clock(cs)
      call st_apply(tw, cx, y, z)
      call system_clock(c1); tq1 = real(c1 - cs, dp) / rate
      x2 = dot_product(z, x)
      write (*, '(a,2es23.15,a,es9.2)') '    with the kept coefficients: <y, S x>, <S^T y, x>:', x1, x2, ', relative difference', &
        abs(x1 - x2) / abs(x1)
      write (*, '(a,f9.3,a,f9.3,a)') '    one application: S', tq0, ' s, S^T', tq1, ' s'
      if (qrows) then
        ! Q with one matrix product per block of level n + 1 against S^T S
        call s_apply(tw, cx, x, cx_tmp)
        call st_apply(tw, cx, cx_tmp, z)
        allocate (qz(nv))
        call qrows_apply(tw, cx, x, qz)
        call system_clock(cs)
        call qrows_apply(tw, cx, x, qz)
        call system_clock(c1)
        write (*, '(a,es9.2,a,f9.3,a)') '    Q on the rows of level n+1 against S^T S: largest difference', maxval(abs(qz - z)), &
          ', one application', real(c1 - cs, dp) / rate, ' s'
        deallocate (qz)
      end if
    end if
  end subroutine step_tests

  !> Prints the wall time since the start and the memory (now and peak) under the label name.
  subroutine stage(name)
    character(*), intent(in) :: name
    call system_clock(c1)
    write (*, '(a,a,a,f9.1,a,f8.3,a,f8.3,a)') ' [', name, '] wall', real(c1 - c0, dp) / rate, ' s; memory now', &
      vmem('VmRSS:') / 1048576.0_dp, ' GB, peak', vmem('VmHWM:') / 1048576.0_dp, ' GB'
    flush (output_unit)
  end subroutine stage

  !> kB from /proc/self/status
  real(dp) function vmem(key) result(kb)
    character(*), intent(in) :: key
    character(200) :: line
    integer :: uu, ios
    kb = 0.0_dp
    open (newunit=uu, file='/proc/self/status', action='read', status='old', iostat=ios)
    if (ios /= 0) return
    do
      read (uu, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (line(1:len(key)) == key) then
        read (line(len(key) + 1:), *) kb
        exit
      end if
    end do
    close (uu)
  end function vmem

  !> y = Q x = S^T S x  (A = n: Q = 1)
  subroutine q_apply(xin, xout)
    real(dp), intent(in) :: xin(:)
    real(dp), intent(out) :: xout(:)
    if (.not. cx%step) then
      xout = xin; return
    end if
    if (qrows .and. cx%cached) then
      call qrows_apply(tw, cx, xin, xout)
    else
      if (.not. allocated(cx_tmp)) allocate (cx_tmp(nw))
      call s_apply(tw, cx, xin, cx_tmp)
      call st_apply(tw, cx, cx_tmp, xout)
    end if
  end subroutine q_apply

  !> xout = P xin,  P = prod_k (Q - Q_k)/(1 - Q_k)  (n = 3, A = 6: Q (1 - 2Q)(1 - 6Q) / 5).
  !> With the exchange W of the two clusters (A = 2 n, swap = .true.): P = (1 + (-1)^n W)/2 times the factors of the
  !> even k  (n = 3, A = 6: (1 - W)/2 (6 Q - 1)/5, one application of Q).
  !> qp: the roots in use (all of them, or those of k <= 3 inside the iteration with pcut).  xin and xout must differ.
  subroutine p_apply(xin, xout)
    real(dp), intent(in) :: xin(:)
    real(dp), intent(out) :: xout(:)
    real(dp), allocatable :: b(:)
    integer :: kk
    allocate (b(size(xin)))
    if (useswap) then
      call swap_apply(tw, cx, xin, b)
      xout = 0.5_dp * (xin + wsign * b)
    else
      xout = xin
    end if
    do kk = size(qp), 1, -1
      call q_apply(xout, b)
      xout = (b - qp(kk) * xout) / (1.0_dp - qp(kk))
    end do
  end subroutine p_apply

  !> x = prod_(roots qh) (Q - Q_k)/(1 - Q_k) x: removes the parts of the representations k > 3 that rounding leaves
  !> in a vector of the iteration with pcut; dev: largest norm of the part removed, relative to |x|.
  subroutine clean_apply(x, dev)
    real(dp), intent(inout) :: x(:)
    real(dp), intent(inout) :: dev
    real(dp), allocatable :: b(:), x0(:)
    integer :: kk
    if (size(qh) == 0) return
    allocate (b(size(x)))
    x0 = x
    do kk = size(qh), 1, -1
      call q_apply(x, b)
      x = (b - qh(kk) * x) / (1.0_dp - qh(kk))
    end do
    dev = max(dev, sqrt(dot_product(x - x0, x - x0) / dot_product(x0, x0)))
  end subroutine clean_apply

  !> mode = 'dense': matrices of S, Q = S^T S and H by columns; checks of symmetry; the projector P as a polynomial in
  !> Q; spectrum of Q against the expected eigenvalues and multiplicities; lowest eigenvalues of H on the space Q = 1.
  !> A = n: no step; the spectrum of H = h_n.
  subroutine dense()
    real(dp), allocatable :: qm(:, :), hm(:, :), sm(:, :), stm(:, :), w(:), pv(:, :), he(:, :), we(:), pm(:, :), e(:), f(:), &
                             q2(:, :), q3(:, :), tmp(:, :), wm(:, :)
    real(dp), allocatable :: target(:)
    real(dp) :: dev, dmax
    integer, allocatable :: mult(:)
    integer :: i, j, nq1, n, kk, nt
    n = int(nv)
    if (.not. cx%step) then
      ! all nucleons active: V is the space of the nucleus and H = h_n
      allocate (hm(n, n), e(n), we(n))
      do i = 1, n
        e = 0.0_dp; e(i) = 1.0_dp
        call h_apply(tw, cx, hc, hfac, e, hm(:, i))
      end do
      write (*, '(a,es9.2)') '    |H - H^T|:', maxval(abs(hm - transpose(hm)))
      hm = 0.5_dp * (hm + transpose(hm))
      call symeig(hm, we)
      write (*, '(a,i7,a,3f16.8)') '    H = h3 on V (dimension', n, '): lowest', we(1:min(3, n))   ! h3: h_n for nact > 3
      if (eref /= 0.0_dp) write (*, '(a,f14.8,a,es9.2)') '    reference', eref, ', difference', we(1) - eref
      phi = hm(:, 1); e0 = we(1)
      call stage('dense: eigenvalues')
      if (len_trim(refphi) > 0) call compare(phi)
      call write_phi(phi)
      return
    end if
    allocate (qm(n, n), hm(n, n), e(n), f(nw), sm(nw, n))
    ! column i of S, Q and H: the operator applied to the unit vector e_i
    do i = 1, n
      e = 0.0_dp; e(i) = 1.0_dp
      call s_apply(tw, cx, e, sm(:, i))
      call st_apply(tw, cx, sm(:, i), qm(:, i))
      call h_apply(tw, cx, hc, hfac, e, hm(:, i))
    end do
    call stage('dense: S, Q and H by columns')
    ! S^T by columns against the transpose of S (at most 4000 columns)
    allocate (stm(n, 1))
    dev = 0.0_dp
    do j = 1, int(min(nw, 4000_i8))
      f = 0.0_dp; f(j) = 1.0_dp
      call st_apply(tw, cx, f, stm(:, 1))
      dev = max(dev, maxval(abs(stm(:, 1) - sm(j, :))))
    end do
    write (*, '(a,i6,a,es9.2)') '    S^T e_j against row j of S (', int(min(nw, 4000_i8)), ' rows): largest difference', dev
    allocate (q2(n, n), q3(n, n))
    call tmm(sm, sm, q2)
    write (*, '(a,es9.2)') '    |Q - S^T S|:', maxval(abs(qm - q2))
    write (*, '(a,es9.2,a,es9.2)') '    |Q - Q^T|:', maxval(abs(qm - transpose(qm))), ',  |H - H^T|:', &
      maxval(abs(hm - transpose(hm)))
    deallocate (sm)
    ! polynomial projector P = prod_k (Q - Q_k)/(1 - Q_k), before qm is overwritten
    allocate (pm(n, n))
    pm = eye(n)
    do kk = 1, size(qk)
      q3 = qm; do i = 1, n; q3(i, i) = q3(i, i) - qk(kk); end do
      call mm(pm, q3, q2); pm = q2 / (1.0_dp - qk(kk))
    end do
    ! for a projector P^2 = P, and trace P is the number of antisymmetric states of the A nucleons
    call mm(pm, pm, q2)
    write (*, '(a,es9.2,a,f14.8)') '    P = prod_k (Q - Q_k)/(1 - Q_k): |P^2 - P|', maxval(abs(q2 - pm)), ', trace P', trace(pm)
    if (useswap) then
      ! exchange W of the two clusters by columns; the projector (1 + (-1)^n W)/2 prod_(k even) (Q - Q_k)/(1 - Q_k)
      ! against P
      allocate (wm(n, n))
      do i = 1, n
        e = 0.0_dp; e(i) = 1.0_dp
        call swap_apply(tw, cx, e, wm(:, i))
      end do
      call mm(wm, wm, q2)
      do i = 1, n; q2(i, i) = q2(i, i) - 1.0_dp; end do
      dev = maxval(abs(q2))
      call mm(wm, qm, q2); call mm(qm, wm, q3)
      write (*, '(a,es9.2,a,es9.2,a,es9.2)') '    exchange W of the two clusters: |W^2 - 1|', dev, ', |W - W^T|', &
        maxval(abs(wm - transpose(wm))), ', |W Q - Q W|', maxval(abs(q2 - q3))
      wm = 0.5_dp * wsign * wm
      do i = 1, n; wm(i, i) = wm(i, i) + 0.5_dp; end do
      do kk = 1, size(qp)
        q3 = qm; do i = 1, n; q3(i, i) = q3(i, i) - qp(kk); end do
        call mm(wm, q3, q2); wm = q2 / (1.0_dp - qp(kk))
      end do
      write (*, '(a,es9.2)') '    projector with W, (1 +- W)/2 prod_(k even) (Q - Q_k)/(1 - Q_k), against P: largest difference', &
        maxval(abs(wm - pm))
      deallocate (wm)
    end if
    ! P H P on all of V: the levels of the nucleus, and 0 for the part of V outside the space Q = 1
    call mm(hm, pm, q2); call mm(pm, q2, q3)
    q3 = 0.5_dp * (q3 + transpose(q3))
    allocate (we(n)); call symeig(q3, we)
    write (*, '(a,3f16.8)') '    lowest eigenvalues of C(A,n) P (h_n x 1) P on V:', we(1:min(3, n))
    deallocate (we, pm, q2, q3)
    call stage('dense: projector P')
    qm = 0.5_dp * (qm + transpose(qm))
    allocate (w(n)); call symeig(qm, w)
    ! expected eigenvalues Q_k, ascending; the last one is Q_0 = 1
    nt = size(qk) + 1
    allocate (target(nt), mult(nt))
    target(1:nt) = [(qk(nt - i), i = 1, nt - 1), 1.0_dp]
    mult = 0; dmax = 0.0_dp
    ! each eigenvalue is counted at the nearest Q_k
    do i = 1, n
      j = minloc(abs(w(i) - target(1:nt)), 1)
      mult(j) = mult(j) + 1; dmax = max(dmax, abs(w(i) - target(j)))
    end do
    write (*, '(a,f12.8,a,f12.8)') '    spectrum of Q: smallest', w(1), ', largest', w(n)
    write (*, '(a,*(f10.6))') '    expected eigenvalues Q_k:', target(1:nt)
    write (*, '(a)', advance='no') '    multiplicities:          '
    write (*, '(*(i10))', advance='no') mult(1:nt)
    write (*, '(a,es9.2)') '; largest distance to these values', dmax
    ! H between the eigenvectors with Q = 1 (the last nq1 columns), the antisymmetric states of the A nucleons
    nq1 = mult(nt)
    if (nq1 == 0) error stop 'phi3_solve: no antisymmetric state with these quantum numbers in the model space'
    allocate (pv(n, nq1)); pv = qm(:, n - nq1 + 1:n)
    allocate (he(nq1, nq1), we(nq1))
    allocate (tmp(n, nq1)); call mm(hm, pv, tmp); call tmm(pv, tmp, he); deallocate (tmp)
    he = 0.5_dp * (he + transpose(he))
    call symeig(he, we)
    write (*, '(a,i7,a,3f16.8)') '    H on the space Q = 1 (dimension', nq1, '): lowest', we(1:min(3, nq1))
    if (eref /= 0.0_dp) write (*, '(a,f14.8,a,es9.2)') '    reference', eref, ', difference', we(1) - eref
    phi = matmul(pv, he(:, 1)); e0 = we(1)
    call stage('dense: eigenvalues')
    if (len_trim(refphi) > 0) call compare(phi)
    call write_phi(phi)
  end subroutine dense

  !> Unit matrix of dimension n.
  function eye(n) result(a)
    integer, intent(in) :: n
    real(dp) :: a(n, n)
    integer :: i
    a = 0.0_dp
    do i = 1, n
      a(i, i) = 1.0_dp
    end do
  end function eye

  !> Trace of the matrix a.
  real(dp) function trace(a) result(t)
    real(dp), intent(in) :: a(:, :)
    integer :: i
    t = 0.0_dp
    do i = 1, size(a, 1)
      t = t + a(i, i)
    end do
  end function trace

  !> Lanczos for P H P, start P r (r random).  lbasis = 'memory': all vectors kept, full reorthogonalisation;
  !> 'disk': the vectors go to OUT_lanczos<process id>.tmp; 'twopass': none kept, the iteration runs a second time with the same
  !> start for the eigenvector.  Without the kept vectors each new vector is orthogonalised against the last two
  !> (twice); only the lowest Ritz pair is wanted, and it converges before the loss of orthogonality that makes the
  !> copies of converged Ritz values sets in.  Inside the iteration P has the roots qi (pcut).
  !> vec: the lowest eigenvector, normalised; ev: its energy (MeV).
  !> The iteration ends when the residual is below tol (single with t or c: max(tol, 1e-5 MeV)), when the Krylov space
  !> is exhausted, and also after nlanc steps; the program then goes on and writes the vector in the same way, but prints
  !> ' WARNING: not converged: ...' at the end, in the output and on the standard error; ' WARNING: not a bound state: ...'
  !> if E >= 0.  (|P H phi - E phi|, printed after the iteration, is the test of the residual on the vector.)
  subroutine lanczos(vec, ev)
    real(dp), intent(out) :: vec(:), ev
    ! al, be: diagonal and off-diagonal of the Lanczos matrix; tm, tw_: its eigenvectors and eigenvalues; bas: basis
    ! vectors (lbasis = 'memory'); vp, vc: the vectors j - 1 and j otherwise
    real(dp), allocatable :: bas(:, :), al(:), be(:), tm(:, :), tw_(:), w(:), r(:), cf(:), vp(:), vc(:)
    real(sp), allocatable :: bs4(:, :)
    ! th, tp: seconds in H and in P; dal: largest change of al in the second pass; dcl: largest part of k > 3 removed;
    ! ebest, rbest, jbest: energy, residual and number of the step with the smallest residual (single)
    real(dp) :: res, eold, th, tp, c1, c2, dal, dcl, tolq, cfac, bclean, bsmall, ebest, rbest
    ! jconv: steps of the result; nq0: applications of Q outside the steps; ncl, jcl, mcl: number, last step and
    ! interval of the cleanings (cl(j): cleaned after step j)
    integer :: j, i, jconv, pass, ub, nq0, ncl, mcl, jcl, jbest
    logical, allocatable :: cl(:)
    real(dp) :: d1
    integer(int64) :: t0, t1
    integer, allocatable :: rstate(:)
    logical :: small, keep
    character(420) :: tmpname
    keep = trim(lbasis) == 'memory'
    ! tables or coefficients in single precision perturb Q, and P is a projector only to about 1e-7: P H is then not
    ! quite symmetric and the residual of the Ritz pair stops near 1e-6 MeV, after which the iteration without the
    ! kept vectors loses the space P V.  The iteration then stops at a residual of 1e-5 MeV (E is converged far
    ! beyond the error of the single precision there).
    ! For the same reason a cleaning leaves parts of k > 3 of about 1e-8; the target of the cleaning intervals is then
    ! 1e-7 .. 1e-6 (their effect on E is of second order).  The end of the Krylov space shows as be(j) at the noise of
    ! this rounding, about 1e-6 of the largest diagonal element after the cleaning, instead of 1e-16 (bclean, bsmall).
    tolq = tol; cfac = 1.0_dp; bclean = 1.0e-6_dp; bsmall = 1.0e-10_dp
    if (stab .or. scoef) then
      tolq = max(tol, 1.0e-5_dp); cfac = 1.0e6_dp; bclean = 1.0e-2_dp; bsmall = 1.0e-4_dp
    end if
    if (.not. keep .and. trim(lbasis) /= 'disk' .and. trim(lbasis) /= 'twopass') &
      error stop 'phi3_solve: lbasis must be memory, disk or twopass'
    allocate (al(nlanc), be(nlanc), w(nv), r(nv), cf(nlanc))
    ! zero sizes for the arrays of the other kind
    ! single with l (sbas): the basis in single precision (bs4), the vectors j - 1 and j of the recurrence in double
    ! precision in the two columns of bas (lcol)
    allocate (bas(nv, merge(merge(2, nlanc + 1, sbas), 0, keep)), vp(merge(0_i8, nv, keep)), vc(merge(0_i8, nv, keep)))
    allocate (bs4(merge(nv, 0_i8, sbas), merge(nlanc + 1, 0, sbas)))
    ! state of the generator: the second pass of 'twopass' starts from the same vector
    call random_seed(size=i); allocate (rstate(i)); call random_seed(get=rstate)
    eold = huge(1.0_dp); jconv = 0; th = 0.0_dp; tp = 0.0_dp
    nq0 = 0; dal = 0.0_dp; dcl = 0.0_dp; ncl = 0
    allocate (cl(nlanc)); cl = .false.; mcl = max(1, pclean); jcl = 0
    jbest = 0; ebest = 0.0_dp; rbest = huge(1.0_dp)
    ! with the process id in the name, so that two runs with the same OUT do not share the file
    write (tmpname, '(a,a,i0,a)') trim(out), '_lanczos', process_id(), '.tmp'
    if (trim(lbasis) == 'disk') open (newunit=ub, file=trim(tmpname), access='stream', &
                                      form='unformatted', status='replace', action='readwrite')
    do pass = 1, merge(2, 1, trim(lbasis) == 'twopass')
      call random_seed(put=rstate)
      call random_number(r); r = r - 0.5_dp
      qp = qfull
      ! start vector P r / |P r| with the full P
      call p_apply(r, w); nq0 = nq0 + size(qp)
      qp = qi
      d1 = sqrt(dot_product(w, w) / dot_product(r, r))
      if (pass == 1) write (*, '(a,es9.2)') '    start: |P r| / |r| =', d1
      ! P r is rounding only: V has no antisymmetric state of the A nucleons
      if (d1 < merge(1.0e-5_dp, 1.0e-10_dp, stab .or. scoef)) then
        if (trim(lbasis) == 'disk') close (ub, status='delete')
        error stop 'phi3_solve: no antisymmetric state with these quantum numbers in the model space'
      end if
      if (keep) then
        bas(:, lcol(1)) = w / sqrt(dot_product(w, w))
        if (sbas) bs4(:, 1) = real(bas(:, lcol(1)), sp)
      else
        vc = w / sqrt(dot_product(w, w)); vp = 0.0_dp
        if (pass == 2) vec = tm(1, 1) * vc
        if (trim(lbasis) == 'disk') write (ub) vc
      end if
      do j = 1, merge(nlanc, jconv, pass == 1)
        call system_clock(t0)
        ! w = P H v_j; P is applied once, since v_j lies in P V
        if (keep) then
          call h_apply(tw, cx, hc, hfac, bas(:, lcol(j)), r)
        else
          call h_apply(tw, cx, hc, hfac, vc, r)
        end if
        call system_clock(t1); th = th + real(t1 - t0, dp) / rate
        call p_apply(r, w)
        call system_clock(t0); tp = tp + real(t0 - t1, dp) / rate
        if (keep) then
          al(j) = dot_product(bas(:, lcol(j)), w)
          w = w - al(j) * bas(:, lcol(j))
          if (j > 1) w = w - be(j - 1) * bas(:, lcol(j - 1))
          ! twice: the second sweep removes what the rounding of the first one leaves
          do i = 1, 2
            ! w = w - bas (bas^T w) with the first j vectors
            if (sbas) then
              call reorth_single(bs4, j, w, cf)
            else
              call scipy_dgemm_64('T', 'N', int(j, i8), 1_i8, nv, 1.0_dp, bas, nv, w, nv, 0.0_dp, cf, int(j, i8))
              call scipy_dgemm_64('N', 'N', nv, 1_i8, int(j, i8), -1.0_dp, bas, nv, cf, int(j, i8), 1.0_dp, w, nv)
            end if
          end do
        else
          ! three-term recurrence, then once more against the last two vectors
          c1 = dot_product(vc, w)
          if (pass == 2) dal = max(dal, abs(c1 - al(j)))
          al(j) = c1
          w = w - al(j) * vc
          if (j > 1) w = w - be(j - 1) * vp
          c1 = dot_product(vc, w); c2 = dot_product(vp, w)
          w = w - c1 * vc - c2 * vp
          al(j) = al(j) + c1
        end if
        ! second pass: v_(j+1) from the known be(j), cleaned where the first pass did it, added to the eigenvector
        if (pass == 2) then
          if (j == jconv) exit
          vp = vc; vc = w / be(j)
          if (cl(j)) then
            call clean_apply(vp, dcl); call clean_apply(vc, dcl); ncl = ncl + 1
          end if
          vec = vec + tm(j + 1, 1) * vc
          cycle
        end if
        be(j) = sqrt(dot_product(w, w))
        if (size(qh) > 0 .and. be(j) < bclean * max(1.0_dp, maxval(abs(al(1:j))))) then
          ! near the end of the Krylov space w is mostly the rounding of k > 3 (pcut), which would hide the end
          d1 = 0.0_dp
          call clean_apply(w, d1); nq0 = nq0 + size(qh)
          be(j) = sqrt(dot_product(w, w))
        end if
        ! the Krylov space is exhausted when be(j) is rounding noise (a degenerate spectrum does this after one step);
        ! a vector made of that noise would not lie in the space P V, on which alone P H is symmetric
        small = be(j) < bsmall * max(1.0_dp, maxval(abs(al(1:j))))
        if ((stab .or. scoef) .and. .not. small) then
          ! Q in single precision: where the rounding of P H (about 1e-7 of the matrix elements of h_n x 1 to the states
          ! that are not antisymmetric) is above the tolerance, the residual does not fall below it, and a Krylov space
          ! that has ended does not show in be(j); the next vectors are that rounding and lie outside P V, where H has
          ! states far below the ground state.  A Ritz value cannot fall by more than the residual once the lowest
          ! state is found: a fall of ten times the smallest residual so far (below 0.1 MeV) is taken as that exit, and
          ! the Ritz vector of the step with the smallest residual is the result.
          call tri_eig(j, al, be, tm, tw_)
          res = abs(be(j) * tm(j, 1))
          if (jbest > 0 .and. rbest < 0.1_dp .and. tw_(1) < ebest - 10.0_dp * rbest) then
            write (*, '(a,i5,a,f16.10,a,i5,a,es9.2,a)') '    iteration', j, ': E =', tw_(1), ' MeV: outside P V; iteration', &
              jbest, ' taken (residual', rbest, ')'
            call tri_eig(jbest, al, be, tm, tw_)
            if (rbest >= tolq) write (warning, '(a,es8.1,a,es8.1,a)') 'not converged: smallest residual', rbest, &
              ' MeV, the tolerance', tolq, ' MeV'
            eold = tw_(1); jconv = jbest; exit
          end if
          if (res < rbest) then
            jbest = j; ebest = tw_(1); rbest = res
          end if
        end if
        ! lowest Ritz pair; the norm of its residual is |be(j) tm(j, 1)|
        if (mod(j, every) == 0 .or. j == nlanc .or. small) then
          call tri_eig(j, al, be, tm, tw_)
          res = abs(be(j) * tm(j, 1))
          write (*, '(a,i5,a,f16.10,a,es9.2,a,es9.2,a,f8.1,a,f8.1,a)') '    iteration', j, ': E =', tw_(1), ' MeV, residual', &
            res, ', change', tw_(1) - eold, ' (H', th, ' s, P', tp, ' s)'
          flush (output_unit)
          eold = tw_(1)
          if (res < tolq .or. small .or. j == nlanc) then
            if (res >= tolq .and. .not. small) write (warning, '(a,i0,a,es8.1,a,es8.1,a)') 'not converged: after ', nlanc, &
              ' Lanczos steps (nlanc) the residual is', res, ' MeV, the tolerance', tolq, ' MeV'
            jconv = j; exit
          end if
        end if
        ! cleaning every mcl steps; mcl adapts to the rate at which the parts of k > 3 grow (target 1e-13 .. 1e-12, or
        ! cfac times that with Q in single precision)
        cl(j) = size(qh) > 0 .and. j - jcl >= mcl
        d1 = 0.0_dp
        if (keep) then
          bas(:, lcol(j + 1)) = w / be(j)
          if (cl(j)) then
            call clean_apply(bas(:, lcol(j)), d1); call clean_apply(bas(:, lcol(j + 1)), d1)
            if (sbas) bs4(:, j) = real(bas(:, lcol(j)), sp)
          end if
          if (sbas) bs4(:, j + 1) = real(bas(:, lcol(j + 1)), sp)
        else
          vp = vc; vc = w / be(j)
          if (cl(j)) then
            call clean_apply(vp, d1); call clean_apply(vc, d1)
          end if
          if (trim(lbasis) == 'disk') write (ub) vc
        end if
        if (cl(j)) then
          ncl = ncl + 1; jcl = j; dcl = max(dcl, d1)
          if (d1 > 1.0e-12_dp * cfac) then
            mcl = max(1, mcl - 1)
          else if (d1 < 1.0e-13_dp * cfac) then
            mcl = mcl + 1
          end if
        end if
      end do
    end do
    ev = eold
    if (sbas) then
      ! the eigenvector from the single-precision basis; it gets the full P below
      vec = 0.0_dp
      do j = 1, jconv
        vec = vec + tm(j, 1) * real(bs4(:, j), dp)
      end do
      deallocate (bs4)
    else if (keep) then
      vec = matmul(bas(:, 1:jconv), tm(1:jconv, 1))
    else if (trim(lbasis) == 'disk') then
      ! the eigenvector from the vectors on disk, one at a time
      vec = 0.0_dp
      do j = 1, jconv
        ! nv real(dp) per vector: vector j starts at byte 1 + 8 nv (j - 1)
        read (ub, pos=1_i8 + 8_i8 * nv * (j - 1)) w
        vec = vec + tm(j, 1) * w
      end do
      close (ub, status='delete')
    else
      write (*, '(a,es9.2)') '    second pass: largest change of the diagonal of the Lanczos matrix', dal
    end if
    qp = qfull
    if ((pcut .and. size(qi) < size(qfull)) .or. sbas) then
      ! the eigenvector with the full P: no parts of k > 3 from rounding, and none of the other representations from
      ! the rounding of a single-precision basis
      w = vec; call p_apply(w, vec); nq0 = nq0 + size(qp)
      if (pcut .and. size(qi) < size(qfull)) write (*, '(a,i4,a,es9.2)') '    pcut: P with the roots of k <= 3 in the steps;', &
        ncl, ' cleanings, largest part of k > 3 removed', dcl
    end if
    vec = vec / sqrt(dot_product(vec, vec))
    deallocate (bas, vp, vc)
    call stage('Lanczos')
    ! checks of the vector
    call q_apply(vec, w)
    d1 = sqrt(dot_product(w - vec, w - vec))
    write (*, '(a,es9.2)') '    |Q phi - phi|:', d1
    call h_apply(tw, cx, hc, hfac, vec, r)
    write (*, '(a,f16.10,a)') '    C(A,n) <phi| h_n x 1 |phi> =', dot_product(vec, r), ' MeV'
    call p_apply(r, w)
    res = sqrt(dot_product(w - ev * vec, w - ev * vec))
    write (*, '(a,es9.2,a)') '    |P H phi - E phi| =', res, ' MeV'
    write (*, '(a,i5,a,f16.10,a)') '    E after', jconv, ' iterations:', ev, ' MeV'
    ! single precision: a vector that has left P V fails these two checks by orders of magnitude (measured in the runs
    ! that worked: 5e-8 and 3e-5 MeV at most); it is not written
    if ((stab .or. scoef) .and. (d1 > 1.0e-5_dp .or. res > 1.0e-2_dp)) then
      write (*, '(a)') ' single: this vector is not an antisymmetric eigenvector to the accuracy of single precision;'
      write (*, '(a)') '         the case needs the tables and coefficients in double precision (single without t and c)'
      error stop 'phi3_solve: single precision is not enough for this case'
    end if
    if (eref /= 0.0_dp) write (*, '(a,f14.8,a,es9.2)') '    reference', eref, ', difference', ev - eref
    j = jconv * merge(2, 1, trim(lbasis) == 'twopass')
    write (*, '(a,i6,a,f8.3,a,f8.3,a)') '    applications of Q:', nq0 + size(qi) * j + 2 * size(qh) * ncl, &
      ', time per application of Q', &
      tp / (max(1, size(qi)) * j), ' s, of H', th / j, ' s'
    call stage('checks of the vector')
    if (len_trim(warning) == 0 .and. ev >= 0.0_dp) write (warning, '(a,f12.6,a)') 'not a bound state: E =', ev, ' MeV'
  end subroutine lanczos

  !> Column of bas that holds the Lanczos vector j: j itself, or with a single-precision basis (sbas) one of the two
  !> columns of the last two vectors
  pure integer function lcol(j)
    integer, intent(in) :: j
    lcol = merge(mod(j, 2) + 1, j, sbas)
  end function lcol

  !> w = w - B (B^T w) with the first jj vectors of the single-precision basis b4, converted in chunks of rows
  subroutine reorth_single(b4, jj, ww, cf)
    real(sp), intent(in) :: b4(:, :)
    integer, intent(in) :: jj
    real(dp), intent(inout) :: ww(:), cf(:)
    real(dp), allocatable :: tb(:, :)
    integer(i8) :: r0, nr, chunk
    chunk = max(4096_i8, 4194304_i8 / jj)
    cf(1:jj) = 0.0_dp
    do r0 = 0, nv - 1, chunk
      nr = min(chunk, nv - r0)
      tb = real(b4(r0 + 1:r0 + nr, 1:jj), dp)
      call scipy_dgemm_64('T', 'N', int(jj, i8), 1_i8, nr, 1.0_dp, tb, nr, ww(r0 + 1:r0 + nr), nr, 1.0_dp, cf, int(jj, i8))
    end do
    do r0 = 0, nv - 1, chunk
      nr = min(chunk, nv - r0)
      tb = real(b4(r0 + 1:r0 + nr, 1:jj), dp)
      call scipy_dgemm_64('N', 'N', nr, 1_i8, int(jj, i8), -1.0_dp, tb, nr, cf, int(jj, i8), 1.0_dp, ww(r0 + 1:r0 + nr), nr)
    end do
  end subroutine reorth_single

  !> Eigenvalues w and eigenvectors tm of the tridiagonal Lanczos matrix after j steps (diagonal al, off-diagonal be).
  subroutine tri_eig(j, al, be, tm, w)
    integer, intent(in) :: j
    real(dp), intent(in) :: al(:), be(:)
    real(dp), allocatable, intent(out) :: tm(:, :), w(:)
    integer :: i
    allocate (tm(j, j), w(j)); tm = 0.0_dp
    do i = 1, j
      tm(i, i) = al(i)
      if (i < j) then
        tm(i, i + 1) = be(i); tm(i + 1, i) = be(i)
      end if
    end do
    call symeig(tm, w)
  end subroutine tri_eig

  !> Overlap of vec with the file refphi of Phi_n, sector by sector (equal labels, phi_read_chans).  The states of the
  !> clusters are fixed by the stored blocks only: the file must refer to the blocks of cfpdir and towerdir.
  subroutine compare(vec)
    real(dp), intent(in) :: vec(:)
    real(dp), allocatable :: ref(:), m(:, :)
    integer(int32) :: hd(2), dd(2)
    integer(int32), allocatable :: lab(:, :)
    integer :: uu, i, is, nmiss
    integer(int64) :: p0, p1
    real(dp) :: ov, sg
    allocate (ref(nv)); ref = 0.0_dp; nmiss = 0
    open (newunit=uu, file=trim(refphi), access='stream', form='unformatted', status='old', action='read')
    read (uu) hd
    if (hd(1) /= nact) error stop 'compare: the file is not Phi_n with n = nact'
    allocate (lab(7, hd(2))); read (uu) lab
    ! to the channel tables behind the sectors, then back to the sectors
    inquire (uu, pos=p0)
    do i = 1, hd(2)
      read (uu) dd
      inquire (uu, pos=p1); read (uu, pos=p1 + 8_int64 * dd(1) * dd(2))
    end do
    call phi_read_chans(uu, tw, ma - nact, nact, lab)
    read (uu, pos=p0)
    do i = 1, hd(2)
      read (uu) dd
      allocate (m(dd(1), dd(2))); read (uu) m
      is = phi_find(cx%v%ps, lab(1, i), lab(2, i), lab(3, i), lab(4, i), lab(5, i), lab(6, i), lab(7, i))
      if (is == 0) then
        nmiss = nmiss + 1
      else
        if (int(dd(1), i8) * dd(2) /= cx%v%off(is + 1) - cx%v%off(is)) error stop 'compare: sector shape differs'
        ref(cx%v%off(is) + 1:cx%v%off(is + 1)) = reshape(m, [cx%v%off(is + 1) - cx%v%off(is)])
      end if
      deallocate (m)
    end do
    close (uu)
    ov = dot_product(vec, ref); sg = sign(1.0_dp, ov)
    write (*, '(a,a)') '    reference Phi_n: ', trim(refphi)
    write (*, '(a,i7,a,i7,a,i5)') '    sectors: file', hd(2), ', V', cx%v%ps%ns, ', not found in V', nmiss
    write (*, '(a,f18.14,a,f18.14,a,es9.2)') '    norm of the file', sqrt(dot_product(ref, ref)), ', overlap', ov, &
      ', 1 - |overlap|', 1.0_dp - abs(ov)
    write (*, '(a,es9.2,a,es9.2)') '    largest |phi - sign ref|', maxval(abs(vec - sg * ref)), ', largest |ref|', maxval(abs(ref))
  end subroutine compare

  !> Writes Phi_n to OUT_phi.bin: nact, number of sectors and their labels, shape and amplitudes of each sector, channels
  !> (layout and meaning of the channel numbers: header of the program).
  subroutine write_phi(vec)
    real(dp), intent(in) :: vec(:)
    integer :: uu, kk
    open (newunit=uu, file=part_name(trim(out) // '_phi.bin'), access='stream', form='unformatted', status='replace', &
          action='write')
    write (uu) int([nact, cx%v%ps%ns], int32); write (uu) int(cx%v%ps%lab, int32)
    do kk = 1, cx%v%ps%ns
      write (uu) int(shape(cx%v%ps%s(kk)%m), int32); write (uu) vec(cx%v%off(kk) + 1:cx%v%off(kk + 1))
    end do
    call phi_write_chans(uu, tw, ma - nact, nact)
    close (uu)
    call rename_file(part_name(trim(out) // '_phi.bin'), trim(out) // '_phi.bin')
    write (*, '(a,a)') '    wrote ', trim(out) // '_phi.bin'
  end subroutine write_phi
end program phi3_solve
