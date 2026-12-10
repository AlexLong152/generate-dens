!> Ground state of A nucleons (3 <= A <= 7; run for 4He and 6Li), split 3 | A - 3, solved directly for the amplitude
!> Phi_3.
!>
!>   phi3_solve INPUT        INPUT: namelist &run (variables below; examples in ../input)
!>
!> V: arrays Phi_3(a | s, n_r l_r) with a, s antisymmetric states of three nucleons (modules phiamp, step3).
!> S: successor step Phi_3 -> Phi_4 with projection on antisymmetric four-nucleon states.
!> Q = S^T S has the eigenvalues
!>   Q_k = 1 - k (A - k + 1) / ((n + 1)(A - n)),  k = 0 .. min(n, A - n),  n = 3,
!> on V (k labels the representations of S_A with two columns, [2^k 1^(A-2k)], that occur in V; Q = (1 - X/(A-n))/(n+1)
!> with X the sum of the exchanges between active nucleons and spectators).  Q_0 = 1 is the space of the antisymmetric
!> A-nucleon states, and the projector on it is  P = prod_(k>=1) (Q - Q_k)/(1 - Q_k):  A = 6: 1, 1/2, 1/6, 0 and
!> P = Q (1 - 2Q)(1 - 6Q) / 5;  A = 5: 1, 3/8, 0;  A = 7: 1, 9/16, 1/4, 1/16.  On that space  H = C(A,3) P (h3 x 1) P,
!> h3: three-nucleon cluster Hamiltonian of h3mod.f90 on the active triple.
!> A = 4: one spectator; Phi_4 is the wave function, and only its channel (J, T) of the four-nucleon states is built.
!> Q has the eigenvalues 1 and 0, P = Q.  A = 3: no spectator and no step; Phi_3 is the wave function, V the
!> antisymmetric three-nucleon states of (J, T), Q = P = 1 and H = h3.
!>
!> mode = 'dense':   Q and H as matrices (applied to unit vectors): spectrum of Q, multiplicities, P^2 - P,
!>                   lowest eigenvalues of H on the space Q = 1; also the test S^T = transpose of S.
!> mode = 'lanczos': Lanczos iteration for P H P started inside the space (vector P r), full reorthogonalisation.
!> Both: test <y, S x> = <S^T y, x> with random vectors; eigenvector against a reference file of Phi_3 (refphi).
!>
!> Files: OUT_phi.bin  the eigenvector:
!>                     int32 nact, ns;  int32 lab(7, ns);  per sector int32 d_a, d_s;  float64 m(d_a, d_s)
program phi3_solve
  use, intrinsic :: iso_fortran_env, only: output_unit
  use kinds, only: int32, int64, dp, i8
  use fastla, only: mm, tmm, symeig
  use a3basis, only: a3_set_cache
  use jtower, only: tower, tower_build, tower_dev, tower_set_dir
  use clusterop, only: opset
  use h3mod, only: h3_build
  use phiamp, only: phi_find
  use step3, only: ctx_cache, stepctx, ctx_make, s_apply, st_apply, h_apply
  use omp_lib, only: omp_set_num_threads
  implicit none
  integer :: ma = 6, twoJ = 2, par = 0, twoT = 0, ntot = 4, nlanc = 300, every = 5, nthreads = 0
  real(dp) :: omega = 24.0_dp, wcoul = 1.0_dp / 3.0_dp, tol = 1.0e-7_dp, eref = 0.0_dp
  character(400) :: fpot = '', srg1 = 'none', srg3 = 'none', out = 'out', cfpdir = 'output/cfp', towerdir = 'output/tower'
  character(400) :: refphi = '', mode = 'lanczos'
  logical :: cache = .true.
  namelist /run/ ma, twoJ, par, twoT, ntot, omega, wcoul, fpot, srg1, srg3, out, cfpdir, towerdir, mode, refphi, nlanc, &
                 every, tol, eref, nthreads, cache
  type(tower) :: tw
  type(opset) :: h3, t3
  type(stepctx) :: cx
  character(400) :: arg
  integer :: u, nfile, k, nstates
  integer, allocatable :: seed(:)
  integer(i8) :: nv, nw
  real(dp) :: fac, x1, x2, tq0, tq1
  real(dp), allocatable :: x(:), y(:), z(:), phi(:), cx_tmp(:), qk(:)
  real(dp) :: e0
  integer(int64) :: c0, c1, cs, rate
  call get_command_argument(1, arg)
  open (newunit=u, file=trim(arg), status='old', action='read')
  read (u, nml=run)
  close (u)
  if (nthreads > 0) call omp_set_num_threads(nthreads)
  if (ma < 3 .or. ma > 7) error stop 'phi3_solve: A = 3 .. 7 (spectators of Phi_3 and Phi_4 in the tables of levels 0 .. 4)'
  call system_clock(c0, rate)
  call a3_set_cache(cfpdir); call tower_set_dir(towerdir)
  ! eigenvalues of Q other than 1
  allocate (qk(min(3, ma - 3)))
  do k = 1, size(qk)
    qk(k) = 1.0_dp - real(k * (ma - k + 1), dp) / (4.0_dp * (ma - 3))
  end do
  fac = ma * (ma - 1.0_dp) * (ma - 2.0_dp) / 6.0_dp
  write (*, '(a,i2,a,i2,a,a,a,i2,a,i3,a,f7.2,a,a)') ' A =', ma, ', J = ', twoJ, '/2', '+-'(par + 1:par + 1), ', T = ', twoT, &
    '/2, N <=', ntot, ', omega =', omega, ' MeV, mode ', trim(mode)
  ! ---- tower: levels 1 .. 4 with the isospins of the A-nucleon tower, then A for the step
  if (ma == 3) then
    call tower_build(tw, 3, twoT, ntot, .true.)
  else if (ma == 4) then
    call tower_build(tw, 4, twoT, ntot, .true., twoJ, par)
  else
    call tower_build(tw, 4, twoT + ma - 4, ntot, .true.)
  end if
  nstates = 0
  do k = 1, tw%lev(min(4, tw%amax))%nch
    nstates = nstates + tw%lev(min(4, tw%amax))%c(k)%d
  end do
  if (ma == 3) nstates = 0
  tw%amax = ma
  call stage('tables (levels 2, 3, 4)')
  write (*, '(a,i8,a,i8,a,es9.2)') '    states: level 3', sum(tw%lev(3)%c(1:tw%lev(3)%nch)%d), ', level 4', nstates, &
    '; largest deviation of the antisymmetrisers', tower_dev
  ! ---- h3
  call h3_build(tw, ma, omega, fpot, wcoul, [srg1, srg3], h3, t3, nfile)
  write (*, '(a,a)') '    NN potential ', trim(fpot)
  write (*, '(a,i4,a,i4,a,f7.4)') '    three-nucleon channels:', tw%lev(3)%nch, ', with a three-nucleon file:', nfile, &
    ', Coulomb weight', wcoul
  call stage('three-nucleon Hamiltonian h3')
  ! ---- spaces
  call ctx_make(tw, twoJ, par, twoT, cx)
  nv = cx%v%dim; nw = 0
  if (nv == 0) error stop 'phi3_solve: no state with these quantum numbers in the model space'
  if (cx%step) then
    nw = cx%w%dim
    write (*, '(a,i10,a,i8,a,i10,a,i8,a)') '    dim V (Phi_3)', nv, ' (', cx%v%ps%ns, ' sectors), dim W (Phi_4)', nw, ' (', &
      cx%w%ps%ns, ' sectors)'
  else
    write (*, '(a,i10,a,i8,a)') '    dim V (Phi_3)', nv, ' (', cx%v%ps%ns, ' sectors); three nucleons: no step, P = 1'
  end if
  call stage('spaces V and W')
  ! ---- adjoint test with random vectors
  call random_seed(size=k)
  allocate (seed(k)); seed = [(12345 + 7 * u, u = 1, k)]
  call random_seed(put=seed)
  allocate (x(nv), y(nw), z(nv), phi(nv))
  call random_number(x); x = x - 0.5_dp
  call random_number(y); y = y - 0.5_dp
  allocate (cx_tmp(nw))
  if (cx%step) call step_tests()
  if (trim(mode) == 'dense') then
    call dense()
  else
    call lanczos(phi, e0)
    if (len_trim(refphi) > 0) call compare(phi)
    call write_phi(phi)
  end if
  call stage('end')
contains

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
      call ctx_cache(tw, cx, x1)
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

  !> y = Q x = S^T S x  (A = 3: Q = 1)
  subroutine q_apply(xin, xout)
    real(dp), intent(in) :: xin(:)
    real(dp), intent(out) :: xout(:)
    if (.not. cx%step) then
      xout = xin; return
    end if
    call s_apply(tw, cx, xin, cx_tmp)
    call st_apply(tw, cx, cx_tmp, xout)
  end subroutine q_apply

  !> xout = P xin,  P = prod_k (Q - Q_k)/(1 - Q_k)  (A = 6: Q (1 - 2Q)(1 - 6Q) / 5)
  subroutine p_apply(xin, xout)
    real(dp), intent(in) :: xin(:)
    real(dp), intent(out) :: xout(:)
    real(dp), allocatable :: a(:), b(:)
    integer :: kk
    allocate (a(size(xin)), b(size(xin)))
    a = xin
    do kk = size(qk), 1, -1
      call q_apply(a, b)
      a = (b - qk(kk) * a) / (1.0_dp - qk(kk))
    end do
    xout = a
  end subroutine p_apply

  !> mode = 'dense': matrices of S, Q = S^T S and H by columns; checks of symmetry; the projector P as a polynomial in
  !> Q; spectrum of Q against the expected eigenvalues and multiplicities; lowest eigenvalues of H on the space Q = 1.
  !> Three nucleons: the spectrum of h3.
  subroutine dense()
    real(dp), allocatable :: qm(:, :), hm(:, :), sm(:, :), stm(:, :), w(:), pv(:, :), he(:, :), we(:), pm(:, :), e(:), f(:), &
                             q2(:, :), q3(:, :), tmp(:, :)
    real(dp) :: target(4), dev, dmax
    integer :: i, j, mult(4), nq1, n, kk, nt
    integer(i8) :: i8a
    n = int(nv)
    if (.not. cx%step) then
      ! three nucleons: V is the space of the nucleus and H = h3
      allocate (hm(n, n), e(n), we(n))
      do i = 1, n
        e = 0.0_dp; e(i) = 1.0_dp
        call h_apply(tw, cx, h3, fac, e, hm(:, i))
      end do
      write (*, '(a,es9.2)') '    |H - H^T|:', maxval(abs(hm - transpose(hm)))
      hm = 0.5_dp * (hm + transpose(hm))
      call symeig(hm, we)
      write (*, '(a,i7,a,3f16.8)') '    H = h3 on V (dimension', n, '): lowest', we(1:min(3, n))
      if (eref /= 0.0_dp) write (*, '(a,f14.8,a,es9.2)') '    reference', eref, ', difference', we(1) - eref
      phi = hm(:, 1); e0 = we(1)
      call stage('dense: eigenvalues')
      if (len_trim(refphi) > 0) call compare(phi)
      call write_phi(phi)
      return
    end if
    allocate (qm(n, n), hm(n, n), e(n), f(nw), sm(nw, n))
    do i = 1, n
      e = 0.0_dp; e(i) = 1.0_dp
      call s_apply(tw, cx, e, sm(:, i))
      call st_apply(tw, cx, sm(:, i), qm(:, i))
      call h_apply(tw, cx, h3, fac, e, hm(:, i))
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
    call mm(pm, pm, q2)
    write (*, '(a,es9.2,a,f14.8)') '    P = prod_k (Q - Q_k)/(1 - Q_k): |P^2 - P|', maxval(abs(q2 - pm)), ', trace P', trace(pm)
    call mm(hm, pm, q2); call mm(pm, q2, q3)
    q3 = 0.5_dp * (q3 + transpose(q3))
    allocate (we(n)); call symeig(q3, we)
    write (*, '(a,3f16.8)') '    lowest eigenvalues of C(A,3) P (h3 x 1) P on V:', we(1:min(3, n))
    deallocate (we, pm, q2, q3)
    call stage('dense: projector P')
    qm = 0.5_dp * (qm + transpose(qm))
    allocate (w(n)); call symeig(qm, w)
    ! expected eigenvalues Q_k, ascending; the last one is Q_0 = 1
    nt = size(qk) + 1
    target(1:nt) = [(qk(nt - i), i = 1, nt - 1), 1.0_dp]
    mult = 0; dmax = 0.0_dp
    do i = 1, n
      j = minloc(abs(w(i) - target(1:nt)), 1)
      mult(j) = mult(j) + 1; dmax = max(dmax, abs(w(i) - target(j)))
    end do
    write (*, '(a,f12.8,a,f12.8)') '    spectrum of Q: smallest', w(1), ', largest', w(n)
    write (*, '(a,4f10.6)') '    expected eigenvalues Q_k:', target(1:nt)
    write (*, '(a)', advance='no') '    multiplicities:          '
    write (*, '(4i10)', advance='no') mult(1:nt)
    write (*, '(a,es9.2)') '; largest distance to these values', dmax
    nq1 = mult(nt)
    allocate (pv(n, nq1)); pv = qm(:, n - nq1 + 1:n)
    allocate (he(nq1, nq1), we(nq1))
    allocate (tmp(n, nq1)); call mm(hm, pv, tmp); call tmm(pv, tmp, he); deallocate (tmp)
    he = 0.5_dp * (he + transpose(he))
    call symeig(he, we)
    write (*, '(a,i7,a,3f16.8)') '    H on the space Q = 1 (dimension', nq1, '): lowest', we(1:min(3, nq1))
    if (eref /= 0.0_dp) write (*, '(a,f14.8,a,es9.2)') '    reference', eref, ', difference', we(1) - eref
    phi = matmul(pv, he(:, 1)); e0 = we(1)
    call stage('dense: eigenvalues')
    i8a = 0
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

  !> Lanczos for P H P, start P r (r random), full reorthogonalisation
  subroutine lanczos(vec, ev)
    real(dp), intent(out) :: vec(:), ev
    real(dp), allocatable :: bas(:, :), al(:), be(:), tm(:, :), tw_(:), w(:), r(:), cf(:)
    real(dp) :: res, eold, th, tp
    integer :: j, i, jconv
    integer(int64) :: t0, t1
    allocate (bas(nv, nlanc + 1), al(nlanc), be(nlanc), w(nv), r(nv))
    call random_number(r); r = r - 0.5_dp
    call p_apply(r, w)
    write (*, '(a,es9.2)') '    start: |P r| / |r| =', sqrt(dot_product(w, w) / dot_product(r, r))
    bas(:, 1) = w / sqrt(dot_product(w, w))
    eold = huge(1.0_dp); jconv = 0; th = 0.0_dp; tp = 0.0_dp
    do j = 1, nlanc
      call system_clock(t0)
      call h_apply(tw, cx, h3, fac, bas(:, j), r)
      call system_clock(t1); th = th + real(t1 - t0, dp) / rate
      call p_apply(r, w)
      call system_clock(t0); tp = tp + real(t0 - t1, dp) / rate
      al(j) = dot_product(bas(:, j), w)
      w = w - al(j) * bas(:, j)
      if (j > 1) w = w - be(j - 1) * bas(:, j - 1)
      do i = 1, 2
        cf = matmul(w, bas(:, 1:j))
        w = w - matmul(bas(:, 1:j), cf)
      end do
      be(j) = sqrt(dot_product(w, w))
      if (mod(j, every) == 0 .or. j == nlanc .or. be(j) < 1.0e-12_dp) then
        call tri_eig(j, al, be, tm, tw_)
        res = abs(be(j) * tm(j, 1))
        write (*, '(a,i5,a,f16.10,a,es9.2,a,es9.2,a,f8.1,a,f8.1,a)') '    iteration', j, ': E =', tw_(1), ' MeV, residual', res, &
          ', change', tw_(1) - eold, ' (H', th, ' s, P', tp, ' s)'
        flush (output_unit)
        eold = tw_(1)
        if (res < tol .or. be(j) < 1.0e-12_dp .or. j == nlanc) then
          jconv = j; exit
        end if
      end if
      bas(:, j + 1) = w / be(j)
    end do
    ev = tw_(1)
    vec = matmul(bas(:, 1:jconv), tm(1:jconv, 1))
    vec = vec / sqrt(dot_product(vec, vec))
    call stage('Lanczos')
    ! checks of the vector
    call q_apply(vec, w)
    write (*, '(a,es9.2)') '    |Q phi - phi|:', sqrt(dot_product(w - vec, w - vec))
    call h_apply(tw, cx, h3, fac, vec, r)
    write (*, '(a,f16.10,a)') '    C(A,3) <phi| h3 x 1 |phi> =', dot_product(vec, r), ' MeV'
    call p_apply(r, w)
    write (*, '(a,es9.2,a)') '    |P H phi - E phi| =', sqrt(dot_product(w - ev * vec, w - ev * vec)), ' MeV'
    write (*, '(a,i5,a,f16.10,a)') '    E after', jconv, ' iterations:', ev, ' MeV'
    if (eref /= 0.0_dp) write (*, '(a,f14.8,a,es9.2)') '    reference', eref, ', difference', ev - eref
    write (*, '(a,i6,a,f8.3,a,f8.3,a)') '    applications of Q:', 3 * (jconv + 1), ', time per application of Q', &
      tp / (3 * jconv), ' s, of H', th / jconv, ' s'
    call stage('checks of the vector')
  end subroutine lanczos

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

  !> Overlap with the Phi_3 file of the existing chain (same sector labels; the level-3 states are deterministic)
  subroutine compare(vec)
    real(dp), intent(in) :: vec(:)
    real(dp), allocatable :: ref(:), m(:, :)
    integer(int32) :: hd(2), dd(2)
    integer(int32), allocatable :: lab(:, :)
    integer :: uu, i, is, nmiss
    real(dp) :: ov, sg
    allocate (ref(nv)); ref = 0.0_dp; nmiss = 0
    open (newunit=uu, file=trim(refphi), access='stream', form='unformatted', status='old', action='read')
    read (uu) hd
    if (hd(1) /= 3) error stop 'compare: the file is not Phi_3'
    allocate (lab(7, hd(2))); read (uu) lab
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
    write (*, '(a,a)') '    reference Phi_3: ', trim(refphi)
    write (*, '(a,i7,a,i7,a,i5)') '    sectors: file', hd(2), ', V', cx%v%ps%ns, ', not found in V', nmiss
    write (*, '(a,f18.14,a,f18.14,a,es9.2)') '    norm of the file', sqrt(dot_product(ref, ref)), ', overlap', ov, &
      ', 1 - |overlap|', 1.0_dp - abs(ov)
    write (*, '(a,es9.2,a,es9.2)') '    largest |phi - sign ref|', maxval(abs(vec - sg * ref)), ', largest |ref|', maxval(abs(ref))
  end subroutine compare

  !> Writes Phi_3 to OUT_phi.bin: number of sectors and their labels, then shape and amplitudes of each sector.
  subroutine write_phi(vec)
    real(dp), intent(in) :: vec(:)
    integer :: uu, kk
    open (newunit=uu, file=trim(out) // '_phi.bin', access='stream', form='unformatted', status='replace', action='write')
    write (uu) int([3, cx%v%ps%ns], int32); write (uu) int(cx%v%ps%lab, int32)
    do kk = 1, cx%v%ps%ns
      write (uu) int(shape(cx%v%ps%s(kk)%m), int32); write (uu) vec(cx%v%off(kk) + 1:cx%v%off(kk + 1))
    end do
    close (uu)
    write (*, '(a,a)') '    wrote ', trim(out) // '_phi.bin'
  end subroutine write_phi
end program phi3_solve
