!> Stand-alone driver: reads a wave-function file of SPEC.md Sec. 4 (the full wave function Psi = (1 + P) psi) and
!> prints the expectation value of the N2LO three-nucleon force term by term,
!>   <V_3N> = 3 <Psi|V^(3)|Psi>
!> (also divided by <Psi|Psi> of the channels in the file).
!>
!> usage: tnf_driver file.bin [key=value ...]
!>   lambda=450       cutoff in MeV
!>   cD=, cE=         default: 0.8918, -0.38595 for lambda = 450;  -1.2788, -0.38214 for lambda = 500
!>   c1=, c3=, c4=    default -1.23, -4.65, 3.28 GeV^-1
!>   interp=0         0: Psi enters with the quadrature of its mesh; 1: cubic splines; 2: local polynomials (ideg=7)
!>   nx=48            points in x = cos(r, R)
!>   scale=1          factor for the numbers of points in r and R
!>   rmax=20 smax=14  upper ends of the meshes in r and R (fm)
!>   check=1          repeat with finer numerical settings and print the changes (default 1; check=0: skip)
program tnf_driver
  use kinds
  use tnf_mod
  use omp_lib
  implicit none
  character(len=512) :: fname, arg, key, val
  integer :: twoMT, np, nq, nch, u, ios, narg, ia, ie, k, ic, iq, check, jm, c0, c1, rate, jmax
  real(dp) :: efile(4), lambda, cc(5), scale, rmax, smax, norm, norm32, ev(5), ev32(5), ev0(5), wt(5), t_init, t_apply, e
  logical :: have_cd, have_ce, bad
  real(dp), allocatable :: p(:), wp(:), q(:), wq(:), psi(:, :, :), vpsi(:, :, :), ptr(:, :, :)
  integer, allocatable :: l(:), s(:), j(:), t(:), lamb(:), twoI(:), twoT(:)
  character(len=2) :: tname(5) = ['c1', 'c3', 'c4', 'cD', 'cE']

  narg = command_argument_count()
  if (narg < 1) then
    write (*, '(a)') 'usage: tnf_driver file.bin [lambda=450] [cD= cE=] [c1= c3= c4=] [interp=0] [nx=48] [scale=1] [rmax=20] [smax=14] [check=1]'
    stop 1
  end if
  call get_command_argument(1, fname)
  lambda = 450.0_dp; cc = [-1.23_dp, -4.65_dp, 3.28_dp, 0.0_dp, 0.0_dp]
  have_cd = .false.; have_ce = .false.
  scale = 1.0_dp; rmax = 20.0_dp; smax = 14.0_dp; check = 1
  do ia = 2, narg
    call get_command_argument(ia, arg)
    ie = index(arg, '=')
    if (ie == 0) then
      write (*, '(2a)') 'tnf_driver: argument not understood: ', trim(arg); stop 1
    end if
    key = arg(1:ie - 1); val = arg(ie + 1:)
    select case (trim(key))
    case ('lambda'); read (val, *) lambda
    case ('c1'); read (val, *) cc(1)
    case ('c3'); read (val, *) cc(2)
    case ('c4'); read (val, *) cc(3)
    case ('cD'); read (val, *) cc(4); have_cd = .true.
    case ('cE'); read (val, *) cc(5); have_ce = .true.
    case ('interp'); read (val, *) tnf_interp
    case ('ideg'); read (val, *) tnf_ideg
    case ('nx'); read (val, *) tnf_nx
    case ('scale'); read (val, *) scale
    case ('rmax'); read (val, *) rmax
    case ('smax'); read (val, *) smax
    case ('check'); read (val, *) check
    case default
      write (*, '(2a)') 'tnf_driver: unknown key: ', trim(key); stop 1
    end select
  end do
  if (.not. (have_cd .and. have_ce)) then
    if (abs(lambda - 450.0_dp) < 1.0e-6_dp) then
      if (.not. have_cd) cc(4) = 0.8918_dp
      if (.not. have_ce) cc(5) = -0.38595_dp
    else if (abs(lambda - 500.0_dp) < 1.0e-6_dp) then
      if (.not. have_cd) cc(4) = -1.2788_dp
      if (.not. have_ce) cc(5) = -0.38214_dp
    else
      write (*, '(a)') 'tnf_driver: give cD= and cE= for this cutoff'; stop 1
    end if
  end if

  ! ---- wave-function file (SPEC Sec. 4)
  open (newunit=u, file=trim(fname), access='stream', form='unformatted', status='old', action='read', iostat=ios)
  if (ios /= 0) then
    write (*, '(2a)') 'tnf_driver: cannot open ', trim(fname); stop 1
  end if
  read (u, iostat=ios) twoMT, np, nq, nch
  if (ios /= 0 .or. np < 1 .or. nq < 1 .or. nch < 1 .or. np > 100000 .or. nq > 100000 .or. nch > 100000 .or. abs(twoMT) /= 1) then
    write (*, '(a,4i12)') 'tnf_driver: header not understood: twoMT, np, nq, nch =', twoMT, np, nq, nch; stop 1
  end if
  allocate (p(np), wp(np), q(nq), wq(nq), l(nch), s(nch), j(nch), t(nch), lamb(nch), twoI(nch), twoT(nch), psi(np, nq, nch))
  read (u, iostat=ios) efile, p, wp, q, wq, l, s, j, t, lamb, twoI, twoT, psi
  if (ios /= 0) then
    write (*, '(a)') 'tnf_driver: file too short'; stop 1
  end if
  close (u)

  write (*, '(a)') '=== tnf_driver: expectation value of the N2LO three-nucleon force (SMS regulator, arXiv:2012.12396) ==='
  write (*, '(2a)') ' file: ', trim(fname)
  write (*, '(a,i3,a,i4,a,i4,a,i4)') ' 2 M_T =', twoMT, ' (+1: 3He, -1: 3H);  np =', np, ', nq =', nq, ', channels:', nch
  write (*, '(a,4f14.6)') ' E, <T>, <V_NN>, <V_3N> in the file (MeV):', efile
  write (*, '(a,f8.4,a,f8.4,a,f8.4,a,f8.4,a)') ' mesh: p up to', p(np), ' fm^-1 (largest of the mesh:', maxval(p), '), q up to', q(nq), &
    ' (', maxval(q), ')'
  write (*, '(a,i2,a,i2,a,i2,a,i3,a,i3)') ' channels: j <=', maxval(j), ', l <=', maxval(l), ', lam <=', maxval(lamb), &
    ';  with T = 1/2:', count(twoT == 1), ', with T = 3/2:', count(twoT == 3)
  bad = .false.
  do ic = 1, nch
    if (mod(l(ic) + s(ic) + t(ic), 2) == 0) bad = .true.
    if (mod(l(ic) + lamb(ic), 2) /= mod(l(1) + lamb(1), 2)) bad = .true.
  end do
  if (bad) write (*, '(a)') ' WARNING: the channel table contains pair-symmetric channels or channels of both parities'
  norm = 0.0_dp; norm32 = 0.0_dp
  do ic = 1, nch
    e = 0.0_dp
    do iq = 1, nq
      e = e + wq(iq) * q(iq)**2 * sum(wp * p**2 * psi(:, iq, ic)**2)
    end do
    norm = norm + e
    if (twoT(ic) == 3) norm32 = norm32 + e
  end do
  write (*, '(a,f14.10,a,es12.4)') ' <Psi|Psi> =', norm, ';  part with T = 3/2:', norm32
  write (*, '(a,f8.2,a,3f9.4,a,2f10.5)') ' Lambda =', lambda, ' MeV;  c1, c3, c4 =', cc(1:3), ' GeV^-1;  cD, cE =', cc(4:5)
  write (*, '(a,i3)') ' threads:', omp_get_max_threads()

  ! ---- expectation values
  allocate (vpsi(np, nq, nch), ptr(np, nq, nch))
  call set_mesh(scale, rmax, smax)
  call system_clock(c0, rate)
  call init()
  call system_clock(c1); t_init = real(c1 - c0, dp) / rate
  call tnf_info(6)
  call system_clock(c0)
  call tnf_apply(psi, vpsi)
  call system_clock(c1); t_apply = real(c1 - c0, dp) / rate
  write (*, '(a,f8.2,a,f8.3,a)') ' time: tnf_init', t_init, ' s, one tnf_apply', t_apply, ' s'
  call expect(psi, ev, ev32)
  ev0 = ev
  write (*, *)
  write (*, '(a)') ' term     3 <Psi|V_k^(3)|Psi>    3 <Psi|V_k^(3)|Psi>/<Psi|Psi>    part of the first column from T = 3/2   (MeV)'
  do k = 1, 5
    write (*, '(2x,a2,f22.10,f24.10,es32.4)') tname(k), 3.0_dp * ev(k), 3.0_dp * ev(k) / norm, 3.0_dp * ev32(k)
  end do
  write (*, '(2x,a,f20.10,f24.10,es32.4)') 'sum ', 3.0_dp * sum(ev), 3.0_dp * sum(ev) / norm, 3.0_dp * sum(ev32)
  write (*, '(a,f12.6,a,f12.6,a)') ' <V_3N> = 3 <Psi|V^(3)|Psi> =', 3.0_dp * sum(ev), ' MeV   (divided by <Psi|Psi>:', &
    3.0_dp * sum(ev) / norm, ' MeV)'
  write (*, '(a,f12.6,a,f12.6,a,f12.6,a)') '   two-pion exchange', 3.0_dp * sum(ev(1:3)), ',  cD', 3.0_dp * ev(4), &
    ',  cE', 3.0_dp * ev(5), ' MeV'

  ! ---- dependence on the partial-wave cutoff of the wave function
  jmax = maxval(j)
  write (*, *)
  write (*, '(a)') ' Wave function restricted to the channels with j <= jmax on both sides: 3 <Psi|V_k^(3)|Psi> (MeV)'
  write (*, '(a)') ' jmax  channels       c1            c3            c4            cD            cE           sum'
  do jm = 0, jmax
    ptr = psi
    do ic = 1, nch
      if (j(ic) > jm) ptr(:, :, ic) = 0.0_dp
    end do
    call expect(ptr, ev, ev32)
    write (*, '(i4,i9,2x,6f14.8)') jm, count(j <= jm), 3.0_dp * ev, 3.0_dp * sum(ev)
  end do

  ! ---- numerical settings
  if (check /= 0) then
    write (*, *)
    write (*, '(a)') ' Numerical settings: change of 3 <Psi|V_k^(3)|Psi> (MeV) with respect to the values above'
    write (*, '(a)') ' setting                                      c1          c3          c4          cD          cE         sum'
    call variant('x points 32                           ', 32, scale, rmax, smax, tnf_interp, tnf_nxD)
    call variant('x points 64                           ', 64, scale, rmax, smax, tnf_interp, tnf_nxD)
    call variant('r, R points x 0.75                    ', tnf_nx, 0.75_dp * scale, rmax, smax, tnf_interp, tnf_nxD)
    call variant('r, R points x 1.5                     ', tnf_nx, 1.5_dp * scale, rmax, smax, tnf_interp, tnf_nxD)
    call variant('upper ends of r and R x 0.75          ', tnf_nx, scale, 0.75_dp * rmax, 0.75_dp * smax, tnf_interp, tnf_nxD)
    call variant('upper ends of r and R x 1.3           ', tnf_nx, scale, 1.3_dp * rmax, 1.3_dp * smax, tnf_interp, tnf_nxD)
    call variant('cD kernel: 400 angular points         ', tnf_nx, scale, rmax, smax, tnf_interp, 400)
    call variant('Psi: quadrature of its mesh (interp=0)', tnf_nx, scale, rmax, smax, 0, tnf_nxD)
    call variant('Psi: cubic splines (interp=1)         ', tnf_nx, scale, rmax, smax, 1, tnf_nxD)
    call variant('Psi: polynomials, degree 7 (interp=2)  ', tnf_nx, scale, rmax, smax, 2, tnf_nxD)
  end if

contains

  subroutine init()
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                  nch, l, s, j, t, lamb, twoI, twoT, nch, l, s, j, t, lamb, twoI, twoT, twoMT)
  end subroutine init

  !> Meshes in r and R: the default panels of the module with the numbers of points scaled; the last panel is
  !> extended (or shortened) to rmax and smax with the same density of points.
  subroutine set_mesh(sc, rm, sm)
    real(dp), intent(in) :: sc, rm, sm
    tnf_nrpan = 4; tnf_nspan = 4
    tnf_redge(0:4) = [0.0_dp, 3.0_dp, 6.0_dp, 12.0_dp, max(rm, 13.0_dp)]
    tnf_sedge(0:4) = [0.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, max(sm, 9.0_dp)]
    tnf_nrpts(1:4) = nint(sc * [48, 40, 48, 32])
    tnf_nspts(1:4) = nint(sc * [36, 32, 44, 28])
    tnf_nrpts(4) = max(4, nint(sc * 32 * (tnf_redge(4) - 12.0_dp) / 8.0_dp))
    tnf_nspts(4) = max(4, nint(sc * 28 * (tnf_sedge(4) - 8.0_dp) / 6.0_dp))
  end subroutine set_mesh

  !> e(k) = <f|V_k^(3)|f>; e32(k): the part from the output channels with T = 3/2.
  subroutine expect(f, e5, e32)
    real(dp), intent(in) :: f(np, nq, nch)
    real(dp), intent(out) :: e5(5), e32(5)
    real(dp) :: ech
    integer :: kk, i, iqq
    do kk = 1, 5
      wt = 0.0_dp; wt(kk) = 1.0_dp
      call tnf_apply_terms(wt, f, vpsi)
      e5(kk) = 0.0_dp; e32(kk) = 0.0_dp
      do i = 1, nch
        ech = 0.0_dp
        do iqq = 1, nq
          ech = ech + wq(iqq) * q(iqq)**2 * sum(wp * p**2 * f(:, iqq, i) * vpsi(:, iqq, i))
        end do
        e5(kk) = e5(kk) + ech
        if (twoT(i) == 3) e32(kk) = e32(kk) + ech
      end do
    end do
  end subroutine expect

  subroutine variant(label, nxx, sc, rm, sm, interp, nxd)
    character(len=*), intent(in) :: label
    integer, intent(in) :: nxx, interp, nxd
    real(dp), intent(in) :: sc, rm, sm
    integer :: nx0, in0, nd0
    real(dp) :: e5(5), e32(5)
    nx0 = tnf_nx; in0 = tnf_interp; nd0 = tnf_nxD
    tnf_nx = nxx; tnf_interp = interp; tnf_nxD = nxd
    call set_mesh(sc, rm, sm)
    call init()
    call expect(psi, e5, e32)
    write (*, '(1x,a39,6es12.3)') label, 3.0_dp * (e5 - ev0), 3.0_dp * sum(e5 - ev0)
    tnf_nx = nx0; tnf_interp = in0; tnf_nxD = nd0
    call set_mesh(scale, rmax, smax)
  end subroutine variant
end program tnf_driver
