!> Validation 3 (partial-wave route), 5 and accuracy settings.
!> <Psi|V_k^(3)|Psi> for the model wave function of the test suite on the meshes of SPEC Sec. 2, term by term;
!> dependence on the partial-wave cutoff j <= 0 ... 5 of the input wave function; convergence with respect to
!> the numerical parameters of tnf_mod (angular points, coordinate meshes, interpolation of Psi, momentum mesh).
!>
!> usage: test_pw [quick]       ("quick": without the accuracy scan)
program test_pw
  use kinds
  use quadrature, only: radial_mesh
  use wavefunction
  use testwf
  use tnf_mod
  implicit none
  real(dp), parameter :: lambda = 450.0_dp
  real(dp) :: cc(5) = [-1.23_dp, -4.65_dp, 3.28_dp, 0.8918_dp, -0.38595_dp]
  character(len=2) :: tname(5) = ['c1', 'c3', 'c4', 'cD', 'cE']
  integer, parameter :: np = 56, nq = 64
  real(dp) :: p(np), wp(np), q(nq), wq(nq)
  integer :: nch, n32
  integer, allocatable :: l(:), s(:), j(:), t(:), lamb(:), twoI(:), twoT(:)
  integer, allocatable :: l2(:), s2(:), j2(:), t2(:), lamb2(:), twoI2(:), twoT2(:)
  real(dp), allocatable :: psi(:, :, :), psit(:, :, :), vpsi(:, :, :, :), vref(:, :, :, :), psi2(:, :, :), v2(:, :, :)
  real(dp) :: ev(5), evref(5), nrm, nj(0:5), wt(5), evj(5, 0:5, 2), dlow(5, 0:5), mi, den, num, t0
  integer :: ic, jm, k, iq, c0, c1, rate, u, ist0
  logical :: quick
  character(len=32) :: arg

  quick = .false.
  if (command_argument_count() >= 1) then
    call get_command_argument(1, arg); quick = (trim(arg) == 'quick')
  end if
  write (*, '(a)') '=== test_pw: expectation values of V^(3) for the model wave function, partial waves ==='
  call setup_model(seed_default)
  call print_model(6)
  call radial_mesh(44, 12, 1.0_dp, 5.0_dp, 18.0_dp, p, wp)
  call radial_mesh(52, 12, 1.0_dp, 5.0_dp, 18.0_dp, q, wq)
  call make_channels(5, 99, 99, .false., nch, l, s, j, t, lamb, twoI, twoT)
  allocate (psi(np, nq, nch), psit(np, nq, nch), vpsi(np, nq, nch, 5), vref(np, nq, nch, 5))
  call project_model(np, p, nq, q, nch, l, s, j, t, lamb, twoI, twoT, 1, 0, psi, mi)
  nrm = pw_dot(np, p, wp, nq, q, wq, nch, psi, psi)
  write (*, '(a,i3,a,i3,a,i3)') ' meshes: p', np, ' points (44 + 12; 1, 5, 18 fm^-1), q', nq, &
    ' points (52 + 12; 1, 5, 18 fm^-1); channels (j <= 5, T = 1/2):', nch
  write (*, '(a,f14.10,a,es9.1)') ' norm of the projected wave function:', nrm, ';  largest imaginary part:', mi
  nj = 0.0_dp
  do ic = 1, nch
    do iq = 1, nq
      nj(j(ic)) = nj(j(ic)) + wq(iq) * q(iq)**2 * sum(wp * p**2 * psi(:, iq, ic)**2)
    end do
  end do
  write (*, '(a,6f12.8)') ' norm carried by j <= 0 ... 5:', (sum(nj(0:jm)), jm = 0, 5)
  call check_antisymmetry()

  ! ---- wave-function file in the format of SPEC Sec. 4 (for tnf_driver)
  open (newunit=u, file='model_3He.bin', access='stream', form='unformatted', status='replace')
  write (u) 1, np, nq, nch
  write (u) 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp
  write (u) p, wp, q, wq
  write (u) l, s, j, t, lamb, twoI, twoT
  write (u) psi
  close (u)

  ! ---- default settings
  call system_clock(c0, rate)
  call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                nch, l, s, j, t, lamb, twoI, twoT, nch, l, s, j, t, lamb, twoI, twoT, 1)
  call system_clock(c1)
  t0 = real(c1 - c0, dp) / rate
  call tnf_info(6)
  write (*, '(a,f7.2,a)') ' time of tnf_init:', t0, ' s'
  do k = 1, 5
    wt = 0.0_dp; wt(k) = 1.0_dp
    call tnf_apply_terms(wt, psi, vref(:, :, :, k))
    evref(k) = pw_dot(np, p, wp, nq, q, wq, nch, psi, vref(:, :, :, k))
  end do
  write (*, *)
  write (*, '(a)') ' Expectation values for the model wave function (MeV), default settings:'
  write (*, '(a)') '   term     <Psi|V_k^(3)|Psi>      3 <Psi|V_k^(3)|Psi>'
  do k = 1, 5
    write (*, '(3x,a2,2f22.10)') tname(k), evref(k), 3.0_dp * evref(k)
  end do
  write (*, '(3x,a,2f21.10)') 'sum', sum(evref), 3.0_dp * sum(evref)
  call tnf_expect(psi, ev)
  write (*, '(a,es9.1)') ' tnf_expect against the sums above: ', maxval(abs(ev - evref))
  call system_clock(c0)
  call tnf_apply(psi, psit)
  call system_clock(c1)
  write (*, '(a,f7.3,a,es9.1)') ' time of one tnf_apply (all terms):', real(c1 - c0, dp) / rate, &
    ' s;  |tnf_apply - sum of the terms| =', maxval(abs(psit - sum(vref, dim=4)))

  ! ---- partial-wave cutoff of the input wave function
  do jm = 0, 5
    psit = psi
    do ic = 1, nch
      if (j(ic) > jm) psit(:, :, ic) = 0.0_dp
    end do
    do k = 1, 5
      wt = 0.0_dp; wt(k) = 1.0_dp
      call tnf_apply_terms(wt, psit, vpsi(:, :, :, k))
      evj(k, jm, 1) = pw_dot(np, p, wp, nq, q, wq, nch, psi, vpsi(:, :, :, k))
      evj(k, jm, 2) = pw_dot(np, p, wp, nq, q, wq, nch, psit, vpsi(:, :, :, k))
      ! V^(3) Psi in the output channels with j <= 1, relative to the result with j <= 5
      num = 0.0_dp; den = 0.0_dp
      do ic = 1, nch
        if (j(ic) > 1) cycle
        do iq = 1, nq
          num = num + wq(iq) * q(iq)**2 * sum(wp * p**2 * (vpsi(:, iq, ic, k) - vref(:, iq, ic, k))**2)
          den = den + wq(iq) * q(iq)**2 * sum(wp * p**2 * vref(:, iq, ic, k)**2)
        end do
      end do
      dlow(k, jm) = sqrt(num / max(den, tiny(1.0_dp)))
    end do
  end do
  write (*, *)
  write (*, '(a)') ' Dependence on the cutoff j <= jmax of the input wave function (output: all channels j <= 5):'
  write (*, '(a)') ' (a) 3 <Psi|V_k^(3)|Psi_jmax> (MeV), bra complete'
  write (*, '(a)') '   jmax        c1             c3             c4             cD             cE             sum'
  do jm = 0, 5
    write (*, '(i6,6f15.8)') jm, 3.0_dp * evj(:, jm, 1), 3.0_dp * sum(evj(:, jm, 1))
  end do
  write (*, '(a)') ' (b) 3 <Psi_jmax|V_k^(3)|Psi_jmax> (MeV), bra and ket cut'
  do jm = 0, 5
    write (*, '(i6,6f15.8)') jm, 3.0_dp * evj(:, jm, 2), 3.0_dp * sum(evj(:, jm, 2))
  end do
  write (*, '(a)') ' (c) || V_k^(3) (Psi_jmax - Psi) || / || V_k^(3) Psi ||, output channels with j <= 1 (10 channels)'
  do jm = 0, 5
    write (*, '(i6,5es15.4)') jm, dlow(:, jm)
  end do

  ! ---- T = 3/2 channels in the tables (the model has T = 1/2): same result, time with 63 channels
  call make_channels(5, 99, 99, .true., n32, l2, s2, j2, t2, lamb2, twoI2, twoT2)
  allocate (psi2(np, nq, n32), v2(np, nq, n32))
  psi2 = 0.0_dp; psi2(:, :, 1:nch) = psi
  if (any(l2(1:nch) /= l) .or. any(twoT2(1:nch) /= 1)) error stop 'channel order'
  call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                n32, l2, s2, j2, t2, lamb2, twoI2, twoT2, n32, l2, s2, j2, t2, lamb2, twoI2, twoT2, 1)
  call system_clock(c0)
  call tnf_apply(psi2, v2)
  call system_clock(c1)
  write (*, *)
  write (*, '(a,i3,a,f7.3,a)') ' with the T = 3/2 channels in the tables (', n32, ' channels): time of one tnf_apply', &
    real(c1 - c0, dp) / rate, ' s'
  write (*, '(a,es9.1,a,es9.1)') '   largest change of V^(3) Psi in the T = 1/2 channels:', &
    maxval(abs(v2(:, :, 1:nch) - sum(vref, dim=4))), ';  largest |V^(3) Psi| in the T = 3/2 channels:', &
    maxval(abs(v2(:, :, nch + 1:n32)))

  if (quick) stop

  ! ---- accuracy scan for two states
  do ist0 = 1, 2
    call accuracy_scan(ist0)
  end do

contains

  !> Antisymmetry of the model wave function (psi_eval, all 64 spin-isospin components) under the exchange of two
  !> nucleons at random momenta with k1 + k2 + k3 = 0:  Psi(k_P; m_P; t_P) = -Psi(k; m; t).
  subroutine check_antisymmetry()
    integer, parameter :: npt = 200
    integer, parameter :: pr(3, 3) = reshape([2, 1, 3, 3, 2, 1, 1, 3, 2], [3, 3])
    real(dp) :: k(3, 3), kp(3, 3), pv(3), qv(3), dev(3), big, u(3)
    complex(dp) :: ca(8, 8), cb(8, 8)
    integer :: ipt, ix, m(3), tt(3), m1, m2, m3, t1, t2, t3, n, is, it, js, jt, iM, iMT
    integer, allocatable :: seed(:)
    call random_seed(size=n); allocate (seed(n)); seed = 4711; call random_seed(put=seed)
    dev = 0.0_dp; big = 0.0_dp
    do ipt = 1, npt
      do ix = 1, 2
        call random_number(u); k(:, ix) = 2.4_dp * (u - 0.5_dp)
      end do
      k(:, 3) = -k(:, 1) - k(:, 2)
      do iM = 1, 2
        do iMT = 1, 2
          pv = 0.5_dp * (k(:, 1) - k(:, 2)); qv = k(:, 3)
          call psi_eval(pv, qv, iM, iMT, ca)
          big = max(big, maxval(abs(ca)))
          do ix = 1, 3
            kp = k(:, pr(:, ix))
            pv = 0.5_dp * (kp(:, 1) - kp(:, 2)); qv = kp(:, 3)
            call psi_eval(pv, qv, iM, iMT, cb)
            do m3 = -1, 1, 2; do m2 = -1, 1, 2; do m1 = -1, 1, 2
              m = [m1, m2, m3]
              is = istate(m1, m2, m3); js = istate(m(pr(1, ix)), m(pr(2, ix)), m(pr(3, ix)))
              do t3 = -1, 1, 2; do t2 = -1, 1, 2; do t1 = -1, 1, 2
                tt = [t1, t2, t3]
                it = istate(t1, t2, t3); jt = istate(tt(pr(1, ix)), tt(pr(2, ix)), tt(pr(3, ix)))
                dev(ix) = max(dev(ix), abs(cb(js, jt) + ca(is, it)))
              end do; end do; end do
            end do; end do; end do
          end do
        end do
      end do
    end do
    write (*, '(a,i4,a)') ' antisymmetry of the model wave function in three dimensions (psi_eval,', npt, &
      ' random sets of momenta up to 1.2 fm^-1 per component, M and M_T = +-1/2):'
    write (*, '(a,3es10.2,a,es10.2)') '   max |Psi(P k, P m, P t) + Psi(k, m, t)| for P = (12), (13), (23):', dev, &
      ';  largest |Psi|:', big
  end subroutine check_antisymmetry

  subroutine set_mesh(scale, rmax, smax)
    real(dp), intent(in) :: scale, rmax, smax
    tnf_nrpan = 4; tnf_nspan = 4
    tnf_redge(0:4) = [0.0_dp, 3.0_dp, 6.0_dp, 12.0_dp, rmax]
    tnf_sedge(0:4) = [0.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, smax]
    tnf_nrpts(1:4) = nint(scale * [48, 40, 48, 32])
    tnf_nspts(1:4) = nint(scale * [36, 32, 44, 28])
    ! keep the density of points in the last panel
    tnf_nrpts(4) = nint(scale * 32 * (rmax - 12.0_dp) / 8.0_dp)
    tnf_nspts(4) = nint(scale * 28 * (smax - 8.0_dp) / 6.0_dp)
  end subroutine set_mesh

  !> The test state number ist on a momentum mesh: 1 = model wave function, 2 = state with a realistic range.
  subroutine make_state(ist, mp, pp, mq, qq, f)
    integer, intent(in) :: ist, mp, mq
    real(dp), intent(in) :: pp(mp), qq(mq)
    real(dp), intent(out) :: f(mp, mq, nch)
    real(dp) :: nn
    if (ist == 1) then
      call project_model(mp, pp, mq, qq, nch, l, s, j, t, lamb, twoI, twoT, 1, 0, f)
    else
      call tail_state(mp, pp, mq, qq, nch, l, j, lamb, 0.43_dp, 2.3_dp, 0.3_dp, f)
      nn = 0.14320_dp        ! fixed number, close to the norm of this state
      f = f / sqrt(nn)
    end if
  end subroutine make_state

  subroutine accuracy_scan(ist)
    integer, intent(in) :: ist
    integer, parameter :: mp = 160, mq = 160
    real(dp) :: pc(mp + np), wpc(mp + np), qc(mq + nq), wqc(mq + nq)
    real(dp), allocatable :: psif(:, :, :), vf(:, :, :)
    integer :: kk
    write (*, *)
    if (ist == 1) then
      write (*, '(a)') ' Accuracy settings, model wave function (compact, strong components at high momenta)'
    else
      write (*, '(a)') ' Accuracy settings, state with a realistic range: a p^l q^lam exp(-K^2/2.3^2)/(K^2 + 0.43^2)^(2+(l+lam)/2)'
    end if
    call make_state(ist, np, p, nq, q, psi)
    write (*, '(a,f14.10)') '   norm of the state on the meshes of SPEC:', pw_dot(np, p, wp, nq, q, wq, nch, psi, psi)
    ! reference: the state enters on fine momentum meshes (120 + 40 points, quadrature of that mesh); V Psi is
    ! evaluated in addition at the mesh points of SPEC, which are appended with weight zero
    call radial_mesh(120, 40, 1.0_dp, 5.0_dp, 18.0_dp, pc(1:mp), wpc(1:mp))
    call radial_mesh(120, 40, 1.0_dp, 5.0_dp, 18.0_dp, qc(1:mq), wqc(1:mq))
    pc(mp + 1:) = p; wpc(mp + 1:) = 0.0_dp; qc(mq + 1:) = q; wqc(mq + 1:) = 0.0_dp
    allocate (psif(mp + np, mq + nq, nch), vf(mp + np, mq + nq, nch))
    call make_state(ist, mp + np, pc, mq + nq, qc, psif)
    write (*, '(a,f14.10)') '   norm of the state on the fine meshes   :', pw_dot(mp + np, pc, wpc, mq + nq, qc, wqc, nch, psif, psif)
    tnf_nx = 96; tnf_interp = 0; tnf_nxD = 400
    call set_mesh(2.0_dp, 30.0_dp, 20.0_dp)
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), mp + np, pc, wpc, mq + nq, qc, wqc, &
                  nch, l, s, j, t, lamb, twoI, twoT, nch, l, s, j, t, lamb, twoI, twoT, 1)
    do kk = 1, 5
      wt = 0.0_dp; wt(kk) = 1.0_dp
      call tnf_apply_terms(wt, psif, vf)
      evref(kk) = pw_dot(mp + np, pc, wpc, mq + nq, qc, wqc, nch, psif, vf)
      vref(:, :, :, kk) = vf(mp + 1:, mq + 1:, :)
    end do
    deallocate (psif, vf)
    write (*, '(a)') '   reference: Psi on momentum meshes with 120 + 40 points for p and q; x 96 points, r 400 points up to 30 fm,'
    write (*, '(a)') '   R 328 points up to 20 fm, cD kernel 400 points:'
    write (*, '(a,5f14.8)') '   3 <Psi|V_k^(3)|Psi> (MeV), k = c1, c3, c4, cD, cE:', 3.0_dp * evref
    write (*, '(a)') '   Columns: deviation of 3 <Psi|V_k^(3)|Psi> (MeV) from the reference; largest deviation of V_k^(3) Psi at a mesh'
    write (*, '(a)') '   point of SPEC from the reference, relative to the largest |V_k^(3) Psi|.'
    write (*, '(a)') '   setting (momentum meshes of SPEC)            c1          c3          c4          cD          cE       max dev of V Psi (c1, c3, c4)'
    call scan('default                               ', 48, 1.0_dp, 20.0_dp, 14.0_dp, 0, 7, 200)
    call scan('x points 24                           ', 24, 1.0_dp, 20.0_dp, 14.0_dp, 0, 7, 200)
    call scan('x points 32                           ', 32, 1.0_dp, 20.0_dp, 14.0_dp, 0, 7, 200)
    call scan('x points 64                           ', 64, 1.0_dp, 20.0_dp, 14.0_dp, 0, 7, 200)
    call scan('r, R points x 0.5                     ', 48, 0.5_dp, 20.0_dp, 14.0_dp, 0, 7, 200)
    call scan('r, R points x 0.75                    ', 48, 0.75_dp, 20.0_dp, 14.0_dp, 0, 7, 200)
    call scan('r, R points x 1.5                     ', 48, 1.5_dp, 20.0_dp, 14.0_dp, 0, 7, 200)
    call scan('rmax = 14, Rmax = 10 fm               ', 48, 1.0_dp, 14.0_dp, 10.0_dp, 0, 7, 200)
    call scan('rmax = 16, Rmax = 11 fm               ', 48, 1.0_dp, 16.0_dp, 11.0_dp, 0, 7, 200)
    call scan('rmax = 26, Rmax = 18 fm               ', 48, 1.0_dp, 26.0_dp, 18.0_dp, 0, 7, 200)
    call scan('Psi: cubic splines                    ', 48, 1.0_dp, 20.0_dp, 14.0_dp, 1, 7, 200)
    call scan('Psi: local polynomials of degree 3    ', 48, 1.0_dp, 20.0_dp, 14.0_dp, 2, 3, 200)
    call scan('Psi: local polynomials of degree 7    ', 48, 1.0_dp, 20.0_dp, 14.0_dp, 2, 7, 200)
    call scan('Psi: local polynomials of degree 11   ', 48, 1.0_dp, 20.0_dp, 14.0_dp, 2, 11, 200)
    call scan('cD kernel: 100 angular points         ', 48, 1.0_dp, 20.0_dp, 14.0_dp, 0, 7, 100)
    call scan('cD kernel: 400 angular points         ', 48, 1.0_dp, 20.0_dp, 14.0_dp, 0, 7, 400)
    call scan('all finer: x 96, points x 2, 30/20 fm ', 96, 2.0_dp, 30.0_dp, 20.0_dp, 0, 7, 400)
  end subroutine accuracy_scan

  subroutine scan(label, nxx, scale, rmax, smax, interp, ideg, nxd)
    character(len=*), intent(in) :: label
    integer, intent(in) :: nxx, interp, ideg, nxd
    real(dp), intent(in) :: scale, rmax, smax
    real(dp) :: e(5), dv(3)
    integer :: kk
    tnf_nx = nxx; tnf_interp = interp; tnf_ideg = ideg; tnf_nxD = nxd
    call set_mesh(scale, rmax, smax)
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                  nch, l, s, j, t, lamb, twoI, twoT, nch, l, s, j, t, lamb, twoI, twoT, 1)
    do kk = 1, 5
      wt = 0.0_dp; wt(kk) = 1.0_dp
      call tnf_apply_terms(wt, psi, vpsi(:, :, :, kk))
      e(kk) = pw_dot(np, p, wp, nq, q, wq, nch, psi, vpsi(:, :, :, kk))
      if (kk <= 3) dv(kk) = maxval(abs(vpsi(:, :, :, kk) - vref(:, :, :, kk))) / maxval(abs(vref(:, :, :, kk)))
    end do
    write (*, '(3x,a38,5es12.3,2x,3es10.2)') label, 3.0_dp * (e - evref), dv
    tnf_nx = 48; tnf_interp = 0; tnf_ideg = 7; tnf_nxD = 200
    call set_mesh(1.0_dp, 20.0_dp, 14.0_dp)
  end subroutine scan
end program test_pw
