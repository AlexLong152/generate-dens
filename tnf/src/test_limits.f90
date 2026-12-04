!> Validation 4: limits and closed forms.
!>   1. C(Lambda) -> -1/3.
!>   2. The coordinate-space matrix V_{alpha alpha'}(r, R) of the two-pion exchange for increasing Lambda against
!>      the matrix built from the unregularised functions  U = exp(-M x)/(4 pi x)  (no contact terms at x > 0).
!>   3. cD term for lam = lam' = 0 against closed forms: at finite Lambda (exponential integrals) and for
!>      Lambda -> infinity (logarithm).
!>   4. cE term: closed form.
!>   5. The unregularised c3 and c4 terms in coordinate space against the Fujita-Miyazawa form.
!> The limit of the partial-wave matrix elements of the two-pion exchange is in test_me (argument noreg).
program test_limits
  use kinds
  use quadrature, only: radial_mesh
  use tnf_mod
  use tnf_literal
  implicit none
  real(dp) :: cc(5) = [-1.23_dp, -4.65_dp, 3.28_dp, 0.8918_dp, -0.38595_dp]
  character(len=2) :: tname(5) = ['c1', 'c3', 'c4', 'cD', 'cE']
  integer, parameter :: nch = 6, nlam = 7, npt = 4, mxt = 160
  integer :: chn(7, nch) = reshape([ &
             0, 0, 0, 1, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1, 2, 1, 1, 0, 0, 1, 1, 0, 1, 1, 0, 2, 3, 1, &
             1, 1, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 3, 1], [7, nch])
  real(dp) :: lams(nlam) = [450.0_dp, 700.0_dp, 1000.0_dp, 2000.0_dp, 5000.0_dp, 20000.0_dp, 100000.0_dp]
  real(dp) :: pts(2, npt) = reshape([1.0_dp, 0.8_dp, 2.2_dp, 1.5_dp, 0.6_dp, 2.0_dp, 3.0_dp, 0.5_dp], [2, npt])
  real(dp) :: mom(4, 4) = reshape([0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.7_dp, 0.0_dp, 1.3_dp, &
                                   0.8_dp, 1.9_dp, 1.2_dp, 0.6_dp, 0.4_dp, 3.0_dp, 0.3_dp, 2.0_dp], [4, 4])
  real(dp) :: p(2), wp(2), v(nch, nch), vref(nch, nch, 3, npt), wt(3), cpl(5), mpi, lam, z, csub
  real(dp) :: chi1(8), chi2(8), eta1(8), eta2(8), co(mxt), sfac, kmod, kcf, kinf, zm, zp, big, lg, dd(4), t12, cf
  integer :: il, ip, k, nt, ist(mxt), ml(mxt), mla(mxt), i, im
  complex(dp) :: c13, c23, s13, s23

  write (*, '(a)') '=== test_limits: large cutoff and closed forms ==='
  call lit_init()
  call radial_mesh(2, 0, 1.0_dp, 5.0_dp, 18.0_dp, p, wp)
  mpi = tnf_Mpi / tnf_hbarc

  ! ---- 1. subtraction constant
  write (*, *)
  write (*, '(a)') ' 1. Subtraction constant C(Lambda); C + 1/3 = (2/3) (M/Lambda)^2 - (2 sqrt(pi)/3) (M/Lambda)^3 + ...'
  write (*, '(a)') '    Lambda (MeV)        C               C + 1/3      (2/3)(M/Lam)^2 - (2 sqrt(pi)/3)(M/Lam)^3'
  do il = 1, nlam
    z = tnf_Mpi / lams(il)
    write (*, '(f12.1,f20.12,2es16.6)') lams(il), lit_C(lams(il), tnf_Mpi), lit_C(lams(il), tnf_Mpi) + 1.0_dp / 3.0_dp, &
      2.0_dp / 3.0_dp * z**2 - 2.0_dp * sqrt(pi) / 3.0_dp * z**3
  end do

  ! ---- 2. coordinate-space matrix of the two-pion exchange
  call init_module(450.0_dp)
  tnf_unreg = .true.
  do ip = 1, npt
    do k = 1, 3
      wt = 0.0_dp; wt(k) = 1.0_dp
      call tnf_coord_matrix(pts(1, ip), pts(2, ip), wt, vref(:, :, k, ip))
    end do
  end do
  tnf_unreg = .false.
  write (*, *)
  write (*, '(a)') ' 2. Two-pion exchange in coordinate space: V_{a a''}(r, R) (six channels, J = 1/2) with the regularised functions'
  write (*, '(a)') '    against the unregularised ones, U = exp(-M x)/(4 pi x), i.e. the local N2LO force without regulator;'
  write (*, '(a)') '    largest deviation over the channel pairs relative to the largest element, at four points (r, R):'
  write (*, '(a,4(a,f3.1,a,f3.1,a))') '    Lambda (MeV)  term', ('     (', pts(1, ip), ',', pts(2, ip), ') fm', ip=1, npt)
  do il = 1, nlam
    call init_module(lams(il))
    do k = 1, 3
      wt = 0.0_dp; wt(k) = 1.0_dp
      do ip = 1, npt
        call tnf_coord_matrix(pts(1, ip), pts(2, ip), wt, v)
        dd(ip) = maxval(abs(v - vref(:, :, k, ip))) / maxval(abs(vref(:, :, k, ip)))
      end do
      write (*, '(f12.1,6x,a2,4es17.3)') lams(il), tname(k), dd
    end do
  end do
  write (*, '(a)') '    largest elements of the unregularised matrices (MeV):'
  do k = 1, 3
    write (*, '(18x,a2,4es17.6)') tname(k), (maxval(abs(vref(:, :, k, ip))), ip=1, npt)
  end do

  ! ---- 3. cD term, channels 1 (1S0, lam = 0) and 2 (3S1, lam = 0)
  ! spin-isospin factor S = <chi eta|T13 s1.s3 + T23 s2.s3|chi' eta'> from the explicit matrices
  call pw_terms(0, 0, 0, 0, 1, 1, 1, nt, ist, ml, mla, co)
  chi1 = 0.0_dp
  do i = 1, nt
    chi1(ist(i)) = co(i)
  end do
  call pw_terms(0, 1, 1, 0, 1, 1, 1, nt, ist, ml, mla, co)
  chi2 = 0.0_dp
  do i = 1, nt
    chi2(ist(i)) = co(i)
  end do
  call lit_isostate(1, 1, 1, eta1); call lit_isostate(0, 1, 1, eta2)
  c13 = dot_product(cmplx(eta1, 0.0_dp, dp), matmul(tij(:, :, 2), eta2)); c23 = dot_product(cmplx(eta1, 0.0_dp, dp), matmul(tij(:, :, 3), eta2))
  s13 = dot_product(cmplx(chi1, 0.0_dp, dp), matmul(sdots(:, :, 2), chi2)); s23 = dot_product(cmplx(chi1, 0.0_dp, dp), matmul(sdots(:, :, 3), chi2))
  sfac = real(c13 * s13 + c23 * s23, dp)
  write (*, *)
  write (*, '(a)') ' 3. cD term between the channels 1S0 (t = 1) and 3S1 (t = 0) with lam = 0, I = 1/2:'
  write (*, '(a)') '    <p q a|V_D^(3)|p'' q'' a''> = exp(-(p^2 + p''^2)/Lam^2) cpl_D S/(48 pi^4 q q'') { (1 + 3C) Lam^2 exp(-M^2/Lam^2)'
  write (*, '(a)') '        [exp(-(q-q'')^2/Lam^2) - exp(-(q+q'')^2/Lam^2)] - M^2 [E1(z-) - E1(z+)] },  z+- = ((q +- q'')^2 + M^2)/Lam^2,'
  write (*, '(a)') '    cpl_D = -hbarc g_A c_D/(8 F^4 Lambda_chi),  S = <T13 s1.s3 + T23 s2.s3>;  for Lambda -> infinity:'
  write (*, '(a)') '        -cpl_D S M^2/(48 pi^4 q q'') ln[((q+q'')^2 + M^2)/((q-q'')^2 + M^2)].'
  write (*, '(a,4f10.5,a,f10.5)') '    <tau1.tau3>, <s1.s3>, <tau2.tau3>, <s2.s3> =', real(c13), real(s13), real(c23), real(s23), ';  S =', sfac
  write (*, '(a)') '    Lambda (MeV)     p     q     p''    q''     module (MeV fm^6)    closed form        rel. dev.   (module - limit)/limit'
  do il = 1, nlam
    call init_module(lams(il))
    call tnf_strengths(cpl)
    lam = lams(il) / tnf_hbarc
    csub = lit_C(lam, mpi)
    do im = 1, 4
      kmod = tnf_me_d(1, mom(1, im), mom(2, im), 2, mom(3, im), mom(4, im))
      zm = ((mom(2, im) - mom(4, im))**2 + mpi**2) / lam**2; zp = ((mom(2, im) + mom(4, im))**2 + mpi**2) / lam**2
      ! (1 + 3C) Lam^2 exp(-M^2/Lam^2) [exp(-(q-q')^2/Lam^2) - exp(-(q+q')^2/Lam^2)] = (1 + 3C) Lam^2 [exp(-z-) - exp(-z+)]
      big = (1.0_dp + 3.0_dp * csub) * lam**2 * (exp(-zm) - exp(-zp)) - mpi**2 * (expint1(zm) - expint1(zp))
      kcf = exp(-(mom(1, im)**2 + mom(3, im)**2) / lam**2) * cpl(4) * sfac / (48.0_dp * pi**4 * mom(2, im) * mom(4, im)) * big
      lg = log(((mom(2, im) + mom(4, im))**2 + mpi**2) / ((mom(2, im) - mom(4, im))**2 + mpi**2))
      kinf = -cpl(4) * sfac * mpi**2 / (48.0_dp * pi**4 * mom(2, im) * mom(4, im)) * lg
      write (*, '(f12.1,2x,4f6.2,2es20.11,2es14.3)') lams(il), mom(:, im), kmod, kcf, kmod / kcf - 1.0_dp, kmod / kinf - 1.0_dp
    end do
  end do

  ! ---- 4. cE term
  call init_module(450.0_dp)
  call tnf_strengths(cpl)
  lam = 450.0_dp / tnf_hbarc
  write (*, *)
  write (*, '(a)') ' 4. cE term, l = lam = 0: <p q a|V_E^(3)|p'' q'' a> = hbarc c_E/(F^4 Lambda_chi) <tau1.tau2>/(4 pi^4)'
  write (*, '(a)') '    exp(-(p^2 + p''^2)/Lam^2 - 3 (q^2 + q''^2)/(4 Lam^2)),  <tau1.tau2> = 1 (t = 1), -3 (t = 0);  Lambda = 450 MeV:'
  write (*, '(a)') '    channel      p     q     p''    q''     module (MeV fm^6)    closed form        difference'
  do i = 1, 2
    t12 = 1.0_dp; if (chn(4, i) == 0) t12 = -3.0_dp
    do im = 3, 4
      cf = tnf_hbarc * cc(5) / ((tnf_Fpi / tnf_hbarc)**4 * tnf_LamChi / tnf_hbarc) * t12 / (4.0_dp * pi**4) &
           * exp(-(mom(1, im)**2 + mom(3, im)**2) / lam**2 - 0.75_dp * (mom(2, im)**2 + mom(4, im)**2) / lam**2)
      kmod = tnf_me_e(i, mom(1, im), mom(2, im), i, mom(3, im), mom(4, im))
      write (*, '(4x,a3,5x,4f6.2,2es20.11,es14.3)') merge('1S0', '3S1', i == 1), mom(:, im), kmod, cf, kmod - cf
    end do
  end do
  write (*, '(a,es20.11,a)') '    strength hbarc c_E/(F^4 Lambda_chi) =', cpl(5), ' MeV fm^6'

  call part5()

contains

  !> 5. The unregularised two-pion exchange (c3, c4) in the form of Fujita and Miyazawa:
  !>   V^(3) = A {X_13, X_23} {tau_1.tau_3, tau_2.tau_3} + Cc [X_13, X_23] [tau_1.tau_3, tau_2.tau_3],
  !>   X_i3 = Y(x_i) s_i.s_3 + T(x_i) S_i3,  Y(x) = exp(-M x)/(M x),  T = (1 + 3/(M x) + 3/(M x)^2) Y,
  !>   A = g_3 M^6/(576 pi^2) = g_A^2 c3 M^6/(1152 pi^2 F^4),   Cc = -g_4 M^6/(576 pi^2) = -g_A^2 c4 M^6/(2304 pi^2 F^4).
  subroutine part5()
    complex(dp) :: o(8, 8), o4(8, 8), x13(8, 8), x23(8, 8), vimp(64, 64), vfm(64, 64), ac(8, 8), cm(8, 8), ta(8, 8), tc(8, 8)
    real(dp) :: r(6), rv(3), bv(3), x1(3), x2(3), n1, n2, a1, e1, d1, a2, e2, d2, m1(3, 3), m2(3, 3), k3(3, 3), k4, aa, cf, y1, t1, &
                y2, t2, dmax, g(5)
    integer :: it, n, i, jj, ee, c, d, is, js, itt, jt
    integer, allocatable :: sd(:)
    call init_module(450.0_dp)
    call tnf_strengths(g)
    aa = g(2) * mpi**6 / (576.0_dp * pi**2); cf = -g(3) * mpi**6 / (576.0_dp * pi**2)
    call random_seed(size=n)
    allocate (sd(n)); sd = 2012; call random_seed(put=sd)
    tnf_unreg = .true.
    dmax = 0.0_dp
    do it = 1, 20
      call random_number(r)
      rv = 3.0_dp * (r(1:3) - 0.5_dp); bv = 3.0_dp * (r(4:6) - 0.5_dp)
      x1 = 0.5_dp * rv - bv; x2 = -0.5_dp * rv - bv
      n1 = sqrt(sum(x1 * x1)); n2 = sqrt(sum(x2 * x2))
      call tnf_radial(n1, a1, e1, d1); call tnf_radial(n2, a2, e2, d2)
      do i = 1, 3
        do jj = 1, 3
          m1(i, jj) = e1 * x1(i) * x1(jj); m2(i, jj) = e2 * x2(i) * x2(jj)
        end do
        m1(i, i) = m1(i, i) + a1; m2(i, i) = m2(i, i) + a2
      end do
      k3 = matmul(m1, transpose(m2))
      o = (0.0_dp, 0.0_dp); o4 = o
      do i = 1, 3
        do jj = 1, 3
          o = o + g(2) * k3(i, jj) * sisj(:, :, i, jj, 1, 2)
          do ee = 1, 3
            k4 = 0.0_dp
            do c = 1, 3
              do d = 1, 3
                if (leps(c, d, ee) /= 0.0_dp) k4 = k4 + leps(c, d, ee) * m1(i, c) * m2(jj, d)
              end do
            end do
            o4 = o4 + g(3) * k4 * matmul(sisj(:, :, i, jj, 1, 2), sgm(:, :, ee, 3))
          end do
        end do
      end do
      ! as implemented: T12 (x) o + T123 (x) o4
      ! Fujita-Miyazawa form
      y1 = exp(-mpi * n1) / (mpi * n1); t1 = (1.0_dp + 3.0_dp / (mpi * n1) + 3.0_dp / (mpi * n1)**2) * y1
      y2 = exp(-mpi * n2) / (mpi * n2); t2 = (1.0_dp + 3.0_dp / (mpi * n2) + 3.0_dp / (mpi * n2)**2) * y2
      x13 = (y1 - t1) * sdots(:, :, 2) + 3.0_dp * t1 * matmul(sdot(1, x1 / n1), sdot(3, x1 / n1))
      x23 = (y2 - t2) * sdots(:, :, 3) + 3.0_dp * t2 * matmul(sdot(2, x2 / n2), sdot(3, x2 / n2))
      ac = matmul(x13, x23) + matmul(x23, x13); cm = matmul(x13, x23) - matmul(x23, x13)
      ta = matmul(tij(:, :, 2), tij(:, :, 3)) + matmul(tij(:, :, 3), tij(:, :, 2))
      tc = matmul(tij(:, :, 2), tij(:, :, 3)) - matmul(tij(:, :, 3), tij(:, :, 2))
      do jt = 1, 8
        do itt = 1, 8
          do js = 1, 8
            do is = 1, 8
              vimp(is + 8 * (itt - 1), js + 8 * (jt - 1)) = o(is, js) * tij(itt, jt, 1) + o4(is, js) * t123(itt, jt)
              vfm(is + 8 * (itt - 1), js + 8 * (jt - 1)) = aa * ac(is, js) * ta(itt, jt) + cf * cm(is, js) * tc(itt, jt)
            end do
          end do
        end do
      end do
      dmax = max(dmax, maxval(abs(vimp - vfm)) / maxval(abs(vfm)))
    end do
    tnf_unreg = .false.
    write (*, *)
    write (*, '(a)') ' 5. Unregularised two-pion exchange (c3 and c4 terms of V^(3), coordinate space, as implemented) against the form'
    write (*, '(a)') '    A {X_13, X_23}{tau_1.tau_3, tau_2.tau_3} + Cc [X_13, X_23][tau_1.tau_3, tau_2.tau_3] of Fujita and Miyazawa,'
    write (*, '(a)') '    X_i3 = Y(x_i) s_i.s_3 + T(x_i) S_i3, Y = exp(-M x)/(M x), T = (1 + 3/(M x) + 3/(M x)^2) Y,'
    write (*, '(a)') '    A = g_A^2 c3 M^6/(1152 pi^2 F^4), Cc = -g_A^2 c4 M^6/(2304 pi^2 F^4); 20 random (r, R), 64 x 64 matrices:'
    write (*, '(a,es10.2)') '    largest relative deviation:', dmax
    write (*, '(a,f10.6,a,f10.6,a,f8.4,a)') '    A =', aa, ' MeV, Cc =', cf, ' MeV for the constants of SPEC;  Cc/A = -c4/(2 c3) =', cf / aa, &
      '  (1/4 for c4 = -c3/2)'
  end subroutine part5

  subroutine init_module(lambda)
    real(dp), intent(in) :: lambda
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), 2, p, wp, 2, p, wp, &
                  nch, chn(1, :), chn(2, :), chn(3, :), chn(4, :), chn(5, :), chn(6, :), chn(7, :), &
                  nch, chn(1, :), chn(2, :), chn(3, :), chn(4, :), chn(5, :), chn(6, :), chn(7, :), 1)
  end subroutine init_module

  !> Exponential integral E1(x), x > 0: power series for x <= 1, continued fraction (modified Lentz) otherwise.
  real(dp) function expint1(x) result(e1)
    real(dp), intent(in) :: x
    real(dp), parameter :: euler = 0.57721566490153286061_dp
    real(dp) :: term, b, c, d, h, del, an
    integer :: n
    if (x <= 1.0_dp) then
      e1 = -euler - log(x)
      term = 1.0_dp
      do n = 1, 60
        term = -term * x / n
        e1 = e1 - term / n
        if (abs(term) < 1.0e-18_dp) exit
      end do
    else
      b = x + 1.0_dp; c = 1.0e300_dp; d = 1.0_dp / b; h = d
      do n = 1, 500
        an = -real(n, dp) * n
        b = b + 2.0_dp
        d = 1.0_dp / (an * d + b); c = b + an / c
        del = c * d; h = h * del
        if (abs(del - 1.0_dp) < 1.0e-16_dp) exit
      end do
      e1 = h * exp(-x)
    end if
  end function expint1
end program test_limits
