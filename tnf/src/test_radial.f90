!> Radial functions of the regularised pion exchange (tnf_radial) against a numerical evaluation of their
!> defining momentum integrals, the subtraction at the origin, the spherical Bessel functions, and the limit
!> Lambda -> infinity against the unregularised closed forms.
program test_radial
  use kinds
  use quadrature, only: gauleg
  use tnf_mod
  implicit none
  integer, parameter :: nq = 4000
  real(dp) :: xq(nq), wq(nq), q(nq), w(nq), lam, mpi, x, a, e, d, u, an, en, dn, un, gn, jl(0:2), Csub, z
  real(dp) :: xs(12) = [1.0e-3_dp, 0.01_dp, 0.1_dp, 0.3_dp, 0.52_dp, 0.53_dp, 1.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, 12.0_dp, 20.0_dp]
  real(dp) :: lams(5) = [450.0_dp, 1000.0_dp, 5000.0_dp, 50000.0_dp, 500000.0_dp]
  real(dp) :: dmax(4), ainf, einf, dinf, jv(0:12), err
  real(dp) :: xl(3) = [0.5_dp, 1.0_dp, 2.0_dp]
  integer :: i, k, il, l

  write (*, '(a)') '=== test_radial ==='
  ! ---------------------------------------------------------------- Bessel functions
  ! check with the Wronskian-free identity sum_l (2l+1) j_l(x)^2 = 1 and with the explicit forms of j_0 ... j_2
  err = 0.0_dp
  do i = 1, 4000
    x = 0.005_dp * i
    call sphbes(12, x, jv)
    err = max(err, abs(jv(0) - sin(x) / x))
    err = max(err, abs(jv(1) - (sin(x) / x**2 - cos(x) / x)))
    err = max(err, abs(jv(2) - ((3.0_dp / x**3 - 1.0_dp / x) * sin(x) - 3.0_dp * cos(x) / x**2)) * min(1.0_dp, x**2))
  end do
  write (*, '(a,es10.2)') ' max deviation of j_0, j_1, j_2 (x = 0.005 ... 20) from the explicit forms: ', err
  err = 0.0_dp
  do i = 1, 2000
    x = 0.01_dp * i
    call bessel_sumrule(x, z)
    err = max(err, abs(z - 1.0_dp))
  end do
  write (*, '(a,es10.2)') ' max deviation of sum_l (2l+1) j_l(x)^2 from 1, l <= 60 (x = 0.01 ... 20)   : ', err
  ! recurrence check for l up to 12 at all x:  j_{l-1} + j_{l+1} = (2l+1)/x j_l
  err = 0.0_dp
  do i = 1, 4000
    x = 0.005_dp * i
    call sphbes(12, x, jv)
    do l = 1, 11
      err = max(err, abs(jv(l - 1) + jv(l + 1) - (2 * l + 1) / x * jv(l)) / max(1.0_dp, (2 * l + 1) / x))
    end do
  end do
  write (*, '(a,es10.2)') ' max violation of the recurrence relation, l <= 12                          : ', err

  ! ---------------------------------------------------------------- Lambda = 450 MeV: closed forms against quadrature
  call tnf_constants(450.0_dp)
  lam = 450.0_dp / tnf_hbarc; mpi = tnf_Mpi / tnf_hbarc
  z = mpi / lam
  Csub = -(lam * (lam**2 - 2.0_dp * mpi**2) + 2.0_dp * sqrt(pi) * mpi**3 * exp(z * z) * erfc(z)) / (3.0_dp * lam**3)
  write (*, '(a,f14.10)') ' Lambda = 450 MeV: subtraction constant C = ', Csub
  call gauleg(nq, xq, wq)
  q = 0.5_dp * 12.0_dp * lam * (xq + 1.0_dp); w = 0.5_dp * 12.0_dp * lam * wq
  write (*, '(a)') '  x [fm]       U             d = U''/x      a = C G - U''/x  e = -(U''''-U''/x)/x^2   rel. dev. from quadrature (U, d, a, e)'
  dmax = 0.0_dp
  do i = 1, size(xs)
    x = xs(i)
    call tnf_radial(x, a, e, d, u)
    un = 0.0_dp; dn = 0.0_dp; en = 0.0_dp; gn = 0.0_dp
    do k = 1, nq
      call sphbes(2, q(k) * x, jl)
      un = un + w(k) * q(k)**2 * jl(0) * wfun(q(k))
      dn = dn - w(k) * q(k)**3 * jl(1) * wfun(q(k)) / x
      en = en - w(k) * q(k)**4 * jl(2) * wfun(q(k)) / x**2
      gn = gn + w(k) * q(k)**2 * jl(0) * exp(-(q(k)**2 + mpi**2) / lam**2)
    end do
    un = un / (2.0_dp * pi**2); dn = dn / (2.0_dp * pi**2); en = en / (2.0_dp * pi**2); gn = gn / (2.0_dp * pi**2)
    an = Csub * gn - dn
    write (*, '(f8.3,4es16.8,2x,4es9.1)') x, u, d, a, e, abs(u - un) / abs(un), abs(d - dn) / abs(dn), &
      abs(a - an) / abs(an), abs(e - en) / abs(en)
    if (x <= 8.0_dp) dmax = max(dmax, [abs(u - un) / abs(un), abs(d - dn) / abs(dn), abs(a - an) / abs(an), abs(e - en) / abs(en)])
  end do
  write (*, '(a,4es9.1)') ' largest relative deviations for x <= 8 fm (U, d, a, e): ', dmax
  call tnf_radial(0.0_dp, a, e, d, u)
  write (*, '(a,es10.2,a,es12.4,a)') ' at the origin: a(0) =', a, ' fm^-3  (C G(0) =', a + d, &
    ' fm^-3): the subtracted propagator vanishes'
  ! continuity at the point where the series is replaced by the closed form (Lambda x = 1.2)
  x = 1.2_dp / lam
  call tnf_radial(x * (1.0_dp - 1.0e-12_dp), an, en, dn, un)
  call tnf_radial(x * (1.0_dp + 1.0e-12_dp), a, e, d, u)
  write (*, '(a,4es9.1)') ' series against closed form at Lambda x = 1.2, relative (U, d, a, e): ', &
    abs(u - un) / abs(u), abs(d - dn) / abs(d), abs(a - an) / abs(a), abs(e - en) / abs(e)

  ! ---------------------------------------------------------------- limit Lambda -> infinity
  write (*, '(a)') ' limit of large Lambda: C and the ratios to the unregularised functions'
  write (*, '(a)') '   d_inf = -(1 + M x) exp(-M x)/(4 pi x^3),  a_inf = -d_inf,  e_inf = -(3 + 3 M x + M^2 x^2) exp(-M x)/(4 pi x^5)'
  write (*, '(a)') '  Lambda [MeV]      C + 1/3      x [fm]    d/d_inf - 1    a/a_inf - 1    e/e_inf - 1'
  do il = 1, size(lams)
    call tnf_constants(lams(il))
    lam = lams(il) / tnf_hbarc
    z = mpi / lam
    Csub = -(lam * (lam**2 - 2.0_dp * mpi**2) + 2.0_dp * sqrt(pi) * mpi**3 * exp(z * z) * erfc(z)) / (3.0_dp * lam**3)
    do i = 1, 3
      x = xl(i)
      call tnf_radial(x, a, e, d)
      dinf = -(1.0_dp + mpi * x) * exp(-mpi * x) / (4.0_dp * pi * x**3)
      ainf = -dinf
      einf = -(3.0_dp + 3.0_dp * mpi * x + (mpi * x)**2) * exp(-mpi * x) / (4.0_dp * pi * x**5)
      write (*, '(f12.1,es14.4,f10.2,3es15.4)') lams(il), Csub + 1.0_dp / 3.0_dp, x, d / dinf - 1.0_dp, a / ainf - 1.0_dp, &
        e / einf - 1.0_dp
    end do
  end do

contains

  real(dp) function wfun(qq)
    real(dp), intent(in) :: qq
    wfun = exp(-(qq**2 + mpi**2) / lam**2) / (qq**2 + mpi**2)
  end function wfun

  subroutine bessel_sumrule(xx, s)
    real(dp), intent(in) :: xx
    real(dp), intent(out) :: s
    real(dp) :: j(0:60)
    integer :: ll
    call sphbes(60, xx, j)
    s = 0.0_dp
    do ll = 0, 60
      s = s + (2 * ll + 1) * j(ll)**2
    end do
  end subroutine bessel_sumrule
end program test_radial
