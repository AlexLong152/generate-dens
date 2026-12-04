!> Validation 3 (direct route): <Psi|V_123|Psi> and 3 <Psi|V^(3)|Psi> for the antisymmetric model wave function
!> of the test suite by Monte Carlo integration in three dimensions, without partial waves:
!>
!>   <Psi|V|Psi> = int d^3p d^3q d^3p' d^3q'  Psi^+(p, q) (2 pi)^-6 Vtilde(p, q; p', q') Psi(p', q'),
!>
!> Vtilde = Eq. (1) of arXiv:2012.12396 as transcribed in tnf_literal (explicit 8 x 8 spin and isospin matrices),
!> Psi = psi_eval of the test suite (all 64 spin-isospin components). The twelve integration variables are
!> sampled from a mixture of Gaussians in (sqrt(2) p, sqrt(3/2) q); statistical errors from the scatter of
!> batch means. Accumulated on the same sample: all six permutations of Eq. (1) (the full force) and the part
!> assigned to V^(3). The partial-wave result of tnf_mod (meshes of SPEC, j <= 5) is computed for comparison.
!>
!> usage: test_mc [nbatch [nper [seed]]]     (default 240 batches of 500000 points)
program test_mc
  use kinds
  use quadrature, only: radial_mesh
  use wavefunction
  use testwf
  use tnf_literal
  use tnf_mod
  use omp_lib
  implicit none
  real(dp), parameter :: lambda = 450.0_dp
  real(dp) :: cc(5) = [-1.23_dp, -4.65_dp, 3.28_dp, 0.8918_dp, -0.38595_dp]
  character(len=2) :: tname(5) = ['c1', 'c3', 'c4', 'cD', 'cE']
  integer, parameter :: ncomp = 5
  real(dp) :: wmix(ncomp), beta(ncomp), znorm(ncomp), eta, sgr, sgl
  integer :: kpow(ncomp)
  integer :: nbatch, nper, seed0, ib, k, narg, c0, c1, rate
  real(dp), allocatable :: bm(:, :, :)                 ! batch means (term, set, batch); set 1: V^(3), set 2: full
  real(dp) :: mean(5, 2), err(5, 2), tot(2), toterr(2), evpw(5), d3(5), d3err(5), totpw
  real(dp), allocatable :: tb(:, :)
  character(len=32) :: arg
  integer, parameter :: np = 56, nq = 64
  real(dp) :: p(np), wp(np), q(nq), wq(nq)
  integer :: nch
  integer, allocatable :: l(:), s(:), j(:), t(:), lamb(:), twoI(:), twoT(:)
  real(dp), allocatable :: psi(:, :, :)

  nbatch = 240; nper = 500000; seed0 = 12345
  narg = command_argument_count()
  if (narg >= 1) then
    call get_command_argument(1, arg); read (arg, *) nbatch
  end if
  if (narg >= 2) then
    call get_command_argument(2, arg); read (arg, *) nper
  end if
  if (narg >= 3) then
    call get_command_argument(3, arg); read (arg, *) seed0
  end if

  write (*, '(a)') '=== test_mc: <Psi|V_3N|Psi> of the model wave function by Monte Carlo integration in three dimensions ==='
  call setup_model(seed_default)
  call print_model(6)
  lit_lambda = lambda
  call lit_init()
  ! sampling density p(y, y') = g(y) [eta g(y') + (1 - eta) N(y' - y)], y = (sqrt(2) p, -sqrt(3/2) q):
  ! g: mixture of the radial densities y^(2k) exp(-y^2/(2 beta^2)) in six dimensions (they follow the Gaussians and
  ! the polynomial factors of the wave function); N: Gaussian in y' - y that follows the local regulators
  wmix = [0.25_dp, 0.15_dp, 0.15_dp, 0.20_dp, 0.25_dp]
  beta = [1.05_dp * bS1, 1.3_dp * max(bSp, bD), 1.05_dp * bS2, 1.05_dp * bS2, 1.05_dp * bS2]
  kpow = [0, 0, 0, 2, 4]
  do k = 1, ncomp
    znorm(k) = pi**3 * 0.5_dp * (2.0_dp * beta(k)**2)**(3 + kpow(k)) * gamma(3.0_dp + kpow(k))
  end do
  eta = 0.5_dp
  sgr = lambda / hbarc / sqrt(2.0_dp); sgl = lambda / hbarc * sqrt(1.5_dp)
  write (*, '(a,5f6.2,a,5f7.3,a,5i2)') ' sampling of y: weights', wmix, ', widths', beta, ' fm^-1, powers 2k =', 2 * kpow
  write (*, '(a,f5.2,a,2f7.3,a)') ' sampling of y'': with probability', eta, ' independent, else Gaussian around y, widths', &
    sgr, sgl, ' fm^-1'
  write (*, '(a,i5,a,i8,a,es9.2,a,i0,a,i3)') ' ', nbatch, ' batches of', nper, ' points (', real(nbatch, dp) * nper, &
    ' points), seed ', seed0, ', threads', omp_get_max_threads()

  allocate (bm(5, 2, nbatch))
  call system_clock(c0, rate)
  !$omp parallel do private(ib) schedule(dynamic, 1)
  do ib = 1, nbatch
    call run_batch(ib, bm(:, :, ib))
  end do
  !$omp end parallel do
  call system_clock(c1)
  write (*, '(a,f9.1,a)') ' time of the Monte Carlo integration:', real(c1 - c0, dp) / rate, ' s'

  do k = 1, 5
    mean(k, 1) = sum(bm(k, 1, :)) / nbatch; mean(k, 2) = sum(bm(k, 2, :)) / nbatch
    err(k, 1) = sqrt(sum((bm(k, 1, :) - mean(k, 1))**2) / (nbatch - 1.0_dp) / nbatch)
    err(k, 2) = sqrt(sum((bm(k, 2, :) - mean(k, 2))**2) / (nbatch - 1.0_dp) / nbatch)
    ! the difference full - 3 V^(3) on the same sample
    d3(k) = sum(bm(k, 2, :) - 3.0_dp * bm(k, 1, :)) / nbatch
    d3err(k) = sqrt(sum((bm(k, 2, :) - 3.0_dp * bm(k, 1, :) - d3(k))**2) / (nbatch - 1.0_dp) / nbatch)
  end do
  allocate (tb(2, nbatch))
  tb(1, :) = sum(bm(:, 1, :), dim=1); tb(2, :) = sum(bm(:, 2, :), dim=1)
  do k = 1, 2
    tot(k) = sum(tb(k, :)) / nbatch
    toterr(k) = sqrt(sum((tb(k, :) - tot(k))**2) / (nbatch - 1.0_dp) / nbatch)
  end do

  ! ---- partial waves
  call radial_mesh(44, 12, 1.0_dp, 5.0_dp, 18.0_dp, p, wp)
  call radial_mesh(52, 12, 1.0_dp, 5.0_dp, 18.0_dp, q, wq)
  call make_channels(5, 99, 99, .false., nch, l, s, j, t, lamb, twoI, twoT)
  allocate (psi(np, nq, nch))
  call project_model(np, p, nq, q, nch, l, s, j, t, lamb, twoI, twoT, 1, 0, psi)
  call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                nch, l, s, j, t, lamb, twoI, twoT, nch, l, s, j, t, lamb, twoI, twoT, 1)
  call tnf_expect(psi, evpw)
  totpw = 3.0_dp * sum(evpw)

  write (*, *)
  write (*, '(a)') ' Expectation values in MeV (errors: one standard deviation of the Monte Carlo mean)'
  write (*, '(a)') '   term   partial waves      Monte Carlo             (MC - PW)/sigma    Monte Carlo, all six permutations   (MC - PW)/sigma   full - 3 V^(3), same sample'
  write (*, '(a)') '          3 <V_k^(3)>        3 <V_k^(3)>                                <V_123,k>'
  do k = 1, 5
    write (*, '(3x,a2,f16.8,f16.8,a,f10.8,f12.2,8x,f16.8,a,f10.8,f14.2,6x,f12.8,a,f10.8)') tname(k), 3.0_dp * evpw(k), &
      3.0_dp * mean(k, 1), ' +- ', 3.0_dp * err(k, 1), (3.0_dp * mean(k, 1) - 3.0_dp * evpw(k)) / (3.0_dp * err(k, 1)), &
      mean(k, 2), ' +- ', err(k, 2), (mean(k, 2) - 3.0_dp * evpw(k)) / err(k, 2), d3(k), ' +- ', d3err(k)
  end do
  write (*, '(3x,a3,f15.8,f16.8,a,f10.8,f12.2,8x,f16.8,a,f10.8,f14.2)') 'sum', totpw, 3.0_dp * tot(1), ' +- ', 3.0_dp * toterr(1), &
    (3.0_dp * tot(1) - totpw) / (3.0_dp * toterr(1)), tot(2), ' +- ', toterr(2), (tot(2) - totpw) / toterr(2)
  write (*, '(a)') ' relative statistical errors of the Monte Carlo results (V^(3) part; all six permutations):'
  write (*, '(3x,5(a2,es10.2,es10.2,3x))') (tname(k), abs(err(k, 1) / mean(k, 1)), abs(err(k, 2) / mean(k, 2)), k=1, 5)

contains

  !> One batch: mean of the integrand / sampling density for the five terms; res(:, 1): the part V^(3),
  !> res(:, 2): all six permutations.
  subroutine run_batch(ibatch, res)
    integer, intent(in) :: ibatch
    real(dp), intent(out) :: res(5, 2)
    real(dp) :: st(6), y(6), yp(6), pv(3), qv(3), ppv(3), qpv(3), kf(3, 3), ki(3, 3), g, gp, wgt, acc(5, 2)
    complex(dp) :: cb(8, 8), ck(8, 8), z(8, 8, 4), sp(8, 8, 5), val, tmp(8, 8)
    real(dp) :: dy(6), r, phi
    integer :: i, ip, prm(3), iac, iab, sg, kt, io, m
    call rng_seed(st, seed0, ibatch)
    acc = 0.0_dp
    do i = 1, nper
      call sample(st, y, g)
      if (rng(st) < eta) then
        call sample(st, yp, gp)
      else
        do m = 1, 3
          r = sqrt(-2.0_dp * log(max(rng(st), 1.0e-300_dp))); phi = 2.0_dp * pi * rng(st)
          dy(2 * m - 1) = r * cos(phi); dy(2 * m) = r * sin(phi)
        end do
        yp(1:3) = y(1:3) + sgr * dy(1:3); yp(4:6) = y(4:6) + sgl * dy(4:6)
        gp = gdens(yp)
      end if
      dy = yp - y
      gp = eta * gp + (1.0_dp - eta) * exp(-0.5_dp * (sum(dy(1:3)**2) / sgr**2 + sum(dy(4:6)**2) / sgl**2)) &
           / ((2.0_dp * pi)**3 * sgr**3 * sgl**3)
      pv = y(1:3) / sqrt(2.0_dp); qv = -y(4:6) / sqrt(1.5_dp)
      ppv = yp(1:3) / sqrt(2.0_dp); qpv = -yp(4:6) / sqrt(1.5_dp)
      call psi_eval(pv, qv, 1, 1, cb)
      call psi_eval(ppv, qpv, 1, 1, ck)
      call jacobi_to_single(pv, qv, kf); call jacobi_to_single(ppv, qpv, ki)
      ! z_O(is, js) = sum_{it, jt} conj(cb(is, it)) O(it, jt) ck(js, jt) for the four isospin operators
      do io = 1, 4
        if (io <= 3) then
          tmp = matmul(conjg(cb), tij(:, :, io))
        else
          tmp = matmul(conjg(cb), t123)
        end if
        z(:, :, io) = matmul(tmp, transpose(ck))
      end do
      wgt = 1.0_dp / (27.0_dp * g * gp) / (2.0_dp * pi)**6
      do ip = 1, 6
        prm = perms(:, ip)
        call lit_seed(prm, kf, ki, cc, sp, iac, iab, sg)
        do kt = 1, 5
          select case (kt)
          case (1, 2, 4); val = sum(sp(:, :, kt) * z(:, :, iac))
          case (3); val = sg * sum(sp(:, :, kt) * z(:, :, 4))
          case default; val = sum(sp(:, :, kt) * z(:, :, iab))
          end select
          acc(kt, 2) = acc(kt, 2) + wgt * real(val, dp)
          if ((kt <= 3 .and. prm(2) == 3) .or. (kt >= 4 .and. prm(3) == 3)) acc(kt, 1) = acc(kt, 1) + wgt * real(val, dp)
        end do
      end do
    end do
    res = acc / nper
  end subroutine run_batch

  !> A point y (6 components) from the mixture g and the density g(y): direction uniform, y^2/(2 beta^2)
  !> Gamma-distributed with shape 3 + k.
  subroutine sample(st, y, g)
    real(dp), intent(inout) :: st(6)
    real(dp), intent(out) :: y(6), g
    real(dp) :: u, r, phi, prod
    integer :: ic, m
    u = rng(st)
    ic = ncomp
    do m = 1, ncomp - 1
      if (u < sum(wmix(1:m))) then
        ic = m; exit
      end if
    end do
    do m = 1, 3
      r = sqrt(-2.0_dp * log(max(rng(st), 1.0e-300_dp))); phi = 2.0_dp * pi * rng(st)
      y(2 * m - 1) = r * cos(phi); y(2 * m) = r * sin(phi)
    end do
    prod = 1.0_dp
    do m = 1, 3 + kpow(ic)
      prod = prod * max(rng(st), 1.0e-300_dp)
    end do
    y = y / sqrt(sum(y * y)) * beta(ic) * sqrt(-2.0_dp * log(prod))
    g = gdens(y)
  end subroutine sample

  real(dp) function gdens(y) result(g)
    real(dp), intent(in) :: y(6)
    real(dp) :: y2
    integer :: m
    y2 = sum(y * y)
    g = 0.0_dp
    do m = 1, ncomp
      g = g + wmix(m) * y2**kpow(m) * exp(-0.5_dp * y2 / beta(m)**2) / znorm(m)
    end do
  end function gdens

  !> Combined multiple recursive generator MRG32k3a (L'Ecuyer 1999) in double precision arithmetic.
  real(dp) function rng(st) result(u)
    real(dp), intent(inout) :: st(6)
    real(dp), parameter :: m1 = 4294967087.0_dp, m2 = 4294944443.0_dp, a12 = 1403580.0_dp, a13n = 810728.0_dp, &
                           a21 = 527612.0_dp, a23n = 1370589.0_dp, norm = 2.328306549295727688e-10_dp
    real(dp) :: p1, p2
    p1 = a12 * st(2) - a13n * st(1)
    p1 = p1 - int(p1 / m1, kind=8) * m1
    if (p1 < 0.0_dp) p1 = p1 + m1
    st(1) = st(2); st(2) = st(3); st(3) = p1
    p2 = a21 * st(6) - a23n * st(4)
    p2 = p2 - int(p2 / m2, kind=8) * m2
    if (p2 < 0.0_dp) p2 = p2 + m2
    st(4) = st(5); st(5) = st(6); st(6) = p2
    if (p1 > p2) then
      u = (p1 - p2) * norm
    else
      u = (p1 - p2 + m1) * norm
    end if
  end function rng

  !> State of the generator for batch ib: six integers below the moduli from a linear congruential sequence
  !> (exact in double precision), followed by a warm-up.
  subroutine rng_seed(st, sd, ibt)
    real(dp), intent(out) :: st(6)
    integer, intent(in) :: sd, ibt
    real(dp) :: x, dummy
    integer :: m
    x = mod(real(sd, dp) * 7919.0_dp + real(ibt, dp) * 104729.0_dp + 1.0_dp, 2147483647.0_dp)
    do m = 1, 6
      x = mod(16807.0_dp * x, 2147483647.0_dp)        ! minimal standard generator, exact in double precision
      if (x < 1.0_dp) x = x + 12345.0_dp
      st(m) = x
    end do
    do m = 1, 1000
      dummy = rng(st)
    end do
  end subroutine rng_seed
end program test_mc
