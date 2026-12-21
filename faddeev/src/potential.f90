!> NN potential in the pair blocks on the momentum mesh, convention of SPEC Sec. 3:
!>   (hbar^2/m) p^2 psi_l(p) + sum_l' int dp' p'^2 V_{l l'}(p, p') psi_l'(p') = E psi_l(p),   V in MeV fm^3,
!> basis Y_lm(phat) without factors i^l. For a local potential V_{l l'}(r) (basis Y_lm(rhat))
!>   V_{l l'}(p, p') = (2/pi) i^(l'-l) int dr r^2 j_l(p r) V_{l l'}(r) j_l'(p' r),
!> so that the tensor coupling l' = l +- 2 carries a factor -1.
!>
!> vnn(:, :, imt, ib): strong potential of block ib; imt = 1: np pair, imt = 2: pp (3He) or nn (3H) pair.
!> vcoul(:, :, ib):    point Coulomb potential of a pp pair, cut off at r = rcoul (zero for 3H or without Coulomb force).
!> Index of a coupled block: (ic - 1) * np + ip.
!>
!> State: one potential per run.  The mesh and the matrices are written by the routines of this module only
!> (protected).  The parameters of the built-in models and the test factors are an argument of pot_setup (type
!> pot_model, whose defaults are the published parameters).
module potential
  use kinds, only: dp, pi, hbarc, mnuc, alpha_em
  use lapack_interfaces, only: dgemm, dsyev, dgesv
  use quadrature, only: gauleg
  use channels, only: find_block, nblk, bj, bs, bt, bnc, bl
  implicit none

  private
  public :: pot_model, pot_setup, pot_set_hb2m, pot_restrict, pot_np_in_all_pairs, pot_reverse_tensor, &
            two_body_report, hb2m, npv, pv, wv, vnn, vcoul, coulomb_on
  real(dp), protected :: hb2m = hbarc**2 / mnuc        !< MeV fm^2; changed by pot_set_hb2m

  integer, protected :: npv = 0   !< points of the momentum mesh
  real(dp), allocatable, protected :: pv(:), wv(:)   !< (npv): momenta and bare weights in fm^-1
  real(dp), allocatable, protected :: vnn(:, :, :, :), vcoul(:, :, :)   !< (2 npv, 2 npv, 2, nblk), (2 npv, 2 npv, nblk), MeV fm^3
  logical, protected :: coulomb_on = .false.   !< vcoul is part of the interaction (3He with Coulomb force)
  integer :: pot_twoMT = -1   !< 2 M_T of the last pot_setup: imt = 2 is the pp (+1) or nn (-1) pair

  !> Parameters of the built-in models and test factors (input of pot_setup).
  type :: pot_model
    real(dp) :: vscale = 1.0_dp          !< factor on the whole strong potential
    real(dp) :: cd_like = 1.0_dp         !< factor on the 1S0 potential of the pp/nn pair (test of charge dependence)
    real(dp) :: rcoul = 20.0_dp          !< cut-off radius of the Coulomb potential (fm)
    real(dp) :: coul_scale = 1.0_dp      !< factor on the Coulomb potential (test of dE/d(scale) = <V_C>)
    ! Malfliet-Tjon V: Elster, Schadow, Nogga, Gloeckle, Few-Body Syst. 27, 83 (1999), Table I
    real(dp) :: mtv_va = -570.3316_dp, mtv_vr = 1438.4812_dp   !< V in MeV fm of V e^(-mu r) / r
    ! Malfliet-Tjon I-III: triplet, singlet attraction and repulsion (e.g. Kievsky et al., J. Phys. G 35, 063101)
    real(dp) :: mt13_vat = -626.885_dp, mt13_vas = -513.968_dp, mt13_vr = 1438.72_dp   !< MeV fm
    real(dp) :: mt_mua = 1.55_dp, mt_mur = 3.11_dp         !< mu of attraction and repulsion in fm^-1, all MT models
    ! OPEG model: regularised one-pion exchange plus Gaussians V exp(-k r^2), V in MeV, k in fm^-2
    real(dp) :: og_vpi = 3.5_dp, og_mu = 0.7_dp, og_b = 1.0_dp   !< V_pi (MeV), mu (fm^-1), b (fm)
    real(dp) :: og_vr = 200.0_dp, og_kr = 1.487_dp         !< repulsion in all partial waves
    real(dp) :: og_vt = -112.5_dp, og_kt = 0.639_dp        !< triplet even
    real(dp) :: og_vs = -81.5_dp, og_ks = 0.465_dp         !< singlet even
    real(dp) :: og_vodd = 0.0_dp, og_kodd = 0.5_dp         !< odd partial waves
    real(dp) :: og_vls = 0.0_dp, og_kls = 2.0_dp           !< spin-orbit Gaussian (s = 1)
  end type pot_model

  !> Radial mesh with the Bessel functions of the momentum mesh (rmesh_init).
  type rmesh_t
    integer :: nr = 0, lmax = -1   !< number of points; largest l of bes
    real(dp), allocatable :: r(:), w(:), bes(:, :, :)     !< fm; bes(ir, ip, l) = j_l(p_ip r_ir)
  end type rmesh_t

contains

  !> Spherical Bessel functions j_0 ... j_lmax at x >= 0.
  subroutine sphbes(lmax, x, jl)
    integer, intent(in) :: lmax
    real(dp), intent(in) :: x
    real(dp), intent(out) :: jl(0:lmax)
    integer, parameter :: nextra = 30
    real(dp) :: f(0:lmax + nextra + 1), t, term, df, s, j0, j1, y
    integer :: l, k
    if (x < 0.05_dp) then
      ! power series of j_l, which starts with x^l / (2l + 1)!!
      y = 0.5_dp * x * x
      df = 1.0_dp
      do l = 0, lmax
        if (l > 0) df = df * x / (2 * l + 1)
        term = 1.0_dp; s = 1.0_dp
        do k = 1, 4
          term = -term * y / (k * (2 * l + 2 * k + 1)); s = s + term
        end do
        jl(l) = df * s
      end do
      return
    end if
    j0 = sin(x) / x
    j1 = sin(x) / (x * x) - cos(x) / x
    ! upward recurrence, stable for l < x; otherwise downward recurrence from l = lmax + nextra with arbitrary scale,
    ! normalised with the larger one of j_0 and j_1
    if (x > lmax + 0.5_dp) then
      jl(0) = j0
      if (lmax >= 1) jl(1) = j1
      do l = 1, lmax - 1
        jl(l + 1) = (2 * l + 1) / x * jl(l) - jl(l - 1)
      end do
    else
      f(lmax + nextra + 1) = 0.0_dp; f(lmax + nextra) = 1.0_dp
      do l = lmax + nextra, 1, -1
        f(l - 1) = (2 * l + 1) / x * f(l) - f(l + 1)
      end do
      if (abs(j0) >= abs(j1)) then
        t = j0 / f(0)
      else
        t = j1 / f(1)
      end if
      jl(0:lmax) = t * f(0:lmax)
    end if
  end subroutine sphbes

  !> Radial mesh on (0, rmax) of Gauss-Legendre panels fine enough for momenta up to pmax, with the table of
  !> Bessel functions for the momentum mesh.  rmax in fm.
  subroutine rmesh_init(rm, rmax, lmax)
    type(rmesh_t), intent(out) :: rm
    real(dp), intent(in) :: rmax
    integer, intent(in) :: lmax
    integer, parameter :: ng = 16
    real(dp) :: dr, x(ng), a(ng), jl(0:lmax)
    integer :: npan, i, k, n, ip
    ! panels of 0.2 fm or less, with p r growing by at most 4 at the largest momentum
    dr = min(0.2_dp, 4.0_dp / pv(npv))
    npan = ceiling(rmax / dr); dr = rmax / npan
    rm%nr = npan * ng; rm%lmax = lmax
    allocate (rm%r(rm%nr), rm%w(rm%nr), rm%bes(rm%nr, npv, 0:lmax))
    call gauleg(ng, x, a)
    n = 0
    do i = 1, npan
      do k = 1, ng
        n = n + 1
        rm%r(n) = (i - 1) * dr + 0.5_dp * dr * (1.0_dp + x(k)); rm%w(n) = 0.5_dp * dr * a(k)
      end do
    end do
    !$omp parallel do private(ip, n, jl)
    do ip = 1, npv
      do n = 1, rm%nr
        call sphbes(lmax, pv(ip) * rm%r(n), jl)
        rm%bes(n, ip, :) = jl
      end do
    end do
    !$omp end parallel do
  end subroutine rmesh_init

  !> (2/pi) int dr r^2 j_l(p_i r) f(r) j_lp(p_j r) on the momentum mesh.
  subroutine fbt(rm, l, lp, f, v)
    type(rmesh_t), intent(in) :: rm
    integer, intent(in) :: l, lp
    real(dp), intent(in) :: f(rm%nr)
    real(dp), intent(out) :: v(npv, npv)
    real(dp), allocatable :: a(:, :)
    integer :: ip
    allocate (a(rm%nr, npv))
    do ip = 1, npv
      a(:, ip) = (2.0_dp / pi) * rm%w * rm%r**2 * f * rm%bes(:, ip, l)
    end do
    call dgemm('T', 'N', npv, npv, rm%nr, 1.0_dp, a, rm%nr, rm%bes(:, :, lp), rm%nr, 0.0_dp, v, npv)
    deallocate (a)
  end subroutine fbt

  !> Matrix element of the tensor operator S12 between (l, s = 1) j and (l', s = 1) j.
  real(dp) function s12me(j, l, lp) result(v)
    integer, intent(in) :: j, l, lp
    v = 0.0_dp
    if (l == j .and. lp == j) then
      v = 2.0_dp
    else if (l == j - 1 .and. lp == j - 1) then
      v = -2.0_dp * (j - 1) / (2 * j + 1)
    else if (l == j + 1 .and. lp == j + 1) then
      v = -2.0_dp * (j + 2) / (2 * j + 1)
    else if (abs(l - lp) == 2) then
      v = 6.0_dp * sqrt(real(j * (j + 1), dp)) / (2 * j + 1)
    end if
  end function s12me

  !> Block ib of a local potential with central, tensor and spin-orbit radial functions fc, ft, fls.
  subroutine local_block(rm, ib, fc, ft, fls, v)
    type(rmesh_t), intent(in) :: rm
    integer, intent(in) :: ib
    real(dp), intent(in) :: fc(rm%nr), ft(rm%nr), fls(rm%nr)
    real(dp), intent(out) :: v(:, :)
    real(dp) :: f(rm%nr), vv(npv, npv), ls, ph
    integer :: ic, jc, l, lp, j, s
    j = bj(ib); s = bs(ib)
    v = 0.0_dp
    do ic = 1, bnc(ib)
      do jc = 1, bnc(ib)
        l = bl(ic, ib); lp = bl(jc, ib)
        f = 0.0_dp; ph = 1.0_dp
        ! L.S is diagonal in l; the tensor coupling l' = l +- 2 has the sign i^(l'-l) = -1
        if (ic == jc) then
          ls = 0.5_dp * (j * (j + 1) - l * (l + 1) - s * (s + 1))
          f = fc + ls * fls
        else
          ph = -1.0_dp
        end if
        if (s == 1) f = f + s12me(j, l, lp) * ft
        call fbt(rm, l, lp, f, vv)
        v((ic - 1) * npv + 1:ic * npv, (jc - 1) * npv + 1:jc * npv) = ph * vv
      end do
    end do
  end subroutine local_block

  !> s-wave matrix element of the Yukawa potential V e^(-mu r)/r.
  real(dp) function yukawa_s(p, pp, v0, mu) result(v)
    real(dp), intent(in) :: p, pp, v0, mu
    v = v0 / (2.0_dp * pi * p * pp) * log(((p + pp)**2 + mu**2) / ((p - pp)**2 + mu**2))
  end function yukawa_s

  !> hbar^2/m in MeV fm^2 (default hbarc^2/mnuc of module kinds); before pot_setup.
  subroutine pot_set_hb2m(x)
    real(dp), intent(in) :: x
    if (x <= 0.0_dp) error stop 'pot_set_hb2m: hbar^2/m must be positive'
    hb2m = x
  end subroutine pot_set_hb2m

  !> Sets the momentum mesh and builds the potential.
  !>   name = 'MTV', 'MT13', 'MTVL', 'OPEG', 'RSC', 'FILE' (then fname is the file of SPEC Sec. 3), 'ZERO'.
  !>   twoMT = 2 M_T: the pair imt = 2 is pp (+1) or nn (-1); p_in, w_in: mesh and bare weights in fm^-1.
  !>   with_coulomb: adds the pp Coulomb force if twoMT = 1; unit: output unit of messages; model: parameters and test factors.
  !>   jrequired: blocks with j above this value may be absent from a potential file.
  subroutine pot_setup(name, fname, twoMT, np_in, p_in, w_in, with_coulomb, unit, jrequired, model)
    character(*), intent(in) :: name, fname
    integer, intent(in) :: twoMT, np_in, unit, jrequired
    type(pot_model), intent(in) :: model
    real(dp), intent(in) :: p_in(np_in), w_in(np_in)
    logical, intent(in) :: with_coulomb
    integer :: ib, n2, i, k, lmaxb, imt
    real(dp) :: va, vr
    type(rmesh_t) :: rm
    real(dp), allocatable :: fc(:), ft(:), fls(:), jl(:, :), a(:, :), vv(:, :)
    npv = np_in; pot_twoMT = twoMT
    if (allocated(pv)) deallocate (pv, wv)
    allocate (pv(npv), wv(npv))
    pv = p_in; wv = w_in
    ! all blocks have the size of a coupled one; an uncoupled block fills the first npv rows and columns
    n2 = 2 * npv
    if (allocated(vnn)) deallocate (vnn, vcoul)
    allocate (vnn(n2, n2, 2, nblk), vcoul(n2, n2, nblk))
    vnn = 0.0_dp; vcoul = 0.0_dp
    lmaxb = maxval(bl)

    select case (trim(name))
    case ('ZERO')
    case ('MTV', 'MT13')
      ! Malfliet-Tjon: s waves only; MT-V spin independent, MT I-III singlet and triplet
      do ib = 1, nblk
        if (bl(1, ib) /= 0) cycle
        if (trim(name) == 'MTV') then
          va = model%mtv_va; vr = model%mtv_vr
        else if (bs(ib) == 1) then
          va = model%mt13_vat; vr = model%mt13_vr
        else
          va = model%mt13_vas; vr = model%mt13_vr
        end if
        do k = 1, npv
          do i = 1, npv
            vnn(i, k, 1, ib) = yukawa_s(pv(i), pv(k), va, model%mt_mua) + yukawa_s(pv(i), pv(k), vr, model%mt_mur)
          end do
        end do
        vnn(:, :, 2, ib) = vnn(:, :, 1, ib)
      end do
    case ('OPEG', 'RSC', 'MTVL')
      ! local potentials, transformed numerically; MTVL: Malfliet-Tjon V in all partial waves
      if (trim(name) == 'OPEG') then
        call rmesh_init(rm, 30.0_dp, lmaxb)
      else
        call rmesh_init(rm, 40.0_dp, lmaxb)
      end if
      allocate (fc(rm%nr), ft(rm%nr), fls(rm%nr))
      do ib = 1, nblk
        if (trim(name) == 'OPEG') then
          call opeg_radial(rm, bs(ib), bt(ib), model, fc, ft, fls)
        else if (trim(name) == 'MTVL') then
          fc = (model%mtv_va * exp(-model%mt_mua * rm%r) + model%mtv_vr * exp(-model%mt_mur * rm%r)) / rm%r
          ft = 0.0_dp; fls = 0.0_dp
        else
          call rsc_radial(rm, ib, fc, ft, fls)
        end if
        call local_block(rm, ib, fc, ft, fls, vnn(1:bnc(ib) * npv, 1:bnc(ib) * npv, 1, ib))
        ! the built-in models do not depend on the charge state of the pair
        vnn(:, :, 2, ib) = vnn(:, :, 1, ib)
      end do
      deallocate (fc, ft, fls)
    case ('FILE')
      call read_potfile(fname, twoMT, unit, jrequired)
    case default
      write (unit, *) 'unknown potential ', trim(name); error stop 1
    end select

    ! test factors; a pair with t = 0 is always np
    vnn = model%vscale * vnn
    do ib = 1, nblk
      if (bj(ib) == 0 .and. bs(ib) == 0) vnn(:, :, 2, ib) = model%cd_like * vnn(:, :, 2, ib)
      if (bt(ib) == 0) vnn(:, :, 2, ib) = 0.0_dp
    end do

    ! point Coulomb force of the pp pair, cut off at rcoul:  (2/pi) alpha hbarc int_0^R dr r j_l(pr) j_l(p'r)
    coulomb_on = with_coulomb .and. twoMT == 1
    if (coulomb_on) then
      call rmesh_init(rm, model%rcoul, lmaxb)
      allocate (jl(rm%nr, npv), a(rm%nr, npv), vv(npv, npv))
      do ib = 1, nblk
        if (bt(ib) /= 1) cycle
        do imt = 1, bnc(ib)
          ! imt counts the partial waves of the block here: the Coulomb force is diagonal in l
          jl = rm%bes(:, :, bl(imt, ib))
          do k = 1, npv
            a(:, k) = model%coul_scale * (2.0_dp / pi) * alpha_em * hbarc * rm%w * rm%r * jl(:, k)
          end do
          call dgemm('T', 'N', npv, npv, rm%nr, 1.0_dp, a, rm%nr, jl, rm%nr, 0.0_dp, vv, npv)
          vcoul((imt - 1) * npv + 1:imt * npv, (imt - 1) * npv + 1:imt * npv, ib) = vv
        end do
      end do
      deallocate (jl, a, vv)
    end if
  end subroutine pot_setup

  !> Removes the potential (strong and Coulomb) in the partial waves with l > l12max or j > j12max.
  subroutine pot_restrict(l12max, j12max)
    integer, intent(in) :: l12max, j12max
    integer :: ib, ic
    do ib = 1, nblk
      do ic = 1, bnc(ib)
        if (bl(ic, ib) > l12max .or. bj(ib) > j12max) then
          vnn((ic - 1) * npv + 1:ic * npv, :, :, ib) = 0.0_dp; vnn(:, (ic - 1) * npv + 1:ic * npv, :, ib) = 0.0_dp
          vcoul((ic - 1) * npv + 1:ic * npv, :, ib) = 0.0_dp; vcoul(:, (ic - 1) * npv + 1:ic * npv, ib) = 0.0_dp
        end if
      end do
    end do
  end subroutine pot_restrict

  !> The np potential in the pp (nn) pair as well (test without charge dependence of the strong force).
  subroutine pot_np_in_all_pairs()
    vnn(:, :, 2, :) = vnn(:, :, 1, :)
  end subroutine pot_np_in_all_pairs

  !> Diagnostic: opposite sign of the coupling l = j - 1 <-> j + 1 (potential with factors i^l).
  subroutine pot_reverse_tensor()
    integer :: ib
    do ib = 1, nblk
      if (bnc(ib) /= 2) cycle
      vnn(1:npv, npv + 1:2 * npv, :, ib) = -vnn(1:npv, npv + 1:2 * npv, :, ib)
      vnn(npv + 1:2 * npv, 1:npv, :, ib) = -vnn(npv + 1:2 * npv, 1:npv, :, ib)
    end do
  end subroutine pot_reverse_tensor

  !> OPEG model (test potential of this code):
  !>   V = V_c^{st}(r) + V_pi (tau1.tau2) [ (sigma1.sigma2) Y(x) R(r) + S12 T(x) R(r)^2 ] + V_ls(r) L.S,
  !>   x = mu r, Y = e^-x / x, T = (1 + 3/x + 3/x^2) Y, R = 1 - exp(-r^2/b^2),
  !>   V_c = V_R exp(-k_R r^2) + V_A^{st} exp(-k_A^{st} r^2)   (even waves: triplet, singlet; odd waves: V_odd),
  !>   V_ls = V_LS exp(-k_LS r^2) for s = 1.
  subroutine opeg_radial(rm, s, t, model, fc, ft, fls)
    type(rmesh_t), intent(in) :: rm
    integer, intent(in) :: s, t
    type(pot_model), intent(in) :: model
    real(dp), intent(out) :: fc(rm%nr), ft(rm%nr), fls(rm%nr)
    real(dp) :: tt, ss, x, y, reg, r
    integer :: i
    tt = 2.0_dp * t * (t + 1) - 3.0_dp
    ss = 2.0_dp * s * (s + 1) - 3.0_dp
    do i = 1, rm%nr
      r = rm%r(i)
      x = model%og_mu * r; y = exp(-x) / x; reg = 1.0_dp - exp(-(r / model%og_b)**2)
      fc(i) = model%og_vr * exp(-model%og_kr * r * r) + model%og_vpi * tt * ss * y * reg
      if (s == 1 .and. t == 0) then
        fc(i) = fc(i) + model%og_vt * exp(-model%og_kt * r * r)
      else if (s == 0 .and. t == 1) then
        fc(i) = fc(i) + model%og_vs * exp(-model%og_ks * r * r)
      else
        fc(i) = fc(i) + model%og_vodd * exp(-model%og_kodd * r * r)
      end if
      ft(i) = 0.0_dp; fls(i) = 0.0_dp
      if (s == 1) then
        ft(i) = model%og_vpi * tt * (1.0_dp + 3.0_dp / x + 3.0_dp / (x * x)) * y * reg**2
        fls(i) = model%og_vls * exp(-model%og_kls * r * r)
      end if
    end do
  end subroutine opeg_radial

  !> Reid soft-core potential (Reid, Ann. Phys. 50, 411 (1968)) in the partial waves 1S0 and 3S1-3D1;
  !> all other partial waves are set to zero.  x = 0.7 r, h = 10.463 MeV.
  subroutine rsc_radial(rm, ib, fc, ft, fls)
    type(rmesh_t), intent(in) :: rm
    integer, intent(in) :: ib
    real(dp), intent(out) :: fc(rm%nr), ft(rm%nr), fls(rm%nr)
    real(dp), parameter :: h = 10.463_dp
    real(dp) :: x, e1, e2, e4, e6, e7
    integer :: i
    fc = 0.0_dp; ft = 0.0_dp; fls = 0.0_dp
    do i = 1, rm%nr
      x = 0.7_dp * rm%r(i)
      e1 = exp(-x) / x; e2 = exp(-2.0_dp * x) / x; e4 = exp(-4.0_dp * x) / x
      e6 = exp(-6.0_dp * x) / x; e7 = exp(-7.0_dp * x) / x
      if (bj(ib) == 0 .and. bs(ib) == 0) then
        fc(i) = -h * e1 - 1650.6_dp * e4 + 6484.2_dp * e7
      else if (bj(ib) == 1 .and. bs(ib) == 1 .and. bl(1, ib) == 0) then
        fc(i) = -h * e1 + 105.468_dp * e2 - 3187.8_dp * e4 + 9924.3_dp * e6
        ft(i) = -h * ((1.0_dp + 3.0_dp / x + 3.0_dp / (x * x)) * e1 - (12.0_dp / x + 3.0_dp / (x * x)) * e4) &
                + 351.77_dp * e4 - 1673.5_dp * e6
        fls(i) = 708.91_dp * e4 - 2713.1_dp * e6
      end if
    end do
  end subroutine rsc_radial

  !> Reads the potential file of SPEC Sec. 3; its mesh must be the momentum mesh of the solver.  Of every block the
  !> matrices with mt = 0 and mt = 2 M_T (twoMT) are kept.  A block with j <= jrequired that is missing is an error; a
  !> missing block with larger j leaves a potential of zero.
  subroutine read_potfile(fname, twoMT, unit, jrequired)
    character(*), intent(in) :: fname
    integer, intent(in) :: twoMT, unit, jrequired
    integer :: u, npts, nb, k, hdr(7), ib, imt, n, ios, nfound(2, nblk), nc
    real(dp), allocatable :: pf(:), v(:, :)
    open (newunit=u, file=trim(fname), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write (unit, *) 'cannot open potential file ', trim(fname); error stop 1
    end if
    read (u) npts
    allocate (pf(npts))
    read (u) pf
    if (npts /= npv) then
      write (unit, *) 'potential file: number of mesh points', npts, ' differs from the solver mesh', npv; error stop 1
    end if
    if (maxval(abs(pf - pv)) > 1.0e-9_dp) then
      write (unit, *) 'potential file: mesh differs from the solver mesh, max deviation', maxval(abs(pf - pv)); error stop 1
    end if
    read (u) nb
    nfound = 0
    ! per block 7 integers, then the matrix with the index (ic - 1)*npts + ip; blocks that are not needed are skipped
    do k = 1, nb
      read (u) hdr                       ! j, s, t, mt, ncoup, l1, l2
      n = hdr(5) * npts
      allocate (v(n, n))
      read (u) v
      ib = find_block(hdr(1), hdr(2), hdr(6))
      imt = 0
      if (hdr(4) == 0) imt = 1
      if (hdr(4) == twoMT) imt = 2
      if (ib > 0 .and. imt > 0) then
        if (bt(ib) /= hdr(3)) then
          write (unit, *) 'potential file: isospin of block', hdr, ' violates the Pauli principle'; error stop 1
        end if
        nc = bnc(ib)
        if (nc == 2 .and. (hdr(5) /= 2 .or. hdr(7) /= bl(2, ib))) then
          write (unit, *) 'potential file: block', hdr, ' is not coupled as expected'; error stop 1
        end if
        vnn(1:nc * npv, 1:nc * npv, imt, ib) = v(1:nc * npv, 1:nc * npv)
        nfound(imt, ib) = nfound(imt, ib) + 1
      end if
      deallocate (v)
    end do
    close (u)
    ! complete: every block found once for the np pair and, if t = 1, once for the pp or nn pair
    do ib = 1, nblk
      if (bj(ib) > jrequired .and. sum(nfound(:, ib)) == 0) cycle
      if (nfound(1, ib) /= 1 .or. (bt(ib) == 1 .and. nfound(2, ib) /= 1)) then
        write (unit, '(a,4i3,a,2i3)') ' potential file: block j s t l1 =', bj(ib), bs(ib), bt(ib), bl(1, ib), &
          ' found (np, pp/nn) times:', nfound(:, ib)
        error stop 1
      end if
    end do
    write (unit, '(a,a,a,i4,a)') ' potential file ', trim(fname), ' read (', nb, ' blocks)'
  end subroutine read_potfile

  !> Two-body diagnostics: bound states of every block and the scattering length of the s waves, for the np pair and, where
  !> the interaction differs, for the pp or nn pair.  a = (pi/2) (m/hbar^2) t(0, 0; E = 0), where the first mesh point
  !> stands for p = 0.  For the pp pair this includes the Coulomb potential cut off at rcoul; it is not the Coulomb-modified
  !> scattering length.  elow: energy of the lowest bound state found (MeV), 0 if there is none: a bound state of three
  !> nucleons lies below it.
  subroutine two_body_report(unit, elow)
    integer, intent(in) :: unit
    real(dp), intent(out) :: elow
    integer :: ib, n, i, k, info, imt, ip, ic
    real(dp), allocatable :: h(:, :), ev(:), work(:), a(:, :), b(:, :)
    integer, allocatable :: ipiv(:)
    real(dp) :: pd, sq
    character(2) :: lab(2)
    lab = ['np', 'pp']
    if (pot_twoMT == -1) lab(2) = 'nn'
    elow = 0.0_dp
    write (unit, '(a)') ' two-body diagnostics (strong potential + Coulomb where present):'
    do ib = 1, nblk
      n = bnc(ib) * npv
      do imt = 1, 2
        if (imt == 2 .and. bt(ib) == 0) cycle
        if (imt == 2 .and. maxval(abs(vnn(:, :, 2, ib) - vnn(:, :, 1, ib))) == 0.0_dp .and. .not. coulomb_on) cycle
        allocate (h(n, n), ev(n), work(64 * n))
        ! Hamiltonian between the orthonormal states |p_i l> p_i sqrt(w_i); ip, ic: mesh points of row and column
        do k = 1, n
          do i = 1, n
            ip = mod(i - 1, npv) + 1; ic = mod(k - 1, npv) + 1
            sq = sqrt(wv(ip) * wv(ic)) * pv(ip) * pv(ic)
            h(i, k) = sq * vnn(i, k, imt, ib)
            if (imt == 2 .and. coulomb_on) h(i, k) = h(i, k) + sq * vcoul(i, k, ib)
          end do
          h(k, k) = h(k, k) + hb2m * pv(mod(k - 1, npv) + 1)**2
        end do
        call dsyev('V', 'U', n, h, n, ev, work, size(work), info)
        if (info /= 0) error stop 'two_body_report: dsyev failed'
        elow = min(elow, ev(1))
        ! eigenvalues in ascending order; P(l2): weight of the second partial wave of a coupled block
        do k = 1, n
          if (ev(k) >= 0.0_dp) exit
          pd = 0.0_dp
          if (bnc(ib) == 2) pd = sum(h(npv + 1:n, k)**2)
          write (unit, '(a,a,a,3i2,a,i2,a,f12.6,a,f8.4,a)') '   bound state ', lab(imt), ' block j s t =', bj(ib), bs(ib), &
            bt(ib), ' l =', bl(1, ib), ':  E =', ev(k), ' MeV,  P(l2) =', 100 * pd, ' %'
        end do
        deallocate (h, ev, work)
        if (bl(1, ib) == 0) then
          allocate (a(n, n), b(n, n), ipiv(n))
          ! (1 - V G0) t = V at E = 0: the p^2 of the measure cancels the pole of G0
          do k = 1, n
            ip = mod(k - 1, npv) + 1
            do i = 1, n
              b(i, k) = vnn(i, k, imt, ib)
              if (imt == 2 .and. coulomb_on) b(i, k) = b(i, k) + vcoul(i, k, ib)
              a(i, k) = b(i, k) * wv(ip) / hb2m          ! -V G0 at E = 0:  G0 = -1/(hb2m p^2)
            end do
            a(k, k) = a(k, k) + 1.0_dp
          end do
          call dgesv(n, n, a, n, ipiv, b, n, info)
          if (info < 0) error stop 'two_body_report: dgesv failed'
          if (info == 0) then
            write (unit, '(a,a,a,3i2,a,f12.5,a)') '   scattering length ', lab(imt), ' block j s t =', bj(ib), bs(ib), bt(ib), &
              ':  a =', 0.5_dp * pi / hb2m * b(1, 1), ' fm'
          else
            ! 1 - V G0 is singular at E = 0: a bound state at the threshold
            write (unit, '(a,a,a,3i2,a)') '   scattering length ', lab(imt), ' block j s t =', bj(ib), bs(ib), bt(ib), &
              ':  infinite (bound state at E = 0)'
          end if
          deallocate (a, b, ipiv)
        end if
      end do
    end do
  end subroutine two_body_report
end module potential
