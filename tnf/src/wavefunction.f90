!> Model wave function of the three-nucleon bound state (3He, 3H): real partial-wave amplitudes, random but
!> plausible parameters, exactly antisymmetric.
!>
!> psi_M = a_S  F_S  X^a_M                                   (principal S state:  space symmetric)
!>       + a_S' F_S' (phi^rho X^lam_M - phi^lam X^rho_M)/sqrt2 (S' state:           space mixed)
!>       + a_D  F_D  sum_mL <2 mL 3/2 mS|1/2 M> (T^rho_mL eta^lam - T^lam_mL eta^rho)/sqrt2 chi^{3/2}_mS   (D state)
!>
!> with rho = sqrt(2) p_12, lam = -sqrt(3/2) p_3 (rest frame), I = rho^2 + lam^2 = k_1^2 + k_2^2 + k_3^2.
!> F_S = (Gaussians in I) (1 + c4 s4 + c8 s4^2), F_S' and F_D = (Gaussian in I) (1 + d4 s4), (1 + e4 s4), where
!> s4 = [(rho^2-lam^2)^2 + 4 (rho.lam)^2] / b^4 is invariant under permutations. The polynomial factors
!> populate the pair partial waves up to l12 = 4, i.e. every pair channel with j12 <= 5 that l12 <= 4 allows;
!> with j12 <= 5 the partial-wave expansion of this wave function is complete.
!> (chi^rho, chi^lam): pair (12) coupled to spin 0 / 1, then with nucleon 3 to 1/2; eta likewise for isospin.
!> X^a, X^rho, X^lam: antisymmetric and mixed-symmetry spin-isospin states with S = T = 1/2.
!> The pure oscillator model of Sec. 10.1 of the paper is the special case a_S' = a_D = 0, one Gaussian.
module wavefunction
  use kinds
  use angmom
  implicit none

  ! --- parameters of the spatial functions (momenta in fm^-1)
  real(dp) :: bS1 = 0.625_dp, bS2 = 1.5_dp, aS2 = 0.0_dp, c4 = 0.0_dp, bSp = 0.7_dp, bD = 1.0_dp
  real(dp) :: c8 = 0.0_dp, d4 = 0.0_dp, e4 = 0.0_dp
  real(dp) :: ampS = 1.0_dp, ampSp = 0.0_dp, ampD = 0.0_dp
  real(dp) :: probS = 1.0_dp, probSp = 0.0_dp, probD = 0.0_dp      ! filled by the main program

  ! --- tables: state index 1..8 of three spin-1/2 (or isospin-1/2) projections
  integer :: twom(3, 8)                    ! twice the projection of nucleon 1,2,3
  real(dp) :: chi0(8, 2), chi1(8, 2)       ! pair spin 0 / 1 coupled with nucleon 3 to 1/2; second index: 1 -> M=+1/2, 2 -> M=-1/2
  real(dp) :: chi32(8, 4)                  ! total spin 3/2; second index: 2 m_S = 3, 1, -1, -3
  real(dp) :: cgD(-2:2, 2)                 ! <2 mL 3/2 (M-mL) | 1/2 M>
  real(dp) :: cg112(-1:1, -1:1)            ! <1 m1 1 m2 | 2 m1+m2>
  logical, private :: tables_ready = .false.

contains

  integer function istate(m1, m2, m3) result(i)      ! arguments: twice the projections (+1 or -1)
    integer, intent(in) :: m1, m2, m3
    i = 1 + (1 - m1) / 2 + (1 - m2) + 2 * (1 - m3)
  end function istate

  subroutine wf_tables()
    integer :: i, m1, m2, m3, im, twoMM, k, twomS, mL, ma, mb
    do m3 = 1, -1, -2
      do m2 = 1, -1, -2
        do m1 = 1, -1, -2
          i = istate(m1, m2, m3)
          twom(:, i) = [m1, m2, m3]
          do im = 1, 2
            twoMM = 3 - 2 * im
            chi0(i, im) = cg(1, m1, 1, m2, 0, 0) * cg(0, 0, 1, m3, 1, twoMM)
            chi1(i, im) = cg(1, m1, 1, m2, 2, m1 + m2) * cg(2, m1 + m2, 1, m3, 1, twoMM)
          end do
          do k = 1, 4
            twomS = 5 - 2 * k
            chi32(i, k) = cg(1, m1, 1, m2, 2, m1 + m2) * cg(2, m1 + m2, 1, m3, 3, twomS)
          end do
        end do
      end do
    end do
    do im = 1, 2
      twoMM = 3 - 2 * im
      do mL = -2, 2
        cgD(mL, im) = cg(4, 2 * mL, 3, twoMM - 2 * mL, 1, twoMM)
      end do
    end do
    do ma = -1, 1
      do mb = -1, 1
        cg112(ma, mb) = cg(2, 2 * ma, 2, 2 * mb, 4, 2 * (ma + mb))
      end do
    end do
    tables_ready = .true.
  end subroutine wf_tables

  !> Random, plausible parameters. The probabilities of the S' and D states are drawn here; the amplitudes
  !> are fixed by the main program after the norms of the three components have been computed.
  subroutine wf_random(seed, pSp_target, pD_target, signSp, signD)
    integer, intent(in) :: seed
    real(dp), intent(out) :: pSp_target, pD_target, signSp, signD
    integer :: n, i
    integer, allocatable :: put(:)
    real(dp) :: r(13)
    call random_seed(size=n)
    allocate (put(n))
    do i = 1, n
      put(i) = seed + 37 * i
    end do
    call random_seed(put=put)
    call random_number(r)
    bS1 = 0.56_dp + 0.12_dp * r(1)        ! 1/b_osc for b_osc = 1.5 ... 1.8 fm
    bS2 = 1.20_dp + 0.60_dp * r(2)        ! short-range component
    aS2 = 0.02_dp + 0.06_dp * r(3)
    c4 = 0.005_dp + 0.015_dp * r(4)       ! non-hyperspherical symmetric term (gives l12 = l3 = 2 in the S state)
    bSp = 0.60_dp + 0.30_dp * r(5)
    bD = 0.80_dp + 0.40_dp * r(6)
    pSp_target = 0.010_dp + 0.010_dp * r(7)
    pD_target = 0.060_dp + 0.030_dp * r(8)
    signSp = sign(1.0_dp, r(9) - 0.5_dp)
    signD = sign(1.0_dp, r(10) - 0.5_dp)
    c8 = 2.0e-5_dp + 8.0e-5_dp * r(11)    ! l12 = l3 = 4 in the S state
    d4 = 0.002_dp + 0.008_dp * r(12)      ! l12 = 3 in the S' state
    e4 = 0.002_dp + 0.008_dp * r(13)      ! l12 = 3, 4 in the D state
  end subroutine wf_random

  !> Pure oscillator model of Sec. 10.1 of the paper (three nucleons in the lowest orbital, length bosc in fm).
  subroutine wf_oscillator(bosc)
    real(dp), intent(in) :: bosc
    bS1 = 1.0_dp / bosc; aS2 = 0.0_dp; c4 = 0.0_dp; c8 = 0.0_dp; d4 = 0.0_dp; e4 = 0.0_dp
    ampS = 3.0_dp**0.75_dp * bosc**3 / pi**1.5_dp; ampSp = 0.0_dp; ampD = 0.0_dp
  end subroutine wf_oscillator

  !> Spherical components v_{-1}, v_0, v_{+1} of a real vector.
  pure subroutine spherical(v, s)
    real(dp), intent(in) :: v(3)
    complex(dp), intent(out) :: s(-1:1)
    s(1) = -cmplx(v(1), v(2), dp) / sqrt(2.0_dp)
    s(0) = cmplx(v(3), 0.0_dp, dp)
    s(-1) = cmplx(v(1), -v(2), dp) / sqrt(2.0_dp)
  end subroutine spherical

  !> All 8 x 8 spin-isospin components of psi_M at the Jacobi momenta p12v, p3v (rest frame).
  !> comp(is, it): is = spin state, it = isospin state (index of module function istate).
  !> iM = 1, 2 for M = +1/2, -1/2; iMT = 1, 2 for M_T = +1/2 (3He), -1/2 (3H).
  !> which = 0: full wave function; 1, 2, 3: only the S, S', D component with unit amplitude.
  subroutine psi_eval(p12v, p3v, iM, iMT, comp, which)
    real(dp), intent(in) :: p12v(3), p3v(3)
    integer, intent(in) :: iM, iMT
    complex(dp), intent(out) :: comp(8, 8)
    integer, intent(in), optional :: which
    real(dp) :: rho(3), lam(3), r2, l2, rl, inv, fS, fSp, fD, aS, aSp, aD, phir, phil, s2, s4
    complex(dp) :: sr(-1:1), sl(-1:1), Trho(-2:2), Tlam(-2:2), tr, tl
    integer :: is, it, mL, ma, mb, kS, w
    if (.not. tables_ready) call wf_tables()
    w = 0; if (present(which)) w = which
    aS = ampS; aSp = ampSp; aD = ampD
    if (w == 1) then; aS = 1.0_dp; aSp = 0.0_dp; aD = 0.0_dp; end if
    if (w == 2) then; aS = 0.0_dp; aSp = 1.0_dp; aD = 0.0_dp; end if
    if (w == 3) then; aS = 0.0_dp; aSp = 0.0_dp; aD = 1.0_dp; end if
    s2 = 1.0_dp / sqrt(2.0_dp)
    rho = sqrt(2.0_dp) * p12v; lam = -sqrt(1.5_dp) * p3v
    r2 = sum(rho * rho); l2 = sum(lam * lam); rl = sum(rho * lam); inv = r2 + l2
    s4 = ((r2 - l2)**2 + 4.0_dp * rl**2) / bS1**4
    comp = (0.0_dp, 0.0_dp)
    if (aS /= 0.0_dp) then
      fS = aS * (exp(-inv / (2.0_dp * bS1**2)) + aS2 * exp(-inv / (2.0_dp * bS2**2))) &
           * (1.0_dp + c4 * s4 + c8 * s4**2)
      do it = 1, 8
        do is = 1, 8
          comp(is, it) = fS * s2 * (chi0(is, iM) * chi1(it, iMT) - chi1(is, iM) * chi0(it, iMT))
        end do
      end do
    end if
    if (aSp /= 0.0_dp) then
      fSp = aSp * exp(-inv / (2.0_dp * bSp**2)) * (1.0_dp + d4 * s4)
      phir = 2.0_dp * rl; phil = r2 - l2
      do it = 1, 8
        do is = 1, 8
          ! X^lam = (chi^rho eta^rho - chi^lam eta^lam)/sqrt2,  X^rho = (chi^rho eta^lam + chi^lam eta^rho)/sqrt2
          comp(is, it) = comp(is, it) + fSp * s2 * ( &
                         phir * s2 * (chi0(is, iM) * chi0(it, iMT) - chi1(is, iM) * chi1(it, iMT)) &
                         - phil * s2 * (chi0(is, iM) * chi1(it, iMT) + chi1(is, iM) * chi0(it, iMT)))
        end do
      end do
    end if
    if (aD /= 0.0_dp) then
      fD = aD * exp(-inv / (2.0_dp * bD**2)) * (1.0_dp + e4 * s4)
      call spherical(rho, sr); call spherical(lam, sl)
      Trho = (0.0_dp, 0.0_dp); Tlam = (0.0_dp, 0.0_dp)
      do ma = -1, 1
        do mb = -1, 1
          Trho(ma + mb) = Trho(ma + mb) + 2.0_dp * cg112(ma, mb) * sr(ma) * sl(mb)
          Tlam(ma + mb) = Tlam(ma + mb) + cg112(ma, mb) * (sr(ma) * sr(mb) - sl(ma) * sl(mb))
        end do
      end do
      do mL = -2, 2
        if (cgD(mL, iM) == 0.0_dp) cycle
        kS = (3 - ((3 - 2 * iM) - 2 * mL)) / 2 + 1          ! index of 2 m_S = 2M - 2 mL
        if (kS < 1 .or. kS > 4) cycle
        tr = fD * cgD(mL, iM) * s2 * Trho(mL); tl = fD * cgD(mL, iM) * s2 * Tlam(mL)
        do it = 1, 8
          do is = 1, 8
            ! eta^rho = chi0 (pair isospin 0), eta^lam = chi1 (pair isospin 1)
            comp(is, it) = comp(is, it) + (tr * chi1(it, iMT) - tl * chi0(it, iMT)) * chi32(is, kS)
          end do
        end do
      end do
    end if
  end subroutine psi_eval
end module wavefunction
