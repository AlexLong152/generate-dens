!> Literal transcription of Eq. (1) of arXiv:2012.12396 in momentum space with explicit 8 x 8 spin and 8 x 8
!> isospin matrices of three nucleons. Used only by the test programs, as a reference that is independent of
!> the module tnf_mod (no coordinate space, no tensor decomposition, no partial-wave shortcuts).
!>
!> The printed expression is
!>   V = seed(1,2,3) + 5 permutations,
!>   seed(a,b,c) = g_A^2/(8 F^4) F(q_a) F(q_c) { s_a.q_a s_c.q_c /(D_a D_c) [ T_ac (2 c3 q_a.q_c - 4 c1 M^2) + c4 T_acb q_a x q_c . s_b ]
!>                   + C s_a.q_a/D_a ( 2 c3 T_ac s_c.q_a + c4 T_acb q_a x s_c . s_b )
!>                   + C s_c.q_c/D_c ( 2 c3 T_ac s_a.q_c + c4 T_acb s_a x q_c . s_b )
!>                   + C^2 ( 2 c3 T_ac s_a.s_c + c4 T_acb s_a x s_c . s_b ) }
!>               - g_A D/(8 F^2) T_ac exp(-(p_ab^2 + p_ab'^2)/Lam^2) F(q_c) [ s_c.q_c s_a.q_c / D_c + C s_a.s_c ]
!>               + (1/2) E T_ab exp(-(p_ab^2 + p_ab'^2)/Lam^2) exp(-3 (k_c^2 + k_c'^2)/(4 Lam^2)),
!> with (a,b,c) = (1,2,3) in the paper [there written with the labels 1, 3 for the outer nucleons and 2 for the
!> middle one], q_i = k_i' - k_i (final minus initial), D_i = q_i^2 + M^2, F(q) = exp(-(q^2 + M^2)/Lam^2),
!> T_ij = tau_i.tau_j, T_ijk = tau_i x tau_j . tau_k, p_ab = (k_a - k_b)/2, k_c -> (2 k_c - k_a - k_b)/3.
!> Matrix elements between momentum eigenstates: <k'|V|k> = (2 pi)^-6 delta(P' - P) V.
module tnf_literal
  use kinds
  use angmom, only: cg, ylm
  implicit none

  real(dp) :: lit_gA = 1.29_dp, lit_Fpi = 92.4_dp, lit_Mpi = 138.03_dp, lit_LamChi = 700.0_dp, lit_hbarc = hbarc
  real(dp) :: lit_lambda = 450.0_dp          !< cutoff in MeV
  logical :: lit_noreg = .false.             !< .true.: unregularised force (all regulators 1, C = -1/3)
  complex(dp) :: sgm(8, 8, 3, 3)             !< sgm(:,:,a,n): Pauli matrix a of nucleon n
  complex(dp) :: sisj(8, 8, 3, 3, 3, 3)      !< sisj(:,:,a,b,n,m) = sgm(a,n) sgm(b,m)
  complex(dp) :: tij(8, 8, 3)                !< tau_1.tau_2, tau_1.tau_3, tau_2.tau_3
  complex(dp) :: t123(8, 8)                  !< tau_1 x tau_2 . tau_3
  complex(dp) :: sdots(8, 8, 3)              !< sigma_1.sigma_2, sigma_1.sigma_3, sigma_2.sigma_3
  complex(dp) :: unit8(8, 8)
  complex(dp) :: sxs(8, 8, 3, 3, 3)          !< sxs(:,:,a,c,b) = sigma_a x sigma_c . sigma_b
  real(dp) :: leps(3, 3, 3)
  integer, parameter :: perms(3, 6) = reshape([1, 2, 3, 2, 3, 1, 3, 1, 2, 2, 1, 3, 1, 3, 2, 3, 2, 1], [3, 6])
  logical :: lit_ready = .false.

contains

  pure integer function lstate(m1, m2, m3) result(i)
    integer, intent(in) :: m1, m2, m3
    i = 1 + (1 - m1) / 2 + (1 - m2) + 2 * (1 - m3)
  end function lstate

  pure integer function pairidx(i, j) result(k)
    integer, intent(in) :: i, j
    k = i + j - 2          ! (1,2) -> 1, (1,3) -> 2, (2,3) -> 3
  end function pairidx

  subroutine lit_init()
    complex(dp) :: s2(2, 2, 3)
    integer :: n, a, b, m, i, j, mi(3), mj(3), k
    s2 = (0.0_dp, 0.0_dp)
    s2(1, 2, 1) = 1.0_dp; s2(2, 1, 1) = 1.0_dp
    s2(1, 2, 2) = -ci; s2(2, 1, 2) = ci
    s2(1, 1, 3) = 1.0_dp; s2(2, 2, 3) = -1.0_dp
    sgm = (0.0_dp, 0.0_dp)
    do i = 1, 8
      mi = [mod(i - 1, 2), mod((i - 1) / 2, 2), (i - 1) / 4]           ! 0 for +1/2, 1 for -1/2
      do j = 1, 8
        mj = [mod(j - 1, 2), mod((j - 1) / 2, 2), (j - 1) / 4]
        do n = 1, 3
          if (any(mi /= mj .and. [1, 2, 3] /= n)) cycle
          do a = 1, 3
            sgm(i, j, a, n) = s2(mi(n) + 1, mj(n) + 1, a)
          end do
        end do
      end do
    end do
    do n = 1, 3
      do m = 1, 3
        do a = 1, 3
          do b = 1, 3
            sisj(:, :, a, b, n, m) = matmul(sgm(:, :, a, n), sgm(:, :, b, m))
          end do
        end do
      end do
    end do
    leps = 0.0_dp
    leps(1, 2, 3) = 1.0_dp; leps(2, 3, 1) = 1.0_dp; leps(3, 1, 2) = 1.0_dp
    leps(3, 2, 1) = -1.0_dp; leps(1, 3, 2) = -1.0_dp; leps(2, 1, 3) = -1.0_dp
    tij = (0.0_dp, 0.0_dp); t123 = (0.0_dp, 0.0_dp)
    do a = 1, 3
      tij(:, :, 1) = tij(:, :, 1) + sisj(:, :, a, a, 1, 2)
      tij(:, :, 2) = tij(:, :, 2) + sisj(:, :, a, a, 1, 3)
      tij(:, :, 3) = tij(:, :, 3) + sisj(:, :, a, a, 2, 3)
      do b = 1, 3
        do k = 1, 3
          if (leps(a, b, k) /= 0.0_dp) t123 = t123 + leps(a, b, k) * matmul(sisj(:, :, a, b, 1, 2), sgm(:, :, k, 3))
        end do
      end do
    end do
    sdots = tij
    unit8 = (0.0_dp, 0.0_dp)
    do i = 1, 8
      unit8(i, i) = 1.0_dp
    end do
    sxs = (0.0_dp, 0.0_dp)
    do n = 1, 3
      do m = 1, 3
        do k = 1, 3
          if (n == m .or. n == k .or. m == k) cycle
          do a = 1, 3
            do b = 1, 3
              do j = 1, 3
                if (leps(a, b, j) /= 0.0_dp) sxs(:, :, n, m, k) = sxs(:, :, n, m, k) &
                  + leps(a, b, j) * matmul(sisj(:, :, a, b, n, m), sgm(:, :, j, k))
              end do
            end do
          end do
        end do
      end do
    end do
    lit_ready = .true.
  end subroutine lit_init

  !> sigma_n . v
  function sdot(n, v) result(m)
    integer, intent(in) :: n
    real(dp), intent(in) :: v(3)
    complex(dp) :: m(8, 8)
    m = v(1) * sgm(:, :, 1, n) + v(2) * sgm(:, :, 2, n) + v(3) * sgm(:, :, 3, n)
  end function sdot

  pure function cross(u, v) result(w)
    real(dp), intent(in) :: u(3), v(3)
    real(dp) :: w(3)
    w = [u(2) * v(3) - u(3) * v(2), u(3) * v(1) - u(1) * v(3), u(1) * v(2) - u(2) * v(1)]
  end function cross

  !> Sign s with tau_a x tau_c . tau_b = s tau_1 x tau_2 . tau_3.
  pure integer function sgn3(a, c, b) result(s)
    integer, intent(in) :: a, c, b
    s = nint(leps(a, c, b))
  end function sgn3

  !> Subtraction constant C(Lambda) (dimensionless), Lambda and M in the same units.
  real(dp) function lit_C(lambda, m) result(c)
    real(dp), intent(in) :: lambda, m
    c = -(lambda * (lambda**2 - 2.0_dp * m**2) + 2.0_dp * sqrt(pi) * m**3 * exp((m / lambda)**2) * erfc(m / lambda)) &
        / (3.0_dp * lambda**3)
  end function lit_C

  !> The seed term for the nucleon labels (a,b,c) = prm, single-nucleon momenta kf (final) and ki (initial)
  !> in fm^-1 (kf(:,n) is the momentum of nucleon n), constants cc = (c1, c3, c4 [GeV^-1], cD, cE).
  !> Result in MeV fm^6 (the printed expression, without the factor (2 pi)^-6), separately for the five terms:
  !>   seed = sum_k iso_k (x) sp(:,:,k),   iso_1,2,4 = T_ac,  iso_3 = T_acb = sg tau_1 x tau_2 . tau_3,  iso_5 = T_ab.
  !> iac, iab: index of the isospin operators T_ac, T_ab in tij; sg: the sign of T_acb.
  subroutine lit_seed(prm, kf, ki, cc, sp, iac, iab, sg)
    integer, intent(in) :: prm(3)
    real(dp), intent(in) :: kf(3, 3), ki(3, 3), cc(5)
    complex(dp), intent(out) :: sp(8, 8, 5)
    integer, intent(out) :: iac, iab, sg
    integer :: a, b, c, i, j, k
    real(dp) :: hc, gA, F, M, Lam, Lchi, c1, c3, c4, dd, ee, csub, qa(3), qc(3), da, dc, fa, fc, pre
    real(dp) :: pab(3), pabp(3), kc(3), kcp(3), regp, rege
    complex(dp) :: ma(8, 8), mc(8, 8), mac(8, 8), x1(8, 8), x2(8, 8), x3(8, 8)
    if (.not. lit_ready) call lit_init()
    a = prm(1); b = prm(2); c = prm(3)
    hc = lit_hbarc
    gA = lit_gA; F = lit_Fpi / hc; M = lit_Mpi / hc; Lam = lit_lambda / hc; Lchi = lit_LamChi / hc
    c1 = cc(1) * hc / 1000.0_dp; c3 = cc(2) * hc / 1000.0_dp; c4 = cc(3) * hc / 1000.0_dp
    dd = cc(4) / (F**2 * Lchi); ee = cc(5) / (F**4 * Lchi)
    qa = kf(:, a) - ki(:, a); qc = kf(:, c) - ki(:, c)
    da = sum(qa * qa) + M**2; dc = sum(qc * qc) + M**2
    pab = 0.5_dp * (ki(:, a) - ki(:, b)); pabp = 0.5_dp * (kf(:, a) - kf(:, b))
    kc = (2.0_dp * ki(:, c) - ki(:, a) - ki(:, b)) / 3.0_dp; kcp = (2.0_dp * kf(:, c) - kf(:, a) - kf(:, b)) / 3.0_dp
    if (lit_noreg) then
      fa = 1.0_dp; fc = 1.0_dp; csub = -1.0_dp / 3.0_dp; regp = 1.0_dp; rege = 1.0_dp
    else
      fa = exp(-da / Lam**2); fc = exp(-dc / Lam**2); csub = lit_C(Lam, M)
      regp = exp(-(sum(pab * pab) + sum(pabp * pabp)) / Lam**2)
      rege = exp(-0.75_dp * (sum(kc * kc) + sum(kcp * kcp)) / Lam**2)
    end if
    iac = pairidx(min(a, c), max(a, c)); iab = pairidx(min(a, b), max(a, b)); sg = sgn3(a, c, b)

    ma = sdot(a, qa); mc = sdot(c, qc); mac = matmul(ma, mc)
    pre = hc * gA**2 / (8.0_dp * F**4) * fa * fc
    ! c1:  s_a.q_a s_c.q_c /(D_a D_c) T_ac (-4 c1 M^2)
    sp(:, :, 1) = pre * (-4.0_dp * c1 * M**2) / (da * dc) * mac
    ! c3
    sp(:, :, 2) = pre * 2.0_dp * c3 * (mac * sum(qa * qc) / (da * dc) + csub / da * matmul(ma, sdot(c, qa)) &
                                      + csub / dc * matmul(mc, sdot(a, qc)) + csub**2 * sdots(:, :, iac))
    ! c4
    x1 = (0.0_dp, 0.0_dp); x2 = x1
    do i = 1, 3
      do j = 1, 3
        do k = 1, 3
          if (leps(i, j, k) == 0.0_dp) cycle
          x1 = x1 + leps(i, j, k) * qa(i) * sisj(:, :, j, k, c, b)          ! q_a x s_c . s_b
          x2 = x2 + leps(i, j, k) * qc(j) * sisj(:, :, i, k, a, b)          ! s_a x q_c . s_b
        end do
      end do
    end do
    x3 = sxs(:, :, a, c, b)                                                 ! s_a x s_c . s_b
    sp(:, :, 3) = pre * c4 * (matmul(mac, sdot(b, cross(qa, qc))) / (da * dc) + csub / da * matmul(ma, x1) &
                              + csub / dc * matmul(mc, x2) + csub**2 * x3)
    ! cD
    sp(:, :, 4) = -hc * gA * dd / (8.0_dp * F**2) * regp * fc * (matmul(mc, sdot(a, qc)) / dc + csub * sdots(:, :, iac))
    ! cE
    sp(:, :, 5) = 0.5_dp * hc * ee * regp * rege * unit8
  end subroutine lit_seed

  !> Single-nucleon momenta in the centre-of-mass frame from the Jacobi momenta of SPEC Sec. 2.
  pure subroutine jacobi_to_single(p, q, k)
    real(dp), intent(in) :: p(3), q(3)
    real(dp), intent(out) :: k(3, 3)
    k(:, 1) = p - 0.5_dp * q; k(:, 2) = -p - 0.5_dp * q; k(:, 3) = q
  end subroutine jacobi_to_single

  !> 64 x 64 matrix (index is + 8 (it - 1), spin is, isospin it) of one of the five terms (iterm) or of their
  !> sum (iterm = 0):  which = 0: all six permutations;  which = k = 1, 2, 3: the part V^(k) as assigned in the
  !> README (two-pion exchange: permutations with the middle nucleon b = k; cD and cE: permutations with c = k).
  subroutine lit_matrix(which, iterm, kf, ki, cc, v)
    integer, intent(in) :: which, iterm
    real(dp), intent(in) :: kf(3, 3), ki(3, 3), cc(5)
    complex(dp), intent(out) :: v(64, 64)
    complex(dp) :: sp(8, 8, 5), iso(8, 8)
    integer :: ip, prm(3), iac, iab, sg, k, is, it, js, jt
    v = (0.0_dp, 0.0_dp)
    do ip = 1, 6
      prm = perms(:, ip)
      call lit_seed(prm, kf, ki, cc, sp, iac, iab, sg)
      do k = 1, 5
        if (iterm /= 0 .and. iterm /= k) cycle
        if (which /= 0) then
          if (k <= 3 .and. prm(2) /= which) cycle
          if (k >= 4 .and. prm(3) /= which) cycle
        end if
        select case (k)
        case (1, 2, 4); iso = tij(:, :, iac)
        case (3); iso = sg * t123
        case default; iso = tij(:, :, iab)
        end select
        do jt = 1, 8
          do it = 1, 8
            if (iso(it, jt) == (0.0_dp, 0.0_dp)) cycle
            do js = 1, 8
              do is = 1, 8
                v(is + 8 * (it - 1), js + 8 * (jt - 1)) = v(is + 8 * (it - 1), js + 8 * (jt - 1)) + sp(is, js, k) * iso(it, jt)
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine lit_matrix

  !> Terms of the partial-wave state |(l s) j (lam 1/2) I; J M>: coefficient co(n) of
  !> Y_{l ml(n)}(p^) Y_{lam mlam(n)}(q^) |spin product state ist(n)>.
  subroutine pw_terms(l, s, j, lamb, twoI, twoJ, twoM, n, ist, ml, mlam, co)
    integer, intent(in) :: l, s, j, lamb, twoI, twoJ, twoM
    integer, intent(out) :: n, ist(:), ml(:), mlam(:)
    real(dp), intent(out) :: co(:)
    integer :: m1, m2, m3, ms, mj, mI, mla, mll
    real(dp) :: c
    n = 0
    do m3 = 1, -1, -2
      do m2 = 1, -1, -2
        do m1 = 1, -1, -2
          ms = m1 + m2
          if (abs(ms) > 2 * s) cycle
          do mll = -l, l
            mj = 2 * mll + ms
            if (abs(mj) > 2 * j) cycle
            mI = twoM - mj
            if (abs(mI) > twoI) cycle
            mla = mI - m3
            if (abs(mla) > 2 * lamb) cycle
            c = cg(2 * j, mj, twoI, mI, twoJ, twoM) * cg(2 * l, 2 * mll, 2 * s, ms, 2 * j, mj) &
                * cg(2 * lamb, mla, 1, m3, twoI, mI) * cg(1, m1, 1, m2, 2 * s, ms)
            if (c == 0.0_dp) cycle
            n = n + 1
            ist(n) = lstate(m1, m2, m3); ml(n) = mll; mlam(n) = mla / 2; co(n) = c
          end do
        end do
      end do
    end do
  end subroutine pw_terms

  !> Isospin state |(t 1/2) T MT> in the product basis.
  subroutine lit_isostate(t, twoT, twoMT, eta)
    integer, intent(in) :: t, twoT, twoMT
    real(dp), intent(out) :: eta(8)
    integer :: m1, m2, m3
    eta = 0.0_dp
    do m3 = 1, -1, -2
      do m2 = 1, -1, -2
        do m1 = 1, -1, -2
          eta(lstate(m1, m2, m3)) = cg(1, m1, 1, m2, 2 * t, m1 + m2) * cg(2 * t, m1 + m2, 1, m3, twoT, twoMT)
        end do
      end do
    end do
  end subroutine lit_isostate
end module tnf_literal
