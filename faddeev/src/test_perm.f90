!> Test of the permutation operator, independent of the Faddeev equation.
!>
!> A Faddeev-like component psi_alpha(p, q) = c_alpha p^l q^lam exp(-beta (p^2 + 3 q^2 / 4)) with random c_alpha in
!> all channels with l + lam <= lsum_src is a polynomial times a permutation-invariant Gaussian in three
!> dimensions, so that (1 + P) psi has only partial waves with l + lam <= lsum_src and the output basis is complete.
!> Checks:
!>  1. Psi = (1 + P) psi from the partial-wave operator, evaluated in three dimensions, against
!>     psi(x1 x2 x3) + psi(x2 x3 x1) + psi(x3 x1 x2) evaluated directly from the analytic component;
!>  2. antisymmetry of the partial-wave Psi in three dimensions under (23), (13) and the cyclic permutation,
!>     for random single-nucleon momenta and all spin-isospin projections;
!>  3. P Psi = 2 Psi in the partial-wave basis;  4. 3 <psi|Psi> = <Psi|Psi>;
!>  5. totally antisymmetric Gaussian state: P psi = 2 psi, P_S = 1, radius sqrt(beta);
!>  6. isospin matrix of the permutation, including T = 1/2 <-> 3/2.
!> Usage: test_perm [interp_mode] [nx] [lsum_src]
program test_perm
  use kinds
  use quadrature
  use angmom
  use interp
  use channels
  use perm_mod
  use observ
  use omp_lib
  implicit none
  integer, parameter :: jsrc = 3
  real(dp), parameter :: beta = 0.8_dp
  integer :: nx = 24, lsum_src = 4
  type(chset_t) :: sset, oset
  type(perm_t) :: pso, poo, pss
  integer :: nps, nqs, npo, nqo, k, a, i, ipt, twoM, twoMT, m1, m2, m3, t1, t2, t3, n, is, its, iT, t, tp
  real(dp), allocatable :: ps(:), wps(:), qs(:), wqs(:), po(:), wpo(:), qo(:), wqo(:), wpqo(:, :), wpqs(:, :)
  real(dp), allocatable :: psi(:, :, :), psio(:, :, :), tmp(:, :, :), ppsi(:, :, :), cc(:), chi(:, :, :)
  real(dp) :: rr(9), k1(3), k2(3), k3(3), dmax(4), amax, dev, n1, n2, pls(0:2, 2, 2), psym, rp, rn, zp, zn, t0, s
  complex(dp) :: c123(8, 8), c132(8, 8), c321(8, 8), c231(8, 8), e123(8, 8), e231(8, 8), e312(8, 8), ex
  character(32) :: arg

  call get_command_argument(1, arg); if (len_trim(arg) > 0) read (arg, *) interp_mode
  call get_command_argument(2, arg); if (len_trim(arg) > 0) read (arg, *) nx
  call get_command_argument(3, arg); if (len_trim(arg) > 0) read (arg, *) lsum_src
  write (*, '(a,i2,a,i3,a,i2,a,f5.2)') ' test_perm: interpolation mode', interp_mode, ', nx =', nx, ', l + lam <=', lsum_src, &
    ' in the component, beta =', beta

  ! ---- 6. isospin
  write (*, '(a)') ' isospin matrix F_T(t, t'') of the cyclic permutation (rows t = 0, 1):'
  do iT = 1, 2
    write (*, '(a,i1,a,2f12.8,a,2f12.8)') '   T = ', 2 * iT - 1, '/2:', (iso_perm(0, 2 * iT - 1, tp, 2 * iT - 1, 1), tp=0, 1), '  |', &
      (iso_perm(1, 2 * iT - 1, tp, 2 * iT - 1, 1), tp=0, 1)
  end do
  s = 0.0_dp
  do twoMT = -1, 1, 2
    do t = 0, 1
      do tp = 0, 1
        s = max(s, abs(iso_perm(t, 1, tp, 3, twoMT)), abs(iso_perm(t, 3, tp, 1, twoMT)))
        s = max(s, abs(iso_perm(t, 1, tp, 1, twoMT) - iso_perm(t, 1, tp, 1, 1)))
      end do
    end do
  end do
  write (*, '(a,es10.2)') '   max |F(T = 1/2 <-> 3/2)| and dependence on M_T:', s

  ! ---- meshes: source = solver meshes, target = output meshes of SPEC Sec. 2
  nps = 64; nqs = 64; npo = 56; nqo = 64
  allocate (ps(nps), wps(nps), qs(nqs), wqs(nqs), po(npo), wpo(npo), qo(nqo), wqo(nqo), wpqo(npo, nqo), wpqs(nps, nqs))
  call radial_mesh(44, 20, 1.0_dp, 7.0_dp, 35.0_dp, ps, wps)
  call radial_mesh(52, 12, 1.0_dp, 5.0_dp, 18.0_dp, qs, wqs)
  call radial_mesh(44, 12, 1.0_dp, 5.0_dp, 18.0_dp, po, wpo)
  call radial_mesh(52, 12, 1.0_dp, 5.0_dp, 18.0_dp, qo, wqo)
  do i = 1, nqo
    wpqo(:, i) = wpo * po**2 * wqo(i) * qo(i)**2
  end do
  do i = 1, nqs
    wpqs(:, i) = wps * ps**2 * wqs(i) * qs(i)**2
  end do

  call setup_blocks(5, 99)
  call build_chset(sset, jsrc, 99, 99, lsum_src, .true.)
  call build_chset(oset, 5, 99, 7, 8, .true.)
  write (*, '(a,i4,a,i4)') ' channels of the component:', sset%nch, ',  channels of the output basis:', oset%nch
  allocate (psi(nps, nqs, sset%nch), cc(sset%nch))
  call random_seed(size=n)
  call random_seed(put=[(1234 + 7 * i, i=1, n)])
  call random_number(cc)
  cc = cc - 0.5_dp
  do k = 1, sset%nch
    a = sset%ch_ss(k)
    do i = 1, nqs
      psi(:, i, k) = cc(k) * ps**sset%l(a) * qs(i)**sset%lam(a) * exp(-beta * (ps**2 + 0.75_dp * qs(i)**2))
    end do
  end do

  t0 = omp_get_wtime()
  call perm_setup(pso, sset, nps, ps, nqs, qs, oset, npo, po, nqo, qo, nx)
  allocate (psio(npo, nqo, oset%nch), tmp(npo, nqo, oset%nch), ppsi(npo, nqo, oset%nch))
  call perm_apply(pso, psi, ppsi)
  call remesh(sset, nps, ps, nqs, qs, psi, oset, npo, po, nqo, qo, tmp)
  psio = tmp + ppsi
  write (*, '(a,f7.2,a)') ' (1 + P) psi on the output meshes in', omp_get_wtime() - t0, ' s'

  ! ---- 1., 2. three-dimensional checks
  dmax = 0.0_dp; amax = 0.0_dp
  do ipt = 1, 200
    call random_number(rr)
    k1 = 2.4_dp * (rr(1:3) - 0.5_dp); k2 = 2.4_dp * (rr(4:6) - 0.5_dp); k3 = -k1 - k2
    twoM = 1; if (rr(7) > 0.5_dp) twoM = -1
    twoMT = 1; if (rr(8) > 0.5_dp) twoMT = -1
    call eval3d(oset, npo, po, nqo, qo, psio, k1, k2, k3, twoM, twoMT, c123)
    call eval3d(oset, npo, po, nqo, qo, psio, k1, k3, k2, twoM, twoMT, c132)
    call eval3d(oset, npo, po, nqo, qo, psio, k3, k2, k1, twoM, twoMT, c321)
    call eval3d(oset, npo, po, nqo, qo, psio, k2, k3, k1, twoM, twoMT, c231)
    call exact3d(k1, k2, k3, twoM, twoMT, e123)
    call exact3d(k2, k3, k1, twoM, twoMT, e231)
    call exact3d(k3, k1, k2, twoM, twoMT, e312)
    do m3 = 1, -1, -2; do m2 = 1, -1, -2; do m1 = 1, -1, -2
      do t3 = 1, -1, -2; do t2 = 1, -1, -2; do t1 = 1, -1, -2
        is = istate(m1, m2, m3); its = istate(t1, t2, t3)
        ex = e123(is, its) + e231(istate(m2, m3, m1), istate(t2, t3, t1)) + e312(istate(m3, m1, m2), istate(t3, t1, t2))
        amax = max(amax, abs(ex))
        dmax(1) = max(dmax(1), abs(c123(is, its) - ex))
        dev = abs(c123(is, its) + c132(istate(m1, m3, m2), istate(t1, t3, t2))); dmax(2) = max(dmax(2), dev)
        dev = abs(c123(is, its) + c321(istate(m3, m2, m1), istate(t3, t2, t1))); dmax(3) = max(dmax(3), dev)
        dev = abs(c123(is, its) - c231(istate(m2, m3, m1), istate(t2, t3, t1))); dmax(4) = max(dmax(4), dev)
      end do; end do; end do
    end do; end do; end do
  end do
  write (*, '(a)') ' three-dimensional checks, 200 random momentum sets (|k_i| up to 2 fm^-1), M and M_T random, 64 components:'
  write (*, '(a,es10.3)') '   max |Psi| (direct)                                        ', amax
  write (*, '(a,es10.3)') '   max |Psi_pw - [psi(123) + psi(231) + psi(312)]| / max|Psi|', dmax(1) / amax
  write (*, '(a,es10.3)') '   max |Psi(1 3 2) + Psi(1 2 3)| / max|Psi|                  ', dmax(2) / amax
  write (*, '(a,es10.3)') '   max |Psi(3 2 1) + Psi(1 2 3)| / max|Psi|                  ', dmax(3) / amax
  write (*, '(a,es10.3)') '   max |Psi(2 3 1) - Psi(1 2 3)| / max|Psi|                  ', dmax(4) / amax

  ! ---- 3., 4. P Psi = 2 Psi, norms
  call perm_setup(poo, oset, npo, po, nqo, qo, oset, npo, po, nqo, qo, nx)
  call perm_apply(poo, psio, tmp)
  n1 = 0.0_dp; n2 = 0.0_dp; s = 0.0_dp
  do k = 1, oset%nch
    n2 = n2 + sum(wpqo * psio(:, :, k)**2)
    s = s + sum(wpqo * (tmp(:, :, k) - 2.0_dp * psio(:, :, k))**2)
  end do
  call perm_setup(pss, sset, nps, ps, nqs, qs, sset, nps, ps, nqs, qs, nx)
  allocate (chi(nps, nqs, sset%nch))
  call perm_apply(pss, psi, chi)
  do k = 1, sset%nch
    n1 = n1 + 3.0_dp * sum(wpqs * psi(:, :, k) * (psi(:, :, k) + chi(:, :, k)))
  end do
  write (*, '(a,es10.3)') ' ||P Psi - 2 Psi|| / ||2 Psi|| in the output basis             ', sqrt(s / (4.0_dp * n2))
  write (*, '(a,2f16.10,a,es10.3)') ' 3 <psi|Psi>, <Psi|Psi>:', n1, n2, ',  relative difference', (n2 - n1) / n1

  ! ---- 5. totally antisymmetric Gaussian state
  psi = 0.0_dp
  do i = 1, nqs
    k = find_channel(sset, 0, 0, 0, 0, 1, 1); psi(:, i, k) = exp(-beta * (ps**2 + 0.75_dp * qs(i)**2)) / sqrt(2.0_dp)
    k = find_channel(sset, 0, 1, 1, 0, 1, 1); psi(:, i, k) = -exp(-beta * (ps**2 + 0.75_dp * qs(i)**2)) / sqrt(2.0_dp)
  end do
  call perm_apply(pso, psi, ppsi)
  call remesh(sset, nps, ps, nqs, qs, psi, oset, npo, po, nqo, qo, tmp)
  s = 0.0_dp; n2 = 0.0_dp
  do k = 1, oset%nch
    s = s + sum(wpqo * (ppsi(:, :, k) - 2.0_dp * tmp(:, :, k))**2); n2 = n2 + sum(wpqo * tmp(:, :, k)**2)
  end do
  psio = (tmp + ppsi) / sqrt(9.0_dp * n2)
  call ls_probs(oset, npo, nqo, wpqo, psio, pls, psym)
  call radii(oset, 1, npo, po, wpo, nqo, qo, wqo, psio, rp, rn, zp, zn)
  write (*, '(a,es10.3)') ' antisymmetric Gaussian state: ||P psi - 2 psi|| / ||2 psi||   ', sqrt(s / (4.0_dp * n2))
  write (*, '(a,f12.9,a,f12.9,a,2es10.2)') '   P(L=0) =', sum(pls(0, :, :)), ', P_S(symmetric) =', psym, ', P_P, P_D =', &
    sum(pls(1, :, :)), sum(pls(2, :, :))
  write (*, '(a,2f12.8,a,f12.8,a,2f10.6)') '   r_p, r_n =', rp, rn, ' fm (exact sqrt(beta) =', sqrt(beta), '), 3<Pi_p>, 3<Pi_n> for 3He:', zp, zn

contains

  !> psi(k_a mu_a, k_b mu_b, k_c mu_c) from the analytic component; comp(istate(m_a m_b m_c), istate(tau_a ...)).
  subroutine exact3d(ka, kb, kc, twoMv, twoMTv, comp)
    real(dp), intent(in) :: ka(3), kb(3), kc(3)
    integer, intent(in) :: twoMv, twoMTv
    complex(dp), intent(out) :: comp(8, 8)
    real(dp) :: vp(3), vq(3), pp, qq, val, fi
    complex(dp), allocatable :: yp(:, :), yq(:, :), sf(:, :)
    integer :: lx, kk, aa, iMv, ta, tb, tc
    comp = (0.0_dp, 0.0_dp)
    vp = 0.5_dp * (ka - kb); vq = (2.0_dp * kc - ka - kb) / 3.0_dp
    pp = sqrt(sum(vp**2)); qq = sqrt(sum(vq**2))
    lx = max(sset%lmax, sset%lammax)
    allocate (yp(0:lx, -lx:lx), yq(0:lx, -lx:lx), sf(16, sset%nss))
    call ytable(lx, vp, yp); call ytable(lx, vq, yq)
    call spin_space(sset, lx, yp, yq, sf)
    iMv = (3 - twoMv) / 2
    do kk = 1, sset%nch
      aa = sset%ch_ss(kk)
      val = cc(kk) * pp**sset%l(aa) * qq**sset%lam(aa) * exp(-beta * (pp**2 + 0.75_dp * qq**2))
      do tc = 1, -1, -2
        do tb = 1, -1, -2
          do ta = 1, -1, -2
            fi = iso_fun(sset%t(aa), sset%ch_twoT(kk), twoMTv, ta, tb, tc)
            if (fi == 0.0_dp) cycle
            comp(:, istate(ta, tb, tc)) = comp(:, istate(ta, tb, tc)) + val * fi * sf(1 + 8 * (iMv - 1):8 * iMv, aa)
          end do
        end do
      end do
    end do
  end subroutine exact3d
end program test_perm
