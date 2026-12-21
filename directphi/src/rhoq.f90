!> Density of the active cluster (n nucleons, any n) at momentum transfer q, from Phi_n of module phiamp, for operators
!> of any rank, as q-independent moments.
!>
!> The operator given to the cluster carries exp(i q.(R_a - R)), R_a - R = ((A-n)/A) rho, rho = R_a - R_s (cluster
!> relative to the spectators).  It acts on the oscillator state (n_r l_r) of rho only.  Reduced densities, with the
!> conventions of ../../hobasis/src/rdens.f90 (the pair of that module -> cluster state a):
!>
!>   R^{K L k}_{T_s}(a', a; q) = sum Phi'(a') Phi(a) (-1)^(J_s+G+J+k) (2J+1) {G' J J_s; J G k} G'^ k^ G^
!>        {J_a' J_a K; l_r' l_r L; G' G k} K^ <l_r'||Y_L||l_r> (-1)^((l_r-l_r'-L)/2) (-1)^(n_r+n_r')
!>        int R_{n_r' l_r'}(x) j_L(s x) R_{n_r l_r}(x) x^2 dx,        s = q b sqrt((A-n)/(n A)),
!>
!> summed over the spectator states s (equal on both sides), n_r, l_r, G; Phi in the coupling order [J_s, (J_a l_r) G]
!> (the amplitudes of phiamp, coupled (l_r J_a) G, are multiplied by (-1)^(l_r+J_a-G)).  The radial integral is exactly
!>   exp(-Y) s^L sum_p d_p Y^p,  Y = s^2/4,  p <= (N_r + N_r' - L)/2,
!> so  R^{K L k}(q) = exp(-Y) s^L sum_p Y^p C_p  with q-independent matrices C_p (this module).
!>
!> Entry of the density (primed: outgoing; a = state of the n nucleons with J_a, M_a; isospin of the spectators fixed):
!>   rho^{M'M}(a' M_a' MT_a', a M_a MT_a; q) = sum_{K L k} (-1)^(J_a-M_a) <J_a' M_a' J_a -M_a|K kappa> 4 pi (-1)^L
!>        sum_mu conj(Y_L mu(qhat)) <K kappa L mu|k nu> (-1)^(J-M') (J k J; -M' nu M)
!>        sum_{T_s} <T_s MT-MT_a' T_a' MT_a'|T MT> <T_s MT-MT_a T_a MT_a|T MT> R^{K L k}_{T_s}(a', a; q)
!> (MT_a' = MT_a: the spectators are unchanged).  At q = 0: sum_{T_s} R^{000}_{T_s}(a', a) = J^/(J_a^ sqrt(4 pi)) rho(a', a)
!> summed over MT_a; the scalar form factor <exp(i q.(R_a - R))> = sqrt(4 pi) sum_a (J_a^/J^) sum_{T_s} R^{000}_{T_s}(a, a).
module rhoq
  use kinds, only: int32, dp, i8, pi
  use ho_lib, only: tri, cgc, sixj, ninej, phase
  use jtower, only: tower
  use phiamp, only: phiset
  use sysutil, only: part_name, rename_file
  use omp_lib, only: omp_get_wtime
  implicit none
  private
  public :: rqblk, rqset, rhoq_moments, rhoq_eval, rhoq_write, rhoq_ff, radpoly

  !> One block R^{K L k}_{T_s}: channels cb (a', outgoing) and ck (a) of level n, ranks K, L, kk = k, twoTs = 2 T_s of
  !> the spectators, np moments C_p
  type rqblk
    integer :: cb = 0, ck = 0, K = 0, L = 0, kk = 0, twoTs = 0, np = 0
    real(dp), allocatable :: c(:, :, :)        !< (d of channel cb, d of channel ck, 0:np-1)
  end type rqblk

  !> Radial polynomials d_p of radpoly for all (n1 l1, n0 l0, L) with 2 n + l <= ntot (rp_make)
  type rptab
    integer, allocatable :: idx(:, :, :, :, :)  !< (n1, l1, n0, l0, L) -> column of d
    integer, allocatable :: np(:)   !< (column) number of the d_p
    real(dp), allocatable :: d(:, :)            !< (0:ntot, column)
  end type rptab

  !> Density of the n active nucleons of a nucleus of A nucleons with 2J = twoJ, as nb blocks
  type rqset
    integer :: n = 0, A = 0, twoJ = 0, nb = 0
    real(dp) :: scale = 0.0_dp                 !< s = q * scale
    type(rqblk), allocatable :: b(:)
  end type rqset
contains

  !> Radial integral of the density at q as a polynomial, for (n, l) = (n0, l0) and L = lm:
  !> d(0:np-1): (-1)^(n1+n) int R_{n1 l1} j_L(s x) R_{n l} x^2 dx = exp(-s^2/4) s^L sum_p d_p (s^2/4)^p
  !> The d_p are sums of products of coefficients of Laguerre polynomials with alternating signs, which cancel by
  !> 2 (n1 + n) to 4 (n1 + n) bits: they are summed with real(qp) and are then accurate to the last digit of real(dp)
  !> up to n1 + n = 36 (the third nucleon of a transformed three-nucleon state with N <= 36, rho2_from3); summed with
  !> real(dp) the error is 2e-11 at n1 = n = 6 and 1e-4 at n1 = n = 12.  Beyond the reach of real(qp): error stop, or
  !> ok = .false. if ok is present (d is then not set).
  subroutine radpoly(n1, l1, n0, l0, lm, d, np, ok)
    integer, intent(in) :: n1, l1, n0, l0, lm
    real(dp), intent(out) :: d(0:)
    integer, intent(out) :: np
    logical, intent(out), optional :: ok
    integer, parameter :: qp = selected_real_kind(30)
    real(qp) :: c1(0:n1), c2(0:n0), cp(0:n1 + n0), f, w
    real(qp) :: cl(0:(l1 + l0 - lm) / 2 + n1 + n0), dq(0:(l1 + l0 - lm) / 2 + n1 + n0), da(0:(l1 + l0 - lm) / 2 + n1 + n0)
    integer :: i, m, p
    ! coefficients cp(m) of y^m, y = x^2, in the product of the two Laguerre polynomials
    call lagc(n1, l1 + 0.5_qp, c1); call lagc(n0, l0 + 0.5_qp, c2)
    cp = 0.0_qp
    do i = 0, n1
      cp(i:i + n0) = cp(i:i + n0) + c1(i) * c2
    end do
    ! normalisation of the two radial functions, and (-1)^(n1+n)
    f = sqrt(2.0_qp * exp(log_gamma(n1 + 1.0_qp) - log_gamma(n1 + l1 + 1.5_qp))) &
        * sqrt(2.0_qp * exp(log_gamma(n0 + 1.0_qp) - log_gamma(n0 + l0 + 1.5_qp))) * (1 - 2 * mod(n1 + n0, 2))
    np = (l1 + l0 - lm) / 2 + n1 + n0 + 1
    dq = 0.0_qp; da = 0.0_qp
    do m = 0, n1 + n0
      ! x^(l1 + l + 2 m) = x^(L + 2 p)
      p = (l1 + l0 + 2 * m - lm) / 2
      ! int x^(L + 2p + 2) exp(-x^2) j_L(s x) dx = sqrt(pi)/2^(L+2) p! s^L exp(-s^2/4) L_p^(L+1/2)(s^2/4)
      w = cp(m) * f * sqrt(acos(-1.0_qp)) / 2.0_qp**(lm + 2) * exp(log_gamma(p + 1.0_qp))
      call lagc(p, lm + 0.5_qp, cl(0:p))
      dq(0:p) = dq(0:p) + w * cl(0:p); da(0:p) = da(0:p) + abs(w * cl(0:p))
    end do
    ! rounding error of the sum for s^2/4 <= 1, where the densities are used
    if (present(ok)) ok = epsilon(1.0_qp) * sum(da) <= 1.0e-12_qp
    if (epsilon(1.0_qp) * sum(da) > 1.0e-12_qp) then
      if (present(ok)) return
      error stop 'radpoly: oscillator quanta too large for this sum'
    end if
    d(0:np - 1) = real(dq, dp)
  contains
    !> coefficients c(0:k) of the generalised Laguerre polynomial L_k^a(y) = sum_j (-1)^j binom(k + a, k - j) y^j / j!
    pure subroutine lagc(k, a, c)
      integer, intent(in) :: k
      real(qp), intent(in) :: a
      real(qp), intent(out) :: c(0:)
      integer :: j
      c(0) = 1.0_qp
      do j = 1, k
        c(0) = c(0) * (a + j) / j
      end do
      do j = 0, k - 1
        c(j + 1) = -c(j) * (k - j) / ((a + j + 1) * (j + 1))
      end do
    end subroutine lagc
  end subroutine radpoly

  !> Table of the radial polynomials of radpoly for all pairs of oscillator states with 2 n + l <= ntot, L <= lm.
  subroutine rp_make(ntot, lm, t)
    integer, intent(in) :: ntot, lm
    type(rptab), intent(out) :: t
    integer :: n1, l1, n0, l0, L, k, nk
    integer, allocatable :: kn1(:), kl1(:), kn0(:), kl0(:), kL(:)
    real(dp) :: d(0:64)
    allocate (t%idx(0:ntot / 2, 0:ntot, 0:ntot / 2, 0:ntot, 0:max(lm, 0))); t%idx = 0
    nk = 0
    ! k = 1: number of columns; k = 2: their labels
    do k = 1, 2
      nk = 0
      do n1 = 0, ntot / 2
        do l1 = 0, ntot - 2 * n1
          do n0 = 0, ntot / 2
            do l0 = 0, ntot - 2 * n0
              do L = abs(l1 - l0), min(l1 + l0, lm), 2
                nk = nk + 1
                if (k == 2) then
                  t%idx(n1, l1, n0, l0, L) = nk; kn1(nk) = n1; kl1(nk) = l1
                  kn0(nk) = n0; kl0(nk) = l0; kL(nk) = L
                end if
              end do
            end do
          end do
        end do
      end do
      if (k == 1) allocate (kn1(nk), kl1(nk), kn0(nk), kl0(nk), kL(nk), t%np(nk), t%d(0:ntot, nk))
    end do
    t%d = 0.0_dp
    !$omp parallel do schedule(dynamic, 16) private(d)
    do k = 1, nk
      call radpoly(kn1(k), kl1(k), kn0(k), kl0(k), kL(k), d, t%np(k))
      t%d(0:t%np(k) - 1, k) = d(0:t%np(k) - 1)
    end do
    !$omp end parallel do
  end subroutine rp_make

  !> Moments C_p of R^{K L k}_{T_s} for multipoles L <= lmaxq, from the amplitudes ps = Phi_n of a nucleus of spin
  !> twoJ/2.  b: oscillator length (fm).  rq: the blocks that are not zero, each without trailing zero moments.
  subroutine rhoq_moments(tw, twoJ, ps, b, lmaxq, rq)
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoJ, lmaxq
    type(phiset), intent(in) :: ps
    real(dp), intent(in) :: b
    type(rqset), intent(out) :: rq
    integer :: na, ms, nch, i0, i1, s1, s2, nb, ib, L, K, kk, np, nrp, lrp, twoGp, cap, nr, lr, twoG, ca, ob, ok
    integer :: twoJs, twoJap, twoJa, twoTs, its, ntsmax, kmax, ip
    integer(i8) :: nel
    integer :: nseg, iseg, js
    real(dp) :: t0, t1, t2
    integer, allocatable :: g0(:), g1(:), perm(:), seg(:)
    integer(i8), allocatable :: rkey(:)
    integer, allocatable :: idx(:, :, :, :, :, :), npx(:)
    real(dp), allocatable :: pr(:, :)
    real(dp) :: ry, c1, c2, f
    type(rptab) :: rpt
    integer :: gmax, stamp, npool, ie, ir, lastk, nu, js0, js1, nul, ncx, dap, iu
    integer, allocatable :: kst(:, :, :), k0(:, :, :), kn(:, :, :), pL(:), pkk(:), pK(:), uid(:), slot(:), ulist(:)
    real(dp), allocatable :: pf(:), x(:, :, :, :), ct(:, :, :)
    na = ps%n; ms = tw%amax - na; nch = tw%lev(na)%nch
    rq%n = na; rq%A = tw%amax; rq%twoJ = twoJ
    rq%scale = b * sqrt(real(tw%amax - na, dp) / (real(na, dp) * tw%amax))
    ! limits of the labels: K <= J_a' + J_a <= kmax, 2 T_s <= ntsmax
    kmax = 0
    do ca = 1, nch
      kmax = max(kmax, tw%lev(na)%c(ca)%twoJ)
    end do
    ntsmax = 0
    do ca = 1, tw%lev(ms)%nch
      ntsmax = max(ntsmax, tw%lev(ms)%c(ca)%twoT)
    end do
    allocate (npx(0))
    allocate (idx(nch, nch, 0:kmax, 0:lmaxq, 0:twoJ, 0:ntsmax)); idx = 0
    t0 = omp_get_wtime()
    ! pass 1 (serial): blocks allowed by the triangle rules (blocks that stay zero are removed at the end)
    nb = 0
    i0 = 1
    do while (i0 <= ps%ns)
      ! i0 .. i1: the sectors with the same spectator state (cs, N_s), which the operator does not change
      i1 = i0
      do while (i1 < ps%ns)
        if (any(ps%lab(1:2, i1 + 1) /= ps%lab(1:2, i0))) exit
        i1 = i1 + 1
      end do
      twoJs = tw%lev(ms)%c(ps%lab(1, i0))%twoJ; twoTs = tw%lev(ms)%c(ps%lab(1, i0))%twoT; its = twoTs
      do s1 = i0, i1
        nrp = ps%lab(3, s1); lrp = ps%lab(4, s1); twoGp = ps%lab(5, s1); cap = ps%lab(6, s1)
        twoJap = tw%lev(na)%c(cap)%twoJ
        do s2 = i0, i1
          nr = ps%lab(3, s2); lr = ps%lab(4, s2); twoG = ps%lab(5, s2); ca = ps%lab(6, s2)
          twoJa = tw%lev(na)%c(ca)%twoJ
          ! l_r' + l_r + L even; triangles (G' G k), (J J k), (J_a' J_a K), (K L k)
          do L = abs(lrp - lr), min(lrp + lr, lmaxq), 2
            do kk = 0, twoJ
              if (.not. tri(twoGp, twoG, 2 * kk)) cycle
              do K = abs(twoJap - twoJa) / 2, (twoJap + twoJa) / 2
                if (.not. tri(2 * K, 2 * L, 2 * kk)) cycle
                if (idx(cap, ca, K, L, kk, its) == 0) then
                  nb = nb + 1; idx(cap, ca, K, L, kk, its) = nb
                  if (nb > size(npx)) npx = [npx, [(0, ip = 1, max(64, nb))]]
                end if
                ib = idx(cap, ca, K, L, kk, its)
                ! degree of the polynomial in Y: (l_r' + l_r - L)/2 + n_r' + n_r
                npx(ib) = max(npx(ib), (lrp + lr - L) / 2 + nrp + nr + 1)
              end do
            end do
          end do
        end do
      end do
      i0 = i1 + 1
    end do
    rq%nb = nb; allocate (rq%b(nb))
    ! labels of the blocks; each block has the largest number of moments of its pairs of sectors, set to zero
    do cap = 1, nch
      do ca = 1, nch
        do K = 0, kmax
          do L = 0, lmaxq
            do kk = 0, twoJ
              do its = 0, ntsmax
                ib = idx(cap, ca, K, L, kk, its)
                if (ib == 0) cycle
                rq%b(ib)%cb = cap; rq%b(ib)%ck = ca; rq%b(ib)%K = K
                rq%b(ib)%L = L; rq%b(ib)%kk = kk; rq%b(ib)%twoTs = its
                rq%b(ib)%np = npx(ib)
                allocate (rq%b(ib)%c(tw%lev(na)%c(cap)%d, tw%lev(na)%c(ca)%d, 0:npx(ib) - 1)); rq%b(ib)%c = 0.0_dp
              end do
            end do
          end do
        end do
      end do
    end do
    t1 = omp_get_wtime()
    ! pass 2 (parallel): every row range (channel, quanta of a') is written by the sectors with these labels only.
    ! The factor of a pair of sectors is c1(G', G, J_s, k) c2(J_a', J_a, K, l_r', l_r, L, G', G, k) ry(l_r', L, l_r) d_p.
    ! Only c1 depends on the spectators, so the sum over them is taken first: for one outgoing label
    ! u' = (n_r', l_r', G', a') and every incoming label u = (n_r, l_r, G, a),
    !   X_k,T_s(u', u) = sum over the spectator blocks (J_s, T_s, N_s) holding both of c1 Phi(u', s) Phi(u, s)^T,
    ! and the moments follow from X with c2 ry d_p, once for every (u', u) and not for every spectator block.
    ! c2 ry does not depend on n_r', n_r or the quanta of a: the outgoing labels of one row range are taken in the
    ! order of (l_r', G', n_r'), and the list of (L, k, K, c2 ry) is made once for every (l_r, G, J_a) while (l_r', G')
    ! stays the same (stamp).  The radial polynomials d_p come from a table made once (rp_make).
    allocate (g0(ps%ns), g1(ps%ns), perm(ps%ns), rkey(ps%ns), uid(ps%ns))
    i0 = 1
    do while (i0 <= ps%ns)
      i1 = i0
      do while (i1 < ps%ns)
        if (any(ps%lab(1:2, i1 + 1) /= ps%lab(1:2, i0))) exit
        i1 = i1 + 1
      end do
      g0(i0:i1) = i0; g1(i0:i1) = i1
      i0 = i1 + 1
    end do
    ! labels u = (n_r, l_r, G, channel, quanta of a) without the spectators: uid(sector), numbered in sorted order
    do s1 = 1, ps%ns
      rkey(s1) = (((int(ps%lab(3, s1), i8) * 64 + ps%lab(4, s1)) * 512 + ps%lab(5, s1)) * 4096 + ps%lab(6, s1)) * 64 &
                 + ps%lab(7, s1)
      perm(s1) = s1
    end do
    call sort_perm(rkey, perm)
    nu = 0
    do js = 1, ps%ns
      if (js == 1) then
        nu = 1
      else if (rkey(perm(js)) /= rkey(perm(js - 1))) then
        nu = nu + 1
      end if
      uid(perm(js)) = nu
    end do
    ! outgoing sectors ordered by (channel, quanta of a', l_r', G', n_r', label): row ranges, then labels u'
    do s1 = 1, ps%ns
      rkey(s1) = (((int(ps%lab(6, s1), i8) * 64 + ps%lab(7, s1)) * 64 + ps%lab(4, s1)) * 512 + ps%lab(5, s1)) * 64 &
                 + ps%lab(3, s1)
      perm(s1) = s1
    end do
    call sort_perm(rkey, perm)
    nseg = 0
    allocate (seg(ps%ns + 1))
    do s1 = 1, ps%ns
      if (s1 == 1) then
        nseg = 1; seg(1) = 1
      else if (rkey(perm(s1)) / (64 * 512 * 64) /= rkey(perm(s1 - 1)) / (64 * 512 * 64)) then
        nseg = nseg + 1; seg(nseg) = s1
      end if
    end do
    seg(nseg + 1) = ps%ns + 1
    call rp_make(tw%ntot, min(lmaxq, 2 * tw%ntot), rpt)
    gmax = maxval(ps%lab(5, :))
    ! shared: the moments rq%b.  A thread adds only to the rows of the row range iseg it works on, so that no two
    ! threads write to the same element
    !$omp parallel private(iseg, js, js0, js1, s1, s2, i0, i1, twoJs, its, nrp, lrp, twoGp, cap, twoJap, ob, nr, lr, twoG, ca, &
    !$omp   twoJa, ok, pr, L, ry, np, kk, c1, K, c2, ib, f, ip, kst, k0, kn, pL, pkk, pK, pf, stamp, npool, ie, ir, lastk, &
    !$omp   slot, ulist, nul, ncx, x, dap, iu)
    ! list of (L, k, K, c2 ry) for (l_r, 2G, 2J_a): entries k0 + 1 .. k0 + kn of pL, pkk, pK, pf, valid if kst = stamp
    allocate (kst(0:tw%ntot, 0:gmax, 0:kmax), k0(0:tw%ntot, 0:gmax, 0:kmax), kn(0:tw%ntot, 0:gmax, 0:kmax))
    allocate (pL(1024), pkk(1024), pK(1024), pf(1024), slot(nu), ulist(nu))
    kst = 0; stamp = 0; npool = 0
    lastk = -1; slot = 0
    !$omp do schedule(dynamic, 1)
    do iseg = 1, nseg
      js0 = seg(iseg)
      do while (js0 < seg(iseg + 1))
        ! the outgoing sectors js0 .. js1 have the same label u' (and differ in the spectator block)
        s1 = perm(js0); js1 = js0
        do while (js1 + 1 < seg(iseg + 1))
          if (uid(perm(js1 + 1)) /= uid(s1)) exit
          js1 = js1 + 1
        end do
        nrp = ps%lab(3, s1); lrp = ps%lab(4, s1); twoGp = ps%lab(5, s1); cap = ps%lab(6, s1)
        twoJap = tw%lev(na)%c(cap)%twoJ; ob = tw%lev(na)%c(cap)%off(ps%lab(7, s1)); dap = size(ps%s(s1)%m, 1)
        if (js0 == seg(iseg) .or. lrp * 512 + twoGp /= lastk) then
          stamp = stamp + 1; npool = 0; lastk = lrp * 512 + twoGp
        end if
        ! columns of X: the incoming labels of all spectator blocks of u'; slot(u): first column of u (0: none yet)
        nul = 0; ncx = 0
        do js = js0, js1
          s1 = perm(js)
          do s2 = g0(s1), g1(s1)
            iu = uid(s2)
            if (slot(iu) /= 0) cycle
            nul = nul + 1; ulist(nul) = s2; slot(iu) = ncx + 1; ncx = ncx + size(ps%s(s2)%m, 1)
          end do
        end do
        allocate (x(dap, ncx, 0:twoJ, 0:ntsmax)); x = 0.0_dp
        do js = js0, js1
          s1 = perm(js)
          twoJs = tw%lev(ms)%c(ps%lab(1, s1))%twoJ; its = tw%lev(ms)%c(ps%lab(1, s1))%twoT
          do s2 = g0(s1), g1(s1)
            twoG = ps%lab(5, s2); twoJa = tw%lev(na)%c(ps%lab(6, s2))%twoJ; lr = ps%lab(4, s2)
            if (.not. tri(2 * lr, twoJa, twoG)) cycle
            if (allocated(pr)) deallocate (pr)
            allocate (pr(dap, size(ps%s(s2)%m, 1)))
            pr = matmul(ps%s(s1)%m, transpose(ps%s(s2)%m))
            iu = slot(uid(s2))
            do kk = 0, twoJ
              if (.not. tri(twoGp, twoG, 2 * kk)) cycle
              c1 = phase((twoJs + twoG + twoJ + 2 * kk) / 2) * (twoJ + 1) * sixj(twoGp, twoJ, twoJs, twoJ, twoG, 2 * kk) &
                   * sqrt(real((twoGp + 1) * (2 * kk + 1) * (twoG + 1), dp))
              if (c1 == 0.0_dp) cycle
              x(:, iu:iu + size(pr, 2) - 1, kk, its) = x(:, iu:iu + size(pr, 2) - 1, kk, its) + c1 * pr
            end do
          end do
        end do
        ! moments from X
        do iu = 1, nul
          s2 = ulist(iu)
          nr = ps%lab(3, s2); lr = ps%lab(4, s2); twoG = ps%lab(5, s2); ca = ps%lab(6, s2)
          twoJa = tw%lev(na)%c(ca)%twoJ; ok = tw%lev(na)%c(ca)%off(ps%lab(7, s2))
          if (kst(lr, twoG, twoJa) /= stamp) then
            kst(lr, twoG, twoJa) = stamp; k0(lr, twoG, twoJa) = npool
            do L = abs(lrp - lr), min(lrp + lr, lmaxq), 2
              ry = redy3(lrp, L, lr) * phase((lr - lrp - L) / 2)
              if (ry == 0.0_dp) cycle
              do kk = 0, twoJ
                if (.not. tri(twoGp, twoG, 2 * kk)) cycle
                do K = abs(twoJap - twoJa) / 2, (twoJap + twoJa) / 2
                  if (.not. tri(2 * K, 2 * L, 2 * kk)) cycle
                  c2 = ninej(twoJap, twoJa, 2 * K, 2 * lrp, 2 * lr, 2 * L, twoGp, twoG, 2 * kk) * sqrt(2.0_dp * K + 1.0_dp)
                  if (c2 == 0.0_dp) cycle
                  npool = npool + 1
                  if (npool > size(pf)) then
                    pL = [pL, pL]; pkk = [pkk, pkk]; pK = [pK, pK]; pf = [pf, pf]
                  end if
                  ! with the phase of the coupling order [J_s, (J_a l_r) G]
                  pL(npool) = L; pkk(npool) = kk; pK(npool) = K
                  pf(npool) = c2 * ry * phase((2 * lrp + twoJap - twoGp) / 2 + (2 * lr + twoJa - twoG) / 2)
                end do
              end do
            end do
            kn(lr, twoG, twoJa) = npool - k0(lr, twoG, twoJa)
          end if
          i0 = slot(uid(s2)); i1 = i0 + size(ps%s(s2)%m, 1) - 1
          do ie = k0(lr, twoG, twoJa) + 1, k0(lr, twoG, twoJa) + kn(lr, twoG, twoJa)
            L = pL(ie); kk = pkk(ie); ir = rpt%idx(nrp, lrp, nr, lr, L); np = rpt%np(ir)
            do its = 0, ntsmax
              if (.not. any(x(:, i0:i1, kk, its) /= 0.0_dp)) cycle
              ib = idx(cap, ca, pK(ie), L, kk, its)
              do ip = 0, np - 1
                if (rpt%d(ip, ir) == 0.0_dp) cycle
                f = pf(ie) * rpt%d(ip, ir)
                rq%b(ib)%c(ob + 1:ob + dap, ok + 1:ok + i1 - i0 + 1, ip) = &
                  rq%b(ib)%c(ob + 1:ob + dap, ok + 1:ok + i1 - i0 + 1, ip) + f * x(:, i0:i1, kk, its)
              end do
            end do
          end do
        end do
        do iu = 1, nul
          slot(uid(ulist(iu))) = 0
        end do
        deallocate (x)
        js0 = js1 + 1
      end do
    end do
    !$omp end do
    deallocate (kst, k0, kn, pL, pkk, pK, pf, slot, ulist)
    !$omp end parallel
    t2 = omp_get_wtime()
    nel = 0
    do ib = 1, rq%nb
      nel = nel + size(rq%b(ib)%c, kind=i8)
    end do
    write (*, '(a,i2,a,i7,a,f9.3,a,a,f7.2,a,f7.2)') '    rho_', na, '(q): ', rq%nb, ' blocks (K, L, k, T_s), moments', &
      nel * 8.0_dp / 1.0e9_dp, ' GB', &
      '; seconds: blocks', t1 - t0, ', moments', t2 - t1
    ! trim trailing zero moments
    do ib = 1, rq%nb
      np = rq%b(ib)%np
      do while (np > 1)
        if (any(rq%b(ib)%c(:, :, np - 1) /= 0.0_dp)) exit
        np = np - 1
      end do
      if (np < rq%b(ib)%np) then
        ! through ct: an assignment to c itself would start its last index at 1
        allocate (ct(size(rq%b(ib)%c, 1), size(rq%b(ib)%c, 2), 0:np - 1))
        ct = rq%b(ib)%c(:, :, 0:np - 1)
        call move_alloc(ct, rq%b(ib)%c); rq%b(ib)%np = np
      end if
    end do
    ! remove the blocks that stayed zero; the moments are moved, not copied (they can fill half of the memory)
    nb = 0
    do ib = 1, rq%nb
      if (.not. any(rq%b(ib)%c /= 0.0_dp)) cycle
      nb = nb + 1
      if (nb < ib) call blk_move(rq%b(ib), rq%b(nb))
    end do
    if (nb < rq%nb) then
      block
        type(rqblk), allocatable :: keep(:)
        allocate (keep(nb))
        do ib = 1, nb
          call blk_move(rq%b(ib), keep(ib))
        end do
        call move_alloc(keep, rq%b)
      end block
    end if
    rq%nb = nb
  contains
    !> Moves a block (labels and coefficients) from one element of the list to another.
    subroutine blk_move(from, to)
      type(rqblk), intent(inout) :: from, to
      to%cb = from%cb; to%ck = from%ck; to%K = from%K; to%L = from%L
      to%kk = from%kk; to%twoTs = from%twoTs; to%np = from%np
      call move_alloc(from%c, to%c)
    end subroutine blk_move
    !> Reduced matrix element <lp||Y_lk||l0> = (-1)^lk sqrt((2 lp + 1)(2 lk + 1) / (4 pi)) <lp 0 lk 0|l0 0>.
    real(dp) function redy3(lp, lk, l0) result(y)
      integer, intent(in) :: lp, lk, l0
      y = phase(lk) * sqrt((2 * lp + 1) * (2 * lk + 1) / (4.0_dp * pi)) * cgc(2 * lp, 0, 2 * lk, 0, 2 * l0, 0)
    end function redy3
  end subroutine rhoq_moments

  !> Sorts perm so that key(perm) ascends (merge sort; equal keys keep their order).
  recursive subroutine sort_perm(key, perm)
    integer(i8), intent(in) :: key(:)
    integer, intent(inout) :: perm(:)
    integer, allocatable :: tmp(:)
    integer :: n, m, i, j, k
    n = size(perm)
    if (n <= 1) return
    m = n / 2
    call sort_perm(key, perm(1:m)); call sort_perm(key, perm(m + 1:n))
    allocate (tmp(n)); i = 1; j = m + 1; k = 0
    do while (i <= m .and. j <= n)
      k = k + 1
      if (key(perm(j)) < key(perm(i))) then
        tmp(k) = perm(j); j = j + 1
      else
        tmp(k) = perm(i); i = i + 1
      end if
    end do
    tmp(k + 1:k + m - i + 1) = perm(i:m); k = k + m - i + 1
    tmp(k + 1:k + n - j + 1) = perm(j:n)
    perm = tmp
  end subroutine sort_perm

  !> r(a', a) = R^{K L k}(q) of block ib = exp(-Y) s^L sum_p Y^p C_p at the momentum transfer q (fm^-1)
  subroutine rhoq_eval(rq, ib, q, r)
    type(rqset), intent(in) :: rq
    integer, intent(in) :: ib
    real(dp), intent(in) :: q
    real(dp), allocatable, intent(out) :: r(:, :)
    real(dp) :: s, y
    integer :: ip
    s = q * rq%scale; y = 0.25_dp * s * s
    associate (b => rq%b(ib))
      r = b%c(:, :, b%np - 1)
      do ip = b%np - 2, 0, -1
        r = r * y + b%c(:, :, ip)
      end do
      r = r * (exp(-y) * s**b%L)
    end associate
  end subroutine rhoq_eval

  !> Scalar form factor <exp(i q.(R_a - R))> at q (fm^-1), from the traces of the blocks K = L = k = 0
  real(dp) function rhoq_ff(tw, rq, q) result(f)
    type(tower), intent(in) :: tw
    type(rqset), intent(in) :: rq
    real(dp), intent(in) :: q
    real(dp), allocatable :: r(:, :)
    integer :: ib, i
    f = 0.0_dp
    do ib = 1, rq%nb
      associate (b => rq%b(ib))
        if (b%K /= 0 .or. b%L /= 0 .or. b%kk /= 0 .or. b%cb /= b%ck) cycle
        call rhoq_eval(rq, ib, q, r)
        do i = 1, size(r, 1)
          f = f + sqrt(4.0_dp * pi) * sqrt(real(tw%lev(rq%n)%c(b%cb)%twoJ + 1, dp) / (rq%twoJ + 1)) * r(i, i)
        end do
      end associate
    end do
  end function rhoq_ff

  !> Writes the moments rq to the file fn.  omega and e0 = E in MeV, b and scale in fm; twoMT: isospin projection of
  !> the nucleus.
  !> File: int32 27183, 1, A, n, twoJ, par, twoT, twoMT, ntot, nch, nb;  float64 omega, b, scale, E;
  !>       per channel of level n: int32 twoJ, par, twoT, d;
  !>       per block: int32 cb, ck, K, L, k, twoTs, np;  float64 C(d_cb, d_ck, np)   (C_p, p = 0 .. np-1)
  subroutine rhoq_write(fn, tw, rq, par, twoT, twoMT, omega, b, e0)
    character(*), intent(in) :: fn
    type(tower), intent(in) :: tw
    type(rqset), intent(in) :: rq
    integer, intent(in) :: par, twoT, twoMT
    real(dp), intent(in) :: omega, b, e0
    integer :: u, ic, ib
    open (newunit=u, file=part_name(fn), access='stream', form='unformatted', status='replace', action='write')
    write (u) int([27183, 1, rq%A, rq%n, rq%twoJ, par, twoT, twoMT, tw%ntot, tw%lev(rq%n)%nch, rq%nb], int32)
    write (u) omega, b, rq%scale, e0
    do ic = 1, tw%lev(rq%n)%nch
      write (u) int([tw%lev(rq%n)%c(ic)%twoJ, tw%lev(rq%n)%c(ic)%par, tw%lev(rq%n)%c(ic)%twoT, tw%lev(rq%n)%c(ic)%d], int32)
    end do
    do ib = 1, rq%nb
      associate (bb => rq%b(ib))
        write (u) int([bb%cb, bb%ck, bb%K, bb%L, bb%kk, bb%twoTs, bb%np], int32); write (u) bb%c
      end associate
    end do
    close (u)
    call rename_file(part_name(fn), fn)
  end subroutine rhoq_write
end module rhoq
