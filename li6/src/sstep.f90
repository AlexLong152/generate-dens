!> Successor chain Phi_1 -> Phi_2 -> ... in the oscillator cluster basis, and the density of the active cluster.
!>
!> Phi_n: amplitudes of the nucleus (A nucleons, J, T) in the basis
!>   | [s, (l_r J_a) G] J,  [T_s T_a] T >,
!> a: antisymmetric state of the n active nucleons (level n of the tower), s: antisymmetric state of the A - n
!> spectators (level A - n), (n_r l_r): oscillator state of the momentum of the active cluster in the c.m. frame,
!> dimensionless v = P_a b sqrt(A / (n (A - n))).  Phi_1 is the table B of level A times the wave function.
!>
!> Step n -> n + 1 (the operator of the paper: successor S, then one coupling):
!>   1. the spectator state is expanded with its table of fractional parentage, s = [s' x y], y: nucleon with the
!>      momentum u (dimensionless) relative to s';
!>   2. recoupling [(J_s' j_y) J_s, G] J -> [J_s', (j_y G) G'] J and [(l_u 1/2) j_y, (l_v J_a) G] G' ->
!>      [(l_u l_v) Lambda, (1/2 J_a) Sigma] G';
!>   3. rotation of the two momenta, (w, z) = R(beta) (u, v), cos(beta) = sqrt(n (A-n-1) / ((n+1) (A-n))),
!>      sin(beta) = sqrt(A / ((n+1) (A-n))): w is the momentum of y in the c.m. frame of a + y, z the momentum of
!>      a + y in the c.m. frame;
!>   4. recoupling to [l_z, (J_a (l_w 1/2) j_w) J_a'] G', isospin [(T_s' 1/2) T_s, T_a] T -> [T_s', (T_a 1/2) T_a'] T;
!>   5. projection of [a x y] on the antisymmetric states of n + 1 nucleons with the table of level n + 1.
!> The norm is conserved exactly, because the nucleus is antisymmetric: phi_norm is the test of a step.
!>
!> Density of the active cluster for operators that are scalars under rotations, at zero momentum transfer:
!>   <Psi J M T MT| O |Psi J M T MT> = sum_{a' a MT_a} rho(a', a; MT_a) <a' J_a M_a MT_a| O |a J_a M_a MT_a>,
!>   rho(a', a; MT_a) = sum_{s l_r G} <T_s MT-MT_a T_a' MT_a|T MT> <T_s MT-MT_a T_a MT_a|T MT> Phi(a'; ..) Phi(a; ..),
!> for one cluster (trace over a and MT_a equal to 1).
module sstep
  use kinds
  use ho_lib
  use jtower
  use clusterop
  implicit none
  private
  public :: phiset, phi_first, phi_step, phi_norm, phi_count, rhoblk, rhoset, rho_from_phi, rho_iso, rho_expect
  integer, parameter :: i8 = selected_int_kind(18)

  type phiset
    integer :: n = 0, ns = 0
    integer, allocatable :: lab(:, :)        !< (7, ns): cs, N_s, n_r, l_r, 2G, ca, N_a  (sorted in this order)
    integer(i8), allocatable :: key(:)
    type(dmat), allocatable :: s(:)          !< m(states of a with N_a quanta, states of s with N_s quanta)
  end type phiset

  type rhoblk
    integer :: cb = 0, ck = 0, twoMTa = 0
    real(dp), allocatable :: m(:, :)         !< (d of channel cb, d of channel ck)
  end type rhoblk

  type rhoset
    integer :: n = 0, nb = 0
    type(rhoblk), allocatable :: b(:)
  end type rhoset
contains

  pure integer(i8) function pkey(cs, nsq, nr, lr, twog, ca, naq) result(k)
    integer, intent(in) :: cs, nsq, nr, lr, twog, ca, naq
    k = cs
    k = k * 64 + nsq; k = k * 64 + nr; k = k * 64 + lr; k = k * 512 + twog; k = k * 4096 + ca; k = k * 64 + naq
  end function pkey

  pure integer function phi_find(ps, cs, nsq, nr, lr, twog, ca, naq) result(i)
    type(phiset), intent(in) :: ps
    integer, intent(in) :: cs, nsq, nr, lr, twog, ca, naq
    integer(i8) :: k
    integer :: lo, hi, mid
    k = pkey(cs, nsq, nr, lr, twog, ca, naq)
    i = 0; lo = 1; hi = ps%ns
    do while (lo <= hi)
      mid = (lo + hi) / 2
      if (ps%key(mid) == k) then
        i = mid; return
      else if (ps%key(mid) < k) then
        lo = mid + 1
      else
        hi = mid - 1
      end if
    end do
  end function phi_find

  !> All sectors of Phi_n for the nucleus (twoJ, par, twoT), filled with zeros
  subroutine phi_alloc(tw, na, twoJ, par, twoT, ps)
    type(tower), intent(in) :: tw
    integer, intent(in) :: na, twoJ, par, twoT
    type(phiset), intent(out) :: ps
    integer :: ms, ntot, pass, k, cs, nsq, nr, lr, twog, ca, naq, ds, da
    ms = tw%amax - na; ntot = tw%ntot
    ps%n = na
    do pass = 1, 2
      k = 0
      do cs = 1, tw%lev(ms)%nch
        do nsq = 0, tw%lev(ms)%c(cs)%nmax
          ds = chan_dimn(tw%lev(ms)%c(cs), nsq)
          if (ds == 0) cycle
          do nr = 0, (ntot - nsq) / 2
            do lr = 0, ntot - nsq - 2 * nr
              do twog = abs(tw%lev(ms)%c(cs)%twoJ - twoJ), tw%lev(ms)%c(cs)%twoJ + twoJ, 2
                do ca = 1, tw%lev(na)%nch
                  if (.not. tri(2 * lr, tw%lev(na)%c(ca)%twoJ, twog)) cycle
                  if (.not. tri(tw%lev(ms)%c(cs)%twoT, tw%lev(na)%c(ca)%twoT, twoT)) cycle
                  do naq = 0, min(ntot - nsq - 2 * nr - lr, tw%lev(na)%c(ca)%nmax)
                    if (mod(naq + nsq + lr, 2) /= par) cycle
                    da = chan_dimn(tw%lev(na)%c(ca), naq)
                    if (da == 0) cycle
                    k = k + 1
                    if (pass == 2) then
                      ps%lab(:, k) = [cs, nsq, nr, lr, twog, ca, naq]
                      ps%key(k) = pkey(cs, nsq, nr, lr, twog, ca, naq)
                      allocate (ps%s(k)%m(da, ds)); ps%s(k)%m = 0.0_dp
                    end if
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      if (pass == 1) then
        ps%ns = k
        allocate (ps%lab(7, k), ps%key(k), ps%s(k))
      end if
    end do
    do k = 2, ps%ns
      if (ps%key(k) <= ps%key(k - 1)) stop 'phi_alloc: keys not sorted'
    end do
  end subroutine phi_alloc

  real(dp) function phi_norm(ps) result(x)
    type(phiset), intent(in) :: ps
    integer :: k
    x = 0.0_dp
    do k = 1, ps%ns
      x = x + sum(ps%s(k)%m**2)
    end do
  end function phi_norm

  !> Number of amplitudes, and of those that are not zero
  subroutine phi_count(ps, ntot, nnz)
    type(phiset), intent(in) :: ps
    integer(i8), intent(out) :: ntot, nnz
    integer :: k
    ntot = 0; nnz = 0
    do k = 1, ps%ns
      ntot = ntot + size(ps%s(k)%m); nnz = nnz + count(abs(ps%s(k)%m) > 1.0e-14_dp)
    end do
  end subroutine phi_count

  !> Phi_1 from the wave function cvec in the channel (twoJ, par, twoT) of level A
  subroutine phi_first(tw, twoJ, par, twoT, cvec, ps)
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoJ, par, twoT
    real(dp), intent(in) :: cvec(:)
    type(phiset), intent(out) :: ps
    real(dp), allocatable :: v(:)
    integer :: ic, nq, g, is
    call phi_alloc(tw, 1, twoJ, par, twoT, ps)
    ic = tw%lev(tw%amax)%idx(twoJ, par, twoT)
    if (ic == 0) stop 'phi_first: channel not in the tower'
    associate (c => tw%lev(tw%amax)%c(ic))
      if (size(cvec) /= c%d) stop 'phi_first: dimension of the wave function'
      do nq = c%par, c%nmax, 2
        if (c%b(nq)%ncol == 0) cycle
        allocate (v(c%b(nq)%nrow))
        v = matmul(c%b(nq)%B, cvec(c%off(nq) + 1:c%off(nq + 1)))
        do g = 1, c%b(nq)%ngrp
          is = phi_find(ps, c%b(nq)%gcp(g), nq - 2 * c%b(nq)%gn(g) - c%b(nq)%gl(g), c%b(nq)%gn(g), c%b(nq)%gl(g), c%b(nq)%gj(g), 1, 0)
          if (is == 0) stop 'phi_first: sector not found'
          ps%s(is)%m(1, :) = v(c%b(nq)%goff(g) + 1:c%b(nq)%goff(g) + c%b(nq)%gdim(g))
        end do
        deallocate (v)
      end do
    end associate
  end subroutine phi_first

  !> Phi_n -> Phi_(n+1)
  subroutine phi_step(tw, twoJ, par, twoT, pin, pout)
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoJ, par, twoT
    type(phiset), intent(in) :: pin
    type(phiset), intent(out) :: pout
    type(rotset) :: rs
    integer :: na, ma, msp, nfr, ifr, csp, nsp
    integer, allocatable :: frc(:), frn(:)
    real(dp) :: beta
    na = pin%n; ma = tw%amax; msp = ma - na - 1
    if (msp < 1) stop 'phi_step: no spectator would be left'
    call phi_alloc(tw, na + 1, twoJ, par, twoT, pout)
    beta = atan2(sqrt(real(ma, dp)), sqrt(real(na * (ma - na - 1), dp)))
    call rot_make(rs, -beta, tw%ntot, .false.)
    nfr = 0
    do csp = 1, tw%lev(msp)%nch
      nfr = nfr + tw%lev(msp)%c(csp)%nmax + 1
    end do
    allocate (frc(nfr), frn(nfr)); nfr = 0
    do csp = 1, tw%lev(msp)%nch
      do nsp = 0, tw%lev(msp)%c(csp)%nmax
        if (chan_dimn(tw%lev(msp)%c(csp), nsp) == 0) cycle
        nfr = nfr + 1; frc(nfr) = csp; frn(nfr) = nsp
      end do
    end do
    ! the sectors of pout with different (s' channel, N_s') are disjoint
    !$omp parallel do schedule(dynamic, 1)
    do ifr = 1, nfr
      call step_frames(tw, twoJ, par, twoT, pin, pout, rs, frc(ifr), frn(ifr))
    end do
    !$omp end parallel do
  end subroutine phi_step

  subroutine step_frames(tw, twoJ, par, twoT, pin, pout, rs, csp, nsp)
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoJ, par, twoT, csp, nsp
    type(phiset), intent(in) :: pin
    type(phiset), intent(inout) :: pout
    type(rotset), intent(in) :: rs
    integer :: na, ma, ms, msp, ntot, twoJsp, twoTsp, dsp, ca, naq, da, nqa, eq, gp2, twoJa, twoTa
    integer :: pass, nk, nkp, cs, nsq, g, nu, lu, jy, ev, lv, nv, twog, is, cap, napq, nw, lw, jw, ez, lz, nz, io
    integer :: k, kp, lam, isg, twosg, m, mm, twoJs, twoJap, twoTs, twoTap
    integer, allocatable :: ki(:, :), pi_(:, :), posk(:, :), posp(:, :)
    real(dp), allocatable :: c1(:), c2(:, :), c4(:, :), km(:, :), xx(:, :, :), yy(:, :)
    real(dp) :: v, f, fiso
    na = pin%n; ma = tw%amax; ms = ma - na; msp = ms - 1; ntot = tw%ntot
    twoJsp = tw%lev(msp)%c(csp)%twoJ; twoTsp = tw%lev(msp)%c(csp)%twoT
    dsp = chan_dimn(tw%lev(msp)%c(csp), nsp)
    if (dsp == 0) return
    do ca = 1, tw%lev(na)%nch
      twoJa = tw%lev(na)%c(ca)%twoJ; twoTa = tw%lev(na)%c(ca)%twoT
      do naq = 0, tw%lev(na)%c(ca)%nmax
        da = chan_dimn(tw%lev(na)%c(ca), naq)
        if (da == 0) cycle
        do nqa = par, ntot, 2
          eq = nqa - naq - nsp
          if (eq < 0) cycle
          do gp2 = abs(twoJsp - twoJ), twoJsp + twoJ, 2
            ! ---- incoming: spectator channel cs, its group (s', n_u l_u j_y), relative motion (n_v l_v), G
            do pass = 1, 2
              nk = 0
              do cs = 1, tw%lev(ms)%nch
                if (.not. tri(twoTsp, 1, tw%lev(ms)%c(cs)%twoT)) cycle
                if (.not. tri(tw%lev(ms)%c(cs)%twoT, twoTa, twoT)) cycle
                do nsq = nsp, min(nsp + eq, tw%lev(ms)%c(cs)%nmax)
                  if (chan_dimn(tw%lev(ms)%c(cs), nsq) == 0) cycle
                  associate (bs => tw%lev(ms)%c(cs)%b(nsq))
                    do g = 1, bs%ngrp
                      if (bs%gcp(g) /= csp) cycle
                      nu = bs%gn(g); lu = bs%gl(g); jy = bs%gj(g)
                      if (nsq - 2 * nu - lu /= nsp) cycle
                      ev = eq - 2 * nu - lu
                      do lv = mod(ev, 2), ev, 2
                        nv = (ev - lv) / 2
                        do twog = abs(2 * lv - twoJa), 2 * lv + twoJa, 2
                          if (.not. tri(jy, twog, gp2)) cycle
                          if (.not. tri(tw%lev(ms)%c(cs)%twoJ, twog, twoJ)) cycle
                          is = phi_find(pin, cs, nsq, nv, lv, twog, ca, naq)
                          if (is == 0) cycle
                          if (all(pin%s(is)%m == 0.0_dp)) cycle
                          nk = nk + 1
                          if (pass == 2) ki(:, nk) = [is, cs, nsq, g, nu, lu, jy, nv, lv, twog]
                        end do
                      end do
                    end do
                  end associate
                end do
              end do
              if (pass == 1) then
                if (allocated(ki)) deallocate (ki)
                allocate (ki(10, nk))
              end if
            end do
            if (nk == 0) cycle
            ! ---- outgoing: active channel ca', its group (a, n_w l_w j_w), relative motion (n_z l_z)
            do pass = 1, 2
              nkp = 0
              do cap = 1, tw%lev(na + 1)%nch
                if (.not. tri(twoTa, 1, tw%lev(na + 1)%c(cap)%twoT)) cycle
                if (.not. tri(twoTsp, tw%lev(na + 1)%c(cap)%twoT, twoT)) cycle
                do napq = naq, min(naq + eq, tw%lev(na + 1)%c(cap)%nmax)
                  if (chan_dimn(tw%lev(na + 1)%c(cap), napq) == 0) cycle
                  associate (ba => tw%lev(na + 1)%c(cap)%b(napq))
                    do g = 1, ba%ngrp
                      if (ba%gcp(g) /= ca) cycle
                      nw = ba%gn(g); lw = ba%gl(g); jw = ba%gj(g)
                      if (napq - 2 * nw - lw /= naq) cycle
                      ez = eq - 2 * nw - lw
                      do lz = mod(ez, 2), ez, 2
                        nz = (ez - lz) / 2
                        if (.not. tri(2 * lz, tw%lev(na + 1)%c(cap)%twoJ, gp2)) cycle
                        io = phi_find(pout, csp, nsp, nz, lz, gp2, cap, napq)
                        if (io == 0) cycle
                        nkp = nkp + 1
                        if (pass == 2) pi_(:, nkp) = [io, cap, napq, g, nw, lw, jw, nz, lz]
                      end do
                    end do
                  end associate
                end do
              end do
              if (pass == 1) then
                if (allocated(pi_)) deallocate (pi_)
                allocate (pi_(9, nkp))
              end if
            end do
            if (nkp == 0) cycle
            ! ---- coefficients
            mm = 2 * (eq + 1)
            allocate (c1(nk), c2(mm, nk), c4(mm, nkp), posk(0:eq, nk), posp(0:eq, nkp), km(nkp, nk))
            c2 = 0.0_dp; c4 = 0.0_dp; posk = 0; posp = 0
            do k = 1, nk
              cs = ki(2, k); lu = ki(6, k); jy = ki(7, k); lv = ki(9, k); twog = ki(10, k)
              twoJs = tw%lev(ms)%c(cs)%twoJ
              c1(k) = phase((twoJsp + jy + twog + twoJ) / 2) * hat(twoJs) * hat(gp2) * w6(twoJsp, jy, twoJs, twog, twoJ, gp2)
              do lam = abs(lu - lv), min(lu + lv, eq)
                posk(lam, k) = rs%r(eq, lam)%idx(ki(5, k), lu, lv)
                if (posk(lam, k) == 0) stop 'phi_step: orbital state not found (in)'
                do isg = 0, 1
                  twosg = twoJa - 1 + 2 * isg
                  if (twosg < 0) cycle
                  if (.not. tri(2 * lam, twosg, gp2)) cycle
                  c2(2 * lam + isg + 1, k) = hat(jy) * hat(twog) * hat(2 * lam) * hat(twosg) &
                    * w9(2 * lu, 1, jy, 2 * lv, twoJa, twog, 2 * lam, twosg, gp2)
                end do
              end do
            end do
            do kp = 1, nkp
              cap = pi_(2, kp); lw = pi_(6, kp); jw = pi_(7, kp); lz = pi_(9, kp)
              twoJap = tw%lev(na + 1)%c(cap)%twoJ
              do lam = abs(lw - lz), min(lw + lz, eq)
                posp(lam, kp) = rs%r(eq, lam)%idx(pi_(5, kp), lw, lz)
                if (posp(lam, kp) == 0) stop 'phi_step: orbital state not found (out)'
                do isg = 0, 1
                  twosg = twoJa - 1 + 2 * isg
                  if (twosg < 0) cycle
                  if (.not. tri(2 * lam, twosg, gp2)) cycle
                  c4(2 * lam + isg + 1, kp) = phase((2 * lw - 2 * lam + twosg + gp2 + 1 + 2 * twoJa + jw) / 2) &
                    * hat(2 * lam) * hat(twoJap) * hat(twosg) * hat(jw) &
                    * w6(2 * lz, 2 * lw, 2 * lam, twosg, gp2, twoJap) * w6(2 * lw, 1, jw, twoJa, twoJap, twosg)
                end do
              end do
            end do
            do k = 1, nk
              twoTs = tw%lev(ms)%c(ki(2, k))%twoT
              do kp = 1, nkp
                twoTap = tw%lev(na + 1)%c(pi_(2, kp))%twoT
                fiso = phase((twoTsp + 2 + 2 * twoTa + twoT - twoTap) / 2) * hat(twoTs) * hat(twoTap) &
                       * w6(twoTsp, 1, twoTs, twoTa, twoT, twoTap)
                v = 0.0_dp
                if (fiso /= 0.0_dp) then
                  do lam = 0, eq
                    if (posk(lam, k) == 0 .or. posp(lam, kp) == 0) cycle
                    f = rs%r(eq, lam)%e(posp(lam, kp), posk(lam, k))
                    do isg = 0, 1
                      m = 2 * lam + isg + 1
                      v = v + c4(m, kp) * f * c2(m, k)
                    end do
                  end do
                end if
                km(kp, k) = v * fiso * c1(k)
              end do
            end do
            ! ---- contraction with the two tables of fractional parentage
            allocate (xx(da, dsp, nk), yy(da, dsp))
            do k = 1, nk
              associate (bs => tw%lev(ms)%c(ki(2, k))%b(ki(3, k)))
                xx(:, :, k) = matmul(pin%s(ki(1, k))%m, transpose(bs%B(bs%goff(ki(4, k)) + 1:bs%goff(ki(4, k)) + dsp, :)))
              end associate
            end do
            do kp = 1, nkp
              yy = 0.0_dp
              do k = 1, nk
                if (km(kp, k) /= 0.0_dp) yy = yy + km(kp, k) * xx(:, :, k)
              end do
              associate (ba => tw%lev(na + 1)%c(pi_(2, kp))%b(pi_(3, kp)))
                pout%s(pi_(1, kp))%m = pout%s(pi_(1, kp))%m &
                  + matmul(transpose(ba%B(ba%goff(pi_(4, kp)) + 1:ba%goff(pi_(4, kp)) + da, :)), yy)
              end associate
            end do
            deallocate (c1, c2, c4, posk, posp, km, xx, yy)
          end do
        end do
      end do
    end do
  end subroutine step_frames

  !> Scalar density of the active cluster at zero momentum transfer, for the isospin projection twoMT of the nucleus
  subroutine rho_from_phi(tw, twoT, twoMT, ps, rho)
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoT, twoMT
    type(phiset), intent(in) :: ps
    type(rhoset), intent(out) :: rho
    integer :: na, ms, nch, cb, ck, mta, i0, i1, s1, s2, twoTs, nb, ib, ob, ok, pass, imt
    integer, allocatable :: idx(:, :, :)
    real(dp), allocatable :: pr(:, :)
    real(dp) :: w
    na = ps%n; ms = tw%amax - na; nch = tw%lev(na)%nch
    rho%n = na
    allocate (idx(nch, nch, 0:na)); idx = 0
    do pass = 1, 2
      nb = 0
      do cb = 1, nch
        do ck = 1, nch
          if (tw%lev(na)%c(cb)%twoJ /= tw%lev(na)%c(ck)%twoJ .or. tw%lev(na)%c(cb)%par /= tw%lev(na)%c(ck)%par) cycle
          do mta = -min(tw%lev(na)%c(cb)%twoT, tw%lev(na)%c(ck)%twoT), min(tw%lev(na)%c(cb)%twoT, tw%lev(na)%c(ck)%twoT), 2
            nb = nb + 1
            if (pass == 2) then
              idx(cb, ck, (mta + na) / 2) = nb
              rho%b(nb)%cb = cb; rho%b(nb)%ck = ck; rho%b(nb)%twoMTa = mta
              allocate (rho%b(nb)%m(tw%lev(na)%c(cb)%d, tw%lev(na)%c(ck)%d)); rho%b(nb)%m = 0.0_dp
            end if
          end do
        end do
      end do
      if (pass == 1) then
        rho%nb = nb; allocate (rho%b(nb))
      end if
    end do
    i0 = 1
    do while (i0 <= ps%ns)
      i1 = i0
      do while (i1 < ps%ns)
        if (any(ps%lab(1:5, i1 + 1) /= ps%lab(1:5, i0))) exit
        i1 = i1 + 1
      end do
      twoTs = tw%lev(ms)%c(ps%lab(1, i0))%twoT
      do s1 = i0, i1
        cb = ps%lab(6, s1); ob = tw%lev(na)%c(cb)%off(ps%lab(7, s1))
        do s2 = i0, i1
          ck = ps%lab(6, s2); ok = tw%lev(na)%c(ck)%off(ps%lab(7, s2))
          if (tw%lev(na)%c(cb)%twoJ /= tw%lev(na)%c(ck)%twoJ .or. tw%lev(na)%c(cb)%par /= tw%lev(na)%c(ck)%par) cycle
          pr = matmul(ps%s(s1)%m, transpose(ps%s(s2)%m))
          do mta = -min(tw%lev(na)%c(cb)%twoT, tw%lev(na)%c(ck)%twoT), min(tw%lev(na)%c(cb)%twoT, tw%lev(na)%c(ck)%twoT), 2
            if (abs(twoMT - mta) > twoTs) cycle
            w = cgc(twoTs, twoMT - mta, tw%lev(na)%c(cb)%twoT, mta, twoT, twoMT) &
                * cgc(twoTs, twoMT - mta, tw%lev(na)%c(ck)%twoT, mta, twoT, twoMT)
            if (w == 0.0_dp) cycle
            imt = (mta + na) / 2
            ib = idx(cb, ck, imt)
            rho%b(ib)%m(ob + 1:ob + size(pr, 1), ok + 1:ok + size(pr, 2)) = &
              rho%b(ib)%m(ob + 1:ob + size(pr, 1), ok + 1:ok + size(pr, 2)) + w * pr
          end do
        end do
      end do
      i0 = i1 + 1
    end do
  end subroutine rho_from_phi

  !> Part of rho that is diagonal in the channel, summed over MT_a (what isoscalar operators see)
  subroutine rho_iso(tw, rho, r)
    type(tower), intent(in) :: tw
    type(rhoset), intent(in) :: rho
    type(opset), intent(out) :: r
    integer :: ib, ic
    r%n = rho%n
    allocate (r%c(tw%lev(rho%n)%nch))
    do ic = 1, tw%lev(rho%n)%nch
      allocate (r%c(ic)%m(tw%lev(rho%n)%c(ic)%d, tw%lev(rho%n)%c(ic)%d)); r%c(ic)%m = 0.0_dp
    end do
    do ib = 1, rho%nb
      if (rho%b(ib)%cb == rho%b(ib)%ck) r%c(rho%b(ib)%cb)%m = r%c(rho%b(ib)%cb)%m + rho%b(ib)%m
    end do
  end subroutine rho_iso

  !> sum of rho(a', a; MT_a) o(a', a) for an isoscalar operator given per channel
  real(dp) function rho_expect(rho, o) result(x)
    type(rhoset), intent(in) :: rho
    type(opset), intent(in) :: o
    integer :: ib
    x = 0.0_dp
    do ib = 1, rho%nb
      if (rho%b(ib)%cb == rho%b(ib)%ck) x = x + sum(rho%b(ib)%m * o%c(rho%b(ib)%cb)%m)
    end do
  end function rho_expect
end module sstep
