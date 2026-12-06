!> The space V of the amplitudes Phi_3 of a nucleus of A nucleons, the successor step S: Phi_3 -> Phi_4, its
!> transpose, and the three-nucleon cluster Hamiltonian h3 x 1 acting on the active triple.
!>
!> Copied from sstep.f90 (module sstep): the type phiset, pkey, phi_find, phi_alloc (public here) and the
!> body of step_frames.  Changes against sstep:
!>   - the step is split into units (spectator frame (s', N_s'), active block (a, N_a)), run in parallel, largest
!>     first; every thread adds into its own copy of the output vector;
!>   - the transpose S^T (same coefficients, contraction with the two tables in the opposite direction);
!>   - vectors of V and of the space W of Phi_4 are flat arrays; the input is unpacked into a phiset (vs_unpack).
!> The coefficients and the order of the operations are those of sstep, so S applied to the Phi_3 of the existing
!> chain gives its Phi_4.
module step3
  use kinds
  use ho_lib
  use jtower
  use clusterop, only: dmat, opset
  use fastla, only: la_threads
  use omp_lib
  implicit none
  private
  public :: ctx_cache, phiset, phi_alloc, phi_find, vspace, vs_make, vs_pack, vs_unpack, stepctx, ctx_make, s_apply, st_apply, &
            h_apply, i8
  integer, parameter :: i8 = selected_int_kind(18)

  interface
    subroutine scipy_dgemm_64(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      import :: dp, i8
      character :: ta, tb
      integer(i8) :: m, n, k, lda, ldb, ldc
      real(dp) :: alpha, beta, a(lda, *), b(ldb, *), c(ldc, *)
    end subroutine scipy_dgemm_64
  end interface

  type phiset
    integer :: n = 0, ns = 0
    integer, allocatable :: lab(:, :)        !< (7, ns): cs, N_s, n_r, l_r, 2G, ca, N_a  (sorted in this order)
    integer(i8), allocatable :: key(:)
    type(dmat), allocatable :: s(:)          !< m(states of a with N_a quanta, states of s with N_s quanta)
  end type phiset

  !> A phiset used as the layout of flat vectors: sector k is x(off(k)+1 : off(k+1)), column major (d_a, d_s)
  type vspace
    type(phiset) :: ps
    integer(i8) :: dim = 0
    integer(i8), allocatable :: off(:)
  end type vspace

  !> Coefficients of one unit of the step for one (N, G') of the coupled pair: incoming sectors of V
  !> (is, cs, N_s, group of the spectator table), outgoing sectors of W (io, ca', N_a', group of the level-4 table)
  type upiece
    integer :: nk = 0, nkp = 0
    integer, allocatable :: kin(:, :), kout(:, :)
    real(dp), allocatable :: km(:, :)
  end type upiece

  type ucache
    integer :: np = 0
    type(upiece), allocatable :: p(:)
  end type ucache

  type stepctx
    integer :: twoJ = 0, par = 0, twoT = 0
    type(rotset) :: rs
    type(vspace) :: v, w                     !< Phi_3 and Phi_4
    integer :: nfr = 0, nact = 0
    integer, allocatable :: frc(:), frn(:), acc(:), acn(:)   !< frames (s', N_s'), active blocks (a, N_a)
    integer :: nunit = 0
    integer, allocatable :: ufr(:), uac(:), uord(:)   !< units (frame, active block), order largest first
    logical :: cached = .false.
    type(ucache), allocatable :: uc(:)       !< (nunit) coefficients of the units (ctx_cache)
    integer, allocatable :: hgrp(:)          !< first sector of each group of V with equal (cs, N_s, n_r, l_r, G, ca)
  end type stepctx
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

  !> All sectors of Phi_n for the nucleus (twoJ, par, twoT), filled with zeros (as sstep)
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

  subroutine vs_make(tw, na, twoJ, par, twoT, vs)
    type(tower), intent(in) :: tw
    integer, intent(in) :: na, twoJ, par, twoT
    type(vspace), intent(out) :: vs
    integer :: k
    call phi_alloc(tw, na, twoJ, par, twoT, vs%ps)
    allocate (vs%off(vs%ps%ns + 1)); vs%off(1) = 0
    do k = 1, vs%ps%ns
      vs%off(k + 1) = vs%off(k) + size(vs%ps%s(k)%m, kind=i8)
    end do
    vs%dim = vs%off(vs%ps%ns + 1)
  end subroutine vs_make

  subroutine vs_unpack(vs, x)
    type(vspace), intent(inout) :: vs
    real(dp), intent(in) :: x(:)
    integer :: k
    !$omp parallel do schedule(static)
    do k = 1, vs%ps%ns
      vs%ps%s(k)%m = reshape(x(vs%off(k) + 1:vs%off(k + 1)), shape(vs%ps%s(k)%m))
    end do
    !$omp end parallel do
  end subroutine vs_unpack

  subroutine vs_pack(vs, x)
    type(vspace), intent(in) :: vs
    real(dp), intent(out) :: x(:)
    integer :: k
    !$omp parallel do schedule(static)
    do k = 1, vs%ps%ns
      x(vs%off(k) + 1:vs%off(k + 1)) = reshape(vs%ps%s(k)%m, [vs%off(k + 1) - vs%off(k)])
    end do
    !$omp end parallel do
  end subroutine vs_pack

  !> Spaces V (n = 3) and W (n = 4) and the work lists.  tw%amax must be A (the tower needs levels <= 4 only).
  subroutine ctx_make(tw, twoJ, par, twoT, cx, nfrom)
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoJ, par, twoT
    type(stepctx), intent(out) :: cx
    integer, intent(in), optional :: nfrom       !< the step is Phi_nfrom -> Phi_(nfrom+1); default 3 (h_apply needs 3)
    integer :: na, ma, msp, csp, nsp, ca, naq, k, ng
    real(dp) :: beta
    na = 3; if (present(nfrom)) na = nfrom
    ma = tw%amax; msp = ma - na - 1
    if (msp < 1) stop 'ctx_make: no spectator would be left'
    cx%twoJ = twoJ; cx%par = par; cx%twoT = twoT
    call vs_make(tw, na, twoJ, par, twoT, cx%v)
    call vs_make(tw, na + 1, twoJ, par, twoT, cx%w)
    beta = atan2(sqrt(real(ma, dp)), sqrt(real(na * (ma - na - 1), dp)))
    call rot_make(cx%rs, -beta, tw%ntot, .false.)
    k = 0
    do csp = 1, tw%lev(msp)%nch
      k = k + tw%lev(msp)%c(csp)%nmax + 1
    end do
    allocate (cx%frc(k), cx%frn(k)); k = 0
    do csp = 1, tw%lev(msp)%nch
      do nsp = 0, tw%lev(msp)%c(csp)%nmax
        if (chan_dimn(tw%lev(msp)%c(csp), nsp) == 0) cycle
        k = k + 1; cx%frc(k) = csp; cx%frn(k) = nsp
      end do
    end do
    cx%nfr = k
    k = 0
    do ca = 1, tw%lev(na)%nch
      k = k + tw%lev(na)%c(ca)%nmax + 1
    end do
    allocate (cx%acc(k), cx%acn(k)); k = 0
    do ca = 1, tw%lev(na)%nch
      do naq = 0, tw%lev(na)%c(ca)%nmax
        if (chan_dimn(tw%lev(na)%c(ca), naq) == 0) cycle
        k = k + 1; cx%acc(k) = ca; cx%acn(k) = naq
      end do
    end do
    cx%nact = k
    ! units (frame, active block) with work, ordered by an estimate of the cost (largest first)
    block
      integer :: ifr, ia, nu, eqm
      real(dp), allocatable :: cost(:)
      allocate (cx%ufr(cx%nfr * cx%nact), cx%uac(cx%nfr * cx%nact), cost(cx%nfr * cx%nact))
      nu = 0
      do ifr = 1, cx%nfr
        do ia = 1, cx%nact
          eqm = tw%ntot - cx%frn(ifr) - cx%acn(ia)
          if (eqm < 0) cycle
          nu = nu + 1; cx%ufr(nu) = ifr; cx%uac(nu) = ia
          cost(nu) = real(chan_dimn(tw%lev(msp)%c(cx%frc(ifr)), cx%frn(ifr)), dp) &
                     * chan_dimn(tw%lev(na)%c(cx%acc(ia)), cx%acn(ia)) * (eqm + 1.0_dp)**3
        end do
      end do
      cx%nunit = nu
      allocate (cx%uord(nu))
      call order_desc(cost(1:nu), cx%uord)
    end block
    ! groups of V sectors that differ only in N_a (h3 couples them)
    ng = 0
    allocate (cx%hgrp(cx%v%ps%ns + 1))
    do k = 1, cx%v%ps%ns
      if (k == 1) then
        ng = 1; cx%hgrp(1) = 1
      else if (any(cx%v%ps%lab(1:6, k) /= cx%v%ps%lab(1:6, k - 1))) then
        ng = ng + 1; cx%hgrp(ng) = k
      end if
    end do
    cx%hgrp(ng + 1) = cx%v%ps%ns + 1
    cx%hgrp = cx%hgrp(1:ng + 1)
  end subroutine ctx_make

  !> Indices that sort c in descending order (merge sort)
  subroutine order_desc(c, ord)
    real(dp), intent(in) :: c(:)
    integer, intent(out) :: ord(:)
    integer, allocatable :: tmp(:)
    integer :: n, w, lo, mid, hi, i, j, k
    n = size(c); ord = [(i, i = 1, n)]
    allocate (tmp(n))
    w = 1
    do while (w < n)
      lo = 1
      do while (lo <= n - w)
        mid = lo + w - 1; hi = min(lo + 2 * w - 1, n)
        i = lo; j = mid + 1; k = lo
        do while (i <= mid .and. j <= hi)
          if (c(ord(i)) >= c(ord(j))) then
            tmp(k) = ord(i); i = i + 1
          else
            tmp(k) = ord(j); j = j + 1
          end if
          k = k + 1
        end do
        do while (i <= mid)
          tmp(k) = ord(i); i = i + 1; k = k + 1
        end do
        do while (j <= hi)
          tmp(k) = ord(j); j = j + 1; k = k + 1
        end do
        ord(lo:hi) = tmp(lo:hi)
        lo = lo + 2 * w
      end do
      w = 2 * w
    end do
  end subroutine order_desc

  !> y = S x  (x in V, y in W).  All units (frame, active block) in parallel, largest first; every thread adds
  !> into its own copy of y.
  subroutine s_apply(tw, cx, x, y)
    type(tower), intent(in) :: tw
    type(stepctx), intent(inout) :: cx
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: y(:)
    real(dp), allocatable :: buf(:)
    type(ucache) :: dumc
    integer :: iu, j, nth
    nth = omp_get_max_threads(); call la_threads(1)
    call vs_unpack(cx%v, x)
    y = 0.0_dp
    !$omp parallel private(buf, iu, j, dumc)
    allocate (buf(cx%w%dim)); buf = 0.0_dp
    !$omp do schedule(dynamic, 1)
    do iu = 1, cx%nunit
      j = cx%uord(iu)
      if (cx%cached) then
        call unit_apply(tw, cx%uc(j), cx%frc(cx%ufr(j)), cx%frn(cx%ufr(j)), cx%acc(cx%uac(j)), cx%acn(cx%uac(j)), &
                        cx%v%ps, cx%w%ps, .false., buf, cx%w%off)
      else
        call step_unit(tw, cx%twoJ, cx%par, cx%twoT, cx%v%ps, cx%w%ps, cx%rs, cx%frc(cx%ufr(j)), cx%frn(cx%ufr(j)), &
                       cx%acc(cx%uac(j)), cx%acn(cx%uac(j)), .false., buf, cx%w%off, .false., dumc)
      end if
    end do
    !$omp end do
    !$omp critical (s_reduce)
    y = y + buf
    !$omp end critical (s_reduce)
    deallocate (buf)
    !$omp end parallel
    call la_threads(nth)
  end subroutine s_apply

  !> x = S^T y  (y in W, x in V)
  subroutine st_apply(tw, cx, y, x)
    type(tower), intent(in) :: tw
    type(stepctx), intent(inout) :: cx
    real(dp), intent(in) :: y(:)
    real(dp), intent(out) :: x(:)
    real(dp), allocatable :: buf(:)
    type(ucache) :: dumc
    integer :: iu, j, nth
    nth = omp_get_max_threads(); call la_threads(1)
    call vs_unpack(cx%w, y)
    x = 0.0_dp
    !$omp parallel private(buf, iu, j, dumc)
    allocate (buf(cx%v%dim)); buf = 0.0_dp
    !$omp do schedule(dynamic, 1)
    do iu = 1, cx%nunit
      j = cx%uord(iu)
      if (cx%cached) then
        call unit_apply(tw, cx%uc(j), cx%frc(cx%ufr(j)), cx%frn(cx%ufr(j)), cx%acc(cx%uac(j)), cx%acn(cx%uac(j)), &
                        cx%v%ps, cx%w%ps, .true., buf, cx%v%off)
      else
        call step_unit(tw, cx%twoJ, cx%par, cx%twoT, cx%v%ps, cx%w%ps, cx%rs, cx%frc(cx%ufr(j)), cx%frn(cx%ufr(j)), &
                       cx%acc(cx%uac(j)), cx%acn(cx%uac(j)), .true., buf, cx%v%off, .false., dumc)
      end if
    end do
    !$omp end do
    !$omp critical (st_reduce)
    x = x + buf
    !$omp end critical (st_reduce)
    deallocate (buf)
    !$omp end parallel
    call la_threads(nth)
  end subroutine st_apply

  !> Coefficients of all units, kept in cx%uc; afterwards s_apply and st_apply use them.  mbytes: their size.
  subroutine ctx_cache(tw, cx, mbytes)
    type(tower), intent(in) :: tw
    type(stepctx), intent(inout) :: cx
    real(dp), intent(out) :: mbytes
    real(dp) :: dum(1)
    integer :: iu, j, ip
    integer(i8) :: nb
    allocate (cx%uc(cx%nunit))
    !$omp parallel do schedule(dynamic, 1) private(j)
    do iu = 1, cx%nunit
      j = cx%uord(iu)
      call step_unit(tw, cx%twoJ, cx%par, cx%twoT, cx%v%ps, cx%w%ps, cx%rs, cx%frc(cx%ufr(j)), cx%frn(cx%ufr(j)), &
                     cx%acc(cx%uac(j)), cx%acn(cx%uac(j)), .false., dum, cx%w%off, .true., cx%uc(j))
    end do
    !$omp end parallel do
    nb = 0
    do j = 1, cx%nunit
      do ip = 1, cx%uc(j)%np
        nb = nb + 8_i8 * size(cx%uc(j)%p(ip)%km, kind=i8) + 4_i8 * (size(cx%uc(j)%p(ip)%kin, kind=i8) &
             + size(cx%uc(j)%p(ip)%kout, kind=i8))
      end do
    end do
    mbytes = nb / 1048576.0_dp
    cx%cached = .true.
  end subroutine ctx_cache

  !> Contraction of one unit with its stored coefficients
  subroutine unit_apply(tw, uc, csp, nsp, ca, naq, pin, pout, adj, buf, boff)
    type(tower), intent(in) :: tw
    type(ucache), intent(in) :: uc
    integer, intent(in) :: csp, nsp, ca, naq
    type(phiset), intent(in) :: pin, pout
    logical, intent(in) :: adj
    real(dp), intent(inout) :: buf(:)
    integer(i8), intent(in) :: boff(:)
    integer :: na, ms, msp, ip, k, kp, is, io, da, dsp, g0
    real(dp), allocatable :: xx(:, :, :), yy(:, :)
    na = pin%n; ms = tw%amax - na; msp = ms - 1
    dsp = chan_dimn(tw%lev(msp)%c(csp), nsp); da = chan_dimn(tw%lev(na)%c(ca), naq)
    allocate (yy(da, dsp))
    do ip = 1, uc%np
      associate (pc => uc%p(ip))
        if (.not. adj) then
          allocate (xx(da, dsp, pc%nk))
          do k = 1, pc%nk
            associate (bs => tw%lev(ms)%c(pc%kin(2, k))%b(pc%kin(3, k)))
              g0 = bs%goff(pc%kin(4, k))
              call bsel_right(bs, g0, dsp, pin%s(pc%kin(1, k))%m, xx(:, :, k))
            end associate
          end do
          do kp = 1, pc%nkp
            yy = 0.0_dp
            do k = 1, pc%nk
              if (pc%km(kp, k) /= 0.0_dp) yy = yy + pc%km(kp, k) * xx(:, :, k)
            end do
            io = pc%kout(1, kp)
            associate (ba => tw%lev(na + 1)%c(pc%kout(2, kp))%b(pc%kout(3, kp)))
              g0 = ba%goff(pc%kout(4, kp))
              buf(boff(io) + 1:boff(io + 1)) = buf(boff(io) + 1:boff(io + 1)) &
                + reshape(matmul(transpose(ba%B(g0 + 1:g0 + da, :)), yy), [boff(io + 1) - boff(io)])
            end associate
          end do
        else
          allocate (xx(da, dsp, pc%nkp))
          do kp = 1, pc%nkp
            associate (ba => tw%lev(na + 1)%c(pc%kout(2, kp))%b(pc%kout(3, kp)))
              g0 = ba%goff(pc%kout(4, kp))
              xx(:, :, kp) = matmul(ba%B(g0 + 1:g0 + da, :), pout%s(pc%kout(1, kp))%m)
            end associate
          end do
          do k = 1, pc%nk
            yy = 0.0_dp
            do kp = 1, pc%nkp
              if (pc%km(kp, k) /= 0.0_dp) yy = yy + pc%km(kp, k) * xx(:, :, kp)
            end do
            is = pc%kin(1, k)
            associate (bs => tw%lev(ms)%c(pc%kin(2, k))%b(pc%kin(3, k)))
              g0 = bs%goff(pc%kin(4, k))
              call add_spec(bs, g0, dsp, da, yy, buf, boff(is), boff(is + 1))
            end associate
          end do
        end if
        deallocate (xx)
      end associate
    end do
  end subroutine unit_apply

  !> Sector of the flat vector buf (boff0+1 .. boff1, column major (da, d_s)) plus yy B(g0+1 : g0+dsp, :) of the
  !> spectator table; for a product level (unit table) yy is added to the columns g0+1 .. g0+dsp.
  subroutine add_spec(bs, g0, dsp, da, yy, buf, boff0, boff1)
    type(jblock), intent(in) :: bs
    integer, intent(in) :: g0, dsp, da
    real(dp), intent(in) :: yy(:, :)
    real(dp), intent(inout) :: buf(:)
    integer(i8), intent(in) :: boff0, boff1
    integer(i8) :: i0
    if (bs%ident) then
      i0 = boff0 + int(g0, i8) * da
      buf(i0 + 1:i0 + int(dsp, i8) * da) = buf(i0 + 1:i0 + int(dsp, i8) * da) + reshape(yy, [int(dsp, i8) * da])
    else
      buf(boff0 + 1:boff1) = buf(boff0 + 1:boff1) + reshape(matmul(yy, bs%B(g0 + 1:g0 + dsp, :)), [boff1 - boff0])
    end if
  end subroutine add_spec

  !> y = fac (h3 x 1) x on V: h3 (matrix of channel ca of level 3, N <= ntot) on the active index, between the
  !> sectors that differ only in N_a.  The truncation N_a + N_s + 2 n_r + l_r <= ntot is that of V.
  subroutine h_apply(tw, cx, h3, fac, x, y)
    type(tower), intent(in) :: tw
    type(stepctx), intent(in) :: cx
    type(opset), intent(in) :: h3
    real(dp), intent(in) :: fac, x(*)
    real(dp), intent(inout) :: y(*)
    integer :: ig, ki, kj, ca, oi, oj
    integer(i8) :: da, ds, db, ldh
    integer :: nth
    nth = omp_get_max_threads(); call la_threads(1)
    !$omp parallel do schedule(dynamic, 1) private(ki, kj, ca, da, ds, db, oi, oj, ldh)
    do ig = 1, size(cx%hgrp) - 1
      do ki = cx%hgrp(ig), cx%hgrp(ig + 1) - 1
        y(cx%v%off(ki) + 1:cx%v%off(ki + 1)) = 0.0_dp
      end do
      do ki = cx%hgrp(ig), cx%hgrp(ig + 1) - 1
        ca = cx%v%ps%lab(6, ki)
        da = size(cx%v%ps%s(ki)%m, 1); ds = size(cx%v%ps%s(ki)%m, 2)
        oi = tw%lev(3)%c(ca)%off(cx%v%ps%lab(7, ki))
        ldh = size(h3%c(ca)%m, 1)
        do kj = cx%hgrp(ig), cx%hgrp(ig + 1) - 1
          db = size(cx%v%ps%s(kj)%m, 1)
          oj = tw%lev(3)%c(ca)%off(cx%v%ps%lab(7, kj))
          call scipy_dgemm_64('N', 'N', da, ds, db, fac, h3%c(ca)%m(oi + 1, oj + 1), ldh, x(cx%v%off(kj) + 1), db, &
                              1.0_dp, y(cx%v%off(ki) + 1), da)
        end do
      end do
    end do
    !$omp end parallel do
    call la_threads(nth)
  end subroutine h_apply

  !> One unit of the step: spectator frame (s' = csp, N_s' = nsp), active block (a = ca, N_a = naq).
  !> adj = .false.: pout += S pin on the sectors of the unit;  adj = .true.: pin += S^T pout.
  !> Body of step_frames of sstep (coefficients unchanged).
  subroutine step_unit(tw, twoJ, par, twoT, pin, pout, rs, csp, nsp, ca, naq, adj, buf, boff, build, uc)
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoJ, par, twoT, csp, nsp, ca, naq
    type(phiset), intent(in) :: pin, pout
    real(dp), intent(inout) :: buf(:)            !< output: flat W (forward) or V (transpose), layout boff
    integer(i8), intent(in) :: boff(:)
    type(rotset), intent(in) :: rs
    logical, intent(in) :: adj
    logical, intent(in) :: build                 !< only store the coefficients in uc (no zero tests, no contraction)
    type(ucache), intent(inout) :: uc
    type(upiece), allocatable :: tmpp(:)
    integer :: na, ma, ms, msp, ntot, twoJsp, twoTsp, dsp, da, nqa, eq, gp2, twoJa, twoTa
    integer :: pass, nk, nkp, cs, nsq, g, nu, lu, jy, ev, lv, nv, twog, is, cap, napq, nw, lw, jw, ez, lz, nz, io
    integer :: k, kp, lam, isg, twosg, m, mm, twoJs, twoJap, twoTs, twoTap
    integer, allocatable :: ki(:, :), pi_(:, :), posk(:, :), posp(:, :)
    real(dp), allocatable :: c1(:), c2(:, :), c4(:, :), km(:, :), xx(:, :, :), yy(:, :)
    real(dp) :: v, f, fiso
    na = pin%n; ma = tw%amax; ms = ma - na; msp = ms - 1; ntot = tw%ntot
    twoJsp = tw%lev(msp)%c(csp)%twoJ; twoTsp = tw%lev(msp)%c(csp)%twoT
    dsp = chan_dimn(tw%lev(msp)%c(csp), nsp)
    if (dsp == 0) return
    twoJa = tw%lev(na)%c(ca)%twoJ; twoTa = tw%lev(na)%c(ca)%twoT
    da = chan_dimn(tw%lev(na)%c(ca), naq)
    if (da == 0) return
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
                      if (.not. adj .and. .not. build) then
                        if (all(pin%s(is)%m == 0.0_dp)) cycle
                      end if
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
                    if (adj .and. .not. build) then
                      if (all(pout%s(io)%m == 0.0_dp)) cycle
                    end if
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
            if (posk(lam, k) == 0) stop 'step_unit: orbital state not found (in)'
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
            if (posp(lam, kp) == 0) stop 'step_unit: orbital state not found (out)'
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
        ! ---- store the coefficients
        if (build) then
          if (.not. allocated(uc%p)) allocate (uc%p(8))
          if (uc%np == size(uc%p)) then
            allocate (tmpp(2 * uc%np)); tmpp(1:uc%np) = uc%p(1:uc%np); call move_alloc(tmpp, uc%p)
          end if
          uc%np = uc%np + 1
          associate (pc => uc%p(uc%np))
            pc%nk = nk; pc%nkp = nkp
            allocate (pc%kin(4, nk), pc%kout(4, nkp), pc%km(nkp, nk))
            pc%kin = ki([1, 2, 3, 4], 1:nk); pc%kout = pi_([1, 2, 3, 4], 1:nkp); pc%km = km
          end associate
          deallocate (c1, c2, c4, posk, posp, km)
          cycle
        end if
        ! ---- contraction with the two tables of fractional parentage
        if (.not. adj) then
          allocate (xx(da, dsp, nk), yy(da, dsp))
          do k = 1, nk
            associate (bs => tw%lev(ms)%c(ki(2, k))%b(ki(3, k)))
              call bsel_right(bs, bs%goff(ki(4, k)), dsp, pin%s(ki(1, k))%m, xx(:, :, k))
            end associate
          end do
          do kp = 1, nkp
            yy = 0.0_dp
            do k = 1, nk
              if (km(kp, k) /= 0.0_dp) yy = yy + km(kp, k) * xx(:, :, k)
            end do
            associate (ba => tw%lev(na + 1)%c(pi_(2, kp))%b(pi_(3, kp)))
              io = pi_(1, kp)
              buf(boff(io) + 1:boff(io + 1)) = buf(boff(io) + 1:boff(io + 1)) &
                + reshape(matmul(transpose(ba%B(ba%goff(pi_(4, kp)) + 1:ba%goff(pi_(4, kp)) + da, :)), yy), [boff(io + 1) - boff(io)])
            end associate
          end do
        else
          allocate (xx(da, dsp, nkp), yy(da, dsp))
          do kp = 1, nkp
            associate (ba => tw%lev(na + 1)%c(pi_(2, kp))%b(pi_(3, kp)))
              xx(:, :, kp) = matmul(ba%B(ba%goff(pi_(4, kp)) + 1:ba%goff(pi_(4, kp)) + da, :), pout%s(pi_(1, kp))%m)
            end associate
          end do
          do k = 1, nk
            yy = 0.0_dp
            do kp = 1, nkp
              if (km(kp, k) /= 0.0_dp) yy = yy + km(kp, k) * xx(:, :, kp)
            end do
            associate (bs => tw%lev(ms)%c(ki(2, k))%b(ki(3, k)))
              is = ki(1, k)
              call add_spec(bs, bs%goff(ki(4, k)), dsp, da, yy, buf, boff(is), boff(is + 1))
            end associate
          end do
        end if
        deallocate (c1, c2, c4, posk, posp, km, xx, yy)
      end do
    end do
  end subroutine step_unit
end module step3
