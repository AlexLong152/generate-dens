!> Exchange of a nucleon between the active and the spectator triple, applied to Phi_3 of A = 6 nucleons:
!>
!>   X = sum_{i in a, j in s} P_ij = 9 Pi_V P_34 Pi_V,     X = 9 S^T P S,
!>
!> V: arrays Phi_3(a | s, n_r l_r) (basis phiset of ../src/sstep.f90, n = 3, A = 6), a and s antisymmetric
!> states of three nucleons (level 3 of the tower), (n_r l_r): momentum of a in the c.m. frame.  Only the tables of
!> levels 2 and 3 are used.  Coordinates (README.md):
!>   s = [s' (pair 5 6) x nucleon 4], v = r_4 - R_56;  a = [pair 1 2 x nucleon 3], u = r_3 - R_12;  w = R_a - R_s;
!>   t = r_4 - R_123,  z = R_1234 - R_56;   (t, z) = rotation of (v, w) by 45 degrees (mass-scaled).
!>
!>   S: V -> W, the successor step of sstep (s expanded with its table, recoupling, rotation of the momenta of v
!>      and w) without the projection on antisymmetric states of four nucleons.  W = "rows" of level 4:
!>      | s', (n_z l_z), [ [a (n_t l_t 1/2) j_t] J_4 ...] >, the cluster [a x 4] in the jj coupling of jtower.
!>      S is an isometry (S^T S = 1 on V).
!>   P: P_34 on W, block (J_4, parity, T_4, N_4) of the rows of level 4: a expanded with its table into
!>      [pair 1 2 x nucleon 3] x nucleon 4, exchange of the last two nucleons (rotation of (u, t) by
!>      cos theta = 1/3 with the reflection of the second momentum, spin and isospin recoupling), contraction with
!>      the table of a.  The coefficients are those of make_pieces / apply_p of ../src/jtower.f90 (copied).
!>   S^T: transposed step (contraction with the table of s).
!>
!> Nothing of the size of X is stored: per application the vector of W (about 3 dim V) and the work arrays of one
!> block.  Kept between applications: the pieces R of P_34 (one small matrix per block of W and pair channel).
module xexch
  use kinds
  use fastla, only: la_threads
  use ho_lib
  use jtower
  use sstep, only: phiset
  use omp_lib
  implicit none
  private
  public :: xop, x_init, x_apply, x_phi_alloc, x_phi_find, x_flat, x_unflat, x_dim, x_zero_like, x_mem, x_free, &
            x_keep_pieces, x_prof
  integer, parameter :: i8 = selected_int_kind(18)
  logical :: x_keep_pieces = .true.      !< keep the pieces of P_34 between applications (else: recompute)
  real(dp) :: x_prof(3) = 0.0_dp         !< S and S^T, summed over threads: s in lists and coefficients, s in
                                         !< contractions, number of coefficients km (all applications)

  type piece
    integer :: nk = 0, ngam = 0
    integer, allocatable :: kr(:), kq(:)
    real(dp), allocatable :: r(:, :)
  end type piece

  type pieceset
    integer :: npc = 0
    type(piece), allocatable :: p(:)
  end type pieceset

  !> rows of level 4 for one (J_4, parity, T_4): blocks per N_4 (groups as in jtower, no table)
  type rchan
    integer :: twoJ = 0, par = 0, twoT = 0, nmax = -1
    type(jblock), allocatable :: b(:)          !< (0:nmax)
    integer, allocatable :: bid(:)             !< (0:nmax) -> block number (0: no rows)
  end type rchan

  type xop
    integer :: twoJ = 0, par = 0, twoT = 0, ntot = 0
    type(rotset) :: rsb, rs4
    integer :: nrc = 0, nblk = 0
    type(rchan), allocatable :: rc(:)
    integer, allocatable :: bch(:), bnq(:)     !< block -> row channel, N_4
    integer, allocatable :: bcols(:)           !< columns of the block (spectator slots times d_s')
    type(pieceset), allocatable :: pcs(:)      !< pieces of P_34 per block
    integer :: nslot = 0
    integer(i8), allocatable :: skey(:)        !< sorted keys (block, s' channel, N_s', n_z, l_z, 2G')
    integer, allocatable :: sblk(:), scol(:)   !< block and first column - 1 of the slot
    integer :: nfr = 0
    integer, allocatable :: frc(:), frn(:)     !< frames (s' channel, N_s')
    integer :: nta = 0
    integer, allocatable :: tac(:), tan(:)     !< (a channel, N_a)
  end type xop

  type rvec
    real(dp), allocatable :: x(:, :)
  end type rvec

  interface
    subroutine scipy_dgemm_64(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      import :: dp, i8
      character :: ta, tb
      integer(i8) :: m, n, k, lda, ldb, ldc
      real(dp) :: alpha, beta, a(lda, *), b(ldb, *), c(ldc, *)
    end subroutine scipy_dgemm_64
  end interface
contains

  ! ------------------------------------------------------------------------------------------------ the space V

  pure integer(i8) function pkey(cs, nsq, nr, lr, twog, ca, naq) result(k)
    integer, intent(in) :: cs, nsq, nr, lr, twog, ca, naq
    k = cs
    k = k * 64 + nsq; k = k * 64 + nr; k = k * 64 + lr; k = k * 512 + twog; k = k * 4096 + ca; k = k * 64 + naq
  end function pkey

  !> Copy of phi_find of sstep (private there)
  pure integer function x_phi_find(ps, cs, nsq, nr, lr, twog, ca, naq) result(i)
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
  end function x_phi_find

  !> Copy of phi_alloc of sstep (private there): all sectors of Phi_na, zeros
  subroutine x_phi_alloc(tw, na, twoJ, par, twoT, ps)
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
      if (ps%key(k) <= ps%key(k - 1)) stop 'x_phi_alloc: keys not sorted'
    end do
  end subroutine x_phi_alloc

  integer(i8) function x_dim(ps) result(d)
    type(phiset), intent(in) :: ps
    integer :: k
    d = 0
    do k = 1, ps%ns
      d = d + size(ps%s(k)%m)
    end do
  end function x_dim

  subroutine x_zero_like(pin, pout)
    type(phiset), intent(in) :: pin
    type(phiset), intent(out) :: pout
    integer :: k
    pout%n = pin%n; pout%ns = pin%ns
    allocate (pout%lab, source=pin%lab); allocate (pout%key, source=pin%key); allocate (pout%s(pin%ns))
    do k = 1, pin%ns
      allocate (pout%s(k)%m(size(pin%s(k)%m, 1), size(pin%s(k)%m, 2))); pout%s(k)%m = 0.0_dp
    end do
  end subroutine x_zero_like

  subroutine x_flat(ps, v)
    type(phiset), intent(in) :: ps
    real(dp), intent(out) :: v(:)
    integer(i8) :: o
    integer :: k, n
    o = 0
    do k = 1, ps%ns
      n = size(ps%s(k)%m)
      v(o + 1:o + n) = reshape(ps%s(k)%m, [n]); o = o + n
    end do
  end subroutine x_flat

  subroutine x_unflat(v, ps)
    real(dp), intent(in) :: v(:)
    type(phiset), intent(inout) :: ps
    integer(i8) :: o
    integer :: k, n
    o = 0
    do k = 1, ps%ns
      n = size(ps%s(k)%m)
      ps%s(k)%m = reshape(v(o + 1:o + n), shape(ps%s(k)%m)); o = o + n
    end do
  end subroutine x_unflat

  ! ------------------------------------------------------------------------------------------------ set-up

  pure integer(i8) function skey_of(ib, csp, nsp, nz, lz, gp2) result(k)
    integer, intent(in) :: ib, csp, nsp, nz, lz, gp2
    k = ib
    k = k * 4096 + csp; k = k * 64 + nsp; k = k * 64 + nz; k = k * 64 + lz; k = k * 512 + gp2
  end function skey_of

  pure integer function slot_find(xo, ib, csp, nsp, nz, lz, gp2) result(i)
    type(xop), intent(in) :: xo
    integer, intent(in) :: ib, csp, nsp, nz, lz, gp2
    integer(i8) :: k
    integer :: lo, hi, mid
    k = skey_of(ib, csp, nsp, nz, lz, gp2)
    i = 0; lo = 1; hi = xo%nslot
    do while (lo <= hi)
      mid = (lo + hi) / 2
      if (xo%skey(mid) == k) then
        i = mid; return
      else if (xo%skey(mid) < k) then
        lo = mid + 1
      else
        hi = mid - 1
      end if
    end do
  end function slot_find

  !> Rows of level 4, slots of W, frames, pieces of P_34.  The tower needs levels 1 .. 3 (T_3 = 1/2, 3/2) and
  !> tw%amax = 6.
  subroutine x_init(xo, tw, twoJ, par, twoT, verbose)
    type(xop), intent(out) :: xo
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoJ, par, twoT
    logical, intent(in) :: verbose
    integer :: ntot, tcap, pass, nc, t4, j4, p4, nm, nq, ib, csp, nsp, dsp, nz, lz, gp2, k, ncol, ca, naq, i
    integer, allocatable :: ord(:), tmpb(:), tmpc(:)
    integer(i8), allocatable :: tmpk(:)
    type(jblock) :: bl
    if (tw%amax /= 6 .or. size(tw%lev) < 3) stop 'x_init: tower with levels 1 .. 3 and amax = 6 expected'
    call w_init()
    ntot = tw%ntot
    xo%twoJ = twoJ; xo%par = par; xo%twoT = twoT; xo%ntot = ntot
    call rot_make(xo%rsb, -atan2(sqrt(6.0_dp), sqrt(6.0_dp)), ntot, .false.)   ! beta of phi_step, n = 3, A = 6
    call rot_make(xo%rs4, atan2(sqrt(8.0_dp), 1.0_dp), ntot, .true.)          ! theta_4 of jtower
    ! ---- row channels of level 4 (T_4 up to min(4, 2T + 2), as tower_build)
    tcap = min(4, twoT + 2)
    allocate (xo%rc((2 * ntot + 5) * 2 * 3))
    nc = 0
    do t4 = 0, tcap, 2
      do j4 = 0, 2 * ntot + 4, 2
        do p4 = 0, 1
          nm = ntot; if (mod(ntot, 2) /= p4) nm = ntot - 1
          if (nm < 0) cycle
          nc = nc + 1
          associate (r => xo%rc(nc))
            r%twoJ = j4; r%par = p4; r%twoT = t4; r%nmax = nm
            allocate (r%b(0:nm), r%bid(0:nm)); r%bid = 0
            k = 0
            do nq = p4, nm, 2
              call block_rows(tw, 4, j4, t4, nq, bl)
              r%b(nq) = bl
              k = k + bl%nrow
            end do
          end associate
          if (k == 0) then
            deallocate (xo%rc(nc)%b, xo%rc(nc)%bid); nc = nc - 1
          end if
        end do
      end do
    end do
    xo%nrc = nc
    nc = 0
    do i = 1, xo%nrc
      do nq = 0, xo%rc(i)%nmax
        if (xo%rc(i)%b(nq)%nrow > 0) nc = nc + 1
      end do
    end do
    xo%nblk = nc
    allocate (xo%bch(nc), xo%bnq(nc), xo%bcols(nc), xo%pcs(nc))
    nc = 0
    do i = 1, xo%nrc
      do nq = 0, xo%rc(i)%nmax
        if (xo%rc(i)%b(nq)%nrow == 0) cycle
        nc = nc + 1; xo%bch(nc) = i; xo%bnq(nc) = nq; xo%rc(i)%bid(nq) = nc
      end do
    end do
    ! ---- slots: block (J_4, par_4, T_4, N_4) x s' (pair channel, N_s') x (n_z l_z) x G'
    do pass = 1, 2
      k = 0
      do ib = 1, xo%nblk
        associate (r => xo%rc(xo%bch(ib)))
          nq = xo%bnq(ib)
          do csp = 1, tw%lev(2)%nch
            if (.not. tri(tw%lev(2)%c(csp)%twoT, r%twoT, twoT)) cycle
            do nsp = 0, tw%lev(2)%c(csp)%nmax
              dsp = chan_dimn(tw%lev(2)%c(csp), nsp)
              if (dsp == 0) cycle
              do lz = 0, ntot - nq - nsp
                if (mod(r%par + tw%lev(2)%c(csp)%par + lz, 2) /= par) cycle
                do nz = 0, (ntot - nq - nsp - lz) / 2
                  do gp2 = abs(2 * lz - r%twoJ), 2 * lz + r%twoJ, 2
                    if (.not. tri(tw%lev(2)%c(csp)%twoJ, gp2, twoJ)) cycle
                    k = k + 1
                    if (pass == 2) then
                      xo%skey(k) = skey_of(ib, csp, nsp, nz, lz, gp2); xo%sblk(k) = ib; xo%scol(k) = dsp
                    end if
                  end do
                end do
              end do
            end do
          end do
        end associate
      end do
      if (pass == 1) then
        xo%nslot = k; allocate (xo%skey(k), xo%sblk(k), xo%scol(k))
      end if
    end do
    ! sort the keys (they are generated in increasing ib, csp, nsp but lz before nz): simple index sort
    allocate (ord(xo%nslot))
    call sort_keys(xo%skey, ord)
    allocate (tmpk(xo%nslot), tmpb(xo%nslot), tmpc(xo%nslot))
    tmpk = xo%skey(ord); tmpb = xo%sblk(ord); tmpc = xo%scol(ord)
    xo%skey = tmpk; xo%sblk = tmpb; xo%scol = tmpc
    ! column offsets within each block (in key order: slots of one block are contiguous)
    xo%bcols = 0
    do k = 1, xo%nslot
      ib = xo%sblk(k); ncol = xo%scol(k)
      xo%scol(k) = xo%bcols(ib); xo%bcols(ib) = xo%bcols(ib) + ncol
    end do
    ! ---- frames (s' channel, N_s') and tasks (a channel, N_a)
    do pass = 1, 2
      k = 0
      do csp = 1, tw%lev(2)%nch
        do nsp = 0, tw%lev(2)%c(csp)%nmax
          if (chan_dimn(tw%lev(2)%c(csp), nsp) == 0) cycle
          k = k + 1
          if (pass == 2) then
            xo%frc(k) = csp; xo%frn(k) = nsp
          end if
        end do
      end do
      if (pass == 1) then
        xo%nfr = k; allocate (xo%frc(k), xo%frn(k))
      end if
    end do
    do pass = 1, 2
      k = 0
      do ca = 1, tw%lev(3)%nch
        do naq = 0, tw%lev(3)%c(ca)%nmax
          if (chan_dimn(tw%lev(3)%c(ca), naq) == 0) cycle
          k = k + 1
          if (pass == 2) then
            xo%tac(k) = ca; xo%tan(k) = naq
          end if
        end do
      end do
      if (pass == 1) then
        xo%nta = k; allocate (xo%tac(k), xo%tan(k))
      end if
    end do
    if (x_keep_pieces) call make_all_pieces(xo, tw)
    if (verbose) then
      write (*, '(a,i5,a,i6,a,i8,a,i4,a,i5)') '   W: row channels', xo%nrc, ', blocks', xo%nblk, ', slots', xo%nslot, &
        ', frames', xo%nfr, ', a tasks', xo%nta
    end if
  end subroutine x_init

  subroutine make_all_pieces(xo, tw)
    type(xop), intent(inout) :: xo
    type(tower), intent(in) :: tw
    integer :: ib, nt
    nt = omp_get_max_threads()
    call la_threads(1)
    !$omp parallel do private(ib) schedule(dynamic, 1)
    do ib = 1, xo%nblk
      associate (r => xo%rc(xo%bch(ib)))
        call make_pieces(tw, 4, r%twoJ, r%twoT, xo%bnq(ib), r%b(xo%bnq(ib)), xo%rs4, xo%pcs(ib)%p, xo%pcs(ib)%npc)
      end associate
    end do
    !$omp end parallel do
    call la_threads(nt)
  end subroutine make_all_pieces

  subroutine sort_keys(key, ord)
    integer(i8), intent(in) :: key(:)
    integer, intent(out) :: ord(:)
    integer :: n, i
    n = size(key)
    ord = [(i, i = 1, n)]
    if (n > 1) call msort(key, ord, 1, n)
  end subroutine sort_keys

  recursive subroutine msort(key, ord, lo, hi)
    integer(i8), intent(in) :: key(:)
    integer, intent(inout) :: ord(:)
    integer, intent(in) :: lo, hi
    integer, allocatable :: t(:)
    integer :: mid, i, j, k
    if (hi <= lo) return
    mid = (lo + hi) / 2
    call msort(key, ord, lo, mid); call msort(key, ord, mid + 1, hi)
    allocate (t(hi - lo + 1))
    i = lo; j = mid + 1; k = 0
    do while (i <= mid .and. j <= hi)
      k = k + 1
      if (key(ord(i)) <= key(ord(j))) then
        t(k) = ord(i); i = i + 1
      else
        t(k) = ord(j); j = j + 1
      end if
    end do
    do while (i <= mid)
      k = k + 1; t(k) = ord(i); i = i + 1
    end do
    do while (j <= hi)
      k = k + 1; t(k) = ord(j); j = j + 1
    end do
    ord(lo:hi) = t
  end subroutine msort

  !> Memory (bytes) of the pieces of P_34 and of the vector of W
  subroutine x_mem(xo, tw, bpcs, bw)
    type(xop), intent(in) :: xo
    type(tower), intent(in) :: tw
    integer(i8), intent(out) :: bpcs, bw
    integer :: ib, ip
    bpcs = 0; bw = 0
    do ib = 1, xo%nblk
      bw = bw + 8_i8 * xo%rc(xo%bch(ib))%b(xo%bnq(ib))%nrow * xo%bcols(ib)
      if (.not. allocated(xo%pcs(ib)%p)) cycle
      do ip = 1, xo%pcs(ib)%npc
        bpcs = bpcs + 8_i8 * size(xo%pcs(ib)%p(ip)%r) + 8_i8 * xo%pcs(ib)%p(ip)%nk
      end do
    end do
  end subroutine x_mem

  subroutine x_free(xo)
    type(xop), intent(inout) :: xo
    if (allocated(xo%pcs)) deallocate (xo%pcs)
  end subroutine x_free

  ! ------------------------------------------------------------------------------------------------ application

  !> pout = X pin
  subroutine x_apply(xo, tw, pin, pout, tsec)
    type(xop), intent(in) :: xo
    type(tower), intent(in) :: tw
    type(phiset), intent(in) :: pin
    type(phiset), intent(inout) :: pout          !< allocated like pin (x_zero_like)
    real(dp), intent(out), optional :: tsec(3)   !< wall time of S, P, S^T
    type(rvec), allocatable :: wv(:)
    integer :: ib, ifr, it, k, nt, i
    integer(8) :: c0, c1, rate
    integer, allocatable :: ord(:)
    call system_clock(c0, rate)
    nt = omp_get_max_threads()
    allocate (wv(xo%nblk))
    do ib = 1, xo%nblk
      allocate (wv(ib)%x(xo%rc(xo%bch(ib))%b(xo%bnq(ib))%nrow, xo%bcols(ib))); wv(ib)%x = 0.0_dp
    end do
    ! ---- S: frames write disjoint slots
    call la_threads(1)
    !$omp parallel do private(ifr, it) schedule(dynamic, 1)
    do ifr = 1, xo%nfr
      do it = 1, xo%nta
        call frame_task(xo, tw, pin, wv, xo%frc(ifr), xo%frn(ifr), xo%tac(it), xo%tan(it), .false., pout)
      end do
    end do
    !$omp end parallel do
    call system_clock(c1); if (present(tsec)) tsec(1) = real(c1 - c0, dp) / rate; c0 = c1
    ! ---- P_34 per block, largest blocks first
    allocate (ord(xo%nblk))
    call block_order(xo, ord)
    !$omp parallel do private(i, ib) schedule(dynamic, 1)
    do i = 1, xo%nblk
      ib = ord(i)
      call block_p(xo, tw, ib, wv(ib)%x)
    end do
    !$omp end parallel do
    call system_clock(c1); if (present(tsec)) tsec(2) = real(c1 - c0, dp) / rate; c0 = c1
    ! ---- S^T: tasks (a channel, N_a) write disjoint sectors of pout
    do k = 1, pout%ns
      pout%s(k)%m = 0.0_dp
    end do
    !$omp parallel do private(ifr, it) schedule(dynamic, 1)
    do it = 1, xo%nta
      do ifr = 1, xo%nfr
        call frame_task(xo, tw, pin, wv, xo%frc(ifr), xo%frn(ifr), xo%tac(it), xo%tan(it), .true., pout)
      end do
    end do
    !$omp end parallel do
    call la_threads(nt)
    do k = 1, pout%ns
      pout%s(k)%m = 9.0_dp * pout%s(k)%m
    end do
    call system_clock(c1); if (present(tsec)) tsec(3) = real(c1 - c0, dp) / rate
  end subroutine x_apply

  subroutine block_order(xo, ord)
    type(xop), intent(in) :: xo
    integer, intent(out) :: ord(:)
    integer(i8), allocatable :: w(:)
    integer :: ib
    allocate (w(xo%nblk))
    do ib = 1, xo%nblk
      w(ib) = -int(xo%rc(xo%bch(ib))%b(xo%bnq(ib))%nrow, i8)**2 * xo%bcols(ib)
    end do
    call sort_keys(w, ord)
  end subroutine block_order

  !> x <- P_34 x for the block ib of W
  subroutine block_p(xo, tw, ib, x)
    type(xop), intent(in) :: xo
    type(tower), intent(in) :: tw
    integer, intent(in) :: ib
    real(dp), intent(inout) :: x(:, :)
    real(dp), allocatable :: px(:, :)
    type(pieceset) :: loc
    integer :: dd, mc
    dd = size(x, 1); mc = size(x, 2)
    if (dd == 0 .or. mc == 0) return
    allocate (px(dd, mc))
    associate (r => xo%rc(xo%bch(ib)))
      if (allocated(xo%pcs(ib)%p)) then
        call apply_p(tw, 4, xo%bnq(ib), r%b(xo%bnq(ib)), xo%pcs(ib)%p, xo%pcs(ib)%npc, dd, mc, x, px)
      else
        call make_pieces(tw, 4, r%twoJ, r%twoT, xo%bnq(ib), r%b(xo%bnq(ib)), xo%rs4, loc%p, loc%npc)
        call apply_p(tw, 4, xo%bnq(ib), r%b(xo%bnq(ib)), loc%p, loc%npc, dd, mc, x, px)
      end if
    end associate
    x = px
  end subroutine block_p

  !> One (frame s' = (csp, nsp), a = (ca, naq)) of the step without projection (adjoint = .false.: W += S pin) or
  !> of its transpose (adjoint = .true.: pout += S^T W).  Coefficients as in step_frames of sstep.f90.
  subroutine frame_task(xo, tw, pin, wv, csp, nsp, ca, naq, adjoint, pout)
    type(xop), intent(in) :: xo
    type(tower), intent(in) :: tw
    type(phiset), intent(in) :: pin
    type(rvec), intent(inout) :: wv(:)
    integer, intent(in) :: csp, nsp, ca, naq
    logical, intent(in) :: adjoint
    type(phiset), intent(inout) :: pout
    integer :: na, ma, ms, msp, ntot, twoJsp, twoTsp, dsp, da, nqa, eq, gp2, twoJa, twoTa, twoJ, twoT, par
    integer :: pass, nk, nkp, cs, nsq, g, nu, lu, jy, ev, lv, nv, twog, is, cap, napq, nw, lw, jw, ez, lz, nz, io
    integer :: k, kp, lam, isg, twosg, m, mm, twoJs, twoJap, twoTs, twoTap, ib, c0
    integer, allocatable :: ki(:, :), pi_(:, :), posk(:, :), posp(:, :)
    real(dp), allocatable :: c1(:), c2(:, :), c4(:, :), km(:, :), xx(:, :, :), yy(:, :, :)
    real(dp) :: v, f, fiso, ta, tb, tc
    na = 3; ma = 6; ms = 3; msp = 2; ntot = tw%ntot
    twoJ = xo%twoJ; twoT = xo%twoT; par = xo%par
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
        ta = omp_get_wtime()
        ! ---- V side: spectator channel cs, its group (s', n_u l_u j_y), relative motion (n_v l_v), G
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
                      is = x_phi_find(pin, cs, nsq, nv, lv, twog, ca, naq)
                      if (is == 0) cycle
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
        ! ---- W side: row channel (J_4, T_4), its group (a, n_t l_t j_t), relative motion (n_z l_z)
        do pass = 1, 2
          nkp = 0
          do cap = 1, xo%nrc
            if (.not. tri(twoTa, 1, xo%rc(cap)%twoT)) cycle
            if (.not. tri(twoTsp, xo%rc(cap)%twoT, twoT)) cycle
            do napq = naq, min(naq + eq, xo%rc(cap)%nmax)
              ib = xo%rc(cap)%bid(napq)
              if (ib == 0) cycle
              associate (ba => xo%rc(cap)%b(napq))
                do g = 1, ba%ngrp
                  if (ba%gcp(g) /= ca) cycle
                  nw = ba%gn(g); lw = ba%gl(g); jw = ba%gj(g)
                  if (napq - 2 * nw - lw /= naq) cycle
                  ez = eq - 2 * nw - lw
                  do lz = mod(ez, 2), ez, 2
                    nz = (ez - lz) / 2
                    if (.not. tri(2 * lz, xo%rc(cap)%twoJ, gp2)) cycle
                    io = slot_find(xo, ib, csp, nsp, nz, lz, gp2)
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
        ! ---- coefficients (as step_frames)
        mm = 2 * (eq + 1)
        allocate (c1(nk), c2(mm, nk), c4(mm, nkp), posk(0:eq, nk), posp(0:eq, nkp), km(nkp, nk))
        c2 = 0.0_dp; c4 = 0.0_dp; posk = 0; posp = 0
        do k = 1, nk
          cs = ki(2, k); lu = ki(6, k); jy = ki(7, k); lv = ki(9, k); twog = ki(10, k)
          twoJs = tw%lev(ms)%c(cs)%twoJ
          c1(k) = phase((twoJsp + jy + twog + twoJ) / 2) * hat(twoJs) * hat(gp2) * w6(twoJsp, jy, twoJs, twog, twoJ, gp2)
          do lam = abs(lu - lv), min(lu + lv, eq)
            posk(lam, k) = xo%rsb%r(eq, lam)%idx(ki(5, k), lu, lv)
            if (posk(lam, k) == 0) stop 'frame_task: orbital state not found (in)'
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
          twoJap = xo%rc(cap)%twoJ
          do lam = abs(lw - lz), min(lw + lz, eq)
            posp(lam, kp) = xo%rsb%r(eq, lam)%idx(pi_(5, kp), lw, lz)
            if (posp(lam, kp) == 0) stop 'frame_task: orbital state not found (out)'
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
            twoTap = xo%rc(pi_(2, kp))%twoT
            fiso = phase((twoTsp + 2 + 2 * twoTa + twoT - twoTap) / 2) * hat(twoTs) * hat(twoTap) &
                   * w6(twoTsp, 1, twoTs, twoTa, twoT, twoTap)
            v = 0.0_dp
            if (fiso /= 0.0_dp) then
              do lam = 0, eq
                if (posk(lam, k) == 0 .or. posp(lam, kp) == 0) cycle
                f = xo%rsb%r(eq, lam)%e(posp(lam, kp), posk(lam, k))
                do isg = 0, 1
                  m = 2 * lam + isg + 1
                  v = v + c4(m, kp) * f * c2(m, k)
                end do
              end do
            end if
            km(kp, k) = v * fiso * c1(k)
          end do
        end do
        ! ---- contraction with the table of s (rows of the group of s') and the coefficients
        tb = omp_get_wtime()
        allocate (xx(da, dsp, nk), yy(da, dsp, nkp))
        if (.not. adjoint) then
          do k = 1, nk
            associate (bs => tw%lev(ms)%c(ki(2, k))%b(ki(3, k)))
              xx(:, :, k) = matmul(pin%s(ki(1, k))%m, transpose(bs%B(bs%goff(ki(4, k)) + 1:bs%goff(ki(4, k)) + dsp, :)))
            end associate
          end do
          ! yy(:, kp) = sum_k km(kp, k) xx(:, k)
          call scipy_dgemm_64('N', 'T', int(da * dsp, i8), int(nkp, i8), int(nk, i8), 1.0_dp, xx, int(da * dsp, i8), &
                              km, int(nkp, i8), 0.0_dp, yy, int(da * dsp, i8))
          do kp = 1, nkp
            io = pi_(1, kp); ib = xo%sblk(io); c0 = xo%scol(io)
            associate (ba => xo%rc(pi_(2, kp))%b(pi_(3, kp)))
              wv(ib)%x(ba%goff(pi_(4, kp)) + 1:ba%goff(pi_(4, kp)) + da, c0 + 1:c0 + dsp) = &
                wv(ib)%x(ba%goff(pi_(4, kp)) + 1:ba%goff(pi_(4, kp)) + da, c0 + 1:c0 + dsp) + yy(:, :, kp)
            end associate
          end do
        else
          do kp = 1, nkp
            io = pi_(1, kp); ib = xo%sblk(io); c0 = xo%scol(io)
            associate (ba => xo%rc(pi_(2, kp))%b(pi_(3, kp)))
              yy(:, :, kp) = wv(ib)%x(ba%goff(pi_(4, kp)) + 1:ba%goff(pi_(4, kp)) + da, c0 + 1:c0 + dsp)
            end associate
          end do
          ! xx(:, k) = sum_kp km(kp, k) yy(:, kp)
          call scipy_dgemm_64('N', 'N', int(da * dsp, i8), int(nk, i8), int(nkp, i8), 1.0_dp, yy, int(da * dsp, i8), &
                              km, int(nkp, i8), 0.0_dp, xx, int(da * dsp, i8))
          do k = 1, nk
            associate (bs => tw%lev(ms)%c(ki(2, k))%b(ki(3, k)))
              pout%s(ki(1, k))%m = pout%s(ki(1, k))%m &
                + matmul(xx(:, :, k), bs%B(bs%goff(ki(4, k)) + 1:bs%goff(ki(4, k)) + dsp, :))
            end associate
          end do
        end if
        deallocate (c1, c2, c4, posk, posp, km, xx, yy)
        tc = omp_get_wtime()
        !$omp atomic
        x_prof(1) = x_prof(1) + (tb - ta)
        !$omp atomic
        x_prof(2) = x_prof(2) + (tc - tb)
        !$omp atomic
        x_prof(3) = x_prof(3) + real(nk, dp) * nkp
      end do
    end do
  end subroutine frame_task

  ! ------------------------------------------------------------------------------------------------ copies from jtower

  !> Copy of block_rows of jtower: rows (groups) of the block with nq quanta of (twoJ, parity of nq, twoT), level n
  subroutine block_rows(tw, n, twoJ, twoT, nq, b)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, twoJ, twoT, nq
    type(jblock), intent(out) :: b
    integer :: pass, g, row, cp, l, twoj1, nn, npq, dimn
    do pass = 1, 2
      g = 0; row = 0
      do cp = 1, tw%lev(n - 1)%nch
        associate (pc => tw%lev(n - 1)%c(cp))
          if (tri(pc%twoT, 1, twoT)) then
            do l = 0, nq
              do twoj1 = abs(2 * l - 1), 2 * l + 1, 2
                if (.not. tri(pc%twoJ, twoj1, twoJ)) cycle
                do nn = 0, (nq - l) / 2
                  npq = nq - 2 * nn - l
                  dimn = chan_dimn(pc, npq)
                  if (dimn == 0) cycle
                  g = g + 1
                  if (pass == 2) then
                    b%gcp(g) = cp; b%gn(g) = nn; b%gl(g) = l; b%gj(g) = twoj1; b%goff(g) = row; b%gdim(g) = dimn
                  end if
                  row = row + dimn
                end do
              end do
            end do
          end if
        end associate
      end do
      if (pass == 1) then
        b%ngrp = g; b%nrow = row
        allocate (b%gcp(g), b%gn(g), b%gl(g), b%gj(g), b%goff(g), b%gdim(g))
      end if
    end do
    b%ncol = 0
  end subroutine block_rows

  !> Copy of make_pieces of jtower: P_(n-1,n) = sum_pieces T^T R T on the rows of a block of level n
  subroutine make_pieces(tw, n, twoJ, twoT, nq, b, rs, pcs, npc)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, twoJ, twoT, nq
    type(jblock), intent(in) :: b
    type(rotset), intent(in) :: rs
    type(piece), allocatable, intent(out) :: pcs(:)
    integer, intent(out) :: npc
    integer :: pass, cp, npq, cg, ngq, ngam, eq, nk, k, kp, ir, iq, m, nm, lam, sp, j12, ig, jg2, tg2, j12lo, j12hi, nj, lmx, ipass
    integer, allocatable :: kr(:), kq(:), kny(:), kly(:), kjy(:), kjp(:), ktp(:), knx(:), klx(:), kjx(:), pos(:, :)
    real(dp), allocatable :: am(:, :), rk(:, :)
    real(dp) :: v, iso, f
    do ipass = 1, 2
      npc = 0
      do cg = 1, tw%lev(n - 2)%nch
        jg2 = tw%lev(n - 2)%c(cg)%twoJ; tg2 = tw%lev(n - 2)%c(cg)%twoT
        do ngq = tw%lev(n - 2)%c(cg)%par, nq, 2
          ngam = chan_dimn(tw%lev(n - 2)%c(cg), ngq)
          if (ngam == 0) cycle
          eq = nq - ngq
          do pass = 1, 2
            nk = 0
            do ir = 1, b%ngrp
              cp = b%gcp(ir); npq = nq - 2 * b%gn(ir) - b%gl(ir)
              associate (pb => tw%lev(n - 1)%c(cp)%b(npq))
                do iq = 1, pb%ngrp
                  if (pb%gcp(iq) /= cg) cycle
                  if (npq - 2 * pb%gn(iq) - pb%gl(iq) /= ngq) cycle
                  nk = nk + 1
                  if (pass == 2) then
                    kr(nk) = ir; kq(nk) = iq
                    kny(nk) = pb%gn(iq); kly(nk) = pb%gl(iq); kjy(nk) = pb%gj(iq)
                    kjp(nk) = tw%lev(n - 1)%c(cp)%twoJ; ktp(nk) = tw%lev(n - 1)%c(cp)%twoT
                    knx(nk) = b%gn(ir); klx(nk) = b%gl(ir); kjx(nk) = b%gj(ir)
                  end if
                end do
              end associate
            end do
            if (pass == 1) then
              if (allocated(kr)) deallocate (kr, kq, kny, kly, kjy, kjp, ktp, knx, klx, kjx)
              allocate (kr(nk), kq(nk), kny(nk), kly(nk), kjy(nk), kjp(nk), ktp(nk), knx(nk), klx(nk), kjx(nk))
            end if
          end do
          if (nk == 0) cycle
          npc = npc + 1
          if (ipass == 1) cycle
          j12lo = abs(jg2 - twoJ) / 2; j12hi = (jg2 + twoJ) / 2; nj = j12hi - j12lo + 1
          lmx = eq
          nm = nj * (lmx + 1) * 2
          allocate (am(nm, nk), pos(0:lmx, nk), rk(nk, nk)); am = 0.0_dp; pos = 0
          !$omp parallel do private(k, j12, lam, sp, m, f) schedule(dynamic, 8)
          do k = 1, nk
            do lam = abs(kly(k) - klx(k)), min(kly(k) + klx(k), lmx)
              pos(lam, k) = rs%r(eq, lam)%idx(kny(k), kly(k), klx(k))
              if (pos(lam, k) == 0) error stop 'make_pieces: orbital state not found'
            end do
            do j12 = j12lo, j12hi
              if (.not. tri(kjy(k), kjx(k), 2 * j12)) cycle
              f = phase((jg2 + kjy(k) + kjx(k) + twoJ) / 2) * hat(kjp(k)) * hat(2 * j12) &
                  * w6(jg2, kjy(k), kjp(k), kjx(k), twoJ, 2 * j12) * hat(kjy(k)) * hat(kjx(k))
              if (f == 0.0_dp) cycle
              do lam = abs(kly(k) - klx(k)), min(kly(k) + klx(k), lmx)
                do sp = 0, 1
                  if (.not. tri(2 * lam, 2 * sp, 2 * j12)) cycle
                  m = ((j12 - j12lo) * (lmx + 1) + lam) * 2 + sp + 1
                  am(m, k) = f * hat(2 * lam) * hat(2 * sp) * w9(2 * kly(k), 1, kjy(k), 2 * klx(k), 1, kjx(k), 2 * lam, 2 * sp, 2 * j12)
                end do
              end do
            end do
          end do
          !$omp end parallel do
          !$omp parallel do private(k, kp, j12, lam, sp, m, v, iso, ig, f) schedule(dynamic, 8)
          do k = 1, nk
            do kp = 1, nk
              iso = 0.0_dp
              do ig = 0, 1
                iso = iso + phase(ig + 1) * (2 * ig + 1) * w6(tg2, 1, ktp(kp), 1, twoT, 2 * ig) * w6(tg2, 1, ktp(k), 1, twoT, 2 * ig)
              end do
              iso = iso * hat(ktp(kp)) * hat(ktp(k))
              v = 0.0_dp
              if (iso /= 0.0_dp) then
                do lam = max(abs(kly(k) - klx(k)), abs(kly(kp) - klx(kp))), min(kly(k) + klx(k), kly(kp) + klx(kp), lmx)
                  f = rs%r(eq, lam)%e(pos(lam, kp), pos(lam, k))
                  if (f == 0.0_dp) cycle
                  do j12 = j12lo, j12hi
                    do sp = 0, 1
                      m = ((j12 - j12lo) * (lmx + 1) + lam) * 2 + sp + 1
                      v = v + phase(sp + 1) * am(m, kp) * f * am(m, k)
                    end do
                  end do
                end do
              end if
              rk(kp, k) = v * iso
            end do
          end do
          !$omp end parallel do
          pcs(npc)%nk = nk; pcs(npc)%ngam = ngam
          allocate (pcs(npc)%kr(nk), pcs(npc)%kq(nk), pcs(npc)%r(nk, nk))
          pcs(npc)%kr = kr; pcs(npc)%kq = kq; pcs(npc)%r = 0.5_dp * (rk + transpose(rk))
          deallocate (am, pos, rk)
        end do
      end do
      if (ipass == 1) allocate (pcs(npc))
    end do
  end subroutine make_pieces

  !> Copy of apply_p of jtower (without the profile): px = P x for x (dd x mc) on the rows of block b of level n
  subroutine apply_p(tw, n, nq, b, pcs, npc, dd, mc, x, px)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, nq, npc, dd, mc
    type(jblock), intent(in) :: b
    type(piece), intent(in) :: pcs(:)
    real(dp), intent(in) :: x(dd, mc)
    real(dp), intent(out) :: px(dd, mc)
    real(dp), allocatable :: z(:, :), w(:, :), tx(:, :, :), tz(:, :, :)
    integer, allocatable :: zoff(:)
    integer :: ir, cp, npq, nzr, ip, k, nk, ngam, r0
    integer(i8) :: pn, gd, mc8, dd8
    allocate (zoff(b%ngrp + 1))
    nzr = 0
    do ir = 1, b%ngrp
      zoff(ir) = nzr
      cp = b%gcp(ir); npq = nq - 2 * b%gn(ir) - b%gl(ir)
      nzr = nzr + tw%lev(n - 1)%c(cp)%b(npq)%nrow
    end do
    zoff(b%ngrp + 1) = nzr
    allocate (z(mc, nzr), w(mc, nzr)); w = 0.0_dp
    mc8 = mc; dd8 = dd
    do ir = 1, b%ngrp
      cp = b%gcp(ir); npq = nq - 2 * b%gn(ir) - b%gl(ir)
      associate (pb => tw%lev(n - 1)%c(cp)%b(npq))
        pn = pb%nrow; gd = pb%ncol
        call scipy_dgemm_64('T', 'T', mc8, pn, gd, 1.0_dp, x(b%goff(ir) + 1, 1), dd8, pb%B, pn, 0.0_dp, z(1, zoff(ir) + 1), mc8)
      end associate
    end do
    do ip = 1, npc
      nk = pcs(ip)%nk; ngam = pcs(ip)%ngam
      allocate (tx(mc, ngam, nk), tz(mc, ngam, nk))
      do k = 1, nk
        ir = pcs(ip)%kr(k); cp = b%gcp(ir); npq = nq - 2 * b%gn(ir) - b%gl(ir)
        r0 = zoff(ir) + tw%lev(n - 1)%c(cp)%b(npq)%goff(pcs(ip)%kq(k))
        tx(:, :, k) = z(:, r0 + 1:r0 + ngam)
      end do
      call scipy_dgemm_64('N', 'N', int(ngam, i8) * mc8, int(nk, i8), int(nk, i8), 1.0_dp, tx, int(ngam, i8) * mc8, &
                          pcs(ip)%r, int(nk, i8), 0.0_dp, tz, int(ngam, i8) * mc8)
      do k = 1, nk
        ir = pcs(ip)%kr(k); cp = b%gcp(ir); npq = nq - 2 * b%gn(ir) - b%gl(ir)
        r0 = zoff(ir) + tw%lev(n - 1)%c(cp)%b(npq)%goff(pcs(ip)%kq(k))
        w(:, r0 + 1:r0 + ngam) = tz(:, :, k)
      end do
      deallocate (tx, tz)
    end do
    deallocate (z)
    do ir = 1, b%ngrp
      cp = b%gcp(ir); npq = nq - 2 * b%gn(ir) - b%gl(ir)
      associate (pb => tw%lev(n - 1)%c(cp)%b(npq))
        pn = pb%nrow; gd = pb%ncol
        call scipy_dgemm_64('T', 'T', gd, mc8, pn, 1.0_dp, pb%B, pn, w(1, zoff(ir) + 1), mc8, 0.0_dp, px(b%goff(ir) + 1, 1), dd8)
      end associate
    end do
  end subroutine apply_p
end module xexch
