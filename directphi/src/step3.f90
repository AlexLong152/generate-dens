!> The space V of the amplitudes Phi_n of a nucleus of A nucleons (n = 3 for 6Li; any n <= A), the successor step
!> S: Phi_n -> Phi_(n+1), its transpose, and the cluster Hamiltonian h_n x 1 acting on the active nucleons.
!>
!> The step is split into units (spectator frame (s', N_s'), active block (a, N_a)), run in parallel, largest first;
!> every thread adds into its own copy of the output vector (s_apply, st_apply).  The transpose S^T has the same
!> coefficients, contracted with the two tables in the opposite direction.  Vectors of V and of the space W of
!> Phi_(n+1) are flat arrays; the input is unpacked into a phiset (vs_unpack).  qrows_apply applies Q = S^T S
!> with the step taken to the rows of level n + 1 only (kept coefficients, ctx_cache).
!>
!> Step n -> n + 1 (the successor S, then one coupling):
!>   1. the spectator state is expanded with its table of fractional parentage, s = [s' x y], y: nucleon with the
!>      momentum u (dimensionless) relative to s';
!>   2. recoupling [(J_s' j_y) J_s, G] J -> [J_s', (j_y G) G'] J and [(l_u 1/2) j_y, (l_v J_a) G] G' ->
!>      [(l_u l_v) Lambda, (1/2 J_a) Sigma] G';
!>   3. rotation of the two momenta, (w, z) = R(beta) (u, v), cos(beta) = sqrt(n (A-n-1) / ((n+1) (A-n))),
!>      sin(beta) = sqrt(A / ((n+1) (A-n))): w is the momentum of y in the c.m. frame of a + y, z the momentum of
!>      a + y in the c.m. frame;
!>   4. recoupling to [l_z, (J_a (l_w 1/2) j_w) J_a'] G', isospin [(T_s' 1/2) T_s, T_a] T -> [T_s', (T_a 1/2) T_a'] T;
!>   5. projection of [a x y] on the antisymmetric states of n + 1 nucleons with the table of level n + 1.
!> The norm is conserved exactly, because the nucleus is antisymmetric.
!>
!> Last spectator (A - n = 1): s' is level 0 of the tower and y the row of level 1, a nucleon without quanta
!> (jtower).  cos(beta) = 0, so that w = -v is the momentum of y relative to a, and z keeps the state without quanta:
!> Phi_A has no relative motion (phiamp).  The same operations 1 to 5 then give the expansion of the wave function in
!> [a x y].  No spectator (n = A): there is no step, and V is the space of the nucleus (stepctx%step = .false.).
module step3
  use kinds, only: dp, i8
  use ho_lib, only: tri, phase
  use jtower, only: jblock, tower, rotset, rot_make, w6, w9, hat, chan_dimn, bsel_right, piece, make_pieces, apply_a_ip, &
                    brows, sp, bs_mm
  use clusterop, only: dmat, topset, opblk_mm
  use phiamp, only: phiset, phi_alloc, phi_find
  use fastla, only: la_threads, scipy_dgemm_64
  use omp_lib, only: omp_get_max_threads
  implicit none
  private
  public :: ctx_cache, vspace, vs_make, vs_pack, vs_unpack, stepctx, ctx_make, s_apply, st_apply, h_apply, swap_apply, &
            qrows_apply

  !> A phiset used as the layout of flat vectors: sector k is x(off(k)+1 : off(k+1)), column major (d_a, d_s)
  type vspace
    type(phiset) :: ps                        !< labels of the sectors; their amplitudes after vs_unpack
    integer(i8) :: dim = 0                    !< length of the vectors
    integer(i8), allocatable :: off(:)        !< (number of sectors + 1)
  end type vspace

  !> Coefficients of one unit of the step for one (N, G') of the coupled pair, N: total number of quanta.  kin: incoming
  !> sectors of V (is, cs, N_s, group of the spectator table), kout: outgoing sectors of W (io, ca', N_a', group of the
  !> table of level n + 1).
  type upiece
    integer :: nk = 0, nkp = 0               !< number of incoming and of outgoing labels
    integer, allocatable :: kin(:, :), kout(:, :)   !< (4, nk), (4, nkp)
    real(dp), allocatable :: km(:, :)        !< (nkp, nk) coefficients
    real(sp), allocatable :: ks(:, :)        !< km rounded to single precision (ctx_cache with csingle); km then not kept
  end type upiece

  !> All coefficients of one unit
  type ucache
    integer :: np = 0                         !< number of pieces
    logical :: single = .false.               !< keep the coefficients in single precision (ks), set by ctx_cache
    type(upiece), allocatable :: p(:)         !< the first np elements are used
  end type ucache

  !> The exchange of the last two nucleons in the rows of one block of a product level (make_pieces of jtower)
  type pieceset
    integer :: np = 0                         !< number of pieces
    type(piece), allocatable :: p(:)          !< (np)
  end type pieceset

  !> W with the rows of the blocks of level n + 1 in place of their states (qrows_apply).  The sectors of one block
  !> (channel, quanta) are consecutive, so that a block is one matrix (rows of the block, columns of all its sectors).
  type rowspace
    integer :: nb = 0                               !< number of blocks
    integer, allocatable :: bc(:), bn(:), bord(:)   !< blocks (channel, quanta); order by work, largest first
    integer(i8), allocatable :: boff(:), bcol(:)    !< (nb+1) offsets of the blocks in the vector; (nb) their columns
    integer(i8), allocatable :: soff(:)             !< (sectors of W) offset of the sector in the vector
    integer(i8) :: dim = 0                          !< length of the vector
    type(pieceset), allocatable :: pc(:)            !< (nb) product level: pieces of P_(n,n+1) for the antisymmetriser
    type(rotset) :: rs                              !< product level: rotation of the last two nucleons (pieces)
  end type rowspace

  !> The step for one nucleus and one n: spaces, units, rotation and, after ctx_cache, the coefficients
  type stepctx
    integer :: twoJ = 0, par = 0, twoT = 0   !< the nucleus: 2J, parity (0: +, 1: -), 2T
    type(rotset) :: rs                       !< rotation (u, v) -> (w, z), angle -beta (ctx_make)
    type(vspace) :: v, w                     !< Phi_n and Phi_(n+1)
    logical :: step = .true.                 !< .false.: all nucleons are active, V is the space of the nucleus, no W
    integer :: nfr = 0, nact = 0             !< number of frames, of active blocks
    integer, allocatable :: frc(:), frn(:), acc(:), acn(:)   !< frames (s', N_s'), active blocks (a, N_a)
    integer :: nunit = 0                     !< number of units
    integer, allocatable :: ufr(:), uac(:), uord(:)   !< units (frame, active block), order largest first
    real(dp), allocatable :: ucost(:)                 !< estimate of the work of every unit
    logical :: cached = .false.              !< the coefficients are kept in uc
    type(ucache), allocatable :: uc(:)       !< (nunit) coefficients of the units (ctx_cache)
    type(rowspace) :: wr                     !< layout of W on the rows of level n + 1 (ctx_cache)
    integer, allocatable :: hgrp(:)          !< first sector of each group of V with equal (cs, N_s, n_r, l_r, G, ca); last: ns + 1
  end type stepctx
contains

  !> Space of the amplitudes with na active nucleons and (J, parity, T): its sectors and their offsets in one vector.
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

  !> Copies the vector x into the sectors of vs.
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

  !> Copies the sectors of vs into the vector x.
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

  !> Spaces V (n = nfrom) and W (n + 1) and the work lists.  tw%amax must be A; the tower needs the levels of the two
  !> clusters, n and A - n, and the levels n + 1 and A - n - 1 (the frames s').  For A = nfrom only V and the groups of
  !> h_apply are made (cx%step = .false.).
  subroutine ctx_make(tw, twoJ, par, twoT, cx, nfrom)
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoJ, par, twoT
    type(stepctx), intent(out) :: cx
    integer, intent(in), optional :: nfrom       !< the step is Phi_nfrom -> Phi_(nfrom+1); default 3
    integer :: na, ma, msp, csp, nsp, ca, naq, k, ng
    real(dp) :: beta
    na = 3; if (present(nfrom)) na = nfrom
    ma = tw%amax; msp = ma - na - 1
    if (msp < -1) error stop 'ctx_make: more active nucleons than nucleons'
    cx%twoJ = twoJ; cx%par = par; cx%twoT = twoT; cx%step = msp >= 0
    call vs_make(tw, na, twoJ, par, twoT, cx%v)
    call groups()
    if (.not. cx%step) return
    call vs_make(tw, na + 1, twoJ, par, twoT, cx%w)
    ! tan(beta) = sqrt(A / (n (A-n-1))).  The amplitude phi(u, v), written with (w, z) = R(beta) (u, v), is
    ! phi(R(-beta) (w, z)) = exp(-beta G) phi: the rotation has the angle -beta
    beta = atan2(sqrt(real(ma, dp)), sqrt(real(na * (ma - na - 1), dp)))
    call rot_make(cx%rs, -beta, tw%ntot, .false.)
    ! ---- frames (s', N_s'): the channels and quanta of level A - n - 1 with states; first an upper limit of their number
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
    ! ---- active blocks (a, N_a): the same for level n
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
          ! quanta left for the two momenta; the cost grows with the matrices (d_a, d_s') and with the number of labels,
          ! for which (eqm + 1)^3 is taken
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
      cx%ucost = cost(1:nu)
    end block
  contains

    !> groups of V sectors that differ only in N_a (h_n couples them); N_a is the last label of the sort key, so that they
    !> are consecutive
    subroutine groups()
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
    end subroutine groups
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
    ! sorted runs of the length w are merged in pairs until one is left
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
      ! with the kept coefficients, or computed again (dumc only fills the argument uc)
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

  !> Coefficients of all units, kept in cx%uc; afterwards s_apply and st_apply use them.  mbytes: their size in MB.
  subroutine ctx_cache(tw, cx, mbytes, mpieces, csingle)
    type(tower), intent(in) :: tw
    type(stepctx), intent(inout) :: cx
    real(dp), intent(out) :: mbytes
    real(dp), intent(out), optional :: mpieces   !< product level n + 1: size of its antisymmetrisers in MB
    logical, intent(in), optional :: csingle     !< keep the coefficients in single precision (ks in place of km)
    real(dp) :: dum(1)
    integer :: iu, j, ip
    integer(i8) :: nb
    allocate (cx%uc(cx%nunit))
    if (present(csingle)) cx%uc(:)%single = csingle
    !$omp parallel do schedule(dynamic, 1) private(j)
    do iu = 1, cx%nunit
      j = cx%uord(iu)
      call step_unit(tw, cx%twoJ, cx%par, cx%twoT, cx%v%ps, cx%w%ps, cx%rs, cx%frc(cx%ufr(j)), cx%frn(cx%ufr(j)), &
                     cx%acc(cx%uac(j)), cx%acn(cx%uac(j)), .false., dum, cx%w%off, .true., cx%uc(j))
    end do
    !$omp end parallel do
    ! size in bytes: 8 for a double, 4 for a single precision number and for an integer
    nb = 0
    do j = 1, cx%nunit
      do ip = 1, cx%uc(j)%np
        if (allocated(cx%uc(j)%p(ip)%km)) nb = nb + 8_i8 * size(cx%uc(j)%p(ip)%km, kind=i8)
        if (allocated(cx%uc(j)%p(ip)%ks)) nb = nb + 4_i8 * size(cx%uc(j)%p(ip)%ks, kind=i8)
        nb = nb + 4_i8 * (size(cx%uc(j)%p(ip)%kin, kind=i8) + size(cx%uc(j)%p(ip)%kout, kind=i8))
      end do
    end do
    mbytes = nb / 1048576.0_dp
    cx%cached = .true.
    call rows_make(tw, cx)
    if (present(mpieces)) then
      nb = 0
      if (allocated(cx%wr%pc)) then
        do j = 1, cx%wr%nb
          do ip = 1, cx%wr%pc(j)%np
            associate (p => cx%wr%pc(j)%p(ip))
              if (allocated(p%r)) nb = nb + 8_i8 * size(p%r, kind=i8)
              ! 16 bytes for an entry of am: value, index m and slot
              if (allocated(p%am_v)) nb = nb + 16_i8 * size(p%am_v, kind=i8) + 4_i8 * (size(p%pos, kind=i8) &
                                               + size(p%aoff, kind=i8) + size(p%soff, kind=i8) + size(p%sp, kind=i8)) &
                                               + 8_i8 * size(p%u, kind=i8)
            end associate
          end do
        end do
      end if
      mpieces = nb / 1048576.0_dp
    end if
  end subroutine ctx_cache

  !> Layout cx%wr of W on the rows of level n + 1: blocks, their columns and the offsets of the sectors.
  subroutine rows_make(tw, cx)
    type(tower), intent(in) :: tw
    type(stepctx), intent(inout) :: cx
    integer, allocatable :: idx(:, :)
    integer(i8), allocatable :: cur(:)
    real(dp), allocatable :: work(:)
    integer :: io, i, ib, n1, nb
    n1 = cx%w%ps%n
    ! numbers of the blocks (channel, quanta) in the order in which the sectors of W meet them
    allocate (idx(tw%lev(n1)%nch, 0:tw%ntot)); idx = 0
    nb = 0
    do io = 1, cx%w%ps%ns
      if (idx(cx%w%ps%lab(6, io), cx%w%ps%lab(7, io)) == 0) then
        nb = nb + 1; idx(cx%w%ps%lab(6, io), cx%w%ps%lab(7, io)) = nb
      end if
    end do
    associate (wr => cx%wr)
      wr%nb = nb
      allocate (wr%bc(nb), wr%bn(nb), wr%bord(nb), wr%boff(nb + 1), wr%bcol(nb), wr%soff(cx%w%ps%ns), cur(nb), work(nb))
      wr%bcol = 0
      ! a sector adds one column for every state (s', N_s') of its spectators
      do io = 1, cx%w%ps%ns
        i = idx(cx%w%ps%lab(6, io), cx%w%ps%lab(7, io))
        wr%bc(i) = cx%w%ps%lab(6, io); wr%bn(i) = cx%w%ps%lab(7, io)
        wr%bcol(i) = wr%bcol(i) + size(cx%w%ps%s(io)%m, 2)
      end do
      ! offsets of the blocks; work of the projection B (B^T X)
      wr%boff(1) = 0
      do i = 1, nb
        associate (b => tw%lev(n1)%c(wr%bc(i))%b(wr%bn(i)))
          wr%boff(i + 1) = wr%boff(i) + int(b%nrow, i8) * wr%bcol(i)
          work(i) = real(b%nrow, dp) * b%ncol * wr%bcol(i)
        end associate
      end do
      wr%dim = wr%boff(nb + 1)
      ! offset of every sector: after the columns (nrow elements each) that its block has already got from other sectors
      cur = 0
      do io = 1, cx%w%ps%ns
        i = idx(cx%w%ps%lab(6, io), cx%w%ps%lab(7, io))
        wr%soff(io) = wr%boff(i) + cur(i) * tw%lev(n1)%c(wr%bc(i))%b(wr%bn(i))%nrow
        cur(i) = cur(i) + size(cx%w%ps%s(io)%m, 2)
      end do
      call order_desc(work, wr%bord)
      ! product level: the exchange of the last two nucleons of every block, for its antisymmetriser
      if (nb > 0) then
        if (tw%lev(n1)%c(wr%bc(1))%b(wr%bn(1))%ident) then
          call rot_make(wr%rs, atan2(sqrt(real(n1 * (n1 - 2), dp)), 1.0_dp), tw%ntot, .true.)
          allocate (wr%pc(nb))
          !$omp parallel do private(ib, i) schedule(dynamic, 1)
          do ib = 1, nb
            i = wr%bord(ib)
            associate (c => tw%lev(n1)%c(wr%bc(i)))
              call make_pieces(tw, n1, c%twoJ, c%twoT, wr%bn(i), c%b(wr%bn(i)), wr%rs, wr%pc(i)%p, wr%pc(i)%np, &
                               compact=1)
            end associate
          end do
          !$omp end parallel do
        end if
      end if
    end associate
  end subroutine rows_make

  !> xb <- A xb for the rows of one block of a product level (A: antisymmetriser of the block, apply_a_ip of jtower,
  !> in place; rs: rotation of its compact pieces).  xb: a section of the flat vector, taken as the matrix (nr, m)
  subroutine block_anti(tw, n, nq, b, pc, rs, nr, m, xb)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, nq
    type(jblock), intent(in) :: b
    type(pieceset), intent(in) :: pc
    type(rotset), intent(in) :: rs
    integer(i8), intent(in) :: nr, m
    real(dp), intent(inout) :: xb(nr, m)
    call apply_a_ip(tw, n, nq, b, pc%p, pc%np, xb, rs)
  end subroutine block_anti

  !> y = Q x = S^T S x on V, with the kept coefficients (ctx_cache).  The step is taken to the rows of level n + 1,
  !> [a x nucleon]; there every block is projected on its antisymmetric states, X -> B (B^T X), as one matrix with
  !> the columns of all its sectors; then the transposed step.  The same Q as st_apply after s_apply; the table of a
  !> block is read twice in all, and not once for every unit that ends in the block.
  !> Level n + 1 as a product level (no table B): the projection is the antisymmetriser (1 - n P_(n,n+1))/(n + 1)
  !> itself, applied to the rows (block_anti).
  subroutine qrows_apply(tw, cx, x, y)
    type(tower), intent(in) :: tw
    type(stepctx), intent(inout) :: cx
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: y(:)
    real(dp), allocatable :: xr(:), t(:, :), acost(:)
    real(dp) :: dum(1)
    integer :: iu, j, ib, i, nth, n1
    integer, allocatable :: aoff(:), alist(:), aord(:), cur(:)
    integer(i8) :: nr, nc, m
    if (.not. cx%cached) error stop 'qrows_apply: needs the coefficients of the step (ctx_cache)'
    ! units by active block, in the order of their cost; the blocks by the sum of these costs
    allocate (aoff(cx%nact + 1), alist(cx%nunit), aord(cx%nact), cur(cx%nact), acost(cx%nact))
    cur = 0; acost = 0.0_dp
    do iu = 1, cx%nunit
      j = cx%uord(iu); i = cx%uac(j); cur(i) = cur(i) + 1; acost(i) = acost(i) + cx%ucost(j)
    end do
    ! alist(aoff(i)+1 .. aoff(i+1)): the units of the active block i
    aoff(1) = 0
    do i = 1, cx%nact
      aoff(i + 1) = aoff(i) + cur(i)
    end do
    cur = 0
    do iu = 1, cx%nunit
      j = cx%uord(iu); i = cx%uac(j); cur(i) = cur(i) + 1; alist(aoff(i) + cur(i)) = j
    end do
    call order_desc(acost, aord)
    nth = omp_get_max_threads(); call la_threads(1)
    n1 = cx%w%ps%n
    call vs_unpack(cx%v, x)
    allocate (xr(cx%wr%dim))
    ! the stages follow each other in one parallel region; every loop ends with a barrier, so that xr is complete
    !$omp parallel private(iu, j, ib, i, nr, nc, m, t)
    !$omp do schedule(static)
    do ib = 1, cx%wr%nb
      xr(cx%wr%boff(ib) + 1:cx%wr%boff(ib + 1)) = 0.0_dp
    end do
    !$omp end do
    ! no two units write to the same element of xr: the frame fixes the columns (sectors), the active block the rows
    !$omp do schedule(dynamic, 1)
    do iu = 1, cx%nunit
      j = cx%uord(iu)
      call unit_rows(tw, cx%uc(j), cx%wr, cx%frc(cx%ufr(j)), cx%frn(cx%ufr(j)), cx%acc(cx%uac(j)), cx%acn(cx%uac(j)), &
                     cx%v%ps, .false., xr, dum, cx%v%off)
    end do
    !$omp end do
    ! projection of every block on its antisymmetric states, in place
    !$omp do schedule(dynamic, 1)
    do ib = 1, cx%wr%nb
      i = cx%wr%bord(ib)
      associate (b => tw%lev(n1)%c(cx%wr%bc(i))%b(cx%wr%bn(i)))
        nr = b%nrow; nc = b%ncol; m = cx%wr%bcol(i)
        if (b%ident) then
          call block_anti(tw, n1, cx%wr%bn(i), b, cx%wr%pc(i), cx%wr%rs, nr, m, xr(cx%wr%boff(i) + 1:cx%wr%boff(i + 1)))
        else
          allocate (t(nc, m))
          if (allocated(b%Bs)) then
            ! single-precision table: t = B^T xb, xb = B t with the rows of B converted in chunks
            call bs_mm(b, 'T', m, 1.0_dp, xr(cx%wr%boff(i) + 1:cx%wr%boff(i + 1)), nr, 0.0_dp, t, nc)
            call bs_mm(b, 'N', m, 1.0_dp, t, nc, 0.0_dp, xr(cx%wr%boff(i) + 1:cx%wr%boff(i + 1)), nr)
          else
            call block_proj(b%B, nr, nc, m, t, xr(cx%wr%boff(i) + 1:cx%wr%boff(i + 1)))
          end if
          deallocate (t)
        end if
      end associate
    end do
    !$omp end do
    ! transposed step: the units of one active block (a, N_a) write to the sectors of V with that block only, so that
    ! the active blocks run in parallel into y itself, without a copy of V for every thread
    !$omp do schedule(static)
    do ib = 1, cx%v%ps%ns
      y(cx%v%off(ib) + 1:cx%v%off(ib + 1)) = 0.0_dp
    end do
    !$omp end do
    !$omp do schedule(dynamic, 1)
    do ib = 1, cx%nact
      i = aord(ib)
      do iu = aoff(i) + 1, aoff(i + 1)
        j = alist(iu)
        call unit_rows(tw, cx%uc(j), cx%wr, cx%frc(cx%ufr(j)), cx%frn(cx%ufr(j)), cx%acc(cx%uac(j)), &
                       cx%acn(cx%uac(j)), cx%v%ps, .true., xr, y, cx%v%off)
      end do
    end do
    !$omp end do
    !$omp end parallel
    call la_threads(nth)
  end subroutine qrows_apply

  !> xb <- B (B^T xb) for the rows of one block of level n + 1 (bm: its matrix B, nr x nc; xb: nr x m; t: nc x m work)
  subroutine block_proj(bm, nr, nc, m, t, xb)
    integer(i8), intent(in) :: nr, nc, m
    real(dp), intent(in) :: bm(nr, nc)
    real(dp), intent(out) :: t(nc, m)
    real(dp), intent(inout) :: xb(nr, m)
    call scipy_dgemm_64('T', 'N', nc, m, nr, 1.0_dp, bm, nr, xb, nr, 0.0_dp, t, nc)
    call scipy_dgemm_64('N', 'N', nr, m, nc, 1.0_dp, bm, nr, t, nc, 0.0_dp, xb, nr)
  end subroutine block_proj

  !> B(g0+1 : g0+nr, :)^T y for the matrix B of the block b (kept in double or in single precision; not for a product
  !> level, which has no B: only qrows_apply takes it as level n + 1)
  function bsel_left(b, g0, nr, y) result(x)
    type(jblock), intent(in) :: b
    integer, intent(in) :: g0, nr
    real(dp), intent(in) :: y(:, :)
    real(dp), allocatable :: x(:, :)
    if (allocated(b%Bs)) then
      x = matmul(transpose(brows(b, g0, nr)), y)
    else
      x = matmul(transpose(b%B(g0 + 1:g0 + nr, :)), y)
    end if
  end function bsel_left

  !> B(g0+1 : g0+nr, :) m for the matrix B of the block b (kept in double or in single precision; no product level)
  function bsel_rows(b, g0, nr, m) result(x)
    type(jblock), intent(in) :: b
    integer, intent(in) :: g0, nr
    real(dp), intent(in) :: m(:, :)
    real(dp), allocatable :: x(:, :)
    if (allocated(b%Bs)) then
      x = matmul(brows(b, g0, nr), m)
    else
      x = matmul(b%B(g0 + 1:g0 + nr, :), m)
    end if
  end function bsel_rows

  !> Coefficient (kp, k) of a piece of the step, from km or from its single-precision copy ks
  pure real(dp) function kmv(pc, kp, k)
    type(upiece), intent(in) :: pc
    integer, intent(in) :: kp, k
    if (allocated(pc%km)) then
      kmv = pc%km(kp, k)
    else
      kmv = real(pc%ks(kp, k), dp)
    end if
  end function kmv

  !> One unit with its stored coefficients between V and the rows of level n + 1 (layout wr, vector xr).
  !> adj = .false.: xr += (step of pin) on the rows of the unit;  adj = .true.: buf (V, layout boff) += transposed step
  !> of xr.  As unit_apply without the table of level n + 1.  The unit: frame (csp, nsp), active block (ca, naq); pin: the
  !> unpacked vector of V (its amplitudes are read with adj = .false. only).
  subroutine unit_rows(tw, uc, wr, csp, nsp, ca, naq, pin, adj, xr, buf, boff)
    type(tower), intent(in) :: tw
    type(ucache), intent(in) :: uc
    type(rowspace), intent(in) :: wr
    integer, intent(in) :: csp, nsp, ca, naq
    type(phiset), intent(in) :: pin
    logical, intent(in) :: adj
    real(dp), intent(inout) :: xr(:), buf(:)
    integer(i8), intent(in) :: boff(:)
    integer :: na, ms, msp, ip, k, kp, is, da, dsp, g0, c
    real(dp) :: cf
    integer(i8) :: o, nr
    real(dp), allocatable :: xx(:, :, :), yy(:, :)
    na = pin%n; ms = tw%amax - na; msp = ms - 1
    dsp = chan_dimn(tw%lev(msp)%c(csp), nsp); da = chan_dimn(tw%lev(na)%c(ca), naq)
    allocate (yy(da, dsp))
    do ip = 1, uc%np
      associate (pc => uc%p(ip))
        if (.not. adj) then
          allocate (xx(da, dsp, pc%nk))
          ! spectators on the rows [s' x y] of their table: xx(a, s', k) = sum_s Phi_k(a, s) B(s' y, s)
          do k = 1, pc%nk
            associate (bs => tw%lev(ms)%c(pc%kin(2, k))%b(pc%kin(3, k)))
              g0 = bs%goff(pc%kin(4, k))
              call bsel_right(bs, g0, dsp, pin%s(pc%kin(1, k))%m, xx(:, :, k))
            end associate
          end do
          ! outgoing sector kp: coefficients times xx, on the rows [a x y] of its block
          do kp = 1, pc%nkp
            yy = 0.0_dp
            do k = 1, pc%nk
              cf = kmv(pc, kp, k); if (cf /= 0.0_dp) yy = yy + cf * xx(:, :, k)
            end do
            associate (ba => tw%lev(na + 1)%c(pc%kout(2, kp))%b(pc%kout(3, kp)))
              g0 = ba%goff(pc%kout(4, kp)); nr = ba%nrow
            end associate
            ! column c of the sector (state c of the frame), rows g0+1 .. g0+da of the group (states of a)
            do c = 1, dsp
              o = wr%soff(pc%kout(1, kp)) + (c - 1) * nr + g0
              xr(o + 1:o + da) = xr(o + 1:o + da) + yy(:, c)
            end do
          end do
        else
          allocate (xx(da, dsp, pc%nkp))
          ! transpose: the rows of the outgoing sectors are read, then yy (sum over kp) goes back with B to the states s
          do kp = 1, pc%nkp
            associate (ba => tw%lev(na + 1)%c(pc%kout(2, kp))%b(pc%kout(3, kp)))
              g0 = ba%goff(pc%kout(4, kp)); nr = ba%nrow
            end associate
            do c = 1, dsp
              o = wr%soff(pc%kout(1, kp)) + (c - 1) * nr + g0
              xx(:, c, kp) = xr(o + 1:o + da)
            end do
          end do
          do k = 1, pc%nk
            yy = 0.0_dp
            do kp = 1, pc%nkp
              cf = kmv(pc, kp, k); if (cf /= 0.0_dp) yy = yy + cf * xx(:, :, kp)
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
  end subroutine unit_rows

  !> Contraction of one unit, frame (csp, nsp) and active block (ca, naq), with its stored coefficients.
  !> adj = .false.: buf (W, layout boff) += S pin;  adj = .true.: buf (V, layout boff) += S^T pout.
  subroutine unit_apply(tw, uc, csp, nsp, ca, naq, pin, pout, adj, buf, boff)
    type(tower), intent(in) :: tw
    type(ucache), intent(in) :: uc
    integer, intent(in) :: csp, nsp, ca, naq
    type(phiset), intent(in) :: pin, pout
    logical, intent(in) :: adj
    real(dp), intent(inout) :: buf(:)
    integer(i8), intent(in) :: boff(:)
    integer :: na, ms, msp, ip, k, kp, is, io, da, dsp, g0
    real(dp) :: cf
    real(dp), allocatable :: xx(:, :, :), yy(:, :)
    na = pin%n; ms = tw%amax - na; msp = ms - 1
    dsp = chan_dimn(tw%lev(msp)%c(csp), nsp); da = chan_dimn(tw%lev(na)%c(ca), naq)
    allocate (yy(da, dsp))
    do ip = 1, uc%np
      associate (pc => uc%p(ip))
        if (.not. adj) then
          allocate (xx(da, dsp, pc%nk))
          ! operation 1: spectators on the rows [s' x y] of their table, xx(a, s', k)
          do k = 1, pc%nk
            associate (bs => tw%lev(ms)%c(pc%kin(2, k))%b(pc%kin(3, k)))
              g0 = bs%goff(pc%kin(4, k))
              call bsel_right(bs, g0, dsp, pin%s(pc%kin(1, k))%m, xx(:, :, k))
            end associate
          end do
          ! operations 2 to 4 with the coefficients, 5: projection with the table of level n + 1
          do kp = 1, pc%nkp
            yy = 0.0_dp
            do k = 1, pc%nk
              cf = kmv(pc, kp, k); if (cf /= 0.0_dp) yy = yy + cf * xx(:, :, k)
            end do
            io = pc%kout(1, kp)
            associate (ba => tw%lev(na + 1)%c(pc%kout(2, kp))%b(pc%kout(3, kp)))
              g0 = ba%goff(pc%kout(4, kp))
              buf(boff(io) + 1:boff(io + 1)) = buf(boff(io) + 1:boff(io + 1)) &
                + reshape(bsel_left(ba, g0, da, yy), [boff(io + 1) - boff(io)])
            end associate
          end do
        else
          allocate (xx(da, dsp, pc%nkp))
          ! transpose: states of level n + 1 on their rows [a x y], coefficients, states of the spectators
          do kp = 1, pc%nkp
            associate (ba => tw%lev(na + 1)%c(pc%kout(2, kp))%b(pc%kout(3, kp)))
              g0 = ba%goff(pc%kout(4, kp))
              xx(:, :, kp) = bsel_rows(ba, g0, da, pout%s(pc%kout(1, kp))%m)
            end associate
          end do
          do k = 1, pc%nk
            yy = 0.0_dp
            do kp = 1, pc%nkp
              cf = kmv(pc, kp, k); if (cf /= 0.0_dp) yy = yy + cf * xx(:, :, kp)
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
      if (allocated(bs%Bs)) then
        buf(boff0 + 1:boff1) = buf(boff0 + 1:boff1) + reshape(matmul(yy, brows(bs, g0, dsp)), [boff1 - boff0])
      else
        buf(boff0 + 1:boff1) = buf(boff0 + 1:boff1) + reshape(matmul(yy, bs%B(g0 + 1:g0 + dsp, :)), [boff1 - boff0])
      end if
    end if
  end subroutine add_spec

  !> y = fac (h x 1) x on V, h symmetric and kept as upper triangles of blocks (N_a, N_a') per channel (topset):
  !> h acts on the active index between the sectors of a group, which differ only in N_a.  The truncation
  !> N_a + N_s + 2 n_r + l_r <= ntot is that of V.  Two cases by the level of h:
  !>   h%n = n (h_3, or the lifted operator h_n of op_lift_tri): y_i += fac h(N_i, N_j) x_j for N_i <= N_j, and the
  !>                transposed block gives y_j += fac h(N_i, N_j)^T x_i.
  !>   h%n = n - 1: the last lift is not made, h_n = B^T (h_(n-1) x 1) B with the table B of level n is applied as
  !>                u_j = B x_j (rows [state of n - 1 nucleons] x [nucleon]), w_i = sum_j (h_(n-1) x 1) u_j,
  !>                y_i = fac B^T w_i; fac then contains the factor n/(A - n + 1) of the lift.
  subroutine h_apply(tw, cx, h, fac, x, y)
    type(tower), intent(in) :: tw
    type(stepctx), intent(in) :: cx
    type(topset), intent(in) :: h
    real(dp), intent(in) :: fac, x(*)
    real(dp), intent(inout) :: y(*)
    integer :: ig, ki, kj, ca, ni, nj, na
    integer(i8) :: da, ds, db
    integer :: nth
    integer(i8) :: q0, q1, qc
    real(dp), allocatable :: hb(:, :)
    na = cx%v%ps%n
    if (h%n /= na .and. h%n /= na - 1) error stop 'h_apply: operator of neither level n nor n - 1'
    nth = omp_get_max_threads(); call la_threads(1)
    ! every group has its own sectors of y, so that the threads need no copies
    !$omp parallel do schedule(dynamic, 1) private(ki, kj, ca, da, ds, db, ni, nj, hb, q0, q1, qc)
    do ig = 1, size(cx%hgrp) - 1
      do ki = cx%hgrp(ig), cx%hgrp(ig + 1) - 1
        y(cx%v%off(ki) + 1:cx%v%off(ki + 1)) = 0.0_dp
      end do
      if (h%n == na - 1) then
        call lazy_group(cx%hgrp(ig), cx%hgrp(ig + 1) - 1)
        cycle
      end if
      do ki = cx%hgrp(ig), cx%hgrp(ig + 1) - 1
        ca = cx%v%ps%lab(6, ki); ni = cx%v%ps%lab(7, ki)
        da = size(cx%v%ps%s(ki)%m, 1); ds = size(cx%v%ps%s(ki)%m, 2)
        do kj = cx%hgrp(ig), cx%hgrp(ig + 1) - 1
          nj = cx%v%ps%lab(7, kj)
          ! only the blocks N_i <= N_j are kept: each gives a part of y_i and, transposed, of y_j
          if (nj < ni) cycle
          db = size(cx%v%ps%s(kj)%m, 1)
          if (allocated(h%c(ca)%b(ni, nj)%s)) then
            ! single-precision h: the rows of the block in chunks, each converted to double precision for its two products
            qc = max(1_i8, 262144_i8 / max(1_i8, db))
            do q0 = 0, da - 1, qc
              q1 = min(da, q0 + qc)
              hb = real(h%c(ca)%b(ni, nj)%s(q0 + 1:q1, :), dp)
              call scipy_dgemm_64('N', 'N', q1 - q0, ds, db, fac, hb, q1 - q0, x(cx%v%off(kj) + 1), db, 1.0_dp, &
                                  y(cx%v%off(ki) + 1 + q0), da)
              if (nj > ni) call scipy_dgemm_64('T', 'N', db, ds, q1 - q0, fac, hb, q1 - q0, x(cx%v%off(ki) + 1 + q0), da, &
                                               1.0_dp, y(cx%v%off(kj) + 1), db)
            end do
            cycle
          end if
          call scipy_dgemm_64('N', 'N', da, ds, db, fac, h%c(ca)%b(ni, nj)%m, da, x(cx%v%off(kj) + 1), db, &
                              1.0_dp, y(cx%v%off(ki) + 1), da)
          if (nj > ni) call scipy_dgemm_64('T', 'N', db, ds, da, fac, h%c(ca)%b(ni, nj)%m, da, x(cx%v%off(ki) + 1), da, &
                                           1.0_dp, y(cx%v%off(kj) + 1), db)
        end do
      end do
    end do
    !$omp end parallel do
    call la_threads(nth)
  contains

    !> Sectors k0 .. k1 of one group with h_n = B^T (h_(n-1) x 1) B; ch: their active channel, dsg: columns (spectators)
    subroutine lazy_group(k0, k1)
      integer, intent(in) :: k0, k1
      type(dmat), allocatable :: u(:), w(:)
      integer :: i, j, g, gp, cp, ch, n_i, n_j
      integer(i8) :: dsg
      ch = cx%v%ps%lab(6, k0); dsg = size(cx%v%ps%s(k0)%m, 2)
      allocate (u(k0:k1), w(k0:k1))
      associate (c => tw%lev(na)%c(ch))
        ! u_i = B x_i on the rows [state of n - 1 nucleons] x [nucleon]
        do i = k0, k1
          associate (bb => c%b(cx%v%ps%lab(7, i)))
            allocate (u(i)%m(bb%nrow, dsg), w(i)%m(bb%nrow, dsg)); w(i)%m = 0.0_dp
            if (allocated(bb%Bs)) then
              call bs_mm(bb, 'N', dsg, 1.0_dp, x(cx%v%off(i) + 1), int(bb%ncol, i8), 0.0_dp, u(i)%m, int(bb%nrow, i8))
            else
              call scipy_dgemm_64('N', 'N', int(bb%nrow, i8), dsg, int(bb%ncol, i8), 1.0_dp, bb%B, int(bb%nrow, i8), &
                                  x(cx%v%off(i) + 1), int(bb%ncol, i8), 0.0_dp, u(i)%m, int(bb%nrow, i8))
            end if
          end associate
        end do
        ! w_i = sum_j (h_(n-1) x 1) u_j: between row groups with the same parent channel and the same state of the nucleon,
        ! from the parents with N_j - 2 n_x - l_x quanta to those with N_i - 2 n_x - l_x
        do i = k0, k1
          n_i = cx%v%ps%lab(7, i)
          do j = k0, k1
            n_j = cx%v%ps%lab(7, j)
            associate (bb => c%b(n_i), bk => c%b(n_j))
              do gp = 1, bb%ngrp
                do g = 1, bk%ngrp
                  if (bk%gcp(g) /= bb%gcp(gp) .or. bk%gn(g) /= bb%gn(gp) .or. bk%gl(g) /= bb%gl(gp) &
                      .or. bk%gj(g) /= bb%gj(gp)) cycle
                  cp = bk%gcp(g)
                  call opblk_mm(h%c(cp), n_i - 2 * bb%gn(gp) - bb%gl(gp), n_j - 2 * bk%gn(g) - bk%gl(g), &
                                int(bb%gdim(gp), i8), dsg, int(bk%gdim(g), i8), u(j)%m(bk%goff(g) + 1, 1), &
                                int(bk%nrow, i8), w(i)%m(bb%goff(gp) + 1, 1), int(bb%nrow, i8))
                end do
              end do
            end associate
          end do
        end do
        ! y_i = fac B^T w_i
        do i = k0, k1
          associate (bb => c%b(cx%v%ps%lab(7, i)))
            if (allocated(bb%Bs)) then
              call bs_mm(bb, 'T', dsg, fac, w(i)%m, int(bb%nrow, i8), 0.0_dp, y(cx%v%off(i) + 1), int(bb%ncol, i8))
            else
              call scipy_dgemm_64('T', 'N', int(bb%ncol, i8), dsg, int(bb%nrow, i8), fac, bb%B, int(bb%nrow, i8), &
                                  w(i)%m, int(bb%nrow, i8), 0.0_dp, y(cx%v%off(i) + 1), int(bb%ncol, i8))
            end if
          end associate
        end do
      end associate
    end subroutine lazy_group
  end subroutine h_apply

  !> y = W x on V for A = 2 n: the exchange of the active cluster with the spectators as a whole.  The sector
  !> (cs, N_s, n_r, l_r, G, ca, N_a) goes to the sectors (ca, N_a, n_r, l_r, G', cs, N_s), transposed, with the factor
  !>   (-1)^(l_r + T_s + T_a - T) hat(G) hat(G') {J_s l_r G'; J_a J G}:
  !> the relative momentum changes its sign, and [J_s, (l_r J_a) G] J is recoupled to [J_a, (l_r J_s) G'] J.
  !> W^2 = 1, W commutes with Q, and W = (-1)^(n + k) on the representation [2^k 1^(A-2k)] of S_A, so that
  !> W = (-1)^n on the antisymmetric states of the nucleus.
  subroutine swap_apply(tw, cx, x, y)
    type(tower), intent(in) :: tw
    type(stepctx), intent(in) :: cx
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: y(:)
    integer :: k, kp, na, cs, ca, lr, twog, twogp, twoJs, twoJa, i, j
    integer(i8) :: da, ds, o, op
    real(dp) :: c
    na = cx%v%ps%n
    if (tw%amax /= 2 * na) error stop 'swap_apply: the two clusters must have the same number of nucleons'
    !$omp parallel do schedule(dynamic, 16) private(k, cs, ca, lr, twog, twogp, twoJs, twoJa, i, j, da, ds, o, op, c)
    do kp = 1, cx%v%ps%ns
      ! the sector kp = (ca, N_a, n_r, l_r, G', cs, N_s) receives the sectors k = (cs, N_s, n_r, l_r, G, ca, N_a)
      ca = cx%v%ps%lab(1, kp); cs = cx%v%ps%lab(6, kp); lr = cx%v%ps%lab(4, kp); twogp = cx%v%ps%lab(5, kp)
      twoJa = tw%lev(na)%c(ca)%twoJ; twoJs = tw%lev(na)%c(cs)%twoJ
      op = cx%v%off(kp)
      ds = size(cx%v%ps%s(kp)%m, 1, kind=i8); da = size(cx%v%ps%s(kp)%m, 2, kind=i8)   ! the sectors k are (da, ds)
      y(op + 1:cx%v%off(kp + 1)) = 0.0_dp
      do twog = abs(twoJs - cx%twoJ), twoJs + cx%twoJ, 2
        k = phi_find(cx%v%ps, cs, cx%v%ps%lab(7, kp), cx%v%ps%lab(3, kp), lr, twog, ca, cx%v%ps%lab(2, kp))
        if (k == 0) cycle
        c = phase(lr + (tw%lev(na)%c(cs)%twoT + tw%lev(na)%c(ca)%twoT - cx%twoT) / 2) * hat(twog) * hat(twogp) &
            * w6(twoJs, 2 * lr, twogp, twoJa, cx%twoJ, twog)
        if (c == 0.0_dp) cycle
        o = cx%v%off(k)
        do i = 1, int(da)
          do j = 1, int(ds)
            y(op + j + (i - 1) * ds) = y(op + j + (i - 1) * ds) + c * x(o + i + (j - 1) * da)
          end do
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine swap_apply

  !> One unit of the step: the operations 1 to 5 of the header for one spectator frame (s' = csp, N_s' = nsp) and one
  !> active block (a = ca, N_a = naq).  adj = .false.: buf (W) += S pin on the sectors of the unit;  adj = .true.:
  !> buf (V) += S^T pout.  rs: rotation of the two momenta (ctx_make); uc: the stored coefficients (build = .true.).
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
    ! ms spectators before the step, msp after it
    na = pin%n; ma = tw%amax; ms = ma - na
    msp = ms - 1; ntot = tw%ntot
    twoJsp = tw%lev(msp)%c(csp)%twoJ; twoTsp = tw%lev(msp)%c(csp)%twoT
    dsp = chan_dimn(tw%lev(msp)%c(csp), nsp)
    if (dsp == 0) return
    twoJa = tw%lev(na)%c(ca)%twoJ; twoTa = tw%lev(na)%c(ca)%twoT
    da = chan_dimn(tw%lev(na)%c(ca), naq)
    if (da == 0) return
    ! nqa: total quanta N; eq: quanta of the two momenta, the same for (u, v) and (w, z); gp2 = 2 G'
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
                  ! the parent of the group must have N_s' quanta; v takes what u leaves of eq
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
                    ! for A = n + 1 only n_z = l_z = 0 exists in W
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
        ! ---- coefficients km(kp, k) = c1 [isospin] sum_m c4(m, kp) e_Lambda(kp, k) c2(m, k),
        !      m = 2 Lambda + isg + 1, Sigma = J_a - 1/2 + isg
        mm = 2 * (eq + 1)
        allocate (c1(nk), c2(mm, nk), c4(mm, nkp), posk(0:eq, nk), posp(0:eq, nkp), km(nkp, nk))
        c2 = 0.0_dp; c4 = 0.0_dp; posk = 0; posp = 0
        ! c1: [(J_s' j_y) J_s, G] J -> [J_s', (j_y G) G'] J;  c2: [(l_u 1/2) j_y, (l_v J_a) G] G' ->
        ! [(l_u l_v) Lambda, (1/2 J_a) Sigma] G';  posk: position of (n_u l_u, n_v l_v) in e_Lambda, 0 if Lambda is not allowed
        do k = 1, nk
          cs = ki(2, k); lu = ki(6, k); jy = ki(7, k)
          lv = ki(9, k); twog = ki(10, k)
          twoJs = tw%lev(ms)%c(cs)%twoJ
          c1(k) = phase((twoJsp + jy + twog + twoJ) / 2) * hat(twoJs) * hat(gp2) * w6(twoJsp, jy, twoJs, twog, twoJ, gp2)
          do lam = abs(lu - lv), min(lu + lv, eq)
            posk(lam, k) = rs%r(eq, lam)%idx(ki(5, k), lu, lv)
            if (posk(lam, k) == 0) error stop 'step_unit: orbital state not found (in)'
            do isg = 0, 1
              twosg = twoJa - 1 + 2 * isg
              if (twosg < 0) cycle
              if (.not. tri(2 * lam, twosg, gp2)) cycle
              c2(2 * lam + isg + 1, k) = hat(jy) * hat(twog) * hat(2 * lam) * hat(twosg) &
                * w9(2 * lu, 1, jy, 2 * lv, twoJa, twog, 2 * lam, twosg, gp2)
            end do
          end do
        end do
        ! c4: [(l_w l_z) Lambda, (1/2 J_a) Sigma] G' -> [l_z, (J_a (l_w 1/2) j_w) J_a'] G';  posp: as posk for (w, z)
        do kp = 1, nkp
          cap = pi_(2, kp); lw = pi_(6, kp); jw = pi_(7, kp); lz = pi_(9, kp)
          twoJap = tw%lev(na + 1)%c(cap)%twoJ
          do lam = abs(lw - lz), min(lw + lz, eq)
            posp(lam, kp) = rs%r(eq, lam)%idx(pi_(5, kp), lw, lz)
            if (posp(lam, kp) == 0) error stop 'step_unit: orbital state not found (out)'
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
        ! isospin [(T_s' 1/2) T_s, T_a] T -> [T_s', (T_a 1/2) T_a'] T, and the sum over Lambda and Sigma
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
        ! ---- store the coefficients; uc%p is doubled when it is full
        if (build) then
          if (.not. allocated(uc%p)) allocate (uc%p(8))
          if (uc%np == size(uc%p)) then
            allocate (tmpp(2 * uc%np)); tmpp(1:uc%np) = uc%p(1:uc%np); call move_alloc(tmpp, uc%p)
          end if
          uc%np = uc%np + 1
          associate (pc => uc%p(uc%np))
            pc%nk = nk; pc%nkp = nkp
            allocate (pc%kin(4, nk), pc%kout(4, nkp))
            pc%kin = ki([1, 2, 3, 4], 1:nk); pc%kout = pi_([1, 2, 3, 4], 1:nkp)
            if (uc%single) then
              pc%ks = real(km, sp)
            else
              pc%km = km
            end if
          end associate
          deallocate (c1, c2, c4, posk, posp, km)
          cycle
        end if
        ! ---- contraction with the two tables of fractional parentage
        if (.not. adj) then
          allocate (xx(da, dsp, nk), yy(da, dsp))
          ! xx(a, s', k): sector k on the rows of the spectator table;  yy: sum over k for the sector kp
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
                + reshape(bsel_left(ba, ba%goff(pi_(4, kp)), da, yy), [boff(io + 1) - boff(io)])
            end associate
          end do
        else
          allocate (xx(da, dsp, nkp), yy(da, dsp))
          ! transpose: xx(a, s', kp) from the table of level n + 1;  yy: sum over kp for the sector k
          do kp = 1, nkp
            associate (ba => tw%lev(na + 1)%c(pi_(2, kp))%b(pi_(3, kp)))
              xx(:, :, kp) = bsel_rows(ba, ba%goff(pi_(4, kp)), da, pout%s(pi_(1, kp))%m)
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
