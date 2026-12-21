!> Reduced two-nucleon densities R^{K L k} in the oscillator basis of the pair: reading a file (rd_read), the pair
!> transformation U_2 of the SRG (rd_pairu), the values on a momentum mesh (rd_momentum), and the factors that turn
!> them into the entries of the density (geom, isof).
!>
!> Pair states: (n (l s) j t), n the oscillator number of the relative momentum p = (k_1 - k_2)/2; the basis functions
!> are Y_lm of the momentum direction without factors i^l (ho_lib).  K is the rank in the angular momenta of the pair,
!> L the multipole of the momentum transfer, k the rank in the angular momentum J of the nucleus, tc the isospin of
!> the spectators.
!> Entry of the density (primed: outgoing), q = momentum given to the pair:
!>   rho^{M'M}(alpha' m' mt, alpha m mt; p', p; q) = sum_{K L k} (-1)^(j-m) <j' m' j -m|K kappa> 4 pi (-1)^L
!>        sum_mu conj(Y_L mu(qhat)) <K kappa L mu|k nu> (-1)^(J-M') (J k J; -M' nu M)
!>        sum_{tc T' T} <tc MT-mt t' mt|T' MT> <tc MT-mt t mt|T MT>  R^{K L k}_{tc T' T}(alpha' p', alpha p)
module rdens
  use kinds, only: dp, pi
  use ho_lib, only: cgc, ho_radial, phase
  use angmom, only: ylm
  use pairme, only: pairop, pair_get
  implicit none
  private
  public :: rdens_t, rd_read, rd_momentum, rd_pairu, rd_trace, pil, isof, geom
  real(dp), parameter :: fpi = 4.0_dp * pi

  !> Class (j, s, parity, t) of pair states (n (l s) j t); for an antisymmetric pair (-1)^(l+s+t) = -1.  Its states are
  !> ordered by l, then by n = 0, 1, ...
  type pcls_t
    integer :: j = 0, s = 0, par = 0, t = 0, np = 0, nl = 0 !< par = mod(l, 2); numbers of states and of values of l
    integer :: ls(2) = -1, off(2) = 0, nn(2) = 0            !< for each l: its value, states before it, number of n
  end type pcls_t
  !> Pair basis: all classes with j <= jd and 2 n + l <= nq
  type pbasis_t
    integer :: jd = -1, nq = -1, npc = 0             !< j <= jd, 2 n + l <= nq; number of classes
    type(pcls_t), allocatable :: c(:)                !< (npc)
    integer, allocatable :: idx(:, :, :, :)          !< (0:jd, 0:1, 0:1, 0:1): j, s, parity, t -> class, 0: absent
  end type pbasis_t

  !> One block R^{K L k} between two classes of pair states and for one combination of the isospins
  type rblk_t
    integer :: pcp = 0, pc = 0, K = 0, L = 0, kk = 0, iso = 0      !< classes (out, in), ranks, column of iso
    real(dp), allocatable :: m(:, :)                 !< (pair state', pair state)
    real(dp), allocatable :: mp(:, :, :, :)          !< on a momentum grid: (p', p, index of l', index of l), fm^3
  end type rblk_t
  !> Two-nucleon density of a nucleus (A, J, M_T) at one momentum transfer
  type rdens_t
    integer :: A = 0, twoJ = 0, twoMT = 0, nb = 0, niso = 0, lmx = 0 !< nb blocks, niso isospin combinations, L <= lmx
    real(dp) :: b = 0.0_dp, q = 0.0_dp               !< oscillator length (fm), momentum transfer (fm^-1)
    type(pbasis_t) :: pb                             !< basis of both pair indices
    type(rblk_t), allocatable :: blk(:)              !< blocks 1 ... nb are in use
    integer :: iso(3, 32) = 0                        !< (2 tc, 2 T', 2 T) of each combination
    integer, allocatable :: idx(:, :, :, :, :, :)    !< (pc', pc, K, L, k, iso) -> block, 0: absent
  end type rdens_t

  !> Matrix of any size, for arrays of matrices
  type mat_t
    real(dp), allocatable :: m(:, :)
  end type mat_t
contains

  !> Pair basis with j <= jd and 2 n + l <= nq; allt: both isospins for each (j, s, parity)
  subroutine pbasis_make(pb, jd, nq, allt)
    type(pbasis_t), intent(out) :: pb
    integer, intent(in) :: jd, nq
    logical, intent(in) :: allt
    integer :: j, s, par, t, l, pass, k
    pb%jd = jd; pb%nq = nq
    allocate (pb%idx(0:jd, 0:1, 0:1, 0:1)); pb%idx = 0
    do pass = 1, 2
      k = 0
      do j = 0, jd
        do s = 0, 1
          do par = 0, 1
            do t = 0, 1
              if (.not. allt .and. t /= mod(par + s + 1, 2)) cycle
              ! a class without any l <= nq is left out
              if (count([(mod(l, 2) == par .and. l <= nq, l=abs(j - s), j + s)]) == 0) cycle
              k = k + 1
              if (pass == 1) cycle
              associate (c => pb%c(k))
                c%j = j; c%s = s; c%par = par
                c%t = t; c%nl = 0; c%np = 0
                do l = abs(j - s), j + s
                  if (mod(l, 2) /= par .or. l > nq) cycle
                  c%nl = c%nl + 1; c%ls(c%nl) = l; c%off(c%nl) = c%np
                  c%nn(c%nl) = (nq - l) / 2 + 1; c%np = c%np + c%nn(c%nl)
                end do
              end associate
              pb%idx(j, s, par, t) = k
            end do
          end do
        end do
      end do
      if (pass == 1) then
        pb%npc = k; allocate (pb%c(k))
      end if
    end do
  end subroutine pbasis_make

  !> index of l in the class (0: absent)
  pure integer function pil(c, l) result(il)
    type(pcls_t), intent(in) :: c
    integer, intent(in) :: l
    il = 0
    if (c%nl >= 1 .and. c%ls(1) == l) il = 1
    if (c%nl >= 2 .and. c%ls(2) == l) il = 2
  end function pil

  !> Empty reduced density of the nucleus (A, J, M_T) for the oscillator length b (fm), the momentum transfer q (fm^-1), the
  !> pair basis pb and multipoles up to lmx.
  subroutine rd_init(rd, A, twoJ, twoMT, b, q, pb, lmx)
    type(rdens_t), intent(out) :: rd
    integer, intent(in) :: A, twoJ, twoMT, lmx
    real(dp), intent(in) :: b, q
    type(pbasis_t), intent(in) :: pb
    rd%A = A; rd%twoJ = twoJ; rd%twoMT = twoMT
    rd%b = b; rd%q = q; rd%pb = pb
    rd%lmx = lmx; rd%nb = 0; rd%niso = 0
    allocate (rd%idx(pb%npc, pb%npc, 0:2 * pb%jd, 0:lmx, 0:twoJ, 32)); rd%idx = 0
    allocate (rd%blk(1024))
  end subroutine rd_init

  !> Index of the block with the classes pcp (outgoing) and pc (incoming), the ranks K, L, kk and the isospins tc, T', T
  !> (twice the values); 0 if there is none.  With create it is added if absent (not thread-safe).
  integer function rd_find(rd, pcp, pc, K, L, kk, twotc, twoTp, twoT, create) result(ib)
    type(rdens_t), intent(inout) :: rd
    integer, intent(in) :: pcp, pc, K, L, kk, twotc, twoTp, twoT
    logical, intent(in) :: create
    type(rblk_t), allocatable :: tmp(:)
    integer :: i, iso
    ib = 0; iso = 0
    do i = 1, rd%niso
      if (all(rd%iso(:, i) == [twotc, twoTp, twoT])) iso = i
    end do
    if (iso == 0) then
      if (.not. create) return
      if (rd%niso == 32) error stop 'rdens: too many isospin combinations'
      rd%niso = rd%niso + 1; iso = rd%niso; rd%iso(:, iso) = [twotc, twoTp, twoT]
    end if
    if (K > 2 * rd%pb%jd .or. L > rd%lmx .or. kk > rd%twoJ) return
    ib = rd%idx(pcp, pc, K, L, kk, iso)
    if (ib /= 0 .or. .not. create) return
    if (rd%nb == size(rd%blk)) then
      allocate (tmp(2 * rd%nb)); tmp(1:rd%nb) = rd%blk; call move_alloc(tmp, rd%blk)
    end if
    rd%nb = rd%nb + 1; ib = rd%nb; rd%idx(pcp, pc, K, L, kk, iso) = ib
    associate (bb => rd%blk(ib))
      bb%pcp = pcp; bb%pc = pc; bb%K = K
      bb%L = L; bb%kk = kk; bb%iso = iso
      allocate (bb%m(rd%pb%c(pcp)%np, rd%pb%c(pc)%np)); bb%m = 0.0_dp
    end associate
  end function rd_find

  !> Transformation of the pair: out = u^T m u for both pair indices, in the pair basis with npair quanta.
  !> u(low state, state) = <n' l'|U2|n l> (pairme; classes with j above those of uop are not transformed).
  subroutine rd_pairu(rd, uop, npair, out)
    type(rdens_t), intent(in) :: rd
    type(pairop), intent(in) :: uop
    integer, intent(in) :: npair
    type(rdens_t), intent(out) :: out
    type(pbasis_t) :: pbn
    type(mat_t), allocatable :: u(:)
    integer :: pc, il, ilb, n, nb, ib, jb
    if (npair < rd%pb%nq .or. npair > uop%nq) error stop 'rd_pairu: quanta of the pair basis'
    call pbasis_make(pbn, rd%pb%jd, npair, .false.)
    call rd_init(out, rd%A, rd%twoJ, rd%twoMT, rd%b, rd%q, pbn, rd%lmx)
    allocate (u(rd%pb%npc))
    ! u(pc): rows are the states of the class pc of rd, columns those of the same class in the larger basis
    do pc = 1, rd%pb%npc
      associate (c => rd%pb%c(pc), cb => pbn%c(pbn%idx(rd%pb%c(pc)%j, rd%pb%c(pc)%s, rd%pb%c(pc)%par, rd%pb%c(pc)%t)))
        allocate (u(pc)%m(c%np, cb%np)); u(pc)%m = 0.0_dp
        do il = 1, c%nl
          do ilb = 1, cb%nl
            do n = 0, c%nn(il) - 1
              do nb = 0, cb%nn(ilb) - 1
                if (c%j <= uop%jmax) then
                  u(pc)%m(c%off(il) + n + 1, cb%off(ilb) + nb + 1) = pair_get(uop, c%j, c%s, c%ls(il), n, cb%ls(ilb), nb)
                else if (c%ls(il) == cb%ls(ilb) .and. n == nb) then
                  u(pc)%m(c%off(il) + n + 1, cb%off(ilb) + nb + 1) = 1.0_dp
                end if
              end do
            end do
          end do
        end do
      end associate
    end do
    ! U_2 is a scalar in the angular momentum of the pair: the labels of the block stay
    do ib = 1, rd%nb
      associate (bx => rd%blk(ib))
        jb = rd_find(out, pbn%idx(rd%pb%c(bx%pcp)%j, rd%pb%c(bx%pcp)%s, rd%pb%c(bx%pcp)%par, rd%pb%c(bx%pcp)%t), &
                     pbn%idx(rd%pb%c(bx%pc)%j, rd%pb%c(bx%pc)%s, rd%pb%c(bx%pc)%par, rd%pb%c(bx%pc)%t), bx%K, bx%L, bx%kk, &
                     rd%iso(1, bx%iso), rd%iso(2, bx%iso), rd%iso(3, bx%iso), .true.)
        out%blk(jb)%m = matmul(transpose(u(bx%pcp)%m), matmul(bx%m, u(bx%pc)%m))
      end associate
    end do
  end subroutine rd_pairu

  !> Reads a two-nucleon density in the oscillator basis of the pair with the kinematics of its header (file of
  !> ../directphi/rho2_from3 or tools/rhoq_to_rd.py).  Layout: int32 n = 2, Z, N, 2J, 2M_T, jd, nq, number of blocks, niso,
  !> lmx; float64 energy (MeV), angle (deg), q (fm^-1), b (fm); int32 iso(3, niso); for every block int32 j', s', parity',
  !> t', j, s, parity, t, K, L, k, column of iso, rows, columns, and float64 m(rows, columns).
  subroutine rd_read(fn, rd, Z, N, energy, angle)
    character(*), intent(in) :: fn
    type(rdens_t), intent(out) :: rd
    integer, intent(out) :: Z, N
    real(dp), intent(out) :: energy, angle
    type(pbasis_t) :: pb
    integer :: u, ib, jb, h(10), lab(14), nb
    real(dp) :: r4(4)
    open (newunit=u, file=fn, access='stream', form='unformatted', status='old', action='read')
    read (u) h, r4
    if (h(1) /= 2) error stop 'rd_read: not a two-nucleon density'
    Z = h(2); N = h(3); energy = r4(1); angle = r4(2)
    call pbasis_make(pb, h(6), h(7), .false.)
    call rd_init(rd, Z + N, h(4), h(5), r4(4), r4(3), pb, h(10))
    rd%niso = h(9); read (u) rd%iso(:, 1:rd%niso)
    nb = h(8)
    do ib = 1, nb
      read (u) lab
      jb = rd_find(rd, pb%idx(lab(1), lab(2), lab(3), lab(4)), pb%idx(lab(5), lab(6), lab(7), lab(8)), lab(9), lab(10), lab(11), &
                   rd%iso(1, lab(12)), rd%iso(2, lab(12)), rd%iso(3, lab(12)), .true.)
      if (any(shape(rd%blk(jb)%m) /= lab(13:14))) error stop 'rd_read: size of a block'
      read (u) rd%blk(jb)%m
    end do
    close (u)
  end subroutine rd_read

  !> Densities on the momenta pg (fm^-1) of the pair: mp(p', p, l', l) = sum phi_n'l'(p') m phi_nl(p),
  !> phi_nl(p) = b12^(3/2) R_nl(p b12), b12 = sqrt(2) b
  subroutine rd_momentum(rd, pg)
    type(rdens_t), intent(inout) :: rd
    real(dp), intent(in) :: pg(:)
    real(dp), allocatable :: ph(:, :, :), r(:), t1(:, :)
    real(dp) :: b12
    integer :: npg, nm, lm, ip, l, ib, ilp, il, n1, n2
    npg = size(pg); nm = rd%pb%nq / 2; lm = rd%pb%jd + 1; b12 = sqrt(2.0_dp) * rd%b
    allocate (ph(npg, 0:nm, 0:lm), r(0:nm))
    do l = 0, lm
      do ip = 1, npg
        call ho_radial(nm, l, pg(ip) * b12, r); ph(ip, :, l) = b12**1.5_dp * r
      end do
    end do
    !$omp parallel do private(ib, ilp, il, n1, n2, t1) schedule(dynamic)
    do ib = 1, rd%nb
      associate (bb => rd%blk(ib), cp => rd%pb%c(rd%blk(ib)%pcp), c => rd%pb%c(rd%blk(ib)%pc))
        if (allocated(bb%mp)) deallocate (bb%mp)
        allocate (bb%mp(npg, npg, cp%nl, c%nl))
        do il = 1, c%nl
          do ilp = 1, cp%nl
            n1 = cp%nn(ilp); n2 = c%nn(il)
            allocate (t1(npg, n2))
            t1 = matmul(ph(:, 0:n1 - 1, cp%ls(ilp)), bb%m(cp%off(ilp) + 1:cp%off(ilp) + n1, c%off(il) + 1:c%off(il) + n2))
            bb%mp(:, :, ilp, il) = matmul(t1, transpose(ph(:, 0:n2 - 1, c%ls(il))))
            deallocate (t1)
          end do
        end do
      end associate
    end do
    !$omp end parallel do
  end subroutine rd_momentum

  !> Geometric factor of the block (K, L, k) for the entry (j' m', j m; M' M); (cth, phi): direction of q.  twoJ, twoMp,
  !> twoM are twice the values, the other arguments the values themselves.
  complex(dp) function geom(twoJ, twoMp, twoM, jp, mp, j, m, K, L, kk, cth, phi) result(g)
    integer, intent(in) :: twoJ, twoMp, twoM, jp, mp, j, m, K, L, kk
    real(dp), intent(in) :: cth, phi
    integer :: kap, nu, mu
    g = (0.0_dp, 0.0_dp)
    kap = mp - m; nu = (twoMp - twoM) / 2; mu = nu - kap
    if (abs(kap) > K .or. abs(mu) > L .or. abs(nu) > kk) return
    ! the 3j symbol is written as (-1)^(J-k-M) / sqrt(2J+1) <J -M' k nu|J -M>
    g = phase(j - m) * cgc(2 * jp, 2 * mp, 2 * j, -2 * m, 2 * K, 2 * kap) * fpi * phase(L) * conjg(ylm(L, mu, cth, phi)) &
        * cgc(2 * K, 2 * kap, 2 * L, 2 * mu, 2 * kk, 2 * nu) * phase((twoJ - twoMp) / 2) &
        * phase((twoJ - 2 * kk - twoM) / 2) / sqrt(twoJ + 1.0_dp) * cgc(twoJ, -twoMp, 2 * kk, 2 * nu, twoJ, -twoM)
  end function geom

  !> isospin factor <tc MT-mt t' mt|T' MT> <tc MT-mt t mt|T MT>; iso: column of rd%iso; tp, t, mt: values, not doubled
  real(dp) function isof(rd, iso, tp, t, mt) result(f)
    type(rdens_t), intent(in) :: rd
    integer, intent(in) :: iso, tp, t, mt
    integer :: twotc, twoTp, twoT
    twotc = rd%iso(1, iso); twoTp = rd%iso(2, iso); twoT = rd%iso(3, iso)
    f = 0.0_dp
    if (abs(rd%twoMT - 2 * mt) > twotc) return
    f = cgc(twotc, rd%twoMT - 2 * mt, 2 * tp, 2 * mt, twoTp, rd%twoMT) &
      * cgc(twotc, rd%twoMT - 2 * mt, 2 * t, 2 * mt, twoT, rd%twoMT)
  end function isof

  !> Trace over the pair states of the K = L = k = 0 part, sum over (alpha m mt, M) of rho^{MM}(alpha, alpha) / (2J+1).  At
  !> q = 0, where the higher multipoles L vanish, it is the norm of the density.
  real(dp) function rd_trace(rd) result(tr)
    type(rdens_t), intent(in) :: rd
    integer :: ib, i, mt, t
    real(dp) :: f
    tr = 0.0_dp
    do ib = 1, rd%nb
      associate (bb => rd%blk(ib))
        if (bb%pcp /= bb%pc .or. bb%K /= 0 .or. bb%L /= 0 .or. bb%kk /= 0) cycle
        t = rd%pb%c(bb%pc)%t; f = 0.0_dp
        do mt = -t, t
          f = f + isof(rd, bb%iso, t, t, mt)
        end do
        ! sum of geom over m and M for K = L = k = 0, divided by 2J + 1: sqrt(4 pi) sqrt(2j + 1) / sqrt(2J + 1)
        do i = 1, size(bb%m, 1)
          tr = tr + f * bb%m(i, i) * sqrt(fpi) * sqrt(2.0_dp * rd%pb%c(bb%pc)%j + 1.0_dp) / sqrt(rd%twoJ + 1.0_dp)
        end do
      end associate
    end do
  end function rd_trace
end module rdens
