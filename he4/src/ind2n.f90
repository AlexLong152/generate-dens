!> Inductive construction of the two-nucleon density, C(Phi_1, Phi_1) = Phi_2, in an oscillator cluster basis.
!> General in the number of nucleons A, the angular momentum J and the isospin T of the nucleus
!> (notes inductiveN.tex, Sec. "General spectator states": cluster states, S is a multiplication with a fixed matrix).
!>
!> Input from a structure calculation (a "provider", see rho2_ind.f90):
!>   Phi_1 of the nucleus      amplitudes of [cluster state beta of the nucleons 1..A-1] x [nucleon A, (n4 (l4 1/2) j4)]
!>   Phi_1[beta] of the basis  amplitudes of beta in [cluster state gamma of the nucleons 1..A-2] x [nucleon A-1,
!>                             (n2 (l2 1/2) I)]: coefficients of fractional parentage; no property of the nucleus
!> Steps:
!>   successor   Phi_2(x_A, x_{A-1} | gamma) = sum_beta Phi_1[beta](x_{A-1} | gamma) Phi_1(x_A | beta)       (eq. succ)
!>               -> "chain" amplitudes of {[gamma (jc tc) x (n2 (l2 1/2) I)] J3 T3 x (n4 (l4 1/2) j4)} J T
!>   couple      the two active nucleons in the partial waves alpha_2 = (l s) j t of p = (k_{A-1} - k_A)/2 (oscillator
!>               number n), their centre of mass relative to the spectators in (n_y l_y):
!>               Phi_2 of {gamma (jc) x [(n (l s) j) x (n_y l_y)] Ic} J, [tc x t] T.  Fixed change of basis:
!>               recoupling, and the rotation of the two Jacobi coordinates by the angle atan2(sqrt(A), sqrt(A-2)).
!>   rho2_cluster   reduced densities: sum over the spectator states with the shift exp(i q.(R_pair - R)),
!>               R_pair - R = ((A-2)/A) y,  y = R_pair - R_gamma.
!> Entry of the density (primed: outgoing), q = momentum given to the pair:
!>   rho^{M'M}(alpha' m' mt, alpha m mt; p', p; q) = sum_{K L k} (-1)^(j-m) <j' m' j -m|K kappa> 4 pi (-1)^L
!>        sum_mu conj(Y_L mu(qhat)) <K kappa L mu|k nu> (-1)^(J-M') (J k J; -M' nu M)
!>        sum_{tc T' T} <tc MT-mt t' mt|T' MT> <tc MT-mt t mt|T MT>  R^{K L k}_{tc T' T}(alpha' p', alpha p)
!>   R = sum Phi_2' Phi_2 (-1)^(jc+Ic+J+k) (2J+1) {Ic' J jc; J Ic k} Ic'^ k^ Ic^ {j' j K; ly' ly L; Ic' Ic k} K^
!>           <ly'||Y_L||ly> (-1)^((ly-ly'-L)/2) (-1)^(ny+ny') int R_ny'ly' j_L(c q y) R_ny ly
!> (basis functions: Y_lm of the momentum direction without factors i^l, ho_lib).
!>
!> Transformation of the operator back from an SRG-evolved wave function, clusters of up to three nucleons, per pair:
!>   rho = (A-2) rho[U3^T Psi; pair inside the transformed triple] - (A-3) rho[U2^T Psi; transformed pair].
!>   U2: rd_pairu acts on the pair index of the reduced densities (any nucleus).
!>   U3: for A = 4 the triple is the cluster of Phi_1, the provider applies U3^T to Phi_1, and couple(.., swap=.true.)
!>   returns Phi_2 with the roles exchanged: the pair of the spectator cluster (nucleons 1 2, inside the triple) is the
!>   pair of the density, the nucleons 3 4 are the spectators (all their states are kept, also those that an
!>   antisymmetric state does not contain).  For A > 4 this term needs Phi_3 (one more successor step).
module ind2n
  use kinds
  use fastla
  use ho_lib
  use ho_ops
  use angmom, only: ylm
  use pairme, only: pairop, pair_get
  use omp_lib
  implicit none
  private
  public :: gcls_t, strand_t, chain_t, pcls_t, pbasis_t, fblk_t, phi2_t, rblk_t, rdens_t
  public :: successor, chain_add, chain_norm, pbasis_make, ppos, pil, couple, rho2_cluster, rd_init, rd_find, rd_axpy, &
            rd_momentum, geom, isof, rd_trace, rd_pairu, rd_maxdiff, rd_write, rd_read

  !> class of states gamma of the spectator cluster (A-2 nucleons)
  type gcls_t
    integer :: twoj = 0, par = 0, twot = 0, ns = 0
    integer, allocatable :: nq(:)                    !< oscillator quanta of each state
  end type gcls_t

  !> one set of angular momenta of the chain; x(n2, n4)
  type strand_t
    integer :: ic = 0, is = 0, l2 = 0, twoI = 0, twoJ3 = 0, twoT3 = 0, l4 = 0, twoj4 = 0, twoT = 0
    real(dp), allocatable :: x(:, :)
  end type strand_t

  !> pair states (n (l s) j t), class (j, s, parity, t); for an antisymmetric pair (-1)^(l+s+t) = -1
  type pcls_t
    integer :: j = 0, s = 0, par = 0, t = 0, np = 0, nl = 0
    integer :: ls(2) = -1, off(2) = 0, nn(2) = 0
  end type pcls_t
  type pbasis_t
    integer :: jd = -1, nq = -1, npc = 0
    type(pcls_t), allocatable :: c(:)
    integer, allocatable :: idx(:, :, :, :)          !< (0:jd, 0:1, 0:1, 0:1): j, s, parity, t
  end type pbasis_t

  type chain_t
    integer :: A = 0, twoJ = 0, par = 0, twoMT = 0, nmax = 0
    real(dp) :: b = 0.0_dp                           !< oscillator length (fm), b^2 = hbar^2/(m omega)
    integer :: ngc = 0, nst = 0
    type(gcls_t), allocatable :: gc(:)
    type(strand_t), allocatable :: st(:)
    logical :: gpair = .false.                       !< A = 4: the classes of gamma are the classes of the pair basis gpb,
    type(pbasis_t) :: gpb                            !<        with the same order of the states
  end type chain_t

  !> Phi_2: s(state of gamma, index of l_y) % f(pair state, n_y)
  type fs_t
    real(dp), allocatable :: f(:, :)
  end type fs_t
  type fblk_t
    integer :: ic = 0, twoIc = 0, twoT = 0, pc = 0, nly = 0
    integer, allocatable :: ly(:)
    type(fs_t), allocatable :: s(:, :)
  end type fblk_t
  type phi2_t
    integer :: A = 0, twoJ = 0, par = 0, twoMT = 0, nmax = 0, nb = 0, icmax = 0, nt = 0
    real(dp) :: b = 0.0_dp, wall = 0.0_dp, wforb = 0.0_dp, wkept = 0.0_dp
    type(pbasis_t) :: pb
    type(gcls_t), allocatable :: gc(:)
    type(fblk_t), allocatable :: blk(:)
    integer, allocatable :: tl(:)                    !< values of 2T
    integer, allocatable :: bidx(:, :, :, :)         !< (class of gamma, Ic, index of T, pair class)
  end type phi2_t

  !> reduced densities in the oscillator basis of the pair: m(pair state', pair state)
  type rblk_t
    integer :: pcp = 0, pc = 0, K = 0, L = 0, kk = 0, iso = 0
    real(dp), allocatable :: m(:, :)
    real(dp), allocatable :: mp(:, :, :, :)          !< on a momentum grid: (p', p, index of l', index of l)
  end type rblk_t
  type rdens_t
    integer :: A = 0, twoJ = 0, twoMT = 0, nb = 0, niso = 0, lmx = 0
    real(dp) :: b = 0.0_dp, q = 0.0_dp
    type(pbasis_t) :: pb
    type(rblk_t), allocatable :: blk(:)
    integer :: iso(3, 32) = 0                        !< (2 tc, 2 T', 2 T)
    integer, allocatable :: idx(:, :, :, :, :, :)    !< (pc', pc, K, L, k, iso)
  end type rdens_t

  type rtab_t
    real(dp), allocatable :: r(:, :, :, :)
  end type rtab_t
  type emat_t
    logical :: done = .false.
    type(twoblock) :: tb
    integer, allocatable :: pos(:, :)
    real(dp), allocatable :: et(:, :)                !< transposed rotation: et(new, old)
  end type emat_t
  type vec_t
    logical :: hit = .false.
    real(dp), allocatable :: a(:)
  end type vec_t
  type mat_t
    real(dp), allocatable :: m(:, :)
  end type mat_t
contains

  !> Successor step: x(row, n4) = sum_beta cfp(row, beta) phi1(beta, n4)
  subroutine successor(cfp, phi1, x)
    real(dp), intent(in) :: cfp(:, :), phi1(:, :)
    real(dp), intent(out) :: x(:, :)
    call mm(cfp, phi1, x)
  end subroutine successor

  subroutine chain_add(ch, ic, is, l2, twoI, twoJ3, twoT3, l4, twoj4, twoT, x)
    type(chain_t), intent(inout) :: ch
    integer, intent(in) :: ic, is, l2, twoI, twoJ3, twoT3, l4, twoj4, twoT
    real(dp), intent(in) :: x(0:, 0:)
    type(strand_t), allocatable :: tmp(:)
    if (.not. allocated(ch%st)) allocate (ch%st(4096))
    if (ch%nst == size(ch%st)) then
      allocate (tmp(2 * ch%nst)); tmp(1:ch%nst) = ch%st; call move_alloc(tmp, ch%st)
    end if
    ch%nst = ch%nst + 1
    associate (s => ch%st(ch%nst))
      s%ic = ic; s%is = is; s%l2 = l2; s%twoI = twoI; s%twoJ3 = twoJ3; s%twoT3 = twoT3; s%l4 = l4; s%twoj4 = twoj4; s%twoT = twoT
      allocate (s%x(0:ubound(x, 1), 0:ubound(x, 2))); s%x = x
    end associate
  end subroutine chain_add

  real(dp) function chain_norm(ch) result(w)
    type(chain_t), intent(in) :: ch
    integer :: k
    w = 0.0_dp
    do k = 1, ch%nst
      w = w + sum(ch%st(k)%x**2)
    end do
  end function chain_norm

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
      do j = 0, jd; do s = 0, 1; do par = 0, 1; do t = 0, 1
        if (.not. allt .and. t /= mod(par + s + 1, 2)) cycle
        if (count([(mod(l, 2) == par .and. l <= nq, l=abs(j - s), j + s)]) == 0) cycle
        k = k + 1
        if (pass == 1) cycle
        associate (c => pb%c(k))
          c%j = j; c%s = s; c%par = par; c%t = t; c%nl = 0; c%np = 0
          do l = abs(j - s), j + s
            if (mod(l, 2) /= par .or. l > nq) cycle
            c%nl = c%nl + 1; c%ls(c%nl) = l; c%off(c%nl) = c%np; c%nn(c%nl) = (nq - l) / 2 + 1; c%np = c%np + c%nn(c%nl)
          end do
        end associate
        pb%idx(j, s, par, t) = k
      end do; end do; end do; end do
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

  !> position of the state (l, n) in the class (0: absent)
  pure integer function ppos(c, l, n) result(ip)
    type(pcls_t), intent(in) :: c
    integer, intent(in) :: l, n
    integer :: il
    ip = 0; il = pil(c, l)
    if (il == 0) return
    if (n < 0 .or. n >= c%nn(il)) return
    ip = c%off(il) + n + 1
  end function ppos

  !> Coupling of the two active nucleons: chain amplitudes -> Phi_2 with the pair in the partial waves j <= jd.
  !> swap (A = 4, chain with gpair): all states of the nucleons 3 4 are kept, and Phi_2 is returned with the pair 1 2
  !> (j <= jd) as the pair of the density and the pair 3 4 as the spectator cluster:
  !>   |{g12 (jc) x [(34: j) x ly] Ic} J>  ->  |{(34: j) x [g12 (jc) x ly] Ic'} J>,  y -> -y,
  !>   coefficient (-1)^ly (-1)^(jc + j + Ic + Ic') Ic^ Ic'^ {jc ly Ic'; j J Ic} (-1)^(tc + t - T).
  subroutine couple(ch, jd, p2, swap)
    type(chain_t), intent(in) :: ch
    integer, intent(in) :: jd
    type(phi2_t), intent(out) :: p2
    logical, intent(in), optional :: swap
    type(emat_t), allocatable :: em(:)
    type(vec_t), allocatable :: av(:)
    type(pbasis_t) :: pba
    integer, allocatable :: first(:, :), cnt(:, :), order(:), fill(:, :), gmap(:), nrl(:)
    real(dp), allocatable :: cs(:), als(:), gen(:, :), e(:, :)
    real(dp) :: ang, cA, cB, ci, cD, csw, v
    integer :: mc, ic, is, k, k1, k2, lam, lammax, s, twoIc, iT, t, nr, nrmax, parr, d, i, i0, nn, n2, n4, n, l, ny, ly, j, pc, il, nsmax
    integer :: twojc, twotc, l2, l4, icn, isn, twoIcn, nnr, inr, icmax_in, jgmax
    logical :: hit, sw

    sw = .false.
    if (present(swap)) sw = swap
    p2%A = ch%A; p2%twoJ = ch%twoJ; p2%par = ch%par; p2%twoMT = ch%twoMT; p2%nmax = ch%nmax; p2%b = ch%b
    mc = ch%A - 2
    ang = atan2(sqrt(real(mc + 2, dp)), sqrt(real(mc, dp)))
    allocate (gmap(ch%ngc)); gmap = 1
    if (sw) then
      if (.not. ch%gpair .or. mc /= 2) stop 'couple: the exchange of the roles needs a spectator pair (A = 4)'
      call pbasis_make(pba, ch%nmax + 1, ch%nmax, .true.)
      call pbasis_make(p2%pb, jd, ch%gpb%nq, .false.)
      allocate (p2%gc(pba%npc))
      do k = 1, pba%npc
        associate (c => pba%c(k), g => p2%gc(k))
          g%twoj = 2 * c%j; g%par = c%par; g%twot = 2 * c%t; g%ns = c%np; allocate (g%nq(c%np))
          do il = 1, c%nl
            do n = 0, c%nn(il) - 1
              g%nq(c%off(il) + n + 1) = 2 * n + c%ls(il)
            end do
          end do
        end associate
      end do
      jgmax = 0
      do ic = 1, ch%ngc
        gmap(ic) = 0
        associate (c => ch%gpb%c(ic))
          if (c%j <= jd) gmap(ic) = p2%pb%idx(c%j, c%s, c%par, c%t)
          if (c%j <= jd) jgmax = max(jgmax, c%j)
        end associate
      end do
      icmax_in = ch%twoJ / 2 + jgmax
      p2%icmax = ch%twoJ / 2 + ch%nmax + 1
    else
      call pbasis_make(pba, jd, ch%nmax, .false.); p2%pb = pba
      allocate (p2%gc(ch%ngc)); p2%gc = ch%gc(1:ch%ngc)
      icmax_in = (ch%twoJ + maxval(ch%gc(1:ch%ngc)%twoj)) / 2
      p2%icmax = icmax_in
    end if
    ! values of 2T
    allocate (p2%tl(8)); p2%nt = 0
    do k = 1, ch%nst
      if (.not. any(p2%tl(1:p2%nt) == ch%st(k)%twoT)) then
        p2%nt = p2%nt + 1; p2%tl(p2%nt) = ch%st(k)%twoT
      end if
    end do
    ! strands ordered by the state of gamma
    nsmax = maxval(ch%gc(1:ch%ngc)%ns)
    allocate (first(nsmax, ch%ngc), cnt(nsmax, ch%ngc), fill(nsmax, ch%ngc), order(ch%nst)); cnt = 0
    do k = 1, ch%nst
      cnt(ch%st(k)%is, ch%st(k)%ic) = cnt(ch%st(k)%is, ch%st(k)%ic) + 1
    end do
    k = 0
    do ic = 1, ch%ngc; do is = 1, ch%gc(ic)%ns
      first(is, ic) = k + 1; k = k + cnt(is, ic)
    end do; end do
    fill = 0
    do k = 1, ch%nst
      ic = ch%st(k)%ic; is = ch%st(k)%is
      order(first(is, ic) + fill(is, ic)) = k; fill(is, ic) = fill(is, ic) + 1
    end do
    allocate (p2%bidx(size(p2%gc), 0:p2%icmax, p2%nt, p2%pb%npc)); p2%bidx = 0
    allocate (p2%blk(256)); p2%nb = 0
    lammax = min(ch%nmax, icmax_in + 1)
    if (.not. sw) lammax = min(lammax, 2 * jd + 1 + icmax_in)
    allocate (cs(maxval(cnt)), em(0:ch%nmax), av(0:ch%nmax), nrl(ch%nmax + 1))
    p2%wall = 0.0_dp; p2%wforb = 0.0_dp

    do lam = 0, lammax
      do nr = 0, ch%nmax
        if (allocated(em(nr)%et)) deallocate (em(nr)%et)
        if (allocated(em(nr)%pos)) deallocate (em(nr)%pos)
        em(nr)%done = .false.
      end do
      do ic = 1, ch%ngc
        if (gmap(ic) == 0) cycle
        twojc = ch%gc(ic)%twoj; twotc = ch%gc(ic)%twot
        parr = mod(ch%par + ch%gc(ic)%par, 2)
        do is = 1, ch%gc(ic)%ns
          if (cnt(is, ic) == 0) cycle
          nrmax = ch%nmax - ch%gc(ic)%nq(is)
          if (nrmax < lam) cycle
          k1 = first(is, ic); k2 = k1 + cnt(is, ic) - 1
          do s = 0, 1
            do twoIc = abs(ch%twoJ - twojc), ch%twoJ + twojc, 2
              if (.not. tri(2 * lam, 2 * s, twoIc)) cycle
              do iT = 1, p2%nt
                do t = 0, 1
                  hit = .false.
                  do k = k1, k2
                    associate (st => ch%st(order(k)))
                      cs(k - k1 + 1) = 0.0_dp
                      if (st%twoT /= p2%tl(iT)) cycle
                      if (.not. tri(2 * st%l2, 2 * st%l4, 2 * lam)) cycle
                      if (.not. tri(twotc, 2 * t, st%twoT)) cycle
                      ci = phase((twotc + 2 + st%twoT) / 2) * sqrt(real((st%twoT3 + 1) * (2 * t + 1), dp)) * sixj(twotc, 1, st%twoT3, 1, st%twoT, 2 * t)
                      if (ci == 0.0_dp) cycle
                      cA = phase((twojc + st%twoI + st%twoj4 + ch%twoJ) / 2) * sqrt(real((st%twoJ3 + 1) * (twoIc + 1), dp)) &
                           * sixj(twojc, st%twoI, st%twoJ3, st%twoj4, ch%twoJ, twoIc)
                      if (cA == 0.0_dp) cycle
                      cB = sqrt(real((st%twoI + 1) * (st%twoj4 + 1) * (2 * lam + 1) * (2 * s + 1), dp)) &
                           * ninej(2 * st%l2, 1, st%twoI, 2 * st%l4, 1, st%twoj4, 2 * lam, 2 * s, twoIc)
                      cs(k - k1 + 1) = ci * cA * cB
                      if (cs(k - k1 + 1) /= 0.0_dp) hit = .true.
                    end associate
                  end do
                  if (.not. hit) cycle
                  ! rotations of the two coordinates (made once per lam and number of quanta)
                  nnr = 0
                  do nr = lam + mod(lam + parr, 2), nrmax, 2
                    if (.not. em(nr)%done) then
                      call twoblock_make(nr, lam, em(nr)%tb)
                      d = em(nr)%tb%d
                      allocate (em(nr)%et(d, d), em(nr)%pos(0:nr, 0:nr)); em(nr)%pos = 0
                      if (d > 0) then
                        allocate (gen(d, d), e(d, d)); call twoblock_gen(em(nr)%tb, gen); call expm_skew(ang, gen, e)
                        em(nr)%et = transpose(e); deallocate (gen, e)
                        do i = d, 1, -1
                          if (em(nr)%tb%n1(i) == 0) em(nr)%pos(em(nr)%tb%l1(i), em(nr)%tb%l2(i)) = i
                        end do
                      end if
                      em(nr)%done = .true.
                    end if
                    if (em(nr)%tb%d > 0) then
                      nnr = nnr + 1; nrl(nnr) = nr
                    end if
                  end do
                  !$omp parallel do private(inr, nr, d, als, k, l2, l4, i0, nn, n2, n4, i) schedule(dynamic)
                  do inr = 1, nnr
                    nr = nrl(inr); d = em(nr)%tb%d
                    allocate (als(d)); als = 0.0_dp; av(nr)%hit = .false.
                    do k = k1, k2
                      if (cs(k - k1 + 1) == 0.0_dp) cycle
                      associate (st => ch%st(order(k)))
                        l2 = st%l2; l4 = st%l4
                        if (l2 + l4 > nr .or. mod(nr - l2 - l4, 2) /= 0) cycle
                        i0 = em(nr)%pos(l2, l4)
                        if (i0 == 0) cycle
                        nn = (nr - l2 - l4) / 2
                        do n2 = 0, min(nn, ubound(st%x, 1))
                          n4 = nn - n2
                          if (n4 > ubound(st%x, 2)) cycle
                          if (st%x(n2, n4) == 0.0_dp) cycle
                          als(i0 + n2) = als(i0 + n2) + cs(k - k1 + 1) * st%x(n2, n4); av(nr)%hit = .true.
                        end do
                      end associate
                    end do
                    if (av(nr)%hit) then
                      if (allocated(av(nr)%a)) deallocate (av(nr)%a)
                      allocate (av(nr)%a(d)); av(nr)%a = 0.0_dp
                      do i = 1, d
                        if (als(i) /= 0.0_dp) av(nr)%a = av(nr)%a + als(i) * em(nr)%et(:, i)
                      end do
                    end if
                    deallocate (als)
                  end do
                  !$omp end parallel do
                  do inr = 1, nnr
                    nr = nrl(inr)
                    if (.not. av(nr)%hit) cycle
                    do i = 1, em(nr)%tb%d
                      v = av(nr)%a(i)
                      if (v == 0.0_dp) cycle
                      n = em(nr)%tb%n1(i); l = em(nr)%tb%l1(i); ny = em(nr)%tb%n2(i); ly = em(nr)%tb%l2(i)
                      if (mod(l + s + t, 2) == 0) then
                        p2%wforb = p2%wforb + v**2
                        if (.not. sw) cycle
                      end if
                      p2%wall = p2%wall + v**2
                      do j = abs(l - s), min(l + s, pba%jd)
                        if (.not. tri(2 * j, 2 * ly, twoIc)) cycle
                        cD = phase(ly + s + lam + j) * sqrt(real((2 * lam + 1) * (2 * j + 1), dp)) * sixj(2 * ly, 2 * l, 2 * lam, 2 * s, twoIc, 2 * j)
                        if (cD == 0.0_dp) cycle
                        pc = pba%idx(j, s, mod(l, 2), t)
                        if (.not. sw) then
                          call put(ic, twoIc, iT, pc, is, ly, ppos(pba%c(pc), l, n), ny, cD * v)
                        else
                          icn = pc; isn = ppos(pba%c(pc), l, n)
                          do twoIcn = abs(ch%twoJ - 2 * j), ch%twoJ + 2 * j, 2
                            if (.not. tri(twojc, 2 * ly, twoIcn)) cycle
                            csw = phase(ly) * phase((twojc + 2 * j + twoIc + twoIcn) / 2) * sqrt(real((twoIc + 1) * (twoIcn + 1), dp)) &
                                  * sixj(twojc, 2 * ly, twoIcn, 2 * j, ch%twoJ, twoIc) * phase((twotc + 2 * t - p2%tl(iT)) / 2)
                            if (csw == 0.0_dp) cycle
                            call put(icn, twoIcn, iT, gmap(ic), isn, ly, is, ny, cD * csw * v)
                          end do
                        end if
                      end do
                    end do
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    p2%wkept = 0.0_dp
    do k = 1, p2%nb
      do il = 1, p2%blk(k)%nly; do is = 1, size(p2%blk(k)%s, 1)
        if (allocated(p2%blk(k)%s(is, il)%f)) p2%wkept = p2%wkept + sum(p2%blk(k)%s(is, il)%f**2)
      end do; end do
    end do
  contains
    !> add val to the amplitude (spectator class jc, state js; pair class kp, state ip; n_y, l_y; Ic, T)
    subroutine put(jc, twoI, jT, kp, js, lyy, ip, nyy, val)
      integer, intent(in) :: jc, twoI, jT, kp, js, lyy, ip, nyy
      real(dp), intent(in) :: val
      type(fblk_t), allocatable :: tmpb(:)
      integer :: ib, m, parly, qmin, nym
      ib = p2%bidx(jc, twoI / 2, jT, kp)
      if (ib == 0) then
        if (p2%nb == size(p2%blk)) then
          allocate (tmpb(2 * p2%nb)); tmpb(1:p2%nb) = p2%blk; call move_alloc(tmpb, p2%blk)
        end if
        p2%nb = p2%nb + 1; ib = p2%nb; p2%bidx(jc, twoI / 2, jT, kp) = ib
        associate (bb => p2%blk(ib))
          bb%ic = jc; bb%twoIc = twoI; bb%twoT = p2%tl(jT); bb%pc = kp
          qmin = minval(p2%gc(jc)%nq)
          parly = mod(ch%par + p2%gc(jc)%par + p2%pb%c(kp)%par, 2)
          bb%nly = 0; allocate (bb%ly(p2%pb%c(kp)%j + twoI / 2 + 1))
          do m = abs(p2%pb%c(kp)%j - twoI / 2), p2%pb%c(kp)%j + twoI / 2
            if (mod(m, 2) /= parly .or. m > ch%nmax - qmin) cycle
            bb%nly = bb%nly + 1; bb%ly(bb%nly) = m
          end do
          allocate (bb%s(p2%gc(jc)%ns, bb%nly))
        end associate
      end if
      associate (bb => p2%blk(ib))
        m = (lyy - bb%ly(1)) / 2 + 1
        if (.not. allocated(bb%s(js, m)%f)) then
          nym = (ch%nmax - p2%gc(jc)%nq(js) - lyy - p2%pb%c(kp)%ls(1)) / 2
          allocate (bb%s(js, m)%f(p2%pb%c(kp)%np, 0:nym)); bb%s(js, m)%f = 0.0_dp
        end if
        bb%s(js, m)%f(ip, nyy) = bb%s(js, m)%f(ip, nyy) + val
      end associate
    end subroutine put
  end subroutine couple

  subroutine rd_init(rd, A, twoJ, twoMT, b, q, pb, lmx)
    type(rdens_t), intent(out) :: rd
    integer, intent(in) :: A, twoJ, twoMT, lmx
    real(dp), intent(in) :: b, q
    type(pbasis_t), intent(in) :: pb
    rd%A = A; rd%twoJ = twoJ; rd%twoMT = twoMT; rd%b = b; rd%q = q; rd%pb = pb; rd%lmx = lmx; rd%nb = 0; rd%niso = 0
    allocate (rd%idx(pb%npc, pb%npc, 0:2 * pb%jd, 0:lmx, 0:twoJ, 32)); rd%idx = 0
    allocate (rd%blk(1024))
  end subroutine rd_init

  !> index of a block; with create it is added if absent (not thread-safe)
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
      if (rd%niso == 32) stop 'ind2n: too many isospin combinations'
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
      bb%pcp = pcp; bb%pc = pc; bb%K = K; bb%L = L; bb%kk = kk; bb%iso = iso
      allocate (bb%m(rd%pb%c(pcp)%np, rd%pb%c(pc)%np)); bb%m = 0.0_dp
    end associate
  end function rd_find

  !> Reduced densities of Phi_2 for the momentum transfer q (fm^-1); multipoles L <= lmaxq of the shift.
  !> ho_ops_init must cover n_y <= nmax/2 and l_y <= nmax.
  subroutine rho2_cluster(p2, q, lmaxq, rd)
    type(phi2_t), intent(in) :: p2
    real(dp), intent(in) :: q
    integer, intent(in) :: lmaxq
    type(rdens_t), intent(out) :: rd
    type(rtab_t), allocatable :: rt(:)
    real(dp) :: scale
    integer :: nymx, L, pcp, pc, ipair, npair2
    scale = q * p2%b * sqrt(real(p2%A - 2, dp) / (2.0_dp * p2%A))
    nymx = p2%nmax / 2
    allocate (rt(0:lmaxq))
    do L = 0, lmaxq
      call radtab(L, scale, nymx, p2%nmax, rt(L)%r)
    end do
    call rd_init(rd, p2%A, p2%twoJ, p2%twoMT, p2%b, q, p2%pb, lmaxq)
    ! blocks (serial), then their content
    do pcp = 1, p2%pb%npc; do pc = 1, p2%pb%npc
      call pairclass(pcp, pc, .false.)
    end do; end do
    npair2 = p2%pb%npc**2
    !$omp parallel do private(ipair, pcp, pc) schedule(dynamic)
    do ipair = 0, npair2 - 1
      pcp = ipair / p2%pb%npc + 1; pc = mod(ipair, p2%pb%npc) + 1
      call pairclass(pcp, pc, .true.)
    end do
    !$omp end parallel do
  contains
    subroutine pairclass(pcp, pc, fill)
      integer, intent(in) :: pcp, pc
      logical, intent(in) :: fill
      real(dp), allocatable :: g(:, :, :, :), w(:, :)
      real(dp) :: c1, c2, ry
      integer :: ic, ia, icc, iTp, iT, twoIcp, twoIc, LL, kk, K, ilp, il, lyp, ly, is, ib, jp, j, twojc, idy, npp, npk, n1, n2
      logical :: nz
      jp = p2%pb%c(pcp)%j; j = p2%pb%c(pc)%j; npp = p2%pb%c(pcp)%np; npk = p2%pb%c(pc)%np
      do ic = 1, size(p2%gc)
        twojc = p2%gc(ic)%twoj
        do twoIcp = abs(p2%twoJ - twojc), p2%twoJ + twojc, 2; do iTp = 1, p2%nt
          ia = p2%bidx(ic, twoIcp / 2, iTp, pcp)
          if (ia == 0) cycle
          do twoIc = abs(p2%twoJ - twojc), p2%twoJ + twojc, 2; do iT = 1, p2%nt
            icc = p2%bidx(ic, twoIc / 2, iT, pc)
            if (icc == 0) cycle
            associate (a => p2%blk(ia), c => p2%blk(icc))
              do LL = mod(p2%pb%c(pcp)%par + p2%pb%c(pc)%par, 2), lmaxq, 2
                nz = .false.
                if (fill) then
                  allocate (g(npp, npk, a%nly, c%nly)); g = 0.0_dp
                  do il = 1, c%nly; do ilp = 1, a%nly
                    lyp = a%ly(ilp); ly = c%ly(il)
                    if (abs(lyp - ly) > LL .or. lyp + ly < LL .or. mod(lyp + ly + LL, 2) /= 0) cycle
                    ry = redy(lyp, LL, ly) * phase((ly - lyp - LL) / 2)
                    if (ry == 0.0_dp) cycle
                    idy = (lyp - ly + LL) / 2
                    do is = 1, p2%gc(ic)%ns
                      if (.not. allocated(a%s(is, ilp)%f) .or. .not. allocated(c%s(is, il)%f)) cycle
                      n1 = ubound(a%s(is, ilp)%f, 2); n2 = ubound(c%s(is, il)%f, 2)
                      allocate (w(npp, 0:n2))
                      w = matmul(a%s(is, ilp)%f, rt(LL)%r(0:n1, 0:n2, ly, idy))
                      g(:, :, ilp, il) = g(:, :, ilp, il) + ry * matmul(w, transpose(c%s(is, il)%f))
                      deallocate (w)
                      nz = .true.
                    end do
                  end do; end do
                  if (.not. nz) then
                    deallocate (g); cycle
                  end if
                end if
                do kk = 0, p2%twoJ
                  if (.not. tri(twoIcp, twoIc, 2 * kk)) cycle
                  c1 = phase((twojc + twoIc + p2%twoJ + 2 * kk) / 2) * (p2%twoJ + 1) * sixj(twoIcp, p2%twoJ, twojc, p2%twoJ, twoIc, 2 * kk) &
                       * sqrt(real((twoIcp + 1) * (2 * kk + 1) * (twoIc + 1), dp))
                  if (c1 == 0.0_dp) cycle
                  do K = abs(jp - j), jp + j
                    if (.not. tri(2 * K, 2 * LL, 2 * kk)) cycle
                    ib = rd_find(rd, pcp, pc, K, LL, kk, p2%gc(ic)%twot, a%twoT, c%twoT, .not. fill)
                    if (.not. fill) cycle
                    do il = 1, c%nly; do ilp = 1, a%nly
                      c2 = ninej(2 * jp, 2 * j, 2 * K, 2 * a%ly(ilp), 2 * c%ly(il), 2 * LL, twoIcp, twoIc, 2 * kk)
                      if (c2 == 0.0_dp) cycle
                      rd%blk(ib)%m = rd%blk(ib)%m + c1 * c2 * sqrt(2.0_dp * K + 1.0_dp) * g(:, :, ilp, il)
                    end do; end do
                  end do
                end do
                if (fill) deallocate (g)
              end do
            end associate
          end do; end do
        end do; end do
      end do
    end subroutine pairclass
  end subroutine rho2_cluster

  !> y := y + a x; the pair basis of y contains that of x (same classes, at least as many quanta); blocks are added to y
  subroutine rd_axpy(a, x, y)
    real(dp), intent(in) :: a
    type(rdens_t), intent(in) :: x
    type(rdens_t), intent(inout) :: y
    integer :: ib, jb, ilp, il, n1, n2, kp, kc
    if (x%pb%jd /= y%pb%jd .or. x%pb%nq > y%pb%nq) stop 'rd_axpy: pair bases do not fit'
    do ib = 1, x%nb
      associate (bx => x%blk(ib))
        kp = y%pb%idx(x%pb%c(bx%pcp)%j, x%pb%c(bx%pcp)%s, x%pb%c(bx%pcp)%par, x%pb%c(bx%pcp)%t)
        kc = y%pb%idx(x%pb%c(bx%pc)%j, x%pb%c(bx%pc)%s, x%pb%c(bx%pc)%par, x%pb%c(bx%pc)%t)
        if (kp == 0 .or. kc == 0) stop 'rd_axpy: class absent in y'
        jb = rd_find(y, kp, kc, bx%K, bx%L, bx%kk, x%iso(1, bx%iso), x%iso(2, bx%iso), x%iso(3, bx%iso), .true.)
        if (jb == 0) stop 'rd_axpy: block outside the limits of y'
        associate (cxp => x%pb%c(bx%pcp), cx => x%pb%c(bx%pc), cyp => y%pb%c(kp), cy => y%pb%c(kc))
          if (cxp%nl /= cyp%nl .or. cx%nl /= cy%nl) stop 'rd_axpy: classes differ'
          do il = 1, cx%nl; do ilp = 1, cxp%nl
            n1 = cxp%nn(ilp); n2 = cx%nn(il)
            y%blk(jb)%m(cyp%off(ilp) + 1:cyp%off(ilp) + n1, cy%off(il) + 1:cy%off(il) + n2) = &
              y%blk(jb)%m(cyp%off(ilp) + 1:cyp%off(ilp) + n1, cy%off(il) + 1:cy%off(il) + n2) &
              + a * bx%m(cxp%off(ilp) + 1:cxp%off(ilp) + n1, cx%off(il) + 1:cx%off(il) + n2)
          end do; end do
        end associate
      end associate
    end do
  end subroutine rd_axpy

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
    if (npair < rd%pb%nq .or. npair > uop%nq) stop 'rd_pairu: quanta of the pair basis'
    call pbasis_make(pbn, rd%pb%jd, npair, .false.)
    call rd_init(out, rd%A, rd%twoJ, rd%twoMT, rd%b, rd%q, pbn, rd%lmx)
    allocate (u(rd%pb%npc))
    do pc = 1, rd%pb%npc
      associate (c => rd%pb%c(pc), cb => pbn%c(pbn%idx(rd%pb%c(pc)%j, rd%pb%c(pc)%s, rd%pb%c(pc)%par, rd%pb%c(pc)%t)))
        allocate (u(pc)%m(c%np, cb%np)); u(pc)%m = 0.0_dp
        do il = 1, c%nl; do ilb = 1, cb%nl
          do n = 0, c%nn(il) - 1; do nb = 0, cb%nn(ilb) - 1
            if (c%j <= uop%jmax) then
              u(pc)%m(c%off(il) + n + 1, cb%off(ilb) + nb + 1) = pair_get(uop, c%j, c%s, c%ls(il), n, cb%ls(ilb), nb)
            else if (c%ls(il) == cb%ls(ilb) .and. n == nb) then
              u(pc)%m(c%off(il) + n + 1, cb%off(ilb) + nb + 1) = 1.0_dp
            end if
          end do; end do
        end do; end do
      end associate
    end do
    do ib = 1, rd%nb
      associate (bx => rd%blk(ib))
        jb = rd_find(out, pbn%idx(rd%pb%c(bx%pcp)%j, rd%pb%c(bx%pcp)%s, rd%pb%c(bx%pcp)%par, rd%pb%c(bx%pcp)%t), &
                     pbn%idx(rd%pb%c(bx%pc)%j, rd%pb%c(bx%pc)%s, rd%pb%c(bx%pc)%par, rd%pb%c(bx%pc)%t), bx%K, bx%L, bx%kk, &
                     rd%iso(1, bx%iso), rd%iso(2, bx%iso), rd%iso(3, bx%iso), .true.)
        out%blk(jb)%m = matmul(transpose(u(bx%pcp)%m), matmul(bx%m, u(bx%pc)%m))
      end associate
    end do
  end subroutine rd_pairu

  !> Store file of the reduced densities (stream):
  !>   int32: 2, Z, N, 2J, 2MT, jd, nq, number of blocks, number of isospin combinations, lmx
  !>   real64: energy (MeV), angle (deg), q (fm^-1), b (fm)
  !>   int32: iso(3, niso) = (2 tc, 2 T', 2 T)
  !>   per block: int32 (j', s', parity', t', j, s, parity, t, K, L, k, index of iso, n1, n2); real64 m(n1, n2)
  !>   (rows and columns: l ascending, then n = 0, 1, ...; 2 n + l <= nq)
  subroutine rd_write(fn, rd, Z, N, energy, angle)
    character(*), intent(in) :: fn
    type(rdens_t), intent(in) :: rd
    integer, intent(in) :: Z, N
    real(dp), intent(in) :: energy, angle
    integer :: u, ib
    open (newunit=u, file=fn//'.part', access='stream', form='unformatted', status='replace')
    write (u) 2, Z, N, rd%twoJ, rd%twoMT, rd%pb%jd, rd%pb%nq, rd%nb, rd%niso, rd%lmx
    write (u) energy, angle, rd%q, rd%b
    write (u) rd%iso(:, 1:rd%niso)
    do ib = 1, rd%nb
      associate (bb => rd%blk(ib), cp => rd%pb%c(rd%blk(ib)%pcp), c => rd%pb%c(rd%blk(ib)%pc))
        write (u) cp%j, cp%s, cp%par, cp%t, c%j, c%s, c%par, c%t, bb%K, bb%L, bb%kk, bb%iso, size(bb%m, 1), size(bb%m, 2)
        write (u) bb%m
      end associate
    end do
    close (u)
    call rename(fn//'.part', fn)
  end subroutine rd_write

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
    if (h(1) /= 2) stop 'rd_read: not a two-nucleon density'
    Z = h(2); N = h(3); energy = r4(1); angle = r4(2)
    call pbasis_make(pb, h(6), h(7), .false.)
    call rd_init(rd, Z + N, h(4), h(5), r4(4), r4(3), pb, h(10))
    rd%niso = h(9); read (u) rd%iso(:, 1:rd%niso)
    nb = h(8)
    do ib = 1, nb
      read (u) lab
      jb = rd_find(rd, pb%idx(lab(1), lab(2), lab(3), lab(4)), pb%idx(lab(5), lab(6), lab(7), lab(8)), lab(9), lab(10), lab(11), &
                   rd%iso(1, lab(12)), rd%iso(2, lab(12)), rd%iso(3, lab(12)), .true.)
      if (any(shape(rd%blk(jb)%m) /= lab(13:14))) stop 'rd_read: size of a block'
      read (u) rd%blk(jb)%m
    end do
    close (u)
  end subroutine rd_read

  !> largest |x - y| over the blocks of x and y (pair basis of y contains that of x), and the largest |x|
  subroutine rd_maxdiff(x, y, dmax, xmax)
    type(rdens_t), intent(in) :: x
    type(rdens_t), intent(inout) :: y
    real(dp), intent(out) :: dmax, xmax
    type(rdens_t) :: z
    integer :: ib
    z = y
    call rd_axpy(-1.0_dp, x, z)
    dmax = 0.0_dp; xmax = 0.0_dp
    do ib = 1, z%nb
      dmax = max(dmax, maxval(abs(z%blk(ib)%m)))
    end do
    do ib = 1, x%nb
      xmax = max(xmax, maxval(abs(x%blk(ib)%m)))
    end do
  end subroutine rd_maxdiff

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
        do il = 1, c%nl; do ilp = 1, cp%nl
          n1 = cp%nn(ilp); n2 = c%nn(il)
          allocate (t1(npg, n2))
          t1 = matmul(ph(:, 0:n1 - 1, cp%ls(ilp)), bb%m(cp%off(ilp) + 1:cp%off(ilp) + n1, c%off(il) + 1:c%off(il) + n2))
          bb%mp(:, :, ilp, il) = matmul(t1, transpose(ph(:, 0:n2 - 1, c%ls(il))))
          deallocate (t1)
        end do; end do
      end associate
    end do
    !$omp end parallel do
  end subroutine rd_momentum

  !> Geometric factor of the block (K, L, k) for the entry (j' m', j m; M' M); (cth, phi): direction of q
  complex(dp) function geom(twoJ, twoMp, twoM, jp, mp, j, m, K, L, kk, cth, phi) result(g)
    integer, intent(in) :: twoJ, twoMp, twoM, jp, mp, j, m, K, L, kk
    real(dp), intent(in) :: cth, phi
    integer :: kap, nu, mu
    g = (0.0_dp, 0.0_dp)
    kap = mp - m; nu = (twoMp - twoM) / 2; mu = nu - kap
    if (abs(kap) > K .or. abs(mu) > L .or. abs(nu) > kk) return
    g = phase(j - m) * cgc(2 * jp, 2 * mp, 2 * j, -2 * m, 2 * K, 2 * kap) * fpi * phase(L) * conjg(ylm(L, mu, cth, phi)) &
        * cgc(2 * K, 2 * kap, 2 * L, 2 * mu, 2 * kk, 2 * nu) * phase((twoJ - twoMp) / 2) &
        * phase((twoJ - 2 * kk - twoM) / 2) / sqrt(twoJ + 1.0_dp) * cgc(twoJ, -twoMp, 2 * kk, 2 * nu, twoJ, -twoM)
  end function geom

  !> isospin factor <tc MT-mt t' mt|T' MT> <tc MT-mt t mt|T MT>
  real(dp) function isof(rd, iso, tp, t, mt) result(f)
    type(rdens_t), intent(in) :: rd
    integer, intent(in) :: iso, tp, t, mt
    integer :: twotc, twoTp, twoT
    twotc = rd%iso(1, iso); twoTp = rd%iso(2, iso); twoT = rd%iso(3, iso)
    f = 0.0_dp
    if (abs(rd%twoMT - 2 * mt) > twotc) return
    f = cgc(twotc, rd%twoMT - 2 * mt, 2 * tp, 2 * mt, twoTp, rd%twoMT) * cgc(twotc, rd%twoMT - 2 * mt, 2 * t, 2 * mt, twoT, rd%twoMT)
  end function isof

  !> trace over the pair states of the K = L = k = 0 part: sum over (alpha m mt, M) of rho^{MM}(alpha, alpha) at q = 0 / (2J+1)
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
        ! sum over m, M of geom at L = 0: (2j+1)(2J+1) * [1/j^] * 4 pi Y_00 * [1/J^] ... evaluated numerically by the caller if needed
        do i = 1, size(bb%m, 1)
          tr = tr + f * bb%m(i, i) * sqrt(fpi) * sqrt(2.0_dp * rd%pb%c(bb%pc)%j + 1.0_dp) / sqrt(rd%twoJ + 1.0_dp)
        end do
      end associate
    end do
  end function rd_trace
end module ind2n
