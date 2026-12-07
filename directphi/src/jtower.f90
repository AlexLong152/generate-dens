!> Antisymmetric Jacobi oscillator states of n = 1 .. A nucleons ("tower"), each level expanded in
!> [antisymmetric state of n-1 nucleons] x [nucleon n]:
!>
!>   |n; (J par T), N, i> = sum_rows B(row, i) |[parent (J_p T_p), N_p, i_p] x [(n_x l_x 1/2) j_x]; J T>,
!>   N = N_p + 2 n_x + l_x,  coupling (J_p j_x) J, (T_p 1/2) T.
!>
!> The columns of B are the coefficients of fractional parentage; they are the table phi_1[beta] of the paper for the
!> cluster states beta of n nucleons.  Coordinates as in ../../hobasis: nucleon n has the momentum q_n = k_n in the c.m.
!> frame of the nucleons 1 .. n, dimensionless pi_(n-1) = q_n b sqrt(n/(n-1)), oscillator functions of ho_lib
!> (Y_lm of the momentum direction, no factors i^l).
!>
!>   level 1: one state (J = 1/2, T = 1/2, N = 0).
!>   level 2: pair states (n (l s) j t) of a3basis/pairme, p = (k1 - k2)/2 = -q_2 (hence a factor (-1)^l), spins
!>            coupled (s_1 s_2) s; B is the recoupling [1/2, (l 1/2) j_x] J -> (l (1/2 1/2) s) J, restricted to the
!>            antisymmetric pair states, (-1)^(l+s+t) = -1.
!>   level 3: the states of a3basis (same order, so that the matrices of a3_srg apply), B = its jj expansion.
!>   level n >= 4: eigenvectors with eigenvalue 1 of the antisymmetriser (1 - (n-1) P_(n-1,n))/n in the basis of the
!>            rows, for every block (J, par, T, N).  P_(n-1,n) exchanges the last two nucleons:
!>              P = [(-1)^l_n exp(theta_n G) on (pi_(n-2), pi_(n-1))] x [spin exchange] x [isospin exchange],
!>              cos(theta_n) = 1/(n-1), sin(theta_n) = sqrt(n (n-2))/(n-1),
!>            evaluated with the parents expanded once more, [gamma (n-2 nucleons) x nucleon n-1] x nucleon n.
!>
!> Product level (tower_build with product = .true.): the top level is not antisymmetrised.  Its "states" are the
!> rows themselves, [antisymmetric state of n-1 nucleons] x [nucleon n], so B is the unit matrix; it is not stored
!> (jblock%ident).  A spectator cluster written in this basis carries the same amplitudes as in the antisymmetric
!> basis, multiplied by B (an isometry), so every density summed over the spectators is the same.  Used for Phi_1
!> of 6Li: the five spectators need no table of five nucleons.
!>
!> The antisymmetric states of a block are fixed only up to a rotation.  Every block is therefore computed once and
!> kept in tower_dir; all later files (amplitudes, densities) refer to these states.  A block depends on the blocks
!> of the lower levels: if a file of a lower level is deleted, delete the whole folder.
module jtower
  use kinds
  use fastla
  use ho_lib
  use pairme, only: pair_isospin
  use a3basis
  use omp_lib
  implicit none
  private
  public :: jblock, jchan, jlevel, tower, tower_build, rotset, rotblk, rot_make, w6, w9, hat, gemm_acc, tower_dir, &
            tower_dev, chan_dimn, find_group, w_init, tower_method, tower_nbig, tower_verbose, tprof, nflop, bsel_right, bsel_left

  character(400) :: tower_dir = GENDENS_ROOT//'/directphi/output/tower'   !< GENDENS_ROOT: top folder of the repository (Makefile)
  character(8) :: tower_method = 'proj'   !< proj: antisymmetriser applied to vectors; eig: full diagonalisation
  integer :: tower_nbig = 3000            !< blocks with more rows are built one at a time with all threads
  logical :: tower_verbose = .false.      !< one line per computed block
  real(dp) :: tprof(5) = 0.0_dp
  integer(8) :: nflop(3) = 0
  real(dp) :: tower_dev = 0.0_dp          !< largest |e (e - 1)| of the antisymmetriser eigenvalues, and of the checks
  integer, parameter :: i8 = selected_int_kind(18)
  integer, parameter :: nlf = 400
  real(dp) :: lfd(0:nlf)
  logical :: wready = .false.

  !> Parent expansion of the states with N quanta of one channel.  Group g: parent channel gcp, nucleon (gn gl gj),
  !> rows goff+1 .. goff+gdim = the parent states with N - 2 gn - gl quanta, in their order.
  type jblock
    integer :: nrow = 0, ncol = 0, ngrp = 0
    logical :: ident = .false.                !< product level: B = unit matrix (nrow x nrow), not stored
    integer, allocatable :: gcp(:), gn(:), gl(:), gj(:), goff(:), gdim(:)
    real(dp), allocatable :: B(:, :)
  end type jblock

  type jchan
    integer :: twoJ = 0, par = 0, twoT = 0, nmax = -1, d = 0
    integer, allocatable :: off(:)            !< (0:nmax+1): the states with N quanta are off(N)+1 .. off(N+1)
    type(jblock), allocatable :: b(:)         !< (0:nmax)
    integer, allocatable :: qn(:), ql(:), qs(:)   !< level 2 only: n, l, s of the pair states
  end type jchan

  type jlevel
    integer :: n = 0, nch = 0, jmax2 = 0, tmax2 = 0
    type(jchan), allocatable :: c(:)
    integer, allocatable :: idx(:, :, :)      !< (0:jmax2, 0:1, 0:tmax2) -> channel (0: none)
  end type jlevel

  type tower
    integer :: amax = 0, ntot = 0, twoTA = 0
    type(jlevel), allocatable :: lev(:)
  end type tower

  !> P_(n-1,n) restricted to one channel and quanta of level n - 2 (make_pieces)
  type piece
    integer :: nk = 0, ngam = 0
    integer, allocatable :: kr(:), kq(:)
    real(dp), allocatable :: r(:, :)
  end type piece

  type rotblk
    type(twoblock) :: tb
    real(dp), allocatable :: e(:, :)
    integer, allocatable :: idx(:, :, :)      !< (n1, l1, l2) -> state of the block
  end type rotblk

  !> exp(theta G) in all blocks (E, Lambda), E <= emax; with rowphase the rows carry (-1)^l2 (reflection of pi_2)
  type rotset
    integer :: emax = -1
    real(dp) :: theta = 0.0_dp
    type(rotblk), allocatable :: r(:, :)
  end type rotset

  interface
    subroutine scipy_dgemm_64(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      import :: dp, i8
      character :: ta, tb
      integer(i8) :: m, n, k, lda, ldb, ldc
      real(dp) :: alpha, beta, a(lda, *), b(ldb, *), c(ldc, *)
    end subroutine scipy_dgemm_64
    subroutine scipy_dsyrk_64(uplo, tr, n, k, alpha, a, lda, beta, c, ldc)
      import :: dp, i8
      character :: uplo, tr
      integer(i8) :: n, k, lda, ldc
      real(dp) :: alpha, beta, a(lda, *), c(ldc, *)
    end subroutine scipy_dsyrk_64
    subroutine scipy_dpotrf_64(uplo, n, a, lda, info)
      import :: dp, i8
      character :: uplo
      integer(i8) :: n, lda, info
      real(dp) :: a(lda, *)
    end subroutine scipy_dpotrf_64
    subroutine scipy_dtrsm_64(side, uplo, ta, diag, m, n, alpha, a, lda, b, ldb)
      import :: dp, i8
      character :: side, uplo, ta, diag
      integer(i8) :: m, n, lda, ldb
      real(dp) :: alpha, a(lda, *), b(ldb, *)
    end subroutine scipy_dtrsm_64
  end interface
contains

  subroutine w_init()
    integer :: i
    if (wready) return
    lfd(0) = 0.0_dp
    do i = 1, nlf
      lfd(i) = lfd(i - 1) + log(real(i, dp))
    end do
    wready = .true.
    call ho_init()
  end subroutine w_init

  pure real(dp) function hat(twoj) result(h)
    integer, intent(in) :: twoj
    h = sqrt(twoj + 1.0_dp)
  end function hat

  pure real(dp) function ldel(a, b, c) result(d)
    integer, intent(in) :: a, b, c
    d = lfd((a + b - c) / 2) + lfd((a - b + c) / 2) + lfd((-a + b + c) / 2) - lfd((a + b + c) / 2 + 1)
  end function ldel

  !> 6j symbol in double precision (twice the quantum numbers); for the small angular momenta of this folder
  pure real(dp) function w6(a, b, c, d, e, f) result(w)
    integer, intent(in) :: a, b, c, d, e, f
    integer :: k, k1, k2
    real(dp) :: pre, s
    w = 0.0_dp
    if (.not. (tri(a, b, c) .and. tri(a, e, f) .and. tri(d, b, f) .and. tri(d, e, c))) return
    pre = 0.5_dp * (ldel(a, b, c) + ldel(a, e, f) + ldel(d, b, f) + ldel(d, e, c))
    k1 = max(a + b + c, a + e + f, d + b + f, d + e + c) / 2
    k2 = min(a + b + d + e, b + c + e + f, a + c + d + f) / 2
    s = 0.0_dp
    do k = k1, k2
      s = s + (1 - 2 * mod(k, 2)) * exp(pre + lfd(k + 1) - lfd(k - (a + b + c) / 2) - lfd(k - (a + e + f) / 2) &
          - lfd(k - (d + b + f) / 2) - lfd(k - (d + e + c) / 2) - lfd((a + b + d + e) / 2 - k) &
          - lfd((b + c + e + f) / 2 - k) - lfd((a + c + d + f) / 2 - k))
    end do
    w = s
  end function w6

  !> 9j symbol {a b c; d e f; g h i} (twice the quantum numbers)
  pure real(dp) function w9(a, b, c, d, e, f, g, h, i) result(w)
    integer, intent(in) :: a, b, c, d, e, f, g, h, i
    integer :: x
    w = 0.0_dp
    if (.not. (tri(a, b, c) .and. tri(d, e, f) .and. tri(g, h, i) .and. tri(a, d, g) .and. tri(b, e, h) .and. tri(c, f, i))) return
    do x = max(abs(a - i), abs(d - h), abs(b - f)), min(a + i, d + h, b + f), 2
      w = w + (1 - 2 * mod(abs(x), 2)) * (x + 1) * w6(a, b, c, f, i, x) * w6(d, e, f, b, x, h) * w6(g, h, i, x, a, d)
    end do
  end function w9

  !> c = c + alpha a b
  subroutine gemm_acc(alpha, a, b, c)
    real(dp), intent(in) :: alpha, a(:, :), b(:, :)
    real(dp), intent(inout) :: c(:, :)
    if (size(a, 2) /= size(b, 1) .or. size(c, 1) /= size(a, 1) .or. size(c, 2) /= size(b, 2)) stop 'gemm_acc: shapes'
    if (size(c) == 0 .or. size(a, 2) == 0) return
    call scipy_dgemm_64('N', 'N', int(size(a, 1), i8), int(size(b, 2), i8), int(size(a, 2), i8), alpha, a, &
                        int(size(a, 1), i8), b, int(size(b, 1), i8), 1.0_dp, c, int(size(c, 1), i8))
  end subroutine gemm_acc

  subroutine rot_make(rs, theta, emax, rowphase)
    type(rotset), intent(out) :: rs
    real(dp), intent(in) :: theta
    integer, intent(in) :: emax
    logical, intent(in) :: rowphase
    real(dp), allocatable :: g(:, :)
    integer :: E, L, i
    rs%emax = emax; rs%theta = theta
    allocate (rs%r(0:emax, 0:emax))
    do E = 0, emax
      do L = 0, E
        associate (r => rs%r(E, L))
          call twoblock_make(E, L, r%tb)
          if (r%tb%d == 0) cycle
          allocate (g(r%tb%d, r%tb%d), r%e(r%tb%d, r%tb%d), r%idx(0:E / 2, 0:E, 0:E)); r%idx = 0
          call twoblock_gen(r%tb, g); call expm_skew(theta, g, r%e)
          do i = 1, r%tb%d
            if (rowphase) r%e(i, :) = phase(r%tb%l2(i)) * r%e(i, :)
            r%idx(r%tb%n1(i), r%tb%l1(i), r%tb%l2(i)) = i
          end do
          deallocate (g)
        end associate
      end do
    end do
  end subroutine rot_make

  !> Number of states of the channel with N quanta
  pure integer function chan_dimn(c, N) result(d)
    type(jchan), intent(in) :: c
    integer, intent(in) :: N
    d = 0
    if (N < 0 .or. N > c%nmax) return
    d = c%off(N + 1) - c%off(N)
  end function chan_dimn

  pure integer function find_group(b, cp, n, l, twoj) result(g)
    type(jblock), intent(in) :: b
    integer, intent(in) :: cp, n, l, twoj
    integer :: k
    g = 0
    do k = 1, b%ngrp
      if (b%gcp(k) == cp .and. b%gn(k) == n .and. b%gl(k) == l .and. b%gj(k) == twoj) then
        g = k; return
      end if
    end do
  end function find_group

  subroutine level_alloc(lv, n, ntot, tmax2)
    type(jlevel), intent(out) :: lv
    integer, intent(in) :: n, ntot, tmax2
    lv%n = n; lv%jmax2 = 2 * ntot + n; lv%tmax2 = tmax2; lv%nch = 0
    allocate (lv%idx(0:lv%jmax2, 0:1, 0:tmax2)); lv%idx = 0
    allocate (lv%c((lv%jmax2 + 1) * (tmax2 + 1)))
  end subroutine level_alloc

  !> Levels 1 .. amax with N <= ntot.  The isospins of level n are those that can lead to twoTA at level amax.
  !> With twoJA, parA only this channel is built at level amax (>= 4).  With product = .true. the level amax (>= 5)
  !> is the product level (rows, no antisymmetrisation; header of the module).
  subroutine tower_build(tw, amax, twoTA, ntot, verbose, twoJA, parA, product)
    type(tower), intent(out) :: tw
    integer, intent(in) :: amax, twoTA, ntot
    logical, intent(in) :: verbose
    integer, intent(in), optional :: twoJA, parA
    logical, intent(in), optional :: product
    logical :: prod
    type(rotset) :: rs
    integer :: n, tcap, twoT, twoJ, par, N_, k, nstates
    integer(8) :: c0, c1, rate
    call w_init()
    prod = .false.; if (present(product)) prod = product
    if (prod .and. amax < 5) stop 'tower_build: the product level must be level 5 or higher'
    call system_clock(c0, rate)
    call execute_command_line('mkdir -p ' // trim(tower_dir))
    tw%amax = amax; tw%ntot = ntot; tw%twoTA = twoTA
    allocate (tw%lev(amax))
    ! ---- level 1
    call level_alloc(tw%lev(1), 1, 0, 1)
    tw%lev(1)%nch = 1; tw%lev(1)%idx(1, 0, 1) = 1
    associate (c => tw%lev(1)%c(1))
      c%twoJ = 1; c%par = 0; c%twoT = 1; c%nmax = 0; c%d = 1
      allocate (c%off(0:1), c%b(0:0)); c%off = [0, 1]; c%b(0)%ncol = 1
    end associate
    if (amax >= 2) call level2(tw, min(2, twoTA + amax - 2))
    if (amax >= 3) call level3(tw, min(3, twoTA + amax - 3))
    do n = 4, amax
      tcap = min(n, twoTA + amax - n)
      call level_alloc(tw%lev(n), n, ntot, tcap)
      if (prod .and. n == amax) then
        call build_level(tw, n, tcap, rs, amax, twoTA, twoJA, parA, .true.)
      else
        call rot_make(rs, atan2(sqrt(real(n * (n - 2), dp)), 1.0_dp), ntot, .true.)
        call build_level(tw, n, tcap, rs, amax, twoTA, twoJA, parA)
      end if
      call system_clock(c1)
      if (verbose) then
        nstates = 0
        do k = 1, tw%lev(n)%nch
          nstates = nstates + tw%lev(n)%c(k)%d
        end do
        if (prod .and. n == amax) then
          write (*, '(a,i2,a,i4,a,i10,a,f8.1,a)') ' level', n, ':', tw%lev(n)%nch, ' channels,', nstates, &
            ' product states (not antisymmetrised) (', real(c1 - c0, dp) / rate, ' s)'
        else
          write (*, '(a,i2,a,i4,a,i8,a,es9.2,a,f8.1,a)') ' level', n, ':', tw%lev(n)%nch, ' channels,', nstates, &
            ' antisymmetric states, max |e(e-1)| =', tower_dev, ' (', real(c1 - c0, dp) / rate, ' s)'
        end if
      end if
    end do
    N_ = 0
  end subroutine tower_build

  !> All blocks of level n >= 4 (only the channel (twoJA, parA, twoTA) at the top level, if given), then the channels
  subroutine build_level(tw, n, tcap, rs, amax, twoTA, twoJA, parA, product)
    type(tower), intent(inout) :: tw
    integer, intent(in) :: n, tcap, amax, twoTA
    type(rotset), intent(in) :: rs
    integer, intent(in), optional :: twoJA, parA
    logical, intent(in), optional :: product
    type(jblock), allocatable :: bl(:)
    integer, allocatable :: bj(:), bp(:), bt(:), bn(:), ord(:)
    integer :: pass, nb, twoT, twoJ, par, nq, nm, ib, ii, nt, k, nc, i0, i1
    logical :: prodl
    nt = omp_get_max_threads()
    do pass = 1, 2
      nb = 0
      do twoT = mod(n, 2), tcap, 2
        do twoJ = mod(n, 2), 2 * tw%ntot + n, 2
          do par = 0, 1
            if (n == amax .and. present(twoJA) .and. present(parA)) then
              if (twoJ /= twoJA .or. par /= parA .or. twoT /= twoTA) cycle
            end if
            nm = tw%ntot; if (mod(tw%ntot, 2) /= par) nm = tw%ntot - 1
            do nq = par, nm, 2
              nb = nb + 1
              if (pass == 2) then
                bj(nb) = twoJ; bp(nb) = par; bt(nb) = twoT; bn(nb) = nq
              end if
            end do
          end do
        end do
      end do
      if (pass == 1) allocate (bj(nb), bp(nb), bt(nb), bn(nb), bl(nb), ord(nb))
    end do
    do ib = 1, nb
      call block_rows(tw, n, bj(ib), bt(ib), bn(ib), bl(ib))
    end do
    prodl = .false.; if (present(product)) prodl = product
    if (prodl) then
      do ib = 1, nb
        bl(ib)%ident = .true.; bl(ib)%ncol = bl(ib)%nrow
      end do
    end if
    if (.not. prodl) then
      ! largest blocks first
      ord = [(ib, ib = 1, nb)]
      do ib = 2, nb
        k = ord(ib); ii = ib - 1
        do while (ii >= 1)
          if (bl(ord(ii))%nrow >= bl(k)%nrow) exit
          ord(ii + 1) = ord(ii); ii = ii - 1
        end do
        ord(ii + 1) = k
      end do
      do ii = 1, nb
        ib = ord(ii)
        if (bl(ib)%nrow > tower_nbig) call block_states(tw, n, bj(ib), bt(ib), bn(ib), bl(ib), rs)
      end do
      call la_threads(1)
      !$omp parallel do private(ii, ib) schedule(dynamic, 1)
      do ii = 1, nb
        ib = ord(ii)
        if (bl(ib)%nrow <= tower_nbig) call block_states(tw, n, bj(ib), bt(ib), bn(ib), bl(ib), rs)
      end do
      !$omp end parallel do
      call la_threads(nt)
    end if
    ! channels
    i0 = 1
    do while (i0 <= nb)
      i1 = i0
      do while (i1 < nb)
        if (bj(i1 + 1) /= bj(i0) .or. bp(i1 + 1) /= bp(i0) .or. bt(i1 + 1) /= bt(i0)) exit
        i1 = i1 + 1
      end do
      k = sum(bl(i0:i1)%ncol)
      if (k > 0) then
        nc = tw%lev(n)%nch + 1
        associate (c => tw%lev(n)%c(nc))
          c%twoJ = bj(i0); c%par = bp(i0); c%twoT = bt(i0); c%d = k
          c%nmax = tw%ntot; if (mod(tw%ntot, 2) /= c%par) c%nmax = tw%ntot - 1
          allocate (c%off(0:c%nmax + 1), c%b(0:c%nmax)); c%off = 0
          k = 0
          do nq = 0, c%nmax
            c%off(nq) = k
            if (mod(nq, 2) /= c%par) cycle
            do ib = i0, i1
              if (bn(ib) == nq) then
                call move_alloc_block(bl(ib), c%b(nq)); k = k + c%b(nq)%ncol
              end if
            end do
          end do
          c%off(c%nmax + 1) = k
        end associate
        tw%lev(n)%nch = nc; tw%lev(n)%idx(bj(i0), bp(i0), bt(i0)) = nc
      end if
      i0 = i1 + 1
    end do
  end subroutine build_level

  subroutine move_alloc_block(a, b)
    type(jblock), intent(inout) :: a
    type(jblock), intent(out) :: b
    b%nrow = a%nrow; b%ncol = a%ncol; b%ngrp = a%ngrp; b%ident = a%ident
    call move_alloc(a%gcp, b%gcp); call move_alloc(a%gn, b%gn); call move_alloc(a%gl, b%gl); call move_alloc(a%gj, b%gj)
    call move_alloc(a%goff, b%goff); call move_alloc(a%gdim, b%gdim)
    if (allocated(a%B)) call move_alloc(a%B, b%B)
  end subroutine move_alloc_block

  subroutine level2(tw, tcap)
    type(tower), intent(inout) :: tw
    integer, intent(in) :: tcap
    integer :: twoT, J, par, N, l, s, k, pass, g, nn, twoj, col, ntot, nc
    ntot = tw%ntot
    call level_alloc(tw%lev(2), 2, ntot, tcap)
    do twoT = 0, tcap, 2
      do J = 0, ntot + 1
        do par = 0, 1
          nc = tw%lev(2)%nch + 1
          associate (c => tw%lev(2)%c(nc))
            c%twoJ = 2 * J; c%par = par; c%twoT = twoT
            c%nmax = ntot; if (mod(ntot, 2) /= par) c%nmax = ntot - 1
            if (c%nmax < 0) cycle
            allocate (c%off(0:c%nmax + 1)); c%off = 0
            do pass = 1, 2
              k = 0
              do N = 0, c%nmax
                c%off(N) = k
                if (mod(N, 2) /= par) cycle
                do l = max(0, J - 1), min(J + 1, N)
                  if (mod(l, 2) /= par) cycle
                  do s = 0, 1
                    if (.not. tri(2 * l, 2 * s, 2 * J)) cycle
                    if (2 * pair_isospin(l, s) /= twoT) cycle
                    k = k + 1
                    if (pass == 2) then
                      c%qn(k) = (N - l) / 2; c%ql(k) = l; c%qs(k) = s
                    end if
                  end do
                end do
              end do
              c%off(c%nmax + 1) = k
              if (pass == 1) then
                c%d = k; allocate (c%qn(k), c%ql(k), c%qs(k))
              end if
            end do
            if (c%d == 0) then
              deallocate (c%off, c%qn, c%ql, c%qs); cycle
            end if
            allocate (c%b(0:c%nmax))
            do N = par, c%nmax, 2
              associate (b => c%b(N))
                b%ncol = c%off(N + 1) - c%off(N)
                if (b%ncol == 0) cycle
                do pass = 1, 2
                  g = 0
                  do l = max(0, J - 1), min(J + 1, N)
                    if (mod(l, 2) /= par) cycle
                    nn = (N - l) / 2
                    do twoj = abs(2 * l - 1), 2 * l + 1, 2
                      if (.not. tri(1, twoj, 2 * J)) cycle
                      g = g + 1
                      if (pass == 2) then
                        b%gcp(g) = 1; b%gn(g) = nn; b%gl(g) = l; b%gj(g) = twoj; b%goff(g) = g - 1; b%gdim(g) = 1
                        do col = 1, b%ncol
                          k = c%off(N) + col
                          if (c%ql(k) /= l) cycle
                          s = c%qs(k)
                          b%B(g, col) = phase((twoj + 1) / 2 + s) * hat(twoj) * hat(2 * s) * w6(2 * l, 1, twoj, 1, 2 * J, 2 * s)
                        end do
                      end if
                    end do
                  end do
                  if (pass == 1) then
                    b%ngrp = g; b%nrow = g
                    allocate (b%gcp(g), b%gn(g), b%gl(g), b%gj(g), b%goff(g), b%gdim(g), b%B(g, b%ncol)); b%B = 0.0_dp
                  end if
                end do
                do col = 1, b%ncol
                  tower_dev = max(tower_dev, abs(sum(b%B(:, col)**2) - 1.0_dp))
                end do
              end associate
            end do
            tw%lev(2)%nch = nc; tw%lev(2)%idx(2 * J, par, twoT) = nc
          end associate
        end do
      end do
    end do
  end subroutine level2

  subroutine level3(tw, tcap)
    type(tower), intent(inout) :: tw
    integer, intent(in) :: tcap
    type(a3set) :: set
    type(chan) :: ch
    integer :: twoT, twoJ, par, nm, N, a0, dN, cp, l2, twoI, n2, Np, dimn, g, ip, k, n1, l1, s, j1, ig, pass, ntot, nc, a, row
    ntot = tw%ntot
    call level_alloc(tw%lev(3), 3, ntot, tcap)
    do twoT = 1, tcap, 2
      call a3_build(set, ntot, ntot, twoT, .false.)
      do twoJ = 1, 2 * ntot + 3, 2
        do par = 0, 1
          nm = ntot; if (mod(ntot, 2) /= par) nm = ntot - 1
          if (nm < par) cycle
          call a3_chan(set, twoJ, par, nm, ch)
          if (ch%d == 0) then
            call a3_free_chan(ch); cycle
          end if
          nc = tw%lev(3)%nch + 1
          associate (c => tw%lev(3)%c(nc))
            c%twoJ = twoJ; c%par = par; c%twoT = twoT; c%nmax = nm; c%d = ch%d
            allocate (c%off(0:nm + 1), c%b(0:nm))
            do N = 0, nm + 1
              c%off(N) = count(ch%aN < N)
            end do
            do a = 2, ch%d
              if (ch%aN(a) < ch%aN(a - 1)) stop 'level3: states of a3basis are not ordered in N'
            end do
            do N = par, nm, 2
              a0 = c%off(N); dN = c%off(N + 1) - a0
              associate (b => c%b(N))
                b%ncol = dN
                if (dN == 0) cycle
                do pass = 1, 2
                  g = 0; row = 0
                  do cp = 1, tw%lev(2)%nch
                    associate (p => tw%lev(2)%c(cp))
                      if (tri(p%twoT, 1, twoT)) then
                        do l2 = 0, N
                          do twoI = abs(2 * l2 - 1), 2 * l2 + 1, 2
                            if (.not. tri(p%twoJ, twoI, twoJ)) cycle
                            do n2 = 0, (N - l2) / 2
                              Np = N - 2 * n2 - l2
                              dimn = chan_dimn(p, Np)
                              if (dimn == 0) cycle
                              g = g + 1
                              if (pass == 2) then
                                b%gcp(g) = cp; b%gn(g) = n2; b%gl(g) = l2; b%gj(g) = twoI; b%goff(g) = row; b%gdim(g) = dimn
                                do ip = 1, dimn
                                  k = p%off(Np) + ip
                                  n1 = p%qn(k); l1 = p%ql(k); s = p%qs(k); j1 = p%twoJ / 2
                                  ig = ch%idx(n1, l1, s, j1 - l1, n2, l2, (twoI - 2 * l2 + 3) / 2)
                                  if (ig == 0) stop 'level3: jj state of a3basis not found'
                                  b%B(row + ip, :) = ch%B(ig, a0 + 1:a0 + dN)
                                end do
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
                    allocate (b%gcp(g), b%gn(g), b%gl(g), b%gj(g), b%goff(g), b%gdim(g), b%B(row, dN)); b%B = 0.0_dp
                  end if
                end do
                do a = 1, dN
                  tower_dev = max(tower_dev, abs(sum(b%B(:, a)**2) - 1.0_dp))
                end do
              end associate
            end do
            tw%lev(3)%nch = nc; tw%lev(3)%idx(twoJ, par, twoT) = nc
          end associate
          call a3_free_chan(ch)
        end do
      end do
    end do
  end subroutine level3

  !> Rows (groups) of the block with nq quanta of the channel (twoJ, parity of nq, twoT) of level n >= 4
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

  !> Matrix of P_(n-1,n) in pieces, one for every channel and quanta (cg, ngq) of the grandparent level n - 2:
  !>   P = sum_pieces T^T R T,   T(k, gamma, i) = row gamma of the group q_k of the parent block, column i of the
  !> parent state in the row group r_k of the block.  R is symmetrised.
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

  !> Rows of the parent block that belong to the group q of the parent and the row group r of the block
  subroutine piece_parent(tw, n, nq, b, ir, cp, npq)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, nq, ir
    type(jblock), intent(in) :: b
    integer, intent(out) :: cp, npq
    cp = b%gcp(ir); npq = nq - 2 * b%gn(ir) - b%gl(ir)
  end subroutine piece_parent

  !> c = alpha op(a) b + beta c  (a, b, c contiguous copies are made by the compiler where needed)
  subroutine dgemm_s(ta, tb, m, nc, kk, alpha, a, bm, beta, c)
    character, intent(in) :: ta, tb
    integer, intent(in) :: m, nc, kk
    real(dp), intent(in) :: alpha, beta, a(:, :), bm(:, :)
    real(dp), intent(inout) :: c(:, :)
    if (m == 0 .or. nc == 0) return
    call scipy_dgemm_64(ta, tb, int(m, i8), int(nc, i8), int(kk, i8), alpha, a, int(size(a, 1), i8), bm, int(size(bm, 1), i8), &
                        beta, c, int(size(c, 1), i8))
  end subroutine dgemm_s

  !> px = P x (x, px: dd x mc).  Z = rows of the parent blocks, Z_r = B_parent(r) x_r for every row group r of the
  !> block; then for every piece Z -> R Z on its rows; then px_r = B_parent(r)^T Z_r.  Large matrix products only.
  subroutine apply_p(tw, n, nq, b, pcs, npc, dd, mc, x, px)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, nq, npc, dd, mc
    type(jblock), intent(in) :: b
    type(piece), intent(in) :: pcs(:)
    real(dp), intent(in) :: x(dd, mc)
    real(dp), intent(out) :: px(dd, mc)
    real(dp), allocatable :: z(:, :), w(:, :), tx(:, :, :), tz(:, :, :)
    integer, allocatable :: zoff(:)
    integer :: ir, cp, npq, nzr, ip, k, nk, ngam, r0, gm, j
    integer(i8) :: pn, gd, mc8, nz8, dd8, c0, c1, crate
    logical :: prof
    prof = .not. omp_in_parallel()
    allocate (zoff(b%ngrp + 1))
    nzr = 0
    do ir = 1, b%ngrp
      zoff(ir) = nzr
      call piece_parent(tw, n, nq, b, ir, cp, npq)
      nzr = nzr + tw%lev(n - 1)%c(cp)%b(npq)%nrow
    end do
    zoff(b%ngrp + 1) = nzr
    allocate (z(mc, nzr), w(mc, nzr)); w = 0.0_dp
    mc8 = mc; nz8 = nzr; dd8 = dd
    if (prof) call system_clock(c0, crate)
    do ir = 1, b%ngrp
      call piece_parent(tw, n, nq, b, ir, cp, npq)
      associate (pb => tw%lev(n - 1)%c(cp)%b(npq))
        pn = pb%nrow; gd = pb%ncol
        call scipy_dgemm_64('T', 'T', mc8, pn, gd, 1.0_dp, x(b%goff(ir) + 1, 1), dd8, pb%B, pn, 0.0_dp, z(1, zoff(ir) + 1), mc8)
      end associate
    end do
    if (prof) then
      call system_clock(c1); tprof(1) = tprof(1) + real(c1 - c0, dp) / crate; c0 = c1
    end if
    do ip = 1, npc
      nk = pcs(ip)%nk; ngam = pcs(ip)%ngam
      allocate (tx(mc, ngam, nk), tz(mc, ngam, nk))
      !$omp parallel do private(k, ir, cp, npq, r0, j) schedule(static)
      do k = 1, nk
        ir = pcs(ip)%kr(k); call piece_parent(tw, n, nq, b, ir, cp, npq)
        r0 = zoff(ir) + tw%lev(n - 1)%c(cp)%b(npq)%goff(pcs(ip)%kq(k))
        tx(:, :, k) = z(:, r0 + 1:r0 + ngam)
      end do
      !$omp end parallel do
      if (prof) then
        call system_clock(c1); tprof(2) = tprof(2) + real(c1 - c0, dp) / crate; c0 = c1
        nflop(1) = nflop(1) + 2_8 * nk * nk * ngam * mc
      end if
      ! tz(:, :, k) = sum_k' R(k, k') tx(:, :, k')   (R symmetric)
      call scipy_dgemm_64('N', 'N', int(ngam, i8) * mc8, int(nk, i8), int(nk, i8), 1.0_dp, tx, int(ngam, i8) * mc8, &
                          pcs(ip)%r, int(nk, i8), 0.0_dp, tz, int(ngam, i8) * mc8)
      if (prof) then
        call system_clock(c1); tprof(3) = tprof(3) + real(c1 - c0, dp) / crate; c0 = c1
      end if
      !$omp parallel do private(k, ir, cp, npq, r0, j) schedule(static)
      do k = 1, nk
        ir = pcs(ip)%kr(k); call piece_parent(tw, n, nq, b, ir, cp, npq)
        r0 = zoff(ir) + tw%lev(n - 1)%c(cp)%b(npq)%goff(pcs(ip)%kq(k))
        w(:, r0 + 1:r0 + ngam) = tz(:, :, k)
      end do
      !$omp end parallel do
      deallocate (tx, tz)
      if (prof) then
        call system_clock(c1); tprof(2) = tprof(2) + real(c1 - c0, dp) / crate; c0 = c1
      end if
    end do
    deallocate (z)
    do ir = 1, b%ngrp
      call piece_parent(tw, n, nq, b, ir, cp, npq)
      associate (pb => tw%lev(n - 1)%c(cp)%b(npq))
        pn = pb%nrow; gd = pb%ncol
        call scipy_dgemm_64('T', 'T', gd, mc8, pn, 1.0_dp, pb%B, pn, w(1, zoff(ir) + 1), mc8, 0.0_dp, px(b%goff(ir) + 1, 1), dd8)
      end associate
    end do
    if (prof) then
      call system_clock(c1); tprof(4) = tprof(4) + real(c1 - c0, dp) / crate
    end if
  end subroutine apply_p

  !> y = A x = (x - (n - 1) P x)/n, in column chunks that keep the work arrays below about 4 GB
  subroutine apply_a(tw, n, nq, b, pcs, npc, x, y)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, nq, npc
    type(jblock), intent(in) :: b
    type(piece), intent(in) :: pcs(:)
    real(dp), intent(in), contiguous :: x(:, :)
    real(dp), intent(out), contiguous :: y(:, :)
    integer :: mc, dd, ir, cp, npq, nzr, chunk, j0, j1
    dd = size(x, 1); mc = size(x, 2)
    nzr = 0
    do ir = 1, b%ngrp
      call piece_parent(tw, n, nq, b, ir, cp, npq)
      nzr = nzr + tw%lev(n - 1)%c(cp)%b(npq)%nrow
    end do
    chunk = max(16, int(2.5e8_dp / max(nzr, 1)))
    do j0 = 1, mc, chunk
      j1 = min(mc, j0 + chunk - 1)
      call apply_p(tw, n, nq, b, pcs, npc, dd, j1 - j0 + 1, x(:, j0:j1), y(:, j0:j1))
    end do
    y = (x - real(n - 1, dp) * y) / n
  end subroutine apply_a

  !> Orthonormal basis s(:, 1:nkeep) of the columns of y (Gram matrix and its eigenvectors)
  subroutine orthonormalise(y, s, nkeep)
    real(dp), intent(in) :: y(:, :)
    real(dp), allocatable, intent(out) :: s(:, :)
    integer, intent(out) :: nkeep
    real(dp), allocatable :: g(:, :), w(:), v(:, :)
    integer :: m, i
    m = size(y, 2)
    allocate (g(m, m), w(m))
    call tmm(y, y, g); g = 0.5_dp * (g + transpose(g))
    call symeig(g, w)
    nkeep = count(w > 1.0e-10_dp * max(w(m), 1.0e-300_dp))
    allocate (v(m, nkeep), s(size(y, 1), nkeep))
    do i = 1, nkeep
      v(:, i) = g(:, m - nkeep + i) / sqrt(w(m - nkeep + i))
    end do
    call mm(y, v, s)
  end subroutine orthonormalise

  !> Orthonormalisation of the (nearly orthonormal, full-rank) columns of y by Cholesky: s = y R^-1, R^T R = y^T y
  subroutine orth_chol(y, s, nkeep)
    real(dp), intent(in) :: y(:, :)
    real(dp), allocatable, intent(out) :: s(:, :)
    integer, intent(out) :: nkeep
    real(dp), allocatable :: g(:, :)
    integer(i8) :: m, dd, info
    dd = size(y, 1); m = size(y, 2)
    allocate (g(m, m), s(dd, m))
    call scipy_dsyrk_64('U', 'T', m, dd, 1.0_dp, y, dd, 0.0_dp, g, m)
    call scipy_dpotrf_64('U', m, g, m, info)
    if (info /= 0) then
      deallocate (s); call orthonormalise(y, s, nkeep); return
    end if
    s = y
    call scipy_dtrsm_64('R', 'U', 'N', 'N', dd, m, 1.0_dp, g, m, s, dd)
    nkeep = int(m)
  end subroutine orth_chol

  !> Antisymmetric states of the block (rows already set): from the cache, or computed and cached
  subroutine block_states(tw, n, twoJ, twoT, nq, b, rs)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, twoJ, twoT, nq
    type(jblock), intent(inout) :: b
    type(rotset), intent(in) :: rs
    type(piece), allocatable :: pcs(:)
    integer :: npc, dd, d4, m, ip, k, kp, ir, cp, npq, q, qp, i, j, u, nk1, nk2
    integer(8) :: seed
    real(dp), allocatable :: pm(:, :), ev(:), x(:, :), y(:, :), s1(:, :), s2(:, :), tmp(:, :)
    real(dp) :: trp, d4f, dev
    logical :: ex
    character(500) :: fn, tmpn
    integer(8) :: t0, t1, t2, rate, ta, tb
    real :: tapp, tort
    dd = b%nrow; b%ncol = 0
    if (dd == 0) return
    write (fn, '(a,a,i0,a,i0,a,i0,a,i0,a,i0,a)') trim(tower_dir), '/L', n, '_J', twoJ, '_P', mod(nq, 2), '_T', twoT, '_N', nq, '.bin'
    inquire (file=fn, exist=ex)
    if (ex) then
      call block_read(fn, b)
      return
    end if
    call system_clock(t0, rate)
    call make_pieces(tw, n, twoJ, twoT, nq, b, rs, pcs, npc)
    call system_clock(t1)
    tapp = 0.0; tort = 0.0
    dev = 0.0_dp
    if (trim(tower_method) == 'eig' .or. dd <= 400) then
      ! ---- full matrix of the antisymmetriser and its eigenvectors
      allocate (pm(dd, dd), x(dd, dd))
      do i = 1, dd
        x(:, i) = 0.0_dp; x(i, i) = 1.0_dp
      end do
      call apply_a(tw, n, nq, b, pcs, npc, x, pm)
      deallocate (x)
      pm = 0.5_dp * (pm + transpose(pm))
      allocate (ev(dd))
      call symeig(pm, ev)
      dev = maxval(abs(ev * (ev - 1.0_dp)))
      d4 = count(ev > 0.5_dp)
      allocate (b%B(dd, d4)); b%ncol = d4
      b%B = pm(:, dd - d4 + 1:dd)
    else
      ! ---- number of antisymmetric states = Tr A = (D - (n-1) Tr P)/n
      trp = 0.0_dp
      do ip = 1, npc
        do k = 1, pcs(ip)%nk
          do kp = 1, pcs(ip)%nk
            if (pcs(ip)%kr(kp) /= pcs(ip)%kr(k)) cycle
            ir = pcs(ip)%kr(k); call piece_parent(tw, n, nq, b, ir, cp, npq)
            associate (pb => tw%lev(n - 1)%c(cp)%b(npq))
              q = pb%goff(pcs(ip)%kq(k)); qp = pb%goff(pcs(ip)%kq(kp))
              trp = trp + pcs(ip)%r(kp, k) * sum(pb%B(q + 1:q + pcs(ip)%ngam, :) * pb%B(qp + 1:qp + pcs(ip)%ngam, :))
            end associate
          end do
        end do
      end do
      d4f = (dd - (n - 1) * trp) / n
      d4 = nint(d4f)
      dev = max(dev, abs(d4f - d4))
      if (d4 > 0) then
        ! ---- antisymmetriser applied to d4 + 8 random vectors, orthonormalised, applied again
        m = min(dd, d4 + 8)
        allocate (x(dd, m), y(dd, m))
        seed = 1 + mod(int(n, 8) * 1000003_8 + int(twoJ, 8) * 10007_8 + int(twoT, 8) * 101_8 + int(nq, 8) * 7_8, 2147483646_8)
        do j = 1, m
          do i = 1, dd
            seed = mod(seed * 48271_8, 2147483647_8)
            x(i, j) = real(seed, dp) / 2147483647.0_dp - 0.5_dp
          end do
        end do
        call system_clock(ta)
        call apply_a(tw, n, nq, b, pcs, npc, x, y)
        call system_clock(tb); tapp = tapp + real(tb - ta) / rate
        deallocate (x)
        call system_clock(ta)
        call orthonormalise(y, s1, nk1)
        call system_clock(tb); tort = tort + real(tb - ta) / rate
        deallocate (y)
        allocate (y(dd, nk1))
        call system_clock(ta)
        call apply_a(tw, n, nq, b, pcs, npc, s1, y)
        call system_clock(tb); tapp = tapp + real(tb - ta) / rate
        dev = max(dev, real(abs(nk1 - d4), dp), maxval(abs(y - s1)))
        deallocate (s1)
        call system_clock(ta)
        call orth_chol(y, s2, nk2)
        call system_clock(tb); tort = tort + real(tb - ta) / rate
        deallocate (y)
        call move_alloc(s2, b%B); b%ncol = nk2
      else
        allocate (b%B(dd, 0))
      end if
    end if
    !$omp critical (tower_dev_update)
    tower_dev = max(tower_dev, dev)
    !$omp end critical (tower_dev_update)
    call system_clock(t2)
    if (tower_verbose) write (*, '(a,i2,a,i3,a,i2,a,i3,a,i7,a,i6,a,i5,a,f8.2,a,f8.2,a,f7.2,a,f7.2,a,es9.2)') '   block L', n, ' J', twoJ, ' T', twoT, &
      ' N', nq, ': rows', dd, ', states', b%ncol, ', pieces', npc, ', R', real(t1 - t0) / rate, ' s, states', real(t2 - t1) / rate, ' s (A x', tapp, ', orth.', tort, '), dev', dev
    write (tmpn, '(a,a,i0,a,i0)') trim(fn), '.tmp', getpid(), '_', omp_get_thread_num()
    open (newunit=u, file=tmpn, access='stream', form='unformatted', status='replace', action='write')
    write (u) int([dd, b%ncol, b%ngrp], 4); write (u) b%B
    close (u)
    call rename(trim(tmpn), trim(fn))
  end subroutine block_states

  !> x = m B(g0+1 : g0+nr, :)^T  (m: (d, ncol), amplitudes on the states of the block; x: (d, nr), on the rows of
  !> one group).  With the unit matrix of a product level: the columns g0+1 .. g0+nr of m.
  subroutine bsel_right(b, g0, nr, m, x)
    type(jblock), intent(in) :: b
    integer, intent(in) :: g0, nr
    real(dp), intent(in) :: m(:, :)
    real(dp), intent(out) :: x(:, :)
    if (b%ident) then
      x = m(:, g0 + 1:g0 + nr)
    else
      x = matmul(m, transpose(b%B(g0 + 1:g0 + nr, :)))
    end if
  end subroutine bsel_right

  !> o = o + y B(g0+1 : g0+nr, :)  (y: (d, nr); o: (d, ncol)).  Product level: y added to the columns g0+1 .. g0+nr.
  subroutine bsel_left(b, g0, nr, y, o)
    type(jblock), intent(in) :: b
    integer, intent(in) :: g0, nr
    real(dp), intent(in) :: y(:, :)
    real(dp), intent(inout) :: o(:, :)
    if (b%ident) then
      o(:, g0 + 1:g0 + nr) = o(:, g0 + 1:g0 + nr) + y
    else
      o = o + matmul(y, b%B(g0 + 1:g0 + nr, :))
    end if
  end subroutine bsel_left

  subroutine block_read(fn, b)
    character(*), intent(in) :: fn
    type(jblock), intent(inout) :: b
    integer(4) :: hd(3)
    integer :: u
    open (newunit=u, file=fn, access='stream', form='unformatted', status='old', action='read')
    read (u) hd
    if (hd(1) /= b%nrow .or. hd(3) /= b%ngrp) stop 'jtower: cached block does not fit (delete the tower folder)'
    b%ncol = hd(2); allocate (b%B(b%nrow, b%ncol)); read (u) b%B
    close (u)
  end subroutine block_read
end module jtower
