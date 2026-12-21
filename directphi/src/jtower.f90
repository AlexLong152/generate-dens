!> Antisymmetric Jacobi oscillator states of n = 1 .. A nucleons ("tower"), each level expanded in
!> [antisymmetric state of n-1 nucleons] x [nucleon n]:
!>
!>   |n; (J par T), N, i> = sum_rows B(row, i) |[parent (J_p T_p), N_p, i_p] x [(n_x l_x 1/2) j_x]; J T>,
!>   N = N_p + 2 n_x + l_x,  coupling (J_p j_x) J, (T_p 1/2) T.
!>
!> The columns of B are the coefficients of fractional parentage; they are the amplitudes Phi_1[beta] of the
!> cluster states beta of n nucleons.  Coordinates as in ../../hobasis: nucleon n has the momentum q_n = k_n in the c.m.
!> frame of the nucleons 1 .. n, dimensionless pi_(n-1) = q_n b sqrt(n/(n-1)), oscillator functions of ho_lib
!> (Y_lm of the momentum direction, no factors i^l).
!>
!>   level 0: no nucleon; one state (J = 0, T = 0, N = 0).  It is the parent of level 1 and stands for the
!>            spectators of an amplitude in which all nucleons are active.
!>   level 1: one state (J = 1/2, T = 1/2, N = 0), written as [level 0] x [nucleon in the state n = 0, l = 0,
!>            j = 1/2]: one row, B = 1.  The oscillator of this row carries no quanta; with it the step of step3
!>            needs no separate case when the last spectator becomes active.
!>   level 2: pair states (n (l s) j t) of a3basis/pairme, p = (k1 - k2)/2 = -q_2 (hence a factor (-1)^l), spins
!>            coupled (s_1 s_2) s; B is the recoupling [1/2, (l 1/2) j_x] J -> (l (1/2 1/2) s) J, restricted to the
!>            antisymmetric pair states, (-1)^(l+s+t) = -1.
!>   level 3: the states of a3basis (same order, so that the matrices of a3_srg_t apply), B = its jj expansion.
!>   level n >= 4: eigenvectors with eigenvalue 1 of the antisymmetriser (1 - (n-1) P_(n-1,n))/n in the basis of the
!>            rows, for every block (J, par, T, N).  P_(n-1,n) exchanges the last two nucleons:
!>              P = [(-1)^l_n exp(theta_n G) on (pi_(n-2), pi_(n-1))] x [spin exchange] x [isospin exchange],
!>              cos(theta_n) = 1/(n-1), sin(theta_n) = sqrt(n (n-2))/(n-1),
!>            evaluated with the parents expanded once more, [gamma (n-2 nucleons) x nucleon n-1] x nucleon n.
!>
!> Product level (tower_build with product = .true. or nprod): the level is not antisymmetrised.  Its "states" are the
!> rows themselves, [state of level n-1] x [nucleon n], so B is the unit matrix; it is not stored (jblock%ident).  A
!> spectator cluster written in this basis carries the same amplitudes as in the antisymmetric basis, multiplied by B
!> (an isometry), so every density summed over the spectators is the same.  Used for the spectators of Phi_2 and Phi_1
!> (phi3_dens), whose levels then need no tables, and for level n + 1 of the solver, where the antisymmetriser of the
!> rows takes the place of B B^T (qrows_apply of step3).
!>
!> The antisymmetric states of a block are fixed only up to a rotation.  Every block of a level n >= 4 is therefore
!> computed once and kept in tower_dir (three nucleons: in the folder of a3basis); all later files (amplitudes,
!> densities) refer to these states.  A block depends on the blocks of the lower levels: every file carries a fingerprint
!> of the parent states it is expanded in, and a file made with other parents is made again (block_check).
module jtower
  use kinds, only: int32, int64, dp, i8
  use, intrinsic :: iso_fortran_env, only: sp => real32
  use sysutil, only: process_id, rename_file
  use fastla, only: mm, tmm, symeig, la_threads, scipy_dgemm_64, scipy_dsyrk_64, scipy_dpotrf_64, scipy_dtrsm_64
  use ho_lib, only: ho_init, tri, twoblock, twoblock_make, twoblock_gen, expm_skew, phase
  use pairme, only: pair_isospin
  use a3basis, only: a3set, a3_build, chan, a3_chan, a3_free_chan
  use omp_lib, only: omp_get_max_threads, omp_get_thread_num, omp_in_parallel
  implicit none
  private
  public :: jblock, jchan, jlevel, tower, tower_build, rotset, rotblk, rot_make, w6, w9, hat, tower_dir, tower_dev, &
            tower_set_dir, chan_dimn, bsel_right, piece, make_pieces, apply_a, tower_caps, apply_a_ip, tower_load, &
            tower_free, tower_single, brows, sp, bs_mm

  ! ---- state, written by the routines of this module only (protected)
  !> folder of the blocks (tower_set_dir).  GENDENS_ROOT: top folder of the repository (Makefile)
  character(400), protected :: tower_dir = GENDENS_ROOT//'/directphi/output/tower'
  real(dp), protected :: tower_dev = 0.0_dp   !< largest |e (e - 1)| of the antisymmetriser eigenvalues, and of the checks
  ! ---- settings of the algorithm (compile time)
  character(*), parameter :: tower_method = 'proj'   !< proj: antisymmetriser applied to vectors; eig: full diagonalisation
  integer, parameter :: tower_nbig = 3000            !< blocks with more rows are built one at a time with all threads
  real(dp), parameter :: tower_wmax = 1.0e6_dp       !< elements of each work array of P, per thread (4.2e6 in a parallel region)
  logical, parameter :: tower_verbose = .false.      !< one line per computed block
  integer, parameter :: bs_chunk = 262144            !< single-precision B: elements converted at a time (brows)
  character(8), parameter :: file_mark = 'TOWER-m1'  !< in front of the two fingerprints at the end of a file of tower_dir
  ! ---- table of ln n! for w6 and w9, filled once by w_init (tower_build calls it before any parallel region)
  integer, parameter :: nlf = 400             !< largest n of the table
  real(dp) :: lfd(0:nlf)                      !< lfd(n) = ln n!
  logical :: wready = .false.                 !< the table is filled
  integer :: nremade = 0                      !< files of tower_dir replaced by the current tower_build (block_check)
  real(dp), parameter :: dev_max = 1.0e-6_dp  !< largest deviation of an antisymmetriser that is accepted (usual: 1e-14)

  !> Parent expansion of the states with N quanta of one channel.  Group g: parent channel gcp, nucleon (gn gl gj),
  !> rows goff+1 .. goff+gdim = the parent states with N - 2 gn - gl quanta, in their order.
  type jblock
    integer :: nrow = 0, ncol = 0, ngrp = 0   !< rows; columns (antisymmetric states); row groups
    logical :: ident = .false.                !< product level: B = unit matrix (nrow x nrow), not stored
    integer, allocatable :: gcp(:), gn(:), gl(:), gj(:), goff(:), gdim(:)   !< (ngrp) labels of the groups; gj = 2 j_x
    real(dp), allocatable :: B(:, :)          !< (nrow, ncol) coefficients of fractional parentage
    real(sp), allocatable :: Bs(:, :)         !< B rounded to single precision (tower_single); B is then not kept
    integer(int64) :: mark = 0                !< fingerprint of the states: of B and of the marks of the parents (mark_states)
  end type jblock

  !> One channel (J, parity, T) of a level: its states, ordered in N, and their parent expansion
  type jchan
    integer :: twoJ = 0, par = 0, twoT = 0, nmax = -1, d = 0   !< 2J, parity (0: +, 1: -), 2T; largest N; number of states
    integer, allocatable :: off(:)            !< (0:nmax+1): the states with N quanta are off(N)+1 .. off(N+1)
    type(jblock), allocatable :: b(:)         !< (0:nmax); no rows where N does not have the parity of the channel
    integer, allocatable :: qn(:), ql(:), qs(:)   !< level 2 only: n, l, s of the pair states
  end type jchan

  !> Level n of the tower: all channels of the states of n nucleons
  type jlevel
    integer :: n = 0, nch = 0, jmax2 = 0, tmax2 = 0   !< nucleons; number of channels; largest 2J and 2T
    type(jchan), allocatable :: c(:)          !< the first nch elements are used
    integer, allocatable :: idx(:, :, :)      !< (0:jmax2, 0:1, 0:tmax2) -> channel (0: none)
  end type jlevel

  !> Levels 0 .. amax.  After tower_build the programs set amax to A, from which step3 and the densities take the
  !> number of spectators and the kinematics; lev keeps the levels that were built.
  type tower
    integer :: amax = 0, ntot = 0, twoTA = 0   !< highest level (later A); largest N; 2T of the highest level
    type(jlevel), allocatable :: lev(:)       !< (0:amax), amax of tower_build
  end type tower

  !> P_(n-1,n) restricted to one channel and quanta of level n - 2 (make_pieces).  A row k is a row group of the block
  !> together with a row group of its parent block, i.e. the states of the nucleons n and n - 1; on the ngam states of the
  !> other n - 2 nucleons P is the unit matrix.
  type piece
    integer :: nk = 0, ngam = 0               !< rows k; states of the n - 2 nucleons
    integer, allocatable :: kr(:), kq(:)      !< (nk) row group of the block, row group of its parent block
    real(dp), allocatable :: r(:, :)          !< (nk, nk) matrix R of P between the rows k
    ! compact form (make_pieces with compact, r not kept): the factors of R, which piece_apply uses without forming R,
    !   R(k', k) = iso(k', k) sum_m (-1)^(S+1) am(m, k') e_Lambda(pos(Lambda, k'), pos(Lambda, k)) am(m, k),
    !   m = (j12, Lambda, S),  iso(k', k) = u(1, k') u(1, k) - u(0, k') u(0, k)
    !   am sparse by columns k: entries aoff(k)+1 .. aoff(k+1) with the row am_m and the value am_v
    !   slots: the pairs (m, position of the pair state in the rotation) that occur; sl(j): slot of the entry j of am,
    !   soff(m)+1 .. soff(m+1): the slots of m, sp: their positions (piece_apply)
    integer :: eq = 0, nm = 0, ns = 0         !< quanta of the nucleons n - 1 and n; number of m; number of slots
    integer, allocatable :: pos(:, :), aoff(:), am_m(:), sl(:), soff(:), sp(:)   !< pos(0:eq, nk): place in the block e_Lambda
    real(dp), allocatable :: am_v(:), u(:, :)   !< u(t, k), t = 0, 1: isospin of the nucleons n - 1 and n
  end type piece

  !> One block (E, Lambda) of a rotation of two momenta
  type rotblk
    type(twoblock) :: tb                      !< its states (n1 l1, n2 l2) Lambda with E quanta
    real(dp), allocatable :: e(:, :)          !< (d, d) matrix of the rotation, d = tb%d
    integer, allocatable :: idx(:, :, :)      !< (n1, l1, l2) -> state of the block (0: none)
  end type rotblk

  !> exp(theta G) in all blocks (E, Lambda), E <= emax; with rowphase the rows carry (-1)^l2 (reflection of pi_2)
  type rotset
    integer :: emax = -1                      !< largest E
    real(dp) :: theta = 0.0_dp                !< angle (radian)
    type(rotblk), allocatable :: r(:, :)      !< (0:emax, 0:emax): E, Lambda <= E
  end type rotset
contains

  !> Folder of the blocks for all later calls of tower_build.
  subroutine tower_set_dir(dir)
    character(*), intent(in) :: dir
    if (len_trim(dir) == 0) error stop 'tower_set_dir: empty folder name'
    if (len_trim(dir) > len(tower_dir)) error stop 'tower_set_dir: the path is too long'
    tower_dir = trim(dir)
  end subroutine tower_set_dir

  !> Table of the logarithms of the factorials for w6 and w9, and the tables of ho_lib (done once).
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

  !> sqrt(2 j + 1) for twoj = 2 j.
  pure real(dp) function hat(twoj) result(h)
    integer, intent(in) :: twoj
    h = sqrt(twoj + 1.0_dp)
  end function hat

  !> Logarithm of the triangle coefficient Delta(a b c)^2 (twice the quantum numbers).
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
    ! Racah formula in logarithms; k runs over the values for which no factorial has a negative argument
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

  !> Rotations exp(theta G) of the two-oscillator blocks (E, L) for E <= emax, with the index of their states (n1, l1,
  !> l2); rowphase multiplies row i by (-1)^l2.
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
          ! (n1, l1, l2) labels the state: n2 = (E - l1 - l2)/2 - n1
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

  !> Allocates the list of channels of level n for N <= ntot and isospins up to tmax2 / 2.
  subroutine level_alloc(lv, n, ntot, tmax2)
    type(jlevel), intent(out) :: lv
    integer, intent(in) :: n, ntot, tmax2
    lv%n = n; lv%jmax2 = 2 * ntot + n; lv%tmax2 = tmax2; lv%nch = 0
    allocate (lv%idx(0:lv%jmax2, 0:1, 0:tmax2)); lv%idx = 0
    allocate (lv%c((lv%jmax2 + 1) * (tmax2 + 1)))
  end subroutine level_alloc

  !> Levels 0 .. amax with N <= ntot.  The isospins of level n go up to 2T = twoTA + amax - n (at most n), the largest
  !> that can lead to twoTA at level amax.  With twoJA, parA only the channel (twoJA, parA, twoTA) is built at level amax
  !> (>= 4).  With product = .true. the level amax (>= 4) is the product level (rows, no antisymmetrisation; header of
  !> the module).  With nprod (>= 4) every level n >= nprod is a product level: its rows are [row of level n - 1] x
  !> [nucleon] (spectators of several nucleons in the product basis [antisymmetric state of nprod - 1 nucleons] x
  !> [nucleon] x ... x [nucleon]).
  !> With ncap the antisymmetric levels n >= 4 are built for N <= ncap only (the product level keeps N <= ntot, with
  !> the parents it finds): the clusters of a nucleus whose other nucleons carry at least ntot - ncap quanta.
  !> With chcap (tower_caps) every channel (2J, parity, 2T) of an antisymmetric level n >= 4 is built up to its own
  !> largest N, chcap(2J, parity, 2T, n), in addition to ncap (no block if it is below the lowest N of the parity).
  !> With release = .true. the matrices B of the levels n >= 4 are not kept: a level is read from tower_dir only while
  !> level n + 1 is computed from it, and released when that is done (a computed top level at the end).  The row
  !> groups and dimensions stay; tower_load reads the matrices of a level when they are needed, tower_free releases
  !> them again.  verbose: one line per level n >= 4 with its number of states and the time since the start.
  subroutine tower_build(tw, amax, twoTA, ntot, verbose, twoJA, parA, product, ncap, nprod, chcap, release)
    type(tower), intent(out) :: tw
    integer, intent(in) :: amax, twoTA, ntot
    logical, intent(in) :: verbose
    integer, intent(in), optional :: twoJA, parA
    logical, intent(in), optional :: product
    integer, intent(in), optional :: ncap
    integer, intent(in), optional :: nprod
    integer, intent(in), optional :: chcap(0:, 0:, 0:, 0:)
    logical, intent(in), optional :: release
    logical :: prod, lazy
    type(rotset) :: rs
    integer :: n, tcap, k, nstates, nl, np0
    integer(int64) :: c0, c1, rate
    call w_init()
    prod = .false.; if (present(product)) prod = product
    if (prod .and. amax < 4) error stop 'tower_build: the product level must be level 4 or higher'
    ! np0: lowest product level (amax + 1: none)
    np0 = amax + 1; if (prod) np0 = amax
    if (present(nprod)) np0 = min(np0, nprod)
    if (np0 < 4) error stop 'tower_build: the product levels must be level 4 or higher'
    call system_clock(c0, rate)
    call execute_command_line('mkdir -p "' // trim(tower_dir) // '"')
    tw%amax = amax; tw%ntot = ntot; tw%twoTA = twoTA
    allocate (tw%lev(0:amax))
    ! ---- level 0 (no nucleon) and level 1 = [level 0] x [nucleon without quanta]
    call level_alloc(tw%lev(0), 0, 0, 0)
    tw%lev(0)%nch = 1; tw%lev(0)%idx(0, 0, 0) = 1
    associate (c => tw%lev(0)%c(1))
      c%twoJ = 0; c%par = 0; c%twoT = 0
      c%nmax = 0; c%d = 1
      allocate (c%off(0:1), c%b(0:0)); c%off = [0, 1]; c%b(0)%ncol = 1
    end associate
    call level_alloc(tw%lev(1), 1, 0, 1)
    tw%lev(1)%nch = 1; tw%lev(1)%idx(1, 0, 1) = 1
    associate (c => tw%lev(1)%c(1))
      c%twoJ = 1; c%par = 0; c%twoT = 1
      c%nmax = 0; c%d = 1
      allocate (c%off(0:1), c%b(0:0)); c%off = [0, 1]
      associate (b => c%b(0))
        b%nrow = 1; b%ncol = 1; b%ngrp = 1
        allocate (b%gcp(1), b%gn(1), b%gl(1), b%gj(1), b%goff(1), b%gdim(1), b%B(1, 1))
        b%gcp = 1; b%gn = 0; b%gl = 0; b%gj = 1
        b%goff = 0; b%gdim = 1; b%B = 1.0_dp
      end associate
    end associate
    ! 2T <= twoTA + amax - n: every further nucleon changes 2T by one
    if (amax >= 2) call level2(tw, min(2, twoTA + amax - 2))
    if (amax >= 3) call level3(tw, min(3, twoTA + amax - 3))
    do n = 4, amax
      tcap = min(n, twoTA + amax - n)
      call level_alloc(tw%lev(n), n, ntot, tcap)
      lazy = .false.; if (present(release)) lazy = release
      if (n >= np0) then
        call build_level(tw, n, tcap, rs, amax, twoTA, ntot, twoJA, parA, .true.)
      else
        nl = ntot; if (present(ncap)) nl = min(ntot, ncap)
        ! spatial part of P_(n-1,n): tan(theta_n) = sqrt(n (n-2)), rows with (-1)^l_n
        call rot_make(rs, atan2(sqrt(real(n * (n - 2), dp)), 1.0_dp), ntot, .true.)
        if (present(chcap)) then
          call build_level(tw, n, tcap, rs, amax, twoTA, nl, twoJA, parA, lcap=chcap(:, :, :, n), lazy=lazy)
        else
          call build_level(tw, n, tcap, rs, amax, twoTA, nl, twoJA, parA, lazy=lazy)
        end if
      end if
      ! the level below is no longer needed for building
      if (lazy) call tower_free(tw, n - 1)
      if (lazy .and. n == amax) call tower_free(tw, n)
      call system_clock(c1)
      if (nremade > 0) write (*, '(a,i2,a,i6,a)') ' level', n, ':', nremade, &
        ' files made with other parent states, or by an older version without fingerprints, were made again'
      nremade = 0
      if (verbose) then
        nstates = 0
        do k = 1, tw%lev(n)%nch
          nstates = nstates + tw%lev(n)%c(k)%d
        end do
        if (n >= np0) then
          write (*, '(a,i2,a,i4,a,i10,a,f8.1,a)') ' level', n, ':', tw%lev(n)%nch, ' channels,', nstates, &
            ' product states (not antisymmetrised) (', real(c1 - c0, dp) / rate, ' s)'
        else
          write (*, '(a,i2,a,i4,a,i8,a,es9.2,a,f8.1,a)') ' level', n, ':', tw%lev(n)%nch, ' channels,', nstates, &
            ' antisymmetric states, max |e(e-1)| =', tower_dev, ' (', real(c1 - c0, dp) / rate, ' s)'
        end if
      end if
    end do
  end subroutine tower_build

  !> All blocks of level n >= 4 (only the channel (twoJA, parA, twoTA) at the top level, if given), then the channels.
  !> tcap: largest 2T of the level; rs: rotation of P_(n-1,n) (not used for a product level); product: the rows are the
  !> states.  lcap(2J, parity, 2T): largest N of the channel (tower_caps), below nlev.
  subroutine build_level(tw, n, tcap, rs, amax, twoTA, nlev, twoJA, parA, product, lcap, lazy)
    type(tower), intent(inout) :: tw
    integer, intent(in) :: n, tcap, amax, twoTA
    integer, intent(in) :: nlev                  !< largest N of the blocks of this level
    type(rotset), intent(in) :: rs
    integer, intent(in), optional :: twoJA, parA
    logical, intent(in), optional :: product
    integer, intent(in), optional :: lcap(0:, 0:, 0:)
    logical, intent(in), optional :: lazy        !< blocks found in tower_dir: dimensions only, no matrix B
    type(jblock), allocatable :: bl(:)
    integer, allocatable :: bj(:), bp(:), bt(:), bn(:), ord(:)
    integer :: pass, nb, twoT, twoJ, par, nq, nm, ib, ii, nt, k, nc, i0, i1
    logical :: prodl, lz, ex
    nt = omp_get_max_threads()
    ! ---- labels (2J, parity, 2T, N) of all blocks, the blocks of a channel consecutive and ascending in N; the first
    !      pass counts them
    do pass = 1, 2
      nb = 0
      do twoT = mod(n, 2), tcap, 2
        do twoJ = mod(n, 2), 2 * tw%ntot + n, 2
          do par = 0, 1
            if (n == amax .and. present(twoJA) .and. present(parA)) then
              if (twoJ /= twoJA .or. par /= parA .or. twoT /= twoTA) cycle
            end if
            ! largest N of the channel, lowered to an N of its parity
            nm = nlev
            if (present(lcap)) nm = min(nlev, lcap(twoJ, par, twoT))
            if (mod(nm, 2) /= par) nm = nm - 1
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
    ! ---- rows of the blocks; for a product level that is all, the rows are the states
    do ib = 1, nb
      call block_rows(tw, n, bj(ib), bt(ib), bn(ib), bl(ib))
    end do
    prodl = .false.; if (present(product)) prodl = product
    if (prodl) then
      do ib = 1, nb
        bl(ib)%ident = .true.; bl(ib)%ncol = bl(ib)%nrow
      end do
    end if
    lz = .false.; if (present(lazy)) lz = lazy
    if (.not. prodl .and. n >= 5) then
      ! a block to be computed needs the matrices of the level below (they may have been released)
      do ib = 1, nb
        if (bl(ib)%nrow == 0) cycle
        call block_check(block_file(n, bj(ib), bt(ib), bn(ib)), bl(ib), mark_parents(tw, n, bn(ib), bl(ib)), ex)
        if (.not. ex) then
          call tower_load(tw, n - 1); exit
        end if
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
      ! blocks above tower_nbig one at a time with all threads, then the others in parallel with one thread each
      do ii = 1, nb
        ib = ord(ii)
        if (bl(ib)%nrow > tower_nbig) call block_states(tw, n, bj(ib), bt(ib), bn(ib), bl(ib), rs, lz)
      end do
      call la_threads(1)
      !$omp parallel do private(ii, ib) schedule(dynamic, 1)
      do ii = 1, nb
        ib = ord(ii)
        if (bl(ib)%nrow <= tower_nbig) call block_states(tw, n, bj(ib), bt(ib), bn(ib), bl(ib), rs, lz)
      end do
      !$omp end parallel do
      call la_threads(nt)
    end if
    ! ---- channels: the consecutive blocks i0 .. i1 with the same (J, parity, T); a channel without states is left out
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
          c%nmax = maxval(bn(i0:i1))
          allocate (c%off(0:c%nmax + 1), c%b(0:c%nmax)); c%off = 0
          ! off(N) for every N: the states with fewer quanta; at the N of the other parity there are none to add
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

  !> Moves the block a (labels of the row groups and matrix B) to b.
  subroutine move_alloc_block(a, b)
    type(jblock), intent(inout) :: a
    type(jblock), intent(out) :: b
    b%nrow = a%nrow; b%ncol = a%ncol; b%ngrp = a%ngrp; b%ident = a%ident
    call move_alloc(a%gcp, b%gcp); call move_alloc(a%gn, b%gn); call move_alloc(a%gl, b%gl); call move_alloc(a%gj, b%gj)
    call move_alloc(a%goff, b%goff); call move_alloc(a%gdim, b%gdim)
    if (allocated(a%B)) call move_alloc(a%B, b%B)
    b%mark = a%mark
  end subroutine move_alloc_block

  !> Level 2: the antisymmetric pair states (n (l s) J, T) by channel (J, parity, T <= tcap / 2), ordered in N, and
  !> their blocks in [level 1] x [nucleon 2].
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
            ! ---- pair states ordered by N, l, s: 2 n + l = N, T from the Pauli principle, (-1)^(l+s+T) = -1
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
                ! ---- rows [nucleon 1] x [(n l 1/2) j_x] with 2 n + l = N, one row per group: level 1 has one state
                do pass = 1, 2
                  g = 0
                  do l = max(0, J - 1), min(J + 1, N)
                    if (mod(l, 2) /= par) cycle
                    nn = (N - l) / 2
                    do twoj = abs(2 * l - 1), 2 * l + 1, 2
                      if (.not. tri(1, twoj, 2 * J)) cycle
                      g = g + 1
                      if (pass == 2) then
                        b%gcp(g) = 1; b%gn(g) = nn; b%gl(g) = l
                        b%gj(g) = twoj; b%goff(g) = g - 1; b%gdim(g) = 1
                        ! recoupling [1/2, (l 1/2) j_x] J -> (l (1/2 1/2) s) J, diagonal in n and l:
                        !   B = (-1)^(j_x+1/2+s) hat(j_x) hat(s) {l 1/2 j_x; 1/2 J s},  the phase includes the (-1)^l of p = -q_2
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
                ! the recoupling is orthogonal: every column has the norm 1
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

  !> Level 3: the antisymmetric three-nucleon states of a3basis by channel (J, parity, T <= tcap / 2) and their
  !> expansion in [pair state] x [nucleon 3].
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
            c%twoJ = twoJ; c%par = par; c%twoT = twoT
            c%nmax = nm; c%d = ch%d
            allocate (c%off(0:nm + 1), c%b(0:nm))
            ! off(N) counts the states with fewer quanta, which come first (checked below)
            do N = 0, nm + 1
              c%off(N) = count(ch%aN < N)
            end do
            do a = 2, ch%d
              if (ch%aN(a) < ch%aN(a - 1)) error stop 'level3: states of a3basis are not ordered in N'
            end do
            do N = par, nm, 2
              a0 = c%off(N); dN = c%off(N + 1) - a0
              associate (b => c%b(N))
                b%ncol = dN
                if (dN == 0) cycle
                ! ---- rows [pair state of level 2] x [(n2 l2 1/2) I], in the order of block_rows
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
                                b%gcp(g) = cp; b%gn(g) = n2; b%gl(g) = l2
                                b%gj(g) = twoI; b%goff(g) = row; b%gdim(g) = dimn
                                ! row = jj state ig of a3basis; the last two indices of idx: j1 - l1, and 1, 2 for I = l2 -+ 1/2
                                do ip = 1, dimn
                                  k = p%off(Np) + ip
                                  n1 = p%qn(k); l1 = p%ql(k); s = p%qs(k); j1 = p%twoJ / 2
                                  ig = ch%idx(n1, l1, s, j1 - l1, n2, l2, (twoI - 2 * l2 + 3) / 2)
                                  if (ig == 0) error stop 'level3: jj state of a3basis not found'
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
                ! norm 1 only if every jj component of the states has found its row
                do a = 1, dN
                  tower_dev = max(tower_dev, abs(sum(b%B(:, a)**2) - 1.0_dp))
                end do
                if (tw%amax >= 4) b%mark = mark_states(b, 1_int64)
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
    ! groups ordered by parent channel, l, j_x, n; the parents carry N_p = N - 2 n - l quanta.  The first pass counts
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
                    b%gcp(g) = cp; b%gn(g) = nn; b%gl(g) = l
                    b%gj(g) = twoj1; b%goff(g) = row; b%gdim(g) = dimn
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
  !> compact > 0: where it saves memory (nk > 48), R is not formed; the piece keeps its
  !> factors (recoupling of the two nucleons to their pair, isospin, positions in the rotation rs), about 6 numbers per
  !> row k instead of nk, and apply_p uses them directly (piece_apply).  R depends on the labels of the rows only
  !> through these factors and the two-nucleon rotation, so that its rank is that of the pair space, not nk.
  !> b: the block (its row groups), rs: rotation of P_(n-1,n) (rot_make with rowphase), npc: number of pieces.
  subroutine make_pieces(tw, n, twoJ, twoT, nq, b, rs, pcs, npc, compact)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, twoJ, twoT, nq
    type(jblock), intent(in) :: b
    type(rotset), intent(in) :: rs
    type(piece), allocatable, intent(out) :: pcs(:)
    integer, intent(out) :: npc
    integer, intent(in), optional :: compact     !< > 0: compact pieces where they save memory
    integer :: pass, cp, npq, cg, ngq, ngam, eq, nk, k, kp, ir, iq, m, nm, lam, sp, j12, ig, jg2, tg2, j12lo, j12hi, nj, lmx, ipass
    integer, allocatable :: kr(:), kq(:), kny(:), kly(:), kjy(:), kjp(:), ktp(:), knx(:), klx(:), kjx(:), pos(:, :)
    real(dp), allocatable :: am(:, :), rk(:, :)
    real(dp) :: v, iso, f
    logical :: cmp
    integer :: cmcols
    cmcols = 0; if (present(compact)) cmcols = compact
    cmp = cmcols > 0
    ! ipass = 1 counts the pieces, ipass = 2 computes them
    do ipass = 1, 2
      npc = 0
      do cg = 1, tw%lev(n - 2)%nch
        jg2 = tw%lev(n - 2)%c(cg)%twoJ; tg2 = tw%lev(n - 2)%c(cg)%twoT
        do ngq = tw%lev(n - 2)%c(cg)%par, nq, 2
          ngam = chan_dimn(tw%lev(n - 2)%c(cg), ngq)
          if (ngam == 0) cycle
          ! quanta of the nucleons n - 1 (n_y l_y j_y) and n (n_x l_x j_x) together, conserved by the exchange
          eq = nq - ngq
          do pass = 1, 2
            nk = 0
            ! rows k: a group ir of the block and a group iq of its parent block that leads to this grandparent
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
          ! ---- am(m, k), m = (j12, Lambda, S): the row k on the coupled states of the two nucleons,
          !      [(J_g j_y) J_p, j_x] J -> [J_g, (j_y j_x) j12] J  and  (l_y 1/2) j_y, (l_x 1/2) j_x -> [(l_y l_x) Lambda, S] j12
          j12lo = abs(jg2 - twoJ) / 2; j12hi = (jg2 + twoJ) / 2; nj = j12hi - j12lo + 1
          lmx = eq
          nm = nj * (lmx + 1) * 2
          allocate (am(nm, nk), pos(0:lmx, nk)); am = 0.0_dp; pos = 0
          !$omp parallel do private(k, j12, lam, sp, m, f) schedule(dynamic, 8)
          do k = 1, nk
            ! position of the orbital state in the block (eq, Lambda) of the rotation
            do lam = abs(kly(k) - klx(k)), min(kly(k) + klx(k), lmx)
              pos(lam, k) = rs%r(eq, lam)%idx(kny(k), kly(k), klx(k))
              if (pos(lam, k) == 0) error stop 'make_pieces: orbital state not found'
            end do
            do j12 = j12lo, j12hi
              if (.not. tri(kjy(k), kjx(k), 2 * j12)) cycle
              ! (-1)^(J_g+j_y+j_x+J) hat(J_p) hat(j12) {J_g j_y J_p; j_x J j12}, times hat(j_y) hat(j_x) of the 9j coefficient
              f = phase((jg2 + kjy(k) + kjx(k) + twoJ) / 2) * hat(kjp(k)) * hat(2 * j12) &
                  * w6(jg2, kjy(k), kjp(k), kjx(k), twoJ, 2 * j12) * hat(kjy(k)) * hat(kjx(k))
              if (f == 0.0_dp) cycle
              do lam = abs(kly(k) - klx(k)), min(kly(k) + klx(k), lmx)
                do sp = 0, 1
                  if (.not. tri(2 * lam, 2 * sp, 2 * j12)) cycle
                  m = ((j12 - j12lo) * (lmx + 1) + lam) * 2 + sp + 1
                  am(m, k) = f * hat(2 * lam) * hat(2 * sp) &
                    * w9(2 * kly(k), 1, kjy(k), 2 * klx(k), 1, kjx(k), 2 * lam, 2 * sp, 2 * j12)
                end do
              end do
            end do
          end do
          !$omp end parallel do
          ! compact unless R is small (nk <= 48: tx R needs fewer products than piece_apply, about 26 nk per column)
          if (cmp .and. nk > 48) then
            call piece_compact()
            cycle
          end if
          ! ---- R = [isospin] x [spin (-1)^(S+1)] x [orbital e_Lambda] exchange, diagonal in j12, Lambda and S
          allocate (rk(nk, nk))
          !$omp parallel do private(k, kp, j12, lam, sp, m, v, iso, ig, f) schedule(dynamic, 8)
          do k = 1, nk
            do kp = 1, nk
              ! sum over the isospin ig of the two nucleons (formula in piece_compact)
              iso = 0.0_dp
              do ig = 0, 1
                iso = iso + phase(ig + 1) * (2 * ig + 1) * w6(tg2, 1, ktp(kp), 1, twoT, 2 * ig) &
                  * w6(tg2, 1, ktp(k), 1, twoT, 2 * ig)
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
          ! R is symmetric up to rounding; the mean of R and R^T is kept
          pcs(npc)%nk = nk; pcs(npc)%ngam = ngam
          allocate (pcs(npc)%kr(nk), pcs(npc)%kq(nk), pcs(npc)%r(nk, nk))
          pcs(npc)%kr = kr(1:nk); pcs(npc)%kq = kq(1:nk); pcs(npc)%r = 0.5_dp * (rk + transpose(rk))
          deallocate (am, pos, rk)
        end do
      end do
      if (ipass == 1) allocate (pcs(npc))
    end do
  contains

    !> Keeps the factors of the piece npc (am by columns, pos, isospin vectors u) in place of R.
    subroutine piece_compact()
      integer :: nnz, j, kk, mm_
      associate (p => pcs(npc))
        p%nk = nk; p%ngam = ngam; p%eq = eq; p%nm = nm
        allocate (p%kr(nk), p%kq(nk), p%pos(0:lmx, nk), p%aoff(nk + 1), p%u(0:1, nk))
        p%kr = kr(1:nk); p%kq = kq(1:nk); p%pos = pos
        ! am without its zeros, column by column
        nnz = count(am /= 0.0_dp)
        allocate (p%am_m(nnz), p%am_v(nnz))
        j = 0
        do kk = 1, nk
          p%aoff(kk) = j
          do mm_ = 1, nm
            if (am(mm_, kk) == 0.0_dp) cycle
            j = j + 1; p%am_m(j) = mm_; p%am_v(j) = am(mm_, kk)
          end do
          ! iso(k', k) = hat(T_p') hat(T_p) sum_g (-1)^(g+1) (2g + 1) {T_g 1/2 T_p'; 1/2 T g} {T_g 1/2 T_p; 1/2 T g}
          do ig = 0, 1
            p%u(ig, kk) = hat(ktp(kk)) * sqrt(real(2 * ig + 1, dp)) * w6(tg2, 1, ktp(kk), 1, twoT, 2 * ig)
          end do
        end do
        p%aoff(nk + 1) = j
        ! slots (m, position), numbered by m, then position.  sidx: first a mark, then the number of the slot;
        ! m = 2 ((j12 - j12lo) (lmx + 1) + Lambda) + S + 1, so that Lambda = mod((m - 1)/2, lmx + 1)
        block
          integer, allocatable :: sidx(:, :)
          integer :: pmax, l2, ps
          pmax = 1
          do l2 = 0, lmx
            if (allocated(rs%r(eq, l2)%e)) pmax = max(pmax, size(rs%r(eq, l2)%e, 1))
          end do
          allocate (sidx(nm, pmax), p%sl(nnz), p%soff(nm + 1)); sidx = 0
          do kk = 1, nk
            do j = p%aoff(kk) + 1, p%aoff(kk + 1)
              mm_ = p%am_m(j); sidx(mm_, p%pos(mod((mm_ - 1) / 2, lmx + 1), kk)) = 1
            end do
          end do
          p%ns = count(sidx /= 0); allocate (p%sp(p%ns))
          j = 0
          do mm_ = 1, nm
            p%soff(mm_) = j
            do ps = 1, pmax
              if (sidx(mm_, ps) == 0) cycle
              j = j + 1; sidx(mm_, ps) = j; p%sp(j) = ps
            end do
          end do
          p%soff(nm + 1) = j
          do kk = 1, nk
            do j = p%aoff(kk) + 1, p%aoff(kk + 1)
              mm_ = p%am_m(j); p%sl(j) = sidx(mm_, p%pos(mod((mm_ - 1) / 2, lmx + 1), kk))
            end do
          end do
        end block
      end associate
      deallocate (am, pos)
    end subroutine piece_compact
  end subroutine make_pieces

  !> tz = tx R for a compact piece without forming R (tx, tz: l x nk):  tx is collected on the slots (m, position)
  !> with am and the isospin vectors, rotated within every m by e_Lambda (with the exchange phase (-1)^(S+1)), and
  !> spread back.  About 26 nk + sum_m (slots of m)^2 products of columns of length l, against nk^2 for tx R; the
  !> columns in chunks that keep the slot arrays at about 1 million numbers.
  subroutine piece_apply(p, rs, l, tx, tz)
    type(piece), intent(in) :: p
    type(rotset), intent(in) :: rs
    integer(i8), intent(in) :: l
    real(dp), intent(in) :: tx(l, p%nk)
    real(dp), intent(out) :: tz(l, p%nk)
    real(dp), allocatable :: y(:, :, :), yr(:, :, :)
    integer :: k, j, s, s2, ig, m, lam, nl
    integer(i8) :: lb, i0, i1, nb
    real(dp) :: f, f0, f1
    ! nl: number of Lambda in the index m; lb: rows of tx in one chunk
    nl = p%eq + 1
    lb = max(1_i8, min(l, 262144_i8 / max(p%ns, 1)))
    allocate (y(lb, p%ns, 0:1), yr(lb, p%ns, 0:1))
    do i0 = 1, l, lb
      i1 = min(l, i0 + lb - 1); nb = i1 - i0 + 1
      y(1:nb, :, :) = 0.0_dp
      ! y(:, s, t) = sum_k u(t, k) am(m, k) tx(:, k) on the slots s = (m, position), t = ig: isospin of the pair
      do k = 1, p%nk
        do j = p%aoff(k) + 1, p%aoff(k + 1)
          s = p%sl(j)
          do ig = 0, 1
            f = p%u(ig, k) * p%am_v(j)
            if (f /= 0.0_dp) y(1:nb, s, ig) = y(1:nb, s, ig) + f * tx(i0:i1, k)
          end do
        end do
      end do
      ! exchange of the orbits and spins within every m, S = mod(m - 1, 2)
      do m = 1, p%nm
        if (p%soff(m + 1) == p%soff(m)) cycle
        lam = mod((m - 1) / 2, nl)
        associate (e => rs%r(p%eq, lam)%e)
          do s = p%soff(m) + 1, p%soff(m + 1)
            yr(1:nb, s, :) = 0.0_dp
            do s2 = p%soff(m) + 1, p%soff(m + 1)
              f = phase(mod(m - 1, 2) + 1) * e(p%sp(s), p%sp(s2))
              if (f /= 0.0_dp) yr(1:nb, s, :) = yr(1:nb, s, :) + f * y(1:nb, s2, :)
            end do
          end do
        end associate
      end do
      ! back to the rows k, with the isospin exchange (-1)^(t+1)
      do k = 1, p%nk
        tz(i0:i1, k) = 0.0_dp
        do j = p%aoff(k) + 1, p%aoff(k + 1)
          s = p%sl(j); f0 = -p%u(0, k) * p%am_v(j); f1 = p%u(1, k) * p%am_v(j)
          tz(i0:i1, k) = tz(i0:i1, k) + f0 * yr(1:nb, s, 0) + f1 * yr(1:nb, s, 1)
        end do
      end do
    end do
  end subroutine piece_apply

  !> Parent of the row group ir of a block b with nq quanta: channel cp of level n - 1 and its quanta npq
  subroutine piece_parent(nq, b, ir, cp, npq)
    integer, intent(in) :: nq, ir
    type(jblock), intent(in) :: b
    integer, intent(out) :: cp, npq
    cp = b%gcp(ir); npq = nq - 2 * b%gn(ir) - b%gl(ir)
  end subroutine piece_parent

  !> px = P x (x, px: dd x mc).  Z = rows of the parent blocks, Z_r = B_parent(r) x_r for every row group r of the
  !> block; then for every piece Z -> R Z on its rows; then px_r = B_parent(r)^T Z_r.  Large matrix products only.
  !> Compact pieces (no R kept) act through their factors and the rotation rs (piece_apply).  dd: rows of the block b (nq
  !> quanta), mc: number of vectors.  z and w hold Z transposed, (mc, rows), so that the rows of a group are contiguous.
  subroutine apply_p(tw, n, nq, b, pcs, npc, dd, mc, x, px, rs)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, nq, npc, dd, mc
    type(jblock), intent(in) :: b
    type(piece), intent(in) :: pcs(:)
    real(dp), intent(in) :: x(dd, mc)
    real(dp), intent(out) :: px(dd, mc)
    type(rotset), intent(in), optional :: rs
    real(dp), allocatable :: z(:, :), w(:, :), tx(:, :, :), tz(:, :, :)
    integer, allocatable :: zoff(:)
    integer :: ir, cp, npq, nzr, ip, k, nk, ngam, r0, q0, q1, qc
    integer(i8) :: pn, gd, mc8, dd8
    ! zoff(ir): offset of the parent block of the group ir in the rows of Z
    allocate (zoff(b%ngrp + 1))
    nzr = 0
    do ir = 1, b%ngrp
      zoff(ir) = nzr
      call piece_parent(nq, b, ir, cp, npq)
      nzr = nzr + tw%lev(n - 1)%c(cp)%b(npq)%nrow
    end do
    zoff(b%ngrp + 1) = nzr
    allocate (z(mc, nzr), w(mc, nzr)); w = 0.0_dp
    mc8 = mc; dd8 = dd
    ! ---- Z_r^T = x_r^T B_parent(r)^T
    do ir = 1, b%ngrp
      call piece_parent(nq, b, ir, cp, npq)
      associate (pb => tw%lev(n - 1)%c(cp)%b(npq))
        pn = pb%nrow; gd = pb%ncol
        if (allocated(pb%Bs)) then
          ! single-precision parent table: its rows in chunks, each converted to double precision
          qc = max(1, bs_chunk / max(1, pb%ncol))
          do q0 = 0, pb%nrow - 1, qc
            q1 = min(pb%nrow, q0 + qc)
            call scipy_dgemm_64('T', 'T', mc8, int(q1 - q0, i8), gd, 1.0_dp, x(b%goff(ir) + 1, 1), dd8, brows(pb, q0, q1 - q0), &
                                int(q1 - q0, i8), 0.0_dp, z(1, zoff(ir) + q0 + 1), mc8)
          end do
        else
          call scipy_dgemm_64('T', 'T', mc8, pn, gd, 1.0_dp, x(b%goff(ir) + 1, 1), dd8, pb%B, pn, 0.0_dp, z(1, zoff(ir) + 1), mc8)
        end if
      end associate
    end do
    ! ---- R of every piece on its rows; a row of Z belongs to one piece and one k only, so that w is written once
    do ip = 1, npc
      nk = pcs(ip)%nk; ngam = pcs(ip)%ngam
      allocate (tx(mc, ngam, nk), tz(mc, ngam, nk))
      !$omp parallel do private(k, ir, cp, npq, r0) schedule(static)
      do k = 1, nk
        ir = pcs(ip)%kr(k); call piece_parent(nq, b, ir, cp, npq)
        r0 = zoff(ir) + tw%lev(n - 1)%c(cp)%b(npq)%goff(pcs(ip)%kq(k))
        tx(:, :, k) = z(:, r0 + 1:r0 + ngam)
      end do
      !$omp end parallel do
      ! tz(:, :, k) = sum_k' R(k, k') tx(:, :, k')   (R symmetric)
      if (allocated(pcs(ip)%r)) then
        call scipy_dgemm_64('N', 'N', int(ngam, i8) * mc8, int(nk, i8), int(nk, i8), 1.0_dp, tx, int(ngam, i8) * mc8, &
                            pcs(ip)%r, int(nk, i8), 0.0_dp, tz, int(ngam, i8) * mc8)
      else
        if (.not. present(rs)) error stop 'apply_p: a compact piece needs its rotation'
        call piece_apply(pcs(ip), rs, int(ngam, i8) * mc8, tx, tz)
      end if
      !$omp parallel do private(k, ir, cp, npq, r0) schedule(static)
      do k = 1, nk
        ir = pcs(ip)%kr(k); call piece_parent(nq, b, ir, cp, npq)
        r0 = zoff(ir) + tw%lev(n - 1)%c(cp)%b(npq)%goff(pcs(ip)%kq(k))
        w(:, r0 + 1:r0 + ngam) = tz(:, :, k)
      end do
      !$omp end parallel do
      deallocate (tx, tz)
    end do
    deallocate (z)
    ! ---- px_r = B_parent(r)^T Z_r; with a table in chunks the first one sets px, the others add to it
    do ir = 1, b%ngrp
      call piece_parent(nq, b, ir, cp, npq)
      associate (pb => tw%lev(n - 1)%c(cp)%b(npq))
        pn = pb%nrow; gd = pb%ncol
        if (allocated(pb%Bs)) then
          qc = max(1, bs_chunk / max(1, pb%ncol))
          do q0 = 0, pb%nrow - 1, qc
            q1 = min(pb%nrow, q0 + qc)
            call scipy_dgemm_64('T', 'T', gd, mc8, int(q1 - q0, i8), 1.0_dp, brows(pb, q0, q1 - q0), int(q1 - q0, i8), &
                                w(1, zoff(ir) + q0 + 1), mc8, merge(0.0_dp, 1.0_dp, q0 == 0), px(b%goff(ir) + 1, 1), dd8)
          end do
        else
          call scipy_dgemm_64('T', 'T', gd, mc8, pn, 1.0_dp, pb%B, pn, w(1, zoff(ir) + 1), mc8, 0.0_dp, px(b%goff(ir) + 1, 1), dd8)
        end if
      end associate
    end do
  end subroutine apply_p

  !> y = A x = (x - (n - 1) P x)/n  (apply_a_ip on a copy of x)
  subroutine apply_a(tw, n, nq, b, pcs, npc, x, y, rs)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, nq, npc
    type(jblock), intent(in) :: b
    type(piece), intent(in) :: pcs(:)
    real(dp), intent(in), contiguous :: x(:, :)
    real(dp), intent(out), contiguous :: y(:, :)
    type(rotset), intent(in), optional :: rs     !< rotation of the compact pieces (make_pieces with compact)
    y = x
    call apply_a_ip(tw, n, nq, b, pcs, npc, y, rs)
  end subroutine apply_a

  !> x <- A x = (x - (n - 1) P x)/n in place, in column chunks that keep the work arrays of P (rows of the parents
  !> times columns) below tower_wmax elements each (about 32 MB for each thread when called inside a parallel
  !> region); besides x only P x of one chunk is held
  subroutine apply_a_ip(tw, n, nq, b, pcs, npc, x, rs)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, nq, npc
    type(jblock), intent(in) :: b
    type(piece), intent(in) :: pcs(:)
    real(dp), intent(inout), contiguous :: x(:, :)
    type(rotset), intent(in), optional :: rs     !< rotation of the compact pieces (make_pieces with compact)
    integer :: mc, dd, ir, cp, npq, nzr, chunk, j0, j1, nt
    dd = size(x, 1); mc = size(x, 2)
    ! rows of all parent blocks: the length of the work arrays of apply_p for one column of x
    nzr = 0
    do ir = 1, b%ngrp
      call piece_parent(nq, b, ir, cp, npq)
      nzr = nzr + tw%lev(n - 1)%c(cp)%b(npq)%nrow
    end do
    chunk = max(16, int(min(tower_wmax / max(nzr, 1), 1.0e9_dp)))
    nt = omp_get_max_threads()
    ! inside a parallel region every thread has its own work arrays: chunks of about 4 million numbers
    if (omp_in_parallel()) chunk = max(16, int(4194304.0_dp / max(nzr, 1)))
    if (omp_in_parallel() .or. nt == 1) then
      do j0 = 1, mc, chunk
        j1 = min(mc, j0 + chunk - 1)
        call chunk_a(j0, j1)
      end do
    else
      ! large block, built alone: the column chunks in parallel, each with one thread in the matrix products
      chunk = max(16, min(chunk, (mc + 2 * nt - 1) / (2 * nt)))
      call la_threads(1)
      !$omp parallel do private(j0, j1) schedule(dynamic, 1)
      do j0 = 1, mc, chunk
        j1 = min(mc, j0 + chunk - 1)
        call chunk_a(j0, j1)
      end do
      !$omp end parallel do
      call la_threads(nt)
    end if
  contains

    !> columns j0 .. j1 of x
    subroutine chunk_a(j0, j1)
      integer, intent(in) :: j0, j1
      real(dp), allocatable :: px(:, :)
      allocate (px(dd, j1 - j0 + 1))
      call apply_p(tw, n, nq, b, pcs, npc, dd, j1 - j0 + 1, x(:, j0:j1), px, rs)
      x(:, j0:j1) = (x(:, j0:j1) - real(n - 1, dp) * px) / n
    end subroutine chunk_a
  end subroutine apply_a_ip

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
    ! smaller eigenvalues belong to linearly dependent columns; the kept ones are the last (ascending order)
    nkeep = count(w > 1.0e-10_dp * max(w(m), 1.0e-300_dp))
    allocate (v(m, nkeep), s(size(y, 1), nkeep))
    do i = 1, nkeep
      v(:, i) = g(:, m - nkeep + i) / sqrt(w(m - nkeep + i))
    end do
    call mm(y, v, s)
  end subroutine orthonormalise

  !> Orthonormalisation of the full-rank columns of y by Cholesky, in place: y <- y R^-1, R^T R = y^T y.  ok = .false.
  !> (y unchanged) if the factorisation fails.
  subroutine orth_chol(y, ok)
    real(dp), intent(inout) :: y(:, :)
    logical, intent(out) :: ok
    real(dp), allocatable :: g(:, :)
    integer(i8) :: m, dd, info
    dd = size(y, 1); m = size(y, 2)
    allocate (g(m, m))
    call scipy_dsyrk_64('U', 'T', m, dd, 1.0_dp, y, dd, 0.0_dp, g, m)
    call scipy_dpotrf_64('U', m, g, m, info)
    ok = info == 0
    if (.not. ok) return
    call scipy_dtrsm_64('R', 'U', 'N', 'N', dd, m, 1.0_dp, g, m, y, dd)
  end subroutine orth_chol

  !> Antisymmetric states of the block (rows already set): from the cache, or computed and cached.  lazy: a block
  !> found in the cache gets its number of states only, not its matrix B (tower_load reads it).
  subroutine block_states(tw, n, twoJ, twoT, nq, b, rs, lazy)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, twoJ, twoT, nq
    type(jblock), intent(inout) :: b
    type(rotset), intent(in) :: rs
    logical, intent(in) :: lazy
    type(piece), allocatable :: pcs(:)
    integer :: npc, dd, d4, m, ip, k, kp, ir, cp, npq, q, qp, i, j, u, nk1, nk2
    integer(int64) :: seed
    real(dp), allocatable :: pm(:, :), ev(:), x(:, :), y(:, :), s1(:, :), s2(:, :), cc(:, :)
    real(dp) :: trp, d4f, dev
    logical :: ex, ok
    integer(int64) :: pmark                     ! fingerprint of the parents
    character(500) :: fn, tmpn
    integer(int64) :: t0, t1, t2, rate, ta, tb
    real(dp) :: tapp, tort
    dd = b%nrow; b%ncol = 0
    if (dd == 0) return
    fn = block_file(n, twoJ, twoT, nq); pmark = mark_parents(tw, n, nq, b)
    call block_check(fn, b, pmark, ex)
    if (ex) then
      if (.not. lazy) call block_read(fn, b)
      return
    end if
    inquire (file=fn, exist=ex)
    if (ex) then
      !$omp atomic
      nremade = nremade + 1
    end if
    call system_clock(t0, rate)
    ! pieces with R formed, as the trace below needs it
    call make_pieces(tw, n, twoJ, twoT, nq, b, rs, pcs, npc)
    call system_clock(t1)
    tapp = 0.0_dp; tort = 0.0_dp
    dev = 0.0_dp
    if (trim(tower_method) == 'eig' .or. dd <= 400) then
      ! ---- full matrix of the antisymmetriser and its eigenvectors (blocks of up to 400 rows always)
      allocate (pm(dd, dd), x(dd, dd))
      do i = 1, dd
        x(:, i) = 0.0_dp; x(i, i) = 1.0_dp
      end do
      call apply_a(tw, n, nq, b, pcs, npc, x, pm)
      deallocate (x)
      pm = 0.5_dp * (pm + transpose(pm))
      allocate (ev(dd))
      ! eigenvalues 0 and 1 up to rounding, ascending: the last d4 vectors are the antisymmetric states
      call symeig(pm, ev)
      dev = maxval(abs(ev * (ev - 1.0_dp)))
      d4 = count(ev > 0.5_dp)
      allocate (b%B(dd, d4)); b%ncol = d4
      b%B = pm(:, dd - d4 + 1:dd)
    else
      ! ---- number of antisymmetric states = Tr A = (D - (n-1) Tr P)/n
      ! Tr P = sum R(k', k) T(k, gamma, i) T(k', gamma, i) over the pieces: k and k' must have the same row group r, as i
      ! is a state of the parent in this group
      trp = 0.0_dp
      do ip = 1, npc
        do k = 1, pcs(ip)%nk
          do kp = 1, pcs(ip)%nk
            if (pcs(ip)%kr(kp) /= pcs(ip)%kr(k)) cycle
            ir = pcs(ip)%kr(k); call piece_parent(nq, b, ir, cp, npq)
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
        ! ---- antisymmetriser applied to d4 random vectors, orthonormalised (Cholesky; if that fails, d4 + 8 vectors
        !      and the eigenvectors of their Gram matrix), applied again, orthonormalised again.  All in place on
        !      one array of the size of the block: the block is never held twice.
        m = d4
        allocate (x(dd, m))
        ! generator x -> 48271 x mod (2^31 - 1), seeded with the labels of the block: the random vectors do not depend on
        ! the order in which the threads take the blocks
        seed = 1 + mod(int(n, int64) * 1000003_int64 + int(twoJ, int64) * 10007_int64 + int(twoT, int64) * 101_int64 &
          + int(nq, int64) * 7_int64, 2147483646_int64)
        do j = 1, m
          do i = 1, dd
            seed = mod(seed * 48271_int64, 2147483647_int64)
            x(i, j) = real(seed, dp) / 2147483647.0_dp - 0.5_dp
          end do
        end do
        call system_clock(ta)
        call apply_a_ip(tw, n, nq, b, pcs, npc, x)
        call system_clock(tb); tapp = tapp + real(tb - ta, dp) / rate
        call system_clock(ta)
        call orth_chol(x, ok); nk1 = m
        call system_clock(tb); tort = tort + real(tb - ta, dp) / rate
        if (.not. ok) then
          deallocate (x)
          m = min(dd, d4 + 8)
          allocate (x(dd, m))
          do j = 1, m
            do i = 1, dd
              seed = mod(seed * 48271_int64, 2147483647_int64)
              x(i, j) = real(seed, dp) / 2147483647.0_dp - 0.5_dp
            end do
          end do
          call apply_a_ip(tw, n, nq, b, pcs, npc, x)
          call orthonormalise(x, s1, nk1)
          call move_alloc(s1, x)
        end if
        ! second projection: the first orthonormalisation has amplified the rounding outside the antisymmetric states
        call system_clock(ta)
        call apply_a_ip(tw, n, nq, b, pcs, npc, x)
        call system_clock(tb); tapp = tapp + real(tb - ta, dp) / rate
        ! the rank must be the number of states from the trace
        dev = max(dev, real(abs(nk1 - d4), dp))
        call system_clock(ta)
        call orth_chol(x, ok); nk2 = nk1
        if (.not. ok) then
          call orthonormalise(x, s2, nk2)
          call move_alloc(s2, x)
        end if
        call system_clock(tb); tort = tort + real(tb - ta, dp) / rate
        ! ---- check of the states: A v = v for 8 normalised random combinations v of them
        m = min(8, nk2)
        allocate (cc(nk2, m), s1(dd, m), y(dd, m))
        do j = 1, m
          do i = 1, nk2
            seed = mod(seed * 48271_int64, 2147483647_int64)
            cc(i, j) = real(seed, dp) / 2147483647.0_dp - 0.5_dp
          end do
          cc(:, j) = cc(:, j) / sqrt(sum(cc(:, j)**2))
        end do
        call mm(x, cc, s1)
        call apply_a(tw, n, nq, b, pcs, npc, s1, y)
        dev = max(dev, maxval(abs(y - s1)))
        deallocate (cc, s1, y)
        call move_alloc(x, b%B); b%ncol = nk2
      else
        allocate (b%B(dd, 0))
      end if
    end if
    ! the smaller blocks are built in parallel (build_level)
    !$omp critical (tower_dev_update)
    tower_dev = max(tower_dev, dev)
    !$omp end critical (tower_dev_update)
    call system_clock(t2)
    if (tower_verbose) write (*, '(a,i2,a,i3,a,i2,a,i3,a,i7,a,i6,a,i5,a,f8.2,a,f8.2,a,f7.2,a,f7.2,a,es9.2)') &
      '   block L', n, ' J', twoJ, ' T', twoT, &
      ' N', nq, ': rows', dd, ', states', b%ncol, ', pieces', npc, ', R', real(t1 - t0, dp) / rate, ' s, states', &
      real(t2 - t1, dp) / rate, ' s (A x', tapp, ', orth.', tort, '), dev', dev
    if (dev > dev_max) then
      write (*, '(a,a,a,es9.2)') ' ', trim(fn), ': deviation of the antisymmetriser', dev
      error stop 'jtower: the states of a block are not antisymmetric'
    end if
    b%mark = mark_states(b, pmark)
    ! written under a name of its own and then renamed: no other run sees an incomplete file
    write (tmpn, '(a,a,i0,a,i0)') trim(fn), '.tmp', process_id(), '_', omp_get_thread_num()
    open (newunit=u, file=tmpn, access='stream', form='unformatted', status='replace', action='write')
    write (u) int([dd, b%ncol, b%ngrp], int32); write (u) b%B
    write (u) file_mark, pmark, b%mark
    close (u)
    call rename_file(tmpn, fn)
    if (lazy) deallocate (b%B)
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
    else if (allocated(b%Bs)) then
      x = matmul(m, transpose(brows(b, g0, nr)))
    else
      x = matmul(m, transpose(b%B(g0 + 1:g0 + nr, :)))
    end if
  end subroutine bsel_right

  !> Rows g0+1 .. g0+nr of the matrix B of the block b in double precision, from B or from its single-precision copy Bs.
  pure function brows(b, g0, nr) result(x)
    type(jblock), intent(in) :: b
    integer, intent(in) :: g0, nr
    real(dp), allocatable :: x(:, :)
    if (allocated(b%B)) then
      x = b%B(g0 + 1:g0 + nr, :)
    else
      x = real(b%Bs(g0 + 1:g0 + nr, :), dp)
    end if
  end function brows

  !> c = alpha B a + beta c (trans = 'N'; a: ncol x m, c: nrow x m) or c = alpha B^T a + beta c (trans = 'T'; a: nrow x m,
  !> c: ncol x m) for a block b kept in single precision: the rows of B in chunks of about bs_chunk elements, each
  !> converted to double precision just before its product, so that no double copy of the whole block is made.
  subroutine bs_mm(b, trans, m, alpha, a, lda, beta, c, ldc)
    type(jblock), intent(in) :: b
    character, intent(in) :: trans
    integer(i8), intent(in) :: m, lda, ldc
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(in) :: a(lda, *)
    real(dp), intent(inout) :: c(ldc, *)
    integer :: q0, q1, qc
    qc = max(1, bs_chunk / max(1, b%ncol))
    do q0 = 0, b%nrow - 1, qc
      q1 = min(b%nrow, q0 + qc)
      if (trans == 'N') then
        call scipy_dgemm_64('N', 'N', int(q1 - q0, i8), m, int(b%ncol, i8), alpha, brows(b, q0, q1 - q0), int(q1 - q0, i8), &
                            a, lda, beta, c(q0 + 1, 1), ldc)
      else
        call scipy_dgemm_64('T', 'N', int(b%ncol, i8), m, int(q1 - q0, i8), alpha, brows(b, q0, q1 - q0), int(q1 - q0, i8), &
                            a(q0 + 1, 1), lda, merge(beta, 1.0_dp, q0 == 0), c, ldc)
      end if
    end do
  end subroutine bs_mm

  !> Matrices B of the blocks of level n that are in memory kept in single precision (Bs) in place of B: half the
  !> memory, columns orthonormal to about 1e-7.  The arithmetic stays in double precision: every user converts the
  !> rows it needs (brows).  One block at a time, so that the level is never held twice.
  subroutine tower_single(tw, n)
    type(tower), intent(inout) :: tw
    integer, intent(in) :: n
    integer :: ic, nq
    if (.not. allocated(tw%lev(n)%c)) return
    do ic = 1, tw%lev(n)%nch
      if (.not. allocated(tw%lev(n)%c(ic)%b)) cycle
      do nq = lbound(tw%lev(n)%c(ic)%b, 1), ubound(tw%lev(n)%c(ic)%b, 1)
        associate (b => tw%lev(n)%c(ic)%b(nq))
          if (.not. allocated(b%B)) cycle
          b%Bs = real(b%B, sp)
          deallocate (b%B)
        end associate
      end do
    end do
  end subroutine tower_single

  !> Next value of a fingerprint h after the number k >= 0 (0 <= h < 2^31 - 1).
  pure integer(int64) function mix(h, k)
    integer(int64), intent(in) :: h, k
    integer(int64), parameter :: p = 2147483647_int64
    mix = mod(h * 48271_int64 + mod(k, p) + 1, p)
  end function mix

  !> Fingerprint of the states of the block b: of the start value h (mark_parents) and of the elements of B to 1e-9.
  pure integer(int64) function mark_states(b, h) result(m)
    type(jblock), intent(in) :: b
    integer(int64), intent(in) :: h
    integer :: i, j
    m = h
    do j = 1, b%ncol
      do i = 1, b%nrow
        m = mix(m, nint(b%B(i, j) * 1.0e9_dp, int64) + 2000000000_int64)
      end do
    end do
  end function mark_states

  !> Fingerprint of the rows of the block b (nq quanta, level n >= 4): labels of the groups and marks of the parents.  The
  !> matrix B of a file refers to the parent states with this fingerprint only.
  pure integer(int64) function mark_parents(tw, n, nq, b) result(m)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, nq
    type(jblock), intent(in) :: b
    integer :: g, k, lab(7)
    m = mix(int(n, int64), int(nq, int64))
    do g = 1, b%ngrp
      associate (c => tw%lev(n - 1)%c(b%gcp(g)))
        lab = [c%twoJ, c%par, c%twoT, b%gn(g), b%gl(g), b%gj(g), b%gdim(g)]
        do k = 1, 7
          m = mix(m, int(lab(k), int64))
        end do
        m = mix(m, c%b(nq - 2 * b%gn(g) - b%gl(g))%mark)
      end associate
    end do
  end function mark_parents

  !> ok = .true. if the file fn of the tower folder holds the states of the block b, expanded in the parents with the
  !> fingerprint pmark; b then gets its number of states and its mark.  A file of an older version has no fingerprints
  !> and is not taken.  Layout: int32 rows, states, row groups;  float64 B;  file_mark, int64 fingerprints of the parents
  !> and of the states.
  subroutine block_check(fn, b, pmark, ok)
    character(*), intent(in) :: fn
    type(jblock), intent(inout) :: b
    integer(int64), intent(in) :: pmark
    logical, intent(out) :: ok
    integer(int32) :: hd(3)
    integer(int64) :: nbytes, m(2)
    character(8) :: mark
    integer :: u
    ok = .false.
    inquire (file=fn, exist=ok, size=nbytes)
    if (.not. ok) return
    ok = .false.
    if (nbytes < 36) return
    open (newunit=u, file=fn, access='stream', form='unformatted', status='old', action='read')
    read (u) hd
    if (hd(1) == b%nrow .and. hd(3) == b%ngrp .and. nbytes == 36 + 8_int64 * hd(1) * hd(2)) then
      read (u, pos=nbytes - 23) mark, m
      ok = mark == file_mark .and. m(1) == pmark
    end if
    close (u)
    if (ok) then
      b%ncol = hd(2); b%mark = m(2)
    end if
  end subroutine block_check

  !> Reads the matrix B of the block b from the file fn of the tower folder, which block_check has accepted.
  subroutine block_read(fn, b)
    character(*), intent(in) :: fn
    type(jblock), intent(inout) :: b
    integer(int32) :: hd(3)
    integer :: u
    open (newunit=u, file=fn, access='stream', form='unformatted', status='old', action='read')
    read (u) hd
    if (hd(1) /= b%nrow .or. hd(3) /= b%ngrp) error stop 'jtower: a file of the tower folder does not fit its block'
    b%ncol = hd(2)
    allocate (b%B(b%nrow, b%ncol)); read (u) b%B
    close (u)
  end subroutine block_read

  !> Lowest N of every channel of k nucleons, nm(2J, parity, 2T) for N <= ntot, 2T <= tmax (-1: no state), from the
  !> number of antisymmetric intrinsic states: Slater determinants of k nucleons in the oscillator shells, counted by
  !> (quanta E, 2M) for every number of protons, with the c.m. motion taken out,
  !>   f(E, M) = sum_(E_cm, m_cm) f_int(E - E_cm, M - m_cm) c(E_cm, m_cm)  (c: states of one particle without spin),
  !> then d(J) = f_int(M = J) - f_int(M = J + 1) and the same in the isospin projection.  E counts all quanta, as N does.
  subroutine chan_nmin(k, ntot, tmax, nm)
    integer, intent(in) :: k, ntot, tmax
    integer, intent(out) :: nm(0:, 0:, 0:)
    integer(int64), allocatable :: g(:, :, :), fi(:, :, :), ft(:, :)
    integer :: mx, e, l, tj, tm, c, ee, z, ep, m1, m2, lim1, lim2, ec, lc, mc, twoT, twoJ, lo, hi
    integer(int64) :: d
    nm = -1
    ! largest 2M of k nucleons: 2j <= 2 ntot + 1 for each
    mx = k * (2 * ntot + 1)
    allocate (g(0:k, 0:ntot, -mx:mx), fi(0:ntot, -mx:mx, 0:k), ft(0:ntot, -mx:mx)); g = 0; fi = 0
    g(0, 0, 0) = 1
    ! one kind of nucleon: g(c, E, 2M) = number of determinants of c nucleons.  The orbitals (e, l, j, m) are added one
    ! after the other; c runs downwards, so that no orbital is occupied twice
    do e = 0, ntot
      do l = mod(e, 2), e, 2
        do tj = 2 * l - 1, 2 * l + 1, 2
          if (tj < 0) cycle
          do tm = -tj, tj, 2
            lo = max(-mx, -mx - tm); hi = min(mx, mx - tm)
            do c = k - 1, 0, -1
              do ee = 0, ntot - e
                g(c + 1, ee + e, lo + tm:hi + tm) = g(c + 1, ee + e, lo + tm:hi + tm) + g(c, ee, lo:hi)
              end do
            end do
          end do
        end do
      end do
    end do
    do z = 0, k
      ! z protons and k - z neutrons; then the intrinsic part
      lim1 = z * (2 * ntot + 1); lim2 = (k - z) * (2 * ntot + 1)
      do ee = 0, ntot
        do ep = 0, ee
          do m1 = -lim1, lim1
            if (g(z, ep, m1) == 0) cycle
            do m2 = -lim2, lim2
              fi(ee, m1 + m2, z) = fi(ee, m1 + m2, z) + g(z, ep, m1) * g(k - z, ee - ep, m2)
            end do
          end do
        end do
        ! the states with c.m. quanta ec > 0 taken off; fi at the lower quanta ee - ec is intrinsic already
        do ec = 1, ee
          do lc = mod(ec, 2), ec, 2
            do mc = -lc, lc
              lo = max(-mx, -mx + 2 * mc); hi = min(mx, mx + 2 * mc)
              fi(ee, lo:hi, z) = fi(ee, lo:hi, z) - fi(ee - ec, lo - 2 * mc:hi - 2 * mc, z)
            end do
          end do
        end do
      end do
    end do
    do twoT = mod(k, 2), min(tmax, k), 2
      ! number of states of isospin T: those with T_z = T less those with T_z = T + 1
      z = (k + twoT) / 2
      ft = fi(:, :, z)
      if (z < k) ft = ft - fi(:, :, z + 1)
      do twoJ = mod(k, 2), min(mx, ubound(nm, 1)), 2
        ! d: number of states of angular momentum J; ee runs downwards, so that the lowest N is the last one set
        do ee = ntot, 0, -1
          d = ft(ee, twoJ)
          if (twoJ + 2 <= mx) d = d - ft(ee, twoJ + 2)
          if (d > 0) nm(twoJ, mod(ee, 2), twoT) = ee
        end do
      end do
    end do
  end subroutine chan_nmin

  !> Largest N of every channel (2J, parity, 2T) of the levels 4 .. ltop that a nucleus of ma nucleons (J, parity, T),
  !> split na | ma - na with N_a + N_s + 2 n_r + l_r <= ntot, can carry: cap(2J, parity, 2T, level), -1 for a channel
  !> that is not needed (dimensions 0:2 ntot + ltop, 0:1, 0:ltop, 0:ltop).  A cluster block (c, N) of level n has a
  !> sector of V only with some channel c' of the other cluster (level ma - n) and some relative motion,
  !>   N + N_min(c') + l_r <= ntot,  T in T_c x T_c',  J in J_c x J_c' x l_r,  parity (-1)^l_r = par p_c p_c',
  !> so that its largest N is ntot - min_c' (N_min(c') + smallest such l_r).  The same holds for level na + 1 (the
  !> clusters of Phi_(n+1)) with level ma - na - 1, where it has a table.  A table block of level m is needed only as a
  !> parent of the needed blocks of level m + 1: N_p <= cap(child) - smallest 2 n_x + l_x of the nucleon that couples
  !> it to the child.  The product level (prodtop) asks nothing: its rows are the parents that exist.  N_min from
  !> chan_nmin.  Levels below 4 are not limited (cap = ntot).  ltop: highest level of the tower; prodtop: it is a
  !> product level.
  subroutine tower_caps(ma, na, twoJ, par, twoT, ntot, ltop, prodtop, cap)
    integer, intent(in) :: ma, na, twoJ, par, twoT, ntot, ltop
    logical, intent(in) :: prodtop
    integer, allocatable, intent(out) :: cap(:, :, :, :)
    integer, allocatable :: nm(:, :, :, :)
    integer :: jm, lv, ltab, jc, pc, tc, jp, pp, tp, e
    jm = 2 * ntot + ltop
    ltab = ltop; if (prodtop) ltab = ltop - 1
    allocate (cap(0:jm, 0:1, 0:ltop, 0:ltop), nm(0:jm, 0:1, 0:ltop, 0:ltop))
    cap = -1; nm = -1
    ! no nucleon (level 0): one state without quanta
    nm(0, 0, 0, 0) = 0
    do lv = 1, ltab
      call chan_nmin(lv, ntot, min(lv, twoT + ma - lv), nm(:, :, :, lv))
    end do
    ! the two clusters of Phi_n, and those of Phi_(n+1) where level n + 1 has a table
    call need(na, ma - na); call need(ma - na, na)
    if (.not. prodtop .and. ma > na) call need(na + 1, ma - na - 1)
    ! parents of the needed blocks, level by level downwards
    do lv = ltab, 5, -1
      do tc = 0, ltop
        do pc = 0, 1
          do jc = 0, jm
            if (cap(jc, pc, tc, lv) < 0) cycle
            do tp = 0, ltop
              if (.not. tri(tp, 1, tc)) cycle
              do pp = 0, 1
                do jp = 0, jm
                  if (nm(jp, pp, tp, lv - 1) < 0) cycle
                  e = emin(jp, pp, jc, pc)
                  if (e >= 0) cap(jp, pp, tp, lv - 1) = max(cap(jp, pp, tp, lv - 1), cap(jc, pc, tc, lv) - e)
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    cap(:, :, :, 0:min(3, ltop)) = ntot
  contains

    !> cap of the channels of the cluster level l paired with the clusters of level lo
    subroutine need(l, lo)
      integer, intent(in) :: l, lo
      integer :: j1, p1, t1, j2, p2, t2, lr, best
      if (l < 0 .or. lo < 0 .or. l > ltab .or. lo > ltab) return
      do t1 = 0, ltop
        do p1 = 0, 1
          do j1 = 0, jm
            if (nm(j1, p1, t1, l) < 0) cycle
            ! best: fewest quanta of a partner channel and the relative motion together
            best = huge(best)
            do t2 = 0, ltop
              if (.not. tri(t1, t2, twoT)) cycle
              do p2 = 0, 1
                do j2 = 0, jm
                  if (nm(j2, p2, t2, lo) < 0) cycle
                  lr = lrmin(j1, p1, j2, p2)
                  if (lr >= 0) best = min(best, nm(j2, p2, t2, lo) + lr)
                end do
              end do
            end do
            if (best <= ntot) cap(j1, p1, t1, l) = max(cap(j1, p1, t1, l), ntot - best)
          end do
        end do
      end do
    end subroutine need

    !> smallest l_r of the parity par p1 p2 with J in J1 x J2 x l_r (-1: none up to ntot)
    pure integer function lrmin(j1, p1, j2, p2) result(lr)
      integer, intent(in) :: j1, p1, j2, p2
      integer :: g
      do lr = mod(par + p1 + p2, 2), ntot, 2
        ! g = 2G: (l_r J_1) G, (J_2 G) J
        do g = abs(j2 - twoJ), j2 + twoJ, 2
          if (tri(2 * lr, j1, g)) return
        end do
      end do
      lr = -1
    end function lrmin

    !> smallest l_x of the nucleon (l_x 1/2) j_x that couples the parent (jp, pp) to the child (jc, pc) (-1: none)
    pure integer function emin(jp, pp, jc, pc) result(l)
      integer, intent(in) :: jp, pp, jc, pc
      integer :: tjx
      do l = mod(pp + pc, 2), ntot, 2
        do tjx = 2 * l - 1, 2 * l + 1, 2
          if (tjx > 0 .and. tri(jp, tjx, jc)) return
        end do
      end do
      l = -1
    end function emin
  end subroutine tower_caps

  !> File of the block with nq quanta of the channel (twoJ, parity of nq, twoT) of level n in tower_dir
  function block_file(n, twoJ, twoT, nq) result(fn)
    integer, intent(in) :: n, twoJ, twoT, nq
    character(500) :: fn
    write (fn, '(a,a,i0,a,i0,a,i0,a,i0,a,i0,a)') trim(tower_dir), '/L', n, '_J', twoJ, '_P', mod(nq, 2), '_T', twoT, &
      '_N', nq, '.bin'
  end function block_file

  !> Reads the matrices B of all blocks of level n >= 4 that are not in memory from tower_dir (released by
  !> tower_free or not read by tower_build with release).  The blocks are read in parallel.  single = .true.: every
  !> block is kept in single precision (Bs, as tower_single) as soon as it is read; the files stay in double precision.
  subroutine tower_load(tw, n, single)
    type(tower), intent(inout) :: tw
    integer, intent(in) :: n
    logical, intent(in), optional :: single
    integer, allocatable :: lc(:), lq(:)
    integer :: ic, nq, k, nb
    logical :: sgl
    if (n < 4) return
    sgl = .false.; if (present(single)) sgl = single
    ! list of the blocks with rows whose matrix is not in memory; first an upper limit of their number
    nb = 0
    do ic = 1, tw%lev(n)%nch
      nb = nb + tw%lev(n)%c(ic)%nmax + 1
    end do
    allocate (lc(nb), lq(nb)); nb = 0
    do ic = 1, tw%lev(n)%nch
      associate (c => tw%lev(n)%c(ic))
        do nq = 0, c%nmax
          if (mod(nq, 2) /= c%par) cycle
          if (c%b(nq)%ident .or. c%b(nq)%nrow == 0 .or. allocated(c%b(nq)%B) .or. allocated(c%b(nq)%Bs)) cycle
          nb = nb + 1; lc(nb) = ic; lq(nb) = nq
        end do
      end associate
    end do
    !$omp parallel do schedule(dynamic, 1) private(ic, nq)
    do k = 1, nb
      ic = lc(k); nq = lq(k)
      associate (c => tw%lev(n)%c(ic))
        call block_read(block_file(n, c%twoJ, c%twoT, nq), c%b(nq))
        if (sgl) then
          c%b(nq)%Bs = real(c%b(nq)%B, sp); deallocate (c%b(nq)%B)
        end if
      end associate
    end do
    !$omp end parallel do
  end subroutine tower_load

  !> Releases the matrices B (or Bs) of level n >= 4; the row groups and the dimensions stay (tower_load reads B again).
  subroutine tower_free(tw, n)
    type(tower), intent(inout) :: tw
    integer, intent(in) :: n
    integer :: ic, nq
    if (n < 4) return
    do ic = 1, tw%lev(n)%nch
      associate (c => tw%lev(n)%c(ic))
        do nq = 0, c%nmax
          if (allocated(c%b(nq)%B)) deallocate (c%b(nq)%B)
          if (allocated(c%b(nq)%Bs)) deallocate (c%b(nq)%Bs)
        end do
      end associate
    end do
  end subroutine tower_free
end module jtower
