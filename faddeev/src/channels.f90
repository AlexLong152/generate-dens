!> Pair blocks (l s) j t and three-nucleon channels alpha = {(l s) j t; (lam 1/2) I; J = 1/2; T} of SPEC Sec. 2,
!> the explicit spin (and isospin) components of the channel states, and recoupling coefficients.
!>
!> Spin-space function of a channel a = (l s j lam I) for the total projection M:
!>   S_a^M(phat, qhat; m1 m2 m3) = sum <l ml s ms|j mj> <1/2 m1 1/2 m2|s ms> <lam mlam 1/2 m3|I mI> <j mj I mI|1/2 M>
!>                                     Y_{l ml}(phat) Y_{lam mlam}(qhat)
!> Isospin function:  I_{t T}(tau1 tau2 tau3) = <1/2 tau1 1/2 tau2|t mt> <t mt 1/2 tau3|T M_T>.
!> The index c = 1..16 labels (M; m1 m2 m3): c = istate(m1, m2, m3) + 8 (iM - 1), iM = 1 for M = +1/2.
module channels
  use kinds, only: dp
  use angmom, only: angmom_init, cg, ylm, direction
  implicit none

  private
  public :: istate, setup_blocks, find_block, build_chset, spin_space, ytable, iso_fun, iso_perm, iso_cmt, ls_coef, &
            find_channel, write_channel_table, chset_t, nblk, bj, bs, bt, bnc, bl
  ! ---- pair blocks: uncoupled (nc = 1) or coupled l = j - 1, j + 1 (nc = 2); set by setup_blocks, read-only outside
  integer, protected :: nblk = 0   !< number of pair blocks
  integer, allocatable, protected :: bj(:), bs(:), bt(:), bnc(:), bl(:, :)   !< j, s, t, nc, l; bl(2, ib) = -1 if nc = 1

  !> Set of three-nucleon channels with the tables of its spin-space functions (filled by build_chset).
  type chset_t
    integer :: nss = 0, nch = 0   !< number of space-spin channels; number of channels including T
    ! space-spin channels a = 1 ... nss: (l s j lam I); t follows from the Pauli principle; blk(a): pair block,
    ! icb(a) = 1, 2: position of l in this block
    integer, allocatable :: l(:), s(:), j(:), t(:), lam(:), twoI(:), blk(:), icb(:)
    ! channels k = 1 ... nch: space-spin channel ch_ss(k) and 2T = ch_twoT(k); ss_ch(iT, a): channel of the
    ! space-spin channel a with T = iT - 1/2, 0 if absent
    integer, allocatable :: ch_ss(:), ch_twoT(:), ss_ch(:, :)
    ! groups g = 1 ... ngrp: channels that differ only in l (within a pair block) and in T; gblk, glam, gtwoI: pair
    ! block, lam and 2I of the group
    integer :: ngrp = 0
    integer, allocatable :: gblk(:), glam(:), gtwoI(:), gch(:, :, :)        !< gch(ic, iT, g): channel, 0 if absent
    ! terms n = tfirst(a) ... tlast(a) of the spin-space function of channel a:  tco(n) Y_{l,tml(n)}(phat)
    ! Y_{lam,tmlam(n)}(qhat) in the component c = tc(n); nterm: number of all terms
    integer :: nterm = 0, lmax = 0, lammax = 0   !< lmax, lammax: largest l and lam of the set
    integer, allocatable :: tfirst(:), tlast(:), tc(:), tml(:), tmlam(:)
    real(dp), allocatable :: tco(:)
  end type chset_t

contains

  !> Index 1 ... 8 of the product state |m1 m2 m3> of three spins or isospins 1/2, m1 running fastest.  The arguments
  !> are twice the projections (+1 or -1).
  integer function istate(m1, m2, m3) result(i)
    integer, intent(in) :: m1, m2, m3
    i = 1 + (1 - m1) / 2 + (1 - m2) + 2 * (1 - m3)
  end function istate

  !> Pair blocks with j <= jmax and l <= lmax12.  A coupled block whose second partial wave l = j + 1 exceeds lmax12 is
  !> kept as an uncoupled block with l = j - 1.
  subroutine setup_blocks(jmax, lmax12)
    integer, intent(in) :: jmax, lmax12
    integer :: j, pass, n
    call angmom_init()
    if (allocated(bj)) deallocate (bj, bs, bt, bnc, bl)
    do pass = 1, 2
      n = 0
      do j = 0, jmax
        if (j <= lmax12) call add(j, 0, 1, j, -1)                    ! singlet, l = j
        if (j >= 1 .and. j <= lmax12) call add(j, 1, 1, j, -1)       ! triplet, l = j
        if (j == 0 .and. 1 <= lmax12) call add(0, 1, 1, 1, -1)       ! 3P0
        if (j >= 1) then
          if (j + 1 <= lmax12) then
            call add(j, 1, 2, j - 1, j + 1)
          else if (j - 1 <= lmax12) then
            call add(j, 1, 1, j - 1, -1)
          end if
        end if
      end do
      if (pass == 1) then
        nblk = n
        allocate (bj(n), bs(n), bt(n), bnc(n), bl(2, n))
      end if
    end do
  contains
    !> Counts a block (first pass) or stores its quantum numbers (second pass); t follows from l + s + t odd.
    subroutine add(jj, ss, nc, l1, l2)
      integer, intent(in) :: jj, ss, nc, l1, l2
      n = n + 1
      if (pass == 2) then
        bj(n) = jj; bs(n) = ss; bnc(n) = nc; bl(:, n) = [l1, l2]
        bt(n) = mod(l1 + ss + 1, 2)
      end if
    end subroutine add
  end subroutine setup_blocks

  !> Index of the NN block with (j, s) whose first partial wave has l = l1; 0 if there is none.
  integer function find_block(j, s, l1) result(ib)
    integer, intent(in) :: j, s, l1
    integer :: i
    ib = 0
    do i = 1, nblk
      if (bj(i) == j .and. bs(i) == s .and. bl(1, i) == l1) then
        ib = i; return
      end if
    end do
  end function find_block

  !> Three-nucleon channels built on the pair blocks with j <= jmax: positive parity, J = 1/2,
  !> l <= lmax12, lam <= lammax, l + lam <= lsummax; T = 1/2 and, if withT32, T = 3/2 (pair isospin 1 only).  Only the
  !> blocks made by the last call of setup_blocks are available.
  subroutine build_chset(set, jmax, lmax12, lammax, lsummax, withT32)
    type(chset_t), intent(out) :: set
    integer, intent(in) :: jmax, lmax12, lammax, lsummax
    logical, intent(in) :: withT32
    integer :: pass, n, ib, ic, l, twoI, lam, a, nch, g, k
    ! space-spin channels: the first pass counts them, the second one stores them
    do pass = 1, 2
      n = 0
      do ib = 1, nblk
        if (bj(ib) > jmax) cycle
        do ic = 1, bnc(ib)
          l = bl(ic, ib)
          ! J = 1/2 allows I = j - 1/2 and j + 1/2; positive parity selects one of the two values lam = I - 1/2, I + 1/2
          do twoI = abs(2 * bj(ib) - 1), 2 * bj(ib) + 1, 2
            lam = (twoI - 1) / 2
            if (mod(l + lam, 2) /= 0) lam = lam + 1
            if (l > lmax12 .or. lam > lammax .or. l + lam > lsummax) cycle
            n = n + 1
            if (pass == 2) then
              set%l(n) = l; set%s(n) = bs(ib); set%j(n) = bj(ib); set%t(n) = bt(ib)
              set%lam(n) = lam; set%twoI(n) = twoI; set%blk(n) = ib; set%icb(n) = ic
            end if
          end do
        end do
      end do
      if (pass == 1) then
        set%nss = n
        allocate (set%l(n), set%s(n), set%j(n), set%t(n), set%lam(n), set%twoI(n), set%blk(n), set%icb(n))
      end if
    end do
    ! channels: T = 1/2 for all space-spin channels, then T = 3/2 for those with t = 1
    n = set%nss
    nch = n
    if (withT32) nch = n + count(set%t == 1)
    set%nch = nch
    allocate (set%ch_ss(nch), set%ch_twoT(nch), set%ss_ch(2, n))
    set%ss_ch = 0
    do a = 1, n
      set%ch_ss(a) = a; set%ch_twoT(a) = 1; set%ss_ch(1, a) = a
    end do
    k = n
    if (withT32) then
      do a = 1, n
        if (set%t(a) /= 1) cycle
        k = k + 1
        set%ch_ss(k) = a; set%ch_twoT(k) = 3; set%ss_ch(2, a) = k
      end do
    end if
    ! groups: the t-matrix conserves the pair block, lam and I; it couples l = j - 1 with j + 1 and, because the np and the
    ! pp or nn interaction differ, T = 1/2 with 3/2
    allocate (set%gblk(n), set%glam(n), set%gtwoI(n), set%gch(2, 2, n))
    set%ngrp = 0; set%gch = 0
    do a = 1, n
      g = 0
      do k = 1, set%ngrp
        if (set%gblk(k) == set%blk(a) .and. set%glam(k) == set%lam(a) .and. set%gtwoI(k) == set%twoI(a)) g = k
      end do
      if (g == 0) then
        set%ngrp = set%ngrp + 1; g = set%ngrp
        set%gblk(g) = set%blk(a); set%glam(g) = set%lam(a); set%gtwoI(g) = set%twoI(a)
      end if
      set%gch(set%icb(a), :, g) = set%ss_ch(:, a)
    end do
    set%lmax = maxval(set%l); set%lammax = maxval(set%lam)
    call build_terms(set)
  end subroutine build_chset

  !> Coefficients of the spin-space functions S_a^M(m1 m2 m3) = sum_terms tco Y_{l,tml}(phat) Y_{lam,tmlam}(qhat).
  subroutine build_terms(set)
    type(chset_t), intent(inout) :: set
    integer :: pass, n, a, iM, tM, m1, m2, m3, ml, tms, tmj, tmI, tmlam, l, s, j, lam, twoI
    real(dp) :: co
    allocate (set%tfirst(set%nss), set%tlast(set%nss))
    ! only the non-zero products of the four Clebsch-Gordan coefficients are kept (first pass: count)
    do pass = 1, 2
      n = 0
      do a = 1, set%nss
        l = set%l(a); s = set%s(a); j = set%j(a)
        lam = set%lam(a); twoI = set%twoI(a)
        if (pass == 2) set%tfirst(a) = n + 1
        do iM = 1, 2
          tM = 3 - 2 * iM
          do m3 = 1, -1, -2
            do m2 = 1, -1, -2
              do m1 = 1, -1, -2
                ! tms, tmj, tmI, tmlam: twice the projections of s, j, I and lam, with tmj + tmI = tM = 2M
                tms = m1 + m2
                do ml = -l, l
                  tmj = 2 * ml + tms
                  tmI = tM - tmj
                  tmlam = tmI - m3
                  if (abs(tmlam) > 2 * lam) cycle
                  co = cg(2 * l, 2 * ml, 2 * s, tms, 2 * j, tmj) * cg(1, m1, 1, m2, 2 * s, tms) &
                       * cg(2 * lam, tmlam, 1, m3, twoI, tmI) * cg(2 * j, tmj, twoI, tmI, 1, tM)
                  if (co == 0.0_dp) cycle
                  n = n + 1
                  if (pass == 2) then
                    set%tc(n) = istate(m1, m2, m3) + 8 * (iM - 1)
                    set%tml(n) = ml; set%tmlam(n) = tmlam / 2; set%tco(n) = co
                  end if
                end do
              end do
            end do
          end do
        end do
        if (pass == 2) set%tlast(a) = n
      end do
      if (pass == 1) then
        set%nterm = n
        allocate (set%tc(n), set%tml(n), set%tmlam(n), set%tco(n))
      end if
    end do
  end subroutine build_terms

  !> Spin-space functions of all channels of the set for the directions with the spherical harmonics
  !> yp(l, m) = Y_lm(phat), yq(l, m) = Y_lm(qhat), l <= lx (lx >= lmax and lammax of the set).  sf(c, a), c = (M; m1 m2 m3).
  subroutine spin_space(set, lx, yp, yq, sf)
    type(chset_t), intent(in) :: set
    integer, intent(in) :: lx
    complex(dp), intent(in) :: yp(0:lx, -lx:lx), yq(0:lx, -lx:lx)
    complex(dp), intent(out) :: sf(16, set%nss)
    integer :: a, n
    sf = (0.0_dp, 0.0_dp)
    do a = 1, set%nss
      do n = set%tfirst(a), set%tlast(a)
        sf(set%tc(n), a) = sf(set%tc(n), a) + set%tco(n) * yp(set%l(a), set%tml(n)) * yq(set%lam(a), set%tmlam(n))
      end do
    end do
  end subroutine spin_space

  !> Table y(l, m) = Y_lm, l <= lx, for the direction of the vector v (v need not be a unit vector).
  subroutine ytable(lx, v, y)
    integer, intent(in) :: lx
    real(dp), intent(in) :: v(3)
    complex(dp), intent(out) :: y(0:lx, -lx:lx)
    real(dp) :: r, ct, ph
    integer :: l, m
    call direction(v, r, ct, ph)
    y = (0.0_dp, 0.0_dp)
    do l = 0, lx
      do m = -l, l
        y(l, m) = ylm(l, m, ct, ph)
      end do
    end do
  end subroutine ytable

  !> Isospin function I_{t T}(tau1 tau2 tau3); all arguments except t are twice the physical values.
  real(dp) function iso_fun(t, twoT, twoMT, t1, t2, t3) result(f)
    integer, intent(in) :: t, twoT, twoMT, t1, t2, t3
    f = 0.0_dp
    if (t1 + t2 + t3 /= twoMT) return
    f = cg(1, t1, 1, t2, 2 * t, t1 + t2) * cg(2 * t, t1 + t2, 1, t3, twoT, twoMT)
  end function iso_fun

  !> Isospin matrix element of the cyclic permutation:
  !>   F_T(t, t') = sum_tau I_{t T}(tau1 tau2 tau3) I_{t' T'}(tau2 tau3 tau1)     (zero for T /= T').
  real(dp) function iso_perm(t, twoT, tp, twoTp, twoMT) result(f)
    integer, intent(in) :: t, twoT, tp, twoTp, twoMT
    integer :: t1, t2, t3
    f = 0.0_dp
    do t1 = -1, 1, 2
      do t2 = -1, 1, 2
        do t3 = -1, 1, 2
          f = f + iso_fun(t, twoT, twoMT, t1, t2, t3) * iso_fun(tp, twoTp, twoMT, t2, t3, t1)
        end do
      end do
    end do
  end function iso_perm

  !> <t mt 1/2 (M_T - mt) | T M_T> for the pair projection imt: 1 -> mt = 0 (np pair);
  !> 2 -> mt = 2 M_T (pp pair in 3He, nn pair in 3H). For t = 0 only imt = 1 contributes.
  real(dp) function iso_cmt(t, twoT, twoMT, imt) result(c)
    integer, intent(in) :: t, twoT, twoMT, imt
    c = 0.0_dp
    if (imt == 1) then
      c = cg(2 * t, 0, 1, twoMT, twoT, twoMT)
    else if (t == 1) then
      c = cg(2, 2 * twoMT, 1, -twoMT, twoT, twoMT)
    end if
  end function iso_cmt

  !> Recoupling <[(l lam)L (s 1/2)S] J=1/2 | [(l s)j (lam 1/2)I] J=1/2> from sums of Clebsch-Gordan coefficients for
  !> M = +1/2.  bigL = L; twoI, twoS: twice I and S.
  real(dp) function ls_coef(l, s, j, lam, twoI, bigL, twoS) result(r)
    integer, intent(in) :: l, s, j, lam, twoI, bigL, twoS
    integer :: ml, mlam, tmpair, m3, tmj, tmI, tLz, tSz
    integer, parameter :: tMtot = 1
    r = 0.0_dp
    do ml = -l, l
      do mlam = -lam, lam
        tLz = 2 * (ml + mlam)
        if (abs(tLz) > 2 * bigL) cycle
        tSz = tMtot - tLz
        if (abs(tSz) > twoS) cycle
        do m3 = -1, 1, 2
          tmpair = tSz - m3
          if (abs(tmpair) > 2 * s) cycle
          tmj = 2 * ml + tmpair
          tmI = 2 * mlam + m3
          r = r + cg(2 * l, 2 * ml, 2 * lam, 2 * mlam, 2 * bigL, tLz) * cg(2 * s, tmpair, 1, m3, twoS, tSz) &
                  * cg(2 * bigL, tLz, twoS, tSz, 1, tMtot) &
                  * cg(2 * l, 2 * ml, 2 * s, tmpair, 2 * j, tmj) * cg(2 * lam, 2 * mlam, 1, m3, twoI, tmI) &
                  * cg(2 * j, tmj, twoI, tmI, 1, tMtot)
        end do
      end do
    end do
  end function ls_coef

  !> Index of the channel (l s j lam I T) in a set, 0 if absent.
  integer function find_channel(set, l, s, j, lam, twoI, twoT) result(k)
    type(chset_t), intent(in) :: set
    integer, intent(in) :: l, s, j, lam, twoI, twoT
    integer :: a
    k = 0
    do a = 1, set%nss
      if (set%l(a) == l .and. set%s(a) == s .and. set%j(a) == j .and. set%lam(a) == lam .and. set%twoI(a) == twoI) then
        k = set%ss_ch((twoT + 1) / 2, a); return
      end if
    end do
  end function find_channel

  !> Text table of the channels.
  subroutine write_channel_table(set, unit, title)
    type(chset_t), intent(in) :: set
    integer, intent(in) :: unit
    character(*), intent(in) :: title
    integer :: k, a
    write (unit, '(a)') '# '//trim(title)
    write (unit, '(a)') '#  ch   l   s   j   t  lam  2I  2T'
    do k = 1, set%nch
      a = set%ch_ss(k)
      write (unit, '(i5,7i4)') k, set%l(a), set%s(a), set%j(a), set%t(a), set%lam(a), set%twoI(a), set%ch_twoT(k)
    end do
  end subroutine write_channel_table
end module channels
