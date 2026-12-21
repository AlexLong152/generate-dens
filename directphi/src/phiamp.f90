!> The amplitudes Phi_n of a nucleus in the oscillator cluster basis: type, layout of the sectors, norm.
!>
!> Phi_n: amplitudes of the nucleus (A nucleons, J, T) in the basis
!>   | [s, (l_r J_a) G] J,  [T_s T_a] T >,
!> a: antisymmetric state of the n active nucleons (level n of the tower), s: antisymmetric state of the A - n
!> spectators (level A - n), (n_r l_r): oscillator state of the momentum of the active cluster in the c.m. frame,
!> dimensionless v = P_a b sqrt(A / (n (A - n))).  Phi_1 is the table B of level A times the wave function.
!> A sector is one set (cs, N_s, n_r, l_r, 2G, ca, N_a): channel and quanta of the spectators, oscillator state of the
!> relative motion, G, channel and quanta of the active cluster.  The sectors are sorted by their key (pkey).
!> n = A: no spectators (level 0 of the tower) and no relative motion, n_r = l_r = 0, G = J; Phi_A is the wave
!> function in the antisymmetric states of A nucleons.
module phiamp
  use kinds, only: int32, dp, i8
  use ho_lib, only: tri
  use jtower, only: tower, chan_dimn
  use clusterop, only: dmat
  implicit none
  private
  public :: phiset, phi_alloc, phi_find, phi_norm, phi_write_chans, phi_read_chans
  integer(int32), parameter :: chan_mark = 27190   !< first word of the channel tables at the end of a file of Phi_n
  !> Sizes of the fields of the sort key pkey: quanta N, n_r and l_r; twice the angular momentum G; channel number of
  !> the active cluster.  A label must be smaller than its field (the channel cs, in front, has the rest of the 63 bits).
  integer, parameter :: key_quanta = 64, key_twog = 512, key_chan = 4096

  !> Amplitudes Phi_n of a nucleus: n active nucleons, ns sectors
  type phiset
    integer :: n = 0, ns = 0
    integer, allocatable :: lab(:, :)        !< (7, ns): cs, N_s, n_r, l_r, 2G, ca, N_a  (sorted in this order)
    integer(i8), allocatable :: key(:)   !< (ns) sort key of the labels (pkey), ascending
    type(dmat), allocatable :: s(:)          !< m(states of a with N_a quanta, states of s with N_s quanta)
  end type phiset
contains

  !> Sort key of a sector: its seven labels packed into one integer.
  pure integer(i8) function pkey(cs, nsq, nr, lr, twog, ca, naq) result(k)
    integer, intent(in) :: cs, nsq, nr, lr, twog, ca, naq
    k = cs
    k = k * key_quanta + nsq
    k = k * key_quanta + nr
    k = k * key_quanta + lr
    k = k * key_twog + twog
    k = k * key_chan + ca
    k = k * key_quanta + naq
  end function pkey

  !> Index of the sector with these labels in ps (binary search in the sorted keys); 0 if there is none.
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

  !> All sectors of Phi_n, n = na, for the nucleus (twoJ, par, twoT) of tw%amax nucleons, filled with zeros
  subroutine phi_alloc(tw, na, twoJ, par, twoT, ps)
    type(tower), intent(in) :: tw
    integer, intent(in) :: na, twoJ, par, twoT
    type(phiset), intent(out) :: ps
    integer :: ms, ntot, pass, k, cs, nsq, nr, lr, twog, ca, naq, ds, da
    ms = tw%amax - na; ntot = tw%ntot
    if (ms < 0) error stop 'phi_alloc: more active nucleons than nucleons'
    ps%n = na
    ! pass 1 counts the sectors, pass 2 fills them.  The loops run through the labels in the order of the key
    do pass = 1, 2
      k = 0
      do cs = 1, tw%lev(ms)%nch
        do nsq = 0, tw%lev(ms)%c(cs)%nmax
          ds = chan_dimn(tw%lev(ms)%c(cs), nsq)
          if (ds == 0) cycle
          ! no spectators (ms = 0): no relative motion, n_r = l_r = 0
          do nr = 0, merge(0, (ntot - nsq) / 2, ms == 0)
            do lr = 0, merge(0, ntot - nsq - 2 * nr, ms == 0)
              do twog = abs(tw%lev(ms)%c(cs)%twoJ - twoJ), tw%lev(ms)%c(cs)%twoJ + twoJ, 2
                do ca = 1, tw%lev(na)%nch
                  ! triangles (l_r J_a G) and (T_s T_a T); (J_s G J) is in the limits of the loop over G
                  if (.not. tri(2 * lr, tw%lev(na)%c(ca)%twoJ, twog)) cycle
                  if (.not. tri(tw%lev(ms)%c(cs)%twoT, tw%lev(na)%c(ca)%twoT, twoT)) cycle
                  ! N_a + N_s + 2 n_r + l_r <= ntot, and N_a + N_s + l_r has the parity of the nucleus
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
      if (ps%key(k) <= ps%key(k - 1)) error stop 'phi_alloc: keys not sorted'
    end do
  end subroutine phi_alloc

  !> Writes the channel tables of the levels ms (spectators) and na (active cluster) at the end of a file of Phi_n on the
  !> unit u:  int32 27190, nch(ms), nch(na);  int32 (2J, parity, 2T) of every channel of ms, then of na.  The channel
  !> numbers of the sector labels count the channels of the tower of the run; with the tables another tower can place them.
  subroutine phi_write_chans(u, tw, ms, na)
    integer, intent(in) :: u, ms, na
    type(tower), intent(in) :: tw
    integer :: lv(2), k, ic
    lv = [ms, na]
    write (u) chan_mark, int([tw%lev(ms)%nch, tw%lev(na)%nch], int32)
    do k = 1, 2
      do ic = 1, tw%lev(lv(k))%nch
        associate (c => tw%lev(lv(k))%c(ic))
          write (u) int([c%twoJ, c%par, c%twoT], int32)
        end associate
      end do
    end do
  end subroutine phi_write_chans

  !> Reads the channel tables at the end of a file of Phi_n (unit u, standing behind the last sector) and replaces the
  !> channel numbers cs, ca of the labels lab by those of the tower tw; 0: tw does not have the channel.  A file without
  !> tables keeps its numbers: it needs a tower with the same channels.
  subroutine phi_read_chans(u, tw, ms, na, lab)
    integer, intent(in) :: u, ms, na
    type(tower), intent(in) :: tw
    integer(int32), intent(inout) :: lab(:, :)
    integer(int32) :: hd(3), q(3)
    integer, allocatable :: ms_new(:), na_new(:)
    integer :: ios, ic
    read (u, iostat=ios) hd
    if (ios /= 0) return
    if (hd(1) /= chan_mark) error stop 'phi_read_chans: unknown data behind the sectors'
    allocate (ms_new(hd(2)), na_new(hd(3)))
    do ic = 1, hd(2)
      read (u) q; ms_new(ic) = chan_number(ms)
    end do
    do ic = 1, hd(3)
      read (u) q; na_new(ic) = chan_number(na)
    end do
    do ic = 1, size(lab, 2)
      lab(1, ic) = ms_new(lab(1, ic)); lab(6, ic) = na_new(lab(6, ic))
    end do
  contains

    !> Number of the channel q = (2J, parity, 2T) in the level n of the tower (0: none)
    integer function chan_number(n) result(i)
      integer, intent(in) :: n
      i = 0
      if (q(1) > ubound(tw%lev(n)%idx, 1) .or. q(3) > ubound(tw%lev(n)%idx, 3)) return
      i = tw%lev(n)%idx(q(1), q(2), q(3))
    end function chan_number
  end subroutine phi_read_chans

  !> Sum of the squares of all amplitudes (1 for a normalised state of the nucleus)
  real(dp) function phi_norm(ps) result(x)
    type(phiset), intent(in) :: ps
    integer :: k
    x = 0.0_dp
    do k = 1, ps%ns
      x = x + sum(ps%s(k)%m**2)
    end do
  end function phi_norm
end module phiamp
