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
  use kinds, only: dp, i8
  use ho_lib, only: tri
  use jtower, only: tower, chan_dimn
  use clusterop, only: dmat
  implicit none
  private
  public :: phiset, phi_alloc, phi_find, phi_norm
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
