!> Density of the active cluster of an amplitude Phi_n (module phiamp) at zero momentum transfer, for operators that
!> are scalars under rotations:
!>   <Psi J M T MT| O |Psi J M T MT> = sum_{a' a MT_a} rho(a', a; MT_a) <a' J_a M_a MT_a| O |a J_a M_a MT_a>,
!>   rho(a', a; MT_a) = sum_{s n_r l_r G} <T_s MT-MT_a T_a' MT_a|T MT> <T_s MT-MT_a T_a MT_a|T MT> Phi(a'; ..) Phi(a; ..),
!> for one cluster (trace over a and MT_a equal to 1).
module clusterdens
  use kinds, only: dp
  use ho_lib, only: cgc
  use jtower, only: tower
  use clusterop, only: opset
  use phiamp, only: phiset
  implicit none
  private
  public :: rhoblk, rhoset, rho_from_phi, rho_iso, rho_expect

  !> One block of the density: channels cb (a') and ck (a) of level n, isospin projection MT_a = twoMTa / 2
  type rhoblk
    integer :: cb = 0, ck = 0, twoMTa = 0
    real(dp), allocatable :: m(:, :)         !< (d of channel cb, d of channel ck)
  end type rhoblk

  !> Density of the n active nucleons: nb blocks, one per pair of channels of equal J_a and parity and per MT_a
  type rhoset
    integer :: n = 0, nb = 0
    type(rhoblk), allocatable :: b(:)
  end type rhoset
contains

  !> Scalar density rho of the active cluster of ps = Phi_n at zero momentum transfer, for the isospin T = twoT/2 and
  !> the projection MT = twoMT/2 of the nucleus.  Blocks that ps does not reach are zero.
  subroutine rho_from_phi(tw, twoT, twoMT, ps, rho)
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoT, twoMT
    type(phiset), intent(in) :: ps
    type(rhoset), intent(out) :: rho
    integer :: na, ms, nch, cb, ck, mta, i0, i1, s1, s2, twoTs, nb, ib, ob, ok, pass, imt
    integer, allocatable :: idx(:, :, :)
    real(dp), allocatable :: pr(:, :)
    real(dp) :: w
    na = ps%n; ms = tw%amax - na; nch = tw%lev(na)%nch
    rho%n = na
    ! idx: number of a block; 2 MT_a has the parity of n, so that (2 MT_a + n)/2 = 0 .. n
    allocate (idx(nch, nch, 0:na)); idx = 0
    do pass = 1, 2
      nb = 0
      do cb = 1, nch
        do ck = 1, nch
          ! a scalar operator keeps J_a and the parity; T_a' and T_a may differ
          if (tw%lev(na)%c(cb)%twoJ /= tw%lev(na)%c(ck)%twoJ .or. tw%lev(na)%c(cb)%par /= tw%lev(na)%c(ck)%par) cycle
          do mta = -min(tw%lev(na)%c(cb)%twoT, tw%lev(na)%c(ck)%twoT), min(tw%lev(na)%c(cb)%twoT, tw%lev(na)%c(ck)%twoT), 2
            nb = nb + 1
            if (pass == 2) then
              idx(cb, ck, (mta + na) / 2) = nb
              rho%b(nb)%cb = cb; rho%b(nb)%ck = ck; rho%b(nb)%twoMTa = mta
              allocate (rho%b(nb)%m(tw%lev(na)%c(cb)%d, tw%lev(na)%c(ck)%d)); rho%b(nb)%m = 0.0_dp
            end if
          end do
        end do
      end do
      if (pass == 1) then
        rho%nb = nb; allocate (rho%b(nb))
      end if
    end do
    i0 = 1
    do while (i0 <= ps%ns)
      ! i0 .. i1: sectors with the same spectator channel and quanta and the same (n_r, l_r, G), which stay unchanged
      i1 = i0
      do while (i1 < ps%ns)
        if (any(ps%lab(1:5, i1 + 1) /= ps%lab(1:5, i0))) exit
        i1 = i1 + 1
      end do
      twoTs = tw%lev(ms)%c(ps%lab(1, i0))%twoT
      do s1 = i0, i1
        cb = ps%lab(6, s1); ob = tw%lev(na)%c(cb)%off(ps%lab(7, s1))
        do s2 = i0, i1
          ck = ps%lab(6, s2); ok = tw%lev(na)%c(ck)%off(ps%lab(7, s2))
          if (tw%lev(na)%c(cb)%twoJ /= tw%lev(na)%c(ck)%twoJ .or. tw%lev(na)%c(cb)%par /= tw%lev(na)%c(ck)%par) cycle
          ! sum over the states s of the spectators
          pr = matmul(ps%s(s1)%m, transpose(ps%s(s2)%m))
          do mta = -min(tw%lev(na)%c(cb)%twoT, tw%lev(na)%c(ck)%twoT), min(tw%lev(na)%c(cb)%twoT, tw%lev(na)%c(ck)%twoT), 2
            ! the spectators have the isospin projection MT - MT_a
            if (abs(twoMT - mta) > twoTs) cycle
            w = cgc(twoTs, twoMT - mta, tw%lev(na)%c(cb)%twoT, mta, twoT, twoMT) &
                * cgc(twoTs, twoMT - mta, tw%lev(na)%c(ck)%twoT, mta, twoT, twoMT)
            if (w == 0.0_dp) cycle
            imt = (mta + na) / 2
            ib = idx(cb, ck, imt)
            rho%b(ib)%m(ob + 1:ob + size(pr, 1), ok + 1:ok + size(pr, 2)) = &
              rho%b(ib)%m(ob + 1:ob + size(pr, 1), ok + 1:ok + size(pr, 2)) + w * pr
          end do
        end do
      end do
      i0 = i1 + 1
    end do
  end subroutine rho_from_phi

  !> Part of rho that is diagonal in the channel, summed over MT_a (what isoscalar operators see)
  subroutine rho_iso(tw, rho, r)
    type(tower), intent(in) :: tw
    type(rhoset), intent(in) :: rho
    type(opset), intent(out) :: r
    integer :: ib, ic
    r%n = rho%n
    allocate (r%c(tw%lev(rho%n)%nch))
    do ic = 1, tw%lev(rho%n)%nch
      allocate (r%c(ic)%m(tw%lev(rho%n)%c(ic)%d, tw%lev(rho%n)%c(ic)%d)); r%c(ic)%m = 0.0_dp
    end do
    do ib = 1, rho%nb
      if (rho%b(ib)%cb == rho%b(ib)%ck) r%c(rho%b(ib)%cb)%m = r%c(rho%b(ib)%cb)%m + rho%b(ib)%m
    end do
  end subroutine rho_iso

  !> sum of rho(a', a; MT_a) o(a', a) for an isoscalar operator given per channel
  real(dp) function rho_expect(rho, o) result(x)
    type(rhoset), intent(in) :: rho
    type(opset), intent(in) :: o
    integer :: ib
    x = 0.0_dp
    do ib = 1, rho%nb
      if (rho%b(ib)%cb == rho%b(ib)%ck) x = x + sum(rho%b(ib)%m * o%c(rho%b(ib)%cb)%m)
    end do
  end function rho_expect
end module clusterdens
