!> Operators and densities of a cluster of m nucleons carried through the tower of jtower.
!>
!> A scalar, isoscalar operator of the nucleons 1 .. m has in every channel c of level m a matrix O_m(c; i', i),
!> independent of the projections.  Between the antisymmetric states of level n = m + 1 it is
!>   O_n(c) = B^T [O_m(parent channel) x 1(nucleon n)] B                                   (op_lift),
!> and the density rho_m defined by <O> = sum_c Tr[rho_m(c) O_m(c)] follows from rho_n by the transposed rule
!>   rho_m(parent channel) = sum over c and over the states of nucleon n of  B rho_n(c) B^T    (rho_lower).
!> rho_lower repeated from level A down to m is the density of m nucleons obtained by removing A - m nucleons one
!> after the other with the tables of fractional parentage; it holds for one cluster (trace 1).
!>
!> Work is split into tasks (channel, quanta of the bra block, quanta of the ket block); with many tasks they run in
!> parallel with one BLAS thread each, otherwise one after the other with all BLAS threads.
module clusterop
  use kinds
  use fastla, only: la_threads
  use jtower
  use omp_lib
  implicit none
  private
  public :: dmat, opset, op_lift, rho_lower, op_trace
  integer, parameter :: i8 = selected_int_kind(18)

  type dmat
    real(dp), allocatable :: m(:, :)
  end type dmat

  !> One matrix (d, d) per channel of a level
  type opset
    integer :: n = 0
    type(dmat), allocatable :: c(:)
  end type opset

  interface
    subroutine scipy_dgemm_64(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      import :: dp, i8
      character :: ta, tb
      integer(i8) :: m, n, k, lda, ldb, ldc
      real(dp) :: alpha, beta, a(lda, *), b(ldb, *), c(ldc, *)
    end subroutine scipy_dgemm_64
  end interface
contains

  !> Index of the groups of a block by (parent channel, n, l, j of the last nucleon)
  subroutine group_index(b, ncp, ntot, gx)
    type(jblock), intent(in) :: b
    integer, intent(in) :: ncp, ntot
    integer, allocatable, intent(out) :: gx(:, :, :, :)
    integer :: g
    allocate (gx(ncp, 0:ntot / 2, 0:ntot, 2)); gx = 0
    do g = 1, b%ngrp
      gx(b%gcp(g), b%gn(g), b%gl(g), (b%gj(g) - 2 * b%gl(g) + 3) / 2) = g
    end do
  end subroutine group_index

  !> Tasks (channel, bra quanta, ket quanta) of level n, largest first
  subroutine tasks(tw, n, sel, tc, tb, tk, nt)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, sel
    integer, allocatable, intent(out) :: tc(:), tb(:), tk(:)
    integer, intent(out) :: nt
    integer :: pass, ic, nb, nk, i, j, k
    integer(8), allocatable :: cost(:)
    do pass = 1, 2
      nt = 0
      do ic = 1, tw%lev(n)%nch
        if (sel > 0 .and. ic /= sel) cycle
        associate (c => tw%lev(n)%c(ic))
          do nb = c%par, c%nmax, 2
            if (c%b(nb)%ncol == 0) cycle
            do nk = c%par, c%nmax, 2
              if (c%b(nk)%ncol == 0) cycle
              nt = nt + 1
              if (pass == 2) then
                tc(nt) = ic; tb(nt) = nb; tk(nt) = nk
                cost(nt) = int(c%b(nb)%nrow, 8) * c%b(nb)%ncol * c%b(nk)%ncol
              end if
            end do
          end do
        end associate
      end do
      if (pass == 1) allocate (tc(nt), tb(nt), tk(nt), cost(nt))
    end do
    do i = 2, nt
      j = i
      do while (j > 1)
        if (cost(j - 1) >= cost(j)) exit
        k = tc(j); tc(j) = tc(j - 1); tc(j - 1) = k
        k = tb(j); tb(j) = tb(j - 1); tb(j - 1) = k
        k = tk(j); tk(j) = tk(j - 1); tk(j - 1) = k
        cost([j - 1, j]) = cost([j, j - 1]); j = j - 1
      end do
    end do
  end subroutine tasks

  !> Level n - 1 -> n.  only > 0: just this channel of level n.
  subroutine op_lift(tw, n, oin, oout, only)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n
    type(opset), intent(in) :: oin
    type(opset), intent(out) :: oout
    integer, intent(in), optional :: only
    integer, allocatable :: tc(:), tb(:), tk(:)
    integer :: ic, sel, nt, it, nth
    sel = 0; if (present(only)) sel = only
    oout%n = n
    allocate (oout%c(tw%lev(n)%nch))
    do ic = 1, tw%lev(n)%nch
      if (sel > 0 .and. ic /= sel) cycle
      allocate (oout%c(ic)%m(tw%lev(n)%c(ic)%d, tw%lev(n)%c(ic)%d)); oout%c(ic)%m = 0.0_dp
    end do
    call tasks(tw, n, sel, tc, tb, tk, nt)
    nth = omp_get_max_threads()
    if (nt >= 2 * nth) then
      call la_threads(1)
      !$omp parallel do schedule(dynamic, 1)
      do it = 1, nt
        call lift_task(tw, n, oin, tc(it), tb(it), tk(it), oout%c(tc(it))%m, tw%lev(n)%c(tc(it))%d)
      end do
      !$omp end parallel do
      call la_threads(nth)
    else
      do it = 1, nt
        call lift_task(tw, n, oin, tc(it), tb(it), tk(it), oout%c(tc(it))%m, tw%lev(n)%c(tc(it))%d)
      end do
    end if
  end subroutine op_lift

  subroutine lift_task(tw, n, oin, ic, nb, nk, om, dc)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n, ic, nb, nk, dc
    type(opset), intent(in) :: oin
    real(dp), intent(inout) :: om(dc, dc)
    real(dp), allocatable :: y(:, :)
    integer, allocatable :: gx(:, :, :, :)
    integer :: gb, gk, cp, pb, pk
    integer(i8) :: d, nrb, nrk, nck, ncb, ldo
    associate (c => tw%lev(n)%c(ic))
      call group_index(c%b(nk), tw%lev(n - 1)%nch, tw%ntot, gx)
      nrb = c%b(nb)%nrow; nrk = c%b(nk)%nrow; ncb = c%b(nb)%ncol; nck = c%b(nk)%ncol; d = c%d
      allocate (y(nrb, nck)); y = 0.0_dp
      do gb = 1, c%b(nb)%ngrp
        gk = gx(c%b(nb)%gcp(gb), c%b(nb)%gn(gb), c%b(nb)%gl(gb), (c%b(nb)%gj(gb) - 2 * c%b(nb)%gl(gb) + 3) / 2)
        if (gk == 0) cycle
        cp = c%b(nb)%gcp(gb)
        pb = tw%lev(n - 1)%c(cp)%off(nb - 2 * c%b(nb)%gn(gb) - c%b(nb)%gl(gb))
        pk = tw%lev(n - 1)%c(cp)%off(nk - 2 * c%b(nk)%gn(gk) - c%b(nk)%gl(gk))
        ldo = size(oin%c(cp)%m, 1)
        call scipy_dgemm_64('N', 'N', int(c%b(nb)%gdim(gb), i8), nck, int(c%b(nk)%gdim(gk), i8), 1.0_dp, &
                            oin%c(cp)%m(pb + 1, pk + 1), ldo, c%b(nk)%B(c%b(nk)%goff(gk) + 1, 1), nrk, 0.0_dp, &
                            y(c%b(nb)%goff(gb) + 1, 1), nrb)
      end do
      call scipy_dgemm_64('T', 'N', ncb, nck, nrb, 1.0_dp, c%b(nb)%B, nrb, y, nrb, 0.0_dp, om(c%off(nb) + 1, c%off(nk) + 1), d)
    end associate
  end subroutine lift_task

  !> Level n -> n - 1.  Channels of rin without a matrix are skipped.
  subroutine rho_lower(tw, n, rin, rout)
    type(tower), intent(in) :: tw
    integer, intent(in) :: n
    type(opset), intent(in) :: rin
    type(opset), intent(out) :: rout
    integer :: ic, nb, nk, gb, gk, cp, pb, pk
    integer, allocatable :: gx(:, :, :, :)
    integer(i8) :: d, nrb, nrk, ncb, nck, ldo
    real(dp), allocatable :: z(:, :)
    rout%n = n - 1
    allocate (rout%c(tw%lev(n - 1)%nch))
    do cp = 1, tw%lev(n - 1)%nch
      allocate (rout%c(cp)%m(tw%lev(n - 1)%c(cp)%d, tw%lev(n - 1)%c(cp)%d)); rout%c(cp)%m = 0.0_dp
    end do
    do ic = 1, tw%lev(n)%nch
      if (.not. allocated(rin%c(ic)%m)) cycle
      associate (c => tw%lev(n)%c(ic))
        d = c%d
        do nk = c%par, c%nmax, 2
          if (c%b(nk)%ncol == 0) cycle
          call group_index(c%b(nk), tw%lev(n - 1)%nch, tw%ntot, gx)
          do nb = c%par, c%nmax, 2
            if (c%b(nb)%ncol == 0) cycle
            nrb = c%b(nb)%nrow; nrk = c%b(nk)%nrow; ncb = c%b(nb)%ncol; nck = c%b(nk)%ncol
            allocate (z(nrb, nck))
            call scipy_dgemm_64('N', 'N', nrb, nck, ncb, 1.0_dp, c%b(nb)%B, nrb, rin%c(ic)%m(c%off(nb) + 1, c%off(nk) + 1), d, &
                                0.0_dp, z, nrb)
            ! serial: groups with the same parent channel and quanta add to the same parent block
            do gb = 1, c%b(nb)%ngrp
              gk = gx(c%b(nb)%gcp(gb), c%b(nb)%gn(gb), c%b(nb)%gl(gb), (c%b(nb)%gj(gb) - 2 * c%b(nb)%gl(gb) + 3) / 2)
              if (gk == 0) cycle
              cp = c%b(nb)%gcp(gb)
              pb = tw%lev(n - 1)%c(cp)%off(nb - 2 * c%b(nb)%gn(gb) - c%b(nb)%gl(gb))
              pk = tw%lev(n - 1)%c(cp)%off(nk - 2 * c%b(nk)%gn(gk) - c%b(nk)%gl(gk))
              ldo = size(rout%c(cp)%m, 1)
              call scipy_dgemm_64('N', 'T', int(c%b(nb)%gdim(gb), i8), int(c%b(nk)%gdim(gk), i8), nck, 1.0_dp, &
                                  z(c%b(nb)%goff(gb) + 1, 1), nrb, c%b(nk)%B(c%b(nk)%goff(gk) + 1, 1), nrk, 1.0_dp, &
                                  rout%c(cp)%m(pb + 1, pk + 1), ldo)
            end do
            deallocate (z)
          end do
        end do
      end associate
    end do
  end subroutine rho_lower

  !> sum_c Tr[rho(c) o(c)] over the channels that both sets hold
  real(dp) function op_trace(rho, o) result(t)
    type(opset), intent(in) :: rho, o
    integer :: ic
    t = 0.0_dp
    do ic = 1, min(size(rho%c), size(o%c))
      if (allocated(rho%c(ic)%m) .and. allocated(o%c(ic)%m)) t = t + sum(rho%c(ic)%m * o%c(ic)%m)
    end do
  end function op_trace
end module clusterop
