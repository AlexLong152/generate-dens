!> Potential file of SPEC Sec. 3 with the three charge states of the isospin-1 blocks replaced by their weighted sum
!> (written as mt = 0):   vnn_avg IN OUT WNN WNP WPP
!> OUT has the format of IN; the isospin-0 blocks are copied.  WNN, WNP, WPP: weights of the nn, np, pp blocks.
program vnn_avg
  use kinds, only: int32, dp
  implicit none
  character(400) :: fin, fout, arg
  real(dp) :: wt(-1:1)
  integer(int32) :: npts, nb, hd(7)
  integer(int32), allocatable :: hds(:, :)
  real(dp), allocatable :: p(:), v(:, :), acc(:, :, :)
  integer :: u, ib, i, k, nout, nd
  if (command_argument_count() /= 5) error stop 'usage: vnn_avg IN OUT WNN WNP WPP'
  call get_command_argument(1, fin); call get_command_argument(2, fout)
  do i = -1, 1
    call get_command_argument(4 + i, arg); read (arg, *) wt(i)
  end do
  open (newunit=u, file=fin, access='stream', form='unformatted', status='old', action='read')
  read (u) npts; allocate (p(npts)); read (u) p; read (u) nb
  ! hds(:, k): j, s, t, mt, ncoup, l1, l2 of the output block k; acc(:, :, k): its matrix, the first nd rows and columns
  allocate (hds(7, nb), acc(2 * npts, 2 * npts, nb)); acc = 0.0_dp; nout = 0
  do ib = 1, nb
    read (u) hd
    nd = hd(5) * npts
    allocate (v(nd, nd)); read (u) v
    ! output block with the same quantum numbers apart from mt; a new one if there is none
    k = 0
    do i = 1, nout
      if (all(hds([1, 2, 3, 5, 6, 7], i) == hd([1, 2, 3, 5, 6, 7]))) k = i
    end do
    if (k == 0) then
      nout = nout + 1; k = nout; hds(:, k) = hd; hds(4, k) = 0
    end if
    if (hd(3) == 0) then
      acc(1:nd, 1:nd, k) = v
    else
      acc(1:nd, 1:nd, k) = acc(1:nd, 1:nd, k) + wt(hd(4)) * v
    end if
    deallocate (v)
  end do
  close (u)
  open (newunit=u, file=fout, access='stream', form='unformatted', status='replace', action='write')
  write (u) npts; write (u) p; write (u) int(nout, int32)
  do k = 1, nout
    nd = hds(5, k) * npts
    write (u) hds(:, k); write (u) acc(1:nd, 1:nd, k)
  end do
  close (u)
  write (*, '(a,i3,a,i3,a,3f9.5)') ' vnn_avg:', nb, ' blocks ->', nout, ', weights nn np pp', wt
end program vnn_avg
