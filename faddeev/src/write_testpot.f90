!> Writes the OPEG test potential as a potential file of SPEC Sec. 3 (all blocks with j <= 6; np, nn, pp), on the
!> mesh read from a text file (one momentum in fm^-1 per line). The 1S0 potential of the nn pair is scaled by
!> cd_nn, that of the pp pair by cd_pp. Used to test the file input of fad3n against the built-in potential.
!> Usage: write_testpot meshfile outfile cd_nn cd_pp
program write_testpot
  use kinds
  use channels
  use potential
  implicit none
  character(512) :: meshfile, outfile, arg
  real(dp) :: cd_nn, cd_pp, x
  real(dp), allocatable :: p(:), w(:), vnp(:, :, :), vn(:, :, :), vp(:, :, :)
  integer :: u, ios, n, i, ib, nb, nc, mt, l2
  call get_command_argument(1, meshfile); call get_command_argument(2, outfile)
  call get_command_argument(3, arg); read (arg, *) cd_nn
  call get_command_argument(4, arg); read (arg, *) cd_pp
  open (newunit=u, file=trim(meshfile), status='old', action='read')
  n = 0
  do
    read (u, *, iostat=ios) x
    if (ios /= 0) exit
    n = n + 1
  end do
  rewind (u)
  allocate (p(n), w(n))
  do i = 1, n
    read (u, *) p(i)
  end do
  close (u)
  w = 0.0_dp
  call setup_blocks(6, 99)
  allocate (vnp(2 * n, 2 * n, nblk), vn(2 * n, 2 * n, nblk), vp(2 * n, 2 * n, nblk))
  cd_like = cd_nn
  call pot_setup('OPEG', '', -1, n, p, w, .false., 6)
  vnp = vnn(:, :, 1, :); vn = vnn(:, :, 2, :)
  cd_like = cd_pp
  call pot_setup('OPEG', '', 1, n, p, w, .false., 6)
  vp = vnn(:, :, 2, :)
  nb = 0
  do ib = 1, nblk
    nb = nb + 1 + 2 * bt(ib)
  end do
  open (newunit=u, file=trim(outfile), access='stream', form='unformatted', status='replace', action='write')
  write (u) int(n, 4)
  write (u) p
  write (u) int(nb, 4)
  do ib = 1, nblk
    nc = bnc(ib); l2 = -1; if (nc == 2) l2 = bl(2, ib)
    do mt = -bt(ib), bt(ib)
      write (u) int([bj(ib), bs(ib), bt(ib), mt, nc, bl(1, ib), l2], 4)
      if (mt == 0) write (u) vnp(1:nc * n, 1:nc * n, ib)
      if (mt == -1) write (u) vn(1:nc * n, 1:nc * n, ib)
      if (mt == 1) write (u) vp(1:nc * n, 1:nc * n, ib)
    end do
  end do
  close (u)
  write (*, '(a,i4,a,i4,a,a)') ' wrote', nb, ' blocks on', n, ' mesh points to ', trim(outfile)
end program write_testpot
