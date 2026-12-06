!> Builds the tower and lists the number of antisymmetric states per (level, N, 2J, 2T), for the comparison with
!> the exact counts of tools/count_states.py.     tower_test AMAX TWOTA NTOT OUT [TWOJA PARA [DIR [proj|eig]]]
program tower_test
  use kinds
  use jtower
  implicit none
  type(tower) :: tw
  character(400) :: arg, fout
  integer :: amax, twoTA, ntot, twoJA, parA, n, k, N_, u
  call get_command_argument(1, arg); read (arg, *) amax
  call get_command_argument(2, arg); read (arg, *) twoTA
  call get_command_argument(3, arg); read (arg, *) ntot
  call get_command_argument(4, fout)
  if (command_argument_count() >= 7) call get_command_argument(7, tower_dir)
  if (command_argument_count() >= 8) call get_command_argument(8, tower_method)
  tower_verbose = .true.
  if (command_argument_count() >= 6) then
    call get_command_argument(5, arg); read (arg, *) twoJA
    call get_command_argument(6, arg); read (arg, *) parA
    call tower_build(tw, amax, twoTA, ntot, .true., twoJA, parA)
  else
    call tower_build(tw, amax, twoTA, ntot, .true.)
  end if
  open (newunit=u, file=trim(fout), status='replace', action='write')
  do n = 2, amax
    do k = 1, tw%lev(n)%nch
      associate (c => tw%lev(n)%c(k))
        do N_ = 0, c%nmax
          if (chan_dimn(c, N_) > 0) write (u, '(5i8)') n, N_, c%twoJ, c%twoT, chan_dimn(c, N_)
        end do
      end associate
    end do
  end do
  close (u)
  write (*, '(a,4f9.2,a,es10.3)') ' sequential blocks, seconds in: B x, gather/scatter, R, B^T w:', tprof(1:4), '; R flops', real(nflop(1), dp)
  write (*, '(a,es9.2)') ' largest deviation (antisymmetriser eigenvalues, norms):', tower_dev
end program tower_test
