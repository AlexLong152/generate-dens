!> Prints matrix elements of the cut-off Coulomb potential (module potential) and of the numerically transformed
!> Malfliet-Tjon V potential for comparison with independent evaluations (checks/check_coulomb.py).
program test_coul
  use kinds
  use quadrature
  use channels
  use potential
  implicit none
  integer, parameter :: np1 = 44, np2 = 20
  real(dp) :: p(np1 + np2), w(np1 + np2)
  integer :: ib, ic, i, k, n, idx(6)
  call radial_mesh(np1, np2, 1.0_dp, 7.0_dp, 35.0_dp, p, w)
  n = np1 + np2
  call setup_blocks(5, 99)
  call pot_setup('MTVL', '', 1, n, p, w, .true., 6)
  idx = [1, 12, 25, 40, 55, 64]
  write (*, '(a)') '# l  p  pp  V_Coulomb(MeV fm^3)  V_MTV(MeV fm^3)'
  do ib = 1, nblk
    if (bt(ib) /= 1) cycle
    do ic = 1, bnc(ib)
      if (bs(ib) == 1 .and. bl(ic, ib) /= bj(ib) + 1) cycle        ! one block per l
      do i = 1, 6
        do k = i, 6
          write (*, '(i3,2es24.15,2es24.15)') bl(ic, ib), p(idx(i)), p(idx(k)), &
            vcoul((ic - 1) * n + idx(i), (ic - 1) * n + idx(k), ib), vnn((ic - 1) * n + idx(i), (ic - 1) * n + idx(k), 2, ib)
        end do
      end do
    end do
  end do
end program test_coul
