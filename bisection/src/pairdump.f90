!> Matrix elements of the pair force of the other folders in the oscillator basis, as a text file for the programs
!> of this folder:
!>
!>   pairdump POTENTIAL OMEGA NQ WCOUL OUT
!>
!> POTENTIAL: charge-averaged NN potential on the fine momentum mesh (fpot of ../directphi), OMEGA in MeV, pair
!> states with 2 n + l <= NQ, WCOUL: weight of the Coulomb force in the pairs with isospin 1.  Every line of OUT:
!> j s l' n' l n  <n' (l' s) j | V_NN | n (l s) j>  WCOUL <n' l' | alpha hbar c / r | n l>  (MeV).
program pairdump
  use kinds, only: dp
  use pairme, only: pairop, pair_from_file, pair_coulomb, pair_get
  implicit none
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp] !< radial_mesh of POTENTIAL
  character(500) :: fpot, fout, arg
  real(dp) :: omega, wcoul, vc
  integer :: nq, u, j, s, l, lp, n, np
  type(pairop) :: opv, opc
  if (command_argument_count() /= 5) error stop 'pairdump POTENTIAL OMEGA NQ WCOUL OUT'
  call get_command_argument(1, fpot)
  call get_command_argument(2, arg); read (arg, *) omega
  call get_command_argument(3, arg); read (arg, *) nq
  call get_command_argument(4, arg); read (arg, *) wcoul
  call get_command_argument(5, fout)
  ! the averaged isospin-1 blocks are stored under mt = 0, hence the weights (0, 1, 0)
  call pair_from_file(trim(fpot), mesh, omega, nq, [0.0_dp, 1.0_dp, 0.0_dp], opv)
  if (wcoul /= 0.0_dp) call pair_coulomb(omega, nq, wcoul, opc)
  open (newunit=u, file=trim(fout), status='replace', action='write')
  write (u, '(a,f8.3,a,i3,a,f10.6)') '# omega =', omega, ' MeV, 2 n + l <=', nq, ', Coulomb weight', wcoul
  ! l and l' of equal parity; the isospin follows from (-1)^(l+s+t) = -1.  The Coulomb force is diagonal in l
  do j = 0, nq + 1
    do s = 0, 1
      do l = abs(j - s), j + s
        do lp = abs(j - s), j + s
          if (mod(l + lp, 2) /= 0 .or. max(l, lp) > nq) cycle
          do n = 0, (nq - l) / 2
            do np = 0, (nq - lp) / 2
              vc = 0.0_dp
              if (wcoul /= 0.0_dp .and. l == lp) vc = pair_get(opc, j, s, lp, np, l, n)
              write (u, '(6i4,2es25.16)') j, s, lp, np, l, n, pair_get(opv, j, s, lp, np, l, n), vc
            end do
          end do
        end do
      end do
    end do
  end do
  close (u)
end program pairdump
