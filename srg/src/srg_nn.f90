!> SRG evolution of a two-nucleon potential file (SPEC Sec. 3) and of the unitary transformation U_lambda.
!>
!>   srg_nn POTFILE LAMBDA OUTPOT OUTU [NP1 NP2 PA PB PC] [TOL]
!>
!> POTFILE  potential file on the mesh radial_mesh(NP1, NP2, PA, PB, PC) (default 44 20 1 7 35)
!> LAMBDA   flow parameter in fm^-1 (s = lambda^-4, units hbar^2/m_N = 1 with m_N of SPEC Sec. 1)
!> OUTPOT   evolved potential, same format and blocks as POTFILE; after the last block the trailer
!>          character(8) 'SRG-src1', int64 CRC-32 of POTFILE, character(8) 'SRG-lam1', float64 lambda  (SPEC Sec. 3),
!>          which a reader of the blocks does not reach
!> OUTU     transformation:  int32 npts; float64 p(npts), w(npts), lambda; int32 nblocks; per block the 7 integers
!>          j, s, t, mt, ncoup, l1, l2 of the potential file and float64 u(n, n), n = ncoup*npts, column-major,
!>          u(i, j) = f_i <p_i l_i| U_lambda |p_j l_j> f_j, f_i = p_i sqrt(w_i), index (ic - 1)*npts + ip.
!>          H_lambda = U_lambda H_0 U_lambda^T;  a bare pair wave function is chi_0 = U_lambda^T chi_lambda with
!>          chi(i) = f_i psi(p_i l_i).
!> TOL      error bound of a step of srg_evolve (default 1e-12), last argument with or without the mesh parameters
!>
!> The five mesh parameters are read only if all of them are given: with six to eight arguments those after OUTU are
!> ignored.  The weights of the mesh are not in the potential file and follow from the mesh parameters.
!> Both files are written under the names of part_name (module sysutil) and get their names when both are complete.
program srg_nn
  use kinds, only: dp, hbarc, mnuc
  use lapack_interfaces, only: dgemm, dsyev
  use quadrature, only: radial_mesh
  use srg_flow, only: srg_evolve
  use sysutil, only: part_name, rename_file, file_crc32
  use omp_lib, only: omp_get_wtime
  implicit none
  real(dp), parameter :: hb2m = hbarc**2 / mnuc   !< hbar^2/m_N in MeV fm^2
  character(512) :: potfile, outpot, outu, arg
  integer :: np1 = 44, np2 = 20, npts, nb, ib, u, uo, uu, n, nc, i, j, ic, jc, info, lwork
  real(dp) :: pa = 1.0_dp, pb = 7.0_dp, pc = 35.0_dp, lambda, sfin, tol = 1.0e-12_dp, t0, t1   !< lambda in fm^-1, sfin in fm^4
  integer, allocatable :: hdr(:, :), nstep(:), nrej(:), nrhs(:)   !< (7, nb): headers of the blocks; (nb): counters of srg_evolve
  ! f = p sqrt(w); vall (MeV fm^3), uall (2 npts, 2 npts, nb): potential and transformation of all blocks; v, h0, hs: V and
  ! H of one block in fm^-2, um: U_lambda, t = p^2
  real(dp), allocatable :: p(:), w(:), pf(:), f(:), vall(:, :, :), uall(:, :, :), v(:, :), um(:, :), t(:), h0(:, :), hs(:, :)
  real(dp), allocatable :: e0(:), es(:), work(:), r(:, :), chk(:, :)
  real(dp) :: ortho, simil, spec, vmax0, vmaxs

  if (command_argument_count() < 4) then
    write (*, '(a)') 'usage: srg_nn POTFILE LAMBDA OUTPOT OUTU [NP1 NP2 PA PB PC] [TOL]'; error stop 1
  end if
  call get_command_argument(1, potfile)
  call get_command_argument(2, arg); read (arg, *) lambda
  call get_command_argument(3, outpot)
  call get_command_argument(4, outu)
  if (command_argument_count() >= 9) then
    call get_command_argument(5, arg); read (arg, *) np1
    call get_command_argument(6, arg); read (arg, *) np2
    call get_command_argument(7, arg); read (arg, *) pa
    call get_command_argument(8, arg); read (arg, *) pb
    call get_command_argument(9, arg); read (arg, *) pc
  end if
  if (command_argument_count() == 5 .or. command_argument_count() >= 10) then
    call get_command_argument(command_argument_count(), arg); read (arg, *) tol
  end if
  sfin = lambda**(-4)

  open (newunit=u, file=trim(potfile), access='stream', form='unformatted', status='old', action='read')
  read (u) npts
  if (npts /= np1 + np2) error stop 'mesh size of the file differs from NP1 + NP2'
  allocate (p(npts), w(npts), pf(npts), f(npts))
  read (u) pf
  call radial_mesh(np1, np2, pa, pb, pc, p, w)
  if (maxval(abs(p - pf)) > 1.0e-9_dp) error stop 'mesh of the file differs from radial_mesh(NP1, NP2, PA, PB, PC)'
  f = p * sqrt(w)
  read (u) nb
  allocate (hdr(7, nb), vall(2 * npts, 2 * npts, nb), uall(2 * npts, 2 * npts, nb), nstep(nb), nrej(nb), nrhs(nb))
  vall = 0.0_dp; uall = 0.0_dp
  ! an uncoupled block fills the first npts rows and columns of vall
  do ib = 1, nb
    read (u) hdr(:, ib)
    n = hdr(5, ib) * npts
    read (u) vall(1:n, 1:n, ib)
  end do
  close (u)
  write (*, '(a,a)') ' potential file: ', trim(potfile)
  write (*, '(a,i0,a,f9.4,a,i0,a,f8.4,a,es12.5,a,es8.1)') ' mesh points ', npts, ', largest momentum ', p(npts), &
    ' fm^-1, blocks ', nb, &
    ';  lambda = ', lambda, ' fm^-1, s = ', sfin, ' fm^4, tolerance ', tol
  write (*, '(a)') '   j s t mt  l1 l2   steps  rejected    |U U^T - 1|   |U H0 U^T - Hs|  max |dE| (fm^-2)   max|V0| &
    &   max|Vs| (MeV fm^3)   lowest E0, Es (MeV)'

  t0 = omp_get_wtime()
  ! one block per thread: the blocks are independent, and vall and uall are written only in the own block
  !$omp parallel do schedule(dynamic) default(shared) &
  !$omp   private(ib, n, nc, v, um, t, h0, hs, e0, es, work, r, chk, i, j, ic, jc, info, lwork, ortho, simil, spec, vmax0, vmaxs)
  do ib = 1, nb
    nc = hdr(5, ib); n = nc * npts
    allocate (v(n, n), um(n, n), t(n), h0(n, n), hs(n, n), e0(n), es(n), r(n, n), chk(n, n))
    do ic = 1, nc
      t((ic - 1) * npts + 1:ic * npts) = p**2
    end do
    ! v(i, j) = f_i V f_j / (hbar^2/m_N) between orthonormal states
    do jc = 1, nc
      do j = 1, npts
        do ic = 1, nc
          do i = 1, npts
            v((ic - 1) * npts + i, (jc - 1) * npts + j) = f(i) * vall((ic - 1) * npts + i, (jc - 1) * npts + j, ib) * f(j) / hb2m
          end do
        end do
      end do
    end do
    vmax0 = maxval(abs(vall(1:n, 1:n, ib)))
    ! srg_evolve expects a symmetric matrix
    v = 0.5_dp * (v + transpose(v))
    h0 = v
    do i = 1, n
      h0(i, i) = h0(i, i) + t(i)
    end do
    call srg_evolve(n, t, v, um, sfin, tol, nstep(ib), nrej(ib), nrhs(ib))
    hs = v
    do i = 1, n
      hs(i, i) = hs(i, i) + t(i)
    end do
    ! checks: orthogonality |U U^T - 1|, similarity |U H_0 U^T - H_s|, eigenvalues of H_0 and H_s
    call dgemm('N', 'T', n, n, n, 1.0_dp, um, n, um, n, 0.0_dp, chk, n)
    do i = 1, n
      chk(i, i) = chk(i, i) - 1.0_dp
    end do
    ortho = maxval(abs(chk))
    call dgemm('N', 'N', n, n, n, 1.0_dp, um, n, h0, n, 0.0_dp, r, n)
    call dgemm('N', 'T', n, n, n, 1.0_dp, r, n, um, n, 0.0_dp, chk, n)
    simil = maxval(abs(chk - hs))
    lwork = 8 * n
    allocate (work(lwork))
    r = h0; call dsyev('N', 'U', n, r, n, e0, work, lwork, info)
    if (info /= 0) error stop 'srg_nn: dsyev failed for the bare Hamiltonian'
    r = hs; call dsyev('N', 'U', n, r, n, es, work, lwork, info)
    if (info /= 0) error stop 'srg_nn: dsyev failed for the evolved Hamiltonian'
    spec = maxval(abs(es - e0))
    deallocate (work)
    ! back to the momentum states of the potential file
    do jc = 1, nc
      do j = 1, npts
        do ic = 1, nc
          do i = 1, npts
            vall((ic - 1) * npts + i, (jc - 1) * npts + j, ib) = hb2m * v((ic - 1) * npts + i, (jc - 1) * npts + j) / (f(i) * f(j))
          end do
        end do
      end do
    end do
    vmaxs = maxval(abs(vall(1:n, 1:n, ib)))
    uall(1:n, 1:n, ib) = um
    !$omp critical
    write (*, '(1x,4i3,2i4,2i8,3es16.3,2f11.4,6x,2f13.6)') hdr(1:4, ib), hdr(6:7, ib), nstep(ib), nrej(ib), ortho, &
      simil, spec, vmax0, vmaxs, &
      hb2m * e0(1), hb2m * es(1)
    !$omp end critical
    deallocate (v, um, t, h0, hs, e0, es, r, chk)
  end do
  !$omp end parallel do
  t1 = omp_get_wtime()
  write (*, '(a,f8.1,a,i0)') ' evolved in ', t1 - t0, ' s;  evaluations of the flow, all blocks: ', sum(nrhs)

  ! evolved potential with the mesh and the headers of the input file, then the trailer with
  ! the checksum of the bare potential and lambda
  open (newunit=uo, file=part_name(outpot), access='stream', form='unformatted', status='replace', action='write')
  write (uo) npts
  write (uo) pf
  write (uo) nb
  do ib = 1, nb
    n = hdr(5, ib) * npts
    write (uo) hdr(:, ib)
    write (uo) vall(1:n, 1:n, ib)
  end do
  write (uo) 'SRG-src1', file_crc32(potfile), 'SRG-lam1', lambda
  close (uo)
  ! transformation: the file contains the weights and lambda in addition
  open (newunit=uu, file=part_name(outu), access='stream', form='unformatted', status='replace', action='write')
  write (uu) npts
  write (uu) p, w, lambda
  write (uu) nb
  do ib = 1, nb
    n = hdr(5, ib) * npts
    write (uu) hdr(:, ib)
    write (uu) uall(1:n, 1:n, ib)
  end do
  close (uu)
  call rename_file(part_name(outpot), outpot)
  call rename_file(part_name(outu), outu)
  write (*, '(a,a)') ' written: ', trim(outpot)
  write (*, '(a,a)') ' written: ', trim(outu)
end program srg_nn
