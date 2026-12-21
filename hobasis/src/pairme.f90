!> Operators of one nucleon pair in the oscillator basis of its relative momentum p = (k1 - k2)/2:
!> phi_nl(p) = b12^(3/2) R_nl(p b12), b12^2 = 2 hbar^2/(m omega).  Matrix elements in MeV (or dimensionless).
module pairme
  use kinds, only: int32, dp, hbarc, mnuc, alpha_em
  use quadrature, only: gauleg, radial_mesh
  use ho_lib, only: ho_radial, phase
  implicit none
  private
  public :: pairop, pair_get, pair_kinetic, pair_oscillator, pair_coulomb, pair_from_file, pair_from_ufile, hb2m, &
            pair_isospin
  real(dp), parameter :: hb2m = hbarc**2 / mnuc !< hbar^2/m_N in MeV fm^2

  !> v(n', n, il', il, s, j): <n' l' | O^(j s) | n l>, l = j - 2 + il (il = 1, 2, 3); s = 0: il = 2 only.
  !> Only pair states allowed by the Pauli principle are meant: t follows from (-1)^(l+s+t) = -1.
  type pairop
    integer :: nq = -1, nm = -1, jmax = -1       !< cut 2 n + l <= nq; largest n (nq/2) and j of the array
    real(dp), allocatable :: v(:, :, :, :, :, :) !< (0:nm, 0:nm, 3, 3, 0:1, 0:jmax)
  end type pairop
contains

  !> Allocates a pair operator for 2 n + l <= nq and j <= jmax and sets it to zero.
  subroutine pair_alloc(op, nq, jmax)
    type(pairop), intent(out) :: op
    integer, intent(in) :: nq, jmax
    op%nq = nq; op%nm = nq / 2; op%jmax = jmax
    allocate (op%v(0:op%nm, 0:op%nm, 3, 3, 0:1, 0:jmax))
    op%v = 0.0_dp
  end subroutine pair_alloc

  !> Matrix element <np (lp s) j|O|n (l s) j>; zero for j, n or np above the stored range.  l and lp must be among
  !> j - 1, j, j + 1 (not tested).
  pure real(dp) function pair_get(op, j, s, lp, np, l, n) result(x)
    type(pairop), intent(in) :: op
    integer, intent(in) :: j, s, lp, np, l, n
    x = 0.0_dp
    if (j > op%jmax .or. np > op%nm .or. n > op%nm) return
    x = op%v(np, n, lp - j + 2, l - j + 2, s, j)
  end function pair_get

  !> Isospin of the antisymmetric pair state: l + s + t is odd.
  pure integer function pair_isospin(l, s) result(t)
    integer, intent(in) :: l, s
    t = mod(l + s + 1, 2)
  end function pair_isospin

  !> Operator diagonal in l, s, j with the radial matrix fac * m(n', n, l), for all pair states with 2 n + l <= nq
  subroutine pair_radial_op(op, nq, m, tsel, fac)
    type(pairop), intent(out) :: op
    integer, intent(in) :: nq
    real(dp), intent(in) :: m(0:, 0:, 0:)
    integer, intent(in) :: tsel        !< -1: all pair states; 0 or 1: only those with this isospin
    real(dp), intent(in) :: fac
    integer :: j, s, il, l
    call pair_alloc(op, nq, nq + 1)
    do j = 0, nq + 1
      do s = 0, 1
        do il = 1, 3
          l = j - 2 + il
          if (l < 0 .or. l > nq) cycle
          if (s == 0 .and. il /= 2) cycle
          if (tsel >= 0 .and. pair_isospin(l, s) /= tsel) cycle
          op%v(:, :, il, il, s, j) = fac * m(0:op%nm, 0:op%nm, l)
        end do
      end do
    end do
  end subroutine pair_radial_op

  !> Kinetic operator hbar omega x^2 = 2 hbar^2 p^2/m of one pair (x = p b12; omega: oscillator energy in MeV).  The
  !> intrinsic kinetic energy of A nucleons is 1/A times its sum over the pairs, i.e. (A - 1)/2 times its expectation value
  !> for one pair of an antisymmetric state.
  subroutine pair_kinetic(omega, nq, op)
    real(dp), intent(in) :: omega
    integer, intent(in) :: nq
    type(pairop), intent(out) :: op
    real(dp), allocatable :: m(:, :, :)
    integer :: l, n
    allocate (m(0:nq / 2, 0:nq / 2, 0:nq)); m = 0.0_dp
    do l = 0, nq
      do n = 0, nq / 2
        ! <n|x^2|n> = 2 n + l + 3/2, <n+1|x^2|n> = -sqrt((n + 1)(n + l + 3/2)) for radial functions positive at small x
        m(n, n, l) = 2 * n + l + 1.5_dp
        if (n < nq / 2) then
          m(n + 1, n, l) = -sqrt((n + 1) * (n + l + 1.5_dp)); m(n, n + 1, l) = m(n + 1, n, l)
        end if
      end do
    end do
    call pair_radial_op(op, nq, m, -1, omega)
  end subroutine pair_kinetic

  !> Oscillator force fac hbar omega rho^2 - v0 (rho = r / b12, conjugate to x; v0 in MeV).  hbar omega (x^2 + rho^2) / A
  !> summed over the pairs of A nucleons is the oscillator Hamiltonian of their internal motion, with the energies
  !> (N + 3 (A - 1) / 2) hbar omega: fac = c / A gives a nucleus with the exact ground-state energy
  !> (N_0 + 3 (A - 1) / 2) hbar omega sqrt(c) - v0 A (A - 1) / 2.  For tests.
  subroutine pair_oscillator(omega, nq, fac, v0, op)
    real(dp), intent(in) :: omega, fac, v0
    integer, intent(in) :: nq
    type(pairop), intent(out) :: op
    real(dp), allocatable :: m(:, :, :)
    integer :: l, n
    allocate (m(0:nq / 2, 0:nq / 2, 0:nq)); m = 0.0_dp
    do l = 0, nq
      do n = 0, nq / 2
        ! rho^2: as x^2, but the off-diagonal elements are positive, from the factor (-1)^n of the functions of r (ho_lib)
        m(n, n, l) = 2 * n + l + 1.5_dp - v0 / (fac * omega)
        if (n < nq / 2) then
          m(n + 1, n, l) = sqrt((n + 1) * (n + l + 1.5_dp)); m(n, n + 1, l) = m(n + 1, n, l)
        end if
      end do
    end do
    call pair_radial_op(op, nq, m, -1, fac * omega)
  end subroutine pair_oscillator

  !> fac * alpha hbar c / r in the pair states with isospin 1; fac is the weight of the force in these states (1/3 for a
  !> nucleus with T = 0, where a third of these pairs are pp)
  subroutine pair_coulomb(omega, nq, fac, op)
    real(dp), intent(in) :: omega, fac
    integer, intent(in) :: nq
    type(pairop), intent(out) :: op
    integer, parameter :: ng = 600
    real(dp) :: xg(ng), wg(ng), b12, xmax
    real(dp), allocatable :: m(:, :, :), r(:, :)
    integer :: l, n, np, k, nm
    ! integration over rho = r/b12 up to 9 above sqrt(2 nq + 3), the classical turning point of the highest shell
    nm = nq / 2; b12 = sqrt(2.0_dp * hb2m / omega); xmax = sqrt(2.0_dp * nq + 3.0_dp) + 9.0_dp
    call gauleg(ng, xg, wg); xg = 0.5_dp * xmax * (xg + 1.0_dp); wg = 0.5_dp * xmax * wg
    allocate (m(0:nm, 0:nm, 0:nq), r(0:nm, ng)); m = 0.0_dp
    do l = 0, nq
      do k = 1, ng
        call ho_radial(nm, l, xg(k), r(:, k))
      end do
      do n = 0, nm
        do np = 0, nm
          ! <n' l|1/rho|n l> = (-1)^(n+n') int drho rho R_n'l(rho) R_nl(rho)
          m(np, n, l) = phase(n + np) * sum(wg * xg * r(np, :) * r(n, :))
        end do
      end do
    end do
    call pair_radial_op(op, nq, m, 1, fac * alpha_em * hbarc / b12)
  end subroutine pair_coulomb

  !> Potential file of SPEC Sec. 3 on radial_mesh(mesh) -> oscillator basis.  mesh: np1, np2, p1, p2, p3 of radial_mesh
  !> (fm^-1).  wt(-1:1): weights of the nn, np, pp blocks in the pair states with isospin 1; a charge-averaged file
  !> (vnn_avg) has these blocks under mt = 0 and is read with wt = (0, 1, 0).
  subroutine pair_from_file(fn, mesh, omega, nq, wt, op)
    character(*), intent(in) :: fn
    real(dp), intent(in) :: mesh(5), omega, wt(-1:1)
    integer, intent(in) :: nq
    type(pairop), intent(out) :: op
    call project(fn, mesh, omega, nq, wt, .false., op)
  end subroutine pair_from_file

  !> Transformation file of ../srg/srg_nn (matrix f <p|U|p'> f', f = p sqrt(w)) -> <n' l'|U|n l> for all pair states with
  !> 2 n + l <= nq on both sides.  For isospin 1 the blocks with mt = 0 are taken (charge average).
  subroutine pair_from_ufile(fn, mesh, omega, nq, op)
    character(*), intent(in) :: fn
    real(dp), intent(in) :: mesh(5), omega
    integer, intent(in) :: nq
    type(pairop), intent(out) :: op
    call project(fn, mesh, omega, nq, [0.0_dp, 1.0_dp, 0.0_dp], .true., op)
  end subroutine pair_from_ufile

  !> Projects the blocks of a potential file (isu = .false.) or of a transformation file (isu = .true.: U - 1) from
  !> the momentum mesh onto the oscillator functions, 2 n + l <= nq; wt = weights of the charge states mt = -1, 0, 1
  !> of t = 1.  The momenta of the file must be those of radial_mesh(mesh) (tested), and j <= 8.
  subroutine project(fn, mesh, omega, nq, wt, isu, op)
    character(*), intent(in) :: fn
    real(dp), intent(in) :: mesh(5), omega, wt(-1:1)
    integer, intent(in) :: nq
    logical, intent(in) :: isu
    type(pairop), intent(out) :: op
    integer(int32) :: npts4, nb4, hd(7)
    integer :: u, npts, ib, np1, np2, j, s, t, mt, nc, l(2), ic, jc, n, np, nm, i, jmaxf
    real(dp), allocatable :: p(:), w(:), pf(:), wf(:), v(:, :), phi(:, :, :), tmp(:, :), blk(:, :), lam(:)
    real(dp) :: b12, f
    nm = nq / 2; b12 = sqrt(2.0_dp * hb2m / omega)
    np1 = nint(mesh(1)); np2 = nint(mesh(2))
    allocate (p(np1 + np2), w(np1 + np2))
    call radial_mesh(np1, np2, mesh(3), mesh(4), mesh(5), p, w)
    open (newunit=u, file=fn, access='stream', form='unformatted', status='old', action='read')
    read (u) npts4; npts = npts4
    if (npts /= np1 + np2) error stop 'pairme: mesh of the file differs from the mesh given'
    allocate (pf(npts), wf(npts), lam(1))
    ! the weights are those of the map; a potential file has only the momenta, a U file also the weights and lambda
    read (u) pf
    if (isu) read (u) wf, lam(1)
    if (maxval(abs(pf - p)) > 1.0e-10_dp) error stop 'pairme: momenta of the file differ from the mesh given'
    read (u) nb4
    call pair_alloc(op, nq, 8)
    ! oscillator functions at the mesh points with the factors of the integration; l <= 9 since j <= 8
    allocate (phi(npts, 0:nm, 0:9))
    do i = 1, npts
      do ic = 0, 9
        call ho_radial(nm, ic, p(i) * b12, phi(i, :, ic))
      end do
      f = p(i) * sqrt(w(i)) * b12**1.5_dp
      if (.not. isu) f = f * p(i) * sqrt(w(i))
      phi(i, :, :) = f * phi(i, :, :)      ! U files hold f U f already; potential files need p^2 w
    end do
    jmaxf = 0
    ! one block: int32 j, s, t, mt, ncoup, l1, l2; float64 v(ncoup npts, ncoup npts), index (ic - 1) npts + ip
    do ib = 1, nb4
      read (u) hd
      j = hd(1); s = hd(2); t = hd(3); mt = hd(4)
      nc = hd(5); l(1) = hd(6); l(2) = hd(7)
      allocate (v(nc * npts, nc * npts)); read (u) v
      jmaxf = max(jmaxf, j)
      if (j > 8) error stop 'pairme: j > 8 in the file'
      ! the charge states of t = 1 are added up with their weights
      f = 1.0_dp
      if (t == 1) f = wt(mt)
      if (f /= 0.0_dp) then
        ! <n' l'|O|n l> = sum_{i i'} phi_n'l'(p_i') O_l'l(p_i', p_i) phi_nl(p_i) for the partial waves ic: l' and jc: l
        do ic = 1, nc
          do jc = 1, nc
            allocate (blk(npts, npts), tmp(npts, 0:nm))
            blk = v((ic - 1) * npts + 1:ic * npts, (jc - 1) * npts + 1:jc * npts)
            ! the 1 of U = 1 + (U - 1) is taken out on the mesh and added below in the oscillator basis, where it is exact
            if (isu .and. ic == jc) then
              do i = 1, npts
                blk(i, i) = blk(i, i) - 1.0_dp
              end do
            end if
            tmp = matmul(blk, phi(:, :, l(jc)))
            do n = 0, nm
              do np = 0, nm
                op%v(np, n, l(ic) - j + 2, l(jc) - j + 2, s, j) = op%v(np, n, l(ic) - j + 2, l(jc) - j + 2, s, j) &
                  + f * sum(phi(:, np, l(ic)) * tmp(:, n))
              end do
              if (isu .and. ic == jc) op%v(n, n, l(ic) - j + 2, l(jc) - j + 2, s, j) = &
                op%v(n, n, l(ic) - j + 2, l(jc) - j + 2, s, j) + f
            end do
            deallocate (blk, tmp)
          end do
        end do
      end if
      deallocate (v)
    end do
    close (u)
    ! pair_get returns 0 for j above the last block of the file
    op%jmax = min(op%jmax, jmaxf)
  end subroutine project
end module pairme
