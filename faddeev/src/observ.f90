!> Properties of a partial-wave function Psi_alpha(p, q): probabilities of total orbital angular momentum L and
!> spin S, radii, and the wave-function file of SPEC Sec. 4.
module observ
  use kinds, only: int32, dp
  use angmom, only: cg
  use interp, only: deriv_stencil
  use channels, only: ls_coef, chset_t
  use sysutil, only: part_name, rename_file
  implicit none
  private
  public :: ls_probs, radii, write_wf
contains

  !> Probabilities P(L, S, T) from the recoupling [(l s)j (lam 1/2)I] -> [(l lam)L (s 1/2)S]:
  !>   Phi_{l lam s T; L S}(p, q) = sum_{j I} <[(l lam)L (s 1/2)S] 1/2 | [(l s)j (lam 1/2)I] 1/2> Psi_alpha(p, q).
  !> pls(L, iS, iT): L = 0..2, iS = 1, 2 for S = 1/2, 3/2, iT = 1, 2 for T = 1/2, 3/2.
  !> psym: part of L = 0, S = T = 1/2 with a symmetric space function, i.e. the projection on the antisymmetric
  !> spin-isospin state (chi_{s=0} eta_{t=1} - chi_{s=1} eta_{t=0}) / sqrt 2 (principal S state).
  !> wpq(np, nq): integration weights w_p p^2 w_q q^2.
  subroutine ls_probs(set, np, nq, wpq, psi, pls, psym)
    type(chset_t), intent(in) :: set
    integer, intent(in) :: np, nq
    real(dp), intent(in) :: wpq(np, nq), psi(np, nq, set%nch)
    real(dp), intent(out) :: pls(0:2, 2, 2), psym
    real(dp) :: phi(np, nq, 0:1), c
    integer :: l, lam, s, iT, bigL, iS, k, a
    logical :: any_ch(0:1)
    pls = 0.0_dp; psym = 0.0_dp
    do l = 0, set%lmax
      do lam = 0, set%lammax
        if (mod(l + lam, 2) /= 0) cycle
        do iT = 1, 2
          do bigL = abs(l - lam), min(l + lam, 2)
            do iS = 1, 2
              ! L and S couple to J = 1/2; a pair with s = 0 has S = 1/2 only
              if (abs(2 * bigL - (2 * iS - 1)) /= 1) cycle
              phi = 0.0_dp; any_ch = .false.
              do s = 0, 1
                if (s == 0 .and. iS == 2) cycle
                do k = 1, set%nch
                  a = set%ch_ss(k)
                  if (set%l(a) /= l .or. set%lam(a) /= lam .or. set%s(a) /= s .or. set%ch_twoT(k) /= 2 * iT - 1) cycle
                  c = ls_coef(l, s, set%j(a), lam, set%twoI(a), bigL, 2 * iS - 1)
                  phi(:, :, s) = phi(:, :, s) + c * psi(:, :, k)
                  any_ch(s) = .true.
                end do
                if (any_ch(s)) pls(bigL, iS, iT) = pls(bigL, iS, iT) + sum(wpq * phi(:, :, s)**2)
              end do
              ! even l: the Pauli principle gives t = 1 for s = 0 and t = 0 for s = 1, the two terms of the principal S state
              if (bigL == 0 .and. iS == 1 .and. iT == 1 .and. mod(l, 2) == 0) &
                psym = psym + 0.5_dp * sum(wpq * (phi(:, :, 0) - phi(:, :, 1))**2)
            end do
          end do
        end do
      end do
    end do
  end subroutine ls_probs

  !> Point proton and neutron rms radii. With rho = r3 - (r1 + r2)/2 conjugate to q and r3 - R = (2/3) rho,
  !>   r_x^2 = (4/9) <Psi| Pi_3^x rho^2 |Psi> / <Psi| Pi_3^x |Psi>,
  !>   <Psi| Pi^x rho^2 |Psi> = sum pi^x_{TT'}(t) int dp p^2 int dq q^2 [dPsi/dq dPsi'/dq + lam(lam+1)/q^2 Psi Psi'],
  !>   pi^x_{TT'}(t) = <t mt 1/2 m3|T M_T> <t mt 1/2 m3|T' M_T>,  m3 = +1/2 (x = proton), -1/2 (neutron).
  !> The derivative is that of the Lagrange polynomial through 7 neighbouring mesh points.
  !> zp, zn: 3 <Psi|Pi_3^x|Psi> (proton and neutron number times the norm of Psi in the basis).  rp, rn in fm.
  subroutine radii(set, twoMT, np, p, wp, nq, q, wq, psi, rp, rn, zp, zn)
    type(chset_t), intent(in) :: set
    integer, intent(in) :: twoMT, np, nq
    real(dp), intent(in) :: p(np), wp(np), q(nq), wq(nq), psi(np, nq, set%nch)
    real(dp), intent(out) :: rp, rn, zp, zn
    integer, parameter :: nd = 7
    real(dp) :: d(nd, nq), r2(2), nn(2), pr(2), s0, s2, wgt
    real(dp), allocatable :: dpsi(:, :, :)
    integer :: i0(nq), iq, ip, k, kp, a, iT, iTp, m, t, lam
    ! dPsi/dq on the q mesh
    do iq = 1, nq
      call deriv_stencil(nq, q, iq, nd, i0(iq), d(:, iq))
    end do
    allocate (dpsi(np, nq, set%nch))
    dpsi = 0.0_dp
    do k = 1, set%nch
      do iq = 1, nq
        do m = 1, nd
          dpsi(:, iq, k) = dpsi(:, iq, k) + d(m, iq) * psi(:, i0(iq) + m - 1, k)
        end do
      end do
    end do
    ! Pi_3^x and rho^2 conserve l, s, j, lam, I and t: only channels that differ in T interfere.  Index 1: proton,
    ! 2: neutron; nn = <Pi_3^x>, r2 = <Pi_3^x rho^2>
    r2 = 0.0_dp; nn = 0.0_dp
    do a = 1, set%nss
      t = set%t(a); lam = set%lam(a)
      do iT = 1, 2
        k = set%ss_ch(iT, a)
        if (k == 0) cycle
        do iTp = 1, 2
          kp = set%ss_ch(iTp, a)
          if (kp == 0) cycle
          ! isospin factors with mt = M_T - m3
          pr(1) = cg(2 * t, twoMT - 1, 1, 1, 2 * iT - 1, twoMT) * cg(2 * t, twoMT - 1, 1, 1, 2 * iTp - 1, twoMT)
          pr(2) = cg(2 * t, twoMT + 1, 1, -1, 2 * iT - 1, twoMT) * cg(2 * t, twoMT + 1, 1, -1, 2 * iTp - 1, twoMT)
          ! s0 = <Psi|Psi'>, s2 = <Psi|rho^2|Psi'> (the 1/q^2 of the centrifugal term cancels the q^2 of the measure)
          s0 = 0.0_dp; s2 = 0.0_dp
          do iq = 1, nq
            do ip = 1, np
              wgt = wp(ip) * p(ip)**2 * wq(iq)
              s0 = s0 + wgt * q(iq)**2 * psi(ip, iq, k) * psi(ip, iq, kp)
              s2 = s2 + wgt * (q(iq)**2 * dpsi(ip, iq, k) * dpsi(ip, iq, kp) + lam * (lam + 1) * psi(ip, iq, k) * psi(ip, iq, kp))
            end do
          end do
          nn = nn + pr * s0; r2 = r2 + pr * s2
        end do
      end do
    end do
    rp = 0.0_dp; rn = 0.0_dp
    if (nn(1) > 0.0_dp) rp = sqrt(4.0_dp / 9.0_dp * r2(1) / nn(1))
    if (nn(2) > 0.0_dp) rn = sqrt(4.0_dp / 9.0_dp * r2(2) / nn(2))
    zp = 3.0_dp * nn(1); zn = 3.0_dp * nn(2)
    deallocate (dpsi)
  end subroutine radii

  !> Wave-function file of SPEC Sec. 4 (binary stream in the byte order of the machine; SPEC: little endian).
  !> e, ekin, evnn, ev3n: energy and expectation values in MeV; psi on the meshes p, q (fm^-1; wp, wq bare weights).
  !> The file is written under the name part_name(fname) and gets its name when it is complete.
  subroutine write_wf(fname, twoMT, np, p, wp, nq, q, wq, set, psi, e, ekin, evnn, ev3n)
    character(*), intent(in) :: fname
    type(chset_t), intent(in) :: set
    integer, intent(in) :: twoMT, np, nq
    real(dp), intent(in) :: p(np), wp(np), q(nq), wq(nq), psi(np, nq, set%nch), e, ekin, evnn, ev3n
    integer :: u, k
    integer(int32) :: tab(set%nch, 7)
    ! the seven columns of tab are written one after the other: l, s, j, t, lam, 2I, 2T
    do k = 1, set%nch
      tab(k, :) = [set%l(set%ch_ss(k)), set%s(set%ch_ss(k)), set%j(set%ch_ss(k)), set%t(set%ch_ss(k)), &
                   set%lam(set%ch_ss(k)), set%twoI(set%ch_ss(k)), set%ch_twoT(k)]
    end do
    open (newunit=u, file=part_name(fname), access='stream', form='unformatted', status='replace', action='write')
    write (u) int(twoMT, int32), int(np, int32), int(nq, int32), int(set%nch, int32)
    write (u) e, ekin, evnn, ev3n
    write (u) p, wp, q, wq
    write (u) tab
    write (u) psi
    close (u)
    call rename_file(part_name(fname), fname)
  end subroutine write_wf
end module observ
