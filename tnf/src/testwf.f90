!> Test state: the exactly antisymmetric model wave function of the test suite (wavefunction.f90, J = T = 1/2,
!> random seed 20261201), its normalisation, the channel tables of SPEC Sec. 2 and the projection onto partial
!> waves. The projection uses the coupling coefficients of tnf_literal (general spherical harmonics), not the
!> spin-angle functions of tnf_mod.
module testwf
  use kinds
  use quadrature, only: gauleg, radial_mesh
  use angmom, only: ylm
  use wavefunction
  use tnf_literal, only: pw_terms, lit_isostate
  implicit none
  integer, parameter :: seed_default = 20261201
  real(dp) :: wf_norms(3) = 0.0_dp, wf_ptarget(3) = 0.0_dp

contains

  !> Channels (l s) j t, (lam 1/2) I, J = 1/2, positive parity, pair-antisymmetric, with j <= jmax,
  !> lam <= lammax, l + lam <= lsummax; T = 1/2 and, if t32, T = 3/2.
  subroutine make_channels(jmax, lammax, lsummax, t32, n, l, s, j, t, lamb, twoI, twoT)
    integer, intent(in) :: jmax, lammax, lsummax
    logical, intent(in) :: t32
    integer, intent(out) :: n
    integer, allocatable, intent(out) :: l(:), s(:), j(:), t(:), lamb(:), twoI(:), twoT(:)
    integer :: pass, jj, ss, ll, tt, ii, la, tT2
    do pass = 1, 2
      n = 0
      do tT2 = 1, 3, 2
        if (tT2 == 3 .and. .not. t32) cycle
        do jj = 0, jmax
          do ss = 0, 1
            do ll = abs(jj - ss), jj + ss
              tt = mod(ll + ss + 1, 2)
              if (tT2 == 3 .and. tt == 0) cycle
              do ii = abs(2 * jj - 1), 2 * jj + 1, 2
                do la = (ii - 1) / 2, (ii + 1) / 2
                  if (mod(ll + la, 2) /= 0) cycle
                  if (la > lammax .or. ll + la > lsummax) cycle
                  n = n + 1
                  if (pass == 2) then
                    l(n) = ll; s(n) = ss; j(n) = jj; t(n) = tt; lamb(n) = la; twoI(n) = ii; twoT(n) = tT2
                  end if
                end do
              end do
            end do
          end do
        end do
      end do
      if (pass == 1) allocate (l(n), s(n), j(n), t(n), lamb(n), twoI(n), twoT(n))
    end do
  end subroutine make_channels

  !> Psi_alpha(p, q) = <p q alpha|Psi> of the model wave function (which = 0) or of its S, S', D component
  !> with unit amplitude (which = 1, 2, 3):
  !>   Psi_alpha = int dp^ dq^ Y_alpha^+(p^, q^) psi(p, q) = (8 pi^2/2) sum_M int dx [...](p^ = z, q^ in the xz plane).
  subroutine project_model(np, p, nq, q, nch, l, s, j, t, lamb, twoI, twoT, iMT, which, psi, maximag)
    integer, intent(in) :: np, nq, nch, iMT, which
    real(dp), intent(in) :: p(np), q(nq)
    integer, intent(in) :: l(nch), s(nch), j(nch), t(nch), lamb(nch), twoI(nch), twoT(nch)
    real(dp), intent(out) :: psi(np, nq, nch)
    real(dp), intent(out), optional :: maximag
    integer, parameter :: nxw = 32, mxt = 160
    real(dp) :: x(nxw), w(nxw), eta(8, nch), co(mxt), mi
    complex(dp), allocatable :: yb(:, :, :, :)          ! (8 spin, nch, M, ix): conjugated spin-angle function
    complex(dp) :: comp(8, 8), acc, v(8)
    integer :: ist(mxt), ml(mxt), mla(mxt), nt, ic, im, ix, k, ip, iq, twoMT
    twoMT = 3 - 2 * iMT
    call gauleg(nxw, x, w)
    allocate (yb(8, nch, 2, nxw))
    yb = (0.0_dp, 0.0_dp)
    do ic = 1, nch
      call lit_isostate(t(ic), twoT(ic), twoMT, eta(:, ic))
      do im = 1, 2
        call pw_terms(l(ic), s(ic), j(ic), lamb(ic), twoI(ic), 1, 3 - 2 * im, nt, ist, ml, mla, co)
        do ix = 1, nxw
          do k = 1, nt
            yb(ist(k), ic, im, ix) = yb(ist(k), ic, im, ix) &
                                     + co(k) * conjg(ylm(l(ic), ml(k), 1.0_dp, 0.0_dp) * ylm(lamb(ic), mla(k), x(ix), 0.0_dp))
          end do
        end do
      end do
    end do
    mi = 0.0_dp
    !$omp parallel do collapse(2) private(iq, ip, ix, im, comp, ic, v, acc) reduction(max:mi) schedule(dynamic, 8)
    do iq = 1, nq
      do ip = 1, np
        psi(ip, iq, :) = 0.0_dp
        do ix = 1, nxw
          do im = 1, 2
            call psi_eval([0.0_dp, 0.0_dp, p(ip)], q(iq) * [sqrt(max(0.0_dp, 1.0_dp - x(ix)**2)), 0.0_dp, x(ix)], &
                          im, iMT, comp, which)
            do ic = 1, nch
              v = matmul(comp, eta(:, ic))
              acc = sum(yb(:, ic, im, ix) * v)
              psi(ip, iq, ic) = psi(ip, iq, ic) + 4.0_dp * pi**2 * w(ix) * real(acc, dp)
              mi = max(mi, abs(aimag(acc)))
            end do
          end do
        end do
      end do
    end do
    !$omp end parallel do
    if (present(maximag)) maximag = mi
    deallocate (yb)
  end subroutine project_model

  !> Parameters of the random model wave function of the test suite and its normalisation: the norms of the
  !> S, S', D components are computed in partial waves (j <= 5, complete for this model) on a fine mesh.
  subroutine setup_model(seed)
    integer, intent(in) :: seed
    integer, parameter :: n1 = 72, n2 = 32
    real(dp) :: pSp, pD, sSp, sD, xp(n1 + n2), wp(n1 + n2)
    real(dp), allocatable :: psi(:, :, :)
    integer, allocatable :: l(:), s(:), j(:), t(:), lamb(:), twoI(:), twoT(:)
    integer :: n, k, ic, iq
    call wf_tables()
    call wf_random(seed, pSp, pD, sSp, sD)
    call make_channels(5, 99, 99, .false., n, l, s, j, t, lamb, twoI, twoT)
    call radial_mesh(n1, n2, 1.0_dp, 5.0_dp, 16.0_dp, xp, wp)
    allocate (psi(n1 + n2, n1 + n2, n))
    do k = 1, 3
      call project_model(n1 + n2, xp, n1 + n2, xp, n, l, s, j, t, lamb, twoI, twoT, 1, k, psi)
      wf_norms(k) = 0.0_dp
      do ic = 1, n
        do iq = 1, n1 + n2
          wf_norms(k) = wf_norms(k) + wp(iq) * xp(iq)**2 * sum(wp * xp**2 * psi(:, iq, ic)**2)
        end do
      end do
    end do
    ampS = sqrt((1.0_dp - pSp - pD) / wf_norms(1)); ampSp = sSp * sqrt(pSp / wf_norms(2)); ampD = sD * sqrt(pD / wf_norms(3))
    probS = 1.0_dp - pSp - pD; probSp = pSp; probD = pD
    wf_ptarget = [probS, probSp, probD]
    deallocate (psi)
  end subroutine setup_model

  subroutine print_model(u)
    integer, intent(in) :: u
    write (u, '(a,3f9.5)') ' model wave function: probabilities S, S'', D      :', probS, probSp, probD
    write (u, '(a,4f9.5)') ' widths (fm^-1) bS1, bS2, bS'', bD                 :', bS1, bS2, bSp, bD
    write (u, '(a,5es11.3)') ' admixtures aS2, c4, c8, d4, e4                  :', aS2, c4, c8, d4, e4
    write (u, '(a,3es16.8)') ' amplitudes S, S'', D                            :', ampS, ampSp, ampD
  end subroutine print_model

  !> A second test state with a realistic range (not antisymmetric under 1 <-> 3, 2 <-> 3; used for the numerical
  !> accuracy only):  Psi_alpha(p, q) = a_alpha p^l q^lam exp(-K^2/beta^2) / (K^2 + kappa^2)^(2 + (l + lam)/2),
  !> K^2 = p^2 + 3 q^2/4, with fixed amplitudes a_alpha that decrease with j. In coordinate space it falls off
  !> like exp(-kappa rho) in the hyperradius.
  subroutine tail_state(np, p, nq, q, nch, l, j, lamb, kappa, beta, shift, psi)
    integer, intent(in) :: np, nq, nch
    real(dp), intent(in) :: p(np), q(nq), kappa, beta, shift
    integer, intent(in) :: l(nch), j(nch), lamb(nch)
    real(dp), intent(out) :: psi(np, nq, nch)
    integer :: ic, ip, iq
    real(dp) :: k2, a
    do ic = 1, nch
      a = cos(1.7_dp * ic + shift) / (1.0_dp + j(ic))**2
      do iq = 1, nq
        do ip = 1, np
          k2 = p(ip)**2 + 0.75_dp * q(iq)**2
          psi(ip, iq, ic) = a * p(ip)**l(ic) * q(iq)**lamb(ic) * exp(-k2 / beta**2) &
                            / (k2 + kappa**2)**(2.0_dp + 0.5_dp * (l(ic) + lamb(ic)))
        end do
      end do
    end do
  end subroutine tail_state

  !> sum_alpha int dp p^2 int dq q^2 a_alpha b_alpha
  real(dp) function pw_dot(np, p, wp, nq, q, wq, nch, a, b) result(d)
    integer, intent(in) :: np, nq, nch
    real(dp), intent(in) :: p(np), wp(np), q(nq), wq(nq), a(np, nq, nch), b(np, nq, nch)
    integer :: ic, iq
    d = 0.0_dp
    do ic = 1, nch
      do iq = 1, nq
        d = d + wq(iq) * q(iq)**2 * sum(wp * p**2 * a(:, iq, ic) * b(:, iq, ic))
      end do
    end do
  end function pw_dot
end module testwf
