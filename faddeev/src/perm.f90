!> Permutation operator P = P12 P23 + P13 P23 in the partial-wave basis.
!>
!> For a function psi(x1, x2, x3) = sum_alpha psi_alpha(p, q) S_a(phat, qhat; m1 m2 m3) I_{tT}(tau1 tau2 tau3),
!> p = (k1 - k2)/2, q = k3, antisymmetric in the pair (12),
!>   (P psi)(x1, x2, x3) = psi(x2, x3, x1) + psi(x3, x1, x2),
!> and both terms have the same projection on pair-antisymmetric channels. With p' = (k2 - k3)/2 = -p/2 - 3q/4 and
!> q' = k1 = p - q/2,
!>   (P psi)_alpha(p, q) = 2 * 8 pi^2 * int_{-1}^{1} dx sum_alpha' F_T(t, t') G_{a a'}(p, q, x) psi_alpha'(|p'|, |q'|),
!>   G_{a a'}(p, q, x)   = (1/2) sum_M sum_{m1 m2 m3} S_a^M(phat, qhat; m1 m2 m3) S_a'^M(p'hat, q'hat; m2 m3 m1),
!> evaluated for qhat = z, phat = (sqrt(1 - x^2), 0, x) (all spherical harmonics real); 8 pi^2 is the volume of the
!> rotation group and the average over M makes the fixed geometry equivalent to the angular integration.
!> F_T(t, t') = sum_tau I_{tT}(tau1 tau2 tau3) I_{t'T}(tau2 tau3 tau1).
!> The source function is interpolated in both momenta (module interp); it is zero beyond its meshes.
!> Stored: A(c, a, ix) = S_a^M(phat, qhat; m1 m2 m3) and B(c, a', geometry) = S_a'^M(p'hat, q'hat; m2 m3 m1),
!> c = (M; m1 m2 m3), so that G = (1/2) sum_c A B.
module perm_mod
  use kinds, only: dp, pi
  use quadrature, only: gauleg
  use interp, only: stencil_size, stencil, nsmax
  use channels, only: istate, spin_space, ytable, iso_fun, iso_perm, find_channel, chset_t
  implicit none

  private
  public :: perm_setup, perm_apply, remesh, eval3d, perm_t
  !> Tables of P between two pairs of meshes and two channel sets (perm_setup).  A geometry (ip, iq, ix), target
  !> momenta and angle, has the index g = ((iq - 1)*npt + ip - 1)*nx + ix.
  type perm_t
    integer :: nps = 0, nqs = 0, npt = 0, nqt = 0, nx = 0, ns = 4   !< points of the source and target meshes, of x, of a stencil
    type(chset_t) :: src, tgt   !< channels of the source and of the target function
    real(dp), allocatable :: xw(:), a(:, :, :), b(:, :, :)   !< weights of x; A(c, a, ix); B(c, a', g)
    integer, allocatable :: ip0(:), iq0(:)   !< (g): first stencil point in |p'| and |q'|; ip0 = 0: beyond the source meshes
    real(dp), allocatable :: wps(:, :), wqs(:, :)   !< (ns, g): interpolation weights
    real(dp) :: fiso(0:1, 0:1, 2) = 0.0_dp   !< F_T(t, t'), third index T + 1/2
  end type perm_t

contains

  !> Prepares P from the source function (channels src, meshes ps, qs) to the target (channels tgt, meshes pt, qt; momenta
  !> in fm^-1).  nx: Gauss-Legendre points in x = cos(p, q); mode: interpolation of the source function (module interp).
  subroutine perm_setup(pm, src, nps, ps, nqs, qs, tgt, npt, pt, nqt, qt, nx, mode)
    type(perm_t), intent(out) :: pm
    type(chset_t), intent(in) :: src, tgt
    integer, intent(in) :: nps, nqs, npt, nqt, nx, mode
    real(dp), intent(in) :: ps(nps), qs(nqs), pt(npt), qt(nqt)
    real(dp) :: x(nx), vp(3), vq(3), vpp(3), vqp(3), st, w(nsmax)
    complex(dp), allocatable :: yp(:, :), yq(:, :), sf(:, :)
    integer :: lx, ix, ip, iq, g, c, iM, m1, m2, m3, cperm(16), ngeom, i0, t, tp, iT
    pm%src = src; pm%tgt = tgt
    pm%nps = nps; pm%nqs = nqs; pm%npt = npt
    pm%nqt = nqt; pm%nx = nx; pm%ns = stencil_size(mode)
    ngeom = npt * nqt * nx
    allocate (pm%xw(nx), pm%a(16, tgt%nss, nx), pm%b(16, src%nss, ngeom), pm%ip0(ngeom), pm%iq0(ngeom), &
              pm%wps(pm%ns, ngeom), pm%wqs(pm%ns, ngeom))
    call gauleg(nx, x, pm%xw)
    lx = max(src%lmax, src%lammax, tgt%lmax, tgt%lammax)
    ! cperm: index of (M; m2 m3 m1) for the index of (M; m1 m2 m3)
    do iM = 1, 2
      do m3 = 1, -1, -2
        do m2 = 1, -1, -2
          do m1 = 1, -1, -2
            cperm(istate(m1, m2, m3) + 8 * (iM - 1)) = istate(m2, m3, m1) + 8 * (iM - 1)
          end do
        end do
      end do
    end do
    ! the isospin factor does not depend on M_T; it is evaluated for M_T = 1/2
    do iT = 1, 2
      do t = 0, 1
        do tp = 0, 1
          pm%fiso(t, tp, iT) = iso_perm(t, 2 * iT - 1, tp, 2 * iT - 1, 1)
        end do
      end do
    end do
    ! A: target functions for phat = (sqrt(1 - x^2), 0, x), qhat = z
    allocate (yp(0:lx, -lx:lx), yq(0:lx, -lx:lx), sf(16, tgt%nss))
    do ix = 1, nx
      st = sqrt(max(0.0_dp, 1.0_dp - x(ix)**2))
      call ytable(lx, [st, 0.0_dp, x(ix)], yp)
      call ytable(lx, [0.0_dp, 0.0_dp, 1.0_dp], yq)
      call spin_space(tgt, lx, yp, yq, sf)
      pm%a(:, :, ix) = real(sf, dp)
    end do
    deallocate (yp, yq, sf)
    ! stencils and B for every geometry: a geometry is written by one thread, the work arrays are private
    !$omp parallel private(yp, yq, sf, iq, ip, ix, g, st, vp, vq, vpp, vqp, w, i0, c)
    allocate (yp(0:lx, -lx:lx), yq(0:lx, -lx:lx), sf(16, src%nss))
    !$omp do collapse(2) schedule(dynamic, 8)
    do iq = 1, nqt
      do ip = 1, npt
        do ix = 1, nx
          g = ((iq - 1) * npt + ip - 1) * nx + ix
          st = sqrt(max(0.0_dp, 1.0_dp - x(ix)**2))
          vp = pt(ip) * [st, 0.0_dp, x(ix)]; vq = [0.0_dp, 0.0_dp, qt(iq)]
          ! q' = p - q/2, p' = -p/2 - 3q/4
          vqp = vp - 0.5_dp * vq
          vpp = -0.5_dp * vp - 0.75_dp * vq
          call stencil(mode, nps, ps, sqrt(sum(vpp**2)), i0, w)
          pm%ip0(g) = i0; pm%wps(:, g) = w(1:pm%ns)
          call stencil(mode, nqs, qs, sqrt(sum(vqp**2)), i0, w)
          pm%iq0(g) = i0; pm%wqs(:, g) = w(1:pm%ns)
          ! the source function is zero beyond its meshes: perm_apply skips the geometry
          if (pm%ip0(g) == 0 .or. pm%iq0(g) == 0) then
            pm%ip0(g) = 0; pm%b(:, :, g) = 0.0_dp
            cycle
          end if
          call ytable(lx, vpp, yp)
          call ytable(lx, vqp, yq)
          call spin_space(src, lx, yp, yq, sf)
          ! stored in the order of the target components, so that the sum over the spins is sum_c A(c) B(c)
          do c = 1, 16
            pm%b(c, :, g) = real(sf(cperm(c), :), dp)
          end do
        end do
      end do
    end do
    !$omp end do
    deallocate (yp, yq, sf)
    !$omp end parallel
  end subroutine perm_setup

  !> out = P psi.  psi(nps, nqs, nch_src) on the source meshes, out(npt, nqt, nch_tgt) on the target meshes.
  subroutine perm_apply(pm, psi, out)
    type(perm_t), intent(in) :: pm
    real(dp), intent(in) :: psi(pm%nps, pm%nqs, pm%src%nch)
    real(dp), intent(out) :: out(pm%npt, pm%nqt, pm%tgt%nch)
    real(dp), allocatable :: pt(:, :, :), ot(:, :, :)
    real(dp) :: f(pm%src%nch), acc(pm%tgt%nch), cv(16, 0:1, 2), d(16, 0:1, 2), wgt
    integer :: ip, iq, ix, g, i0, j0, m, n, k, a, iT, t, ns, ncs, nct
    ncs = pm%src%nch; nct = pm%tgt%nch; ns = pm%ns
    allocate (pt(ncs, pm%nps, pm%nqs), ot(nct, pm%npt, pm%nqt))
    ! channel index first: the interpolation below treats all channels of a mesh point at once
    !$omp parallel do private(iq, ip)
    do iq = 1, pm%nqs
      do ip = 1, pm%nps
        pt(:, ip, iq) = psi(ip, iq, :)
      end do
    end do
    !$omp end parallel do
    !$omp parallel do collapse(2) schedule(dynamic, 8) private(iq, ip, ix, g, i0, j0, m, n, k, a, iT, t, f, acc, cv, d, wgt)
    do iq = 1, pm%nqt
      do ip = 1, pm%npt
        acc = 0.0_dp
        do ix = 1, pm%nx
          g = ((iq - 1) * pm%npt + ip - 1) * pm%nx + ix
          i0 = pm%ip0(g)
          if (i0 == 0) cycle
          j0 = pm%iq0(g)
          ! f: source function of all channels at (|p'|, |q'|)
          f = 0.0_dp
          do n = 1, ns
            do m = 1, ns
              wgt = pm%wps(m, g) * pm%wqs(n, g)
              f = f + wgt * pt(:, i0 + m - 1, j0 + n - 1)
            end do
          end do
          ! cv(:, t', iT): spin components of the part with pair isospin t' and T = iT - 1/2
          cv = 0.0_dp
          do k = 1, ncs
            a = pm%src%ch_ss(k); iT = (pm%src%ch_twoT(k) + 1) / 2
            cv(:, pm%src%t(a), iT) = cv(:, pm%src%t(a), iT) + pm%b(:, a, g) * f(k)
          end do
          ! recoupling in isospin space, diagonal in T:  d(t) = sum_t' F_T(t, t') cv(t')
          do iT = 1, 2
            do t = 0, 1
              d(:, t, iT) = pm%fiso(t, 0, iT) * cv(:, 0, iT) + pm%fiso(t, 1, iT) * cv(:, 1, iT)
            end do
          end do
          ! projection on the target channels and integration over x
          do k = 1, nct
            a = pm%tgt%ch_ss(k); iT = (pm%tgt%ch_twoT(k) + 1) / 2
            acc(k) = acc(k) + pm%xw(ix) * sum(pm%a(:, a, ix) * d(:, pm%tgt%t(a), iT))
          end do
        end do
        ! 2 (cyclic terms) * 8 pi^2 (rotation group) * 1/2 (average over M)
        ot(:, ip, iq) = 8.0_dp * pi**2 * acc
      end do
    end do
    !$omp end parallel do
    !$omp parallel do private(iq, ip)
    do iq = 1, pm%nqt
      do ip = 1, pm%npt
        out(ip, iq, :) = ot(:, ip, iq)
      end do
    end do
    !$omp end parallel do
    deallocate (pt, ot)
  end subroutine perm_apply

  !> Interpolation of a partial-wave function to other meshes and another channel set (channels absent in the
  !> source are set to zero).  mode: interpolation (module interp).
  subroutine remesh(src, nps, ps, nqs, qs, psi, tgt, npt, pt, nqt, qt, out, mode)
    type(chset_t), intent(in) :: src, tgt
    integer, intent(in) :: nps, nqs, npt, nqt, mode
    real(dp), intent(in) :: ps(nps), qs(nqs), pt(npt), qt(nqt), psi(nps, nqs, src%nch)
    real(dp), intent(out) :: out(npt, nqt, tgt%nch)
    integer :: ip, iq, k, ks, a, i0(npt), j0(nqt), m, n, ns
    real(dp) :: wp(nsmax, npt), wq(nsmax, nqt), s
    ns = stencil_size(mode)
    ! one stencil per target momentum; index 0: beyond the source mesh, where the function is zero
    do ip = 1, npt
      call stencil(mode, nps, ps, pt(ip), i0(ip), wp(:, ip))
    end do
    do iq = 1, nqt
      call stencil(mode, nqs, qs, qt(iq), j0(iq), wq(:, iq))
    end do
    out = 0.0_dp
    do k = 1, tgt%nch
      a = tgt%ch_ss(k)
      ks = find_channel(src, tgt%l(a), tgt%s(a), tgt%j(a), tgt%lam(a), tgt%twoI(a), tgt%ch_twoT(k))
      if (ks == 0) cycle
      do iq = 1, nqt
        if (j0(iq) == 0) cycle
        do ip = 1, npt
          if (i0(ip) == 0) cycle
          s = 0.0_dp
          do n = 1, ns
            do m = 1, ns
              s = s + wp(m, ip) * wq(n, iq) * psi(i0(ip) + m - 1, j0(iq) + n - 1, ks)
            end do
          end do
          out(ip, iq, k) = s
        end do
      end do
    end do
  end subroutine remesh

  !> All spin-isospin components of sum_alpha psi_alpha(p, q) S_a^M(phat, qhat; m1 m2 m3) I_{tT}(tau1 tau2 tau3) for
  !> single-nucleon momenta k1, k2, k3:  p = (k1 - k2)/2, q = (2 k3 - k1 - k2)/3.
  !> comp(is, it), is = istate(m1, m2, m3), it = istate(tau1, tau2, tau3); zero if |p| or |q| lies beyond the mesh.
  !> twoM, twoMT: twice the projections of J and T; mode: interpolation (module interp).
  subroutine eval3d(set, np, p, nq, q, psi, k1, k2, k3, twoM, twoMT, comp, mode)
    type(chset_t), intent(in) :: set
    integer, intent(in) :: np, nq, twoM, twoMT, mode
    real(dp), intent(in) :: p(np), q(nq), psi(np, nq, set%nch), k1(3), k2(3), k3(3)
    complex(dp), intent(out) :: comp(8, 8)
    real(dp) :: vp(3), vq(3), wp(nsmax), wq(nsmax), val, fi
    complex(dp), allocatable :: yp(:, :), yq(:, :), sf(:, :)
    integer :: lx, i0, j0, k, a, m, n, ns, t1, t2, t3, it, iM
    comp = (0.0_dp, 0.0_dp)
    vp = 0.5_dp * (k1 - k2); vq = (2.0_dp * k3 - k1 - k2) / 3.0_dp
    ns = stencil_size(mode)
    call stencil(mode, np, p, sqrt(sum(vp**2)), i0, wp)
    call stencil(mode, nq, q, sqrt(sum(vq**2)), j0, wq)
    if (i0 == 0 .or. j0 == 0) return
    lx = max(set%lmax, set%lammax)
    allocate (yp(0:lx, -lx:lx), yq(0:lx, -lx:lx), sf(16, set%nss))
    call ytable(lx, vp, yp); call ytable(lx, vq, yq)
    call spin_space(set, lx, yp, yq, sf)
    ! M = +1/2: components 1 ... 8 of the spin-space functions, M = -1/2: 9 ... 16
    iM = (3 - twoM) / 2
    do k = 1, set%nch
      a = set%ch_ss(k)
      val = 0.0_dp
      do n = 1, ns
        do m = 1, ns
          val = val + wp(m) * wq(n) * psi(i0 + m - 1, j0 + n - 1, k)
        end do
      end do
      do t3 = 1, -1, -2
        do t2 = 1, -1, -2
          do t1 = 1, -1, -2
            fi = iso_fun(set%t(a), set%ch_twoT(k), twoMT, t1, t2, t3)
            if (fi == 0.0_dp) cycle
            it = istate(t1, t2, t3)
            comp(:, it) = comp(:, it) + val * fi * sf(1 + 8 * (iM - 1):8 * iM, a)
          end do
        end do
      end do
    end do
    deallocate (yp, yq, sf)
  end subroutine eval3d
end module perm_mod
