!> Faddeev equation for the three-nucleon bound state,
!>   psi = G0 t P psi + (1 + G0 t) G0 V^(3) (1 + P) psi,
!> on the meshes p (= mesh of the NN potential) and q, in the channels fset.
!>
!>   G0(p, q)   = 1 / (E - (hbar^2/m) (p^2 + 3 q^2 / 4))
!>   t          = V + V G0 t at the pair energy E - (3/4)(hbar^2/m) q^2, for every pair block and for the np pair
!>                and the pp (nn) pair separately; stored with the weights w p'^2 of the second momentum
!>   <(t 1/2) T' | t | (t 1/2) T> = sum_mt <1 mt 1/2 M_T - mt|T' M_T> <1 mt 1/2 M_T - mt|T M_T> t^(mt)
!>   P          : module perm_mod (source and target on the solver meshes)
!> The eigenvalue eta(E) of the kernel is found by Arnoldi iteration; the bound state has eta(E) = 1.
!>
!> State: one problem per run.  Meshes, channels, permutation operators and t-matrices are module variables that only
!> the routines of this module write (protected).  Order of the set-up: fad_channels, (pot_setup,) fad_init,
!> fad_perm, optionally fad_tnf_channels; then tmatrix(E) before kernel or arnoldi at that energy.
module faddeev
  use kinds, only: dp
  use lapack_interfaces, only: dgemv, dgesv, dgeev
  use channels, only: build_chset, iso_cmt, find_channel, chset_t, nblk, bj, bs, bt, bnc
  use potential, only: hb2m, vnn, vcoul, coulomb_on
  use perm_mod, only: perm_setup, perm_apply, perm_t
  use tnf_mod, only: tnf_init, tnf_apply
  implicit none

  private
  public :: papply, fad_channels, fad_init, fad_perm, fad_tnf_channels, tmatrix, vnn_apply, tnf_wave, kernel, dotw, &
            arnoldi, np, nq, twoMT, p, wp, q, wq, wpq, g0, fset, tset, pff, use_tnf, tnf_same, nkernel
  integer, protected :: np = 0, nq = 0, twoMT = -1   !< points of the p and q meshes; 2 M_T
  real(dp), allocatable, protected :: p(:), wp(:), q(:), wq(:), wpq(:, :), g0(:, :)   !< fm^-1; wpq = w_p p^2 w_q q^2; g0: 1/MeV
  type(chset_t), protected :: fset, tset      !< Faddeev channels; channels of (1 + P) psi handed to the 3N force
  type(perm_t), protected :: pff              !< P between the Faddeev channels
  type(perm_t) :: pft                         !< P from the Faddeev channels to the channels of the 3N force
  logical, protected :: use_tnf = .false., tnf_same = .true.   !< three-nucleon force switched on; tset is fset
  integer, allocatable :: f2t(:)   !< (fset%nch): channel of tset for a channel of fset, if not tnf_same
  !> t-matrix of a pair block, multiplied with the weight w p'^2 of the second momentum (MeV).
  type tblk_t
    real(dp), allocatable :: t(:, :, :, :)    !< (n, n, nq, imt), n = nc*np; imt = 1: np, 2: pp or nn
  end type tblk_t
  type(tblk_t), allocatable :: tm(:)   !< (nblk), allocated for the blocks with j <= largest j of fset
  real(dp) :: cmt(2, 2, 0:1) = 0.0_dp         !< cmt(iT, imt, t) = <t mt 1/2 M_T - mt|T M_T>, T = iT - 1/2
  integer, protected :: nkernel = 0           !< number of kernel applications so far
  logical :: smooth = .true.                  !< interpolate (E - H0) psi instead of psi in the permutation operator

contains

  !> out = P psi. Because H0 is invariant under permutations, P psi = G0 P (E - H0) psi; with smooth (fad_init) the
  !> smoother function (E - H0) psi is interpolated. g0s, g0t: G0 on the source and target meshes.
  subroutine papply(pm, psi, out, g0s, g0t)
    type(perm_t), intent(in) :: pm
    real(dp), intent(in) :: psi(pm%nps, pm%nqs, pm%src%nch), g0s(pm%nps, pm%nqs), g0t(pm%npt, pm%nqt)
    real(dp), intent(out) :: out(pm%npt, pm%nqt, pm%tgt%nch)
    real(dp), allocatable :: f(:, :, :)
    integer :: k
    if (.not. smooth) then
      call perm_apply(pm, psi, out)
      return
    end if
    allocate (f(pm%nps, pm%nqs, pm%src%nch))
    do k = 1, pm%src%nch
      f(:, :, k) = psi(:, :, k) / g0s
    end do
    call perm_apply(pm, f, out)
    do k = 1, pm%tgt%nch
      out(:, :, k) = g0t * out(:, :, k)
    end do
    deallocate (f)
  end subroutine papply

  !> Faddeev channels (after setup_blocks of module channels).
  subroutine fad_channels(j12max, l12max, lammax, lsummax, t32)
    integer, intent(in) :: j12max, l12max, lammax, lsummax
    logical, intent(in) :: t32
    call build_chset(fset, j12max, l12max, lammax, lsummax, t32)
  end subroutine fad_channels

  !> Meshes of the solver (p = mesh of the NN potential) and storage of the t-matrices.
  !> smooth_interp: interpolate (E - H0) psi instead of psi in the permutation operator.
  subroutine fad_init(np_in, p_in, wp_in, nq_in, q_in, wq_in, twoMT_in, smooth_interp)
    integer, intent(in) :: np_in, nq_in, twoMT_in
    real(dp), intent(in) :: p_in(np_in), wp_in(np_in), q_in(nq_in), wq_in(nq_in)
    logical, intent(in) :: smooth_interp
    integer :: ip, iq, ib, iT, imt, t
    np = np_in; nq = nq_in; twoMT = twoMT_in; smooth = smooth_interp
    if (allocated(p)) deallocate (p, wp, q, wq, wpq, g0)
    allocate (p(np), wp(np), q(nq), wq(nq), wpq(np, nq), g0(np, nq))
    p = p_in; wp = wp_in; q = q_in; wq = wq_in
    do iq = 1, nq
      do ip = 1, np
        wpq(ip, iq) = wp(ip) * p(ip)**2 * wq(iq) * q(iq)**2
      end do
    end do
    if (allocated(tm)) deallocate (tm)
    allocate (tm(nblk))
    do ib = 1, nblk
      if (bj(ib) > maxval(fset%j)) cycle
      allocate (tm(ib)%t(bnc(ib) * np, bnc(ib) * np, nq, 1 + bt(ib)))
    end do
    do t = 0, 1
      do imt = 1, 2
        do iT = 1, 2
          cmt(iT, imt, t) = iso_cmt(t, 2 * iT - 1, twoMT, imt)
        end do
      end do
    end do
  end subroutine fad_init

  !> Permutation operator between the Faddeev channels on the solver meshes: nx angular points, interpolation mode.
  subroutine fad_perm(nx, mode)
    integer, intent(in) :: nx, mode
    call perm_setup(pff, fset, np, p, nq, q, fset, np, p, nq, q, nx, mode)
  end subroutine fad_perm

  !> Switches the three-nucleon force on and sets the channels of (1 + P) psi handed to it: the Faddeev channels
  !> (tnf_jmax < 0) or the channels with j12 <= tnf_jmax, lam <= tnf_lammax, l + lam <= tnf_lsummax.
  subroutine fad_tnf_channels(tnf_jmax, tnf_lammax, tnf_lsummax, t32, nx, mode)
    integer, intent(in) :: tnf_jmax, tnf_lammax, tnf_lsummax, nx, mode
    logical, intent(in) :: t32
    integer :: k, a
    use_tnf = .true.
    tnf_same = tnf_jmax < 0
    if (tnf_same) then
      tset = fset
    else
      call build_chset(tset, tnf_jmax, 99, tnf_lammax, tnf_lsummax, t32)
      if (allocated(f2t)) deallocate (f2t)
      allocate (f2t(fset%nch))
      do k = 1, fset%nch
        a = fset%ch_ss(k)
        f2t(k) = find_channel(tset, fset%l(a), fset%s(a), fset%j(a), fset%lam(a), fset%twoI(a), fset%ch_twoT(k))
        if (f2t(k) == 0) error stop 'the channels of the 3N force input must contain the Faddeev channels'
      end do
      call perm_setup(pft, fset, np, p, nq, q, tset, np, p, nq, q, nx, mode)
    end if
  end subroutine fad_tnf_channels

  !> Free propagator g0 and two-body t-matrices tm for the three-body energy e (MeV).  The poles of the t-matrix are not
  !> treated: e must be negative and below the energies of the two-body bound states.
  subroutine tmatrix(e)
    real(dp), intent(in) :: e
    integer :: ib, iq, imt, n, k, info, ip
    real(dp), allocatable :: a(:, :), b(:, :)
    integer, allocatable :: ipiv(:)
    real(dp) :: eq, gk
    do iq = 1, nq
      g0(:, iq) = 1.0_dp / (e - hb2m * (p**2 + 0.75_dp * q(iq)**2))
    end do
    do ib = 1, nblk
      if (.not. allocated(tm(ib)%t)) cycle
      n = bnc(ib) * np
      !$omp parallel private(a, b, ipiv, imt, iq, eq, k, ip, gk, info)
      allocate (a(n, n), b(n, n), ipiv(n))
      !$omp do collapse(2) schedule(dynamic)
      do imt = 1, 1 + bt(ib)
        do iq = 1, nq
          eq = e - 0.75_dp * hb2m * q(iq)**2
          ! Lippmann-Schwinger equation (1 - V G0) t = V for all columns: a = 1 - V G0 with the weight w p'^2; b contains V and,
          ! after dgesv, t.  The point Coulomb force belongs to the pp pair only
          do k = 1, n
            ip = mod(k - 1, np) + 1
            gk = wp(ip) * p(ip)**2 / (eq - hb2m * p(ip)**2)
            b(:, k) = vnn(1:n, k, imt, ib)
            if (imt == 2 .and. coulomb_on) b(:, k) = b(:, k) + vcoul(1:n, k, ib)
            a(:, k) = -b(:, k) * gk
            a(k, k) = a(k, k) + 1.0_dp
          end do
          call dgesv(n, n, a, n, ipiv, b, n, info)
          if (info /= 0) error stop 'tmatrix: dgesv failed'
          do k = 1, n
            ip = mod(k - 1, np) + 1
            tm(ib)%t(:, k, iq, imt) = b(:, k) * wp(ip) * p(ip)**2
          end do
        end do
      end do
      !$omp end do
      deallocate (a, b, ipiv)
      !$omp end parallel
    end do
  end subroutine tmatrix

  !> out = G0 t chi, separately for every q and every group of channels (pair block, lam, I):
  !>   (t chi)_T' = sum_mt <t mt 1/2 m3|T' M_T> t^(mt) sum_T <t mt 1/2 m3|T M_T> chi_T
  subroutine apply_g0t(chi, out)
    real(dp), intent(in) :: chi(np, nq, fset%nch)
    real(dp), intent(out) :: out(np, nq, fset%nch)
    integer :: iq, g, ib, nc, t, n, imt, ic, iT, k
    real(dp) :: u(2 * np), v(2 * np)
    out = 0.0_dp
    !$omp parallel do schedule(dynamic) private(iq, g, ib, nc, t, n, imt, ic, iT, k, u, v)
    do iq = 1, nq
      do g = 1, fset%ngrp
        ib = fset%gblk(g); nc = bnc(ib); t = bt(ib); n = nc * np
        do imt = 1, 1 + t
          ! u: part of chi with the pair in the charge state imt, both partial waves of a coupled block
          u = 0.0_dp
          do ic = 1, nc
            do iT = 1, 2
              k = fset%gch(ic, iT, g)
              if (k == 0) cycle
              u((ic - 1) * np + 1:ic * np) = u((ic - 1) * np + 1:ic * np) + cmt(iT, imt, t) * chi(:, iq, k)
            end do
          end do
          call dgemv('N', n, n, 1.0_dp, tm(ib)%t(1, 1, iq, imt), n, u, 1, 0.0_dp, v, 1)
          do ic = 1, nc
            do iT = 1, 2
              k = fset%gch(ic, iT, g)
              if (k == 0) cycle
              out(:, iq, k) = out(:, iq, k) + cmt(iT, imt, t) * g0(:, iq) * v((ic - 1) * np + 1:ic * np)
            end do
          end do
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine apply_g0t

  !> out = V_12 psi for a function on the solver meshes in the channels of set.
  !> mode = 1: strong potential, mode = 2: Coulomb potential of the pp pair,
  !> mode = 3: strong 1S0 potential of the pp (nn) pair only.  The isospin sums are those of apply_g0t.
  subroutine vnn_apply(set, psi, out, mode)
    type(chset_t), intent(in) :: set
    real(dp), intent(in) :: psi(np, nq, set%nch)
    real(dp), intent(out) :: out(np, nq, set%nch)
    integer, intent(in) :: mode
    integer :: iq, g, ib, nc, t, n, imt, ic, iT, k
    real(dp) :: u(2 * np), v(2 * np)
    out = 0.0_dp
    if (mode == 2 .and. .not. coulomb_on) return
    !$omp parallel do schedule(dynamic) private(iq, g, ib, nc, t, n, imt, ic, iT, k, u, v)
    do iq = 1, nq
      do g = 1, set%ngrp
        ib = set%gblk(g); nc = bnc(ib); t = bt(ib); n = nc * np
        if (mode == 3 .and. (bj(ib) /= 0 .or. bs(ib) /= 0)) cycle
        do imt = 1, 1 + t
          ! modes 2 and 3 concern the pp or nn pair only
          if (mode >= 2 .and. imt == 1) cycle
          u = 0.0_dp
          do ic = 1, nc
            do iT = 1, 2
              k = set%gch(ic, iT, g)
              if (k == 0) cycle
              ! here the weight w p'^2 is not contained in the matrix
              u((ic - 1) * np + 1:ic * np) = u((ic - 1) * np + 1:ic * np) + cmt(iT, imt, t) * wp * p**2 * psi(:, iq, k)
            end do
          end do
          if (mode /= 2) then
            call dgemv('N', n, n, 1.0_dp, vnn(1, 1, imt, ib), 2 * np, u, 1, 0.0_dp, v, 1)
          else
            call dgemv('N', n, n, 1.0_dp, vcoul(1, 1, ib), 2 * np, u, 1, 0.0_dp, v, 1)
          end if
          do ic = 1, nc
            do iT = 1, 2
              k = set%gch(ic, iT, g)
              if (k == 0) cycle
              out(:, iq, k) = out(:, iq, k) + cmt(iT, imt, t) * v((ic - 1) * np + 1:ic * np)
            end do
          end do
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine vnn_apply

  !> (1 + P) psi in the channels handed to the three-nucleon force; chi = P psi in the Faddeev channels.
  subroutine tnf_wave(psi, chi, big)
    real(dp), intent(in) :: psi(np, nq, fset%nch), chi(np, nq, fset%nch)
    real(dp), intent(out) :: big(np, nq, tset%nch)
    integer :: k
    if (tnf_same) then
      big = psi + chi
    else
      call papply(pft, psi, big, g0, g0)
      do k = 1, fset%nch
        big(:, :, f2t(k)) = big(:, :, f2t(k)) + psi(:, :, k)
      end do
    end if
  end subroutine tnf_wave

  !> out = K(E) psi = G0 t (P psi + G0 V3 Psi) + G0 V3 Psi,  Psi = (1 + P) psi.
  subroutine kernel(psi, out)
    real(dp), intent(in) :: psi(np, nq, fset%nch)
    real(dp), intent(out) :: out(np, nq, fset%nch)
    real(dp), allocatable :: chi(:, :, :), big(:, :, :), phi(:, :, :)
    integer :: k
    allocate (chi(np, nq, fset%nch))
    call papply(pff, psi, chi, g0, g0)
    if (use_tnf) then
      allocate (big(np, nq, tset%nch), phi(np, nq, fset%nch))
      call tnf_wave(psi, chi, big)
      call tnf_apply(big, phi)
      do k = 1, fset%nch
        phi(:, :, k) = g0 * phi(:, :, k)
      end do
      chi = chi + phi
      call apply_g0t(chi, out)
      out = out + phi
    else
      call apply_g0t(chi, out)
    end if
    nkernel = nkernel + 1
  end subroutine kernel

  !> Scalar product of two amplitudes in the channels fset with the weights wpq of the momentum meshes.
  real(dp) function dotw(a, b) result(s)
    real(dp), intent(in) :: a(np, nq, fset%nch), b(np, nq, fset%nch)
    integer :: k
    s = 0.0_dp
    do k = 1, fset%nch
      s = s + sum(wpq * a(:, :, k) * b(:, :, k))
    end do
  end function dotw

  !> Largest real eigenvalue eta of the kernel and its eigenvector by Arnoldi iteration.
  !> psi: start vector on input, eigenvector (norm 1 with dotw) on output.  niter: steps done, one kernel application
  !> each; resid = |K psi - eta psi|.  The iteration ends when eta changes by less than tol and resid < 100 tol, when the
  !> Krylov space is closed (its eigenvalues are exact then), or after kmax steps.  converged: a real eigenvalue with
  !> resid < 100 tol was found.  If all eigenvalues of the last Krylov space are complex, eta is their largest real part
  !> and psi the real part of the eigenvector; this counts as not converged.
  subroutine arnoldi(psi, eta, kmax, tol, niter, resid, converged)
    real(dp), intent(inout) :: psi(np, nq, fset%nch)
    real(dp), intent(out) :: eta, resid
    integer, intent(in) :: kmax
    real(dp), intent(in) :: tol
    integer, intent(out) :: niter
    logical, intent(out) :: converged
    real(dp), allocatable :: v(:, :, :, :), w(:, :, :), h(:, :), hc(:, :), wr(:), wi(:), vr(:, :), work(:), r(:)
    real(dp) :: hij, eta_old, nrm, vl(1, 1)
    integer :: k, i, info, ibest, pass
    logical :: closed
    allocate (v(np, nq, fset%nch, kmax + 1), w(np, nq, fset%nch), h(kmax + 1, kmax), hc(kmax, kmax), &
              wr(kmax), wi(kmax), vr(kmax, kmax), work(8 * kmax))
    ! v: orthonormal basis of the Krylov space, h: kernel in this basis (upper Hessenberg matrix)
    h = 0.0_dp
    nrm = sqrt(dotw(psi, psi))
    v(:, :, :, 1) = psi / nrm
    eta_old = 0.0_dp; eta = 0.0_dp; resid = 1.0_dp; niter = 0
    ibest = 0; converged = .false.
    do k = 1, kmax
      call kernel(v(:, :, :, k), w)
      nrm = sqrt(dotw(w, w))
      ! Gram-Schmidt orthogonalisation, repeated once against rounding errors
      do pass = 1, 2
        do i = 1, k
          hij = dotw(v(:, :, :, i), w)
          h(i, k) = h(i, k) + hij
          w = w - hij * v(:, :, :, i)
        end do
      end do
      h(k + 1, k) = sqrt(dotw(w, w))
      ! closed: only rounding errors are left of K v_k outside the space, which has no further vector
      closed = h(k + 1, k) <= 100.0_dp * epsilon(1.0_dp) * nrm
      if (.not. closed) v(:, :, :, k + 1) = w / h(k + 1, k)
      hc(1:k, 1:k) = h(1:k, 1:k)
      call dgeev('N', 'V', k, hc, kmax, wr, wi, vl, 1, vr, kmax, work, size(work), info)
      if (info /= 0) error stop 'arnoldi: dgeev failed'
      ! largest eigenvalue among the real ones; the kernel is not symmetric
      ibest = 0
      do i = 1, k
        if (abs(wi(i)) > 1.0e-10_dp * max(1.0_dp, abs(wr(i)))) cycle
        if (ibest == 0) then
          ibest = i
        else if (wr(i) > wr(ibest)) then
          ibest = i
        end if
      end do
      niter = k
      if (ibest == 0) then
        if (k < kmax .and. .not. closed) cycle
        ! no real eigenvalue and no further step: the first one of the pair with the largest real part; dgeev stores the
        ! real part of its eigenvector in this column.  The residual is that of the real part
        ibest = maxloc(wr(1:k), dim=1)
        eta = wr(ibest)
        r = matmul(h(1:k + 1, 1:k), vr(1:k, ibest))
        r(1:k) = r(1:k) - eta * vr(1:k, ibest)
        resid = norm2(r) / norm2(vr(1:k, ibest))
        converged = .false.
        exit
      end if
      eta = wr(ibest)
      ! residual norm from the last row of h, without another application of the kernel
      resid = abs(h(k + 1, k) * vr(k, ibest)) / sqrt(sum(vr(1:k, ibest)**2))
      converged = resid < 100.0_dp * tol
      if (k >= 3 .and. abs(eta - eta_old) < tol .and. resid < 100.0_dp * tol) exit
      if (closed) exit
      eta_old = eta
    end do
    ! eigenvector in the momentum representation
    k = niter
    psi = 0.0_dp
    do i = 1, k
      psi = psi + vr(i, ibest) * v(:, :, :, i)
    end do
    psi = psi / sqrt(dotw(psi, psi))
    deallocate (v, w, h, hc, wr, wi, vr, work)
  end subroutine arnoldi
end module faddeev
