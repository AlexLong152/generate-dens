!> Dilation of the oscillator basis: the states of one oscillator energy expanded in those of another.  Both Jacobi
!> momenta of a3basis scale with b, so for the target omega_t and the source omega_s, with rho = beta_s / beta_t =
!> sqrt(omega_t / omega_s),
!>   <n_s l; omega_s | n_t l; omega_t> = rho^(3/2) int x^2 R_{n_t l}(x) R_{n_s l}(rho x) dx             (dil_radial)
!>   <g_s; omega_s | g_t; omega_t> = O^l1(n1_t, n1_s) O^l2(n2_t, n2_s)  for jj states with equal l1 s j1 t l2 I (dil_jj)
!> The antisymmetric states are combinations (B of a3basis) of jj states of one N that do not depend on omega, and a
!> dilation commutes with the permutations of the nucleons, so <a_s|a_t> = B_s^T X B_t.  A target state expanded in the
!> source states with N <= N_s stays antisymmetric (the set N <= N_s is closed under permutations); what it loses is
!> the part with N > N_s.
module dilation
  use kinds, only: dp
  use fastla, only: symeig
  use ho_lib, only: tri
  use pairme, only: pair_isospin
  use a3basis, only: chan
  implicit none
  private
  public :: dil_radial, dil_jj, jj_labels
contains

  !> rad(n_t, n_s, l) = rho^(3/2) int x^2 R_{n_t l}(x) R_{n_s l}(rho x) dx for n_t <= ntm, n_s <= nsm, l <= lmax.  With
  !> y = (1 + rho^2) x^2 / 2 the integrand is y^(l+1/2) exp(-y) times a polynomial of degree n_t + n_s in y, so
  !> generalised Gauss-Laguerre quadrature (points and weights from the Jacobi matrix) is exact:
  !>   rad = (rho / c)^(l+3/2) sum_k w_k p_{n_t}(y_k / c) p_{n_s}(rho^2 y_k / c),  c = (1 + rho^2) / 2,
  !> p_n = sqrt(n! Gamma(l+3/2) / Gamma(n+l+3/2)) L_n^(l+1/2), weights w_k summing to 1.
  subroutine dil_radial(ntm, nsm, lmax, rho, rad)
    integer, intent(in) :: ntm, nsm, lmax
    real(dp), intent(in) :: rho
    real(dp), intent(out) :: rad(0:ntm, 0:nsm, 0:lmax)
    real(dp), allocatable :: jm(:, :), y(:), w(:), pt(:, :), ps(:, :)
    real(dp) :: al, c
    integer :: np, k, l
    np = (ntm + nsm) / 2 + 2; c = 0.5_dp * (1.0_dp + rho * rho)
    allocate (jm(np, np), y(np), w(np), pt(np, 0:ntm), ps(np, 0:nsm))
    do l = 0, lmax
      al = l + 0.5_dp
      ! points y: eigenvalues of the Jacobi matrix of the polynomials L_n^(l+1/2); weights: squares of the first
      ! components of its eigenvectors.  np points are exact up to the degree 2 np - 1 > ntm + nsm
      jm = 0.0_dp
      do k = 1, np
        jm(k, k) = 2 * k - 1 + al
        if (k < np) then
          jm(k, k + 1) = sqrt(k * (k + al)); jm(k + 1, k) = jm(k, k + 1)
        end if
      end do
      call symeig(jm, y)
      w = jm(1, :)**2
      call lagp(ntm, al, y / c, pt); call lagp(nsm, al, rho * rho * y / c, ps)
      do k = 1, np
        pt(k, :) = pt(k, :) * w(k)
      end do
      rad(:, :, l) = (rho / c)**(l + 1.5_dp) * matmul(transpose(pt), ps)
    end do
  end subroutine dil_radial

  !> p(k, n) = sqrt(n! Gamma(al+1) / Gamma(n+al+1)) L_n^al(z_k), n = 0 .. nm (the recurrence of ho_radial)
  subroutine lagp(nm, al, z, p)
    integer, intent(in) :: nm
    real(dp), intent(in) :: al, z(:)
    real(dp), intent(out) :: p(size(z), 0:nm)
    integer :: n
    p(:, 0) = 1.0_dp
    if (nm >= 1) p(:, 1) = (1.0_dp + al - z) / sqrt(al + 1.0_dp)
    do n = 1, nm - 1
      p(:, n + 1) = ((2 * n + 1 + al - z) * p(:, n) - sqrt(n * (n + al)) * p(:, n - 1)) / sqrt((n + 1) * (n + al + 1.0_dp))
    end do
  end subroutine lagp

  !> jj states |(n1 (l1 s) j1 t), (n2 (l2 1/2) I); J> of three nucleons with isospin T (twoT), parity par and
  !> 2 n1 + l1 + 2 n2 + l2 <= nmax, l1 + l2 <= l12 (in the order of a3_chan); lab(:, 1:8) = n1 l1 s j1 t n2 l2 twoI.
  subroutine jj_labels(twoJ, par, twoT, nmax, l12, lab)
    integer, intent(in) :: twoJ, par, twoT, nmax, l12
    integer, allocatable, intent(out) :: lab(:, :)
    integer :: pass, k, l1, s, t, j1, l2, twoI, n1, n2
    ! pass 1 counts the states, pass 2 writes them; t follows from l1 + s + t odd
    do pass = 1, 2
      k = 0
      do l1 = 0, min(nmax, l12)
        do s = 0, 1
          t = pair_isospin(l1, s)
          if (.not. tri(2 * t, 1, twoT)) cycle
          do j1 = abs(l1 - s), l1 + s
            do l2 = mod(l1 + par, 2), min(nmax, l12) - l1, 2
              do twoI = abs(2 * l2 - 1), 2 * l2 + 1, 2
                if (.not. tri(2 * j1, twoI, twoJ)) cycle
                do n1 = 0, (nmax - l1 - l2) / 2
                  do n2 = 0, (nmax - l1 - l2) / 2 - n1
                    k = k + 1
                    if (pass == 2) lab(k, :) = [n1, l1, s, j1, t, n2, l2, twoI]
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      if (pass == 1) allocate (lab(k, 8))
    end do
  end subroutine jj_labels

  !> cs(g_s, :) = sum_{g_t} <g_s; omega_s | g_t; omega_t> ct(g_t, :): coefficients of target states given in the jj
  !> states of the channel cht (N <= cht%nmax) expanded in the source jj states lab(:, 1:8) (n1 l1 s j1 t n2 l2 twoI);
  !> rad: dil_radial with ntm >= cht%nmax / 2 and n_s, l covering lab.
  subroutine dil_jj(cht, ct, lab, rad, cs)
    type(chan), intent(in) :: cht
    real(dp), intent(in) :: ct(:, :), rad(0:, 0:, 0:)
    integer, intent(in) :: lab(:, :)
    real(dp), intent(out) :: cs(:, :)
    integer :: g, gt, n1, n2, l1, l2, nl
    ! a dilation keeps all angular momenta, spins and isospins: only the n1, n2 of the target states are summed over
    !$omp parallel do private(g, gt, n1, n2, l1, l2, nl) schedule(dynamic, 64)
    do g = 1, size(lab, 1)
      cs(g, :) = 0.0_dp
      l1 = lab(g, 2); l2 = lab(g, 7); nl = cht%nmax - l1 - l2
      if (nl < 0) cycle
      do n1 = 0, nl / 2
        do n2 = 0, nl / 2 - n1
          ! the arguments of idx: n1, l1, s, j1 - l1, n2, l2, and 1 or 2 for I = l2 - 1/2 or l2 + 1/2
          gt = cht%idx(n1, l1, lab(g, 3), lab(g, 4) - l1, n2, l2, (lab(g, 8) - 2 * l2 + 3) / 2)
          if (gt == 0) cycle
          cs(g, :) = cs(g, :) + rad(n1, lab(g, 1), l1) * rad(n2, lab(g, 6), l2) * ct(gt, :)
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine dil_jj
end module dilation
