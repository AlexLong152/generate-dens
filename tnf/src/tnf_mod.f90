!> Chiral N2LO three-nucleon force with semilocal momentum-space regularisation, Eq. (1) of arXiv:2012.12396,
!> applied to a three-nucleon wave function in the partial-wave basis of SPEC.md Sec. 2.
!>
!> V_123 = V^(1) + V^(2) + V^(3). This module applies V^(3), the part symmetric under the exchange of
!> nucleons 1 and 2:
!>   two-pion exchange with nucleon 3 as the middle nucleon (terms c1, c3, c4),
!>   one-pion-exchange-contact term with the pion attached to nucleon 3 (term cD),
!>   contact term with the isospin operator tau_1.tau_2 (term cE).
!>
!> Method.
!>   c1, c3, c4: local in the momentum transfers q_1, q_2, hence local in the Jacobi coordinates
!>     r = r_1 - r_2 and R = r_3 - (r_1 + r_2)/2. The wave function is transformed to (r, R) (Fourier-Bessel),
!>     multiplied with the matrix V_{alpha alpha'}(r, R) (one angular integration over x = cos(r, R) with
!>     explicit spin matrices, done on the fly) and transformed back.
!>   cD: separable in the pair momentum, local in the spectator coordinate; evaluated in momentum space.
!>   cE: separable in both momenta.
!>
!> Units: momenta fm^-1, energies MeV; <p q alpha|V|p' q' alpha'> in MeV fm^6.
!>
!> Constants and numerical settings: type tnf_options, optional argument of tnf_init (the module has no public
!> variable that can be written from outside).  The total angular momentum is J = options%twoJ/2 (default 1/2, the
!> three-nucleon bound state of ../../faddeev; ../../hobasis/src/a3_tnf.f90 sets it for every channel).  The sum runs
!> over M = 1/2 ... J with the reflection relation between M and -M (all M with options%checkmode).  The
!> coordinate-space tables are public and read-only.
module tnf_mod
  use kinds, only: dp, pi, hbarc, ci
  use quadrature, only: gauleg, spline_setup
  use angmom, only: angmom_init, cg, ylm
  implicit none
  private

  public :: tnf_init, tnf_apply, tnf_apply_terms, tnf_expect, tnf_free
  public :: tnf_radial, tnf_me_column, tnf_coord_matrix, tnf_info
  public :: sphbes, spinang, tnf_constants

  !> Options of tnf_init (argument options); the defaults are the values of the production runs.
  type, public :: tnf_options
    ! ---- physical parameters (MeV; hbarc in MeV fm)
    real(dp) :: gA = 1.29_dp, Fpi = 92.4_dp, Mpi = 138.03_dp, LamChi = 700.0_dp   !< g_A, F_pi, M_pi, Lambda_chi
    real(dp) :: hbarc = hbarc
    ! ---- numerical parameters
    integer :: nx = 48                 !< Gauss-Legendre points in x = cos(r,R) (two-pion exchange)
    integer :: nxD = 200               !< Gauss-Legendre points in the angle of the cD kernel
    integer :: interp = 0              !< Psi between its mesh points: 0 quadrature of the mesh, 1 cubic
                                       !< splines, 2 local polynomials of degree ideg
    integer :: ideg = 7                !< degree of the polynomials for interp = 2
    logical :: checkmode = .false.     !< .true.: sum over all M, no selection rule imposed by hand
    integer :: nrpan = 4, nspan = 4    !< number of panels of the coordinate meshes in r and R (at most 12)
    ! panel edges in fm (redge for r, sedge for R) and Gauss-Legendre points per panel (nrpts, nspts)
    real(dp) :: redge(0:12) = [0.0_dp, 3.0_dp, 6.0_dp, 12.0_dp, 20.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
      0.0_dp, 0.0_dp, 0.0_dp]
    integer :: nrpts(12) = [48, 40, 48, 32, 0, 0, 0, 0, 0, 0, 0, 0]
    real(dp) :: sedge(0:12) = [0.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, 14.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
      0.0_dp, 0.0_dp, 0.0_dp]
    integer :: nspts(12) = [36, 32, 44, 28, 0, 0, 0, 0, 0, 0, 0, 0]
    logical :: verbose = .false.       !< tnf_init prints tnf_info on unit 6
    logical :: unreg = .false.         !< for tests only: tnf_radial returns the unregularised functions (x > 0)
    integer :: twoJ = 1                !< twice the total angular momentum
  end type tnf_options
  type(tnf_options) :: opt             !< the options in force: those of the last tnf_init

  integer :: twoJ = 1   !< twice the total angular momentum in force
  public :: tnf_nr, tnf_ns, tnf_rg, tnf_sg, Tp, Tq, Bp, Bq, phi_ph, pho_ph
  integer, parameter :: mxcls = 4, nser = 26   !< largest number of isospin classes (t, T); order of the series of U(x)

  ! ---- state
  logical :: ready = .false.   !< the tables of tnf_init exist
  ! Lambda, M_pi, F_pi, Lambda_chi in fm^-1, g_A, constant C of the subtraction, hbarc in MeV fm
  real(dp) :: lam = 0.0_dp, mpi = 0.0_dp, fpi = 0.0_dp, lchi = 0.0_dp, gA = 0.0_dp, Csub = 0.0_dp, hc = 0.0_dp
  real(dp) :: cpl(5) = 0.0_dp                    !< strengths of the c1, c3, c4, cD, cE terms, see tnf_init
  real(dp) :: cser(0:nser) = 0.0_dp   !< U(x) = sum_n cser(n) (Lam x)^(2n)
  integer :: np_s = 0, nq_s = 0, nci = 0, nco = 0, nM = 1   !< mesh points p, q; input, output channels; values of M
  real(dp), allocatable :: pm(:), wpm(:), qm(:), wqm(:)   !< meshes of the wave function with bare weights, fm^-1
  integer, allocatable :: chi(:, :), cho(:, :)   !< input, output channels (7, nch): l s j t lam twoI twoT
  integer, allocatable :: clsi(:), clso(:)   !< isospin class of the input and output channels
  real(dp), allocatable, protected :: phi_ph(:), pho_ph(:)   !< phases i^(l+lam) and (-i)^(l+lam), see tnf_init
  integer :: ncls = 0, cls_t(mxcls) = 0, cls_tt(mxcls) = 0   !< isospin classes: number, t and 2T
  ! isospin matrix elements (output class, input class) of tau_1.tau_2, -i tau_1 x tau_2 . tau_3, tau_1.tau_3, tau_2.tau_3
  real(dp) :: iso12(mxcls, mxcls) = 0.0_dp, iso123(mxcls, mxcls) = 0.0_dp
  real(dp) :: iso13(mxcls, mxcls) = 0.0_dp, iso23(mxcls, mxcls) = 0.0_dp
  integer :: nr = 0, ns = 0, nx = 0   !< points of the meshes in r, R and x = cos(r, R)
  integer, protected :: tnf_nr = 0, tnf_ns = 0
  real(dp), allocatable, protected :: tnf_rg(:), tnf_sg(:)   !< nr, ns, rg, sg for the users of the module
  real(dp), allocatable :: rg(:), wrg(:), sg(:), wsg(:), xg(:), wxg(:), sxg(:)   !< r, R (fm), x, weights; sxg = sqrt(1 - x^2)
  ! Fourier-Bessel matrices: Tp(ir, ip, l), Tq(is, iq, lam) to (r, R), Bp(ip, ir, l), Bq(iq, is, lam) back to (p, q)
  real(dp), allocatable, protected :: Tp(:, :, :), Tq(:, :, :), Bp(:, :, :), Bq(:, :, :)
  real(dp), allocatable :: yin(:, :, :, :), yout(:, :, :, :)     !< spin-angle functions (8, nch, nM, nx)
  integer :: ndi = 0, ndo = 0   !< number of input and output channels with l = 0 (cD term)
  integer, allocatable :: dchi(:), dcho(:)   !< their channel numbers
  ! KDtab(iq, iq', i, k): cD kernel, i, k: positions in dcho, dchi; gp = exp(-p^2/Lam^2), hq = exp(-(3/4) q^2/Lam^2)
  real(dp), allocatable :: KDtab(:, :, :, :), gp(:), hq(:)

  ! ---- spin operators in the product basis |m1 m2 m3>, one non-zero element per column: s..r(i, ...) is its row, s..v(i, ...)
  !      its value in column i; s12: sigma_1^a sigma_2^b, s31: sigma_3^a sigma_1^b, s32: sigma_3^a sigma_2^b,
  !      s123: i sigma_1^a sigma_2^b sigma_3^e
  integer :: s12r(8, 3, 3), s31r(8, 3, 3), s32r(8, 3, 3), s123r(8, 3, 3, 3)
  real(dp) :: s12v(8, 3, 3), s31v(8, 3, 3), s32v(8, 3, 3), s123v(8, 3, 3, 3)
  integer :: n13 = 0, l13(2, 9), n4 = 0, l4(3, 27)   !< index pairs (a, b) and triples (a, b, e) with real matrices
  real(dp) :: eps(3, 3, 3)   !< Levi-Civita symbol
  logical :: ops_ready = .false.   !< tables of setup_ops filled

contains

  !> twice the magnetic quantum number of the term im of the sum over M: 1, 3 ... 2J, or 2J ... -2J with checkmode
  pure integer function mtwo(im) result(m)
    integer, intent(in) :: im
    m = 2 * im - 1
    if (opt%checkmode) m = twoJ - 2 * (im - 1)
  end function mtwo

  ! =====================================================================================================
  !  Elementary tools
  ! =====================================================================================================

  !> Index of the product state with twice the projections m1, m2, m3 (+1 or -1); m1 runs fastest.
  pure integer function istate(m1, m2, m3) result(i)
    integer, intent(in) :: m1, m2, m3
    i = 1 + (1 - m1) / 2 + (1 - m2) + 2 * (1 - m3)
  end function istate

  !> Spherical Bessel functions j_0 ... j_lmax at x >= 0.
  subroutine sphbes(lmax, x, jl)
    integer, intent(in) :: lmax
    real(dp), intent(in) :: x
    real(dp), intent(out) :: jl(0:lmax)
    integer :: l, k, lst
    real(dp) :: t, term, s, f0, f1, f2, j0, j1, sc
    real(dp), allocatable :: f(:)
    if (x < 0.5_dp) then
      ! power series, which starts with x^l / (2l + 1)!!
      t = 1.0_dp
      do l = 0, lmax
        if (l > 0) t = t * x / (2 * l + 1)
        term = 1.0_dp; s = 1.0_dp
        do k = 1, 12
          term = -term * 0.5_dp * x * x / (k * (2 * l + 2 * k + 1))
          s = s + term
          if (abs(term) < 1.0e-18_dp) exit
        end do
        jl(l) = t * s
      end do
    else if (x >= lmax + 0.5_dp) then
      ! upward recurrence, stable for l < x
      jl(0) = sin(x) / x
      if (lmax >= 1) jl(1) = sin(x) / (x * x) - cos(x) / x
      do l = 1, lmax - 1
        jl(l + 1) = (2 * l + 1) / x * jl(l) - jl(l - 1)
      end do
    else
      ! Miller's algorithm: downward recurrence from l = lst with arbitrary scale, normalised with the larger one of j_0, j_1
      lst = lmax + 30 + int(x)
      allocate (f(0:lst + 1))
      f2 = 0.0_dp; f1 = 1.0e-250_dp
      f(lst + 1) = f2; f(lst) = f1
      do l = lst, 1, -1
        f0 = (2 * l + 1) / x * f1 - f2
        f(l - 1) = f0
        f2 = f1; f1 = f0
      end do
      j0 = sin(x) / x; j1 = sin(x) / (x * x) - cos(x) / x
      if (abs(j0) >= abs(j1)) then
        sc = j0 / f(0)
      else
        sc = j1 / f(1)
      end if
      jl(0:lmax) = sc * f(0:lmax)
      deallocate (f)
    end if
  end subroutine sphbes

  !> Action of the Pauli matrix a (1, 2, 3 = x, y, z) of nucleon n on the product state i: result val |j>.
  subroutine pauli_act(a, n, i, j, val)
    integer, intent(in) :: a, n, i
    integer, intent(out) :: j
    complex(dp), intent(out) :: val
    integer :: m(3)
    m(1) = 1 - 2 * mod(i - 1, 2); m(2) = 1 - 2 * mod((i - 1) / 2, 2); m(3) = 1 - 2 * ((i - 1) / 4)
    select case (a)
    case (1)
      val = (1.0_dp, 0.0_dp); m(n) = -m(n)
    case (2)
      val = cmplx(0.0_dp, real(m(n), dp), dp); m(n) = -m(n)        ! sigma_y |+> = i |->, sigma_y |-> = -i |+>
    case default
      val = cmplx(real(m(n), dp), 0.0_dp, dp)
    end select
    j = istate(m(1), m(2), m(3))
  end subroutine pauli_act

  !> Tables of the spin operators used: sigma_1^a sigma_2^b, sigma_3^a sigma_1^b, sigma_3^a sigma_2^b for the
  !> index pairs without a single y (real matrices), and i sigma_1^a sigma_2^b sigma_3^e for the index triples
  !> with an odd number of y (real matrices).
  subroutine setup_ops()
    integer :: a, b, e, i, j1, j2, j3, ny
    complex(dp) :: v1, v2, v3, v
    eps = 0.0_dp
    eps(1, 2, 3) = 1.0_dp; eps(2, 3, 1) = 1.0_dp; eps(3, 1, 2) = 1.0_dp
    eps(3, 2, 1) = -1.0_dp; eps(1, 3, 2) = -1.0_dp; eps(2, 1, 3) = -1.0_dp
    n13 = 0; n4 = 0
    s12r = 1; s31r = 1; s32r = 1; s123r = 1
    s12v = 0.0_dp; s31v = 0.0_dp; s32v = 0.0_dp; s123v = 0.0_dp
    do a = 1, 3
      do b = 1, 3
        ny = count([a, b] == 2)
        if (mod(ny, 2) == 0) then
          n13 = n13 + 1; l13(:, n13) = [a, b]
          ! column i of the operator products; the rightmost factor acts first
          do i = 1, 8
            call pauli_act(b, 2, i, j1, v1); call pauli_act(a, 1, j1, j2, v2); v = v1 * v2
            if (abs(aimag(v)) > 0.0_dp) error stop 'tnf: spin operator not real'
            s12r(i, a, b) = j2; s12v(i, a, b) = real(v, dp)
            call pauli_act(b, 1, i, j1, v1); call pauli_act(a, 3, j1, j2, v2); v = v1 * v2
            s31r(i, a, b) = j2; s31v(i, a, b) = real(v, dp)
            call pauli_act(b, 2, i, j1, v1); call pauli_act(a, 3, j1, j2, v2); v = v1 * v2
            s32r(i, a, b) = j2; s32v(i, a, b) = real(v, dp)
          end do
        end if
        do e = 1, 3
          ny = count([a, b, e] == 2)
          if (mod(ny, 2) == 1) then
            n4 = n4 + 1; l4(:, n4) = [a, b, e]
            do i = 1, 8
              call pauli_act(e, 3, i, j1, v1); call pauli_act(b, 2, j1, j2, v2); call pauli_act(a, 1, j2, j3, v3)
              v = ci * v1 * v2 * v3
              if (abs(aimag(v)) > 0.0_dp) error stop 'tnf: spin operator not real'
              s123r(i, a, b, e) = j3; s123v(i, a, b, e) = real(v, dp)
            end do
          end if
        end do
      end do
    end do
    ops_ready = .true.
  end subroutine setup_ops

  !> Spin-angle function of the channel (l s) j, (lam 1/2) I, total J M, for the pair direction along z and
  !> the spectator direction (sin(theta), 0, cos(theta)); the eight spin components are real.
  !> Y(m1 m2 m3) = <j mj I mI|J M> <l 0 s mj|j mj> Y_l0(z) <lam mlam 1/2 m3|I mI> <1/2 m1 1/2 m2|s mj> Y_lam,mlam
  !> lamb = lam; twoI, twoJJ, twoM: twice I, J, M; cth = cos(theta).
  subroutine spinang(l, s, j, lamb, twoI, twoJJ, twoM, cth, y)
    integer, intent(in) :: l, s, j, lamb, twoI, twoJJ, twoM
    real(dp), intent(in) :: cth
    real(dp), intent(out) :: y(8)
    integer :: m1, m2, m3, ms, mI, ml
    real(dp) :: co
    y = 0.0_dp
    do m3 = 1, -1, -2
      do m2 = 1, -1, -2
        do m1 = 1, -1, -2
          ms = m1 + m2
          if (abs(ms) > 2 * s .or. abs(ms) > 2 * j) cycle
          mI = twoM - ms
          if (abs(mI) > twoI) cycle
          ml = mI - m3
          if (abs(ml) > 2 * lamb) cycle
          co = cg(2 * j, ms, twoI, mI, twoJJ, twoM) * cg(2 * l, 0, 2 * s, ms, 2 * j, ms) &
               * cg(2 * lamb, ml, 1, m3, twoI, mI) * cg(1, m1, 1, m2, 2 * s, ms)
          if (co == 0.0_dp) cycle
          y(istate(m1, m2, m3)) = co * sqrt((2 * l + 1) / (4.0_dp * pi)) * real(ylm(lamb, ml / 2, cth, 0.0_dp), dp)
        end do
      end do
    end do
  end subroutine spinang

  !> Isospin state |(t 1/2) T MT> in the product basis.
  subroutine isostate(t, twoT, twoMT, eta)
    integer, intent(in) :: t, twoT, twoMT
    real(dp), intent(out) :: eta(8)
    integer :: m1, m2, m3
    eta = 0.0_dp
    do m3 = 1, -1, -2
      do m2 = 1, -1, -2
        do m1 = 1, -1, -2
          eta(istate(m1, m2, m3)) = cg(1, m1, 1, m2, 2 * t, m1 + m2) * cg(2 * t, m1 + m2, 1, m3, twoT, twoMT)
        end do
      end do
    end do
  end subroutine isostate

  !> Matrix elements of tau_1.tau_2, tau_1.tau_3, tau_2.tau_3 and -i tau_1 x tau_2 . tau_3 between the isospin
  !> classes (t, T); computed with the explicit 8 x 8 matrices.
  subroutine setup_isospin(twoMT)
    integer, intent(in) :: twoMT
    complex(dp) :: m12(8, 8), m13(8, 8), m23(8, 8), m123(8, 8), v1, v2, v3
    real(dp) :: eta(8, mxcls)
    integer :: a, b, c, i, j1, j2, j3, k, kp
    m12 = (0.0_dp, 0.0_dp); m13 = m12; m23 = m12; m123 = m12
    do i = 1, 8
      do a = 1, 3
        call pauli_act(a, 2, i, j1, v1); call pauli_act(a, 1, j1, j2, v2); m12(j2, i) = m12(j2, i) + v1 * v2
        call pauli_act(a, 3, i, j1, v1); call pauli_act(a, 1, j1, j2, v2); m13(j2, i) = m13(j2, i) + v1 * v2
        call pauli_act(a, 3, i, j1, v1); call pauli_act(a, 2, j1, j2, v2); m23(j2, i) = m23(j2, i) + v1 * v2
        do b = 1, 3
          do c = 1, 3
            if (eps(a, b, c) == 0.0_dp) cycle
            call pauli_act(c, 3, i, j1, v1); call pauli_act(b, 2, j1, j2, v2); call pauli_act(a, 1, j2, j3, v3)
            m123(j3, i) = m123(j3, i) + eps(a, b, c) * v1 * v2 * v3
          end do
        end do
      end do
    end do
    do k = 1, ncls
      call isostate(cls_t(k), cls_tt(k), twoMT, eta(:, k))
    end do
    iso12 = 0.0_dp; iso13 = 0.0_dp; iso23 = 0.0_dp; iso123 = 0.0_dp
    do k = 1, ncls
      do kp = 1, ncls
        iso12(k, kp) = real(dot_product(eta(:, k), matmul(m12, eta(:, kp))), dp)
        iso13(k, kp) = real(dot_product(eta(:, k), matmul(m13, eta(:, kp))), dp)
        iso23(k, kp) = real(dot_product(eta(:, k), matmul(m23, eta(:, kp))), dp)
        iso123(k, kp) = real(-ci * dot_product(eta(:, k), matmul(m123, eta(:, kp))), dp)
        if (abs(aimag(-ci * dot_product(eta(:, k), matmul(m123, eta(:, kp))))) > 1.0e-13_dp) &
          error stop 'tnf: isospin matrix element of -i tau1 x tau2 . tau3 not real'
      end do
    end do
    ! exact zeros: kernel_point and dkernel_row skip the vanishing elements
    if (.not. opt%checkmode) then
      where (abs(iso12) < 1.0e-13_dp) iso12 = 0.0_dp
      where (abs(iso13) < 1.0e-13_dp) iso13 = 0.0_dp
      where (abs(iso23) < 1.0e-13_dp) iso23 = 0.0_dp
      where (abs(iso123) < 1.0e-13_dp) iso123 = 0.0_dp
    end if
  end subroutine setup_isospin

  ! =====================================================================================================
  !  Radial functions of the regularised pion exchange
  ! =====================================================================================================

  !> Constants in fm units and the coefficients of the small-x series of U(x).
  subroutine tnf_constants(lambda_MeV)
    real(dp), intent(in) :: lambda_MeV
    real(dp) :: mu, z, fact
    integer :: n
    hc = opt%hbarc
    lam = lambda_MeV / hc; mpi = opt%Mpi / hc; fpi = opt%Fpi / hc
    lchi = opt%LamChi / hc; gA = opt%gA
    z = mpi / lam
    ! subtraction constant C of Eq. (2) of arXiv:2012.12396 (= C(M_pi) of arXiv:1711.08821)
    Csub = -(lam * (lam**2 - 2.0_dp * mpi**2) + 2.0_dp * sqrt(pi) * mpi**3 * erfc_scaled(z)) / (3.0_dp * lam**3)
    ! U(x) = (lam/2pi^2) sum_n (-1)^n mu_n (lam x)^(2n) / (2n+1)!,  mu_n = lam^-(2n+1) int dq q^(2n+2) W(q)
    mu = lam * pi / (2.0_dp * mpi) * erfc(z)                  ! mu_(-1) = lam * int dq W(q)
    fact = 1.0_dp
    do n = 0, nser
      mu = exp(-z * z) * gamma(n + 0.5_dp) / 2.0_dp - z * z * mu
      if (n > 0) fact = fact * (2 * n) * (2 * n + 1)
      cser(n) = (-1.0_dp)**n * mu / fact * lam / (2.0_dp * pi**2)
    end do
  end subroutine tnf_constants

  !> Radial functions at the distance x (fm). With W(q) = exp(-(q^2+M^2)/Lam^2)/(q^2+M^2), F(q) = exp(-(q^2+M^2)/Lam^2),
  !>   U(x) = int d^3q/(2pi)^3 exp(i q.x) W(q),   G(x) = int d^3q/(2pi)^3 exp(i q.x) F(q):
  !>   d = U'/x,   a = C G - U'/x,   e = -(U'' - U'/x)/x^2,
  !> so that  int d^3q/(2pi)^3 exp(i q.x) q^a W            = -i x^a d(x),
  !>          int d^3q/(2pi)^3 exp(i q.x) (q^a q^c W + C delta^ac F) = a(x) delta^ac + e(x) x^a x^c.
  !> U in fm^-1, a and d in fm^-3, e in fm^-5.
  subroutine tnf_radial(x, a, e, d, u)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: a, e, d
    real(dp), intent(out), optional :: u
    real(dp) :: y, t, uu, g, gg, zm, zp, em, ep, dd, ss, up
    integer :: n
    if (opt%unreg) then
      ! Lambda -> infinity at x > 0: U = exp(-M x)/(4 pi x), C G -> -(1/3) delta^3(x)
      uu = exp(-mpi * x) / (4.0_dp * pi * x)
      d = -(mpi + 1.0_dp / x) * uu / x
      a = -d
      e = -(mpi**2 + 3.0_dp * mpi / x + 3.0_dp / x**2) * uu / x**2
      if (present(u)) u = uu
      return
    end if
    t = lam * x
    if (t < 1.2_dp) then
      ! small x: series in y = (Lam x)^2 (Horner scheme), because the terms of the closed form cancel; gg = G(x)
      y = t * t
      uu = 0.0_dp; d = 0.0_dp; e = 0.0_dp
      do n = nser, 0, -1
        uu = uu * y + cser(n)
      end do
      do n = nser, 1, -1
        d = d * y + 2 * n * cser(n)
      end do
      do n = nser, 2, -1
        e = e * y + (2 * n) * (2 * n - 2) * cser(n)
      end do
      d = d * lam**2
      e = -e * lam**4
      gg = lam**3 / (8.0_dp * pi * sqrt(pi)) * exp(-(mpi / lam)**2 - 0.25_dp * y)
      a = Csub * gg - d
    else
      ! closed form:  U = [exp(-M x) erfc(M/Lam - Lam x/2) - exp(M x) erfc(M/Lam + Lam x/2)] / (8 pi x) = dd / (8 pi x)
      zm = mpi / lam - 0.5_dp * t; zp = mpi / lam + 0.5_dp * t
      g = lam / sqrt(pi) * exp(-(mpi / lam)**2 - 0.25_dp * t * t)
      em = exp(-mpi * x) * erfc(zm)
      ep = exp(-(mpi / lam)**2 - 0.25_dp * t * t) * erfc_scaled(zp)
      dd = em - ep; ss = em + ep
      uu = dd / (8.0_dp * pi * x)
      ! up = U';  U'' follows from (-Laplace + M^2) U = G
      up = (-mpi * ss + 2.0_dp * g) / (8.0_dp * pi * x) - dd / (8.0_dp * pi * x * x)
      gg = lam**2 * g / (8.0_dp * pi)
      d = up / x
      a = Csub * gg - d
      e = -(mpi**2 * uu - gg - 3.0_dp * d) / (x * x)
    end if
    if (present(u)) u = uu
  end subroutine tnf_radial

  ! =====================================================================================================
  !  Initialisation
  ! =====================================================================================================

  !> lambda_MeV: cutoff; c1, c3, c4 in GeV^-1; cD, cE dimensionless; (p, wp), (q, wq): meshes of the wave
  !> function with bare weights; channel tables of the input (Psi) and of the output (V^(3) Psi):
  !> l s j t lam 2I 2T (total J = options%twoJ/2); twoMT = +1 (3He), -1 (3H).
  !> options: constants and numerical settings (default: tnf_options(), the production values).  The tables belong to one
  !> force at a time: a new call replaces them.
  subroutine tnf_init(lambda_MeV, c1, c3, c4, cD, cE, np, p, wp, nq, q, wq, &
                      nch_in, l_in, s_in, j_in, t_in, lam_in, twoI_in, twoT_in, &
                      nch_out, l_out, s_out, j_out, t_out, lam_out, twoI_out, twoT_out, twoMT, options)
    real(dp), intent(in) :: lambda_MeV, c1, c3, c4, cD, cE
    type(tnf_options), intent(in), optional :: options
    integer, intent(in) :: np, nq, nch_in, nch_out, twoMT
    real(dp), intent(in) :: p(np), wp(np), q(nq), wq(nq)
    integer, intent(in) :: l_in(nch_in), s_in(nch_in), j_in(nch_in), t_in(nch_in), lam_in(nch_in), &
                           twoI_in(nch_in), twoT_in(nch_in)
    integer, intent(in) :: l_out(nch_out), s_out(nch_out), j_out(nch_out), t_out(nch_out), lam_out(nch_out), &
                           twoI_out(nch_out), twoT_out(nch_out)
    integer :: i, k, ip, im, ix, twoM, par_in, lmi, lmo, lami, lamo
    real(dp) :: gev

    opt = tnf_options()
    if (present(options)) opt = options
    call angmom_init()
    call tnf_free()
    if (.not. ops_ready) call setup_ops()
    call tnf_constants(lambda_MeV)

    ! ---- strengths. The printed expression Vtilde of Eq. (1) is related to matrix elements between momentum
    !      eigenstates normalised to delta functions by <p' q'|V|p q> = (2 pi)^-6 Vtilde. In fm units:
    !      two-pion exchange, V^(3) = 2 x seed:  g_A^2/(4 F^4) {-4 c1 M^2, 2 c3, c4};  cD: -g_A cD/(8 F^4 Lam_chi);
    !      cE: cE/(F^4 Lam_chi)   (2 x (1/2) E).  c_i [GeV^-1] -> fm: c_i * hbarc/1000.
    gev = hc / 1000.0_dp
    cpl(1) = hc * gA**2 / (4.0_dp * fpi**4) * 4.0_dp * c1 * gev * mpi**2     ! coordinate space: +4 c1 M^2 (grad U)(grad U)
    cpl(2) = hc * gA**2 / (4.0_dp * fpi**4) * 2.0_dp * c3 * gev
    cpl(3) = hc * gA**2 / (4.0_dp * fpi**4) * c4 * gev
    cpl(4) = -hc * gA * cD / (8.0_dp * fpi**4 * lchi)
    cpl(5) = hc * cE / (fpi**4 * lchi)

    ! ---- meshes and channels
    np_s = np; nq_s = nq; nci = nch_in; nco = nch_out
    allocate (pm(np), wpm(np), qm(nq), wqm(nq))
    pm = p; wpm = wp; qm = q; wqm = wq
    allocate (chi(7, nci), cho(7, nco), clsi(nci), clso(nco), phi_ph(nci), pho_ph(nco))
    do i = 1, nci
      chi(:, i) = [l_in(i), s_in(i), j_in(i), t_in(i), lam_in(i), twoI_in(i), twoT_in(i)]
    end do
    do i = 1, nco
      cho(:, i) = [l_out(i), s_out(i), j_out(i), t_out(i), lam_out(i), twoI_out(i), twoT_out(i)]
    end do
    ! i^(l+lam) for the input and (-i)^(l+lam) for the output; their product is real between states of equal parity
    do i = 1, nci
      phi_ph(i) = (-1.0_dp)**((chi(1, i) + chi(5, i)) / 2)
    end do
    do i = 1, nco
      pho_ph(i) = (-1.0_dp)**((cho(1, i) + cho(5, i)) / 2)
    end do
    ! the reflection relation between M and -M needs input channels of one parity
    par_in = mod(chi(1, 1) + chi(5, 1), 2)
    if (.not. opt%checkmode) then
      if (any(mod(chi(1, :) + chi(5, :), 2) /= par_in)) error stop 'tnf_init: input channels of both parities'
    end if

    ! ---- isospin classes (t, T)
    ncls = 0
    do i = 1, nci
      call add_class(chi(4, i), chi(7, i), clsi(i))
    end do
    do i = 1, nco
      call add_class(cho(4, i), cho(7, i), clso(i))
    end do
    call setup_isospin(twoMT)

    ! ---- angular mesh and spin-angle functions in the frame r || z, R in the xz plane
    nx = opt%nx
    twoJ = opt%twoJ
    nM = (twoJ + 1) / 2; if (opt%checkmode) nM = twoJ + 1
    allocate (xg(nx), wxg(nx), sxg(nx))
    call gauleg(nx, xg, wxg)
    sxg = sqrt(max(0.0_dp, 1.0_dp - xg**2))
    allocate (yin(8, nci, nM, nx), yout(8, nco, nM, nx))
    do ix = 1, nx
      do im = 1, nM
        twoM = mtwo(im)
        do i = 1, nci
          call spinang(chi(1, i), chi(2, i), chi(3, i), chi(5, i), chi(6, i), twoJ, twoM, xg(ix), yin(:, i, im, ix))
        end do
        do i = 1, nco
          call spinang(cho(1, i), cho(2, i), cho(3, i), cho(5, i), cho(6, i), twoJ, twoM, xg(ix), yout(:, i, im, ix))
          ! with M > 0 only, the relation between M and -M (reflection at the xz plane) is used; it holds
          ! between states of equal parity, and the force conserves parity
          if (.not. opt%checkmode .and. mod(cho(1, i) + cho(5, i), 2) /= par_in) yout(:, i, im, ix) = 0.0_dp
        end do
      end do
    end do

    ! ---- coordinate meshes and Fourier-Bessel transformations
    call panel_mesh(opt%nrpan, opt%redge, opt%nrpts, nr, rg, wrg)
    call panel_mesh(opt%nspan, opt%sedge, opt%nspts, ns, sg, wsg)
    tnf_nr = nr; tnf_ns = ns; tnf_rg = rg; tnf_sg = sg
    lmi = maxval(chi(1, :)); lami = maxval(chi(5, :)); lmo = maxval(cho(1, :)); lamo = maxval(cho(5, :))
    allocate (Tp(nr, np, 0:lmi), Tq(ns, nq, 0:lami), Bp(np, nr, 0:lmo), Bq(nq, ns, 0:lamo))
    call forward_matrix(np, pm, wpm, lmi, nr, rg, Tp)
    call forward_matrix(nq, qm, wqm, lami, ns, sg, Tq)
    call backward_matrix(np, pm, lmo, nr, rg, wrg, Bp)
    call backward_matrix(nq, qm, lamo, ns, sg, wsg, Bq)

    ! ---- cD and cE terms
    allocate (gp(np), hq(nq))
    gp = exp(-(pm / lam)**2); hq = exp(-0.75_dp * (qm / lam)**2)
    ! the cD term acts between states with l = 0 of the pair only
    ndi = count(chi(1, :) == 0); ndo = count(cho(1, :) == 0)
    allocate (dchi(ndi), dcho(ndo))
    k = 0
    do i = 1, nci
      if (chi(1, i) == 0) then
        k = k + 1; dchi(k) = i
      end if
    end do
    k = 0
    do i = 1, nco
      if (cho(1, i) == 0) then
        k = k + 1; dcho(k) = i
      end if
    end do
    allocate (KDtab(nq, nq, max(ndo, 1), max(ndi, 1)))
    KDtab = 0.0_dp
    if (cpl(4) /= 0.0_dp .and. ndi > 0 .and. ndo > 0) then
      ! KDtab(iq, ip, i, k): final spectator momentum qm(iq), initial one qm(ip)
      !$omp parallel do private(ip, i, k) schedule(dynamic)
      do ip = 1, nq
        do k = 1, ndi
          do i = 1, ndo
            call dkernel_row(dcho(i), dchi(k), nq, qm, qm(ip), KDtab(:, ip, i, k))
          end do
        end do
      end do
      !$omp end parallel do
    end if
    ready = .true.
    if (opt%verbose) call tnf_info(6)

  contains
    !> Index of the isospin class (t, tt); a class that is not yet in the list is appended.
    subroutine add_class(t, tt, icls)
      integer, intent(in) :: t, tt
      integer, intent(out) :: icls
      integer :: kk
      do kk = 1, ncls
        if (cls_t(kk) == t .and. cls_tt(kk) == tt) then
          icls = kk; return
        end if
      end do
      if (ncls == mxcls) error stop 'tnf_init: too many isospin classes'
      ncls = ncls + 1; cls_t(ncls) = t; cls_tt(ncls) = tt; icls = ncls
    end subroutine add_class
  end subroutine tnf_init

  !> Releases all tables of the module.
  subroutine tnf_free()
    if (allocated(pm)) deallocate (pm, wpm, qm, wqm)
    if (allocated(chi)) deallocate (chi, cho, clsi, clso, phi_ph, pho_ph)
    if (allocated(xg)) deallocate (xg, wxg, sxg)
    if (allocated(yin)) deallocate (yin, yout)
    if (allocated(rg)) deallocate (rg, wrg)
    if (allocated(sg)) deallocate (sg, wsg)
    if (allocated(Tp)) deallocate (Tp, Tq, Bp, Bq)
    if (allocated(gp)) deallocate (gp, hq)
    if (allocated(dchi)) deallocate (dchi, dcho)
    if (allocated(KDtab)) deallocate (KDtab)
    ready = .false.
  end subroutine tnf_free

  !> Prints the parameters, the meshes and the options of the force to unit u.
  subroutine tnf_info(u)
    integer, intent(in) :: u
    write (u, '(a,f9.3,a,f9.5,a)') ' tnf: Lambda =', lam * hc, ' MeV =', lam, ' fm^-1'
    write (u, '(a,f7.4,a,f7.2,a,f8.3,a,f7.1,a)') ' tnf: g_A =', gA, ', F_pi =', fpi * hc, ' MeV, M_pi =', mpi * hc, &
      ' MeV, Lambda_chi =', lchi * hc, ' MeV'
    write (u, '(a,f12.8)') ' tnf: subtraction constant C =', Csub
    write (u, '(a,5es14.6)') ' tnf: strengths (c1, c3, c4, cD, cE) [MeV fm^6-normalised] =', cpl
    write (u, '(a,i4,a,i4,a,i3,a,i2)') ' tnf: channels in/out', nci, ' /', nco, ', isospin classes', ncls, ', M values', nM
    write (u, '(a,i4,a,f6.2,a,i4,a,f6.2,a,i4)') ' tnf: coordinate meshes: r', nr, ' points up to', rg(nr), &
      ' fm; R', ns, ' points up to', sg(ns), ' fm; x', nx
    write (u, '(a,i2,a,i2,a,i4)') ' tnf: interpolation mode', opt%interp, ' (degree', opt%ideg, &
      '), x points of the cD kernel', opt%nxD
  end subroutine tnf_info

  !> Composite Gauss-Legendre mesh on the panels (edge(k-1), edge(k)), k = 1 ... npan.
  subroutine panel_mesh(npan, edge, npt, n, x, w)
    integer, intent(in) :: npan, npt(:)
    real(dp), intent(in) :: edge(0:)
    integer, intent(out) :: n
    real(dp), allocatable, intent(out) :: x(:), w(:)
    real(dp), allocatable :: xx(:), ww(:)
    integer :: k, i, m
    n = sum(npt(1:npan))
    allocate (x(n), w(n))
    m = 0
    do k = 1, npan
      allocate (xx(npt(k)), ww(npt(k)))
      call gauleg(npt(k), xx, ww)
      do i = 1, npt(k)
        x(m + i) = 0.5_dp * (edge(k) + edge(k - 1)) + 0.5_dp * (edge(k) - edge(k - 1)) * xx(i)
        w(m + i) = 0.5_dp * (edge(k) - edge(k - 1)) * ww(i)
      end do
      m = m + npt(k)
      deallocate (xx, ww)
    end do
  end subroutine panel_mesh

  !> T(ir, j, l) = sqrt(2/pi) int dp p^2 j_l(p r_ir) C_j(p), where sum_j C_j(p) f(p_j) represents f(p):
  !> options%interp = 0: C_j(p) = w_j delta(p - p_j) (quadrature of the mesh; also for fewer than 4 mesh points);
  !> options%interp = 1: natural cubic spline through the mesh points;
  !> options%interp = 2: local polynomial of degree ideg through the nearest ideg + 1 mesh points.
  !> For 1 and 2 the integral over p is done between the mesh points with Gauss-Legendre points fine enough for
  !> the largest r (for 2 from p = 0, for 1 from the first mesh point; up to the last mesh point).  r in ascending order.
  subroutine forward_matrix(n, x, w, lmax, nrr, r, T)
    integer, intent(in) :: n, lmax, nrr
    real(dp), intent(in) :: x(n), w(n), r(nrr)
    real(dp), intent(out) :: T(nrr, n, 0:lmax)
    real(dp), allocatable :: y2c(:, :), e(:), xf(:), wf(:), cj(:), bes(:, :)
    real(dp) :: h, pf, a, b, jl(0:lmax), s2pi, xlo
    integer :: j, k, nf, i, ir, l, kfirst, i0, ideg, m, mm
    s2pi = sqrt(2.0_dp / pi)
    T = 0.0_dp
    if (opt%interp == 0 .or. n < 4) then
      !$omp parallel do private(j, ir, jl)
      do j = 1, n
        do ir = 1, nrr
          call sphbes(lmax, x(j) * r(ir), jl)
          T(ir, j, :) = s2pi * w(j) * x(j)**2 * jl
        end do
      end do
      !$omp end parallel do
      return
    end if
    allocate (y2c(n, n), e(n))
    kfirst = 1
    ideg = min(opt%ideg, n - 1)
    if (opt%interp == 1) then
      ! y2c(:, j): second derivatives of the spline that is 1 at x_j and 0 at the other mesh points
      do j = 1, n
        e = 0.0_dp; e(j) = 1.0_dp
        call spline_setup(n, x, e, y2c(:, j))
      end do
    else
      ! the interval k = 0 is (0, x_1)
      kfirst = 0
    end if
    ! sum over the intervals (x_k, x_k+1), shared between the threads
    !$omp parallel do private(k, h, nf, xf, wf, cj, bes, i, pf, a, b, ir, jl, l, j, xlo, i0, m, mm) reduction(+:T) schedule(dynamic)
    do k = kfirst, n - 1
      xlo = 0.0_dp; if (k >= 1) xlo = x(k)
      h = x(k + 1) - xlo
      ! number of points from the phase h r of j_l(p r) in the interval at the largest r
      nf = max(8, int(0.5_dp * h * r(nrr)) + 10)
      allocate (xf(nf), wf(nf), cj(n), bes(nrr, 0:lmax))
      call gauleg(nf, xf, wf)
      do i = 1, nf
        pf = xlo + 0.5_dp * h * (xf(i) + 1.0_dp)
        ! cj(j) = C_j(pf)
        if (opt%interp == 1) then
          a = (x(k + 1) - pf) / h; b = (pf - x(k)) / h
          cj = ((a**3 - a) * y2c(k, :) + (b**3 - b) * y2c(k + 1, :)) * h * h / 6.0_dp
          cj(k) = cj(k) + a; cj(k + 1) = cj(k + 1) + b
        else
          ! Lagrange polynomials of the stencil i0 ... i0 + ideg around the interval (x_k, x_k+1)
          i0 = max(1, min(n - ideg, k - (ideg - 1) / 2))
          cj = 0.0_dp
          do m = i0, i0 + ideg
            a = 1.0_dp
            do mm = i0, i0 + ideg
              if (mm /= m) a = a * (pf - x(mm)) / (x(m) - x(mm))
            end do
            cj(m) = a
          end do
        end if
        do ir = 1, nrr
          call sphbes(lmax, pf * r(ir), jl)
          bes(ir, :) = s2pi * 0.5_dp * h * wf(i) * pf**2 * jl
        end do
        do l = 0, lmax
          do j = 1, n
            if (cj(j) /= 0.0_dp) T(:, j, l) = T(:, j, l) + bes(:, l) * cj(j)
          end do
        end do
      end do
      deallocate (xf, wf, cj, bes)
    end do
    !$omp end parallel do
    deallocate (y2c, e)
  end subroutine forward_matrix

  !> B(j, ir, l) = sqrt(2/pi) j_l(p_j r_ir) r_ir^2 w_ir
  subroutine backward_matrix(n, x, lmax, nrr, r, wr, B)
    integer, intent(in) :: n, lmax, nrr
    real(dp), intent(in) :: x(n), r(nrr), wr(nrr)
    real(dp), intent(out) :: B(n, nrr, 0:lmax)
    real(dp) :: jl(0:lmax)
    integer :: j, ir
    !$omp parallel do private(j, ir, jl)
    do ir = 1, nrr
      do j = 1, n
        call sphbes(lmax, x(j) * r(ir), jl)
        B(j, ir, :) = sqrt(2.0_dp / pi) * r(ir)**2 * wr(ir) * jl
      end do
    end do
    !$omp end parallel do
  end subroutine backward_matrix

  ! =====================================================================================================
  !  Two-pion exchange in coordinate space
  ! =====================================================================================================

  !> g_alpha(r, R) = sum_alpha' V_{alpha alpha'}(r, R) f_alpha'(r, R) at one point, with
  !> V_{alpha alpha'}(r, R) = int dr^ dR^ Y_alpha^+ V(r, R) Y_alpha' = (8 pi^2/(2J+1)) sum_M int dx Y^+ V Y
  !> in the frame r || z, R in the xz plane. pre(1:3): strengths of the c1, c3, c4 terms.
  !> V = pre1 T12 (s1.x1)(s2.x2) d1 d2 + pre3 T12 s1^a s2^b M1^ac M2^bc + pre4 T123 eps^cde s3^e s1^a s2^b M1^ac M2^bd,
  !> x1 = r/2 - R, x2 = -r/2 - R, M^ac(x) = a(x) delta^ac + e(x) x^a x^c;  pre1, pre3, pre4 are pre(1), pre(2), pre(3).
  !> fv(alpha') = f_alpha'(r, R), gv(alpha) = g_alpha(r, R).
  subroutine kernel_point(r, bigR, pre, fv, gv)
    real(dp), intent(in) :: r, bigR, pre(3), fv(nci)
    real(dp), intent(out) :: gv(nco)
    real(dp) :: x1(3), x2(3), a1, e1, d1, a2, e2, d2, dot, w(3), v1(3, 3), v2(3, 3), k13(3, 3), k4(3, 3, 3)
    real(dp) :: ph(8, mxcls), t13(8, mxcls), t4(8, mxcls), xi(8, mxcls), kk, fac
    integer :: ix, im, i, a, b, e, c, cp, n, col
    gv = 0.0_dp
    do ix = 1, nx
      ! x1 = r_1 - r_3, x2 = r_2 - r_3 for r = r (0, 0, 1), R = R (sin, 0, cos)
      x1 = [-bigR * sxg(ix), 0.0_dp, 0.5_dp * r - bigR * xg(ix)]
      x2 = [-bigR * sxg(ix), 0.0_dp, -0.5_dp * r - bigR * xg(ix)]
      call tnf_radial(sqrt(x1(1)**2 + x1(3)**2), a1, e1, d1)
      call tnf_radial(sqrt(x2(1)**2 + x2(3)**2), a2, e2, d2)
      dot = x1(1) * x2(1) + x1(3) * x2(3)
      ! k13(a, b): coefficient of sigma_1^a sigma_2^b in the c1 and c3 terms
      do b = 1, 3
        do a = 1, 3
          k13(a, b) = pre(1) * d1 * d2 * x1(a) * x2(b) &
                      + pre(2) * (a1 * e2 * x2(a) * x2(b) + e1 * a2 * x1(a) * x1(b) + e1 * e2 * dot * x1(a) * x2(b))
        end do
        k13(b, b) = k13(b, b) + pre(2) * a1 * a2
      end do
      if (pre(3) /= 0.0_dp) then
        ! k4(a, b, e): coefficient of sigma_1^a sigma_2^b sigma_3^e in the c4 term; w = x1 x x2
        w = [x1(2) * x2(3) - x1(3) * x2(2), x1(3) * x2(1) - x1(1) * x2(3), x1(1) * x2(2) - x1(2) * x2(1)]
        do e = 1, 3
          do a = 1, 3
            v2(a, e) = eps(a, 1, e) * x2(1) + eps(a, 3, e) * x2(3)      ! eps^{ade} x2^d
            v1(a, e) = eps(1, a, e) * x1(1) + eps(3, a, e) * x1(3)      ! eps^{cbe} x1^c  (first index of v1 is b)
          end do
        end do
        do e = 1, 3
          do b = 1, 3
            do a = 1, 3
              k4(a, b, e) = pre(3) * (a1 * a2 * eps(a, b, e) + a1 * e2 * x2(b) * v2(a, e) &
                                      + e1 * a2 * x1(a) * v1(b, e) + e1 * e2 * x1(a) * x2(b) * w(e))
            end do
          end do
        end do
      end if
      do im = 1, nM
        ! ph(:, c): spin components of sum_alpha' Y_alpha' f_alpha' over the input channels of the isospin class c
        ph(:, 1:ncls) = 0.0_dp
        do i = 1, nci
          if (fv(i) /= 0.0_dp) ph(:, clsi(i)) = ph(:, clsi(i)) + yin(:, i, im, ix) * fv(i)
        end do
        ! spin operators on ph; t13: c1 and c3 terms (index pairs l13), t4: c4 term (triples l4)
        t13(:, 1:ncls) = 0.0_dp; t4(:, 1:ncls) = 0.0_dp
        do n = 1, n13
          a = l13(1, n); b = l13(2, n); kk = k13(a, b)
          do c = 1, ncls
            do col = 1, 8
              t13(s12r(col, a, b), c) = t13(s12r(col, a, b), c) + kk * s12v(col, a, b) * ph(col, c)
            end do
          end do
        end do
        if (pre(3) /= 0.0_dp) then
          do n = 1, n4
            a = l4(1, n); b = l4(2, n); e = l4(3, n); kk = k4(a, b, e)
            do c = 1, ncls
              do col = 1, 8
                t4(s123r(col, a, b, e), c) = t4(s123r(col, a, b, e), c) + kk * s123v(col, a, b, e) * ph(col, c)
              end do
            end do
          end do
        end if
        ! isospin operators between the classes, then the projection on the output channels
        do c = 1, ncls
          xi(:, c) = 0.0_dp
          do cp = 1, ncls
            if (iso12(c, cp) /= 0.0_dp) xi(:, c) = xi(:, c) + iso12(c, cp) * t13(:, cp)
            if (iso123(c, cp) /= 0.0_dp) xi(:, c) = xi(:, c) + iso123(c, cp) * t4(:, cp)
          end do
        end do
        do i = 1, nco
          gv(i) = gv(i) + wxg(ix) * dot_product(yout(:, i, im, ix), xi(:, clso(i)))
        end do
      end do
    end do
    fac = 8.0_dp * pi**2 / (twoJ + 1)
    ! the sum contains only M > 0; the terms with -M are equal
    if (.not. opt%checkmode) fac = 2.0_dp * fac
    gv = fac * gv
  end subroutine kernel_point

  !> The coordinate-space matrix V_{alpha alpha'}(r, R) (MeV), alpha = output channel, alpha' = input channel,
  !> for the terms selected by wt(1:3).
  subroutine tnf_coord_matrix(r, bigR, wt, v)
    real(dp), intent(in) :: r, bigR, wt(3)
    real(dp), intent(out) :: v(nco, nci)
    real(dp) :: fv(nci)
    integer :: i
    do i = 1, nci
      fv = 0.0_dp; fv(i) = 1.0_dp
      call kernel_point(r, bigR, wt * cpl(1:3), fv, v(:, i))
    end do
  end subroutine tnf_coord_matrix

  !> fc(nr, ns, nci) -> gc(nr, ns, nco) on the coordinate mesh, with the strengths pre(1:3) of kernel_point.
  subroutine coord_kernel(pre, fc, gc)
    real(dp), intent(in) :: pre(3), fc(nr, ns, nci)
    real(dp), intent(out) :: gc(nr, ns, nco)
    real(dp) :: fv(nci), gv(nco)
    integer :: ir, is
    !$omp parallel do collapse(2) private(ir, is, fv, gv) schedule(dynamic, 16)
    do is = 1, ns
      do ir = 1, nr
        fv = fc(ir, is, :)
        call kernel_point(rg(ir), sg(is), pre, fv, gv)
        gc(ir, is, :) = gv
      end do
    end do
    !$omp end parallel do
  end subroutine coord_kernel

  ! =====================================================================================================
  !  cD term in momentum space
  ! =====================================================================================================

  !> Row of the cD kernel: kd(iq) = K_{alpha alpha'}(q_iq, qp), final spectator momentum q_iq, initial qp, with
  !> <p q alpha|V_D^(3)|p' q' alpha'> = exp(-(p^2 + p'^2)/Lam^2) K_{alpha alpha'}(q, q')   (l = l' = 0),
  !> K = cpl4 /pi^2 * (2/(2J+1)) sum_M int dx  Y^+(z) [ T13 s3^a s1^b + T23 s3^a s2^b ] M^ab(Q) Y(q'^),
  !> Q = q - q', M^ab(Q) = (Q^a Q^b/(Q^2 + M^2) + C delta^ab) exp(-(Q^2 + M^2)/Lam^2), Y: spin-angle functions with
  !> l = 0 (including Y_00 of the pair; the integrals over the two pair directions give the factor (4 pi)^2).
  !> io, ii: output and input channel; qf(n): final spectator momenta in fm^-1.
  subroutine dkernel_row(io, ii, n, qf, qp, kd)
    integer, intent(in) :: io, ii, n
    real(dp), intent(in) :: qf(n), qp
    real(dp), intent(out) :: kd(n)
    real(dp), allocatable :: x(:), w(:)
    real(dp) :: yb(8, twoJ + 1), yk(8), qq(3), q2, ff, ww, mab(3, 3), t1(8), t2(8), s, c1, c2
    integer :: ix, im, twoM, iq, a, b, nn, col, nmm, nxd
    kd = 0.0_dp
    ! selection rules: l = 0 on both sides, parity, isospin
    if (chi(1, ii) /= 0 .or. cho(1, io) /= 0) return
    if (.not. opt%checkmode .and. mod(chi(5, ii) + cho(5, io), 2) /= 0) return
    c1 = iso13(clso(io), clsi(ii)); c2 = iso23(clso(io), clsi(ii))
    if (c1 == 0.0_dp .and. c2 == 0.0_dp) return
    nmm = nM
    nxd = opt%nxD
    allocate (x(nxd), w(nxd))
    call gauleg(nxd, x, w)
    ! yb: final state with the direction of q along z
    do im = 1, nmm
      twoM = mtwo(im)
      call spinang(0, cho(2, io), cho(3, io), cho(5, io), cho(6, io), twoJ, twoM, 1.0_dp, yb(:, im))
    end do
    do ix = 1, nxd
      do im = 1, nmm
        twoM = mtwo(im)
        call spinang(0, chi(2, ii), chi(3, ii), chi(5, ii), chi(6, ii), twoJ, twoM, x(ix), yk)
        do iq = 1, n
          ! qq = Q = q - q' with q along z and q' in the xz plane; mab = M^ab(Q)
          qq = [-qp * sqrt(max(0.0_dp, 1.0_dp - x(ix)**2)), 0.0_dp, qf(iq) - qp * x(ix)]
          q2 = qq(1)**2 + qq(3)**2
          ff = exp(-(q2 + mpi**2) / lam**2); ww = ff / (q2 + mpi**2)
          do b = 1, 3
            do a = 1, 3
              mab(a, b) = qq(a) * qq(b) * ww
            end do
            mab(b, b) = mab(b, b) + Csub * ff
          end do
          ! t1, t2: M^ab sigma_3^a sigma_1^b and M^ab sigma_3^a sigma_2^b on the spin-angle function of the initial state
          t1 = 0.0_dp; t2 = 0.0_dp
          do nn = 1, n13
            a = l13(1, nn); b = l13(2, nn)
            do col = 1, 8
              t1(s31r(col, a, b)) = t1(s31r(col, a, b)) + mab(a, b) * s31v(col, a, b) * yk(col)
              t2(s32r(col, a, b)) = t2(s32r(col, a, b)) + mab(a, b) * s32v(col, a, b) * yk(col)
            end do
          end do
          s = c1 * dot_product(yb(:, im), t1) + c2 * dot_product(yb(:, im), t2)
          kd(iq) = kd(iq) + w(ix) * s
        end do
      end do
    end do
    kd = kd * cpl(4) / pi**2 * 2.0_dp / (twoJ + 1)
    if (.not. opt%checkmode) kd = 2.0_dp * kd
    deallocate (x, w)
  end subroutine dkernel_row

  ! =====================================================================================================
  !  Application
  ! =====================================================================================================

  !> psi_out = V^(3) psi_in.
  subroutine tnf_apply(psi_in, psi_out)
    real(dp), intent(in) :: psi_in(np_s, nq_s, nci)
    real(dp), intent(out) :: psi_out(np_s, nq_s, nco)
    call tnf_apply_terms([1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], psi_in, psi_out)
  end subroutine tnf_apply

  !> psi_out = sum_k wt(k) V_k^(3) psi_in, k = 1 ... 5 for the terms c1, c3, c4, cD, cE (with the constants
  !> given to tnf_init).
  subroutine tnf_apply_terms(wt, psi_in, psi_out)
    real(dp), intent(in) :: wt(5), psi_in(np_s, nq_s, nci)
    real(dp), intent(out) :: psi_out(np_s, nq_s, nco)
    real(dp), allocatable :: fc(:, :, :), gc(:, :, :), tmp(:, :), phq(:, :), acc(:)
    real(dp) :: pre(3), s
    integer :: i, k, ip, iq, io, ii
    if (.not. ready) error stop 'tnf_apply: tnf_init has not been called'
    psi_out = 0.0_dp
    pre = wt(1:3) * cpl(1:3)

    ! ---- two-pion exchange
    if (any(pre /= 0.0_dp)) then
      allocate (fc(nr, ns, nci), gc(nr, ns, nco))
      ! wave function in coordinate space, f(r, R) = i^(l+lam) sum_pq Tp(r, p) psi(p, q) Tq(R, q), one channel per thread
      !$omp parallel do private(i, tmp) schedule(dynamic)
      do i = 1, nci
        allocate (tmp(nr, nq_s))
        tmp = matmul(Tp(:, :, chi(1, i)), psi_in(:, :, i))
        fc(:, :, i) = phi_ph(i) * matmul(tmp, transpose(Tq(:, :, chi(5, i))))
        deallocate (tmp)
      end do
      !$omp end parallel do
      call coord_kernel(pre, fc, gc)
      ! back to the momentum meshes with Bp, Bq
      !$omp parallel do private(i, tmp) schedule(dynamic)
      do i = 1, nco
        allocate (tmp(np_s, ns))
        tmp = matmul(Bp(:, :, cho(1, i)), gc(:, :, i))
        psi_out(:, :, i) = pho_ph(i) * matmul(tmp, transpose(Bq(:, :, cho(5, i))))
        deallocate (tmp)
      end do
      !$omp end parallel do
      deallocate (fc, gc)
    end if

    ! ---- cD term
    if (wt(4) * cpl(4) /= 0.0_dp .and. ndi > 0 .and. ndo > 0) then
      allocate (phq(nq_s, ndi), acc(nq_s))
      ! phq(q', k) = w q'^2 int dp' p'^2 exp(-p'^2/Lam^2) psi(p', q'); the strength cpl(4) is contained in KDtab
      do k = 1, ndi
        do iq = 1, nq_s
          phq(iq, k) = wqm(iq) * qm(iq)**2 * sum(wpm * pm**2 * gp * psi_in(:, iq, dchi(k)))
        end do
      end do
      do i = 1, ndo
        acc = 0.0_dp
        do k = 1, ndi
          acc = acc + matmul(KDtab(:, :, i, k), phq(:, k))
        end do
        do iq = 1, nq_s
          psi_out(:, iq, dcho(i)) = psi_out(:, iq, dcho(i)) + wt(4) * gp * acc(iq)
        end do
      end do
      deallocate (phq, acc)
    end if

    ! ---- cE term: l = lam = 0 on both sides, unit operator in spin space, tau_1.tau_2 in isospin space
    if (wt(5) * cpl(5) /= 0.0_dp) then
      do ii = 1, nci
        if (chi(1, ii) /= 0 .or. chi(5, ii) /= 0) cycle
        ! s: overlap of psi with the regulator exp(-(p^2 + 3 q^2/4)/Lam^2)
        s = 0.0_dp
        do iq = 1, nq_s
          s = s + wqm(iq) * qm(iq)**2 * hq(iq) * sum(wpm * pm**2 * gp * psi_in(:, iq, ii))
        end do
        do io = 1, nco
          if (cho(1, io) /= 0 .or. cho(5, io) /= 0) cycle
          if (cho(2, io) /= chi(2, ii) .or. cho(3, io) /= chi(3, ii) .or. cho(6, io) /= chi(6, ii)) cycle
          if (iso12(clso(io), clsi(ii)) == 0.0_dp) cycle
          ! 1/(4 pi^4) = (2 pi)^-6 (4 pi)^2, the second factor from the angular integrals over four Y_00
          do iq = 1, nq_s
            do ip = 1, np_s
              psi_out(ip, iq, io) = psi_out(ip, iq, io) + wt(5) * cpl(5) * iso12(clso(io), clsi(ii)) &
                                    / (4.0_dp * pi**4) * gp(ip) * hq(iq) * s
            end do
          end do
        end do
      end do
    end if
  end subroutine tnf_apply_terms

  !> ev(k) = <psi|V_k^(3)|psi>, k = 1 ... 5 (c1, c3, c4, cD, cE), with the quadrature of the wave-function mesh.
  !> The input and output channel tables given to tnf_init must be identical.
  subroutine tnf_expect(psi, ev)
    real(dp), intent(in) :: psi(np_s, nq_s, nci)
    real(dp), intent(out) :: ev(5)
    real(dp), allocatable :: vpsi(:, :, :)
    real(dp) :: wt(5)
    integer :: k, i, iq
    if (nci /= nco) error stop 'tnf_expect: input and output channels differ'
    if (any(chi /= cho)) error stop 'tnf_expect: input and output channels differ'
    allocate (vpsi(np_s, nq_s, nco))
    do k = 1, 5
      wt = 0.0_dp; wt(k) = 1.0_dp
      ev(k) = 0.0_dp
      if (cpl(k) == 0.0_dp) cycle
      call tnf_apply_terms(wt, psi, vpsi)
      do i = 1, nci
        do iq = 1, nq_s
          ev(k) = ev(k) + wqm(iq) * qm(iq)**2 * sum(wpm * pm**2 * psi(:, iq, i) * vpsi(:, iq, i))
        end do
      end do
    end do
    deallocate (vpsi)
  end subroutine tnf_expect

  ! =====================================================================================================
  !  Matrix elements between partial-wave momentum states (for tests)
  ! =====================================================================================================

  !> me(io, k) = <p_k q_k alpha_io|V_term^(3)|pp qp alpha_ii> for the two-pion-exchange term iterm = 1, 2, 3
  !> (c1, c3, c4), all output channels, n momentum pairs (p_k, q_k); the radial integrals over the coordinate
  !> mesh of the module with exact Bessel functions (no interpolation of a wave function involved).
  subroutine tnf_me_column(iterm, ii, pp, qp, n, p, q, me)
    integer, intent(in) :: iterm, ii, n
    real(dp), intent(in) :: pp, qp, p(n), q(n)
    real(dp), intent(out) :: me(nco, n)
    real(dp), allocatable :: fc(:, :, :), gc(:, :, :), jp(:, :), jq(:, :)
    real(dp) :: pre(3), jl(0:32)
    integer :: ir, is, io, k, lm, lamm
    if (.not. ready) error stop 'tnf_me_column: tnf_init has not been called'
    allocate (fc(nr, ns, nci), gc(nr, ns, nco))
    pre = 0.0_dp; pre(iterm) = cpl(iterm)
    lm = max(maxval(chi(1, :)), maxval(cho(1, :))); lamm = max(maxval(chi(5, :)), maxval(cho(5, :)))
    allocate (jp(nr, 0:lm), jq(ns, 0:lamm))
    do ir = 1, nr
      call sphbes(lm, pp * rg(ir), jl(0:lm)); jp(ir, :) = jl(0:lm)
    end do
    do is = 1, ns
      call sphbes(lamm, qp * sg(is), jl(0:lamm)); jq(is, :) = jl(0:lamm)
    end do
    ! input state |pp qp alpha_ii> in coordinate space
    fc = 0.0_dp
    do is = 1, ns
      do ir = 1, nr
        fc(ir, is, ii) = phi_ph(ii) * 2.0_dp / pi * jp(ir, chi(1, ii)) * jq(is, chi(5, ii))
      end do
    end do
    call coord_kernel(pre, fc, gc)
    me = 0.0_dp
    ! projection on <p_k q_k alpha_io|
    do k = 1, n
      do ir = 1, nr
        call sphbes(lm, p(k) * rg(ir), jl(0:lm)); jp(ir, :) = jl(0:lm)
      end do
      do is = 1, ns
        call sphbes(lamm, q(k) * sg(is), jl(0:lamm)); jq(is, :) = jl(0:lamm)
      end do
      do io = 1, nco
        do is = 1, ns
          me(io, k) = me(io, k) + wsg(is) * sg(is)**2 * jq(is, cho(5, io)) &
                      * sum(wrg * rg**2 * jp(:, cho(1, io)) * gc(:, is, io))
        end do
        me(io, k) = me(io, k) * pho_ph(io) * 2.0_dp / pi
      end do
    end do
    deallocate (fc, gc, jp, jq)
  end subroutine tnf_me_column

end module tnf_mod
