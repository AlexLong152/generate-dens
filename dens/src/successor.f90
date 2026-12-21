!> Successor step of the inductive construction for a three-nucleon state, eq. (succ) of the notes
!> ../../inductiveApproach/inductiveN.tex, carried out explicitly:  Phi_2 = C(Phi_1, Phi_1).
!>
!> Input  Phi_1^M(x3 | beta): nucleon 3 active, the pair (1,2) as spectator in the states beta = (p12, alpha_2) of the
!>        wave function; it is the array of phi_shell (phi_rho), given by the partial-wave amplitudes psi_alpha3(p12, p3).
!>        Phi_1[beta](x2 | x1): amplitude to find, in the pair state beta, nucleon 2 with x2 and nucleon 1 with x1.  For
!>        plane-wave pair states it consists of Clebsch-Gordan coefficients, a spherical harmonic and delta functions:
!>            <k1 m1 t1, k2 m2 t2 | p12 (l s) j m, t mt> = delta(p12 - |k1 - k2|/2) / p12^2
!>                 <l (m - ms) s ms | j m> Y_{l, m - ms}(direction of k1 - k2) <1/2 m1 1/2 m2 | s ms> <1/2 t1 1/2 t2 | t mt>.
!> Output Phi_2^M(x3, x2 | x1) = sum_beta Phi_1[beta](x2 | x1) Phi_1^M(x3 | beta): the pair of nucleons 2 and 3 active,
!>        nucleon 1 the spectator.  The active pair is expressed in its partial waves (fixed change of basis):
!>
!>   Phi_2^M(p alpha_2 | P, m1 t1) = int dphat sum_{m2 m3 t2 t3} conj <phat; m2 m3; t2 t3 | alpha_2>
!>                                   sum_{alpha_2'} <p12hat; m1 m2; t1 t2 | alpha_2'> Phi_1^M(m3 t3, k3 | a, alpha_2'),
!>
!>   k1 = P,  k2 = p - P/2,  k3 = -p - P/2  (centre-of-mass frame),  p12 = (k1 - k2)/2 = 3P/4 - p/2,  a = |p12|.
!>
!> The result has the layout of phi_shell, th(alpha_2, p, direction of P, m1, M), with the pair (2,3) in the place of
!> (1,2) and nucleon 1 in the place of 3.  For a totally antisymmetric state it equals the array of phi_shell; in a
!> truncated set of pair states beta it differs from it by the truncation (numbers in ../../construct/README.md).
!>
!> mode 1: active pair (2,3), spectator 1 (above).  mode 2: active pair (3,1), spectator 2; equal to mode 1 by the
!> antisymmetry of the pair (1,2).  mode 0: active pair (1,2), spectator 3: no change, reproduces phi_shell (test).
!> The amplitude with the pair ordered (3,2) is -1 times that of mode 1.
!>
!> The sum over beta runs over all pair channels of the wave-function file; the active pair is projected on the
!> labels alpha_2 of wf_channels.  psi is interpolated in both momenta by the tensor product of natural cubic splines;
!> it is zero above the last mesh point of either momentum, and below the first mesh point the first cubic piece is
!> continued.
!> The integral over phat uses a Lebedev-Laikov grid with nomega points.
module successor
  use kinds, only: dp
  use quadrature, only: spline_setup
  use sphere_quad, only: sphere_lebedev, locate
  use angmom_mantle, only: angmom_init, CG, ylm, ylm_table, direction, lmax_y
  use phi_rho, only: wf_t
  implicit none
  private
  public :: succ_t, succ_setup, phi_shell_successor

  real(dp), parameter :: edge_tol = 1.0e-12_dp             !< relative tolerance at the upper end of the momentum meshes

  !> Tables of the successor step for one wave function (succ_setup)
  type succ_t
    integer :: mode = 1, nomega = 0                     !< active pair (see above); points of the grid for phat
    integer :: nch = 0, nb = 0                          !< channels of the wave function; pair states (channel, m12, mt12)
    integer :: lmax12 = 0, lammax = 0                   !< largest l12 (wave function and alpha_2) and lam
    real(dp), allocatable :: g(:, :, :, :)              !< (channel, 4, p12, p3): psi, d2/dp12^2, d2/dp3^2, d4/dp12^2 dp3^2
    ! Phi_1 at a point: F(beta, ms3) = sum fco * Y_{flam, fml}(direction of k3) * psi_{fch}(a, |k3|), entries (n, iM) for
    ! M = +1/2, -1/2 (iM = 1, 2)
    integer :: nf(2) = 0                                !< number of entries for each M
    integer, allocatable :: fch(:, :), fb(:, :), fms(:, :), flam(:, :), fml(:, :) !< channel, beta, ms3, lam, ml3
    real(dp), allocatable :: fco(:, :)                  !< products of Clebsch-Gordan coefficients
    ! Phi_1[beta]: <phat; ma mb; ta tb | beta> = dco * Y_{dl, dml}(phat); indices of m and t: 1 = +1/2, 2 = -1/2
    integer :: nd = 0                                   !< number of entries
    integer, allocatable :: db(:), dma(:), dmb(:), dta(:), dtb(:), dl(:), dml(:)  !< beta, spins, isospins, l, ml
    real(dp), allocatable :: dco(:)                     !< products of Clebsch-Gordan coefficients
    ! projection of the active pair (nucleons a, b) on alpha_2
    integer :: ne = 0                                   !< number of entries
    integer, allocatable :: ea(:), ema(:), emb(:), eta(:), etb(:), ets(:) !< alpha_2, spins, isospins of a, b, isospin of spectator
    complex(dp), allocatable :: ey(:, :)                !< (entry, direction): weight * coefficient * conj(Y)
    real(dp), allocatable :: odir(:, :)                 !< (3, nomega) directions of the relative momentum of the pair
  end type succ_t

contains

  !> Tables for the wave function wf (after wf_channels and wf_splines).  nomega: points of the Lebedev-Laikov grid.
  !> mode: active pair, 0 (1,2), 1 (2,3), 2 (3,1).  sc is read-only afterwards and can be used for any shell and shift.
  subroutine succ_setup(wf, nomega, mode, sc)
    type(wf_t), intent(in) :: wf
    integer, intent(in) :: nomega, mode
    type(succ_t), intent(out) :: sc
    integer :: nbc, ch2b(wf%nch), bl(wf%nch), bs(wf%nch), bj(wf%nch), bt(wf%nch)
    integer, allocatable :: bc(:), bm(:), bmt(:), tb(:), tma(:), tmb(:), tta(:), ttb(:), tl(:), tml(:)
    real(dp), allocatable :: tco(:), octh(:), ophi(:), ow(:), y2(:)
    integer :: k, i, ic, pass, n, mt, m, iM, twoM, ib, m3, mt3, jms, ms3, ml3, lam, twoI, twoT, iq, ja, e
    real(dp) :: co

    if (mode < 0 .or. mode > 2) then
      write (*, '(a)') ' succ_setup: mode 0, 1 or 2'
      error stop 1
    end if
    call angmom_init()
    sc%mode = mode; sc%nomega = nomega; sc%nch = wf%nch
    sc%lmax12 = max(maxval(wf%cl(1:wf%nch)), maxval(wf%c2l(1:wf%nc2))); sc%lammax = maxval(wf%clam(1:wf%nch))
    if (max(sc%lmax12, sc%lammax) > lmax_y) then
      write (*, '(a)') ' succ_setup: orbital angular momentum above lmax_y of angmom'
      error stop 1
    end if

    ! ---- pair channels of the wave function and the pair states beta = (channel, 2 m12, 2 mt12)
    nbc = 0; ch2b = 0
    do k = 1, wf%nch
      ic = 0
      do i = 1, nbc
        if (bl(i) == wf%cl(k) .and. bs(i) == wf%cs(k) .and. bj(i) == wf%cj(k) .and. bt(i) == wf%ct(k)) ic = i
      end do
      if (ic == 0) then
        nbc = nbc + 1; ic = nbc
        bl(ic) = wf%cl(k); bs(ic) = wf%cs(k); bj(ic) = wf%cj(k); bt(ic) = wf%ct(k)
      end if
      ch2b(k) = ic
    end do
    ! beta runs over all pair channels of the file, ordered by mt12 as alpha_2 in wf_channels (first pass: count)
    do pass = 1, 2
      n = 0
      do mt = -2, 2, 2
        do ic = 1, nbc
          if (abs(mt) > 2 * bt(ic) .or. abs(wf%twoMT - mt) /= 1) cycle
          do m = -2 * bj(ic), 2 * bj(ic), 2
            n = n + 1
            if (pass == 2) then
              bc(n) = ic; bm(n) = m; bmt(n) = mt
            end if
          end do
        end do
      end do
      if (pass == 1) allocate (bc(n), bm(n), bmt(n))
    end do
    sc%nb = n

    ! ---- Phi_1 at a point: coefficients of Y_{lam ml3}(k3hat) psi_channel, the same as in phi_shell
    ! first pass: number of entries for each M; vanishing coefficients are left out
    do pass = 1, 2
      do iM = 1, 2
        twoM = 3 - 2 * iM
        n = 0
        do k = 1, wf%nch
          lam = wf%clam(k); twoI = wf%ctwoI(k); twoT = wf%ctwoT(k)
          do ib = 1, sc%nb
            if (bc(ib) /= ch2b(k)) cycle
            m3 = twoM - bm(ib)
            if (abs(m3) > twoI) cycle
            mt3 = wf%twoMT - bmt(ib)
            do jms = 1, 2
              ms3 = 3 - 2 * jms
              ml3 = (m3 - ms3) / 2
              if (abs(ml3) > lam) cycle
              co = cg(2 * bj(bc(ib)), bm(ib), twoI, m3, 1, twoM) * cg(2 * bt(bc(ib)), bmt(ib), 1, mt3, twoT, wf%twoMT) &
                   * cg(2 * lam, 2 * ml3, 1, ms3, twoI, m3)
              if (co == 0.0_dp) cycle
              n = n + 1
              if (pass == 2) then
                sc%fch(n, iM) = k; sc%fb(n, iM) = ib; sc%fms(n, iM) = jms
                sc%flam(n, iM) = lam; sc%fml(n, iM) = ml3
                sc%fco(n, iM) = co
              end if
            end do
          end do
        end do
        sc%nf(iM) = n
      end do
      if (pass == 1) then
        n = maxval(sc%nf)
        allocate (sc%fch(n, 2), sc%fb(n, 2), sc%fms(n, 2), sc%flam(n, 2), sc%fml(n, 2), sc%fco(n, 2))
      end if
    end do

    ! ---- Phi_1[beta]: the pair states beta resolved into two nucleons
    ! at most 2^4 combinations of the spin and isospin projections of the two nucleons for one pair state
    n = 16 * sc%nb
    allocate (tb(n), tma(n), tmb(n), tta(n), ttb(n), tl(n), tml(n), tco(n))
    sc%nd = 0
    do ib = 1, sc%nb
      ic = bc(ib)
      call pair_entries(bl(ic), bs(ic), bj(ic), bt(ic), bm(ib), bmt(ib), ib, sc%nd, tb, tma, tmb, tta, ttb, tl, tml, tco)
    end do
    sc%db = tb(1:sc%nd); sc%dma = tma(1:sc%nd); sc%dmb = tmb(1:sc%nd)
    sc%dta = tta(1:sc%nd); sc%dtb = ttb(1:sc%nd)
    sc%dl = tl(1:sc%nd); sc%dml = tml(1:sc%nd); sc%dco = tco(1:sc%nd)
    deallocate (tb, tma, tmb, tta, ttb, tl, tml, tco)

    ! ---- projection of the active pair on alpha_2, on the grid of directions
    n = 16 * wf%na2
    allocate (tb(n), tma(n), tmb(n), tta(n), ttb(n), tl(n), tml(n), tco(n))
    sc%ne = 0
    do ja = 1, wf%na2
      ic = wf%a2c(ja)
      call pair_entries(wf%c2l(ic), wf%c2s(ic), wf%c2j(ic), wf%c2t(ic), wf%a2m(ja), wf%a2mt(ja), ja, sc%ne, tb, tma, &
        tmb, tta, ttb, &
                        tl, tml, tco)
    end do
    sc%ea = tb(1:sc%ne); sc%ema = tma(1:sc%ne); sc%emb = tmb(1:sc%ne)
    sc%eta = tta(1:sc%ne); sc%etb = ttb(1:sc%ne)
    allocate (sc%ets(sc%ne), sc%ey(sc%ne, nomega), sc%odir(3, nomega), octh(nomega), ophi(nomega), ow(nomega))
    call sphere_lebedev(nomega, sc%odir, octh, ophi, ow)
    do e = 1, sc%ne
      ! isospin of the spectator from M_T - mt12
      sc%ets(e) = (3 - (wf%twoMT - wf%a2mt(sc%ea(e)))) / 2
      do k = 1, nomega
        sc%ey(e, k) = ow(k) * tco(e) * conjg(ylm(tl(e), tml(e), octh(k), ophi(k)))
      end do
    end do
    deallocate (tb, tma, tmb, tta, ttb, tl, tml, tco)

    ! ---- tensor product of natural cubic splines in p12 and p3
    allocate (sc%g(wf%nch, 4, wf%np, wf%nq), y2(wf%np))
    ! second derivatives in p3 from wf_splines; those in p12 are formed here from psi and from the ones in p3
    do k = 1, wf%nch
      do iq = 1, wf%nq
        sc%g(k, 1, :, iq) = wf%psi(:, iq, k)
        call spline_setup(wf%np, wf%pg, wf%psi(:, iq, k), y2)
        sc%g(k, 2, :, iq) = y2
        sc%g(k, 3, :, iq) = wf%y2(iq, :, k)
        call spline_setup(wf%np, wf%pg, wf%y2(iq, :, k), y2)
        sc%g(k, 4, :, iq) = y2
      end do
    end do
  end subroutine succ_setup

  !> Entries <phat; ma mb; ta tb | (l s) j m, t mt> = co * Y_{l ml}(phat) of one pair state, appended to the lists.
  !> m, mt: twice the projections.  Indices ma, mb, ta, tb: 1 = +1/2, 2 = -1/2.  label: number of the pair state, written
  !> to tb; n: length of the lists.
  subroutine pair_entries(l, s, j, t, m, mt, label, n, tb, tma, tmb, tta, ttb, tl, tml, tco)
    integer, intent(in) :: l, s, j, t, m, mt, label
    integer, intent(inout) :: n, tb(:), tma(:), tmb(:), tta(:), ttb(:), tl(:), tml(:)
    real(dp), intent(inout) :: tco(:)
    integer :: ima, imb, ita, itb, ma, mb, ta, tbv, ms2, ml2
    real(dp) :: co
    do ima = 1, 2
      do imb = 1, 2
        ma = 3 - 2 * ima; mb = 3 - 2 * imb; ms2 = ma + mb
        if (abs(ms2) > 2 * s) cycle
        ml2 = m - ms2
        if (abs(ml2) > 2 * l) cycle
        do ita = 1, 2
          do itb = 1, 2
            ta = 3 - 2 * ita; tbv = 3 - 2 * itb
            if (ta + tbv /= mt) cycle
            co = cg(2 * l, ml2, 2 * s, ms2, 2 * j, m) * cg(1, ma, 1, mb, 2 * s, ms2) * cg(1, ta, 1, tbv, 2 * t, mt)
            if (co == 0.0_dp) cycle
            n = n + 1
            tb(n) = label; tma(n) = ima; tmb(n) = imb; tta(n) = ita
            ttb(n) = itb; tl(n) = l; tml(n) = ml2 / 2; tco(n) = co
          end do
        end do
      end do
    end do
  end subroutine pair_entries

  !> Phi_2^M(alpha_2, p; P = r3 * direction + shift, ms) on one shell from the successor step, for both M:
  !> th(alpha_2, p, direction, ms, M), the layout of phi_shell with the M index added.  adir: unit vectors; r3, shift: fm^-1.
  subroutine phi_shell_successor(wf, sc, nang, adir, r3, shift, th)
    type(wf_t), intent(in) :: wf
    type(succ_t), intent(in) :: sc
    integer, intent(in) :: nang
    real(dp), intent(in) :: adir(3, nang), r3, shift(3)
    complex(dp), intent(out) :: th(wf%na2, wf%np, nang, 2, 2)
    real(dp) :: pv(3), rel(3), p12v(3), k3v(3), a, b, c12, f12, c3, f3, hp, hq, wp(2, 2), wq(2, 2), w(4, 2, 2), u(sc%nch)
    complex(dp) :: y12(0:sc%lmax12, -sc%lmax12:sc%lmax12), y3(0:sc%lammax, -sc%lammax:sc%lammax), F(sc%nb, 2), X(2, 2, 2, 2, 2), c
    integer :: jang, ip, k, ipl, iql, i, j, iM, e, jms

    ! directions with points outside the meshes take less time: dynamic schedule.  Every thread writes to its own
    ! directions of th
    !$omp parallel do schedule(dynamic, 1) &
    !$omp   private(jang, ip, k, pv, rel, p12v, k3v, a, b, c12, f12, c3, f3, hp, hq, wp, wq, w, u, y12, y3, F, X, c, &
    !$omp   ipl, iql, i, j, iM, e, jms)
    do jang = 1, nang
      th(:, :, jang, :, :) = (0.0_dp, 0.0_dp)
      pv = r3 * adir(:, jang) + shift
      do ip = 1, wf%np
        ! integral over phat: rel is the relative momentum p of the active pair, pv the momentum P of the spectator
        do k = 1, sc%nomega
          rel = wf%pg(ip) * sc%odir(:, k)
          ! p12v = (k1 - k2)/2 and k3v = k3, the arguments of the wave function
          select case (sc%mode)
          case (0)
            p12v = rel; k3v = pv
          case (1)
            p12v = 0.75_dp * pv - 0.5_dp * rel; k3v = -rel - 0.5_dp * pv
          case default
            p12v = -0.5_dp * rel - 0.75_dp * pv; k3v = rel - 0.5_dp * pv
          end select
          call direction(p12v, a, c12, f12)
          call direction(k3v, b, c3, f3)
          ! psi = 0 above the last mesh point; a point that exceeds it by rounding only is taken at the mesh point
          if (a > wf%pg(wf%np) * (1.0_dp + edge_tol) .or. b > wf%qg(wf%nq) * (1.0_dp + edge_tol)) cycle
          a = min(a, wf%pg(wf%np)); b = min(b, wf%qg(wf%nq))
          call ylm_table(sc%lmax12, c12, f12, y12)
          call ylm_table(sc%lammax, c3, f3, y3)

          ! psi of every channel at (a, b): the spline in p12 has the weights wp, the one in p3 wq, first index: end of the
          ! interval, second: value or second derivative; w(1:4) are their products for the four tables of g
          ipl = locate(wf%np, wf%pg, a); iql = locate(wf%nq, wf%qg, b)
          hp = wf%pg(ipl + 1) - wf%pg(ipl); hq = wf%qg(iql + 1) - wf%qg(iql)
          wp(1, 1) = (wf%pg(ipl + 1) - a) / hp; wp(2, 1) = (a - wf%pg(ipl)) / hp
          wp(:, 2) = (wp(:, 1)**3 - wp(:, 1)) * hp * hp / 6.0_dp
          wq(1, 1) = (wf%qg(iql + 1) - b) / hq; wq(2, 1) = (b - wf%qg(iql)) / hq
          wq(:, 2) = (wq(:, 1)**3 - wq(:, 1)) * hq * hq / 6.0_dp
          do j = 1, 2
            do i = 1, 2
              w(1, i, j) = wp(i, 1) * wq(j, 1); w(2, i, j) = wp(i, 2) * wq(j, 1)
              w(3, i, j) = wp(i, 1) * wq(j, 2); w(4, i, j) = wp(i, 2) * wq(j, 2)
            end do
          end do
          u = 0.0_dp
          do j = 1, 2
            do i = 1, 2
              u = u + w(1, i, j) * sc%g(:, 1, ipl + i - 1, iql + j - 1) + w(2, i, j) * sc%g(:, 2, ipl + i - 1, iql + j - 1) &
                    + w(3, i, j) * sc%g(:, 3, ipl + i - 1, iql + j - 1) + w(4, i, j) * sc%g(:, 4, ipl + i - 1, iql + j - 1)
            end do
          end do

          do iM = 1, 2
            ! Phi_1(m3 t3, k3 | a, beta)
            F = (0.0_dp, 0.0_dp)
            do e = 1, sc%nf(iM)
              F(sc%fb(e, iM), sc%fms(e, iM)) = F(sc%fb(e, iM), sc%fms(e, iM)) &
                                               + sc%fco(e, iM) * u(sc%fch(e, iM)) * y3(sc%flam(e, iM), sc%fml(e, iM))
            end do
            ! sum over beta with Phi_1[beta]: X(m1, m2, m3, t1, t2); t3 follows from M_T
            X = (0.0_dp, 0.0_dp)
            do e = 1, sc%nd
              c = sc%dco(e) * y12(sc%dl(e), sc%dml(e))
              X(sc%dma(e), sc%dmb(e), 1, sc%dta(e), sc%dtb(e)) = X(sc%dma(e), sc%dmb(e), 1, sc%dta(e), sc%dtb(e)) &
                + c * F(sc%db(e), 1)
              X(sc%dma(e), sc%dmb(e), 2, sc%dta(e), sc%dtb(e)) = X(sc%dma(e), sc%dmb(e), 2, sc%dta(e), sc%dtb(e)) &
                + c * F(sc%db(e), 2)
            end do
            ! partial waves of the active pair (a, b) = (1,2), (2,3) or (3,1); jms belongs to the spectator
            select case (sc%mode)
            case (0)
              do e = 1, sc%ne
                do jms = 1, 2
                  th(sc%ea(e), ip, jang, jms, iM) = th(sc%ea(e), ip, jang, jms, iM) &
                                                    + sc%ey(e, k) * X(sc%ema(e), sc%emb(e), jms, sc%eta(e), sc%etb(e))
                end do
              end do
            case (1)
              do e = 1, sc%ne
                do jms = 1, 2
                  th(sc%ea(e), ip, jang, jms, iM) = th(sc%ea(e), ip, jang, jms, iM) &
                                                    + sc%ey(e, k) * X(jms, sc%ema(e), sc%emb(e), sc%ets(e), sc%eta(e))
                end do
              end do
            case default
              do e = 1, sc%ne
                do jms = 1, 2
                  th(sc%ea(e), ip, jang, jms, iM) = th(sc%ea(e), ip, jang, jms, iM) &
                                                    + sc%ey(e, k) * X(sc%emb(e), jms, sc%ema(e), sc%etb(e), sc%ets(e))
                end do
              end do
            end select
          end do
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine phi_shell_successor

end module successor
