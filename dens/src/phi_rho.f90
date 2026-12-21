!> Building blocks for the amplitudes Phi and the densities rho_1, rho_2 of a three-nucleon bound state, used by
!> construct_mod (../../construct) and, for the type wf_t, by the module successor:
!>   - the partial-wave wave function, its pair channels and the labels alpha_2 = (l12 s12 j12 t12; m12, mt12);
!>   - eq. (uncoupled):  Phi_2^M(p12 alpha_2 | p3v, ms3 mt3) = Phi_1^M(ms3 mt3 | p3v; p12 alpha_2) on one shell |p3|;
!>   - the contribution of one shell to rho_1 (eq. A3a, with its K = 1 part) and to rho_2 (eq. A3b).
!> The names (uncoupled), (A3a), (A3b) are those of ../../construct/README.md; the formulas are written at phi_shell,
!> rho1_shell and rho2_shell.  Conventions: ../../SPEC.md.  Arrays th(alpha_2, p12, direction, ms3, M), in phi_shell for
!> one M: index 1 = +1/2, 2 = -1/2.
module phi_rho
  use kinds, only: dp, ci
  use quadrature, only: spline_setup
  use sphere_quad, only: locate, spline_eval
  use angmom_mantle, only: CG, ylm, direction
  implicit none

  private
  public :: wf_read, wf_channels, wf_splines, phi_shell, k1_components, rho1_shell, rho2_shell, wf_t

  !> Wave function with its meshes and channels (wf_read), the pair channels and labels alpha_2 (wf_channels), and splines
  type wf_t
    integer :: twoMT = 0, np = 0, nq = 0, nch = 0                  !< 2 M_T; points of p12, p3; channels
    real(dp) :: ebind = 0.0_dp, ekin = 0.0_dp, evnn = 0.0_dp, ev3n = 0.0_dp !< energy and expectation values of the file, MeV
    real(dp), allocatable :: pg(:), wpg(:), qg(:), wqg(:)          !< meshes of p12 and p3 (fm^-1) with their weights
    real(dp), allocatable :: psi(:, :, :)                          !< psi(p12, p3, channel), fm^3
    real(dp), allocatable :: ps(:, :, :), y2(:, :, :)              !< (p3, p12, channel): values, second derivatives in p3
    integer, allocatable :: cl(:), cs(:), cj(:), ct(:), clam(:), ctwoI(:), ctwoT(:)   !< channels of the wave function
    integer, allocatable :: ch2c(:)                                !< channel -> pair channel (0: not used)
    integer :: nc2 = 0, na2 = 0                                    !< numbers of pair channels and of labels alpha_2
    integer, allocatable :: c2l(:), c2s(:), c2j(:), c2t(:)         !< (nc2): pair channels l, s, j, t
    integer, allocatable :: a2c(:), a2m(:), a2mt(:)                !< (na2) alpha_2: pair channel, 2 m12, 2 mt12
  end type wf_t

contains

  !> Read a wave-function file of the Faddeev solver (SPEC Sec. 4) and keep the channels with l12 <= l12max,
  !> l3 <= l3max, l12 + l3 <= lsummax, 2T <= twoTmax.  ios /= 0: the file could not be opened.  nfile: channels in the file.
  subroutine wf_read(wffile, wf, ios, l12max, l3max, lsummax, twoTmax, nfile)
    character(len=*), intent(in) :: wffile
    type(wf_t), intent(out) :: wf
    integer, intent(out) :: ios, nfile
    integer, intent(in) :: l12max, l3max, lsummax, twoTmax
    integer :: u, k, nkeep
    nfile = 0
    open (newunit=u, file=trim(wffile), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) return
    read (u) wf%twoMT, wf%np, wf%nq, wf%nch
    read (u) wf%ebind, wf%ekin, wf%evnn, wf%ev3n
    allocate (wf%pg(wf%np), wf%wpg(wf%np), wf%qg(wf%nq), wf%wqg(wf%nq), wf%psi(wf%np, wf%nq, wf%nch))
    allocate (wf%cl(wf%nch), wf%cs(wf%nch), wf%cj(wf%nch), wf%ct(wf%nch), wf%clam(wf%nch), wf%ctwoI(wf%nch), wf%ctwoT(wf%nch), &
              wf%ch2c(wf%nch))
    read (u) wf%pg, wf%wpg, wf%qg, wf%wqg
    read (u) wf%cl, wf%cs, wf%cj, wf%ct, wf%clam, wf%ctwoI, wf%ctwoT
    read (u) wf%psi
    close (u)
    nfile = wf%nch
    ! the channels that pass the cuts are moved to the front of the lists
    nkeep = 0
    do k = 1, wf%nch
      if (wf%cl(k) > l12max .or. wf%clam(k) > l3max .or. wf%cl(k) + wf%clam(k) > lsummax .or. wf%ctwoT(k) > twoTmax) cycle
      nkeep = nkeep + 1
      wf%cl(nkeep) = wf%cl(k); wf%cs(nkeep) = wf%cs(k); wf%cj(nkeep) = wf%cj(k); wf%ct(nkeep) = wf%ct(k)
      wf%clam(nkeep) = wf%clam(k); wf%ctwoI(nkeep) = wf%ctwoI(k); wf%ctwoT(nkeep) = wf%ctwoT(k)
      wf%psi(:, :, nkeep) = wf%psi(:, :, k)
    end do
    wf%nch = nkeep
  end subroutine wf_read

  !> Pair channels with j12 <= jdens and the labels alpha_2, ordered by mt12: blocks of equal mt12 are contiguous.
  !> pauli_forbidden_pairs = .true. appends the pair states that violate the Pauli principle, (-1)^(l+s+t) = +1, to
  !> the pair channels and to alpha_2.  They are needed when a state that is not antisymmetric in the nucleons of the
  !> projected pair is expanded (successor step applied to U^dagger(12) Psi, ../../srg); for an antisymmetric state
  !> their amplitudes vanish.
  subroutine wf_channels(wf, jdens, pauli_forbidden_pairs)
    type(wf_t), intent(inout) :: wf
    integer, intent(in) :: jdens
    logical, intent(in) :: pauli_forbidden_pairs
    integer :: k, i, ic, pass, n, mt, m, jj, ss, ll, tt, nmax
    ! upper limit for the number of pair channels, including the forbidden ones
    nmax = wf%nch + 8 * (min(jdens, maxval(wf%cj(1:wf%nch))) + 2)
    allocate (wf%c2l(nmax), wf%c2s(nmax), wf%c2j(nmax), wf%c2t(nmax))
    wf%nc2 = 0
    ! pair channels with j12 <= jdens in the order of the file, each once
    do k = 1, wf%nch
      if (wf%cj(k) > jdens) cycle
      ic = 0
      do i = 1, wf%nc2
        if (wf%c2l(i) == wf%cl(k) .and. wf%c2s(i) == wf%cs(k) .and. wf%c2j(i) == wf%cj(k) .and. wf%c2t(i) == wf%ct(k)) ic = i
      end do
      if (ic == 0) then
        wf%nc2 = wf%nc2 + 1
        wf%c2l(wf%nc2) = wf%cl(k); wf%c2s(wf%nc2) = wf%cs(k); wf%c2j(wf%nc2) = wf%cj(k); wf%c2t(wf%nc2) = wf%ct(k)
      end if
    end do
    if (pauli_forbidden_pairs) then
      do jj = 0, min(jdens, maxval(wf%cj(1:wf%nch)))
        do ss = 0, 1
          do ll = abs(jj - ss), jj + ss
            do tt = 0, 1
              if (mod(ll + ss + tt, 2) /= 0) cycle
              wf%nc2 = wf%nc2 + 1
              wf%c2l(wf%nc2) = ll; wf%c2s(wf%nc2) = ss; wf%c2j(wf%nc2) = jj; wf%c2t(wf%nc2) = tt
            end do
          end do
        end do
      end do
    end if
    ! pair channel of every channel of the wave function; 0 stays for j12 > jdens
    wf%ch2c = 0
    do k = 1, wf%nch
      do i = 1, wf%nc2
        if (wf%c2l(i) == wf%cl(k) .and. wf%c2s(i) == wf%cs(k) .and. wf%c2j(i) == wf%cj(k) &
          .and. wf%c2t(i) == wf%ct(k)) wf%ch2c(k) = i
      end do
    end do
    ! alpha_2 = (pair channel, m12) for mt12 = -1, 0, 1 (first pass: count); |mt12| <= t12, and the third nucleon has
    ! mt3 = M_T - mt12 = +-1/2
    do pass = 1, 2
      n = 0
      do mt = -2, 2, 2
        do ic = 1, wf%nc2
          if (abs(mt) > 2 * wf%c2t(ic)) cycle
          if (abs(wf%twoMT - mt) /= 1) cycle
          do m = -2 * wf%c2j(ic), 2 * wf%c2j(ic), 2
            n = n + 1
            if (pass == 2) then
              wf%a2c(n) = ic; wf%a2m(n) = m; wf%a2mt(n) = mt
            end if
          end do
        end do
      end do
      if (pass == 1) then
        wf%na2 = n
        allocate (wf%a2c(n), wf%a2m(n), wf%a2mt(n))
      end if
    end do
  end subroutine wf_channels

  !> Natural cubic splines in p3 for every channel and p12 point.
  subroutine wf_splines(wf)
    type(wf_t), intent(inout) :: wf
    integer :: k, ip
    allocate (wf%ps(wf%nq, wf%np, wf%nch), wf%y2(wf%nq, wf%np, wf%nch))
    !$omp parallel do private(k, ip)
    do k = 1, wf%nch
      do ip = 1, wf%np
        wf%ps(:, ip, k) = wf%psi(ip, 1:wf%nq, k)
        call spline_setup(wf%nq, wf%qg, wf%ps(:, ip, k), wf%y2(:, ip, k))
      end do
    end do
    !$omp end parallel do
  end subroutine wf_splines

  !> Phi^M(alpha_2, p12; p3v = r3 * direction + shift, ms3) on one shell, eq. (uncoupled):
  !>   sum over the channels of <j12 m12 I m3|1/2 M> <t12 mt12 1/2 mt3|T M_T> <lam ml3 1/2 ms3|I m3> Y_{lam ml3}(p3v^)
  !>   psi(p12, |p3v|),   m3 = M - m12, mt3 = M_T - mt12, ml3 = m3 - ms3.
  !> iM = 1, 2: M = +1/2, -1/2.  adir: unit vectors; r3, shift in fm^-1.  Zero where |p3v| exceeds the mesh of psi.
  subroutine phi_shell(wf, nang, adir, r3, shift, iM, th)
    type(wf_t), intent(in) :: wf
    integer, intent(in) :: nang, iM
    real(dp), intent(in) :: adir(3, nang), r3, shift(3)
    complex(dp), intent(out) :: th(wf%na2, wf%np, nang, 2)
    real(dp) :: v(3), r, cth, ph, val(wf%np), co
    complex(dp) :: y
    integer :: jang, kk, jc, lam, twoI, twoT, twoM, ja, jms, ms3, m3, ml3, mt3, klo, jp
    ! the projections m, mt and M are doubled in this routine
    twoM = 3 - 2 * iM
    !$omp parallel do private(jang, v, r, cth, ph, klo, kk, jc, lam, twoI, twoT, val, jp, ja, m3, mt3, jms, ms3, ml3, co, y)
    do jang = 1, nang
      th(:, :, jang, :) = (0.0_dp, 0.0_dp)
      v = r3 * adir(:, jang) + shift
      call direction(v, r, cth, ph)
      if (r > wf%qg(wf%nq)) cycle
      klo = locate(wf%nq, wf%qg, r)
      do kk = 1, wf%nch
        jc = wf%ch2c(kk)
        if (jc == 0) cycle
        lam = wf%clam(kk); twoI = wf%ctwoI(kk); twoT = wf%ctwoT(kk)
        ! spline in p3 for all p12
        do jp = 1, wf%np
          val(jp) = spline_eval(wf%nq, wf%qg, wf%ps(:, jp, kk), wf%y2(:, jp, kk), klo, r)
        end do
        do ja = 1, wf%na2
          if (wf%a2c(ja) /= jc) cycle
          m3 = twoM - wf%a2m(ja)
          if (abs(m3) > twoI) cycle
          mt3 = wf%twoMT - wf%a2mt(ja)
          do jms = 1, 2
            ms3 = 3 - 2 * jms
            ml3 = (m3 - ms3) / 2
            if (abs(ml3) > lam) cycle
            co = cg(2 * wf%c2j(jc), wf%a2m(ja), twoI, m3, 1, twoM) * cg(2 * wf%c2t(jc), wf%a2mt(ja), 1, mt3, twoT, wf%twoMT) &
                 * cg(2 * lam, 2 * ml3, 1, ms3, twoI, m3)
            if (co == 0.0_dp) cycle
            y = ylm(lam, ml3, cth, ph)
            th(ja, :, jang, jms) = th(ja, :, jang, jms) + co * y * val
          end do
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine phi_shell

  !> Spherical components kappa = -1, 0, 1 of p3 - k/3 on one shell (k = omega along z), for the K = 1 part of rho_1.  It is
  !> the momentum of nucleon 3 in a nucleus of total momentum -k.
  subroutine k1_components(nang, adir, r3, omega_fm, sphk)
    integer, intent(in) :: nang
    real(dp), intent(in) :: adir(3, nang), r3, omega_fm
    complex(dp), intent(out) :: sphk(-1:1, nang)
    real(dp) :: avec(3)
    integer :: iang
    do iang = 1, nang
      avec = r3 * adir(:, iang) - [0.0_dp, 0.0_dp, omega_fm / 3.0_dp]
      sphk(0, iang) = avec(3)
      sphk(1, iang) = -(avec(1) + ci * avec(2)) / sqrt(2.0_dp)
      sphk(-1, iang) = (avec(1) - ci * avec(2)) / sqrt(2.0_dp)
    end do
  end subroutine k1_components

  !> One shell of rho_1, eq. (A3a):  r1(ms3', ms3, mt3, M', M) += wsh sum conj thB^{M'}(ms3') th0^M(ms3), with
  !> th0 at p3 (incoming) and thB at p3 + 2q/3 (outgoing); r1k(kappa, ...) the same times sphk(kappa) (K = 1 part);
  !> nrm(M) the norm of th0.  With diag2 also the diagonal sums of rho_2 by mt12, tr2(mt12, M', M), from thA at p3 + q/3
  !> (thA is not referenced otherwise).  mt3 index 1 = proton.  wsh = weight of the shell times p3^2.
  subroutine rho1_shell(wf, nang, aw, sphk, wsh, th0, thA, thB, diag2, r1, r1k, tr2, nrm)
    type(wf_t), intent(in) :: wf
    integer, intent(in) :: nang
    real(dp), intent(in) :: aw(nang), wsh
    complex(dp), intent(in) :: sphk(-1:1, nang)
    complex(dp), intent(in) :: th0(wf%na2, wf%np, nang, 2, 2), thA(wf%na2, wf%np, nang, 2, 2), thB(wf%na2, wf%np, nang, 2, 2)
    logical, intent(in) :: diag2
    complex(dp), intent(inout) :: r1(2, 2, 2, 2, 2), r1k(-1:1, 2, 2, 2, 2, 2)
    real(dp), intent(inout) :: tr2(-1:1, 2, 2), nrm(2)
    integer :: iM, iMp, ia, ip, i, ims, k, kap
    do iM = 1, 2
      do ia = 1, wf%na2
        do ip = 1, wf%np
          nrm(iM) = nrm(iM) + wsh * wf%wpg(ip) * wf%pg(ip)**2 &
            * sum(aw * (abs(th0(ia, ip, :, 1, iM))**2 + abs(th0(ia, ip, :, 2, iM))**2))
        end do
      end do
      do iMp = 1, 2
        ! the reduction gives every thread its own copy of r1, r1k, tr2; i = 1, 2 for a proton or neutron as nucleon 3
        !$omp parallel do private(ia, i, ip, ims, k, kap) reduction(+:r1, r1k, tr2)
        do ia = 1, wf%na2
          i = (3 - (wf%twoMT - wf%a2mt(ia))) / 2
          do ip = 1, wf%np
            do ims = 1, 2
              do k = 1, 2
                r1(k, ims, i, iMp, iM) = r1(k, ims, i, iMp, iM) + wsh * wf%wpg(ip) * wf%pg(ip)**2 &
                                         * sum(aw * conjg(thB(ia, ip, :, k, iMp)) * th0(ia, ip, :, ims, iM))
                do kap = -1, 1
                  r1k(kap, k, ims, i, iMp, iM) = r1k(kap, k, ims, i, iMp, iM) + wsh * wf%wpg(ip) * wf%pg(ip)**2 &
                                                 * sum(aw * sphk(kap, :) * conjg(thB(ia, ip, :, k, iMp)) * th0(ia, ip, :, ims, iM))
                end do
              end do
              if (diag2) tr2(wf%a2mt(ia) / 2, iMp, iM) = tr2(wf%a2mt(ia) / 2, iMp, iM) + wsh * wf%wpg(ip) * wf%pg(ip)**2 &
                * real(sum(aw * conjg(th0(ia, ip, :, ims, iMp)) * thA(ia, ip, :, ims, iM)), dp)
            end do
          end do
        end do
        !$omp end parallel do
      end do
    end do
  end subroutine rho1_shell

  !> One shell of rho_2, eq. (A3b), real part:  r2(row', row, M', M) += wsh sum conj th0^{M'}(row') thA^M(row) over the
  !> directions and ms3, with th0 at p3 (outgoing) and thA at p3 + q/3 (incoming); row = (alpha_2 - 1) * np + p12 index;
  !> only between equal mt12.  av, bv: work space (4 nang, na2 * np).
  subroutine rho2_shell(wf, nang, aw, wsh, th0, thA, r2, av, bv)
    type(wf_t), intent(in) :: wf
    integer, intent(in) :: nang
    real(dp), intent(in) :: aw(nang), wsh
    complex(dp), intent(in) :: th0(wf%na2, wf%np, nang, 2, 2), thA(wf%na2, wf%np, nang, 2, 2)
    real(dp), intent(inout) :: r2(wf%na2 * wf%np, wf%na2 * wf%np, 2, 2)
    real(dp), intent(inout) :: av(4 * nang, wf%na2 * wf%np), bv(4 * nang, wf%na2 * wf%np)
    integer :: n, np, iM, iMp, row, rowp, col, ia, ip, iang, ims
    np = wf%np; n = wf%na2 * np
    ! av holds real and imaginary part of th0 times the weights, bv those of thA, for both ms3 one after the other, so that
    ! av . bv = sum Re(conj(th0) thA)
    do iMp = 1, 2
      do iM = 1, 2
        !$omp parallel do private(row, ia, ip, iang, ims)
        do row = 1, n
          ia = (row - 1) / np + 1; ip = row - (ia - 1) * np
          do ims = 1, 2
            do iang = 1, nang
              av((ims - 1) * 2 * nang + iang, row) = wsh * aw(iang) * real(th0(ia, ip, iang, ims, iMp), dp)
              av((ims - 1) * 2 * nang + nang + iang, row) = wsh * aw(iang) * aimag(th0(ia, ip, iang, ims, iMp))
              bv((ims - 1) * 2 * nang + iang, row) = real(thA(ia, ip, iang, ims, iM), dp)
              bv((ims - 1) * 2 * nang + nang + iang, row) = aimag(thA(ia, ip, iang, ims, iM))
            end do
          end do
        end do
        !$omp end parallel do
        !$omp parallel do private(col, rowp) schedule(dynamic, 8)
        do col = 1, n
          do rowp = 1, n
            ! the third nucleon keeps its isospin projection, so that mt12' = mt12
            if (wf%a2mt((rowp - 1) / np + 1) /= wf%a2mt((col - 1) / np + 1)) cycle
            r2(rowp, col, iMp, iM) = r2(rowp, col, iMp, iM) + dot_product(av(:, rowp), bv(:, col))
          end do
        end do
        !$omp end parallel do
      end do
    end do
  end subroutine rho2_shell

end module phi_rho
