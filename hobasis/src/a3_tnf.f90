!> Matrix of the chiral N2LO three-nucleon force (../../tnf/src/tnf_mod.f90) between the antisymmetric oscillator states
!> of the channel J = TWOJ/2, parity PAR (0: +, 1: -), T = 1/2, N <= NMAX:   W(a', a) = 3 <a'| V^(3) |a>   (MeV).
!>
!> Partial waves with j12 <= JTNF.  Two-pion exchange: the matrix V_{alpha' alpha}(r, R) of the module is tabulated on
!> its coordinate mesh and integrated with the oscillator functions (transformed with the Fourier-Bessel matrices of
!> the module).  cD and cE terms: applied in momentum space to the basis functions with l12 = 0.
!> MODE = direct: V^(3) is applied to every antisymmetric state with tnf_apply instead (slow; cross-check).
!>
!>   a3_tnf OMEGA NMAX TWOJ PAR OUT [CE [JTNF [NP [MODE [CFPDIR]]]]]
!>
!> OUT: int32 d; float64 W(d, d); then the trailer that tells what the matrix is:
!>   character(8) 'TNF-par1'; int32 NMAX, TWOJ, PAR, 0; float64 OMEGA, c_E, c_D, Lambda (MeV)
!> Files made before 21 Dec 2026 end after W.  The file is written under the name of part_name (module sysutil) and gets
!> its name when it is complete.
!>
!> OMEGA: oscillator energy hbar omega in MeV.  CE: low-energy constant c_E (-0.38595); the other constants and the
!> cutoff are parameters below.  JTNF: largest j12 (5).  NP: points of each of the two momentum meshes (128).
!> MODE: table (default) or direct.
!>
!> CFPDIR: folder of the antisymmetric states (a3basis; default output/cfp of this folder).  W refers to these states:
!> a program that adds W to other matrices (../../directphi/src/a3_srg_t.f90) must use the same folder.
program a3_tnf
  use, intrinsic :: iso_fortran_env, only: output_unit
  use kinds, only: int32, dp
  use sysutil, only: part_name, rename_file
  use quadrature, only: gauleg
  use fastla, only: mm, tmm
  use ho_lib, only: ho_init, ho_radial
  use pairme, only: hb2m
  use a3basis, only: a3set, a3_build, chan, a3_chan, a3_set_cache
  use tnf_mod, only: tnf_init, tnf_apply, tnf_apply_terms, tnf_coord_matrix, tnf_options, tnf_nr, tnf_ns, tnf_rg, &
      tnf_sg, tp, tq, bp, bq, phi_ph, pho_ph
  use omp_lib, only: omp_get_wtime
  implicit none
  character(400) :: arg, fout, mode
  real(dp) :: omega, ce, pmax, qmax, b12, b3, t0, ph, dev
  real(dp), parameter :: c1 = -1.23_dp, c3 = -4.65_dp, c4 = 3.28_dp, cd = 0.8918_dp, lam = 450.0_dp !< c_i: GeV^-1, lam: MeV
  integer :: nmax, twoJ, par, jtnf, np, nq, nch, g, gp, c, a, i, nm, u, k, lmx, lamx, io, ii, ir, is, n1, n2, n1p
  integer :: nri, nsi, mi, mo, ka, kb
  type(a3set) :: set
  type(chan) :: ch
  integer, allocatable :: gc(:), cl(:), cs(:), cj(:), ct(:), clam(:), ctwoi(:), ctwot(:), cnt(:), lst(:, :)
  real(dp), allocatable :: p(:), wp(:), q(:), wq(:), x(:), wx(:), fp(:, :, :), fq(:, :, :), fpw(:, :, :), fqw(:, :, :)
  real(dp), allocatable :: psi(:, :, :), vpsi(:, :, :), cm(:, :, :), cv(:, :), w(:, :), tmp(:, :), vjj(:, :)
  real(dp), allocatable :: vtab(:, :, :, :), fpr(:, :, :), fqr(:, :, :), bpr(:, :, :), bqr(:, :, :), vr(:, :), &
    xx(:, :, :), yy(:, :, :, :)
  real(dp), allocatable :: t1(:, :), t2(:, :), c2(:, :)
  if (command_argument_count() < 5) error stop 'usage: a3_tnf OMEGA NMAX TWOJ PAR OUT [CE [JTNF [NP [MODE [CFPDIR]]]]]'
  call get_command_argument(1, arg); read (arg, *) omega
  call get_command_argument(2, arg); read (arg, *) nmax
  call get_command_argument(3, arg); read (arg, *) twoJ
  call get_command_argument(4, arg); read (arg, *) par
  call get_command_argument(5, fout)
  ce = -0.38595_dp; jtnf = 5; np = 128; mode = 'table'
  if (command_argument_count() >= 6) then; call get_command_argument(6, arg); read (arg, *) ce; end if
  if (command_argument_count() >= 7) then; call get_command_argument(7, arg); read (arg, *) jtnf; end if
  if (command_argument_count() >= 8) then; call get_command_argument(8, arg); read (arg, *) np; end if
  if (command_argument_count() >= 9) call get_command_argument(9, mode)
  if (command_argument_count() >= 10) then; call get_command_argument(10, arg); call a3_set_cache(arg); end if
  nq = np; nm = nmax / 2
  ! oscillator lengths of p and q in fm; the meshes end 3.2 (in units of 1/b12, 1/b3) above sqrt(2 nmax + 3), the
  ! classical turning point of the highest shell
  b12 = sqrt(2.0_dp * hb2m / omega); b3 = sqrt(1.5_dp * hb2m / omega)
  pmax = (sqrt(2.0_dp * nmax + 3.0_dp) + 3.2_dp) / b12
  qmax = (sqrt(2.0_dp * nmax + 3.0_dp) + 3.2_dp) / b3
  call ho_init()
  call a3_build(set, nmax, min(nmax, (twoJ + 3) / 2), 1, .false.)
  call a3_chan(set, twoJ, par, nmax, ch)
  ! ---- partial waves of the force: gc(g) is the partial wave of the jj state g (0: j12 > jtnf); lst(1:cnt(c), c) are the
  !      jj states of the partial wave c, which differ in n1 and n2 only
  allocate (gc(ch%dj), cl(ch%dj), cs(ch%dj), cj(ch%dj), ct(ch%dj), clam(ch%dj), ctwoi(ch%dj), ctwot(ch%dj)); gc = 0; nch = 0
  do g = 1, ch%dj
    if (ch%j1(g) > jtnf) cycle
    do c = 1, nch
      if (cl(c) == ch%l1(g) .and. cs(c) == ch%s(g) .and. cj(c) == ch%j1(g) .and. clam(c) == ch%l2(g) &
        .and. ctwoi(c) == ch%twoI(g)) gc(g) = c
    end do
    if (gc(g) == 0) then
      nch = nch + 1; gc(g) = nch
      cl(nch) = ch%l1(g); cs(nch) = ch%s(g); cj(nch) = ch%j1(g)
      ct(nch) = ch%t(g); clam(nch) = ch%l2(g)
      ctwoi(nch) = ch%twoI(g); ctwot(nch) = 1
    end if
  end do
  lmx = maxval(cl(1:nch)); lamx = maxval(clam(1:nch))
  allocate (cnt(nch)); cnt = 0
  do g = 1, ch%dj
    if (gc(g) > 0) cnt(gc(g)) = cnt(gc(g)) + 1
  end do
  allocate (lst(maxval(cnt), nch)); cnt = 0
  do g = 1, ch%dj
    if (gc(g) > 0) then
      cnt(gc(g)) = cnt(gc(g)) + 1; lst(cnt(gc(g)), gc(g)) = g
    end if
  end do
  ! ---- momentum mesh and oscillator functions: fp, fq at the mesh points; fpw, fqw times w p^2, w q^2 for integrals
  allocate (p(np), wp(np), q(nq), wq(nq), x(np), wx(np))
  call gauleg(np, x, wx)
  p = 0.5_dp * pmax * (x + 1.0_dp); wp = 0.5_dp * pmax * wx; q = 0.5_dp * qmax * (x + 1.0_dp); wq = 0.5_dp * qmax * wx
  allocate (fp(np, 0:nm, 0:lmx), fq(nq, 0:nm, 0:lamx), fpw(np, 0:nm, 0:lmx), fqw(nq, 0:nm, 0:lamx))
  do i = 1, np
    do k = 0, lmx
      call ho_radial(nm, k, p(i) * b12, fp(i, :, k))
    end do
    do k = 0, lamx
      call ho_radial(nm, k, q(i) * b3, fq(i, :, k))
    end do
    fp(i, :, :) = b12**1.5_dp * fp(i, :, :); fq(i, :, :) = b3**1.5_dp * fq(i, :, :)
    fpw(i, :, :) = wp(i) * p(i)**2 * fp(i, :, :); fqw(i, :, :) = wq(i) * q(i)**2 * fq(i, :, :)
  end do
  write (*, '(a,f7.2,a,i3,a,i2,a,a,a,i6,a,i6)') ' omega =', omega, ' MeV, N <=', nmax, ', J = ', twoJ, '/2', &
    '+-'(par + 1:par + 1), ', antisymmetric states', ch%d, ', jj states', ch%dj
  write (*, '(a,i4,a,i2,a,i4,a,f7.3,a,f7.3,a,a)') ' force:', nch, ' partial waves (j12 <=', jtnf, '), mesh', np, &
    ' Gauss-Legendre points, p <', pmax, ', q <', qmax, ' fm^-1, mode ', trim(mode)
  write (*, '(a,f8.2,a,3f7.3,a,f8.4,a,f10.6)') ' Lambda =', lam, ' MeV, c1 c3 c4', c1, c3, c4, ', cD', cd, ', cE', ce
  write (*, '(a,es9.2)') ' norm of the oscillator functions n = nmax/2, l = 0 on the mesh, deviation from 1:', &
    max(abs(sum(fpw(:, nm, 0) * fp(:, nm, 0)) - 1.0_dp), abs(sum(fqw(:, nm, 0) * fq(:, nm, 0)) - 1.0_dp))
  t0 = omp_get_wtime()
  ! the same partial waves on both sides; 2 M_T = -1 is arbitrary: the force is an isospin scalar, its matrix does not
  ! depend on M_T
  call tnf_init(lam, c1, c3, c4, cd, ce, np, p, wp, nq, q, wq, nch, cl(1:nch), cs(1:nch), cj(1:nch), ct(1:nch), &
    clam(1:nch), ctwoi(1:nch), ctwot(1:nch), &
                nch, cl(1:nch), cs(1:nch), cj(1:nch), ct(1:nch), clam(1:nch), ctwoi(1:nch), ctwot(1:nch), -1, &
                options=tnf_options(twoJ=twoJ))
  write (*, '(a,f8.1,a)') ' force initialised in', omp_get_wtime() - t0, ' s'; flush (output_unit)
  allocate (psi(np, nq, nch), vpsi(np, nq, nch), w(ch%d, ch%d))

  if (trim(mode) == 'direct') then
    allocate (cm(0:nm, 0:nm, nch), cv(ch%dj, ch%d), tmp(np, 0:nm))
    ! ---- V^(3) applied to every antisymmetric state a: cv(g, a) = <jj state g| V^(3) |a>
    cv = 0.0_dp
    do a = 1, ch%d
      cm = 0.0_dp
      do g = 1, ch%dj
        if (gc(g) > 0) cm(ch%n1(g), ch%n2(g), gc(g)) = ch%B(g, a)
      end do
      ! psi_c(p, q) = sum_{n1 n2} cm(n1, n2, c) phi_{n1 l}(p) phi_{n2 lam}(q)
      !$omp parallel do private(c, tmp)
      do c = 1, nch
        tmp = matmul(fp(:, :, cl(c)), cm(:, :, c))
        psi(:, :, c) = matmul(tmp, transpose(fq(:, :, clam(c))))
      end do
      !$omp end parallel do
      call tnf_apply(psi, vpsi)
      ! projection of V^(3) psi onto the oscillator functions
      !$omp parallel do private(c, tmp)
      do c = 1, nch
        tmp = matmul(vpsi(:, :, c), fqw(:, :, clam(c)))
        cm(:, :, c) = matmul(transpose(fpw(:, :, cl(c))), tmp(:, 0:nm))
      end do
      !$omp end parallel do
      do g = 1, ch%dj
        if (gc(g) > 0) cv(g, a) = cm(ch%n1(g), ch%n2(g), gc(g))
      end do
    end do
    call tmm(ch%B, cv, w)
  else
    ! ---- two-pion exchange: table of V(r, R) and integrals with the oscillator functions.
    !      vtab(alpha', alpha, r, R) in MeV holds the sum of the c1, c3 and c4 terms (weights 1, 1, 1)
    nri = tnf_nr; nsi = tnf_ns
    allocate (vtab(nch, nch, nri, nsi))
    !$omp parallel do collapse(2) private(ir, is) schedule(dynamic, 16)
    do is = 1, nsi
      do ir = 1, nri
        call tnf_coord_matrix(tnf_rg(ir), tnf_sg(is), [1.0_dp, 1.0_dp, 1.0_dp], vtab(:, :, ir, is))
      end do
    end do
    !$omp end parallel do
    write (*, '(a,i4,a,i4,a,f8.1,a,es10.3,a)') ' table of V(r, R) on', nri, ' x', nsi, ' points:', &
      omp_get_wtime() - t0, ' s; largest element', maxval(abs(vtab)), ' MeV'
    flush (output_unit)
    allocate (fpr(nri, 0:nm, 0:lmx), fqr(nsi, 0:nm, 0:lamx), bpr(0:nm, nri, 0:lmx), bqr(0:nm, nsi, 0:lamx))
    ! oscillator functions in coordinate space (fpr, fqr) and the integrals over r, R and p, q that lead back to n1, n2
    ! (bpr, bqr).  bpr fpr and bqr fqr must be unit matrices for the states with 2 n + l <= nmax: test of the meshes
    dev = 0.0_dp
    do k = 0, lmx
      fpr(:, :, k) = matmul(Tp(:, :, k), fp(:, :, k)); bpr(:, :, k) = matmul(transpose(fpw(:, :, k)), Bp(:, :, k))
      allocate (c2(0:nm, 0:nm)); c2 = matmul(bpr(:, :, k), fpr(:, :, k))
      do i = 0, (nmax - k) / 2
        c2(i, i) = c2(i, i) - 1.0_dp
      end do
      dev = max(dev, maxval(abs(c2(0:(nmax - k) / 2, 0:(nmax - k) / 2)))); deallocate (c2)
    end do
    do k = 0, lamx
      fqr(:, :, k) = matmul(Tq(:, :, k), fq(:, :, k)); bqr(:, :, k) = matmul(transpose(fqw(:, :, k)), Bq(:, :, k))
      allocate (c2(0:nm, 0:nm)); c2 = matmul(bqr(:, :, k), fqr(:, :, k))
      do i = 0, (nmax - k) / 2
        c2(i, i) = c2(i, i) - 1.0_dp
      end do
      dev = max(dev, maxval(abs(c2(0:(nmax - k) / 2, 0:(nmax - k) / 2)))); deallocate (c2)
    end do
    write (*, '(a,es9.2)') ' oscillator functions transformed to coordinate space and back: max deviation from the unit matrix', dev
    ! <g'|V|g> = ph sum_{r R} bpr(n1', r) bqr(n2', R) V_{alpha' alpha}(r, R) fpr(r, n1) fqr(R, n2).  Every pair (io, ii)
    ! fills its own elements of the shared vjj; the work arrays are allocated once per thread
    allocate (vjj(ch%dj, ch%dj)); vjj = 0.0_dp
    !$omp parallel private(ii, io, vr, xx, yy, t1, t2, is, n1, n1p, n2, mi, mo, ka, kb, g, gp, ph)
    allocate (vr(nri, nsi), xx(0:nm, 0:nm, nsi), yy(0:nm, 0:nm, 0:nm, 0:nm), t1(nri, 0:nm), t2(nsi, 0:nm))
    !$omp do collapse(2) schedule(dynamic)
    do ii = 1, nch
      do io = 1, nch
        vr = vtab(io, ii, :, :)
        if (maxval(abs(vr)) == 0.0_dp) cycle
        ! largest n1 + n2 of the incoming (mi) and of the outgoing (mo) partial wave
        mi = (nmax - cl(ii) - clam(ii)) / 2; mo = (nmax - cl(io) - clam(io)) / 2
        ! sum over r: xx(n1', n1, R)
        do is = 1, nsi
          do n1 = 0, mi
            t1(:, n1) = vr(:, is) * fpr(:, n1, cl(ii))
          end do
          xx(0:mo, 0:mi, is) = matmul(bpr(0:mo, :, cl(io)), t1(:, 0:mi))
        end do
        ! sum over R, only for n1 + n2 <= mi and n1' + n2' <= mo
        do n1 = 0, mi
          do n1p = 0, mo
            do n2 = 0, mi - n1
              t2(:, n2) = xx(n1p, n1, :) * fqr(:, n2, clam(ii))
            end do
            yy(n1p, 0:mo - n1p, n1, 0:mi - n1) = matmul(bqr(0:mo - n1p, :, clam(io)), t2(:, 0:mi - n1))
          end do
        end do
        ! phases i^(l + lam) and (-i)^(l' + lam') of the transformation to coordinate space and back; the product is real
        ph = pho_ph(io) * phi_ph(ii)
        do ka = 1, cnt(ii)
          g = lst(ka, ii)
          do kb = 1, cnt(io)
            gp = lst(kb, io)
            vjj(gp, g) = ph * yy(ch%n1(gp), ch%n2(gp), ch%n1(g), ch%n2(g))
          end do
        end do
      end do
    end do
    !$omp end do
    deallocate (vr, xx, yy, t1, t2)
    !$omp end parallel
    deallocate (vtab)
    write (*, '(a,f8.1,a)') ' two-pion exchange between the jj states:', omp_get_wtime() - t0, ' s'; flush (output_unit)
    ! ---- cD and cE terms: contact between the nucleons 1 and 2, so l12 = 0 on both sides.  They are applied to the
    !      function of every jj state g with l12 = 0, and the result is projected onto the jj states gp
    allocate (tmp(np, 0:nm), c2(0:nm, 0:nm))
    do ii = 1, nch
      if (cl(ii) /= 0) cycle
      do ka = 1, cnt(ii)
        g = lst(ka, ii)
        psi = 0.0_dp
        do i = 1, nq
          psi(:, i, ii) = fp(:, ch%n1(g), 0) * fq(i, ch%n2(g), clam(ii))
        end do
        call tnf_apply_terms([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp], psi, vpsi)
        do io = 1, nch
          if (cl(io) /= 0) cycle
          tmp = matmul(vpsi(:, :, io), fqw(:, :, clam(io)))
          c2 = matmul(transpose(fpw(:, :, 0)), tmp)
          do kb = 1, cnt(io)
            gp = lst(kb, io)
            vjj(gp, g) = vjj(gp, g) + c2(ch%n1(gp), ch%n2(gp))
          end do
        end do
      end do
    end do
    write (*, '(a,f8.1,a,es9.2)') ' cD and cE terms:', omp_get_wtime() - t0, &
      ' s; asymmetry of the matrix between the jj states', maxval(abs(vjj - transpose(vjj)))
    ! from the jj states to the antisymmetric states: B^T V B
    allocate (cv(ch%dj, ch%d))
    call mm(vjj, ch%B, cv)
    call tmm(ch%B, cv, w)
  end if
  ! V^(1), V^(2) and V^(3) have equal matrix elements between antisymmetric states
  w = 3.0_dp * w
  write (*, '(a,es10.3,a,es9.2,a,f12.6,a)') ' W: largest element', maxval(abs(w)), ' MeV, asymmetry', &
    maxval(abs(w - transpose(w))), ', W(1,1) =', w(1, 1), ' MeV'
  open (newunit=u, file=part_name(fout), access='stream', form='unformatted', status='replace', action='write')
  write (u) int(ch%d, int32); write (u) w
  write (u) 'TNF-par1', int([nmax, twoJ, par, 0], int32), omega, ce, cd, lam
  close (u)
  call rename_file(part_name(fout), fout)
  write (*, '(a,a,a,f9.1,a)') ' wrote ', trim(fout), ' (', omp_get_wtime() - t0, ' s)'
end program a3_tnf
