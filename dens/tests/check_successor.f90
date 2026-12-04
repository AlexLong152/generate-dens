!> Checks of the successor step (src/successor.f90); make check-successor [WF=wave-function file] [JDENS=j].
!> JDENS: the active pair is projected on the partial waves with j <= JDENS (default: all of the file); the sum over
!> the pair states beta always runs over all channels of the file.
!>   1. ylm_table against ylm;
!>   2. mode 0 (no change of the active pair) against phi_shell: tests the tables of Phi_1 and Phi_1[beta];
!>   3. mode 2 (pair (3,1)) against mode 1 (pair (2,3)): equal by the antisymmetry of the pair (1,2) alone;
!>   4. a totally antisymmetric state that is complete in two channels (s waves, Gaussian): mode 1 must reproduce
!>      phi_shell; the state with the other relative sign of the two channels is not antisymmetric and must not;
!>   5. the wave function of the file: norms of Phi from phi_shell (classic) and from the successor (inductive) and of
!>      their difference on a reduced mesh of the spectator momentum, for several grids of the inner integral.
program check_successor
  use kinds
  use quadrature
  use angmom
  use phi_rho
  use successor
  use omp_lib
  implicit none
  character(len=600) :: wffile
  character(len=20) :: arg
  integer :: jdens = 99
  type(wf_t) :: wf, wm
  type(succ_t) :: sc, sc2
  integer, parameter :: nr = 13, nd = 26, nlist = 5
  integer, parameter :: nomega(nlist) = [110, 194, 302, 434, 590]
  real(dp) :: p3(nr), w3(nr), dir(3, nd), cth(nd), phi(nd), wang(nd), shift(3), zero3(3), d, dmax, big, t0, x, ph, sgn
  real(dp) :: ncl, nin, ndf, nprev, ovl
  complex(dp), allocatable :: tc(:, :, :, :, :), ti(:, :, :, :, :), t2(:, :, :, :, :), tprev(:, :, :, :, :, :), tall(:, :, :, :, :, :)
  complex(dp) :: yt(0:lmax_y, -lmax_y:lmax_y)
  integer :: ios, nfile, i, l, m, iM, il, ir, isign, k

  call get_command_argument(1, wffile)
  if (command_argument_count() > 1) then
    call get_command_argument(2, arg); read (arg, *) jdens
  end if
  call angmom_init()
  zero3 = 0.0_dp

  ! ---- 1
  dmax = 0.0_dp
  do i = 1, 200
    x = cos(0.37_dp * i + 0.11_dp); ph = modulo(1.9_dp * i, 6.283185307179586_dp) - 3.141592653589793_dp
    call ylm_table(lmax_y, x, ph, yt)
    do l = 0, lmax_y
      do m = -l, l
        dmax = max(dmax, abs(yt(l, m) - ylm(l, m, x, ph)))
      end do
    end do
  end do
  write (*, '(a,i0,a,es9.2)') ' 1. ylm_table against ylm, l <= ', lmax_y, ', 200 directions: max difference', dmax

  call wf_read(wffile, wf, ios, 99, 99, 99, 99, nfile)
  if (ios /= 0) then
    write (*, '(a,a)') ' cannot open ', trim(wffile); stop 1
  end if
  call wf_channels(wf, jdens)
  call wf_splines(wf)
  write (*, '(a,a)') ' wave function: ', trim(wffile)
  write (*, '(a,i0,a,i0,a,i0,a,i0,a,i0)') ' channels ', wf%nch, ', alpha_2 ', wf%na2, ', p12 ', wf%np, ', p3 ', wf%nq, ', 2 M_T ', wf%twoMT
  call radial_mesh(10, 3, 1.0_dp, 4.0_dp, 10.0_dp, p3, w3)
  call sphere_lebedev(nd, dir, cth, phi, wang)
  allocate (tc(wf%na2, wf%np, nd, 2, 2), ti(wf%na2, wf%np, nd, 2, 2), t2(wf%na2, wf%np, nd, 2, 2))

  ! ---- 2
  shift = [0.11_dp, -0.07_dp, 0.23_dp]
  call succ_setup(wf, 110, 0, sc)
  write (*, '(a,i0,a,i0,a,i0,a,i0,a,i0)') ' pair states beta ', sc%nb, ';  terms: Phi_1 ', sc%nf(1), ' and ', sc%nf(2), ', Phi_1[beta] ', sc%nd, &
    ', projection ', sc%ne
  dmax = 0.0_dp; big = 0.0_dp
  do ir = 3, 9, 3
    do iM = 1, 2
      call phi_shell(wf, nd, dir, p3(ir), shift, iM, tc(:, :, :, :, iM))
    end do
    call phi_shell_successor(wf, sc, nd, dir, p3(ir), shift, ti)
    dmax = max(dmax, maxval(abs(ti - tc))); big = max(big, maxval(abs(tc)))
  end do
  write (*, '(a,es9.2,a,es9.2)') ' 2. mode 0 against phi_shell, 3 shells, shifted: max difference', dmax, ' of', big

  ! ---- 3
  call succ_setup(wf, 110, 1, sc)
  call succ_setup(wf, 110, 2, sc2)
  dmax = 0.0_dp; big = 0.0_dp
  do ir = 3, 9, 3
    call phi_shell_successor(wf, sc, nd, dir, p3(ir), shift, ti)
    call phi_shell_successor(wf, sc2, nd, dir, p3(ir), shift, t2)
    dmax = max(dmax, maxval(abs(ti - t2))); big = max(big, maxval(abs(ti)))
  end do
  write (*, '(a,es9.2,a,es9.2)') ' 3. mode 2 against mode 1, 3 shells, shifted: max difference', dmax, ' of', big

  ! ---- 4
  do isign = 1, 2
    sgn = real(3 - 2 * isign, dp)
    call model(wf, sgn, wm)
    call succ_setup(wm, 302, 1, sc)
    deallocate (tc, ti)
    allocate (tc(wm%na2, wm%np, nd, 2, 2), ti(wm%na2, wm%np, nd, 2, 2))
    ncl = 0.0_dp; nin = 0.0_dp; ndf = 0.0_dp
    do ir = 1, nr
      do iM = 1, 2
        call phi_shell(wm, nd, dir, p3(ir), zero3, iM, tc(:, :, :, :, iM))
      end do
      call phi_shell_successor(wm, sc, nd, dir, p3(ir), zero3, ti)
      call norms(wm, tc, ti, w3(ir) * p3(ir)**2, ncl, nin, ndf, ovl)
    end do
    write (*, '(a,sp,f4.0,ss,a,f11.8,a,f11.8,a,es9.2)') ' 4. Gaussian model, relative sign', sgn, ': norm classic', ncl / 2.0_dp, ', inductive', &
      nin / 2.0_dp, ', norm^2 of the difference', ndf / 2.0_dp
  end do
  deallocate (tc, ti)

  ! ---- 5
  allocate (tc(wf%na2, wf%np, nd, 2, 2), ti(wf%na2, wf%np, nd, 2, 2), tprev(wf%na2, wf%np, nd, 2, 2, nr), tall(wf%na2, wf%np, nd, 2, 2, nr))
  write (*, '(a)') ' 5. wave function of the file, 13 x 26 points of the spectator momentum; norms summed over M and divided by 2'
  write (*, '(a)') '    inner grid   classic      inductive    difference   change from the previous grid   seconds   (norms squared)'
  do il = 1, nlist
    call succ_setup(wf, nomega(il), 1, sc)
    ncl = 0.0_dp; nin = 0.0_dp; ndf = 0.0_dp; nprev = 0.0_dp
    t0 = omp_get_wtime()
    do ir = 1, nr
      do iM = 1, 2
        call phi_shell(wf, nd, dir, p3(ir), zero3, iM, tc(:, :, :, :, iM))
      end do
      call phi_shell_successor(wf, sc, nd, dir, p3(ir), zero3, tall(:, :, :, :, :, ir))
      call norms(wf, tc, tall(:, :, :, :, :, ir), w3(ir) * p3(ir)**2, ncl, nin, ndf, ovl)
      if (il > 1) then
        d = 0.0_dp; x = 0.0_dp; ph = 0.0_dp
        call norms(wf, tprev(:, :, :, :, :, ir), tall(:, :, :, :, :, ir), w3(ir) * p3(ir)**2, d, x, nprev, ph)
      end if
    end do
    t0 = omp_get_wtime() - t0
    write (*, '(4x,i6,4x,f11.8,2x,f11.8,2x,es10.3,6x,es10.3,18x,f7.1)') nomega(il), ncl / 2.0_dp, nin / 2.0_dp, ndf / 2.0_dp, nprev / 2.0_dp, t0
    tprev = tall
  end do
  k = 0

contains

  !> Weighted sums over one shell: |classic|^2, |inductive|^2, |inductive - classic|^2 and Re <classic|inductive>.
  subroutine norms(w, a, b, wsh, na, nb, ndiff, ov)
    type(wf_t), intent(in) :: w
    complex(dp), intent(in) :: a(:, :, :, :, :), b(:, :, :, :, :)
    real(dp), intent(in) :: wsh
    real(dp), intent(inout) :: na, nb, ndiff, ov
    integer :: ja, jp, js, jM
    real(dp) :: f
    do jM = 1, 2
      do js = 1, 2
        do jp = 1, w%np
          f = wsh * w%wpg(jp) * w%pg(jp)**2
          do ja = 1, w%na2
            na = na + f * sum(wang * abs(a(ja, jp, :, js, jM))**2)
            nb = nb + f * sum(wang * abs(b(ja, jp, :, js, jM))**2)
            ndiff = ndiff + f * sum(wang * abs(b(ja, jp, :, js, jM) - a(ja, jp, :, js, jM))**2)
            ov = ov + f * real(sum(wang * conjg(a(ja, jp, :, js, jM)) * b(ja, jp, :, js, jM)), dp)
          end do
        end do
      end do
    end do
  end subroutine norms

  !> Two s-wave channels with the spatial function exp(-0.9 (p^2 + 3 q^2 / 4)), which is invariant under permutations,
  !> on the meshes of w:  (l s j t; lam I; T) = (0 0 0 1; 0 1/2; 1/2) and (0 1 1 0; 0 1/2; 1/2) with amplitudes
  !> 1/sqrt(2) and sgn/sqrt(2), normalised to 1.
  subroutine model(w, sgn, v)
    type(wf_t), intent(in) :: w
    real(dp), intent(in) :: sgn
    type(wf_t), intent(out) :: v
    integer :: jp, jq
    real(dp) :: nrm
    v%twoMT = w%twoMT; v%np = w%np; v%nq = w%nq; v%nch = 2
    v%pg = w%pg; v%wpg = w%wpg; v%qg = w%qg; v%wqg = w%wqg
    allocate (v%psi(v%np, v%nq, 2), v%cl(2), v%cs(2), v%cj(2), v%ct(2), v%clam(2), v%ctwoI(2), v%ctwoT(2), v%ch2c(2))
    v%cl = 0; v%cs = [0, 1]; v%cj = [0, 1]; v%ct = [1, 0]; v%clam = 0; v%ctwoI = 1; v%ctwoT = 1
    nrm = 0.0_dp
    do jq = 1, v%nq
      do jp = 1, v%np
        v%psi(jp, jq, 1) = exp(-0.9_dp * (v%pg(jp)**2 + 0.75_dp * v%qg(jq)**2))
        nrm = nrm + v%wpg(jp) * v%pg(jp)**2 * v%wqg(jq) * v%qg(jq)**2 * v%psi(jp, jq, 1)**2
      end do
    end do
    v%psi(:, :, 1) = v%psi(:, :, 1) / sqrt(2.0_dp * nrm)
    v%psi(:, :, 2) = sgn * v%psi(:, :, 1)
    call wf_channels(v, 99)
    call wf_splines(v)
  end subroutine model

end program check_successor
