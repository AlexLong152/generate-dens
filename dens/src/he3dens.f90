!> Amplitudes Phi_1, Phi_2 and transition densities rho_1, rho_2 of a three-nucleon bound state from its
!> partial-wave wave function (file format: ../SPEC.md, Sec. 4).  Equations of the notes inductiveN.tex:
!>
!>   eq. (uncoupled):  Phi_2^M(p12 alpha_2 | p3v, ms3 mt3) = Phi_1^M(ms3 mt3 | p3v; p12 alpha_2)
!>                     = sum over the spectator partial waves of psi_alpha3(p12, |p3v|) times the couplings,
!>   eq. (A3a):        rho_1^{M'M}(ms3', ms3, mt3; q) = sum_alpha2 int dp12 p12^2 int d^3p3
!>                         conj Phi_1^{M'}(ms3' mt3 | p3 + 2q/3; p12 alpha_2)  Phi_1^M(ms3 mt3 | p3; p12 alpha_2),
!>   eq. (A3b):        rho_2^{M'M}(alpha_2' p12', alpha_2 p12; q) = sum_ms3 int d^3p3
!>                         conj Phi_2^{M'}(p12' alpha_2' | p3, ms3 mt3)  Phi_2^M(p12 alpha_2 | p3 + q/3, ms3 mt3).
!>
!>   K = 1 part of the one-nucleon density (GMNP (2.27)): the integrand of (A3a) times the spherical component kappa
!>   of the vector p3 - k/3 (momentum of the active nucleon before the interaction; k = omega along z).
!>
!> Both densities are normalised to the norm of the wave function at q = 0 (no binomial factor), as the
!> downloaded density files are.  q = k - k' with k along z and k' in the xz-plane.
!> The p3 integration is done shell by shell on its own mesh; psi is interpolated in p3 with cubic splines.
!> Radial mesh: Gauss-Legendre with the map of the kernel code (TRNS).  Directions: Lebedev-Laikov grid (nleb > 0)
!> or product grid (nleb = 0, nth x nph).  Meshes of the results in ../VALIDATION.md: rho_1 20 + 6 radial points, 12 x 24
!> angles; rho_2 and the stored Phi_2 20 + 6 points, 8 x 16 angles (the defaults below are finer in the radial mesh).
!>
!> The amplitudes on one shell and the contributions of a shell to the densities are computed by the routines of
!> phi_rho.f90, which constructPhi and constructRho (../construct) use as well; here nothing is kept between shells.
program he3dens
  use kinds
  use quadrature
  use angmom
  use phi_rho
  use omp_lib
  implicit none

  ! ---- input
  character(len=500) :: nmlfile = '', wffile = '', outfile = 'output/dens.bin', phifile = ''
  real(dp) :: omega_fm = 0.6682157984_dp, theta_rad = 1.046848485_dp     ! kinematics of the 132 MeV, 60 deg files
  integer :: jdens = 2                      ! pair partial waves j12 <= jdens in alpha_2
  integer :: np3a = 28, np3b = 8            ! p3 integration mesh (mapping of the kernel code)
  real(dp) :: p3a = 1.0_dp, p3b = 4.0_dp, p3c = 10.0_dp
  integer :: nleb = 0                       ! directions of p3: Lebedev-Laikov grid with nleb points, or, for nleb = 0,
  integer :: nth = 12, nph = 24             ! the product grid (Gauss-Legendre in cos(theta), equidistant in phi)
  logical :: write_rho2 = .true.
  logical :: rho2_diag = .true.             ! diagonal sums of rho_2 also when the matrix is not written
  integer :: l12max = 99, l3max = 99, lsummax = 99, twoTmax = 99    ! channels of the wave function that are used:
                                            ! l12 <= l12max, l3 <= l3max, l12 + l3 <= lsummax, 2T <= twoTmax
  namelist /dens/ wffile, outfile, phifile, omega_fm, theta_rad, jdens, np3a, np3b, p3a, p3b, p3c, nleb, nth, nph, write_rho2, &
    rho2_diag, l12max, l3max, lsummax, twoTmax

  type(wf_t) :: wf

  ! ---- meshes
  integer :: np3, nang
  real(dp), allocatable :: p3g(:), wp3(:), adir(:, :), acth(:), aphi(:), aw(:)

  ! ---- work
  complex(dp), allocatable :: th0(:, :, :, :, :), thA(:, :, :, :, :), thB(:, :, :, :, :)   ! (alpha_2, p12, angle, ms3, M)
  real(dp), allocatable :: r2(:, :, :, :), av(:, :), bv(:, :)
  complex(dp) :: r1(2, 2, 2, 2, 2)                 ! (ms3', ms3, mt3, M', M)
  complex(dp) :: r1k(-1:1, 2, 2, 2, 2, 2)          ! K = 1: (kappa, ms3', ms3, mt3, M', M)
  complex(dp), allocatable :: sphk(:, :)
  real(dp) :: qv(3), qabs, zero3(3), wsh, t0, t1, im2max, tr2(-1:1, 2, 2), nrm(2), nrmj(0:20)
  integer :: ios, k, i, ip3, iM, iMp, n, u, nfile
  logical :: need2

  ! ------------------------------------------------------------------ input
  call angmom_init()
  call get_command_argument(1, nmlfile)
  open (newunit=u, file=trim(nmlfile), status='old', action='read', iostat=ios)
  if (ios /= 0) stop 'usage: he3dens input.nml   (namelist &dens ... /)'
  read (u, nml=dens, iostat=ios)
  if (ios /= 0) stop 'cannot read namelist &dens'
  close (u)

  call wf_read(wffile, wf, ios, l12max, l3max, lsummax, twoTmax, nfile)
  if (ios /= 0) stop 'cannot open the wave-function file'
  if (wf%nch < nfile) write (*, '(a,i4,a,i4,a,4i4)') ' channels kept:', wf%nch, ' of', nfile, '   (l12max, l3max, lsummax, twoTmax) =', &
    l12max, l3max, lsummax, twoTmax
  need2 = write_rho2 .or. rho2_diag

  qv = omega_fm * [-sin(theta_rad), 0.0_dp, 1.0_dp - cos(theta_rad)]
  qabs = sqrt(sum(qv * qv)); zero3 = 0.0_dp

  write (*, '(a)') ' he3dens: Phi and densities from a partial-wave wave function'
  write (*, '(a,a)') ' wave function         : ', trim(wffile)
  write (*, '(a,i3,a,i4,a,i4,a,i4)') ' 2 M_T =', wf%twoMT, '   np =', wf%np, '   nq =', wf%nq, '   channels =', wf%nch
  write (*, '(a,4f12.5)') ' E, <T>, <V_NN>, <V_3N> (MeV) :', wf%ebind, wf%ekin, wf%evnn, wf%ev3n
  write (*, '(a,f10.4,a,f9.4,a)') ' omega =', omega_fm * hbarc, ' MeV,  theta =', theta_rad * 180.0_dp / pi, ' deg'
  write (*, '(a,3f11.6,a,f10.7,a)') ' q = k - k''            :', qv, '  fm^-1,  |q| =', qabs, ' fm^-1'

  ! norm of the wave function, total and by j12
  nrmj = 0.0_dp
  do k = 1, wf%nch
    do i = 1, wf%nq
      nrmj(wf%cj(k)) = nrmj(wf%cj(k)) + wf%wqg(i) * wf%qg(i)**2 * sum(wf%wpg * wf%pg**2 * wf%psi(:, i, k)**2)
    end do
  end do
  write (*, '(a,f12.8)') ' norm of the wave function (all channels of the file) :', sum(nrmj)
  write (*, '(a,7f11.7)') ' norm in channels with j12 <= 0, 1, ...               :', (sum(nrmj(0:i)), i=0, min(6, maxval(wf%cj(1:wf%nch))))

  ! ------------------------------------------------------------------ pair channels and alpha_2
  call wf_channels(wf, jdens)
  n = wf%na2 * wf%np
  write (*, '(a,i3,a,i4,a,i5,a,i7)') ' densities for j12 <=', jdens, ':  pair channels', wf%nc2, ',  alpha_2', wf%na2, ',  rows', n

  ! ------------------------------------------------------------------ meshes and splines
  np3 = np3a + np3b
  allocate (p3g(np3), wp3(np3))
  call radial_mesh(np3a, np3b, p3a, p3b, p3c, p3g, wp3)
  nang = merge(nleb, nth * nph, nleb > 0)
  allocate (adir(3, nang), acth(nang), aphi(nang), aw(nang))
  if (nleb > 0) then
    call sphere_lebedev(nleb, adir, acth, aphi, aw)
    write (*, '(a,i4,a,f6.2,a,i4,a)') ' p3 integration        :', np3, ' points up to', p3c, ' fm^-1;  Lebedev-Laikov grid,', nleb, ' directions'
  else
    call sphere_grid(nth, nph, adir, acth, aphi, aw)
    write (*, '(a,i4,a,f6.2,a,i3,a,i3,a)') ' p3 integration        :', np3, ' points up to', p3c, ' fm^-1;  angles', nth, ' x', nph, ''
  end if
  call wf_splines(wf)

  allocate (th0(wf%na2, wf%np, nang, 2, 2), thA(wf%na2, wf%np, nang, 2, 2), thB(wf%na2, wf%np, nang, 2, 2))
  if (write_rho2) then
    allocate (r2(n, n, 2, 2), av(4 * nang, n), bv(4 * nang, n))
    r2 = 0.0_dp
  end if
  r1 = (0.0_dp, 0.0_dp); r1k = (0.0_dp, 0.0_dp); tr2 = 0.0_dp; nrm = 0.0_dp; im2max = 0.0_dp
  allocate (sphk(-1:1, nang))
  if (len_trim(phifile) > 0) then
    open (newunit=u, file=trim(phifile), access='stream', form='unformatted', status='replace')
    write (u) wf%twoMT, wf%np, wf%na2, wf%nc2, np3, nang
    write (u) wf%pg, wf%wpg, p3g, wp3, adir, aw
    write (u) wf%c2l(1:wf%nc2), wf%c2s(1:wf%nc2), wf%c2j(1:wf%nc2), wf%c2t(1:wf%nc2), wf%a2c, wf%a2m, wf%a2mt
    close (u)
  end if

  ! ------------------------------------------------------------------ loop over the p3 shells
  t0 = omp_get_wtime()
  do ip3 = 1, np3
    do iM = 1, 2
      call phi_shell(wf, nang, adir, p3g(ip3), zero3, iM, th0(:, :, :, :, iM))
      if (need2) call phi_shell(wf, nang, adir, p3g(ip3), qv / 3.0_dp, iM, thA(:, :, :, :, iM))
      if (qabs > 0.0_dp) then
        call phi_shell(wf, nang, adir, p3g(ip3), 2.0_dp * qv / 3.0_dp, iM, thB(:, :, :, :, iM))
      else
        thB(:, :, :, :, iM) = th0(:, :, :, :, iM)
      end if
    end do
    wsh = wp3(ip3) * p3g(ip3)**2
    call k1_components(nang, adir, p3g(ip3), omega_fm, sphk)
    if (len_trim(phifile) > 0) then
      open (newunit=u, file=trim(phifile), access='stream', form='unformatted', status='old', position='append')
      write (u) th0
      close (u)
    end if
    ! rho_1 (A3a), norm, and the diagonal sums of rho_2 (A3b)
    call rho1_shell(wf, nang, aw, sphk, wsh, th0, thA, thB, need2, r1, r1k, tr2, nrm)
    ! rho_2 (A3b): real part accumulated; the imaginary part is monitored on a sample of elements
    if (write_rho2) then
      call rho2_shell(wf, nang, aw, wsh, th0, thA, r2, av, bv)
      im2max = max(im2max, rho2_imag_shell(wf, nang, aw, wsh, th0, thA))
    end if
    if (ip3 == 1 .or. mod(ip3, 6) == 0 .or. ip3 == np3) then
      t1 = omp_get_wtime()
      write (*, '(a,i4,a,i4,a,f9.1,a)') '   shell', ip3, ' of', np3, '   elapsed', t1 - t0, ' s'
    end if
  end do

  ! ------------------------------------------------------------------ results
  write (*, '(a,2f13.9)') ' norm of Phi_2 on the p3 mesh (M = +1/2, -1/2)        :', nrm
  write (*, '(a)') ' rho_1 (A3a), sum over ms3 of the diagonal, divided by 2J+1:'
  write (*, '(a,f12.8,a,f12.8)') '   proton  f1bp =', 0.5_dp * real(r1(1, 1, 1, 1, 1) + r1(2, 2, 1, 1, 1) + r1(1, 1, 1, 2, 2) + r1(2, 2, 1, 2, 2), dp), &
    '      neutron f1bn =', 0.5_dp * real(r1(1, 1, 2, 1, 1) + r1(2, 2, 2, 1, 1) + r1(1, 1, 2, 2, 2) + r1(2, 2, 2, 2, 2), dp)
  write (*, '(a)') ' rho_2 (A3b), diagonal sums divided by 2J+1:'
  write (*, '(a,f12.8,a,f12.8,a,f12.8)') '   np      f2bnp =', 0.5_dp * (tr2(0, 1, 1) + tr2(0, 2, 2)), '     pp f2bpp =', &
    0.5_dp * (tr2(1, 1, 1) + tr2(1, 2, 2)), '     nn f2bnn =', 0.5_dp * (tr2(-1, 1, 1) + tr2(-1, 2, 2))
  write (*, '(a,es10.2)') ' largest imaginary part of sampled rho_2 elements      :', im2max
  write (*, '(a)') ' rho_1^{M''M}(ms3'', ms3, mt3):   M''  M  mt3   (ms3'',ms3) = (+,+)  (+,-)  (-,+)  (-,-)   [real, imaginary]'
  do iMp = 1, 2
    do iM = 1, 2
      do i = 1, 2
        write (*, '(3x,3i4,4(2x,2f11.7))') 3 - 2 * iMp, 3 - 2 * iM, 3 - 2 * i, r1(1, 1, i, iMp, iM), r1(1, 2, i, iMp, iM), &
          r1(2, 1, i, iMp, iM), r1(2, 2, i, iMp, iM)
      end do
    end do
  end do

  open (newunit=u, file=trim(outfile), access='stream', form='unformatted', status='replace')
  write (u) wf%twoMT, wf%np, wf%na2, wf%nc2, jdens, merge(1, 0, write_rho2)
  write (u) omega_fm, theta_rad, qv
  write (u) wf%pg, wf%wpg
  write (u) wf%c2l(1:wf%nc2), wf%c2s(1:wf%nc2), wf%c2j(1:wf%nc2), wf%c2t(1:wf%nc2)
  write (u) wf%a2c, wf%a2m, wf%a2mt
  write (u) r1
  write (u) r1k
  if (write_rho2) write (u) r2
  close (u)
  write (*, '(a,a)') ' written: ', trim(outfile)

end program he3dens
