!> Deuteron benchmark of the transformation back (Sec. II of the supplement of arXiv:2512.15454):
!>
!>   srg_deuteron POTFILE_BARE POTFILE_EVOLVED UFILE [TABLE]
!>
!> Solves the 3S1-3D1 block with the bare and with the evolved potential on the mesh of the files, applies
!> U_lambda^T to the evolved wave function and compares it with the bare one.  TABLE: p, psi_S, psi_D (fm^3/2) of the
!> bare, the evolved and the back-transformed wave function, normalised to int dp p^2 (psi_S^2 + psi_D^2) = 1.
program srg_deuteron
  use kinds
  implicit none
  real(dp), parameter :: mnuc = 938.918_dp, hb2m = hbarc**2 / mnuc
  character(512) :: f0, fs, fu, ftab
  integer :: npts, n, i, info, lwork, u
  real(dp) :: lambda, pd0, pds, pdb, sgn, dmax, big
  real(dp), allocatable :: p(:), w(:), f(:), v0(:, :), vs(:, :), um(:, :), h(:, :), e(:), work(:), c0(:), cs(:), cb(:), t(:)

  call get_command_argument(1, f0); call get_command_argument(2, fs); call get_command_argument(3, fu)
  ftab = ''
  if (command_argument_count() >= 4) call get_command_argument(4, ftab)
  call read_u(fu)
  n = 2 * npts
  allocate (v0(n, n), vs(n, n), h(n, n), e(n), c0(n), cs(n), cb(n), t(n), f(npts))
  f = p * sqrt(w)
  t(1:npts) = p**2; t(npts + 1:n) = p**2
  call read_block(f0, v0); call read_block(fs, vs)
  lwork = 8 * n; allocate (work(lwork))
  call hmat(v0); call dsyev('V', 'U', n, h, n, e, work, lwork, info); c0 = h(:, 1)
  write (*, '(a,f9.4,a)') ' lambda = ', lambda, ' fm^-1'
  write (*, '(a,f14.8,a)') ' bare potential:     E_d = ', hb2m * e(1), ' MeV'
  call hmat(vs); call dsyev('V', 'U', n, h, n, e, work, lwork, info); cs = h(:, 1)
  write (*, '(a,f14.8,a)') ' evolved potential:  E_d = ', hb2m * e(1), ' MeV'
  if (c0(1) < 0.0_dp) c0 = -c0
  if (cs(1) < 0.0_dp) cs = -cs
  cb = matmul(transpose(um), cs)                       ! chi_0 = U^T chi_lambda
  sgn = sign(1.0_dp, dot_product(cb, c0)); cb = sgn * cb
  pd0 = sum(c0(npts + 1:n)**2); pds = sum(cs(npts + 1:n)**2); pdb = sum(cb(npts + 1:n)**2)
  write (*, '(a,3f12.8)') ' D-state probability: bare, evolved, evolved and transformed back: ', pd0, pds, pdb
  write (*, '(a,2f18.14)') ' norm of the back-transformed wave function, overlap with the bare one: ', sum(cb**2), dot_product(cb, c0)
  big = 0.0_dp; dmax = 0.0_dp
  do i = 1, npts
    big = max(big, abs(c0(i) / f(i)), abs(c0(npts + i) / f(i)))
    dmax = max(dmax, abs(cb(i) - c0(i)) / f(i), abs(cb(npts + i) - c0(npts + i)) / f(i))
  end do
  write (*, '(a,es10.3,a,es10.3,a,es10.3)') ' max |psi_back - psi_bare| = ', dmax, ' of ', big, ' fm^3/2;  for the evolved one without the transformation: ', &
    maxval(abs(cs - c0) / [f, f])
  if (len_trim(ftab) > 0) then
    open (newunit=u, file=trim(ftab), status='replace', action='write')
    write (u, '(a)') '# p (fm^-1), psi_S, psi_D: bare; evolved; evolved and transformed back'
    do i = 1, npts
      write (u, '(f12.6,6es18.9)') p(i), c0(i) / f(i), c0(npts + i) / f(i), cs(i) / f(i), cs(npts + i) / f(i), cb(i) / f(i), cb(npts + i) / f(i)
    end do
    close (u)
    write (*, '(a,a)') ' table: ', trim(ftab)
  end if

contains

  subroutine hmat(v)
    real(dp), intent(in) :: v(n, n)
    integer :: ii, jj
    do jj = 1, n
      do ii = 1, n
        h(ii, jj) = f(mod(ii - 1, npts) + 1) * v(ii, jj) * f(mod(jj - 1, npts) + 1) / hb2m
      end do
      h(jj, jj) = h(jj, jj) + t(jj)
    end do
    h = 0.5_dp * (h + transpose(h))
  end subroutine hmat

  subroutine read_block(fname, v)
    character(*), intent(in) :: fname
    real(dp), intent(out) :: v(:, :)
    integer :: uu, np_, nb, k, hdr(7), nn
    real(dp), allocatable :: pf(:), tmp(:, :)
    logical :: found
    open (newunit=uu, file=trim(fname), access='stream', form='unformatted', status='old', action='read')
    read (uu) np_
    allocate (pf(np_)); read (uu) pf
    if (np_ /= npts .or. maxval(abs(pf - p)) > 1.0e-9_dp) stop 'mesh of the potential file differs from that of the U file'
    read (uu) nb
    found = .false.
    do k = 1, nb
      read (uu) hdr
      nn = hdr(5) * np_
      allocate (tmp(nn, nn)); read (uu) tmp
      if (hdr(1) == 1 .and. hdr(2) == 1 .and. hdr(3) == 0 .and. hdr(6) == 0) then
        v = tmp; found = .true.
      end if
      deallocate (tmp)
    end do
    close (uu)
    if (.not. found) stop '3S1-3D1 block not found'
  end subroutine read_block

  subroutine read_u(fname)
    character(*), intent(in) :: fname
    integer :: uu, nb, k, hdr(7), nn
    real(dp), allocatable :: tmp(:, :)
    open (newunit=uu, file=trim(fname), access='stream', form='unformatted', status='old', action='read')
    read (uu) npts
    allocate (p(npts), w(npts)); read (uu) p, w, lambda
    read (uu) nb
    do k = 1, nb
      read (uu) hdr
      nn = hdr(5) * npts
      allocate (tmp(nn, nn)); read (uu) tmp
      if (hdr(1) == 1 .and. hdr(2) == 1 .and. hdr(3) == 0 .and. hdr(6) == 0) then
        allocate (um(nn, nn)); um = tmp
      end if
      deallocate (tmp)
    end do
    close (uu)
    if (.not. allocated(um)) stop '3S1-3D1 block not found in the U file'
  end subroutine read_u
end program srg_deuteron
