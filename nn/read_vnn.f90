!> read_vnn.f90 -- Fortran reader of the potential file of SPEC.md Sec. 3 (written by make_vnn.py).
!>
!>   ./read_vnn FILE [np1 np2 p1 p2 p3]
!>
!> Prints the header of every block and the same checksums as read_vnn.py.  With the five mesh
!> parameters the mesh radial_mesh(np1, np2, p1, p2, p3) (copied from testSuite/src/quadrature.f90)
!> is compared with the momenta of the file and the deuteron energy is computed from the block
!> j = 1, s = 1, t = 0 with (hbar^2/m_N) p^2 (LAPACK dsyev).
program read_vnn
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: pi = 3.14159265358979323846_dp
  real(dp), parameter :: hbarc = 197.327_dp, mN = 938.918_dp
  character(len=512) :: fn, arg
  integer :: npts, nblocks, ib, hdr(7), n, i, k, u, np1, np2, info, lwork
  real(dp), allocatable :: p(:), v(:, :), xp(:), ap(:), h(:, :), ev(:), work(:), sw(:)
  real(dp) :: asym, p1, p2, p3, hb2m, pd
  logical :: mesh

  call get_command_argument(1, fn)
  mesh = command_argument_count() >= 6
  open(newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read')
  read(u) npts
  allocate(p(npts))
  read(u) p
  read(u) nblocks
  write(*, '(a,a,a,i0,a,es13.6,a,f10.6,a,i0)') 'file ', trim(fn), ': npts = ', npts, ', p = ', p(1), ' .. ', p(npts), &
    ' fm^-1, nblocks = ', nblocks
  if (mesh) then
    call get_command_argument(2, arg); read(arg, *) np1
    call get_command_argument(3, arg); read(arg, *) np2
    call get_command_argument(4, arg); read(arg, *) p1
    call get_command_argument(5, arg); read(arg, *) p2
    call get_command_argument(6, arg); read(arg, *) p3
    allocate(xp(np1 + np2), ap(np1 + np2))
    call radial_mesh(np1, np2, p1, p2, p3, xp, ap)
    if (np1 + np2 /= npts) stop 'number of mesh points differs'
    write(*, '(a,es9.2)') 'largest |p(file) - radial_mesh| (fm^-1): ', maxval(abs(xp - p))
  end if
  write(*, '(a)') '  #  j s t mt nc l1 l2          sum(V)              V(1,1)         V(n,n)      asym'
  hb2m = hbarc**2 / mN
  do ib = 1, nblocks
    read(u) hdr
    n = hdr(5) * npts
    allocate(v(n, n))
    read(u) v
    asym = 0.0_dp
    do k = 1, n
      do i = 1, n
        asym = max(asym, abs(v(i, k) - v(k, i)))
      end do
    end do
    write(*, '(i3,i3,2i2,3i3,i3,es23.14,es19.10,es15.6,es10.1)') ib, hdr(1:7), sum_pairwise(v), v(1, 1), v(n, n), asym
    if (mesh .and. hdr(1) == 1 .and. hdr(2) == 1 .and. hdr(3) == 0 .and. hdr(4) == 0) then
      ! deuteron: H = (hbar^2/m_N) p^2 + sqrt(w) p V p sqrt(w), index (ic-1)*npts + ip
      allocate(h(n, n), ev(n), sw(n))
      do i = 1, npts
        sw(i) = sqrt(ap(i)) * xp(i); sw(npts + i) = sw(i)
      end do
      do k = 1, n
        do i = 1, n
          h(i, k) = sw(i) * v(i, k) * sw(k)
        end do
      end do
      do i = 1, npts
        h(i, i) = h(i, i) + hb2m * xp(i)**2
        h(npts + i, npts + i) = h(npts + i, npts + i) + hb2m * xp(i)**2
      end do
      lwork = 64 * n
      allocate(work(lwork))
      call dsyev('V', 'U', n, h, n, ev, work, lwork, info)
      pd = sum(h(npts + 1:n, 1)**2)
      write(*, '(a,f10.6,a,f7.4,a,f10.6,a)') '      deuteron from this block: E = ', ev(1), ' MeV, P_D = ', 100 * pd, &
        ' %  (hbar^2/m_N = ', hb2m, ' MeV fm^2)'
      deallocate(h, ev, sw, work)
    end if
    deallocate(v)
  end do
  read(u, iostat=info) asym
  if (info == 0) then
    write(*, '(a)') 'WARNING: data left at the end of the file'
  else
    write(*, '(a)') 'end of file reached after the last block'
  end if
  close(u)

contains

  !> Sum in the element order of the file (column-major) with compensation, to compare with numpy.
  function sum_pairwise(a) result(s)
    real(dp), intent(in) :: a(:, :)
    real(dp) :: s, c, y, t
    integer :: i, k
    s = 0.0_dp; c = 0.0_dp
    do k = 1, size(a, 2)
      do i = 1, size(a, 1)
        y = a(i, k) - c
        t = s + y
        c = (t - s) - y
        s = t
      end do
    end do
  end function sum_pairwise

  !> Gauss-Legendre points x and weights w on [-1,1] (testSuite/src/quadrature.f90).
  subroutine gauleg(n, x, w)
    integer, intent(in) :: n
    real(dp), intent(out) :: x(n), w(n)
    integer :: i, j, it
    real(dp) :: z, z1, p1, p2, p3, pp
    do i = 1, (n + 1) / 2
      z = cos(pi * (i - 0.25_dp) / (n + 0.5_dp))
      do it = 1, 100
        p1 = 1.0_dp; p2 = 0.0_dp
        do j = 1, n
          p3 = p2; p2 = p1
          p1 = ((2.0_dp * j - 1.0_dp) * z * p2 - (j - 1.0_dp) * p3) / j
        end do
        pp = n * (z * p1 - p2) / (z * z - 1.0_dp)
        z1 = z; z = z1 - p1 / pp
        if (abs(z - z1) < 1.0e-15_dp) exit
      end do
      x(i) = -z; x(n + 1 - i) = z
      w(i) = 2.0_dp / ((1.0_dp - z * z) * pp * pp); w(n + 1 - i) = w(i)
    end do
  end subroutine gauleg

  !> Radial mesh of the kernel code (testSuite/src/quadrature.f90).
  subroutine radial_mesh(np1, np2, p1, p2, p3, xp, ap)
    integer, intent(in) :: np1, np2
    real(dp), intent(in) :: p1, p2, p3
    real(dp), intent(out) :: xp(np1 + np2), ap(np1 + np2)
    real(dp) :: x(max(np1, np2)), a(max(np1, np2)), xx
    integer :: i
    call gauleg(np1, x, a)
    do i = 1, np1
      xx = 1.0_dp / p1 - (1.0_dp / p1 - 2.0_dp / p2) * x(i)
      xp(i) = (1.0_dp + x(i)) / xx
      ap(i) = (2.0_dp / p1 - 2.0_dp / p2) * a(i) / xx**2
    end do
    if (np2 > 0) then
      call gauleg(np2, x, a)
      do i = 1, np2
        xp(np1 + i) = 0.5_dp * (p3 + p2) + 0.5_dp * (p3 - p2) * x(i)
        ap(np1 + i) = 0.5_dp * (p3 - p2) * a(i)
      end do
    end if
  end subroutine radial_mesh

end program read_vnn
