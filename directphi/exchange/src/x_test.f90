!> Tests and cost of the exchange operator X (module xexch) on Phi_3 of 6Li (J = 1+, T = 0).
!>
!>   x_test NTOT dense         X built densely (unit vectors): symmetry, spectrum, multiplicities
!>   x_test NTOT cross         as dense, and X against 3 - 12 S^T S with the step phi_step of sstep (needs level 4)
!>   x_test NTOT time [NREP [KEEP]]  one application on a random vector (mean of NREP): time, memory; symmetry
!>                             <u|Xv> - <Xu|v> and the minimal polynomial (X + 9)(X + 3)(X - 1)(X - 3) v = 0 on a random
!>                             vector.  KEEP = 0: the pieces of P_34 are recomputed in every application
!>   x_test NTOT phi FILE      stored Phi_3 (format of nucl_rho, OUT_phi.bin): X Phi_3 = -9 Phi_3
!>
!> Tables: level 3 from XDIR/output/cfp (a copy of ../output/cfp; new blocks are written there), level 4
!> (cross only) in XDIR/output/tower.
program x_test
  use kinds
  use fastla, only: symeig, la_threads
  use ho_lib
  use a3basis, only: a3_cache
  use jtower
  use sstep
  use xexch
  use omp_lib
  implicit none
  integer, parameter :: i8 = selected_int_kind(18)
  integer, parameter :: twoJ = 2, par = 0, twoT = 0
  character(400) :: arg, mode, fphi
  type(tower) :: tw
  type(xop) :: xo
  type(phiset) :: p0, p1, p4
  integer :: ntot, nrep, i, j, k, d4
  integer(i8) :: d, bpcs, bw, btab3, btab2
  real(dp), allocatable :: xm(:, :), sm(:, :), q(:, :), ev(:), v(:), y(:), u(:), xu(:), xv(:)
  real(dp) :: t(3), tt(3), dev
  integer(8) :: c0, c1, rate
  call get_command_argument(1, arg); read (arg, *) ntot
  call get_command_argument(2, mode)
  if (trim(mode) == 'time' .and. command_argument_count() >= 4) then
    call get_command_argument(4, arg); x_keep_pieces = trim(arg) /= '0'
  end if
  a3_cache = XDIR//'/output/cfp'
  tower_dir = XDIR//'/output/tower'
  call system_clock(c0, rate)
  if (trim(mode) == 'cross') then
    call tower_build(tw, 4, 2, ntot, .true.)
  else
    call tower_build(tw, 3, 3, ntot, .false.)
  end if
  tw%amax = 6; tw%twoTA = twoT
  call system_clock(c1)
  call table_bytes(tw, btab2, btab3)
  write (*, '(a,i3,a,i4,a,i4,a,f8.2,a,f8.2,a,f8.2,a)') ' N <=', ntot, ': level 2', tw%lev(2)%nch, ' channels, level 3', &
    tw%lev(3)%nch, ' channels; tables of levels 2, 3:', btab2 / 1.0e6_dp, ',', btab3 / 1.0e6_dp, ' MB (', &
    real(c1 - c0, dp) / rate, ' s)'
  call x_phi_alloc(tw, 3, twoJ, par, twoT, p0)
  d = x_dim(p0)
  write (*, '(a,i6,a,i12)') ' V: sectors', p0%ns, ', dimension', d
  call system_clock(c0)
  call x_init(xo, tw, twoJ, par, twoT, .true.)
  call system_clock(c1)
  call x_mem(xo, tw, bpcs, bw)
  write (*, '(a,f8.2,a,f10.2,a,f10.2,a,f8.2,a)') ' X set up: pieces of P_34', bpcs / 1.0e6_dp, ' MB, vector of W', &
    bw / 1.0e6_dp, ' MB (', bw / 8.0_dp / d, ' dim V) (', real(c1 - c0, dp) / rate, ' s)'
  call x_zero_like(p0, p1)

  select case (trim(mode))
  case ('dense', 'cross')
    allocate (xm(d, d), v(d), y(d))
    call system_clock(c0)
    tt = 0.0_dp
    do i = 1, int(d)
      v = 0.0_dp; v(i) = 1.0_dp
      call x_unflat(v, p0)
      call x_apply(xo, tw, p0, p1, t); tt = tt + t
      call x_flat(p1, y)
      xm(:, i) = y
    end do
    call system_clock(c1)
    write (*, '(a,f9.2,a,3f8.3,a)') ' dense X: ', real(c1 - c0, dp) / rate, ' s (S, P, S^T:', tt, ' s)'
    write (*, '(a,es10.3,a,es10.3)') ' symmetry: max |X - X^T| =', maxval(abs(xm - transpose(xm))), ',  max |X| =', maxval(abs(xm))
    if (trim(mode) == 'cross') then
      ! ---- S^T S from phi_step (successor step with the antisymmetric states of four nucleons)
      do i = 1, int(d)
        v = 0.0_dp; v(i) = 1.0_dp
        call x_unflat(v, p0)
        call phi_step(tw, twoJ, par, twoT, p0, p4)
        if (i == 1) then
          d4 = int(x_dim(p4)); allocate (sm(d4, d))
          write (*, '(a,i10)') ' Phi_4 (antisymmetric four-nucleon states): dimension', d4
        end if
        do k = 1, p4%ns
          continue
        end do
        call flat4(p4, sm(:, i))
      end do
      allocate (q(d, d))
      q = matmul(transpose(sm), sm)
      write (*, '(a,es10.3)') ' cross-check: max |X - (3 - 12 S^T S)| =', maxdiff(xm, q)
    end if
    allocate (ev(d))
    xm = 0.5_dp * (xm + transpose(xm))
    call symeig(xm, ev)
    call spectrum(ev)
  case ('time')
    nrep = 1
    if (command_argument_count() >= 3) then
      call get_command_argument(3, arg); read (arg, *) nrep
    end if
    allocate (v(d), y(d), u(d), xu(d), xv(d))
    call random_seed()
    call random_number(v); v = v - 0.5_dp; v = v / norm2(v)
    call random_number(u); u = u - 0.5_dp; u = u / norm2(u)
    tt = 0.0_dp
    call system_clock(c0)
    do k = 1, nrep
      call x_unflat(v, p0); call x_apply(xo, tw, p0, p1, t); tt = tt + t
    end do
    call system_clock(c1)
    call x_flat(p1, xv)
    write (*, '(a,f10.3,a,3f9.3,a,i3,a)') ' one application of X:', real(c1 - c0, dp) / rate / nrep, ' s (S, P, S^T:', &
      tt / nrep, ' s; ', omp_get_max_threads(), ' threads)'
    write (*, '(a,f9.3,a,f9.3,a,f9.2,a)') '   S and S^T, thread seconds per application: lists and coefficients', &
      x_prof(1) / nrep, ', contractions', x_prof(2) / nrep, '; coefficients km', x_prof(3) / nrep / 2 * 8.0e-6_dp, ' MB if kept'
    call x_unflat(u, p0); call x_apply(xo, tw, p0, p1); call x_flat(p1, xu)
    write (*, '(a,es10.3)') ' symmetry: <u|X v> - <X u|v> =', dot_product(u, xv) - dot_product(xu, v)
    ! minimal polynomial: y = (X - 3)(X - 1)(X + 3)(X + 9) v
    y = v
    call shift_apply(y, -3.0_dp); call shift_apply(y, -1.0_dp); call shift_apply(y, 3.0_dp)
    xu = y                                      ! part of v outside the eigenvalue -9, times 288 ... (unnormalised)
    call shift_apply(y, 9.0_dp)
    write (*, '(a,es10.3,a,es10.3)') ' |(X+9)(X+3)(X-1)(X-3) v| =', norm2(y), ',  |(X+3)(X-1)(X-3) v| =', norm2(xu)
    xu = xu / norm2(xu)                         ! a vector of the eigenvalue -9 (antisymmetric six-nucleon state)
    call x_unflat(xu, p0); call x_apply(xo, tw, p0, p1); call x_flat(p1, y)
    write (*, '(a,es10.3)') ' projected vector: |X a + 9 a| =', norm2(y + 9.0_dp * xu)
    call print_mem()
  case ('phi')
    call get_command_argument(3, fphi)
    allocate (v(d), y(d))
    call read_phi(fphi, p0)
    call x_flat(p0, v)
    write (*, '(a,a,a,f18.15)') ' stored Phi_3 ', trim(fphi), ': norm', norm2(v)
    call x_apply(xo, tw, p0, p1); call x_flat(p1, y)
    write (*, '(a,f18.12,a,es10.3,a,es10.3)') ' <Phi|X|Phi> =', dot_product(v, y), ',  |X Phi + 9 Phi| =', &
      norm2(y + 9.0_dp * v), ', max |X Phi + 9 Phi| =', maxval(abs(y + 9.0_dp * v))
  case default
    stop 'x_test NTOT dense|cross|time [NREP]|phi FILE'
  end select
contains

  subroutine shift_apply(z, s)
    real(dp), intent(inout) :: z(:)
    real(dp), intent(in) :: s
    real(dp), allocatable :: w(:)
    allocate (w(size(z)))
    call x_unflat(z, p0); call x_apply(xo, tw, p0, p1); call x_flat(p1, w)
    z = w + s * z
  end subroutine shift_apply

  real(dp) function maxdiff(xm, q) result(m)
    real(dp), intent(in) :: xm(:, :), q(:, :)
    integer :: i, j
    real(dp) :: r
    m = 0.0_dp
    do j = 1, size(xm, 2)
      do i = 1, size(xm, 1)
        r = -12.0_dp * q(i, j); if (i == j) r = r + 3.0_dp
        m = max(m, abs(xm(i, j) - r))
      end do
    end do
  end function maxdiff

  subroutine flat4(p, col)
    type(phiset), intent(in) :: p
    real(dp), intent(out) :: col(:)
    integer :: k, n, o
    o = 0
    do k = 1, p%ns
      n = size(p%s(k)%m)
      col(o + 1:o + n) = reshape(p%s(k)%m, [n]); o = o + n
    end do
    if (o /= size(col)) stop 'flat4: dimension'
  end subroutine flat4

  subroutine spectrum(ev)
    real(dp), intent(in) :: ev(:)
    real(dp), parameter :: lev(4) = [-9.0_dp, -3.0_dp, 1.0_dp, 3.0_dp]
    integer :: mult(4), i, k, nother
    real(dp) :: dmax
    mult = 0; nother = 0; dmax = 0.0_dp
    do i = 1, size(ev)
      k = minloc(abs(ev(i) - lev), 1)
      if (abs(ev(i) - lev(k)) < 1.0e-6_dp) then
        mult(k) = mult(k) + 1; dmax = max(dmax, abs(ev(i) - lev(k)))
      else
        nother = nother + 1
        if (nother <= 10) write (*, '(a,f20.12)') '   eigenvalue not in {-9, -3, 1, 3}:', ev(i)
      end if
    end do
    write (*, '(a,4i9,a,i6,a,es10.3)') ' spectrum: multiplicities of -9, -3, 1, 3:', mult, ';  other:', nother, &
      ';  max |e - nearest|:', dmax
    write (*, '(a,f16.10,a,2f16.10)') ' trace of X:', sum(ev), ',  smallest, largest eigenvalue:', ev(1), ev(size(ev))
  end subroutine spectrum

  subroutine table_bytes(tw, b2, b3)
    type(tower), intent(in) :: tw
    integer(i8), intent(out) :: b2, b3
    integer :: ic, nq
    b2 = 0; b3 = 0
    do ic = 1, tw%lev(3)%nch
      do nq = 0, tw%lev(3)%c(ic)%nmax
        if (allocated(tw%lev(3)%c(ic)%b(nq)%B)) b3 = b3 + 8_i8 * size(tw%lev(3)%c(ic)%b(nq)%B)
      end do
    end do
    do ic = 1, tw%lev(2)%nch
      do nq = 0, tw%lev(2)%c(ic)%nmax
        if (allocated(tw%lev(2)%c(ic)%b(nq)%B)) b2 = b2 + 8_i8 * size(tw%lev(2)%c(ic)%b(nq)%B)
      end do
    end do
  end subroutine table_bytes

  subroutine read_phi(fn, ps)
    character(*), intent(in) :: fn
    type(phiset), intent(inout) :: ps
    integer(4) :: hd(2), dd(2)
    integer(4), allocatable :: lab(:, :)
    integer :: u, k, is
    open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read')
    read (u) hd
    if (hd(1) /= 3) stop 'read_phi: not Phi_3'
    allocate (lab(7, hd(2))); read (u) lab
    if (hd(2) /= ps%ns) write (*, '(a,i8,a,i8)') ' read_phi: sectors in the file', hd(2), ', in V', ps%ns
    do k = 1, hd(2)
      read (u) dd
      is = x_phi_find(ps, lab(1, k), lab(2, k), lab(3, k), lab(4, k), lab(5, k), lab(6, k), lab(7, k))
      if (is == 0) stop 'read_phi: sector not in V'
      if (dd(1) /= size(ps%s(is)%m, 1) .or. dd(2) /= size(ps%s(is)%m, 2)) stop 'read_phi: sector dimensions'
      read (u) ps%s(is)%m
    end do
    close (u)
  end subroutine read_phi

  subroutine print_mem()
    character(200) :: line
    integer :: u, ios
    open (newunit=u, file='/proc/self/status', action='read', iostat=ios)
    if (ios /= 0) return
    do
      read (u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (line(1:6) == 'VmHWM:' .or. line(1:6) == 'VmRSS:') write (*, '(a,a)') ' ', trim(line)
    end do
    close (u)
  end subroutine print_mem
end program x_test
