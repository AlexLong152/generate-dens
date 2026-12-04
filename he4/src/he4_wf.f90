!> Wave function of 4He from he4_solve in the basis (antisymmetric states of the nucleons 1 2 3) x (nucleon 4), and the
!> three-nucleon transformation U3 of a3_srg applied to it.  In the language of the inductive construction this is
!> Phi_1 of the nucleus: nucleon 4 active, the cluster states of the other three as spectator states.
module he4_wf
  use kinds
  use fastla
  use ho_lib
  use pairme, only: hb2m
  use a3basis
  implicit none
  private
  public :: kch, kc, nmax, nk, n4max, ntot, nmh, nbmax, omega, e0, b, lambda, segoff, seglen, kidx, psi, &
            he4_read_wf, he4_channel, he4_three
  type kch
    integer :: twoJ = 0, par = 0, l4 = 0, dl = 0
    logical :: srg = .false.
    type(chan) :: c
    real(dp), allocatable :: x(:, :), x0(:, :)
  end type kch
  integer :: nmax = 0, nk = 0, n4max = 0, ntot = 0, nmh = 0
  integer :: nbmax = 0                             !< largest N of the three-nucleon spaces (set by he4_channel)
  real(dp) :: omega = 0.0_dp, e0 = 0.0_dp, b = 0.0_dp
  real(dp) :: lambda = 0.0_dp                      !< SRG parameter of the three-nucleon files (set by he4_channel)
  type(kch), allocatable, target :: kc(:)
  integer, allocatable :: segoff(:, :), seglen(:, :), kidx(:, :)
  real(dp), allocatable :: psi(:)
  type(a3set), save :: set
  logical, save :: have_set = .false.
contains

  subroutine he4_read_wf(fwf)
    character(*), intent(in) :: fwf
    integer(4) :: hd4(4)
    integer(4), allocatable :: i4(:)
    integer :: u, k
    call ho_init()
    open (newunit=u, file=trim(fwf), access='stream', form='unformatted', status='old', action='read')
    read (u) hd4, omega, e0
    nmax = hd4(1); nk = hd4(2); n4max = hd4(3); ntot = hd4(4); nmh = nmax / 2
    allocate (kc(nk), segoff(nk, 0:n4max), seglen(nk, 0:n4max), i4(0:n4max), psi(ntot), kidx(2 * nmax + 3, 0:1)); kidx = 0
    do k = 1, nk
      read (u) hd4; kc(k)%twoJ = hd4(1); kc(k)%par = hd4(2); kc(k)%l4 = hd4(3); kc(k)%dl = hd4(4)
      read (u) i4; segoff(k, :) = i4
      read (u) i4; seglen(k, :) = i4
      kidx(kc(k)%twoJ, kc(k)%par) = k
    end do
    read (u) psi
    close (u)
    b = sqrt(hb2m / omega); nbmax = nmax; lambda = 0.0_dp
    write (*, '(a,f7.2,a,i3,a,f14.8,a,i4,a,es9.2)') ' 4He wave function: omega =', omega, ' MeV, N <=', nmax, ', E =', e0, ' MeV,', nk, ' channels, norm - 1 =', sum(psi**2) - 1.0_dp
  end subroutine he4_read_wf

  !> Channel k of the three nucleons: its antisymmetric basis ch with the matrix B (expansion in pair x nucleon states),
  !> the amplitudes v(i, n4) of the wave function, and w(i, n4) = U3^T v in the space of the file
  !> FSRG_J<2J><p|m>.bin (srg = .true.); without such a file w = v.
  subroutine he4_channel(k, fsrg, ch, v, w, srg)
    integer, intent(in) :: k
    character(*), intent(in) :: fsrg
    type(chan), intent(out) :: ch
    real(dp), allocatable, intent(out) :: v(:, :), w(:, :)
    logical, intent(out) :: srg
    character(500) :: fn
    integer(4) :: hd6(6)
    integer(4), allocatable :: lab(:)
    real(dp) :: rhd(4)
    real(dp), allocatable :: uu(:, :)
    integer(8) :: pos8
    integer :: dl, n4, u, d, dlf
    logical :: ex
    type(a3set) :: setb
    if (.not. have_set) then
      call a3_build(set, nmax, nmax, 1, .false.); have_set = .true.
    end if
    dl = seglen(k, 0)
    allocate (v(dl, 0:n4max)); v = 0.0_dp
    do n4 = 0, n4max
      if (seglen(k, n4) > 0) v(1:seglen(k, n4), n4) = psi(segoff(k, n4) + 1:segoff(k, n4) + seglen(k, n4))
    end do
    write (fn, '(a,a,i0,a,a)') trim(fsrg), '_J', kc(k)%twoJ, 'pm'(kc(k)%par + 1:kc(k)%par + 1), '.bin'
    inquire (file=fn, exist=ex)
    srg = ex .and. trim(fsrg) /= 'none'
    if (srg) then
      open (newunit=u, file=fn, access='stream', form='unformatted', status='old', action='read')
      read (u) hd6, rhd
      if (hd6(1) /= kc(k)%twoJ .or. hd6(2) /= kc(k)%par .or. hd6(4) < nmax - kc(k)%l4) stop 'he4_wf: three-nucleon file does not fit'
      if (abs(rhd(1) - omega) > 1.0e-9_dp) stop 'he4_wf: omega of the three-nucleon file differs'
      lambda = rhd(2); d = hd6(5); dlf = hd6(6)
      call a3_build(setb, int(hd6(3)), min(int(hd6(3)), (kc(k)%twoJ + 3) / 2), 1, .false.)
      call a3_chan(setb, kc(k)%twoJ, kc(k)%par, int(hd6(3)), ch)
      if (ch%d /= d) stop 'he4_wf: dimension of the three-nucleon file differs'
      allocate (lab(4 * d)); read (u) lab
      if (any(lab(1:d) /= ch%aN) .or. any(lab(3 * d + 1:4 * d) /= ch%ai)) stop 'he4_wf: states of the three-nucleon file differ'
      deallocate (lab)
      allocate (uu(dlf, d), w(d, 0:n4max))
      pos8 = 1_8 + 24_8 + 32_8 + 16_8 * d + 16_8 * int(dlf, 8) * int(dlf, 8)
      read (u, pos=pos8) uu
      close (u)
      call tmm(uu(1:dl, :), v, w)
      nbmax = max(nbmax, int(hd6(3)))
      deallocate (uu)
    else
      call a3_chan(set, kc(k)%twoJ, kc(k)%par, nmax - kc(k)%l4, ch)
      if (ch%d /= dl) stop 'he4_wf: dimension of a channel differs'
      allocate (w(dl, 0:n4max)); w = v
    end if
  end subroutine he4_channel

  !> Amplitudes of all channels in the pair x nucleon x nucleon states: x0 = B v (wave function), x = B U3^T v
  subroutine he4_three(fsrg)
    character(*), intent(in) :: fsrg
    real(dp), allocatable :: v(:, :), w(:, :)
    integer :: k, dl
    do k = 1, nk
      associate (kk => kc(k))
        call he4_channel(k, fsrg, kk%c, v, w, kk%srg)
        dl = size(v, 1)
        allocate (kk%x(kk%c%dj, 0:n4max), kk%x0(kk%c%dj, 0:n4max))
        if (kk%srg) then
          call mm(kk%c%B, w, kk%x); call mm(kk%c%B(:, 1:dl), v, kk%x0)
        else
          call mm(kk%c%B, v, kk%x0); kk%x = kk%x0
        end if
        deallocate (kk%c%B, v, w)
      end associate
    end do
  end subroutine he4_three
end module he4_wf
