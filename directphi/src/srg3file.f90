!> Files of the three-nucleon SRG: the header of both versions.
!>
!> Version 1 (a3_srg_t):
!>   int32 twoJ, par, nmax, nlow, d, dlow;  float64 omega, lambda, E0(bare), E0(lambda);
!>   int32 aN(d), aL(d), aS(d), ai(d);  float64 hlam(dlow, dlow), t(dlow, dlow), u(dlow, d)
!> The bare states (columns of u) are those of the same omega.
!> Version 2 (a3_freqconv): an extended header, then the same blocks:
!>   int32 -2, twoJ, par, nmax, nlow, d, dlow;  float64 omega, lambda, E0(bare), E0(lambda), omega_bare;  int32 ukind;
!>   int32 aN(d), aL(d), aS(d), ai(d);  float64 hlam(dlow, dlow), t(dlow, dlow) [, u(dlow, d)]
!> hlam and t are matrices between the states of omega with N <= nlow (the first dlow states of the labels); the
!> labels are those of the bare space, N <= nmax at omega_bare, and the columns of u refer to it.  ukind = 1: u follows
!> and leads to the bare states; ukind = 0: no u (the file holds the Hamiltonian only).  The first word tells the
!> versions apart (twoJ > 0 in version 1); a reader of version 1 stops at a file of version 2 since twoJ differs.
!> Both versions may end with the trailer  character(8) 'NNPOT-c1', int64 crc, int32 twoT, 0:  the CRC-32 of the file of
!> the bare NN potential the set was made with (file_crc32) and the isospin.  Files made before 22 Dec 2026 have none.
module srg3file
  use kinds, only: int32, int64, dp
  implicit none
  private
  public :: srg3hd, srg3_open, srg3_check_states, srg3_source, srg3_write_source, nn_source
  character(8), parameter :: src_mark = 'NNPOT-c1'   !< in front of the trailer of a three-nucleon SRG file

  !> Header of a three-nucleon SRG file; for version 1, omb = omega and ukind = 1.
  !> nmax, d: largest N and number of the bare states; nlow, dlow: the same for the evolved states stored; ukind = 1:
  !> the transformation u follows; omega, omb: oscillator energy of the evolved and of the bare states (MeV); lambda in
  !> fm^-1; e0, e0l: lowest eigenvalue of the bare and of the evolved Hamiltonian (MeV; e0l of version 2: on N <=
  !> nlow).
  type srg3hd
    integer :: version = 1, twoJ = 0, par = 0, nmax = 0, nlow = 0, d = 0, dlow = 0, ukind = 1
    real(dp) :: omega = 0.0_dp, lambda = 0.0_dp, e0 = 0.0_dp, e0l = 0.0_dp, omb = 0.0_dp
  end type srg3hd
contains

  !> Opens the file fn for reading on a new unit u and reads its header h; the unit then stands at the labels.
  subroutine srg3_open(fn, u, h)
    character(*), intent(in) :: fn
    integer, intent(out) :: u
    type(srg3hd), intent(out) :: h
    integer(int32) :: first, hd(6), uk
    real(dp) :: rh(4), ob
    open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read')
    read (u) first
    if (first > 0) then
      ! the first word is twoJ and belongs to the header
      read (u, pos=1) hd, rh
      h%version = 1; ob = rh(1); uk = 1
    else if (first == -2) then
      read (u) hd, rh, ob, uk
      h%version = 2
    else
      error stop 'srg3_open: unknown version of a three-nucleon SRG file'
    end if
    h%twoJ = hd(1); h%par = hd(2); h%nmax = hd(3); h%nlow = hd(4)
    h%d = hd(5); h%dlow = hd(6); h%ukind = uk
    h%omega = rh(1); h%lambda = rh(2); h%e0 = rh(3)
    h%e0l = rh(4); h%omb = ob
  end subroutine srg3_open

  !> Trailer of the three-nucleon SRG file fn with the header h: checksum crc of the bare NN potential and 2T; -1 and 0 if
  !> the file has none.
  subroutine srg3_source(fn, h, crc, twoT)
    character(*), intent(in) :: fn
    type(srg3hd), intent(in) :: h
    integer(int64), intent(out) :: crc
    integer, intent(out) :: twoT
    character(8) :: mark
    integer(int64) :: nbytes, n
    integer(int32) :: t
    integer :: u
    crc = -1; twoT = 0
    ! header, labels, H and T, U
    n = merge(56, 72, h%version == 1) + 16_int64 * h%d + 8 * (2 * int(h%dlow, int64)**2 + int(h%ukind, int64) * h%dlow * h%d)
    inquire (file=trim(fn), size=nbytes)
    if (nbytes /= n + 24) return
    open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read')
    read (u, pos=n + 1) mark
    if (mark == src_mark) then
      read (u) crc, t; twoT = t
    end if
    close (u)
  end subroutine srg3_source

  !> Writes the trailer at the end of a three-nucleon SRG file (unit u, standing behind the last block).
  subroutine srg3_write_source(u, crc, twoT)
    integer, intent(in) :: u, twoT
    integer(int64), intent(in) :: crc
    write (u) src_mark, crc, int([twoT, 0], int32)
  end subroutine srg3_write_source

  !> Trailer of the evolved NN potential fn (srg_nn): lambda (fm^-1) and the checksum crc of the bare potential it was
  !> made from; 0 and -1 for what the file does not name (a bare potential, or a file of an older srg_nn).
  subroutine nn_source(fn, lambda, crc)
    character(*), intent(in) :: fn
    real(dp), intent(out) :: lambda
    integer(int64), intent(out) :: crc
    character(8) :: mark
    integer(int64) :: nbytes
    integer :: u
    logical :: ex
    lambda = 0.0_dp; crc = -1
    inquire (file=trim(fn), exist=ex, size=nbytes)
    if (.not. ex .or. nbytes < 32) return
    open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read')
    read (u, pos=nbytes - 15) mark
    if (mark == 'SRG-lam1') then
      read (u) lambda
      read (u, pos=nbytes - 31) mark
      if (mark == 'SRG-src1') read (u) crc
    end if
    close (u)
  end subroutine nn_source

  !> Stops unless the matrices of the file fn refer to the three-nucleon states of this run.  tf: the kinetic energy t of
  !> the file, tm: the same matrix calculated between the states of the run.  The states are fixed only up to rotations
  !> within the blocks (N, L, S), which the labels do not show; the elements of t between N and N + 2 do.
  subroutine srg3_check_states(fn, tf, tm)
    character(*), intent(in) :: fn
    real(dp), intent(in) :: tf(:, :), tm(:, :)
    real(dp) :: dev
    if (size(tm) == 0) return
    dev = maxval(abs(tf - tm)) / maxval(abs(tm))
    if (dev < 1.0e-7_dp) return
    write (*, '(3a,es9.2)') ' ', trim(fn), ': relative deviation of the kinetic energy', dev
    write (*, '(a)') ' The file was made with other three-nucleon states (another folder cfp).  Use the folder it was made with, or'
    write (*, '(a)') ' make the SRG files again.'
    error stop 'srg3_check_states: the three-nucleon states of the SRG file are not those of this run'
  end subroutine srg3_check_states
end module srg3file
