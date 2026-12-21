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
module srg3file
  use kinds, only: int32, dp
  implicit none
  private
  public :: srg3hd, srg3_open, srg3_check_states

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
