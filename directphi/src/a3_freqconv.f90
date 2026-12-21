!> A file of the three-nucleon SRG (a3_srg_t) converted to another oscillator energy.
!>
!>   a3_freqconv SRC OMEGA POT OUT [NLOW [NV [CFPDIR]]]
!>
!> SRC: file of a3_srg_t at omega_s, stored for the whole space (a3_srg_t with NLOW = NMAX) if the transformation is
!> to be converted as well.  OMEGA: target omega_t.  POT: the evolved NN potential that h3_build subtracts (fpot of
!> phi3_solve).  OUT: file of version 2 (module srg3file) at omega_t; it is written under the name of part_name (module
!> sysutil) and gets its name when it is complete.
!> NLOW: largest N of the target states (20; at most the stored rows of SRC: H_s on N <= NLOW is read for comparison).
!> NV: largest N of the source states that carry the three-nucleon part (20; at most the stored rows of SRC).
!> CFPDIR: three-nucleon blocks (default output/cfp of this folder), the folder SRC was made with: the program compares
!> the kinetic energy between its states with that of SRC, for all stored rows, and stops if they differ.
!>
!> With the overlap O(a_s, a_t) = <a_s; omega_s | a_t; omega_t> = B_s^T X B_t (module dilation) the short-ranged
!> three-nucleon part of the evolved Hamiltonian is carried over,
!>   V3_s = H_s(lambda) - T_s - 3 V_NN,s(lambda)            on the source states with N <= NV,
!>   H_t(lambda) = T_t + 3 V_NN,t(lambda) + O^T V3_s O      on the target states with N <= NLOW,
!> and the transformation, U_t = O^T U_s: rows the target states, columns the bare source space (N <= nmax_s at
!> omega_s).  The target states are expanded in the source space N <= nmax_s; what lies outside is printed (1 - sum_s
!> O(a_s, a_t)^2, largest over a_t), together with max |U_t U_t^T - 1|.  If the rows of U_s that O reaches are not all
!> stored (part beyond the stored rows > 1e-10), the file gets ukind = 0: Hamiltonian only, no transformation.
!> T3 is found from the states of SRC.  Printed as well: the lowest eigenvalue of H_t and that of H_s on N <= NLOW.
program a3_freqconv
  use kinds, only: int32, int64, dp
  use sysutil, only: part_name, rename_file
  use fastla, only: mm, tmm, mmt, symeig
  use ho_lib, only: ho_init
  use pairme, only: pairop, pair_kinetic, pair_from_file
  use a3basis, only: a3set, a3_build, chan, a3_chan, a3_pair_matrix, a3_free_chan, a3_set_cache
  use srg3file, only: srg3hd, srg3_open, srg3_check_states, srg3_source, srg3_write_source, nn_source
  use dilation, only: dil_radial, dil_jj
  implicit none
  ! Momentum mesh of the NN potential files (arguments of radial_mesh, fm^-1): 200 points on (0, 10), half of them
  ! below 5, and 48 points on (10, 36)
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
  character(500) :: fsrc, fpot, fout, arg, cfpdir
  type(srg3hd) :: h
  type(a3set) :: set
  type(chan) :: chs, cht, chv   !< source space, target space, source states with N <= NV
  type(pairop) :: opt, opv
  ! omt: target omega (MeV); rho = beta_s/beta_t; es, et: lowest eigenvalues of H_s and H_t (MeV); outside, miss:
  ! largest weight of a target state outside the source space and beyond the stored rows; outn, devn: the tests for N_t
  ! <= ncut
  real(dp) :: lam2                                 !< lambda of the evolved NN potential (0: not named)
  real(dp) :: omt, rho, es, et, dev, outside, miss, outn(4), devn(4)
  integer :: nlow, nv, u, twoT, tt, ds, dt, dv, i, j, ukind, lmax, nc(4), ncut(4)
  integer(int32), allocatable :: lab(:)
  integer, allocatable :: jl(:, :)
  real(dp), allocatable :: hs(:, :), ts(:, :), us(:, :), rad(:, :, :), y(:, :), o(:, :), tm(:, :), vm(:, :), v3(:, :), &
    ht(:, :), ut(:, :), w(:), g(:, :), x(:, :)
  integer(int64) :: c0, c1, rate, crc, crc2        !< crc, crc2: checksums of the bare NN potential (-1: not known)
  call get_command_argument(1, fsrc)
  call get_command_argument(2, arg); read (arg, *) omt
  call get_command_argument(3, fpot); call get_command_argument(4, fout)
  nlow = 20; nv = 20; cfpdir = GENDENS_ROOT//'/directphi/output/cfp'
  if (command_argument_count() >= 5) then
    call get_command_argument(5, arg); read (arg, *) nlow
  end if
  if (command_argument_count() >= 6) then
    call get_command_argument(6, arg); read (arg, *) nv
  end if
  if (command_argument_count() >= 7) call get_command_argument(7, cfpdir)
  call a3_set_cache(trim(cfpdir))
  call system_clock(c0, rate)
  call ho_init()
  ! ---- source file
  call srg3_open(fsrc, u, h)
  if (abs(h%omb - h%omega) > 1.0e-9_dp) error stop 'a3_freqconv: the source file is itself converted'
  if (nlow > h%nlow) error stop 'a3_freqconv: NLOW above the stored rows of the source file'
  if (nv > h%nlow) error stop 'a3_freqconv: NV above the stored rows of the source file'
  ds = h%d
  allocate (lab(4 * ds), hs(h%dlow, h%dlow), ts(h%dlow, h%dlow))
  ! states of the bare space, H_s(lambda), T_s; U_s follows after the test of the states
  read (u) lab, hs, ts
  rho = sqrt(omt / h%omega)
  write (*, '(a,a)') ' source ', trim(fsrc)
  write (*, '(a,i3,a,a,a,f7.2,a,i3,a,i6,a,i3,a,i6,a,f6.3,a)') ' J = ', h%twoJ, '/2', '+-'(h%par + 1:h%par + 1), &
    ', omega_s =', h%omega, ' MeV, N <=', h%nmax, ' (', ds, ' states), rows N <=', h%nlow, ' (', h%dlow, &
    '), lambda =', h%lambda, ' fm^-1'
  ! ---- T3 from the states of the file
  ! the header has no isospin: it is the T3 whose channel has the state labels (N, L, 2S, i) of the file
  twoT = 0
  do tt = 1, 3, 2
    lmax = min(h%nmax, (h%twoJ + 3) / 2)
    call a3_build(set, h%nmax, lmax, tt, .false.)
    call a3_chan(set, h%twoJ, h%par, h%nmax, chs, .false.)
    if (chs%d == ds) then
      if (all(lab(1:ds) == chs%aN) .and. all(lab(ds + 1:2 * ds) == chs%aL) .and. all(lab(2 * ds + 1:3 * ds) == chs%aS) &
          .and. all(lab(3 * ds + 1:4 * ds) == chs%ai)) then
        if (twoT /= 0) error stop 'a3_freqconv: the states of the file fit both values of T'
        twoT = tt
      end if
    end if
    call a3_free_chan(chs)
  end do
  if (twoT == 0) error stop 'a3_freqconv: the states of the file are not those of the block folder'
  ! ---- lambda and bare potential of the evolved NN potential must be those of the source, as far as the files name them
  call srg3_source(fsrc, h, crc, tt); call nn_source(fpot, lam2, crc2)
  if (tt /= 0 .and. tt /= twoT) error stop 'a3_freqconv: isospin in the source file differs from that of its states'
  if (lam2 > 0.0_dp .and. abs(lam2 - h%lambda) > 1.0e-6_dp) error stop 'a3_freqconv: lambda of the NN potential differs'
  if (crc >= 0 .and. crc2 >= 0 .and. crc /= crc2) &
    error stop 'a3_freqconv: the source file was made with another NN potential'
  call a3_build(set, h%nmax, lmax, twoT, .false.)
  call a3_chan(set, h%twoJ, h%par, h%nmax, chs)
  ! the labels do not show rotations of the states within a block: T_s between all stored states does
  if (h%nlow == h%nmax) then
    call check_states(chs)
  else
    call a3_chan(set, h%twoJ, h%par, h%nlow, chv)
    call check_states(chv)
    call a3_free_chan(chv)
  end if
  deallocate (ts)
  ! U_s (rows: the stored evolved states, columns: bare states)
  allocate (us(h%dlow, ds))
  read (u) us
  close (u)
  call a3_chan(set, h%twoJ, h%par, nlow, cht)
  dt = cht%d
  ! ---- overlap O(a_s, a_t) = B_s^T X B_t
  ! y = X B_t: the target states in the jj states of omega_s, by the radial overlaps rad; O = B_s^T y
  allocate (rad(0:nlow / 2, 0:h%nmax / 2, 0:nlow), jl(chs%dj, 8))
  call dil_radial(nlow / 2, h%nmax / 2, nlow, rho, rad)
  jl(:, 1) = chs%n1; jl(:, 2) = chs%l1; jl(:, 3) = chs%s
  jl(:, 4) = chs%j1; jl(:, 5) = chs%t
  jl(:, 6) = chs%n2; jl(:, 7) = chs%l2; jl(:, 8) = chs%twoI
  allocate (y(chs%dj, dt), o(ds, dt))
  call dil_jj(cht, cht%B, jl, rad, y)
  call tmm(chs%B, y, o)
  deallocate (y, jl)
  outside = 0.0_dp; miss = 0.0_dp; outn = 0.0_dp
  ! number of target states with N <= 12, 14, 16, NLOW (the states are ordered by N)
  ncut = [12, 14, 16, nlow]
  nc = [(count(cht%aN <= ncut(j)), j = 1, 4)]
  ! weight of the target state i outside the source space N <= nmax_s, and on the states whose rows of U_s are not
  ! stored
  do i = 1, dt
    outside = max(outside, 1.0_dp - sum(o(:, i)**2))
    miss = max(miss, sum(o(h%dlow + 1:ds, i)**2))
    where (i <= nc) outn = max(outn, 1.0_dp - sum(o(:, i)**2))
  end do
  ukind = 1; if (miss > 1.0e-10_dp) ukind = 0
  write (*, '(a,f8.5,a,i3,a,i6,a,es9.2,a,es9.2)') ' rho = beta_s/beta_t =', rho, '; target N <=', nlow, ' (', dt, &
    ' states): largest part outside the source space', outside, ', beyond its stored rows', miss
  ! ---- three-nucleon part on the source states N <= NV, and the target Hamiltonian
  call a3_chan(set, h%twoJ, h%par, nv, chv)
  dv = chv%d
  ! V3_s = H_s - T_s - 3 V_NN,s
  allocate (tm(dv, dv), vm(dv, dv), v3(dv, dv))
  call pair_kinetic(h%omega, nv, opt); call pair_from_file(trim(fpot), mesh, h%omega, nv, [0.0_dp, 1.0_dp, 0.0_dp], opv)
  call a3_pair_matrix(chv, opt, tm); call a3_pair_matrix(chv, opv, vm)
  tm = 0.5_dp * (tm + transpose(tm)); vm = 0.5_dp * (vm + transpose(vm))
  v3 = hs(1:dv, 1:dv) - tm - 3.0_dp * vm
  call a3_free_chan(chv)
  deallocate (tm, vm)
  ! H_t: T and V_NN at the target omega itself, only V3 through the overlap
  allocate (tm(dt, dt), vm(dt, dt), ht(dt, dt), x(dv, dt))
  call pair_kinetic(omt, nlow, opt); call pair_from_file(trim(fpot), mesh, omt, nlow, [0.0_dp, 1.0_dp, 0.0_dp], opv)
  call a3_pair_matrix(cht, opt, tm); call a3_pair_matrix(cht, opv, vm)
  tm = 0.5_dp * (tm + transpose(tm)); vm = 0.5_dp * (vm + transpose(vm))
  call mm(v3, o(1:dv, :), x); call tmm(o(1:dv, :), x, ht)
  ht = tm + 3.0_dp * vm + 0.5_dp * (ht + transpose(ht))
  deallocate (x, v3, vm)
  ! lowest eigenvalue of H_t and, for comparison, of H_s on the same N <= NLOW
  allocate (g(dt, dt), w(dt))
  g = ht; call symeig(g, w); et = w(1)
  g = hs(1:dt, 1:dt); call symeig(g, w); es = w(1)
  deallocate (g, w)
  write (*, '(a,f14.8,a,f14.8,a,f14.8,a)') ' lowest eigenvalue, N <= NLOW: converted', et, ', source', es, &
    ' MeV (bare, whole source space:', h%e0, ')'
  ! ---- transformation U_t = O^T U_s
  dev = -1.0_dp
  if (ukind == 1) then
    allocate (ut(dt, ds), g(dt, dt))
    call tmm(o(1:h%dlow, :), us, ut)
    ! U_t U_t^T = 1 up to the part of the target states outside the source space
    call mmt(ut, ut, g)
    do i = 1, dt
      g(i, i) = g(i, i) - 1.0_dp
    end do
    dev = maxval(abs(g))
    devn = [(maxval(abs(g(1:nc(j), 1:nc(j)))), j = 1, 4)]
    deallocate (g)
    write (*, '(a,es9.2)') ' transformation U_t = O^T U_s: max |U_t U_t^T - 1| =', dev
  else
    write (*, '(a)') ' rows of U_s beyond the stored ones are needed: no transformation written (ukind = 0)'
  end if
  write (*, '(a,i2,a,f13.6,a,4es9.2,a,4es9.2)') ' summary: T3 =', twoT, '/2, E =', et, ' MeV; outside (N_t <= 12 14 16 NLOW)', &
    outn, '; |U_t U_t^T - 1|', merge(devn, -1.0_dp, ukind == 1)
  ! ---- file of version 2
  open (newunit=u, file=part_name(fout), access='stream', form='unformatted', status='replace', action='write')
  ! layout: srg3file; the labels and nmax are those of the bare space at omega_s
  write (u) int([-2, h%twoJ, h%par, h%nmax, nlow, ds, dt], int32)
  write (u) omt, h%lambda, h%e0, et, h%omega
  write (u) int(ukind, int32)
  write (u) lab, ht, tm
  if (ukind == 1) write (u) ut
  if (crc >= 0) call srg3_write_source(u, crc, twoT)
  close (u)
  call rename_file(part_name(fout), fout)
  call system_clock(c1)
  write (*, '(a,a,a,f6.2,a,i1,a,f8.1,a)') ' wrote ', trim(fout), ' (omega', omt, ' MeV, ukind ', ukind, ',', &
    real(c1 - c0, dp) / rate, ' s)'
contains

  !> Stops unless the states of SRC with N <= h%nlow (all stored rows) are those of the block folder, the channel ch: the
  !> kinetic energy ts of the file is compared with the one between the states of ch.
  subroutine check_states(ch)
    type(chan), intent(in) :: ch
    type(pairop) :: op
    real(dp), allocatable :: t(:, :)
    if (ch%d /= h%dlow) error stop 'a3_freqconv: number of stored rows differs from the number of states'
    allocate (t(ch%d, ch%d))
    call pair_kinetic(h%omega, h%nlow, op)
    call a3_pair_matrix(ch, op, t)
    t = 0.5_dp * (t + transpose(t))
    call srg3_check_states(fsrc, ts, t)
    write (*, '(a,i3,a,i6,a)') ' three-nucleon states of the source file compared with the block folder up to N =', h%nlow, &
      ' (', ch%d, ' states): the same'
  end subroutine check_states
end program a3_freqconv
