!> Antisymmetric oscillator basis of three nucleons in Jacobi momenta
!>   p = (k1 - k2)/2  (pi_1 = p b sqrt(2)),   q = k3 in the c.m. frame  (pi_2 = q b sqrt(3/2)),   b^2 = hbar^2/(m omega).
!>
!> LS blocks (N, L, S, T): pair-antisymmetric states |(n1 l1, n2 l2) L, (s 1/2) S, (t 1/2) T>, (-1)^(l1+s+t) = -1.
!> The exchange of the nucleons 2 and 3 is P23 = [(-1)^l2 exp(theta G)] x [spin recoupling] x [isospin recoupling]
!> with theta = -60 degrees (ho_lib); the antisymmetriser on pair-antisymmetric states is (1 - 2 P23)/3.  Its
!> eigenvectors with eigenvalue 1 are the antisymmetric states (columns of cfp).
!>
!> Channel (J, parity, T), N <= nmax: the antisymmetric states of all blocks with (L S) J, expanded in the jj basis
!> |(n1 (l1 s) j1 t), (n2 (l2 1/2) I); J> by the matrix B.  For an operator O_12 of the pair, B^T O B is its matrix
!> between antisymmetric states.
module a3basis
  use kinds, only: int32, dp, pi
  use sysutil, only: process_id, rename_file
  use fastla, only: tmm, symeig
  use ho_lib, only: ho_init, tri, cgc, ninej, twoblock, twoblock_make, twoblock_gen, expm_skew, phase
  use pairme, only: pairop, pair_get, pair_isospin
  implicit none
  private
  public :: lsblock, a3set, a3_build, chan, a3_chan, a3_pair_matrix, theta23, a3_maxdev, a3_free_chan, a3_cache, &
            a3_set_cache
  real(dp), parameter :: theta23 = -pi / 3.0_dp
  !> The antisymmetric states are fixed only up to rotations within a block; every block is therefore computed
  !> once and kept in this folder, so that all programs use the same states.  GENDENS_ROOT is the top folder of the
  !> repository; the Makefile sets it at compile time (preprocessor), so the default does not depend on where a program runs.
  !> Programs whose results must refer to the same states set the same folder with a3_set_cache.
  character(400), protected :: a3_cache = GENDENS_ROOT//'/hobasis/output/cfp'
  real(dp), protected :: a3_maxdev = 0.0_dp   !< largest |e (e - 1)| of the eigenvalues e of the antisymmetrisers built so far

  type lsblock
    integer :: N = 0, L = 0, twoS = 0, twoT = 0, dna = 0, d = 0
    integer, allocatable :: n1(:), l1(:), n2(:), l2(:), s(:), t(:)
    real(dp), allocatable :: cfp(:, :)           !< (dna, d)
    integer, allocatable :: pos(:, :, :, :)      !< (n1, l1, l2, s) -> index of the state (0: absent); optional
  end type lsblock

  type a3set
    integer :: nmax = -1, lmax = -1, twoT = 1
    type(lsblock), allocatable :: b(:, :, :)     !< (0:nmax, 0:lmax, 2): N, L, (twoS + 1)/2
  end type a3set

  type chan
    integer :: twoJ = 1, par = 0, twoT = 1, nmax = 0, d = 0, dj = 0
    integer, allocatable :: aN(:), aL(:), aS(:), ai(:)                           !< antisymmetric states
    integer, allocatable :: n1(:), l1(:), s(:), j1(:), t(:), n2(:), l2(:), twoI(:)   !< jj states
    integer, allocatable :: idx(:, :, :, :, :, :, :)
    real(dp), allocatable :: B(:, :)             !< (dj, d)
  end type chan
contains

  !> <(s' 1/2) S | P23 | (s 1/2) S> for three spins 1/2 (twoS = 1, 3), from explicit Clebsch-Gordan coefficients
  subroutine spin_p23(twoS, x)
    integer, intent(in) :: twoS
    real(dp), intent(out) :: x(0:1, 0:1)
    integer :: s, sp, m1, m2, m3, M
    x = 0.0_dp; M = 1
    do s = 0, 1; do sp = 0, 1
      do m1 = -1, 1, 2; do m2 = -1, 1, 2; do m3 = -1, 1, 2
        if (m1 + m2 + m3 /= M) cycle
        x(sp, s) = x(sp, s) + cgc(1, m1, 1, m2, 2 * sp, m1 + m2) * cgc(2 * sp, m1 + m2, 1, m3, twoS, M) &
                            * cgc(1, m1, 1, m3, 2 * s, m1 + m3) * cgc(2 * s, m1 + m3, 1, m2, twoS, M)
      end do; end do; end do
    end do; end do
  end subroutine spin_p23

  !> Folder of the blocks for all later calls of a3_build.
  subroutine a3_set_cache(dir)
    character(*), intent(in) :: dir
    if (len_trim(dir) == 0) error stop 'a3_set_cache: empty folder name'
    if (len_trim(dir) > len(a3_cache)) error stop 'a3_set_cache: the path is too long'
    a3_cache = trim(dir)
  end subroutine a3_set_cache

  !> Antisymmetric states of all LS blocks with N <= nmax, L <= lmax and isospin twoT / 2: eigenvectors with
  !> eigenvalue 1 of the antisymmetriser, read from the cache folder a3_cache or computed and stored there. withpos =
  !> .true. also fills the index (n1, l1, l2, s) -> state of each block.
  subroutine a3_build(set, nmax, lmax, twoT, verbose, withpos)
    type(a3set), intent(out) :: set
    integer, intent(in) :: nmax, lmax, twoT
    logical, intent(in) :: verbose
    logical, intent(in), optional :: withpos
    type(twoblock) :: tb
    real(dp), allocatable :: g(:, :), e(:, :), a(:, :), w(:)
    real(dp) :: xs(0:1, 0:1), xt(0:1, 0:1)
    integer, allocatable :: orb(:)
    integer :: N, L, iS, twoS, k, i, j, s, t, o, pass, nas
    integer(int32) :: hd(2)
    integer :: u
    logical :: have_e, ex
    character(500) :: fn, tmp
    call ho_init()
    set%nmax = nmax; set%lmax = lmax; set%twoT = twoT
    call execute_command_line('mkdir -p "' // trim(a3_cache) // '"')
    allocate (set%b(0:nmax, 0:lmax, 2))
    call spin_p23(twoT, xt)
    do N = 0, nmax
      do L = 0, min(lmax, N)
        call twoblock_make(N, L, tb)
        if (tb%d == 0) cycle
        have_e = .false.
        do iS = 1, 2
          twoS = 2 * iS - 1
          associate (b => set%b(N, L, iS))
            b%N = N; b%L = L; b%twoS = twoS; b%twoT = twoT
            do pass = 1, 2
              k = 0
              do o = 1, tb%d
                do s = 0, 1
                  if (.not. tri(2 * s, 1, twoS)) cycle
                  t = pair_isospin(tb%l1(o), s)
                  if (.not. tri(2 * t, 1, twoT)) cycle
                  k = k + 1
                  if (pass == 2) then
                    b%n1(k) = tb%n1(o); b%l1(k) = tb%l1(o); b%n2(k) = tb%n2(o); b%l2(k) = tb%l2(o); b%s(k) = s; b%t(k) = t
                    orb(k) = o
                  end if
                end do
              end do
              if (pass == 1) then
                b%dna = k
                allocate (b%n1(k), b%l1(k), b%n2(k), b%l2(k), b%s(k), b%t(k))
                if (allocated(orb)) deallocate (orb)
                allocate (orb(k))
              end if
            end do
            if (b%dna == 0) cycle
            if (present(withpos)) then
              if (withpos) then
                allocate (b%pos(0:N / 2, 0:N, 0:N, 0:1)); b%pos = 0
                do k = 1, b%dna
                  b%pos(b%n1(k), b%l1(k), b%l2(k), b%s(k)) = k
                end do
              end if
            end if
            write (fn, '(a,a,i0,a,i0,a,i0,a,i0,a)') trim(a3_cache), '/cfp_T', twoT, '_N', N, '_L', L, '_S', twoS, '.bin'
            inquire (file=fn, exist=ex)
            if (ex) then
              open (newunit=u, file=fn, access='stream', form='unformatted', status='old', action='read')
              read (u) hd
              if (hd(1) /= b%dna) error stop 'a3_build: cached block does not fit'
              b%d = hd(2); allocate (b%cfp(b%dna, b%d)); read (u) b%cfp
              close (u)
              cycle
            end if
            if (.not. have_e) then
              allocate (g(tb%d, tb%d), e(tb%d, tb%d))
              call twoblock_gen(tb, g); call expm_skew(theta23, g, e)
              do i = 1, tb%d
                e(i, :) = phase(tb%l2(i)) * e(i, :)           ! spatial part of P23
              end do
              have_e = .true.
            end if
            call spin_p23(twoS, xs)
            allocate (a(b%dna, b%dna), w(b%dna))
            !$omp parallel do private(i, j)
            do j = 1, b%dna
              do i = 1, b%dna
                a(i, j) = -2.0_dp / 3.0_dp * e(orb(i), orb(j)) * xs(b%s(i), b%s(j)) * xt(b%t(i), b%t(j))
              end do
              a(j, j) = a(j, j) + 1.0_dp / 3.0_dp
            end do
            !$omp end parallel do
            call symeig(a, w)
            a3_maxdev = max(a3_maxdev, maxval(abs(w * (w - 1.0_dp))))
            nas = count(w > 0.5_dp)
            b%d = nas
            allocate (b%cfp(b%dna, nas))
            b%cfp = a(:, b%dna - nas + 1:b%dna)
            deallocate (a, w)
            write (tmp, '(a,a,i0)') trim(fn), '.tmp', process_id()
            open (newunit=u, file=tmp, access='stream', form='unformatted', status='replace', action='write')
            write (u) int([b%dna, b%d], int32); write (u) b%cfp
            close (u)
            call rename_file(tmp, fn)
          end associate
        end do
        if (have_e) deallocate (g, e)
      end do
      if (verbose) write (*, '(a,i3,a,2i7,a,es9.2)') '   N =', N, ': antisymmetric states with S = 1/2, 3/2 (all L <= lmax):', &
        sum(set%b(N, :, 1)%d), sum(set%b(N, :, 2)%d), ',  max |e(e-1)| so far', a3_maxdev
    end do
  end subroutine a3_build

  !> Releases the arrays of a channel.
  subroutine a3_free_chan(ch)
    type(chan), intent(inout) :: ch
    if (allocated(ch%B)) deallocate (ch%B)
    if (allocated(ch%idx)) deallocate (ch%idx)
  end subroutine a3_free_chan

  !> Channel (twoJ, par, T of the set) with N <= nmax (<= set%nmax); needs set%lmax >= J + 3/2.
  subroutine a3_chan(set, twoJ, par, nmax, ch, withB)
    type(a3set), intent(in) :: set
    integer, intent(in) :: twoJ, par, nmax
    type(chan), intent(out) :: ch
    logical, intent(in), optional :: withB
    integer :: N, L, iS, twoS, k, pass, n1, l1, s, j1, n2, l2, twoI, nm, i, kb, a0, ig, t
    real(dp) :: c
    logical :: wb
    wb = .true.; if (present(withB)) wb = withB
    if (2 * set%lmax < twoJ + 3 .and. set%lmax < nmax) error stop 'a3_chan: lmax of the set too small'
    ch%twoJ = twoJ; ch%par = par; ch%twoT = set%twoT; ch%nmax = nmax; nm = nmax / 2
    do pass = 1, 2
      k = 0
      do N = par, nmax, 2
        do L = 0, min(set%lmax, N)
          do iS = 1, 2
            twoS = 2 * iS - 1
            if (.not. tri(2 * L, twoS, twoJ)) cycle
            do i = 1, set%b(N, L, iS)%d
              k = k + 1
              if (pass == 2) then
                ch%aN(k) = N; ch%aL(k) = L; ch%aS(k) = twoS; ch%ai(k) = i
              end if
            end do
          end do
        end do
      end do
      if (pass == 1) then
        ch%d = k; allocate (ch%aN(k), ch%aL(k), ch%aS(k), ch%ai(k))
      end if
    end do
    allocate (ch%idx(0:nm, 0:nmax, 0:1, -1:1, 0:nm, 0:nmax, 2)); ch%idx = 0
    do pass = 1, 2
      k = 0
      do l1 = 0, nmax; do s = 0, 1
        t = pair_isospin(l1, s)
        if (.not. tri(2 * t, 1, set%twoT)) cycle
        do j1 = abs(l1 - s), l1 + s
          do l2 = mod(l1 + par, 2), nmax - l1, 2
            do twoI = abs(2 * l2 - 1), 2 * l2 + 1, 2
              if (.not. tri(2 * j1, twoI, twoJ)) cycle
              do n1 = 0, (nmax - l1 - l2) / 2; do n2 = 0, (nmax - l1 - l2) / 2 - n1
                k = k + 1
                if (pass == 2) then
                  ch%n1(k) = n1; ch%l1(k) = l1; ch%s(k) = s; ch%j1(k) = j1; ch%t(k) = t; ch%n2(k) = n2; ch%l2(k) = l2
                  ch%twoI(k) = twoI; ch%idx(n1, l1, s, j1 - l1, n2, l2, (twoI - 2 * l2 + 3) / 2) = k
                end if
              end do; end do
            end do
          end do
        end do
      end do; end do
      if (pass == 1) then
        ch%dj = k
        allocate (ch%n1(k), ch%l1(k), ch%s(k), ch%j1(k), ch%t(k), ch%n2(k), ch%l2(k), ch%twoI(k))
      end if
    end do
    if (.not. wb) return
    allocate (ch%B(ch%dj, ch%d)); ch%B = 0.0_dp
    a0 = 0
    do N = par, nmax, 2
      do L = 0, min(set%lmax, N)
        do iS = 1, 2
          twoS = 2 * iS - 1
          if (.not. tri(2 * L, twoS, twoJ)) cycle
          associate (b => set%b(N, L, iS))
            if (b%d > 0) then
              !$omp parallel do private(kb, j1, twoI, ig, c) schedule(dynamic, 8)
              do kb = 1, b%dna
                do j1 = abs(b%l1(kb) - b%s(kb)), b%l1(kb) + b%s(kb)
                  do twoI = abs(2 * b%l2(kb) - 1), 2 * b%l2(kb) + 1, 2
                    if (.not. tri(2 * j1, twoI, twoJ)) cycle
                    ig = ch%idx(b%n1(kb), b%l1(kb), b%s(kb), j1 - b%l1(kb), b%n2(kb), b%l2(kb), (twoI - 2 * b%l2(kb) + 3) / 2)
                    if (ig == 0) error stop 'a3_chan: jj state not found'
                    c = sqrt(real((2 * L + 1) * (twoS + 1) * (2 * j1 + 1) * (twoI + 1), dp)) &
                        * ninej(2 * b%l1(kb), 2 * b%l2(kb), 2 * L, 2 * b%s(kb), 1, twoS, 2 * j1, twoI, twoJ)
                    ch%B(ig, a0 + 1:a0 + b%d) = ch%B(ig, a0 + 1:a0 + b%d) + c * b%cfp(kb, :)
                  end do
                end do
              end do
              !$omp end parallel do
              a0 = a0 + b%d
            end if
          end associate
        end do
      end do
    end do
  end subroutine a3_chan

  !> m = B^T O_12 B for a pair operator (diagonal in the spectator and in j1, s)
  subroutine a3_pair_matrix(ch, op, m)
    type(chan), intent(in) :: ch
    type(pairop), intent(in) :: op
    real(dp), intent(out) :: m(ch%d, ch%d)
    real(dp), allocatable :: y(:, :)
    integer :: g, gp, l1, n1, il
    real(dp) :: v
    allocate (y(ch%dj, ch%d))
    !$omp parallel do private(gp, g, l1, n1, il, v) schedule(dynamic, 16)
    do gp = 1, ch%dj
      y(gp, :) = 0.0_dp
      do il = -2, 2, 2
        l1 = ch%l1(gp) + il
        if (l1 < 0 .or. abs(l1 - ch%j1(gp)) > ch%s(gp)) cycle
        do n1 = 0, (ch%nmax - l1 - ch%l2(gp)) / 2 - ch%n2(gp)
          g = ch%idx(n1, l1, ch%s(gp), ch%j1(gp) - l1, ch%n2(gp), ch%l2(gp), (ch%twoI(gp) - 2 * ch%l2(gp) + 3) / 2)
          if (g == 0) cycle
          v = pair_get(op, ch%j1(gp), ch%s(gp), ch%l1(gp), ch%n1(gp), l1, n1)
          if (v /= 0.0_dp) y(gp, :) = y(gp, :) + v * ch%B(g, :)
        end do
      end do
    end do
    !$omp end parallel do
    call tmm(ch%B, y, m)
  end subroutine a3_pair_matrix

end module a3basis
