!> 4He (J = 0, T = 0) in the antisymmetric Jacobi oscillator basis, N <= NMAX.
!>
!> Basis: antisymmetric three-nucleon states (a3basis; momenta p, q3) times the oscillator states of the fourth
!> nucleon, q4 = k4 in the c.m. frame (pi_3 = q4 b sqrt(4/3)).  The exchange of the nucleons 3 and 4 is
!>   P34 = [(-1)^l4 exp(theta34 G) on (pi_2, pi_3)] x [spin recoupling] x [isospin recoupling],  cos(theta34) = 1/3,
!> and the antisymmetriser on states antisymmetric in (1,2,3) is (1 - 3 P34)/4.  It is built in the LS scheme
!>   |((l1 l2)L3 l4)L, ((s 1/2)S3 1/2)S, L = S;  ((t 1/2)1/2 1/2)0>,  blocks (N, L),
!> and its eigenvectors with eigenvalue 1 are transformed to the scheme |[(L3 S3)J3, (l4 1/2)I4 = J3]0>, in which an
!> operator of the cluster (1,2,3) is diagonal in J3 and in the state of the fourth nucleon.
!>
!> Hamiltonian between antisymmetric states = cluster operator (3/2) T3 + 2 V_NN(3) + 4 V_3N, where T3 and V_NN(3) are
!> the kinetic energy and the sum of the pair forces of three nucleons.  With a file of a3_srg for a channel,
!> V_3N = H3(lambda) - T3 - V_NN(3)(lambda) (induced and evolved three-nucleon force); other channels: V_3N = 0.
!>
!>   he4_solve OMEGA NMAX POT WCOUL SRGPREFIX OUT     POT: charge-averaged potential (mesh 200 48 5 10 36); WCOUL:
!>                                                    weight of alpha/r in the isospin-1 pairs (1/3); SRGPREFIX: files
!>                                                    SRGPREFIX_J<2J><p|m>.bin of a3_srg, or none
!>   he4_solve OMEGA NMAX test C                      oscillator force: E = (9/2) hbar omega sqrt(4 C)
program he4_solve
  use kinds
  use fastla
  use ho_lib
  use pairme
  use a3basis
  implicit none
  type hmat
    integer :: d = 0, twoJ = 0, par = 0, l4 = 0
    logical :: srg = .false.
    real(dp), allocatable :: h(:, :)
    integer, allocatable :: off(:, :, :), cumn(:)
  end type hmat
  type rot2
    type(twoblock) :: tb
    real(dp), allocatable :: e(:, :)
    integer, allocatable :: idx(:, :, :)
  end type rot2
  type lsb
    integer :: d = 0, nsb = 0, d4 = 0
    integer, allocatable :: sN3(:), sL3(:), sS3(:), sn4(:), sl4(:), sc0(:), sd(:)
    real(dp), allocatable :: z(:, :)
  end type lsb
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
  character(400) :: arg, fpot, fsrg, fout, fn
  real(dp) :: omega, wc, cosc, theta34, x4s(0:1, 2, 2, 0:2), xi(0:1), maxdev4, e0, b, t0
  integer :: nmax, nk, twoJ, par, l4, k, i, j, N, L, n4, N3, L3, iS3, twoS3, sb, a, u, ntot, nz, iz, ncut, dcut, n4max, np
  integer :: nq, iq
  integer(4) :: hd(6)
  real(dp) :: rhd(4)
  logical :: test, ex
  type(a3set) :: set
  type(chan) :: ch
  type(pairop) :: opt, opv, opc
  type(hmat), allocatable :: hk(:)
  type(rot2), allocatable :: rot(:, :)
  type(lsb), allocatable :: lb(:, :)
  integer, allocatable :: kidx(:, :), segoff(:, :), seglen(:, :), zN(:)
  real(dp), allocatable :: tm(:, :), vm(:, :), vc(:, :), g(:, :), zj(:, :), hz(:, :), h4(:, :), w(:), hs(:, :), psi(:), rad(:, :), dens(:, :)
  real(dp) :: c9, ekin, r2, ff
  integer(8) :: c0, c1, rate

  call get_command_argument(1, arg); read (arg, *) omega
  call get_command_argument(2, arg); read (arg, *) nmax
  call get_command_argument(3, fpot)
  test = trim(fpot) == 'test'
  wc = 0.0_dp; fsrg = 'none'; fout = 'none'
  if (test) then
    call get_command_argument(4, arg); read (arg, *) cosc
  else
    call get_command_argument(4, arg); read (arg, *) wc
    call get_command_argument(5, fsrg); call get_command_argument(6, fout)
  end if
  call system_clock(c0, rate)
  call ho_init()
  theta34 = atan2(2.0_dp * sqrt(2.0_dp) / 3.0_dp, 1.0_dp / 3.0_dp)
  b = sqrt(hb2m / omega)
  write (*, '(a,f7.2,a,i3,a,f8.5,a)') ' 4He, omega =', omega, ' MeV, N <=', nmax, ', b =', b, ' fm'

  ! ---- pair operators
  call pair_kinetic(omega, nmax, opt)
  if (test) then
    call pair_r2(nmax, opv); opv%v = cosc * omega * opv%v
    write (*, '(a,f10.6,a,f14.8,a)') ' oscillator force, C =', cosc, ': exact E =', 4.5_dp * omega * sqrt(4.0_dp * cosc), ' MeV'
  else
    call pair_from_file(trim(fpot), mesh, omega, nmax, [0.0_dp, 1.0_dp, 0.0_dp], opv)
    call pair_coulomb(omega, nmax, wc, opc)
    write (*, '(a,a)') ' NN potential ', trim(fpot)
    write (*, '(a,f8.4,a,a)') ' Coulomb weight', wc, ', three-nucleon files ', trim(fsrg)
  end if

  ! ---- three-nucleon states and the cluster Hamiltonian of every channel
  call a3_build(set, nmax, nmax, 1, .false., withpos=.true.)
  call system_clock(c1); write (*, '(a,es9.2,a,f8.1,a)') ' three-nucleon states: antisymmetriser max |e(e-1)| =', a3_maxdev, ' (', real(c1 - c0, dp) / rate, ' s)'
  allocate (kidx(1:2 * nmax + 3, 0:1), hk(4 * nmax + 8)); kidx = 0; nk = 0
  do twoJ = 1, 2 * nmax + 3, 2
    do par = 0, 1
      l4 = (twoJ - 1) / 2; if (mod(l4, 2) /= par) l4 = (twoJ + 1) / 2
      if (l4 + par > nmax) cycle
      call a3_chan(set, twoJ, par, nmax - l4, ch)
      if (ch%d == 0) cycle
      nk = nk + 1; kidx(twoJ, par) = nk
      associate (hh => hk(nk))
        hh%d = ch%d; hh%twoJ = twoJ; hh%par = par; hh%l4 = l4
        allocate (hh%h(ch%d, ch%d), tm(ch%d, ch%d), vm(ch%d, ch%d), hh%off(0:nmax, 0:nmax, 2), hh%cumn(-1:nmax))
        hh%off = -1
        do a = 1, ch%d
          if (ch%ai(a) == 1) hh%off(ch%aN(a), ch%aL(a), (ch%aS(a) + 1) / 2) = a - 1
        end do
        do i = -1, nmax
          hh%cumn(i) = count(ch%aN <= i)
        end do
        call a3_pair_matrix(ch, opt, tm); call a3_pair_matrix(ch, opv, vm)
        hh%h = 1.5_dp * tm + 6.0_dp * vm
        if (.not. test) then
          write (fn, '(a,a,i0,a,a)') trim(fsrg), '_J', twoJ, 'pm'(par + 1:par + 1), '.bin'
          inquire (file=fn, exist=ex)
          if (ex .and. trim(fsrg) /= 'none') then
            open (newunit=u, file=fn, access='stream', form='unformatted', status='old', action='read')
            read (u) hd, rhd
            if (hd(1) /= twoJ .or. hd(2) /= par .or. hd(4) < nmax - l4) stop 'he4_solve: three-nucleon file does not fit'
            if (abs(rhd(1) - omega) > 1.0e-9_dp) stop 'he4_solve: omega of the three-nucleon file differs'
            allocate (g(hd(6), hd(6))); block
              integer(4), allocatable :: lab(:)
              allocate (lab(4 * hd(5))); read (u) lab
              if (any(lab(1:ch%d) /= ch%aN) .or. any(lab(3 * hd(5) + 1:3 * hd(5) + ch%d) /= ch%ai)) stop 'he4_solve: states of the three-nucleon file differ'
            end block
            read (u) g
            close (u)
            hh%h = 4.0_dp * g(1:ch%d, 1:ch%d) - 2.5_dp * tm - 6.0_dp * vm
            hh%srg = .true.
            deallocate (g)
          end if
          if (wc /= 0.0_dp) then
            allocate (vc(ch%d, ch%d)); call a3_pair_matrix(ch, opc, vc)
            hh%h = hh%h + 6.0_dp * vc
            deallocate (vc)
          end if
        end if
        hh%h = 0.5_dp * (hh%h + transpose(hh%h))
        deallocate (tm, vm)
      end associate
      call a3_free_chan(ch)
    end do
  end do
  call system_clock(c1)
  write (*, '(a,i4,a,i3,a,f8.1,a)') ' three-nucleon channels:', nk, ', with a file of a3_srg:', count(hk(1:nk)%srg), ' (', real(c1 - c0, dp) / rate, ' s)'
  do k = 1, nk
    if (hk(k)%srg) write (*, '(a,i3,a,a,a,i6)') '    J3 = ', hk(k)%twoJ, '/2', '+-'(hk(k)%par + 1:hk(k)%par + 1), ' dimension', hk(k)%d
  end do

  ! ---- spin and isospin recoupling, spatial exchange matrices
  do i = 0, 1
    do j = 1, 2; do k = 1, 2; do L = 0, 2
      x4s(i, j, k, L) = x4(2 * i, 2 * j - 1, 2 * k - 1, 2 * L)
    end do; end do; end do
    xi(i) = x4(2 * i, 1, 1, 0)
  end do
  allocate (rot(0:nmax, 0:nmax))
  do N = 0, nmax
    do L = 0, N
      associate (r => rot(N, L))
        call twoblock_make(N, L, r%tb)
        if (r%tb%d == 0) cycle
        allocate (g(r%tb%d, r%tb%d), r%e(r%tb%d, r%tb%d), r%idx(0:N / 2, 0:N, 0:N)); r%idx = 0
        call twoblock_gen(r%tb, g); call expm_skew(theta34, g, r%e)
        do i = 1, r%tb%d
          r%e(i, :) = phase(r%tb%l2(i)) * r%e(i, :)
          r%idx(r%tb%n1(i), r%tb%l1(i), r%tb%l2(i)) = i
        end do
        deallocate (g)
      end associate
    end do
  end do

  ! ---- antisymmetriser in the LS blocks (N, L)
  allocate (lb(0:nmax, 0:2)); maxdev4 = 0.0_dp
  do N = 0, nmax, 2
    do L = 0, 2
      call build_block(N, L, lb(N, L))
    end do
    call system_clock(c1)
    write (*, '(a,i3,a,3i6,a,3i6,a,es9.2,a,f8.1,a)') '   N =', N, ': states', lb(N, :)%d, ', antisymmetric', lb(N, :)%d4, &
      ',  max |e(e-1)|', maxdev4, ' (', real(c1 - c0, dp) / rate, ' s)'
  end do

  ! ---- antisymmetric states in the scheme with J3
  n4max = nmax / 2
  allocate (segoff(nk, 0:n4max), seglen(nk, 0:n4max)); ntot = 0; seglen = 0; segoff = 0
  do k = 1, nk
    do n4 = 0, n4max
      if (2 * n4 + hk(k)%l4 > nmax) cycle
      seglen(k, n4) = hk(k)%cumn(nmax - 2 * n4 - hk(k)%l4); segoff(k, n4) = ntot; ntot = ntot + seglen(k, n4)
    end do
  end do
  nz = sum(lb(:, :)%d4)
  write (*, '(a,i7,a,i7)') ' states of the 3+1 basis:', ntot, ', antisymmetric four-nucleon states:', nz
  allocate (zj(ntot, nz), zN(nz)); zj = 0.0_dp; iz = 0
  do N = 0, nmax, 2
    do L = 0, 2
      associate (bl => lb(N, L))
        if (bl%d4 == 0) cycle
        do sb = 1, bl%nsb
          N3 = bl%sN3(sb); L3 = bl%sL3(sb); iS3 = bl%sS3(sb); twoS3 = 2 * iS3 - 1; n4 = bl%sn4(sb); l4 = bl%sl4(sb)
          do twoJ = abs(2 * l4 - 1), 2 * l4 + 1, 2
            if (.not. tri(2 * L3, twoS3, twoJ)) cycle
            k = kidx(twoJ, mod(N3, 2))
            if (k == 0) stop 'he4_solve: channel missing'
            if (hk(k)%l4 /= l4 .or. hk(k)%off(N3, L3, iS3) < 0) stop 'he4_solve: inconsistent channel'
            c9 = (2 * L + 1) * (twoJ + 1) * ninej(2 * L3, 2 * l4, 2 * L, twoS3, 1, 2 * L, twoJ, twoJ, 0)
            i = segoff(k, n4) + hk(k)%off(N3, L3, iS3)
            zj(i + 1:i + bl%sd(sb), iz + 1:iz + bl%d4) = zj(i + 1:i + bl%sd(sb), iz + 1:iz + bl%d4) + c9 * bl%z(bl%sc0(sb) + 1:bl%sc0(sb) + bl%sd(sb), :)
          end do
        end do
        zN(iz + 1:iz + bl%d4) = N; iz = iz + bl%d4
        deallocate (bl%z)
      end associate
    end do
  end do
  allocate (hz(nz, nz))
  call tmm(zj, zj, hz)
  do i = 1, nz
    hz(i, i) = hz(i, i) - 1.0_dp
  end do
  write (*, '(a,es9.2)') ' orthonormality of the antisymmetric states in the J3 scheme: max deviation', maxval(abs(hz))
  deallocate (hz)

  ! ---- Hamiltonian
  allocate (hz(ntot, nz), h4(nz, nz))
  do k = 1, nk
    do n4 = 0, n4max
      i = segoff(k, n4); j = seglen(k, n4)
      if (j > 0) call mm(hk(k)%h(1:j, 1:j), zj(i + 1:i + j, :), hz(i + 1:i + j, :))
    end do
  end do
  call tmm(zj, hz, h4)
  h4 = 0.5_dp * (h4 + transpose(h4))
  deallocate (hz)
  call system_clock(c1); write (*, '(a,f8.1,a)') ' Hamiltonian built (', real(c1 - c0, dp) / rate, ' s)'
  write (*, '(a)') '    N    states          E (MeV)'
  do ncut = merge(0, max(0, nmax - 10), test), nmax, 2
    dcut = count(zN <= ncut)
    allocate (hs(dcut, dcut), w(dcut))
    hs = h4(1:dcut, 1:dcut); call symeig(hs, w)
    write (*, '(i5,i10,f17.8)') ncut, dcut, w(1)
    if (ncut == nmax) then
      e0 = w(1); allocate (psi(ntot)); psi = matmul(zj(:, 1:dcut), hs(:, 1))
    end if
    deallocate (hs, w)
  end do
  write (*, '(a,f14.8,a,es9.2)') ' E =', e0, ' MeV;  norm - 1 =', sum(psi**2) - 1.0_dp

  ! ---- kinetic energy check, radius, point form factor F(q) = <j0(q |r4 - R|)>
  if (.not. test) then
    np = n4max
    allocate (dens(0:np, 0:np))
    r2 = 0.0_dp
    do k = 1, nk
      l4 = hk(k)%l4
      do n4 = 0, n4max
        do i = 0, n4max
          j = min(seglen(k, n4), seglen(k, i))
          if (j == 0) cycle
          ff = dot_product(psi(segoff(k, n4) + 1:segoff(k, n4) + j), psi(segoff(k, i) + 1:segoff(k, i) + j))
          if (i == n4) r2 = r2 + ff * (2 * n4 + l4 + 1.5_dp)
          if (i == n4 + 1) r2 = r2 + 2.0_dp * ff * sqrt((n4 + 1) * (n4 + l4 + 1.5_dp))
        end do
      end do
    end do
    r2 = r2 * (0.75_dp * b)**2 * 4.0_dp / 3.0_dp
    write (*, '(a,f10.6,a)') ' point radius sqrt(<(r4 - R)^2>) =', sqrt(r2), ' fm'
    write (*, '(a)') '   q (fm^-1)       F(q)'
    nq = 16
    do iq = 0, nq
      write (*, '(f10.4,f16.10)') 0.1_dp * iq, formfactor(0.1_dp * iq)
    end do
    if (trim(fout) /= 'none') then
      open (newunit=u, file=trim(fout), access='stream', form='unformatted', status='replace', action='write')
      write (u) int([nmax, nk, n4max, ntot], 4); write (u) omega, e0
      do k = 1, nk
        write (u) int([hk(k)%twoJ, hk(k)%par, hk(k)%l4, hk(k)%d], 4), int(segoff(k, :), 4), int(seglen(k, :), 4)
      end do
      write (u) psi
      close (u)
      write (*, '(a,a)') ' wrote ', trim(fout)
    end if
  end if
  ekin = 0.0_dp; t0 = 0.0_dp
  call system_clock(c1); write (*, '(a,f8.1,a)') ' total time', real(c1 - c0, dp) / rate, ' s'
contains

  !> <((s 1/2)S3' 1/2)S | P34 | ((s 1/2)S3 1/2)S> for four spins 1/2; arguments twice the quantum numbers
  real(dp) function x4(s2, s3p, s3, stot) result(x)
    integer, intent(in) :: s2, s3p, s3, stot
    integer :: m1, m2, m3, m4
    x = 0.0_dp
    if (.not. (tri(s2, 1, s3p) .and. tri(s2, 1, s3) .and. tri(s3p, 1, stot) .and. tri(s3, 1, stot))) return
    do m1 = -1, 1, 2; do m2 = -1, 1, 2; do m3 = -1, 1, 2; do m4 = -1, 1, 2
      if (m1 + m2 + m3 + m4 /= stot) cycle
      x = x + cgc(1, m1, 1, m2, s2, m1 + m2) * cgc(s2, m1 + m2, 1, m3, s3p, m1 + m2 + m3) * cgc(s3p, m1 + m2 + m3, 1, m4, stot, stot) &
            * cgc(1, m1, 1, m2, s2, m1 + m2) * cgc(s2, m1 + m2, 1, m4, s3, m1 + m2 + m4) * cgc(s3, m1 + m2 + m4, 1, m3, stot, stot)
    end do; end do; end do; end do
  end function x4

  subroutine build_block(N, L, bl)
    integer, intent(in) :: N, L
    type(lsb), intent(out) :: bl
    integer :: pass, k, n4, l4, N3, L3, iS3, n1, l1, s, t, n2, l2, sb, g, y, yp, lam, N24, bta, lmin, lmax, nlam
    integer, allocatable :: ysb(:), ybt(:), yl2(:), yn2(:), posy(:, :)
    real(dp), allocatable :: c6(:, :), pg(:, :), eg(:, :), wk(:, :), m(:, :), mg(:, :), ev(:)
    real(dp) :: v
    do pass = 1, 2
      k = 0; bl%d = 0
      do l4 = 0, N
        do n4 = 0, (N - l4) / 2
          N3 = N - 2 * n4 - l4
          do L3 = abs(L - l4), min(L + l4, N3)
            do iS3 = 1, 2
              if (.not. tri(2 * iS3 - 1, 1, 2 * L)) cycle
              if (set%b(N3, L3, iS3)%d == 0) cycle
              k = k + 1
              if (pass == 2) then
                bl%sN3(k) = N3; bl%sL3(k) = L3; bl%sS3(k) = iS3; bl%sn4(k) = n4; bl%sl4(k) = l4
                bl%sc0(k) = bl%d; bl%sd(k) = set%b(N3, L3, iS3)%d
              end if
              bl%d = bl%d + set%b(N3, L3, iS3)%d
            end do
          end do
        end do
      end do
      if (pass == 1) then
        bl%nsb = k
        allocate (bl%sN3(k), bl%sL3(k), bl%sS3(k), bl%sn4(k), bl%sl4(k), bl%sc0(k), bl%sd(k))
      end if
    end do
    if (bl%d == 0) return
    allocate (m(bl%d, bl%d)); m = 0.0_dp
    do l1 = 0, N
      do n1 = 0, (N - l1) / 2
        N24 = N - 2 * n1 - l1
        do s = 0, 1
          t = pair_isospin(l1, s)
          ! rows of the group: states of the sub-blocks with this pair state
          do pass = 1, 2
            g = 0
            do sb = 1, bl%nsb
              associate (b3 => set%b(bl%sN3(sb), bl%sL3(sb), bl%sS3(sb)))
                if (2 * n1 + l1 > b3%N) cycle
                do l2 = abs(b3%L - l1), min(b3%L + l1, b3%N - 2 * n1 - l1)
                  if (mod(b3%N - 2 * n1 - l1 - l2, 2) /= 0) cycle
                  bta = b3%pos(n1, l1, l2, s)
                  if (bta == 0) cycle
                  g = g + 1
                  if (pass == 2) then
                    ysb(g) = sb; ybt(g) = bta; yl2(g) = l2; yn2(g) = (b3%N - 2 * n1 - l1 - l2) / 2
                  end if
                end do
              end associate
            end do
            if (pass == 1) then
              if (allocated(ysb)) deallocate (ysb, ybt, yl2, yn2)
              allocate (ysb(g), ybt(g), yl2(g), yn2(g))
            end if
          end do
          if (g == 0) cycle
          lmin = abs(L - l1); lmax = min(L + l1, N24); nlam = lmax - lmin + 1
          if (nlam <= 0) cycle
          allocate (c6(g, lmin:lmax), posy(g, lmin:lmax), pg(g, g), eg(g, bl%d), wk(g, bl%d), mg(bl%d, bl%d))
          c6 = 0.0_dp; posy = 0
          do y = 1, g
            sb = ysb(y); l2 = yl2(y); l4 = bl%sl4(sb); L3 = bl%sL3(sb)
            do lam = max(lmin, abs(l2 - l4)), min(lmax, l2 + l4)
              if (rot(N24, lam)%tb%d == 0) cycle
              posy(y, lam) = rot(N24, lam)%idx(yn2(y), l2, l4)
              if (posy(y, lam) == 0) stop 'build_block: orbital state not found'
              c6(y, lam) = phase(l1 + l2 + l4 + L) * sqrt(real((2 * L3 + 1) * (2 * lam + 1), dp)) &
                           * sixj(2 * l1, 2 * l2, 2 * L3, 2 * l4, 2 * L, 2 * lam)
            end do
          end do
          !$omp parallel do private(y, yp, lam, v) schedule(dynamic, 8)
          do y = 1, g
            do yp = 1, g
              v = 0.0_dp
              do lam = lmin, lmax
                if (posy(y, lam) == 0 .or. posy(yp, lam) == 0) cycle
                v = v + c6(yp, lam) * rot(N24, lam)%e(posy(yp, lam), posy(y, lam)) * c6(y, lam)
              end do
              pg(yp, y) = v * xi(t) * x4s(s, bl%sS3(ysb(yp)), bl%sS3(ysb(y)), L)
            end do
          end do
          !$omp end parallel do
          eg = 0.0_dp
          do y = 1, g
            sb = ysb(y)
            eg(y, bl%sc0(sb) + 1:bl%sc0(sb) + bl%sd(sb)) = set%b(bl%sN3(sb), bl%sL3(sb), bl%sS3(sb))%cfp(ybt(y), :)
          end do
          call mm(pg, eg, wk); call tmm(eg, wk, mg)
          m = m + mg
          deallocate (c6, posy, pg, eg, wk, mg)
        end do
      end do
    end do
    m = -0.75_dp * 0.5_dp * (m + transpose(m))
    do k = 1, bl%d
      m(k, k) = m(k, k) + 0.25_dp
    end do
    allocate (ev(bl%d))
    call symeig(m, ev)
    maxdev4 = max(maxdev4, maxval(abs(ev * (ev - 1.0_dp))))
    bl%d4 = count(ev > 0.5_dp)
    allocate (bl%z(bl%d, bl%d4))
    bl%z = m(:, bl%d - bl%d4 + 1:bl%d)
  end subroutine build_block

  !> F(q) = <Psi| j0(q |r4 - R|) |Psi>,  r4 - R = (3/4) b sqrt(4/3) rho
  real(dp) function formfactor(q) result(f)
    use quadrature, only: gauleg
    real(dp), intent(in) :: q
    integer, parameter :: ng = 400
    real(dp), save :: xg(ng), wg(ng)
    logical, save :: first = .true.
    real(dp), allocatable :: r(:, :), jm(:, :)
    real(dp) :: sc, x, d12
    integer :: k, l4, n, m, ig, len
    if (first) then
      call gauleg(ng, xg, wg); x = sqrt(2.0_dp * nmax + 3.0_dp) + 8.0_dp
      xg = 0.5_dp * x * (xg + 1.0_dp); wg = 0.5_dp * x * wg; first = .false.
    end if
    sc = q * 0.75_dp * b * sqrt(4.0_dp / 3.0_dp)
    allocate (r(0:n4max, ng), jm(0:n4max, 0:n4max))
    f = 0.0_dp
    do l4 = 0, nmax
      if (.not. any(hk(1:nk)%l4 == l4)) cycle
      do ig = 1, ng
        call ho_radial(n4max, l4, xg(ig), r(:, ig))
      end do
      do n = 0, n4max; do m = 0, n4max
        jm(m, n) = 0.0_dp
        do ig = 1, ng
          x = sc * xg(ig)
          if (x > 1.0e-8_dp) then
            jm(m, n) = jm(m, n) + wg(ig) * xg(ig)**2 * r(m, ig) * r(n, ig) * sin(x) / x
          else
            jm(m, n) = jm(m, n) + wg(ig) * xg(ig)**2 * r(m, ig) * r(n, ig)
          end if
        end do
        jm(m, n) = jm(m, n) * phase(m + n)
      end do; end do
      do k = 1, nk
        if (hk(k)%l4 /= l4) cycle
        do n = 0, n4max; do m = 0, n4max
          len = min(seglen(k, n), seglen(k, m))
          if (len == 0) cycle
          d12 = dot_product(psi(segoff(k, n) + 1:segoff(k, n) + len), psi(segoff(k, m) + 1:segoff(k, m) + len))
          f = f + d12 * jm(m, n)
        end do; end do
      end do
    end do
  end function formfactor
end program he4_solve
