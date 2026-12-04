!> One-nucleon density of 4He (J = 0: the point form factor F(q) = <exp(i q.(r_i - R))>) from the wave function of the
!> SRG-evolved Hamiltonian (he4_solve), with the transformation of the operator undone up to three-nucleon clusters:
!>
!>   F(q) = F_lambda(q) + 3 Delta_3(q) - 3 Delta_2(q),
!>   Delta_3 = <Psi| U3 o_3 U3^T - o_3 |Psi>,  U3: transformation of the nucleons 1 2 3 (files of a3_srg),
!>   Delta_2 = <Psi| U2 o_1 U2^T - o_1 |Psi>,  U2: transformation of the pair 1 2 (file of ../srg/srg_nn).
!>
!> Delta_3 (basis of he4_solve; x2 = r3 - R12, x3 = r4 - R123, r3 - R = (2/3) x2 - x3/4):
!>   o_3 = sum_L 4 pi [j_L(2 q x2/3) Y_L(x2)] . [j_L(q x3/4) Y_L(x3)],   L = 0 ... LMAX.
!> Delta_2 (wave function transformed to the coordinates of the pairs 12 and 34; x1 = r1 - r2, y = R34 - R12,
!>   r1 - R = x1/2 - y/2):  o_1 = sum_L 4 pi [j_L(q x1/2) Y_L(x1)] . [j_L(q y/2) Y_L(y)],  L = 0, 2, ... LMAX2 (odd L vanish
!>   for an antisymmetric state).
!>
!> Spin-orbit function S(q) = <(j_1(q r)/r) sigma.l> (r, l of one nucleon relative to the centre of mass), which fixes
!> the spin-flip entries of the density with one power of the nucleon momentum:
!>   S = -sqrt(2) <exp(i q.r) qhat.[p x sigma]^1>;  with r = a u + c w, p = alpha P_u + gamma P_w and the average over qhat
!>   S = -sqrt(2) (4 pi/3) sum_{ma mb} i^(ma+mb) ma^ mb^ <ma 0 mb 0|1 0> j_ma(a q u) j_mb(c q w)
!>         { -sqrt(3) alpha (-1)^mb / mb^  Y_mb(w) . [Y_ma(u) x [P_u x sigma]^1]^mb
!>           + 3 gamma (-1)^mb sum_k {ma mb 1; 1 1 k} [Y_ma(u) x sigma]^k . [Y_mb(w) x P_w]^k },      |ma - mb| = 1.
!>   (in the code c < 0 is assumed for both nucleons: the tables are made with |c| and the sign (-1)^mb of j_mb is in
!>   the factor of the term, routine so_terms)
!>   nucleon 3: u = x2, w = x3, a = 2/3, c = -1/4, alpha = 1, gamma = -1/3 (sigma of nucleon 3);
!>   nucleon 1: u = x1, w = y,  a = 1/2, c = -1/2, alpha = 1, gamma = -1/2 (sigma of nucleon 1, pair spin s -> s').
!> S is transformed back like F: S_lambda + 3 Delta_3 - 3 Delta_2 (multipoles ma, mb <= LSO).
!>
!>   he4_back WF SRGPREFIX UFILE QFILE OUT [LMAX [NPAIR [LMAX2 [LSO]]]]
!>     LSO: largest multipole of the spin-orbit function (default -1: S is not transformed back)
!>     WF: wave function of he4_solve; SRGPREFIX: files SRGPREFIX_J<2J><p|m>.bin; UFILE: pair transformation (mesh 200 48 5
!>     10 36); QFILE: one point per line, either "energy(MeV) angle(deg)" of the photon in the c.m. frame
!>     (q = 2 (energy/hbarc) sin(angle/2); a line with two numbers is read like this) or one momentum q (fm^-1);
!>     NPAIR: quanta of the pair basis in which U2 acts (default 80, not below the N of the wave function).
program he4_back
  use kinds
  use fastla
  use ho_lib
  use ho_ops
  use pairme
  use a3basis
  use he4_wf
  use omp_lib
  implicit none
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
  type tblk
    integer :: j1 = 0, s = 0, par1 = 0, lam = 0, s34 = 0, np = 0, nc = 0
    integer, allocatable :: pn(:), pl(:), c34(:), cy(:)
    real(dp), allocatable :: t(:, :, :, :)
  end type tblk
  !> reduced matrix elements of an operator of one coordinate: v(n', n, l, id), l' = l - D + 2 id
  type otab
    integer :: D = 0
    real(dp), allocatable :: v(:, :, :, :)
  end type otab
  type emat
    logical :: done = .false.
    type(twoblock) :: tb
    real(dp), allocatable :: e(:, :)
  end type emat
  character(400) :: arg, fwf, fsrg, fu, fq, fout, fn
  real(dp) :: q, t0, val, phi, nrm
  integer :: nqv, lmax3, npair, k, kp, i, j, u, ios, d, nmb, L, iq
  integer :: l4, l4p, n, m, twoJ, twoJp, np, s, j1, par1, l1, n1, s34, lam, nc, l34, ly, nr, p, l2, n2, n4, iI, iJ, twoI, twoJ3, g
  integer :: npm, lmax2, nblk, ib, ibp
  integer, allocatable :: c34(:)
  real(dp) :: sf, sd
  logical :: full
  type(emat), allocatable :: ec(:, :)
  type(tblk), allocatable :: tb2(:)
  type(pairop) :: uop
  integer, allocatable :: pn(:), pl(:), cidx(:, :), cly(:)
  real(dp), allocatable :: qv(:), en(:), an(:), so4(:), ra(:, :, :, :), rb(:, :, :, :)
  real(dp), allocatable :: f4(:), s31(:, :), d3(:, :), f22(:, :), d2(:, :), sm(:, :), sm0(:, :), t(:, :, :, :)
  real(dp), allocatable :: c9(:, :, :, :), als(:), ap(:)
  real(dp), allocatable :: gen(:, :)
  integer :: lso, lpr, ma, mb, it, kr, Dw, Dv, nt, gl(3), id4
  real(dp) :: pref, coef, cgl(3)
  type(otab) :: ow(3), ov
  real(dp), allocatable :: wt(:, :, :, :, :, :), s3so(:), d3so(:), s1so(:), d2so(:)

  call get_command_argument(1, fwf); call get_command_argument(2, fsrg); call get_command_argument(3, fu)
  call get_command_argument(4, fq); call get_command_argument(5, fout)
  lmax3 = 2; npair = 80; lmax2 = 2; lso = -1
  if (command_argument_count() >= 9) then; call get_command_argument(9, arg); read (arg, *) lso; end if
  if (command_argument_count() >= 6) then; call get_command_argument(6, arg); read (arg, *) lmax3; end if
  if (command_argument_count() >= 7) then; call get_command_argument(7, arg); read (arg, *) npair; end if
  if (command_argument_count() >= 8) then; call get_command_argument(8, arg); read (arg, *) lmax2; end if
  t0 = omp_get_wtime()

  ! ---- wave function
  call he4_read_wf(trim(fwf))
  if (npair < nmax) stop 'he4_back: NPAIR must not be smaller than the N of the wave function'

  ! ---- momenta; q(0) is a small value for the radii
  open (newunit=u, file=trim(fq), status='old', action='read')
  nqv = 0
  do
    read (u, '(a)', iostat=ios) arg
    if (ios /= 0) exit
    if (len_trim(arg) > 0) nqv = nqv + 1
  end do
  rewind (u)
  allocate (qv(0:nqv), en(0:nqv), an(0:nqv)); qv(0) = 0.02_dp; en = -1.0_dp; an = 0.0_dp
  i = 0
  do while (i < nqv)
    read (u, '(a)') arg
    if (len_trim(arg) == 0) cycle
    i = i + 1
    read (arg, *, iostat=ios) en(i), an(i)
    if (ios == 0) then
      qv(i) = 2.0_dp * en(i) / hbarc * sin(0.5_dp * an(i) * pi / 180.0_dp)        ! photon energy and angle in the c.m. frame
    else
      en(i) = -1.0_dp; read (arg, *) qv(i)
    end if
  end do
  close (u)

  ! ---- three-nucleon amplitudes in the jj basis: x0 (wave function), x (wave function transformed back with U3^T)
  call he4_three(trim(fsrg))
  write (*, '(a,i3,a,f6.3,a,f8.1,a)') ' channels with a three-nucleon transformation:', count(kc%srg), ', lambda =', lambda, ' fm^-1 (', omp_get_wtime() - t0, ' s)'
  write (*, '(a)') '   J3   weight in Psi   norm of U3^T Psi (same channel)'
  do k = 1, nk
    if (sum(kc(k)%x0**2) > 1.0e-5_dp) write (*, '(i4,a,a,2f16.10)') kc(k)%twoJ, '/2', '+-'(kc(k)%par + 1:kc(k)%par + 1), sum(kc(k)%x0**2), sum(kc(k)%x**2)
  end do
  flush (6)

  ! ---- radial functions
  npm = npair / 2; nmb = max(nbmax / 2, npm) + 1; lpr = max(nbmax, 9) + 2
  call ho_ops_init(nmb, lpr + 1, max(nbmax, npair))

  ! =============================== nucleon 4, and Delta_3 ===============================
  allocate (f4(0:nqv), s31(0:lmax3, 0:nqv), d3(0:lmax3, 0:nqv), sm(0:n4max, 0:n4max), sm0(0:n4max, 0:n4max))
  s31 = 0.0_dp; d3 = 0.0_dp; f4 = 0.0_dp
  allocate (so4(0:nqv), s3so(0:nqv), d3so(0:nqv), s1so(0:nqv), d2so(0:nqv)); so4 = 0.0_dp; s3so = 0.0_dp; d3so = 0.0_dp; s1so = 0.0_dp; d2so = 0.0_dp
  do iq = 0, nqv
    q = qv(iq)
    ! spin-orbit function <(j_1(q r)/r) sigma.l> of nucleon 4: r = (3/4) x3, l = (3/4) x3 x q4
    call radtab(0, 0.75_dp * q * b * sqrt(4.0_dp / 3.0_dp), n4max, nmax, rb, .true.)
    do k = 1, nk
      val = (0.25_dp * kc(k)%twoJ * (kc(k)%twoJ + 2) - kc(k)%l4 * (kc(k)%l4 + 1) - 0.75_dp) / (b * sqrt(4.0_dp / 3.0_dp))
      do n = 0, n4max; do m = 0, n4max
        j = min(seglen(k, n), seglen(k, m))
        if (j > 0) so4(iq) = so4(iq) + val * rb(m, n, kc(k)%l4, 0) * dot_product(psi(segoff(k, n) + 1:segoff(k, n) + j), psi(segoff(k, m) + 1:segoff(k, m) + j))
      end do; end do
    end do
    call radtab(0, 0.75_dp * q * b * sqrt(4.0_dp / 3.0_dp), n4max, nmax, rb)
    do k = 1, nk
      do n = 0, n4max; do m = 0, n4max
        j = min(seglen(k, n), seglen(k, m))
        if (j > 0) f4(iq) = f4(iq) + rb(m, n, kc(k)%l4, 0) * dot_product(psi(segoff(k, n) + 1:segoff(k, n) + j), psi(segoff(k, m) + 1:segoff(k, m) + j))
      end do; end do
    end do
    do L = 0, lmax3
      call radtab(L, q * (2.0_dp / 3.0_dp) * b * sqrt(1.5_dp), nbmax / 2, nbmax, ra)
      call radtab(L, q * 0.25_dp * b * sqrt(4.0_dp / 3.0_dp), n4max, nmax, rb)
      do kp = 1, nk; do k = 1, nk
        twoJ = kc(k)%twoJ; twoJp = kc(kp)%twoJ; l4 = kc(k)%l4; l4p = kc(kp)%l4
        if (.not. tri(twoJp, twoJ, 2 * L)) cycle
        if (mod(kc(kp)%par + kc(k)%par + L, 2) /= 0) cycle
        if (abs(l4p - l4) > L .or. l4p + l4 < L) cycle
        val = phase(l4p + (1 + twoJ) / 2 + L) * sqrt(real((twoJp + 1) * (twoJ + 1), dp)) * sixj(2 * l4p, twoJp, 1, twoJ, 2 * l4, 2 * L) &
              * redy(l4p, L, l4) * phase((l4 - l4p - L) / 2) * fpi / sqrt(real((twoJp + 1) * (twoJ + 1), dp))
        if (val == 0.0_dp) cycle
        call contract(kc(kp), kc(k), L)
        do n = 0, n4max; do m = 0, n4max
          s31(L, iq) = s31(L, iq) + val * rb(m, n, l4, (l4p - l4 + L) / 2) * sm0(m, n)
          d3(L, iq) = d3(L, iq) + val * rb(m, n, l4, (l4p - l4 + L) / 2) * (sm(m, n) - sm0(m, n))
        end do; end do
      end do; end do
    end do
    ! spin-orbit function of nucleon 3: it = 1 momentum of x2, it = 2 momentum of x3
    if (lso >= 1) then
      do ma = 0, lso; do mb = 0, lso
        if (abs(ma - mb) /= 1) cycle
        pref = sqrt(2.0_dp) * fpi / 3.0_dp * sqrt(real((2 * ma + 1) * (2 * mb + 1), dp)) * cgc(2 * ma, 0, 2 * mb, 0, 2, 0)
        do it = 1, 2
          do kr = merge(mb, max(abs(ma - 1), abs(mb - 1)), it == 1), merge(mb, min(ma + 1, mb + 1), it == 1)
            call so_terms(it, ma, mb, kr, 1.0_dp, -1.0_dp / 3.0_dp, nt, gl, cgl, coef)
            if (nt == 0 .or. coef == 0.0_dp) cycle
            do i = 1, nt
              call orbtab(2 - it, ma, gl(i), q * (2.0_dp / 3.0_dp) * b * sqrt(1.5_dp), 1.0_dp / (b * sqrt(1.5_dp)), nbmax / 2, nbmax, ow(i))
            end do
            Dw = ow(1)%D
            call make_wt(kr, Dw, nt, nbmax / 2, nbmax)
            call orbtab(it - 1, mb, kr, q * 0.25_dp * b * sqrt(4.0_dp / 3.0_dp), 1.0_dp / (b * sqrt(4.0_dp / 3.0_dp)), n4max, nmax, ov)
            Dv = ov%D
            do kp = 1, nk; do k = 1, nk
              twoJ = kc(k)%twoJ; twoJp = kc(kp)%twoJ; l4 = kc(k)%l4; l4p = kc(kp)%l4
              if (.not. tri(twoJp, twoJ, 2 * kr)) cycle
              if (mod(kc(kp)%par + kc(k)%par + Dw, 2) /= 0) cycle
              id4 = l4p - l4 + Dv
              if (id4 < 0 .or. id4 > 2 * Dv .or. mod(id4, 2) /= 0) cycle
              id4 = id4 / 2
              val = pref * coef * phase(l4p + (1 + twoJ) / 2 + kr) * sixj(2 * l4p, twoJp, 1, twoJ, 2 * l4, 2 * kr)
              if (val == 0.0_dp) cycle
              call contract_w(kc(kp), kc(k), kr, Dw)
              do n = 0, n4max; do m = 0, n4max
                s3so(iq) = s3so(iq) + val * ov%v(m, n, l4, id4) * sm0(m, n)
                d3so(iq) = d3so(iq) + val * ov%v(m, n, l4, id4) * (sm(m, n) - sm0(m, n))
              end do; end do
            end do; end do
          end do
        end do
      end do; end do
    end if
  end do
  write (*, '(a,f8.1,a)') ' Delta_3 done (', omp_get_wtime() - t0, ' s)'; flush (6)

  ! =============================== Delta_2 ===============================
  ! ---- wave function in the coordinates (12)(34): blocks (j1 s parity; Lambda S34), amplitudes t(ny, p, n34, c),
  !      p = (n1 l1), c = (l34, ly)
  call pair_from_ufile(trim(fu), mesh, omega, npair, uop)
  phi = atan2(sqrt(2.0_dp / 3.0_dp), sqrt(1.0_dp / 3.0_dp))
  allocate (ec(0:nmax, 0:nmax + 2), pn(2 * nmh + 2), pl(2 * nmh + 2), cidx(0:nmax, 0:nmax), c34((nmax + 1)**2), cly((nmax + 1)**2), c9(0:nmax, 0:nmax, 2, 2))
  allocate (tb2(16 * (nmax + 2))); nblk = 0; nrm = 0.0_dp
  do j1 = 0, nmax + 1; do s = 0, 1; do par1 = 0, 1
    np = 0
    do l1 = abs(j1 - s), j1 + s
      if (mod(l1, 2) /= par1 .or. l1 > nmax) cycle
      do n1 = 0, (nmax - l1) / 2
        np = np + 1; pn(np) = n1; pl(np) = l1
      end do
    end do
    if (np == 0) cycle
    do s34 = 0, 1; do lam = abs(j1 - s34), j1 + s34
      nc = 0; cidx = 0
      do l34 = 0, nmax
        do ly = abs(l34 - lam), min(l34 + lam, nmax - l34)
          if (mod(l34 + ly, 2) /= par1) cycle
          nc = nc + 1; cidx(l34, ly) = nc; c34(nc) = l34; cly(nc) = ly
        end do
      end do
      if (nc == 0) cycle
      c9 = 0.0_dp
      !$omp parallel do private(l2, l4, iI, iJ, twoI, twoJ3) schedule(dynamic)
      do l2 = 0, nmax
        do l4 = abs(l2 - lam), min(l2 + lam, nmax - l2)
          if (mod(l2 + l4, 2) /= par1) cycle
          do iI = 1, 2; do iJ = 1, 2
            twoI = 2 * l2 - 3 + 2 * iI; twoJ3 = 2 * l4 - 3 + 2 * iJ
            if (twoI < 0 .or. twoJ3 < 0) cycle
            if (.not. tri(2 * j1, twoI, twoJ3)) cycle
            c9(l2, l4, iI, iJ) = sqrt(real((twoI + 1) * (twoJ3 + 1) * (2 * lam + 1) * (2 * s34 + 1), dp)) &
                                 * ninej(2 * l2, 1, twoI, 2 * l4, 1, twoJ3, 2 * lam, 2 * s34, 2 * j1)
          end do; end do
        end do
      end do
      !$omp end parallel do
      allocate (t(0:nmh, np, 0:nmh, nc)); t = 0.0_dp
      do nr = par1, nmax, 2
        if (lam > nr) cycle
        if (.not. ec(nr, lam)%done) then
          call twoblock_make(nr, lam, ec(nr, lam)%tb)
          d = ec(nr, lam)%tb%d
          allocate (ec(nr, lam)%e(d, d))
          if (d > 0) then
            allocate (gen(d, d)); call twoblock_gen(ec(nr, lam)%tb, gen); call expm_skew(phi, gen, ec(nr, lam)%e); deallocate (gen)
          end if
          ec(nr, lam)%done = .true.
        end if
        associate (tb => ec(nr, lam)%tb, e => ec(nr, lam)%e)
          d = tb%d
          if (d == 0) cycle
          allocate (als(d), ap(d))
          do p = 1, np
            if (2 * pn(p) + pl(p) + nr > nmax) cycle
            als = 0.0_dp
            !$omp parallel do private(i, n2, l2, n4, l4, iI, iJ, twoJ3, k, g) schedule(static)
            do i = 1, d
              n2 = tb%n1(i); l2 = tb%l1(i); n4 = tb%n2(i); l4 = tb%l2(i)
              do iI = 1, 2; do iJ = 1, 2
                if (c9(l2, l4, iI, iJ) == 0.0_dp) cycle
                twoJ3 = 2 * l4 - 3 + 2 * iJ
                k = kidx(twoJ3, mod(pl(p) + l2, 2))
                if (k == 0) cycle
                if (kc(k)%l4 /= l4) stop 'he4_back: channel with an unexpected l4'
                g = kc(k)%c%idx(pn(p), pl(p), s, j1 - pl(p), n2, l2, iI)
                if (g == 0) cycle
                als(i) = als(i) + c9(l2, l4, iI, iJ) * kc(k)%x0(g, n4)
              end do; end do
            end do
            !$omp end parallel do
            ap = matmul(als, e)
            do i = 1, d
              t(tb%n2(i), p, tb%n1(i), cidx(tb%l1(i), tb%l2(i))) = ap(i)
            end do
          end do
          deallocate (als, ap)
        end associate
      end do
      if (any(t /= 0.0_dp)) then
        nblk = nblk + 1
        associate (bb => tb2(nblk))
          bb%j1 = j1; bb%s = s; bb%par1 = par1; bb%lam = lam; bb%s34 = s34; bb%np = np; bb%nc = nc
          bb%pn = pn(1:np); bb%pl = pl(1:np); bb%c34 = c34(1:nc); bb%cy = cly(1:nc)
          call move_alloc(t, bb%t)
          nrm = nrm + sum(bb%t**2)
        end associate
      else
        deallocate (t)
      end if
    end do; end do
  end do; end do; end do
  write (*, '(a,i5,a,es9.2,a,f8.1,a)') ' wave function in the coordinates (12)(34):', nblk, ' blocks, norm - 1 =', nrm - 1.0_dp, ' (', omp_get_wtime() - t0, ' s)'; flush (6)

  ! ---- sum over the pairs of blocks
  allocate (f22(0:lmax2 / 2, 0:nqv), d2(0:lmax2 / 2, 0:nqv)); f22 = 0.0_dp; d2 = 0.0_dp
  do iq = 0, nqv
    do L = 0, lmax2, 2
      call radtab(L, 0.5_dp * qv(iq) * b * sqrt(2.0_dp), npm, lpr, ra)
      call radtab(L, 0.5_dp * qv(iq) * b, nmh, nmax, rb)
      full = (L == 0 .or. iq == 0 .or. iq == nqv)
      sf = 0.0_dp; sd = 0.0_dp
      !$omp parallel do collapse(2) private(ib, ibp) reduction(+:sf, sd) schedule(dynamic)
      do ib = 1, nblk
        do ibp = 1, nblk
          call blockpair(tb2(ibp), tb2(ib), L, full, sf, sd)
        end do
      end do
      !$omp end parallel do
      f22(L / 2, iq) = sf; d2(L / 2, iq) = sd
    end do
    ! spin-orbit function of nucleon 1: it = 1 momentum of x1, it = 2 momentum of y
    if (lso >= 1) then
      full = (iq == 0 .or. iq == nqv)
      do ma = 0, lso; do mb = 0, lso
        if (abs(ma - mb) /= 1) cycle
        pref = sqrt(2.0_dp) * fpi / 3.0_dp * sqrt(real((2 * ma + 1) * (2 * mb + 1), dp)) * cgc(2 * ma, 0, 2 * mb, 0, 2, 0)
        do it = 1, 2
          do kr = merge(mb, max(abs(ma - 1), abs(mb - 1)), it == 1), merge(mb, min(ma + 1, mb + 1), it == 1)
            call so_terms(it, ma, mb, kr, 1.0_dp, -0.5_dp, nt, gl, cgl, coef)
            if (nt == 0 .or. coef == 0.0_dp) cycle
            do i = 1, nt
              call orbtab(2 - it, ma, gl(i), 0.5_dp * qv(iq) * b * sqrt(2.0_dp), 1.0_dp / (b * sqrt(2.0_dp)), npm, lpr, ow(i))
            end do
            call orbtab(it - 1, mb, kr, 0.5_dp * qv(iq) * b, 1.0_dp / b, nmh, nmax, ov)
            sf = 0.0_dp; sd = 0.0_dp
            !$omp parallel do collapse(2) private(ib, ibp) reduction(+:sf, sd) schedule(dynamic)
            do ib = 1, nblk
              do ibp = 1, nblk
                call blockso(tb2(ibp), tb2(ib), kr, nt, full, sf, sd)
              end do
            end do
            !$omp end parallel do
            s1so(iq) = s1so(iq) + pref * coef * sf; d2so(iq) = d2so(iq) + pref * coef * sd
          end do
        end do
      end do; end do
    end if
  end do
  write (*, '(a,i3,a,i2,a,i2,a,f8.1,a)') ' Delta_2 done: pair basis with', npair, ' quanta, j <=', uop%jmax, ', L <=', lmax2, ' (', omp_get_wtime() - t0, ' s)'

  ! ---- results
  write (*, '(a)') ' squared point radius (fm^2) from the term of order q^2:'
  write (*, '(a,f12.8,a,f12.8,a,f12.8)') '   nucleon 4:', 6.0_dp * (1.0_dp - f4(0)) / qv(0)**2, '   nucleon 3 (multipoles):', 6.0_dp * (1.0_dp - sum(s31(:, 0))) / qv(0)**2, &
    '   nucleon 1 in the coordinates (12)(34):', 6.0_dp * (1.0_dp - sum(f22(:, 0))) / qv(0)**2
  write (*, '(a,f12.8,a,f12.8)') '   transformed back: three-nucleon clusters', 6.0_dp * (1.0_dp - f4(0) - 3.0_dp * sum(d3(:, 0)) + 3.0_dp * sum(d2(:, 0))) / qv(0)**2, &
    ', pairs only', 6.0_dp * (1.0_dp - f4(0) - 3.0_dp * sum(d2(:, 0))) / qv(0)**2
  write (*, '(a,f10.5,a,es10.3,a,es10.3,a,10es11.3)') ' sum rules at q =', qv(nqv), ' fm^-1: nucleon 3 (L <= LMAX) - nucleon 4 =', sum(s31(:, nqv)) - f4(nqv), &
    ', (12)(34) (L <= LMAX2) - nucleon 4 =', sum(f22(:, nqv)) - f4(nqv), '; terms of (12)(34):', f22(:, nqv)
  if (lso >= 1) then
    write (*, '(a,i2,a)') ' spin-orbit function S (fm^-1), multipoles <=', lso, ': nucleon 4, nucleon 3 (multipoles), nucleon 1 in the coordinates (12)(34)'
    write (*, '(a,f10.5,a,3es18.10)') '   q =', qv(0), ' fm^-1:', so4(0), s3so(0), s1so(0)
    write (*, '(a,f10.5,a,3es18.10)') '   q =', qv(nqv), ' fm^-1:', so4(nqv), s3so(nqv), s1so(nqv)
  end if
  open (newunit=u, file=trim(fout), status='replace', action='write')
  write (u, '(a,f7.2,a,i3,a,f14.8,a,f6.3,a,i2,a,i2,a,i3,a,i2)') '# 4He, omega =', omega, ' MeV, N <=', nmax, ', E =', e0, ' MeV, lambda =', lambda, ' fm^-1, LMAX =', lmax3, ', LMAX2 =', lmax2, ', NPAIR =', npair, ', LSO =', lso
  write (u, '(a)') '# q(fm^-1)  F_lambda  F_back(3N)=F_lambda+3D3-3D2  F_back(2N)=F_lambda+3D2  energy(MeV)  angle(deg)  S_lambda(fm^-1)  S_back(3N)  S_back(2N)' &
    //'  D2(L=0,2,..,LMAX2)  D3(L=0..LMAX)  check: sum_L nucleon 3 - F_lambda   (LSO < 1: S_back = S_lambda, not transformed)'
  write (*, '(a)') '   q (fm^-1)    F_lambda      F back (3N)   F back (2N)   Delta_2 (L = 0, 2, ...), Delta_3 (L = 0, 1, ...), check'
  do iq = 1, nqv
    write (u, '(f12.8,3f16.12,2f14.6,3es20.12,40es16.8)') qv(iq), f4(iq), f4(iq) + 3.0_dp * sum(d3(:, iq)) - 3.0_dp * sum(d2(:, iq)), f4(iq) + 3.0_dp * sum(d2(:, iq)), &
      en(iq), an(iq), so4(iq), so4(iq) + 3.0_dp * d3so(iq) - 3.0_dp * d2so(iq), so4(iq) + 3.0_dp * d2so(iq), d2(:, iq), d3(:, iq), sum(s31(:, iq)) - f4(iq)
    write (*, '(f10.5,3f14.9,12es12.3)') qv(iq), f4(iq), f4(iq) + 3.0_dp * sum(d3(:, iq)) - 3.0_dp * sum(d2(:, iq)), f4(iq) + 3.0_dp * sum(d2(:, iq)), d2(:, iq), d3(:, iq), &
      sum(s31(:, iq)) - f4(iq)
  end do
  close (u)
  if (lso >= 1) then
    write (*, '(a)') '   q (fm^-1)    S_lambda        S back (3N)     S back (2N)     3 Delta_3       3 Delta_2   (fm^-1)'
    do iq = 1, nqv
      write (*, '(f10.5,5es16.7)') qv(iq), so4(iq), so4(iq) + 3.0_dp * d3so(iq) - 3.0_dp * d2so(iq), so4(iq) + 3.0_dp * d2so(iq), 3.0_dp * d3so(iq), 3.0_dp * d2so(iq)
    end do
  end if
  write (*, '(a,a,a,f8.1,a)') ' wrote ', trim(fout), ' (', omp_get_wtime() - t0, ' s)'
contains

  !> Terms of the spin-orbit operator for the multipoles ma (coordinate u, which carries the spin) and mb (coordinate w),
  !> rank kr of the scalar product.  it = 1: momentum of u, operator of u [Y_ma x [P x sigma]^1]^mb = sum_g cgl [[Y_ma x P]^g x sigma]^mb;
  !> it = 2: momentum of w, operator of u [Y_ma x sigma]^kr.  coef: factor of the term; it includes the sign (-1)^kr of
  !> the scalar product of the J = 0 state and the sign (-1)^mb of j_mb(c q w) for c < 0 (the table of w is made with
  !> |c|).  Valid for a > 0, c < 0 only.
  subroutine so_terms(it, ma, mb, kr, alpha, gamma, nt, gl, cgl, coef)
    integer, intent(in) :: it, ma, mb, kr
    real(dp), intent(in) :: alpha, gamma
    integer, intent(out) :: nt, gl(3)
    real(dp), intent(out) :: cgl(3), coef
    integer :: g
    real(dp) :: x
    nt = 0; gl = 0; cgl = 0.0_dp; coef = 0.0_dp
    if (it == 1) then
      coef = -sqrt(3.0_dp) * alpha * phase(mb) / sqrt(2.0_dp * mb + 1.0_dp)
      do g = abs(ma - 1), ma + 1
        x = sixj(2 * ma, 2, 2 * g, 2, 2 * mb, 2)
        if (x == 0.0_dp) cycle
        nt = nt + 1; gl(nt) = g; cgl(nt) = -sqrt(3.0_dp * (2 * g + 1)) * x
      end do
    else
      coef = 3.0_dp * gamma * phase(kr) * sixj(2 * ma, 2 * mb, 2, 2, 2, 2 * kr)
      nt = 1; gl(1) = ma; cgl(1) = 1.0_dp
    end if
  end subroutine so_terms

  !> <(1/2 1/2) s'|| sigma_1 ||(1/2 1/2) s>
  real(dp) function sred(sp, sk) result(y)
    integer, intent(in) :: sp, sk
    y = phase(sk) * sqrt(6.0_dp * (2 * sp + 1) * (2 * sk + 1)) * sixj(1, 2 * sp, 1, 2 * sk, 1, 2)
  end function sred

  !> Reduced matrix elements (without the factors i^(-L) (-1)^L of the coordinate-space operators, like redy * phase * radtab)
  !> kind 0: j_L(scale x) Y_L, D = L;  kind 1: [j_L(scale x) Y_L x P]^g with P = pf * (dimensionless momentum), D = L + 1.
  subroutine orbtab(kind, L, g, scale, pf, nm, lm, o)
    integer, intent(in) :: kind, L, g, nm, lm
    real(dp), intent(in) :: scale, pf
    type(otab), intent(out) :: o
    real(dp), allocatable :: r(:, :, :, :)
    integer :: l0, id, lp, is, lpp, idr, n
    real(dp) :: fac
    if (kind == 0) then
      o%D = L
      call radtab(L, scale, nm, lm, r)
      allocate (o%v(0:nm, 0:nm, 0:lm, 0:L)); o%v = 0.0_dp
      do l0 = 0, lm; do id = 0, L
        lp = l0 - L + 2 * id
        if (lp < 0) cycle
        o%v(:, :, l0, id) = redy(lp, L, l0) * phase((l0 - lp - L) / 2) * r(:, :, l0, id)
      end do; end do
    else
      o%D = L + 1
      call radtab(L, scale, nm + 1, lm + 1, r)
      allocate (o%v(0:nm, 0:nm, 0:lm, 0:L + 1)); o%v = 0.0_dp
      do l0 = 0, lm; do id = 0, L + 1
        lp = l0 - (L + 1) + 2 * id
        if (lp < 0 .or. lp > lm) cycle
        do is = -1, 1, 2
          lpp = l0 + is
          if (lpp < 0) cycle
          idr = lp - lpp + L
          if (idr < 0 .or. idr > 2 * L .or. mod(idr, 2) /= 0) cycle
          idr = idr / 2
          fac = phase(g + l0 + lp) * sqrt(2.0_dp * g + 1.0_dp) * sixj(2 * L, 2, 2 * g, 2 * l0, 2 * lp, 2 * lpp) * pf * redy(lp, L, lpp) * phase((lpp - lp - L) / 2)
          if (fac == 0.0_dp) cycle
          do n = 0, nm
            if (is == 1) then
              o%v(:, n, l0, id) = o%v(:, n, l0, id) + fac * sqrt(l0 + 1.0_dp) * sqrt(n + l0 + 1.5_dp) * r(0:nm, n, lpp, idr)
              if (n >= 1) o%v(:, n, l0, id) = o%v(:, n, l0, id) - fac * sqrt(l0 + 1.0_dp) * sqrt(real(n, dp)) * r(0:nm, n - 1, lpp, idr)
            else
              o%v(:, n, l0, id) = o%v(:, n, l0, id) - fac * sqrt(real(l0, dp)) * sqrt(n + l0 + 0.5_dp) * r(0:nm, n, lpp, idr)
              o%v(:, n, l0, id) = o%v(:, n, l0, id) + fac * sqrt(real(l0, dp)) * sqrt(n + 1.0_dp) * r(0:nm, n + 1, lpp, idr)
            end if
          end do
        end do
      end do; end do
    end if
  end subroutine orbtab

  !> wt(n', n, l, id, iI', iI) = <n' (l' 1/2) I'|| sum_i cgl(i) [O_i^(gl(i)) x sigma]^kr ||n (l 1/2) I>, O_i = ow(i)
  subroutine make_wt(kr, D, nt, nm, lm)
    integer, intent(in) :: kr, D, nt, nm, lm
    integer :: l0, id, lp, iIp, iIk, tIp, tIk, i
    real(dp) :: x
    if (allocated(wt)) deallocate (wt)
    allocate (wt(0:nm, 0:nm, 0:lm, 0:D, 2, 2)); wt = 0.0_dp
    do l0 = 0, lm; do id = 0, D
      lp = l0 - D + 2 * id
      if (lp < 0 .or. lp > lm) cycle
      do iIp = 1, 2; do iIk = 1, 2
        tIp = 2 * lp - 3 + 2 * iIp; tIk = 2 * l0 - 3 + 2 * iIk
        if (tIp < 0 .or. tIk < 0) cycle
        do i = 1, nt
          x = ninej(2 * lp, 2 * l0, 2 * gl(i), 1, 1, 2, tIp, tIk, 2 * kr)
          if (x == 0.0_dp) cycle
          wt(:, :, l0, id, iIp, iIk) = wt(:, :, l0, id, iIp, iIk) + cgl(i) * x * sqrt(6.0_dp * (tIp + 1) * (2 * kr + 1) * (tIk + 1)) * ow(i)%v(:, :, l0, id)
        end do
      end do; end do
    end do; end do
  end subroutine make_wt

  !> Like contract, for the operator wt (rank kr) of the coordinate x2 and the spin of nucleon 3
  subroutine contract_w(a, c, kr, D)
    type(kch), intent(in) :: a, c
    integer, intent(in) :: kr, D
    integer :: g1, gp, n1a, l1a, sa, j1a, n2a, l2a, twoIa, id, l2p, twoIp, n2p, n4a, iIa, iIp
    real(dp) :: ang, z(0:n4max), z0(0:n4max), r
    sm = 0.0_dp; sm0 = 0.0_dp
    !$omp parallel do private(g1, gp, n1a, l1a, sa, j1a, n2a, l2a, twoIa, id, l2p, twoIp, n2p, n4a, iIa, iIp, ang, z, z0, r) reduction(+:sm, sm0) schedule(dynamic, 64)
    do g1 = 1, c%c%dj
      if (all(c%x(g1, :) == 0.0_dp)) cycle
      n1a = c%c%n1(g1); l1a = c%c%l1(g1); sa = c%c%s(g1); j1a = c%c%j1(g1); n2a = c%c%n2(g1); l2a = c%c%l2(g1); twoIa = c%c%twoI(g1)
      iIa = (twoIa - 2 * l2a + 3) / 2
      do id = 0, D
        l2p = l2a - D + 2 * id
        if (l2p < 0) cycle
        if (2 * n1a + l1a + l2p > a%c%nmax) cycle
        do twoIp = abs(2 * l2p - 1), 2 * l2p + 1, 2
          if (.not. tri(twoIp, 2 * j1a, a%twoJ)) cycle
          ang = phase(j1a + (twoIa + a%twoJ) / 2 + kr) * sqrt(real((a%twoJ + 1) * (c%twoJ + 1), dp)) * sixj(twoIp, a%twoJ, 2 * j1a, c%twoJ, twoIa, 2 * kr)
          if (ang == 0.0_dp) cycle
          iIp = (twoIp - 2 * l2p + 3) / 2
          z = 0.0_dp; z0 = 0.0_dp
          do n2p = 0, (a%c%nmax - 2 * n1a - l1a - l2p) / 2
            gp = a%c%idx(n1a, l1a, sa, j1a - l1a, n2p, l2p, iIp)
            if (gp == 0) cycle
            r = wt(n2p, n2a, l2a, id, iIp, iIa)
            z = z + r * a%x(gp, :); z0 = z0 + r * a%x0(gp, :)
          end do
          do n4a = 0, n4max
            sm(:, n4a) = sm(:, n4a) + ang * z * c%x(g1, n4a); sm0(:, n4a) = sm0(:, n4a) + ang * z0 * c%x0(g1, n4a)
          end do
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine contract_w

  !> Like blockpair, for the spin-orbit operator: pair operator sum_i cgl(i) [ow(i) x sigma_1]^kr, operator ov of the
  !> coordinate y (rank kr).  The isospin of the pair does not change: l1 + s keeps its parity.
  subroutine blockso(a, c, kr, nt, full, sf, sd)
    type(tblk), intent(in) :: a, c
    integer, intent(in) :: kr, nt
    logical, intent(in) :: full
    real(dp), intent(inout) :: sf, sd
    real(dp), allocatable :: gm(:, :), tll(:, :), tbb(:, :), ua(:, :), uc(:, :), dm(:, :), yy(:, :)
    integer, allocatable :: al(:), am(:), cl(:), cm(:)
    real(dp) :: cj, cl2, c9l(-1:1, -1:1, 3), srd
    integer :: ica, icc, n34a, pa, pc, nba, nbc, ia, i2, lya, lyc, idy, Dpr, Dyr, i, la, lc, id
    logical :: tr
    Dpr = ow(1)%D; Dyr = ov%D
    if (a%s34 /= c%s34) return
    if (mod(a%s + a%par1 + c%s + c%par1, 2) /= 0) return
    if (mod(a%par1 + c%par1 + Dpr, 2) /= 0) return
    if (.not. tri(2 * a%j1, 2 * c%j1, 2 * kr) .or. .not. tri(2 * a%lam, 2 * c%lam, 2 * kr)) return
    tr = (a%j1 <= uop%jmax .or. c%j1 <= uop%jmax)
    if (.not. tr .and. .not. full) return
    srd = sred(a%s, c%s)
    if (srd == 0.0_dp) return
    cj = phase(a%lam + a%s34 + c%j1 + kr) * sixj(2 * a%lam, 2 * a%j1, 2 * a%s34, 2 * c%j1, 2 * c%lam, 2 * kr)
    if (cj == 0.0_dp) return
    c9l = 0.0_dp
    do la = -1, 1; do lc = -1, 1
      if (a%j1 + la < 0 .or. c%j1 + lc < 0) cycle
      do i = 1, nt
        c9l(la, lc, i) = cgl(i) * srd * sqrt(real((2 * a%j1 + 1) * (2 * kr + 1) * (2 * c%j1 + 1), dp)) &
                         * ninej(2 * (a%j1 + la), 2 * (c%j1 + lc), 2 * gl(i), 2 * a%s, 2 * c%s, 2, 2 * a%j1, 2 * c%j1, 2 * kr)
      end do
    end do; end do
    if (all(c9l == 0.0_dp)) return
    allocate (gm(a%np, c%np), yy(0:nmh, 0:nmh)); gm = 0.0_dp
    do icc = 1, c%nc
      lyc = c%cy(icc)
      do ica = 1, a%nc
        if (a%c34(ica) /= c%c34(icc)) cycle
        lya = a%cy(ica)
        idy = lya - lyc + Dyr
        if (idy < 0 .or. idy > 2 * Dyr .or. mod(idy, 2) /= 0) cycle
        idy = idy / 2
        cl2 = phase(c%c34(icc) + lyc + a%lam + kr) * sqrt(real((2 * a%lam + 1) * (2 * c%lam + 1), dp)) * sixj(2 * lya, 2 * a%lam, 2 * c%c34(icc), 2 * c%lam, 2 * lyc, 2 * kr)
        if (cl2 == 0.0_dp) cycle
        yy = ov%v(0:nmh, 0:nmh, lyc, idy)
        do n34a = 0, nmh
          gm = gm + cl2 * matmul(transpose(a%t(:, :, n34a, ica)), matmul(yy, c%t(:, :, n34a, icc)))
        end do
      end do
    end do
    allocate (tll(a%np, c%np)); tll = 0.0_dp
    do pc = 1, c%np; do pa = 1, a%np
      id = a%pl(pa) - c%pl(pc) + Dpr
      if (id < 0 .or. id > 2 * Dpr .or. mod(id, 2) /= 0) cycle
      do i = 1, nt
        tll(pa, pc) = tll(pa, pc) + c9l(a%pl(pa) - a%j1, c%pl(pc) - c%j1, i) * ow(i)%v(a%pn(pa), c%pn(pc), c%pl(pc), id / 2)
      end do
    end do; end do
    sf = sf + cj * sum(gm * tll)
    if (tr) then
      call bigpair(a, nba, al, am, ua); call bigpair(c, nbc, cl, cm, uc)
      allocate (tbb(nba, nbc), dm(a%np, c%np)); tbb = 0.0_dp
      do i2 = 1, nbc; do ia = 1, nba
        id = al(ia) - cl(i2) + Dpr
        if (id < 0 .or. id > 2 * Dpr .or. mod(id, 2) /= 0) cycle
        do i = 1, nt
          tbb(ia, i2) = tbb(ia, i2) + c9l(al(ia) - a%j1, cl(i2) - c%j1, i) * ow(i)%v(am(ia), cm(i2), cl(i2), id / 2)
        end do
      end do; end do
      dm = matmul(ua, matmul(tbb, transpose(uc))) - tll
      sd = sd + cj * sum(gm * dm)
    end if
  end subroutine blockso

  !> Pair of blocks of the wave function in the coordinates (12)(34), multipole L:
  !> sf += <o> (operator as it is; all pairs only if full), sd += <U2 o U2^T - o>.
  subroutine blockpair(a, c, L, full, sf, sd)
    type(tblk), intent(in) :: a, c
    integer, intent(in) :: L
    logical, intent(in) :: full
    real(dp), intent(inout) :: sf, sd
    real(dp), allocatable :: gm(:, :), tll(:, :), tbb(:, :), ua(:, :), uc(:, :), dm(:, :), yy(:, :)
    integer, allocatable :: al(:), am(:), cl(:), cm(:)
    real(dp) :: cj, cl2, fac
    integer :: ica, icc, n34a, pa, pc, nba, nbc, ia, i2, lya, lyc
    logical :: tr
    if (a%s /= c%s .or. a%par1 /= c%par1 .or. a%s34 /= c%s34) return
    if (.not. tri(2 * a%j1, 2 * c%j1, 2 * L) .or. .not. tri(2 * a%lam, 2 * c%lam, 2 * L)) return
    tr = (a%j1 <= uop%jmax .or. c%j1 <= uop%jmax)
    if (.not. tr .and. .not. full) return
    cj = phase(a%lam + a%s34 + c%j1 + L) * sqrt(real((2 * a%j1 + 1) * (2 * c%j1 + 1), dp)) * sixj(2 * a%lam, 2 * a%j1, 2 * a%s34, 2 * c%j1, 2 * c%lam, 2 * L)
    if (cj == 0.0_dp) return
    allocate (gm(a%np, c%np), yy(0:nmh, 0:nmh)); gm = 0.0_dp
    do icc = 1, c%nc
      lyc = c%cy(icc)
      do ica = 1, a%nc
        if (a%c34(ica) /= c%c34(icc)) cycle
        lya = a%cy(ica)
        if (abs(lya - lyc) > L .or. lya + lyc < L .or. mod(lya + lyc + L, 2) /= 0) cycle
        cl2 = phase(c%c34(icc) + lyc + a%lam + L) * sqrt(real((2 * a%lam + 1) * (2 * c%lam + 1), dp)) * sixj(2 * lya, 2 * a%lam, 2 * c%c34(icc), 2 * c%lam, 2 * lyc, 2 * L) &
              * redy(lya, L, lyc) * phase((lyc - lya - L) / 2)
        if (cl2 == 0.0_dp) cycle
        yy = rb(:, :, lyc, (lya - lyc + L) / 2)
        do n34a = 0, nmh
          gm = gm + cl2 * matmul(transpose(a%t(:, :, n34a, ica)), matmul(yy, c%t(:, :, n34a, icc)))
        end do
      end do
    end do
    allocate (tll(a%np, c%np))
    do pc = 1, c%np; do pa = 1, a%np
      tll(pa, pc) = redt(a%pl(pa), a%pn(pa), a%j1, c%pl(pc), c%pn(pc), c%j1, a%s, L)
    end do; end do
    fac = fpi / sqrt(real((2 * a%j1 + 1) * (2 * c%j1 + 1), dp)) * cj
    sf = sf + fac * sum(gm * tll)
    if (tr) then
      call bigpair(a, nba, al, am, ua); call bigpair(c, nbc, cl, cm, uc)
      allocate (tbb(nba, nbc), dm(a%np, c%np))
      do i2 = 1, nbc; do ia = 1, nba
        tbb(ia, i2) = redt(al(ia), am(ia), a%j1, cl(i2), cm(i2), c%j1, a%s, L)
      end do; end do
      dm = matmul(ua, matmul(tbb, transpose(uc))) - tll
      sd = sd + fac * sum(gm * dm)
    end if
  end subroutine blockpair

  !> <(l1' s) j1', n1'|| j_L(q x1/2) Y_L ||(l1 s) j1, n1> with the tables ra of the pair coordinate
  real(dp) function redt(l1p, n1p, j1p, l1c, n1c, j1c, sp, L) result(y)
    integer, intent(in) :: l1p, n1p, j1p, l1c, n1c, j1c, sp, L
    y = 0.0_dp
    if (abs(l1p - l1c) > L .or. l1p + l1c < L .or. mod(l1p + l1c + L, 2) /= 0) return
    y = phase(l1p + sp + j1c + L) * sqrt(real((2 * j1p + 1) * (2 * j1c + 1), dp)) * sixj(2 * l1p, 2 * j1p, 2 * sp, 2 * j1c, 2 * l1c, 2 * L) &
        * redy(l1p, L, l1c) * phase((l1c - l1p - L) / 2) * ra(n1p, n1c, l1c, (l1p - l1c + L) / 2)
  end function redt

  !> Pair basis (quanta <= npair) of the class of block a and the transformation u(p, i) from it to the low pair states
  subroutine bigpair(a, nb, bl, bm, u)
    type(tblk), intent(in) :: a
    integer, intent(out) :: nb
    integer, allocatable, intent(out) :: bl(:), bm(:)
    real(dp), allocatable, intent(out) :: u(:, :)
    integer :: l1, n1, pa, i
    allocate (bl(2 * npm + 2), bm(2 * npm + 2)); nb = 0
    do l1 = abs(a%j1 - a%s), a%j1 + a%s
      if (mod(l1, 2) /= a%par1) cycle
      do n1 = 0, (npair - l1) / 2
        nb = nb + 1; bl(nb) = l1; bm(nb) = n1
      end do
    end do
    allocate (u(a%np, nb)); u = 0.0_dp
    do i = 1, nb; do pa = 1, a%np
      if (a%j1 <= uop%jmax) then
        u(pa, i) = pair_get(uop, a%j1, a%s, a%pl(pa), a%pn(pa), bl(i), bm(i))
      else if (a%pl(pa) == bl(i) .and. a%pn(pa) == bm(i)) then
        u(pa, i) = 1.0_dp
      end if
    end do; end do
  end subroutine bigpair

  !> sm(n4', n4) = sum_{g', g} x'(g', n4') <g'|| j_L Y_L(x2) ||g> x(g, n4)  (reduced in J3), sm0 likewise with x0
  subroutine contract(a, c, L)
    type(kch), intent(in) :: a, c
    integer, intent(in) :: L
    integer :: g1, gp, n1a, l1a, sa, j1a, n2a, l2a, twoIa, id, l2p, twoIp, n2p, n4a
    real(dp) :: redl, ang, z(0:n4max), z0(0:n4max), r
    sm = 0.0_dp; sm0 = 0.0_dp
    !$omp parallel do private(g1, gp, n1a, l1a, sa, j1a, n2a, l2a, twoIa, id, l2p, twoIp, n2p, n4a, redl, ang, z, z0, r) reduction(+:sm, sm0) schedule(dynamic, 64)
    do g1 = 1, c%c%dj
      if (all(c%x(g1, :) == 0.0_dp)) cycle
      n1a = c%c%n1(g1); l1a = c%c%l1(g1); sa = c%c%s(g1); j1a = c%c%j1(g1); n2a = c%c%n2(g1); l2a = c%c%l2(g1); twoIa = c%c%twoI(g1)
      do id = 0, L
        l2p = l2a - L + 2 * id
        if (l2p < 0) cycle
        if (2 * n1a + l1a + l2p > a%c%nmax) cycle
        redl = redy(l2p, L, l2a) * phase((l2a - l2p - L) / 2)
        if (redl == 0.0_dp) cycle
        do twoIp = abs(2 * l2p - 1), 2 * l2p + 1, 2
          if (.not. tri(twoIp, 2 * j1a, a%twoJ)) cycle
          ang = phase(j1a + (twoIa + a%twoJ) / 2 + L) * sqrt(real((a%twoJ + 1) * (c%twoJ + 1), dp)) * sixj(twoIp, a%twoJ, 2 * j1a, c%twoJ, twoIa, 2 * L) &
                * phase(l2p + (1 + twoIa) / 2 + L) * sqrt(real((twoIp + 1) * (twoIa + 1), dp)) * sixj(2 * l2p, twoIp, 1, twoIa, 2 * l2a, 2 * L) * redl
          if (ang == 0.0_dp) cycle
          z = 0.0_dp; z0 = 0.0_dp
          do n2p = 0, (a%c%nmax - 2 * n1a - l1a - l2p) / 2
            gp = a%c%idx(n1a, l1a, sa, j1a - l1a, n2p, l2p, (twoIp - 2 * l2p + 3) / 2)
            if (gp == 0) cycle
            r = ra(n2p, n2a, l2a, id)
            z = z + r * a%x(gp, :); z0 = z0 + r * a%x0(gp, :)
          end do
          do n4a = 0, n4max
            sm(:, n4a) = sm(:, n4a) + ang * z * c%x(g1, n4a); sm0(:, n4a) = sm0(:, n4a) + ang * z0 * c%x0(g1, n4a)
          end do
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine contract
end program he4_back
