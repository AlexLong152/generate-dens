!> Two-nucleon density of the pair 1 2 inside the triple 1 2 3, from the three-nucleon density between the states of
!> rho3_export (INTERFACE.md), at one momentum transfer q, written as a reduced-density file of ../hobasis
!> (layout: rd_read of its module rdens; read by rho2_table, load = ...).  With the states of the export with the transformation
!> undone this is rho_2[U_3], the pair density of U_3^T Psi (the three-nucleon term of the back-transformation,
!> rho_2,back = (A-2) rho_2[U_3] - (A-3) rho_2[U_2]); with the states without a transformation it equals the pair
!> density from Phi_2 (OUT_rhoq_n2.bin of phi3_dens).
!>
!>   rho2_from3 STATES RHO3Q Q ENERGY ANGLE Z N OUT [JD [QDIR [LAMMAX]]]
!>
!> STATES, RHO3Q: PREFIX_states.bin, PREFIX_rho3q.bin of the same export.  Q (fm^-1), ENERGY, ANGLE: kinematics
!> written into the header.  JD: largest pair j (default 2).  QDIR = -1 reverses q (each block times (-1)^L; the
!> downloaded 6Li two-body files).  LAMMAX: largest multipole of the shift of the third nucleon (default 12).
!> A states file of version 2 has its jj states in the oscillator basis of another omega than the density (SRG files
!> converted from another omega, rho3_export): the third-nucleon matrix elements and the pair density written are
!> then in the basis of the states (b of the states), the moments of rho3(q) keep the scale of the density.
!>
!> Formula (pair p = (n l s j t), third tau = (n2 (l2 1/2) I), triple state a = sum_g c(g, a) |(p, tau) J_a>):
!>   R2^{K2 L2 k}(p', p) = K2^ L2^ sum_{K3 L3 lam} (-1)^(K2+L3+k) g(L3 lam L2) {K2 lam K3; L3 k L2}
!>                         sum_{a' a} R3^{K3 L3 k}(a', a) <a'|| [T^K2(p', p) x U^lam]^K3 ||a>
!>   <a'||..||a> = sum_{tau' tau} c(p' tau', a') c(p tau, a) J_a'^ J_a^ K3^ {j' j K2; I' I lam; J_a' J_a K3} <tau'||U^lam||tau>
!>   U^lam_mu = 4 pi (-i)^lam j_lam(q y/3) Y_lam,mu(y^)   (exp(i q.(R_12 - R_123)) = exp(-i q.y/3) = sum Z_lam . U^lam)
!>   <tau'||U^lam||tau> = (-1)^((l2 - l2' - lam)/2) 4 pi (-1)^(n2+n2') int R R j_lam(s x) x^2 dx
!>                        (-1)^(l2' + 1/2 + I + lam) I'^ I^ {l2' I' 1/2; I l2 lam} <l2'||Y_lam||l2>,  s = q b / sqrt(6)
!>   g(L3 lam L2) = sqrt((2L3+1)(2lam+1)/(4 pi (2L2+1))) <L3 0 lam 0|L2 0>
!> Isospin (T = 0): the pair has t' = t, its spectator isospin is t, and R2_{T_s = t} = sum_{T_s3} R3 (factor 1).
program rho2_from3
  use kinds, only: dp, pi, i8
  use ho_lib, only: ho_init, cgc, sixj, ninej, phase, ho_radial
  use quadrature, only: gauleg
  use rhoq, only: radpoly
  use sysutil, only: part_name, rename_file
  use fastla, only: la_threads, scipy_dgemm_64
  use omp_lib, only: omp_get_max_threads, omp_get_thread_num, omp_get_wtime
  implicit none
  !> One channel of the states file (layout: INTERFACE.md) and its rows with pair j <= jd, ordered in classes (j1, 2I)
  type chn
    integer :: twoJ, par, twoT, nst, dj, nfull, isrg, nr   !< header of the channel; nr: number of kept rows
    integer, allocatable :: n1(:), l1(:), s(:), j1(:), t(:), n2(:), l2(:), twoI(:)
    real(dp), allocatable :: c(:, :), a(:, :)                 ! c(dj, nst); a(nr, nst): rows with j1 <= jd
    integer, allocatable :: ip(:), it(:), cls(:), r0(:), r1(:)   ! per kept row: pair state, third state, class; class rows
    integer, allocatable :: lp(:)                             ! per kept row: pair state counted inside its j
    integer, allocatable :: cj(:), cI(:)                      ! class: j1, twoI
    integer :: ncl   !< number of classes
  end type chn
  type(chn), allocatable :: ch(:)
  character(500) :: fst, frq, fout, arg
  ! bl(:, ib): cb, ck, K3, L3, k, 2 T_s of the block ib of rho_3(q), r3(ib): its matrix; gord, gbeg: blocks in groups
  integer :: u, hdr(11), i, c, nch, jd, qdir, lammax, zz, nn, nq, A, twoJ, twoT, twoMT, nb, ib, np3, ic, ncls
  integer :: hs(4), cb, ck, K3, L3, kk, l, n, s, t, j, par, lam, n2, l2, twoI, nth, ith
  real(dp) :: q, energy, angle, omega, b, scale, e0, hd(4), sy, yy, t0, x, ff, hd2(2), bd
  ! pidx(n, l, s, j, t): number of a pair state (0: none), pcl, prow: its class and its row there; cl_*: j, s, parity,
  ! t and number of states of a class; pj0(j) .. pj1(j): pair states of j
  integer, allocatable :: bl(:, :), pidx(:, :, :, :, :), tidx(:, :, :), pcl(:), prow(:), cl_j(:), cl_s(:), cl_par(:), &
    cl_t(:), cl_n(:)
  ! tidx(n2, l2, i): number of a third state, I = l2 + i - 3/2; tn, tl, tI, trad: its n2, l2, 2I and radial function
  integer, allocatable :: tn(:), tl(:), tI(:), trad(:), pj0(:), pj1(:)
  real(dp), allocatable :: rad(:, :, :), xq(:), wq(:), rq(:, :, :), jq(:, :)
  integer :: nrad, mxj, ngrp, nquad
  logical :: okp
  integer, allocatable :: gord(:), gbeg(:)
  ! ut(lam, tau', tau) = <tau'||U^lam||tau>; r2(p', p, K2, L2, k, thread): the pair density
  real(dp), allocatable :: cm(:, :, :), ut(:, :, :), r2(:, :, :, :, :, :), d(:)
  type rb
    real(dp), allocatable :: m(:, :)
  end type rb
  type(rb), allocatable :: r3(:)
  integer :: npst, ntst, lmx, nwr, ipp, nbo_total

  call get_command_argument(1, fst); call get_command_argument(2, frq)
  call get_command_argument(3, arg); read (arg, *) q
  call get_command_argument(4, arg); read (arg, *) energy
  call get_command_argument(5, arg); read (arg, *) angle
  call get_command_argument(6, arg); read (arg, *) zz
  call get_command_argument(7, arg); read (arg, *) nn
  call get_command_argument(8, fout)
  jd = 2; qdir = 1; lammax = 12
  if (command_argument_count() >= 9) then; call get_command_argument(9, arg); read (arg, *) jd; end if
  if (command_argument_count() >= 10) then; call get_command_argument(10, arg); read (arg, *) qdir; end if
  if (command_argument_count() >= 11) then; call get_command_argument(11, arg); read (arg, *) lammax; end if
  if (abs(qdir) /= 1) error stop 'rho2_from3: QDIR must be +1 or -1'
  t0 = omp_get_wtime()
  call ho_init()                                    ! factorial tables of the 6j, 9j and Clebsch-Gordan functions

  ! ---- states
  open (newunit=u, file=trim(fst), access='stream', form='unformatted', status='old', action='read')
  ! hs: 31415, version, kind, channels;  hd: omega, hbar^2/m, b, lambda
  read (u) hs; read (u) hd
  if (hs(1) /= 31415) error stop 'rho2_from3: not a states file'
  nch = hs(4); allocate (ch(nch)); b = hd(3); bd = b
  if (hs(2) >= 2) then
    read (u) hd2; bd = hd2(2)                       ! omega and b of the density; hd: those of the jj states
    write (*, '(a,f7.2,a,f9.6,a,f7.2,a,f9.6,a)') ' jj states at omega =', hd(1), ' MeV (b =', b, ' fm), density at', hd2(1), &
      ' MeV (b =', bd, ' fm)'
  end if
  do c = 1, nch
    associate (h => ch(c))
      read (u) h%twoJ, h%par, h%twoT, h%nst, h%dj, h%nfull, h%isrg
      allocate (h%n1(h%dj), h%l1(h%dj), h%s(h%dj), h%j1(h%dj), h%t(h%dj), h%n2(h%dj), h%l2(h%dj), h%twoI(h%dj), h%c(h%dj, h%nst))
      read (u) h%n1, h%l1, h%s, h%j1, h%t, h%n2, h%l2, h%twoI
      allocate (d(h%nst)); read (u) d; deallocate (d)   ! occ is not needed
      read (u) h%c
    end associate
  end do
  close (u)
  ! largest 2 n + l of a pair in all channels
  nq = maxval([(maxval(2 * ch(c)%n1 + ch(c)%l1), c = 1, nch)])

  ! ---- pair states (classes j, s, par, t with j <= jd; rows l ascending, then n with 2n + l <= nq) and third states
  allocate (pidx(0:nq / 2, 0:nq, 0:1, 0:jd, 0:1)); pidx = 0
  ncls = 0; npst = 0
  allocate (cl_j(64), cl_s(64), cl_par(64), cl_t(64), cl_n(64), pcl(100000), prow(100000))
  allocate (pj0(0:jd), pj1(0:jd))
  do j = 0, jd
    pj0(j) = npst + 1
    do s = 0, 1
      do par = 0, 1
        do t = 0, 1
          nwr = 0
          ! l couples with s to j, has the parity of the class, and l + s + t is odd (antisymmetric pair)
          do l = abs(j - s), j + s
            if (mod(l, 2) /= par .or. mod(l + s + t, 2) == 0) cycle
            nwr = nwr + (nq - l) / 2 + 1
          end do
          if (nwr == 0) cycle
          ncls = ncls + 1; cl_j(ncls) = j; cl_s(ncls) = s; cl_par(ncls) = par
          cl_t(ncls) = t; cl_n(ncls) = nwr; nwr = 0
          do l = abs(j - s), j + s
            if (mod(l, 2) /= par .or. mod(l + s + t, 2) == 0) cycle
            do n = 0, (nq - l) / 2
              npst = npst + 1; nwr = nwr + 1; pidx(n, l, s, j, t) = npst
              pcl(npst) = ncls; prow(npst) = nwr
            end do
          end do
        end do
      end do
    end do
    pj1(j) = npst
  end do
  mxj = maxval(pj1 - pj0 + 1)
  allocate (tidx(0:nq / 2, 0:nq, 2)); tidx = 0; ntst = 0
  allocate (tn(4 * (nq + 1)**2), tl(4 * (nq + 1)**2), tI(4 * (nq + 1)**2), trad(4 * (nq + 1)**2))
  do l2 = 0, nq
    do i = 1, 2
      twoI = 2 * l2 + 2 * i - 3
      if (twoI < 1) cycle
      do n2 = 0, (nq - l2) / 2
        ntst = ntst + 1; tidx(n2, l2, i) = ntst; tn(ntst) = n2
        tl(ntst) = l2; tI(ntst) = twoI
        trad(ntst) = tidx(n2, l2, 1)                ! the radial integrals do not depend on I
        if (trad(ntst) == 0) trad(ntst) = ntst
      end do
    end do
  end do

  ! ---- kept rows (j1 <= jd), grouped by class (j1, I) of the coupling
  do c = 1, nch
    associate (h => ch(c))
      ! row i of a is the jj state (pair ip, third nucleon it); the rows of class k are r0(k) .. r1(k)
      h%nr = count(h%j1 <= jd)
      allocate (h%a(h%nr, h%nst), h%ip(h%nr), h%it(h%nr), h%cls(h%nr), h%lp(h%nr))
      allocate (h%cj(64), h%cI(64), h%r0(64), h%r1(64)); h%ncl = 0; nwr = 0
      do j = 0, jd
        do twoI = 1, 2 * nq + 1, 2
          if (.not. any(h%j1 == j .and. h%twoI == twoI)) cycle
          h%ncl = h%ncl + 1; h%cj(h%ncl) = j; h%cI(h%ncl) = twoI; h%r0(h%ncl) = nwr + 1
          do i = 1, h%dj
            if (h%j1(i) /= j .or. h%twoI(i) /= twoI) cycle
            nwr = nwr + 1; h%a(nwr, :) = h%c(i, :); h%cls(nwr) = h%ncl
            h%ip(nwr) = pidx(h%n1(i), h%l1(i), h%s(i), h%j1(i), h%t(i))
            h%it(nwr) = tidx(h%n2(i), h%l2(i), (h%twoI(i) - 2 * h%l2(i) + 3) / 2)
            if (h%ip(nwr) == 0 .or. h%it(nwr) == 0) error stop 'rho2_from3: state outside the pair or third basis'
            h%lp(nwr) = h%ip(nwr) - pj0(j) + 1
          end do
          h%r1(h%ncl) = nwr
        end do
      end do
      deallocate (h%c)
    end associate
  end do
  write (*, '(a,i3,a,i3,a,i3,a,i5,a,i4,a,i6,a,f7.1,a)') ' states: ', nch, ' channels, nq =', nq, ', pair j <=', jd, ':', npst, &
    ' pair states in', ncls, ' classes;', sum(ch%nr), ' rows kept (', omp_get_wtime() - t0, ' s)'

  ! ---- three-nucleon density at q
  open (newunit=u, file=trim(frq), access='stream', form='unformatted', status='old', action='read')
  read (u) hdr
  if (hdr(1) /= 27184 .or. hdr(4) /= 3) error stop 'rho2_from3: not a rho3q file'
  if (hdr(11) < 1) error stop 'rho2_from3: the rho3q file has no blocks (incomplete)'
  A = hdr(3); twoJ = hdr(5); twoT = hdr(7)
  twoMT = hdr(8); nb = hdr(11)
  if (twoT /= 0) error stop 'rho2_from3: only T = 0'
  read (u) omega, x, scale, e0
  if (abs(x - bd) > 1e-10_dp * bd) error stop 'rho2_from3: b of the states file and of the density differ'
  if (hdr(10) /= nch) error stop 'rho2_from3: channels differ'
  do c = 1, nch
    read (u) hs
    if (any(hs /= [ch(c)%twoJ, ch(c)%par, ch(c)%twoT, ch(c)%nst])) error stop 'rho2_from3: channels differ'
  end do
  allocate (bl(6, nb), r3(nb))
  ! rho_3(q) = exp(-Y) s^L3 sum_p Y^p C_p, s = q scale, Y = s^2/4 (scale: with b of the density)
  sy = q * scale; yy = sy * sy / 4.0_dp
  do ib = 1, nb
    read (u) bl(:, ib), np3
    allocate (cm(ch(bl(1, ib))%nst, ch(bl(2, ib))%nst, np3)); read (u) cm
    allocate (r3(ib)%m(size(cm, 1), size(cm, 2))); r3(ib)%m = 0.0_dp
    do i = np3, 1, -1
      r3(ib)%m = r3(ib)%m * yy + cm(:, :, i)
    end do
    r3(ib)%m = r3(ib)%m * exp(-yy) * sy**bl(4, ib)
    deallocate (cm)
    if (ch(bl(1, ib))%twoT /= ch(bl(2, ib))%twoT) error stop 'rho2_from3: T_a'' /= T_a'
  end do
  close (u)
  write (*, '(a,i6,a,f12.9,a,f8.5,a,f7.1,a)') ' rho3(q):', nb, ' blocks, q =', q, ' fm^-1, s = q scale =', sy, ' (', &
    omp_get_wtime() - t0, ' s)'

  ! ---- reduced matrix elements of U^lam between third states:  ut(lam, it', it)
  !      The radial integrals depend on (n2' l2', n2 l2, lam) only and are symmetric: computed once for the two
  !      values of I and for both orders.
  sy = q * b / sqrt(6.0_dp); yy = sy * sy / 4.0_dp
  ! trad, so far the first state with the same (n2, l2), becomes the number 1 .. nrad of the radial function; the new
  ! numbers are negative until the loop is done
  nrad = 0
  do i = 1, ntst
    if (trad(i) == i) then
      nrad = nrad + 1; trad(i) = -nrad
    else
      trad(i) = trad(trad(i))
    end if
  end do
  trad(1:ntst) = -trad(1:ntst)
  allocate (rad(0:lammax, nrad, nrad)); rad = 0.0_dp
  ! quadrature for the integrals beyond the reach of radpoly (third nucleon with many quanta, n' + n > 36):
  ! Gauss-Legendre on [0, xmax], R_nl and j_lam(s x) at the points
  nquad = 0
  allocate (xq(600), wq(600), rq(600, 0:nq / 2, 0:nq), jq(600, 0:lammax))
  call gauleg(600, xq, wq)
  x = sqrt(2.0_dp * nq + 3.0_dp) + 9.0_dp
  xq = 0.5_dp * x * (xq + 1.0_dp); wq = 0.5_dp * x * wq * xq * xq
  do i = 1, 600
    do l = 0, nq
      call ho_radial(nq / 2, l, xq(i), rq(i, :, l))
    end do
    call sphj(lammax, sy * xq(i), jq(i, :))
  end do
  ! every pair of radial functions is computed once, by the thread of the one with the larger number
  !$omp parallel do private(i, ic, lam, d, np3, x, n, okp) schedule(dynamic) reduction(+:nquad)
  do ic = 1, ntst
    if (any(trad(1:ic - 1) == trad(ic))) cycle
    allocate (d(0:200))
    do i = 1, ntst
      if (trad(i) > trad(ic)) cycle                                        ! symmetric in the two states
      if (any(trad(1:i - 1) == trad(i))) cycle
      do lam = abs(tl(i) - tl(ic)), min(lammax, tl(i) + tl(ic)), 2
        call radpoly(tn(i), tl(i), tn(ic), tl(ic), lam, d, np3, okp)
        if (okp) then
          x = 0.0_dp
          do n = np3 - 1, 0, -1
            x = x * yy + d(n)
          end do
          x = x * exp(-yy) * sy**lam
        else
          x = phase(tn(i) + tn(ic)) * sum(wq * rq(:, tn(i), tl(i)) * rq(:, tn(ic), tl(ic)) * jq(:, lam))
          nquad = nquad + 1
        end if
        rad(lam, trad(i), trad(ic)) = x                                    ! (-1)^(n'+n) int R R j_lam x^2
        rad(lam, trad(ic), trad(i)) = rad(lam, trad(i), trad(ic))
      end do
    end do
    deallocate (d)
  end do
  deallocate (xq, wq, rq, jq)
  if (nquad > 0) write (*, '(a,i8,a)') ' third nucleon:', nquad, ' radial integrals by quadrature (beyond radpoly)'
  allocate (ut(0:lammax, ntst, ntst)); ut = 0.0_dp
  !$omp parallel do private(i, ic, lam, ff) schedule(dynamic)
  do ic = 1, ntst
    do i = 1, ntst
      do lam = abs(tl(i) - tl(ic)), min(lammax, tl(i) + tl(ic)), 2
        if (.not. tri2(tI(i), tI(ic), 2 * lam)) cycle
        ff = phase((tl(ic) - tl(i) - lam) / 2) * 4.0_dp * pi * rad(lam, trad(i), trad(ic)) &
             * phase(tl(i) + (1 + tI(ic)) / 2 + lam) * sqrt(real((tI(i) + 1) * (tI(ic) + 1), dp)) &
             * sixj(2 * tl(i), tI(i), 1, tI(ic), 2 * tl(ic), 2 * lam) &
             * phase(tl(i)) * sqrt(real((2 * tl(i) + 1) * (2 * tl(ic) + 1) * (2 * lam + 1), dp) / (4.0_dp * pi)) &
             * threej0(tl(i), lam, tl(ic))
        ut(lam, i, ic) = ff
      end do
    end do
  end do
  deallocate (rad)
  write (*, '(a,i5,a,i4,a,i3,a,f8.5,a,f7.1,a)') ' third nucleon:', ntst, ' states (', nrad, ' radial), multipoles <=', lammax, &
    ', s = q b/sqrt 6 =', sy, ' (', omp_get_wtime() - t0, ' s)'

  ! ---- contraction.  For every block of rho_3(q) and every pair of classes (j', I'), (j, I) of the kept rows:
  !      D = A' R3 A^T on the rows of the two classes only (A: rows of the states with pair j <= jd), then
  !      S_lam(p', p) = sum D(p' tau', p tau) <tau'||U^lam||tau> for the multipoles that can reach a pair
  !      multipole K2 <= 2 jd and L2 <= lmx, and S added to the pair density of the j' x j block.
  !      Pairs of classes with |I' - I| > lammax carry no multipole and are not formed.
  lmx = 2 * jd + twoJ
  nth = omp_get_max_threads()
  call la_threads(1)
  ! one copy of the pair density per thread, added up after the loop
  allocate (r2(npst, npst, 0:2 * jd, 0:lmx, 0:twoJ, 0:nth - 1)); r2 = 0.0_dp
  ! blocks grouped by (channel', channel, K3): the 9j symbols of a group are kept (w9m) and computed once
  allocate (gord(nb), gbeg(nb + 1)); ngrp = 0
  block
    integer(i8), allocatable :: key(:)
    integer :: ii, jj, itmp
    allocate (key(nb))
    do ib = 1, nb
      key(ib) = (int(bl(1, ib), i8) * 4096 + bl(2, ib)) * 4096 + bl(3, ib); gord(ib) = ib
    end do
    do ii = 2, nb                                          ! insertion sort: the file is almost in this order
      itmp = gord(ii); jj = ii - 1
      do while (jj >= 1)
        if (key(gord(jj)) <= key(itmp)) exit
        gord(jj + 1) = gord(jj); jj = jj - 1
      end do
      gord(jj + 1) = itmp
    end do
    do ii = 1, nb
      if (ii == 1) then
        ngrp = 1; gbeg(1) = 1
      else if (key(gord(ii)) /= key(gord(ii - 1))) then
        ngrp = ngrp + 1; gbeg(ngrp) = ii
      end if
    end do
    gbeg(ngrp + 1) = nb + 1
  end block
  !$omp parallel private(ith, ib, cb, ck, K3, L3, kk)
  ith = omp_get_thread_num()
  block
    real(dp), allocatable :: dd(:), tmp(:, :), sm(:, :, :), w9m(:, :, :, :, :, :)
    integer :: ia, ik, r, rp, lm, K2a, L2a, jpp, jk, twIp, twIk, lo, hi, nia, nik, npp, npk, a0, k0, igr, ig, p1, p2, it2
    real(dp) :: w9, f, g, v
    allocate (sm(0:lammax, mxj, mxj), dd(1), w9m(0:lammax, 0:2 * jd, -jd:jd, -jd:jd, 0:jd, 0:jd))
    !$omp do schedule(dynamic, 1)
    do igr = 1, ngrp
      w9m = huge(1.0_dp)
      do ig = gbeg(igr), gbeg(igr + 1) - 1
      ib = gord(ig)
      cb = bl(1, ib); ck = bl(2, ib); K3 = bl(3, ib)
      L3 = bl(4, ib); kk = bl(5, ib)
      if (maxval(abs(r3(ib)%m)) < 1e-15_dp) cycle
      associate (hp => ch(cb), hk => ch(ck))
        if (hp%nr == 0 .or. hk%nr == 0) cycle
        ! tmp = A' R3 for all rows; D = tmp A^T then class by class
        allocate (tmp(hp%nr, hk%nst))
        call scipy_dgemm_64('N', 'N', int(hp%nr, i8), int(hk%nst, i8), int(hp%nst, i8), 1.0_dp, hp%a, int(hp%nr, i8), &
                            r3(ib)%m, int(hp%nst, i8), 0.0_dp, tmp, int(hp%nr, i8))
        do ia = 1, hp%ncl
          jpp = hp%cj(ia); twIp = hp%cI(ia); a0 = hp%r0(ia)
          nia = hp%r1(ia) - a0 + 1; npp = pj1(jpp) - pj0(jpp) + 1
          do ik = 1, hk%ncl
            jk = hk%cj(ik); twIk = hk%cI(ik); k0 = hk%r0(ik)
            nik = hk%r1(ik) - k0 + 1; npk = pj1(jk) - pj0(jk) + 1
            ! multipoles of the third nucleon that couple I' I, L3 to L2 <= lmx and K3 to K2 <= 2 jd
            lo = max(abs(twIp - twIk) / 2, L3 - lmx, K3 - 2 * jd, 0)
            hi = min(lammax, (twIp + twIk) / 2, L3 + lmx, K3 + 2 * jd)
            if (lo > hi) cycle
            if (size(dd) < nia * nik) then
              deallocate (dd); allocate (dd(nia * nik))
            end if
            call scipy_dgemm_64('N', 'T', int(nia, i8), int(nik, i8), int(hk%nst, i8), 1.0_dp, tmp(a0, 1), int(hp%nr, i8), &
                                hk%a(k0, 1), int(hk%nr, i8), 0.0_dp, dd, int(nia, i8))
            ! S_lam(p', p) = sum D(r', r) <tau'||U^lam||tau>
            sm(lo:hi, 1:npp, 1:npk) = 0.0_dp
            do r = 1, nik
              p2 = hk%lp(k0 + r - 1)
              it2 = hk%it(k0 + r - 1)
              do rp = 1, nia
                v = dd(rp + (r - 1) * nia); p1 = hp%lp(a0 + rp - 1)
                sm(lo:hi, p1, p2) = sm(lo:hi, p1, p2) + v * ut(lo:hi, hp%it(a0 + rp - 1), it2)
              end do
            end do
            do lm = lo, hi
              do K2a = abs(jpp - jk), min(jpp + jk, 2 * jd)
                ! the 9j symbol depends on the block only through K3 (J_a = j + I: (twoJ - twoI) / 2 in -j .. j)
                w9 = w9m(lm, K2a, (hp%twoJ - twIp) / 2, (hk%twoJ - twIk) / 2, jpp, jk)
                if (w9 == huge(1.0_dp)) then
                  w9 = sqrt(real((hp%twoJ + 1) * (hk%twoJ + 1) * (2 * K3 + 1), dp)) &
                       * ninej(2 * jpp, 2 * jk, 2 * K2a, twIp, twIk, 2 * lm, hp%twoJ, hk%twoJ, 2 * K3)
                  w9m(lm, K2a, (hp%twoJ - twIp) / 2, (hk%twoJ - twIk) / 2, jpp, jk) = w9
                end if
                if (w9 == 0.0_dp) cycle
                do L2a = abs(L3 - lm), min(L3 + lm, lmx), 2
                  if (.not. tri2(2 * K2a, 2 * L2a, 2 * kk)) cycle
                  g = sqrt(real((2 * L3 + 1) * (2 * lm + 1), dp) / (4.0_dp * pi * (2 * L2a + 1))) &
                    * cgc(2 * L3, 0, 2 * lm, 0, 2 * L2a, 0)
                  f = sqrt(real((2 * K2a + 1) * (2 * L2a + 1), dp)) * phase(K2a + L3 + kk) * g &
                      * sixj(2 * K2a, 2 * lm, 2 * K3, 2 * L3, 2 * kk, 2 * L2a) * w9 * real(qdir, dp)**L2a
                  if (f == 0.0_dp) cycle
                  do p2 = 1, npk
                    r2(pj0(jpp):pj1(jpp), pj0(jk) + p2 - 1, K2a, L2a, kk, ith) = &
                      r2(pj0(jpp):pj1(jpp), pj0(jk) + p2 - 1, K2a, L2a, kk, ith) + f * sm(lm, 1:npp, p2)
                  end do
                end do
              end do
            end do
          end do
        end do
        deallocate (tmp)
      end associate
      end do
    end do
    !$omp end do
    deallocate (sm, dd, w9m)
  end block
  !$omp end parallel
  call la_threads(nth)
  do ith = 1, nth - 1
    r2(:, :, :, :, :, 0) = r2(:, :, :, :, :, 0) + r2(:, :, :, :, :, ith)
  end do
  write (*, '(a,f7.1,a)') ' contraction done (', omp_get_wtime() - t0, ' s)'

  ! ---- pair form factor sqrt(4 pi) sum_p (j^/J^) R^000(p, p) and output
  x = 0.0_dp
  do ipp = 1, npst
    x = x + sqrt(4.0_dp * pi) * sqrt(real(2 * cl_j(pcl(ipp)) + 1, dp) / real(twoJ + 1, dp)) * r2(ipp, ipp, 0, 0, 0, 0)
  end do
  write (*, '(a,f14.10)') ' <exp(i q.(R_pair - R))> from the diagonal: ', x
  call write_rd()
  write (*, '(a,a,a,f7.1,a)') ' wrote ', trim(fout), ' (', omp_get_wtime() - t0, ' s)'

contains

  !> Triangle condition for the integers a, bb, cc with a + bb + cc even.
  logical function tri2(a, bb, cc)
    integer, intent(in) :: a, bb, cc
    tri2 = cc >= abs(a - bb) .and. cc <= a + bb .and. mod(a + bb + cc, 2) == 0
  end function tri2

  !> Spherical Bessel functions j(0:lm) at z >= 0: power series for z < 0.5, otherwise downward recurrence from far
  !> above lm (scaled against overflow), normalised to j_0 or j_1, whichever is larger.
  subroutine sphj(lm, z, j)
    integer, intent(in) :: lm
    real(dp), intent(in) :: z
    real(dp), intent(out) :: j(0:lm)
    real(dp) :: f0, f1, f2, t, s, df, j0, j1
    integer :: l, k, ls
    if (z < 0.5_dp) then
      df = 1.0_dp
      do l = 0, lm
        if (l > 0) df = df * z / (2 * l + 1)
        t = 1.0_dp; s = 1.0_dp
        do k = 1, 30
          t = -t * z * z / (2.0_dp * k * (2 * l + 2 * k + 1)); s = s + t
          if (abs(t) < 1.0e-18_dp) exit
        end do
        j(l) = df * s
      end do
      return
    end if
    ls = lm + 40 + int(1.5_dp * z)
    f2 = 0.0_dp; f1 = 1.0e-200_dp; j = 0.0_dp
    do l = ls, 1, -1
      f0 = (2 * l + 1) / z * f1 - f2
      if (l - 1 <= lm) j(l - 1) = f0
      if (l <= lm) j(l) = f1
      f2 = f1; f1 = f0
      if (abs(f1) > 1.0e200_dp) then
        f1 = f1 * 1.0e-200_dp; f2 = f2 * 1.0e-200_dp; j = j * 1.0e-200_dp
      end if
    end do
    j0 = sin(z) / z; j1 = sin(z) / z**2 - cos(z) / z
    if (abs(j0) >= abs(j1)) then
      j = j * (j0 / j(0))
    else
      j = j * (j1 / j(1))
    end if
  end subroutine sphj

  !> (l1 l2 l3; 0 0 0)
  real(dp) function threej0(l1, l2, l3) result(w)
    integer, intent(in) :: l1, l2, l3
    w = phase(l1 - l2) / sqrt(real(2 * l3 + 1, dp)) * cgc(2 * l1, 0, 2 * l2, 0, 2 * l3, 0)
  end function threej0

  !> Writes the two-nucleon density in the layout that rd_read of ../hobasis reads: header (after the non-zero blocks
  !> are counted in a first pass), then each block (K, L, k) between two classes of pair states.
  subroutine write_rd()
    integer :: uo, ca, cc, K, L, k2, nbo, pass, ip1, ip2
    real(dp), allocatable :: m(:, :)
    open (newunit=uo, file=part_name(fout), access='stream', form='unformatted', status='replace')
    do pass = 1, 2
      nbo = 0
      ! header: 2, Z, N, twoJ, twoMT, largest j, nq, blocks, number of isospin combinations, largest L2;  energy,
      ! angle, q, b;  2 (T_s, T', T) of the two combinations, T_s = 0 and 1
      if (pass == 2) then
        write (uo) 2, zz, nn, twoJ, twoMT, jd, nq, nbo_total, 2, lmx
        write (uo) energy, angle, q, b
        write (uo) 0, 0, 0, 2, 0, 0
      end if
      do ca = 1, ncls
        do cc = 1, ncls
          if (cl_t(ca) /= cl_t(cc)) cycle
          do K = 0, 2 * jd
            do L = 0, lmx
              do k2 = 0, twoJ
                allocate (m(cl_n(ca), cl_n(cc))); m = 0.0_dp
                do ip1 = 1, npst
                  if (pcl(ip1) /= ca) cycle
                  do ip2 = 1, npst
                    if (pcl(ip2) /= cc) cycle
                    m(prow(ip1), prow(ip2)) = r2(ip1, ip2, K, L, k2, 0)
                  end do
                end do
                if (maxval(abs(m)) > 0.0_dp) then
                  ! labels of a block: (j s parity t)', (j s parity t), K, L, k, number of the isospin combination,
                  ! size of the matrix
                  nbo = nbo + 1
                  if (pass == 2) then
                    write (uo) cl_j(ca), cl_s(ca), cl_par(ca), cl_t(ca), cl_j(cc), cl_s(cc), cl_par(cc), cl_t(cc), K, L, &
                      k2, cl_t(ca) + 1, &
                      cl_n(ca), cl_n(cc)
                    write (uo) m
                  end if
                end if
                deallocate (m)
              end do
            end do
          end do
        end do
      end do
      nbo_total = nbo
    end do
    close (uo)
    call rename_file(part_name(fout), fout)
    write (*, '(a,i6,a)') ' ', nbo_total, ' blocks'
  end subroutine write_rd

end program rho2_from3
