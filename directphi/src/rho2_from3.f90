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
  use kinds, only: dp, pi
  use ho_lib, only: ho_init, cgc, sixj, ninej, phase
  use rhoq, only: radpoly
  use omp_lib, only: omp_get_max_threads, omp_get_thread_num, omp_get_wtime
  implicit none
  type chn
    integer :: twoJ, par, twoT, nst, dj, nfull, isrg, nr
    integer, allocatable :: n1(:), l1(:), s(:), j1(:), t(:), n2(:), l2(:), twoI(:)
    real(dp), allocatable :: c(:, :), a(:, :)                 ! c(dj, nst); a(nr, nst): rows with j1 <= jd
    integer, allocatable :: ip(:), it(:), cls(:), r0(:), r1(:)   ! per kept row: pair state, third state, class; class rows
    integer, allocatable :: cj(:), cI(:)                      ! class: j1, twoI
    integer :: ncl
  end type chn
  type(chn), allocatable :: ch(:)
  character(500) :: fst, frq, fout, arg
  integer :: u, hdr(11), i, c, nch, jd, qdir, lammax, zz, nn, nq, A, twoJ, twoT, twoMT, nb, ib, np3, ic, ncls
  integer :: hs(4), cb, ck, K3, L3, kk, twoTs, l, n, s, t, j, par, lam, n2, l2, twoI, nth, ith
  real(dp) :: q, energy, angle, omega, b, scale, e0, hd(4), sy, yy, t0, x, ff
  integer, allocatable :: bl(:, :), pidx(:, :, :, :, :), tidx(:, :, :), pcl(:), prow(:), cl_j(:), cl_s(:), cl_par(:), &
    cl_t(:), cl_n(:)
  integer, allocatable :: tn(:), tl(:), tI(:)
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
  read (u) hs; read (u) hd
  if (hs(1) /= 31415) error stop 'rho2_from3: not a states file'
  nch = hs(4); allocate (ch(nch)); b = hd(3)
  do c = 1, nch
    associate (h => ch(c))
      read (u) h%twoJ, h%par, h%twoT, h%nst, h%dj, h%nfull, h%isrg
      allocate (h%n1(h%dj), h%l1(h%dj), h%s(h%dj), h%j1(h%dj), h%t(h%dj), h%n2(h%dj), h%l2(h%dj), h%twoI(h%dj), h%c(h%dj, h%nst))
      read (u) h%n1, h%l1, h%s, h%j1, h%t, h%n2, h%l2, h%twoI
      allocate (d(h%nst)); read (u) d; deallocate (d)
      read (u) h%c
    end associate
  end do
  close (u)
  nq = maxval([(maxval(2 * ch(c)%n1 + ch(c)%l1), c = 1, nch)])

  ! ---- pair states (classes j, s, par, t with j <= jd; rows l ascending, then n with 2n + l <= nq) and third states
  allocate (pidx(0:nq / 2, 0:nq, 0:1, 0:jd, 0:1)); pidx = 0
  ncls = 0; npst = 0
  allocate (cl_j(64), cl_s(64), cl_par(64), cl_t(64), cl_n(64), pcl(100000), prow(100000))
  do j = 0, jd; do s = 0, 1; do par = 0, 1; do t = 0, 1
    nwr = 0
    do l = abs(j - s), j + s
      if (mod(l, 2) /= par .or. mod(l + s + t, 2) == 0) cycle
      nwr = nwr + (nq - l) / 2 + 1
    end do
    if (nwr == 0) cycle
    ncls = ncls + 1; cl_j(ncls) = j; cl_s(ncls) = s; cl_par(ncls) = par; cl_t(ncls) = t; cl_n(ncls) = nwr; nwr = 0
    do l = abs(j - s), j + s
      if (mod(l, 2) /= par .or. mod(l + s + t, 2) == 0) cycle
      do n = 0, (nq - l) / 2
        npst = npst + 1; nwr = nwr + 1; pidx(n, l, s, j, t) = npst; pcl(npst) = ncls; prow(npst) = nwr
      end do
    end do
  end do; end do; end do; end do
  allocate (tidx(0:nq / 2, 0:nq, 2)); tidx = 0; ntst = 0
  allocate (tn(4 * (nq + 1)**2), tl(4 * (nq + 1)**2), tI(4 * (nq + 1)**2))
  do l2 = 0, nq; do i = 1, 2
    twoI = 2 * l2 + 2 * i - 3
    if (twoI < 1) cycle
    do n2 = 0, (nq - l2) / 2
      ntst = ntst + 1; tidx(n2, l2, i) = ntst; tn(ntst) = n2; tl(ntst) = l2; tI(ntst) = twoI
    end do
  end do; end do

  ! ---- kept rows (j1 <= jd), grouped by class (j1, I) of the coupling
  do c = 1, nch
    associate (h => ch(c))
      h%nr = count(h%j1 <= jd)
      allocate (h%a(h%nr, h%nst), h%ip(h%nr), h%it(h%nr), h%cls(h%nr))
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
  A = hdr(3); twoJ = hdr(5); twoT = hdr(7); twoMT = hdr(8); nb = hdr(11)
  if (twoT /= 0) error stop 'rho2_from3: only T = 0'
  read (u) omega, x, scale, e0
  if (abs(x - b) > 1e-10_dp * b) error stop 'rho2_from3: b of the states and of the density differ'
  if (hdr(10) /= nch) error stop 'rho2_from3: channels differ'
  do c = 1, nch
    read (u) hs
    if (any(hs /= [ch(c)%twoJ, ch(c)%par, ch(c)%twoT, ch(c)%nst])) error stop 'rho2_from3: channels differ'
  end do
  allocate (bl(6, nb), r3(nb))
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

  ! ---- reduced matrix elements of U^lam between third states:  ut(it', it, lam)
  allocate (ut(ntst, ntst, 0:lammax)); ut = 0.0_dp
  sy = q * b / sqrt(6.0_dp); yy = sy * sy / 4.0_dp
  !$omp parallel do private(i, ic, lam, d, np3, x, ff, n) schedule(dynamic)
  do ic = 1, ntst
    allocate (d(0:200))
    do i = 1, ntst
      do lam = abs(tl(i) - tl(ic)), min(lammax, tl(i) + tl(ic)), 2
        if (.not. tri2(tI(i), tI(ic), 2 * lam)) cycle
        call radpoly(tn(i), tl(i), tn(ic), tl(ic), lam, d, np3)
        x = 0.0_dp
        do n = np3 - 1, 0, -1
          x = x * yy + d(n)
        end do
        x = x * exp(-yy) * sy**lam                                  ! (-1)^(n'+n) int R R j_lam x^2
        ff = phase((tl(ic) - tl(i) - lam) / 2) * 4.0_dp * pi * x &
             * phase(tl(i) + (1 + tI(ic)) / 2 + lam) * sqrt(real((tI(i) + 1) * (tI(ic) + 1), dp)) &
             * sixj(2 * tl(i), tI(i), 1, tI(ic), 2 * tl(ic), 2 * lam) &
             * phase(tl(i)) * sqrt(real((2 * tl(i) + 1) * (2 * tl(ic) + 1) * (2 * lam + 1), dp) / (4.0_dp * pi)) &
             * threej0(tl(i), lam, tl(ic))
        ut(i, ic, lam) = ff
      end do
    end do
    deallocate (d)
  end do
  write (*, '(a,i5,a,i3,a,f8.5,a,f7.1,a)') ' third nucleon:', ntst, ' states, multipoles <=', lammax, ', s = q b/sqrt 6 =', sy, &
    ' (', omp_get_wtime() - t0, ' s)'

  ! ---- contraction
  lmx = 2 * jd + twoJ
  nth = omp_get_max_threads()
  allocate (r2(npst, npst, 0:2 * jd, 0:lmx, 0:twoJ, 0:nth - 1)); r2 = 0.0_dp
  !$omp parallel private(ith, ib, cb, ck, K3, L3, kk, twoTs)
  ith = omp_get_thread_num()
  block
    real(dp), allocatable :: dd(:, :), tmp(:, :), sm(:, :)
    integer :: ia, ik, r, rp, lm, K2a, L2a, jpp, jk, twIp, twIk
    real(dp) :: w9, f, g
    !$omp do schedule(dynamic, 1)
    do ib = 1, nb
      cb = bl(1, ib); ck = bl(2, ib); K3 = bl(3, ib); L3 = bl(4, ib); kk = bl(5, ib)
      if (maxval(abs(r3(ib)%m)) < 1e-15_dp) cycle
      associate (hp => ch(cb), hk => ch(ck))
        if (hp%nr == 0 .or. hk%nr == 0) cycle
        allocate (tmp(hp%nr, hk%nst), dd(hp%nr, hk%nr))
        tmp = matmul(hp%a, r3(ib)%m); dd = matmul(tmp, transpose(hk%a))
        allocate (sm(npst, npst))
        do ia = 1, hp%ncl
          jpp = hp%cj(ia); twIp = hp%cI(ia)
          do ik = 1, hk%ncl
            jk = hk%cj(ik); twIk = hk%cI(ik)
            do lm = 0, lammax
              if (.not. tri2(twIp, twIk, 2 * lm)) cycle
              ! S(p', p) = sum D(r', r) <tau'||U^lam||tau>
              sm = 0.0_dp
              do r = hk%r0(ik), hk%r1(ik)
                do rp = hp%r0(ia), hp%r1(ia)
                  sm(hp%ip(rp), hk%ip(r)) = sm(hp%ip(rp), hk%ip(r)) + dd(rp, r) * ut(hp%it(rp), hk%it(r), lm)
                end do
              end do
              do K2a = abs(jpp - jk), min(jpp + jk, 2 * jd)
                w9 = sqrt(real((hp%twoJ + 1) * (hk%twoJ + 1) * (2 * K3 + 1), dp)) &
                     * ninej(2 * jpp, 2 * jk, 2 * K2a, twIp, twIk, 2 * lm, hp%twoJ, hk%twoJ, 2 * K3)
                if (w9 == 0.0_dp) cycle
                do L2a = abs(L3 - lm), min(L3 + lm, lmx), 2
                  if (.not. tri2(2 * K2a, 2 * L2a, 2 * kk)) cycle
                  g = sqrt(real((2 * L3 + 1) * (2 * lm + 1), dp) / (4.0_dp * pi * (2 * L2a + 1))) &
                    * cgc(2 * L3, 0, 2 * lm, 0, 2 * L2a, 0)
                  f = sqrt(real((2 * K2a + 1) * (2 * L2a + 1), dp)) * phase(K2a + L3 + kk) * g &
                      * sixj(2 * K2a, 2 * lm, 2 * K3, 2 * L3, 2 * kk, 2 * L2a) * w9 * real(qdir, dp)**L2a
                  if (f == 0.0_dp) cycle
                  r2(:, :, K2a, L2a, kk, ith) = r2(:, :, K2a, L2a, kk, ith) + f * sm
                end do
              end do
            end do
          end do
        end do
        deallocate (tmp, dd, sm)
      end associate
    end do
    !$omp end do
  end block
  !$omp end parallel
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
    open (newunit=uo, file=trim(fout), access='stream', form='unformatted', status='replace')
    do pass = 1, 2
      nbo = 0
      if (pass == 2) then
        write (uo) 2, zz, nn, twoJ, twoMT, jd, nq, nbo_total, 2, lmx
        write (uo) energy, angle, q, b
        write (uo) 0, 0, 0, 2, 0, 0
      end if
      do ca = 1, ncls
        do cc = 1, ncls
          if (cl_t(ca) /= cl_t(cc)) cycle
          do K = 0, 2 * jd; do L = 0, lmx; do k2 = 0, twoJ
            allocate (m(cl_n(ca), cl_n(cc))); m = 0.0_dp
            do ip1 = 1, npst
              if (pcl(ip1) /= ca) cycle
              do ip2 = 1, npst
                if (pcl(ip2) /= cc) cycle
                m(prow(ip1), prow(ip2)) = r2(ip1, ip2, K, L, k2, 0)
              end do
            end do
            if (maxval(abs(m)) > 0.0_dp) then
              nbo = nbo + 1
              if (pass == 2) then
                write (uo) cl_j(ca), cl_s(ca), cl_par(ca), cl_t(ca), cl_j(cc), cl_s(cc), cl_par(cc), cl_t(cc), K, L, &
                  k2, cl_t(ca) + 1, &
                  cl_n(ca), cl_n(cc)
                write (uo) m
              end if
            end if
            deallocate (m)
          end do; end do; end do
        end do
      end do
      nbo_total = nbo
    end do
    close (uo)
    write (*, '(a,i6,a)') ' ', nbo_total, ' blocks'
  end subroutine write_rd

end program rho2_from3
