!> Validation 1: normalisation and signs.
!> Partial-wave matrix elements <p q alpha|V^(3)|p' q' alpha'> of the module tnf_mod against a direct numerical
!> evaluation of the momentum-space expression of Eq. (1) (module tnf_literal: explicit spin and isospin
!> matrices, general spherical harmonics), separately for the c1, c3, c4, cD, cE terms.
!>
!> Direct evaluation:
!>   <p q alpha|V|p' q' alpha'> = (2 pi)^-6 int dp^ dq^ dp'^ dq'^ Y_alpha^+(p^, q^) Vtilde(p, q; p', q') Y_alpha'(p'^, q'^)
!>     = (2 pi)^-6 (8 pi^2/(2J+1)) sum_M int dx int dp'^ dq'^ [ ... ](p^ = z, q^ = (sqrt(1-x^2), 0, x)),
!> a five-dimensional integral (Gauss-Legendre in the three polar angles, equidistant in the two azimuths).
!> Also checked here: the three parts V^(1) + V^(2) + V^(3) add up to the full force; V^(1), V^(2) are the
!> cyclic images of V^(3); V^(3) is symmetric under the exchange of nucleons 1 and 2; hermiticity.
!>
!> usage: test_me [nth [lambda [scale [nx [noreg]]]]]
!>   nth:    Gauss-Legendre points per polar angle of the direct evaluation (default 14)
!>   lambda: cutoff in MeV (default 450)
!>   scale:  factor for the numbers of points of the coordinate meshes of the module (default 1)
!>   nx:     points in x = cos(r, R) of the module (default 48)
!>   noreg:  1: in addition compare with the unregularised force (all regulators 1, C = -1/3) evaluated directly
!>           2: no module; direct evaluation for a series of cutoffs against the unregularised force
!>   rmax, smax: upper ends of the meshes in r and R (default 20 and 14 fm; the last panels keep their density)
program test_me
  use kinds
  use quadrature, only: gauleg
  use angmom, only: ylm
  use tnf_mod
  use tnf_literal
  implicit none
  integer, parameter :: nch = 13, nmom = 5, mxt = 160
  ! channels: l s j t lam 2I 2T
  integer :: chn(7, nch) = reshape([ &
             0, 0, 0, 1, 0, 1, 1, &      ! 1S0, lam = 0
             0, 1, 1, 0, 0, 1, 1, &      ! 3S1, lam = 0
             2, 1, 1, 0, 0, 1, 1, &      ! 3D1, lam = 0
             0, 1, 1, 0, 2, 3, 1, &      ! 3S1, lam = 2
             2, 1, 1, 0, 2, 3, 1, &      ! 3D1, lam = 2
             1, 1, 0, 1, 1, 1, 1, &      ! 3P0, lam = 1
             1, 0, 1, 0, 1, 1, 1, &      ! 1P1, lam = 1, I = 1/2
             1, 0, 1, 0, 1, 3, 1, &      ! 1P1, lam = 1, I = 3/2
             1, 1, 1, 1, 1, 3, 1, &      ! 3P1, lam = 1, I = 3/2
             2, 0, 2, 1, 2, 3, 1, &      ! 1D2, lam = 2, I = 3/2
             0, 0, 0, 1, 0, 1, 3, &      ! 1S0, lam = 0, T = 3/2
             1, 1, 1, 1, 1, 1, 3, &      ! 3P1, lam = 1, I = 1/2, T = 3/2
             0, 0, 0, 0, 0, 1, 1], &     ! l = 0, s = 0, t = 0: symmetric under the exchange of 1 and 2 (not allowed)
             [7, nch])
  character(len=22) :: chname(nch) = ['1S0 lam0 I1/2 T1/2    ', '3S1 lam0 I1/2 T1/2    ', '3D1 lam0 I1/2 T1/2    ', &
                                      '3S1 lam2 I3/2 T1/2    ', '3D1 lam2 I3/2 T1/2    ', '3P0 lam1 I1/2 T1/2    ', &
                                      '1P1 lam1 I1/2 T1/2    ', '1P1 lam1 I3/2 T1/2    ', '3P1 lam1 I3/2 T1/2    ', &
                                      '1D2 lam2 I3/2 T1/2    ', '1S0 lam0 I1/2 T3/2    ', '3P1 lam1 I1/2 T3/2    ', &
                                      'l0 s0 t0 (pair-symm.) ']
  ! momenta (fm^-1): p, q (final), p', q' (initial)
  real(dp) :: mom(4, nmom) = reshape([0.30_dp, 0.50_dp, 0.70_dp, 0.20_dp, &
                                      1.00_dp, 0.80_dp, 0.60_dp, 1.20_dp, &
                                      0.45_dp, 1.50_dp, 1.10_dp, 0.35_dp, &
                                      1.80_dp, 0.40_dp, 0.25_dp, 1.60_dp, &
                                      2.20_dp, 1.90_dp, 1.40_dp, 2.50_dp], [4, nmom])
  real(dp) :: lambda = 450.0_dp, scale = 1.0_dp, rup = 20.0_dp, sup = 14.0_dp
  real(dp) :: cc(5) = [-1.23_dp, -4.65_dp, 3.28_dp, 0.8918_dp, -0.38595_dp]
  character(len=2) :: tname(5) = ['c1', 'c3', 'c4', 'cD', 'cE']
  real(dp) :: melit(nch, nch, 5, nmom), memod(nch, nch, 5, nmom), mecol(nch, 1), pdum(1) = 0.0_dp, wdum(1) = 1.0_dp
  real(dp) :: meunr(nch, nch, 5, nmom)
  integer :: noreg = 0
  real(dp) :: dmax(5), smax(5), t0, t1
  integer :: nth, im, k, io, ii, narg, cnt, c0, c1, rate
  character(len=32) :: arg

  nth = 14
  narg = command_argument_count()
  if (narg >= 1) then
    call get_command_argument(1, arg); read (arg, *) nth
  end if
  if (narg >= 2) then
    call get_command_argument(2, arg); read (arg, *) lambda
  end if
  if (narg >= 3) then
    call get_command_argument(3, arg); read (arg, *) scale
    tnf_nrpts(1:4) = nint(scale * [48, 40, 48, 32]); tnf_nspts(1:4) = nint(scale * [36, 32, 44, 28])
  end if
  if (narg >= 4) then
    call get_command_argument(4, arg); read (arg, *) tnf_nx
  end if
  if (narg >= 5) then
    call get_command_argument(5, arg); read (arg, *) noreg
  end if
  if (narg >= 7) then
    call get_command_argument(6, arg); read (arg, *) rup
    call get_command_argument(7, arg); read (arg, *) sup
    tnf_redge(4) = rup; tnf_sedge(4) = sup
    tnf_nrpts(4) = nint(scale * 32 * (rup - 12.0_dp) / 8.0_dp); tnf_nspts(4) = nint(scale * 28 * (sup - 8.0_dp) / 6.0_dp)
  end if
  write (*, '(a)') '=== test_me: partial-wave matrix elements, module (coordinate space) against Eq. (1) (momentum space) ==='
  write (*, '(a,f6.1,a,5f10.5)') ' Lambda =', lambda, ' MeV; c1, c3, c4 [GeV^-1], cD, cE =', cc
  lit_lambda = lambda
  call lit_init()
  call algebra_checks()

  ! ---- direct evaluation only: approach to the unregularised force
  if (noreg == 2) then
    call cutoff_series()
    stop
  end if

  ! ---- module
  call system_clock(c0, rate)
  tnf_checkmode = .false.
  call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), 1, pdum, wdum, 1, pdum, wdum, &
                nch, chn(1, :), chn(2, :), chn(3, :), chn(4, :), chn(5, :), chn(6, :), chn(7, :), &
                nch, chn(1, :), chn(2, :), chn(3, :), chn(4, :), chn(5, :), chn(6, :), chn(7, :), 1)
  call tnf_info(6)
  do im = 1, nmom
    do ii = 1, nch
      do k = 1, 3
        call tnf_me_column(k, ii, mom(3, im), mom(4, im), 1, mom(1:1, im), mom(2:2, im), mecol)
        memod(:, ii, k, im) = mecol(:, 1)
      end do
      do io = 1, nch
        memod(io, ii, 4, im) = tnf_me_d(io, mom(1, im), mom(2, im), ii, mom(3, im), mom(4, im))
        memod(io, ii, 5, im) = tnf_me_e(io, mom(1, im), mom(2, im), ii, mom(3, im), mom(4, im))
      end do
    end do
  end do
  call system_clock(c1)
  t0 = real(c1 - c0, dp) / rate

  ! ---- direct evaluation
  call system_clock(c0)
  do im = 1, nmom
    call literal_me(mom(1, im), mom(2, im), mom(3, im), mom(4, im), nth, melit(:, :, :, im))
  end do
  call system_clock(c1)
  t1 = real(c1 - c0, dp) / rate
  write (*, '(a,i3,a,i3,a,i3,a)') ' direct evaluation: ', nth, ' points in x, ', nth, ' x', 2 * nth, &
    ' points for each of the directions p''^, q''^'
  write (*, '(a,f8.1,a,f8.1,a)') ' time: module', t0, ' s, direct evaluation', t1, ' s'

  write (*, *)
  write (*, '(a)') ' Largest deviation |module - direct| over all 169 channel pairs, relative to the largest element of the term:'
  write (*, '(a)') '   p     q     p''    q''  [fm^-1]   term   max|ME| [MeV fm^6]   max|dev|     relative'
  do im = 1, nmom
    do k = 1, 5
      smax(k) = maxval(abs(melit(:, :, k, im))); dmax(k) = maxval(abs(memod(:, :, k, im) - melit(:, :, k, im)))
      write (*, '(4f6.2,10x,a2,es18.6,2es14.3)') mom(:, im), tname(k), smax(k), dmax(k), dmax(k) / smax(k)
    end do
  end do

  write (*, *)
  write (*, '(a)') ' Selection of matrix elements (MeV fm^6), momentum set 2: (p, q, p'', q'') = (1.0, 0.8, 0.6, 1.2) fm^-1'
  write (*, '(a)') '   out channel             in channel              term      module             direct          difference'
  im = 2
  cnt = 0
  do k = 1, 5
    cnt = 0
    do ii = 1, nch
      do io = 1, nch
        if (abs(melit(io, ii, k, im)) < 0.02_dp * maxval(abs(melit(:, :, k, im)))) cycle
        cnt = cnt + 1
        if (mod(cnt, 4) /= 1 .and. k <= 3) cycle           ! every fourth of the larger elements
        write (*, '(3x,a22,2x,a22,2x,a2,2es19.10,es12.2)') chname(io), chname(ii), tname(k), memod(io, ii, k, im), &
          melit(io, ii, k, im), memod(io, ii, k, im) - melit(io, ii, k, im)
      end do
    end do
  end do

  ! ---- the unregularised force
  if (noreg == 1) then
    lit_noreg = .true.
    do im = 1, nmom
      call literal_me(mom(1, im), mom(2, im), mom(3, im), mom(4, im), nth, meunr(:, :, :, im))
    end do
    lit_noreg = .false.
    write (*, *)
    write (*, '(a,f8.1,a)') ' Limit of a large cutoff: module with Lambda =', lambda, ' MeV against the unregularised force (all regulators 1,'
    write (*, '(a)') ' C = -1/3) evaluated directly; largest deviation over all channel pairs relative to the largest element:'
    write (*, '(a)') '   p     q     p''    q''  [fm^-1]   term   max|ME unreg.|     module - unreg.   direct(Lambda) - unreg.'
    do im = 1, nmom
      do k = 1, 5
        smax(k) = maxval(abs(meunr(:, :, k, im)))
        write (*, '(4f6.2,10x,a2,es18.6,2es18.3)') mom(:, im), tname(k), smax(k), &
          maxval(abs(memod(:, :, k, im) - meunr(:, :, k, im))) / smax(k), maxval(abs(melit(:, :, k, im) - meunr(:, :, k, im))) / smax(k)
      end do
    end do
  end if

  ! ---- selection rules seen in the direct evaluation and in the module
  write (*, *)
  write (*, '(a)') ' Largest |ME| relative to the largest element of the term, all momentum sets:'
  write (*, '(a)') '   term   T = 1/2 <-> T = 3/2 (direct, module)   pair-antisymmetric <-> pair-symmetric (direct, module)'
  do k = 1, 5
    smax(k) = maxval(abs(melit(:, :, k, :)))
    dmax = 0.0_dp
    do ii = 1, nch
      do io = 1, nch
        if (chn(7, io) /= chn(7, ii)) then
          dmax(1) = max(dmax(1), maxval(abs(melit(io, ii, k, :)))); dmax(2) = max(dmax(2), maxval(abs(memod(io, ii, k, :))))
        end if
        if ((io == nch) .neqv. (ii == nch)) then
          dmax(3) = max(dmax(3), maxval(abs(melit(io, ii, k, :)))); dmax(4) = max(dmax(4), maxval(abs(memod(io, ii, k, :))))
        end if
      end do
    end do
    write (*, '(3x,a2,4x,2es12.2,14x,2es12.2)') tname(k), dmax(1:4) / smax(k)
  end do

contains

  !> Direct evaluation of Eq. (1) for a series of cutoffs against the unregularised force.
  subroutine cutoff_series()
    integer, parameter :: nl = 8
    real(dp) :: lams(nl) = [450.0_dp, 900.0_dp, 1800.0_dp, 3600.0_dp, 7200.0_dp, 14400.0_dp, 28800.0_dp, 115200.0_dp]
    real(dp) :: dv(5, nmom, nl), sc
    integer :: il, jm, kk
    lit_noreg = .true.
    do jm = 1, nmom
      call literal_me(mom(1, jm), mom(2, jm), mom(3, jm), mom(4, jm), nth, meunr(:, :, :, jm))
    end do
    lit_noreg = .false.
    do il = 1, nl
      lit_lambda = lams(il)
      do jm = 1, nmom
        call literal_me(mom(1, jm), mom(2, jm), mom(3, jm), mom(4, jm), nth, melit(:, :, :, jm))
        do kk = 1, 5
          sc = maxval(abs(meunr(:, :, kk, jm)))
          dv(kk, jm, il) = maxval(abs(melit(:, :, kk, jm) - meunr(:, :, kk, jm))) / sc
        end do
      end do
    end do
    write (*, *)
    write (*, '(a,i3,a)') ' Limit of a large cutoff: Eq. (1) evaluated directly (', nth, ' points per polar angle) for increasing Lambda against the'
    write (*, '(a)') ' unregularised force (all regulators 1, C = -1/3): largest deviation of a partial-wave matrix element over all 169'
    write (*, '(a)') ' channel pairs, relative to the largest element of the term.'
    do jm = 1, nmom
      write (*, '(a,4f6.2,a)') ' (p, q, p'', q'') =', mom(:, jm), ' fm^-1'
      write (*, '(a)') '   Lambda (MeV)       c1          c3          c4          cD          cE'
      do il = 1, nl
        write (*, '(f12.1,2x,5es12.3)') lams(il), dv(:, jm, il)
      end do
    end do
  end subroutine cutoff_series

  !> All matrix elements between the channels of the table for one set of momenta, five terms.
  subroutine literal_me(p, q, pp, qp, n, me)
    real(dp), intent(in) :: p, q, pp, qp
    integer, intent(in) :: n
    real(dp), intent(out) :: me(nch, nch, 5)
    real(dp) :: x(n), w(n), eta(8, nch), isof(nch, nch, 4), co(mxt), kf(3, 3), ki(3, 3), pv(3), qv(3), ppv(3), qpv(3)
    real(dp) :: wgt, sth, ph
    complex(dp), allocatable :: ybra(:, :, :, :), ytab(:, :, :)
    complex(dp) :: yk(8, nch, 2), sp(8, 8, 5), v(8), acc(nch, nch, 5), tmp
    integer :: ist(mxt, nch, 2), ml(mxt, nch, 2), mla(mxt, nch, 2), nt(nch, 2), lmax, ndir, nphi
    real(dp) :: cot(mxt, nch, 2)
    integer :: ic, jc, imm, ix, i1, i2, kk, kt, ipm, prm(3), iac, iab, sg, l, m, iso_id, ith, iph
    real(dp), allocatable :: dirs(:, :), wdir(:)
    integer, parameter :: v3perm_tpe(2) = [5, 2], v3perm_de(2) = [1, 4]

    call gauleg(n, x, w)
    nphi = 2 * n; ndir = n * nphi
    lmax = max(maxval(chn(1, :)), maxval(chn(5, :)))
    allocate (dirs(3, ndir), wdir(ndir), ytab(0:lmax, -lmax:lmax, ndir))
    do ith = 1, n
      sth = sqrt(1.0_dp - x(ith)**2)
      do iph = 1, nphi
        i1 = (ith - 1) * nphi + iph
        ph = 2.0_dp * pi * (iph - 0.5_dp) / nphi
        dirs(:, i1) = [sth * cos(ph), sth * sin(ph), x(ith)]
        wdir(i1) = w(ith) * 2.0_dp * pi / nphi
        do l = 0, lmax
          do m = -l, l
            ytab(l, m, i1) = ylm(l, m, x(ith), ph)
          end do
        end do
      end do
    end do
    ! isospin factors and coupling terms
    do ic = 1, nch
      call lit_isostate(chn(4, ic), chn(7, ic), 1, eta(:, ic))
      do imm = 1, 2
        call pw_terms(chn(1, ic), chn(2, ic), chn(3, ic), chn(5, ic), chn(6, ic), 1, 3 - 2 * imm, nt(ic, imm), &
                      ist(:, ic, imm), ml(:, ic, imm), mla(:, ic, imm), co)
        cot(:, ic, imm) = co
      end do
    end do
    do ic = 1, nch
      do jc = 1, nch
        do kk = 1, 3
          isof(ic, jc, kk) = real(dot_product(eta(:, ic), matmul(tij(:, :, kk), eta(:, jc))), dp)
        end do
        ! tau_1 x tau_2 . tau_3 is imaginary in this basis; keep the factor i in the accumulation below
        isof(ic, jc, 4) = aimag(dot_product(cmplx(eta(:, ic), 0.0_dp, dp), matmul(t123, eta(:, jc))))
      end do
    end do
    ! bra functions: p^ = z, q^ = (sqrt(1-x^2), 0, x)
    allocate (ybra(8, nch, 2, n))
    ybra = (0.0_dp, 0.0_dp)
    do ix = 1, n
      do ic = 1, nch
        do imm = 1, 2
          do kk = 1, nt(ic, imm)
            ybra(ist(kk, ic, imm), ic, imm, ix) = ybra(ist(kk, ic, imm), ic, imm, ix) + cot(kk, ic, imm) &
              * conjg(ylm(chn(1, ic), ml(kk, ic, imm), 1.0_dp, 0.0_dp) * ylm(chn(5, ic), mla(kk, ic, imm), x(ix), 0.0_dp))
          end do
        end do
      end do
    end do

    acc = (0.0_dp, 0.0_dp)
    !$omp parallel do collapse(2) private(ix, i1, i2, pv, qv, ppv, qpv, kf, ki, yk, ic, imm, kk, wgt, ipm, prm, sp, iac, iab, sg, &
    !$omp&   kt, iso_id, jc, v, tmp) reduction(+:acc) schedule(dynamic, 4)
    do ix = 1, n
      do i1 = 1, ndir
        pv = [0.0_dp, 0.0_dp, p]; qv = q * [sqrt(1.0_dp - x(ix)**2), 0.0_dp, x(ix)]
        call jacobi_to_single(pv, qv, kf)
        ppv = pp * dirs(:, i1)
        do i2 = 1, ndir
          qpv = qp * dirs(:, i2)
          call jacobi_to_single(ppv, qpv, ki)
          wgt = w(ix) * wdir(i1) * wdir(i2)
          yk = (0.0_dp, 0.0_dp)
          do ic = 1, nch
            do imm = 1, 2
              do kk = 1, nt(ic, imm)
                yk(ist(kk, ic, imm), ic, imm) = yk(ist(kk, ic, imm), ic, imm) + cot(kk, ic, imm) &
                  * ytab(chn(1, ic), ml(kk, ic, imm), i1) * ytab(chn(5, ic), mla(kk, ic, imm), i2)
              end do
            end do
          end do
          do ipm = 1, 4
            if (ipm <= 2) then
              prm = perms(:, v3perm_tpe(ipm))        ! (a,b,c) with the middle nucleon b = 3: (1,3,2) and (2,3,1)
            else
              prm = perms(:, v3perm_de(ipm - 2))     ! (a,b,c) with c = 3: (1,2,3) and (2,1,3)
            end if
            call lit_seed(prm, kf, ki, cc, sp, iac, iab, sg)
            do kt = 1, 5
              if (ipm <= 2 .and. kt > 3) cycle
              if (ipm > 2 .and. kt <= 3) cycle
              select case (kt)
              case (1, 2, 4); iso_id = iac
              case (3); iso_id = 4
              case default; iso_id = iab
              end select
              do imm = 1, 2
                do jc = 1, nch
                  v = matmul(sp(:, :, kt), yk(:, jc, imm))
                  do ic = 1, nch
                    if (isof(ic, jc, iso_id) == 0.0_dp) cycle
                    tmp = sum(ybra(:, ic, imm, ix) * v) * isof(ic, jc, iso_id) * wgt
                    if (kt == 3) tmp = tmp * ci * sg
                    acc(ic, jc, kt) = acc(ic, jc, kt) + tmp
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    !$omp end parallel do
    acc = acc * 8.0_dp * pi**2 / 2.0_dp / (2.0_dp * pi)**6
    if (maxval(abs(aimag(acc))) > 1.0e-9_dp * maxval(abs(acc))) write (*, '(a,es10.2)') &
      ' warning: imaginary part of the direct matrix elements', maxval(abs(aimag(acc)))
    me = real(acc, dp)
    deallocate (dirs, wdir, ytab, ybra)
  end subroutine literal_me

  !> Operator identities at random momenta, in the 64-dimensional spin-isospin space.
  subroutine algebra_checks()
    complex(dp) :: vfull(64, 64), v1(64, 64), v2(64, 64), v3(64, 64), vp(64, 64), pm(64, 64), vt(64, 64)
    real(dp) :: kf(3, 3), ki(3, 3), kfp(3, 3), kip(3, 3), r(12), d(6), sc
    integer :: it, n, k
    integer, allocatable :: sd(:)
    call random_seed(size=n)
    allocate (sd(n)); sd = 4711; call random_seed(put=sd)
    d = 0.0_dp
    write (*, '(a)') ' Operator identities at 20 random momenta (64 x 64 matrices, sum of the five terms and each term):'
    do it = 1, 20
      call random_number(r)
      r = 4.0_dp * (r - 0.5_dp)
      call jacobi_to_single(r(1:3), r(4:6), kf); call jacobi_to_single(r(7:9), r(10:12), ki)
      do k = 0, 5
        call lit_matrix(0, k, kf, ki, cc, vfull)
        call lit_matrix(1, k, kf, ki, cc, v1); call lit_matrix(2, k, kf, ki, cc, v2); call lit_matrix(3, k, kf, ki, cc, v3)
        sc = maxval(abs(vfull))
        d(1) = max(d(1), maxval(abs(v1 + v2 + v3 - vfull)) / sc)
        ! exchange of nucleons 1 and 2: P12 V3(k1 <-> k2) P12 = V3
        kfp(:, 1) = kf(:, 2); kfp(:, 2) = kf(:, 1); kfp(:, 3) = kf(:, 3)
        kip(:, 1) = ki(:, 2); kip(:, 2) = ki(:, 1); kip(:, 3) = ki(:, 3)
        call lit_matrix(3, k, kfp, kip, cc, vp)
        call perm_matrix([2, 1, 3], pm)
        vt = matmul(pm, matmul(vp, transpose(pm)))
        d(2) = max(d(2), maxval(abs(vt - v3)) / sc)
        ! cyclic permutation: nucleon 3 -> 1, 1 -> 2, 2 -> 3 maps V^(3) onto V^(1)
        kfp(:, 3) = kf(:, 1); kfp(:, 1) = kf(:, 2); kfp(:, 2) = kf(:, 3)
        kip(:, 3) = ki(:, 1); kip(:, 1) = ki(:, 2); kip(:, 2) = ki(:, 3)
        call lit_matrix(3, k, kfp, kip, cc, vp)
        call perm_matrix([2, 3, 1], pm)
        vt = matmul(pm, matmul(vp, transpose(pm)))
        d(3) = max(d(3), maxval(abs(vt - v1)) / sc)
        ! hermiticity: V(k', k)^+ = V(k, k')
        call lit_matrix(3, k, ki, kf, cc, vp)
        d(4) = max(d(4), maxval(abs(conjg(transpose(vp)) - v3)) / sc)
        call lit_matrix(0, k, ki, kf, cc, vp)
        d(5) = max(d(5), maxval(abs(conjg(transpose(vp)) - vfull)) / sc)
        ! full force symmetric under the exchange of nucleons 1 and 3
        kfp(:, 1) = kf(:, 3); kfp(:, 3) = kf(:, 1); kfp(:, 2) = kf(:, 2)
        kip(:, 1) = ki(:, 3); kip(:, 3) = ki(:, 1); kip(:, 2) = ki(:, 2)
        call lit_matrix(0, k, kfp, kip, cc, vp)
        call perm_matrix([3, 2, 1], pm)
        vt = matmul(pm, matmul(vp, transpose(pm)))
        d(6) = max(d(6), maxval(abs(vt - vfull)) / sc)
      end do
    end do
    write (*, '(a,es10.2)') '   V^(1) + V^(2) + V^(3) = sum of the six permutations of Eq. (1)        :', d(1)
    write (*, '(a,es10.2)') '   V^(3) symmetric under the exchange of nucleons 1 and 2                 :', d(2)
    write (*, '(a,es10.2)') '   V^(1) = cyclic image of V^(3)                                          :', d(3)
    write (*, '(a,es10.2)') '   V^(3)(k'', k)^+ = V^(3)(k, k'')                                          :', d(4)
    write (*, '(a,es10.2)') '   full force hermitian                                                   :', d(5)
    write (*, '(a,es10.2)') '   full force symmetric under the exchange of nucleons 1 and 3            :', d(6)
    write (*, *)
  end subroutine algebra_checks

  !> Matrix of the relabelling: nucleon n of the argument carries the quantum numbers of nucleon prm(n):
  !> (P f)(m_1, m_2, m_3) = f(m_prm(1), m_prm(2), m_prm(3)), in spin and isospin space.
  subroutine perm_matrix(prm, pm)
    integer, intent(in) :: prm(3)
    complex(dp), intent(out) :: pm(64, 64)
    integer :: is, it, m(3), mt(3), js, jt
    pm = (0.0_dp, 0.0_dp)
    do it = 1, 8
      mt = [1 - 2 * mod(it - 1, 2), 1 - 2 * mod((it - 1) / 2, 2), 1 - 2 * ((it - 1) / 4)]
      do is = 1, 8
        m = [1 - 2 * mod(is - 1, 2), 1 - 2 * mod((is - 1) / 2, 2), 1 - 2 * ((is - 1) / 4)]
        js = lstate(m(prm(1)), m(prm(2)), m(prm(3))); jt = lstate(mt(prm(1)), mt(prm(2)), mt(prm(3)))
        pm(is + 8 * (it - 1), js + 8 * (jt - 1)) = 1.0_dp
      end do
    end do
  end subroutine perm_matrix
end program test_me
