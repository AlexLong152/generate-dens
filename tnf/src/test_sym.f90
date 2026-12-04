!> Validation 2: symmetries.
!>   A. Operator level (literal Eq. (1), 64 x 64 matrices at random momenta): V^(3) and the full force are
!>      scalars under rotations, even under parity, and commute with the total isospin.
!>   B. Partial-wave level (module tnf_mod):
!>      1. hermiticity of the matrix elements <p q alpha|V^(3)|p' q' alpha'>;
!>      2. <Phi|V Psi> = <V Phi|Psi> through tnf_apply for two different states;
!>      3. with all selection rules switched off (tnf_checkmode): V^(3) Psi vanishes in channels that are
!>         symmetric under the exchange of nucleons 1 and 2, in channels of the other parity and in channels
!>         with the other total isospin; the result with M = +1/2 only equals that with both M;
!>      4. independence of M_T;
!>      5. conservation of J and independence of M: the matrix V_{alpha J M, alpha' J' M'}(r, R) from a
!>         four-dimensional angular integration with general spherical harmonics and explicit spin matrices,
!>         for J, J' = 1/2 and 3/2 and all M, against the matrix of the module (which uses one frame and
!>         M = +1/2); the same for the cD kernel in momentum space.
program test_sym
  use kinds
  use quadrature, only: gauleg, radial_mesh, sphere_grid
  use angmom, only: ylm
  use tnf_mod
  use tnf_literal
  use testwf, only: make_channels, project_model, setup_model, tail_state, pw_dot, seed_default
  implicit none
  real(dp), parameter :: lambda = 450.0_dp
  real(dp) :: cc(5) = [-1.23_dp, -4.65_dp, 3.28_dp, 0.8918_dp, -0.38595_dp]
  character(len=2) :: tname(5) = ['c1', 'c3', 'c4', 'cD', 'cE']
  ! ---- data of part B5: channels (six with J = 1/2, four with J = 3/2) and states (channel, 2J, 2M)
  integer, parameter :: nc12 = 6, nc32 = 4, ncht = nc12 + nc32, nst = 2 * nc12 + 4 * nc32, mxt = 160
  integer :: chn(7, ncht) = reshape([ &
             0, 0, 0, 1, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1, 2, 1, 1, 0, 0, 1, 1, 0, 1, 1, 0, 2, 3, 1, &
             1, 1, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 3, 1, &
             0, 1, 1, 0, 0, 1, 1, 0, 0, 0, 1, 2, 3, 1, 2, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1], [7, ncht])
  integer :: stc(nst), stj(nst), stm(nst), nt(nst), ist(mxt, nst), ml(mxt, nst), mla(mxt, nst)
  real(dp) :: cot(mxt, nst), cpl(5)
  complex(dp) :: iso(nst, nst, 4), s123(8, 8, 3, 3, 3)

  write (*, '(a)') '=== test_sym: symmetries of V^(3) ==='
  write (*, '(a,f7.1,a,5f10.5)') ' Lambda =', lambda, ' MeV; c1, c3, c4 (GeV^-1), cD, cE =', cc
  lit_lambda = lambda
  call lit_init()
  call setup_model(seed_default)
  call part_a()
  call part_b1()
  call part_b2()
  call part_b3()
  call part_b4()
  call part_b5()

contains

  ! ---------------------------------------------------------------------------------------------------
  subroutine part_a()
    complex(dp) :: v(64, 64), vr(64, 64), d8(8, 8), d64(64, 64), t64(64, 64, 3), tmp8(8, 8), f8(8, 8)
    real(dp) :: r(16), kf(3, 3), ki(3, 3), kfr(3, 3), kir(3, 3), rot(3, 3), ax(3), th, dev(4, 0:5, 2), sc
    integer :: it, n, k, wh, a, i, j, is, itt, iw
    integer, allocatable :: sd(:)
    call random_seed(size=n)
    allocate (sd(n)); sd = 1789; call random_seed(put=sd)
    dev = 0.0_dp
    ! total isospin T^a = (1/2) sum_n tau_n^a, acting on the isospin index
    t64 = (0.0_dp, 0.0_dp)
    do a = 1, 3
      tmp8 = 0.5_dp * (sgm(:, :, a, 1) + sgm(:, :, a, 2) + sgm(:, :, a, 3))
      do i = 1, 8
        do j = 1, 8
          do is = 1, 8
            t64(is + 8 * (i - 1), is + 8 * (j - 1), a) = tmp8(i, j)
          end do
        end do
      end do
    end do
    do it = 1, 20
      call random_number(r)
      call jacobi_to_single(4.0_dp * (r(1:3) - 0.5_dp), 4.0_dp * (r(4:6) - 0.5_dp), kf)
      call jacobi_to_single(4.0_dp * (r(7:9) - 0.5_dp), 4.0_dp * (r(10:12) - 0.5_dp), ki)
      ! rotation by the angle th about the axis ax (Rodrigues); spin rotation exp(-i th ax.sigma/2) for each nucleon
      ax = r(13:15) - 0.5_dp; ax = ax / sqrt(sum(ax * ax)); th = 2.0_dp * pi * r(16)
      do i = 1, 3
        do j = 1, 3
          rot(i, j) = (1.0_dp - cos(th)) * ax(i) * ax(j) - sin(th) * sum(leps(i, j, :) * ax)
        end do
        rot(i, i) = rot(i, i) + cos(th)
      end do
      d8 = unit8
      do n = 1, 3
        f8 = cos(0.5_dp * th) * unit8 - ci * sin(0.5_dp * th) * sdot(n, ax)
        d8 = matmul(d8, f8)
      end do
      d64 = (0.0_dp, 0.0_dp)
      do itt = 1, 8
        d64(1 + 8 * (itt - 1):8 * itt, 1 + 8 * (itt - 1):8 * itt) = d8
      end do
      kfr = matmul(rot, kf); kir = matmul(rot, ki)
      do iw = 1, 2
        wh = 3; if (iw == 2) wh = 0
        do k = 0, 5
          call lit_matrix(wh, k, kf, ki, cc, v)
          sc = maxval(abs(v))
          call lit_matrix(wh, k, kfr, kir, cc, vr)
          dev(1, k, iw) = max(dev(1, k, iw), maxval(abs(vr - matmul(d64, matmul(v, conjg(transpose(d64)))))) / sc)
          call lit_matrix(wh, k, -kf, -ki, cc, vr)
          dev(2, k, iw) = max(dev(2, k, iw), maxval(abs(vr - v)) / sc)
          do a = 1, 3
            dev(3, k, iw) = max(dev(3, k, iw), maxval(abs(matmul(v, t64(:, :, a)) - matmul(t64(:, :, a), v))) / sc)
          end do
          ! check of the rotation matrix itself: a rotated vector operator
          dev(4, k, iw) = max(dev(4, k, iw), maxval(abs(matmul(rot, transpose(rot)) - reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                                        1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3]))))
        end do
      end do
    end do
    write (*, *)
    write (*, '(a)') ' A. Operator level: literal Eq. (1) at 20 random momenta and rotations, 64 x 64 spin-isospin matrices.'
    write (*, '(a)') '    Largest deviation relative to the largest matrix element; columns: sum of the terms, c1, c3, c4, cD, cE'
    do iw = 1, 2
      if (iw == 1) write (*, '(a)') '    part V^(3):'
      if (iw == 2) write (*, '(a)') '    full force (six permutations):'
      write (*, '(a,6es10.2)') '      V(R k'', R k) - D(R) V(k'', k) D(R)^+     ', dev(1, :, iw)
      write (*, '(a,6es10.2)') '      V(-k'', -k) - V(k'', k)                  ', dev(2, :, iw)
      write (*, '(a,6es10.2)') '      [V, T^a], a = x, y, z                  ', dev(3, :, iw)
    end do
    write (*, '(a,es10.2,a)') '    (orthogonality of the rotation matrices: ', maxval(dev(4, :, :)), ')'
    write (*, '(a)') '    => J, parity, T and M_T are conserved and the matrix elements do not depend on M and M_T.'
  end subroutine part_a

  ! ---------------------------------------------------------------------------------------------------
  !> Hermiticity of the partial-wave matrix elements of the module.
  subroutine part_b1()
    integer, parameter :: nch = 12, nmom = 4
    integer :: chb(7, nch) = reshape([ &
               0, 0, 0, 1, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1, 2, 1, 1, 0, 0, 1, 1, 0, 1, 1, 0, 2, 3, 1, &
               2, 1, 1, 0, 2, 3, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 1, 1, 1, 0, 1, 0, 1, 3, 1, &
               1, 1, 1, 1, 1, 3, 1, 2, 0, 2, 1, 2, 3, 1, 0, 0, 0, 1, 0, 1, 3, 1, 1, 1, 1, 1, 1, 3], [7, nch])
    real(dp) :: mom(4, nmom) = reshape([0.4_dp, 0.6_dp, 0.9_dp, 0.3_dp, 1.1_dp, 0.8_dp, 0.5_dp, 1.4_dp, &
                                        2.0_dp, 1.3_dp, 0.7_dp, 0.9_dp, 1.6_dp, 2.2_dp, 2.4_dp, 1.1_dp], [4, nmom])
    integer, parameter :: np = 4, nq = 4
    real(dp) :: p(np), wp(np), q(nq), wq(nq), mf(nch, nch, 5), mr(nch, nch, 5), col(nch, 1), dev(5), big(5)
    integer :: im, k, ii, io
    call radial_mesh(np, 0, 1.0_dp, 5.0_dp, 18.0_dp, p, wp); q = p; wq = wp
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                  nch, chb(1, :), chb(2, :), chb(3, :), chb(4, :), chb(5, :), chb(6, :), chb(7, :), &
                  nch, chb(1, :), chb(2, :), chb(3, :), chb(4, :), chb(5, :), chb(6, :), chb(7, :), 1)
    dev = 0.0_dp; big = 0.0_dp
    do im = 1, nmom
      do ii = 1, nch
        do k = 1, 3
          call tnf_me_column(k, ii, mom(3, im), mom(4, im), 1, mom(1:1, im), mom(2:2, im), col); mf(:, ii, k) = col(:, 1)
          call tnf_me_column(k, ii, mom(1, im), mom(2, im), 1, mom(3:3, im), mom(4:4, im), col); mr(ii, :, k) = col(:, 1)
        end do
        do io = 1, nch
          mf(io, ii, 4) = tnf_me_d(io, mom(1, im), mom(2, im), ii, mom(3, im), mom(4, im))
          mr(ii, io, 4) = tnf_me_d(io, mom(3, im), mom(4, im), ii, mom(1, im), mom(2, im))
          mf(io, ii, 5) = tnf_me_e(io, mom(1, im), mom(2, im), ii, mom(3, im), mom(4, im))
          mr(ii, io, 5) = tnf_me_e(io, mom(3, im), mom(4, im), ii, mom(1, im), mom(2, im))
        end do
      end do
      do k = 1, 5
        dev(k) = max(dev(k), maxval(abs(mf(:, :, k) - mr(:, :, k))) / maxval(abs(mf(:, :, k))))
        big(k) = max(big(k), maxval(abs(mf(:, :, k))))
      end do
    end do
    write (*, *)
    write (*, '(a)') ' B1. Hermiticity of the partial-wave matrix elements of the module: 12 channels (ten with T = 1/2, two with'
    write (*, '(a)') '     T = 3/2), 4 sets (p, q, p'', q''); <p q a|V|p'' q'' a''> - <p'' q'' a''|V|p q a> from two separate evaluations,'
    write (*, '(a)') '     relative to the largest element of the term:'
    write (*, '(a,5(3x,a2,es10.2))') '    ', (tname(k), dev(k), k=1, 5)
    write (*, '(a,5es12.4)') '     largest elements (MeV fm^6):', big
  end subroutine part_b1

  ! ---------------------------------------------------------------------------------------------------
  !> <Phi|V Psi> = <V Phi|Psi> through the complete chain of tnf_apply.
  subroutine part_b2()
    integer, parameter :: np = 56, nq = 64
    real(dp) :: p(np), wp(np), q(nq), wq(nq), wt(5), a, b
    integer :: nch, k, mode
    integer, allocatable :: l(:), s(:), j(:), t(:), lamb(:), twoI(:), twoT(:)
    real(dp), allocatable :: psi(:, :, :), phi(:, :, :), vpsi(:, :, :), vphi(:, :, :)
    call radial_mesh(44, 12, 1.0_dp, 5.0_dp, 18.0_dp, p, wp)
    call radial_mesh(52, 12, 1.0_dp, 5.0_dp, 18.0_dp, q, wq)
    call make_channels(5, 99, 99, .false., nch, l, s, j, t, lamb, twoI, twoT)
    allocate (psi(np, nq, nch), phi(np, nq, nch), vpsi(np, nq, nch), vphi(np, nq, nch))
    call project_model(np, p, nq, q, nch, l, s, j, t, lamb, twoI, twoT, 1, 0, psi)
    call tail_state(np, p, nq, q, nch, l, j, lamb, 0.43_dp, 2.3_dp, 0.3_dp, phi)
    phi = phi / sqrt(pw_dot(np, p, wp, nq, q, wq, nch, phi, phi))
    write (*, *)
    write (*, '(a,i3,a)') ' B2. <Phi|V_k^(3) Psi> and <V_k^(3) Phi|Psi> through tnf_apply_terms (meshes of SPEC,', nch, &
      ' channels with j <= 5);'
    write (*, '(a)') '     Psi: model wave function, Phi: state with a realistic range (see test_pw), both normalised. MeV.'
    do mode = 0, 2
      tnf_interp = mode
      call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                    nch, l, s, j, t, lamb, twoI, twoT, nch, l, s, j, t, lamb, twoI, twoT, 1)
      if (mode == 0) write (*, '(a)') '     Psi enters with the quadrature of its mesh (default):'
      if (mode == 1) write (*, '(a)') '     Psi interpolated with cubic splines (tnf_interp = 1):'
      if (mode == 2) write (*, '(a)') '     Psi interpolated with local polynomials of degree 7 (tnf_interp = 2):'
      do k = 1, 5
        wt = 0.0_dp; wt(k) = 1.0_dp
        call tnf_apply_terms(wt, psi, vpsi)
        call tnf_apply_terms(wt, phi, vphi)
        a = pw_dot(np, p, wp, nq, q, wq, nch, phi, vpsi); b = pw_dot(np, p, wp, nq, q, wq, nch, vphi, psi)
        write (*, '(7x,a2,2f18.12,a,es10.2)') tname(k), a, b, '   difference', a - b
      end do
    end do
    tnf_interp = 0
  end subroutine part_b2

  ! ---------------------------------------------------------------------------------------------------
  !> All channels with j <= jmax: pair symmetry isym = (-1)^(l+s+t) (-1 allowed), parity ipar = (-1)^(l+lam).
  subroutine all_channels(jmax, n, ch, isym, ipar)
    integer, intent(in) :: jmax
    integer, intent(out) :: n
    integer, allocatable, intent(out) :: ch(:, :), isym(:), ipar(:)
    integer :: pass, jj, ss, ll, tt, ii, la, t2
    do pass = 1, 2
      n = 0
      do t2 = 1, 3, 2
        do tt = 0, 1
          if (t2 == 3 .and. tt == 0) cycle
          do jj = 0, jmax
            do ss = 0, 1
              do ll = abs(jj - ss), jj + ss
                do ii = abs(2 * jj - 1), 2 * jj + 1, 2
                  do la = (ii - 1) / 2, (ii + 1) / 2
                    n = n + 1
                    if (pass == 2) then
                      ch(:, n) = [ll, ss, jj, tt, la, ii, t2]
                      isym(n) = (-1)**(ll + ss + tt); ipar(n) = (-1)**(ll + la)
                    end if
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      if (pass == 1) allocate (ch(7, n), isym(n), ipar(n))
    end do
  end subroutine all_channels

  ! ---------------------------------------------------------------------------------------------------
  subroutine part_b3()
    integer, parameter :: np = 28, nq = 28, jmax = 3
    real(dp) :: p(np), wp(np), q(nq), wq(nq), wt(5), big(5, 5), nrm(5), dm(5)
    integer :: nin, nall, k, i, ngrp(5), kk
    integer, allocatable :: l(:), s(:), j(:), t(:), lamb(:), twoI(:), twoT(:), ch(:, :), isym(:), ipar(:), grp(:), map(:)
    real(dp), allocatable :: psi(:, :, :), vall(:, :, :, :), vdef(:, :, :)
    call radial_mesh(20, 8, 1.0_dp, 5.0_dp, 18.0_dp, p, wp)
    call radial_mesh(20, 8, 1.0_dp, 5.0_dp, 18.0_dp, q, wq)
    call make_channels(jmax, 99, 99, .false., nin, l, s, j, t, lamb, twoI, twoT)
    allocate (psi(np, nq, nin))
    call project_model(np, p, nq, q, nin, l, s, j, t, lamb, twoI, twoT, 1, 0, psi)
    call all_channels(jmax, nall, ch, isym, ipar)
    allocate (grp(nall), map(nall), vall(np, nq, nall, 5), vdef(np, nq, nin))
    ! groups: 1 allowed with T = 1/2; 2 allowed quantum numbers but T = 3/2; 3 symmetric under 1 <-> 2, parity +;
    !         4 antisymmetric, parity -; 5 symmetric, parity -
    ngrp = 0; map = 0
    do i = 1, nall
      if (isym(i) == -1 .and. ipar(i) == 1 .and. ch(7, i) == 1) then
        grp(i) = 1
        do k = 1, nin
          if (all(ch(:, i) == [l(k), s(k), j(k), t(k), lamb(k), twoI(k), twoT(k)])) map(i) = k
        end do
      else if (isym(i) == -1 .and. ipar(i) == 1) then
        grp(i) = 2
      else if (isym(i) == 1 .and. ipar(i) == 1) then
        grp(i) = 3
      else if (isym(i) == -1) then
        grp(i) = 4
      else
        grp(i) = 5
      end if
      ngrp(grp(i)) = ngrp(grp(i)) + 1
    end do
    tnf_checkmode = .true.
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                  nin, l, s, j, t, lamb, twoI, twoT, &
                  nall, ch(1, :), ch(2, :), ch(3, :), ch(4, :), ch(5, :), ch(6, :), ch(7, :), 1)
    do k = 1, 5
      wt = 0.0_dp; wt(k) = 1.0_dp
      call tnf_apply_terms(wt, psi, vall(:, :, :, k))
    end do
    big = 0.0_dp
    do i = 1, nall
      do k = 1, 5
        big(k, grp(i)) = max(big(k, grp(i)), maxval(abs(vall(:, :, i, k))))
      end do
    end do
    write (*, *)
    write (*, '(a)') ' B3. Selection rules, all of them switched off in the module (tnf_checkmode; both M summed). Input: model wave'
    write (*, '(a,i3,a,i2,a,i4,a)') '     function in the', nin, ' allowed channels with j <=', jmax, '; output: all', nall, &
      ' channels (l s) j t, (lam 1/2) I, J = 1/2, T'
    write (*, '(a)') '     with j <= 3, any symmetry and parity (mesh 28 x 28). Largest |V_k^(3) Psi| at a mesh point (MeV fm^3):'
    write (*, '(a)') '     group of output channels                         number      c1          c3          c4          cD          cE'
    write (*, '(a,i6,2x,5es12.3)') '     allowed, T = 1/2                               ', ngrp(1), big(:, 1)
    write (*, '(a,i6,2x,5es12.3)') '     antisymmetric under 1 <-> 2, parity +, T = 3/2 ', ngrp(2), big(:, 2)
    write (*, '(a,i6,2x,5es12.3)') '     symmetric under 1 <-> 2, parity +              ', ngrp(3), big(:, 3)
    write (*, '(a,i6,2x,5es12.3)') '     antisymmetric under 1 <-> 2, parity -          ', ngrp(4), big(:, 4)
    write (*, '(a,i6,2x,5es12.3)') '     symmetric under 1 <-> 2, parity -              ', ngrp(5), big(:, 5)
    ! default mode: M = +1/2 only, selection rules imposed
    tnf_checkmode = .false.
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                  nin, l, s, j, t, lamb, twoI, twoT, nin, l, s, j, t, lamb, twoI, twoT, 1)
    dm = 0.0_dp; nrm = 0.0_dp
    do k = 1, 5
      wt = 0.0_dp; wt(k) = 1.0_dp
      call tnf_apply_terms(wt, psi, vdef)
      do i = 1, nall
        kk = map(i)
        if (kk > 0) dm(k) = max(dm(k), maxval(abs(vdef(:, :, kk) - vall(:, :, i, k))))
      end do
      nrm(k) = maxval(abs(vdef))
    end do
    write (*, '(a)') '     default mode (M = +1/2 only, selection rules used) against the sum over both M, allowed channels:'
    write (*, '(a,5es12.3)') '     largest difference of V_k^(3) Psi relative to the largest value:     ', dm / nrm
    deallocate (psi, vall, vdef)
  end subroutine part_b3

  ! ---------------------------------------------------------------------------------------------------
  !> Independence of M_T; no coupling between T = 1/2 and T = 3/2.
  subroutine part_b4()
    integer, parameter :: np = 28, nq = 28, jmax = 3
    real(dp) :: p(np), wp(np), q(nq), wq(nq), wt(5), d(5), sc(5), cr(5, 2)
    integer :: nch, k, n12
    integer, allocatable :: l(:), s(:), j(:), t(:), lamb(:), twoI(:), twoT(:)
    real(dp), allocatable :: psi(:, :, :), vp(:, :, :, :), vm(:, :, :), half(:, :, :), vh(:, :, :)
    call radial_mesh(20, 8, 1.0_dp, 5.0_dp, 18.0_dp, p, wp)
    call radial_mesh(20, 8, 1.0_dp, 5.0_dp, 18.0_dp, q, wq)
    call make_channels(jmax, 99, 99, .true., nch, l, s, j, t, lamb, twoI, twoT)
    n12 = count(twoT == 1)
    allocate (psi(np, nq, nch), vp(np, nq, nch, 5), vm(np, nq, nch), half(np, nq, nch), vh(np, nq, nch))
    ! model wave function in the T = 1/2 channels, an arbitrary smooth state in the T = 3/2 channels
    call tail_state(np, p, nq, q, nch, l, j, lamb, 0.43_dp, 2.3_dp, 0.3_dp, psi)
    psi = 0.02_dp * psi
    call project_model(np, p, nq, q, n12, l(1:n12), s(1:n12), j(1:n12), t(1:n12), lamb(1:n12), twoI(1:n12), twoT(1:n12), &
                       1, 0, psi(:, :, 1:n12))
    tnf_checkmode = .true.
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                  nch, l, s, j, t, lamb, twoI, twoT, nch, l, s, j, t, lamb, twoI, twoT, 1)
    cr = 0.0_dp
    do k = 1, 5
      wt = 0.0_dp; wt(k) = 1.0_dp
      call tnf_apply_terms(wt, psi, vp(:, :, :, k))
      sc(k) = maxval(abs(vp(:, :, :, k)))
      ! T = 1/2 input only -> T = 3/2 output, and the reverse
      half = psi; half(:, :, n12 + 1:) = 0.0_dp
      call tnf_apply_terms(wt, half, vh)
      cr(k, 1) = maxval(abs(vh(:, :, n12 + 1:))) / sc(k)
      half = psi; half(:, :, 1:n12) = 0.0_dp
      call tnf_apply_terms(wt, half, vh)
      cr(k, 2) = maxval(abs(vh(:, :, 1:n12))) / sc(k)
    end do
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), np, p, wp, nq, q, wq, &
                  nch, l, s, j, t, lamb, twoI, twoT, nch, l, s, j, t, lamb, twoI, twoT, -1)
    do k = 1, 5
      wt = 0.0_dp; wt(k) = 1.0_dp
      call tnf_apply_terms(wt, psi, vm)
      d(k) = maxval(abs(vm - vp(:, :, :, k))) / sc(k)
    end do
    tnf_checkmode = .false.
    write (*, *)
    write (*, '(a,i3,a,i3,a)') ' B4. Isospin (selection rules switched off):', nch, ' channels with j <= 3, of which', nch - n12, &
      ' with T = 3/2; the input has components'
    write (*, '(a)') '     with T = 1/2 and with T = 3/2. Relative to the largest |V_k^(3) Psi|:      c1          c3          c4          cD          cE'
    write (*, '(a,5es12.3)') '     V Psi for M_T = -1/2 (3H) minus V Psi for M_T = +1/2 (3He)       ', d
    write (*, '(a,5es12.3)') '     T = 3/2 components of V Psi for an input with T = 1/2 only       ', cr(:, 1)
    write (*, '(a,5es12.3)') '     T = 1/2 components of V Psi for an input with T = 3/2 only       ', cr(:, 2)
  end subroutine part_b4

  ! ---------------------------------------------------------------------------------------------------
  !> Conservation of J and independence of M from four-dimensional angular integrations.
  subroutine part_b5()
    integer :: n, ic, m
    real(dp) :: co(mxt), eta(8, ncht)
    complex(dp), allocatable :: vm(:, :, :)
    real(dp), allocatable :: vmod(:, :)
    real(dp) :: pts(2, 2) = reshape([1.0_dp, 0.8_dp, 2.2_dp, 1.5_dp], [2, 2]), wt(3), res(4), p(2), wp(2), qd(2, 2)
    integer :: ip, k, a, b, e, n1, n2, igrid, nth, nph

    ! states: channel, 2J, 2M
    n = 0
    do ic = 1, ncht
      do m = -1, 1, 2
        if (ic > nc12) cycle
        n = n + 1; stc(n) = ic; stj(n) = 1; stm(n) = m
      end do
      do m = -3, 3, 2
        if (ic <= nc12) cycle
        n = n + 1; stc(n) = ic; stj(n) = 3; stm(n) = m
      end do
    end do
    do n = 1, nst
      ic = stc(n)
      call pw_terms(chn(1, ic), chn(2, ic), chn(3, ic), chn(5, ic), chn(6, ic), stj(n), stm(n), nt(n), ist(:, n), ml(:, n), &
                    mla(:, n), co)
      cot(:, n) = co
    end do
    do ic = 1, ncht
      call lit_isostate(chn(4, ic), chn(7, ic), 1, eta(:, ic))
    end do
    do n1 = 1, nst
      do n2 = 1, nst
        do k = 1, 3
          iso(n1, n2, k) = dot_product(cmplx(eta(:, stc(n1)), 0.0_dp, dp), matmul(tij(:, :, k), eta(:, stc(n2))))
        end do
        iso(n1, n2, 4) = dot_product(cmplx(eta(:, stc(n1)), 0.0_dp, dp), matmul(t123, eta(:, stc(n2))))
      end do
    end do
    do a = 1, 3
      do b = 1, 3
        do e = 1, 3
          s123(:, :, a, b, e) = matmul(sisj(:, :, a, b, 1, 2), sgm(:, :, e, 3))
        end do
      end do
    end do

    ! the module with the six channels of J = 1/2, default mode
    call radial_mesh(2, 0, 1.0_dp, 5.0_dp, 18.0_dp, p, wp)
    call tnf_init(lambda, cc(1), cc(2), cc(3), cc(4), cc(5), 2, p, wp, 2, p, wp, &
                  nc12, chn(1, 1:nc12), chn(2, 1:nc12), chn(3, 1:nc12), chn(4, 1:nc12), chn(5, 1:nc12), chn(6, 1:nc12), &
                  chn(7, 1:nc12), nc12, chn(1, 1:nc12), chn(2, 1:nc12), chn(3, 1:nc12), chn(4, 1:nc12), chn(5, 1:nc12), &
                  chn(6, 1:nc12), chn(7, 1:nc12), 1)
    call tnf_strengths(cpl)
    allocate (vm(nst, nst, 3), vmod(nc12, nc12))

    write (*, *)
    write (*, '(a)') ' B5. Conservation of J and independence of M. V_{a J M, a'' J'' M''}(r, R) = int dr^ dR^ Y^+ V(r, R) Y from a'
    write (*, '(a)') '     four-dimensional angular integration (general Y_lm, explicit 8 x 8 spin matrices), six channels with'
    write (*, '(a)') '     J = 1/2 (M = +-1/2) and four with J = 3/2 (M = -3/2 ... 3/2): 28 states. Relative to the largest element:'
    write (*, '(a)') '       (i) largest element with (J, M) /= (J'', M'');  (ii) largest difference between the values of M;'
    write (*, '(a)') '       (iii) largest difference to the matrix of the module (J = 1/2; one frame, M = +1/2);  (iv) imaginary part'
    write (*, '(a)') '     r (fm)  R (fm)  grid(th x ph)  term     largest      (i)        (ii)       (iii)      (iv)'
    do ip = 1, 2
      do igrid = 1, 2
        nth = 14 + 6 * (igrid - 1); nph = 2 * nth
        call coord4(pts(1, ip), pts(2, ip), nth, nph, vm)
        do k = 1, 3
          wt = 0.0_dp; wt(k) = 1.0_dp
          call tnf_coord_matrix(pts(1, ip), pts(2, ip), wt, vmod)
          call analyse(vm(:, :, k), vmod, res)
          write (*, '(4x,2f8.2,i8,a,i3,6x,a2,es12.4,4es11.2)') pts(:, ip), nth, ' x', nph, tname(k), maxval(abs(vm(:, :, k))), res
        end do
      end do
    end do

    ! cD kernel in momentum space, channels with l = 0 only
    qd = reshape([0.7_dp, 1.3_dp, 1.9_dp, 0.6_dp], [2, 2])
    write (*, '(a)') '     the same for the cD term, <p q a J M|V_D^(3)|p'' q'' a'' J'' M''> with p = p'' = 0 (channels with l = 0):'
    write (*, '(a)') '     q       q'' (fm^-1)  grid       term     largest      (i)        (ii)       (iii)      (iv)'
    do ip = 1, 2
      do igrid = 1, 2
        nth = 14 + 6 * (igrid - 1); nph = 2 * nth
        call momd4(qd(1, ip), qd(2, ip), nth, nph, vm(:, :, 1))
        do n1 = 1, nc12
          do n2 = 1, nc12
            vmod(n1, n2) = tnf_me_d(n1, 0.0_dp, qd(1, ip), n2, 0.0_dp, qd(2, ip))
          end do
        end do
        call analyse(vm(:, :, 1), vmod, res)
        write (*, '(4x,2f8.2,i8,a,i3,6x,a2,es12.4,4es11.2)') qd(:, ip), nth, ' x', nph, tname(4), maxval(abs(vm(:, :, 1))), res
      end do
    end do
  end subroutine part_b5

    subroutine analyse(v, vref, r)
      complex(dp), intent(in) :: v(nst, nst)
      real(dp), intent(in) :: vref(nc12, nc12)
      real(dp), intent(out) :: r(4)
      real(dp) :: sc
      integer :: i1, i2, j1, j2
      sc = maxval(abs(v))
      r = 0.0_dp
      do i1 = 1, nst
        do i2 = 1, nst
          if (stj(i1) /= stj(i2) .or. stm(i1) /= stm(i2)) then
            r(1) = max(r(1), abs(v(i1, i2)) / sc)
          else
            ! compare with the element of the same channels and the largest M
            do j1 = 1, nst
              do j2 = 1, nst
                if (stc(j1) == stc(i1) .and. stc(j2) == stc(i2) .and. stm(j1) == stm(j2)) &
                  r(2) = max(r(2), abs(v(i1, i2) - v(j1, j2)) / sc)
              end do
            end do
            if (stj(i1) == 1) r(3) = max(r(3), abs(v(i1, i2) - vref(stc(i1), stc(i2))) / sc)
          end if
          r(4) = max(r(4), abs(aimag(v(i1, i2))) / sc)
        end do
      end do
    end subroutine analyse

    !> Spin-angle functions of all states for the directions number i1 (pair) and i2 (spectator).
    subroutine states_at(ytab, lmx, i1, i2, psi)
      integer, intent(in) :: lmx, i1, i2
      complex(dp), intent(in) :: ytab(0:lmx, -lmx:lmx, *)
      complex(dp), intent(out) :: psi(8, nst)
      integer :: nn, kk, cc1
      psi = (0.0_dp, 0.0_dp)
      do nn = 1, nst
        cc1 = stc(nn)
        do kk = 1, nt(nn)
          psi(ist(kk, nn), nn) = psi(ist(kk, nn), nn) + cot(kk, nn) * ytab(chn(1, cc1), ml(kk, nn), i1) &
                                 * ytab(chn(5, cc1), mla(kk, nn), i2)
        end do
      end do
    end subroutine states_at

    subroutine make_grid(nth, nph, lmx, ndir, dirs, wdir, ytab)
      integer, intent(in) :: nth, nph, lmx
      integer, intent(out) :: ndir
      real(dp), allocatable, intent(out) :: dirs(:, :), wdir(:)
      complex(dp), allocatable, intent(out) :: ytab(:, :, :)
      real(dp), allocatable :: cth(:), phi(:)
      integer :: i, ll, mm
      ndir = nth * nph
      allocate (dirs(3, ndir), wdir(ndir), cth(ndir), phi(ndir), ytab(0:lmx, -lmx:lmx, ndir))
      call sphere_grid(nth, nph, dirs, cth, phi, wdir)
      ytab = (0.0_dp, 0.0_dp)
      do i = 1, ndir
        do ll = 0, lmx
          do mm = -ll, ll
            ytab(ll, mm, i) = ylm(ll, mm, cth(i), phi(i))
          end do
        end do
      end do
    end subroutine make_grid

    !> Two-pion exchange: v(n1, n2, k) for the terms k = c1, c3, c4.
    subroutine coord4(r, bigR, nth, nph, v)
      real(dp), intent(in) :: r, bigR
      integer, intent(in) :: nth, nph
      complex(dp), intent(out) :: v(nst, nst, 3)
      real(dp), allocatable :: dirs(:, :), wdir(:)
      complex(dp), allocatable :: ytab(:, :, :)
      complex(dp) :: psi(8, nst), o(8, 8, 3), w(8, nst, 3), acc(nst, nst, 3)
      real(dp) :: x1(3), x2(3), a1, e1, d1, a2, e2, d2, m1(3, 3), m2(3, 3), k1(3, 3), k3(3, 3), k4, wgt
      integer :: ndir, i1, i2, aa, bb, ee, c, d, kt, na, nb
      call make_grid(nth, nph, 2, ndir, dirs, wdir, ytab)
      acc = (0.0_dp, 0.0_dp)
      !$omp parallel do private(i1, i2, x1, x2, a1, e1, d1, a2, e2, d2, m1, m2, k1, k3, k4, o, aa, bb, ee, c, d, psi, w, kt, na, &
      !$omp&  nb, wgt) reduction(+:acc) schedule(dynamic, 4)
      do i1 = 1, ndir
        do i2 = 1, ndir
          x1 = 0.5_dp * r * dirs(:, i1) - bigR * dirs(:, i2)
          x2 = -0.5_dp * r * dirs(:, i1) - bigR * dirs(:, i2)
          call tnf_radial(sqrt(sum(x1 * x1)), a1, e1, d1)
          call tnf_radial(sqrt(sum(x2 * x2)), a2, e2, d2)
          do aa = 1, 3
            do bb = 1, 3
              m1(aa, bb) = e1 * x1(aa) * x1(bb); m2(aa, bb) = e2 * x2(aa) * x2(bb)
              k1(aa, bb) = d1 * d2 * x1(aa) * x2(bb)
            end do
            m1(aa, aa) = m1(aa, aa) + a1; m2(aa, aa) = m2(aa, aa) + a2
          end do
          k3 = matmul(m1, transpose(m2))               ! M1^ac M2^bc
          o = (0.0_dp, 0.0_dp)
          do aa = 1, 3
            do bb = 1, 3
              o(:, :, 1) = o(:, :, 1) + cpl(1) * k1(aa, bb) * sisj(:, :, aa, bb, 1, 2)
              o(:, :, 2) = o(:, :, 2) + cpl(2) * k3(aa, bb) * sisj(:, :, aa, bb, 1, 2)
              do ee = 1, 3
                k4 = 0.0_dp
                do c = 1, 3
                  do d = 1, 3
                    if (leps(c, d, ee) /= 0.0_dp) k4 = k4 + leps(c, d, ee) * m1(aa, c) * m2(bb, d)
                  end do
                end do
                o(:, :, 3) = o(:, :, 3) + cpl(3) * k4 * s123(:, :, aa, bb, ee)
              end do
            end do
          end do
          call states_at(ytab, 2, i1, i2, psi)
          do kt = 1, 3
            w(:, :, kt) = matmul(o(:, :, kt), psi)
          end do
          wgt = wdir(i1) * wdir(i2)
          do nb = 1, nst
            do na = 1, nst
              acc(na, nb, 1) = acc(na, nb, 1) + wgt * iso(na, nb, 1) * dot_product(psi(:, na), w(:, nb, 1))
              acc(na, nb, 2) = acc(na, nb, 2) + wgt * iso(na, nb, 1) * dot_product(psi(:, na), w(:, nb, 2))
              acc(na, nb, 3) = acc(na, nb, 3) + wgt * iso(na, nb, 4) * dot_product(psi(:, na), w(:, nb, 3))
            end do
          end do
        end do
      end do
      !$omp end parallel do
      v = acc
    end subroutine coord4

    !> cD term: v(n1, n2) = cpl4/(4 pi^4) int dq^ dq'^ Y^+(q^) [T13 s3^a s1^b + T23 s3^a s2^b] M^ab(q - q') Y(q'^)
    !> for the states with l = 0 (the others are set to zero).
    subroutine momd4(q, qp, nth, nph, v)
      real(dp), intent(in) :: q, qp
      integer, intent(in) :: nth, nph
      complex(dp), intent(out) :: v(nst, nst)
      real(dp), allocatable :: dirs(:, :), wdir(:)
      complex(dp), allocatable :: ytab(:, :, :)
      complex(dp) :: pb(8, nst), pk(8, nst), o1(8, 8), o2(8, 8), w1(8, nst), w2(8, nst), acc(nst, nst)
      real(dp) :: qq(3), q2, ff, ww, mab, lam, mpi, csub, wgt
      integer :: ndir, i1, i2, aa, bb, na, nb
      lam = lambda / tnf_hbarc; mpi = tnf_Mpi / tnf_hbarc; csub = lit_C(lam, mpi)
      call make_grid(nth, nph, 2, ndir, dirs, wdir, ytab)
      acc = (0.0_dp, 0.0_dp)
      !$omp parallel do private(i1, i2, qq, q2, ff, ww, mab, o1, o2, aa, bb, pb, pk, w1, w2, na, nb, wgt) reduction(+:acc) &
      !$omp&  schedule(dynamic, 4)
      do i1 = 1, ndir
        do i2 = 1, ndir
          qq = q * dirs(:, i1) - qp * dirs(:, i2)
          q2 = sum(qq * qq); ff = exp(-(q2 + mpi**2) / lam**2); ww = ff / (q2 + mpi**2)
          o1 = (0.0_dp, 0.0_dp); o2 = o1
          do aa = 1, 3
            do bb = 1, 3
              mab = qq(aa) * qq(bb) * ww
              if (aa == bb) mab = mab + csub * ff
              o1 = o1 + mab * sisj(:, :, aa, bb, 3, 1)
              o2 = o2 + mab * sisj(:, :, aa, bb, 3, 2)
            end do
          end do
          ! the pair direction does not matter for l = 0: take the direction number 1
          call states_at(ytab, 2, 1, i1, pb)
          call states_at(ytab, 2, 1, i2, pk)
          w1 = matmul(o1, pk); w2 = matmul(o2, pk)
          wgt = wdir(i1) * wdir(i2)
          do nb = 1, nst
            if (chn(1, stc(nb)) /= 0) cycle
            do na = 1, nst
              if (chn(1, stc(na)) /= 0) cycle
              acc(na, nb) = acc(na, nb) + wgt * (iso(na, nb, 2) * dot_product(pb(:, na), w1(:, nb)) &
                                                 + iso(na, nb, 3) * dot_product(pb(:, na), w2(:, nb)))
            end do
          end do
        end do
      end do
      !$omp end parallel do
      ! Y_00 of the pair is contained in both functions; the two integrals over the pair directions give (4 pi)^2,
      ! together with (2 pi)^-6: 1/(4 pi^4)
      v = acc * cpl(4) / (4.0_dp * pi**4)
    end subroutine momd4
end program test_sym
