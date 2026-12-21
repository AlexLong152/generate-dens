!> Three-nucleon cluster operator of the Hamiltonian of A nucleons, for every channel of level 3 of the tower:
!>
!>   H_A = sum over triples of  h3,    h3 = alpha T3 + beta [V_NN(3) + V_C(3)] + V_3N,
!>   alpha = 3 / (A (A - 2)),  beta = 1 / (A - 2)      (A = 3: alpha = beta = 1),
!>
!> T3: kinetic energy of three nucleons; V_NN(3), V_C(3): sums of the three pair forces; V_3N = H3(lambda) - T3 -
!> V_NN(3)(lambda) from a file of a3_srg_t (or of a3_freqconv, module srg3file) where one exists for the channel
!> (induced plus evolved three-nucleon force), otherwise 0.  Four-nucleon and higher induced forces are not included.
module h3mod
  use kinds, only: int32, dp, i8
  use pairme, only: pairop, pair_kinetic, pair_oscillator, pair_coulomb, pair_from_file
  use a3basis, only: a3set, a3_build, chan, a3_chan, a3_pair_matrix, a3_free_chan
  use jtower, only: tower, chan_dimn, sp, brows, bs_mm
  use fastla, only: scipy_dgemm_64
  use clusterop, only: dmat, opset, topset, opblk_mm
  use srg3file, only: srg3hd, srg3_open, srg3_check_states, srg3_source, nn_source
  implicit none
  private
  public :: h3_build, op_need, op_tri, op_lift_tri
  !> Momentum mesh of the NN potential files (arguments of radial_mesh, fm^-1): 200 points on (0, 10), half of them
  !> below 5, and 48 points on (10, 36)
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
  integer, parameter :: srg_twojmax = 9        !< largest 2J of the three-nucleon files (run_srg_om.sh)
contains

  !> PREFIX_J<2J><p|m>.bin
  function srg_name(prefix, twoJ, par) result(fn)
    character(*), intent(in) :: prefix
    integer, intent(in) :: twoJ, par
    character(500) :: fn
    write (fn, '(a,a,i0,a,a)') trim(prefix), '_J', twoJ, 'pm'(par + 1:par + 1), '.bin'
  end function srg_name

  !> Cluster operators h3 and T3 (MeV) for the nucleus of ma = A nucleons: one matrix per channel of level 3 of tw,
  !> between the antisymmetric states of the channel.  omega: oscillator energy in MeV.
  !> fpot: charge-averaged NN potential (evolved, if srg files are used); wcoul: weight of alpha/r in the isospin-1
  !> pairs (1/3 for T = 0; 0: none); pre(1), pre(2): prefixes of the three-nucleon files for T3 = 1/2, 3/2 ('none').
  !> h3: cluster operator; t3: kinetic energy T3.  nfile: channels with a file.
  !> fpot = 'oscillator', 'oscillator:C' or 'oscillator:C:V0' (C > 0, default 1; V0 in MeV, default 0): no file; the
  !> pair force is C hbar omega rho^2 / A - V0 (pairme), for which the nucleus has the energy
  !> (N_0 + 3 (A - 1) / 2) hbar omega sqrt(C) - V0 A (A - 1) / 2, exactly in every model space for C = 1.  This tests
  !> the solver without any input file (the Lanczos iteration finds a bound state: V0 large enough for E < 0).
  !> Every channel with J <= 9/2 must have its three-nucleon file if a prefix is given; the higher ones have none and are
  !> used without V_3N.  The states of a file are compared with those of the channel by their labels (N, L, 2S, i), i =
  !> number of the state in its block (N, L, S, T), and by the kinetic energy of the file: a block is fixed only up to a
  !> rotation, which the labels do not show (srg3_check_states).  All files must have one lambda and one
  !> bare NN potential (its checksum), those of the evolved NN potential fpot, as far as the files name them.
  subroutine h3_build(tw, ma, omega, fpot, wcoul, pre, h3, t3, nfile)
    type(tower), intent(in) :: tw
    integer, intent(in) :: ma
    real(dp), intent(in) :: omega, wcoul
    character(*), intent(in) :: fpot, pre(2)
    type(opset), intent(out) :: h3, t3
    integer, intent(out) :: nfile
    type(a3set) :: set
    type(chan) :: ch
    type(pairop) :: opt, opv, opc
    real(dp) :: alpha, beta, cosc, v0, lam3, lam2
    type(srg3hd) :: sh
    character(80) :: word
    real(dp), allocatable :: tm(:, :), vm(:, :), vc(:, :), g(:, :), tf(:, :)
    integer(int32), allocatable :: lab(:)
    integer :: ic, twoT, d, u, ntot, i, tsrc
    integer(i8) :: crc, crc2, crc3               ! checksums of the bare NN potential (-1: not known)
    logical :: ex
    character(500) :: fn
    ntot = tw%ntot
    ! kinetic energy of k nucleons: 1/k of the sum of hbar omega x^2 over their pairs (k = 3: T3; k = A: the nucleus);
    ! each pair of the nucleus lies in A - 2 of its triples
    alpha = 3.0_dp / (ma * (ma - 2.0_dp)); beta = 1.0_dp / (ma - 2.0_dp)
    call pair_kinetic(omega, ntot, opt)
    if (fpot(1:min(10, len(fpot))) == 'oscillator') then
      ! C and V0: the text behind the first colon with the colons as blanks; a missing V0 is 0
      word = '1 0 0'
      if (len_trim(fpot) > 11) word = trim(fpot(12:))//' 0'
      do i = 1, len(word)
        if (word(i:i) == ':') word(i:i) = ' '
      end do
      read (word, *) cosc, v0
      call pair_oscillator(omega, ntot, cosc / ma, v0, opv)
    else
      ! the charge average is stored as the state mt = 0 of the isospin-1 pairs: weight 1 there, 0 for nn and pp
      call pair_from_file(trim(fpot), mesh, omega, ntot, [0.0_dp, 1.0_dp, 0.0_dp], opv)
    end if
    if (wcoul /= 0.0_dp) call pair_coulomb(omega, ntot, wcoul, opc)
    h3%n = 3; t3%n = 3; nfile = 0; lam3 = 0.0_dp; crc3 = -1
    allocate (h3%c(tw%lev(3)%nch), t3%c(tw%lev(3)%nch))
    ! isospin 1/2, then 3/2, of the three nucleons: a3_build makes the blocks of one isospin
    do twoT = 1, tw%lev(3)%tmax2, 2
      call a3_build(set, ntot, ntot, twoT, .false.)
      do ic = 1, tw%lev(3)%nch
        associate (c => tw%lev(3)%c(ic))
          if (c%twoT /= twoT) cycle
          call a3_chan(set, c%twoJ, c%par, c%nmax, ch)
          d = ch%d
          if (d /= c%d) error stop 'h3_build: dimension of the channel differs from the tower'
          allocate (tm(d, d), vm(d, d), vc(d, d), h3%c(ic)%m(d, d), t3%c(ic)%m(d, d))
          ! matrices of the pair 1 2; between antisymmetric states the sum over the three pairs is three times this, so
          ! that T3 = hbar omega x_12^2 (x = p b sqrt(2))
          call a3_pair_matrix(ch, opt, tm); call a3_pair_matrix(ch, opv, vm)
          vc = 0.0_dp
          if (wcoul /= 0.0_dp) call a3_pair_matrix(ch, opc, vc)
          h3%c(ic)%m = alpha * tm + 3.0_dp * beta * (vm + vc)
          fn = srg_name(pre((twoT + 1) / 2), c%twoJ, c%par)
          inquire (file=trim(fn), exist=ex)
          ! V_3N = H3(lambda) - T3 - 3 V_NN from the file; the Coulomb force is not part of the evolved Hamiltonian
          if (trim(pre((twoT + 1) / 2)) == 'none') ex = .false.
          if (.not. ex .and. trim(pre((twoT + 1) / 2)) /= 'none' .and. c%twoJ <= srg_twojmax) then
            write (*, '(a,a)') ' missing: ', trim(fn)
            error stop 'h3_build: a three-nucleon file is missing (J <= 9/2 needs one per channel)'
          end if
          if (ex) then
            call srg3_open(fn, u, sh)
            if (sh%twoJ /= c%twoJ .or. sh%par /= c%par) error stop 'h3_build: channel of the three-nucleon file differs'
            if (abs(sh%omega - omega) > 1.0e-9_dp) error stop 'h3_build: omega of the three-nucleon file differs'
            if (sh%dlow < d) error stop 'h3_build: low space of the three-nucleon file too small'
            if (nfile == 0) lam3 = sh%lambda
            call srg3_source(fn, sh, crc, tsrc)
            if (tsrc /= 0 .and. tsrc /= c%twoT) error stop 'h3_build: isospin of the three-nucleon file differs'
            if (crc >= 0 .and. crc3 >= 0 .and. crc /= crc3) &
              error stop 'h3_build: the three-nucleon files were made with different NN potentials'
            if (crc >= 0) crc3 = crc
            if (abs(sh%lambda - lam3) > 1.0e-9_dp) error stop 'h3_build: the three-nucleon files differ in lambda'
            allocate (lab(4 * sh%d), g(sh%dlow, sh%dlow), tf(sh%dlow, sh%dlow))
            read (u) lab, g, tf
            close (u)
            ! lab: N, L, 2S, i of the sh%d states, one list after the other; the states are ordered in N, so that the
            ! first d of them are those with N <= ntot
            if (any(lab(1:d) /= ch%aN) .or. any(lab(sh%d + 1:sh%d + d) /= ch%aL) .or. &
                any(lab(2 * sh%d + 1:2 * sh%d + d) /= ch%aS) .or. any(lab(3 * sh%d + 1:3 * sh%d + d) /= ch%ai)) &
              error stop 'h3_build: states of the three-nucleon file differ'
            call srg3_check_states(fn, tf(1:d, 1:d), tm)
            h3%c(ic)%m = h3%c(ic)%m + g(1:d, 1:d) - tm - 3.0_dp * vm
            nfile = nfile + 1
            deallocate (lab, g, tf)
          end if
          ! exactly symmetric, since op_tri keeps only the upper triangles
          h3%c(ic)%m = 0.5_dp * (h3%c(ic)%m + transpose(h3%c(ic)%m))
          t3%c(ic)%m = 0.5_dp * (tm + transpose(tm))
          deallocate (tm, vm, vc)
          call a3_free_chan(ch)
        end associate
      end do
    end do
    if (nfile > 0) then
      call nn_source(fpot, lam2, crc2)
      if (lam2 <= 0.0_dp) then
        write (*, '(a,f7.4,a)') ' three-nucleon files: lambda =', lam3, ' fm^-1; the file of the NN potential does not name its own'
      else if (abs(lam2 - lam3) > 1.0e-6_dp) then
        write (*, '(a,f7.4,a,f7.4,a)') ' lambda of the three-nucleon files', lam3, ', of the NN potential', lam2, ' fm^-1'
        error stop 'h3_build: NN potential and three-nucleon files have different lambda'
      end if
      if (crc2 >= 0 .and. crc3 >= 0) then
        if (crc2 /= crc3) error stop 'h3_build: the three-nucleon files were made with another NN potential'
      else
        write (*, '(a)') ' three-nucleon files and NN potential: not both name the bare potential they were made from'
      end if
    end if
  end subroutine h3_build

  !> Quanta needed at level m from those needed at level m + 1: needn(c) is the largest N of channel c of level m + 1
  !> that is used (-1: none); a block (N, N') of level m + 1 is made from the blocks (N_p, N_p') of the parents with
  !> N_p = N - 2 n_x - l_x, so that needm(cp) is the largest N_p of a group of parent cp in the used blocks.
  subroutine op_need(tw, m, needn, needm)
    type(tower), intent(in) :: tw
    integer, intent(in) :: m, needn(:)
    integer, intent(out) :: needm(:)
    integer :: ic, nk, g
    needm = -1
    do ic = 1, tw%lev(m + 1)%nch
      associate (c => tw%lev(m + 1)%c(ic))
        do nk = c%par, min(needn(ic), c%nmax), 2
          if (chan_dimn(c, nk) == 0) cycle
          do g = 1, c%b(nk)%ngrp
            needm(c%b(nk)%gcp(g)) = max(needm(c%b(nk)%gcp(g)), nk - 2 * c%b(nk)%gn(g) - c%b(nk)%gl(g))
          end do
        end do
      end associate
    end do
  end subroutine op_need

  !> Upper triangle of the blocks (N <= N' <= need(c)) of the symmetric operator om of level m.
  subroutine op_tri(tw, m, om, need, ot)
    type(tower), intent(in) :: tw
    integer, intent(in) :: m, need(:)
    type(opset), intent(in) :: om
    type(topset), intent(out) :: ot
    integer :: ic, nb, nk
    ot%n = m
    allocate (ot%c(tw%lev(m)%nch))
    do ic = 1, tw%lev(m)%nch
      associate (c => tw%lev(m)%c(ic), t => ot%c(ic))
        t%nmx = min(need(ic), c%nmax)
        if (t%nmx < 0) cycle
        allocate (t%b(0:t%nmx, 0:t%nmx))
        ! N and N' have the parity of the channel
        do nk = c%par, t%nmx, 2
          do nb = c%par, nk, 2
            t%b(nb, nk)%m = om%c(ic)%m(c%off(nb) + 1:c%off(nb + 1), c%off(nk) + 1:c%off(nk + 1))
          end do
        end do
      end associate
    end do
  end subroutine op_tri

  !> Operator of m + 1 nucleons from the operator om of m nucleons, between the antisymmetric states of level m + 1:
  !>   on(c) = fac B^T [om(parent channel) x 1(nucleon m + 1)] B
  !> for every channel c of level m + 1 (the added nucleon keeps its state).  With fac = (m + 1)/(A - m) the sum of on
  !> over the clusters of m + 1 nucleons of a nucleus of A nucleons is the sum of om over its clusters of m nucleons.
  !> Both operators are symmetric and are kept as the upper triangles of their blocks, N <= N' <= need(c) for on; a
  !> block (N_p, N_p') of om below the diagonal is the transpose of the kept one.
  !> single = .true.: every block of on is kept in single precision (s in place of m, as topset_single of clusterop) as
  !> soon as it is computed.  A table kept in single precision (Bs) is converted to double precision by row groups of
  !> the ket block and by chunks of rows of the bra block, so that the level is not held in double precision.
  !> om: triangles of level m, with all blocks that need asks for (op_need); need(c): largest N used of channel c.
  subroutine op_lift_tri(tw, m, fac, om, need, on, single)
    type(tower), intent(in) :: tw
    integer, intent(in) :: m, need(:)
    real(dp), intent(in) :: fac
    type(topset), intent(in) :: om
    type(topset), intent(out) :: on
    logical, intent(in), optional :: single
    real(dp), allocatable :: w(:, :)
    integer :: ic, nb, nk, g, gp, cp, npb, npk
    logical :: sgl
    sgl = .false.; if (present(single)) sgl = single
    on%n = m + 1
    allocate (on%c(tw%lev(m + 1)%nch))
    do ic = 1, tw%lev(m + 1)%nch
      associate (c => tw%lev(m + 1)%c(ic), t => on%c(ic))
        t%nmx = min(need(ic), c%nmax)
        if (t%nmx < 0) cycle
        allocate (t%b(0:t%nmx, 0:t%nmx))
        ! kept block (N, N') = (nb, nk), both of the parity of the channel; size 0 where there are no such states
        do nk = c%par, t%nmx, 2
          do nb = c%par, nk, 2
            allocate (t%b(nb, nk)%m(chan_dimn(c, nb), chan_dimn(c, nk))); t%b(nb, nk)%m = 0.0_dp
            if (chan_dimn(c, nk) == 0 .or. chan_dimn(c, nb) == 0) then
              if (sgl) call blk_single(t%b(nb, nk))
              cycle
            end if
            associate (bk => c%b(nk), bb => c%b(nb))
              if (bk%ident .or. bb%ident) error stop 'op_lift_tri: level without a table'
              ! w = [om x 1] B of the ket block, in the rows of the bra block
              allocate (w(bb%nrow, bk%ncol)); w = 0.0_dp
              ! om is a scalar and an isoscalar of the first m nucleons: bra and ket rows need the same parent channel
              ! and the same state (n_x l_x j_x) of nucleon m + 1; the quanta N_p of the parents may differ
              do gp = 1, bb%ngrp
                do g = 1, bk%ngrp
                  if (bk%gcp(g) /= bb%gcp(gp) .or. bk%gn(g) /= bb%gn(gp) .or. bk%gl(g) /= bb%gl(gp) &
                      .or. bk%gj(g) /= bb%gj(gp)) cycle
                  cp = bk%gcp(g)
                  npk = nk - 2 * bk%gn(g) - bk%gl(g); npb = nb - 2 * bb%gn(gp) - bb%gl(gp)
                  if (allocated(bk%Bs)) then
                    call opblk_mm(om%c(cp), npb, npk, int(bb%gdim(gp), i8), int(bk%ncol, i8), int(bk%gdim(g), i8), &
                                  brows(bk, bk%goff(g), bk%gdim(g)), int(bk%gdim(g), i8), w(bb%goff(gp) + 1, 1), &
                                  int(bb%nrow, i8))
                  else
                    call opblk_mm(om%c(cp), npb, npk, int(bb%gdim(gp), i8), int(bk%ncol, i8), int(bk%gdim(g), i8), &
                                  bk%B(bk%goff(g) + 1, 1), int(bk%nrow, i8), w(bb%goff(gp) + 1, 1), int(bb%nrow, i8))
                  end if
                end do
              end do
              ! on(N, N') = fac B^T w with the table of the bra block
              if (allocated(bb%Bs)) then
                call bs_mm(bb, 'T', int(bk%ncol, i8), fac, w, int(bb%nrow, i8), 0.0_dp, t%b(nb, nk)%m, int(bb%ncol, i8))
              else
                call scipy_dgemm_64('T', 'N', int(bb%ncol, i8), int(bk%ncol, i8), int(bb%nrow, i8), fac, bb%B, &
                                    int(bb%nrow, i8), w, int(bb%nrow, i8), 0.0_dp, t%b(nb, nk)%m, int(bb%ncol, i8))
              end if
              deallocate (w)
            end associate
            if (sgl) call blk_single(t%b(nb, nk))
          end do
        end do
      end associate
    end do
  contains

    !> One block in single precision in place of double precision
    subroutine blk_single(d)
      type(dmat), intent(inout) :: d
      d%s = real(d%m, sp); deallocate (d%m)
    end subroutine blk_single
  end subroutine op_lift_tri

end module h3mod
