!> Three-nucleon cluster operator of the Hamiltonian of A nucleons, for every channel of level 3 of the tower:
!>
!>   H_A = sum over triples of  h3,    h3 = alpha T3 + beta [V_NN(3) + V_C(3)] + V_3N,
!>   alpha = 3 / (A (A - 2)),  beta = 1 / (A - 2)      (A = 3: alpha = beta = 1),
!>
!> T3: kinetic energy of three nucleons; V_NN(3), V_C(3): sums of the three pair forces; V_3N = H3(lambda) - T3 -
!> V_NN(3)(lambda) from a file of a3_srg_t where one exists for the channel (induced plus evolved
!> three-nucleon force), otherwise 0.  Four-nucleon and higher induced forces are not included.
module h3mod
  use kinds, only: int32, dp, i8
  use pairme, only: pairop, pair_kinetic, pair_oscillator, pair_coulomb, pair_from_file
  use a3basis, only: a3set, a3_build, chan, a3_chan, a3_pair_matrix, a3_free_chan
  use jtower, only: tower, chan_dimn, sp, brows, bs_mm
  use fastla, only: scipy_dgemm_64
  use clusterop, only: dmat, opset, topset, opblk_mm
  implicit none
  private
  public :: h3_build, op_lift, op_need, op_tri, op_lift_tri
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
contains

  !> PREFIX_J<2J><p|m>.bin
  function srg_name(prefix, twoJ, par) result(fn)
    character(*), intent(in) :: prefix
    integer, intent(in) :: twoJ, par
    character(500) :: fn
    write (fn, '(a,a,i0,a,a)') trim(prefix), '_J', twoJ, 'pm'(par + 1:par + 1), '.bin'
  end function srg_name

  !> fpot: charge-averaged NN potential (evolved, if srg files are used); wcoul: weight of alpha/r in the isospin-1
  !> pairs (1/3 for T = 0; 0: none); pre(1), pre(2): prefixes of the three-nucleon files for T3 = 1/2, 3/2 ('none').
  !> h3: cluster operator; t3: kinetic energy T3.  nfile: channels with a file.
  !> fpot = 'oscillator', 'oscillator:C' or 'oscillator:C:V0' (C > 0, default 1; V0 in MeV, default 0): no file; the
  !> pair force is C hbar omega rho^2 / A - V0 (pairme), for which the nucleus has the energy
  !> (N_0 + 3 (A - 1) / 2) hbar omega sqrt(C) - V0 A (A - 1) / 2, exactly in every model space for C = 1.  This tests
  !> the solver without any input file (the Lanczos iteration finds a bound state: V0 large enough for E < 0).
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
    real(dp) :: alpha, beta, rhd(4), cosc, v0
    character(80) :: word
    real(dp), allocatable :: tm(:, :), vm(:, :), vc(:, :), g(:, :)
    integer(int32) :: hd(6)
    integer(int32), allocatable :: lab(:)
    integer :: ic, twoT, d, u, ntot, i
    logical :: ex
    character(500) :: fn
    ntot = tw%ntot
    alpha = 3.0_dp / (ma * (ma - 2.0_dp)); beta = 1.0_dp / (ma - 2.0_dp)
    call pair_kinetic(omega, ntot, opt)
    if (fpot(1:min(10, len(fpot))) == 'oscillator') then
      word = '1 0 0'
      if (len_trim(fpot) > 11) word = trim(fpot(12:))//' 0'
      do i = 1, len(word)
        if (word(i:i) == ':') word(i:i) = ' '
      end do
      read (word, *) cosc, v0
      call pair_oscillator(omega, ntot, cosc / ma, v0, opv)
    else
      call pair_from_file(trim(fpot), mesh, omega, ntot, [0.0_dp, 1.0_dp, 0.0_dp], opv)
    end if
    if (wcoul /= 0.0_dp) call pair_coulomb(omega, ntot, wcoul, opc)
    h3%n = 3; t3%n = 3; nfile = 0
    allocate (h3%c(tw%lev(3)%nch), t3%c(tw%lev(3)%nch))
    do twoT = 1, tw%lev(3)%tmax2, 2
      call a3_build(set, ntot, ntot, twoT, .false.)
      do ic = 1, tw%lev(3)%nch
        associate (c => tw%lev(3)%c(ic))
          if (c%twoT /= twoT) cycle
          call a3_chan(set, c%twoJ, c%par, c%nmax, ch)
          d = ch%d
          if (d /= c%d) error stop 'h3_build: dimension of the channel differs from the tower'
          allocate (tm(d, d), vm(d, d), vc(d, d), h3%c(ic)%m(d, d), t3%c(ic)%m(d, d))
          call a3_pair_matrix(ch, opt, tm); call a3_pair_matrix(ch, opv, vm)
          vc = 0.0_dp
          if (wcoul /= 0.0_dp) call a3_pair_matrix(ch, opc, vc)
          h3%c(ic)%m = alpha * tm + 3.0_dp * beta * (vm + vc)
          fn = srg_name(pre((twoT + 1) / 2), c%twoJ, c%par)
          inquire (file=trim(fn), exist=ex)
          if (ex .and. trim(pre((twoT + 1) / 2)) /= 'none') then
            open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read')
            read (u) hd, rhd
            if (hd(1) /= c%twoJ .or. hd(2) /= c%par) error stop 'h3_build: channel of the three-nucleon file differs'
            if (abs(rhd(1) - omega) > 1.0e-9_dp) error stop 'h3_build: omega of the three-nucleon file differs'
            if (hd(6) < d) error stop 'h3_build: low space of the three-nucleon file too small'
            allocate (lab(4 * hd(5)), g(hd(6), hd(6)))
            read (u) lab, g
            close (u)
            if (any(lab(1:d) /= ch%aN) .or. any(lab(hd(5) + 1:hd(5) + d) /= ch%aL) .or. &
                any(lab(2 * hd(5) + 1:2 * hd(5) + d) /= ch%aS) .or. any(lab(3 * hd(5) + 1:3 * hd(5) + d) /= ch%ai)) &
              error stop 'h3_build: states of the three-nucleon file differ'
            h3%c(ic)%m = h3%c(ic)%m + g(1:d, 1:d) - tm - 3.0_dp * vm
            nfile = nfile + 1
            deallocate (lab, g)
          end if
          h3%c(ic)%m = 0.5_dp * (h3%c(ic)%m + transpose(h3%c(ic)%m))
          t3%c(ic)%m = 0.5_dp * (tm + transpose(tm))
          deallocate (tm, vm, vc)
          call a3_free_chan(ch)
        end associate
      end do
    end do
  end subroutine h3_build

  !> Operator of m + 1 nucleons from the operator om of m nucleons, between the antisymmetric states of level m + 1:
  !>   on(c) = fac B^T [om(parent channel) x 1(nucleon m + 1)] B
  !> for every channel c of level m + 1 and all pairs of its quanta (the nucleon keeps its state).  With
  !> fac = (m + 1)/(A - m) the sum of on over the clusters of m + 1 nucleons of a nucleus of A nucleons is the sum of
  !> om over its clusters of m nucleons.
  subroutine op_lift(tw, m, fac, om, on)
    type(tower), intent(in) :: tw
    integer, intent(in) :: m
    real(dp), intent(in) :: fac
    type(opset), intent(in) :: om
    type(opset), intent(out) :: on
    real(dp), allocatable :: w(:, :)
    integer :: ic, nb, nk, g, gp, cp, npb, npk
    on%n = m + 1
    allocate (on%c(tw%lev(m + 1)%nch))
    do ic = 1, tw%lev(m + 1)%nch
      associate (c => tw%lev(m + 1)%c(ic))
        allocate (on%c(ic)%m(c%d, c%d)); on%c(ic)%m = 0.0_dp
        do nk = c%par, c%nmax, 2
          if (chan_dimn(c, nk) == 0) cycle
          do nb = c%par, c%nmax, 2
            if (chan_dimn(c, nb) == 0) cycle
            associate (bk => c%b(nk), bb => c%b(nb))
              if (bk%ident .or. bb%ident) error stop 'op_lift: level without a table'
              ! w = [om x 1] B of the ket block, in the rows of the bra block
              allocate (w(bb%nrow, bk%ncol)); w = 0.0_dp
              do gp = 1, bb%ngrp
                do g = 1, bk%ngrp
                  if (bk%gcp(g) /= bb%gcp(gp) .or. bk%gn(g) /= bb%gn(gp) .or. bk%gl(g) /= bb%gl(gp) &
                      .or. bk%gj(g) /= bb%gj(gp)) cycle
                  cp = bk%gcp(g)
                  npk = nk - 2 * bk%gn(g) - bk%gl(g); npb = nb - 2 * bb%gn(gp) - bb%gl(gp)
                  associate (pc => tw%lev(m)%c(cp))
                    call scipy_dgemm_64('N', 'N', int(bb%gdim(gp), i8), int(bk%ncol, i8), int(bk%gdim(g), i8), 1.0_dp, &
                                        om%c(cp)%m(pc%off(npb) + 1, pc%off(npk) + 1), int(pc%d, i8), &
                                        bk%B(bk%goff(g) + 1, 1), int(bk%nrow, i8), 0.0_dp, w(bb%goff(gp) + 1, 1), &
                                        int(bb%nrow, i8))
                  end associate
                end do
              end do
              call scipy_dgemm_64('T', 'N', int(bb%ncol, i8), int(bk%ncol, i8), int(bb%nrow, i8), fac, bb%B, &
                                  int(bb%nrow, i8), w, int(bb%nrow, i8), 0.0_dp, on%c(ic)%m(c%off(nb) + 1, c%off(nk) + 1), &
                                  int(c%d, i8))
              deallocate (w)
            end associate
          end do
        end do
      end associate
    end do
  end subroutine op_lift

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
        do nk = c%par, t%nmx, 2
          do nb = c%par, nk, 2
            t%b(nb, nk)%m = om%c(ic)%m(c%off(nb) + 1:c%off(nb + 1), c%off(nk) + 1:c%off(nk + 1))
          end do
        end do
      end associate
    end do
  end subroutine op_tri

  !> op_lift between upper triangles of blocks: on = fac B^T [om x 1] B for the blocks N <= N' <= need(c) of every
  !> channel c of level m + 1.  A block (N_p, N_p') of om below the diagonal is the transpose of the kept one.  Half
  !> the work of op_lift, and only the blocks that are used.  single = .true.: every block of on is kept in single
  !> precision (s in place of m, as topset_single of clusterop) as soon as it is computed.  A table kept in single
  !> precision (Bs) is converted to double precision by row groups of the ket block and by chunks of rows of the bra
  !> block, so that the level is not held in double precision.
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
