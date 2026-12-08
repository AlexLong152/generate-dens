!> Three-nucleon cluster operator of the Hamiltonian of A nucleons, for every channel of level 3 of the tower:
!>
!>   H_A = sum over triples of  h3,    h3 = alpha T3 + beta [V_NN(3) + V_C(3)] + V_3N,
!>   alpha = 3 / (A (A - 2)),  beta = 1 / (A - 2)      (A = 3: alpha = beta = 1),
!>
!> T3: kinetic energy of three nucleons; V_NN(3), V_C(3): sums of the three pair forces; V_3N = H3(lambda) - T3 -
!> V_NN(3)(lambda) from a file of a3_srg_t where one exists for the channel (induced plus evolved
!> three-nucleon force), otherwise 0.  Four-nucleon and higher induced forces are not included.
module h3mod
  use kinds, only: int32, dp
  use pairme, only: pairop, pair_kinetic, pair_oscillator, pair_coulomb, pair_from_file
  use a3basis, only: a3set, a3_build, chan, a3_chan, a3_pair_matrix, a3_free_chan
  use jtower, only: tower
  use clusterop, only: opset
  implicit none
  private
  public :: h3_build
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
end module h3mod
