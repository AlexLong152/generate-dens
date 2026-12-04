!> Transformation back of a three-nucleon wave function obtained with an SRG-evolved NN potential, truncated at the
!> two-nucleon level and applied to the pair (1,2) (eqs. (6)-(9) of the supplement of arXiv:2512.15454, here in the
!> momentum basis of the pair instead of the oscillator basis):
!>
!>   Psi'_{alpha'}(p, q) = sum_{alpha, p''} <p alpha'| U_lambda^dagger(12) |p'' alpha> Psi^lambda_alpha(p'', q).
!>
!>   srg_back WF_IN UFILE WF_OUT [NPO1 NPO2 POA POB POC [POT_BARE POT_EVOLVED]]
!>
!> WF_IN   wave-function file (SPEC Sec. 4) whose p mesh is the mesh of UFILE
!> UFILE   transformation written by srg_nn
!> WF_OUT  transformed wave function, interpolated in p (natural cubic spline) to radial_mesh(NPO1, NPO2, POA, POB,
!>         POC); default 44 12 1 5 18.  With NPO1 = 0 the mesh of WF_IN is kept.  Not renormalised after the
!>         interpolation (3e-7 here).  Of the header, the energy is copied; the expectation values are set to zero.
!> Environment variable SRG_BACK_JMAX: blocks of UFILE with j above this value are not applied (set it to the j12max
!> of the solver run if the wave function has pair partial waves beyond it; effect 1e-8 for j12max = 5, jout = 10).
!>
!> U^dagger(12) is diagonal in s, j, t and in the quantum numbers of nucleon 3; it couples l = j -+ 1 for s = 1 and,
!> for t = 1, the total isospins T = 1/2 and 3/2, because the transformation of the np pair differs from that of the
!> pp (nn) pair:  <(t 1/2) T'| U |(t 1/2) T> = sum_mt <t mt 1/2 M_T - mt | T' M_T> <t mt 1/2 M_T - mt | T M_T> U^(mt).
!> Blocks absent from UFILE are left unchanged.
!>
!> Check (with POT_BARE and POT_EVOLVED, the potential files before and after srg_nn): since h_lambda = U h_0 U^dagger
!> for the Hamiltonian h = T_12 + V_12 of the pair, <Psi'| h_0 |Psi'> = <Psi_lambda| h_lambda |Psi_lambda>; and
!> 3 <Psi_lambda| V_12^lambda |Psi_lambda> is the potential energy printed by the solver.
program srg_back
  use kinds
  use quadrature
  implicit none
  real(dp), parameter :: mnuc = 938.918_dp, hb2m = hbarc**2 / mnuc
  character(512) :: fin, fu, fout, arg, fpot0, fpots
  real(dp), allocatable :: v0all(:, :, :), vsall(:, :, :)
  real(dp) :: tl, vl, t0, v0
  integer :: jmaxu = 99
  integer :: twoMT, np, nq, nch, npu, nb, u, i, k, a, b, ib, imt, ic, jc, iq, npo, npo1 = 44, npo2 = 12
  real(dp) :: poa = 1.0_dp, pob = 5.0_dp, poc = 18.0_dp, lambda, e(4), c1, c2, nin, nout, nint
  integer, allocatable :: l(:), s(:), j(:), t(:), lam(:), twoI(:), twoT(:), hdr(:, :)
  real(dp), allocatable :: p(:), wp(:), q(:), wq(:), psi(:, :, :), out(:, :, :), pu(:), wu(:), uall(:, :, :), f(:)
  real(dp), allocatable :: po(:), wpo(:), psio(:, :, :), y2(:), blk(:, :)
  logical, allocatable :: done(:)
  integer(4), allocatable :: tab(:, :)
  integer(4) :: i4(4)

  if (command_argument_count() /= 3 .and. command_argument_count() /= 8 .and. command_argument_count() /= 10) then
    write (*, '(a)') 'usage: srg_back WF_IN UFILE WF_OUT [NPO1 NPO2 POA POB POC [POT_BARE POT_EVOLVED]]'; stop 1
  end if
  call get_environment_variable('SRG_BACK_JMAX', arg, status=k)
  if (k == 0 .and. len_trim(arg) > 0) read (arg, *) jmaxu
  call get_command_argument(1, fin); call get_command_argument(2, fu); call get_command_argument(3, fout)
  if (command_argument_count() >= 8) then
    call get_command_argument(4, arg); read (arg, *) npo1
    call get_command_argument(5, arg); read (arg, *) npo2
    call get_command_argument(6, arg); read (arg, *) poa
    call get_command_argument(7, arg); read (arg, *) pob
    call get_command_argument(8, arg); read (arg, *) poc
  end if

  open (newunit=u, file=trim(fin), access='stream', form='unformatted', status='old', action='read')
  read (u) i4; twoMT = i4(1); np = i4(2); nq = i4(3); nch = i4(4)
  read (u) e
  allocate (p(np), wp(np), q(nq), wq(nq), tab(nch, 7), psi(np, nq, nch), out(np, nq, nch), f(np))
  read (u) p, wp, q, wq
  read (u) tab
  read (u) psi
  close (u)
  allocate (l(nch), s(nch), j(nch), t(nch), lam(nch), twoI(nch), twoT(nch))
  l = tab(:, 1); s = tab(:, 2); j = tab(:, 3); t = tab(:, 4); lam = tab(:, 5); twoI = tab(:, 6); twoT = tab(:, 7)

  open (newunit=u, file=trim(fu), access='stream', form='unformatted', status='old', action='read')
  read (u) npu
  allocate (pu(npu), wu(npu))
  read (u) pu, wu, lambda
  if (npu /= np) stop 'p mesh of the wave function differs from the mesh of the U file (number of points)'
  if (maxval(abs(pu - p)) > 1.0e-9_dp .or. maxval(abs(wu - wp)) > 1.0e-9_dp) stop 'p mesh of the wave function differs from the mesh of the U file'
  read (u) nb
  allocate (hdr(7, nb), uall(2 * np, 2 * np, nb))
  uall = 0.0_dp
  do ib = 1, nb
    read (u) hdr(:, ib)
    read (u) uall(1:hdr(5, ib) * np, 1:hdr(5, ib) * np, ib)
  end do
  close (u)
  f = p * sqrt(wp)

  ! out(alpha') = sum_alpha sum_imt c(T', imt) c(T, imt) [U^(imt)]^T psi(alpha), in the representation chi = f psi
  out = 0.0_dp
  allocate (done(nch), blk(np, np))
  done = .false.
  do a = 1, nch                                        ! outgoing channel alpha'
    do b = 1, nch                                      ! incoming channel alpha
      if (s(a) /= s(b) .or. j(a) /= j(b) .or. t(a) /= t(b) .or. lam(a) /= lam(b) .or. twoI(a) /= twoI(b)) cycle
      if (twoT(a) /= twoT(b) .and. t(a) == 0) cycle
      do imt = 1, 2
        c1 = iso_c(t(a), twoT(a), imt); c2 = iso_c(t(b), twoT(b), imt)
        if (c1 * c2 == 0.0_dp) cycle
        ib = find_u(j(a), s(a), t(a), l(a), imt)
        if (ib == 0) then                               ! no transformation for this block: identity
          if (l(a) == l(b)) out(:, :, a) = out(:, :, a) + c1 * c2 * psi(:, :, b)
          cycle
        end if
        ic = chan_index(ib, l(a)); jc = chan_index(ib, l(b))
        if (ic == 0 .or. jc == 0) then
          if (l(a) == l(b)) out(:, :, a) = out(:, :, a) + c1 * c2 * psi(:, :, b)
          cycle
        end if
        ! [U^T]_{(ic, i), (jc, k)} = U_{(jc, k), (ic, i)}
        do k = 1, np
          do i = 1, np
            blk(i, k) = uall((jc - 1) * np + k, (ic - 1) * np + i, ib) * f(k) / f(i)
          end do
        end do
        do iq = 1, nq
          out(:, iq, a) = out(:, iq, a) + c1 * c2 * matmul(blk, psi(:, iq, b))
        end do
      end do
    end do
  end do

  nin = wnorm(np, p, wp, psi); nout = wnorm(np, p, wp, out)
  if (command_argument_count() >= 10) then
    call get_command_argument(9, fpot0); call get_command_argument(10, fpots)
    allocate (v0all(2 * np, 2 * np, nb), vsall(2 * np, 2 * np, nb))
    call read_pot(fpot0, v0all); call read_pot(fpots, vsall)
    call pair_energy(psi, vsall, tl, vl); call pair_energy(out, v0all, t0, v0)
    write (*, '(a)') ' pair (1,2), in MeV:                                        <T_12>          <V_12>        <T_12 + V_12>     3 <V_12>'
    write (*, '(a,4f16.8)') '   evolved wave function, evolved potential:     ', tl, vl, tl + vl, 3.0_dp * vl
    write (*, '(a,4f16.8)') '   transformed wave function, bare potential:    ', t0, v0, t0 + v0, 3.0_dp * v0
    write (*, '(a,es10.2,a)') '   difference of <T_12 + V_12>: ', (t0 + v0) - (tl + vl), ' MeV'
  end if
  write (*, '(a,a)') ' wave function: ', trim(fin)
  write (*, '(a,i0,a,i0,a,i0,a,i0,a,f8.4,a)') ' 2 M_T = ', twoMT, ', channels ', nch, ', mesh ', np, ' x ', nq, ';  lambda = ', lambda, ' fm^-1'
  write (*, '(a,2f16.12)') ' norm before and after the transformation: ', nin, nout

  if (npo1 > 0) then
    npo = npo1 + npo2
    allocate (po(npo), wpo(npo), psio(npo, nq, nch), y2(np))
    call radial_mesh(npo1, npo2, poa, pob, poc, po, wpo)
    do a = 1, nch
      do iq = 1, nq
        call spline_setup(np, p, out(:, iq, a), y2)
        do i = 1, npo
          if (po(i) > p(np)) then
            psio(i, iq, a) = 0.0_dp
          else
            psio(i, iq, a) = spline_eval(np, p, out(:, iq, a), y2, locate(np, p, po(i)), po(i))
          end if
        end do
      end do
    end do
    nint = wnorm(npo, po, wpo, psio)
    write (*, '(a,i0,a,f16.12)') ' norm on the output mesh of ', npo, ' points: ', nint
  else
    npo = np
    allocate (po(npo), wpo(npo), psio(npo, nq, nch))
    po = p; wpo = wp; psio = out
  end if

  open (newunit=u, file=trim(fout), access='stream', form='unformatted', status='replace', action='write')
  write (u) int(twoMT, 4), int(npo, 4), int(nq, 4), int(nch, 4)
  e(2:4) = 0.0_dp
  write (u) e
  write (u) po, wpo, q, wq
  write (u) tab
  write (u) psio
  close (u)
  write (*, '(a,a)') ' written: ', trim(fout)

contains

  !> <T_12> and <V_12> of a wave function on the mesh of the U file (not divided by the norm).
  subroutine pair_energy(a3, vall, tk, vp)
    real(dp), intent(in) :: a3(np, nq, nch), vall(:, :, :)
    real(dp), intent(out) :: tk, vp
    integer :: aa, bb, im, ibk, i1, i2, kq, ii, kk
    real(dp) :: ca, cb, acc
    real(dp), allocatable :: vb(:, :), tmp(:)
    allocate (vb(np, np), tmp(np))
    tk = 0.0_dp; vp = 0.0_dp
    do aa = 1, nch
      do kq = 1, nq
        do ii = 1, np
          tk = tk + hb2m * p(ii)**2 * wp(ii) * p(ii)**2 * wq(kq) * q(kq)**2 * a3(ii, kq, aa)**2
        end do
      end do
      do bb = 1, nch
        if (s(aa) /= s(bb) .or. j(aa) /= j(bb) .or. t(aa) /= t(bb) .or. lam(aa) /= lam(bb) .or. twoI(aa) /= twoI(bb)) cycle
        do im = 1, 2
          ca = iso_c(t(aa), twoT(aa), im); cb = iso_c(t(bb), twoT(bb), im)
          if (ca * cb == 0.0_dp) cycle
          ibk = find_u(j(aa), s(aa), t(aa), l(aa), im)
          if (ibk == 0) cycle
          i1 = chan_index(ibk, l(aa)); i2 = chan_index(ibk, l(bb))
          if (i1 == 0 .or. i2 == 0) cycle
          do kk = 1, np
            do ii = 1, np
              vb(ii, kk) = wp(ii) * p(ii)**2 * vall((i1 - 1) * np + ii, (i2 - 1) * np + kk, ibk) * wp(kk) * p(kk)**2
            end do
          end do
          acc = 0.0_dp
          do kq = 1, nq
            tmp = matmul(vb, a3(:, kq, bb))
            acc = acc + wq(kq) * q(kq)**2 * dot_product(a3(:, kq, aa), tmp)
          end do
          vp = vp + ca * cb * acc
        end do
      end do
    end do
  end subroutine pair_energy

  !> Blocks of a potential file in the order of the blocks of the U file.
  subroutine read_pot(fname, vall)
    character(*), intent(in) :: fname
    real(dp), intent(out) :: vall(:, :, :)
    integer :: uu, npf, nbf, kk, h7(7), nn, ibk
    real(dp), allocatable :: pf(:), tmp(:, :)
    vall = 0.0_dp
    open (newunit=uu, file=trim(fname), access='stream', form='unformatted', status='old', action='read')
    read (uu) npf
    allocate (pf(npf)); read (uu) pf
    if (npf /= np .or. maxval(abs(pf - p)) > 1.0e-9_dp) stop 'mesh of the potential file differs from that of the U file'
    read (uu) nbf
    do kk = 1, nbf
      read (uu) h7
      nn = h7(5) * npf
      allocate (tmp(nn, nn)); read (uu) tmp
      do ibk = 1, nb
        if (all(hdr(:, ibk) == h7)) vall(1:nn, 1:nn, ibk) = tmp
      end do
      deallocate (tmp)
    end do
    close (uu)
  end subroutine read_pot

  real(dp) function wnorm(n, x, w, a3) result(r)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n), w(n), a3(n, nq, nch)
    integer :: ii, kk, cc
    r = 0.0_dp
    do cc = 1, nch
      do kk = 1, nq
        do ii = 1, n
          r = r + w(ii) * x(ii)**2 * wq(kk) * q(kk)**2 * a3(ii, kk, cc)**2
        end do
      end do
    end do
  end function wnorm

  !> <t mt 1/2 (M_T - mt) | T M_T> for imt = 1 (np pair, mt = 0) and imt = 2 (mt = 2 M_T: pp in 3He, nn in 3H);
  !> the values of iso_cmt of ../faddeev/src/channels.f90.
  real(dp) function iso_c(tt, twoTT, imt_) result(c)
    integer, intent(in) :: tt, twoTT, imt_
    real(dp) :: sg
    sg = real(twoMT, dp)                                ! +1 for 3He, -1 for 3H
    c = 0.0_dp
    if (tt == 0) then
      if (imt_ == 1 .and. twoTT == 1) c = 1.0_dp
    else if (imt_ == 1) then
      if (twoTT == 1) c = -sg * sqrt(1.0_dp / 3.0_dp)
      if (twoTT == 3) c = sqrt(2.0_dp / 3.0_dp)
    else
      if (twoTT == 1) c = sg * sqrt(2.0_dp / 3.0_dp)
      if (twoTT == 3) c = sqrt(1.0_dp / 3.0_dp)
    end if
  end function iso_c

  !> Block of the U file for (j, s, t) and the pair projection imt (mt = 0 or mt = 2 M_T).
  integer function find_u(jj, ss, tt, ll, imt_) result(ibf)
    integer, intent(in) :: jj, ss, tt, ll, imt_
    integer :: kk, mt
    ibf = 0
    mt = 0
    if (imt_ == 2) mt = twoMT
    if (jj > jmaxu) return
    do kk = 1, nb
      if (hdr(1, kk) == jj .and. hdr(2, kk) == ss .and. hdr(3, kk) == tt .and. hdr(4, kk) == mt) then
        ! (j, s, t, mt) is unique in the file (the uncoupled and the coupled triplet of one j differ in t); the test
        ! of l is a safeguard
        if (chan_index(kk, ll) > 0) then
          ibf = kk; return
        end if
      end if
    end do
  end function find_u

  integer function chan_index(ibk, ll) result(icx)
    integer, intent(in) :: ibk, ll
    icx = 0
    if (hdr(6, ibk) == ll) icx = 1
    if (hdr(5, ibk) == 2 .and. hdr(7, ibk) == ll) icx = 2
  end function chan_index
end program srg_back
