!> Dummy three-nucleon force with the interface of SPEC Sec. 5, for testing the hook of the Faddeev solver:
!>   V^(3) = cE * V_NN(12)        (strong NN potential of the pair (12) as stored in module potential).
!> It is symmetric under the exchange of nucleons 1 and 2, and V^(1) + V^(2) + V^(3) = cE * sum_pairs V_NN, so that
!> the bound state must be that of the NN potential scaled by (1 + cE) without three-nucleon force.
!> The real force replaces this file (module name tnf_mod, same two routines): the Makefile compiles the file TNF_SRC,
!> which is this one if the variable is not set.  A program built without TNF_SRC has no chiral three-nucleon force; fad3n
!> prints which force it has and a warning when this one is used.
module tnf_mod
  use kinds, only: dp
  use channels, only: nblk, bj, bs, bt, bnc, bl, iso_cmt
  use potential, only: vnn, npv, pv, wv
  implicit none
  private
  public :: tnf_init, tnf_apply

  integer :: np_s = 0, nq_s = 0, nin = 0, nout = 0, ncoup = 0   !< mesh points p, q; input, output channels; coupled channel pairs
  real(dp) :: strength = 0.0_dp   !< cE: factor on V_NN
  integer, allocatable :: ck_out(:), ck_in(:), cblk(:), cic_out(:), cic_in(:)   !< (ncoup): channels, pair block, position of l
  real(dp), allocatable :: ccoef(:, :)   !< (2, ncoup): isospin factors of the np and of the pp or nn potential

contains

  !> Takes meshes and channels with the argument list of the real force and prepares cE * V_NN(12) between the
  !> channels; the other strengths are not used.
  subroutine tnf_init(lambda_MeV, c1, c3, c4, cD, cE, np, p, wp, nq, q, wq, &
                      nch_in, l_in, s_in, j_in, t_in, lam_in, twoI_in, twoT_in, &
                      nch_out, l_out, s_out, j_out, t_out, lam_out, twoI_out, twoT_out, twoMT)
    real(dp), intent(in) :: lambda_MeV, c1, c3, c4, cD, cE
    integer, intent(in) :: np, nq, nch_in, nch_out, twoMT
    real(dp), intent(in) :: p(np), wp(np), q(nq), wq(nq)
    integer, intent(in) :: l_in(nch_in), s_in(nch_in), j_in(nch_in), t_in(nch_in), lam_in(nch_in), twoI_in(nch_in), &
                           twoT_in(nch_in)
    integer, intent(in) :: l_out(nch_out), s_out(nch_out), j_out(nch_out), t_out(nch_out), lam_out(nch_out), &
                           twoI_out(nch_out), twoT_out(nch_out)
    integer :: ko, ki, ib, ico, ici, i, pass, n, imt
    ! V_NN is known only on the mesh of the potential and is not interpolated
    if (np /= npv) error stop 'tnf_dummy: mesh differs from the mesh of the NN potential'
    if (maxval(abs(p - pv)) > 1.0e-12_dp .or. maxval(abs(wp - wv)) > 1.0e-12_dp) error stop 'tnf_dummy: mesh differs'
    np_s = np; nq_s = nq; nin = nch_in; nout = nch_out
    strength = cE
    if (allocated(ck_out)) deallocate (ck_out, ck_in, cblk, cic_out, cic_in, ccoef)
    ! pairs of coupled channels (first pass: count): V_NN(12) conserves s, j, t of the pair and lam, I of nucleon 3;
    ! l = j - 1 and j + 1 are coupled, and T is mixed by the charge dependence
    do pass = 1, 2
      n = 0
      do ko = 1, nch_out
        do ki = 1, nch_in
          if (s_in(ki) /= s_out(ko) .or. j_in(ki) /= j_out(ko) .or. t_in(ki) /= t_out(ko)) cycle
          if (lam_in(ki) /= lam_out(ko) .or. twoI_in(ki) /= twoI_out(ko)) cycle
          ! pair block that contains both l; ico, ici: position of the output and input l in it
          ib = 0; ico = 0; ici = 0
          do i = 1, nblk
            if (bj(i) /= j_out(ko) .or. bs(i) /= s_out(ko)) cycle
            if (any(bl(1:bnc(i), i) == l_out(ko)) .and. any(bl(1:bnc(i), i) == l_in(ki))) then
              ib = i
              ico = 1; if (bl(1, i) /= l_out(ko)) ico = 2
              ici = 1; if (bl(1, i) /= l_in(ki)) ici = 2
            end if
          end do
          if (ib == 0) cycle
          n = n + 1
          if (pass == 2) then
            ck_out(n) = ko; ck_in(n) = ki; cblk(n) = ib
            cic_out(n) = ico; cic_in(n) = ici
            ! <t mt 1/2 m3|T M_T> <t mt 1/2 m3|T' M_T> for the np pair (imt = 1) and the pp or nn pair (imt = 2)
            do imt = 1, 2
              ccoef(imt, n) = iso_cmt(t_out(ko), twoT_out(ko), twoMT, imt) * iso_cmt(t_in(ki), twoT_in(ki), twoMT, imt)
            end do
          end if
        end do
      end do
      if (pass == 1) then
        ncoup = n
        allocate (ck_out(n), ck_in(n), cblk(n), cic_out(n), cic_in(n), ccoef(2, n))
      end if
    end do
    ! arguments of the interface that this force does not need (named once, so that the compiler does not report them)
    if (.false.) print *, lambda_MeV, c1, c3, c4, cD, q(1), wq(1), l_in(1), lam_in(1)
  end subroutine tnf_init

  !> psi_out = V^(3) psi_in:  sum over the coupled channels of int dp' p'^2 V(p, p') psi_in(p', q) at fixed q.
  subroutine tnf_apply(psi_in, psi_out)
    real(dp), intent(in) :: psi_in(np_s, nq_s, nin)
    real(dp), intent(out) :: psi_out(np_s, nq_s, nout)
    integer :: n, iq, imt, i0, k0
    real(dp) :: u(np_s), v(np_s)
    psi_out = 0.0_dp
    !$omp parallel do private(iq, n, imt, u, v, i0, k0)
    do iq = 1, nq_s
      do n = 1, ncoup
        u = wv * pv**2 * psi_in(:, iq, ck_in(n))
        i0 = (cic_out(n) - 1) * np_s; k0 = (cic_in(n) - 1) * np_s
        do imt = 1, 2
          if (ccoef(imt, n) == 0.0_dp) cycle
          v = matmul(vnn(i0 + 1:i0 + np_s, k0 + 1:k0 + np_s, imt, cblk(n)), u)
          psi_out(:, iq, ck_out(n)) = psi_out(:, iq, ck_out(n)) + strength * ccoef(imt, n) * v
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine tnf_apply
end module tnf_mod
