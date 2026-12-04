!> Comparison of two three-nucleon wave-function files (SPEC Sec. 4) on the same meshes and channels:
!>
!>   wf_compare A.wf B.wf
!>
!> Prints the norms, the overlap <A|B>, the squared norm of A - B, the kinetic energies, the probabilities of the
!> pair partial waves, and the momentum distributions of the pair, n_p(p) = sum_alpha int dq q^2 Psi_alpha(p, q)^2, and
!> of nucleon 3, n_q(q) = sum_alpha int dp p^2 Psi_alpha(p, q)^2.
program wf_compare
  use kinds
  implicit none
  real(dp), parameter :: mnuc = 938.918_dp, hb2m = hbarc**2 / mnuc
  character(512) :: fa, fb
  integer :: np, nq, nch, twoMT, a, i, k, npb, nqb, nchb, twoMTb
  real(dp) :: ea(4), eb(4), na, nb_, ov, nd, ta, tb, x, pa5, pb5
  real(dp), allocatable :: p(:), wp(:), q(:), wq(:), pb(:), wpb(:), qb(:), wqb(:), A3(:, :, :), B3(:, :, :), npa(:), npbv(:), nqa(:), nqbv(:)
  integer(4), allocatable :: tab(:, :), tabb(:, :)
  real(dp) :: prob(2, 0:1, 0:8)
  call get_command_argument(1, fa); call get_command_argument(2, fb)
  call rd(fa, twoMT, np, nq, nch, ea, p, wp, q, wq, tab, A3)
  call rd(fb, twoMTb, npb, nqb, nchb, eb, pb, wpb, qb, wqb, tabb, B3)
  if (np /= npb .or. nq /= nqb .or. nch /= nchb .or. twoMT /= twoMTb) stop 'files differ in mesh sizes, channels or M_T'
  if (maxval(abs(p - pb)) > 1e-9_dp .or. maxval(abs(q - qb)) > 1e-9_dp .or. any(tab /= tabb)) stop 'files differ in meshes or channel tables'
  allocate (npa(np), npbv(np), nqa(nq), nqbv(nq))
  na = 0; nb_ = 0; ov = 0; nd = 0; ta = 0; tb = 0; npa = 0; npbv = 0; nqa = 0; nqbv = 0; prob = 0
  do a = 1, nch
    do k = 1, nq
      do i = 1, np
        x = wp(i) * p(i)**2 * wq(k) * q(k)**2
        na = na + x * A3(i, k, a)**2; nb_ = nb_ + x * B3(i, k, a)**2; ov = ov + x * A3(i, k, a) * B3(i, k, a)
        nd = nd + x * (A3(i, k, a) - B3(i, k, a))**2
        ta = ta + x * A3(i, k, a)**2 * hb2m * (p(i)**2 + 0.75_dp * q(k)**2)
        tb = tb + x * B3(i, k, a)**2 * hb2m * (p(i)**2 + 0.75_dp * q(k)**2)
        npa(i) = npa(i) + wq(k) * q(k)**2 * A3(i, k, a)**2; npbv(i) = npbv(i) + wq(k) * q(k)**2 * B3(i, k, a)**2
        nqa(k) = nqa(k) + wp(i) * p(i)**2 * A3(i, k, a)**2; nqbv(k) = nqbv(k) + wp(i) * p(i)**2 * B3(i, k, a)**2
        if (tab(a, 1) <= 8) then
          prob(1, tab(a, 2), tab(a, 1)) = prob(1, tab(a, 2), tab(a, 1)) + x * A3(i, k, a)**2
          prob(2, tab(a, 2), tab(a, 1)) = prob(2, tab(a, 2), tab(a, 1)) + x * B3(i, k, a)**2
        end if
      end do
    end do
  end do
  write (*, '(a,a)') ' A: ', trim(fa)
  write (*, '(a,a)') ' B: ', trim(fb)
  write (*, '(a,2f13.6,a)') ' energies stored in the files (A, B): ', ea(1), eb(1), ' MeV'
  write (*, '(a,2f14.10)') ' norms (A, B):                 ', na, nb_
  write (*, '(a,f14.10,a,f14.10)') ' overlap <A|B>:                ', ov, '   normalised: ', ov / sqrt(na * nb_)
  write (*, '(a,es12.4,a,es12.4)') ' squared norm of A - B:        ', nd, '   1 - (normalised overlap)^2: ', 1.0_dp - ov**2 / (na * nb_)
  write (*, '(a,2f12.5,a)') ' kinetic energy (A, B):        ', ta, tb, ' MeV'
  write (*, '(a)') ' probabilities of the pair partial waves (%), l = 0 ... 4, A then B'
  write (*, '(a,5f10.5,3x,5f10.5)') '   s = 0: ', 100 * prob(1, 0, 0:4), 100 * prob(2, 0, 0:4)
  write (*, '(a,5f10.5,3x,5f10.5)') '   s = 1: ', 100 * prob(1, 1, 0:4), 100 * prob(2, 1, 0:4)
  pa5 = 0; pb5 = 0
  write (*, '(a)') ' pair momentum distribution n_p (fm^3):     p (fm^-1)        A              B            B/A'
  do i = 1, np, max(1, np / 28)
    write (*, '(40x,f10.4,2es15.6,f12.6)') p(i), npa(i), npbv(i), npbv(i) / max(npa(i), 1e-300_dp)
  end do
  write (*, '(a)') ' momentum distribution of nucleon 3 n_q (fm^3): q (fm^-1)    A              B            B/A'
  do k = 1, nq, max(1, nq / 28)
    write (*, '(40x,f10.4,2es15.6,f12.6)') q(k), nqa(k), nqbv(k), nqbv(k) / max(nqa(k), 1e-300_dp)
  end do
contains
  subroutine rd(fn, mt, n1, n2, nc, e, x1, w1, x2, w2, tb_, psi)
    character(*), intent(in) :: fn
    integer, intent(out) :: mt, n1, n2, nc
    real(dp), intent(out) :: e(4)
    real(dp), allocatable, intent(out) :: x1(:), w1(:), x2(:), w2(:), psi(:, :, :)
    integer(4), allocatable, intent(out) :: tb_(:, :)
    integer(4) :: i4(4)
    integer :: u
    open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read')
    read (u) i4; mt = i4(1); n1 = i4(2); n2 = i4(3); nc = i4(4)
    read (u) e
    allocate (x1(n1), w1(n1), x2(n2), w2(n2), tb_(nc, 7), psi(n1, n2, nc))
    read (u) x1, w1, x2, w2
    read (u) tb_
    read (u) psi
    close (u)
  end subroutine rd
end program wf_compare
