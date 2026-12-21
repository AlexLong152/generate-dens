!> Moments of the density at momentum transfer q (rhoq_moments and rhoq_write of rhoq.f90), written to
!> the file one outgoing channel after the other, so that only the blocks of one outgoing channel are in memory.
!> Formulae and file layout: rhoq.f90.  The numbers are the same; the blocks are in another order
!> (by outgoing channel; rho3_export reads them in any order).
module rhoq_stream
  use kinds, only: int32, dp, i8, pi
  use ho_lib, only: tri, cgc, sixj, ninej, phase
  use jtower, only: tower
  use phiamp, only: phiset
  use rhoq, only: radpoly
  use sysutil, only: part_name, rename_file
  implicit none
  private
  public :: rhoq_to_file, natvec

  !> Natural states of one channel of rho_3 (columns of v, in the basis of the tower) and the number of the channel
  !> in the files of the natural states (0: channel not written).
  type natvec
    real(dp), allocatable :: v(:, :)   !< (d of the channel, number of states)
    integer :: newidx = 0
  end type natvec

  !> One block of the outgoing channel in work: incoming channel ca, ranks K, L, kk = k, its = 2 T_s, np moments
  type blk3
    integer :: ca = 0, K = 0, L = 0, kk = 0, its = 0, np = 0
    real(dp), allocatable :: c(:, :, :)   !< (states of the outgoing channel, states of ca, 0:np-1)
  end type blk3
contains

  !> Moments of the density of the active nucleons of ps = Phi_n, in a nucleus (J, parity, T, MT), written to the file
  !> fn.  tw: tower; b: oscillator length (fm); lmaxq: largest multipole; omega, e0: oscillator energy and energy of
  !> the nucleus (MeV), for the header only; nbw: number of blocks written.  ffq(:): momentum transfers (fm^-1) at
  !> which the scalar form factor <exp(i q.(R_a - R))> is returned in ff(:) (from the traces of the blocks K = L = k =
  !> 0, as rhoq_ff).  gbmax: largest memory of the blocks of one outgoing channel, in GB;  gbfile: size of the moments
  !> written, in GB.
  !> nat (optional, one per channel): the moments are formed and written between the natural states v of every channel
  !> (layout of OUT_rho3q.bin of rho3_export, INTERFACE.md): the sectors of Phi are first projected,
  !> v^T Phi(a | s), so the blocks have the dimensions of the natural states.  Exact: rho(q) lies in the space of the
  !> natural states of q = 0 (rho3_export), C(i', i) = v_i'^T C v_i is the same number.
  subroutine rhoq_to_file(fn, tw, twoJ, par, twoT, twoMT, ps, b, lmaxq, omega, e0, ffq, ff, gbmax, gbfile, nbw, nat)
    character(*), intent(in) :: fn
    type(tower), intent(in) :: tw
    integer, intent(in) :: twoJ, par, twoT, twoMT, lmaxq
    type(phiset), intent(in) :: ps
    real(dp), intent(in) :: b, omega, e0, ffq(:)
    real(dp), intent(out) :: ff(:), gbmax, gbfile
    integer, intent(out) :: nbw
    type(natvec), intent(in), optional :: nat(:)
    integer, allocatable :: npx(:, :, :, :, :, :), lidx(:, :, :, :, :), g0(:), g1(:), grp(:), gptr(:, :), gsec(:), s1l(:)
    type(blk3), allocatable :: bl(:)
    real(dp), allocatable :: pr(:, :), trp(:)
    real(dp) :: d(0:64), ry, c1, c2, f, scale, s, y, x
    integer :: na, ms, nch, kmax, ntsmax, cap, ca, K, L, kk, its, np, i0, i1, s1, s2, ng, ig, nl, il, js, ib, nbl, ip, u, iq
    integer :: nrp, lrp, twoGp, twoJap, ob, nr, lr, twoG, twoJa, ok, twoJs, i
    integer(i8) :: nel, nelcap
    integer, allocatable :: dimc(:)
    type sec
      real(dp), allocatable :: m(:, :)
    end type sec
    type(sec), allocatable :: am(:)
    integer :: nused, ks
    logical :: isnat
    na = ps%n; ms = tw%amax - na; nch = tw%lev(na)%nch
    scale = b * sqrt(real(tw%amax - na, dp) / (real(na, dp) * tw%amax))
    ! amplitudes of the sectors: as they are, or projected on the natural states of their channel
    isnat = present(nat)
    allocate (dimc(tw%lev(na)%nch), am(ps%ns))
    do ca = 1, tw%lev(na)%nch
      dimc(ca) = tw%lev(na)%c(ca)%d
      if (isnat) dimc(ca) = size(nat(ca)%v, 2)
    end do
    ! The projected sectors of one channel with the same spectator state (cs, N_s, n_r, l_r, G) and different N_a
    ! are added into the first of them (the natural states mix N_a); the others are left empty and skipped.
    do ks = 1, ps%ns
      if (isnat) then
        ca = ps%lab(6, ks); ob = tw%lev(na)%c(ca)%off(ps%lab(7, ks))
        ! v^T Phi with the rows of v that belong to the quanta N_a of the sector
        am(ks)%m = matmul(transpose(nat(ca)%v(ob + 1:ob + size(ps%s(ks)%m, 1), :)), ps%s(ks)%m)
        i = ks - 1
        do while (i >= 1)
          if (any(ps%lab(1:2, i) /= ps%lab(1:2, ks))) exit
          if (all(ps%lab(3:6, i) == ps%lab(3:6, ks)) .and. size(am(i)%m, 1) > 0) then
            am(i)%m = am(i)%m + am(ks)%m
            deallocate (am(ks)%m); allocate (am(ks)%m(0, size(ps%s(ks)%m, 2)))
            exit
          end if
          i = i - 1
        end do
      else
        am(ks)%m = ps%s(ks)%m
      end if
    end do
    ! limits of the labels: K <= J_a' + J_a <= kmax, 2 T_s <= ntsmax
    kmax = 0
    do ca = 1, nch
      kmax = max(kmax, tw%lev(na)%c(ca)%twoJ)
    end do
    ntsmax = 0
    do ca = 1, tw%lev(ms)%nch
      ntsmax = max(ntsmax, tw%lev(ms)%c(ca)%twoT)
    end do
    ! ---- groups of sectors with the same spectator state (cs, N_s); inside a group the sectors of each channel ca
    allocate (g0(ps%ns), g1(ps%ns), grp(ps%ns))
    ng = 0; i0 = 1
    do while (i0 <= ps%ns)
      i1 = i0
      do while (i1 < ps%ns)
        if (any(ps%lab(1:2, i1 + 1) /= ps%lab(1:2, i0))) exit
        i1 = i1 + 1
      end do
      ng = ng + 1
      g0(i0:i1) = i0; g1(i0:i1) = i1; grp(i0:i1) = ng
      i0 = i1 + 1
    end do
    allocate (gptr(nch + 1, ng), gsec(ps%ns))
    ! sectors of channel ca in group ig: gsec(gptr(ca, ig) + 1 .. gptr(ca + 1, ig))
    gptr = 0
    do s1 = 1, ps%ns
      gptr(ps%lab(6, s1) + 1, grp(s1)) = gptr(ps%lab(6, s1) + 1, grp(s1)) + 1
    end do
    i0 = 0
    do ig = 1, ng
      gptr(1, ig) = i0
      do ca = 1, nch
        gptr(ca + 1, ig) = gptr(ca, ig) + gptr(ca + 1, ig)
      end do
      i0 = gptr(nch + 1, ig)
    end do
    block
      integer, allocatable :: fill(:, :)
      allocate (fill(nch, ng)); fill = 0
      do s1 = 1, ps%ns
        ca = ps%lab(6, s1); ig = grp(s1)
        fill(ca, ig) = fill(ca, ig) + 1
        gsec(gptr(ca, ig) + fill(ca, ig)) = s1
      end do
    end block
    ! ---- pass 1: number of moments of every block allowed by the triangle rules
    allocate (npx(nch, nch, 0:kmax, 0:lmaxq, 0:twoJ, 0:ntsmax)); npx = 0
    i0 = 1
    do while (i0 <= ps%ns)
      i1 = g1(i0)
      its = tw%lev(ms)%c(ps%lab(1, i0))%twoT
      do s1 = i0, i1
        nrp = ps%lab(3, s1); lrp = ps%lab(4, s1); twoGp = ps%lab(5, s1); cap = ps%lab(6, s1)
        twoJap = tw%lev(na)%c(cap)%twoJ
        do s2 = i0, i1
          nr = ps%lab(3, s2); lr = ps%lab(4, s2); twoG = ps%lab(5, s2); ca = ps%lab(6, s2)
          twoJa = tw%lev(na)%c(ca)%twoJ
          ! selection rules and number of moments as in rhoq_moments
          do L = abs(lrp - lr), min(lrp + lr, lmaxq), 2
            do kk = 0, twoJ
              if (.not. tri(twoGp, twoG, 2 * kk)) cycle
              do K = abs(twoJap - twoJa) / 2, (twoJap + twoJa) / 2
                if (.not. tri(2 * K, 2 * L, 2 * kk)) cycle
                npx(cap, ca, K, L, kk, its) = max(npx(cap, ca, K, L, kk, its), (lrp + lr - L) / 2 + nrp + nr + 1)
              end do
            end do
          end do
        end do
      end do
      i0 = i1 + 1
    end do
    ! ---- file; the last word of the header, the number of blocks, is written at the end
    ! the number of blocks is known at the end only: the file has its final name when it is complete
    open (newunit=u, file=part_name(fn), access='stream', form='unformatted', status='replace', action='write')
    if (isnat) then
      ! channels in the order of the files of the natural states (newidx), each with its number of states
      nused = count(nat%newidx > 0)
      write (u) int([27184, 1, tw%amax, na, twoJ, par, twoT, twoMT, tw%ntot, nused, 0], int32)
      write (u) omega, b, scale, e0
      do ks = 1, nused
        do ca = 1, nch
          if (nat(ca)%newidx == ks) write (u) int([tw%lev(na)%c(ca)%twoJ, tw%lev(na)%c(ca)%par, tw%lev(na)%c(ca)%twoT, &
                                                   dimc(ca)], int32)
        end do
      end do
    else
      write (u) int([27183, 1, tw%amax, na, twoJ, par, twoT, twoMT, tw%ntot, nch, 0], int32)
      write (u) omega, b, scale, e0
      do ca = 1, nch
        write (u) int([tw%lev(na)%c(ca)%twoJ, tw%lev(na)%c(ca)%par, tw%lev(na)%c(ca)%twoT, tw%lev(na)%c(ca)%d], int32)
      end do
    end if
    allocate (lidx(nch, 0:kmax, 0:lmaxq, 0:twoJ, 0:ntsmax), s1l(ps%ns), trp(0:tw%ntot + 2))
    trp = 0.0_dp; nbw = 0; nel = 0; gbmax = 0.0_dp
    ! ---- pass 2, one outgoing channel after the other
    do cap = 1, nch
      twoJap = tw%lev(na)%c(cap)%twoJ
      if (dimc(cap) == 0) cycle
      ! lidx: number of the block (ca, K, L, k, T_s) of this outgoing channel in bl
      lidx = 0; nbl = 0; nelcap = 0
      do ca = 1, nch
        do K = 0, kmax
          do L = 0, lmaxq
            do kk = 0, twoJ
              do its = 0, ntsmax
                if (npx(cap, ca, K, L, kk, its) > 0) then
                  nbl = nbl + 1; lidx(ca, K, L, kk, its) = nbl
                end if
              end do
            end do
          end do
        end do
      end do
      if (nbl == 0) cycle
      allocate (bl(nbl))
      do ca = 1, nch
        do K = 0, kmax
          do L = 0, lmaxq
            do kk = 0, twoJ
              do its = 0, ntsmax
                ib = lidx(ca, K, L, kk, its)
                if (ib == 0) cycle
                bl(ib)%ca = ca; bl(ib)%K = K; bl(ib)%L = L
                bl(ib)%kk = kk; bl(ib)%its = its; bl(ib)%np = npx(cap, ca, K, L, kk, its)
                allocate (bl(ib)%c(dimc(cap), dimc(ca), 0:bl(ib)%np - 1))
                nelcap = nelcap + size(bl(ib)%c, kind=i8)
              end do
            end do
          end do
        end do
      end do
      gbmax = max(gbmax, nelcap * 8.0e-9_dp)
      !$omp parallel do schedule(static)
      do ib = 1, nbl
        bl(ib)%c = 0.0_dp
      end do
      !$omp end parallel do
      nl = 0
      do s1 = 1, ps%ns
        if (ps%lab(6, s1) == cap) then
          nl = nl + 1; s1l(nl) = s1
        end if
      end do
      ! blocks with different ca are different arrays: parallel over ca
      !$omp parallel do schedule(dynamic, 1) private(ca, il, s1, ig, js, s2, twoJs, its, nrp, lrp, twoGp, ob, nr, lr, twoG, &
      !$omp   twoJa, ok, pr, L, ry, d, np, kk, c1, K, c2, ib, f, ip)
      do ca = 1, nch
        twoJa = tw%lev(na)%c(ca)%twoJ
        do il = 1, nl
          s1 = s1l(il); ig = grp(s1)
          ! projected sector that was added into another one, or without natural states
          if (size(am(s1)%m, 1) == 0) cycle
          if (gptr(ca + 1, ig) == gptr(ca, ig)) cycle
          twoJs = tw%lev(ms)%c(ps%lab(1, s1))%twoJ; its = tw%lev(ms)%c(ps%lab(1, s1))%twoT
          nrp = ps%lab(3, s1); lrp = ps%lab(4, s1); twoGp = ps%lab(5, s1)
          ob = tw%lev(na)%c(cap)%off(ps%lab(7, s1))
          ! projected sectors run over all natural states of the channel
          if (isnat) ob = 0
          do js = gptr(ca, ig) + 1, gptr(ca + 1, ig)
            s2 = gsec(js)
            if (size(am(s2)%m, 1) == 0) cycle
            nr = ps%lab(3, s2); lr = ps%lab(4, s2); twoG = ps%lab(5, s2)
            ok = tw%lev(na)%c(ca)%off(ps%lab(7, s2))
            if (isnat) ok = 0
            if (allocated(pr)) deallocate (pr)
            allocate (pr(size(am(s1)%m, 1), size(am(s2)%m, 1)))
            pr = matmul(am(s1)%m, transpose(am(s2)%m))
            ! coupling order [J_s, (J_a l_r) G]
            pr = pr * phase((2 * lrp + twoJap - twoGp) / 2 + (2 * lr + twoJa - twoG) / 2)
            do L = abs(lrp - lr), min(lrp + lr, lmaxq), 2
              ry = redy3(lrp, L, lr) * phase((lr - lrp - L) / 2)
              if (ry == 0.0_dp) cycle
              call radpoly(nrp, lrp, nr, lr, L, d, np)
              do kk = 0, twoJ
                if (.not. tri(twoGp, twoG, 2 * kk)) cycle
                ! c1 c2 ry: factors of the formula of rhoq (c1 with the hats of G', k, G; c2 with that of K)
                c1 = phase((twoJs + twoG + twoJ + 2 * kk) / 2) * (twoJ + 1) * sixj(twoGp, twoJ, twoJs, twoJ, twoG, 2 * kk) &
                     * sqrt(real((twoGp + 1) * (2 * kk + 1) * (twoG + 1), dp))
                if (c1 == 0.0_dp) cycle
                do K = abs(twoJap - twoJa) / 2, (twoJap + twoJa) / 2
                  if (.not. tri(2 * K, 2 * L, 2 * kk)) cycle
                  c2 = ninej(twoJap, twoJa, 2 * K, 2 * lrp, 2 * lr, 2 * L, twoGp, twoG, 2 * kk) * sqrt(2.0_dp * K + 1.0_dp)
                  if (c2 == 0.0_dp) cycle
                  ib = lidx(ca, K, L, kk, its)
                  f = c1 * c2 * ry
                  do ip = 0, np - 1
                    if (d(ip) == 0.0_dp) cycle
                    bl(ib)%c(ob + 1:ob + size(pr, 1), ok + 1:ok + size(pr, 2), ip) = &
                      bl(ib)%c(ob + 1:ob + size(pr, 1), ok + 1:ok + size(pr, 2), ip) + (f * d(ip)) * pr
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      !$omp end parallel do
      ! trailing zero moments and zero blocks are left out, as in rhoq_moments
      do ib = 1, nbl
        np = bl(ib)%np
        do while (np > 1)
          if (any(bl(ib)%c(:, :, np - 1) /= 0.0_dp)) exit
          np = np - 1
        end do
        if (np == 1) then
          if (.not. any(bl(ib)%c(:, :, 0) /= 0.0_dp)) cycle
        end if
        if (isnat) then
          if (dimc(cap) == 0 .or. dimc(bl(ib)%ca) == 0) cycle
          write (u) int([nat(cap)%newidx, nat(bl(ib)%ca)%newidx, bl(ib)%K, bl(ib)%L, bl(ib)%kk, bl(ib)%its, np], int32)
        else
          write (u) int([cap, bl(ib)%ca, bl(ib)%K, bl(ib)%L, bl(ib)%kk, bl(ib)%its, np], int32)
        end if
        write (u) bl(ib)%c(:, :, 0:np - 1)
        nbw = nbw + 1; nel = nel + size(bl(ib)%c(:, :, 0:np - 1), kind=i8)
        ! K = L = k = 0: contribution to the scalar form factor (rhoq_ff), as moments trp(p)
        if (bl(ib)%ca == cap .and. bl(ib)%K == 0 .and. bl(ib)%L == 0 .and. bl(ib)%kk == 0) then
          x = sqrt(4.0_dp * pi) * sqrt(real(twoJap + 1, dp) / (twoJ + 1))
          do ip = 0, np - 1
            do i = 1, size(bl(ib)%c, 1)
              trp(ip) = trp(ip) + x * bl(ib)%c(i, i, ip)
            end do
          end do
        end if
      end do
      deallocate (bl)
    end do
    ! number of blocks into the header (word 11, byte 41)
    write (u, pos=41) int(nbw, int32)
    close (u)
    call rename_file(part_name(fn), fn)
    gbfile = nel * 8.0e-9_dp
    ! exp(-Y) sum_p trp(p) Y^p
    do iq = 1, size(ffq)
      s = ffq(iq) * scale; y = 0.25_dp * s * s
      f = trp(ubound(trp, 1))
      do ip = ubound(trp, 1) - 1, 0, -1
        f = f * y + trp(ip)
      end do
      ff(iq) = f * exp(-y)
    end do
  contains
    !> Reduced matrix element <lp||Y_lk||l0> = (-1)^lk sqrt((2 lp + 1)(2 lk + 1) / (4 pi)) <lp 0 lk 0|l0 0>.
    real(dp) function redy3(lp, lk, l0) result(yy)
      integer, intent(in) :: lp, lk, l0
      yy = phase(lk) * sqrt((2 * lp + 1) * (2 * lk + 1) / (4.0_dp * pi)) * cgc(2 * lp, 0, 2 * lk, 0, 2 * l0, 0)
    end function redy3
  end subroutine rhoq_to_file
end module rhoq_stream
