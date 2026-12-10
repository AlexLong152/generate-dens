!> A two-nucleon density given in the oscillator basis of the pair is written on the momenta and in the channel
!> layout of a downloaded density file, as it is and with the pair transformation U_2 of the SRG applied.
!>
!>   rho2_table INPUT.nml
!>
!> &run
!>   load     reduced densities R^{K L k} of the pair in its oscillator basis (written by ../directphi/rho2_from3 and
!>            ../directphi/tools/rhoq_to_rd.py; layout: rd_read of the module rdens)
!>   dump     downloaded density file converted by tools/dump_2N.py: kinematics, momenta, channels, reference values
!>   table    prefix of the output files PREFIX_<energy>MeV_<angle>deg_<stored|backpairs>.bin: the density on the
!>            momenta and in the channel layout of the dump (layout of tools/dump_2N.py with rho as real64), frame
!>            'k '; tools/write_2N_h5.py makes an HDF5 file of the downloaded form from such a table
!>   tablem0  also write each table with the entries m12' /= m12 or M' /= M set to zero (..._m0.bin; default .false.)
!>   ufile    pair transformation of ../srg/srg_nn (mesh 200 48 5 10 36): the density with the transformation applied
!>            to the pair is compared and written as well (table 'backpairs')
!>   homega   oscillator energy of the density in MeV (checked against its oscillator length)
!>   npair    quanta of the pair basis of the transformed density (80)
!>   fnorm    the values of the dump are divided by fnorm (norm of the wave function behind the file; default 1)
!> /
!> The log gives the deviation of each density from the values of the dump in four frames: 'k ': k along z, k' in the
!> xz-plane, q = k - k'; 'q ': q along z; a trailing '-': q reversed.
program rho2_table
  use kinds, only: int32, real32, dp, pi
  use ho_lib, only: ho_init
  use pairme, only: hb2m, pairop, pair_from_ufile
  use angmom, only: angmom_init
  use rdens, only: rdens_t, rd_read, rd_momentum, rd_pairu, rd_trace, pil, isof, geom
  implicit none
  real(dp), parameter :: mesh(5) = [200.0_dp, 48.0_dp, 5.0_dp, 10.0_dp, 36.0_dp]
  character(400) :: load, dump, table, ufile, arg
  logical :: tablem0
  integer :: npair, u, ios, zz, nn
  real(dp) :: homega, energy, angle, fnorm
  namelist /run/ load, dump, table, tablem0, ufile, homega, npair, fnorm
  type(rdens_t) :: rd, rd2
  type(pairop) :: uop
  ! the downloaded file: channels, momenta, values, kinematics
  integer :: nchf = 0, npg = 0, nidx = 0
  integer(int32), allocatable :: qn(:, :), fidx(:, :)
  real(dp), allocatable :: pg(:), wpg(:)
  real(real32), allocatable :: rho(:, :, :)
  real(dp) :: omv, thv, qvf, thqf

  load = ''; dump = ''; table = ''; tablem0 = .false.; ufile = ''; homega = 0.0_dp; npair = 80; fnorm = 1.0_dp
  call get_command_argument(1, arg)
  open (newunit=u, file=trim(arg), status='old', action='read'); read (u, nml=run, iostat=ios); close (u)
  if (ios /= 0) error stop 'rho2_table: cannot read the namelist run'
  if (len_trim(load) == 0 .or. len_trim(dump) == 0) error stop 'rho2_table: load and dump are needed'
  call ho_init(); call angmom_init()
  call rd_read(trim(load), rd, zz, nn, energy, angle)
  write (*, '(a,a)') ' read ', trim(load)
  write (*, '(a,i2,a,i2,a,f9.3,a,f8.3,a,f10.7,a,i5,a,i3,a)') ' Z =', zz, ', N =', nn, ', energy', energy, ' MeV, angle', angle, &
    ' deg, q =', rd%q, ' fm^-1,', rd%nb, ' blocks, pair basis with', rd%pb%nq, ' quanta'
  call read_dump(trim(dump)); call rd_momentum(rd, pg); call compare(rd, 'stored')
  if (len_trim(table) > 0) call write_table(rd, 'stored')
  if (len_trim(ufile) > 0) then
    if (abs(sqrt(hb2m / homega) - rd%b) > 1e-6_dp * rd%b) error stop 'rho2_table: homega does not give the b of the density'
    call pair_from_ufile(trim(ufile), mesh, homega, npair, uop)
    call rd_pairu(rd, uop, npair, rd2)
    write (*, '(a,i3,a,f7.2,a,f12.9,a,f12.9)') ' pair transformation U2 (', npair, ' quanta, hbar omega', homega, &
      ' MeV): trace of the K = 0 part / (2J+1)', rd_trace(rd), ' ->', rd_trace(rd2)
    call rd_momentum(rd2, pg); call compare(rd2, 'stored, back (pairs)')
    if (len_trim(table) > 0) call write_table(rd2, 'backpairs')
  end if
contains

  !> Reads the dump of a downloaded density file (tools/dump_2N.py): kinematics, channels, index, momenta and the
  !> density, which is divided by fnorm.
  subroutine read_dump(fn)
    character(*), intent(in) :: fn
    integer(int32) :: h(3)
    real(dp) :: r4(4)
    integer :: ud
    open (newunit=ud, file=fn, access='stream', form='unformatted', status='old', action='read')
    read (ud) h, r4
    nchf = h(1); npg = h(2); nidx = h(3); omv = r4(1); thv = r4(2); qvf = r4(3); thqf = r4(4)
    if (allocated(qn)) deallocate (qn, fidx, pg, wpg, rho)
    allocate (qn(7, nchf), fidx(nchf, nchf), pg(npg), wpg(npg), rho(npg, npg, nidx))
    read (ud) qn, fidx, pg, wpg, rho
    if (fnorm /= 1.0_dp) rho = rho / real(fnorm, real32)
    close (ud)
    write (*, '(a,a,a,i4,a,i3,a,i6,a)') ' reference ', fn, ':', nchf, ' channels,', npg, ' momenta,', nidx, ' index pairs'
  end subroutine read_dump

  !> The density r (after rd_momentum) in the layout of the dump last read, frame 'k ': files of the namelist entry table
  subroutine write_table(r, label)
    type(rdens_t), intent(in) :: r
    character(*), intent(in) :: label
    integer, allocatable :: lst(:, :, :), nl(:, :)
    real(dp), allocatable :: tab(:, :, :)
    character(600) :: fn
    character(24) :: se, sa
    real(dp) :: cth, ph, f
    complex(dp) :: gg
    integer :: ib, a1, a2, ii, pcp, pc, ilp, il, k, ut, pass
    allocate (nl(r%pb%npc, r%pb%npc)); nl = 0
    do ib = 1, r%nb
      nl(r%blk(ib)%pcp, r%blk(ib)%pc) = nl(r%blk(ib)%pcp, r%blk(ib)%pc) + 1
    end do
    allocate (lst(maxval(nl), r%pb%npc, r%pb%npc)); nl = 0
    do ib = 1, r%nb
      nl(r%blk(ib)%pcp, r%blk(ib)%pc) = nl(r%blk(ib)%pcp, r%blk(ib)%pc) + 1
      lst(nl(r%blk(ib)%pcp, r%blk(ib)%pc), r%blk(ib)%pcp, r%blk(ib)%pc) = ib
    end do
    cth = sin(0.5_dp * thv); ph = pi
    allocate (tab(npg, npg, nidx)); tab = 0.0_dp
    !$omp parallel do private(a1, a2, ii, pcp, pc, ilp, il, k, ib, gg, f) schedule(dynamic, 8)
    do a2 = 1, nchf
      do a1 = 1, nchf
        ii = fidx(a1, a2)
        if (ii == 0) cycle
        if (.not. (qn(5, a1) == qn(5, a2) .and. qn(3, a1) <= r%pb%jd .and. qn(3, a2) <= r%pb%jd &
          .and. mod(qn(1, a1) + qn(2, a1) + qn(4, a1), 2) == 1 &
                   .and. mod(qn(1, a2) + qn(2, a2) + qn(4, a2), 2) == 1)) cycle
        pcp = r%pb%idx(qn(3, a1), qn(2, a1), mod(qn(1, a1), 2), qn(4, a1))
        pc = r%pb%idx(qn(3, a2), qn(2, a2), mod(qn(1, a2), 2), qn(4, a2))
        ilp = pil(r%pb%c(pcp), qn(1, a1)); il = pil(r%pb%c(pc), qn(1, a2))
        do k = 1, nl(pcp, pc)
          ib = lst(k, pcp, pc)
          f = isof(r, r%blk(ib)%iso, qn(4, a1), qn(4, a2), qn(5, a1))
          if (f == 0.0_dp) cycle
          gg = geom(r%twoJ, qn(7, a1), qn(7, a2), qn(3, a1), qn(6, a1), qn(3, a2), qn(6, a2), r%blk(ib)%K, &
            r%blk(ib)%L, r%blk(ib)%kk, cth, ph)
          if (gg == (0.0_dp, 0.0_dp)) cycle
          tab(:, :, ii) = tab(:, :, ii) + real(gg, dp) * f * r%blk(ib)%mp(:, :, ilp, il)
        end do
      end do
    end do
    !$omp end parallel do
    write (se, '(f16.3)') energy; write (sa, '(f16.2)') angle
    do pass = 1, merge(2, 1, tablem0)
      if (pass == 2) then
        do a2 = 1, nchf; do a1 = 1, nchf
          if (fidx(a1, a2) /= 0 .and. (qn(6, a1) /= qn(6, a2) .or. qn(7, a1) /= qn(7, a2))) tab(:, :, fidx(a1, a2)) = 0.0_dp
        end do; end do
      end if
      fn = trim(table)//'_'//trim(adjustl(se))//'MeV_'//trim(adjustl(sa))//'deg_'//label &
        //trim(merge('_m0', '   ', pass == 2))//'.bin'
      open (newunit=ut, file=trim(fn), access='stream', form='unformatted', status='replace')
      write (ut) int(nchf, int32), int(npg, int32), int(nidx, int32), omv, thv, qvf, thqf
      write (ut) qn, fidx, pg, wpg, tab
      close (ut)
      write (*, '(a,a)') '   table ', trim(fn)
    end do
  end subroutine write_table

  !> Entries of the density in the layout of the reference file and their deviations from it
  subroutine compare(r, label)
    type(rdens_t), intent(in) :: r
    character(*), intent(in) :: label
    character(2), parameter :: fr(4) = ['k ', 'k-', 'q ', 'q-']
    integer, allocatable :: lst(:, :, :), nl(:, :)
    real(dp), allocatable :: ours(:, :)
    real(dp) :: cth, ph, gmax, dmax, ssq, f, trf(-1:1), tro(-1:1), dev(4), gmx(4), wim, d, dw, gw
    real(dp), allocatable :: pw(:, :)
    complex(dp) :: gg
    integer :: ib, ifr, a1, a2, ii, pcp, pc, ilp, il, k, i, nused, ibest, loc(4), ml(2)
    real(dp) :: dloc, vloc(2), dwloc, vwloc(2), dww, dsame, dwsame, odiff, fdiff, d2
    integer :: locw(4)
    allocate (pw(npg, npg))
    do i = 1, npg
      pw(:, i) = pg * sqrt(wpg) * pg(i) * sqrt(wpg(i))
    end do
    allocate (nl(r%pb%npc, r%pb%npc)); nl = 0
    do ib = 1, r%nb
      nl(r%blk(ib)%pcp, r%blk(ib)%pc) = nl(r%blk(ib)%pcp, r%blk(ib)%pc) + 1
    end do
    allocate (lst(maxval(nl), r%pb%npc, r%pb%npc)); nl = 0
    do ib = 1, r%nb
      nl(r%blk(ib)%pcp, r%blk(ib)%pc) = nl(r%blk(ib)%pcp, r%blk(ib)%pc) + 1
      lst(nl(r%blk(ib)%pcp, r%blk(ib)%pc), r%blk(ib)%pcp, r%blk(ib)%pc) = ib
    end do
    do ifr = 1, 4
      select case (ifr)
      case (1); cth = sin(0.5_dp * thv); ph = pi
      case (2); cth = -sin(0.5_dp * thv); ph = 0.0_dp
      case (3); cth = 1.0_dp; ph = 0.0_dp
      case (4); cth = -1.0_dp; ph = 0.0_dp
      end select
      gmax = 0.0_dp; dmax = 0.0_dp; ssq = 0.0_dp; trf = 0.0_dp; tro = 0.0_dp; wim = 0.0_dp; nused = 0; dloc = -1.0_dp
      loc = 0; vloc = 0.0_dp; dw = 0.0_dp; gw = 0.0_dp; dwloc = -1.0_dp; locw = 0; vwloc = 0.0_dp; dsame = 0.0_dp
      dwsame = 0.0_dp; odiff = 0.0_dp; fdiff = 0.0_dp; d2 = 0.0_dp
      !$omp parallel do private(a1, a2, ii, ours, pcp, pc, ilp, il, k, ib, gg, f, i, d, ml, dww) &
      !$omp   reduction(max:gmax, dmax, wim, dw, gw, dsame, dwsame, odiff, fdiff, d2) &
      !$omp   reduction(+:ssq, trf, tro, nused) schedule(dynamic, 8)
      do a2 = 1, nchf
        allocate (ours(npg, npg))
        do a1 = 1, nchf
          ii = fidx(a1, a2)
          if (ii == 0) cycle
          ours = 0.0_dp
          if (qn(5, a1) == qn(5, a2) .and. qn(3, a1) <= r%pb%jd .and. qn(3, a2) <= r%pb%jd &
            .and. mod(qn(1, a1) + qn(2, a1) + qn(4, a1), 2) == 1 &
              .and. mod(qn(1, a2) + qn(2, a2) + qn(4, a2), 2) == 1) then
            pcp = r%pb%idx(qn(3, a1), qn(2, a1), mod(qn(1, a1), 2), qn(4, a1))
            pc = r%pb%idx(qn(3, a2), qn(2, a2), mod(qn(1, a2), 2), qn(4, a2))
            ilp = pil(r%pb%c(pcp), qn(1, a1)); il = pil(r%pb%c(pc), qn(1, a2))
            do k = 1, nl(pcp, pc)
              ib = lst(k, pcp, pc)
              f = isof(r, r%blk(ib)%iso, qn(4, a1), qn(4, a2), qn(5, a1))
              if (f == 0.0_dp) cycle
              gg = geom(r%twoJ, qn(7, a1), qn(7, a2), qn(3, a1), qn(6, a1), qn(3, a2), qn(6, a2), r%blk(ib)%K, &
                r%blk(ib)%L, r%blk(ib)%kk, cth, ph)
              if (gg == (0.0_dp, 0.0_dp)) cycle
              ours = ours + real(gg, dp) * f * r%blk(ib)%mp(:, :, ilp, il)
              wim = max(wim, abs(aimag(gg)))
            end do
          end if
          nused = nused + 1
          d = maxval(abs(ours - rho(:, :, ii)))
          if (d > dloc) then
            !$omp critical
            if (d > dloc) then
              ml = maxloc(abs(ours - rho(:, :, ii))); dloc = d; loc = [a1, a2, ml(1), ml(2)]
              vloc = [ours(ml(1), ml(2)), real(rho(ml(1), ml(2), ii), dp)]
            end if
            !$omp end critical
          end if
          dww = maxval(abs(ours - rho(:, :, ii)) * pw)
          if (dww > dwloc) then
            !$omp critical
            if (dww > dwloc) then
              ml = maxloc(abs(ours - rho(:, :, ii)) * pw); dwloc = dww; locw = [a1, a2, ml(1), ml(2)]
              vwloc = [ours(ml(1), ml(2)), real(rho(ml(1), ml(2), ii), dp)]
            end if
            !$omp end critical
          end if
          if (qn(6, a1) == qn(6, a2) .and. qn(7, a1) == qn(7, a2)) then
            dsame = max(dsame, d); dwsame = max(dwsame, dww)
          else
            odiff = max(odiff, maxval(abs(ours))); fdiff = max(fdiff, real(maxval(abs(rho(:, :, ii))), dp))
          end if
          dw = max(dw, dww); gw = max(gw, maxval(abs(rho(:, :, ii)) * pw), maxval(abs(ours) * pw))
          d2 = max(d2, maxval(abs(ours(2:, 2:) - rho(2:, 2:, ii))))
          dmax = max(dmax, d); gmax = max(gmax, maxval(abs(ours)), real(maxval(abs(rho(:, :, ii))), dp))
          ssq = ssq + sum((ours - rho(:, :, ii))**2)
          if (a1 == a2) then
            do i = 1, npg
              trf(qn(5, a1)) = trf(qn(5, a1)) + wpg(i) * pg(i)**2 * rho(i, i, ii)
              tro(qn(5, a1)) = tro(qn(5, a1)) + wpg(i) * pg(i)**2 * ours(i, i)
            end do
          end if
        end do
        deallocate (ours)
      end do
      !$omp end parallel do
      dev(ifr) = dmax; gmx(ifr) = gmax
      write (*, '(1x,a,a,a,a,es10.3,a,es10.3,a,f9.5,a,es10.3,a,es8.1)') label, ', frame ', fr(ifr), &
        ': max |ours - file| / largest value =', dmax / gmax, ', rms =', &
        sqrt(ssq / (real(nused, dp) * npg * npg)) / gmax, ', largest value', gmax, &
        '; with the weight p p'' sqrt(w w''):', dw / gw, ', imaginary part of the geometry', wim
      write (*, '(a,7i3,a,7i3,a,2f9.4,a,2es14.6)') '   largest deviation: outgoing (l s j t mt m 2M)', qn(:, loc(1)), &
        ', incoming', qn(:, loc(2)), &
        ', p'', p =', pg(loc(3)), pg(loc(4)), ' fm^-1, ours, file', vloc
      write (*, '(a,es10.3)') '   max without the first momentum point (both indices):', d2 / gmax
      write (*, '(a,es10.3,a,es10.3,a,es10.3,a,es10.3)') '   entries with m'' = m, M'' = M only: max =', dsame / gmax, &
        ', weighted', dwsame / gw, &
        '; other entries: largest |ours| / largest value =', odiff / gmax, ', largest |file| / largest value =', fdiff / gmax
      write (*, '(a,7i3,a,7i3,a,2f9.4,a,2es14.6)') '   largest weighted deviation: outgoing (l s j t mt m 2M)', &
        qn(:, locw(1)), ', incoming', qn(:, locw(2)), &
        ', p'', p =', pg(locw(3)), pg(locw(4)), ' fm^-1, ours, file', vwloc
      if (ifr == 1) then
        write (*, '(a,3f12.8,a,f12.8)') '   diagonal sums / (2J+1) by mt = -1, 0, 1: file', trf / (r%twoJ + 1), &
          '  total', sum(trf) / (r%twoJ + 1)
        write (*, '(a,3f12.8,a,f12.8)') '                                           ours', tro / (r%twoJ + 1), &
          '  total', sum(tro) / (r%twoJ + 1)
      end if
    end do
    ibest = minloc(dev, 1)
    write (*, '(1x,a,a,a,a,es10.3)') label, ': best frame ', fr(ibest), ', deviation', dev(ibest) / gmx(ibest)
  end subroutine compare
end program rho2_table
