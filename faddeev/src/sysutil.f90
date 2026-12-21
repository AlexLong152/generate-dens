!> Checksum of a file, and calls of the operating system (POSIX) through the C interface: the process id, for the names of
!> temporary files, and the replacement of a file by a finished temporary file.  Every program writes a file under the
!> name of part_name and gives it its final name when it is complete, so that a file with its final name is never a part
!> of one.
module sysutil
  use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
  use, intrinsic :: iso_fortran_env, only: int8, int64
  implicit none
  private
  public :: process_id, part_name, rename_file, rename_new, file_crc32

  interface
    function c_getpid() bind(C, name='getpid') result(pid)
      import :: c_int
      integer(c_int) :: pid
    end function c_getpid
    function c_rename(from, to) bind(C, name='rename') result(stat)
      import :: c_int, c_char
      character(kind=c_char), intent(in) :: from(*), to(*)
      integer(c_int) :: stat
    end function c_rename
    function c_link(from, to) bind(C, name='link') result(stat)
      import :: c_int, c_char
      character(kind=c_char), intent(in) :: from(*), to(*)
      integer(c_int) :: stat
    end function c_link
    function c_unlink(name) bind(C, name='unlink') result(stat)
      import :: c_int, c_char
      character(kind=c_char), intent(in) :: name(*)
      integer(c_int) :: stat
    end function c_unlink
  end interface
contains

  !> Process id of the running program.
  integer function process_id()
    process_id = int(c_getpid())
  end function process_id

  !> CRC-32 of the bytes of the file FN (that of zlib and gzip), 0 <= crc < 2^32.  It names the bare NN potential in the
  !> files derived from it (srg_nn, a3_srg_t); two files with one checksum are taken as the same.
  integer(int64) function file_crc32(fn) result(crc)
    character(*), intent(in) :: fn
    integer(int64), parameter :: poly = int(z'EDB88320', int64), low = int(z'FF', int64), ones = int(z'FFFFFFFF', int64)
    integer(int64) :: table(0:255), nbytes, done, n, i
    integer(int8), allocatable :: buf(:)
    integer :: k, u
    do i = 0, 255
      table(i) = i
      do k = 1, 8
        table(i) = merge(ieor(poly, ishft(table(i), -1)), ishft(table(i), -1), btest(table(i), 0))
      end do
    end do
    allocate (buf(1048576))
    open (newunit=u, file=trim(fn), access='stream', form='unformatted', status='old', action='read')
    inquire (unit=u, size=nbytes)
    crc = ones; done = 0
    do while (done < nbytes)
      n = min(int(size(buf), int64), nbytes - done)
      read (u) buf(1:n)
      do i = 1, n
        crc = ieor(table(iand(ieor(crc, int(buf(i), int64)), low)), ishft(crc, -8))
      end do
      done = done + n
    end do
    close (u)
    crc = ieor(crc, ones)
  end function file_crc32

  !> Name under which the file FN is written until it is complete: FN.part<process id>.
  function part_name(fn) result(tmp)
    character(*), intent(in) :: fn
    character(len_trim(fn) + 16) :: tmp
    write (tmp, '(a,a,i0)') trim(fn), '.part', process_id()
  end function part_name

  !> Rename the file FROM to TO; a file TO that exists is replaced in one step.
  subroutine rename_file(from, to)
    character(*), intent(in) :: from, to
    if (c_rename(trim(from)//c_null_char, trim(to)//c_null_char) /= 0) then
      write (*, '(4a)') ' rename_file: cannot rename ', trim(from), ' to ', trim(to)
      error stop 1
    end if
  end subroutine rename_file

  !> Rename the file FROM to TO unless a file TO exists: that one is kept then, and FROM is removed.  Of two programs
  !> that make the same file at the same time, the first one decides, and both must read TO afterwards.
  subroutine rename_new(from, to)
    character(*), intent(in) :: from, to
    logical :: ex
    if (c_link(trim(from)//c_null_char, trim(to)//c_null_char) /= 0) then
      inquire (file=trim(to), exist=ex)
      if (.not. ex) then                       ! a file system without hard links
        call rename_file(from, to)
        return
      end if
    end if
    if (c_unlink(trim(from)//c_null_char) /= 0) write (*, '(2a)') ' rename_new: cannot remove ', trim(from)
  end subroutine rename_new
end module sysutil
