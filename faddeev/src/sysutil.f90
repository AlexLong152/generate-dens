!> Two calls of the operating system (POSIX) through the C interface: the process id, for the names of temporary
!> files, and the replacement of a file by a finished temporary file.
module sysutil
  use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
  implicit none
  private
  public :: process_id, rename_file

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
  end interface
contains

  !> Process id of the running program.
  integer function process_id()
    process_id = int(c_getpid())
  end function process_id

  !> Rename the file FROM to TO; a file TO that exists is replaced in one step.
  subroutine rename_file(from, to)
    character(*), intent(in) :: from, to
    if (c_rename(trim(from)//c_null_char, trim(to)//c_null_char) /= 0) then
      write (*, '(4a)') ' rename_file: cannot rename ', trim(from), ' to ', trim(to)
      error stop 1
    end if
  end subroutine rename_file
end module sysutil
