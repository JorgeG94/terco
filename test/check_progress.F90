module check_progress_suite
   !! trc_progress: how many lines a loop prints. The text goes to the log and is not read back.
   use pic_types, only: dp
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_progress, only: trc_progress_t
   implicit none
   private
   public :: collect_progress

contains

   subroutine collect_progress(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("a quick loop prints nothing", test_quick), &
                  new_unittest("a line each interval, none at the end", test_lines), &
                  new_unittest("switched off, and a second start", test_off) &
                  ]
   end subroutine collect_progress

   subroutine test_quick(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_progress_t) :: progress
      integer :: i
      call progress%start("quick", 100, .true.)
      do i = 1, 100
         call progress%update(i)
      end do
      call check(error, progress%lines, 0)
   end subroutine test_quick

   subroutine test_lines(error)
      !! With no interval every update but the last has its line: the caller reports the finished loop itself.
      type(error_type), allocatable, intent(out) :: error
      type(trc_progress_t) :: progress
      integer :: i
      call progress%start("lines", 5, .true., interval=0.0_dp)
      do i = 0, 5
         call progress%update(i)
      end do
      call check(error, progress%lines, 4)
   end subroutine test_lines

   subroutine test_off(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_progress_t) :: progress
      call progress%start("off", 5, .false., interval=0.0_dp)
      call progress%update(1)
      call check(error, progress%lines, 0)
      if (allocated(error)) return
      call progress%start("on", 5, .true., interval=0.0_dp)
      call progress%update(1)
      call progress%start("again", 5, .true.)
      call progress%update(1)
      call check(error, progress%lines, 0)
   end subroutine test_off

end module check_progress_suite

program check_progress
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_progress_suite, only: collect_progress
   implicit none
   integer :: stat
   stat = 0
   ! Serial: under -fopenmp test-drive runs the cases on separate threads,
   ! and gfortran 15 keeps a string-length temporary of pic's
   ! to_string_fixed in static storage, so concurrent calls corrupt each
   ! other's digits ("53.2 TFLOP/s"). terco formats only on the host thread.
   call run_testsuite(collect_progress, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_progress
