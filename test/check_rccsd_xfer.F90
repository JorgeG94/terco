module check_rccsd_xfer_suite
   !!
   !! The staging array of the RI-CCSD transfers (trc_rccsd_xfer), as a test-drive suite: `init` sizes the packed half as
   !! N (N + 1)/2, N = o v, and indexes it, the kernels and the message counts with 64 bits, so o^2 v^2 above 2^31 - 1 is no
   !! reason to refuse (o = 50000, v = 1: N (N + 1)/2 = 1.25e9, N^2 = 2.5e9); what refuses is the device memory (a capped
   !! device here, so that the host build allocates nothing), and a size whose staging BYTES overflow 64 bits
   !! (o = v = 2^31 - 1). Both refusals leave nothing allocated.
   !!
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_rccsd_xfer, only: trc_rccsd_xfer_t
   use trc_device_memory, only: device_memory_set_cap
   use pic_types, only: int64
   implicit none
   private
   public :: collect_rccsd_xfer

contains

   subroutine collect_rccsd_xfer(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("init sizes the packed half", test_init_small), &
                  new_unittest("init takes o^2 v^2 above the default integer and refuses it for device memory only", test_init_oversize), &
                  new_unittest("init refuses a size whose staging bytes overflow 64 bits", test_init_overflow) &
                  ]
   end subroutine collect_rccsd_xfer

   subroutine test_init_small(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_xfer_t) :: xf
      logical :: ok

      call xf%init(3, 4, ok)
      call check(error, ok, "a 3 x 4 staging array must fit")
      if (allocated(error)) return
      call check(error, xf%nhalf == 12*13/2, "nhalf is N (N + 1)/2 with N = 12")
      if (allocated(error)) return
      call check(error, allocated(xf%stage) .and. size(xf%stage) == xf%nhalf, "the staging array holds the half")
      call xf%release()
   end subroutine test_init_small

   subroutine test_init_oversize(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_xfer_t) :: xf
      logical :: ok

      ! 10 GB of staging against a device that has 1 GB: refused for memory, by name, before anything is allocated. The
      ! index is not what refuses: the staging is 64-bit indexed, so a size above 2^31 - 1 is not refused for it
      call device_memory_set_cap(1000000000_int64)
      call xf%init(50000, 1, ok)
      call device_memory_set_cap(0_int64)
      call check(error, .not. ok .and. xf%status%has_error(), "10 GB of staging on a device with 1 GB must be refused")
      if (allocated(error)) then
         call xf%release()
         return
      end if
      call check(error, index(xf%status%get_message(), "transfer staging") > 0, "the refusal names the staging array")
      if (allocated(error)) then
         call xf%release()
         return
      end if
      call check(error, .not. allocated(xf%stage) .and. xf%nhalf == 0, "a refused init leaves nothing allocated")
      call xf%release()
   end subroutine test_init_oversize

   subroutine test_init_overflow(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_xfer_t) :: xf
      logical :: ok

      call xf%init(huge(0), huge(0), ok)
      call check(error, .not. ok, "o = v = 2^31 - 1 must be refused")
      if (allocated(error)) then
         call xf%release()
         return
      end if
      call check(error, .not. allocated(xf%stage) .and. xf%nhalf == 0, "a refused init leaves nothing allocated")
      call xf%release()
   end subroutine test_init_overflow

end module check_rccsd_xfer_suite

program check_rccsd_xfer
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_xfer_suite, only: collect_rccsd_xfer
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_rccsd_xfer, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_xfer
