module check_rccsd_ladder_select_suite
   !!
   !! AUTO's choice of ladder form (`rccsd_ladder_auto_form`, and `init` through the free-memory test hook
   !! `device_memory_set_cap`) at the A100 case that was measured: o = 24, v = 660, naux = 1452, where one d of the half
   !! form is 4.6 GB, more than the 2.5 GiB d_batch sizing value. The half form is taken when its working set fits
   !! half the free device memory, not when one d fits the sizing value; the host (free memory unknown) keeps the
   !! sizing value as the rule, and a caller's budget is not reinterpreted.
   !!
   use pic_types, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_rccsd_ladder, only: rccsd_ladder_auto_form, RCCSD_LADDER_ASSEMBLED, RCCSD_LADDER_DIRECT, RCCSD_LADDER_HALF
   implicit none
   private
   public :: collect_check_rccsd_ladder_select

   integer, parameter :: NO = 24, NV = 660, NAUX = 1452
   integer(int64), parameter :: GB = 1000000000_int64

contains

   subroutine collect_check_rccsd_ladder_select(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("one d above the sizing value, fits an 80 GB device: half", test_big_device), &
                   new_unittest("one d above the sizing value, device too small: assembled", test_small_device), &
                   new_unittest("free memory unknown (host): the sizing value decides", test_unknown), &
                   new_unittest("explicit budget keeps its meaning", test_budget), &
                   new_unittest("small system: half on any device", test_small_system), &
                   new_unittest("direct where the counts say so", test_direct)]
   end subroutine collect_check_rccsd_ladder_select

   subroutine test_big_device(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, 80_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 24, v 660, naux 1452 on 80 GB takes the half form")
   end subroutine test_big_device

   subroutine test_small_device(error)
      type(error_type), allocatable, intent(out) :: error
      ! the working set at d_batch 1 is about 13 GB here: 24 GB free is too little for the half-of-free rule
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, 24_int64*GB) == RCCSD_LADDER_ASSEMBLED, &
                 "24 GB free is too small for the half form's working set: assembled")
   end subroutine test_small_device

   subroutine test_unknown(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, -1_int64) == RCCSD_LADDER_ASSEMBLED, &
                 "free memory unknown: one d of 4.6 GB above 2.5 GiB is assembled, as before")
   end subroutine test_unknown

   subroutine test_budget(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 1_int64*GB, 80_int64*GB) == RCCSD_LADDER_ASSEMBLED, &
                 "a 1 GB budget is a budget: one d does not fit it, assembled whatever the device")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 8_int64*GB, -1_int64) == RCCSD_LADDER_HALF, &
                 "an 8 GB budget holds one d: half")
   end subroutine test_budget

   subroutine test_small_system(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, rccsd_ladder_auto_form(20, 265, 705, 0_int64, -1_int64) == RCCSD_LADDER_HALF, &
                 "GH200 case (o 20, v 265): half with the sizing value alone")
   end subroutine test_small_system

   subroutine test_direct(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, rccsd_ladder_auto_form(2, 400, 600, 0_int64, 80_int64*GB) == RCCSD_LADDER_DIRECT, &
                 "v far above 2 o^2: direct")
   end subroutine test_direct

end module check_rccsd_ladder_select_suite

program check_rccsd_ladder_select
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_ladder_select_suite, only: collect_check_rccsd_ladder_select
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_check_rccsd_ladder_select, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_ladder_select
