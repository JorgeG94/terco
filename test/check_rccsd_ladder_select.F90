module check_rccsd_ladder_select_suite
   !!
   !! AUTO's choice of ladder form: `rccsd_ladder_auto_form`, the pure function `init` calls, at the measured A100
   !! case o = 24, v = 660, naux = 1452, where one d of the half form is 4.6 GB, more than the 2.5 GiB d_batch sizing
   !! value. The half form is taken when its working set (the caller's d_batch included) fits half the free device
   !! memory, not when one d fits the sizing value; the host (free memory unknown) keeps the sizing value as the
   !! rule, and a caller's budget is not reinterpreted. `init` itself is not driven through the free-memory test
   !! hook (`device_memory_set_cap`): the rule fires only when one d is above 2.5 GiB (v of about 560 or more) and
   !! `init` would then allocate GBs of work arrays on the host.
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
                   new_unittest("requested d_batch is part of the plan", test_requested_batch), &
                   new_unittest("direct where the counts say so", test_direct), &
                   new_unittest("direct left out: half when its working set fits, else assembled", test_no_direct)]
   end subroutine collect_check_rccsd_ladder_select

   subroutine test_big_device(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, 80_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 24, v 660, naux 1452 on 80 GB takes the half form")
   end subroutine test_big_device

   subroutine test_small_device(error)
      type(error_type), allocatable, intent(out) :: error
      ! the working set at d_batch 1 is 14.3 GB here (it fits up to 28.6 GB free): 24 GB free is too little for the half-of-free rule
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

   subroutine test_requested_batch(error)
      !! The plan `init` allocates has the caller's batches (d_batch is capped at 3 here by the default-integer index:
      !! 2^31/(2 v^3 + 2 o^2 v)): at 40 GB free, half of it is 20 GB, and the working set is 14.3 GB at d_batch 1,
      !! 18.9 GB at 2, 23.5 GB at 3 and 8 (capped to 3), and about 31 GB with virtual_batch 200
      type(error_type), allocatable, intent(out) :: error
      integer(int64), parameter :: FREE = 40_int64*GB

      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, d_batch=0) == RCCSD_LADDER_HALF, &
                 "d_batch 0 (planned): half")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, d_batch=2) == RCCSD_LADDER_HALF, &
                 "d_batch 2 (18.9 GB) still fits half of 40 GB")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, d_batch=3) == RCCSD_LADDER_ASSEMBLED, &
                 "d_batch 3 (23.5 GB) is over half of 40 GB: assembled")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, d_batch=8) == RCCSD_LADDER_ASSEMBLED, &
                 "d_batch 8 (capped to 3): assembled")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, virtual_batch=200) == RCCSD_LADDER_ASSEMBLED, &
                 "virtual_batch 200 (about 31 GB): assembled")
   end subroutine test_requested_batch

   subroutine test_direct(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, rccsd_ladder_auto_form(2, 400, 600, 0_int64, 80_int64*GB) == RCCSD_LADDER_DIRECT, &
                 "v far above 2 o^2: direct")
   end subroutine test_direct

   subroutine test_no_direct(error)
      !! The choice `init` makes when the direct form's work arrays do not fit. o 5, v 265, naux 705 prefers direct
      !! (v above 2 naux o^2 / (naux + o^2), about 48); one d of the half form (0.3 GB) is within the sizing value,
      !! and its working set at the planned d_batch is over 1.5 GB
      type(error_type), allocatable, intent(out) :: error

      call check(error, rccsd_ladder_auto_form(5, 265, 705, 0_int64, 80_int64*GB) == RCCSD_LADDER_DIRECT, &
                 "o 5, v 265 takes the direct form by the counts")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(5, 265, 705, 0_int64, 80_int64*GB, no_direct=.true.) == RCCSD_LADDER_HALF, &
                 "direct left out on 80 GB: the half form, not the assembled one")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(5, 265, 705, 0_int64, -1_int64, no_direct=.true.) == RCCSD_LADDER_HALF, &
                 "direct left out, free memory unknown: the sizing value decides, half")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(5, 265, 705, 0_int64, 1_int64*GB, no_direct=.true.) == &
                 RCCSD_LADDER_ASSEMBLED, "direct left out with 1 GB free: the half form's working set does not fit, assembled")
      if (allocated(error)) return
      ! the (H2O)6 aug-cc-pVQZ shape that made the fallback: assembled on what a GH200 has left, half on a larger device
      call check(error, rccsd_ladder_auto_form(24, 1002, 1968, 0_int64, 40_int64*GB, no_direct=.true.) == &
                 RCCSD_LADDER_ASSEMBLED, "o 24, v 1002 with 40 GB free: assembled")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(24, 1002, 1968, 0_int64, 400_int64*GB, no_direct=.true.) == &
                 RCCSD_LADDER_HALF, "o 24, v 1002 with 400 GB free: half")
   end subroutine test_no_direct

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
