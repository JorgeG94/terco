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
   !! The c tile: at o = 28, v = 1002, naux = 2300 one d is 16.1 GB (C + W2) and the untiled working set 47.8 GB, over
   !! half of an 80 GB device, so the half form was refused there. Tiled, C + W2 hold v^2 c_tile d_batch, 2.7 GB at
   !! the half budget (c_tile 166), and the working set is 34.4 GB: AUTO takes the half form. (o 24 at that v and
   !! naux is the direct form on the counts, v above 2 naux o^2 / (naux + o^2) = 921.) At o = 40, v = 1200,
   !! naux = 3000 the fixed arrays (bt, taut, ovov pack) alone are over half of 80 GB: still assembled.
   !!
   use pic_types, only: int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_rccsd_ladder, only: rccsd_ladder_auto_form, rccsd_ladder_half_plan, RCCSD_LADDER_ASSEMBLED, &
                               RCCSD_LADDER_DIRECT, RCCSD_LADDER_HALF, trc_rccsd_ladder_options_t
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
                   new_unittest("c tile lets the half form fit at v 1002", test_tiled), &
                   new_unittest("direct where the counts say so", test_direct)]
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

   subroutine test_tiled(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: ct, db
      call check(error, rccsd_ladder_auto_form(28, 1002, 2300, 0_int64, 80_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 28, v 1002, naux 2300 on 80 GB: half with the c tile (34.4 GB; 47.8 GB untiled)")
      if (allocated(error)) return
      ! bt (18.5 GB) is over a quarter of 60 GB, so it is formed in place of b_vv and the plan is 34.4 - 18.5 = 15.9 GB,
      ! under half of 60 GB (it was refused for the 18.5 GB that in place frees)
      call check(error, rccsd_ladder_auto_form(28, 1002, 2300, 0_int64, 60_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 28, v 1002, naux 2300 on 60 GB: bt in place, 15.9 GB is under half: half")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(28, 1002, 2300, 0_int64, 30_int64*GB) == RCCSD_LADDER_ASSEMBLED, &
                 "o 28, v 1002, naux 2300 on 30 GB: even in place the plan is over half: assembled")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(28, 1002, 2300, 0_int64, 80_int64*GB, c_tile=1002) == RCCSD_LADDER_ASSEMBLED, &
                 "c_tile = v is untiled again (47.8 GB): assembled")
      if (allocated(error)) return
      ! (2 v^2 + 2 o^2) v is above 2^31 - 1 from v 1024 at o 28: the untiled plan has no d_batch, and must not "fit"
      call check(error, rccsd_ladder_auto_form(28, 1030, 2300, 0_int64, 80_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 28, v 1030, naux 2300 on 80 GB: half, tiled")
      if (allocated(error)) return
      ! a requested d_batch, an explicit budget of one whole d, and a forced half form with a budget just under one d
      ! at v 1100 used to plan a tile above what an index holds per d (d_batch 0): they tile
      ! (d_batch requested: untiled up to the index cap, 1010 rows, 50 GB: over half of 80 GB, so assembled, not a
      ! half plan that `init` refuses)
      call check(error, rccsd_ladder_auto_form(28, 1030, 2300, 0_int64, 80_int64*GB, d_batch=1) == RCCSD_LADDER_ASSEMBLED, &
                 "o 28, v 1030, d_batch 1 requested: its working set is over half of 80 GB: assembled")
      if (allocated(error)) return
      call rccsd_ladder_plan_with(28, 1030, 2300, 0_int64, 1, 80_int64*GB, ct, db)
      call check(error, ct < 1030 .and. db >= 1, "d_batch 1 at v 1030 tiles: "//to_string(ct)//", "//to_string(db))
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(28, 1030, 2300, 40_int64*GB, 0_int64) == RCCSD_LADDER_HALF, &
                 "o 28, v 1030, a 40 GB budget holds one d: half")
      if (allocated(error)) return
      call rccsd_ladder_plan_with(28, 1030, 2300, 40_int64*GB, 0, 0_int64, ct, db)
      call check(error, ct < 1030 .and. db >= 1, "a 40 GB budget at v 1030 tiles: "//to_string(ct)//", "//to_string(db))
      if (allocated(error)) return
      call rccsd_ladder_plan_with(28, 1100, 2300, 21_int64*GB, 0, 0_int64, ct, db)
      call check(error, ct < 1100 .and. db >= 1, "a 21 GB budget at v 1100 tiles: "//to_string(ct)//", "//to_string(db))
      if (allocated(error)) return
      call rccsd_ladder_half_plan(28, 1030, 2300, 80_int64*GB, ct, db)
      call check(error, ct < 1030 .and. ct >= 1 .and. db >= 1, "v 1030 plans a tile and a d_batch: "//to_string(ct)//", "// &
                 to_string(db))
      if (allocated(error)) return
      call rccsd_ladder_half_plan(28, 1002, 2300, 80_int64*GB, ct, db)
      call check(error, ct > 166 .and. ct < 1002 .and. db >= 1, &
                 "v 1002 on 80 GB: a tile above the default budget's 166 rows, from the free memory: "//to_string(ct))
      if (allocated(error)) return
      ! direct 2 naux o^2 v^3 = 2.67e15 MAC against the half form's (naux + o^2) v^4 / 2 = 1.45e15: half (measured at
      ! naux 1968 on one rank: 4.56 PFLOP of direct per iteration against 2.58 of the half form)
      call check(error, rccsd_ladder_auto_form(24, 1002, 2300, 0_int64, 80_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 24, v 1002, naux 2300 on 80 GB: half, fewer multiply-adds than direct")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(40, 1200, 3000, 0_int64, 80_int64*GB) == RCCSD_LADDER_ASSEMBLED, &
                 "o 40, v 1200, naux 3000 on 80 GB: the fixed arrays alone are over half: assembled")
   end subroutine test_tiled

   subroutine rccsd_ladder_plan_with(no, nv, naux, budget, d_batch, free, ct, db)
      !! The half plan with the caller's budget and d_batch
      use trc_rccsd_ladder, only: rccsd_ladder_half_plan_options
      integer, intent(in) :: no, nv, naux, d_batch
      integer(int64), intent(in) :: budget, free
      integer, intent(out) :: ct, db
      type(trc_rccsd_ladder_options_t) :: opts

      opts%budget_bytes = budget
      opts%d_batch = d_batch
      call rccsd_ladder_half_plan_options(no, nv, naux, opts, free, ct, db)
   end subroutine rccsd_ladder_plan_with

   subroutine test_direct(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, rccsd_ladder_auto_form(2, 400, 600, 0_int64, 80_int64*GB) == RCCSD_LADDER_DIRECT, &
                 "v far above 2 o^2: direct")
      if (allocated(error)) return
      ! the crossover of direct and half is v = 4 naux o^2 / (naux + o^2) = 364 at o 10, naux 1000 (direct against
      ! assembled alone gave 181): half below it, direct above, both fitting
      call check(error, rccsd_ladder_auto_form(10, 300, 1000, 0_int64, 80_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 10, v 300, naux 1000: between 2 o^2 and 4 o^2, half")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(10, 450, 1000, 0_int64, 80_int64*GB) == RCCSD_LADDER_DIRECT, &
                 "o 10, v 450, naux 1000: above 4 o^2, direct")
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
