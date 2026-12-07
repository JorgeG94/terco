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
   !! half of an 80 GB device, so the half form was refused there. Tiled, C + W2 hold v^2 c_tile d_batch and the dressed
   !! factor lives in tiles (ctile, btd), 21.5 GB in all at 80 GB free (never more than the plan with bt formed in
   !! place needed): AUTO takes the half form. (o 24 at that v and
   !! naux is the direct form on the counts, v above 2 naux o^2 / (naux + o^2) = 921.) At o = 40, v = 1200,
   !! naux = 3000 the fixed arrays (bt, taut, ovov pack) alone are over half of 80 GB: still assembled.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_rccsd_ladder, only: rccsd_ladder_auto_form, rccsd_ladder_half_plan, rccsd_ladder_half_plan_bytes, &
                               RCCSD_LADDER_ASSEMBLED, RCCSD_LADDER_DIRECT, RCCSD_LADDER_HALF, trc_rccsd_ladder_options_t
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
                   new_unittest("direct where the counts say so", test_direct), &
                   new_unittest("tiled plan never needs more than the old in-place plan", test_planned_bytes), &
                   new_unittest("a caller's d_block is part of the plan AUTO tests", test_caller_block), &
                   new_unittest("direct left out: half when its working set fits, else assembled", test_no_direct)]
   end subroutine collect_check_rccsd_ladder_select

   subroutine test_big_device(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, 80_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 24, v 660, naux 1452 on 80 GB takes the half form")
   end subroutine test_big_device

   subroutine test_small_device(error)
      type(error_type), allocatable, intent(out) :: error
      ! the untiled working set at d_batch 1 is 14.3 GB here (it fits up to 28.6 GB free). Below that the plan is tiled, and a
      ! tiled plan holds no whole bt: it needs no more than the old plan did without it (about 7.4 GB), so the half form still
      ! fits 24 GB free (half of it is 12 GB) and is only refused where even that is more than half of the free memory
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, 24_int64*GB) == RCCSD_LADDER_HALF, &
                 "24 GB free: the untiled 14.3 GB does not fit but a tiled plan does: half")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, 10_int64*GB) == RCCSD_LADDER_ASSEMBLED, &
                 "10 GB free is too small for any half plan: assembled")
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

      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, requested=trc_rccsd_ladder_options_t(d_batch=0)) == RCCSD_LADDER_HALF, &
                 "d_batch 0 (planned): half")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, requested=trc_rccsd_ladder_options_t(d_batch=2)) == RCCSD_LADDER_HALF, &
                 "d_batch 2 (18.9 GB) still fits half of 40 GB")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, requested=trc_rccsd_ladder_options_t(d_batch=3)) == RCCSD_LADDER_ASSEMBLED, &
                 "d_batch 3 (23.5 GB) is over half of 40 GB: assembled")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, requested=trc_rccsd_ladder_options_t(d_batch=8)) == RCCSD_LADDER_ASSEMBLED, &
                 "d_batch 8 (capped to 3): assembled")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(NO, NV, NAUX, 0_int64, FREE, requested=trc_rccsd_ladder_options_t(virtual_batch=200)) == RCCSD_LADDER_ASSEMBLED, &
                 "virtual_batch 200 (about 31 GB): assembled")
   end subroutine test_requested_batch

   subroutine test_tiled(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: ct, db
      call check(error, rccsd_ladder_auto_form(28, 1002, 2300, 0_int64, 80_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 28, v 1002, naux 2300 on 80 GB: half with the c tile (21.5 GB; 47.8 GB untiled)")
      if (allocated(error)) return
      ! the tiled plan holds ctile and btd and no whole bt (it needs what the plan with bt formed in place did, 21.5 GB here,
      ! not the 34.4 GB the plan with bt held), so 60 GB free (half: 30 GB) takes it too; 30 GB (15 GB) does not
      call check(error, rccsd_ladder_auto_form(28, 1002, 2300, 0_int64, 60_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 28, v 1002, naux 2300 on 60 GB: the tiled plan (about 20 GB) is under half: half")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(28, 1002, 2300, 0_int64, 30_int64*GB) == RCCSD_LADDER_ASSEMBLED, &
                 "o 28, v 1002, naux 2300 on 30 GB: even the tiled plan is over half: assembled")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(28, 1002, 2300, 0_int64, 80_int64*GB, requested=trc_rccsd_ladder_options_t(c_tile=1002)) == RCCSD_LADDER_ASSEMBLED, &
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
      call check(error, rccsd_ladder_auto_form(28, 1030, 2300, 0_int64, 80_int64*GB, requested=trc_rccsd_ladder_options_t(d_batch=1)) == RCCSD_LADDER_ASSEMBLED, &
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
      ! the free memory (not the half budget) sizes this tile, which holds ctile and btd as well as C and W2: 156 rows,
      ! against the 166 of the half budget alone with no dressed buffers; the plan needs what the old in-place plan did
      call check(error, ct > 100 .and. ct < 1002 .and. db >= 1, &
                 "v 1002 on 80 GB: a tile from the free memory, with its dressed buffers inside the old plan's bytes: "// &
                 to_string(ct))
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(24, 1002, 2300, 0_int64, 80_int64*GB) == RCCSD_LADDER_DIRECT, &
                 "o 24, v 1002, naux 2300: direct on the counts")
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

   pure function old_plan_batch(budget, item, upper) result(n)
      !! faedfa9d's `plan_batch` for a requested size of 0: as many items as `budget` bytes hold, within an index
      integer(int64), intent(in) :: budget, item
      integer, intent(in) :: upper
      integer(int64) :: n

      n = min(int(huge(0), int64)/max(item, 1_int64), max(1_int64, budget/(8_int64*max(item, 1_int64))), int(upper, int64))
   end function old_plan_batch

   pure function old_work_bytes(no, nv, naux, ct, db, vb, with_bt) result(bytes)
      !! faedfa9d's `work_bytes` of the half form, with or without its bt (`bt_in_place` leaves it out)
      integer, intent(in) :: no, nv, naux, ct, db, vb
      logical, intent(in) :: with_bt
      integer(int64) :: bytes

      integer(int64) :: o2, v2, ncol

      o2 = int(no, int64)*no
      v2 = int(nv, int64)*nv
      ncol = int(ct, int64)*db
      if (ct >= nv) ncol = int(db, int64)*nv - (int(db, int64)*(db - 1))/2
      bytes = 8_int64*(o2*v2 + (no*v2 + o2*no + o2*nv)*vb) + &
              8_int64*(v2*ct*db + (v2 + 2_int64*o2)*ncol + o2*v2 + o2*o2 + o2*no*nv)
      if (with_bt) bytes = bytes + 8_int64*v2*naux
   end function old_work_bytes

   function old_inplace_bytes(no, nv, naux, free) result(bytes)
      !! The bytes the half form needed at these inputs in faedfa9d with the dressed factor formed IN PLACE of b_vv
      !! (`bt_in_place`, no bt array): its `half_plan` for default options (the tile from the half budget, or from DIRECT_FREE_FRACTION
      !! of the free memory with the whole bt counted), then `work_bytes` without bt. Written out from that code.
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(in) :: free
      integer(int64) :: bytes

      integer(int64), parameter :: HALF_BUDGET = 2684354560_int64, BUDGET = 536870912_int64
      integer(int64) :: item_c, o2, v2, rows
      integer :: ct, db, vb, d1
      real(dp) :: limit

      o2 = int(no, int64)*no
      v2 = int(nv, int64)*nv
      item_c = 2_int64*v2 + 2_int64*o2
      vb = int(old_plan_batch(BUDGET, int(no, int64)*v2 + o2*no + o2*nv, nv))
      if (8_int64*item_c*nv <= HALF_BUDGET) then
         ct = nv
      else
         ct = int(max(1_int64, min(int(nv, int64), HALF_BUDGET/(8_int64*item_c))))
         if (free > 0) then
            d1 = int(old_plan_batch(HALF_BUDGET, item_c*nv, nv))
            limit = 0.5_dp*real(free, dp)
            if (d1 >= 1 .and. real(old_work_bytes(no, nv, naux, nv, d1, vb, .true.), dp) <= limit) then
               ct = nv
            else if (real(old_work_bytes(no, nv, naux, 1, 1, vb, .true.), dp) <= limit) then
               rows = 1_int64 + int((limit - real(old_work_bytes(no, nv, naux, 1, 1, vb, .true.), dp))/ &
                                    real(8_int64*item_c, dp), int64)
               rows = min(rows, int(nv, int64), int(huge(0), int64)/item_c)
               ct = int(max(int(ct, int64), rows))
            end if
         end if
      end if
      ct = int(max(1_int64, min(int(ct, int64), int(huge(0), int64)/item_c)))
      db = int(old_plan_batch(HALF_BUDGET, item_c*ct, nv))
      bytes = old_work_bytes(no, nv, naux, ct, db, vb, .false.)
   end function old_inplace_bytes

   subroutine test_planned_bytes(error)
      !! The tiled plan holds ctile and btd and no whole bt: it must never need more than the old plan with bt formed in place
      !! of b_vv needed at the same inputs (`old_inplace_bytes`, from faedfa9d's formulas). The cases: the A100 80 GB
      !! case of the review (o 24, v 1002, naux 2300 on 55 GB, where the old plan was in place and held 12.4 GB, and the
      !! planner without a memory-aware d_block 32.7 GB), and o 28 on 80 and 40 GB. The 40 GB case has the untiled
      !! working set far above half of it: tiled.
      type(error_type), allocatable, intent(out) :: error
      integer :: nos(3), k
      integer(int64) :: frees(3), got, old
      integer :: ct, db, dblk

      nos = [24, 28, 28]
      frees = [55_int64*GB, 80_int64*GB, 40_int64*GB]
      do k = 1, 3
         got = rccsd_ladder_half_plan_bytes(nos(k), 1002, 2300, trc_rccsd_ladder_options_t(), frees(k))
         old = old_inplace_bytes(nos(k), 1002, 2300, frees(k))
         call rccsd_ladder_half_plan(nos(k), 1002, 2300, frees(k), ct, db, dblk)
         call check(error, got <= old, "o "//to_string(nos(k))//", v 1002, naux 2300 on "//to_string(frees(k)/GB)// &
                    " GB: planned "//to_string(real(got, dp)/1.0e9_dp, "f0.2")//" GB (tile "//to_string(ct)//", block "// &
                    to_string(dblk)//", d_batch "//to_string(db)//") against the old in-place plan "// &
                    to_string(real(old, dp)/1.0e9_dp, "f0.2")//" GB")
         if (allocated(error)) return
         call check(error, ct < 1002 .and. dblk == ct .and. ct >= 1, "tiled, with d_block = c_tile: "//to_string(ct)//", "// &
                    to_string(dblk))
         if (allocated(error)) return
      end do
   end subroutine test_planned_bytes

   subroutine test_caller_block(error)
      !! `rccsd_ladder_auto_form` plans with the caller's d_block, as `lscratch_init` does: a block of one d is a plan,
      !! and its working set (not the whole range's) is what is tested against half of the free memory
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: opts
      integer(int64) :: whole, one

      call check(error, rccsd_ladder_auto_form(28, 1002, 2300, 0_int64, 80_int64*GB, requested=trc_rccsd_ladder_options_t(d_block=1)) == RCCSD_LADDER_HALF, &
                 "o 28, v 1002, naux 2300 on 80 GB with d_block 1: half")
      if (allocated(error)) return
      opts%c_tile = 100
      whole = rccsd_ladder_half_plan_bytes(28, 1002, 2300, opts, 80_int64*GB)
      opts%d_block = 1
      one = rccsd_ladder_half_plan_bytes(28, 1002, 2300, opts, 80_int64*GB)
      call check(error, whole - one == 8_int64*1002*(100 - 1)*2300, "c_tile 100: d_block 1 holds 99 rows of btd less than "// &
                 "d_block = c_tile: "//to_string(whole - one)//" bytes")
      if (allocated(error)) return
      ! a half form whose single row of (vv|P) has no index is never taken
      call check(error, rccsd_ladder_auto_form(2, 40000, 60000, 0_int64, 80_int64*GB) /= RCCSD_LADDER_HALF, &
                 "v naux above 2^31 - 1: no half form")
      if (allocated(error)) return
      ! v^2 naux above 2^31 - 1 made AUTO refuse the half form at v 600, naux 6000 on 60 GB: a tiled plan fits it
      call check(error, rccsd_ladder_auto_form(25, 600, 6000, 0_int64, 60_int64*GB) == RCCSD_LADDER_HALF, &
                 "o 25, v 600, naux 6000 on 60 GB (v^2 naux = 2.2e9): half, tiled")
   end subroutine test_caller_block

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
      ! the (H2O)6 aug-cc-pVQZ shape that made the fallback. The c-tiled half plan holds 12.4 GB there (the untiled one
      ! that this was first written against, over 20 GB), so 40 GB free takes the half form and the boundary is at 25 GB:
      ! assembled on 20 GB, half on 40 GB and on a larger device
      call check(error, rccsd_ladder_auto_form(24, 1002, 1968, 0_int64, 20_int64*GB, no_direct=.true.) == &
                 RCCSD_LADDER_ASSEMBLED, "o 24, v 1002 with 20 GB free: assembled")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(24, 1002, 1968, 0_int64, 40_int64*GB, no_direct=.true.) == &
                 RCCSD_LADDER_HALF, "o 24, v 1002 with 40 GB free: the tiled half form fits")
      if (allocated(error)) return
      ! the GH200 that PR #320 was made for: the direct form needs 14.3 GB, over half of the 10 GB it had left (5.0 GB),
      ! and the half form's 12.4 GB is over the same half: assembled
      call check(error, rccsd_ladder_auto_form(24, 1002, 1968, 0_int64, 10_int64*GB, no_direct=.true.) == &
                 RCCSD_LADDER_ASSEMBLED, "o 24, v 1002 with 10 GB free (the GH200 case): assembled")
      if (allocated(error)) return
      ! a caller's budget sets the dressing's batch of virtuals as `init` plans it: with 20 GB it is 101 virtuals, 58.3 GB
      ! of plan in all (41.7 GB if the default budget's batch of 2 were counted), so half of 100 GB does not hold it and
      ! half of 130 GB does
      call check(error, rccsd_ladder_auto_form(24, 1002, 1968, 20_int64*GB, 100_int64*GB, no_direct=.true.) == &
                 RCCSD_LADDER_ASSEMBLED, "o 24, v 1002, budget 20 GB, 100 GB free: the batch of the budget counts: assembled")
      if (allocated(error)) return
      call check(error, rccsd_ladder_auto_form(24, 1002, 1968, 20_int64*GB, 130_int64*GB, no_direct=.true.) == &
                 RCCSD_LADDER_HALF, "o 24, v 1002, budget 20 GB, 130 GB free: half")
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
