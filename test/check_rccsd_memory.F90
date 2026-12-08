module check_rccsd_memory_suite
   !!
   !! A RI-CCSD(T) run whose arrays do not fit on the device is REFUSED, with a message that names the allocation and the
   !! bytes it needs and the bytes free, instead of aborting inside the runtime (trc_device_memory). A host build has no
   !! device, so the free memory is capped by the test hook (`device_free_cap` of the CCSD and (T) options, or
   !! `device_memory_set_cap` for a type used on its own); every case below is a size check that the host build
   !! cannot otherwise reach.
   !!
   !! COVERAGE. The refusals of the integral build, of each type's `init` (called directly) and of the (T) are reached;
   !! the driver's forwarding of a LATER stage's refusal (`stages_setup`, `follower_amps`) is not, because the ints build is
   !! the largest stage and one static cap cannot pass it and refuse a later one.
   !!
   !! Water, cc-pVDZ with cc-pVDZ-RIFIT, frozen core 1 (o = 4, v = 19), the molecule and SCF of the other RI-CCSD checks.
   !!
   !! Cases:
   !!   1 `trc_rccsd_solve` with a cap of 1000 bytes: refused with the integral build's message, every type empty; the
   !!     same state then runs without the cap
   !!   2 the W scratch: refused one byte below the bytes it maps (3 o^2 v^2 + max(o,v) o naux doubles, formed here from
   !!     the sizes), accepted at that many, nothing allocated after the refusal. This is the allocation that aborted a
   !!     V100 at caffeine cc-pVTZ
   !!   3 the amplitudes, and the DIIS history: refused, empty; the history on the host fits where the one on the device
   !!     does not
   !!   4 the amplitude update (`init` of everything the iteration holds): refused at the ladder scratch, after the earlier parts are mapped, and every part released
   !!   5 (T): the converged CCSD, then `rccsd_triples_finish` with a cap below the scratch of the occupied-driven routine
   !!     and of the tiled one: the failure is the (T)'s, naming its scratch, the CCSD result is as it was and has_triples
   !!     is false; the tiled routine's dense (ia|bc) block is refused after a scratch that fit; with the cap lifted the
   !!     same state runs (T) and agrees with the host reference
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_set_cap
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t, rccsd_ints_peak_bytes, rccsd_ints_ledger_peak
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_scratch_t, rccsd_inter_build_tau
   use trc_rccsd_w, only: trc_rccsd_wscratch_t
   use trc_rccsd_diis, only: trc_rccsd_diis_t, rccsd_diis_packed_len
   use trc_rccsd_update, only: trc_rccsd_update_t, rccsd_update_tile_report, TILE_FREE_FRACTION
   use trc_rccsd_ladder, only: trc_rccsd_ladder_options_t, RCCSD_LADDER_HALF, rccsd_ladder_owned_plan
   use trc_rccsd_ledger, only: trc_rccsd_ledger_item_t, trc_rccsd_ledger_spec_t, trc_rccsd_ledger_t, rccsd_ledger_slab, &
                                rccsd_ledger_refusal_advice, rccsd_ledger_fits, rccsd_ledger_rank_need, RCCSD_LEDGER_MAX
   use trc_rccsd_layout, only: trc_rccsd_split_t, trc_rccsd_layout_t, trc_rccsd_dslab_t, rccsd_layout_min_slab_ranks
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve, rccsd_driver_gather_verdict, rccsd_driver_apply_cap
   use trc_rccsd_triples, only: trc_rccsd_triples_options_t, rccsd_triples_finish, RCCSD_TRIPLES_DEVICE_ABC, &
                                RCCSD_TRIPLES_DEVICE_IJK
   use rccsd_test_support, only: MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_memory

   integer, parameter :: WATER = 1
   logical :: computed = .false.
   type(trc_basis_t) :: bas, aux
   type(trc_pairlist_t) :: pl
   type(trc_scf_result_t) :: res
   type(trc_linalg_t) :: la
   integer :: nocc = 0

contains

   subroutine collect_check_rccsd_memory(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("solve refused: the integral blocks do not fit", test_solve_refused), &
                  new_unittest("integral build: the peak formula is the bytes it allocates, whole and streamed", test_build_peak), &
                  new_unittest("owned ladder plan: the free-memory cap on the tile arrays", test_owned_tile_cap), &
                  new_unittest("owned ladder plan: the agreed tile leaves the reserve of the free memory", test_tile_headroom), &
                  new_unittest("the converged t2 is gathered only where the whole arrays can be used and held", test_gather_verdict), &
                  new_unittest("an agreed cap of 0 leaves the caller's tile cap", test_apply_cap), &
                  new_unittest("slab refusal: the advice names the dominating items", test_refusal_advice), &
                  new_unittest("slab refusal: init accepts the advised rank count and refuses one fewer", test_advice_by_init), &
                  new_unittest("slab route: the integral slabs are the peak formula's and the ledger's items", test_own_ints_ledger), &
                  new_unittest("W scratch: refused one byte short, accepted at its size", test_w_scratch), &
                  new_unittest("amplitudes and DIIS history: refused, the host history fits", test_amps_diis), &
                  new_unittest("segmented DIIS history: the staged segments are part of the request", test_diis_segment), &
                  new_unittest("update: refused, every part released", test_update), &
                  new_unittest("slab route: init holds the ledger, refused one byte short, none of the whole form", test_update_slab_route), &
                  new_unittest("slab route: a slab above 2^31-1 elements is refused by init, naming the ranks", test_slab_limit), &
                  new_unittest("follower: tau-only scratch, same tau", test_follower_scratch), &
                  new_unittest("(T): refused, the CCSD result kept, runs once the cap is lifted", test_triples) &
                  ]
   end subroutine collect_check_rccsd_memory

   subroutine test_owned_tile_cap(error)
      !! The owned ladder's plan at heme-CO's sizes (o 130, v 858, naux 4431, 16 columns): the dressed tile and the visiting panel
      !! take OWNED_TILE_SHARE half budgets (~10 GiB) when nothing is said, at most `tile_cap_bytes` when it is, never fewer than
      !! one row, and an explicit c_tile or budget wins over it
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: opts
      integer, parameter :: NO = 130, NV = 858, NAUX = 4431, NC = 16
      integer(int64) :: row
      integer :: ct0, ct1, ct2, db

      row = 8_int64*NV*(NAUX + int(NO, int64)*NO)
      call rccsd_ladder_owned_plan(NO, NV, NAUX, NC, opts, ct0, db)
      call check(error, ct0 > 4 .and. ct0*row <= 11_int64*1073741824_int64, "the default tile is ~10 GiB: "//to_string(ct0)//" rows")
      if (allocated(error)) return
      opts%tile_cap_bytes = 3_int64*row + row/2
      call rccsd_ladder_owned_plan(NO, NV, NAUX, NC, opts, ct1, db)
      call check(error, ct1 == 3, "a cap of 3.5 rows gives 3 rows, got "//to_string(ct1))
      if (allocated(error)) return
      opts%tile_cap_bytes = 1_int64
      call rccsd_ladder_owned_plan(NO, NV, NAUX, NC, opts, ct1, db)
      call check(error, ct1 == 1, "a cap below one row gives one row")
      if (allocated(error)) return
      opts%tile_cap_bytes = 1000_int64*row
      call rccsd_ladder_owned_plan(NO, NV, NAUX, NC, opts, ct1, db)
      call check(error, ct1 == ct0, "a cap above the default share changes nothing")
      if (allocated(error)) return
      opts%tile_cap_bytes = 2_int64*row
      opts%c_tile = 5
      call rccsd_ladder_owned_plan(NO, NV, NAUX, NC, opts, ct2, db)
      call check(error, ct2 == 5, "an explicit c_tile wins over the cap")
      if (allocated(error)) return
      opts%c_tile = 0
      opts%budget_bytes = 536870912_int64
      call rccsd_ladder_owned_plan(NO, NV, NAUX, NC, opts, ct2, db)
      opts%tile_cap_bytes = 0
      call rccsd_ladder_owned_plan(NO, NV, NAUX, NC, opts, ct1, db)
      call check(error, ct1 == ct2, "an explicit budget wins over the cap")
   end subroutine test_owned_tile_cap

   subroutine test_gather_verdict(error)
      !! `rccsd_driver_gather_verdict`: no gather where o^2 v^2 passes 2^31-1 (both targets: heme-CO and the uracil dimer, whatever the
      !! memory), none where the node's available memory does not hold its ranks' copies of t2, (ia|jb) and (ij|ka), yes where
      !! it does or where the memory is unknown
      type(error_type), allocatable, intent(out) :: error
      integer(int64), parameter :: HUGE_MEM = 100_int64*1000000000000_int64

      call check(error, rccsd_driver_gather_verdict(130, 858, 4, HUGE_MEM) == 1, "heme-CO: the whole arrays pass 2^31-1")
      if (allocated(error)) return
      call check(error, rccsd_driver_gather_verdict(42, 1590, 1, HUGE_MEM) == 1, "the uracil dimer: the whole arrays pass 2^31-1")
      if (allocated(error)) return
      ! o 20 v 100: 8 (2 o^2 v^2 + o^3 v) = 70.4 MB per rank
      call check(error, rccsd_driver_gather_verdict(20, 100, 4, 400_int64*1000000_int64) == 0, "4 ranks fit 400 MB (80% = 320 MB)")
      if (allocated(error)) return
      call check(error, rccsd_driver_gather_verdict(20, 100, 4, 300_int64*1000000_int64) == 2, "4 ranks (282 MB) do not fit 300 MB (80% = 240 MB)")
      if (allocated(error)) return
      call check(error, rccsd_driver_gather_verdict(20, 100, 4, -1_int64) == 0, "unknown host memory does not refuse")
   end subroutine test_gather_verdict

   subroutine test_apply_cap(error)
      !! `rccsd_driver_apply_cap`: an agreed cap replaces the ladder's; 0 (host build, chosen tile or budget) keeps the caller's
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: lopts

      lopts%tile_cap_bytes = 777_int64
      call rccsd_driver_apply_cap(lopts, 0_int64)
      call check(error, lopts%tile_cap_bytes == 777_int64, "an agreed cap of 0 keeps the caller's cap")
      if (allocated(error)) return
      call rccsd_driver_apply_cap(lopts, 1234_int64)
      call check(error, lopts%tile_cap_bytes == 1234_int64, "an agreed cap replaces it")
   end subroutine test_apply_cap

   subroutine test_tile_headroom(error)
      !! The tile the ranks agree on (`rccsd_update_tile_report`) leaves the rest of the free memory to what no ledger item
      !! holds: at both targets, on a 40 GiB device, the ledger of the capped plan plus the free reserve is within the free
      !! bytes, whatever the rank count that fits, and the planned tile is no more than the offer
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: lopts, capped
      type(trc_rccsd_ledger_spec_t) :: spec
      type(trc_rccsd_ledger_t) :: led, led0
      integer, parameter :: SIZES(3, 4) = reshape([130, 858, 4431, 130, 858, 4431, 42, 1590, 3328, 42, 1590, 3328], [3, 4])
      integer, parameter :: RANKS(4) = [64, 128, 16, 64]
      integer(int64), parameter :: FREE = 40_int64*1073741824_int64
      integer(int64) :: remainder
      real(dp) :: offer
      integer :: k, ct, db, bound, ran

      lopts%form = RCCSD_LADDER_HALF
      bound = 0
      ran = 0
      do k = 1, 4
         spec = trc_rccsd_ledger_spec_t(no=SIZES(1, k), nv=SIZES(2, k), naux=SIZES(3, k), nranks=RANKS(k), rank=0, &
                                        ints_own=.true., ladder=lopts)
         call rccsd_ledger_slab(spec, led0)
         remainder = FREE - (led0%total + led0%late - led0%tile_bytes)
         if (remainder <= 0) cycle
         ran = ran + 1
         offer = rccsd_update_tile_report(SIZES(1, k), SIZES(2, k), SIZES(3, k), .true., lopts, 0, RANKS(k), FREE)
         call check(error, abs(offer - TILE_FREE_FRACTION*real(remainder, dp)) < 1.0_dp, "the offer is the fraction of the remainder")
         if (allocated(error)) return
         capped = lopts
         capped%tile_cap_bytes = max(1_int64, int(offer, int64))
         spec%ladder = capped
         call rccsd_ledger_slab(spec, led)
         call rccsd_ladder_owned_plan(SIZES(1, k), SIZES(2, k), SIZES(3, k), 1, capped, ct, db)
         ! the cap binds where the default tile is above the offer: the plan is then cut (not vacuous)
         if (led0%tile_bytes > int(offer, int64)) then
            bound = bound + 1
            call check(error, led%tile_bytes < led0%tile_bytes .and. ct > 1, "a binding cap cuts the tile to the offer, not to a row")
            if (allocated(error)) return
         end if
         call check(error, led%tile_bytes <= int(offer, int64) .or. ct == 1, "the planned tile is within the offer")
         if (allocated(error)) return
         call check(error, FREE - (led%total + led%late) >= remainder - int(offer, int64) .or. ct == 1, &
                    "the reserve is left: "//to_string(FREE - (led%total + led%late))//" bytes free of "//to_string(remainder))
         if (allocated(error)) return
      end do
      call check(error, ran >= 3 .and. bound >= 1, "cases run ("//to_string(ran)//") and a binding cap among them ("// &
                 to_string(bound)//"): the loop is not vacuous")
      if (allocated(error)) return
      ! unknown device memory, and the caller's own tile: nothing to offer
      call check(error, rccsd_update_tile_report(130, 858, 4431, .true., lopts, 0, 64, -1_int64) == huge(0.0_dp), "unknown: none")
      if (allocated(error)) return
      capped = lopts
      capped%c_tile = 4
      call check(error, rccsd_update_tile_report(130, 858, 4431, .true., capped, 0, 64, FREE) == huge(0.0_dp), "c_tile: none")
   end subroutine test_tile_headroom

   subroutine test_refusal_advice(error)
      !! The advice of a ledger refusal at heme-CO's sizes: where the items that do not shrink with the ranks alone exceed the
      !! free memory no rank count is offered and a bigger device is, else the least rank count that fits is named; the
      !! largest items are named with their size and the ones ranks do not shrink are marked
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ledger_spec_t) :: spec
      type(trc_rccsd_ledger_t) :: led
      type(trc_rccsd_layout_t) :: lay
      character(len=:), allocatable :: text
      integer :: n
      integer(int64) :: gross
      logical :: lay_ok

      spec = trc_rccsd_ledger_spec_t(no=130, nv=858, naux=4431, nranks=64, rank=0, ints_own=.true.)
      ! the DIIS history's least device size (4 segments) is reserved by the fit check, not part of what the update holds
      call rccsd_ledger_slab(spec, led)
      call lay%init(130, 858, 64, lay_ok)
      n = ledger_index(led%items, led%n, "diis seg")
      call check(error, lay_ok .and. n > 0, "the ledger has the DIIS reserve")
      if (allocated(error)) return
      call check(error, led%items(n)%late .and. led%items(n)%bytes == 32_int64*lay%diis_len(0) .and. &
                 led%late == led%items(n)%bytes, "the reserve is 4 segments of the packed DIIS vector, and `late`")
      if (allocated(error)) return
      call check(error, sum(led%items(1:led%n)%bytes, mask=.not. led%items(1:led%n)%early .and. .not. led%items(1:led%n)%late) &
                 == led%total, "the reserve is not in the total the update holds")
      if (allocated(error)) return
      ! the items that do not shrink (n1 and n1p at their floor, the ladder's tile row and panel row, o^4) are 4.7 GB at these
      ! sizes since the o^3 v and o v naux arrays are own columns; with the integral slabs of the refusing rank added back (3.5 GB, they
      ! shrink with the ranks) 1 GB free is below them
      text = rccsd_ledger_refusal_advice(spec, 1_int64*1000000000_int64)
      call check(error, index(text, "does not shrink with the ranks") > 0 .and. index(text, "no number of ranks fits") > 0, &
                 "1 GB free: the fixed items alone are too big: "//text)
      if (allocated(error)) return
      text = rccsd_ledger_refusal_advice(spec, 20_int64*1000000000_int64)
      call check(error, index(text, "Use at least ") > 0, "20 GB free: a rank count is named: "//text)
      if (allocated(error)) return
      n = index(text, "Use at least ") + len("Use at least ")
      read (text(n:), *) n
      spec%nranks = n
      spec%ladder%c_tile = 1
      call rccsd_ledger_slab(spec, led)
      call check(error, led%ok .and. led%total + led%late <= 20_int64*1000000000_int64 .and. n > 64, &
                 "the named count "//to_string(n)//" fits with a one-row tile")
      if (allocated(error)) return
      ! the advised count fits by the ledger, counted as the search counts it (the early items of that count added to what the
      ! refusing rank measured, the one-row tile within the agreed fraction), and one fewer does not
      spec%nranks = 64
      spec%ladder%c_tile = 0
      call rccsd_ledger_slab(spec, led)
      gross = 20_int64*1000000000_int64 + led%early
      spec%nranks = n
      call check(error, rccsd_ledger_fits(spec, gross), "the advised count "//to_string(n)//" fits")
      if (allocated(error)) return
      spec%nranks = n - 1
      call check(error, .not. rccsd_ledger_fits(spec, gross), "one rank fewer ("//to_string(n - 1)//") does not fit")
   end subroutine test_refusal_advice

   subroutine test_advice_by_init(error)
      !! The advice of a refusal against `init` itself, at the water sizes: a free memory that the 2-rank slab form does not fit
      !! but the 3-rank one does (by `rccsd_ledger_rank_need` of its ranks), as the refusing rank measured it (after its own
      !! integral slabs). The count the advice names is accepted by `init` on every rank of it, each under the free memory its own
      !! integral slabs leave of the same device, and one rank fewer is refused by `init` on some rank
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_ladder_options_t) :: lopts
      type(trc_rccsd_ledger_spec_t) :: spec
      type(trc_rccsd_ledger_t) :: led
      character(len=:), allocatable :: text
      integer(int64) :: need, worst, gross, free
      integer :: n, r, k, refused
      logical :: ok

      call ensure_computed()
      call build_ints(ints)
      lopts%form = RCCSD_LADDER_HALF
      ! the most any rank of 3 needs, counted before its integral slabs
      worst = 0
      do r = 0, 2
         spec = trc_rccsd_ledger_spec_t(no=ints%no, nv=ints%nv, naux=ints%naux, nranks=3, rank=r, ints_own=ints%own_cols, &
                                        ladder=lopts)
         call rccsd_ledger_rank_need(spec, need, ok)
         call check(error, ok, "the ledger of rank "//to_string(r)//" of 3 is made")
         if (allocated(error)) return
         worst = max(worst, need)
      end do
      ! the refusing rank 0 of 2 measured that much, after its own integral slabs
      spec = trc_rccsd_ledger_spec_t(no=ints%no, nv=ints%nv, naux=ints%naux, nranks=2, rank=0, ints_own=ints%own_cols, ladder=lopts)
      call rccsd_ledger_slab(spec, led)
      free = worst - led%early
      text = rccsd_ledger_refusal_advice(spec, free)
      k = index(text, "Use at least ")
      call check(error, k > 0, "a rank count is advised: "//text)
      if (allocated(error)) return
      read (text(k + len("Use at least "):), *) n
      call check(error, n >= 3, "2 ranks do not fit and the advice is at least 3, not "//to_string(n))
      if (allocated(error)) return
      gross = free + led%early
      do k = 1, 2
         refused = 0
         do r = 0, n - merge(0, 1, k == 1) - 1
            ! k = 1: the advised count; k = 2: one fewer
            spec = trc_rccsd_ledger_spec_t(no=ints%no, nv=ints%nv, naux=ints%naux, nranks=n - k + 1, rank=r, &
                                           ints_own=ints%own_cols, ladder=lopts)
            call rccsd_ledger_slab(spec, led)
            call device_memory_set_cap(gross - led%early)
            call upd%init(ints, lopts, follower=r > 0, split=trc_rccsd_split_t(n - k + 1, r), slab_route=.true.)
            call device_memory_set_cap(0_int64)
            if (upd%status%has_error()) refused = refused + 1
            call upd%release()
         end do
         if (k == 1) call check(error, refused == 0, "init accepts the advised "//to_string(n)//" ranks on every rank")
         if (k == 2) call check(error, refused > 0, "init refuses "//to_string(n - 1)//" ranks on some rank")
         if (allocated(error)) return
      end do
      call ints%release()
   end subroutine test_advice_by_init

   subroutine test_own_ints_ledger(error)
      !! The slab route's integral build (`own_cols`): `rccsd_ints_peak_bytes` with `ncol` is the bytes the build counts it
      !! holds at once, whole and streamed, for the ranks of 2 and 3 and a rank with no column; the two slabs are the ledger's
      !! `early` items (`ints_own`) at exactly the size of the arrays the type holds, and are in `early`, not in `total`
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_ints_options_t) :: bopts
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_ledger_t) :: led, led0
      integer(int64) :: formula, counted
      integer :: no, nv, route, nranks, rank, n1, n2, n3
      logical :: ok

      call ensure_computed()
      bopts%nalpha = nocc
      bopts%nbeta = nocc
      bopts%nfrozen = MOL_NFROZEN(WATER)
      no = nocc - MOL_NFROZEN(WATER)
      nv = bas%nao_sph - nocc
      bopts%own_cols = .true.
      do route = 0, 1
         bopts%vv_stream = route == 1
         bopts%vv_tile = merge(3, 0, route == 1)
         do nranks = 1, 4
            if (nranks == 1) then
               call lay%init(no, nv, 2, ok)
            else
               call lay%init(no, nv, nranks, ok)
            end if
            do rank = 0, merge(0, nranks - 1, nranks == 1)
               ! nranks 1: a rank with no column
               bopts%own = lay%dslab(rank)
               if (nranks == 1) bopts%own = trc_rccsd_dslab_t()
               call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
               call check(error, .not. ints%status%has_error(), "slab build: "//ints%status%get_message())
               if (allocated(error)) return
               formula = rccsd_ints_peak_bytes(bas, aux, aux%nao, no, nv, merge(3, 0, route == 1), bopts%own%ncol)
               counted = rccsd_ints_ledger_peak()
               call check(error, counted == formula, "slab build, "//to_string(bopts%own%ncol)//" columns: counted "// &
                          to_string(counted)//" bytes, formula "//to_string(formula))
               if (allocated(error)) return
               call rccsd_ledger_slab(trc_rccsd_ledger_spec_t(no=no, nv=nv, naux=ints%naux, nranks=max(nranks, 2), &
                                                              rank=min(rank, max(nranks, 2) - 1), ints_own=.true.), led)
               call rccsd_ledger_slab(trc_rccsd_ledger_spec_t(no=no, nv=nv, naux=ints%naux, nranks=max(nranks, 2), &
                                                              rank=min(rank, max(nranks, 2) - 1)), led0)
               n1 = ledger_index(led%items, led%n, "ints ovov")
               n2 = ledger_index(led%items, led%n, "ints oovv")
               n3 = ledger_index(led%items, led%n, "ints ooov")
               call check(error, n1 > 0 .and. n2 > 0 .and. n3 > 0 .and. led%total == led0%total .and. led%n == led0%n + 3 .and. &
                          led%early == led%items(n1)%bytes + led%items(n2)%bytes + led%items(n3)%bytes, &
                          "the ledger's integral slabs are early items")
               if (allocated(error)) return
               if (nranks > 1) then
                  call check(error, led%items(n1)%bytes == 8_int64*size(ints%ovov, kind=int64) .and. &
                             led%items(n2)%bytes == 8_int64*size(ints%oovv, kind=int64) .and. &
                             led%items(n3)%bytes == 8_int64*size(ints%ooov, kind=int64), "the ledger's ints ovov, oovv and "// &
                             "ooov are the bytes of the arrays the build holds")
                  if (allocated(error)) return
               end if
               call ints%release()
            end do
         end do
      end do
   end subroutine test_own_ints_ledger

   subroutine test_build_peak(error)
      !! `rccsd_ints_peak_bytes` is the largest set of device arrays `build` holds at once. `build` counts its own creations and
      !! deletions (`rccsd_ints_ledger_peak`); the two are equal for the whole build and for the streamed one at tiles of 1, 3
      !! and nv rows, which is the formula's staging tile and solve tile (`tile_rows`) and nothing else. The streamed figure
      !! is below the whole one by about b_vv less a tile, and a cap one byte under it refuses the build, naming the tiles,
      !! where a cap at it builds.
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_ints_options_t) :: bopts
      integer(int64) :: formula, counted, whole
      integer :: tiles(3), k, nv, no

      call ensure_computed()
      bopts%nalpha = nocc
      bopts%nbeta = nocc
      bopts%nfrozen = MOL_NFROZEN(WATER)
      no = nocc - MOL_NFROZEN(WATER)
      nv = bas%nao_sph - nocc
      call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
      call check(error, .not. ints%status%has_error(), "whole build: "//ints%status%get_message())
      if (allocated(error)) return
      whole = rccsd_ints_peak_bytes(bas, aux, aux%nao, no, nv, 0)
      counted = rccsd_ints_ledger_peak()
      call check(error, counted == whole, "whole build: counted "//to_string(counted)//" bytes, formula "//to_string(whole))
      call ints%release()
      if (allocated(error)) return
      tiles = [1, 3, nv]
      bopts%vv_stream = .true.
      do k = 1, size(tiles)
         bopts%vv_tile = tiles(k)
         call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
         call check(error, .not. ints%status%has_error(), "streamed build: "//ints%status%get_message())
         if (allocated(error)) return
         formula = rccsd_ints_peak_bytes(bas, aux, aux%nao, no, nv, tiles(k))
         counted = rccsd_ints_ledger_peak()
         call ints%release()
         call check(error, counted == formula, "streamed build, tile "//to_string(tiles(k))//": counted "// &
                    to_string(counted)//" bytes, formula "//to_string(formula))
         if (allocated(error)) return
         call check(error, formula <= whole, "the streamed peak "//to_string(formula)//" is not above the whole one "// &
                    to_string(whole))
         if (allocated(error)) return
         ! the cap: one byte under the peak refuses, naming the tiles; at the peak the build runs (the build maps
         ! nothing of (vv|P), so the cap is the peak alone)
         call device_memory_set_cap(formula - 1)
         call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
         call check(error, ints%status%has_error() .and. index(ints%status%get_message(), "streamed in tiles of "// &
                    to_string(tiles(k))) > 0 .and. ints%stamp == 0, "a cap one byte under the streamed peak refuses: '"// &
                    ints%status%get_message()//"'")
         call ints%release()
         call device_memory_set_cap(formula)
         call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
         call device_memory_set_cap(0_int64)
         call check(error, .not. ints%status%has_error(), "a cap at the streamed peak builds: "//ints%status%get_message())
         call ints%release()
         if (allocated(error)) return
      end do
   end subroutine test_build_peak

   subroutine ensure_computed()
      integer, allocatable :: zint(:)
      integer :: dev
      logical :: supported

      if (computed) return
      dev = trc_bind_device(0)
      call load_molecule(WATER, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_memory: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      call run_scf(bas, nocc, res)
      call la%init(2)
      computed = .true.
   end subroutine ensure_computed

   function options() result(opts)
      type(trc_rccsd_options_t) :: opts

      opts%nocc = nocc
      opts%nfrozen = MOL_NFROZEN(WATER)
   end function options

   subroutine build_ints(ints)
      type(trc_rccsd_ints_t), intent(out) :: ints

      type(trc_rccsd_ints_options_t) :: bopts

      bopts%nalpha = nocc
      bopts%nbeta = nocc
      bopts%nfrozen = MOL_NFROZEN(WATER)
      call device_memory_set_cap(0_int64)
      call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
   end subroutine build_ints

   subroutine names(error, message, parts, label)
      !! Every text of `parts` is in `message`
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: message, parts(:), label

      integer :: k

      do k = 1, size(parts)
         call check(error, index(message, trim(parts(k))) > 0, label//": '"//trim(parts(k))//"' is not in '"//message//"'")
         if (allocated(error)) return
      end do
   end subroutine names

   subroutine test_solve_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_options_t) :: opts

      call ensure_computed()
      opts = options()
      opts%device_free_cap = 1000_int64
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      call check(error, state%result%refused, "a run with 1000 free bytes must be refused")
      if (allocated(error)) return
      call names(error, state%result%message, [character(len=60) :: "fitted integral blocks", "GB of device memory", &
                                                "GB are free", "smaller basis"], "solve")
      if (allocated(error)) return
      call check(error, .not. state%result%converged .and. state%ints%stamp == 0 .and. .not. allocated(state%ints%ovov) .and. &
                 .not. allocated(state%ints%b_vv) .and. .not. allocated(state%amps%t1), "a refusal leaves nothing allocated")
      if (allocated(error)) return
      call state%release()
      ! the hook is per call: the next run, without the cap, is not refused
      opts%device_free_cap = 0_int64
      opts%max_iterations = 1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      call check(error, .not. state%result%refused, "the cap of one call must not outlive it: "//trim(state%result%message))
      call state%release()
   end subroutine test_solve_refused

   subroutine test_w_scratch(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_wscratch_t) :: ws
      integer(int64) :: need

      call ensure_computed()
      call build_ints(ints)
      call check(error, .not. ints%status%has_error(), "the integrals build")
      if (allocated(error)) return
      need = 8_int64*(3_int64*ints%no*ints%no*ints%nv*ints%nv + int(max(ints%no, ints%nv), int64)*ints%no*ints%naux)
      call device_memory_set_cap(need - 1)
      call ws%init(ints)
      call device_memory_set_cap(0_int64)
      call check(error, ws%status%has_error(), "one byte short of the W scratch must be refused")
      if (allocated(error)) return
      call names(error, ws%status%get_message(), [character(len=60) :: "trc_rccsd_w: the W scratch", "GB of device memory"], "W")
      if (allocated(error)) return
      call check(error, .not. allocated(ws%b1) .and. .not. allocated(ws%f1) .and. ws%stamp == 0, "nothing was allocated")
      if (allocated(error)) return
      call device_memory_set_cap(need)
      call ws%init(ints)
      call device_memory_set_cap(0_int64)
      call check(error, .not. ws%status%has_error() .and. allocated(ws%b1), "the exact size is accepted")
      if (allocated(error)) return
      ! the formula is the bytes of the arrays that were mapped, counted from the arrays
      call check(error, need == ws_bytes(ws), "the bytes asked for are those of the arrays allocated: "//to_string(need)// &
                 " against "//to_string(ws_bytes(ws)))
      call ws%release()
      call ints%release()
   end subroutine test_w_scratch

   function ws_bytes(ws) result(bytes)
      type(trc_rccsd_wscratch_t), intent(in) :: ws
      integer(int64) :: bytes

      bytes = 8_int64*(size(ws%b1, kind=int64) + &
                       size(ws%b2, kind=int64) + size(ws%r, kind=int64) + size(ws%f1, kind=int64))
   end function ws_bytes

   function scr_bytes(scr) result(bytes)
      type(trc_rccsd_scratch_t), intent(in) :: scr
      integer(int64) :: bytes

      bytes = 0
      ! `lq` is lent by the update and not allocated in its scratch: `size` of it there is not defined
      if (allocated(scr%lq)) bytes = 8_int64*size(scr%lq, kind=int64)
      bytes = bytes + 8_int64*(size(scr%lov, kind=int64) + size(scr%pack1, kind=int64) + &
                       size(scr%lam, kind=int64) + size(scr%part_s, kind=int64) + size(scr%part_d, kind=int64) + &
                       size(scr%n1, kind=int64) + size(scr%n1p, kind=int64) + size(scr%bovp, kind=int64) + &
                       size(scr%u, kind=int64))
   end function scr_bytes

   subroutine test_diis_segment(error)
      !! A segment of the distributed history asks for its history AND the two staged segments (se, sv): the device
      !! request is err + vec + part + coef + se + sv, one byte less is refused; the host ring's is its two columns, the
      !! partials, the weights and the staging
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_diis_t) :: diis
      type(trc_rccsd_ints_t) :: ints
      integer(int64) :: need, stage, seg
      integer :: no, nv, k

      call ensure_computed()
      call build_ints(ints)
      no = ints%no
      nv = ints%nv
      call ints%release()
      seg = rccsd_diis_packed_len(no, nv)/3
      do k = 1, 2
         call diis%init(no, nv, 8, packed=.true., host=k == 2, seg_len=seg)
         call check(error, .not. diis%status%has_error() .and. allocated(diis%se), "the segmented history initialises")
         if (allocated(error)) return
         stage = size(diis%se, kind=int64) + size(diis%sv, kind=int64)
         if (k == 1) then
            need = 8_int64*(size(diis%err, kind=int64) + size(diis%vec, kind=int64) + size(diis%part, kind=int64) + &
                            size(diis%coef, kind=int64) + stage)
         else
            need = 8_int64*(2_int64*diis%n + diis%npart + 8 + 1 + stage)
         end if
         call check(error, stage == 2_int64*seg, "the staging is two segments")
         call diis%release()
         if (allocated(error)) return
         call device_memory_set_cap(need - 1)
         call diis%init(no, nv, 8, packed=.true., host=k == 2, seg_len=seg)
         call device_memory_set_cap(0_int64)
         call check(error, diis%status%has_error() .and. .not. allocated(diis%se), "one byte short of the history and its "// &
                    "staging is refused (k = "//to_string(k)//")")
         if (allocated(error)) return
         call device_memory_set_cap(need)
         call diis%init(no, nv, 8, packed=.true., host=k == 2, seg_len=seg)
         call device_memory_set_cap(0_int64)
         call check(error, .not. diis%status%has_error() .and. allocated(diis%se), "the exact size with the staging is "// &
                    "accepted (k = "//to_string(k)//")")
         call diis%release()
         if (allocated(error)) return
      end do
   end subroutine test_diis_segment

   subroutine test_amps_diis(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_diis_t) :: diis
      type(trc_rccsd_ints_t) :: ints
      integer(int64) :: need
      integer :: no, nv

      call ensure_computed()
      call build_ints(ints)
      no = ints%no
      nv = ints%nv
      call ints%release()
      ! the amplitudes: the bytes asked for are those of t1 and t2
      call amps%init(no, nv)
      need = 8_int64*(size(amps%t1, kind=int64) + size(amps%t2, kind=int64))
      call amps%release()
      call device_memory_set_cap(need - 1)
      call amps%init(no, nv)
      call device_memory_set_cap(0_int64)
      call check(error, amps%status%has_error() .and. .not. allocated(amps%t1) .and. .not. allocated(amps%t2), &
                 "amplitudes one byte short must be refused, nothing allocated")
      if (allocated(error)) return
      call names(error, amps%status%get_message(), &
                 [character(len=60) :: "trc_rccsd_inter: the amplitudes", "GB of device memory"], "amps")
      if (allocated(error)) return
      call device_memory_set_cap(need)
      call amps%init(no, nv)
      call device_memory_set_cap(0_int64)
      call check(error, .not. amps%status%has_error() .and. allocated(amps%t2), "the exact size of the amplitudes is accepted")
      call amps%release()
      if (allocated(error)) return
      ! the device history: the bytes asked for are those of err, vec, part and coef
      call diis%init(no, nv, 8, packed=.false., host=.false.)
      need = 8_int64*(size(diis%err, kind=int64) + size(diis%vec, kind=int64) + size(diis%part, kind=int64) + &
                      size(diis%coef, kind=int64))
      call diis%release()
      call device_memory_set_cap(need - 1)
      call diis%init(no, nv, 8, packed=.false., host=.false.)
      call device_memory_set_cap(0_int64)
      call check(error, diis%status%has_error() .and. .not. allocated(diis%err), "the device history one byte short is refused")
      if (allocated(error)) return
      call names(error, diis%status%get_message(), [character(len=60) :: "trc_rccsd_diis: the DIIS history", "--cc-diis"], &
                 "diis")
      if (allocated(error)) return
      call device_memory_set_cap(need)
      call diis%init(no, nv, 8, packed=.false., host=.false.)
      call device_memory_set_cap(0_int64)
      call check(error, .not. diis%status%has_error() .and. allocated(diis%err), "the exact size of the history is accepted")
      call diis%release()
      if (allocated(error)) return
      ! the history on the host asks for far less (two columns and the partials) and fits where the device one does not
      call device_memory_set_cap(need - 1)
      call diis%init(no, nv, 8, packed=.false., host=.true.)
      call device_memory_set_cap(0_int64)
      call check(error, .not. diis%status%has_error() .and. allocated(diis%err), "the history on the host fits where the "// &
                 "device history does not")
      call diis%release()
   end subroutine test_amps_diis

   subroutine test_update(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_update_t) :: upd
      integer(int64) :: need_scr, need_ws, need_w, need_lad, need_ls, cap

      call ensure_computed()
      call build_ints(ints)
      ! what each part asks for, counted from the arrays of an update built without a cap
      call upd%init(ints)
      call check(error, .not. upd%status%has_error(), "the update builds without a cap")
      if (allocated(error)) return
      need_scr = scr_bytes(upd%scr)
      need_ws = ws_bytes(upd%ws)
      need_w = 8_int64*(size(upd%w%woooo, kind=int64) + size(upd%w%wvoov, kind=int64) + size(upd%w%wvovo, kind=int64))
      need_lad = 8_int64*size(upd%lad%h, kind=int64)
      need_ls = upd%ls%bytes
      call upd%release()
      ! a cap that passes the scratch of the intermediates, W, the W scratch and the ladder result (each is mapped before
      ! the next is asked) and stops at the ladder's work arrays, the largest part
      cap = max(need_scr, need_ws, need_w, need_lad)
      call check(error, need_ls > cap, "the ladder's work arrays ("//to_string(need_ls)//" bytes) are the part that "// &
                 "does not fit under "//to_string(cap))
      if (allocated(error)) return
      call device_memory_set_cap(cap)
      call upd%init(ints)
      call device_memory_set_cap(0_int64)
      call check(error, upd%status%has_error(), "an update whose ladder scratch does not fit must be refused")
      if (allocated(error)) return
      call names(error, upd%status%get_message(), [character(len=60) :: "trc_rccsd_ladder: the ladder's work arrays", &
                                                    "GB of device memory", "GB are free"], "update")
      if (allocated(error)) return
      call check(error, .not. allocated(upd%scr%lov) .and. .not. allocated(upd%ws%b1) .and. .not. allocated(upd%w%woooo) .and. &
                 .not. allocated(upd%lad%h) .and. .not. allocated(upd%ls%taut) .and. .not. allocated(upd%inter%tau) .and. &
                 .not. allocated(upd%lamp) .and. upd%stamp == 0, "the parts mapped before the refusal are released")
      if (allocated(error)) return
      ! and a cap below the first part refuses before anything is mapped
      call device_memory_set_cap(1000_int64)
      call upd%init(ints)
      call device_memory_set_cap(0_int64)
      call check(error, upd%status%has_error() .and. .not. allocated(upd%scr%lov), "an update of 1000 free bytes is refused")
      if (allocated(error)) return
      call upd%init(ints)
      call check(error, .not. upd%status%has_error(), "without the cap the same update is built: "// &
                 merge(upd%status%get_message(), "", upd%status%has_error()))
      call upd%release()
      call ints%release()
   end subroutine test_update

   function init_bytes(upd, follower) result(items)
      !! The bytes of the arrays `init` of the slab route allocates, by the ledger's names (trc_rccsd_ledger): only what is
      !! allocated counts, so an array that should not exist adds nothing here and shows as a missing name in the comparison
      type(trc_rccsd_update_t), intent(in) :: upd
      logical, intent(in) :: follower
      integer(int64) :: items(RCCSD_LEDGER_MAX)

      items = 0_int64
      if (allocated(upd%scr%lov)) items(1) = size(upd%scr%lov, kind=int64)
      if (allocated(upd%scr%part_s)) items(2) = size(upd%scr%part_s, kind=int64) + size(upd%scr%part_d, kind=int64)
      if (allocated(upd%scr%lq)) items(3) = size(upd%scr%lq, kind=int64)
      if (allocated(upd%scr%pack1)) items(4) = size(upd%scr%pack1, kind=int64)
      if (allocated(upd%scr%n1p)) items(5) = size(upd%scr%n1p, kind=int64)
      if (.not. follower) then
         if (allocated(upd%scr%lam)) items(6) = size(upd%scr%lam, kind=int64)
         if (allocated(upd%scr%n1)) items(7) = size(upd%scr%n1, kind=int64)
         if (allocated(upd%scr%bovp)) items(8) = size(upd%scr%bovp, kind=int64)
         if (allocated(upd%scr%u)) items(9) = size(upd%scr%u, kind=int64)
      end if
      if (allocated(upd%lamp)) items(10) = size(upd%lamp, kind=int64)
      if (.not. follower .and. allocated(upd%sm1)) items(11) = size(upd%sm1, kind=int64)
      if (allocated(upd%w%woooo)) items(12) = size(upd%w%woooo, kind=int64)
      if (allocated(upd%wbuf)) items(12) = size(upd%wbuf, kind=int64)
      if (allocated(upd%t1buf)) items(13) = size(upd%t1buf, kind=int64)
      if (allocated(upd%lad%h)) items(14) = size(upd%lad%h, kind=int64)
      if (allocated(upd%ls%ctile)) items(15) = size(upd%ls%ctile, kind=int64)
      if (allocated(upd%ls%cbuf)) items(16) = size(upd%ls%cbuf, kind=int64)
      if (allocated(upd%ls%w2)) items(17) = size(upd%ls%w2, kind=int64)
      if (allocated(upd%ls%taus)) items(18) = size(upd%ls%taus, kind=int64)
      if (allocated(upd%ls%ovovp)) items(19) = size(upd%ls%ovovp, kind=int64)
      if (allocated(upd%ls%ymat)) items(20) = size(upd%ls%ymat, kind=int64)
      if (allocated(upd%ls%gmat)) items(21) = size(upd%ls%gmat, kind=int64)
      if (allocated(upd%inter%tau)) items(22) = size(upd%inter%tau, kind=int64)
      if (allocated(upd%ls%panel)) items(24) = size(upd%ls%panel, kind=int64)
      if (allocated(upd%inter%foo)) items(23) = size(upd%inter%foo, kind=int64) + size(upd%inter%fvv, kind=int64) + &
                                             size(upd%inter%fov, kind=int64) + size(upd%inter%loo, kind=int64) + &
                                             size(upd%inter%lvv, kind=int64)
      items = 8_int64*items
   end function init_bytes

   pure function ledger_index(items, n, name) result(k)
      !! The position of the item `name` of a ledger (0: none)
      type(trc_rccsd_ledger_item_t), intent(in) :: items(:)
      integer, intent(in) :: n
      character(len=*), intent(in) :: name
      integer :: k

      integer :: j

      k = 0
      do j = 1, n
         if (trim(items(j)%name) == trim(name)) k = j
      end do
   end function ledger_index

   subroutine test_update_slab_route(error)
      !! `init(slab_route)` of every rank of N = 2, 3, 4 (a split in one process): it holds exactly what the ledger
      !! (trc_rccsd_ledger, `rccsd_slab_ledger`) says it allocates, item by item (the ledger's names, in its order: the items
      !! `set_share` and `slab_enable` add are checked by `rccsd_mpi`), nothing of the whole form exists (no taut, taus2, btd,
      !! dressing arrays, W scratch, Wvoov, Wvovo, sm2, ladder result beyond two slabs, ovov pack beyond the own columns), and
      !! `init` under a cap of one byte below its ledger REFUSES, naming the bytes, and allocates nothing, while at the ledger
      !! it builds. The ledger of a rank is the same function of the sizes whatever the free memory is.
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_ladder_options_t) :: lopts
      type(trc_rccsd_ledger_t) :: led, led_floor
      type(trc_rccsd_ledger_spec_t) :: spec
      logical :: need_ok
      integer(int64) :: held(RCCSD_LEDGER_MAX), total, o, v, nc, floor_total
      integer :: nranks, rank, k, n
      logical :: follower
      character(len=16) :: want(24), name

      call ensure_computed()
      call build_ints(ints)
      lopts%form = RCCSD_LADDER_HALF
      ! the ledger's names of the items init allocates, at the positions init_bytes fills
      want = [character(len=16) :: "scr lov", "scr part", "scr lq", "scr pack1", "scr n1p", "scr lam", "scr n1", "scr bovp", &
                                   "scr u", "lamp", "sm1", "woooo", "t1buf", "lad h", "ls ctile", "ls cbuf", "ls w2", &
                                   "ls taus", "ls ovovp", "ls ymat", "ls gmat", "inter tau", "inter small", "ls panel"]
      o = ints%no
      v = ints%nv
      do nranks = 2, 4
         do rank = 0, nranks - 1
            follower = rank > 0
            call upd%init(ints, lopts, follower=follower, split=trc_rccsd_split_t(nranks, rank), slab_route=.true.)
            call check(error, .not. upd%status%has_error(), "init(slab_route) builds: "// &
                       merge(upd%status%get_message(), "", upd%status%has_error()))
            if (allocated(error)) return
            call rccsd_ledger_slab(trc_rccsd_ledger_spec_t(no=ints%no, nv=ints%nv, naux=ints%naux, nranks=nranks, rank=rank, &
                                                           ladder=lopts), led)
            total = led%total
            call check(error, led%ok .and. upd%slab_route .and. upd%ls%owned_ncol == upd%slab%ncol .and. &
                       upd%ls%c_tile == led%c_tile .and. upd%ls%d_batch == led%d_batch, &
                       "the ledger and the update plan the same ladder")
            if (allocated(error)) return
            held = init_bytes(upd, follower)
            ! every item init allocates is the ledger's, every other item of the ledger is the ones set_share and slab_enable make
            do k = 1, size(want)
               ! a follower's lam, n1, u and sm1 are made by `slab_enable`, and so are the first rank's n1 and n1p (their size is
               ! what the ring rows need there); bovp is not held on the slab route; the first rank has no partial T1 terms
               if (k == 8) cycle
               if (follower .and. any(k == [6, 7, 9, 11])) cycle
               if (.not. follower .and. any(k == [5, 7])) cycle
               if (.not. follower .and. k == 13) cycle
               name = trim(want(k))
               if (follower .and. k == 12) name = "wbuf"
               n = ledger_index(led%items, led%n, name)
               call check(error, n > 0, "the ledger has an item for "//trim(want(k)))
               if (allocated(error)) return
               call check(error, held(k) == led%items(n)%bytes, "rank "//to_string(rank)//" of "//to_string(nranks)//": "// &
                          trim(want(k))//" holds "//to_string(held(k))//" bytes, the ledger says "//to_string(led%items(n)%bytes))
               if (allocated(error)) return
            end do
            nc = upd%slab%ncol
            call check(error, .not. allocated(upd%ls%taut) .and. .not. allocated(upd%ls%taus2) .and. &
                       .not. allocated(upd%ls%btd) .and. .not. allocated(upd%ls%ovpack) .and. .not. allocated(upd%ls%zmat) .and. &
                       .not. allocated(upd%ls%cmat) .and. .not. allocated(upd%ws%b1) .and. .not. allocated(upd%w%wvoov) .and. &
                       .not. allocated(upd%w%wvovo) .and. .not. allocated(upd%sm2), "none of the whole form's arrays exists")
            if (allocated(error)) return
            call check(error, size(upd%lad%h, kind=int64) == o*o*v*2_int64*nc .and. &
                       size(upd%ls%ovovp, kind=int64) == o*o*v*nc .and. size(upd%ls%gmat, kind=int64) == o*o*o*nc .and. &
                       size(upd%inter%tau, kind=int64) == o*o*v*nc .and. upd%inter%own .and. &
                       size(upd%ls%panel, kind=int64) == o*o*v*upd%ls%c_tile, &
                       "the ladder result is two slabs, ovov packed, tau and G are over the own columns, the panel is c_tile wide")
            if (allocated(error)) return
            call upd%release()
            ! the free memory bounds the ladder's tile arrays (the plan cuts the tile to what is left after the other items),
            ! so the least that fits is the ledger with a tile of one row and the reserve that tile keeps: one byte below it the update refuses before
            ! anything is allocated, naming the bytes and the dominating items; at it the tile is one row and it builds;
            ! at the default plan's ledger the plan is the default one
            ! (`rccsd_ledger_rank_need`: the one-row ledger and the reserve the tile arrays keep, less the integral slabs the
            ! free memory is counted after)
            spec = trc_rccsd_ledger_spec_t(no=ints%no, nv=ints%nv, naux=ints%naux, nranks=nranks, rank=rank, &
                                           ints_own=ints%own_cols, ladder=lopts)
            call rccsd_ledger_rank_need(spec, floor_total, need_ok)
            call rccsd_ledger_slab(spec, led_floor)
            floor_total = floor_total - led_floor%early
            call check(error, need_ok, "the one-row rule is made")
            if (allocated(error)) return
            call check(error, floor_total <= total, "the floor ledger is not above the default")
            if (allocated(error)) return
            call device_memory_set_cap(floor_total)
            call upd%init(ints, lopts, follower=follower, split=trc_rccsd_split_t(nranks, rank), slab_route=.true.)
            call device_memory_set_cap(0_int64)
            call check(error, .not. upd%status%has_error(), "at the floor ledger the slab form builds: "// &
                       merge(upd%status%get_message(), "", upd%status%has_error()))
            if (allocated(error)) return
            call check(error, upd%ls%c_tile == 1, &
                       "the tile is cut to what the free memory leaves: "//to_string(upd%ls%c_tile)//" rows")
            if (allocated(error)) return
            call upd%release()
            call device_memory_set_cap(floor_total - 1_int64)
            call upd%init(ints, lopts, follower=follower, split=trc_rccsd_split_t(nranks, rank), slab_route=.true.)
            call device_memory_set_cap(0_int64)
            call check(error, upd%status%has_error() .and. .not. allocated(upd%scr%lov) .and. .not. allocated(upd%inter%tau), &
                       "one byte below the ledger the slab form refuses and holds nothing")
            if (allocated(error)) return
            call names(error, upd%status%get_message(), [character(len=60) :: "slab form of the update", "needs "// &
                       to_string(floor_total)//" bytes", "are free", "The largest items are"], "slab refusal")
            if (allocated(error)) return
            call device_memory_set_cap(total + led%late)
            call upd%init(ints, lopts, follower=follower, split=trc_rccsd_split_t(nranks, rank), slab_route=.true.)
            call device_memory_set_cap(0_int64)
            call check(error, .not. upd%status%has_error(), "at the ledger the slab form builds: "// &
                       merge(upd%status%get_message(), "", upd%status%has_error()))
            if (allocated(error)) return
            call upd%release()
         end do
      end do
      call ints%release()
   end subroutine test_update_slab_route

   subroutine test_slab_limit(error)
      !! `init(slab_route)` of a rank whose two slabs of o^2 v ncol pass 2^31-1 elements (the default-integer kernel index): refused
      !! before anything is allocated, with the number of ranks that lifts it (`rccsd_layout_min_slab_ranks`). The sizes are
      !! the integrals' own (no, nv) set to a size no kernel is run at: the refusal is a function of them alone
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_ladder_options_t) :: lopts
      integer :: no0, nv0

      call ensure_computed()
      call build_ints(ints)
      no0 = ints%no
      nv0 = ints%nv
      lopts%form = RCCSD_LADDER_HALF
      ints%no = 2000
      ints%nv = 2000
      call upd%init(ints, lopts, follower=.false., split=trc_rccsd_split_t(2, 0), slab_route=.true.)
      ints%no = no0
      ints%nv = nv0
      call check(error, upd%status%has_error() .and. upd%stamp == 0 .and. .not. allocated(upd%scr%lov), &
                 "the slab above 2^31-1 elements is refused and nothing is allocated")
      if (allocated(error)) then
         call upd%release()
         call ints%release()
         return
      end if
      call check(error, index(upd%status%get_message(), "2^31-1") > 0 .and. &
                 index(upd%status%get_message(), "use at least "//to_string(rccsd_layout_min_slab_ranks(2000, 2000))) > 0, &
                 "the refusal names the limit and the ranks that lift it: "//upd%status%get_message())
      call upd%release()
      call ints%release()
   end subroutine test_slab_limit

   subroutine test_follower_scratch(error)
      !! A follower's intermediates scratch holds none of the arrays it never reads (lov, pack1, lq, lam, the o v naux
      !! packs: 3 o^2 v^2 and more), yet builds the same tau as a full update's, and the stamp still guards it
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_update_t) :: full, follower
      type(trc_rccsd_amps_t) :: amps
      real(dp), allocatable :: tau_full(:, :, :, :)
      real(dp) :: diff

      call ensure_computed()
      call build_ints(ints)
      call full%init(ints)
      call follower%init(ints, follower=.true.)
      call check(error, .not. full%status%has_error() .and. .not. follower%status%has_error(), "both updates build")
      if (allocated(error)) return
      call check(error, .not. allocated(follower%scr%lov) .and. .not. allocated(follower%scr%pack1) .and. &
                 .not. allocated(follower%scr%lq) .and. .not. allocated(follower%scr%lam) .and. &
                 .not. allocated(follower%scr%n1) .and. .not. allocated(follower%scr%bovp) .and. &
                 follower%scr%stamp == ints%stamp, "a follower's scratch allocates nothing and keeps the stamp")
      if (allocated(error)) return
      call amps%init(ints%no, ints%nv)
      call random_number(amps%t1)
      call random_number(amps%t2)
      call amps%push()
      call rccsd_inter_build_tau(ints, amps, full%inter, full%scr)
      call full%inter%pull()
      tau_full = full%inter%tau
      call rccsd_inter_build_tau(ints, amps, follower%inter, follower%scr)
      call check(error, .not. follower%scr%status%has_error(), "tau on a follower: "//follower%scr%status%get_message())
      if (allocated(error)) return
      call follower%inter%pull()
      diff = maxval(abs(follower%inter%tau - tau_full))
      call check(error, diff == 0.0_dp, "the follower's tau is the full update's, difference "//to_string(diff, "es9.2"))
      if (allocated(error)) return
      follower%scr%stamp = ints%stamp + 1
      call rccsd_inter_build_tau(ints, amps, follower%inter, follower%scr)
      call check(error, follower%scr%status%has_error(), "a stale stamp is still refused")
      call amps%release()
      call follower%release()
      call full%release()
      call ints%release()
   end subroutine test_follower_scratch

   subroutine test_triples(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_options_t) :: opts
      type(trc_rccsd_triples_options_t) :: topts
      type(error_t) :: status
      real(dp) :: e_ccsd, e_t_device, e_t_host

      call ensure_computed()
      opts = options()
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      call check(error, state%result%converged, "the CCSD converges")
      if (allocated(error)) return
      e_ccsd = state%result%e_ccsd

      ! the occupied-driven routine: its scratch is a few MB here
      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      topts%device_free_cap = 1000_int64
      call rccsd_triples_finish(state, status, topts)
      call check(error, status%has_error() .and. .not. state%result%has_triples, "(T) must fail, not set an energy")
      if (allocated(error)) return
      call names(error, status%get_message(), &
                 [character(len=60) :: "trc_rccsd_triples_ijk: the (T) scratch", "GB of device memory"], "ijk")
      if (allocated(error)) return
      call check(error, state%result%converged .and. .not. state%result%refused .and. state%result%e_ccsd == e_ccsd .and. &
                 state%result%e_t == 0.0_dp .and. allocated(state%amps%t2) .and. state%ints%stamp /= 0, &
                 "the converged CCSD is untouched by the (T) failure")
      if (allocated(error)) return

      ! the tiled routine
      topts%device_routine = RCCSD_TRIPLES_DEVICE_ABC
      call rccsd_triples_finish(state, status, topts)
      call check(error, status%has_error() .and. .not. state%result%has_triples, "the tiled (T) must fail too")
      if (allocated(error)) return
      call names(error, status%get_message(), [character(len=60) :: "trc_rccsd_triples_dev: the (T) scratch"], "tiled")
      if (allocated(error)) return

      ! one triple a tile: the scratch (105 kB) fits 150 kB, the dense (ia|bc) block (219 kB) does not
      topts%device%tile_triples = 1
      topts%device_free_cap = 150000_int64
      call rccsd_triples_finish(state, status, topts)
      call check(error, status%has_error() .and. .not. state%result%has_triples, "the dense block must be refused")
      if (allocated(error)) return
      call names(error, status%get_message(), [character(len=60) :: "trc_rccsd_triples_dev: the dense (ia|bc) block"], "dense")
      if (allocated(error)) return

      ! lifted, the same state runs the (T) and agrees with the host reference
      topts%device%tile_triples = 0
      topts%device_free_cap = 0_int64
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      call rccsd_triples_finish(state, status, topts)
      call check(error, .not. status%has_error() .and. state%result%has_triples, "(T) runs once the cap is lifted: "// &
                 merge(status%get_message(), "", status%has_error()))
      if (allocated(error)) return
      e_t_device = state%result%e_t
      topts%use_device = .false.
      call rccsd_triples_finish(state, status, topts)
      e_t_host = state%result%e_t
      call check(error, .not. status%has_error() .and. abs(e_t_device - e_t_host) < 1.0e-10_dp .and. e_t_host /= 0.0_dp, &
                 "E(T) of the device routine after a refusal equals the host reference")
      call state%release()
   end subroutine test_triples

end module check_rccsd_memory_suite

program check_rccsd_memory
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_memory_suite, only: collect_check_rccsd_memory
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_check_rccsd_memory, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_memory
