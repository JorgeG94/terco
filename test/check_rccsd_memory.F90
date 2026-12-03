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
   use trc_rccsd_update, only: trc_rccsd_update_t
   use trc_rccsd_layout, only: trc_rccsd_split_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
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
                  new_unittest("W scratch: refused one byte short, accepted at its size", test_w_scratch), &
                  new_unittest("amplitudes and DIIS history: refused, the host history fits", test_amps_diis), &
                  new_unittest("segmented DIIS history: the staged segments are part of the request", test_diis_segment), &
                  new_unittest("update: refused, every part released", test_update), &
                  new_unittest("update deferred: no W scratch, Woooo only, whole_enable refused cleanly", test_update_deferred), &
                  new_unittest("follower: tau-only scratch, same tau", test_follower_scratch), &
                  new_unittest("(T): refused, the CCSD result kept, runs once the cap is lifted", test_triples) &
                  ]
   end subroutine collect_check_rccsd_memory

   subroutine test_build_peak(error)
      !! `rccsd_ints_peak_bytes` is the largest set of device arrays `build` holds at once. `build` counts its own creations and
      !! deletions (`rccsd_ints_ledger_peak`); the two are equal for the whole build and for the streamed one at tiles of 1, 3
      !! and nv rows, which is the formula's staging tile and solve tile (`tile_rows`) and nothing else. The streamed figure
      !! is below the whole one by about b_vv less a tile, and a cap one byte under it refuses the build, naming the tiles,
      !! where a cap at it builds.
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_ints_options_t) :: bopts
      integer(int64) :: formula, counted, whole, vvp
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
      vvp = 8_int64*nv*nv*ints%naux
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
         ! the cap: one byte under the peak refuses, naming the tiles; at the peak the build runs (the (vv|P) mapped
         ! afterwards is below it here)
         call device_memory_set_cap(formula - 1)
         call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
         call check(error, ints%status%has_error() .and. index(ints%status%get_message(), "streamed in tiles of "// &
                    to_string(tiles(k))) > 0 .and. ints%stamp == 0, "a cap one byte under the streamed peak refuses: '"// &
                    ints%status%get_message()//"'")
         call ints%release()
         call device_memory_set_cap(max(formula, vvp))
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

      bytes = 8_int64*(size(scr%lov, kind=int64) + size(scr%pack1, kind=int64) + size(scr%lq, kind=int64) + &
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

   function held_bytes(upd) result(bytes)
      !! The bytes of the arrays that differ between the whole first rank and the deferred one (`defer_whole`): pack1, lq, the
      !! ladder's taut, the W scratch and Wvoov and Wvovo
      type(trc_rccsd_update_t), intent(in) :: upd
      integer(int64) :: bytes

      bytes = 0_int64
      if (allocated(upd%scr%pack1)) bytes = bytes + size(upd%scr%pack1, kind=int64)
      if (allocated(upd%scr%lq)) bytes = bytes + size(upd%scr%lq, kind=int64)
      if (allocated(upd%ls%taut)) bytes = bytes + size(upd%ls%taut, kind=int64)
      if (allocated(upd%w%wvoov)) bytes = bytes + size(upd%w%wvoov, kind=int64)
      if (allocated(upd%w%wvovo)) bytes = bytes + size(upd%w%wvovo, kind=int64)
      if (allocated(upd%ws%b1)) bytes = bytes + size(upd%ws%b1, kind=int64) + size(upd%ws%b2, kind=int64) + &
                                        size(upd%ws%r, kind=int64) + size(upd%ws%f1, kind=int64)
      bytes = 8_int64*bytes
   end function held_bytes

   subroutine test_update_deferred(error)
      !! The first rank of the slab form (`defer_whole`) holds 8 (5 U + f1 - 2 s) bytes less than a whole one (U = o^2 v^2,
      !! f1 = max(o, v) o naux, s = o^2 v ncol): no W scratch, no Wvoov and Wvovo, pack1 a slab instead of U, and it keeps its own
      !! lq (a slab) and taut (U) where the whole one lent W's b2 and b1. `whole_enable` under a cap one byte below the W
      !! scratch's request refuses and frees everything; without the cap it gives the state of a whole init.
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_update_t) :: whole, deferred
      integer(int64) :: u, f1, s, held_whole, held_def
      logical :: ok

      call ensure_computed()
      call build_ints(ints)
      call whole%init(ints, split=trc_rccsd_split_t(2, 0))
      call deferred%init(ints, split=trc_rccsd_split_t(2, 0), defer_whole=.true.)
      call check(error, .not. whole%status%has_error() .and. .not. deferred%status%has_error(), "both updates build")
      if (allocated(error)) return
      u = int(ints%no, int64)*ints%no*ints%nv*ints%nv
      f1 = int(max(ints%no, ints%nv), int64)*ints%no*ints%naux
      s = int(ints%no, int64)*ints%no*ints%nv*whole%slab%ncol
      held_whole = held_bytes(whole)
      held_def = held_bytes(deferred)
      call check(error, held_whole - held_def == 8_int64*(5_int64*u + f1 - 2_int64*s), &
                 "the deferred first rank holds "//to_string(held_whole - held_def)//" bytes less, not 8 (5 U + f1 - 2 s) = "// &
                 to_string(8_int64*(5_int64*u + f1 - 2_int64*s)))
      if (allocated(error)) return
      call check(error, .not. deferred%whole .and. whole%whole .and. allocated(deferred%w%woooo) .and. &
                 .not. allocated(deferred%w%wvoov) .and. .not. allocated(deferred%ws%b1) .and. &
                 allocated(deferred%ls%taut) .and. allocated(deferred%scr%lq) .and. &
                 size(deferred%scr%pack1, kind=int64) == s, "the deferred state: Woooo only, no scratch, own taut and lq, pack1 a slab")
      if (allocated(error)) return
      call whole%release()
      ! the cap sits below the W scratch's request: refused, everything released
      call device_memory_set_cap(8_int64*(3_int64*u + f1) - 1_int64)
      call deferred%whole_enable(ints, ok)
      call device_memory_set_cap(0_int64)
      call check(error, .not. ok .and. deferred%status%has_error(), "whole_enable under the cap is refused")
      if (allocated(error)) return
      call names(error, deferred%status%get_message(), [character(len=60) :: "trc_rccsd_w: the W scratch", "GB are free"], &
                 "whole_enable")
      if (allocated(error)) return
      call check(error, deferred%stamp == 0 .and. .not. allocated(deferred%scr%lov) .and. .not. allocated(deferred%w%woooo) .and. &
                 .not. allocated(deferred%ls%taut) .and. .not. allocated(deferred%lad%h) .and. &
                 .not. allocated(deferred%inter%tau) .and. .not. allocated(deferred%lamp), "everything is released after the refusal")
      if (allocated(error)) return
      call deferred%init(ints, split=trc_rccsd_split_t(2, 0), defer_whole=.true.)
      call deferred%whole_enable(ints, ok)
      call check(error, ok .and. deferred%whole .and. allocated(deferred%ws%b1) .and. allocated(deferred%w%wvoov) .and. &
                 .not. allocated(deferred%scr%lq) .and. .not. allocated(deferred%ls%taut) .and. &
                 size(deferred%scr%pack1, kind=int64) == u, "without the cap whole_enable gives the whole state")
      if (allocated(error)) return
      call whole%init(ints, split=trc_rccsd_split_t(2, 0))
      call check(error, held_bytes(whole) == held_bytes(deferred), "and it holds what a whole init holds")
      call whole%release()
      call deferred%release()
      call ints%release()
   end subroutine test_update_deferred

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
