module trc_rccsd_triples
   !!
   !! The perturbative triples correction (T) of closed-shell RI-CCSD(T): the HOST reference implementation.
   !!
   !! JCP 94, 442 (1991) (Rendell, Lee, Komornicki), as PySCF's cc/ccsd_t_slow.py writes it, ported verbatim from the
   !! metalquicha `triples_correction` and its helpers. It is the oracle the device version is checked against, so it
   !! keeps the source's loop structure on purpose: do not restructure it for the GPU here.
   !!
   !! WHAT IT COMPUTES. With the converged (or any fixed) amplitudes t1(i,a), t2(i,j,a,b), the integral blocks of
   !! `trc_rccsd_ints` and canonical orbital energies, for each virtual triple a >= b >= c (weight 1/6 when all three
   !! coincide, 1/2 when two do, 1 otherwise, folded into the denominator) and each of the six permutations p of (a,b,c):
   !!
   !!     W_p(i,j,k) = sum_f (i a_p|f b_p) t2(k,j,c_p,f)  -  sum_m (i a_p|j m) t2(m,k,b_p,c_p)    ((a_p,b_p,c_p) = perm_p(a,b,c))
   !!     V_p(i,j,k) = (i a_p|j b_p) t1(k,c_p)                 (the disconnected term; the t2 f_ov term vanishes: canonical)
   !!     Z_p = [4 X(i,j,k) + X(k,i,j) + X(j,k,i) - 2 X(k,j,i) - 2 X(i,k,j) - 2 X(j,i,k)] / D3,   X = W_p + V_p / 2,
   !!     D3 = e_i + e_j + e_k - e_a - e_b - e_c                                                          (`triples_r3`)
   !!     E(T) = 2 sum_{abc} sum_p sum_ijk Z_p(i,j,k) [ sum_q W_WMAP(p,q)(perm_q(i,j,k)) ]
   !!
   !! the two-electron integrals being the fitted ones of `ints`. PySCF's `ccsd_t_slow.kernel` is the same sum with
   !! the loops written out. The paper's Eq. (1) restriction is wrong; the loops here restrict a >= b >= c over all
   !! (i,j,k), which is the form that sums every distinct virtual triple once.
   !!
   !! DEVIATIONS FROM THE SOURCE. The two `!$omp parallel do` repacks (the t2 repack into tt and the ooov repack into
   !! oop) run serially here, so the first-touch placement of those arrays across sockets, which the source relied on, is
   !! lost; the values are identical.
   !!
   !! THREE INDEX IDENTITIES let the blocks be read straight out of the ones held, so no transposed copy of ovvv
   !! (the largest block; built for the call from the factors by `ints%fill_ovvv`, since `ints` no longer holds it) is made:
   !!
   !!     vvov(a,b,i,f) = ovvv(i,a,f,b)     vooo(a,i,j,m) = ooov(j,m,i,a)     vvoo(a,b,i,j) = ovov(i,a,j,b)
   !!
   !! COST AND MEMORY. The particle half of W is O(no^3 nv^4) flops (about 2 no^3 nv^4 in all), the hole half O(no^4 nv^3).
   !! No t3 is ever held. Shared arrays: ovvv (no nv^3), tt (nv, no^2 nv) the repacked t2 and oop (no^3, nv) the repacked ooov. Per
   !! thread, with cb the c batch (capped at nv for the allocation): W 6 no^3 cb, Z 6 no^3, X and D3 2 no^3, the gemm
   !! operands 2 no^3 cb + no nv + nv cb no, all doubles. For no = 25, nv = 130 and cb = 32 that is 85 MB + 16 MB shared
   !! and about 34 MB per thread.
   !!
   !! HOST ONLY (this routine). `rccsd_triples_finish` runs a device version in a device build (`opts%use_device` defaults
   !! to true there, false in a host build) and this reference otherwise: `opts%device_routine` picks the one driven by
   !! occupied triples (trc_rccsd_triples_ijk, the default) or the one driven by virtual triples (trc_rccsd_triples_dev).
   !! The reference reads `ints%b_ov`, `ints%b_vv`, `ints%ooov`, `ints%ovov`, `ints%eps_o`,
   !! `ints%eps_v` and `amps%t1`, `amps%t2` as they are in host memory, and never touches device data: the host copies must
   !! be current. They are after `trc_rccsd_solve` (`amps%pull`), and after `ints%build`; a caller that rewrote one of them
   !! on the device must `update self` first. Nothing here is a `do concurrent`, so under the GPU build it runs on the host
   !! unchanged. The device version needs the opposite: the device copies current.
   !!
   !! RANKS. `rccsd_triples_finish` with `opts%has_comm` and more than one rank in `opts%comm` (one rank per device) is
   !! collective. With the virtual-tiled routine (`device_routine` = _VTILE) the tiles of virtuals are dealt to the ranks
   !! instead, the ranks agree on the tile width and group (the minimum over the ranks) and the (triple, tile) energies are
   !! summed (`finish_ranks_vtile`; trc_rccsd_triples_vtile, RANKS); the rest of this paragraph is the ijk routine's.
   !! Every rank holds the same integrals and amplitudes (trc_rccsd_driver shares the amplitudes), runs the
   !! occupied-driven device routine with `device%parts` = the number of ranks and `device%part` = its rank (the caller sets
   !! neither), and keeps the energy of every triple at its canonical position, zero for the triples of other ranks.
   !! The vectors are summed over the ranks (MPI_SUM; each entry has one non-zero term, so the sum is exact whatever the
   !! order) and E(T) is the sum of the reduced vector in canonical order, on every rank: the same bits everywhere, and
   !! the one-rank value to the rounding of the per-triple sums. Failure is agreed, never inferred: every refusal of
   !! `rccsd_triples_finish` (a refused, non-finite or unconverged state, a caller-set work share, a routine without a
   !! work share: the virtual-triple routine and the host reference) is folded into the FIRST agreement, which every rank
   !! reaches (rccsd_mpi_agree_text: MIN of the refusing rank index, then that rank's message to all). If any rank
   !! refuses, all do, with the message of the lowest-numbered refusing rank. The run itself ends in a second agreement
   !! (a rank whose routine failed) before the vector reduction, so no rank returns early while another waits in a
   !! collective call. With `verbose`, rank 0 logs one line per rank: its triples and its seconds.
   !!
   !! THREADS. The loop over the pairs (a,b) is an OpenMP loop, each thread with its own W and scratch. The energy of
   !! each pair is stored in `e_pair` and summed in pair order afterwards, so the result does not depend on the thread
   !! count or the schedule. The BLAS is the host BLAS through pic_gemm (the host path of trc_linalg_t, which has no
   !! entry for host operands in the GPU build), called from the threads.
   use pic_types, only: dp, int32, int64
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_blas_interfaces, only: pic_gemm
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_set_cap, device_memory_free_bytes
   use pic_mpi_lib, only: comm_t, allreduce, MPI_MAX
   use trc_rccsd_mpi, only: rccsd_mpi_agree_text, rccsd_mpi_min_ints
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_t2store, only: trc_rccsd_t2store_t, trc_rccsd_t2store_hooks_t, rccsd_t2store_open, rccsd_t2store_close, &
                                rccsd_t2store_fill_from_whole, rccsd_t2store_fill_from_blocks, rccsd_t2store_pair_gap, &
                                rccsd_t2store_get_panel, rccsd_t2store_sync, rccsd_t2store_node_bytes
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t
   use trc_rccsd_vvstore, only: rccsd_vvstore_elements
   use trc_rccsd_stream, only: rccsd_stream_from_env, rccsd_stream_decide, trc_rccsd_stream_t, rccsd_stream_tstore_from_env, &
                               RCCSD_TSTORE_ENV
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_driver, only: trc_rccsd_state_t
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_report, only: trc_rccsd_job_rate_t, rccsd_report_job, rccsd_report_rate, rccsd_report_spread
   use trc_si, only: si_string
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_dev_options_t, rccsd_triples_dev_run
   use trc_rccsd_triples_vtile, only: trc_rccsd_triples_vtile_stats_t, rccsd_triples_vtile_run, &
                                      rccsd_triples_vtile_plan_widths, rccsd_triples_vtile_streamed, &
                                      rccsd_triples_vtile_resident_width, &
                                      rccsd_triples_vtile_tile_deal, rccsd_triples_vtile_canonical
   use trc_rccsd_triples_vblock, only: trc_rccsd_triples_vblock_options_t, trc_rccsd_triples_vblock_out_t, &
                                       rccsd_triples_vblock_compute, rccsd_triples_vblock_plan_widths, &
                                       trc_rccsd_triples_vblock_scratch_t, rccsd_triples_vblock_run_scratch, &
                                       rccsd_triples_vblock_plan_budget, rccsd_triples_vblock_host_touched, &
                                       rccsd_triples_vblock_plan_floor, rccsd_triples_vblock_units_of, &
                                       rccsd_triples_vblock_rows_resident, &
                                       rccsd_triples_vblock_canonical, rccsd_triples_vblock_deal, &
                                       rccsd_triples_vblock_plan_bytes
   use trc_rccsd_triples_ijk, only: trc_rccsd_triples_ijk_report_t, rccsd_triples_ijk_run, rccsd_triples_ijk_pair_owners, &
                                    rccsd_triples_ijk_pair_cost, rccsd_triples_ijk_pair_index, rccsd_triples_ijk_stage_host_bytes, &
                                    rccsd_triples_ijk_plan_block, rccsd_triples_ijk_agree_deal
   implicit none
   private

   public :: trc_rccsd_triples_options_t, RCCSD_TRIPLES_C_BATCH, rccsd_triples_rank_shares
   public :: RCCSD_TRIPLES_DEVICE_ABC, RCCSD_TRIPLES_DEVICE_IJK, RCCSD_TRIPLES_DEVICE_VTILE, &
                  RCCSD_TRIPLES_DEVICE_VBLOCK
   public :: rccsd_triples_reference, rccsd_triples_finish
   public :: RCCSD_TRIPLES_WMAP, rccsd_triples_energy_block

   integer, parameter :: N_TRIPLE_PERMS = 6
   real(dp), parameter :: PAIR_SYM_REL = 1.0e-12_dp
   !! t2(i,j,a,b) = t2(j,i,b,a) holds when the largest gap is at most this fraction of the largest amplitude: the test of the
   !! whole t2 (`t2_pair_symmetric`) and of the store the slabs were filled into (`t2store_build_slabs`) alike
   integer, parameter :: NFLAGS = 6  !! option flags `t2_option_mixed` compares over the ranks (each with its complement)
   integer, parameter :: MSG_LEN = 300  !! the length of a refusal message exchanged between ranks (trc_rccsd_result_t%message's)
   integer, parameter :: RCCSD_TRIPLES_C_BATCH = 32
   !! The default number of c per batched gemm; sized so a thread's W (6 no^3 doubles per c) stays in cache

   integer, parameter :: RCCSD_TRIPLES_WMAP(N_TRIPLE_PERMS, N_TRIPLE_PERMS) = reshape([ &
                                                                        1, 2, 3, 4, 5, 6, &
                                                                        2, 1, 5, 6, 3, 4, &
                                                                        3, 4, 1, 2, 6, 5, &
                                                                        4, 3, 6, 5, 1, 2, &
                                                                        5, 6, 2, 1, 4, 3, &
                                                                        6, 5, 4, 3, 2, 1], &
                                                                        [N_TRIPLE_PERMS, N_TRIPLE_PERMS], order=[2, 1])
      !! Which W pairs with which occupied permutation, for each Z. Row is the
      !! Z's virtual permutation, column the occupied one, entry the W's. The
      !! S3 multiplication table, written out rather than derived: getting the
      !! positions-versus-labels convention backwards transposes half of it
      !! into a still-symmetric, still-plausible, wrong answer.

   integer, parameter :: RCCSD_TRIPLES_DEVICE_ABC = 1
   !! the device routine driven by virtual triples a >= b >= c (trc_rccsd_triples_dev)
   integer, parameter :: RCCSD_TRIPLES_DEVICE_IJK = 2
   !! the device routine driven by occupied triples i >= j >= k (trc_rccsd_triples_ijk)
   integer, parameter :: RCCSD_TRIPLES_DEVICE_VTILE = 3
   !! the device routine in tiles of the smallest virtual index (trc_rccsd_triples_vtile), whose memory is set by the tile
   !! width and not by nv^3; over ranks the tiles are dealt to the ranks (its header, RANKS). Never the default
   integer, parameter :: RCCSD_TRIPLES_DEVICE_VBLOCK = 4
   !! the device routine in blocks of three virtual tiles and blocks of occupied orbitals (trc_rccsd_triples_vblock), whose
   !! device memory is set by the tile and block widths alone; over ranks the units are dealt to the ranks (its header).
   !! Takes t2 from the node's amplitude store (`TERCO_RCCSD_T_STORE=on`) or the device. Never the default (yet)
   integer, parameter :: DEFAULT_DEVICE_ROUTINE = RCCSD_TRIPLES_DEVICE_IJK
   !! the occupied-driven one: GEMMs sized by the virtual space (H10O5 cc-pVTZ, no 20, nv 265, GH200: see that module)

#ifdef TRC_DEVICE
   logical, parameter :: DEFAULT_USE_DEVICE = .true.   !! the GPU build runs the device version by default
#else
   logical, parameter :: DEFAULT_USE_DEVICE = .false.  !! a host build runs the reference by default: it is faster there
#endif

   type :: trc_rccsd_triples_options_t
      !! Plain values only
      integer :: c_batch = RCCSD_TRIPLES_C_BATCH  !! c per batched gemm; any value >= 1 gives the same energy
      logical :: verbose = .false.                !! one line with E(T) and the wall time
      logical :: use_device = DEFAULT_USE_DEVICE  !! `rccsd_triples_finish` runs the device version; false: this host reference
      !! The default follows the build: true under `TRC_DEVICE` (the GPU build), false in a host build, where the device
      !! version has no OpenMP over pairs and its batched gemm is a serial loop (h2o2 0.46 s against 0.17 s)
      integer :: device_routine = DEFAULT_DEVICE_ROUTINE
      !! which device routine `use_device` runs: RCCSD_TRIPLES_DEVICE_IJK (occupied triples), _ABC (virtual triples) or
      !! _VTILE (occupied triples in tiles of virtuals, one rank) or _VBLOCK (blocks of three virtual tiles)
      type(trc_rccsd_triples_dev_options_t) :: device
      !! budget, forced tile size and verbosity of the device version; `parts` and `part` are `rccsd_triples_finish`'s
      !! to set from the communicator and are refused if the caller sets them
      integer(int64) :: device_free_cap = 0_int64
      !! TEST HOOK: above 0, the free device memory every size check of `rccsd_triples_finish` sees, in bytes
      !! (trc_device_memory); 0 asks the device. Lets a host build reach the refusal of a device that is too small
      integer(int64) :: host_avail_cap = 0_int64
      !! TEST HOOK: above 0, the host memory of a node, in bytes, that the copy out of the shared (vv|P) window checks against
      !! instead of MemAvailable (`ints%unshare`)
      logical :: t2_store = .false.
      !! INTERNAL, default off, not on any CLI or C API: `rccsd_triples_finish` builds the node-shared store of the converged
      !! amplitudes (trc_rccsd_t2store, pair-major) from the whole host t2 before (T) and closes it after, whatever routine
      !! runs. Today no routine reads it, so the option measures and tests the fill: its seconds and bytes are logged at
      !! performance level and the bytes land in `result%t2_store_bytes`. It needs `has_comm` (the store is collective) and
      !! the host copy `state%amps%t2`, which the solve leaves current. Every rank of the communicator must set it alike: a
      !! mixed setting is an agreed refusal. `host_avail_cap` stands in for the node's host memory in its check
      logical :: t2_store_verify = .false.
      !! TEST HOOK: with `t2_store`, read every panel of the store back and compare it bit for bit with `state%amps%t2`; a
      !! difference on any rank refuses the (T), agreed over the ranks
      type(comm_t) :: comm
      !! The caller's communicator, a copy of its handle; read only by `rccsd_triples_finish` and only when `has_comm`
      logical :: has_comm = .false.               !! `rccsd_triples_finish` is collective over `comm` (module header, RANKS)
   end type trc_rccsd_triples_options_t

contains

   subroutine rccsd_triples_reference(ints, amps, e_t, status, opts, seconds, pair_energies)
      !! E(T) in Hartree from the host copies of `ints` and `amps`; `status` says why not when it is refused
      !!
      !! Refused, with `e_t` = 0: empty integrals, amplitudes missing or of another size than the integrals, no
      !! occupied or no virtual orbitals (an empty space has no triples; that is not a zero), a batch below 1, and a
      !! result that is NaN or infinite (a zero denominator, a NaN amplitude).
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: e_t
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      real(dp), intent(out), optional :: seconds  !! wall time of the triples
      real(dp), intent(out), allocatable, optional :: pair_energies(:)
      !! the energy of each pair (a,b), a >= b, in the order a, b (b fastest), before the factor 2; for the device check

      type(trc_rccsd_triples_options_t) :: o
      type(timer_type) :: clock
      character(len=200) :: line
      character(len=:), allocatable :: why
      real(dp), allocatable :: ovvv(:, :, :, :)
      integer :: ierr

      e_t = 0.0_dp
      if (present(seconds)) seconds = 0.0_dp
      if (present(opts)) o = opts
      why = refusal(ints, amps, o)
      if (len(why) > 0) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples: "//why)
         return
      end if
      call clock%start()
      ! The dense (ia|bc) is no longer held by `ints`: this reference builds its own host copy from the factors (host
      ! BLAS) for the call and frees it (o v^3 doubles; `refusal` keeps it within default-integer indexing).
      allocate (ovvv(ints%no, ints%nv, ints%nv, ints%nv), stat=ierr)
      if (ierr /= 0) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples: the host copy of (ia|bc) ("//to_string(ints%no)// &
                         " x "//to_string(ints%nv)//"^3 doubles) could not be allocated")
         return
      end if
      call ints%fill_ovvv(ovvv)
      call triples_correction(ints, amps%t1, amps%t2, ovvv, o%c_batch, e_t, pair_energies)
      deallocate (ovvv)
      if (present(seconds)) seconds = clock%get_elapsed_time()
      if (.not. abs(e_t) <= huge(1.0_dp)) then
         e_t = 0.0_dp
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples: E(T) is NaN or infinite (a zero denominator or a "// &
                         "non-finite amplitude or integral)")
         return
      end if
      if (o%verbose) then
         write (line, "(a,i0,a,i0,a,f20.12,a,f9.2,a)") "  rccsd (T): no ", ints%no, " nv ", ints%nv, "   E(T) ", e_t, &
            "   ", clock%get_elapsed_time(), " s"
         call global_logger%info(trim(line))
      end if
   end subroutine rccsd_triples_reference

   subroutine rccsd_triples_finish(state, status, opts)
      !! (T) for a state `trc_rccsd_solve` left: fills `state%result%e_t`, `e_ccsd_t` and `seconds_triples`
      !!
      !! Refused, with the result untouched, when the run was refused, did not converge or is not finite: (T) of
      !! amplitudes that are not a CCSD solution is not the (T) correction. A run that holds its amplitudes as per-rank slabs
      !! only (`result%slabs_only`, the whole arrays the (T) reads do not exist) is refused too, except for the vblock routine
      !! over the run's communicator: it fills the node's amplitude store from the slabs (`t2store_build_slabs`) and reads
      !! the amplitudes from it, the ooov rows of a tile from one GEMM of b_oo and b_ov. Also refused: a caller that sets
      !! `device%parts` or `device%part` (the share is set from the communicator), and, over several ranks, any (T)
      !! routine but the occupied-driven device one. Over several ranks every one of these is folded into one agreed
      !! failure flag that every rank reaches before anything else is collective: if any rank refuses, all do, and
      !! all report the message of the lowest-numbered refusing rank (module header, RANKS).
      type(trc_rccsd_state_t), intent(inout) :: state
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts

      type(trc_rccsd_triples_options_t) :: eff
      logical :: had_t2own, had_oo

      if (present(opts)) eff = opts
      call device_memory_set_cap(eff%device_free_cap)
      ! a slabs-only state is left as it was found: finish_run takes the own columns off the device for the store-fed run, and
      ! they go back here, on every way out of it (a refusal, a failed store, the run)
      had_t2own = state%result%slabs_only .and. state%amps%t2own_mapped
      had_oo = state%result%slabs_only .and. state%ints%oo_mapped
      call finish_run(state, status, eff)
      if (had_t2own) call remap_t2own(state)
      if (had_oo) call remap_oo(state)
      call device_memory_set_cap(0_int64)
   end subroutine rccsd_triples_finish

   subroutine remap_oo(state)
      !! The own columns of oooo, ooov, oovv and ovov back on the device after a (T) that took them off (`unmap_oo`), as
      !! `remap_t2own`: when they do not fit they stay on the host, `oo_mapped` false (the device (T) routines refuse then,
      !! `oo_check`), and one warning names the reason. Local, no MPI call
      type(trc_rccsd_state_t), intent(inout) :: state

      logical :: mapped
      character(len=MSG_LEN) :: why

      if (state%ints%oo_mapped .or. .not. allocated(state%ints%ovov)) return
      call state%ints%map_oo(mapped, why)
      if (mapped .and. state%ints%oo_mapped) return
      call global_logger%warning("  rccsd (T): the own-column integrals do not map back onto the device after the (T): "// &
                                 "they stay on the host (oo_mapped is false): "//trim(why))
   end subroutine remap_oo

   subroutine remap_t2own(state)
      !! The own columns of t2 back on the device after a (T) that took them off. When they do not fit the amplitudes stay on
      !! the host, `t2own_mapped` false, and one warning names the bytes. Local, no MPI call: nothing branches on the flag
      !! across ranks (the iterations that read `t2own` on the device are not run again on a slabs-only state)
      type(trc_rccsd_state_t), intent(inout) :: state

      logical :: mapped

      if (state%amps%t2own_mapped .or. .not. allocated(state%amps%t2own)) return
      call state%amps%map_t2own(mapped)
      if (mapped) return
      call global_logger%warning("  rccsd (T): the own columns of t2 ("// &
                                 to_string(8_int64*size(state%amps%t2own, kind=int64))//" bytes) do not fit back on the "// &
                                 "device after the (T): the amplitudes stay on the host (t2own_mapped is false)")
   end subroutine remap_t2own

   subroutine apply_t_store_env(state, opts, ranks, message)
      !! TERCO_RCCSD_T_STORE=on turns on the store-fed occupied-driven (T) (`opts%device%store_fed`, and so the store build) for
      !! a run that uses the ijk device routine; for another routine it is ignored with a log line. The variable is read here,
      !! where `ranks` is known, and a bad value is `message` (blank otherwise), which the caller folds into the reason it
      !! agrees over the ranks: a rank that returned early on it would leave the others in a collective call. Without a
      !! communicator the store-fed route is refused (`refusal_reason`): the store is collective, and pic-mpi's `comm_world`
      !! would be a collective duplicate of the world that a caller without MPI cannot make. The log lines are rank 0's
      type(trc_rccsd_state_t), intent(in) :: state
      type(trc_rccsd_triples_options_t), intent(inout) :: opts
      logical, intent(in) :: ranks
      character(len=*), intent(out) :: message

      integer :: mode
      logical :: speaks

      call rccsd_stream_tstore_from_env(mode, message)
      if (len_trim(message) > 0 .or. mode /= 1) return
      speaks = .true.
      if (ranks) speaks = opts%comm%rank() == 0
      if (.not. (use_device(opts) .and. (device_routine(opts) == RCCSD_TRIPLES_DEVICE_IJK .or. &
                                         device_routine(opts) == RCCSD_TRIPLES_DEVICE_VBLOCK))) then
         if (speaks) then
            call global_logger%info("  rccsd (T): "//RCCSD_TSTORE_ENV//"=on is ignored: the (T) routine is "// &
                                    "neither the occupied-driven (ijk) nor the vblock device one")
         end if
         return
      end if
      if (state%result%refused .or. .not. state%result%converged) return
      opts%device%store_fed = .true.
      if (speaks .and. opts%has_comm) then
         call global_logger%info("  rccsd (T): "//RCCSD_TSTORE_ENV//"=on: the "// &
                                 trim(merge("vblock         ", "occupied-driven", &
                                            device_routine(opts) == RCCSD_TRIPLES_DEVICE_VBLOCK))// &
                                 " (T) reads t2 from the node's amplitude store (store-fed route)")
      end if
   end subroutine apply_t_store_env

   subroutine finish_run(state, status, opts)
      !! The body of `rccsd_triples_finish`, which sets and clears the test hook's cap around it
      type(trc_rccsd_state_t), intent(inout) :: state
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_options_t), intent(inout) :: opts

      character(len=MSG_LEN) :: reason, env_reason
      logical :: ranks, failed, anyone, mapped, mixed
      integer(int64) :: hook
      type(trc_rccsd_t2store_t) :: t2store

      ! what the vblock (T) reports of its plan is set on success only: a refusal, a failed run or another routine leaves zeros
      state%result%triples_tile = 0
      state%result%triples_block = 0
      state%result%triples_units = 0
      state%result%triples_free_bytes = -1_int64
      ranks = .false.
      if (opts%has_comm) ranks = opts%comm%size() > 1
      call apply_t_store_env(state, opts, ranks, env_reason)
      ! the amplitudes are the ranks' slabs: only the store-fed vblock routine reads them (refusal_reason says so otherwise)
      if (state%result%slabs_only .and. vblock_routine(opts) .and. opts%has_comm) opts%device%store_fed = .true.
      call refusal_reason(state, opts, ranks, reason)
      if (len_trim(env_reason) > 0) reason = "trc_rccsd_triples: "//trim(env_reason)
      if (ranks) then
         ! the store option is collective: one rank with it and another without would leave the first in a collective call
         call t2_option_mixed(opts, mixed)
         if (mixed .and. len_trim(reason) == 0) then
            reason = "trc_rccsd_triples: t2_store or the store-fed route is set on some ranks only"
         end if
      end if
      failed = len_trim(reason) > 0
      anyone = failed
      if (ranks) then
         anyone = rccsd_mpi_agree_text(opts%comm, reason, failed)
      end if
      if (anyone) then
         call status%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      if (store_fed_route(opts)) then
         ! The route reads none of oooo, ooov, oovv, ovov and not t2 on the device (the latter two from the node's host store and
         ! the host ooov): they go off it before anything else is mapped or planned, so that the check of (vv|P) below and the
         ! planner see the memory (more integral slices). Local, no MPI call; a later resident (T) maps them again. The host t2
         ! is current without a copy: the solve ends with `amps%pull` (the other ranks hold the broadcast one), and it is what
         ! the store is filled from below
         call state%ints%unmap_oo()
         call state%amps%unmap_t2()
         ! the slabs' own columns are on the host (`keep_slabs`) and in the store from here: off the device, back on it by
         ! `rccsd_triples_finish` on every path out
         if (state%result%slabs_only) call state%amps%unmap_t2own()
      end if
      ! A (vv|P) still in the node's shared window (the run left it there) is copied out for a device routine that reads the
      ! whole array on the device (ijk, and the virtual-triple one): after a check of the host memory, agreed over the ranks,
      ! and a refusal that names the bytes. The host reference reads the window itself (`ints%fill_ovvv`) and so do the
      ! virtual-tiled and vblock routines, which stream what they need from it: no private copy and no mapping for those.
      if (state%ints%vv_store%is_open() .and. use_device(opts) .and. .not. host_rows_routine(opts)) then
         reason = ""
         hook = opts%host_avail_cap
         call state%ints%unshare(reason, hook)
         failed = len_trim(reason) > 0
         anyone = failed
         if (ranks) anyone = rccsd_mpi_agree_text(opts%comm, reason, failed)
         if (anyone) then
            ! t2own and the own-column integrals are put back by `rccsd_triples_finish`, on this exit as on every other
            call status%set(ERROR_VALIDATION, "trc_rccsd_triples: "//trim(reason))
            return
         end if
         call state%ints%map_vv(mapped)
      end if
      ! (vv|P) was mapped above, before the blocks and t2 come back (below): a shortage refuses the blocks, with their own
      ! reason, and never leaves the run without the array every routine needs
      state%result%t2_store_bytes = 0_int64
      if (opts%t2_store .or. opts%device%store_fed) then
         call t2store_build(state, opts, t2store, reason)
         failed = len_trim(reason) > 0
         anyone = rccsd_mpi_agree_text(opts%comm, reason, failed)
         if (anyone) then
            call rccsd_t2store_close(t2store)
            call status%set(ERROR_VALIDATION, "trc_rccsd_triples: "//trim(reason))
            return
         end if
         state%result%t2_store_bytes = rccsd_t2store_node_bytes(state%ints%no, state%ints%nv)
      end if
      if (use_device(opts) .and. .not. store_fed_route(opts)) then
         ! a resident routine reads t2, oooo, ooov, oovv and ovov on the device: back on it if a store-fed (T) took them off. A
         ! rank that cannot map them says why, and the agreement is made on every rank, mapped or not, so that no rank is left in it
         reason = ""
         if (.not. state%ints%oo_mapped) call state%ints%map_oo(mapped, reason)
         if (len_trim(reason) == 0) call state%amps%map_t2(mapped, reason)
         failed = len_trim(reason) > 0
         anyone = failed
         if (ranks) anyone = rccsd_mpi_agree_text(opts%comm, reason, failed)
         if (anyone) then
            call rccsd_t2store_close(t2store)
            call status%set(ERROR_VALIDATION, "trc_rccsd_triples: "//trim(reason))
            return
         end if
      end if
      call finish_compute(state, status, opts, ranks, t2store)
      call rccsd_t2store_close(t2store)
   end subroutine finish_run

   subroutine finish_compute(state, status, opts, ranks, t2store)
      !! The (T) itself, once the run is accepted and, when asked, the amplitude store is built: the routine the options pick,
      !! over the ranks of `opts%comm` when `ranks`
      type(trc_rccsd_state_t), intent(inout) :: state
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      logical, intent(in) :: ranks
      type(trc_rccsd_t2store_t), intent(in) :: t2store  !! open when the store-fed route is asked for, else unused

      real(dp) :: e_t, seconds
      type(trc_rccsd_triples_vtile_stats_t) :: stats
      type(trc_rccsd_triples_vblock_options_t) :: vopt
      type(trc_rccsd_triples_vblock_out_t) :: vout
      type(trc_rccsd_triples_ijk_report_t) :: report
      integer(int64) :: free_bytes
      logical :: fits

      if (host_rows_routine(opts)) call vtile_prepare(state%ints, device_options(opts), vblock_routine(opts))
      call log_start(state, opts, ranks)
      if (ranks) then
         call finish_ranks(state, status, opts, t2store)
         return
      end if
      if (use_device(opts) .and. device_routine(opts) == RCCSD_TRIPLES_DEVICE_IJK) then
         call rccsd_triples_ijk_run(state%ints, state%amps, e_t, status, device_options(opts), report, store=t2store)
         seconds = report%seconds
      else if (use_device(opts) .and. device_routine(opts) == RCCSD_TRIPLES_DEVICE_VTILE) then
         call rccsd_triples_vtile_run(state%ints, state%amps, e_t, status, device_options(opts), stats)
         seconds = stats%seconds
      else if (use_device(opts) .and. device_routine(opts) == RCCSD_TRIPLES_DEVICE_VBLOCK) then
         free_bytes = device_memory_free_bytes()
         call vblock_plan(state%ints, device_options(opts), vopt, 1, fits)
         if (.not. fits) then
            call status%set(ERROR_VALIDATION, vblock_floor_refusal(state%ints, vopt, [real(free_bytes, dp)/2.0_dp**30]))
            return
         end if
         vopt%verbose = opts%verbose
         if (vopt%store_fed) then
            call rccsd_triples_vblock_compute(state%ints, state%amps, e_t, status, vopt, vout, t2store)
         else
            call rccsd_triples_vblock_compute(state%ints, state%amps, e_t, status, vopt, vout)
         end if
         seconds = vout%stats%seconds
         if (.not. status%has_error()) then
            ! one rank runs every unit of the tiles the plan chose
            state%result%triples_tile = min(vopt%virtual_tile, state%ints%nv)
            state%result%triples_block = min(vopt%occ_block, state%ints%no)
            state%result%triples_units = int(rccsd_triples_vblock_units_of(state%ints%nv, state%result%triples_tile))
            state%result%triples_free_bytes = free_bytes
         end if
      else if (use_device(opts)) then
         call rccsd_triples_dev_run(state%ints, state%amps, e_t, status, device_options(opts), seconds)
      else
         call rccsd_triples_reference(state%ints, state%amps, e_t, status, opts, seconds)
      end if
      if (status%has_error()) return
      state%result%e_t = e_t
      state%result%e_ccsd_t = state%result%e_ccsd + e_t
      state%result%seconds_triples = seconds
      state%result%has_triples = .true.
   end subroutine finish_compute

   subroutine t2_option_mixed(opts, mixed)
      !! True on every rank when `opts%t2_store`, `opts%device%store_fed` or `opts%t2_store_verify` is not the same on all
      !! ranks of `opts%comm`;
      !! collective over it
      type(trc_rccsd_triples_options_t), intent(in) :: opts
      logical, intent(out) :: mixed

      integer(int32) :: flags(NFLAGS)

      flags(1) = merge(1_int32, 0_int32, opts%t2_store)
      flags(2) = 1_int32 - flags(1)
      flags(3) = merge(1_int32, 0_int32, opts%device%store_fed)
      flags(4) = 1_int32 - flags(3)
      flags(5) = merge(1_int32, 0_int32, opts%t2_store_verify)
      flags(6) = 1_int32 - flags(5)
      call allreduce(opts%comm, flags, op=MPI_MAX)
      mixed = (flags(1) == 1 .and. flags(2) == 1) .or. (flags(3) == 1 .and. flags(4) == 1) .or. &
              (flags(5) == 1 .and. flags(6) == 1)
   end subroutine t2_option_mixed

   subroutine t2store_build(state, opts, store, reason)
      !! `opts%t2_store`: open the node-shared store for the amplitudes of `state` and fill it from the whole host t2 each
      !! rank holds (no message between nodes: every rank writes its share of the columns into its node's window), with the
      !! seconds and bytes logged. `reason` is blank on success; the store is open exactly then. Collective over `opts%comm`.
      type(trc_rccsd_state_t), intent(in) :: state
      type(trc_rccsd_triples_options_t), intent(in) :: opts
      type(trc_rccsd_t2store_t), intent(inout) :: store
      character(len=*), intent(out) :: reason

      type(timer_type) :: clock
      real(dp), allocatable :: panel(:, :, :, :)
      integer :: no, nv, f0, f1
      logical :: filled, got
      integer(int64) :: bytes, extra
      type(trc_rccsd_t2store_hooks_t) :: hooks
      type(trc_rccsd_triples_vblock_options_t) :: vopt

      reason = ""
      if (state%result%slabs_only) then
         call t2store_build_slabs(state, opts, store, reason)
         return
      end if
      no = state%ints%no
      nv = state%ints%nv
      hooks%avail_cap = opts%host_avail_cap
      if (opts%comm%rank() == 0) then
         bytes = rccsd_t2store_node_bytes(no, nv)
         if (state%ints%vv_store%is_open()) bytes = bytes + 8_int64*rccsd_vvstore_elements(nv, state%ints%naux)
         call global_logger%info("  rccsd (T): the shared-memory windows of this node will hold "// &
                                 to_string(real(bytes, dp)/2.0_dp**30, "f9.3")//" GiB (amplitudes t2 "// &
                                 to_string(real(rccsd_t2store_node_bytes(no, nv), dp)/2.0_dp**30, "f9.3")// &
                                 " GiB, plus (vv|P) when it is shared)")
      end if
      call clock%start()
      extra = 0_int64
      if (opts%device%store_fed .and. opts%device_routine == RCCSD_TRIPLES_DEVICE_VBLOCK) then
         ! the host twins of the vblock scratch the run touches, with the rows on the host (the larger of the two sources)
         call vblock_plan(state%ints, device_options(opts), vopt)
         extra = rccsd_triples_vblock_host_touched(no, nv, state%ints%naux, vopt%virtual_tile, vopt%occ_block, .true., .true.)
      else if (opts%device%store_fed) then
         extra = rccsd_triples_ijk_stage_host_bytes(no, nv, opts%device%stage_bytes)
      end if
      call rccsd_t2store_open(store, opts%comm, no, nv, reason, extra=extra, hooks=hooks)
      if (len_trim(reason) > 0) return
      call rccsd_t2store_fill_from_whole(store, state%amps%t2, filled)
      call clock%stop()
      if (.not. filled) reason = "the amplitude store could not be filled"
      if (opts%t2_store_verify .and. filled) then
         ! panels of a few columns at a time: the bytes of one are bounded by o^2 v times the width
         do f0 = 1, nv, 4
            f1 = min(f0 + 3, nv)
            allocate (panel(no, no, nv, f1 - f0 + 1))
            call rccsd_t2store_get_panel(store, f0, f1, panel, got)
            if (.not. got .or. any(transfer(panel, [0_int64]) /= transfer(state%amps%t2(:, :, :, f0:f1), [0_int64]))) then
               reason = "the amplitude store does not hold the converged t2 (columns "//to_string(f0)//" to "//to_string(f1)//")"
            end if
            deallocate (panel)
         end do
         call rccsd_t2store_sync(store)
      end if
      if (opts%comm%rank() == 0) then
         call global_logger%performance("  rccsd (T): amplitude store filled from the whole t2 in "// &
                                        to_string(clock%get_elapsed_time(), "f9.3")//" s, "// &
                                        to_string(real(rccsd_t2store_node_bytes(no, nv), dp)/2.0_dp**30, "f9.3")//" GiB per node")
      end if
   end subroutine t2store_build

   subroutine t2store_build_slabs(state, opts, store, reason)
      !! `t2store_build` for amplitudes that are the ranks' slabs only (`result%slabs_only`): open the node's store and fill it
      !! from `amps%t2own`, each rank's two runs of columns of the slab route's layout (trc_rccsd_layout), with the slabs sent
      !! between nodes (`rccsd_t2store_fill_from_blocks`): no rank ever holds a whole o^2 v^2 array, the node holds one window.
      !! A rank whose `t2own` is not the slab its place in the layout owns refuses (agreed before anything collective), which
      !! also catches a (T) over another communicator than the solve's. The vblock route reads the store as the amplitudes of
      !! the swapped occupied pair, which needs t2(i,j,a,b) = t2(j,i,b,a): the whole-t2 test (`t2_pair_symmetric`) cannot run
      !! here, no rank has the array and a pair's two halves are on different ranks, so the window is tested after the fill,
      !! every rank of every node reading its share of the pairs (`rccsd_t2store_pair_gap`), the three numbers reduced over the
      !! run communicator, with the same bound and the same finiteness rule. `reason` is blank on success, the same text on every
      !! rank when it is not; the store is open exactly then. Collective over `opts%comm`; no internal procedures.
      type(trc_rccsd_state_t), intent(in) :: state
      type(trc_rccsd_triples_options_t), intent(in) :: opts
      type(trc_rccsd_t2store_t), intent(inout) :: store
      character(len=*), intent(out) :: reason

      type(timer_type) :: clock
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_t2store_hooks_t) :: hooks
      type(trc_rccsd_triples_vblock_options_t) :: vopt
      real(dp) :: gap, big
      real(dp), allocatable :: x(:)
      integer(int64) :: extra
      integer(int32) :: flag(1)
      integer :: no, nv, rank, nranks, r
      integer, allocatable :: cols(:)
      logical :: failed, anyone, laid, filled, finite

      no = state%ints%no
      nv = state%ints%nv
      rank = opts%comm%rank()
      nranks = opts%comm%size()
      reason = ""
      call lay%init(no, nv, nranks, laid)
      if (laid) sl = lay%dslab(rank)
      if (.not. laid) then
         reason = "the slab layout of "//to_string(nranks)//" ranks is not valid for o "//to_string(no)//", v "//to_string(nv)
      else if (.not. allocated(state%amps%t2own)) then
         reason = "rank "//to_string(rank)//" holds no own columns of t2 (t2own)"
      else if (any(shape(state%amps%t2own) /= [no, no, nv, sl%ncol])) then
         reason = "rank "//to_string(rank)//" holds "//to_string(size(state%amps%t2own, 4))//" columns of t2, the layout of "// &
                  to_string(nranks)//" ranks gives it "//to_string(sl%ncol)//" (the (T) must run over the communicator of "// &
                  "the solve)"
      else if (state%ints%own_cols) then
         if (state%ints%own%first1 /= sl%first1 .or. state%ints%own%count1 /= sl%count1 .or. &
             state%ints%own%first2 /= sl%first2 .or. state%ints%own%count2 /= sl%count2) then
            reason = "rank "//to_string(rank)//": the columns of the integrals are not the layout's (another communicator?)"
         end if
      end if
      failed = len_trim(reason) > 0
      anyone = rccsd_mpi_agree_text(opts%comm, reason, failed)
      if (anyone) return
      if (rank == 0) then
         call global_logger%info("  rccsd (T): the amplitudes are the ranks' slabs: the shared-memory window of this node "// &
                                 "will hold "//to_string(real(rccsd_t2store_node_bytes(no, nv), dp)/2.0_dp**30, "f9.3")// &
                                 " GiB (amplitudes t2)")
      end if
      call clock%start()
      hooks%avail_cap = opts%host_avail_cap
      call vblock_plan(state%ints, device_options(opts), vopt)
      ! the host twins the run touches: the rows of (vv|P) and the panel, not the ooov rows (a GEMM on the device makes them)
      extra = rccsd_triples_vblock_host_touched(no, nv, state%ints%naux, vopt%virtual_tile, vopt%occ_block, .true., .true., &
                                                .false.)
      ! each rank receives the largest slab of another node's ranks routed to it (`fill_from_blocks`), and none on one node:
      ! the host check counts exactly that buffer, from the columns of every rank's slab
      allocate (cols(nranks))
      do r = 0, nranks - 1
         cols(r + 1) = lay%nb(r)
      end do
      call rccsd_t2store_open(store, opts%comm, no, nv, reason, extra=extra, hooks=hooks, cols_of_rank=cols)
      if (len_trim(reason) > 0) return
      call rccsd_t2store_fill_from_blocks(store, opts%comm, sl, state%amps%t2own, filled, reason)
      ! `filled` is the same on every rank by the fill's own agreements; one more reduction makes it certain before the next
      ! collective call, so that a rank that did not fill cannot leave the others in it
      flag(1) = merge(0_int32, 1_int32, filled)
      call allreduce(opts%comm, flag, op=MPI_MAX)
      if (flag(1) /= 0) then
         if (len_trim(reason) == 0) reason = "the amplitude store could not be filled from the slabs"
         call rccsd_t2store_close(store)
         return
      end if
      call rccsd_t2store_pair_gap(store, gap, big, finite)
      x = [gap, big, merge(0.0_dp, 1.0_dp, finite)]
      call allreduce(opts%comm, x, op=MPI_MAX)
      if (x(3) > 0.5_dp .or. .not. x(1) <= PAIR_SYM_REL*x(2)) then
         reason = "the vblock store route needs pair-symmetric amplitudes, t2(i,j,a,b) = t2(j,i,b,a), which the converged "// &
                  "slabs lack (largest gap "//to_string(x(1), "es9.2")//", largest amplitude "//to_string(x(2), "es9.2")// &
                  "), or they are not finite"
         call rccsd_t2store_close(store)
         return
      end if
      call clock%stop()
      if (rank == 0) then
         call global_logger%performance("  rccsd (T): amplitude store filled from the slabs in "// &
                                        to_string(clock%get_elapsed_time(), "f9.3")//" s (pair symmetry checked, gap "// &
                                        to_string(x(1), "es9.2")//")")
      end if
   end subroutine t2store_build_slabs

   subroutine refusal_reason(state, opts, ranks, reason)
      !! Why this rank cannot run (T): blank when it can. Local, no MPI call.
      type(trc_rccsd_state_t), intent(in) :: state
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      logical, intent(in) :: ranks
      character(len=*), intent(out) :: reason

      reason = ""
      if (state%result%refused) then
         reason = "trc_rccsd_triples: the CCSD run was refused; there are no amplitudes for (T)"
      else if (.not. state%result%finite) then
         reason = "trc_rccsd_triples: the CCSD run hit a non-finite value; (T) needs its amplitudes"
      else if (.not. state%result%converged) then
         reason = "trc_rccsd_triples: the CCSD run did not converge; (T) needs its amplitudes"
      else if (state%result%slabs_only) then
         ! only the store-fed vblock routine over the run's communicator reads the slabs (`finish_run` set `store_fed` for it)
         if (.not. present(opts)) then
            reason = "trc_rccsd_triples: the amplitudes are held as per-rank slabs (the converged t2 was not gathered) and the "// &
                     "(T) needs the whole arrays"
         else if (.not. (opts%use_device .and. opts%device_routine == RCCSD_TRIPLES_DEVICE_VBLOCK)) then
            reason = "trc_rccsd_triples: the amplitudes are held as per-rank slabs (the converged t2 was not gathered) and "// &
                     "this (T) routine needs the whole arrays: run --cc-triples vblock, which reads them from the node's "// &
                     "amplitude store"
         else if (.not. opts%has_comm) then
            reason = "trc_rccsd_triples: the amplitudes are held as per-rank slabs and the vblock (T) reads them from the "// &
                     "node's amplitude store, which needs the run's communicator (has_comm; trc_set_comm from the C API)"
         end if
      end if
      if (len_trim(reason) > 0 .or. .not. present(opts)) return
      if (opts%device%store_fed) then
         if (.not. (opts%use_device .and. (opts%device_routine == RCCSD_TRIPLES_DEVICE_IJK .or. &
                                           opts%device_routine == RCCSD_TRIPLES_DEVICE_VBLOCK))) then
            reason = "trc_rccsd_triples: the store-fed route is the ijk or vblock device routine's (use_device)"
            return
         end if
      end if
      if ((opts%t2_store .or. opts%device%store_fed) .and. .not. opts%has_comm) then
         reason = "trc_rccsd_triples: the amplitude store (t2_store, the store-fed route, "//RCCSD_TSTORE_ENV//"=on) needs the "// &
                  "run's communicator (has_comm; trc_set_comm from the C API): the store is collective"
         return
      end if
      if ((opts%t2_store .or. opts%device%store_fed) .and. .not. allocated(state%amps%t2) .and. &
          .not. state%result%slabs_only) then
         reason = "trc_rccsd_triples: t2_store needs the whole host t2, which this state does not hold"
         return
      end if
      if (opts%device%store_fed .and. opts%device_routine == RCCSD_TRIPLES_DEVICE_VBLOCK .and. &
          .not. state%result%slabs_only) then
         ! (the slabs' symmetry is tested on the filled store, `t2store_build_slabs`)
         ! the store holds one panel per occupied pair and the vblock routine builds the swapped pair's from it, which is the
         ! amplitudes' own only for t2(i,j,a,b) = t2(j,i,b,a): a solve that did not keep that symmetry cannot take this route
         if (.not. t2_pair_symmetric(state%amps%t2)) then
            reason = "trc_rccsd_triples: the vblock store route needs pair-symmetric amplitudes, t2(i,j,a,b) = "// &
                     "t2(j,i,b,a), which this state's t2 lacks (or is not finite); run the vblock routine without "// &
                     RCCSD_TSTORE_ENV//"=on, on the device t2"
            return
         end if
      end if
      if (opts%device%parts /= 1 .or. opts%device%part /= 0) then
         reason = "trc_rccsd_triples: device%parts is "//to_string(opts%device%parts)//" and device%part "// &
                  to_string(opts%device%part)//"; rccsd_triples_finish sets the work share from the communicator "// &
                  "(opts%comm), use the scratch API to run one part by hand"
      else if (ranks) then
         if (.not. (opts%use_device .and. (opts%device_routine == RCCSD_TRIPLES_DEVICE_IJK .or. &
                                           opts%device_routine == RCCSD_TRIPLES_DEVICE_VTILE .or. &
                                           opts%device_routine == RCCSD_TRIPLES_DEVICE_VBLOCK))) then
            reason = "trc_rccsd_triples: over several MPI ranks only the occupied-driven (--cc-triples ijk), "// &
                     "virtual-tiled (vtile) and vblock device routines share the work; the virtual-triple "// &
                     "routine and the host reference run on one rank"
         end if
      end if
   end subroutine refusal_reason

   subroutine log_start(state, opts, ranks)
      !! The line before (T) starts: it runs for tens of seconds to many minutes and prints nothing until it ends.
      !! Rank 0 only, and only when the caller asked for output.
      type(trc_rccsd_state_t), intent(in) :: state
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      logical, intent(in) :: ranks

      character(len=:), allocatable :: line
      logical :: ijk
      integer :: no

      if (.not. present(opts)) return
      if (.not. opts%verbose) return
      if (ranks) then
         if (opts%comm%rank() /= 0) return
      end if
      no = state%ints%no
      ijk = (ranks .and. .not. host_rows_routine(opts)) .or. &
            (use_device(opts) .and. device_routine(opts) == RCCSD_TRIPLES_DEVICE_IJK)
      line = "  rccsd (T): starting, "
      if (use_device(opts) .and. device_routine(opts) == RCCSD_TRIPLES_DEVICE_VTILE) then
         line = line//"virtual-tiled routine"
      else if (use_device(opts) .and. device_routine(opts) == RCCSD_TRIPLES_DEVICE_VBLOCK) then
         line = line//"vblock routine"
      else if (ijk) then
         line = line//"occupied-driven routine"
      else if (use_device(opts)) then
         line = line//"tiled routine"
      else
         line = line//"host reference routine"
      end if
      line = line//", no "//to_string(no)//" nv "//to_string(state%ints%nv)
      if (ijk) line = line//", "//to_string(no*(no + 1)/2)//" (i,j) pairs"
      if (ranks) line = line//" over "//to_string(opts%comm%size())//" ranks"
      call global_logger%info(line)
   end subroutine log_start

   subroutine finish_ranks(state, status, opts, t2store)
      !! `rccsd_triples_finish` over the ranks of `opts%comm` once every rank has agreed it can run; collective
      type(trc_rccsd_state_t), intent(inout) :: state
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_options_t), intent(in) :: opts
      type(trc_rccsd_t2store_t), intent(in) :: t2store

      type(trc_rccsd_triples_dev_options_t) :: dev
      type(trc_rccsd_triples_ijk_report_t) :: report
      type(error_t) :: mine
      character(len=MSG_LEN) :: reason
      real(dp), allocatable :: energies(:), share(:)
      real(dp) :: e_local, e_t
      integer(int32) :: agreed(1)
      integer(int64) :: planned_bytes
      integer :: rank, nranks, i, expect
      logical :: failed, share_ok

      rank = opts%comm%rank()
      nranks = opts%comm%size()
      if (opts%device_routine == RCCSD_TRIPLES_DEVICE_VTILE) then
         call finish_ranks_vtile(state, status, opts)
         return
      end if
      if (opts%device_routine == RCCSD_TRIPLES_DEVICE_VBLOCK) then
         call finish_ranks_vblock(state, status, opts, t2store)
         return
      end if
      dev = device_options(opts)
      dev%parts = nranks
      dev%part = rank
      dev%verbose = .false.   ! the per-part summary of the routine is each rank's; the report below is rank 0's
      ! The pairs are dealt in blocks (trc_rccsd_triples_ijk, WORK SHARE) and every rank must deal the same way or triples are
      ! lost or counted twice, while each rank's slice cache, so its block, depends on its own free memory: the smallest block
      ! any rank allows, and the side of the unit that block lets the deal balance, are agreed and every rank runs them. A rank
      ! whose plan is refused offers 0, which leaves its refusal to the run and the deal as it was
      ! The slots are planned once, here: the run takes the planned slice cache as its own (a second read of the free device
      ! memory, after the linear algebra handles exist, could leave a rank a slot short of the plan it agreed)
      agreed(1) = int(rccsd_triples_ijk_plan_block(state%ints, dev, planned_bytes), int32)
      call rccsd_mpi_min_ints(opts%comm, agreed)
      if (dev%slice_bytes == 0) dev%slice_bytes = planned_bytes
      call rccsd_triples_ijk_agree_deal(state%ints%no, nranks, dev%diagonal_triples, int(agreed(1)), dev%deal_block, &
                                        dev%block_cap)
      call rccsd_triples_ijk_run(state%ints, state%amps, e_local, mine, dev, report, energies, t2store)
      call rccsd_triples_rank_shares(state%ints%no, nranks, rank, dev%diagonal_triples, dev%deal_block, report, share, share_ok)
      ! one agreed flag before any vector moves: every rank leaves together or none does
      reason = ""
      failed = mine%has_error() .or. .not. share_ok
      if (mine%has_error()) then
         reason = mine%get_message()
      else if (.not. share_ok) then
         reason = "trc_rccsd_triples: the work-share table could not be allocated"
      end if
      if (rccsd_mpi_agree_text(opts%comm, reason, failed)) then
         call status%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      call allreduce(opts%comm, energies)
      call allreduce(opts%comm, share)
      ! canonical order, the reduced vector: the same on every rank
      e_t = 0.0_dp
      do i = 1, size(energies)
         e_t = e_t + energies(i)
      end do
      if (.not. abs(e_t) <= huge(1.0_dp)) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples: E(T) is NaN or infinite (a zero denominator or a "// &
                         "non-finite amplitude or integral)")
         return
      end if
      state%result%e_t = e_t
      state%result%e_ccsd_t = state%result%e_ccsd + e_t
      state%result%seconds_triples = maxval(share(nranks + 1:2*nranks))
      state%result%has_triples = .true.
      if (opts%verbose .and. rank == 0) then
         call log_ranks(e_t, share, nranks)
         call global_logger%info("    pairs dealt in blocks of "//to_string(dev%deal_block)//" orbitals ("// &
                                 to_string(max(agreed(1), 0))//" the slice caches allow, the smallest over the ranks)")
         expect = merge(state%ints%no, dev%deal_block, dev%block_cap == 0)
         do i = 1, nranks
            if (nint(share(7*nranks + i)) /= expect) then
               call global_logger%warning("    rank "//to_string(i - 1)//" ran blocks of "// &
                                          to_string(nint(share(7*nranks + i)))//" orbitals, not the agreed "// &
                                          to_string(expect)//": correct, but it builds more slices by GEMM (its free "// &
                                          "device memory fell between the plan and the run)")
            end if
         end do
      end if
   end subroutine finish_ranks

   subroutine finish_ranks_vtile(state, status, opts)
      !! `finish_ranks` for the virtual-tiled routine: the ranks agree on the tile width and group size, run their own
      !! tiles, and the (triple, tile) energies are summed over the ranks (trc_rccsd_triples_vtile, RANKS). Collective;
      !! no internal procedures (it calls MPI).
      type(trc_rccsd_state_t), intent(inout) :: state
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_options_t), intent(in) :: opts

      type(trc_rccsd_triples_dev_options_t) :: dev
      type(error_t) :: mine
      character(len=MSG_LEN) :: reason
      character(len=40) :: source
      real(dp), allocatable :: tiles(:, :), buffer(:), share(:), load(:), sent(:)
      type(trc_rccsd_triples_vtile_stats_t) :: stats
      integer, allocatable :: owner(:)
      integer(int32) :: widths(2)
      real(dp) :: e_local, seconds, e_t, flops
      integer :: rank, nranks, mtile, ncap, q, width_resident
      logical :: failed

      rank = opts%comm%rank()
      nranks = opts%comm%size()
      dev = device_options(opts)
      dev%parts = nranks
      dev%part = rank
      dev%verbose = .false.
      ! each rank plans with its own route (streamed or resident, `vtile_prepare`): the tile width and group are the only
      ! things the ranks must share, and the plans below are made with each rank's own staging
      ! every rank must tile the same way or tiles are lost or counted twice: the smallest width and group any rank's
      ! free device memory allows (a rank that cannot hold one virtual refuses in the run, below, for all)
      call rccsd_triples_vtile_plan_widths(state%ints, dev, mtile, ncap)
      width_resident = rccsd_triples_vtile_resident_width(state%ints, dev)
      widths = [int(mtile, int32), int(ncap, int32)]
      call rccsd_mpi_min_ints(opts%comm, widths)
      dev%virtual_tile = int(widths(1))
      dev%tile_triples = int(widths(2))
      call rccsd_triples_vtile_run(state%ints, state%amps, e_local, mine, dev, stats, tile_energies=tiles)
      seconds = stats%seconds
      flops = stats%flops
      reason = ""
      failed = mine%has_error()
      if (failed) reason = mine%get_message()
      if (rccsd_mpi_agree_text(opts%comm, reason, failed)) then
         call status%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      allocate (buffer(size(tiles)))
      buffer = reshape(tiles, [size(tiles)])
      call allreduce(opts%comm, buffer)
      tiles = reshape(buffer, shape(tiles))
      allocate (sent(2*nranks))
      sent = 0.0_dp
      sent(rank + 1) = stats%bytes_sent
      sent(nranks + rank + 1) = stats%seconds_send
      call allreduce(opts%comm, sent)
      call rccsd_triples_vtile_canonical(state%ints%no, tiles, e_t)
      call rccsd_triples_vtile_tile_deal(state%ints%nv, dev%virtual_tile, nranks, owner, load)
      allocate (share(3*nranks))
      share = 0.0_dp
      share(rank + 1) = real(count(owner == rank), dp)
      share(nranks + rank + 1) = seconds
      share(2*nranks + rank + 1) = flops
      call allreduce(opts%comm, share)
      if (.not. abs(e_t) <= huge(1.0_dp)) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples: E(T) is NaN or infinite (a zero denominator or a "// &
                         "non-finite amplitude or integral)")
         return
      end if
      state%result%e_t = e_t
      state%result%e_ccsd_t = state%result%e_ccsd + e_t
      state%result%seconds_triples = maxval(share(nranks + 1:2*nranks))
      state%result%has_triples = .true.
      if (opts%verbose .and. rank == 0) then
         call log_ranks(e_t, share, nranks, " tiles", load/max(sum(load), tiny(1.0_dp)))
         q = dev%virtual_tile
         call global_logger%info("    tile width "//to_string(q)//", groups of "//to_string(dev%tile_triples)// &
                                 " occupied triples, agreed as the minimum over the ranks")
         if (stats%streamed .and. width_resident > q) then
            call global_logger%info("    the staging of the streamed (vv|P) narrowed the tile: rank 0's resident plan "// &
                                    "would take "// &
                                    to_string(width_resident)//" virtuals")
         end if
         if (stats%streamed) then
            source = "the private host array"
            if (state%ints%vv_store%is_open()) source = "the node's shared window"
            call global_logger%info("    (vv|P) streamed from the host ("//trim(source)// &
                                    ") on every rank: "//to_string(sum(sent(1:nranks))/1.0e6_dp, "f0.1")//" MB sent in all, "// &
                                    "gather and update device "//to_string(maxval(sent(nranks + 1:2*nranks)), "f0.3")// &
                                    " s on the slowest rank")
         else
            call global_logger%info("    (vv|P) read in place on the device on every rank")
         end if
      end if
   end subroutine finish_ranks_vtile

   subroutine finish_ranks_vblock(state, status, opts, t2store)
      !! `finish_ranks` for the vblock routine: the route (the store or the device t2) is agreed already; every rank plans the
      !! tile width m from its own free device memory (and `nranks`) and the minimum is agreed (the deal of the units depends on
      !! (nv, m, parts) alone: a rank that tiled wider would lose or double units), then the block bo for that m and its minimum,
      !! so that every rank runs one plan (bo does not move a unit between ranks; it changes the arrays and the rounding of the
      !! GEMMs). A rank that cannot hold the smallest accepted plan refuses every rank first, naming each rank's free memory; a
      !! rank whose scratch refuses does the same before any rank runs a unit. The units are dealt in contiguous ranges
      !! (`parts` = ranks), each rank's vector of unit energies has zeros outside its range, and one sum over the ranks gives
      !! every unit its single non-zero term, so E(T) formed in canonical unit order is the one-part value
      !! (trc_rccsd_triples_vblock, RANKS).
      !! Collective; no internal procedures (it calls MPI).
      type(trc_rccsd_state_t), intent(inout) :: state
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_options_t), intent(in) :: opts
      type(trc_rccsd_t2store_t), intent(in) :: t2store

      type(trc_rccsd_triples_dev_options_t) :: dev
      type(trc_rccsd_triples_vblock_options_t) :: vopt
      type(trc_rccsd_triples_vblock_out_t) :: vout
      type(trc_rccsd_triples_vblock_scratch_t) :: ts
      type(trc_linalg_t) :: la
      type(error_t) :: mine
      character(len=MSG_LEN) :: reason
      real(dp), allocatable :: share(:), extra(:), load(:), free_gb(:)
      integer, allocatable :: first(:), last(:)
      integer(int32) :: width(1)
      real(dp) :: e_local, e_t
      integer(int64) :: free_bytes
      integer :: rank, nranks, q, m, bo, units
      logical :: failed, fits

      rank = opts%comm%rank()
      nranks = opts%comm%size()
      dev = device_options(opts)
      dev%verbose = .false.   ! the per-part summary of the routine is each rank's; the report below is rank 0's
      ! every rank must tile and block the same way or units are lost or counted twice, and what a rank's device holds
      ! differs: the smallest m any rank allows, then the largest block that tile lets each rank hold, and its minimum
      ! a rank whose device cannot hold the smallest accepted plan stops every rank before any of them tiles or maps anything
      call vblock_plan(state%ints, dev, vopt, nranks, fits)
      allocate (free_gb(nranks))
      free_gb = 0.0_dp
      free_bytes = device_memory_free_bytes()
      free_gb(rank + 1) = real(free_bytes, dp)/2.0_dp**30
      call allreduce(opts%comm, free_gb)
      reason = ""
      failed = .not. fits
      if (failed) reason = vblock_floor_refusal(state%ints, vopt, free_gb)
      if (rccsd_mpi_agree_text(opts%comm, reason, failed)) then
         call status%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      width(1) = int(vopt%virtual_tile, int32)
      call rccsd_mpi_min_ints(opts%comm, width)
      dev%virtual_tile = int(width(1))
      call vblock_plan(state%ints, dev, vopt, nranks)
      width(1) = int(vopt%occ_block, int32)
      call rccsd_mpi_min_ints(opts%comm, width)
      dev%occ_block = int(width(1))
      call vblock_plan(state%ints, dev, vopt, nranks)
      vopt%parts = nranks
      vopt%part = rank + 1
      vopt%verbose = .false.
      ! init, agree, run: a rank whose scratch refuses (the integral blocks, a budget, a GEMM dimension: what is local) stops every
      ! rank before any of them has run a unit; one init-run-release call on each rank had every other rank run its whole part
      ! (hours) before all refused
      call la%init(1)
      call ts%init(state%ints, vopt)
      reason = ""
      failed = ts%status%has_error()
      if (failed) reason = ts%status%get_message()
      if (rccsd_mpi_agree_text(opts%comm, reason, failed)) then
         call ts%release()
         call la%release()
         call status%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      ts%verbose = vopt%verbose
      if (vopt%store_fed) then
         call rccsd_triples_vblock_run_scratch(state%ints, state%amps, ts, la, e_local, mine, vout, t2store)
      else
         call rccsd_triples_vblock_run_scratch(state%ints, state%amps, ts, la, e_local, mine, vout)
      end if
      units = max(ts%u_last - ts%u_first + 1, 0)
      call ts%release()
      call la%release()
      reason = ""
      failed = mine%has_error()
      if (failed) reason = mine%get_message()
      if (rccsd_mpi_agree_text(opts%comm, reason, failed)) then
         call status%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      state%result%triples_units = units
      state%result%triples_free_bytes = free_bytes
      m = vopt%virtual_tile
      bo = vopt%occ_block
      state%result%triples_tile = min(m, state%ints%nv)
      state%result%triples_block = min(bo, state%ints%no)
      call allreduce(opts%comm, vout%unit_energies)
      e_t = rccsd_triples_vblock_canonical(vout%unit_energies)
      call rccsd_triples_vblock_deal(state%ints%nv, min(m, state%ints%nv), nranks, first, last, load)
      allocate (share(5*nranks), extra(3*nranks))
      share = 0.0_dp
      extra = 0.0_dp
      share(rank + 1) = real(last(rank + 1) - first(rank + 1) + 1, dp)
      share(nranks + rank + 1) = vout%stats%seconds
      share(2*nranks + rank + 1) = vout%stats%flops
      share(3*nranks + rank + 1) = real(vout%stats%bytes_store, dp)
      share(4*nranks + rank + 1) = vout%stats%seconds_feed
      extra(rank + 1) = real(vout%stats%bytes_sent, dp)
      extra(nranks + rank + 1) = vout%stats%seconds_feed
      extra(2*nranks + rank + 1) = real(vout%stats%stagings, dp)
      call allreduce(opts%comm, share)
      call allreduce(opts%comm, extra)
      if (.not. abs(e_t) <= huge(1.0_dp)) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples: E(T) is NaN or infinite (a zero denominator or a "// &
                         "non-finite amplitude or integral)")
         return
      end if
      state%result%e_t = e_t
      state%result%e_ccsd_t = state%result%e_ccsd + e_t
      state%result%seconds_triples = maxval(share(nranks + 1:2*nranks))
      state%result%has_triples = .true.
      if (opts%verbose .and. rank == 0) then
         call log_ranks(e_t, share, nranks, " units")
         call global_logger%info("    tiles of "//to_string(m)//" virtuals and blocks of "//to_string(bo)// &
                                 " occupied orbitals, each agreed as the minimum over the ranks; t2 from "// &
                                 merge("the amplitude store", "the device t2      ", vopt%store_fed))
         call log_vblock_extra(extra, nranks)
      end if
   end subroutine finish_ranks_vblock

   subroutine log_vblock_extra(extra, nranks)
      !! The vblock run's three per-rank quantities beyond `log_ranks`: the bytes sent to the device, the seconds of the
      !! gather and update device, the tile stagings. A line per rank up to `RANK_LINES` ranks, else those lines go to
      !! the verbose log and a least, mean and greatest table is printed.
      real(dp), intent(in) :: extra(:)  !! 3 nranks: bytes sent, gather and update seconds, stagings
      integer, intent(in) :: nranks

      integer, parameter :: RANK_LINES = 4  !! most ranks whose own lines are printed at the info level
      character(len=28), parameter :: NAMES(3) = [character(len=28) :: "sent to the device (GiB)", &
                                                  "gather and update (s)", "tile stagings"]
      real(dp) :: col(3, nranks)
      character(len=240) :: line
      integer :: q

      do q = 1, nranks
         line = "    rank "//to_string(q - 1)//": "//to_string(extra(q)/2.0_dp**30, "f0.3")// &
                " GiB sent to the device, gather and update device "// &
                to_string(extra(nranks + q), "f0.2")//" s, "//to_string(nint(extra(2*nranks + q)))//" tile stagings"
         if (nranks <= RANK_LINES) then
            call global_logger%info(trim(line))
         else
            call global_logger%verbose(trim(line))
         end if
      end do
      if (nranks <= RANK_LINES) return
      col(1, :) = extra(1:nranks)/2.0_dp**30
      col(2, :) = extra(nranks + 1:2*nranks)
      col(3, :) = extra(2*nranks + 1:3*nranks)
      call rccsd_report_spread("  rccsd (T):", NAMES, col)
   end subroutine log_vblock_extra

   subroutine rccsd_triples_rank_shares(no, nranks, rank, diagonal, deal_block, report, share, ok)
      !! A vector of 8 nranks: this rank's triple count at index rank + 1, its seconds at nranks + rank + 1, the GEMM
      !! flops its (T) counted at 2 nranks + rank + 1, the bytes it read from the amplitude store at 3 nranks + rank + 1,
      !! the seconds of its host gather and update device at 4 nranks + rank + 1, its slice builds by GEMM at
      !! 5 nranks + rank + 1 and by copy at 6 nranks + rank + 1, the orbitals per block it ran at
      !! 7 nranks + rank + 1, zero elsewhere, so that a sum over the ranks gathers every
      !! rank's. The count is that of the work-share table the run itself used (trc_rccsd_triples_ijk, WORK SHARE, dealt in
      !! blocks of `deal_block`), recomputed here: the routine does not hand its scratch back.
      !! `ok` is false when the table could not be allocated (the caller agrees on that with the other ranks).
      integer, intent(in) :: no, nranks, rank, deal_block
      logical, intent(in) :: diagonal
      type(trc_rccsd_triples_ijk_report_t), intent(in) :: report
      real(dp), allocatable, intent(out) :: share(:)
      logical, intent(out) :: ok

      integer, allocatable :: owner(:)
      integer :: i, j

      allocate (share(8*nranks))
      share = 0.0_dp
      share(nranks + rank + 1) = report%seconds
      share(2*nranks + rank + 1) = report%flops
      share(3*nranks + rank + 1) = real(report%store_bytes, dp)
      share(4*nranks + rank + 1) = report%seconds_stage
      share(5*nranks + rank + 1) = real(report%ngemm_builds, dp)
      share(6*nranks + rank + 1) = real(report%ncopy_builds, dp)
      share(7*nranks + rank + 1) = real(report%nblock, dp)
      call rccsd_triples_ijk_pair_owners(no, nranks, diagonal, owner, deal_block)
      ok = allocated(owner)
      if (.not. ok) return
      do i = 1, no
         do j = 1, i
            if (owner(rccsd_triples_ijk_pair_index(i, j)) == rank) then
               share(rank + 1) = share(rank + 1) + real(rccsd_triples_ijk_pair_cost(i, j, diagonal), dp)
            end if
         end do
      end do
   end subroutine rccsd_triples_rank_shares

   subroutine log_ranks(e_t, share, nranks, unit, model)
      !! Rank 0's report of a shared (T): E(T), one line per rank with its triples, its seconds and the GEMM flops it
      !! counted at the rate over its seconds, then one line for the job: the flops of all ranks over the slowest rank's
      !! seconds (the (T)'s wall time), and the mean per GPU. `share` is the gathered vector of `rccsd_triples_rank_shares`.
      !! Above `RANK_LINES` ranks the per-rank lines go to the verbose log and the least, mean and greatest of each
      !! column over the ranks are printed instead (as the CCSD's report does): 128 lines hide the spread they show.
      real(dp), intent(in) :: e_t
      real(dp), intent(in) :: share(:)
      integer, intent(in) :: nranks
      character(len=*), intent(in), optional :: unit  !! what `share(1:nranks)` counts, default " triples"
      real(dp), intent(in), optional :: model(:)      !! modelled share of each rank, shown as a percentage

      integer, parameter :: RANK_LINES = 4  !! most ranks whose own lines are printed at the info level
      integer, parameter :: MAXCOL = 9
      character(len=240) :: line, label, extra
      character(len=28) :: names(MAXCOL)
      real(dp) :: col(MAXCOL, nranks)
      type(trc_rccsd_job_rate_t) :: job
      integer :: q, k
      logical :: slices, fed

      label = " triples"
      if (present(unit)) label = unit
      slices = size(share) >= 7*nranks
      fed = .false.
      if (size(share) >= 5*nranks) fed = any(share(3*nranks + 1:4*nranks) > 0.0_dp)
      write (line, "(a,i0,a,f20.12)") "  rccsd (T): shared over ", nranks, " ranks   E(T) ", e_t
      call global_logger%info(trim(line))
      do q = 1, nranks
         write (line, "(a,i0,a,i0,a,f9.2,a)") "    rank ", q - 1, ": ", nint(share(q)), trim(label)//", ", &
            share(nranks + q), " s"
         if (present(model)) then
            write (extra, "(a,f6.1,a)") ", modelled ", 100.0_dp*model(q), " %"
            line = trim(line)//trim(extra)
         end if
         line = trim(line)//", "//si_string(share(2*nranks + q), "FLOP")//" at "// &
                si_string(rccsd_report_rate(share(2*nranks + q), share(nranks + q)), "FLOP/s")
         if (slices) then
            line = trim(line)//", slices: "//to_string(nint(share(5*nranks + q)))//" by GEMM, "// &
                   to_string(nint(share(6*nranks + q)))//" by copy"
         end if
         if (size(share) >= 5*nranks) then
            if (share(3*nranks + q) > 0.0_dp) then
               line = trim(line)//", store-fed: "//si_string(share(3*nranks + q), "B")//" read from the amplitude store, "// &
                      to_string(share(4*nranks + q), "f9.2")//" s of feed (reads, host gathers, sends to the device)"
            end if
         end if
         if (nranks <= RANK_LINES) then
            call global_logger%info(trim(line))
         else
            call global_logger%verbose(trim(line))
         end if
      end do
      if (nranks > RANK_LINES) then
         k = 0
         k = k + 1
         names(k) = trim(adjustl(label))//" computed"
         col(k, :nranks) = share(1:nranks)
         k = k + 1
         names(k) = "seconds"
         col(k, :nranks) = share(nranks + 1:2*nranks)
         k = k + 1
         names(k) = "rate (TFLOP/s)"
         col(k, :nranks) = rccsd_report_rate(share(2*nranks + 1:3*nranks), share(nranks + 1:2*nranks))/1.0e12_dp
         if (present(model)) then
            k = k + 1
            names(k) = "modelled share (%)"
            col(k, :nranks) = 100.0_dp*model(1:nranks)
         end if
         if (slices) then
            k = k + 1
            names(k) = "slices by GEMM"
            col(k, :nranks) = share(5*nranks + 1:6*nranks)
            k = k + 1
            names(k) = "slices by copy"
            col(k, :nranks) = share(6*nranks + 1:7*nranks)
         end if
         if (fed) then
            k = k + 1
            names(k) = "store read (GiB)"
            col(k, :nranks) = share(3*nranks + 1:4*nranks)/2.0_dp**30
            k = k + 1
            names(k) = "feed (s)"
            col(k, :nranks) = share(4*nranks + 1:5*nranks)
         end if
         call rccsd_report_spread("  rccsd (T):", names(:k), col(:k, :))
      end if
      job = rccsd_report_job(share(2*nranks + 1:3*nranks), maxval(share(nranks + 1:2*nranks)))
      write (line, "(a,i0,a,f9.2,a)") "    all ", nranks, " ranks: ", job%seconds, " s wall, "
      call global_logger%performance(trim(line)//" "//si_string(job%flops, "FLOP")//" at "//si_string(job%rate, "FLOP/s")// &
                                     ", "//si_string(job%per_rank, "FLOP/s")//" per GPU")
   end subroutine log_ranks

   pure function use_device(opts) result(device)
      !! The build's default (device version under `TRC_DEVICE`, else the reference) unless the caller chose
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      logical :: device

      device = DEFAULT_USE_DEVICE
      if (present(opts)) device = opts%use_device
   end function use_device

   subroutine vtile_prepare(ints, dev, vblock)
      !! Where this rank's (T) reads (vv|P) from, when the solve left a PRIVATE b_vv off the device (the slab form took it off)
      !! and the stream is not forced on: it goes back on the device, for the resident route, when it is at most a quarter of
      !! the free device memory (`rccsd_stream_decide`, the rule the CCSD's automatic stream uses), else the (T) streams it.
      !! `vv_stream` = -1 (resident asked for) maps it whenever it fits. Nothing is mapped when the window is open (no private
      !! copy exists: the (T) streams from it) or when (vv|P) is already mapped. A rank-local decision, no MPI call: the ranks
      !! need not take the same route.
      !!
      !! The vblock routine (`vblock`) reads three row tiles of (vv|P), 3 v m naux doubles, not the whole array, so with the
      !! stream on auto it maps the array only when it and the smallest plan fit in the free device memory
      !! (`rccsd_triples_vblock_rows_resident`): the rows then come from the device. Otherwise, and for `vv_stream` > 0, they
      !! come from the host; `vv_stream` = -1 maps whenever the array fits. An array the solve left mapped (one rank) is
      !! used as it is
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_triples_dev_options_t), intent(in) :: dev
      logical, intent(in) :: vblock

      type(trc_rccsd_stream_t) :: decided
      logical :: mapped

      if (.not. allocated(ints%b_vv) .or. ints%vv_mapped .or. dev%vv_stream > 0) return
      if (dev%vv_stream == 0) then
         if (vblock) then
            if (.not. rccsd_triples_vblock_rows_resident(ints%no, ints%nv, ints%naux, dev%store_fed, dev%budget_bytes, &
                                                         device_memory_free_bytes())) return
         else
            call rccsd_stream_decide(0, 0, ints%nv, ints%naux, device_memory_free_bytes(), .false., decided)
            if (decided%on) return
         end if
      end if
      call ints%map_vv(mapped)
   end subroutine vtile_prepare

   pure function store_fed_route(opts) result(fed)
      !! The store-fed (T) of the ijk or vblock routine is asked for
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      logical :: fed

      fed = .false.
      if (present(opts)) fed = opts%device%store_fed .and. opts%use_device .and. &
                               (opts%device_routine == RCCSD_TRIPLES_DEVICE_IJK .or. &
                                opts%device_routine == RCCSD_TRIPLES_DEVICE_VBLOCK)
   end function store_fed_route

   pure function vblock_routine(opts) result(vblock)
      !! The device routine is the vblock one (and a device routine is wanted)
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      logical :: vblock

      vblock = use_device(opts) .and. device_routine(opts) == RCCSD_TRIPLES_DEVICE_VBLOCK
   end function vblock_routine

   pure function host_rows_routine(opts) result(host)
      !! The routine reads (vv|P) from the host when it is not mapped (the virtual-tiled and vblock ones), so it needs
      !! neither a private copy out of the window nor a mapping
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      logical :: host

      host = vtile_routine(opts) .or. vblock_routine(opts)
   end function host_rows_routine

   subroutine vblock_plan(ints, dev, vopt, nranks, fits)
      !! The options of the vblock run of this rank: the forced tile width and block of `dev` (`virtual_tile`, `occ_block`), the
      !! others the largest the budget holds (`rccsd_triples_vblock_plan_widths` for `nranks` ranks: balanced tiles, a floor
      !! and enough units per rank); the store route and the rest from `dev`. The budget is `budget_bytes` cut to what the
      !! free device memory allows (a small conservative one when the device build cannot tell), see
      !! `rccsd_triples_vblock_plan_budget`. `fits` is false when not even the smallest accepted plan fits: the widths are
      !! then that plan's and the caller refuses. No MPI call
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_dev_options_t), intent(in) :: dev
      type(trc_rccsd_triples_vblock_options_t), intent(out) :: vopt
      integer, intent(in), optional :: nranks
      logical, intent(out), optional :: fits

      integer(int64) :: budget
      integer :: m, bo
      logical :: found

      budget = rccsd_triples_vblock_plan_budget(dev%budget_bytes, device_memory_free_bytes())
      m = dev%virtual_tile
      bo = dev%occ_block
      call rccsd_triples_vblock_plan_widths(ints%no, ints%nv, ints%naux, budget, dev%store_fed, m, bo, nranks)
      found = m > 0
      if (present(fits)) fits = found
      if (.not. found) then
         ! nothing fits: the widths of the smallest plan the planner accepts (the forced ones if given), for the refusal text
         m = merge(min(dev%virtual_tile, ints%nv), rccsd_triples_vblock_plan_floor(ints%nv), dev%virtual_tile > 0)
         bo = max(min(dev%occ_block, ints%no), 1)
      end if
      vopt%virtual_tile = m
      vopt%occ_block = bo
      vopt%budget_bytes = dev%budget_bytes
      vopt%diagonal_triples = dev%diagonal_triples
      vopt%store_fed = dev%store_fed
      vopt%t2_symmetric = dev%store_fed  ! `refusal_reason` has checked it, agreed over the ranks, before the store was built
      vopt%verbose = dev%verbose
      vopt%progress = .true.
   end subroutine vblock_plan

   function vblock_floor_refusal(ints, vopt, free_gb) result(text)
      !! The refusal of a rank whose budget does not hold the smallest accepted plan. The text is cut at MSG_LEN characters when
      !! ranks agree on it, so what the reader needs comes first: the plan's bytes (tiles of the floor width and blocks of one
      !! occupied orbital, or the forced widths) and the remedy; then a summary of the ranks' free device memory in GiB (the
      !! lowest and its rank, how many ranks' budgets cannot hold the need, how many did not know), never one entry per rank
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_options_t), intent(in) :: vopt
      real(dp), intent(in) :: free_gb(:)
      character(len=:), allocatable :: text

      integer(int64) :: need
      real(dp) :: need_gb, lowest
      integer :: q, nbelow, nunknown, lowest_rank

      need = rccsd_triples_vblock_plan_bytes(ints%no, ints%nv, ints%naux, vopt%virtual_tile, vopt%occ_block, vopt%store_fed)
      need_gb = real(need, dp)/2.0_dp**30
      nbelow = 0
      nunknown = 0
      lowest_rank = 0
      lowest = huge(1.0_dp)
      do q = 1, size(free_gb)
         if (free_gb(q) < 0.0_dp) then
            nunknown = nunknown + 1
         else
            if (rccsd_triples_vblock_plan_budget(vopt%budget_bytes, nint(free_gb(q)*2.0_dp**30, int64)) < need) nbelow = nbelow + 1
            if (free_gb(q) < lowest) then
               lowest = free_gb(q)
               lowest_rank = q - 1
            end if
         end if
      end do
      text = "trc_rccsd_triples: the vblock (T) needs "//to_string(need)//" B ("//trim(adjustl(to_string(need_gb, "f9.2")))// &
             " GiB) of device memory (tiles of "//to_string(vopt%virtual_tile)//", blocks of "//to_string(vopt%occ_block)// &
             "): give ranks more, raise --cc-triples-budget or use --cc-triples reference."
      if (lowest < huge(1.0_dp)) then
         text = text//" Lowest free "//trim(adjustl(to_string(lowest, "f9.2")))//" GiB on rank "//to_string(lowest_rank)//", "// &
                to_string(nbelow)//" of "//to_string(size(free_gb))//" ranks short."
      end if
      if (nunknown > 0) then
         text = text//" Free memory unknown on "//to_string(nunknown)//" ranks, budget "// &
                to_string(rccsd_triples_vblock_plan_budget(vopt%budget_bytes, -1_int64))//" B."
      end if
   end function vblock_floor_refusal

   function t2_pair_symmetric(t2) result(sym)
      !! True when t2(i,j,a,b) = t2(j,i,b,a) to round-off (the driver's own test of the amplitudes it starts from) and t2 is
      !! finite: one pass over t2, a non-finite element (a NaN is not <= huge) ends it. Local; the amplitudes are the same on
      !! every rank
      real(dp), intent(in) :: t2(:, :, :, :)
      logical :: sym

      real(dp), parameter :: REL = PAIR_SYM_REL
      integer :: i, j, a, b
      real(dp) :: gap, big, x

      gap = 0.0_dp
      big = 0.0_dp
      sym = .false.
      do b = 1, size(t2, 4)
         do a = 1, size(t2, 3)
            do j = 1, size(t2, 2)
               do i = 1, size(t2, 1)
                  x = t2(i, j, a, b)
                  if (.not. abs(x) <= huge(1.0_dp)) return
                  gap = max(gap, abs(x - t2(j, i, b, a)))
                  big = max(big, abs(x))
               end do
            end do
         end do
      end do
      sym = gap <= REL*big
   end function t2_pair_symmetric

   pure function vtile_routine(opts) result(vtile)
      !! The device routine is the virtual-tiled one (and a device routine is wanted)
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      logical :: vtile

      vtile = use_device(opts) .and. device_routine(opts) == RCCSD_TRIPLES_DEVICE_VTILE
   end function vtile_routine

   pure function device_routine(opts) result(routine)
      !! The default device routine unless the caller chose
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      integer :: routine

      routine = DEFAULT_DEVICE_ROUTINE
      if (present(opts)) routine = opts%device_routine
   end function device_routine

   function device_options(opts) result(d)
      !! The device options inside `opts`, with its `verbose` joined to the host one; the defaults when absent
      type(trc_rccsd_triples_options_t), intent(in), optional :: opts
      type(trc_rccsd_triples_dev_options_t) :: d

      character(len=MSG_LEN) :: message
      integer :: mode

      if (present(opts)) then
         d = opts%device
         d%verbose = opts%device%verbose .or. opts%verbose
         ! the stream forced by the environment is the same as by the option; a value that is none of the words is the
         ! build's to report (it reads the variable too), here it counts as unset
         if (d%vv_stream == 0) then
            call rccsd_stream_from_env(mode, message)
            if (len_trim(message) == 0 .and. mode > 0) d%vv_stream = 1
         end if
      end if
   end function device_options

   function refusal(ints, amps, o) result(why)
      !! Empty when the inputs can be used, else the reason
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_options_t), intent(in) :: o
      character(len=:), allocatable :: why

      why = ""
      if (ints%stamp > 0 .and. .not. ints%has_vv() .and. len_trim(ints%vv_why) > 0) then
         why = "(vv|P) is not on the host: "//trim(ints%vv_why)
      else if (ints%stamp == 0 .or. .not. allocated(ints%b_ov) .or. .not. ints%has_vv() .or. &
          .not. allocated(ints%ooov) .or. .not. allocated(ints%ovov) .or. .not. allocated(ints%eps_o) .or. &
          .not. allocated(ints%eps_v)) then
         why = "the integral blocks are empty (no successful build)"
      else if (ints%no < 1 .or. ints%nv < 1) then
         why = "no occupied or no virtual orbitals: there are no triples"
      else if (int(ints%no, int64)*ints%nv*ints%nv*ints%nv > int(huge(0_int32), int64)) then
         why = "o v^3 is above 2^31-1: the host reference indexes its copy of (ia|bc) with default integers; "// &
               "the occupied-driven device routine has no such limit"
      else if (.not. allocated(amps%t1) .or. .not. allocated(amps%t2)) then
         why = "the amplitudes are not allocated"
      else if (amps%no /= ints%no .or. amps%nv /= ints%nv) then
         why = "the amplitudes are of another size than the integrals"
      else if (any(shape(amps%t1) /= [ints%no, ints%nv]) .or. any(shape(amps%t2) /= [ints%no, ints%no, ints%nv, ints%nv])) then
         why = "the amplitude arrays do not have the shape (no, nv) and (no, no, nv, nv)"
      else if (any(shape(ints%b_ov) /= [ints%no*ints%nv, ints%naux]) .or. &
               ints%vv_elements() /= int(ints%nv, int64)*ints%nv*ints%naux .or. &
               any(shape(ints%ooov) /= [ints%no, ints%no, ints%no, ints%nv]) .or. &
               any(shape(ints%ovov) /= [ints%no, ints%nv, ints%no, ints%nv]) .or. &
               size(ints%eps_o) /= ints%no .or. size(ints%eps_v) /= ints%nv) then
         why = "the integral blocks do not have the shapes of (no, nv)"
      else if (o%c_batch < 1) then
         why = "c_batch must be >= 1"
      end if
      if (len(why) > 0) why = trim(why)//" ("//to_string(ints%no)//" occupied, "//to_string(ints%nv)//" virtual)"
   end function refusal

   subroutine triples_term2(oop_u, t2_vw, no, w)
      !! w(i,j,k) -= sum_m (iu|jm) t2(m,k,v,w3), the hole half of W
      !!
      !! One gemm, (n_occ^2 x n_occ)(n_occ x n_occ): `oop_u` is `ooov` for this
      !! u repacked so (i,j) leads, `t2_vw` the (m,k) block of t2 at (v,w3), and
      !! `w` takes the product as the (i,j)-by-k matrix it already is.
      integer, intent(in) :: no
      real(dp), intent(in) :: oop_u(no*no, no)
      real(dp), intent(in) :: t2_vw(no, no)
      real(dp), intent(inout) :: w(no*no, no)

      call pic_gemm(oop_u, t2_vw, w, alpha=-1.0_dp, beta=1.0_dp)
   end subroutine triples_term2

   subroutine triples_v(ints, t1, no, a, b, c, v)
      !! v(i,j,k) = (ia|jb) t1(k,c)
      !!
      !! The reference's second term, `t2(i,j,a,b) f_vo(c,k)`, is absent: the
      !! occupied-virtual Fock block vanishes for canonical orbitals, which this
      !! module assumes throughout.
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: t1(:, :)
      integer, intent(in) :: no, a, b, c
      real(dp), intent(out) :: v(:, :, :)

      integer :: i, j, k

      do k = 1, no
         do j = 1, no
            do i = 1, no
               v(i, j, k) = ints%ovov(i, a, j, b)*t1(k, c)
            end do
         end do
      end do
   end subroutine triples_v

   subroutine triples_r3(x, d3, no, z)
      !! z = [4x(i,j,k) + x(k,i,j) + x(j,k,i) - 2x(k,j,i) - 2x(i,k,j) - 2x(j,i,k)] / d3
      real(dp), intent(in) :: x(:, :, :), d3(:, :, :)
      integer, intent(in) :: no
      real(dp), intent(out) :: z(:, :, :)

      integer :: i, j, k

      do k = 1, no
         do j = 1, no
            do i = 1, no
               z(i, j, k) = (4.0_dp*x(i, j, k) + x(k, i, j) + x(j, k, i) &
                             - 2.0_dp*x(k, j, i) - 2.0_dp*x(i, k, j) &
                             - 2.0_dp*x(j, i, k))/d3(i, j, k)
            end do
         end do
      end do
   end subroutine triples_r3

   subroutine triples_pack_t2(t2, no, nv, tt)
      !! tt(f, (c,j,k)) = t2(k,j,c,f), built once for the whole (T)
      !!
      !! The particle half of W contracts over a virtual `f` against t2 and wants
      !! it with `f` leading. Built whole rather than per triple, so the batched
      !! products below take contiguous slices instead of gathering.
      real(dp), intent(in) :: t2(:, :, :, :)
      integer, intent(in) :: no, nv
      real(dp), intent(out) :: tt(:, :)

      integer :: c, f, j, k

      do c = 1, nv
         do f = 1, nv
            do j = 1, no
               do k = 1, no
                  tt(f, (c - 1)*no*no + (j - 1)*no + k) = t2(k, j, c, f)
               end do
            end do
         end do
      end do
   end subroutine triples_pack_t2

   subroutine triples_pack_ovvv(ovvv, no, nv, c0, nc, fixed, fixed_first, mmt)
      !! mmt(f, (c,i)) = (iu|fv) for the four permutations whose pair carries c
      !!
      !! `fixed_first` says which side of the pair the loop's fixed virtual sits
      !! on: true gives (i,fixed|f,c), false gives (i,c|f,fixed). Transposed --
      !! `f` leading rather than `i` -- so that the column range for this batch
      !! is contiguous and the product can take it without a copy.
      integer, intent(in) :: no, nv, c0, nc, fixed
      real(dp), intent(in) :: ovvv(no, nv, nv, nv)
      logical, intent(in) :: fixed_first
      real(dp), intent(out) :: mmt(:, :)

      integer :: cl, c, i, f

      do cl = 1, nc
         c = c0 + cl - 1
         do f = 1, nv
            do i = 1, no
               if (fixed_first) then
                  mmt(f, (cl - 1)*no + i) = ovvv(i, fixed, f, c)
               else
                  mmt(f, (cl - 1)*no + i) = ovvv(i, c, f, fixed)
               end if
            end do
         end do
      end do
   end subroutine triples_pack_ovvv

   subroutine triples_correction(ints, t1, t2, ovvv, c_batch, e_triples, pair_energies)
      !! The (T) correction, batched over the innermost virtual
      !!
      !! The outer loop runs a >= b >= c and weights the denominator to recover
      !! the terms it skipped -- six-fold when all three coincide, two-fold when
      !! exactly two do.
      !!
      !! The c loop is not innermost. The particle half of W dominates the
      !! triples at O(n_occ^3 n_vir^4), but per (a,b,c) it is only n_occ n_vir by
      !! n_occ^2 -- too small a product to be worth a call, and called n_vir^3
      !! times. Batching the whole c range of a given (a,b) into one product
      !! fixes the shape without changing the arithmetic. The six permutations
      !! split two ways by where c appears:
      !!
      !!   p = 1,3      c is the third index, so the integral half is fixed and
      !!                the amplitude half stacks   -> (n_occ x n_vir) (n_vir x n_occ^2 nc)
      !!   p = 2,4,5,6  c is in the pair, so the amplitude half is fixed and the
      !!                integral half stacks        -> (nc n_occ x n_vir) (n_vir x n_occ^2)
      !!
      !! Everything downstream -- the denominators, r3, and the thirty-six-term
      !! sum -- is unchanged and still runs one (a,b,c) at a time.
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: t1(:, :)
      ! Explicit shape, so a (m,k) block of it can be handed to the hole-half
      ! gemm by its first element.
      real(dp), intent(in) :: t2(ints%no, ints%no, ints%nv, ints%nv)
      real(dp), intent(in) :: ovvv(ints%no, ints%nv, ints%nv, ints%nv)  !! (ia|bc), the caller's copy
      integer, intent(in) :: c_batch
      real(dp), intent(out) :: e_triples
      real(dp), intent(out), allocatable, optional :: pair_energies(:)

      real(dp), allocatable :: w(:, :, :, :, :), z(:, :, :, :), x(:, :, :), d3(:, :, :)
      real(dp), allocatable :: tt(:, :), mfix(:, :), mmt(:, :), r1(:, :), r2(:, :)
      integer, allocatable :: alist(:), blist(:)
      real(dp), allocatable :: e_pair(:)
      real(dp), allocatable :: oop(:, :, :, :)
         !! (n_occ, n_occ, n_occ, n_vir) ooov(j,m,i,u) stored as (i,j,m,u), so the
         !! hole half of W is a gemm over m with (i,j) as one row index
      integer :: a, b, c, cl, c0, c1, i, j, k, m, p, nc, no, nv, no2, cb
      integer :: ipair, npair
      integer :: trip(3), perm(3, N_TRIPLE_PERMS)
      real(dp) :: scale

      no = ints%no
      nv = ints%nv
      no2 = no*no
      ! A batch never exceeds nv, so a larger c_batch would only over-allocate (W is 6 no^3 cb per thread).
      cb = min(c_batch, nv)

      ! Only the shared arrays are allocated here. W and the scratch that feeds
      ! it are allocated per thread inside the parallel region below, which is
      ! also where they are sized -- an allocatable named in a `private` clause
      ! arrives unallocated, and allocating it out here would be both wrong and
      ! a per-thread copy of the wrong size.
      allocate (tt(nv, no2*nv))

      call triples_pack_t2(t2, no, nv, tt)

      allocate (oop(no, no, no, nv))
      do a = 1, nv
         do m = 1, no
            do j = 1, no
               do i = 1, no
                  oop(i, j, m, a) = ints%ooov(j, m, i, a)
               end do
            end do
         end do
      end do

      ! The (a,b) loop is triangular, so it is flattened before being handed to
      ! OpenMP: a triangular nest cannot be collapsed, and the work per outer
      ! index runs from nothing at a = 1 to the whole inner range at a = n_vir,
      ! so splitting on `a` alone would leave the first threads idle. One flat
      ! index over the pairs, taken dynamically, balances itself.
      npair = nv*(nv + 1)/2
      allocate (alist(npair), blist(npair), e_pair(npair))
      ipair = 0
      do a = 1, nv
         do b = 1, a
            ipair = ipair + 1
            alist(ipair) = a
            blist(ipair) = b
         end do
      end do

      e_pair = 0.0_dp

      ! Everything above this line is shared and read-only for the duration:
      ! the packed amplitudes, the permutation table and the pair list. Each
      ! thread keeps its own W and its own scratch, which is what c_batch is
      ! sized against.
      !$omp parallel default(none) &
      !$omp    shared(ints, t1, t2, ovvv, no, nv, no2, c_batch, cb, tt, alist, blist, npair, oop) &
      !$omp    shared(e_pair) &
      !$omp    private(w, z, x, d3, mfix, mmt, r1, r2, &
      !$omp            a, b, c, cl, c0, c1, nc, i, j, k, p, trip, perm, scale)
      allocate (w(no, no, no, N_TRIPLE_PERMS, cb))
      allocate (z(no, no, no, N_TRIPLE_PERMS))
      allocate (x(no, no, no), d3(no, no, no))
      allocate (mfix(no, nv), mmt(nv, cb*no))
      allocate (r1(no, no2*cb), r2(cb*no, no2))

      !$omp do schedule(dynamic)
      do ipair = 1, npair
         a = alist(ipair)
         b = blist(ipair)

         do c0 = 1, b, c_batch
            c1 = min(c0 + c_batch - 1, b)
            nc = c1 - c0 + 1

            ! ---- p = 1 and 3: the pair is fixed, the amplitudes stack -------
            do k = 1, nv
               do i = 1, no
                  mfix(i, k) = ovvv(i, a, k, b)
               end do
            end do
            call pic_gemm(mfix, tt(:, (c0 - 1)*no2 + 1:c1*no2), r1(:, 1:no2*nc))
            call scatter_w_third(r1, no, nc, 1, w)

            do k = 1, nv
               do i = 1, no
                  mfix(i, k) = ovvv(i, b, k, a)
               end do
            end do
            call pic_gemm(mfix, tt(:, (c0 - 1)*no2 + 1:c1*no2), r1(:, 1:no2*nc))
            call scatter_w_third(r1, no, nc, 3, w)

            ! ---- p = 2, 4, 5, 6: the amplitudes are fixed, the pair stacks --
            ! The third index is b for p = 2 and 5, a for p = 4 and 6, so each
            ! takes the matching contiguous block of `tt`.
            call triples_pack_ovvv(ovvv, no, nv, c0, nc, a, .true., mmt)
            call pic_gemm(mmt(:, 1:nc*no), tt(:, (b - 1)*no2 + 1:b*no2), &
                          r2(1:nc*no, :), transa="T")
            call scatter_w_pair(r2, no, nc, 2, w)

            call triples_pack_ovvv(ovvv, no, nv, c0, nc, b, .true., mmt)
            call pic_gemm(mmt(:, 1:nc*no), tt(:, (a - 1)*no2 + 1:a*no2), &
                          r2(1:nc*no, :), transa="T")
            call scatter_w_pair(r2, no, nc, 4, w)

            call triples_pack_ovvv(ovvv, no, nv, c0, nc, a, .false., mmt)
            call pic_gemm(mmt(:, 1:nc*no), tt(:, (b - 1)*no2 + 1:b*no2), &
                          r2(1:nc*no, :), transa="T")
            call scatter_w_pair(r2, no, nc, 5, w)

            call triples_pack_ovvv(ovvv, no, nv, c0, nc, b, .false., mmt)
            call pic_gemm(mmt(:, 1:nc*no), tt(:, (a - 1)*no2 + 1:a*no2), &
                          r2(1:nc*no, :), transa="T")
            call scatter_w_pair(r2, no, nc, 6, w)

            do cl = 1, nc
               c = c0 + cl - 1
               perm(:, 1) = [a, b, c]
               perm(:, 2) = [a, c, b]
               perm(:, 3) = [b, a, c]
               perm(:, 4) = [b, c, a]
               perm(:, 5) = [c, a, b]
               perm(:, 6) = [c, b, a]

               ! The hole half, one small gemm per permutation.
               do p = 1, N_TRIPLE_PERMS
                  trip = perm(:, p)
                  call triples_term2(oop(1, 1, 1, trip(1)), t2(1, 1, trip(2), trip(3)), &
                                     no, w(1, 1, 1, p, cl))
               end do

               scale = 1.0_dp
               if (a == c) then
                  scale = 6.0_dp          ! a == b == c
               else if (a == b .or. b == c) then
                  scale = 2.0_dp
               end if

               do k = 1, no
                  do j = 1, no
                     do i = 1, no
                        d3(i, j, k) = scale*(ints%eps_o(i) + ints%eps_o(j) + ints%eps_o(k) &
                                             - ints%eps_v(a) - ints%eps_v(b) - ints%eps_v(c))
                     end do
                  end do
               end do

               do p = 1, N_TRIPLE_PERMS
                  trip = perm(:, p)
                  call triples_v(ints, t1, no, trip(1), trip(2), trip(3), x)
                  ! explicit loops, not array syntax: nvfortran -stdpar may offload an array statement
                  do k = 1, no
                     do j = 1, no
                        do i = 1, no
                           x(i, j, k) = w(i, j, k, p, cl) + 0.5_dp*x(i, j, k)
                        end do
                     end do
                  end do
                  call triples_r3(x, d3, no, z(:, :, :, p))
               end do

               ! The thirty-six terms: every Z against every occupied
               ! permutation of the W the table pairs it with.
               e_pair(ipair) = e_pair(ipair) + rccsd_triples_energy_block(no, RCCSD_TRIPLES_WMAP, w(1, 1, 1, 1, cl), z)
            end do
         end do
      end do
      !$omp end do

      deallocate (w, z, x, d3, mfix, mmt, r1, r2)
      !$omp end parallel

      ! Summed here, in pair order, rather than by an OpenMP reduction. A
      ! reduction combines the per-thread partials in whatever order the threads
      ! finish, and dynamic scheduling changes that order between runs; a fixed
      ! array summed in a fixed order makes the correction independent of the
      ! thread count. Worth a n_vir^2/2 array, because this energy is differenced
      ! against others in a many-body expansion, where a wandering last digit is
      ! a term and not noise.
      e_triples = 0.0_dp
      do ipair = 1, npair
         e_triples = e_triples + e_pair(ipair)
      end do
      e_triples = 2.0_dp*e_triples

      if (present(pair_energies)) then
         if (allocated(pair_energies)) deallocate (pair_energies)
         allocate (pair_energies(npair))
         pair_energies = e_pair
      end if
      deallocate (tt, alist, blist, e_pair, oop)
   end subroutine triples_correction

   pure function rccsd_triples_energy_block(no, wmap, w, z) result(acc)
      !! sum_pq sum_ijk W_wmap(p,q)(perm_q(i,j,k)) Z_p(i,j,k), one triple's share
      !!
      !! The thirty-six-term sum, taken one (i,j,k) at a time: the six Z there
      !! are read once and each meets the six occupied permutations of its
      !! paired W, addressed directly rather than through a table of permuted
      !! offsets. The occupied permutations run ijk, ikj, jik, jki, kij, kji --
      !! the order the virtual ones take in `perm` -- which is the column order
      !! of `wmap`.
      integer, intent(in) :: no
      integer, intent(in) :: wmap(N_TRIPLE_PERMS, N_TRIPLE_PERMS)
      real(dp), intent(in) :: w(no, no, no, N_TRIPLE_PERMS)
      real(dp), intent(in) :: z(no, no, no, N_TRIPLE_PERMS)
      real(dp) :: acc

      integer :: i, j, k, p
      real(dp) :: s

      acc = 0.0_dp
      do k = 1, no
         do j = 1, no
            do i = 1, no
               do p = 1, N_TRIPLE_PERMS
                  s = w(i, j, k, wmap(p, 1)) + w(i, k, j, wmap(p, 2)) &
                      + w(j, i, k, wmap(p, 3)) + w(j, k, i, wmap(p, 4)) &
                      + w(k, i, j, wmap(p, 5)) + w(k, j, i, wmap(p, 6))
                  acc = acc + z(i, j, k, p)*s
               end do
            end do
         end do
      end do
   end function rccsd_triples_energy_block

   subroutine scatter_w_third(r, no, nc, p, w)
      !! R(i, (c,j,k)) -> w(i,j,k,p,c), for the permutations where c is third
      real(dp), intent(in) :: r(:, :)
      integer, intent(in) :: no, nc, p
      real(dp), intent(inout) :: w(:, :, :, :, :)

      integer :: c, i, j, k

      do c = 1, nc
         do k = 1, no
            do j = 1, no
               do i = 1, no
                  w(i, j, k, p, c) = r(i, (c - 1)*no*no + (j - 1)*no + k)
               end do
            end do
         end do
      end do
   end subroutine scatter_w_third

   subroutine scatter_w_pair(r, no, nc, p, w)
      !! R((c,i), (j,k)) -> w(i,j,k,p,c), for the permutations where c is paired
      real(dp), intent(in) :: r(:, :)
      integer, intent(in) :: no, nc, p
      real(dp), intent(inout) :: w(:, :, :, :, :)

      integer :: c, i, j, k

      do c = 1, nc
         do k = 1, no
            do j = 1, no
               do i = 1, no
                  w(i, j, k, p, c) = r((c - 1)*no + i, (j - 1)*no + k)
               end do
            end do
         end do
      end do
   end subroutine scatter_w_pair

end module trc_rccsd_triples
