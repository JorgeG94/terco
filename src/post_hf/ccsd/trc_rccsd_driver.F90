module trc_rccsd_driver
   !!
   !! The closed-shell RI-CCSD driver: integrals, MP2 start, amplitude update with DIIS,
   !! convergence, and the converged amplitudes kept for the (T) step.
   !!
   !! ALGORITHM, per iteration (mqc's `run_czt_rccsd`, with PySCF's convergence test):
   !!
   !!     (t1', t2') = update(t1, t2)              trc_rccsd_update, from the SAME input amplitudes
   !!     e = t' - t                               the step; its size is measured on the device
   !!     (t1, t2) <- DIIS(history of t', e)       or t' itself while the history is short (trc_rccsd_diis)
   !!     E = E_corr(t1, t2)                       of the amplitudes the NEXT iteration starts from
   !!
   !! the start is t1 = 0, t2 = MP2 (E_MP2 is its energy), or the amplitudes the caller left in
   !! `state%amps` when `state%use_start` is set. DIIS starts pushing at iteration `diis_start` (default 1, as mqc)
   !! with the history length `diis_size` (default 8; 0 or 1 switches it off).
   !!
   !! CONVERGENCE. The run stops as CONVERGED when BOTH
   !!
   !!     |E_k - E_{k-1}| < conv_energy      (default 1e-8; E_0 is the energy of the starting amplitudes, as PySCF's e_prev)
   !!     max |t' - t| < conv_amplitude      (default 1e-6; the largest element of the step over t1 and t2)
   !!
   !! hold. mqc tests the energy alone, and only from the second iteration; the amplitude criterion is a deliberate
   !! addition. PySCF tests both, with conv_tol 1e-7 and conv_tol_normt 1e-5. Its normt is
   !! ||vector(t1', t2') - vector(t1, t2)||_2 where the vector is t1 followed by the PACKED lower triangle of t2 as an
   !! (o v x o v) matrix: each off-diagonal pair (i,a),(j,b) once, no sqrt(2), N' = o v + o v (o v + 1)/2 elements. The
   !! `result%step_norm2` here is the norm over the FULL t2 (a pair-symmetric step counts every off-diagonal pair
   !! twice), so normt <= step_norm2 <= sqrt(2) normt: it is NOT PySCF's number, and comparing it to 1e-5 is not PySCF's
   !! test. Nor are the two tests nested: PySCF's normt < 1e-5 forces max|e| < 1e-5 only, while the default here
   !! (max|e| < 1e-6) allows normt up to sqrt(N') 1e-6, which exceeds 1e-5 once N' > 100 (every case of interest). It is
   !! the stricter test per element and can be the looser one in the 2-norm, by up to sqrt(N')/10; the energy test (1e-8
   !! against PySCF's 1e-7) is the tighter of the two.
   !! A step or an energy that is NaN or infinite stops the run as NOT converged with a message, whatever
   !! the comparisons would say; the test is written so a NaN can never satisfy it.
   !!
   !! THE T1 DIAGNOSTIC is PySCF's `get_t1_diagnostic`: sqrt(||t1||_F^2 / (2 no)), no the number of correlated
   !! occupied orbitals (2 no correlated electrons), of the converged (or last) t1.
   !!
   !! THE HANDLE. `trc_rccsd_solve` leaves in `state` what the (T) step needs without recomputing: `state%ints` (the
   !! fitted blocks, on the host and the device, stamp unchanged) and `state%amps` (t1, t2 on both, the last iterate,
   !! the converged one when `state%result%converged`). The caller owns them and calls `state%release()`. A refused
   !! run leaves `state%ints` empty (its `status` says why) and, unless `use_start` supplied them, `state%amps` too; a run that
   !! was not converged leaves both in place. The update
   !! object, the DIIS history and the second set of amplitudes are private to the run and always released before it
   !! returns, on every path. `trc_rccsd_run` is the same run for a caller that only wants the numbers: it releases
   !! everything.
   !!
   !! TIMING. Each stage is a step of a `step_table_t` the run owns (trc_rccsd_steps names them), timed on the device
   !! (`la%sync()` before the clock is read, since cuBLAS returns before its kernels end) with an NVTX range, and
   !! carrying the flops of its GEMMs where it has any. The times are summed over the iterations into `result%seconds`
   !! (the ladder and its dressing, and the T1 and T2 equations with the rings, each in one entry as before); `verbose`
   !! prints one line per iteration, then the step table of RI-MP2's shape and the mean time of an iteration, through
   !! global_logger.
   !!
   !! The arguments are those of `trc_rimp2_run` except that the doubly occupied count is `opts%nocc` (more than eight
   !! dummies is a rule of this tree) and the options carry what trc_rccsd_ints refuses on: an ECP, an open shell
   !! (`nbeta`). Frozen core: the caller passes the number (`opts%nfrozen`); the count-by-element helper lives in the API
   !! layer, which this one may not use.
   !!
   !! RANKS. With `opts%has_comm` and more than one rank in `opts%comm` (one rank per device, none shared), the run is
   !! collective: every rank calls it with the same arguments, and no MPI call is made otherwise.
   !!   - ORBITALS. In the CLI and the C API the SCF is collective (rank 0 diagonalises and broadcasts `cmo` and `eps`), so
   !!     every rank already holds the same orbitals. The run still broadcasts rank 0's `cmo` and `eps` first (one nmo^2
   !!     message) as a GUARD for a caller that hands ranks different ones: SCFs run separately on each rank agree to the
   !!     threshold but can differ in the sign of a column, and rank 0's amplitudes in another rank's integrals gave a (T)
   !!     share wrong by 5e-5 Eh on water.
   !!   - INTEGRALS. The whole route builds every block on EVERY rank (replicated). On the slab route a rank builds b_ov, b_oo,
   !!     (vv|P) and only its own columns of ovov, oovv and ooov (`ints%own_cols`: o^2 v ncol each, o^3 ncol); the (T) step of
   !!     trc_rccsd_triples distributes the (T) work.
   !!   - THE ITERATIONS. EVERY rank runs the same loop (`run_iterations`) and leaves it at the same iteration, with no
   !!     stop word: on the whole route rank 0 runs the whole iteration (the intermediates, W, the T1 and T2 equations with the
   !!     rings, DIIS, the energy); on the slab route every rank does its own columns of those (the rows of W, the rings
   !!     passed round the ranks, the partial sums of the intermediates, the distributed DIIS history). On the whole route
   !!     every other rank builds tau and runs its share of the ladder, the largest term, which is cut over ALL
   !!     the ranks by the virtual index d (trc_rccsd_ladder, SHARES; the cut is trc_rccsd_share's, smaller for rank 0
   !!     because of the other work it has). Before the loop one broadcast of integers from rank 0 carries what no rank
   !!     may take from its own options: whether the DIIS history is distributed, its length and first iteration, tau's pair
   !!     symmetry, whether to iterate at all and the iteration limit. Per iteration, each a collective call in a statement
   !!     of its own on every rank, in this order:
   !!       1. the amplitudes, t1 and t2, device to device (trc_rccsd_xfer, `rccsd_dist_amps`): point to point from rank 0
   !!          to each other rank, the unique half of t2 when tau has the pair symmetry (every production run), through
   !!          MPI device buffers when trc_mpi_device_direct() says the MPI takes them and through the host otherwise (step
   !!          RCCSD_ST_BCAST). With the distributed DIIS in iteration 1 only: after it every rank already holds them;
   !!       2. every rank builds tau, then takes PART in the intermediates: it sums Foo, Fvv, Fov (one allreduce), the tau
   !!          term of Woooo, the (kd|ac) and lam tau terms of T1 and the Y of the ladder's t1 t1 correction (a second
   !!          allreduce) over its OWN virtuals d, the two blocks of trc_rccsd_layout (trc_rccsd_update, PARTIAL SUMS);
   !!          then it builds its dressed factor bt and runs the passes of its range d_lo..d_hi on its device.
   !!          Rank 0 does its own range and then EVERYTHING that does not read the ladder (Loo, Lvv and W first,
   !!          then the denominators of T1, every T2 term but the ladder, the rings and the t1 t1 correction of its own share):
   !!          the ladder is added to t2 last, after the rings and before the denominators, so rank 0's work overlaps the others'
   !!          passes (trc_rccsd_update, `update_step`); an empty range is a rank that runs no pass;
   !!       3. ONE agreement on failure (rccsd_mpi_agree_text; step RCCSD_ST_WAIT, which is also the barrier that makes the
   !!          idle seconds of a rank that finishes early visible): a rank that refused anywhere above gives its reason to
   !!          all, every rank leaves the iteration and the loop in the same iteration, and nothing else is collective
   !!          after it. A rank that refuses cannot leave a collective call of the later stages unmatched, because it is
   !!          the agreement that decides, on every rank, whether they happen;
   !!       4. each follower with a nonempty range sends its partial ladder once to rank 0 (the unique half when pair
   !!          symmetric), which receives it into a staging array and adds it on its device with a kernel; nothing comes
   !!          back (step RCCSD_ST_REDUCE). The symmetrising kernel at the end of each rank's passes is applied BEFORE the
   !!          transfer: it is linear, so the sum is the same, and a one-rank run (no transfer) is bitwise as it was;
   !!       5. rank 0 adds the ladder to t2, applies the denominators and forms the new amplitudes and the step.
   !!          THE SLAB FORM replaces 2 to 5 (and the packing of step 6) whenever the DIIS history is distributed
   !!          (`result%slab_amps`; trc_rccsd_update, SLABS, and trc_rccsd_slab): the new t2 is never whole on any rank. Every
   !!          rank forms S for its own last virtual index b (the base, terms A and B, Woooo's tau term, Lvv and Loo, after the
   !!          partial sums) and the owned half ladder of those columns (no partial ladder is packed, summed or sent: the
   !!          transpose exchange's S + S^T is the ladder); every rank also forms the ring terms of the rows of ITS OWN
   !!          virtuals, from the rows of D and Wvovo it
   !!          computes for them (no o^2 v^2 array of W), and adds them to S before its ladder passes, so no ring term is sent;
   !!          the transpose exchange gives each rank S^T of its columns and (S + S^T)/D is the new t2, BITWISE pair-exact.
   !!          Rank 0 is made without W, its scratch and the whole new t2 where this path is wanted, and its pack1 is a slab.
   !!          THE SLAB ROUTE. Whether the slab form is intended (several ranks, pair-symmetric start, a history of two or
   !!          more: `slab_intended`) is decided ONCE, by the first rank, and broadcast before any rank builds its update
   !!          (`run_over_ranks`), because it decides which arrays exist at all: the update is made without the arrays only
   !!          the whole form needs and nothing is lent (trc_rccsd_update, SLAB ROUTE). So there is NO FALLBACK to the whole
   !!          form: a rank that cannot hold its ledger (trc_rccsd_ledger; the update refuses in `init`, before it allocates),
   !!          its distributed history (`dd_setup`) or its slab arrays (`slab_setup`) ends the run, agreed, with a refusal that
   !!          names the bytes needed and free on the lowest-numbered refusing rank. The text names the largest
   !!          ledger items and says which of them do not shrink with the ranks: more ranks help only while the others dominate
   !!          (it gives the least count), else a device with more memory is needed; one rank or --cc-diis 1 hold more, not less;
   !!       6. DIIS (trc_rccsd_ddiis), when the amplitudes have the pair symmetry (every production run) and the history has
   !!          two entries or more: DISTRIBUTED, called by every rank. Rank 0 packs the error and the new amplitudes in DIIS
   !!          order and scatters each rank's segment (in the slab form every rank forms its segments from its slab, no
   !!          scatter); every rank pushes its segment, the inner products are summed over the
   !!          ranks (one allreduce, and one MAX for the step), every rank solves the same small system and extrapolates its
   !!          segment; the segments are allgathered, and every rank unpacks the next amplitudes. A run whose amplitudes
   !!          lack the symmetry, or without a history, keeps the whole history on rank 0, which alone does the DIIS (the
   !!          other ranks make no DIIS call and get the amplitudes in step 1 of the next iteration). The decision, the
   !!          history length and the first iteration of the history travel from rank 0 (a rank's own `diis_size` and
   !!          `diis_start` are not used over ranks). A rank that cannot set up its segment and buffers (device memory)
   !!          refuses the run on every rank (the slab route above). The
   !!          communication of the DIIS is in the transfer row "amplitudes to ranks", with its bytes;
   !!       7. with the distributed DIIS every rank holds the new amplitudes and the energy is a sum over ranks: the partials per
   !!          (j,b) of each rank's own b, ONE allreduce of 2 o v doubles (the other ranks' entries are zeros, so the sum is
   !!          exact) and the sum in ascending order of (j,b) on EVERY rank, so every rank holds the same energy bit for bit
   !!          and, for any rank count, the same one up to the amplitudes. Otherwise rank 0 alone computes it from the
   !!          integrals. Rank 0 then decides whether the run stopped (a step or an
   !!          energy that is NaN or infinite, a refusal of the distributed DIIS) and whether it converged, and BROADCASTS
   !!          one packet of doubles (the two energies, dE, max |step|, ||step||_2, the stop code, the converged flag; step
   !!          RCCSD_ST_WAIT). EVERY rank, rank 0 too, takes the stop, the convergence, dE and its step from the packet,
   !!          so the decision is the same number on every rank and
   !!          every rank is in the same iteration at the loop's end, converged or at the limit (a rank whose own energy
   !!          differs from the packet's warns). In the distributed DIIS the step and the finiteness are also
   !!          the same on every rank by construction, from the allreduced inner products, and decide whether the
   !!          extrapolation's collective calls happen.
   !!     Transfers per iteration (without the distributed DIIS): the amplitudes down to each follower and each follower's
   !!     ladder up, o^2 v^2 doubles (half of it when pair symmetric) each. Only the half form can be cut: AUTO becomes
   !!     the half form over several ranks, and an explicit assembled or direct form is refused with a message (all
   !!     ranks), not run on rank 0 alone. Energies
   !!     agree with a one-rank run to round-off, not bitwise (the ladder is summed in another order, and the ladder is
   !!     added to t2 after the rings in every run, one rank included); the iteration count is the same.
   !!   - FAILURE is agreed, never inferred. A rank that could not build its blocks, or set up its part of the update (or
   !!     got an explicit form that cannot be cut), sets a flag; one agreement (rccsd_mpi_agree_text) after the integrals and
   !!     one after the setup make every rank refused with the message of the lowest-numbered refusing rank, blocks
   !!     released, and nothing further is collective, before any rank enters a loop that waits for another. A failure
   !!     inside an iteration is agreed at step 3 above.
   !!   - OUTCOME. After the loop one broadcast carries rank 0's whole `state%result` (scalars, timings and message) as a
   !!     packet of doubles, then t1 and t2 through the host (trc_rccsd_mpi) into every rank's host arrays, which each rank
   !!     copies to its device as `amps%init` mapped them (the followers' copies were one iteration stale): afterwards
   !!     every rank holds the same result and the same amplitudes, converged or not. Each rank's ladder seconds are
   !!     gathered then (`state%rank_seconds`). `verbose` output comes from rank 0 only: the step table (it labels itself
   !!     "rank 0's share of N", with the three rows of the distributed ladder), one line per rank with its range, ladder
   !!     seconds, counted work and rate, and one line for the job (the work of all ranks over the wall seconds, and per
   !!     GPU; trc_rccsd_report).
   use pic_types, only: dp, int32, int64
   use pic_timer, only: timer_type
   use trc_step_table, only: step_table_t
   use trc_rccsd_steps, only: RCCSD_ST_INTEGRALS, RCCSD_ST_METRIC, RCCSD_ST_BLOCKS, RCCSD_ST_INTER, RCCSD_ST_W, &
                              RCCSD_ST_LADDER, RCCSD_ST_DRESSING, RCCSD_ST_T1, RCCSD_ST_T2, RCCSD_ST_RING, RCCSD_ST_DIIS, &
                              RCCSD_ST_ENERGY, RCCSD_STEP_NAME, RCCSD_MULTI_STEP_NAME, RCCSD_ST_BCAST, RCCSD_ST_WAIT, &
                              RCCSD_ST_REDUCE, rccsd_steps_open, rccsd_steps_close
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use pic_mpi_lib, only: comm_t, bcast
   use trc_rccsd_stream, only: trc_rccsd_stream_t, RCCSD_STREAM_ENV, RCCSD_SHARED_ENV, rccsd_stream_from_env, &
                               rccsd_stream_shared_from_env, rccsd_stream_gather_from_env, RCCSD_GATHER_ENV, &
                               rccsd_stream_decide, rccsd_stream_describe, &
                               rccsd_stream_describe_store
   use trc_rccsd_vvstore, only: rccsd_vvstore_node_memory
   use trc_rccsd_mpi, only: rccsd_mpi_agree_text, rccsd_mpi_bcast_amps, rccsd_mpi_bcast_orbitals, rccsd_mpi_bcast_values, &
                            rccsd_mpi_control_words, rccsd_mpi_gather_values, rccsd_mpi_min_ints, rccsd_mpi_sum, RCCSD_MPI_TEXT_LEN
   use trc_rccsd_dist, only: rccsd_dist_amps
   use trc_rccsd_ddiis, only: trc_rccsd_ddiis_t, rccsd_ddiis_push_slab, rccsd_ddiis_next, rccsd_ddiis_account
   use trc_rccsd_share, only: rccsd_share_ranges, rccsd_share_ladder_flops
   use trc_rccsd_report, only: trc_rccsd_job_rate_t, rccsd_report_job, rccsd_report_rate, rccsd_report_counted_flops, &
                               rccsd_report_compute_seconds
   use trc_si, only: si_string
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_set_cap, device_memory_free_bytes
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t, HOST_MARGIN_BYTES
   use trc_rccsd_inter, only: trc_rccsd_amps_t, rccsd_inter_energy, rccsd_inter_mp2_guess, rccsd_inter_mp2_own, &
                              rccsd_inter_energy_ovov, rccsd_inter_energy_part, rccsd_inter_energy_sum
   use trc_rccsd_ladder, only: trc_rccsd_ladder_options_t
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t
   use trc_rccsd_update, only: trc_rccsd_update_t, rccsd_update_tile_cap
   use trc_rccsd_ladder, only: RCCSD_VV_HOST, RCCSD_LADDER_ASSEMBLED, RCCSD_LADDER_DIRECT, RCCSD_LADDER_HALF, RCCSD_LADDER_AUTO
   use trc_rccsd_diis, only: trc_rccsd_diis_t, rccsd_diis_history_bytes
   implicit none
   private

   integer, parameter :: MESSAGE_LEN = 300  !! length of `trc_rccsd_result_t%message`, and of the text a rank broadcasts
   real(dp), parameter :: DIIS_FREE_FRACTION = 0.7_dp
   !! the DIIS history stays on the device when it takes at most this share of the free device memory at its start;
   !! the rest is for what the iterations allocate after it. GH200, (H2O)9 cc-pVTZ: a history of 18.9 GB with
   !! 41.0 GB free, and the run peaked 3.3 GB above the two (17% of the history, 8% of the free memory); (H2O)10, a
   !! history of 28.8 GB with 14.0 GB free, goes to the host at 9.02 s an iteration and fits
   real(dp), parameter :: GATHER_HOST_FRACTION = 0.8_dp   !! of a node's available host memory the gathered whole arrays may take
   integer, parameter, public :: RCCSD_TIME_INTEGRALS = 1  !! `result%seconds`: the fitted integral blocks
   integer, parameter, public :: RCCSD_TIME_INTER = 2      !! tau and the one-particle intermediates
   integer, parameter, public :: RCCSD_TIME_W = 3          !! Woooo, Wvoov, Wvovo
   integer, parameter, public :: RCCSD_TIME_LADDER = 4     !! the ladder and its dressing
   integer, parameter, public :: RCCSD_TIME_AMPS = 5       !! the rest of the T1 and T2 equations
   integer, parameter, public :: RCCSD_TIME_DIIS = 6       !! the step measure, the history and the extrapolation
   integer, parameter, public :: RCCSD_TIME_TOTAL = 7      !! the whole run
   integer, parameter, public :: RCCSD_NTIME = 7

   public :: trc_rccsd_options_t, trc_rccsd_result_t, trc_rccsd_state_t, rccsd_driver_gather_verdict, rccsd_driver_apply_cap
   public :: trc_rccsd_run, trc_rccsd_solve

   type :: trc_rccsd_options_t
      !! Plain values only
      integer :: nocc = 0                 !! doubly occupied orbitals (alpha electrons)
      integer :: nbeta = -1                !! beta electrons; -1 means nocc; anything else is an open shell and is refused
      integer :: nfrozen = 0              !! the lowest nfrozen occupied orbitals are left out of the correlation
      logical :: has_ecp = .false.        !! the calculation carries an effective core potential: refused
      real(dp) :: conv_energy = 1.0e-8_dp     !! |dE| below this, and the next, converge the run
      real(dp) :: conv_amplitude = 1.0e-6_dp  !! max |t' - t| below this
      integer :: max_iterations = 100
      integer :: diis_size = 8            !! history length; 0 or 1 is no DIIS
      integer :: diis_start = 1           !! first iteration whose step enters the history
      logical :: diis_host = .false.      !! force the DIIS history onto the host; else it goes there only when it does
      !! not fit in DIIS_FREE_FRACTION of the free device memory (trc_rccsd_diis, HOST HISTORY)
      integer(int64) :: device_free_cap = 0_int64
      !! TEST HOOK: above 0, the free device memory every size check of the run sees, in bytes (trc_device_memory); 0
      !! asks the device. Lets a host build reach each refusal a device that is too small gives
      integer(int64) :: vv_free_cap = 0_int64
      !! TEST HOOK: above 0, the free device memory the AUTO decision of the (vv|P) stream sees, in bytes (the other size
      !! checks of the run keep `device_free_cap`): lets a host build reach the automatic stream without a cap that
      !! would refuse the run for memory
      integer(int64) :: dd_free_cap = 0_int64
      !! TEST HOOK: above 0, the free device memory the setup of the DISTRIBUTED DIIS sees on this rank, in bytes (as
      !! `device_free_cap`, for these checks only): a rank that cannot set it up refuses the run on every rank, naming the
      !! bytes (the distributed history is part of the slab route), which is what a real shortage does
      integer(int64) :: slab_enable_free_cap = 0_int64
      !! TEST HOOK: above 0, the free device memory `slab_setup` (the allocations of `slab_enable` and of the own columns of t2)
      !! sees on this rank, in bytes, the ledger check of `init` having passed: a rank short there refuses the run on every
      !! rank (the allocations between the ledger and here are not in it)
      integer(int64) :: slab_free_cap = 0_int64
      !! TEST HOOK: above 0, the free device memory the setup of the SLAB form of the update sees on this rank (its ledger,
      !! trc_rccsd_ledger, is checked against it before anything is allocated), in bytes, as `dd_free_cap` for that check only:
      !! a rank that cannot set it up REFUSES the run, on every rank, naming the bytes (there is no whole form to fall back
      !! to: module header, SLAB ROUTE), which is what a real shortage does
      integer(int64) :: amps_free_cap = 0_int64
      !! TEST HOOK: above 0, the free device memory the first rank sees while it allocates the amplitudes and the new amplitudes
      !! of its setup (`stages_setup`), in bytes: a rank short there refuses before the rest of the update is set up, which the
      !! other ranks (already in their setups) must hear as a refusal and not wait for
      logical :: gather_off = .false.
      !! TEST HOOK: the converged t2 is not gathered onto the ranks' hosts, as when the whole arrays cannot be used or held
      !! (`rccsd_driver_gather_verdict`): the solve succeeds with the amplitudes as the ranks' slabs (`result%slabs_only`)
      integer :: refuse_iteration = 0
      !! TEST HOOK, MULTI-RANK ONLY (the injection lives in the agreement of `trc_rccsd_update`, which a one-rank run has
      !! not): above 0, this rank refuses inside that iteration of the update, as if its ladder share failed; every rank
      !! must then stop in that iteration with its reason (`inject_at`). 0 is never
      integer :: aux_block = 0            !! auxiliary functions per (mu nu|P) block; 0 means all at once
      type(trc_rccsd_ladder_options_t) :: ladder  !! form and batch sizes of the particle ladder, passed through
      integer :: vv_stream = 0
      !! 0 auto, 1 on, -1 off: the half-form ladder takes its tiles of (vv|P) from the host copy and sends them, so that the
      !! device array is not read by it (trc_rccsd_stream). Auto streams where (vv|P) is more than a quarter of the free
      !! device memory. On needs the half form: an explicit assembled or direct form is refused. The environment variable
      !! TERCO_RCCSD_VV_STREAM stands in for 0
      logical :: remap_vv = .true.
      !! after the iterations, put a private (vv|P) that the slab form took off the device back on it, if it fits, for a device
      !! (T) that reads it there (the occupied-driven routines). False for a caller whose (T) decides itself (the virtual-tiled
      !! routine: `rccsd_triples_finish` maps it when it is at most a quarter of the free device memory, else streams it)
      integer(int64) :: host_avail_cap = 0_int64
      !! TEST HOOK: above 0, the host memory of a node, in bytes, that the copy out of the shared (vv|P) window sees instead of
      !! MemAvailable (trc_rccsd_ints `unshare`)
      integer :: vv_shared = 0
      !! 0 auto, 1 on, -1 off: the host copy of the streamed (vv|P) is ONE array per node, in an MPI shared-memory window the
      !! ranks of the node map (trc_rccsd_vvstore), instead of a private copy on every rank. Auto shares it when the stream is on,
      !! the run is over several ranks and some node has more than one of them. On needs the stream on and a communicator
      !! (`has_comm`; one rank with the window is the single-process test path). The first rank's mode is the run's. The
      !! environment variable TERCO_RCCSD_VV_SHARED stands in for 0
      type(trc_rccsd_stream_t) :: stream
      !! SET BY THE RUN, not by the caller: what `vv_stream` and the environment decided, and who (read by the log line)
      logical :: verbose = .false.        !! one line per iteration and the timing table (rank 0 only)
      type(comm_t) :: comm
      !! The caller's communicator, a copy of its handle; read only when `has_comm`. Without one, one rank.
      logical :: has_comm = .false.       !! the run is collective over `comm` (module header, RANKS)
   end type trc_rccsd_options_t

   type :: trc_rccsd_result_t
      !! What a run reports. Energies are correlation energies in Hartree.
      logical :: converged = .false.
      logical :: refused = .false.       !! the run did not start: `message` says why
      logical :: finite = .true.         !! false when a NaN or an infinity stopped the run
      integer :: iterations = 0
      integer :: no = 0                  !! active occupied orbitals
      integer :: nv = 0                  !! virtual orbitals
      integer :: naux = 0                !! auxiliary functions
      integer :: nfrozen = 0
      integer :: diis_restarts = 0       !! DIIS breakdowns (singular or non-finite B)
      logical :: diis_distributed = .false.  !! the DIIS history was split over the ranks (module header, RANKS, step 7)
      logical :: slab_amps = .false.     !! the new t2 was formed as slabs by the last virtual index (trc_rccsd_slab)
      logical :: slabs_only = .false.
      !! the slab route's converged t2 was NOT gathered (`rccsd_driver_gather_verdict`): the amplitudes are
      !! the ranks' slabs (`amps%t2own`, host and device), and the whole t2, (ia|jb) and (ij|ka) are absent, so a resident (T)
      !! on this state is refused; the vblock (T) reads the slabs through the node's amplitude store (trc_rccsd_triples,
      !! `t2store_build_slabs`). The same on every rank.
      !! `amps%t2own` is on the device (`t2own_mapped`) unless a (T) took it off and could not map it back (a warning says
      !! so; the host copy is whole): that is rank-local and nothing reads it on the device after the solve
      logical :: whole_held = .false.    !! THIS rank, local and never sent: after the iterations a whole o^2 v^2 array was
      !! still on it (the amplitudes' t2, the update's tau or transfer staging, or a DIIS history of whole vectors)
      logical :: vv_streamed = .false.   !! the ladder took its tiles of (vv|P) from the host (trc_rccsd_stream)
      logical :: vv_stream_on = .false.   !! the stream was decided on (on one rank, auto, the ladder may read the mapped array)
      logical :: vv_shared = .false.     !! the host (vv|P) was the node's shared window during the build and the iterations
      logical :: vv_unmapped = .false.   !! (vv|P) was not on the device during the iterations: the slab form read its rows
      real(dp) :: e_mp2 = 0.0_dp         !! the MP2 correlation energy of the reference
      real(dp) :: e_ccsd = 0.0_dp
      !! e_singles + e_doubles at the last iterate (the last finite one if a NaN
      !! stopped the run; 0 if the start had none)
      real(dp) :: e_singles = 0.0_dp     !! the t1 t1 part of the energy functional
      real(dp) :: e_doubles = 0.0_dp     !! the t2 part
      real(dp) :: de = 0.0_dp            !! E_k - E_{k-1} at the last iteration
      real(dp) :: step_max = 0.0_dp      !! max |t' - t| at the last iteration
      real(dp) :: step_norm2 = 0.0_dp    !! ||t' - t||_2 over the full t2 at the last iteration; not PySCF's normt (header)
      real(dp) :: t1_diagnostic = 0.0_dp  !! sqrt(||t1||^2 / (2 no)), PySCF's get_t1_diagnostic
      real(dp) :: seconds(RCCSD_NTIME) = 0.0_dp  !! device seconds per stage, RCCSD_TIME_*
      logical :: has_triples = .false.   !! (T) was run: `e_t`, `e_ccsd_t` and `seconds_triples` are valid only when true
      real(dp) :: e_t = 0.0_dp            !! the (T) correction; set by `rccsd_triples_finish` (trc_rccsd_triples), else 0
      real(dp) :: e_ccsd_t = 0.0_dp       !! e_ccsd + e_t, the CCSD(T) correlation energy; set with e_t
      real(dp) :: seconds_triples = 0.0_dp  !! host wall seconds of the (T), set with e_t
      integer(int64) :: t2_store_bytes = 0_int64  !! host bytes per node of the amplitude store the last (T) built (0: none)
      integer :: triples_tile = 0   !! vblock (T): the tile width every rank ran (the minimum over ranks); 0 unless it ran
      integer :: triples_block = 0  !! vblock (T): the occupied block every rank ran (minimum for that tile); 0 unless it ran
      integer :: triples_units = 0  !! vblock (T): the units this rank's part ran (all on one rank); 0 unless it ran
      integer(int64) :: triples_free_bytes = -1_int64  !! vblock (T): the free device bytes this rank planned with; -1 unless it ran
      !! The four are reset by every `rccsd_triples_finish` and set only when the vblock (T) succeeded on every rank: a
      !! refusal, a run that failed on any rank or another routine leaves 0 (-1 for the bytes)
      character(len=MESSAGE_LEN) :: message = ""
   end type trc_rccsd_result_t

   type :: trc_rccsd_state_t
      !! What a run leaves for the caller (module header): the result, the integral blocks and the amplitudes
      type(trc_rccsd_result_t) :: result
      type(trc_rccsd_ints_t) :: ints   !! empty after a refusal
      type(trc_rccsd_amps_t) :: amps   !! the last iterate, host and device
      type(step_table_t) :: steps     !! time and counted flops per step of the last run (trc_rccsd_steps names the rows)
      real(dp), allocatable :: rank_seconds(:, :)
      !! over several ranks, rank_seconds(:, r + 1) of rank r, on every rank after the run (not allocated for a one-rank
      !! run): the seconds of the ladder (its passes, bt, the correction), of everything computed in the iterations (the
      !! rows tau to energy), of the two transfers, and of the wait at the ladder's agreement; then the work rank r
      !! counted in its own step table (FLOP, what its table's total row sums) and the seconds it computed (the
      !! integrals and the iterations' stages, not transfers or waiting)
      logical :: slab_share = .false.
      !! over several ranks: the slab form ran, so the ladder ranges are those of trc_rccsd_share with `rows` (`log_ranks` prints
      !! the table that was run); false after a one-rank run and where the slab form was refused
      logical :: use_start = .false.   !! start from `amps`, sized and filled on the host by the caller; the run clears it
      logical :: t2_fresh = .false.
      !! the run copied the starting t2 to the device (`restore_start_t2`) after the caller filled it: `stages_setup` sends t1 only
      logical :: slab_route = .false.
      !! over several ranks: the slab route was intended before the integrals were built (`route_decide`), so `ints%ovov` and
      !! `ints%oovv` hold only this rank's columns; false for one rank and for a run that does not intend the slab route
   contains
      procedure :: release => state_release
   end type trc_rccsd_state_t

   integer, parameter :: STOP_NONE = 0     !! the iteration went on to its energy
   integer, parameter :: STOP_STEP = 1     !! the amplitude step is NaN or infinite
   integer, parameter :: STOP_DIIS = 2     !! the distributed DIIS refused
   integer, parameter :: STOP_ENERGY = 3   !! the energy or its change is NaN or infinite
   integer, parameter :: NPACKET = 7
   !! the doubles the first rank sends every iteration: energies (1, 2), dE (3), the step (4, 5), the stop code (6), the
   !! convergence flag (7)

   integer, parameter :: WORDS_LEN = 6
   !! the integers the first rank sends before the loop: distributed DIIS (0 or 1), its length, its first iteration, tau's
   !! pair symmetry, whether to iterate, the iteration limit

   integer, parameter :: PK_NREAL = 8, PK_NFLAG = 16
   integer, parameter :: PK_SECONDS = PK_NREAL                      !! offset of the RCCSD_NTIME seconds in the result packet
   integer, parameter :: PK_FLAGS = PK_SECONDS + RCCSD_NTIME        !! offset of the PK_NFLAG counts and flags
   integer, parameter :: PK_TEXT = PK_FLAGS + PK_NFLAG              !! offset of the message, one code per character
   integer, parameter :: PACKET_LEN = PK_TEXT + MESSAGE_LEN
   !! the result broadcast: energies and measures, seconds, counts and flags, the message; every offset follows from
   !! the one before, and a slice assignment of the wrong size does not compile

   type :: run_work_t
      !! The parts of a run that never outlive it
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_diis_t) :: diis
      type(trc_rccsd_ddiis_t) :: dd      !! the distributed history's exchanges, active only over ranks (module header, RANKS)
      type(trc_rccsd_amps_t) :: newamps
   contains
      procedure :: release => work_release
   end type run_work_t

contains

   subroutine state_release(this)
      !! Frees the integrals and the amplitudes, host and device; safe on an empty type
      class(trc_rccsd_state_t), intent(inout) :: this

      call this%ints%release()
      call this%amps%release()
      this%use_start = .false.
   end subroutine state_release

   subroutine work_release(this)
      !! Frees everything the run allocated
      class(run_work_t), intent(inout) :: this

      call this%upd%release()
      call this%diis%release()
      call this%dd%release()
      call this%newamps%release()
   end subroutine work_release

   subroutine trc_rccsd_run(b, aux, pl, cmo, eps, res, opts, la)
      !! RI-CCSD correlation energy of an RHF reference; nothing is kept. `cmo` (nmo, nmo) and `eps` (nmo) are the
      !! RHF orbitals, occupied first, in the space of the basis (the SPHERICAL count for a spherical basis).
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_result_t), intent(out) :: res
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la

      type(trc_rccsd_state_t) :: state

      call trc_rccsd_solve(b, aux, pl, cmo, eps, opts, la, state)
      res = state%result
      call state%release()
   end subroutine trc_rccsd_run

   subroutine trc_rccsd_solve(b, aux, pl, cmo, eps, opts, la, state)
      !! As `trc_rccsd_run`, but the result is `state%result` and `state%ints` and `state%amps` stay for the caller.
      !! With `state%use_start` the iteration starts from `state%amps` instead of MP2. The caller sizes them with
      !! `state%amps%init(no, nv)` (so they are device-mapped), fills t1 and t2 on the host and sets `use_start`;
      !! the run copies them to the device. Amplitudes that are unallocated or of another size are refused.
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_state_t), intent(inout) :: state

      type(run_work_t) :: work
      type(timer_type) :: total, tc
      type(trc_rccsd_options_t) :: local
      real(dp), allocatable :: shared_cmo(:, :), shared_eps(:)
      logical :: use_start, multi, agreed, remapped
      character(len=MESSAGE_LEN) :: remap_why
      integer :: rank, nranks
      integer :: route(3)

      rank = 0
      nranks = 1
      multi = .false.
      agreed = .false.
      if (opts%has_comm) then
         rank = opts%comm%rank()
         nranks = opts%comm%size()
         multi = nranks > 1
      end if
      local = opts
      if (rank /= 0) local%verbose = .false.
      use_start = state%use_start
      call device_memory_set_cap(opts%device_free_cap)
      state%result = trc_rccsd_result_t()
      call state%ints%release()
      if (.not. use_start) call state%amps%release()
      ! The caller's t2 back on the device (a store-fed (T) took it off) BEFORE any plan reads the free memory: the stream
      ! decision, the integral build and the update's buffers all count it as taken. A refusal joins the agreed one below.
      ! Over several ranks it waits for the route (below): the slab route never maps the whole t2.
      state%t2_fresh = .false.
      if (use_start .and. .not. multi) call restore_start_t2(state)
      call total%start()
      if (multi) then
         call state%steps%init("rccsd", RCCSD_MULTI_STEP_NAME, bytes_steps=[RCCSD_ST_BCAST, RCCSD_ST_REDUCE])
      else
         call state%steps%init("rccsd", RCCSD_STEP_NAME)
      end if
      if (allocated(state%rank_seconds)) deallocate (state%rank_seconds)
      state%slab_share = .false.
      state%slab_route = .false.
      route = 0
      ! the DF integral build is the first silent stage of a large run (the header below waits for its sizes)
      if (local%verbose) call global_logger%info("  rccsd: building the integrals")
      call state%steps%step_on(la, RCCSD_ST_INTEGRALS, tc)
      if (multi) then
         ! A guard (module header, RANKS): a collective SCF already gives every rank these orbitals; this protects
         ! a caller that hands ranks different ones (sign flips of a column)
         shared_cmo = cmo
         shared_eps = eps
         call rccsd_mpi_bcast_orbitals(opts%comm, shared_cmo, shared_eps, 0)
         ! the form of the ladder is checked where the options are, before any integral is built (the same agreement
         ! below makes a refusal of one rank the refusal of all); AUTO becomes the half form for the rest of the run
         call ladder_for_ranks(local%ladder, state%result)
         ! the slab route is decided before the first integral is built (its ovov and oovv are the rank's own columns only)
         ! and before the start's t2 is restored: the slab route takes its own columns from the whole HOST start and never
         ! maps the whole t2, the whole route needs it on the device of every rank before any plan reads the free memory.
         ! Collective: every rank calls it, refused or not (the first rank's words; a refusal is agreed below)
         call route_decide(local, state, use_start, route)
         if (use_start .and. .not. state%slab_route .and. .not. state%result%refused) call restore_start_t2(state)
         ! the stream is decided on each rank and agreed (a rank short of memory streams on all of them) before any build
         if (.not. state%result%refused) call stream_decide(b, aux, local, state%result)
         call agree_refusal(opts%comm, state%result)
         if (.not. state%result%refused) then
            call stream_agree(opts%comm, local)
            ! one host copy per node or one per rank: collective (the first rank's mode, and the node sizes when it is auto);
            ! its refusals are functions of what is agreed above, the same on every rank, and the agreement below ends them
            call shared_decide(local, multi, state%result)
            if (.not. state%result%refused) call build_integrals(b, aux, pl, shared_cmo, shared_eps, local, la, state)
         end if
         call agree_refusal(opts%comm, state%result)
         agreed = state%result%refused
      else
         if (.not. state%result%refused) call stream_decide(b, aux, local, state%result)
         if (.not. state%result%refused) call shared_decide(local, multi, state%result)
         if (.not. state%result%refused) call build_integrals(b, aux, pl, cmo, eps, local, la, state)
      end if
      call state%steps%step_off(la, RCCSD_ST_INTEGRALS, tc)
      if (.not. state%result%refused) call add_integral_pieces(state%ints, state%steps)
      ! (vv|P) onto the device BEFORE any plan counts the free memory, where it fits on every rank (`stream_place`)
      if (.not. state%result%refused .and. local%stream%on) then
         call stream_place(local, state, multi)
         if (multi) call agree_refusal(opts%comm, state%result)
         agreed = multi .and. state%result%refused
      end if
      if (.not. state%result%refused) then
         if (multi) then
            call run_over_ranks(local, la, state, work, use_start, route)
            agreed = state%result%refused
         else
            call run_stages(local, la, state, work, use_start)
         end if
      end if
      if (state%result%refused) then
         ! a refusal from inside run_stages comes after the blocks were built: give them back, as the header promises. Every
         ! refusal over ranks is agreed, so every rank gets here and the release, collective over the node while the shared
         ! (vv|P) window is open, is made by every rank of it
         call state%ints%release()
         if (.not. use_start) call state%amps%release()
      end if
      call work%release()
      ! the slab route held no whole t2 on the device during the iterations (`amps%t2` is the host array of the gathered
      ! result, or the caller's start): the device copy is made now that the update's arrays are given back, where it fits.
      ! Where it does not the solve still succeeds, the host copy is current and the device copy absent (`t2_mapped` false).
      ! A slabs_only end has no whole t2 (`keep_slabs` dropped the caller's start): `t2own` is the result and stays
      if (allocated(state%amps%t2) .and. .not. state%amps%t2_mapped .and. .not. state%result%slabs_only) then
         call state%amps%own_free()
         call state%amps%map_t2(remapped, remap_why)
         if (.not. remapped .and. local%verbose) then
            call global_logger%warning("trc_rccsd: the whole t2 is on the host only: "//trim(remap_why))
         end if
      end if
      ! the slab route held only the rank's columns of (ia|jb): the (T) and the other readers after the solve read it whole, so it
      ! is formed now from b_ov where it fits (else it is absent and they refuse)
      if (state%slab_route .and. allocated(state%ints%ovov) .and. .not. state%result%slabs_only) then
         call state%ints%form_whole_ovov(la, remapped, remap_why)
         if (.not. remapped .and. local%verbose) then
            call global_logger%warning("trc_rccsd: the whole (ia|jb) is not formed after the solve: "//trim(remap_why))
         end if
      end if
      ! the same for the rank's columns of (ij|ka)
      if (state%slab_route .and. state%ints%ooov_own .and. .not. state%result%slabs_only) then
         call state%ints%form_whole_ooov(la, remapped, remap_why)
         if (.not. remapped .and. local%verbose) then
            call global_logger%warning("trc_rccsd: the whole (ij|ka) is not formed after the solve: "//trim(remap_why))
         end if
      end if
      call la%sync()
      state%result%vv_stream_on = local%stream%on .and. .not. state%result%refused
      state%result%vv_shared = local%stream%shared .and. .not. state%result%refused
      ! A shared (vv|P) stays in its window: the copy a device (T) needs is made by `rccsd_triples_finish`, after a check of
      ! the host memory, and the window is closed by `release` (every caller of this routine releases on every rank).
      ! the (T) reads (vv|P) on the device: back on it, if it fits (no collective call: a rank without the memory has its
      ! reason in `ints%vv_why`, which the (T) refuses with, agreed over the ranks by its own agreement)
      if (.not. state%result%refused .and. allocated(state%ints%b_vv) .and. local%remap_vv) call state%ints%map_vv(remapped)
      state%result%seconds(RCCSD_TIME_TOTAL) = total%get_elapsed_time()
      call fill_seconds(state%steps, state%result)
      ! an agreed refusal already left every rank with the same result and nothing to share
      if (multi .and. .not. agreed) call share_outcome(opts%comm, rank, state, use_start)
      state%use_start = .false.
      call device_memory_set_cap(0_int64)
      if (local%verbose) call log_summary(state%result, state%steps, nranks)
      if (local%verbose .and. multi .and. allocated(state%rank_seconds)) call log_ranks(state)
   end subroutine trc_rccsd_solve

   subroutine agree_refusal(comm, res)
      !! Collective. If any rank is refused, every rank becomes refused with the message of the lowest-numbered refusing
      !! rank, so none of them goes on to a stage or a collective call the refused rank will not make and the reason
      !! is not lost
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_result_t), intent(inout) :: res

      logical :: mine, anyone
      character(len=MESSAGE_LEN) :: text

      mine = res%refused
      text = res%message
      if (mine .and. len_trim(text) == 0) text = "trc_rccsd: the run was refused"
      ! the collective call in a statement of its own: an `.and.` is free to skip an operand, and a rank that
      ! skipped the call would leave the others waiting
      anyone = rccsd_mpi_agree_text(comm, text, mine)
      if (anyone) then
         res%refused = .true.
         res%converged = .false.
         res%message = text
      end if
   end subroutine agree_refusal

   subroutine stream_decide(b, aux, opts, res)
      !! Whether the ladder streams (vv|P) from the host (trc_rccsd_stream), from the sizes the basis sets give, before any
      !! integral is built: the option or the environment, else the memory. Sets `opts%stream` and the ladder's `vv_host`; a
      !! stream that is on takes the half form (AUTO becomes it) and refuses an explicit assembled or direct one, which
      !! read the whole array on the device. A refusal is in `res`.
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_rccsd_options_t), intent(inout) :: opts
      type(trc_rccsd_result_t), intent(inout) :: res

      character(len=MESSAGE_LEN) :: text
      integer(int64) :: free
      integer :: env_mode, shared_env, gather_env, nmo, naux
      logical :: explicit_form

      if (opts%vv_stream < -1 .or. opts%vv_stream > 1) then
         call refuse(res, "opts%vv_stream must be 0 (auto), 1 (on) or -1 (off)")
         return
      end if
      call rccsd_stream_from_env(env_mode, text)
      if (len_trim(text) > 0) then
         call refuse(res, trim(text))
         return
      end if
      if (opts%vv_shared < -1 .or. opts%vv_shared > 1) then
         call refuse(res, "opts%vv_shared must be 0 (auto), 1 (on) or -1 (off)")
         return
      end if
      call rccsd_stream_shared_from_env(shared_env, text)
      if (len_trim(text) > 0) then
         call refuse(res, trim(text))
         return
      end if
      ! a bad TERCO_RCCSD_GATHER is refused here, before any work, as the two above; gather_decide reads the good one
      call rccsd_stream_gather_from_env(gather_env, text)
      if (len_trim(text) > 0) then
         call refuse(res, trim(text))
         return
      end if
      nmo = merge(b%nao_sph, b%nao, b%spherical)
      naux = merge(aux%nao_sph, aux%nao, aux%spherical)
      explicit_form = opts%ladder%form == RCCSD_LADDER_ASSEMBLED .or. opts%ladder%form == RCCSD_LADDER_DIRECT
      free = device_memory_free_bytes()
      if (opts%vv_free_cap > 0) free = opts%vv_free_cap
      call rccsd_stream_decide(opts%vv_stream, env_mode, max(nmo - opts%nocc, 0), naux, free, explicit_form, opts%stream)
      if (opts%stream%on .and. explicit_form) then
         call refuse(res, "the (vv|P) stream (opts%vv_stream, --cc-vv-stream, "//RCCSD_STREAM_ENV//") needs the half "// &
                     "ladder form: the assembled and direct forms read (vv|P) whole on the device; use --cc-ladder auto "// &
                     "or switch the stream off")
         return
      end if
      call stream_apply(opts)
   end subroutine stream_decide

   subroutine shared_decide(opts, multi, res)
      !! Whether the host (vv|P) of a streamed run is the node's one shared window (`opts%stream%shared`), after the stream is
      !! decided and agreed, and whether (vv|P) fits on the device of every rank (`opts%stream%fits`: each rank's own fit, the
      !! minimum over the ranks, made BEFORE the build so that the decision can use it). `opts%vv_shared`, else
      !! TERCO_RCCSD_VV_SHARED for auto; over ranks the FIRST rank's mode is everyone's (one broadcast, so ranks given different
      !! options still make the same collective calls).
      !!
      !! DECISION TABLE (stream x shared mode x fits x slab form):
      !!   stream off                     private, nothing else. An explicit option "on" with the stream explicitly off (option
      !!                                  or environment off) is refused; with the stream off by auto, or the mode from the
      !!                                  ENVIRONMENT, it is logged and the copy is private
      !!   mode off                       private: fits -> mapped before the setups; not fits -> the slab form runs on host rows
      !!                                  (stream_place), without it the run is refused (vv_settle). Over several ranks, a node
      !!                                  that cannot hold a private host copy per rank refuses the run before the build
      !!   mode auto, stream on           shared only over several ranks, with some node of more than one AND either (vv|P) not
      !!                                  fitting on some device or the private host copies (node size x 8 v^2 naux + margin)
      !!                                  not fitting some node's MemAvailable. Fits everywhere -> private and the private rows
      !!                                  above apply. Copies that fit no node and no node to share on: refused before the build
      !!   mode on, stream on             the window is used (the test path; no communicator: logged, private). Fits on every
      !!                                  device after the build AND the hosts hold the copies beside the window -> `stream_place`
      !!                                  copies it out and maps it BEFORE the setups and closes the window (the run is then the
      !!                                  private one); otherwise the window stays for the iterations, the slab form reads it,
      !!                                  and without the slab form the run is refused (vv_settle)
      !! The device fit is measured twice: here before the build (what decides the window) and in `stream_place` after it, where
      !! the build's own integral blocks are on the device (a window is kept, not copied out, when it no longer fits).
      !! The host test counts (vv|P) only, with a 256 MiB margin: the amplitude store's window of the (T) (33 GiB a node for the
      !! uracil dimer at aug-cc-pVQZ), the slabs kept on the host and a gather are not in it. One process (no communicator) and
      !! the stream-off path are not checked against the host at all.
      !! An open window ends with the run's `release`; the (T) copies it out when it needs the whole array on the device
      !! (rccsd_triples_finish). Collective over `opts%comm` when `multi`.
      type(trc_rccsd_options_t), intent(inout) :: opts
      logical, intent(in) :: multi
      type(trc_rccsd_result_t), intent(inout) :: res

      character(len=MESSAGE_LEN) :: text
      integer :: mode, env_mode
      integer :: words(2)
      integer(int32) :: fit(4)
      integer(int64) :: free, avail, need_private, need_window
      integer :: nsize, most
      logical :: explicit, host_private

      opts%stream%shared = .false.
      opts%stream%host_fits = .true.
      host_private = .true.
      most = 1
      mode = opts%vv_shared
      explicit = mode /= 0
      if (mode == 0) then
         call rccsd_stream_shared_from_env(env_mode, text)
         mode = env_mode
      end if
      if (multi) then
         words = rccsd_mpi_control_words(opts%comm, [mode, merge(1, 0, explicit)])
         mode = words(1)
         explicit = words(2) == 1
      end if
      if (opts%stream%on) then
         free = device_memory_free_bytes()
         if (opts%vv_free_cap > 0) free = opts%vv_free_cap
         fit = 1_int32
         fit(1) = merge(1_int32, 0_int32, free <= 0 .or. opts%stream%vvp_bytes <= free)
         if (multi) then
            ! A whole device copy of (vv|P) costs every rank of a node a private host copy as well (the private build keeps
            ! it; a window is copied out, `unshare`), and a node of four 80 GB GPUs can have less host memory than four
            ! copies: the uracil dimer at aug-cc-pVQZ (67.3 GB of (vv|P)) was killed by the OOM killer on 251 GB nodes. So the
            ! hosts are asked as well, here before the build, agreed as the worst node (an unreadable MemAvailable counts as
            ! room, as in `unshare`).
            call rccsd_vvstore_node_memory(opts%comm, avail, nsize)
            if (opts%host_avail_cap > 0) avail = opts%host_avail_cap
            need_private = int(nsize, int64)*opts%stream%vvp_bytes + HOST_MARGIN_BYTES
            need_window = need_private + opts%stream%vvp_bytes
            fit(2) = merge(1_int32, 0_int32, avail < 0 .or. need_private <= avail)
            fit(3) = merge(1_int32, 0_int32, avail < 0 .or. need_window <= avail)
            fit(4) = -int(nsize, int32)
            call rccsd_mpi_min_ints(opts%comm, fit)
            most = -int(fit(4))
         end if
         opts%stream%fits = fit(1) == 1
         host_private = fit(2) == 1
         ! where a window is open the copies are made beside it
         opts%stream%host_fits = merge(fit(3) == 1, host_private, mode > 0 .or. (mode == 0 .and. most > 1))
      end if
      if (mode < 0) then
         ! private copies only: refused before the build when some node cannot hold one per rank
         if (opts%stream%on .and. .not. host_private) then
            call refuse(res, "the private host copies of (vv|P) do not fit: "//to_string(most)//" ranks on a node x "// &
                        to_string(opts%stream%vvp_bytes)//" bytes plus a margin of "//to_string(HOST_MARGIN_BYTES)// &
                        " bytes is more than some node has available (MemAvailable); --cc-vv-shared auto or on keeps one "// &
                        "copy per node")
         end if
         return
      end if
      if (.not. opts%stream%on) then
         if (mode > 0 .and. explicit .and. opts%stream%why <= 1) then
            call refuse(res, "the shared (vv|P) store (opts%vv_shared, --cc-vv-shared) is the stream's host copy: it needs the "// &
                        "(vv|P) stream on, and the stream was switched off (opts%vv_stream, --cc-vv-stream)")
         else if (mode > 0 .and. opts%verbose) then
            call global_logger%info("  rccsd: the shared (vv|P) store does not apply (the stream is off): the host copy stays "// &
                                    "private")
         end if
         return
      end if
      if (mode > 0) then
         if (.not. opts%has_comm) then
            if (opts%verbose) then
               call global_logger%info("  rccsd: the shared (vv|P) store does not apply (no communicator, one process: nothing "// &
                                       "to share): the host copy stays private")
            end if
            return
         end if
         opts%stream%shared = .true.
         return
      end if
      if (.not. multi) return
      ! auto: one window per node where a node holds several ranks and either (vv|P) does not fit on some device (the slab form
      ! reads its rows from the host) or the private host copies do not fit some node
      if (opts%stream%fits .and. host_private) return
      opts%stream%shared = most > 1
      if (.not. opts%stream%shared .and. .not. host_private) then
         call refuse(res, "the private host copies of (vv|P) do not fit and no node holds several ranks to share one: "// &
                     to_string(opts%stream%vvp_bytes)//" bytes per rank plus a margin of "//to_string(HOST_MARGIN_BYTES)// &
                     " bytes is more than some node has available (MemAvailable)")
      end if
   end subroutine shared_decide

   subroutine stream_place(opts, state, multi)
      !! After a streamed build, before any setup sizes anything. Two branches, the same on every rank:
      !!  - (vv|P) fits on the device of EVERY rank (each rank's own fit, then the minimum over the ranks): it is mapped now,
      !!    so every plan (the ladder's tiles, where the DIIS history lives, the slab setup's memory check, W) counts its bytes
      !!    as taken, and after the slab form is committed on all ranks `vv_settle` takes it off again for the iterations
      !!    (the plans stay sized with it counted: conservative, nothing is re-planned);
      !!  - it does not fit on some rank: it is NOT mapped, the setups are sized without it, and the run needs the slab form,
      !!    which reads rows of it from the host (`vv_settle` refuses, agreed, where the slab form is not available).
      !! Collective over the ranks when `multi`. `opts%vv_free_cap` stands in for the free device memory of the fit test.
      !! With the host (vv|P) in the node's shared window there is no array of the rank to map: only the fit is decided here.
      type(trc_rccsd_options_t), intent(inout) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      logical, intent(in) :: multi

      character(len=MESSAGE_LEN) :: text
      integer(int32) :: fit(1)
      integer(int64) :: free, need
      logical :: ok

      if (state%ints%vv_mapped .or. .not. state%ints%has_vv()) return
      if (state%ints%vv_store%is_open()) then
         ! the node's window: the fit was agreed before the build (`shared_decide`). Not fitting: it stays, the slab form reads
         ! its rows. Fitting (a forced window): the copy is made and mapped now, as a private run's is, and the window
         ! is closed: the setups, the ladder's host tiles and the rows then read the private array
         ! the device fit agreed before the build did not count what the build left on the device (its integral blocks,
         ! 13 GB per rank for the uracil dimer at aug-cc-pVQZ, where 67.3 GB of (vv|P) then failed to map after 75.6 GB had
         ! been free): measured again now, as the private branch below does
         free = device_memory_free_bytes()
         if (opts%vv_free_cap > 0) free = opts%vv_free_cap
         fit(1) = merge(1_int32, 0_int32, free <= 0 .or. 8_int64*state%ints%vv_elements() <= free)
         if (multi) call rccsd_mpi_min_ints(opts%comm, fit)
         if (fit(1) == 0) opts%stream%fits = .false.
         if (.not. opts%stream%fits .or. .not. opts%stream%host_fits) then
            opts%stream%fits = .false.
            if (opts%verbose) then
               if (fit(1) == 0 .or. opts%stream%host_fits) then
                  call global_logger%info("  rccsd: (vv|P) stays in the shared window (it does not fit on the device of "// &
                                          "every rank): the setups are sized without it and the run needs the slab form")
               else
                  call global_logger%info("  rccsd: (vv|P) stays in the shared window (the hosts cannot hold a copy per "// &
                                          "rank): the setups are sized without it and the run needs the slab form")
               end if
            end if
            return
         end if
         call state%ints%unshare(text, opts%host_avail_cap)
         if (len_trim(text) > 0) then
            call refuse(state%result, trim(text))
            return
         end if
         call state%ints%map_vv(ok)
         if (.not. ok) call refuse(state%result, "the (vv|P) stream could not map (vv|P) before the setups: "// &
                                   trim(state%ints%vv_why))
         return
      end if
      free = device_memory_free_bytes()
      if (opts%vv_free_cap > 0) free = opts%vv_free_cap
      need = 8_int64*state%ints%vv_elements()
      fit(1) = merge(1_int32, 0_int32, free <= 0 .or. need <= free)
      if (multi) call rccsd_mpi_min_ints(opts%comm, fit)
      opts%stream%fits = fit(1) == 1
      if (.not. opts%stream%fits) then
         if (opts%verbose) then
            call global_logger%info("  rccsd: (vv|P) does not fit on the device of every rank: the setups are sized without "// &
                                    "it and the run needs the slab form")
         end if
         return
      end if
      call state%ints%map_vv(ok)
      if (.not. ok) call refuse(state%result, "the (vv|P) stream could not map (vv|P) before the setups: "// &
                                trim(state%ints%vv_why))
   end subroutine stream_place

   subroutine stream_apply(opts)
      !! The ladder options that follow from `opts%stream`
      type(trc_rccsd_options_t), intent(inout) :: opts

      opts%ladder%vv_host = opts%stream%on
      if (opts%stream%on .and. opts%ladder%form == RCCSD_LADDER_AUTO) then
         opts%ladder%form = RCCSD_LADDER_HALF
         opts%stream%form_auto = .true.
      end if
   end subroutine stream_apply

   subroutine stream_agree(comm, opts)
      !! Collective. The stream is on on every rank when it is on on any: ranks see different free memory, and the ranks'
      !! ladders must be one scheme
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_options_t), intent(inout) :: opts

      integer(int32) :: off(1)

      off(1) = merge(0_int32, 1_int32, opts%stream%on)
      call rccsd_mpi_min_ints(comm, off)
      if (off(1) == 0 .and. .not. opts%stream%on) then
         opts%stream%on = .true.
         opts%stream%why = 4
      end if
      call stream_apply(opts)
   end subroutine stream_agree

   subroutine follower_amps(state, use_start, intended)
      !! A rank that does not iterate its own copy of the whole amplitudes: device-mapped amplitudes of the integrals' size for
      !! the broadcast to fill. The caller's own, when `use_start` and they have the size, are kept (the broadcast overwrites
      !! them). On the slab route (`intended`) nothing is broadcast: t1 only is made unless the run starts from the caller's
      !! amplitudes, and then every rank must hold them, whole on the host and pair-symmetric like the first rank's, else the
      !! rank refuses (the caller agrees it and the run ends on every rank).
      type(trc_rccsd_state_t), intent(inout) :: state
      logical, intent(in) :: use_start
      logical, intent(in) :: intended

      logical :: keep

      keep = .false.
      if (use_start) then
         keep = allocated(state%amps%t1) .and. allocated(state%amps%t2)
         if (keep) keep = state%amps%no == state%ints%no .and. state%amps%nv == state%ints%nv
      end if
      if (intended .and. use_start) then
         if (.not. keep) then
            call refuse(state%result, "use_start: the first rank starts from the caller's amplitudes and this rank has none "// &
                        "with the (no, nv) of this calculation: every rank must hold the whole starting t2 on the host")
            return
         end if
         if (.not. start_is_pair_symmetric(state%amps%t1, state%amps%t2, state%ints%no, state%ints%nv)) then
            call refuse(state%result, "use_start: the first rank's start is pair-symmetric and this rank's is not")
            return
         end if
         call state%amps%push()
         return
      end if
      if (.not. keep) then
         call state%amps%init(state%ints%no, state%ints%nv, t1_only=intended)
         if (state%amps%status%has_error()) call refuse(state%result, state%amps%status%get_message())
      end if
   end subroutine follower_amps

   subroutine restore_start_t2(state)
      !! The caller's own starting t2 goes back on the device when a store-fed (T) took it off (`amps%unmap_t2`): the iterations
      !! of the whole route read it there (the slab route does not: its caller skips this). A refusal (it does not fit) is in
      !! `state%result`; a no-op when it is mapped, and when there is no t2 (`stages_setup` and `follower_amps` refuse that)
      type(trc_rccsd_state_t), intent(inout) :: state

      character(len=MESSAGE_LEN) :: why
      logical :: ok, was_mapped

      if (.not. allocated(state%amps%t2)) return
      was_mapped = state%amps%t2_mapped
      call state%amps%map_t2(ok, why)
      if (.not. ok) call refuse(state%result, trim(why))
      state%t2_fresh = ok .and. .not. was_mapped
   end subroutine restore_start_t2

   subroutine share_outcome(comm, rank, state, use_start)
      !! Collective. Rank 0's `state%result` and amplitudes to every rank (module header, RANKS), and every rank's
      !! ladder seconds, counted work and computing seconds to every rank (the work is each rank's own tally, gathered
      !! in the same statement as the seconds: a follower's is not derived on rank 0). A refused result ends here, with
      !! the other ranks' blocks and amplitudes given back as rank 0's were.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: rank
      type(trc_rccsd_state_t), intent(inout) :: state
      logical, intent(in) :: use_start

      real(dp) :: packet(PACKET_LEN)

      allocate (state%rank_seconds(6, comm%size()))
      state%rank_seconds = rccsd_mpi_gather_values(comm, [state%result%seconds(RCCSD_TIME_LADDER), &
                                                          sum(state%steps%t(RCCSD_ST_INTER:RCCSD_ST_ENERGY)), &
                                                          state%steps%t(RCCSD_ST_BCAST) + state%steps%t(RCCSD_ST_REDUCE), &
                                                          state%steps%t(RCCSD_ST_WAIT), &
                                                          rccsd_report_counted_flops(state%steps), &
                                                          rccsd_report_compute_seconds(state%steps%t)])
      if (rank == 0) call result_to_packet(state%result, packet)
      call bcast(comm, packet, int(PACKET_LEN), 0)
      if (rank /= 0) call packet_to_result(packet, state%result)
      if (state%result%refused) then
         call state%ints%release()
         if (.not. use_start) call state%amps%release()
         return
      end if
      ! the slab route leaves every rank the same t1 (the DIIS broadcasts it) and the gathered whole t2: nothing to send
      if (state%slab_share) return
      call rccsd_mpi_bcast_amps(comm, state%amps%t1, state%amps%t2, 0)
      if (rank /= 0) call state%amps%push()
   end subroutine share_outcome

   subroutine result_to_packet(res, packet)
      !! `res` as doubles, in the order `packet_to_result` reads them back (counts and flags are exact in a double)
      type(trc_rccsd_result_t), intent(in) :: res
      real(dp), intent(out) :: packet(PACKET_LEN)

      integer :: i

      packet = 0.0_dp
      packet(1:PK_NREAL) = [res%e_mp2, res%e_ccsd, res%e_singles, res%e_doubles, res%de, res%step_max, &
                            res%step_norm2, res%t1_diagnostic]
      packet(PK_SECONDS + 1:PK_SECONDS + RCCSD_NTIME) = res%seconds
      packet(PK_FLAGS + 1:PK_FLAGS + PK_NFLAG) = [merge(1.0_dp, 0.0_dp, res%converged), &
                                                  merge(1.0_dp, 0.0_dp, res%refused), &
                                                  merge(1.0_dp, 0.0_dp, res%finite), real(res%iterations, dp), &
                                                  real(res%no, dp), real(res%nv, dp), real(res%naux, dp), &
                                                  real(res%nfrozen, dp), real(res%diis_restarts, dp), &
                                                  merge(1.0_dp, 0.0_dp, res%diis_distributed), &
                                                  merge(1.0_dp, 0.0_dp, res%slab_amps), &
                                                  merge(1.0_dp, 0.0_dp, res%vv_streamed), &
                                                  merge(1.0_dp, 0.0_dp, res%vv_unmapped), &
                                                  merge(1.0_dp, 0.0_dp, res%vv_stream_on), &
                                                  merge(1.0_dp, 0.0_dp, res%vv_shared), &
                                                  merge(1.0_dp, 0.0_dp, res%slabs_only)]
      do i = 1, MESSAGE_LEN
         packet(PK_TEXT + i) = real(iachar(res%message(i:i)), dp)
      end do
   end subroutine result_to_packet

   subroutine packet_to_result(packet, res)
      !! The inverse of `result_to_packet`; the fields (T) fills are left at their defaults
      real(dp), intent(in) :: packet(PACKET_LEN)
      type(trc_rccsd_result_t), intent(out) :: res

      integer :: i
      real(dp) :: f(PK_NFLAG)

      res%e_mp2 = packet(1)
      res%e_ccsd = packet(2)
      res%e_singles = packet(3)
      res%e_doubles = packet(4)
      res%de = packet(5)
      res%step_max = packet(6)
      res%step_norm2 = packet(7)
      res%t1_diagnostic = packet(8)
      res%seconds = packet(PK_SECONDS + 1:PK_SECONDS + RCCSD_NTIME)
      f = packet(PK_FLAGS + 1:PK_FLAGS + PK_NFLAG)
      res%converged = f(1) > 0.5_dp
      res%refused = f(2) > 0.5_dp
      res%finite = f(3) > 0.5_dp
      res%iterations = nint(f(4))
      res%no = nint(f(5))
      res%nv = nint(f(6))
      res%naux = nint(f(7))
      res%nfrozen = nint(f(8))
      res%diis_restarts = nint(f(9))
      res%diis_distributed = f(10) > 0.5_dp
      res%slab_amps = f(11) > 0.5_dp
      res%vv_streamed = f(12) > 0.5_dp
      res%vv_unmapped = f(13) > 0.5_dp
      res%vv_stream_on = f(14) > 0.5_dp
      res%vv_shared = f(15) > 0.5_dp
      res%slabs_only = f(16) > 0.5_dp
      do i = 1, MESSAGE_LEN
         res%message(i:i) = achar(nint(packet(PK_TEXT + i)))
      end do
   end subroutine packet_to_result

   subroutine add_integral_pieces(ints, stab)
      !! The pieces of the integral build (time and flops each, trc_rccsd_ints) as rows under its own
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(step_table_t), intent(inout) :: stab

      integer :: k

      do k = RCCSD_ST_METRIC, RCCSD_ST_BLOCKS
         call stab%add_time(k, ints%seconds(k))
         call stab%add_flop(k, ints%flops(k))
      end do
   end subroutine add_integral_pieces

   subroutine fill_seconds(stab, res)
      !! `res%seconds` from the table's totals, in the stages `RCCSD_TIME_*` have always meant
      type(step_table_t), intent(in) :: stab
      type(trc_rccsd_result_t), intent(inout) :: res

      res%seconds(RCCSD_TIME_INTEGRALS) = stab%t(RCCSD_ST_INTEGRALS)
      res%seconds(RCCSD_TIME_INTER) = stab%t(RCCSD_ST_INTER)
      res%seconds(RCCSD_TIME_W) = stab%t(RCCSD_ST_W)
      res%seconds(RCCSD_TIME_LADDER) = stab%t(RCCSD_ST_LADDER) + stab%t(RCCSD_ST_DRESSING)
      res%seconds(RCCSD_TIME_AMPS) = stab%t(RCCSD_ST_T1) + stab%t(RCCSD_ST_T2) + stab%t(RCCSD_ST_RING)
      res%seconds(RCCSD_TIME_DIIS) = stab%t(RCCSD_ST_DIIS)
   end subroutine fill_seconds

   function start_is_pair_symmetric(t1, t2, no, nv) result(sym)
      !! True when tau = t2 + t1 t1 of these host amplitudes has tau(j,i,b,a) = tau(i,j,a,b) to round-off
      !! (t1 t1 always has, so only t2 is looked at). A NaN anywhere answers false: the general path assumes nothing.
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv)
      logical :: sym

      real(dp), parameter :: REL = 1.0e-12_dp  !! far above the round-off of an update, far below a real asymmetry
      integer :: i, j, a, b
      real(dp) :: gap, big

      gap = 0.0_dp
      big = 0.0_dp
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  gap = max(gap, abs(t2(i, j, a, b) - t2(j, i, b, a)))
                  big = max(big, abs(t2(i, j, a, b)))
               end do
            end do
         end do
      end do
      sym = gap <= REL*big .and. is_finite(sum(t2)) .and. is_finite(sum(t1))
   end function start_is_pair_symmetric

   subroutine refuse(res, text)
      !! The run did not start
      type(trc_rccsd_result_t), intent(inout) :: res
      character(len=*), intent(in) :: text

      res%refused = .true.
      res%converged = .false.
      ! The integral layer's messages already name their module (trc_rccsd_ints: ...).
      if (len(text) >= 4) then
         if (text(1:4) == "trc_") then
            res%message = text
            return
         end if
      end if
      res%message = "trc_rccsd: "//text
   end subroutine refuse

   function options_ok(opts, res) result(ok)
      !! True when the options are usable; else `res` says which is not
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_result_t), intent(inout) :: res
      logical :: ok

      ok = .false.
      if (opts%nocc < 1) then
         call refuse(res, "opts%nocc must be the number of doubly occupied orbitals (>= 1)")
      else if (opts%nfrozen < 0) then
         call refuse(res, "opts%nfrozen must be given as a count >= 0 (the count-by-element helper is in the API layer)")
      else if (opts%max_iterations < 1 .or. opts%diis_size < 0 .or. opts%diis_start < 1) then
         call refuse(res, "max_iterations and diis_start must be >= 1 and diis_size >= 0")
      else if (.not. (opts%conv_energy > 0.0_dp .and. opts%conv_amplitude > 0.0_dp)) then
         call refuse(res, "the convergence thresholds must be positive")
      else
         ok = .true.
      end if
   end function options_ok

   subroutine build_integrals(b, aux, pl, cmo, eps, opts, la, state)
      !! The options, then the fitted blocks into `state%ints`; a refusal is in `state%result`
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_state_t), intent(inout) :: state

      type(trc_rccsd_ints_options_t) :: bopts
      character(len=200) :: line

      ! A shared build is collective: a rank refused by its options still calls it, with the refusal, so that every rank is in
      ! the agreement that comes before the window is opened (the build refuses on all of them)
      if (.not. options_ok(opts, state%result)) then
         if (.not. opts%stream%shared) return
         bopts%refused = state%result%message
      end if
      bopts%nalpha = opts%nocc
      bopts%nbeta = merge(opts%nocc, opts%nbeta, opts%nbeta < 0)
      bopts%nfrozen = opts%nfrozen
      bopts%aux_block = opts%aux_block
      bopts%has_ecp = opts%has_ecp
      bopts%vv_stream = opts%stream%on
      bopts%vv_tile = opts%ladder%c_tile
      bopts%vv_shared = opts%stream%shared
      if (opts%has_comm) bopts%comm = opts%comm
      if (state%slab_route) call own_columns(b, opts, bopts, state%result)
      if (state%result%refused) return
      if (opts%verbose .and. opts%stream%shared) then
         write (line, "(a,f0.3,a)") "  rccsd: opening the shared (vv|P) window of ", &
            1.0e-9_dp*bytes_vv(b, aux, opts%nocc), &
            " GB per node: Open MPI backs it with a file in /dev/shm, which must hold it"
         call global_logger%info(trim(line))
      end if
      call state%ints%build(b, aux, pl, cmo, eps, la, bopts)
      if (state%ints%status%has_error()) then
         call refuse(state%result, state%ints%status%get_message())
         return
      end if
      state%result%no = state%ints%no
      state%result%nv = state%ints%nv
      state%result%naux = state%ints%naux
      state%result%nfrozen = state%ints%nfrozen
      if (opts%verbose) call log_header(state%result, opts)
      if (opts%verbose .and. opts%stream%on) then
         call rccsd_stream_describe_store(opts%stream%shared, 8_int64*state%ints%nv*state%ints%nv*state%ints%naux, &
                                          state%ints%vv_store%node_size(), line)
         call global_logger%info(trim(line))
      end if
   end subroutine build_integrals

   pure function bytes_vv(b, aux, nocc) result(n)
      !! 8 v^2 naux as a real number of bytes: what (vv|P) takes
      type(trc_basis_t), intent(in) :: b, aux
      integer, intent(in) :: nocc
      real(dp) :: n

      n = 8.0_dp*real(max(merge(b%nao_sph, b%nao, b%spherical) - nocc, 0), dp)**2* &
          real(merge(aux%nao_sph, aux%nao, aux%spherical), dp)
   end function bytes_vv

   subroutine run_stages(opts, la, state, work, use_start)
      !! From built integrals to the end of the iteration of a one-rank run; may return anywhere, `work` is released
      !! by the caller
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      logical, intent(in) :: use_start

      type(trc_rccsd_options_t) :: run_opts
      logical :: go
      real(dp) :: e_start

      run_opts = opts
      ! one rank has no slab form: (vv|P) is on the device (`stream_place`) or the run is refused
      call vv_settle(run_opts, state, .false., "one rank has no slab form")
      if (state%result%refused) return
      if (run_opts%stream%on .and. run_opts%stream%why >= 2) then
         ! an automatic decision with the array mapped anyway: the ladder reads it there, and keeps AUTO's choice of form.
         ! A forced stream (option, environment) keeps its host tiles: that is the path under test
         run_opts%ladder%vv_host = .false.
         if (run_opts%stream%form_auto) run_opts%ladder%form = RCCSD_LADDER_AUTO
      end if
      call stages_setup(run_opts, la, state, work, use_start, go)
      if (state%result%refused) return
      e_start = state%result%e_ccsd
      if (go) call run_iterations(run_opts, la, state, work, e_start, opts%max_iterations)
      call stages_finish(state, work)
   end subroutine run_stages

   subroutine vv_settle(opts, state, slab, why)
      !! Where (vv|P) is during the iterations of a streamed run, after the setups (`stream_place` put it on the device where
      !! it fits). With the slab form (`slab`, committed on every rank) the rows of it are `vv_rows` and the whole array
      !! comes off the device. Without it, the readers of the whole array need it: a run that mapped it keeps it (only
      !! the ladder streams, which the log says), and a run that could not refuses, agreed by the caller's next agreement,
      !! saying that it does not fit and why the slab form is not there (`why`). A run whose host (vv|P) is the node's shared
      !! window (open only where it does not fit) is refused the same way without the slab form. A run that did not stream:
      !! nothing to do.
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      logical, intent(in) :: slab
      character(len=*), intent(in) :: why

      if (.not. opts%stream%on) return
      if (slab) then
         if (state%ints%vv_mapped) call state%ints%unmap_vv()
         if (opts%verbose) then
            call global_logger%info("  rccsd: the slab form reads its rows of (vv|P): the whole array is off the device "// &
                                    "during the iterations")
         end if
      else if (state%ints%vv_store%is_open()) then
         ! the window is open only where (vv|P) does not fit on the device (`stream_place` closes it where it does), and the
         ! readers of the whole array have nowhere to read it
         call refuse(state%result, "(vv|P) does not fit on the device and the slab form is not available: "//why)
      else if (state%ints%vv_mapped) then
         if (opts%verbose) then
            call global_logger%info("  rccsd: this run has no slab form ("//why//"), so (vv|P) stays on the device")
         end if
      else
         call refuse(state%result, "(vv|P) does not fit on the device and the slab form is not available: "//why)
      end if
   end subroutine vv_settle

   function whole_held(state, work) result(held)
      !! True when this rank holds a whole o^2 v^2 array of the iterations on the slab route (the t2 of the amplitudes, the
      !! update's tau or its transfer staging, a DIIS segment as long as the whole vector, or the integrals' ovov or oovv): the
      !! slab route
      !! promises none, and a test reads this to hold it to that
      type(trc_rccsd_state_t), intent(in) :: state
      type(run_work_t), intent(in) :: work
      logical :: held

      integer(int64) :: whole

      held = .false.
      if (.not. work%upd%slab_t2) return
      whole = int(state%ints%no, int64)**2*int(state%ints%nv, int64)**2
      held = allocated(state%amps%t2) .or. allocated(work%upd%xf%stage)
      if (allocated(work%upd%inter%tau)) held = held .or. size(work%upd%inter%tau, kind=int64) >= whole
      if (allocated(state%ints%ovov)) held = held .or. size(state%ints%ovov, kind=int64) >= whole
      if (allocated(state%ints%oovv)) held = held .or. size(state%ints%oovv, kind=int64) >= whole
      ! the o^3 v arrays: the integrals' ooov, the scratch's lam and the update's lamp are own columns on the route
      if (allocated(state%ints%ooov)) held = held .or. .not. state%ints%ooov_own
      if (allocated(work%upd%scr%lam)) held = held .or. .not. work%upd%scr%lam_own
      if (allocated(work%upd%lamp)) held = held .or. .not. work%upd%lamp_own
      if (work%dd%active) held = held .or. work%dd%seg_len >= whole
   end function whole_held

   subroutine stages_finish(state, work)
      !! The converged (or last) amplitudes to the host, and what is measured on them
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(in) :: work

      call state%amps%pull()
      state%result%t1_diagnostic = sqrt(sum(state%amps%t1**2)/(2.0_dp*real(state%ints%no, dp)))
      state%result%diis_restarts = work%diis%restarts
      state%result%diis_distributed = work%dd%active
      state%result%slab_amps = work%upd%slab_t2
      state%result%vv_streamed = work%upd%ls%vv_source == RCCSD_VV_HOST
      state%result%vv_unmapped = .not. state%ints%vv_mapped
   end subroutine stages_finish

   subroutine stages_setup(opts, la, state, work, use_start, go, intended, tile_cap)
      !! The first rank's part before the iterations: the update, the starting amplitudes, the DIIS history and the
      !! energy of the start. A refusal is in `state%result`. `go` is false when no iteration is to run (a refusal, or
      !! a start that has no finite energy: then `state%result` says so)
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      logical, intent(in) :: use_start
      logical, intent(out) :: go
      logical, intent(in), optional :: intended
      !! the slab route is intended (`slab_intended`, agreed over the ranks before this rank's setup): absent, a one-rank run
      integer(int64), intent(in), optional :: tile_cap
      !! the cap on the owned ladder's tile arrays the ranks agreed on (`rccsd_update_tile_cap`, before any setup): absent, none

      integer :: no, nv
      real(dp) :: e_start
      logical :: defer
      type(trc_rccsd_ladder_options_t) :: ladder
      character(len=300) :: line

      go = .false.
      no = state%ints%no
      nv = state%ints%nv
      ladder = opts%ladder
      if (is_multi(opts)) call ladder_for_ranks(ladder, state%result)
      if (state%result%refused) return
      if (present(tile_cap)) call rccsd_driver_apply_cap(ladder, tile_cap)
      ! A run whose slab form is intended (agreed before the first allocation) never needs W, its scratch or the whole new t2 on
      ! this rank: they are not allocated, and there is no way back to them (module header, SLAB ROUTE)
      defer = .false.
      if (present(intended)) defer = intended
      if (use_start) then
         if (.not. allocated(state%amps%t1) .or. .not. allocated(state%amps%t2) .or. state%amps%no /= no .or. &
             state%amps%nv /= nv) then
            call refuse(state%result, "use_start: state%amps is not allocated with the (no, nv) of this calculation")
            return
         end if
         ! The half ladder halves its contraction with tau(j,i,d,c) = tau(i,j,c,d). Amplitudes of the caller's
         ! need not have it, and the terms of the t2 equation carry an asymmetry on, so such a run takes the
         ! general path throughout (one more contraction a pass).
         work%upd%tau_symmetric = start_is_pair_symmetric(state%amps%t1, state%amps%t2, no, nv)
         if (.not. work%upd%tau_symmetric .and. opts%verbose) then
            call global_logger%info("  rccsd: the starting t2 is not symmetric under (i,a) <-> (j,b); the ladder "// &
                                    "takes its general path")
         end if
         ! t2 was copied in at the start of the run when it had been taken off the device (`restore_start_t2`)
         if (state%t2_fresh) then
            call state%amps%push_t1()
         else
            call state%amps%push()
         end if
         state%t2_fresh = .false.
      else
         if (opts%amps_free_cap > 0) call device_memory_set_cap(opts%amps_free_cap)
         call state%amps%init(no, nv, t1_only=defer)
         if (opts%amps_free_cap > 0) call device_memory_set_cap(opts%device_free_cap)
         if (state%amps%status%has_error()) then
            call refuse(state%result, state%amps%status%get_message())
            return
         end if
      end if
      call work%newamps%init(no, nv, t1_only=defer)
      if (work%newamps%status%has_error()) then
         call refuse(state%result, work%newamps%status%get_message())
         return
      end if
      ! The update's work arrays after the amplitudes and newamps, which every run holds: what `upd%init` sizes from the
      ! free device memory (the ladder's form under AUTO) then sees them already taken, not memory it will lose to them.
      if (is_multi(opts)) then
         call slab_cap_on(opts, defer)
         call work%upd%init(state%ints, ladder, comm=opts%comm, slab_route=defer)
      else
         call work%upd%init(state%ints, ladder)
      end if
      if (work%upd%status%has_error()) then
         call slab_cap_off(opts)
         call refuse(state%result, work%upd%status%get_message())
         return
      end if
      if (is_multi(opts)) call share_set(opts, state, work)
      call slab_cap_off(opts)
      if (state%result%refused) return
      if (opts%verbose) then
         call rccsd_stream_describe(opts%stream, work%upd%ls%c_tile, &
                                    opts%stream%on .and. work%upd%ls%vv_source /= RCCSD_VV_HOST, line)
         call global_logger%info(trim(line))
      end if
      ! the step is named for the form that ran, which the options may have left to the selector
      state%steps%names(RCCSD_ST_LADDER) = merge("ladder, assembled", "ladder, direct   ", &
                                               work%upd%ls%form == RCCSD_LADDER_ASSEMBLED)
      if (work%upd%ls%form == RCCSD_LADDER_HALF) state%steps%names(RCCSD_ST_LADDER) = "ladder, half"
      ! the distributed history is set up on every rank after the setup is agreed (`dd_setup`), whole history or not
      if (.not. defer) then
         call diis_setup(opts, state, work, no, nv)
         if (state%result%refused) return
      end if

      if (defer) then
         ! the slab route forms its start per slab and sums its energy and its E_MP2 over the ranks (`slab_start`): no whole
         ! t2 or (ia|jb) exists here
         go = .true.
         return
      end if
      state%result%e_mp2 = state%ints%mp2_energy()
      if (use_start) then
         ! the whole energy of the start, whatever slab of d the first rank's scratch holds
         call rccsd_inter_energy_ovov(state%ints, state%amps, work%upd%scr, state%result%e_singles, state%result%e_doubles)
      else
         call rccsd_inter_mp2_guess(state%ints, state%amps, work%upd%scr, state%result%e_doubles)
         state%result%e_singles = 0.0_dp
      end if
      e_start = state%result%e_singles + state%result%e_doubles
      if (.not. is_finite(e_start)) then
         ! e_ccsd stays 0: no finite energy exists to report
         state%result%e_singles = 0.0_dp
         state%result%e_doubles = 0.0_dp
         state%result%finite = .false.
         state%result%message = "trc_rccsd: the starting amplitudes give a NaN or infinite energy; no finite energy was "// &
                                "obtained, stopped, not converged"
         call global_logger%warning(trim(state%result%message))
      else
         state%result%e_ccsd = e_start
         go = .true.
      end if
   end subroutine stages_setup

   function diis_on_host(opts, need) result(host)
      !! The history goes to the host when asked, or when `need` bytes do not fit in DIIS_FREE_FRACTION of the free device
      !! memory (with a warning)
      type(trc_rccsd_options_t), intent(in) :: opts
      integer(int64), intent(in) :: need
      logical :: host

      integer(int64) :: free

      free = device_memory_free_bytes()
      host = opts%diis_host
      if (.not. host .and. free > 0 .and. need > 0) then
         if (real(need, dp) > DIIS_FREE_FRACTION*real(free, dp)) then
            host = .true.
            call global_logger%warning("trc_rccsd: the DIIS history ("//to_string(real(need, dp)/1.0e9_dp, "f0.1")// &
                                       " GB) does not fit in "//to_string(nint(100*DIIS_FREE_FRACTION))// &
                                       "% of the free device memory ("//to_string(real(free, dp)/1.0e9_dp, "f0.1")// &
                                       " GB): kept on the host, about 2% slower an iteration")
         end if
      end if
   end function diis_on_host

   subroutine diis_setup(opts, state, work, no, nv)
      !! The whole DIIS history of the first rank (or of a one-rank run). The history keeps half of t2 exactly when the
      !! amplitudes have the pair symmetry the ladder was told about; it goes to the host when it does not fit in
      !! DIIS_FREE_FRACTION of the free device memory, or when asked. A refusal is in `state%result`.
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      integer, intent(in) :: no, nv

      logical :: diis_host

      diis_host = diis_on_host(opts, rccsd_diis_history_bytes(no, nv, opts%diis_size, work%upd%tau_symmetric))
      call work%diis%init(no, nv, opts%diis_size, packed=work%upd%tau_symmetric, host=diis_host)
      if (work%diis%status%has_error()) call refuse(state%result, work%diis%status%get_message())
   end subroutine diis_setup

   function slab_intended(opts, tau_symmetric) result(want)
      !! THE SLAB ROUTE (module header, RANKS, step 5) is intended: several ranks, the packed history (the amplitudes have the
      !! pair symmetry) and a history of two entries or more, which is the distributed history. The one predicate the run uses,
      !! evaluated by the first rank from its own options and start before any rank allocates, and agreed over the ranks
      !! (`run_over_ranks`); no rank evaluates it for itself. When it holds there is no whole form: a rank that cannot hold its
      !! slab form refuses the run (agreed), it is not given another form
      type(trc_rccsd_options_t), intent(in) :: opts
      logical, intent(in) :: tau_symmetric
      logical :: want

      want = is_multi(opts) .and. tau_symmetric .and. opts%diis_size >= 2
   end function slab_intended

   subroutine slab_cap_on(opts, intended)
      !! The free device memory the slab route's setups see (test hook `slab_free_cap`), for the allocations of the update
      !! that follow, until `slab_cap_off`
      type(trc_rccsd_options_t), intent(in) :: opts
      logical, intent(in) :: intended

      if (intended .and. opts%slab_free_cap > 0) call device_memory_set_cap(opts%slab_free_cap)
   end subroutine slab_cap_on

   subroutine slab_cap_off(opts)
      type(trc_rccsd_options_t), intent(in) :: opts

      if (opts%slab_free_cap > 0) call device_memory_set_cap(opts%device_free_cap)
   end subroutine slab_cap_off

   subroutine dd_setup(opts, state, work, dsize, dstart, why, failed)
      !! On every rank, when the slab route is intended: the exchanges and buffers of the distributed history, then this
      !! rank's segment of it, with the first rank's history length `dsize` and first iteration `dstart`. `failed` (this rank
      !! could not, `why` says so) is agreed by the caller, which then ends the run with that refusal on every rank. The
      !! staging segments count in the choice of device or host for the history.
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      integer, intent(in) :: dsize, dstart
      character(len=*), intent(out) :: why
      logical, intent(out) :: failed

      logical :: ok, diis_host
      integer(int64) :: need
      integer :: no, nv

      failed = .false.
      why = ""
      no = state%ints%no
      nv = state%ints%nv
      if (opts%dd_free_cap > 0) call device_memory_set_cap(opts%dd_free_cap)
      call work%dd%init(opts%comm, no, nv, dstart, ok)
      if (.not. ok) then
         failed = .true.
         why = "rank "//to_string(opts%comm%rank())//": "//work%dd%status%get_message()
      else
         ! the history, and the two staged segments that are on the device either way
         need = rccsd_diis_history_bytes(no, nv, dsize, .true., work%dd%seg_len) + 16_int64*work%dd%seg_len
         diis_host = diis_on_host(opts, need)
         call work%diis%init(no, nv, dsize, packed=.true., host=diis_host, seg_len=work%dd%seg_len)
         if (work%diis%status%has_error()) then
            failed = .true.
            why = "rank "//to_string(opts%comm%rank())//": "//work%diis%status%get_message()
         end if
      end if
      if (opts%dd_free_cap > 0) call device_memory_set_cap(opts%device_free_cap)
   end subroutine dd_setup

   subroutine slab_setup(opts, state, work, why, failed)
      !! On every rank, after the distributed history is set up and agreed: the slab form of the new t2 (trc_rccsd_slab,
      !! trc_rccsd_update `slab_enable`). Its own agreement, apart from the history's: a rank that cannot allocate its slab
      !! arrays (the update checked its ledger before allocating anything, so this is an allocation that failed) ends the run
      !! with that refusal on every rank. Under the run's own free memory: `dd_free_cap` is the history's test hook,
      !! `slab_free_cap` this one's.
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      character(len=*), intent(out) :: why
      logical, intent(out) :: failed

      logical :: ok

      failed = .false.
      why = ""
      call slab_cap_on(opts, .true.)
      if (opts%slab_enable_free_cap > 0) call device_memory_set_cap(opts%slab_enable_free_cap)
      call work%upd%slab_enable(state%ints, ok)
      if (.not. ok) then
         failed = .true.
         why = "rank "//to_string(opts%comm%rank())//": "//work%upd%status%get_message()
      else
         ! the rank's own columns of t2 (trc_rccsd_inter, `own_init`; an item of the ledger)
         call state%amps%own_init(work%upd%slab%ncol, ok)
         if (.not. ok) then
            failed = .true.
            why = "rank "//to_string(opts%comm%rank())//": "//state%amps%status%get_message()
         end if
      end if
      call slab_cap_off(opts)
      if (opts%slab_enable_free_cap > 0) call device_memory_set_cap(opts%device_free_cap)
   end subroutine slab_setup

   function is_multi(opts) result(multi)
      !! The run is collective: a communicator of more than one rank
      type(trc_rccsd_options_t), intent(in) :: opts
      logical :: multi

      multi = .false.
      if (opts%has_comm) multi = opts%comm%size() > 1
   end function is_multi

   subroutine ladder_for_ranks(ladder, res)
      !! The ladder options of a run over several ranks (called before the integrals are built, and again by the setups as a
      !! backstop, where it changes nothing): only the half form can be cut by its virtual index d, so
      !! the automatic choice becomes the half form (the assembled and direct forms are what AUTO picks only when the
      !! counts favour them: the direct one for v > about 2 o^2, and the assembled one where one d of the half form
      !! does not fit its budget, which `plan_batch` never refuses) and an explicit assembled or direct one is
      !! refused, with the reason, rather than run on the first rank alone with the others idle
      type(trc_rccsd_ladder_options_t), intent(inout) :: ladder
      type(trc_rccsd_result_t), intent(inout) :: res

      if (ladder%form == RCCSD_LADDER_AUTO) ladder%form = RCCSD_LADDER_HALF
      if (ladder%form /= RCCSD_LADDER_HALF) then
         call refuse(res, "the ladder of a run over several ranks is cut by its virtual index and needs the half form; "// &
                     "use --cc-ladder auto (the half form), or one rank")
      end if
   end subroutine ladder_for_ranks

   subroutine share_set(opts, state, work)
      !! This rank's d range of the ladder (trc_rccsd_share) into the update; a refusal is in `state%result`
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work

      integer, allocatable :: lo(:), hi(:)

      allocate (lo(opts%comm%size()), hi(opts%comm%size()))
      call rccsd_share_ranges(state%ints%no, state%ints%nv, state%ints%naux, opts%comm%size(), lo, hi)
      call work%upd%set_share(opts%comm, opts%comm%rank() == 0, lo, hi)
      if (work%upd%status%has_error()) call refuse(state%result, work%upd%status%get_message())
   end subroutine share_set

   subroutine share_set_rows(opts, state, work)
      !! The d ranges of the slab form (trc_rccsd_share with `rows`), after `slab_commit`, on every rank: `share_set` cut
      !! them before the slab form was known to run, with the first rank doing the whole of W and the rings
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work

      integer, allocatable :: lo(:), hi(:)

      allocate (lo(opts%comm%size()), hi(opts%comm%size()))
      call rccsd_share_ranges(state%ints%no, state%ints%nv, state%ints%naux, opts%comm%size(), lo, hi, rows=.true.)
      call work%upd%set_ranges(lo, hi)
      if (work%upd%status%has_error()) then
         call refuse(state%result, work%upd%status%get_message())
         return
      end if
      state%slab_share = .true.
   end subroutine share_set_rows

   subroutine route_decide(opts, state, use_start, route)
      !! COLLECTIVE, every rank, before the integrals are built: the first rank decides, from its options and its start,
      !! whether the SLAB ROUTE is intended (`slab_intended`) and tells every rank (`route`: slab route, tau's pair symmetry,
      !! the first rank's `use_start`; the same on every rank). `state%slab_route` follows. One collective call, in a statement
      !! of its own
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      logical, intent(in) :: use_start
      integer, intent(out) :: route(3)

      logical :: sym

      route = 0
      if (opts%comm%rank() == 0) then
         sym = lead_start_symmetric(state, use_start)
         route = [merge(1, 0, slab_intended(opts, sym)), merge(1, 0, sym), merge(1, 0, use_start)]
      end if
      route = rccsd_mpi_control_words(opts%comm, route)
      state%slab_route = route(1) == 1
   end subroutine route_decide

   subroutine own_columns(b, opts, bopts, res)
      !! The rank's own virtuals as the columns the integral build keeps of ovov and oovv (the layout the update will use:
      !! no, nv and the number of ranks fix it); a layout that cannot be made is a refusal
      type(trc_basis_t), intent(in) :: b
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_ints_options_t), intent(inout) :: bopts
      type(trc_rccsd_result_t), intent(inout) :: res

      type(trc_rccsd_layout_t) :: lay
      logical :: ok

      call lay%init(opts%nocc - opts%nfrozen, merge(b%nao_sph, b%nao, b%spherical) - opts%nocc, opts%comm%size(), ok)
      if (.not. ok) then
         call refuse(res, "the virtuals cannot be laid out over the ranks (o "//to_string(opts%nocc - opts%nfrozen)//")")
         return
      end if
      bopts%own_cols = .true.
      bopts%own = lay%dslab(opts%comm%rank())
   end subroutine own_columns

   subroutine run_over_ranks(opts, la, state, work, use_start, route)
      !! The stages and iterations over the ranks of `opts%comm` (module header, RANKS). Every rank calls it. FIRST the first
      !! rank decides, from its options and its start, whether the SLAB ROUTE is intended (`slab_intended`) and tells every rank,
      !! before any rank allocates anything that depends on it; then each rank sets up its part; ONE agreement makes a refusal
      !! of any rank the refusal of all (before any rank enters a loop that waits for another); then every rank runs the same
      !! loop, rank 0 with the whole update and the others with their share of the ladder.
      !! SLAB ROUTE. When it is intended every rank has made the update without the arrays only the whole form needs, and
      !! there is no whole form to go back to: a rank that cannot set up the distributed history (`dd_setup`) or its slab arrays
      !! (`slab_setup`) ends the run with a refusal, the same on every rank, that names the bytes needed and free on the
      !! lowest-numbered refusing rank. The text of the ledger's refusal (`init`) says which items dominate and what helps.
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      logical, intent(in) :: use_start
      integer, intent(in) :: route(3)   !! what `route_decide` agreed

      logical :: go, lead, dd_failed, slab_failed, anyone, intended, start_here, start_ok, gather
      integer :: words(WORDS_LEN)
      real(dp) :: e_start
      character(len=RCCSD_MPI_TEXT_LEN) :: text, slab_text
      character(len=RCCSD_MPI_TEXT_LEN) :: slab_why
      integer(int64) :: tile_cap
      type(trc_rccsd_ladder_options_t) :: ladder
      type(trc_rccsd_result_t) :: scratch

      lead = opts%comm%rank() == 0
      go = .false.
      start_ok = .true.
      ! the first rank's decision (`route_decide`, before the integrals were built): whether the slab route is intended and
      ! tau's pair symmetry, which it is made of
      intended = route(1) == 1
      work%upd%tau_symmetric = route(2) == 1
      ! on the slab route the first rank's choice of a given start is the run's: every rank takes its own columns from the
      ! whole host array it holds, or the run is refused (agreed below)
      start_here = use_start
      if (intended) start_here = route(3) == 1
      ! the cap on the owned ladder's tile arrays: one collective call that EVERY rank reaches here, before any setup that
      ! can refuse and skip it (a start of the wrong sizes, an amplitude array that does not fit)
      tile_cap = 0
      if (intended) then
         ladder = opts%ladder
         call ladder_for_ranks(ladder, scratch)
         call slab_cap_on(opts, .true.)
         tile_cap = rccsd_update_tile_cap(state%ints, ladder, opts%comm%rank(), opts%comm%size(), opts%comm)
         call slab_cap_off(opts)
      end if
      if (lead) then
         call stages_setup(opts, la, state, work, use_start, go, intended, tile_cap)
      else
         call follower_setup(opts, state, work, start_here, intended, tile_cap)
      end if
      call agree_refusal(opts%comm, state%result)
      if (state%result%refused) return
      ! what the loop of every rank takes from the first rank and not from its own options or state: whether the DIIS
      ! history is distributed, its length and first iteration (a rank's own options would give different counts to the
      ! allreduce of the inner products), whether tau has the pair symmetry (the ladder's path), whether any iteration is
      ! to run, and the iteration limit. One collective call, in a statement of its own
      words = 0
      if (lead) words = [merge(1, 0, intended), opts%diis_size, opts%diis_start, &
                         merge(1, 0, work%upd%tau_symmetric), merge(1, 0, go), opts%max_iterations]
      words = rccsd_mpi_control_words(opts%comm, words)
      slab_why = "the slab form needs the pair-symmetric tau and a DIIS history of two or more"
      work%upd%tau_symmetric = words(4) == 1
      work%upd%inject_at = opts%refuse_iteration
      if (words(1) == 1) then
         call dd_setup(opts, state, work, words(2), words(3), text, dd_failed)
         ! a rank that could not (memory) ends the run, agreed
         anyone = rccsd_mpi_agree_text(opts%comm, text, dd_failed)
         if (anyone) then
            call refuse(state%result, "the slab form of the update could not be set up: the distributed DIIS history: "// &
                        trim(text))
            return
         end if
         ! the slab form of the new t2, its own agreement
         call slab_setup(opts, state, work, slab_text, slab_failed)
         anyone = rccsd_mpi_agree_text(opts%comm, slab_text, slab_failed)
         if (anyone) then
            call refuse(state%result, "the slab form of the update could not be set up: "//trim(slab_text))
            return
         end if
         call work%upd%slab_commit()
         ! the slab form is on: every rank does its own rows of W and the rings, and the first rank's ladder range is cut for
         ! that (trc_rccsd_share, `rows`). The same table on every rank, from sizes every rank holds; no collective call
         if (work%upd%slab_t2) call share_set_rows(opts, state, work)
         ! the start of the iterations, formed per slab on every rank and its energy summed over them (the same on every rank)
         if (work%upd%slab_t2 .and. .not. state%result%refused) call slab_start(opts, la, state, work, start_here, start_ok)
      end if
      ! (vv|P) on or off the device for the iterations, from the outcome of the setups above (the same on every rank)
      call vv_settle(opts, state, work%upd%slab_t2, trim(slab_why))
      call agree_refusal(opts%comm, state%result)
      if (state%result%refused) return
      e_start = state%result%e_ccsd
      if (words(5) == 1 .and. start_ok) call run_iterations(opts, la, state, work, e_start, words(6))
      state%result%whole_held = whole_held(state, work)
      ! the converged slabs to the whole host t2 of every rank, which the (T), the properties and the C API read
      if (work%upd%slab_t2) then
         call gather_decide(opts, state, gather)
         if (gather) then
            call gather_result(opts, state, work)
            call agree_refusal(opts%comm, state%result)
            if (state%result%refused) return
         else
            call keep_slabs(state, work)
         end if
      end if
      if (lead) call stages_finish(state, work)
   end subroutine run_over_ranks

   subroutine slab_start(opts, la, state, work, start_here, ok)
      !! COLLECTIVE, every rank, after the slab form is committed: the iterates of iteration 1 on the slab route. Each rank
      !! forms its OWN columns of t2: from the whole host array of the caller (`start_here`; then the whole device t2 is
      !! given back) or the MP2 amplitudes of its columns of (ia|jb) (`rccsd_inter_mp2_own`). No amplitudes travel. The energy
      !! of the start is the partial sums of the ranks added over them (`energy_over_ranks`: the same bits on every rank), so
      !! `ok` (the energy is finite) is the same on every rank; when it is not, the result says so (the first rank's is the
      !! one shared).
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      logical, intent(in) :: start_here
      logical, intent(out) :: ok

      real(dp) :: es, ed, e_start

      if (start_here) then
         call state%amps%own_from_host(work%upd%slab)
         call state%amps%unmap_t2()
      else
         call rccsd_inter_mp2_own(state%ints, state%amps, work%upd%slab)
      end if
      call energy_over_ranks(opts%comm, la, state, work, es, ed)
      call mp2_over_ranks(opts%comm, state)
      e_start = es + ed
      ok = is_finite(e_start)
      if (ok) then
         state%result%e_singles = es
         state%result%e_doubles = ed
         state%result%e_ccsd = e_start
      else
         state%result%e_singles = 0.0_dp
         state%result%e_doubles = 0.0_dp
         state%result%finite = .false.
         state%result%message = "trc_rccsd: the starting amplitudes give a NaN or infinite energy; no finite energy was "// &
                                "obtained, stopped, not converged"
         if (opts%comm%rank() == 0) call global_logger%warning(trim(state%result%message))
      end if
   end subroutine slab_start

   pure subroutine rccsd_driver_apply_cap(ladder, cap)
      !! The cap the ranks agreed on (`rccsd_update_tile_cap`) into the ladder options, only where there is one: 0 (a host
      !! build, or a tile or budget the caller chose) leaves the `tile_cap_bytes` the caller set
      type(trc_rccsd_ladder_options_t), intent(inout) :: ladder
      integer(int64), intent(in) :: cap

      if (cap > 0) ladder%tile_cap_bytes = cap
   end subroutine rccsd_driver_apply_cap

   pure function rccsd_driver_gather_verdict(no, nv, nranks_node, avail) result(code)
      !! Whether the converged slabs are worth gathering onto every rank's host: 0 yes, 1 no because the whole arrays cannot be
      !! used (o^2 v^2 above 2^31-1 elements, the default-integer kernel index `form_whole_ovov` refuses at, so the whole t2 and
      !! (ia|jb) the gather would make serve nothing), 2 no because the host memory of the node does not hold `nranks_node` ranks'
      !! copies of the three whole arrays (t2, (ia|jb) formed from b_ov, (ij|ka)) within GATHER_HOST_FRACTION of what it has
      !! available (`avail`, bytes, negative: unknown, which does not refuse). A function of numbers every rank can agree on
      integer, intent(in) :: no, nv, nranks_node
      integer(int64), intent(in) :: avail
      integer :: code

      real(dp) :: need

      code = 0
      if (int(no, int64)*no*nv*nv > int(huge(0_int32), int64)) then
         code = 1
         return
      end if
      need = 8.0_dp*(2.0_dp*real(no, dp)**2*real(nv, dp)**2 + real(no, dp)**3*real(nv, dp))
      if (avail >= 0) then
         if (real(nranks_node, dp)*need > GATHER_HOST_FRACTION*real(avail, dp)) code = 2
      end if
   end function rccsd_driver_gather_verdict

   subroutine gather_decide(opts, state, gather)
      !! COLLECTIVE, every rank, after the iterations of the slab route and before anything is allocated for the result: whether
      !! the converged t2 is gathered onto every rank's host (`gather_result`) and the whole (ia|jb) and (ij|ka) formed after the
      !! solve. Each rank's verdict (`rccsd_driver_gather_verdict`, from the node's available host memory and the number of ranks on
      !! it) is agreed by taking the worst, so every rank takes the same branch. The test hook `gather_off` and
      !! TERCO_RCCSD_GATHER=off (never `on`: it cannot force a gather the verdict refused) are the same refusal.
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      logical, intent(out) :: gather

      integer(int64) :: avail
      integer :: nsize
      integer(int32) :: worst(1)
      integer :: env_mode
      character(len=120) :: why
      character(len=MESSAGE_LEN) :: text

      call rccsd_vvstore_node_memory(opts%comm, avail, nsize)
      worst(1) = -int(rccsd_driver_gather_verdict(state%ints%no, state%ints%nv, nsize, avail), int32)
      if (opts%gather_off) worst(1) = min(worst(1), -3_int32)
      ! TERCO_RCCSD_GATHER=off is the same refusal, as a switch for the CLI and the C API; on and auto keep the verdict. A rank
      ! whose environment differs cannot split the ranks: the worst over them is everyone's
      call rccsd_stream_gather_from_env(env_mode, text)
      if (env_mode < 0) worst(1) = min(worst(1), -4_int32)
      call rccsd_mpi_min_ints(opts%comm, worst)
      worst(1) = -worst(1)
      gather = worst(1) == 0
      if (gather) return
      state%result%slabs_only = .true.
      select case (worst(1))
      case (1)
         why = "the whole o^2 v^2 arrays are above 2^31-1 elements, so the whole t2 and (ia|jb) could not be used"
      case (2)
         why = "the host memory of a node does not hold the whole t2, (ia|jb) and (ij|ka) of every rank on it"
      case (4)
         why = RCCSD_GATHER_ENV//"=off"
      case default
         why = "the gather was switched off"
      end select
      if (opts%comm%rank() == 0) then
         call global_logger%info("  rccsd: the converged t2 is not gathered onto the ranks ("//trim(why)//"); the amplitudes "// &
                                 "stay as the ranks' slabs (t2own); only the vblock (T) (--cc-triples vblock) reads them, "// &
                                 "through the node's amplitude store")
      end if
   end subroutine gather_decide

   subroutine keep_slabs(state, work)
      !! The slab route's converged t2 as it stays when it is not gathered: the host copy of each rank's columns `t2own` is
      !! refreshed from the device (the iterations wrote the device), and nothing whole is allocated. A whole t2 the caller
      !! supplied as a start (`use_start`; `slab_start` took the rank's columns from it and unmapped it) is the START, not the
      !! result: it is freed here, so no whole array that looks like one survives. Not collective
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(in) :: work

      if (allocated(state%amps%t2own) .and. work%upd%slab%ncol > 0) then
         !$acc update self(state%amps%t2own)
      end if
      if (allocated(state%amps%t2)) then
         call state%amps%unmap_t2()
         deallocate (state%amps%t2)
      end if
   end subroutine keep_slabs

   subroutine gather_result(opts, state, work)
      !! COLLECTIVE, every rank, after the iterations of the slab route: the converged slabs into the whole HOST t2 of every
      !! rank (trc_rccsd_update, `gather_t2`), the seconds and the bytes of it logged by the first rank. A host allocation that
      !! failed is a refusal of the rank (agreed by the caller). The slab arrays go with it: `t2own` is freed, the device copy
      !! of the whole t2 is made by `trc_rccsd_solve` once the update's arrays are given back (`map_t2`).
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work

      type(timer_type) :: tg
      logical :: ok
      integer(int64) :: bytes

      call tg%start()
      call work%upd%gather_t2(state%amps, ok)
      if (.not. ok) then
         call refuse(state%result, "trc_rccsd: the whole t2 could not be allocated on the host of rank "// &
                     to_string(opts%comm%rank())//" to gather the converged slabs ("// &
                     to_string(8.0_dp*real(state%ints%no, dp)**2*real(state%ints%nv, dp)**2/1.0e9_dp, "f0.1")//" GB)")
         return
      end if
      call state%amps%own_free()
      bytes = 8_int64*int(state%ints%no, int64)*state%ints%no*state%ints%nv*(state%ints%nv - work%upd%slab%ncol)
      if (opts%comm%rank() == 0 .and. opts%verbose) then
         call global_logger%performance("  rccsd: the converged t2 gathered on every rank in "// &
                                        to_string(tg%get_elapsed_time(), "f0.2")//" s, "// &
                                        to_string(real(bytes, dp)/1.0e9_dp, "f0.2")//" GB received per rank")
      end if
   end subroutine gather_result

   function lead_start_symmetric(state, use_start) result(sym)
      !! The first rank's tau pair symmetry before its setup: the MP2 start has it, a caller's start is looked at
      !! (`stages_setup` does the same again, with the refusals of a start that is not sized)
      type(trc_rccsd_state_t), intent(in) :: state
      logical, intent(in) :: use_start
      logical :: sym

      sym = .true.
      if (.not. use_start) return
      if (.not. allocated(state%amps%t1) .or. .not. allocated(state%amps%t2)) return
      if (state%amps%no < 1 .or. state%amps%nv < 1) return
      sym = start_is_pair_symmetric(state%amps%t1, state%amps%t2, state%amps%no, state%amps%nv)
   end function lead_start_symmetric

   subroutine follower_setup(opts, state, work, use_start, intended, tile_cap)
      !! A rank other than the first before the iterations: its part of the update (tau and the ladder, not W), its
      !! share, and device-mapped amplitudes for the broadcast to fill. `intended`: the slab route, as the first rank decided
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      logical, intent(in) :: use_start
      logical, intent(in) :: intended
      integer(int64), intent(in) :: tile_cap   !! what `rccsd_update_tile_cap` agreed (0: none)

      type(trc_rccsd_ladder_options_t) :: ladder

      ladder = opts%ladder
      call ladder_for_ranks(ladder, state%result)
      if (state%result%refused) return
      call rccsd_driver_apply_cap(ladder, tile_cap)
      ladder%quiet = .true.
      call slab_cap_on(opts, intended)
      call work%upd%init(state%ints, ladder, follower=.true., comm=opts%comm, slab_route=intended)
      if (work%upd%status%has_error()) then
         call slab_cap_off(opts)
         call refuse(state%result, work%upd%status%get_message())
         return
      end if
      call share_set(opts, state, work)
      call slab_cap_off(opts)
      if (state%result%refused) return
      call follower_amps(state, use_start, intended)
   end subroutine follower_setup

   pure function is_finite(x) result(finite)
      !! False for a NaN and for an infinity: a NaN fails every comparison, so it is not <= huge
      real(dp), intent(in) :: x
      logical :: finite

      finite = abs(x) <= huge(1.0_dp)
   end function is_finite

   subroutine run_iterations(opts, la, state, work, e_start, max_iterations)
      !! The loop of the module header, filling `state%result`; `state%amps` is the iterate on entry and on exit. Over
      !! ranks EVERY rank runs it, in the same order of collective calls (module header, RANKS): the first rank computes
      !! the energy and the decisions, sends one packet of numbers per iteration, and every rank takes the stop and the
      !! convergence from that packet, never from a value of its own; `max_iterations` is the first rank's.
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      real(dp), intent(in) :: e_start
      integer, intent(in) :: max_iterations

      type(timer_type) :: tc, iteration_clock
      real(dp) :: e_old, e_new, es, ed
      real(dp) :: packet(NPACKET)
      integer :: it, restarts_seen, code
      logical :: extrapolated, converged, multi, lead, part_energy

      multi = work%upd%distributed
      lead = .true.
      if (multi) lead = work%upd%lead
      ! the energy by partial sums (every rank, one allreduce) whenever every rank holds the new amplitudes at the end of
      ! the iteration: with the distributed DIIS. Otherwise the first rank alone computes it, from the whole integrals
      part_energy = multi .and. work%dd%active
      e_old = e_start
      restarts_seen = 0
      converged = .false.
      if (opts%verbose) call global_logger%info("  iter        E_corr(CCSD)            dE   max|step|    ||step||_2  diis     time")
      do it = 1, max_iterations
         state%result%iterations = it
         call iteration_clock%start()
         es = 0.0_dp
         ed = 0.0_dp
         ! over ranks: the amplitudes to the followers (a statement of its own, on every rank)
         ! (the slab route has none: every rank formed its start and the DIIS gives it its own columns)
         if (multi .and. .not. work%upd%slab_t2) call rccsd_dist_amps(opts%comm, lead, it, work%upd, state%amps, la, &
                                                                       state%steps, work%dd)
         if (lead) then
            call work%upd%step(state%ints, state%amps, work%newamps, la, state%steps)
         else
            call work%upd%follow(state%ints, state%amps, la, state%steps)
         end if
         ! a refusal on any rank was agreed inside the update: the status is the same on every rank
         if (work%upd%status%has_error()) then
            state%result%message = "trc_rccsd: the amplitude update refused: "//work%upd%status%get_message()
            exit
         end if
         if (opts%verbose .and. work%upd%slab_t2) call log_ring(opts%comm%rank(), it, work%upd)
         call state%steps%step_on(la, RCCSD_ST_DIIS, tc)
         extrapolated = .false.
         code = STOP_NONE
         if (work%dd%active) then
            call diis_distributed(opts, la, state, work, it, lead, extrapolated, code)
         else if (lead) then
            call diis_whole(opts, la, state, work, it, extrapolated, code)
         end if
         call step_off_diis(la, work, state, tc)
         packet = 0.0_dp
         ! the energy of the new amplitudes over the ranks, a collective call every rank takes: `code` is the same on every
         ! rank with the distributed DIIS (it comes from the allreduced inner products)
         if (part_energy .and. code == STOP_NONE) call energy_over_ranks(opts%comm, la, state, work, es, ed)
         if (lead) then
            packet(4) = work%diis%step_max
            packet(5) = work%diis%step_norm2
            if (code == STOP_NONE) then
               if (work%diis%restarts > restarts_seen) then
                  restarts_seen = work%diis%restarts
                  call global_logger%warning("trc_rccsd: iteration "//to_string(it)//": "//work%diis%status%get_message())
               end if
               if (.not. part_energy) then
                  call state%steps%step_on(la, RCCSD_ST_ENERGY, tc)
                  if (multi) then
                     ! the scratch of a rank in a run over ranks holds a slab of d: the whole energy from the integrals
                     call rccsd_inter_energy_ovov(state%ints, state%amps, work%upd%scr, es, ed)
                  else
                     call rccsd_inter_energy(state%amps, work%upd%scr, es, ed)
                  end if
                  call state%steps%step_off(la, RCCSD_ST_ENERGY, tc)
               end if
               e_new = es + ed
               packet(1:3) = [es, ed, e_new - e_old]
               if (.not. (is_finite(e_new) .and. is_finite(packet(3)))) code = STOP_ENERGY
               ! both criteria; a NaN was excluded above and cannot satisfy either
               if (code == STOP_NONE) then
                  if (abs(packet(3)) < opts%conv_energy .and. packet(4) < opts%conv_amplitude) packet(7) = 1.0_dp
               end if
            end if
            packet(6) = real(code, dp)
         end if
         ! the first rank's numbers to every rank, a statement of its own; the ranks that wait here are the ones the first
         ! rank's energy keeps waiting (step RCCSD_ST_WAIT)
         if (multi) then
            call rccsd_steps_open(state%steps, la, RCCSD_ST_WAIT, tc)
            call rccsd_mpi_bcast_values(opts%comm, packet)
            call rccsd_steps_close(state%steps, la, RCCSD_ST_WAIT, tc)
         end if
         ! from here on every rank decides from the packet alone
         code = nint(packet(6))
         state%result%step_max = packet(4)
         state%result%step_norm2 = packet(5)
         if (code == STOP_STEP) then
            state%result%finite = .false.
            state%result%message = "trc_rccsd: the amplitude step is NaN or infinite at iteration "//to_string(it)// &
                                   "; stopped, not converged"
            exit
         end if
         if (code == STOP_DIIS) then
            state%result%finite = .false.
            state%result%message = "trc_rccsd: the distributed DIIS refused at iteration "//to_string(it)//": "// &
                                   work%dd%status%get_message()
            exit
         end if
         if (part_energy) then
            ! every rank holds its own energy, the same bits on all of them: the first rank's is in the packet to show it
            ! (only for a finite energy: a NaN compares unequal to itself, and is the stop code's business below)
            if (code == STOP_NONE .and. (es /= packet(1) .or. ed /= packet(2))) then
               call global_logger%warning("trc_rccsd: iteration "//to_string(it)//": this rank's energy differs from the first "// &
                                          "rank's")
            end if
         else
            es = packet(1)
            ed = packet(2)
         end if
         e_new = es + ed
         state%result%de = packet(3)
         if (code == STOP_ENERGY) then
            state%result%finite = .false.
            state%result%message = "trc_rccsd: the energy is NaN or infinite at iteration "//to_string(it)// &
                                   "; stopped, not converged"
            exit
         end if
         state%result%e_singles = es
         state%result%e_doubles = ed
         state%result%e_ccsd = e_new
         call la%sync()
         if (opts%verbose) call log_iteration(it, state%result, extrapolated, work%diis%nstored, iteration_clock)
         converged = packet(7) > 0.5_dp
         if (converged) exit
         e_old = e_new
      end do
      state%result%converged = converged
      if (converged) then
         state%result%message = "trc_rccsd: converged in "//to_string(state%result%iterations)//" iterations"
      else if (state%result%finite .and. len_trim(state%result%message) == 0) then
         state%result%message = "trc_rccsd: not converged in "//to_string(state%result%iterations)// &
                                " iterations (dE, max step, ||step||_2: "//to_string(state%result%de, "es10.2")//" "// &
                                to_string(state%result%step_max, "es10.2")//" "//to_string(state%result%step_norm2, "es10.2")//")"
      end if
      if (.not. converged .and. lead) call global_logger%warning(trim(state%result%message))
   end subroutine run_iterations

   subroutine log_ring(rank, it, upd)
      !! One line per rank and iteration: the seconds this rank spent in the shifts of the ring pass (apart from compute), the
      !! bytes it sent and the rate
      integer, intent(in) :: rank, it
      type(trc_rccsd_update_t), intent(in) :: upd

      real(dp) :: gb

      gb = real(upd%ring_bytes, dp)/1.0e9_dp
      call global_logger%performance("  rccsd ring pass, rank "//to_string(rank)//", iteration "//to_string(it)//": "// &
                                     to_string(upd%ring_seconds, "f0.3")//" s in shifts, "//to_string(gb, "f0.3")//" GB sent, "// &
                                     to_string(gb/max(upd%ring_seconds, 1.0e-12_dp), "f0.2")//" GB/s")
   end subroutine log_ring

   subroutine mp2_over_ranks(comm, state)
      !! Collective, every rank: E_MP2 on the slab route, where no rank holds the whole (ia|jb). Each rank's share per own
      !! virtual b (`ints%mp2_partial`, zero elsewhere) is allreduced and added in ascending b: disjoint partials, so the
      !! same bits on every rank and for every rank count. The start's own energy is not E_MP2 under `use_start`
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state

      real(dp), allocatable :: part(:)
      integer :: b

      allocate (part(state%ints%nv))
      call state%ints%mp2_partial(part)
      call rccsd_mpi_sum(comm, part)
      state%result%e_mp2 = 0.0_dp
      do b = 1, state%ints%nv
         state%result%e_mp2 = state%result%e_mp2 + part(b)
      end do
   end subroutine mp2_over_ranks

   subroutine energy_over_ranks(comm, la, state, work, es, ed)
      !! Collective, every rank in the same place of the iteration: the energy of the amplitudes every rank holds, from the
      !! partials per (j,b) of its own virtuals b (trc_rccsd_inter, `rccsd_inter_energy_part`), allreduced into the whole ov
      !! array (the other ranks' entries are zeros, so the sum is exact) and added in ascending order on every rank:
      !! the same bits on every rank, and for any rank count up to the amplitudes. One allreduce of 2 o v doubles.
      type(comm_t), intent(in) :: comm
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      real(dp), intent(out) :: es, ed

      type(timer_type) :: tc
      integer :: nov

      nov = state%ints%no*state%ints%nv
      call state%steps%step_on(la, RCCSD_ST_ENERGY, tc)
      work%upd%red(1:2*nov) = 0.0_dp
      call rccsd_inter_energy_part(state%amps, work%upd%scr)
      if (.not. work%upd%scr%status%has_error()) then
         work%upd%red(1:nov) = work%upd%scr%part_s
         work%upd%red(nov + 1:2*nov) = work%upd%scr%part_d
      end if
      call state%steps%step_off(la, RCCSD_ST_ENERGY, tc)
      call rccsd_steps_open(state%steps, la, RCCSD_ST_REDUCE, tc)
      call rccsd_mpi_sum(comm, work%upd%red(1:2*nov))
      call rccsd_steps_close(state%steps, la, RCCSD_ST_REDUCE, tc)
      call state%steps%add_bytes(RCCSD_ST_REDUCE, 16_int64*nov)
      work%upd%scr%part_s = work%upd%red(1:nov)
      work%upd%scr%part_d = work%upd%red(nov + 1:2*nov)
      call rccsd_inter_energy_sum(work%upd%scr, es, ed)
   end subroutine energy_over_ranks

   subroutine diis_whole(opts, la, state, work, it, extrapolated, code)
      !! The DIIS of one iteration on the first rank (or a one-rank run), with the whole history: the new amplitudes
      !! into `state%amps`. `code` is STOP_STEP for a step that is NaN or infinite, which is not extrapolated.
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      integer, intent(in) :: it
      logical, intent(out) :: extrapolated
      integer, intent(out) :: code

      code = STOP_NONE
      extrapolated = .false.
      call work%diis%push(la, state%amps, work%newamps, it >= opts%diis_start)
      if (.not. work%diis%finite) then
         code = STOP_STEP
         return
      end if
      call work%diis%next(la, work%newamps, state%amps, extrapolated)
   end subroutine diis_whole

   subroutine diis_distributed(opts, la, state, work, it, lead, extrapolated, code)
      !! The DIIS of one iteration with the history distributed (trc_rccsd_ddiis), collective: EVERY rank calls it, and
      !! each makes the same collective calls. The amplitudes are the first rank's (`old` and `new` are read there only);
      !! on return every rank holds the next ones. `code` is the same on every rank: it comes from the allreduced inner
      !! products and from statuses that are functions of arguments the ranks share (trc_rccsd_ddiis, FAILURE).
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      integer, intent(in) :: it
      logical, intent(in) :: lead
      logical, intent(out) :: extrapolated
      integer, intent(out) :: code

      logical :: keep

      code = STOP_NONE
      extrapolated = .false.
      ! the first iteration of the history is the first rank's, carried to every rank at the setup (`dd%diis_start`)
      keep = it >= work%dd%diis_start
      ! the new t2 is a slab on every rank (the distributed history exists on the slab route only): each forms its own
      ! segments, nothing is packed on the first rank and scattered
      if (lead) then
         call rccsd_ddiis_push_slab(work%dd, work%diis, la, state%amps, work%newamps%t1, work%upd%t2s, &
                                    work%upd%lad%h(:, :, :, 1:work%upd%slab%ncol), keep)
      else
         call rccsd_ddiis_push_slab(work%dd, work%diis, la, state%amps, state%amps%t1, work%upd%t2s, &
                                    work%upd%lad%h(:, :, :, 1:work%upd%slab%ncol), keep)
      end if
      if (work%dd%status%has_error()) then
         code = STOP_DIIS
         return
      end if
      if (.not. work%diis%finite) then
         code = STOP_STEP
         return
      end if
      call rccsd_ddiis_next(opts%comm, work%dd, work%diis, la, work%upd%ex, state%amps, &
                            work%upd%lad%h(:, :, :, 1:work%upd%slab%ncol), extrapolated)
      ! the gather's refusal, like the push's, is the same on every rank (a status before any message)
      if (work%dd%status%has_error()) code = STOP_DIIS
   end subroutine diis_distributed

   subroutine step_off_diis(la, work, state, tc)
      !! Closes the DIIS step; the distributed history's communication moves to the transfer row (trc_rccsd_ddiis)
      type(trc_linalg_t), intent(in) :: la
      type(run_work_t), intent(inout) :: work
      type(trc_rccsd_state_t), intent(inout) :: state
      type(timer_type), intent(inout) :: tc

      call state%steps%step_off(la, RCCSD_ST_DIIS, tc)
      if (work%dd%active) call rccsd_ddiis_account(work%dd, state%steps)
   end subroutine step_off_diis

   subroutine log_header(res, opts)
      !! The size of the problem, before the first iteration
      type(trc_rccsd_result_t), intent(in) :: res
      type(trc_rccsd_options_t), intent(in) :: opts

      character(len=200) :: line

      write (line, "(a,i0,a,i0,a,i0,a,i0,a)") "  rccsd: ", res%no, " active occupied (", res%nfrozen, " frozen), ", &
         res%nv, " virtual, ", res%naux, " auxiliary functions"
      call global_logger%info(trim(line))
      write (line, "(a,es8.1,a,es8.1,a,i0,a,i0)") "  rccsd: conv_energy ", opts%conv_energy, " conv_amplitude ", &
         opts%conv_amplitude, " max_iterations ", opts%max_iterations, " diis_size ", opts%diis_size
      call global_logger%info(trim(line))
   end subroutine log_header

   subroutine log_iteration(it, res, extrapolated, nstored, clock)
      !! One line of the iteration table
      integer, intent(in) :: it, nstored
      type(trc_rccsd_result_t), intent(in) :: res
      logical, intent(in) :: extrapolated
      type(timer_type), intent(in) :: clock

      character(len=200) :: line

      write (line, "(i6,f24.12,es14.3,es12.3,es14.3,i6,a,f9.2,a)") it, res%e_ccsd, res%de, res%step_max, res%step_norm2, &
         nstored, merge("*", " ", extrapolated), clock%get_elapsed_time(), " s"
      call global_logger%info(trim(line))
   end subroutine log_iteration

   subroutine log_summary(res, stab, nranks)
      !! The result, then the step table and the mean time of an iteration. Over several ranks the table is rank 0's
      !! (it labels itself "rank 0's share of N": its work and rate are rank 0's own, not the job's, which `log_ranks`
      !! prints); no other rank prints one.
      type(trc_rccsd_result_t), intent(in) :: res
      type(step_table_t), intent(in) :: stab
      integer, intent(in) :: nranks

      character(len=200) :: line
      real(dp) :: seconds

      if (res%refused) return
      write (line, "(a,f20.12,a,f20.12)") "  rccsd: E_MP2 ", res%e_mp2, "   E_CCSD(corr) ", res%e_ccsd
      call global_logger%info(trim(line))
      write (line, "(a,f10.6,a,i0)") "  rccsd: T1 diagnostic ", res%t1_diagnostic, "   DIIS restarts ", res%diis_restarts
      call global_logger%info(trim(line))
      call stab%report(res%seconds(RCCSD_TIME_TOTAL), 0, nranks, rank_share=.true.)
      if (res%iterations > 0) then
         ! the stages of the iteration only: the integrals are built once
         seconds = sum(stab%t(RCCSD_ST_INTER:RCCSD_ST_ENERGY))
         if (stab%n >= RCCSD_ST_REDUCE) seconds = seconds + stab%t(RCCSD_ST_BCAST) + stab%t(RCCSD_ST_WAIT) + stab%t(RCCSD_ST_REDUCE)
         write (line, "(a,f10.3,a,i0,a)") "  rccsd: mean time of an iteration ", seconds/real(res%iterations, dp), " s over ", &
            res%iterations, " iterations"
         call global_logger%performance(trim(line))
      end if
   end subroutine log_summary

   subroutine log_ranks(state)
      !! Over several ranks, one line per rank: its ladder (d range, or in the slab form its own columns b) and its share of
   !! the ladder's flops, the
      !! seconds of its ladder in all, per iteration the seconds it computed, transferred and waited (the rows
      !! tau to energy; `RCCSD_ST_BCAST` and `_REDUCE`; `_WAIT`), and the work it counted with its rate over its
      !! computing seconds. Above `RANK_LINES` ranks those lines go to the verbose log and the least, mean and
      !! greatest of each column over the ranks are printed instead: what a reader wants of 16 lines is the spread.
      !! The ranges are those of trc_rccsd_share, recomputed (with `rows` where the slab
      !! form ran). Then one line for the job: the work of all ranks over the CCSD wall seconds, and the mean per GPU.
      !! Rank 0's work is its whole table; the work of every rank is the tally of its own step table, gathered
      !! (`share_outcome`), so a follower's is exact by construction.
      type(trc_rccsd_state_t), intent(in) :: state

      integer, parameter :: RANK_LINES = 4  !! most ranks whose own lines are printed at the info level
      integer, allocatable :: lo(:), hi(:)
      integer :: r, n, k
      real(dp) :: all_flops, its
      real(dp), allocatable :: col(:, :)
      type(trc_rccsd_job_rate_t) :: job
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      logical :: laid
      character(len=300) :: line
      integer, parameter :: NCOLUMN = 5
      character(len=*), parameter :: COLUMN(NCOLUMN) = [character(len=28) :: "ladder in all (s)", &
                                                  "compute per iteration (s)", "transfer per iteration (s)", &
                                                  "wait per iteration (s)", "rate (TFLOP/s)"]

      if (state%result%refused) return
      n = size(state%rank_seconds, 2)
      its = real(max(state%result%iterations, 1), dp)
      allocate (lo(n), hi(n))
      call rccsd_share_ranges(state%result%no, state%result%nv, state%result%naux, n, lo, hi, &
                              rows=state%slab_share)
      all_flops = rccsd_share_ladder_flops(state%result%no, state%result%nv, state%result%naux, 1, state%result%nv)
      if (state%slab_share) call lay%init(state%result%no, state%result%nv, n, laid)
      do r = 1, n
         if (state%slab_share .and. laid) then
            ! the owned ladder: the rank's own columns b, ncol / v of the whole ladder
            sl = lay%dslab(r - 1)
            write (line, "(a,i0,a,i0,a,i0,a,i0,a,f6.1,a,f8.3,a,3f8.3,a)") "  rccsd: rank ", r - 1, ": ladder of its ", &
               sl%ncol, " columns b ", merge(sl%first1, 0, sl%ncol > 0), "..", merge(sl%first2 + sl%count2 - 1, 0, sl%count2 > 0), &
               " (", 100.0_dp*real(sl%ncol, dp)/real(max(state%result%nv, 1), dp), " % of its flops) ", &
               state%rank_seconds(1, r), " s in all; per iteration compute, transfer, wait:", state%rank_seconds(2:4, r)/its, " s"
         else
            write (line, "(a,i0,a,i0,a,i0,a,f6.1,a,f8.3,a,3f8.3,a)") "  rccsd: rank ", r - 1, ": ladder d = ", lo(r), "..", hi(r), &
               " (", 100.0_dp*rccsd_share_ladder_flops(state%result%no, state%result%nv, state%result%naux, lo(r), hi(r))/ &
               max(all_flops, 1.0_dp), " % of its flops) ", state%rank_seconds(1, r), " s in all; per iteration compute, "// &
               "transfer, wait:", state%rank_seconds(2:4, r)/its, " s"
         end if
         line = trim(line)//"; "//si_string(state%rank_seconds(5, r), "FLOP")//" at "// &
                si_string(rccsd_report_rate(state%rank_seconds(5, r), state%rank_seconds(6, r)), "FLOP/s")
         if (n <= RANK_LINES) then
            call global_logger%info(trim(line))
         else
            call global_logger%verbose(trim(line))
         end if
      end do
      if (n > RANK_LINES) then
         allocate (col(5, n))
         col(1, :) = state%rank_seconds(1, :)
         col(2:4, :) = state%rank_seconds(2:4, :)/its
         do r = 1, n
            col(5, r) = rccsd_report_rate(state%rank_seconds(5, r), state%rank_seconds(6, r))/1.0e12_dp
         end do
         call global_logger%info("  rccsd: over the "//to_string(n)//" ranks                 least       mean   greatest"// &
                                 "   (a line per rank with --logger verbose)")
         do k = 1, 5
            write (line, "(a,a28,3f11.3)") "  rccsd:   ", COLUMN(k), minval(col(k, :)), sum(col(k, :))/real(n, dp), &
               maxval(col(k, :))
            call global_logger%info(trim(line))
         end do
      end if
      job = rccsd_report_job(state%rank_seconds(5, :), state%result%seconds(RCCSD_TIME_TOTAL))
      write (line, "(a,i0,a,f10.3,a)") "  rccsd: all ", n, " ranks: ", job%seconds, " s wall, "
      call global_logger%performance(trim(line)//" "//si_string(job%flops, "FLOP")//" at "//si_string(job%rate, "FLOP/s")// &
                                     ", "//si_string(job%per_rank, "FLOP/s")//" per GPU")
   end subroutine log_ranks

end module trc_rccsd_driver
