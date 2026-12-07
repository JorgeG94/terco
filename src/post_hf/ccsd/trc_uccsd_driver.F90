module trc_uccsd_driver
   !!
   !! The open-shell (UHF reference) RI-CCSD driver: from the fitted integrals of trc_uccsd_ints, the MP2 start,
   !! the amplitude update with DIIS, convergence, and the converged amplitudes kept for the (T) step.
   !!
   !! ALGORITHM, per iteration (trc_rccsd_driver's, on the five spin blocks):
   !!
   !!     (t1', t2') = update(t1, t2)              trc_uccsd_update, from the SAME input amplitudes
   !!     e = t' - t                               the step; its size is measured on the device
   !!     (t1, t2) <- DIIS(history of t', e)       or t' itself while the history is short (trc_uccsd_diis)
   !!     E = E_corr(t1, t2)                       of the amplitudes the NEXT iteration starts from
   !!
   !! The start is t1 = 0, t2 = MP2 (pyscf's UCCSD init_amps; E_MP2 is its energy), or the amplitudes the caller left
   !! in `state%amps` when `state%use_start` is set. DIIS starts pushing at iteration `diis_start` (default 1) with the
   !! history length `diis_size` (default 8; 0 or 1 switches it off).
   !!
   !! CONVERGENCE, as trc_rccsd_driver: CONVERGED when both |E_k - E_{k-1}| < conv_energy (default 1e-8) and
   !! max |t' - t| < conv_amplitude (default 1e-6, the largest element of the step over all five blocks, full). A
   !! step or an energy that is NaN or infinite stops the run as NOT converged with a message; the test is written
   !! so that a NaN can never satisfy it. Hitting `max_iterations` is not converged, with a message.
   !!
   !! THE T1 DIAGNOSTIC is sqrt((||t1a||^2 + ||t1b||^2) / (2 (noa + nob))): for a closed shell (t1a = t1b, noa = nob
   !! = no) it is the restricted one, sqrt(||t1||^2 / (2 no)). pyscf's UCCSD has no get_t1_diagnostic; this is a
   !! choice, stated.
   !!
   !! THE HANDLE. `trc_uccsd_solve` takes integrals the caller built and owns (they are only read, on the device) and
   !! leaves in `state%amps` the last iterate (t1a, t1b, t2aa, t2ab, t2bb on the host and the device; the converged
   !! one when `state%result%converged`), which the (T) step reads. The caller calls `state%release()`. A refused run
   !! leaves `state%amps` empty unless `use_start` supplied them. The update, the DIIS history and the second set of
   !! amplitudes are private to the run and released before it returns, on every path.
   !!
   !! PEAK DEVICE MEMORY of a run, in doubles (o, v per spin: oa = noa, va = nva, ob = nob, vb = nvb; P = naux;
   !! N2 = oa^2 va^2 + ob^2 vb^2 + oa ob va vb, the doubles of one amplitude set), beyond the integrals:
   !!
   !!     2 (oa va + ob vb + N2)                                       the amplitudes and the new ones (full)
   !!   + 4 nbig + 2 max(oa, ob)^4                                     the update's lent buffers (trc_uccsd_update)
   !!       nbig = max((oa va)^2, (ob vb)^2, (oa vb)^2, (ob va)^2, oa ob va vb, oa^3 va, ob^3 vb, oa^2 ob vb, ob^2 oa va)
   !!   + sum over the spins (2 o^2 + 5 o v) P + 2 o P max(o, v)      the dressing (trc_uccsd_dress), roughly
   !!   + 2 vmax nch P + 2 vmax^2 nch^2 + omax^2 nch^2                 the ladder's blocks at chunk nch (trc_uccsd_ladder)
   !!   + (2 size + 1) n_diis                                          the DIIS history (trc_uccsd_diis),
   !!       n_diis = oa va + ob vb + oa(oa-1)/2 va(va-1)/2 + ob(ob-1)/2 vb(vb-1)/2 + oa ob va vb (same spin packed);
   !!       2 n_diis when the history is on the host (`diis_host`, or when (2 size + 1) n_diis passes
   !!       RCCSD_DIIS_FREE_FRACTION of the free device memory at that point, as in trc_rccsd_driver)
   !!   + 2 (oa va + 2 ob vb)                                          the energy's partial sums (trc_uccsd_inter)
   !!
   !! The ladder's chunk, when not asked for, is the largest under its default budget capped at half the free device
   !! memory (trc_uccsd_ladder). Nothing with three or four virtual indices is held (the ladder dresses b_vv a chunk
   !! at a time). Each part is checked with `device_memory_fits` before it is allocated, in this order; too little
   !! memory is a refusal with a message (`result%refused`), never an abort. `device_free_cap` is the test hook (trc_device_memory).
   !!
   !! TIMING. Each stage is a step of `state%steps` (trc_uccsd_update names them), timed on the device; `verbose`
   !! prints one line per iteration, the step table and the mean time of an iteration through global_logger.
   !!
   !! FEWER THAN TWO CORRELATED ELECTRONS (`ints%uncorrelated()`): the run is converged at once, every energy 0,
   !! no iteration and no array, with one log line saying why (the H atom; Li or Na with a frozen core).
   !!
   !! One rank: no MPI call is made.
   !!
   use pic_types, only: dp, int64
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_step_table, only: step_table_t
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_set_cap, device_memory_free_bytes
   use trc_uccsd_ints, only: trc_uccsd_ints_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_uccsd_inter, only: trc_uccsd_amps_t, trc_uccsd_escratch_t, uccsd_inter_energy, uccsd_inter_mp2_guess
   use trc_uccsd_update, only: trc_uccsd_update_t, UCCSD_STEP_NAME, UCCSD_ST_DIIS, UCCSD_ST_ENERGY, UCCSD_ST_DRESS
   use trc_uccsd_diis, only: trc_uccsd_diis_t, uccsd_diis_history_bytes
   use trc_rccsd_diis, only: RCCSD_DIIS_FREE_FRACTION
   implicit none
   private

   integer, parameter :: MESSAGE_LEN = 300  !! length of `trc_uccsd_result_t%message`

   public :: trc_uccsd_options_t, trc_uccsd_result_t, trc_uccsd_state_t, trc_uccsd_solve

   type :: trc_uccsd_options_t
      !! Plain values only; the names are trc_rccsd_options_t's where they mean the same
      real(dp) :: conv_energy = 1.0e-8_dp     !! |dE| below this, and the step below the next, converge the run
      real(dp) :: conv_amplitude = 1.0e-6_dp  !! max |t' - t| below this
      integer :: max_iterations = 100
      integer :: diis_size = 8                !! history length; 0 or 1 is no DIIS
      integer :: diis_start = 1               !! first iteration whose step enters the history
      logical :: diis_host = .false.
      !! force the DIIS history onto the host; else it goes there only when it does not fit in RCCSD_DIIS_FREE_FRACTION
      !! of the free device memory (trc_uccsd_diis, HOST HISTORY)
      integer(int64) :: device_free_cap = 0_int64
      !! TEST HOOK: above 0, the free device memory every size check of the run sees, in bytes (trc_device_memory)
      integer :: ladder_chunk = 0
      !! virtuals per chunk of the ladders (trc_uccsd_ladder); 0 picks the largest that fits `ladder_budget`
      integer(int64) :: ladder_budget = 0_int64
      !! bytes of the ladders' blocks when `ladder_chunk` is 0; 0 the default (2.5 GiB, at most half the free device
      !! memory: trc_uccsd_ladder)
      logical :: verbose = .false.            !! one line per iteration and the timing table
   end type trc_uccsd_options_t

   type :: trc_uccsd_result_t
      !! What a run reports. Energies are correlation energies in Hartree.
      logical :: converged = .false.
      logical :: refused = .false.       !! the run did not start: `message` says why
      logical :: finite = .true.         !! false when a NaN or an infinity stopped the run
      integer :: iterations = 0
      integer :: noa = 0                 !! active occupied alpha orbitals
      integer :: nob = 0                 !! active occupied beta orbitals
      integer :: nva = 0                 !! virtual alpha orbitals
      integer :: nvb = 0                 !! virtual beta orbitals
      integer :: naux = 0
      integer :: nfrozen = 0             !! frozen orbitals per spin
      integer :: ladder_chunk = 0        !! the ladders' chunk that ran
      integer :: diis_restarts = 0
      logical :: diis_host = .false.     !! the DIIS history was kept on the host (trc_uccsd_diis, HOST HISTORY)
      real(dp) :: e_mp2 = 0.0_dp         !! the UMP2 correlation energy of the reference
      real(dp) :: e_ccsd = 0.0_dp        !! e_singles + e_doubles at the last (finite) iterate
      real(dp) :: e_singles = 0.0_dp
      real(dp) :: e_doubles = 0.0_dp
      real(dp) :: de = 0.0_dp            !! E_k - E_{k-1} at the last iteration
      real(dp) :: step_max = 0.0_dp      !! max |t' - t| at the last iteration, over the full blocks
      real(dp) :: step_norm2 = 0.0_dp    !! ||t' - t||_2 at the last iteration
      real(dp) :: t1_diagnostic = 0.0_dp  !! module header
      real(dp) :: seconds_total = 0.0_dp  !! wall seconds of the run
      real(dp) :: seconds_iteration = 0.0_dp  !! mean device seconds of an iteration (the step table's rows)
      character(len=MESSAGE_LEN) :: message = ""
   end type trc_uccsd_result_t

   type :: trc_uccsd_state_t
      !! What a run leaves for the caller (module header): the result and the amplitudes
      type(trc_uccsd_result_t) :: result
      type(trc_uccsd_amps_t) :: amps    !! the last iterate, host and device
      type(step_table_t) :: steps       !! time and counted flops per step of the last run
      logical :: use_start = .false.    !! start from `amps`, sized and filled on the host by the caller; the run clears it
   contains
      procedure :: release => state_release
   end type trc_uccsd_state_t

   type :: run_work_t
      !! The parts of a run that never outlive it
      type(trc_uccsd_update_t) :: upd
      type(trc_uccsd_diis_t) :: diis
      type(trc_uccsd_amps_t) :: newamps
      type(trc_uccsd_escratch_t) :: escr  !! the energy's partial sums, mapped once for the run
   contains
      procedure :: release => work_release
   end type run_work_t

contains

   subroutine state_release(this)
      !! Frees the amplitudes, host and device; safe on an empty type
      class(trc_uccsd_state_t), intent(inout) :: this

      call this%amps%release()
      this%use_start = .false.
   end subroutine state_release

   subroutine work_release(this)
      !! Frees everything the run allocated
      class(run_work_t), intent(inout) :: this

      call this%upd%release()
      call this%diis%release()
      call this%newamps%release()
      call this%escr%release()
   end subroutine work_release

   subroutine trc_uccsd_solve(ints, opts, la, state)
      !! The RI-CCSD iterations on built integrals (module header). With `state%use_start` the iteration starts from
      !! `state%amps`, which the caller sized with `state%amps%init(noa, nob, nva, nvb)` and filled on the host; the run
      !! copies them to the device. Amplitudes that are unallocated or of another size are refused.
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      type(trc_uccsd_state_t), intent(inout) :: state

      type(run_work_t) :: work
      type(timer_type) :: total
      logical :: use_start, go

      call total%start()
      use_start = state%use_start
      state%use_start = .false.
      state%result = trc_uccsd_result_t()
      call state%steps%init("uccsd", UCCSD_STEP_NAME)
      if (.not. use_start) call state%amps%release()
      call device_memory_set_cap(opts%device_free_cap)
      if (options_ok(opts, ints, state%result)) then
         if (ints%uncorrelated()) then
            call uncorrelated_result(state%result)
         else
            call setup(ints, opts, la, state, work, use_start, go)
            if (go) call run_iterations(ints, opts, la, state, work)
            if (.not. state%result%refused .and. allocated(state%amps%t1a)) then
               !$acc update self(state%amps%t1a, state%amps%t1b, state%amps%t2aa, state%amps%t2ab, state%amps%t2bb)
               state%result%t1_diagnostic = sqrt((sum(state%amps%t1a**2) + sum(state%amps%t1b**2))/ &
                                                 (2.0_dp*real(state%result%noa + state%result%nob, dp)))
            end if
         end if
      end if
      call work%release()
      if (state%result%refused .and. .not. use_start) call state%amps%release()
      call device_memory_set_cap(0_int64)
      call la%sync()
      call total%stop()
      state%result%seconds_total = total%get_elapsed_time()
      if (state%result%iterations > 0) then
         state%result%seconds_iteration = sum(state%steps%t(UCCSD_ST_DRESS:UCCSD_ST_ENERGY))/ &
                                          real(state%result%iterations, dp)
      end if
      if (state%result%refused) call global_logger%warning(trim(state%result%message))
      if (opts%verbose) call log_summary(state%result, state%steps)
   end subroutine trc_uccsd_solve

   subroutine uncorrelated_result(res)
      !! Fewer than two correlated electrons (trc_uccsd_ints): every energy is exactly zero, converged without an
      !! iteration, and one log line says why. No amplitude or work array is made.
      type(trc_uccsd_result_t), intent(inout) :: res

      res%converged = .true.
      res%message = "trc_uccsd: fewer than two correlated electrons (alpha "//to_string(res%noa)//", beta "// &
                    to_string(res%nob)//"): the correlation energy is exactly zero"
      call global_logger%info(trim(res%message))
   end subroutine uncorrelated_result

   subroutine refuse(res, text)
      !! The run did not start
      type(trc_uccsd_result_t), intent(inout) :: res
      character(len=*), intent(in) :: text

      res%refused = .true.
      res%converged = .false.
      if (len(text) >= 4) then
         if (text(1:4) == "trc_") then
            res%message = text
            return
         end if
      end if
      res%message = "trc_uccsd: "//text
   end subroutine refuse

   function options_ok(opts, ints, res) result(ok)
      !! True when the options and the integrals are usable; else `res` says which is not
      type(trc_uccsd_options_t), intent(in) :: opts
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_result_t), intent(inout) :: res
      logical :: ok

      ok = .false.
      if (ints%stamp == 0) then
         call refuse(res, "the integrals are not built (trc_uccsd_ints)")
      else if (opts%max_iterations < 1 .or. opts%diis_size < 0 .or. opts%diis_start < 1 .or. opts%ladder_chunk < 0) then
         call refuse(res, "max_iterations and diis_start must be >= 1, diis_size and ladder_chunk >= 0")
      else if (.not. (opts%conv_energy > 0.0_dp .and. opts%conv_amplitude > 0.0_dp)) then
         call refuse(res, "the convergence thresholds must be positive")
      else
         ok = .true.
         res%noa = ints%spin(UCCSD_ALPHA)%no
         res%nva = ints%spin(UCCSD_ALPHA)%nv
         res%nob = ints%spin(UCCSD_BETA)%no
         res%nvb = ints%spin(UCCSD_BETA)%nv
         res%naux = ints%naux
         res%nfrozen = ints%nfrozen
      end if
   end function options_ok

   subroutine setup(ints, opts, la, state, work, use_start, go)
      !! The amplitudes, the update, the DIIS history and the energy of the start, each checked against the free device
      !! memory in that order (module header). `go` is false when no iteration is to run (a refusal, or a start with no
      !! finite energy)
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      type(trc_uccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work
      logical, intent(in) :: use_start
      logical, intent(out) :: go

      integer :: oa, va, ob, vb
      real(dp) :: e_start, e_aa, e_bb, e_ab
      integer(int64) :: need, free
      logical :: diis_host

      go = .false.
      oa = state%result%noa
      va = state%result%nva
      ob = state%result%nob
      vb = state%result%nvb
      if (use_start) then
         if (.not. allocated(state%amps%t1a) .or. state%amps%noa /= oa .or. state%amps%nva /= va .or. &
             state%amps%nob /= ob .or. state%amps%nvb /= vb) then
            call refuse(state%result, "use_start: state%amps is not allocated with the (noa, nob, nva, nvb) of these "// &
                        "integrals")
            return
         end if
         call state%amps%push()
      else
         call state%amps%init(oa, ob, va, vb)
         if (state%amps%status%has_error()) then
            call refuse(state%result, state%amps%status%get_message())
            return
         end if
      end if
      call work%newamps%init(oa, ob, va, vb)
      if (work%newamps%status%has_error()) then
         call refuse(state%result, work%newamps%status%get_message())
         return
      end if
      call work%upd%init(ints, opts%ladder_chunk, opts%ladder_budget)
      if (work%upd%status%has_error()) then
         call refuse(state%result, work%upd%status%get_message())
         return
      end if
      state%result%ladder_chunk = work%upd%lad%nch
      ! the history on the host when it does not fit in RCCSD_DIIS_FREE_FRACTION of the free device memory (after the
      ! amplitudes and the update took theirs), or when asked: trc_rccsd_driver's rule
      need = uccsd_diis_history_bytes(oa, va, ob, vb, opts%diis_size)
      free = device_memory_free_bytes()
      diis_host = opts%diis_host
      if (.not. diis_host .and. free > 0 .and. opts%diis_size >= 2) then
         if (real(need, dp) > RCCSD_DIIS_FREE_FRACTION*real(free, dp)) then
            diis_host = .true.
            call global_logger%warning("trc_uccsd: the DIIS history ("//to_string(real(need, dp)/1.0e9_dp, "f0.1")// &
                                       " GB) does not fit in "//to_string(nint(100*RCCSD_DIIS_FREE_FRACTION))// &
                                       "% of the free device memory ("//to_string(real(free, dp)/1.0e9_dp, "f0.1")// &
                                       " GB): kept on the host")
         end if
      end if
      call work%diis%init(oa, va, ob, vb, opts%diis_size, host=diis_host)
      state%result%diis_host = work%diis%host
      if (work%diis%status%has_error()) then
         call refuse(state%result, work%diis%status%get_message())
         return
      end if

      call work%escr%init(oa, ob, va, vb)
      call ints%mp2_energy(e_aa, e_bb, e_ab)
      state%result%e_mp2 = e_aa + e_bb + e_ab
      if (use_start) then
         call uccsd_inter_energy(ints, state%amps, state%result%e_singles, state%result%e_doubles, work%escr)
      else
         call uccsd_inter_mp2_guess(ints, state%amps, state%result%e_doubles)
         state%result%e_singles = 0.0_dp
      end if
      if (state%amps%status%has_error()) then
         call refuse(state%result, state%amps%status%get_message())
         return
      end if
      e_start = state%result%e_singles + state%result%e_doubles
      if (opts%verbose) call log_header(state%result, opts)
      if (.not. is_finite(e_start)) then
         state%result%e_singles = 0.0_dp
         state%result%e_doubles = 0.0_dp
         state%result%finite = .false.
         state%result%message = "trc_uccsd: the starting amplitudes give a NaN or infinite energy; no finite energy "// &
                                "was obtained, stopped, not converged"
         call global_logger%warning(trim(state%result%message))
      else
         state%result%e_ccsd = e_start
         go = .true.
      end if
      call la%sync()
   end subroutine setup

   pure function is_finite(x) result(finite)
      !! False for a NaN and for an infinity: a NaN fails every comparison, so it is not <= huge
      real(dp), intent(in) :: x
      logical :: finite

      finite = abs(x) <= huge(1.0_dp)
   end function is_finite

   subroutine run_iterations(ints, opts, la, state, work)
      !! The loop of the module header, filling `state%result`; `state%amps` is the iterate on entry and on exit
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(in) :: la
      type(trc_uccsd_state_t), intent(inout) :: state
      type(run_work_t), intent(inout) :: work

      type(timer_type) :: tc, iteration_clock
      real(dp) :: e_old, e_new, es, ed
      integer :: it, restarts_seen
      logical :: extrapolated, converged

      e_old = state%result%e_ccsd
      restarts_seen = 0
      converged = .false.
      if (opts%verbose) call global_logger%info("  iter        E_corr(CCSD)            dE   max|step|    ||step||_2  diis     time")
      do it = 1, opts%max_iterations
         state%result%iterations = it
         call iteration_clock%start()
         call work%upd%step(ints, state%amps, work%newamps, la, state%steps)
         if (work%upd%status%has_error()) then
            state%result%message = "trc_uccsd: the amplitude update refused: "//work%upd%status%get_message()
            exit
         end if
         call state%steps%step_on(la, UCCSD_ST_DIIS, tc)
         call work%diis%push(la, state%amps, work%newamps, it >= opts%diis_start)
         state%result%step_max = work%diis%step_max
         state%result%step_norm2 = work%diis%step_norm2
         if (.not. work%diis%finite) then
            state%result%finite = .false.
            state%result%message = "trc_uccsd: the amplitude step is NaN or infinite at iteration "//to_string(it)// &
                                   "; stopped, not converged"
            call state%steps%step_off(la, UCCSD_ST_DIIS, tc)
            exit
         end if
         call work%diis%next(la, work%newamps, state%amps, extrapolated)
         call state%steps%step_off(la, UCCSD_ST_DIIS, tc)
         if (work%diis%restarts > restarts_seen) then
            restarts_seen = work%diis%restarts
            call global_logger%warning("trc_uccsd: iteration "//to_string(it)//": "//work%diis%status%get_message())
         end if
         state%result%diis_restarts = work%diis%restarts
         call state%steps%step_on(la, UCCSD_ST_ENERGY, tc)
         call uccsd_inter_energy(ints, state%amps, es, ed, work%escr)
         call state%steps%step_off(la, UCCSD_ST_ENERGY, tc)
         e_new = es + ed
         state%result%de = e_new - e_old
         if (.not. (is_finite(e_new) .and. is_finite(state%result%de))) then
            state%result%finite = .false.
            state%result%message = "trc_uccsd: the energy is NaN or infinite at iteration "//to_string(it)// &
                                   "; stopped, not converged"
            exit
         end if
         state%result%e_singles = es
         state%result%e_doubles = ed
         state%result%e_ccsd = e_new
         call la%sync()
         if (opts%verbose) call log_iteration(it, state%result, extrapolated, work%diis%nstored, iteration_clock)
         ! both criteria; a NaN was excluded above and cannot satisfy either
         converged = abs(state%result%de) < opts%conv_energy .and. state%result%step_max < opts%conv_amplitude
         if (converged) exit
         e_old = e_new
      end do
      state%result%converged = converged
      if (converged) then
         state%result%message = "trc_uccsd: converged in "//to_string(state%result%iterations)//" iterations"
      else if (state%result%finite .and. len_trim(state%result%message) == 0) then
         state%result%message = "trc_uccsd: not converged in "//to_string(state%result%iterations)// &
                                " iterations (dE, max step, ||step||_2: "//to_string(state%result%de, "es10.2")//" "// &
                                to_string(state%result%step_max, "es10.2")//" "//to_string(state%result%step_norm2, "es10.2")//")"
      end if
      if (.not. converged) call global_logger%warning(trim(state%result%message))
   end subroutine run_iterations

   subroutine log_header(res, opts)
      !! The size of the problem, before the first iteration
      type(trc_uccsd_result_t), intent(in) :: res
      type(trc_uccsd_options_t), intent(in) :: opts

      character(len=240) :: line

      write (line, "(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)") "  uccsd: active occupied ", res%noa, " alpha, ", res%nob, &
         " beta (", res%nfrozen, " frozen per spin); virtual ", res%nva, " alpha, ", res%nvb, " beta; ", res%naux, &
         " auxiliary functions"
      call global_logger%info(trim(line))
      write (line, "(a,es8.1,a,es8.1,a,i0,a,i0,a,i0)") "  uccsd: conv_energy ", opts%conv_energy, " conv_amplitude ", &
         opts%conv_amplitude, " max_iterations ", opts%max_iterations, " diis_size ", opts%diis_size, &
         " ladder_chunk ", res%ladder_chunk
      call global_logger%info(trim(line))
   end subroutine log_header

   subroutine log_iteration(it, res, extrapolated, nstored, clock)
      !! One line of the iteration table
      integer, intent(in) :: it, nstored
      type(trc_uccsd_result_t), intent(in) :: res
      logical, intent(in) :: extrapolated
      type(timer_type), intent(in) :: clock

      character(len=200) :: line

      write (line, "(i6,f24.12,es14.3,es12.3,es14.3,i6,a,f9.2,a)") it, res%e_ccsd, res%de, res%step_max, res%step_norm2, &
         nstored, merge("*", " ", extrapolated), clock%get_elapsed_time(), " s"
      call global_logger%info(trim(line))
   end subroutine log_iteration

   subroutine log_summary(res, stab)
      !! The result, then the step table and the mean time of an iteration
      type(trc_uccsd_result_t), intent(in) :: res
      type(step_table_t), intent(in) :: stab

      character(len=200) :: line

      if (res%refused) return
      write (line, "(a,f20.12,a,f20.12)") "  uccsd: E_MP2 ", res%e_mp2, "   E_CCSD(corr) ", res%e_ccsd
      call global_logger%info(trim(line))
      write (line, "(a,f10.6,a,i0)") "  uccsd: T1 diagnostic ", res%t1_diagnostic, "   DIIS restarts ", res%diis_restarts
      call global_logger%info(trim(line))
      call stab%report(res%seconds_total, 0, 1)
      if (res%iterations > 0) then
         write (line, "(a,f10.3,a,i0,a)") "  uccsd: mean time of an iteration ", res%seconds_iteration, " s over ", &
            res%iterations, " iterations"
         call global_logger%performance(trim(line))
      end if
   end subroutine log_summary

end module trc_uccsd_driver
