module rccsd_mpi_cases
   !!
   !! RI-CCSD(T) over MPI ranks, one rank per device (src/post_hf/ccsd/trc_rccsd_driver.F90 and trc_rccsd_triples.F90,
   !! RANKS). Water and a C1 hydrogen peroxide, cc-pVDZ with cc-pVDZ-RIFIT (check_rccsd_triples' molecules and pyscf
   !! references, read through rccsd_ref_energies). The SCF runs over the communicator, as the CLI and the C API run it
   !! (test/scf_mpi.F90). The program is generic in the rank count; ctest runs it on 1 and 2, on a host MPI build too (the
   !! (T) routine is the occupied-driven one, which runs on the host).
   !!
   !! No argument: rank 0 runs the CCSD(T) alone first (no communicator, the single-rank code path), then every rank runs
   !! it over the communicator. The CCSD iterations are shared too (the ladder of every iteration is cut over the ranks;
   !! Foo, Fvv, Fov, the tau term of Woooo, the T1 tau terms, the ladder's Y and the energy are summed over each rank's
   !! own virtuals and allreduced), so the ranks accumulate them in another order than one rank does: the numbers agree to
   !! round-off, NOT bitwise.
   !! Required, on every rank:
   !!   - converged, (T) done, no error;
   !!   - the DIIS HISTORY distributed over the ranks (`result%diis_distributed`, true exactly over several ranks here;
   !!     trc_rccsd_ddiis), with the same number of DIIS restarts as one rank; `diis_case` runs more histories (length
   !!     2, a late start, the host ring, no history) against one rank;
   !!   - E_CCSD within TOL_ONE_RANK_E of the single-rank value, and the same number of iterations (rank 0 computes the
   !!     single-rank run alone, the others receive its numbers). Both stop on |dE| < 1e-12 and max |step| < 1e-10 at the
   !!     same iteration, so they differ by the round-off of the ladder sum carried through the contraction of the
   !!     iteration. Measured on water and h2o2, host and GPU builds, 2 to 4 ranks: 1.7e-16 at most. The bound is
   !!     TOL_ONE_RANK_E = 1e-14, two orders over that; a ladder lost, doubled or built from stale amplitudes moves the
   !!     energy by 1e-4 or more;
   !!   - EVERY element of t1 and t2, read back from the rank's device, within TOL_ONE_RANK_AMP = 1e-14 of rank 0's
   !!     single-rank amplitudes (the converged iterates; measured 4.2e-17 at most);
   !!   - E(T) within TOL_TRIPLES_ONE_RANK = 1e-14 of the single-rank value (measured 3.5e-18 at most; the amplitudes
   !!     differ by the above) -- and within TOL_TRIPLES_SAME = 1e-16, the original bound, where the amplitudes are
   !!     bitwise the single-rank ones (a communicator of one rank);
   !!   - the energy (and the largest step) after ONE and after TWO iterations (max_iterations 1 and 2, not converged)
   !!     within 1e-14 of the one-rank run's: a follower working from amplitudes one iteration old, or none, changes these
   !!     by far more, while the final energy of a converged run would absorb part of it (`prefix_case`);
   !!   - the energies against pyscf;
   !!   - E_CCSD, E(T), their sum and the iteration count equal over the ranks (MIN equals MAX), and the amplitudes bitwise
   !!     equal among the ranks (their sums are: the final broadcast copies the first rank's).
   !! Water is run once more with the sign of one occupied and one virtual orbital column flipped on every rank but the
   !! first (the GUARD case: a caller that hands ranks different orbitals). The same energies and amplitudes are required;
   !! without the orbital broadcast of trc_rccsd_solve the (T) of the other ranks is wrong and this case fails.
   !!
   !! Argument "fail": the failure paths, which must end on every rank without a rank left waiting (ctest puts a timeout
   !! on it), and with the TEXT of the refusing rank's reason on every rank: a CCSD that does not converge (every rank sees
   !! it; every rank leaves the loop at the same iteration and (T) is refused on all of them); a refusal on ONE rank (the last, and
   !! rank 0) that makes every rank refuse; a refusal of one rank's LADDER share (a negative d_batch on that rank only);
   !! an explicit assembled ladder, which cannot be cut over ranks (every rank asks, then one rank); a rank whose
   !! ladder range is refused INSIDE an iteration (a range beyond nv, on the last rank and then on rank 0, through the
   !! public `set_share`/`step`/`follow`): every rank must stop with that rank's reason, and the same objects then run a
   !! healthy iteration on the converged amplitudes and reproduce them (the transfers of an iteration between the ranks,
   !! checked on their own), then the same with the last rank's range EMPTY (a hand-set table: the rule never leaves a
   !! follower empty for these molecules): that rank must be sent no amplitudes, build no tau and still take the agreement,
   !! with the first rank's send loop and the follower deciding from the same table; and a step table
   !! without the transfer rows, refused through the agreement. WHICH PATH THIS COVERS: the agreed stop inside an
   !! iteration is exercised through the update type's own API (`set_share`, `step`, `follow`), not through
   !! `trc_rccsd_solve`: the cut a solve uses is the pure rule (always valid), the integrals are checked and agreed before
   !! the loop, and nothing in a solve's inputs makes one rank's share fail later, so a solve cannot reach that branch
   !! without a test hook. The solve-level stops that ARE tested are the agreed ones before the loop (below), the
   !! loop's own stop on every rank at the same iteration (not converged: no control word, the first rank's packet carries
   !! it) and a refusal inside an iteration of a solve, through the options' test hook `refuse_iteration` on the last
   !! rank, on rank 0 and on both (case 2g: every rank stops in that iteration with the lowest rank's reason); a (T)
   !! routine that one rank asks for differently from the others; the host reference, which has no work share; one rank's
   !! state marked not converged; one rank's caller-set work share; each followed by a correct (T) on the same state.
   !!
   !! A collective-MPI program: no internal procedures (NVHPC 26.5 + HPC-X). The cases are module procedures.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_mpi_lib, only: comm_t, allreduce, bcast, MPI_MAX, MPI_MIN
   use trc_api, only: trc_basis_t, trc_pairlist_t
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_ladder, only: RCCSD_LADDER_ASSEMBLED, RCCSD_LADDER_HALF, trc_rccsd_ladder_options_t
   use trc_rccsd_update, only: trc_rccsd_update_t
   use trc_rccsd_w, only: rccsd_w_wring_rows_sizes
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_share, only: rccsd_share_ranges
   use trc_rccsd_layout, only: trc_rccsd_layout_t
   use trc_rccsd_ddiis, only: trc_rccsd_ddiis_t
   use trc_rccsd_diis, only: trc_rccsd_diis_t
   use trc_device_memory, only: device_memory_set_cap, device_memory_set_fit_cap, device_memory_free_bytes
   use trc_rccsd_ints, only: rccsd_ints_peak_bytes
   use trc_rccsd_vvtile, only: rccsd_vvtile_rows
   use trc_step_table, only: step_table_t
   use trc_rccsd_steps, only: RCCSD_STEP_NAME, RCCSD_MULTI_STEP_NAME
   use trc_rccsd_dist, only: rccsd_dist_amps
   use trc_rccsd_mpi, only: rccsd_mpi_sum, rccsd_mpi_agree_text, RCCSD_MPI_TEXT_LEN
   use trc_rccsd_triples, only: trc_rccsd_triples_options_t, rccsd_triples_finish, RCCSD_TRIPLES_DEVICE_IJK, &
                                RCCSD_TRIPLES_DEVICE_ABC, RCCSD_TRIPLES_DEVICE_VTILE, RCCSD_TRIPLES_DEVICE_VBLOCK
   use trc_rccsd_triples_vblock, only: rccsd_triples_vblock_compute, rccsd_triples_vblock_plan_bytes, &
                                       rccsd_triples_vblock_plan_floor, rccsd_triples_vblock_plan_widths, &
                                       rccsd_triples_vblock_plan_budget, rccsd_triples_vblock_budget, trc_rccsd_triples_vblock_options_t
   use trc_rccsd_triples_vtile, only: rccsd_triples_vtile_plan_bytes, rccsd_triples_vtile_run, trc_rccsd_triples_vtile_stats_t
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_dev_options_t
   use rccsd_test_support, only: NMOL, MOL_LABEL, MOL_XYZ, MOL_REF, MOL_NFROZEN, load_molecule, read_xyz_bohr
   use trc_basis_json, only: trc_basis_from_json
   use trc_df_kernels, only: DF_LMAX_AUX
   use rccsd_ref_energies, only: rccsd_refs_t, read_rccsd_refs
   implicit none
   private
   public :: success_case, failure_cases, skew_start_case, prefix_case, diis_case, tiny_case, shared_case

   ! Mirrors of constants defined in the single-rank checks (test programs cannot share them without a module of their
   ! own): TOL_CORR, TOL_T, TOL_TOTAL are check_capi_rccsd's; TOL_TRIPLES is check_rccsd_triples' TOL_IJK_TILE.
   real(dp), parameter :: TOL_CORR = 1.0e-10_dp   !! E_CCSD against pyscf
   real(dp), parameter :: TOL_T = 3.0e-12_dp      !! E(T) against pyscf
   real(dp), parameter :: TOL_TOTAL = 3.0e-11_dp  !! the CCSD(T) total against pyscf
   real(dp), parameter :: TOL_ONE_RANK_E = 1.0e-14_dp    !! E_CCSD over the ranks against one rank; measured 1.7e-16 (header)
   real(dp), parameter :: TOL_ONE_RANK_AMP = 1.0e-14_dp  !! the largest amplitude difference; measured 4.2e-17 (header)
   real(dp), parameter :: TOL_TRIPLES_ONE_RANK = 1.0e-14_dp  !! E(T) over the ranks against one rank; measured 3.5e-18
   real(dp), parameter :: TOL_TRIPLES_SAME = 1.0e-16_dp  !! E(T) from bitwise the same amplitudes (one rank in the communicator)

contains

   function same_on_ranks(comm, x) result(same)
      !! True when `x` is the same number on every rank of `comm` (MIN equals MAX); collective
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: x
      logical :: same

      real(dp) :: lo, hi

      lo = x
      hi = x
      call allreduce(comm, lo, op=MPI_MIN)
      call allreduce(comm, hi, op=MPI_MAX)
      same = lo == hi
   end function same_on_ranks

   function all_ranks(comm, flag) result(all_true)
      !! True when `flag` is true on every rank of `comm`; collective
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: flag
      logical :: all_true

      real(dp) :: x

      x = merge(1.0_dp, 0.0_dp, flag)
      call allreduce(comm, x, op=MPI_MIN)
      all_true = x > 0.5_dp
   end function all_ranks

   subroutine scf_over_comm(comm, bas, nocc, res)
      !! RHF to energy 1e-13 and commutator 1e-11 (rccsd_test_support's run_scf), over the communicator as the CLI runs it
      type(comm_t), intent(in) :: comm
      type(trc_basis_t), intent(in) :: bas
      integer, intent(in) :: nocc
      type(trc_scf_result_t), intent(out) :: res

      type(trc_scf_options_t) :: opts

      opts = trc_scf_options_t()
      opts%conv_energy = 1.0e-13_dp
      opts%conv_density = 1.0e-11_dp
      opts%conv_diis = 1.0e-11_dp
      opts%incremental = .false.   ! full Fock builds: see rccsd_test_support's run_scf
      call trc_scf_run(bas, nocc, nocc, opts, res, comm=comm)
   end subroutine scf_over_comm

   subroutine converged_options(comm, nocc, nfz, opts)
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: nocc, nfz
      type(trc_rccsd_options_t), intent(out) :: opts

      opts%nocc = nocc
      opts%nfrozen = nfz
      opts%conv_energy = 1.0e-12_dp
      opts%conv_amplitude = 1.0e-10_dp
      opts%max_iterations = 200
      opts%comm = comm
      opts%has_comm = .true.
   end subroutine converged_options

   subroutine amps_gap(comm, state, one_t1, one_t2, gap)
      !! The largest |difference| of any element of this rank's amplitudes (pulled back from its device) from the
      !! single-rank ones, which rank 0 broadcasts (`one_t1`, `one_t2` hold rank 0's on entry and everywhere on exit)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      real(dp), intent(inout) :: one_t1(:, :), one_t2(:, :, :, :)
      real(dp), intent(out) :: gap

      real(dp), allocatable :: flat(:)

      flat = reshape(one_t1, [size(one_t1)])
      call bcast(comm, flat, size(flat), 0)
      one_t1 = reshape(flat, shape(one_t1))
      flat = reshape(one_t2, [size(one_t2)])
      call bcast(comm, flat, size(flat), 0)
      one_t2 = reshape(flat, shape(one_t2))
      call state%amps%pull()
      gap = max(maxval(abs(state%amps%t1 - one_t1)), maxval(abs(state%amps%t2 - one_t2)))
   end subroutine amps_gap

   subroutine run_over_ranks(comm, label, bas, aux, pl, cmo, eps, opts, topts, la, single, one_t1, one_t2, refs, good)
      !! One solve and one (T) over the communicator from the orbitals `cmo`, `eps` of THIS rank, against the single-rank
      !! numbers `single` = (E_CCSD, E(T), iterations, DIIS restarts) and amplitudes of rank 0 and against pyscf; `good` is the same on every rank
      type(comm_t), intent(in) :: comm
      character(len=*), intent(in) :: label
      type(trc_basis_t), intent(in) :: bas, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_triples_options_t), intent(in) :: topts
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: single(4)
      real(dp), intent(inout) :: one_t1(:, :), one_t2(:, :, :, :)
      type(rccsd_refs_t), intent(in) :: refs
      logical, intent(out) :: good

      type(trc_rccsd_state_t) :: state
      type(error_t) :: status
      type(trc_rccsd_triples_options_t) :: store_opts, deal_opts
      logical :: uniform, deal_good, store_good, off_good, back_good, again_good, start_good
      real(dp) :: gap, e_total, e_gap, e_first, e_second, e_cc
      integer(int64) :: store_before
      integer :: rank

      rank = comm%rank()
      call trc_rccsd_solve(bas, aux, pl, cmo, eps, opts, la, state)
      call rccsd_triples_finish(state, status, topts)
      good = .not. state%result%refused .and. state%result%converged .and. .not. status%has_error() .and. &
             state%result%has_triples
      if (status%has_error()) print "(a,i0,a)", "rccsd_mpi: rank ", rank, ": (T) refused: "//status%get_message()
      call amps_gap(comm, state, one_t1, one_t2, gap)
      e_total = refs%e_scf + state%result%e_ccsd_t
      uniform = same_on_ranks(comm, state%result%e_ccsd) .and. same_on_ranks(comm, state%result%e_t) .and. &
                same_on_ranks(comm, state%result%e_ccsd_t) .and. same_on_ranks(comm, real(state%result%iterations, dp))
      ! the amplitudes bitwise among the ranks: their sums are the same number (the sum runs in the same order on each)
      uniform = uniform .and. same_on_ranks(comm, sum(state%amps%t2)) .and. same_on_ranks(comm, sum(abs(state%amps%t1)))
      e_gap = abs(state%result%e_ccsd - single(1))
      if (rank == 0) then
         print "(a,i0,a,f20.12,a,i0,a,es9.2,a,es9.2,a,es9.2,a,es9.2)", "rccsd_mpi: "//label//"ranks ", comm%size(), &
            "  E_CCSD ", state%result%e_ccsd, "  iterations ", state%result%iterations, "  |E_CCSD - one rank| ", e_gap, &
            "  max |amplitude - one rank| ", gap, "  |E(T) - one rank| ", abs(state%result%e_t - single(2)), &
            "  |E(T) - pyscf| ", abs(state%result%e_t - refs%e_t)
      end if
      good = good .and. e_gap <= TOL_ONE_RANK_E .and. gap <= TOL_ONE_RANK_AMP .and. &
             nint(single(3)) == state%result%iterations .and. nint(single(4)) == state%result%diis_restarts .and. &
             (state%result%diis_distributed .eqv. (comm%size() > 1)) .and. &
             (state%result%slab_amps .eqv. (comm%size() > 1)) .and. &
             (state%result%vv_streamed .eqv. (opts%vv_stream == 1)) .and. &
             (state%result%vv_unmapped .eqv. (opts%vv_stream == 1 .and. comm%size() > 1)) .and. &
             abs(state%result%e_t - single(2)) <= merge(TOL_TRIPLES_SAME, TOL_TRIPLES_ONE_RANK, comm%size() == 1) .and. &
             abs(state%result%e_ccsd - refs%e_ccsd_corr) < TOL_CORR .and. abs(state%result%e_t - refs%e_t) < TOL_T .and. &
             abs(e_total - refs%e_ccsd_t) < TOL_TOTAL .and. abs(state%result%e_ccsd_t - state%result%e_ccsd - &
                                                                 state%result%e_t) < 1.0e-15_dp
      good = all_ranks(comm, good .and. uniform)
      ! the node-shared store of the converged amplitudes (trc_rccsd_t2store), built from the whole t2 before (T) and closed
      ! after it: read back panel by panel against the host t2 bit for bit on every rank (`t2_store_verify`), and the (T)
      ! it brackets gives the same E(T)
      e_first = state%result%e_t
      store_before = state%result%t2_store_bytes
      store_opts = topts
      store_opts%t2_store = .true.
      store_opts%t2_store_verify = .true.
      call rccsd_triples_finish(state, status, store_opts)
      store_good = all_ranks(comm, .not. status%has_error() .and. state%result%has_triples .and. &
                             abs(state%result%e_t - e_first) <= TOL_TRIPLES_ONE_RANK .and. store_before == 0_int64 .and. &
                             state%result%t2_store_bytes == 8_int64*size(state%amps%t2, kind=int64))
      if (rank == 0) print "(a,l1)", "rccsd_mpi: "//label//"t2 store built from the whole t2, verified on every rank, E(T) unchanged: ", &
         store_good
      good = good .and. store_good
      ! the occupied-driven (T) fed from the store, over the ranks (each reads its own node's window): the same E(T) as the
      ! resident arrays give, with the smallest staged blocks (one orbital) so that the block triples are many
      if (topts%use_device .and. topts%device_routine == RCCSD_TRIPLES_DEVICE_IJK) then
         ! the pairs are dealt in blocks of the smallest block any rank's slice cache allows: rank 0 holds 8 slices (blocks of
         ! two orbitals), the others 12. A rank that dealt by its own block would lose or double triples
         deal_opts = topts
         deal_opts%device%slice_bytes = int(merge(8, 12, rank == 0), int64)*8_int64*state%ints%nv**2* &
                                        (state%ints%nv + state%ints%no)
         call rccsd_triples_finish(state, status, deal_opts)
         deal_good = all_ranks(comm, .not. status%has_error() .and. state%result%has_triples .and. &
                               abs(state%result%e_t - e_first) <= TOL_TRIPLES_ONE_RANK)
         if (rank == 0) print "(a,l1)", "rccsd_mpi: "//label//"ijk (T), the ranks' slice caches differ (rank 0: 8 slices, the others 12): "// &
            "E(T) equals the resident run's: ", deal_good
         good = good .and. deal_good
         store_opts%device%store_fed = .true.
         store_opts%device%stage_bytes = 1_int64
         call rccsd_triples_finish(state, status, store_opts)
         store_good = all_ranks(comm, .not. status%has_error() .and. state%result%has_triples .and. &
                                abs(state%result%e_t - e_first) <= TOL_TRIPLES_ONE_RANK)
         if (status%has_error()) print "(a,i0,a)", "rccsd_mpi: rank ", rank, ": store-fed (T) refused: "//status%get_message()
         if (rank == 0) print "(a,l1)", "rccsd_mpi: "//label//"store-fed ijk (T), t2 and (ov|ov) read from the store: E(T) "// &
            "equals the resident run's: ", store_good
         good = good .and. store_good
         ! RESIDENCY over the ranks. The store-fed (T) took t2 and the four integral blocks off the device on every rank; a
         ! resident (T) on that state maps them back (agreed over the ranks) and gives the same E(T); the store-fed one again takes
         ! them off; a second solve on the state from its own amplitudes (`use_start`) maps t2 back before it iterates and
         ! reaches the same energy; `release` then has nothing left to delete twice. On a host build the unmap and map are
         ! inert: this proves the flags, the agreements and the order of the calls, and the device build proves the rest
         off_good = all_ranks(comm, .not. status%has_error() .and. .not. state%amps%t2_mapped .and. .not. state%ints%oo_mapped)
         e_second = state%result%e_t
         store_opts%device%store_fed = .false.
         call rccsd_triples_finish(state, status, store_opts)
         back_good = all_ranks(comm, .not. status%has_error() .and. state%amps%t2_mapped .and. state%ints%oo_mapped .and. &
                               abs(state%result%e_t - e_first) <= TOL_TRIPLES_ONE_RANK)
         store_opts%device%store_fed = .true.
         call rccsd_triples_finish(state, status, store_opts)
         again_good = all_ranks(comm, .not. status%has_error() .and. .not. state%amps%t2_mapped .and. &
                                .not. state%ints%oo_mapped .and. abs(state%result%e_t - e_second) <= TOL_TRIPLES_ONE_RANK)
         e_cc = state%result%e_ccsd
         state%use_start = .true.
         call trc_rccsd_solve(bas, aux, pl, cmo, eps, opts, la, state)
         start_good = all_ranks(comm, .not. state%result%refused .and. state%result%converged .and. state%amps%t2_mapped .and. &
                                state%ints%oo_mapped .and. abs(state%result%e_ccsd - e_cc) <= opts%conv_energy)
         if (rank == 0) print "(a,4l2,a,es9.2)", "rccsd_mpi: "//label//"t2 and the integral blocks off the device after the "// &
            "store-fed (T), back for a resident one, off again, back for a second solve from them: ", off_good, back_good, &
            again_good, start_good, "  |E_CCSD - first| ", abs(state%result%e_ccsd - e_cc)
         good = good .and. off_good .and. back_good .and. again_good .and. start_good
      end if
      call state%release()
   end subroutine run_over_ranks

   subroutine vblock_case(comm, label, bas, aux, pl, cmo, eps, opts, la, single, ok)
      !! The vblock (T) over the ranks (trc_rccsd_triples_vblock, RANKS) on one converged solve: with the widths forced it equals
      !! the one-part routine on this rank with the same widths (bitwise on the host: the unit vectors have one non-zero term
      !! per entry, summed in canonical order), and the single-rank E(T) to the (T) tolerance; the planned widths too; the store
      !! route gives the same energy and takes t2 and the oo blocks off the device, a resident (T) after it maps them back; the
      !! last rank's device holds a narrower tile, which every rank then uses (a rank-local tile loses or doubles units); a
      !! tile as wide as the virtual space leaves every rank but the first without a unit. Prints one line per property
      type(comm_t), intent(in) :: comm
      character(len=*), intent(in) :: label
      type(trc_basis_t), intent(in) :: bas, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: single(4)
      logical, intent(inout) :: ok

      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_triples_options_t) :: vt, st
      type(trc_rccsd_triples_vblock_options_t) :: one
      type(error_t) :: status, status_one
      real(dp) :: e_ranks, e_one, e_store
      integer :: rank, nranks, no, nv, m_last, bo_last, m_free, bo_free, m_agreed, bo_agreed
      integer(int64) :: free_last
      logical :: good, bitwise, off_good, back_good, any_error

      rank = comm%rank()
      nranks = comm%size()
      call trc_rccsd_solve(bas, aux, pl, cmo, eps, opts, la, state)
      no = state%ints%no
      nv = state%ints%nv
      vt%use_device = .true.
      vt%device_routine = RCCSD_TRIPLES_DEVICE_VBLOCK
      vt%comm = comm
      vt%has_comm = .true.
      vt%verbose = .true.
      ! 1. forced widths: the ranks' E(T) is the one-part routine's with the same widths
      vt%device%virtual_tile = 3
      vt%device%occ_block = 2
      call rccsd_triples_finish(state, status, vt)
      e_ranks = state%result%e_t
      one%virtual_tile = 3
      one%occ_block = 2
      call rccsd_triples_vblock_compute(state%ints, state%amps, e_one, status_one, one)
#ifdef TRC_DEVICE
      bitwise = abs(e_ranks - e_one) <= TOL_TRIPLES_SAME
#else
      bitwise = e_ranks == e_one
#endif
      good = all_ranks(comm, .not. status%has_error() .and. .not. status_one%has_error() .and. state%result%has_triples .and. &
                       bitwise .and. abs(e_ranks - single(2)) <= TOL_TRIPLES_ONE_RANK .and. same_on_ranks(comm, e_ranks))
      if (rank == 0) print "(a,i0,a,es9.2,a,l1)", "rccsd_mpi: "//label//"vblock (T) over ", nranks, " ranks, tiles of 3, blocks of 2: "// &
         "|E(T) - the one-part value| ", abs(e_ranks - e_one), ", equal as required: ", good
      if (status%has_error()) print "(a,i0,a)", "rccsd_mpi: rank ", rank, ": vblock (T) refused: "//status%get_message()
      ok = ok .and. good
      ! 2. the planned widths, no forced value
      vt%device%virtual_tile = 0
      vt%device%occ_block = 0
      call rccsd_triples_finish(state, status, vt)
      good = all_ranks(comm, .not. status%has_error() .and. abs(state%result%e_t - single(2)) <= TOL_TRIPLES_ONE_RANK)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: "//label//"vblock (T), planned widths: E(T) equals the single-rank value: ", good
      ok = ok .and. good
      ! 3. the store route: the same E(T); t2 and the oo blocks off the device; a resident (T) maps them back
      st = vt
      st%device%store_fed = .true.
      st%device%virtual_tile = 3
      st%device%occ_block = 2
      call rccsd_triples_finish(state, status, st)
      e_store = state%result%e_t
      off_good = all_ranks(comm, .not. status%has_error() .and. .not. state%amps%t2_mapped .and. .not. state%ints%oo_mapped)
      good = all_ranks(comm, .not. status%has_error() .and. abs(e_store - e_ranks) <= TOL_TRIPLES_ONE_RANK)
      if (status%has_error()) print "(a,i0,a)", "rccsd_mpi: rank ", rank, ": vblock store (T) refused: "//status%get_message()
      st%device%store_fed = .false.
      call rccsd_triples_finish(state, status, st)
      back_good = all_ranks(comm, .not. status%has_error() .and. state%amps%t2_mapped .and. state%ints%oo_mapped .and. &
                            abs(state%result%e_t - e_ranks) <= TOL_TRIPLES_ONE_RANK)
      if (rank == 0) print "(a,3l2)", "rccsd_mpi: "//label//"vblock store route: E(T) equals the device-t2 run's, t2 and the oo "// &
         "blocks off the device, a resident (T) maps them back: ", good, off_good, back_good
      ok = ok .and. good .and. off_good .and. back_good
      ! 4. the last rank's device holds a narrower tile: the minimum is agreed and no unit is lost
      st%device%virtual_tile = 0
      st%device%occ_block = 0
      st%device%store_fed = .false.
      st%device_free_cap = merge(2147483648_int64 + (rccsd_triples_vblock_plan_bytes(no, nv, aux%nao_sph, rccsd_triples_vblock_plan_floor(nv), 1)*5_int64)/4_int64 + &
                                 1_int64, 0_int64, rank == nranks - 1)
      call rccsd_triples_finish(state, status, st)
      good = all_ranks(comm, .not. status%has_error() .and. abs(state%result%e_t - single(2)) <= TOL_TRIPLES_ONE_RANK)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: "//label//"vblock (T), the last rank's device holds a narrow tile: the agreed "// &
         "minimum width loses no unit, E(T) equals the single-rank value: ", good
      ok = ok .and. good
      ! the (m, bo) every rank ran are the minima of the ranks' own plans (m first, then bo for that m): the ranks' own plans are
      ! recomputed here from the same budgets, and a one-part run at the agreed pair is bitwise the ranks' E(T) on the host. A
      ! rank that kept its own block would report it (the unit lists depend on m alone, so the energy does not show it)
      free_last = rccsd_triples_vblock_plan_bytes(no, nv, aux%nao_sph, rccsd_triples_vblock_plan_floor(nv), 1)*5_int64/4_int64 + 1_int64
      m_last = 0
      bo_last = 0
      call rccsd_triples_vblock_plan_widths(no, nv, aux%nao_sph, rccsd_triples_vblock_budget(2147483648_int64 + free_last), .false., &
                                            m_last, bo_last, nranks)
      m_free = 0
      bo_free = 0
      call rccsd_triples_vblock_plan_widths(no, nv, aux%nao_sph, rccsd_triples_vblock_plan_budget(0_int64, device_memory_free_bytes()), &
                                            .false., m_free, bo_free, nranks)
      m_agreed = min(m_last, m_free)
      bo_last = 0
      call rccsd_triples_vblock_plan_widths(no, nv, aux%nao_sph, rccsd_triples_vblock_budget(2147483648_int64 + free_last), .false., &
                                            m_agreed, bo_last, nranks)
      bo_free = 0
      m_free = m_agreed
      call rccsd_triples_vblock_plan_widths(no, nv, aux%nao_sph, rccsd_triples_vblock_plan_budget(0_int64, device_memory_free_bytes()), &
                                            .false., m_free, bo_free, nranks)
      bo_agreed = min(bo_last, bo_free)
      one%virtual_tile = m_agreed
      one%occ_block = bo_agreed
      call rccsd_triples_vblock_compute(state%ints, state%amps, e_one, status_one, one)
#ifdef TRC_DEVICE
      bitwise = abs(state%result%e_t - e_one) <= TOL_TRIPLES_SAME
#else
      bitwise = state%result%e_t == e_one
#endif
      good = all_ranks(comm, state%result%triples_tile == min(m_agreed, nv) .and. state%result%triples_block == min(bo_agreed, no) &
                       .and. bitwise)
      if (rank == 0) print "(a,2i4,a,2i4,a,l1)", "rccsd_mpi: "//label//"vblock (T), agreed (m, bo) ", m_agreed, bo_agreed, &
         " (the last rank's own: ", m_last, bo_last, "), every rank ran it and E(T) is the one-part run's at it: ", good
      ok = ok .and. good
      st%device_free_cap = 0_int64
      ! 5a. the last rank's device cannot hold even the smallest accepted plan: every rank refuses before it plans, tiles or maps
      ! anything, the reason names the plan's bytes and each rank's free memory
      st%device_free_cap = merge(2147483649_int64, 0_int64, rank == nranks - 1)
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, st)
      good = all_ranks(comm, status%has_error() .and. index(status%get_message(), "needs") > 0 .and. &
                       (index(status%get_message(), "free GiB by rank") > 0 .or. nranks == 1) .and. state%result%triples_units == 0 .and. &
                       .not. state%result%has_triples)
      if (rank == 0) print "(a,l1,a)", "rccsd_mpi: "//label//"vblock (T), one device below the smallest plan: every rank refuses: ", good, &
         " ["//trim(status%get_message())//"]"
      ok = ok .and. good
      st%device_free_cap = 0_int64
      ! 5. one rank's scratch refuses after its plan accepted it (the allocation test of `scratch_init` alone sees a device that
      ! holds nothing: no other check reaches it): every rank refuses with that reason and none has run a unit. The units start
      ! at a sentinel, so a rank that ran some, or one that never reset them, fails
      if (rank == nranks - 1) call device_memory_set_fit_cap(1000_int64)
      st%device%virtual_tile = 3
      st%device%occ_block = 2
      state%result%has_triples = .false.
      state%result%triples_units = merge(-7, 0, nranks > 1)
      call rccsd_triples_finish(state, status, st)
      call device_memory_set_fit_cap(0_int64)
      good = all_ranks(comm, status%has_error() .and. index(status%get_message(), "of device memory and") > 0 .and. &
                       state%result%triples_units == 0 .and. .not. state%result%has_triples)
      if (rank == 0) print "(a,l1,a)", "rccsd_mpi: "//label//"vblock (T), one rank's scratch refuses: every rank refuses before it "// &
         "runs a unit: ", good, " ["//trim(status%get_message())//"]"
      ok = ok .and. good
      st%device%virtual_tile = 0
      st%device%occ_block = 0
      ! 6. more ranks than units: one tile of the whole virtual space is one unit, so every rank but the first has none
      st%device%virtual_tile = nv
      call rccsd_triples_finish(state, status, st)
      any_error = status%has_error()
      good = all_ranks(comm, .not. any_error .and. abs(state%result%e_t - single(2)) <= TOL_TRIPLES_ONE_RANK)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: "//label//"vblock (T), one unit over the ranks (parts without units): E(T) "// &
         "equals the single-rank value: ", good
      ok = ok .and. good
      call state%release()
   end subroutine vblock_case

   subroutine success_case(comm, im, ok)
      !! Molecule `im`, no argument mode (program header); `ok` is the same on every rank
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: solo
      type(trc_rccsd_options_t) :: opts
      type(trc_rccsd_triples_options_t) :: topts
      type(error_t) :: status
      type(rccsd_refs_t) :: refs
      integer, allocatable :: zint(:)
      real(dp), allocatable :: cmo(:, :), one_t1(:, :), one_t2(:, :, :, :)
      integer :: nocc, rank, no, nv
      logical :: supported, good
      real(dp) :: single(4)
      character(len=:), allocatable :: label

      rank = comm%rank()
      label = trim(MOL_LABEL(im))//": "
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         if (rank == 0) print "(a)", "rccsd_mpi: SKIP, this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         return
      end if
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      call read_rccsd_refs(trim(MOL_REF(im)), refs)
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK

      ! the single-rank run, rank 0 only: no communicator, no MPI call
      single = 0.0_dp
      no = nocc - MOL_NFROZEN(im)
      nv = bas%nao_sph - nocc
      allocate (one_t1(no, nv), one_t2(no, no, nv, nv))
      one_t1 = 0.0_dp
      one_t2 = 0.0_dp
      if (rank == 0) then
         opts%has_comm = .false.
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, solo)
         call rccsd_triples_finish(solo, status, topts)
         if (status%has_error() .or. .not. solo%result%converged) error stop "rccsd_mpi: the single-rank run failed: "// &
            status%get_message()
         call solo%amps%pull()
         single = [solo%result%e_ccsd, solo%result%e_t, real(solo%result%iterations, dp), real(solo%result%diis_restarts, dp)]
         one_t1 = solo%amps%t1
         one_t2 = solo%amps%t2
         opts%has_comm = .true.
         call solo%release()
      end if
      call bcast(comm, single, 4, 0)

      ! over the ranks, with the orbitals of the collective SCF
      topts%comm = comm
      topts%has_comm = .true.
      topts%verbose = .true.
      cmo = res%cmo(:, :, 1)
      call run_over_ranks(comm, label, bas, aux, pl, cmo, res%eps(:, 1), opts, topts, la, single, one_t1, one_t2, refs, good)
      if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: converged/T/bitwise/pyscf/uniform check"
      ok = ok .and. good

      ! the guard: ranks after the first get orbitals with one occupied and one virtual column of the other sign
      if (im == 1) then
         topts%verbose = .false.
         if (rank > 0) then
            cmo(:, nocc) = -cmo(:, nocc)
            cmo(:, nocc + 1) = -cmo(:, nocc + 1)
         end if
         call run_over_ranks(comm, label//"sign-flipped orbitals on ranks > 0, ", bas, aux, pl, cmo, res%eps(:, 1), opts, &
                             topts, la, single, one_t1, one_t2, refs, good)
         if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: the sign-flip guard case"
         ok = ok .and. good
         ! several passes inside every rank's share: the cut must not depend on d_batch beyond round-off
         cmo = res%cmo(:, :, 1)
         opts%ladder%d_batch = 2
         call run_over_ranks(comm, label//"d_batch 2, ", bas, aux, pl, cmo, res%eps(:, 1), opts, topts, la, single, &
                             one_t1, one_t2, refs, good)
         if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: the d_batch 2 case"
         ok = ok .and. good
         ! every rank's d range cut in blocks of 2 d and its rows c in tiles of 3 (trc_rccsd_ladder, `d_block`, `c_tile`):
         ! the same energies, and the (T), which reads b_vv after the iterations, the same too
         opts%ladder%d_block = 2
         opts%ladder%c_tile = 3
         call run_over_ranks(comm, label//"d_block 2, c_tile 3, ", bas, aux, pl, cmo, res%eps(:, 1), opts, topts, la, single, &
                             one_t1, one_t2, refs, good)
         if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: the d_block 2, c_tile 3 case"
         ok = ok .and. good
         opts%ladder%d_block = 0
         opts%ladder%c_tile = 0
         ! the stream forced on (trc_rccsd_stream): the ladder of every rank takes its tiles of (vv|P) from the host copy.
         ! Held to the one-rank resident run at the tolerances above, so it equals the unforced run over these ranks to
         ! 1e-14 (and the (T), which reads b_vv, is still right); `run_over_ranks` also requires that the run says it
         ! streamed. Then with the blocks and tiles cut small.
         opts%vv_stream = 1
         call run_over_ranks(comm, label//"vv stream on, ", bas, aux, pl, cmo, res%eps(:, 1), opts, topts, la, single, &
                             one_t1, one_t2, refs, good)
         if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: the forced (vv|P) stream"
         ok = ok .and. good
         opts%ladder%d_block = 2
         opts%ladder%c_tile = 3
         call run_over_ranks(comm, label//"vv stream on, d_block 2, c_tile 3, ", bas, aux, pl, cmo, res%eps(:, 1), opts, &
                             topts, la, single, one_t1, one_t2, refs, good)
         if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: the forced (vv|P) stream, tiled"
         ok = ok .and. good
         opts%ladder%d_block = 0
         opts%ladder%c_tile = 0
         opts%vv_stream = 0
      end if
      ! the virtual-tiled (T): the tiles of virtuals dealt to the ranks, E(T) against the ijk single-rank number at the
      ! same tolerance as above; then the last rank's device holds only a width-2 plan, so the width the ranks agree on
      ! is that rank's (without the agreement the owner tables differ and tiles are lost or doubled)
      cmo = res%cmo(:, :, 1)
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      topts%device_routine = RCCSD_TRIPLES_DEVICE_VTILE
      topts%verbose = .true.
      call run_over_ranks(comm, label//"vtile, ", bas, aux, pl, cmo, res%eps(:, 1), opts, topts, la, single, one_t1, one_t2, &
                          refs, good)
      if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: the vtile case"
      ok = ok .and. good
      topts%device_free_cap = merge(2147483648_int64 + rccsd_triples_vtile_plan_bytes(no, nv, aux%nao_sph, 2, &
                                                                                        min(24_int64, int(no, int64)* &
                                                                                            (no + 1)*(no + 2)/6)) + 1_int64, &
                                    0_int64, rank == comm%size() - 1)
      call run_over_ranks(comm, label//"vtile, last rank's device holds width 2, ", bas, aux, pl, cmo, res%eps(:, 1), opts, &
                          topts, la, single, one_t1, one_t2, refs, good)
      topts%device_free_cap = 0_int64
      if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: the vtile case with a smaller device on one rank"
      ok = ok .and. good
      ! the vblock (T), one more solve: the properties of `vblock_case`
      good = .true.
      call vblock_case(comm, label, bas, aux, pl, cmo, res%eps(:, 1), opts, la, single, good)
      if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: the vblock case"
      ok = ok .and. good
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine success_case

   subroutine prefix_case(comm, im, ok)
      !! The energy and the largest step after ONE and after TWO iterations (not converged), over the ranks against one
      !! rank, to 1e-14 (header). A follower that works from the previous iteration's amplitudes, or from none, is a
      !! different iteration 1 or 2.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc, rank, k
      logical :: supported, good
      real(dp) :: one(2), gap

      rank = comm%rank()
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      do k = 1, 2
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         opts%max_iterations = k
         one = 0.0_dp
         if (rank == 0) then
            opts%has_comm = .false.
            call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
            one = [state%result%e_ccsd, state%result%step_max]
            call state%release()
            opts%has_comm = .true.
         end if
         call bcast(comm, one, 2, 0)
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         gap = max(abs(state%result%e_ccsd - one(1)), abs(state%result%step_max - one(2)))
         good = all_ranks(comm, gap <= TOL_ONE_RANK_E .and. state%result%iterations == k)
         if (rank == 0) print "(a,i0,a,i0,a,es9.2,a,l1)", "rccsd_mpi: after ", k, " iteration(s) over ", comm%size(), &
            " ranks, max |E_CCSD, step - one rank| ", gap, ": ", good
         ok = ok .and. good
         call state%release()
      end do
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine prefix_case

   subroutine check_restarted(comm, restarts, ok)
      !! The one-rank run of a history that must restart did restart (rank 0 reports; every rank agrees on `ok`)
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: restarts
      logical, intent(inout) :: ok

      if (restarts < 1) then
         if (comm%rank() == 0) print "(a)", "rccsd_mpi: FAILED: the history of 12 did not restart, the restart count is not tested"
         ok = .false.
      end if
   end subroutine check_restarted

   subroutine diis_case(comm, im, ok)
      !! The distributed DIIS against one rank for histories the default run does not take: length 2 (the shortest that
      !! extrapolates), length 3 with the first push at iteration 4, the history on the host ring, and length 1 (no
      !! history: the amplitudes go down every iteration, nothing is distributed), a history of 12 (a real DIIS restart
      !! in the one-rank run, the same on every rank), ranks after the first with OTHER history options (the run uses the
      !! first rank's, else the allreduce of the inner products would have different counts), and a rank without the device
      !! memory for the distributed history (every rank goes back to the first rank's, agreed, and the run matches). Same
      !! iterations, same restarts, E_CCSD and the last step within the one-rank tolerances; `diis_distributed` where the
      !! history has two entries or more and no rank lacked the memory.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      integer, parameter :: NVAR = 12
      integer, parameter :: VAR_SIZE(NVAR) = [2, 3, 6, 1, 12, 6, 6, 6, 6, 6, 6, 6], &
                            VAR_START(NVAR) = [1, 4, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1]
      logical, parameter :: VAR_HOST(NVAR) = [.false., .false., .true., .false., .false., .false., .false., .false., .false., &
                                              .false., .false., .false.]
      !! what is odd about a rank: 0 nothing; 1 the ranks after the first have another history length, first iteration
      !! and host choice of their own (the first rank's are the run's); 2 the last rank has too little device memory for the
      !! distributed DIIS; 3 the first rank has; 4 every rank has just the memory for the whole vector (the setup of
      !! `dd%init` passes) and the segments' staging then does not fit on the ranks with the longest segments (the setup
      !! fails after `dd%init` succeeded: the fallback must release what it built, `dd_memory_case`); 5 the last rank has
      !! the memory for the distributed history and not for its slab of the new t2: every rank gives the slab form up
      !! (`slab_amps` false) and keeps the distributed history, the new t2 whole on the first rank; 6 every rank sets the slab
      !! form up with no donors (`slab_no_donors`: its exchange buffers and a follower's n1, bovp, sm1, sm2 are its own
      !! allocations), and the run must still equal one rank; 7 the FIRST rank has not the memory for its slab: it was made without
      !! W and the whole new t2 (`defer_whole`), every rank gives the slab form up, and the first rank builds them
      !! (`lead_whole`, `whole_enable`) and runs the unsplit update with the distributed history, equal to one rank
      integer, parameter :: VAR_ODD(NVAR) = [0, 0, 0, 0, 0, 1, 2, 3, 4, 5, 6, 7]
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc, rank, k
      logical :: supported, good
      real(dp) :: one(4), gap
      integer :: no, nv
      logical :: fallback

      rank = comm%rank()
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      no = nocc - MOL_NFROZEN(im)
      nv = bas%nao_sph - nocc
      do k = 1, NVAR
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         opts%diis_size = VAR_SIZE(k)
         opts%diis_start = VAR_START(k)
         opts%diis_host = VAR_HOST(k)
         opts%dd_free_cap = 0_int64
         opts%slab_free_cap = 0_int64
         opts%slab_no_donors = VAR_ODD(k) == 6
         if (VAR_SIZE(k) == 12) then
            ! a history this long restarts on water when the iterations go on to a tight energy: stop after 30
            opts%conv_energy = 1.0e-15_dp
            opts%max_iterations = 30
         end if
         one = 0.0_dp
         if (rank == 0) then
            opts%has_comm = .false.
            call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
            one = [state%result%e_ccsd, state%result%step_max, real(state%result%iterations, dp), &
                   real(state%result%diis_restarts, dp)]
            call state%release()
            opts%has_comm = .true.
         end if
         call bcast(comm, one, 4, 0)
         ! restarts really happen in the history of 12 (the check would be 0 = 0 otherwise)
         if (VAR_SIZE(k) == 12) call check_restarted(comm, nint(one(4)), ok)
         if (VAR_ODD(k) == 1 .and. rank > 0) then
            opts%diis_size = 3
            opts%diis_start = 5
            opts%diis_host = .true.
         end if
         if (VAR_ODD(k) == 2 .and. rank == comm%size() - 1) opts%dd_free_cap = 1000_int64
         if (VAR_ODD(k) == 3 .and. rank == 0) opts%dd_free_cap = 1000_int64
         if (VAR_ODD(k) == 5 .and. rank == comm%size() - 1) opts%slab_free_cap = 1000_int64
         if (VAR_ODD(k) == 7 .and. rank == 0) opts%slab_free_cap = 1000_int64
         fallback = .false.
         if (VAR_ODD(k) == 4 .and. comm%size() > 1) then
            call dd_memory_case(comm, no, nv, VAR_SIZE(k), opts%dd_free_cap, fallback, ok)
         end if
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         gap = abs(state%result%e_ccsd - one(1))
         good = (state%result%converged .or. VAR_SIZE(k) == 12) .and. gap <= TOL_ONE_RANK_E .and. state%result%iterations == nint(one(3)) .and. &
                state%result%diis_restarts == nint(one(4)) .and. &
                abs(state%result%step_max - one(2)) <= 1.0e-12_dp .and. &
                (state%result%diis_distributed .eqv. (comm%size() > 1 .and. VAR_SIZE(k) >= 2 .and. &
                                                       (VAR_ODD(k) < 2 .or. VAR_ODD(k) >= 5 .or. &
                                                        (VAR_ODD(k) == 4 .and. .not. fallback)))) .and. &
                (state%result%slab_amps .eqv. (state%result%diis_distributed .and. VAR_ODD(k) /= 5 .and. VAR_ODD(k) /= 7))
         good = all_ranks(comm, good)
         if (rank == 0) print "(a,i0,a,i0,a,l1,a,a,i0,a,es9.2,a,l1)", "rccsd_mpi: DIIS size ", VAR_SIZE(k), " start ", VAR_START(k), &
            " host ", VAR_HOST(k), merge(" (slab, no donors)", "                  ", VAR_ODD(k) == 6), " over ", comm%size(), &
            " ranks: |E_CCSD - one rank| ", gap, ": ", good
         ok = ok .and. good
         call state%release()
      end do
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine diis_case

   subroutine load_sto3g_water(bas, aux, pl, zint, nocc, supported)
      !! `load_molecule`'s water with the STO-3G orbital basis (the cc-pVDZ-RIFIT auxiliary basis, as test/ccsd_grad_support's
      !! STO-3G cases): 7 orbitals, 5 of them occupied
      type(trc_basis_t), intent(out) :: bas, aux
      type(trc_pairlist_t), intent(out) :: pl
      integer, allocatable, intent(out) :: zint(:)
      integer, intent(out) :: nocc
      logical, intent(out) :: supported

      real(dp), allocatable :: at_r(:, :)
      integer :: natm
      type(error_t) :: err

      call read_xyz_bohr(trim(MOL_XYZ(1)), natm, zint, at_r)
      call trc_basis_from_json("basis_sets/sto-3g.json", natm, zint, at_r, bas, err)
      if (err%has_error()) error stop "rccsd_mpi: "//err%get_message()
      call trc_basis_from_json("basis_sets/cc-pvdz-rifit.json", natm, zint, at_r, aux, err)
      if (err%has_error()) error stop "rccsd_mpi: "//err%get_message()
      nocc = sum(zint)/2
      supported = maxval(aux%sh_l) <= DF_LMAX_AUX
      if (.not. supported) return
      call bas%to_device()
      call aux%to_device()
      call pl%build(bas, 1.0e-12_dp)
      call pl%to_device()
   end subroutine load_sto3g_water

   subroutine tiny_case(comm, ok)
      !! Water in STO-3G with the cc-pVDZ-RIFIT auxiliary basis (frozen core 1: o = 4, v = 2): fewer virtuals than the 2 N
      !! blocks of the layout from two ranks on, so some blocks are EMPTY, and from three ranks a rank owns NO column of
      !! the new t2 (nb = 0: it still takes part in the reduce and the transpose, with nothing to hold, and runs no ring rows).
      !! A full solve over the ranks against one rank (E_CCSD to TOL_ONE_RANK_E, the same iterations, the slab form used),
      !! then the slab iteration of `slab_update_case` on its converged state: bitwise pair-exact and the whole update's t2.
      !! A ring-row window run for a rank without columns, a transpose step that waits for a message nobody sends or an upper add
      !! that reads past an empty slab fails or hangs here (ctest has a timeout).
      type(comm_t), intent(in) :: comm
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: solo, multi
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc, rank
      logical :: supported, good
      real(dp) :: one(2), gap

      rank = comm%rank()
      call load_sto3g_water(bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      call converged_options(comm, nocc, MOL_NFROZEN(1), opts)
      one = 0.0_dp
      if (rank == 0) then
         opts%has_comm = .false.
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, solo)
         one = [solo%result%e_ccsd, real(solo%result%iterations, dp)]
         good = solo%result%converged
         call solo%release()
         opts%has_comm = .true.
         if (.not. good) error stop "rccsd_mpi: the one-rank sto-3g run did not converge"
      end if
      call bcast(comm, one, 2, 0)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, multi)
      gap = abs(multi%result%e_ccsd - one(1))
      good = multi%result%converged .and. gap <= TOL_ONE_RANK_E .and. nint(one(2)) == multi%result%iterations .and. &
             (multi%result%slab_amps .eqv. (comm%size() > 1)) .and. (multi%result%diis_distributed .eqv. (comm%size() > 1))
      good = all_ranks(comm, good) .and. same_on_ranks(comm, multi%result%e_ccsd)
      if (rank == 0) print "(a,i0,a,i0,a,es9.2,a,l1)", "rccsd_mpi: sto-3g water, o 4, v ", bas%nao_sph - nocc, ", ranks ", comm%size(), &
         "  |E_CCSD - one rank| ", gap, ": ", good
      ok = ok .and. good
      if (comm%size() > 1) then
         call slab_update_case(comm, multi, la, .false., ok)
         call slab_update_case(comm, multi, la, .true., ok)
      end if
      call multi%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine tiny_case

   subroutine dd_memory_case(comm, no, nv, dsize, cap, fallback, ok)
      !! The memory fallback of the distributed DIIS when `dd%init` SUCCEEDS and the segmented history then fails to
      !! initialise on some rank, the order of the driver's `dd_setup`. The free memory every rank sees is `cap` = the
      !! bytes of the whole packed vector: `dd%init` needs exactly that, and the history on the host ring needs about
      !! 32 bytes per element of the rank's segment (two columns, the two staged segments), more than `cap` where
      !! the segment is above a quarter of the vector. Per rank, then: `dd%init` succeeded, the segmented `init` failed
      !! (or not, by this rank's segment), and after the failure the history owns nothing (the same release the driver
      !! makes) and `dd%release` frees the whole-vector buffer. `fallback` (the same on every rank) is whether any rank failed;
      !! `cap` is returned for the solve that follows. Collective (an agreement on `fallback`), no other MPI call.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: no, nv, dsize
      integer(int64), intent(out) :: cap
      logical, intent(out) :: fallback
      logical, intent(inout) :: ok

      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_ddiis_t) :: dd
      type(trc_rccsd_diis_t) :: diis
      logical :: init_ok, good, failed

      call lay%init(no, nv, comm%size(), init_ok)
      cap = 8_int64*lay%diis_total()
      call device_memory_set_cap(cap)
      call dd%init(comm, no, nv, 1, init_ok)
      good = init_ok
      call diis%init(no, nv, dsize, packed=.true., host=.true., seg_len=dd%seg_len)
      failed = diis%status%has_error()
      ! a failed init leaves the history empty: nothing of it on the device
      if (failed) good = good .and. .not. allocated(diis%se) .and. .not. allocated(diis%sv) .and. .not. allocated(diis%err)
      call diis%release()
      call dd%release()
      good = good .and. .not. allocated(dd%full) .and. .not. allocated(dd%unit) .and. .not. dd%active
      call device_memory_set_cap(0_int64)
      fallback = .not. all_ranks(comm, .not. failed)
      ! the layout: the ranks with a segment of more than a quarter of the vector must fail, so some rank fails over 2 to 4 ranks
      if (comm%size() <= 4) good = good .and. fallback
      good = all_ranks(comm, good)
      if (comm%rank() == 0) print "(a,i0,a,l1,a,l1)", "rccsd_mpi: dd%init passes, the segmented history fails on some rank, over ", &
         comm%size(), " ranks: fallback ", fallback, ", everything released: ", good
      ok = ok .and. good
   end subroutine dd_memory_case

   subroutine iteration_failure_case(comm, state, la, ok)
      !! Case 2d of the header, on the converged `state` of every rank (its integrals and amplitudes)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(inout) :: ok

      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_amps_t) :: newamps
      type(trc_rccsd_ladder_options_t) :: lopts
      type(step_table_t) :: short_table
      integer, allocatable :: lo(:), hi(:)
      integer :: rank, n, no, nv, k, bad_rank
      logical :: good
      real(dp) :: gap

      rank = comm%rank()
      n = comm%size()
      if (n < 2) return
      no = state%ints%no
      nv = state%ints%nv
      lopts%form = RCCSD_LADDER_HALF
      call newamps%init(no, nv)
      allocate (lo(n), hi(n))
      call short_table%init("rccsd", RCCSD_STEP_NAME)
      ! misuse guard: set_share(lead) on an update initialised as a follower is refused through its status
      call upd%init(state%ints, lopts, follower=.true., comm=comm)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi)
      call upd%set_share(comm, .true., lo, hi)
      good = upd%status%has_error() .and. .not. upd%distributed .and. &
             index(upd%status%get_message(), "initialised as a follower") > 0
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2d, set_share(lead) on a follower-initialised update refused: ", good
      ok = ok .and. good
      call upd%release()
      do k = 1, 5
         ! rounds 1 and 2: the last rank, then rank 0, is given a range beyond nv; round 3: every range correct
         bad_rank = merge(n - 1, 0, k == 1)
         call upd%init(state%ints, lopts, follower=rank /= 0, comm=comm)
         call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi)
         if (k < 3) hi(bad_rank + 1) = nv + 7
         if (k == 4) then
            ! the last rank gets nothing: the others share 1..nv by the rule for n - 1 ranks
            call rccsd_share_ranges(no, nv, state%ints%naux, n - 1, lo(1:n - 1), hi(1:n - 1))
            lo(n) = nv + 1
            hi(n) = nv
         end if
         call upd%set_share(comm, rank == 0, lo, hi)
         if (k == 5) then
            if (rank == 0) then
               call upd%step(state%ints, state%amps, newamps, la, short_table)
            else
               call upd%follow(state%ints, state%amps, la, short_table)
            end if
         else if (rank == 0) then
            call upd%step(state%ints, state%amps, newamps, la)
         else
            call upd%follow(state%ints, state%amps, la)
         end if
         if (k == 5) then
            good = upd%agreed_stop .and. upd%status%has_error()
            good = all_ranks(comm, good) .and. has_text(comm, upd%status%get_message(), "no rows for the transfers")
            if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2d, a step table without the transfer rows refused on all ranks: ", good
         else if (k < 3) then
            good = upd%agreed_stop .and. upd%status%has_error()
            good = all_ranks(comm, good) .and. has_text(comm, upd%status%get_message(), "rank "//to_string(bad_rank)// &
                                                        ": trc_rccsd_ladder: the share d")
            if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2d, the share of rank ", bad_rank, &
               " refused inside an iteration, all ranks stopped with its reason: ", good
         else
            good = .not. upd%agreed_stop .and. .not. upd%status%has_error()
            gap = 0.0_dp
            if (rank == 0) then
               call newamps%pull()
               call state%amps%pull()
               gap = max(maxval(abs(newamps%t2 - state%amps%t2)), maxval(abs(newamps%t1 - state%amps%t1)))
               good = good .and. gap < 1.0e-9_dp
            end if
            good = all_ranks(comm, good)
            if (rank == 0) print "(a,i0,a,es9.2,a,l1)", "rccsd_mpi: fail 2d, a healthy iteration over the ranks (case ", k, &
               ": 3 the rule's cut, 4 the last rank's range empty) reproduces the converged amplitudes, max |change| ", gap, ": ", good
         end if
         ok = ok .and. good
         call upd%release()
      end do
      call newamps%release()
   end subroutine iteration_failure_case

   function slab_clean(upd, no, nv, first) result(clean)
      !! True when `upd` holds nothing of the slab form: no slab, no exchange buffer, nothing lent, on a follower none of the
      !! arrays `slab_enable` makes for it (lam, n1, bovp, u, sm1, sm2) and every array that could be lent back in the ladder
      !! scratch and the staging, none of the ring rows' own work arrays; on the first rank its pack1 back at o^2 v^2. A first
      !! rank made with `defer_whole` (`upd%whole` false) holds no W scratch and nothing of Wvoov and Wvovo, keeps its own taut and
      !! lq, and its pack1 is a slab from the start (and `slab_disable` leaves it so)
      type(trc_rccsd_update_t), intent(in) :: upd
      integer, intent(in) :: no, nv
      logical, intent(in) :: first
      logical :: clean

      clean = .not. allocated(upd%t2s) .and. .not. allocated(upd%ex%sbuf) .and. .not. allocated(upd%ex%rbuf) .and. &
              .not. allocated(upd%rows_f1) .and. .not. allocated(upd%rows_p2) .and. .not. allocated(upd%rows_da) .and. &
              .not. allocated(upd%vv_rows) .and. .not. upd%slab_t2 .and. .not. upd%lent .and. .not. upd%ex_lent .and. .not. upd%pack1_cut .and. &
              allocated(upd%ls%ctile) .and. allocated(upd%ls%cbuf) .and. allocated(upd%ls%w2) .and. allocated(upd%ls%gmat) .and. &
              allocated(upd%ls%ovpack) .and. allocated(upd%ls%zmat) .and. allocated(upd%ls%cmat) .and. allocated(upd%xf%stage)
      if (first .and. .not. upd%whole) then
         clean = clean .and. allocated(upd%scr%pack1) .and. .not. allocated(upd%ws%b1) .and. .not. allocated(upd%ws%b2) .and. &
                 .not. allocated(upd%ws%r) .and. .not. allocated(upd%ws%f1) .and. .not. allocated(upd%w%wvoov) .and. &
                 .not. allocated(upd%w%wvovo) .and. allocated(upd%w%woooo) .and. allocated(upd%ls%taut) .and. &
                 allocated(upd%scr%lq)
         if (clean) clean = size(upd%scr%pack1, kind=int64) == int(no, int64)*no*nv*upd%slab%ncol .and. &
                            size(upd%ls%taut, kind=int64) == int(no, int64)*no*nv*nv .and. &
                            size(upd%scr%lq, kind=int64) == int(no, int64)*no*nv*upd%slab%ncol
      else if (first) then
         clean = clean .and. allocated(upd%scr%pack1) .and. allocated(upd%ws%b1) .and. allocated(upd%ws%b2) .and. &
                 allocated(upd%ws%r)
         if (clean) clean = size(upd%scr%pack1, kind=int64) == int(no, int64)*no*nv*nv
      else
         clean = clean .and. .not. allocated(upd%scr%lam) .and. .not. allocated(upd%scr%n1) .and. &
                 .not. allocated(upd%scr%bovp) .and. .not. allocated(upd%scr%u) .and. .not. allocated(upd%sm1) .and. &
                 .not. allocated(upd%sm2) .and. allocated(upd%ls%taut)
      end if
   end function slab_clean

   function slab_holds(upd, no, nv, naux, first, extra) result(good)
      !! After `slab_enable`: the slab has the size of the columns, each array that has a donor is not allocated and each that
      !! has none is (the lend is real, and nothing else is held), the first rank's pack1 is a slab. `extra` is the bytes held
      !! besides the slab: the raw rows of b_vv (`vv_rows`, v ncol naux on every rank with columns), a follower's own lam, n1, bovp, u, sm1, sm2 and exchange buffers that no idle array lent. It is
      !! also required to equal the ledger of the module header of trc_rccsd_update (the sizes of exactly the arrays that
      !! have no donor, from o, v, naux and the exchange buffers' lengths, not from what is allocated) and not to exceed the
      !! most any rank could hold (every one of them allocated)
      type(trc_rccsd_update_t), intent(in) :: upd
      integer, intent(in) :: no, nv
      integer(int64), intent(in) :: naux
      logical, intent(in) :: first
      real(dp), intent(out) :: extra
      logical :: good
      integer(int64) :: o3v, ovn, want, nf1, nr, np1, np2

      good = allocated(upd%t2s)
      if (good) good = size(upd%t2s, kind=int64) == int(no, int64)*no*nv*upd%slab%ncol
      good = good .and. (upd%exdonor(1) == 0 .eqv. allocated(upd%ex%sbuf)) .and. &
             (upd%exdonor(2) == 0 .eqv. allocated(upd%ex%rbuf))
      o3v = int(no, int64)*no*no*nv
      ovn = int(no, int64)*nv*naux
      want = 0_int64
      if (upd%exdonor(1) == 0) want = want + upd%ex%sbuf_len
      if (upd%exdonor(2) == 0) want = want + upd%ex%rbuf_len
      ! the ring rows' work arrays (`slab_window`): f1 lives in n1p, p2 in n1, da and xa in lad%h, each while it is large enough,
      ! otherwise the rank owns it; the sizes are the work routine's own
      nf1 = 0_int64
      nr = 0_int64
      np2 = 0_int64
      if (upd%slab%ncol > 0) call rccsd_w_wring_rows_sizes(no, nv, int(naux), upd%slab%ncol, nf1, nr, np1, np2)
      good = good .and. (nf1 > ovn .eqv. allocated(upd%rows_f1)) .and. (np2 > ovn .eqv. allocated(upd%rows_p2)) .and. &
             (2*upd%slab%ncol > nv .eqv. allocated(upd%rows_da))
      if (nf1 > ovn) want = want + nf1
      if (np2 > ovn) want = want + np2
      if (2*upd%slab%ncol > nv) want = want + 2_int64*nr
      ! the raw rows of b_vv of the own virtuals, v ncol naux (`vv_rows`), on every rank with columns
      good = good .and. (upd%slab%ncol > 0 .eqv. allocated(upd%vv_rows))
      if (allocated(upd%vv_rows)) good = good .and. size(upd%vv_rows, kind=int64) == int(nv, int64)*upd%slab%ncol*naux
      if (upd%slab%ncol > 0) want = want + int(nv, int64)*upd%slab%ncol*naux
      if (.not. first) then
         want = want + naux
         if (upd%donor(4) == 0) want = want + o3v
         if (upd%sdonor(1) == 0) want = want + ovn
         if (upd%sdonor(2) == 0) want = want + ovn
         if (.not. upd%sm_alias) want = want + 2_int64*o3v
      end if
      extra = 0.0_dp
      if (allocated(upd%rows_f1)) extra = extra + 8.0_dp*size(upd%rows_f1, kind=int64)
      if (allocated(upd%rows_p2)) extra = extra + 8.0_dp*size(upd%rows_p2, kind=int64)
      if (allocated(upd%rows_da)) extra = extra + 8.0_dp*size(upd%rows_da, kind=int64)
      if (allocated(upd%vv_rows)) extra = extra + 8.0_dp*size(upd%vv_rows, kind=int64)
      if (allocated(upd%ex%sbuf)) extra = extra + 8.0_dp*size(upd%ex%sbuf, kind=int64)
      if (allocated(upd%ex%rbuf)) extra = extra + 8.0_dp*size(upd%ex%rbuf, kind=int64)
      if (first) then
         ! pack1 is a slab either way: cut by `slab_enable` (whole), or made one by `init` (deferred, nothing to cut)
         good = good .and. allocated(upd%scr%pack1) .and. (upd%pack1_cut .eqv. upd%whole)
         if (good) good = size(upd%scr%pack1, kind=int64) == int(no, int64)*no*nv*upd%slab%ncol
         good = good .and. nint(extra, int64) == 8_int64*want
         return
      end if
      good = good .and. (upd%donor(4) == 0 .eqv. allocated(upd%scr%lam)) .and. (upd%sdonor(1) == 0 .eqv. allocated(upd%scr%n1)) &
             .and. (upd%sdonor(2) == 0 .eqv. allocated(upd%scr%bovp)) .and. allocated(upd%scr%u) .and. &
             (upd%sm_alias .eqv. .not. allocated(upd%sm1)) .and. (upd%sm_alias .eqv. .not. allocated(upd%sm2))
      if (allocated(upd%scr%lam)) extra = extra + 8.0_dp*size(upd%scr%lam, kind=int64)
      if (allocated(upd%scr%n1)) extra = extra + 8.0_dp*size(upd%scr%n1, kind=int64)
      if (allocated(upd%scr%bovp)) extra = extra + 8.0_dp*size(upd%scr%bovp, kind=int64)
      if (allocated(upd%scr%u)) extra = extra + 8.0_dp*size(upd%scr%u, kind=int64)
      if (allocated(upd%sm1)) extra = extra + 8.0_dp*size(upd%sm1, kind=int64)
      if (allocated(upd%sm2)) extra = extra + 8.0_dp*size(upd%sm2, kind=int64)
      good = good .and. nint(extra, int64) == 8_int64*want
   end function slab_holds

   subroutine slab_update_case(comm, state, la, defer, ok)
      !! One iteration over the ranks in the SLAB form (trc_rccsd_slab; `slab_enable`, `slab_commit`, then `step` on rank 0 and
      !! `follow` on the others), from the converged `state` of every rank: the ranks' slabs of the new t2, put together
      !! (the columns are disjoint, so the sum is exact), must be
      !!   - BITWISE pair-exact, t2n(i,j,a,b) == t2n(j,i,b,a), on every rank: the owner of b and the owner of a add the same
      !!     two numbers (the ladder reduced onto its owners, the ring rows each rank adds to its own S, the transpose exchange);
      !!   - the new t2 of the whole update on rank 0 (no communicator), and the new t1, to 1e-13.
      !! A transpose that lost one off-diagonal block, a ring row added at the wrong place of S, or a ladder column summed onto the
      !! wrong rank fails the first and the second.
      !! With `defer` rank 0 is made as the driver makes it for a run that tries the slab form (`defer_whole`: no W scratch,
      !! Woooo alone of W, taut and lq its own, pack1 a slab) and is given the t1-only `newamps` the driver gives it; the ledger
      !! of what it holds, the step and the slabs are checked all the same.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(in) :: defer
      logical, intent(inout) :: ok

      type(trc_rccsd_update_t) :: upd, ref
      type(trc_rccsd_amps_t) :: newamps, whole
      type(trc_rccsd_ladder_options_t) :: lopts
      integer, allocatable :: lo(:), hi(:)
      real(dp), allocatable :: full(:, :, :, :), flat(:)
      integer :: rank, n, no, nv, nb, bl, b, i, j, a, nbad
      logical :: good, enabled
      real(dp) :: gap, gap1
      real(dp) :: extra

      rank = comm%rank()
      n = comm%size()
      if (n < 2) return
      no = state%ints%no
      nv = state%ints%nv
      lopts%form = RCCSD_LADDER_HALF
      allocate (lo(n), hi(n))
      call upd%init(state%ints, lopts, follower=rank /= 0, comm=comm, defer_whole=defer)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi)
      call upd%set_share(comm, rank == 0, lo, hi)
      ! a rank without the device memory for its slabs refuses (the last one, a test-hook cap on it alone): `slab_enable` says so
      ! there and only there, and `slab_disable` leaves nothing allocated, which is what the driver's agreed fallback runs
      if (rank == n - 1) call device_memory_set_cap(1000_int64)
      call upd%slab_enable(state%ints, enabled)
      call device_memory_set_cap(0_int64)
      good = enabled .eqv. (rank /= n - 1)
      if (rank == n - 1) good = good .and. upd%status%has_error()
      good = all_ranks(comm, good .and. (all_ranks(comm, enabled) .eqv. .false.))
      call upd%slab_disable()
      good = good .and. slab_clean(upd, no, nv, rank == 0)
      good = all_ranks(comm, good)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2j, a rank without the memory for its slabs refuses, nothing is left allocated: ", good
      ok = ok .and. good
      ! enabled on every rank: a follower holds the one slab of its own and what has no donor; `slab_disable` then frees every
      ! array `slab_enable` made (the slab, the exchange buffers, lam, n1, bovp, u, sm1, sm2) and gives the first rank its
      ! pack1 back, and the ladder scratch the donors lent
      call upd%slab_enable(state%ints, enabled)
      good = all_ranks(comm, enabled)
      if (.not. good) then
         if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2j, the slab form could not be enabled: ", good
         ok = .false.
         call upd%release()
         return
      end if
      good = slab_holds(upd, no, nv, int(state%ints%naux, int64), rank == 0, extra)
      good = all_ranks(comm, good)
      call allreduce(comm, extra, op=MPI_MAX)
      if (rank == 0) print "(a,i0,a,i0,a,l1)", "rccsd_mpi: fail 2j, the slab form holds ", nint(extra, int64), " bytes besides the slab of ", &
         8*no*no*nv*upd%slab%ncol, " on the rank with the most: only what no idle array lent, ", good
      ok = ok .and. good
      call upd%slab_disable()
      good = all_ranks(comm, slab_clean(upd, no, nv, rank == 0))
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2j, slab_disable frees every array slab_enable made and returns the donors: ", good
      ok = ok .and. good
      ! the same with no donors (the test hook): the exchange buffers, and a follower's n1, bovp, sm1, sm2 are allocated by this
      ! rank (`alloc_ex_own`, `alloc_follower_slab`), held exactly as the ledger says, and `slab_disable` frees them
      call upd%slab_enable(state%ints, enabled, no_donors=.true.)
      good = all_ranks(comm, enabled)
      if (good) then
         good = all(upd%exdonor == 0) .and. allocated(upd%ex%sbuf) .and. allocated(upd%ex%rbuf) .and. .not. upd%sm_alias
         if (rank /= 0) good = good .and. all(upd%sdonor == 0) .and. allocated(upd%sm1) .and. allocated(upd%sm2) .and. &
                               allocated(upd%scr%n1) .and. allocated(upd%scr%bovp)
         good = good .and. slab_holds(upd, no, nv, int(state%ints%naux, int64), rank == 0, extra)
         good = all_ranks(comm, good)
         call allreduce(comm, extra, op=MPI_MAX)
         if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2j, with no donors every exchange buffer and a follower's n1, bovp, sm1, sm2 &
            &are its own, ", nint(extra, int64), " bytes besides the slab on the rank with the most, as the ledger says: ", good
      end if
      ! on every path, also when it was enabled on some ranks only: t2s must not stay allocated for the next `slab_enable`
      call upd%slab_disable()
      good = good .and. all_ranks(comm, slab_clean(upd, no, nv, rank == 0))
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2j, the no-donor slab form is enabled, held as the ledger says, and freed: ", good
      ok = ok .and. good
      ! init(lend=.false.): nothing is lent, so a follower has no donor for lam either and fills its own (alloc_front(4) and
      ! rccsd_inter_pack_lam); the ledger must hold for it as for the others
      call upd%release()
      call upd%init(state%ints, lopts, follower=rank /= 0, comm=comm, lend=.false., defer_whole=defer)
      call upd%set_share(comm, rank == 0, lo, hi)
      call upd%slab_enable(state%ints, enabled)
      good = all_ranks(comm, enabled)
      if (good) then
         good = all(upd%exdonor == 0) .and. .not. upd%sm_alias
         if (rank /= 0) good = good .and. upd%donor(4) == 0 .and. allocated(upd%scr%lam) .and. all(upd%sdonor == 0)
         good = good .and. slab_holds(upd, no, nv, int(state%ints%naux, int64), rank == 0, extra)
         good = all_ranks(comm, good)
      end if
      call upd%slab_disable()
      good = good .and. all_ranks(comm, slab_clean(upd, no, nv, rank == 0))
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2j, init(lend=.false.): the slab form owns every array including a follower's lam, as the ledger says, and frees them: ", good
      ok = ok .and. good
      call upd%release()
      call upd%init(state%ints, lopts, follower=rank /= 0, comm=comm, defer_whole=defer)
      call upd%set_share(comm, rank == 0, lo, hi)
      call upd%slab_enable(state%ints, enabled)
      good = all_ranks(comm, enabled)
      if (.not. good) then
         if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2j, the slab form could not be enabled again: ", good
         ok = .false.
         call upd%release()
         return
      end if
      call upd%slab_commit()
      ! the ranges the driver runs the slab form with (trc_rccsd_share, `rows`)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi, rows=.true.)
      call upd%set_ranges(lo, hi)
      if (rank == 0) then
         call newamps%init(no, nv, t1_only=defer)
         call upd%step(state%ints, state%amps, newamps, la)
      else
         call upd%follow(state%ints, state%amps, la)
      end if
      good = .not. upd%agreed_stop .and. .not. upd%status%has_error()
      ! this rank's columns of the new t2 into the whole array, summed over the ranks
      allocate (full(no, no, nv, nv))
      full = 0.0_dp
      nb = upd%slab%ncol
      !$acc update self(upd%t2s)
      do bl = 1, nb
         full(:, :, :, upd%slab%global(bl)) = upd%t2s(:, :, :, bl)
      end do
      flat = reshape(full, [size(full)])
      call rccsd_mpi_sum(comm, flat)
      full = reshape(flat, shape(full))
      nbad = 0
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  if (full(i, j, a, b) /= full(j, i, b, a)) nbad = nbad + 1
               end do
            end do
         end do
      end do
      good = good .and. nbad == 0
      gap = 0.0_dp
      gap1 = 0.0_dp
      if (rank == 0) then
         call ref%init(state%ints, lopts)
         call whole%init(no, nv)
         call ref%step(state%ints, state%amps, whole, la)
         call whole%pull()
         call newamps%pull()
         gap = maxval(abs(full - whole%t2))
         gap1 = maxval(abs(newamps%t1 - whole%t1))
         good = good .and. gap < 1.0e-13_dp .and. gap1 < 1.0e-13_dp
         call whole%release()
         call ref%release()
         call newamps%release()
      end if
      good = all_ranks(comm, good)
      call allreduce(comm, gap, op=MPI_MAX)
      if (rank == 0) print "(a,i0,a,es9.2,a,es9.2,a,l1)", "rccsd_mpi: fail 2j, the new t2 as slabs over ", n, &
         " ranks: max |t2 - the whole update's| ", gap, ", |t1 ...| ", gap1, ", bitwise pair-exact on every rank: ", good
      ok = ok .and. good
      call upd%release()
   end subroutine slab_update_case

   subroutine slab_twice_case(comm, state, la, lend, defer, bt, ok)
      !! TWO iterations in a row of the slab form from the same amplitudes, each compared with the whole update on rank 0 (no
      !! communicator), as `slab_update_case` does for one. With `lend` false no rank lends an array, so a follower's scr%lq is
      !! its OWN array: the slab window uses it as a work array and the next iteration's partial Foo, Fvv, Fov read it again
      !! (`rccsd_inter_part`), so the second iteration is right only if lq was refilled from lov after the window. With `lend`
      !! true lq is lent and refilled by `lend_front`. With `defer` rank 0 is the first rank of a run that tries the slab form (`defer_whole`,
      !! a t1-only `newamps`): its lq is its own array too, the window writes over it, and `step_front_dist` must refill it for the
      !! second iteration. Tolerances as `slab_update_case`.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(in) :: lend, defer, bt
      logical, intent(inout) :: ok

      type(trc_rccsd_update_t) :: upd, ref
      type(trc_rccsd_amps_t) :: newamps, whole
      type(trc_rccsd_ladder_options_t) :: lopts
      integer, allocatable :: lo(:), hi(:)
      real(dp), allocatable :: full(:, :, :, :), flat(:)
      integer :: rank, n, no, nv, bl, it
      logical :: good, enabled
      real(dp) :: gap(2), gap1(2)

      rank = comm%rank()
      n = comm%size()
      if (n < 2) return
      no = state%ints%no
      nv = state%ints%nv
      lopts%form = RCCSD_LADDER_HALF
      ! a genuinely tiled ladder (blocks of 2 d, tiles of 3 rows c, so ctile and btd both fill and refill): the slab window
      ! must read b_vv whatever the ladder does with its own copies of its rows
      if (bt) then
         lopts%d_block = 2
         lopts%c_tile = 3
      end if
      allocate (lo(n), hi(n))
      call upd%init(state%ints, lopts, follower=rank /= 0, comm=comm, lend=lend, defer_whole=defer)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi)
      call upd%set_share(comm, rank == 0, lo, hi)
      call upd%slab_enable(state%ints, enabled)
      good = all_ranks(comm, enabled)
      if (.not. good) then
         if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2j2, the slab form could not be enabled: ", good
         ok = .false.
         call upd%release()
         return
      end if
      call upd%slab_commit()
      ! the ranges the driver runs the slab form with (trc_rccsd_share, `rows`)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi, rows=.true.)
      call upd%set_ranges(lo, hi)
      gap = 0.0_dp
      gap1 = 0.0_dp
      if (rank == 0) then
         call newamps%init(no, nv, t1_only=defer)
         call ref%init(state%ints, lopts)
         call whole%init(no, nv)
         call ref%step(state%ints, state%amps, whole, la)
         call whole%pull()
      end if
      good = .true.
      allocate (full(no, no, nv, nv))
      do it = 1, 2
         if (rank == 0) then
            call upd%step(state%ints, state%amps, newamps, la)
         else
            call upd%follow(state%ints, state%amps, la)
         end if
         good = good .and. .not. upd%agreed_stop .and. .not. upd%status%has_error()
         full = 0.0_dp
         !$acc update self(upd%t2s)
         do bl = 1, upd%slab%ncol
            full(:, :, :, upd%slab%global(bl)) = upd%t2s(:, :, :, bl)
         end do
         flat = reshape(full, [size(full)])
         call rccsd_mpi_sum(comm, flat)
         full = reshape(flat, shape(full))
         if (rank == 0) then
            call newamps%pull()
            gap(it) = maxval(abs(full - whole%t2))
            gap1(it) = maxval(abs(newamps%t1 - whole%t1))
            good = good .and. gap(it) < 1.0e-13_dp .and. gap1(it) < 1.0e-13_dp
         end if
      end do
      if (rank == 0) then
         call whole%release()
         call ref%release()
         call newamps%release()
      end if
      good = all_ranks(comm, good)
      call allreduce(comm, gap, op=MPI_MAX)
      if (rank == 0) print "(a,l1,a,l1,a,i0,a,es9.2,a,es9.2,a,l1)", "rccsd_mpi: fail 2j2, two slab iterations in a row, d_block 2 ", bt, ", lend ", lend, &
         ", ", n, " ranks: max |t2 - the whole update's| ", gap(1), " then ", gap(2), ", both within 1e-13: ", good
      ok = ok .and. good
      call upd%release()
   end subroutine slab_twice_case

   subroutine whole_fallback_case(comm, state, la, ok)
      !! The first rank made with `defer_whole` where the slab form does not run (case 2k), on the converged `state` of every
      !! rank, in the order of the driver's fallback. Required:
      !!   - a cap on rank 0 of one byte below the W scratch's request (3 o^2 v^2 + max(o, v) o naux doubles) still lets the slab
      !!     form be enabled on every rank (its need is a slab and a few arrays), which the whole form could not be: the cap sits
      !!     between the two needs;
      !!   - `whole_enable` under that cap REFUSES on rank 0 and frees everything the update held (nothing mapped, no stamp), and
      !!     the agreement every rank then makes (`rccsd_mpi_agree_text`, the call of the driver's `agree_refusal`) gives every
      !!     rank rank 0's reason, none is left waiting;
      !!   - without the cap, after the slab form was enabled and disabled, `whole_enable` gives the state a non-deferred `init`
      !!     gives (W scratch and the whole W allocated, pack1 at o^2 v^2, taut and lq lent out of W's again), and the step that
      !!     follows, with the whole new t2 on rank 0 and the other ranks' unsplit partial ladders, is the one-rank update's, to
      !!     1e-13 as the slab cases.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(inout) :: ok

      type(trc_rccsd_update_t) :: upd, ref
      type(trc_rccsd_amps_t) :: newamps, whole
      type(trc_rccsd_ladder_options_t) :: lopts
      character(len=RCCSD_MPI_TEXT_LEN) :: text
      integer, allocatable :: lo(:), hi(:)
      integer :: rank, n, no, nv
      integer(int64) :: u, cap
      logical :: good, enabled, wok, anyone
      real(dp) :: gap, gap1

      rank = comm%rank()
      n = comm%size()
      if (n < 2) return
      no = state%ints%no
      nv = state%ints%nv
      lopts%form = RCCSD_LADDER_HALF
      allocate (lo(n), hi(n))
      u = int(no, int64)*no*nv*nv
      cap = 8_int64*(3_int64*u + int(max(no, nv), int64)*no*state%ints%naux) - 1_int64
      call upd%init(state%ints, lopts, follower=rank /= 0, comm=comm, defer_whole=.true.)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi)
      call upd%set_share(comm, rank == 0, lo, hi)
      good = rank /= 0 .or. (.not. upd%whole .and. slab_clean(upd, no, nv, .true.))
      if (rank == 0) call device_memory_set_cap(cap)
      call upd%slab_enable(state%ints, enabled)
      call device_memory_set_cap(0_int64)
      good = all_ranks(comm, good .and. enabled)
      call upd%slab_disable()
      good = all_ranks(comm, good .and. slab_clean(upd, no, nv, rank == 0))
      if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2k, the first rank made with defer_whole is slab-clean, and a cap of ", cap, &
         " bytes (one below the W scratch) still lets the slab form be enabled: ", good
      ok = ok .and. good
      ! the whole form under the same cap: refused on rank 0, everything freed, every rank hears rank 0's reason
      wok = .true.
      text = ""
      if (rank == 0) then
         call device_memory_set_cap(cap)
         call upd%whole_enable(state%ints, wok)
         call device_memory_set_cap(0_int64)
         if (.not. wok) text = "rank 0: "//upd%status%get_message()
      end if
      anyone = rccsd_mpi_agree_text(comm, text, .not. wok)
      good = anyone .and. index(text, "rank 0: trc_rccsd_w: the W scratch") == 1
      if (rank == 0) good = good .and. .not. wok .and. upd%stamp == 0 .and. .not. allocated(upd%scr%lov) .and. &
                            .not. allocated(upd%w%woooo) .and. .not. allocated(upd%ws%b1) .and. .not. allocated(upd%ls%taut) .and. &
                            .not. allocated(upd%ls%ctile) .and. .not. allocated(upd%lad%h) .and. .not. allocated(upd%inter%tau)
      good = all_ranks(comm, good)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2k, whole_enable under that cap refuses on rank 0 with everything freed, and every "// &
         "rank hears its reason: ", good
      ok = ok .and. good
      call upd%release()
      ! the fallback that works: slab form enabled, given up (agreed in the driver), whole_enable, then a step
      call upd%init(state%ints, lopts, follower=rank /= 0, comm=comm, defer_whole=.true.)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi)
      call upd%set_share(comm, rank == 0, lo, hi)
      call upd%slab_enable(state%ints, enabled)
      good = all_ranks(comm, enabled)
      call upd%slab_disable()
      wok = .true.
      if (rank == 0) call upd%whole_enable(state%ints, wok)
      good = good .and. wok
      if (rank == 0) good = good .and. upd%whole .and. allocated(upd%ws%b1) .and. allocated(upd%ws%f1) .and. &
                            allocated(upd%w%wvoov) .and. allocated(upd%w%wvovo) .and. .not. allocated(upd%scr%lq) .and. &
                            .not. allocated(upd%ls%taut) .and. slab_clean(upd, no, nv, .true.)
      good = all_ranks(comm, good)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2k, the slab form given up and whole_enable made: the state of a non-deferred init: ", good
      ok = ok .and. good
      if (.not. good) then
         call upd%release()
         return
      end if
      gap = 0.0_dp
      gap1 = 0.0_dp
      if (rank == 0) then
         call newamps%init(no, nv)
         call upd%step(state%ints, state%amps, newamps, la)
      else
         call upd%follow(state%ints, state%amps, la)
      end if
      good = .not. upd%agreed_stop .and. .not. upd%status%has_error()
      if (rank == 0) then
         call ref%init(state%ints, lopts)
         call whole%init(no, nv)
         call ref%step(state%ints, state%amps, whole, la)
         call whole%pull()
         call newamps%pull()
         gap = maxval(abs(newamps%t2 - whole%t2))
         gap1 = maxval(abs(newamps%t1 - whole%t1))
         good = good .and. gap < 1.0e-13_dp .and. gap1 < 1.0e-13_dp
         call whole%release()
         call ref%release()
         call newamps%release()
      end if
      good = all_ranks(comm, good)
      call allreduce(comm, gap, op=MPI_MAX)
      if (rank == 0) print "(a,i0,a,es9.2,a,es9.2,a,l1)", "rccsd_mpi: fail 2k, the step after whole_enable over ", n, &
         " ranks: max |t2 - the whole update's| ", gap, ", |t1 ...| ", gap1, ": ", good
      ok = ok .and. good
      call upd%release()
   end subroutine whole_fallback_case

   subroutine dist_amps_case(comm, state, la, ok)
      !! The amplitudes of iteration 1 to the ranks that need them (`rccsd_dist_amps`), on the converged `state` of every rank:
      !! rank 0 holds them, the others start from zeros, and the LAST rank is given an EMPTY ladder range by a hand-set
      !! table, so it takes part in the transfer only because it owns virtuals d (the partial sums of the intermediates read
      !! the whole t2 on every rank that owns some). Every rank must hold rank 0's t2 and t1 afterwards: a rank left out by
      !! the empty range alone would keep zeros, and the partial sums of its virtuals would be missing from the run.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(inout) :: ok

      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_amps_t) :: got
      type(trc_rccsd_ddiis_t) :: dd
      type(trc_rccsd_ladder_options_t) :: lopts
      type(step_table_t) :: table
      integer, allocatable :: lo(:), hi(:)
      integer :: rank, n, no, nv
      logical :: good
      real(dp) :: gap

      rank = comm%rank()
      n = comm%size()
      if (n < 2) return
      no = state%ints%no
      nv = state%ints%nv
      lopts%form = RCCSD_LADDER_HALF
      allocate (lo(n), hi(n))
      call table%init("rccsd", RCCSD_MULTI_STEP_NAME)
      call upd%init(state%ints, lopts, follower=rank /= 0, comm=comm)
      call rccsd_share_ranges(no, nv, state%ints%naux, n - 1, lo(1:n - 1), hi(1:n - 1))
      lo(n) = nv + 1
      hi(n) = nv
      call upd%set_share(comm, rank == 0, lo, hi)
      call got%init(no, nv)
      if (rank == 0) then
         call state%amps%pull()
         got%t1 = state%amps%t1
         got%t2 = state%amps%t2
         call got%push()
      end if
      call rccsd_dist_amps(comm, rank == 0, 1, upd, got, la, table, dd)
      call got%pull()
      call state%amps%pull()
      gap = max(maxval(abs(got%t2 - state%amps%t2)), maxval(abs(got%t1 - state%amps%t1)))
      good = all_ranks(comm, gap < 1.0e-12_dp .and. .not. upd%status%has_error())
      call allreduce(comm, gap, op=MPI_MAX)
      if (rank == 0) print "(a,es9.2,a,l1)", "rccsd_mpi: fail 2i, the last rank (empty ladder range, owns virtuals) is sent the "// &
         "amplitudes: max |difference to rank 0's| over the ranks ", gap, ": ", good
      ok = ok .and. good
      call got%release()
      call upd%release()
   end subroutine dist_amps_case

   subroutine skew_start_case(comm, im, ok)
      !! A start whose t2 is NOT pair-symmetric: the whole run takes the general path (full arrays on the wire, two
      !! contractions per pass). Over the ranks it must reach the one-rank energy and iteration count of the same start.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: solo, multi
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc, rank, no, nv
      logical :: supported, good
      real(dp) :: e1(2), gap

      rank = comm%rank()
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      no = nocc - MOL_NFROZEN(im)
      nv = bas%nao_sph - nocc
      e1 = 0.0_dp
      if (rank == 0) then
         opts%has_comm = .false.
         call skew_amps(solo, no, nv)
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, solo)
         e1 = [solo%result%e_ccsd, real(solo%result%iterations, dp)]
         call solo%release()
         opts%has_comm = .true.
      end if
      call bcast(comm, e1, 2, 0)
      call skew_amps(multi, no, nv)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, multi)
      gap = abs(multi%result%e_ccsd - e1(1))
      ! the packed history needs the pair symmetry: a start without it keeps the whole history on the first rank
      good = multi%result%converged .and. gap <= TOL_ONE_RANK_E .and. nint(e1(2)) == multi%result%iterations .and. &
             .not. multi%result%diis_distributed
      good = all_ranks(comm, good) .and. same_on_ranks(comm, multi%result%e_ccsd)
      if (rank == 0) print "(a,i0,a,es9.2,a,l1)", "rccsd_mpi: non-symmetric start, "//trim(MOL_LABEL(im))//", ranks ", comm%size(), &
         "  |E_CCSD - one rank| ", gap, ": ", good
      ok = ok .and. good
      call multi%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine skew_start_case

   subroutine skew_amps(state, no, nv)
      !! A start with t1 = 0 and a t2 that has no pair symmetry (check_rccsd_run's)
      type(trc_rccsd_state_t), intent(inout) :: state
      integer, intent(in) :: no, nv

      integer :: i, j, a, b

      call state%amps%init(no, nv)
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  state%amps%t2(i, j, a, b) = 1.0e-2_dp*sin(real(i + 2*j + 3*a + 5*b, dp))
               end do
            end do
         end do
      end do
      state%use_start = .true.
   end subroutine skew_amps

   subroutine stream_place_case(comm, im, ok)
      !! Where (vv|P) goes in a streamed run (the driver's `shared_decide`, `stream_place`, `vv_settle`), the rows of the decision
      !! table, each over the private copy (`vv_shared` -1) and the node's shared window (+1, forced):
      !!   fits, no slab form (DIIS 1)   mapped before the setups, the unforced energy (E_CCSD to TOL_ONE_RANK_E); the window of
      !!                                 a forced shared run is built, copied out and closed before the setups
      !!   not fit, slab form            the slab form runs on the rows of the host copy, the same energy; private: no array
      !!                                 on the device; shared (several ranks): the window stays open through the run and no rank
      !!                                 has a private b_vv afterwards. One rank has no slab form: refused with the reason
      !!   not fit, no slab form         every rank refuses with the reason, the same text, the state empty
      !!   auto, not fit, several ranks  shared exactly when some node has more than one rank (all of them here)
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: plain, state
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc, nranks, m, mode
      logical :: supported, good
      character(len=20) :: tag

      nranks = comm%size()
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      do m = 1, 2
         mode = merge(-1, 1, m == 1)
         tag = merge("private, ", "shared,  ", m == 1)
         ! fits, no slab form: DIIS length 1
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         opts%diis_size = 1
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, plain)
         opts%vv_stream = 1
         opts%vv_shared = mode
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = plain%result%converged .and. state%result%converged .and. state%result%vv_streamed .and. &
                .not. state%result%vv_unmapped .and. abs(state%result%e_ccsd - plain%result%e_ccsd) <= TOL_ONE_RANK_E .and. &
                (state%result%vv_shared .eqv. (mode > 0)) .and. .not. state%ints%vv_store%is_open() .and. &
                allocated(state%ints%b_vv)
         good = all_ranks(comm, good)
         if (comm%rank() == 0) print "(2a,l1)", "rccsd_mpi: stream place, "//trim(tag), "it fits and there is no slab form (DIIS 1): "// &
            "mapped before the setups, the unforced energy: ", good
         ok = ok .and. good
         call plain%release()
         call state%release()
         ! does not fit, slab form: the rows from the host copy, the same energy as the run that has it mapped
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, plain)
         opts%vv_stream = 1
         opts%vv_shared = mode
         opts%vv_free_cap = 1000_int64
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         if (nranks > 1) then
            good = state%result%converged .and. state%result%vv_unmapped .and. state%result%vv_streamed .and. &
                   abs(state%result%e_ccsd - plain%result%e_ccsd) <= TOL_ONE_RANK_E .and. &
                   (state%result%vv_shared .eqv. (mode > 0))
            ! the window stays open through the run and no rank holds a private copy of (vv|P) (a private run holds its own)
            if (mode > 0) good = good .and. state%ints%vv_store%is_open() .and. .not. allocated(state%ints%b_vv)
            if (mode < 0) good = good .and. allocated(state%ints%b_vv) .and. .not. state%ints%vv_store%is_open()
         else
            good = state%result%refused .and. index(state%result%message, "does not fit on the device and the slab form is "// &
                                                    "not available") > 0 .and. .not. state%ints%vv_store%is_open()
         end if
         good = all_ranks(comm, good)
         if (comm%rank() == 0) print "(2a,l1)", "rccsd_mpi: stream place, "//trim(tag), "it does not fit: the slab form runs on the "// &
            "host rows, the window open and no private copy where shared (one rank: refused with the reason): ", good
         ok = ok .and. good
         if (m == 2 .and. nranks > 1) call shared_triples_case(comm, state, plain, ok)
         call plain%release()
         call state%release()
         ! does not fit, no slab form: refused on every rank, with the reason, whichever the copy
         opts%diis_size = 1
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = state%result%refused .and. .not. state%result%converged .and. state%ints%stamp == 0 .and. &
                .not. state%ints%vv_store%is_open()
         good = all_ranks(comm, good) .and. has_text(comm, state%result%message, "does not fit on the device and the slab "// &
                                                     "form is not available")
         if (nranks == 1) then
            good = good .and. has_text(comm, state%result%message, "one rank has no slab form")
         else
            good = good .and. has_text(comm, state%result%message, "needs the pair-symmetric tau")
         end if
         if (comm%rank() == 0) print "(2a,l1)", "rccsd_mpi: stream place, "//trim(tag), "it does not fit and there is no slab form: "// &
            "refused on every rank with the reason, the window closed: ", good
         ok = ok .and. good
         call state%release()
      end do
      ! auto, not fitting: shared exactly over several ranks (they share this node), and the same energy
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, plain)
      opts%vv_stream = 1
      opts%vv_free_cap = 1000_int64
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      good = all_ranks(comm, (state%result%refused .eqv. (nranks == 1)) .and. (state%result%vv_shared .eqv. (nranks > 1)))
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: stream place, auto and not fitting: shared exactly over several ranks: ", good
      ok = ok .and. good
      call plain%release()
      call state%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine stream_place_case

   subroutine shared_triples_case(comm, state, plain, ok)
      !! A (vv|P) that is still in the node's window (a shared run that did not fit on the device): the device (T) copies it out
      !! after a check of the host memory, agreed over the ranks. A node that is told it has 1000 bytes refuses on every rank,
      !! with the bytes in the message, the window stays open and no private copy exists; asked again with the real memory the (T)
      !! runs and gives the energy of the run that kept a private copy, and the window is closed afterwards.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state, plain
      logical, intent(inout) :: ok

      type(trc_rccsd_triples_options_t) :: topts
      type(error_t) :: st, st_plain
      real(dp) :: e_vtile, e_vblock
      logical :: good

      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      topts%comm = comm
      topts%has_comm = .true.
      topts%host_avail_cap = 1000_int64
      call rccsd_triples_finish(state, st, topts)
      good = all_ranks(comm, st%has_error() .and. .not. state%result%has_triples .and. state%ints%vv_store%is_open() .and. &
                       .not. allocated(state%ints%b_vv)) .and. has_text(comm, st%get_message(), "bytes")
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared (T), too little host memory: refused on every rank naming the bytes, "// &
         "the window still open: ", good
      ok = ok .and. good
      ! the virtual-tiled (T) on the same open window, still told the node has no host memory to spare: it makes no private
      ! copy (nothing to check), maps nothing and streams what it needs from the window. The window is open afterwards and no
      ! rank has a private b_vv; its E(T) is the private run's (below) to the (T) tolerance
      topts%device_routine = RCCSD_TRIPLES_DEVICE_VTILE
      call rccsd_triples_finish(state, st, topts)
      e_vtile = state%result%e_t
      good = all_ranks(comm, .not. st%has_error() .and. state%result%has_triples .and. state%ints%vv_store%is_open() .and. &
                       .not. allocated(state%ints%b_vv) .and. .not. state%ints%vv_mapped)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared vtile (T): streamed from the open window, no private copy of (vv|P) "// &
         "on any rank, the window still open: ", good
      ok = ok .and. good
      ! the vblock (T) likewise: its rows of (vv|P) come from the window, no private copy and no mapping
      topts%device_routine = RCCSD_TRIPLES_DEVICE_VBLOCK
      call rccsd_triples_finish(state, st, topts)
      e_vblock = state%result%e_t
      good = all_ranks(comm, .not. st%has_error() .and. state%result%has_triples .and. state%ints%vv_store%is_open() .and. &
                       .not. allocated(state%ints%b_vv) .and. .not. state%ints%vv_mapped)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared vblock (T): rows read from the open window, no private copy of "// &
         "(vv|P) on any rank, the window still open: ", good
      ok = ok .and. good
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      topts%host_avail_cap = 0_int64
      call rccsd_triples_finish(state, st, topts)
      call rccsd_triples_finish(plain, st_plain, topts)
      good = all_ranks(comm, abs(e_vblock - plain%result%e_t) <= TOL_TRIPLES_ONE_RANK)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared vblock (T): E(T) equals the private run's value: ", good
      ok = ok .and. good
      good = all_ranks(comm, abs(e_vtile - plain%result%e_t) <= TOL_TRIPLES_ONE_RANK)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared vtile (T): E(T) equals the private run's value: ", good
      ok = ok .and. good
      good = all_ranks(comm, .not. st%has_error() .and. .not. st_plain%has_error() .and. state%result%has_triples .and. &
                       abs(state%result%e_t - plain%result%e_t) <= TOL_TRIPLES_ONE_RANK .and. &
                       .not. state%ints%vv_store%is_open() .and. allocated(state%ints%b_vv))
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared (T): copied out of the window, the private run's E(T), the window "// &
         "closed: ", good
      ok = ok .and. good
   end subroutine shared_triples_case


   subroutine shared_case(comm, im, ok)
      !! The shared store of (vv|P) over the ranks (`opts%vv_shared` on, forced, over any rank count: one rank is the one-rank
      !! window). Against the PRIVATE streamed run (shared off, the same tile heights): the same energy and iterations and, on a
      !! host build, the same bits in E_CCSD, the amplitudes and E(T) (the per-tile solve is row independent, so the window
      !! holds the private array's numbers, and the ranks read their tiles and rows from it). Against the unforced run: E_CCSD
      !! to TOL_ONE_RANK_E. Every rank reports the run shared and has its window closed after the solve with a private (vv|P)
      !! left for the (T). AUTO is private where (vv|P) fits on the device (`stream_place_case` has the rows where it does not). With no slab form
      !! (DIIS length 1) the run copies the array out of the window and maps it after its setups, the same energy.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: plain, priv, sh
      type(trc_rccsd_options_t) :: opts
      type(trc_rccsd_triples_options_t) :: topts
      type(error_t) :: st_p, st_s
      integer, allocatable :: zint(:)
      integer :: nocc, nranks
      logical :: supported, good
      real(dp) :: gap, tol_amp, tol_e

      nranks = comm%size()
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      tol_amp = 0.0_dp
      tol_e = 0.0_dp
#ifdef TRC_DEVICE
      tol_amp = TOL_ONE_RANK_AMP
      tol_e = TOL_ONE_RANK_E
#endif
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, plain)
      opts%vv_stream = 1
      opts%vv_shared = -1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, priv)
      opts%vv_shared = 1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, sh)
      good = priv%result%converged .and. sh%result%converged .and. sh%result%vv_shared .and. .not. priv%result%vv_shared .and. &
             sh%result%vv_stream_on .and. .not. sh%ints%vv_store%is_open() .and. allocated(sh%ints%b_vv) .and. &
             sh%result%iterations == priv%result%iterations .and. abs(sh%result%e_ccsd - priv%result%e_ccsd) <= tol_e
      good = all_ranks(comm, good)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared store forced: shared on every rank, the window closed after the "// &
         "solve, the private stream's energy: ", good
      ok = ok .and. good
      good = all_ranks(comm, abs(sh%result%e_ccsd - plain%result%e_ccsd) <= TOL_ONE_RANK_E .and. &
                       sh%result%iterations == plain%result%iterations)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared store forced: the unforced energy to 1e-14: ", good
      ok = ok .and. good
      call sh%amps%pull()
      call priv%amps%pull()
      gap = max(maxval(abs(sh%amps%t1 - priv%amps%t1)), maxval(abs(sh%amps%t2 - priv%amps%t2)))
      good = all_ranks(comm, gap <= tol_amp)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared store forced: the private stream's amplitudes (bitwise on a host build): "// &
         "", good
      ok = ok .and. good
      call rccsd_triples_finish(priv, st_p, topts)
      call rccsd_triples_finish(sh, st_s, topts)
      good = all_ranks(comm, .not. st_p%has_error() .and. .not. st_s%has_error() .and. sh%result%has_triples .and. &
                       abs(sh%result%e_t - priv%result%e_t) <= max(tol_amp, 0.0_dp))
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared store forced: E(T) after the copy out of the window is the private "// &
         "stream's: ", good
      ok = ok .and. good
      call plain%release()
      call priv%release()
      call sh%release()
      ! the work dealt over the node in many pieces: tiles of 3 rows and blocks of 30 auxiliary functions give the ranks several
      ! (block, tile) pairs and several solve tiles each (the default is ONE pair, which one rank does alone). The private
      ! stream at the same plan is the reference: the same bits on a host build
      opts%ladder%c_tile = 3
      opts%aux_block = 30
      opts%vv_shared = -1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, priv)
      opts%vv_shared = 1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, sh)
      call sh%amps%pull()
      call priv%amps%pull()
      gap = max(maxval(abs(sh%amps%t1 - priv%amps%t1)), maxval(abs(sh%amps%t2 - priv%amps%t2)))
      good = all_ranks(comm, priv%result%converged .and. sh%result%converged .and. sh%result%vv_shared .and. gap <= tol_amp .and. &
                       abs(sh%result%e_ccsd - priv%result%e_ccsd) <= tol_e)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared store, tiles of 3 rows and blocks of 30: the (block, tile) pairs and "// &
         "the solve tiles dealt over the ranks, the private stream's amplitudes: ", good
      ok = ok .and. good
      opts%ladder%c_tile = 0
      opts%aux_block = 0
      call priv%release()
      call sh%release()
      ! auto, (vv|P) fits on the device: private
      opts%vv_shared = 0
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, sh)
      good = all_ranks(comm, sh%result%converged .and. .not. sh%result%vv_shared .and. allocated(sh%ints%b_vv))
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared store auto, (vv|P) fits on the device: private (the window is for a "// &
         "(vv|P) that does not fit): ", good
      ok = ok .and. good
      call sh%release()
      ! no slab form (DIIS 1): the array is copied out of the window and mapped after the setups
      opts%diis_size = 1
      opts%vv_shared = -1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, priv)
      opts%vv_shared = 1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, sh)
      good = all_ranks(comm, sh%result%converged .and. sh%result%vv_shared .and. .not. sh%result%vv_unmapped .and. &
                       .not. sh%ints%vv_store%is_open() .and. abs(sh%result%e_ccsd - priv%result%e_ccsd) <= TOL_ONE_RANK_E)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: shared store, no slab form (DIIS 1): copied out of the window and mapped, "// &
         "the private stream's energy: ", good
      ok = ok .and. good
      call priv%release()
      call sh%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine shared_case

   subroutine shared_fail_case(comm, im, ok)
      !! The refusals of the shared store, which must end on every rank with the window closed and without a rank left in a
      !! collective call (ctest's timeout): a decision refused on every rank before anything (shared on, the stream off); ONE
      !! rank refused locally BEFORE the window is opened (its device memory too small for the build: the agreement inside the
      !! build refuses every rank, with that rank's text, and nothing is opened); a refusal AFTER the window is open (a device
      !! memory that passes the build and fails the setups, on every rank and on the last rank only): the window is closed on
      !! every rank, the state holds nothing, and the same state then runs a correct shared solve.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: state, plain
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc, rank, nranks, nv, no, naux, k
      logical :: supported, good

      rank = comm%rank()
      nranks = comm%size()
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      no = nocc - MOL_NFROZEN(im)
      nv = bas%nao_sph - nocc
      naux = aux%nao_sph
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      opts%vv_stream = 1
      opts%vv_shared = -1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, plain)
      ! shared on, the stream off: refused on every rank before the integrals
      opts%vv_stream = -1
      opts%vv_shared = 1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      good = all_ranks(comm, state%result%refused .and. state%result%no == 0 .and. .not. state%ints%vv_store%is_open()) .and. &
             has_text(comm, state%result%message, "stream")
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail shared a, shared on with the stream off: refused on every rank before "// &
         "the integrals: ", good
      ok = ok .and. good
      call state%release()
      ! one rank without the memory for the build: refused BEFORE the window opens, on every rank, with its text
      opts%vv_stream = 1
      opts%vv_shared = 1
      do k = 1, 2
         opts%device_free_cap = 0_int64
         if (rank == merge(nranks - 1, 0, k == 1)) opts%device_free_cap = 1000_int64
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = all_ranks(comm, state%result%refused .and. state%result%no == 0 .and. state%ints%stamp == 0 .and. &
                          .not. state%ints%vv_store%is_open()) .and. has_text(comm, state%result%message, "device memory")
         if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail shared b", k, ", one rank without the memory for the build: refused "// &
            "before the window opens, on every rank, with the reason: ", good
         ok = ok .and. good
         call state%release()
      end do
      opts%device_free_cap = 0_int64
      ! after the build: the memory that passes the build's own check and fails the setups (a (vv|P) that fits was copied out
      ! and its window closed before the setups, so the window is closed when the setups refuse; `stream_place_case` has the
      ! refusals with the window open)
      do k = 1, 2
         opts%device_free_cap = 0_int64
         if (k == 1 .or. rank == nranks - 1) then
            opts%device_free_cap = rccsd_ints_peak_bytes(bas, aux, aux%nao, no, nv, rccsd_vvtile_rows(nv, naux, 0))
         end if
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = all_ranks(comm, state%result%refused .and. state%result%no > 0 .and. state%ints%stamp == 0 .and. &
                          .not. state%ints%vv_store%is_open() .and. .not. state%ints%has_vv())
         if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail shared c", k, ", refused after the build (a (vv|P) that fits: window closed before the setups) "// &
            "(every rank, then the last only): the window is closed on every rank, the state empty: ", good
         ok = ok .and. good
         opts%device_free_cap = 0_int64
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = all_ranks(comm, state%result%converged .and. state%result%vv_shared .and. &
                          abs(state%result%e_ccsd - plain%result%e_ccsd) <= TOL_ONE_RANK_E)
         if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail shared c", k, ", and the same state then runs a correct shared solve: ", good
         ok = ok .and. good
         call state%release()
      end do
      ! a rank given another tile height (c_tile) than the others: the dealing would read tiles at the wrong places, so the
      ! agreement before the open refuses every rank, naming it, and nothing is opened
      if (nranks > 1) then
         opts%ladder%c_tile = 0
         if (rank == nranks - 1) opts%ladder%c_tile = 3
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = all_ranks(comm, state%result%refused .and. state%result%no == 0 .and. state%ints%stamp == 0 .and. &
                          .not. state%ints%vv_store%is_open()) .and. has_text(comm, state%result%message, "c_tile")
         if (rank == 0) print "(a,l1)", "rccsd_mpi: fail shared d, one rank with another tile height: refused on every rank before "// &
            "the window opens, naming it: ", good
         ok = ok .and. good
         call state%release()
         opts%ladder%c_tile = 0
      end if
      call plain%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine shared_fail_case

   function has_text(comm, message, text) result(everywhere)
      !! True when `message` contains `text` on every rank; collective
      type(comm_t), intent(in) :: comm
      character(len=*), intent(in) :: message, text
      logical :: everywhere

      everywhere = all_ranks(comm, index(message, text) > 0)
   end function has_text

   subroutine failure_cases(comm, im, ok)
      !! Argument "fail" mode (program header)
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_options_t) :: opts
      type(trc_rccsd_triples_options_t) :: topts
      type(error_t) :: status
      type(rccsd_refs_t) :: refs
      integer, allocatable :: zint(:)
      integer :: nocc, rank, nranks, failing, k
      real(dp) :: e_mixed, e_local
      type(trc_rccsd_triples_dev_options_t) :: dev
      type(trc_rccsd_triples_vtile_stats_t) :: vstats
      logical :: supported, good

      rank = comm%rank()
      nranks = comm%size()
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      call read_rccsd_refs(trim(MOL_REF(im)), refs)
      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      topts%comm = comm
      topts%has_comm = .true.

      ! 1. does not converge: every rank sees it, and (T) is refused on every rank
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      opts%max_iterations = 2
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      call rccsd_triples_finish(state, status, topts)
      good = .not. state%result%converged .and. .not. state%result%refused .and. status%has_error() .and. &
             .not. state%result%has_triples .and. state%result%iterations == 2 .and. allocated(state%amps%t2)
      good = all_ranks(comm, good) .and. same_on_ranks(comm, state%result%e_ccsd)
      good = good .and. has_text(comm, status%get_message(), "did not converge") .and. &
             has_text(comm, state%result%message, "not converged in 2 iterations")
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 1, not converged on all ranks, (T) refused on all, with the reason: ", good
      ok = ok .and. good
      call state%release()

      ! 2. one rank is refused (the last, then rank 0): every rank returns refused with ITS reason, nothing left allocated
      do k = 1, 2
         failing = merge(nranks - 1, 0, k == 1)
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         if (rank == failing) opts%nocc = 0
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = state%result%refused .and. .not. state%result%converged .and. state%ints%stamp == 0 .and. &
                .not. allocated(state%amps%t1)
         good = all_ranks(comm, good) .and. has_text(comm, state%result%message, "opts%nocc must be")
         if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2, rank ", failing, &
            " refused, all ranks refused with its message: ", good
         ok = ok .and. good
         call state%release()
      end do

      ! 2b. the ladder share of one rank refuses (a negative d_batch on that rank only): every rank refuses with its reason
      do k = 1, 2
         failing = merge(nranks - 1, 0, k == 1)
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         if (rank == failing) opts%ladder%d_batch = -1
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = state%result%refused .and. .not. state%result%converged .and. state%ints%stamp == 0 .and. &
                .not. allocated(state%amps%t1)
         good = all_ranks(comm, good) .and. has_text(comm, state%result%message, "negative batch size")
         if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2b, the ladder share of rank ", failing, &
            " refused, all ranks refused with its message: ", good
         ok = ok .and. good
         call state%release()
      end do

      ! 2e. one rank's device is too small for the integral blocks (a test-hook cap on that rank only): every rank
      ! refuses with its reason, nothing left allocated
      do k = 1, 2
         failing = merge(nranks - 1, 0, k == 1)
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         if (rank == failing) opts%device_free_cap = 1000_int64
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = state%result%refused .and. .not. state%result%converged .and. state%ints%stamp == 0 .and. &
                .not. allocated(state%amps%t1)
         good = all_ranks(comm, good) .and. has_text(comm, state%result%message, "GB of device memory")
         if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2e, the device of rank ", failing, &
            " too small, all ranks refused with its message: ", good
         ok = ok .and. good
         call state%release()
      end do

      ! 2g. one rank refuses INSIDE an iteration of a solve (the test hook `refuse_iteration`: the last rank, then rank 0,
      ! then both): every rank stops in that same iteration with the reason of the lowest-numbered refusing rank, the CCSD
      ! is not converged on any of them, and nothing waits (ctest's timeout would catch a rank left in a collective call)
      if (nranks > 1) then
         do k = 1, 3
            call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
            if (k == 1 .and. rank == nranks - 1) opts%refuse_iteration = 3
            if (k == 2 .and. rank == 0) opts%refuse_iteration = 3
            if (k == 3 .and. (rank == 0 .or. rank == nranks - 1)) opts%refuse_iteration = 3
            call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
            good = .not. state%result%converged .and. .not. state%result%refused .and. state%result%iterations == 3
            good = all_ranks(comm, good) .and. has_text(comm, state%result%message, "the amplitude update refused: rank "// &
                                                        to_string(merge(nranks - 1, 0, k == 1))// &
                                                        ": trc_rccsd_update: the injected refusal of iteration 3")
            if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2g, a refusal inside iteration 3, case ", k, &
               " (1: the last rank, 2: rank 0, 3: both), every rank stopped there with the lowest rank's reason: ", good
            ok = ok .and. good
            call state%release()
         end do
      end if

      ! 2h. the loop's own stops over the ranks, each registered on its own: every rank must end at the same iteration, with
      ! the same stop and the same message, and none waits (a rank that left the loop before the first rank's packet, or
      ! that took a stop from a value of its own, hangs here and ctest's timeout fails the test)
      if (nranks > 1) then
         do k = 1, 6
            call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
            select case (k)
            case (1)   ! a NaN start on every rank: no iteration runs
               call state%amps%init(nocc - MOL_NFROZEN(im), bas%nao_sph - nocc)
               state%amps%t2 = 0.0_dp
               state%amps%t2(1, 1, 1, 1) = ieee_value(1.0_dp, ieee_quiet_nan)
               state%use_start = .true.
            case (2)   ! a huge symmetric start: a step that is not finite under the distributed DIIS
               call state%amps%init(nocc - MOL_NFROZEN(im), bas%nao_sph - nocc)
               state%amps%t2 = 0.0_dp
               state%amps%t2(1, 1, 1, 1) = 1.0e200_dp
               state%use_start = .true.
            case (3)   ! the same, asymmetric: the whole history on rank 0 (the fallback)
               call skew_amps(state, nocc - MOL_NFROZEN(im), bas%nao_sph - nocc)
               state%amps%t2(1, 1, 1, 2) = 1.0e200_dp
            case (4)   ! a refusal in iteration 1 of the fallback (no history), on the last rank, after the amplitudes went down
               opts%diis_size = 1
               if (rank == nranks - 1) opts%refuse_iteration = 1
            case (5)   ! a refusal in iteration 1 under the distributed DIIS, on rank 0
               if (rank == 0) opts%refuse_iteration = 1
            case (6)   ! the iteration limit in the fallback
               opts%diis_size = 0
               opts%max_iterations = 3
            end select
            call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
            select case (k)
            case (1)
               good = state%result%iterations == 0 .and. .not. state%result%finite .and. .not. state%result%diis_distributed
               good = good .and. has_text(comm, state%result%message, "starting amplitudes give a NaN")
            case (2)
               good = state%result%iterations == 1 .and. .not. state%result%finite .and. state%result%diis_distributed
               good = good .and. has_text(comm, state%result%message, "NaN or infinite at iteration 1")
            case (3)
               good = state%result%iterations == 1 .and. .not. state%result%finite .and. .not. state%result%diis_distributed
               good = good .and. has_text(comm, state%result%message, "NaN or infinite at iteration 1")
            case (4)
               good = state%result%iterations == 1 .and. state%result%finite .and. .not. state%result%diis_distributed
               good = good .and. has_text(comm, state%result%message, "refused: rank "//to_string(nranks - 1)// &
                                          ": trc_rccsd_update: the injected refusal of iteration 1")
            case (5)
               good = state%result%iterations == 1 .and. state%result%finite .and. state%result%diis_distributed
               good = good .and. has_text(comm, state%result%message, "refused: rank 0: trc_rccsd_update: the injected "// &
                                          "refusal of iteration 1")
            case (6)
               good = state%result%iterations == 3 .and. state%result%finite .and. .not. state%result%diis_distributed
               good = good .and. has_text(comm, state%result%message, "not converged in 3 iterations")
            end select
            good = good .and. .not. state%result%converged .and. .not. state%result%refused
            good = all_ranks(comm, good) .and. same_on_ranks(comm, real(state%result%iterations, dp))
            if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2h, loop stop case ", k, &
               " (1 NaN start, 2 symmetric 1e200, 3 asymmetric 1e200, 4 fallback refusal on the last rank, "// &
               "5 distributed refusal on rank 0, 6 fallback iteration limit), same iteration and message on every rank: ", good
            ok = ok .and. good
            call state%release()
         end do
      end if

      ! 2f. one rank's device is too small for the (T) scratch: CCSD converged on every rank, every rank reports the
      ! (T) failure with that reason, the CCSD energy is intact and no (T) energy is set
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      topts%device_free_cap = merge(1000_int64, 0_int64, rank == nranks - 1)
      call rccsd_triples_finish(state, status, topts)
      topts%device_free_cap = 0_int64
      good = state%result%converged .and. .not. state%result%refused .and. status%has_error() .and. &
             .not. state%result%has_triples .and. abs(state%result%e_ccsd - refs%e_ccsd_corr) < TOL_CORR
      good = all_ranks(comm, good) .and. same_on_ranks(comm, state%result%e_ccsd) .and. &
             has_text(comm, status%get_message(), "GB of device memory")
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2f, the (T) scratch of the last rank does not fit, all report it: ", good
      ok = ok .and. good
      call state%release()

      ! 2c. an explicit assembled ladder cannot be cut over ranks: refused on every rank, or (on one rank only) on all
      if (nranks > 1) then
         do k = 1, 2
            call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
            if (k == 1 .or. rank == nranks - 1) opts%ladder%form = RCCSD_LADDER_ASSEMBLED
            call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
            good = state%result%refused .and. .not. state%result%converged .and. state%ints%stamp == 0 .and. &
                   .not. allocated(state%amps%t1)
            good = all_ranks(comm, good) .and. has_text(comm, state%result%message, "needs the half form")
            if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2c, the assembled ladder refused on all ranks, case ", k, &
               " (1: every rank asks, 2: only the last), with the reason: ", good
            ok = ok .and. good
            call state%release()
         end do
      end if

      ! 2m. the (vv|P) stream is agreed: forced on on the LAST rank only (as a rank short of memory would decide it under
      ! auto), every rank streams, and the run is the right one
      if (nranks > 1) then
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         if (rank == nranks - 1) opts%vv_stream = 1
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = state%result%converged .and. .not. state%result%refused .and. state%result%vv_streamed .and. &
                abs(state%result%e_ccsd - refs%e_ccsd_corr) < TOL_CORR
         good = all_ranks(comm, good) .and. same_on_ranks(comm, state%result%e_ccsd)
         if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2m, the stream forced on the last rank only is on for all: ", good
         ok = ok .and. good
         call state%release()
      end if

      ! 2n. a reader of (vv|P) on the device that finds it off the device on ONE rank (the last: the (vv|P) taken off by
      ! `unmap_vv`, as a streamed run keeps it during its iterations) refuses with the reason, and every rank reports that
      ! refusal, none crashes or waits; once it is back the (T) runs
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      opts%vv_stream = 1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      good = state%result%converged .and. state%ints%vv_mapped .and. (state%result%vv_unmapped .eqv. (nranks > 1))
      if (rank == nranks - 1) call state%ints%unmap_vv()
      call rccsd_triples_finish(state, status, topts)
      good = all_ranks(comm, good .and. status%has_error() .and. .not. state%result%has_triples) .and. &
             has_text(comm, status%get_message(), "(vv|P) is not on the device")
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2n, (vv|P) off the device on the last rank: the (T) is refused on all ranks, "// &
         "with the reason: ", good
      ok = ok .and. good
      ! the virtual-tiled (T) with (vv|P) off the device on the last rank only, which is told to stream: each rank takes its own
      ! route (no agreement), the others read the mapped array, and the energy is the same
      topts%device_routine = RCCSD_TRIPLES_DEVICE_VTILE
      topts%device%vv_stream = merge(1, 0, rank == nranks - 1)
      call rccsd_triples_finish(state, status, topts)
      topts%device%vv_stream = 0
      good = all_ranks(comm, .not. status%has_error() .and. state%result%has_triples .and. &
                       (state%ints%vv_mapped .eqv. (rank /= nranks - 1)))
      e_mixed = state%result%e_t
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2n, the vtile (T) with (vv|P) off the device on the last rank only: runs, "// &
         "nothing mapped for the streaming rank: ", good
      ok = ok .and. good
      ! the routes themselves: one part per rank of the same width, the last rank (off the device) streams and sends bytes, the
      ! others read in place and send none
      dev = trc_rccsd_triples_dev_options_t()
      dev%parts = nranks
      dev%part = rank
      dev%virtual_tile = 3
      dev%tile_triples = 6
      call rccsd_triples_vtile_run(state%ints, state%amps, e_local, status, dev, vstats)
      good = all_ranks(comm, .not. status%has_error() .and. (vstats%streamed .eqv. (rank == nranks - 1)) .and. &
                       ((vstats%bytes_sent > 0.0_dp) .eqv. (rank == nranks - 1)))
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2n, per-rank routes: the rank off the device streams (bytes sent), the "// &
         "others read in place (none): ", good
      ok = ok .and. good
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      state%result%has_triples = .false.
      call state%ints%map_vv(good)
      call rccsd_triples_finish(state, status, topts)
      good = all_ranks(comm, good .and. .not. status%has_error() .and. state%result%has_triples)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2n, and the (T) runs once it is back: ", good
      ok = ok .and. good
      good = all_ranks(comm, abs(e_mixed - state%result%e_t) <= TOL_TRIPLES_ONE_RANK)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2n, the mixed-route vtile E(T) is the occupied-driven one: ", good
      ok = ok .and. good
      call state%release()

      call stream_place_case(comm, im, ok)
      call shared_fail_case(comm, im, ok)

      ! 3. converged state, then the (T) refusals
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      if (.not. state%result%converged) error stop "rccsd_mpi: the converged run did not converge"
      call iteration_failure_case(comm, state, la, ok)
      call dist_amps_case(comm, state, la, ok)
      call slab_update_case(comm, state, la, .false., ok)
      call slab_update_case(comm, state, la, .true., ok)
      call slab_twice_case(comm, state, la, .true., .false., .false., ok)
      call slab_twice_case(comm, state, la, .false., .false., .false., ok)
      call slab_twice_case(comm, state, la, .true., .true., .false., ok)
      call slab_twice_case(comm, state, la, .true., .false., .true., ok)
      call slab_twice_case(comm, state, la, .true., .true., .true., ok)
      call slab_twice_case(comm, state, la, .false., .true., .false., ok)
      call whole_fallback_case(comm, state, la, ok)
      if (nranks > 1) then
         ! a (T) routine one rank asks for differently: all refuse
         topts%device_routine = merge(RCCSD_TRIPLES_DEVICE_ABC, RCCSD_TRIPLES_DEVICE_IJK, rank == nranks - 1)
         call rccsd_triples_finish(state, status, topts)
         good = all_ranks(comm, status%has_error() .and. .not. state%result%has_triples) .and. &
                has_text(comm, status%get_message(), "occupied-driven")
         if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 3, differing (T) routine refused on all ranks, with the reason: ", good
         ok = ok .and. good
         ! the host reference has no work share: refused on every rank
         topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
         topts%use_device = .false.
         call rccsd_triples_finish(state, status, topts)
         good = all_ranks(comm, status%has_error() .and. .not. state%result%has_triples) .and. &
                has_text(comm, status%get_message(), "occupied-driven")
         if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 4, host reference refused on all ranks, with the reason: ", good
         ok = ok .and. good
      end if
      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      ! one rank's state is marked not converged: all refuse with that reason
      if (rank == nranks - 1) state%result%converged = .false.
      call rccsd_triples_finish(state, status, topts)
      good = all_ranks(comm, status%has_error() .and. .not. state%result%has_triples) .and. &
             has_text(comm, status%get_message(), "did not converge")
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 5, one rank's state not converged, all ranks refused, with the reason: ", good
      ok = ok .and. good
      state%result%converged = .true.
      ! one rank sets the work share itself
      if (rank == nranks - 1) topts%device%parts = 2
      call rccsd_triples_finish(state, status, topts)
      good = all_ranks(comm, status%has_error() .and. .not. state%result%has_triples) .and. &
             has_text(comm, status%get_message(), "device%parts")
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 6, one rank sets parts, all ranks refused, with the reason: ", good
      ok = ok .and. good
      topts%device%parts = 1
      ! and the same state runs a correct (T) on every rank
      call rccsd_triples_finish(state, status, topts)
      good = all_ranks(comm, .not. status%has_error() .and. state%result%has_triples .and. &
                       abs(state%result%e_t - refs%e_t) < TOL_T)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: after the refusals the same state runs a correct (T) on all ranks: ", good
      ok = ok .and. good
      call state%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine failure_cases

end module rccsd_mpi_cases

program rccsd_mpi
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use trc_api, only: trc_bind_device
   use rccsd_test_support, only: NMOL
   use rccsd_mpi_cases, only: success_case, failure_cases, skew_start_case, prefix_case, diis_case, tiny_case, shared_case
   implicit none

   type(comm_t) :: comm
   integer :: dev, im
   logical :: ok, fail_mode
   character(len=16) :: arg

   call pic_mpi_init()
   comm = comm_world()
   dev = trc_bind_device(comm%rank())
   fail_mode = .false.
   if (command_argument_count() >= 1) then
      call get_command_argument(1, arg)
      fail_mode = trim(arg) == "fail"
   end if
   ok = .true.
   if (fail_mode) then
      call failure_cases(comm, 1, ok)
   else
      do im = 1, NMOL
         call success_case(comm, im, ok)
      end do
      call skew_start_case(comm, 1, ok)
      call prefix_case(comm, 1, ok)
      call diis_case(comm, 1, ok)
      call shared_case(comm, 1, ok)
      call tiny_case(comm, ok)
   end if
   if (comm%rank() == 0) print "(a)", merge("rccsd_mpi: PASS", "rccsd_mpi: FAIL", ok)
   call pic_mpi_finalize()
   if (.not. ok) stop 1
end program rccsd_mpi
