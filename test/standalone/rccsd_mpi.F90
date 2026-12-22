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
   !!   - E_MP2 (`result%e_mp2`; over the ranks each holds only its columns of (ia|jb) and the energy is their summed shares)
   !!     within TOL_MP2_ONE_RANK = 1e-12 of the single-rank value;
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
   !! `slabs_triples_case` (no argument mode, np >= 2): the solve forced to end slabs-only (`gather = -1`) and the vblock (T) on
   !! it, read from the node's amplitude store that the ranks fill from their slabs: E(T) is the one-rank value, from the MP2
   !! start and from a caller's start; the other (T) routines are refused naming `--cc-triples vblock`; a node too small for
   !! the window, an asymmetric element in one rank's slab and a slab of the wrong width are each refused on every rank with
   !! no rank left waiting, and the next (T) on the same state is right.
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
   use trc_rccsd_vvstore, only: rccsd_vvstore_gather
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_ladder, only: RCCSD_LADDER_ASSEMBLED, RCCSD_LADDER_HALF, trc_rccsd_ladder_options_t
   use trc_rccsd_update, only: trc_rccsd_update_t, rccsd_update_tile_cap, TILE_FREE_FRACTION
   use trc_rccsd_ledger, only: trc_rccsd_ledger_spec_t, trc_rccsd_ledger_t, rccsd_ledger_slab, rccsd_ledger_rank_need, RCCSD_LEDGER_MAX
   use trc_rccsd_w, only: rccsd_w_wring_rows_sizes
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_share, only: rccsd_share_ranges
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t
   use trc_rccsd_ddiis, only: trc_rccsd_ddiis_t
   use trc_rccsd_diis, only: trc_rccsd_diis_t
   use trc_device_memory, only: device_memory_set_cap, device_memory_set_fit_cap, device_memory_free_bytes
   use trc_rccsd_ints, only: trc_rccsd_ints_t, rccsd_ints_peak_bytes, HOST_MARGIN_BYTES
   use trc_rccsd_t2store, only: rccsd_t2store_node_bytes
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
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_char, c_null_char
   use trc_capi, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_aux_json, trc_set_comm, &
                       trc_set_rccsd, trc_run_scf, trc_run_rccsd, trc_run_gradient, trc_gradient, &
                       trc_check_rccsd_gradient, trc_message, TRC_OK, TRC_ERR_UNSUPPORTED, TRC_ERR_STATE
   implicit none
   private
   public :: success_case, failure_cases, skew_start_case, prefix_case, diis_case, tiny_case, shared_case, split_run_case, &
             capi_gradient_case

   ! Mirrors of constants defined in the single-rank checks (test programs cannot share them without a module of their
   ! own): TOL_CORR, TOL_T, TOL_TOTAL are check_capi_rccsd's; TOL_TRIPLES is check_rccsd_triples' TOL_IJK_TILE.
   real(dp), parameter :: TOL_CORR = 1.0e-10_dp   !! E_CCSD against pyscf
   real(dp), parameter :: TOL_T = 3.0e-12_dp      !! E(T) against pyscf
   real(dp), parameter :: TOL_TOTAL = 3.0e-11_dp  !! the CCSD(T) total against pyscf
   real(dp), parameter :: TOL_MP2_ONE_RANK = 1.0e-12_dp   !! E_MP2 over the ranks against one rank (header)
   real(dp), parameter :: TOL_ONE_RANK_E = 1.0e-14_dp    !! E_CCSD over the ranks against one rank; measured 1.7e-16 (header)
   real(dp), parameter :: TOL_SPLIT_ROWS = 1.0e-12_dp
      !! the solved (vv|P) of a split store against the private one: check_rccsd_vv_stream's TOL_BUILD, a solve cut in other
      !! rows; measured 4.7e-16 on a host build and 2.9e-14 on a device
   real(dp), parameter :: TOL_ONE_RANK_AMP = 1.0e-14_dp  !! the largest amplitude difference; measured 4.2e-17 (header)
   real(dp), parameter :: TOL_TRIPLES_ONE_RANK = 1.0e-14_dp  !! E(T) over the ranks against one rank; measured 3.5e-18
   real(dp), parameter :: TOL_TRIPLES_START_PER_CONV = 0.3_dp
   !! E(T) of a solve that started from a caller's amplitudes, against the one-rank value of the MP2 start, as a multiple of
   !! the solve's `conv_energy` (the bound is 0.3 conv_energy = 3e-13 at the 1e-12 of these runs): both stop at
   !! |dE| < conv_energy, so the amplitudes differ by about 10 conv_energy and E(T) by 1.5e-14 (water) and 4.6e-14 (h2o2) at
   !! 1e-12, 3 ranks. The difference scales with the threshold, so does the bound
   real(dp), parameter :: TOL_TRIPLES_SAME = 1.0e-16_dp  !! E(T) from bitwise the same amplitudes (one rank in the communicator)

contains

   function same_text(comm, text) result(same)
      !! True when `text` is the same on every rank of `comm`, by a position-weighted checksum of its characters; collective
      type(comm_t), intent(in) :: comm
      character(len=*), intent(in) :: text
      logical :: same

      integer :: k
      real(dp) :: sum_chars

      sum_chars = 0.0_dp
      do k = 1, len_trim(text)
         sum_chars = sum_chars + real(k, dp)*real(ichar(text(k:k)), dp)
      end do
      same = same_on_ranks(comm, sum_chars)
   end function same_text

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
      !! numbers `single` = (E_CCSD, E(T), iterations, DIIS restarts, E_MP2) and amplitudes of rank 0 and against pyscf; `good` is the same on every rank
      type(comm_t), intent(in) :: comm
      character(len=*), intent(in) :: label
      type(trc_basis_t), intent(in) :: bas, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_rccsd_triples_options_t), intent(in) :: topts
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: single(5)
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
             abs(state%result%e_mp2 - single(5)) <= TOL_MP2_ONE_RANK .and. &
             (state%result%diis_distributed .eqv. (comm%size() > 1)) .and. &
             (state%result%slab_amps .eqv. (comm%size() > 1)) .and. .not. state%result%whole_held .and. &
             allocated(state%amps%t2) .and. state%amps%t2_mapped .and. .not. allocated(state%amps%t2own) .and. &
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
         ! them off; a second solve on the state from its own amplitudes (`use_start`) reaches the same energy with t2 on the
         ! device at its end: on one rank it maps t2 back before it iterates (`restore_start_t2`), over several the slab route
         ! takes its own columns from the host t2, never maps the whole t2 during the iterations and maps the gathered result
         ! at the end (and the second solve runs the slab route again); `release` then has nothing left to delete twice. On a
         ! host build the unmap and map are inert: this proves the flags, the agreements and the order of the calls, and the
         ! device build proves the rest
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
                                state%ints%oo_mapped .and. abs(state%result%e_ccsd - e_cc) <= opts%conv_energy .and. &
                                (state%result%slab_amps .eqv. (comm%size() > 1)))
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
      integer :: rank, nranks, no, nv, m_last, bo_last, m_q, bo_q, q, m_agreed, bo_agreed
      real(dp), allocatable :: planned_free(:)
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
      ! the (m, bo) every rank ran are the minima of the ranks' own plans (m first, then bo for that m). Each rank's plan is
      ! recomputed here from the free device bytes it planned with (`triples_free_bytes`, gathered over the ranks): the memory
      ! after the run can differ from that at planning time on a real device. A one-part run at the agreed pair is bitwise the
      ! ranks' E(T) on the host. A rank that kept its own block would report it (the unit lists depend on m alone, so the
      ! energy does not show it)
      allocate (planned_free(nranks))
      planned_free = 0.0_dp
      planned_free(rank + 1) = real(state%result%triples_free_bytes, dp)
      call allreduce(comm, planned_free)
      m_agreed = nv
      bo_agreed = no
      do q = 1, nranks
         m_q = 0
         bo_q = 0
         call rccsd_triples_vblock_plan_widths(no, nv, aux%nao_sph, rccsd_triples_vblock_plan_budget(0_int64, nint(planned_free(q), int64)), &
                                               .false., m_q, bo_q, nranks)
         m_agreed = min(m_agreed, m_q)
         if (q == nranks) m_last = m_q
      end do
      do q = 1, nranks
         m_q = m_agreed
         bo_q = 0
         call rccsd_triples_vblock_plan_widths(no, nv, aux%nao_sph, rccsd_triples_vblock_plan_budget(0_int64, nint(planned_free(q), int64)), &
                                               .false., m_q, bo_q, nranks)
         bo_agreed = min(bo_agreed, bo_q)
         if (q == nranks) bo_last = bo_q
      end do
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
                       (index(status%get_message(), "Lowest free") > 0 .and. index(status%get_message(), "--cc-triples-budget") > 0) .and. state%result%triples_units == 0 .and. &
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

   subroutine slabs_triples_case(comm, label, bas, aux, pl, cmo, eps, opts, la, single, ok)
      !! The vblock (T) on a state that holds the converged amplitudes as the ranks' slabs only (`gather = -1`, see
      !! the branch a node without the host memory takes): the (T) fills the node's amplitude store from `t2own` and reads t2
      !! from it, the ooov rows of a tile from b_oo and b_ov. Required, on every rank, over two solves (1 the MP2 start, 2 a
      !! caller's whole zero t2 as the start, which must not be what the store holds):
      !!   - the solve ends slabs_only with no whole t2 on any rank and the same E_CCSD as the gathered run;
      !!   - E(T) of the single-rank resident (T), with forced widths and with the planned ones, the same on every rank, within
      !!     TOL_TRIPLES_ONE_RANK after the MP2 start (solve 1) and within TOL_TRIPLES_START_PER_CONV conv_energy after the
      !!     caller's start (solve 2), whose amplitudes differ from the converged ones by the threshold; `t2own` is on the device again afterwards and `t2_store_bytes` is the window's;
      !!   - the other routines (ijk, vtile, the host reference) refuse, with the reason naming `--cc-triples vblock`, and a
      !!     state without a communicator for the store refuses saying so;
      !!   - one rank's host memory too small for the window (the hook, on rank 0 only): every rank refuses naming the bytes,
      !!     nobody waits, and the next (T) is right;
      !!   - one rank's slab with one element made asymmetric (its partner is in another rank's slab): every rank refuses, naming
      !!     the symmetry, and the next (T) is right; one rank's slab of the wrong width: every rank refuses, and the next is right.
      !! The ranks own different numbers of columns when the layout makes them (v = 19 over 3 or 4 ranks), reported. Prints one
      !! line per property
      type(comm_t), intent(in) :: comm
      character(len=*), intent(in) :: label
      type(trc_basis_t), intent(in) :: bas, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: single(5)
      logical, intent(inout) :: ok

      type(trc_rccsd_options_t) :: sopts
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_triples_options_t) :: vt, other
      type(error_t) :: status
      real(dp), allocatable :: keep(:, :, :, :)
      real(dp) :: ncols(2), e_first, bump, tol
      integer :: rank, nranks, no, nv, k, ncol, route
      logical :: good, solve_good, forced_good, planned_good, mapped_good, restore_good, mapped_ok

      rank = comm%rank()
      nranks = comm%size()
      if (nranks < 2) return
      sopts = opts
      sopts%gather = -1
      no = opts%nocc - opts%nfrozen
      nv = bas%nao_sph - opts%nocc
      vt%use_device = .true.
      vt%device_routine = RCCSD_TRIPLES_DEVICE_VBLOCK
      vt%comm = comm
      vt%has_comm = .true.
      vt%verbose = .true.
      do k = 1, 2
         if (k == 2) then
            ! the caller's start: a whole zero t2 on every rank (pair-symmetric, not the solution)
            call state%amps%init(no, nv)
            state%amps%t2 = 0.0_dp
            state%use_start = .true.
         end if
         call trc_rccsd_solve(bas, aux, pl, cmo, eps, sopts, la, state)
         tol = merge(TOL_TRIPLES_ONE_RANK, TOL_TRIPLES_START_PER_CONV*opts%conv_energy, k == 1)
         ncol = size(state%amps%t2own, 4)
         ncols = [real(ncol, dp), -real(ncol, dp)]
         call allreduce(comm, ncols, op=MPI_MAX)
         solve_good = all_ranks(comm, state%result%converged .and. state%result%slabs_only .and. .not. allocated(state%amps%t2) &
                                .and. allocated(state%amps%t2own) .and. abs(state%result%e_ccsd - single(1)) <= &
                                merge(TOL_ONE_RANK_E, 10.0_dp*opts%conv_energy, k == 1))
         ! 1. forced widths, then the planned ones
         vt%device%virtual_tile = 3
         vt%device%occ_block = 2
         call rccsd_triples_finish(state, status, vt)
         if (status%has_error()) print "(a,i0,a)", "rccsd_mpi: rank ", rank, ": slabs vblock (T) refused: "//status%get_message()
         e_first = state%result%e_t
         forced_good = all_ranks(comm, .not. status%has_error() .and. state%result%has_triples .and. &
                                 abs(e_first - single(2)) <= tol .and. same_on_ranks(comm, e_first) .and. &
                                 state%result%t2_store_bytes == rccsd_t2store_node_bytes(no, nv))
         ! the state is as the solve left it: the own columns and the own-column integrals back on the device
         mapped_good = all_ranks(comm, state%amps%t2own_mapped .and. state%ints%oo_mapped .and. state%result%slabs_only .and. &
                                 .not. allocated(state%amps%t2))
         vt%device%virtual_tile = 0
         vt%device%occ_block = 0
         state%result%has_triples = .false.
         call rccsd_triples_finish(state, status, vt)
         ! a second (T) on the same state: the same energy as the first (another tile width, so not to the bit), the state
         ! restored again
         planned_good = all_ranks(comm, .not. status%has_error() .and. state%result%has_triples .and. &
                                  abs(state%result%e_t - single(2)) <= tol .and. abs(state%result%e_t - e_first) <= tol .and. &
                                  state%amps%t2own_mapped .and. state%ints%oo_mapped)
         if (rank == 0) print "(a,i0,a,2i4,a,es9.2,a,4l2)", "rccsd_mpi: "//label//"slabs-only state, case ", k, &
            " (1 MP2 start, 2 caller's start), columns per rank max/min ", nint(ncols(1)), -nint(ncols(2)), &
            ": vblock (T) from the store, |E(T) - one rank| ", abs(e_first - single(2)), "; solve, forced widths, planned "// &
            "widths, t2own back on the device: ", solve_good, forced_good, planned_good, mapped_good
         good = solve_good .and. forced_good .and. planned_good .and. mapped_good
         ok = ok .and. good
         if (k == 2) then
            ! the other routines cannot read slabs: each refuses, on every rank, and says what to run
            do route = 1, 4
               other = vt
               other%device%virtual_tile = 0
               other%device%occ_block = 0
               other%verbose = .false.
               if (route == 1) other%device_routine = RCCSD_TRIPLES_DEVICE_IJK
               if (route == 2) other%device_routine = RCCSD_TRIPLES_DEVICE_VTILE
               if (route == 3) other%use_device = .false.
               if (route == 4) other%device_routine = RCCSD_TRIPLES_DEVICE_ABC
               state%result%has_triples = .false.
               call rccsd_triples_finish(state, status, other)
               good = all_ranks(comm, status%has_error() .and. .not. state%result%has_triples)
               good = good .and. has_text(comm, status%get_message(), "held as per-rank slabs") .and. &
                      has_text(comm, status%get_message(), "--cc-triples vblock")
               if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: "//label//"slabs-only state, (T) routine ", route, &
                  " (1 ijk, 2 vtile, 3 host reference, 4 virtual-triple) is refused naming --cc-triples vblock: ", good
               ok = ok .and. good
            end do
            ! no communicator: the store cannot be made
            other = vt
            other%has_comm = .false.
            call rccsd_triples_finish(state, status, other)
            good = all_ranks(comm, status%has_error() .and. index(status%get_message(), "communicator") > 0)
            if (rank == 0) print "(a,l1)", "rccsd_mpi: "//label//"slabs-only state without a communicator: refused: ", good
            ok = ok .and. good
            ! one rank's node memory is too small for the window: the store's open refuses on every rank, with the bytes
            other = vt
            other%host_avail_cap = merge(1000_int64, 0_int64, rank == 0)
            state%result%has_triples = .false.
            call rccsd_triples_finish(state, status, other)
            good = all_ranks(comm, status%has_error() .and. index(status%get_message(), "bytes of host memory") > 0 .and. &
                             .not. state%result%has_triples .and. state%amps%t2own_mapped)
            state%result%has_triples = .false.
            call rccsd_triples_finish(state, status, vt)
            restore_good = all_ranks(comm, .not. status%has_error() .and. abs(state%result%e_t - single(2)) <= tol)
            if (rank == 0) print "(a,2l2)", "rccsd_mpi: "//label//"slabs-only state, the host memory of rank 0's node holds no "// &
               "window: every rank refuses naming the bytes, no rank waits; the next (T) is right: ", good, restore_good
            ok = ok .and. good .and. restore_good
            ! the amplitudes of one rank's slab made asymmetric: the pair is checked in the store, where its halves meet
            keep = state%amps%t2own
            bump = 1.0e-3_dp
            if (rank == nranks - 1) state%amps%t2own(1, 2, 1, 1) = state%amps%t2own(1, 2, 1, 1) + bump
            state%result%has_triples = .false.
            call rccsd_triples_finish(state, status, vt)
            good = all_ranks(comm, status%has_error() .and. index(status%get_message(), "pair-symmetric") > 0 .and. &
                             .not. state%result%has_triples .and. state%amps%t2own_mapped)
            state%amps%t2own = keep
            call rccsd_triples_finish(state, status, vt)
            restore_good = all_ranks(comm, .not. status%has_error() .and. abs(state%result%e_t - single(2)) <= tol)
            if (rank == 0) print "(a,2l2)", "rccsd_mpi: "//label//"slabs-only state, one element of one rank's slab made "// &
               "asymmetric (its partner is on another rank): every rank refuses naming the symmetry; the next (T) is right: ", &
               good, restore_good
            ok = ok .and. good .and. restore_good
            ! one rank's slab has the wrong width: every rank refuses before the store is opened
            if (rank == nranks - 1) then
               ! off the device before the free and back on after the allocation: a freed array left in the present table
               ! overlaps the next one (the host build cannot show it)
               call state%amps%unmap_t2own()
               deallocate (state%amps%t2own)
               allocate (state%amps%t2own(no, no, nv, ncol - 1))
               state%amps%t2own = 0.0_dp
               call state%amps%map_t2own(mapped_ok)
               if (.not. mapped_ok) error stop "rccsd_mpi: the wrong-width slab could not be mapped"
            end if
            state%result%has_triples = .false.
            call rccsd_triples_finish(state, status, vt)
            good = all_ranks(comm, status%has_error() .and. index(status%get_message(), "columns of t2") > 0 .and. &
                             .not. state%result%has_triples)
            if (rank == nranks - 1) then
               call state%amps%unmap_t2own()
               deallocate (state%amps%t2own)
               allocate (state%amps%t2own(no, no, nv, ncol))
            end if
            state%amps%t2own = keep
            call state%amps%map_t2own(mapped_ok)
            if (.not. mapped_ok) error stop "rccsd_mpi: the own columns could not be mapped"
            call rccsd_triples_finish(state, status, vt)
            restore_good = all_ranks(comm, .not. status%has_error() .and. abs(state%result%e_t - single(2)) <= tol)
            if (rank == 0) print "(a,2l2)", "rccsd_mpi: "//label//"slabs-only state, one rank's slab of the wrong width: every "// &
               "rank refuses; the next (T) is right: ", good, restore_good
            ok = ok .and. good .and. restore_good
            deallocate (keep)
         end if
         call state%release()
      end do
   end subroutine slabs_triples_case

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
      real(dp) :: single(5)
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
         single = [solo%result%e_ccsd, solo%result%e_t, real(solo%result%iterations, dp), real(solo%result%diis_restarts, dp), &
                   solo%result%e_mp2]
         one_t1 = solo%amps%t1
         one_t2 = solo%amps%t2
         opts%has_comm = .true.
         call solo%release()
      end if
      call bcast(comm, single, 5, 0)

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
      ! the vblock (T) on amplitudes that exist only as the ranks' slabs
      good = .true.
      call slabs_triples_case(comm, label, bas, aux, pl, cmo, res%eps(:, 1), opts, la, single, good)
      if (rank == 0 .and. .not. good) print "(a)", "rccsd_mpi: "//label//"FAILED: the slabs-only (T) case"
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
      !! history: the amplitudes go down every iteration, nothing is distributed, the slab form is not intended), a history of
      !! 12 (a real DIIS restart in the one-rank run, the same on every rank), ranks after the first with OTHER history options
      !! (the run uses the first rank's, else the allreduce of the inner products would have different counts), and the ranks
      !! that CANNOT set the slab route up. THE SLAB ROUTE HAS NO FALLBACK: a rank without the device memory for the
      !! distributed history or for its slab form ends the run with a refusal, on every rank, whose reason names the bytes; the
      !! run is neither moved to the first rank's history nor to the whole new t2. Same iterations, same restarts, E_CCSD and the
      !! last step within the one-rank tolerances; `diis_distributed` where the history has two entries or more.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      integer, parameter :: NVAR = 13
      integer, parameter :: VAR_SIZE(NVAR) = [2, 3, 6, 1, 12, 6, 6, 6, 6, 6, 6, 6, 1], &
                            VAR_START(NVAR) = [1, 4, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1]
      logical, parameter :: VAR_HOST(NVAR) = [.false., .false., .true., .false., .false., .false., .false., .false., .false., &
                                              .false., .false., .false., .false.]
      !! what is odd about a rank: 0 nothing; 1 the ranks after the first have another history length, first iteration
      !! and host choice of their own (the first rank's are the run's); 2 the last rank has too little device memory for the
      !! distributed DIIS: REFUSED on every rank; 3 the first rank has: refused; 4 every rank has just the memory for the whole
      !! vector (the setup of `dd%init` passes) and the segments' staging then does not fit on the ranks with the longest
      !! segments (the setup fails after `dd%init` succeeded: the history must release what it built, `dd_memory_case`, and the
      !! run is refused on every rank where some rank failed); 5 the last rank has the memory for the distributed history and not
      !! for its slab form (its ledger is refused in `init`, before it allocates): refused; 7 the FIRST rank has not the memory
      !! for its slab form: refused; 8 the last rank passes the ledger of `init` and has too little memory when `slab_setup` allocates
      !! (the memory the ledger does not count): refused on every rank, by the fit check in `slab_enable`. (6, a slab form set up with no donors, is not a case any more: nothing is ever lent.)
      !! The cap of one byte below the ledger, on every rank, is `slab_refusal_case`.
      integer, parameter :: VAR_ODD(NVAR) = [0, 0, 0, 0, 0, 1, 2, 3, 4, 5, 7, 8, 1]
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc, rank, k
      logical :: supported, good, refused, expect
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
         if (VAR_ODD(k) == 8 .and. rank == comm%size() - 1) opts%slab_enable_free_cap = 1000_int64
         fallback = .false.
         if (VAR_ODD(k) == 4 .and. comm%size() > 1) then
            call dd_memory_case(comm, no, nv, VAR_SIZE(k), opts%dd_free_cap, fallback, ok)
         end if
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         ! the slab route is intended over several ranks with a history of two or more, and then a rank that cannot set it up
         ! refuses the run on every rank (VAR_ODD 2, 3, 4 where some rank failed, 5, 7)
         expect = comm%size() > 1 .and. VAR_SIZE(k) >= 2
         refused = expect .and. (VAR_ODD(k) == 2 .or. VAR_ODD(k) == 3 .or. VAR_ODD(k) == 5 .or. VAR_ODD(k) == 7 .or. VAR_ODD(k) == 8 .or. &
                                 (VAR_ODD(k) == 4 .and. fallback))
         if (refused) then
            good = state%result%refused .and. .not. state%result%converged .and. .not. state%result%diis_distributed .and. &
                   .not. state%result%slab_amps .and. index(state%result%message, "slab form of the update") > 0 .and. index(state%result%message, "GB") > 0
            good = all_ranks(comm, good) .and. same_text(comm, state%result%message)
            gap = 0.0_dp
         else
            gap = abs(state%result%e_ccsd - one(1))
            good = (state%result%converged .or. VAR_SIZE(k) == 12) .and. gap <= TOL_ONE_RANK_E .and. &
                   state%result%iterations == nint(one(3)) .and. state%result%diis_restarts == nint(one(4)) .and. &
                   abs(state%result%step_max - one(2)) <= 1.0e-12_dp .and. .not. state%result%refused .and. &
                   (state%result%diis_distributed .eqv. expect) .and. (state%result%slab_amps .eqv. expect)
            good = all_ranks(comm, good)
         end if
         if (rank == 0) print "(a,i0,a,i0,a,l1,a,i0,a,i0,a,l1,a,es9.2,a,l1)", "rccsd_mpi: DIIS size ", VAR_SIZE(k), " start ", &
            VAR_START(k), " host ", VAR_HOST(k), " over ", comm%size(), " ranks, odd ", VAR_ODD(k), ", refused ", refused, &
            ", |E_CCSD - one rank| ", gap, ": ", good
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
         call whole_oovv_for_updates(comm, multi, la, ok)
         call slab_update_case(comm, multi, la, ok)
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
      !! bytes of the whole packed vector, and the history on the host ring needs about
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
      good = good .and. .not. dd%active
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

   subroutine put_item(names, bytes, n, name, elements)
      !! One more (name, bytes) of the arrays the update holds
      character(len=16), intent(inout) :: names(:)
      integer(int64), intent(inout) :: bytes(:)
      integer, intent(inout) :: n
      character(len=*), intent(in) :: name
      integer(int64), intent(in) :: elements

      n = n + 1
      names(n) = name
      bytes(n) = 8_int64*elements
   end subroutine put_item

   function slab_ledger_holds(upd, ints, amps, nranks, rank, total_bytes) result(good)
      !! The slab ledger (trc_rccsd_ledger) of this rank is what the update HOLDS after `init(slab_route)`, `set_share` and
      !! `slab_enable`: every item of the ledger is the size of the array of that name that is allocated, item by item, and no
      !! allocated array of the update is outside the ledger (the sum of what is allocated is the ledger's total). Nothing is
      !! lent, nothing of the whole form exists (no taut, taus2, btd, dressing arrays, W scratch, Wvoov, Wvovo, sm2).
      !! `total_bytes` is the ledger's total.
      type(trc_rccsd_update_t), intent(in) :: upd
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps  !! its own columns of t2 (`own_init`) are an item of the ledger
      integer, intent(in) :: nranks, rank
      integer(int64), intent(out) :: total_bytes
      logical :: good

      type(trc_rccsd_ledger_t) :: led
      character(len=16) :: names(RCCSD_LEDGER_MAX)
      integer(int64) :: bytes(RCCSD_LEDGER_MAX), held_total
      integer :: n, k, j
      logical :: found

      n = 0
      names = ""
      bytes = 0_int64
      if (allocated(upd%scr%lov)) call put_item(names, bytes, n, "scr lov", size(upd%scr%lov, kind=int64))
      if (allocated(upd%scr%part_s)) call put_item(names, bytes, n, "scr part", size(upd%scr%part_s, kind=int64) + &
                                                   size(upd%scr%part_d, kind=int64))
      if (allocated(upd%scr%lq)) call put_item(names, bytes, n, "scr lq", size(upd%scr%lq, kind=int64))
      if (allocated(upd%scr%pack1)) call put_item(names, bytes, n, "scr pack1", size(upd%scr%pack1, kind=int64))
      if (allocated(upd%scr%n1p)) call put_item(names, bytes, n, "scr n1p", size(upd%scr%n1p, kind=int64))
      if (allocated(upd%scr%lam)) call put_item(names, bytes, n, "scr lam", size(upd%scr%lam, kind=int64))
      if (allocated(upd%scr%n1)) call put_item(names, bytes, n, "scr n1", size(upd%scr%n1, kind=int64))
      if (allocated(upd%scr%bovp)) call put_item(names, bytes, n, "scr bovp", size(upd%scr%bovp, kind=int64))
      if (allocated(upd%scr%u)) call put_item(names, bytes, n, "scr u", size(upd%scr%u, kind=int64))
      if (allocated(upd%lamp)) call put_item(names, bytes, n, "lamp", size(upd%lamp, kind=int64))
      if (allocated(upd%sm1)) call put_item(names, bytes, n, "sm1", size(upd%sm1, kind=int64))
      if (allocated(upd%w%woooo)) call put_item(names, bytes, n, "woooo", size(upd%w%woooo, kind=int64))
      if (allocated(upd%wbuf)) call put_item(names, bytes, n, "wbuf", size(upd%wbuf, kind=int64))
      if (allocated(upd%t1buf)) call put_item(names, bytes, n, "t1buf", size(upd%t1buf, kind=int64))
      if (allocated(upd%lad%h)) call put_item(names, bytes, n, "lad h", size(upd%lad%h, kind=int64))
      if (allocated(upd%ls%ctile)) call put_item(names, bytes, n, "ls ctile", size(upd%ls%ctile, kind=int64))
      if (allocated(upd%ls%cbuf)) call put_item(names, bytes, n, "ls cbuf", size(upd%ls%cbuf, kind=int64))
      if (allocated(upd%ls%w2)) call put_item(names, bytes, n, "ls w2", size(upd%ls%w2, kind=int64))
      if (allocated(upd%ls%taus)) call put_item(names, bytes, n, "ls taus", size(upd%ls%taus, kind=int64))
      if (allocated(upd%ls%ovovp)) call put_item(names, bytes, n, "ls ovovp", size(upd%ls%ovovp, kind=int64))
      if (allocated(upd%ls%ymat)) call put_item(names, bytes, n, "ls ymat", size(upd%ls%ymat, kind=int64))
      if (allocated(upd%ls%gmat)) call put_item(names, bytes, n, "ls gmat", size(upd%ls%gmat, kind=int64))
      if (allocated(upd%ls%bown)) call put_item(names, bytes, n, "ls bown", size(upd%ls%bown, kind=int64))
      if (allocated(upd%ls%panel)) call put_item(names, bytes, n, "ls panel", size(upd%ls%panel, kind=int64))
      if (allocated(upd%inter%tau)) call put_item(names, bytes, n, "inter tau", size(upd%inter%tau, kind=int64))
      if (allocated(upd%inter%foo)) call put_item(names, bytes, n, "inter small", size(upd%inter%foo, kind=int64) + &
                                                  size(upd%inter%fvv, kind=int64) + size(upd%inter%fov, kind=int64) + &
                                                  size(upd%inter%loo, kind=int64) + size(upd%inter%lvv, kind=int64))
      if (allocated(upd%xf%stage)) call put_item(names, bytes, n, "xf stage", size(upd%xf%stage, kind=int64))
      if (allocated(upd%ex%sbuf)) call put_item(names, bytes, n, "ex sbuf", size(upd%ex%sbuf, kind=int64))
      if (allocated(upd%ex%rbuf)) call put_item(names, bytes, n, "ex rbuf", size(upd%ex%rbuf, kind=int64))
      if (allocated(upd%t2s)) call put_item(names, bytes, n, "t2s", size(upd%t2s, kind=int64))
      if (allocated(amps%t2own)) call put_item(names, bytes, n, "amps t2own", size(amps%t2own, kind=int64))
      if (allocated(upd%vis)) call put_item(names, bytes, n, "ring vis", size(upd%vis, kind=int64))
      if (allocated(upd%vv_rows)) call put_item(names, bytes, n, "vv rows", size(upd%vv_rows, kind=int64))
      call rccsd_ledger_slab(trc_rccsd_ledger_spec_t(no=ints%no, nv=ints%nv, naux=ints%naux, nranks=nranks, rank=rank, &
                                                     ladder=upd%lopts), led)
      total_bytes = led%total
      good = led%ok
      ! every item of the ledger is held at its size, and nothing is held that the ledger does not have
      do k = 1, led%n
         if (led%items(k)%late) cycle   ! the DIIS history: allocated after the update, reserved by the fit check
         found = .false.
         do j = 1, n
            if (trim(names(j)) == trim(led%items(k)%name)) then
               found = bytes(j) == led%items(k)%bytes
               exit
            end if
         end do
         if (.not. found) print "(a,i0,a,a,a,i0)", "rccsd_mpi: ledger mismatch on rank ", rank, ": ", trim(led%items(k)%name), &
            " ledger bytes ", led%items(k)%bytes
         good = good .and. found
      end do
      held_total = sum(bytes(1:n))
      if (n /= led%n - count(led%items(1:led%n)%late)) print "(a,i0,a,i0,a,i0)", "rccsd_mpi: ledger on rank ", rank, " has ", led%n, " items, the update holds ", n
      good = good .and. held_total == total_bytes .and. n == led%n - count(led%items(1:led%n)%late)
      good = good .and. .not. allocated(upd%ls%taut) .and. .not. allocated(upd%ls%taus2) .and. .not. allocated(upd%ls%btd) .and. &
             .not. allocated(upd%ls%ovpack) .and. .not. allocated(upd%ls%zmat) .and. .not. allocated(upd%ls%cmat) .and. &
             .not. allocated(upd%ws%b1) .and. .not. allocated(upd%w%wvoov) .and. .not. allocated(upd%w%wvovo) .and. &
             .not. allocated(upd%sm2) .and. all(upd%donor == 0) .and. .not. upd%lent
   end function slab_ledger_holds

   subroutine whole_oovv_for_updates(comm, state, la, ok)
      !! The slab route leaves the solve with the whole (ia|jb) (formed from b_ov for the (T), `form_whole_ovov`) and no oovv:
      !! the cases that run the update again from the solve's state read the whole oovv, so it is formed here, on every rank,
      !! and refusing it fails the run
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(inout) :: ok

      logical :: formed
      character(len=200) :: why

      call state%ints%form_whole_oovv(la, formed, why)
      formed = all_ranks(comm, formed .and. allocated(state%ints%oovv) .and. allocated(state%ints%ovov) .and. &
                         .not. state%ints%own_cols)
      if (comm%rank() == 0 .and. .not. formed) print "(a)", "rccsd_mpi: the whole oovv could not be formed after the solve: "//trim(why)
      ok = ok .and. formed
   end subroutine whole_oovv_for_updates

   subroutine slab_update_case(comm, state, la, ok)
      !! One iteration over the ranks in the SLAB form (trc_rccsd_slab; `init(slab_route)`, `set_share`, `slab_enable`,
      !! `slab_commit`, then `step` on rank 0 and `follow` on the others), from the converged `state` of every rank: the
      !! ranks' slabs of the new t2, put together (the columns are disjoint, so the sum is exact), must be
      !!   - BITWISE pair-exact, t2n(i,j,a,b) == t2n(j,i,b,a), on every rank: the owner of b and the owner of a add the same
      !!     two numbers (the ladder reduced onto its owners, the ring rows each rank adds to its own S, the transpose exchange);
      !!   - the new t2 of the whole update on rank 0 (no communicator), and the new t1, to 1e-13.
      !! A transpose that lost one off-diagonal block, a ring row added at the wrong place of S, or a ladder column summed onto the
      !! wrong rank fails the first and the second.
      !! Rank 0 is made as the driver makes it for a run whose slab form is intended (`slab_route`: no W scratch, Woooo alone of
      !! W, pack1 a slab) and is given the t1-only `newamps` the driver gives it. Before the iteration, the setup itself: a rank
      !! without the device memory for its slab form (the last one, a test-hook cap on it alone) REFUSES in `init`, with the
      !! bytes in the reason, before it allocated anything, and every rank hears it (there is no whole form to fall back to);
      !! and on every rank the arrays held after `slab_enable` are exactly the ledger of trc_rccsd_ledger (`slab_ledger_holds`).
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(inout) :: ok

      type(trc_rccsd_update_t) :: upd, ref
      type(trc_rccsd_amps_t) :: newamps, whole, t1only
      type(trc_rccsd_ladder_options_t) :: lopts
      character(len=RCCSD_MPI_TEXT_LEN) :: text, text2
      logical :: mapped_ok
      integer, allocatable :: lo(:), hi(:)
      real(dp), allocatable :: full(:, :, :, :), flat(:), t2keep(:, :, :, :)
      integer :: rank, n, no, nv, nb, bl, b, i, j, a, nbad
      logical :: good, enabled, anyone
      real(dp) :: gap, gap1, extra
      integer(int64) :: total

      rank = comm%rank()
      n = comm%size()
      if (n < 2) return
      no = state%ints%no
      nv = state%ints%nv
      lopts%form = RCCSD_LADDER_HALF
      allocate (lo(n), hi(n))
      ! a rank without the device memory for its slab form refuses in `init`, before it allocates, naming the bytes
      if (rank == n - 1) call device_memory_set_cap(1000_int64)
      call init_agreed(upd, state%ints, lopts, comm)
      call device_memory_set_cap(0_int64)
      text = ""
      if (upd%status%has_error()) text = "rank "//to_string(rank)//": "//upd%status%get_message()
      good = upd%status%has_error() .eqv. (rank == n - 1)
      if (rank == n - 1) good = good .and. .not. allocated(upd%scr%lov) .and. .not. allocated(upd%ls%ctile) .and. &
                                .not. allocated(upd%inter%tau) .and. upd%stamp == 0
      anyone = rccsd_mpi_agree_text(comm, text, upd%status%has_error())
      good = all_ranks(comm, good .and. anyone .and. index(text, "needs") > 0 .and. index(text, "bytes (") > 0 .and. &
                       index(text, "are free") > 0 .and. index(text, "slab form of the update") > 0)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2j, a rank without the memory for its slab form refuses in init, naming the bytes, "// &
         "holding nothing, and every rank hears it: ", good
      ok = ok .and. good
      call upd%release()
      call init_agreed(upd, state%ints, lopts, comm)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi)
      call upd%set_share(comm, rank == 0, lo, hi)
      call upd%slab_enable(state%ints, enabled)
      good = all_ranks(comm, enabled)
      if (.not. good) then
         if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2j, the slab form could not be enabled: ", good
         ok = .false.
         call upd%release()
         return
      end if
      ! the rank's own columns of t2, as the driver's setup makes them, then what is held is the ledger, item by item (and
      ! nothing is lent)
      call state%amps%own_init(upd%slab%ncol, enabled)
      good = enabled
      ! what the iterations of the slab route hold: no whole tau, no transfer staging, and t1-only amplitudes (the whole t2 is
      ! made by the gather at the end), the DIIS no whole vector (the type has no member for one)
      call t1only%init(no, nv, t1_only=.true.)
      good = good .and. upd%inter%own .and. size(upd%inter%tau, kind=int64) == int(no, int64)*no*nv*upd%slab%ncol .and. &
             .not. allocated(upd%xf%stage) .and. allocated(t1only%t1) .and. .not. allocated(t1only%t2) .and. &
             .not. t1only%t2_mapped
      ! the whole t2 on the host only (a result whose device copy did not fit): map_t2 refuses under a small free memory, keeps
      ! the host copy, and push/pull skip it; with room it maps and the check passes
      allocate (t1only%t2(no, no, nv, nv))
      t1only%t2 = 1.0_dp
      call device_memory_set_cap(8_int64)
      call t1only%map_t2(enabled, text)
      call device_memory_set_cap(0_int64)
      call t1only%t2_check(mapped_ok, text2)
      good = good .and. .not. enabled .and. len_trim(text) > 0 .and. .not. t1only%t2_mapped .and. .not. mapped_ok .and. &
             index(text2, "map_t2") > 0 .and. allocated(t1only%t2)
      call t1only%push()
      call t1only%pull()
      call t1only%map_t2(enabled, text)
      call t1only%t2_check(mapped_ok, text2)
      good = good .and. enabled .and. t1only%t2_mapped .and. mapped_ok .and. all(t1only%t2 == 1.0_dp)
      call t1only%release()
      good = good .and. slab_ledger_holds(upd, state%ints, state%amps, n, rank, total)
      extra = real(total, dp)
      good = all_ranks(comm, good)
      call allreduce(comm, extra, op=MPI_MAX)
      if (rank == 0) print "(a,i0,a,i0,a,l1)", "rccsd_mpi: fail 2j, the slab form holds exactly its ledger: ", nint(extra, int64), &
         " bytes on the rank with the most, of which the slab ", 8*no*no*nv*upd%slab%ncol, ": ", good
      ok = ok .and. good
      call upd%slab_commit()
      call state%amps%pull()
      call state%amps%own_from_host(upd%slab)
      ! the ranks' iteration reads t2 only through the ring pass and the own columns: the WHOLE device t2 is poisoned for it
      call state%amps%pull()
      t2keep = state%amps%t2
      state%amps%t2 = 1.0e30_dp
      !$acc update device(state%amps%t2)
      ! the ranges the driver runs the slab form with (trc_rccsd_share, `rows`)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi, rows=.true.)
      call upd%set_ranges(lo, hi)
      if (rank == 0) then
         call newamps%init(no, nv, t1_only=.true.)
         call upd%step(state%ints, state%amps, newamps, la)
      else
         call upd%follow(state%ints, state%amps, la)
      end if
      state%amps%t2 = t2keep
      !$acc update device(state%amps%t2)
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
      call state%amps%own_free()
      call upd%release()
   end subroutine slab_update_case

   subroutine slab_twice_case(comm, state, la, bt, ok)
      !! TWO iterations in a row of the slab form from the same amplitudes, each compared with the whole update on rank 0 (no
      !! communicator), as `slab_update_case` does for one. Nothing is lent in the slab route, so a rank's scr%lq is its OWN
      !! array: the slab window uses it as a work array and the next iteration's partial Foo, Fvv, Fov read it again
      !! (`rccsd_inter_part`), so the second iteration is right only if lq was refilled from lov after the window (a follower's
      !! `slab_window`, the first rank's `step_front_dist`). Rank 0 is the first rank of a run whose slab form is intended
      !! (`slab_route`, a t1-only `newamps`). With `bt` the ladder is genuinely tiled (tiles of 3 rows c and a d_batch of 2 for
      !! the passes), so the owned form's tiles fill and refill: the slab window must read b_vv whatever the ladder does with
      !! its own copies of its rows. Tolerances as `slab_update_case`.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(in) :: bt
      logical, intent(inout) :: ok

      type(trc_rccsd_update_t) :: upd, ref
      type(trc_rccsd_amps_t) :: newamps, whole
      type(trc_rccsd_ladder_options_t) :: lopts
      integer, allocatable :: lo(:), hi(:)
      real(dp), allocatable :: full(:, :, :, :), flat(:), t2keep(:, :, :, :)
      integer :: rank, n, no, nv, bl, it
      logical :: good, enabled
      real(dp) :: gap(2), gap1(2)

      rank = comm%rank()
      n = comm%size()
      if (n < 2) return
      no = state%ints%no
      nv = state%ints%nv
      lopts%form = RCCSD_LADDER_HALF
      if (bt) then
         lopts%c_tile = 3
         lopts%d_batch = 2
      end if
      allocate (lo(n), hi(n))
      call init_agreed(upd, state%ints, lopts, comm)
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
      call state%amps%own_init(upd%slab%ncol, enabled)
      call state%amps%pull()
      call state%amps%own_from_host(upd%slab)
      ! the ranges the driver runs the slab form with (trc_rccsd_share, `rows`)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi, rows=.true.)
      call upd%set_ranges(lo, hi)
      gap = 0.0_dp
      gap1 = 0.0_dp
      if (rank == 0) then
         call newamps%init(no, nv, t1_only=.true.)
         call ref%init(state%ints, lopts)
         call whole%init(no, nv)
         call ref%step(state%ints, state%amps, whole, la)
         call whole%pull()
      end if
      good = .true.
      allocate (full(no, no, nv, nv))
      call state%amps%pull()
      t2keep = state%amps%t2
      state%amps%t2 = 1.0e30_dp
      !$acc update device(state%amps%t2)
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
      state%amps%t2 = t2keep
      !$acc update device(state%amps%t2)
      if (rank == 0) then
         call whole%release()
         call ref%release()
         call newamps%release()
      end if
      good = all_ranks(comm, good)
      call allreduce(comm, gap, op=MPI_MAX)
      if (rank == 0) print "(a,l1,a,i0,a,es9.2,a,es9.2,a,l1)", "rccsd_mpi: fail 2j2, two slab iterations in a row, tiled ladder ", bt, &
         ", ", n, " ranks: max |t2 - the whole update's| ", gap(1), " then ", gap(2), ", both within 1e-13: ", good
      ok = ok .and. good
      call state%amps%own_free()
      call upd%release()
   end subroutine slab_twice_case

   subroutine init_agreed(upd, ints, lopts, comm)
      !! `init` of the slab route over `comm` as the driver makes it: the cap on the owned plan's tile arrays agreed over the
      !! ranks first (one collective call, every rank), then the rank's own `init`, which makes no collective call
      type(trc_rccsd_update_t), intent(inout) :: upd
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_ladder_options_t), intent(in) :: lopts
      type(comm_t), intent(in) :: comm

      type(trc_rccsd_ladder_options_t) :: agreed

      agreed = lopts
      agreed%tile_cap_bytes = rccsd_update_tile_cap(ints, lopts, comm%rank(), comm%size(), comm)
      call upd%init(ints, agreed, follower=comm%rank() /= 0, comm=comm, slab_route=.true.)
   end subroutine init_agreed

   subroutine slab_refusal_case(comm, state, ok)
      !! Case 2k, on the converged `state` of every rank: THERE IS NO FALLBACK from the slab form. Under a cap of ONE BYTE BELOW the
      !! rank's slab ledger (`rccsd_slab_ledger`, trc_rccsd_ledger) `init(slab_route)` refuses on EVERY rank, before it has
      !! allocated anything, with a reason that names the bytes the slab form needs and the bytes free (the run ends with that
      !! refusal: the driver's agreement gives every rank the lowest rank's reason); under a cap of exactly the ledger the
      !! whole setup (`init`, `set_share`, `slab_enable`) succeeds on every rank, and what it holds is the ledger. A first
      !! rank made for the slab route holds no W scratch and no Wvoov and Wvovo whatever it was refused or not.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_state_t), intent(inout) :: state
      logical, intent(inout) :: ok

      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_ladder_options_t) :: lopts
      type(trc_rccsd_ledger_t) :: led, led_rank
      type(trc_rccsd_ledger_spec_t) :: spec
      character(len=RCCSD_MPI_TEXT_LEN) :: text
      integer, allocatable :: lo(:), hi(:)
      integer :: rank, n, no, nv
      integer(int64) :: total, held, floor_total
      logical :: good, enabled, anyone, need_ok

      rank = comm%rank()
      n = comm%size()
      if (n < 2) return
      no = state%ints%no
      nv = state%ints%nv
      lopts%form = RCCSD_LADDER_HALF
      allocate (lo(n), hi(n))
      call rccsd_ledger_slab(trc_rccsd_ledger_spec_t(no=no, nv=nv, naux=state%ints%naux, nranks=n, rank=rank, ladder=lopts), led)
      total = led%total + led%late
      ! the least free memory (after the integral slabs) the update is accepted at: `rccsd_ledger_rank_need`, the rule the refusal's
      ! advice searches rank counts by, minus the rank's own integral slabs, which are already out of the free memory
      spec = trc_rccsd_ledger_spec_t(no=no, nv=nv, naux=state%ints%naux, nranks=n, rank=rank, ints_own=state%ints%own_cols, &
                                     ladder=lopts)
      call rccsd_ledger_rank_need(spec, floor_total, need_ok)
      call rccsd_ledger_slab(spec, led_rank)
      floor_total = floor_total - led_rank%early
      ! one byte below that: refused on every rank, nothing held, the bytes named (and exactly at it accepted by `init` alone)
      call device_memory_set_cap(floor_total - 1_int64)
      call init_agreed(upd, state%ints, lopts, comm)
      call device_memory_set_cap(0_int64)
      text = ""
      if (upd%status%has_error()) text = "rank "//to_string(rank)//": "//upd%status%get_message()
      good = led%ok .and. need_ok .and. upd%status%has_error() .and. .not. allocated(upd%scr%lov) .and. .not. allocated(upd%ls%ctile) .and. &
             .not. allocated(upd%lad%h) .and. .not. allocated(upd%w%woooo) .and. upd%stamp == 0 .and. &
             index(text, "needs "//to_string(floor_total)//" bytes") > 0 .and. &
             index(text, to_string(floor_total - 1_int64)//" bytes") > 0 .and. index(text, "The largest items are") > 0
      anyone = rccsd_mpi_agree_text(comm, text, upd%status%has_error())
      good = all_ranks(comm, good .and. anyone)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2k, one byte below the least free memory of its slab ledger (a one-row tile within the reserve) every rank refuses, holding nothing, "// &
         "and the reason names the bytes needed and free (no fallback): ", good
      ok = ok .and. good
      call upd%release()
      call device_memory_set_cap(floor_total)
      call init_agreed(upd, state%ints, lopts, comm)
      call device_memory_set_cap(0_int64)
      good = all_ranks(comm, .not. upd%status%has_error() .and. upd%stamp /= 0)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2k, at exactly the least free memory the rule needs init accepts on every rank: ", good
      ok = ok .and. good
      call upd%release()
      ! at the ledger plus its reserve (the tile arrays take TILE_FREE_FRACTION of what the other items leave: the free memory
      ! at which the agreed plan is the default one): the whole setup succeeds, on every rank, and holds exactly the ledger
      call device_memory_set_cap(total - led%tile_bytes + int(1.02_dp*real(led%tile_bytes, dp)/TILE_FREE_FRACTION, int64))
      call init_agreed(upd, state%ints, lopts, comm)
      call rccsd_share_ranges(no, nv, state%ints%naux, n, lo, hi)
      if (.not. upd%status%has_error()) call upd%set_share(comm, rank == 0, lo, hi)
      enabled = .false.
      if (.not. upd%status%has_error()) call upd%slab_enable(state%ints, enabled)
      if (enabled) call state%amps%own_init(upd%slab%ncol, enabled)
      call device_memory_set_cap(0_int64)
      good = enabled .and. .not. upd%status%has_error()
      if (good) good = slab_ledger_holds(upd, state%ints, state%amps, n, rank, held) .and. held == led%total
      if (good .and. rank == 0) good = .not. upd%whole .and. .not. allocated(upd%ws%b1) .and. .not. allocated(upd%w%wvoov)
      good = all_ranks(comm, good)
      if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2k, at exactly its slab ledger every rank sets the slab form up and holds the ledger: ", good
      ok = ok .and. good
      call state%amps%own_free()
      call upd%release()
   end subroutine slab_refusal_case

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
      ! a rank with an empty ladder range that owns no virtual is sent nothing (trc_rccsd_dist), which happens once the ranks
      ! outnumber the virtuals' pairs (16 ranks, v 19): it is left out of the comparison
      if (hi(rank + 1) < lo(rank + 1) .and. upd%layout%nb(rank) == 0) gap = 0.0_dp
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
      integer :: most(1)
      type(comm_t) :: node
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
      ! auto, not fitting: shared exactly when some node holds several ranks (shared_decide), and the same energy. One rank
      ! per node (a run over several nodes) has nothing to share, so the copy stays private there.
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, plain)
      opts%vv_stream = 1
      opts%vv_free_cap = 1000_int64
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      node = comm%split()
      most(1) = node%size()
      call node%finalize()
      call allreduce(comm, most, op=MPI_MAX)
      good = all_ranks(comm, (state%result%refused .eqv. (nranks == 1)) .and. &
                       (state%result%vv_shared .eqv. (nranks > 1 .and. most(1) > 1)))
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: stream place, auto and not fitting: shared exactly where a node holds "// &
         "several ranks: ", good
      ok = ok .and. good
      call plain%release()
      call state%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine stream_place_case

   subroutine host_fit_case(comm, im, ok)
      !! The host memory in the decision of where (vv|P) goes (`shared_decide`, `stream_place`): a (vv|P) that FITS on the
      !! device, with the node's MemAvailable told (`host_avail_cap`) that it holds one private copy and the margin, or half a
      !! copy. A whole device copy costs every rank of a node a private host copy too, so:
      !!   auto, one copy fits      shared where a node holds several ranks (the window stays: the slab form on its rows, no
      !!                            private b_vv, the energy of the plain run); one rank per node keeps its private copy
      !!   auto, half a copy        the same where a node holds several ranks; with one rank per node nothing can be shared:
      !!                            refused on every rank before the build, naming the bytes
      !!   on, one copy fits        the window stays (the copies would not fit beside it): no private b_vv, the same energy
      !!   off, one copy fits       refused where a node holds several ranks; one rank per node runs on its private copy
      !! On one rank nothing changes (no communicator to ask the hosts over). On the unfixed rule a fitting (vv|P) went private
      !! whatever the host held: the uracil dimer at aug-cc-pVQZ was killed by the OOM killer on 251 GB nodes.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: plain, state
      type(trc_rccsd_options_t) :: opts
      type(comm_t) :: node
      integer, allocatable :: zint(:)
      integer :: nocc, nranks, k, most(1)
      integer(int64) :: vvp, cap
      logical :: supported, good, several
      character(len=24) :: tag

      nranks = comm%size()
      if (nranks < 2) return
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      node = comm%split()
      most(1) = node%size()
      call node%finalize()
      call allreduce(comm, most, op=MPI_MAX)
      several = most(1) > 1
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, plain)
      vvp = 8_int64*int(plain%ints%nv, int64)**2*int(plain%ints%naux, int64)
      do k = 1, 4
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         opts%vv_stream = 1
         cap = HOST_MARGIN_BYTES + vvp
         select case (k)
         case (1)
            tag = "auto, one copy"
            opts%vv_shared = 0
         case (2)
            tag = "auto, half a copy"
            opts%vv_shared = 0
            cap = HOST_MARGIN_BYTES + vvp/2
         case (3)
            tag = "on, one copy"
            opts%vv_shared = 1
         case default
            tag = "off, one copy"
            opts%vv_shared = -1
         end select
         opts%host_avail_cap = cap
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         if ((k == 2 .and. .not. several) .or. (k == 4 .and. several)) then
            good = all_ranks(comm, state%result%refused .and. .not. state%ints%vv_store%is_open() .and. &
                             state%ints%stamp == 0) .and. &
                   has_text(comm, state%result%message, "private host copies of (vv|P) do not fit")
         else if (k == 3 .or. several) then
            ! the window stays through the run, no rank holds a private copy, the slab form gives the plain energy
            good = all_ranks(comm, state%result%converged .and. state%result%vv_shared .and. &
                             state%ints%vv_store%is_open() .and. .not. allocated(state%ints%b_vv) .and. &
                             abs(state%result%e_ccsd - plain%result%e_ccsd) <= TOL_ONE_RANK_E)
         else
            ! one rank per node: nothing to share, each rank's one private copy fits
            good = all_ranks(comm, state%result%converged .and. .not. state%result%vv_shared .and. &
                             allocated(state%ints%b_vv) .and. &
                             abs(state%result%e_ccsd - plain%result%e_ccsd) <= TOL_ONE_RANK_E)
         end if
         if (comm%rank() == 0) print "(3a,l1)", "rccsd_mpi: host fit, ", trim(tag), &
            merge(" (a node of several ranks): ", " (one rank per node):       ", several), good
         ok = ok .and. good
         call state%release()
      end do
      call plain%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine host_fit_case

   subroutine split_run_case(comm, im, ok)
      !! (vv|P) split over the nodes (`vv_shared` 2), each rank taken for a node by the test hook, then two groups of ranks, so
      !! that one machine reads rows of "other nodes" with MPI_Get. Against the PRIVATE streamed run at the same tiles: the
      !! solved rows, the energy, the iterations and the amplitudes (not the same bits, not even on a host build: a node solves
      !! its own rows in one call, and the host BLAS blocks a solve by its row count; measured 2.9e-14 at most in the rows
      !! and 2.8e-17 in the amplitudes), with the window kept through the run although (vv|P) fits on the device, no private
      !! copy, and the vtile, vblock and ijk (T) from it (`shared_triples_case`). Without a slab form (DIIS length 1) it is refused on every rank, and so it is
      !! before the build when a node cannot hold its part. AUTO splits when the host is told small.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: im
      logical, intent(inout) :: ok

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: priv, state
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc, nranks, k
      integer(int64) :: vvp
      logical :: supported, good
      real(dp) :: gap, gap_vv
      real(dp), allocatable :: rows(:, :)

      nranks = comm%size()
      if (nranks < 2) return
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      opts%vv_stream = 1
      do k = 1, 2
         ! the default tile, then tiles of 3 rows and blocks of 30 functions: several of each on every node
         opts%ladder%c_tile = merge(0, 3, k == 1)
         opts%aux_block = merge(0, 30, k == 1)
         opts%vv_node_color = merge(comm%rank(), min(comm%rank(), 1), k == 1)
         opts%vv_shared = -1
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, priv)
         opts%vv_shared = 2
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = all_ranks(comm, priv%result%converged .and. state%result%converged .and. state%result%vv_split .and. &
                          state%result%vv_shared .and. state%result%vv_unmapped .and. .not. priv%result%vv_split .and. &
                          state%ints%vv_store%is_split() .and. .not. allocated(state%ints%b_vv) .and. &
                          state%result%iterations == priv%result%iterations .and. &
                          abs(state%result%e_ccsd - priv%result%e_ccsd) <= TOL_ONE_RANK_E)
         if (comm%rank() == 0) print "(a,i0,a,l1)", "rccsd_mpi: split ", k, ": the rows over the nodes through the run, no "// &
            "private copy, the private stream's energy: ", good
         ok = ok .and. good
         call state%amps%pull()
         call priv%amps%pull()
         gap = max(maxval(abs(state%amps%t1 - priv%amps%t1)), maxval(abs(state%amps%t2 - priv%amps%t2)))
         allocate (rows(state%ints%nv*state%ints%nv, state%ints%naux))
         call rccsd_vvstore_gather(state%ints%vv_store, state%ints%nv, 1, rows)
         gap_vv = maxval(abs(rows - priv%ints%b_vv))
         deallocate (rows)
         if (comm%rank() == 0) print "(a,i0,2(a,es9.2))", "rccsd_mpi: split ", k, ": largest difference, amplitudes ", gap, &
            ", solved (vv|P) ", gap_vv
         good = all_ranks(comm, gap <= TOL_ONE_RANK_AMP .and. gap_vv <= TOL_SPLIT_ROWS)
         if (comm%rank() == 0) print "(a,i0,a,l1)", "rccsd_mpi: split ", k, ": the private stream's amplitudes and rows: ", good
         ok = ok .and. good
         call shared_triples_case(comm, state, priv, ok)
         call priv%release()
         call state%release()
      end do
      opts%ladder%c_tile = 0
      opts%aux_block = 0
      opts%vv_node_color = comm%rank()
      ! no slab form: nothing on the device to read the whole array, refused after the build with every window closed
      opts%diis_size = 1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      good = all_ranks(comm, state%result%refused .and. .not. state%ints%vv_store%is_open()) .and. &
             has_text(comm, state%result%message, "slab form")
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: split without a slab form (DIIS 1): refused on every rank: ", good
      ok = ok .and. good
      call state%release()
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      opts%vv_stream = 1
      opts%vv_node_color = comm%rank()
      ! the last node alone has no room for its part
      opts%vv_shared = 2
      if (comm%rank() == nranks - 1) opts%host_avail_cap = 1000_int64
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      good = all_ranks(comm, state%result%refused .and. state%ints%stamp == 0) .and. &
             has_text(comm, state%result%message, "does not fit their host memory")
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: split, one node without room for its part: refused on every rank: ", good
      ok = ok .and. good
      call state%release()
      ! auto over nodes of one rank each, the device too small for (vv|P): private rows where the hosts have ample room, split
      ! where a whole copy is above a quarter of a host. These systems' (vv|P) is far below the 256 MiB margin, so the second
      ! host cannot hold even its part and the refusal of the split is what says that auto chose it
      opts%host_avail_cap = 0_int64
      opts%vv_shared = -1
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, priv)
      vvp = 8_int64*int(priv%ints%nv, int64)**2*int(priv%ints%naux, int64)
      opts%vv_shared = 0
      opts%vv_free_cap = vvp/2
      opts%host_avail_cap = 64_int64*(vvp + HOST_MARGIN_BYTES)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      good = all_ranks(comm, state%result%converged .and. .not. state%result%vv_split .and. &
                       abs(state%result%e_ccsd - priv%result%e_ccsd) <= TOL_ONE_RANK_E)
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: auto over nodes with ample host memory: not split: ", good
      ok = ok .and. good
      call state%release()
      opts%host_avail_cap = 2_int64*vvp
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      good = all_ranks(comm, state%result%refused) .and. has_text(comm, state%result%message, "split over")
      if (comm%rank() == 0) print "(a,l1)", "rccsd_mpi: auto over nodes with little host memory: chooses the split: ", good
      ok = ok .and. good
      call state%release()
      call priv%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine split_run_case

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
      integer :: nocc, rank, nranks, k
      logical :: supported, good

      rank = comm%rank()
      nranks = comm%size()
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      call scf_over_comm(comm, bas, nocc, res)
      call la%init(2)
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
      ! refusals with the window open). A one-rank run has no slab route and nothing for this cap to refuse: the case needs
      ! several ranks
      do k = 1, merge(2, 0, nranks > 1)
         ! the slab form's ledger (trc_rccsd_ledger) is below the build's peak at this size, so the memory a setup lacks is the
         ! slab route's own test hook: a cap on the update's setup alone, on every rank and then on the last only
         opts%device_free_cap = 0_int64
         opts%slab_free_cap = 0_int64
         if (k == 1 .or. rank == nranks - 1) opts%slab_free_cap = 1000_int64
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = all_ranks(comm, state%result%refused .and. state%result%no > 0 .and. state%ints%stamp == 0 .and. &
                          .not. state%ints%vv_store%is_open() .and. .not. state%ints%has_vv())
         if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail shared c", k, ", refused after the build (a (vv|P) that fits: window closed before the setups) "// &
            "(every rank, then the last only): the window is closed on every rank, the state empty: ", good
         ok = ok .and. good
         opts%slab_free_cap = 0_int64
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
      integer :: nocc, rank, nranks, failing, k, l
      real(dp) :: e_mixed, e_local, e_mp2_whole, gap
      real(dp), allocatable :: t2ref(:, :, :, :)
      type(trc_rccsd_layout_t) :: lay_n
      type(trc_rccsd_dslab_t) :: sl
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

      ! 2r. the gather mode is 0 (auto) or -1 (off): any other value (there is no "on") on ONE rank (the last, then rank 0) is
      ! refused before any work, on every rank, with the reason of the rank that held it
      do k = 1, 3
         failing = merge(nranks - 1, 0, k == 1)
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         ! 1 and 2, then -2: a negative value that is not -1 must not be taken for off
         if (rank == failing) opts%gather = merge(k, -2, k < 3)
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = state%result%refused .and. .not. state%result%converged .and. state%ints%stamp == 0 .and. &
                .not. allocated(state%amps%t1)
         good = all_ranks(comm, good) .and. has_text(comm, state%result%message, "opts%gather must be 0 (auto) or -1 (off)")
         if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2r, gather mode ", merge(k, -2, k < 3), &
            " on one rank refused on all ranks with its message: ", good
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
            case (3)   ! the same, asymmetric: the whole history on rank 0 (the whole form: the slab route needs a pair-symmetric start)
               call skew_amps(state, nocc - MOL_NFROZEN(im), bas%nao_sph - nocc)
               state%amps%t2(1, 1, 1, 2) = 1.0e200_dp
            case (4)   ! a refusal in iteration 1 of the whole form (no history), on the last rank, after the amplitudes went down
               opts%diis_size = 1
               if (rank == nranks - 1) opts%refuse_iteration = 1
            case (5)   ! a refusal in iteration 1 under the distributed DIIS, on rank 0
               if (rank == 0) opts%refuse_iteration = 1
            case (6)   ! the iteration limit in the whole form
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

      ! 2m. the first rank refuses in its setup, BEFORE the update (a start of the wrong sizes on every rank; then only its
      ! amplitudes, through the memory hook): every other rank is already in the setup of its own update, and the agreed
      ! refusal must reach them all, none left in a collective the first rank never makes (a hang is ctest's timeout)
      if (nranks > 1) then
         do k = 1, 2
            call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
            if (k == 1) then
               call state%amps%init(1, 2)
               state%use_start = .true.
            else if (rank == 0) then
               opts%amps_free_cap = 100_int64
            end if
            call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
            good = all_ranks(comm, state%result%refused .and. .not. state%result%converged .and. state%ints%stamp == 0)
            good = good .and. has_text(comm, state%result%message, trim(merge("use_start ", "amplitudes", k == 1)))
            if (rank == 0) print "(a,i0,a,l1)", "rccsd_mpi: fail 2m, the first rank refuses before its update (1 a start of the wrong "// &
               "sizes on every rank, 2 its amplitudes do not fit), case ", k, ": every rank refuses with the reason, none waits: ", good
            ok = ok .and. good
            call state%release()
         end do
      end if

      ! 2p. the converged t2 is not gathered (the test hook; the same branch as a node without the memory or an o^2 v^2 above
      ! 2^31-1): the solve SUCCEEDS with the same E_CCSD, each rank's `t2own` holds its columns of the gathered solve's t2, no
      ! whole t2 and no whole (ia|jb) exists, the result says so on every rank, and a (T) of another routine than vblock on that
      ! state is refused on all (the vblock one reads the slabs: `slabs_triples_case`)
      if (nranks > 1) then
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         e_local = state%result%e_ccsd
         ! E_MP2 from the WHOLE (ia|jb) the gathered solve left on every rank, not the route's summed shares
         e_mp2_whole = merge(state%result%e_mp2, state%ints%mp2_energy(), state%ints%own_cols)
         allocate (t2ref(size(state%amps%t2, 1), size(state%amps%t2, 2), size(state%amps%t2, 3), size(state%amps%t2, 4)))
         t2ref = state%amps%t2
         good = all_ranks(comm, state%result%converged .and. .not. state%result%slabs_only .and. &
                                abs(state%result%e_mp2 - e_mp2_whole) <= TOL_MP2_ONE_RANK)
         call state%release()
         opts%gather = -1
         ! variant 1 starts from MP2; variant 2 from a caller's whole zero t2 on every rank (a pair-symmetric start that is not
         ! the solution): the converged slabs must be the result, not the start the caller's array still holds
         do k = 1, 2
            if (k == 2) then
               call state%amps%init(nocc - MOL_NFROZEN(im), bas%nao_sph - nocc)
               state%amps%t2 = 0.0_dp
               state%use_start = .true.
            end if
            call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
            call lay_n%init(size(t2ref, 1), size(t2ref, 4), nranks, supported)
            sl = lay_n%dslab(rank)
            gap = huge(0.0_dp)
            if (allocated(state%amps%t2own)) then
               gap = 0.0_dp
               do l = 1, sl%ncol
                  gap = max(gap, maxval(abs(state%amps%t2own(:, :, :, l) - t2ref(:, :, :, sl%global(l)))))
               end do
            end if
            good = good .and. all_ranks(comm, state%result%converged .and. state%result%slabs_only .and. &
                                        abs(state%result%e_ccsd - e_local) <= merge(TOL_ONE_RANK_E, 10.0_dp*opts%conv_energy, k == 1) .and. &
                                        abs(state%result%e_mp2 - e_mp2_whole) <= TOL_MP2_ONE_RANK .and. &
                                        gap < 1.0e-9_dp .and. .not. allocated(state%amps%t2) .and. &
                                        (k == 2 .or. .not. state%result%whole_held) .and. &
                                        size(state%amps%t2own, 4) == sl%ncol .and. state%ints%own_cols .and. &
                                        size(state%ints%ovov, 4) == sl%ncol)
            call rccsd_triples_finish(state, status, topts)
            good = good .and. all_ranks(comm, status%has_error() .and. .not. state%result%has_triples)
            ! the refusal is the (T) routine's own, for a state that holds its amplitudes as the ranks' slabs
            good = good .and. has_text(comm, status%get_message(), "held as per-rank slabs")
            if (rank == 0) print "(a,i0,a,es9.2,a,l1)", "rccsd_mpi: fail 2p, the converged t2 not gathered, case ", k, &
               " (1 MP2 start, 2 caller's start): same E_CCSD, t2own is the gathered t2's columns (", gap, &
               "), nothing whole is held, the (T) is refused on every rank: ", good
            call state%release()
         end do
         ok = ok .and. good
         deallocate (t2ref)
      end if

      ! 2q. the first rank starts from a pair-symmetric t2 and the followers hold one that is not: the slab route is intended
      ! (the first rank's start decides), every follower refuses in its own setup, and every rank ends refused with that reason
      if (nranks > 1) then
         call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
         if (rank == 0) then
            call state%amps%init(nocc - MOL_NFROZEN(im), bas%nao_sph - nocc)
            state%amps%t2 = 0.0_dp
            state%use_start = .true.
         else
            call skew_amps(state, nocc - MOL_NFROZEN(im), bas%nao_sph - nocc)
         end if
         call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
         good = all_ranks(comm, state%result%refused .and. .not. state%result%converged)
         good = good .and. has_text(comm, state%result%message, "this rank's is not")
         if (rank == 0) print "(a,l1)", "rccsd_mpi: fail 2q, followers hold an asymmetric start under a symmetric first rank's: every rank "// &
            "refuses with the follower's reason: ", good
         ok = ok .and. good
         call state%release()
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
      ! the streaming rank sends bytes only when the deal gave it tiles: at v 19, tiles of 3, 8 or more parts leave the last
      ! one none (its flops are then 0)
      good = all_ranks(comm, .not. status%has_error() .and. (vstats%streamed .eqv. (rank == nranks - 1)) .and. &
                       ((vstats%bytes_sent > 0.0_dp) .eqv. (rank == nranks - 1 .and. vstats%flops > 0.0_dp)))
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
      call host_fit_case(comm, im, ok)
      call shared_fail_case(comm, im, ok)

      ! 3. converged state, then the (T) refusals
      call converged_options(comm, nocc, MOL_NFROZEN(im), opts)
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      if (.not. state%result%converged) error stop "rccsd_mpi: the converged run did not converge"
      call whole_oovv_for_updates(comm, state, la, ok)
      call iteration_failure_case(comm, state, la, ok)
      call dist_amps_case(comm, state, la, ok)
      call slab_update_case(comm, state, la, ok)
      call slab_twice_case(comm, state, la, .false., ok)
      call slab_twice_case(comm, state, la, .true., ok)
      call slab_refusal_case(comm, state, ok)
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

   subroutine capi_gradient_case(comm, triples, ok)
      !! The RI-CCSD (`triples` 0) or RI-CCSD(T) (1) gradient through the C ABI over the communicator (H2, STO-3G): on
      !! one rank it runs; over more it is refused on every rank, up front by trc_check_rccsd_gradient and by
      !! trc_run_gradient after the split run, with no gradient left and no rank waiting.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: triples
      logical, intent(inout) :: ok

      type(c_ptr) :: h
      integer(c_int) :: rc, check_rc, grad_rc, get_rc
      character(kind=c_char) :: buffer(512)
      character(len=512) :: why
      real(c_double) :: g(6)
      logical :: good
      integer :: i

      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, 2_c_int, [1.0_c_double, 1.0_c_double], &
                                              [0.0_c_double, 0.0_c_double, 0.0_c_double, 0.0_c_double, 0.0_c_double, &
                                               1.4_c_double], 0_c_int, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, 'basis_sets/sto-3g.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_aux_json(h, 'basis_sets/cc-pvdz-rifit.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_rccsd(h, int(triples, c_int), 0_c_int, 0_c_int)
      if (rc == TRC_OK) rc = trc_set_comm(h, int(comm%fortran_handle(), c_int))
      check_rc = trc_check_rccsd_gradient(h)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_rccsd(h)
      grad_rc = trc_run_gradient(h)
      get_rc = trc_gradient(h, g)
      why = ""
      if (trc_message(h, buffer, 512_c_int) == TRC_OK) then
         do i = 1, size(buffer)
            if (buffer(i) == c_null_char) exit
            why(i:i) = buffer(i)
         end do
      end if
      if (comm%size() > 1) then
         good = rc == TRC_OK .and. check_rc == TRC_ERR_UNSUPPORTED .and. grad_rc == TRC_ERR_UNSUPPORTED .and. &
                get_rc == TRC_ERR_STATE .and. index(why, "one rank only") > 0
      else
         good = rc == TRC_OK .and. check_rc == TRC_OK .and. grad_rc == TRC_OK .and. get_rc == TRC_OK
      end if
      good = all_ranks(comm, good)
      if (comm%rank() == 0) print "(a,i0,a,l1)", "rccsd_mpi: the C ABI's RI-CCSD gradient, triples ", triples, &
         " (runs on one rank, refused over more): ", good
      ok = ok .and. good
      rc = trc_destroy(h)
   end subroutine capi_gradient_case

end module rccsd_mpi_cases

program rccsd_mpi
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use trc_api, only: trc_bind_device
   use rccsd_test_support, only: NMOL
   use rccsd_mpi_cases, only: success_case, failure_cases, skew_start_case, prefix_case, diis_case, tiny_case, shared_case, split_run_case, &
             capi_gradient_case
   implicit none

   type(comm_t) :: comm
   integer :: dev, im
   logical :: ok, fail_mode, split_mode
   character(len=16) :: arg

   call pic_mpi_init()
   comm = comm_world()
   dev = trc_bind_device(comm%rank())
   fail_mode = .false.
   split_mode = .false.
   if (command_argument_count() >= 1) then
      call get_command_argument(1, arg)
      fail_mode = trim(arg) == "fail"
      split_mode = trim(arg) == "split"
   end if
   ok = .true.
   if (fail_mode) then
      call failure_cases(comm, 1, ok)
      call capi_gradient_case(comm, 0, ok)
      call capi_gradient_case(comm, 1, ok)
   else if (split_mode) then
      ! (vv|P) over the nodes alone: the quick way to run it by hand over real nodes
      call split_run_case(comm, 1, ok)
   else
      do im = 1, NMOL
         call success_case(comm, im, ok)
      end do
      call skew_start_case(comm, 1, ok)
      call prefix_case(comm, 1, ok)
      call diis_case(comm, 1, ok)
      call shared_case(comm, 1, ok)
      call split_run_case(comm, 1, ok)
      call tiny_case(comm, ok)
   end if
   if (comm%rank() == 0) print "(a)", merge("rccsd_mpi: PASS", "rccsd_mpi: FAIL", ok)
   call pic_mpi_finalize()
   if (.not. ok) stop 1
end program rccsd_mpi
