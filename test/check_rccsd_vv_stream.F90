module check_rccsd_vv_stream_suite
   !!
   !! The (vv|P) stream of the RI-CCSD ladder (src/post_hf/ccsd/trc_rccsd_stream.F90, `opts%vv_stream`): the half-form
   !! ladder gathers its tiles of the fitted (vv|P) on the host and sends them, instead of gathering them on the device from
   !! the mapped array. Whole RI-CCSD runs on water and a C1 hydrogen peroxide, cc-pVDZ with cc-pVDZ-RIFIT, frozen core
   !! 1 and 2 (the molecules of check_rccsd_run, through rccsd_test_support); no reference value is added, the stream is
   !! compared with the run that does not stream, at the same plan.
   !!   equal       stream on and off give the same converged energy (1e-12), the same iteration count and, on a host build,
   !!               the same amplitudes bit for bit (a device build: 1e-12), at c_tile in {1, 3, nv}, on the pair-symmetric
   !!               tau path (a converged run) and on the general one (a start without the pair symmetry, three iterations);
   !!               `result%vv_streamed` is what the scratch says it did, so a stream that silently stays off fails here
   !!   refused     an explicit assembled or direct ladder together with the stream on is refused before the integrals are
   !!               built, with the reason; a stream value outside -1..1 is refused; the stream off takes any form
   !!   decision    the pure rule: forced by the option, the environment standing in for auto and never above an option, auto
   !!               by the quarter of the free device memory (never on an unknown one, never over an explicit form); the words
   !!               of the environment variable, and a bad one is a clear error
   !!   auto        a run whose (vv|P) is above a quarter of the capped free memory streams by itself
   !! The environment cases run in the second ctest entry of this program (`env` as the argument, the variable set by ctest).
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_linalg, only: trc_linalg_t
   use trc_error, only: error_t
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t, rccsd_ints_keep_rows, rccsd_ints_drop_rows, &
                             rccsd_ints_peak_bytes
   use trc_rccsd_vvtile, only: rccsd_vvtile_rows, rccsd_vvtile_pblock_cols
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use trc_rccsd_layout, only: trc_rccsd_dslab_t, rccsd_layout_dslab_full, trc_rccsd_layout_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t, trc_rccsd_scratch_t, rccsd_inter_one_particle, &
                              rccsd_inter_lvv
   use trc_rccsd_ladder, only: trc_rccsd_ladder_t, trc_rccsd_lscratch_t, trc_rccsd_ladder_options_t, rccsd_ladder_pp
   use trc_rccsd_triples, only: trc_rccsd_triples_options_t, rccsd_triples_finish, RCCSD_TRIPLES_DEVICE_IJK, &
                                RCCSD_TRIPLES_DEVICE_VTILE
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_scratch_t, trc_rccsd_triples_dev_options_t
   use trc_rccsd_triples_vtile, only: trc_rccsd_triples_vtile_scratch_t, rccsd_triples_vtile_plan_bytes
   use trc_rccsd_w, only: trc_rccsd_w_t, trc_rccsd_wscratch_t, trc_rccsd_wrows_work_t, rccsd_w_wvoov, rccsd_w_wvovo, &
                          rccsd_w_wring, rccsd_w_wring_rows, rccsd_w_wring_rows_sizes
   use trc_rccsd_update, only: trc_rccsd_update_t, rccsd_update_t1_partial
   use trc_rccsd_inter, only: rccsd_inter_build_tau
   use trc_rccsd_layout, only: trc_rccsd_split_t
   use trc_rccsd_ladder, only: rccsd_ladder_dressing
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_ladder, only: RCCSD_LADDER_ASSEMBLED, RCCSD_LADDER_DIRECT, RCCSD_LADDER_HALF
   use trc_rccsd_stream, only: trc_rccsd_stream_t, rccsd_stream_parse, rccsd_stream_from_env, rccsd_stream_decide, &
                               rccsd_stream_describe, rccsd_stream_describe_store, rccsd_stream_shared_from_env, &
                               RCCSD_STREAM_ENV, RCCSD_SHARED_ENV
   use rccsd_test_support, only: NMOL, MOL_LABEL, MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_vv_stream, collect_check_rccsd_vv_stream_env, collect_check_rccsd_vv_shared_env, release_fixture

   real(dp), parameter :: TOL_VTILE_STREAM = 1.0e-14_dp  !! E(T) of the streamed vtile against ijk, absolute (E(T) ~ 3e-3)
   real(dp), parameter :: TOL_ENERGY = 1.0e-14_dp  !! stream on against off, absolute: rccsd_mpi's TOL_ONE_RANK_E
   real(dp), parameter :: TOL_BUILD = 1.0e-12_dp
#ifdef TRC_DEVICE
   real(dp), parameter :: TOL_TRIPLES = 1.0e-14_dp  !! E(T) from the window's copy against the private run's: a device build's atomics
#else
   real(dp), parameter :: TOL_TRIPLES = 0.0_dp      !! the same bits on a host build
#endif
   !! a streamed block against the whole one where the solve is cut in rows: check_rccsd_ints' TOL_ALGEBRA, the tightest
   !! tolerance of that file (measured 2.7e-14: the host BLAS blocks a triangular solve by its row count)
   real(dp), parameter :: TOL_AMPS = 1.0e-14_dp
   !! converged amplitudes of a run whose build was cut in rows, against the whole build's: rccsd_mpi's TOL_ONE_RANK_AMP
   !! (measured 5.6e-17)

   type :: molecule_t
      logical :: built = .false.
      logical :: supported = .true.
      integer :: nocc = 0
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
   end type molecule_t

   type(molecule_t) :: mol(NMOL)
   type(trc_linalg_t) :: la
   logical :: la_ready = .false.
   type(comm_t) :: run_comm
   logical :: comm_ready = .false.

contains

   subroutine collect_check_rccsd_vv_stream(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("water: stream on equals off, pair-symmetric tau", test_water_symmetric), &
                   new_unittest("water: stream on equals off, general tau", test_water_general), &
                   new_unittest("h2o2: stream on equals off, pair-symmetric tau", test_h2o2_symmetric), &
                   new_unittest("h2o2: stream on equals off, general tau", test_h2o2_general), &
                   new_unittest("an explicit assembled or direct ladder with the stream on is refused", test_refusals), &
                   new_unittest("water: the streamed integral build equals the whole one", test_build_water), &
                   new_unittest("h2o2: the streamed integral build equals the whole one", test_build_h2o2), &
                   new_unittest("water: the slab build's own columns equal the whole build's", test_own_water), &
                   new_unittest("h2o2: the slab build's own columns equal the whole build's", test_own_h2o2), &
                   new_unittest("readers of (vv|P) on the device refuse while it is off it", test_unmapped_readers), &
                   new_unittest("(T) refuses while (vv|P) is off the device and runs once it is back", test_unmapped_triples), &
                   new_unittest("the decision rule", test_decision), &
                   new_unittest("the words of the environment variable", test_words), &
                   new_unittest("auto streams a (vv|P) above a quarter of the free device memory", test_auto_run), &
                   new_unittest("water: the shared store's build equals the private streamed build", test_shared_build_water), &
                   new_unittest("h2o2: the shared store's build equals the private streamed build", test_shared_build_h2o2), &
                   new_unittest("water: the ladder reads its host tiles from the shared store", test_shared_ladder), &
                   new_unittest("water: a run with the shared store equals the private stream, (T) included", test_shared_water), &
                   new_unittest("h2o2: a run with the shared store equals the private stream, (T) included", test_shared_h2o2), &
                   new_unittest("the shared store is refused without the stream or a communicator, and its mode checked", &
                                test_shared_refusals), &
                   new_unittest("a refusal after the window is open closes it and leaves the state reusable", test_shared_after_open), &
                   new_unittest("the log line of the store", test_store_line)]
   end subroutine collect_check_rccsd_vv_stream

   subroutine collect_check_rccsd_vv_stream_env(testsuite)
      !! Run with the variable set by ctest: `TERCO_RCCSD_VV_STREAM` is what the second ctest entry gives it
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("the environment variable is read", test_env_read), &
                   new_unittest("a run takes the environment's mode for auto and refuses a bad value", test_env_run)]
   end subroutine collect_check_rccsd_vv_stream_env

   subroutine collect_check_rccsd_vv_shared_env(testsuite)
      !! Run with TERCO_RCCSD_VV_SHARED set by ctest (`envshared` and the word as the arguments)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("the shared environment variable is read", test_shared_env_read), &
                   new_unittest("a run takes the shared environment's mode for auto and refuses a bad value", test_shared_env_run)]
   end subroutine collect_check_rccsd_vv_shared_env

   subroutine test_water_symmetric(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_runs(error, 1, .true.)
   end subroutine test_water_symmetric

   subroutine test_water_general(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_runs(error, 1, .false.)
   end subroutine test_water_general

   subroutine test_h2o2_symmetric(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_runs(error, 2, .true.)
   end subroutine test_h2o2_symmetric

   subroutine test_h2o2_general(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_runs(error, 2, .false.)
   end subroutine test_h2o2_general

   subroutine compare_runs(error, im, symmetric)
      !! Stream off, then on, at each tile height: the same energy, iterations and amplitudes
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: im
      logical, intent(in) :: symmetric

      type(trc_rccsd_state_t) :: off, on
      integer :: tiles(3), k, nv
      real(dp) :: tol, d1, d2
      character(len=:), allocatable :: label

      call ensure_molecule(im)
      if (.not. mol(im)%supported) return
      label = trim(MOL_LABEL(im))//merge(", symmetric tau", ", general tau  ", symmetric)
      ! nv from a run at the default plan, which is also what the tile heights below are cut from
      call run_ccsd(im, symmetric, 0, 0, off)
      nv = off%result%nv
      call off%release()
      tiles = [1, 3, nv]
      do k = 1, size(tiles)
         call run_ccsd(im, symmetric, tiles(k), -1, off)
         call run_ccsd(im, symmetric, tiles(k), 1, on)
         call check(error, .not. off%result%refused .and. .not. on%result%refused, label//": refused: "// &
                    trim(off%result%message)//trim(on%result%message))
         if (allocated(error)) return
         call check(error, .not. on%result%vv_unmapped .and. .not. off%result%vv_unmapped, label//": one rank has no slab "// &
                    "form: (vv|P) is on the device during the iterations")
         if (allocated(error)) return
         call check(error, on%result%vv_stream_on .and. .not. off%result%vv_stream_on .and. on%result%vv_streamed .and. &
                    .not. off%result%vv_streamed, label//", c_tile "// &
                    to_string(tiles(k))//": the stream ran (on: "//to_string(on%result%vv_streamed)//") and the other did "// &
                    "not (off: "//to_string(off%result%vv_streamed)//")")
         if (allocated(error)) return
         call check(error, on%result%iterations == off%result%iterations .and. on%result%converged .eqv. off%result%converged, &
                    label//", c_tile "//to_string(tiles(k))//": iterations "//to_string(on%result%iterations)//" against "// &
                    to_string(off%result%iterations))
         if (allocated(error)) return
         call check(error, abs(on%result%e_ccsd - off%result%e_ccsd) <= TOL_ENERGY, label//", c_tile "// &
                    to_string(tiles(k))//": E_CCSD differs by "//to_string(on%result%e_ccsd - off%result%e_ccsd, "es9.2"))
         if (allocated(error)) return
         ! one tile of all the rows is the whole build and the whole ladder pass: the same bits on a host build
         tol = TOL_AMPS
#ifndef TRC_DEVICE
         if (tiles(k) == nv) tol = 0.0_dp
#endif
         d1 = maxval(abs(on%amps%t1 - off%amps%t1))
         d2 = maxval(abs(on%amps%t2 - off%amps%t2))
         call check(error, d1 <= tol .and. d2 <= tol, label//", c_tile "//to_string(tiles(k))//": amplitudes differ, t1 "// &
                    to_string(d1, "es9.2")//", t2 "//to_string(d2, "es9.2"))
         if (allocated(error)) return
         call on%release()
         call off%release()
      end do
   end subroutine compare_runs

   subroutine test_build_water(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_builds(error, 1)
   end subroutine test_build_water

   subroutine test_build_h2o2(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_builds(error, 2)
   end subroutine test_build_h2o2

   subroutine compare_builds(error, im)
      !! `ints%build` with `vv_stream` (b_vv made a tile of rows c at a time, the device never holding it whole) against the
      !! whole build: every block, at tile heights 1, 3 and nv and with the auxiliary basis split in blocks. b_oo, b_ov, oooo
      !! and ooov are the same bits always. A tile of all the rows with the auxiliary basis in one block is the whole solve:
      !! the same bits on a host build. Smaller tiles are not: the host BLAS blocks a triangular solve by its row count
      !! (measured 2.7e-14 at most, 1 and 3 rows), so they are held to TOL_BUILD. The whole build matches pyscf in
      !! check_rccsd_ints (the probes of its .ref files), so this holds the streamed one to the same references. The flops
      !! of the build's pieces are the same sums, and b_vv is off the device after the build (`vv_mapped` false, with a reason).
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: im

      type(trc_rccsd_ints_t) :: whole, part
      type(trc_rccsd_ints_options_t) :: bopts
      integer :: tiles(3), blocks(2), k, m, nv
      real(dp) :: worst, tol, small
      character(len=:), allocatable :: label

      call ensure_molecule(im)
      if (.not. mol(im)%supported) return
      label = trim(MOL_LABEL(im))
      bopts%nalpha = mol(im)%nocc
      bopts%nbeta = mol(im)%nocc
      bopts%nfrozen = MOL_NFROZEN(im)
      call whole%build(mol(im)%bas, mol(im)%aux, mol(im)%pl, mol(im)%res%cmo(:, :, 1), mol(im)%res%eps(:, 1), la, bopts)
      call check(error, .not. whole%status%has_error() .and. whole%vv_mapped, label//": whole build: "// &
                 whole%status%get_message())
      if (allocated(error)) return
      nv = whole%nv
      tiles = [1, 3, nv]
      blocks = [0, 30]
      bopts%vv_stream = .true.
      do m = 1, size(blocks)
         bopts%aux_block = blocks(m)
         do k = 1, size(tiles)
            bopts%vv_tile = tiles(k)
            call part%build(mol(im)%bas, mol(im)%aux, mol(im)%pl, mol(im)%res%cmo(:, :, 1), mol(im)%res%eps(:, 1), la, bopts)
            call check(error, .not. part%status%has_error() .and. .not. part%vv_mapped .and. len_trim(part%vv_why) > 0, &
                       label//": streamed build: "//part%status%get_message()//", (vv|P) off the device with a reason: "// &
                       part%vv_why)
            if (allocated(error)) return
            tol = TOL_BUILD
#ifndef TRC_DEVICE
            if (tiles(k) == nv .and. blocks(m) == 0) tol = 0.0_dp
#endif
            worst = max(maxval(abs(part%b_vv - whole%b_vv)), maxval(abs(part%oovv - whole%oovv)), &
                        maxval(abs(part%b_oo - whole%b_oo)), maxval(abs(part%b_ov - whole%b_ov)), &
                        maxval(abs(part%oooo - whole%oooo)), maxval(abs(part%ooov - whole%ooov)), &
                        maxval(abs(part%ovov - whole%ovov)))
            small = 0.0_dp
#ifdef TRC_DEVICE
            small = TOL_BUILD
#endif
            call check(error, max(maxval(abs(part%b_oo - whole%b_oo)), maxval(abs(part%b_ov - whole%b_ov)), &
                                  maxval(abs(part%ooov - whole%ooov)), maxval(abs(part%oooo - whole%oooo))) <= small, &
                       label//": b_oo, b_ov, oooo or ooov differ from the whole build")
            if (allocated(error)) return
            call check(error, worst <= tol, label//", tile "//to_string(tiles(k))//", aux_block "//to_string(blocks(m))// &
                       ": a block differs from the whole build by "//to_string(worst, "es9.2"))
            if (allocated(error)) return
            call check(error, all(part%flops == whole%flops), label//", tile "//to_string(tiles(k))// &
                       ": the flops of the build's pieces differ from the whole build's")
            if (allocated(error)) return
            call part%release()
         end do
      end do
      call whole%release()
   end subroutine compare_builds

   subroutine test_own_water(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_own_builds(error, 1)
   end subroutine test_own_water

   subroutine test_own_h2o2(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_own_builds(error, 2)
   end subroutine test_own_h2o2

   subroutine compare_own_builds(error, im)
      !! The slab route's build (`own_cols`: ovov and oovv only as the columns of the last virtual index the rank owns, formed
      !! from b_ov and from the rank's rows of (vv|P) per run of virtuals, never as a whole array) against the whole build's
      !! columns, on each route to (vv|P): whole on the device, streamed in tiles of 1, 3 and nv rows with the auxiliary basis in
      !! blocks. Every rank of 1, 2, 3 and 5 ranks (the layouts of `trc_rccsd_layout_t`) and a rank with no column at all.
      !! The slab columns are GEMMs over fewer columns than the whole array's, so the bits are not the whole build's even on a
      !! host (the BLAS blocks by the width: 3.3e-16 measured on water): all held to TOL_BUILD.
      !! The type holds no whole o^2 v^2 array: the sizes are asserted, and its flops are the whole build's less the columns
      !! the rank does not own.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: im

      type(trc_rccsd_ints_t) :: whole, part
      type(trc_rccsd_ints_options_t) :: bopts
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: own
      integer, parameter :: RANKS(4) = [1, 2, 3, 5]
      integer :: tiles(3), route, k, nr, r, c, d, nv, no, ncase
      real(dp) :: worst, tol
      logical :: ok, formed
      character(len=200) :: why
      character(len=:), allocatable :: label

      call ensure_molecule(im)
      if (.not. mol(im)%supported) return
      label = trim(MOL_LABEL(im))
      bopts%nalpha = mol(im)%nocc
      bopts%nbeta = mol(im)%nocc
      bopts%nfrozen = MOL_NFROZEN(im)
      call whole%build(mol(im)%bas, mol(im)%aux, mol(im)%pl, mol(im)%res%cmo(:, :, 1), mol(im)%res%eps(:, 1), la, bopts)
      call check(error, .not. whole%status%has_error(), label//": whole build: "//whole%status%get_message())
      if (allocated(error)) return
      nv = whole%nv
      no = whole%no
      tiles = [1, 3, nv]
      tol = TOL_BUILD
      ncase = 0
      do route = 0, 3
         bopts%vv_stream = route > 0
         bopts%aux_block = merge(30, 0, route == 3)
         bopts%vv_tile = merge(tiles(min(route, 3)), 0, route > 0)
         do nr = 0, size(RANKS)
            ! nr = 0: a rank with no column at all
            do r = 0, merge(0, RANKS(max(nr, 1)) - 1, nr == 0)
               if (nr == 0) then
                  own = trc_rccsd_dslab_t()
               else
                  call lay%init(no, nv, RANKS(nr), ok)
                  call check(error, ok, label//": the layout of "//to_string(RANKS(nr))//" ranks")
                  if (allocated(error)) return
                  own = lay%dslab(r)
               end if
               bopts%own_cols = .true.
               bopts%own = own
               call part%build(mol(im)%bas, mol(im)%aux, mol(im)%pl, mol(im)%res%cmo(:, :, 1), mol(im)%res%eps(:, 1), la, bopts)
               call check(error, .not. part%status%has_error(), label//": slab build: "//part%status%get_message())
               if (allocated(error)) return
               call check(error, part%own_cols .and. part%ooov_own .and. allocated(part%ovov) .and. allocated(part%oovv) .and. &
                          size(part%ovov, 4) == own%ncol .and. size(part%oovv, 4) == own%ncol .and. &
                          size(part%ooov, 4) == own%ncol .and. size(part%ooov, 1) == no .and. &
                          size(part%ovov, 1) == no .and. size(part%ovov, 2) == nv .and. size(part%oovv, 3) == nv, &
                          label//": the slab build holds no more than the rank's "//to_string(own%ncol)//" columns")
               if (allocated(error)) return
               worst = 0.0_dp
               do c = 1, own%ncol
                  d = own%global(c)
                  worst = max(worst, maxval(abs(part%ovov(:, :, :, c) - whole%ovov(:, :, :, d))), &
                              maxval(abs(part%oovv(:, :, :, c) - whole%oovv(:, :, :, d))), &
                              maxval(abs(part%ooov(:, :, :, c) - whole%ooov(:, :, :, d))))
               end do
               worst = max(worst, maxval(abs(part%oooo - whole%oooo)), &
                           maxval(abs(part%b_ov - whole%b_ov)))
               call check(error, worst <= tol, label//", route "//to_string(route)//", "//to_string(merge(0, RANKS(nr), nr == 0))// &
                          " ranks, rank "//to_string(r)//": a column differs from the whole build by "//to_string(worst, "es9.2"))
               if (allocated(error)) return
               ! after the solve the whole (ij|ka) is formed from the factors for the (T), and the own columns are gone
               call part%form_whole_ooov(la, formed, why)
               call check(error, formed .and. .not. part%ooov_own .and. size(part%ooov, 4) == nv .and. &
                          maxval(abs(part%ooov - whole%ooov)) <= tol, label//": form_whole_ooov: "//trim(why))
               if (allocated(error)) return
               ncase = ncase + 1
               call part%release()
               call check(error, .not. part%own_cols .and. .not. allocated(part%ovov), label//": release gives the slabs back")
               if (allocated(error)) return
            end do
         end do
      end do
      call check(error, ncase > 0, label//": no case ran")
      call whole%release()
   end subroutine compare_own_builds

   subroutine test_unmapped_readers(error)
      !! A streamed build leaves (vv|P) on the host. Every reader of it on the device then gives its refusal and does not
      !! touch the array: Lvv (the first rank's whole-array reader), the ladder's resident half form, assembled and
      !! direct forms (the half form with its tiles from the host does not read it); the dense (ia|bc) block is not refused
      !! but made from the host copy and sent. Mapped again, the same calls run. (The host build cannot show an illegal
      !! address, so the check is of the refusals and of the numbers.)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints, whole
      type(trc_rccsd_ints_options_t) :: bopts
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_inter_t) :: inter
      type(trc_rccsd_scratch_t) :: scr
      type(trc_rccsd_ladder_t) :: lad
      type(trc_rccsd_lscratch_t) :: ls
      type(trc_rccsd_ladder_options_t) :: lopts
      real(dp), allocatable :: ovvv(:, :, :, :), want(:, :, :, :), rows(:, :), rows_whole(:, :)
      type(trc_rccsd_dslab_t) :: slab
      logical :: ok
      integer :: k, forms(3), stat, stat_whole

      call ensure_molecule(1)
      if (.not. mol(1)%supported) return
      bopts%nalpha = mol(1)%nocc
      bopts%nbeta = mol(1)%nocc
      bopts%nfrozen = MOL_NFROZEN(1)
      call whole%build(mol(1)%bas, mol(1)%aux, mol(1)%pl, mol(1)%res%cmo(:, :, 1), mol(1)%res%eps(:, 1), la, bopts)
      bopts%vv_stream = .true.
      call ints%build(mol(1)%bas, mol(1)%aux, mol(1)%pl, mol(1)%res%cmo(:, :, 1), mol(1)%res%eps(:, 1), la, bopts)
      call check(error, .not. ints%status%has_error() .and. .not. ints%vv_mapped, "streamed build: (vv|P) is off the device")
      if (allocated(error)) return
      call amps%init(ints%no, ints%nv)
      call random_number(amps%t1)
      call amps%push()
      call inter%init(ints%no, ints%nv)
      call scr%init(ints)
      call rccsd_inter_one_particle(ints, amps, inter, scr, la)
      call rccsd_inter_lvv(ints, amps, inter, scr, la)
      call check(error, scr%status%has_error() .and. index(scr%status%get_message(), "(vv|P) is not on the device") > 0, &
                 "Lvv refuses while (vv|P) is off the device: '"//scr%status%get_message()//"'")
      if (allocated(error)) return
      call lad%init(ints%no, ints%nv)
      forms = [0, 1, 2]
      do k = 1, 3
         ! k 1: half form, tiles resident (refused); 2: assembled; 3: direct
         lopts = trc_rccsd_ladder_options_t()
         lopts%form = merge(3, forms(k), k == 1)
         call ls%init(ints, lopts)
         call rccsd_ladder_pp(ints, inter, lad, ls, la, .true.)
         call check(error, ls%status%has_error() .and. index(ls%status%get_message(), "(vv|P) is not on the device") > 0, &
                    "ladder form "//to_string(lopts%form)//" with the tiles resident refuses: '"// &
                    ls%status%get_message()//"'")
         call ls%release()
         if (allocated(error)) return
      end do
      lopts = trc_rccsd_ladder_options_t()
      lopts%vv_host = .true.
      call ls%init(ints, lopts)
      call rccsd_ladder_pp(ints, inter, lad, ls, la, .true.)
      call check(error, .not. ls%status%has_error(), "the half form with its tiles from the host runs: "// &
                 ls%status%get_message())
      ! the source actually used: the tiles were copied from the host (the device array is not there to gather from), a
      ! whole pass reads the rows 1..nv of (vv|P) once per tile and block at least
      call check(error, ls%host_tile_bytes >= 8_int64*ints%nv*ints%nv*ints%naux, &
                 "the half form with vv_host took its tiles from the host: "//to_string(ls%host_tile_bytes)//" bytes copied")
      call ls%release()
      if (allocated(error)) return
      ! the raw rows of the slab form (driver path): with b_vv off the device they come from the host copy, with no
      ! argument asking for it, and are the rows of the mapped build bit for bit
      slab = rccsd_layout_dslab_full(ints%nv)
      call rccsd_ints_keep_rows(ints, slab, rows, stat)
      call rccsd_ints_keep_rows(whole, slab, rows_whole, stat_whole)
      !$acc update self(rows, rows_whole)
      call check(error, stat == 0 .and. stat_whole == 0 .and. maxval(abs(rows - rows_whole)) == 0.0_dp, &
                 "keep_rows with the device off is the whole build's rows")
      call rccsd_ints_drop_rows(rows)
      call rccsd_ints_drop_rows(rows_whole)
      if (allocated(error)) return
      ! the dense block from the host copy equals the one of the mapped build
      allocate (ovvv(ints%no, ints%nv, ints%nv, ints%nv), want(ints%no, ints%nv, ints%nv, ints%nv))
      !$acc enter data create(ovvv)
      call ints%fill_ovvv(ovvv, la)
      !$acc update self(ovvv)
      !$acc exit data delete(ovvv)
      call whole%fill_ovvv(want)
      call check(error, maxval(abs(ovvv - want)) <= TOL_BUILD, "fill_ovvv with the device off: "// &
                 to_string(maxval(abs(ovvv - want)), "es9.2"))
      if (allocated(error)) return
      call guarded_readers(error, ints, amps, inter, la)
      if (allocated(error)) return
      call ints%map_vv(ok)
      call scr%init(ints)
      call rccsd_inter_one_particle(ints, amps, inter, scr, la)
      call rccsd_inter_lvv(ints, amps, inter, scr, la)
      call check(error, ok .and. ints%vv_mapped .and. .not. scr%status%has_error(), "mapped again, Lvv runs: "// &
                 scr%status%get_message())
      call scr%release()
      call inter%release()
      call amps%release()
      call lad%release()
      call ints%release()
      call whole%release()
   end subroutine test_unmapped_readers

   subroutine guarded_readers(error, ints, amps, inter, la_in)
      !! The other readers of (vv|P) on the device, each with the array off the device: it refuses cleanly, with the
      !! reason, and writes nothing (W's three stages, the rows routine without raw rows, the T1 partial, a whole update
      !! step, the dressing, both device (T) scratches)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_linalg_t), intent(in) :: la_in

      type(trc_rccsd_w_t) :: w
      type(trc_rccsd_wscratch_t) :: ws
      type(trc_rccsd_wrows_work_t) :: wk
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_amps_t) :: newamps
      type(trc_rccsd_ladder_t) :: lad
      type(trc_rccsd_lscratch_t) :: ls
      type(trc_rccsd_ladder_options_t) :: lopts
      type(trc_rccsd_triples_scratch_t) :: dev
      type(trc_rccsd_triples_vtile_scratch_t) :: vt
      type(trc_rccsd_triples_dev_options_t) :: dopts, ropts
      real(dp), allocatable :: da(:), xa(:), t1new(:)
      integer(int64) :: nf1, nr, np1, np2
      integer :: no, nv, k
      character(len=*), parameter :: TEXT = "(vv|P) is not on the device"

      no = ints%no
      nv = ints%nv
      call w%init(no, nv)
      call ws%init(ints)
      do k = 1, 3
         ws%status = error_t()
         select case (k)
         case (1)
            call rccsd_w_wvoov(ints, amps, w, ws, la_in)
         case (2)
            call rccsd_w_wvovo(ints, amps, w, ws, la_in)
         case default
            call rccsd_w_wring(ints, amps, w, ws, la_in)
         end select
         call check(error, ws%status%has_error() .and. index(ws%status%get_message(), TEXT) > 0, "W entry "// &
                    to_string(k)//" refuses: '"//ws%status%get_message()//"'")
         if (allocated(error)) then
         call w%release()
         call ws%release()
         return
      end if
      end do
      ! the rows routine without raw rows
      sl = rccsd_layout_dslab_full(nv)
      call rccsd_w_wring_rows_sizes(no, nv, ints%naux, sl%ncol, nf1, nr, np1, np2)
      allocate (wk%f1(nf1), wk%r(nr), wk%p1(np1), wk%p2(np2), da(nr), xa(nr))
      !$acc enter data create(wk%f1, wk%r, wk%p1, wk%p2, da, xa)
      call rccsd_w_wring_rows(ints, amps, sl, wk, la_in, da, xa)
      call check(error, wk%status%has_error() .and. index(wk%status%get_message(), TEXT) > 0, &
                 "the W rows routine without raw rows refuses: '"//wk%status%get_message()//"'")
      !$acc exit data delete(wk%f1, wk%r, wk%p1, wk%p2, da, xa)
      if (allocated(error)) then
         call w%release()
         call ws%release()
         return
      end if
      ! the T1 partial without raw rows, and a whole update step
      lopts%vv_host = .true.
      call newamps%init(no, nv)
      allocate (t1new(no*nv))
      t1new = 0.0_dp
      !$acc enter data create(t1new)
      call upd%init(ints, lopts, split=trc_rccsd_split_t(3, 0))
      call rccsd_inter_build_tau(ints, amps, upd%inter, upd%scr)
      call upd%lend_front(ints)
      call rccsd_update_t1_partial(upd, ints, t1new, la_in)
      call upd%return_front()
      call check(error, upd%scr%status%has_error() .and. index(upd%scr%status%get_message(), TEXT) > 0, &
                 "the T1 partial without raw rows refuses: '"//upd%scr%status%get_message()//"'")
      !$acc exit data delete(t1new)
      call upd%release()
      if (allocated(error)) then
         call w%release()
         call ws%release()
         return
      end if
      call upd%init(ints, lopts)
      call upd%step(ints, amps, newamps, la_in)
      call check(error, upd%status%has_error() .and. index(upd%status%get_message(), TEXT) > 0, &
                 "a whole update step refuses and says so: '"//upd%status%get_message()//"'")
      call upd%release()
      call newamps%release()
      if (allocated(error)) then
         call w%release()
         call ws%release()
         return
      end if
      ! the dressing, whatever the form and the tile source
      call lad%init(no, nv)
      call ls%init(ints, lopts)
      call rccsd_ladder_dressing(ints, amps, inter, lad, ls, la_in)
      call check(error, ls%status%has_error() .and. index(ls%status%get_message(), TEXT) > 0, &
                 "the dressing refuses even with host tiles: '"//ls%status%get_message()//"'")
      call ls%release()
      call lad%release()
      if (allocated(error)) then
         call w%release()
         call ws%release()
         return
      end if
      ! both device (T) scratches
      call dev%init(ints, dopts)
      call check(error, dev%status%has_error() .and. index(dev%status%get_message(), TEXT) > 0, &
                 "the tiled (T) scratch refuses: '"//dev%status%get_message()//"'")
      ! the vtile (T) does not read the device array when it is off the device: it streams from the host copy, and refuses only
      ! when it is told to read the device array
      call vt%init(ints, dopts)
      if (.not. allocated(error)) call check(error, .not. vt%status%has_error() .and. vt%streamed, &
                                            "the vtile (T) scratch streams: '"//vt%status%get_message()//"'")
      call vt%release()
      ropts = dopts
      ropts%vv_stream = -1
      call vt%init(ints, ropts)
      if (.not. allocated(error)) call check(error, vt%status%has_error() .and. index(vt%status%get_message(), TEXT) > 0, &
                                            "the vtile (T) scratch asked for the resident route refuses: '"// &
                                            vt%status%get_message()//"'")
      call dev%release()
      call vt%release()
      call w%release()
      call ws%release()
   end subroutine guarded_readers

   subroutine test_unmapped_triples(error)
      !! The device (T) refuses, with the reason, while (vv|P) is off the device, and runs after `map_vv`
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_triples_options_t) :: topts
      type(error_t) :: status
      real(dp) :: e0, e_stream
      integer(int64) :: vvp, plan_s
      logical :: mapped

      call ensure_molecule(1)
      if (.not. mol(1)%supported) return
      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      call run_ccsd(1, .true., 0, 1, state)
      call check(error, state%result%converged .and. state%ints%vv_mapped, "the converged run leaves (vv|P) on the device for the (T)")
      if (allocated(error)) return
      call state%ints%unmap_vv()
      call rccsd_triples_finish(state, status, topts)
      call check(error, status%has_error() .and. index(status%get_message(), "(vv|P) is not on the device") > 0 .and. &
                 .not. state%result%has_triples, "(T) refuses with (vv|P) off the device: '"//status%get_message()//"'")
      if (allocated(error)) return
      ! the virtual-tiled (T) decides itself where it reads (vv|P) from. A device a quarter of whose free memory is below (vv|P)
      ! (and that still holds the width-1 plan with the staging): it streams from the host copy and maps nothing
      vvp = 8_int64*state%ints%nv*state%ints%nv*state%ints%naux
      plan_s = rccsd_triples_vtile_plan_bytes(state%ints%no, state%ints%nv, state%ints%naux, 1, 1_int64, &
                                              rccsd_vvtile_pblock_cols(state%ints%nv, state%ints%naux, 0))
      topts%device_routine = RCCSD_TRIPLES_DEVICE_VTILE
      topts%device_free_cap = (plan_s + 4_int64*vvp)/2
      call rccsd_triples_finish(state, status, topts)
      e_stream = state%result%e_t
      call check(error, plan_s < 4_int64*vvp .and. .not. status%has_error() .and. state%result%has_triples .and. &
                 .not. state%ints%vv_mapped .and. e_stream < 0.0_dp, &
                 "the vtile (T) streams when (vv|P) is above a quarter of the free device memory: "//status%get_message())
      if (allocated(error)) return
      ! with room for it (the host build has no free memory to look at) it maps it back and reads it there, the same energy
      topts%device_free_cap = 0_int64
      call rccsd_triples_finish(state, status, topts)
      call check(error, .not. status%has_error() .and. state%ints%vv_mapped .and. &
                 abs(state%result%e_t - e_stream) <= TOL_VTILE_STREAM, "the vtile (T) maps (vv|P) back when it fits: "// &
                 status%get_message()//" "//to_string(state%result%e_t - e_stream, "es9.2"))
      if (allocated(error)) return
      ! a stream forced on leaves it mapped and unread; forced off with it off the device maps it
      topts%device%vv_stream = 1
      call rccsd_triples_finish(state, status, topts)
      call check(error, .not. status%has_error() .and. state%ints%vv_mapped .and. &
                 abs(state%result%e_t - e_stream) <= TOL_VTILE_STREAM, "the forced stream: "//status%get_message())
      if (allocated(error)) return
      call state%ints%unmap_vv()
      topts%device%vv_stream = 0
      topts%device_free_cap = (plan_s + 4_int64*vvp)/2
      topts%device%vv_stream = -1
      call rccsd_triples_finish(state, status, topts)
      call check(error, .not. status%has_error() .and. state%ints%vv_mapped .and. &
                 abs(state%result%e_t - e_stream) <= TOL_VTILE_STREAM, "the stream forced off maps (vv|P): "// &
                 status%get_message())
      if (allocated(error)) return
      topts%device_free_cap = 0_int64
      topts%device%vv_stream = 0
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      mapped = state%ints%vv_mapped
      call rccsd_triples_finish(state, status, topts)
      e0 = state%result%e_t
      call check(error, mapped .and. .not. status%has_error() .and. state%result%has_triples .and. e0 < 0.0_dp .and. &
                 abs(e_stream - e0) <= TOL_VTILE_STREAM, "(T) runs once (vv|P) is back, and the streamed vtile gave its energy: "// &
                 status%get_message()//" "//to_string(e_stream - e0, "es9.2"))
      call state%release()
   end subroutine test_unmapped_triples

   subroutine run_ccsd(im, symmetric, c_tile, stream, state, form, cap, shared, dev_cap, with_comm)
      !! One RI-CCSD run of molecule `im`: converged to 1e-11 on the symmetric path, three iterations from a start
      !! without the pair symmetry on the general one. `stream` is `opts%vv_stream`, `form` the ladder form (0 auto),
      !! `cap` the free device memory the automatic decision sees (0: the device's)
      integer, intent(in) :: im, c_tile, stream
      logical, intent(in) :: symmetric
      type(trc_rccsd_state_t), intent(inout) :: state
      integer, intent(in), optional :: form
      integer(int64), intent(in), optional :: cap, dev_cap
      integer, intent(in), optional :: shared   !! `opts%vv_shared`; a communicator (one rank) comes with it
      logical, intent(in), optional :: with_comm

      type(trc_rccsd_options_t) :: opts
      integer :: no, nv, i, j, a, b

      opts%nocc = mol(im)%nocc
      opts%nfrozen = MOL_NFROZEN(im)
      opts%conv_energy = 1.0e-11_dp
      opts%conv_amplitude = 1.0e-9_dp
      opts%max_iterations = 100
      opts%ladder%c_tile = c_tile
      opts%vv_stream = stream
      if (present(form)) opts%ladder%form = form
      if (present(cap)) opts%vv_free_cap = cap
      if (present(dev_cap)) opts%device_free_cap = dev_cap
      if (present(shared)) opts%vv_shared = shared
      if (present(shared) .or. present(with_comm)) then
         opts%comm = ensure_comm()
         opts%has_comm = .true.
         if (present(with_comm)) opts%has_comm = with_comm
      end if
      if (.not. symmetric) then
         no = mol(im)%nocc - MOL_NFROZEN(im)
         nv = mol(im)%bas%nao_sph - mol(im)%nocc
         opts%max_iterations = 3
         call state%amps%init(no, nv)
         state%amps%t1 = 0.0_dp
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
      end if
      call trc_rccsd_solve(mol(im)%bas, mol(im)%aux, mol(im)%pl, mol(im)%res%cmo(:, :, 1), mol(im)%res%eps(:, 1), &
                           opts, la, state)
   end subroutine run_ccsd

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state
      integer :: forms(2), k

      call ensure_molecule(1)
      if (.not. mol(1)%supported) return
      forms = [RCCSD_LADDER_ASSEMBLED, RCCSD_LADDER_DIRECT]
      do k = 1, size(forms)
         call run_ccsd(1, .true., 0, 1, state, form=forms(k))
         call check(error, state%result%refused .and. index(state%result%message, "half") > 0 .and. &
                    index(state%result%message, "stream") > 0 .and. state%result%no == 0, &
                    "stream on with ladder form "//to_string(forms(k))//" is refused before the integrals are built, saying "// &
                    "why: '"//trim(state%result%message)//"'")
         call state%release()
         if (allocated(error)) return
      end do
      call run_ccsd(1, .true., 0, 2, state)
      call check(error, state%result%refused .and. index(state%result%message, "vv_stream") > 0, &
                 "opts%vv_stream 2 is refused: '"//trim(state%result%message)//"'")
      call state%release()
      if (allocated(error)) return
      ! the stream off takes the assembled form as it always did, and the explicit half form takes the stream
      call run_ccsd(1, .true., 0, -1, state, form=RCCSD_LADDER_ASSEMBLED)
      call check(error, .not. state%result%refused .and. state%result%converged .and. .not. state%result%vv_streamed, &
                 "stream off with the assembled form runs resident: '"//trim(state%result%message)//"'")
      call state%release()
      if (allocated(error)) return
      call run_ccsd(1, .true., 0, 1, state, form=RCCSD_LADDER_HALF)
      call check(error, .not. state%result%refused .and. state%result%vv_streamed, &
                 "stream on with the explicit half form streams: '"//trim(state%result%message)//"'")
      call state%release()
   end subroutine test_refusals

   subroutine test_decision(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_stream_t) :: d
      integer(int64) :: vvp, free
      character(len=300) :: line

      vvp = 8_int64*100*100*300   ! 24 MB
      ! forced
      call rccsd_stream_decide(1, 0, 100, 300, 1000_int64*vvp, .false., d)
      call check(error, d%on .and. d%why == 0 .and. d%vvp_bytes == vvp, "on forced by the option, even with plenty free")
      if (allocated(error)) return
      call rccsd_stream_decide(-1, 0, 100, 300, vvp, .false., d)
      call check(error, .not. d%on .and. d%why == 0, "off forced by the option, even where (vv|P) fills the device")
      if (allocated(error)) return
      ! the environment stands in for auto, never above an option
      call rccsd_stream_decide(0, 1, 100, 300, 1000_int64*vvp, .false., d)
      call check(error, d%on .and. d%why == 1, "the environment's on stands in for auto")
      if (allocated(error)) return
      call rccsd_stream_decide(0, -1, 100, 300, vvp, .false., d)
      call check(error, .not. d%on .and. d%why == 1, "the environment's off stands in for auto")
      if (allocated(error)) return
      call rccsd_stream_decide(-1, 1, 100, 300, vvp, .false., d)
      call check(error, .not. d%on .and. d%why == 0, "an explicit option is above the environment")
      if (allocated(error)) return
      ! auto: the quarter
      free = 4_int64*vvp
      call rccsd_stream_decide(0, 0, 100, 300, free - 1, .false., d)
      call check(error, d%on .and. d%why == 2, "auto: (vv|P) just above a quarter of the free memory streams")
      if (allocated(error)) return
      call rccsd_stream_decide(0, 0, 100, 300, free, .false., d)
      call check(error, .not. d%on .and. d%why == 3, "auto: (vv|P) at a quarter of the free memory stays resident")
      if (allocated(error)) return
      call rccsd_stream_decide(0, 0, 100, 300, -1_int64, .false., d)
      call check(error, .not. d%on, "auto: an unknown free memory (the host build) never streams")
      if (allocated(error)) return
      call rccsd_stream_decide(0, 0, 100, 300, vvp, .true., d)
      call check(error, .not. d%on, "auto leaves an explicit assembled or direct form alone")
      if (allocated(error)) return
      call rccsd_stream_describe(d, 7, .false., line)
      call check(error, index(line, "stream off") > 0 .and. index(line, "GB") > 0, "the log line says off and the size: "// &
                 trim(line))
      if (allocated(error)) return
      call rccsd_stream_decide(1, 0, 100, 300, 0_int64, .false., d)
      call rccsd_stream_describe(d, 7, .false., line)
      call check(error, index(line, "stream on") > 0 .and. index(line, "7 rows") > 0 .and. index(line, "forced") > 0, &
                 "the log line says on, forced, and the rows of a tile: "//trim(line))
      if (allocated(error)) return
      call rccsd_stream_describe(d, 7, .true., line)
      call check(error, index(line, "mapped on the device") > 0, "and, with the array mapped, that the ladder reads it there: "// &
                 trim(line))
   end subroutine test_decision

   subroutine test_words(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=8), parameter :: ON(5) = [character(len=8) :: "on", "ON", " 1", "true", "Yes"]
      character(len=8), parameter :: OFF(4) = [character(len=8) :: "off", "Off", "0", "no"]
      character(len=8), parameter :: BAD(5) = [character(len=8) :: "maybe", "2", "onn", "-1", "of"]
      integer :: k, mode
      logical :: ok

      do k = 1, size(ON)
         call rccsd_stream_parse(ON(k), mode, ok)
         call check(error, ok .and. mode == 1, "'"//trim(ON(k))//"' is on")
         if (allocated(error)) return
      end do
      do k = 1, size(OFF)
         call rccsd_stream_parse(OFF(k), mode, ok)
         call check(error, ok .and. mode == -1, "'"//trim(OFF(k))//"' is off")
         if (allocated(error)) return
      end do
      call rccsd_stream_parse("auto", mode, ok)
      call check(error, ok .and. mode == 0, "auto is auto")
      if (allocated(error)) return
      do k = 1, size(BAD)
         call rccsd_stream_parse(BAD(k), mode, ok)
         call check(error, .not. ok, "'"//trim(BAD(k))//"' is none of on, off, auto")
         if (allocated(error)) return
      end do
      call rccsd_stream_parse("a very long word indeed", mode, ok)
      call check(error, .not. ok, "a word longer than any valid one is refused")
      if (allocated(error)) return
      ! split is a word of the shared copy alone
      call rccsd_stream_parse("split", mode, ok)
      call check(error, .not. ok .and. mode == 0, "split is not a word of the stream")
      if (allocated(error)) return
      call rccsd_stream_parse(" Split", mode, ok, split_word=.true.)
      call check(error, ok .and. mode == 2, "split is mode 2 where it is a word")
      if (allocated(error)) return
      call rccsd_stream_parse("on", mode, ok, split_word=.true.)
      call check(error, ok .and. mode == 1, "and on is still on there")
   end subroutine test_words

   subroutine test_auto_run(error)
      !! (vv|P) of water is 8 v^2 naux bytes: with the free memory the decision sees at four times that less a byte AUTO
      !! streams, at four times it does not (`opts%vv_free_cap`, the hook that leaves the run's other size checks alone)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state, plain, edge
      integer(int64) :: vvp

      call ensure_molecule(1)
      if (.not. mol(1)%supported) return
      call run_ccsd(1, .true., 0, 0, plain)
      call check(error, .not. plain%result%refused .and. .not. plain%result%vv_streamed, &
                 "auto on an unknown device memory (the host build) does not stream")
      if (allocated(error)) return
      vvp = 8_int64*plain%result%nv*plain%result%nv*plain%result%naux
      call run_ccsd(1, .true., 0, 0, state, cap=4_int64*vvp - 1)
      ! one rank has no slab form to free the array: the whole of it is mapped and the ladder, AUTO's form kept, reads it there
      call check(error, .not. state%result%refused .and. state%result%vv_stream_on .and. .not. state%result%vv_streamed .and. &
                 .not. state%result%vv_unmapped, "auto at a free memory just under 4 (vv|P) decides on, and on one rank the "// &
                 "ladder reads the mapped array")
      if (.not. allocated(error)) call check(error, abs(state%result%e_ccsd - plain%result%e_ccsd) <= TOL_ENERGY, &
                                            "and gives the energy of the run that does not: "// &
                                            to_string(state%result%e_ccsd - plain%result%e_ccsd, "es9.2"))
      call state%release()
      if (.not. allocated(error)) then
         call run_ccsd(1, .true., 0, 0, edge, cap=4_int64*vvp)
         call check(error, .not. edge%result%refused .and. .not. edge%result%vv_stream_on, &
                    "auto at a free memory of 4 (vv|P) does not")
      end if
      call edge%release()
      call plain%release()
   end subroutine test_auto_run

   subroutine test_env_read(error)
      !! `env_expect`: the mode the second ctest entry set (the word is in the first command-line argument after `env`)
      type(error_type), allocatable, intent(out) :: error
      integer :: mode, want
      character(len=300) :: message
      character(len=32) :: word
      logical :: ok

      call get_command_argument(2, word)
      call rccsd_stream_parse(word, want, ok)
      call rccsd_stream_from_env(mode, message)
      if (ok) then
         call check(error, mode == want .and. len_trim(message) == 0, "the variable '"//trim(word)//"' is mode "// &
                    to_string(want)//", read "//to_string(mode)//" '"//trim(message)//"'")
      else
         call check(error, mode == 0 .and. index(message, RCCSD_STREAM_ENV) > 0 .and. index(message, "on, off or auto") > 0, &
                    "the bad value '"//trim(word)//"' is an error that names the variable and the words: '"// &
                    trim(message)//"'")
      end if
   end subroutine test_env_read

   subroutine test_env_run(error)
      !! A run under the variable: a good word is the mode of an auto option (water, stream forced by the environment), a
      !! bad one refuses the run before the integrals, whatever the option says
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state, explicit
      integer :: want
      logical :: ok
      character(len=32) :: word

      call get_command_argument(2, word)
      call rccsd_stream_parse(word, want, ok)
      call ensure_molecule(1)
      if (.not. mol(1)%supported) return
      call run_ccsd(1, .true., 0, 0, state)
      if (.not. ok) then
         call check(error, state%result%refused .and. index(state%result%message, RCCSD_STREAM_ENV) > 0 .and. &
                    index(state%result%message, "on, off or auto") > 0 .and. state%result%no == 0, &
                    "a bad variable refuses the run before the integrals, naming it: '"//trim(state%result%message)//"'")
         call state%release()
         if (allocated(error)) return
         call run_ccsd(1, .true., 0, 1, explicit)
         call check(error, explicit%result%refused, "and it does so with an explicit option too")
         call explicit%release()
         return
      end if
      call check(error, .not. state%result%refused .and. state%result%vv_streamed .eqv. (want == 1), &
                 "the environment's '"//trim(word)//"' decides an auto run: streamed "//to_string(state%result%vv_streamed))
      if (allocated(error)) then
         call state%release()
         return
      end if
      ! an explicit option is above it
      call run_ccsd(1, .true., 0, -1, explicit)
      call check(error, .not. explicit%result%refused .and. .not. explicit%result%vv_streamed, &
                 "an explicit off is above the variable")
      call explicit%release()
      call state%release()
   end subroutine test_env_run

   subroutine test_shared_build_water(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_shared_builds(error, 1)
   end subroutine test_shared_build_water

   subroutine test_shared_build_h2o2(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_shared_builds(error, 2)
   end subroutine test_shared_build_h2o2

   subroutine compare_shared_builds(error, im)
      !! `ints%build` with `vv_shared` (one rank and its window: (vv|P) is in the store and `b_vv` is not allocated) against the
      !! private streamed build at the same tile height and auxiliary blocks: every block bit for bit on a host build (the
      !! per-tile solve is row independent and the tile height is the same), the flops of the pieces, the slab form's raw rows
      !! and the dense (ia|bc) block read from the store, and, after `unshare`, the private array. One rank deals all the
      !! (block, tile) pairs and all the solve tiles to itself (mod(q, 1) = 0), so what is checked here is the window's fill, a
      !! column block or a row range missed or written twice; the dealing over several ranks is `rccsd_mpi`'s (np >= 2).
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: im

      type(trc_rccsd_ints_t) :: priv, sh
      type(trc_rccsd_ints_options_t) :: bopts
      type(trc_rccsd_dslab_t) :: slab
      real(dp), allocatable :: rows_p(:, :), rows_s(:, :), ovvv_p(:, :, :, :), ovvv_s(:, :, :, :)
      integer :: tiles(3), blocks(2), k, m, nv, stat_p, stat_s
      real(dp) :: worst, tol
      character(len=:), allocatable :: label

      call ensure_molecule(im)
      if (.not. mol(im)%supported) return
      label = trim(MOL_LABEL(im))
      bopts%nalpha = mol(im)%nocc
      bopts%nbeta = mol(im)%nocc
      bopts%nfrozen = MOL_NFROZEN(im)
      bopts%vv_stream = .true.
      call priv%build(mol(im)%bas, mol(im)%aux, mol(im)%pl, mol(im)%res%cmo(:, :, 1), mol(im)%res%eps(:, 1), la, bopts)
      nv = priv%nv
      call priv%release()
      tiles = [1, 3, nv]
      blocks = [0, 30]
      do m = 1, size(blocks)
         do k = 1, size(tiles)
            bopts%vv_shared = .false.
            bopts%aux_block = blocks(m)
            bopts%vv_tile = tiles(k)
            call priv%build(mol(im)%bas, mol(im)%aux, mol(im)%pl, mol(im)%res%cmo(:, :, 1), mol(im)%res%eps(:, 1), la, bopts)
            bopts%vv_shared = .true.
            bopts%comm = ensure_comm()
            call sh%build(mol(im)%bas, mol(im)%aux, mol(im)%pl, mol(im)%res%cmo(:, :, 1), mol(im)%res%eps(:, 1), la, bopts)
            call check(error, .not. priv%status%has_error() .and. .not. sh%status%has_error(), label//": builds: "// &
                       priv%status%get_message()//sh%status%get_message())
            if (allocated(error)) return
            call check(error, sh%vv_store%is_open() .and. .not. allocated(sh%b_vv) .and. sh%has_vv() .and. &
                       sh%vv_elements() == priv%vv_elements() .and. .not. sh%vv_mapped .and. len_trim(sh%vv_why) > 0, &
                       label//": the shared build holds (vv|P) in the window only, off the device, with a reason")
            if (allocated(error)) return
            tol = 0.0_dp
#ifdef TRC_DEVICE
            tol = TOL_BUILD
#endif
            worst = max(maxval(abs(sh%oovv - priv%oovv)), maxval(abs(sh%b_oo - priv%b_oo)), maxval(abs(sh%b_ov - priv%b_ov)), &
                        maxval(abs(sh%oooo - priv%oooo)), maxval(abs(sh%ooov - priv%ooov)), maxval(abs(sh%ovov - priv%ovov)))
            call check(error, worst <= tol, label//", tile "//to_string(tiles(k))//", aux_block "//to_string(blocks(m))// &
                       ": a block of the shared build differs from the private one by "//to_string(worst, "es9.2"))
            if (allocated(error)) return
            call check(error, all(sh%flops == priv%flops), label//": the flops of the pieces differ")
            if (allocated(error)) return
            ! the slab form's raw rows, and the dense block, read from the store
            slab = rccsd_layout_dslab_full(sh%nv)
            call rccsd_ints_keep_rows(priv, slab, rows_p, stat_p)
            call rccsd_ints_keep_rows(sh, slab, rows_s, stat_s)
            call check(error, stat_p == 0 .and. stat_s == 0 .and. maxval(abs(rows_p - rows_s)) <= tol, &
                       label//": keep_rows from the store is the private rows")
            call rccsd_ints_drop_rows(rows_p)
            call rccsd_ints_drop_rows(rows_s)
            if (allocated(error)) return
            allocate (ovvv_p(sh%no, sh%nv, sh%nv, sh%nv), ovvv_s(sh%no, sh%nv, sh%nv, sh%nv))
            call priv%fill_ovvv(ovvv_p)
            call sh%fill_ovvv(ovvv_s)
            call check(error, maxval(abs(ovvv_p - ovvv_s)) <= tol, label//": fill_ovvv from the store is the private one")
            deallocate (ovvv_p, ovvv_s)
            if (allocated(error)) return
            if (k == 2) then
               ! the window is closed by `release` alone, and the type is empty
               call sh%release()
               call check(error, .not. sh%vv_store%is_open() .and. .not. sh%has_vv() .and. sh%stamp == 0, &
                          label//": release closes the window")
            else
               call sh%unshare()
               call check(error, .not. sh%vv_store%is_open() .and. allocated(sh%b_vv) .and. .not. sh%vv_mapped, &
                          label//": unshare closes the window and leaves a private array")
               if (.not. allocated(error)) call check(error, maxval(abs(sh%b_vv - priv%b_vv)) <= tol, &
                                                     label//": the private copy is the private build's (vv|P)")
               call sh%release()
            end if
            call priv%release()
            if (allocated(error)) return
         end do
      end do
   end subroutine compare_shared_builds

   subroutine test_shared_ladder(error)
      !! The half-form ladder with its tiles from the host, over shared ints (its tiles read from the window) and over the same
      !! build made private: the same ladder, bit for bit on a host build
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: priv, sh
      type(trc_rccsd_ints_options_t) :: bopts
      real(dp), allocatable :: hp(:), hs(:)
      real(dp) :: tol
      integer(int64) :: bytes_p, bytes_s

      call ensure_molecule(1)
      if (.not. mol(1)%supported) return
      bopts%nalpha = mol(1)%nocc
      bopts%nbeta = mol(1)%nocc
      bopts%nfrozen = MOL_NFROZEN(1)
      bopts%vv_stream = .true.
      bopts%vv_tile = 3
      call priv%build(mol(1)%bas, mol(1)%aux, mol(1)%pl, mol(1)%res%cmo(:, :, 1), mol(1)%res%eps(:, 1), la, bopts)
      bopts%vv_shared = .true.
      bopts%comm = ensure_comm()
      call sh%build(mol(1)%bas, mol(1)%aux, mol(1)%pl, mol(1)%res%cmo(:, :, 1), mol(1)%res%eps(:, 1), la, bopts)
      call check(error, .not. priv%status%has_error() .and. .not. sh%status%has_error() .and. sh%vv_store%is_open(), &
                 "builds: "//priv%status%get_message()//sh%status%get_message())
      if (allocated(error)) return
      call ladder_h(priv, hp, bytes_p)
      call ladder_h(sh, hs, bytes_s)
      tol = 0.0_dp
#ifdef TRC_DEVICE
      tol = TOL_BUILD
#endif
      call check(error, size(hp) > 0 .and. maxval(abs(hp)) > 0.0_dp .and. maxval(abs(hp - hs)) <= tol, &
                 "the ladder with tiles read from the window is the private one: "//to_string(maxval(abs(hp - hs)), "es9.2"))
      call check(error, sh%vv_store%is_open(), "the ladder left the window open")
      ! both took their tiles from the host (the private rows, the window), none gathered them on the device
      call check(error, bytes_p >= 8_int64*priv%nv*priv%nv*priv%naux .and. bytes_s == bytes_p, &
                 "the ladder's tiles came from the host copy and from the window: "//to_string(bytes_p)//" and "// &
                 to_string(bytes_s)//" bytes")
      call sh%release()
      call priv%release()
   end subroutine test_shared_ladder

   subroutine ladder_h(ints, h, host_bytes)
      !! The half-form ladder of random amplitudes with its (vv|P) tiles (3 rows) read from the host, as the host array `h`
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), allocatable, intent(out) :: h(:)
      integer(int64), intent(out) :: host_bytes   !! the bytes of tiles `fill_rows` copied from the host

      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_inter_t) :: inter
      type(trc_rccsd_scratch_t) :: scr
      type(trc_rccsd_ladder_t) :: lad
      type(trc_rccsd_lscratch_t) :: ls
      type(trc_rccsd_ladder_options_t) :: lopts
      integer :: i, j, a, b

      call amps%init(ints%no, ints%nv)
      ! the same amplitudes on every call, without the pair symmetry
      do b = 1, ints%nv
         do a = 1, ints%nv
            do j = 1, ints%no
               do i = 1, ints%no
                  amps%t2(i, j, a, b) = 1.0e-2_dp*sin(real(i + 2*j + 3*a + 5*b, dp))
               end do
               amps%t1(j, a) = 1.0e-2_dp*cos(real(j + 7*a, dp))
            end do
         end do
      end do
      call amps%push()
      call inter%init(ints%no, ints%nv)
      call scr%init(ints)
      call rccsd_inter_build_tau(ints, amps, inter, scr)
      call lad%init(ints%no, ints%nv)
      lopts%vv_host = .true.
      lopts%c_tile = 3
      call ls%init(ints, lopts)
      call rccsd_ladder_pp(ints, inter, lad, ls, la, .false.)
      host_bytes = ls%host_tile_bytes
      !$acc update self(lad%h)
      allocate (h(size(lad%h)))
      h = reshape(lad%h, [size(lad%h)])
      call ls%release()
      call lad%release()
      call scr%release()
      call inter%release()
      call amps%release()
   end subroutine ladder_h

   subroutine test_shared_water(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_shared_runs(error, 1, .true.)
      if (allocated(error)) return
      call compare_shared_runs(error, 1, .false.)
   end subroutine test_shared_water

   subroutine test_shared_h2o2(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_shared_runs(error, 2, .true.)
   end subroutine test_shared_h2o2

   subroutine compare_shared_runs(error, im, symmetric)
      !! A whole run with the shared store (`vv_shared` on, one rank with its window) against the private stream at the same
      !! tile height: the same energy, iterations and amplitudes (bit for bit on a host build). (vv|P) fits on the (host) device,
      !! so the forced window is built, copied out and mapped before the setups and closed (`stream_place`): the run iterates
      !! from a private array like the private stream, and the (T) is the private run's. Iterating from the window needs a
      !! slab form, so it is `rccsd_mpi`'s (np >= 2).
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: im
      logical, intent(in) :: symmetric

      type(trc_rccsd_state_t) :: priv, sh
      type(trc_rccsd_triples_options_t) :: topts
      type(error_t) :: st_p, st_s
      real(dp) :: tol, d1, d2
      character(len=:), allocatable :: label

      call ensure_molecule(im)
      if (.not. mol(im)%supported) return
      label = trim(MOL_LABEL(im))//merge(", symmetric tau", ", general tau  ", symmetric)
      tol = 0.0_dp
#ifdef TRC_DEVICE
      tol = TOL_AMPS
#endif
      call run_ccsd(im, symmetric, 3, 1, priv)
      call run_ccsd(im, symmetric, 3, 1, sh, shared=1)
      call check(error, .not. priv%result%refused .and. .not. sh%result%refused, label//": refused: "// &
                 trim(priv%result%message)//trim(sh%result%message))
      if (allocated(error)) return
      call check(error, sh%result%vv_shared .and. .not. priv%result%vv_shared, label//": result%vv_shared says which ran")
      if (allocated(error)) return
      call check(error, .not. sh%ints%vv_store%is_open() .and. allocated(sh%ints%b_vv) .and. sh%ints%vv_mapped, &
                 label//": a (vv|P) that fits was copied out and mapped before the setups, the window closed")
      if (allocated(error)) return
      call check(error, sh%result%iterations == priv%result%iterations .and. sh%result%converged .eqv. priv%result%converged &
                 .and. abs(sh%result%e_ccsd - priv%result%e_ccsd) <= tol, label//": E_CCSD differs by "// &
                 to_string(sh%result%e_ccsd - priv%result%e_ccsd, "es9.2")//", iterations "// &
                 to_string(sh%result%iterations)//" against "//to_string(priv%result%iterations))
      if (allocated(error)) return
      d1 = maxval(abs(sh%amps%t1 - priv%amps%t1))
      d2 = maxval(abs(sh%amps%t2 - priv%amps%t2))
      call check(error, d1 <= tol .and. d2 <= tol, label//": amplitudes differ, t1 "//to_string(d1, "es9.2")//", t2 "// &
                 to_string(d2, "es9.2"))
      if (allocated(error)) return
      if (symmetric) then
         topts%use_device = .true.
         topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
         call rccsd_triples_finish(priv, st_p, topts)
         call rccsd_triples_finish(sh, st_s, topts)
         call check(error, .not. st_p%has_error() .and. .not. st_s%has_error() .and. priv%result%has_triples .and. &
                    sh%result%has_triples .and. abs(sh%result%e_t - priv%result%e_t) <= TOL_TRIPLES &
                    , label//": (T) after the copy out of the window is the private run's: "// &
                    to_string(sh%result%e_t - priv%result%e_t, "es9.2")//" "//st_p%get_message()//st_s%get_message())
      end if
      call priv%release()
      call sh%release()
   end subroutine compare_shared_runs

   subroutine test_shared_refusals(error)
      !! The shared store is the stream's host copy. Asked for explicitly with the stream explicitly off the run is refused before
      !! any integral is built, with the reason. Where it does not apply for another reason (the stream off by auto, no
      !! communicator: the CLI of one process) the run goes on with a private copy; a mode outside -1..1 is refused
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state

      call ensure_molecule(1)
      if (.not. mol(1)%supported) return
      call run_ccsd(1, .true., 0, -1, state, shared=1)
      call check(error, state%result%refused .and. index(state%result%message, "stream on") > 0 .and. &
                 index(state%result%message, "shared") > 0 .and. state%result%no == 0, &
                 "shared on with the stream explicitly off is refused before the build, saying so: '"// &
                 trim(state%result%message)//"'")
      call state%release()
      if (allocated(error)) return
      call run_ccsd(1, .true., 0, 0, state, shared=1)
      call check(error, .not. state%result%refused .and. state%result%converged .and. .not. state%result%vv_shared, &
                 "shared on with the stream off by auto runs on a private copy: '"//trim(state%result%message)//"'")
      call state%release()
      if (allocated(error)) return
      call run_ccsd(1, .true., 0, 1, state, shared=1, with_comm=.false.)
      call check(error, .not. state%result%refused .and. state%result%converged .and. .not. state%result%vv_shared, &
                 "shared on without a communicator has nothing to share: a private copy, no refusal: '"// &
                 trim(state%result%message)//"'")
      call state%release()
      if (allocated(error)) return
      call run_ccsd(1, .true., 0, 1, state, shared=3)
      call check(error, state%result%refused .and. index(state%result%message, "vv_shared") > 0 .and. state%result%no == 0, &
                 "opts%vv_shared 3 is refused: '"//trim(state%result%message)//"'")
      call state%release()
      if (allocated(error)) return
      ! off, and auto on one rank, keep the private copy
      call run_ccsd(1, .true., 0, 1, state, shared=-1)
      call check(error, .not. state%result%refused .and. state%result%vv_stream_on .and. .not. state%result%vv_shared, &
                 "shared off with the stream on runs private: '"//trim(state%result%message)//"'")
      call state%release()
      if (allocated(error)) return
      call run_ccsd(1, .true., 0, 1, state, shared=0)
      call check(error, .not. state%result%refused .and. .not. state%result%vv_shared, &
                 "shared auto on one rank is private (several ranks only): '"//trim(state%result%message)//"'")
      call state%release()
   end subroutine test_shared_refusals

   subroutine test_shared_after_open(error)
      !! A (vv|P) that does not fit on the device (`vv_free_cap`) stays in the window; one rank has no slab form, so the run is
      !! refused AFTER the build with the window open (`vv_settle`), the window is closed by the release on the way out, the
      !! state holds nothing, and the same state runs a correct solve afterwards. (A memory that fails the setups of a (vv|P)
      !! that fits is refused after the window was copied out and closed: `rccsd_mpi` fail c.)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state, plain

      call ensure_molecule(1)
      if (.not. mol(1)%supported) return
      call run_ccsd(1, .true., 0, 1, plain)
      call run_ccsd(1, .true., 0, 1, state, shared=1, cap=1000_int64)
      call check(error, state%result%refused .and. state%result%no > 0 .and. state%ints%stamp == 0 .and. &
                 .not. state%ints%vv_store%is_open() .and. .not. state%ints%has_vv() .and. &
                 index(state%result%message, "slab form is not available") > 0, &
                 "refused after the build with the window open, then closed and empty: '"//trim(state%result%message)//"'")
      if (allocated(error)) return
      call run_ccsd(1, .true., 0, 1, state, shared=1)
      call check(error, .not. state%result%refused .and. state%result%vv_shared .and. state%result%converged .and. &
                 abs(state%result%e_ccsd - plain%result%e_ccsd) <= TOL_ENERGY, &
                 "the same state then runs a correct solve: '"//trim(state%result%message)//"'")
      call state%release()
      call plain%release()
   end subroutine test_shared_after_open

   subroutine test_store_line(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=300) :: line

      call rccsd_stream_describe_store(.true., 67000000000_int64, 4, line)
      call check(error, index(line, "shared") > 0 .and. index(line, "67.000 GB") > 0 .and. index(line, "4 ranks") > 0 .and. &
                 index(line, "node rank 0 owns") > 0, "the shared line names the size, the ranks and the owner: "//trim(line))
      if (allocated(error)) return
      call rccsd_stream_describe_store(.true., 67000000000_int64, 4, line, nodes=4, node_bytes=16750000000_int64)
      call check(error, index(line, "split") > 0 .and. index(line, "4 nodes") > 0 .and. index(line, "16.750 GB") > 0, &
                 "the line of a split store has the nodes and this node's bytes: "//trim(line))
      if (allocated(error)) return
      call rccsd_stream_describe_store(.false., 67000000000_int64, 4, line)
      call check(error, index(line, "private") > 0 .and. index(line, "67.000 GB") > 0 .and. index(line, "each rank") > 0, &
                 "the private line: "//trim(line))
   end subroutine test_store_line

   subroutine test_shared_env_read(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: mode, want
      character(len=300) :: message
      character(len=32) :: word
      logical :: ok

      call get_command_argument(2, word)
      call rccsd_stream_parse(word, want, ok)
      call rccsd_stream_shared_from_env(mode, message)
      if (ok) then
         call check(error, mode == want .and. len_trim(message) == 0, "the variable '"//trim(word)//"' is mode "// &
                    to_string(want)//", read "//to_string(mode)//" '"//trim(message)//"'")
      else
         call check(error, mode == 0 .and. index(message, RCCSD_SHARED_ENV) > 0 .and. index(message, "on, off or auto") > 0, &
                    "the bad value '"//trim(word)//"' is an error that names the variable and the words: '"//trim(message)//"'")
      end if
   end subroutine test_shared_env_read

   subroutine test_shared_env_run(error)
      !! A stream-on run under TERCO_RCCSD_VV_SHARED: a good word is the mode of an auto option (on: shared, off: private), a
      !! bad one refuses the run before the integrals, and an explicit option is above it
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state, explicit
      integer :: want
      logical :: ok
      character(len=32) :: word

      call get_command_argument(2, word)
      call rccsd_stream_parse(word, want, ok)
      call ensure_molecule(1)
      if (.not. mol(1)%supported) return
      call run_ccsd(1, .true., 0, 1, state, shared=0)
      if (.not. ok) then
         call check(error, state%result%refused .and. index(state%result%message, RCCSD_SHARED_ENV) > 0 .and. &
                    state%result%no == 0, "a bad variable refuses the run before the integrals, naming it: '"// &
                    trim(state%result%message)//"'")
         call state%release()
         return
      end if
      call check(error, .not. state%result%refused .and. state%result%vv_shared .eqv. (want == 1), &
                 "the environment's '"//trim(word)//"' decides an auto run: shared "//to_string(state%result%vv_shared))
      if (allocated(error)) then
         call state%release()
         return
      end if
      call run_ccsd(1, .true., 0, 1, explicit, shared=-1)
      call check(error, .not. explicit%result%refused .and. .not. explicit%result%vv_shared, "an explicit off is above the variable")
      call explicit%release()
      if (want == 1) then
         ! the environment never refuses a run: where the store does not apply (the stream off, no communicator) the copy is private
         call run_ccsd(1, .true., 0, -1, explicit, shared=0)
         call check(error, .not. explicit%result%refused .and. explicit%result%converged .and. .not. explicit%result%vv_shared, &
                    "the variable's on with the stream off does not refuse: '"//trim(explicit%result%message)//"'")
         call explicit%release()
         if (allocated(error)) then
            call state%release()
            return
         end if
         call run_ccsd(1, .true., 0, 1, explicit, with_comm=.false.)
         call check(error, .not. explicit%result%refused .and. explicit%result%converged .and. .not. explicit%result%vv_shared, &
                    "the variable's on without a communicator does not refuse: '"//trim(explicit%result%message)//"'")
         call explicit%release()
      end if
      call state%release()
   end subroutine test_shared_env_run

   function ensure_comm() result(comm)
      !! The run's communicator: pic-mpi's world of this one process (the serial backend, or MPI started here)
      type(comm_t) :: comm

      if (.not. comm_ready) then
         call pic_mpi_init()
         run_comm = comm_world()
         comm_ready = .true.
      end if
      comm = run_comm
   end function ensure_comm

   subroutine ensure_molecule(im)
      integer, intent(in) :: im

      integer, allocatable :: zint(:)
      integer :: dev

      if (mol(im)%built) return
      mol(im)%built = .true.
      dev = trc_bind_device(0)
      call load_molecule(im, mol(im)%bas, mol(im)%aux, mol(im)%pl, zint, mol(im)%nocc, mol(im)%supported)
      if (.not. mol(im)%supported) then
         print "(a)", "SKIP check_rccsd_vv_stream: this build's density-fitting kernels stop below the RIFIT shells"
         return
      end if
      call run_scf(mol(im)%bas, mol(im)%nocc, mol(im)%res)
      if (.not. la_ready) then
         call la%init(2)
         la_ready = .true.
      end if
   end subroutine ensure_molecule

   subroutine release_fixture()
      integer :: im

      do im = 1, NMOL
         call mol(im)%pl%release()
         call mol(im)%aux%release()
         call mol(im)%bas%release()
      end do
      call la%release()
      if (comm_ready) then
         call run_comm%finalize()
         call pic_mpi_finalize()
         comm_ready = .false.
      end if
   end subroutine release_fixture

end module check_rccsd_vv_stream_suite

program check_rccsd_vv_stream
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_vv_stream_suite, only: collect_check_rccsd_vv_stream, collect_check_rccsd_vv_stream_env, &
                                           collect_check_rccsd_vv_shared_env, release_fixture
   implicit none
   integer :: stat
   character(len=16) :: mode

   stat = 0
   mode = ""
   call get_command_argument(1, mode)
   if (trim(mode) == "env") then
      call run_testsuite(collect_check_rccsd_vv_stream_env, error_unit, stat, parallel=.false.)
   else if (trim(mode) == "envshared") then
      call run_testsuite(collect_check_rccsd_vv_shared_env, error_unit, stat, parallel=.false.)
   else
      call run_testsuite(collect_check_rccsd_vv_stream, error_unit, stat, parallel=.false.)
   end if
   call release_fixture()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_vv_stream
