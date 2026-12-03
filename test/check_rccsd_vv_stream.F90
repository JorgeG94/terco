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
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t, rccsd_ints_keep_rows, rccsd_ints_drop_rows
   use trc_rccsd_layout, only: trc_rccsd_dslab_t, rccsd_layout_dslab_full
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t, trc_rccsd_scratch_t, rccsd_inter_one_particle, &
                              rccsd_inter_lvv
   use trc_rccsd_ladder, only: trc_rccsd_ladder_t, trc_rccsd_lscratch_t, trc_rccsd_ladder_options_t, rccsd_ladder_pp
   use trc_rccsd_triples, only: trc_rccsd_triples_options_t, rccsd_triples_finish, RCCSD_TRIPLES_DEVICE_IJK
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_scratch_t, trc_rccsd_triples_dev_options_t
   use trc_rccsd_triples_vtile, only: trc_rccsd_triples_vtile_scratch_t
   use trc_rccsd_w, only: trc_rccsd_w_t, trc_rccsd_wscratch_t, trc_rccsd_wrows_work_t, rccsd_w_wvoov, rccsd_w_wvovo, &
                          rccsd_w_wring, rccsd_w_wring_rows, rccsd_w_wring_rows_sizes
   use trc_rccsd_update, only: trc_rccsd_update_t, rccsd_update_t1_partial
   use trc_rccsd_inter, only: rccsd_inter_build_tau
   use trc_rccsd_layout, only: trc_rccsd_split_t
   use trc_rccsd_ladder, only: rccsd_ladder_dressing
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_ladder, only: RCCSD_LADDER_ASSEMBLED, RCCSD_LADDER_DIRECT, RCCSD_LADDER_HALF
   use trc_rccsd_stream, only: trc_rccsd_stream_t, rccsd_stream_parse, rccsd_stream_from_env, rccsd_stream_decide, &
                               rccsd_stream_describe, RCCSD_STREAM_ENV
   use rccsd_test_support, only: NMOL, MOL_LABEL, MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_vv_stream, collect_check_rccsd_vv_stream_env, release_fixture

   real(dp), parameter :: TOL_ENERGY = 1.0e-14_dp  !! stream on against off, absolute: rccsd_mpi's TOL_ONE_RANK_E
   real(dp), parameter :: TOL_BUILD = 1.0e-12_dp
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
                   new_unittest("readers of (vv|P) on the device refuse while it is off it", test_unmapped_readers), &
                   new_unittest("(T) refuses while (vv|P) is off the device and runs once it is back", test_unmapped_triples), &
                   new_unittest("the decision rule", test_decision), &
                   new_unittest("the words of the environment variable", test_words), &
                   new_unittest("auto streams a (vv|P) above a quarter of the free device memory", test_auto_run)]
   end subroutine collect_check_rccsd_vv_stream

   subroutine collect_check_rccsd_vv_stream_env(testsuite)
      !! Run with the variable set by ctest: `TERCO_RCCSD_VV_STREAM` is what the second ctest entry gives it
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("the environment variable is read", test_env_read), &
                   new_unittest("a run takes the environment's mode for auto and refuses a bad value", test_env_run)]
   end subroutine collect_check_rccsd_vv_stream_env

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
      type(trc_rccsd_triples_dev_options_t) :: dopts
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
         if (allocated(error)) return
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
      if (allocated(error)) return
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
      if (allocated(error)) return
      call upd%init(ints, lopts)
      call upd%step(ints, amps, newamps, la_in)
      call check(error, upd%status%has_error() .and. index(upd%status%get_message(), TEXT) > 0, &
                 "a whole update step refuses and says so: '"//upd%status%get_message()//"'")
      call upd%release()
      call newamps%release()
      if (allocated(error)) return
      ! the dressing, whatever the form and the tile source
      call lad%init(no, nv)
      call ls%init(ints, lopts)
      call rccsd_ladder_dressing(ints, amps, inter, lad, ls, la_in)
      call check(error, ls%status%has_error() .and. index(ls%status%get_message(), TEXT) > 0, &
                 "the dressing refuses even with host tiles: '"//ls%status%get_message()//"'")
      call ls%release()
      call lad%release()
      if (allocated(error)) return
      ! both device (T) scratches
      call dev%init(ints, dopts)
      call check(error, dev%status%has_error() .and. index(dev%status%get_message(), TEXT) > 0, &
                 "the tiled (T) scratch refuses: '"//dev%status%get_message()//"'")
      call vt%init(ints, dopts)
      if (.not. allocated(error)) call check(error, vt%status%has_error() .and. index(vt%status%get_message(), TEXT) > 0, &
                                            "the vtile (T) scratch refuses: '"//vt%status%get_message()//"'")
      call dev%release()
      call vt%release()
   end subroutine guarded_readers

   subroutine test_unmapped_triples(error)
      !! The device (T) refuses, with the reason, while (vv|P) is off the device, and runs after `map_vv`
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_triples_options_t) :: topts
      type(error_t) :: status
      real(dp) :: e0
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
      call state%ints%map_vv(mapped)
      call rccsd_triples_finish(state, status, topts)
      e0 = state%result%e_t
      call check(error, mapped .and. .not. status%has_error() .and. state%result%has_triples .and. e0 < 0.0_dp, &
                 "(T) runs once (vv|P) is back: "//status%get_message())
      call state%release()
   end subroutine test_unmapped_triples

   subroutine run_ccsd(im, symmetric, c_tile, stream, state, form, cap)
      !! One RI-CCSD run of molecule `im`: converged to 1e-11 on the symmetric path, three iterations from a start
      !! without the pair symmetry on the general one. `stream` is `opts%vv_stream`, `form` the ladder form (0 auto),
      !! `cap` the free device memory the automatic decision sees (0: the device's)
      integer, intent(in) :: im, c_tile, stream
      logical, intent(in) :: symmetric
      type(trc_rccsd_state_t), intent(inout) :: state
      integer, intent(in), optional :: form
      integer(int64), intent(in), optional :: cap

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
   end subroutine release_fixture

end module check_rccsd_vv_stream_suite

program check_rccsd_vv_stream
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_vv_stream_suite, only: collect_check_rccsd_vv_stream, collect_check_rccsd_vv_stream_env, release_fixture
   implicit none
   integer :: stat
   character(len=16) :: mode

   stat = 0
   mode = ""
   call get_command_argument(1, mode)
   if (trim(mode) == "env") then
      call run_testsuite(collect_check_rccsd_vv_stream_env, error_unit, stat, parallel=.false.)
   else
      call run_testsuite(collect_check_rccsd_vv_stream, error_unit, stat, parallel=.false.)
   end if
   call release_fixture()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_vv_stream
