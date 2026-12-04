module check_rccsd_triples_vtile_suite
   !!
   !! The virtual-tiled (T) of RI-CCSD (src/post_hf/ccsd/trc_rccsd_triples_vtile.F90) against the host reference, the
   !! occupied-driven device routine (trc_rccsd_triples_ijk) and pyscf, on the water and the C1 hydrogen peroxide of
   !! check_rccsd_triples (cc-pVDZ with cc-pVDZ-RIFIT, frozen core 1 and 2), the tolerances of that suite.
   !!
   !! Cases, per molecule:
   !!   1 tile widths 1, 2, 5 (the last tile is shorter), nv - 1 (a tile of one virtual after the first), nv (one tile)
   !!     and the default width: E(T) at the fixed amplitudes against the reference, pyscf and ijk, and the energy of
   !!     every occupied triple against ijk's (every width below nv puts a tile boundary between equal virtual indices:
   !!     a = b = c, and b = c with a above, are each in the tile of c alone)
   !!   2 the converged amplitudes against pyscf's (T), and t1 = 0 against pyscf's no-t1 (T)
   !!   3 groups of 1, 2 and all occupied triples, with the i = j = k triples computed on request (round-off zeros), and
   !!     the (triple, tile) energies: the tiles of width 2 are the sums of the tiles of width 1 that they hold
   !!   4 refusals: a negative tile, a slice size, a part outside the parts, a budget below the plan (the message names Y), amplitudes
   !!     of another size, a NaN amplitude, a stale scratch
   !!   5 the STORE-FED occupied-driven route (t2 from the node's amplitude store, B' staged block by block, the (ov|ov) blocks
   !!     from the factors) with `amps%t2` and `ints%ovov` POISONED (NaN) and no tvb or tvb2 allocated, against the resident
   !!     route on the same inputs: slice caches of 4 and all, staged blocks of 1, 2 and the default orbitals, the i = j = k
   !!     triples on and off, E(T) and every triple's energy to TOL_IJK_TILE and TOL_IJK_TRIPLE (bitwise or not is
   !!     reported); the device bytes inside `rccsd_triples_ijk_plan_bytes`; `rccsd_triples_finish` with the route
   !! and, once, without a molecule:
   !!   - random symmetric integrals, o = 3, nv = 40: widths 1, 7 and 40 against the reference
   !!   - a device memory cap between the scratch of the vtile routine at width 1 and the ijk routine's: ijk refuses,
   !!     vtile runs and gives the uncapped E(T); below the width-1 plan vtile refuses naming its scratch
   !!
   use pic_types, only: dp, int64
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_error, only: error_t
   use trc_device_memory, only: device_memory_set_cap
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_triples, only: rccsd_triples_reference, trc_rccsd_triples_options_t, rccsd_triples_finish, &
                                RCCSD_TRIPLES_DEVICE_IJK
   use trc_rccsd_triples_ijk, only: trc_rccsd_triples_ijk_scratch_t, rccsd_triples_ijk_run, rccsd_triples_ijk_run_scratch, &
                                    rccsd_triples_ijk_plan_bytes
   use trc_rccsd_t2store, only: trc_rccsd_t2store_t, rccsd_t2store_open, rccsd_t2store_close, rccsd_t2store_fill_from_whole
   use trc_rccsd_triples_vtile, only: trc_rccsd_triples_vtile_scratch_t, trc_rccsd_triples_vtile_stats_t, &
                                      rccsd_triples_vtile_run, rccsd_triples_vtile_run_scratch, rccsd_triples_vtile_plan_bytes, rccsd_triples_vtile_tile_deal, &
                                      rccsd_triples_vtile_canonical, rccsd_triples_vtile_streamed
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_dev_options_t
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_vvtile, only: rccsd_vvtile_gather, rccsd_vvtile_pblock, rccsd_vvtile_pblock_cols
   use trc_rccsd_vvstore, only: trc_rccsd_vvstore_t, rccsd_vvstore_open, rccsd_vvstore_close, rccsd_vvstore_scatter, rccsd_vvstore_sync, &
                                rccsd_vvstore_gather, rccsd_vvstore_pblock
   use rccsd_test_support, only: NMOL, MOL_LABEL, MOL_REF, MOL_NFROZEN, load_molecule, run_scf, mo_dipoles
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector
   implicit none
   private
   public :: collect_check_rccsd_triples_vtile, close_comm

   integer, parameter :: NCASE = 5
   integer, parameter :: NWIDTH = 6
   real(dp), parameter :: TOL_PYSCF_FIXED = 1.0e-13_dp  !! as check_rccsd_triples
   real(dp), parameter :: TOL_PYSCF_CONV = 3.0e-12_dp   !! as check_rccsd_triples
   real(dp), parameter :: TOL_IJK_REF = 1.0e-16_dp      !! E(T) against the host reference, as check_rccsd_triples
   real(dp), parameter :: TOL_IJK_TILE = 1.0e-16_dp     !! E(T) for another tile or group, as check_rccsd_triples
   real(dp), parameter :: TOL_IJK_TRIPLE = 1.0e-17_dp   !! the energy of one triple, as check_rccsd_triples
   real(dp), parameter :: TOL_DEV_REL = 1.0e-13_dp      !! relative, for the random symmetric case

   logical :: computed = .false.
   logical :: comm_ready = .false.
   type(comm_t) :: run_comm
   logical :: ok_case(NCASE, NMOL)
   character(len=4800) :: msg_case(NCASE, NMOL)

contains

   subroutine collect_check_rccsd_triples_vtile(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("water: tile widths vs reference, pyscf and ijk per triple", w1), &
                  new_unittest("water: converged and t1 = 0 vs pyscf", w2), &
                  new_unittest("water: groups, i = j = k triples and the tile energies", w3), &
                  new_unittest("water: refusals", w4), &
                  new_unittest("h2o2: tile widths vs reference, pyscf and ijk per triple", h1), &
                  new_unittest("h2o2: converged and t1 = 0 vs pyscf", h2), &
                  new_unittest("h2o2: groups, i = j = k triples and the tile energies", h3), &
                  new_unittest("h2o2: refusals", h4), &
                  new_unittest("water: ijk store-fed route equals the resident one, t2 and (ov|ov) poisoned", w5), &
                  new_unittest("h2o2: ijk store-fed route equals the resident one, t2 and (ov|ov) poisoned", h5), &
                  new_unittest("random symmetric integrals, nv = 40", random_symmetric), &
                  new_unittest("tiles dealt to parts: the sum of the parts is the one-part E(T), bitwise", parts_deal), &
                  new_unittest("device memory cap between vtile and ijk", memory_cap), &
                  new_unittest("(vv|P) readers: row tiles and column blocks, private array and open store", vv_readers), &
                  new_unittest("streamed (vv|P) route equals the resident one: widths, P blocks, private array and store", &
                               streamed_route), &
                  new_unittest("streamed route: plan bytes are the scratch, bytes sent, refusals", streamed_plan) &
                  ]
   end subroutine collect_check_rccsd_triples_vtile

   subroutine w1(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 1)
   end subroutine w1
   subroutine w2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 2, 1)
   end subroutine w2
   subroutine w3(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 3, 1)
   end subroutine w3
   subroutine w4(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 4, 1)
   end subroutine w4
   subroutine h1(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 2)
   end subroutine h1
   subroutine h2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 2, 2)
   end subroutine h2
   subroutine h3(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 3, 2)
   end subroutine h3
   subroutine h4(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 4, 2)
   end subroutine h4

   subroutine w5(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 5, 1)
   end subroutine w5
   subroutine h5(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 5, 2)
   end subroutine h5

   subroutine run_case(error, ic, im)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: ic, im
      call ensure_computed()
      call check(error, ok_case(ic, im), trim(msg_case(ic, im)))
   end subroutine run_case

   subroutine ensure_computed()
      integer :: im, dev
      if (computed) return
      dev = trc_bind_device(0)
      ok_case = .false.
      msg_case = "not computed"
      do im = 1, NMOL
         call compute_molecule(im)
      end do
      computed = .true.
   end subroutine ensure_computed

   subroutine record(im, ic, passed, text)
      integer, intent(in) :: im, ic
      logical, intent(in) :: passed
      character(len=*), intent(in) :: text
      ok_case(ic, im) = passed
      msg_case(ic, im) = text
      print "(a,l1,a,a)", "  check_rccsd_triples_vtile ", passed, " ", text
   end subroutine record

   subroutine read_refs(ref_unit, e_t, e_fixed, e_fixed_no_t1)
      !! E_T, E_T_FIXED and E_T_FIXED_NO_T1 of the reference file: the reader is sequential, so the probes in front are read
      integer, intent(in) :: ref_unit
      real(dp), intent(out) :: e_t, e_fixed, e_fixed_no_t1

      character(len=10), parameter :: NAMES(22) = [character(len=10) :: "oooo", "ooov", "oovv", "ovov", "ovvv", "t1", "t2", &
                                                   "Foo", "Fvv", "Fov", "Loo", "Lvv", "Woooo", "Wvoov", "Wvovo", "ladder", &
                                                   "ladder_w", "dressing", "t1_new", "t2_new", "t1_conv", "t2_conv"]
      integer, parameter :: LENGTHS(22) = [4, 4, 4, 4, 4, 3, 4, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 3, 4, 3, 4]
      real(dp) :: probe(4), skipped
      integer :: i, nskip

      call ref_read_int(ref_unit, "NO", nskip)
      call ref_read_int(ref_unit, "NV", nskip)
      call ref_read_int(ref_unit, "NAUX", nskip)
      call ref_read_int(ref_unit, "NFROZEN", nskip)
      call ref_read_real(ref_unit, "E_SCF", skipped)
      call ref_read_real(ref_unit, "E_MP2", skipped)
      call ref_read_real(ref_unit, "E_FIXED", skipped)
      do i = 1, size(LENGTHS)
         call ref_read_vector(ref_unit, "P_"//trim(NAMES(i)), LENGTHS(i), probe)
      end do
      call ref_read_real(ref_unit, "E_CCSD_CORR", skipped)
      call ref_read_real(ref_unit, "E_T", e_t)
      call ref_read_real(ref_unit, "E_CCSD_T", skipped)
      call ref_read_real(ref_unit, "E_UPDATE1", skipped)
      call ref_read_real(ref_unit, "T1_DIAG", skipped)
      call ref_read_real(ref_unit, "E_T_FIXED", e_fixed)
      call ref_read_real(ref_unit, "E_T_FIXED_NO_T1", e_fixed_no_t1)
   end subroutine read_refs

   subroutine fixed_amplitudes(ints, dip, amps)
      !! t2(i,j,a,b) = (ia|jb) / (e_i + e_j - e_a - e_b); t1 from the dipole blocks (the other checks' fixed amplitudes)
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: dip(:, :, :)
      type(trc_rccsd_amps_t), intent(inout) :: amps

      integer :: i, j, a, b, no

      no = ints%no
      do b = 1, ints%nv
         do a = 1, ints%nv
            do j = 1, no
               do i = 1, no
                  amps%t2(i, j, a, b) = ints%ovov(i, a, j, b)/(ints%eps_o(i) + ints%eps_o(j) - ints%eps_v(a) - ints%eps_v(b))
               end do
            end do
         end do
      end do
      do a = 1, ints%nv
         do i = 1, no
            amps%t1(i, a) = (0.03_dp*dip(i, no + a, 1) + 0.02_dp*dip(i, no + a, 2) + 0.01_dp*dip(i, no + a, 3))/ &
                            (ints%eps_o(i) - ints%eps_v(a))
         end do
      end do
   end subroutine fixed_amplitudes

   subroutine compute_molecule(im)
      integer, intent(in) :: im

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_options_t) :: opts
      type(trc_rccsd_amps_t) :: fixed, no_t1
      integer, allocatable :: zint(:)
      real(dp), allocatable :: dip(:, :, :)
      real(dp) :: e_py_conv, e_py_fixed, e_py_no_t1
      integer :: nocc, nfz, nmo, no, nv, ref_unit
      logical :: supported

      nfz = MOL_NFROZEN(im)
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_triples_vtile: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      nmo = bas%nao_sph
      call run_scf(bas, nocc, res)
      call la%init(2)
      opts%nocc = nocc
      opts%nfrozen = nfz
      opts%conv_energy = 1.0e-12_dp
      opts%conv_amplitude = 1.0e-10_dp
      opts%max_iterations = 200
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      if (state%result%refused) error stop "check_rccsd_triples_vtile: the converged run was refused: "// &
         trim(state%result%message)
      no = state%result%no
      nv = state%result%nv
      allocate (dip(no + nv, no + nv, 4))
      call mo_dipoles(bas, pl, res%cmo(:, nfz + 1:nmo, 1), dip)
      call ref_require(trim(MOL_REF(im)), ref_unit)
      call read_refs(ref_unit, e_py_conv, e_py_fixed, e_py_no_t1)
      call ref_close(ref_unit)
      call fixed%init(no, nv)
      call fixed_amplitudes(state%ints, dip, fixed)
      call fixed%push()
      call no_t1%init(no, nv)
      no_t1%t2 = fixed%t2
      call no_t1%push()

      call width_case(im, state%ints, fixed, e_py_fixed)
      call converged_case(im, state, no_t1, e_py_conv, e_py_no_t1)
      call group_case(im, state%ints, fixed)
      call refusal_case(im, state%ints, fixed)
      call ijk_store_cases(im, state, fixed)
      call no_t1%release()
      call fixed%release()
      call state%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine compute_molecule

   subroutine ijk_store_cases(im, state, fixed)
      !! Case 5: the store-fed route against the resident one. The inputs it must not read are poisoned: the amplitudes given
      !! to it have a NaN t2 and `ints%ovov` is NaN (and put on the device) while it runs; no tvb or tvb2 is allocated. A
      !! stray read of t2 or of (ov|ov) turns E(T) into NaN.
      integer, intent(in) :: im
      type(trc_rccsd_state_t), intent(inout) :: state
      type(trc_rccsd_amps_t), intent(in) :: fixed

      integer, parameter :: NSTAGE = 3, NSLOT = 2
      type(trc_rccsd_triples_dev_options_t) :: dres, dfed
      type(trc_rccsd_triples_ijk_scratch_t) :: ts
      type(trc_rccsd_triples_options_t) :: topts
      type(trc_rccsd_t2store_t) :: store
      type(trc_rccsd_amps_t) :: poisoned
      type(trc_linalg_t) :: la
      type(error_t) :: status
      type(comm_t) :: comm
      real(dp), allocatable :: ovov_keep(:, :, :, :), e_res(:), e_fed(:)
      real(dp) :: e_one_res, e_one_fed, worst_e, worst_t, e_fin, e_fin_res
      integer(int64) :: slice, unit, plan, nonbit
      integer :: id, isl, ist, no, nv, nblocks_seen
      logical :: ok, bitwise, fine, filled, allocs, plan_ok
      character(len=:), allocatable :: text, reason_text
      character(len=300) :: reason

      no = state%ints%no
      nv = state%ints%nv
      comm = ensure_comm()
      slice = 8_int64*nv*nv*(nv + no)
      unit = 48_int64*(int(nv, int64)*nv + int(nv + no, int64)*nv)
      call rccsd_t2store_open(store, comm, no, nv, reason)
      ok = len_trim(reason) == 0
      call rccsd_t2store_fill_from_whole(store, fixed%t2, filled)
      ok = ok .and. filled
      call poisoned%init(no, nv)
      poisoned%t1 = fixed%t1
      poisoned%t2 = ieee_nan()
      call poisoned%push()
      allocate (ovov_keep(no, nv, no, nv))
      ovov_keep = state%ints%ovov
      state%ints%ovov = ieee_nan()
      !$acc update device(state%ints%ovov)
      call la%init(1)
      text = trim(MOL_LABEL(im))//": ijk store-fed, t2 and (ov|ov) poisoned:"
      worst_e = 0.0_dp
      worst_t = 0.0_dp
      bitwise = .true.
      allocs = .true.
      plan_ok = .true.
      nonbit = 0
      do id = 1, 2
         dres%diagonal_triples = id == 2
         dfed = dres
         dfed%store_fed = .true.
         do isl = 1, NSLOT
            dres%slice_bytes = merge(4_int64, 2_int64*no, isl == 1)*slice
            dfed%slice_bytes = dres%slice_bytes
            ! the resident reference needs the good ovov: restore it for that run only
            state%ints%ovov = ovov_keep
            !$acc update device(state%ints%ovov)
            call ts%init(state%ints, dres)
            if (ts%status%has_error()) error stop "check_rccsd_triples: "//ts%status%get_message()
            call rccsd_triples_ijk_run_scratch(state%ints, fixed, ts, la, e_one_res, status, e_res)
            if (status%has_error()) error stop "check_rccsd_triples: "//status%get_message()
            call ts%release()
            state%ints%ovov = ieee_nan()
            !$acc update device(state%ints%ovov)
            do ist = 1, NSTAGE
               dfed%stage_bytes = merge(1_int64, merge(4_int64*unit, 0_int64, ist == 2), ist == 1)
               call ts%init(state%ints, dfed)
               if (ts%status%has_error()) error stop "check_rccsd_triples: "//ts%status%get_message()
               allocs = allocs .and. .not. allocated(ts%tvb) .and. .not. allocated(ts%tvb2) .and. ts%fed
               plan = rccsd_triples_ijk_plan_bytes(no, nv, state%ints%naux, ts%ncap, ts%nslot, ts%nstage)
               plan_ok = plan_ok .and. ts%bytes <= plan .and. ts%bytes > 0
               call rccsd_triples_ijk_run_scratch(state%ints, poisoned, ts, la, e_one_fed, status, e_fed, store)
               if (status%has_error()) error stop "check_rccsd_triples: "//status%get_message()
               nblocks_seen = ts%nstage
               allocs = allocs .and. ts%store_bytes > 0 .and. .not. ts%store_failed
               call ts%release()
               worst_e = max(worst_e, abs(e_one_fed - e_one_res))
               worst_t = max(worst_t, maxval(abs(e_fed - e_res)))
               bitwise = bitwise .and. e_one_fed == e_one_res .and. all(e_fed == e_res)
               if (.not. (abs(e_one_fed) < huge(1.0_dp))) allocs = .false.
            end do
         end do
      end do
      ! `rccsd_triples_finish` with the route, over this one rank, against the same finish with the resident arrays
      state%ints%ovov = ovov_keep
      !$acc update device(state%ints%ovov)
      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      topts%comm = comm
      topts%has_comm = .true.
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, topts)
      if (status%has_error()) error stop "check_rccsd_triples: "//status%get_message()
      e_fin_res = state%result%e_t
      topts%device%store_fed = .true.
      topts%device%stage_bytes = 4_int64*unit
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, topts)
      if (status%has_error()) error stop "check_rccsd_triples: "//status%get_message()
      e_fin = state%result%e_t
      fine = abs(e_fin - e_fin_res) < TOL_IJK_TILE .and. state%result%t2_store_bytes == 8_int64*no*no*nv*nv
      call la%release()
      call poisoned%release()
      call rccsd_t2store_close(store)
      ok = ok .and. allocs .and. plan_ok .and. worst_e < TOL_IJK_TILE .and. worst_t < TOL_IJK_TRIPLE .and. fine
      call record(im, 5, ok, text//" slices 4 and "//to_string(2*no)//", staged blocks of 1, 2 and the default ("// &
                  to_string(nblocks_seen)//" orbitals), diagonal off and on: |E(T) - resident| "// &
                  to_string(worst_e, "es9.2")//", worst triple "//to_string(worst_t, "es9.2")//", bitwise "// &
                  merge("yes", "no ", bitwise)//"; no tvb, tvb2 and bytes within the plan: "// &
                  merge("yes", "no ", allocs .and. plan_ok)//"; finish with the route |difference| "// &
                  to_string(abs(e_fin - e_fin_res), "es9.2"))
   end subroutine ijk_store_cases

   subroutine width_case(im, ints, fixed, e_py)
      !! Case 1
      integer, intent(in) :: im
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: fixed
      real(dp), intent(in) :: e_py

      type(trc_rccsd_triples_dev_options_t) :: o
      type(error_t) :: status
      real(dp), allocatable :: t_ijk(:), t_v(:)
      real(dp) :: e_ref, e_ijk, e_v, worst_ref, worst_py, worst_ijk, worst_trip
      type(trc_rccsd_triples_vtile_stats_t) :: stats
      integer :: widths(NWIDTH), k, nv
      logical :: passed

      nv = ints%nv
      call rccsd_triples_reference(ints, fixed, e_ref, status)
      call rccsd_triples_ijk_run(ints, fixed, e_ijk, status, triple_energies=t_ijk)
      if (status%has_error()) error stop "check_rccsd_triples_vtile: ijk: "//status%get_message()
      widths = [1, 2, 5, nv - 1, nv, 0]
      worst_ref = 0.0_dp
      worst_py = 0.0_dp
      worst_ijk = 0.0_dp
      worst_trip = 0.0_dp
      do k = 1, NWIDTH
         o%virtual_tile = widths(k)
         call rccsd_triples_vtile_run(ints, fixed, e_v, status, o, triple_energies=t_v, stats=stats)
         if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
         worst_ref = max(worst_ref, abs(e_v - e_ref))
         worst_py = max(worst_py, abs(e_v - e_py))
         worst_ijk = max(worst_ijk, abs(e_v - e_ijk))
         worst_trip = max(worst_trip, maxval(abs(t_v - t_ijk)))
      end do
      passed = worst_ref < TOL_IJK_REF .and. worst_py < TOL_PYSCF_FIXED .and. worst_ijk < TOL_IJK_TILE .and. &
               worst_trip < TOL_IJK_TRIPLE .and. e_ijk < 0.0_dp
      call record(im, 1, passed, trim(MOL_LABEL(im))//": vtile E(T) "//to_string(e_v, "f20.14")//" (ijk "// &
                  to_string(e_ijk, "f20.14")//"), widths 1, 2, 5, "//to_string(nv - 1)//", "//to_string(nv)// &
                  ", default: largest |reference| "//to_string(worst_ref, "es9.2")//", |pyscf| "// &
                  to_string(worst_py, "es9.2")//", |ijk| "//to_string(worst_ijk, "es9.2")//", per triple |ijk| "// &
                  to_string(worst_trip, "es9.2"))
   end subroutine width_case

   subroutine converged_case(im, state, no_t1, e_py_conv, e_py_no_t1)
      !! Case 2
      integer, intent(in) :: im
      type(trc_rccsd_state_t), intent(in) :: state
      type(trc_rccsd_amps_t), intent(in) :: no_t1
      real(dp), intent(in) :: e_py_conv, e_py_no_t1

      type(trc_rccsd_triples_dev_options_t) :: o
      type(error_t) :: status
      real(dp) :: e_conv, e_ref_conv, e_no, e_ref_no

      o%virtual_tile = 3
      call rccsd_triples_vtile_run(state%ints, state%amps, e_conv, status, o)
      if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
      call rccsd_triples_reference(state%ints, state%amps, e_ref_conv, status)
      call rccsd_triples_vtile_run(state%ints, no_t1, e_no, status, o)
      if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
      call rccsd_triples_reference(state%ints, no_t1, e_ref_no, status)
      call record(im, 2, abs(e_conv - e_ref_conv) < TOL_IJK_REF .and. abs(e_conv - e_py_conv) < TOL_PYSCF_CONV .and. &
                  abs(e_no - e_ref_no) < TOL_IJK_REF .and. abs(e_no - e_py_no_t1) < TOL_PYSCF_FIXED .and. &
                  abs(e_conv - e_no) > 1.0e-6_dp, &
                  trim(MOL_LABEL(im))//": converged "//to_string(e_conv, "f20.14")//": |reference| "// &
                  to_string(abs(e_conv - e_ref_conv), "es9.2")//", |pyscf| "//to_string(abs(e_conv - e_py_conv), "es9.2")// &
                  "; t1 = 0 "//to_string(e_no, "f20.14")//": |reference| "//to_string(abs(e_no - e_ref_no), "es9.2")// &
                  ", |pyscf| "//to_string(abs(e_no - e_py_no_t1), "es9.2"))
   end subroutine converged_case

   subroutine group_case(im, ints, fixed)
      !! Case 3
      integer, intent(in) :: im
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: fixed

      type(trc_rccsd_triples_dev_options_t) :: o
      type(error_t) :: status
      real(dp), allocatable :: t_ref(:), t_v(:), t_diag(:), tiles1(:, :), tiles2(:, :), tiles_g(:, :)
      real(dp) :: e_ref, e_v, e_diag, worst_group, worst_trip, diag, worst_tile, second
      integer(int64) :: n
      integer(int64), parameter :: groups(3) = [1_int64, 2_int64, 1000_int64]
      integer :: i, j, k, s, nt, t
      logical :: passed

      o%virtual_tile = 2
      call rccsd_triples_vtile_run(ints, fixed, e_ref, status, o, triple_energies=t_ref, tile_energies=tiles2)
      if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
      worst_group = 0.0_dp
      worst_trip = 0.0_dp
      do s = 1, 3
         o%tile_triples = groups(s)
         call rccsd_triples_vtile_run(ints, fixed, e_v, status, o, triple_energies=t_v, tile_energies=tiles_g)
         if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
         worst_group = max(worst_group, abs(e_v - e_ref))
         worst_trip = max(worst_trip, maxval(abs(t_v - t_ref)))
      end do
      o%tile_triples = 0
      ! the i = j = k triples on request: round-off zeros, E(T) unchanged
      o%diagonal_triples = .true.
      call rccsd_triples_vtile_run(ints, fixed, e_diag, status, o, triple_energies=t_diag)
      if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
      diag = 0.0_dp
      n = 0
      do i = 1, ints%no
         do j = 1, i
            do k = 1, j
               n = n + 1
               if (i == k) diag = max(diag, abs(t_diag(n)))
            end do
         end do
      end do
      ! tiles of width 1 against tiles of width 2: tile t of the second holds c = 2t-1 and 2t
      o%diagonal_triples = .false.
      o%virtual_tile = 1
      call rccsd_triples_vtile_run(ints, fixed, e_v, status, o, tile_energies=tiles1)
      if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
      worst_tile = 0.0_dp
      nt = size(tiles2, 2)
      do t = 1, nt
         do n = 1, size(tiles2, 1)
            second = 0.0_dp
            if (2*t <= size(tiles1, 2)) second = tiles1(n, 2*t)
            worst_tile = max(worst_tile, abs(tiles2(n, t) - tiles1(n, 2*t - 1) - second))
         end do
      end do
      passed = worst_group < TOL_IJK_TILE .and. worst_trip < TOL_IJK_TRIPLE .and. diag < 1.0e-17_dp .and. &
               abs(e_diag - e_ref) < TOL_IJK_TILE .and. worst_tile < TOL_IJK_TRIPLE .and. nt == (ints%nv + 1)/2
      call record(im, 3, passed, trim(MOL_LABEL(im))//": width 2, groups of 1, 2 and all: largest |E(T)| "// &
                  to_string(worst_group, "es9.2")//", per triple "//to_string(worst_trip, "es9.2")// &
                  "; i = j = k triples "//to_string(diag, "es9.2")//" (E(T) with them "//to_string(abs(e_diag - e_ref), "es9.2")// &
                  "); tiles of 2 against the tiles of 1 "//to_string(worst_tile, "es9.2"))
   end subroutine group_case

   function refused_with(status, texts) result(ok)
      !! The status is an error and its message holds every text
      type(error_t), intent(in) :: status
      character(len=*), intent(in) :: texts(:)
      logical :: ok
      integer :: k

      ok = status%has_error()
      if (.not. ok) return
      do k = 1, size(texts)
         ok = ok .and. index(status%get_message(), trim(texts(k))) > 0
      end do
   end function refused_with

   subroutine refusal_case(im, ints, fixed)
      !! Case 4
      integer, intent(in) :: im
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: fixed

      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_rccsd_triples_vtile_scratch_t) :: ts
      type(trc_rccsd_amps_t) :: other, bad
      type(trc_linalg_t) :: la
      type(error_t) :: status
      real(dp) :: e_t
      logical :: r_neg, r_slice, r_parts, r_budget, r_size, r_nan, r_empty, r_ok, r_stale
      integer(int64) :: need

      o%virtual_tile = -1
      call rccsd_triples_vtile_run(ints, fixed, e_t, status, o)
      r_neg = refused_with(status, [character(len=40) :: "negative"]) .and. e_t == 0.0_dp
      o = trc_rccsd_triples_dev_options_t()
      o%slice_bytes = 1000
      call rccsd_triples_vtile_run(ints, fixed, e_t, status, o)
      r_slice = refused_with(status, [character(len=40) :: "slice_bytes"])
      o = trc_rccsd_triples_dev_options_t()
      o%parts = 2
      o%part = 2
      call rccsd_triples_vtile_run(ints, fixed, e_t, status, o)
      r_parts = refused_with(status, [character(len=40) :: "need parts >= 1"])
      o = trc_rccsd_triples_dev_options_t()
      o%virtual_tile = 1
      need = rccsd_triples_vtile_plan_bytes(ints%no, ints%nv, ints%naux, 1, 1_int64)
      o%tile_triples = 1
      o%budget_bytes = need - 1
      call rccsd_triples_vtile_run(ints, fixed, e_t, status, o)
      r_budget = refused_with(status, [character(len=40) :: "does not hold the plan", "Y "//to_string(8_int64*ints%no*ints%no* &
                                                                                      ints%nv*ints%naux)])
      o%budget_bytes = need
      call rccsd_triples_vtile_run(ints, fixed, e_t, status, o)
      r_ok = .not. status%has_error() .and. e_t < 0.0_dp
      ! the scratch against amplitudes of another size, a NaN amplitude and a stale stamp
      o = trc_rccsd_triples_dev_options_t()
      o%virtual_tile = 2
      call la%init(1)
      call ts%init(ints, o)
      call other%init(ints%no, ints%nv + 1)
      call other%push()
      call rccsd_triples_vtile_run_scratch(ints, other, ts, la, e_t, status)
      r_size = refused_with(status, [character(len=40) :: "another size"]) .and. e_t == 0.0_dp
      call other%release()
      call bad%init(ints%no, ints%nv)
      bad%t1 = fixed%t1
      bad%t2 = fixed%t2
      bad%t2(1, 1, 1, 1) = ieee_nan()
      call bad%push()
      call rccsd_triples_vtile_run_scratch(ints, bad, ts, la, e_t, status)
      r_nan = refused_with(status, [character(len=40) :: "NaN or infinite"]) .and. e_t == 0.0_dp
      call bad%release()
      ts%stamp = ts%stamp + 1
      call rccsd_triples_vtile_run_scratch(ints, fixed, ts, la, e_t, status)
      r_stale = refused_with(status, [character(len=40) :: "stale stamp"])
      ts%stamp = ts%stamp - 1
      call ts%release()
      call rccsd_triples_vtile_run_scratch(ints, fixed, ts, la, e_t, status)
      r_empty = refused_with(status, [character(len=40) :: "not initialised"])
      call la%release()
      call record(im, 4, r_neg .and. r_slice .and. r_parts .and. r_budget .and. r_ok .and. r_size .and. r_nan .and. &
                  r_stale .and. r_empty, trim(MOL_LABEL(im))//": refusals: negative tile "//yn(r_neg)// &
                  ", slice_bytes "//yn(r_slice)//", part outside the parts "//yn(r_parts)//", budget below the plan "// &
                  yn(r_budget)//" (and at the plan it runs "//yn(r_ok)//"), other size "//yn(r_size)// &
                  ", NaN "//yn(r_nan)//", stale "//yn(r_stale)//", empty scratch "//yn(r_empty))
   end subroutine refusal_case

   pure function yn(flag) result(text)
      logical, intent(in) :: flag
      character(len=1) :: text
      text = merge("T", "F", flag)
   end function yn

   function ieee_nan() result(x)
      !! A quiet NaN without a compile-time constant folding it away
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      real(dp) :: x
      x = ieee_value(1.0_dp, ieee_quiet_nan)
   end function ieee_nan

   function lcg(seed) result(x)
      !! A deterministic number in (-1, 1)
      integer(int64), intent(inout) :: seed
      real(dp) :: x
      seed = mod(seed*1103515245_int64 + 12345_int64, 2147483648_int64)
      x = 2.0_dp*real(seed, dp)/2147483648.0_dp - 1.0_dp
   end function lcg

   function ensure_comm() result(comm)
      !! pic-mpi's world of this one process (the serial backend, or MPI started here)
      type(comm_t) :: comm

      if (.not. comm_ready) then
         call pic_mpi_init()
         run_comm = comm_world()
         comm_ready = .true.
      end if
      comm = run_comm
   end function ensure_comm

   subroutine close_comm()
      !! Ends what `ensure_comm` started
      if (comm_ready) call pic_mpi_finalize()
      comm_ready = .false.
   end subroutine close_comm

   subroutine vv_readers(error)
      !! The readers the streamed (T) sends from, against the index formula: a row tile (`rccsd_vvtile_gather`, rows row0.. of
      !! every column) and a column block (`rccsd_vvtile_pblock`, all rows of columns p0..p1), from a plain array and from an
      !! open store, for blocks of 1, 4 and all of the columns and a short last block
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NV = 6, NAUX = 11
      type(trc_rccsd_vvstore_t) :: store
      real(dp) :: src(NV*NV, NAUX), blk(NV*NV, NAUX), tile(NV*3, NAUX)
      integer :: a, p, q, w, p0, p1, nblk, widths(3), row0
      logical :: ok_plain, ok_store, ok_cols
      real(dp) :: expect

      do p = 1, NAUX
         do a = 1, NV*NV
            src(a, p) = real(a, dp) + 100.0_dp*real(p, dp)
         end do
      end do
      call rccsd_vvstore_open(store, ensure_comm(), NV, NAUX)
      call rccsd_vvstore_scatter(store, NV, 1, 1, NAUX, src)
      call rccsd_vvstore_sync(store)
      widths = [1, 4, NAUX]
      ok_plain = .true.
      ok_store = .true.
      do w = 1, 3
         nblk = 0
         do p0 = 1, NAUX, widths(w)
            p1 = min(p0 + widths(w) - 1, NAUX)
            nblk = nblk + 1
            blk = -1.0_dp
            call rccsd_vvtile_pblock(NV, NAUX, p0, p1, src, blk)
            do q = 1, p1 - p0 + 1
               ok_plain = ok_plain .and. all(blk(:, q) == src(:, p0 + q - 1))
            end do
            blk = -1.0_dp
            call rccsd_vvstore_pblock(store, p0, p1, blk)
            do q = 1, p1 - p0 + 1
               ok_store = ok_store .and. all(blk(:, q) == src(:, p0 + q - 1))
            end do
            ! the columns after the block are not touched
            ok_plain = ok_plain .and. all(blk(:, p1 - p0 + 2:) == -1.0_dp)
         end do
         ok_plain = ok_plain .and. nblk == (NAUX + widths(w) - 1)/widths(w)
      end do
      ok_cols = rccsd_vvtile_pblock_cols(NV, NAUX, 0) == NAUX .and. rccsd_vvtile_pblock_cols(NV, NAUX, 4) == 4 .and. &
                rccsd_vvtile_pblock_cols(NV, NAUX, 99) == NAUX .and. rccsd_vvtile_pblock_cols(1000, 2000, 0) == 134 .and. &
                rccsd_vvtile_pblock_cols(5000, 100, 0) == 5
      ! row tiles: tile(a + NV (r-1), P) = src(a + NV (row0+r-2), P)
      do row0 = 1, NV - 2
         tile = -1.0_dp
         call rccsd_vvtile_gather(NV, 3, row0, NAUX, src, tile)
         do p = 1, NAUX
            do q = 1, 3
               do a = 1, NV
                  expect = src(a + NV*(row0 + q - 2), p)
                  ok_plain = ok_plain .and. tile(a + NV*(q - 1), p) == expect
               end do
            end do
         end do
         tile = -1.0_dp
         call rccsd_vvstore_gather(store, 3, row0, tile)
         do p = 1, NAUX
            do q = 1, 3
               do a = 1, NV
                  ok_store = ok_store .and. tile(a + NV*(q - 1), p) == src(a + NV*(row0 + q - 2), p)
               end do
            end do
         end do
      end do
      call check(error, ok_plain .and. ok_store .and. ok_cols, "(vv|P) readers: plain array "//yn(ok_plain)// &
                 ", open store "//yn(ok_store)//", block width rule "//yn(ok_cols))
      call rccsd_vvstore_close(store)
   end subroutine vv_readers

   subroutine unmap_to_host(ints)
      !! The state a run leaves after slab-form iterations: the private b_vv stays on the host and is off the device
      type(trc_rccsd_ints_t), intent(inout) :: ints

      !$acc exit data delete(ints%b_vv)
      ints%vv_mapped = .false.
      ints%vv_why = "test: taken off the device"
   end subroutine unmap_to_host

   subroutine move_to_store(ints)
      !! The state a run leaves with the node's window open: (vv|P) only in the store, no private array, off the device
      type(trc_rccsd_ints_t), intent(inout) :: ints

      call unmap_to_host(ints)
      call rccsd_vvstore_open(ints%vv_store, ensure_comm(), ints%nv, ints%naux)
      call rccsd_vvstore_scatter(ints%vv_store, ints%nv, 1, 1, ints%naux, ints%b_vv)
      call rccsd_vvstore_sync(ints%vv_store)
      deallocate (ints%b_vv)
   end subroutine move_to_store

   subroutine streamed_route(error)
      !! o = 3, nv = 24, naux = 27: E(T) of the streamed route against the resident route at widths 1, 2, 7, nv - 1 and nv, with
      !! the P block of the Y send forced to 1, 7 (a short last block: 27 = 3 x 7 + 6) and naux columns, with the host source
      !! the private array (off the device) and the open store; and the forced stream with the array still mapped. On the host
      !! build `update device` does nothing, so what the GEMMs read is the staging arrays: a wrong gather changes E(T)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NVV = 24
      integer, parameter :: WIDTHS(5) = [1, 2, 7, NVV - 1, NVV]
      integer, parameter :: BLOCKS(3) = [1, 7, NVV + 3]
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_rccsd_triples_vtile_stats_t) :: stats
      type(error_t) :: status
      real(dp) :: e_res(5), e_str, worst_priv, worst_store, worst_forced, e_ref
      integer(int64) :: seed
      integer :: iw, ib
      logical :: routes, mapped_kept

      seed = 97531246_int64
      call random_problem(3, NVV, seed, ints, amps)
      call rccsd_triples_reference(ints, amps, e_ref, status)
      routes = .true.
      do iw = 1, 5
         o = trc_rccsd_triples_dev_options_t()
         o%virtual_tile = WIDTHS(iw)
         routes = routes .and. .not. rccsd_triples_vtile_streamed(ints, o)
         call rccsd_triples_vtile_run(ints, amps, e_res(iw), status, o)
         if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
      end do
      ! the forced stream with b_vv mapped: the same numbers, the mapped array stays mapped
      worst_forced = 0.0_dp
      do iw = 1, 5
         o = trc_rccsd_triples_dev_options_t()
         o%virtual_tile = WIDTHS(iw)
         o%vv_stream = 1
         o%vv_pblock = 7
         routes = routes .and. rccsd_triples_vtile_streamed(ints, o)
         call rccsd_triples_vtile_run(ints, amps, e_str, status, o)
         if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
         worst_forced = max(worst_forced, abs(e_str - e_res(iw)))
      end do
      mapped_kept = ints%vv_mapped .and. allocated(ints%b_vv)
      ! the private host array, off the device: streamed whatever the option says unless it forces the resident route
      call unmap_to_host(ints)
      worst_priv = 0.0_dp
      do iw = 1, 5
         do ib = 1, 3
            o = trc_rccsd_triples_dev_options_t()
            o%virtual_tile = WIDTHS(iw)
            o%vv_pblock = BLOCKS(ib)
            routes = routes .and. rccsd_triples_vtile_streamed(ints, o)
            call rccsd_triples_vtile_run(ints, amps, e_str, status, o)
            if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
            worst_priv = max(worst_priv, abs(e_str - e_res(iw)))
         end do
      end do
      call move_to_store(ints)
      worst_store = 0.0_dp
      do iw = 1, 5
         do ib = 1, 3
            o = trc_rccsd_triples_dev_options_t()
            o%virtual_tile = WIDTHS(iw)
            o%vv_pblock = BLOCKS(ib)
            routes = routes .and. rccsd_triples_vtile_streamed(ints, o)
            call rccsd_triples_vtile_run(ints, amps, e_str, status, o, stats)
            if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
            worst_store = max(worst_store, abs(e_str - e_res(iw)))
         end do
      end do
      routes = routes .and. .not. allocated(ints%b_vv) .and. ints%vv_store%is_open()
      call amps%release()
      call ints%release()
      ! Relative TOL_DEV_REL, the random cases' tolerance: the streamed GEMMs have other shapes (a block of P columns, a chunk of
      ! rows) than the one-GEMM form and the BLAS picks another kernel or K accumulation when M or N changes, so the
      ! elements of Y and of the slices differ by 1-2 ulp (measured on a standalone dgemm; the differences vanish with
      ! OMP_NUM_THREADS=1 and MKL_CBWR=COMPATIBLE). The gathers themselves are checked bitwise in `vv_readers`.
      call check(error, routes .and. mapped_kept .and. worst_priv <= TOL_DEV_REL*abs(e_ref) .and. worst_store <= TOL_DEV_REL*abs(e_ref) .and. &
                 worst_forced <= TOL_DEV_REL*abs(e_ref) .and. abs(e_ref) > 1.0e-6_dp .and. abs(e_res(1) - e_ref) < TOL_DEV_REL*abs(e_ref), &
                 "streamed vs resident E(T): private array "//to_string(worst_priv, "es9.2")//", open store "// &
                 to_string(worst_store, "es9.2")//", forced with the array mapped "//to_string(worst_forced, "es9.2")// &
                 " (mapped array kept "//yn(mapped_kept)//", routes as expected "//yn(routes)//"), resident "// &
                 to_string(e_res(1), "f20.14")//" reference "//to_string(e_ref, "f20.14"))
   end subroutine streamed_route

   function scratch_bytes(ts) result(bytes)
      !! The bytes of every array of the scratch that is on the device
      type(trc_rccsd_triples_vtile_scratch_t), intent(in) :: ts
      integer(int64) :: bytes

      bytes = 8_int64*(size(ts%tvb, kind=int64) + size(ts%bo, kind=int64) + size(ts%ya, kind=int64) + &
                       size(ts%sl, kind=int64) + size(ts%stg, kind=int64) + size(ts%q, kind=int64) + &
                       size(ts%part, kind=int64) + size(ts%vm, kind=int64) + size(ts%vt, kind=int64) + &
                       size(ts%col, kind=int64) + size(ts%etrip, kind=int64)) + &
              4_int64*(size(ts%trip, kind=int64) + size(ts%amap, kind=int64))
      if (allocated(ts%ysrc)) bytes = bytes + 8_int64*size(ts%ysrc, kind=int64)
      if (allocated(ts%rsrc)) bytes = bytes + 8_int64*size(ts%rsrc, kind=int64)
   end function scratch_bytes

   subroutine streamed_plan(error)
      !! The planner for the streamed route: plan bytes equal the bytes the scratch allocates (so they are an upper bound),
      !! the staging adds exactly 8 nv^2 pb + 8 nv m naux over the resident plan, a budget that holds the resident plan and not
      !! the staging refuses the streamed route and not the resident one, the bytes sent in a run are (vv|P) once per tile plus the
      !! rows of C, and the route that cannot be taken is refused: resident with (vv|P) off the device, any route
      !! with no (vv|P) at all
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NVV = 24
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_vtile_scratch_t) :: tr, ts
      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_linalg_t) :: la
      type(error_t) :: status
      integer(int64) :: seed, plan_r, plan_s, expect_sent, want_extra
      integer :: m, pb, it, c0, c1, mm
      real(dp) :: e_t
      logical :: equal_r, equal_s, extra_ok, budget_ok, sent_ok, refused_ok, nonevv_ok, exact_ok

      seed = 11223344_int64
      call random_problem(3, NVV, seed, ints, amps)
      call la%init(1)
      m = 5
      pb = 7
      ! resident
      o%virtual_tile = m
      call tr%init(ints, o)
      plan_r = rccsd_triples_vtile_plan_bytes(ints%no, ints%nv, ints%naux, m, tr%ncap)
      equal_r = .not. tr%status%has_error() .and. tr%bytes == plan_r .and. scratch_bytes(tr) <= plan_r .and. &
                scratch_bytes(tr) == tr%bytes .and. .not. tr%streamed
      ! streamed
      o%vv_stream = 1
      o%vv_pblock = pb
      call ts%init(ints, o)
      plan_s = rccsd_triples_vtile_plan_bytes(ints%no, ints%nv, ints%naux, m, ts%ncap, pb)
      want_extra = 8_int64*(int(NVV, int64)*NVV*pb + int(NVV, int64)*m*ints%naux)
      equal_s = .not. ts%status%has_error() .and. ts%streamed .and. ts%bytes == plan_s .and. scratch_bytes(ts) <= plan_s .and. &
                scratch_bytes(ts) == ts%bytes .and. size(ts%ysrc, 2) == pb .and. size(ts%rsrc, kind=int64) == &
                int(NVV, int64)*m*ints%naux
      extra_ok = plan_s - plan_r == want_extra .and. want_extra > 0
      ! bytes sent: per tile all of (vv|P) in P blocks (Y and layout 2 read the same blocks) and the rows of C for layout 1
      call rccsd_triples_vtile_run_scratch(ints, amps, ts, la, e_t, status)
      expect_sent = 0
      do it = 1, ts%ntiles
         c0 = (it - 1)*m + 1
         c1 = min(c0 + m - 1, NVV)
         mm = c1 - c0 + 1
         expect_sent = expect_sent + 8_int64*ints%naux*(int(NVV, int64)*NVV + int(NVV, int64)*mm)
      end do
      sent_ok = .not. status%has_error() .and. ts%bytes_sent == expect_sent .and. ts%seconds_send >= 0.0_dp
      call ts%release()
      call tr%release()
      ! a budget between the resident and the streamed plan
      o = trc_rccsd_triples_dev_options_t()
      o%virtual_tile = m
      o%tile_triples = 1
      plan_r = rccsd_triples_vtile_plan_bytes(ints%no, ints%nv, ints%naux, m, 1_int64)
      o%budget_bytes = plan_r + 1
      call tr%init(ints, o)
      budget_ok = .not. tr%status%has_error()
      call tr%release()
      o%vv_stream = 1
      o%vv_pblock = pb
      call ts%init(ints, o)
      budget_ok = budget_ok .and. ts%status%has_error()
      if (budget_ok) budget_ok = index(ts%status%get_message(), "streamed") > 0
      call ts%release()
      ! refusals of the route
      o = trc_rccsd_triples_dev_options_t()
      call unmap_to_host(ints)
      o%vv_stream = -1
      call tr%init(ints, o)
      refused_ok = tr%status%has_error()
      if (refused_ok) refused_ok = index(tr%status%get_message(), "not on the device") > 0
      call tr%release()
      o%vv_stream = 0
      call ts%init(ints, o)
      exact_ok = .not. ts%status%has_error() .and. ts%streamed
      call ts%release()
      deallocate (ints%b_vv)
      call tr%init(ints, o)
      nonevv_ok = tr%status%has_error()
      call tr%release()
      call amps%release()
      call ints%release()
      call la%release()
      call check(error, equal_r .and. equal_s .and. extra_ok .and. sent_ok .and. budget_ok .and. refused_ok .and. exact_ok .and. &
                 nonevv_ok, "plan bytes equal the scratch, resident "//yn(equal_r)//", streamed "//yn(equal_s)// &
                 " (staging adds "//to_string(plan_s - plan_r)//" bytes: "//yn(extra_ok)//"), bytes sent "//to_string(expect_sent)// &
                 " "//yn(sent_ok)//", a budget that holds the resident plan refuses the streamed "//yn(budget_ok)// &
                 ", resident refused off the device "//yn(refused_ok)//", unmapped streams "//yn(exact_ok)// &
                 ", no (vv|P) refused "//yn(nonevv_ok))
   end subroutine streamed_plan

   subroutine random_problem(no, nv, seed, ints, amps)
      !! Random blocks with the permutation symmetry of real integrals ((ij|ka) = (ji|ka), (ia|jb) = (jb|ia), b_vv(bc,P) =
      !! b_vv(cb,P), t2(i,j,a,b) = t2(j,i,b,a)), canonical-order orbital energies, naux = nv + 3 (as check_rccsd_triples)
      integer, intent(in) :: no, nv
      integer(int64), intent(inout) :: seed
      type(trc_rccsd_ints_t), intent(out) :: ints
      type(trc_rccsd_amps_t), intent(out) :: amps

      integer :: i, j, k, a, b, c, p

      ints%no = no
      ints%nv = nv
      ints%naux = nv + 3
      ints%stamp = 1
      allocate (ints%ooov(no, no, no, nv), ints%ovov(no, nv, no, nv))
      allocate (ints%b_ov(no*nv, ints%naux), ints%b_vv(nv*nv, ints%naux))
      allocate (ints%eps_o(no), ints%eps_v(nv))
      do i = 1, no
         ints%eps_o(i) = -2.0_dp + 1.4_dp*real(i - 1, dp)/real(max(no, 2) - 1, dp) + 0.05_dp*lcg(seed)
      end do
      do a = 1, nv
         ints%eps_v(a) = 0.3_dp + 2.0_dp*real(a - 1, dp)/real(max(nv, 2) - 1, dp) + 0.05_dp*lcg(seed)
      end do
      do a = 1, nv
         do k = 1, no
            do j = 1, no
               do i = 1, no
                  ints%ooov(i, j, k, a) = 0.1_dp*lcg(seed)
               end do
            end do
         end do
      end do
      do b = 1, nv
         do j = 1, no
            do a = 1, nv
               do i = 1, no
                  ints%ovov(i, a, j, b) = 0.1_dp*lcg(seed)
               end do
            end do
         end do
      end do
      do p = 1, ints%naux
         do i = 1, no*nv
            ints%b_ov(i, p) = 0.1_dp*lcg(seed)
         end do
         do i = 1, nv*nv
            ints%b_vv(i, p) = lcg(seed)/sqrt(real(ints%naux, dp))
         end do
      end do
      do a = 1, nv
         do k = 1, no
            do j = 1, no
               do i = 1, j
                  ints%ooov(j, i, k, a) = ints%ooov(i, j, k, a)
               end do
            end do
         end do
      end do
      do b = 1, nv
         do j = 1, no
            do a = 1, nv
               do i = 1, no
                  if (j < i .or. (j == i .and. b < a)) ints%ovov(i, a, j, b) = ints%ovov(j, b, i, a)
               end do
            end do
         end do
      end do
      do p = 1, ints%naux
         do c = 1, nv
            do b = 1, c
               ints%b_vv(c + nv*(b - 1), p) = ints%b_vv(b + nv*(c - 1), p)
            end do
         end do
      end do
      call amps%init(no, nv)
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  amps%t2(i, j, a, b) = 0.1_dp*lcg(seed)
               end do
            end do
         end do
      end do
      do a = 1, nv
         do i = 1, no
            amps%t1(i, a) = 0.1_dp*lcg(seed)
         end do
      end do
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  if (j < i .or. (j == i .and. b < a)) amps%t2(i, j, a, b) = amps%t2(j, i, b, a)
               end do
            end do
         end do
      end do
      !$acc enter data copyin(ints%ooov, ints%ovov, ints%b_ov, ints%b_vv, ints%eps_o, ints%eps_v)
      call amps%push()
   end subroutine random_problem

   subroutine random_symmetric(error)
      !! o = 3 has distinct, two-equal and three-equal occupied triples; nv = 40 with widths 1, 7 (a short last tile) and 40
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: WIDTHS(3) = [1, 7, 40]
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_dev_options_t) :: o
      type(error_t) :: status
      integer(int64) :: seed
      real(dp) :: e_ref, e_ijk, e_v(3), worst
      integer :: k

      seed = 987654321_int64
      call random_problem(3, 40, seed, ints, amps)
      call rccsd_triples_reference(ints, amps, e_ref, status)
      if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
      call rccsd_triples_ijk_run(ints, amps, e_ijk, status)
      do k = 1, 3
         o%virtual_tile = WIDTHS(k)
         call rccsd_triples_vtile_run(ints, amps, e_v(k), status, o)
         if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
      end do
      worst = max(maxval(abs(e_v - e_ref)), maxval(abs(e_v - e_ijk)))
      call amps%release()
      call ints%release()
      call check(error, worst < TOL_DEV_REL*abs(e_ref) .and. abs(e_ref) > 1.0e-6_dp, &
                 "random symmetric o = 3, nv = 40: reference "//to_string(e_ref, "f20.14")//", vtile widths 1, 7, 40 "// &
                 to_string(e_v(1), "f20.14")//" "//to_string(e_v(2), "f20.14")//" "//to_string(e_v(3), "f20.14")// &
                 ", largest difference from the reference and ijk "//to_string(worst, "es9.2"))
   end subroutine random_symmetric

   subroutine parts_deal(error)
      !! o = 3, nv = 40 at width 7 (6 tiles, the last short) and width 1 (40 tiles), run as 1, 2, 3, 5 and 9 parts (more parts
      !! than tiles at width 7) in this process: the deal covers each tile once, every part holds only its own tiles, the
      !! parts' (triple, tile) matrices add up to the one-part matrix and E(T) from them is the one-part number bit for
      !! bit; the modelled loads are within the dearest tile of the mean (greedy list scheduling's bound)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: WIDTHS(2) = [7, 1]
      integer, parameter :: NPARTS(5) = [1, 2, 3, 5, 9]
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_dev_options_t) :: o
      type(error_t) :: status
      real(dp), allocatable :: one(:, :), mine(:, :), total(:, :), load(:)
      integer, allocatable :: owner(:)
      integer(int64) :: seed
      real(dp) :: e_one, e_part, e_sum, worst_load, dearest, worst_bits
      integer :: iw, ip, p, np, it, nt, c, m
      logical :: covered, only_own, bitwise, balanced

      seed = 13572468_int64
      call random_problem(3, 40, seed, ints, amps)
      covered = .true.
      only_own = .true.
      bitwise = .true.
      balanced = .true.
      worst_load = 0.0_dp
      worst_bits = 0.0_dp
      do iw = 1, 2
         m = WIDTHS(iw)
         o = trc_rccsd_triples_dev_options_t()
         o%virtual_tile = m
         call rccsd_triples_vtile_run(ints, amps, e_one, status, o, tile_energies=one)
         if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
         nt = size(one, 2)
         dearest = 0.0_dp
         do it = 1, nt
            dearest = max(dearest, sum([(real(ints%nv - c + 1, dp)**2, c=(it - 1)*m + 1, min(it*m, ints%nv))]))
         end do
         do ip = 1, size(NPARTS)
            np = NPARTS(ip)
            call rccsd_triples_vtile_tile_deal(ints%nv, m, np, owner, load)
            covered = covered .and. size(owner) == nt .and. all(owner >= 0) .and. all(owner < np)
            balanced = balanced .and. maxval(load) <= sum(load)/np + dearest*(1.0_dp - 1.0_dp/np) + 1.0e-9_dp
            worst_load = max(worst_load, maxval(load)/(sum(load)/np))
            allocate (total(size(one, 1), nt))
            total = 0.0_dp
            do p = 0, np - 1
               o%parts = np
               o%part = p
               call rccsd_triples_vtile_run(ints, amps, e_part, status, o, tile_energies=mine)
               if (status%has_error()) error stop "check_rccsd_triples_vtile: "//status%get_message()
               do it = 1, nt
                  if (owner(it) /= p) then
                     only_own = only_own .and. all(mine(:, it) == 0.0_dp)
                  else
                     only_own = only_own .and. all(mine(:, it) == one(:, it))
                  end if
               end do
               total = total + mine
            end do
            call rccsd_triples_vtile_canonical(ints%no, total, e_sum)
            bitwise = bitwise .and. e_sum == e_one .and. all(total == one)
            worst_bits = max(worst_bits, abs(e_sum - e_one))
            deallocate (total)
         end do
      end do
      call amps%release()
      call ints%release()
      call check(error, covered .and. only_own .and. bitwise .and. balanced .and. abs(e_one) > 1.0e-6_dp, &
                 "parts 1, 2, 3, 5, 9 at widths 7 and 1: every tile dealt once "//yn(covered)//", each part only its own "// &
                 "tiles, equal to the one-part ones "//yn(only_own)//", sum and E(T) bitwise "//yn(bitwise)//" (largest "// &
                 "difference "//to_string(worst_bits, "es9.2")//"), loads within the dearest tile of the mean "// &
                 yn(balanced)//" (largest load over the mean "//to_string(worst_load, "f6.3")//")")
   end subroutine parts_deal

   subroutine memory_cap(error)
      !! A device whose free memory is between the vtile scratch at width 1 (one occupied triple a group) and ijk's: ijk
      !! refuses, vtile runs and gives the uncapped E(T), with the scratch the formula gives; below the width-1 plan it
      !! refuses naming its scratch. o = 2, nv = 40, naux = 43: ijk's Q alone is 6 MB, vtile's plan 0.3 MB
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_ijk_scratch_t) :: tj
      type(trc_rccsd_triples_vtile_scratch_t) :: tv
      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_linalg_t) :: la
      type(error_t) :: status
      integer(int64) :: seed, plan1, cap
      real(dp) :: e_free, e_cap, e_ijk
      logical :: ijk_refused, vtile_ran, bytes_ok, below_refused, ordered

      seed = 24681357_int64
      call random_problem(2, 40, seed, ints, amps)
      call rccsd_triples_vtile_run(ints, amps, e_free, status)
      call tj%init(ints, o)
      ordered = .not. tj%status%has_error()
      plan1 = rccsd_triples_vtile_plan_bytes(ints%no, ints%nv, ints%naux, 1, 1_int64)
      ordered = ordered .and. plan1 < tj%bytes
      cap = (plan1 + tj%bytes)/2
      call tj%release()
      call device_memory_set_cap(cap)
      call rccsd_triples_ijk_run(ints, amps, e_ijk, status)
      ijk_refused = status%has_error()
      if (ijk_refused) ijk_refused = index(status%get_message(), "trc_rccsd_triples_ijk: the (T) scratch") > 0
      call la%init(1)
      call tv%init(ints, o)
      vtile_ran = .not. tv%status%has_error()
      bytes_ok = .false.
      e_cap = 0.0_dp
      if (vtile_ran) then
         call rccsd_triples_vtile_run_scratch(ints, amps, tv, la, e_cap, status)
         vtile_ran = .not. status%has_error()
         bytes_ok = tv%bytes == rccsd_triples_vtile_plan_bytes(ints%no, ints%nv, ints%naux, tv%mtile, tv%ncap) .and. &
                    tv%bytes <= cap
      end if
      call tv%release()
      call la%release()
      call device_memory_set_cap(plan1 - 1)
      call rccsd_triples_vtile_run(ints, amps, e_ijk, status)
      below_refused = status%has_error()
      if (below_refused) below_refused = index(status%get_message(), "trc_rccsd_triples_vtile: the (T) scratch") > 0
      call device_memory_set_cap(0_int64)
      call amps%release()
      call ints%release()
      call check(error, ordered .and. ijk_refused .and. vtile_ran .and. bytes_ok .and. below_refused .and. &
                 abs(e_cap - e_free) < TOL_DEV_REL*abs(e_free) .and. abs(e_free) > 1.0e-6_dp, &
                 "cap "//to_string(cap)//" bytes (vtile width 1 plan "//to_string(plan1)//"): ijk refused "// &
                 yn(ijk_refused)//", vtile ran "//yn(vtile_ran)//" with the formula's bytes "// &
                 yn(bytes_ok)//", |E(T) capped - uncapped| "//to_string(abs(e_cap - e_free), "es9.2")// &
                 ", below the plan refused naming its scratch "//yn(below_refused)//", plan below ijk's "// &
                 yn(ordered))
   end subroutine memory_cap

end module check_rccsd_triples_vtile_suite

program check_rccsd_triples_vtile
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_triples_vtile_suite, only: collect_check_rccsd_triples_vtile, close_comm
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_check_rccsd_triples_vtile, error_unit, stat, parallel=.false.)
   call close_comm()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_triples_vtile
