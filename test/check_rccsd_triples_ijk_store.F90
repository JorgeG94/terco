module check_rccsd_triples_ijk_store_suite
   !!
   !! The STORE-FED route of the occupied-driven (T) (src/post_hf/ccsd/trc_rccsd_triples_ijk.F90, STORE-FED ROUTE) against the
   !! resident one, on the water and the C1 hydrogen peroxide of check_rccsd_triples (cc-pVDZ with cc-pVDZ-RIFIT, frozen
   !! core 1 and 2), at the converged amplitudes. The store-fed runs get amplitudes that must not be read (a NaN t2, or no t2 at
   !! all: t1 only) and an `ints%ovov` that is NaN, and have no tvb or tvb2; a stray read turns E(T) into NaN. Per molecule:
   !!   1 slice caches of 4 and all slots, staged blocks of 1, 2 and the default, the i = j = k triples on and off: E(T) and
   !!     every triple's energy against the resident route's (TOL_IJK_TILE, TOL_IJK_TRIPLE; bitwise or not is reported: the
   !!     V blocks are products of the factors, summed in another order than the dense block's); the staged arrays are
   !!     sized for the blocks the loop really has (nstage = nblock); the plan bytes against the SUM of the allocated sizes of
   !!     the scratch's arrays; the store reads: every slice built by a GEMM reads its orbital's t2 run, every copy build reads
   !!     none (counted), and the bytes read are exactly those plus the four sets of pair blocks of every block triple, written
   !!     down from the block sizes alone (`pair_bytes`)
   !!   2 `rccsd_triples_finish` with the route, over this one rank, against the resident finish; the resident route on
   !!     amplitudes without t2 is refused; after the route t2, oooo, ooov, oovv and ovov are off the device (`unmap_t2`,
   !!     `unmap_oo`), a resident routine run on that state is refused naming `map_t2`, a resident finish maps them again
   !!     and gives the same E(T)
   !!   3 the residency across the routines on the state case 2 leaves: the three resident routines refuse naming `map_t2`
   !!     (then `map_oo` once t2 is back), push and pull leave an unmapped t2 alone, a resident finish maps both back and
   !!     the store-fed one takes them off again, the host reference leaves them, a second solve from the state's own
   !!     amplitudes maps t2 back first and reaches the same E_CCSD, one that starts from MP2 makes new amplitudes, and
   !!     `release` leaves nothing allocated. The host build's unmap and map are inert: the flags, the refusals and the order
   !!     of the calls are what this proves
   !!
   use pic_types, only: dp, int64
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_error, only: error_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_triples, only: trc_rccsd_triples_options_t, rccsd_triples_finish, RCCSD_TRIPLES_DEVICE_IJK
   use trc_rccsd_triples_ijk, only: trc_rccsd_triples_ijk_scratch_t, rccsd_triples_ijk_run_scratch, &
                                    rccsd_triples_ijk_plan_bytes, rccsd_triples_ijk_run
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_dev_options_t, rccsd_triples_dev_run
   use trc_rccsd_triples_vtile, only: rccsd_triples_vtile_run, trc_rccsd_triples_vtile_stats_t
   use trc_rccsd_t2store, only: trc_rccsd_t2store_t, rccsd_t2store_open, rccsd_t2store_close, rccsd_t2store_fill_from_whole
   use trc_linalg, only: trc_linalg_t
   use rccsd_test_support, only: NMOL, MOL_LABEL, MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_triples_ijk_store, close_comm

   integer, parameter :: NCASE = 3
   real(dp), parameter :: TOL_IJK_TILE = 1.0e-16_dp   !! E(T) for another route or tile, as check_rccsd_triples
   real(dp), parameter :: TOL_IJK_TRIPLE = 1.0e-17_dp !! the energy of one triple, as check_rccsd_triples
   real(dp), parameter :: TOL_RESTART = 1.0e-12_dp    !! E_CCSD of a solve started from the converged amplitudes, against the first (a few 1e-13)

   logical :: computed = .false.
   logical :: comm_ready = .false.
   type(comm_t) :: run_comm
   logical :: ok_case(NCASE, NMOL)
   character(len=4800) :: msg_case(NCASE, NMOL)

contains

   subroutine collect_check_rccsd_triples_ijk_store(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("water: store-fed route equals the resident one, t2 and (ov|ov) poisoned", w1), &
                  new_unittest("water: finish with the route, resident route refuses missing t2", w2), &
                  new_unittest("water: t2 and the integral blocks leave and re-enter the device, solves and releases balance", w3), &
                  new_unittest("h2o2: store-fed route equals the resident one, t2 and (ov|ov) poisoned", h1), &
                  new_unittest("h2o2: finish with the route, resident route refuses missing t2", h2), &
                  new_unittest("h2o2: t2 and the integral blocks leave and re-enter the device, solves and releases balance", h3) &
                  ]
   end subroutine collect_check_rccsd_triples_ijk_store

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
   subroutine h3(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 3, 2)
   end subroutine h3
   subroutine h1(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 2)
   end subroutine h1
   subroutine h2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 2, 2)
   end subroutine h2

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
      print "(a,l1,a,a)", "  check_rccsd_triples_ijk_store ", passed, " ", text
   end subroutine record

   function ieee_nan() result(x)
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      real(dp) :: x
      x = ieee_value(1.0_dp, ieee_quiet_nan)
   end function ieee_nan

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

   function scratch_bytes(ts) result(bytes)
      !! The bytes of the arrays the scratch really holds, from their sizes
      type(trc_rccsd_triples_ijk_scratch_t), intent(in) :: ts
      integer(int64) :: bytes

      bytes = 0_int64
      if (allocated(ts%tvb)) bytes = bytes + 8_int64*size(ts%tvb, kind=int64)
      if (allocated(ts%tvb2)) bytes = bytes + 8_int64*size(ts%tvb2, kind=int64)
      if (allocated(ts%gs)) bytes = bytes + 8_int64*size(ts%gs, kind=int64)
      if (allocated(ts%bo)) bytes = bytes + 8_int64*size(ts%bo, kind=int64)
      if (allocated(ts%q)) bytes = bytes + 8_int64*size(ts%q, kind=int64)
      if (allocated(ts%part)) bytes = bytes + 8_int64*size(ts%part, kind=int64)
      if (allocated(ts%vm)) bytes = bytes + 8_int64*size(ts%vm, kind=int64)
      if (allocated(ts%vt)) bytes = bytes + 8_int64*size(ts%vt, kind=int64)
      if (allocated(ts%col)) bytes = bytes + 8_int64*size(ts%col, kind=int64)
      if (allocated(ts%etrip)) bytes = bytes + 8_int64*size(ts%etrip, kind=int64)
      if (allocated(ts%trip)) bytes = bytes + 4_int64*size(ts%trip, kind=int64)
      if (allocated(ts%amap)) bytes = bytes + 4_int64*size(ts%amap, kind=int64)
      if (allocated(ts%sb)) bytes = bytes + 8_int64*size(ts%sb, kind=int64)
      if (allocated(ts%rawh)) bytes = bytes + 8_int64*size(ts%rawh, kind=int64)
      if (allocated(ts%rawo)) bytes = bytes + 8_int64*size(ts%rawo, kind=int64)
      if (allocated(ts%og)) bytes = bytes + 8_int64*size(ts%og, kind=int64)
      if (allocated(ts%bi)) bytes = bytes + 8_int64*size(ts%bi, kind=int64)
      if (allocated(ts%bj)) bytes = bytes + 8_int64*size(ts%bj, kind=int64)
      if (allocated(ts%bk)) bytes = bytes + 8_int64*size(ts%bk, kind=int64)
   end function scratch_bytes

   pure function pair_bytes(no, nv, nblock) result(bytes)
      !! Bytes of pair blocks one run reads from the store, written down independently of the scratch's own loops: for each block
      !! triple IB >= JB >= KB of blocks of `nblock` orbitals, the arrays tvb(K,J), tvb(K,I), tvb(I,J), tvb(J,I) each read the
      !! v x v block of every (row orbital, column orbital) pair of their two blocks; tvb2(K,J) and tvb2(K,I) read none (they are
      !! built from those of tvb(K,J) and tvb(K,I))
      integer, intent(in) :: no, nv, nblock
      integer(int64) :: bytes

      integer :: nb, ib, jb, kb
      integer(int64) :: pairs

      nb = (no + nblock - 1)/nblock
      pairs = 0_int64
      do ib = 1, nb
         do jb = 1, ib
            do kb = 1, jb
               pairs = pairs + int(bsize(kb, no, nblock), int64)*bsize(jb, no, nblock) + &
                       int(bsize(kb, no, nblock), int64)*bsize(ib, no, nblock) + &
                       int(bsize(ib, no, nblock), int64)*bsize(jb, no, nblock) + &
                       int(bsize(jb, no, nblock), int64)*bsize(ib, no, nblock)
            end do
         end do
      end do
      bytes = 8_int64*nv*nv*pairs
   end function pair_bytes

   pure function bsize(b, no, nblock) result(n)
      !! Orbitals of block `b` when the `no` are cut into blocks of `nblock`
      integer, intent(in) :: b, no, nblock
      integer :: n

      n = min(b*nblock, no) - (b - 1)*nblock
   end function bsize

   subroutine compute_molecule(im)
      integer, intent(in) :: im

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: la
      type(trc_rccsd_state_t) :: state
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc
      logical :: supported

      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_triples_ijk_store: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      call run_scf(bas, nocc, res)
      call la%init(2)
      opts%nocc = nocc
      opts%nfrozen = MOL_NFROZEN(im)
      opts%conv_energy = 1.0e-12_dp
      opts%conv_amplitude = 1.0e-10_dp
      opts%max_iterations = 200
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      if (state%result%refused) error stop "check_rccsd_triples_ijk_store: the converged run was refused: "// &
         trim(state%result%message)
      call route_case(im, state)
      call finish_case(im, state)
      call residency_case(im, bas, aux, pl, res, opts, la, state)
      call state%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine compute_molecule

   subroutine route_case(im, state)
      !! Case 1
      integer, intent(in) :: im
      type(trc_rccsd_state_t), intent(inout) :: state

      integer, parameter :: NSTAGE = 3, NSLOT = 2
      type(trc_rccsd_triples_dev_options_t) :: dres, dfed
      type(trc_rccsd_triples_ijk_scratch_t) :: ts
      type(trc_rccsd_t2store_t) :: store
      type(trc_rccsd_amps_t) :: nan_t2, t1_only
      type(trc_linalg_t) :: la
      type(error_t) :: status
      type(comm_t) :: comm
      real(dp), allocatable :: ovov_keep(:, :, :, :), e_res(:), e_fed(:)
      real(dp) :: e_one_res, e_one_fed, worst_e, worst_t
      integer(int64) :: slice, unit, plan, reads, avoided
      integer :: id, isl, ist, no, nv, nblock_seen, nstage_seen
      logical :: ok, bitwise, shape_ok, plan_ok, reads_ok, filled
      character(len=300) :: reason

      no = state%ints%no
      nv = state%ints%nv
      comm = ensure_comm()
      slice = 8_int64*nv*nv*(nv + no)
      ! bytes per B^2 of a staged block: four sets of pair blocks, six B' arrays, six sets of ooov rows (8 bytes each)
      unit = 8_int64*(4_int64*nv*nv + 6_int64*(nv + no)*nv + 6_int64*no*nv)
      call rccsd_t2store_open(store, comm, no, nv, reason)
      ok = len_trim(reason) == 0
      call rccsd_t2store_fill_from_whole(store, state%amps%t2, filled)
      ok = ok .and. filled
      ! amplitudes the route must not read: t2 all NaN, and t1 only (no t2 at all)
      call nan_t2%init(no, nv)
      nan_t2%t1 = state%amps%t1
      nan_t2%t2 = ieee_nan()
      call nan_t2%push()
      call t1_only%init(no, nv, t1_only=.true.)
      t1_only%t1 = state%amps%t1
      call t1_only%push()
      allocate (ovov_keep(no, nv, no, nv))
      ovov_keep = state%ints%ovov
      call la%init(1)
      worst_e = 0.0_dp
      worst_t = 0.0_dp
      bitwise = .true.
      shape_ok = .true.
      plan_ok = .true.
      reads_ok = .true.
      nblock_seen = 0
      nstage_seen = 0
      do id = 1, 2
         dres%diagonal_triples = id == 2
         dfed = dres
         dfed%store_fed = .true.
         do isl = 1, NSLOT
            dres%slice_bytes = merge(4_int64, 2_int64*no, isl == 1)*slice
            dfed%slice_bytes = dres%slice_bytes
            ! the resident reference needs the good ovov and t2
            state%ints%ovov = ovov_keep
            !$acc update device(state%ints%ovov)
            call ts%init(state%ints, dres)
            if (ts%status%has_error()) error stop "check_rccsd_triples_ijk_store: "//ts%status%get_message()
            call rccsd_triples_ijk_run_scratch(state%ints, state%amps, ts, la, e_one_res, status, e_res)
            if (status%has_error()) error stop "check_rccsd_triples_ijk_store: "//status%get_message()
            call ts%release()
            state%ints%ovov = ieee_nan()
            !$acc update device(state%ints%ovov)
            do ist = 1, NSTAGE
               dfed%stage_bytes = merge(1_int64, merge(4_int64*unit, 0_int64, ist == 2), ist == 1)
               call ts%init(state%ints, dfed)
               if (ts%status%has_error()) error stop "check_rccsd_triples_ijk_store: "//ts%status%get_message()
               shape_ok = shape_ok .and. ts%fed .and. .not. allocated(ts%tvb) .and. .not. allocated(ts%tvb2) .and. &
                          ts%nstage == ts%nblock .and. size(ts%rawh, kind=int64) == int(nv, int64)**2*ts%nstage**2*4 .and. &
                          size(ts%sb, kind=int64) == int(nv + no, int64)*nv*ts%nstage**2*6
               plan = rccsd_triples_ijk_plan_bytes(no, nv, state%ints%naux, ts%ncap, ts%nslot, ts%nstage)
               plan_ok = plan_ok .and. ts%bytes == plan .and. scratch_bytes(ts) == plan .and. ts%bytes > 0
               ! a NaN t2 for one diagonal setting, no t2 at all for the other
               if (id == 1) then
                  call rccsd_triples_ijk_run_scratch(state%ints, nan_t2, ts, la, e_one_fed, status, e_fed, store)
               else
                  call rccsd_triples_ijk_run_scratch(state%ints, t1_only, ts, la, e_one_fed, status, e_fed, store)
               end if
               if (status%has_error()) error stop "check_rccsd_triples_ijk_store: "//status%get_message()
               nblock_seen = ts%nblock
               nstage_seen = ts%nstage
               ! The bytes read from the store, from the sizes alone: a slice built by GEMM reads its orbital's run of t2 (nv^2 no
               ! doubles), a copy build none; and every block triple reads the four distinct sets of pair blocks once
               reads = ts%ngemm_builds*8_int64*nv*nv*no + pair_bytes(no, nv, ts%nblock)
               avoided = ts%ncopy_builds
               reads_ok = reads_ok .and. ts%store_bytes == reads .and. ts%reads_avoided == avoided .and. &
                          ts%ngathers == ts%ngemm_builds + ts%ncopy_builds .and. .not. ts%store_failed
               if (isl == 2) reads_ok = reads_ok .and. ts%ncopy_builds == no
               call ts%release()
               worst_e = max(worst_e, abs(e_one_fed - e_one_res))
               worst_t = max(worst_t, maxval(abs(e_fed - e_res)))
               bitwise = bitwise .and. e_one_fed == e_one_res .and. all(e_fed == e_res)
               if (.not. (abs(e_one_fed) < huge(1.0_dp))) shape_ok = .false.
            end do
         end do
      end do
      state%ints%ovov = ovov_keep
      !$acc update device(state%ints%ovov)
      call la%release()
      call nan_t2%release()
      call t1_only%release()
      call rccsd_t2store_close(store)
      ok = ok .and. shape_ok .and. plan_ok .and. reads_ok .and. worst_e < TOL_IJK_TILE .and. worst_t < TOL_IJK_TRIPLE
      call record(im, 1, ok, trim(MOL_LABEL(im))//": ijk store-fed, t2 (NaN, then absent) and (ov|ov) poisoned: slices 4 and "// &
                  to_string(2*no)//", staged blocks of 1, 2 and the default (last: blocks of "//to_string(nstage_seen)// &
                  ", loop blocks "//to_string(nblock_seen)//"), diagonal off and on: |E(T) - resident| "// &
                  to_string(worst_e, "es9.2")//", worst triple "//to_string(worst_t, "es9.2")//", bitwise "// &
                  merge("yes", "no ", bitwise)//"; arrays sized for the loop's blocks: "//merge("yes", "no ", shape_ok)// &
                  "; plan = sum of the allocated sizes: "//merge("yes", "no ", plan_ok)//"; store reads as counted: "// &
                  merge("yes", "no ", reads_ok))
   end subroutine route_case

   subroutine finish_case(im, state)
      !! Case 2
      integer, intent(in) :: im
      type(trc_rccsd_state_t), intent(inout) :: state

      type(trc_rccsd_triples_options_t) :: topts
      type(trc_rccsd_amps_t) :: t1_only
      type(trc_rccsd_triples_dev_options_t) :: dopts
      type(error_t) :: status, st_res
      type(comm_t) :: comm
      real(dp) :: e_fin, e_fin_res, e_none, e_stale
      type(error_t) :: st_stale
      integer :: no, nv
      logical :: ok, unmapped, refused, remapped, again

      no = state%ints%no
      nv = state%ints%nv
      comm = ensure_comm()
      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      topts%comm = comm
      topts%has_comm = .true.
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, topts)
      if (status%has_error()) error stop "check_rccsd_triples_ijk_store: "//status%get_message()
      e_fin_res = state%result%e_t
      ! the resident route needs t2: amplitudes with t1 only are a refusal, not a crash
      call t1_only%init(no, nv, t1_only=.true.)
      t1_only%t1 = state%amps%t1
      call t1_only%push()
      call rccsd_triples_ijk_run(state%ints, t1_only, e_none, st_res, dopts)
      call t1_only%release()
      topts%device%store_fed = .true.
      topts%device%stage_bytes = 1_int64
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, topts)
      if (status%has_error()) error stop "check_rccsd_triples_ijk_store: "//status%get_message()
      e_fin = state%result%e_t
      ! the store-fed (T) took oooo, ooov, oovv and ovov off the device before it planned its scratch (`unmap_oo`): a resident
      ! routine run directly on that state is refused cleanly, naming it; `rccsd_triples_finish` with a resident route maps
      ! them again and gives the energy of the first resident run; the store-fed run again is unchanged
      unmapped = .not. state%ints%oo_mapped .and. .not. state%amps%t2_mapped
      call rccsd_triples_ijk_run(state%ints, state%amps, e_stale, st_stale, dopts)
      refused = st_stale%has_error() .and. e_stale == 0.0_dp .and. index(st_stale%get_message(), "map_t2") > 0
      topts%device%store_fed = .false.
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, topts)
      remapped = state%ints%oo_mapped .and. state%amps%t2_mapped .and. .not. status%has_error() .and. &
                 abs(state%result%e_t - e_fin_res) < TOL_IJK_TILE
      topts%device%store_fed = .true.
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, topts)
      again = .not. status%has_error() .and. abs(state%result%e_t - e_fin) < TOL_IJK_TILE .and. .not. state%ints%oo_mapped .and. &
              .not. state%amps%t2_mapped
      ok = abs(e_fin - e_fin_res) < TOL_IJK_TILE .and. state%result%t2_store_bytes == 8_int64*no*no*nv*nv .and. &
           st_res%has_error() .and. e_none == 0.0_dp .and. unmapped .and. refused .and. remapped .and. again
      call record(im, 2, ok, trim(MOL_LABEL(im))//": finish with the store-fed route |difference| "// &
                  to_string(abs(e_fin - e_fin_res), "es9.2")//", store bytes "//to_string(state%result%t2_store_bytes)// &
                  "; the resident route without t2: ["//st_res%get_message()//"]; the arrays off the device after the store-fed (T): "// &
                  merge("yes", "no ", unmapped)//", a resident run on that state refused: "//merge("yes", "no ", refused)// &
                  ", a resident finish maps them again: "//merge("yes", "no ", remapped)//", the store-fed again: "// &
                  merge("yes", "no ", again))
   end subroutine finish_case


   subroutine residency_case(im, bas, aux, pl, res, opts, la, state)
      !! Case 3: the residency of t2 (`amps%unmap_t2`, `map_t2`) and of the integral blocks across the (T) routines, on the
      !! state the store-fed finish of case 2 left (t2, oooo, ooov, oovv and ovov off the device). On a host build the unmap and
      !! map are inert: this proves the flags, the refusals and the order of the calls; the device build proves the mapping
      integer, intent(in) :: im
      type(trc_basis_t), intent(in) :: bas, aux
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_scf_result_t), intent(in) :: res
      type(trc_rccsd_options_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_state_t), intent(inout) :: state

      type(trc_rccsd_triples_options_t) :: topts
      type(trc_rccsd_triples_dev_options_t) :: dopts
      type(trc_rccsd_triples_vtile_stats_t) :: stats
      type(error_t) :: status, st_ijk, st_abc, st_vt, st_oo
      type(comm_t) :: comm
      real(dp) :: e_store, e_res, e_ijk, e_abc, e_vt, e_oo, e_cc, v0, t2_sum
      character(len=:), allocatable :: text
      logical :: off, refused_t2, refused_oo, pushpull, remapped, again, second, plain, balanced, mapped

      comm = ensure_comm()
      topts%use_device = .true.
      topts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      topts%comm = comm
      topts%has_comm = .true.
      ! the state after the last store-fed finish of case 2: t2 and the four blocks are off the device
      e_store = state%result%e_t
      off = .not. state%amps%t2_mapped .and. .not. state%ints%oo_mapped
      ! the three resident routines called directly on it are refused, naming t2 first (the amplitudes are checked first)
      call rccsd_triples_ijk_run(state%ints, state%amps, e_ijk, st_ijk, dopts)
      call rccsd_triples_dev_run(state%ints, state%amps, e_abc, st_abc, dopts)
      call rccsd_triples_vtile_run(state%ints, state%amps, e_vt, st_vt, dopts, stats)
      refused_t2 = st_ijk%has_error() .and. st_abc%has_error() .and. st_vt%has_error() .and. e_ijk == 0.0_dp .and. &
                   e_abc == 0.0_dp .and. e_vt == 0.0_dp .and. index(st_ijk%get_message(), "map_t2") > 0 .and. &
                   index(st_abc%get_message(), "map_t2") > 0 .and. index(st_vt%get_message(), "map_t2") > 0
      ! with t2 back on the device the integral blocks are what is missing
      call state%amps%map_t2(mapped)
      call rccsd_triples_ijk_run(state%ints, state%amps, e_oo, st_oo, dopts)
      refused_oo = mapped .and. state%amps%t2_mapped .and. st_oo%has_error() .and. e_oo == 0.0_dp .and. &
                   index(st_oo%get_message(), "map_oo") > 0 .and. index(st_oo%get_message(), "map_t2") == 0
      call state%amps%unmap_t2()
      ! push and pull leave an unmapped t2 alone: the host copy is the truth (a device `update` of an absent array is a
      ! run-time error there, which only the device build can show)
      v0 = state%amps%t2(1, 1, 1, 1)
      t2_sum = sum(state%amps%t2)
      state%amps%t2(1, 1, 1, 1) = v0 + 1.0_dp
      call state%amps%push()
      call state%amps%pull()
      pushpull = .not. state%amps%t2_mapped .and. state%amps%t2(1, 1, 1, 1) == v0 + 1.0_dp
      state%amps%t2(1, 1, 1, 1) = v0
      pushpull = pushpull .and. sum(state%amps%t2) == t2_sum
      ! a resident finish maps both back (agreed over the ranks) and gives the energy of the resident route
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, topts)
      e_res = state%result%e_t
      remapped = .not. status%has_error() .and. state%amps%t2_mapped .and. state%ints%oo_mapped .and. &
                 abs(e_res - e_store) < TOL_IJK_TILE
      ! the store-fed one again takes both off
      topts%device%store_fed = .true.
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, topts)
      again = .not. status%has_error() .and. .not. state%amps%t2_mapped .and. .not. state%ints%oo_mapped .and. &
              abs(state%result%e_t - e_store) < TOL_IJK_TILE
      ! the host reference needs neither on the device and leaves them where they are
      topts%device%store_fed = .false.
      topts%use_device = .false.
      state%result%has_triples = .false.
      call rccsd_triples_finish(state, status, topts)
      plain = .not. status%has_error() .and. .not. state%amps%t2_mapped .and. .not. state%ints%oo_mapped .and. &
              abs(state%result%e_t - e_store) < 1.0e-9_dp
      ! a second solve on the state from its own amplitudes maps t2 back first and reaches the same energy; so does one that
      ! starts from MP2 (it makes new amplitudes)
      e_cc = state%result%e_ccsd
      state%use_start = .true.
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      second = .not. state%result%refused .and. state%result%converged .and. state%amps%t2_mapped .and. &
               state%ints%oo_mapped .and. abs(state%result%e_ccsd - e_cc) < TOL_RESTART
      topts%use_device = .true.
      topts%device%store_fed = .true.
      call rccsd_triples_finish(state, status, topts)
      balanced = .not. status%has_error() .and. .not. state%amps%t2_mapped
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      balanced = balanced .and. .not. state%result%refused .and. state%amps%t2_mapped .and. state%ints%oo_mapped .and. &
                 abs(state%result%e_ccsd - e_cc) < TOL_RESTART
      ! `release` after each sequence: the flags are reset and nothing is allocated
      topts%device%store_fed = .true.
      call rccsd_triples_finish(state, status, topts)
      call state%release()
      balanced = balanced .and. .not. allocated(state%amps%t2) .and. state%amps%t2_mapped .and. state%ints%oo_mapped
      call record(im, 3, off .and. refused_t2 .and. refused_oo .and. pushpull .and. remapped .and. again .and. plain .and. &
                  second .and. balanced, trim(MOL_LABEL(im))//": after the store-fed (T) t2 and the blocks are off the "// &
                  "device: "//merge("yes", "no ", off)//"; the three resident routines refuse naming map_t2: "// &
                  merge("yes", "no ", refused_t2)//", then map_oo: "//merge("yes", "no ", refused_oo)//"; push and pull leave "// &
                  "an unmapped t2 alone: "//merge("yes", "no ", pushpull)//"; a resident finish maps both back, same E(T): "// &
                  merge("yes", "no ", remapped)//"; the store-fed one again: "//merge("yes", "no ", again)//"; the host "// &
                  "reference leaves them: "//merge("yes", "no ", plain)//"; a second solve from the amplitudes maps t2 back, "// &
                  "same E_CCSD: "//merge("yes", "no ", second)//"; release balances: "//merge("yes", "no ", balanced))
   end subroutine residency_case

end module check_rccsd_triples_ijk_store_suite

program check_rccsd_triples_ijk_store
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_triples_ijk_store_suite, only: collect_check_rccsd_triples_ijk_store, close_comm
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_triples_ijk_store, error_unit, stat, parallel=.false.)
   call close_comm()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_triples_ijk_store
