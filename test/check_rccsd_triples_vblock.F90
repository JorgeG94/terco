module check_rccsd_triples_vblock_suite
   !!
   !! The (T) by blocks of three virtual tiles (src/post_hf/ccsd/trc_rccsd_triples_vblock.F90).
   !!
   !! Units, kinds, deal and plan bytes (pure, no molecule):
   !!   - the kinds of all units cover nv^3 ordered virtual triples once, the cells a >= b >= c of all units cover
   !!     nv (nv + 1) (nv + 2) / 6 once (a brute-force count per unit), for nv 1, 7, 40 and m 1, 3, nv
   !!   - the deal gives every unit to one part, in contiguous ranges, with the largest load at most the mean plus the dearest
   !!     unit, for 1, 2, 3, 5 parts; a part is empty when there are more parts than units
   !!   - the plan bytes are the itemised formula of the module header
   !!
   !! Staging (random symmetric integrals o = 3, nv = 14, and the water of check_rccsd_triples_vtile):
   !!   - B'_T, the row slots, the slices L_r(Tx,Ty) and vmu equal explicit host sums from the host copies of t2, ooov, b_ov, b_vv
   !!     and ovov, for tile widths 1 and 3 and tiles at the start, in the middle and the short last one; the scratch holds the
   !!     bytes of the plan
   !! E(T) (one part, device-resident inputs), against the host reference, the occupied-driven routine and pyscf, on the water and
   !! the C1 hydrogen peroxide of check_rccsd_triples (cc-pVDZ with cc-pVDZ-RIFIT, frozen core 1 and 2), the tolerances of
   !! check_rccsd_triples_vtile:
   !!   2 tile widths 1, 2, 5, nv and occupied blocks 1, 2, no: E(T) at the fixed amplitudes against the reference, pyscf and
   !!     ijk, the energy of every occupied triple against ijk's, the GEMM flops against ijk's
   !!   3 the converged amplitudes against pyscf's (T), and t1 = 0 against pyscf's no-t1 (T)
   !!   4 the i = j = k triples on request (round-off zeros), E(T) unchanged, and the (triple, unit) energies: the units of
   !!     width 1 added in tiles of width 2 are the tiles of width 2
   !!   and, once, without a molecule, random symmetric integrals o = 3, nv = 40: widths 1, 7 and 40, blocks 1, 2 and 3
   !!   against the reference
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use trc_rccsd_t2store, only: trc_rccsd_t2store_t, rccsd_t2store_open, rccsd_t2store_close, rccsd_t2store_fill_from_whole
   use trc_rccsd_vvstore, only: rccsd_vvstore_open, rccsd_vvstore_scatter, rccsd_vvstore_sync
   use trc_rccsd_triples_vtile, only: rccsd_triples_vtile_canonical
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_error, only: error_t
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_triples, only: rccsd_triples_reference
   use trc_rccsd_triples_ijk, only: rccsd_triples_ijk_run, trc_rccsd_triples_ijk_report_t
   use rccsd_test_support, only: NMOL, MOL_LABEL, MOL_REF, MOL_NFROZEN, load_molecule, run_scf, mo_dipoles
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector
   use trc_rccsd_triples_vblock, only: rccsd_triples_vblock_tile_count, rccsd_triples_vblock_tile_first, &
                                       rccsd_triples_vblock_tile_size, rccsd_triples_vblock_units, rccsd_triples_vblock_kinds, &
                                       rccsd_triples_vblock_unit_cells, rccsd_triples_vblock_unit_cost, &
                                       rccsd_triples_vblock_deal, rccsd_triples_vblock_plan_bytes, &
                                       trc_rccsd_triples_vblock_options_t, trc_rccsd_triples_vblock_scratch_t, &
                                       rccsd_triples_vblock_scratch_bytes, rccsd_triples_vblock_stage_tile, &
                                       rccsd_triples_vblock_stage_slice, rccsd_triples_vblock_stage_vmu, &
                                       rccsd_triples_vblock_update_host, rccsd_triples_vblock_run, &
                                       trc_rccsd_triples_vblock_stats_t, trc_rccsd_triples_vblock_out_t, &
                                       rccsd_triples_vblock_compute, rccsd_triples_vblock_run_scratch
   implicit none
   private
   public :: collect_check_rccsd_triples_vblock, close_comm

   integer, parameter :: NCASE = 5
   real(dp), parameter :: TOL_STAGE = 1.0e-12_dp  !! absolute, the staged arrays against explicit host sums
   real(dp), parameter :: TOL_PYSCF_FIXED = 1.0e-13_dp  !! as check_rccsd_triples_vtile
   real(dp), parameter :: TOL_PYSCF_CONV = 3.0e-12_dp   !! as check_rccsd_triples_vtile
   real(dp), parameter :: TOL_IJK_REF = 1.0e-16_dp      !! E(T) against the host reference, as check_rccsd_triples_vtile
   real(dp), parameter :: TOL_IJK_TRIPLE = 1.0e-17_dp   !! the energy of one occupied triple, as check_rccsd_triples_vtile
   real(dp), parameter :: TOL_DEV_REL = 1.0e-13_dp      !! relative, for the random symmetric case, as check_rccsd_triples_vtile

   logical :: computed = .false.
   logical :: comm_ready = .false.
   type(comm_t) :: run_comm
   logical :: ok_case(NCASE, NMOL)
   character(len=2400) :: msg_case(NCASE, NMOL)

contains

   subroutine collect_check_rccsd_triples_vblock(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("units and kinds cover the cube and the cells a >= b >= c once", units_kinds), &
                  new_unittest("deal: every unit once, contiguous, balanced, empty parts", deal), &
                  new_unittest("plan bytes: the itemised formula, clipped", plan_bytes), &
                  new_unittest("random symmetric: B', rows, slices and vmu against host sums", random_staging), &
                  new_unittest("water: B', rows, slices and vmu against host sums", water_staging), &
                  new_unittest("h2o2: B', rows, slices and vmu against host sums", peroxide_staging), &
                  new_unittest("water: widths and blocks vs reference, pyscf and ijk per triple", w2), &
                  new_unittest("water: converged and t1 = 0 vs pyscf", w3), &
                  new_unittest("water: i = j = k triples and the unit energies", w4), &
                  new_unittest("h2o2: widths and blocks vs reference, pyscf and ijk per triple", h2), &
                  new_unittest("h2o2: converged and t1 = 0 vs pyscf", h3), &
                  new_unittest("h2o2: i = j = k triples and the unit energies", h4), &
                  new_unittest("random symmetric integrals, nv = 40", random_symmetric), &
                  new_unittest("random symmetric: resident, host-row, store and window routes, parts", routes_random), &
                  new_unittest("water: resident, host-row and store routes, parts", water_routes), &
                  new_unittest("h2o2: resident, host-row and store routes, parts", peroxide_routes) &
                  ]
   end subroutine collect_check_rccsd_triples_vblock

   subroutine units_kinds(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NVS(3) = [1, 7, 40]
      integer, allocatable :: units(:, :)
      integer :: iv, im, nv, m, nt, u, nk, kinds(3, 6), k, a, b, c, want_kinds
      integer(int64) :: cube, cells, brute, nu
      logical :: ok_cube, ok_cells, ok_count, ok_order, ok_kinds
      character(len=200) :: why

      ok_cube = .true.
      ok_cells = .true.
      ok_count = .true.
      ok_order = .true.
      ok_kinds = .true.
      why = ""
      do iv = 1, size(NVS)
         nv = NVS(iv)
         do im = 1, 3
            m = merge(nv, 3, im == 3)
            if (im == 1) m = 1
            nt = rccsd_triples_vblock_tile_count(nv, m)
            call rccsd_triples_vblock_units(nv, m, units)
            nu = int(nt, int64)*(nt + 1)*(nt + 2)/6
            ok_count = ok_count .and. int(size(units, 2), int64) == nu
            cube = 0
            cells = 0
            do u = 1, size(units, 2)
               ! the canonical order: C ascending, then B, then A, and A >= B >= C
               ok_order = ok_order .and. units(1, u) >= units(2, u) .and. units(2, u) >= units(3, u)
               if (u > 1) ok_order = ok_order .and. lex_less(units(3:1:-1, u - 1), units(3:1:-1, u))
               call rccsd_triples_vblock_kinds(units(:, u), nk, kinds)
               want_kinds = 6
               if (units(1, u) == units(3, u)) then
                  want_kinds = 1
               else if (units(1, u) == units(2, u) .or. units(2, u) == units(3, u)) then
                  want_kinds = 3
               end if
               ok_kinds = ok_kinds .and. nk == want_kinds
               do k = 1, nk
                  cube = cube + int(rccsd_triples_vblock_tile_size(nv, m, kinds(1, k)), int64)* &
                         rccsd_triples_vblock_tile_size(nv, m, kinds(2, k))*rccsd_triples_vblock_tile_size(nv, m, kinds(3, k))
               end do
               cells = cells + rccsd_triples_vblock_unit_cells(nv, m, units(:, u))
               ! brute force: the cells a >= b >= c with a, b, c in the tiles of the unit
               brute = 0
               do c = rccsd_triples_vblock_tile_first(m, units(3, u)), &
                  rccsd_triples_vblock_tile_first(m, units(3, u)) + rccsd_triples_vblock_tile_size(nv, m, units(3, u)) - 1
                  do b = rccsd_triples_vblock_tile_first(m, units(2, u)), &
                     rccsd_triples_vblock_tile_first(m, units(2, u)) + rccsd_triples_vblock_tile_size(nv, m, units(2, u)) - 1
                     do a = rccsd_triples_vblock_tile_first(m, units(1, u)), &
                        rccsd_triples_vblock_tile_first(m, units(1, u)) + rccsd_triples_vblock_tile_size(nv, m, units(1, u)) - 1
                        if (a >= b .and. b >= c) brute = brute + 1
                     end do
                  end do
               end do
               if (brute /= rccsd_triples_vblock_unit_cells(nv, m, units(:, u))) ok_cells = .false.
            end do
            if (cube /= int(nv, int64)**3) then
               ok_cube = .false.
               why = "nv "//to_string(nv)//" m "//to_string(m)//": kinds cover "//to_string(cube)//" of "//to_string(nv**3)
            end if
            if (cells /= int(nv, int64)*(nv + 1)*(nv + 2)/6) ok_cells = .false.
            ok_count = ok_count .and. rccsd_triples_vblock_tile_first(m, nt) + rccsd_triples_vblock_tile_size(nv, m, nt) - 1 == nv
         end do
      end do
      call check(error, ok_cube .and. ok_cells .and. ok_count .and. ok_order .and. ok_kinds, &
                 "units and kinds: cube once "//yn(ok_cube)//", cells a >= b >= c once "//yn(ok_cells)//", unit count "// &
                 yn(ok_count)//", canonical order "//yn(ok_order)//", 6/3/1 kinds "//yn(ok_kinds)//" "//trim(why))
   end subroutine units_kinds

   pure function lex_less(p, q) result(less)
      !! p < q, compared by entries from the first
      integer, intent(in) :: p(3), q(3)
      logical :: less
      integer :: j

      less = .false.
      do j = 1, 3
         if (p(j) /= q(j)) then
            less = p(j) < q(j)
            return
         end if
      end do
   end function lex_less

   pure function yn(flag) result(s)
      logical, intent(in) :: flag
      character(len=3) :: s

      s = merge("yes", "no ", flag)
   end function yn

   subroutine deal(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: PARTS(4) = [1, 2, 3, 5]
      integer, parameter :: NVS(3) = [7, 40, 7]
      integer, parameter :: WIDTHS(3) = [3, 1, 7]
      integer, allocatable :: first(:), last(:), units(:, :), seen(:)
      real(dp), allocatable :: load(:)
      real(dp) :: dearest, worst, cost
      integer :: ic, ip, p, u, np, nv, m, nu, nempty
      logical :: once, contiguous, balanced, empty_ok

      once = .true.
      contiguous = .true.
      balanced = .true.
      empty_ok = .true.
      worst = 0.0_dp
      do ic = 1, 3
         nv = NVS(ic)
         m = WIDTHS(ic)
         call rccsd_triples_vblock_units(nv, m, units)
         nu = size(units, 2)
         dearest = 0.0_dp
         do u = 1, nu
            dearest = max(dearest, rccsd_triples_vblock_unit_cost(nv, m, units(:, u)))
         end do
         do ip = 1, size(PARTS)
            np = PARTS(ip)
            call rccsd_triples_vblock_deal(nv, m, np, first, last, load)
            allocate (seen(nu))
            seen = 0
            nempty = 0
            do p = 1, np
               if (last(p) >= first(p)) then
                  seen(first(p):last(p)) = seen(first(p):last(p)) + 1
               else
                  nempty = nempty + 1
               end if
               ! contiguous: each range starts where the one before ended (an empty one is first = last + 1)
               if (p == 1) contiguous = contiguous .and. first(p) == 1
               if (p > 1) contiguous = contiguous .and. first(p) == last(p - 1) + 1
               cost = 0.0_dp
               do u = first(p), last(p)
                  cost = cost + rccsd_triples_vblock_unit_cost(nv, m, units(:, u))
               end do
               contiguous = contiguous .and. abs(cost - load(p)) <= 1.0e-9_dp*max(cost, 1.0_dp)
            end do
            contiguous = contiguous .and. last(np) == nu
            once = once .and. all(seen == 1)
            balanced = balanced .and. maxval(load) <= sum(load)/np + dearest + 1.0e-9_dp
            worst = max(worst, (maxval(load) - sum(load)/np)/dearest)
            if (np > nu) empty_ok = empty_ok .and. nempty >= np - nu
            deallocate (seen)
         end do
      end do
      call check(error, once .and. contiguous .and. balanced .and. empty_ok, &
                 "deal over 1, 2, 3, 5 parts: every unit once "//yn(once)//", contiguous ranges "//yn(contiguous)// &
                 ", largest load within one unit of the mean "//yn(balanced)//" (worst excess "// &
                 to_string(worst, "f6.3")//" units), empty parts when parts > units "//yn(empty_ok))
   end subroutine deal

   subroutine plan_bytes(error)
      type(error_type), allocatable, intent(out) :: error

      integer(int64) :: o, v, x, k, m, b, want, got
      logical :: exact, clipped, grows
      integer :: ic
      integer, parameter :: CASES(5, 4) = reshape([3, 7, 10, 2, 2, 42, 1590, 3328, 16, 4, 42, 1590, 3328, 32, 8, 130, 858, 4431, 32, 8], [5, 4])

      exact = .true.
      do ic = 1, 4
         o = CASES(1, ic)
         v = CASES(2, ic)
         x = CASES(3, ic)
         m = CASES(4, ic)
         b = CASES(5, ic)
         k = v + o
         ! the arrays of the module header, one by one
         want = 8_int64*(o*o*v*m) + 8_int64*(3*k*m*o*o) + 8_int64*(3*v*m*x) + 8_int64*(6*o*m*m*k) + 8_int64*(o*v*m*m) + 8_int64*(3*o*m*x) + &
                8_int64*(9*o*o*m*m) + 8_int64*(36*b**3*m**3) + 8_int64*(m*m*b**3) + 8_int64*(b**3) + 4_int64*(3*b**3 + 128)
         got = rccsd_triples_vblock_plan_bytes(int(o), int(v), int(x), int(m), int(b))
         exact = exact .and. got == want
      end do
      ! m and bo above the sizes of the problem are clipped to them
      clipped = rccsd_triples_vblock_plan_bytes(3, 7, 10, 100, 100) == rccsd_triples_vblock_plan_bytes(3, 7, 10, 7, 3)
      grows = rccsd_triples_vblock_plan_bytes(42, 1590, 3328, 32, 8) > rccsd_triples_vblock_plan_bytes(42, 1590, 3328, 16, 4)
      call check(error, exact .and. clipped .and. grows, "plan bytes: itemised formula "//yn(exact)//", clipped "// &
                 yn(clipped)//", grows with (m, bo) "//yn(grows))
   end subroutine plan_bytes

   subroutine random_staging(error)
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      integer(int64) :: seed
      logical :: passed
      character(len=600) :: text

      seed = 424242_int64
      call random_problem(3, 14, seed, ints, amps)
      call staging_case(ints, amps, passed, text)
      call amps%release()
      call ints%release()
      call check(error, passed, "random symmetric o = 3, nv = 14: "//trim(text))
   end subroutine random_staging

   subroutine water_staging(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 1)
   end subroutine water_staging
   subroutine peroxide_staging(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 2)
   end subroutine peroxide_staging
   subroutine water_routes(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 5, 1)
   end subroutine water_routes
   subroutine peroxide_routes(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 5, 2)
   end subroutine peroxide_routes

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
      print "(a,l1,a,a)", "  check_rccsd_triples_vblock ", passed, " ", text
   end subroutine record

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
      logical :: supported, passed
      character(len=600) :: text

      nfz = MOL_NFROZEN(im)
      call load_molecule(im, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_triples_vblock: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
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
      if (state%result%refused) error stop "check_rccsd_triples_vblock: the converged run was refused: "// &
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

      call staging_case(state%ints, state%amps, passed, text)
      call record(im, 1, passed, trim(MOL_LABEL(im))//": "//trim(text))
      call width_case(im, state%ints, fixed, e_py_fixed)
      call converged_case(im, state, no_t1, e_py_conv, e_py_no_t1)
      call unit_case(im, state%ints, fixed)
      call route_molecule(im, state)
      call no_t1%release()
      call fixed%release()
      call state%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine compute_molecule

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

   subroutine width_case(im, ints, fixed, e_py)
      !! Case 2: tile widths 1, 2, 5, nv and occupied blocks 1, 2, no
      integer, intent(in) :: im
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: fixed
      real(dp), intent(in) :: e_py

      type(trc_rccsd_triples_vblock_options_t) :: o
      type(trc_rccsd_triples_vblock_stats_t) :: stats
      type(trc_rccsd_triples_ijk_report_t) :: report
      type(error_t) :: status
      real(dp), allocatable :: t_ijk(:), t_v(:)
      real(dp) :: e_ref, e_ijk, e_v, worst_ref, worst_py, worst_ijk, worst_trip, flops_ratio, products_ratio, products_best
      integer :: widths(4), blocks(3), iw, ib, nv
      logical :: passed

      nv = ints%nv
      call rccsd_triples_reference(ints, fixed, e_ref, status)
      call rccsd_triples_ijk_run(ints, fixed, e_ijk, status, report=report, triple_energies=t_ijk)
      if (status%has_error()) error stop "check_rccsd_triples_vblock: ijk: "//status%get_message()
      widths = [1, 2, 5, nv]
      blocks = [1, 2, ints%no]
      worst_ref = 0.0_dp
      worst_py = 0.0_dp
      worst_ijk = 0.0_dp
      worst_trip = 0.0_dp
      flops_ratio = 0.0_dp
      products_ratio = 0.0_dp
      products_best = 0.0_dp
      do iw = 1, size(widths)
         do ib = 1, size(blocks)
            o%virtual_tile = widths(iw)
            o%occ_block = blocks(ib)
            call rccsd_triples_vblock_run(ints, fixed, e_v, status, o, stats=stats, triple_energies=t_v)
            if (status%has_error()) error stop "check_rccsd_triples_vblock: "//status%get_message()
            worst_ref = max(worst_ref, abs(e_v - e_ref))
            worst_py = max(worst_py, abs(e_v - e_py))
            worst_ijk = max(worst_ijk, abs(e_v - e_ijk))
            worst_trip = max(worst_trip, maxval(abs(t_v - t_ijk)))
            if (widths(iw) == 5 .and. blocks(ib) == 2) then
               flops_ratio = stats%flops/report%flops
               products_ratio = stats%flops_products/report%flops
            end if
            if (widths(iw) == nv .and. blocks(ib) == ints%no) products_best = stats%flops_products/report%flops
         end do
      end do
      passed = worst_ref < TOL_IJK_REF .and. worst_py < TOL_PYSCF_FIXED .and. worst_ijk < TOL_IJK_REF .and. &
               worst_trip < TOL_IJK_TRIPLE .and. e_ijk < 0.0_dp
      call record(im, 2, passed, trim(MOL_LABEL(im))//": vblock E(T) "//to_string(e_v, "f20.14")//" (ijk "// &
                  to_string(e_ijk, "f20.14")//"), widths 1, 2, 5, "//to_string(nv)//", blocks 1, 2, "// &
                  to_string(ints%no)//": largest |reference| "//to_string(worst_ref, "es9.2")//", |pyscf| "// &
                  to_string(worst_py, "es9.2")//", |ijk| "//to_string(worst_ijk, "es9.2")//", per triple |ijk| "// &
                  to_string(worst_trip, "es9.2")//"; flops over ijk's at m 5, bo 2: all "//to_string(flops_ratio, "f6.3")//", products "// &
                  to_string(products_ratio, "f6.3")//"; one unit, one block: products "//to_string(products_best, "f6.3"))
   end subroutine width_case

   subroutine converged_case(im, state, no_t1, e_py_conv, e_py_no_t1)
      !! Case 3
      integer, intent(in) :: im
      type(trc_rccsd_state_t), intent(in) :: state
      type(trc_rccsd_amps_t), intent(in) :: no_t1
      real(dp), intent(in) :: e_py_conv, e_py_no_t1

      type(trc_rccsd_triples_vblock_options_t) :: o
      type(error_t) :: status
      real(dp) :: e_conv, e_ref_conv, e_no, e_ref_no

      o%virtual_tile = 3
      o%occ_block = 2
      o%verbose = .true.  ! exercises the summary line
      call rccsd_triples_vblock_run(state%ints, state%amps, e_conv, status, o)
      if (status%has_error()) error stop "check_rccsd_triples_vblock: "//status%get_message()
      call rccsd_triples_reference(state%ints, state%amps, e_ref_conv, status)
      call rccsd_triples_vblock_run(state%ints, no_t1, e_no, status, o)
      if (status%has_error()) error stop "check_rccsd_triples_vblock: "//status%get_message()
      call rccsd_triples_reference(state%ints, no_t1, e_ref_no, status)
      call record(im, 3, abs(e_conv - e_ref_conv) < TOL_IJK_REF .and. abs(e_conv - e_py_conv) < TOL_PYSCF_CONV .and. &
                  abs(e_no - e_ref_no) < TOL_IJK_REF .and. abs(e_no - e_py_no_t1) < TOL_PYSCF_FIXED .and. &
                  abs(e_conv - e_no) > 1.0e-6_dp, &
                  trim(MOL_LABEL(im))//": converged "//to_string(e_conv, "f20.14")//": |reference| "// &
                  to_string(abs(e_conv - e_ref_conv), "es9.2")//", |pyscf| "//to_string(abs(e_conv - e_py_conv), "es9.2")// &
                  "; t1 = 0 "//to_string(e_no, "f20.14")//": |reference| "//to_string(abs(e_no - e_ref_no), "es9.2")// &
                  ", |pyscf| "//to_string(abs(e_no - e_py_no_t1), "es9.2"))
   end subroutine converged_case

   subroutine unit_case(im, ints, fixed)
      !! Case 4: the i = j = k triples on request, and the (triple, unit) energies of width 1 against width 2
      integer, intent(in) :: im
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: fixed

      type(trc_rccsd_triples_vblock_options_t) :: o
      type(error_t) :: status
      real(dp), allocatable :: t_ref(:), t_diag(:), units1(:, :), units2(:, :)
      real(dp) :: e_ref, e_diag, diag, worst_sum
      integer :: i, j, k, nu1, nu2, u2, n
      integer, allocatable :: list1(:, :), list2(:, :)
      logical :: passed

      o%virtual_tile = 2
      o%occ_block = 2
      call rccsd_triples_vblock_run(ints, fixed, e_ref, status, o, triple_energies=t_ref, unit_energies=units2)
      if (status%has_error()) error stop "check_rccsd_triples_vblock: "//status%get_message()
      o%diagonal_triples = .true.
      call rccsd_triples_vblock_run(ints, fixed, e_diag, status, o, triple_energies=t_diag)
      if (status%has_error()) error stop "check_rccsd_triples_vblock: "//status%get_message()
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
      o%diagonal_triples = .false.
      o%virtual_tile = 1
      call rccsd_triples_vblock_run(ints, fixed, e_diag, status, o, unit_energies=units1)
      if (status%has_error()) error stop "check_rccsd_triples_vblock: "//status%get_message()
      ! the cells of the units of width 2 are the cells of the units of width 1 that sit in them: the energy per triple summed
      ! over all units is the same, to the rounding of the grouping
      call rccsd_triples_vblock_units(ints%nv, 1, list1)
      call rccsd_triples_vblock_units(ints%nv, 2, list2)
      nu1 = size(list1, 2)
      nu2 = size(list2, 2)
      worst_sum = 0.0_dp
      do n = 1, size(units1, 1)
         worst_sum = max(worst_sum, abs(sum(units1(n, :)) - sum(units2(n, :))))
      end do
      u2 = 0
      passed = diag < 1.0e-17_dp .and. abs(e_diag - e_ref) < TOL_IJK_REF .and. worst_sum < TOL_IJK_TRIPLE .and. &
               nu2 == rccsd_triples_vblock_count(ints%nv, 2) .and. nu1 == rccsd_triples_vblock_count(ints%nv, 1)
      call record(im, 4, passed, trim(MOL_LABEL(im))//": width 2, block 2: i = j = k triples "//to_string(diag, "es9.2")// &
                  " (E(T) without them against width 1 "//to_string(abs(e_diag - e_ref), "es9.2")// &
                  "); triple energies summed over the units, width 1 against width 2 "//to_string(worst_sum, "es9.2"))
   end subroutine unit_case

   subroutine route_molecule(im, state)
      !! Case 5: the routes and the parts on the converged amplitudes, to the tolerances of the file (the converged t2 is
      !! symmetric to round-off, which the store route's panel layout relies on)
      integer, intent(in) :: im
      type(trc_rccsd_state_t), intent(inout) :: state

      logical :: passed
      character(len=1500) :: text

      call route_case(state%ints, state%amps, [10, state%ints%nv], .false., passed, text)
      call record(im, 5, passed, trim(MOL_LABEL(im))//": "//trim(text))
   end subroutine route_molecule

   pure function rccsd_triples_vblock_count(nv, m) result(n)
      !! The units of tiles of width m
      integer, intent(in) :: nv, m
      integer :: n, nt

      nt = rccsd_triples_vblock_tile_count(nv, m)
      n = nt*(nt + 1)*(nt + 2)/6
   end function rccsd_triples_vblock_count

   subroutine random_symmetric(error)
      !! o = 3 has distinct, two-equal and three-equal occupied triples; nv = 40 with widths 1, 7 (a short last tile) and 40,
      !! blocks 1, 2 and 3
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: WIDTHS(3) = [1, 7, 40]
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_vblock_options_t) :: o
      type(error_t) :: status
      integer(int64) :: seed
      real(dp) :: e_ref, e_ijk, e_v, worst
      integer :: k, ib

      seed = 987654321_int64
      call random_problem(3, 40, seed, ints, amps)
      call rccsd_triples_reference(ints, amps, e_ref, status)
      if (status%has_error()) error stop "check_rccsd_triples_vblock: "//status%get_message()
      call rccsd_triples_ijk_run(ints, amps, e_ijk, status)
      worst = abs(e_ijk - e_ref)
      do k = 1, 3
         do ib = 1, 3
            o%virtual_tile = WIDTHS(k)
            o%occ_block = ib
            call rccsd_triples_vblock_run(ints, amps, e_v, status, o)
            if (status%has_error()) error stop "check_rccsd_triples_vblock: "//status%get_message()
            worst = max(worst, abs(e_v - e_ref), abs(e_v - e_ijk))
         end do
      end do
      call amps%release()
      call ints%release()
      call check(error, worst < TOL_DEV_REL*abs(e_ref) .and. abs(e_ref) > 1.0e-6_dp, &
                 "random symmetric o = 3, nv = 40: reference "//to_string(e_ref, "f20.14")//", widths 1, 7, 40 and blocks 1, "// &
                 "2, 3: largest difference from the reference and ijk "//to_string(worst, "es9.2"))
   end subroutine random_symmetric

   subroutine staging_case(ints, amps, passed, text)
      !! B'_T, the row slots, the slices and vmu against explicit sums on the host copies, tile widths 1 and 3, tiles at the
      !! start, in the middle and the last (short when m does not divide nv), with the plan bytes against the arrays
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      logical, intent(out) :: passed
      character(len=*), intent(out) :: text

      integer, parameter :: WIDTHS(2) = [1, 3]
      type(trc_rccsd_triples_vblock_options_t) :: o
      type(trc_rccsd_triples_vblock_scratch_t) :: ts
      type(trc_linalg_t) :: la
      integer :: iw, it, m, nt, tiles(3), tx, ty
      real(dp) :: e_bp, e_rows, e_sl, e_vmu, worst(4)
      logical :: bytes_ok

      worst = 0.0_dp
      bytes_ok = .true.
      call la%init(1)
      do iw = 1, size(WIDTHS)
         m = min(widths(iw), ints%nv)
         o%virtual_tile = m
         o%occ_block = 2
         call ts%init(ints, o)
         if (ts%status%has_error()) error stop "check_rccsd_triples_vblock: "//ts%status%get_message()
         bytes_ok = bytes_ok .and. ts%bytes == rccsd_triples_vblock_plan_bytes(ints%no, ints%nv, ints%naux, m, 2) .and. &
                    rccsd_triples_vblock_scratch_bytes(ts) == ts%bytes
         nt = ts%ntiles
         tiles = [1, (nt + 1)/2, nt]
         do it = 1, 3
            tx = tiles(it)
            ty = tiles(mod(it, 3) + 1)
            call rccsd_triples_vblock_stage_tile(ints, amps, ts, la, 1, tx)
            call rccsd_triples_vblock_stage_tile(ints, amps, ts, la, 2, ty)
            call rccsd_triples_vblock_stage_slice(ints, ts, la, 1, tx, ty, 2)
            call rccsd_triples_vblock_stage_slice(ints, ts, la, 2, tx, tx, 1)
            call rccsd_triples_vblock_stage_vmu(ints, ts, la, [tx, ty, tx])
            call rccsd_triples_vblock_update_host(ts)
            call compare_staged(ints, amps, ts, tx, ty, [tx, ty, tx], e_bp, e_rows, e_sl, e_vmu)
            worst = max(worst, [e_bp, e_rows, e_sl, e_vmu])
         end do
         call ts%release()
      end do
      call la%release()
      passed = all(worst < TOL_STAGE) .and. bytes_ok
      text = "B' "//to_string(worst(1), "es9.2")//", rows "//to_string(worst(2), "es9.2")//", slices "// &
             to_string(worst(3), "es9.2")//", vmu "//to_string(worst(4), "es9.2")//" (largest absolute difference from the "// &
             "host sums, widths 1 and 3, tiles first, middle, last), plan bytes are the arrays "//yn(bytes_ok)
   end subroutine staging_case

   subroutine compare_staged(ints, amps, ts, tx, ty, utiles, e_bp, e_rows, e_sl, e_vmu)
      !! The largest absolute differences: B' of slots 1 (tile tx) and 2 (ty), their row slots, the slices (tx,ty) in slot 1
      !! and (tx,tx) in slot 2, and vmu of the tiles `utiles`, from the host copies
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(in) :: ts
      integer, intent(in) :: tx, ty, utiles(3)
      real(dp), intent(out) :: e_bp, e_rows, e_sl, e_vmu

      integer :: no, nv, naux, m, kd, slot, tile, w0, mx, r, wl, o2, o3, pp, f, xl, yl, kc, x, y, mxx, myy, x0, y0
      integer :: pair, role, rolq, up, uq, s, p, q
      integer(int64) :: off
      real(dp) :: want, got, acc

      no = ts%no
      nv = ts%nv
      naux = ts%naux
      m = ts%mtile
      kd = nv + no
      e_bp = 0.0_dp
      e_rows = 0.0_dp
      e_sl = 0.0_dp
      e_vmu = 0.0_dp
      do slot = 1, 2
         tile = merge(tx, ty, slot == 1)
         w0 = (tile - 1)*m + 1
         mx = min(m, nv - w0 + 1)
         off = int(slot - 1, int64)*kd*m*no*no
         do o3 = 1, no
            do o2 = 1, no
               do wl = 1, mx
                  do r = 1, kd
                     if (r <= nv) then
                        want = amps%t2(o3, o2, w0 + wl - 1, r)
                     else
                        want = -ints%ooov(o2, r - nv, o3, w0 + wl - 1)
                     end if
                     got = ts%bp(off + r + int(kd, int64)*((wl - 1) + int(mx, int64)*((o2 - 1) + int(no, int64)*(o3 - 1))))
                     e_bp = max(e_bp, abs(got - want))
                  end do
               end do
            end do
         end do
         off = int(slot - 1, int64)*nv*m*naux
         do pp = 1, naux
            do wl = 1, mx
               do f = 1, nv
                  got = ts%rows(off + f + int(nv, int64)*(wl - 1) + int(nv, int64)*mx*(pp - 1))
                  want = ints%b_vv(f + nv*(w0 + wl - 2), pp)
                  e_rows = max(e_rows, abs(got - want))
               end do
            end do
         end do
      end do
      do pair = 1, 2
         x0 = (tx - 1)*m + 1
         y0 = merge((ty - 1)*m + 1, x0, pair == 1)
         mxx = min(m, nv - x0 + 1)
         myy = min(m, nv - y0 + 1)
         off = int(pair - 1, int64)*no*m*m*kd
         do r = 1, no
            do yl = 1, myy
               do xl = 1, mxx
                  x = x0 + xl - 1
                  y = y0 + yl - 1
                  do kc = 1, kd
                     if (kc <= nv) then
                        acc = 0.0_dp
                        do pp = 1, naux
                           acc = acc + ints%b_ov(r + no*(x - 1), pp)*ints%b_vv(kc + nv*(y - 1), pp)
                        end do
                        want = acc
                     else
                        want = amps%t2(kc - nv, r, y, x)
                     end if
                     got = ts%sl(off + (xl + mxx*(yl - 1)) + int(mxx*myy, int64)*((kc - 1) + int(kd, int64)*(r - 1)))
                     e_sl = max(e_sl, abs(got - want))
                  end do
               end do
            end do
         end do
      end do
      do role = 1, 3
         do rolq = 1, 3
            do s = 1, no
               do q = 1, m
                  do r = 1, no
                     do p = 1, m
                        up = p + m*(role - 1)
                        uq = q + m*(rolq - 1)
                        x0 = (utiles(role) - 1)*m + 1
                        y0 = (utiles(rolq) - 1)*m + 1
                        got = ts%vmu((r + no*(up - 1)) + int(3*no*m, int64)*((s + no*(uq - 1)) - 1))
                        if (p > min(m, nv - x0 + 1) .or. q > min(m, nv - y0 + 1)) then
                           want = 0.0_dp
                        else
                           want = ints%ovov(r, x0 + p - 1, s, y0 + q - 1)
                        end if
                        e_vmu = max(e_vmu, abs(got - want))
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine compare_staged

   subroutine random_problem(no, nv, seed, ints, amps)
      !! (Copied from check_rccsd_triples_vtile's private routine of the same name, plus the ovov of the last loop.)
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
      ! the vblock routine builds (ov|ov) from the factors b_ov, as the real fitted integrals have it: the fixture's ovov
      ! (which the reference reads) is the same product, where the vtile suite's is independent noise
      do b = 1, nv
         do j = 1, no
            do a = 1, nv
               do i = 1, no
                  ints%ovov(i, a, j, b) = dot_product(ints%b_ov(i + no*(a - 1), :), ints%b_ov(j + no*(b - 1), :))
               end do
            end do
         end do
      end do
      !$acc enter data copyin(ints%ooov, ints%ovov, ints%b_ov, ints%b_vv, ints%eps_o, ints%eps_v)
      call amps%push()
   end subroutine random_problem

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

   function ieee_nan() result(x)
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      real(dp) :: x
      x = ieee_value(1.0_dp, ieee_quiet_nan)
   end function ieee_nan

   subroutine routes_random(error)
      !! o = 3, nv = 14, widths 3 (a short last tile), 5 (a short last tile) and 14, blocks 2: the four routes bitwise equal
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      integer(int64) :: seed
      logical :: passed
      character(len=1500) :: text

      seed = 20240417_int64
      call random_problem(3, 14, seed, ints, amps)
      call route_case(ints, amps, [3, 5, 14], .true., passed, text)
      call amps%release()
      call ints%release()
      call check(error, passed, "random symmetric o = 3, nv = 14: "//trim(text))
   end subroutine routes_random

   pure subroutine replay_bytes(no, nv, naux, m, u1, u2, panel, oov, rows)
      !! The bytes of t2 panels, of ooov rows and of (vv|P) rows the units u1..u2 stage, written down from the roles of the
      !! tiles alone: slot r of the three holds the tile of role r of the unit before it, restaged when the tile changes
      integer, intent(in) :: no, nv, naux, m, u1, u2
      integer(int64), intent(out) :: panel, oov, rows

      integer, allocatable :: units(:, :)
      integer :: held(3), role_tile(3), u, j, k, nr, mx
      logical :: seen

      call rccsd_triples_vblock_units(nv, m, units)
      held = 0
      panel = 0
      oov = 0
      rows = 0
      do u = u1, min(u2, size(units, 2))
         nr = 0
         do j = 1, 3
            seen = .false.
            do k = 1, nr
               if (role_tile(k) == units(j, u)) seen = .true.
            end do
            if (.not. seen) then
               nr = nr + 1
               role_tile(nr) = units(j, u)
            end if
         end do
         do j = 1, nr
            if (held(j) /= role_tile(j)) then
               held(j) = role_tile(j)
               mx = rccsd_triples_vblock_tile_size(nv, m, role_tile(j))
               panel = panel + 8_int64*nv*mx*no*no
               oov = oov + 8_int64*no*no*no*mx
               rows = rows + 8_int64*nv*mx*naux
            end if
         end do
      end do
   end subroutine replay_bytes

   subroutine route_case(ints, amps, widths, strict, passed, text)
      !! The four routes of the one-part routine on one problem and 3 tile widths, then the parts:
      !!   1 resident (device t2, ooov, b_vv)  2 host rows ((vv|P) a private host array, off the device)
      !!   3 store (t2 from the amplitude store, ooov rows from the host; t2 absent, (ov|ov) NaN, ooov and (vv|P) off the device)
      !!   4 store and the rows from the node's (vv|P) window, with no private b_vv
      !! E(T) and every unit energy of 2, 3, 4 against 1 (bitwise when `strict`: the data and the GEMM shapes are the same;
      !! else to the tolerances of the file, bitwise or not reported), the plan bytes against the arrays of each route, a budget
      !! one byte short refused naming the plan, the bytes read from the store and sent against the roles of the tiles, and for
      !! 2, 3 parts the unit vectors summing BITWISE to the one-part matrix and E(T) of the sum bitwise, also on one scratch
      !! reused for the parts with its caches poisoned between them
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      integer, intent(in) :: widths(:)
      logical, intent(in) :: strict
      logical, intent(out) :: passed
      character(len=*), intent(out) :: text

      integer, parameter :: NR = 4
      integer, parameter :: PARTS(3) = [2, 3, 5]
      type(trc_rccsd_triples_vblock_options_t) :: o
      type(trc_rccsd_triples_vblock_out_t), allocatable :: res(:, :)
      type(trc_rccsd_t2store_t) :: store
      type(trc_rccsd_amps_t) :: t1_only
      type(comm_t) :: comm
      real(dp), allocatable :: ovov_keep(:, :, :, :)
      real(dp) :: worst_e, worst_u, nan
      integer :: ir, iw, nw, no, nv, naux
      logical :: ok_plan, ok_bytes, ok_parts, ok_scratch, ok_close, bitwise, filled, opened
      character(len=300) :: reason

      no = ints%no
      nv = ints%nv
      naux = ints%naux
      nan = ieee_nan()
      comm = ensure_comm()
      worst_e = 0.0_dp
      worst_u = 0.0_dp
      ok_plan = .true.
      ok_bytes = .true.
      ok_parts = .true.
      ok_scratch = .true.
      ok_close = .true.
      bitwise = .true.
      nw = size(widths)
      allocate (res(nw, NR))
      allocate (ovov_keep(no, nv, no, nv))
      ovov_keep = ints%ovov
      call t1_only%init(no, nv, t1_only=.true.)
      t1_only%t1 = amps%t1
      call t1_only%push()
      do ir = 1, NR
         if (ir == 2) call ints%unmap_vv()
         if (ir == 3) then
            ! what the store route must not read on the device: t2 (absent), ooov and (vv|P) (off the device), (ov|ov) (NaN)
            ints%ovov = nan
            !$acc update device(ints%ovov)
            call ints%unmap_oo()
            call rccsd_t2store_open(store, comm, no, nv, reason)
            opened = len_trim(reason) == 0
            call rccsd_t2store_fill_from_whole(store, amps%t2, filled)
            ok_close = ok_close .and. opened .and. filled
         end if
         if (ir == 4) then
            call rccsd_vvstore_open(ints%vv_store, comm, nv, naux)
            call rccsd_vvstore_scatter(ints%vv_store, nv, 1, 1, naux, ints%b_vv)
            call rccsd_vvstore_sync(ints%vv_store)
            deallocate (ints%b_vv)
         end if
         do iw = 1, nw
            o = trc_rccsd_triples_vblock_options_t()
            o%virtual_tile = widths(iw)
            o%occ_block = 2
            call route_run(ints, amps, t1_only, store, ir, o, res(iw, ir))
            call route_plan(ints, ir >= 3, o, ok_plan)
            call route_bytes(ir, widths(iw), no, nv, naux, 1, huge(1), res(iw, ir), ok_bytes)
            if (ir > 1) then
               call route_diff(res(iw, ir), res(iw, 1), worst_e, worst_u, bitwise)
            end if
            call route_parts(ints, amps, t1_only, store, ir, o, res(iw, ir), PARTS, ok_parts, ok_scratch)
         end do
      end do
      call rccsd_t2store_close(store)
      ints%ovov = ovov_keep
      !$acc update device(ints%ovov)
      call t1_only%release()
      if (strict) then
         passed = bitwise
      else
         passed = worst_e < TOL_IJK_REF .and. worst_u < TOL_IJK_TRIPLE
      end if
      passed = passed .and. ok_plan .and. ok_bytes .and. ok_parts .and. ok_scratch .and. ok_close
      text = "widths "//to_string(widths(1))//" ... "//to_string(widths(nw))//", blocks 2; routes 2 (host rows), 3 (store, t2 absent, ooov and (vv|P) off the device, (ov|ov) NaN) "// &
             "and 4 (store and window rows) against the resident one: E(T) "//to_string(worst_e, "es9.2")//", unit energies "// &
             to_string(worst_u, "es9.2")//", bitwise "//yn(bitwise)//" (required "//yn(strict)//"); plan bytes are the arrays "// &
             "and a short budget names them "//yn(ok_plan)//"; bytes read from the store and sent are those of the tile roles "// &
             yn(ok_bytes)//"; parts 2, 3, 5 sum bitwise to the one-part units and E(T) "//yn(ok_parts)//"; parts on one "// &
             "poisoned scratch "//yn(ok_scratch)//"; the stores opened and filled "//yn(ok_close)
   end subroutine route_case

   subroutine route_run(ints, amps, t1_only, store, ir, o, out)
      !! One part of the routine by the route ir (1, 2 resident or host rows from `amps`; 3, 4 from the store with t1 only)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps, t1_only
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: ir
      type(trc_rccsd_triples_vblock_options_t), intent(in) :: o
      type(trc_rccsd_triples_vblock_out_t), intent(inout) :: out

      type(error_t) :: status
      real(dp) :: e

      if (ir >= 3) then
         call rccsd_triples_vblock_compute(ints, t1_only, e, status, o, out, store)
      else
         call rccsd_triples_vblock_compute(ints, amps, e, status, o, out)
      end if
      if (status%has_error()) error stop "check_rccsd_triples_vblock: "//status%get_message()
      out%e_t = e
   end subroutine route_run

   subroutine route_plan(ints, fed, o, ok)
      !! The scratch holds the plan's bytes and one byte less budget refuses naming them
      type(trc_rccsd_ints_t), intent(in) :: ints
      logical, intent(in) :: fed
      type(trc_rccsd_triples_vblock_options_t), intent(in) :: o
      logical, intent(inout) :: ok

      type(trc_rccsd_triples_vblock_options_t) :: oo
      type(trc_rccsd_triples_vblock_scratch_t) :: ts
      integer(int64) :: plan
      integer :: m

      oo = o
      oo%store_fed = fed
      m = min(o%virtual_tile, ints%nv)
      plan = rccsd_triples_vblock_plan_bytes(ints%no, ints%nv, ints%naux, m, o%occ_block, fed)
      call ts%init(ints, oo)
      if (ts%status%has_error()) error stop "check_rccsd_triples_vblock: "//ts%status%get_message()
      ok = ok .and. ts%bytes == plan .and. rccsd_triples_vblock_scratch_bytes(ts) == plan
      ok = ok .and. ((plan > rccsd_triples_vblock_plan_bytes(ints%no, ints%nv, ints%naux, m, o%occ_block)) .eqv. fed)
      call ts%release()
      oo%budget_bytes = plan - 1
      call ts%init(ints, oo)
      ok = ok .and. ts%status%has_error() .and. index(ts%status%get_message(), to_string(plan)) > 0 .and. &
           ts%bytes == 0 .and. .not. allocated(ts%q)
      call ts%release()
   end subroutine route_plan

   subroutine route_bytes(ir, m, no, nv, naux, u1, u2, out, ok)
      !! Bytes read from the store, gathered on the host and sent, against the tiles each route stages
      integer, intent(in) :: ir, m, no, nv, naux, u1, u2
      type(trc_rccsd_triples_vblock_out_t), intent(in) :: out
      logical, intent(inout) :: ok

      integer(int64) :: panel, oov, rows, sent_want, store_want, rows_want

      call replay_bytes(no, nv, naux, min(m, nv), u1, u2, panel, oov, rows)
      store_want = merge(panel, 0_int64, ir >= 3)
      rows_want = merge(rows, 0_int64, ir /= 1)
      sent_want = merge(panel + oov, 0_int64, ir >= 3) + rows_want
      ok = ok .and. out%stats%bytes_store == store_want .and. out%stats%bytes_rows == rows_want .and. &
           out%stats%bytes_sent == sent_want
      ok = ok .and. (out%stats%store_fed .eqv. (ir >= 3)) .and. (out%stats%rows_host .eqv. (ir /= 1))
   end subroutine route_bytes

   subroutine route_diff(res, ref, worst_e, worst_u, bitwise)
      !! The largest differences of E(T) and of the unit energies from the reference route
      type(trc_rccsd_triples_vblock_out_t), intent(in) :: res, ref
      real(dp), intent(inout) :: worst_e, worst_u
      logical, intent(inout) :: bitwise

      worst_e = max(worst_e, abs(res%e_t - ref%e_t))
      worst_u = max(worst_u, maxval(abs(res%unit_energies - ref%unit_energies)))
      bitwise = bitwise .and. res%e_t == ref%e_t .and. all(res%unit_energies == ref%unit_energies)
   end subroutine route_diff

   subroutine route_parts(ints, amps, t1_only, store, ir, o, whole, parts, ok_parts, ok_scratch)
      !! For each number of parts: the parts' unit matrices add up bitwise to the one-part matrix, E(T) of the sum is the
      !! one-part E(T) bitwise, and the bytes the parts stage add up to their own ranges'. Then the same on one scratch reused
      !! for the parts, whose cached arrays are overwritten with NaN between runs
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps, t1_only
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: ir, parts(:)
      type(trc_rccsd_triples_vblock_options_t), intent(in) :: o
      type(trc_rccsd_triples_vblock_out_t), intent(in) :: whole
      logical, intent(inout) :: ok_parts, ok_scratch

      type(trc_rccsd_triples_vblock_options_t) :: op
      type(trc_rccsd_triples_vblock_out_t) :: part
      type(trc_rccsd_triples_vblock_scratch_t) :: ts
      type(trc_linalg_t) :: la
      type(error_t) :: status
      real(dp), allocatable :: total(:, :)
      real(dp) :: e, e_sum, nan
      integer, allocatable :: first(:), last(:)
      real(dp), allocatable :: load(:)
      integer :: ip, p, np
      logical :: bytes_ok

      nan = ieee_nan()
      do ip = 1, size(parts)
         np = parts(ip)
         allocate (total(size(whole%unit_energies, 1), size(whole%unit_energies, 2)))
         total = 0.0_dp
         call rccsd_triples_vblock_deal(ints%nv, min(o%virtual_tile, ints%nv), np, first, last, load)
         bytes_ok = .true.
         do p = 1, np
            op = o
            op%parts = np
            op%part = p
            call route_run(ints, amps, t1_only, store, ir, op, part)
            total = total + part%unit_energies
            call route_bytes(ir, o%virtual_tile, ints%no, ints%nv, ints%naux, first(p), last(p), part, bytes_ok)
         end do
         call rccsd_triples_vtile_canonical(ints%no, total, e_sum)
         ok_parts = ok_parts .and. bytes_ok .and. all(total == whole%unit_energies) .and. e_sum == whole%e_t
         deallocate (total)
         ! one scratch for all parts: its cached tiles and slices are poisoned between them, so a range that trusted what
         ! the last one left would read NaN
         call la%init(1)
         allocate (total(size(whole%unit_energies, 1), size(whole%unit_energies, 2)))
         total = 0.0_dp
         op = o
         op%store_fed = ir >= 3
         op%parts = np
         op%part = 1
         call ts%init(ints, op)
         if (ts%status%has_error()) error stop "check_rccsd_triples_vblock: "//ts%status%get_message()
         do p = 1, np
            call ts%select_part(np, p)
            if (ir >= 3) then
               call rccsd_triples_vblock_run_scratch(ints, t1_only, ts, la, e, status, part, store)
            else
               call rccsd_triples_vblock_run_scratch(ints, amps, ts, la, e, status, part)
            end if
            if (status%has_error()) then
               ok_scratch = .false.
               exit
            end if
            total = total + part%unit_energies
            ts%sl = nan
            ts%bp = nan
            ts%rows = nan
            !$acc update device(ts%sl, ts%bp, ts%rows)
         end do
         ok_scratch = ok_scratch .and. all(total == whole%unit_energies)
         call ts%release()
         call la%release()
         deallocate (total)
      end do
   end subroutine route_parts

   function lcg(seed) result(x)
      !! A deterministic number in (-1, 1)
      integer(int64), intent(inout) :: seed
      real(dp) :: x
      seed = mod(seed*1103515245_int64 + 12345_int64, 2147483648_int64)
      x = 2.0_dp*real(seed, dp)/2147483648.0_dp - 1.0_dp
   end function lcg

end module check_rccsd_triples_vblock_suite

program check_rccsd_triples_vblock
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_triples_vblock_suite, only: collect_check_rccsd_triples_vblock, close_comm
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_check_rccsd_triples_vblock, error_unit, stat, parallel=.false.)
   call close_comm()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_triples_vblock
