module check_capi_makefp_suite
   !!
   !! The C ABI's fragment potential, called through the generated interface module (include/trc_c_interfaces.f90):
   !! trc_set_makefp, trc_check_makefp, trc_run_makefp and the trc_makefp_* getters.
   !!  1. water in a general orientation, cc-pVDZ Cartesian, exact and density-fitted, against metalquicha's potential,
   !!     every field (makefp_reference.F90), the coefficients with TRC_AO_NORM_UNIT;
   !!  2. two fragments one after the other in one context give, bit for bit on the host, what a context of its own
   !!     gives each;
   !!  3. state: nothing before the run, a new SCF or setting drops the potential, too small a buffer is refused and
   !!     left alone, the settings reach the run, the stage times are listed, trc_run_polarizability before it (which
   !!     releases the SCF's integral engine) changes nothing;
   !!  4. the refusals of trc_check_makefp, each by name and before an SCF.
   !! Run from test/.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_char, c_char, c_null_ptr
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use trc_test_basis, only: read_xyz
   use makefp_reference, only: makefp_fields_t, compare_makefp, largest_difference
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_method, &
                               trc_set_convergence, trc_set_force_cartesian, trc_set_jkfit_json, trc_set_df, &
                               trc_set_ao_norm, trc_set_symmetry, trc_run_scf, trc_run_polarizability, trc_energy, &
                               trc_message, trc_mo_coefficients, trc_mo_energies, trc_timing, trc_timing_count, &
                               trc_set_makefp, trc_set_makefp_response, trc_set_makefp_multipoles, &
                               trc_set_makefp_shift, &
                               trc_check_makefp, trc_run_makefp, trc_makefp_dimensions, &
                               trc_makefp_points, trc_makefp_multipoles, trc_makefp_screening, trc_makefp_orbitals, &
                               trc_makefp_polarizabilities, trc_makefp_quadrupole_tensors, TRC_TIMING_NAME_MAX, &
                               TRC_AO_NORM_UNIT, TRC_OK, TRC_ERR_UNSUPPORTED, TRC_ERR_BADARG, TRC_ERR_STATE, &
                               TRC_ERR_NULL, TRC_ABI_MINOR
   implicit none
   private
   public :: collect_capi_makefp

   character(len=*), parameter :: BASIS = "basis_sets/cc-pvdz.json"
   character(len=*), parameter :: JKFIT = "basis_sets/def2-universal-jkfit.json"

contains

   subroutine collect_capi_makefp(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("water, exact, vs metalquicha's potential", test_exact), &
                  new_unittest("water, density-fitted, vs metalquicha's potential", test_fitted), &
                  new_unittest("two fragments in one context", test_two_fragments), &
                  new_unittest("state, buffers, settings, times", test_state), &
                  new_unittest("refusals", test_refusals) &
                  ]
   end subroutine collect_capi_makefp

   function message_of(handle) result(text)
      type(c_ptr), intent(in) :: handle
      character(len=:), allocatable :: text
      character(kind=c_char) :: buffer(512)
      integer(c_int) :: rc
      integer :: i
      text = ""
      rc = trc_message(handle, buffer, int(size(buffer), c_int))
      do i = 1, size(buffer)
         if (buffer(i) == c_null_char) exit
         text = text//buffer(i)
      end do
   end function message_of

   function set_fragment(handle, xyz, functional) result(rc)
      !! A closed-shell molecule of a file with its Cartesian basis and the references' convergence
      type(c_ptr), intent(in) :: handle
      character(len=*), intent(in) :: xyz
      character(len=*), intent(in), optional :: functional
      integer(c_int) :: rc
      integer :: natm
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :)
      call read_xyz(xyz, natm, z, r)
      rc = trc_set_molecule(handle, int(natm, c_int), real(z, c_double), reshape(r, [3*natm]), 0_c_int, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_force_cartesian(handle, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(handle, BASIS//c_null_char)
      if (present(functional)) then
         if (rc == TRC_OK) rc = trc_set_method(handle, functional//c_null_char, 0_c_int)
      end if
      if (rc == TRC_OK) rc = trc_set_convergence(handle, 1.0e-12_c_double, 1.0e-10_c_double, 200_c_int, 10_c_int)
   end function set_fragment

   subroutine read_potential(error, handle, got)
      !! Every getter, into `got`
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr), intent(in) :: handle
      type(makefp_fields_t), intent(out) :: got
      real(dp), allocatable :: frequency(:), weight(:)
      integer(c_int), allocatable :: atoms(:)
      real(dp) :: rms(2)
      integer(c_int) :: rc, k, n, ncore, nocc, nao, nf, quadrupole, fitted(2)
      rc = trc_makefp_dimensions(handle, k, n, ncore, nocc, nao, nf, quadrupole)
      call check(error, rc == TRC_OK .and. nocc == n + ncore, "trc_makefp_dimensions")
      if (allocated(error)) return
      got%npoint = int(k)
      got%nlmo = int(n)
      got%nocc = int(nocc)
      got%nao = int(nao)
      got%nfreq = int(nf)
      allocate (got%points(3*k), atoms(2*k), got%mass(k), got%nuclear(k), got%electronic(k), got%dipole(3*k), &
                got%quadrupole(6*k), got%octupole(10*k), got%screen2(k), got%screen(k), got%centroid(3*n), &
                got%orbitals(nao*n), got%fock(n*n), got%canonical(nao*nao), got%energies(nao), frequency(nf), weight(nf), &
                got%static_pol(9*n), got%dynamic_pol(9*n*nf), got%dipquad(27*n*nf), got%quadquad(81*n*nf))
      rc = trc_makefp_points(handle, k, got%points, atoms, got%mass, got%nuclear)
      if (rc == TRC_OK) rc = trc_makefp_multipoles(handle, k, got%electronic, got%dipole, got%quadrupole, got%octupole)
      if (rc == TRC_OK) rc = trc_makefp_screening(handle, k, got%screen2, got%screen, rms, fitted)
      if (rc == TRC_OK) rc = trc_makefp_orbitals(handle, nao, n, got%centroid, got%orbitals, got%fock)
      if (rc == TRC_OK) rc = trc_makefp_polarizabilities(handle, n, nf, frequency, weight, got%static_pol, got%dynamic_pol)
      if (rc == TRC_OK .and. quadrupole /= 0) then
         rc = trc_makefp_quadrupole_tensors(handle, n, nf, got%dipquad, got%quadquad)
      end if
      if (rc == TRC_OK) rc = trc_mo_coefficients(handle, got%canonical)
      if (rc == TRC_OK) rc = trc_mo_energies(handle, got%energies)
      if (rc == TRC_OK) rc = trc_energy(handle, got%energy)
      call check(error, rc == TRC_OK, "reading the potential: "//message_of(handle))
      if (allocated(error)) return
      call check(error, all(atoms(2:6:2) == 0) .and. all(atoms(1:5:2) == [1, 2, 3]) .and. &
                 all(atoms(7:) == [2, 1, 3, 1]), "the points name the atoms, then the bonds")
      if (allocated(error)) return
      call check(error, all(frequency(2:) > frequency(:nf - 1)) .and. all(weight > 0.0_dp) .and. all(rms > 0.0_dp), &
                 "ascending frequencies, positive weights and misfits")
   end subroutine read_potential

   subroutine against_reference(error, fitted, reference)
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: fitted
      character(len=*), intent(in) :: reference
      type(c_ptr) :: handle
      type(makefp_fields_t) :: got
      type(trc_basis_t) :: bas
      type(error_t) :: err
      integer(c_int) :: rc
      integer :: natm
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :)
      rc = trc_create(handle)
      if (rc == TRC_OK) rc = set_fragment(handle, "water_rot.xyz")
      if (rc == TRC_OK) rc = trc_set_ao_norm(handle, TRC_AO_NORM_UNIT)
      if (fitted .and. rc == TRC_OK) then
         rc = trc_set_jkfit_json(handle, JKFIT//c_null_char)
         if (rc == TRC_OK) rc = trc_set_df(handle, 1_c_int)
      end if
      if (rc == TRC_OK) rc = trc_check_makefp(handle)
      if (rc == TRC_OK) rc = trc_run_scf(handle)
      if (rc == TRC_OK) rc = trc_run_makefp(handle)
      call check(error, rc == TRC_OK, "status "//to_string(int(rc))//": "//message_of(handle))
      if (.not. allocated(error)) call read_potential(error, handle, got)
      rc = trc_destroy(handle)
      if (allocated(error)) return
      call read_xyz("water_rot.xyz", natm, z, r)
      call trc_basis_from_json(BASIS, natm, z, r, bas, err, force_cart=.true.)
      call check(error,.not. err%has_error(), "the basis")
      if (allocated(error)) return
      call compare_makefp(error, reference, got, bas%sh_l(1:bas%nshell))
   end subroutine against_reference

   subroutine test_exact(error)
      type(error_type), allocatable, intent(out) :: error
      call against_reference(error, .false., "makefp_water_rot_cc-pvdz_exact.ref")
   end subroutine test_exact

   subroutine test_fitted(error)
      type(error_type), allocatable, intent(out) :: error
      call against_reference(error, .true., "makefp_water_rot_cc-pvdz_df.ref")
   end subroutine test_fitted

   subroutine one_fragment(error, handle, xyz, got)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr), intent(in) :: handle
      character(len=*), intent(in) :: xyz
      type(makefp_fields_t), intent(out) :: got
      integer(c_int) :: rc
      rc = set_fragment(handle, xyz)
      if (rc == TRC_OK) rc = trc_run_scf(handle)
      if (rc == TRC_OK) rc = trc_run_makefp(handle)
      call check(error, rc == TRC_OK, xyz//": "//message_of(handle))
      if (.not. allocated(error)) call read_potential(error, handle, got)
   end subroutine one_fragment

   subroutine test_two_fragments(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=16), parameter :: XYZ(3) = [character(len=16) :: "water_rot.xyz", "water.xyz", "water_rot.xyz"]
      type(c_ptr) :: shared, own
      type(makefp_fields_t) :: in_shared, alone
      integer(c_int) :: rc
      integer :: k
      real(dp) :: worst
      rc = trc_create(shared)
      call check(error, rc == TRC_OK, "trc_create")
      if (allocated(error)) return
      worst = 0.0_dp
      do k = 1, 3
         call one_fragment(error, shared, trim(XYZ(k)), in_shared)
         if (allocated(error)) exit
         rc = trc_create(own)
         call one_fragment(error, own, trim(XYZ(k)), alone)
         rc = trc_destroy(own)
         if (allocated(error)) exit
         worst = max(worst, largest_difference(in_shared%octupole, alone%octupole), &
                     largest_difference(in_shared%screen2, alone%screen2), &
                     largest_difference(in_shared%orbitals, alone%orbitals), &
                     largest_difference(in_shared%dynamic_pol, alone%dynamic_pol), &
                     largest_difference(in_shared%quadquad, alone%quadquad))
      end do
      rc = trc_destroy(shared)
      if (allocated(error)) return
      call global_logger%info("two fragments in one context: largest difference "//to_string(worst, "es8.1"))
      ! A device adds up in another order from run to run; the host does not.
      call check(error, worst < 1.0e-9_dp, "largest difference "//to_string(worst, "es10.2"))
   end subroutine test_two_fragments

   subroutine test_state(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      type(makefp_fields_t) :: first, second
      real(dp) :: x(500), y(5), q(5)
      integer(c_int) :: rc, k, n, ncore, nocc, nao, nf, quadrupole, atoms(10)
      real(dp) :: total

      call check(error, TRC_ABI_MINOR >= 43, "the interface has the entries")
      if (allocated(error)) return
      rc = trc_makefp_dimensions(c_null_ptr, k, n, ncore, nocc, nao, nf, quadrupole)
      call check(error, rc == TRC_ERR_NULL .and. trc_run_makefp(c_null_ptr) == TRC_ERR_NULL, "a null handle")
      if (allocated(error)) return
      rc = trc_create(handle)
      rc = trc_check_makefp(handle)
      call check(error, rc == TRC_ERR_STATE, "trc_check_makefp without a molecule")
      if (.not. allocated(error)) then
         rc = set_fragment(handle, "water_rot.xyz")
         call check(error, trc_run_makefp(handle) == TRC_ERR_STATE, "no SCF yet")
      end if
      if (.not. allocated(error)) then
         call check(error, trc_makefp_points(handle, 5_c_int, x, atoms, y, q) == TRC_ERR_STATE, "no potential yet")
      end if
      if (.not. allocated(error)) then
         rc = trc_run_scf(handle)
         if (rc == TRC_OK) rc = trc_run_makefp(handle)
         call check(error, rc == TRC_OK, message_of(handle))
      end if
      if (.not. allocated(error)) call read_potential(error, handle, first)
      if (.not. allocated(error)) then
         x = -7.0_dp
         rc = trc_makefp_points(handle, 4_c_int, x, atoms, y, q)
         call check(error, rc == TRC_ERR_BADARG .and. all(abs(x + 7.0_dp) <= 0.0_dp) .and. &
                    index(message_of(handle), "hold 4 expansion points, the potential has 5") > 0, &
                    "too small a buffer: "//message_of(handle))
      end if
      if (.not. allocated(error)) then
         rc = trc_makefp_orbitals(handle, 24_c_int, 4_c_int, x, x, x)
         call check(error, rc == TRC_ERR_BADARG, "a wrong nao")
      end if
      if (.not. allocated(error)) then
         total = seconds_of(handle, "makefp.total")
         call check(error, total > 0.0_dp .and. seconds_of(handle, "makefp.stage.screening") > 0.0_dp .and. &
                    total >= seconds_of(handle, "makefp.stage.response"), "trc_timing lists the stages")
      end if

      ! The polarizability releases the engine the SCF left behind; the potential then makes its own.
      if (.not. allocated(error)) then
         rc = trc_run_polarizability(handle)
         if (rc == TRC_OK) rc = trc_run_makefp(handle)
         call check(error, rc == TRC_OK, "after trc_run_polarizability: "//message_of(handle))
      end if
      if (.not. allocated(error)) call read_potential(error, handle, second)
      if (.not. allocated(error)) then
         call check(error, largest_difference(first%quadquad, second%quadquad) < 1.0e-9_dp, "after trc_run_polarizability")
      end if

      if (.not. allocated(error)) then
         rc = trc_set_makefp(handle, -1_c_int, 0_c_int, 0.0_c_double, 0_c_int, 0.0_c_double)
         call check(error, rc == TRC_OK .and. &
                    trc_makefp_dimensions(handle, k, n, ncore, nocc, nao, nf, quadrupole) == TRC_ERR_STATE, &
                    "a new setting drops the potential")
      end if
      if (.not. allocated(error)) then
         rc = trc_run_makefp(handle)
         if (rc == TRC_OK) rc = trc_makefp_dimensions(handle, k, n, ncore, nocc, nao, nf, quadrupole)
         call check(error, rc == TRC_OK .and. quadrupole == 0 .and. &
                    trc_makefp_quadrupole_tensors(handle, n, nf, x, x) == TRC_ERR_STATE, "dipole tensors only")
      end if
      if (.not. allocated(error)) then
         rc = trc_set_makefp(handle, 0_c_int, 1_c_int, 0.0_c_double, 0_c_int, 0.0_c_double)
         if (rc == TRC_OK) rc = trc_run_makefp(handle)
         if (rc == TRC_OK) rc = trc_makefp_dimensions(handle, k, n, ncore, nocc, nao, nf, quadrupole)
         call check(error, rc == TRC_OK .and. n == 5 .and. ncore == 0 .and. quadrupole == 1, "no core orbital left out")
      end if
      if (.not. allocated(error)) then
         rc = trc_set_makefp_multipoles(handle, 0.35_c_double)
         call check(error, rc == TRC_OK .and. &
                    trc_makefp_dimensions(handle, k, n, ncore, nocc, nao, nf, quadrupole) == TRC_ERR_STATE, &
                    "a new diffuse switch drops the potential")
         rc = trc_run_makefp(handle)
      end if
      if (.not. allocated(error)) call check(error, rc == TRC_OK, "split multipoles: "//message_of(handle))
      if (.not. allocated(error)) call read_potential(error, handle, second)
      if (.not. allocated(error)) then
         call check(error, largest_difference(first%electronic, second%electronic) > 1.0e-3_dp .and. &
                    abs(sum(second%electronic) + 10.0_dp) < 1.0e-9_dp, "split multipoles: other charges, the same sum")
      end if
      if (.not. allocated(error)) then
         rc = trc_run_scf(handle)
         call check(error, trc_makefp_dimensions(handle, k, n, ncore, nocc, nao, nf, quadrupole) == TRC_ERR_STATE, &
                    "a new SCF drops the potential")
      end if
      rc = trc_destroy(handle)
   end subroutine test_state

   function seconds_of(handle, name) result(seconds)
      !! One entry of trc_timing, or -1
      type(c_ptr), intent(in) :: handle
      character(len=*), intent(in) :: name
      real(dp) :: seconds, value
      character(kind=c_char) :: buffer(TRC_TIMING_NAME_MAX)
      character(len=TRC_TIMING_NAME_MAX) :: text
      integer(c_int) :: rc, n, i
      integer :: k
      seconds = -1.0_dp
      rc = trc_timing_count(handle, n)
      do i = 0, n - 1
         rc = trc_timing(handle, i, buffer, TRC_TIMING_NAME_MAX, value)
         text = ""
         do k = 1, size(buffer)
            if (buffer(k) == c_null_char) exit
            text(k:k) = buffer(k)
         end do
         if (trim(text) == name) seconds = value
      end do
   end function seconds_of

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      real(c_double), parameter :: HI(6) = [0.0_c_double, 0.0_c_double, 0.0_c_double, 0.0_c_double, 0.0_c_double, &
                                            3.0407_c_double]
      integer(c_int) :: rc

      rc = trc_create(handle)
      rc = set_fragment(handle, "water.xyz", "pbe")
      call refused("Kohn-Sham response (pbe)")
      rc = trc_set_method(handle, c_null_char, 0_c_int)
      rc = trc_set_symmetry(handle, "c2v"//c_null_char, 0.0_c_double)
      call refused("symmetry")
      rc = trc_set_symmetry(handle, "off"//c_null_char, 0.0_c_double)
      if (.not. allocated(error)) call check(error, trc_check_makefp(handle) == TRC_OK, message_of(handle))
      rc = trc_set_makefp(handle, 5_c_int, 1_c_int, 0.0_c_double, 0_c_int, 0.0_c_double)
      call refused("no valence orbital")
      rc = trc_set_makefp(handle, -1_c_int, 1_c_int, 0.0_c_double, 0_c_int, 1.0e-4_c_double)
      call refused("the iterative response")
      rc = trc_set_makefp_response(handle, 1_c_int, 0.0_c_double, 0_c_int)
      call refused("the dense response")
      if (.not. allocated(error)) then
         call check(error, trc_set_makefp(handle, -2_c_int, 1_c_int, 0.0_c_double, 0_c_int, 0.0_c_double) == TRC_ERR_BADARG &
                    .and. trc_set_makefp(handle, -1_c_int, 1_c_int, -0.7_c_double, 0_c_int, 0.0_c_double) == TRC_ERR_BADARG &
                    .and. trc_set_makefp(handle, -1_c_int, 1_c_int, 0.0_c_double, -1_c_int, 0.0_c_double) == TRC_ERR_BADARG, &
                    "settings out of range")
      end if
      if (.not. allocated(error)) then
         call check(error, trc_set_makefp_response(handle, 3_c_int, 0.0_c_double, 0_c_int) == TRC_ERR_BADARG &
                    .and. trc_set_makefp_response(handle, 0_c_int, 1.0_c_double, 0_c_int) == TRC_ERR_BADARG &
                    .and. trc_set_makefp_response(handle, 0_c_int, 0.0_c_double, -1_c_int) == TRC_ERR_BADARG, &
                    "response settings out of range")
      end if
      if (.not. allocated(error)) then
         call check(error, trc_set_makefp_multipoles(handle, -0.35_c_double) == TRC_ERR_BADARG &
                    .and. trc_set_makefp_multipoles(handle, 101.0_c_double) == TRC_ERR_BADARG .and. &
                    trc_set_makefp_shift(handle, 2_c_int) == TRC_ERR_BADARG, "diffuse switch or shift out of range")
      end if
      rc = trc_destroy(handle)

      rc = trc_create(handle)
      rc = trc_set_molecule(handle, 1_c_int, [8.0_c_double], [0.0_c_double, 0.0_c_double, 0.0_c_double], 0_c_int, 3_c_int)
      rc = trc_set_force_cartesian(handle, 1_c_int)
      rc = trc_set_basis_json(handle, BASIS//c_null_char)
      call refused("closed-shell")
      rc = trc_destroy(handle)

      rc = trc_create(handle)
      rc = trc_set_molecule(handle, 1_c_int, [10.0_c_double], [0.0_c_double, 0.0_c_double, 0.0_c_double], 0_c_int, 1_c_int)
      rc = trc_set_basis_json(handle, "basis_sets/cc-pvdz.json"//c_null_char)
      call refused("Cartesian basis")
      rc = trc_destroy(handle)

      rc = trc_create(handle)
      rc = trc_set_molecule(handle, 2_c_int, [1.0_c_double, 53.0_c_double], HI, 0_c_int, 1_c_int)
      rc = trc_set_force_cartesian(handle, 1_c_int)
      rc = trc_set_basis_json(handle, "basis_sets/def2-svp.json"//c_null_char)
      call refused("effective core potentials")
      rc = trc_destroy(handle)

   contains

      subroutine refused(part)
         character(len=*), intent(in) :: part
         if (allocated(error)) return
         rc = trc_check_makefp(handle)
         call check(error, rc == TRC_ERR_UNSUPPORTED .and. index(message_of(handle), part) > 0, "expected a refusal that "// &
                    "names '"//part//"', status "//to_string(int(rc))//": "//message_of(handle))
      end subroutine refused

   end subroutine test_refusals

end module check_capi_makefp_suite

program check_capi_makefp
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_capi_makefp_suite, only: collect_capi_makefp
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_capi_makefp, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_capi_makefp
