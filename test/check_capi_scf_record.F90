module check_capi_scf_record_suite
   !! The SCF record of the C ABI (trc_scf_history_size, trc_scf_events, trc_diagnostics, trc_nelec_grid) on one
   !! handle that runs an SCF and then loads another from a file: the loaded result ran no iterations, so it
   !! reports an empty table, no events and no counters (the run before it must not show through). The grid's
   !! electron count is the one thing the file stores, so a loaded result reports what the saved run integrated.
   !! Argument: the path of the save file, in the build tree (CMake passes one), not the source tree ctest runs in.
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_char
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_test_basis, only: read_xyz
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_method, &
                               trc_set_convergence, trc_run_scf, trc_save_scf, trc_load_scf, trc_nelec_grid, &
                               trc_scf_history_size, trc_scf_events, trc_diagnostics, trc_set_force_cartesian, trc_run_polarizability, &
                               trc_polarizability, TRC_OK, TRC_SCF_NEVENTS, &
                               TRC_NDIAGNOSTICS
   implicit none
   private
   public :: collect_capi_scf_record, save_file

   character(len=:), allocatable :: save_file
      !! Where the SCF is saved and loaded from, from the command line.

contains

   subroutine collect_capi_scf_record(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("run then load on one handle: the loaded result has no table, events or counters", &
                                test_run_then_load)]
   end subroutine collect_capi_scf_record

   subroutine test_run_then_load(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer :: natm, u, ios
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)
      integer(c_int) :: rc, nrows, events(TRC_SCF_NEVENTS), diag(TRC_NDIAGNOSTICS)
      real(c_double) :: nel_run, nel_loaded, alpha_run(9), alpha_loaded(9)
      call read_xyz('water.xyz', natm, zint, at_r)
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, int(natm, c_int), real(zint, c_double), reshape(at_r, [3*natm]), &
                                              0_c_int, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_force_cartesian(h, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, 'basis_sets/6-31g.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_method(h, 'pbe'//c_null_char, 2_c_int)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-8_c_double, 1.0e-6_c_double, 100_c_int, 10_c_int)
      call check(error, rc == TRC_OK, "setup failed, status "//to_string(int(rc)))
      if (allocated(error)) return
      rc = trc_run_scf(h)
      call check(error, rc == TRC_OK, "the SCF failed, status "//to_string(int(rc)))
      if (allocated(error)) return
      rc = trc_scf_history_size(h, nrows)
      call check(error, rc == TRC_OK .and. nrows > 0, "the run has no iteration table")
      if (allocated(error)) return
      rc = trc_diagnostics(h, diag)
      call check(error, rc == TRC_OK .and. diag(1) > 0 .and. diag(7) > 0, "the run has no grid or Fock builds")
      if (allocated(error)) return
      rc = trc_nelec_grid(h, nel_run)
      call check(error, rc == TRC_OK .and. abs(nel_run - 10.0_c_double) < 1.0e-3_c_double, "the grid does not hold ten electrons")
      if (allocated(error)) return
      rc = trc_run_polarizability(h)
      if (rc == TRC_OK) rc = trc_polarizability(h, alpha_run)
      call check(error, rc == TRC_OK, "the polarizability of the run failed, status "//to_string(int(rc)))
      if (allocated(error)) return
      rc = trc_save_scf(h, save_file//c_null_char)
      if (rc == TRC_OK) rc = trc_load_scf(h, save_file//c_null_char)
      call check(error, rc == TRC_OK, "save and load failed, status "//to_string(int(rc)))
      if (.not. allocated(error)) then
         rc = trc_scf_history_size(h, nrows)
         call check(error, rc == TRC_OK .and. nrows == 0, "a loaded result reports "//to_string(int(nrows))//" table rows")
      end if
      if (.not. allocated(error)) then
         rc = trc_scf_events(h, events)
         call check(error, rc == TRC_OK .and. all(events == 0), "a loaded result reports the earlier run's events")
      end if
      if (.not. allocated(error)) then
         rc = trc_diagnostics(h, diag)
         call check(error, rc == TRC_OK .and. all(diag == 0), "a loaded result reports the earlier run's counters")
      end if
      if (.not. allocated(error)) then
         rc = trc_nelec_grid(h, nel_loaded)
         call check(error, rc == TRC_OK .and. abs(nel_loaded - nel_run) < 1.0e-12_c_double, &
                    "the loaded result does not carry the electron count the file stores")
      end if
      ! CPKS over a loaded Kohn-Sham result regenerates the grid from the settings: the same tensor as after the run
      if (.not. allocated(error)) then
         rc = trc_run_polarizability(h)
         if (rc == TRC_OK) rc = trc_polarizability(h, alpha_loaded)
         call check(error, rc == TRC_OK, "the polarizability after the load failed, status "//to_string(int(rc)))
      end if
      if (.not. allocated(error)) call check(error, maxval(abs(alpha_loaded - alpha_run)) < 1.0e-6_c_double, &
                                             "the polarizability after the load differs from the run's")
      rc = trc_destroy(h)
      open (newunit=u, file=save_file, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
   end subroutine test_run_then_load

end module check_capi_scf_record_suite

program check_capi_scf_record
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_capi_scf_record_suite, only: collect_capi_scf_record, save_file
   implicit none
   character(len=1024) :: arg
   integer :: stat
   call get_command_argument(1, arg); save_file = trim(arg)
   if (len(save_file) == 0) then
      write (error_unit, "(a)") "check_capi_scf_record: usage: check_capi_scf_record <save file>"
      error stop 1
   end if
   stat = 0
   call run_testsuite(collect_capi_scf_record, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_capi_scf_record
