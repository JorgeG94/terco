module check_cli_tstore_env_suite
   !!
   !! TERCO_RCCSD_T_STORE=on belongs to the store-fed (T) of `--riccsd-t` alone. The CLI lends one process a
   !! communicator for that call only (run_cc_execute): a context that kept it would send every other run down its
   !! collective path, and `--hessian` would refuse ("more than one rank (trc_set_comm)"). Each run here is made
   !! with the variable on and with it unset; the exit code and the numbers must agree.
   !!
   !! A test-drive suite.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, test_failed, check
   implicit none
   private
   public :: collect_cli_tstore_env, cli_exe, probe_dir

   character(len=:), allocatable :: cli_exe
      !! The terco CLI binary, from the command line.
   character(len=:), allocatable :: probe_dir
      !! A scratch path prefix for the JSON outputs, from the command line.
   real(dp), parameter :: TOL = 1.0e-12_dp

contains

   subroutine collect_cli_tstore_env(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("an SCF is the same with the variable on", test_scf), &
                   new_unittest("--hessian runs and agrees with the variable on", test_hessian)]
   end subroutine collect_cli_tstore_env

   subroutine run_pair(flags, key, rc_off, rc_on, v_off, v_on)
      !! The CLI on water/STO-3G with `flags`, once with the variable unset and once on: exit codes and `key`.
      character(len=*), intent(in) :: flags, key
      integer, intent(out) :: rc_off, rc_on
      real(dp), intent(out) :: v_off, v_on
      character(len=:), allocatable :: cmd, base
      type(json_file) :: json
      logical :: found
      base = trim(cli_exe)//' vib_thermo_water.xyz -b basis_sets/sto-3g.json '//flags//' --silent --json '
      v_off = huge(1.0_dp)
      v_on = huge(1.0_dp)
      cmd = 'env -u TERCO_RCCSD_T_STORE '//base//probe_dir//'_off.json > '//probe_dir//'_off.out 2>&1'
      call execute_command_line(cmd, exitstat=rc_off, wait=.true.)
      cmd = 'env TERCO_RCCSD_T_STORE=on '//base//probe_dir//'_on.json > '//probe_dir//'_on.out 2>&1'
      call execute_command_line(cmd, exitstat=rc_on, wait=.true.)
      if (rc_off == 0) then
         call json%initialize()
         call json%load(filename=probe_dir//'_off.json')
         call json%get(key, v_off, found)
         call json%destroy()
      end if
      if (rc_on == 0) then
         call json%initialize()
         call json%load(filename=probe_dir//'_on.json')
         call json%get(key, v_on, found)
         call json%destroy()
      end if
   end subroutine run_pair

   subroutine test_scf(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: rc_off, rc_on
      real(dp) :: v_off, v_on
      call run_pair('', 'total energy', rc_off, rc_on, v_off, v_on)
      if (rc_off /= 0 .or. rc_on /= 0) then
         call test_failed(error, "exit codes "//to_string(rc_off)//" (unset) and "//to_string(rc_on)//" (on)")
         return
      end if
      call check(error, abs(v_on - v_off) < TOL, "total energy differs by "//to_string(abs(v_on - v_off), "es10.2"))
   end subroutine test_scf

   subroutine test_hessian(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: rc_off, rc_on
      real(dp) :: v_off, v_on
      call run_pair('--hessian --symmetry-number 2', 'thermochemistry.zero_point_energy_hartree', &
                    rc_off, rc_on, v_off, v_on)
      if (rc_off /= 0 .or. rc_on /= 0) then
         call test_failed(error, "exit codes "//to_string(rc_off)//" (unset) and "//to_string(rc_on)//" (on)")
         return
      end if
      call check(error, abs(v_on - v_off) < TOL, "ZPE differs by "//to_string(abs(v_on - v_off), "es10.2"))
   end subroutine test_hessian

end module check_cli_tstore_env_suite

program check_cli_tstore_env
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_tstore_env_suite, only: collect_cli_tstore_env, cli_exe, probe_dir
   implicit none
   character(len=1024) :: arg
   integer :: stat
   call get_command_argument(1, arg)
   cli_exe = trim(arg)
   call get_command_argument(2, arg)
   probe_dir = trim(arg)
   if (len(cli_exe) == 0 .or. len(probe_dir) == 0) then
      write (error_unit, "(a)") "check_cli_tstore_env: usage: check_cli_tstore_env <terco CLI binary> <scratch path prefix>"
      error stop 1
   end if
   stat = 0
   call run_testsuite(collect_cli_tstore_env, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_tstore_env
