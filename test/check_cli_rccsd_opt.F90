module check_cli_rccsd_opt_suite
   !!
   !! `terco ccgrad_water.xyz --riccsd --opt` and `--riccsd-t --opt`: the CLI passes the method on to the optimiser
   !! (a -DTERCO_ENABLE_DLFIND=ON build). check_opt_correlated has the energies and gradients of the steps against
   !! fresh single points; here the point is the command line:
   !!   - the run converges, and the energy the optimiser reports is the JSON's own RI-CCSD (RI-CCSD(T)) total at the
   !!     final geometry, which the run computes again after the optimisation, not the SCF's;
   !!   - the gradient reported there is that total's ("gradient of") and is stationary;
   !!   - the energy fell from the start geometry;
   !!   - the same with --df, whose density fit every step makes twice (for the SCF and for the gradient);
   !!   - a Newton-Raphson search with terco's own Hessian is refused before the SCF.
   !! Water distorted to C1, STO-3G with cc-pVDZ-RIFIT, all electrons correlated.
   !! Arguments: the terco executable and a scratch directory. A test-drive suite.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_cli_rccsd_opt, cli_exe, work_dir

   character(len=:), allocatable :: cli_exe, work_dir
   real(dp), parameter :: GTOL = 1.0e-5_dp
   real(dp), parameter :: E_TOL = 1.0e-9_dp
   !! The optimiser's last energy against the run's own at the same geometry, where the SCF and the RI-CCSD run again
   !! (converged to 1e-12 and 1e-10 Eh). Measured: no difference in the printed digits (gfortran 15 host build).

contains

   subroutine collect_cli_rccsd_opt(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("--riccsd --opt optimises the RI-CCSD total", test_ccsd), &
                  new_unittest("--riccsd-t --opt optimises the RI-CCSD(T) total", test_ccsd_t), &
                  new_unittest("--riccsd-t --df --opt optimises it on a density-fitted SCF", test_ccsd_t_df), &
                  new_unittest("--riccsd --opt with terco's own Hessian is refused", test_hessian_refused) &
                  ]
   end subroutine collect_cli_rccsd_opt

   subroutine run(options, name, rc)
      !! The CLI in the scratch directory (it writes its xyz files to its working directory), into `name`.json/.out
      character(len=*), intent(in) :: options, name
      integer, intent(out) :: rc
      call execute_command_line('mkdir -p '//work_dir//'/basis_sets && cp -f ccgrad_water.xyz '//work_dir// &
                                ' && cp -f basis_sets/sto-3g.json basis_sets/cc-pvdz-rifit.json '//work_dir// &
                                '/basis_sets', exitstat=rc, wait=.true.)
      if (rc /= 0) return
      call execute_command_line('cd '//work_dir//' && rm -f '//name//'.json && '//cli_exe//' ccgrad_water.xyz '// &
                                '-b basis_sets/sto-3g.json --aux basis_sets/cc-pvdz-rifit.json --frozen 0 '// &
                                '--econv 1e-12 --gconv 1e-9 --cc-econv 1e-10 --cc-tconv 1e-8 '//options// &
                                ' --json '//name//'.json > '//name//'.out 2>&1', exitstat=rc, wait=.true.)
   end subroutine run

   subroutine test_ccsd(error)
      type(error_type), allocatable, intent(out) :: error
      call optimise(error, '--riccsd', 'ccsd', "ri-ccsd total energy", "scf energy + ri-ccsd correlation")
   end subroutine test_ccsd

   subroutine test_ccsd_t(error)
      type(error_type), allocatable, intent(out) :: error
      call optimise(error, '--riccsd-t', 'ccsd_t', "ri-ccsd triples total energy", "scf energy + ri-ccsd(t) correlation")
   end subroutine test_ccsd_t

   subroutine test_ccsd_t_df(error)
      type(error_type), allocatable, intent(out) :: error
      call optimise(error, '--riccsd-t --df', 'ccsd_t_df', "ri-ccsd triples total energy", &
                    "scf energy + ri-ccsd(t) correlation")
   end subroutine test_ccsd_t_df

   subroutine optimise(error, method, name, energy_key, gradient_of)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: method, name, energy_key, gradient_of
      type(json_file) :: json
      real(dp) :: e_opt, e_total, gmax
      real(dp), allocatable :: trajectory(:)
      character(len=:), allocatable :: of
      logical :: converged, found
      integer :: rc

      call run(method//' --opt --opt-gtol 1e-5', name, rc)
      call check(error, rc == 0, "terco "//method//" --opt failed, exit code "//to_string(rc)//" (see "//name//".out)")
      if (allocated(error)) return
      call json%initialize()
      call json%load(filename=work_dir//'/'//name//'.json')
      call check(error, .not. json%failed(), "cannot read "//name//".json")
      if (allocated(error)) return
      call json%get('optimization.converged', converged, found)
      call check(error, found .and. converged, "the optimisation did not converge")
      if (.not. allocated(error)) then
         call json%get('optimization.final_energy', e_opt, found)
         call check(error, found, "no optimization.final_energy")
      end if
      if (.not. allocated(error)) then
         call json%get(energy_key, e_total, found)
         call check(error, found, "no '"//energy_key//"' in the JSON")
      end if
      if (.not. allocated(error)) then
         call json%get('optimization.trajectory_energies', trajectory, found)
         call check(error, found, "no trajectory energies")
      end if
      if (.not. allocated(error)) then
         ! The last frame is what DL-FIND was given; final_energy is read back after the optimisation.
         call check(error, max(abs(e_opt - e_total), abs(trajectory(size(trajectory)) - e_total)) < E_TOL, &
                    "the optimiser's energy is not the "//energy_key//": "// &
                    to_string(trajectory(size(trajectory)), "f18.12")//" against "//to_string(e_total, "f18.12"))
      end if
      if (.not. allocated(error)) then
         call check(error, trajectory(1) - e_total > 1.0e-4_dp, "the energy did not fall from the start geometry")
      end if
      if (.not. allocated(error)) then
         call json%get('gradient of', of, found)
         if (.not. found) of = ""
         call check(error, of == gradient_of, "the final gradient is of '"//of//"', not of '"//gradient_of//"'")
      end if
      if (.not. allocated(error)) then
         call json%get('gradient max', gmax, found)
         ! a per-atom norm, so up to sqrt(3) times the largest component
         call check(error, found .and. gmax < 2.0_dp*GTOL, "the gradient at the final geometry is "// &
                    to_string(gmax, "es10.2"))
      end if
      call json%destroy()
   end subroutine optimise

   subroutine test_hessian_refused(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: rc
      call run('--riccsd --opt --opt-algorithm nr --opt-init-hessian terco', 'nr', rc)
      call check(error, rc /= 0, "--riccsd --opt --opt-algorithm nr with terco's own Hessian was not refused")
      if (allocated(error)) return
      call execute_command_line('grep -q "not implemented for RI-CCSD" '//work_dir//'/nr.out', exitstat=rc, wait=.true.)
      call check(error, rc == 0, "the refusal does not say why (nr.out)")
   end subroutine test_hessian_refused

end module check_cli_rccsd_opt_suite

program check_cli_rccsd_opt
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_rccsd_opt_suite, only: collect_cli_rccsd_opt, cli_exe, work_dir
   implicit none
   character(len=1024) :: arg
   integer :: stat
   if (command_argument_count() < 2) error stop "usage: check_cli_rccsd_opt <terco> <work dir>"
   call get_command_argument(1, arg)
   cli_exe = trim(arg)
   call get_command_argument(2, arg)
   work_dir = trim(arg)
   stat = 0
   call run_testsuite(collect_cli_rccsd_opt, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_rccsd_opt
