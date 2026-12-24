module check_cli_efp_suite
   !!
   !! The CLI's `--efp`: the interaction energy of fragments as a user asks for it (app/main.F90 -> trc_run_efp_energy.F90),
   !! read back from its --json summary:
   !!  1. a cluster of two kinds of fragments from the command line, every term against metalquicha's
   !!     (pyscf_refs/efp_energy_water_ammonia.ref);
   !!  2. the same from a TOML file with an [efp] table, whose paths are relative to the file, and its damping;
   !!  3. `--make-efp` and then `--efp` on the file it wrote: metalquicha's water dimer from nothing but a geometry;
   !!  4. `--efp-fit` on a distorted fragment, which is refused without it;
   !!  5. what is refused, with the reason.
   !! Arguments: the terco executable and a scratch path for its --json output. Run from test/.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real
   implicit none
   private
   public :: collect_cli_efp, cli_exe, probe

   character(len=1024) :: cli_exe = "", probe = ""

   integer, parameter :: NT = 6
   character(len=14), parameter :: TERM(NT) = [character(len=14) :: "ELECTROSTATICS", "POLARIZATION", "REPULSION", &
                                               "DISPERSION", "TRANSFER", "TOTAL"]
   character(len=25), parameter :: KEY(NT) = [character(len=25) :: "electrostatic energy", "polarization energy", &
                                              "exchange-repulsion energy", "dispersion energy", "charge-transfer energy", &
                                              "interaction energy"]
   character(len=*), parameter :: MIXED = "efp/water_ammonia.xyz --efp efp/water.efp,efp/ammonia.efp"

contains

   subroutine collect_cli_efp(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("CLI --efp: every term matches metalquicha", test_mixed), &
                  new_unittest("CLI [efp] table of a TOML file", test_toml), &
                  new_unittest("CLI --make-efp, then --efp on its file", test_chain), &
                  new_unittest("CLI --efp-fit accepts a distorted fragment", test_fit), &
                  new_unittest("CLI --efp refusals", test_refusals) &
                  ]
   end subroutine collect_cli_efp

   subroutine run_cli(error, args, suffix, json)
      !! The CLI with `args` must succeed; its summary is read into `json`.
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: args, suffix
      type(json_file), intent(out) :: json
      character(len=:), allocatable :: file
      integer :: rc
      file = trim(probe)//suffix
      call execute_command_line(trim(cli_exe)//" "//args//" --json "//file//" > "//file//".out 2>&1", exitstat=rc)
      call check(error, rc == 0, "the CLI failed (see "//file//".out)")
      if (allocated(error)) return
      call json%initialize()
      call json%load_file(filename=file)
      call check(error,.not. json%failed(), "the JSON does not load")
   end subroutine run_cli

   subroutine against_reference(error, json, name, tol, damped)
      !! Every term; with `damped`, the polarisation against the damped one and no total
      type(error_type), allocatable, intent(out) :: error
      type(json_file), intent(inout) :: json
      character(*), intent(in) :: name
      real(dp), intent(in) :: tol
      logical, intent(in) :: damped
      real(dp) :: want(NT), got, skipped
      integer :: u, k
      logical :: found
      call ref_require("efp_energy_"//name//".ref", u)
      do k = 1, NT
         call ref_read_real(u, trim(TERM(k)), want(k))
      end do
      if (damped) then
         call ref_read_real(u, "DAMPING", skipped)
         call ref_read_real(u, "POLARIZATION_DAMPED", want(2))
         want(NT) = sum(want(:NT - 1))
      end if
      call ref_close(u)
      do k = 1, NT
         if (allocated(error)) return
         call json%get("efp."//trim(KEY(k)), got, found)
         call check(error, found, "the JSON has no efp."//trim(KEY(k)))
         if (.not. allocated(error)) call check(error, got, want(k), thr=tol, message=trim(KEY(k)))
      end do
   end subroutine against_reference

   subroutine test_mixed(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      integer, allocatable :: kinds(:)
      logical :: found
      call run_cli(error, MIXED, "", json)
      if (allocated(error)) return
      call against_reference(error, json, "water_ammonia", 1.0e-10_dp, .false.)
      call json%get("efp.potential of fragment", kinds, found)
      call json%destroy()
      if (allocated(error)) return
      call check(error, found, "the JSON has no efp.potential of fragment")
      if (.not. allocated(error)) call check(error, all(kinds == [1, 2, 1, 2, 1, 1]), "the fragments of the geometry")
   end subroutine test_mixed

   subroutine test_toml(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      call run_cli(error, "efp/water_ammonia.toml", ".toml.json", json)
      if (allocated(error)) return
      call against_reference(error, json, "water_ammonia", 1.0e-10_dp, .true.)
      call json%destroy()
   end subroutine test_toml

   subroutine test_chain(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      character(len=:), allocatable :: file
      integer :: rc
      file = trim(probe)//".water.efp"
      call execute_command_line("head -5 efp/water_dimer.xyz | sed 1s/6/3/ > "//trim(probe)//".xyz && "//trim(cli_exe)//" "// &
                                trim(probe)//".xyz -b basis_sets/6-31gs.json --make-efp --econv 1e-12 --gconv 1e-10 "// &
                                "--make-efp-file "//file//" > "//file//".out 2>&1", exitstat=rc)
      call check(error, rc == 0, "--make-efp failed (see "//file//".out)")
      if (allocated(error)) return
      call run_cli(error, "efp/water_dimer.xyz --efp "//file, ".chain.json", json)
      if (allocated(error)) return
      ! The potential is made anew, so two SCFs and two screening fits differ here: 2e-11 at most on the host.
      call against_reference(error, json, "water_dimer", 1.0e-9_dp, .false.)
      call json%destroy()
   end subroutine test_chain

   subroutine test_fit(error)
      !! One hydrogen of the dimer 0.03 Angstrom off: refused as a rigid fragment, placed with --efp-fit
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp) :: misfit
      logical :: found, fitted
      character(len=:), allocatable :: file
      integer :: rc
      file = trim(probe)//".bent.xyz"
      call execute_command_line("sed 4s/0.7725/0.8025/ efp/water_dimer.xyz > "//file//" && ! "//trim(cli_exe)//" "//file// &
                                " --efp efp/water.efp > "//file//".out 2>&1 && grep -q 'fragment is rigid' "//file//".out", &
                                exitstat=rc)
      call check(error, rc == 0, "a distorted fragment must be refused without --efp-fit (see "//file//".out)")
      if (allocated(error)) return
      call run_cli(error, file//" --efp efp/water.efp --efp-fit", ".fit.json", json)
      if (allocated(error)) return
      call json%get("efp.placed by best fit", fitted, found)
      call check(error, found .and. fitted, "the JSON does not say that the potentials were fitted")
      call json%get("efp.placement misfit", misfit, found)
      call json%destroy()
      if (.not. allocated(error)) call check(error, found .and. misfit > 1.0e-3_dp .and. misfit < 0.05_dp, "placement misfit")
   end subroutine test_fit

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      call refused(MIXED//" --basis sto-3g", "--basis has no meaning here")
      call refused(MIXED//" --riccsd", "--riccsd has no meaning here")
      call refused(MIXED//" --make-efp", "--make-efp has no meaning here")
      call refused(MIXED//" --efp-damping 3", "must be between 0 (none) and 2")
      call refused(MIXED//" --efp-memory 1e-6", "device memory")
      call refused("efp/water_dimer.xyz --efp-damping 0.6", "need --efp")
      call refused("efp/water_dimer.xyz --efp-fit", "need --efp")
      call refused("efp/water_dimer.xyz --efp efp/water.efp,", "empty file name")
      call refused("efp/water_dimer.xyz --efp efp/none.efp", "efp/none.efp")
      call refused("efp/water_dimer.xyz --efp efp/ammonia.efp", "atoms from number 1 on")

   contains

      subroutine refused(args, reason)
         !! The CLI must exit non-zero and print `reason`
         character(*), intent(in) :: args, reason
         character(len=:), allocatable :: file
         character(len=1024) :: line
         logical :: seen
         integer :: rc, u, ios
         if (allocated(error)) return
         file = trim(probe)//".refusal.out"
         call execute_command_line(trim(cli_exe)//" "//args//" > "//file//" 2>&1", exitstat=rc)
         seen = .false.
         open (newunit=u, file=file, status="old", action="read", iostat=ios)
         do while (ios == 0)
            read (u, "(a)", iostat=ios) line
            if (ios == 0) seen = seen .or. index(line, reason) > 0
         end do
         close (u)
         call check(error, rc /= 0 .and. seen, args//": expected a refusal that says '"//reason//"', exit code "// &
                    to_string(rc))
      end subroutine refused

   end subroutine test_refusals

end module check_cli_efp_suite

program check_cli_efp
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_efp_suite, only: collect_cli_efp, cli_exe, probe
   implicit none
   integer :: stat
   call get_command_argument(1, cli_exe)
   call get_command_argument(2, probe)
   stat = 0
   call run_testsuite(collect_cli_efp, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_efp
