module check_cli_makefp_suite
   !!
   !! The CLI's `--make-efp`: the whole path a user runs (app/main.F90 -> trc_set_makefp, trc_run_scf, trc_run_makefp),
   !! read back from its --json summary:
   !!  1. every field of water's potential, exact, against metalquicha's (makefp_reference.F90);
   !!  2. the same with --df, from a TOML file with a [makefp] table;
   !!  3. the options reach the run, and the JSON lists the stage times;
   !!  4. what is refused, with the reason, before the SCF, and --make-efp-* without --make-efp.
   !! Arguments: the terco executable and a scratch path for its --json output. Run from test/.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use trc_test_basis, only: read_xyz
   use makefp_reference, only: makefp_fields_t, compare_makefp, components_to_unit
   implicit none
   private
   public :: collect_cli_makefp, cli_exe, probe

   character(len=1024) :: cli_exe = "", probe = ""

contains

   subroutine collect_cli_makefp(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("CLI --make-efp: every number matches metalquicha's potential", test_exact), &
                  new_unittest("CLI [makefp] table of a TOML file, density-fitted", test_toml), &
                  new_unittest("CLI --make-efp-* reach the run, stage times", test_options), &
                  new_unittest("CLI --make-efp alone: Cartesian and tightly converged", test_alone), &
                  new_unittest("CLI --make-efp refusals, before the SCF", test_refusals) &
                  ]
   end subroutine collect_cli_makefp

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

   subroutine read_potential(error, json, got)
      type(error_type), allocatable, intent(out) :: error
      type(json_file), intent(inout) :: json
      type(makefp_fields_t), intent(out) :: got
      logical :: found
      call json%get("scf energy", got%energy, found)
      call json%get("makefp.expansion points", got%npoint, found)
      call json%get("makefp.localised orbitals", got%nlmo, found)
      call json%get("makefp.occupied orbitals", got%nocc, found)
      call json%get("makefp.basis functions", got%nao, found)
      call json%get("makefp.frequencies", got%nfreq, found)
      call field("multipoles.points", got%points)
      call field("multipoles.masses", got%mass)
      call field("multipoles.nuclear charges", got%nuclear)
      call field("multipoles.electronic charges", got%electronic)
      call field("multipoles.dipoles", got%dipole)
      call field("multipoles.quadrupoles", got%quadrupole)
      call field("multipoles.octupoles", got%octupole)
      call field("screening.screen2", got%screen2)
      call field("screening.screen", got%screen)
      call field("orbitals.centroids", got%centroid)
      call field("orbitals.coefficients", got%orbitals)
      call field("orbitals.fock matrix", got%fock)
      call field("orbitals.canonical coefficients", got%canonical)
      call field("orbitals.canonical energies", got%energies)
      call field("polarizabilities.static", got%static_pol)
      call field("polarizabilities.dynamic", got%dynamic_pol)
      call field("polarizabilities.dipole quadrupole", got%dipquad)
      call field("polarizabilities.quadrupole quadrupole", got%quadquad)

   contains

      subroutine field(name, values)
         character(*), intent(in) :: name
         real(dp), allocatable, intent(out) :: values(:)
         if (allocated(error)) return
         call json%get("makefp."//name, values, found)
         call check(error, found, "the JSON has no makefp."//name)
      end subroutine field

   end subroutine read_potential

   subroutine against_reference(error, args, suffix, reference)
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: args, suffix, reference
      type(json_file) :: json
      type(makefp_fields_t) :: got
      type(trc_basis_t) :: bas
      type(error_t) :: err
      integer :: natm
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :)
      call run_cli(error, args, suffix, json)
      if (allocated(error)) return
      call read_potential(error, json, got)
      call json%destroy()
      if (allocated(error)) return
      call read_xyz("water_rot.xyz", natm, z, r)
      call trc_basis_from_json("basis_sets/cc-pvdz.json", natm, z, r, bas, err, force_cart=.true.)
      call check(error,.not. err%has_error(), "the basis")
      if (allocated(error)) return
      call components_to_unit(bas, got)
      call compare_makefp(error, reference, got, bas%sh_l(1:bas%nshell))
   end subroutine against_reference

   subroutine test_exact(error)
      type(error_type), allocatable, intent(out) :: error
      call against_reference(error, "water_rot.xyz -b basis_sets/cc-pvdz.json --cart --make-efp --econv 1e-12 "// &
                             "--gconv 1e-10", "", "makefp_water_rot_cc-pvdz_exact.ref")
   end subroutine test_exact

   subroutine test_toml(error)
      type(error_type), allocatable, intent(out) :: error
      call against_reference(error, "makefp_water.toml", ".toml.json", "makefp_water_rot_cc-pvdz_df.ref")
   end subroutine test_toml

   subroutine test_options(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      character(len=*), parameter :: BASE = "water_rot.xyz -b basis_sets/6-31gs.json --cart --make-efp"
      real(dp), allocatable :: plain(:), scaled(:), swept(:)
      real(dp) :: total, stages
      logical :: found
      call run_cli(error, BASE, ".plain.json", json)
      if (allocated(error)) return
      call json%get("makefp.screening.screen2", plain, found)
      call json%get("timings.makefp.total", total, found)
      if (found) call json%get("timings.makefp.stage.screening", stages, found)
      call json%destroy()
      call check(error, found, "the JSON lists the stage times")
      if (allocated(error)) return
      call check(error, total >= stages .and. stages > 0.0_dp, "the stages are part of the total")
      if (allocated(error)) return
      call run_cli(error, BASE//" --make-efp-vdw-scale 0.8 --make-efp-dispersion dipole --make-efp-memory 1", ".vdw.json", json)
      if (allocated(error)) return
      call json%get("makefp.screening.screen2", scaled, found)
      call check(error, maxval(abs(scaled - plain)) > 1.0e-3_dp, "--make-efp-vdw-scale changes nothing")
      if (allocated(error)) return
      call json%info("makefp.polarizabilities.quadrupole quadrupole", found=found)
      call json%destroy()
      call check(error,.not. found, "--make-efp-dispersion dipole still makes quadrupole tensors")
      if (allocated(error)) return
      call run_cli(error, BASE//" --make-efp-screen-sweeps 3", ".sweeps.json", json)
      if (allocated(error)) return
      call json%get("makefp.screening.screen2", swept, found)
      call json%destroy()
      call check(error, maxval(abs(swept - plain)) > 1.0e-3_dp, "--make-efp-screen-sweeps changes nothing")
   end subroutine test_options

   subroutine test_alone(error)
      !! With no other flag a spherical basis is read as Cartesian (25 functions, not 24) and the SCF is converged past
      !! the default 1e-5; an explicit --gconv still wins.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: BASE = "water.xyz -b basis_sets/cc-pvdz.json --make-efp"
      type(json_file) :: json
      integer :: nao
      real(dp) :: tight, loose
      logical :: found
      call run_cli(error, BASE, ".alone.json", json)
      if (allocated(error)) return
      call json%get("makefp.basis functions", nao, found)
      if (found) call json%get("scf convergence.final commutator norm", tight, found)
      call json%destroy()
      call check(error, found .and. nao == 25, "the basis is not Cartesian")
      if (allocated(error)) return
      call check(error, tight < 1.0e-7_dp, "the SCF stopped above 1e-7")
      if (allocated(error)) return
      call run_cli(error, BASE//" --gconv 1e-3", ".loose.json", json)
      if (allocated(error)) return
      call json%get("scf convergence.final commutator norm", loose, found)
      call json%destroy()
      call check(error, found .and. loose > 1.0e-7_dp, "--gconv is ignored")
   end subroutine test_alone

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: GEOMETRY = "water.xyz -b basis_sets/6-31gs.json"
      character(len=*), parameter :: BASE = GEOMETRY//" --cart --make-efp"
      call refused(BASE//" -f pbe", "Hartree-Fock reference")
      call refused(BASE//" --uhf 2", "closed shell")
      call refused(BASE//" --pcm cpcm --eps 78.3553", "--pcm")
      call refused(BASE//" --rimp2", "--rimp2")
      call refused(BASE//" --riccsd", "--riccsd")
      call refused(BASE//" --tddft", "--tddft")
      call refused(BASE//" --opt", "--opt")
      call refused(BASE//" --symmetry c2v", "symmetry")
      call refused(BASE//" --make-efp-memory 1e-7", "against a limit")
      call refused(BASE//" --make-efp-dispersion octupole", "must be all or dipole")
      call refused(BASE//" --make-efp-vdw-scale 0", "must be positive")
      call refused(BASE//" --make-efp-screen-sweeps 0", "at least 1")
      call refused(GEOMETRY//" --make-efp-vdw-scale 0.8", "need --make-efp")

   contains

      subroutine refused(args, reason)
         !! The CLI must exit non-zero, print `reason` and never start the SCF
         character(*), intent(in) :: args, reason
         character(len=:), allocatable :: file
         character(len=1024) :: line
         logical :: seen, scf
         integer :: rc, u, ios
         if (allocated(error)) return
         file = trim(probe)//".refusal.out"
         call execute_command_line(trim(cli_exe)//" "//args//" > "//file//" 2>&1", exitstat=rc)
         seen = .false.
         scf = .false.
         open (newunit=u, file=file, status="old", action="read", iostat=ios)
         do while (ios == 0)
            read (u, "(a)", iostat=ios) line
            if (ios /= 0) exit
            seen = seen .or. index(line, reason) > 0
            scf = scf .or. index(line, "TOTAL ENERGY") > 0
         end do
         close (u)
         call check(error, rc /= 0 .and. seen .and. .not. scf, args//": expected a refusal that says '"//reason// &
                    "' before the SCF, exit code "//to_string(rc))
      end subroutine refused

   end subroutine test_refusals

end module check_cli_makefp_suite

program check_cli_makefp
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_makefp_suite, only: collect_cli_makefp, cli_exe, probe
   implicit none
   integer :: stat
   call get_command_argument(1, cli_exe)
   call get_command_argument(2, probe)
   stat = 0
   call run_testsuite(collect_cli_makefp, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_makefp
