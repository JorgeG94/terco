module check_cli_efp_suite
   !!
   !! The CLI's `--efp`: the interaction energy of fragments as a user asks for it (app/main.F90 -> trc_run_efp_energy.F90),
   !! read back from its --json summary:
   !!  1. a cluster of two kinds of fragments from the command line, every term against metalquicha's
   !!     (pyscf_refs/efp_energy_water_ammonia.ref);
   !!  2. the same from a TOML file with an [efp] table, whose paths are relative to the file, and its damping;
   !!  3. `--make-efp` and then `--efp` on the file it wrote: metalquicha's water dimer from nothing but a geometry;
   !!  4. `--efp-fit` on a distorted fragment, which is refused without it;
   !!  5. `--grad`: the shift of a fragment against differences of the energies of moved geometries, the balance of the
   !!     turns, the terms against the total, and the same from [driver] gradient;
   !!  6. `--efp-refined`: a water dimer from potentials `--make-efp` writes, in the basis it was fitted in, against
   !!     CCSD(T) (needs f functions), and the same from a TOML file;
   !!  7. what is refused, with the reason.
   !! Arguments: the terco executable and a scratch path for its --json output. Run from test/.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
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
                  new_unittest("CLI --efp --grad", test_gradient), &
                  new_unittest("CLI --efp-quantum", test_quantum), &
                  new_unittest("CLI --efp-density", test_density), &
                  new_unittest("CLI --efp-refined", test_refined), &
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

   subroutine test_gradient(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=18), parameter :: PART(5) = [character(len=18) :: "electrostatic", "polarization", "exchange-repulsion", &
                                                 "dispersion", "charge-transfer"]
      real(dp), parameter :: STEP = 1.0e-3_dp, BOHR = 0.529177210903_dp
         !! Angstrom
      type(json_file) :: json
      character(len=:), allocatable :: file
      real(dp) :: shift(3, 2), turn(3, 2), origin(3, 2), terms(3, 2), again(3, 2), e(2), arm(3)
      integer :: k, m, rc
      logical :: found

      call run_cli(error, "efp/water_dimer.xyz --efp efp/water.efp --grad", ".grad.json", json)
      if (allocated(error)) return
      call rows("efp.gradient.shift", shift)
      call rows("efp.gradient.turn", turn)
      call rows("efp.gradient.origin", origin)
      terms = 0.0_dp
      do k = 1, size(PART)
         call rows("efp.gradient.terms."//trim(PART(k))//".shift", again)
         terms = terms + again
      end do
      call json%destroy()
      if (allocated(error)) return
      call check(error, maxval(abs(terms - shift)) < 1.0e-14_dp, "the terms do not add up to the shift")
      if (allocated(error)) return
      arm = origin(:, 1) - origin(:, 2)
      call check(error, maxval(abs(turn(:, 1) + turn(:, 2) + [arm(2)*shift(3, 1) - arm(3)*shift(2, 1), &
                                                              arm(3)*shift(1, 1) - arm(1)*shift(3, 1), &
                                                              arm(1)*shift(2, 1) - arm(2)*shift(1, 1)])) < 1.0e-12_dp .and. &
                 maxval(abs(turn)) > 1.0e-4_dp, "the turns of the two fragments do not balance")

      ! The second water, atoms on lines 6 to 8, moved along each axis
      file = trim(probe)//".moved.xyz"
      do k = 1, 3
         do m = 1, 2
            if (allocated(error)) return
            call execute_command_line("awk 'NR > 5 {$"//to_string(k + 1)//" = sprintf(""%.12f"", $"//to_string(k + 1)//" + "// &
                                      to_string((2*m - 3)*STEP, "f7.4")//")} {print}' efp/water_dimer.xyz > "//file, exitstat=rc)
            call run_cli(error, file//" --efp efp/water.efp", ".moved.json", json)
            if (allocated(error)) return
            call json%get("efp.interaction energy", e(m), found)
            call json%destroy()
         end do
         call check(error, shift(k, 2), (e(2) - e(1))*BOHR/(2.0_dp*STEP), thr=1.0e-7_dp, message="shift from differences")
      end do
      if (allocated(error)) return

      file = trim(probe)//".grad.toml"
      call execute_command_line("printf '[molecule]\ngeometry = ""%s""\n[efp]\npotentials = [""%s""]\n[driver]\n"// &
                                "gradient = true\n' $PWD/efp/water_dimer.xyz $PWD/efp/water.efp > "//file, exitstat=rc)
      call run_cli(error, file, ".grad.toml.json", json)
      if (allocated(error)) return
      call rows("efp.gradient.shift", again)
      call json%destroy()
      if (.not. allocated(error)) call check(error, maxval(abs(again - shift)) < 1.0e-12_dp, "from the TOML file")

   contains

      subroutine rows(key, values)
         character(*), intent(in) :: key
         real(dp), intent(out) :: values(3, 2)
         real(dp), allocatable :: row(:)
         logical :: there
         integer :: f
         values = 0.0_dp
         do f = 1, 2
            if (allocated(error)) return
            call json%get(key//"("//to_string(f)//")", row, there)
            if (there) there = size(row) == 3
            call check(error, there, "the JSON has no "//key)
            if (there) values(:, f) = row
         end do
      end subroutine rows

   end subroutine test_gradient

   subroutine test_quantum(error)
      !! --efp-quantum: the terms are in the JSON and add up; a TOML file asks for the same
      type(error_type), allocatable, intent(out) :: error
      character(len=32), parameter :: TERM(6) = [character(len=32) :: "first-order energy", "relaxation energy", &
                                                 "far electrostatic energy", "many-body induction energy", &
                                                 "correlation electrostatic energy", "dispersion energy"]
      character(len=*), parameter :: FIT = "basis_sets/def2-universal-jkfit.json"
      type(json_file) :: json
      character(len=:), allocatable :: file
      real(dp) :: total, again, v, terms
      integer :: k, rc, near
      logical :: found

      call run_cli(error, "efp/water_dimer.xyz --efp efp/water.efp --efp-quantum --efp-fitting-basis "//FIT, ".quantum.json", &
                   json)
      if (allocated(error)) return
      terms = 0.0_dp
      do k = 1, size(TERM)
         call json%get("efp."//trim(TERM(k)), v, found)
         if (.not. allocated(error)) call check(error, found, "no "//trim(TERM(k)))
         terms = terms + v
      end do
      call json%get("efp.interaction energy", total, found)
      call json%get("efp.close pairs", near, found)
      call json%destroy()
      if (allocated(error)) return
      call check(error, near == 1 .and. abs(total - terms) < 1.0e-14_dp .and. abs(total) > 1.0e-3_dp, &
                 "the terms do not add up")
      if (allocated(error)) return
      file = trim(probe)//".quantum.toml"
      call execute_command_line("printf '[molecule]\ngeometry = ""%s""\n[efp]\npotentials = [""%s""]\nquantum = true\n"// &
                                "fitting_basis = ""%s""\n' $PWD/efp/water_dimer.xyz $PWD/efp/water.efp $PWD/"//FIT//" > "// &
                                file, exitstat=rc)
      call run_cli(error, file, ".quantum.toml.json", json)
      if (allocated(error)) return
      call json%get("efp.interaction energy", again, found)
      call json%destroy()
      call check(error, abs(again - total) < 1.0e-10_dp, "from the TOML file")
   end subroutine test_quantum

   subroutine test_density(error)
      !! --efp-density changes the electrostatic energy and nothing else; a TOML file asks for the same
      type(error_type), allocatable, intent(out) :: error
      character(len=32), parameter :: OTHER(4) = [character(len=32) :: "polarization energy", "exchange-repulsion energy", &
                                                  "dispersion energy", "charge-transfer energy"]
      character(len=*), parameter :: DIMER = "efp/water_dimer.xyz --efp efp/water.efp"
      character(len=*), parameter :: FIT = "basis_sets/def2-universal-jkfit.json"
      type(json_file) :: plain, json
      character(len=:), allocatable :: file
      real(dp) :: before(2), after(2), again, a, b
      integer :: k, rc, near
      logical :: found, density

      call run_cli(error, DIMER, ".plain.json", plain)
      if (.not. allocated(error)) call run_cli(error, DIMER//" --efp-density --efp-fitting-basis "//FIT, ".density.json", json)
      if (allocated(error)) return
      do k = 1, size(OTHER)
         call plain%get("efp."//trim(OTHER(k)), a, found)
         if (found) call json%get("efp."//trim(OTHER(k)), b, found)
         if (.not. allocated(error)) call check(error, found .and. abs(a - b) < 1.0e-14_dp, trim(OTHER(k))//" changed")
      end do
      call plain%get("efp.electrostatic energy", before(1), found)
      call plain%get("efp.interaction energy", before(2), found)
      call json%get("efp.electrostatic energy", after(1), found)
      call json%get("efp.interaction energy", after(2), found)
      call json%get("efp.density pairs", near, found)
      call json%get("efp.electrostatics of densities", density, found)
      call plain%destroy()
      call json%destroy()
      if (allocated(error)) return
      call check(error, found .and. density .and. near == 1 .and. abs(after(1) - before(1)) > 1.0e-5_dp .and. &
                 abs((after(2) - before(2)) - (after(1) - before(1))) < 1.0e-14_dp, "the electrostatics are not the densities'")
      if (allocated(error)) return
      file = trim(probe)//".density.toml"
      call execute_command_line("printf '[molecule]\ngeometry = ""%s""\n[efp]\npotentials = [""%s""]\ndensity = true\n"// &
                                "fitting_basis = ""%s""\n' $PWD/efp/water_dimer.xyz $PWD/efp/water.efp $PWD/"//FIT//" > "// &
                                file, exitstat=rc)
      call run_cli(error, file, ".density.toml.json", json)
      if (allocated(error)) return
      call json%get("efp.interaction energy", again, found)
      call json%destroy()
      call check(error, abs(again - after(2)) < 1.0e-10_dp, "from the TOML file")
   end subroutine test_density

   subroutine test_refined(error)
      !! The S22 water dimer, -4.99 kcal/mol by CCSD(T) at the basis set limit: EFP2 is off by twice the bound, 0.1
      !! kcal/mol, so an energy that lost a term or a parameter fails
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: FIT = "basis_sets/def2-universal-jkfit.json"
      real(dp), parameter :: CCSDT = -4.989_dp, KCAL = 627.5094740631_dp
      character(len=*), parameter :: DIMER(6) = [character(len=48) :: "O -1.551007 -0.114520 0.000000", &
                                                 "H -1.934259 0.762503 0.000000", "H -0.599677 0.040712 0.000000", &
                                                 "O 1.350625 0.111469 0.000000", "H 1.680398 -0.373741 -0.758561", &
                                                 "H 1.680398 -0.373741 0.758561"]
      type(json_file) :: json
      character(len=:), allocatable :: stem, method
      real(dp) :: total, again, terms, value, efp2(2)
      integer :: k, side, rc, u
      logical :: found

      if (TRC_LMAX < 3) then
         call skip_test(error, "def2-TZVPD has f functions")
         return
      end if
      stem = trim(probe)//".s22"
      ! One potential serves both waters, whose geometries differ by 0.01 Angstrom.
      do side = 0, 1
         open (newunit=u, file=stem//to_string(side)//".xyz", status="replace", action="write")
         write (u, "(i0, /, a)") merge(6, 3, side == 0), "S22 water dimer, or one water of it"
         write (u, "(a)") (trim(DIMER(k)), k=1, merge(6, 3, side == 0))
         close (u)
      end do
      ! --make-efp3 and what it stands for write the same potential; an option given beside it wins.
      call make(" -b ../basis_sets/def2-tzvpd.json --df --jkfit "//FIT//" --make-efp --make-efp-shift exact "// &
                "--make-efp-multipoles split", "1")
      call make(" --make-efp3", "2")
      call make(" --make-efp3 --make-efp-shift gamess", "3")
      if (allocated(error)) return
      ! EFP2's terms use all that the options change: the multipoles, and the tensors in E7 and E8.
      do k = 1, 2
         call run_cli(error, stem//"0.xyz --efp-fit --efp "//stem//to_string(k)//".efp", ".efp2.json", json)
         if (allocated(error)) return
         call json%get("efp.interaction energy", efp2(k), found)
         call json%destroy()
      end do
      call check(error, abs(efp2(2) - efp2(1)) < 1.0e-8_dp, "--make-efp3 is not the potential of its options")
      if (allocated(error)) return
      call run_cli(error, stem//"0.xyz --efp "//stem//"1.efp --efp-fit --efp-refined --efp-fitting-basis "//FIT, &
                   ".refined.json", json)
      if (allocated(error)) return
      call json%get("method", method, found)
      call json%get("efp.interaction energy", total, found)
      terms = 0.0_dp
      do k = 1, NT - 1
         call json%get("efp."//trim(KEY(k)), value, found)
         if (.not. allocated(error)) call check(error, found, "the JSON has no efp."//trim(KEY(k)))
         terms = terms + value
      end do
      call json%destroy()
      if (allocated(error)) return
      call check(error, method == "EFP refined" .and. abs(terms - total) < 1.0e-14_dp, "the terms do not add up")
      if (allocated(error)) return
      call check(error, abs(KCAL*total - CCSDT) < 0.1_dp, "the energy is "//to_string(KCAL*total, "f8.3")//" kcal/mol")
      if (allocated(error)) return
      call run_cli(error, "--efp3 "//stem//"2.efp "//stem//"0.xyz --efp-fit", ".efp3.json", json)
      if (allocated(error)) return
      call json%get("method", method, found)
      call json%get("efp.interaction energy", again, found)
      call json%destroy()
      call check(error, method == "EFP refined" .and. abs(again - total) < 1.0e-8_dp, "--efp3")
      if (allocated(error)) return
      call warned("1", .false.)
      call warned("3", .true.)
      if (allocated(error)) return

      call execute_command_line("printf '[molecule]\ngeometry = ""%s""\n[efp]\npotentials = [""%s""]\n"// &
                                "fit = true\nrefined = true\n' $(realpath "//stem//"0.xyz "// &
                                stem//"1.efp) > "//stem//".toml", exitstat=rc)
      call run_cli(error, stem//".toml", ".refined.toml.json", json)
      if (allocated(error)) return
      call json%get("efp.interaction energy", again, found)
      call json%destroy()
      call check(error, abs(again - total) < 1.0e-10_dp, "from the TOML file")

   contains

      subroutine make(options, name)
         character(len=*), intent(in) :: options, name
         if (allocated(error)) return
         call execute_command_line(trim(cli_exe)//" "//stem//"1.xyz"//options//" --make-efp-file "//stem//name//".efp > "// &
                                   stem//".out 2>&1", exitstat=rc)
         call check(error, rc == 0, options//" failed (see "//stem//".out)")
      end subroutine make

      subroutine warned(name, expected)
         !! Whether --efp3 says that a potential is not of --make-efp3
         character(len=*), intent(in) :: name
         logical, intent(in) :: expected
         if (allocated(error)) return
         call execute_command_line(trim(cli_exe)//" "//stem//"0.xyz --efp-fit --efp3 "//stem//name//".efp 2>&1 | "// &
                                   "grep -q 'was not made with --make-efp3'", exitstat=rc)
         call check(error, (rc == 0) .eqv. expected, "the warning about potential "//name)
      end subroutine warned

   end subroutine test_refined

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      call refused(MIXED//" --basis sto-3g", "--basis has no meaning here")
      call refused(MIXED//" --riccsd", "--riccsd has no meaning here")
      call refused(MIXED//" --hessian --grad", "--hessian has no meaning here")
      call refused(MIXED//" --make-efp", "--make-efp has no meaning here")
      call refused(MIXED//" --efp-damping 3", "must be between 0 (none) and 2")
      call refused(MIXED//" --efp-damping 0.6 --efp-quantum", "have a damping of their own")
      call refused(MIXED//" --efp-memory 1e-6", "device memory")
      call refused("efp/water_dimer.xyz --efp-damping 0.6", "need --efp")
      call refused("efp/water_dimer.xyz --efp-quantum", "need --efp")
      call refused(MIXED//" --efp-quantum --grad", "no gradient of this energy")
      call refused(MIXED//" --efp-fitting-basis efp/none.json", "needs --efp-refined, --efp-density or --efp-quantum")
      call refused(MIXED//" --efp-density --grad", "no gradient of this energy")
      call refused(MIXED//" --efp-density --efp-quantum", "give one of them")
      call refused("efp/water_dimer.xyz --efp-density", "need --efp")
      call refused("efp/water_dimer.xyz --efp-refined", "need --efp")
      call refused("efp/water_dimer.xyz --efp3 efp/none.efp", "efp/none.efp")
      call refused("efp/water_dimer.xyz --efp3", "--efp3")
      call refused(MIXED//" --efp-refined --grad", "no gradient of this energy")
      call refused(MIXED//" --efp-refined --efp-density", "give one of them")
      call refused(MIXED//" --efp-refined --efp-fitting-basis efp/none.json --efp-damping 0.6", &
                   "have a damping of their own")
      call refused("efp/water_dimer.xyz --efp efp/water.efp --efp-quantum --efp-fitting-basis efp/none.json", "none.json")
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
