module check_cli_json_suite
   !!
   !! What the CLI's --json carries beyond the energies: the whole orbital set with its occupations, the electron
   !! count the DFT grid integrated, the SCF's iteration table and the events it decided, the RI-MP2 total, the static
   !! polarizability, the Pulay-only Kohn-Sham gradient, and the file a refused or failed run still writes
   !! ("status": "error" with the message and the stage).
   !!
   !! References, all from pyscf, none from terco:
   !!   - the orbital energies and occupations: the HOMO and LUMO energies water RHF/6-31G and water+ UHF/6-31G
   !!     give in check_cli_homo_lumo.F90 (1e-6 Eh, the two basis sets' own difference), against entries nocc and
   !!     nocc + 1 of the array, and the electron count the occupations sum to;
   !!   - RI-MP2: the DF-MP2 correlation energy of test/pyscf_refs/rccsd_ints_w1.ref (water, cc-pVDZ, cc-pVDZ-RIFIT,
   !!     frozen core 1) against "mp2 correlation energy", and "mp2 total energy" is the SCF energy plus it;
   !!   - the polarizability: test/pyscf_refs/cphf_water_6-31gs.ref (water RHF/6-31G*, Cartesian), the energy at 1e-9
   !!     and the tensor at 1e-6, the tolerances check_capi_polarizability.F90 uses for the same numbers;
   !!   - --no-grad-grid-response: test/pyscf_refs/dft_grad_water_pbe_ccpvdz_sph.ref, pyscf's grad.RKS at its default
   !!     of no grid response, written for terco's own converged density, to 1e-8 Eh/Bohr (check_dft_grad_vs_pyscf.F90
   !!     gates the same numbers at 1e-9 with the library's own call); the default run, with the grid response, differs
   !!     from that reference by more than the Pulay-only run does.
   !!
   !! No external reference exists for the rest, so those are checked against what the run itself says: the history
   !! has one row per iteration ("iterations" and "scf convergence"."iterations"), its last energy is "scf energy",
   !! its last commutator is below the --gconv given and its density change is the RMS(D) the log prints, the grid
   !! electron count of a DFT water is the molecule's ten electrons to the quadrature error (1e-4), a --soscf run
   !! switches and a --gdm run steps, every refusal below writes its error, and so does a (T) that fails after a
   !! converged RI-CCSD (the exit status is 1).
   !!
   !! A test-drive suite. Arguments: the terco executable and a scratch directory.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, test_failed, check
   use trc_df_kernels, only: DF_LMAX, DF_LMAX_AUX
   use trc_run_codes, only: RUN_ERROR_CODES, RUN_STAGES
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_int, ref_read_matrix, ref_read_matrix3
   use rccsd_ref_energies, only: rccsd_refs_t, read_rccsd_refs
   implicit none
   private
   public :: collect_cli_json, cli_exe, work_dir

   character(len=:), allocatable :: cli_exe
      !! The terco CLI binary, from the command line.
   character(len=:), allocatable :: work_dir
      !! A scratch directory this check owns.
   real(dp), parameter :: TOL_ORBITAL = 1.0e-6_dp
   real(dp), parameter :: TOL_GRADIENT = 1.0e-8_dp

contains

   subroutine collect_cli_json(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("RHF: orbital energies, occupations and the iteration table", test_rhf), &
                  new_unittest("UHF: alpha and beta orbital sets", test_uhf), &
                  new_unittest("DFT: the grid integrates ten electrons", test_grid_electrons), &
                  new_unittest("reals are written with 17 significant digits and round-trip", test_digits), &
                  new_unittest("--soscf and --gdm leave their marks in the table and the events", test_accelerators), &
                  new_unittest("an SCF that does not converge: status, table and exit status 2", test_noconv), &
                  new_unittest("RI-MP2: correlation and total energies against pyscf", test_rimp2), &
                  new_unittest("--polarizability against pyscf's CPHF", test_polarizability), &
                  new_unittest("--nmr against pyscf's shieldings, and its refusals", test_nmr), &
                  new_unittest("--no-grad-grid-response is pyscf's Pulay-only gradient", test_grid_response), &
                  new_unittest("a TOML key reaches --polarizability and --no-grad-grid-response", test_toml_keys), &
                  new_unittest("a refused option writes status error from stage input", test_error_input), &
                  new_unittest("a refused TOML file writes status error", test_error_toml), &
                  new_unittest("--polarizability setups the library refuses are refused at input", test_error_stage), &
                  new_unittest("--json without a file name or with an empty one is refused", test_json_missing_value), &
                  new_unittest("a (T) that fails after a converged RI-CCSD writes status error", test_triples_failed), &
                  new_unittest("--no-grad-grid-response: warned where it does nothing, JSON key only where it applies", &
                               test_grad_grid_response_scope), &
                  new_unittest("every error code and stage is documented", test_docs_list_codes) &
                  ]
   end subroutine collect_cli_json

   subroutine terco(args, name, rc, logged)
      !! `terco args` from the test directory, its output to <work_dir>/<name>.out and its JSON to <name>.json;
      !! `--silent` unless `logged`, which keeps the iteration table in the output.
      character(len=*), intent(in) :: args, name
      integer, intent(out) :: rc
      logical, intent(in), optional :: logged
      character(len=:), allocatable :: quiet
      quiet = ' --silent'
      if (present(logged)) then
         if (logged) quiet = ''
      end if
      call execute_command_line('mkdir -p '//work_dir, exitstat=rc, wait=.true.)
      call execute_command_line(cli_exe//' '//args//quiet//' --json '//work_dir//'/'//name//'.json > '// &
                                work_dir//'/'//name//'.out 2>&1', exitstat=rc, wait=.true.)
   end subroutine terco

   subroutine printed_rms(name, rms)
      !! The RMS(D) column of the last SCF iteration table in <work_dir>/<name>.out (it, E, dE, RMS(D), ...).
      character(len=*), intent(in) :: name
      real(dp), allocatable, intent(out) :: rms(:)
      character(len=512) :: line
      real(dp) :: e, de, v
      integer :: u, ios, it
      logical :: in_table
      allocate (rms(0))
      in_table = .false.
      open (newunit=u, file=work_dir//'/'//name//'.out', status="old", action="read", iostat=ios)
      if (ios /= 0) return
      do
         read (u, "(a)", iostat=ios) line
         if (ios /= 0) exit
         if (index(line, 'E(total)') > 0 .and. index(line, 'RMS(D)') > 0) then
            ! a later table (the final SCF's) replaces an earlier one
            in_table = .true.
            deallocate (rms)
            allocate (rms(0))
            cycle
         end if
         if (.not. in_table) cycle
         read (line, *, iostat=ios) it, e, de, v
         if (ios /= 0) then
            in_table = .false.
            cycle
         end if
         rms = [rms, v]
      end do
      close (u)
   end subroutine printed_rms

   subroutine load(name, json, error)
      !! <work_dir>/<name>.json, loaded
      character(len=*), intent(in) :: name
      type(json_file), intent(inout) :: json
      type(error_type), allocatable, intent(out) :: error
      call json%initialize()
      call json%load(filename=work_dir//'/'//name//'.json')
      if (json%failed()) call test_failed(error, "cannot read "//work_dir//'/'//name//'.json')
   end subroutine load

   function get_real(json, key) result(v)
      type(json_file), intent(inout) :: json
      character(len=*), intent(in) :: key
      real(dp) :: v
      logical :: found
      call json%get(key, v, found)
      if (.not. found) v = huge(1.0_dp)
   end function get_real

   function get_text(json, key) result(v)
      type(json_file), intent(inout) :: json
      character(len=*), intent(in) :: key
      character(len=:), allocatable :: v
      logical :: found
      call json%get(key, v, found)
      if (.not. found) v = "<missing>"
   end function get_text

   function significant_digits(text, key) result(n)
      !! The digits of the mantissa of the number that follows `key` in a JSON text
      character(len=*), intent(in) :: text, key
      integer :: n, i, k
      logical :: started
      n = 0
      started = .false.
      k = index(text, key)
      if (k == 0) return
      i = k + len(key)
      do while (i <= len(text))
         if (text(i:i) == ':' .or. text(i:i) == ' ') then
            i = i + 1
         else
            exit
         end if
      end do
      do while (i <= len(text))
         if (text(i:i) == 'E' .or. text(i:i) == 'e' .or. text(i:i) == ',' .or. text(i:i) == new_line('a')) exit
         ! leading zeros are not significant (json-fortran writes 0.dddE+n)
         if (text(i:i) >= '1' .and. text(i:i) <= '9') started = .true.
         if (started .and. text(i:i) >= '0' .and. text(i:i) <= '9') n = n + 1
         i = i + 1
      end do
   end function significant_digits

   function slurp(path) result(text)
      character(len=*), intent(in) :: path
      character(len=:), allocatable :: text
      integer :: u, ios, n
      text = ""
      open (newunit=u, file=path, status="old", action="read", access="stream", form="unformatted", iostat=ios)
      if (ios /= 0) return
      inquire (unit=u, size=n)
      deallocate (text)
      allocate (character(len=n) :: text)
      read (u, iostat=ios) text
      close (u)
   end function slurp

   subroutine check_table(error, json, gconv, name)
      !! The iteration table is one row per iteration and ends at the energy the run reports; its density change is
      !! the RMS(D) column the log of the run `name` printed (the run must be `logged`).
      type(error_type), allocatable, intent(out) :: error
      type(json_file), intent(inout) :: json
      real(dp), intent(in) :: gconv
      character(len=*), intent(in) :: name
      real(dp), allocatable :: e(:), de(:), err(:), rms(:), printed(:)
      real(dp), parameter :: PRINT_ROUNDING = 1.0e-4_dp
         !! relative: the table prints RMS(D) with five significant digits (es14.4)
      integer :: niter, niter_conv, k
      logical :: found
      call json%get('iterations', niter, found)
      call check(error, found, "no iterations")
      if (allocated(error)) return
      call json%get('scf convergence.iterations', niter_conv, found)
      call check(error, found, "no scf convergence.iterations")
      if (allocated(error)) return
      call json%get('scf convergence.history.energy', e, found)
      call check(error, found, "no scf convergence.history.energy")
      if (allocated(error)) return
      call json%get('scf convergence.history.energy change', de, found)
      call check(error, found .and. size(de) == size(e), "the energy changes are not one per row")
      if (allocated(error)) return
      call json%get('scf convergence.history.commutator norm', err, found)
      call check(error, found .and. size(err) == size(e), "the commutator norms are not one per row")
      if (allocated(error)) return
      call json%get('scf convergence.history.density rms change', rms, found)
      call check(error, found .and. size(rms) == size(e), "the density changes are not one per row")
      if (allocated(error)) return
      call check(error, size(e) == niter, "the table has "//to_string(size(e))//" rows for "//to_string(niter)// &
                 " iterations")
      if (allocated(error)) return
      call check(error, niter_conv == size(e), "scf convergence.iterations is "//to_string(niter_conv)//" for "// &
                 to_string(size(e))//" rows")
      if (allocated(error)) return
      ! no second-order step here, so no -1 entry: every density change is a finite norm
      call check(error, all(rms >= 0.0_dp .and. rms < huge(1.0_dp)), "a density change is negative or not finite")
      if (allocated(error)) return
      call check(error, rms(size(rms)) < 1.0e-5_dp, "the last density change "//to_string(rms(size(rms)), "es10.2")// &
                 " is not that of a converged SCF")
      if (allocated(error)) return
      call printed_rms(name, printed)
      call check(error, size(printed) == size(rms), "the log of "//name//" prints "//to_string(size(printed))// &
                 " RMS(D) values for "//to_string(size(rms))//" rows")
      if (allocated(error)) return
      do k = 1, size(rms)
         call check(error, abs(rms(k) - printed(k)) <= PRINT_ROUNDING*abs(printed(k)), "density change "// &
                    to_string(k)//", "//to_string(rms(k), "es12.4")//", is not the log's RMS(D) "// &
                    to_string(printed(k), "es12.4"))
         if (allocated(error)) return
      end do
      call check(error, abs(e(size(e)) - get_real(json, 'scf energy')) < 1.0e-12_dp, &
                 "the last row's energy is not the run's scf energy")
      if (allocated(error)) return
      call check(error, abs(e(size(e)) - e(size(e) - 1) - de(size(e))) < 1.0e-11_dp, &
                 "the last energy change is not the difference of the last two energies")
      if (allocated(error)) return
      call check(error, err(size(e)) < gconv .and. err(size(e)) == get_real(json, 'scf convergence.final commutator norm'), &
                 "the final commutator norm "//to_string(err(size(e)))//" is not below --gconv")
      if (allocated(error)) return
      call check(error, err(1) > err(size(e)), "the commutator did not fall over the run")
   end subroutine check_table

   subroutine test_rhf(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp), allocatable :: eps(:), occ(:)
      character(len=:), allocatable :: text
      integer :: rc
      logical :: found
      call terco('water.xyz -b basis_sets/6-31g.json --econv 1e-11 --gconv 1e-9', 'rhf', rc, logged=.true.)
      call check(error, rc == 0, "the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('rhf', json, error)
      if (allocated(error)) return
      call check(error, get_text(json, 'status') == 'ok', "status is not ok")
      call check(error, get_real(json, 'schema_version') == 1.0_dp, "schema_version is not 1")
      if (allocated(error)) return
      call check(error, get_real(json, 'diagnostics.fock builds') > 5.0_dp, "diagnostics has no Fock builds")
      if (allocated(error)) return
      call json%get('orbital energies', eps, found)
      call check(error, found .and. size(eps) == 13, "water/6-31G has 13 orbital energies")
      if (allocated(error)) return
      call json%get('orbital occupations', occ, found)
      call check(error, found .and. size(occ) == 13, "water/6-31G has 13 occupations")
      if (allocated(error)) return
      ! pyscf's HOMO and LUMO, as check_cli_homo_lumo.F90 has them
      call check(error, abs(eps(5) + 0.501368125579746_dp) < TOL_ORBITAL, "orbital 5 is not pyscf's HOMO")
      if (allocated(error)) return
      call check(error, abs(eps(6) - 0.20364089470362523_dp) < TOL_ORBITAL, "orbital 6 is not pyscf's LUMO")
      if (allocated(error)) return
      call check(error, all(eps(2:) >= eps(:12)), "the orbital energies are not ascending")
      if (allocated(error)) return
      call check(error, all(occ(1:5) == 2.0_dp) .and. all(occ(6:) == 0.0_dp), "the occupations are not 2 x 5 then 0")
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'homo energy') - eps(5)) == 0.0_dp, "homo energy is not orbital 5")
      if (allocated(error)) return
      call json%get('beta orbital energies', eps, found)
      call check(error, .not. found, "a restricted run wrote beta orbital energies")
      if (allocated(error)) return
      call check_table(error, json, 1.0e-9_dp, 'rhf')
      if (allocated(error)) return
      call json%destroy()
      text = slurp(work_dir//'/rhf.json')
      call check(error, index(text, '"cdiis"') > 0, "the table names no CDIIS iteration")
      if (allocated(error)) return
      ! no key for a feature the run did not use
      call check(error, index(text, 'grid electron count') == 0, "an HF run wrote a grid electron count")
      if (allocated(error)) return
      ! Full double precision: json-fortran's ES format writes up to 17 significant digits, enough to round-trip a
      ! double; the compact form drops trailing zeros, hence the lower bound (see test_digits)
      call check(error, significant_digits(text, '"scf energy"') >= 14, "the scf energy is written with "// &
                 to_string(significant_digits(text, '"scf energy"'))//" significant digits")
   end subroutine test_rhf

   subroutine test_uhf(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp), allocatable :: ea(:), eb(:), oa(:), ob(:)
      integer :: rc
      logical :: found
      call terco('water.xyz -b basis_sets/6-31g.json --econv 1e-11 --gconv 1e-9 --chrg 1 --uhf 1', 'uhf', rc, logged=.true.)
      call check(error, rc == 0, "the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('uhf', json, error)
      if (allocated(error)) return
      call json%get('orbital energies', ea, found)
      call check(error, found .and. size(ea) == 13, "no alpha orbital energies")
      if (allocated(error)) return
      call json%get('beta orbital energies', eb, found)
      call check(error, found .and. size(eb) == 13, "no beta orbital energies")
      if (allocated(error)) return
      call json%get('orbital occupations', oa, found)
      call json%get('beta orbital occupations', ob, found)
      call check(error, found .and. sum(oa) == 5.0_dp .and. sum(ob) == 4.0_dp, "the occupations are not 5 alpha and 4 beta")
      if (allocated(error)) return
      ! pyscf, as check_cli_homo_lumo.F90 has them
      call check(error, abs(ea(5) + 1.093552467485519_dp) < TOL_ORBITAL .and. &
                 abs(ea(6) + 0.13849112838386746_dp) < TOL_ORBITAL, "the alpha HOMO or LUMO is not pyscf's")
      if (allocated(error)) return
      call check(error, abs(eb(4) + 1.0314319118318325_dp) < TOL_ORBITAL .and. &
                 abs(eb(5) + 0.3226565429822299_dp) < TOL_ORBITAL, "the beta HOMO or LUMO is not pyscf's")
      if (allocated(error)) return
      call check_table(error, json, 1.0e-9_dp, 'uhf')
      call json%destroy()
   end subroutine test_uhf

   subroutine test_digits(error)
      !! json-fortran writes up to 17 significant digits (ES format, compact: trailing zeros dropped), the most a
      !! double needs: every real of the file reads back to the same double. The check reads the text of several
      !! keys, counts their digits, and reads each back with Fortran's own reader to compare with json-fortran's.
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      character(len=:), allocatable :: text
      character(len=*), parameter :: KEYS(3) = [character(len=24) :: '"scf energy"', '"nuclear repulsion energy"', &
                                                '"homo energy"']
      real(dp) :: v
      integer :: rc, k
      call terco('water.xyz -b basis_sets/6-31g.json --econv 1e-11 --gconv 1e-9', 'digits', rc)
      call check(error, rc == 0, "the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      text = slurp(work_dir//'/digits.json')
      call load('digits', json, error)
      if (allocated(error)) return
      do k = 1, size(KEYS)
         ! json-fortran writes the compact form, which drops trailing zeros of the mantissa: a value whose 17th
         ! digit is 0 has 16 digits, one with two trailing zeros 15 (the digits of an energy depend on the BLAS
         ! the run used). So the count is bounded, and that the text reads back to the same double (below) is the
         ! round-trip test proper.
         call check(error, significant_digits(text, trim(KEYS(k))) >= 14 .and. &
                           significant_digits(text, trim(KEYS(k))) <= 17, trim(KEYS(k))//" is written with "// &
                    to_string(significant_digits(text, trim(KEYS(k))))//" significant digits, not 14 to 17")
         if (allocated(error)) exit
         v = get_real(json, KEYS(k)(2:index(KEYS(k), '"', back=.true.) - 1))
         call check(error, number_after(text, trim(KEYS(k))) == v, trim(KEYS(k))//" does not read back to the double "// &
                    "it was written from")
         if (allocated(error)) exit
      end do
      call json%destroy()
   end subroutine test_digits

   function number_after(text, key) result(v)
      !! The real that follows `key` in a JSON text, read as Fortran reads it
      character(len=*), intent(in) :: text, key
      real(dp) :: v
      integer :: i, j, ios
      v = huge(1.0_dp)
      i = index(text, key)
      if (i == 0) return
      i = i + len(key)
      j = i
      do while (j <= len(text))
         if (text(j:j) == ',' .or. text(j:j) == new_line('a')) exit
         j = j + 1
      end do
      read (text(i + 1:j - 1), *, iostat=ios) v
   end function number_after

   subroutine test_grid_electrons(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      integer :: rc
      call terco('water.xyz -b basis_sets/6-31g.json --func pbe --grid 3', 'pbe', rc)
      call check(error, rc == 0, "the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('pbe', json, error)
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'grid electron count') - 10.0_dp) < 1.0e-4_dp, &
                 "the grid integrates "//to_string(get_real(json, 'grid electron count'))//" electrons, not 10")
      if (allocated(error)) return
      call check(error, get_real(json, 'diagnostics.grid points') > 1000.0_dp, "diagnostics has no grid points")
      if (allocated(error)) return
      call check(error, get_real(json, 'diagnostics.grid electron count') == get_real(json, 'grid electron count'), &
                 "diagnostics and the top level disagree on the grid's electrons")
      call json%destroy()
   end subroutine test_grid_electrons

   subroutine test_accelerators(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      character(len=:), allocatable :: text
      integer :: rc, n
      logical :: found
      call terco('water.xyz -b basis_sets/6-31g.json --econv 1e-11 --gconv 1e-9 --soscf --soscf-start 1e-1', 'soscf', rc)
      call check(error, rc == 0, "the --soscf run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('soscf', json, error)
      if (allocated(error)) return
      call json%get('scf convergence.events.soscf switch iteration', n, found)
      call check(error, found .and. n > 0, "the second-order phase did not report its switch")
      if (allocated(error)) return
      call json%destroy()
      text = slurp(work_dir//'/soscf.json')
      call check(error, index(text, '"soscf"') > 0, "no row of the table is a second-order step")
      if (allocated(error)) return

      call terco('water.xyz -b basis_sets/6-31g.json --econv 1e-11 --gconv 1e-9 --gdm --gdm-start 1e-1', 'gdm', rc)
      call check(error, rc == 0, "the --gdm run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('gdm', json, error)
      if (allocated(error)) return
      call json%get('scf convergence.events.gdm steps', n, found)
      call check(error, found .and. n > 0, "GDM took no step")
      if (allocated(error)) return
      call json%destroy()
      text = slurp(work_dir//'/gdm.json')
      call check(error, index(text, '"gdm"') > 0 .and. index(text, '"gdm handover"') > 0, &
                 "the table has no GDM step or no handover")
   end subroutine test_accelerators

   subroutine test_noconv(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp), allocatable :: e(:)
      integer :: rc
      logical :: found, flag
      call terco('water.xyz -b basis_sets/6-31g.json --iterations 3', 'noconv', rc)
      call check(error, rc == 2, "exit status "//to_string(rc)//", not 2")
      if (allocated(error)) return
      call load('noconv', json, error)
      if (allocated(error)) return
      call check(error, get_text(json, 'status') == 'not converged', "status is "//get_text(json, 'status'))
      if (allocated(error)) return
      call json%get('scf convergence.converged', flag, found)
      call check(error, found .and. .not. flag, "scf convergence.converged is not false")
      if (allocated(error)) return
      call json%get('scf convergence.history.energy', e, found)
      call check(error, found .and. size(e) == 3, "the table does not have the three rows that ran")
      call json%destroy()
   end subroutine test_noconv

   subroutine test_rimp2(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      type(rccsd_refs_t) :: refs
      integer :: rc
      if (DF_LMAX < 2 .or. DF_LMAX_AUX < 3) then
         print "(a)", "SKIP: this build's density-fitting ceilings are below cc-pVDZ-RIFIT"
         return
      end if
      call read_rccsd_refs("rccsd_ints_w1.ref", refs)
      call terco('hirshfeld_water.xyz -b basis_sets/cc-pvdz.json --aux basis_sets/cc-pvdz-rifit.json --rimp2 --frozen 1 '// &
                 '--econv 1e-13 --gconv 1e-11 --no-incremental', 'rimp2', rc)
      call check(error, rc == 0, "the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('rimp2', json, error)
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'mp2 correlation energy') - refs%e_mp2) < 1.0e-9_dp, &
                 "mp2 correlation energy "//to_string(get_real(json, 'mp2 correlation energy'))//" is not pyscf's "// &
                 to_string(refs%e_mp2))
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'mp2 correlation energy') - get_real(json, 'mp2 opposite-spin energy') &
                            - get_real(json, 'mp2 same-spin energy')) < 1.0e-14_dp, "the correlation is not os + ss")
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'mp2 total energy') - get_real(json, 'scf energy') - &
                            get_real(json, 'mp2 correlation energy')) < 1.0e-12_dp, "the total is not scf + correlation")
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'scf energy') - refs%e_scf) < 1.0e-9_dp, "the scf energy is not pyscf's")
      if (allocated(error)) return
      ! cc-pVDZ-RIFIT on water: 6 + 2*... functions, spherical; it must be counted, and no ECP is attached
      call check(error, get_real(json, 'diagnostics.auxiliary functions') > 30.0_dp, "diagnostics has no auxiliary size")
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'diagnostics.ecp core electrons')) < 0.5_dp, "diagnostics reports a core")
      call json%destroy()
   end subroutine test_rimp2

   subroutine test_polarizability(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp), allocatable :: row(:)
      real(dp) :: alpha(3, 3), e_ref, alpha_ref(3, 3)
      integer :: rc, u, i
      logical :: found
      call ref_require('cphf_water_6-31gs.ref', u)
      call ref_read_real(u, 'E_SCF', e_ref)
      call ref_read_matrix(u, 'ALPHA', 3, 3, alpha_ref)
      call ref_close(u)
      call terco('water.xyz -b basis_sets/6-31gs.json --cart --econv 1e-12 --gconv 1e-10 --polarizability', 'polar', rc)
      call check(error, rc == 0, "the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('polar', json, error)
      if (allocated(error)) return
      do i = 1, 3
         call json%get('polarizability.tensor('//to_string(i)//')', row, found)
         call check(error, found .and. size(row) == 3, "no row "//to_string(i)//" of the tensor")
         if (allocated(error)) return
         alpha(i, :) = row
      end do
      call check(error, abs(get_real(json, 'scf energy') - e_ref) < 1.0e-9_dp, "the scf energy is not pyscf's")
      if (allocated(error)) return
      call check(error, all(abs(alpha - alpha_ref) < 1.0e-6_dp), "the tensor differs from pyscf's by up to "// &
                 to_string(maxval(abs(alpha - alpha_ref))))
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'polarizability.isotropic') - (alpha_ref(1, 1) + alpha_ref(2, 2) + &
                 alpha_ref(3, 3))/3.0_dp) < 1.0e-6_dp, "the isotropic value is not the trace over three")
      call json%destroy()
   end subroutine test_polarizability

   subroutine test_nmr(error)
      !! The tensors in metalquicha's layout, against nmr_water_6-31gs_hf.ref; rows are the field's direction.
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp), allocatable :: row(:)
      real(dp) :: e_ref, dia(3, 3, 3), para(3, 3, 3), ref(3, 3, 3), worst
      character(len=:), allocatable :: atom
      character(len=*), parameter :: PARTS(3) = [character(len=12) :: 'diamagnetic', 'paramagnetic', 'tensor']
      character(len=*), parameter :: REFUSED(5) = [character(len=24) :: '--df', '--rimp2', '--uhf 2', '--func r2scan', &
                                                   '--pcm cpcm --eps 78.3']
      integer :: rc, u, i, ia, k, natm
      logical :: found
      call ref_require('nmr_water_6-31gs_hf.ref', u)
      call ref_read_int(u, 'NATM', natm)
      call ref_read_real(u, 'E_SCF', e_ref)
      call ref_read_matrix3(u, 'DIA', 3, 3, 3, dia)
      call ref_read_matrix3(u, 'PARA', 3, 3, 3, para)
      call ref_close(u)
      call terco('water.xyz -b basis_sets/6-31gs.json --cart --econv 1e-12 --gconv 1e-10 --nmr', 'nmr', rc)
      call check(error, rc == 0, "the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('nmr', json, error)
      if (allocated(error)) return
      call check(error, get_text(json, 'nmr_shielding.units') == 'ppm' .and. &
                 get_text(json, 'nmr_shielding.gauge') == 'giao', "the units or the gauge are missing")
      if (allocated(error)) return
      worst = 0.0_dp
      do k = 1, size(PARTS)
         ref = dia + para
         if (k == 1) ref = dia
         if (k == 2) ref = para
         do ia = 1, natm
            atom = 'nmr_shielding.atoms('//to_string(ia)//').'
            do i = 1, 3
               call json%get(atom//trim(PARTS(k))//'('//to_string(i)//')', row, found)
               call check(error, found .and. size(row) == 3, "no row "//to_string(i)//" of "//atom//trim(PARTS(k)))
               if (allocated(error)) return
               worst = max(worst, maxval(abs(row - ref(i, :, ia))))
            end do
         end do
      end do
      call check(error, worst < 3.0e-5_dp, "the tensors differ from pyscf's by up to "//to_string(worst, "es10.2"))
      if (allocated(error)) return
      call check(error, get_text(json, 'nmr_shielding.atoms(1).element') == 'O' .and. &
                 get_real(json, 'nmr_shielding.atoms(3).atom') == 3.0_dp, "the atoms are not labelled")
      if (allocated(error)) return
      call check(error, abs(3.0_dp*get_real(json, 'nmr_shielding.atoms(1).isotropic') - ref(1, 1, 1) - ref(2, 2, 1) - &
                            ref(3, 3, 1)) < 1.0e-4_dp, "the isotropic value is not a third of the trace")
      if (allocated(error)) return
      call json%destroy()
      do k = 1, size(REFUSED)
         call terco('water.xyz -b basis_sets/6-31g.json --cart --nmr '//trim(REFUSED(k)), 'nmr_refused', rc)
         call expect_error(error, 'nmr_refused', rc, 'input', 'unsupported', says='nmr')
         if (allocated(error)) return
      end do
      ! A named group is refused by --symmetry's own check, whose code is the one of a bad option.
      call terco('water.xyz -b basis_sets/6-31g.json --cart --nmr --symmetry c2v', 'nmr_symmetry', rc)
      call expect_error(error, 'nmr_symmetry', rc, 'input', 'invalid_input')
   end subroutine test_nmr

   subroutine gradient_error(json, ref, nat, err)
      !! The largest difference between the JSON's gradient (nat rows) and `ref` (3, nat)
      type(json_file), intent(inout) :: json
      integer, intent(in) :: nat
      real(dp), intent(in) :: ref(3, nat)
      real(dp), intent(out) :: err
      real(dp), allocatable :: row(:)
      integer :: ia
      logical :: found
      err = huge(1.0_dp)
      do ia = 1, nat
         call json%get('gradient('//to_string(ia)//')', row, found)
         if (.not. found) return
         if (ia == 1) err = 0.0_dp
         err = max(err, maxval(abs(row - ref(:, ia))))
      end do
   end subroutine gradient_error

   subroutine test_grid_response(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp) :: ref(3, 3), err_pulay, err_full
      integer :: rc, u, nat, nao
      logical :: flag, found
      character(len=*), parameter :: ARGS = 'water.xyz -b basis_sets/cc-pvdz.json --func pbe --grid 3 --grad '// &
                                            '--econv 1e-12 --gconv 1e-11 --thresh 1e-12'
      call ref_require('dft_grad_water_pbe_ccpvdz_sph.ref', u)
      call ref_read_int(u, 'NAT', nat)
      call ref_read_int(u, 'NAO', nao)
      call ref_read_matrix(u, 'GRAD', 3, 3, ref)
      call ref_close(u)
      call terco(ARGS//' --no-grad-grid-response', 'pulay', rc)
      call check(error, rc == 0, "the Pulay-only run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('pulay', json, error)
      if (allocated(error)) return
      call json%get('gradient grid response', flag, found)
      call check(error, found .and. .not. flag, "the file does not say the grid response was off")
      if (allocated(error)) return
      call gradient_error(json, ref, nat, err_pulay)
      call json%destroy()
      call check(error, err_pulay < TOL_GRADIENT, "the Pulay-only gradient differs from pyscf's by "// &
                 to_string(err_pulay, "es10.2"))
      if (allocated(error)) return
      call terco(ARGS, 'response', rc)
      call check(error, rc == 0, "the default run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('response', json, error)
      if (allocated(error)) return
      call json%get('gradient grid response', flag, found)
      call check(error, found .and. flag, "the default run does not say the grid response was on")
      if (allocated(error)) return
      call gradient_error(json, ref, nat, err_full)
      call json%destroy()
      call check(error, err_full > 100.0_dp*err_pulay .and. err_full > 1.0e-7_dp, &
                 "the grid response did not move the gradient from the Pulay-only reference ("// &
                 to_string(err_full, "es10.2")//")")
   end subroutine test_grid_response

   subroutine test_toml_keys(error)
      !! [driver] polarizability and [dft] gradient_grid_response are the flags' keys: the echo shows them.
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      integer :: rc, u
      logical :: flag, found
      call execute_command_line('mkdir -p '//work_dir, exitstat=rc, wait=.true.)
      ! The geometry is relative to the file: copy the inputs next to it instead.
      call execute_command_line('cp -f water.xyz '//work_dir//'/water.xyz && mkdir -p '//work_dir//'/basis_sets && '// &
                                'cp -f basis_sets/sto-3g.json '//work_dir//'/basis_sets/sto-3g.json', exitstat=rc, wait=.true.)
      open (newunit=u, file=work_dir//'/keys.toml', status='replace', action='write')
      write (u, '(a)') '[molecule]'
      write (u, '(a)') 'geometry = "water.xyz"'
      write (u, '(a)') '[basis]'
      write (u, '(a)') 'main = "basis_sets/sto-3g.json"'
      write (u, '(a)') 'cartesian = true'
      write (u, '(a)') '[dft]'
      write (u, '(a)') 'gradient_grid_response = false'
      write (u, '(a)') '[driver]'
      write (u, '(a)') 'polarizability = true'
      write (u, '(a)') '[output]'
      write (u, '(a)') 'json = "keys.json"'
      write (u, '(a)') 'silent = true'
      close (u)
      call execute_command_line(cli_exe//' '//work_dir//'/keys.toml > '//work_dir//'/keys.out 2>&1', exitstat=rc, wait=.true.)
      call check(error, rc == 0, "the TOML run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call json%initialize()
      call json%load(filename=work_dir//'/keys.json')
      call json%get('input.driver.polarizability', flag, found)
      call check(error, found .and. flag, "input.driver.polarizability is not true")
      if (allocated(error)) return
      call json%get('input.dft.gradient_grid_response', flag, found)
      call check(error, found .and. .not. flag, "input.dft.gradient_grid_response is not false")
      if (allocated(error)) return
      call check(error, get_real(json, 'polarizability.isotropic') > 0.0_dp, "no polarizability in the JSON")
      call json%destroy()
   end subroutine test_toml_keys

   subroutine expect_error(error, name, rc, stage, code, says)
      !! The file `name` says status error, from `stage`, with the machine-readable `code`, and a message; the exit
      !! status is 1. The message is not compared, the code being the interface, but it holds `says` if that is given:
      !! a message whose length the compiler mispassed is cut to a character or two.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: name, stage, code
      integer, intent(in) :: rc
      character(len=*), intent(in), optional :: says
      type(json_file) :: json
      character(len=:), allocatable :: message
      call check(error, rc == 1, "exit status "//to_string(rc)//", not 1")
      if (allocated(error)) return
      call load(name, json, error)
      if (allocated(error)) return
      call check(error, get_text(json, 'status') == 'error', "status is "//get_text(json, 'status'))
      if (allocated(error)) return
      call check(error, get_text(json, 'error.stage') == stage, "stage is "//get_text(json, 'error.stage')//", not "//stage)
      if (allocated(error)) return
      call check(error, get_text(json, 'error.code') == code, "code is "//get_text(json, 'error.code')//", not "//code)
      if (allocated(error)) return
      message = get_text(json, 'error.message')
      call check(error, len(message) > 0 .and. message /= '<missing>', "the error has no message")
      if (allocated(error)) return
      if (present(says)) then
         call check(error, index(message, says) > 0, "the message does not say '"//says//"': "//message)
         if (allocated(error)) return
      end if
      call check(error, get_real(json, 'schema_version') == 1.0_dp, "the error file has no schema_version 1")
      call json%destroy()
   end subroutine expect_error

   subroutine test_error_input(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: rc
      call terco('water.xyz -b basis_sets/6-31g.json --guess bogus', 'bad_guess', rc)
      call expect_error(error, 'bad_guess', rc, 'input', 'unknown_guess')
      if (allocated(error)) return
      call terco('water.xyz -b basis_sets/6-31g.json --no-such-option', 'bad_option', rc)
      call expect_error(error, 'bad_option', rc, 'input', 'invalid_option')
   end subroutine test_error_input

   subroutine test_error_toml(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: rc, u
      call execute_command_line('mkdir -p '//work_dir, exitstat=rc, wait=.true.)
      open (newunit=u, file=work_dir//'/bad.toml', status='replace', action='write')
      write (u, '(a)') '[molecule]'
      write (u, '(a)') 'geometry = "water.xyz"'
      write (u, '(a)') '[scf]'
      write (u, '(a)') 'energy_tolerance = 1e-8'
      close (u)
      ! --json on the command line: the file is refused before anything is parsed, and still gets its JSON
      call execute_command_line(cli_exe//' '//work_dir//'/bad.toml --json '//work_dir//'/bad_toml.json > '// &
                                work_dir//'/bad_toml.out 2>&1', exitstat=rc, wait=.true.)
      call expect_error(error, 'bad_toml', rc, 'input', 'invalid_input_file')
   end subroutine test_error_toml

   subroutine test_error_stage(error)
      !! What trc_run_polarizability refuses is refused before the SCF, from stage input, with code unsupported.
      type(error_type), allocatable, intent(out) :: error
      integer :: rc
      character(len=:), allocatable :: out
      ! cc-pVDZ is spherical: the response is Cartesian-only (found once the basis is loaded)
      call terco('water.xyz -b basis_sets/cc-pvdz.json --polarizability', 'sph', rc)
      call expect_error(error, 'sph', rc, 'input', 'unsupported')
      if (allocated(error)) return
      out = slurp(work_dir//'/sph.out')
      call check(error, index(out, 'Cartesian-only') > 0, "the refusal does not say why")
      if (allocated(error)) return
      call terco('water.xyz -b basis_sets/6-31g.json --cart --polarizability --df', 'pdf', rc)
      call expect_error(error, 'pdf', rc, 'input', 'unsupported')
      if (allocated(error)) return
      call terco('water.xyz -b basis_sets/6-31g.json --cart --polarizability --pcm cpcm --eps 78.3', 'ppcm', rc)
      call expect_error(error, 'ppcm', rc, 'input', 'unsupported')
      if (allocated(error)) return
      call terco('water.xyz -b basis_sets/6-31g.json --cart --polarizability --rimp2', 'primp2', rc)
      call expect_error(error, 'primp2', rc, 'input', 'unsupported')
      if (allocated(error)) return
      call terco('water.xyz -b basis_sets/6-31g.json --cart --polarizability --symmetry c2v', 'psym', rc)
      call expect_error(error, 'psym', rc, 'input', 'unsupported')
      if (allocated(error)) return
      call terco('water.xyz -b basis_sets/6-31g.json --cart --polarizability --func pbe --uhf 2', 'puks', rc)
      call expect_error(error, 'puks', rc, 'input', 'unsupported')
   end subroutine test_error_stage

   subroutine test_json_missing_value(error)
      !! `--json --guess bogus` used to write the error file to ./--guess; `--json=` ran and wrote nothing.
      type(error_type), allocatable, intent(out) :: error
      integer :: rc
      logical :: exists
      call execute_command_line('mkdir -p '//work_dir//' && '//cli_exe//' water.xyz -b basis_sets/6-31g.json --json --guess '// &
                                'bogus > '//work_dir//'/json_missing.out 2>&1', exitstat=rc, wait=.true.)
      call check(error, rc == 1, "exit status "//to_string(rc)//", not 1")
      if (allocated(error)) return
      inquire (file='--guess', exist=exists)
      call check(error, .not. exists, "a file named --guess was written")
      if (allocated(error)) return
      call check(error, index(slurp(work_dir//'/json_missing.out'), '--json needs a file name') > 0, &
                 "the refusal does not name --json")
      if (allocated(error)) return
      ! an empty value is no file name either: refused, not a run that writes nothing
      call execute_command_line(cli_exe//' water.xyz -b basis_sets/sto-3g.json --silent --json= > '//work_dir// &
                                '/json_empty.out 2>&1', exitstat=rc, wait=.true.)
      call check(error, rc == 1, "--json= exited "//to_string(rc)//", not 1")
      if (allocated(error)) return
      call check(error, index(slurp(work_dir//'/json_empty.out'), '--json needs a file name') > 0, &
                 "the refusal of --json= does not name --json")
      if (allocated(error)) return
      ! the other forms still work
      call execute_command_line(cli_exe//' water.xyz -b basis_sets/6-31g.json --silent --json='//work_dir// &
                                '/eq.json > '//work_dir//'/eq.out 2>&1', exitstat=rc, wait=.true.)
      call check(error, rc == 0, "--json=path failed, exit status "//to_string(rc))
   end subroutine test_json_missing_value

   subroutine test_triples_failed(error)
      !! A (T) refused after a converged RI-CCSD exits 1, so the file says "error" (code triples_failed, stage ccsd)
      !! and keeps the RI-CCSD energies. 1e-6 GiB is 1073 bytes, below one tiled water triple (48*4^3 bytes).
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      logical :: converged, found
      integer :: rc
      if (DF_LMAX < 1 .or. DF_LMAX_AUX < 3) then
         print "(a)", "SKIP: this build's density-fitting ceilings are below cc-pVDZ-RIFIT"
         return
      end if
      call terco('water.xyz -b basis_sets/6-31g.json --aux basis_sets/cc-pvdz-rifit.json --riccsd-t --cc-triples tiled '// &
                 '--cc-triples-budget 1e-6', 't_failed', rc)
      call expect_error(error, 't_failed', rc, 'ccsd', 'triples_failed')
      if (allocated(error)) return
      call load('t_failed', json, error)
      if (allocated(error)) return
      call json%get('ri-ccsd converged', converged, found)
      call check(error, found .and. converged, "the RI-CCSD of a failed (T) is not reported as converged")
      if (allocated(error)) return
      call check(error, get_real(json, 'ri-ccsd correlation energy') < 0.0_dp, "the RI-CCSD energy of a failed (T) is gone")
      call json%destroy()
   end subroutine test_triples_failed

   subroutine test_grad_grid_response_scope(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      character(len=:), allocatable :: out
      integer :: rc
      logical :: found
      ! RI-MP2 over a Kohn-Sham reference: the gradient always differentiates the grid, so no switch is reported
      call terco('water.xyz -b basis_sets/6-31g.json --aux basis_sets/cc-pvdz-rifit.json --func b2plyp --rimp2 --grad '// &
                 '--no-grad-grid-response', 'dhgrid', rc)
      call check(error, rc == 0, "the double-hybrid gradient run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('dhgrid', json, error)
      if (allocated(error)) return
      found = json%valid_path('gradient grid response')
      call check(error, .not. found, "a double-hybrid gradient reports 'gradient grid response'")
      call json%destroy()
      if (allocated(error)) return
      out = slurp(work_dir//'/dhgrid.out')
      call check(error, index(out, 'has no effect on the RI-MP2/double-hybrid gradient') > 0, "no warning for the double hybrid")
      if (allocated(error)) return
      ! the plain Kohn-Sham gradient still carries it, and warns for --opt-free runs not at all
      call terco('water.xyz -b basis_sets/6-31g.json --func pbe --grad --no-grad-grid-response', 'ksgrid', rc)
      call load('ksgrid', json, error)
      if (allocated(error)) return
      found = json%valid_path('gradient grid response')
      call check(error, found, "the Kohn-Sham gradient lost 'gradient grid response'")
      call json%destroy()
      if (allocated(error)) return
      call check(error, index(slurp(work_dir//'/ksgrid.out'), 'no effect') == 0, "a warning for the Kohn-Sham gradient")
      if (allocated(error)) return
      ! with --hessian the Pulay-only gradient is not the energy's derivative: said, not silent
      call terco('water.xyz -b basis_sets/6-31g.json --func pbe --hessian --iterations 1 --no-grad-grid-response', 'hessgrid', rc)
      call check(error, index(slurp(work_dir//'/hessgrid.out'), 'not the derivative of the energy') > 0, &
                 "no warning for the Pulay-only gradient under --hessian")
      if (allocated(error)) return
      ! RI-MP2 over a Kohn-Sham reference under --hessian: its gradient differentiates the grid, so "no effect", not
      ! the Pulay-only warning
      call terco('water.xyz -b basis_sets/6-31g.json --aux basis_sets/cc-pvdz-rifit.json --func pbe --rimp2 --hessian '// &
                 '--iterations 1 --no-grad-grid-response', 'rimp2hess', rc)
      out = slurp(work_dir//'/rimp2hess.out')
      call check(error, index(out, 'has no effect on the RI-MP2/double-hybrid gradient') > 0, "no 'no effect' warning")
      if (allocated(error)) return
      call check(error, index(out, 'not the derivative of the energy') == 0, "the false Pulay-only warning is printed")
   end subroutine test_grad_grid_response_scope

   subroutine test_docs_list_codes(error)
      !! docs/sphinx/output.md has one row, with the same meaning, for every code and stage in trc_run_codes' tables.
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: text
      integer :: i
      text = slurp('../docs/sphinx/output.md')
      call check(error, len(text) > 0, "cannot read docs/sphinx/output.md")
      if (allocated(error)) return
      do i = 1, size(RUN_ERROR_CODES)
         call check(error, index(text, '| `'//trim(RUN_ERROR_CODES(i)%name)//'` | '//trim(RUN_ERROR_CODES(i)%meaning)//' |') > 0, &
                    "error code "//trim(RUN_ERROR_CODES(i)%name)//" is not documented with its meaning")
         if (allocated(error)) return
      end do
      do i = 1, size(RUN_STAGES)
         call check(error, index(text, '| `'//trim(RUN_STAGES(i)%name)//'` | '//trim(RUN_STAGES(i)%meaning)//' |') > 0, &
                    "stage "//trim(RUN_STAGES(i)%name)//" is not documented with its meaning")
         if (allocated(error)) return
      end do
   end subroutine test_docs_list_codes

end module check_cli_json_suite

program check_cli_json
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_json_suite, only: collect_cli_json, cli_exe, work_dir
   implicit none
   character(len=1024) :: arg
   integer :: stat
   call get_command_argument(1, arg); cli_exe = trim(arg)
   call get_command_argument(2, arg); work_dir = trim(arg)
   if (len(cli_exe) == 0 .or. len(work_dir) == 0) then
      write (error_unit, "(a)") "check_cli_json: usage: check_cli_json <terco CLI> <scratch dir>"
      error stop 1
   end if
   stat = 0
   call run_testsuite(collect_cli_json, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_json
