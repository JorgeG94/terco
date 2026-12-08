module check_cli_uccsd_suite
   !!
   !! The open-shell RI-CCSD(T) through the real `terco` binary: `--riccsd-t` on an odd-electron molecule (no flag
   !! needed) and with `--uhf N`, the energy box, the SUMMARY rows, the --json keys of an open shell, the exit status of
   !! a run that does not converge and of a (T) that refuses, every refusal the command line adds for an open shell,
   !! and a closed shell still on the restricted solver.
   !!
   !! Reference. NH2 (an odd electron count: UHF by default) and triplet O2 (--uhf 2), cc-pVDZ with cc-pVDZ-RIFIT, the
   !! frozen core by element (the default: 1 for NH2, 2 for O2, the anchors' counts), the geometries of test/nh2.xyz and
   !! test/o2.xyz: pyscf's DF-UCCSD(T) in test/pyscf_refs/uccsd_ints_{nh2,o2}.ref. The runs converge the UHF with
   !! --econv 1e-12 --gconv 1e-12 and the coupled-cluster iteration with --cc-econv 1e-12 --cc-tconv 1e-10, and are
   !! compared with check_capi_uccsd's tolerances: the MP2 parts and E_CCSD 1e-10, E(T) 3e-12, the CCSD(T) total
   !! 3e-11; the energy box prints 12 decimals, so its values get the 5e-13 of that rounding on top.
   !!
   !! Cases:
   !!   - NH2 --riccsd-t: the JSON energies, spin parts and spaces against pyscf; the box against the JSON; the
   !!     SUMMARY's open-shell rows present and aligned; "method" UHF and "ri-ccsd unrestricted" true;
   !!   - triplet O2 --uhf 2 --riccsd-t: the JSON energies against pyscf;
   !!   - --cc-triples reference gives the (T) of auto, every spin case to 1e-12;
   !!   - --cc-iterations 2: exit status 2, NOT CONVERGED, the library's message, no totals or (T) in the JSON;
   !!   - a (T) that refuses after a converged RI-CCSD (--cc-triples-budget 1e-9 GiB, one byte, below one triple of
   !!     the GEMM routine that auto runs in every build): the warning before the iterations, exit 1, the RI-CCSD kept,
   !!     "(T) FAILED", the reason in the JSON and on the error stream;
   !!   - refusals, each by its message: --cc-ladder assembled / direct, --cc-triples tiled / ijk / vtile / vblock,
   !!     --cc-vv-stream on and --cc-vv-shared on (closed-shell options), --frozen leaving the
   !!     beta spin of a quartet empty while the alpha spin keeps three, --frozen leaving nothing, a functional (UKS),
   !!     --grad, triplet H2 (no beta electron, two alpha ones), and the frozen core counted by element (-1) larger
   !!     than a spin's occupied count (Li, --uhf 3); every one of them before the SCF (no SCF iteration printed).
   !!     More than one rank is refused too, but this check runs one process and does not exercise it;
   !!   - fewer than two correlated electrons: the hydrogen atom, and Li with its 1s frozen (by element, the default),
   !!     run, exit 0 and report every correlation energy exactly 0 (MP2 and its parts, CCSD, (T) and its cases), the
   !!     totals equal to the SCF energy, converged in 0 iterations, with the log line that says why;
   !!   - closed-shell continuity: water --riccsd-t has none of the open-shell keys and pyscf's DF-CCSD(T) energy.
   !!
   !! Arguments: the terco executable and a scratch directory. A build whose density-fitting ceilings are below the
   !! cc-pVDZ / cc-pVDZ-RIFIT shells prints SKIP. A test-drive suite.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, test_failed, check
   use trc_df_kernels, only: DF_LMAX, DF_LMAX_AUX
   use uccsd_ref_energies, only: uccsd_refs_t, read_uccsd_refs
   use rccsd_ref_energies, only: rccsd_refs_t, read_rccsd_refs
   implicit none
   private
   public :: collect_cli_uccsd, cli_exe, work_dir, supported

   character(len=:), allocatable :: cli_exe
      !! The terco CLI binary, from the command line.
   character(len=:), allocatable :: work_dir
      !! A scratch directory this check owns; the runs happen in its `case/` subdirectory.
   real(dp), parameter :: TOL_MP2 = 1.0e-10_dp
   real(dp), parameter :: TOL_CORR = 1.0e-10_dp
   real(dp), parameter :: TOL_T = 3.0e-12_dp
   real(dp), parameter :: TOL_TOTAL = 3.0e-11_dp
   real(dp), parameter :: TOL_ROUTINES = 1.0e-12_dp
   real(dp), parameter :: PRINT_ROUNDING = 5.0e-13_dp
   !! half a unit of the 12th decimal the energy box prints
   character(len=*), parameter :: BASIS = ' -b basis_sets/cc-pvdz.json --aux basis_sets/cc-pvdz-rifit.json'// &
                                         ' --econv 1e-12 --gconv 1e-12 --no-incremental'
   character(len=*), parameter :: NH2 = ' nh2.xyz'//BASIS
   character(len=*), parameter :: TIGHT = ' --cc-econv 1e-12 --cc-tconv 1e-10'
   character(len=*), parameter :: SPIN_KEYS(4) = [character(len=19) :: "ri-ccsd triples aaa", "ri-ccsd triples bbb", &
                                                  "ri-ccsd triples aab", "ri-ccsd triples abb"]

contains

   subroutine collect_cli_uccsd(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("nh2 --riccsd-t: JSON, box and summary match pyscf", test_nh2), &
                  new_unittest("triplet o2 --uhf 2 --riccsd-t matches pyscf", test_o2), &
                  new_unittest("--cc-triples reference gives the (T) of auto", test_reference), &
                  new_unittest("a CCSD that does not converge is unmistakable and exits 2", test_noconv), &
                  new_unittest("a (T) that refuses after a converged RI-CCSD keeps the RI-CCSD and exits 1", &
                               test_triples_failed), &
                  new_unittest("the open-shell refusals, each by its message", test_refusals), &
                  new_unittest("H atom and frozen-core Li: exactly zero correlation, exit 0", test_uncorrelated), &
                  new_unittest("closed-shell water has no open-shell keys and the restricted energy", test_closed) &
                  ]
   end subroutine collect_cli_uccsd

   function supported() result(ok)
      logical :: ok
      ok = DF_LMAX >= 2 .and. DF_LMAX_AUX >= 3
   end function supported

   subroutine setup()
      !! case/ with the geometries and the two basis files
      integer :: rc
      call run('mkdir -p '//work_dir//'/case/basis_sets', rc)
      call run('cp -f nh2.xyz o2.xyz '//work_dir//'/case/', rc)
      call run('cp -f hirshfeld_water.xyz '//work_dir//'/case/water.xyz', rc)
      call run('cp -f basis_sets/cc-pvdz.json basis_sets/cc-pvdz-rifit.json '//work_dir//'/case/basis_sets/', rc)
      call run('printf "1\nhydrogen atom\nH 0.0 0.0 0.0\n" > '//work_dir//'/case/h.xyz', rc)
      call run('printf "1\nlithium atom\nLi 0.0 0.0 0.0\n" > '//work_dir//'/case/li.xyz', rc)
      call run('printf "2\nhydrogen molecule\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n" > '//work_dir//'/case/h2.xyz', rc)
   end subroutine setup

   subroutine run(cmd, rc)
      character(len=*), intent(in) :: cmd
      integer, intent(out) :: rc
      rc = 0
      call execute_command_line(cmd, exitstat=rc, wait=.true.)
   end subroutine run

   subroutine terco(args, name, rc)
      !! `terco args` in case/, stdout and stderr to case/<name>.out, the JSON to case/<name>.json
      character(len=*), intent(in) :: args, name
      integer, intent(out) :: rc
      call run('cd '//work_dir//'/case && rm -f '//name//'.json && '//cli_exe//args//' --json '//name//'.json > '// &
               name//'.out 2>&1', rc)
   end subroutine terco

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

   function has_text(name, needle) result(found)
      character(len=*), intent(in) :: name, needle
      logical :: found
      found = index(slurp(work_dir//'/case/'//name//'.out'), needle) > 0
   end function has_text

   subroutine json_real(name, key, value, found)
      character(len=*), intent(in) :: name, key
      real(dp), intent(out) :: value
      logical, intent(out) :: found
      type(json_file) :: json
      value = 0.0_dp
      call json%initialize()
      call json%load(filename=work_dir//'/case/'//name//'.json')
      call json%get(key, value, found)
      call json%destroy()
   end subroutine json_real

   subroutine json_int(name, key, value, found)
      character(len=*), intent(in) :: name, key
      integer, intent(out) :: value
      logical, intent(out) :: found
      type(json_file) :: json
      value = 0
      call json%initialize()
      call json%load(filename=work_dir//'/case/'//name//'.json')
      call json%get(key, value, found)
      call json%destroy()
   end subroutine json_int

   subroutine json_logical(name, key, value, found)
      character(len=*), intent(in) :: name, key
      logical, intent(out) :: value, found
      type(json_file) :: json
      value = .false.
      call json%initialize()
      call json%load(filename=work_dir//'/case/'//name//'.json')
      call json%get(key, value, found)
      call json%destroy()
   end subroutine json_logical

   subroutine json_string(name, key, value, found)
      character(len=*), intent(in) :: name, key
      character(len=:), allocatable, intent(out) :: value
      logical, intent(out) :: found
      type(json_file) :: json
      call json%initialize()
      call json%load(filename=work_dir//'/case/'//name//'.json')
      call json%get(key, value, found)
      call json%destroy()
      if (.not. allocated(value)) value = ""
   end subroutine json_string

   subroutine box_value(name, label, value, found)
      !! The number after `label` on a line of the energy box of case/<name>.out
      character(len=*), intent(in) :: name, label
      real(dp), intent(out) :: value
      logical, intent(out) :: found
      character(len=:), allocatable :: text
      integer :: i, j, ios
      value = 0.0_dp
      found = .false.
      text = slurp(work_dir//'/case/'//name//'.out')
      i = index(text, "| "//repeat(" ", max(0, 24 - len(label)))//label)
      if (i == 0) return
      j = i + 2 + max(len(label), 24)
      read (text(j:), *, iostat=ios) value
      found = ios == 0
   end subroutine box_value

   function summary_rows_aligned(name) result(aligned)
      !! Every row of the SUMMARY block (the lines that start "   ::") is as wide as the first one
      character(len=*), intent(in) :: name
      logical :: aligned
      character(len=:), allocatable :: text
      integer :: pos, eol, width, first_width, nrows

      text = slurp(work_dir//'/case/'//name//'.out')
      aligned = .true.
      first_width = -1
      nrows = 0
      pos = 1
      do while (pos <= len(text))
         eol = index(text(pos:), new_line("a"))
         if (eol == 0) eol = len(text) - pos + 2
         if (eol - 1 >= 5) then
            if (text(pos:pos + 4) == "   ::") then
               width = len_trim(text(pos:pos + eol - 2))
               nrows = nrows + 1
               if (first_width < 0) first_width = width
               if (width /= first_width) aligned = .false.
            end if
         end if
         pos = pos + eol
      end do
      if (nrows < 10) aligned = .false.
   end function summary_rows_aligned

   subroutine require_run(error, args, name, ok)
      !! The CLI run succeeded (exit 0)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: args, name
      logical, intent(out) :: ok
      integer :: rc
      call terco(args, name, rc)
      ok = rc == 0
      if (.not. ok) call test_failed(error, "terco"//args//" exited "//to_string(rc)//" (see case/"//name//".out)")
   end subroutine require_run

   subroutine near(error, label, x, ref, tol, found)
      !! `found` and |x - ref| < tol, with both numbers in the message
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: label
      real(dp), intent(in) :: x, ref, tol
      logical, intent(in) :: found
      if (allocated(error)) return
      call check(error, found, label//": not found")
      if (allocated(error)) return
      call check(error, abs(x - ref) < tol, label//" "//to_string(x, "f22.14")//" vs "//to_string(ref, "f22.14")// &
                 ", |difference| "//to_string(abs(x - ref), "es9.2")//" (tolerance "//to_string(tol, "es8.1")//")")
   end subroutine near

   subroutine compare_to_reference(error, name, refname, label)
      !! The JSON of case/<name>.json against the anchor `refname`: the MP2 parts, E_CCSD, (T) and its spin cases,
      !! the totals, the spaces of each spin
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: name, refname, label
      type(uccsd_refs_t) :: refs
      real(dp) :: v, cases(4), e_t
      logical :: f, unrestricted
      integer :: k, n

      call read_uccsd_refs(refname, refs)
      call json_logical(name, "ri-ccsd unrestricted", unrestricted, f)
      call check(error, f .and. unrestricted, label//': no "ri-ccsd unrestricted": true in case/'//name//".json")
      if (allocated(error)) return
      call json_real(name, "ri-mp2 alpha-alpha energy", v, f)
      call near(error, label//": RI-MP2 aa", v, refs%e_mp2_aa, TOL_MP2, f)
      call json_real(name, "ri-mp2 beta-beta energy", v, f)
      call near(error, label//": RI-MP2 bb", v, refs%e_mp2_bb, TOL_MP2, f)
      call json_real(name, "ri-mp2 alpha-beta energy", v, f)
      call near(error, label//": RI-MP2 ab", v, refs%e_mp2_ab, TOL_MP2, f)
      call json_real(name, "ri-mp2 correlation energy", v, f)
      call near(error, label//": RI-MP2", v, refs%e_mp2_aa + refs%e_mp2_bb + refs%e_mp2_ab, TOL_MP2, f)
      call json_real(name, "ri-ccsd correlation energy", v, f)
      call near(error, label//": E_CCSD", v, refs%e_ccsd_corr, TOL_CORR, f)
      call json_real(name, "ri-ccsd total energy", v, f)
      call near(error, label//": CCSD total", v, refs%e_scf + refs%e_ccsd_corr, TOL_TOTAL, f)
      call json_real(name, "ri-ccsd triples correction", e_t, f)
      call near(error, label//": E(T)", e_t, refs%e_t, TOL_T, f)
      call json_real(name, "ri-ccsd triples total energy", v, f)
      call near(error, label//": CCSD(T) total", v, refs%e_ccsd_t, TOL_TOTAL, f)
      do k = 1, 4
         call json_real(name, trim(SPIN_KEYS(k)), cases(k), f)
         call check(error, f .and. cases(k) < 0.0_dp, label//": "//trim(SPIN_KEYS(k))//" missing or not negative")
         if (allocated(error)) return
      end do
      call near(error, label//": E(T) against its spin cases", sum(cases), e_t, 1.0e-13_dp, .true.)
      call json_int(name, "ri-ccsd frozen core orbitals", n, f)
      call check(error, f .and. n == refs%nfrozen, label//": frozen core "//to_string(n)//", the anchor's "// &
                 to_string(refs%nfrozen))
      if (allocated(error)) return
      call json_int(name, "ri-ccsd active occupied alpha", n, f)
      call check(error, f .and. n == refs%noa, label//": active occupied alpha "//to_string(n))
      if (allocated(error)) return
      call json_int(name, "ri-ccsd active occupied beta", n, f)
      call check(error, f .and. n == refs%nob, label//": active occupied beta "//to_string(n))
      if (allocated(error)) return
      call json_int(name, "ri-ccsd virtual orbitals alpha", n, f)
      call check(error, f .and. n == refs%nva, label//": virtual orbitals alpha "//to_string(n))
      if (allocated(error)) return
      call json_int(name, "ri-ccsd virtual orbitals beta", n, f)
      call check(error, f .and. n == refs%nvb, label//": virtual orbitals beta "//to_string(n))
      if (allocated(error)) return
      call json_int(name, "ri-ccsd auxiliary functions", n, f)
      call check(error, f .and. n == refs%naux, label//": auxiliary functions "//to_string(n))
   end subroutine compare_to_reference

   subroutine test_nh2(error)
      type(error_type), allocatable, intent(out) :: error
      type(uccsd_refs_t) :: refs
      character(len=:), allocatable :: text
      real(dp) :: v, e_json
      logical :: ok, found

      if (.not. supported()) return
      call setup()
      ! no --uhf: nine electrons cannot all be paired, so the run is UHF with one unpaired electron
      call require_run(error, NH2//' --riccsd-t'//TIGHT, 'nh2', ok)
      if (.not. ok) return
      call compare_to_reference(error, 'nh2', "uccsd_ints_nh2.ref", "nh2")
      if (allocated(error)) return
      call read_uccsd_refs("uccsd_ints_nh2.ref", refs)
      call json_string('nh2', "method", text, found)
      call check(error, found .and. text == "UHF", 'the JSON "method" is "'//text//'", not UHF')
      if (allocated(error)) return
      call box_value('nh2', "RI-CCSD CORRELATION", v, found)
      call json_real('nh2', "ri-ccsd correlation energy", e_json, ok)
      call near(error, "the box's RI-CCSD CORRELATION against the JSON", v, e_json, PRINT_ROUNDING + 1.0e-14_dp, &
                found .and. ok)
      call box_value('nh2', "RI-CCSD (T) CORRECTION", v, found)
      call near(error, "the box's (T) CORRECTION", v, refs%e_t, TOL_T + PRINT_ROUNDING, found)
      call box_value('nh2', "TOTAL RI-CCSD(T) ENERGY", v, found)
      call near(error, "the box's TOTAL RI-CCSD(T) ENERGY", v, refs%e_ccsd_t, TOL_TOTAL + PRINT_ROUNDING, found)
      call box_value('nh2', "RI-MP2 CORRELATION", v, found)
      call near(error, "the box's RI-MP2 CORRELATION", v, refs%e_mp2_aa + refs%e_mp2_bb + refs%e_mp2_ab, &
                TOL_MP2 + PRINT_ROUNDING, found)
      if (allocated(error)) return
      call check(error, has_text('nh2', "RI-CCSD(T) (open shell, UHF reference)"), &
                 "the header does not say the RI-CCSD(T) is open-shell")
      if (allocated(error)) return
      call check(error, has_text('nh2', "ri-ccsd active occ. a") .and. has_text('nh2', "ri-ccsd active occ. b") .and. &
                 has_text('nh2', "ri-ccsd virtuals a") .and. has_text('nh2', "ri-ccsd virtuals b") .and. &
                 has_text('nh2', "ri-mp2 opposite spin") .and. has_text('nh2', "ri-mp2 same spin") .and. &
                 has_text('nh2', "ri-ccsd (t) aaa") .and. has_text('nh2', "ri-ccsd (t) abb") .and. &
                 has_text('nh2', "ri-ccsd(t) total"), "the SUMMARY lacks an open-shell row (case/nh2.out)")
      if (allocated(error)) return
      call check(error, summary_rows_aligned('nh2'), "a SUMMARY row sticks out of the box (case/nh2.out)")
   end subroutine test_nh2

   subroutine test_o2(error)
      type(error_type), allocatable, intent(out) :: error
      logical :: ok

      if (.not. supported()) return
      call setup()
      call require_run(error, ' o2.xyz'//BASIS//' --uhf 2 --riccsd-t'//TIGHT, 'o2', ok)
      if (.not. ok) return
      call compare_to_reference(error, 'o2', "uccsd_ints_o2.ref", "o2 triplet")
   end subroutine test_o2

   subroutine test_reference(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: a(4), b(4)
      logical :: ok, f1, f2
      integer :: k

      if (.not. supported()) return
      call setup()
      call require_run(error, NH2//' --riccsd-t'//TIGHT//' --cc-triples auto', 'r_auto', ok)
      if (.not. ok) return
      call require_run(error, NH2//' --riccsd-t'//TIGHT//' --cc-triples reference', 'r_ref', ok)
      if (.not. ok) return
      do k = 1, 4
         call json_real('r_auto', trim(SPIN_KEYS(k)), a(k), f1)
         call json_real('r_ref', trim(SPIN_KEYS(k)), b(k), f2)
         call check(error, f1 .and. f2, trim(SPIN_KEYS(k))//" missing from a run")
         if (allocated(error)) return
      end do
      call check(error, maxval(abs(a - b)) < TOL_ROUTINES, "--cc-triples reference and auto differ by "// &
                 to_string(maxval(abs(a - b)), "es9.2")//" in a spin case")
   end subroutine test_reference

   subroutine test_noconv(error)
      type(error_type), allocatable, intent(out) :: error
      logical :: converged, found, f2
      real(dp) :: e, v
      integer :: rc, iterations

      if (.not. supported()) return
      call setup()
      call terco(NH2//' --riccsd-t --cc-iterations 2', 'noconv', rc)
      call check(error, rc == 2, "a CCSD that does not converge exited "//to_string(rc)//", not 2 (case/noconv.out)")
      if (allocated(error)) return
      call check(error, has_text('noconv', "RI-CCSD DID NOT CONVERGE") .and. has_text('noconv', "NOT CONVERGED"), &
                 "the box or the SUMMARY does not say the CCSD did not converge")
      if (allocated(error)) return
      call check(error, has_text('noconv', "not converged in 2 iterations"), "no error message with the count")
      if (allocated(error)) return
      call check(error, .not. has_text('noconv', "TOTAL RI-CCSD ENERGY") .and. .not. has_text('noconv', "(T) CORRECTION") &
                 .and. .not. has_text('noconv', "ri-ccsd (t) aaa"), "a total or a (T) is printed for an unconverged CCSD")
      if (allocated(error)) return
      call json_logical('noconv', "ri-ccsd converged", converged, found)
      call check(error, found .and. .not. converged, "the JSON does not say ccsd converged: false")
      if (allocated(error)) return
      call json_int('noconv', "ri-ccsd iterations", iterations, found)
      call check(error, found .and. iterations == 2, "the JSON ccsd iterations is "//to_string(iterations))
      if (allocated(error)) return
      call json_real('noconv', "ri-ccsd total energy", v, found)
      call json_real('noconv', "ri-ccsd triples correction", e, f2)
      call check(error, .not. found .and. .not. f2, "the JSON carries a total energy or a (T) correction of a failed CCSD")
      if (allocated(error)) return
      call json_real('noconv', "ri-mp2 alpha-beta energy", e, found)
      call check(error, found .and. e < 0.0_dp, "the MP2 parts are not in the JSON of an unconverged run")
   end subroutine test_noconv

   subroutine test_triples_failed(error)
      type(error_type), allocatable, intent(out) :: error
      type(uccsd_refs_t) :: refs
      character(len=:), allocatable :: reason
      real(dp) :: v
      logical :: found, f2
      integer :: rc

      if (.not. supported()) return
      call setup()
      call read_uccsd_refs("uccsd_ints_nh2.ref", refs)
      ! 1e-9 GiB is 1 byte
      call terco(NH2//' --riccsd-t --cc-triples-budget 1e-9'//TIGHT, 't_failed', rc)
      call check(error, rc == 1, "a refused (T) exited "//to_string(rc)//", not 1 (case/t_failed.out)")
      if (allocated(error)) return
      ! said before the iterations, not only after them (trc_run_rccsd's budget warning)
      call check(error, has_text('t_failed', "does not hold one triple of the open-shell GEMM routine"), &
                 "no warning before the iterations that the (T) budget holds no triple (case/t_failed.out)")
      if (allocated(error)) return
      call json_real('t_failed', "ri-ccsd correlation energy", v, found)
      call near(error, "after the (T) refusal: E_CCSD", v, refs%e_ccsd_corr, TOL_CORR, found)
      call json_real('t_failed', "ri-ccsd total energy", v, found)
      call near(error, "after the (T) refusal: CCSD total", v, refs%e_scf + refs%e_ccsd_corr, TOL_TOTAL, found)
      if (allocated(error)) return
      call json_real('t_failed', "ri-ccsd triples correction", v, found)
      call json_real('t_failed', "ri-ccsd triples aaa", v, f2)
      call check(error, .not. found .and. .not. f2, "the JSON carries a (T) of a failed (T)")
      if (allocated(error)) return
      call json_string('t_failed', "ri-ccsd triples error", reason, found)
      call check(error, found .and. index(reason, "does not hold one occupied triple") > 0, &
                 'the JSON "ri-ccsd triples error" is "'//reason//'"')
      if (allocated(error)) return
      call check(error, has_text('t_failed', "(T) FAILED") .and. has_text('t_failed', "ri-ccsd (t) error") .and. &
                 .not. has_text('t_failed', "TOTAL RI-CCSD(T) ENERGY"), "the box or the SUMMARY misreports the failed (T)")
      if (allocated(error)) return
      call check(error, has_text('t_failed', "terco: trc_run_rccsd: (T) failed"), "the reason is not on the error stream")
   end subroutine test_triples_failed

   subroutine refused(error, args, name, reason)
      !! `terco args` exits non-zero and says `reason`
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: args, name, reason
      integer :: rc
      if (allocated(error)) return
      call terco(args, name, rc)
      call check(error, rc /= 0, "terco"//args//" was not refused (exit 0, case/"//name//".out)")
      if (allocated(error)) return
      call check(error, has_text(name, reason), "terco"//args//": the refusal does not contain '"//reason//"' (case/"// &
                 name//".out)")
      if (allocated(error)) return
      call check(error, .not. has_text(name, achar(0)), "terco"//args//": the output holds a null character (case/"// &
                 name//".out): a message was passed with a wrong length")
   end subroutine refused

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error

      if (.not. supported()) return
      call setup()
      call refused(error, NH2//' --riccsd --cc-ladder assembled', 'r_ladder', &
                   "--cc-ladder ([riccsd] ladder) assembled and direct are closed-shell ladders; an open shell "// &
                   "(--uhf 1) runs its own chunked ladder: use auto")
      call refused(error, NH2//' --riccsd --cc-ladder direct', 'r_ladder2', "are closed-shell ladders")
      call refused(error, NH2//' --riccsd-t --cc-triples tiled', 'r_tiled', &
                   "--cc-triples ([riccsd] triples) tiled, ijk, vtile and vblock are closed-shell routines; an open shell (--uhf 1) "// &
                   "has auto (its GEMM routine) and reference")
      call refused(error, NH2//' --riccsd-t --cc-triples ijk', 'r_ijk', &
                   "tiled, ijk, vtile and vblock are closed-shell routines")
      call refused(error, NH2//' --riccsd-t --cc-triples vtile', 'r_vtile', "vtile and vblock are closed-shell routines")
      call refused(error, NH2//' --riccsd-t --cc-triples vblock', 'r_vblock', "vtile and vblock are closed-shell routines")
      call refused(error, NH2//' --riccsd --cc-vv-stream on', 'r_stream', &
                   "--cc-vv-stream ([riccsd] vv_stream) on is a closed-shell option; an open shell (--uhf 1) builds "// &
                   "its own integrals: use auto or off")
      call refused(error, NH2//' --riccsd --cc-vv-shared on', 'r_shared', "--cc-vv-shared ([riccsd] vv_shared) on is a "// &
                   "closed-shell option")
      ! NH2 quartet: 6 alpha, 3 beta electrons; 3 frozen leave the beta spin empty and three alpha ones
      call refused(error, NH2//' --uhf 3 --riccsd --frozen 3', 'r_frozen_beta', &
                   "--frozen 3 leaves the beta spin of this open shell no correlated orbital (it has 3 occupied) "// &
                   "while the alpha spin keeps 3")
      call refused(error, NH2//' --riccsd --frozen 5', 'r_frozen', "--frozen 5 leaves no correlated orbital")
      call refused(error, NH2//' --riccsd -f pbe', 'r_func', "Hartree-Fock reference")
      call refused(error, NH2//' --riccsd --grad', 'r_grad', "has no analytic gradient")
      ! triplet H2: two alpha electrons, no beta one
      call refused(error, ' h2.xyz'//BASIS//' --uhf 2 --riccsd', 'r_h2_triplet', &
                   "this open shell (--uhf 2) has no beta electron and 2 correlated alpha ones; a spin without an "// &
                   "active occupied orbital is not supported yet")
      ! the frozen core counted by element (-1, the default: 1 for Li) resolved before the SCF: Li with all three
      ! electrons alpha has no beta orbital to freeze
      call refused(error, ' li.xyz'//BASIS//' --uhf 3 --riccsd', 'r_li_quartet', &
                   "the frozen core by element (1 orbitals) is more than the 0 occupied orbitals of the beta spin")
      if (allocated(error)) return
      call check(error, .not. has_text('r_h2_triplet', "E(total)") .and. .not. has_text('r_li_quartet', "E(total)") &
                 .and. .not. has_text('r_frozen_beta', "E(total)") &
                 .and. .not. has_text('r_vtile', "E(total)") .and. .not. has_text('r_vblock', "E(total)") &
                 .and. .not. has_text('r_stream', "E(total)") .and. .not. has_text('r_shared', "E(total)"), &
                 "a refusal came after an SCF iteration")
   end subroutine test_refusals

   subroutine test_uncorrelated(error)
      !! The H atom (one electron) and Li with its 1s frozen by element (one correlated electron): exit 0, every
      !! correlation energy exactly 0, the totals the SCF energy, 0 iterations, and the log line
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: ZERO_KEYS(11) = [character(len=26) :: "ri-mp2 correlation energy", &
                                                      "ri-mp2 alpha-alpha energy", "ri-mp2 beta-beta energy", &
                                                      "ri-mp2 alpha-beta energy", "ri-ccsd correlation energy", &
                                                      "ri-ccsd triples correction", "ri-ccsd triples aaa", &
                                                      "ri-ccsd triples bbb", "ri-ccsd triples aab", &
                                                      "ri-ccsd triples abb", "ri-ccsd t1 diagnostic"]
      character(len=*), parameter :: NAMES(2) = [character(len=2) :: "h ", "li"]
      real(dp) :: v, e_scf, e_tot
      logical :: ok, found, found2
      integer :: k, m, n

      if (.not. supported()) return
      call setup()
      do m = 1, 2
         call require_run(error, ' '//trim(NAMES(m))//'.xyz'//BASIS//' --riccsd-t', 'u_'//trim(NAMES(m)), ok)
         if (.not. ok) return
         call check(error, has_text('u_'//trim(NAMES(m)), "fewer than two correlated electrons"), &
                    trim(NAMES(m))//": no log line saying why the correlation is zero (case/u_"//trim(NAMES(m))//".out)")
         if (allocated(error)) return
         do k = 1, size(ZERO_KEYS)
            call json_real('u_'//trim(NAMES(m)), trim(ZERO_KEYS(k)), v, found)
            call check(error, found .and. v == 0.0_dp, trim(NAMES(m))//': "'//trim(ZERO_KEYS(k))//'" is '// &
                       to_string(v, "es12.4")//" (found "//merge("T", "F", found)//"), not exactly 0")
            if (allocated(error)) return
         end do
         call json_logical('u_'//trim(NAMES(m)), "ri-ccsd converged", ok, found)
         call json_int('u_'//trim(NAMES(m)), "ri-ccsd iterations", n, found2)
         call check(error, found .and. found2 .and. ok .and. n == 0, trim(NAMES(m))//": converged "// &
                    merge("T", "F", ok)//", "// &
                    to_string(n)//" iterations")
         if (allocated(error)) return
         call json_real('u_'//trim(NAMES(m)), "total energy", e_scf, found)
         call json_real('u_'//trim(NAMES(m)), "ri-ccsd triples total energy", e_tot, ok)
         call check(error, found .and. ok .and. e_tot == e_scf, trim(NAMES(m))//": the CCSD(T) total "// &
                    to_string(e_tot, "f20.12")//" is not the SCF energy "//to_string(e_scf, "f20.12"))
         if (allocated(error)) return
         call json_int('u_'//trim(NAMES(m)), "ri-ccsd active occupied alpha", n, found)
         call json_int('u_'//trim(NAMES(m)), "ri-ccsd active occupied beta", k, ok)
         call check(error, found .and. ok .and. n == 1 .and. k == 0, trim(NAMES(m))//": active occupied alpha "// &
                    to_string(n)//", beta "//to_string(k)//", not 1 and 0")
         if (allocated(error)) return
      end do
   end subroutine test_uncorrelated

   subroutine test_closed(error)
      type(error_type), allocatable, intent(out) :: error
      type(rccsd_refs_t) :: refs
      real(dp) :: v
      logical :: ok, found

      if (.not. supported()) return
      call setup()
      call read_rccsd_refs("rccsd_ints_w1.ref", refs)
      call require_run(error, ' water.xyz -b basis_sets/cc-pvdz.json --aux basis_sets/cc-pvdz-rifit.json'// &
                       ' --econv 1e-13 --gconv 1e-11 --no-incremental --frozen 1 --riccsd-t'//TIGHT, 'water', ok)
      if (.not. ok) return
      call json_logical('water', "ri-ccsd unrestricted", ok, found)
      call check(error, .not. found, 'closed-shell water has "ri-ccsd unrestricted"')
      if (allocated(error)) return
      call json_real('water', "ri-ccsd triples aaa", v, found)
      call check(error, .not. found .and. .not. has_text('water', "ri-ccsd active occ. a") .and. &
                 has_text('water', "ri-ccsd active occ.") .and. .not. has_text('water', "open shell"), &
                 "closed-shell water reports open-shell rows or keys (case/water.out)")
      if (allocated(error)) return
      call json_real('water', "ri-ccsd correlation energy", v, found)
      call near(error, "water E_CCSD vs pyscf", v, refs%e_ccsd_corr, TOL_CORR, found)
      call json_real('water', "ri-ccsd triples correction", v, found)
      call near(error, "water E(T) vs pyscf", v, refs%e_t, TOL_T, found)
   end subroutine test_closed

end module check_cli_uccsd_suite

program check_cli_uccsd
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_uccsd_suite, only: collect_cli_uccsd, cli_exe, work_dir, supported
   implicit none
   character(len=1024) :: arg
   integer :: stat
   call get_command_argument(1, arg); cli_exe = trim(arg)
   call get_command_argument(2, arg); work_dir = trim(arg)
   if (len(cli_exe) == 0 .or. len(work_dir) == 0) then
      write (error_unit, "(a)") "check_cli_uccsd: usage: check_cli_uccsd <terco CLI> <scratch dir>"
      error stop 1
   end if
   if (.not. supported()) then
      print "(a)", "SKIP check_cli_uccsd: this build's density-fitting ceilings are below cc-pVDZ-RIFIT"
      stop 0
   end if
   stat = 0
   call run_testsuite(collect_cli_uccsd, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_uccsd
