module check_cli_spin_coupling_suite
   !!
   !! The CLI's `--spin-spin-coupling`, read back from its --json summary: water HF/6-31G* against the pyscf anchor
   !! (spin_coupling_water_cart_hf.ref) under metalquicha's keys (`spin_spin_coupling`: terms, atoms, j_hz,
   !! reduced_1e19_T2_per_J), from the flag and from the TOML key; what is refused before the SCF, by name.
   !! Arguments: the terco executable and a scratch path for its --json output. Run from test/.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_matrix
   implicit none
   private
   public :: collect_cli_spin_coupling, set_cli_spin_coupling_args

   character(len=:), allocatable :: g_cli_exe, g_probe

contains

   subroutine set_cli_spin_coupling_args(cli_exe, probe)
      character(*), intent(in) :: cli_exe, probe
      g_cli_exe = cli_exe
      g_probe = probe
   end subroutine set_cli_spin_coupling_args

   subroutine collect_cli_spin_coupling(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("CLI --spin-spin-coupling matches pyscf under metalquicha's keys", test_flag), &
                  new_unittest("CLI [driver] spin_spin_coupling of a TOML file", test_toml), &
                  new_unittest("CLI --spin-spin-coupling refusals, before the SCF", test_refusals) &
                  ]
   end subroutine collect_cli_spin_coupling

   subroutine expect_couplings(error, args, probe)
      !! Run the CLI and compare the block with the anchor.
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: args, probe
      real(dp), parameter :: AU_TO_SI = 45.467_dp/3.587784200978e-8_dp
      !! 10^19 T^2/J per atomic unit, from metalquicha's pinned pair of values.
      type(json_file) :: json
      character(len=:), allocatable :: term, element, isotope
      real(dp), allocatable :: jrow(:), krow(:)
      real(dp) :: e_ref, k_ref(3, 3), g(2)
      logical :: f(7)
      integer :: rc, u

      call execute_command_line(g_cli_exe//' '//args//' --econv 1e-12 --gconv 1e-9 --json '//probe//' > '//probe// &
                                '.out 2>&1', exitstat=rc, wait=.true.)
      call check(error, rc == 0, "the CLI run failed, exit code "//to_string(rc)//" (see "//probe//".out)")
      if (allocated(error)) return
      call ref_require("spin_coupling_water_cart_hf.ref", u)
      call ref_read_real(u, "E_SCF", e_ref)
      call ref_read_matrix(u, "K_AU", 3, 3, k_ref)
      call ref_close(u)
      call json%initialize()
      call json%load(filename=probe)
      call json%get("spin_spin_coupling.terms(1)", term, f(1))
      call json%get("spin_spin_coupling.atoms(1).element", element, f(2))
      call json%get("spin_spin_coupling.atoms(1).isotope", isotope, f(3))
      call json%get("spin_spin_coupling.atoms(1).g_factor", g(1), f(4))
      call json%get("spin_spin_coupling.atoms(2).g_factor", g(2), f(5))
      call json%get("spin_spin_coupling.j_hz(1)", jrow, f(6))
      call json%get("spin_spin_coupling.reduced_1e19_T2_per_J(1)", krow, f(7))
      call json%destroy()
      call check(error, all(f), "the JSON has no complete spin_spin_coupling block")
      if (allocated(error)) return
      call check(error, term == "fermi_contact" .and. element == "O" .and. isotope == "17O", &
                 "the term, the element or the isotope is wrong: "//term//" "//element//" "//isotope)
      if (allocated(error)) return
      call check(error, size(krow) == 3 .and. krow(1) == 0.0_dp .and. &
                 maxval(abs(krow(2:3) - AU_TO_SI*k_ref(2:3, 1))) < 1.0e-4_dp*abs(krow(2)), "K vs pyscf")
      if (allocated(error)) return
      ! -74.067 Hz is metalquicha's J(17O-1H) for the same pair of values.
      call check(error, maxval(abs(jrow(2:3) + 74.067_dp/45.467_dp*krow(2:3))) < 1.0e-4_dp*abs(jrow(2)) .and. &
                 abs(g(1) + 0.757516_dp) < 1.0e-12_dp .and. abs(g(2) - 5.5856946893_dp) < 1.0e-12_dp, "J and the g factors")
   end subroutine expect_couplings

   subroutine test_flag(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_couplings(error, "water.xyz -b basis_sets/6-31gs.json --cart --spin-spin-coupling", g_probe)
   end subroutine test_flag

   subroutine test_toml(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_couplings(error, "spin_coupling_water.toml", g_probe//".toml.json")
   end subroutine test_toml

   subroutine expect_refusal(error, args, suffix, reason)
      !! The CLI must exit non-zero, print `reason`, and not have started an SCF.
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: args, suffix, reason
      character(len=:), allocatable :: out
      character(len=512) :: line
      integer :: rc, u, ios
      logical :: seen, scf

      out = g_probe//suffix
      call execute_command_line(g_cli_exe//' water.xyz -b basis_sets/sto-3g.json --spin-spin-coupling '//args//' > '// &
                                out//' 2>&1', exitstat=rc, wait=.true.)
      call check(error, rc /= 0, "not refused (exit code 0, see "//out//")")
      if (allocated(error)) return
      seen = .false.
      scf = .false.
      open (newunit=u, file=out, status="old", action="read", iostat=ios)
      do while (ios == 0)
         read (u, "(a)", iostat=ios) line
         if (ios /= 0) exit
         if (index(line, reason) > 0) seen = .true.
         if (index(line, "total energy") > 0) scf = .true.
      end do
      close (u)
      call check(error, seen .and. .not. scf, "the refusal does not say '"//reason//"' before the SCF (see "//out//")")
   end subroutine expect_refusal

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error

      call expect_refusal(error, '-f tpss', '.mgga.out', "meta-GGA")
      if (allocated(error)) return
      call expect_refusal(error, '-f wb97x', '.rsh.out', "range-separated")
      if (allocated(error)) return
      call expect_refusal(error, '--uhf 2', '.uhf.out', "closed-shell restricted")
      if (allocated(error)) return
      call expect_refusal(error, '--pcm cpcm --eps 78.3553', '.pcm.out', "continuum solvent")
      if (allocated(error)) return
      call expect_refusal(error, '--df', '.df.out', "density-fitted")
      if (allocated(error)) return
      call expect_refusal(error, '--rimp2', '.mp2.out', "RI-MP2")
   end subroutine test_refusals

end module check_cli_spin_coupling_suite

program check_cli_spin_coupling
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_spin_coupling_suite, only: collect_cli_spin_coupling, set_cli_spin_coupling_args
   implicit none
   character(len=1024) :: cli_exe, probe
   integer :: stat

   call get_command_argument(1, cli_exe)
   call get_command_argument(2, probe)
   call set_cli_spin_coupling_args(trim(cli_exe), trim(probe))
   stat = 0
   call run_testsuite(collect_cli_spin_coupling, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_spin_coupling
