module check_cli_ir_raman_suite
   !!
   !! terco's --ir and --raman through the CLI: the "vibrational_analysis" object of the JSON (the keys
   !! metalquicha's spectrum scripts read) for RHF/STO-3G water and ethylene.
   !!
   !!  1. frequencies, IR intensities, Raman activities and depolarisation ratios against pyscf: modes of
   !!     its analytic Hessian, derivatives by finite differences (generate.py, gen_ir_raman). Ethylene
   !!     has the mutual exclusion of a centre of symmetry: six modes with no Raman activity, six with
   !!     no intensity;
   !!  2. the Raman activities of water against the numbers metalquicha's own validation holds, HF and
   !!     B3LYP (its masses are the natural-abundance ones, hence --masses average);
   !!  3. --ir alone writes no Raman key, and does not need --hessian;
   !!  4. what is not implemented is refused before the SCF.
   !!
   !! terco's modes come from its finite-difference Hessian, and that is what the tolerances hold:
   !! measured (gfortran 15 host build) at worst 0.061 cm-1, 2.0e-4 km/mol, 5.6e-5 A^4/amu, 8.3e-6 in
   !! the depolarisation ratio, 1.8e-9 bohr^3, and 3.7e-5 A^4/amu against metalquicha.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, test_failed, check
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_vector, ref_read_matrix
   implicit none
   private
   public :: collect_cli_ir_raman, cli_exe, probe_json

   character(len=:), allocatable :: cli_exe, probe_json
   real(dp), parameter :: FREQ_TOL = 0.12_dp
   real(dp), parameter :: IR_TOL = 4.0e-4_dp
   real(dp), parameter :: RAMAN_TOL = 1.5e-4_dp
   real(dp), parameter :: DEPOL_TOL = 2.0e-5_dp
   real(dp), parameter :: ALPHA_TOL = 1.0e-7_dp
   real(dp), parameter :: MQC_TOL = 1.0e-4_dp
   !! A^4/amu; metalquicha's own validation allows itself 1e-3.

   type :: spectrum_t
      real(dp), allocatable :: freq(:), ir(:), raman(:), depol(:)
      real(dp) :: alpha(3, 3) = 0.0_dp
      logical :: has_raman = .false.
   end type spectrum_t

contains

   subroutine collect_cli_ir_raman(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("water: frequencies, IR and Raman vs pyscf", test_water), &
                   new_unittest("ethylene: frequencies, IR and Raman vs pyscf", test_ethylene), &
                   new_unittest("water Raman, HF and B3LYP, vs metalquicha", test_metalquicha), &
                   new_unittest("--ir alone", test_ir_alone), &
                   new_unittest("refusals before the SCF", test_refusals)]
   end subroutine collect_cli_ir_raman

   subroutine run(args, spec, error)
      character(len=*), intent(in) :: args
      type(spectrum_t), intent(out) :: spec
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp), allocatable :: row(:)
      integer :: rc, i
      logical :: found

      call execute_command_line(cli_exe//' '//args//' --json '//probe_json//' > '//probe_json//'.out 2>&1', exitstat=rc)
      call check(error, rc == 0, "terco "//args//" failed, exit code "//to_string(rc))
      if (allocated(error)) return
      call json%initialize()
      call json%load(filename=probe_json)
      call check(error, .not. json%failed(), "cannot read "//probe_json)
      if (allocated(error)) return
      call json%get('vibrational_analysis.frequencies_cm1', spec%freq, found)
      if (.not. found) call test_failed(error, "no vibrational_analysis.frequencies_cm1")
      call json%get('vibrational_analysis.ir_intensities_km_mol', spec%ir, found)
      if (.not. found) call test_failed(error, "no vibrational_analysis.ir_intensities_km_mol")
      call json%get('vibrational_analysis.raman_activities_A4_amu', spec%raman, spec%has_raman)
      if (spec%has_raman) then
         call json%get('vibrational_analysis.raman_depolarization_ratios', spec%depol, found)
         if (.not. found) call test_failed(error, "no vibrational_analysis.raman_depolarization_ratios")
         do i = 1, 3
            call json%get('vibrational_analysis.polarizability_bohr3('//to_string(i)//')', row, found)
            if (found) spec%alpha(i, :) = row
         end do
      end if
      call json%destroy()
   end subroutine run

   subroutine against_pyscf(xyz, ref, error)
      character(len=*), intent(in) :: xyz, ref
      type(error_type), allocatable, intent(out) :: error
      type(spectrum_t) :: s
      real(dp), allocatable :: freq(:), ir(:), raman(:), depol(:)
      real(dp) :: alpha(3, 3), df, di, dr, dd, da
      integer :: u, n

      call run(xyz//' -b basis_sets/sto-3g.json --raman', s, error)
      if (allocated(error)) return
      call check(error, s%has_raman, "--raman wrote no activities")
      if (allocated(error)) return
      call ref_require(ref, u)
      call ref_read_int(u, 'N_MODES', n)
      allocate (freq(n), ir(n), raman(n), depol(n))
      call ref_read_vector(u, 'FREQ_CM1', n, freq)
      call ref_read_vector(u, 'IR_KM_MOL', n, ir)
      call ref_read_vector(u, 'RAMAN_A4_AMU', n, raman)
      call ref_read_vector(u, 'DEPOLARIZATION', n, depol)
      call ref_read_matrix(u, 'ALPHA', 3, 3, alpha)
      call ref_close(u)
      call check(error, size(s%freq) == n .and. size(s%ir) == n .and. size(s%raman) == n .and. size(s%depol) == n, &
                 "every array has one entry per mode")
      if (allocated(error)) return
      df = maxval(abs(s%freq - freq))
      di = maxval(abs(s%ir - ir))
      dr = maxval(abs(s%raman - raman))
      ! The ratio of a mode without Raman activity is round-off over round-off in both programs.
      dd = maxval(abs(s%depol - depol), mask=raman > 1.0e-2_dp)
      da = maxval(abs(s%alpha - alpha))
      call global_logger%info("ir_raman "//ref//": worst |d freq| "//to_string(df, "es9.2")//" cm-1, IR "// &
                              to_string(di, "es9.2")//" km/mol, Raman "//to_string(dr, "es9.2")//" A^4/amu, depolarisation "// &
                              to_string(dd, "es9.2")//", polarizability "//to_string(da, "es9.2"))
      call check(error, df < FREQ_TOL, "frequencies vs pyscf")
      if (allocated(error)) return
      call check(error, di < IR_TOL, "IR intensities vs pyscf")
      if (allocated(error)) return
      call check(error, dr < RAMAN_TOL, "Raman activities vs pyscf")
      if (allocated(error)) return
      call check(error, dd < DEPOL_TOL, "depolarisation ratios vs pyscf")
      if (allocated(error)) return
      call check(error, da < ALPHA_TOL, "polarizability vs pyscf")
   end subroutine against_pyscf

   subroutine test_water(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf('water_mqc.xyz', 'ir_raman_water_mqc_sto-3g.ref', error)
   end subroutine test_water

   subroutine test_ethylene(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf('c2h4_d2h.xyz', 'ir_raman_c2h4_d2h_sto-3g.ref', error)
   end subroutine test_ethylene

   subroutine test_metalquicha(error)
      type(error_type), allocatable, intent(out) :: error
      type(spectrum_t) :: s
      real(dp), parameter :: HF(3) = [7.98516460_dp, 45.84388382_dp, 16.73971997_dp]
      real(dp), parameter :: B3LYP(3) = [7.88791160_dp, 37.64119959_dp, 14.17395927_dp]
      !! metalquicha's validation cases w1 rhf and b3lyp (grid level 3), raman_activities_A4_amu.
      real(dp) :: dh, dk

      call run('water_mqc.xyz -b basis_sets/sto-3g.json --raman --masses average', s, error)
      if (allocated(error)) return
      call check(error, size(s%raman) == 3, "water has three modes")
      if (allocated(error)) return
      dh = maxval(abs(s%raman - HF))
      call run('water_mqc.xyz -b basis_sets/sto-3g.json -f b3lyp --raman --masses average', s, error)
      if (allocated(error)) return
      dk = maxval(abs(s%raman - B3LYP))
      call global_logger%info("ir_raman vs metalquicha: HF "//to_string(dh, "es9.2")//", B3LYP "// &
                              to_string(dk, "es9.2")//" A^4/amu")
      call check(error, dh < MQC_TOL, "HF activities vs metalquicha: "//to_string(dh, "es10.2"))
      if (allocated(error)) return
      call check(error, dk < MQC_TOL, "B3LYP activities vs metalquicha: "//to_string(dk, "es10.2"))
   end subroutine test_metalquicha

   subroutine test_ir_alone(error)
      type(error_type), allocatable, intent(out) :: error
      type(spectrum_t) :: s
      call run('water_mqc.xyz -b basis_sets/sto-3g.json --ir', s, error)
      if (allocated(error)) return
      call check(error, size(s%ir) == 3 .and. .not. s%has_raman, "--ir writes the intensities and no Raman key")
   end subroutine test_ir_alone

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: W = 'water_mqc.xyz -b basis_sets/sto-3g.json '
      call refused(W//'--ir --uhf 2', 'closed-shell', error)
      if (allocated(error)) return
      call refused(W//'--raman --df --jkfit basis_sets/def2-universal-jkfit.json', 'density-fitted', error)
      if (allocated(error)) return
      call refused(W//'--raman -f r2scan', 'meta-GGA', error)
      if (allocated(error)) return
      call refused(W//'--ir -f wb97x-v', 'range-separated', error)
      if (allocated(error)) return
      call refused(W//'--raman --pcm cpcm --eps 78.4', 'PCM', error)
      if (allocated(error)) return
      call refused(W//'--raman --rimp2 --aux basis_sets/cc-pvdz-rifit.json', 'RI-MP2', error)
   end subroutine test_refusals

   subroutine refused(args, what, error)
      !! The run fails, names `what`, and never printed the head of the SCF's iteration table.
      character(len=*), intent(in) :: args, what
      type(error_type), allocatable, intent(out) :: error
      character(len=1024) :: line
      character(len=:), allocatable :: out
      integer :: rc, u, ios
      logical :: named, ran

      out = probe_json//'.refused.out'
      call execute_command_line(cli_exe//' '//args//' > '//out//' 2>&1', exitstat=rc)
      call check(error, rc /= 0, "terco "//args//" should be refused")
      if (allocated(error)) return
      named = .false.
      ran = .false.
      open (newunit=u, file=out, status='old', action='read')
      do
         read (u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         named = named .or. index(line, what) > 0
         ran = ran .or. index(line, 'E(total)') > 0
      end do
      close (u)
      call check(error, named, "terco "//args//": the refusal should name '"//what//"'")
      if (allocated(error)) return
      call check(error, .not. ran, "terco "//args//": refused only after the SCF")
   end subroutine refused

end module check_cli_ir_raman_suite

program check_cli_ir_raman
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_ir_raman_suite, only: collect_cli_ir_raman, cli_exe, probe_json
   implicit none
   character(len=1024) :: arg
   integer :: stat

   if (command_argument_count() < 2) error stop "usage: check_cli_ir_raman <terco> <probe.json>"
   call get_command_argument(1, arg)
   cli_exe = trim(arg)
   call get_command_argument(2, arg)
   probe_json = trim(arg)
   stat = 0
   call run_testsuite(collect_cli_ir_raman, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_ir_raman
