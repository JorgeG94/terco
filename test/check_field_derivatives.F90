module check_field_derivatives_suite
   !!
   !! Nuclear derivatives of the dipole moment and of the static polarizability
   !! (src/scf/response/trc_field_derivatives.F90), what IR intensities and Raman
   !! activities are projected from.
   !!
   !! One (molecule, basis, functional) per process, one SCF. Arguments: xyz basis.json name funcname.
   !!  1. polarizability, dipole and polarizability derivatives against pyscf's, which are
   !!     Richardson-extrapolated central differences over the nuclei of its dipole and exactly
   !!     solved polarizability (test/pyscf_refs/generate.py, gen_field_derivatives). For a
   !!     functional its grid is rebuilt at every geometry, so this also pins the grid response;
   !!  2. the translational sum rules, which hold term against term: the dipole derivatives add up
   !!     to the charge, the polarizability derivatives to zero;
   !!  3. for a functional, that the Pulay-only derivatives miss the reference by more than the
   !!     gate (so 1 can tell a missing grid response apart);
   !!  4. refusals, each by name.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_linalg, only: trc_linalg_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_field_derivatives, only: trc_field_deriv_options_t, trc_field_deriv_result_t, trc_field_derivatives_run, &
                                    trc_field_derivatives_refusal
   use trc_test_basis, only: read_xyz
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_int, ref_read_matrix
   implicit none
   private
   public :: collect_check_field_derivatives, xyz_arg, bas_json_arg, ref_arg, funcname_arg

   real(dp), parameter :: GATE_DMU = 5.0e-7_dp
   real(dp), parameter :: GATE_DALPHA = 2.0e-6_dp
   real(dp), parameter :: GATE_SUM = 1.0e-9_dp

   character(len=256) :: xyz_arg = 'h2o2.xyz'
   character(len=256) :: bas_json_arg = 'basis_sets/cc-pvdz.json'
   character(len=64) :: ref_arg = 'field_deriv_h2o2_cc-pvdz_hf.ref'
   character(len=16) :: funcname_arg = 'hf'

   type(trc_basis_t), save :: bas
   type(trc_linalg_t), save :: la
   type(trc_scf_options_t), save :: sopts
   type(trc_scf_result_t), save :: scf
   type(trc_field_deriv_result_t), save :: res
   integer, save :: nocc = 0, natm = 0
   logical, save :: ready = .false.

contains

   subroutine collect_check_field_derivatives(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("polarizability and its nuclear derivatives, and the dipole's, vs pyscf", test_vs_pyscf), &
                  new_unittest("translational sum rules", test_sum_rules), &
                  new_unittest("the Pulay-only derivatives miss the reference", test_pulay_only), &
                  new_unittest("the dipole derivatives do not depend on asking for Raman", test_ir_alone), &
                  new_unittest("refusals", test_refusals) &
                  ]
   end subroutine collect_check_field_derivatives

   subroutine fixture(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_field_deriv_options_t) :: opts
      type(error_t) :: err
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)
      integer :: dev

      if (ready) return
      dev = trc_bind_device(0)
      call read_xyz(trim(xyz_arg), natm, zint, at_r)
      call trc_basis_from_json(trim(bas_json_arg), natm, zint, at_r, bas, err)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call bas%to_device()
      call la%init(bas%nao)
      nocc = sum(zint)/2
      sopts%incremental = .false.
      sopts%conv_energy = 1.0e-11_dp
      sopts%conv_density = 1.0e-10_dp
      sopts%conv_diis = 1.0e-10_dp
      sopts%max_iteration = 200
      sopts%grid_level = 3
      if (trim(funcname_arg) /= 'hf') sopts%functional = trim(funcname_arg)
      call trc_scf_run(bas, nocc, nocc, sopts, scf)
      call check(error, scf%converged, "SCF did not converge")
      if (allocated(error)) return
      opts%raman = .true.
      opts%conv_residual = 1.0e-10_dp
      opts%verbose = .true.
      call trc_field_derivatives_run(bas, la, scf, nocc, sopts, opts, res)
      call check(error, .not. res%err%has_error(), "field derivatives: "//res%err%get_message())
      if (allocated(error)) return
      ready = .true.
   end subroutine fixture

   subroutine read_reference(e, alpha, dmu, dalpha)
      real(dp), intent(out) :: e, alpha(3, 3)
      real(dp), allocatable, intent(out) :: dmu(:, :), dalpha(:, :)
      integer :: u, nat
      call ref_require(trim(ref_arg), u)
      call ref_read_int(u, 'NAT', nat)
      if (nat /= natm) error stop "check_field_derivatives: the reference is of another molecule"
      call ref_read_real(u, 'E_SCF', e)
      call ref_read_matrix(u, 'ALPHA', 3, 3, alpha)
      allocate (dmu(3, 3*nat), dalpha(6, 3*nat))
      call ref_read_matrix(u, 'DMU', 3, 3*nat, dmu)
      call ref_read_matrix(u, 'DALPHA', 6, 3*nat, dalpha)
      call ref_close(u)
   end subroutine read_reference

   subroutine test_vs_pyscf(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), allocatable :: dmu(:, :), dalpha(:, :)
      real(dp) :: e, alpha(3, 3), da, dm, dr

      call fixture(error)
      if (allocated(error)) return
      call read_reference(e, alpha, dmu, dalpha)
      da = maxval(abs(res%alpha - alpha))
      dm = maxval(abs(res%dmu - dmu))
      dr = maxval(abs(res%dalpha - dalpha))
      call global_logger%info("field_deriv "//trim(ref_arg)//": |dE| "//to_string(abs(scf%energy - e), "es9.2")// &
                              ", max|d alpha| "//to_string(da, "es9.2")//", max|d dmu| "//to_string(dm, "es9.2")// &
                              " of "//to_string(maxval(abs(dmu)), "f8.4")//", max|d dalpha| "// &
                              to_string(dr, "es9.2")//" of "//to_string(maxval(abs(dalpha)), "f8.4"))
      call check(error, abs(scf%energy - e) < 1.0e-8_dp, "SCF energy vs pyscf")
      if (allocated(error)) return
      call check(error, da < 1.0e-6_dp, "polarizability vs pyscf: "//to_string(da, "es10.2"))
      if (allocated(error)) return
      call check(error, dm < GATE_DMU, "dipole derivatives vs pyscf: "//to_string(dm, "es10.2"))
      if (allocated(error)) return
      call check(error, dr < GATE_DALPHA, "polarizability derivatives vs pyscf: "//to_string(dr, "es10.2"))
   end subroutine test_vs_pyscf

   subroutine test_sum_rules(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: smu(3, 3), sal(6, 3), dm, dr
      integer :: iat, x

      call fixture(error)
      if (allocated(error)) return
      smu = 0.0_dp
      sal = 0.0_dp
      do iat = 1, natm
         smu = smu + res%dmu(:, 3*iat - 2:3*iat)
         sal = sal + res%dalpha(:, 3*iat - 2:3*iat)
      end do
      do x = 1, 3
         smu(x, x) = smu(x, x) - (sum(bas%at_z) - 2.0_dp*real(nocc, dp))
      end do
      dm = maxval(abs(smu))
      dr = maxval(abs(sal))
      call global_logger%info("field_deriv "//trim(ref_arg)//": sum rules, dipole "//to_string(dm, "es9.2")// &
                              ", polarizability "//to_string(dr, "es9.2"))
      call check(error, dm < GATE_SUM, "sum over atoms of d mu/dR is not the charge: "//to_string(dm, "es10.2"))
      if (allocated(error)) return
      call check(error, dr < GATE_SUM, "sum over atoms of d alpha/dR is not zero: "//to_string(dr, "es10.2"))
   end subroutine test_sum_rules

   subroutine test_pulay_only(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_field_deriv_options_t) :: opts
      type(trc_field_deriv_result_t) :: pulay
      real(dp), allocatable :: dmu(:, :), dalpha(:, :)
      real(dp) :: e, alpha(3, 3), dm, dr

      call fixture(error)
      if (allocated(error) .or. trim(funcname_arg) == 'hf') return
      call read_reference(e, alpha, dmu, dalpha)
      opts%raman = .true.
      opts%grid_response = .false.
      call trc_field_derivatives_run(bas, la, scf, nocc, sopts, opts, pulay)
      call check(error, .not. pulay%err%has_error(), "Pulay-only: "//pulay%err%get_message())
      if (allocated(error)) return
      dm = maxval(abs(pulay%dmu - dmu))
      dr = maxval(abs(pulay%dalpha - dalpha))
      call global_logger%info("field_deriv "//trim(ref_arg)//": without grid response, max|d dmu| "// &
                              to_string(dm, "es9.2")//", max|d dalpha| "//to_string(dr, "es9.2"))
      call check(error, dm > 2.0_dp*GATE_DMU .and. dr > 2.0_dp*GATE_DALPHA, &
                 "the Pulay-only derivatives should miss the reference by more than the gates")
   end subroutine test_pulay_only

   subroutine test_ir_alone(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_field_deriv_options_t) :: opts
      type(trc_field_deriv_result_t) :: ir
      real(dp) :: d

      call fixture(error)
      if (allocated(error)) return
      opts%conv_residual = 1.0e-10_dp
      call trc_field_derivatives_run(bas, la, scf, nocc, sopts, opts, ir)
      call check(error, .not. ir%err%has_error(), "IR alone: "//ir%err%get_message())
      if (allocated(error)) return
      call check(error, .not. allocated(ir%dalpha) .and. .not. ir%has_raman, "IR alone must not hold Raman derivatives")
      if (allocated(error)) return
      d = maxval(abs(ir%dmu - res%dmu))
      call check(error, d < 1.0e-10_dp, "d mu/dR with and without Raman differ by "//to_string(d, "es10.2"))
   end subroutine test_ir_alone

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_scf_options_t) :: s
      type(trc_scf_result_t) :: bad
      type(trc_field_deriv_options_t) :: opts
      type(trc_field_deriv_result_t) :: r

      call fixture(error)
      if (allocated(error)) return
      call check(error, len(trc_field_derivatives_refusal(sopts, .true., bas)) == 0, "the supported case is not refused")
      if (allocated(error)) return
      s = sopts
      s%df = .true.
      call expect(s, "density-fitted", error)
      if (allocated(error)) return
      s = sopts
      s%pcm_model = "cpcm"
      call expect(s, "PCM", error)
      if (allocated(error)) return
      s = sopts
      s%functional = "r2scan"
      call expect(s, "meta-GGA", error)
      if (allocated(error)) return
      s%functional = "wb97x-v"
      call expect(s, "range-separated", error)
      if (allocated(error)) return
      s%functional = "nonsense"
      call expect(s, "unknown functional", error)
      if (allocated(error)) return
      bad = scf
      bad%nspin = 2
      call trc_field_derivatives_run(bas, la, bad, nocc, sopts, opts, r)
      call check(error, r%err%has_error() .and. .not. allocated(r%dmu) .and. &
                 index(r%err%get_message(), "UHF") > 0, "an unrestricted reference: "//r%err%get_message())
      if (allocated(error)) return
      ! One CG step does not converge: an error, not numbers.
      opts%max_iteration = 1
      call trc_field_derivatives_run(bas, la, scf, nocc, sopts, opts, r)
      call check(error, r%err%has_error() .and. .not. allocated(r%dmu), "an unconverged response must be an error")
   end subroutine test_refusals

   subroutine expect(s, what, error)
      type(trc_scf_options_t), intent(in) :: s
      character(len=*), intent(in) :: what
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: msg
      msg = trc_field_derivatives_refusal(s, .false.)
      call check(error, index(msg, what) > 0, "expected '"//what//"' in: "//msg)
      if (allocated(error)) return
      msg = trc_field_derivatives_refusal(s, .true.)
      call check(error, index(msg, "Raman") == 1 .and. index(msg, what) > 0, "Raman: expected '"//what//"' in: "//msg)
   end subroutine expect

end module check_field_derivatives_suite

program check_field_derivatives
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_field_derivatives_suite, only: collect_check_field_derivatives, xyz_arg, bas_json_arg, ref_arg, funcname_arg
   implicit none
   integer :: stat

   if (command_argument_count() >= 1) call get_command_argument(1, xyz_arg)
   if (command_argument_count() >= 2) call get_command_argument(2, bas_json_arg)
   if (command_argument_count() >= 3) call get_command_argument(3, ref_arg)
   if (command_argument_count() >= 4) call get_command_argument(4, funcname_arg)
   stat = 0
   call run_testsuite(collect_check_field_derivatives, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_field_derivatives
