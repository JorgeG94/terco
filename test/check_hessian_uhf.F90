module check_hessian_uhf_suite
   !!
   !! The analytic UHF Hessian (src/scf/hessian) at terco's own converged orbitals: against
   !! pyscf (test/pyscf_refs/generate.py's gen_hessian_uhf) for the water cation and triplet,
   !! Cartesian and spherical, to f where the build has it, and for H2+, which has no beta
   !! electron; the unrestricted equations on closed-shell water against the RHF anchor; one
   !! atom at a time against one batch; and separated water cations screened against tighter.
   !!
   !! Tolerance: 1e-8 Eh/Bohr^2; the worst element is printed on every run.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector, ref_read_matrix
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use trc_hess_integrals, only: TRC_HESS_LMAX
   use trc_linalg, only: trc_linalg_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_scf_hess, only: trc_hess_options_t, trc_hess_result_t, trc_scf_hessian_uhf
   implicit none
   private
   public :: collect_hessian_uhf

   real(dp), parameter :: TOL = 1.0e-8_dp

   type :: case_t
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :), h(:, :)
      real(dp) :: energy = 0.0_dp
      integer :: nalpha = 0, nbeta = 0
   end type case_t

contains

   subroutine collect_hessian_uhf(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("water cation, 6-31G* Cartesian, vs pyscf", test_cation), &
                  new_unittest("triplet water, cc-pVDZ spherical, vs pyscf", test_triplet), &
                  new_unittest("water cation, cc-pVTZ spherical (f), vs pyscf", test_cation_f), &
                  new_unittest("H2+, no beta electron, vs pyscf's gradient differences", test_no_beta), &
                  new_unittest("closed-shell water gives the RHF Hessian", test_closed_shell), &
                  new_unittest("one atom at a time gives the one-batch Hessian", test_batches), &
                  new_unittest("two separated cations, screened vs tighter", test_screening) &
                  ]
   end subroutine collect_hessian_uhf

   subroutine test_cation(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "uhf_water_cation_6-31gs", "6-31gs", .true.)
   end subroutine test_cation

   subroutine test_triplet(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "uhf_water_triplet_cc-pvdz", "cc-pvdz", .false.)
   end subroutine test_triplet

   subroutine test_cation_f(error)
      type(error_type), allocatable, intent(out) :: error
      if (TRC_HESS_LMAX < 3) then
         call skip_test(error, "this build has no f Hessian kernels")
         return
      end if
      call against_pyscf(error, "uhf_water_cation_cc-pvtz", "cc-pvtz", .false.)
   end subroutine test_cation_f

   subroutine test_no_beta(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "uhf_h2_cation_cc-pvdz", "cc-pvdz", .false.)
   end subroutine test_no_beta

   subroutine test_closed_shell(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "rhf_water_6-31gs", "6-31gs", .true.)
   end subroutine test_closed_shell

   subroutine against_pyscf(error, case_name, basis, cart)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: case_name, basis
      logical, intent(in) :: cart
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: hr
      character(len=:), allocatable :: msg
      call read_case(case_name, ref)
      call converge(ref, basis, cart, 1.0e-13_dp, b, scf)
      call check(error, scf%converged, "the SCF did not converge")
      if (allocated(error)) return
      call check(error, abs(scf%energy - ref%energy) < 1.0e-9_dp, "E_UHF is not pyscf's: "// &
                 to_string(abs(scf%energy - ref%energy), "es10.2"))
      if (allocated(error)) return
      call hessian(b, ref, scf, 1.0e-13_dp, defaults, hr, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      print '(a,es10.2,a,i0,a)', "  "//case_name//": worst |H - H_pyscf| ", maxval(abs(hr%hess - ref%h)), &
         " Eh/Bohr^2, ", hr%max_iterations, " CPHF iterations"
      call check(error, all(abs(hr%hess - ref%h) < TOL), "Hessian vs pyscf, worst "// &
                 to_string(maxval(abs(hr%hess - ref%h)), "es10.2"))
      call b%release()
   end subroutine against_pyscf

   subroutine test_batches(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_result_t) :: whole, single
      type(trc_hess_options_t) :: o
      character(len=:), allocatable :: msg
      call read_case("uhf_water_triplet_cc-pvdz", ref)
      call converge(ref, "cc-pvdz", .false., 1.0e-13_dp, b, scf)
      o%conv_residual = 1.0e-8_dp
      call hessian(b, ref, scf, 1.0e-13_dp, o, whole, msg)
      call check(error, whole%atom_batch, size(ref%z), "the default batch does not hold every atom")
      if (allocated(error)) return
      o%atom_batch = 1
      o%cphf_batch = 1
      call hessian(b, ref, scf, 1.0e-13_dp, o, single, msg)
      call check(error, single%atom_batch, 1, "the batch size asked for was not used")
      if (allocated(error)) return
      call check(error, all(abs(whole%hess - single%hess) < 1.0e-11_dp), "one atom per batch differs by "// &
                 to_string(maxval(abs(whole%hess - single%hess)), "es10.2"))
      call b%release()
   end subroutine test_batches

   subroutine test_screening(error)
      !! Two cations 6 Angstrom apart, high spin, at the default threshold 1e-10 and at 1e-14.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: SHIFT = 6.0_dp/0.529177210903_dp
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: loose, tight
      character(len=:), allocatable :: msg
      real(dp) :: diff
      call read_case("uhf_water_cation_6-31gs", ref)
      ref%z = [ref%z, ref%z]
      ref%r = reshape([ref%r, ref%r], [3, 6])
      ref%r(1, 4:6) = ref%r(1, 4:6) + SHIFT
      ref%nalpha = 2*ref%nalpha
      ref%nbeta = 2*ref%nbeta
      call converge(ref, "6-31gs", .true., 1.0e-14_dp, b, scf)
      call check(error, scf%converged, "the SCF did not converge")
      if (allocated(error)) return
      call hessian(b, ref, scf, 1.0e-10_dp, defaults, loose, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      call hessian(b, ref, scf, 1.0e-14_dp, defaults, tight, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      diff = maxval(abs(loose%hess - tight%hess))
      print '(a,es10.2,a,i0,a,i0)', "  two cations: screening error ", diff, &
         " Eh/Bohr^2; second-derivative quartets ", loose%nkept_d2, " of ", tight%nkept_d2
      call check(error, all(abs(loose%hess - tight%hess) < 1.0e-7_dp), "screening error "//to_string(diff, "es10.2"))
      if (allocated(error)) return
      call check(error, loose%nkept_d2 < tight%nkept_d2, "the looser threshold dropped nothing")
      call b%release()
   end subroutine test_screening

   subroutine read_case(case_name, ref)
      !! An anchor of gen_hessian_uhf, or of gen_hessian_rhf, which has no electron counts.
      character(len=*), intent(in) :: case_name
      type(case_t), intent(out) :: ref
      real(dp), allocatable :: zr(:)
      integer :: u, natm
      call ref_require("hessian_"//case_name//".ref", u)
      call ref_read_int(u, "NAT", natm)
      allocate (zr(natm), ref%r(3, natm), ref%h(3*natm, 3*natm))
      call ref_read_vector(u, "Z", natm, zr)
      call ref_read_matrix(u, "COORDS", 3, natm, ref%r)
      ref%nalpha = nint(sum(zr))/2
      ref%nbeta = ref%nalpha
      if (case_name(1:3) == "uhf") then
         call ref_read_int(u, "NALPHA", ref%nalpha)
         call ref_read_int(u, "NBETA", ref%nbeta)
      end if
      call ref_read_real(u, "E_SCF", ref%energy)
      call ref_read_matrix(u, "HESS", 3*natm, 3*natm, ref%h)
      call ref_close(u)
      ref%z = nint(zr)
   end subroutine read_case

   subroutine converge(ref, basis, cart, thresh, b, scf)
      type(case_t), intent(in) :: ref
      character(len=*), intent(in) :: basis
      logical, intent(in) :: cart
      real(dp), intent(in) :: thresh
      type(trc_basis_t), intent(out) :: b
      type(trc_scf_result_t), intent(out) :: scf
      type(trc_scf_options_t) :: o
      type(error_t) :: err
      integer :: dev
      dev = trc_bind_device(0)
      call trc_basis_from_json("basis_sets/"//basis//".json", size(ref%z), ref%z, ref%r, b, err, force_cart=cart)
      if (err%has_error()) error stop "check_hessian_uhf: the basis did not load"
      b%spherical = .not. cart
      call b%to_device()
      o%unrestricted = .true.
      o%conv_energy = 1.0e-12_dp
      o%conv_density = 1.0e-10_dp
      o%conv_diis = 1.0e-10_dp
      o%eri_thresh = thresh
      o%max_iteration = 200
      call trc_scf_run(b, ref%nalpha, ref%nbeta, o, scf)
   end subroutine converge

   subroutine hessian(b, ref, scf, thresh, o, hr, msg)
      type(trc_basis_t), intent(inout) :: b
      type(case_t), intent(in) :: ref
      type(trc_scf_result_t), intent(in) :: scf
      real(dp), intent(in) :: thresh
      type(trc_hess_options_t), intent(in) :: o
      type(trc_hess_result_t), intent(out) :: hr
      character(len=:), allocatable, intent(out) :: msg
      type(trc_linalg_t) :: la
      type(error_t) :: err
      type(trc_hess_options_t) :: opts
      integer :: n
      opts = o
      opts%eri_thresh = thresh
      n = size(scf%eps, 1) - scf%n_lindep
      call la%init(b%nao)
      call trc_scf_hessian_uhf(b, la, [ref%nalpha, ref%nbeta], scf%cmo(:, 1:n, :), scf%eps(1:n, :), opts, hr, err)
      call la%release()
      msg = ""
      if (err%has_error()) msg = err%get_message()
   end subroutine hessian

end module check_hessian_uhf_suite

program check_hessian_uhf
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_hessian_uhf_suite, only: collect_hessian_uhf
   implicit none
   integer :: stat
   stat = 0
   ! Serial: every case runs its own SCF on the one device.
   call run_testsuite(collect_hessian_uhf, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_hessian_uhf
