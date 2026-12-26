module check_hessian_rimp2_suite
   !!
   !! The analytic Hessian of RHF + RI-MP2 (src/post_hf/rimp2/trc_rimp2_hess.F90) for water off
   !! every axis: against second differences of pyscf's RHF + DF-MP2 energy (test/pyscf_refs/
   !! generate.py's gen_hessian_rimp2), Cartesian with every electron correlated and spherical
   !! with a frozen core (f functions where the build has kernels for them); forced into small
   !! batches against one batch; and through the C ABI from a loose SCF, with what it refuses.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr, c_null_char
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector, ref_read_matrix
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_aux_json, &
                               trc_set_force_cartesian, trc_set_method, trc_set_convergence, trc_set_rimp2, &
                               trc_run_scf, trc_run_rimp2, trc_run_hessian, trc_hessian, trc_set_hessian_method, &
                               TRC_OK, TRC_ERR_UNSUPPORTED, TRC_HESSIAN_ANALYTIC
   use trc_error, only: error_t
   use trc_hess_integrals, only: TRC_HESS_LMAX
   use trc_linalg, only: trc_linalg_t
   use trc_rimp2_hess, only: trc_rimp2_hessian, trc_rimp2_hess_options_t, trc_rimp2_hess_result_t
   use trc_scf_hess, only: trc_hess_orbitals_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   implicit none
   private
   public :: collect_hessian_rimp2

   real(dp), parameter :: TOL = 5.0e-8_dp
   !! What the reference's differences leave: 1.0e-8 measured on the gfortran 15 host build.
   real(dp), parameter :: CAPI_TOL = 1.0e-7_dp
   !! From an SCF continued to a commutator of 1e-7.
   real(dp), parameter :: SYMMETRY_TOL = 1.0e-8_dp
   !! The two indices are treated differently: only right responses make the result symmetric.

   type :: case_t
      character(len=16) :: name, basis, aux
      logical :: cart
      integer :: nfrozen
      integer :: z(3)
      real(dp) :: r(3, 3), e_corr, hess(9, 9)
   end type case_t

contains

   subroutine collect_hessian_rimp2(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("6-31G* Cartesian, all electrons, vs pyscf", test_631gs), &
                  new_unittest("cc-pVDZ spherical with g fitting functions, frozen core, vs pyscf", test_ccpvdz), &
                  new_unittest("cc-pVTZ spherical (f), frozen core, vs pyscf", test_ccpvtz), &
                  new_unittest("small batches give the one-batch Hessian", test_batches), &
                  new_unittest("the C ABI from a loose SCF, vs pyscf", test_capi), &
                  new_unittest("what it does not cover is refused", test_refusals) &
                  ]
   end subroutine collect_hessian_rimp2

   subroutine test_631gs(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water_6-31gs")
   end subroutine test_631gs

   subroutine test_ccpvdz(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water_cc-pvdz")
   end subroutine test_ccpvdz

   subroutine test_ccpvtz(error)
      type(error_type), allocatable, intent(out) :: error
      if (TRC_HESS_LMAX < 3) then
         call skip_test(error, "this build has no f Hessian kernels")
         return
      end if
      call against_pyscf(error, "water_cc-pvtz")
   end subroutine test_ccpvtz

   subroutine against_pyscf(error, name)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: name
      type(case_t) :: c
      type(trc_basis_t) :: b, aux
      type(trc_scf_result_t) :: scf
      type(trc_rimp2_hess_options_t) :: defaults
      type(trc_rimp2_hess_result_t) :: res
      character(len=:), allocatable :: msg
      call read_case(name, c)
      call converge(c, b, aux, scf)
      call check(error, scf%converged, "the SCF did not converge")
      if (allocated(error)) return
      call hessian(c, b, aux, scf, defaults, res, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      print '(a,es9.2,a,es9.2)', "  "//name//": worst |H - H_pyscf| ", maxval(abs(res%hess - c%hess)), &
         " Eh/Bohr^2, asymmetry ", res%asymmetry
      call check(error, abs(res%e_corr - c%e_corr) < 1.0e-9_dp, "E_RI-MP2 is not pyscf's: "// &
                 to_string(abs(res%e_corr - c%e_corr), "es9.2"))
      if (allocated(error)) return
      call check(error, res%asymmetry < SYMMETRY_TOL, "asymmetry "//to_string(res%asymmetry, "es9.2"))
      if (allocated(error)) return
      ! all(), not maxval: maxval skips a NaN
      call check(error, all(abs(res%hess - c%hess) < TOL), "Hessian vs pyscf, worst "// &
                 to_string(maxval(abs(res%hess - c%hess)), "es9.2"))
      call aux%release()
      call b%release()
   end subroutine against_pyscf

   subroutine test_batches(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      type(trc_basis_t) :: b, aux
      type(trc_scf_result_t) :: scf
      type(trc_rimp2_hess_options_t) :: o
      type(trc_rimp2_hess_result_t) :: whole, split
      character(len=:), allocatable :: msg
      call read_case("water_cc-pvdz", c)
      call converge(c, b, aux, scf)
      call hessian(c, b, aux, scf, o, whole, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      call check(error, whole%atom_batch, size(c%z), "the default batch does not hold every atom")
      if (allocated(error)) return
      o%atom_batch = 1
      o%aux_block = 40
      o%group_size = 3          ! of four active occupied orbitals: an uneven last group
      call hessian(c, b, aux, scf, o, split, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      call check(error, split%atom_batch, 1, "the batch size asked for was not used")
      if (allocated(error)) return
      call check(error, all(abs(whole%hess - split%hess) < 1.0e-10_dp), "small batches differ by "// &
                 to_string(maxval(abs(whole%hess - split%hess)), "es9.2"))
      call aux%release()
      call b%release()
   end subroutine test_batches

   subroutine test_capi(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      type(c_ptr) :: h
      integer(c_int) :: rc
      real(c_double) :: ha(9, 9)
      call read_case("water_6-31gs", c)
      ha = 0.0_c_double
      steps: block
         call context(c, "", 0, 1, h, rc)
         if (rc == TRC_OK) rc = trc_run_scf(h)
         if (rc == TRC_OK) rc = trc_run_rimp2(h)
         call check(error, rc == TRC_OK, "SCF and RI-MP2")
         if (allocated(error)) exit steps
         rc = trc_run_hessian(h)
         call check(error, rc == TRC_OK, "run_hessian")
         if (allocated(error)) exit steps
         rc = trc_hessian(h, ha)
         print '(a,es9.2)', "  the C ABI from a loose SCF: worst |H - H_pyscf| ", maxval(abs(ha - c%hess))
         call check(error, rc == TRC_OK .and. all(abs(ha - c%hess) < CAPI_TOL), "analytic vs pyscf, worst "// &
                    to_string(real(maxval(abs(ha - c%hess)), dp), "es9.2"))
      end block steps
      rc = trc_destroy(h)
   end subroutine test_capi

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: c
      type(trc_basis_t) :: b, aux
      type(trc_scf_result_t) :: scf
      type(trc_rimp2_hess_options_t) :: defaults
      type(trc_rimp2_hess_result_t) :: res
      character(len=:), allocatable :: msg
      type(c_ptr) :: h
      integer(c_int) :: rc
      call read_case("water_6-31gs", c)
      call context(c, "", 1, 2, h, rc)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_rimp2(h)
      if (rc == TRC_OK) rc = trc_run_hessian(h)
      call check(error, rc == TRC_ERR_UNSUPPORTED, "RI-MP2 over UHF must be refused, status "//to_string(int(rc)))
      rc = trc_destroy(h)
      if (allocated(error)) return
      call context(c, "tpss", 0, 1, h, rc)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_rimp2(h)
      if (rc == TRC_OK) rc = trc_run_hessian(h)
      call check(error, rc == TRC_ERR_UNSUPPORTED, "RI-MP2 over a meta-GGA must be refused, status "//to_string(int(rc)))
      rc = trc_destroy(h)
      if (allocated(error)) return
      ! A core with nothing left to correlate, through the Fortran entry
      call converge(c, b, aux, scf)
      c%nfrozen = 5
      call hessian(c, b, aux, scf, defaults, res, msg)
      call check(error, index(msg, "frozen core") > 0 .and. .not. allocated(res%hess), "every orbital frozen: "//msg)
      call aux%release()
      call b%release()
   end subroutine test_refusals

   subroutine context(c, functional, charge, multiplicity, h, rc)
      !! The case in a context, its SCF loose, before any run; the first bad status.
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: functional
      integer, intent(in) :: charge, multiplicity
      type(c_ptr), intent(out) :: h
      integer(c_int), intent(out) :: rc
      h = c_null_ptr
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, 3_c_int, real(c%z, c_double), reshape(real(c%r, c_double), [9]), &
                                              int(charge, c_int), int(multiplicity, c_int))
      if (rc == TRC_OK) rc = trc_set_force_cartesian(h, merge(1_c_int, 0_c_int, c%cart))
      if (rc == TRC_OK) rc = trc_set_basis_json(h, "basis_sets/"//trim(c%basis)//".json"//c_null_char)
      if (rc == TRC_OK) rc = trc_set_aux_json(h, "basis_sets/"//trim(c%aux)//".json"//c_null_char)
      if (rc == TRC_OK) rc = trc_set_method(h, functional//c_null_char, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_rimp2(h, int(c%nfrozen, c_int), 0_c_int)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-8_c_double, 1.0e-4_c_double, 100_c_int, 8_c_int)
      if (rc == TRC_OK) rc = trc_set_hessian_method(h, TRC_HESSIAN_ANALYTIC)
   end subroutine context

   subroutine read_case(name, c)
      character(len=*), intent(in) :: name
      type(case_t), intent(out) :: c
      real(dp) :: z(3)
      integer :: u, natm
      c%name = name
      c%basis = name(index(name, "_") + 1:)
      c%cart = c%basis == "6-31gs"
      c%aux = merge("cc-pvdz-rifit", "cc-pvtz-rifit", c%cart)
      call ref_require("hessian_rimp2_"//name//".ref", u)
      call ref_read_int(u, "NAT", natm)
      call ref_read_int(u, "NFROZEN", c%nfrozen)
      call ref_read_vector(u, "Z", 3, z)
      call ref_read_matrix(u, "COORDS", 3, 3, c%r)
      call ref_read_real(u, "E_CORR", c%e_corr)
      call ref_read_matrix(u, "HESS", 9, 9, c%hess)
      call ref_close(u)
      c%z = nint(z)
   end subroutine read_case

   subroutine load(name, c, b)
      character(len=*), intent(in) :: name
      type(case_t), intent(in) :: c
      type(trc_basis_t), intent(out) :: b
      type(error_t) :: err
      call trc_basis_from_json("basis_sets/"//trim(name)//".json", 3, c%z, c%r, b, err, force_cart=c%cart)
      if (err%has_error()) error stop "check_hessian_rimp2: a basis did not load"
      b%spherical = .not. c%cart
      call b%to_device()
   end subroutine load

   subroutine converge(c, b, aux, scf)
      type(case_t), intent(in) :: c
      type(trc_basis_t), intent(out) :: b, aux
      type(trc_scf_result_t), intent(out) :: scf
      type(trc_scf_options_t) :: o
      integer :: dev
      dev = trc_bind_device(0)
      call load(c%basis, c, b)
      call load(c%aux, c, aux)
      o%conv_energy = 1.0e-12_dp
      o%conv_density = 1.0e-10_dp
      o%conv_diis = 1.0e-10_dp
      o%eri_thresh = 1.0e-13_dp
      o%max_iteration = 200
      call trc_scf_run(b, 5, 5, o, scf)
   end subroutine converge

   subroutine hessian(c, b, aux, scf, o, res, msg)
      type(case_t), intent(in) :: c
      type(trc_basis_t), intent(inout) :: b, aux
      type(trc_scf_result_t), intent(in) :: scf
      type(trc_rimp2_hess_options_t), intent(in) :: o
      type(trc_rimp2_hess_result_t), intent(out) :: res
      character(len=:), allocatable, intent(out) :: msg
      type(trc_linalg_t) :: la
      type(trc_rimp2_hess_options_t) :: opts
      type(trc_hess_orbitals_t) :: orbitals
      type(error_t) :: err
      integer :: n
      opts = o
      opts%eri_thresh = 1.0e-13_dp
      ! The asymmetry is linear in the residual: cc-pVTZ leaves 8e-9 at the default 1e-8.
      opts%conv_residual = 1.0e-9_dp
      opts%nfrozen = c%nfrozen
      n = size(scf%eps, 1) - scf%n_lindep
      call la%init(b%nao)
      orbitals%nocc = [5]
      orbitals%c = scf%cmo(:, 1:n, :)
      orbitals%eps = scf%eps(1:n, :)
      call trc_rimp2_hessian(b, aux, la, orbitals, opts, res, err)
      call la%release()
      msg = ""
      if (err%has_error()) msg = err%get_message()
   end subroutine hessian

end module check_hessian_rimp2_suite

program check_hessian_rimp2
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_hessian_rimp2_suite, only: collect_hessian_rimp2
   implicit none
   integer :: stat
   stat = 0
   ! Serial: every case runs its own SCF on the one device.
   call run_testsuite(collect_hessian_rimp2, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_hessian_rimp2
