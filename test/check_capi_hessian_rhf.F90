module check_capi_hessian_rhf_suite
   !!
   !! trc_set_hessian_method(TRC_HESSIAN_ANALYTIC) through the C ABI: water/6-31G* against the
   !! pyscf anchor check_hessian_rhf uses, from an SCF at the default, loose convergence (the
   !! entry continues it); the finite-difference Hessian of the same context; the UHF
   !! water cation; a functional with VV10, on both of its grids; and what the analytic one
   !! must refuse instead of answering for something else.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr, c_null_char
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector, ref_read_matrix
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_force_cartesian, &
                               trc_set_method, trc_set_convergence, trc_run_scf, trc_run_hessian, &
                               trc_hessian, trc_set_hessian_method, trc_hessian_method, trc_set_df, trc_set_jkfit_json, &
                               trc_set_aux_json, trc_run_rimp2, &
                               trc_set_nlc_grid, trc_save_scf, trc_load_scf, &
                               TRC_OK, TRC_ERR_BADARG, TRC_ERR_UNSUPPORTED, TRC_ERR_STATE, TRC_HESSIAN_FD, &
                               TRC_HESSIAN_ANALYTIC
   implicit none
   private
   public :: collect_capi_hessian_rhf

   real(dp), parameter :: TOL = 1.0e-7_dp
   !! From an SCF continued to a commutator of 1e-7.
   real(dp), parameter :: DFT_TOL = 1.0e-6_dp
   !! The same: a frozen coarse grid's Hessian moves further with the density.
   real(dp), parameter :: FD_TOL = 5.0e-5_dp
   !! The finite difference's own truncation at h = 0.005 Bohr (1.2e-5 measured here).

contains

   subroutine collect_capi_hessian_rhf(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("analytic vs pyscf from a loose SCF, and vs the finite difference", test_analytic), &
                  new_unittest("UHF: the water cation vs pyscf from a loose SCF", test_uhf), &
                  new_unittest("RKS: wB97X-V water vs pyscf from a loose SCF", test_rks), &
                  new_unittest("bad arguments and what the analytic Hessian does not cover", test_refusals) &
                  ]
   end subroutine collect_capi_hessian_rhf

   subroutine setup(h, functional, href, rc)
      !! water/6-31G* (Cartesian) at the anchor's geometry, before the SCF; the first bad status.
      type(c_ptr), intent(out) :: h
      character(len=*), intent(in) :: functional
      real(dp), intent(out) :: href(9, 9)
      integer(c_int), intent(out) :: rc
      integer :: u, natm
      real(dp) :: z(3), r(3, 3), e
      call ref_require("hessian_rhf_water_6-31gs.ref", u)
      call ref_read_int(u, "NAT", natm)
      call ref_read_vector(u, "Z", 3, z)
      call ref_read_matrix(u, "COORDS", 3, 3, r)
      call ref_read_real(u, "E_SCF", e)
      call ref_read_matrix(u, "HESS", 9, 9, href)
      call ref_close(u)
      h = c_null_ptr
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, 3_c_int, real(z, c_double), reshape(real(r, c_double), [9]), 0_c_int, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_force_cartesian(h, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, "basis_sets/6-31gs.json"//c_null_char)
      if (rc == TRC_OK) rc = trc_set_method(h, functional//c_null_char, 1_c_int)
   end subroutine setup

   subroutine test_analytic(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc, method
      real(dp) :: href(9, 9)
      real(c_double) :: ha(9, 9), hf(9, 9)
      ha = 0.0_c_double
      hf = 0.0_c_double
      steps: block
         call setup(h, "", href, rc)
         call check(error, rc == TRC_OK, "setup")
         if (allocated(error)) exit steps
         rc = trc_hessian_method(h, method)
         call check(error, rc == TRC_OK .and. method == TRC_HESSIAN_FD, "the default method is not the finite difference")
         if (allocated(error)) exit steps
         rc = trc_set_convergence(h, 1.0e-8_c_double, 1.0e-4_c_double, 100_c_int, 8_c_int)
         rc = trc_set_hessian_method(h, TRC_HESSIAN_ANALYTIC)
         call check(error, rc == TRC_OK, "set_hessian_method")
         if (allocated(error)) exit steps
         rc = trc_run_hessian(h)
         call check(error, rc == TRC_ERR_STATE, "a Hessian without an SCF must be a state error")
         if (allocated(error)) exit steps
         rc = trc_run_scf(h)
         call check(error, rc == TRC_OK, "run_scf")
         if (allocated(error)) exit steps
         rc = trc_run_hessian(h)
         call check(error, rc == TRC_OK, "run_hessian, analytic")
         if (allocated(error)) exit steps
         rc = trc_hessian(h, ha)
         print '(a,es10.2)', "  analytic from a loose SCF: worst |H - H_pyscf| ", maxval(abs(ha - href))
         ! all(), not maxval: maxval skips a NaN
         call check(error, rc == TRC_OK .and. all(abs(ha - href) < TOL), "analytic vs pyscf, worst "// &
                    to_string(real(maxval(abs(ha - href)), dp), "es10.2"))
         if (allocated(error)) exit steps
         rc = trc_set_hessian_method(h, TRC_HESSIAN_FD)
         rc = trc_hessian(h, hf)
         call check(error, rc /= TRC_OK, "changing the method must drop the last Hessian")
         if (allocated(error)) exit steps
         rc = trc_run_hessian(h)
         call check(error, rc == TRC_OK, "run_hessian, finite difference")
         if (allocated(error)) exit steps
         rc = trc_hessian(h, hf)
         print '(a,es10.2)', "  analytic vs finite difference: worst ", maxval(abs(ha - hf))
         call check(error, rc == TRC_OK .and. all(abs(ha - hf) < FD_TOL), "analytic vs finite difference, worst "// &
                    to_string(real(maxval(abs(ha - hf)), dp), "es10.2"))
      end block steps
      rc = trc_destroy(h)
   end subroutine test_analytic

   subroutine test_uhf(error)
      !! The water cation against check_hessian_uhf's anchor, from the same loose SCF.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc
      integer :: u, n
      real(dp) :: z(3), r(3, 3), e, href(9, 9)
      real(c_double) :: ha(9, 9)
      ha = 0.0_c_double
      call ref_require("hessian_uhf_water_cation_6-31gs.ref", u)
      call ref_read_int(u, "NAT", n)
      call ref_read_vector(u, "Z", 3, z)
      call ref_read_matrix(u, "COORDS", 3, 3, r)
      call ref_read_int(u, "NALPHA", n)
      call ref_read_int(u, "NBETA", n)
      call ref_read_real(u, "E_SCF", e)
      call ref_read_matrix(u, "HESS", 9, 9, href)
      call ref_close(u)
      h = c_null_ptr
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, 3_c_int, real(z, c_double), reshape(real(r, c_double), [9]), 1_c_int, 2_c_int)
      if (rc == TRC_OK) rc = trc_set_force_cartesian(h, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, "basis_sets/6-31gs.json"//c_null_char)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-8_c_double, 1.0e-4_c_double, 100_c_int, 8_c_int)
      if (rc == TRC_OK) rc = trc_set_hessian_method(h, TRC_HESSIAN_ANALYTIC)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_hessian(h)
      if (rc == TRC_OK) rc = trc_hessian(h, ha)
      print '(a,es10.2)', "  UHF, analytic from a loose SCF: worst |H - H_pyscf| ", maxval(abs(ha - href))
      call check(error, rc == TRC_OK .and. all(abs(ha - href) < TOL), "UHF analytic vs pyscf, status "// &
                 to_string(int(rc))//", worst "//to_string(real(maxval(abs(ha - href)), dp), "es10.2"))
      rc = trc_destroy(h)
   end subroutine test_uhf

   subroutine test_rks(error)
      !! check_hessian_dft's wB97X-V water, whose reference is on terco's level 0 grids, from a
      !! saved SCF read back: a loaded one holds no grid, so the entry must build it.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc
      integer :: u
      real(dp) :: href(9, 9), hartree_fock(9, 9), e
      character(len=*), parameter :: FILE = "check_capi_hessian_rks.trc"
      real(c_double) :: ha(9, 9)
      ha = 0.0_c_double
      call setup(h, "wb97x-v", hartree_fock, rc)
      call ref_require("hessian_dft_water_wb97x-v.ref", u)
      call ref_read_real(u, "E_SCF", e)
      call ref_read_matrix(u, "HESS", 9, 9, href)
      call ref_close(u)
      if (rc == TRC_OK) rc = trc_set_method(h, "wb97x-v"//c_null_char, 0_c_int)
      if (rc == TRC_OK) rc = trc_set_nlc_grid(h, 0_c_int)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-8_c_double, 1.0e-4_c_double, 100_c_int, 8_c_int)
      if (rc == TRC_OK) rc = trc_set_hessian_method(h, TRC_HESSIAN_ANALYTIC)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_save_scf(h, FILE//c_null_char)
      if (rc == TRC_OK) rc = trc_load_scf(h, FILE//c_null_char)
      if (rc == TRC_OK) rc = trc_run_hessian(h)
      if (rc == TRC_OK) rc = trc_hessian(h, ha)
      print '(a,es10.2)', "  wB97X-V, analytic from a loose SCF: worst |H - H_pyscf| ", maxval(abs(ha - href))
      call check(error, rc == TRC_OK .and. all(abs(ha - href) < DFT_TOL), "wB97X-V analytic vs pyscf, status "// &
                 to_string(int(rc))//", worst "//to_string(real(maxval(abs(ha - href)), dp), "es10.2"))
      rc = trc_destroy(h)
      open (newunit=u, file=FILE, status="old", iostat=rc)
      if (rc == 0) close (u, status="delete")
   end subroutine test_rks

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc
      real(dp) :: href(9, 9)
      integer :: k
      character(len=*), parameter :: WHAT(2) = [character(len=34) :: "a double hybrid without its RI-MP2", "RI-MP2 on --df"]
      do k = 1, size(WHAT)
         call setup(h, trim(merge("b2plyp", "      ", k == 1)), href, rc)
         if (rc == TRC_OK) rc = trc_set_hessian_method(h, 7_c_int)
         call check(error, rc == TRC_ERR_BADARG, "method 7 must be a bad argument")
         if (.not. allocated(error)) then
            rc = trc_set_hessian_method(h, TRC_HESSIAN_ANALYTIC)
            if (k == 2) then
               rc = trc_set_jkfit_json(h, "basis_sets/def2-universal-jkfit.json"//c_null_char)
               if (rc == TRC_OK) rc = trc_set_df(h, 1_c_int)
               if (rc == TRC_OK) rc = trc_set_aux_json(h, "basis_sets/def2-svp-rifit.json"//c_null_char)
            end if
            if (rc == TRC_OK) rc = trc_run_scf(h)
            if (rc == TRC_OK .and. k == 2) rc = trc_run_rimp2(h)
            call check(error, rc == TRC_OK, trim(WHAT(k))//": the energy")
         end if
         if (.not. allocated(error)) then
            rc = trc_run_hessian(h)
            call check(error, rc == TRC_ERR_UNSUPPORTED, "the analytic Hessian must refuse "//trim(WHAT(k)))
         end if
         rc = trc_destroy(h)
         if (allocated(error)) return
      end do
   end subroutine test_refusals

end module check_capi_hessian_rhf_suite

program check_capi_hessian_rhf
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_capi_hessian_rhf_suite, only: collect_capi_hessian_rhf
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_capi_hessian_rhf, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_capi_hessian_rhf
