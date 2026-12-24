module check_capi_nmr_suite
   !! trc_check_nmr, trc_run_nmr and trc_nmr_shieldings through the C ABI: the numbers against the reference
   !! check_nmr.F90 compares the Fortran driver with (test/pyscf_refs/nmr_water_6-31gs_hf.ref), and what the calls
   !! answer when there is nothing to give or the settings are not covered.
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr, c_null_char
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_test_basis, only: read_xyz
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_matrix3
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_force_cartesian, &
                               trc_set_method, trc_set_convergence, trc_run_scf, trc_check_nmr, trc_run_nmr, &
                               trc_nmr_shieldings, TRC_OK, TRC_ERR_STATE, TRC_ERR_UNSUPPORTED, TRC_ERR_BADARG
   implicit none
   private
   public :: collect_capi_nmr

contains

   subroutine collect_capi_nmr(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("RHF shieldings match pyscf, and a changed setting drops them", test_values), &
                  new_unittest("the uncovered settings are refused before the SCF", test_refusals) &
                  ]
   end subroutine collect_capi_nmr

   subroutine water(h, multiplicity, functional, rc)
      !! A context holding water in 6-31G*, Cartesian; `rc` is the first status that is not TRC_OK.
      type(c_ptr), intent(out) :: h
      integer(c_int), intent(in) :: multiplicity
      character(len=*), intent(in) :: functional
      integer(c_int), intent(out) :: rc
      integer :: natm
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)
      call read_xyz('water.xyz', natm, zint, at_r)
      h = c_null_ptr
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, int(natm, c_int), real(zint, c_double), reshape(at_r, [3*natm]), &
                                              0_c_int, multiplicity)
      if (rc == TRC_OK) rc = trc_set_force_cartesian(h, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, 'basis_sets/6-31gs.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_method(h, functional//c_null_char, 3_c_int)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-12_c_double, 1.0e-10_c_double, 200_c_int, 10_c_int)
   end subroutine water

   subroutine test_values(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc, ignored
      real(c_double) :: sigma(3, 3, 3), dia(3, 3, 3), para(3, 3, 3), iso(3), aniso(3)
      real(dp) :: e_ref, dia_ref(3, 3, 3), para_ref(3, 3, 3), worst
      integer :: u, natm, ia
      call ref_require('nmr_water_6-31gs_hf.ref', u)
      call ref_read_int(u, 'NATM', natm)
      call ref_read_real(u, 'E_SCF', e_ref)
      call ref_read_matrix3(u, 'DIA', 3, 3, 3, dia_ref)
      call ref_read_matrix3(u, 'PARA', 3, 3, 3, para_ref)
      call ref_close(u)
      steps: block
         call water(h, 1_c_int, '', rc)
         call check(error, rc == TRC_OK, "setup")
         if (allocated(error)) exit steps
         call check(error, trc_check_nmr(h) == TRC_OK, "trc_check_nmr refuses a closed-shell Hartree-Fock run")
         if (allocated(error)) exit steps
         call check(error, trc_run_nmr(h) == TRC_ERR_STATE, "trc_run_nmr without an SCF is not a state error")
         if (allocated(error)) exit steps
         call check(error, trc_run_scf(h) == TRC_OK, "the SCF")
         if (allocated(error)) exit steps
         rc = trc_nmr_shieldings(h, 3_c_int, sigma, dia, para, iso, aniso)
         call check(error, rc == TRC_ERR_STATE, "the getter before trc_run_nmr is not a state error")
         if (allocated(error)) exit steps
         call check(error, trc_run_nmr(h) == TRC_OK, "trc_run_nmr")
         if (allocated(error)) exit steps
         rc = trc_nmr_shieldings(h, 2_c_int, sigma, dia, para, iso, aniso)
         call check(error, rc == TRC_ERR_BADARG, "arrays of two atoms are accepted for three")
         if (allocated(error)) exit steps
         rc = trc_nmr_shieldings(h, 3_c_int, sigma, dia, para, iso, aniso)
         call check(error, rc == TRC_OK, "trc_nmr_shieldings")
         if (allocated(error)) exit steps
         worst = max(maxval(abs(dia - dia_ref)), maxval(abs(para - para_ref)), maxval(abs(sigma - dia_ref - para_ref)))
         call check(error, all(abs(dia - dia_ref) < 3.0e-5_dp) .and. all(abs(para - para_ref) < 3.0e-5_dp) .and. &
                    all(abs(sigma - dia_ref - para_ref) < 3.0e-5_dp), "the tensors differ from pyscf's by "// &
                    to_string(worst, "es10.2")//" ppm")
         if (allocated(error)) exit steps
         do ia = 1, 3
            call check(error, abs(3.0_dp*iso(ia) - sigma(1, 1, ia) - sigma(2, 2, ia) - sigma(3, 3, ia)) < 1.0e-9_dp, &
                       "the isotropic value is not a third of the trace")
            if (allocated(error)) exit steps
         end do
         call check(error, all(aniso > 1.0_dp), "no anisotropy")
         if (allocated(error)) exit steps
         rc = trc_set_method(h, 'pbe'//c_null_char, 3_c_int)
         rc = trc_nmr_shieldings(h, 3_c_int, sigma, dia, para, iso, aniso)
         call check(error, rc == TRC_ERR_STATE, "a changed method leaves the old shieldings readable")
      end block steps
      ignored = trc_destroy(h)
   end subroutine test_values

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc, ignored
      call water(h, 3_c_int, '', rc)
      call check(error, rc == TRC_OK, "triplet: setup")
      if (.not. allocated(error)) call check(error, trc_check_nmr(h) == TRC_ERR_UNSUPPORTED, "a triplet is not refused")
      ignored = trc_destroy(h)
      if (allocated(error)) return
      call water(h, 1_c_int, 'wb97x', rc)
      call check(error, rc == TRC_OK, "wb97x: setup")
      if (.not. allocated(error)) call check(error, trc_check_nmr(h) == TRC_ERR_UNSUPPORTED, "wB97X is not refused")
      ignored = trc_destroy(h)
   end subroutine test_refusals

end module check_capi_nmr_suite

program check_capi_nmr
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_capi_nmr_suite, only: collect_capi_nmr
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_capi_nmr, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_capi_nmr
