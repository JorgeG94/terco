module check_hessian_pcm_suite
   !!
   !! The analytic Hessian in a polarisable continuum (trc_scf_hess_pcm, trc_pcm_hess), through the C ABI:
   !!
   !! A. Water/6-31G* against pyscf's analytic Hessian, hessian_pcm_water_6-31gs.ref: RHF in C-PCM and
   !!    IEF-PCM.
   !!
   !! B. Kohn-Sham, density-fitted: what the continuum adds to the Hessian, against what it adds to
   !!    central differences of the gradient. The whole Hessians differ by 2e-4 Eh/Bohr^2 with or without
   !!    a continuum, since the analytic one leaves out the motion of the integration grid; the
   !!    continuum's part, 4e-3, agrees to 1e-6 at either step of 0.005 and 0.002 Bohr (PBE0 with exact
   !!    integrals in IEF-PCM: 1.2e-6). That is the grid's too: 1.5e-5 on grid level 1.
   !!
   !! C. The UHF cation in IEF-PCM, a charged solute with far larger cavity terms, against differences at 0.002
   !!    and 0.001 Bohr, extrapolated: (4 H(h) - H(2h))/3 is free of the h^2 error. The steps are small because
   !!    the third derivative of the cavity's switching function jumps. Not against pyscf: its UHF PCM Hessian (2.14)
   !!    is 1.3e-6 Eh/Bohr^2 from these differences, at any step, where terco's is 6e-8.
   !!
   !! The atoms are off every axis, so no block vanishes by symmetry.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_char, c_null_char
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector, ref_read_matrix
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_jkfit_json, &
                               trc_set_force_cartesian, trc_set_method, trc_set_convergence, trc_set_screening, &
                               trc_set_df, trc_set_pcm, trc_run_scf, trc_run_hessian, trc_hessian, &
                               trc_set_hessian_method, trc_set_hessian_step, trc_message, TRC_OK
   implicit none
   private
   public :: collect_hessian_pcm

   real(dp), parameter :: WATER_EPS = 78.3553_dp
   real(dp), parameter :: TOL_PYSCF = 5.0e-7_dp
   real(dp), parameter :: TOL_DIFFERENCES = 2.5e-6_dp
   real(dp), parameter :: STEP = 5.0e-3_dp
   real(dp), parameter :: COORDS(3, 3) = reshape([0.0756_dp, -0.0567_dp, 0.2217_dp, 0.5858_dp, 1.3417_dp, -0.7748_dp, &
                                                 -0.7937_dp, -1.1905_dp, -0.9071_dp], [3, 3])

   type :: case_t
      character(len=8) :: model = "iefpcm"
      character(len=16) :: functional = ""
      integer :: charge = 0, multiplicity = 1
      logical :: df = .false., cart = .false.
   end type case_t

contains

   subroutine collect_hessian_pcm(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("RHF in C-PCM vs pyscf", test_cpcm), &
                  new_unittest("RHF in IEF-PCM vs pyscf", test_iefpcm), &
                  new_unittest("UHF cation in IEF-PCM vs differences of the gradient", test_uhf), &
                  new_unittest("B3LYP --df: what C-PCM adds, vs differences of the gradient", test_df) &
                  ]
   end subroutine collect_hessian_pcm

   subroutine test_cpcm(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, case_t(model="cpcm", cart=.true.), "cpcm")
   end subroutine test_cpcm

   subroutine test_iefpcm(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, case_t(cart=.true.), "iefpcm")
   end subroutine test_iefpcm

   subroutine test_uhf(error)
      type(error_type), allocatable, intent(out) :: error
      call against_extrapolation(error, case_t(charge=1, multiplicity=2, cart=.true.))
   end subroutine test_uhf

   subroutine test_df(error)
      type(error_type), allocatable, intent(out) :: error
      call against_differences(error, case_t(model="cpcm", functional="b3lyp", df=.true.))
   end subroutine test_df

   subroutine against_pyscf(error, c, tag)
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: tag
      !! Its name in the reference.
      character(len=6), parameter :: TAGS(2) = ["cpcm  ", "iefpcm"]
      real(dp) :: z(3), geometry(3, 3), hess_ref(9, 9), hess(9, 9), e_ref, worst
      integer :: u, natm, k
      call ref_require('hessian_pcm_water_6-31gs.ref', u)
      call ref_read_int(u, 'NAT', natm)
      call ref_read_vector(u, 'Z', 3, z)
      call ref_read_matrix(u, 'COORDS', 3, 3, geometry)
      ! The file is read in order: past the other cases' values.
      do k = 1, size(TAGS)
         call ref_read_real(u, 'E_'//trim(TAGS(k)), e_ref)
         call ref_read_matrix(u, 'HESS_'//trim(TAGS(k)), 9, 9, hess_ref)
         if (TAGS(k) == tag) exit
      end do
      call ref_close(u)
      call hessian_of(error, c, 'basis_sets/6-31gs.json', geometry, 0.0_dp, hess)
      if (allocated(error)) return
      worst = maxval(abs(hess - hess_ref))
      print '(a,es10.2)', "  "//tag//": worst |analytic - pyscf| ", worst
      call check(error, worst <= TOL_PYSCF, "the analytic Hessian differs from pyscf's by "//to_string(worst, "es10.2"))
   end subroutine against_pyscf

   subroutine against_extrapolation(error, c)
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: c
      real(dp), parameter :: SMALL = 1.0e-3_dp
      real(dp) :: hess(9, 9), near(9, 9), far(9, 9), worst
      call hessian_of(error, c, 'basis_sets/6-31gs.json', COORDS, 0.0_dp, hess)
      if (.not. allocated(error)) call hessian_of(error, c, 'basis_sets/6-31gs.json', COORDS, SMALL, near)
      if (.not. allocated(error)) call hessian_of(error, c, 'basis_sets/6-31gs.json', COORDS, 2.0_dp*SMALL, far)
      if (allocated(error)) return
      worst = maxval(abs(hess - (4.0_dp*near - far)/3.0_dp))
      print '(a,es10.2)', "  cation "//trim(c%model)//": worst |analytic - differences| ", worst
      call check(error, worst <= TOL_PYSCF, "the analytic Hessian differs from the gradient's differences by "// &
                 to_string(worst, "es10.2"))
   end subroutine against_extrapolation

   subroutine against_differences(error, c)
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: c
      type(case_t) :: vacuum
      real(dp) :: hess(9, 9), differences(9, 9), hess0(9, 9), differences0(9, 9), worst
      vacuum = c
      vacuum%model = ""
      call hessian_of(error, c, 'basis_sets/def2-svp.json', COORDS, 0.0_dp, hess)
      if (.not. allocated(error)) call hessian_of(error, c, 'basis_sets/def2-svp.json', COORDS, STEP, differences)
      if (.not. allocated(error)) call hessian_of(error, vacuum, 'basis_sets/def2-svp.json', COORDS, 0.0_dp, hess0)
      if (.not. allocated(error)) call hessian_of(error, vacuum, 'basis_sets/def2-svp.json', COORDS, STEP, differences0)
      if (allocated(error)) return
      worst = maxval(abs((hess - hess0) - (differences - differences0)))
      print '(a,es10.2,a,es10.2)', "  "//trim(c%functional)//" "//trim(c%model)//": the continuum's part ", &
         maxval(abs(hess - hess0)), ", worst |analytic - differences| ", worst
      call check(error, worst <= TOL_DIFFERENCES, "the continuum's part of the Hessian differs from the gradient's "// &
                 "differences by "//to_string(worst, "es10.2"))
   end subroutine against_differences

   subroutine hessian_of(error, c, basis, geometry, h_step, hess)
      !! Water's Hessian: analytic at h_step 0, else central differences at that step.
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: basis
      real(dp), intent(in) :: geometry(3, 3), h_step
      real(dp), intent(out) :: hess(9, 9)
      type(c_ptr) :: h
      integer(c_int) :: rc, ignored
      real(c_double) :: buffer(81)
      hess = 0.0_dp
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, 3_c_int, [8.0_c_double, 1.0_c_double, 1.0_c_double], &
                                              reshape(real(geometry, c_double), [9]), int(c%charge, c_int), &
                                              int(c%multiplicity, c_int))
      if (rc == TRC_OK .and. c%cart) rc = trc_set_force_cartesian(h, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, basis//c_null_char)
      if (rc == TRC_OK) rc = trc_set_method(h, trim(c%functional)//c_null_char, 3_c_int)
      if (rc == TRC_OK .and. c%df) rc = trc_set_jkfit_json(h, "basis_sets/def2-universal-jkfit.json"//c_null_char)
      if (rc == TRC_OK .and. c%df) rc = trc_set_df(h, 1_c_int)
      if (rc == TRC_OK .and. c%model /= '') rc = trc_set_pcm(h, trim(c%model)//c_null_char, real(WATER_EPS, c_double), 0_c_int, 0.0_c_double)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-13_c_double, 1.0e-10_c_double, 200_c_int, 8_c_int)
      if (rc == TRC_OK) rc = trc_set_screening(h, 1.0e-13_c_double)
      if (rc == TRC_OK) rc = trc_set_hessian_method(h, merge(1_c_int, 0_c_int, h_step <= 0.0_dp))
      if (rc == TRC_OK .and. h_step > 0.0_dp) rc = trc_set_hessian_step(h, real(h_step, c_double))
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_hessian(h)
      if (rc == TRC_OK) rc = trc_hessian(h, buffer)
      if (rc == TRC_OK) then
         hess = reshape(real(buffer, dp), [9, 9])
      else
         call test_failed(error, "the Hessian did not run: "//message_of(h))
      end if
      ignored = trc_destroy(h)
   end subroutine hessian_of

   function message_of(h) result(text)
      type(c_ptr), intent(in) :: h
      character(len=:), allocatable :: text
      character(kind=c_char, len=1024) :: buffer
      integer(c_int) :: rc
      integer :: k
      buffer = ""
      rc = trc_message(h, buffer, 1024_c_int)
      k = index(buffer, c_null_char)
      if (k == 0) k = len_trim(buffer) + 1
      text = buffer(1:k - 1)
   end function message_of

end module check_hessian_pcm_suite

program check_hessian_pcm
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_hessian_pcm_suite, only: collect_hessian_pcm
   implicit none
   integer :: nfail
   nfail = 0
   call run_testsuite(collect_hessian_pcm, error_unit, nfail, parallel=.false.)
   if (nfail > 0) error stop 1
end program check_hessian_pcm
