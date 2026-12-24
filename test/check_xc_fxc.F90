module check_xc_fxc_suite
   !!
   !! The second derivatives the analytic Hessian takes from a functional
   !! (xc_eval_point_fxc_polar), kernel by kernel, against libxc through
   !! test/pyscf_refs/generate.py's gen_xc_fxc: six polarised points off the kinks of the
   !! piecewise kernels. First derivatives too.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_matrix, ref_read_str
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_xc_functional, only: XC_MAX_KERNELS
   use trc_xc_functional_fxc, only: xc_eval_point_fxc_polar, XC_NX, XC_NF, XC_KERNEL_COUNT
   implicit none
   private
   public :: collect_xc_fxc

   integer, parameter :: FIRST(XC_NF) = [1, 1, 2, 1, 1, 1, 2, 2, 2, 1, 1, 2, 2, 3, 3, 3, 4, 4, 5, &
                                         3, 3, 4, 4, 5, 5, 6, 6, 7]
   integer, parameter :: SECOND(XC_NF) = [1, 2, 2, 3, 4, 5, 3, 4, 5, 6, 7, 6, 7, 3, 4, 5, 4, 5, 5, &
                                          6, 7, 6, 7, 6, 7, 6, 7, 7]
   !! The pair of each packed second derivative.
   real(dp), parameter :: TOL = 1.0e-9_dp
   !! On a derivative times its variables, relative to the largest first derivative times its own.

contains

   subroutine collect_xc_fxc(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("every kernel's first and second derivatives, vs libxc", test_libxc), &
                  new_unittest("the coefficients of a composition", test_composition) &
                  ]
   end subroutine collect_xc_fxc

   subroutine test_libxc(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), allocatable :: x(:, :), ref(:, :)
      real(dp) :: v(XC_NX), h(XC_NF), coef(XC_MAX_KERNELS)
      real(dp) :: unit, err, worst, worst_all, side
      character(len=32) :: name
      integer :: kid(XC_MAX_KERNELS)
      integer :: iu, nk, np, k, g, i, nbad
      call ref_require("xc_fxc.ref", iu)
      call ref_read_int(iu, "NKERNEL", nk)
      call ref_read_int(iu, "NPOINT", np)
      call check(error, nk, XC_KERNEL_COUNT, "the reference does not hold every kernel")
      if (allocated(error)) return
      allocate (x(XC_NX, np), ref(XC_NX + XC_NF, np))
      call ref_read_matrix(iu, "X", XC_NX, np, x)
      coef = 1.0_dp
      nbad = 0
      worst_all = 0.0_dp
      do k = 1, nk
         kid = k
         call ref_read_str(iu, "KERNEL", name)
         call ref_read_matrix(iu, "D", XC_NX + XC_NF, np, ref)
         worst = 0.0_dp
         do g = 1, np
            call xc_eval_point_fxc_polar(1, kid, coef, x(:, g), v, h)
            unit = maxval(abs(ref(1:XC_NX, g)*x(:, g)))
            err = 0.0_dp
            do i = 1, XC_NX
               err = max(err, abs((v(i) - ref(i, g))*x(i, g)))
            end do
            do i = 1, XC_NF
               side = abs(x(FIRST(i), g)*x(SECOND(i), g))
               err = max(err, abs(h(i) - ref(XC_NX + i, g))*side)
            end do
            ! A NaN is unordered: count anything that is not below the tolerance.
            if (.not. err/unit < TOL) worst = max(worst, merge(err/unit, huge(1.0_dp), err == err))
            worst_all = max(worst_all, err/unit)
         end do
         if (worst > 0.0_dp) then
            nbad = nbad + 1
            print '(a,es10.2)', "  "//trim(name)//" is not libxc's: ", worst
         end if
      end do
      call ref_close(iu)
      print '(a,es10.2)', "  worst relative difference, every kernel: ", worst_all
      call check(error, nbad, 0, to_string(nbad)//" kernels differ from libxc")
   end subroutine test_libxc

   subroutine test_composition(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: X(XC_NX) = [0.05_dp, 0.03_dp, 1.0e-3_dp, 2.0e-4_dp, 5.0e-4_dp, 0.03_dp, 0.02_dp]
      real(dp) :: v(XC_NX), h(XC_NF), v1(XC_NX), h1(XC_NF), v2(XC_NX), h2(XC_NF), coef(XC_MAX_KERNELS)
      integer :: kid(XC_MAX_KERNELS)
      coef = 0.0_dp
      kid = 0
      coef(1:2) = [0.3_dp, -1.7_dp]
      kid(1:2) = [1, XC_KERNEL_COUNT]
      call xc_eval_point_fxc_polar(2, kid, coef, X, v, h)
      call xc_eval_point_fxc_polar(1, kid, coef/0.3_dp, X, v1, h1)
      kid(1) = XC_KERNEL_COUNT
      call xc_eval_point_fxc_polar(1, kid, coef/0.3_dp, X, v2, h2)
      call check(error, all(abs(v - 0.3_dp*v1 + 1.7_dp*v2) <= 1.0e-12_dp*maxval(abs(v))), "first derivatives")
      if (allocated(error)) return
      call check(error, all(abs(h - 0.3_dp*h1 + 1.7_dp*h2) <= 1.0e-12_dp*maxval(abs(h))), "second derivatives")
   end subroutine test_composition

end module check_xc_fxc_suite

program check_xc_fxc
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_xc_fxc_suite, only: collect_xc_fxc
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_xc_fxc, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_xc_fxc
