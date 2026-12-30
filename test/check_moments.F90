module check_moments_suite
   !!
   !! First and second Cartesian moments (trc_moments_build), s to f in every build, against pyscf
   !! (test/pyscf_refs/generate.py, `moments`): one uncontracted s, p, d and f shell on each of two centres on no
   !! common axis, about a third point.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t
   use trc_moments, only: trc_moments_build, moments_lmax_refusal, MOMENTS_LMAX, N_FIRST_MOMENTS, N_SECOND_MOMENTS
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_matrix3
   implicit none
   private
   public :: collect_moments

   integer, parameter :: NATM = 2, NSH = NATM*(MOMENTS_LMAX + 1)
   real(dp), parameter :: TOL = 1.0e-13_dp
   !! Absolute; the elements are of order one. 2e-15 measured on the host.
   real(dp), parameter :: SAME = 1.0e-15_dp
      !! Between two calls, absolute. Zero with gfortran, flang and nvfortran; 2.8e-17 with ifx 2025.0, elements up to 2.5.

contains

   subroutine collect_moments(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("moments vs pyscf, s to f", test_reference), &
                  new_unittest("a shell above f is refused", test_refusal) &
                  ]
   end subroutine collect_moments

   subroutine probe(b)
      type(trc_basis_t), intent(out) :: b
      integer :: sh_l(NSH), sh_np(NSH), i, l, k
      real(dp) :: sh_e(1, NSH), sh_c(1, NSH), sh_r(3, NSH), at_r(3, NATM)
      at_r = reshape([0.1_dp, -0.3_dp, 0.2_dp, 1.3_dp, 0.6_dp, 0.9_dp], [3, NATM])
      k = 0
      do i = 1, NATM
         do l = 0, MOMENTS_LMAX
            k = k + 1
            sh_l(k) = l
            sh_e(1, k) = 0.7_dp + 0.4_dp*l + 0.1_dp*i
            sh_c(1, k) = gto_norm(l, sh_e(1, k))
            sh_r(:, k) = at_r(:, i)
         end do
      end do
      sh_np = 1
      call b%build(NSH, sh_l, sh_np, sh_e, sh_c, sh_r, NATM, [4.0_dp, 3.0_dp], at_r, 1)
   end subroutine probe

   pure real(dp) function gto_norm(l, a)
      !! Radial normalisation of r^l exp(-a r^2)
      integer, intent(in) :: l
      real(dp), intent(in) :: a
      gto_norm = sqrt(2.0_dp*(2.0_dp*a)**(l + 1.5_dp)/gamma(l + 1.5_dp))
   end function gto_norm

   subroutine test_reference(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      type(trc_pairlist_t) :: pairs
      real(dp), allocatable :: mm(:, :, :), first(:, :, :), ref(:, :, :)
      real(dp) :: worst
      integer :: u, nao
      call ref_require("moments.ref", u)
      call ref_read_int(u, "NAO", nao)
      allocate (ref(nao, nao, N_SECOND_MOMENTS))
      call ref_read_matrix3(u, "MM", nao, nao, N_SECOND_MOMENTS, ref)
      call ref_close(u)
      call probe(b)
      call check(error, b%nao == nao, "number of functions")
      if (allocated(error)) return
      call pairs%build(b, 1.0e-30_dp)
      call b%to_device()
      call pairs%to_device()
      allocate (mm(nao, nao, N_SECOND_MOMENTS), first(nao, nao, N_FIRST_MOMENTS))
      !$acc enter data create(mm, first)
      call trc_moments_build(b, pairs, [0.3_dp, -0.2_dp, 0.5_dp], N_SECOND_MOMENTS, mm)
      call trc_moments_build(b, pairs, [0.3_dp, -0.2_dp, 0.5_dp], N_FIRST_MOMENTS, first)
      !$acc update self(mm, first)
      !$acc exit data delete(mm, first)
      call pairs%release()
      call b%release()
      worst = maxval(abs(mm - ref))
      call check(error, worst < TOL, "moments vs pyscf: "//to_string(worst, "es10.2"))
      if (allocated(error)) return
      worst = maxval(abs(first - mm(:, :, 1:3)))
      call check(error, worst < SAME, "three components are the first three of nine: differ by "//to_string(worst, "es10.2"))
   end subroutine test_reference

   subroutine test_refusal(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      call probe(b)
      call check(error, len(moments_lmax_refusal(b)) == 0, "f is covered")
      if (allocated(error)) return
      b%sh_l(2) = MOMENTS_LMAX + 1
      call check(error, index(moments_lmax_refusal(b), "stop at f") > 0, "g is refused by name")
   end subroutine test_refusal

end module check_moments_suite

program check_moments
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_moments_suite, only: collect_moments
   implicit none
   integer :: stat, dev
   dev = trc_bind_device(0)
   stat = 0
   call run_testsuite(collect_moments, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_moments
