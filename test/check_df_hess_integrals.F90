module check_df_hess_integrals_suite
   !!
   !! The derivative integrals of the RI-MP2 Hessian (src/post_hf/rimp2/trc_df_hess_integrals.F90)
   !! against five-point differences: d(mu nu|P) and d(P|Q) of trc_df_3c and trc_df_2c, contracted
   !! with a fixed density, and the second derivatives of the new first ones. Water, cc-pVDZ with
   !! cc-pVTZ-RIFIT, whose g is this library's highest auxiliary shell at TERCO_LMAX=2; cc-pVTZ
   !! (f) where the build has the kernels.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_cart, only: ncart => cart_ncart_of
   use trc_df_hess_integrals, only: df_hess_integrals_3c_first, df_hess_integrals_3c_second, &
                                    df_hess_integrals_2c_first, df_hess_integrals_2c_second, DFH_LMAX
   use trc_error, only: error_t
   use trc_integrals, only: trc_df_2c, trc_df_3c
   implicit none
   private
   public :: collect_df_hess_integrals

   real(dp), parameter :: STEP = 0.005_dp
   real(dp), parameter :: TOL = 1.0e-8_dp
   !! Relative to the largest element; the differences' own truncation is what is left.
   integer, parameter :: NATM = 3
   integer, parameter :: Z(NATM) = [8, 1, 1]
   real(dp), parameter :: R0(3, NATM) = reshape([0.08_dp, -0.06_dp, 0.22_dp, 0.59_dp, 1.34_dp, -0.77_dp, &
                                                 -0.79_dp, -1.19_dp, -0.91_dp], [3, NATM])
   !! Bohr, tilted off every axis.

contains

   subroutine collect_df_hess_integrals(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("(mu nu|P), d with g", test_d), &
                  new_unittest("(mu nu|P), f with g", test_f), &
                  new_unittest("(P|Q), up to g", test_metric) &
                  ]
   end subroutine collect_df_hess_integrals

   subroutine test_d(error)
      type(error_type), allocatable, intent(out) :: error
      call three_centre(error, "cc-pvdz")
   end subroutine test_d

   subroutine test_f(error)
      type(error_type), allocatable, intent(out) :: error
      if (DFH_LMAX < 3) then
         call skip_test(error, "this build has no f kernels")
         return
      end if
      call three_centre(error, "cc-pvtz")
   end subroutine test_f

   subroutine three_centre(error, basis)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: basis
      real(dp) :: g(3, NATM), h(3*NATM, 3*NATM), fd1(3*NATM), fd2(3*NATM, 3*NATM)
      real(dp) :: e, r(3, NATM), gd(3, NATM), ed
      integer :: k, m
      real(dp), parameter :: WEIGHT(-2:2) = [1.0_dp, -8.0_dp, 0.0_dp, 8.0_dp, -1.0_dp]/(12.0_dp*STEP)
      call contracted_3c(basis, R0, e, g, h)
      fd1 = 0.0_dp
      fd2 = 0.0_dp
      do k = 1, 3*NATM
         do m = -2, 2
            if (m == 0) cycle
            r = R0
            r(mod(k - 1, 3) + 1, (k + 2)/3) = r(mod(k - 1, 3) + 1, (k + 2)/3) + m*STEP
            call contracted_3c(basis, r, ed, gd)
            fd1(k) = fd1(k) + WEIGHT(m)*ed
            fd2(:, k) = fd2(:, k) + WEIGHT(m)*reshape(gd, [3*NATM])
         end do
      end do
      call compare(error, reshape(g, [3*NATM]), fd1, h, fd2)
   end subroutine three_centre

   subroutine test_metric(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: g(3, NATM), h(3*NATM, 3*NATM), fd1(3*NATM), fd2(3*NATM, 3*NATM)
      real(dp) :: e, r(3, NATM), gd(3, NATM), ed
      integer :: k, m
      real(dp), parameter :: WEIGHT(-2:2) = [1.0_dp, -8.0_dp, 0.0_dp, 8.0_dp, -1.0_dp]/(12.0_dp*STEP)
      call contracted_2c(R0, e, g, h)
      fd1 = 0.0_dp
      fd2 = 0.0_dp
      do k = 1, 3*NATM
         do m = -2, 2
            if (m == 0) cycle
            r = R0
            r(mod(k - 1, 3) + 1, (k + 2)/3) = r(mod(k - 1, 3) + 1, (k + 2)/3) + m*STEP
            call contracted_2c(r, ed, gd)
            fd1(k) = fd1(k) + WEIGHT(m)*ed
            fd2(:, k) = fd2(:, k) + WEIGHT(m)*reshape(gd, [3*NATM])
         end do
      end do
      call compare(error, reshape(g, [3*NATM]), fd1, h, fd2)
   end subroutine test_metric

   subroutine compare(error, g, fd1, h, fd2)
      type(error_type), allocatable, intent(out) :: error
      real(dp), intent(in) :: g(:), fd1(:), h(:, :), fd2(:, :)
      real(dp) :: w1, w2
      w1 = maxval(abs(g - fd1))/maxval(abs(fd1))
      w2 = maxval(abs(h - fd2))/maxval(abs(fd2))
      print '(a,es9.2,a,es9.2)', "  against differences: first derivatives ", w1, ", second ", w2
      call check(error, all(abs(g - fd1) < TOL*maxval(abs(fd1))), "first derivatives, "//to_string(w1, "es9.2"))
      if (allocated(error)) return
      call check(error, all(abs(h - fd2) < TOL*maxval(abs(fd2))), "second derivatives, "//to_string(w2, "es9.2"))
   end subroutine compare

   subroutine load(name, r, b)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: r(3, NATM)
      type(trc_basis_t), intent(out) :: b
      type(error_t) :: err
      integer :: dev
      dev = trc_bind_device(0)
      call trc_basis_from_json("basis_sets/"//name//".json", NATM, Z, r, b, err, force_cart=.true.)
      if (err%has_error()) error stop "check_df_hess_integrals: the basis did not load"
      call b%to_device()
   end subroutine load

   pure real(dp) function density(i, j, p) result(y)
      !! A fixed density without symmetry in the functions' order beyond i <-> j.
      integer, intent(in) :: i, j, p
      y = cos(0.7_dp*(i + j) + 0.3_dp*i*j) + 0.5_dp*sin(1.1_dp*p + 0.2_dp*(i + j))
   end function density

   subroutine atoms_of(b, at)
      type(trc_basis_t), intent(in) :: b
      integer, intent(out) :: at(:)
      integer :: s
      do s = 1, b%nshell
         at(b%sh_ao(s):b%sh_ao(s) + ncart(b%sh_l(s)) - 1) = b%sh_at(s)
      end do
   end subroutine atoms_of

   subroutine contracted_3c(basis, r, e, g, h)
      !! sum y(mu, nu, P) (mu nu|P), its gradient, and its second derivatives when `h` is there.
      character(len=*), intent(in) :: basis
      real(dp), intent(in) :: r(3, NATM)
      real(dp), intent(out) :: e, g(3, NATM)
      real(dp), intent(out), optional :: h(3*NATM, 3*NATM)
      type(trc_basis_t) :: b, aux
      type(trc_pairlist_t) :: pl
      real(dp), allocatable :: y(:, :, :), t(:, :, :), da(:, :, :, :), half(:, :)
      integer, allocatable :: at(:), atp(:)
      integer :: i, j, p, x, n, np
      real(dp) :: v
      call load(basis, r, b)
      call load("cc-pvtz-rifit", r, aux)
      call pl%build(b, 1.0e-20_dp)
      call pl%to_device()
      n = b%nao
      np = aux%nao
      allocate (y(n, n, np), t(n, n, np), da(n, n, np, 3), half(3*NATM, 3*NATM), at(n), atp(np))
      call atoms_of(b, at)
      call atoms_of(aux, atp)
      do p = 1, np
         do j = 1, n
            do i = 1, n
               y(i, j, p) = density(i, j, p)
            end do
         end do
      end do
      half = 0.0_dp
      !$acc enter data copyin(y, half) create(t, da)
      call trc_df_3c(b, pl, aux, t)
      call df_hess_integrals_3c_first(b, pl, aux, da)
      if (present(h)) call df_hess_integrals_3c_second(b, pl, aux, y, half)
      !$acc exit data delete(y) copyout(t, da, half)
      e = sum(y*t)
      g = 0.0_dp
      do x = 1, 3
         do p = 1, np
            do j = 1, n
               do i = 1, n
                  v = 2.0_dp*y(i, j, p)*da(i, j, p, x)
                  g(x, at(i)) = g(x, at(i)) + v
                  g(x, atp(p)) = g(x, atp(p)) - v
               end do
            end do
         end do
      end do
      if (present(h)) h = half + transpose(half)
      call pl%release()
      call aux%release()
      call b%release()
   end subroutine contracted_3c

   subroutine contracted_2c(r, e, g, h)
      !! sum y(P, Q) (P|Q), its gradient, and its second derivatives when `h` is there.
      real(dp), intent(in) :: r(3, NATM)
      real(dp), intent(out) :: e, g(3, NATM)
      real(dp), intent(out), optional :: h(3*NATM, 3*NATM)
      type(trc_basis_t) :: aux
      real(dp), allocatable :: y(:, :, :), t(:, :), da(:, :, :, :), half(:, :)
      integer, allocatable :: at(:)
      integer :: p, q, x, np
      call load("cc-pvtz-rifit", r, aux)
      np = aux%nao
      allocate (y(np, 1, np), t(np, np), da(np, 1, np, 3), half(3*NATM, 3*NATM), at(np))
      call atoms_of(aux, at)
      do q = 1, np
         do p = 1, np
            y(p, 1, q) = density(p, q, 1)
         end do
      end do
      half = 0.0_dp
      !$acc enter data copyin(y, half) create(t, da)
      call trc_df_2c(aux, t)
      call df_hess_integrals_2c_first(aux, da)
      if (present(h)) call df_hess_integrals_2c_second(aux, y, half)
      !$acc exit data delete(y) copyout(t, da, half)
      e = sum(y(:, 1, :)*t)
      g = 0.0_dp
      do x = 1, 3
         do q = 1, np
            do p = 1, np
               g(x, at(p)) = g(x, at(p)) + 2.0_dp*y(p, 1, q)*da(p, 1, q, x)
            end do
         end do
      end do
      if (present(h)) h = half + transpose(half)
      call aux%release()
   end subroutine contracted_2c

end module check_df_hess_integrals_suite

program check_df_hess_integrals
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_df_hess_integrals_suite, only: collect_df_hess_integrals
   implicit none
   integer :: stat
   stat = 0
   ! Serial: every case has the one device to itself.
   call run_testsuite(collect_df_hess_integrals, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_df_hess_integrals
