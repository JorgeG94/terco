module check_imagfreq_dense_suite
   !!
   !! The parts of the imaginary-frequency response that need no molecule (trc_imagfreq_dense, and the
   !! nodes and the memory rule of trc_imagfreq):
   !!  1. the default nodes and weights: Gauss-Legendre is exact for polynomials in t = (v - v0)/(v + v0) up to
   !!     degree 23, and the integral every dispersion coefficient is built on, int a/(a^2 + v^2) dv = pi/2;
   !!  2. the solver on a pair of positive definite matrices against an LU solution of the coupled system
   !!     (A+B) S + v D = g, v S - (A-B) D = 0, on the device route and the host route;
   !!  3. failures that must be reported, never returned as numbers: A-B indefinite, A+B indefinite (static and at
   !!     a frequency list whose shifts would hide it), a NaN in either matrix;
   !!  4. A+B and A-B assembled from integral blocks against loops over the four orbital indices;
   !!  5. the memory formula and the largest problem under a limit.
   !!
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_lapack_interfaces, only: pic_getrf, pic_getrs
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_constants, only: PI
   use trc_error, only: error_t
   use trc_casimir, only: casimir_nodes
   use trc_imagfreq, only: trc_imagfreq_memory_bytes, trc_imagfreq_max_pairs
   use trc_imagfreq_dense, only: imagfreq_dense_t
   use trc_linalg, only: trc_linalg_t
   implicit none
   private
   public :: collect_imagfreq_dense, la

   type(trc_linalg_t), save :: la

   integer, parameter :: NO = 3, NV = 5, N = NO*NV, NRHS = 4, NF = 4
   real(dp), parameter :: FREQ(0:NF) = [0.0_dp, 0.003_dp, 0.3_dp, 2.0_dp, 32.0_dp]

contains

   subroutine collect_imagfreq_dense(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("nodes integrate polynomials and the Casimir-Polder kernel", test_nodes), &
                  new_unittest("device route vs LU of the coupled system", test_device), &
                  new_unittest("host route vs LU of the coupled system", test_host), &
                  new_unittest("indefinite and non-finite matrices are errors", test_failures), &
                  new_unittest("assembly vs loops over orbitals", test_assembly), &
                  new_unittest("memory formula and limit", test_memory) &
                  ]
   end subroutine collect_imagfreq_dense

   subroutine test_nodes(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: v(12), w(12), t(12), wt(12), exact
      integer :: k
      call casimir_nodes(12, v, w)
      call check(error, all(v(2:12) > v(1:11)) .and. v(1) > 0.0_dp, "nodes ascend from above zero")
      if (allocated(error)) return
      t = (v - 0.3_dp)/(v + 0.3_dp)
      wt = w*(1.0_dp - t)**2/0.6_dp
      do k = 0, 23
         exact = 0.0_dp
         if (mod(k, 2) == 0) exact = 2.0_dp/(k + 1)
         call check(error, abs(sum(wt*t**k) - exact) < 1.0e-13_dp, "degree "//to_string(k)//": "// &
                    to_string(sum(wt*t**k) - exact, "es10.2"))
         if (allocated(error)) return
      end do
      ! The integrand's poles at t = +-i leave (1 + sqrt 2)^-24 = 6.5e-10.
      call check(error, abs(sum(w*0.3_dp/(0.09_dp + v**2)) - 0.5_dp*PI) < 2.0e-9_dp, "int a/(a^2+v^2) dv = pi/2")
   end subroutine test_nodes

   subroutine model_matrices(aplus, aminus, h)
      !! Two positive definite matrices that do not commute, and right-hand sides, from fixed formulas.
      real(dp), intent(out) :: aplus(N, N), aminus(N, N), h(N, NRHS)
      integer :: i, j
      do j = 1, N
         do i = 1, N
            aplus(i, j) = 0.3_dp*cos(real(i*j, dp)) + 0.1_dp*sin(real(i + j, dp))
            aminus(i, j) = 0.2_dp*cos(real(i + j, dp)) - 0.1_dp*sin(real(i*j, dp))
         end do
         aplus(j, j) = aplus(j, j) + 4.0_dp + 0.5_dp*j
         aminus(j, j) = aminus(j, j) + 3.0_dp + 0.2_dp*mod(j, 4)
      end do
      do j = 1, NRHS
         do i = 1, N
            h(i, j) = sin(0.7_dp*i*j) + 0.2_dp
         end do
      end do
   end subroutine model_matrices

   subroutine run_dense(on_host, aplus, aminus, h, s, resid, err)
      logical, intent(in) :: on_host
      real(dp), intent(in) :: aplus(N, N), aminus(N, N), h(N, NRHS)
      real(dp), intent(out) :: s(N, NRHS, 0:NF), resid
      type(error_t), intent(out) :: err
      type(imagfreq_dense_t) :: dense
      call dense%setup(NO, NV, on_host)
      dense%aplus = aplus
      dense%aminus = aminus
      !$acc update device(dense%aplus, dense%aminus)
      call dense%solve(la, NRHS, NF, h, FREQ, s, err)
      resid = dense%residual
      call dense%release()
   end subroutine run_dense

   subroutine compare_coupled(error, on_host)
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: on_host
      real(dp) :: aplus(N, N), aminus(N, N), h(N, NRHS), s(N, NRHS, 0:NF), resid, diff
      real(dp) :: m(2*N, 2*N), x(2*N, NRHS)
      integer :: ipiv(2*N), f, i
      type(error_t) :: err

      call model_matrices(aplus, aminus, h)
      call run_dense(on_host, aplus, aminus, h, s, resid, err)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, resid < 1.0e-13_dp, "reported residual "//to_string(resid, "es10.2"))
      if (allocated(error)) return
      do f = 0, NF
         m = 0.0_dp
         m(1:N, 1:N) = aplus
         m(N + 1:2*N, N + 1:2*N) = -aminus
         do i = 1, N
            m(i, N + i) = FREQ(f)
            m(N + i, i) = FREQ(f)
         end do
         x = 0.0_dp
         x(1:N, :) = -2.0_dp*h
         call pic_getrf(m, ipiv)
         call pic_getrs(m, ipiv, x)
         diff = maxval(abs(s(:, :, f) - x(1:N, :)))/maxval(abs(x(1:N, :)))
         call check(error, diff < 1.0e-12_dp, "v = "//to_string(FREQ(f), "f8.3")//": relative difference "// &
                    to_string(diff, "es10.2"))
         if (allocated(error)) return
      end do
   end subroutine compare_coupled

   subroutine test_device(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_coupled(error, .false.)
   end subroutine test_device

   subroutine test_host(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_coupled(error, .true.)
   end subroutine test_host

   subroutine test_failures(error)
      !! Each case on both routes; the message must name the matrix at fault.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: aplus(N, N), aminus(N, N), h(N, NRHS), s(N, NRHS, 0:NF), resid
      type(error_t) :: err
      logical :: on_host
      integer :: route
      do route = 1, 2
         on_host = route == 2
         call model_matrices(aplus, aminus, h)
         aminus(4, 4) = -0.1_dp
         call run_dense(on_host, aplus, aminus, h, s, resid, err)
         call check(error, index(err%get_message(), "A-B is not positive definite") > 0, &
                    "indefinite A-B: '"//err%get_message()//"'")
         if (allocated(error)) return

         ! Small enough that the shift of the larger frequencies makes the matrix positive definite.
         call model_matrices(aplus, aminus, h)
         aplus(7, 7) = -0.05_dp
         call run_dense(on_host, aplus, aminus, h, s, resid, err)
         call check(error, index(err%get_message(), "A+B is not positive definite") > 0, &
                    "indefinite A+B: '"//err%get_message()//"'")
         if (allocated(error)) return

         call model_matrices(aplus, aminus, h)
         aplus(9, 2) = ieee_value(1.0_dp, ieee_quiet_nan)
         aplus(2, 9) = aplus(9, 2)
         call run_dense(on_host, aplus, aminus, h, s, resid, err)
         call check(error, err%has_error(), "a NaN in A+B was not reported")
         if (allocated(error)) return

         call model_matrices(aplus, aminus, h)
         aminus(9, 2) = ieee_value(1.0_dp, ieee_quiet_nan)
         aminus(2, 9) = aminus(9, 2)
         call run_dense(on_host, aplus, aminus, h, s, resid, err)
         call check(error, err%has_error(), "a NaN in A-B was not reported")
         if (allocated(error)) return

         call model_matrices(aplus, aminus, h)
         h(3, 2) = ieee_value(1.0_dp, ieee_quiet_nan)
         call run_dense(on_host, aplus, aminus, h, s, resid, err)
         call check(error, err%has_error(), "a NaN in a drive was not reported")
         if (allocated(error)) return
      end do
   end subroutine test_failures

   subroutine test_assembly(error)
      type(error_type), allocatable, intent(out) :: error
      type(imagfreq_dense_t) :: dense
      real(dp) :: coul(N, N), exch(NV, NO, NO, NV), de(NO, NV), ap, am, worst
      integer :: i, a, j, b, p, q
      do q = 1, N
         do p = 1, N
            coul(p, q) = cos(real(p*q, dp)) + 0.01_dp*(p + q)
         end do
      end do
      do a = 1, NV
         do j = 1, NO
            do i = 1, NO
               do b = 1, NV
                  exch(b, i, j, a) = sin(real(a*b + 7*i*j, dp)) + 0.1_dp*(i + j)
               end do
            end do
         end do
         de(:, a) = [(0.5_dp*i + a, i=1, NO)]
      end do
      call dense%setup(NO, NV, .false.)
      dense%work1 = coul
      dense%work2 = reshape(exch, [N, N])
      !$acc update device(dense%work1, dense%work2)
      call dense%assemble(la, de)
      !$acc update self(dense%aplus, dense%aminus)
      worst = 0.0_dp
      do b = 1, NV
         do j = 1, NO
            do a = 1, NV
               do i = 1, NO
                  p = i + (a - 1)*NO
                  q = j + (b - 1)*NO
                  ap = 4.0_dp*coul(p, q) - exch(b, i, j, a) - coul(i + (b - 1)*NO, j + (a - 1)*NO)
                  am = -exch(b, i, j, a) + coul(i + (b - 1)*NO, j + (a - 1)*NO)
                  if (i == j .and. a == b) then
                     ap = ap + de(i, a)
                     am = am + de(i, a)
                  end if
                  worst = max(worst, abs(ap - dense%aplus(p, q)), abs(am - dense%aminus(p, q)))
               end do
            end do
         end do
      end do
      call dense%release()
      call check(error, worst < 1.0e-14_dp, "largest difference "//to_string(worst, "es10.2"))
   end subroutine test_assembly

   subroutine test_memory(error)
      type(error_type), allocatable, intent(out) :: error
      integer(int64) :: limit
      integer :: nov
      call check(error, trc_imagfreq_memory_bytes(10, 100, 8) == 32384000_int64, "8 (4 nov^2 + 6 nov 8), nov = 1000")
      if (allocated(error)) return
      limit = trc_imagfreq_memory_bytes(1, 29000, 8)
      nov = trc_imagfreq_max_pairs(limit, 8)
      call check(error, nov == 29000, "exactly the limit fits: "//to_string(nov))
      if (allocated(error)) return
      nov = trc_imagfreq_max_pairs(limit - 1, 8)
      call check(error, nov == 28999, "one byte less does not: "//to_string(nov))
      if (allocated(error)) return
      call check(error, trc_imagfreq_max_pairs(0_int64, 8) == 0, "no memory, no pairs")
   end subroutine test_memory

end module check_imagfreq_dense_suite

program check_imagfreq_dense
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_imagfreq_dense_suite, only: collect_imagfreq_dense, la
   implicit none
   integer :: stat, dev

   dev = trc_bind_device(0)
   call la%init(20)
   stat = 0
   call run_testsuite(collect_imagfreq_dense, error_unit, stat, parallel=.false.)
   call la%release()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_imagfreq_dense
