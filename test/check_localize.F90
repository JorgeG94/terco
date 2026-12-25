module check_localize_suite
   !!
   !! The parts of the Foster-Boys localisation and of the distributed polarizabilities that need no molecule:
   !!  1. the Jacobi rotation recovers orbitals whose localised form is known: dipole matrices that are diagonal in one
   !!     common basis have their maximum exactly there;
   !!  2. on matrices without a common basis the result is orthogonal, stationary and a maximum for every pair;
   !!  3. a pair the functional does not depend on ends the sweeps instead of rotating by round-off for ever;
   !!  4. the sweep limit and a NaN are reported, never returned as converged;
   !!  5. the order survives noise in quantities that are equal by symmetry, and the core table;
   !!  6. the shift to a centroid: for a symmetric response metalquicha's convention equals moving the operators;
   !!  7. the memory formula, and the refusal of input that does not belong together.
   !!
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_imagfreq, only: trc_imagfreq_result_t
   use trc_linalg, only: trc_linalg_t
   use trc_lmo_response, only: trc_lmo_response_run, trc_lmo_response_options_t, trc_lmo_response_t, &
                               trc_lmo_response_memory_bytes, lmo_response_shift
   use trc_localize, only: trc_localize_options_t, trc_lmo_t, localize_boys_rotate, localize_core_orbitals, localize_order
   implicit none
   private
   public :: collect_localize, la

   type(trc_linalg_t), save :: la
   integer, parameter :: N = 7

contains

   subroutine collect_localize(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("a known localised basis is recovered", test_known), &
                  new_unittest("stationary, a maximum and orthogonal", test_general), &
                  new_unittest("a flat pair ends", test_flat), &
                  new_unittest("a slow pair is turned to its end", test_slow), &
                  new_unittest("the sweep limit and a NaN are not convergence", test_failures), &
                  new_unittest("order and core table", test_order), &
                  new_unittest("shift to a centroid vs moved operators", test_shift), &
                  new_unittest("exact shift vs moved drives and responses", test_exact_shift), &
                  new_unittest("memory formula and refusals", test_refusals) &
                  ]
   end subroutine collect_localize

   pure real(dp) function pseudo(i, j, k)
      !! A fixed, structureless number in (-1, 1)
      integer, intent(in) :: i, j, k
      pseudo = sin(12.9898_dp*i + 78.233_dp*j + 37.719_dp*k + 0.5_dp*i*j)
   end function pseudo

   subroutine orthogonal(v)
      !! A fixed orthogonal matrix with no small elements by design (Gram-Schmidt on `pseudo`)
      real(dp), intent(out) :: v(:, :)
      integer :: i, j, pass
      do j = 1, size(v, 2)
         do i = 1, size(v, 1)
            v(i, j) = pseudo(i, j, 1)
         end do
         do pass = 1, 2
            do i = 1, j - 1
               v(:, j) = v(:, j) - dot_product(v(:, i), v(:, j))*v(:, i)
            end do
         end do
         v(:, j) = v(:, j)/norm2(v(:, j))
      end do
   end subroutine orthogonal

   subroutine test_known(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: v(N, N), points(3, N), dipole(N, N, 3), u(N, N), overlap(N, N), moved, off
      integer :: i, j, k, sweeps
      logical :: converged
      call orthogonal(v)
      do i = 1, N
         do k = 1, 3
            points(k, i) = 3.0_dp*pseudo(i, k, 5)
         end do
      end do
      do k = 1, 3
         do j = 1, N
            do i = 1, N
               dipole(i, j, k) = sum(v(i, :)*points(k, :)*v(j, :))
            end do
         end do
      end do
      call localize_boys_rotate(N, trc_localize_options_t(), dipole, u, sweeps, converged)
      call check(error, converged, "converged in "//to_string(sweeps)//" sweeps")
      if (allocated(error)) return
      ! Each new orbital is one of the known ones, up to order and sign, and sits at its point.
      overlap = abs(matmul(transpose(v), u))
      call check(error, maxval(abs(maxval(overlap, dim=1) - 1.0_dp)) < 1.0e-12_dp .and. &
                 maxval(abs(sum(overlap, dim=1) - 1.0_dp)) < 1.0e-6_dp, "the rotation is the known one")
      if (allocated(error)) return
      moved = 0.0_dp
      off = 0.0_dp
      do j = 1, N
         i = maxloc(overlap(:, j), dim=1)
         do k = 1, 3
            moved = max(moved, abs(dipole(j, j, k) - points(k, i)))
            off = max(off, maxval(abs(dipole(:, j, k)), mask=[(i /= j, i=1, N)]))
         end do
      end do
      call check(error, moved < 1.0e-12_dp .and. off < 1.0e-9_dp, "centroids at the points: "// &
                 to_string(moved, "es10.2")//", left off the diagonal "//to_string(off, "es10.2"))
   end subroutine test_known

   subroutine random_dipole(dipole)
      real(dp), intent(out) :: dipole(N, N, 3)
      integer :: i, j, k
      do k = 1, 3
         do j = 1, N
            do i = 1, j
               dipole(i, j, k) = pseudo(i, j, 10 + k)
               dipole(j, i, k) = dipole(i, j, k)
            end do
            dipole(j, j, k) = 2.0_dp*dipole(j, j, k)
         end do
      end do
   end subroutine random_dipole

   subroutine test_general(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: start(N, N, 3), dipole(N, N, 3), u(N, N), unit(N, N), d(3), o(3), gradient, curvature, back
      integer :: i, j, k, sweeps
      logical :: converged
      call random_dipole(start)
      dipole = start
      call localize_boys_rotate(N, trc_localize_options_t(), dipole, u, sweeps, converged)
      call check(error, converged, "converged")
      if (allocated(error)) return
      unit = matmul(transpose(u), u)
      do i = 1, N
         unit(i, i) = unit(i, i) - 1.0_dp
      end do
      back = 0.0_dp
      do k = 1, 3
         back = max(back, maxval(abs(matmul(transpose(u), matmul(start(:, :, k), u)) - dipole(:, :, k))))
      end do
      call check(error, maxval(abs(unit)) < 1.0e-13_dp .and. back < 1.0e-12_dp, "orthogonal, dipole = U^T dipole U: "// &
                 to_string(maxval(abs(unit)), "es10.2")//to_string(back, "es10.2"))
      if (allocated(error)) return
      ! d/dg and d2/dg2 of |r_ii|^2 + |r_jj|^2 at g = 0 for the rotation of a pair by g
      gradient = 0.0_dp
      curvature = -huge(1.0_dp)
      do i = 1, N - 1
         do j = i + 1, N
            d = dipole(i, i, :) - dipole(j, j, :)
            o = dipole(i, j, :)
            gradient = max(gradient, abs(4.0_dp*dot_product(d, o)))
            curvature = max(curvature, 16.0_dp*sum(o**2) - 4.0_dp*sum(d**2))
         end do
      end do
      call check(error, gradient < 1.0e-8_dp .and. curvature < 0.0_dp, "gradient "//to_string(gradient, "es10.2")// &
                 ", largest curvature "//to_string(curvature, "es10.2"))
   end subroutine test_general

   subroutine test_flat(error)
      !! Two equivalent orbitals around an axis: |r_ii - r_jj|/2 = |r_ij| at right angles, P and Q are zero but for
      !! round-off, and every angle gives the same functional. In several frames, for one may cancel exactly.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N_FRAME = 40
      real(dp) :: dipole(2, 2, 3), u(2, 2), frame(3, 3), seed(3, 3)
      integer :: sweeps, k, m, most
      logical :: converged, all_converged
      most = 0
      all_converged = .true.
      do k = 1, N_FRAME
         do m = 1, 3
            seed(:, m) = [pseudo(k, m, 1), pseudo(k, m, 2), pseudo(k, m, 3)]
         end do
         frame(:, 1) = seed(:, 1)/norm2(seed(:, 1))
         frame(:, 2) = seed(:, 2)
         do m = 1, 2
            ! Twice, for seeds that are nearly parallel
            frame(:, 2) = frame(:, 2) - dot_product(frame(:, 1), frame(:, 2))*frame(:, 1)
            frame(:, 2) = frame(:, 2)/norm2(frame(:, 2))
         end do
         dipole(1, 1, :) = seed(:, 3) + 0.7_dp*frame(:, 1)
         dipole(2, 2, :) = seed(:, 3) - 0.7_dp*frame(:, 1)
         dipole(1, 2, :) = 0.7_dp*frame(:, 2)
         dipole(2, 1, :) = dipole(1, 2, :)
         call localize_boys_rotate(2, trc_localize_options_t(max_sweeps=50), dipole, u, sweeps, converged)
         most = max(most, sweeps)
         all_converged = all_converged .and. converged
      end do
      call check(error, all_converged .and. most == 1, "nothing to rotate, yet up to "//to_string(most)//" sweeps")
   end subroutine test_flat

   subroutine test_slow(error)
      !! Two lone pairs around an axis that only their coupling to a third orbital holds: each sweep turns them by a
      !! fraction of what is left, so that the last angle says little about the distance from the maximum. Sweeps with a
      !! hundredth of the default tolerance must not move a centroid any more.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: HALF = 0.5_dp, COUPLING = 0.3_dp, START = 0.3_dp
      real(dp) :: dipole(3, 3, 3), before(3, 3), u(3, 3), turn(3, 3), moved
      type(trc_localize_options_t) :: opts
      integer :: i, k, sweeps
      logical :: converged
      dipole = 0.0_dp
      dipole(1, 1, 1) = HALF
      dipole(2, 2, 1) = -HALF
      dipole(1, 2, 2) = HALF
      dipole(1, 1, 3) = 1.0_dp
      dipole(2, 2, 3) = 1.0_dp
      dipole(3, 3, 3) = -1.0_dp
      dipole(1, 3, 1) = COUPLING
      dipole(2, 3, 2) = 0.7_dp*COUPLING
      dipole(1, 3, 3) = 0.5_dp*COUPLING
      turn = 0.0_dp
      turn(1, 1:2) = [cos(START), -sin(START)]
      turn(2, 1:2) = [sin(START), cos(START)]
      turn(3, 3) = 1.0_dp
      do k = 1, 3
         dipole(2, 1, k) = dipole(1, 2, k)
         dipole(3, 1:2, k) = dipole(1:2, 3, k)
         dipole(:, :, k) = matmul(transpose(turn), matmul(dipole(:, :, k), turn))
      end do
      call localize_boys_rotate(3, opts, dipole, u, sweeps, converged)
      call check(error, converged, "converged")
      if (allocated(error)) return
      do i = 1, 3
         before(:, i) = dipole(i, i, :)
      end do
      opts%angle_tol = 0.01_dp*opts%angle_tol
      call localize_boys_rotate(3, opts, dipole, u, sweeps, converged)
      moved = 0.0_dp
      do i = 1, 3
         moved = max(moved, maxval(abs(dipole(i, i, :) - before(:, i))))
      end do
      call check(error, converged .and. moved < 1.0e-11_dp, "a centroid still moves by "//to_string(moved, "es10.2"))
   end subroutine test_slow

   subroutine test_failures(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: dipole(N, N, 3), u(N, N)
      integer :: sweeps
      logical :: converged
      call random_dipole(dipole)
      call localize_boys_rotate(N, trc_localize_options_t(max_sweeps=1), dipole, u, sweeps, converged)
      call check(error, .not. converged .and. sweeps == 1, "one sweep is not enough and says so")
      if (allocated(error)) return
      call random_dipole(dipole)
      dipole(2, 3, 1) = ieee_value(1.0_dp, ieee_quiet_nan)
      dipole(3, 2, 1) = dipole(2, 3, 1)
      call localize_boys_rotate(N, trc_localize_options_t(), dipole, u, sweeps, converged)
      call check(error,.not. converged, "a NaN is not converged")
   end subroutine test_failures

   subroutine test_order(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: energy(5), centroid(3, 5), noise(5)
      integer :: order(5), k
      energy = [-0.5_dp, -0.9_dp, -0.5_dp, -0.5_dp, -0.9_dp]
      centroid = reshape([0.3_dp, 1.0_dp, 2.0_dp, 0.7_dp, 0.0_dp, 0.0_dp, 0.3_dp, -1.0_dp, 5.0_dp, &
                          0.3_dp, 1.0_dp, -2.0_dp, -0.7_dp, 0.0_dp, 0.0_dp], [3, 5])
      do k = -1, 1
         noise = 1.0e-9_dp*k*[1.0_dp, -1.0_dp, -1.0_dp, 1.0_dp, 1.0_dp]
         call localize_order(energy + noise, centroid + spread(noise, 1, 3), order)
         call check(error, all(order == [5, 2, 3, 4, 1]), "order with noise "//to_string(k))
         if (allocated(error)) return
      end do
      call check(error, all(localize_core_orbitals([0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 10.0_dp, 11.0_dp, 18.0_dp, 19.0_dp, &
                                                    36.0_dp, 37.0_dp, 54.0_dp]) == [0, 0, 0, 1, 1, 5, 5, 9, 9, 18, 18]), &
                 "core orbitals by period")
   end subroutine test_order

   subroutine test_shift(error)
      !! A model response whose amplitudes are the drives, share(k, m) = -2 sum_a h^k_a h^m_a, is symmetric. About a
      !! point r the quadrupole drives are Q + M mu; building the share from those must give what the shift gives.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NV = 11, FIRST(5) = [1, 2, 1, 1, 2], SECOND(5) = [1, 2, 2, 3, 3]
      real(dp), parameter :: R(3) = [0.7_dp, -1.3_dp, 0.4_dp], ZERO(3) = 0.0_dp
      real(dp) :: h(NV, 8), moved(NV, 8), dq(3, 3, 3), qq(3, 3, 3, 3), dq_ref(3, 3, 3), qq_ref(3, 3, 3, 3)
      integer :: a, k
      do k = 1, 8
         do a = 1, NV
            h(a, k) = pseudo(a, k, 3)
         end do
      end do
      moved = h
      do k = 1, 5
         moved(:, 3 + k) = h(:, 3 + k) - 1.5_dp*(R(FIRST(k))*h(:, SECOND(k)) + R(SECOND(k))*h(:, FIRST(k)))
         if (FIRST(k) == SECOND(k)) moved(:, 3 + k) = moved(:, 3 + k) + matmul(h(:, 1:3), R)
      end do
      call lmo_response_shift(R, -2.0_dp*matmul(transpose(h), h), dq, qq, .false.)
      call lmo_response_shift(ZERO, -2.0_dp*matmul(transpose(moved), moved), dq_ref, qq_ref, .false.)
      call check(error, maxval(abs(dq - dq_ref)) < 1.0e-12_dp*maxval(abs(dq_ref)), "dipole-quadrupole "// &
                 to_string(maxval(abs(dq - dq_ref)), "es10.2"))
      if (allocated(error)) return
      call check(error, maxval(abs(qq - qq_ref)) < 1.0e-12_dp*maxval(abs(qq_ref)), "quadrupole-quadrupole "// &
                 to_string(maxval(abs(qq - qq_ref)), "es10.2"))
      if (allocated(error)) return
      ! The factor and the traces, on the numbers themselves
      call check(error, abs(qq_ref(1, 2, 2, 3) + 2.0_dp/3.0_dp*sum(moved(:, 6)*moved(:, 8))) < 1.0e-12_dp .and. &
                 maxval(abs(dq(:, 1, 1) + dq(:, 2, 2) + dq(:, 3, 3))) < 1.0e-12_dp, "factor 1/3 and zero trace")
   end subroutine test_shift

   subroutine test_exact_shift(error)
      !! An orbital's share is not symmetric: its response is not its drive. The exact shift must still be that of drives
      !! and responses about the new point, which the files' convention misses.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: R(3) = [0.7_dp, -1.3_dp, 0.4_dp], ZERO(3) = 0.0_dp
      real(dp) :: h(11, 8), s(11, 8), dq(3, 3, 3), qq(3, 3, 3, 3), dq_ref(3, 3, 3), qq_ref(3, 3, 3, 3)
      integer :: a, k
      do k = 1, 8
         do a = 1, 11
            h(a, k) = pseudo(a, k, 3)
            s(a, k) = pseudo(a, k, 5)
         end do
      end do
      call lmo_response_shift(ZERO, -2.0_dp*matmul(transpose(about(h)), about(s)), dq_ref, qq_ref, .true.)
      call lmo_response_shift(R, -2.0_dp*matmul(transpose(h), s), dq, qq, .true.)
      call check(error, maxval(abs(dq - dq_ref)) < 1.0e-12_dp*maxval(abs(dq_ref)) .and. &
                 maxval(abs(qq - qq_ref)) < 1.0e-12_dp*maxval(abs(qq_ref)), "exact shift "// &
                 to_string(maxval(abs(dq - dq_ref)), "es10.2")//to_string(maxval(abs(qq - qq_ref)), "es10.2"))
      if (allocated(error)) return
      call lmo_response_shift(R, -2.0_dp*matmul(transpose(h), s), dq, qq, .false.)
      call check(error, maxval(abs(qq - qq_ref)) > 1.0e-3_dp*maxval(abs(qq_ref)), "the files' convention is another one")
   contains
      pure function about(x) result(y)
         !! The drives x about R
         real(dp), intent(in) :: x(11, 8)
         real(dp) :: y(11, 8)
         integer, parameter :: FIRST(5) = [1, 2, 1, 1, 2], SECOND(5) = [1, 2, 2, 3, 3]
         integer :: m
         y = x
         do m = 1, 5
            y(:, 3 + m) = x(:, 3 + m) - 1.5_dp*(R(FIRST(m))*x(:, SECOND(m)) + R(SECOND(m))*x(:, FIRST(m)))
            if (FIRST(m) == SECOND(m)) y(:, 3 + m) = y(:, 3 + m) + matmul(x(:, 1:3), R)
         end do
      end function about
   end subroutine test_exact_shift

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_result_t) :: response
      type(trc_lmo_t) :: lmo
      type(trc_lmo_response_t) :: res
      integer(int64) :: bytes
      bytes = trc_lmo_response_memory_bytes(475, 1650, 350, 8, 13)
      call check(error, bytes == 8_int64*((475_int64*1650 + 1650*350)*8*14 + 475*350 + 64*350*13), "memory formula")
      if (allocated(error)) return
      call trc_lmo_response_run(la, lmo, response, trc_lmo_response_options_t(), res)
      call check(error, index(res%err%get_message(), "not localised") > 0, "no orbitals: "//res%err%get_message())
      if (allocated(error)) return
      lmo%converged = .true.
      lmo%nocc = 5
      allocate (lmo%u(5, 4))
      call trc_lmo_response_run(la, lmo, response, trc_lmo_response_options_t(), res)
      call check(error, index(res%err%get_message(), "no converged response") > 0, "no response: "//res%err%get_message())
      if (allocated(error)) return
      response%converged = .true.
      response%nocc = 6
      allocate (response%h(6, 2, 3), response%s(6, 2, 3, 1))
      call trc_lmo_response_run(la, lmo, response, trc_lmo_response_options_t(), res)
      call check(error, index(res%err%get_message(), "occupied orbitals") > 0, "another SCF: "//res%err%get_message())
   end subroutine test_refusals

end module check_localize_suite

program check_localize
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_localize_suite, only: collect_localize, la
   implicit none
   integer :: stat, dev

   dev = trc_bind_device(0)
   call la%init(20)
   stat = 0
   call run_testsuite(collect_localize, error_unit, stat, parallel=.false.)
   call la%release()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_localize
