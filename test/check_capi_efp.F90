module check_capi_efp_suite
   !!
   !! The C ABI's EFP2 energy and gradient, called through the generated interface module (include/trc_c_interfaces.f90) as
   !! a trajectory does, on four waters and two ammonias in arbitrary orientations (test/efp/). The energy terms themselves
   !! are held to metalquicha's in check_efp_energy and the gradient terms to differences in check_efp_gradient.
   !!  1. trc_run_efp gives what trc_efp_energy_compute and trc_efp_gradient_compute give, with and without a gradient,
   !!     and with the settings of trc_set_efp;
   !!  2. at every geometry of a trajectory, in which the fragments shift and turn, the kept device arrays give what a
   !!     context of its own gives, and coming back to the first geometry gives its numbers again;
   !!  3. the gradient is the derivative of the energy the same call returns, every fragment shifted and turned;
   !!  4. state and refusals, each by status and message, and the context is usable after each. Run from test/.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_char, c_char, c_null_ptr
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_efp_energy, only: trc_efp_energy_t, trc_efp_energy_options_t, trc_efp_energy_compute
   use trc_efp_gradient, only: trc_efp_gradient_t, trc_efp_gradient_compute
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_read, only: trc_efp_read_file
   use trc_efp_system, only: efp_system_assign
   use trc_error, only: error_t
   use trc_test_basis, only: read_xyz
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_message, trc_efp_add_potential, trc_efp_set_fragments, &
                               trc_set_efp, trc_run_efp, trc_efp_energies, trc_efp_fragment_gradient, trc_efp_clear, TRC_OK, &
                               TRC_ERR_NULL, TRC_ERR_BADARG, TRC_ERR_STATE, TRC_ERR_NOCONV
   implicit none
   private
   public :: collect_capi_efp

   character(len=*), parameter :: WATER = "efp/water.efp", AMMONIA = "efp/ammonia.efp"
   real(dp), parameter :: SAME = 1.0e-13_dp
      !! Hartree, Hartree/Bohr and Hartree/radian. The host gives the same bits; a device adds in another order each time.

   type :: result_t
      real(c_double) :: energies(6) = 0.0_c_double
      real(c_double), allocatable :: shift(:, :), turn(:, :), origin(:, :)
   end type result_t

contains

   subroutine collect_capi_efp(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("trc_run_efp gives the library's energy and gradient", test_same_as_library), &
                  new_unittest("the steps of a trajectory do not depend on each other", test_trajectory), &
                  new_unittest("the gradient is the derivative of the energy", test_differences), &
                  new_unittest("state and refusals", test_refusals) &
                  ]
   end subroutine collect_capi_efp

   subroutine load(type_of, r, err, potentials)
      integer, allocatable, intent(out) :: type_of(:)
      real(dp), allocatable, intent(out) :: r(:, :)
      type(error_t), intent(inout) :: err
      type(trc_efp_potential_t), allocatable, intent(out) :: potentials(:)
      integer, allocatable :: z(:)
      integer :: natm
      allocate (potentials(2))
      call trc_efp_read_file(WATER, potentials(1), err)
      call trc_efp_read_file(AMMONIA, potentials(2), err)
      call read_xyz("efp/water_ammonia.xyz", natm, z, r)
      if (.not. err%has_error()) call efp_system_assign(potentials, z, r, type_of, err)
   end subroutine load

   function message_of(handle) result(text)
      type(c_ptr), intent(in) :: handle
      character(len=:), allocatable :: text
      character(kind=c_char) :: buffer(512)
      integer(c_int) :: rc
      integer :: i
      text = ""
      rc = trc_message(handle, buffer, int(size(buffer), c_int))
      do i = 1, size(buffer)
         if (buffer(i) == c_null_char) exit
         text = text//buffer(i)
      end do
   end function message_of

   subroutine open_context(handle, type_of, rc)
      type(c_ptr), intent(out) :: handle
      integer, intent(in) :: type_of(:)
      integer(c_int), intent(out) :: rc
      rc = trc_create(handle)
      if (rc == TRC_OK) rc = trc_efp_add_potential(handle, WATER//c_null_char)
      if (rc == TRC_OK) rc = trc_efp_add_potential(handle, AMMONIA//c_null_char)
      if (rc == TRC_OK) rc = trc_efp_set_fragments(handle, int(size(type_of), c_int), int(type_of, c_int))
   end subroutine open_context

   subroutine run(handle, n, r, got, rc)
      type(c_ptr), intent(in) :: handle
      integer, intent(in) :: n
      real(dp), intent(in) :: r(:, :)
      type(result_t), intent(out) :: got
      integer(c_int), intent(out) :: rc
      allocate (got%shift(3, n), got%turn(3, n), got%origin(3, n))
      rc = trc_run_efp(handle, int(size(r, 2), c_int), reshape(r, [size(r)]), 1_c_int)
      if (rc == TRC_OK) rc = trc_efp_energies(handle, got%energies)
      if (rc == TRC_OK) rc = trc_efp_fragment_gradient(handle, int(n, c_int), got%shift, got%turn, got%origin)
   end subroutine run

   pure function difference(a, b) result(worst)
      type(result_t), intent(in) :: a, b
      real(dp) :: worst
      worst = max(maxval(abs(a%energies - b%energies)), maxval(abs(a%shift - b%shift)), maxval(abs(a%turn - b%turn)), &
                  maxval(abs(a%origin - b%origin)))
   end function difference

   subroutine from_library(potentials, type_of, r, options, expected, err)
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: r(:, :)
      type(trc_efp_energy_options_t), intent(in) :: options
      type(result_t), intent(out) :: expected
      type(error_t), intent(inout) :: err
      type(trc_efp_energy_t) :: e
      type(trc_efp_gradient_t) :: g
      call trc_efp_energy_compute(potentials, type_of, r, e, err, options)
      call trc_efp_gradient_compute(potentials, type_of, r, g, err, options)
      if (err%has_error()) return
      expected%energies = [e%electrostatics, e%polarization, e%exchange_repulsion, e%dispersion, e%charge_transfer, e%total]
      expected%shift = sum(g%shift, dim=2)
      expected%turn = sum(g%turn, dim=2)
      expected%origin = g%origin
   end subroutine from_library

   subroutine test_same_as_library(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_energy_options_t) :: options
      type(result_t) :: expected, got, damped
      type(error_t) :: err
      type(c_ptr) :: handle
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      real(c_double) :: alone(6)
      real(dp) :: worst
      integer(c_int) :: rc, no_gradient
      call load(type_of, r, err, potentials)
      call from_library(potentials, type_of, r, options, expected, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call open_context(handle, type_of, rc)
      if (rc == TRC_OK) call run(handle, size(type_of), r, got, rc)
      call check(error, rc == TRC_OK, "run: "//message_of(handle))
      if (allocated(error)) return
      worst = difference(got, expected)
      call global_logger%info("capi efp: differs from the library by "//to_string(worst, "es9.2"))
      call check(error, worst < SAME, "differs from the library by "//to_string(worst, "es10.2"))
      if (allocated(error)) return
      call check(error, minval(abs(got%energies)) > 1.0e-5_dp .and. maxval(abs(got%turn)) > 1.0e-4_dp, "a term is missing")
      if (allocated(error)) return

      rc = trc_run_efp(handle, int(size(r, 2), c_int), reshape(r, [size(r)]), 0_c_int)
      if (rc == TRC_OK) rc = trc_efp_energies(handle, alone)
      no_gradient = trc_efp_fragment_gradient(handle, int(size(type_of), c_int), got%shift, got%turn, got%origin)
      call check(error, rc == TRC_OK .and. no_gradient == TRC_ERR_STATE .and. &
                 maxval(abs(alone - expected%energies)) < SAME, "the energy alone")
      if (allocated(error)) return

      options%induction%damping = 0.05_dp
      options%overlap_cut = 0.0_dp
      call from_library(potentials, type_of, r, options, expected, err)
      rc = trc_set_efp(handle, 0.05_c_double, 0.0_c_double, 0_c_int, 0.0_c_double, 0_c_int, 1.0_c_double)
      if (rc == TRC_OK) call run(handle, size(type_of), r, damped, rc)
      call check(error, rc == TRC_OK .and. .not. err%has_error(), "damped: "//message_of(handle))
      if (allocated(error)) return
      call check(error, difference(damped, expected) < SAME .and. abs(damped%energies(2) - alone(2)) > 1.0e-6_dp, &
                 "damped: differs by "//to_string(difference(damped, expected), "es10.2"))
      rc = trc_destroy(handle)
   end subroutine test_same_as_library

   subroutine test_trajectory(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: STEPS = 3
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(result_t) :: first, kept, fresh
      type(error_t) :: err
      type(c_ptr) :: handle, other
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :), moved(:, :)
      real(dp) :: worst
      integer(c_int) :: rc
      integer :: step, f, at, n
      call load(type_of, r, err, potentials)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call open_context(handle, type_of, rc)
      if (rc == TRC_OK) call run(handle, size(type_of), r, first, rc)
      worst = 0.0_dp
      moved = r
      do step = 1, STEPS
         at = 0
         do f = 1, size(type_of)
            n = potentials(type_of(f))%n_atoms
            call move(moved(:, at + 1:at + n), mod(step + f, 6) + 1, 0.1_dp, moved(:, at + 1))
            at = at + n
         end do
         if (rc == TRC_OK) call run(handle, size(type_of), moved, kept, rc)
         if (rc == TRC_OK) call open_context(other, type_of, rc)
         if (rc == TRC_OK) call run(other, size(type_of), moved, fresh, rc)
         call check(error, rc == TRC_OK, "step "//to_string(step)//": "//message_of(handle))
         if (allocated(error)) return
         rc = trc_destroy(other)
         worst = max(worst, difference(kept, fresh))
      end do
      call check(error, difference(kept, first) > 1.0e-4_dp, "the fragments did not move")
      if (allocated(error)) return
      call run(handle, size(type_of), r, kept, rc)
      worst = max(worst, difference(kept, first))
      call global_logger%info("capi efp: steps of a trajectory differ from contexts of their own by "// &
                              to_string(worst, "es9.2"))
      call check(error, rc == TRC_OK .and. worst < SAME, "the kept arrays differ by "//to_string(worst, "es10.2"))
      rc = trc_destroy(handle)
   end subroutine test_trajectory

   subroutine move(r, k, by, origin)
      !! Shift along axis k, or turn about axis k - 3 through `origin`
      real(dp), intent(inout) :: r(:, :)
      integer, intent(in) :: k
      real(dp), intent(in) :: by
      real(dp), intent(in) :: origin(3)
      real(dp) :: u, v
      real(dp) :: o(3)
      integer :: i, a, b
      o = origin
      if (k <= 3) then
         r(k, :) = r(k, :) + by
         return
      end if
      a = mod(k - 3, 3) + 1
      b = mod(k - 2, 3) + 1
      do i = 1, size(r, 2)
         u = r(a, i) - o(a)
         v = r(b, i) - o(b)
         r(a, i) = o(a) + cos(by)*u - sin(by)*v
         r(b, i) = o(b) + sin(by)*u + cos(by)*v
      end do
   end subroutine move

   subroutine test_differences(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: STEP = 4.0e-3_dp
         !! Bohr and radian; the second step is half of it
      real(dp), parameter :: AT_STEP(4) = [1.0_dp, -1.0_dp, 0.5_dp, -0.5_dp]
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(result_t) :: got
      type(error_t) :: err
      type(c_ptr) :: handle
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :), moved(:, :)
      real(c_double) :: e(6, 4)
      real(dp) :: worst, numerical, analytic
      integer(c_int) :: rc
      integer :: f, k, m, at, n
      call load(type_of, r, err, potentials)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call open_context(handle, type_of, rc)
      ! Without the pair cut-off, which puts steps in the energy
      if (rc == TRC_OK) rc = trc_set_efp(handle, 0.0_c_double, 0.0_c_double, 0_c_int, 0.0_c_double, 0_c_int, 0.0_c_double)
      if (rc == TRC_OK) call run(handle, size(type_of), r, got, rc)
      worst = 0.0_dp
      at = 0
      do f = 1, size(type_of)
         n = potentials(type_of(f))%n_atoms
         do k = 1, 6
            do m = 1, 4
               moved = r
               call move(moved(:, at + 1:at + n), k, AT_STEP(m)*STEP, got%origin(:, f))
               if (rc == TRC_OK) rc = trc_run_efp(handle, int(size(r, 2), c_int), reshape(moved, [size(r)]), 0_c_int)
               if (rc == TRC_OK) rc = trc_efp_energies(handle, e(:, m))
            end do
            numerical = (4.0_dp*(e(6, 3) - e(6, 4)) - 0.5_dp*(e(6, 1) - e(6, 2)))/(3.0_dp*STEP)
            if (k <= 3) then
               analytic = got%shift(k, f)
            else
               analytic = got%turn(k - 3, f)
            end if
            worst = max(worst, abs(analytic - numerical))
         end do
         at = at + n
      end do
      call check(error, rc == TRC_OK, message_of(handle))
      if (allocated(error)) return
      call global_logger%info("capi efp: the gradient differs from differences by "//to_string(worst, "es9.2"))
      call check(error, worst < 1.0e-10_dp, "differs from differences by "//to_string(worst, "es10.2"))
      rc = trc_destroy(handle)
   end subroutine test_differences

   subroutine expect(error, handle, rc, status, text)
      !! The status, and `text` in the message
      type(error_type), allocatable, intent(inout) :: error
      type(c_ptr), intent(in) :: handle
      integer(c_int), intent(in) :: rc, status
      character(len=*), intent(in) :: text
      if (allocated(error)) return
      call check(error, rc == status .and. index(message_of(handle), text) > 0, "expected status "// &
                 to_string(int(status))//" and '"//text//"', got "//to_string(int(rc))//" and '"//message_of(handle)//"'")
   end subroutine expect

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(result_t) :: got, again
      type(error_t) :: err
      type(c_ptr) :: handle
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :), bent(:, :)
      real(c_double) :: e(6)
      integer(c_int) :: rc, natm, n
      call load(type_of, r, err, potentials)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      natm = int(size(r, 2), c_int)
      n = int(size(type_of), c_int)
      rc = trc_efp_energies(c_null_ptr, e)
      call check(error, rc == TRC_ERR_NULL, "a null handle")
      if (allocated(error)) return
      rc = trc_create(handle)
      call expect(error, handle, trc_run_efp(handle, natm, reshape(r, [size(r)]), 1_c_int), TRC_ERR_STATE, "set the fragments")
      call expect(error, handle, trc_efp_energies(handle, e), TRC_ERR_STATE, "no result")
      call expect(error, handle, trc_efp_add_potential(handle, "no_such.efp"//c_null_char), TRC_ERR_BADARG, "no_such.efp")
      call expect(error, handle, trc_efp_set_fragments(handle, 1_c_int, [1_c_int]), TRC_ERR_BADARG, "0 are loaded")
      if (allocated(error)) return
      rc = trc_destroy(handle)

      call open_context(handle, type_of, rc)
      if (rc == TRC_OK) call run(handle, size(type_of), r, got, rc)
      call check(error, rc == TRC_OK, message_of(handle))
      call expect(error, handle, trc_run_efp(handle, natm - 1_c_int, reshape(r, [size(r)]), 1_c_int), TRC_ERR_BADARG, "natm is")
      call expect(error, handle, trc_efp_set_fragments(handle, 1_c_int, [3_c_int]), TRC_ERR_BADARG, "names potential 3")
      call expect(error, handle, trc_efp_set_fragments(handle, 0_c_int, [1_c_int]), TRC_ERR_BADARG, "no fragments")
      call expect(error, handle, trc_efp_fragment_gradient(handle, n + 1_c_int, got%shift, got%turn, got%origin), TRC_ERR_BADARG, &
                  "nfragment is")
      call expect(error, handle, trc_set_efp(handle, -1.0_c_double, 0.0_c_double, 0_c_int, 0.0_c_double, 0_c_int, &
                                             0.0_c_double), TRC_ERR_BADARG, "damping must be")
      ! An OH bond a tenth longer, on the last fragment, so that every other one is placed first
      bent = r
      bent(:, natm) = bent(:, natm) + 0.2_dp
      call expect(error, handle, trc_run_efp(handle, natm, reshape(bent, [size(r)]), 1_c_int), TRC_ERR_BADARG, "Bohr rms")
      call expect(error, handle, trc_efp_energies(handle, e), TRC_ERR_STATE, "no result")
      if (allocated(error)) return
      call run(handle, size(type_of), r, again, rc)
      call check(error, rc == TRC_OK .and. difference(again, got) < SAME, "after the refusals")
      if (allocated(error)) return
      rc = trc_set_efp(handle, 0.0_c_double, 0.0_c_double, 1_c_int, -1.0_c_double, 0_c_int, 0.0_c_double)
      call expect(error, handle, trc_run_efp(handle, natm, reshape(r, [size(r)]), 1_c_int), TRC_ERR_NOCONV, "did not converge")
      if (allocated(error)) return
      rc = trc_efp_clear(handle)
      call expect(error, handle, trc_run_efp(handle, natm, reshape(r, [size(r)]), 1_c_int), TRC_ERR_STATE, "set the fragments")
      rc = trc_destroy(handle)
   end subroutine test_refusals

end module check_capi_efp_suite

program check_capi_efp
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_capi_efp_suite, only: collect_capi_efp
   implicit none
   integer :: stat, dev

   dev = trc_bind_device(0)
   stat = 0
   call run_testsuite(collect_capi_efp, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_capi_efp
