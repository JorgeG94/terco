module check_efp_gradient_suite
   !!
   !! The gradient of the EFP2 interaction energy (src/solvation/efp/trc_efp_gradient.F90) from the potentials in test/efp/:
   !!  1. every term of every fragment's shift and turn against finite differences of trc_efp_energy, extrapolated from two
   !!     steps: two waters, and four waters and two ammonias in arbitrary orientations;
   !!  2. the same with the damped induction field;
   !!  3. a shift and a turn of the whole system change nothing;
   !!  4. the close pairs in several blocks, and without the pairs `overlap_cut` leaves out, give the same. Run from test/.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_efp_energy, only: trc_efp_energy_t, trc_efp_energy_options_t, trc_efp_energy_compute
   use trc_efp_gradient, only: trc_efp_gradient_t, trc_efp_gradient_compute, N_EFP_GRAD
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_read, only: trc_efp_read_file
   use trc_efp_system, only: efp_system_assign
   use trc_error, only: error_t
   use trc_test_basis, only: read_xyz
   implicit none
   private
   public :: collect_efp_gradient

   real(dp), parameter :: STEP = 4.0e-3_dp
      !! Bohr and radian; the second step is half of it
   real(dp), parameter :: TOL = 1.0e-10_dp
      !! Hartree/Bohr and Hartree/radian. gfortran 15 on x86-64 and a V100: 6.8e-12, the dispersion's E7
   character(len=14), parameter :: TERM(5) = [character(len=14) :: "electrostatics", "polarization", "repulsion", &
                                              "dispersion", "transfer"]

contains

   subroutine collect_efp_gradient(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("EFP2 gradient of the water dimer matches finite differences", test_dimer), &
                  new_unittest("EFP2 gradient of turned water and ammonia matches finite differences", test_mixed), &
                  new_unittest("EFP2 gradient with a damped induction field matches finite differences", test_damped), &
                  new_unittest("EFP2 gradient of moving the whole system is zero", test_whole), &
                  new_unittest("EFP2 gradient in blocks and with the pair cut-off is the same", test_blocks) &
                  ]
   end subroutine collect_efp_gradient

   subroutine test_dimer(error)
      type(error_type), allocatable, intent(out) :: error
      call against_differences(error, "water_dimer", 0.0_dp)
   end subroutine test_dimer

   subroutine test_mixed(error)
      type(error_type), allocatable, intent(out) :: error
      call against_differences(error, "water_ammonia", 0.0_dp)
   end subroutine test_mixed

   subroutine test_damped(error)
      type(error_type), allocatable, intent(out) :: error
      ! Weaker than the 0.6 GAMESS uses, which these distances hardly feel: exp(-0.6 r^2) is 1e-8 at 3 Angstrom
      call against_differences(error, "water_ammonia", 0.05_dp)
   end subroutine test_damped

   subroutine load(name, potentials, type_of, r, err)
      character(len=*), intent(in) :: name
      type(trc_efp_potential_t), allocatable, intent(out) :: potentials(:)
      integer, allocatable, intent(out) :: type_of(:)
      real(dp), allocatable, intent(out) :: r(:, :)
      type(error_t), intent(inout) :: err
      integer, allocatable :: z(:)
      integer :: natm
      allocate (potentials(2))
      call trc_efp_read_file("efp/water.efp", potentials(1), err)
      call trc_efp_read_file("efp/ammonia.efp", potentials(2), err)
      call read_xyz("efp/"//name//".xyz", natm, z, r)
      if (.not. err%has_error()) call efp_system_assign(potentials, z, r, type_of, err)
   end subroutine load

   subroutine against_differences(error, name, damping)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: damping
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_gradient_t) :: gradient
      type(trc_efp_energy_options_t) :: options
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :), moved(:, :)
      real(dp) :: got(N_EFP_GRAD), numerical(N_EFP_GRAD), worst(N_EFP_GRAD), largest(N_EFP_GRAD), e(N_EFP_GRAD, 4)
      real(dp), parameter :: AT(4) = [1.0_dp, -1.0_dp, 0.5_dp, -0.5_dp]
      integer :: f, k, m, first, atoms

      call load(name, potentials, type_of, r, err)
      options%induction%damping = damping
      ! No pair is left out: a cut-off energy has steps in it.
      options%overlap_cut = 0.0_dp
      options%timings = .false.
      call trc_efp_gradient_compute(potentials, type_of, r, gradient, err, options)
      call check(error,.not. err%has_error(), name//": "//err%get_message())
      if (allocated(error)) return
      worst = 0.0_dp
      largest = 0.0_dp
      first = 0
      do f = 1, size(type_of)
         atoms = potentials(type_of(f))%n_atoms
         do k = 1, 6
            do m = 1, 4
               moved = r
               call move(moved(:, first + 1:first + atoms), k, AT(m)*STEP, gradient%origin(:, f))
               call energies(potentials, type_of, moved, options, e(:, m), err)
            end do
            numerical = (4.0_dp*(e(:, 3) - e(:, 4)) - 0.5_dp*(e(:, 1) - e(:, 2)))/(3.0_dp*STEP)
            if (k <= 3) then
               got = gradient%shift(k, :, f)
            else
               got = gradient%turn(k - 3, :, f)
            end if
            worst = max(worst, abs(got - numerical))
            largest = max(largest, abs(got))
         end do
         first = first + atoms
      end do
      call check(error,.not. err%has_error(), name//": "//err%get_message())
      do k = 1, N_EFP_GRAD
         call global_logger%info("efp gradient "//name//" "//trim(TERM(k))//": largest "//to_string(largest(k), "es9.2")// &
                                 ", from differences "//to_string(worst(k), "es9.2"))
         if (allocated(error)) cycle
         call check(error, worst(k) < TOL .and. largest(k) > 1.0e4_dp*TOL, name//": "//trim(TERM(k))//" differs by "// &
                    to_string(worst(k), "es10.2"))
      end do
   end subroutine against_differences

   subroutine energies(potentials, type_of, r, options, e, err)
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: r(:, :)
      type(trc_efp_energy_options_t), intent(in) :: options
      real(dp), intent(out) :: e(N_EFP_GRAD)
      type(error_t), intent(inout) :: err
      type(trc_efp_energy_t) :: energy
      real(dp) :: all_terms(5)
      call trc_efp_energy_compute(potentials, type_of, r, energy, err, options)
      all_terms = [energy%electrostatics, energy%polarization, energy%exchange_repulsion, energy%dispersion, &
                   energy%charge_transfer]
      e = all_terms(:N_EFP_GRAD)
   end subroutine energies

   subroutine move(r, k, by, origin)
      !! Shift along axis k, or turn about axis k - 3 through `origin`
      real(dp), intent(inout) :: r(:, :)
      integer, intent(in) :: k
      real(dp), intent(in) :: by
      real(dp), intent(in) :: origin(3)
      real(dp) :: u, v
      integer :: i, a, b
      if (k <= 3) then
         r(k, :) = r(k, :) + by
         return
      end if
      a = mod(k - 3, 3) + 1
      b = mod(k - 2, 3) + 1
      do i = 1, size(r, 2)
         u = r(a, i) - origin(a)
         v = r(b, i) - origin(b)
         r(a, i) = origin(a) + cos(by)*u - sin(by)*v
         r(b, i) = origin(b) + sin(by)*u + cos(by)*v
      end do
   end subroutine move

   subroutine test_whole(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_gradient_t) :: gradient
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      real(dp) :: shift(3), turn(3), g(3), o(3)
      integer :: f, k
      call load("water_ammonia", potentials, type_of, r, err)
      call trc_efp_gradient_compute(potentials, type_of, r, gradient, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      do k = 1, N_EFP_GRAD
         shift = 0.0_dp
         turn = 0.0_dp
         do f = 1, size(type_of)
            g = gradient%shift(:, k, f)
            o = gradient%origin(:, f)
            shift = shift + g
            turn = turn + gradient%turn(:, k, f) + [o(2)*g(3) - o(3)*g(2), o(3)*g(1) - o(1)*g(3), o(1)*g(2) - o(2)*g(1)]
         end do
         call check(error, max(maxval(abs(shift)), maxval(abs(turn))) < 1.0e-11_dp, trim(TERM(k))//": the system feels "// &
                    to_string(maxval(abs(shift)), "es10.2")//to_string(maxval(abs(turn)), "es10.2"))
         if (allocated(error)) return
      end do
   end subroutine test_whole

   subroutine test_blocks(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_gradient_t) :: whole, blocked, cut
      type(trc_efp_energy_options_t) :: options
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      real(dp) :: difference
      call load("water_ammonia", potentials, type_of, r, err)
      ! Far enough apart for the cut-off to leave pairs out
      r = 1.6_dp*r
      call spread_out(potentials, type_of, r)
      options%overlap_cut = 0.0_dp
      call trc_efp_gradient_compute(potentials, type_of, r, whole, err, options)
      options%memory_bytes = 600000_int64
      call trc_efp_gradient_compute(potentials, type_of, r, blocked, err, options)
      call trc_efp_gradient_compute(potentials, type_of, r, cut, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, whole%blocks == 1 .and. blocked%blocks > 1 .and. cut%close_pairs > 0 .and. &
                 cut%close_pairs < whole%close_pairs, "blocks "//to_string(whole%blocks)//", "//to_string(blocked%blocks)// &
                 "; close pairs "//to_string(whole%close_pairs)//", "//to_string(cut%close_pairs))
      if (allocated(error)) return
      difference = max(maxval(abs(blocked%shift - whole%shift)), maxval(abs(blocked%turn - whole%turn)))
      call global_logger%info("efp gradient: "//to_string(blocked%blocks)//" blocks for one differ by "// &
                              to_string(difference, "es9.2"))
      call check(error, difference < 1.0e-13_dp, "in blocks: differs by "//to_string(difference, "es10.2"))
      if (allocated(error)) return
      difference = max(maxval(abs(cut%shift - whole%shift)), maxval(abs(cut%turn - whole%turn)))
      call global_logger%info("efp gradient: "//to_string(cut%close_pairs)//" of "//to_string(whole%close_pairs)// &
                              " pairs differ by "//to_string(difference, "es9.2"))
      call check(error, difference < 1.0e-10_dp, "with the cut-off: differs by "//to_string(difference, "es10.2"))
   end subroutine test_blocks

   subroutine spread_out(potentials, type_of, r)
      !! Put the potentials' own geometries at the fragments' first atoms
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(inout) :: r(:, :)
      real(dp) :: at(3)
      integer :: f, k, first
      first = 0
      do f = 1, size(type_of)
         associate (p => potentials(type_of(f)))
            at = r(:, first + 1)
            do k = 1, p%n_atoms
               r(:, first + k) = at + p%points(:, k) - p%points(:, 1)
            end do
            first = first + p%n_atoms
         end associate
      end do
   end subroutine spread_out

end module check_efp_gradient_suite

program check_efp_gradient
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_efp_gradient_suite, only: collect_efp_gradient
   implicit none
   integer :: stat, dev

   dev = trc_bind_device(0)
   stat = 0
   call run_testsuite(collect_efp_gradient, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_efp_gradient
