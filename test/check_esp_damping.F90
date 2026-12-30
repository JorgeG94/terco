module check_esp_damping_suite
   !!
   !! The electrostatic damping fit (trc_esp_damping.F90) at one fixed density, no SCF:
   !!
   !!  * the grid, the electrons' potential on it and both fits against numpy
   !!    and libcint (test/pyscf_refs/esp_damping.ref, `generate.py esp_damping`)
   !!    for water in 6-31G*, turned out of every coordinate plane;
   !!  * exponents put into a made-up potential come back out of the fit;
   !!  * the device route with every number of steps per launch gives the host
   !!    route's exponents, and the potential in blocks the whole one's;
   !!  * the one-call driver gives what its three stages give;
   !!  * a grid sphere inside another disappears, and every refusal.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_basis_json, only: trc_basis_from_json, trc_basis_json_overrides
   use trc_basis_types, only: trc_basis_t
   use trc_cart_perm, only: cart_perm_build_ao
   use trc_error, only: error_t
   use trc_esp_damping, only: trc_damping_centres_t, trc_damping_options_t, trc_damping_fit_t, trc_damping_t, trc_damping_parameters, &
                              trc_damping_grid, trc_damping_potential, trc_damping_exponents, trc_damping_misfit, &
                              DAMP_EXPONENTIAL, DAMP_GAUSSIAN, DAMP_FIT_HOST, DAMP_FIT_DEVICE, DAMP_MAX_LEVELS
   use trc_step_table, only: step_table_t
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_str, ref_read_real, ref_read_vector, &
                           ref_read_matrix
   implicit none
   private
   public :: collect_esp_damping_tests

   real(dp), parameter :: GRID_TOL = 1.0e-12_dp
      !! Bohr, a sampled point. gfortran 15 on x86-64: 4e-15
   real(dp), parameter :: POTENTIAL_TOL = 1.0e-11_dp
      !! Eh/e, a sampled point, the same density on both sides. gfortran 15 on x86-64: 7e-14
   real(dp), parameter :: MEAN_TOL = 1.0e-12_dp
      !! The relative error of a sum over the whole grid. gfortran 15 on x86-64: 2e-15
   real(dp), parameter :: RMS_TOL = 1.0e-9_dp
      !! kcal/mol. gfortran 15 on x86-64: 6e-13
   real(dp), parameter :: ALPHA_TOL = 2.0e-5_dp
      !! The search stops on a bracket of 5e-6 whichever way it went, so two codes agree to a few of those where the
      !! misfit has a clear minimum. gfortran 15 on x86-64: the same exponents to every digit
   real(dp), parameter :: BLOCK_TOL = 1.0e-12_dp
      !! Eh/e, the potential in blocks against the whole one. gfortran 15 on x86-64: identical

   type :: case_t
      character(len=32) :: basis = ""
      type(trc_damping_centres_t) :: centres
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :), cocc(:, :)
      real(dp), allocatable :: sample(:, :)
      real(dp) :: grid_sum(6) = 0.0_dp, v_sum(2) = 0.0_dp
      real(dp), allocatable :: alpha(:, :, :)
         !! (centre, function, 1 after 12 sweeps or 2 converged)
      real(dp) :: rms(2, 2) = 0.0_dp
      integer :: sweeps(2, 2) = 0
      integer :: n_grid = 0, stride = 0
   end type case_t

contains

   subroutine collect_esp_damping_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("the grid is metalquicha's rule", test_grid), &
                  new_unittest("the electrons' potential matches libcint's", test_potential), &
                  new_unittest("both fits match the numpy ones", test_fit), &
                  new_unittest("known exponents come back out", test_recovers), &
                  new_unittest("every route gives the same exponents", test_routes), &
                  new_unittest("round-off in the potential moves no exponent", test_round_off), &
                  new_unittest("the driver is its three stages, and adds its times", test_driver), &
                  new_unittest("a sphere inside another leaves no points", test_buried), &
                  new_unittest("impossible input is refused", test_refused) &
                  ]
   end subroutine collect_esp_damping_tests

   subroutine test_grid(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(error_t) :: err
      real(dp), allocatable :: grid(:, :)
      real(dp) :: worst, moments(6)
      integer :: k
      call read_case(ref)
      call trc_damping_grid(ref%z, ref%centres, grid, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, size(grid, 2), ref%n_grid, "number of grid points")
      if (allocated(error)) return
      moments = [sum(grid, dim=2), sum(grid**2, dim=2)]
      worst = maxval(abs(moments/ref%grid_sum - 1.0_dp))
      call show("grid moments, relative", worst)
      call check(error, worst < MEAN_TOL, "the grid's moments differ by "//to_text(worst))
      if (allocated(error)) return
      worst = 0.0_dp
      do k = 1, size(ref%sample, 2)
         worst = max(worst, maxval(abs(grid(:, 1 + (k - 1)*ref%stride) - ref%sample(1:3, k))))
      end do
      call show("grid points", worst)
      call check(error, worst < GRID_TOL, "a grid point is off, or out of order, by "//to_text(worst))
   end subroutine test_grid

   subroutine test_potential(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(error_t) :: err
      type(trc_damping_options_t) :: blocks
      real(dp), allocatable :: density(:, :), grid(:, :), v(:), v_blocks(:)
      real(dp) :: worst
      integer :: k
      call read_case(ref)
      call case_density(ref, b, density, error)
      if (allocated(error)) return
      call trc_damping_grid(ref%z, ref%centres, grid, err)
      call trc_damping_potential(b, density, grid, v, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      worst = 0.0_dp
      do k = 1, size(ref%sample, 2)
         worst = max(worst, abs(v(1 + (k - 1)*ref%stride) - ref%sample(4, k)))
      end do
      call show("potential at a point", worst)
      call check(error, worst < POTENTIAL_TOL, "the potential differs from libcint's by "//to_text(worst))
      if (allocated(error)) return
      worst = max(abs(sum(v)/ref%v_sum(1) - 1.0_dp), abs(sum(v**2)/ref%v_sum(2) - 1.0_dp))
      call show("potential over the grid, relative", worst)
      call check(error, worst < MEAN_TOL, "the potential's sums over the grid differ by "//to_text(worst))
      if (allocated(error)) return

      ! A block that does not divide the grid, so that the last one is short
      blocks%block_points = 4099
      call trc_damping_potential(b, density, grid, v_blocks, err, blocks)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      worst = maxval(abs(v - v_blocks))
      call show("in blocks against whole", worst)
      call check(error, worst < BLOCK_TOL, "blocks of points change the potential by "//to_text(worst))
   end subroutine test_potential

   subroutine test_fit(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(error_t) :: err
      type(trc_damping_t) :: damping
      type(trc_damping_options_t) :: opts
      real(dp), allocatable :: density(:, :), grid(:, :), v(:)
      real(dp) :: rms
      integer :: state
      character(len=9), parameter :: STATES(2) = ["12 sweeps", "converged"]
      call read_case(ref)
      call case_density(ref, b, density, error)
      if (allocated(error)) return
      call trc_damping_grid(ref%z, ref%centres, grid, err)
      call trc_damping_potential(b, density, grid, v, err)
      do state = 1, 2
         if (state == 2) opts%max_sweeps = 100
         call trc_damping_exponents(ref%centres, grid, v, damping, err, opts)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call compare_fit("exponential, "//STATES(state), damping%exponential, ref, DAMP_EXPONENTIAL, state, error)
         if (allocated(error)) return
         call compare_fit("Gaussian, "//STATES(state), damping%gaussian, ref, DAMP_GAUSSIAN, state, error)
         if (allocated(error)) return
      end do
      ! The stand-alone measure sums on its own, term by term.
      call trc_damping_misfit(ref%centres, grid, v, DAMP_GAUSSIAN, &
                              ref%alpha(:, DAMP_GAUSSIAN, 1), rms, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, abs(rms - ref%rms(DAMP_GAUSSIAN, 1)) < RMS_TOL, "trc_damping_misfit is off by "// &
                 to_text(abs(rms - ref%rms(DAMP_GAUSSIAN, 1))))
   end subroutine test_fit

   subroutine compare_fit(name, fit, ref, kind, state, error)
      character(len=*), intent(in) :: name
      type(trc_damping_fit_t), intent(in) :: fit
      type(case_t), intent(in) :: ref
      integer, intent(in) :: kind, state
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: worst
      worst = abs(fit%rms - ref%rms(kind, state))
      call show(name//": misfit", worst)
      call check(error, worst < RMS_TOL, name//": the misfit is off by "//to_text(worst))
      if (allocated(error)) return
      call check(error, fit%converged .eqv. state == 2, name//": `converged` is wrong")
      if (allocated(error)) return
      if (state == 1) then
         call check(error, fit%sweeps, ref%sweeps(kind, state), name//": number of sweeps")
         if (allocated(error)) return
      end if
      worst = maxval(abs(fit%alpha - ref%alpha(:, kind, state)))
      call show(name//": exponents", worst)
      call check(error, worst < ALPHA_TOL, name//": an exponent is off by "//to_text(worst))
   end subroutine compare_fit

   subroutine test_recovers(error)
      !! Two charges and a midpoint damped with chosen exponents make a potential the fit can match exactly
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: PAIR(3, 2) = reshape([0.1_dp, -0.2_dp, 0.3_dp, 1.9_dp, 0.7_dp, -0.4_dp], [3, 2])
      real(dp), parameter :: CHARGE(3) = [-8.0_dp, -1.0_dp, -0.7_dp]
      real(dp), parameter :: WANTED(3) = [2.5_dp, 1.4_dp, 3.1_dp]
      type(trc_damping_t) :: damping
      type(error_t) :: err
      real(dp), allocatable :: grid(:, :), thin(:, :), v(:)
      type(trc_damping_centres_t) :: centres
      real(dp) :: r, worst
      integer :: g, k, kind
      ! A quadrupole that is a pure trace has no potential: the two terms made from it must cancel.
      centres = centres_at(PAIR, reshape([1, 0, 2, 0, 2, 1], [2, 3]))
      centres%electronic = CHARGE
      allocate (centres%dipole(3, 3), centres%quadrupole(6, 3), source=0.0_dp)
      centres%quadrupole(1:3, :) = -2.0_dp
      call trc_damping_grid([8, 1], centres, grid, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      ! A thinner grid: any will do here. Through a second array: nvfortran 26.9 gets `grid = grid(:, ::7)` wrong.
      thin = grid(:, ::7)
      call move_alloc(thin, grid)
      allocate (v(size(grid, 2)))
      do kind = DAMP_EXPONENTIAL, DAMP_GAUSSIAN
         v = 0.0_dp
         do k = 1, 3
            do g = 1, size(v)
               r = norm2(grid(:, g) - centres%points(:, k))
               v(g) = v(g) + CHARGE(k)/r*(1.0_dp - exp(-WANTED(k)*r**kind))
            end do
         end do
         call trc_damping_exponents(centres, grid, v, damping, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         if (kind == DAMP_GAUSSIAN) damping%exponential = damping%gaussian
         worst = maxval(abs(damping%exponential%alpha/WANTED - 1.0_dp))
         call show("exponents of a made-up potential, function "//to_string(kind), worst)
         call show("  and its misfit", damping%exponential%rms)
         call check(error, damping%exponential%rms < 0.02_dp, "function "//to_string(kind)// &
                    ": the made-up potential is missed by "//to_text(damping%exponential%rms)//" kcal/mol")
         if (allocated(error)) return
         call check(error, worst < 0.02_dp, "function "//to_string(kind)//": an exponent is off by the factor "// &
                    to_text(worst))
         if (allocated(error)) return
      end do
   end subroutine test_recovers

   subroutine test_routes(error)
      !! Host and `do concurrent` loops, and 1 to 5 golden-section steps per launch
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(error_t) :: err
      type(trc_damping_options_t) :: opts
      type(trc_damping_t) :: host, damping
      real(dp) :: worst
      integer :: levels
      call read_case(ref)
      opts%fit_route = DAMP_FIT_HOST
      opts%probe_levels = 1
      call fit_sample(ref, opts, host, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      worst = 0.0_dp
      do levels = 1, DAMP_MAX_LEVELS
         opts%fit_route = DAMP_FIT_DEVICE
         opts%probe_levels = levels
         call fit_sample(ref, opts, damping, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, max(abs(damping%exponential%rms - host%exponential%rms), &
                               abs(damping%gaussian%rms - host%gaussian%rms)) < RMS_TOL, &
                    "the device route's misfit with "//to_string(levels)//" steps per launch is not the host's")
         if (allocated(error)) return
         worst = max(worst, maxval(abs(damping%exponential%alpha - host%exponential%alpha)), &
                     maxval(abs(damping%gaussian%alpha - host%gaussian%alpha)))
         call check(error, worst < ALPHA_TOL, "the device route with "//to_string(levels)// &
                    " steps per launch differs from the host's by "//to_text(worst))
         if (allocated(error)) return
      end do
      call show("device route against host route", worst)
   end subroutine test_routes

   subroutine test_round_off(error)
      !! The last bits of the potential, which differ with the number of threads and from run to run on a device, do not
      !! choose between two exponents. A small charge whose potential is steeper than 1/r close by wants no damping at all,
      !! so that both exponents go to the bound of 10. The wave is a part of the potential that no exponent describes: the
      !! misfit is then nearly flat for the Gaussian, and 1e-15 of noise took it to 9.88 while the search compared whole
      !! misfits.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: NOISE = 1.0e-15_dp
      real(dp), parameter :: CHARGE = -0.05_dp, NEAREST = 1.75_dp
      integer, parameter :: N_POINT = 4000, N_TRY = 12
      type(trc_damping_centres_t) :: centres
      type(error_t) :: err
      type(trc_damping_t) :: damping
      real(dp) :: grid(3, N_POINT), v(N_POINT), shifted(N_POINT), r, worst
      integer :: g, k
      centres%points = reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1])
      centres%atoms = reshape([1, 0], [2, 1])
      centres%electronic = [CHARGE]
      allocate (centres%dipole(3, 1), centres%quadrupole(6, 1), source=0.0_dp)
      do g = 1, N_POINT
         r = NEAREST + 4.0_dp*real(g - 1, dp)/N_POINT
         grid(:, g) = r*[sin(1.0_dp*g)*cos(0.7_dp*g), sin(1.0_dp*g)*sin(0.7_dp*g), cos(1.0_dp*g)]
         v(g) = CHARGE/r*(1.0_dp + 0.05_dp*exp(NEAREST - r)) + 0.3_dp*cos(3.0_dp*g)/r**2
      end do
      worst = 0.0_dp
      do k = 1, N_TRY
         shifted = [(v(g)*(1.0_dp + NOISE*sin(real(k, dp)*real(g, dp)**2)), g=1, N_POINT)]
         call trc_damping_exponents(centres, grid, shifted, damping, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         worst = max(worst, 10.0_dp - damping%exponential%alpha(1), 10.0_dp - damping%gaussian%alpha(1))
      end do
      call show("distance from the bound with noise in the potential", worst)
      ! The search ends on a bracket of 5e-6 and gives its middle.
      call check(error, worst < 5.0e-6_dp, "round-off keeps an exponent off its bound by "//to_text(worst))
   end subroutine test_round_off

   subroutine fit_sample(ref, opts, damping, err)
      !! The fit on the reference's own few points and potential
      type(case_t), intent(in) :: ref
      type(trc_damping_options_t), intent(in) :: opts
      type(trc_damping_t), intent(out) :: damping
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: grid(:, :), v(:)
      grid = ref%sample(1:3, :)
      v = ref%sample(4, :)
      call trc_damping_exponents(ref%centres, grid, v, damping, err, opts)
   end subroutine fit_sample

   subroutine test_driver(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(error_t) :: err
      type(trc_damping_options_t) :: opts
      type(trc_damping_t) :: once, again
      type(step_table_t) :: steps
      real(dp), allocatable :: density(:, :), grid(:, :), v(:), first(:)
      real(dp) :: worst
      call read_case(ref)
      call case_density(ref, b, density, error)
      if (allocated(error)) return
      ! The innermost layers only would be a different grid; a larger first scale gives fewer points, and shows that the
      ! option reaches the grid.
      opts%vdw_scale = 1.3_dp
      call trc_damping_grid(ref%z, ref%centres, grid, err, opts)
      call trc_damping_potential(b, density, grid, v, err)
      call trc_damping_exponents(ref%centres, grid, v, again, err)
      call trc_damping_parameters(b, density, ref%centres, once, &
                                  err, opts, steps)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, once%n_points == size(v) .and. once%n_points < ref%n_grid/2, "vdw_scale 1.3 gives "// &
                 to_string(once%n_points)//" points in the driver and "//to_string(size(v))//" in the stage")
      if (allocated(error)) return
      worst = max(maxval(abs(once%exponential%alpha - again%exponential%alpha)), &
                  maxval(abs(once%gaussian%alpha - again%gaussian%alpha)))
      call check(error, worst < ALPHA_TOL, "the driver's exponents differ from its stages' by "//to_text(worst))
      if (allocated(error)) return
      first = steps%t
      call trc_damping_parameters(b, density, ref%centres, once, &
                                  err, opts, steps)
      call check(error, sum(first) > 0.0_dp .and. sum(steps%t) > sum(first), "the shared step table does not add up")
   end subroutine test_driver

   subroutine test_buried(error)
      !! A hydrogen's spheres 0.05 Bohr from a heavier atom's centre are inside that atom's, and the heavier ones are whole
      type(error_type), allocatable, intent(out) :: error
      real(dp), allocatable :: alone(:, :), both(:, :)
      type(error_t) :: err
      real(dp), parameter :: PAIR(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.05_dp, 0.0_dp, 0.0_dp], [3, 2])
      call trc_damping_grid([16], centres_at(PAIR(:, 1:1), reshape([1, 0], [2, 1])), alone, err)
      call trc_damping_grid([16, 1], centres_at(PAIR, reshape([1, 0, 2, 0], [2, 2])), both, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, size(both, 2), size(alone, 2), "the buried sphere left points")
      if (allocated(error)) return
      call check(error, all(both == alone), "the buried sphere changed the other's points")
   end subroutine test_buried

   subroutine test_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(trc_damping_options_t) :: opts
      type(trc_damping_t) :: damping
      type(error_t) :: err
      type(trc_damping_centres_t) :: broken
      real(dp), allocatable :: density(:, :), grid(:, :), v(:)
      real(dp) :: zero
      call read_case(ref)
      call case_density(ref, b, density, error)
      if (allocated(error)) return

      broken = ref%centres
      broken%atoms(2, 5) = 4
      call trc_damping_grid(ref%z, broken, grid, err)
      call expect(err, "does not exist", "an atom that is not there", error)
      if (allocated(error)) return

      broken = ref%centres
      broken%points(:, 5) = broken%points(:, 4)
      call trc_damping_grid(ref%z, broken, grid, err)
      call expect(err, "coincide", "two centres in one place", error)
      if (allocated(error)) return

      opts%vdw_scale = 0.0_dp
      call trc_damping_grid(ref%z, ref%centres, grid, err, opts)
      call expect(err, "vdw_scale", "a zero scale", error)
      if (allocated(error)) return
      opts%vdw_scale = 1.0e-5_dp
      call trc_damping_grid(ref%z, ref%centres, grid, err, opts)
      call expect(err, "32-bit", "a scale that asks for 1e12 points", error)
      if (allocated(error)) return

      call trc_damping_parameters(b, density(2:, 2:), ref%centres, damping, err)
      call expect(err, "Cartesian functions", "a density of the wrong size", error)
      if (allocated(error)) return
      broken = ref%centres
      ! nvfortran 26.11 keeps an allocated component's old shape when it is assigned a section of the same component
      deallocate (broken%quadrupole)
      broken%quadrupole = ref%centres%quadrupole(1:5, :)
      call trc_damping_parameters(b, density, broken, damping, err)
      call expect(err, "quadrupole(6, n)", "a traceless quadrupole", error)
      if (allocated(error)) return

      opts = trc_damping_options_t(probe_levels=DAMP_MAX_LEVELS + 1)
      call fit_sample(ref, opts, damping, err)
      call expect(err, "probe_levels", "too many steps per launch", error)
      if (allocated(error)) return

      ! A NaN must not come out as the starting exponents
      grid = ref%sample(1:3, :)
      v = ref%sample(4, :)
      zero = 0.0_dp
      v(3) = zero/zero
      call trc_damping_exponents(ref%centres, grid, v, damping, err)
      call expect(err, "not a finite number", "a NaN in the potential", error)
      if (allocated(error)) return
      broken = ref%centres
      broken%points(2, 2) = zero/zero
      call trc_damping_grid(ref%z, broken, grid, err)
      call expect(err, "not a finite number", "a NaN in a coordinate", error)
   end subroutine test_refused

   subroutine expect(err, text, what, error)
      !! `err` holds a refusal that says `text`; cleared for the next one
      type(error_t), intent(inout) :: err
      character(len=*), intent(in) :: text, what
      type(error_type), allocatable, intent(out) :: error
      call check(error, err%has_error(), what//" was accepted")
      if (allocated(error)) return
      call check(error, index(err%get_message(), text) > 0, what//" was refused with: "//err%get_message())
      call err%clear()
   end subroutine expect

   subroutine read_case(ref)
      type(case_t), intent(out) :: ref
      real(dp), allocatable :: z(:), pairs(:, :), multipoles(:, :)
      character(len=5), parameter :: NAMES(2) = ["EXP  ", "GAUSS"]
      integer :: u, k, nat, nao, nocc, n, n_sample, state
      character(len=5) :: prefix
      call ref_require("esp_damping.ref", u)
      call ref_read_str(u, "BASIS", ref%basis)
      call ref_read_int(u, "NATM", nat)
      allocate (z(nat), ref%r(3, nat))
      call ref_read_vector(u, "Z", nat, z)
      ref%z = nint(z)
      call ref_read_matrix(u, "R", 3, nat, ref%r)
      call ref_read_int(u, "NAO", nao)
      call ref_read_int(u, "NOCC", nocc)
      allocate (ref%cocc(nao, nocc))
      call ref_read_matrix(u, "COCC", nao, nocc, ref%cocc)
      call ref_read_int(u, "NCENTRE", n)
      allocate (pairs(2, n), multipoles(10, n), ref%alpha(n, 2, 2))
      call ref_read_matrix(u, "ATOMS", 2, n, pairs)
      ref%centres = centres_at(ref%r, nint(pairs))
      call ref_read_matrix(u, "MULTIPOLES", 10, n, multipoles)
      ref%centres%electronic = multipoles(1, :)
      ref%centres%dipole = multipoles(2:4, :)
      ref%centres%quadrupole = multipoles(5:10, :)
      call ref_read_int(u, "NGRID", ref%n_grid)
      call ref_read_vector(u, "GRID_SUM", 6, ref%grid_sum)
      call ref_read_vector(u, "V_SUM", 2, ref%v_sum)
      call ref_read_int(u, "STRIDE", ref%stride)
      call ref_read_int(u, "NSAMPLE", n_sample)
      allocate (ref%sample(4, n_sample))
      call ref_read_matrix(u, "SAMPLE", 4, n_sample, ref%sample)
      do k = 1, 2
         do state = 1, 2
            prefix = ""
            if (state == 2) prefix = "CONV_"
            call ref_read_int(u, trim(prefix)//"SWEEPS_"//trim(NAMES(k)), ref%sweeps(k, state))
            call ref_read_real(u, trim(prefix)//"RMS_"//trim(NAMES(k)), ref%rms(k, state))
            call ref_read_vector(u, trim(prefix)//"ALPHA_"//trim(NAMES(k)), n, ref%alpha(:, k, state))
         end do
      end do
      call ref_close(u)
   end subroutine read_case

   pure function centres_at(r, atoms) result(centres)
      !! Atoms and midpoints of the atoms at `r`, no multipoles
      real(dp), intent(in) :: r(:, :)
      integer, intent(in) :: atoms(:, :)
      type(trc_damping_centres_t) :: centres
      integer :: k
      centres%atoms = atoms
      allocate (centres%points(3, size(atoms, 2)))
      do k = 1, size(atoms, 2)
         centres%points(:, k) = r(:, atoms(1, k))
         if (atoms(2, k) > 0) centres%points(:, k) = 0.5_dp*(centres%points(:, k) + r(:, atoms(2, k)))
      end do
   end function centres_at

   subroutine case_density(ref, b, density, error)
      !! The basis, unpruned (the reference's contractions are the file's own columns), and 2 C C^T with the lexicographic
      !! orbitals put in this build's component order
      type(case_t), intent(in) :: ref
      type(trc_basis_t), intent(out) :: b
      real(dp), allocatable, intent(out) :: density(:, :)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: cocc(:, :)
      integer, allocatable :: l2b(:), b2l(:)
      call trc_basis_from_json("basis_sets/"//trim(ref%basis)//".json", size(ref%z), ref%z, ref%r, b, err, &
                               overrides=trc_basis_json_overrides(prune=.false.))
      call check(error,.not. err%has_error(), "basis: "//err%get_message())
      if (allocated(error)) return
      call check(error, b%nao, size(ref%cocc, 1), "number of Cartesian functions")
      if (allocated(error)) return
      allocate (l2b(b%nao), b2l(b%nao))
      call cart_perm_build_ao(b%nshell, b%sh_l, b%sh_ao, b%nao, l2b, b2l)
      cocc = ref%cocc(b2l, :)
      density = 2.0_dp*matmul(cocc, transpose(cocc))
   end subroutine case_density

   subroutine show(what, x)
      use, intrinsic :: iso_fortran_env, only: output_unit
      character(len=*), intent(in) :: what
      real(dp), intent(in) :: x
      write (output_unit, "(a)") "  "//what//":"//to_text(x)
   end subroutine show

   function to_text(x) result(s)
      real(dp), intent(in) :: x
      character(len=12) :: s
      write (s, "(es12.3)") x
   end function to_text

end module check_esp_damping_suite

program check_esp_damping
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use check_esp_damping_suite, only: collect_esp_damping_tests
   implicit none
   type(testsuite_type), allocatable :: testsuites(:)
   integer :: stat
   stat = 0
   testsuites = [new_testsuite("esp_damping", collect_esp_damping_tests)]
   call run_testsuite(testsuites(1)%collect, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0,a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_esp_damping
