module check_dma_suite
   !!
   !! The distributed multipoles (trc_dma.F90) at fixed densities, no SCF:
   !!
   !!  * against pyscf (test/pyscf_refs/dma.ref, `generate.py dma`), site by
   !!    site, charge to octupole: water in 6-31G* and cc-pVTZ (f functions),
   !!    turned out of every coordinate plane, and benzene in STO-3G, where
   !!    product centres tie between two, three and six points;
   !!  * the sum rule: the sites moved to one origin and added give the
   !!    molecule's own moments, also pyscf's;
   !!  * a tie worked by hand, with points just inside and just outside the
   !!    tolerance;
   !!  * translation changes nothing and rotation turns the tensors, f included;
   !!  * with a `diffuse_switch` (trc_dma_grid.F90): against pyscf
   !!    (dma_split.ref) on the same grid to round-off and on a much finer one,
   !!    f functions and doubly diffuse ones, whole and one point at a time;
   !!  * bond perception, and every refusal.
   !!
   !! The sum rule alone would pass a wrong distribution, and the total alone a
   !! transposed component, so neither replaces the site values.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_basis_json, only: trc_basis_from_json, trc_basis_json_overrides
   use trc_basis_types, only: trc_basis_t
   use trc_cart_perm, only: cart_perm_build_ao, cart_perm_powers
   use trc_constants, only: PI
   use trc_device_memory, only: device_memory_set_cap
   use trc_dma, only: trc_dma_sites_t, trc_dma_t, trc_dma_sites, trc_dma_multipoles
   use trc_error, only: error_t
   use trc_step_table, only: step_table_t
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_str, ref_read_vector, ref_read_matrix
   implicit none
   private
   public :: collect_dma_tests

   integer, parameter :: N_MOMENT = 20
   real(dp), parameter :: SITE_TOL = 1.0e-12_dp
      !! Every component of every site against pyscf's, a.u. The same density on both sides, so only round-off is left.
      !! Measured worst (gfortran 15): 4.4e-15 (benzene); the margin is for
      !! other compilers and the device's order of summation.
   real(dp), parameter :: TOTAL_TOL = 1.0e-11_dp
      !! The recomposed totals, whose terms reach q d^3 with d about 6 Bohr. Measured worst: 3.4e-13 (benzene).
   real(dp), parameter :: COVARIANCE_TOL = 1.0e-12_dp
      !! The moved and the turned molecule. Measured worst: 5.0e-15.
   real(dp), parameter :: CLOSED_FORM_TOL = 1.0e-13_dp
      !! The tie worked by hand, numbers below 4. Measured worst below 1e-15.
   real(dp), parameter :: SPLIT_TOL = 1.0e-10_dp
      !! The split multipoles against pyscf's on the same grid.
   real(dp), parameter :: FINE_TOL = 2.0e-3_dp
      !! The same against 120 x 974 points: the quadrature error, largest for an octupole of the doubly diffuse basis
      !! (1.6e-3 in `generate.py`), 2.3e-6 in cc-pVTZ.
   real(dp), parameter :: POINT_TOL = 1.0e-13_dp
      !! Bohr: the points are copies and plain means of the coordinates in the reference.

   type :: case_t
      character(len=32) :: name = "", basis = ""
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :), cocc(:, :), points(:, :), site(:, :), total(:)
      real(dp) :: origin(3) = 0.0_dp
      real(dp) :: switch = 0.0_dp
      real(dp), allocatable :: fine(:, :)
   end type case_t

contains

   subroutine collect_dma_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("water/6-31G* matches pyscf at every site", test_water), &
                  new_unittest("water/cc-pVTZ (f) matches pyscf at every site", test_water_f), &
                  new_unittest("benzene/STO-3G (six-fold ties) matches pyscf at every site", test_benzene), &
                  new_unittest("ties share equally, within the tolerance only", test_tie), &
                  new_unittest("translation leaves every multipole alone", test_translation), &
                  new_unittest("rotation turns every multipole, f included", test_rotation), &
                  new_unittest("split, water/d-aug-cc-pVDZ matches pyscf", test_split_diffuse), &
                  new_unittest("split, water/cc-pVTZ (f on the grid) matches pyscf", test_split_f), &
                  new_unittest("split, one point at a time as all at once", test_split_blocks), &
                  new_unittest("the caller's step table accumulates", test_steps), &
                  new_unittest("what is not covered is refused by name", test_refused) &
                  ]
   end subroutine collect_dma_tests

   subroutine test_water(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(1, error)
   end subroutine test_water

   subroutine test_water_f(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(2, error)
   end subroutine test_water_f

   subroutine test_benzene(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(3, error)
   end subroutine test_benzene

   subroutine compare_case(ic, error)
      !! Points, site multipoles and recomposed totals of case `ic` of dma.ref
      integer, intent(in) :: ic
      type(error_type), allocatable, intent(out) :: error

      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(trc_dma_sites_t) :: sites
      type(trc_dma_t) :: m
      type(error_t) :: err
      real(dp), allocatable :: density(:, :), all_moments(:, :)
      real(dp) :: worst
      integer :: at(2), n_atom

      call read_case(ic, ref)
      call case_density(ref, ref%r, b, density, error)
      if (allocated(error)) return

      call trc_dma_sites(b, sites, err)
      call check(error,.not. err%has_error(), trim(ref%name)//": "//err%get_message())
      if (allocated(error)) return
      n_atom = size(ref%z)
      call check(error, size(sites%points, 2), size(ref%points, 2), trim(ref%name)//": number of expansion points")
      if (allocated(error)) return
      call check(error, maxval(abs(sites%points - ref%points)) < POINT_TOL, trim(ref%name)//": a point is misplaced")
      if (allocated(error)) return
      call check(error, all(sites%nuclear(:n_atom) == real(ref%z, dp)) .and. all(sites%nuclear(n_atom + 1:) == 0.0_dp), &
                 trim(ref%name)//": nuclear charges")
      if (allocated(error)) return
      call check(error, all(sites%atoms(2, :n_atom) == 0) .and. all(sites%atoms(1, n_atom + 1:) > sites%atoms(2, n_atom + 1:)) &
                 .and. all(sites%atoms(2, n_atom + 1:) > 0), trim(ref%name)//": the atoms behind the points")
      if (allocated(error)) return

      call trc_dma_multipoles(b, density, sites, m, err)
      call check(error,.not. err%has_error(), trim(ref%name)//": "//err%get_message())
      if (allocated(error)) return
      all_moments = packed(m)
      worst = maxval(abs(all_moments - ref%site))
      at = maxloc(abs(all_moments - ref%site))
      call show(trim(ref%name)//" site", worst)
      call check(error, worst < SITE_TOL, trim(ref%name)//": component "//to_string(at(1))//" at point "// &
                 to_string(at(2))//" is off by "//to_text(worst))
      if (allocated(error)) return
      worst = maxval(abs(recomposed(sites%points, all_moments, ref%origin) - ref%total))
      call show(trim(ref%name)//" total", worst)
      call check(error, worst < TOTAL_TOL, trim(ref%name)//": the recomposed molecular moments are off by "//to_text(worst))
   end subroutine compare_case

   subroutine test_split_diffuse(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_split(1, error)
   end subroutine test_split_diffuse

   subroutine test_split_f(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_split(2, error)
   end subroutine test_split_f

   subroutine compare_split(ic, error)
      !! Site multipoles and recomposed totals of case `ic` of dma_split.ref
      integer, intent(in) :: ic
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(trc_dma_sites_t) :: sites
      type(trc_dma_t) :: m
      type(error_t) :: err
      real(dp), allocatable :: density(:, :), all_moments(:, :)
      real(dp) :: worst

      call read_case(ic, ref, split=.true.)
      call case_density(ref, ref%r, b, density, error)
      if (allocated(error)) return
      call trc_dma_sites(b, sites, err)
      call trc_dma_multipoles(b, density, sites, m, err, diffuse_switch=ref%switch)
      call check(error,.not. err%has_error(), trim(ref%name)//": "//err%get_message())
      if (allocated(error)) return
      all_moments = packed(m)
      worst = maxval(abs(all_moments - ref%site))
      call show(trim(ref%name)//" split site", worst)
      call check(error, worst < SPLIT_TOL, trim(ref%name)//": a split multipole is off by "//to_text(worst))
      if (allocated(error)) return
      worst = maxval(abs(recomposed(sites%points, all_moments, ref%origin) - ref%total))
      call show(trim(ref%name)//" split total", worst)
      call check(error, worst < TOTAL_TOL, trim(ref%name)//": the recomposed molecular moments are off by "//to_text(worst))
      if (allocated(error)) return
      worst = maxval(abs(all_moments - ref%fine))
      call show(trim(ref%name)//" split, finer grid", worst)
      call check(error, worst < FINE_TOL, trim(ref%name)//": the grid's error is "//to_text(worst))
   end subroutine compare_split

   subroutine test_split_blocks(error)
      !! With memory for one expansion point's grid only, and with too little for that
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(trc_dma_sites_t) :: sites
      type(trc_dma_t) :: whole, blocks
      type(error_t) :: err
      real(dp), allocatable :: density(:, :)
      integer(int64), parameter :: ONE_POINT = 16000000_int64, TOO_LITTLE = 2000000_int64
      real(dp) :: worst

      call read_case(1, ref, split=.true.)
      call case_density(ref, ref%r, b, density, error)
      if (allocated(error)) return
      call trc_dma_sites(b, sites, err)
      call trc_dma_multipoles(b, density, sites, whole, err, diffuse_switch=ref%switch)
      call device_memory_set_cap(ONE_POINT)
      call trc_dma_multipoles(b, density, sites, blocks, err, diffuse_switch=ref%switch)
      call device_memory_set_cap(0_int64)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      worst = maxval(abs(packed(whole) - packed(blocks)))
      call show("blocks", worst)
      call check(error, worst < SITE_TOL, "one point at a time differs by "//to_text(worst))
      if (allocated(error)) return
      call device_memory_set_cap(TOO_LITTLE)
      call trc_dma_multipoles(b, density, sites, blocks, err, diffuse_switch=ref%switch)
      call device_memory_set_cap(0_int64)
      call expect(err, "one point's grid", "too little memory", error)
   end subroutine test_split_blocks

   subroutine test_tie(error)
      !! One s Gaussian on the origin with one electron in it. Points at squared distances 4, 4, 4 + 0.5e-6 and
      !! 4 + 2e-6 Bohr^2: the first three tie and take a third each, the fourth is outside the tolerance.
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      type(trc_dma_sites_t) :: sites
      type(trc_dma_t) :: m
      type(error_t) :: err
      real(dp), parameter :: ALPHA = 0.8_dp
      real(dp), parameter :: THIRD = 1.0_dp/3.0_dp
      real(dp) :: norm2_s

      ! basis_build folds common_fac_sp = 1/sqrt(4 pi) in, so <s|s> = (pi/2a)^(3/2)/(4 pi).
      norm2_s = (PI/(2.0_dp*ALPHA))**1.5_dp/(4.0_dp*PI)
      call b%build(1, [0], [1], reshape([ALPHA], [1, 1]), reshape([1.0_dp], [1, 1]), reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
                   1, [1.0_dp], reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), 1)
      allocate (sites%points(3, 4), sites%nuclear(4))
      sites%points = 0.0_dp
      sites%nuclear = 0.0_dp
      sites%points(1, 1) = 2.0_dp
      sites%points(2, 2) = -2.0_dp
      sites%points(3, 3) = sqrt(4.0_dp + 0.5e-6_dp)
      sites%points(1, 4) = -sqrt(4.0_dp + 2.0e-6_dp)
      call trc_dma_multipoles(b, reshape([1.0_dp/norm2_s], [1, 1]), sites, m, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(m%electronic - [-THIRD, -THIRD, -THIRD, 0.0_dp])) < CLOSED_FORM_TOL, "charge shares: "// &
                 to_text(m%electronic(1))//to_text(m%electronic(2))//to_text(m%electronic(3))//to_text(m%electronic(4)))
      if (allocated(error)) return
      ! <x> about (2,0,0) is -2, <xx> is 4 + 1/(4a), <xxx> is -8 - 6/(4a); the electron's sign and the share on top
      call check(error, m%dipole(1, 1), 2.0_dp*THIRD, thr=CLOSED_FORM_TOL)
      if (allocated(error)) return
      call check(error, m%quadrupole(1, 1), -THIRD*(4.0_dp + 0.25_dp/ALPHA), thr=CLOSED_FORM_TOL)
      if (allocated(error)) return
      call check(error, m%octupole(1, 1), THIRD*(8.0_dp + 1.5_dp/ALPHA), thr=CLOSED_FORM_TOL)
   end subroutine test_tie

   subroutine test_translation(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: SHIFT(3) = [3.1_dp, -7.7_dp, 12.9_dp]
      real(dp), parameter :: IDENTITY(3, 3) = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], &
                                                      [3, 3])
      call compare_moved(3, IDENTITY, SHIFT, error)
      if (allocated(error)) return
      call compare_moved(2, IDENTITY, SHIFT, error)
   end subroutine test_translation

   subroutine test_rotation(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: about_z(3, 3), about_x(3, 3)
      real(dp), parameter :: A = 0.7_dp, C = -1.9_dp
      about_z = reshape([cos(A), sin(A), 0.0_dp, -sin(A), cos(A), 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      about_x = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, cos(C), sin(C), 0.0_dp, -sin(C), cos(C)], [3, 3])
      call compare_moved(2, matmul(about_x, about_z), [0.0_dp, 0.0_dp, 0.0_dp], error)
      if (allocated(error)) return
      ! Benzene keeps its ties when turned: their distances agree to round-off, far inside the tolerance.
      call compare_moved(3, matmul(about_x, about_z), [0.0_dp, 0.0_dp, 0.0_dp], error)
   end subroutine test_rotation

   subroutine compare_moved(ic, rot, shift, error)
      !! Case `ic` as it is and moved (r -> rot r + shift, the density turned with it)
      integer, intent(in) :: ic
      real(dp), intent(in) :: rot(3, 3), shift(3)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b, b_moved
      type(trc_dma_sites_t) :: sites, sites_moved
      type(trc_dma_t) :: m, m_moved
      type(error_t) :: err
      real(dp), allocatable :: density(:, :), turned(:, :), unused(:, :), t(:, :), r_moved(:, :)
      real(dp) :: worst

      call read_case(ic, ref)
      call case_density(ref, ref%r, b, density, error)
      if (allocated(error)) return
      r_moved = matmul(rot, ref%r) + spread(shift, 2, size(ref%z))
      call case_density(ref, r_moved, b_moved, unused, error)
      if (allocated(error)) return
      call ao_rotation(b, rot, t)
      turned = matmul(t, matmul(density, transpose(t)))

      call trc_dma_sites(b, sites, err)
      call trc_dma_multipoles(b, density, sites, m, err)
      call trc_dma_sites(b_moved, sites_moved, err)
      call trc_dma_multipoles(b_moved, turned, sites_moved, m_moved, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      worst = maxval(abs(packed(m_moved) - rotated(rot, packed(m))))
      call show(trim(ref%name)//" moved", worst)
      call check(error, worst < COVARIANCE_TOL, trim(ref%name)//": a multipole of the moved molecule is off by "// &
                 to_text(worst))
   end subroutine compare_moved

   subroutine test_steps(error)
      !! Two calls into one table: the steps are named and their times add up
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b
      type(trc_dma_sites_t) :: sites
      type(trc_dma_t) :: m
      type(step_table_t) :: steps
      type(error_t) :: err
      real(dp), allocatable :: density(:, :)
      real(dp) :: first
      call read_case(1, ref)
      call case_density(ref, ref%r, b, density, error)
      if (allocated(error)) return
      call trc_dma_sites(b, sites, err)
      call trc_dma_multipoles(b, density, sites, m, err, steps=steps)
      call check(error, steps%n == 6 .and. all(steps%t >= 0.0_dp), "the table was not set up")
      if (allocated(error)) return
      first = steps%t(3)
      call check(error, first > 0.0_dp, "the kernel took no time")
      if (allocated(error)) return
      call trc_dma_multipoles(b, density, sites, m, err, steps=steps)
      call check(error, steps%t(3) > first, "the second call did not add to the table")
   end subroutine test_steps

   subroutine test_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: ref
      type(trc_basis_t) :: b, bad
      type(trc_dma_sites_t) :: sites, unset
      type(trc_dma_t) :: m
      type(error_t) :: err
      real(dp), allocatable :: density(:, :)
      real(dp), parameter :: ONE(1, 1) = 1.0_dp, ORIGIN(3, 1) = 0.0_dp

      call read_case(1, ref)
      call case_density(ref, ref%r, b, density, error)
      if (allocated(error)) return
      call trc_dma_sites(b, sites, err)

      call trc_dma_multipoles(b, density(:18, :18), sites, m, err)
      call expect(err, "Cartesian functions", "a density of the wrong size", error)
      if (allocated(error)) return
      call trc_dma_multipoles(b, density, sites, m, err, diffuse_switch=-0.1_dp)
      call expect(err, "diffuse_switch", "a negative switch", error)
      if (allocated(error)) return
      call trc_dma_multipoles(b, density, unset, m, err)
      call expect(err, "expansion points are not set", "no points", error)
      if (allocated(error)) return
      sites%points(2, 1) = sqrt(-abs(sites%points(2, 1)) - 1.0_dp)
      call trc_dma_multipoles(b, density, sites, m, err)
      call expect(err, "not a finite number", "a NaN point", error)
      if (allocated(error)) return

      ! One g shell on helium
      call bad%build(1, [4], [1], ONE, ONE, ORIGIN, 1, [2.0_dp], ORIGIN, 1)
      call trc_dma_sites(bad, unset, err)
      call trc_dma_multipoles(bad, spread(spread(1.0_dp, 1, 15), 2, 15), unset, m, err)
      call expect(err, "l = 4", "a g shell", error)
      if (allocated(error)) return
      call bad%build(1, [0], [1], ONE, ONE, ORIGIN, 1, [37.0_dp], ORIGIN, 1)
      call trc_dma_sites(bad, unset, err)
      call expect(err, "element 37", "rubidium", error)
      if (allocated(error)) return
      call bad%build(1, [0], [1], ONE, ONE, ORIGIN, 1, [0.0_dp], ORIGIN, 1, at_elem=[1])
      call trc_dma_sites(bad, unset, err)
      call expect(err, "ghost", "a ghost", error)
   end subroutine test_refused

   subroutine expect(err, text, what, error)
      !! `err` is set, says `text`, and is cleared for the next refusal
      type(error_t), intent(inout) :: err
      character(len=*), intent(in) :: text, what
      type(error_type), allocatable, intent(out) :: error
      call check(error, err%has_error(), what//" was accepted")
      if (allocated(error)) return
      call check(error, index(err%get_message(), text) > 0, what//": the message is "//err%get_message())
      call err%clear()
   end subroutine expect

   subroutine read_case(ic, ref, split)
      !! Case `ic` of dma.ref, or of dma_split.ref; the ones before it are read past
      integer, intent(in) :: ic
      type(case_t), intent(out) :: ref
      logical, intent(in), optional :: split
      logical :: from_split
      real(dp), allocatable :: z(:)
      character(len=8) :: tag
      integer :: u, k, ncase, nat, nao, nocc, npts

      from_split = .false.
      if (present(split)) from_split = split
      call ref_require(merge("dma_split.ref", "dma.ref      ", from_split), u)
      call ref_read_int(u, "NCASE", ncase)
      call ref_read_vector(u, "TOTAL_ORIGIN", 3, ref%origin)
      do k = 1, min(ic, ncase)
         tag = "_"//to_string(k)
         call ref_read_str(u, "NAME"//trim(tag), ref%name)
         call ref_read_str(u, "BASIS"//trim(tag), ref%basis)
         if (from_split) call ref_read_real(u, "SWITCH"//trim(tag), ref%switch)
         call ref_read_int(u, "NATM"//trim(tag), nat)
         if (allocated(z)) deallocate (z, ref%r, ref%cocc, ref%points, ref%site, ref%total)
         if (allocated(ref%fine)) deallocate (ref%fine)
         allocate (z(nat), ref%r(3, nat))
         call ref_read_vector(u, "Z"//trim(tag), nat, z)
         call ref_read_matrix(u, "R"//trim(tag), 3, nat, ref%r)
         call ref_read_int(u, "NAO"//trim(tag), nao)
         call ref_read_int(u, "NOCC"//trim(tag), nocc)
         allocate (ref%cocc(nao, nocc))
         call ref_read_matrix(u, "COCC"//trim(tag), nao, nocc, ref%cocc)
         call ref_read_int(u, "NPTS"//trim(tag), npts)
         allocate (ref%points(3, npts), ref%site(N_MOMENT, npts), ref%total(N_MOMENT))
         call ref_read_matrix(u, "POINTS"//trim(tag), 3, npts, ref%points)
         call ref_read_matrix(u, "SITE"//trim(tag), N_MOMENT, npts, ref%site)
         if (from_split) then
            allocate (ref%fine(N_MOMENT, npts))
            call ref_read_matrix(u, "FINE"//trim(tag), N_MOMENT, npts, ref%fine)
         end if
         call ref_read_vector(u, "TOTAL"//trim(tag), N_MOMENT, ref%total)
      end do
      ref%z = nint(z)
      call ref_close(u)
   end subroutine read_case

   subroutine case_density(ref, r, b, density, error)
      !! The case's basis at the positions `r`, unpruned (the reference's contractions are the file's own columns), and
      !! 2 C C^T with the lexicographic orbitals put in this build's component order
      type(case_t), intent(in) :: ref
      real(dp), intent(in) :: r(:, :)
      type(trc_basis_t), intent(out) :: b
      real(dp), allocatable, intent(out) :: density(:, :)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: cocc(:, :)
      integer, allocatable :: l2b(:), b2l(:)
      call trc_basis_from_json("basis_sets/"//trim(ref%basis)//".json", size(ref%z), ref%z, r, b, err, &
                               overrides=trc_basis_json_overrides(prune=.false.))
      call check(error,.not. err%has_error(), "basis: "//err%get_message())
      if (allocated(error)) return
      call check(error, b%nao, size(ref%cocc, 1), trim(ref%name)//": number of Cartesian functions")
      if (allocated(error)) return
      allocate (l2b(b%nao), b2l(b%nao))
      call cart_perm_build_ao(b%nshell, b%sh_l, b%sh_ao, b%nao, l2b, b2l)
      cocc = ref%cocc(b2l, :)
      density = 2.0_dp*matmul(cocc, transpose(cocc))
   end subroutine case_density

   subroutine ao_rotation(b, rot, t)
      !! The Cartesian functions of the turned molecule: chi_p(rot^T r) = sum_q t(q, p) chi_q(r). Each power of x, y or z
      !! becomes a sum of the three new axes; the product is expanded over all 3^l choices. Every component of a shell
      !! carries the same constant, so no norm enters.
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in) :: rot(3, 3)
      real(dp), allocatable, intent(out) :: t(:, :)
      real(dp) :: weight
      integer :: ish, l, n, p, q, f, choice, rest, axis, new_axis
      integer :: pw(3), qw(3), made(3), axes(3)

      allocate (t(b%nao, b%nao))
      t = 0.0_dp
      do ish = 1, b%nshell
         l = b%sh_l(ish)
         n = (l + 1)*(l + 2)/2
         do p = 0, n - 1
            call cart_perm_powers(l, p, pw(1), pw(2), pw(3))
            f = 0
            do axis = 1, 3
               axes(f + 1:f + pw(axis)) = axis
               f = f + pw(axis)
            end do
            do choice = 0, 3**l - 1
               rest = choice
               weight = 1.0_dp
               made = 0
               do f = 1, l
                  new_axis = mod(rest, 3) + 1
                  rest = rest/3
                  made(new_axis) = made(new_axis) + 1
                  weight = weight*rot(new_axis, axes(f))
               end do
               do q = 0, n - 1
                  call cart_perm_powers(l, q, qw(1), qw(2), qw(3))
                  if (all(qw == made)) t(b%sh_ao(ish) + q, b%sh_ao(ish) + p) = t(b%sh_ao(ish) + q, b%sh_ao(ish) + p) + weight
               end do
            end do
         end do
      end do
   end subroutine ao_rotation

   function packed(m) result(a)
      !! The four blocks as one (20, n) array in the module's order
      type(trc_dma_t), intent(in) :: m
      real(dp), allocatable :: a(:, :)
      allocate (a(N_MOMENT, size(m%electronic)))
      a(1, :) = m%electronic
      a(2:4, :) = m%dipole
      a(5:10, :) = m%quadrupole
      a(11:20, :) = m%octupole
   end function packed

   subroutine unpack_tensors(v, q, d, s, o)
      !! One point's 20 numbers as the charge, vector and full symmetric tensors
      real(dp), intent(in) :: v(N_MOMENT)
      real(dp), intent(out) :: q, d(3), s(3, 3), o(3, 3, 3)
      integer, parameter :: S_AT(3, 3) = reshape([1, 4, 5, 4, 2, 6, 5, 6, 3], [3, 3])
      integer, parameter :: O_AT(3, 3, 3) = reshape([1, 4, 5, 4, 6, 10, 5, 10, 8, &
                                                     4, 6, 10, 6, 2, 7, 10, 7, 9, &
                                                     5, 10, 8, 10, 7, 9, 8, 9, 3], [3, 3, 3])
      integer :: i, j, k
      q = v(1)
      d = v(2:4)
      do k = 1, 3
         do j = 1, 3
            s(j, k) = v(4 + S_AT(j, k))
            do i = 1, 3
               o(i, j, k) = v(10 + O_AT(i, j, k))
            end do
         end do
      end do
   end subroutine unpack_tensors

   pure function pack_tensors(q, d, s, o) result(v)
      real(dp), intent(in) :: q, d(3), s(3, 3), o(3, 3, 3)
      real(dp) :: v(N_MOMENT)
      v = [q, d, s(1, 1), s(2, 2), s(3, 3), s(1, 2), s(1, 3), s(2, 3), &
           o(1, 1, 1), o(2, 2, 2), o(3, 3, 3), o(1, 1, 2), o(1, 1, 3), o(1, 2, 2), o(2, 2, 3), o(1, 3, 3), o(2, 3, 3), o(1, 2, 3)]
   end function pack_tensors

   function rotated(rot, a) result(b)
      real(dp), intent(in) :: rot(3, 3), a(:, :)
      real(dp), allocatable :: b(:, :)
      real(dp) :: q, d(3), s(3, 3), o(3, 3, 3), o2(3, 3, 3)
      integer :: n, i, j, k, i2, j2, k2
      allocate (b, mold=a)
      do n = 1, size(a, 2)
         call unpack_tensors(a(:, n), q, d, s, o)
         o2 = 0.0_dp
         ! Plain loops: a do concurrent here would be a device kernel in a GPU build.
         do k2 = 1, 3
            do j2 = 1, 3
               do i2 = 1, 3
                  do k = 1, 3
                     do j = 1, 3
                        do i = 1, 3
                           o2(i, j, k) = o2(i, j, k) + rot(i, i2)*rot(j, j2)*rot(k, k2)*o(i2, j2, k2)
                        end do
                     end do
                  end do
               end do
            end do
         end do
         b(:, n) = pack_tensors(q, matmul(rot, d), matmul(rot, matmul(s, transpose(rot))), o2)
      end do
   end function rotated

   function recomposed(points, a, origin) result(v)
      !! Every point's moments moved to `origin` and added
      real(dp), intent(in) :: points(:, :), a(:, :), origin(3)
      real(dp) :: v(N_MOMENT)
      real(dp) :: q, d(3), s(3, 3), o(3, 3, 3), r(3), s2(3, 3), o2(3, 3, 3)
      integer :: n, i, j, k
      v = 0.0_dp
      do n = 1, size(a, 2)
         call unpack_tensors(a(:, n), q, d, s, o)
         r = points(:, n) - origin
         do k = 1, 3
            do j = 1, 3
               s2(j, k) = s(j, k) + d(j)*r(k) + r(j)*d(k) + q*r(j)*r(k)
               do i = 1, 3
                  o2(i, j, k) = o(i, j, k) + s(i, j)*r(k) + s(i, k)*r(j) + s(j, k)*r(i) &
                                + d(i)*r(j)*r(k) + d(j)*r(i)*r(k) + d(k)*r(i)*r(j) + q*r(i)*r(j)*r(k)
               end do
            end do
         end do
         v = v + pack_tensors(q, d + q*r, s2, o2)
      end do
   end function recomposed

   subroutine show(what, x)
      use, intrinsic :: iso_fortran_env, only: output_unit
      character(len=*), intent(in) :: what
      real(dp), intent(in) :: x
      write (output_unit, "(a)") "  "//what//": worst difference"//to_text(x)
   end subroutine show

   function to_text(x) result(s)
      real(dp), intent(in) :: x
      character(len=12) :: s
      write (s, "(es12.3)") x
   end function to_text

end module check_dma_suite

program check_dma
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use check_dma_suite, only: collect_dma_tests
   implicit none
   type(testsuite_type), allocatable :: testsuites(:)
   integer :: stat
   stat = 0
   testsuites = [new_testsuite("dma", collect_dma_tests)]
   call run_testsuite(testsuites(1)%collect, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0,a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_dma
