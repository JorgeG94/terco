!
! Stone's distributed multipole analysis: charge to octupole of a molecular
! density at every atom and bond midpoint.
!
! The expansion points, the nearest-point rule, its tie tolerance and the
! component order are metalquicha's (mqc_czt_dma, MIT), which follows GAMESS's
! MAKEFP. The integrals and the launch are terco's own: metalquicha stores the
! density in the primitive basis, an owner table and 39 moment matrices per
! point; here one launch over shell pairs contracts each primitive pair's
! moments with the density where they are made.
#include "inc/trc_dc_index.inc"

module trc_dma
   !! Distributed multipoles (Stone, Chem. Phys. Lett. 83, 233 (1981)) in the form an effective fragment potential
   !! stores them.
   !!
   !! **The partition.** The product of two primitive Gaussians is a Gaussian at P = (a A + b B)/(a + b). All of that
   !! product's density goes to the expansion point nearest P; points whose squared distance to P is within
   !! TIE_TOLERANCE of the smallest share it equally. The two exponents decide P, so one contracted shell pair can feed
   !! several points and the rule cannot be applied to shell pairs.
   !!
   !! That rule fails with diffuse functions. `diffuse_switch` takes the diffuse pairs out of it and gives them to
   !! `trc_dma_grid`, whose header says why and how; without it the multipoles are GAMESS's.
   !!
   !! **What is returned**, per point C, in atomic units with r relative to C:
   !!
   !!  * `electronic` = -N_C and `nuclear` = the charge the point carries, kept apart;
   !!  * `dipole`, `quadrupole`, `octupole` = -<r_i>, -<r_i r_j>, -<r_i r_j r_k>: the ELECTRONS' part only (a nucleus sits
   !!    on its own point and has none), raw Cartesian moments, not traceless.
   !!
   !! Component order: X Y Z; XX YY ZZ XY XZ YZ; XXX YYY ZZZ XXY XXZ XYY YYZ XZZ YZZ XYZ. This is the order and the sign of
   !! a `.efp` file's MONOPOLES, DIPOLES, QUADRUPOLES and OCTUPOLES.
   !!
   !! **Launch and ownership.** One `do concurrent` over the shell pairs, the heaviest first so that neighbouring threads
   !! do equal work. Each item keeps the point it is adding to in 20 private numbers and flushes them, one atomic per
   !! element, when the point changes. The target is one of N_LANE copies of the result, which the host adds up: a small
   !! molecule has thousands of pairs and a handful of points, and the copies spread that contention.
   !!
   !! **Memory.** With n = nao, k = number of points and m = number of shell pairs kept, the device holds
   !! 8 n^2 + 8 (20 N_LANE + 3) k + 8 m bytes and the basis: 36 MB + 3 MB + at most 4 MB for 250 atoms in 6-31G(d)
   !! (n = 2125, k = 500, m <= 5e5), 0.38 GB for the same atoms with n = 6875. The nearest point is found inside the
   !! item; a table of owners would take 4 k (primitive shells)^2 bytes, 18 GB at that size.
   !!
   !! **Timing.** Every call logs one line at the performance level with its steps in milliseconds. A caller that runs
   !! many fragments passes one `step_table_t` to all the calls and prints the sums with its `report`. In a TERCO_NVTX
   !! build the same steps are ranges ("dma: kernel", ...).
   use pic_types, only: dp, int64, int_index
   use pic_format, only: to_string_fixed
   use pic_logger, only: logger => global_logger
   use pic_profiler, only: profiler_start, profiler_stop
   use pic_sorting, only: sort_index
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t
   use trc_constants, only: BOHR_TO_ANGSTROM, PI
   use trc_device_memory, only: device_memory_fits
   use trc_dma_grid, only: dma_grid_moments, dma_grid_component_powers, DMA_LMAX, N_MOMENT, N_POWER, SHARE_POWER, LN2
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_step_table, only: step_table_t
   implicit none
   private

   public :: trc_dma_sites_t, trc_dma_t
   public :: trc_dma_sites, trc_dma_multipoles
   public :: DMA_LMAX, N_QUADRUPOLE, N_OCTUPOLE, DMA_DIFFUSE_SWITCH

   ! DMA_LMAX does not depend on TERCO_LMAX: the item is one generic routine. It is metalquicha's ceiling too, and the
   ! highest l checked against a reference.
   integer, parameter :: N_DIPOLE = 3
   integer, parameter :: N_QUADRUPOLE = 6
   integer, parameter :: N_OCTUPOLE = 10
   integer, parameter :: MAX_ORDER = 3
      !! Highest moment order, the octupole

   real(dp), parameter :: DMA_DIFFUSE_SWITCH = 0.35_dp
      !! 1/Bohr^2, the `diffuse_switch` to use with diffuse functions: the exponent sum at which a primitive pair is half
      !! on the grid. `trc_dma_grid` has the measurement.

   integer, parameter :: N_LANE = 32
      !! Copies of the result the items spread their atomics over, as the one-electron gradient's

   real(dp), parameter :: TIE_TOLERANCE = 1.0e-6_dp
      !! Bohr^2. Two points tie when their squared distances to a product centre agree to this: GAMESS's value, and
      !! metalquicha's. It is part of the definition of the multipoles, not a numerical tolerance.

   real(dp), parameter :: EXPONENT_CUT = 60.0_dp
      !! A primitive pair is dropped when a b/(a + b) R_AB^2 exceeds this, a prefactor below 9e-27. What multiplies it (two
      !! contraction coefficients, a density element, (pi/p)^1.5 and a polynomial in the distances) would have to reach
      !! 1e16 to show in the ten decimals a potential is written with.

   integer, parameter :: MAX_Z = 36
   real(dp), parameter :: COVALENT_RADII_ANGSTROM(MAX_Z) = [ &
                          0.32_dp, 0.93_dp, &                                                        ! H  He
                          1.23_dp, 0.90_dp, 0.82_dp, 0.77_dp, 0.75_dp, 0.73_dp, 0.72_dp, 0.71_dp, &  ! Li..Ne
                          1.54_dp, 1.36_dp, 1.18_dp, 1.11_dp, 1.06_dp, 1.02_dp, 0.99_dp, 0.98_dp, &  ! Na..Ar
                          2.03_dp, 1.74_dp, 1.44_dp, 1.32_dp, 1.22_dp, 1.18_dp, 1.17_dp, 1.17_dp, &  ! K..Fe
                          1.16_dp, 1.15_dp, 1.17_dp, 1.25_dp, 1.26_dp, 1.22_dp, 1.20_dp, 1.16_dp, &  ! Co..Se
                          1.14_dp, 1.12_dp]                                                          ! Br Kr
      !! J. Emsley, The Elements, 2nd ed. (Oxford, 1991), metalquicha's table. Two atoms are bonded when their distance is
      !! no more than the sum of their radii, which decides where the midpoints are: `trc_covalent_radius` (Cordero) with
      !! its 1.3 scale would give other bonds, and so other multipoles.

   integer, parameter :: ST_SETUP = 1, ST_TO_DEVICE = 2, ST_KERNEL = 3, ST_FROM_DEVICE = 4, ST_HOST = 5, ST_GRID = 6
   integer, parameter :: N_STEP = 6
   character(len=*), parameter :: PREFIX = "dma"
   character(len=*), parameter :: STEP_NAMES(N_STEP) = [character(len=16) :: "setup (host)", "to device", "kernel", &
                                                        "from device", "reduction (host)", "diffuse grid"]

   type :: trc_dma_sites_t
      !! The expansion points. `trc_dma_sites` fills one; a caller with its own points (or its own nuclear charges, for a
      !! cut bond) fills or edits the components.
      real(dp), allocatable :: points(:, :)
         !! (3, n), Bohr
      real(dp), allocatable :: nuclear(:)
         !! (n) nuclear charge at the point: an atom's `at_z`, zero on a midpoint
      integer, allocatable :: atoms(:, :)
         !! (2, n) what the point is: (i, 0) for atom i, (i, j) with i > j for the midpoint of atoms i and j
   end type trc_dma_sites_t

   type :: trc_dma_t
      !! The multipoles, one column per expansion point; see the module's header for signs and component order
      real(dp), allocatable :: electronic(:)
         !! (n), negative
      real(dp), allocatable :: nuclear(:)
         !! (n), copied from the sites
      real(dp), allocatable :: dipole(:, :)
         !! (3, n), e Bohr
      real(dp), allocatable :: quadrupole(:, :)
         !! (6, n), e Bohr^2
      real(dp), allocatable :: octupole(:, :)
         !! (10, n), e Bohr^3
   end type trc_dma_t

contains

   subroutine trc_dma_sites(b, sites, error)
      !! Every atom in input order, then the midpoint of every bond (i, j), i > j, with i the slow index
      type(trc_basis_t), intent(in) :: b
      type(trc_dma_sites_t), intent(out) :: sites
      type(error_t), intent(inout) :: error

      real(dp) :: distance, bond_limit
      integer :: i, j, n, pass

      if (error%has_error()) return
      do i = 1, b%natm
         if (b%at_z(i) == 0.0_dp) then
            call error%set(ERROR_VALIDATION, "distributed multipoles: atom "//to_string(i)//" is a ghost; whether a "// &
                           "ghost has bonds, and so midpoints, is not decided, so ghosts are refused")
            return
         end if
         if (b%at_elem(i) < 1 .or. b%at_elem(i) > MAX_Z) then
            call error%set(ERROR_VALIDATION, "distributed multipoles: no covalent radius for element "// &
                           to_string(b%at_elem(i))//" (the table ends at krypton), so its bonds, and with them the "// &
                           "expansion points, cannot be decided")
            return
         end if
      end do

      do pass = 1, 2
         n = b%natm
         do i = 2, b%natm
            do j = 1, i - 1
               distance = norm2(b%at_r(:, i) - b%at_r(:, j))*BOHR_TO_ANGSTROM
               bond_limit = COVALENT_RADII_ANGSTROM(b%at_elem(i)) + COVALENT_RADII_ANGSTROM(b%at_elem(j))
               if (distance > bond_limit) cycle
               n = n + 1
               if (pass == 2) then
                  sites%points(:, n) = 0.5_dp*(b%at_r(:, i) + b%at_r(:, j))
                  sites%nuclear(n) = 0.0_dp
                  sites%atoms(:, n) = [i, j]
               end if
            end do
         end do
         if (pass == 1) allocate (sites%points(3, n), sites%nuclear(n), sites%atoms(2, n))
      end do
      do i = 1, b%natm
         sites%points(:, i) = b%at_r(:, i)
         sites%nuclear(i) = b%at_z(i)
         sites%atoms(:, i) = [i, 0]
      end do
   end subroutine trc_dma_sites

   subroutine trc_dma_multipoles(b, density, sites, moments, error, steps, diffuse_switch)
      !! The distributed multipoles of `density` at `sites`
      !!
      !! `density` is the total (both spins), symmetric, in terco's CARTESIAN AO space, (nao, nao), as the other analyses
      !! take it. A caller whose SCF ran spherical converts with `trc_sph`'s `sph_sph_to_cart` first. If the caller has it
      !! on the device already, that copy is used and nothing is transferred. `b` may be host-only or on the device.
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in), contiguous :: density(:, :)
      type(trc_dma_sites_t), intent(in) :: sites
      type(trc_dma_t), intent(out) :: moments
      type(error_t), intent(inout) :: error
      type(step_table_t), intent(inout), optional :: steps
         !! Adds this call's times to a table shared by many calls; an empty one is set up here
      real(dp), intent(in), optional :: diffuse_switch
         !! 1/Bohr^2; pairs whose exponents add up to less go to the grid. Absent or 0: none, GAMESS's multipoles.

      type(step_table_t) :: table
      type(timer_type) :: whole, clock
      real(dp), allocatable :: lanes(:, :, :)
      real(dp), allocatable :: grid(:, :)
      real(dp) :: total(N_MOMENT)
      real(dp) :: inverse_switch
      integer(int64) :: n_primitive_pairs
      integer, allocatable :: task_i(:), task_j(:)
      integer :: powers(3, N_POWER)
      integer :: k, n_points, n_task, status

      if (error%has_error()) return
      call check_input(b, density, sites, error)
      inverse_switch = 0.0_dp
      if (present(diffuse_switch)) then
         if (.not. (diffuse_switch >= 0.0_dp .and. diffuse_switch <= huge(1.0_dp))) then
            call error%set(ERROR_VALIDATION, "distributed multipoles: diffuse_switch must be zero or positive")
         else if (diffuse_switch > 0.0_dp) then
            inverse_switch = 1.0_dp/diffuse_switch
         end if
      end if
      if (error%has_error()) return
      call table%init(PREFIX, STEP_NAMES)
      call whole%start()

      call step_on(ST_SETUP, clock)
      n_points = size(sites%points, 2)
      call dma_grid_component_powers(powers)
      call build_tasks(b, task_i, task_j, n_primitive_pairs)
      n_task = size(task_i)
      allocate (lanes(N_MOMENT, n_points, N_LANE), stat=status)
      if (status == 0) lanes = 0.0_dp
      call step_off(table, ST_SETUP, clock)
      if (status /= 0) then
         call error%set(ERROR_VALIDATION, "distributed multipoles: no host memory for the accumulators of "// &
                        to_string(n_points)//" points")
         return
      end if
      if (.not. device_memory_fits(error, "distributed multipoles: this basis", &
                                   device_bytes(b%nao, n_points, n_task))) return

      if (n_task > 0) then
         call dma_launch(n_task, task_i, task_j, b%nshell, b%nao, b%maxnp, b%sh_l, b%sh_np, b%sh_ao, &
                         b%sh_e, b%sh_c, b%sh_r, powers, n_points, sites%points, density, &
                         [1.0_dp, merge(-1.0_dp, 0.0_dp, inverse_switch > 0.0_dp), inverse_switch], lanes, table)
      end if
      if (inverse_switch > 0.0_dp .and. n_task > 0) then
         call step_on(ST_GRID, clock)
         call diffuse_moments(b, density, sites, task_i, task_j, inverse_switch, grid, error)
         call step_off(table, ST_GRID, clock)
         if (error%has_error()) return
         lanes(:, :, 1) = lanes(:, :, 1) + grid
      end if

      call step_on(ST_HOST, clock)
      allocate (moments%electronic(n_points), moments%dipole(N_DIPOLE, n_points))
      allocate (moments%quadrupole(N_QUADRUPOLE, n_points), moments%octupole(N_OCTUPOLE, n_points))
      allocate (moments%nuclear(n_points), source=sites%nuclear)
      do k = 1, n_points
         ! The electron's charge is -1; the lanes hold populations.
         total = -sum(lanes(:, k, :), dim=2)
         moments%electronic(k) = total(1)
         moments%dipole(:, k) = total(2:4)
         moments%quadrupole(:, k) = total(5:10)
         moments%octupole(:, k) = total(11:20)
      end do
      call step_off(table, ST_HOST, clock)

      call report_call(table, whole%get_elapsed_time(), n_points, n_task, n_primitive_pairs)
      if (present(steps)) then
         if (steps%n == 0) call steps%init(PREFIX, STEP_NAMES)
         do k = 1, N_STEP
            call steps%add_time(k, table%t(k))
         end do
      end if
   end subroutine trc_dma_multipoles

   subroutine diffuse_moments(b, density, sites, task_i, task_j, inverse_switch, grid, error)
      !! The diffuse pairs' moments from the grid, with their sums over the molecule put right
      !!
      !! The grid misses the sums by about 1e-5 of an electron, which would leave a neutral molecule charged. The same
      !! launch with one point and the other share gives them exactly.
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in), contiguous :: density(:, :)
      type(trc_dma_sites_t), intent(in) :: sites
      integer, intent(in) :: task_i(:), task_j(:)
      real(dp), intent(in) :: inverse_switch
      real(dp), allocatable, intent(out) :: grid(:, :)
      type(error_t), intent(inout) :: error

      type(trc_linalg_t) :: la
      type(step_table_t) :: unused
      real(dp) :: lanes(N_MOMENT, 1, N_LANE), exact(N_MOMENT), found(N_MOMENT), centre(3)
      integer, parameter :: FIRST(0:MAX_ORDER) = [1, 2, 5, 11], LAST(0:MAX_ORDER) = [1, 4, 10, 20]
      integer :: powers(3, N_POWER)
      integer :: k, n_points, order

      n_points = size(sites%points, 2)
      allocate (grid(N_MOMENT, n_points))
      call la%init(b%nao)
      call dma_grid_moments(b, la, density, sites%points, sites%nuclear, 1.0_dp/inverse_switch, grid, error)
      call la%release()
      if (error%has_error()) return

      call dma_grid_component_powers(powers)
      centre = sum(sites%points, dim=2)/real(n_points, dp)
      lanes = 0.0_dp
      call unused%init(PREFIX, STEP_NAMES)
      call dma_launch(size(task_i), task_i, task_j, b%nshell, b%nao, b%maxnp, b%sh_l, b%sh_np, b%sh_ao, &
                      b%sh_e, b%sh_c, b%sh_r, powers, 1, centre, density, [0.0_dp, 1.0_dp, inverse_switch], lanes, unused)
      exact = sum(lanes(:, 1, :), dim=2)
      ! One order after the other: what is added to the charges changes the total dipole, and so on.
      do order = 0, MAX_ORDER
         found = 0.0_dp
         do k = 1, n_points
            found = found + moved_moments(grid(:, k), sites%points(:, k) - centre)
         end do
         associate (a => FIRST(order), z => LAST(order))
            do k = 1, n_points
               grid(a:z, k) = grid(a:z, k) + (exact(a:z) - found(a:z))/real(n_points, dp)
            end do
         end associate
      end do
   end subroutine diffuse_moments

   pure function moved_moments(m, d) result(moved)
      !! Moments about a point at `d`, taken about the origin instead
      real(dp), intent(in) :: m(N_MOMENT), d(3)
      real(dp) :: moved(N_MOMENT)
      integer, parameter :: PAIR(2, N_QUADRUPOLE) = reshape([1, 1, 2, 2, 3, 3, 1, 2, 1, 3, 2, 3], [2, N_QUADRUPOLE])
      integer, parameter :: TRIPLE(3, N_OCTUPOLE) = reshape([1, 1, 1, 2, 2, 2, 3, 3, 3, 1, 1, 2, 1, 1, 3, 1, 2, 2, &
                                                             2, 2, 3, 1, 3, 3, 2, 3, 3, 1, 2, 3], [3, N_OCTUPOLE])
      real(dp) :: second(3, 3)
      integer :: c, i, j, k
      do c = 1, N_QUADRUPOLE
         second(PAIR(1, c), PAIR(2, c)) = m(4 + c)
         second(PAIR(2, c), PAIR(1, c)) = m(4 + c)
      end do
      moved(1) = m(1)
      moved(2:4) = m(2:4) + m(1)*d
      do c = 1, N_QUADRUPOLE
         i = PAIR(1, c)
         j = PAIR(2, c)
         moved(4 + c) = m(4 + c) + d(i)*m(1 + j) + d(j)*m(1 + i) + d(i)*d(j)*m(1)
      end do
      do c = 1, N_OCTUPOLE
         i = TRIPLE(1, c)
         j = TRIPLE(2, c)
         k = TRIPLE(3, c)
         moved(10 + c) = m(10 + c) + d(i)*second(j, k) + d(j)*second(i, k) + d(k)*second(i, j) + &
                         d(i)*d(j)*m(1 + k) + d(i)*d(k)*m(1 + j) + d(j)*d(k)*m(1 + i) + d(i)*d(j)*d(k)*m(1)
      end do
   end function moved_moments

   subroutine step_on(k, clock)
      !! Open step `k`. Not `step_table_t`'s own: that one synchronises through a linear-algebra handle, and every device
      !! operation here (data, launch) returns when it is done.
      integer, intent(in) :: k
      type(timer_type), intent(out) :: clock
      call profiler_start(PREFIX//": "//trim(STEP_NAMES(k)), nvtx_only=.true.)
      call clock%start()
   end subroutine step_on

   subroutine step_off(table, k, clock)
      !! Close step `k` and add its time to `table`
      type(step_table_t), intent(inout) :: table
      integer, intent(in) :: k
      type(timer_type), intent(in) :: clock
      call table%add_time(k, clock%get_elapsed_time())
      call profiler_stop(PREFIX//": "//trim(STEP_NAMES(k)))
   end subroutine step_off

   subroutine report_call(table, seconds, n_points, n_task, n_primitive_pairs)
      !! One line per call, in milliseconds: a small fragment's whole analysis rounds to 0.000 in a step table
      type(step_table_t), intent(in) :: table
      real(dp), intent(in) :: seconds
      integer, intent(in) :: n_points, n_task
      integer(int64), intent(in) :: n_primitive_pairs
      character(len=:), allocatable :: line
      integer :: k
      line = "  "//PREFIX//": "//to_string(n_points)//" points, "//to_string(n_task)//" shell pairs, "// &
             to_string(n_primitive_pairs)//" primitive pairs; ms:"
      do k = 1, N_STEP
         line = line//" "//trim(STEP_NAMES(k))//" "//to_string_fixed(1.0e3_dp*table%t(k), 3)//","
      end do
      call logger%performance(line//" total "//to_string_fixed(1.0e3_dp*seconds, 3))
   end subroutine report_call

   pure function device_bytes(nao, n_points, n_task) result(bytes)
      !! The arrays the launch maps, without the basis (some tens of kB)
      integer, intent(in) :: nao, n_points, n_task
      integer(int64) :: bytes
      bytes = 8_int64*(int(nao, int64)**2 + int(n_points, int64)*(N_MOMENT*N_LANE + 3) + int(n_task, int64))
   end function device_bytes

   subroutine check_input(b, density, sites, error)
      !! Refuse, by name, what the kernel would answer with a wrong number or an illegal address
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in) :: density(:, :)
      type(trc_dma_sites_t), intent(in) :: sites
      type(error_t), intent(inout) :: error

      if (b%nshell < 1) then
         call error%set(ERROR_VALIDATION, "distributed multipoles: the basis has no shells")
         return
      end if
      if (maxval(b%sh_l) > DMA_LMAX) then
         call error%set(ERROR_VALIDATION, "distributed multipoles: the basis has a shell with l = "// &
                        to_string(maxval(b%sh_l))//", and the moments stop at f (l = "//to_string(DMA_LMAX)//")")
         return
      end if
      if (size(density, 1) /= b%nao .or. size(density, 2) /= b%nao) then
         call error%set(ERROR_VALIDATION, "distributed multipoles: the density is "//to_string(size(density, 1))// &
                        " x "//to_string(size(density, 2))//", but the basis has "//to_string(b%nao)// &
                        " Cartesian functions; convert a spherical density with sph_sph_to_cart first")
         return
      end if
      if (.not. (allocated(sites%points) .and. allocated(sites%nuclear))) then
         call error%set(ERROR_VALIDATION, "distributed multipoles: the expansion points are not set")
         return
      end if
      if (size(sites%points, 1) /= 3 .or. size(sites%points, 2) < 1 .or. &
          size(sites%nuclear) /= size(sites%points, 2)) then
         call error%set(ERROR_VALIDATION, "distributed multipoles: need points(3, n) and nuclear(n) with n > 0")
         return
      end if
      ! With a NaN no point is nearest to anything and the shares are divided by zero. The test is false for a NaN.
      if (.not. (all(abs(sites%points) < huge(1.0_dp)) .and. all(abs(b%sh_r) < huge(1.0_dp)))) then
         call error%set(ERROR_VALIDATION, "distributed multipoles: a coordinate is not a finite number")
      end if
   end subroutine check_input

   subroutine build_tasks(b, task_i, task_j, n_primitive_pairs)
      !! The shell pairs i >= j with a primitive pair inside EXPONENT_CUT, most primitive pairs first
      !!
      !! a b/(a + b) grows with both exponents, so a pair is dropped when its two most diffuse primitives are out, that is
      !! when the item would skip all of it: the list screens nothing the item keeps.
      type(trc_basis_t), intent(in) :: b
      integer, allocatable, intent(out) :: task_i(:), task_j(:)
      integer(int64), intent(out) :: n_primitive_pairs
         !! Primitive pairs of the listed shell pairs, before the item's own cut

      real(dp), allocatable :: diffuse(:)
      integer(int_index), allocatable :: order(:)
      integer, allocatable :: cost(:), pair_i(:), pair_j(:)
      real(dp) :: distance2
      integer :: i, j, n, pass

      allocate (diffuse(b%nshell))
      do i = 1, b%nshell
         diffuse(i) = minval(b%sh_e(1:b%sh_np(i), i))
      end do
      n_primitive_pairs = 0
      do pass = 1, 2
         n = 0
         do i = 1, b%nshell
            do j = 1, i
               distance2 = (b%sh_r(1, i) - b%sh_r(1, j))**2 + (b%sh_r(2, i) - b%sh_r(2, j))**2 + &
                           (b%sh_r(3, i) - b%sh_r(3, j))**2
               if (diffuse(i)*diffuse(j)*distance2 > EXPONENT_CUT*(diffuse(i) + diffuse(j))) cycle
               n = n + 1
               if (pass == 2) then
                  pair_i(n) = i
                  pair_j(n) = j
                  ! Primitive pairs first; the shells' classes only group equal ones.
                  cost(n) = 100*b%sh_np(i)*b%sh_np(j) + 10*b%sh_l(i) + b%sh_l(j)
                  n_primitive_pairs = n_primitive_pairs + b%sh_np(i)*b%sh_np(j)
               end if
            end do
         end do
         if (pass == 1) allocate (pair_i(n), pair_j(n), cost(n), order(n))
      end do
      call sort_index(cost, order, reverse=.true.)
      allocate (task_i(n), source=pair_i(order))
      allocate (task_j(n), source=pair_j(order))
   end subroutine build_tasks

   subroutine dma_launch(n_task, task_i, task_j, nshell, nao, maxnp, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, &
                         powers, n_points, points, dmat, share, lanes, table)
      !! The one launch. The basis arrays and the density may already be on the device: `copyin` then only counts a
      !! reference, and `exit data` leaves them there.
      integer, intent(in) :: n_task, nshell, nao, maxnp, n_points
      integer, intent(in) :: task_i(n_task), task_j(n_task)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      integer, intent(in) :: powers(3, N_POWER)
      real(dp), intent(in) :: points(3, n_points), dmat(nao, nao)
      real(dp), intent(in) :: share(3)
         !! A primitive pair counts share(1) + share(2) f, f the grid's share for a switch of 1/share(3)
      real(dp), intent(inout) :: lanes(N_MOMENT, n_points, N_LANE)
      type(step_table_t), intent(inout) :: table
      type(timer_type) :: clock
      integer :: t

      call step_on(ST_TO_DEVICE, clock)
      !$acc enter data copyin(task_i, task_j, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, powers, points, dmat, share, lanes)
      call step_off(table, ST_TO_DEVICE, clock)

      call step_on(ST_KERNEL, clock)
      do concurrent(t=1:n_task)
         call dma_pair_item(TRC_DC_INDEX(t), n_task, task_i, task_j, nshell, nao, maxnp, sh_l, sh_np, sh_ao, &
                            sh_e, sh_c, sh_r, powers, n_points, points, dmat, share, lanes)
      end do
      call step_off(table, ST_KERNEL, clock)

      call step_on(ST_FROM_DEVICE, clock)
      !$acc update self(lanes)
      !$acc exit data delete(task_i, task_j, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, powers, points, dmat, share, lanes)
      call step_off(table, ST_FROM_DEVICE, clock)
   end subroutine dma_launch

   pure subroutine dma_pair_item(t, n_task, task_i, task_j, nshell, nao, maxnp, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, &
                                 powers, n_points, points, dmat, share, lanes)
      !! One shell pair: every primitive pair's moments about its nearest point(s), into this item's lane
      !$acc routine seq
      integer, intent(in) :: t, n_task, nshell, nao, maxnp, n_points
      integer, intent(in) :: task_i(n_task), task_j(n_task)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      integer, intent(in) :: powers(3, N_POWER)
      real(dp), intent(in) :: points(3, n_points), dmat(nao, nao), share(3)
      real(dp), intent(inout) :: lanes(N_MOMENT, n_points, N_LANE)

      real(dp) :: acc(N_MOMENT)
      real(dp) :: ra(3), rb(3), p(3), pa(3), pb(3), pc(3)
      real(dp) :: a, b, zeta, distance2, exponent_arg, degeneracy, factor, nearest, d2
      integer :: ish, jsh, ki, kj, lane, c, k, first, n_tied, current

      ish = task_i(t)
      jsh = task_j(t)
      lane = mod(t - 1, N_LANE) + 1
      degeneracy = 2.0_dp
      if (ish == jsh) degeneracy = 1.0_dp
      distance2 = 0.0_dp
      do c = 1, 3
         ra(c) = sh_r(c, ish)
         rb(c) = sh_r(c, jsh)
         distance2 = distance2 + (ra(c) - rb(c))**2
      end do
      do c = 1, N_MOMENT
         acc(c) = 0.0_dp
      end do
      current = 0

      do ki = 1, sh_np(ish)
         a = sh_e(ki, ish)
         do kj = 1, sh_np(jsh)
            b = sh_e(kj, jsh)
            zeta = a + b
            exponent_arg = a*b/zeta*distance2
            if (exponent_arg > EXPONENT_CUT) cycle
            do c = 1, 3
               p(c) = (a*ra(c) + b*rb(c))/zeta
               pa(c) = p(c) - ra(c)
               pb(c) = p(c) - rb(c)
            end do

            nearest = huge(1.0_dp)
            do k = 1, n_points
               d2 = (p(1) - points(1, k))**2 + (p(2) - points(2, k))**2 + (p(3) - points(3, k))**2
               nearest = min(nearest, d2)
            end do
            ! Counted before anything is added, because the share is 1/count. `first` lets an untied pair leave the
            ! third walk at once.
            n_tied = 0
            first = 1
            do k = n_points, 1, -1
               d2 = (p(1) - points(1, k))**2 + (p(2) - points(2, k))**2 + (p(3) - points(3, k))**2
               if (d2 - nearest <= TIE_TOLERANCE) then
                  n_tied = n_tied + 1
                  first = k
               end if
            end do
            factor = degeneracy*sh_c(ki, ish)*sh_c(kj, jsh)*exp(-exponent_arg)*(PI/zeta)*sqrt(PI/zeta)/real(n_tied, dp)
            factor = factor*(share(1) + share(2)*exp(-LN2*(zeta*share(3))**SHARE_POWER))

            do k = first, n_points
               d2 = (p(1) - points(1, k))**2 + (p(2) - points(2, k))**2 + (p(3) - points(3, k))**2
               if (d2 - nearest > TIE_TOLERANCE) cycle
               if (k /= current) then
                  if (current > 0) call flush_moments(current, lane, n_points, acc, lanes)
                  current = k
               end if
               do c = 1, 3
                  pc(c) = p(c) - points(c, k)
               end do
               call add_primitive_moments(sh_l(ish), sh_l(jsh), sh_ao(ish), sh_ao(jsh), pa, pb, pc, 0.5_dp/zeta, factor, &
                                          powers, nao, dmat, acc)
               if (n_tied == 1) exit
            end do
         end do
      end do
      if (current > 0) call flush_moments(current, lane, n_points, acc, lanes)
   end subroutine dma_pair_item

   pure subroutine flush_moments(k, lane, n_points, acc, lanes)
      !! Add the private sums to point k's column and clear them. Atomic because items N_LANE apart share a lane.
      !$acc routine seq
      integer, intent(in) :: k, lane, n_points
      real(dp), intent(inout) :: acc(N_MOMENT)
      real(dp), intent(inout) :: lanes(N_MOMENT, n_points, N_LANE)
      integer :: c
      do c = 1, N_MOMENT
         !$acc atomic update
         lanes(c, k, lane) = lanes(c, k, lane) + acc(c)
         acc(c) = 0.0_dp
      end do
   end subroutine flush_moments

   pure subroutine add_primitive_moments(la, lb, ao_a, ao_b, pa, pb, pc, half, factor, powers, nao, dmat, acc)
      !! acc += factor * sum_mn D_mn <m| x^i y^j z^k |n>, i + j + k <= 3, for one primitive pair, r relative to the point
      !!
      !! Overlap moments factorise by axis. s(k, i, j, axis) is the 1-D integral of (x - C)^k (x - A)^i (x - B)^j over the
      !! normalised product Gaussian, by Obara and Saika's recurrence: raising any index multiplies by the centre's
      !! distance from P and adds 1/(2 zeta) times each index lowered by one. `factor` carries the normalisation.
      !$acc routine seq
      integer, intent(in) :: la, lb, ao_a, ao_b, nao
      real(dp), intent(in) :: pa(3), pb(3), pc(3)
      real(dp), intent(in) :: half, factor
      integer, intent(in) :: powers(3, N_POWER)
      real(dp), intent(in) :: dmat(nao, nao)
      real(dp), intent(inout) :: acc(N_MOMENT)

      real(dp) :: s(0:MAX_ORDER, 0:DMA_LMAX, 0:DMA_LMAX, 3)
      real(dp) :: x(0:MAX_ORDER), y(0:MAX_ORDER), z(0:MAX_ORDER)
      real(dp) :: value, d
      integer :: axis, i, j, k, ma, mb, first_a, first_b

      do axis = 1, 3
         s(0, 0, 0, axis) = 1.0_dp
         do k = 1, MAX_ORDER
            value = pc(axis)*s(k - 1, 0, 0, axis)
            if (k > 1) value = value + half*real(k - 1, dp)*s(k - 2, 0, 0, axis)
            s(k, 0, 0, axis) = value
         end do
         do i = 1, la
            do k = 0, MAX_ORDER
               value = pa(axis)*s(k, i - 1, 0, axis)
               if (i > 1) value = value + half*real(i - 1, dp)*s(k, i - 2, 0, axis)
               if (k > 0) value = value + half*real(k, dp)*s(k - 1, i - 1, 0, axis)
               s(k, i, 0, axis) = value
            end do
         end do
         do j = 1, lb
            do i = 0, la
               do k = 0, MAX_ORDER
                  value = pb(axis)*s(k, i, j - 1, axis)
                  if (j > 1) value = value + half*real(j - 1, dp)*s(k, i, j - 2, axis)
                  if (i > 0) value = value + half*real(i, dp)*s(k, i - 1, j - 1, axis)
                  if (k > 0) value = value + half*real(k, dp)*s(k - 1, i, j - 1, axis)
                  s(k, i, j, axis) = value
               end do
            end do
         end do
      end do

      first_a = la*(la + 1)*(la + 2)/6
      first_b = lb*(lb + 1)*(lb + 2)/6
      do mb = 1, (lb + 1)*(lb + 2)/2
         do ma = 1, (la + 1)*(la + 2)/2
            d = factor*dmat(ao_a + ma - 1, ao_b + mb - 1)
            do k = 0, MAX_ORDER
               x(k) = d*s(k, powers(1, first_a + ma), powers(1, first_b + mb), 1)
               y(k) = s(k, powers(2, first_a + ma), powers(2, first_b + mb), 2)
               z(k) = s(k, powers(3, first_a + ma), powers(3, first_b + mb), 3)
            end do
            ! charge
            acc(1) = acc(1) + x(0)*y(0)*z(0)
            ! X Y Z
            acc(2) = acc(2) + x(1)*y(0)*z(0)
            acc(3) = acc(3) + x(0)*y(1)*z(0)
            acc(4) = acc(4) + x(0)*y(0)*z(1)
            ! XX YY ZZ XY XZ YZ
            acc(5) = acc(5) + x(2)*y(0)*z(0)
            acc(6) = acc(6) + x(0)*y(2)*z(0)
            acc(7) = acc(7) + x(0)*y(0)*z(2)
            acc(8) = acc(8) + x(1)*y(1)*z(0)
            acc(9) = acc(9) + x(1)*y(0)*z(1)
            acc(10) = acc(10) + x(0)*y(1)*z(1)
            ! XXX YYY ZZZ XXY XXZ XYY YYZ XZZ YZZ XYZ
            acc(11) = acc(11) + x(3)*y(0)*z(0)
            acc(12) = acc(12) + x(0)*y(3)*z(0)
            acc(13) = acc(13) + x(0)*y(0)*z(3)
            acc(14) = acc(14) + x(2)*y(1)*z(0)
            acc(15) = acc(15) + x(2)*y(0)*z(1)
            acc(16) = acc(16) + x(1)*y(2)*z(0)
            acc(17) = acc(17) + x(0)*y(2)*z(1)
            acc(18) = acc(18) + x(1)*y(0)*z(2)
            acc(19) = acc(19) + x(0)*y(1)*z(2)
            acc(20) = acc(20) + x(1)*y(1)*z(1)
         end do
      end do
   end subroutine add_primitive_moments

end module trc_dma
