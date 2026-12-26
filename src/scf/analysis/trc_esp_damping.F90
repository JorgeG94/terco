!
! The electrostatic damping (charge-penetration screening) exponents of an
! effective fragment potential: the SCREEN2 and SCREEN blocks of a .efp file.
!
! The grid rule, the radii, the objective, the bracket and the sweep are
! metalquicha's (mqc_czt_screening, MIT), which reproduce GAMESS's MAKEFP. The
! potential is terco's own PCM surface-integral kernel in the point-charge
! limit, and the grid and the fit are terco's own `do concurrent` kernels.
#include "inc/trc_dc_index.inc"

module trc_esp_damping
   !! One damping exponent per expansion centre, fitted to the electrons' electrostatic potential.
   !!
   !! Close to a molecule its distributed multipoles overestimate the potential, because the point charges do not
   !! interpenetrate. Every centre k's electronic monopole q_k is therefore damped,
   !!
   !!     V(r) = sum_k q_k/r_k f_k(r_k) + mu_k.d_k/r_k^3 + 3/2 d_k.Q_k.d_k/r_k^5 - 1/2 tr(Q_k)/r_k^3 ,   d_k = r - C_k,
   !!
   !! with f = 1 - exp(-alpha r) (`DAMP_EXPONENTIAL`, the SCREEN2 block) or f = 1 - exp(-alpha r^2) (`DAMP_GAUSSIAN`,
   !! SCREEN), and the alpha_k minimise the root mean square of V minus the density's own potential over a grid. The
   !! nuclei are in neither side. The dipoles and quadrupoles are not damped and the octupoles are not used.
   !!
   !! **The grid.** 25 layers of fused spheres, on every centre a sphere of scale*radius with scale = 0.7, 0.8, ..., 3.1;
   !! a midpoint's radius is the mean of its two atoms'. A point inside another sphere of the same layer is dropped. The
   !! spheres are Fibonacci lattices of int((scale/0.7)^2 110) points, a constant surface density.
   !!
   !! **The fit.** Sweeps over the centres in order; each one's exponent is bracketed in [0.5, 10] by 30 golden-section
   !! steps with the others held, and kept if the misfit fell. At most 12 sweeps, or until one gains less than 1e-10
   !! kcal/mol. All of this is metalquicha's, so that the two codes give the same numbers.
   !!
   !! **Which of two exponents fits better** is all the search asks, and it is answered from the sum over the grid of
   !! r_b^2 - r_a^2 = (r_b - r_a)(r_b + r_a), where r_b - r_a holds only the centre's own damping, never by subtracting two
   !! misfits. Close to a minimum those agree to the last bits: noise of 1e-15 in the potential, all that a second thread
   !! or an atomic update makes, then moved an exponent of water by 3e-6, and one on a bond midpoint, where the misfit is
   !! flat up to the bound, from 9.99999 to 9.9976.
   !!
   !! **Twelve sweeps are not enough.** They leave the Gaussian fit of water/6-31G* at 1.2367 kcal/mol, with exponents of
   !! 1.35 and 1.00 on its two equivalent hydrogens; 48 sweeps reach the minimum, 1.1957, and 1.75 on both (the
   !! exponential fit moves by 1e-7 kcal/mol). `max_sweeps` allows them, `converged` says whether a fit got there.
   !!
   !! **An exponent can also be undetermined.** Near alpha = 10 the damping is off and the misfit is flat, above all on a bond
   !! midpoint. Compare two fits through their `rms` and their damped potentials, never exponent by exponent.
   !!
   !! **Launches.** The grid is three, the potential one per block of points. The fit makes, per centre and sweep, one that
   !! folds the other centres into a residual, one per `probe_levels` golden-section steps and two to finish. A launch
   !! that takes L steps compares the 2^L - 1 pairs of exponents those steps could ask for, so that the host waits for the
   !! device 30/L times and not 30. Each item sums a run of the grid's points into a slot of its own and the host adds the
   !! slots in order: no atomics, and the same sum in every run, so a flat exponent does not wander from run to run.
   !!
   !! **Memory.** With P grid points, n = nao, m shell pairs and p primitive pairs the device holds
   !!
   !!     8 n^2 + 72 P + 32 m + 64 p + 8 ceil(m/256) B   bytes,  B the points of a block,
   !!
   !! where B keeps the last term, the potential kernel's partial sums, at 134 MB (`BLOCK_ITEMS`), and the pair terms
   !! go before the fit. No points x centres array exists: the centre being fitted has its r in two vectors, the others
   !! are recomputed. Polyglycine of 283 atoms has 565 centres and 867 thousand points, so that 72 P is 62 MB.
   !!
   !! **Timing.** Every call logs one line at the performance level with its steps in milliseconds. A caller that runs
   !! many fragments passes one `step_table_t` to all the calls and prints the sums with its `report`. In a TERCO_NVTX
   !! build the same steps are ranges ("damping: potential", ...).
   use pic_types, only: dp, int64
   use pic_format, only: to_string_fixed
   use pic_logger, only: logger => global_logger
   use pic_profiler, only: profiler_start, profiler_stop
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_constants, only: ANGSTROM_TO_BOHR, HARTREE_TO_KCALMOL, PI
   use trc_device_memory, only: device_memory_fits, device_memory_free_bytes
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_integrals, only: trc_pcm_potential, PCM_LMAX, PCM_PAIR_CHUNK
   use trc_progress, only: trc_progress_t
   use trc_step_table, only: step_table_t
   implicit none
   private

   public :: trc_damping_centres_t, trc_damping_options_t, trc_damping_fit_t, trc_damping_t
   public :: trc_damping_parameters
   public :: trc_damping_grid, trc_damping_potential, trc_damping_exponents, trc_damping_misfit
   public :: DAMP_EXPONENTIAL, DAMP_GAUSSIAN
   public :: DAMP_FIT_AUTO, DAMP_FIT_HOST, DAMP_FIT_DEVICE
   public :: DAMP_MAX_LEVELS

   integer, parameter :: DAMP_EXPONENTIAL = 1
      !! f = 1 - exp(-alpha r), the SCREEN2 block, alpha in 1/Bohr
   integer, parameter :: DAMP_GAUSSIAN = 2
      !! f = 1 - exp(-alpha r^2), the SCREEN block, alpha in 1/Bohr^2

   integer, parameter :: DAMP_FIT_AUTO = 0
      !! The device from `DEVICE_MIN_POINTS` grid points on in a device build, the host otherwise
   integer, parameter :: DAMP_FIT_HOST = 1
   integer, parameter :: DAMP_FIT_DEVICE = 2
      !! The `do concurrent` loops. In a host build they run on the host too, which is how the tests compare the two.

   integer, parameter :: DAMP_MAX_LEVELS = 5
      !! Most golden-section steps one launch may take: 31 pairs of exponents for 5 steps

   ! The grid (metalquicha's VDWSCL, VDWINC, layer count and innermost points; GAMESS's defaults)
   real(dp), parameter :: VDW_SCALE = 0.7_dp
   real(dp), parameter :: VDW_STEP = 0.1_dp
   integer, parameter :: N_LAYER = 25
   integer, parameter :: N_ANGULAR = 110

   integer, parameter :: MAX_Z = 17
   real(dp), parameter :: GEODESIC_RADII(MAX_Z) = [ &
                          1.20_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.85_dp, 1.50_dp, 1.50_dp, 1.40_dp, 1.35_dp, &  ! H .. F
                          0.0_dp, 0.0_dp, 0.0_dp, 2.07_dp, 2.05_dp, 1.96_dp, 1.89_dp, 1.80_dp]             ! Ne .. Cl
      !! Angstrom. A. Gavezzotti, J. Am. Chem. Soc. 105, 5220 (1983), as used with M. A. Spackman's grid, J. Chem. Phys.
      !! 85, 6587 (1986). Zero where the source has none.
   real(dp), parameter :: GEODESIC_RADIUS_DEFAULT = 1.8_dp
      !! Angstrom, for an element without a tabulated radius: metalquicha's rule. It moves sample points, not an energy
      !! term, so such an element is not refused.

   integer, parameter :: N_QUADRUPOLE = 6

   ! The fit
   real(dp), parameter :: ALPHA_MIN = 0.5_dp
   real(dp), parameter :: ALPHA_MAX = 10.0_dp
   real(dp), parameter :: ALPHA_ATOM = 2.0_dp
   real(dp), parameter :: ALPHA_MIDPOINT = 4.0_dp
   real(dp), parameter :: ALPHA_TOL = 1.0e-7_dp
   real(dp), parameter :: GOLDEN = 0.381966_dp
      !! As metalquicha writes it. The digits after these would move the last figures of every exponent.
   real(dp), parameter :: SWEEP_TOL = 1.0e-10_dp
      !! kcal/mol
   real(dp), parameter :: SAME_PLACE = 1.0e-6_dp
      !! Bohr
   integer, parameter :: DEFAULT_SWEEPS = 12
   integer, parameter :: MAX_STEPS = 30

   real(dp), parameter :: POINT_ZETA = 1.0e150_dp
      !! The PCM kernel's operator is erf(zeta r)/r; at this zeta it is 1/r to the last bit (trc_chelpg has the argument)
   real(dp), parameter :: PAIR_THRESH = 1.0e-13_dp
      !! Shell pairs whose potential is below this at every point, times the nuclear charge, are not made. The bound is
      !! rigorous for s functions. Three waters 12 Bohr apart in 6-31G*: 281 of 464 pairs are kept and the potential moves by
      !! 2e-14 Eh/e (test/check_esp_damping_scf.F90).
   integer(int64), parameter :: BLOCK_ITEMS = 2_int64**24
      !! (pair chunk, point) items of one potential launch, 8 bytes each. A V100 runs 82 thousand threads at once, so a
      !! launch is two hundred times that and a larger one buys nothing but memory.

   integer, parameter :: MASK_BITS = 32
      !! Candidate grid points per item of the exclusion test: the survivors are the bits of one integer
   integer, parameter :: CHUNK_MIN = 64
   integer, parameter :: N_CHUNK_MAX = 4096
      !! A probe's sum over the grid is cut into at most this many runs, of at least CHUNK_MIN points. More runs are more
      !! parallel items and more slots to bring back: 7 pairs x 4096 slots are 0.23 MB.
   integer, parameter :: DEVICE_LEVELS = 3
      !! Golden-section steps per launch on the device: 7 pairs of exponents, 2.3 times the arithmetic of one step at a time for a
      !! third of the launches. An estimate, not a measurement: `probe_levels` is there to time it.
   integer, parameter :: DEVICE_MIN_POINTS = 2000
      !! Two exponentials a point on one core against the latency of a launch and a transfer, some 30 microseconds. An
      !! estimate: no molecule's grid is this small (one atom alone has 23 thousand points).

   integer, parameter :: ST_SETUP = 1, ST_GRID = 2, ST_TO_DEVICE = 3, ST_POTENTIAL = 4, ST_FOLD = 5, ST_FIT_EXP = 6, &
                         ST_FIT_GAUSS = 7, ST_FROM_DEVICE = 8
   integer, parameter :: N_STEP = 8
   character(len=*), parameter :: PREFIX = "damping"
   character(len=*), parameter :: STEP_NAMES(N_STEP) = [character(len=16) :: "setup (host)", "grid", "to device", &
                                                        "potential", "multipoles", "fit exponential", "fit Gaussian", &
                                                        "from device"]

   type :: trc_damping_centres_t
      !! The expansion centres and their multipoles, plain arrays the caller fills from any distributed multipole analysis
      !!
      !! Order, sign and units are metalquicha's `dma_result_t` and a .efp file's sections: atomic units, r from the
      !! centre, the ELECTRONS' part only.
      real(dp), allocatable :: points(:, :)
         !! (3, n), Bohr
      integer, allocatable :: atoms(:, :)
         !! (2, n) what the centre is: (i, 0) for atom i, (i, j) for the midpoint of atoms i and j
      real(dp), allocatable :: electronic(:)
         !! (n) minus the centre's electrons, the first MONOPOLES column
      real(dp), allocatable :: dipole(:, :)
         !! (3, n) -<r_i>, X Y Z
      real(dp), allocatable :: quadrupole(:, :)
         !! (6, n) -<r_i r_j> raw, not traceless: XX YY ZZ XY XZ YZ
   end type trc_damping_centres_t

   type :: trc_damping_options_t
      !! The defaults are GAMESS's and metalquicha's
      !!
      !! `fit_route`, `probe_levels` and `block_points` only choose how the numbers are made.
      real(dp) :: vdw_scale = VDW_SCALE
         !! The innermost layer's radius in van der Waals radii. The point count of the outer layers follows it.
      integer :: fit_route = DAMP_FIT_AUTO
      integer :: probe_levels = 0
         !! Golden-section steps per launch, 1 to `DAMP_MAX_LEVELS`; 0 takes 3 on the device and 1 on the host. Rounding
         !! aside it changes no result.
      integer :: max_sweeps = DEFAULT_SWEEPS
         !! metalquicha's 12. More change the numbers: see the module's header.
      integer :: block_points = 0
         !! Grid points per potential launch; 0 sizes the block from `BLOCK_ITEMS` and the free device memory
      logical :: show_progress = .false.
         !! Log how far a long fit is while it runs (trc_progress)
   end type trc_damping_options_t

   type :: trc_damping_fit_t
      !! One damping function's fit
      real(dp), allocatable :: alpha(:)
         !! (n centres), 1/Bohr or 1/Bohr^2
      real(dp) :: rms = 0.0_dp
         !! Root mean square of the damped multipoles' potential minus the density's over the grid, kcal/mol per charge
      integer :: sweeps = 0
      logical :: converged = .false.
         !! The last sweep gained less than 1e-10 kcal/mol; false when all `max_sweeps` were used. Not an error, as in
         !! metalquicha: `rms` is the misfit of the exponents returned, converged or not
   end type trc_damping_fit_t

   type :: trc_damping_t
      type(trc_damping_fit_t) :: exponential
         !! SCREEN2
      type(trc_damping_fit_t) :: gaussian
         !! SCREEN
      integer :: n_points = 0
         !! Grid points
   end type trc_damping_t

   type :: fit_plan_t
      !! How one fit is run, decided from the options and the grid's size
      integer :: kind = DAMP_EXPONENTIAL
      integer :: levels = 1
      integer :: max_sweeps = DEFAULT_SWEEPS
      logical :: on_device = .false.
      logical :: show_progress = .false.
   end type fit_plan_t

contains

   subroutine trc_damping_parameters(b, density, centres, damping, error, options, steps, pairs)
      !! Both damping functions' exponents for the density and its distributed multipoles
      !!
      !! `density` is the total (both spins), in terco's CARTESIAN AO space, (nao, nao), as the other analyses take it: a
      !! caller whose SCF ran spherical converts with `trc_sph`'s `sph_sph_to_cart` first. A density that is on the device
      !! already is used there. `b` may be host-only or on the device.
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in), contiguous :: density(:, :)
      type(trc_damping_centres_t), intent(in) :: centres
      type(trc_damping_t), intent(out) :: damping
      type(error_t), intent(inout) :: error
      type(trc_damping_options_t), intent(in), optional :: options
      type(step_table_t), intent(inout), optional :: steps
         !! Adds this call's times to a table shared by many calls; an empty one is set up here
      type(trc_pairlist_t), intent(in), optional :: pairs
         !! `b`'s shell pairs, on the device with `b`, at a threshold no looser than this module's own 1e-13

      type(trc_damping_options_t) :: opts
      type(step_table_t) :: table
      type(timer_type) :: whole, clock
      real(dp), allocatable :: grid(:, :), attraction(:)
      integer :: npt

      if (error%has_error()) return
      if (present(options)) opts = options
      call whole%start()
      call table%init(PREFIX, STEP_NAMES)
      call check_options(opts, error)
      call check_centres(centres, error)
      call check_atoms(b%at_elem, centres, error)
      call check_multipoles(centres, error)
      call check_density(b, density, error)
      if (error%has_error()) return

      call build_grid(b%at_elem, centres, opts%vdw_scale, grid, table, error)
      if (error%has_error()) return
      npt = size(grid, 2)
      allocate (attraction(npt))
      !$acc enter data create(attraction)
      call electron_attraction(b, density, npt, grid, opts%block_points, attraction, table, error, pairs)
      if (.not. error%has_error()) then
         if (.not. fits_on_device(opts, npt)) then
            call step_on(ST_FROM_DEVICE, clock)
            !$acc update self(grid)
            call step_off(table, ST_FROM_DEVICE, clock)
         end if
         call fit_both(centres, npt, grid, attraction, opts, damping, table, error)
      end if
      call map_delete(npt, grid)
      !$acc exit data delete(attraction)
      if (error%has_error()) return
      call finish(table, whole, damping, steps)
   end subroutine trc_damping_parameters

   subroutine trc_damping_grid(elements, centres, grid, error, options)
      !! The points of the fit: layer by layer, in each layer centre by centre
      integer, intent(in) :: elements(:)
         !! Atomic numbers, one per atom: `centres%atoms` indexes this array
      type(trc_damping_centres_t), intent(in) :: centres
         !! Only `points` and `atoms` are read
      real(dp), allocatable, intent(out) :: grid(:, :)
         !! (3, n_points), Bohr
      type(error_t), intent(inout) :: error
      type(trc_damping_options_t), intent(in), optional :: options

      type(trc_damping_options_t) :: opts
      type(step_table_t) :: table

      if (error%has_error()) return
      if (present(options)) opts = options
      call table%init(PREFIX, STEP_NAMES)
      call check_options(opts, error)
      call check_centres(centres, error)
      call check_atoms(elements, centres, error)
      if (error%has_error()) return
      call build_grid(elements, centres, opts%vdw_scale, grid, table, error)
      if (error%has_error()) return
      !$acc update self(grid)
      call map_delete(size(grid, 2), grid)
   end subroutine trc_damping_grid

   subroutine trc_damping_potential(b, density, grid, potential, error, options)
      !! The ELECTRONS' potential -sum_{mu nu} D_mu,nu <mu|1/|r - r_g||nu> at the points `grid`, Eh/e; no nuclei
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in), contiguous :: density(:, :)
         !! As for `trc_damping_parameters`
      real(dp), intent(in), contiguous :: grid(:, :)
         !! (3, n_points), Bohr
      real(dp), allocatable, intent(out) :: potential(:)
      type(error_t), intent(inout) :: error
      type(trc_damping_options_t), intent(in), optional :: options

      type(trc_damping_options_t) :: opts
      type(step_table_t) :: table
      integer :: npt

      if (error%has_error()) return
      if (present(options)) opts = options
      call table%init(PREFIX, STEP_NAMES)
      call check_options(opts, error)
      call check_density(b, density, error)
      if (size(grid, 1) /= 3 .or. size(grid, 2) < 1) then
        call error%set(ERROR_VALIDATION, "damping potential: need grid(3, n) with n > 0")
      end if
      if (error%has_error()) return
      npt = size(grid, 2)
      allocate (potential(npt))
      !$acc enter data copyin(grid) create(potential)
      call electron_attraction(b, density, npt, grid, opts%block_points, potential, table, error)
      !$acc update self(potential)
      !$acc exit data delete(grid, potential)
      if (error%has_error()) then
         deallocate (potential)
         return
      end if
      potential = -potential
   end subroutine trc_damping_potential

   subroutine trc_damping_exponents(centres, grid, potential, damping, error, options)
      !! The fit alone: any points, and the electrons' potential at them from `trc_damping_potential` or elsewhere
      type(trc_damping_centres_t), intent(in) :: centres
         !! Of `atoms` only whether a centre is a midpoint is read: it sets the exponent the search starts from
      real(dp), intent(in), contiguous :: grid(:, :)
         !! (3, n_points), Bohr
      real(dp), intent(in), contiguous :: potential(:)
         !! (n_points), Eh/e, negative
      type(trc_damping_t), intent(out) :: damping
      type(error_t), intent(inout) :: error
      type(trc_damping_options_t), intent(in), optional :: options

      type(trc_damping_options_t) :: opts
      type(step_table_t) :: table
      type(timer_type) :: whole
      real(dp), allocatable :: attraction(:)
      integer :: npt

      if (error%has_error()) return
      if (present(options)) opts = options
      call whole%start()
      call table%init(PREFIX, STEP_NAMES)
      npt = size(potential)
      call check_options(opts, error)
      call check_centres(centres, error)
      call check_multipoles(centres, error)
      call check_target(grid, npt, error)
      if (error%has_error()) return
      allocate (attraction(npt), source=-potential)
      !$acc enter data copyin(grid, attraction)
      call fit_both(centres, npt, grid, attraction, opts, damping, table, error)
      !$acc exit data delete(grid, attraction)
      if (error%has_error()) return
      call finish(table, whole, damping)
   end subroutine trc_damping_exponents

   subroutine trc_damping_misfit(centres, grid, potential, kind, alpha, rms, error)
      !! The fit's measure, `trc_damping_fit_t%rms`, at exponents from anywhere: another code's, or a file's
      type(trc_damping_centres_t), intent(in) :: centres
      real(dp), intent(in), contiguous :: grid(:, :), potential(:)
      integer, intent(in) :: kind
         !! `DAMP_EXPONENTIAL` or `DAMP_GAUSSIAN`
      real(dp), intent(in), contiguous :: alpha(:)
      real(dp), intent(out) :: rms
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: total(:)
      real(dp) :: damped
      integer :: g, n, npt

      rms = 0.0_dp
      if (error%has_error()) return
      npt = size(potential)
      call check_centres(centres, error)
      call check_multipoles(centres, error)
      call check_target(grid, npt, error)
      if (error%has_error()) return
      n = size(centres%points, 2)
      if (kind /= DAMP_EXPONENTIAL .and. kind /= DAMP_GAUSSIAN) then
         call error%set(ERROR_VALIDATION, "damping: unknown damping function "//to_string(kind))
      else if (size(alpha) /= n) then
         call error%set(ERROR_VALIDATION, "damping: "//to_string(size(alpha))//" exponents for "//to_string(n)//" centres")
      end if
      if (error%has_error()) return
      allocate (total(npt))
      ! A check on a few numbers, not a stage of the fit: host.
      do g = 1, npt
         call damped_monopoles(g, kind, n, centres%points, centres%electronic, alpha, npt, grid, damped)
         total(g) = damped + undamped_part(g, n, centres%points, centres%dipole, centres%quadrupole, npt, grid) - &
                    potential(g)
      end do
      rms = HARTREE_TO_KCALMOL*sqrt(sum(total**2)/real(npt, dp))
   end subroutine trc_damping_misfit

   ! ------------------------------------------------------------------ checks, timing

   subroutine check_options(opts, error)
      type(trc_damping_options_t), intent(in) :: opts
      type(error_t), intent(inout) :: error
      if (.not. (opts%vdw_scale > 0.0_dp .and. opts%vdw_scale < huge(1.0_dp))) then
         call error%set(ERROR_VALIDATION, "damping: vdw_scale must be positive")
      else if (opts%fit_route < DAMP_FIT_AUTO .or. opts%fit_route > DAMP_FIT_DEVICE) then
         call error%set(ERROR_VALIDATION, "damping: unknown fit_route "//to_string(opts%fit_route))
      else if (opts%probe_levels < 0 .or. opts%probe_levels > DAMP_MAX_LEVELS) then
         call error%set(ERROR_VALIDATION, "damping: probe_levels must be 0 to "//to_string(DAMP_MAX_LEVELS))
      else if (opts%max_sweeps < 1) then
         call error%set(ERROR_VALIDATION, "damping: max_sweeps must be at least 1")
      else if (opts%block_points < 0) then
         call error%set(ERROR_VALIDATION, "damping: block_points must not be negative")
      end if
   end subroutine check_options

   subroutine check_centres(centres, error)
      !! A coordinate that is not a number would put its centre's sphere nowhere and exclude nothing.
      type(trc_damping_centres_t), intent(in) :: centres
      !! Two centres in one place have no separate exponents, and rounding would decide which of their points survive.
      type(error_t), intent(inout) :: error
      integer :: j, k, n
      if (error%has_error()) return
      n = 0
      if (allocated(centres%points) .and. allocated(centres%atoms)) then
         if (size(centres%points, 1) == 3 .and. size(centres%atoms, 1) == 2 .and. &
             size(centres%points, 2) == size(centres%atoms, 2)) n = size(centres%points, 2)
      end if
      if (n < 1) then
         call error%set(ERROR_VALIDATION, "damping: need points(3, n) and atoms(2, n) with n > 0")
      else if (.not. all(abs(centres%points) < huge(1.0_dp))) then
         call error%set(ERROR_VALIDATION, "damping: a centre's coordinate is not a finite number")
      end if
      if (error%has_error()) return
      do k = 2, n
         do j = 1, k - 1
            if (norm2(centres%points(:, k) - centres%points(:, j)) > SAME_PLACE) cycle
            call error%set(ERROR_VALIDATION, "damping: centres "//to_string(j)//" and "//to_string(k)//" coincide")
            return
         end do
      end do
   end subroutine check_centres

   subroutine check_atoms(elements, centres, error)
      integer, intent(in) :: elements(:)
      type(trc_damping_centres_t), intent(in) :: centres
      type(error_t), intent(inout) :: error
      integer :: k
      if (error%has_error()) return
      do k = 1, size(centres%atoms, 2)
         if (centres%atoms(1, k) < 1 .or. centres%atoms(2, k) < 0 .or. maxval(centres%atoms(:, k)) > size(elements)) then
            call error%set(ERROR_VALIDATION, "damping: centre "//to_string(k)//" names an atom that does not exist")
            return
         end if
      end do
   end subroutine check_atoms

   subroutine check_multipoles(centres, error)
      type(trc_damping_centres_t), intent(in) :: centres
      type(error_t), intent(inout) :: error
      integer :: n
      logical :: complete
      if (error%has_error()) return
      n = size(centres%points, 2)
      complete = allocated(centres%electronic) .and. allocated(centres%dipole) .and. allocated(centres%quadrupole)
      if (complete) complete = size(centres%electronic) == n .and. all(shape(centres%dipole) == [3, n]) .and. &
                               all(shape(centres%quadrupole) == [N_QUADRUPOLE, n])
      write (0, *) 'DBG complete', complete, n, 'dip', shape(centres%dipole), 'quad', shape(centres%quadrupole), 'all', &
         all(shape(centres%quadrupole) == [N_QUADRUPOLE, n])
      if (.not. complete) then
         call error%set(ERROR_VALIDATION, "damping: need electronic(n), dipole(3, n) and quadrupole(6, n) for the "// &
                        to_string(n)//" centres")
      end if
   end subroutine check_multipoles

   subroutine check_target(grid, npt, error)
      real(dp), intent(in) :: grid(:, :)
      integer, intent(in) :: npt
      type(error_t), intent(inout) :: error
      if (error%has_error()) return
      if (npt < 1 .or. size(grid, 1) /= 3 .or. size(grid, 2) /= npt) then
         call error%set(ERROR_VALIDATION, "damping: need grid(3, m) and potential(m) with m > 0")
      end if
   end subroutine check_target

   subroutine check_density(b, density, error)
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in) :: density(:, :)
      type(error_t), intent(inout) :: error
      if (error%has_error()) return
      if (b%nshell < 1) then
         call error%set(ERROR_VALIDATION, "damping: the basis has no shells")
      else if (maxval(b%sh_l) > PCM_LMAX) then
         call error%set(ERROR_VALIDATION, "damping: the basis has l = "//to_string(maxval(b%sh_l))// &
                        ", above this build's potential-integral ceiling PCM_LMAX = "//to_string(PCM_LMAX)// &
                        " (TERCO_LMAX)")
      else if (size(density, 1) /= b%nao .or. size(density, 2) /= b%nao) then
         call error%set(ERROR_VALIDATION, "damping: the density is "//to_string(size(density, 1))//" x "// &
                        to_string(size(density, 2))//", but the basis has "//to_string(b%nao)// &
                        " Cartesian functions; convert a spherical density with sph_sph_to_cart first")
      end if
   end subroutine check_density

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

   subroutine finish(table, whole, damping, steps)
      !! One line per call, in milliseconds (a small fragment's stages round to 0.000 in a step table), and the shared table
      type(step_table_t), intent(in) :: table
      type(timer_type), intent(in) :: whole
      type(trc_damping_t), intent(in) :: damping
      type(step_table_t), intent(inout), optional :: steps
      character(len=:), allocatable :: line
      integer :: k
      line = "  "//PREFIX//": "//to_string(size(damping%gaussian%alpha))//" centres, "//to_string(damping%n_points)// &
             " grid points, "//to_string(damping%exponential%sweeps)//"+"// &
             to_string(damping%gaussian%sweeps)//" sweeps; ms:"
      do k = 1, N_STEP
         line = line//" "//trim(STEP_NAMES(k))//" "//to_string_fixed(1.0e3_dp*table%t(k), 3)//","
      end do
      call logger%performance(line//" total "//to_string_fixed(1.0e3_dp*whole%get_elapsed_time(), 3))
      call logger%verbose("  "//PREFIX//": the damped multipoles miss the potential by "// &
                          to_string_fixed(damping%exponential%rms, 4)//" (exponential) and "// &
                          to_string_fixed(damping%gaussian%rms, 4)//" (Gaussian) kcal/mol")
      if (present(steps)) then
         if (steps%n == 0) call steps%init(PREFIX, STEP_NAMES)
         do k = 1, N_STEP
            call steps%add_time(k, table%t(k))
         end do
      end if
   end subroutine finish

   ! ------------------------------------------------------------------ the grid

   pure function geodesic_radius(element) result(radius)
      !! Angstrom
      integer, intent(in) :: element
      real(dp) :: radius
      radius = GEODESIC_RADIUS_DEFAULT
      if (element < 1 .or. element > MAX_Z) return
      if (GEODESIC_RADII(element) > 0.0_dp) radius = GEODESIC_RADII(element)
   end function geodesic_radius

   subroutine build_grid(elements, centres, vdw_first, grid, table, error)
      !! The grid, left ON THE DEVICE when this succeeds; the host copy of `grid` is not filled
      !!
      !! Two launches over the same candidates: the first marks the survivors, one bit each, the host turns the counts into
      !! offsets, the second writes the marked points where the offsets say. The survivors keep the candidates' order and
      !! no array of all candidates exists (12 million for 250 atoms).
      integer, intent(in) :: elements(:)
      type(trc_damping_centres_t), intent(in) :: centres
      real(dp), intent(in) :: vdw_first
      real(dp), allocatable, intent(out) :: grid(:, :)
      type(step_table_t), intent(inout) :: table
      type(error_t), intent(inout) :: error

      type(timer_type) :: clock
      real(dp), allocatable :: points(:, :), radii(:), unit(:, :)
      real(dp) :: scales(N_LAYER)
      integer, allocatable :: mask(:), offset(:)
      integer :: n_unit(N_LAYER), unit_at(N_LAYER)
      integer :: k, layer, n, n_candidate, n_units, n_mask, npt, t

      call step_on(ST_SETUP, clock)
      n = size(centres%points, 2)
      allocate (points(3, n), source=centres%points)
      allocate (radii(n))
      do k = 1, n
         radii(k) = geodesic_radius(elements(centres%atoms(1, k)))
         if (centres%atoms(2, k) > 0) radii(k) = 0.5_dp*(radii(k) + geodesic_radius(elements(centres%atoms(2, k))))
         radii(k) = radii(k)*ANGSTROM_TO_BOHR
      end do
      do layer = 1, N_LAYER
         scales(layer) = vdw_first + VDW_STEP*real(layer - 1, dp)
      end do
      ! In double precision, before any count: a small vdw_scale makes the outer layers huge.
      if (real(N_ANGULAR, dp)*real(n, dp)*sum((scales/vdw_first)**2) > 0.99_dp*real(huge(1), dp)) then
         call error%set(ERROR_VALIDATION, "damping: vdw_scale "//to_string_fixed(vdw_first, 6)//" with "//to_string(n)// &
                        " centres asks for more grid candidates than a 32-bit index holds")
         call step_off(table, ST_SETUP, clock)
         return
      end if
      n_units = 0
      do layer = 1, N_LAYER
         n_unit(layer) = int((scales(layer)/vdw_first)**2*real(N_ANGULAR, dp))
         unit_at(layer) = n_units
         n_units = n_units + n_unit(layer)
      end do
      n_candidate = n*n_units
      n_mask = (n_candidate + MASK_BITS - 1)/MASK_BITS
      allocate (unit(3, n_units), mask(n_mask), offset(n_mask))
      call step_off(table, ST_SETUP, clock)

      call step_on(ST_GRID, clock)
      !$acc enter data copyin(points, radii, scales, n_unit, unit_at) create(unit, mask, offset)
      call unit_sphere_kernel(n_units, n_unit, unit_at, unit)
      call mask_kernel(n_mask, n_candidate, n, points, radii, scales, n_unit, unit_at, n_units, unit, mask)
      !$acc update self(mask)
      npt = 0
      do t = 1, n_mask
         offset(t) = npt
         npt = npt + popcnt(mask(t))
      end do
      if (npt < 1) then
         call error%set(ERROR_VALIDATION, "damping: every grid point lies inside another centre's sphere")
      else
         allocate (grid(3, npt))
         !$acc update device(offset)
         call map_create(npt, grid)
         call fill_kernel(n_mask, n, points, radii, scales, n_unit, unit_at, n_units, unit, mask, offset, npt, grid)
      end if
      !$acc exit data delete(points, radii, scales, n_unit, unit_at, unit, mask, offset)
      call step_off(table, ST_GRID, clock)
   end subroutine build_grid

   subroutine map_create(npt, grid)
      !! `grid`'s device copy, not filled, and no descriptor: one made for `build_grid`'s allocatable dummy stays behind when
      !! the caller deletes the array under its own name, and a later call at another stack depth stops on it
      !! ("partially present", nvfortran 26.9).
      integer, intent(in) :: npt
      real(dp), intent(inout) :: grid(3, npt)
      !$acc enter data create(grid)
   end subroutine map_create

   subroutine map_delete(npt, grid)
      !! Removes the device copy `map_create` made
      integer, intent(in) :: npt
      real(dp), intent(inout) :: grid(3, npt)
      !$acc exit data delete(grid)
   end subroutine map_delete

   subroutine unit_sphere_kernel(n_units, n_unit, unit_at, unit)
      !! Every layer's Fibonacci sphere, one after the other
      integer, intent(in) :: n_units
      integer, intent(in) :: n_unit(N_LAYER), unit_at(N_LAYER)
      real(dp), intent(out) :: unit(3, n_units)
      integer :: t
      do concurrent(t=1:n_units)
         call unit_sphere_item(TRC_DC_INDEX(t), n_unit, unit_at, unit(1, t), unit(2, t), unit(3, t))
      end do
   end subroutine unit_sphere_kernel

   pure subroutine unit_sphere_item(t, n_unit, unit_at, x, y, z)
      !! metalquicha's `fibonacci_sphere`, term by term
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: n_unit(N_LAYER), unit_at(N_LAYER)
      real(dp), intent(out) :: x, y, z
      real(dp) :: place, polar, azimuth
      integer :: k, layer
      layer = 1
      do k = 2, N_LAYER
         if (t > unit_at(k)) layer = k
      end do
      place = real(t - unit_at(layer), dp) - 0.5_dp
      polar = acos(1.0_dp - 2.0_dp*place/real(n_unit(layer), dp))
      azimuth = PI*(1.0_dp + sqrt(5.0_dp))*place
      x = cos(azimuth)*sin(polar)
      y = sin(azimuth)*sin(polar)
      z = cos(polar)
   end subroutine unit_sphere_item

   subroutine mask_kernel(n_mask, n_candidate, n, points, radii, scales, n_unit, unit_at, n_units, unit, mask)
      integer, intent(in) :: n_mask, n_candidate, n, n_units
      real(dp), intent(in) :: points(3, n), radii(n), scales(N_LAYER), unit(3, n_units)
      integer, intent(in) :: n_unit(N_LAYER), unit_at(N_LAYER)
      integer, intent(out) :: mask(n_mask)
      integer :: t
      do concurrent(t=1:n_mask)
         call mask_item(TRC_DC_INDEX(t), n_candidate, n, points, radii, scales, n_unit, unit_at, n_units, unit, mask(t))
      end do
   end subroutine mask_kernel

   pure subroutine mask_item(t, n_candidate, n, points, radii, scales, n_unit, unit_at, n_units, unit, bits)
      !! Which of the candidates (t-1)*MASK_BITS + 1 ... t*MASK_BITS are outside every other sphere of their layer
      !$acc routine seq
      integer, intent(in) :: t, n_candidate, n, n_units
      real(dp), intent(in) :: points(3, n), radii(n), scales(N_LAYER), unit(3, n_units)
      integer, intent(in) :: n_unit(N_LAYER), unit_at(N_LAYER)
      integer, intent(out) :: bits
      real(dp) :: x, y, z, scale, dx, dy, dz, reach
      integer :: bit, k, centre
      logical :: inside
      bits = 0
      do bit = 0, MASK_BITS - 1
         if ((t - 1)*MASK_BITS + bit + 1 > n_candidate) exit
         call candidate_point((t - 1)*MASK_BITS + bit, n, points, radii, scales, n_unit, unit_at, n_units, unit, &
                              centre, scale, x, y, z)
         inside = .false.
         do k = 1, n
            if (k == centre) cycle
            dx = x - points(1, k)
            dy = y - points(2, k)
            dz = z - points(3, k)
            reach = radii(k)*scale
            if (sqrt(dx*dx + dy*dy + dz*dz) <= reach) then
               inside = .true.
               exit
            end if
         end do
         if (.not. inside) bits = ibset(bits, bit)
      end do
   end subroutine mask_item

   subroutine fill_kernel(n_mask, n, points, radii, scales, n_unit, unit_at, n_units, unit, mask, offset, npt, grid)
      integer, intent(in) :: n_mask, n, n_units, npt
      real(dp), intent(in) :: points(3, n), radii(n), scales(N_LAYER), unit(3, n_units)
      integer, intent(in) :: n_unit(N_LAYER), unit_at(N_LAYER), mask(n_mask), offset(n_mask)
      real(dp), intent(inout) :: grid(3, npt)
      integer :: t
      do concurrent(t=1:n_mask)
         call fill_item(TRC_DC_INDEX(t), n_mask, n, points, radii, scales, n_unit, unit_at, n_units, unit, mask, offset, &
                        npt, grid)
      end do
   end subroutine fill_kernel

   pure subroutine fill_item(t, n_mask, n, points, radii, scales, n_unit, unit_at, n_units, unit, mask, offset, npt, grid)
      !! The marked candidates of item `t` into its own columns, offset(t) + 1 on
      !$acc routine seq
      integer, intent(in) :: t, n_mask, n, n_units, npt
      real(dp), intent(in) :: points(3, n), radii(n), scales(N_LAYER), unit(3, n_units)
      integer, intent(in) :: n_unit(N_LAYER), unit_at(N_LAYER), mask(n_mask), offset(n_mask)
      real(dp), intent(inout) :: grid(3, npt)
      real(dp) :: x, y, z, scale
      integer :: bit, bits, at, centre
      bits = mask(t)
      at = offset(t)
      do bit = 0, MASK_BITS - 1
         if (.not. btest(bits, bit)) cycle
         call candidate_point((t - 1)*MASK_BITS + bit, n, points, radii, scales, n_unit, unit_at, n_units, unit, &
                              centre, scale, x, y, z)
         at = at + 1
         grid(1, at) = x
         grid(2, at) = y
         grid(3, at) = z
      end do
   end subroutine fill_item

   pure subroutine candidate_point(candidate, n, points, radii, scales, n_unit, unit_at, n_units, unit, centre, scale, &
                                   x, y, z)
      !! Candidate `candidate` (from 0): the layer is the slowest index, then the centre, then the point of its sphere
      !$acc routine seq
      integer, intent(in) :: candidate, n, n_units
      real(dp), intent(in) :: points(3, n), radii(n), scales(N_LAYER), unit(3, n_units)
      integer, intent(in) :: n_unit(N_LAYER), unit_at(N_LAYER)
      integer, intent(out) :: centre
      real(dp), intent(out) :: scale, x, y, z
      integer :: k, layer, rest, u
      layer = 1
      do k = 2, N_LAYER
         ! unit_at(k)*n is where layer k starts: every layer has n spheres of the same count
         if (candidate >= unit_at(k)*n) layer = k
      end do
      rest = candidate - unit_at(layer)*n
      centre = rest/n_unit(layer) + 1
      u = unit_at(layer) + rest - (centre - 1)*n_unit(layer) + 1
      scale = scales(layer)
      x = points(1, centre) + radii(centre)*scale*unit(1, u)
      y = points(2, centre) + radii(centre)*scale*unit(2, u)
      z = points(3, centre) + radii(centre)*scale*unit(3, u)
   end subroutine candidate_point

   ! ------------------------------------------------------------------ the potential

   subroutine electron_attraction(b, density, npt, grid, block_points, attraction, table, error, pairs)
      !! sum_{mu nu} D_mu,nu <mu|1/|r - r_g||nu> at every point: minus the electrons' potential
      !!
      !! `grid` and `attraction` are on the device, and the result is left there.
      type(trc_basis_t), intent(in) :: b
      integer, intent(in) :: npt, block_points
      real(dp), intent(in) :: density(b%nao, b%nao), grid(3, npt)
      real(dp), intent(inout) :: attraction(npt)
      type(step_table_t), intent(inout) :: table
      type(error_t), intent(inout) :: error
      type(trc_pairlist_t), intent(in), optional :: pairs

      type(trc_basis_t) :: b_device
      type(trc_pairlist_t) :: own
      type(timer_type) :: clock
      if (b%on_device .and. present(pairs)) then
         call attraction_blocks(b, pairs, density, npt, grid, block_points, attraction, table, error)
      else if (b%on_device) then
         call step_on(ST_SETUP, clock)
         call own%build(b, PAIR_THRESH)
         call own%to_device()
         call step_off(table, ST_SETUP, clock)
         call attraction_blocks(b, own, density, npt, grid, block_points, attraction, table, error)
         call own%release()
      else
         ! The kernel reads the basis on the device; a caller outside an SCF may hand over a host-only one.
         b_device = b
         b_device%on_device = .false.
         call b_device%to_device()
         call own%build(b_device, PAIR_THRESH)
         call own%to_device()
         call attraction_blocks(b_device, own, density, npt, grid, block_points, attraction, table, error)
         call own%release()
         call b_device%release()
      end if
   end subroutine electron_attraction

   subroutine attraction_blocks(b, pairs, density, npt, grid, block_points, attraction, table, error)
      !! `electron_attraction` with `b` and its pair list on the device, one launch per block of points
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pairs
      integer, intent(in) :: npt, block_points
      real(dp), intent(in) :: density(b%nao, b%nao), grid(3, npt)
      real(dp), intent(inout) :: attraction(npt)
      type(step_table_t), intent(inout) :: table
      type(error_t), intent(inout) :: error

      type(timer_type) :: clock
      real(dp), allocatable :: zeta(:)
      integer(int64) :: resident, free, budget
      integer :: block, first, last, n_chunk, n_pair

      call step_on(ST_SETUP, clock)
      n_pair = pairs%npair
      n_chunk = max(1, (n_pair + PCM_PAIR_CHUNK - 1)/PCM_PAIR_CHUNK)
      ! What the device still has to take beside the block: the density and the fit's five vectors to come
      resident = 8_int64*int(b%nao, int64)**2 + 40_int64*npt
      budget = 8*BLOCK_ITEMS
      free = device_memory_free_bytes()
      if (free >= 0) budget = min(budget, (free - resident)/2)
      block = int(max(1_int64, min(int(npt, int64), budget/(8_int64*n_chunk + 8))))
      if (block_points > 0) block = min(block_points, npt)
      call step_off(table, ST_SETUP, clock)
      if (.not. device_memory_fits(error, "damping: the potential on "//to_string(npt)//" grid points", &
                                   resident + int(block, int64)*(8_int64*n_chunk + 8))) return

      call step_on(ST_TO_DEVICE, clock)
      allocate (zeta(block), source=POINT_ZETA)
      !$acc enter data copyin(density, zeta)
      call step_off(table, ST_TO_DEVICE, clock)

      call step_on(ST_POTENTIAL, clock)
      do first = 1, npt, block
         last = min(first + block - 1, npt)
         call trc_pcm_potential(b, pairs, last - first + 1, grid(1, first), zeta, density, attraction(first))
      end do
      call step_off(table, ST_POTENTIAL, clock)

      call step_on(ST_FROM_DEVICE, clock)
      !$acc exit data delete(density, zeta)
      call step_off(table, ST_FROM_DEVICE, clock)
   end subroutine attraction_blocks

   ! ------------------------------------------------------------------ the fit

   pure function fits_on_device(opts, npt) result(on_device)
      type(trc_damping_options_t), intent(in) :: opts
      integer, intent(in) :: npt
      logical :: on_device
      on_device = opts%fit_route == DAMP_FIT_DEVICE
#ifdef TRC_DEVICE
      if (opts%fit_route == DAMP_FIT_AUTO) on_device = npt >= DEVICE_MIN_POINTS
#endif
   end function fits_on_device

   subroutine fit_both(centres, npt, grid, attraction, opts, damping, table, error)
      !! Both damping functions against one target
      !!
      !! `grid` and `attraction` are on the device; `grid` is current on the host too unless `fits_on_device`.
      type(trc_damping_centres_t), intent(in) :: centres
      integer, intent(in) :: npt
      real(dp), intent(in) :: grid(3, npt), attraction(npt)
      type(trc_damping_options_t), intent(in) :: opts
      type(trc_damping_t), intent(out) :: damping
      type(step_table_t), intent(inout) :: table
      type(error_t), intent(inout) :: error

      type(timer_type) :: clock
      type(fit_plan_t) :: plan
      real(dp), allocatable :: points(:, :), dipole(:, :), quadrupole(:, :), base(:)
      integer :: n

      plan%on_device = fits_on_device(opts, npt)
      plan%max_sweeps = opts%max_sweeps
      plan%show_progress = opts%show_progress
      plan%levels = opts%probe_levels
      if (plan%levels == 0) plan%levels = merge(DEVICE_LEVELS, 1, plan%on_device)
      n = size(centres%points, 2)
      allocate (points(3, n), source=centres%points)
      allocate (dipole(3, n), source=centres%dipole)
      allocate (quadrupole(N_QUADRUPOLE, n), source=centres%quadrupole)
      allocate (base(npt))

      call step_on(ST_FOLD, clock)
      !$acc enter data copyin(points, dipole, quadrupole) create(base)
      call fold_kernel(n, points, dipole, quadrupole, npt, grid, attraction, base)
      !$acc exit data delete(points, dipole, quadrupole)
      call step_off(table, ST_FOLD, clock)
      if (.not. plan%on_device) then
         call step_on(ST_FROM_DEVICE, clock)
         !$acc update self(base)
         call step_off(table, ST_FROM_DEVICE, clock)
      end if

      damping%n_points = npt
      call step_on(ST_FIT_EXP, clock)
      plan%kind = DAMP_EXPONENTIAL
      call fit_one(plan, centres, npt, grid, base, damping%exponential, error)
      call step_off(table, ST_FIT_EXP, clock)
      call step_on(ST_FIT_GAUSS, clock)
      plan%kind = DAMP_GAUSSIAN
      call fit_one(plan, centres, npt, grid, base, damping%gaussian, error)
      call step_off(table, ST_FIT_GAUSS, clock)
      !$acc exit data delete(base)
   end subroutine fit_both

   subroutine fold_kernel(n, points, dipole, quadrupole, npt, grid, attraction, base)
      !! What no exponent changes, once for both functions: the undamped multipoles minus the density's potential
      integer, intent(in) :: n, npt
      real(dp), intent(in) :: points(3, n), dipole(3, n), quadrupole(N_QUADRUPOLE, n), grid(3, npt), attraction(npt)
      real(dp), intent(out) :: base(npt)
      integer :: g
      do concurrent(g=1:npt)
         base(g) = attraction(g) + undamped_part(TRC_DC_INDEX(g), n, points, dipole, quadrupole, npt, grid)
      end do
   end subroutine fold_kernel

   pure function undamped_part(g, n, points, dipole, quadrupole, npt, grid) result(v)
      !! Every centre's dipole and quadrupole at grid point `g`
      !$acc routine seq
      integer, intent(in) :: g, n, npt
      real(dp), intent(in) :: points(3, n), dipole(3, n), quadrupole(N_QUADRUPOLE, n), grid(3, npt)
      real(dp) :: v
      real(dp) :: x, y, z, rinv2, rinv3, along, trace
      integer :: k
      v = 0.0_dp
      do k = 1, n
         x = grid(1, g) - points(1, k)
         y = grid(2, g) - points(2, k)
         z = grid(3, g) - points(3, k)
         rinv2 = 1.0_dp/(x*x + y*y + z*z)
         rinv3 = rinv2*sqrt(rinv2)
         along = quadrupole(1, k)*x*x + quadrupole(2, k)*y*y + quadrupole(3, k)*z*z &
                 + 2.0_dp*(quadrupole(4, k)*x*y + quadrupole(5, k)*x*z + quadrupole(6, k)*y*z)
         trace = quadrupole(1, k) + quadrupole(2, k) + quadrupole(3, k)
         v = v + rinv3*(dipole(1, k)*x + dipole(2, k)*y + dipole(3, k)*z + 1.5_dp*along*rinv2 - 0.5_dp*trace)
      end do
   end function undamped_part

   subroutine fit_one(plan, centres, npt, grid, base, fit, error)
      !! metalquicha's `fit_screening` loop. `total` is the residual with every centre in, `rest` with all but the current.
      type(fit_plan_t), intent(in) :: plan
      type(trc_damping_centres_t), intent(in) :: centres
      integer, intent(in) :: npt
      real(dp), intent(in) :: grid(3, npt), base(npt)
      type(trc_damping_fit_t), intent(inout) :: fit
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: points(:, :), electronic(:), alpha(:)
      real(dp), allocatable :: total(:), rest(:), monopole(:), argument(:), slots(:)
      real(dp) :: rises(2**DAMP_MAX_LEVELS - 1)
      real(dp) :: best, before, low, high, mid, trial, misfit, rise
      integer :: chunk, n_chunk, k, kind, level, n, n_level, n_pair, node, step, sweep
      logical :: on_device
      type(trc_progress_t) :: progress

      if (error%has_error()) return
      kind = plan%kind
      on_device = plan%on_device
      n = size(centres%points, 2)
      chunk = max(CHUNK_MIN, (npt + N_CHUNK_MAX - 1)/N_CHUNK_MAX)
      n_chunk = (npt + chunk - 1)/chunk
      allocate (points(3, n), source=centres%points)
      allocate (electronic(n), source=centres%electronic)
      allocate (alpha(n), source=merge(ALPHA_MIDPOINT, ALPHA_ATOM, centres%atoms(2, :) > 0))
      allocate (total(npt), rest(npt), monopole(npt), argument(npt), slots(n_chunk*max(2, 2**plan%levels - 1)))
      if (on_device) then
         !$acc enter data copyin(points, electronic, alpha) create(total, rest, monopole, argument, slots)
      end if

      call sum_centres(on_device, kind, n, points, electronic, alpha, npt, grid, base, total)
      call sum_squares(on_device, chunk, n_chunk, npt, total, slots, best)
      ! Of all the sweeps allowed: a fit that converges stops before it gets there.
      call progress%start("  "//PREFIX//":   "//trim(merge("exponential", "Gaussian   ", kind == DAMP_EXPONENTIAL))// &
                          " fit, centre", n*plan%max_sweeps, plan%show_progress)
      sweeps: do sweep = 1, plan%max_sweeps
         fit%sweeps = sweep
         if (sweep > 1) then
            ! From the exponents again, so that a sweep's additions and subtractions do not pile up
            if (on_device) then
               !$acc update device(alpha)
            end if
            call sum_centres(on_device, kind, n, points, electronic, alpha, npt, grid, base, total)
         end if
         before = best
         over_centres: do k = 1, n
            call split_centre(on_device, kind, points(1, k), points(2, k), points(3, k), electronic(k), alpha(k), npt, grid, &
                              total, rest, monopole, argument)
            low = ALPHA_MIN
            high = ALPHA_MAX
            step = 0
            search: do while (step < MAX_STEPS .and. high - low >= ALPHA_TOL)
               n_level = min(plan%levels, MAX_STEPS - step)
               n_pair = 2**n_level - 1
               call probe(on_device, n_pair, low, high, chunk, n_chunk, npt, rest, monopole, argument, slots, rises)
               ! Down the tree of brackets the launch evaluated, one golden-section step a level
               node = 1
               do level = 1, n_level
                  if (high - low < ALPHA_TOL) exit
                  call golden_points(low, high, mid, trial)
                  if (rises(node) > 0.0_dp) then
                     high = trial
                     node = 2*node
                  else
                     low = mid
                     node = 2*node + 1
                  end if
               end do
               step = step + n_level
            end do search
            trial = 0.5_dp*(low + high)
            call settle(on_device, alpha(k), trial, chunk, n_chunk, npt, rest, monopole, argument, slots, misfit, rise)
            if (rise < 0.0_dp) then
               best = misfit
               alpha(k) = trial
               call join_centre(on_device, alpha(k), npt, rest, monopole, argument, total)
            end if
            call progress%update((sweep - 1)*n + k)
         end do over_centres
         if (before - best < SWEEP_TOL) then
            fit%converged = .true.
            exit sweeps
         end if
      end do sweeps
      if (on_device) then
         !$acc exit data delete(points, electronic, alpha, total, rest, monopole, argument, slots)
      end if

      ! A NaN loses every comparison above and would come out as the starting exponents after one "converged" sweep.
      if (.not. best < huge(1.0_dp)) then
         fit%converged = .false.
         call error%set(ERROR_VALIDATION, "damping: the misfit is not a finite number; a multipole, the potential or a "// &
                        "coordinate is not, or a grid point lies on a centre")
         return
      end if
      fit%rms = best
      call move_alloc(alpha, fit%alpha)
   end subroutine fit_one

   pure subroutine golden_points(low, high, mid, trial)
      !! The two exponents a step compares
      !$acc routine seq
      real(dp), intent(in) :: low, high
      real(dp), intent(out) :: mid, trial
      mid = low + GOLDEN*(high - low)
      trial = high - GOLDEN*(high - low)
   end subroutine golden_points

   pure subroutine probe_pair(node, low, high, mid, trial)
      !! The two exponents that node `node` of the tree of brackets that starts at [low, high] compares
      !!
      !! Node 1 is the bracket itself, node 2i the bracket after a step from node i that lowered its top, 2i + 1 after one
      !! that raised its bottom. The bits of a node under its leading one are therefore the way to it.
      !$acc routine seq
      integer, intent(in) :: node
      real(dp), intent(in) :: low, high
      real(dp), intent(out) :: mid, trial
      real(dp) :: bottom, top
      integer :: bit
      bottom = low
      top = high
      call golden_points(bottom, top, mid, trial)
      do bit = DAMP_MAX_LEVELS - 2, 0, -1
         if (node < 2**(bit + 1)) cycle
         if (btest(node, bit)) then
            bottom = mid
         else
            top = trial
         end if
         call golden_points(bottom, top, mid, trial)
      end do
   end subroutine probe_pair

   subroutine probe(on_device, n_pair, low, high, chunk, n_chunk, npt, rest, monopole, argument, slots, rises)
      !! For nodes 1 ... `n_pair` of the bracket's tree, how much the sum of squares rises from the lower to the higher
      !! exponent
      logical, intent(in) :: on_device
      integer, intent(in) :: n_pair, chunk, n_chunk, npt
      real(dp), intent(in) :: low, high
      real(dp), intent(in) :: rest(npt), monopole(npt), argument(npt)
      real(dp), intent(inout) :: slots(n_pair*n_chunk)
      real(dp), intent(inout) :: rises(n_pair)
      integer :: c, t, n_item

      n_item = n_pair*n_chunk
      if (on_device) then
         do concurrent(t=1:n_item)
            slots(t) = probe_item(TRC_DC_INDEX(t), n_pair, low, high, chunk, npt, rest, monopole, argument)
         end do
         !$acc update self(slots(1:n_item))
      else
         do t = 1, n_item
            slots(t) = probe_item(t, n_pair, low, high, chunk, npt, rest, monopole, argument)
         end do
      end if
      rises = 0.0_dp
      do c = 0, n_chunk - 1
         rises = rises + slots(c*n_pair + 1:(c + 1)*n_pair)
      end do
   end subroutine probe

   pure function root_mean_square(n_chunk, npt, slots) result(rms)
      !! The runs' sums of squares added in order, as a misfit in kcal/mol
      integer, intent(in) :: n_chunk, npt
      real(dp), intent(in) :: slots(n_chunk)
      real(dp) :: rms
      integer :: c
      rms = 0.0_dp
      do c = 1, n_chunk
         rms = rms + slots(c)
      end do
      rms = HARTREE_TO_KCALMOL*sqrt(rms/real(npt, dp))
   end function root_mean_square

   pure function probe_item(t, n_pair, low, high, chunk, npt, rest, monopole, argument) result(rise)
      !! One pair's rise over one run of points; the pair is the fast index
      !$acc routine seq
      integer, intent(in) :: t, n_pair, chunk, npt
      real(dp), intent(in) :: low, high
      real(dp), intent(in) :: rest(npt), monopole(npt), argument(npt)
      real(dp) :: rise
      real(dp) :: mid, trial
      integer :: c
      c = (t - 1)/n_pair
      call probe_pair(t - c*n_pair, low, high, mid, trial)
      rise = run_rise(c + 1, mid, trial, chunk, npt, rest, monopole, argument)
   end function probe_item

   pure function run_rise(c, from, to, chunk, npt, rest, monopole, argument) result(rise)
      !! The sum over run `c` of the squared residual at exponent `to` minus the one at `from`, as a product
      !$acc routine seq
      integer, intent(in) :: c, chunk, npt
      real(dp), intent(in) :: from, to
      real(dp), intent(in) :: rest(npt), monopole(npt), argument(npt)
      real(dp) :: rise
      real(dp) :: decay_from, decay_to
      integer :: g
      rise = 0.0_dp
      do g = (c - 1)*chunk + 1, min(c*chunk, npt)
         decay_from = exp(-from*argument(g))
         decay_to = exp(-to*argument(g))
         rise = rise + monopole(g)*(decay_from - decay_to)* &
                (2.0_dp*rest(g) + monopole(g)*(2.0_dp - decay_from - decay_to))
      end do
   end function run_rise

   subroutine settle(on_device, from, to, chunk, n_chunk, npt, rest, monopole, argument, slots, misfit, rise)
      !! The misfit at exponent `to`, kcal/mol, and how much the sum of squares rises on the way there from `from`
      logical, intent(in) :: on_device
      real(dp), intent(in) :: from, to
      integer, intent(in) :: chunk, n_chunk, npt
      real(dp), intent(in) :: rest(npt), monopole(npt), argument(npt)
      real(dp), intent(inout) :: slots(n_chunk, 2)
      real(dp), intent(out) :: misfit, rise
      integer :: t
      if (on_device) then
         do concurrent(t=1:n_chunk)
            slots(t, 1) = run_squares(TRC_DC_INDEX(t), to, chunk, npt, rest, monopole, argument)
            slots(t, 2) = run_rise(TRC_DC_INDEX(t), from, to, chunk, npt, rest, monopole, argument)
         end do
         !$acc update self(slots(1:n_chunk, 1:2))
      else
         do t = 1, n_chunk
            slots(t, 1) = run_squares(t, to, chunk, npt, rest, monopole, argument)
            slots(t, 2) = run_rise(t, from, to, chunk, npt, rest, monopole, argument)
         end do
      end if
      misfit = root_mean_square(n_chunk, npt, slots(:, 1))
      rise = 0.0_dp
      do t = 1, n_chunk
         rise = rise + slots(t, 2)
      end do
   end subroutine settle

   pure function run_squares(c, alpha, chunk, npt, rest, monopole, argument) result(s)
      !! The sum over run `c` of the squared residual at exponent `alpha`
      !$acc routine seq
      integer, intent(in) :: c, chunk, npt
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: rest(npt), monopole(npt), argument(npt)
      real(dp) :: s
      real(dp) :: residual
      integer :: g
      s = 0.0_dp
      do g = (c - 1)*chunk + 1, min(c*chunk, npt)
         residual = rest(g) + monopole(g)*(1.0_dp - exp(-alpha*argument(g)))
         s = s + residual*residual
      end do
   end function run_squares

   subroutine sum_squares(on_device, chunk, n_chunk, npt, total, slots, rms)
      !! The misfit of a residual that is complete
      logical, intent(in) :: on_device
      integer, intent(in) :: chunk, n_chunk, npt
      real(dp), intent(in) :: total(npt)
      real(dp), intent(inout) :: slots(n_chunk)
      real(dp), intent(out) :: rms
      integer :: t
      if (on_device) then
         do concurrent(t=1:n_chunk)
            slots(t) = square_item(TRC_DC_INDEX(t), chunk, npt, total)
         end do
         !$acc update self(slots(1:n_chunk))
      else
         do t = 1, n_chunk
            slots(t) = square_item(t, chunk, npt, total)
         end do
      end if
      rms = root_mean_square(n_chunk, npt, slots)
   end subroutine sum_squares

   pure function square_item(t, chunk, npt, total) result(s)
      !$acc routine seq
      integer, intent(in) :: t, chunk, npt
      real(dp), intent(in) :: total(npt)
      real(dp) :: s
      integer :: g
      s = 0.0_dp
      do g = (t - 1)*chunk + 1, min(t*chunk, npt)
         s = s + total(g)*total(g)
      end do
   end function square_item

   subroutine sum_centres(on_device, kind, n, points, electronic, alpha, npt, grid, base, total)
      !! total = base + every centre's damped monopole
      logical, intent(in) :: on_device
      integer, intent(in) :: kind, n, npt
      real(dp), intent(in) :: points(3, n), electronic(n), alpha(n), grid(3, npt), base(npt)
      real(dp), intent(inout) :: total(npt)
      integer :: g
      if (on_device) then
         do concurrent(g=1:npt)
            call damped_monopoles(TRC_DC_INDEX(g), kind, n, points, electronic, alpha, npt, grid, total(g))
            total(g) = total(g) + base(g)
         end do
      else
         do g = 1, npt
            call damped_monopoles(g, kind, n, points, electronic, alpha, npt, grid, total(g))
            total(g) = total(g) + base(g)
         end do
      end if
   end subroutine sum_centres

   pure subroutine damped_monopoles(g, kind, n, points, electronic, alpha, npt, grid, v)
      !! sum_k q_k/r_k f(r_k) at grid point `g`
      !$acc routine seq
      integer, intent(in) :: g, kind, n, npt
      real(dp), intent(in) :: points(3, n), electronic(n), alpha(n), grid(3, npt)
      real(dp), intent(out) :: v
      real(dp) :: r2, r, argument, acc
      integer :: k
      acc = 0.0_dp
      do k = 1, n
         r2 = (grid(1, g) - points(1, k))**2 + (grid(2, g) - points(2, k))**2 + (grid(3, g) - points(3, k))**2
         r = sqrt(r2)
         argument = r
         if (kind == DAMP_GAUSSIAN) argument = r2
         acc = acc + electronic(k)/r*(1.0_dp - exp(-alpha(k)*argument))
      end do
      v = acc
   end subroutine damped_monopoles

   subroutine split_centre(on_device, kind, cx, cy, cz, charge, alpha, npt, grid, total, rest, monopole, argument)
      !! Take one centre out of `total`, and lay out what its own term needs so that a probe costs one exponential a point
      logical, intent(in) :: on_device
      integer, intent(in) :: kind, npt
      real(dp), intent(in) :: cx, cy, cz, charge, alpha
      real(dp), intent(in) :: grid(3, npt), total(npt)
      real(dp), intent(inout) :: rest(npt), monopole(npt), argument(npt)
      integer :: g
      if (on_device) then
         do concurrent(g=1:npt)
            call split_item(TRC_DC_INDEX(g), kind, cx, cy, cz, charge, alpha, npt, grid, total, rest(g), monopole(g), &
                            argument(g))
         end do
      else
         do g = 1, npt
            call split_item(g, kind, cx, cy, cz, charge, alpha, npt, grid, total, rest(g), monopole(g), argument(g))
         end do
      end if
   end subroutine split_centre

   pure subroutine split_item(g, kind, cx, cy, cz, charge, alpha, npt, grid, total, rest, monopole, argument)
      !$acc routine seq
      integer, intent(in) :: g, kind, npt
      real(dp), intent(in) :: cx, cy, cz, charge, alpha
      real(dp), intent(in) :: grid(3, npt), total(npt)
      real(dp), intent(out) :: rest, monopole, argument
      real(dp) :: r2, r, x
      r2 = (grid(1, g) - cx)**2 + (grid(2, g) - cy)**2 + (grid(3, g) - cz)**2
      r = sqrt(r2)
      x = r
      if (kind == DAMP_GAUSSIAN) x = r2
      monopole = charge/r
      argument = x
      rest = total(g) - charge/r*(1.0_dp - exp(-alpha*x))
   end subroutine split_item

   subroutine join_centre(on_device, alpha, npt, rest, monopole, argument, total)
      !! Put the current centre back with its new exponent
      logical, intent(in) :: on_device
      real(dp), intent(in) :: alpha
      integer, intent(in) :: npt
      real(dp), intent(in) :: rest(npt), monopole(npt), argument(npt)
      real(dp), intent(inout) :: total(npt)
      integer :: g
      if (on_device) then
         do concurrent(g=1:npt)
            total(g) = rest(g) + monopole(g)*(1.0_dp - exp(-alpha*argument(g)))
         end do
      else
         do g = 1, npt
            total(g) = rest(g) + monopole(g)*(1.0_dp - exp(-alpha*argument(g)))
         end do
      end if
   end subroutine join_centre

end module trc_esp_damping
