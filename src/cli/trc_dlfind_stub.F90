!
! The --opt stub for a build with TERCO_ENABLE_DLFIND=OFF (the default --
! see that option's own comment in the root CMakeLists.txt). Same public
! interface as app/trc_dlfind_bridge.F90 (the TERCO_ENABLE_DLFIND=ON
! build), so app/main.F90 never branches on which of the two it was built
! against: it calls trc_dlfind_available() first and, finding it false,
! refuses --opt with a message instead of ever calling trc_dlfind_optimize.
!
! fpm compiles every file under src/ and cannot skip this one. A fpm build
! that opts in to DL-FIND (docs/sphinx/install.md, fpm) defines TERCO_ENABLE_DLFIND and gets
! the real bridge from src/opt/; the guard keeps the two modules from
! colliding. CMake compiles this file only with TERCO_ENABLE_DLFIND off.
#ifndef TERCO_ENABLE_DLFIND
module trc_dlfind_bridge
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr
   use pic_types, only: dp
   implicit none
   private

   public :: trc_dlfind_available
   public :: TRC_OPT_COORDS_CARTESIAN, TRC_OPT_COORDS_HDLC, TRC_OPT_COORDS_HDLC_TC, &
             TRC_OPT_COORDS_DLC, TRC_OPT_COORDS_DLC_TC
   public :: TRC_OPT_GUESS_DENSITY, TRC_OPT_GUESS_PROJECTED, TRC_OPT_GUESS_NONE
   public :: TRC_OPT_ALG_SD, TRC_OPT_ALG_CG_AUTO, TRC_OPT_ALG_CG, TRC_OPT_ALG_LBFGS, &
             TRC_OPT_ALG_PRFO, TRC_OPT_ALG_NR, TRC_OPT_ALG_DAMPED
   public :: TRC_OPT_TARGET_MINIMUM, TRC_OPT_TARGET_SADDLE
   public :: TRC_OPT_SADDLE_PRFO, TRC_OPT_SADDLE_DIMER
   public :: TRC_OPT_HESS_TERCO, TRC_OPT_HESS_DLFIND
   public :: TRC_OPT_HUPD_NONE, TRC_OPT_HUPD_POWELL, TRC_OPT_HUPD_BOFILL, TRC_OPT_HUPD_BFGS
   public :: TRC_OPT_LINE_AUTO, TRC_OPT_LINE_SCALING, TRC_OPT_LINE_ENERGY_TRUST, TRC_OPT_LINE_GRADIENT_TRUST
   public :: TRC_OPT_ALG_STOCHASTIC, TRC_OPT_ALG_GENETIC
   public :: TRC_OPT_NEB_FREE, TRC_OPT_NEB_PERP, TRC_OPT_NEB_FROZEN
   public :: TRC_OPT_CONS_BOND, TRC_OPT_CONS_ANGLE, TRC_OPT_CONS_TORSION, TRC_OPT_CONS_CARTESIAN, TRC_OPT_CONS_BOND_DIFF
   public :: trc_opt_constraint_t
   public :: trc_opt_options_t, trc_opt_result_t
   public :: trc_dlfind_optimize
   public :: TRC_OPT_STEP_HEADER, TRC_OPT_STEP_RULE

   character(len=*), parameter :: TRC_OPT_STEP_HEADER = &
      "      step              E(total)             dE        max|g|        rms|g|  SCF it    t (s)"
      !! Same text as app/trc_dlfind_bridge.F90's own (never actually
      !! printed here: trc_dlfind_optimize above always fails before any
      !! step runs) -- kept so app/main.F90's opt_summary links against
      !! either backend without an #ifdef.
   character(len=len(TRC_OPT_STEP_HEADER)), parameter :: TRC_OPT_STEP_RULE = &
      "   -----------------------------------------------------------------------------------------"

   integer, parameter :: TRC_OPT_COORDS_CARTESIAN = 0, TRC_OPT_COORDS_HDLC = 1, TRC_OPT_COORDS_HDLC_TC = 2, &
                         TRC_OPT_COORDS_DLC = 3, TRC_OPT_COORDS_DLC_TC = 4
   integer, parameter :: TRC_OPT_GUESS_DENSITY = 0, TRC_OPT_GUESS_PROJECTED = 1, TRC_OPT_GUESS_NONE = 2
   integer, parameter :: TRC_OPT_ALG_SD = 0, TRC_OPT_ALG_CG_AUTO = 1, TRC_OPT_ALG_CG = 2, TRC_OPT_ALG_LBFGS = 3, &
                         TRC_OPT_ALG_PRFO = 10, TRC_OPT_ALG_NR = 20, TRC_OPT_ALG_DAMPED = 30
   integer, parameter :: TRC_OPT_TARGET_MINIMUM = 0, TRC_OPT_TARGET_SADDLE = 1
   integer, parameter :: TRC_OPT_SADDLE_PRFO = 0, TRC_OPT_SADDLE_DIMER = 1
   integer, parameter :: TRC_OPT_HESS_TERCO = 0, TRC_OPT_HESS_DLFIND = 1
   integer, parameter :: TRC_OPT_HUPD_NONE = 0, TRC_OPT_HUPD_POWELL = 1, TRC_OPT_HUPD_BOFILL = 2, &
                         TRC_OPT_HUPD_BFGS = 3
   integer, parameter :: TRC_OPT_LINE_AUTO = -1, TRC_OPT_LINE_SCALING = 0, TRC_OPT_LINE_ENERGY_TRUST = 1, &
                         TRC_OPT_LINE_GRADIENT_TRUST = 2
   integer, parameter :: TRC_OPT_ALG_STOCHASTIC = 51, TRC_OPT_ALG_GENETIC = 52
   integer, parameter :: TRC_OPT_NEB_FREE = 0, TRC_OPT_NEB_PERP = 1, TRC_OPT_NEB_FROZEN = 2
   integer, parameter :: TRC_OPT_CONS_BOND = 1, TRC_OPT_CONS_ANGLE = 2, TRC_OPT_CONS_TORSION = 3, &
                         TRC_OPT_CONS_CARTESIAN = 4, TRC_OPT_CONS_BOND_DIFF = 5

   type :: trc_opt_constraint_t
      integer :: kind = 0
      integer :: a = 0, b = 0, c = 0, d = 0
   end type trc_opt_constraint_t

   type :: trc_opt_options_t
      integer :: coords_kind = TRC_OPT_COORDS_CARTESIAN
      integer :: guess_kind = TRC_OPT_GUESS_DENSITY
      integer(c_int) :: fallback_guess_kind = 2_c_int
      integer :: maxiter = 100
      real(dp) :: gtol = 4.5e-4_dp
      logical :: rimp2 = .false.
      logical :: tddft = .false.
      real(dp) :: tddft_gap_warn = 0.005_dp
      logical :: tddft_strict = .false.
      integer :: algorithm = TRC_OPT_ALG_LBFGS
      integer :: target_kind = TRC_OPT_TARGET_MINIMUM
      integer :: saddle_method = TRC_OPT_SADDLE_PRFO
      logical :: connect = .false.
      logical :: is_linear = .false.
      integer :: hessian_source = TRC_OPT_HESS_TERCO
      integer :: hessian_update = -1
      integer :: max_updates = -1
      integer :: zero_modes = -1
      real(dp) :: soft_modes = -1.0_dp
      real(dp) :: max_step = -1.0_dp
      integer :: linesearch = TRC_OPT_LINE_AUTO
      real(dp) :: scalestep = -1.0_dp
      integer :: lbfgs_memory = -1
      real(dp) :: etol = -1.0_dp
      integer :: print_level = -1
      logical :: neb = .false.
      integer :: neb_images = -1
      real(dp) :: neb_spring = -1.0_dp
      logical :: neb_climb = .false.
      integer :: neb_endpoints = TRC_OPT_NEB_PERP
      real(dp), allocatable :: neb_product(:, :)
      real(dp), allocatable :: neb_via(:, :, :)
      logical :: neb_shared_density = .false.
      type(trc_opt_constraint_t), allocatable :: constraints(:)
      integer :: po_pop_size = -1, po_maxcycle = -1, po_init_pop_size = -1, po_nsave = -1, po_distribution = -1
      integer :: po_reset = -1
      real(dp) :: po_radius = -1.0_dp, po_contraction = -1.0_dp, po_tolerance_r = -1.0_dp, po_tolerance_g = -1.0_dp, &
                  po_mutation_rate = -1.0_dp, po_death_rate = -1.0_dp, po_scalefac = -1.0_dp
      integer :: seed = huge(0)
      character(len=:), allocatable :: opt_xyz_path
      character(len=:), allocatable :: traj_xyz_path
      character(len=:), allocatable :: json_path
      character(len=:), allocatable :: geometry_path
      character(len=:), allocatable :: coords_name
      character(len=:), allocatable :: guess_name
   end type trc_opt_options_t

   type :: trc_opt_result_t
      logical :: converged = .false.
      logical :: failed = .false.
      character(len=:), allocatable :: message
      integer :: refusal_status = 0
      integer :: steps = 0
      integer :: energy_evaluations = 0
      integer :: hessian_evaluations = 0
      integer :: state_changes = 0, gap_warnings = 0
      real(dp) :: final_energy = 0.0_dp
      real(dp) :: final_gmax = 0.0_dp
      real(dp) :: final_grms = 0.0_dp
      real(dp), allocatable :: final_coords(:, :)
      integer :: n_traj = 0
      real(dp), allocatable :: traj_energy(:)
      real(dp), allocatable :: traj_coords(:, :, :)
      integer :: total_scf_iterations = 0
      logical :: have_ts = .false.
      real(dp) :: ts_energy = 0.0_dp
      real(dp) :: ts_gmax = 0.0_dp, ts_grms = 0.0_dp
      logical :: ts_converged = .false.
      real(dp), allocatable :: ts_coords(:, :)
      logical :: have_minimum_plus = .false., have_minimum_minus = .false.
      real(dp) :: minimum_plus_energy = 0.0_dp, minimum_minus_energy = 0.0_dp
      real(dp) :: minimum_plus_gmax = 0.0_dp, minimum_plus_grms = 0.0_dp
      real(dp) :: minimum_minus_gmax = 0.0_dp, minimum_minus_grms = 0.0_dp
      logical :: minimum_plus_converged = .false., minimum_minus_converged = .false.
      real(dp), allocatable :: minimum_plus_coords(:, :), minimum_minus_coords(:, :)
      logical :: have_neb = .false.
      integer :: neb_n_images = 0
      real(dp), allocatable :: neb_image_energy(:)
      real(dp), allocatable :: neb_image_coords(:, :, :)
      integer :: neb_climb_image = 0
      integer, allocatable :: neb_scf_iterations_per_image(:)
   end type trc_opt_result_t

contains

   pure function trc_dlfind_available() result(ok)
      !! Always false: this is the TERCO_ENABLE_DLFIND=OFF build.
      logical :: ok
      ok = .false.
   end function trc_dlfind_available

   subroutine trc_dlfind_optimize(handle, n, z, residues_in, coords, opts, res)
      !! Never actually called -- app/main.F90 checks trc_dlfind_available()
      !! before this point and refuses --opt itself. Present anyway (rather
      !! than left out of this stub) so the two bridge sources keep IDENTICAL
      !! public interfaces and main.F90 need not know which one it was built
      !! against; calling it regardless is a refusal, not a crash, in case a
      !! future caller skips the availability check.
      type(c_ptr), intent(in) :: handle
      integer, intent(in) :: n
      integer, intent(in) :: z(n)
      integer, intent(in) :: residues_in(n)
      real(dp), intent(in) :: coords(3, n)
      type(trc_opt_options_t), intent(in) :: opts
      type(trc_opt_result_t), intent(out) :: res
      res%failed = .true.
      res%message = "terco was built with -DTERCO_ENABLE_DLFIND=OFF (the default): "// &
                    "--opt needs libdlfind. Reconfigure with -DTERCO_ENABLE_DLFIND=ON, or under fpm "// &
                    "opt in as docs/sphinx/install.md (fpm) shows."
   end subroutine trc_dlfind_optimize

end module trc_dlfind_bridge
#endif
