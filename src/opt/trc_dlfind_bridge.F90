!
! terco's side of DL-FIND: it fills libdlfind's spec/parameter block, maps the
! seven DL-FIND callbacks onto a terco context handle, and turns the result into
! a trc_opt_result_t. The callback contract is taken from libdlfind's own sources.
!
! Never compiled into libterco. It is built as libterco_opt (TERCO_ENABLE_DLFIND=ON)
! so that DL-FIND's LGPL-3.0-or-later licence and its error stop (dlf_error) stay
! out of libterco. terco's CLI and the C ABI in include/terco_opt.h share this one
! driver. With the option off, src/cli/trc_dlfind_stub.F90 supplies the interface.
!
! One optimisation at a time: DL-FIND callbacks take no user-data argument, so the
! system lives in module save state, reset at the start of each run. `active` guards
! against overlapping runs.
!
! Convergence is judged here, not by DL-FIND: the max Cartesian gradient component
! of the last accepted step against opts%gtol, as --opt-gtol documents. DL-FIND's
! internal test uses internal-coordinate gradients that are not reported.
!
! Step counting: single-state minimisers and saddle searches count one step per
! dlf_put_coords(switch=1) cycle. NEB counts one frame per path cycle, keyed off the
! last image. Global searches (iopt 51/52) take energy and coordinates from a small
! ring buffer of candidate evaluations, because the last gradient evaluated is
! usually not the reported point.
!
! Exposed: sd, cg, cg-auto, lbfgs, damped, nr, P-RFO (minimum or saddle), dimer,
! connect (task 1011), all five icoord families, external Hessians, NEB and CI-NEB
! (icoord 100-199), frozen atoms (spec = -1), HDLC/DLC constraints, and global search.
! NEB uses a warm-start density per image: the shared context holds whichever image
! ran last, so reading its density would start from the wrong state (measured on
! HCN<->HNC against one shared density, test/standalone/bench_opt_neb_warmstart.F90).
! Needs the libdlfind pin with terco patches (86ca316 fixes a missing kiter argument
! in dlf_parallel_opt.f90; 3c27977 allocates xcoords2 for connect with prfo).
!
! Not exposed: imultistate (needs excited-state gradients), imicroiter (needs an MM
! engine), qTS/instanton (needs a full Hessian per image, 10-40 FD Hessians up front),
! ntasks > 1, restart/dump, a second coordinate set, constraint target values (DL-FIND
! fixes them to the start geometry), and the dimer rotation tuning.
!
! Compiled only with TERCO_ENABLE_DLFIND, which src/opt/CMakeLists.txt sets on terco_opt.
#ifdef TERCO_ENABLE_DLFIND
module trc_dlfind_bridge
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_char, c_ptr, c_funptr, c_funloc, c_loc, &
                                          c_null_ptr, c_associated
   use pic_types, only: dp
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_capi, only: trc_set_geometry, trc_run_scf, trc_run_gradient, trc_gradient, &
                       trc_energy, trc_converged, trc_iterations, trc_nspin, trc_nao, &
                       trc_set_guess, trc_density, trc_message, trc_run_hessian, trc_hessian, &
                       trc_run_rimp2, trc_check_rimp2_gradient, trc_check_gradient_upfront, trc_symmetry_requested, &
                       trc_run_rccsd, trc_check_rccsd_gradient, &
                       trc_run_tddft, trc_check_tddft, trc_tddft_energy, trc_tddft_nroots, trc_tddft_energies, &
                       trc_tddft_character, trc_tddft_target_root, &
                       trc_symmetry_suppress_default, TRC_OK, TRC_ERR_NOCONV, TRC_ERR_UNSUPPORTED, TRC_GUESS_GIVEN, &
                       TRC_GUESS_PROJECTED
   ! trc_opt_io, not trc_app (src/cli/trc_app.F90): this module is built into
   ! libterco_opt, which must not depend on app/ -- CODE_STRUCTURE.md's
   ! "entry points are leaves" rule, and the only way a caller outside
   ! terco's own build (cyclone) could ever link this at all. trc_opt_io
   ! carries its OWN small copies of these (see that file's own header for
   ! why duplicating three file-writers was preferred over moving them and
   ! leaving app/main.F90's non-opt CLI code without opt_io_f_string/opt_io_set_env in a
   ! TERCO_ENABLE_DLFIND=OFF build).
   use trc_tddft_run, only: trc_tddft_run_pair_label
   use trc_opt_io, only: opt_io_f_string, opt_io_set_env, opt_io_write_opt_xyz_frame, &
                         opt_io_write_traj_xyz_frames, opt_io_write_opt_failure_json, trc_opt_failure_t
   implicit none
   private

   public :: trc_dlfind_available
   public :: trc_opt_watch_t, trc_opt_judge_followed_state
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

   ! --opt-coords: terco's own enum (main.F90), equal by construction to
   ! DL-FIND's own icoord base (0-4) so cb_get_params needs no translation
   ! table -- only the dimer/NEB offsets (+100, +220, ...) are added on
   ! top, below.
   integer, parameter :: TRC_OPT_COORDS_CARTESIAN = 0, TRC_OPT_COORDS_HDLC = 1, TRC_OPT_COORDS_HDLC_TC = 2, &
                         TRC_OPT_COORDS_DLC = 3, TRC_OPT_COORDS_DLC_TC = 4

   integer, parameter :: TRC_OPT_GUESS_DENSITY = 0, TRC_OPT_GUESS_PROJECTED = 1, TRC_OPT_GUESS_NONE = 2
      !! --opt-guess: the previous step's converged density (TRC_GUESS_GIVEN,
      !! fetched with trc_density before the geometry moves) or its
      !! orbitals re-orthonormalised in the new overlap (TRC_GUESS_PROJECTED,
      !! needs no density fetch at all, see scf_at_geometry's own comment).
      !! TRC_OPT_GUESS_NONE re-runs `fallback_guess_kind` (ordinarily
      !! SAD/SADQ) at every step, the mqc baseline the warm-start
      !! measurement compares the other two against; not reachable from
      !! --opt-guess (only "density" and "projected" are), used only by
      !! that measurement itself.

   ! --opt-algorithm: equal to DL-FIND's own iopt (dl-find.f90's own
   ! inline table; iopt==9/51/52/40 are never offered -- see this
   ! module's header comment's "NOT exposed" list).
   integer, parameter :: TRC_OPT_ALG_SD = 0, TRC_OPT_ALG_CG_AUTO = 1, TRC_OPT_ALG_CG = 2, TRC_OPT_ALG_LBFGS = 3, &
                         TRC_OPT_ALG_PRFO = 10, TRC_OPT_ALG_NR = 20, TRC_OPT_ALG_DAMPED = 30

   integer, parameter :: TRC_OPT_TARGET_MINIMUM = 0, TRC_OPT_TARGET_SADDLE = 1
   integer, parameter :: TRC_OPT_SADDLE_PRFO = 0, TRC_OPT_SADDLE_DIMER = 1
   integer, parameter :: TRC_OPT_HESS_TERCO = 0, TRC_OPT_HESS_DLFIND = 1
      !! --opt-init-hessian: terco's own analytic-from-FD Cartesian
      !! Hessian through cb_get_hessian (inithessian 0), or DL-FIND's own
      !! two-point finite difference of the gradients it is already
      !! requesting (inithessian 2; DL-FIND's own fallback whenever
      !! cb_get_hessian declines, so "dlfind" here and a decline are the
      !! same inithessian value -- the CLI value is honoured by never
      !! calling trc_run_hessian at all when it is set, not just by
      !! declining after the fact).
   integer, parameter :: TRC_OPT_HUPD_NONE = 0, TRC_OPT_HUPD_POWELL = 1, TRC_OPT_HUPD_BOFILL = 2, &
                         TRC_OPT_HUPD_BFGS = 3
      !! --opt-hessian-update: equal to DL-FIND's own `update`.
   integer, parameter :: TRC_OPT_LINE_AUTO = -1, TRC_OPT_LINE_SCALING = 0, TRC_OPT_LINE_ENERGY_TRUST = 1, &
                         TRC_OPT_LINE_GRADIENT_TRUST = 2
      !! --opt-linesearch: equal to DL-FIND's own `iline` (AUTO leaves
      !! DL-FIND's own default, which depends on iopt).

   ! --opt-algorithm stochastic/genetic: equal to DL-FIND's own iopt, same
   ! convention as TRC_OPT_ALG_SD etc above (dlf_parallel_opt.f90 -- iopt/10
   ! == 5 is its own dispatch, confirmed single-task-safe: "call this
   ! subroutine even if glob%ntasks == 1", iimage fixed at 1).
   integer, parameter :: TRC_OPT_ALG_STOCHASTIC = 51, TRC_OPT_ALG_GENETIC = 52

   ! --opt-neb-endpoints: the icoord "tens" digit for a NEB run (icoord =
   ! 100 + 10*this + coord_base, verified against dl-find.f90's own
   ! icoord/10==1X dispatch and dlf_default's icoord=-1 fallback, which
   ! picks 110 -- "perpendicular" -- whenever nimage>1, so that is this
   ! enum's own default too).
   integer, parameter :: TRC_OPT_NEB_FREE = 0, TRC_OPT_NEB_PERP = 1, TRC_OPT_NEB_FROZEN = 2

   ! --opt-constrain's own type codes: DL-FIND's `icons(1,:)` (verified by
   ! reading libdlfind's dlf_hdlc_constraint.f90%assign_cons directly --
   ! type in slot 1, atom indices in slots 2-5, NOT the other way around).
   ! CARTESIAN's slot 4 carries the NEGATED component (x=1,y=2,z=3 here;
   ! assign_cons reads mcomp = -icons(4,:)); BOND_DIFF uses only 3 atoms
   ! (i,j,k: bond(i,j) - bond(j,k) held fixed), slot 5 unused.
   integer, parameter :: TRC_OPT_CONS_BOND = 1, TRC_OPT_CONS_ANGLE = 2, TRC_OPT_CONS_TORSION = 3, &
                         TRC_OPT_CONS_CARTESIAN = 4, TRC_OPT_CONS_BOND_DIFF = 5

   type :: trc_opt_constraint_t
      !! One --opt-constrain entry. Atom indices are 1-based, into the SAME
      !! atom order as the geometry; unused slots stay 0. There is no
      !! target-value slot: libdlfind's own assign_cons always takes the
      !! constrained value from the START geometry (vconstr is hardcoded to
      !! 0.0 inside dlf_hdlc_interface.f90's own caller of assign_cons, with
      !! no path from api_dl_find's `spec` to override it) -- "the
      !! constrained value is the start geometry's" is not a choice this
      !! bridge makes, it is the only thing DL-FIND's own public interface
      !! can do.
      integer :: kind = 0   !! TRC_OPT_CONS_*
      integer :: a = 0, b = 0, c = 0, d = 0
         !! bond: a,b. angle: a,b,c (b is the vertex). torsion: a,b,c,d
         !! (b-c is the central bond). cartesian: a = atom, d = component
         !! (1=x,2=y,3=z; negated when written into icons -- see above).
         !! bond-difference: a,b,c (bond(a,b) - bond(b,c)), d unused.
   end type trc_opt_constraint_t

   ! DL-FIND's own numbering (api_dl_find's icoord/iopt/task/switch) that
   ! this module itself adds on top of the CLI-facing enums above -- see
   ! libdlfind's src/dl-find.f90 and src/dlf_task.f90.
   integer(c_int), parameter :: DLF_COORDS_DIMER_BASE = 220_c_int
      !! Dimer method, rotation by line search with extrapolation (the
      !! family DL-FIND's own dlf_task.f90 picks for an unspecified TS
      !! search): icoord = 220 + the inner coordinate system's own base
      !! (0 cartesian ... 4 dlc-tc).
   integer(c_int), parameter :: DLF_INITHESS_EXTERNAL = 0, DLF_INITHESS_TWO_POINT = 2
   integer(c_int), parameter :: DLF_PUT_STEP = 1, DLF_PUT_TS = 3, DLF_PUT_MIN_PLUS = 4, DLF_PUT_MIN_MINUS = 5
      !! cb_put_coords's own `switch` (dlf_task.f90's task-1011 case):
      !! 1 an ordinary accepted step; 3 the transition structure (also
      !! the final answer of a plain, non-connect P-RFO/dimer search); 4
      !! and 5 the two downhill minima a `connect` run adds afterwards.
   integer(c_int), parameter :: DLF_PUT_GLOBAL_BEST = -1_c_int
      !! --opt-algorithm genetic's own final answer (dlf_parallel_opt.f90's
      !! po_nsave-slot report after its cycles loop, switch = -i, lowest
      !! energy first) -- stochastic reports through DLF_PUT_STEP instead
      !! (dlf_stoch_endcycle calls dlf_put_coords with switch 1 directly,
      !! mid-loop, once it converges or printf>=2).
   integer(c_int), parameter :: DLF_TASK_CONNECT = 1011_c_int
   integer, parameter :: MSG_LEN = 1024
      !! trc_message's own buffer length convention (app/main.F90's `api`)
   integer, parameter :: ACCEPT_ALWAYS = 0, ACCEPT_ENERGY = 1
      !! This bridge's own replica of DL-FIND's default `iline` rule --
      !! see accept_rule's own comment, below.

   type :: trc_opt_options_t
      integer :: coords_kind = TRC_OPT_COORDS_CARTESIAN
      integer :: guess_kind = TRC_OPT_GUESS_DENSITY
      integer(c_int) :: fallback_guess_kind = 2_c_int
         !! trc_capi's TRC_GUESS_* (default 2 = TRC_GUESS_SAD) -- what a
         !! warm-started SCF that failed to converge retries from once,
         !! before this step is declared failed. The CLI sets this to
         !! whatever --guess already resolved (sad/sadq/gwh/core/sap), so
         !! the retry lands on the same guess a non-optimisation run of
         !! this molecule would have used.
      integer :: maxiter = 100
      real(dp) :: gtol = 4.5e-4_dp
      logical :: rimp2 = .false.
         !! Run trc_run_rimp2 after every converged SCF (--rimp2, or a
         !! double hybrid, whose PT2 term is RI-MP2): the energy DL-FIND
         !! sees is then trc_energy's correlated total, E_ref + E_RI-MP2 or
         !! a double hybrid's E_KS + c_os E_os + c_ss E_ss, and the gradient
         !! trc_run_gradient's derivative of that same energy -- never the
         !! SCF energy paired with a correlated gradient. Every evaluation
         !! runs through scf_at_geometry, so NEB images and cb_get_hessian's
         !! trc_run_hessian (which reruns RI-MP2 at each displacement when
         !! the context holds a result) are covered too.
      logical :: rccsd = .false.
         !! Run trc_run_rccsd after every converged SCF (--riccsd, --riccsd-t, trc_opt_set_rccsd):
         !! the energy DL-FIND sees is then trc_energy's E_RHF + E_RI-CCSD, or RI-CCSD(T) when
         !! trc_set_rccsd asked for the triples, and the gradient trc_run_gradient's derivative of
         !! it. An RI-CCSD that does not converge, or a (T) that fails, fails the evaluation:
         !! trc_energy would otherwise be the SCF's, or the RI-CCSD's without its (T).
      logical :: tddft = .false.
         !! Run trc_run_tddft after every converged SCF (--tddft, trc_opt_set_tddft): the
         !! energy DL-FIND sees is then trc_tddft_energy's, E_SCF + omega of the root
         !! trc_set_tddft named as its target, and the gradient trc_run_gradient's derivative
         !! of that same energy. The followed state is watched: a warning when the target root
         !! lies within `tddft_gap_warn` of another solved root, or when its dominant orbital
         !! pair (trc_tddft_character) differs from the last accepted step's (not checked in a NEB run, whose
         !! images are different geometries by design).
      real(dp) :: tddft_gap_warn = 0.005_dp
         !! Hartree; see `tddft`. Zero switches the gap warning off.
      logical :: tddft_strict = .false.
         !! A change of the followed root's dominant orbital pair since the last accepted step (a sign that the
         !! states swapped) fails the evaluation instead of warning; see `trc_opt_judge_followed_state`. The failure
         !! is DL-FIND's failed evaluation: the last accepted geometry, the trajectory and the JSON are written, and
         !! the run ends (as for an SCF that does not converge). Not checked in a NEB run.

      ! --- algorithm, saddle-search target and Hessian handling ---------
      integer :: algorithm = TRC_OPT_ALG_LBFGS
      integer :: target_kind = TRC_OPT_TARGET_MINIMUM
      integer :: saddle_method = TRC_OPT_SADDLE_PRFO
      logical :: connect = .false.
      logical :: is_linear = .false.
         !! Geometric test on the START geometry (main.F90's own
         !! collinearity check -- no mass or Hessian needed yet); used
         !! only to pick zero_modes' own default below.
      integer :: hessian_source = TRC_OPT_HESS_TERCO
      integer :: hessian_update = -1    !! sentinel: leave DL-FIND's own default (Bofill)
      integer :: max_updates = -1       !! sentinel: leave DL-FIND's own default (50)
      integer :: zero_modes = -1        !! sentinel: see cb_get_params' own auto-default
      real(dp) :: soft_modes = -1.0_dp  !! sentinel: leave DL-FIND's own default (disabled)
      real(dp) :: max_step = -1.0_dp    !! sentinel: leave DL-FIND's own default (0.5 Bohr)
      integer :: linesearch = TRC_OPT_LINE_AUTO
      real(dp) :: scalestep = -1.0_dp   !! sentinel: leave DL-FIND's own default (1.0)
      integer :: lbfgs_memory = -1      !! sentinel: leave DL-FIND's own default
      real(dp) :: etol = -1.0_dp        !! sentinel: leave DL-FIND's own default (tolerance/450)
      integer :: print_level = -1       !! sentinel: follow this process's own logger level

      ! --- NEB / climbing-image NEB (icoord 100-199) ------------------------
      logical :: neb = .false.
      integer :: neb_images = -1        !! sentinel: DL-FIND's own default (10); its own `nimage` directly
      real(dp) :: neb_spring = -1.0_dp  !! sentinel: DL-FIND's own default (0.01 Eh/Bohr^2); its own `nebk` directly
      logical :: neb_climb = .false.
      integer :: neb_endpoints = TRC_OPT_NEB_PERP
      real(dp), allocatable :: neb_product(:, :)   !! (3, natm) Bohr: the second (product) endpoint
      real(dp), allocatable :: neb_via(:, :, :)
         !! (3, natm, n_via) Bohr: intermediate frames handed to DL-FIND
         !! as EXTRA known points along the path (coords2/nframe > 1,
         !! dlf_neb.f90's own "do iframe=1,min(nframe,nimage-1)" loop,
         !! verified directly), in order, BEFORE neb_product -- a bent
         !! via point for two collinear endpoints (--opt-neb-via), so
         !! DL-FIND's own linear-transit guess does not pass one atom
         !! straight through another (see this module's own header).
         !! Unallocated or zero-size: no via points, exactly today's
         !! single-product-endpoint behaviour.
      logical :: neb_shared_density = .false.
         !! Benchmark-only (bench_opt_neb_warmstart.F90; not reachable from
         !! the CLI): warm-start every image from whatever density the
         !! context happens to hold at the time, the way a single-state run
         !! would, instead of each image keeping its OWN stored density --
         !! kept only so the two can be measured against each other.

      ! --- internal-coordinate constraints -----------------------------------
      type(trc_opt_constraint_t), allocatable :: constraints(:)

      ! --- global optimisation (iopt 51/52) ----------------------------------
      ! Sentinels throughout: -1/-1.0 leaves DL-FIND's own default (dl-
      ! find.f90's own inline defaults, not a separate dlf_default_set
      ! routine -- see this module's own header for the numbers).
      integer :: po_pop_size = -1, po_maxcycle = -1, po_init_pop_size = -1, po_nsave = -1, po_distribution = -1
      integer :: po_reset = -1
      real(dp) :: po_radius = -1.0_dp, po_contraction = -1.0_dp, po_tolerance_r = -1.0_dp, po_tolerance_g = -1.0_dp, &
                  po_mutation_rate = -1.0_dp, po_death_rate = -1.0_dp, po_scalefac = -1.0_dp
      integer :: seed = huge(0)
         !! --opt-seed: DLF_PO_SEED, set in THIS process's own environment
         !! (trc_app%app_set_env) right before api_dl_find runs below --
         !! dlf_parallel_opt.f90's own only path to a reproducible seed
         !! (see this module's own header). Sentinel huge(0): no call to
         !! opt_io_set_env at all, so a run that did not ask for a seed leaves
         !! DLF_PO_SEED alone -- an unrelated value already in the
         !! environment (another terco_cli invocation's leftover, in the
         !! same shell) IS then read by dlf_parallel_opt.f90, which reads it
         !! unconditionally once it is set; only this bridge's choice to
         !! call opt_io_set_env or not controls whether that happens.
      character(len=:), allocatable :: opt_xyz_path   !! unallocated/"" = do not write
      character(len=:), allocatable :: traj_xyz_path  !! unallocated/"" = do not write
      character(len=:), allocatable :: json_path      !! unallocated/"" = no --json requested
      character(len=:), allocatable :: geometry_path  !! for the failure JSON's "geometry" field
      character(len=:), allocatable :: coords_name    !! "cartesian"/"hdlc"/.../"dlc-tc", for the failure JSON
      character(len=:), allocatable :: guess_name     !! "density"/"projected", for the failure JSON
   end type trc_opt_options_t

   type :: trc_opt_result_t
      logical :: converged = .false.
      logical :: failed = .false.
      character(len=:), allocatable :: message
      integer :: refusal_status = 0
         !! Non-zero: the run was refused before DL-FIND started, nothing
         !! was evaluated, and this is the trc_capi status of the refusal
         !! (trc_check_rimp2_gradient's, for trc_opt_options_t%rimp2).
      integer :: steps = 0               !! ACCEPTED geometries (cb_put_coords, this module's own
                                          !! replica of DL-FIND's test_acceptance/the always-accept
                                          !! rule for the algorithm in use -- see cb_put_coords)
      integer :: energy_evaluations = 0  !! every cb_get_gradient call, rejected trials included
      integer :: hessian_evaluations = 0  !! every cb_get_hessian call that actually ran trc_run_hessian
      integer :: state_changes = 0
         !! --tddft: evaluations (rejected line-search trials included) at which the followed root's dominant
         !! orbital pair differed from the last accepted step's, i.e. the state-change warnings logged.
      integer :: gap_warnings = 0
         !! --tddft: the gap warnings logged (another root within `tddft_gap_warn` of the followed one), one per
         !! root and evaluation.
      real(dp) :: final_energy = 0.0_dp
      real(dp) :: final_gmax = 0.0_dp
      real(dp) :: final_grms = 0.0_dp
      real(dp), allocatable :: final_coords(:, :)     !! (3, natm), Bohr -- the last ACCEPTED geometry;
                                                       !! a connect run's TS when one was found (below)
      integer :: n_traj = 0
      real(dp), allocatable :: traj_energy(:)
      real(dp), allocatable :: traj_coords(:, :, :)   !! (3, natm, n_traj), Bohr -- ACCEPTED steps only
      integer :: total_scf_iterations = 0
         !! Sum of trc_iterations over every evaluation, rejected trials included. This is the
         !! figure the warm-start comparison uses (--opt-guess density, projected, and none).
      ! --opt-connect (task 1011): the transition state (switch 3) and both downhill minima
      ! (switches 4/5) are reported in addition to final_energy/final_coords, which stay the
      ! transition structure. Each carries its own convergence verdict and gradient, snapshotted
      ! when its sub-search ends.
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
      ! --opt-neb's own path: the final (converged) chain, BOTH endpoints
      ! included, the scratch climbing-image slot (DL-FIND's own nimage-th
      ! position) excluded -- see trc_dlfind_bridge's header for why.
      logical :: have_neb = .false.
      integer :: neb_n_images = 0                        !! DL-FIND's nimage - 1
      real(dp), allocatable :: neb_image_energy(:)       !! (neb_n_images)
      real(dp), allocatable :: neb_image_coords(:, :, :)  !! (3, natm, neb_n_images)
      integer :: neb_climb_image = 0
         !! argmax(neb_image_energy) -- the highest-energy point on the
         !! converged path; with --opt-neb-climb this IS the climbing
         !! image DL-FIND refined, so it is also this run's own TS estimate.
      integer, allocatable :: neb_scf_iterations_per_image(:)   !! (neb_n_images): the warm-start measurement
   end type trc_opt_result_t

   type :: trc_opt_watch_t
      !! What `trc_opt_judge_followed_state` reads and keeps for one excited-state evaluation. `ref_hole` and
      !! `ref_particle` are the dominant orbital pair of the followed root at the last accepted step (0: none yet,
      !! the first evaluation is the reference and is not compared); `gap_warn` and `strict` are the options of the
      !! same names. The counters accumulate over the run. The roots of the evaluation: `omega` (Eh), and for each
      !! root its dominant orbital pair `hole` / `particle` (counted from the HOMO and the LUMO) and the weight of
      !! that pair.
      integer :: followed = 1
      real(dp), allocatable :: omega(:), weight(:)
      integer, allocatable :: hole(:), particle(:)
      integer :: ref_hole = 0, ref_particle = 0
      real(dp) :: gap_warn = 0.005_dp
      logical :: strict = .false.
      integer :: n_gap_warnings = 0
      integer :: n_state_changes = 0
   end type trc_opt_watch_t

   interface
      subroutine api_dl_find(nvarin, nvarin2, nspec, master, &
                             c_dlf_error, c_dlf_get_gradient, c_dlf_get_hessian, &
                             c_dlf_get_multistate_gradients, c_dlf_get_params, &
                             c_dlf_put_coords, c_dlf_update) bind(C, name="api_dl_find")
         !! libdlfind's own single entry point, declared here by hand
         !! rather than taken from its .mod -- see
         !! cmake/modules/Findlibdlfind.cmake's own header for why (the
         !! two projects may be built by different Fortran compilers).
         import :: c_int, c_funptr
         implicit none
         integer(c_int), value :: nvarin   !! 3*natm
         integer(c_int), value :: nvarin2  !! second coordinate array's length; 0, nothing offered
         integer(c_int), value :: nspec    !! length of the integer `spec` array
         integer(c_int), value :: master   !! 1: this task leads (and is the only task in) the run
         type(c_funptr), value :: c_dlf_error, c_dlf_get_gradient, c_dlf_get_hessian, &
                                  c_dlf_get_multistate_gradients, c_dlf_get_params, &
                                  c_dlf_put_coords, c_dlf_update
      end subroutine api_dl_find
   end interface

   ! --- module `save` state the seven callbacks share -----------------------
   logical, save :: active = .false.
   type(c_ptr), save :: context = c_null_ptr
   integer, save :: natm = 0
   integer, allocatable, save :: residues(:), znuc(:)
   real(dp), allocatable, save :: start_coords(:, :)
   type(trc_opt_options_t), save :: cur_opts
   integer, save :: followed_hole = 0, followed_particle = 0
   !! The dominant orbital pair of the followed TDDFT root at the last ACCEPTED step (0: none yet).
   integer, save :: pending_hole = 0, pending_particle = 0
   !! The same at the latest evaluation, which becomes the accepted one in `consider_step` (a line-search trial
   !! that is rejected must not move the reference).
   integer, save :: n_gap_warnings = 0, n_state_changes = 0
   !! The warnings logged by `watch_followed_state` over the run (`trc_opt_result_t%gap_warnings`, `%state_changes`).
   logical, save :: have_prev_scf = .false.
   integer(c_int), save :: cached_nspin = 1_c_int
   logical, save :: eval_failed = .false.
   character(len=512), save :: eval_fail_msg = ""
   integer, save :: n_evals = 0, n_steps = 0, n_hess_evals = 0, total_scf_iters = 0
   logical, save :: have_result = .false.
   real(dp), save :: latest_energy = 0.0_dp
   real(dp), allocatable, save :: latest_coords(:, :)
   real(dp), save :: last_gmax = 0.0_dp, last_grms = 0.0_dp
      !! THIS evaluation's own max/rms |g| (cb_get_gradient), whether or
      !! not it turns out accepted -- cb_put_coords reads these to decide
      !! what to snapshot into accepted_gmax/accepted_grms below. Never
      !! read directly by trc_dlfind_optimize's own result assembly: a run
      !! that stops right after a REJECTED trial would otherwise report
      !! that trial's gradient against an ACCEPTED geometry.
   integer, save :: last_niter = 0
   logical, save :: have_accepted_energy = .false.
   real(dp), save :: last_accepted_energy = 0.0_dp
      !! DL-FIND's own `glob%oldenergy`: an evaluation in an energy-based
      !! phase (accept_rule == ACCEPT_ENERGY, below) is accepted iff it is
      !! the first evaluation of its phase, or its energy is lower than
      !! this. Reset to "no accepted energy yet" at the start of each
      !! phase a `connect` run adds (the TS search, then each downhill
      !! minimisation DL-FIND resets its own trust radius/oldenergy for --
      !! see cb_put_coords' own comment on switches 3 and 4).
   real(dp), save :: accepted_gmax = 0.0_dp, accepted_grms = 0.0_dp
      !! The max/rms |g| of the last ACCEPTED evaluation IN THE CURRENT
      !! PHASE -- what trc_dlfind_optimize reports as final_gmax/final_grms
      !! (or, for a connect run, ts_gmax/minimum_plus_gmax/minimum_minus_gmax)
      !! and what the CLI's convergence verdict is tested against, never
      !! last_gmax/last_grms above.
   integer, save :: accept_rule = ACCEPT_ALWAYS
      !! Replicates DL-FIND's default iline rule (dlf_default_set in dl-find.f90, mirrored in
      !! cb_get_params):
      !!   ACCEPT_ENERGY for L-BFGS on non-dimer coordinates (iline=1, energy comparison).
      !!   ACCEPT_ALWAYS for P-RFO, NR, damped and dimer (iline=0; the trust radius in
      !!     dlf_formstep governs them) and for sd/cg/cg-auto (iline=2). The last is approximate:
      !!     its gradient-projection rule needs DL-FIND's internal-coordinate history, which a
      !!     Cartesian gradient alone cannot reproduce.
      !! connect's downhill phases always use ACCEPT_ENERGY (dlf_task.f90, task 1011).
   integer, parameter :: GLOBAL_EVAL_HIST = 4096
      !! Ring buffer capacity for the energy -> gradient lookup below --
      !! generous for --opt-global-pop-size * --opt-global-maxcycle
      !! (just memory, 4096*24 bytes).
   real(dp), save :: global_eval_energy(GLOBAL_EVAL_HIST) = 0.0_dp
   real(dp), save :: global_eval_gmax(GLOBAL_EVAL_HIST) = 0.0_dp
   real(dp), save :: global_eval_grms(GLOBAL_EVAL_HIST) = 0.0_dp
   integer, save :: global_eval_count = 0, global_eval_next = 1
      !! --opt-algorithm stochastic/genetic only. dlf_parallel_opt.f90 reports its best candidate
      !! with an energy and coordinates from an EARLIER evaluation, so last_gmax usually belongs to
      !! a different population member. Measured: check_opt_global.F90 reported "NOT converged"
      !! from the stale gradient while DL-FIND had already judged the reported candidate converged.
      !! A ring buffer keyed by energy, carried through unchanged, recovers the right gradient
      !! (push_global_eval/lookup_global_eval below).
   character(len=*), parameter :: TRC_OPT_STEP_HEADER = &
      "      step              E(total)             dE        max|g|        rms|g|  SCF it    t (s)"
      !! consider_step's own step-table header (printed once, mqc's own
      !! style: a label row, then bare aligned columns, never a label
      !! repeated on every data row) -- column widths match consider_
      !! step's own write format exactly. Public so app/main.F90's
      !! opt_summary can close the table with a rule of the same width
      !! once trc_dlfind_optimize returns (consider_step itself has no
      !! way to know which call is the last one).
   character(len=len(TRC_OPT_STEP_HEADER)), parameter :: TRC_OPT_STEP_RULE = &
      "   -----------------------------------------------------------------------------------------"
   type(timer_type), save :: step_clock
      !! consider_step's own "t (s)" column -- (re)started at the top of
      !! every trc_dlfind_optimize call (below), so step 1's own line
      !! times the FIRST evaluation too, not just the gap between later
      !! steps (the previous %start() sat at the BOTTOM of consider_step,
      !! so step 1 always read 0.0 s -- never started before it ran).
   integer, save :: traj_cap = 0, traj_n = 0
   real(dp), allocatable, save :: traj_e(:)
   real(dp), allocatable, save :: traj_xyz(:, :, :)
   real(dp), allocatable, save :: last_scf_xyz(:, :)
      !! The geometry scf_at_geometry last ran AND CONVERGED at -- lets
      !! cb_get_hessian skip re-running the SCF when DL-FIND asks for a
      !! Hessian at the point cb_get_gradient just converged (the common
      !! case for P-RFO/NR: the Hessian callback runs right after the step
      !! that needs it), rather than repeat the identical SCF.
   ! --opt-connect's own three structures (cb_put_coords's own switches
   ! 3/4/5, dlf_task.f90's task==1011 case): snapshotted as they arrive,
   ! independent of the ordinary step/trajectory bookkeeping above, which
   ! keeps running underneath each of the connect run's three sub-optimisations.
   logical, save :: have_ts = .false., have_min_plus = .false., have_min_minus = .false.
   real(dp), save :: ts_energy = 0.0_dp, min_plus_energy = 0.0_dp, min_minus_energy = 0.0_dp
   real(dp), save :: ts_gmax = 0.0_dp, ts_grms = 0.0_dp
   real(dp), save :: min_plus_gmax = 0.0_dp, min_plus_grms = 0.0_dp
   real(dp), save :: min_minus_gmax = 0.0_dp, min_minus_grms = 0.0_dp
   real(dp), allocatable, save :: ts_coords(:, :), min_plus_coords(:, :), min_minus_coords(:, :)

   ! --opt-neb's own module state: a per-DL-FIND-image warm-start density
   ! (indices 1..n_images_dlf -- the scratch climbing-image slot included,
   ! since cb_get_gradient is called with iimage=n_images_dlf too once
   ! climbing starts, verified against dl-find.f90/dlf_neb.f90), and the
   ! latest accepted geometry/energy per image. cb_put_coords carries no
   ! iimage of its own (verified: dl-find.f90 calls it once per image,
   ! right after that image's own cb_get_gradient, so `last_image` -- set
   ! by the gradient callback -- correctly attributes the put_coords call
   ! that follows it to the same image).
   logical, save :: opt_is_neb = .false.
   integer, save :: n_images_dlf = 0      !! DL-FIND's own nimage
   integer, save :: neb_n_via = 0         !! --opt-neb-via's own frame count (0: none)
   integer, save :: neb_n_frames = 0      !! coords2's own nframe: neb_n_via + 1 (the product), 0 outside --opt-neb
   integer, save :: last_image = 1        !! set by cb_get_gradient, read by cb_put_coords
   integer, save :: neb_prev_image = 0
      !! The previous cb_put_coords(switch=1) call's own `last_image`, for
      !! the NEB branch there to detect a new PATH CYCLE (the per-image
      !! index wrapping back down) rather than count every image's own
      !! report as its own accepted step -- see this module's own header,
      !! "ACCEPTED-STEP BOOKKEEPING".
   logical, allocatable, save :: have_prev_scf_img(:)
   integer(c_int), allocatable, save :: cached_nspin_img(:)
   real(c_double), allocatable, save :: image_densities(:, :)
      !! (nao*nao*nspin, n_images_dlf) -- grown from an initial size of 1
      !! the first time it is actually written (scf_at_geometry's own
      !! comment for why it cannot be sized any earlier).
   real(dp), allocatable, save :: neb_last_coords(:, :, :)    !! (3, natm, n_images_dlf)
   real(dp), allocatable, save :: neb_last_energy(:)          !! (n_images_dlf)
   real(dp), allocatable, save :: neb_last_gmax(:), neb_last_grms(:)   !! (n_images_dlf): that image's own last gradient
   real(dp), allocatable, save :: neb_last_grad(:, :, :)        !! (3, natm, n_images_dlf): that image's own raw gradient
   logical, allocatable, save :: neb_have_image(:)             !! (n_images_dlf)
   integer, allocatable, save :: neb_scf_iters(:)
      !! (n_images_dlf): running total per image, the warm-start measurement
   integer, allocatable, save :: icons_flat(:)                 !! --opt-constrain's own icons block, build_icons' output

contains

   pure function trc_dlfind_available() result(ok)
      !! Whether THIS build can optimise a geometry -- always true here;
      !! src/cli/trc_dlfind_stub.F90's own answer (the TERCO_ENABLE_DLFIND=OFF
      !! build) is always false, which is all app/main.F90 ever asks.
      logical :: ok
      ok = .true.
   end function trc_dlfind_available

   subroutine trc_dlfind_optimize(handle, n, z, residues_in, coords, opts, res)
      !! Minimise (or find a saddle on) the molecule already set up on
      !! `handle` (molecule, basis and method must already match
      !! `coords`/`z` -- this routine only ever moves atoms on it,
      !! through trc_set_geometry, never builds anything). The optimised
      !! geometry, energy and trajectory come back in `res`; `coords`
      !! itself is read-only (the starting point cb_get_params hands
      !! DL-FIND).
      type(c_ptr), intent(in) :: handle
      integer, intent(in) :: n
      integer, intent(in) :: z(n)
      integer, intent(in) :: residues_in(n)
         !! 1-based residue number per atom (connected components for
         !! --opt-coords hdlc/hdlc-tc, all 1 for cartesian/dlc/dlc-tc --
         !! app/main.F90's own job to build, trc_constants%trc_covalent_radius-based).
      real(dp), intent(in) :: coords(3, n)
      type(trc_opt_options_t), intent(in) :: opts
      type(trc_opt_result_t), intent(out) :: res

      integer(c_int) :: nvar, nvar2, nspec
      integer :: ncons_total, nimg

      ! An on/auto symmetry request runs in C1 under the optimiser, which moves
      ! the atoms between runs and so cannot share a standard frame with a
      ! symmetric SCF; an explicit one is refused just below.
      call trc_symmetry_suppress_default(handle)
      if (trc_symmetry_requested(handle)) then
         ! The optimiser moves the atoms between runs; a symmetric SCF moves them to
         ! a standard frame of its own. They would fight over the frame.
         res%failed = .true.
         res%message = "trc_dlfind_optimize: symmetry is not supported with geometry optimisation yet; "// &
                       "use symmetry = off"
         return
      end if
      if (active) then
         res%failed = .true.
         res%message = "trc_dlfind_optimize: an optimisation is already running on this process"
         return
      end if
      active = .true.
      call reset_optimize_state(handle, n, z, residues_in, coords, opts)

      ! --- --opt-constrain: expand into DL-FIND's own icons block ----------
      ! (type, atom1..atom4), a CARTESIAN entry expanded into three (one per
      ! component) -- dlf_hdlc_constraint.f90's own assign_cons, read
      ! directly rather than taken on trust: slot 1 is the type, slots 2-5
      ! the atom indices (NOT the other way around).
      call build_icons(opts%constraints, ncons_total)

      ! --- --opt-neb: a per-image warm-start density needs n_images_dlf
      ! fixed BEFORE api_dl_find runs (cb_get_gradient/cb_put_coords use it
      ! on every call), so this bridge resolves DL-FIND's own `nimage`
      ! default (10, dl-find.f90's own inline default block) itself here
      ! rather than leaving it a sentinel for DL-FIND to resolve AFTER
      ! cb_get_params returns, too late for this module's own arrays.
      opt_is_neb = opts%neb
      if (opt_is_neb) then
         nimg = opts%neb_images
         if (nimg < 3) nimg = 10
         n_images_dlf = nimg
         if (cur_opts%guess_kind == TRC_OPT_GUESS_PROJECTED .and. .not. opts%neb_shared_density) then
            ! TRC_GUESS_PROJECTED reads the CONTEXT's own last-converged
            ! orbitals (scf_at_geometry's own comment) -- a single shared
            ! slot, not one per image. For a genuine per-image warm start
            ! that is the wrong previous state once a second image has run,
            ! so NEB always warm-starts by density instead; --opt-guess
            ! projected is accepted but has no effect here.
            call global_logger%warning("--opt-neb: --opt-guess projected has no well-defined per-image "// &
                                       "meaning; warm-starting by density instead")
            cur_opts%guess_kind = TRC_OPT_GUESS_DENSITY
         end if
      else
         n_images_dlf = 1
      end if
      ! image_densities starts at size 1 and grows when a density is first persisted (scf_at_geometry).
      ! trc_nspin refuses until an SCF has run on this context, and none has at --opt start.
      ! Sizing the buffers from nao*nao*nspin up front left every per-image density as a zero
      ! placeholder, which forced a SAD guess on nearly every evaluation. Found by comparing two
      ! bench_opt_neb_warmstart.F90 runs. Never query the context before it has a result.
      call reset_image_state(n, n_images_dlf, 1)

      neb_n_via = 0
      if (opt_is_neb .and. allocated(opts%neb_via)) neb_n_via = size(opts%neb_via, 3)
      neb_n_frames = merge(1 + neb_n_via, 0, opt_is_neb)
         !! coords2's own frame count: the via points, in order, THEN the
         !! product endpoint -- dlf_neb.f90's own "do iframe=1,min(nframe,
         !! nimage-1)" loop treats every frame as a KNOWN point along the
         !! path, verified directly (not "nframe-1 via points plus a
         !! special last one": DL-FIND does not distinguish them, this
         !! bridge's own ordering is what makes the LAST frame the product).

      nvar = int(3*n, c_int)
      nvar2 = int(neb_n_frames*3*n, c_int)
         !! dl-find.f90's own check: nvarin2 == nframe*nat*3 (+ nweight +
         !! nmass + n_po_scaling, all 0 here); 0 outside --opt-neb -- no
         !! second structure for any other mode this bridge offers (no
         !! supplied dimer direction).
      nspec = int(3*n + 5*ncons_total, c_int)
         !! [residue(n), znuc(n), icons(5*ncons_total), micspec(n)] --
         !! dl-find.f90's own check: nspec == nat + nz + 5*ncons + 2*nconn + nat (nconn always 0 here).

      res%failed = .false.
      if (opt_is_neb) then
         ! A cheap pre-check, before DL-FIND ever runs: linear Cartesian
         ! interpolation between the start, any via points and the
         ! product can put one atom on top of another for two COLLINEAR
         ! endpoints (HCN<->HNC: H slides straight through C and N) --
         ! the overlap at that image is then singular, which used to
         ! reach LAPACK's own eigensolver and `error stop` there (src/
         ! core/trc_linalg.F90, src/scf/trc_scf_context.F90%sym_orthog --
         ! now a clean error either way, but this check means the user
         ! learns about the geometry, not a diagonalisation info code).
         call check_neb_initial_path(n, znuc, start_coords, opts%neb_via, opts%neb_product, n_images_dlf, &
                                     res%failed, res%message)
      end if
      if (.not. res%failed) then
         ! Every step runs the analytic gradient, and what the molecule,
         ! basis and ECP alone already refuse (l above the gradient kernels,
         ! a g function with an ECP attached) would refuse the first evaluation -- DL-FIND's
         ! `error stop` (fail_eval), which ends a C caller's process. Asked
         ! here, before any SCF, for the same reason as the RI-MP2 check
         ! below.
         block
            integer(c_int) :: st
            character(kind=c_char) :: message_buffer(MSG_LEN)
            st = trc_check_gradient_upfront(handle)
            if (st /= TRC_OK) then
               res%failed = .true.
               res%refusal_status = int(st)
               st = trc_message(handle, message_buffer, int(size(message_buffer), c_int))
               res%message = "geometry optimisation refused before its first step: "// &
                             opt_io_f_string(message_buffer)
            end if
         end block
      end if
      if (.not. res%failed .and. opts%rimp2) then
         ! Every step runs the RI-MP2 gradient; whatever refuses it refuses
         ! the first evaluation, and DL-FIND's only answer to a failed
         ! evaluation is `error stop` (fail_eval). Asked here, before any
         ! SCF, so the caller gets the refusal as a status instead
         ! (trc_opt_capi's trc_opt_run returns refusal_status).
         block
            integer(c_int) :: st
            character(kind=c_char) :: message_buffer(MSG_LEN)
            st = trc_check_rimp2_gradient(handle)
            if (st /= TRC_OK) then
               res%failed = .true.
               res%refusal_status = int(st)
               st = trc_message(handle, message_buffer, int(size(message_buffer), c_int))
               res%message = "geometry optimisation refused before its first step: "// &
                             opt_io_f_string(message_buffer)
            end if
         end block
      end if

      if (.not. res%failed .and. opts%rccsd .and. (opts%rimp2 .or. opts%tddft)) then
         ! The later run drops the earlier one's result (trc_run_rccsd), so which energy a step would
         ! have depends on the call order here, not on what the caller asked for.
         res%failed = .true.
         res%refusal_status = int(TRC_ERR_UNSUPPORTED)
         res%message = "geometry optimisation refused before its first step: RI-CCSD cannot be combined with "// &
                       "RI-MP2 or an excited state (choose one energy to optimise)"
      end if
      if (.not. res%failed .and. opts%rccsd .and. wants_terco_hessian(opts)) then
         ! As for the excited state below: trc_run_hessian refuses after an RI-CCSD.
         res%failed = .true.
         res%refusal_status = int(TRC_ERR_UNSUPPORTED)
         res%message = "geometry optimisation refused before its first step: an RI-CCSD optimisation cannot take "// &
                       "terco's own Hessian (hessian source terco) for a P-RFO saddle search or a Newton-"// &
                       "Raphson step; use the DL-FIND Hessian source (--opt-init-hessian dlfind)"
      end if
      if (.not. res%failed .and. opts%rccsd) then
         ! As for RI-MP2 above: a refusal at the first evaluation would be DL-FIND's `error stop`.
         block
            integer(c_int) :: st
            character(kind=c_char) :: message_buffer(MSG_LEN)
            st = trc_check_rccsd_gradient(handle)
            if (st /= TRC_OK) then
               res%failed = .true.
               res%refusal_status = int(st)
               st = trc_message(handle, message_buffer, int(size(message_buffer), c_int))
               res%message = "geometry optimisation refused before its first step: "// &
                             opt_io_f_string(message_buffer)
            end if
         end block
      end if
      if (.not. res%failed .and. opts%tddft .and. wants_terco_hessian(opts)) then
         ! terco's own finite-difference Hessian needs the gradient of the energy it differences, and the
         ! excited-state gradient has no Hessian (trc_run_hessian refuses after trc_run_tddft): cb_get_hessian would
         ! decline at every point and DL-FIND would quietly use its own finite differences instead.
         res%failed = .true.
         res%refusal_status = int(TRC_ERR_UNSUPPORTED)
         res%message = "geometry optimisation refused before its first step: an excited-state (tddft) optimisation "// &
                       "cannot take terco's own Hessian (hessian source terco) for a P-RFO saddle search or a Newton-"// &
                       "Raphson step; use the DL-FIND Hessian source (--opt-init-hessian dlfind)"
      end if
      if (.not. res%failed .and. opts%tddft) then
         ! Every step runs the excited-state gradient; whatever refuses it refuses
         ! the first evaluation, and DL-FIND's answer to that is `error stop`.
         block
            integer(c_int) :: st
            character(kind=c_char) :: message_buffer(MSG_LEN)
            st = trc_check_tddft(handle, 1_c_int)
            if (st /= TRC_OK) then
               res%failed = .true.
               res%refusal_status = int(st)
               st = trc_message(handle, message_buffer, int(size(message_buffer), c_int))
               res%message = "geometry optimisation refused before its first step: "// &
                             opt_io_f_string(message_buffer)
            end if
         end block
      end if

      if (.not. res%failed) then
         ! --opt-seed: libdlfind's dlf_parallel_opt.f90 reads DLF_PO_SEED from this process's
         ! environment (terco-patches 86ca316) in place of its wall-clock reseed. This is the only
         ! reproducible route for a global search. It is set right before api_dl_find, since the
         ! environment is read at the first seeding call. The same seed also reseeds the Fortran
         ! intrinsic generator, which dlf_dimer uses (random_number, no seed of its own) for its
         ! initial direction, so the dimer direction is reproducible too. Harmless for methods
         ! that never call random_number.
         if (opts%seed /= huge(0)) then
            call opt_io_set_env("DLF_PO_SEED", to_string(opts%seed))
            block
               integer :: nseed, i
               integer, allocatable :: seed_values(:)
               call random_seed(size=nseed)
               allocate (seed_values(nseed))
               seed_values = [(opts%seed + i, i=1, nseed)]
               call random_seed(put=seed_values)
            end block
         end if
         call trc_dlfind_citation()
         call api_dl_find(nvar, nvar2, nspec, 1_c_int, &
                          c_funloc(cb_error), c_funloc(cb_get_gradient), c_funloc(cb_get_hessian), &
                          c_funloc(cb_get_multistate_gradients), c_funloc(cb_get_params), &
                          c_funloc(cb_put_coords), c_funloc(cb_update))

         res%steps = n_steps
         res%energy_evaluations = n_evals
         res%hessian_evaluations = n_hess_evals
         res%state_changes = n_state_changes
         res%gap_warnings = n_gap_warnings
         res%total_scf_iterations = total_scf_iters
         if (eval_failed) then
            res%failed = .true.
            res%message = "geometry optimisation stopped: "//trim(eval_fail_msg)
         else if (.not. have_result) then
            ! DL-FIND reports a geometry through dlf_put_coords only when
            ! printf >= 1 -- leaving it at DL-FIND's own default of 0 lets
            ! a run converge with no geometry ever reported back, which
            ! is why cb_get_params always sets it to at least 1 below.
            ! Reaching here with have_result still false means
            ! api_dl_find returned without ever calling it.
            res%failed = .true.
            res%message = "DL-FIND returned without reporting a geometry"
         else
            ! latest_coords/latest_energy and accepted_gmax/accepted_grms are
            ! the last ACCEPTED evaluation's own (cb_put_coords), never
            ! whatever cb_get_gradient last happened to compute -- a run that
            ! stops right after a rejected trial must still report the
            ! accepted point.
            res%final_energy = latest_energy
            res%final_coords = latest_coords
            res%final_gmax = accepted_gmax
            res%final_grms = accepted_grms
            res%converged = accepted_gmax <= opts%gtol
         end if
         res%n_traj = traj_n
         if (traj_n > 0) then
            res%traj_energy = traj_e(1:traj_n)
            res%traj_coords = traj_xyz(:, :, 1:traj_n)
         end if

         res%have_ts = have_ts
         if (have_ts) then
            res%ts_energy = ts_energy
            res%ts_coords = ts_coords
            res%ts_gmax = ts_gmax
            res%ts_grms = ts_grms
            res%ts_converged = ts_gmax <= opts%gtol
            ! A connect run's primary answer is the TS, not whichever
            ! sub-optimisation happened to run last (the second downhill
            ! minimisation) -- override final_* with the TS SEARCH's own
            ! point AND its own convergence verdict/gradient, not the last
            ! downhill minimisation's (what final_gmax/final_grms/converged
            ! were set to above): a TS sub-search that never reached
            ! --opt-gtol must not report "converged" just because the two
            ! downhill minimisations after it did.
            if (opts%connect .and. .not. res%failed) then
               res%final_energy = ts_energy
               res%final_coords = ts_coords
               res%final_gmax = ts_gmax
               res%final_grms = ts_grms
               res%converged = res%ts_converged
            end if
         end if
         res%have_minimum_plus = have_min_plus
         if (have_min_plus) then
            res%minimum_plus_energy = min_plus_energy
            res%minimum_plus_coords = min_plus_coords
            res%minimum_plus_gmax = min_plus_gmax
            res%minimum_plus_grms = min_plus_grms
            res%minimum_plus_converged = min_plus_gmax <= opts%gtol
         end if
         res%have_minimum_minus = have_min_minus
         if (have_min_minus) then
            res%minimum_minus_energy = min_minus_energy
            res%minimum_minus_coords = min_minus_coords
            res%minimum_minus_gmax = min_minus_gmax
            res%minimum_minus_grms = min_minus_grms
            res%minimum_minus_converged = min_minus_gmax <= opts%gtol
         end if
      end if

      if (opt_is_neb .and. .not. res%failed) call neb_finalize_result(n, opts, res)

      active = .false.
      context = c_null_ptr
      if (allocated(znuc)) deallocate (znuc)
      if (allocated(residues)) deallocate (residues)
      if (allocated(start_coords)) deallocate (start_coords)
      if (allocated(latest_coords)) deallocate (latest_coords)
      if (allocated(traj_e)) deallocate (traj_e)
      if (allocated(traj_xyz)) deallocate (traj_xyz)
      if (allocated(ts_coords)) deallocate (ts_coords)
      if (allocated(min_plus_coords)) deallocate (min_plus_coords)
      if (allocated(min_minus_coords)) deallocate (min_minus_coords)
      if (allocated(last_scf_xyz)) deallocate (last_scf_xyz)
      call reset_image_state(0, 0, 1)
      opt_is_neb = .false.
      natm = 0
   end subroutine trc_dlfind_optimize

   subroutine trc_dlfind_citation()
      !! Log the DL-FIND acknowledgement: that this run uses it, how to cite
      !! it, and thanks to its helpers. Called once per optimisation from
      !! trc_dlfind_optimize, the one entry point both the CLI (--opt) and
      !! trc_opt_capi reach, so a library user gets it too. No rank test:
      !! the optimiser is a single-process path (see `active`) and the
      !! logger is terco's only console route. ASCII "Kaestner" because no
      !! other source file carries non-ASCII text, so every compiler and
      !! the linter see only 7-bit source.
      call global_logger%info("Geometry optimisation: DL-FIND (libdlfind)")
      call global_logger%info("Please cite: Johannes Kaestner, Joanne M. Carr, Thomas W. Keal, "// &
                              "Walter Thiel, Adrian Wander, and Paul Sherwood,")
      call global_logger%info("J. Phys. Chem. A, 2009, 113 (43), 11856-11865.")
      call global_logger%info("Thanks to Cyrille Lavigne (@clavigne), Ivan Pribec (@ivan-pi) and "// &
                              "Sebastian Ehlert (@awvwgk) for many helpful suggestions.")
   end subroutine trc_dlfind_citation

   subroutine reset_optimize_state(handle, n, z, residues_in, coords, opts)
      !! `trc_dlfind_optimize`'s own per-run reset of this module's `save`
      !! state, split out to keep that procedure under the length
      !! archcheck's `proc-length` flags. Every name assigned here but not
      !! a dummy argument is this module's own `save` state -- see that
      !! state's own declarations just above the `api_dl_find` interface.
      type(c_ptr), intent(in) :: handle
      integer, intent(in) :: n
      integer, intent(in) :: z(n)
      integer, intent(in) :: residues_in(n)
      real(dp), intent(in) :: coords(3, n)
      type(trc_opt_options_t), intent(in) :: opts

      context = handle
      natm = n
      if (allocated(znuc)) deallocate (znuc)
      if (allocated(residues)) deallocate (residues)
      if (allocated(start_coords)) deallocate (start_coords)
      allocate (znuc(n), source=z)
      allocate (residues(n), source=residues_in)
      allocate (start_coords(3, n), source=coords)
      cur_opts = opts
      have_prev_scf = .false.
      cached_nspin = 1
      eval_failed = .false.
      eval_fail_msg = ""
      n_evals = 0
      followed_hole = 0
      followed_particle = 0
      pending_hole = 0
      pending_particle = 0
      n_gap_warnings = 0
      n_state_changes = 0
      n_steps = 0
      n_hess_evals = 0
      total_scf_iters = 0
      have_result = .false.
      latest_energy = 0.0_dp
      if (allocated(latest_coords)) deallocate (latest_coords)
      allocate (latest_coords(3, n), source=coords)
      last_gmax = 0.0_dp
      last_grms = 0.0_dp
      last_niter = 0
      have_accepted_energy = .false.
      last_accepted_energy = 0.0_dp
      accepted_gmax = 0.0_dp
      accepted_grms = 0.0_dp
      accept_rule = ACCEPT_ALWAYS
      global_eval_count = 0
      global_eval_next = 1
      neb_prev_image = 0
      call step_clock%start()
      if (allocated(last_scf_xyz)) deallocate (last_scf_xyz)
      have_ts = .false.
      have_min_plus = .false.
      have_min_minus = .false.
      ts_energy = 0.0_dp
      min_plus_energy = 0.0_dp
      min_minus_energy = 0.0_dp
      ts_gmax = 0.0_dp
      ts_grms = 0.0_dp
      min_plus_gmax = 0.0_dp
      min_plus_grms = 0.0_dp
      min_minus_gmax = 0.0_dp
      min_minus_grms = 0.0_dp
      if (allocated(ts_coords)) deallocate (ts_coords)
      if (allocated(min_plus_coords)) deallocate (min_plus_coords)
      if (allocated(min_minus_coords)) deallocate (min_minus_coords)

      ! A STARTING capacity, not a hard upper bound: HDLC/DLC's own
      ! `trerun_energy` evaluations (dl-find.f90's own COORDS TRANSFORM
      ! section) don't advance `stat%ccycle`, so more than maxiter
      ! ACCEPTED steps per sub-optimisation is possible even though
      ! DL-FIND enforces maxcycle on cycles, not accepted steps as such --
      ! grow_traj (consider_step) doubles these with move_alloc rather than
      ! drop a frame past this.
      traj_cap = max(opts%maxiter*merge(3, 1, opts%connect) + 8, 8)
      if (allocated(traj_e)) deallocate (traj_e)
      if (allocated(traj_xyz)) deallocate (traj_xyz)
      allocate (traj_e(traj_cap), traj_xyz(3, n, traj_cap))
      traj_n = 0
   end subroutine reset_optimize_state

   subroutine neb_finalize_result(n, opts, res)
      !! `trc_dlfind_optimize`'s own --opt-neb result block, split out to
      !! keep that procedure under the length archcheck's `proc-length`
      !! flags. Reads the same module `save` state (neb_last_*,
      !! n_images_dlf, cur_opts) that block always did; `n`/`opts`/`res`
      !! are the only values it needs that are not already module state.
      integer, intent(in) :: n
      type(trc_opt_options_t), intent(in) :: opts
      type(trc_opt_result_t), intent(inout) :: res
      ! The converged path, BOTH endpoints included, the scratch
      ! climbing-image slot (DL-FIND's own image n_images_dlf) excluded
      ! -- dlf_neb.f90's own real chain is indices 1..nimage-1.
      block
         integer :: ni, k
         logical :: have_cimg
         ni = n_images_dlf - 1
         res%have_neb = .true.
         res%neb_n_images = ni
         allocate (res%neb_image_energy(ni), res%neb_image_coords(3, n, ni), &
                  res%neb_scf_iterations_per_image(ni))
         do k = 1, ni
            res%neb_image_energy(k) = neb_last_energy(k)
            res%neb_image_coords(:, :, k) = neb_last_coords(:, :, k)
            res%neb_scf_iterations_per_image(k) = neb_scf_iters(k)
         end do
         res%neb_climb_image = maxloc(res%neb_image_energy, dim=1)
         ! Once climbing starts, DL-FIND freezes the regular image nearest the saddle and keeps
         ! refining a separate point at the scratch slot n_images_dlf. That point is excluded from
         ! the loop above and is reported as the climbing image. The frozen regular snapshot sits
         ! several mBohr (~5e-7 Eh) short of the saddle the scratch slot converges to (HCN->HNC).
         have_cimg = cur_opts%neb_climb .and. neb_scf_iters(n_images_dlf) > 0
         if (have_cimg) then
            res%neb_image_energy(res%neb_climb_image) = neb_last_energy(n_images_dlf)
            res%neb_image_coords(:, :, res%neb_climb_image) = neb_last_coords(:, :, n_images_dlf)
            ! Carry the scratch slot's own (small, converged) gradient
            ! into the regular slot too, so the final_gmax/converged
            ! block below judges the climbing image on the point it is
            ! actually reporting, not the frozen snapshot's stale,
            ! pre-climb raw QC gradient.
            neb_last_gmax(res%neb_climb_image) = neb_last_gmax(n_images_dlf)
            neb_last_grms(res%neb_climb_image) = neb_last_grms(n_images_dlf)
            neb_last_grad(:, :, res%neb_climb_image) = neb_last_grad(:, :, n_images_dlf)
         end if
         ! A connect-style override does not apply to NEB (mutually
         ! exclusive at the CLI, app/main.F90): report the climbing
         ! image as the primary final_energy/final_coords, the same way
         ! --opt-connect reports its own TS instead of the last
         ! sub-optimisation's geometry.
         res%final_energy = res%neb_image_energy(res%neb_climb_image)
         res%final_coords = res%neb_image_coords(:, :, res%neb_climb_image)
         block
            ! A chain image's raw gradient never goes to zero: the spring force balances the
            ! component along the path, so judging convergence on neb_last_gmax always reports
            ! "NOT converged". Interior images are judged on the gradient perpendicular to the
            ! path, using the energy-ordered tangent of dlf_neb_improved_tangent_neb (dlf_neb.f90).
            ! The tangent is one-sided, pointing toward the higher-energy neighbour, and blended at
            ! a local extremum. A plain central difference was measured too crude (residual
            ! perpendicular components 2-5e-3, against DL-FIND's own ~1e-4). Frozen endpoints never
            ! move and are excluded. Free endpoints move by the full gradient, so their raw
            ! gmax/grms is the right criterion.
            integer :: lo, hi, k2
            real(dp) :: tnorm, emin, emax
            real(dp) :: tvec(3, n), gperp(3, n)
            real(dp) :: path_fwd(3, n, ni)
            real(dp) :: perp_gmax(ni), perp_grms(ni)
            logical :: endpoints_free
            lo = 1
            hi = ni
            if (cur_opts%neb_endpoints == TRC_OPT_NEB_FROZEN .and. ni >= 3) then
               lo = 2
               hi = ni - 1
            end if
            endpoints_free = (cur_opts%neb_endpoints == TRC_OPT_NEB_FREE)
            do k2 = 1, ni - 1
               path_fwd(:, :, k2) = res%neb_image_coords(:, :, k2 + 1) - res%neb_image_coords(:, :, k2)
            end do
            do k2 = lo, hi
               if (endpoints_free .and. (k2 == 1 .or. k2 == ni)) then
                  perp_gmax(k2) = neb_last_gmax(k2)
                  perp_grms(k2) = neb_last_grms(k2)
                  cycle
               end if
               if (k2 == 1) then
                  tvec = path_fwd(:, :, 1)
               else if (k2 == ni) then
                  tvec = path_fwd(:, :, ni - 1)
               else if (res%neb_image_energy(k2 + 1) > res%neb_image_energy(k2) .and. &
                       res%neb_image_energy(k2) > res%neb_image_energy(k2 - 1)) then
                  tvec = path_fwd(:, :, k2)
               else if (res%neb_image_energy(k2 + 1) < res%neb_image_energy(k2) .and. &
                       res%neb_image_energy(k2) < res%neb_image_energy(k2 - 1)) then
                  tvec = path_fwd(:, :, k2 - 1)
               else
                  emin = min(abs(res%neb_image_energy(k2 + 1) - res%neb_image_energy(k2)), &
                             abs(res%neb_image_energy(k2 - 1) - res%neb_image_energy(k2)))
                  emax = max(abs(res%neb_image_energy(k2 + 1) - res%neb_image_energy(k2)), &
                             abs(res%neb_image_energy(k2 - 1) - res%neb_image_energy(k2)))
                  if (res%neb_image_energy(k2 + 1) < res%neb_image_energy(k2 - 1)) then
                     ! interchange them (dlf_neb.f90's own order: swap
                     ! BEFORE the emin=emax=0 catch below)
                     tnorm = emin
                     emin = emax
                     emax = tnorm
                  end if
                  if (emin == emax .and. emin == 0.0_dp) then
                     emin = 1.0_dp
                     emax = 1.0_dp
                  end if
                  tvec = emax*path_fwd(:, :, k2) + emin*path_fwd(:, :, k2 - 1)
               end if
               tnorm = sqrt(sum(tvec**2))
               if (tnorm > 0.0_dp) then
                  tvec = tvec/tnorm
                  gperp = neb_last_grad(:, :, k2) - sum(neb_last_grad(:, :, k2)*tvec)*tvec
               else
                  gperp = neb_last_grad(:, :, k2)
               end if
               perp_gmax(k2) = maxval(abs(gperp))
               perp_grms(k2) = sqrt(sum(gperp**2)/real(3*n, dp))
            end do
            res%final_gmax = maxval(perp_gmax(lo:hi))
            res%final_grms = sqrt(sum(perp_grms(lo:hi)**2)/real(hi - lo + 1, dp))
            res%converged = res%final_gmax <= opts%gtol
         end block
      end block
   end subroutine neb_finalize_result

   subroutine reset_image_state(n, nimg, density_size)
      !! (Re)allocate the per-image warm-start/path bookkeeping for `nimg`
      !! DL-FIND images (1 for every non-NEB run, so the rest of this
      !! module can always index these arrays by image without a branch),
      !! each with room for a density of `density_size` reals (every image
      !! shares the same basis, so this is the same number for all of
      !! them). Called with nimg=0 at the end of trc_dlfind_optimize to
      !! release everything between runs.
      integer, intent(in) :: n, nimg
      integer, intent(in) :: density_size
      if (allocated(have_prev_scf_img)) deallocate (have_prev_scf_img)
      if (allocated(cached_nspin_img)) deallocate (cached_nspin_img)
      if (allocated(image_densities)) deallocate (image_densities)
      if (allocated(neb_last_coords)) deallocate (neb_last_coords)
      if (allocated(neb_last_energy)) deallocate (neb_last_energy)
      if (allocated(neb_last_gmax)) deallocate (neb_last_gmax)
      if (allocated(neb_last_grms)) deallocate (neb_last_grms)
      if (allocated(neb_last_grad)) deallocate (neb_last_grad)
      if (allocated(neb_have_image)) deallocate (neb_have_image)
      if (allocated(neb_scf_iters)) deallocate (neb_scf_iters)
      if (nimg <= 0) return
      allocate (have_prev_scf_img(nimg), source=.false.)
      allocate (cached_nspin_img(nimg), source=1_c_int)
      allocate (image_densities(max(1, density_size), nimg), source=0.0_c_double)
      allocate (neb_last_coords(3, max(n, 1), nimg), source=0.0_dp)
      allocate (neb_last_energy(nimg), source=0.0_dp)
      allocate (neb_last_gmax(nimg), source=0.0_dp)
      allocate (neb_last_grms(nimg), source=0.0_dp)
      allocate (neb_last_grad(3, max(n, 1), nimg), source=0.0_dp)
         !! The raw Cartesian gradient at the last cb_get_gradient call for
         !! each image, kept (not just its gmax/grms scalars) so the
         !! perpendicular-to-path projection below (trc_dlfind_optimize's
         !! own NEB convergence block) can be computed from the FINAL
         !! converged path, after every image has its own ultimate
         !! position -- the path tangent is only meaningful relative to
         !! where images actually settled, not where they started.
      allocate (neb_have_image(nimg), source=.false.)
      allocate (neb_scf_iters(nimg), source=0)
   end subroutine reset_image_state

   subroutine build_icons(constraints, ncons_total)
      !! Flatten --opt-constrain's own list into DL-FIND's icons block
      !! (module `save` icons_flat, consumed by cb_get_params), expanding
      !! a CARTESIAN entry into three (x,y,z) icons rows -- DL-FIND has no
      !! single "freeze this atom's position" constraint type of its own
      !! (dlf_hdlc_constraint.f90's assign_cons takes one Cartesian
      !! COMPONENT at a time).
      type(trc_opt_constraint_t), allocatable, intent(in) :: constraints(:)
      integer, intent(out) :: ncons_total
      integer :: k, comp, p, nc

      nc = 0
      if (allocated(constraints)) nc = size(constraints)
      ncons_total = 0
      do k = 1, nc
         if (constraints(k)%kind == TRC_OPT_CONS_CARTESIAN) then
            ncons_total = ncons_total + 3
         else
            ncons_total = ncons_total + 1
         end if
      end do

      if (allocated(icons_flat)) deallocate (icons_flat)
      allocate (icons_flat(max(1, 5*ncons_total)))
      icons_flat = 0

      p = 0
      do k = 1, nc
         if (constraints(k)%kind == TRC_OPT_CONS_CARTESIAN) then
            do comp = 1, 3
               icons_flat(p + 1) = TRC_OPT_CONS_CARTESIAN
               icons_flat(p + 2) = constraints(k)%a
               icons_flat(p + 3) = 0
               icons_flat(p + 4) = -comp
               icons_flat(p + 5) = 0
               p = p + 5
            end do
         else
            icons_flat(p + 1) = constraints(k)%kind
            icons_flat(p + 2) = constraints(k)%a
            icons_flat(p + 3) = constraints(k)%b
            icons_flat(p + 4) = constraints(k)%c
            icons_flat(p + 5) = constraints(k)%d
            p = p + 5
         end if
      end do
   end subroutine build_icons

   subroutine check_neb_initial_path(n, znuc_in, start, via, product_, nimage, failed, message)
      !! A cheap approximation of dlf_neb.f90's linear-transit initial path. Each known point
      !! (start, --opt-neb-via frames, product) goes to an image slot by cumulative distance, and
      !! the gaps are filled by linear interpolation. It is not bit-exact, but it reproduces the
      !! failure that matters: two atoms landing on top of each other in an interpolated image.
      !! Collinear endpoints with no via point (HCN<->HNC, the bridging H passes through C and N)
      !! make the overlap matrix singular. That used to end in an opaque LAPACK error; naming
      !! the image and its atoms here is far more useful.
      integer, intent(in) :: n
      integer, intent(in) :: znuc_in(n)
      real(dp), intent(in) :: start(3, n)
      real(dp), allocatable, intent(in) :: via(:, :, :)
      real(dp), intent(in) :: product_(3, n)
      integer, intent(in) :: nimage   !! DL-FIND's own nimage; the chain has nimage-1 real images
      logical, intent(out) :: failed
      character(len=:), allocatable, intent(out) :: message
      real(dp), parameter :: MIN_SEP = 0.5_dp   !! Bohr

      integer :: n_known, k, img, ia, ja, nv, ni
      real(dp), allocatable :: known(:, :, :), dist_cum(:), path(:, :, :)
      integer, allocatable :: slot(:)
      real(dp) :: total_dist, svar, sep

      failed = .false.
      message = ""
      ni = nimage - 1
      if (ni < 2) return   ! --opt-neb-images' own floor is validated elsewhere; nothing to interpolate here

      nv = 0
      if (allocated(via)) nv = size(via, 3)
      n_known = nv + 2
      allocate (known(3, n, n_known))
      known(:, :, 1) = start
      do k = 1, nv
         known(:, :, 1 + k) = via(:, :, k)
      end do
      known(:, :, n_known) = product_

      allocate (dist_cum(n_known))
      dist_cum(1) = 0.0_dp
      do k = 2, n_known
         dist_cum(k) = dist_cum(k - 1) + norm2(reshape(known(:, :, k) - known(:, :, k - 1), [3*n]))
      end do
      total_dist = dist_cum(n_known)

      allocate (slot(n_known))
      slot(1) = 1
      slot(n_known) = ni
      do k = 2, n_known - 1
         if (total_dist > 0.0_dp) then
            slot(k) = nint(1.0_dp + dist_cum(k)/total_dist*real(ni - 1, dp))
         else
            slot(k) = slot(k - 1) + 1
         end if
         slot(k) = min(ni - 1, max(slot(k - 1) + 1, slot(k)))
      end do

      allocate (path(3, n, ni))
      do k = 1, n_known
         path(:, :, slot(k)) = known(:, :, k)
      end do
      do k = 1, n_known - 1
         do img = slot(k) + 1, slot(k + 1) - 1
            svar = real(img - slot(k), dp)/real(slot(k + 1) - slot(k), dp)
            path(:, :, img) = (1.0_dp - svar)*known(:, :, k) + svar*known(:, :, k + 1)
         end do
      end do

      do img = 1, ni
         do ia = 1, n - 1
            do ja = ia + 1, n
               sep = norm2(path(:, ia, img) - path(:, ja, img))
               if (sep < MIN_SEP) then
                  failed = .true.
                  message = "--opt-neb: the predicted initial path puts atoms "//to_string(ia)//" (Z="// &
                            to_string(znuc_in(ia))//") and "//to_string(ja)//" (Z="//to_string(znuc_in(ja))// &
                            ") only "//to_string(sep)//" Bohr apart at image "//to_string(img)//" of "// &
                            to_string(ni)//" (below "//to_string(MIN_SEP)//" Bohr) -- DL-FIND's own linear "// &
                            "interpolation between the endpoints has put one atom on top of another there "// &
                            "(a collinear pair of endpoints with no intermediate frame is the usual cause: "// &
                            "a bridging atom slides straight through another along the straight-line path). "// &
                            "Add an intermediate geometry with --opt-neb-via that keeps every atom clear of "// &
                            "every other one along the path."
                  return
               end if
            end do
         end do
      end do
   end subroutine check_neb_initial_path

   subroutine cb_get_params( &
      nvar, nvar2, nspec, coords, coords2, spec, ierr, tolerance, printl, maxcycle, maxene, tatoms, icoord, iopt, iline, &
      maxstep, scalestep, lbfgs_mem, nimage, nebk, dump, restart, nz, ncons, nconn, update, maxupd, delta, soft, &
      inithessian, carthessian, tsrel, maxrot, tolrot, nframe, nmass, nweight, timestep, fric0, fricfac, fricp, &
      imultistate, state_i, state_j, pf_c1, pf_c2, gp_c3, gp_c4, ln_t1, ln_t2, printf, tolerance_e, distort, massweight, &
      minstep, maxdump, task, temperature, po_pop_size, po_radius, po_contraction, po_tolerance_r, po_tolerance_g, &
      po_distribution, po_maxcycle, po_init_pop_size, po_reset, po_mutation_rate, po_death_rate, po_scalefac, po_nsave, &
      ntasks, tdlf_farm, n_po_scaling, neb_climb_test, neb_freeze_test, nzero, coupled_states, qtsflag, imicroiter, &
      maxmicrocycle, micro_esp_fit) bind(c)
      !! DL-FIND asking for the start geometry and every setting this run
      !! cares about. Every argument arrives already holding DL-FIND's own
      !! default (dlf_default_init/dlf_default_set ran first), so only
      !! what this bridge actually sets below is touched -- see this
      !! module's own header comment for what is left untouched on
      !! purpose.
      integer(c_int), intent(in), value :: nvar, nvar2, nspec
      real(c_double), intent(inout) :: coords(nvar), coords2(nvar2)
      integer(c_int), intent(inout) :: spec(nspec)
      integer(c_int), intent(out) :: ierr
      real(c_double), intent(inout) :: tolerance
      integer(c_int), intent(inout) :: printl, maxcycle, maxene, tatoms, icoord, iopt, iline
      real(c_double), intent(inout) :: maxstep, scalestep
      integer(c_int), intent(inout) :: lbfgs_mem, nimage
      real(c_double), intent(inout) :: nebk
      integer(c_int), intent(inout) :: dump, restart, nz, ncons, nconn, update, maxupd
      real(c_double), intent(inout) :: delta, soft
      integer(c_int), intent(inout) :: inithessian, carthessian, tsrel, maxrot
      real(c_double), intent(inout) :: tolrot
      integer(c_int), intent(inout) :: nframe, nmass, nweight
      real(c_double), intent(inout) :: timestep, fric0, fricfac, fricp
      integer(c_int), intent(inout) :: imultistate, state_i, state_j
      real(c_double), intent(inout) :: pf_c1, pf_c2, gp_c3, gp_c4, ln_t1, ln_t2
      integer(c_int), intent(inout) :: printf
      real(c_double), intent(inout) :: tolerance_e, distort
      integer(c_int), intent(inout) :: massweight
      real(c_double), intent(inout) :: minstep
      integer(c_int), intent(inout) :: maxdump, task
      real(c_double), intent(inout) :: temperature
      integer(c_int), intent(inout) :: po_pop_size
      real(c_double), intent(inout) :: po_radius, po_contraction, po_tolerance_r, po_tolerance_g
      integer(c_int), intent(inout) :: po_distribution, po_maxcycle, po_init_pop_size, po_reset
      real(c_double), intent(inout) :: po_mutation_rate, po_death_rate, po_scalefac
      integer(c_int), intent(inout) :: po_nsave, ntasks, tdlf_farm, n_po_scaling
      real(c_double), intent(inout) :: neb_climb_test, neb_freeze_test
      integer(c_int), intent(inout) :: nzero, coupled_states, qtsflag
      integer(c_int), intent(inout) :: imicroiter, maxmicrocycle, micro_esp_fit

      integer :: i
      integer(c_int) :: coord_base
      logical :: is_saddle, is_dimer, is_prfo_or_nr

      ierr = 0_c_int

      coords(1:nvar) = reshape(real(start_coords, c_double), [3*natm])

      ! `spec` = [residue(natm), znuc(natm), icons(5*ncons), micspec(natm)]
      ! (dl-find.f90's own layout, verified directly). The FIRST block is
      ! residue numbers, never a frozen/free flag: a positive entry is the
      ! residue the atom belongs to (all 1 means "ignore residues", which
      ! Cartesian/DLC do; HDLC needs the real partition -- an all-zero
      ! residue block breaks HDLC outright, avoided here because
      ! residues(:) is never zero by construction, app/main.F90's own
      ! build_opt_residues). A FROZEN atom (app/main.F90's --opt-frozen)
      ! is residues(i) = -1, already carried straight through here with
      ! no translation needed.
      do i = 1, natm
         spec(i) = int(residues(i), c_int)
      end do
      do i = 1, natm
         spec(natm + i) = int(znuc(i), c_int)
      end do
      block
         integer :: ncons_here
         logical :: have_cons
         ncons = 0_c_int
         have_cons = .false.
         if (allocated(icons_flat)) then
            ncons_here = size(icons_flat)/5
            have_cons = (ncons_here > 0) .and. any(icons_flat /= 0)
            if (have_cons) then
               spec(2*natm + 1:2*natm + 5*ncons_here) = int(icons_flat, c_int)
               ncons = int(ncons_here, c_int)
            end if
         end if
         spec(2*natm + 5*int(ncons) + 1:3*natm + 5*int(ncons)) = 1_c_int   ! micspec: DL-FIND requires 0 or 1 here; 1 everywhere
      end block

      nz = int(natm, c_int)       ! lets HDLC/DLC perceive connectivity on their own
      nconn = 0_c_int             ! DL-FIND reads nconn and micspec at inconsistent offsets when both are present; 0 avoids that
      tatoms = 1_c_int            ! the variables are atoms, not arbitrary DOF -- HDLC needs to know

      ! Arrive uninitialised, or at -1 and then checked positive, so each
      ! needs an explicit value even though it looks optional.
      nframe = int(neb_n_frames, c_int)
      nmass = 0_c_int
      nweight = 0_c_int
      ntasks = 1_c_int

      if (opt_is_neb) then
         ! --opt-neb's own via points (if any), THEN the product endpoint
         ! -- dlf_neb.f90's own "do iframe=1,min(nframe,nimage-1)" loop
         ! treats every frame as a known point along the path in order,
         ! so this bridge's own ordering is what makes the LAST frame the
         ! product (this module's own header on trc_opt_options_t%neb_via).
         block
            integer :: f, off
            off = 0
            do f = 1, neb_n_via
               coords2(off + 1:off + 3*natm) = reshape(real(cur_opts%neb_via(:, :, f), c_double), [3*natm])
               off = off + 3*natm
            end do
            coords2(off + 1:off + 3*natm) = reshape(real(cur_opts%neb_product, c_double), [3*natm])
         end block
      end if

      select case (cur_opts%coords_kind)
      case (TRC_OPT_COORDS_HDLC)
         coord_base = 1_c_int
      case (TRC_OPT_COORDS_HDLC_TC)
         coord_base = 2_c_int
      case (TRC_OPT_COORDS_DLC)
         coord_base = 3_c_int
      case (TRC_OPT_COORDS_DLC_TC)
         coord_base = 4_c_int
      case default
         coord_base = 0_c_int
      end select

      is_saddle = (cur_opts%target_kind == TRC_OPT_TARGET_SADDLE)
      is_dimer = (is_saddle .and. cur_opts%saddle_method == TRC_OPT_SADDLE_DIMER)

      if (opt_is_neb) then
         ! icoord = 100 + 10*endpoint_mode + coord_base -- dl-find.f90's own
         ! icoord/10 dispatch (10=free, 11=perpendicular, 12=frozen),
         ! verified directly; app/main.F90 refuses --opt-neb together with
         ! --opt-target saddle/--opt-connect, so this branch and the two
         ! below are mutually exclusive by construction.
         icoord = 100_c_int + 10_c_int*int(cur_opts%neb_endpoints, c_int) + coord_base
         iopt = int(cur_opts%algorithm, c_int)
         nimage = int(n_images_dlf, c_int)
         if (cur_opts%neb_spring >= 0.0_dp) nebk = real(cur_opts%neb_spring, c_double)
         ! --opt-neb-climb: dlf_neb.f90 spawns the climbing image on its
         ! own once every (non-end) image's perpendicular gradient drops
         ! below neb_climb_test*tolerance -- there is no separate on/off
         ! switch in DL-FIND's own interface. Leaving neb_climb_test at its
         ! sentinel (-1, DL-FIND's own default 3.0) lets that happen;
         ! forcing it to 0.0 makes the test's own threshold unreachable in
         ! practice (a gradient component is never exactly zero before
         ! this run's OWN convergence test ends it anyway), which is this
         ! bridge's way of turning climbing off when not asked for.
         if (.not. cur_opts%neb_climb) neb_climb_test = 0.0_c_double
      else if (is_dimer) then
         ! Dimer method, rotation by line search with extrapolation --
         ! DL-FIND's own choice when a TS search does not pick P-RFO
         ! (dlf_task.f90's task==1011 case; picked directly here too, so
         ! a standalone --opt-saddle-method dimer run -- no --opt-connect
         ! -- behaves the same way). No Hessian is used; iopt is fixed
         ! (the dimer's translation step is DL-FIND's own L-BFGS, not a
         ! choice this bridge exposes -- --opt-algorithm is refused
         ! together with --opt-target saddle in app/main.F90 for exactly
         ! this reason).
         icoord = DLF_COORDS_DIMER_BASE + coord_base
         iopt = TRC_OPT_ALG_LBFGS
      else if (is_saddle) then
         icoord = coord_base
         iopt = TRC_OPT_ALG_PRFO
      else
         icoord = coord_base
         iopt = int(cur_opts%algorithm, c_int)
      end if

      is_prfo_or_nr = (iopt == TRC_OPT_ALG_PRFO .or. iopt == TRC_OPT_ALG_NR)

      if (is_prfo_or_nr) then
         ! cb_get_hessian below actually supplies one only when this is
         ! TRC_OPT_HESS_TERCO; "dlfind" here means never calling it in
         ! the first place, not just declining once asked (same effect
         ! on DL-FIND's side either way: inithessian = 2, its own
         ! two-point FD of the gradients it already requests).
         if (cur_opts%hessian_source == TRC_OPT_HESS_DLFIND) then
            inithessian = DLF_INITHESS_TWO_POINT
         else
            inithessian = DLF_INITHESS_EXTERNAL
         end if
         if (cur_opts%hessian_update >= 0) update = int(cur_opts%hessian_update, c_int)
         if (cur_opts%max_updates >= 0) maxupd = int(cur_opts%max_updates, c_int)
      else
         inithessian = DLF_INITHESS_TWO_POINT   ! never consulted by a Hessian-free algorithm
      end if

      ! --opt-zero-modes defaults to 6 Cartesian zero modes for Cartesian P-RFO, NR and dimer
      ! searches. Without them these follow a translation or rotation and do not converge
      ! (measured on HCN<->HNC: 60 steps with no convergence, against 13 with nzero=6).
      ! Internal coordinates already remove translation and rotation, so they keep DL-FIND's
      ! default of 0 unless the CLI gives a value.
      if (cur_opts%zero_modes >= 0) then
         nzero = int(cur_opts%zero_modes, c_int)
      else if ((iopt == TRC_OPT_ALG_PRFO .or. iopt == TRC_OPT_ALG_NR .or. is_dimer) .and. &
              cur_opts%coords_kind == TRC_OPT_COORDS_CARTESIAN) then
         nzero = merge(5_c_int, 6_c_int, cur_opts%is_linear)
      end if

      if (cur_opts%soft_modes > 0.0_dp) soft = real(cur_opts%soft_modes, c_double)
      if (cur_opts%max_step > 0.0_dp) maxstep = real(cur_opts%max_step, c_double)
      if (cur_opts%linesearch /= TRC_OPT_LINE_AUTO) iline = int(cur_opts%linesearch, c_int)

      ! This bridge's own replica of dlf_default_set's defaulting rule for
      ! `iline` (dl-find.f90): cb_put_coords has no other way to learn
      ! which acceptance test DL-FIND is actually using for this run's
      ! algorithm, since `iline` itself is left at DL-FIND's own sentinel
      ! here unless --opt-linesearch overrode it just above.
      if (iline >= 0_c_int) then
         accept_rule = merge(ACCEPT_ENERGY, ACCEPT_ALWAYS, iline == 1_c_int)
      else if (iopt < 3_c_int) then
         ! sd/cg/cg-auto: DL-FIND's own default is iline=2
         ! (test_acceptance_g's gradient-projection rule) -- approximated
         ! as ACCEPT_ALWAYS, see accept_rule's own comment.
         accept_rule = ACCEPT_ALWAYS
      else if (iopt == TRC_OPT_ALG_LBFGS .and. icoord < 10_c_int) then
         ! L-BFGS on cartesian/hdlc/hdlc-tc/dlc/dlc-tc: DL-FIND's own
         ! default is iline=1 (test_acceptance's energy comparison).
         accept_rule = ACCEPT_ENERGY
      else
         ! P-RFO, NR, damped, or L-BFGS+dimer: DL-FIND's own default is
         ! iline=0 -- no energy-based rejection at this level; a trust
         ! radius internal to dlf_formstep governs the step instead.
         accept_rule = ACCEPT_ALWAYS
      end if

      if (cur_opts%scalestep > 0.0_dp) scalestep = real(cur_opts%scalestep, c_double)
      if (cur_opts%lbfgs_memory > 0) lbfgs_mem = int(cur_opts%lbfgs_memory, c_int)
      if (cur_opts%etol > 0.0_dp) tolerance_e = real(cur_opts%etol, c_double)

      tolerance = real(cur_opts%gtol, c_double)
      maxcycle = int(cur_opts%maxiter, c_int)

      if (cur_opts%connect) then
         task = DLF_TASK_CONNECT
         ! dlf_task.f90's task==1011 case writes TS.xyz/minimum_+-.xyz and
         ! calls dlf_put_coords for switches 3/4/5 ONLY under printf>=4.
         printf = 4_c_int
      else if (iopt == TRC_OPT_ALG_STOCHASTIC .or. iopt == TRC_OPT_ALG_GENETIC) then
         ! dlf_stoch_endcycle's own report of the best point
         ! (DLF_PUT_GLOBAL_BEST/DLF_PUT_STEP, this module's own cb_put_
         ! coords) is itself gated on printf>=2 (dlf_parallel_opt.f90,
         ! independent of the printf>=1 the rest of DL-FIND uses) --
         ! left at 1 like every other algorithm, stochastic would run to
         ! completion and report "DL-FIND returned without reporting a
         ! geometry" regardless of how it converged. Genetic's own final
         ! report (the po_nsave-slot loop) is unconditional, so 2 is
         ! harmless for it too.
         printf = 2_c_int
      else
         ! printf >= 1 is what makes DL-FIND call dlf_put_coords at all
         ! for an ordinary run -- left at DL-FIND's own default of 0, a
         ! run converges silently with no geometry ever reported back.
         printf = 1_c_int
      end if

      if (cur_opts%print_level >= 0) then
         printl = int(cur_opts%print_level, c_int)
      else
         ! printl follows this process's own logger level, so --silent
         ! also quiets DL-FIND's stdout convergence table.
         printl = dlfind_print_level()
      end if

      dump = 0_c_int      ! no checkpoint files -- two optimisations sharing a CWD must not read each other's
      restart = 0_c_int

      ! --opt-algorithm stochastic/genetic (iopt 51/52): dlf_parallel_opt.f90
      ! reads these po_* variables directly -- sentinels here leave
      ! dl-find.f90's own inline defaults (po_pop_size=25, po_radius=1.0,
      ! po_contraction=0.9, po_tolerance_r=1e-8, po_tolerance_g=1e-3,
      ! po_distribution=3, po_maxcycle=10000, po_init_pop_size=2*
      ! po_pop_size, po_reset=500 (genetic only), po_mutation_rate=0.15,
      ! po_death_rate=0.5, po_scalefac=10.0, po_nsave=10). The reproducible
      ! seed (--opt-seed, DLF_PO_SEED) is set in trc_dlfind_optimize,
      ! before api_dl_find runs, not here -- this callback only forwards
      ! the population/cycle/radius/mutation settings.
      if (cur_opts%po_pop_size > 0) po_pop_size = int(cur_opts%po_pop_size, c_int)
      if (cur_opts%po_maxcycle > 0) po_maxcycle = int(cur_opts%po_maxcycle, c_int)
      if (cur_opts%po_init_pop_size > 0) po_init_pop_size = int(cur_opts%po_init_pop_size, c_int)
      if (cur_opts%po_nsave > 0) po_nsave = int(cur_opts%po_nsave, c_int)
      if (cur_opts%po_distribution > 0) po_distribution = int(cur_opts%po_distribution, c_int)
      if (cur_opts%po_reset > 0) po_reset = int(cur_opts%po_reset, c_int)   ! genetic-only; dl-find.f90's own default 500
      if (cur_opts%po_radius > 0.0_dp) po_radius = real(cur_opts%po_radius, c_double)
      if (cur_opts%po_contraction > 0.0_dp) po_contraction = real(cur_opts%po_contraction, c_double)
      if (cur_opts%po_tolerance_r > 0.0_dp) po_tolerance_r = real(cur_opts%po_tolerance_r, c_double)
      if (cur_opts%po_tolerance_g > 0.0_dp) po_tolerance_g = real(cur_opts%po_tolerance_g, c_double)
      if (cur_opts%po_mutation_rate > 0.0_dp) po_mutation_rate = real(cur_opts%po_mutation_rate, c_double)
      if (cur_opts%po_death_rate > 0.0_dp) po_death_rate = real(cur_opts%po_death_rate, c_double)
      if (cur_opts%po_scalefac > 0.0_dp) po_scalefac = real(cur_opts%po_scalefac, c_double)

   end subroutine cb_get_params

   subroutine scf_at_geometry(xyz, image, niter, ok, why)
      !! Converges the SCF at `xyz`, warm-started from the previous accepted point, for both the
      !! gradient and the Hessian callbacks. It leaves step and trajectory bookkeeping alone:
      !! that belongs to the gradient callback, since only an accepted gradient's iteration count
      !! goes into total_scf_iterations.
      !!
      !! `image` is the DL-FIND image (always 1 outside --opt-neb). For NEB the warm-start density
      !! is kept one slot per image, because the shared context holds whichever image ran last.
      !! The scalar pair below serves every other caller, and --opt-neb with the benchmark-only
      !! neb_shared_density override.
      real(dp), intent(in) :: xyz(3, natm)
      integer, intent(in) :: image
      integer, intent(out) :: niter
      logical, intent(out) :: ok
      character(len=*), intent(out) :: why

      real(c_double), allocatable, target :: density_buffer(:)
      integer(c_int) :: st, conv, niter_c, nao_c, nspin_c, guess_nspin
      logical :: converged_now, per_image, has_prev

      ok = .false.
      why = ""
      niter = 0

      per_image = opt_is_neb .and. .not. cur_opts%neb_shared_density
      if (per_image) then
         has_prev = have_prev_scf_img(image)
         guess_nspin = cached_nspin_img(image)
      else
         has_prev = have_prev_scf
         guess_nspin = cached_nspin
      end if

      ! The warm-start density has to be read BEFORE the geometry moves:
      ! trc_set_geometry invalidates the context's scf_ok, and trc_density
      ! refuses once that happens. TRC_GUESS_PROJECTED needs no such fetch
      ! -- it reads the context's own last-converged orbitals internally,
      ! which invalidate_runs never clears (never reached when per_image:
      ! trc_dlfind_optimize forces guess_kind to density for --opt-neb).
      if (has_prev .and. cur_opts%guess_kind == TRC_OPT_GUESS_DENSITY) then
         if (per_image) then
            ! THIS image's OWN previously converged density (stored at the
            ! bottom of this routine, the last time it converged) -- not
            ! whatever `context` currently holds, which belongs to whichever
            ! image was evaluated last.
            allocate (density_buffer(size(image_densities, 1)))
            density_buffer = image_densities(:, image)
         else
            st = trc_nao(context, nao_c)
            allocate (density_buffer(int(nao_c)*int(nao_c)*cached_nspin))
            st = trc_density(context, density_buffer)
            if (st /= TRC_OK) then
               why = "could not read the previous step's density for the warm start"
               return
            end if
         end if
      end if

      st = trc_set_geometry(context, reshape(real(xyz, c_double), [3*natm]))
      if (st /= TRC_OK) then
         why = "trc_set_geometry failed mid-optimisation"
         return
      end if

      if (has_prev .and. cur_opts%guess_kind /= TRC_OPT_GUESS_NONE) then
         if (cur_opts%guess_kind == TRC_OPT_GUESS_DENSITY) then
            st = trc_set_guess(context, TRC_GUESS_GIVEN, c_loc(density_buffer), guess_nspin)
         else
            st = trc_set_guess(context, TRC_GUESS_PROJECTED, c_null_ptr, guess_nspin)
         end if
         if (st /= TRC_OK) then
            why = "trc_set_guess (warm start) failed mid-optimisation"
            return
         end if
      else if (has_prev) then
         ! TRC_OPT_GUESS_NONE re-runs the ordinary guess every evaluation
         ! with no density, orbitals or DIIS history carried over -- the
         ! baseline the warm-start measurement (--opt-guess density vs
         ! projected) compares against.
         st = trc_set_guess(context, cur_opts%fallback_guess_kind, c_null_ptr, 1_c_int)
         if (st /= TRC_OK) then
            why = "trc_set_guess (baseline) failed mid-optimisation"
            return
         end if
      end if

      st = trc_run_scf(context)
      converged_now = .false.
      if (st == TRC_OK .or. st == TRC_ERR_NOCONV) then
         st = trc_converged(context, conv)
         converged_now = (conv /= 0)
      end if

      if (.not. converged_now .and. has_prev) then
         ! One retry from the molecule's ordinary (non-warm-started) guess
         ! before giving up -- the warm start is a speed optimisation, not
         ! something this evaluation's success should depend on.
         call global_logger%warning("--opt: a warm-started SCF did not converge; retrying from the standard guess")
         st = trc_set_guess(context, cur_opts%fallback_guess_kind, c_null_ptr, 1_c_int)
         if (st == TRC_OK) then
            st = trc_run_scf(context)
            if (st == TRC_OK .or. st == TRC_ERR_NOCONV) then
               st = trc_converged(context, conv)
               converged_now = (conv /= 0)
            end if
         end if
      end if

      if (.not. converged_now) then
         why = "the SCF did not converge at this geometry"
         return
      end if
      if (cur_opts%rimp2) then
         ! trc_run_scf cleared the previous geometry's RI-MP2 result; the
         ! correlation must be this geometry's before trc_energy/
         ! trc_run_gradient read it (trc_opt_options_t%rimp2).
         st = trc_run_rimp2(context)
         if (st /= TRC_OK) then
            block
               character(kind=c_char) :: message_buffer(MSG_LEN)
               st = trc_message(context, message_buffer, int(size(message_buffer), c_int))
               why = "trc_run_rimp2: "//opt_io_f_string(message_buffer)
            end block
            return
         end if
      end if
      if (cur_opts%rccsd) then
         ! Anything but TRC_OK fails the step, TRC_ERR_NOCONV included (trc_opt_options_t%rccsd).
         st = trc_run_rccsd(context)
         if (st /= TRC_OK) then
            block
               character(kind=c_char) :: message_buffer(MSG_LEN)
               st = trc_message(context, message_buffer, int(size(message_buffer), c_int))
               why = "trc_run_rccsd: "//opt_io_f_string(message_buffer)
            end block
            return
         end if
      end if
      if (cur_opts%tddft) then
         ! trc_run_scf cleared the previous geometry's excitation energies: this geometry's roots
         ! must be there before trc_run_gradient differentiates the followed one.
         st = trc_run_tddft(context)
         if (st /= TRC_OK) then
            block
               character(kind=c_char) :: message_buffer(MSG_LEN)
               st = trc_message(context, message_buffer, int(size(message_buffer), c_int))
               why = "trc_run_tddft: "//opt_io_f_string(message_buffer)
            end block
            return
         end if
         why = watch_followed_state()
         if (len_trim(why) > 0) return
      end if
      ! From here on there IS a converged SCF on `context` to warm-start a
      ! LATER evaluation's guess from (density or projected orbitals, per
      ! cur_opts%guess_kind).
      st = trc_nspin(context, nspin_c)
      st = trc_iterations(context, niter_c)
      niter = int(niter_c)
      ok = .true.
      ! --opt-neb has no single "accepted step" the way consider_step counts
      ! for the single-state path (cb_put_coords never calls it for NEB --
      ! see that routine's own comment), so total_scf_iters is kept valid
      ! for NEB by counting every SCF HERE instead, per_image or shared
      ! alike (neb_scf_iters, below, is the additional PER-IMAGE
      ! breakdown, per_image only).
      if (opt_is_neb) total_scf_iters = total_scf_iters + niter
      if (per_image) then
         have_prev_scf_img(image) = .true.
         cached_nspin_img(image) = nspin_c
         neb_scf_iters(image) = neb_scf_iters(image) + niter
         ! Persist THIS image's own converged density for the NEXT time it
         ! is evaluated -- fetched fresh now, since `density_buffer` above (if
         ! allocated at all) still held the OLD one. nao/nspin are only
         ! KNOWN now (a successful SCF just ran), so image_densities is grown
         ! to the real size the first time this fires -- see
         ! trc_dlfind_optimize's own comment on why it cannot be sized
         ! any earlier.
         st = trc_nao(context, nao_c)
         block
            integer :: real_size
            real_size = int(nao_c)*int(nao_c)*int(nspin_c)
            if (real_size > 0 .and. real_size /= size(image_densities, 1)) then
               block
                  real(c_double), allocatable :: grown(:, :)
                  integer :: copy_n
                  allocate (grown(real_size, n_images_dlf), source=0.0_c_double)
                  copy_n = min(real_size, size(image_densities, 1))
                  grown(1:copy_n, :) = image_densities(1:copy_n, :)
                  call move_alloc(grown, image_densities)
               end block
            end if
            if (real_size == size(image_densities, 1)) st = trc_density(context, image_densities(:, image))
         end block
      else
         have_prev_scf = .true.
         cached_nspin = nspin_c
      end if
      last_scf_xyz = xyz   ! cb_get_hessian's own redundant-SCF check, below
      if (allocated(density_buffer)) deallocate (density_buffer)
   end subroutine scf_at_geometry

   function trc_opt_judge_followed_state(w) result(why)
      !! The excited-state optimisation follows one ROOT NUMBER, and two roots that cross swap the numbers: the
      !! optimiser would then walk down another state's surface with this one's label. A crossing cannot be seen from
      !! the number, so two signs are watched, from the roots of one evaluation `w`: another solved root within
      !! `w%gap_warn` of the followed one (a crossing or an avoided crossing is near; zero switches this off), and a
      !! change of the followed root's dominant orbital pair (counted from the HOMO and the LUMO, which orbital
      !! phases and the order within a degenerate pair do not touch) since the last accepted step, `w%ref_hole` and
      !! `w%ref_particle`. A swap of two states with the same dominant pair is not seen.
      !! Each is a warning, counted in `w%n_gap_warnings` and `w%n_state_changes`, unless `w%strict` is set: then
      !! the pair change is not a warning but the returned message, which fails the evaluation. A gap is never an
      !! error. Returns "" when the evaluation may go on.
      type(trc_opt_watch_t), intent(inout) :: w
      character(len=256) :: why
      integer :: k
      real(dp) :: gap

      why = ""
      if (.not. allocated(w%omega) .or. .not. allocated(w%hole) .or. .not. allocated(w%particle) .or. &
          .not. allocated(w%weight)) then
         why = "the followed-state check was given no roots"
         return
      end if
      if (w%followed < 1 .or. w%followed > size(w%omega)) then
         why = "the followed TDDFT root "//to_string(w%followed)//" is not among the "//to_string(size(w%omega))// &
               " solved roots"
         return
      end if
      do k = 1, size(w%omega)
         if (k == w%followed) cycle
         gap = abs(w%omega(k) - w%omega(w%followed))
         if (gap < w%gap_warn) then
            w%n_gap_warnings = w%n_gap_warnings + 1
            call global_logger%warning("--opt --tddft: root "//to_string(k)//" lies only "//to_string(gap, "es9.2")// &
                                       " Eh from the followed root "//to_string(w%followed)// &
                                       "; the states may cross and the optimisation may switch surface")
         end if
      end do
      if (w%ref_hole > 0) then
         if (w%hole(w%followed) /= w%ref_hole .or. w%particle(w%followed) /= w%ref_particle) then
            w%n_state_changes = w%n_state_changes + 1
            why = "the dominant orbital pair of root "//to_string(w%followed)//" changed from "// &
                  trc_tddft_run_pair_label(w%ref_hole, w%ref_particle)//" to "// &
                  trc_tddft_run_pair_label(w%hole(w%followed), w%particle(w%followed))//" (weight "// &
                  to_string(w%weight(w%followed), "f5.2")//"): the followed state may have changed character"
            if (w%strict) then
               why = "--tddft-strict-root: "//trim(why)
            else
               call global_logger%warning("--opt --tddft: "//trim(why))
               why = ""
            end if
         end if
      end if
   end function trc_opt_judge_followed_state

   function watch_followed_state() result(why)
      !! The roots of the evaluation just run on `context`, judged by `trc_opt_judge_followed_state` against the last
      !! accepted step's pair (not in a NEB run, whose images are different geometries by design).
      character(len=256) :: why
      type(trc_opt_watch_t) :: w
      integer(c_int) :: st, nroots, target_root
      real(c_double), allocatable :: omega(:), oscillator(:), ynorm(:), dipole(:), weight(:)
      integer(c_int), allocatable :: hole(:), particle(:)

      why = ""
      ! The root is the context's own (trc_set_tddft), never a second copy.
      st = trc_tddft_target_root(context, target_root, nroots)
      w%followed = int(target_root)
      st = trc_tddft_nroots(context, nroots)
      if (st /= TRC_OK .or. w%followed < 1 .or. w%followed > nroots) then
         why = "the followed TDDFT root "//to_string(w%followed)//" is not among the "//to_string(int(nroots))// &
               " solved roots"
         return
      end if
      allocate (omega(nroots), oscillator(nroots), ynorm(nroots), dipole(3*nroots), weight(nroots))
      allocate (hole(nroots), particle(nroots))
      st = trc_tddft_energies(context, nroots, omega, oscillator, ynorm, dipole)
      if (st /= TRC_OK) then
         why = "trc_tddft_energies failed"
         return
      end if
      st = trc_tddft_character(context, nroots, hole, particle, weight)
      if (st /= TRC_OK) then
         why = "trc_tddft_character failed"
         return
      end if
      w%omega = real(omega, dp)
      w%weight = real(weight, dp)
      w%hole = int(hole)
      w%particle = int(particle)
      w%gap_warn = cur_opts%tddft_gap_warn
      w%strict = cur_opts%tddft_strict
      if (.not. opt_is_neb) then
         w%ref_hole = followed_hole
         w%ref_particle = followed_particle
      end if
      w%n_gap_warnings = n_gap_warnings
      w%n_state_changes = n_state_changes
      why = trc_opt_judge_followed_state(w)
      n_gap_warnings = w%n_gap_warnings
      n_state_changes = w%n_state_changes
      pending_hole = w%hole(w%followed)
      pending_particle = w%particle(w%followed)
   end function watch_followed_state

   subroutine cb_get_gradient(nvar, coords, energy, gradient, iimage, kiter, status) bind(c)
      !! DL-FIND asking for the energy and gradient at a geometry -- an
      !! accepted step OR a line-search trial point; cb_put_coords, not
      !! this, is where an ACCEPTED step is recorded (line-search trials
      !! hit this callback too, so counting evaluations here would
      !! overcount accepted steps).
      integer(c_int), intent(in), value :: nvar
      real(c_double), intent(in) :: coords(nvar)
      real(c_double), intent(out) :: energy
      real(c_double), intent(out) :: gradient(nvar)
      integer(c_int), intent(in), value :: iimage
         !! image index; always 1 outside --opt-neb. For --opt-neb, DL-FIND
         !! calls this once per image, 1-based, every cycle (verified
         !! against dl-find.f90's own main loop: one dlf_get_gradient per
         !! image, immediately followed by dlf_put_coords for THAT image --
         !! "last_image" below is what lets cb_put_coords attribute its own
         !! call to the right one), plus once more at image n_images_dlf
         !! (DL-FIND's own scratch slot) once climbing starts.
      integer(c_int), intent(in), value :: kiter    !! microiteration flag; unused
      integer(c_int), intent(out) :: status

      real(dp) :: xyz(3, natm)
      integer(c_int) :: st, nspin_c
      real(c_double) :: e
      real(c_double), allocatable :: gbuf(:)
      logical :: ok
      character(len=512) :: why
      character(kind=c_char) :: message_buffer(MSG_LEN)
      integer :: img, niter_here
      real(dp) :: gmax_here, grms_here

      n_evals = n_evals + 1
      xyz = reshape(real(coords, dp), [3, natm])

      img = 1
      if (opt_is_neb) img = max(1, min(int(iimage), n_images_dlf))
      last_image = img

      ! Test-only hook: TRC_OPT_TEST_FAIL_AFTER_EVALS, read only here, lets
      ! a test force a failing evaluation at a chosen point deterministically
      ! (never from a real SCF non-convergence, which would be a flaky
      ! trigger) to exercise fail_eval's write-before-error-stop path.
      ! Unset or non-positive: no effect, every build.
      if (test_fail_after_evals() > 0 .and. n_evals >= test_fail_after_evals()) then
         call fail_eval(nvar, energy, gradient, status, &
                        "TRC_OPT_TEST_FAIL_AFTER_EVALS forced a failure at evaluation "//to_string(n_evals))
         return
      end if

      call scf_at_geometry(xyz, img, niter_here, ok, why)
      last_niter = niter_here
      if (.not. ok) then
         call fail_eval(nvar, energy, gradient, status, trim(why))
         return
      end if

      st = trc_run_gradient(context)
      if (st /= TRC_OK) then
         st = trc_message(context, message_buffer, int(size(message_buffer), c_int))
         call fail_eval(nvar, energy, gradient, status, "trc_run_gradient: "//opt_io_f_string(message_buffer))
         return
      end if

      allocate (gbuf(nvar))
      st = trc_gradient(context, gbuf)
      if (st /= TRC_OK) then
         call fail_eval(nvar, energy, gradient, status, "trc_gradient failed after a successful trc_run_gradient")
         deallocate (gbuf)
         return
      end if
      if (cur_opts%tddft) then
         st = trc_tddft_energy(context, e)
      else
         st = trc_energy(context, e)
      end if
      if (st /= TRC_OK) then
         ! The energy DL-FIND compares trial points by: a status lost here would hand it an unset number.
         if (cur_opts%tddft) then
            why = "trc_tddft_energy failed after a successful trc_run_gradient"
         else
            why = "trc_energy failed after a successful trc_run_gradient"
         end if
         call fail_eval(nvar, energy, gradient, status, trim(why))
         deallocate (gbuf)
         return
      end if
      st = trc_nspin(context, nspin_c)
      cached_nspin = nspin_c
      ! The max CARTESIAN COMPONENT, matching DL-FIND's own test
      ! (dlf_convergence.f90's convergence_set_info: valg=maxval(abs(
      ! gradient))) and what --opt-gtol's own help/the JSON document --
      ! NOT the largest per-atom gradient NORM, which is a different,
      ! larger number for the same gradient whenever more than one
      ! component of an atom's gradient is non-negligible.
      gmax_here = maxval(abs(real(gbuf, dp)))
      grms_here = sqrt(sum(real(gbuf, dp)**2)/real(nvar, dp))
      last_gmax = gmax_here
      last_grms = grms_here
      if (opt_is_neb) then
         neb_last_gmax(img) = gmax_here
         neb_last_grms(img) = grms_here
         neb_last_grad(:, :, img) = reshape(real(gbuf, dp), [3, natm])
      end if
      if (cur_opts%algorithm == TRC_OPT_ALG_STOCHASTIC .or. cur_opts%algorithm == TRC_OPT_ALG_GENETIC) then
         call push_global_eval(real(e, dp), gmax_here, grms_here)
      end if

      energy = e
      gradient = gbuf
      status = 0_c_int
      deallocate (gbuf)

   end subroutine cb_get_gradient

   subroutine fail_eval(nvar, energy, gradient, status, why)
      !! Marks an evaluation as failed: zero energy and gradient, status = 1. DL-FIND has no
      !! recovery path here. Its dlf_fail ends in `error stop`, so api_dl_find never returns
      !! and trc_dlfind_optimize's own reporting never runs. Any output a finished run writes
      !! to disk must therefore be written from here, before status is returned.
      integer(c_int), intent(in), value :: nvar
      real(c_double), intent(out) :: energy
      real(c_double), intent(out) :: gradient(nvar)
      integer(c_int), intent(out) :: status
      character(len=*), intent(in) :: why
      eval_failed = .true.
      eval_fail_msg = why
      call global_logger%error("--opt: "//trim(why))
      call global_logger%error("--opt: DL-FIND has no recovery from a failed evaluation and is about "// &
                               "to stop this process -- writing the last accepted geometry, the "// &
                               "trajectory so far and the JSON optimization block (if requested) now")
      call write_failure_outputs(why)
      energy = 0.0_c_double
      gradient = 0.0_c_double
      status = 1_c_int
   end subroutine fail_eval

   subroutine write_failure_outputs(reason)
      !! See fail_eval's own header for why this runs from inside a
      !! callback rather than after trc_dlfind_optimize returns. Always the
      !! last ACCEPTED geometry/energy (latest_coords/latest_energy) and
      !! the ACCEPTED trajectory collected so far -- never this failed
      !! trial's own coordinates, which cb_get_gradient's caller (DL-FIND)
      !! is about to discard anyway.
      character(len=*), intent(in) :: reason
      if (opt_str_set(cur_opts%opt_xyz_path)) then
         call opt_io_write_opt_xyz_frame(cur_opts%opt_xyz_path, natm, znuc, latest_energy, latest_coords, &
                                  "NOT CONVERGED / FAILED: "//trim(reason))
      end if
      if (opt_str_set(cur_opts%traj_xyz_path) .and. traj_n > 0) then
         call opt_io_write_traj_xyz_frames(cur_opts%traj_xyz_path, natm, znuc, traj_n, traj_xyz(:, :, 1:traj_n), &
                                    traj_e(1:traj_n))
      end if
      if (opt_str_set(cur_opts%json_path)) then
         block
            type(trc_opt_failure_t) :: info
            info%geometry = opt_str_or_blank(cur_opts%geometry_path)
            info%reason = reason
            info%steps = n_steps
            info%energy_evaluations = n_evals
            info%final_energy = latest_energy
            info%final_gradient_max = accepted_gmax
            info%final_gradient_rms = accepted_grms
            info%coords_name = opt_str_or_blank(cur_opts%coords_name)
            info%guess_name = opt_str_or_blank(cur_opts%guess_name)
            call opt_io_write_opt_failure_json(cur_opts%json_path, info, traj_e(1:traj_n))
         end block
      end if
   end subroutine write_failure_outputs

   pure function wants_terco_hessian(opts) result(wants)
      !! Whether this run would ask cb_get_hessian for terco's own Hessian: a P-RFO saddle search or a
      !! Newton-Raphson step with the terco source. Where trc_run_hessian refuses the method,
      !! cb_get_hessian could only decline, and DL-FIND would quietly use its own differences instead.
      type(trc_opt_options_t), intent(in) :: opts
      logical :: wants
      wants = opts%hessian_source == TRC_OPT_HESS_TERCO .and. &
              ((opts%target_kind == TRC_OPT_TARGET_SADDLE .and. opts%saddle_method == TRC_OPT_SADDLE_PRFO) .or. &
               opts%algorithm == TRC_OPT_ALG_NR)
   end function wants_terco_hessian

   pure function opt_str_set(s) result(set)
      !! Whether an optional trc_opt_options_t path field was actually
      !! given a value -- unallocated (a caller that never set it, e.g.
      !! test/standalone/bench_opt_warmstart.F90) and "" (set, but asking for no file)
      !! both mean "do not write", and `len()` on an unallocated deferred-
      !! length allocatable is undefined, so this checks `allocated` first.
      character(len=:), allocatable, intent(in) :: s
      logical :: set
      set = allocated(s)
      if (set) set = len(s) > 0
   end function opt_str_set

   pure function opt_str_or_blank(s) result(text)
      character(len=:), allocatable, intent(in) :: s
      character(len=:), allocatable :: text
      if (allocated(s)) then
         text = s
      else
         text = ""
      end if
   end function opt_str_or_blank

   subroutine cb_put_coords(nvar, switch, energy, coords, iam) bind(c)
      !! Records the geometry DL-FIND has just evaluated.
      !!   switch 1: an ordinary evaluation, called for EVERY one, accepted or not. Acceptance
      !!     is decided below, following DL-FIND's rule for the algorithm in use; n_steps and
      !!     the rest are updated only when the step is accepted.
      !!   switch 3: the transition structure, a redundant report of the last switch-1 point.
      !!     It snapshots ts_* and never counts as a step.
      !!   switch 4/5: connect's two downhill minima. Each resets the acceptance state, because
      !!     DL-FIND resets its trust radius and energy reference for each task 1011 phase.
      integer(c_int), intent(in), value :: nvar
      integer(c_int), intent(in), value :: switch
      real(c_double), intent(in), value :: energy
      real(c_double), intent(in) :: coords(nvar)
      integer(c_int), intent(in), value :: iam   !! task id; only task 0 ever reports (ntasks = 1 here anyway)

      if (iam /= 0_c_int) return
      if (nvar /= 3*natm) return

      if (opt_is_neb .and. switch == DLF_PUT_STEP) then
         ! --opt-neb: this callback carries no iimage of its own, so
         ! `last_image` (set by the cb_get_gradient call that always
         ! immediately precedes it, for the SAME image -- verified against
         ! dl-find.f90's own main loop) is what this geometry belongs to.
         ! Recorded as "the latest accepted geometry for this image" rather
         ! than through consider_step's ordinary single-trajectory
         ! bookkeeping, which has no per-image notion at all; each
         ! overwrite is harmless because the last one standing, once
         ! api_dl_find returns, IS the converged path.
         neb_last_coords(:, :, last_image) = reshape(real(coords, dp), [3, natm])
         neb_last_energy(last_image) = real(energy, dp)
         neb_have_image(last_image) = .true.
         have_result = .true.
         ! One accepted step per PATH CYCLE, not per image (this module's
         ! own header, "ACCEPTED-STEP BOOKKEEPING"): a new cycle is
         ! detected here as the per-image index wrapping back down from
         ! the previous call (cb_get_gradient's own docstring: one
         ! dlf_get_gradient/dlf_put_coords pair per image, every cycle,
         ! plus one more at the scratch climbing slot once climbing
         ! starts -- that scratch index is always LARGER than any regular
         ! image, so it never itself looks like a wrap).
         if (last_image <= neb_prev_image) n_steps = n_steps + 1
         neb_prev_image = last_image
         return
      end if

      select case (switch)
      case (DLF_PUT_STEP, DLF_PUT_GLOBAL_BEST)
         ! DLF_PUT_GLOBAL_BEST (-1): dlf_parallel_opt.f90's own genetic
         ! algorithm never calls dlf_put_coords with switch 1 the way
         ! stochastic's dlf_stoch_endcycle does -- its only report is the
         ! po_nsave-slot loop after the cycles loop ends, switch = -i for
         ! the i-th saved minimum, LOWEST energy first (dlf_sort runs
         ! before each slot is saved). -1 is that lowest one; -2 and
         ! below (a second, third, ... local minimum the population also
         ! found) are not this run's own answer and are ignored below.
         ! accept_rule stays ACCEPT_ALWAYS for both global algorithms, so
         ! consider_step records it unconditionally.
         call consider_step(coords, energy)
      case (DLF_PUT_TS)
         have_ts = .true.
         ts_energy = latest_energy
         ts_coords = latest_coords
         ts_gmax = accepted_gmax
         ts_grms = accepted_grms
         if (cur_opts%connect) then
            accept_rule = ACCEPT_ENERGY
            have_accepted_energy = .false.
         end if
      case (DLF_PUT_MIN_PLUS)
         have_min_plus = .true.
         min_plus_energy = real(energy, dp)
         min_plus_coords = reshape(real(coords, dp), [3, natm])
         min_plus_gmax = accepted_gmax
         min_plus_grms = accepted_grms
         call global_logger%info("   opt-connect: minimum (+distort)   E = "//to_string(min_plus_energy)//" Eh")
         have_accepted_energy = .false.   ! DL-FIND resets toldenergy before the second downhill run too
      case (DLF_PUT_MIN_MINUS)
         have_min_minus = .true.
         min_minus_energy = real(energy, dp)
         min_minus_coords = reshape(real(coords, dp), [3, natm])
         min_minus_gmax = accepted_gmax
         min_minus_grms = accepted_grms
         call global_logger%info("   opt-connect: minimum (-distort)   E = "//to_string(min_minus_energy)//" Eh")
      case default
         ! switch 2 (a TS-mode report, task 1001 -- not offered here) or
         ! anything else DL-FIND might send: nothing to record.
      end select

   end subroutine cb_put_coords

   subroutine consider_step(coords, energy)
      !! An ordinary evaluation (switch 1): total_scf_iters counts it
      !! regardless (trc_opt_result_t%total_scf_iterations's own header --
      !! a rejected trial's SCF iterations are real work too), then
      !! accept_rule decides whether it is ALSO an accepted step --
      !! everything else here (the latest point, the step counter, the
      !! trajectory) only updates when it is.
      real(c_double), intent(in) :: coords(3*natm)
      real(c_double), intent(in), value :: energy
      real(dp) :: wall, e, de
      logical :: accepted

      total_scf_iters = total_scf_iters + last_niter

      e = real(energy, dp)
      if (accept_rule == ACCEPT_ENERGY) then
         accepted = (.not. have_accepted_energy) .or. (e < last_accepted_energy)
      else
         accepted = .true.
      end if
      if (.not. accepted) then
         call global_logger%verbose("   opt trial rejected: E = "//to_string(e)// &
                                    " Eh (last accepted "//to_string(last_accepted_energy)//" Eh)")
         return
      end if
      ! consider_step's own dE column: the PREVIOUS accepted step's energy
      ! -- exactly what have_accepted_energy/last_accepted_energy already
      ! track, read here before this step overwrites them.
      de = 0.0_dp
      if (have_accepted_energy) de = e - last_accepted_energy
      have_accepted_energy = .true.
      last_accepted_energy = e

      latest_coords = reshape(real(coords, dp), [3, natm])
      latest_energy = e
      accepted_gmax = last_gmax
      accepted_grms = last_grms
      if (cur_opts%algorithm == TRC_OPT_ALG_STOCHASTIC .or. cur_opts%algorithm == TRC_OPT_ALG_GENETIC) then
         ! The reported point's OWN gradient, not whatever cb_get_gradient
         ! last happened to compute (this subroutine's own header, the
         ! global-search case) -- see global_eval_count's own comment.
         call lookup_global_eval(e, accepted_gmax, accepted_grms)
      end if
      have_result = .true.
      n_steps = n_steps + 1
      if (cur_opts%tddft) then
         followed_hole = pending_hole
         followed_particle = pending_particle
      end if

      call step_clock%stop()
      wall = step_clock%get_elapsed_time()
      ! Header (and its underline) once, right before the first accepted
      ! step's own row -- not up front in trc_dlfind_optimize, since
      ! --opt-neb never calls this routine at all (cb_put_coords's own
      ! NEB branch) and would otherwise get a table header for a table
      ! that never appears. mqc's own style (read read-only from
      ! metalquicha): a label row, bare aligned columns under it, never
      ! a label repeated on every data row -- app/main.F90's own
      ! opt_summary prints the matching closing rule once the whole run
      ! (trc_dlfind_optimize) returns, since this routine has no way to
      ! know which call is the last one.
      if (n_steps == 1) then
         call global_logger%info(TRC_OPT_STEP_HEADER)
         call global_logger%info(TRC_OPT_STEP_RULE)
      end if
      block
         character(len=1024) :: line
         write (line, "(i7,f22.12,es15.4,es14.4,es14.4,i8,f9.2)") &
            n_steps, latest_energy, de, accepted_gmax, accepted_grms, last_niter, wall
         call global_logger%info("   "//trim(line))
      end block
      call step_clock%start()

      if (traj_n >= traj_cap) call grow_traj()
      traj_n = traj_n + 1
      traj_e(traj_n) = latest_energy
      traj_xyz(:, :, traj_n) = latest_coords
   end subroutine consider_step

   subroutine grow_traj()
      !! Doubles traj_e/traj_xyz's capacity with move_alloc rather than
      !! drop a frame past traj_cap -- HDLC/DLC's `trerun_energy`
      !! evaluations (dl-find.f90's own COORDS TRANSFORM section) do not
      !! advance `stat%ccycle`, so more accepted steps than
      !! trc_dlfind_optimize's own starting traj_cap is possible in those
      !! coordinate systems.
      real(dp), allocatable :: new_e(:)
      real(dp), allocatable :: new_xyz(:, :, :)
      integer :: new_cap
      new_cap = traj_cap*2
      allocate (new_e(new_cap))
      allocate (new_xyz(3, natm, new_cap))
      new_e(1:traj_cap) = traj_e
      new_xyz(:, :, 1:traj_cap) = traj_xyz
      call move_alloc(new_e, traj_e)
      call move_alloc(new_xyz, traj_xyz)
      traj_cap = new_cap
   end subroutine grow_traj

   subroutine push_global_eval(energy, gmax, grms)
      !! Records one cb_get_gradient evaluation's own (energy, gmax, grms)
      !! into the ring buffer lookup_global_eval reads back from -- see
      !! global_eval_count's own comment for why. Overwrites the oldest
      !! entry once full; a population search re-evaluates the same
      !! candidates every cycle, so the entry this run actually needs is
      !! always recent.
      real(dp), intent(in) :: energy, gmax, grms
      global_eval_energy(global_eval_next) = energy
      global_eval_gmax(global_eval_next) = gmax
      global_eval_grms(global_eval_next) = grms
      global_eval_next = global_eval_next + 1
      if (global_eval_next > GLOBAL_EVAL_HIST) global_eval_next = 1
      global_eval_count = min(global_eval_count + 1, GLOBAL_EVAL_HIST)
   end subroutine push_global_eval

   subroutine lookup_global_eval(energy, gmax, grms)
      !! Finds the MOST RECENT push_global_eval entry whose energy
      !! matches `energy` bit for bit (dlf_parallel_opt.f90 carries an
      !! evaluated candidate's energy through its own arrays unchanged,
      !! never recomputing it, so an exact match is the right test, not
      !! a tolerance) and overwrites gmax/grms with its own. Leaves
      !! gmax/grms untouched (the caller's own last_gmax/last_grms
      !! fallback) when no entry matches -- defensive only; every energy
      !! dlf_put_coords reports here should have come from a push first.
      real(dp), intent(in) :: energy
      real(dp), intent(inout) :: gmax, grms
      integer :: k, j
      do k = 1, global_eval_count
         j = global_eval_next - k
         if (j < 1) j = j + GLOBAL_EVAL_HIST
         if (global_eval_energy(j) == energy) then
            gmax = global_eval_gmax(j)
            grms = global_eval_grms(j)
            return
         end if
      end do
   end subroutine lookup_global_eval

   subroutine cb_get_hessian(nvar, coords, hessian, status) bind(c)
      !! Second derivatives for P-RFO/NR. With --opt-init-hessian terco, the SCF is converged
      !! at `coords` and terco's own finite-difference Hessian (6*natm+1 gradient evaluations)
      !! is built. A non-zero status is a supported decline: DL-FIND then falls back to its own
      !! two-point differences of the gradients it already requests.
      integer(c_int), intent(in), value :: nvar
      real(c_double), intent(in) :: coords(nvar)
      real(c_double), intent(out) :: hessian(nvar, nvar)
      integer(c_int), intent(out) :: status

      real(dp) :: xyz(3, natm)
      real(c_double), allocatable :: hbuf(:)
      integer(c_int) :: st
      integer :: niter, ndof
      logical :: ok, already_converged_here
      character(len=512) :: why

      hessian = 0.0_c_double

      if (cur_opts%hessian_source /= TRC_OPT_HESS_TERCO) then
         status = 1_c_int
         return
      end if

      xyz = reshape(real(coords, dp), [3, natm])
      ! DL-FIND asks for the Hessian right after accepting the step that
      ! needed it, at the SAME geometry cb_get_gradient (via
      ! scf_at_geometry) just converged -- skip re-running an identical
      ! SCF when that is exactly what happened, rather than pay for it
      ! twice. Bit-for-bit, not a tolerance: anything else means some
      ! other evaluation ran in between and the warm start is now stale.
      already_converged_here = .false.
      if (allocated(last_scf_xyz)) then
         if (size(last_scf_xyz) == size(xyz)) already_converged_here = all(xyz == last_scf_xyz)
      end if
      if (already_converged_here) then
         niter = 0
         ok = .true.
      else
         ! image 1: never reached for --opt-neb, which refuses
         ! --opt-init-hessian terco together with --opt-neb at the CLI.
         call scf_at_geometry(xyz, 1, niter, ok, why)
      end if
      if (.not. ok) then
         call global_logger%warning("--opt: terco's analytic-Hessian callback could not converge the SCF "// &
                                    "at this geometry ("//trim(why)//"); falling back to DL-FIND's own "// &
                                    "finite-difference Hessian")
         status = 1_c_int
         return
      end if

      st = trc_run_hessian(context)
      if (st /= TRC_OK) then
         call global_logger%warning("--opt: trc_run_hessian failed at this geometry; falling back to "// &
                                    "DL-FIND's own finite-difference Hessian")
         status = 1_c_int
         return
      end if

      ndof = 3*natm
      allocate (hbuf(ndof*ndof))
      st = trc_hessian(context, hbuf)
      if (st /= TRC_OK) then
         call global_logger%warning("--opt: trc_hessian failed after a successful trc_run_hessian; "// &
                                    "falling back to DL-FIND's own finite-difference Hessian")
         status = 1_c_int
         deallocate (hbuf)
         return
      end if

      hessian = reshape(real(hbuf, c_double), [ndof, ndof])
      n_hess_evals = n_hess_evals + 1
      status = 0_c_int
      deallocate (hbuf)
   end subroutine cb_get_hessian

   subroutine cb_get_multistate_gradients(nvar, coords, energy, gradient, coupling, &
                                          needcoupling, iimage, status) bind(c)
      !! Conical-intersection search -- not offered (this module's own
      !! header comment's "NOT exposed" list).
      integer(c_int), intent(in), value :: nvar
      real(c_double), intent(in) :: coords(nvar)
      real(c_double), intent(out) :: energy(2)
      real(c_double), intent(out) :: gradient(nvar, 2)
      real(c_double), intent(out) :: coupling(nvar)
      integer(c_int), intent(in), value :: needcoupling, iimage
      integer(c_int), intent(out) :: status
      energy = 0.0_c_double
      gradient = 0.0_c_double
      coupling = 0.0_c_double
      status = 1_c_int
   end subroutine cb_get_multistate_gradients

   subroutine cb_error() bind(c)
      !! DL-FIND's last word before libdlfind's own api.f90 executes
      !! `error stop` -- there is no recovering from this, which is why
      !! this bridge is linked only into terco_cli, never into libterco.
      !! Say what was being optimised while there is still somewhere to
      !! say it.
      call global_logger%error("--opt: DL-FIND failed internally and is about to stop the process "// &
                               "(atoms: "//to_string(natm)//", accepted steps so far: "//to_string(n_steps)// &
                               ", energy evaluations: "//to_string(n_evals)// &
                               ", Hessian evaluations: "//to_string(n_hess_evals)//")")
   end subroutine cb_error

   subroutine cb_update() bind(c)
      !! Called between steps; nothing here needs to happen then.
   end subroutine cb_update

   function test_fail_after_evals() result(n)
      !! TRC_OPT_TEST_FAIL_AFTER_EVALS, cached after the first read (one
      !! `get_environment_variable` call per process, not per evaluation).
      !! -1 (the cache's own "not read yet" AND "unset/unparseable" value)
      !! means disabled -- see cb_get_gradient's own comment for what this
      !! is for.
      integer :: n
      integer, save :: cached = -2   !! -2: not read yet; -1: read, disabled
      character(len=32) :: buffer
      integer :: ios, slen, stat
      if (cached == -2) then
         call get_environment_variable("TRC_OPT_TEST_FAIL_AFTER_EVALS", buffer, slen, stat)
         cached = -1
         if (stat == 0 .and. slen > 0) then
            read (buffer, *, iostat=ios) cached
            if (ios /= 0) cached = -1
         end if
      end if
      n = cached
   end function test_fail_after_evals

   function dlfind_print_level() result(printl)
      !! DL-FIND's own `printl`, from this process's logger level --
      !! DL-FIND writes straight to stdout and cannot be routed into
      !! pic_logger, so --silent/--verbose at least still mutes it.
      use pic_logger, only: debug_level, verbose_level
      integer(c_int) :: printl
      if (global_logger%log_level >= debug_level) then
         printl = 4_c_int
      else if (global_logger%log_level >= verbose_level) then
         printl = 2_c_int
      else
         printl = 0_c_int
      end if
   end function dlfind_print_level

end module trc_dlfind_bridge
#endif
