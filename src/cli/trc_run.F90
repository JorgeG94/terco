module trc_run
   !! Procedures formerly internal (`contains`) to `trc_main` are now module procedures that take
   !! the run's state as an explicit `run_t` argument.
   !!
   !! This is required. Any internal procedure in this executable, even an unused one, corrupts the
   !! two-electron Fock energy (it comes back exactly 0) when `trc_run_scf` runs on more than one rank
   !! with NVHPC 26.5 and this OpenMPI/HPCX. Reproduced with an empty, never-called `contains`
   !! procedure. The program that makes the collective call must have no sibling internal procedures.
   use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double, c_char
   use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
   use pic_types, only: dp
   use pic_error, only: error_t
   use pic_cli, only: cli_t
   use pic_logger, only: global_logger
   use pic_timer, only: timer_type
   use pic_mpi_lib, only: comm_t, abort_comm, pic_mpi_finalize
   use trc_capi, only: trc_dipole_moment, trc_spin_square, trc_message, TRC_OK, trc_nmo, trc_nao, trc_mo_energies, &
                       trc_mo_occupations, &
                       trc_symmetry_group, trc_symmetry_detected, trc_symmetry_residual, trc_symmetry_frame, &
                       trc_symmetry_nirrep, trc_symmetry_irrep_name, trc_symmetry_irrep_dim, trc_mo_irreps, &
                       trc_geometry, trc_symmetry_report_frame, trc_nelec_grid, trc_scf_history_size, trc_scf_history, &
                       trc_scf_events, TRC_SCF_NEVENTS, trc_diagnostics, TRC_NDIAGNOSTICS, TRC_ERR_BADARG, &
                       TRC_ERR_UNSUPPORTED, TRC_ERR_STATE, TRC_ERR_NOCONV
   use pic_strings, only: to_string
   use trc_app, only: app_f_string, app_element_symbol
   use trc_efp_quantum, only: trc_efp_quantum_energy_t
   use trc_efp_energy, only: trc_efp_energy_t
   use trc_efp_gradient, only: trc_efp_gradient_t
   use trc_run_codes, only: RUN_CODE_INVALID_INPUT, RUN_CODE_RUN_FAILED, RUN_CODE_BAD_ARGUMENT, RUN_CODE_UNSUPPORTED, &
                            RUN_CODE_INVALID_STATE, RUN_CODE_SCF_NOT_CONVERGED, RUN_CODE_LIBRARY_ERROR
   use trc_thermo, only: trc_thermo_result_t
   use trc_error, only: mass_error_t => error_t
   implicit none
   private
   public :: run_t, VERSION, run_die, run_quit, run_check, run_api, run_int_option, run_banner, run_summary, run_write_json, &
             run_note_noconv, run_gradient_summary, run_hessian_summary, run_build_masses, run_charges_summary, &
             run_fukui_summary, run_library_message
   public :: run_opt_capability_check, run_build_opt_residues, run_opt_summary, run_write_opt_xyz, run_write_traj_xyz
   public :: run_parse_opt_global_options
   public :: run_opt_geometry_is_linear, run_write_labelled_xyz, run_to_lower_alloc
   public :: run_parse_charges
   public :: run_parse_frozen_list, run_parse_constraints, run_check_opt_constrain_residues, &
             run_check_neb_endpoint, run_write_neb_path_xyz
   public :: run_read_xyz_frames
   public :: run_cc_parse, run_cc_configure, run_cc_execute
   public :: run_coupling_parse, run_coupling_check, run_coupling_execute, run_isotope_label
   public :: run_tddft_parse, run_tddft_configure, run_tddft_execute, run_tddft_summary
   public :: run_nmr_parse, run_nmr_execute, run_nmr_summary
   public :: run_makefp_parse, run_makefp_configure, run_makefp_execute, run_makefp_summary, run_makefp_write
   public :: run_efp
   public :: run_scf_record, run_properties, run_write_error_json, run_scan_json_arg
   public :: run_frontier, run_symmetry_collect, run_symmetry_refusal, run_symmetry_unsupported
   public :: run_symmetry_summary

#ifndef TERCO_VERSION
#define TERCO_VERSION "unknown"
#endif
   character(len=*), parameter :: VERSION = TERCO_VERSION

#ifndef TERCO_BUILD_DEVICE
#define TERCO_BUILD_DEVICE "unknown"
#define TERCO_BUILD_GPU_ARCH "unknown"
#define TERCO_BUILD_LMAX "unknown"
#define TERCO_BUILD_DF_LMAX "unknown"
#define TERCO_BUILD_DF_LMAX_AUX "unknown"
#define TERCO_BUILD_CART_ORDER "unknown"
#define TERCO_BUILD_MPI "unknown"
#define TERCO_BUILD_MULTICORE "unknown"
#define TERCO_BUILD_COMMIT "unknown"
#define TERCO_BUILD_COMPILER "unknown"
#define TERCO_BUILD_COMPILER_VERSION "unknown"
#define TERCO_BUILD_TYPE "unknown"
#endif
   character(len=*), parameter, public :: BUILD_DEVICE = TERCO_BUILD_DEVICE   !! "yes" for a GPU build, else "no"
   character(len=*), parameter, public :: BUILD_GPU_ARCH = TERCO_BUILD_GPU_ARCH   !! the -gpu=ccNN flag; unused on a host build
   character(len=*), parameter, public :: BUILD_LMAX = TERCO_BUILD_LMAX
   character(len=*), parameter, public :: BUILD_DF_LMAX = TERCO_BUILD_DF_LMAX
   character(len=*), parameter, public :: BUILD_DF_LMAX_AUX = TERCO_BUILD_DF_LMAX_AUX
   character(len=*), parameter, public :: BUILD_CART_ORDER = TERCO_BUILD_CART_ORDER   !! within-shell Cartesian order
   character(len=*), parameter, public :: BUILD_MPI = TERCO_BUILD_MPI   !! "yes" with TERCO_ENABLE_MPI
   character(len=*), parameter, public :: BUILD_MULTICORE = TERCO_BUILD_MULTICORE   !! "yes" for the -stdpar=multicore build
   character(len=*), parameter, public :: BUILD_COMMIT = TERCO_BUILD_COMMIT
   !! `git describe --always --dirty` at the last CMake configure, "unknown" outside a checkout.
   character(len=*), parameter, public :: BUILD_COMPILER = TERCO_BUILD_COMPILER
   character(len=*), parameter, public :: BUILD_COMPILER_VERSION = TERCO_BUILD_COMPILER_VERSION
   character(len=*), parameter, public :: BUILD_TYPE = TERCO_BUILD_TYPE

   type :: run_makefp_t
      !! The potential `--make-efp` read back from the library: the arrays of the trc_makefp_* getters, flat, in their order
      integer :: npoint = 0, nlmo = 0, ncore = 0, nocc = 0, nao = 0, nfreq = 0
      real(c_double), allocatable :: points(:), mass(:), nuclear(:)
      integer(c_int), allocatable :: atoms(:)
      real(c_double), allocatable :: electronic(:), dipole(:), quadrupole(:), octupole(:)
      real(c_double), allocatable :: screen2(:), screen(:)
      real(c_double) :: rms(2) = 0.0_c_double
      logical :: fit_converged(2) = .false.
      real(c_double), allocatable :: centroid(:), orbitals(:), fock(:), canonical(:), canonical_energy(:)
      real(c_double), allocatable :: frequency(:), weight(:), static_pol(:), dynamic_pol(:), dipquad(:), quadquad(:)
   end type run_makefp_t

   type :: run_t
      !! Every setting and result `trc_main`'s procedures need, passed
      !! explicitly -- see this module's own header comment for why.
      type(cli_t) :: cli
      type(error_t) :: err
      type(c_ptr) :: h
      character(len=:), allocatable :: geom, basis_arg, basis_path, aux_path, jkfit_path, func, guess, title, json
      character(len=:), allocatable :: ecp_path   !! "" when --ecp was not given (auto-attach decides)
      character(len=:), allocatable :: pcm
      character(len=:), allocatable :: save_scf, restart   !! "" when not asked for
      integer, allocatable :: z(:)
      integer :: natm, chrg, uhf, nelec, mult, grid, nlc_grid
      integer :: ecp_core = 0   !! core electrons the ECP replaces, summed over atoms (0 with none)
      integer(c_int) :: nao, conv, niter, sph, npcm
      real(dp) :: econv, gconv, thresh, eps
      real(dp) :: lindep = -1.0_dp  !! --lindep, negative = the library's default
      integer :: ndiis = 10              !! --diis
      real(dp) :: level_shift = 1.0_dp   !! --level-shift (only passed when given)
      logical :: adiis = .false.         !! --adiis
      logical :: accel_set = .false.     !! any of --adiis/--damp/--damp-steps/--diis-start given
      integer :: ndamp = -1              !! --damp-steps; -1 = by spin
      real(dp) :: damp = 0.3_dp          !! --damp
      real(dp) :: diis_start = -1.0_dp   !! --diis-start; -1 = by spin
      logical :: soscf = .false.         !! --soscf
      real(dp) :: soscf_start = -1.0_dp  !! --soscf-start; -1 = the library's default (1e-2)
      logical :: mom = .false.           !! --mom
      real(dp) :: level_shift_until = 0.0_dp  !! --level-shift-until; 0 = off once DIIS starts
      logical :: gdm = .false.           !! --gdm
      real(dp) :: gdm_start = 0.0_dp     !! --gdm-start; 0 = the library's default (0.1)
      real(dp) :: gdm_max_rotation = 0.0_dp  !! --gdm-max-rotation; 0 = the library's default (0.2)
      real(c_double) :: etot, enuc, eone, etwo, exc, eos, ess, epcm, qpcm
      logical :: rimp2, df
      ! --riccsd / --riccsd-t (trc_run_cc.F90). A 0 setting is the library's default. Every component has a
      ! default: nvfortran gives a plain one whatever the stack held, where gfortran happens to give zero.
      logical :: cc = .false.           !! RI-CCSD, or RI-CCSD(T) with `cc_triples`
      logical :: cc_triples = .false.   !! --riccsd-t
      real(dp) :: cc_econv = 0.0_dp, cc_tconv = 0.0_dp   !! --cc-econv, --cc-tconv
      integer :: cc_iterations = 0, cc_diis = 0, cc_ladder = 0, cc_triples_routine = 0
      real(dp) :: cc_budget_mib = 0.0_dp   !! --cc-triples-budget in MiB
      logical :: cc_ran = .false.       !! trc_run_rccsd left energies (converged or not)
      logical :: cc_converged = .false., cc_has_triples = .false.
      logical :: cc_t_failed = .false.  !! the CCSD converged and (T) failed: `cc_message` says why
      character(len=512) :: cc_message = ""   !! the library's message of the last trc_run_rccsd
      real(c_double) :: cc_e_mp2 = 0.0_c_double, cc_e_ccsd = 0.0_c_double, cc_e_t = 0.0_c_double
      real(c_double) :: cc_t1_diagnostic = 0.0_c_double
      integer(c_int) :: cc_niter = 0
      integer(c_int) :: cc_nfrozen = 0, cc_nactive = 0, cc_nvirtual = 0, cc_naux = 0   !! the spaces the CCSD used
      logical :: cc_open = .false.      !! the run took the open-shell (unrestricted) solver
      integer(c_int) :: cc_nactive_spin(2) = 0, cc_nvirtual_spin(2) = 0   !! alpha, beta (open shell)
      real(c_double) :: cc_e_mp2_spin(3) = 0.0_c_double   !! the RI-MP2 parts aa, bb, ab (open shell)
      real(c_double) :: cc_e_t_spin(4) = 0.0_c_double     !! the (T) spin cases aaa, bbb, aab, abb (open shell)
      ! --tddft (trc_run_excited.F90): excitation energies, and with --grad/--opt the gradient of root `tddft_root`.
      ! A 0 convergence setting is the library's default.
      logical :: tddft = .false.
      logical :: tddft_tda = .true.              !! --tddft-approx tda (the default); false is the full RPA
      integer :: tddft_nroots = 3, tddft_root = 1   !! --tddft-roots; --tddft-root, 1-based, the state --grad/--opt follow
      logical :: tddft_density_screen = .true.   !! the matvec's density screen (off with --no-tddft-density-screen)
      logical :: tddft_grid_response = .true.   !! Kohn-Sham: differentiate the grid too (off with --no-tddft-grid-response)
      real(dp) :: tddft_tol = 0.0_dp, tddft_cpks_tol = 0.0_dp
      integer :: tddft_iterations = 0, tddft_sweep = 0, tddft_missed_root = -1
      real(dp) :: tddft_gap_warn = 0.005_dp   !! --opt warns when the followed root is this close (Eh) to another; 0 never
      logical :: tddft_strict = .false.        !! --tddft-strict-root: --opt fails when the followed root's dominant pair changes
      logical :: tddft_ran = .false.
      character(len=:), allocatable :: tddft_spin
      !! --tddft-spin: "singlet" (the default), "triplet", "both" or "flip"; "unrestricted" for an open shell's default
      integer, allocatable :: tddft_spins(:)    !! (tddft_n) each root's multiplicity, 1 or 3; -1 unrestricted, -2 spin flip
      integer :: tddft_n = 0                    !! roots solved (twice --tddft-roots with --tddft-spin both)
      integer :: tddft_open = 0                 !! candidate Ritz pairs the missed-root check left open (0: window closed)
      real(dp), allocatable :: tddft_omega(:), tddft_osc(:), tddft_ynorm(:), tddft_weight(:)   !! (tddft_n)
      real(dp), allocatable :: tddft_dipole(:, :)   !! (3, tddft_n)
      integer, allocatable :: tddft_hole(:), tddft_particle(:)   !! dominant orbital pair, from the HOMO / the LUMO
      integer, allocatable :: tddft_hole_spin(:), tddft_particle_spin(:)   !! its spins: 1 alpha, 2 beta, 0 closed shell
      real(dp), allocatable :: tddft_spin_square(:)   !! (tddft_n) <S^2>, spin flip only
      real(c_double) :: tddft_etot = 0.0_c_double   !! E_SCF + omega of the target root
      logical :: dh = .false.   !! --func names a double hybrid: rimp2 runs even without --rimp2
      logical :: vv10 = .false.  !! --func has VV10 nonlocal correlation, on its own --nlc-grid
      real(c_double) :: pt2_cos = 0.0_c_double, pt2_css = 0.0_c_double, etot_dh = 0.0_c_double
      real(c_double) :: etot_total = 0.0_c_double
         !! trc_energy once the run's correlation is in: the SCF energy, plus
         !! the RI-MP2 correlation for --rimp2 (c_os E_os + c_ss E_ss for a
         !! double hybrid) -- the energy --grad/--opt/--hessian differentiate,
         !! so the one --opt reports and thermochemistry starts from.
      ! Frontier orbitals of the final SCF, per spin (run_frontier): column 1
      ! is the restricted or alpha set, column 2 beta. A spin with no occupied
      ! (or no virtual) level has has_homo (has_lumo) false.
      integer :: nspin = 1
      real(dp) :: homo(2) = 0.0_dp, lumo(2) = 0.0_dp
      logical :: has_homo(2) = .false., has_lumo(2) = .false.
      ! The final SCF's whole orbital set and its table (run_scf_record), for --json.
      real(dp), allocatable :: mo_eps(:, :), mo_occ(:, :)   !! (nmo, nspin) orbital energies (Eh) and occupations
      real(dp) :: nelec_grid = 0.0_dp                      !! what the Kohn-Sham grid integrated the density to
      integer :: nhist = 0                                  !! rows of the iteration table
      real(dp), allocatable :: hist_energy(:), hist_delta_e(:), hist_rms_d(:), hist_commutator(:)   !! (nhist)
      integer, allocatable :: hist_mode(:), hist_flags(:)   !! (nhist), trc_scf_history's codes
      integer :: scf_events(TRC_SCF_NEVENTS) = 0                         !! trc_scf_events
      integer :: diag(TRC_NDIAGNOSTICS) = 0               !! trc_diagnostics
      logical :: has_scf_record = .false.                   !! run_scf_record found a result to record
      ! The final SCF determinant's dipole (run_properties), atomic units, and for an unrestricted run <S^2>.
      logical :: has_dipole = .false.
      real(dp) :: dipole(3) = 0.0_dp
      logical :: has_spin_square = .false.
      real(dp) :: spin_square = 0.0_dp, spin_multiplicity = 0.0_dp
      ! --polarizability: the static dipole polarizability tensor, a.u. (CPHF, or CPKS with a functional)
      logical :: polar = .false.
      logical :: polar_ran = .false.
      ! --spin-spin-coupling: the Fermi-contact couplings (trc_run_coupling.F90), in the input's atom order.
      logical :: coupling = .false.
      logical :: coupling_ran = .false.
      real(dp), allocatable :: j_hz(:, :), k_reduced(:, :)
      integer, allocatable :: isotope(:)
      !! mass numbers, 0 for an element without one in the table
      real(dp), allocatable :: g_factor(:)
      real(dp) :: alpha(3, 3) = 0.0_dp
      ! --nmr (trc_run_shielding.F90): the GIAO shielding tensors, ppm, (field, moment, atom), and their invariants.
      logical :: nmr = .false.
      logical :: nmr_ran = .false.
      real(dp), allocatable :: nmr_sigma(:, :, :), nmr_dia(:, :, :), nmr_para(:, :, :)
      real(dp), allocatable :: nmr_isotropic(:), nmr_anisotropy(:)
      ! --make-efp (trc_run_fragment.F90): a zero setting is the library's default
      logical :: makefp = .false.
      logical :: makefp_quadrupole = .true.    !! --make-efp-dispersion all; false for dipole
      real(dp) :: makefp_vdw = 0.0_dp          !! --make-efp-vdw-scale
      integer :: makefp_sweeps = 0             !! --make-efp-screen-sweeps
      real(dp) :: makefp_memory = 0.0_dp       !! --make-efp-memory, GiB
      integer :: makefp_solver = 0             !! --make-efp-solver, trc_set_makefp_response's numbers
      real(dp) :: makefp_tolerance = 0.0_dp    !! --make-efp-tolerance
      integer :: makefp_iterations = 0         !! --make-efp-iterations
      logical :: makefp_exact_shift = .false.  !! --make-efp-shift exact
      real(dp) :: makefp_diffuse_switch = 0.0_dp  !! --make-efp-multipoles: 0 for nearest
      character(len=:), allocatable :: makefp_file   !! --make-efp-file, or <geometry>.efp
      logical :: makefp_ran = .false.
      type(run_makefp_t) :: fp
      logical :: grad_grid_response = .true.   !! Kohn-Sham --grad differentiates the grid too (off with --no-grad-grid-response)
      character(len=24) :: stage = "input"
         !! What the run is doing, for the "stage" of a failure's JSON: input, setup, scf, rimp2, ccsd, tddft, gradient,
         !! polarizability, nmr, makefp, hessian, ir-raman, optimization, analysis or output.
      logical :: json_prewritten = .false.   !! the optimiser already wrote a failure block into --json: keep it, add the error
      ! --symmetry: the request (`symmetry` is "off" unless asked; on/auto is
      ! reported in the input frame, C1 where unsupported), and what the SCF reported back
      ! (run_symmetry_collect): in the input frame for an on/auto request and
      ! the group's standard frame for an explicit one (`sym_input_frame`).
      character(len=:), allocatable :: symmetry, irrep_nelec
      logical :: sym_lenient = .false.      !! --symmetry on/auto (without --irrep-nelec): input frame, C1 fallback
      character(len=:), allocatable :: sym_fallback  !! what sent an on/auto request to C1 (e.g. "--opt"); empty = none
      logical :: sym_input_frame = .false.  !! the geometry, gradient and orbitals are in the user's input frame
      real(dp) :: sym_tol = 0.0_dp         !! --symmetry-tol, Bohr; 0 = the library's default
      logical :: sym_wanted = .true.       !! a request that needs the symmetry code (not off, not C1, not a fallback)
      logical :: sym_ran = .false.         !! the library ran a symmetry request
      logical :: sym_active = .false.      !! ... and used a group of more than one operation
      character(len=3) :: sym_used = "C1", sym_detected = "C1"
      real(dp) :: sym_residual = 0.0_dp
      real(dp) :: sym_rot(3, 3) = 0.0_dp
      real(dp) :: sym_shift(3) = 0.0_dp
      integer :: sym_nirrep = 0
      character(len=3), allocatable :: sym_irrep_names(:)
      integer, allocatable :: sym_irrep_dim(:), sym_mo_irrep(:, :)   !! (nirrep); (nmo, nspin)
      real(dp), allocatable :: sym_eps(:, :), sym_occ(:, :)           !! (nmo, nspin)
      real(dp), allocatable :: geom_std(:, :)  !! (3, natm), Bohr, as reported: input frame, or the SCF's standard frame
      type(timer_type) :: wall
      type(timer_type) :: grad_timer   !! trc_run_gradient + the copy of the result to the host (--grad)
      type(comm_t) :: wcomm
      integer :: nranks
      logical :: rank0
      logical :: grad
      real(dp), allocatable :: gradient(:, :)   !! (3, natm), Eh/Bohr, after --grad
      character(len=:), allocatable :: charges
         !! "" (none), or --charges's comma-separated schemes: hirshfeld, chelpg
      logical :: want_hirshfeld = .false.  !! --charges names hirshfeld
      logical :: want_chelpg = .false.     !! --charges names chelpg
      real(dp), allocatable :: hirshfeld_charges(:)  !! (natm), e, after --charges hirshfeld
      real(dp), allocatable :: chelpg_charges(:)     !! (natm), e, after --charges chelpg
      character(len=:), allocatable :: fukui  !! "" (none), "hirshfeld" or "chelpg", --fukui
      ! (natm) each, after --fukui: f+/f-/f0 and the three
      ! states' own charges (N, N+1, N-1) trc_fukui_scheme
      ! condensed them from.
      real(dp), allocatable :: fukui_f_plus(:), fukui_f_minus(:), fukui_f_zero(:)
      real(dp), allocatable :: fukui_q_n(:), fukui_q_np1(:), fukui_q_nm1(:)
      ! --hessian: the Hessian (trc_run_hessian/trc_hessian) and the
      ! vibrational analysis/thermochemistry built on it (trc_vib/
      ! trc_thermo).
      logical :: hessian = .false.
      character(len=:), allocatable :: hess_method   !! "fd" or "analytic"
      real(dp) :: hess_step = 0.005_dp, temperature_k = 298.15_dp, pressure_atm = 1.0_dp
      integer :: sym_number = 1
      character(len=:), allocatable :: masses_kind   !! "isotope" or "average"
      real(dp), allocatable :: hess(:, :)            !! (3*natm, 3*natm), Eh/Bohr^2
      real(dp), allocatable :: freq_cm1(:), redmass_amu(:), force_const(:)
      logical :: hess_ok = .false.
      ! --ir, --raman: the normal modes' infrared intensities and, with --raman, their Raman activities and
      ! depolarisation ratios (`alpha` is then set too)
      logical :: ir = .false., raman = .false.
      real(dp), allocatable :: ir_km_mol(:), raman_a4_amu(:), raman_depol(:)
      logical :: is_linear = .false.
      integer :: n_tr = 0
      type(trc_thermo_result_t) :: thermo
      ! --opt: geometry optimisation through app/trc_dlfind_bridge.F90's
      ! trc_dlfind_optimize (TERCO_ENABLE_DLFIND=ON) or its stub (OFF, the
      ! default -- always refused with a message). opt_coords_kind/
      ! opt_guess_kind are trc_dlfind_bridge's own TRC_OPT_COORDS_*/
      ! TRC_OPT_GUESS_* enums, resolved from --opt-coords/--opt-guess here
      ! so main.F90 need not import that module's constants under every
      ! build configuration.
      logical :: opt = .false.
      character(len=:), allocatable :: opt_coords_arg, opt_guess_arg
      integer :: opt_coords_kind = 0, opt_guess_kind = 0
      integer :: opt_maxiter = 100
      real(dp) :: opt_gtol = 4.5e-4_dp
      real(dp) :: opt_max_step = -1.0_dp   !! negative = DL-FIND's own default (trc_opt_options_t%max_step)
      logical :: opt_converged = .false.
      integer :: opt_steps = 0, opt_evals = 0, opt_hess_evals = 0
      integer :: opt_state_changes = 0, opt_gap_warnings = 0   !! --opt --tddft: the warnings logged for the followed state
      real(dp) :: opt_gmax = 0.0_dp, opt_grms = 0.0_dp
      integer :: opt_n_traj = 0
      real(dp), allocatable :: opt_traj_energy(:)
      real(dp), allocatable :: opt_final_xyz(:, :)   !! (3, natm), Bohr -- the optimised geometry
      ! Algorithm, target (minimum/saddle), the two saddle methods,
      ! `connect`, and the external-Hessian control -- every one of these
      ! is also one of
      ! trc_dlfind_bridge's own TRC_OPT_* enums (app/trc_dlfind_bridge.F90,
      ! src/cli/trc_dlfind_stub.F90), stored here as the plain integer both
      ! modules define identically, same reason opt_coords_kind/
      ! opt_guess_kind above need no import of that module.
      character(len=:), allocatable :: opt_algorithm_arg, opt_target_arg, opt_saddle_method_arg, &
                                       opt_init_hessian_arg, opt_hessian_update_arg, opt_linesearch_arg
      integer :: opt_algorithm_kind = 3   !! TRC_OPT_ALG_LBFGS
      integer :: opt_target_kind = 0      !! TRC_OPT_TARGET_MINIMUM
      integer :: opt_saddle_method_kind = 0   !! TRC_OPT_SADDLE_PRFO
      logical :: opt_connect = .false.
      logical :: opt_is_linear = .false.
      integer :: opt_hessian_source_kind = 0  !! TRC_OPT_HESS_TERCO
      integer :: opt_hessian_update_kind = -1, opt_max_updates = -1, opt_zero_modes = -1
      real(dp) :: opt_soft_modes = -1.0_dp, opt_scalestep = -1.0_dp
      integer :: opt_linesearch_kind = -1   !! TRC_OPT_LINE_AUTO
      integer :: opt_lbfgs_memory = -1
      real(dp) :: opt_etol = -1.0_dp
      integer :: opt_print_level = -1
      ! --opt-connect's own three structures (the TS and both downhill
      ! minima); populated only when opt_connect is true and the run did
      ! not fail.
      logical :: opt_have_ts = .false., opt_have_min_plus = .false., opt_have_min_minus = .false.
      real(dp) :: opt_ts_energy = 0.0_dp, opt_min_plus_energy = 0.0_dp, opt_min_minus_energy = 0.0_dp
      real(dp) :: opt_ts_gmax = 0.0_dp, opt_min_plus_gmax = 0.0_dp, opt_min_minus_gmax = 0.0_dp
      logical :: opt_ts_converged = .false., opt_min_plus_converged = .false., opt_min_minus_converged = .false.
      real(dp), allocatable :: opt_ts_xyz(:, :), opt_min_plus_xyz(:, :), opt_min_minus_xyz(:, :)

      ! --- NEB / climbing-image NEB -------------------------------------------
      logical :: opt_neb = .false.
      character(len=:), allocatable :: opt_neb_endpoint_path, opt_neb_endpoints_arg
      integer :: opt_neb_images = -1
      real(dp) :: opt_neb_spring = -1.0_dp
      logical :: opt_neb_climb = .false.
      integer :: opt_neb_endpoints_kind = 1   !! TRC_OPT_NEB_PERP, trc_dlfind_bridge's own default
      real(dp), allocatable :: opt_neb_product_xyz(:, :)   !! (3, natm) Bohr -- the endpoint file, validated
      character(len=:), allocatable :: opt_neb_via_path
      real(dp), allocatable :: opt_neb_via_xyz(:, :, :)   !! (3, natm, n_via) Bohr -- --opt-neb-via, validated
      logical :: opt_neb_have = .false.
      integer :: opt_neb_n_images = 0
      real(dp), allocatable :: opt_neb_image_energy(:)
      real(dp), allocatable :: opt_neb_image_xyz(:, :, :)   !! (3, natm, opt_neb_n_images), Bohr
      integer :: opt_neb_climb_image = 0
      integer, allocatable :: opt_neb_scf_iters(:)

      ! --- frozen atoms --------------------------------------------------------
      character(len=:), allocatable :: opt_frozen_arg
      integer, allocatable :: opt_frozen_atoms(:)   !! 1-based, parsed from opt_frozen_arg

      ! --- internal-coordinate constraints -------------------------------------
      character(len=:), allocatable :: opt_constrain_arg
         !! ';'-separated ("bond i j"/"angle i j k"/"torsion i j k l"/
         !! "cartesian i"/"bond-difference i j k") -- pic_cli's own options
         !! are single-valued (the last occurrence wins), so repeats are
         !! spelled this way rather than by repeating the flag.
      integer, allocatable :: opt_cons_kind(:), opt_cons_a(:), opt_cons_b(:), opt_cons_c(:), opt_cons_d(:)
         !! Parsed parallel arrays: trc_dlfind_bridge's own TRC_OPT_CONS_*
         !! values by construction (1=bond,2=angle,3=torsion,4=cartesian,
         !! 5=bond-difference -- this module never imports that module
         !! under TERCO_ENABLE_DLFIND=OFF, same reason opt_coords_kind
         !! above is a plain integer).

      ! --- global optimisation (stochastic/genetic) ---------------------------
      logical :: opt_is_global = .false.   !! --opt-algorithm stochastic or genetic
      integer :: opt_seed = huge(0)        !! --opt-seed; huge(0) sentinel, trc_dlfind_bridge's own
      integer :: opt_global_pop_size = -1, opt_global_maxcycle = -1, opt_global_init_pop_size = -1, &
                opt_global_nsave = -1, opt_global_distribution = -1, opt_global_reset = -1
      real(dp) :: opt_global_radius = -1.0_dp, opt_global_contraction = -1.0_dp, opt_global_tolerance_r = -1.0_dp, &
                 opt_global_tolerance_g = -1.0_dp, opt_global_mutation_rate = -1.0_dp, &
                 opt_global_death_rate = -1.0_dp, opt_global_scalefac = -1.0_dp
         !! trc_dlfind_bridge's own trc_opt_options_t%po_*/seed, one for
         !! one -- parsed and range-checked in run_parse_opt_global_options,
         !! below, then copied across verbatim in the --opt dispatch
         !! (same "plain fields here, enums/values match the bridge's
         !! own module exactly" reason opt_coords_kind above gives).
   end type run_t

   interface
      module subroutine run_banner(r)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_banner

      module subroutine run_summary(r)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_summary

      module subroutine run_symmetry_summary(r)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_symmetry_summary

      module subroutine run_gradient_summary(r)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_gradient_summary

      module subroutine run_charges_summary(r)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_charges_summary

      module subroutine run_fukui_summary(r)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_fukui_summary

      module subroutine run_hessian_summary(r)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_hessian_summary

      module subroutine run_build_masses(z, kind, mass, err)
         implicit none
         integer, intent(in) :: z(:)
         character(len=*), intent(in) :: kind
         real(dp), allocatable, intent(out) :: mass(:)
         type(mass_error_t), intent(inout) :: err
      end subroutine run_build_masses

      module function run_opt_capability_check(r) result(refusal)
         implicit none
         type(run_t), intent(in) :: r
         character(len=:), allocatable :: refusal
      end function run_opt_capability_check

      module function run_opt_geometry_is_linear(natm, z, xyz, err) result(linear)
         implicit none
         integer, intent(in) :: natm
         integer, intent(in) :: z(natm)
         real(dp), intent(in) :: xyz(3, natm)
         type(mass_error_t), intent(inout) :: err
         logical :: linear
      end function run_opt_geometry_is_linear

      module subroutine run_build_opt_residues(natm, z, xyz, residues, err)
         implicit none
         integer, intent(in) :: natm
         integer, intent(in) :: z(natm)
         real(dp), intent(in) :: xyz(3, natm)
         integer, intent(out) :: residues(natm)
         type(error_t), intent(inout) :: err
      end subroutine run_build_opt_residues

      module subroutine run_parse_opt_global_options(r)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_parse_opt_global_options

      module subroutine run_parse_charges(r)
         !! --charges's schemes into r%want_hirshfeld / r%want_chelpg (trc_run_opt.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_parse_charges

      module subroutine run_parse_frozen_list(spec, natm, frozen, err)
         implicit none
         character(len=*), intent(in) :: spec
         integer, intent(in) :: natm
         integer, allocatable, intent(out) :: frozen(:)
         type(error_t), intent(inout) :: err
      end subroutine run_parse_frozen_list

      module subroutine run_parse_constraints(spec, natm, cons_kind, cons_a, cons_b, cons_c, cons_d, err)
         implicit none
         character(len=*), intent(in) :: spec
         integer, intent(in) :: natm
         integer, allocatable, intent(out) :: cons_kind(:), cons_a(:), cons_b(:), cons_c(:), cons_d(:)
         type(error_t), intent(inout) :: err
      end subroutine run_parse_constraints

      module subroutine run_check_opt_constrain_residues(r, opt_residues)
         implicit none
         type(run_t), intent(in) :: r
         integer, intent(in) :: opt_residues(:)
      end subroutine run_check_opt_constrain_residues

      module subroutine run_check_neb_endpoint(natm, z, z2, natm2, err, what)
         implicit none
         integer, intent(in) :: natm, natm2
         integer, intent(in) :: z(natm), z2(natm2)
         type(error_t), intent(inout) :: err
         character(len=*), intent(in), optional :: what
      end subroutine run_check_neb_endpoint

      module subroutine run_read_xyz_frames(path, natm, z, nframes, xyz, err)
         implicit none
         character(len=*), intent(in) :: path
         integer, intent(in) :: natm
         integer, intent(in) :: z(natm)
         integer, intent(out) :: nframes
         real(dp), allocatable, intent(out) :: xyz(:, :, :)   !! (3, natm, nframes), Bohr
         type(error_t), intent(inout) :: err
      end subroutine run_read_xyz_frames

      module subroutine run_write_neb_path_xyz(r, path)
         implicit none
         type(run_t), intent(in) :: r
         character(len=*), intent(in) :: path
      end subroutine run_write_neb_path_xyz

      module subroutine run_opt_summary(r)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_opt_summary

      pure module function opt_coords_name(kind) result(name)
         implicit none
         integer, intent(in) :: kind
         character(len=:), allocatable :: name
      end function opt_coords_name

      pure module function opt_target_name(kind) result(name)
         implicit none
         integer, intent(in) :: kind
         character(len=:), allocatable :: name
      end function opt_target_name

      pure module function opt_saddle_method_name(kind) result(name)
         implicit none
         integer, intent(in) :: kind
         character(len=:), allocatable :: name
      end function opt_saddle_method_name

      pure module function opt_algorithm_name(kind) result(name)
         implicit none
         integer, intent(in) :: kind
         character(len=:), allocatable :: name
      end function opt_algorithm_name

      module subroutine run_write_opt_xyz(r, path, xyz_bohr)
         implicit none
         type(run_t), intent(in) :: r
         character(len=*), intent(in) :: path
         real(dp), intent(in) :: xyz_bohr(3, r%natm)
      end subroutine run_write_opt_xyz

      module subroutine run_write_labelled_xyz(r, path, xyz_bohr, e, label)
         implicit none
         type(run_t), intent(in) :: r
         character(len=*), intent(in) :: path
         real(dp), intent(in) :: xyz_bohr(3, r%natm)
         real(dp), intent(in) :: e
         character(len=*), intent(in) :: label
      end subroutine run_write_labelled_xyz

      module subroutine run_write_traj_xyz(r, path, traj_xyz_bohr, traj_energy)
         implicit none
         type(run_t), intent(in) :: r
         character(len=*), intent(in) :: path
         real(dp), intent(in) :: traj_xyz_bohr(3, r%natm, r%opt_n_traj)
         real(dp), intent(in) :: traj_energy(r%opt_n_traj)
      end subroutine run_write_traj_xyz

      module subroutine run_write_json(r, path)
         implicit none
         type(run_t), intent(in) :: r
         character(len=*), intent(in) :: path
      end subroutine run_write_json

      module subroutine run_write_error_json(r, message, code)
         !! `--json`'s file for a run that failed or refused its input: status "error" with the message and
         !! `r%stage`. Never stops (it runs inside `run_die`) and says nothing if the file cannot be written.
         implicit none
         type(run_t), intent(in) :: r
         character(len=*), intent(in) :: message, code
      end subroutine run_write_error_json

      module subroutine run_cc_parse(r, nfrozen)
         !! --riccsd/--riccsd-t and the --cc-* options into r%cc*, refusing what the method does not cover (trc_run_cc.F90)
         implicit none
         type(run_t), intent(inout) :: r
         integer, intent(in) :: nfrozen   !! --frozen
      end subroutine run_cc_parse

      module subroutine run_cc_configure(r, nfrozen, aux_block)
         !! trc_set_rccsd and the solver settings (trc_run_cc.F90)
         implicit none
         type(run_t), intent(in) :: r
         integer, intent(in) :: nfrozen, aux_block
      end subroutine run_cc_configure

      module subroutine run_cc_execute(r)
         !! trc_run_rccsd and the energies it leaves, into r%cc_* (trc_run_cc.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_cc_execute

      module subroutine run_coupling_parse(r)
         !! --spin-spin-coupling, refusing before the SCF what the options alone rule out (trc_run_coupling.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_coupling_parse

      module subroutine run_coupling_check(r)
         !! what the library refuses once the basis is loaded, still before the SCF
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_coupling_check

      module subroutine run_coupling_execute(r)
         !! trc_run_spin_coupling and its matrices, into r%j_hz and r%k_reduced, and their report
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_coupling_execute

      module subroutine run_tddft_parse(r)
         !! --tddft and the --tddft-* options into r%tddft*, refusing what the method does not cover (trc_run_excited.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_tddft_parse

      module subroutine run_tddft_configure(r)
         !! trc_set_tddft and the solver settings (trc_run_excited.F90)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_tddft_configure

      module subroutine run_tddft_execute(r)
         !! trc_run_tddft and the roots it leaves, into r%tddft_* (trc_run_excited.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_tddft_execute

      module subroutine run_tddft_summary(r)
         !! The table of excitation energies, oscillator strengths and ||Y||^2 (trc_run_excited.F90)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_tddft_summary

      module subroutine run_nmr_parse(r)
         !! --nmr, refused at input for what the options alone already rule out (trc_run_shielding.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_nmr_parse

      module subroutine run_nmr_execute(r)
         !! trc_run_nmr and the tensors it leaves, into r%nmr_* (trc_run_shielding.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_nmr_execute

      module subroutine run_nmr_summary(r)
         !! The table of isotropic shieldings and anisotropies (trc_run_shielding.F90)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_nmr_summary

      module subroutine run_makefp_parse(r)
         !! --make-efp and the --make-efp-* options into r%makefp*, refusing what the method does not cover
         !! (trc_run_fragment.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_makefp_parse

      module subroutine run_makefp_configure(r)
         !! trc_set_makefp (trc_run_fragment.F90)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_makefp_configure

      module subroutine run_makefp_execute(r)
         !! trc_run_makefp and every array it leaves, into r%fp (trc_run_fragment.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_makefp_execute

      module subroutine run_makefp_file(r)
         !! The name of the potential file into r%makefp_file, refusing before any work to replace another program's
         !! (trc_run_efp_file.F90)
         implicit none
         type(run_t), intent(inout) :: r
      end subroutine run_makefp_file

      module subroutine run_makefp_write(r)
         !! The potential as a GAMESS MAKEFP file, r%makefp_file (trc_run_efp_file.F90)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_makefp_write

      module subroutine run_makefp_summary(r)
         !! The potential's expansion points and localised orbitals as two tables (trc_run_fragment.F90)
         implicit none
         type(run_t), intent(in) :: r
      end subroutine run_makefp_summary

      module subroutine run_makefp_json(json, root, r)
         !! Every number of the potential into the "makefp" object of --json (trc_run_fragment.F90): flat arrays, first
         !! index fastest, as the C interface returns them
         use json_module, only: json_core, json_value
         implicit none
         type(json_core), intent(inout) :: json
         type(json_value), pointer, intent(in) :: root
         type(run_t), intent(in) :: r
      end subroutine run_makefp_json

      module subroutine run_efp(r, xyz)
         !! --efp: the interaction energy of the geometry's fragments, with --grad its gradient, the report and the
         !! --json file, without an SCF (trc_run_efp_energy.F90). The process ends there.
         implicit none
         type(run_t), intent(inout) :: r
         real(dp), intent(in) :: xyz(:, :)
            !! (3, atoms), Bohr
      end subroutine run_efp

      module subroutine run_write_efp_json(r, energy, gradient, potentials, type_of)
         !! The whole --json file of an --efp run (trc_run_json.F90)
         implicit none
         type(run_t), intent(in) :: r
         type(trc_efp_energy_t), intent(in) :: energy
         type(trc_efp_gradient_t), intent(in) :: gradient
            !! Empty without --grad
         character(len=*), intent(in) :: potentials(:)
         integer, intent(in) :: type_of(:)
      end subroutine run_write_efp_json

      module subroutine run_write_efp_quantum_json(r, energy, potentials, type_of)
         !! The whole --json file of an --efp-quantum run (trc_run_json.F90)
         implicit none
         type(run_t), intent(in) :: r
         type(trc_efp_quantum_energy_t), intent(in) :: energy
         character(len=*), intent(in) :: potentials(:)
         integer, intent(in) :: type_of(:)
      end subroutine run_write_efp_quantum_json

      module function method(r) result(m)
         implicit none
         type(run_t), intent(in) :: r
         character(len=:), allocatable :: m
      end function method
   end interface

contains

   subroutine run_die(r, msg, code)
      !! Every caller of `die` in this file reaches it the same way on
      !! every rank -- the same argv, the same files, the same collective
      !! library status -- so printing on rank 0 alone says it once, not
      !! `nranks` times, and every other rank is about to call `quit` with
      !! the same `code` regardless.
      type(run_t), intent(in) :: r
      character(len=*), intent(in) :: msg
      character(len=*), intent(in), optional :: code
         !! A short snake_case identifier of the failure class, for `--json`'s error object. Without one a failure
         !! before the SCF is "invalid_input" and any other is "run_failed".
      if (r%rank0) call global_logger%error("terco: "//msg)
      ! A run that was asked for a JSON summary still writes one, so a script reads the failure from it.
      if (r%rank0 .and. allocated(r%json)) then
         if (len(r%json) > 0) then
            if (present(code)) then
               call run_write_error_json(r, msg, code)
            else if (r%stage == "input") then
               call run_write_error_json(r, msg, RUN_CODE_INVALID_INPUT)
            else
               call run_write_error_json(r, msg, RUN_CODE_RUN_FAILED)
            end if
         end if
      end if
      call run_quit(r, 1)
   end subroutine run_die

   subroutine run_quit(r, code)
       !! End the process with exit status `code`, printing nothing more. `stop code, quiet=.true.` is
       !! the standard form, but nvfortran rejects it and a plain `stop code` prints the code.
       !!
       !! With more than one rank and a nonzero code, use `abort_comm`, not a clean finalize: a caller
       !! cannot guarantee that every other rank reached the same conclusion, and MPI_Abort ends the
       !! whole job anyway. A single rank keeps the old path exactly.
       !!
       !! Only rank 0 calls `abort_comm`, after flushing. Each caller prints its reason on rank 0 alone.
       !! The other ranks wait for rank 0's abort, and abort themselves after `ABORT_WAIT_S` seconds,
       !! so a path that some ranks reach without rank 0 still ends.
      type(run_t), intent(in) :: r
      integer, intent(in) :: code
      integer, parameter :: ABORT_WAIT_S = 60
      integer :: waited
      interface
         subroutine c_exit(status) bind(c, name="exit")
            import :: c_int
            implicit none
            integer(c_int), value :: status
         end subroutine c_exit
         function c_sleep(seconds) result(left) bind(c, name="sleep")
            import :: c_int
            implicit none
            integer(c_int), value :: seconds
            integer(c_int) :: left
         end function c_sleep
      end interface
      flush (output_unit)
      flush (error_unit)
      if (code /= 0 .and. r%nranks > 1) then
         if (.not. r%rank0) then
            do waited = 1, ABORT_WAIT_S
               if (c_sleep(1_c_int) /= 0_c_int) exit
            end do
         end if
         call abort_comm(r%wcomm, code)
      end if
      call pic_mpi_finalize()
      call c_exit(int(code, c_int))
   end subroutine run_quit

   subroutine run_scf_record(r)
      !! The final SCF's orbital energies and occupations, the grid's electron count, its iteration table and
      !! the events the run decided, for --json: everything is what the library already holds, nothing is
      !! recomputed. Leaves `has_scf_record` false when there is no SCF result to read. A run whose occupations
      !! the library does not report (fractional ones) keeps the energies and leaves `mo_occ` unallocated.
      type(run_t), intent(inout) :: r
      integer(c_int) :: nmo, nao, nrows, st
      real(c_double), allocatable :: eps(:, :), occ(:, :), e(:), de(:), rms(:), comm(:)
      integer(c_int), allocatable :: mode(:), flags(:)
      real(c_double) :: nel
      integer(c_int) :: events(TRC_SCF_NEVENTS), diag(TRC_NDIAGNOSTICS)
      r%has_scf_record = .false.
      if (trc_nmo(r%h, nmo) /= TRC_OK) return
      if (trc_nao(r%h, nao) /= TRC_OK) return
      allocate (eps(nao, r%nspin), occ(nmo, r%nspin))
      if (trc_mo_energies(r%h, eps) /= TRC_OK) return
      r%has_scf_record = .true.
      r%mo_eps = real(eps(1:nmo, :), dp)
      st = trc_mo_occupations(r%h, occ)
      if (st == TRC_OK) r%mo_occ = real(occ, dp)
      if (trc_nelec_grid(r%h, nel) == TRC_OK) r%nelec_grid = real(nel, dp)
      if (trc_scf_events(r%h, events) == TRC_OK) r%scf_events = int(events)
      if (trc_diagnostics(r%h, diag) == TRC_OK) r%diag = int(diag)
      if (trc_scf_history_size(r%h, nrows) /= TRC_OK) return
      r%nhist = int(nrows)
      if (nrows < 1) return
      allocate (e(nrows), de(nrows), rms(nrows), comm(nrows), mode(nrows), flags(nrows))
      if (trc_scf_history(r%h, nrows, e, de, rms, comm, mode, flags) /= TRC_OK) then
         r%nhist = 0
         return
      end if
      r%hist_energy = real(e, dp)
      r%hist_delta_e = real(de, dp)
      r%hist_rms_d = real(rms, dp)
      r%hist_commutator = real(comm, dp)
      r%hist_mode = int(mode)
      r%hist_flags = int(flags)
   end subroutine run_scf_record

   function run_scan_json_arg(missing) result(path)
      !! The value of `--json` on the raw command line (`--json file` or `--json=file`), or "". Used before the
      !! arguments are parsed, so that a refused input still gets its JSON file.
      logical, intent(out), optional :: missing
         !! `--json` was the last argument, the next one starts with `--` (another option, not a file name:
         !! pic_cli would take it as the value and write the file `--guess`) or is empty, or `--json=` has no
         !! value. The path is "" then.
      character(len=:), allocatable :: path
      character(len=:), allocatable :: arg
      integer :: i, n, arglen
      path = ""
      if (present(missing)) missing = .false.
      n = command_argument_count()
      do i = 1, n
         call get_command_argument(i, length=arglen)
         allocate (character(len=arglen) :: arg)
         call get_command_argument(i, arg)
         if (arg == "--json" .and. i < n) then
            deallocate (arg)
            call get_command_argument(i + 1, length=arglen)
            allocate (character(len=arglen) :: arg)
            call get_command_argument(i + 1, arg)
            if (len(arg) == 0) then
               if (present(missing)) missing = .true.
               deallocate (arg)
               cycle
            end if
            if (len(arg) >= 2) then
               if (arg(1:2) == "--") then
                  if (present(missing)) missing = .true.
                  deallocate (arg)
                  cycle
               end if
            end if
            path = arg
         else if (arg == "--json" .or. arg == "--json=") then
            if (present(missing)) missing = .true.
         else if (len(arg) > 7) then
            if (arg(1:7) == "--json=") path = arg(8:)
         end if
         deallocate (arg)
      end do
   end function run_scan_json_arg

   subroutine run_properties(r)
      !! The dipole moment of the final SCF and, for an unrestricted run, <S^2> and the multiplicity it implies, from
      !! the library's getters. A refusal (a shell above d has no dipole integrals, fractional occupations have no
      !! <S^2>) leaves the property unset and is noted in the log: it must not stop a run that asked for neither.
      type(run_t), intent(inout) :: r
      real(c_double) :: mu(3)
      real(c_double) :: s2, mult
      integer(c_int) :: st
      r%has_dipole = .false.
      r%has_spin_square = .false.
      st = trc_dipole_moment(r%h, mu)
      if (st == TRC_OK) then
         r%dipole = real(mu, dp)
         r%has_dipole = .true.
      else if (r%rank0) then
         call global_logger%info("dipole moment not reported: "//run_library_message(r))
      end if
      if (r%nspin /= 2) return
      st = trc_spin_square(r%h, s2, mult)
      if (st == TRC_OK) then
         r%spin_square = real(s2, dp)
         r%spin_multiplicity = real(mult, dp)
         r%has_spin_square = .true.
      else if (r%rank0) then
         call global_logger%info("<S^2> not reported: "//run_library_message(r))
      end if
   end subroutine run_properties

   function run_library_message(r) result(text)
      !! The library's last message for this run's handle, for a log line.
      type(run_t), intent(in) :: r
      character(len=:), allocatable :: text
      integer, parameter :: MSG_LEN = 512
      character(kind=c_char) :: buffer(MSG_LEN)
      integer(c_int) :: st
      st = trc_message(r%h, buffer, int(size(buffer), c_int))
      text = app_f_string(buffer)
   end function run_library_message

   subroutine run_frontier(r, nspin)
      !! The HOMO and LUMO energies of the SCF this context just ran, per
      !! spin, from trc_mo_energies and trc_mo_occupations. Left unset when
      !! the library has no orbitals to give (no converged SCF) or no
      !! integer occupations (fractional ones are refused there).
      type(run_t), intent(inout) :: r
      integer(c_int), intent(in) :: nspin
      integer(c_int) :: nmo, nao
      real(c_double), allocatable :: eps(:, :), occ(:, :)
      integer :: s, n
      r%nspin = int(nspin)
      r%has_homo = .false.
      r%has_lumo = .false.
      if (trc_nmo(r%h, nmo) /= TRC_OK) return
      if (trc_nao(r%h, nao) /= TRC_OK) return
      allocate (eps(nao, nspin), occ(nmo, nspin))
      if (trc_mo_energies(r%h, eps) /= TRC_OK) return
      if (trc_mo_occupations(r%h, occ) /= TRC_OK) return
      do s = 1, int(nspin)
         ! The highest occupied and lowest empty orbital, which is eps(n) and
         ! eps(n + 1) for the aufbau occupation but not for fixed irrep occupations.
         n = count(occ(:, s) > 0.0_c_double)
         if (n >= 1) then
            r%homo(s) = real(maxval(eps(1:nmo, s), mask=occ(:, s) > 0.0_c_double), dp)
            r%has_homo(s) = .true.
         end if
         if (n < nmo) then
            r%lumo(s) = real(minval(eps(1:nmo, s), mask=occ(:, s) <= 0.0_c_double), dp)
            r%has_lumo(s) = .true.
         end if
      end do
   end subroutine run_frontier

   function run_isotope_label(r, ia) result(label)
      !! The isotope --spin-spin-coupling assumed for an atom, as "13C"; empty for an element without one.
      type(run_t), intent(in) :: r
      integer, intent(in) :: ia
      character(len=:), allocatable :: label
      label = ""
      if (r%isotope(ia) > 0) label = to_string(r%isotope(ia))//trim(app_element_symbol(r%z(ia)))
   end function run_isotope_label

   function run_symmetry_unsupported(r) result(why)
      !! What this run asks for that a symmetric SCF does not support yet (the
      !! option's name), or an empty string. An explicit --symmetry refuses it
      !! (`run_symmetry_refusal`); an on/auto request runs this in C1.
      type(run_t), intent(in) :: r
      character(len=:), allocatable :: why
      why = ""
      if (.not. r%sym_wanted) return
      if (r%opt) then
         why = "--opt"
      else if (r%hessian) then
         why = "--hessian (frequencies and thermochemistry)"
      else if (r%rimp2) then
         why = "--rimp2 (or a double-hybrid --func)"
      else if (r%cc) then
         why = "--riccsd / --riccsd-t"
      else if (r%tddft) then
         why = "--tddft"
      else if (r%coupling) then
         why = "--spin-spin-coupling"
      else if (r%nmr) then
         why = "--nmr"
      else if (r%makefp) then
         why = "--make-efp"
      else if (r%df) then
         why = "--df"
      else if (len(r%pcm) > 0) then
         why = "--pcm"
      else if (r%soscf) then
         why = "--soscf"
      else if (r%mom) then
         why = "--mom"
      else if (r%gdm) then
         why = "--gdm"
      else if (len(r%fukui) > 0) then
         why = "--fukui"
      else if (len(r%restart) > 0) then
         why = "--restart"
      else if (r%nranks > 1) then
         why = "more than one rank (the orbital irrep labels are not broadcast)"
      end if
   end function run_symmetry_unsupported

   function run_symmetry_refusal(r) result(why)
      !! The refusal of an explicit --symmetry on a path the symmetric SCF does
      !! not support yet, or an empty string (also for an on/auto request,
      !! which runs those in C1).
      type(run_t), intent(in) :: r
      character(len=:), allocatable :: why
      why = ""
      if (r%sym_lenient) return
      why = run_symmetry_unsupported(r)
      if (len(why) > 0) why = "--symmetry is not supported with "//why//" yet; use --symmetry off"
   end function run_symmetry_refusal

   subroutine run_symmetry_collect(r)
      !! What the library reports about a symmetry request after the SCF: the
      !! group detected and used, the residual, the frame, and for a group of
      !! more than one operation the irreps, their dimensions, and the label,
      !! energy and occupation of every orbital. `r%nspin` and `r%nao` must be
      !! set. Leaves `sym_ran` false when no symmetry request ran.
      type(run_t), intent(inout) :: r
      integer, parameter :: LEN_NAME = 16
      character(kind=c_char) :: buffer(LEN_NAME)
      integer(c_int) :: nirrep, nmo, nao, frame
      integer(c_int), allocatable :: dims(:), labels(:, :)
      integer, parameter :: NROT = 9
      real(c_double) :: rot(NROT)
      real(c_double) :: shift(3)
      real(c_double) :: res
      real(c_double), allocatable :: eps(:, :), occ(:, :), xyz(:)
      integer :: i, j

      r%sym_ran = .false.
      r%sym_active = .false.
      if (trc_symmetry_group(r%h, buffer, int(LEN_NAME, c_int)) /= TRC_OK) return
      r%sym_ran = .true.
      r%sym_used = app_f_string(buffer)
      ! An on/auto request that found no symmetry to use has nothing to report.
      if (r%sym_lenient .and. r%sym_used == "C1") then
         r%sym_ran = .false.
         return
      end if
      r%sym_input_frame = .false.
      if (trc_symmetry_report_frame(r%h, frame) == TRC_OK) r%sym_input_frame = frame == 1
      if (trc_symmetry_detected(r%h, buffer, int(LEN_NAME, c_int)) == TRC_OK) r%sym_detected = app_f_string(buffer)
      if (trc_symmetry_residual(r%h, res) == TRC_OK) r%sym_residual = real(res, dp)
      if (trc_symmetry_frame(r%h, rot, shift) == TRC_OK) then
         do i = 1, 3
            r%sym_shift(i) = real(shift(i), dp)
            do j = 1, 3
               r%sym_rot(i, j) = real(rot(3*(i - 1) + j), dp)
            end do
         end do
      end if
      allocate (xyz(3*r%natm))
      if (trc_geometry(r%h, xyz) == TRC_OK) r%geom_std = reshape(real(xyz, dp), [3, r%natm])
      if (trc_symmetry_nirrep(r%h, nirrep) /= TRC_OK) return
      r%sym_active = .true.
      r%sym_nirrep = int(nirrep)
      allocate (r%sym_irrep_names(nirrep), dims(nirrep))
      do i = 1, int(nirrep)
         if (trc_symmetry_irrep_name(r%h, int(i, c_int), buffer, int(LEN_NAME, c_int)) == TRC_OK) then
            r%sym_irrep_names(i) = app_f_string(buffer)
         end if
      end do
      if (trc_symmetry_irrep_dim(r%h, dims) == TRC_OK) r%sym_irrep_dim = int(dims)
      if (trc_nmo(r%h, nmo) /= TRC_OK) return
      if (trc_nao(r%h, nao) /= TRC_OK) return
      allocate (labels(nao, r%nspin), eps(nao, r%nspin), occ(nmo, r%nspin))
      if (trc_mo_irreps(r%h, labels) /= TRC_OK) return
      if (trc_mo_energies(r%h, eps) /= TRC_OK) return
      if (trc_mo_occupations(r%h, occ) /= TRC_OK) return
      r%sym_mo_irrep = int(labels(1:nmo, :))
      r%sym_eps = real(eps(1:nmo, :), dp)
      r%sym_occ = real(occ, dp)
   end subroutine run_symmetry_collect

   subroutine run_check(r, what)
      type(run_t), intent(in) :: r
      character(len=*), intent(in) :: what
      if (r%err%has_error()) call run_die(r, what//": "//r%err%get_message())
   end subroutine run_check

   subroutine run_api(r, status)
      !! Stop on a failed library call, with the library's own explanation.
      type(run_t), intent(in) :: r
      integer(c_int), intent(in) :: status
      integer, parameter :: MSG_LEN = 1024
      character(kind=c_char) :: buffer(MSG_LEN)
      integer(c_int) :: s
      if (status == TRC_OK) return
      s = trc_message(r%h, buffer, int(size(buffer), c_int))
      select case (status)
      case (TRC_ERR_BADARG)
         call run_die(r, app_f_string(buffer), RUN_CODE_BAD_ARGUMENT)
      case (TRC_ERR_UNSUPPORTED)
         call run_die(r, app_f_string(buffer), RUN_CODE_UNSUPPORTED)
      case (TRC_ERR_STATE)
         call run_die(r, app_f_string(buffer), RUN_CODE_INVALID_STATE)
      case (TRC_ERR_NOCONV)
         call run_die(r, app_f_string(buffer), RUN_CODE_SCF_NOT_CONVERGED)
      case default
         call run_die(r, app_f_string(buffer), RUN_CODE_LIBRARY_ERROR)
      end select
   end subroutine run_api

   subroutine run_note_noconv(r)
      !! The own account of the SCF of why it did not converge, on rank 0: the
      !! message of the library carries what the energies and orbital energies of a
      !! non-converged run are not (for example that the virtuals include a
      !! level shift), which the bare "NOT converged" of the summary does not.
      type(run_t), intent(in) :: r
      integer, parameter :: MSG_LEN = 1024
      character(kind=c_char) :: buffer(MSG_LEN)
      integer(c_int) :: s
      if (.not. r%rank0) return
      s = trc_message(r%h, buffer, int(size(buffer), c_int))
      if (s == TRC_OK .and. len_trim(app_f_string(buffer)) > 0) call global_logger%warning(trim(app_f_string(buffer)))
   end subroutine run_note_noconv

   integer function run_int_option(r, name, file, default) result(v)
      !! An integer option, else the first integer in `file` in the working
      !! directory (xtb's .CHRG/.UHF convention), else `default`.
      type(run_t), intent(inout) :: r
      character(len=*), intent(in) :: name, file
      integer, intent(in) :: default
      integer :: u, ios
      logical :: there
      v = default
      if (r%cli%is_set(name)) then
         call r%cli%get(name, v, r%err)
         call run_check(r, "--"//name)
         return
      end if
      inquire (file=file, exist=there)
      if (.not. there) return
      open (newunit=u, file=file, status="old", action="read", iostat=ios)
      if (ios /= 0) return
      read (u, *, iostat=ios) v
      close (u)
      if (ios /= 0) call run_die(r, file//" does not start with an integer")
   end function run_int_option

   function run_to_lower_alloc(s) result(lower_s)
      !! ASCII lowercaser for every CLI normalisation site in `trc_main` (`--func`, `--guess`, `--masses`,
      !! `--pcm`, the `--opt-*` string options, and the geometry file extension check). It replaces pic's
      !! `to_lower`, which nvfortran 26.5 and 26.9 miscompile at these call sites with `-fast -O3`: the
      !! result has the right length but blank content, so `--func pbe` silently falls back to plain SCF.
      !! A non-elemental function with an allocatable result is not affected (see
      !! `.claude/context/gpu-pitfalls.md`). This lives here because `trc_main` has no internal procedures.
      character(len=*), intent(in) :: s
      character(len=:), allocatable :: lower_s
      integer :: i, c
      allocate (character(len=len(s)) :: lower_s)
      do i = 1, len(s)
         c = iachar(s(i:i))
         if (c >= iachar("A") .and. c <= iachar("Z")) then
            lower_s(i:i) = achar(c + 32)
         else
            lower_s(i:i) = s(i:i)
         end if
      end do
   end function run_to_lower_alloc

end module trc_run
