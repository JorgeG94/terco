program trc_main
   !! The `terco` command: an SCF on an xyz file, from the shell.
   !!
   !! `terco molecule.xyz [options]`, in the spirit of xtb's command line.
   !!
   !! Everything below the argument handling is the library's context API
   !! (trc_capi): the guesses, the SCF, RI-MP2 and the energies are exactly
   !! what a C or Python host gets. `terco --help` lists the options.
   !!
   !! This program itself has NO internal (`contains`) procedures -- see
   !! trc_run's header comment for why that is load-bearing, not a style
   !! choice, the moment more than one rank is involved.
   use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double, c_null_ptr
   use pic_types, only: dp
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init
   use pic_knowledge, only: get_knowledge
   use pic_profiler, only: profiler_init
   use pic_logger, only: global_logger
   use trc_capi, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_ecp_json, &
                       trc_set_aux_json, trc_set_method, trc_set_nlc_grid, trc_set_convergence, trc_set_scf_accel, &
                       trc_set_soscf, trc_set_scf_stabilise, trc_set_gdm, &
                       trc_set_level_shift, trc_set_lindep, trc_set_screening, &
                       trc_set_incremental, trc_set_df, trc_set_jkfit_json, &
                       trc_set_guess, trc_set_verbose, trc_set_rimp2, trc_set_force_cartesian, trc_set_comm, &
                       trc_run_scf, trc_run_rimp2, trc_nao, trc_is_spherical, trc_nspin, trc_energy, &
                       trc_energy_parts, trc_converged, trc_iterations, trc_rimp2_energy, &
                       trc_set_pcm, trc_pcm_energy, trc_save_scf, trc_load_scf, &
                       trc_run_gradient, trc_gradient, trc_set_gradient_grid_response, trc_run_polarizability, trc_polarizability, &
                       trc_check_field_derivatives, trc_run_field_derivatives, trc_dipole_derivatives, &
                       trc_polarizability_derivatives, &
                       trc_check_nmr, &
                       trc_set_geometry, trc_set_hessian_step, trc_set_hessian_method, trc_run_hessian, &
                       trc_hessian, trc_hirshfeld_charges, trc_chelpg_charges, trc_fukui_scheme, &
                       trc_set_symmetry, trc_set_irrep_nelec, trc_set_symmetry_skeleton, trc_check_tddft, trc_check_makefp, &
                       trc_check_rccsd_gradient, &
                       TRC_OK, TRC_ERR_NOCONV, TRC_GUESS_CORE, TRC_GUESS_GWH, TRC_GUESS_SAD, &
                       TRC_GUESS_SADQ, TRC_GUESS_SAP, TRC_GUESS_MINAO, TRC_HESSIAN_FD, TRC_HESSIAN_ANALYTIC
   use trc_api, only: trc_bind_device, trc_bind_device_env
   use trc_xc_functional, only: XC_AVAILABLE_FUNCTIONALS, trc_xc_functional_t, xc_functional_by_name, &
                                xc_is_double_hybrid
   use trc_vib, only: trc_vibrational_analysis
   use trc_vib_intensities, only: trc_vib_ir_intensities, trc_vib_raman_activities
   use trc_thermo, only: trc_thermochemistry
   use trc_constants, only: ATM_TO_PA
   use trc_error, only: hess_err_t => error_t
   use trc_ecp_types, only: trc_ecp_t
   use trc_ecp_json, only: trc_ecp_from_json
   use pic_logger, only: global_logger, verbose_level
   use trc_app, only: app_read_xyz, app_resolve_basis, app_c_string, app_set_env, app_help_for_topic, app_set_log_level
   use pic_strings, only: to_string
   use pic_string_type, only: string_type, assignment(=)
   use trc_run_input, only: run_input_is_toml, run_input_args, run_input_shortcuts
   use trc_sym_run, only: trc_sym_request_t, sym_run_parse_request, SYM_OFF, SYM_EXPLICIT
   use trc_error, only: sym_err_t => error_t
   use trc_run_codes, only: RUN_CODE_INVALID_INPUT_FILE, RUN_CODE_INVALID_OPTION, RUN_CODE_NO_GEOMETRY, &
                       RUN_CODE_IMPOSSIBLE_ELECTRONS, RUN_CODE_UNKNOWN_GUESS, RUN_CODE_OPTIMIZATION_FAILED, RUN_CODE_UNSUPPORTED
   use trc_run, only: run_t, VERSION, BUILD_DEVICE, BUILD_GPU_ARCH, BUILD_LMAX, BUILD_DF_LMAX, BUILD_DF_LMAX_AUX, &
                   BUILD_CART_ORDER, BUILD_MPI, BUILD_MULTICORE, BUILD_COMMIT, BUILD_COMPILER, &
                   BUILD_COMPILER_VERSION, run_die, run_quit, run_check, run_api, run_int_option, run_banner, &
                       run_note_noconv, run_summary, run_write_json, run_scf_record, run_properties, run_scan_json_arg, &
                       run_gradient_summary, run_hessian_summary, run_library_message, run_build_masses, run_charges_summary, &
                       run_fukui_summary, &
                       run_opt_capability_check, run_build_opt_residues, run_opt_summary, run_write_opt_xyz, run_write_traj_xyz, &
                       run_opt_geometry_is_linear, run_write_labelled_xyz, run_parse_opt_global_options, &
                       run_parse_frozen_list, run_parse_constraints, run_check_opt_constrain_residues, &
                       run_check_neb_endpoint, run_write_neb_path_xyz, &
                       run_read_xyz_frames, run_to_lower_alloc, run_frontier, run_parse_charges, &
                       run_cc_parse, run_cc_configure, run_cc_execute, &
                       run_coupling_parse, run_coupling_check, run_coupling_execute, &
                       run_tddft_parse, run_tddft_configure, run_tddft_execute, run_tddft_summary, &
                       run_nmr_parse, run_nmr_execute, run_nmr_summary, &
                       run_makefp_parse, run_makefp_configure, run_makefp_execute, run_makefp_summary, &
                       run_makefp_write, run_efp, &
                       run_symmetry_collect, run_symmetry_refusal, run_symmetry_unsupported, run_symmetry_summary
   use trc_dlfind_bridge, only: trc_dlfind_available, trc_opt_options_t, trc_opt_result_t, trc_dlfind_optimize, &
                                TRC_OPT_COORDS_CARTESIAN, TRC_OPT_COORDS_HDLC, TRC_OPT_COORDS_HDLC_TC, &
                                TRC_OPT_COORDS_DLC, TRC_OPT_COORDS_DLC_TC, &
                                TRC_OPT_GUESS_DENSITY, TRC_OPT_GUESS_PROJECTED, &
                                TRC_OPT_ALG_SD, TRC_OPT_ALG_CG_AUTO, TRC_OPT_ALG_CG, TRC_OPT_ALG_LBFGS, &
                                TRC_OPT_ALG_NR, TRC_OPT_ALG_DAMPED, &
                                TRC_OPT_TARGET_MINIMUM, TRC_OPT_TARGET_SADDLE, &
                                TRC_OPT_SADDLE_PRFO, TRC_OPT_SADDLE_DIMER, &
                                TRC_OPT_HESS_TERCO, TRC_OPT_HESS_DLFIND, &
                                TRC_OPT_HUPD_NONE, TRC_OPT_HUPD_POWELL, TRC_OPT_HUPD_BOFILL, TRC_OPT_HUPD_BFGS, &
                                TRC_OPT_LINE_AUTO, TRC_OPT_LINE_SCALING, TRC_OPT_LINE_ENERGY_TRUST, &
                                TRC_OPT_LINE_GRADIENT_TRUST, &
                                TRC_OPT_ALG_STOCHASTIC, TRC_OPT_ALG_GENETIC, &
                                TRC_OPT_NEB_FREE, TRC_OPT_NEB_PERP, TRC_OPT_NEB_FROZEN, &
                                TRC_OPT_CONS_BOND, TRC_OPT_CONS_ANGLE, TRC_OPT_CONS_TORSION, &
                                TRC_OPT_CONS_CARTESIAN, TRC_OPT_CONS_BOND_DIFF, trc_opt_constraint_t
   implicit none

   type(run_t) :: r
   character(len=:), allocatable :: sval
   logical :: json_missing
   type(string_type), allocatable :: cli_args(:), cli_grown(:)
   character(len=:), allocatable :: input_message
   integer :: iarg, first_arg, arglen, ncmd
   real(dp), allocatable :: xyz(:, :)
   real(c_double), allocatable :: gradbuf(:), hessbuf(:), chargebuf(:)
   real(c_double), allocatable :: alphabuf(:), derivbuf(:)
   real(c_double), allocatable :: fplusbuf(:), fminusbuf(:), fzerobuf(:), qnbuf(:), qnp1buf(:), qnm1buf(:)
   real(dp), allocatable :: mass(:), displacement(:, :, :)
   type(hess_err_t) :: herr
   type(trc_sym_request_t) :: sym_req
   type(sym_err_t) :: sym_err
   integer :: maxiter, nfrozen, guess_kind, dev, aux_block, ndof
   integer(c_int) :: st, nspin
   integer(c_int) :: base_verbose, loop_verbose
      !! trc_set_verbose's own argument: `base_verbose` is today's value
      !! (on unless --silent), restored around every SCF a plain caller
      !! would recognise as "the" SCF/gradient/Hessian run; `loop_verbose`
      !! is on only at --logger verbose/debug, set for exactly the SCFs
      !! evaluated INSIDE --opt/--opt-neb/DL-FIND's own loop and the FD
      !! Hessian's displaced points -- see the two trc_set_verbose pairs
      !! below.
   logical :: cart
   real(dp), parameter :: MAKE_EFP_GCONV = 1.0e-7_dp
      !! The |FDS - SDF| threshold of a --make-efp run without --gconv
   ! --opt
   character(len=:), allocatable :: opt_base, opt_refusal
   integer :: opt_base_slash
   logical :: log_ok
   logical :: opt_hessian_relevant, opt_zero_soft_relevant
   integer, allocatable :: opt_residues(:)
   type(trc_opt_options_t) :: opt_opts
   type(trc_opt_result_t) :: opt_res

   ! MPI, in every build: pic-mpi's single-rank backend (TERCO_ENABLE_MPI=OFF)
   ! makes this a no-op, so the rest of the program need not branch on it.
   ! `r%wcomm` and `r%nranks` answer everything the rest of this file needs
   ! to know about ranks; `r%rank0` is what gates every print below so N
   ! ranks produce ONE copy of the output, not N.
   !
   ! The device first, from the launcher's node-local rank: a GPU-aware MPI
   ! records the current device in MPI_Init, and switching afterwards costs
   ! Cray MPICH its CUDA IPC (trc_bind_device_env). The split-communicator
   ! bind below still runs, and is a no-op when it lands on this device.
   dev = trc_bind_device_env()
   call pic_mpi_init()
   ! pic's region profiler, which is what puts the library's named NVTX
   ! ranges on an Nsight Systems timeline (a TERCO_NVTX build); without NVTX
   ! it only keeps host wall times nobody reads, so it is always on.
   call profiler_init()
   r%wcomm = comm_world()
   r%nranks = r%wcomm%size()
   r%rank0 = r%wcomm%leader()

   call r%wall%start()

   ! ---- the interface ---------------------------------------------------
   call r%cli%set_program("terco", "Hartree-Fock and Kohn-Sham DFT, in standard Fortran")
   call r%cli%add_positional("geometry", "molecule in xyz format, Angstrom (or, as the first argument, a "// &
                             "TOML input file: docs/INPUT.md)", required=.false.)
   call r%cli%add_option("basis", "basis set: a Basis Set Exchange JSON file, or a name looked up "// &
                         "in $TERCO_BASIS_PATH and then the installed basis sets (def2-svp)", short="b", &
                         default="def2-svp")
   call r%cli%add_option("ecp", "effective core potential: a Basis Set Exchange JSON file, or a name "// &
                         "looked up like --basis, carrying its own ecp_potentials; overrides auto-attach "// &
                         "from --basis's own ecp_potentials when the two differ (none by default: an "// &
                         "ECP basis still attaches its own)")
   call r%cli%add_option("chrg", "molecular charge (default: a .CHRG file here, else 0)", short="c")
   call r%cli%add_option("uhf", "number of unpaired electrons (default: a .UHF file here, else 0 "// &
                         "or 1 by electron count)", short="u")
   call r%cli%add_option("func", "hf (the default), or a functional: "//XC_AVAILABLE_FUNCTIONALS, &
                         short="f", default="hf")
   call r%cli%add_option("guess", "sad, sadq, sap, minao, gwh or core (default: sad; sadq for an ion). "// &
                         "minao always starts from neutral atoms, also for an ion; it is the default with --fukui", short="g")
   call r%cli%add_option("charges", "atomic charge analysis: hirshfeld, chelpg, or both as "// &
                         "hirshfeld,chelpg (none by default)")
   call r%cli%add_option("fukui", "condensed Fukui indices, by finite difference in the "// &
                         "electron count, from hirshfeld or chelpg charges (none by default; needs a closed-shell neutral; "// &
                         "the guess defaults to minao for all three states)")
   call r%cli%add_flag("cart", "Cartesian AOs even when the basis is defined spherical")
   call r%cli%add_option("grid", "DFT integration grid level (3)", default="3")
   call r%cli%add_option("nlc-grid", "grid level for VV10 nonlocal correlation, e.g. wb97x-v (1)", default="1")
   call r%cli%add_option("iterations", "maximum SCF iterations (100)", default="100")
   call r%cli%add_option("econv", "energy convergence, Eh (1e-10)", default="1e-10")
   call r%cli%add_option("gconv", "convergence on the DIIS error norm |FDS - SDF| (1e-5)", default="1e-5")
   call r%cli%add_option("diis", "DIIS subspace size, Fock/error pairs kept (10); more helps a stalled SCF", &
                         default="10")
   call r%cli%add_flag("adiis", "ADIIS before CDIIS: for SCFs that stall with |FDS - SDF| stuck near 1e-2 "// &
                       "(small gaps, charged open shells)")
   call r%cli%add_option("level-shift", "virtual level shift (Eh) during the damped start, before DIIS (1.0)")
   call r%cli%add_option("damp", "weight of the new density while damping, (0, 1] (0.3)")
   call r%cli%add_option("damp-steps", "damped steps before DIIS (by spin: 0 closed shell, 4 open shell)")
   call r%cli%add_option("diis-start", "commutator norm below which DIIS may start (by spin)")
   call r%cli%add_flag("soscf", "second-order SCF: hand over from DIIS to a trust-region Newton step on the "// &
                       "orbital rotations once |FDS - SDF| is small enough. Restricted Hartree-Fock only; "// &
                       "refused with an open shell, a functional, --pcm, --df or more than one rank")
   call r%cli%add_option("soscf-start", "commutator norm at which --soscf hands over from DIIS (1e-2)")
   call r%cli%add_flag("mom", "maximum overlap method once DIIS is on and |FDS - SDF| < 0.1: occupy the "// &
                       "orbitals closest to the previous density, not the lowest (small gaps, charged open "// &
                       "shells, Fukui ions)")
   call r%cli%add_option("level-shift-until", "keep --level-shift on through DIIS until |FDS - SDF| falls "// &
                         "below this (0: off once DIIS starts); dropped for the rest of the run if the "// &
                         "commutator does not improve by a factor 2 in 10 such iterations")
   call r%cli%add_flag("gdm", "geometric direct minimisation (L-BFGS over orbital rotations) once |FDS - SDF| < "// &
                       "--gdm-start, for SCFs DIIS cannot converge. Slower than DIIS where DIIS works; "// &
                       "refused with --soscf. Keeps the occupation it starts from; with --mom it declines "// &
                       "when MOM holds a non-aufbau state")
   call r%cli%add_option("gdm-start", "commutator norm at which --gdm hands over from DIIS (0.1)")
   call r%cli%add_option("gdm-max-rotation", "largest element of the orbital rotation (kappa) of one --gdm step (0.2)")
   call r%cli%add_option("symmetry", "point-group symmetry in the SCF: off (the default), on/auto (the "// &
                         "detected group, the largest Abelian group: D2h or a subgroup; tops, linear molecules and "// &
                         "atoms use their Abelian subgroup) or a group, which must be the detected group "// &
                         "or a subgroup of it. The molecule is symmetrised and moved to the standard frame of the "// &
                         "group for the SCF. With on/auto the geometry, gradient and orbitals are "// &
                         "reported in your input frame (the input symmetrised in it), and --opt, --hessian, --rimp2, "// &
                         "--df, --pcm, --soscf, --fukui, --restart or more than one rank run in C1 (one log line says "// &
                         "why); a named group reports the standard frame and refuses those", &
                         default="off")
   call r%cli%add_option("symmetry-tol", "geometry tolerance for the symmetry detection, Bohr (1e-5)")
   call r%cli%add_option("irrep-nelec", "electrons per irrep (with --symmetry on/auto or a group; the request "// &
                         "becomes strict), e.g. A'=6,A""=4 (restricted: even "// &
                         "counts) or A'=4/3,A""=3/3 (alpha/beta); unlisted irreps hold none. Default: aufbau. "// &
                         "A gradient is refused for occupations that are not the aufbau ones")
   call r%cli%add_flag("sym-skeleton", "in a symmetric run, always build the Fock matrix and the four-centre gradient from the "// &
                       "orbit representatives of the integral quartets and symmetrize them, whatever the size rule says")
   call r%cli%add_flag("no-sym-skeleton", "in a symmetric run, always build the full Fock matrix and four-centre gradient and "// &
                       "symmetrize them (the same result, more quartets). Without either flag a measured size rule "// &
                       "chooses: the "// &
                       "skeleton build when the molecule has at least two atoms per symmetry-inequivalent atom")
   call r%cli%add_option("thresh", "integral screening threshold (1e-12)", default="1e-12")
   call r%cli%add_option("lindep", "linear-dependence threshold: eigenvalues of S normalised to a unit "// &
                         "diagonal (pyscf/ORCA's convention) below it are dropped (canonical orthogonalisation; "// &
                         "1e-8; 0 drops none, though the minao guess keeps its own 1e-8). "// &
                         "Diffuse bases on large molecules may need ~5e-6")
   call r%cli%add_flag("incremental", "build later Fock matrices from the density difference (the default; "// &
                       "refused with --df)")
   call r%cli%add_flag("no-incremental", "a full Fock build every iteration")
   call r%cli%add_flag("df", "density-fitted J and K instead of the four-centre engine (restricted, "// &
                       "fits both, never DF-J with 4-centre K)")
   call r%cli%add_option("jkfit", "fitting basis for --df (def2-universal-jkfit)", default="def2-universal-jkfit")
   call r%cli%add_option("pcm", "polarisable continuum solvation: cpcm or iefpcm (pyscf's SWIG "// &
                         "cavity, 302 points per sphere, radii 1.2 x Bondi); needs --eps")
   call r%cli%add_option("eps", "solvent dielectric constant for --pcm, e.g. 78.3553 for water")
   call r%cli%add_flag("rimp2", "RI-MP2 correlation energy after the SCF (restricted or "// &
                       "unrestricted; unrestricted refuses more than one rank)")
   call r%cli%add_flag("riccsd", "RI-CCSD correlation energy after the SCF (Hartree-Fock, no ECP): a closed "// &
                       "shell on RHF, whose ladder and (T) are shared over MPI ranks, or an open shell (--uhf N or "// &
                       "an odd electron count) on UHF, on one rank; also reports the RI-MP2 correlation; cannot be "// &
                       "combined with --rimp2, a functional or --hessian; --grad adds the analytic "// &
                       "RHF + RI-CCSD gradient of a closed shell (RI-CCSD(T) with --riccsd-t) and --opt optimises "// &
                       "on it, on one rank, not with --pcm or --restart; a closed shell also runs on a --df "// &
                       "reference, energy and gradient)")
   call r%cli%add_flag("riccsd-t", "--riccsd followed by the perturbative triples (T): RI-CCSD(T)")
   call r%cli%add_option("cc-econv", "--riccsd energy convergence: |dE| between iterations, Eh (1e-8)")
   call r%cli%add_option("cc-tconv", "--riccsd amplitude convergence: the largest amplitude change (1e-6)")
   call r%cli%add_option("cc-iterations", "maximum --riccsd iterations (100); a run that does not converge "// &
                         "is reported as such and exits with status 2")
   call r%cli%add_option("cc-diis", "--riccsd DIIS history length (8, at most 50); 1 switches DIIS off")
   call r%cli%add_option("cc-ladder", "how --riccsd forms the particle ladder: auto (by operation count), "// &
                         "assembled or direct; the energy does not depend on it (auto); an open shell has its own "// &
                         "chunked ladder and takes auto only")
   call r%cli%add_option("cc-triples", "which routine computes the (T) of --riccsd-t: auto (the device routine in a GPU "// &
                         "build, the host reference one otherwise), reference (host, from the host copies; "// &
                         "cross-checks a GPU build), tiled (the device routine over virtual triples, also on the host, "// &
                         "slower there) or ijk (the device routine over occupied triples, the GPU default); "// &
                         "the energy does not depend on it (auto); an open shell takes auto (its GEMM routine, on "// &
                         "the device in a GPU build and on the CPU otherwise) or reference (small systems) only")
   call r%cli%add_option("cc-triples-budget", "memory for the working tile of the tiled (T) routine of --riccsd-t, GiB "// &
                         "(1; any positive value, the repacked amplitudes come on top); a budget below one triple "// &
                         "(48 o^3 bytes, o active occupied orbitals) makes the (T) step fail after the RI-CCSD has "// &
                         "converged, with exit status 1; the ijk routine needs 24 v^3 bytes a triple (v virtual "// &
                         "orbitals), defaults to 2 GiB and raises that to one triple; an open shell's GEMM routine "// &
                         "likewise, at about 16 v^3 bytes a triple (v the larger virtual count of the two spins"// &
                         ": the two frames of a mixed-spin tile); "// &
                         "a budget below one triple of the routine that runs is warned of before the iterations; "// &
                         "no effect on the reference routine")
   call r%cli%add_flag("tddft", "excitation energies, oscillator strengths and (RPA) ||Y||^2 of the lowest "// &
                       "--tddft-roots states after the SCF (RHF/RKS and UHF/UKS; LDA, GGA and "// &
                       "global-hybrid functionals). With --grad the gradient of E_SCF + omega of the root "// &
                       "--tddft-root, with --opt its geometry optimisation (not yet over --df, whose energies "// &
                       "are the response of the fitted energy). --df and the gradient are for closed shells. Refused with "// &
                       "meta-GGAs, range-separated hybrids, VV10, double hybrids, an f basis, --pcm, --rimp2, "// &
                       "--riccsd, --hessian and more than one rank")
   call r%cli%add_option("tddft-roots", "number of roots wanted (3), of each spin with --tddft-spin both")
   call r%cli%add_option("tddft-root", "the root --grad and --opt differentiate, counted from 1 (1); at most "// &
                         "--tddft-roots (give one more to watch the next root's gap while optimising)")
   call r%cli%add_option("tddft-approx", "tda (Tamm-Dancoff; CIS for Hartree-Fock; the default) or rpa (TDHF / "// &
                         "Casida, which also reports ||Y||^2)")
   call r%cli%add_option("tddft-spin", "singlet (the default), triplet, both, or flip (spin-flip TDA from a high-spin "// &
                         "--uhf reference, best with BHHLYP); an open shell's own roots need no option; --grad and "// &
                         "--opt take singlet only")
   call r%cli%add_option("tddft-tol", "Davidson residual norm of the excitation energies (1e-8)")
   call r%cli%add_option("tddft-iterations", "most Davidson iterations (50)")
   call r%cli%add_option("tddft-missed-root-iterations", "iterations after the probe in which candidate Ritz pairs "// &
                         "beyond the buffer are still iterated, the guard against a missed root (0, the default: no "// &
                         "candidate is iterated, fewer matvecs, and the candidates are reported open instead; 24 recovers "// &
                         "a root the guesses miss; --grad and --opt, which follow a root by index, use 24 unless "// &
                         "this is given)")
   call r%cli%add_option("tddft-cpks-tol", "residual norm of the Z-vector of the excited-state gradient (1e-9)")
   call r%cli%add_option("tddft-sweep", "roots sharing one pass over the integral derivatives in the gradient "// &
                         "(a tuning knob; the numbers do not change)")
   call r%cli%add_flag("tddft-grid-response", "Kohn-Sham gradient with the grid response (the default): the exact "// &
                       "derivative of terco's own energy, whose grid moves with the nuclei")
   call r%cli%add_flag("no-tddft-grid-response", "Kohn-Sham gradient without the grid response (Pulay terms only, as "// &
                       "pyscf's tdrks; about 1e-5 Eh/Bohr away on water PBE)")
   call r%cli%add_flag("tddft-density-screen", "screen the excited-state matvec's integrals by the trial densities "// &
                       "(the default)")
   call r%cli%add_flag("no-tddft-density-screen", "do not screen the excited-state matvec by the trial densities: "// &
                       "the same roots to the integral threshold, a slower run (logged); the Z-vector of the "// &
                       "gradient never screens")
   call r%cli%add_option("tddft-gap-warn", "--opt with --tddft warns when the followed root lies within this many "// &
                         "hartree of another solved root (0.005; 0 switches this warning off), and, always, when "// &
                         "its dominant orbital pair changes between steps")
   call r%cli%add_flag("tddft-strict-root", "--opt with --tddft: a change of the followed root's dominant orbital "// &
                       "pair between steps (the states swapped) stops the optimisation with an error instead of "// &
                       "a warning (the last accepted geometry is still written)")
   call r%cli%add_option("aux", "auxiliary basis for --rimp2, --riccsd and --riccsd-t (cc-pvdz-rifit whatever the "// &
                         "orbital basis: give the RI fitting set that matches it)", default="cc-pvdz-rifit")
   call r%cli%add_option("frozen", "frozen core orbitals for --rimp2, --riccsd and --riccsd-t; -1, the default, "// &
                         "counts them by element (1 per Li-Ne atom, 5 per Na-Ar, ...); 0 correlates all electrons", &
                         default="-1")
   call r%cli%add_option("aux-block", "auxiliary functions per three-index block for --rimp2, --riccsd and "// &
                         "--riccsd-t (default: as many as keep the block under 2 GB)")
   call r%cli%add_option("save-scf", "write the SCF result (orbitals, density, energies) to this file, "// &
                         "for a later --restart")
   call r%cli%add_option("restart", "read the SCF result from a --save-scf file instead of running the "// &
                         "SCF, e.g. to go straight to --rimp2; the molecule, basis and method must match")
   call r%cli%add_option("json", "also write a JSON summary to this file")
   call r%cli%add_flag("grad", "Print the analytic nuclear gradient (Eh/Bohr) after the SCF -- "// &
                       "RHF/UHF, or KS-DFT for an LDA/GGA/meta-GGA --func (global and "// &
                       "range-separated hybrids and VV10 included); with --df, the fitted RHF/RKS "// &
                       "gradient; with --pcm (C-PCM/IEF-PCM), the continuum's own analytic term "// &
                       "(grad_qv + grad_nuc + grad_solver) on top; with --rimp2, the RHF + RI-MP2 "// &
                       "gradient, and with a double-hybrid --func (b2plyp, b2gp-plyp, mpw2plyp) its "// &
                       "KS + c RI-MP2 gradient (four-centre or --df reference, restricted, one rank); "// &
                       "refused for --rimp2/a double hybrid over an unrestricted reference; "// &
                       "with --riccsd or --riccsd-t, the RHF + RI-CCSD or RI-CCSD(T) gradient (see --riccsd); "// &
                       "with more than one rank it is computed on rank 0 alone, with a warning")
   call r%cli%add_flag("polarizability", "static dipole polarizability (CPHF, or CPKS for a restricted --func) at the "// &
                       "converged SCF, written to --json under 'polarizability' (the tensor and its isotropic value, a.u.)")
   call r%cli%add_flag("spin-spin-coupling", "indirect nuclear spin-spin coupling constants at the converged closed-shell "// &
                       "SCF, the Fermi-contact term only (HF, LDA, GGA, global hybrids; exact integrals), printed in Hz "// &
                       "and written to --json under 'spin_spin_coupling'")
   call r%cli%add_flag("nmr", "nuclear magnetic shielding tensors with gauge-including orbitals at the converged "// &
                       "closed-shell SCF (Hartree-Fock, LDA, GGA and global hybrids; s, p and d shells), written to "// &
                       "--json under 'nmr_shielding' (ppm)")
   call r%cli%add_flag("make-efp", "every number of an effective fragment potential (GAMESS MAKEFP) from the converged "// &
                       "closed-shell Hartree-Fock SCF, exact or --df: distributed "// &
                       "multipoles, screening exponents, localised orbitals, static and imaginary-frequency "// &
                       "polarizabilities. Implies --cart, and --gconv defaults to 1e-7. The potential is "// &
                       "written to <geometry>.efp in the current directory, and to --json under 'makefp'")
   call r%cli%add_flag("make-efp3", "the potential that --efp3 needs: --make-efp with --basis def2-tzvpd --df "// &
                       "--make-efp-multipoles split --make-efp-shift exact; a basis, multipoles or shift given beside it wins")
   call r%cli%add_option("make-efp-file", "the potential file of --make-efp (default <geometry>.efp in the current "// &
                         "directory, which replaces only a file terco wrote)")
   call r%cli%add_option("make-efp-dispersion", "the dynamic tensors of --make-efp: all (dipole-dipole, dipole-quadrupole "// &
                         "and quadrupole-quadrupole; the default) or dipole")
   call r%cli%add_option("make-efp-vdw-scale", "innermost layer of --make-efp's screening grid in van der Waals radii (0.7)")
   call r%cli%add_option("make-efp-screen-sweeps", "most sweeps of a screening fit of --make-efp (12); more change the "// &
                         "exponents")
   call r%cli%add_option("make-efp-memory", "device memory the response of --make-efp may use, GiB (default: what is free)")
   call r%cli%add_option("make-efp-solver", "how --make-efp solves the response: auto (dense if it fits in memory, else "// &
                         "iterative; the default), dense or iterative")
   call r%cli%add_option("make-efp-multipoles", "which expansion point --make-efp gives the density to: nearest (each "// &
                         "primitive pair to the nearest, as GAMESS; the default) or split (diffuse pairs through a grid; "// &
                         "use it with diffuse functions)")
   call r%cli%add_option("make-efp-shift", "how --make-efp moves the quadrupole tensors to the orbitals' centroids: gamess "// &
                         "(as GAMESS files have them; the default) or exact (independent of the origin)")
   call r%cli%add_flag("efp-quantum", "with --efp: Hartree-Fock theory for the close fragment pairs, started from the "// &
                       "potentials' orbitals, and a fitted dispersion, in place of EFP2's terms; more accurate and dearer")
   call r%cli%add_flag("efp-density", "with --efp: the electrostatics of the molecules' PBE0 charge densities in place of "// &
                       "multipoles and their screening, from one SCF for each potential")
   call r%cli%add_flag("efp-refined", "with --efp: PBE0 densities and orbitals of the molecules, damped induced dipoles "// &
                       "and quadrupoles and a fitted dispersion in place of EFP2's terms; no SCF of a pair, one for each "// &
                       "potential; for potentials of --make-efp3")
   call r%cli%add_option("efp-fitting-basis", "Coulomb-exchange fitting basis (Basis Set Exchange JSON): for the densities "// &
                         "of --efp-density and --efp-refined (def2-universal-jkfit), and for the Fock builds "// &
                         "of --efp-quantum (which without it computes the integrals directly)")
   call r%cli%add_option("make-efp-tolerance", "relative residual the iterative response of --make-efp stops at (1e-7)")
   call r%cli%add_option("make-efp-iterations", "most iterations of the iterative response of --make-efp (60)")
   call r%cli%add_option("efp", "the EFP2 interaction energy of fragments, without an SCF: the potential files (.efp), "// &
                         "separated by commas. The geometry has the fragments one after another, each with the atoms of "// &
                         "one potential in its order and its rigid geometry. With --grad, also the gradient of moving "// &
                         "and turning each fragment")
   call r%cli%add_option("efp3", "the refined fragment energy, more accurate than --efp and still without an SCF of any "// &
                         "pair, from potential files of --make-efp3: short for --efp files --efp-refined")
   call r%cli%add_flag("efp-fit", "place each potential of --efp where it fits a distorted fragment best, instead of "// &
                       "refusing a geometry that is not its own (up to 0.5 Bohr rms)")
   call r%cli%add_option("efp-damping", "damping of --efp's induction field, 1/Bohr^2: the a of "// &
                         "1 - exp(-a r^2)(1 + a r^2), at most 2 (0, none; GAMESS uses 0.6 in clusters)")
   call r%cli%add_option("efp-memory", "device memory for one block of --efp's orbital matrices, GiB (default: what is free)")
   call r%cli%add_flag("grad-grid-response", "Kohn-Sham --grad with the grid response (the default): the exact "// &
                       "derivative of terco's own energy, whose grid moves with the nuclei")
   call r%cli%add_flag("no-grad-grid-response", "Kohn-Sham --grad without the grid response (Pulay terms only, as "// &
                       "pyscf's default; about 1e-5 Eh/Bohr away on water PBE)")
   call r%cli%add_flag("hessian", "finite-difference Cartesian Hessian (central differences of the "// &
                       "analytic gradient) after the SCF, then harmonic vibrational analysis and RRHO "// &
                       "thermochemistry; with --rimp2 or a double hybrid the RI-MP2 reruns at every "// &
                       "displacement, so it is the correlated total's Hessian (refused where --grad "// &
                       "is); with --pcm the cavity moves with the atoms; single rank only for now")
   call r%cli%add_flag("ir", "infrared intensities (km/mol) of the --hessian normal modes, from analytic dipole "// &
                       "derivatives: closed-shell HF, LDA, GGA or global hybrid, exact integrals; implies --hessian")
   call r%cli%add_flag("raman", "static Raman activities (A^4/amu) and depolarisation ratios of the --hessian normal "// &
                       "modes, from analytic polarizability derivatives, with the --ir intensities; implies --hessian")
   call r%cli%add_option("hessian-method", "--hessian by fd (finite differences of the gradient, the default) or "// &
                         "analytic (the coupled-perturbed equations: Hartree-Fock, Kohn-Sham, and --rimp2 or a "// &
                         "double hybrid over a closed shell without --df; one rank)", default="fd")
   call r%cli%add_option("step", "--hessian-method fd's displacement, Bohr (0.005)", default="0.005")
   call r%cli%add_option("temperature", "temperature for --hessian's thermochemistry, K (298.15)", &
                         default="298.15")
   call r%cli%add_option("pressure", "pressure for --hessian's thermochemistry, atm (1.0)", default="1.0")
   call r%cli%add_option("symmetry-number", "rotational symmetry number for --hessian's thermochemistry "// &
                         "(1; not determined automatically -- a warning names the quantities it affects)", &
                         default="1")
   call r%cli%add_option("masses", "isotope (trc_atomic_mass, the most-abundant isotope) or average "// &
                         "(trc_atomic_mass_average, the isotope-averaged standard atomic weight), for "// &
                         "--hessian's vibrational analysis (isotope)", default="isotope")
   call r%cli%add_flag("opt-freq", "--opt followed by --hessian at the optimised geometry (Gaussian's "// &
                       "Opt Freq); shorthand for giving both, and --opt-*/--hessian options still apply")
   call r%cli%add_flag("opt", "optimise the geometry with DL-FIND (needs a TERCO_ENABLE_DLFIND=ON build; "// &
                       "refused otherwise). Warm-starts the SCF between steps; with --rimp2 or a double "// &
                       "hybrid every step reruns the RI-MP2, and with --riccsd or --riccsd-t the RI-CCSD or "// &
                       "RI-CCSD(T), so it optimises the correlated total "// &
                       "(refused where --grad is). Writes <geometry>_opt.xyz "// &
                       "and <geometry>_traj.xyz into the CURRENT WORKING DIRECTORY (named from the input "// &
                       "geometry's own base name), and an 'optimization' block to --json. "// &
                       "Combined with --hessian, the Hessian runs at the OPTIMISED geometry. If a step's "// &
                       "SCF fails to converge even after one retry, DL-FIND has no recovery: terco writes "// &
                       "the files/JSON above (marked failed, with the last ACCEPTED geometry) and the "// &
                       "process then stops abnormally from inside DL-FIND, not through terco's own exit path")
   call r%cli%add_option("opt-coords", "internal coordinates for --opt: cartesian, hdlc, hdlc-tc, dlc "// &
                         "or dlc-tc (cartesian)", default="cartesian")
   call r%cli%add_option("opt-maxiter", "maximum number of --opt steps (100)", default="100")
   call r%cli%add_option("opt-gtol", "--opt convergence: this run's own verdict is the max Cartesian "// &
                         "gradient component of the last accepted step, Eh/Bohr (4.5e-4) -- NOT "// &
                         "DL-FIND's own five-criterion internal test, which in hdlc/dlc is over internal "// &
                         "coordinates and is not this number", default="4.5e-4")
   call r%cli%add_option("opt-guess", "SCF warm start between --opt steps: density (the previous step's "// &
                         "converged density) or projected (its orbitals re-orthonormalised in the new "// &
                         "overlap) (density)", default="density")
   call r%cli%add_option("opt-algorithm", "--opt's minimiser: sd, cg, cg-auto, lbfgs, nr, damped, "// &
                         "stochastic or genetic (lbfgs); refused together with --opt-target saddle, "// &
                         "which picks its own algorithm from --opt-saddle-method. stochastic/genetic "// &
                         "take --opt-seed and the --opt-global-* parameters instead of the single-state "// &
                         "controls above", default="lbfgs")
   call r%cli%add_option("opt-target", "minimum or saddle (minimum)", default="minimum")
   call r%cli%add_option("opt-saddle-method", "prfo (uses a Hessian, --opt-init-hessian) or dimer (no "// &
                         "Hessian); needs --opt-target saddle (prfo)", default="prfo")
   call r%cli%add_flag("opt-connect", "after a saddle search (--opt-target saddle), displace along the "// &
                       "imaginary mode both ways and minimise each to a downhill minimum (DL-FIND task "// &
                       "1011); needs --opt-target saddle. Writes <geometry>_ts.xyz, <geometry>_minus.xyz "// &
                       "and <geometry>_plus.xyz in addition to the usual --opt output")
   call r%cli%add_option("opt-init-hessian", "for --opt-target saddle --opt-saddle-method prfo (or "// &
                         "--opt-algorithm nr): terco (terco's own FD Hessian, trc_run_hessian, via "// &
                         "cb_get_hessian) or dlfind (DL-FIND's own two-point FD of the gradient) (terco)", &
                         default="terco")
   call r%cli%add_option("opt-hessian-update", "Hessian update for prfo/nr: none, powell, bofill or bfgs "// &
                         "(DL-FIND's own default, bofill)")
   call r%cli%add_option("opt-max-updates", "maximum Hessian updates before prfo/nr recomputes one "// &
                         "(DL-FIND's own default, 50)")
   call r%cli%add_option("opt-zero-modes", "modes assumed to have zero vibrational frequency, for "// &
                         "prfo/nr's Hessian (nzero); default 6 with --opt-coords cartesian and "// &
                         "--opt-algorithm nr or --opt-target saddle (prfo or dimer) (5 "// &
                         "if the start geometry is linear -- otherwise the search climbs a rotation), "// &
                         "DL-FIND's own default (0) otherwise")
   call r%cli%add_option("opt-soft-modes", "eigenmodes of prfo/nr's Hessian below this value (Eh/Bohr^2) "// &
                         "are treated as soft (DL-FIND's own default: none)")
   call r%cli%add_option("opt-max-step", "DL-FIND's own ceiling on a trust-radius step, Bohr -- also the "// &
                         "ceiling the trust radius may grow to across accepted steps (DL-FIND's own "// &
                         "default, 0.5, unless given); raising it lets the optimiser attempt a larger, "// &
                         "possibly-rejected trial sooner")
   call r%cli%add_option("opt-linesearch", "trust radius/line search: auto (DL-FIND's own default, which "// &
                         "depends on --opt-algorithm), scaling, energy-trust or gradient-trust (auto)", &
                         default="auto")
   call r%cli%add_option("opt-scalestep", "step scale factor for --opt-linesearch scaling (DL-FIND's "// &
                         "own default, 1.0)")
   call r%cli%add_option("opt-lbfgs-memory", "L-BFGS history length for --opt-algorithm lbfgs "// &
                         "(DL-FIND's own default, min(3*natm, 50))")
   call r%cli%add_option("opt-etol", "--opt's energy-change convergence criterion, Eh (DL-FIND's own "// &
                         "default, --opt-gtol/450)")
   call r%cli%add_option("opt-print-level", "DL-FIND's own stdout verbosity (printl): 0, 2, 4 or 6 "// &
                         "(follows this process's own logger level: 0 normally, 2 under --verbose, 4 "// &
                         "under --debug)")
   call r%cli%add_option("opt-neb", "nudged elastic band: the PRODUCT geometry (an xyz file, same atoms "// &
                         "and order as the start geometry); needs --opt-target minimum. Writes "// &
                         "<geometry>_neb.xyz, one frame per image")
   call r%cli%add_option("opt-neb-images", "number of NEB images, DL-FIND's own nimage -- the path has "// &
                         "this many minus one points, both endpoints included (DL-FIND's own default, 10)")
   call r%cli%add_option("opt-neb-spring", "NEB spring constant, Eh/Bohr^2 (DL-FIND's own default, 0.01)")
   call r%cli%add_flag("opt-neb-climb", "climbing-image NEB: once the path is close to converged, refine "// &
                       "its highest-energy image toward the saddle point. DL-FIND has no separate on/off "// &
                       "switch for this: giving the flag lowers its own neb_climb_test threshold to the "// &
                       "default that actually spawns the climbing image; leaving it out keeps that "// &
                       "threshold at a value no real run reaches")
   call r%cli%add_option("opt-neb-endpoints", "free, perpendicular (DL-FIND's own default: endpoints move "// &
                         "only perpendicular to the path) or frozen", default="perpendicular")
   call r%cli%add_option("opt-neb-via", "one or more intermediate geometries for --opt-neb's own initial "// &
                         "path (an xyz file, one or more frames concatenated -- the multi-frame "// &
                         "convention <geometry>_traj.xyz already writes; same atoms and order as the "// &
                         "start geometry, checked frame by frame). DL-FIND's own linear interpolation "// &
                         "between the start and product endpoints slides a bridging atom straight "// &
                         "through another for two COLLINEAR endpoints (HCN<->HNC is one); a bent via "// &
                         "point fixes that. Needs --opt-neb")
   call r%cli%add_option("opt-frozen", "1-based atom indices to freeze, e.g. '1-3,7' (DL-FIND's own spec "// &
                         "= -1; refused together with --opt-coords dlc/dlc-tc, which DL-FIND itself "// &
                         "rejects for a frozen atom)")
   call r%cli%add_option("opt-constrain", "internal-coordinate constraints (needs --opt-coords hdlc, "// &
                         "hdlc-tc, dlc or dlc-tc -- refused with cartesian), ';'-separated: "// &
                         "'bond i j', 'angle i j k' (j is the vertex), 'torsion i j k l' (j-k is the "// &
                         "central bond), 'cartesian i' (needs hdlc/hdlc-tc: DLC cannot constrain a "// &
                         "Cartesian component), 'bond-difference i j k' (bond(i,j) - bond(j,k)). The "// &
                         "constrained value is always the START geometry's -- DL-FIND's own public "// &
                         "interface has no way to set a different target")
   ! --opt-algorithm stochastic/genetic (iopt 51/52, dlf_parallel_opt.f90)
   ! and the population/cycle/radius/mutation settings it reads --
   ! refused together with any other --opt-algorithm (parse_opt_global_
   ! options). DL-FIND's own defaults are documented per option below;
   ! app/trc_dlfind_bridge.F90's own header has the full dl-find.f90
   ! table and which ones apply to stochastic (SS) vs genetic (GA) only.
   call r%cli%add_option("opt-seed", "integer seed for --opt-algorithm stochastic/genetic (sets "// &
                         "DLF_PO_SEED) or --opt-saddle-method dimer (seeds the Fortran intrinsic "// &
                         "generator dlf_dimer.f90's own initial direction reads); without it both "// &
                         "default to the wall clock, so two runs never agree")
   call r%cli%add_option("opt-global-pop-size", "population size (DL-FIND's own default, 25)")
   call r%cli%add_option("opt-global-maxcycle", "maximum cycles (DL-FIND's own default, 10000)")
   call r%cli%add_option("opt-global-init-pop-size", "initial population size, genetic only "// &
                         "(DL-FIND's own default, 2x --opt-global-pop-size)")
   call r%cli%add_option("opt-global-nsave", "how many of the best points to keep (DL-FIND's own "// &
                         "default, 10)")
   call r%cli%add_option("opt-global-distribution", "stochastic's initial distribution: 1 uniform "// &
                         "in a box, 2 uniform in a sphere, 3 Gaussian (DL-FIND's own default)")
   call r%cli%add_option("opt-global-reset", "cycles without improvement before a reset, genetic "// &
                         "only (DL-FIND's own default, 500)")
   call r%cli%add_option("opt-global-radius", "initial search radius, Bohr in Cartesians "// &
                         "(DL-FIND's own default, 1.0)")
   call r%cli%add_option("opt-global-contraction", "radius contraction per cycle, stochastic only "// &
                         "(DL-FIND's own default, 0.9)")
   call r%cli%add_option("opt-global-tolerance-r", "radius convergence tolerance, stochastic only "// &
                         "(DL-FIND's own default, 1e-8)")
   call r%cli%add_option("opt-global-tolerance-g", "gradient-norm convergence tolerance "// &
                         "(DL-FIND's own default, 1e-3)")
   call r%cli%add_option("opt-global-mutation-rate", "mutation rate, genetic only (DL-FIND's own "// &
                         "default, 0.15)")
   call r%cli%add_option("opt-global-death-rate", "fraction of the population replaced per cycle, "// &
                         "genetic only (DL-FIND's own default, 0.5)")
   call r%cli%add_option("opt-global-scalefac", "step scale factor, stochastic only (DL-FIND's own "// &
                         "default, 10.0)")
   call r%cli%add_option("logger", "log verbosity: knowledge, error, warning, performance, info, "// &
                         "large_info, verbose or debug (info); also sets DL-FIND's own printl", default="info")
   call r%cli%add_flag("silent", "only the summary: no SCF iterations, timings or guess details", short="s")
   call r%cli%add_flag("version", "print the version and stop")

   ! A first argument ending in .toml is an input file (docs/INPUT.md): its
   ! keys become arguments, the rest of the command line follows them, and
   ! cli_t keeps an option's last value, so a flag overrides the file.
   ncmd = command_argument_count()
   sval = ""
   ! Known before anything is parsed, so that an input the parser refuses still gets its JSON file.
   r%json = run_scan_json_arg(json_missing)
   if (json_missing) call run_die(r, "--json needs a file name: it is empty, or the next argument is another option or "// &
                                  "there is none (use --json file or --json=file)", RUN_CODE_INVALID_OPTION)
   if (ncmd >= 1) then
      call get_command_argument(1, length=arglen)
      deallocate (sval)
      allocate (character(len=arglen) :: sval)
      call get_command_argument(1, sval)
   end if
   if (run_input_is_toml(sval)) then
      call run_input_args(sval, cli_args, input_message)
      if (len(input_message) > 0) call run_die(r, input_message, RUN_CODE_INVALID_INPUT_FILE)
      first_arg = 2
   else
      allocate (cli_args(0))
      first_arg = 1
   end if
   do iarg = first_arg, ncmd
      call get_command_argument(iarg, length=arglen)
      deallocate (sval)
      allocate (character(len=arglen) :: sval)
      call get_command_argument(iarg, sval)
      allocate (cli_grown(size(cli_args) + 1))
      cli_grown(1:size(cli_args)) = cli_args
      cli_grown(size(cli_grown)) = sval
      call move_alloc(cli_grown, cli_args)
   end do
   call run_input_shortcuts(cli_args)
   call r%cli%parse_args(cli_args, r%err)
   if (r%err%has_error()) call run_die(r, r%err%get_message()//new_line("a")//"try 'terco --help'", RUN_CODE_INVALID_OPTION)
   if (r%cli%is_set("json")) call r%cli%get("json", r%json, r%err)
   if (r%cli%help_requested()) then
      ! pic_cli's --help takes no value, so `--help opt` leaves "opt" in the
      ! geometry positional; read it back as the help topic.
      call r%cli%get("geometry", sval, r%err)
      if (.not. allocated(sval) .or. r%err%has_error()) sval = ""
      if (r%rank0) call global_logger%info(app_help_for_topic(r%cli%help_text(), sval))
      call run_quit(r, 0)
   end if
   if (r%cli%is_set("version")) then
      if (r%rank0) then
         call global_logger%info("terco version "//VERSION)
         ! gpu_arch only for a device build: a host build carries the unused cache default.
         if (BUILD_DEVICE == "yes") then
            call global_logger%info("build: device=yes gpu_arch="//BUILD_GPU_ARCH//" lmax="//BUILD_LMAX// &
                                    " df_lmax="//BUILD_DF_LMAX//" df_lmax_aux="//BUILD_DF_LMAX_AUX// &
                                    " cart_order="//BUILD_CART_ORDER//" mpi="//BUILD_MPI//" multicore="//BUILD_MULTICORE// &
                                    " commit="//BUILD_COMMIT//" compiler="//BUILD_COMPILER//" "//BUILD_COMPILER_VERSION)
         else
            call global_logger%info("build: device=no lmax="//BUILD_LMAX//" df_lmax="//BUILD_DF_LMAX// &
                                    " df_lmax_aux="//BUILD_DF_LMAX_AUX//" cart_order="//BUILD_CART_ORDER// &
                                    " mpi="//BUILD_MPI//" multicore="//BUILD_MULTICORE//" commit="//BUILD_COMMIT// &
                                    " compiler="//BUILD_COMPILER//" "//BUILD_COMPILER_VERSION)
         end if
      end if
      call run_quit(r, 0)
   end if
   call r%cli%get("logger", sval, r%err)
   call run_check(r, "--logger")
   call app_set_log_level(sval, log_ok)
   if (.not. log_ok) call run_die(r, "--logger must be knowledge, error, warning, performance, info, large_info, "// &
                              "verbose or debug, got '"//trim(sval)//"'")
   call r%cli%get("geometry", r%geom, r%err)
   if (r%err%has_error() .or. len_trim(r%geom) == 0) then
     call run_die(r, "no geometry given: terco molecule.xyz [options]"//new_line("a")//"try 'terco --help'", RUN_CODE_NO_GEOMETRY)
   end if

   ! ---- inputs ----------------------------------------------------------
   call app_read_xyz(r%geom, r%natm, r%z, xyz, r%title, r%err)
   if (r%err%has_error()) call run_die(r, r%err%get_message())
   if (r%cli%is_set("efp") .or. r%cli%is_set("efp-fit") .or. r%cli%is_set("efp-damping") .or. &
       r%cli%is_set("efp-memory") .or. r%cli%is_set("efp-quantum") .or. r%cli%is_set("efp-density") .or. &
       r%cli%is_set("efp-refined") .or. &
       r%cli%is_set("efp-fitting-basis")) call run_efp(r, xyz)

   call r%cli%get("basis", r%basis_arg, r%err)
   call app_resolve_basis(r%basis_arg, r%basis_path, r%err)
   if (r%err%has_error()) call run_die(r, r%err%get_message())

   r%ecp_path = ""
   if (r%cli%is_set("ecp")) then
      block
         character(len=:), allocatable :: ecp_arg
         call r%cli%get("ecp", ecp_arg, r%err)
         call app_resolve_basis(ecp_arg, r%ecp_path, r%err)
         if (r%err%has_error()) call run_die(r, "--ecp: "//r%err%get_message())
      end block
   end if

   ! The electrons an ECP takes away, from the same file the library's
   ! attach reads (--ecp if given, else --basis's own ecp_potentials):
   ! the count, its parity and the default --uhf must be the valence
   ! ones the SCF actually runs (HI/def2-SVP: 26, not 54). An element the
   ! file has no ECP for counts 0; a file that does not fit the basis is
   ! refused when the basis loads, naming the atom.
   r%ecp_core = 0
   block
      type(trc_ecp_t) :: ecp
      type(hess_err_t) :: ecp_err
      character(len=:), allocatable :: ecp_source
      ecp_source = r%basis_path
      if (len_trim(r%ecp_path) > 0) ecp_source = r%ecp_path
      call trc_ecp_from_json(ecp_source, r%natm, r%z, ecp, ecp_err)
      if (ecp_err%has_error()) call run_die(r, ecp_err%get_message())
      if (ecp%has_ecp) r%ecp_core = sum(ecp%at_ncore)
      call ecp%release()
   end block

   r%chrg = run_int_option(r, "chrg", ".CHRG", 0)
   r%nelec = sum(r%z) - r%ecp_core - r%chrg
   if (r%nelec < 1) call run_die(r, "charge "//to_string(r%chrg)//" leaves "//to_string(r%nelec)//" electrons", &
                                           RUN_CODE_IMPOSSIBLE_ELECTRONS)
   r%uhf = run_int_option(r, "uhf", ".UHF", mod(r%nelec, 2))
   if (r%uhf < 0 .or. r%uhf > r%nelec .or. mod(r%nelec - r%uhf, 2) /= 0) then
     call run_die(r, "--uhf "//to_string(r%uhf)//" is impossible with "//to_string(r%nelec)//" electrons: the unpaired "// &
               "count must be between 0 and the electron count, with the same parity")
   end if
   r%mult = r%uhf + 1

   call r%cli%get("func", sval, r%err)
   r%func = run_to_lower_alloc(trim(sval))
   if (r%func == "hf" .or. r%func == "rhf" .or. r%func == "uhf") r%func = ""

   ! A double hybrid's PT2 part is always RI-MP2 on the converged KS
   ! orbitals (no canonical, non-fitted MP2 path exists in terco at all):
   ! --func b2plyp runs it without needing --rimp2 too, with --aux's usual
   ! default (cc-pvdz-rifit) unless overridden below.
   if (len(r%func) > 0) then
      block
         type(trc_xc_functional_t) :: func_spec
         if (xc_functional_by_name(r%func, func_spec)) then
            r%dh = xc_is_double_hybrid(func_spec)
            r%vv10 = func_spec%nlc_b /= 0.0_dp
         end if
         if (r%dh) then
            r%pt2_cos = real(func_spec%pt2_cos, c_double)
            r%pt2_css = real(func_spec%pt2_css, c_double)
         end if
      end block
   end if

   r%guess = "sad"
   if (r%chrg /= 0) r%guess = "sadq"
   ! --fukui runs an anion and a cation too; minao is what converges the
   ! hard ones (an NA-040-type nitrosamine anion stalls from SAD), and the
   ! ions inherit the neutral's guess kind.
   if (r%cli%is_set("fukui")) r%guess = "minao"
   if (r%cli%is_set("guess")) then
      call r%cli%get("guess", sval, r%err)
      r%guess = run_to_lower_alloc(trim(sval))
   end if
   select case (r%guess)
   case ("sad")
   guess_kind = TRC_GUESS_SAD
   case ("sadq")
   guess_kind = TRC_GUESS_SADQ
   case ("sap")
   guess_kind = TRC_GUESS_SAP
   case ("gwh")
   guess_kind = TRC_GUESS_GWH
   case ("core", "hcore")
   guess_kind = TRC_GUESS_CORE
   case ("minao")
   guess_kind = TRC_GUESS_MINAO
   case default
      call run_die(r, "unknown guess '"//r%guess//"': use sad, sadq, sap, minao, gwh or core", RUN_CODE_UNKNOWN_GUESS)
   end select

   r%charges = ""
   if (r%cli%is_set("charges")) then
      call r%cli%get("charges", sval, r%err)
      r%charges = run_to_lower_alloc(trim(sval))
      call run_parse_charges(r)
   end if

   r%fukui = ""
   if (r%cli%is_set("fukui")) then
      call r%cli%get("fukui", sval, r%err)
      r%fukui = run_to_lower_alloc(trim(sval))
      if (r%fukui /= "hirshfeld" .and. r%fukui /= "chelpg") then
         call run_die(r, "unknown --fukui '"//r%fukui//"': use hirshfeld or chelpg")
      end if
   end if

   call r%cli%get("grid", r%grid, r%err)
   call run_check(r, "--grid")
   call r%cli%get("nlc-grid", r%nlc_grid, r%err)
   call run_check(r, "--nlc-grid")
   call r%cli%get("iterations", maxiter, r%err)
   call run_check(r, "--iterations")
   call r%cli%get("econv", r%econv, r%err)
   call run_check(r, "--econv")
   call r%cli%get("gconv", r%gconv, r%err)
   call run_check(r, "--gconv")
   ! The default is an energy's; the response and the multipoles are first order in the error it leaves in the orbitals.
   if (r%cli%is_set("make-efp") .and. .not. r%cli%is_set("gconv")) r%gconv = MAKE_EFP_GCONV
   call r%cli%get("diis", r%ndiis, r%err)
   call run_check(r, "--diis")
   if (r%ndiis < 1) call run_die(r, "--diis must be at least 1")
   if (r%cli%is_set("level-shift")) then
      call r%cli%get("level-shift", r%level_shift, r%err)
      call run_check(r, "--level-shift")
      if (.not. (r%level_shift >= 0.0_dp)) call run_die(r, "--level-shift must be >= 0 (0 turns it off)")
   end if
   r%adiis = r%cli%is_set("adiis")
   r%accel_set = r%adiis .or. r%cli%is_set("damp") .or. r%cli%is_set("damp-steps") .or. r%cli%is_set("diis-start")
   if (r%cli%is_set("damp")) then
      call r%cli%get("damp", r%damp, r%err)
      call run_check(r, "--damp")
      if (.not. (r%damp > 0.0_dp .and. r%damp <= 1.0_dp)) call run_die(r, "--damp must be in (0, 1]")
   end if
   if (r%cli%is_set("damp-steps")) then
      call r%cli%get("damp-steps", r%ndamp, r%err)
      call run_check(r, "--damp-steps")
      if (r%ndamp < 0) call run_die(r, "--damp-steps must be >= 0")
   end if
   if (r%cli%is_set("diis-start")) then
      call r%cli%get("diis-start", r%diis_start, r%err)
      call run_check(r, "--diis-start")
      if (.not. (r%diis_start > 0.0_dp)) call run_die(r, "--diis-start must be > 0")
   end if
   r%soscf = r%cli%is_set("soscf")
   if (r%cli%is_set("soscf-start")) then
      call r%cli%get("soscf-start", r%soscf_start, r%err)
      call run_check(r, "--soscf-start")
      if (.not. (r%soscf_start > 0.0_dp)) call run_die(r, "--soscf-start must be > 0")
   end if
   r%gdm = r%cli%is_set("gdm")
   if (r%cli%is_set("gdm-start")) then
      call r%cli%get("gdm-start", r%gdm_start, r%err)
      call run_check(r, "--gdm-start")
      if (.not. (r%gdm_start > 0.0_dp)) call run_die(r, "--gdm-start must be > 0")
   end if
   if (r%cli%is_set("gdm-max-rotation")) then
      call r%cli%get("gdm-max-rotation", r%gdm_max_rotation, r%err)
      call run_check(r, "--gdm-max-rotation")
      if (.not. (r%gdm_max_rotation > 0.0_dp)) call run_die(r, "--gdm-max-rotation must be > 0")
   end if
   r%mom = r%cli%is_set("mom")
   if (r%cli%is_set("level-shift-until")) then
      call r%cli%get("level-shift-until", r%level_shift_until, r%err)
      call run_check(r, "--level-shift-until")
      if (.not. (r%level_shift_until >= 0.0_dp)) call run_die(r, "--level-shift-until must be >= 0")
   end if
   call r%cli%get("thresh", r%thresh, r%err)
   call run_check(r, "--thresh")
   if (r%cli%is_set("lindep")) then
      call r%cli%get("lindep", r%lindep, r%err)
      call run_check(r, "--lindep")
      ! Written so a NaN fails it too.
      if (.not. (r%lindep >= 0.0_dp .and. r%lindep < 1.0_dp)) call run_die(r, "--lindep must be in [0, 1)")
   end if
   call r%cli%get("frozen", nfrozen, r%err)
   call run_check(r, "--frozen")
   r%rimp2 = r%cli%is_set("rimp2") .or. r%dh
   r%df = r%cli%is_set("df")
   r%grad = r%cli%is_set("grad")
   r%polar = r%cli%is_set("polarizability")
   r%coupling = r%cli%is_set("spin-spin-coupling")
   r%nmr = r%cli%is_set("nmr")
   if (r%cli%is_set("grad-grid-response") .and. r%cli%is_set("no-grad-grid-response")) then
      call run_die(r, "--grad-grid-response and --no-grad-grid-response contradict each other")
   end if
   r%grad_grid_response = .not. r%cli%is_set("no-grad-grid-response")
   r%raman = r%cli%is_set("raman")
   r%ir = r%raman .or. r%cli%is_set("ir")
   r%hessian = r%cli%is_set("hessian") .or. r%cli%is_set("opt-freq") .or. r%ir
   ! A fragment potential is Cartesian by convention, whatever the basis file says.
   cart = r%cli%is_set("cart") .or. r%cli%is_set("make-efp")
   if (r%hessian) then
      call r%cli%get("hessian-method", sval, r%err)
      call run_check(r, "--hessian-method")
      r%hess_method = run_to_lower_alloc(trim(sval))
      if (r%hess_method /= "fd" .and. r%hess_method /= "analytic") then
         call run_die(r, "--hessian-method must be fd or analytic, got '"//r%hess_method//"'")
      end if
      ! What the library would refuse only after the SCF
      if (r%hess_method == "analytic") then
         if ((r%rimp2 .and. r%df) .or. r%nranks > 1) then
            call run_die(r, "--hessian-method analytic covers Hartree-Fock, Kohn-Sham, RI-MP2 and double hybrids, on "// &
                         "one rank: no --df with the last two; use "// &
                         "--hessian-method fd")
         end if
      end if
      call r%cli%get("step", r%hess_step, r%err)
      call run_check(r, "--step")
      if (r%hess_step <= 0.0_dp) call run_die(r, "--step must be positive, got "//to_string(r%hess_step))
      call r%cli%get("temperature", r%temperature_k, r%err)
      call run_check(r, "--temperature")
      if (r%temperature_k <= 0.0_dp) call run_die(r, "--temperature must be positive")
      call r%cli%get("pressure", r%pressure_atm, r%err)
      call run_check(r, "--pressure")
      if (r%pressure_atm <= 0.0_dp) call run_die(r, "--pressure must be positive")
      call r%cli%get("symmetry-number", r%sym_number, r%err)
      call run_check(r, "--symmetry-number")
      if (r%sym_number < 1) call run_die(r, "--symmetry-number must be at least 1")
      if (r%rank0) call global_logger%warning("--hessian: the rotational symmetry number ("// &
         to_string(r%sym_number)//") is not determined automatically -- it affects the rotational "// &
         "entropy and so the Gibbs free energy; pass --symmetry-number if the molecule's point group "// &
         "has one above 1 (water: 2, ammonia: 3, ...)")
      call r%cli%get("masses", sval, r%err)
      call run_check(r, "--masses")
      r%masses_kind = run_to_lower_alloc(trim(sval))
      if (r%masses_kind /= "isotope" .and. r%masses_kind /= "average") then
         call run_die(r, "--masses must be isotope or average, got '"//r%masses_kind//"'")
      end if
   end if
   r%opt = r%cli%is_set("opt") .or. r%cli%is_set("opt-freq")
   r%pcm = ""
   r%eps = 0.0_dp
   if (r%cli%is_set("pcm")) then
      call r%cli%get("pcm", sval, r%err)
      r%pcm = run_to_lower_alloc(trim(sval))
      if (r%pcm /= "cpcm" .and. r%pcm /= "iefpcm") call run_die(r, "unknown --pcm '"//r%pcm//"': use cpcm or iefpcm")
      if (.not. r%cli%is_set("eps")) call run_die(r, "--pcm needs the solvent's dielectric constant: "// &
                                              "--eps 78.3553 for water; nothing is assumed")
      call r%cli%get("eps", r%eps, r%err)
      call run_check(r, "--eps")
   else if (r%cli%is_set("eps")) then
      call run_die(r, "--eps is the dielectric constant for --pcm, which was not given")
   end if
   ! Before the symmetry block: its refusal and its fall-back to C1 have to know that RI-CCSD was asked for.
   call run_cc_parse(r, nfrozen)
   call run_tddft_parse(r)
   call run_makefp_parse(r)
   ! The switch is the Kohn-Sham ground-state gradient's (trc_run_gradient). Hartree-Fock has no grid, the RI-MP2 and
   ! double-hybrid gradient always differentiates it, and the excited-state gradient has --no-tddft-grid-response.
   if (.not. r%grad_grid_response .and. r%rank0) then
      if (len(r%func) == 0) then
         call global_logger%warning("--no-grad-grid-response has no effect for Hartree-Fock")
      else if (r%rimp2 .and. (r%grad .or. r%opt .or. r%hessian)) then
         call global_logger%warning("--no-grad-grid-response has no effect on the RI-MP2/double-hybrid gradient, "// &
                                    "which always differentiates the grid")
      else if (r%tddft .and. (r%grad .or. r%opt)) then
         call global_logger%warning("--no-grad-grid-response has no effect on the excited-state gradient; "// &
                                    "use --no-tddft-grid-response")
      else if (r%opt .or. r%hessian) then
         call global_logger%warning("--no-grad-grid-response with --opt/--hessian: the Pulay-only gradient is not the "// &
                                    "derivative of the energy it is paired with (the energy has a grid), so the "// &
                                    "optimiser and the finite-difference Hessian work from a gradient that is "// &
                                    "slightly inconsistent (about 1e-5 Eh/Bohr)")
      end if
   end if
   ! ---- --symmetry ------------------------------------------------------
   ! Parsed here, before the --opt block, so a symmetry request with --opt (or
   ! anything else the symmetric SCF does not support yet) is refused by name
   ! rather than by whatever that block would say first.
   ! Symmetry is opt-in (off by default). --symmetry on/auto is lenient:
   ! reported in the input frame, and a path the symmetric SCF does not
   ! support runs in C1 with one log line. A named group reports the
   ! standard frame and refuses those paths.
   r%symmetry = "off"
   r%sym_lenient = .false.
   r%sym_wanted = .false.
   r%sym_fallback = ""
   if (r%cli%is_set("symmetry")) then
      call r%cli%get("symmetry", sval, r%err)
      call run_check(r, "--symmetry")
      r%symmetry = run_to_lower_alloc(trim(sval))
      call sym_run_parse_request(r%symmetry, sym_req, sym_err)
      if (sym_err%has_error()) call run_die(r, "--"//sym_err%get_message())
      if (sym_req%mode == SYM_EXPLICIT) r%symmetry = trim(sym_req%group)
      ! `default` (and `none`) are names for off: report and echo them as off.
      if (sym_req%mode == SYM_OFF) r%symmetry = "off"
      r%sym_lenient = sym_req%lenient
      r%sym_wanted = sym_req%mode /= SYM_OFF .and. .not. (sym_req%mode == SYM_EXPLICIT .and. sym_req%group == "C1")
   end if
   if (r%cli%is_set("symmetry-tol")) then
      call r%cli%get("symmetry-tol", r%sym_tol, r%err)
      call run_check(r, "--symmetry-tol")
      if (.not. (r%sym_tol > 0.0_dp)) call run_die(r, "--symmetry-tol must be positive (Bohr)")
      if (r%symmetry == "off") call run_die(r, "--symmetry-tol has no effect with --symmetry off")
   end if
   if (r%cli%is_set("irrep-nelec")) then
      call r%cli%get("irrep-nelec", r%irrep_nelec, r%err)
      call run_check(r, "--irrep-nelec")
      if (.not. r%sym_wanted) call run_die(r, "--irrep-nelec needs --symmetry auto or a group other than C1")
      ! Fixed irrep occupations only mean something in a symmetric run: an
      ! explicit auto (standard frame, refusals), never a silent C1.
      if (r%sym_lenient) then
         r%symmetry = "auto"
         r%sym_lenient = .false.
      end if
   end if
   if (r%cli%is_set("sym-skeleton") .and. r%cli%is_set("no-sym-skeleton")) then
      call run_die(r, "--sym-skeleton and --no-sym-skeleton contradict each other")
   end if
   if ((r%cli%is_set("sym-skeleton") .or. r%cli%is_set("no-sym-skeleton")) .and. .not. r%sym_wanted) then
      call run_die(r, "--sym-skeleton and --no-sym-skeleton need symmetry, not --symmetry off or C1")
   end if
   r%restart = ""
   if (r%cli%is_set("restart")) call r%cli%get("restart", r%restart, r%err)
   sval = run_symmetry_refusal(r)
   if (len(sval) > 0) call run_die(r, sval)
   if (r%sym_lenient) then
      r%sym_fallback = run_symmetry_unsupported(r)
      if (len(r%sym_fallback) > 0) r%sym_wanted = .false.
   end if

   call run_coupling_parse(r)

   if (r%makefp .and. r%sym_wanted .and. .not. r%sym_lenient) then
      call run_die(r, "--make-efp: symmetry is not supported with a fragment potential; use --symmetry off", RUN_CODE_UNSUPPORTED)
   end if
   ! --polarizability: what trc_run_polarizability would refuse, said before the SCF rather than after it. The library's
   ! own refusals stay as the backstop (an aufbau-violating reference, a Cartesian-only basis: checked below, once the
   ! basis is loaded).
   if (r%polar) then
      sval = ""
      if (r%nranks > 1) then
         sval = "the response path is not rank-split; run it on a single rank"
      else if (r%rimp2) then
         sval = "RI-MP2/double-hybrid response is not implemented"
      else if (r%cc) then
         sval = "the RI-CCSD response is not implemented"
      else if (r%df) then
         sval = "the density-fitted response is not implemented"
      else if (len(r%pcm) > 0) then
         sval = "the PCM response is not implemented"
      else if (r%sym_wanted .and. .not. r%sym_lenient) then
         sval = "symmetry is not supported with CPHF/CPKS; use --symmetry off"
      else if (len(r%func) > 0 .and. r%mult /= 1) then
         sval = "CPKS (a functional) is restricted only"
      end if
      if (len(sval) > 0) call run_die(r, "--polarizability: "//sval, RUN_CODE_UNSUPPORTED)
   end if

   call run_nmr_parse(r)

   if (r%rimp2 .or. r%cc) then
      ! RI-MP2 (restricted or unrestricted, UHF/UKS) now follows the
      ! basis's own AO space, spherical or Cartesian, same as a plain
      ! SCF -- trc_run_rimp2 folds the MO coefficients into the Cartesian
      ! space its three-centre tensor runs in itself, see trc_capi.F90's
      ! own header. `--cart` is still the explicit override. An open-shell
      ! --rimp2 refuses more than one rank, deeper in (trc_run_rimp2) --
      ! that needs the communicator this parses later, not knowable yet.
      call r%cli%get("aux", sval, r%err)
      call app_resolve_basis(sval, r%aux_path, r%err)
      if (r%err%has_error()) call run_die(r, "--aux: "//r%err%get_message())
   end if
   if (r%cli%is_set("incremental") .and. r%cli%is_set("no-incremental")) then
      call run_die(r, "--incremental and --no-incremental contradict each other")
   end if
   if (r%df) then
      if (r%cli%is_set("incremental")) call run_die(r, "--df with --incremental is refused -- a "// &
                                               "density-fitted build is a full build every "// &
                                               "iteration, and the increment buys nothing")
      ! `--df` follows the basis's own AO space too, same as --rimp2 above
      ! (trc_scf_df.F90's df_jk_setup only ever touches the Cartesian
      ! d_c/gmat_c trc_scf_fock.F90's scf_fock_to_cart/scf_fock_to_sph fold at the boundary;
      ! it never reads b%spherical itself). `--cart` is still the explicit
      ! override.
      call r%cli%get("jkfit", sval, r%err)
      call app_resolve_basis(sval, r%jkfit_path, r%err)
      if (r%err%has_error()) call run_die(r, "--jkfit: "//r%err%get_message())
   end if
   ! Every --opt-* option is parsed inside `if (r%opt) then` below, so one
   ! given without --opt itself would otherwise do nothing silently --
   ! refused here instead, before that block, so a command line that sets
   ! one always means what it says.
   if (.not. r%opt) then
      block
         character(len=*), parameter :: opt_options(*) = [character(len=18) :: &
            "opt-coords", "opt-guess", "opt-maxiter", "opt-gtol", "opt-target", "opt-saddle-method", &
            "opt-connect", "opt-algorithm", "opt-init-hessian", "opt-hessian-update", "opt-max-updates", &
            "opt-zero-modes", "opt-soft-modes", "opt-max-step", "opt-linesearch", "opt-scalestep", &
            "opt-lbfgs-memory", "opt-etol", "opt-print-level"]
         integer :: k
         do k = 1, size(opt_options)
            if (r%cli%is_set(trim(opt_options(k)))) call run_die(r, "--"//trim(opt_options(k))//" needs --opt")
         end do
      end block
   end if
   ! Validated LAST among the feature flags above: opt_capability_check
   ! reads r%func/r%rimp2/r%dh/r%pcm, every one of which must already be
   ! resolved (not just r%cli%is_set) for the check to see what the run
   ! will actually do -- a PCM run that reached DL-FIND with this check
   ! run too early crashed with `error stop` instead of this message
   ! (this is exactly why opt_capability_check exists: DL-FIND itself
   ! has no graceful way to decline a run it cannot do).
   if (r%opt) then
      if (.not. trc_dlfind_available()) call run_die(r, "--opt needs libdlfind: this terco was built with "// &
                                                  "-DTERCO_ENABLE_DLFIND=OFF (the default). Reconfigure "// &
                                                  "with -DTERCO_ENABLE_DLFIND=ON, or under fpm opt in as "// &
                                                  "docs/sphinx/install.md (fpm) shows.")
      if (r%nranks > 1) call run_die(r, "--opt is single-rank only for now (DL-FIND itself is serial; it is "// &
                                   "driven from the CLI, never run collectively)")
      if (len(r%restart) > 0) call run_die(r, "--opt cannot start from --restart: restart loads one SCF "// &
                                       "result, and --opt needs to move the geometry and build a new "// &
                                       "one at every step")
      opt_refusal = run_opt_capability_check(r)
      if (len(opt_refusal) > 0) call run_die(r, opt_refusal)
      call r%cli%get("opt-coords", sval, r%err)
      r%opt_coords_arg = run_to_lower_alloc(trim(sval))
      select case (r%opt_coords_arg)
      case ("cartesian")
         r%opt_coords_kind = TRC_OPT_COORDS_CARTESIAN
      case ("hdlc")
         r%opt_coords_kind = TRC_OPT_COORDS_HDLC
      case ("hdlc-tc")
         r%opt_coords_kind = TRC_OPT_COORDS_HDLC_TC
      case ("dlc")
         r%opt_coords_kind = TRC_OPT_COORDS_DLC
      case ("dlc-tc")
         r%opt_coords_kind = TRC_OPT_COORDS_DLC_TC
      case default
         call run_die(r, "--opt-coords must be cartesian, hdlc, hdlc-tc, dlc or dlc-tc, got '"//r%opt_coords_arg//"'")
      end select
      call r%cli%get("opt-guess", sval, r%err)
      r%opt_guess_arg = run_to_lower_alloc(trim(sval))
      select case (r%opt_guess_arg)
      case ("density")
         r%opt_guess_kind = TRC_OPT_GUESS_DENSITY
      case ("projected")
         r%opt_guess_kind = TRC_OPT_GUESS_PROJECTED
      case default
         call run_die(r, "--opt-guess must be density or projected, got '"//r%opt_guess_arg//"'")
      end select
      call r%cli%get("opt-maxiter", r%opt_maxiter, r%err)
      call run_check(r, "--opt-maxiter")
      if (r%opt_maxiter < 1) call run_die(r, "--opt-maxiter must be at least 1")
      call r%cli%get("opt-gtol", r%opt_gtol, r%err)
      call run_check(r, "--opt-gtol")
      if (r%opt_gtol <= 0.0_dp) call run_die(r, "--opt-gtol must be positive")

      ! ---- target, saddle method, connect -------------------------------
      call r%cli%get("opt-target", sval, r%err)
      r%opt_target_arg = run_to_lower_alloc(trim(sval))
      select case (r%opt_target_arg)
      case ("minimum")
         r%opt_target_kind = TRC_OPT_TARGET_MINIMUM
      case ("saddle")
         r%opt_target_kind = TRC_OPT_TARGET_SADDLE
      case default
         call run_die(r, "--opt-target must be minimum or saddle, got '"//r%opt_target_arg//"'")
      end select
      r%opt_connect = r%cli%is_set("opt-connect")
      if (r%opt_target_kind == TRC_OPT_TARGET_MINIMUM) then
         if (r%cli%is_set("opt-saddle-method")) call run_die(r, "--opt-saddle-method needs --opt-target saddle")
         if (r%opt_connect) call run_die(r, "--opt-connect needs --opt-target saddle")
         if (r%cli%is_set("opt-algorithm")) then
            call r%cli%get("opt-algorithm", sval, r%err)
            r%opt_algorithm_arg = run_to_lower_alloc(trim(sval))
            select case (r%opt_algorithm_arg)
            case ("sd")
               r%opt_algorithm_kind = TRC_OPT_ALG_SD
            case ("cg-auto")
               r%opt_algorithm_kind = TRC_OPT_ALG_CG_AUTO
            case ("cg")
               r%opt_algorithm_kind = TRC_OPT_ALG_CG
            case ("lbfgs")
               r%opt_algorithm_kind = TRC_OPT_ALG_LBFGS
            case ("prfo")
               ! DL-FIND's P-RFO is a transition-state search only: it
               ! always climbs its lowest Hessian mode (dlf_prfo_step,
               ! follow=0/tsmode=1, which the nzero soft-mode screen
               ! never excludes). On water/STO-3G that mode is a
               ! near-flat rotation, so it "converged" by luck on some
               ! BLAS kernel sets and cycled at max|g| ~1.2e-5 for 400
               ! steps on the AVX-512 ones.
               call run_die(r, "--opt-algorithm prfo is a saddle search, not a minimiser: DL-FIND's "// &
                        "P-RFO always climbs the lowest Hessian mode. Use --opt-algorithm nr for a "// &
                        "Hessian-based minimum, or --opt-target saddle --opt-saddle-method prfo for a "// &
                        "transition state")
            case ("nr")
               r%opt_algorithm_kind = TRC_OPT_ALG_NR
            case ("damped")
               r%opt_algorithm_kind = TRC_OPT_ALG_DAMPED
            case ("stochastic")
               r%opt_algorithm_kind = TRC_OPT_ALG_STOCHASTIC
            case ("genetic")
               r%opt_algorithm_kind = TRC_OPT_ALG_GENETIC
            case default
               call run_die(r, "--opt-algorithm must be sd, cg, cg-auto, lbfgs, nr, damped, stochastic "// &
                        "or genetic, got '"//r%opt_algorithm_arg//"'")
            end select
         else
            r%opt_algorithm_kind = TRC_OPT_ALG_LBFGS
         end if
         r%opt_is_global = (r%opt_algorithm_kind == TRC_OPT_ALG_STOCHASTIC .or. &
                            r%opt_algorithm_kind == TRC_OPT_ALG_GENETIC)
      else
         ! target = saddle: the saddle method fixes DL-FIND's own
         ! algorithm/coordinate family (cb_get_params) -- --opt-algorithm
         ! is refused rather than silently ignored, so a command line
         ! that sets both never means something different from what it
         ! says.
         if (r%cli%is_set("opt-algorithm")) call run_die(r, "--opt-algorithm is not used with --opt-target "// &
                                                     "saddle: --opt-saddle-method (prfo or dimer) fixes "// &
                                                     "DL-FIND's own algorithm/coordinate family")
         call r%cli%get("opt-saddle-method", sval, r%err)
         r%opt_saddle_method_arg = run_to_lower_alloc(trim(sval))
         select case (r%opt_saddle_method_arg)
         case ("prfo")
            r%opt_saddle_method_kind = TRC_OPT_SADDLE_PRFO
         case ("dimer")
            r%opt_saddle_method_kind = TRC_OPT_SADDLE_DIMER
         case default
            call run_die(r, "--opt-saddle-method must be prfo or dimer, got '"//r%opt_saddle_method_arg//"'")
         end select
         ! --opt-connect with --opt-saddle-method prfo used to be refused
         ! here (a bad array copy inside libdlfind's own dlf_formstep.f90,
         ! confirmed with a debug build): cmake/modules/Findlibdlfind.cmake's
         ! pin now carries the fix (3c27977) -- see
         ! app/trc_dlfind_bridge.F90's own header for the detail.
         ! test/check_opt_connect.F90 runs connect with both methods.
      end if
      call run_parse_opt_global_options(r)

      ! ---- --opt-neb: nudged elastic band / climbing-image NEB -----------
      r%opt_neb = r%cli%is_set("opt-neb")
      if (r%opt_neb) then
         if (r%opt_target_kind == TRC_OPT_TARGET_SADDLE) then
            call run_die(r, "--opt-neb needs --opt-target minimum: the saddle point is this run's OWN "// &
                     "highest-energy image (--opt-neb-climb), not a separate --opt-target saddle search")
         end if
         if (any(r%opt_algorithm_kind == [TRC_OPT_ALG_NR, TRC_OPT_ALG_STOCHASTIC, &
                                          TRC_OPT_ALG_GENETIC])) then
            call run_die(r, "--opt-neb needs a Hessian-free, non-global --opt-algorithm (sd, cg, cg-auto, "// &
                     "lbfgs or damped), got '"//r%opt_algorithm_arg//"'")
         end if
         call r%cli%get("opt-neb", r%opt_neb_endpoint_path, r%err)
         block
            integer :: natm2
            integer, allocatable :: z2(:)
            real(dp), allocatable :: xyz2(:, :)
            character(len=:), allocatable :: title2
            call app_read_xyz(r%opt_neb_endpoint_path, natm2, z2, xyz2, title2, r%err)
            if (r%err%has_error()) call run_die(r, "--opt-neb: "//r%err%get_message())
            call run_check_neb_endpoint(r%natm, r%z, z2, natm2, r%err)
            if (r%err%has_error()) call run_die(r, r%err%get_message())
            r%opt_neb_product_xyz = xyz2
         end block
         if (r%cli%is_set("opt-neb-images")) then
            call r%cli%get("opt-neb-images", r%opt_neb_images, r%err)
            call run_check(r, "--opt-neb-images")
            if (r%opt_neb_images < 3) call run_die(r, "--opt-neb-images must be at least 3 -- DL-FIND's own "// &
                     "minimum (dlf_neb.f90: 'More than 2 images have to be used in NEB')")
         end if
         if (r%cli%is_set("opt-neb-spring")) then
            call r%cli%get("opt-neb-spring", r%opt_neb_spring, r%err)
            call run_check(r, "--opt-neb-spring")
            if (r%opt_neb_spring <= 0.0_dp) call run_die(r, "--opt-neb-spring must be positive")
         end if
         r%opt_neb_climb = r%cli%is_set("opt-neb-climb")
         call r%cli%get("opt-neb-endpoints", sval, r%err)
         r%opt_neb_endpoints_arg = run_to_lower_alloc(trim(sval))
         select case (r%opt_neb_endpoints_arg)
         case ("free")
            r%opt_neb_endpoints_kind = TRC_OPT_NEB_FREE
         case ("perpendicular")
            r%opt_neb_endpoints_kind = TRC_OPT_NEB_PERP
         case ("frozen")
            r%opt_neb_endpoints_kind = TRC_OPT_NEB_FROZEN
         case default
            call run_die(r, "--opt-neb-endpoints must be free, perpendicular or frozen, got '"// &
                     r%opt_neb_endpoints_arg//"'")
         end select
         if (r%cli%is_set("opt-neb-via")) then
            call r%cli%get("opt-neb-via", r%opt_neb_via_path, r%err)
            block
               integer :: n_via
               call run_read_xyz_frames(r%opt_neb_via_path, r%natm, r%z, n_via, r%opt_neb_via_xyz, r%err)
               if (r%err%has_error()) call run_die(r, r%err%get_message())
            end block
         end if
      else if (r%cli%is_set("opt-neb-images") .or. r%cli%is_set("opt-neb-spring") .or. &
              r%cli%is_set("opt-neb-climb") .or. r%cli%is_set("opt-neb-endpoints") .or. &
              r%cli%is_set("opt-neb-via")) then
         call run_die(r, "--opt-neb-images/--opt-neb-spring/--opt-neb-climb/--opt-neb-endpoints/--opt-neb-via "// &
                  "need --opt-neb (the product endpoint)")
      end if

      ! ---- Hessian handling (meaningful for prfo/nr; harmless, DL-FIND
      ! simply ignores them, for every other algorithm) -------------------
      call r%cli%get("opt-init-hessian", sval, r%err)
      r%opt_init_hessian_arg = run_to_lower_alloc(trim(sval))
      select case (r%opt_init_hessian_arg)
      case ("terco")
         r%opt_hessian_source_kind = TRC_OPT_HESS_TERCO
      case ("dlfind")
         r%opt_hessian_source_kind = TRC_OPT_HESS_DLFIND
      case default
         call run_die(r, "--opt-init-hessian must be terco or dlfind, got '"//r%opt_init_hessian_arg//"'")
      end select
      ! What trc_run_hessian refuses, cb_get_hessian would turn into a silent
      ! fall-back to DL-FIND's own FD Hessian: refuse up front instead.
      if (r%tddft .and. r%opt_hessian_source_kind == TRC_OPT_HESS_TERCO .and. &
          ((r%opt_target_kind == TRC_OPT_TARGET_SADDLE .and. r%opt_saddle_method_kind == TRC_OPT_SADDLE_PRFO) .or. &
           r%opt_algorithm_kind == TRC_OPT_ALG_NR)) then
         call run_die(r, "--opt with --tddft: terco's own FD Hessian (--opt-init-hessian terco) has no excited-state "// &
                  "gradient to difference; pass --opt-init-hessian dlfind for a P-RFO or NR search")
      end if
      if (r%cc .and. r%opt_hessian_source_kind == TRC_OPT_HESS_TERCO .and. &
          ((r%opt_target_kind == TRC_OPT_TARGET_SADDLE .and. r%opt_saddle_method_kind == TRC_OPT_SADDLE_PRFO) .or. &
           r%opt_algorithm_kind == TRC_OPT_ALG_NR)) then
         call run_die(r, "--opt with --riccsd: terco's own FD Hessian (--opt-init-hessian terco) is not implemented "// &
                  "for RI-CCSD; pass --opt-init-hessian dlfind for a P-RFO or NR search")
      end if
      if (r%cli%is_set("opt-hessian-update")) then
         call r%cli%get("opt-hessian-update", sval, r%err)
         r%opt_hessian_update_arg = run_to_lower_alloc(trim(sval))
         select case (r%opt_hessian_update_arg)
         case ("none")
            r%opt_hessian_update_kind = TRC_OPT_HUPD_NONE
         case ("powell")
            r%opt_hessian_update_kind = TRC_OPT_HUPD_POWELL
         case ("bofill")
            r%opt_hessian_update_kind = TRC_OPT_HUPD_BOFILL
         case ("bfgs")
            r%opt_hessian_update_kind = TRC_OPT_HUPD_BFGS
         case default
            call run_die(r, "--opt-hessian-update must be none, powell, bofill or bfgs, got '"// &
                     r%opt_hessian_update_arg//"'")
         end select
      end if
      if (r%cli%is_set("opt-max-updates")) then
         call r%cli%get("opt-max-updates", r%opt_max_updates, r%err)
         call run_check(r, "--opt-max-updates")
         ! 0 is accepted by DL-FIND itself (dlf_formstep.f90's own
         ! iupd>=maxupd test, iupd starting at 0): it recomputes the
         ! Hessian fresh every step rather than ever updating it, not a
         ! degenerate "no Hessian" case.
         if (r%opt_max_updates < 0) call run_die(r, "--opt-max-updates must be at least 0")
      end if
      if (r%cli%is_set("opt-zero-modes")) then
         call r%cli%get("opt-zero-modes", r%opt_zero_modes, r%err)
         call run_check(r, "--opt-zero-modes")
         if (r%opt_zero_modes < 0 .or. r%opt_zero_modes > 3*r%natm) then
            call run_die(r, "--opt-zero-modes must be between 0 and 3*natm ("//to_string(3*r%natm)// &
                     "), got "//to_string(r%opt_zero_modes))
         end if
      end if
      if (r%cli%is_set("opt-soft-modes")) then
         call r%cli%get("opt-soft-modes", r%opt_soft_modes, r%err)
         call run_check(r, "--opt-soft-modes")
         if (r%opt_soft_modes <= 0.0_dp) call run_die(r, "--opt-soft-modes must be positive")
      end if

      ! --opt-init-hessian/--opt-hessian-update/--opt-max-updates:
      ! meaningful only for P-RFO or NR (cb_get_params' own
      ! is_prfo_or_nr branch; DL-FIND never reads inithessian/update/
      ! maxupd for any other algorithm) -- refused rather than silently
      ! ignored, so a command line that sets one means what it says.
      opt_hessian_relevant = (r%opt_target_kind == TRC_OPT_TARGET_SADDLE .and. &
                              r%opt_saddle_method_kind == TRC_OPT_SADDLE_PRFO) .or. &
                             (r%opt_target_kind == TRC_OPT_TARGET_MINIMUM .and. &
                              r%opt_algorithm_kind == TRC_OPT_ALG_NR)
      if (.not. opt_hessian_relevant) then
         if (r%cli%is_set("opt-init-hessian")) call run_die(r, "--opt-init-hessian needs --opt-algorithm nr "// &
                  "or --opt-target saddle --opt-saddle-method prfo")
         if (r%cli%is_set("opt-hessian-update")) call run_die(r, "--opt-hessian-update needs --opt-algorithm "// &
                  "nr or --opt-target saddle --opt-saddle-method prfo")
         if (r%cli%is_set("opt-max-updates")) call run_die(r, "--opt-max-updates needs --opt-algorithm nr "// &
                  "or --opt-target saddle --opt-saddle-method prfo")
      end if

      ! --opt-zero-modes/--opt-soft-modes: meaningful for P-RFO, NR or
      ! the dimer method (cb_get_params' own nzero/soft handling) --
      ! refused the same way for every algorithm that never reads them.
      opt_zero_soft_relevant = (r%opt_target_kind == TRC_OPT_TARGET_SADDLE) .or. &
                               (r%opt_target_kind == TRC_OPT_TARGET_MINIMUM .and. &
                                r%opt_algorithm_kind == TRC_OPT_ALG_NR)
      if (.not. opt_zero_soft_relevant) then
         if (r%cli%is_set("opt-zero-modes")) call run_die(r, "--opt-zero-modes needs --opt-algorithm nr "// &
                  "or --opt-target saddle")
         if (r%cli%is_set("opt-soft-modes")) call run_die(r, "--opt-soft-modes needs --opt-algorithm nr "// &
                  "or --opt-target saddle")
      end if

      ! A single atom has no internal degrees of freedom: P-RFO/NR/the
      ! dimer method in Cartesian coordinates default nzero to 6 (5 if
      ! linear, never reached with one atom), which already exceeds
      ! nvar=3 before any eigenvector-following step could even be
      ! attempted -- refused here rather than left to DL-FIND, which has
      ! no graceful way to decline a run it cannot do.
      if (r%natm == 1 .and. r%opt_coords_kind == TRC_OPT_COORDS_CARTESIAN .and. opt_zero_soft_relevant) then
         call run_die(r, "--opt-algorithm nr and --opt-target saddle need more than one atom in Cartesian "// &
                  "coordinates: a single atom has no internal degrees of freedom to search over")
      end if
      if (r%cli%is_set("opt-zero-modes") .and. r%opt_zero_modes > 3*r%natm - 1) then
         call run_die(r, "--opt-zero-modes "//to_string(r%opt_zero_modes)//" leaves fewer than one true "// &
                  "degree of freedom for a "//to_string(r%natm)//"-atom molecule (3*natm = "// &
                  to_string(3*r%natm)//")")
      end if

      ! ---- step/trust controls -------------------------------------------
      if (r%cli%is_set("opt-max-step")) then
         call r%cli%get("opt-max-step", r%opt_max_step, r%err)
         call run_check(r, "--opt-max-step")
         if (r%opt_max_step <= 0.0_dp) call run_die(r, "--opt-max-step must be positive")
      end if
      call r%cli%get("opt-linesearch", sval, r%err)
      r%opt_linesearch_arg = run_to_lower_alloc(trim(sval))
      select case (r%opt_linesearch_arg)
      case ("auto")
         r%opt_linesearch_kind = TRC_OPT_LINE_AUTO
      case ("scaling")
         r%opt_linesearch_kind = TRC_OPT_LINE_SCALING
      case ("energy-trust")
         r%opt_linesearch_kind = TRC_OPT_LINE_ENERGY_TRUST
      case ("gradient-trust")
         r%opt_linesearch_kind = TRC_OPT_LINE_GRADIENT_TRUST
      case default
         call run_die(r, "--opt-linesearch must be auto, scaling, energy-trust or gradient-trust, got '"// &
                  r%opt_linesearch_arg//"'")
      end select
      if (r%cli%is_set("opt-scalestep")) then
         call r%cli%get("opt-scalestep", r%opt_scalestep, r%err)
         call run_check(r, "--opt-scalestep")
         if (r%opt_scalestep <= 0.0_dp) call run_die(r, "--opt-scalestep must be positive")
      end if
      if (r%cli%is_set("opt-lbfgs-memory")) then
         call r%cli%get("opt-lbfgs-memory", r%opt_lbfgs_memory, r%err)
         call run_check(r, "--opt-lbfgs-memory")
         if (r%opt_lbfgs_memory < 1) call run_die(r, "--opt-lbfgs-memory must be at least 1")
      end if
      if (r%cli%is_set("opt-etol")) then
         call r%cli%get("opt-etol", r%opt_etol, r%err)
         call run_check(r, "--opt-etol")
         if (r%opt_etol <= 0.0_dp) call run_die(r, "--opt-etol must be positive")
      end if
      if (r%cli%is_set("opt-print-level")) then
         call r%cli%get("opt-print-level", r%opt_print_level, r%err)
         call run_check(r, "--opt-print-level")
         if (all(r%opt_print_level /= [0, 2, 4, 6])) call run_die(r, "--opt-print-level must be 0, 2, 4 or 6")
      end if

      ! ---- --opt-frozen: atoms = -1 in the residue/spec block -------------
      if (r%cli%is_set("opt-frozen")) then
         if (r%opt_coords_kind == TRC_OPT_COORDS_DLC .or. r%opt_coords_kind == TRC_OPT_COORDS_DLC_TC) then
            call run_die(r, "--opt-frozen is refused together with --opt-coords dlc/dlc-tc: DL-FIND itself "// &
                     "rejects a frozen atom in pure internals (dlf_coords.f90: 'Frozen atoms are not "// &
                     "pure internals')")
         end if
         call r%cli%get("opt-frozen", r%opt_frozen_arg, r%err)
         call run_parse_frozen_list(r%opt_frozen_arg, r%natm, r%opt_frozen_atoms, r%err)
         if (r%err%has_error()) call run_die(r, r%err%get_message())
      end if

      ! ---- --opt-constrain: internal-coordinate constraints ---------------
      if (r%cli%is_set("opt-constrain")) then
         if (r%opt_coords_kind == TRC_OPT_COORDS_CARTESIAN) then
            call run_die(r, "--opt-constrain needs --opt-coords hdlc, hdlc-tc, dlc or dlc-tc: DL-FIND's own "// &
                     "internal-coordinate machinery is what enforces a constraint; Cartesian coordinates "// &
                     "would just ignore it")
         end if
         call r%cli%get("opt-constrain", r%opt_constrain_arg, r%err)
         call run_parse_constraints(r%opt_constrain_arg, r%natm, r%opt_cons_kind, r%opt_cons_a, r%opt_cons_b, &
                                r%opt_cons_c, r%opt_cons_d, r%err)
         if (r%err%has_error()) call run_die(r, r%err%get_message())
         if ((r%opt_coords_kind == TRC_OPT_COORDS_DLC .or. r%opt_coords_kind == TRC_OPT_COORDS_DLC_TC) .and. &
             any(r%opt_cons_kind == TRC_OPT_CONS_CARTESIAN)) then
            call run_die(r, "--opt-constrain 'cartesian': needs --opt-coords hdlc or hdlc-tc -- DL-FIND's own "// &
                     "DLC cannot constrain a Cartesian component (dlf_hdlc_interface.f90: 'no Cartesian "// &
                     "components can be constrained with DLC')")
         end if
      end if

   end if
   r%json = ""
   if (r%cli%is_set("json")) call r%cli%get("json", r%json, r%err)
   r%save_scf = ""
   if (r%cli%is_set("save-scf")) call r%cli%get("save-scf", r%save_scf, r%err)
   r%restart = ""
   if (r%cli%is_set("restart")) call r%cli%get("restart", r%restart, r%err)

   ! SAP's fitted atomic potentials ship as a basis-format file; find it the
   ! way a basis is found, unless the caller has already said where it is.
   if (guess_kind == TRC_GUESS_SAP) then
      block
         character(len=1024) :: e
         integer :: n, s
         call get_environment_variable("TRC_SAP_BASIS", e, n, s)
         if (s /= 0 .or. n == 0) then
            call app_resolve_basis("sap_helfem_large", sval, r%err)
            if (r%err%has_error()) call run_die(r, "--guess sap needs its fitted potentials: "//r%err%get_message())
            call app_set_env("TRC_SAP_BASIS", sval)
         end if
      end block
   end if

   ! minao's own minimal-ANO basis ships the same way SAP's fitted
   ! potentials do: found like a basis unless the caller has already set
   ! TRC_MINAO_BASIS.
   if (guess_kind == TRC_GUESS_MINAO) then
      block
         character(len=1024) :: e
         integer :: n, s
         call get_environment_variable("TRC_MINAO_BASIS", e, n, s)
         if (s /= 0 .or. n == 0) then
            call app_resolve_basis("minao", sval, r%err)
            if (r%err%has_error()) call run_die(r, "--guess minao needs its basis: "//r%err%get_message())
            call app_set_env("TRC_MINAO_BASIS", sval)
         end if
      end block
   end if

   ! The Hirshfeld free atoms ship next to the basis sets too: without this
   ! the library falls back to a path relative to the working directory,
   ! which only exists inside the test tree.
   if (r%want_hirshfeld .or. r%fukui == "hirshfeld") then
      block
         character(len=1024) :: e
         integer :: n, s
         call get_environment_variable("TRC_HIRSHFELD_DATA", e, n, s)
         if (s /= 0 .or. n == 0) then
            call app_resolve_basis("hirshfeld_proatoms", sval, r%err)
            if (r%err%has_error()) call run_die(r, "Hirshfeld charges need the free-atom table: "//r%err%get_message())
            call app_set_env("TRC_HIRSHFELD_DATA", sval)
         end if
      end block
   end if

   if (r%rank0) call run_banner(r)

   ! ---- the calculation -------------------------------------------------
   ! One process, one device: the first, or (more than one rank) this
   ! rank's own, by NODE-LOCAL rank -- the same split trc_build_comm does
   ! inside the library, done here too because device binding must happen
   ! before anything reaches the device, and the guess the library builds
   ! starts doing that before it gets to call trc_build_comm itself. A host
   ! build has nothing to bind either way. When trc_bind_device_env above
   ! already bound this device before MPI_Init, this picks the same one and
   ! changes nothing.
   if (r%nranks > 1) then
      block
         type(comm_t) :: node_comm
         node_comm = r%wcomm%split()
         dev = trc_bind_device(node_comm%rank())
         call node_comm%finalize()
      end block
   else
      dev = trc_bind_device(0)
   end if
   r%stage = "setup"
   st = trc_create(r%h)
   ! Every rank must make this call, with the same handle, before trc_run_scf
   ! -- trc_set_comm's own contract. One rank keeps today's path exactly:
   ! the context's fcomm defaults to -1 and is never touched.
   if (r%nranks > 1) call run_api(r, trc_set_comm(r%h, int(r%wcomm%fortran_handle(), c_int)))
   ! The SCF driver's own per-iteration table, basis/lindep/pcm lines and
   ! timing report (trc_scf_settings%verbose, "talk" in src/scf) are all
   ! gated by this one flag. `base_verbose` is today's rule (on unless
   ! --silent) and applies to every SCF a plain caller would recognise as
   ! "the" SCF/gradient/Hessian run -- a single point, --grad, --hessian/
   ! --freq's own reference SCF, DF, DFT, ... never quieted by --logger.
   ! `loop_verbose` is what --opt/--opt-neb/DL-FIND's own evaluations and
   ! the FD Hessian's displaced points are switched to instead, only for
   ! the duration of those two loops (below) -- on again at verbose/debug,
   ! same as mqc forcing its own logger down around a per-step QC call
   ! unless already at large_info+.
   base_verbose = merge(0_c_int, 1_c_int, r%cli%is_set("silent"))
   loop_verbose = merge(0_c_int, base_verbose, global_logger%log_level < verbose_level)
   call run_api(r, trc_set_verbose(r%h, base_verbose))
   call run_api(r, trc_set_molecule(r%h, int(r%natm, c_int), real(r%z, c_double), xyz, int(r%chrg, c_int), &
                                int(r%mult, c_int)))
   ! Always sent, so the request is explicit whatever a fresh context's default.
   if (r%sym_lenient .and. .not. r%sym_wanted) then
      sval = "off"   ! an on/auto request that falls back to C1: see run_symmetry_unsupported
   else
      sval = trim(r%symmetry)
   end if
   call run_api(r, trc_set_symmetry(r%h, app_c_string(sval), real(r%sym_tol, c_double)))
   if (r%sym_wanted) then
      if (allocated(r%irrep_nelec)) call run_api(r, trc_set_irrep_nelec(r%h, app_c_string(r%irrep_nelec)))
      if (r%cli%is_set("no-sym-skeleton")) call run_api(r, trc_set_symmetry_skeleton(r%h, 0_c_int))
      if (r%cli%is_set("sym-skeleton")) call run_api(r, trc_set_symmetry_skeleton(r%h, 1_c_int))
   end if
   call run_api(r, trc_set_force_cartesian(r%h, merge(1_c_int, 0_c_int, cart)))
   ! Before --basis: trc_set_ecp_json refuses once the orbital basis has
   ! loaded, the same ordering trc_set_elements already requires.
   if (len_trim(r%ecp_path) > 0) call run_api(r, trc_set_ecp_json(r%h, app_c_string(r%ecp_path)))
   ! A potential's orbitals are coefficients of the file's own contractions. The reader drops from a contraction what
   ! another shell spans, which changes no energy but does change those coefficients (trc_basis_json, `prune_block`).
   if (r%makefp) call app_set_env("TRC_PRUNE_PRIMITIVES", "0")
   call run_api(r, trc_set_basis_json(r%h, app_c_string(r%basis_path)))
   if (r%polar) then
      ! The response is Cartesian-only (trc_cphf/trc_cpks know nothing of the spherical AO count). Known once the basis
      ! is loaded, still before any SCF, so it is an input refusal.
      call run_api(r, trc_is_spherical(r%h, r%sph))
      r%stage = "input"
      if (r%sph /= 0) call run_die(r, "--polarizability: the response is Cartesian-only and this basis is spherical; "// &
                                   "add --cart", RUN_CODE_UNSUPPORTED)
      r%stage = "setup"
   end if
   if (r%rimp2 .or. r%cc) call run_api(r, trc_set_aux_json(r%h, app_c_string(r%aux_path)))
   if (r%df) then
      call run_api(r, trc_set_jkfit_json(r%h, app_c_string(r%jkfit_path)))
      call run_api(r, trc_set_df(r%h, 1_c_int))
   end if
   call run_api(r, trc_set_method(r%h, app_c_string(r%func), int(r%grid, c_int)))
   call run_api(r, trc_set_nlc_grid(r%h, int(r%nlc_grid, c_int)))
   if (.not. r%grad_grid_response) call run_api(r, trc_set_gradient_grid_response(r%h, 0_c_int))
   if (len(r%pcm) > 0) call run_api(r, trc_set_pcm(r%h, app_c_string(r%pcm), real(r%eps, c_double), 0_c_int, 0.0_c_double))
   call run_api(r, trc_set_convergence(r%h, real(r%econv, c_double), real(r%gconv, c_double), int(maxiter, c_int), &
                                   int(r%ndiis, c_int)))
   ! The convergence aids, only when asked for: otherwise the library's own
   ! defaults (by-spin damping, no ADIIS, a 1 Eh shift before DIIS) stand.
   if (r%cli%is_set("level-shift")) call run_api(r, trc_set_level_shift(r%h, real(r%level_shift, c_double)))
   if (r%accel_set) call run_api(r, trc_set_scf_accel(r%h, merge(1_c_int, 0_c_int, r%adiis), &
                                                  int(r%ndamp, c_int), real(r%damp, c_double), &
                                                  real(r%diis_start, c_double)))
   if (r%soscf) call run_api(r, trc_set_soscf(r%h, 1_c_int, real(r%soscf_start, c_double)))
   if (r%gdm) call run_api(r, trc_set_gdm(r%h, 1_c_int, real(r%gdm_start, c_double), &
                                          real(r%gdm_max_rotation, c_double)))
   if (r%mom .or. r%level_shift_until > 0.0_dp) then
      call run_api(r, trc_set_scf_stabilise(r%h, merge(1_c_int, 0_c_int, r%mom), &
                                            real(r%level_shift_until, c_double)))
   end if
   call run_api(r, trc_set_screening(r%h, real(r%thresh, c_double)))
   if (r%lindep >= 0.0_dp) call run_api(r, trc_set_lindep(r%h, real(r%lindep, c_double)))
   ! Only when a flag says so: unset, the library's default (on) stands and
   ! is not "asked for", so a --df run gets an info line, not a warning.
   if (r%cli%is_set("incremental")) call run_api(r, trc_set_incremental(r%h, 1_c_int))
   if (r%cli%is_set("no-incremental")) call run_api(r, trc_set_incremental(r%h, 0_c_int))
   call run_api(r, trc_set_guess(r%h, int(guess_kind, c_int), c_null_ptr, 1_c_int))
   if (r%rimp2 .or. r%cc) then
      ! The three-index tensor (mu nu|P) is nao^2 per auxiliary function and
      ! is held one block of them at a time; the library's own default is
      ! one block of all of them, which at a thousand functions and a
      ! cc-pVDZ-RIFIT basis is 30 GB. 2 GB a block leaves the device for the
      ! transformed tensor, which is the one RI-MP2 cannot split.
      if (r%cli%is_set("aux-block")) then
         call r%cli%get("aux-block", aux_block, r%err)
         call run_check(r, "--aux-block")
         if (aux_block < 1) call run_die(r, "--aux-block must be at least 1")
      else
         call run_api(r, trc_nao(r%h, r%nao))
         aux_block = int(max(16.0_dp, min(real(huge(1), dp), 2.0e9_dp/(8.0_dp*real(r%nao, dp)**2))))
      end if
      if (r%rimp2) call run_api(r, trc_set_rimp2(r%h, int(nfrozen, c_int), int(aux_block, c_int)))
      if (r%cc) call run_cc_configure(r, nfrozen, aux_block)
      ! Before any SCF: the references and basis ceilings the RI-CCSD gradient does not take are known now.
      if (r%cc .and. (r%grad .or. r%opt)) call run_api(r, trc_check_rccsd_gradient(r%h))
   end if
   if (r%makefp) then
      call run_makefp_configure(r)
      ! What the basis and the electron count refuse (l above f, an ECP, the memory), before the SCF
      r%stage = "input"
      call run_api(r, trc_check_makefp(r%h))
      r%stage = "setup"
   end if
   if (r%tddft) then
      call run_tddft_configure(r)
      ! Before any SCF: an f basis, a spin the reference does not have and the gradient's own limits are known now.
      call run_api(r, trc_check_tddft(r%h, merge(1_c_int, 0_c_int, r%grad .or. r%opt)))
   end if

   ! As --tddft's check: an unrestricted spin state, --df, a core potential and the functional are known now.
   call run_coupling_check(r)

   if (r%ir) then
      ! What the IR and Raman derivatives refuse, before any SCF is paid for.
      r%stage = "input"
      if (r%rimp2 .or. r%cc) call run_die(r, "--ir/--raman: RI-MP2, double-hybrid and RI-CCSD derivatives are not "// &
                                          "implemented (HF, LDA, GGA and global hybrids only)", RUN_CODE_UNSUPPORTED)
      if (trc_check_field_derivatives(r%h, merge(1_c_int, 0_c_int, r%raman)) /= TRC_OK) then
         call run_die(r, trim(merge("--raman", "--ir   ", r%raman))//": "//run_library_message(r), RUN_CODE_UNSUPPORTED)
      end if
   end if

   if (r%nmr) then
      ! Before any SCF: the basis, an ECP and the functional's kind are known now.
      r%stage = "input"
      st = trc_check_nmr(r%h)
      if (st /= TRC_OK) call run_api(r, st)
      r%stage = "setup"
   end if

   r%stage = merge("optimization", "scf         ", r%opt)
   if (r%opt) then
      allocate (opt_residues(r%natm))
      if (r%opt_coords_kind == TRC_OPT_COORDS_HDLC .or. r%opt_coords_kind == TRC_OPT_COORDS_HDLC_TC) then
         call run_build_opt_residues(r%natm, r%z, xyz, opt_residues, r%err)
         if (r%err%has_error()) call run_die(r, r%err%get_message())
      else
         opt_residues = 1   ! cartesian/dlc/dlc-tc: trc_dlfind_bridge's own driver needs no real partition
      end if
      ! --opt-constrain: a constraint that crosses an HDLC residue
      ! boundary, or touches a --opt-frozen atom, reaches DL-FIND's own
      ! assign_cons and dies there with "crosses residue boundary" ->
      ! hdlc_errflag('stop') -> dlf_fail -> error stop -- caught here,
      ! against the SAME residue partition cb_get_params hands DL-FIND
      ! (opt_residues, computed just above, BEFORE the frozen overwrite
      ! below turns every frozen atom's own real residue number into -1
      ! and would make this check see every pair of frozen atoms as
      ! "different residues" even when they share one).
      if (allocated(r%opt_cons_kind)) call run_check_opt_constrain_residues(r, opt_residues)
      ! --opt-frozen: -1 in the SAME spec slot residues already occupy
      ! (app/trc_dlfind_bridge.F90's own cb_get_params copies spec(1:natm)
      ! straight from this array, no translation) -- validated against
      ! pure DLC/DLC-TC before this point (app/main.F90's own --opt-frozen
      ! block, above).
      if (allocated(r%opt_frozen_atoms)) opt_residues(r%opt_frozen_atoms) = -1
      r%opt_is_linear = run_opt_geometry_is_linear(r%natm, r%z, xyz, herr)
      if (herr%has_error()) call run_die(r, "--opt: "//herr%get_message())

      opt_opts%coords_kind = r%opt_coords_kind
      opt_opts%guess_kind = r%opt_guess_kind
      opt_opts%fallback_guess_kind = int(guess_kind, c_int)
      opt_opts%maxiter = r%opt_maxiter
      opt_opts%gtol = r%opt_gtol
      ! --rimp2 or a double hybrid (r%rimp2 covers both): every step's
      ! energy and gradient are the correlated total's, not the SCF's.
      opt_opts%rimp2 = r%rimp2
      ! --riccsd, --riccsd-t: likewise, with the settings run_cc_configure gave the handle.
      opt_opts%rccsd = r%cc
      ! --tddft: every step's energy and gradient are those of the root --tddft-root.
      opt_opts%tddft = r%tddft
      opt_opts%tddft_gap_warn = r%tddft_gap_warn
      opt_opts%tddft_strict = r%tddft_strict
      opt_opts%algorithm = r%opt_algorithm_kind
      opt_opts%target_kind = r%opt_target_kind
      opt_opts%saddle_method = r%opt_saddle_method_kind
      opt_opts%connect = r%opt_connect
      opt_opts%is_linear = r%opt_is_linear
      opt_opts%hessian_source = r%opt_hessian_source_kind
      opt_opts%hessian_update = r%opt_hessian_update_kind
      opt_opts%max_updates = r%opt_max_updates
      opt_opts%zero_modes = r%opt_zero_modes
      opt_opts%soft_modes = r%opt_soft_modes
      opt_opts%max_step = r%opt_max_step
      opt_opts%linesearch = r%opt_linesearch_kind
      opt_opts%scalestep = r%opt_scalestep
      opt_opts%lbfgs_memory = r%opt_lbfgs_memory
      opt_opts%etol = r%opt_etol
      opt_opts%print_level = r%opt_print_level

      ! --opt-neb
      opt_opts%neb = r%opt_neb
      if (r%opt_neb) then
         opt_opts%neb_images = r%opt_neb_images
         opt_opts%neb_spring = r%opt_neb_spring
         opt_opts%neb_climb = r%opt_neb_climb
         opt_opts%neb_endpoints = r%opt_neb_endpoints_kind
         opt_opts%neb_product = r%opt_neb_product_xyz
         if (allocated(r%opt_neb_via_xyz)) opt_opts%neb_via = r%opt_neb_via_xyz
      end if

      ! --opt-constrain: this module's own plain parallel arrays
      ! (run_t%opt_cons_kind's own comment for why) converted to
      ! trc_dlfind_bridge's trc_opt_constraint_t here, the one place in
      ! this executable that imports both.
      if (allocated(r%opt_cons_kind)) then
         block
            integer :: ic
            allocate (opt_opts%constraints(size(r%opt_cons_kind)))
            do ic = 1, size(r%opt_cons_kind)
               opt_opts%constraints(ic)%kind = r%opt_cons_kind(ic)
               opt_opts%constraints(ic)%a = r%opt_cons_a(ic)
               opt_opts%constraints(ic)%b = r%opt_cons_b(ic)
               opt_opts%constraints(ic)%c = r%opt_cons_c(ic)
               opt_opts%constraints(ic)%d = r%opt_cons_d(ic)
            end do
         end block
      end if

      ! --opt-algorithm stochastic/genetic (iopt 51/52): opt_opts%po_*
      ! stay at their sentinel defaults (DL-FIND's own inline values,
      ! trc_dlfind_bridge's own header) unless run_parse_opt_global_options
      ! validated one above, which it refuses together with any other
      ! --opt-algorithm, so these are always still at their r%-type
      ! sentinel (-1/-1.0/huge(0)) when opt_is_global is false.
      opt_opts%seed = r%opt_seed
      opt_opts%po_pop_size = r%opt_global_pop_size
      opt_opts%po_maxcycle = r%opt_global_maxcycle
      opt_opts%po_init_pop_size = r%opt_global_init_pop_size
      opt_opts%po_nsave = r%opt_global_nsave
      opt_opts%po_distribution = r%opt_global_distribution
      opt_opts%po_reset = r%opt_global_reset
      opt_opts%po_radius = r%opt_global_radius
      opt_opts%po_contraction = r%opt_global_contraction
      opt_opts%po_tolerance_r = r%opt_global_tolerance_r
      opt_opts%po_tolerance_g = r%opt_global_tolerance_g
      opt_opts%po_mutation_rate = r%opt_global_mutation_rate
      opt_opts%po_death_rate = r%opt_global_death_rate
      opt_opts%po_scalefac = r%opt_global_scalefac

      ! <geometry base>_opt.xyz/_traj.xyz's own path, and --json's (if
      ! given): trc_dlfind_optimize needs these BEFORE it runs, not after,
      ! because an unrecoverable mid-run SCF failure writes them from
      ! inside a DL-FIND callback (trc_dlfind_bridge%fail_eval) -- DL-FIND
      ! itself stops the process right after, so nothing after this call
      ! returns would ever get the chance.
      opt_base = r%geom
      if (len(opt_base) > 4) then
         if (run_to_lower_alloc(opt_base(len(opt_base) - 3:)) == ".xyz") opt_base = opt_base(1:len(opt_base) - 4)
      end if
      ! Written into the CURRENT WORKING DIRECTORY, not next to the input
      ! geometry: a directory part in r%geom (an absolute path, or one
      ! outside the CWD) must not steer these writes somewhere a test's
      ! own WORKING_DIRECTORY (ctest's convention, test/CMakeLists.txt)
      ! does not expect -- DL-FIND's own path*.xyz already go to the CWD
      ! (dl-find.f90), so this matches.
      opt_base_slash = scan(opt_base, "/", back=.true.)
      if (opt_base_slash > 0) opt_base = opt_base(opt_base_slash + 1:)
      opt_opts%opt_xyz_path = opt_base//"_opt.xyz"
      opt_opts%traj_xyz_path = opt_base//"_traj.xyz"
      opt_opts%json_path = r%json
      opt_opts%geometry_path = r%geom
      opt_opts%coords_name = r%opt_coords_arg
      opt_opts%guess_name = r%opt_guess_arg

      ! Quiet for the whole DL-FIND run (every evaluation inside it,
      ! --opt-neb included) and the reconvergence SCF right below, which
      ! is the SAME geometry/density DL-FIND's own last accepted step
      ! left behind -- not a fresh single point a plain caller asked for.
      ! Restored to base_verbose before `die` on a failed run, and before
      ! the --grad/--hessian/RI-MP2 reporting below, which DO behave like
      ! an ordinary caller's own run.
      call run_api(r, trc_set_verbose(r%h, loop_verbose))
      call trc_dlfind_optimize(r%h, r%natm, r%z, opt_residues, xyz, opt_opts, opt_res)
      if (opt_res%failed) then
         call run_api(r, trc_set_verbose(r%h, base_verbose))
         ! The optimiser wrote its own failure block into --json: keep it and add the error to it.
         r%json_prewritten = .true.
         call run_die(r, "--opt: "//opt_res%message, RUN_CODE_OPTIMIZATION_FAILED)
      end if

      r%opt_converged = opt_res%converged
      r%opt_steps = opt_res%steps
      r%opt_evals = opt_res%energy_evaluations
      r%opt_hess_evals = opt_res%hessian_evaluations
      r%opt_state_changes = opt_res%state_changes
      r%opt_gap_warnings = opt_res%gap_warnings
      r%opt_gmax = opt_res%final_gmax
      r%opt_grms = opt_res%final_grms
      r%opt_n_traj = opt_res%n_traj
      if (allocated(opt_res%traj_energy)) r%opt_traj_energy = opt_res%traj_energy
      r%opt_have_ts = opt_res%have_ts
      if (opt_res%have_ts) then
         r%opt_ts_energy = opt_res%ts_energy
         r%opt_ts_xyz = opt_res%ts_coords
         r%opt_ts_gmax = opt_res%ts_gmax
         r%opt_ts_converged = opt_res%ts_converged
      end if
      r%opt_have_min_plus = opt_res%have_minimum_plus
      if (opt_res%have_minimum_plus) then
         r%opt_min_plus_energy = opt_res%minimum_plus_energy
         r%opt_min_plus_xyz = opt_res%minimum_plus_coords
         r%opt_min_plus_gmax = opt_res%minimum_plus_gmax
         r%opt_min_plus_converged = opt_res%minimum_plus_converged
      end if
      r%opt_have_min_minus = opt_res%have_minimum_minus
      if (opt_res%have_minimum_minus) then
         r%opt_min_minus_energy = opt_res%minimum_minus_energy
         r%opt_min_minus_xyz = opt_res%minimum_minus_coords
         r%opt_min_minus_gmax = opt_res%minimum_minus_gmax
         r%opt_min_minus_converged = opt_res%minimum_minus_converged
      end if
      r%opt_neb_have = opt_res%have_neb
      if (opt_res%have_neb) then
         r%opt_neb_n_images = opt_res%neb_n_images
         r%opt_neb_image_energy = opt_res%neb_image_energy
         r%opt_neb_image_xyz = opt_res%neb_image_coords
         r%opt_neb_climb_image = opt_res%neb_climb_image
         r%opt_neb_scf_iters = opt_res%neb_scf_iterations_per_image
      end if
      xyz = opt_res%final_coords
      r%opt_final_xyz = xyz
      r%grad = .true.   ! so the existing --grad path below reports the final gradient too

      ! Re-converge the context at the reported final (ACCEPTED) geometry:
      ! cb_get_gradient calls trc_set_geometry/trc_run_scf for EVERY
      ! evaluation, including a rejected trial that happens after the last
      ! accepted step (e.g. --opt-maxiter stops the run right after one),
      ! so by the time api_dl_find returns, the context may be sitting at
      ! that later trial's geometry/SCF, not opt_res%final_coords's own.
      ! Every getter below must report exactly the geometry --opt writes
      ! out.
      call run_api(r, trc_set_geometry(r%h, reshape(real(xyz, c_double), [3*r%natm])))
      st = trc_run_scf(r%h)
      ! Back to today's rule for everything from here on: --grad above
      ! forced true already reports the final gradient at base_verbose
      ! (an ordinary trc_run_gradient call, never run inside DL-FIND's own
      ! loop), and so does --hessian/--opt-freq's own FD Hessian below,
      ! which sets loop_verbose again itself, only around trc_run_hessian.
      call run_api(r, trc_set_verbose(r%h, base_verbose))
   else if (len(r%restart) > 0) then
      st = trc_load_scf(r%h, app_c_string(r%restart))
   else
      st = trc_run_scf(r%h)
   end if
   if (st /= TRC_OK .and. st /= TRC_ERR_NOCONV) call run_api(r, st)
   if (st == TRC_ERR_NOCONV) call run_note_noconv(r)
   ! Rank 0 alone: every rank holds the same result.
   if (len(r%save_scf) > 0 .and. r%rank0) call run_api(r, trc_save_scf(r%h, app_c_string(r%save_scf)))
   call run_api(r, trc_nao(r%h, r%nao))
   call run_api(r, trc_is_spherical(r%h, r%sph))
   call run_api(r, trc_nspin(r%h, nspin))
   call run_api(r, trc_energy(r%h, r%etot))
   r%etot_total = r%etot
   call run_api(r, trc_energy_parts(r%h, r%enuc, r%eone, r%etwo, r%exc))
   call run_api(r, trc_converged(r%h, r%conv))
   call run_api(r, trc_iterations(r%h, r%niter))
   call run_frontier(r, nspin)
   call run_scf_record(r)
   if (r%conv /= 0) call run_properties(r)
   call run_symmetry_collect(r)
   call run_api(r, trc_pcm_energy(r%h, r%epcm, r%qpcm, r%npcm))
   r%eos = 0
   r%ess = 0
   ! The RI-MP2 energy is read only after --grad's gradient: on one rank
   ! trc_run_rimp2 defers the pair energies, and an RI-MP2 gradient
   ! computes them from its own amplitudes, so asking for them first would
   ! run the energy step for nothing (trc_run_rimp2's own header).
   r%stage = "rimp2"
   if (r%rimp2 .and. r%conv /= 0) call run_api(r, trc_run_rimp2(r%h))
   r%stage = "ccsd"
   if (r%cc .and. r%conv /= 0) call run_cc_execute(r)
   r%stage = "tddft"
   if (r%tddft .and. r%conv /= 0) call run_tddft_execute(r)
   ! After an RI-CCSD that did not converge trc_run_gradient would give the SCF's gradient, which is not what
   ! --riccsd --grad asked for: none is computed. After a (T) that failed there is no RI-CCSD(T) gradient either.
   r%stage = "gradient"
   if (r%grad .and. r%conv /= 0 .and. (.not. r%cc .or. (r%cc_converged .and. .not. r%cc_t_failed))) then
      ! trc_run_gradient's own refusals (an unrestricted RI-MP2 or
      ! double-hybrid reference, PCM) come
      ! back through `api`, which prints the library's own message and
      ! stops -- the same clear-refusal path every other unsupported
      ! combination in this CLI already takes. An LDA/GGA --func (global
      ! and range-separated hybrids and VV10 included) is NOT refused:
      ! trc_run_gradient builds the KS-DFT gradient at the SCF's own
      ! functional and grids, and with --df the fitted one.
      call r%grad_timer%start()
      call run_api(r, trc_run_gradient(r%h))
      allocate (gradbuf(3*r%natm), r%gradient(3, r%natm))
      call run_api(r, trc_gradient(r%h, gradbuf))
      call r%grad_timer%stop()   ! the result is on the host here, so the device is done
      r%gradient = reshape(real(gradbuf, dp), [3, r%natm])
      deallocate (gradbuf)
   else if (r%grad .and. r%conv /= 0 .and. r%rank0) then
      if (r%cc_converged) then
         call global_logger%warning("--grad: no gradient was computed, because the (T) failed")
      else
         call global_logger%warning("--grad: no gradient was computed, because the RI-CCSD did not converge")
      end if
   end if
   if (r%rimp2 .and. r%conv /= 0) then
      r%stage = "rimp2"
      call run_api(r, trc_rimp2_energy(r%h, r%eos, r%ess))
      ! The double hybrid's own weighted total comes from trc_energy
      ! itself (now that RI-MP2 has run, cx%rimp2_ok is set and its
      ! pt2_cos/pt2_css branch applies), not recomputed here from
      ! r%pt2_cos/r%pt2_css -- those stay around only to report the
      ! fractions themselves (write_json), never to duplicate the
      ! weighting trc_energy already does from the SAME table.
      if (r%dh) call run_api(r, trc_energy(r%h, r%etot_dh))
      call run_api(r, trc_energy(r%h, r%etot_total))
   end if
   if (r%makefp .and. r%conv /= 0) then
      ! Before --polarizability, which releases the SCF's integral engine this one reuses.
      r%stage = "makefp"
      call run_makefp_execute(r)
      if (r%rank0) call run_makefp_write(r)
   end if
   if (r%polar .and. r%conv /= 0) then
      ! The setups it refuses are refused at input (above); what is left comes back through `api`, like --grad's (a
      ! reference that is not aufbau). After the gradient and RI-MP2: it only reads the SCF.
      r%stage = "polarizability"
      allocate (alphabuf(size(r%alpha)))
      call run_api(r, trc_run_polarizability(r%h))
      call run_api(r, trc_polarizability(r%h, alphabuf))
      r%alpha = reshape(real(alphabuf, dp), [3, 3])
      r%polar_ran = .true.
      deallocate (alphabuf)
   end if
   if (r%coupling .and. r%conv /= 0) call run_coupling_execute(r)
   if (r%nmr .and. r%conv /= 0) then
      r%stage = "nmr"
      call run_nmr_execute(r)
   end if
   r%stage = "hessian"
   if (r%hessian .and. r%conv /= 0) then
      ! trc_run_hessian's own refusals (an RI-MP2/double-hybrid
      ! reference outside the RI-MP2 gradient's scope, --df outside its
      ! own scope, more than one rank) come back through `api`, exactly as
      ! --grad's do -- checked
      ! before any displacement, so a refused run costs nothing beyond
      ! the SCF this CLI already ran for --grad/the energy anyway.
      call run_api(r, trc_set_hessian_step(r%h, real(r%hess_step, c_double)))
      call run_api(r, trc_set_hessian_method(r%h, merge(TRC_HESSIAN_ANALYTIC, TRC_HESSIAN_FD, r%hess_method == "analytic")))
      ! Quiet for the 2*3*natm displaced SCFs only -- the reference SCF
      ! trc_run_hessian itself requires (this context's own, already run
      ! above at base_verbose, or at loop_verbose if --opt-freq's own
      ! reconvergence SCF is what left it converged) is never re-run here.
      ! Restored before `st` reaches `api`, which may die.
      ! The analytic one runs at most one more SCF and stays as talkative as the first.
      if (r%hess_method == "fd") call run_api(r, trc_set_verbose(r%h, loop_verbose))
      st = trc_run_hessian(r%h)
      call run_api(r, trc_set_verbose(r%h, base_verbose))
      call run_api(r, st)
      ndof = 3*r%natm
      allocate (hessbuf(ndof*ndof), r%hess(ndof, ndof))
      call run_api(r, trc_hessian(r%h, hessbuf))
      r%hess = reshape(real(hessbuf, dp), [ndof, ndof])
      deallocate (hessbuf)

      call run_build_masses(r%z, r%masses_kind, mass, herr)
      if (herr%has_error()) call run_die(r, "--masses: "//herr%get_message())
      call trc_vibrational_analysis(mass, xyz, r%hess, r%freq_cm1, r%redmass_amu, r%force_const, &
                                    displacement, r%is_linear, r%n_tr, herr)
      if (herr%has_error()) call run_die(r, "--hessian: vibrational analysis: "//herr%get_message())
      call trc_thermochemistry(mass, xyz, r%freq_cm1, real(r%etot_total, dp), r%sym_number, r%mult, r%thermo, herr, &
                               temperature_k=r%temperature_k, pressure_pa=r%pressure_atm*ATM_TO_PA)
      if (herr%has_error()) call run_die(r, "--hessian: thermochemistry: "//herr%get_message())
      r%hess_ok = .true.
   end if
   if (r%ir .and. r%hess_ok) then
      ! After the Hessian, which leaves the reference SCF converged tightly (the derivatives are first order in its
      ! error), and on the same modes.
      r%stage = "ir-raman"
      call run_api(r, trc_run_field_derivatives(r%h, merge(1_c_int, 0_c_int, r%raman)))
      allocate (derivbuf(9*r%natm))
      call run_api(r, trc_dipole_derivatives(r%h, derivbuf))
      call trc_vib_ir_intensities(reshape(real(derivbuf, dp), [3, 3*r%natm]), displacement, r%ir_km_mol, herr)
      deallocate (derivbuf)
      if (r%raman .and. .not. herr%has_error()) then
         allocate (derivbuf(18*r%natm), alphabuf(9))
         call run_api(r, trc_polarizability_derivatives(r%h, derivbuf))
         call trc_vib_raman_activities(reshape(real(derivbuf, dp), [6, 3*r%natm]), displacement, r%raman_a4_amu, &
                                       r%raman_depol, herr)
         call run_api(r, trc_polarizability(r%h, alphabuf))
         r%alpha = reshape(real(alphabuf, dp), [3, 3])
         deallocate (derivbuf, alphabuf)
      end if
      if (herr%has_error()) call run_die(r, "--ir/--raman: "//herr%get_message())
   end if

   r%stage = "analysis"
   if (r%want_hirshfeld .and. r%conv /= 0) then
      ! trc_hirshfeld_charges's own refusals (an element outside H-Kr) come
      ! back through `api`, same as --grad's/--hessian's.
      allocate (chargebuf(r%natm), r%hirshfeld_charges(r%natm))
      call run_api(r, trc_hirshfeld_charges(r%h, chargebuf))
      r%hirshfeld_charges = real(chargebuf, dp)
      deallocate (chargebuf)
   end if

   if (r%want_chelpg .and. r%conv /= 0) then
      ! trc_chelpg_charges's own refusals (a ghost, an element without a
      ! van der Waals radius) come back through `api` the same way.
      allocate (chargebuf(r%natm), r%chelpg_charges(r%natm))
      call run_api(r, trc_chelpg_charges(r%h, chargebuf))
      r%chelpg_charges = real(chargebuf, dp)
      deallocate (chargebuf)
   end if

   if (len(r%fukui) > 0 .and. r%conv /= 0) then
      ! trc_fukui_scheme's own refusals (a non-singlet neutral, an
      ! unconverged ion, an element outside H-Kr for hirshfeld, a ghost or an
      ! element without a radius for chelpg) come back through
      ! `api`, same as --charges's/--grad's/--hessian's. It runs two more
      ! SCFs on r%h (N+1, N-1) and restores the handle's charge,
      ! multiplicity and converged state before returning -- its own
      ! header -- so nothing here needs to save or restore anything.
      allocate (fplusbuf(r%natm), fminusbuf(r%natm), fzerobuf(r%natm))
      allocate (qnbuf(r%natm), qnp1buf(r%natm), qnm1buf(r%natm))
      allocate (r%fukui_f_plus(r%natm), r%fukui_f_minus(r%natm), r%fukui_f_zero(r%natm))
      allocate (r%fukui_q_n(r%natm), r%fukui_q_np1(r%natm), r%fukui_q_nm1(r%natm))
      call run_api(r, trc_fukui_scheme(r%h, r%fukui, fplusbuf, fminusbuf, fzerobuf, qnbuf, qnp1buf, qnm1buf))
      r%fukui_f_plus = real(fplusbuf, dp)
      r%fukui_f_minus = real(fminusbuf, dp)
      r%fukui_f_zero = real(fzerobuf, dp)
      r%fukui_q_n = real(qnbuf, dp)
      r%fukui_q_np1 = real(qnp1buf, dp)
      r%fukui_q_nm1 = real(qnm1buf, dp)
      deallocate (fplusbuf, fminusbuf, fzerobuf, qnbuf, qnp1buf, qnm1buf)
   end if

   r%stage = "output"
   if (r%rank0 .and. r%sym_ran) call run_symmetry_summary(r)
   if (r%rank0) call run_summary(r)
   if (r%rank0 .and. r%tddft_ran) call run_tddft_summary(r)
   if (r%rank0 .and. r%nmr_ran) call run_nmr_summary(r)
   if (r%rank0 .and. r%makefp_ran) call run_makefp_summary(r)
   if (r%rank0 .and. allocated(r%gradient)) then
      if (r%grad .and. r%conv /= 0) call run_gradient_summary(r)
   end if
   if (r%rank0 .and. (r%want_hirshfeld .or. r%want_chelpg) .and. r%conv /= 0) call run_charges_summary(r)
   if (r%rank0 .and. len(r%fukui) > 0 .and. r%conv /= 0) call run_fukui_summary(r)
   if (r%rank0 .and. r%opt) call run_opt_summary(r)
   if (r%rank0 .and. r%hessian .and. r%hess_ok) call run_hessian_summary(r)
   if (r%rank0 .and. len(r%json) > 0) call run_write_json(r, r%json)
   if (r%rank0 .and. r%opt) then
      ! opt_base (and opt_opts%opt_xyz_path/traj_xyz_path built from it)
      ! was already computed before trc_dlfind_optimize ran, above.
      call run_write_opt_xyz(r, opt_base//"_opt.xyz", xyz)
      if (r%opt_n_traj > 0) call run_write_traj_xyz(r, opt_base//"_traj.xyz", opt_res%traj_coords, r%opt_traj_energy)
      call global_logger%info("   wrote "//opt_base//"_opt.xyz and "//opt_base//"_traj.xyz")
      if (r%opt_connect) then
         if (r%opt_have_ts) then
            call run_write_labelled_xyz(r, opt_base//"_ts.xyz", r%opt_ts_xyz, r%opt_ts_energy, "transition state")
         end if
         if (r%opt_have_min_minus) then
            call run_write_labelled_xyz(r, opt_base//"_minus.xyz", r%opt_min_minus_xyz, r%opt_min_minus_energy, &
                                    "downhill minimum (-distort)")
         end if
         if (r%opt_have_min_plus) then
            call run_write_labelled_xyz(r, opt_base//"_plus.xyz", r%opt_min_plus_xyz, r%opt_min_plus_energy, &
                                    "downhill minimum (+distort)")
         end if
         call global_logger%info("   opt-connect: wrote "//opt_base//"_ts.xyz, "//opt_base//"_minus.xyz and "// &
                                 opt_base//"_plus.xyz")
      end if
      if (r%opt_neb_have) then
         call run_write_neb_path_xyz(r, opt_base//"_neb.xyz")
         call global_logger%info("   opt-neb: wrote "//opt_base//"_neb.xyz ("//to_string(r%opt_neb_n_images)// &
                                 " images)")
      end if
   end if
   st = trc_destroy(r%h)

   if (r%conv == 0) then
      if (r%rank0) call global_logger%error("terco: the SCF did not converge in "//to_string(int(r%niter))//" iterations")
      call run_quit(r, 2)
   end if
   if (r%cc_ran .and. .not. r%cc_converged) then
      ! The summary and the JSON above already say so; the exit status agrees with them.
      if (r%rank0) call global_logger%error("terco: "//trim(r%cc_message))
      call run_quit(r, 2)
   end if
   if (r%cc_t_failed) then
      ! The CCSD energies are in the summary and the JSON; the run did not do what it was asked.
      if (r%rank0) call global_logger%error("terco: "//trim(r%cc_message))
      call run_quit(r, 1)
   end if
   if (r%opt .and. .not. r%opt_converged) then
      ! Matches the SCF's own non-convergence above: a CLI run that did
      ! not reach the thing it was asked to do must not exit 0 and claim
      ! "normal termination" -- opt_summary already printed "NOT
      ! converged" above, this just makes the exit code agree with it.
      if (r%rank0) call global_logger%error("terco: --opt did not converge in "// &
                                             to_string(r%opt_steps)//" accepted step(s)")
      call run_quit(r, 2)
   end if
   if (r%rank0) then
      call global_logger%info("")
      call global_logger%info(" normal termination of terco")
      ! Re-read the clock: the Hessian and JSON output above come after the
      ! summary wall time, which would otherwise be buried.
      block
         character(len=1024) :: logline
         call r%wall%stop()
         write (logline, "(a,f12.3,a)") " total wall time    : ", r%wall%get_elapsed_time(), " s"
         call global_logger%info(trim(logline))
      end block
   end if
   ! A line of pic's collected lore, as metalquicha prints at the end of a
   ! successful run: rank 0 only, and not under --silent, whose promise is
   ! the summary and nothing else.
   if (r%rank0 .and. .not. r%cli%is_set("silent")) call get_knowledge()
   call run_quit(r, 0)

end program trc_main
