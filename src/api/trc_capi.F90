! TODO(JORGE): probably can be split into submodules for sanity
! TODO(JORGE): some functions need to be FORD docstrings

module trc_capi
   !! the C ABI
   !!
   !! The Fortran API is the real one; this is a thin `bind(c)` skin over it so a
   !! caller that is not Fortran can use the library. It owns no logic -- every
   !! entry point unpacks C types, calls the Fortran routine, and returns a status
   !! code.
   !!
   !! HANDLES
   !! -------
   !! Objects cross the boundary as opaque `void*`. Each handle is a `c_ptr` to a
   !! heap-allocated Fortran derived type; the caller never sees the layout and
   !! never allocates it. That is the same contract cuEST offers and it is what
   !! lets the Fortran side change shape without breaking callers.
   !!
   !! WHAT IS DELIBERATELY ABSENT
   !! ---------------------------
   !! No workspace-query protocol. cuEST has one (`*CreateWorkspaceQuery` fills a
   !! descriptor, the caller allocates persistent and temporary buffers and hands
   !! them back) because a C library cannot own device memory on the caller's
   !! behalf without an allocator contract. We are Fortran underneath with
   !! allocatable components and `release`, so the objects own their own memory.
   !! If a caller ever needs to place that memory itself, the protocol belongs
   !! here, at this boundary, and not in the core.
   !!
   !! ERRORS
   !! ------
   !! Status codes, not exceptions or aborts. A library that stops the process on
   !! bad input is unusable inside someone else's SCF.
   !!
   !! COMMUNICATORS
   !! -------------
   !! Every entry that takes an `fcomm` (trc_scf_mpi, trc_rimp2, trc_set_comm)
   !! accepts the Fortran handle of ANY intra-communicator the caller already
   !! has open and is willing to be collective over -- not just MPI_COMM_WORLD.
   !! -1 means one rank and no MPI, in any build. terco duplicates whatever the
   !! handle names (MPI_Comm_dup, so every rank of it must call together) into
   !! its own comm_t and frees only that duplicate afterwards; the caller's own
   !! communicator is untouched and stays open for its own use throughout. This
   !! is what lets GAMESS hand in DDI's compute communicator -- whose data
   !! servers sit in MPI_COMM_WORLD but never call into terco, so terco must
   !! never wait on MPI_COMM_WORLD itself -- and what will let a fragment
   !! method hand in a per-fragment sub-communicator. See trc_build_comm.
   !!
   !! CARTESIAN COMPONENT ORDER
   !! -------------------------
   !! Every AO-indexed array this API hands back or takes in (S/T/V, the Fock
   !! and density matrices, multipoles, DF tensors, `trc_set_guess`'s density)
   !! uses the WITHIN-SHELL Cartesian order the library was BUILT with
   !! (TRC_CART_ORDER at compile time: lexicographic by default, or gamess).
   !! `trc_cart_order` below answers which one a caller is linked against, so a
   !! caller need not know it out of band; it is a build-wide constant, not
   !! something that varies per handle, so it takes none.
   !!
   !! AO NORMALISATION
   !! ----------------
   !! Separate from the order above, and a RUNTIME choice, not a build one:
   !! trc_set_ao_norm(handle, TRC_AO_NORM_SHELL | TRC_AO_NORM_UNIT) on a
   !! context, default TRC_AO_NORM_SHELL (terco's and libcint's own convention,
   !! so nothing changes for a caller that never calls it). TRC_AO_NORM_UNIT is
   !! GAMESS's: every Cartesian component individually normalised to 1. See
   !! trc_ao_norm.F90's header for the closed form (n = sqrt((2l-1)!! /
   !! product over x,y,z of (2*power-1)!!), FURTHER divided by terco's own
   !! libcint-inherited `common_fac_sp` scale, which is 1 for d and up but not
   !! for s or p -- also in that header, found the hard way) and the
   !! covariant/contravariant transform it implies -- M_GAMESS = N M_terco N
   !! for a two-AO-index matrix, D_GAMESS = N^-1 D_terco N^-1 for a density,
   !! C_GAMESS = N^-1 C_terco (one index only: the other is an orbital label,
   !! not an AO).
   !!
   !! The setting lives on `basis_box` (propagated from a context's own choice
   !! by `take_basis`, so a handle borrowed through trc_context_basis carries
   !! it), not only on the context, because that is the object every AO-array
   !! entry below actually holds.
   !!
   !! SPHERICAL BASES
   !! ----------------
   !! A context's orbital basis may be SPHERICAL (trc_api.F90's
   !! `trc_basis_t%spherical`, set by trc_basis_json.F90 from a JSON basis's
   !! own function_type, "gto_spherical" meaning yes; `trc_set_force_cartesian`
   !! overrides it to Cartesian regardless). When it is, every SCF-FACING
   !! AO-indexed entry below -- trc_nao, trc_density, trc_mo_coefficients,
   !! trc_mo_energies, trc_set_guess's `dguess`, and `trc_run_scf` itself --
   !! is sized at `nao_sph`, not the Cartesian `nao`; `trc_nao` is the single
   !! place that size is computed (`scf_space_nao`) and every other entry
   !! reads it from there, so a caller sizing its own buffers from `trc_nao`
   !! never has to know which case it is in. `trc_is_spherical` answers
   !! directly for a caller that wants to know anyway.
   !!
   !! The raw-basis-handle entries (trc_compute_1e, trc_compute_multipoles,
   !! trc_compute_df2c/df3c, capi_fock and its _many and _nosym siblings,
   !! capi_scf/capi_scf_mpi through scf_entry) are NOT affected and stay at
   !! the Cartesian `nao` of `trc_basis_nao` unconditionally: a basis built
   !! through `trc_basis_create*` has no JSON file to ever set `spherical`
   !! from, by construction (trc_api.F90's `basis_build` always leaves it
   !! `.false.`), so there is nothing for these entries to switch on.
   !! RI-MP2 (trc_run_rimp2) and `--df` (trc_scf_df.F90) both support a
   !! spherical orbital basis now: their three-centre tensor stays Cartesian
   !! (every kernel does), but `trc_run_rimp2` folds `cx%res%cmo`/`eps` into
   !! that space first (`rimp2_driver_mo_to_cart`, zero-padded past the SCF's own
   !! spherical MO count -- trc_rimp2_driver.F90's own header), and `--df`'s
   !! `d_c`/`gmat_c` arrive already Cartesian through `trc_scf_fock.F90`'s
   !! `scf_fock_to_cart`/`scf_fock_to_sph`, which is every AO index `trc_scf_df.F90` ever reads.
   !! The AUXILIARY basis (rifit for RI-MP2, jkfit for `--df`) follows the
   !! ORBITAL basis's own convention (pyscf's `auxmol.cart = mol.cart`), not
   !! necessarily its own JSON tag -- see `basis_json`'s and
   !! `trc_set_jkfit_json`'s own comments -- and is folded on its own
   !! auxiliary (P) index inside `trc_scf_df.F90`/`trc_rimp2_driver.F90` when
   !! it ends up spherical.
   !!
   !! TRC_AO_NORM_UNIT AND A SPHERICAL BASIS DO NOT COMBINE. UNIT rescales
   !! each CARTESIAN component of a shell individually (GAMESS's convention);
   !! a spherical AO is already a fixed linear combination of several
   !! Cartesian components, each with its own ratio, so "the UNIT-normalised
   !! version of a spherical d_z2" is not a well-defined request under
   !! anything this module implements. `trc_set_ao_norm(..., TRC_AO_NORM_UNIT)`
   !! refuses if the context's current basis is spherical, and loading a
   !! spherical basis while UNIT mode is already set is refused the other
   !! way, at `trc_set_basis_json`/`trc_set_aux_json`. Neither direction
   !! silently falls back to one interpretation of the two.
   !!
   !! EVERY entry that returns or accepts an AO-indexed array, classified:
   !!
   !!   WIRED (scales when the basis/context involved is TRC_AO_NORM_UNIT):
   !!     trc_compute_1e        covariant, S and T and V each
   !!     trc_compute_multipoles covariant, one multipole component at a time
   !!     trc_density            contravariant (context)
   !!     trc_mo_coefficients    contravariant, AO index only (context)
   !!     trc_set_guess           covariant-IN for TRC_GUESS_GIVEN, once, at the
   !!                             copy (context) -- see that entry's own comment
   !!     capi_fock (trc_fock), trc_fock_many, trc_fock_nosym
   !!         dmat contravariant in, gmat covariant out. This is GAMESS's own
   !!         MAIN caller -- its Fock/J/K build, run_Fockbuild's role in
   !!         hpcchem_driver.src -- so it is wired even though it costs the
   !!         one exception to this module's usual zero-copy Fock path: in
   !!         TRC_AO_NORM_UNIT, `dmat` is copied to a host scratch array and
   !!         scaled to terco's own convention THERE (never touching the
   !!         caller's buffer -- see fock_scale_in), and `gmat` is scaled in
   !!         place AFTER the build, since it is terco's own to write anyway
   !!         (fock_scale_out). One O(n^2) copy against an O(n^4) Fock build.
   !!         TRC_AO_NORM_SHELL, the default, still takes the original
   !!         sequence-associated NO-COPY path unchanged (see fock_shaped's
   !!         own comment), so no existing caller pays anything for this.
   !!         trc_fock_many's `nd` densities (density index fastest) use
   !!         their own small scale-in/out pair for that layout.
   !!     capi_scf (trc_scf), capi_scf_mpi (trc_scf_mpi), through scf_entry
   !!         dguess contravariant in, dmat contravariant out, eps invariant;
   !!         wired for the same reason as the Fock family -- a UNIT-mode
   !!         caller can reach this with a context-borrowed `basis` exactly
   !!         as it can reach trc_fock. `res%dmat`/`bb%cmo`/`bb%eps` stay in
   !!         terco's own convention internally (trc_run_rimp2 reads them
   !!         that way); only the copies handed back across the C boundary
   !!         are scaled.
   !!
   !!   INVARIANT, untouched by design (see trc_ao_norm.F90's header for why):
   !!     trc_mo_energies, trc_energy, trc_energy_parts, trc_converged,
   !!     trc_iterations, trc_rimp2_energy, trc_nao, trc_nmo, trc_nspin,
   !!     trc_mo_occupations (MO-indexed, like trc_mo_energies, not AO-indexed),
   !!     trc_message, trc_set_pcm, trc_pcm_energy, trc_gradient, trc_polarizability,
   !!     trc_dipole_moment, trc_spin_square
   !!     (a nuclear-coordinate array and a Cartesian response tensor, neither an
   !!     AO one -- an SCF energy derivative or response does not depend on
   !!     which AO normalisation convention computed it)
   !!
   !!   NOT AO-INDEXED DATA (build or borrow a HANDLE; nothing to scale here,
   !!   the handle's own ao_norm_kind is what a later entry reads):
   !!     trc_basis_create*, trc_pairs_create, trc_eri_create,
   !!     trc_context_basis, trc_context_eri, trc_set_ao_norm, trc_get_ao_norm
   !!
   !!   COVARIANT/CONTRAVARIANT BY THE SAME RULE, BUT NOT WIRED IN THIS RELEASE
   !!   -- always behave as TRC_AO_NORM_SHELL regardless of what a context they
   !!   were reached through is set to, which is safe (identical to every
   !!   caller before this setting existed) but not yet convention-aware:
   !!     trc_compute_df2c, trc_compute_df3c
   !!         covariant, one N per AO index (df3c's auxiliary index scales by
   !!         the AUXILIARY basis's own N, not the orbital basis's -- it is a
   !!         basis function too, just a different basis). Unreached by
   !!         trc_set_ao_norm in practice: context never lends out `ab` (no
   !!         trc_context_aux exists), so every `aux` handle these two ever see
   !!         was built by trc_basis_create* directly and is always
   !!         TRC_AO_NORM_SHELL.
   !!
   use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_double, c_f_pointer, c_int, c_loc, &
                                          c_null_char, c_null_ptr, c_ptr
   use pic_types, only: dp, int64
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device, trc_bind_device_env, &
                        trc_1e, trc_df_2c, trc_df_3c, trc_multipoles, &
                        TRC_NMULT
   use trc_eri, only: trc_eri_t, trc_fock_options_t, eri_lmax_refusal, eri_grad_lmax_refusal
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_guess_t, trc_scf_result_t, trc_scf_run, trc_grid_cache_t, &
                             trc_pair_eri_cache_t
   use trc_scf_grad, only: trc_scf_gradient, trc_scf_grad_sym_t, trc_scf_grad_reuse_t
   use trc_rimp2_grad, only: trc_rimp2_gradient, trc_rimp2_grad_t, rimp2_grad_reference_refusal
   use trc_pcm_grad, only: pcm_grad_scf_add
   use trc_scf_settings, only: scf_settings_spin_rule, scf_settings_eri_thresh_env, scf_settings_is_aufbau, ROTATION_SIZE
   use trc_scf_df, only: df_jk_t
   use trc_decontract, only: trc_decontract_options_t, decontract_options_for_exchange
   use trc_basis_json, only: trc_basis_from_json, trc_basis_json_overrides
   use trc_ecp_types, only: trc_ecp_t, trc_ecp_without_atoms
   use trc_ecp, only: trc_ecp_gradient_refusal
   use trc_ecp_json, only: trc_ecp_from_json
   use trc_sad, only: trc_sad_build, trc_sadq_build
   use trc_sap, only: trc_sap_build
   use trc_minao, only: trc_minao_build
   use trc_error, only: error_t, ERROR_IO, ERROR_VALIDATION
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name, xc_is_double_hybrid, &
                                XC_AVAILABLE_FUNCTIONALS, XC_FAMILY_MGGA
   use trc_tables, only: TRC_ERI_LMAX => LMAX
   use trc_df_kernels, only: DF_LMAX, DF_LMAX_AUX
   use pic_mpi_lib, only: comm_t, comm_from_handle, bcast
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_linalg, only: trc_linalg_t, trc_release_local_mem_reservation
   use trc_rimp2_driver, only: trc_rimp2_run, trc_urimp2_run, trc_rimp2_result_t, rimp2_driver_mo_to_cart, &
                               trc_rimp2_options_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_result_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_grad, only: trc_rccsd_grad_t, trc_rccsd_gradient, rccsd_grad_reference_refusal
   use trc_df_grad_kernels, only: DFG_LMAX, DFG_LMAX_AUX
   use trc_rccsd_triples, only: trc_rccsd_triples_options_t, rccsd_triples_finish, RCCSD_TRIPLES_DEVICE_ABC, &
                                RCCSD_TRIPLES_DEVICE_IJK, RCCSD_TRIPLES_DEVICE_VTILE, RCCSD_TRIPLES_DEVICE_VBLOCK
   use trc_rccsd_triples_dev, only: rccsd_triples_dev_triple_bytes
   use trc_rccsd_triples_ijk, only: rccsd_triples_ijk_triple_bytes
   use trc_uccsd_ints, only: trc_uccsd_ints_t, trc_uccsd_ints_options_t
   use trc_uccsd_driver, only: trc_uccsd_options_t, trc_uccsd_result_t, trc_uccsd_state_t, trc_uccsd_solve
   use trc_uccsd_triples, only: trc_uccsd_triples_options_t, uccsd_triples_run, uccsd_triples_triple_bytes
   use trc_uccsd_triples_dev, only: UCCSD_T_NCASE
   use trc_scf_file, only: trc_scf_save, trc_scf_load
   use trc_cart_perm, only: trc_cart_order_id
   use trc_ao_norm, only: ao_norm_shell_ => TRC_AO_NORM_SHELL, ao_norm_unit_ => TRC_AO_NORM_UNIT, &
                          ao_norm_vector, ao_norm_scale_cov, ao_norm_scale_contra, ao_norm_scale_contra_row
   use trc_sph, only: sph_cart_to_sph, sph_sph_to_cart
   use trc_hirshfeld, only: trc_hirshfeld_populations
   use trc_chelpg, only: trc_chelpg_charges_from => trc_chelpg_charges
   use trc_scf_properties, only: scf_properties_dipole_moment, scf_properties_spin_square, scf_properties_multiplicity
   use trc_fukui, only: trc_fukui_indices
   use trc_pcm, only: trc_pcm_t, pcm_model_from_name, PCM_MODEL_NONE, PCM_DEFAULT_LEBEDEV, PCM_XI_ORDERS
   use trc_pcm_radii, only: PCM_DEFAULT_RADII_SCALE
   use trc_cphf, only: trc_cphf_options_t, trc_cphf_result_t, trc_scf_polarizability
   use trc_cpks, only: trc_scf_polarizability_rks
   use trc_tddft_run, only: trc_tddft_run_options_t, trc_tddft_run_result_t, trc_tddft_run_solve, &
                            trc_tddft_run_solve_fitted, trc_tddft_run_gradient, trc_tddft_run_refusal, &
                            trc_tddft_run_request_t, trc_tddft_run_solve_fitted_grid
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_dft_grid, only: dft_grid_t, dft_grid_build, dft_grid_options_t
   use trc_constants, only: BOHR_TO_ANGSTROM, HARTREE_TO_EV, HARTREE_TO_KCALMOL, AMU_TO_ME, KB_SI, NA_SI
   use trc_sym_geom, only: trc_sym_geom_t, sym_geom_detect
   use trc_sym_ao, only: sym_ao_build, sym_ao_atom_classes
   use trc_sym_scf, only: trc_sym_scf_t
   use trc_sym_group, only: trc_sym_group_t, sym_group_from_name
   use trc_sym_run, only: trc_sym_request_t, SYM_OFF, SYM_AUTO, SYM_EXPLICIT, sym_run_parse_request, sym_run_choose_group, &
                          sym_run_parse_irrep_nelec, sym_run_aufbau_matches, sym_run_fixed_occupation, &
                          sym_run_skeleton_request
   use trc_sym_frame, only: sym_frame_rot_blocks, sym_frame_rotate_rows, sym_frame_rotate_dmat, sym_frame_to_input
   implicit none
   private

   public :: trc_basis_create, trc_basis_destroy, trc_basis_nao
   public :: trc_guess_is_user_chosen
   public :: trc_basis_create_libcint, trc_basis_maxl
   public :: trc_basis_shell_count, trc_basis_shell_max_primitives
   public :: trc_basis_shell_info, trc_basis_shell_primitives
   public :: trc_basis_is_spherical
   public :: trc_physical_constant
   public :: trc_pairs_create, trc_pairs_destroy, trc_pairs_count
   public :: trc_compute_1e, trc_compute_df2c, trc_compute_df3c
   public :: trc_compute_multipoles, trc_multipole_count
   public :: trc_eri_create, trc_eri_destroy
   ! A binding label is a global identifier, and so is a module name, and
   ! the standard forbids the two to coincide. The modules behind the
   ! `trc_fock` and `trc_scf` entries are therefore named trc_eri and
   ! trc_scf_driver: with a module called trc_fock in scope, gfortran folded
   ! every call into that module onto the `trc_fock` label and the entry
   ! called itself until the stack ran out, which nvfortran happened to
   ! tolerate. The Fortran function names are capi_* for the same reason;
   ! the C symbols are the ABI and are unchanged.
   public :: capi_fock, trc_fock_many, trc_fock_nosym
   public :: trc_create, trc_destroy, trc_set_molecule, trc_set_charge, trc_set_basis_libcint, trc_set_basis_arrays, &
             trc_set_basis_json, trc_set_aux_libcint, trc_set_aux_arrays, trc_set_aux_json, trc_set_ecp_json, &
             trc_set_method, trc_set_nlc_grid, &
             trc_set_unrestricted, trc_set_level_shift, &
             trc_set_convergence, trc_set_scf_accel, trc_set_soscf, trc_set_scf_stabilise, trc_set_gdm, &
             trc_set_lindep, trc_set_screening, trc_set_incremental, trc_set_df, trc_set_jkfit_json, &
             trc_set_jkfit_libcint, &
             trc_set_batching, trc_set_guess, trc_set_comm, trc_set_verbose, &
             trc_set_rimp2, trc_set_rccsd, trc_set_rccsd_convergence, trc_set_rccsd_algorithm, &
             trc_set_rccsd_vv_stream, trc_set_rccsd_vv_shared, trc_set_rccsd_gather, trc_run_rccsd, trc_rccsd_energy, &
             trc_rccsd_energy_parts, trc_rccsd_spin_energies, &
             trc_rccsd_spin_dimensions, trc_core_orbitals, &
             trc_rccsd_dimensions, trc_run_scf, trc_run_rimp2, trc_nao, trc_nspin, trc_energy, &
             trc_energy_parts, &
             trc_converged, trc_iterations, trc_density, trc_mo_coefficients, trc_mo_energies, &
             trc_rimp2_energy, trc_message, trc_context_basis, trc_context_eri, trc_timing, trc_timing_count
   public :: trc_run_gradient, trc_gradient
   public :: trc_set_geometry, trc_symmetry_requested, trc_symmetry_suppress_default
   public :: trc_set_symmetry_report_frame, trc_symmetry_report_frame
   public :: trc_set_symmetry, trc_set_irrep_nelec, trc_set_symmetry_skeleton, trc_symmetry_group, &
             trc_symmetry_detected, trc_symmetry_residual, trc_symmetry_frame, trc_symmetry_nirrep, &
             trc_symmetry_irrep_name, trc_symmetry_irrep_dim, trc_mo_irreps, &
             trc_geometry
   public :: trc_set_hessian_step, trc_hessian_step, trc_run_hessian, trc_hessian, trc_check_rimp2_gradient
   public :: trc_check_rccsd_gradient
   public :: trc_check_gradient_upfront
   public :: trc_set_tddft, trc_set_tddft_convergence, trc_set_tddft_missed_root_iterations, &
             trc_set_tddft_density_screen, trc_run_tddft, trc_check_tddft
   public :: trc_tddft_nroots, trc_tddft_energies, trc_tddft_character, trc_tddft_energy, trc_tddft_target_root, &
             trc_tddft_window_open
   !! Fortran only (no bind(c), not in terco.h): the geometry optimiser's
   !! own up-front gradient check.
   public :: trc_save_scf, trc_load_scf
   public :: trc_set_pcm, trc_set_pcm_radii, trc_pcm_energy
   public :: trc_set_ao_norm, trc_get_ao_norm
   public :: trc_set_force_cartesian, trc_is_spherical
   public :: trc_max_angular_momentum
   public :: capi_scf, capi_scf_mpi, capi_rimp2
   public :: trc_cart_order
   public :: trc_functional_info, trc_functional_list
   public :: trc_abi_version
   public :: trc_run_polarizability, trc_polarizability
   public :: trc_diagnostics, trc_nelec_grid, trc_scf_history_size, trc_scf_history, trc_scf_events, trc_set_gradient_grid_response
   public :: trc_nmo, trc_mo_occupations
   public :: trc_hirshfeld_charges
   public :: trc_chelpg_charges
   public :: trc_dipole_moment, trc_spin_square
   public :: trc_fukui_hirshfeld
   public :: trc_fukui_scheme

   ! Status codes. Zero is success; everything else is a reason.
   integer(c_int), parameter, public :: TRC_OK            = 0
   integer(c_int), parameter, public :: TRC_ERR_NULL      = 1
   integer(c_int), parameter, public :: TRC_ERR_BADARG    = 2
   integer(c_int), parameter, public :: TRC_ERR_UNSUPPORTED = 3
   integer(c_int), parameter, public :: TRC_ERR_NOCONV = 4   !! the SCF ran out of iterations
   integer(c_int), parameter, public :: TRC_ERR_STATE = 5    !! called before what it needs was set
   ! Guess kinds for trc_set_guess.
   integer(c_int), parameter, public :: TRC_GUESS_CORE = 0, TRC_GUESS_GWH = 1, TRC_GUESS_SAD = 2, &
                                        TRC_GUESS_GIVEN = 3, TRC_GUESS_SADQ = 4, &
                                        TRC_GUESS_SAP = 5, TRC_GUESS_PROJECTED = 6, &
                                        TRC_GUESS_MINAO = 7
   !! One declaration, so one FORD block; each kind that needs more than
   !! its name has its own paragraph below.
   !!
   !! **TRC_GUESS_MINAO**: the minimal-ANO density (trc_minao's own
   !! trc_minao_build) projected into this run's basis -- no free-atom
   !! SCF, so nothing cached; refused for an element above Kr or a
   !! Cartesian basis with occupied d (trc_minao's own checks). Always
   !! NEUTRAL atoms, as PySCF's init_guess_by_minao: for an ion the guess
   !! carries the neutral electron count, unlike TRC_GUESS_SADQ, and the
   !! first Roothaan step fixes the count.
   !!
   !! **TRC_GUESS_PROJECTED**: the density from THIS context's own last
   !! orbitals (cx%bb%cmo, stored by any run with at least one iteration,
   !! not only a converged one), re-orthonormalised in the CURRENT
   !! geometry's overlap (trc_scf_context's `scf_context_project_density`) -- a warm
   !! start for a SEQUENCE of nearby geometries at the SAME molecule and
   !! basis (a geometry optimiser's steps, or a finite-difference Hessian's
   !! displacements) that is exact when the geometry has not moved at all
   !! and degrades gracefully as it does, unlike reusing the raw density
   !! unprojected. Refused (TRC_ERR_STATE) if no previous SCF at this nao
   !! has run yet, if it was run with fractional occupation (`scf_context_project_density`
   !! only builds integer occupations), or at a size/spin mismatch. See
   !! trc_run_scf's own dispatch; test/standalone/bench_warmstart.F90 measured it
   !! against the plain density warm start at water/def2-SVP, steps
   !! 0.005-1.0 Bohr: the two warm starts needed the same iteration count
   !! at every step (HF 10/13/15, B3LYP 8/10/12).
   !! Appended, not inserted: 0-3 are what they have always been, so a
   !! caller built against the old header keeps working.
   ! AO normalisation kinds for trc_set_ao_norm -- re-exported from
   ! trc_ao_norm (renamed on import, above, only so this c_int redeclaration
   ! does not clash with the plain-integer names it reads) so a C caller
   ! needs only this header, not that module's own Fortran-only one. See
   ! trc_ao_norm's header for the convention itself and this module's own
   ! "AO NORMALISATION" section below for which entries it applies to.
   integer(c_int), parameter, public :: TRC_AO_NORM_SHELL = ao_norm_shell_
   integer(c_int), parameter, public :: TRC_AO_NORM_UNIT = ao_norm_unit_

   ! This ABI's own version, read back by trc_abi_version so a host can
   ! compare it against the constants its own compiled-against header
   ! carries before trusting anything else in this module. MINOR for an
   ! additive change, MAJOR (with MINOR reset to 0) for anything that
   ! changes an existing signature or enum meaning -- see trc_abi_version's
   ! own comment.
   integer(c_int), parameter, public :: TRC_TIMING_NAME_MAX = 64
   !! trc_timing: the most characters a timing name has, the NUL included;
   !! a name buffer of this size always suffices.
   integer, parameter :: MAX_TIMINGS = 128
   !! trc_timing's list capacity. A run that would list more is an error
   !! (TRC_ERR_UNSUPPORTED), never a silently shortened list.
   character(len=*), parameter :: RIMP2_LOADED_REFUSAL = "the RI-MP2 gradient does not take an SCF loaded from a file "// &
                                                        "(a save file does not record whether J and K were fitted): run the SCF"
   character(len=*), parameter :: TDDFT_ECP_REFUSAL = "the excited-state gradient has no effective-core-potential "// &
                                                      "term yet (the ground-state gradient has one)"
   !! What trc_run_gradient says for an excited-state gradient over an ECP: the
   !! root's density has no U_ECP contraction yet.
   integer(c_int), parameter, public :: TRC_SCF_NEVENTS = 10
   !! trc_scf_events: the length of its `events` array.
   integer(c_int), parameter, public :: TRC_NDIAGNOSTICS = 8
   !! trc_diagnostics: the length of its `values` array.
   integer(c_int), parameter, public :: TRC_ABI_MAJOR = 1
   integer(c_int), parameter, public :: TRC_ABI_MINOR = 43
   !! 1.43: trc_set_rccsd_gather, whether a multi-rank RI-CCSD solve that took the slab route gathers its converged t2 onto the
   !! ranks (0, auto) or ends slabs-only (-1, off). Additive.
   !! 1.42: trc_set_rccsd_algorithm accepts triples_routine 5, the vblock (T) routine, a new value of an enum-like argument
   !! (the vtile routine, 4, was added without a bump). No signature change.
   !! 1.41: the analytic closed-shell RI-CCSD(T) gradient: after a converged trc_run_rccsd with (T)
   !! (trc_set_rccsd triples 1), trc_run_gradient differentiates the RI-CCSD(T) total energy and
   !! trc_check_rccsd_gradient accepts the setting, both refused before. Additive: no signature or enum changes
   !! meaning. The open-shell RI-CCSD(T) still has no gradient, and neither does a run whose (T) failed.
   !! 1.40: trc_run_rccsd accepts an unrestricted (UHF) reference, open-shell or not, and runs the open-shell
   !! RI-CCSD(T) on it (refused before); trc_rccsd_spin_energies and trc_rccsd_spin_dimensions, new entry points
   !! (the UMP2 and (T) spin parts, the spaces of each spin). Additive: no signature or enum changes meaning, and a
   !! restricted reference runs exactly as before. The open-shell result has no gradient: trc_run_gradient and
   !! trc_check_rccsd_gradient refuse it.
   !! 1.39: the analytic closed-shell RI-CCSD gradient: after a converged
   !! trc_run_rccsd without (T), trc_run_gradient differentiates the RI-CCSD
   !! total energy instead of refusing (an exact-ERI RHF reference, one rank);
   !! trc_check_rccsd_gradient, a new entry point, says before the SCF whether
   !! it will be refused. Additive.
   !! 1.38: trc_dipole_moment and trc_spin_square, new getters (the SCF determinant's dipole and the unrestricted <S^2>). Additive.
   !! 1.37: trc_diagnostics, trc_nelec_grid, trc_scf_history_size, trc_scf_history and trc_scf_events, new entry points (the
   !! electron count the DFT grid integrated, the SCF's per-iteration table and the convergence events the
   !! run decided), and trc_set_gradient_grid_response (Pulay-only Kohn-Sham ground-state gradient, as
   !! pyscf's). Additive: the default gradient still differentiates the grid.
   !! 1.36: trc_run_tddft and trc_check_tddft accept a --df (density-fitted) reference, solved over the
   !! fit its SCF converged with; the TDDFT trc_run_gradient over --df is refused (not implemented yet), and
   !! trc_run_tddft after the fit was dropped (trc_set_jkfit_*) returns TRC_ERR_STATE.
   !! No signature change.
   !! 1.35: trc_run_tddft, trc_check_tddft and the TDDFT trc_run_gradient accept a
   !! spherical orbital basis (refused before). No signature change.
   !! 1.34: trc_run_gradient accepts --df with a spherical orbital and auxiliary
   !! basis (refused before). No signature change.
   !! 1.33: trc_tddft_window_open, a new entry point (the number of candidate Ritz
   !! pairs the TDDFT missed-root check left open); and the default of the missed-root
   !! iteration count is now 0 (it was 24 in 1.31 and 1.32), like the 1.20 change of
   !! the incremental Fock build: a fresh handle's TDDFT roots can differ on a case that
   !! needed the iteration, and trc_set_tddft_missed_root_iterations(handle, 24)
   !! restores the previous behaviour; set it before trc_run_gradient or trc_opt_set_tddft
   !! follow a root by index (the CLI does for --grad and --opt). No signature or enum
   !! changes meaning.
   !! 1.32: trc_set_tddft_density_screen, a new entry point (the TDDFT matvec's
   !! density screen, on by default). Additive.
   !! 1.31: trc_set_tddft_missed_root_iterations, a new entry point (the budget of
   !! the TDDFT solver's candidate Ritz pairs after its probe). Additive.
   !! 1.30: closed-shell TDDFT/TDHF excitation energies and the excited-state
   !! gradient of one root: trc_set_tddft, trc_set_tddft_convergence,
   !! trc_run_tddft, trc_check_tddft, trc_tddft_nroots, trc_tddft_energies,
   !! trc_tddft_character, trc_tddft_target_root and trc_tddft_energy, new entry points; after a
   !! successful trc_run_tddft, trc_run_gradient differentiates the target
   !! root's energy, and trc_run_hessian refuses. Additive.
   !! 1.29: trc_rccsd_energy_parts, a new entry point (the RI-CCSD correlation
   !! energy as its t1 t1 and t2 parts). Additive.
   !! 1.28: closed-shell RI-CCSD and RI-CCSD(T): trc_set_rccsd,
   !! trc_set_rccsd_convergence, trc_set_rccsd_algorithm, trc_run_rccsd,
   !! trc_rccsd_energy and trc_rccsd_dimensions, new entry points; trc_energy adds a converged
   !! result, and trc_run_gradient, trc_run_hessian and trc_run_polarizability
   !! refuse after one. Additive.
   !! 1.27: trc_set_gdm, a new entry point (geometric direct minimisation).
   !! Additive.
   !! 1.26: trc_set_scf_stabilise, a new entry point (maximum overlap
   !! occupation and a level shift kept on through DIIS). Additive.
   !! 1.25: trc_set_symmetry_skeleton (-1 the size rule, 0 off, 1 on) for
   !! the skeleton Fock build and four-centre gradient of a symmetric run
   !! (a new entry point, nothing else changes).
   !! 1.24: trc_timing and trc_timing_count, the stage times of the last
   !! run, one named value per call (new entry points, nothing else
   !! changes).
   !! 1.23: Abelian point-group symmetry for the SCF (additive; off by
   !! default, so no existing call or output frame changes).
   !! Requests: trc_set_symmetry(h, spec, tol) with "off" (the default; also
   !! "default"), "on"/"auto", or a group (D2h and its subgroups);
   !! trc_set_irrep_nelec for fixed electrons per irrep;
   !! and trc_set_symmetry_report_frame. Getters: trc_symmetry_group,
   !! trc_symmetry_detected, trc_symmetry_residual, trc_symmetry_frame,
   !! trc_symmetry_report_frame, trc_symmetry_nirrep,
   !! trc_symmetry_irrep_name, trc_symmetry_irrep_dim, trc_mo_irreps and
   !! trc_geometry.
   !! "on"/"auto" reports the geometry, gradient, orbitals, density and the
   !! borrowed basis/ERI handles in the caller's input frame, and runs the
   !! paths the symmetric SCF cannot take (DF, PCM, SOSCF, fractional
   !! occupations, a given or projected guess, several ranks, the Hessian,
   !! CPHF/CPKS, RI-MP2, Fukui indices, restarts, the optimiser) in C1. A
   !! named group, or fixed irrep occupations, reports the group's standard
   !! frame and refuses those paths.
   !! Energies, orbital energies and Hirshfeld/CHELPG charges are invariant.
   !! A symmetric DFT run uses the grid of the caller's axes, so its energy
   !! equals the symmetry-off one to second order (3e-12 Eh, B3LYP/cc-pVDZ
   !! water at the default grid). The skeleton builds change which integral
   !! quartets are launched, not the result: the gradient matches the C1 one
   !! to 3e-15..1e-14 relative. With accidental degeneracy, the per-orbital
   !! irrep labels can
   !! differ between the skeleton and full Fock paths (a permutation inside a
   !! degenerate level; the decomposition per irrep is the same), so a caller
   !! pinning occupations there should also fix the path with
   !! trc_set_symmetry_skeleton.
   !! 1.22: trc_set_ecp_json, a new entry point (an explicit effective core
   !! potential, overriding auto-attach from the orbital basis file's own
   !! ecp_potentials). Additive.
   !! 1.21: trc_chelpg_charges, CHELPG charges fitted to the converged
   !! density's electrostatic potential (a new entry point, nothing else
   !! changes). 1.20: the incremental Fock build is ON by default (trc_set_incremental
   !! was 0 by default before); trc_set_incremental(handle, 0) restores full
   !! builds every iteration, and density fitting never increments. The
   !! energies are unchanged (convergence is declared on a full build), so
   !! no signature or enum changes meaning. 1.19: trc_run_hessian accepts an
   !! RI-MP2/double-hybrid reference (one the RI-MP2 gradient supports)
   !! instead of refusing it, rerunning trc_run_rimp2 at every displacement;
   !! trc_check_rimp2_gradient asks, before any SCF, whether that gradient
   !! will be refused. Additive. (1.18 was never released on main.) 1.17:
   !! trc_run_gradient accepts a PCM reference; trc_run_hessian still
   !! refuses PCM.

   ! trc_physical_constant's own selector: which of trc_constants' values
   ! a caller is asking for. Appended at the end, like TRC_GUESS_*, so a
   ! caller built against an older header keeps working.
   integer(c_int), parameter, public :: TRC_CONST_BOHR_TO_ANGSTROM = 0
   integer(c_int), parameter, public :: TRC_CONST_HARTREE_TO_EV = 1
   integer(c_int), parameter, public :: TRC_CONST_HARTREE_TO_KCALMOL = 2
   integer(c_int), parameter, public :: TRC_CONST_AMU_TO_ME = 3
   integer(c_int), parameter, public :: TRC_CONST_KB_SI = 4
   integer(c_int), parameter, public :: TRC_CONST_NA_SI = 5

   type :: basis_box
      !! Wrappers so a bare derived type can be pointed at from C.
      type(trc_basis_t) :: b
      ! The orbitals of the last trc_scf on this basis, kept for a
      ! correlated step that follows: trc_scf hands the caller a density and
      ! eigenvalues, not orbitals, and its signature is not changing under
      ! callers already written to it.
      real(dp), allocatable :: cmo(:, :, :), eps(:, :)
      integer :: nalpha = -1, nbeta = -1
      ! TRC_AO_NORM_SHELL by default: an independently-created basis (this
      ! box built through trc_basis_create*, never touched by
      ! trc_set_ao_norm) always reports and accepts terco's own convention,
      ! which is what makes the new setting opt-in. A context propagates its
      ! own choice here (see `take_basis`) so that a handle borrowed through
      ! trc_context_basis carries it to whatever raw entry receives it.
      integer :: ao_norm_kind = TRC_AO_NORM_SHELL
   end type basis_box

   type :: pairs_box
      type(trc_pairlist_t) :: p
   end type pairs_box

   type :: eri_box
      type(trc_eri_t) :: e
   end type eri_box

   type :: context_box
      !!
      !! THE CONTEXT. One handle for a whole calculation: the molecule, the
      !! basis and the auxiliary basis, every setting, the guess, the
      !! communicator, and after a run its results. Set up in steps, in any
      !! order, then run. The basis and ERI objects inside are the same boxes the
      !! three-handle entries use, so the Fock family can borrow them through
      !! trc_context_basis / trc_context_eri without a second copy.
      !!
      ! molecule
      integer :: natm = 0, charge = 0, multiplicity = 1
      real(dp), allocatable :: at_z(:), at_r(:, :)
      real(dp), allocatable :: at_z_bare(:)
      !! trc_set_molecule's own z(i), untouched afterwards -- what `ecp`
      !! attach (`basis_json`) always re-derives `at_z` FROM (at_z_bare -
      !! at_ncore), rather than reducing `at_z` cumulatively, so attaching
      !! (or re-attaching, on a second trc_set_basis_json call) an ECP is
      !! idempotent.
      integer, allocatable :: elements(:)
      !! Element per atom (1..118), trc_set_elements's own array -- defaults
      !! to nint(at_z) (trc_set_molecule resets it there). Drives JSON basis
      !! lookup, DFT/NLC grid sizes and guess shape; `at_z` (0 for a ghost)
      !! stays what drives the physics. See trc_set_elements.
      logical :: have_mol = .false.
      ! bases; `bb` also keeps the last SCF's orbitals, as the old entries do
      type(basis_box) :: bb, ab
      logical :: have_basis = .false., have_aux = .false.
      ! the density-fitting (jkfit) basis for `--df`, separate from `ab`
      ! (RI-MP2's rifit) because one run can do DF-SCF and RI-MP2 with two
      ! different auxiliary sets (see trc_scf_df.F90's own header).
      type(basis_box) :: jb
      logical :: have_jkfit = .false.
      ! the density-fitted J/K object itself: fitted once per (molecule,
      ! basis, jkfit) and carried across every `trc_run_scf` on this
      ! handle, so a chained RI-MP2 step could reuse `bpk` instead of
      ! redoing the metric/Cholesky/3c/trsm (not wired up yet -- see
      ! trc_scf_df.F90's `df_jk_dims`). `df_fit_ok` is cleared by anything
      ! that invalidates the fit (a new basis, molecule or jkfit set).
      type(df_jk_t) :: dfjk
      logical :: df_fit_ok = .false.
      ! The file paths trc_set_aux_json/trc_set_jkfit_json were last given:
      ! trc_run_rimp2's only way to tell whether RI-MP2's own auxiliary
      ! basis is the SAME one `dfjk` was fitted on (same JSON path/
      ! contents), the condition the chained path (skip metric/Cholesky/
      ! 3c/trsm, read `dfjk%bpk` straight) is restricted to.
      character(len=1024) :: aux_path = "", jkfit_path = ""
      ! settings
      type(trc_scf_options_t) :: opts
      integer :: guess_kind = TRC_GUESS_SAD
      real(dp), allocatable :: dguess(:, :, :)
      integer :: fcomm = -1
      ! Whether this rank is rank 0 of `fcomm` (or there is no `fcomm`), as
      ! the last trc_run_scf found it: what per-context log lines outside
      ! the SCF itself (the Fukui stage labels) gate on, so N ranks do not
      ! print them N times. Kept here because asking `fcomm` again means
      ! trc_build_comm, which is collective and rebinds the device.
      logical :: log_root = .true.
      integer :: nfrozen = -1, aux_block = 256
      ! TRC_AO_NORM_SHELL by default: terco's own per-l convention, so no
      ! existing caller sees a difference. trc_set_ao_norm sets this AND,
      ! if a basis is already present, `bb`/`ab`'s own copies (see
      ! `take_basis`, which propagates it into every basis built afterwards
      ! too); the entries that actually convert read `bb`/`ab`'s copy, not
      ! this one, because they are the ones a caller can also reach without
      ! a context (trc_context_basis's borrowed handle).
      integer :: ao_norm_kind = TRC_AO_NORM_SHELL
      ! the ERI context, only if something borrows it
      type(eri_box), allocatable :: eb
      ! cuBLAS/cuSOLVER handles, created at this context's first run (after
      ! the device is bound) and carried through every run after it: the
      ! SAD atoms, the SCF, XC and RI-MP2 all use these, never their own.
      ! Destroyed with the context.
      type(trc_linalg_t) :: la
      ! results
      type(trc_scf_result_t) :: res
      integer :: nalpha = 0, nbeta = 0
      logical :: scf_ok = .false., rimp2_ok = .false.
      real(dp) :: e_os = 0.0_dp, e_ss = 0.0_dp
      logical :: rimp2_deferred = .false.
      logical :: rimp2_timed = .false.
      !! With `rimp2_ok`: `rimp2_t_total` and the steps below describe the
      !! RI-MP2 energy call that ran (trc_timing). False when the pair
      !! energies came from a gradient's amplitudes instead.
      real(dp) :: rimp2_t_total = 0.0_dp
      character(len=24), allocatable :: rimp2_step_name(:)
      real(dp), allocatable :: rimp2_step_t(:)
      ! With `rimp2_ok`: trc_run_rimp2 has accepted the run but e_os/e_ss
      ! are not computed yet (one rank, closed shell: trc_run_rimp2's own
      ! header). trc_run_gradient fills them from its own amplitudes, and
      ! any reader first runs the energy (rimp2_settle). Meaningless while
      ! `rimp2_ok` is false, so the sites that clear that need not touch it.
      ! RI-CCSD(T) (trc_run_rccsd). Its frozen core and block size are its own
      ! (trc_set_rccsd), not RI-MP2's, so a handle that also runs RI-MP2 keeps
      ! each method's setting; 0 in a solver field below means the driver's
      ! default. `ccsd_ok` holds from a run that produced energies (converged
      ! or not: `ccsd%converged` says which) until anything the result
      ! depended on changes (invalidate_runs, the auxiliary basis, a setter
      ! of this group). trc_energy adds a converged result only.
      integer :: cc_nfrozen = -1, cc_aux_block = 0
      logical :: cc_triples = .false.
      real(dp) :: cc_conv_energy = 0.0_dp, cc_conv_amplitude = 0.0_dp
      integer :: cc_max_iterations = 0, cc_diis_size = 0
      integer :: cc_ladder = 0, cc_triples_routine = 0
      integer :: cc_vv_stream = 0   !! trc_set_rccsd_vv_stream: 0 auto, 1 on, -1 off
      integer :: cc_vv_shared = 0   !! trc_set_rccsd_vv_shared: 0 auto, 1 on, -1 off
      integer :: cc_gather = 0      !! trc_set_rccsd_gather: 0 auto, -1 off
      real(dp) :: cc_triples_mib = 0.0_dp
      logical :: ccsd_ok = .false.
      type(trc_rccsd_result_t) :: ccsd
      ! An open-shell (unrestricted) run stores its common numbers in `ccsd` as well, the alpha spaces as `no` and
      ! `nv`, and what has no closed-shell counterpart here: the UMP2 parts aa, bb, ab, the (T) spin cases aaa, bbb,
      ! aab, abb (zero without (T)) and the spaces noa, nob, nva, nvb. Read only while `ccsd_ok`.
      logical :: ccsd_open = .false.
      real(dp) :: ccsd_mp2_spin(3) = 0.0_dp
      real(dp) :: ccsd_t_spin(UCCSD_T_NCASE) = 0.0_dp
      integer :: ccsd_spaces(4) = 0
      real(dp), allocatable :: cc_t1(:, :), cc_t2(:, :, :, :)
      !! Host copies of a converged RI-CCSD's amplitudes, kept only when its
      !! gradient can follow: trc_run_gradient starts the solver from them, so
      !! no device memory is held between the two calls.
      logical :: scf_loaded = .false.
      !! `res` came from trc_load_scf. A save file does not record whether J
      !! and K were fitted, so the RI-CCSD gradient does not take one.
      ! TDDFT/TDHF (trc_set_tddft, trc_run_tddft). `td_opts` is the request;
      ! `td` the roots of the last successful run. `tddft_ok` holds from that
      ! run until anything it depended on changes (invalidate_runs, a new SCF,
      ! trc_set_tddft): while it does, trc_run_gradient is the gradient of the
      ! target root's energy, as it is of E_RI-MP2 after trc_run_rimp2.
      type(trc_tddft_run_options_t) :: td_opts
      type(trc_tddft_run_result_t) :: td
      logical :: tddft_ok = .false.
      ! trc_run_gradient's own result: (3, natm), Eh/Bohr, in terco's atom
      ! order. `grad_ok` is cleared by anything that invalidates `scf_ok`
      ! too (invalidate_runs) -- a gradient at a geometry/density this
      ! context no longer holds is not a gradient of anything.
      real(dp), allocatable :: grad(:, :)
      logical :: grad_ok = .false.
      ! trc_run_polarizability's own result: the static dipole
      ! polarizability (a.u.) at the converged SCF, CPHF (RHF/UHF) or
      ! CPKS (RKS). Cleared by invalidate_runs, same as grad_ok.
      real(dp) :: alpha(3, 3) = 0.0_dp
      logical :: polar_ok = .false.
      ! trc_set_gradient_grid_response: whether the Kohn-Sham ground-state gradient
      ! differentiates the grid (the default), or only the Pulay terms.
      logical :: grad_grid_response = .true.
      ! `trc_run_scf`'s own DFT grid(s), kept alive (device-resident) for
      ! `trc_run_gradient` to reuse instead of rebuilding -- see
      ! trc_scf_context.F90's `trc_grid_cache_t` and trc_scf_driver.F90's
      ! `trc_scf_run`'s own `grid_cache` argument. `kgrid_level`/
      ! `kgrid_max_pts`/`kgrid_rho_tol`/`kgrid_nlc_level` are the settings
      ! it was built at, snapshotted the moment `trc_run_scf` succeeds, so
      ! `trc_run_gradient` can check them against `cx%opts`'s CURRENT
      ! values rather than trust `scf_ok` alone. Released (and these reset)
      ! by `invalidate_runs`, by `trc_load_scf` (a loaded result has no
      ! grid of its own -- see that function's own header) and by
      ! `trc_destroy`.
      type(trc_grid_cache_t) :: kgrid
      integer :: kgrid_level = -1, kgrid_max_pts = -1, kgrid_nlc_level = -1
      real(dp) :: kgrid_rho_tol = -1.0_dp
      real(dp) :: kgrid_rotation(ROTATION_SIZE) = 0.0_dp  !! the Lebedev rotation the held grids were built with
      ! `trc_run_scf`'s own pair list and (outside `--df`) four-centre
      ! engine, kept alive the same way and for the same reason as
      ! `kgrid` right above -- see trc_scf_context.F90's
      ! `trc_pair_eri_cache_t`. No settings snapshot of its own: its
      ! `thresh_built` IS the setting to check (trc_scf_gradient's own
      ! `pair_eri_cache` header), compared bit for bit against whatever
      ! threshold the gradient call resolves at the time. Released (and
      ! reset) wherever `kgrid` is.
      type(trc_pair_eri_cache_t) :: peri
      ! trc_run_hessian's own result: the Cartesian Hessian (3*natm,
      ! 3*natm), row/column k = 3*(atom-1)+{x,y,z}, Eh/Bohr^2, at the
      ! geometry/density this context held converged when it was called
      ! (the context is restored to that same, reconverged state before
      ! trc_run_hessian returns -- see that function's own header).
      ! `hess_step` is the displacement h, Bohr, trc_set_hessian_step's
      ! own default 0.005. `hess_ok` is cleared by invalidate_runs, same
      ! as `grad_ok`: a Hessian at a geometry/density this context no
      ! longer holds is not a Hessian of anything.
      real(dp) :: hess_step = 0.005_dp
      real(dp), allocatable :: hess(:, :)
      logical :: hess_ok = .false.
      ! SYMMETRY (trc_sym_run). `sym_req` is what trc_set_symmetry/
      ! trc_set_irrep_nelec asked for; with it on, trc_run_scf detects the group,
      ! moves the molecule (and every basis centre) to the standard frame of
      ! `sym_geom`, and runs the SO-blocked SCF. `sym_frame_ok` says the
      ! geometry already IS that frame, so a second run does not detect again
      ! (a new molecule or geometry clears it). `sym_active` is a used group
      ! of more than one operation; `sym_irrep_nocc` is the resolved fixed
      ! occupation (unallocated = aufbau).
      type(trc_sym_request_t) :: sym_req
      type(trc_sym_geom_t) :: sym_geom
      logical :: sym_frame_ok = .false., sym_active = .false., sym_ran = .false.
      character(len=3) :: sym_used = "C1"
      integer, allocatable :: sym_irrep_nocc(:, :)
      integer, allocatable :: sym_irrep_dim(:)
      ! The frame the results are reported in. `sym_moved`: the geometry
      ! the context holds is the standard frame of `sym_geom` (`at_r_input` is
      ! what the caller gave). `sym_report`: -1 = the default rule (input frame
      ! when the symmetry request is the default one), 0 = standard, 1 = input.
      ! `sym_suppressed`: an on/auto request that fell back to C1 for good (the
      ! optimiser, the Hessian, ...) until trc_set_symmetry is called.
      ! `bb_in`/`eb_in`: the borrowed basis and ERI handles of a run that is
      ! reported in the input frame, built on demand (same shells, input-frame
      ! centres).
      ! `sym_run_opts`/`sym_run_guess`: the settings of the last symmetric run,
      ! so that a fallback to C1 that repeats it (sym_to_c1) repeats the same SCF.
      logical :: sym_moved = .false., sym_suppressed = .false.
      logical :: cmo_standard = .false.
         !! `bb%cmo` holds the orbitals of a run in the held standard frame (not
         !! the input one): restore_input_frame rotates them back, so that a
         !! projected guess after it projects input-frame orbitals.
      integer :: sym_report = -1
      type(trc_scf_options_t) :: sym_run_opts
      integer :: sym_run_guess = TRC_GUESS_SAD
      real(dp), allocatable :: at_r_input(:, :)
      type(basis_box), allocatable :: bb_in
      type(eri_box), allocatable :: eb_in
      ! The effective core potential attached to the orbital basis: either
      ! auto-attached from that basis's own JSON (`ecp_potentials`) when
      ! `basis_json` loads it, or from `ecp_path` when a caller set one
      ! explicitly (trc_set_ecp_json) -- the explicit path always wins.
      ! `ecp%has_ecp` is false, and `ecp` otherwise default-initialised,
      ! for a molecule with no ECP; `cx%at_z` is reduced by `ecp%at_ncore`
      ! per atom at attach time (basis_json), so `at_z` is what every
      ! downstream nuclear-charge/electron-count site already reads
      ! (nuclear_repulsion, trc_1e's V_ne, trc_sad's "want", and the three
      ! nelec = nint(sum(at_z)) - charge sites) -- see ECP_DESIGN.md.
      ! `elements`/`at_elem` stay the BARE atomic number throughout (the
      ! existing ghost-atom convention already keeps them separate from
      ! at_z), which is what keeps the DFT grid, Becke/Stratmann radii and
      ! PCM radii element-correct rather than keyed to the reduced charge.
      type(trc_ecp_t) :: ecp
      character(len=1024) :: ecp_path = ""
      !! trc_set_ecp_json's own explicit override path, set before the
      !! orbital basis loads (refused after, like trc_set_elements); read
      !! back by `basis_json` at attach time, then not touched again.
      character(len=256) :: message = ""
   end type context_box

   type :: trc_fock_scale_t
    !! The four Fock-build knobs `fock_shaped`/`fock_many_shaped` pass
    !! straight through to `trc_eri_t%fock`/`%fock_many`, bundled so those
    !! two internal helpers stay under the dummy-argument limit; `capi_fock`/
    !! `trc_fock_many`'s own bind(c) signatures (the ABI) are unaffected.
      real(dp) :: jfac = 1.0_dp, kfac = 1.0_dp
      logical :: dscreen = .true.
      real(dp) :: omega = 0.0_dp
   end type trc_fock_scale_t

   type :: trc_scf_entry_request_t
    !! `scf_entry`'s own run request, built from C-kind scalars at each of
    !! its three callers (`capi_scf`, `capi_scf_mpi`'s two branches) so that
    !! `scf_entry` itself, one hop removed from the C boundary, stays in
    !! `pic_types` kinds and under the dummy-argument limit. The bind(c)
    !! signatures of `capi_scf`/`capi_scf_mpi` (the ABI) are unaffected.
      integer :: nalpha = 0, nbeta = 0
      integer :: grid_level = 0
      real(dp) :: conv_energy = 0.0_dp, conv_density = 0.0_dp
      integer :: max_iteration = 0
      logical :: verbose = .false.
   end type trc_scf_entry_request_t

   type :: trc_scf_entry_result_t
    !! The three scalar results `scf_entry` hands back, converted to
    !! C-kind doubles/int at the same three call sites.
      real(dp) :: energy = 0.0_dp, e_xc = 0.0_dp
      integer :: niter = 0
   end type trc_scf_entry_result_t

contains

   pure integer function scf_space_nao(bb) result(n)
      !!
      !! The SIZE of the AO space the SCF-facing entries of this file read and
      !! write -- trc_nao, trc_density, trc_mo_coefficients, trc_mo_energies,
      !! trc_set_guess, trc_run_scf. `nao_sph` when the basis this box holds is
      !! spherical, `nao` (Cartesian) otherwise -- the same choice
      !! trc_scf_driver itself makes (trc_scf_driver.F90's own `sph`/`nao` split), so
      !! this is the one place that choice is restated at the C boundary rather
      !! than copied into every entry that needs it. The raw-basis-handle
      !! family (trc_basis_nao, trc_compute_1e, capi_fock and friends) does NOT
      !! use this: those operate on whatever `trc_basis_create*` built
      !! directly, which has no file to read a function_type from and so is
      !! never spherical (see trc_api.F90's `basis_build`, which always leaves
      !! `spherical` at its default .false.) -- `bb%b%nao` is already right
      !! for them, unconditionally.
      !!
      type(basis_box), intent(in) :: bb
      n = merge(bb%b%nao_sph, bb%b%nao, bb%b%spherical)
   end function scf_space_nao

   function trc_basis_create(nshell, maxnp, l, nprim, exps, coefs, centres, &
                               natm, zatm, ratm, handle) &
      result(status) bind(c, name="trc_basis_create")
      !!
      !! Build a basis from flat per-shell arrays.
      !!
      !! `centres` is (3, nshell) and `exps`/`coefs` are (maxnp, nshell), both in
      !! Fortran order -- which for C means column-major, i.e. the fastest index is
      !! the first. A C caller writing exps[shell][prim] has it transposed; the
      !! header comment says so rather than the library guessing.
      !!
      integer(c_int), value :: nshell, maxnp, natm
      integer(c_int), intent(in) :: l(nshell), nprim(nshell)
      real(c_double), intent(in) :: exps(maxnp, nshell), coefs(maxnp, nshell)
      real(c_double), intent(in) :: centres(3, nshell)
      real(c_double), intent(in) :: zatm(natm), ratm(3, natm)
      type(c_ptr), intent(out) :: handle
      integer(c_int) :: status

      type(basis_box), pointer :: box
      integer :: i

      status = TRC_ERR_BADARG
      handle = c_null_ptr
      if (nshell <= 0 .or. natm <= 0 .or. maxnp <= 0) return
      do i = 1, nshell
         if (nprim(i) < 1 .or. nprim(i) > maxnp) return
         if (l(i) < 0) return
      end do

      allocate (box)
      call box%b%build(int(nshell), int(l), int(nprim), &
                       real(exps, dp), real(coefs, dp), real(centres, dp), &
                       int(natm), real(zatm, dp), real(ratm, dp), int(maxnp))
      call box%b%to_device()
      handle = c_loc(box)
      status = TRC_OK
   end function trc_basis_create

   function trc_basis_destroy(handle) result(status) &
      bind(c, name="trc_basis_destroy")
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(basis_box), pointer :: box
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, box)
      call box%b%release()
      deallocate (box)
      status = TRC_OK
   end function trc_basis_destroy

   function trc_basis_nao(handle, nao) result(status) &
      bind(c, name="trc_basis_nao")
      !! Number of atomic orbitals, so a caller can size its own output buffers.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nao
      integer(c_int) :: status
      type(basis_box), pointer :: box
      nao = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, box)
      nao = int(box%b%nao, c_int)
      status = TRC_OK
   end function trc_basis_nao

   function trc_pairs_create(basis, thresh, handle) result(status) &
      bind(c, name="trc_pairs_create")
      type(c_ptr), value :: basis
      real(c_double), value :: thresh
      type(c_ptr), intent(out) :: handle
      integer(c_int) :: status
      type(basis_box), pointer :: bb
      type(pairs_box), pointer :: pb
      handle = c_null_ptr
      status = TRC_ERR_NULL
      if (.not. c_associated(basis)) return
      call c_f_pointer(basis, bb)
      allocate (pb)
      call pb%p%build(bb%b, real(thresh, dp))
      call pb%p%to_device()
      handle = c_loc(pb)
      status = TRC_OK
   end function trc_pairs_create

   function trc_pairs_destroy(handle) result(status) &
      bind(c, name="trc_pairs_destroy")
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(pairs_box), pointer :: pb
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, pb)
      call pb%p%release()
      deallocate (pb)
      status = TRC_OK
   end function trc_pairs_destroy

   function trc_pairs_count(handle, npair) result(status) &
      bind(c, name="trc_pairs_count")
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: npair
      integer(c_int) :: status
      type(pairs_box), pointer :: pb
      npair = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, pb)
      npair = int(pb%p%npair, c_int)
      status = TRC_OK
   end function trc_pairs_count

   function trc_compute_1e(basis, pairs, smat, tmat, vmat) result(status) &
      bind(c, name="trc_compute_1e")
      !!
      !! S, T and V into caller-provided host buffers of nao*nao each.
      !!
      !! The buffers are host memory and the library copies the result back. A
      !! device-pointer variant belongs here later for a caller already holding
      !! device memory; it is a second entry point, not a flag, because getting
      !! the two confused is a segfault rather than a wrong answer.
      !!
      !! COVARIANT under `basis`'s own ao_norm_kind (set through
      !! trc_set_ao_norm on a context that lent this handle via
      !! trc_context_basis; a raw trc_basis_create* handle is always
      !! TRC_AO_NORM_SHELL and this is then a no-op): S_out = N S N, same
      !! for T and V.
      type(c_ptr), value :: basis, pairs
      real(c_double), intent(out) :: smat(*), tmat(*), vmat(*)
      integer(c_int) :: status
      type(basis_box), pointer :: bb
      type(pairs_box), pointer :: pb
      real(dp), allocatable :: s(:, :), t(:, :), v(:, :), nrm(:)
      integer :: n

      status = TRC_ERR_NULL
      if (.not. c_associated(basis) .or. .not. c_associated(pairs)) return
      call c_f_pointer(basis, bb)
      call c_f_pointer(pairs, pb)
      n = bb%b%nao
      allocate (s(n, n), t(n, n), v(n, n))
      !$acc enter data create(s, t, v)
      call trc_1e(bb%b, pb%p, s, t, v)
      !$acc update self(s, t, v)
      !$acc exit data delete(s, t, v)
      if (bb%ao_norm_kind == TRC_AO_NORM_UNIT) then
         allocate (nrm(n))
         call ao_norm_vector(bb%b%nshell, bb%b%sh_l, bb%b%sh_ao, n, bb%ao_norm_kind, nrm)
         call ao_norm_scale_cov(nrm, s)
         call ao_norm_scale_cov(nrm, t)
         call ao_norm_scale_cov(nrm, v)
         deallocate (nrm)
      end if
      smat(1:n*n) = reshape(s, [n*n])
      tmat(1:n*n) = reshape(t, [n*n])
      vmat(1:n*n) = reshape(v, [n*n])
      deallocate (s, t, v)
      status = TRC_OK
   end function trc_compute_1e

   function trc_compute_df2c(aux, jmat) result(status) &
      bind(c, name="trc_compute_df2c")
      type(c_ptr), value :: aux
      real(c_double), intent(out) :: jmat(*)
      integer(c_int) :: status
      type(basis_box), pointer :: ab
      real(dp), allocatable :: j(:, :)
      integer :: n

      status = TRC_ERR_NULL
      if (.not. c_associated(aux)) return
      call c_f_pointer(aux, ab)
      n = ab%b%nao
      allocate (j(n, n))
      !$acc enter data create(j)
      call trc_df_2c(ab%b, j)
      !$acc update self(j)
      !$acc exit data delete(j)
      jmat(1:n*n) = reshape(j, [n*n])
      deallocate (j)
      status = TRC_OK
   end function trc_compute_df2c

   function trc_compute_df3c(basis, pairs, aux, tens) result(status) &
      bind(c, name="trc_compute_df3c")
      type(c_ptr), value :: basis, pairs, aux
      real(c_double), intent(out) :: tens(*)
      integer(c_int) :: status
      type(basis_box), pointer :: bb, ab
      type(pairs_box), pointer :: pb
      real(dp), allocatable :: t(:, :, :)
      integer :: n, m

      status = TRC_ERR_NULL
      if (.not. c_associated(basis) .or. .not. c_associated(pairs) &
          .or. .not. c_associated(aux)) return
      call c_f_pointer(basis, bb)
      call c_f_pointer(pairs, pb)
      call c_f_pointer(aux, ab)
      n = bb%b%nao
      m = ab%b%nao
      allocate (t(n, n, m))
      !$acc enter data create(t)
      call trc_df_3c(bb%b, pb%p, ab%b, t)
      !$acc update self(t)
      !$acc exit data delete(t)
      tens(1:int(n, int64)*n*m) = reshape(t, [n*n*m])
      deallocate (t)
      status = TRC_OK
   end function trc_compute_df3c

   function trc_basis_create_libcint(atm, natm, bas, nshell, env, nenv, &
                                     cartesian, handle) result(status) &
      bind(c, name="trc_basis_create_libcint")
      !!
      !! Build a basis straight from libcint's packed `atm`/`bas`/`env`.
      !!
      !! THIS IS THE ONE A HOST CODE ACTUALLY WANTS. Anything with a libcint
      !! backend already holds these three arrays, so the alternative -- unpacking
      !! them into per-shell arrays on the caller's side and handing those to
      !! `trc_basis_create` -- is a conversion written twice, once here and once in
      !! every caller, with two chances to disagree about normalisation.
      !!
      !! CARTESIAN ONLY. libcint's `bas` carries the angular form in KAPPA_OF and
      !! terco has no spherical transform; a spherical basis silently reinterpreted
      !! as Cartesian gives wrong numbers rather than an error, so the caller is
      !! required to state it and is refused if it is not Cartesian.
      !!
      integer(c_int), value :: natm, nshell, nenv, cartesian
      integer(c_int), intent(in) :: atm(*), bas(*)
      real(c_double), intent(in) :: env(*)
      type(c_ptr), intent(out) :: handle
      integer(c_int) :: status
      type(basis_box), pointer :: box

      handle = c_null_ptr
      status = TRC_ERR_BADARG
      if (natm <= 0 .or. nshell <= 0 .or. nenv <= 0) return
      if (cartesian == 0) then
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      allocate (box)
      call box%b%from_libcint(int(atm(1:6*natm)), int(natm), &
                              int(bas(1:8*nshell)), int(nshell), &
                              real(env(1:nenv), dp))
      call box%b%to_device()
      handle = c_loc(box)
      status = TRC_OK
   end function trc_basis_create_libcint

   function trc_basis_maxl(handle, maxl) result(status) &
      bind(c, name="trc_basis_maxl")
      !! Highest angular momentum in the basis, so a caller can decide whether to
      !! use this library at all before it builds anything expensive. The
      !! four-centre kernels stop at d and the caller has to fall back rather than
      !! get a wrong answer.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: maxl
      integer(c_int) :: status
      type(basis_box), pointer :: box
      maxl = -1
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, box)
      maxl = int(maxval(box%b%sh_l), c_int)
      status = TRC_OK
   end function trc_basis_maxl

   function trc_basis_shell_count(handle, nshell) result(status) &
      bind(c, name="trc_basis_shell_count")
      !!
      !! Shell-data accessors.
      !!
      !! A caller that already has its own basis-construction path (cyclone's
      !! GAMESS-to-terco converter is the motivating one) can otherwise check
      !! only the AO count and the final energy against its own input; these
      !! four let it read back the shells THIS handle actually holds, so a
      !! conversion bug shows up as a wrong exponent or coefficient instead of
      !! only a wrong energy several steps later. They work on ANY basis
      !! handle -- one built directly through trc_basis_create*/
      !! trc_basis_create_libcint, or borrowed from a context through
      !! trc_context_basis -- since both are the same `basis_box`.
      !!
      !! Caller-provided buffers with a size query first, as trc_hessian/
      !! trc_multipole_count already do: trc_basis_shell_count for NSHELL,
      !! then trc_basis_shell_info's three NSHELL-long buffers, and
      !! trc_basis_shell_max_primitives for MAXNP to size
      !! trc_basis_shell_primitives' two MAXNP*NSHELL buffers.
      !!
      !! Number of shells, so a caller can size trc_basis_shell_info's
      !! buffers. NOT split by decontraction (src/basis/trc_decontract.F90):
      !! that split lives inside trc_eri_t, built from a copy of this
      !! basis, and never touches the trc_basis_t this handle itself
      !! holds -- this is always the basis as the caller (or
      !! trc_basis_from_json) built it.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nshell
      integer(c_int) :: status
      type(basis_box), pointer :: box
      nshell = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, box)
      nshell = int(box%b%nshell, c_int)
      status = TRC_OK
   end function trc_basis_shell_count

   function trc_basis_shell_max_primitives(handle, maxnp) result(status) &
      bind(c, name="trc_basis_shell_max_primitives")
      !! The second dimension trc_basis_shell_primitives' exps/coefs
      !! buffers need (MAXNP*NSHELL each): the widest shell's own
      !! primitive count, box%b%maxnp -- the same bound
      !! trc_basis_create's own `maxnp` argument sets on the way in.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: maxnp
      integer(c_int) :: status
      type(basis_box), pointer :: box
      maxnp = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, box)
      maxnp = int(box%b%maxnp, c_int)
      status = TRC_OK
   end function trc_basis_shell_max_primitives

   function trc_basis_shell_info(handle, atom, l, nprim) result(status) &
      bind(c, name="trc_basis_shell_info")
      !! Per shell, into three caller buffers of trc_basis_shell_count's
      !! own NSHELL: ATOM is the 1-based index into trc_set_molecule's own
      !! atom order (0 for a shell on no atom -- a ghost/probe function;
      !! trc_api.F90's `sh_at`, matched by an exact coordinate hit against
      !! the atom list, same convention as every other 1-based index this
      !! library's own Fortran side uses, e.g. trc_pairlist_t's `p_i`/
      !! `p_j`). L is the angular momentum. NPRIM is the number of
      !! primitives actually retained: `basis_build` drops a primitive
      !! whose coefficient is exactly zero (a dead column of a general-
      !! contraction table) once, when the basis is built, so this is the
      !! count trc_basis_shell_primitives below actually fills, which can
      !! be smaller than whatever the caller's own input table listed for
      !! that shell.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: atom(*), l(*), nprim(*)
      integer(c_int) :: status
      type(basis_box), pointer :: box
      integer :: i, n
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, box)
      n = box%b%nshell
      do i = 1, n
         atom(i) = int(box%b%sh_at(i), c_int)
         l(i) = int(box%b%sh_l(i), c_int)
         nprim(i) = int(box%b%sh_np(i), c_int)
      end do
      status = TRC_OK
   end function trc_basis_shell_info

   function trc_basis_shell_primitives(handle, exps, coefs) result(status) &
      bind(c, name="trc_basis_shell_primitives")
      !! Per-shell exponents and contraction coefficients, each
      !! (MAXNP, NSHELL) in Fortran column-major order -- the SAME layout
      !! trc_basis_create's own `exps`/`coefs` arguments take -- sized
      !! from trc_basis_shell_max_primitives and trc_basis_shell_count. A
      !! primitive past a shell's own NPRIM (trc_basis_shell_info) is
      !! zero, exactly as a caller building a basis would pad a shorter
      !! shell in the same buffer.
      !!
      !! COEFFICIENTS: `basis_build` folds libcint's common_fac_sp into the
      !! STORED coefficient exactly once, on the way in
      !! (0.282094791773878143 for an s shell, 0.488602511902919921 for a
      !! p shell, 1 for l >= 2 -- AGENTS.md's "libcint's common_fac_sp
      !! normalisation is applied exactly once, in basis construction");
      !! this entry divides that one factor back out before handing the
      !! coefficient back, the same exact inverse
      !! test/trc_test_basis.F90's `unpack_basis` already relies on.
      !!
      !! WHAT THAT RECOVERS DEPENDS ON HOW THIS BASIS WAS BUILT.
      !! trc_basis_create/trc_basis_create_libcint call `build` directly
      !! on the caller's own coefficients with NOTHING else done to them,
      !! so for a handle built either way this is EXACTLY the caller's own
      !! input, unchanged -- the case cyclone's GAMESS-to-terco conversion
      !! check (the motivating one) is in: it builds its own arrays and
      !! can compare them here bit for bit.
      !!
      !! trc_set_basis_json/trc_basis_from_json is NOT that case:
      !! trc_basis_json.F90's own `read_element` renormalises every
      !! shell's coefficients to unit primitive AND unit contraction
      !! self-overlap (its own `normalise`, BSE's/pyscf's own convention)
      !! BEFORE handing them to `build`, which folds common_fac_sp in on
      !! top of THAT. Undoing only the common_fac_sp fold then does not
      !! reach the JSON file's own literal number -- a caller on that path
      !! sees terco's fully renormalised coefficient instead (exponents
      !! are untouched either way, since `normalise` only rescales `c`).
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: exps(*), coefs(*)
      integer(c_int) :: status
      type(basis_box), pointer :: box
      integer :: i, k, n, mnp, off
      real(dp) :: unfold
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, box)
      n = box%b%nshell
      mnp = box%b%maxnp
      do i = 1, n
         select case (box%b%sh_l(i))
         case (0)
            unfold = 1.0_dp/0.282094791773878143_dp
         case (1)
            unfold = 1.0_dp/0.488602511902919921_dp
         case default
            unfold = 1.0_dp
         end select
         off = (i - 1)*mnp
         do k = 1, mnp
            exps(off + k) = real(box%b%sh_e(k, i), c_double)
            coefs(off + k) = real(box%b%sh_c(k, i)*unfold, c_double)
         end do
      end do
      status = TRC_OK
   end function trc_basis_shell_primitives

   function trc_basis_is_spherical(handle, spherical) result(status) &
      bind(c, name="trc_basis_is_spherical")
      !! Non-zero if this basis handle's shells are spherical rather than
      !! Cartesian -- box%b%spherical, set by trc_basis_from_json from a
      !! JSON basis's own function_type, the same field trc_is_spherical
      !! reads off a context's current basis (see that entry's own
      !! comment for what it changes downstream). This is the basis-
      !! handle-level answer, for a caller that holds the handle directly
      !! rather than the context it came from -- trc_context_basis hands
      !! out exactly that handle.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: spherical
      integer(c_int) :: status
      type(basis_box), pointer :: box
      spherical = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, box)
      spherical = merge(1_c_int, 0_c_int, box%b%spherical)
      status = TRC_OK
   end function trc_basis_is_spherical

   function trc_max_angular_momentum(eri_lmax, df_lmax, df_lmax_aux) result(status) &
      bind(c, name="trc_max_angular_momentum")
      !! The angular-momentum ceilings THIS build was compiled for, so a host
      !! can check a basis against them instead of hard-coding them: the
      !! four-centre ERIs / SCF (TERCO_LMAX: 2 by default, 3 for f), and the
      !! density-fitting orbital and auxiliary bases (TERCO_DF_LMAX; the
      !! auxiliary one is one higher). Compare with trc_basis_maxl.
      integer(c_int), intent(out) :: eri_lmax, df_lmax, df_lmax_aux
      integer(c_int) :: status
      eri_lmax = int(TRC_ERI_LMAX, c_int)
      df_lmax = int(DF_LMAX, c_int)
      df_lmax_aux = int(DF_LMAX_AUX, c_int)
      status = TRC_OK
   end function trc_max_angular_momentum

   function trc_multipole_count() result(n) &
      bind(c, name="trc_multipole_count")
      !! Number of Cartesian multipole components, so a caller can size its buffer
      !! without hardcoding 39 and drifting when the operator order changes.
      !! Named for what it counts rather than `trc_nmult`, which collides with the
      !! parameter of that name it returns.
      integer(c_int) :: n
      n = int(TRC_NMULT, c_int)
   end function trc_multipole_count

   function trc_compute_multipoles(basis, pairs, origin, mmat) result(status) &
      bind(c, name="trc_compute_multipoles")
      !!
      !! Cartesian multipoles through the octupole about `origin`, into a caller
      !! buffer of nao*nao*trc_nmult(). Component index is slowest, matching the
      !! Fortran (nao, nao, ncomp).
      !!
      !! COVARIANT under `basis`'s own ao_norm_kind, one component at a
      !! time (see trc_compute_1e).
      type(c_ptr), value :: basis, pairs
      real(c_double), intent(in)  :: origin(3)
      real(c_double), intent(out) :: mmat(*)
      integer(c_int) :: status
      type(basis_box), pointer :: bb
      type(pairs_box), pointer :: pb
      real(dp), allocatable :: m(:, :, :), nrm(:)
      integer :: n, k
      integer(int64) :: ntot

      status = TRC_ERR_NULL
      if (.not. c_associated(basis) .or. .not. c_associated(pairs)) return
      call c_f_pointer(basis, bb)
      call c_f_pointer(pairs, pb)
      n = bb%b%nao
      ntot = int(n, int64)*int(n, int64)*int(TRC_NMULT, int64)
      allocate (m(n, n, TRC_NMULT))
      !$acc enter data create(m)
      call trc_multipoles(bb%b, pb%p, real(origin, dp), m)
      !$acc update self(m)
      !$acc exit data delete(m)
      if (bb%ao_norm_kind == TRC_AO_NORM_UNIT) then
         allocate (nrm(n))
         call ao_norm_vector(bb%b%nshell, bb%b%sh_l, bb%b%sh_ao, n, bb%ao_norm_kind, nrm)
         do k = 1, TRC_NMULT
            call ao_norm_scale_cov(nrm, m(:, :, k))
         end do
         deallocate (nrm)
      end if
      mmat(1:ntot) = reshape(m, [ntot])
      deallocate (m)
      status = TRC_OK
   end function trc_compute_multipoles

   function trc_eri_create(basis, thresh, handle) result(status) &
      bind(c, name="trc_eri_create")
      !!
      !! The four-centre ERI object: Schwarz bounds, the binned pair list and the
      !! primitive-pair data, built once per geometry and reused by every Fock
      !! build. This is the expensive handle -- creating one per SCF iteration
      !! would throw away the whole point of the container.
      !!
      !! The four-centre engine for `basis` at screening threshold `thresh`.
      !! TRC_ERR_UNSUPPORTED, and no handle, when the basis has a shell
      !! above this build's four-centre ceiling (trc_max_angular_momentum).
      type(c_ptr), value :: basis
      real(c_double), value :: thresh
      type(c_ptr), intent(out) :: handle
      integer(c_int) :: status
      type(basis_box), pointer :: bb
      type(eri_box), pointer :: eb
      handle = c_null_ptr
      status = TRC_ERR_NULL
      if (.not. c_associated(basis)) return
      call c_f_pointer(basis, bb)
      ! No context to carry a message: the status alone says the basis is
      ! above this build's four-centre kernels (trc_max_angular_momentum).
      status = TRC_ERR_UNSUPPORTED
      if (len(eri_lmax_refusal(bb%b)) > 0) return
      allocate (eb)
      call eb%e%build(bb%b, real(thresh, dp))
      handle = c_loc(eb)
      status = TRC_OK
   end function trc_eri_create

   function trc_eri_destroy(handle) result(status) &
      bind(c, name="trc_eri_destroy")
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(eri_box), pointer :: eb
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, eb)
      call eb%e%release()
      deallocate (eb)
      status = TRC_OK
   end function trc_eri_destroy

   function capi_fock(eri, basis, dmat, gmat, jfac, kfac, dscreen, omega) &
      result(status) bind(c, name="trc_fock")
      !!
      !! G = j*J - k*K/2 for one density. Host buffers of nao*nao each.
      !!
      !! `jfac` and `kfac` are passed by value and are NOT optional here: an
      !! optional argument has no C representation, and a caller that wants plain
      !! Hartree-Fock passes 1 and 1. Making them mandatory at the boundary also
      !! means a Kohn-Sham caller cannot forget them and silently get HF.
      !!
      !! CONTRAVARIANT in (dmat), COVARIANT out (gmat), under `basis`'s own
      !! ao_norm_kind: this is GAMESS's own main caller (its Fock/J/K
      !! build, run_Fockbuild's role in hpcchem_driver.src), so it is wired
      !! rather than left at TRC_AO_NORM_SHELL like the entries the "not
      !! wired" list below still names. See fock_scale_in/fock_scale_out
      !! for why SHELL mode still costs nothing extra.
      type(c_ptr), value :: eri, basis
      real(c_double), intent(in)  :: dmat(*)
      real(c_double), intent(out) :: gmat(*)
      real(c_double), value :: jfac, kfac
      integer(c_int), value :: dscreen
      !! Nonzero to weight the Schwarz bound by the density (an SCF), zero for
      !! the plain Schwarz screen (a coupled-perturbed solve, whose trial
      !! vector the solver drives to zero -- a density-keyed screen tightens
      !! as it does and the operator stops being a fixed linear map).
      !! An int rather than a logical: Fortran's logical has no guaranteed C
      !! representation and c_bool is one byte against C's four-byte int.
      real(c_double), value :: omega
      !! Range-separation parameter, bohr^-1; zero is the ordinary Coulomb
      !! operator. See eri%fock.
      integer(c_int) :: status
      type(basis_box), pointer :: bb
      type(eri_box), pointer :: eb
      integer :: n
      real(dp), allocatable :: nrm(:), dscratch(:, :)
      type(trc_fock_scale_t) :: scale

      status = TRC_ERR_NULL
      if (.not. c_associated(eri) .or. .not. c_associated(basis)) return
      if (.not. (omega >= 0.0_c_double)) then
         ! A negative omega reaches trc_eri.F90's `error stop`, which kills
         ! the host process; a NaN omega returns TRC_OK with an unattenuated
         ! K (the `ow < 0` guard there never fires for NaN). Catch both at
         ! the boundary instead. No context handle here (only `eri`/`basis`
         ! boxes), so -- as with `trc_fock_many`'s own `ndens < 1` check,
         ! below -- there is nowhere to stash a message; the status code is
         ! the whole report.
         status = TRC_ERR_BADARG
         return
      end if
      call c_f_pointer(basis, bb)
      call c_f_pointer(eri, eb)
      n = bb%b%nao
      scale%jfac = real(jfac, dp)
      scale%kfac = real(kfac, dp)
      scale%dscreen = dscreen /= 0
      scale%omega = real(omega, dp)
      if (bb%ao_norm_kind == TRC_AO_NORM_UNIT) then
         call fock_scale_in(bb, n, dmat, nrm, dscratch)
         call fock_shaped(bb%b, eb%e, n, dscratch, gmat, scale)
         call fock_scale_out(nrm, n, gmat)
      else
         ! The zero-copy path, untouched: `dmat` and `gmat` are sequence
         ! associated straight into the caller's own memory (see the
         ! comment on `fock_shaped` below), which is exactly why SHELL
         ! mode -- the default, so every existing caller -- pays nothing
         ! for this entry existing.
         call fock_shaped(bb%b, eb%e, n, dmat, gmat, scale)
      end if
      status = TRC_OK
   end function capi_fock

   subroutine fock_scale_in(bb, n, dmat, nrm, dscratch)
      !! UNIT mode only, shared by capi_fock and trc_fock_nosym (identical
      !! (n,n) shape): copies `dmat` -- never mutated, it is the caller's --
      !! into a host scratch array and scales THAT to terco's own convention,
      !! D_terco = N D_GAMESS N. One O(n^2) copy against an O(n^4) Fock build.
      type(basis_box), intent(in) :: bb
      integer, intent(in) :: n
      real(c_double), intent(in) :: dmat(*)
      real(dp), allocatable, intent(out) :: nrm(:), dscratch(:, :)
      allocate (nrm(n), dscratch(n, n))
      call ao_norm_vector(bb%b%nshell, bb%b%sh_l, bb%b%sh_ao, n, bb%ao_norm_kind, nrm)
      dscratch = reshape(real(dmat(1:n*n), dp), [n, n])
      call ao_norm_scale_cov(nrm, dscratch)
   end subroutine fock_scale_in

   subroutine fock_scale_out(nrm, n, gmat)
      !! UNIT mode only: `gmat` is terco's own to write (intent(out) at the C
      !! boundary, so whatever was in the caller's buffer before this call is
      !! already gone), so scaling it after the build, in place, costs nothing
      !! the build itself did not already cost -- G_GAMESS = N G_terco N.
      real(dp), intent(in) :: nrm(:)
      integer, intent(in) :: n
      real(c_double), intent(inout) :: gmat(*)
      real(dp) :: g(n, n)
      g = reshape(real(gmat(1:n*n), dp), [n, n])
      call ao_norm_scale_cov(nrm, g)
      gmat(1:n*n) = real(reshape(g, [n*n]), c_double)
   end subroutine fock_scale_out

   subroutine fock_shaped(b, e, n, d, g, scale)
      !!
      !! NO COPY in TRC_AO_NORM_SHELL, the default. `dmat` and `gmat` arrive as
      !! assumed-size, and handing an assumed-size actual to an explicit-shape
      !! `(n, n)` dummy is sequence association -- the callee addresses the
      !! caller's memory directly.
      !!
      !! The first version reshaped both into allocatable locals, which at 2773
      !! functions is four passes over 61 MB per Fock build for nothing. Reshaping
      !! is the obvious way to write this and the obvious way is wrong: the bytes
      !! are already contiguous and already in the right order, so all the copy
      !! bought was a second name for them. TRC_AO_NORM_UNIT is the one case that
      !! DOES need its own copy (fock_scale_in/fock_scale_out, above, called from
      !! capi_fock and trc_fock_nosym before/after this): an O(n^2) price only a
      !! caller who opted into UNIT mode pays, against an O(n^4) build.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: e
      integer, intent(in) :: n
      real(dp), intent(in)  :: d(n, n)
      real(dp), intent(out) :: g(n, n)
      type(trc_fock_scale_t), intent(in) :: scale
      call e%fock(b, d, g, &
           opts=trc_fock_options_t(k_scale=scale%kfac, j_scale=scale%jfac, &
                     density_screen=scale%dscreen, omega=scale%omega))
   end subroutine fock_shaped

   function trc_fock_many(eri, basis, ndens, dmats, gmats, jfac, kfac, dscreen, omega) &
      result(status) bind(c, name="trc_fock_many")
      !!
      !! N densities in one pass over the integrals.
      !!
      !! `dmats` and `gmats` are (ndens, nao, nao) with the DENSITY INDEX FASTEST,
      !! which is the layout the kernel wants and not the one a C caller would
      !! guess. Phase 2 measured the alternative: with the density index slowest
      !! the N atomic updates for one (mu,nu) sit nao^2 apart and the batch stops
      !! paying past N = 4. The layout is part of the contract, so it is stated
      !! here rather than transposed silently.
      !!
      !! CONTRAVARIANT in, COVARIANT out, under `basis`'s own ao_norm_kind
      !! -- see capi_fock; the density-index-fastest layout means the
      !! UNIT-mode scaling here is its own small routines
      !! (fock_many_scale_in/out) rather than a reuse of fock_scale_in/out.
      type(c_ptr), value :: eri, basis
      integer(c_int), value :: ndens
      real(c_double), intent(in)  :: dmats(*)
      real(c_double), intent(out) :: gmats(*)
      real(c_double), value :: jfac, kfac
      integer(c_int), value :: dscreen
      real(c_double), value :: omega
      !! See capi_fock.
      integer(c_int) :: status
      type(basis_box), pointer :: bb
      type(eri_box), pointer :: eb
      integer :: n
      real(dp), allocatable :: nrm(:), dscratch(:, :, :)
      type(trc_fock_scale_t) :: scale

      status = TRC_ERR_NULL
      if (.not. c_associated(eri) .or. .not. c_associated(basis)) return
      if (ndens < 1) then
         status = TRC_ERR_BADARG
         return
      end if
      if (.not. (omega >= 0.0_c_double)) then
         ! See capi_fock's own omega check.
         status = TRC_ERR_BADARG
         return
      end if
      call c_f_pointer(basis, bb)
      call c_f_pointer(eri, eb)
      n = bb%b%nao
      scale%jfac = real(jfac, dp)
      scale%kfac = real(kfac, dp)
      scale%dscreen = dscreen /= 0
      scale%omega = real(omega, dp)
      if (bb%ao_norm_kind == TRC_AO_NORM_UNIT) then
         call fock_many_scale_in(bb, int(ndens), n, dmats, nrm, dscratch)
         call fock_many_shaped(bb%b, eb%e, int(ndens), n, dscratch, gmats, scale)
         call fock_many_scale_out(nrm, int(ndens), n, gmats)
      else
         call fock_many_shaped(bb%b, eb%e, int(ndens), n, dmats, gmats, scale)
      end if
      status = TRC_OK
   end function trc_fock_many

   subroutine fock_many_shaped(b, e, nd, n, d, g, scale)
      !! As `fock_shaped`, and for the same reason -- the batch is the case where
      !! the copy would have hurt most, being N times the size (in SHELL mode;
      !! UNIT mode already pays for a copy every entry that wires it, so this
      !! one is no different in kind, only in the extra `nd` loop).
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: e
      integer, intent(in) :: nd, n
      real(dp), intent(in)  :: d(nd, n, n)
      real(dp), intent(out) :: g(nd, n, n)
      type(trc_fock_scale_t), intent(in) :: scale
      call e%fock_many(b, nd, d, g, k_scale=scale%kfac, j_scale=scale%jfac, &
                       density_screen=scale%dscreen, omega=scale%omega)
   end subroutine fock_many_shaped

   subroutine fock_many_scale_in(bb, nd, n, dmats, nrm, dscratch)
      !! UNIT mode only: as `fock_scale_in`, but `dmats` is (ndens, nao, nao)
      !! with the DENSITY INDEX FASTEST (trc_fock_many's own layout comment
      !! above), so every one of the `nd` densities gets the SAME `nrm(i)*
      !! nrm(j)` -- one basis, one scale, `nd` copies of it in the array.
      type(basis_box), intent(in) :: bb
      integer, intent(in) :: nd, n
      real(c_double), intent(in) :: dmats(*)
      real(dp), allocatable, intent(out) :: nrm(:), dscratch(:, :, :)
      integer :: i, j
      allocate (nrm(n), dscratch(nd, n, n))
      call ao_norm_vector(bb%b%nshell, bb%b%sh_l, bb%b%sh_ao, n, bb%ao_norm_kind, nrm)
      dscratch = reshape(real(dmats(1:nd*n*n), dp), [nd, n, n])
      do j = 1, n
         do i = 1, n
            dscratch(:, i, j) = dscratch(:, i, j)*nrm(i)*nrm(j)
         end do
      end do
   end subroutine fock_many_scale_in

   subroutine fock_many_scale_out(nrm, nd, n, gmats)
      !! UNIT mode only: as `fock_scale_out`, `nd` densities at a time.
      real(dp), intent(in) :: nrm(:)
      integer, intent(in) :: nd, n
      real(c_double), intent(inout) :: gmats(*)
      real(dp), allocatable :: g(:, :, :)
      integer :: i, j
      allocate (g(nd, n, n))
      g = reshape(real(gmats(1:nd*n*n), dp), [nd, n, n])
      do j = 1, n
         do i = 1, n
            g(:, i, j) = g(:, i, j)*nrm(i)*nrm(j)
         end do
      end do
      gmats(1:nd*n*n) = real(reshape(g, [nd*n*n]), c_double)
   end subroutine fock_many_scale_out

   function trc_fock_nosym(eri, basis, dmat, gmat, dscreen) result(status) &
      bind(c, name="trc_fock_nosym")
      !!
      !! The same build for a density that is NOT symmetric.
      !!
      !! A separate entry point rather than a flag on `trc_fock`, for the reason
      !! the Fortran side gives: the folded eight-fold digestion assumes
      !! D(mu,nu) = D(nu,mu), and a caller that passes an antisymmetric response
      !! density to the folded path gets a plausible wrong answer with no
      !! diagnostic. Two names cannot be confused by accident.
      !!
      !! CONTRAVARIANT in, COVARIANT out, exactly as capi_fock -- the
      !! diagonal congruence ao_norm_scale_cov/fock_scale_in apply does not
      !! care whether `dmat` is symmetric, so nothing here differs from
      !! the symmetric entry beyond which shared routines it reuses.
      type(c_ptr), value :: eri, basis
      real(c_double), intent(in)  :: dmat(*)
      real(c_double), intent(out) :: gmat(*)
      integer(c_int), value :: dscreen
      integer(c_int) :: status
      type(basis_box), pointer :: bb
      type(eri_box), pointer :: eb
      integer :: n
      real(dp), allocatable :: nrm(:), dscratch(:, :)

      status = TRC_ERR_NULL
      if (.not. c_associated(eri) .or. .not. c_associated(basis)) return
      call c_f_pointer(basis, bb)
      call c_f_pointer(eri, eb)
      n = bb%b%nao
      if (bb%ao_norm_kind == TRC_AO_NORM_UNIT) then
         call fock_scale_in(bb, n, dmat, nrm, dscratch)
         call fock_nosym_shaped(bb%b, eb%e, n, dscratch, gmat, dscreen /= 0)
         call fock_scale_out(nrm, n, gmat)
      else
         call fock_nosym_shaped(bb%b, eb%e, n, dmat, gmat, dscreen /= 0)
      end if
      status = TRC_OK
   end function trc_fock_nosym

   subroutine fock_nosym_shaped(b, e, n, d, g, dscreen)
      !! As `fock_shaped`.
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: e
      integer, intent(in) :: n
      real(dp), intent(in)  :: d(n, n)
      real(dp), intent(out) :: g(n, n)
      logical, intent(in) :: dscreen
      call e%fock_nosym(b, d, g, density_screen=dscreen)
   end subroutine fock_nosym_shaped


   function capi_scf(basis, nalpha, nbeta, functional, grid_level, conv_energy, &
                     conv_density, max_iter, dguess, verbose, energy, e_xc, dmat, eps, &
                     niter) result(status) bind(c, name="trc_scf")
      !!
      !! The whole SCF: Hartree-Fock when `functional` is empty, Kohn-Sham
      !! otherwise; restricted when nalpha == nbeta, unrestricted otherwise, so
      !! `nspin` is 1 or 2 accordingly and the caller sizes `dmat` and `eps` as
      !! (nao, nao, nspin) and (nao, nspin). `dguess` may be NULL for the core
      !! guess, or point at a (nao, nao, nspin) density -- for a restricted
      !! case the total density, for an unrestricted one alpha then beta.
      !!
      !! `functional` is a NUL-terminated C string; names are the ones
      !! trc_xc_functional knows. `grid_level` is 0 to 9 in metalquicha's sense.
      !! `verbose` non-zero prints one line per iteration -- energy, its change
      !! and the RMS density change -- to standard output, since the iteration
      !! is otherwise invisible to a caller that only sees the final energy.
      !! A non-converged SCF returns TRC_ERR_NOCONV with the last energy and
      !! density filled in, so the caller can decide what that is worth.
      !!
      type(c_ptr), value :: basis
      integer(c_int), value :: nalpha, nbeta, grid_level, max_iter, verbose
      character(kind=c_char), intent(in) :: functional(*)
      real(c_double), value :: conv_energy, conv_density
      type(c_ptr), value :: dguess
      real(c_double), intent(out) :: energy, e_xc
      real(c_double), intent(out) :: dmat(*), eps(*)
      integer(c_int), intent(out) :: niter
      integer(c_int) :: status
      type(trc_scf_entry_request_t) :: req
      type(trc_scf_entry_result_t) :: res_out
      req%nalpha = int(nalpha)
      req%nbeta = int(nbeta)
      req%grid_level = int(grid_level)
      req%conv_energy = real(conv_energy, dp)
      req%conv_density = real(conv_density, dp)
      req%max_iteration = int(max_iter)
      req%verbose = verbose /= 0
      status = scf_entry(basis, functional, req, dguess, res_out, dmat, eps)
      energy = real(res_out%energy, c_double)
      e_xc = real(res_out%e_xc, c_double)
      niter = int(res_out%niter, c_int)
   end function capi_scf

   function capi_scf_mpi(fcomm, basis, nalpha, nbeta, functional, grid_level, conv_energy, &
                         conv_density, max_iter, dguess, verbose, energy, e_xc, dmat, eps, &
                         niter) result(status) bind(c, name="trc_scf_mpi")
      !!
      !! The same SCF run collectively by every rank of a communicator: the
      !! Fock build, the XC batches and the grid partition are split across
      !! the ranks and every rank returns the identical result. `fcomm` is the
      !! Fortran handle of the communicator (MPI_Comm_c2f from C, or the
      !! integer a Fortran caller holds), and every rank of it must call this
      !! together, because building terco's own communicator from it duplicates
      !! it. Each rank binds its own device before anything else -- the caller
      !! does not.
      !!
      !! ANY intra-communicator is accepted, not just MPI_COMM_WORLD: this is
      !! what lets GAMESS hand in DDI's compute communicator, whose data-server
      !! ranks never call here at all, and what lets a fragment method hand in
      !! a per-fragment sub-communicator later. -1 is trc_scf on one rank in
      !! any build; in a build without MPI every other handle is also the
      !! single rank there is, because that is what pic-mpi's serial backend's
      !! comm_from_handle gives back.
      !!
      integer(c_int), value :: fcomm
      type(c_ptr), value :: basis
      integer(c_int), value :: nalpha, nbeta, grid_level, max_iter, verbose
      character(kind=c_char), intent(in) :: functional(*)
      real(c_double), value :: conv_energy, conv_density
      type(c_ptr), value :: dguess
      real(c_double), intent(out) :: energy, e_xc
      real(c_double), intent(out) :: dmat(*), eps(*)
      integer(c_int), intent(out) :: niter
      integer(c_int) :: status
      type(comm_t) :: comm
      logical :: collective
      type(trc_scf_entry_request_t) :: req
      type(trc_scf_entry_result_t) :: res_out
      call trc_build_comm(fcomm, comm, collective, status)
      if (status /= TRC_OK) then
         energy = 0.0_c_double
         e_xc = 0.0_c_double
         niter = 0
         return
      end if
      req%nalpha = int(nalpha)
      req%nbeta = int(nbeta)
      req%grid_level = int(grid_level)
      req%conv_energy = real(conv_energy, dp)
      req%conv_density = real(conv_density, dp)
      req%max_iteration = int(max_iter)
      req%verbose = verbose /= 0
      if (.not. collective) then
         ! fcomm was -1: one rank, no communicator: trc_scf.
         status = scf_entry(basis, functional, req, dguess, res_out, dmat, eps)
      else
         status = scf_entry(basis, functional, req, dguess, res_out, dmat, eps, comm)
         call comm%finalize()
      end if
      energy = real(res_out%energy, c_double)
      e_xc = real(res_out%e_xc, c_double)
      niter = int(res_out%niter, c_int)
   end function capi_scf_mpi

   function capi_rimp2(fcomm, basis, aux, nfrozen, aux_block, e_os, e_ss) &
      result(status) bind(c, name="trc_rimp2")
      !!
      !! RI-MP2 on the orbitals of the last trc_scf (or trc_scf_mpi) on
      !! `basis`, which must have been restricted. `aux` is the auxiliary basis,
      !! made like any other through trc_basis_create*; `nfrozen` doubly
      !! occupied orbitals are left out of the correlation; `aux_block` bounds
      !! the depth of the three-index tensor held at once (0 for all of it).
      !! E_os and E_ss come back separately: MP2 is their sum, SCS and SOS are
      !! weights on them. `fcomm` is ANY intra-communicator's Fortran handle
      !! (see capi_scf_mpi); the occupied orbitals are split over its ranks and
      !! every rank gets the same numbers. -1 runs on one rank in any build.
      !!
      integer(c_int), value :: fcomm
      type(c_ptr), value :: basis, aux
      integer(c_int), value :: nfrozen, aux_block
      real(c_double), intent(out) :: e_os, e_ss
      integer(c_int) :: status
      type(basis_box), pointer :: bb, ab
      type(trc_pairlist_t) :: pl
      type(trc_rimp2_result_t) :: res
      type(comm_t) :: comm
      integer :: nblk
      logical :: collective

      e_os = 0.0_c_double
      e_ss = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(basis) .or. .not. c_associated(aux)) return
      call c_f_pointer(basis, bb)
      call c_f_pointer(aux, ab)
      status = TRC_ERR_BADARG
      if (.not. allocated(bb%cmo)) return           ! no SCF on this basis yet
      if (bb%nalpha /= bb%nbeta) return             ! restricted reference only
      if (nfrozen < 0 .or. nfrozen >= bb%nalpha) return
      call trc_build_comm(fcomm, comm, collective, status)
      if (status /= TRC_OK) return
      nblk = int(aux_block)
      if (nblk <= 0) nblk = ab%b%nao
      if (.not. ab%b%on_device) call ab%b%to_device()
      call pl%build(bb%b, 1.0e-12_dp)
      call pl%to_device()
      block
         type(trc_rimp2_options_t) :: rimp2_opts
         rimp2_opts%nfrozen = int(nfrozen)
         rimp2_opts%aux_block = nblk
         if (collective) then
            rimp2_opts%comm = comm
            rimp2_opts%has_comm = .true.
         end if
         call trc_rimp2_run(bb%b, ab%b, pl, bb%nalpha, bb%cmo(:, :, 1), bb%eps(:, 1), res, opts=rimp2_opts)
         if (collective) call comm%finalize()
      end block
      call pl%release()
      if (len_trim(res%message) > 0) then
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      e_os = real(res%e_os, c_double)
      e_ss = real(res%e_ss, c_double)
      status = TRC_OK
   end function capi_rimp2

   function scf_entry(basis, functional, req, dguess, res_out, dmat, eps, comm) result(status)
      !! `dguess` CONTRAVARIANT in, `dmat` CONTRAVARIANT out, `eps`
      !! invariant, under `basis`'s own ao_norm_kind -- wired for the same
      !! reason capi_fock is: this is the entry capi_scf/capi_scf_mpi both
      !! funnel through, and a UNIT-mode caller can reach it with a
      !! context-borrowed `basis` exactly as it can reach the Fock family.
      !! `req`/`res_out` (trc_scf_entry_request_t/trc_scf_entry_result_t,
      !! just above) carry the scalar knobs and results that used to be
      !! separate arguments -- the caller converts to/from C kinds.
      type(c_ptr), value :: basis
      character(kind=c_char), intent(in) :: functional(*)
      type(trc_scf_entry_request_t), intent(in) :: req
      type(c_ptr), value :: dguess
      type(trc_scf_entry_result_t), intent(out) :: res_out
      real(c_double), intent(out) :: dmat(*), eps(*)
      type(comm_t), intent(in), optional :: comm
      integer(c_int) :: status
      type(basis_box), pointer :: bb
      type(trc_scf_options_t) :: opts
      type(trc_scf_result_t) :: res
      real(c_double), pointer :: dg(:, :, :)
      real(dp), allocatable :: nrm(:), dgscratch(:, :, :)
      integer :: n, nspin, i, s, k
      logical :: unit_mode

      status = TRC_ERR_NULL
      res_out = trc_scf_entry_result_t()
      if (.not. c_associated(basis)) return
      call c_f_pointer(basis, bb)
      n = bb%b%nao
      status = TRC_ERR_BADARG
      if (req%nalpha < 0 .or. req%nbeta < 0 .or. req%nalpha + req%nbeta > 2*n) return
      if (req%grid_level < 0 .or. req%max_iteration < 1) return
      nspin = merge(2, 1, req%nalpha /= req%nbeta)
      unit_mode = bb%ao_norm_kind == TRC_AO_NORM_UNIT
      if (unit_mode) then
         allocate (nrm(n))
         call ao_norm_vector(bb%b%nshell, bb%b%sh_l, bb%b%sh_ao, n, bb%ao_norm_kind, nrm)
      end if

      opts%functional = ""
      do i = 1, len(opts%functional)
         if (functional(i) == c_null_char) exit
         opts%functional(i:i) = functional(i)
      end do
      opts%grid_level = req%grid_level
      opts%conv_energy = req%conv_energy
      opts%conv_density = req%conv_density
      opts%max_iteration = req%max_iteration
      opts%verbose = req%verbose

      if (c_associated(dguess)) then
         call c_f_pointer(dguess, dg, [n, n, nspin])
         if (unit_mode) then
            ! `dg` points at the CALLER's guess; copy before scaling so
            ! that guess is never touched, D_terco = N D_GAMESS N.
            allocate (dgscratch(n, n, nspin))
            dgscratch = real(dg, dp)
            do s = 1, nspin
               call ao_norm_scale_cov(nrm, dgscratch(:, :, s))
            end do
            call trc_scf_run(bb%b, req%nalpha, req%nbeta, opts, res, dguess=dgscratch, comm=comm)
            deallocate (dgscratch)
         else
            call trc_scf_run(bb%b, req%nalpha, req%nbeta, opts, res, dguess=real(dg, dp), comm=comm)
         end if
      else
         call trc_scf_run(bb%b, req%nalpha, req%nbeta, opts, res, comm=comm)
      end if
      if (len_trim(res%message) > 0 .and. res%iterations == 0) then
         status = TRC_ERR_UNSUPPORTED   ! an unknown functional, or a grid that would not build
         return
      end if

      res_out%energy = res%energy
      res_out%e_xc = res%e_xc
      res_out%niter = res%iterations
      ! `res%dmat` is terco's own SCF result, in terco's own convention --
      ! scale a COPY (D_GAMESS = N^-1 D_terco N^-1) for the caller-facing
      ! `dmat` and keep `res%dmat` itself untouched for the orbitals kept
      ! below (bb%cmo/bb%eps stay terco-native; trc_run_rimp2 needs them
      ! that way).
      if (unit_mode) then
         block
            real(dp), allocatable :: dscratch(:, :, :)
            allocate (dscratch(n, n, nspin))
            dscratch = res%dmat
            do s = 1, nspin
               call ao_norm_scale_contra(nrm, dscratch(:, :, s))
            end do
            k = 0
            do s = 1, nspin
               do i = 1, n*n
                  k = k + 1
                  dmat(k) = real(dscratch(mod(i - 1, n) + 1, (i - 1)/n + 1, s), c_double)
               end do
            end do
            deallocate (dscratch)
         end block
      else
         k = 0
         do s = 1, nspin
            do i = 1, n*n
               k = k + 1
               dmat(k) = real(res%dmat(mod(i - 1, n) + 1, (i - 1)/n + 1, s), c_double)
            end do
         end do
      end if
      k = 0
      do s = 1, nspin
         do i = 1, n
            k = k + 1
            eps(k) = real(res%eps(i, s), c_double)
         end do
      end do
      ! Keep the orbitals for a correlated step; the copies above are done.
      if (allocated(bb%cmo)) deallocate (bb%cmo, bb%eps)
      call move_alloc(res%cmo, bb%cmo)
      call move_alloc(res%eps, bb%eps)
      bb%nalpha = req%nalpha
      bb%nbeta = req%nbeta
      status = merge(TRC_OK, TRC_ERR_NOCONV, res%converged)
   end function scf_entry


   function trc_create(handle) result(status) bind(c, name="trc_create")
      !! ======================================================================
      !! The context surface
      !! ======================================================================
      type(c_ptr), intent(out) :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      allocate (cx)
      ! Symmetry is opt-in: a fresh context's request is off
      ! (trc_sym_request_t's own default), so no existing caller's run or
      ! output frame changes. trc_set_symmetry(h, "on") asks for it.
      handle = c_loc(cx)
      status = TRC_OK
   end function trc_create

   function trc_destroy(handle) result(status) bind(c, name="trc_destroy")
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      call drop_eri(cx)
      call drop_input_frame_handles(cx)
      if (cx%df_fit_ok) call cx%dfjk%release()
      call cx%la%release()
      call cx%kgrid%release()
      call cx%peri%release()
      if (cx%have_basis) call cx%bb%b%release()
      if (cx%have_aux) call cx%ab%b%release()
      if (cx%have_jkfit) call cx%jb%b%release()
      call cx%ecp%release()
      deallocate (cx)
      status = TRC_OK
   end function trc_destroy

   subroutine drop_eri(cx)
      type(context_box), intent(inout) :: cx
      if (allocated(cx%eb)) then
         call cx%eb%e%release()
         deallocate (cx%eb)
      end if
      call drop_input_frame_handles(cx)
   end subroutine drop_eri

   subroutine drop_input_frame_handles(cx)
      !! The input-frame copies of the borrowed handles (`bb_in`, `eb_in`).
      type(context_box), intent(inout) :: cx
      if (allocated(cx%eb_in)) then
         call cx%eb_in%e%release()
         deallocate (cx%eb_in)
      end if
      if (allocated(cx%bb_in)) then
         call cx%bb_in%b%release()
         deallocate (cx%bb_in)
      end if
   end subroutine drop_input_frame_handles

   subroutine refuse(cx, why)
      !! What a setter would not take, and what it takes instead: the reason
      !! lives in the context so trc_message answers "what do I change?"
      !! whichever driver asked.
      type(context_box), intent(inout) :: cx
      character(len=*), intent(in) :: why
      cx%message = why
   end subroutine refuse

   pure function itoa(i) result(t)
      integer, intent(in) :: i
      character(len=16) :: t
      write (t, "(i0)") i
   end function itoa

   pure function elements_refusal(cx) result(why)
      !! What trc_run_scf refuses about `cx%elements`/`cx%at_z` together,
      !! or an empty string if there is nothing to refuse. Element 0 at
      !! any atom builds an element-0 grid/guess that silently does the
      !! wrong thing rather than erroring (the bug ghost atoms would have
      !! reopened had this not been here); every atom a ghost leaves
      !! nothing to compute. Ghosts with PCM are refused until a cavity
      !! model is chosen: pyscf (and mqc's CPU backend) give a ghost a full
      !! sphere, the ghost-free cavity below gives it none, and the two
      !! differ. trc_pcm keeps the no-sphere mask, so lifting this is one
      !! test.
      type(context_box), intent(in) :: cx
      character(len=:), allocatable :: why
      integer :: i
      logical :: any_real, any_ghost
      why = ""
      any_real = .false.
      any_ghost = .false.
      do i = 1, cx%natm
         if (cx%elements(i) < 1) then
            why = "atom "//trim(itoa(i))//" has element "//trim(itoa(cx%elements(i)))// &
                  ", which is not a periodic table entry (trc_set_elements takes 1..118)"
            return
         end if
         if (cx%at_z(i) /= 0.0_dp) any_real = .true.
         if (cx%at_z(i) == 0.0_dp) any_ghost = .true.
      end do
      if (.not. any_real) then
         why = "every atom is a ghost (charge 0) -- there is no nucleus and no electron "// &
               "left to run an SCF on"
      else if (any_ghost .and. len_trim(cx%opts%pcm_model) > 0) then
         why = "PCM with ghost atoms is not supported yet: whether a ghost gets a cavity "// &
               "sphere is undecided (pyscf gives it one, terco's ghost-free cavity would not)"
      end if
   end function elements_refusal

   pure function ecp_guess_refusal(cx) result(why)
      !! What trc_run_scf refuses about `cx%guess_kind` over an ECP basis,
      !! or an empty string if there is nothing to refuse -- MINAO's cross-
      !! basis projection and SAP's free-atom potentials both have fixed
      !! tables keyed on the bare element (H-Kr/H-Rn), not the ECP-reduced
      !! valence charge; SAD/SADQ/GWH/CORE all read `cx%at_z` (already
      !! reduced) and stay available.
      type(context_box), intent(in) :: cx
      character(len=:), allocatable :: why
      why = ""
      if (.not. cx%ecp%has_ecp) return
      if (cx%guess_kind == TRC_GUESS_MINAO .or. cx%guess_kind == TRC_GUESS_SAP) then
         why = "the MINAO/SAP guess is not supported over an ECP basis (their free-atom "// &
               "tables assume the bare nuclear charge); use SAD, SADQ, GWH or CORE instead"
      end if
   end function ecp_guess_refusal

   pure function ecp_basis_source_refusal(cx, who) result(why)
      !! What an orbital basis from libcint's or terco's own arrays refuses
      !! while an ECP is asked for (trc_set_ecp_json) or attached (by an
      !! earlier trc_set_basis_json), or an empty string. Neither path
      !! attaches an ECP -- the arrays carry no ecp_potentials to check the
      !! shells against -- so an explicit ECP would be silently dropped
      !! (valence-only shells at the bare charge, no core potential), and
      !! one attached earlier would be kept against shells it was never
      !! read for.
      type(context_box), intent(in) :: cx
      character(len=*), intent(in) :: who
      character(len=:), allocatable :: why
      why = ""
      if (len_trim(cx%ecp_path) > 0 .or. cx%ecp%has_ecp) then
         why = who//": an effective core potential is set (trc_set_ecp_json) or attached (an earlier "// &
               "trc_set_basis_json) and this path cannot attach one -- load the basis with "// &
               "trc_set_basis_json, or call trc_set_molecule again to start without the ECP"
      end if
   end function ecp_basis_source_refusal

   subroutine scf_inputs_check(cx, who, status)
      !! What an SCF from the context (trc_run_scf, trc_load_scf) needs set
      !! before anything else: the molecule, and an orbital basis built for
      !! its charges. TRC_OK, or TRC_ERR_STATE with the message set.
      type(context_box), intent(inout) :: cx
      character(len=*), intent(in) :: who
      integer(c_int), intent(out) :: status
      status = TRC_ERR_STATE
      if (.not. (cx%have_mol .and. cx%have_basis)) then
         cx%message = who//": set the molecule and the basis first"
         return
      end if
      if (len(basis_charge_refusal(cx)) > 0) then
         cx%message = who//": "//basis_charge_refusal(cx)
         return
      end if
      status = TRC_OK
   end subroutine scf_inputs_check

   pure function basis_charge_refusal(cx) result(why)
      !! What an SCF from the context refuses about the orbital basis's own
      !! nuclear charges, or an empty string if there is nothing to refuse.
      !! The basis records the charges it was built for (reduced by an ECP's
      !! core counts when one was attached); every run reads `cx%at_z`. The
      !! two differing means the basis was built for another molecule or
      !! another ECP, and the SCF would mix the two -- valence-only shells at
      !! a bare charge with no core potential, say.
      type(context_box), intent(in) :: cx
      character(len=:), allocatable :: why
      why = ""
      if (.not. allocated(cx%bb%b%at_z)) return
      if (size(cx%bb%b%at_z) /= cx%natm) then
         why = "the orbital basis was built for "//to_string(size(cx%bb%b%at_z))//" atoms and the "// &
               "molecule has "//to_string(cx%natm)//" -- load the basis again after trc_set_molecule"
      else if (any(cx%bb%b%at_z /= cx%at_z)) then
         why = "the orbital basis was built for other nuclear charges than the molecule holds "// &
               "(another molecule, or another effective core potential) -- load the basis again "// &
               "after trc_set_molecule"
      end if
   end function basis_charge_refusal

   subroutine invalidate_runs(cx)
      !! A setting the results depended on changed.
      type(context_box), intent(inout) :: cx
      cx%scf_ok = .false.
      cx%rimp2_ok = .false.
      cx%ccsd_ok = .false.
      call drop_ccsd_amplitudes(cx)
      cx%tddft_ok = .false.
      cx%grad_ok = .false.
      cx%polar_ok = .false.
      cx%hess_ok = .false.
      cx%rimp2_timed = .false.
      call cx%kgrid%release()
      call cx%peri%release()
      cx%kgrid_level = -1
      cx%kgrid_max_pts = -1
      cx%kgrid_nlc_level = -1
      cx%kgrid_rho_tol = -1.0_dp
      cx%message = ""
   end subroutine invalidate_runs

   subroutine keep_ccsd_amplitudes(cx, t1, t2)
      !! Copies the amplitudes for an RI-CCSD gradient; on an allocation failure keeps none
      type(context_box), intent(inout) :: cx
      real(dp), intent(in) :: t1(:, :), t2(:, :, :, :)
      integer :: stat

      call drop_ccsd_amplitudes(cx)
      allocate (cx%cc_t2, source=t2, stat=stat)
      if (stat == 0) allocate (cx%cc_t1, source=t1, stat=stat)
      if (stat /= 0) call drop_ccsd_amplitudes(cx)
   end subroutine keep_ccsd_amplitudes

   subroutine drop_ccsd_amplitudes(cx)
      !! Frees the amplitudes kept for an RI-CCSD gradient
      type(context_box), intent(inout) :: cx
      if (allocated(cx%cc_t1)) deallocate (cx%cc_t1)
      if (allocated(cx%cc_t2)) deallocate (cx%cc_t2)
   end subroutine drop_ccsd_amplitudes

   function trc_set_molecule(handle, natm, z, xyz, charge, multiplicity) result(status) &
      bind(c, name="trc_set_molecule")
      !! Atoms in Bohr, nuclear charges as doubles, atom-major coordinates.
      !! Releases any effective core potential, and an orbital basis loaded
      !! with one attached (it is valence-only and was built for the reduced
      !! charges): load the basis again, which attaches the ECP for the new
      !! molecule. A basis loaded without an ECP is kept, and trc_run_scf
      !! refuses it (TRC_ERR_STATE) if it was built for other charges.
      type(c_ptr), value :: handle
      integer(c_int), value :: natm, charge, multiplicity
      real(c_double), intent(in) :: z(*), xyz(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: i
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (natm <= 0) then
         call refuse(cx, "trc_set_molecule: natm must be positive, got "//trim(itoa(int(natm))))
         return
      end if
      if (multiplicity < 1) then
         call refuse(cx, "trc_set_molecule: multiplicity is 2S+1 and must be at least 1, got "// &
                     trim(itoa(int(multiplicity))))
         return
      end if
      if (allocated(cx%at_z)) deallocate (cx%at_z, cx%at_r)
      if (allocated(cx%elements)) deallocate (cx%elements)
      if (allocated(cx%at_z_bare)) deallocate (cx%at_z_bare)
      allocate (cx%at_z(natm), cx%at_r(3, natm), cx%elements(natm), cx%at_z_bare(natm))
      do i = 1, natm
         cx%at_z(i) = real(z(i), dp)
         cx%at_r(:, i) = real(xyz(3*i - 2:3*i), dp)
      end do
      ! Back-compatible default: every atom is its own element, i.e. no
      ! ghosts. A caller wanting one calls trc_set_elements next.
      cx%elements = nint(cx%at_z)
      ! The BARE charge every caller hands in (ECP_DESIGN.md's DECIDED
      ! contract: a caller always passes the real atomic number, never the
      ! ECP-reduced one): `ecp` attach re-derives `at_z` from this, below,
      ! never from whatever `at_z` already holds.
      cx%at_z_bare = cx%at_z
      cx%natm = int(natm)
      cx%charge = int(charge)
      cx%multiplicity = int(multiplicity)
      cx%have_mol = .true.
      cx%sym_frame_ok = .false.
      cx%sym_moved = .false.
      ! An orbital basis loaded with an ECP attached is valence-only and
      ! carries the REDUCED charges (`cx%bb%b%at_z`), while `cx%at_z` is
      ! bare again from here: kept, an SCF would run its valence-only
      ! shells at the bare charge with no core potential (HI/def2-SVP: 54
      ! electrons). It goes, and the caller loads the basis again, which
      ! re-attaches the ECP for the new molecule.
      if (cx%have_basis .and. cx%ecp%has_ecp) then
         call drop_eri(cx)
         call cx%bb%b%release()
         if (allocated(cx%bb%cmo)) deallocate (cx%bb%cmo, cx%bb%eps)
         cx%have_basis = .false.
      end if
      call cx%ecp%release()
      cx%ecp_path = ""
      call invalidate_runs(cx)
      if (cx%df_fit_ok) call cx%dfjk%release()
      cx%df_fit_ok = .false.
      ! A new (possibly different-sized, differently-ordered) atom set
      ! invalidates any trc_set_pcm_radii override -- unlike trc_set_charge,
      ! which keeps the same atoms and so keeps it.
      if (allocated(cx%opts%pcm_radii_override)) deallocate (cx%opts%pcm_radii_override)
      status = TRC_OK
   end function trc_set_molecule

   function trc_set_elements(handle, natm, elements) result(status) bind(c, name="trc_set_elements")
      !! Place a GHOST atom: one with basis functions but no nucleus and no
      !! electrons. `elements(i)` (1..118) names the element whose basis
      !! trc_set_basis_json looks up and whose shape every atom-driven piece
      !! (the DFT/NLC grid, SAD/SADQ/SAP) follows for atom `i`; `trc_set_molecule`'s
      !! own `z(i)` stays what drives the physics (nuclear repulsion and
      !! attraction, the electron count, PCM's nuclear potential, the
      !! Hellmann-Feynman gradient terms). A ghost is `z(i) == 0` with
      !! `elements(i) >= 1`: a monomer run in its dimer's basis, say,
      !! z(i) = 0 but elements(i) names the atom whose shells still sit
      !! there. A normal atom needs no call here -- trc_set_molecule
      !! already defaults `elements` to nint(z).
      !!
      !! Call this AFTER trc_set_molecule and BEFORE trc_set_basis_json/
      !! trc_set_aux_json/trc_set_jkfit_json: those look the basis up by
      !! element, so changing it after they ran would leave the loaded
      !! shells on the wrong atoms. Refused once any of the three has run;
      !! call trc_set_molecule again (which also resets `elements`) to
      !! start over.
      !!
      !! `natm` must equal trc_set_molecule's own count, in the same atom
      !! order; terco copies `elements`, the caller's array need not
      !! outlive this call. Invalidates the last SCF/gradient/
      !! polarizability result exactly as trc_set_molecule does, resets a
      !! TRC_GUESS_GIVEN guess to SAD (the old density's shape no longer
      !! has to match) and releases any --df fit.
      !!
      !! trc_set_charge and trc_set_geometry keep whatever `elements` this
      !! call (or trc_set_molecule's own default) last set -- neither
      !! changes the atom count or which element sits where.
      type(c_ptr), value :: handle
      integer(c_int), value :: natm
      integer(c_int), intent(in) :: elements(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: i
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_mol) then
         call refuse(cx, "trc_set_elements: set the molecule first")
         return
      end if
      if (cx%have_basis .or. cx%have_aux .or. cx%have_jkfit) then
         call refuse(cx, "trc_set_elements: a basis is already loaded -- call this before "// &
                     "trc_set_basis_*/trc_set_aux_*/trc_set_jkfit_* (JSON, libcint or arrays), not after")
         return
      end if
      status = TRC_ERR_BADARG
      if (int(natm) /= cx%natm) then
         call refuse(cx, "trc_set_elements: natm "//trim(itoa(int(natm)))// &
                     " does not match the molecule's "//trim(itoa(cx%natm))//" atoms")
         return
      end if
      do i = 1, cx%natm
         if (elements(i) < 1 .or. elements(i) > 118) then
            call refuse(cx, "trc_set_elements: element "//trim(itoa(int(elements(i))))// &
                        " at atom "//trim(itoa(i))//" is not 1..118")
            return
         end if
      end do
      cx%elements = int(elements(1:cx%natm))
      if (cx%guess_kind == TRC_GUESS_GIVEN) then
         cx%guess_kind = TRC_GUESS_SAD
         if (allocated(cx%dguess)) deallocate (cx%dguess)
      end if
      cx%sym_frame_ok = .false.
      call invalidate_runs(cx)
      if (cx%df_fit_ok) call cx%dfjk%release()
      cx%df_fit_ok = .false.
      status = TRC_OK
   end function trc_set_elements

   function trc_set_charge(handle, charge, multiplicity) result(status) bind(c, name="trc_set_charge")
      !! Change the electron count on the SAME molecule, basis, auxiliary
      !! and jkfit bases -- unlike trc_set_molecule, which always
      !! releases any --df fit, this keeps `cx%dfjk`/`cx%df_fit_ok`: a
      !! fit depends on the geometry and the two bases (the metric, the
      !! three-centre tensor and its Cholesky factor -- see
      !! trc_scf_df.F90's `df_jk_setup`'s own header, "meant to survive
      !! across more than one trc_scf_run on the same geometry"), never
      !! on the electron count, so an ionisation series on one handle
      !! (N, N+1, N-1, ...) fits once and reuses it for every charge
      !! state instead of repeating the metric/Cholesky/3c/trsm for each.
      !!
      !! Same multiplicity check as trc_set_molecule (2S+1 >= 1); whether
      !! charge and multiplicity actually fit the electron count is
      !! trc_run_scf's own check, exactly as it is reached through
      !! trc_set_molecule.
      !!
      !! Invalidates the last SCF/gradient/polarizability result
      !! (invalidate_runs) and any TRC_GUESS_GIVEN density: a density
      !! from the OLD electron count's own occupation is not a guess for
      !! the new one, even where its shape happens to still match, so
      !! the guess kind resets to TRC_GUESS_SAD. Every other guess kind
      !! (CORE/GWH/SAD/SADQ/SAP) carries no state keyed to the old
      !! charge and is left as the caller set it.
      type(c_ptr), value :: handle
      integer(c_int), value :: charge, multiplicity
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_mol) then
         call refuse(cx, "trc_set_charge: set the molecule first")
         return
      end if
      status = TRC_ERR_BADARG
      if (multiplicity < 1) then
         call refuse(cx, "trc_set_charge: multiplicity is 2S+1 and must be at least 1, got "// &
                     trim(itoa(int(multiplicity))))
         return
      end if
      cx%charge = int(charge)
      cx%multiplicity = int(multiplicity)
      if (cx%guess_kind == TRC_GUESS_GIVEN) then
         cx%guess_kind = TRC_GUESS_SAD
         if (allocated(cx%dguess)) deallocate (cx%dguess)
      end if
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_charge

   subroutine take_basis(cx, aux, b)
      !! Move a freshly built basis into the context, then to the device.
      !! The copy goes up, not `b`: the device present-table is keyed on
      !! host addresses, and a basis moved up before being assigned leaves
      !! the context's arrays at addresses the table has never seen.
      type(context_box), intent(inout) :: cx
      logical, intent(in) :: aux
      type(trc_basis_t), intent(inout) :: b
      if (aux) then
         ! A new auxiliary basis touches the correlated step only; the SCF
         ! stands, which is how a driver sets it after the SCF has run.
         if (cx%have_aux) call cx%ab%b%release()
         cx%ab%b = b
         call cx%ab%b%to_device()
         cx%ab%ao_norm_kind = cx%ao_norm_kind
         cx%have_aux = .true.
         cx%rimp2_ok = .false.
         cx%ccsd_ok = .false.
         call drop_ccsd_amplitudes(cx)
         call b%release()
         return
      end if

      if (cx%have_basis) call cx%bb%b%release()
      cx%bb%b = b
      call cx%bb%b%to_device()
      cx%bb%ao_norm_kind = cx%ao_norm_kind
      if (allocated(cx%bb%cmo)) deallocate (cx%bb%cmo, cx%bb%eps)
      cx%have_basis = .true.
      call drop_eri(cx)
      call b%release()
      call invalidate_runs(cx)
      ! A new orbital basis makes any existing --df fit (built on the old
      ! one) wrong, not merely stale.
      if (cx%df_fit_ok) call cx%dfjk%release()
      cx%df_fit_ok = .false.
   end subroutine take_basis

   subroutine context_from_libcint(cx, b, atm, natm, bas, nshell, env, nenv)
      !! A context's orbital/auxiliary/jkfit basis from libcint's arrays, with
      !! the elements trc_set_elements (or trc_set_molecule's nint(z) default)
      !! recorded. libcint's atm carries only charges, 0 on a ghost, and a ghost
      !! must keep its element for the DFT grid and Becke partition, SAD/SAP
      !! and PCM radii -- without it every ghost was element 0, an error of
      !! 1e-5 to 1e-4 Eh in a ghosted B3LYP energy (water dimer, cc-pVDZ). The
      !! JSON and arrays paths already pass them. Only when the atom lists
      !! agree in length; another atom list keeps nint(charge).
      type(context_box), intent(in) :: cx
      type(trc_basis_t), intent(inout) :: b
      integer(c_int), intent(in) :: natm, nshell, nenv
      integer(c_int), intent(in) :: atm(*), bas(*)
      real(c_double), intent(in) :: env(*)
      if (allocated(cx%elements) .and. int(natm) == cx%natm) then
         call b%from_libcint(int(atm(1:6*natm)), int(natm), int(bas(1:8*nshell)), int(nshell), &
                             real(env(1:nenv), dp), at_elem=cx%elements)
      else
         call b%from_libcint(int(atm(1:6*natm)), int(natm), int(bas(1:8*nshell)), int(nshell), &
                             real(env(1:nenv), dp))
      end if
   end subroutine context_from_libcint

   function basis_libcint(handle, aux, atm, natm, bas, nshell, env, nenv, cartesian) result(status)
      !! `cartesian` nonzero builds the basis in terco's own Cartesian AO
      !! space, as before. Zero tags it spherical instead: the SHELLS
      !! libcint's `bas` describes carry no cartesian/spherical bit of
      !! their own (that is a convention the caller picks, not something
      !! `atm`/`bas`/`env` encodes), so the Gaussians `from_libcint` builds
      !! are identical either way -- what changes is only `b%spherical`,
      !! the same tag `trc_basis_from_json` sets from a JSON file's
      !! "gto_spherical" function_type. Every downstream consumer
      !! (scf_space_nao, trc_run_scf, trc_set_guess, trc_density,
      !! trc_mo_coefficients) reads that tag, not how the basis was built,
      !! so a libcint caller lands in the same spherical AO space -- same
      !! ordering, same nao_sph -- as the JSON path (trc_sph.F90's
      !! transform is the only place either path's integrals are ever
      !! folded from Cartesian to spherical).
      type(c_ptr), value :: handle
      logical, intent(in) :: aux
      integer(c_int), value :: natm, nshell, nenv, cartesian
      integer(c_int), intent(in) :: atm(*), bas(*)
      real(c_double), intent(in) :: env(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_basis_t) :: b
      character(len=21), parameter :: who = "trc_set_basis_libcint", who_aux = "trc_set_aux_libcint  "
      character(len=21) :: whoer
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      whoer = merge(who_aux, who, aux)
      status = TRC_ERR_BADARG
      if (natm <= 0 .or. nshell <= 0 .or. nenv <= 0) then
         call refuse(cx, trim(whoer)//": natm, nshell and nenv must all be positive")
         return
      end if
      if (.not. aux .and. len(ecp_basis_source_refusal(cx, who)) > 0) then
         status = TRC_ERR_STATE
         call refuse(cx, ecp_basis_source_refusal(cx, who))
         return
      end if
      call context_from_libcint(cx, b, atm, natm, bas, nshell, env, nenv)
      b%spherical = (cartesian == 0)
      ! TRC_AO_NORM_UNIT and a spherical basis do not combine -- same
      ! refusal basis_json makes for the JSON path (see its own comment).
      if (b%spherical .and. cx%ao_norm_kind == TRC_AO_NORM_UNIT) then
         call refuse(cx, trim(whoer)//": cartesian = 0 is a spherical basis and this "// &
                     "context is set to TRC_AO_NORM_UNIT, which only applies to a Cartesian basis -- call "// &
                     "trc_set_ao_norm(TRC_AO_NORM_SHELL) first, or pass cartesian = 1")
         call b%release()
         return
      end if
      ! Orbital/auxiliary convention mismatch, both directions -- same
      ! policy as basis_json, except a libcint caller states `cartesian`
      ! explicitly rather than through a file tag, so a mismatch is always
      ! refused here rather than coerced: nothing silently reinterprets
      ! what the caller asked for (see this module's own header, "Neither
      ! direction silently falls back to one interpretation of the two").
      if (.not. aux) then
         if (cx%have_aux .and. b%spherical .neqv. cx%ab%b%spherical) then
            call refuse(cx, who//": orbital basis is "//trim(merge("spherical", "Cartesian", b%spherical))// &
                        ", but the auxiliary basis already set is "// &
                        trim(merge("spherical", "Cartesian", cx%ab%b%spherical))// &
                        " -- match cartesian flags, or load the orbital basis first")
            call b%release()
            return
         end if
         if (cx%have_jkfit .and. b%spherical .neqv. cx%jb%b%spherical) then
            call refuse(cx, who//": orbital basis is "//trim(merge("spherical", "Cartesian", b%spherical))// &
                        ", but the --df jkfit basis already set is "// &
                        trim(merge("spherical", "Cartesian", cx%jb%b%spherical))// &
                        " -- match cartesian flags, or load the orbital basis first")
            call b%release()
            return
         end if
      else
         if (cx%have_basis .and. b%spherical .neqv. cx%bb%b%spherical) then
            call refuse(cx, trim(who_aux)//": auxiliary basis is "//trim(merge("spherical", "Cartesian", b%spherical))// &
                        ", but the orbital basis already set is "// &
                        trim(merge("spherical", "Cartesian", cx%bb%b%spherical))// &
                        " -- match cartesian flags (pyscf's auxmol.cart = mol.cart rule)")
            call b%release()
            return
         end if
      end if
      call take_basis(cx, aux, b)
      status = TRC_OK
   end function basis_libcint

   function trc_set_basis_libcint(handle, atm, natm, bas, nshell, env, nenv, cartesian) result(status) &
      bind(c, name="trc_set_basis_libcint")
      !! The orbital basis from libcint's packed `atm`/`bas`/`env`.
      !! `cartesian` nonzero builds terco's own Cartesian AO space; zero
      !! tags it spherical (libcint/pyscf order, m = -l..l except p as x,
      !! y, z) -- trc_nao and every SCF-facing entry then size and index
      !! at nao_sph, exactly as for a spherical trc_set_basis_json. A
      !! mismatch against an already-set auxiliary or jkfit basis's own
      !! convention is refused, not coerced.
      type(c_ptr), value :: handle
      integer(c_int), value :: natm, nshell, nenv, cartesian
      integer(c_int), intent(in) :: atm(*), bas(*)
      real(c_double), intent(in) :: env(*)
      integer(c_int) :: status
      status = basis_libcint(handle, .false., atm, natm, bas, nshell, env, nenv, cartesian)
   end function trc_set_basis_libcint

   function trc_set_aux_libcint(handle, atm, natm, bas, nshell, env, nenv, cartesian) result(status) &
      bind(c, name="trc_set_aux_libcint")
      !! The auxiliary (RI-MP2 rifit) basis, same layout and `cartesian`
      !! convention as trc_set_basis_libcint; refused rather than coerced
      !! if it disagrees with the orbital basis already set.
      type(c_ptr), value :: handle
      integer(c_int), value :: natm, nshell, nenv, cartesian
      integer(c_int), intent(in) :: atm(*), bas(*)
      real(c_double), intent(in) :: env(*)
      integer(c_int) :: status
      status = basis_libcint(handle, .true., atm, natm, bas, nshell, env, nenv, cartesian)
   end function trc_set_aux_libcint

   function basis_arrays(handle, aux, nshell, maxnp, l, nprim, exps, coefs, centres) result(status)
      !! Needs the molecule first: the nuclei come from it.
      type(c_ptr), value :: handle
      logical, intent(in) :: aux
      integer(c_int), value :: nshell, maxnp
      integer(c_int), intent(in) :: l(*), nprim(*)
      real(c_double), intent(in) :: exps(*), coefs(*), centres(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_basis_t) :: b
      integer :: i
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_mol) then
         call refuse(cx, "trc_set_basis_arrays: set the molecule first; the shells need its nuclei")
         return
      end if
      if (.not. aux .and. len(ecp_basis_source_refusal(cx, "trc_set_basis_arrays")) > 0) then
         call refuse(cx, ecp_basis_source_refusal(cx, "trc_set_basis_arrays"))
         return
      end if
      status = TRC_ERR_BADARG
      if (nshell <= 0 .or. maxnp <= 0) then
         call refuse(cx, "trc_set_basis_arrays: nshell and maxnp must be positive")
         return
      end if
      do i = 1, nshell
         if (nprim(i) < 1 .or. nprim(i) > maxnp .or. l(i) < 0) then
            call refuse(cx, "trc_set_basis_arrays: shell "//trim(itoa(i))//" has nprim "// &
                        trim(itoa(int(nprim(i))))//" (1..maxnp) or l "//trim(itoa(int(l(i))))//" (>= 0)")
            return
         end if
      end do
      call b%build(int(nshell), int(l(1:nshell)), int(nprim(1:nshell)), &
                   real(reshape(exps(1:maxnp*nshell), [int(maxnp), int(nshell)]), dp), &
                   real(reshape(coefs(1:maxnp*nshell), [int(maxnp), int(nshell)]), dp), &
                   real(reshape(centres(1:3*nshell), [3, int(nshell)]), dp), &
                   cx%natm, cx%at_z, cx%at_r, int(maxnp), at_elem=cx%elements)
      call take_basis(cx, aux, b)
      status = TRC_OK
   end function basis_arrays

   function trc_set_basis_arrays(handle, nshell, maxnp, l, nprim, exps, coefs, centres) result(status) &
      bind(c, name="trc_set_basis_arrays")
      type(c_ptr), value :: handle
      integer(c_int), value :: nshell, maxnp
      integer(c_int), intent(in) :: l(*), nprim(*)
      real(c_double), intent(in) :: exps(*), coefs(*), centres(*)
      integer(c_int) :: status
      status = basis_arrays(handle, .false., nshell, maxnp, l, nprim, exps, coefs, centres)
   end function trc_set_basis_arrays

   function trc_set_aux_arrays(handle, nshell, maxnp, l, nprim, exps, coefs, centres) result(status) &
      bind(c, name="trc_set_aux_arrays")
      type(c_ptr), value :: handle
      integer(c_int), value :: nshell, maxnp
      integer(c_int), intent(in) :: l(*), nprim(*)
      real(c_double), intent(in) :: exps(*), coefs(*), centres(*)
      integer(c_int) :: status
      status = basis_arrays(handle, .true., nshell, maxnp, l, nprim, exps, coefs, centres)
   end function trc_set_aux_arrays

   function basis_json(handle, aux, path) result(status)
      !! A MolSSI BSE JSON file, read for the molecule already set.
      type(c_ptr), value :: handle
      logical, intent(in) :: aux
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_basis_t) :: b
      type(error_t) :: err
      character(len=1024) :: fpath
      integer :: i
      logical :: force_cart_this, allow_ecp
      type(trc_ecp_t) :: ecp_new
      real(dp), allocatable :: at_z_new(:)
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_mol) then
         call refuse(cx, "trc_set_basis_json: set the molecule first; the file is read for its elements")
         return
      end if
      fpath = ""
      do i = 1, len(fpath)
         if (path(i) == c_null_char) exit
         fpath(i:i) = path(i)
      end do
      ! The ECP attach (auto from this same file's own ecp_potentials, or
      ! from trc_set_ecp_json's explicit override) only for the orbital
      ! basis -- never for an auxiliary/jkfit basis (ECP_DESIGN.md's
      ! DECIDED rule 2). Before trc_basis_from_json: it gives the reduced
      ! charges, which that call reads as its own `charges` override, and
      ! decides `allow_ecp`, which that call reads to admit a valence-only
      ! element. Built into locals; committed to the context only once the
      ! basis has loaded, below, so every refusal leaves the context as it
      ! was.
      allow_ecp = .false.
      if (.not. aux) then
         call attach_ecp(cx, fpath, ecp_new, at_z_new, allow_ecp, err)
         if (err%has_error()) then
            cx%message = err%get_message()
            status = TRC_ERR_BADARG
            return
         end if
      else
         at_z_new = cx%at_z
      end if
      ! The orbital basis (aux = .false.) follows its own file's tag
      ! unless `force_cartesian` was set (trc_set_force_cartesian). The
      ! auxiliary/fitting basis follows the ORBITAL basis's convention
      ! instead of its own tag -- pyscf's own `auxmol.cart = mol.cart`
      ! rule (density fitting and RI-MP2 now support a spherical orbital
      ! basis; see trc_run_rimp2's own header and trc_scf_df.F90) -- so it
      ! is forced Cartesian whenever the orbital basis itself is (either
      ! `force_cartesian`, or an orbital basis already loaded and NOT
      ! spherical, e.g. a basis family -- 6-31G* -- with no spherical
      ! tag of its own). An auxiliary basis loaded before any orbital one
      ! falls back to `force_cartesian` alone, same as the orbital path.
      force_cart_this = cx%opts%force_cartesian
      if (aux .and. cx%have_basis) force_cart_this = force_cart_this .or. .not. cx%bb%b%spherical
      call trc_basis_from_json(trim(fpath), cx%natm, cx%elements, cx%at_r, b, err, &
                               force_cart=force_cart_this, &
                               overrides=trc_basis_json_overrides(charges=at_z_new, allow_ecp=allow_ecp))
      if (err%has_error()) then
         cx%message = err%get_message()
         status = TRC_ERR_BADARG
         return
      end if
      ! TRC_AO_NORM_UNIT and a spherical basis do not combine (see
      ! trc_set_ao_norm's own comment on why); this is the other direction
      ! of that same refusal, for a basis loaded AFTER unit mode was
      ! already requested.
      if (b%spherical .and. cx%ao_norm_kind == TRC_AO_NORM_UNIT) then
         call refuse(cx, "trc_set_basis_json: "//trim(fpath)//" is a spherical basis "// &
                     "(its JSON tags a shell 'gto_spherical') and this context is set to "// &
                     "TRC_AO_NORM_UNIT, which only applies to a Cartesian basis -- call "// &
                     "trc_set_ao_norm(TRC_AO_NORM_SHELL) first, or set force_cartesian")
         call b%release()
         return
      end if
      ! The order-dependence this guards against: `force_cart_this` above
      ! only inherits the orbital basis's convention when the ORBITAL
      ! basis is already loaded (aux .and. cx%have_basis); an auxiliary
      ! or jkfit basis set BEFORE the orbital one has nothing to inherit
      ! from and falls back to force_cartesian alone (the comment above
      ! already says so). So when the ORBITAL basis itself is what is
      ! loading here, check it against whichever fitting basis is
      ! already in the context, in BOTH directions, rather than silently
      ! running RI-MP2/--df with an orbital/auxiliary mismatch pyscf's
      ! own auxmol.cart = mol.cart rule never allows.
      if (.not. aux) then
         if (cx%have_aux .and. b%spherical .neqv. cx%ab%b%spherical) then
            call refuse(cx, "trc_set_basis_json: "//trim(fpath)//" is "// &
                        trim(merge("spherical", "Cartesian", b%spherical))//", but the auxiliary "// &
                        "basis already set is "//trim(merge("spherical", "Cartesian", cx%ab%b%spherical))// &
                        " -- it was loaded before this orbital basis, so it could not inherit this "// &
                        "basis's own convention (pyscf's auxmol.cart = mol.cart rule); set "// &
                        "force_cartesian before either, or load the orbital basis first")
            call b%release()
            return
         end if
         if (cx%have_jkfit .and. b%spherical .neqv. cx%jb%b%spherical) then
            call refuse(cx, "trc_set_basis_json: "//trim(fpath)//" is "// &
                        trim(merge("spherical", "Cartesian", b%spherical))//", but the --df jkfit "// &
                        "basis already set is "//trim(merge("spherical", "Cartesian", cx%jb%b%spherical))// &
                        " -- it was loaded before this orbital basis, so it could not inherit this "// &
                        "basis's own convention (pyscf's auxmol.cart = mol.cart rule); set "// &
                        "force_cartesian before either, or load the orbital basis first")
            call b%release()
            return
         end if
      end if
      if (aux) cx%aux_path = fpath
      call take_basis(cx, aux, b)
      if (.not. aux) then
         cx%at_z = at_z_new
         call cx%ecp%release()
         cx%ecp = ecp_new
      end if
      status = TRC_OK
   end function basis_json

   function trc_set_basis_json(handle, path) result(status) bind(c, name="trc_set_basis_json")
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: status
      status = basis_json(handle, .false., path)
   end function trc_set_basis_json

   function trc_set_aux_json(handle, path) result(status) bind(c, name="trc_set_aux_json")
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: status
      status = basis_json(handle, .true., path)
   end function trc_set_aux_json

   function trc_set_ecp_json(handle, path) result(status) bind(c, name="trc_set_ecp_json")
      !! An explicit effective core potential, a MolSSI BSE JSON file's own
      !! `ecp_potentials`/`ecp_electrons` -- overriding auto-attach from the
      !! orbital basis file itself (ECP_DESIGN.md's DECIDED rule 2: a basis
      !! file that carries its own ecp_potentials attaches automatically
      !! when trc_set_basis_json loads it; this picks a DIFFERENT file
      !! instead). Call this BEFORE trc_set_basis_json: the attach itself
      !! happens there, once the molecule's elements are known, so a basis
      !! already loaded is refused (TRC_ERR_STATE) rather than left stale.
      !! A caller still passes the BARE atomic number to trc_set_molecule
      !! either way -- terco reduces it internally (at_z -= ncore per atom)
      !! and lowers the electron count by the same sum; nothing about
      !! trc_set_molecule or trc_set_charge changes.
      !!
      !! trc_set_basis_json refuses (TRC_ERR_BADARG) an orbital basis that is
      !! valence-only for an element this file has no ECP for, or one with
      !! another core count: every real atom whose basis entry carries
      !! ecp_potentials needs an ECP replacing exactly that many electrons.
      !! While this path is set, trc_set_basis_arrays and
      !! trc_set_basis_libcint are refused (TRC_ERR_STATE): neither can attach
      !! an ECP. trc_set_molecule clears it.
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: i
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_mol) then
         call refuse(cx, "trc_set_ecp_json: set the molecule first; the file is read for its elements")
         return
      end if
      if (cx%have_basis) then
         call refuse(cx, "trc_set_ecp_json: call this before trc_set_basis_json -- the ECP attaches "// &
                     "when the orbital basis loads, not when this is called")
         return
      end if
      cx%ecp_path = ""
      do i = 1, len(cx%ecp_path)
         if (path(i) == c_null_char) exit
         cx%ecp_path(i:i) = path(i)
      end do
      status = TRC_OK
   end function trc_set_ecp_json

   subroutine attach_ecp(cx, fpath, ecp_new, at_z_new, allow_ecp, error)
      !! basis_json's own ECP attach, aux = .false. only (never for an
      !! auxiliary/jkfit/MINAO basis -- ECP_DESIGN.md's DECIDED rule 2):
      !! an explicit trc_set_ecp_json path (`cx%ecp_path`) overrides
      !! auto-attach from `fpath` itself. trc_ecp_from_json is harmless to
      !! call on a file with no ecp_potentials for any of `cx%elements` --
      !! it comes back with `has_ecp = .false.` and nothing else here fires.
      !!
      !! Builds the ECP and the reduced charges into `ecp_new`/`at_z_new`
      !! and touches nothing in `cx`: basis_json commits both only once the
      !! basis itself has loaded, so a refusal anywhere on the way (here, in
      !! trc_basis_from_json, or one of basis_json's own) leaves the context
      !! exactly as it was -- the old basis with ITS charges and ECP.
      !! `at_z_new` is derived from `cx%at_z_bare`, never from `cx%at_z`
      !! (`context_box%at_z_bare`'s own header), so a second
      !! trc_set_basis_json call (a new ECP, or none) attaches cleanly
      !! rather than double-subtracting a core count already taken off.
      !!
      !! Decided per atom: every real (non-ghost) atom whose entry in the
      !! ORBITAL basis file carries ecp_potentials -- a valence-only basis,
      !! written for that many core electrons -- must get an ECP replacing
      !! exactly that many here. Otherwise it is refused: an explicit ECP
      !! file that covers only some of the molecule's heavy elements would
      !! leave the rest with valence-only shells at their bare charge (RbI
      !! in def2-SVP with an iodine-only ECP: 62 electrons in a basis built
      !! for 26).
      type(context_box), intent(in) :: cx
      character(len=*), intent(in) :: fpath
      type(trc_ecp_t), intent(out) :: ecp_new
      real(dp), allocatable, intent(out) :: at_z_new(:)
      !! (natm) the charges every downstream site reads: `cx%at_z_bare`
      !! less each atom's core count.
      logical, intent(out) :: allow_ecp
      !! Passed on to trc_basis_from_json's own overrides: true admits an
      !! element whose shells are valence-only (the file also carries
      !! ecp_potentials for it) instead of refusing it as the original bug
      !! did (trc_basis_overrides_t's own header). Set only once the
      !! per-atom check above has passed, so every valence-only element it
      !! admits on a real atom has its own core potential.
      type(error_t), intent(inout) :: error
      type(trc_ecp_t) :: ecp_orb
      character(len=1024) :: ecp_source
      integer, allocatable :: orb_ncore(:)
      logical, allocatable :: ghost(:)
      integer :: ia

      allow_ecp = .false.
      allocate (at_z_new(cx%natm), orb_ncore(cx%natm), ghost(cx%natm))
      at_z_new = cx%at_z_bare
      ghost = cx%at_z_bare == 0.0_dp
      ecp_source = fpath
      if (len_trim(cx%ecp_path) > 0) ecp_source = cx%ecp_path
      call trc_ecp_from_json(trim(ecp_source), cx%natm, cx%elements, ecp_new, error)
      if (error%has_error()) return
      ! The core count the orbital basis itself was written for, per atom
      ! (0 where its entry is all-electron).
      if (trim(ecp_source) == trim(fpath)) then
         orb_ncore = ecp_new%at_ncore
      else
         call trc_ecp_from_json(trim(fpath), cx%natm, cx%elements, ecp_orb, error)
         if (error%has_error()) return
         orb_ncore = ecp_orb%at_ncore
         call ecp_orb%release()
      end if
      ! A ghost (trc_set_elements: no nucleus, its element's basis) keeps the
      ! basis and gets no core potential and no core count, as in pyscf.
      ! Kept, its core count would also drive its zero charge negative.
      if (ecp_new%has_ecp .and. any(ghost)) then
         block
            type(trc_ecp_t) :: kept
            call trc_ecp_without_atoms(ecp_new, ghost, kept)
            call ecp_new%release()
            ecp_new = kept
         end block
      end if
      do ia = 1, cx%natm
         if (ghost(ia) .or. orb_ncore(ia) <= 0) cycle
         if (ecp_new%at_ncore(ia) /= orb_ncore(ia)) then
            call error%set(ERROR_VALIDATION, "trc_set_basis_json: atom "//to_string(ia)//" (element "// &
                           to_string(cx%elements(ia))//") has a valence-only basis in "//trim(fpath)// &
                           ", written for an effective core potential replacing "//to_string(orb_ncore(ia))// &
                           " core electrons, but the ECP from "//trim(ecp_source)//" replaces "// &
                           to_string(ecp_new%at_ncore(ia))//" -- give an ECP file that covers every "// &
                           "element the basis is valence-only for")
            return
         end if
      end do
      ! Every valence-only element on a real atom has its own core potential
      ! (checked above); a ghost's valence-only shells need none.
      allow_ecp = .true.
      if (.not. ecp_new%has_ecp) return
      do ia = 1, cx%natm
         if (ecp_new%at_ncore(ia) <= 0) cycle
         if (cx%at_z_bare(ia) - real(ecp_new%at_ncore(ia), dp) < 1.0_dp) then
            call error%set(ERROR_VALIDATION, "trc_set_basis_json: atom "//to_string(ia)// &
                           " has an ECP replacing "//to_string(ecp_new%at_ncore(ia))// &
                           " of its "//to_string(nint(cx%at_z_bare(ia)))// &
                           " electrons, leaving fewer than one nuclear charge")
            return
         end if
         at_z_new(ia) = cx%at_z_bare(ia) - real(ecp_new%at_ncore(ia), dp)
      end do
   end subroutine attach_ecp

   function trc_set_method(handle, functional, grid_level) result(status) bind(c, name="trc_set_method")
      !! An empty functional name is Hartree-Fock.
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: functional(*)
      integer(c_int), value :: grid_level
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_xc_functional_t) :: func
      integer :: i
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (grid_level < 0) then
         call refuse(cx, "trc_set_method: grid_level "//trim(itoa(int(grid_level)))// &
                     " -- terco builds its grids by level, 0 upward; it has no explicit point counts")
         return
      end if
      cx%opts%functional = ""
      do i = 1, len(cx%opts%functional)
         if (functional(i) == c_null_char) exit
         cx%opts%functional(i:i) = functional(i)
      end do
      if (len_trim(cx%opts%functional) > 0) then
         if (.not. xc_functional_by_name(cx%opts%functional, func)) then
            status = TRC_ERR_UNSUPPORTED
            call refuse(cx, "trc_set_method: unknown functional '"//trim(cx%opts%functional)// &
                        "'; terco has "//XC_AVAILABLE_FUNCTIONALS//", or an empty name for Hartree-Fock")
            cx%opts%functional = ""
            return
         end if
         if (len_trim(func%missing) > 0) then
            status = TRC_ERR_UNSUPPORTED
            call refuse(cx, "trc_set_method: functional '"//trim(cx%opts%functional)// &
                        "' is not available: "//trim(func%missing))
            cx%opts%functional = ""
            return
         end if
      end if
      cx%opts%grid_level = int(grid_level)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_method

   function trc_set_unrestricted(handle, on) result(status) bind(c, name="trc_set_unrestricted")
      !! Force UHF/UKS (two independent spin densities) even on a CLOSED
      !! shell (nalpha == nbeta), which otherwise runs restricted --
      !! `trc_scf_options_t%unrestricted`'s own comment, "forced; an open
      !! shell is unrestricted regardless": nalpha /= nbeta already gets
      !! nspin = 2 whether or not this is set, so this only changes
      !! anything on a singlet. `on` nonzero sets it; 0 (the default)
      !! restores restricted-when-closed-shell.
      type(c_ptr), value :: handle
      integer(c_int), value :: on
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%opts%unrestricted = (on /= 0)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_unrestricted

   function trc_set_nlc_grid(handle, grid_level) result(status) bind(c, name="trc_set_nlc_grid")
      !! Grid level for VV10's nonlocal correlation (default 1, coarser than
      !! the semilocal grid: VV10 is a double sum over its points). Only
      !! used by a functional with VV10, such as wB97X-V.
      type(c_ptr), value :: handle
      integer(c_int), value :: grid_level
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (grid_level < 0) then
         call refuse(cx, "trc_set_nlc_grid: grid_level "//trim(itoa(int(grid_level)))// &
                     " -- terco builds its grids by level, 0 upward")
         return
      end if
      cx%opts%nlc_grid_level = int(grid_level)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_nlc_grid

   function trc_set_pcm(handle, model, eps, lebedev, radii_scale) result(status) bind(c, name="trc_set_pcm")
      !!
      !! A polarisable continuum around the molecule for every SCF this context
      !! runs from here on (trc_pcm): `model` is "cpcm" or "iefpcm", or an empty
      !! string to turn it off again. `eps` is the solvent's dielectric constant
      !! and is required (water: 78.3553); there is no solvent-name table, so
      !! nothing is assumed from a name. `lebedev` is the points per atomic
      !! sphere and `radii_scale` the van der Waals radius to cavity radius
      !! factor; 0 for either takes the default (302 and 1.2, pyscf's). Additive:
      !! a context that never calls this runs exactly as before.
      !!
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: model(*)
      real(c_double), value :: eps, radii_scale
      integer(c_int), value :: lebedev
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=16) :: name
      integer :: i, kind, leb
      real(dp) :: scale
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      name = ""
      do i = 1, len(name)
         if (model(i) == c_null_char) exit
         name(i:i) = model(i)
      end do
      kind = pcm_model_from_name(name)
      status = TRC_ERR_UNSUPPORTED
      if (kind < 0) then
         call refuse(cx, "trc_set_pcm: model '"//trim(name)//"' -- terco solves 'cpcm' "// &
                     "(conductor-like) and 'iefpcm' (integral equation formalism), or '' for none; "// &
                     "they are different models, so neither stands in for another")
         return
      end if
      status = TRC_ERR_BADARG
      if (kind == PCM_MODEL_NONE) then
         cx%opts%pcm_model = ""
         call invalidate_runs(cx)
         status = TRC_OK
         return
      end if
      if (eps <= 1.0_c_double) then
         call refuse(cx, "trc_set_pcm: the dielectric constant must be greater than one "// &
                     "(water is 78.3553); there is no default, which would silently pick a solvent")
         return
      end if
      leb = int(lebedev)
      if (leb == 0) leb = PCM_DEFAULT_LEBEDEV
      if (.not. any(PCM_XI_ORDERS == leb)) then
         call refuse(cx, "trc_set_pcm: "//trim(itoa(leb))//" points per sphere has no fitted SWIG "// &
                     "exponent; use 0 (302) or one of 6, 14, 26, 38, 50, 86, 110, 146, 170, 194, "// &
                     "302, 350, 434, 590, 770, 974, ... 5810")
         return
      end if
      scale = real(radii_scale, dp)
      if (scale == 0.0_dp) scale = PCM_DEFAULT_RADII_SCALE
      if (scale < 0.0_dp) then
         call refuse(cx, "trc_set_pcm: radii_scale must be positive, or 0 for the default 1.2")
         return
      end if
      cx%opts%pcm_model = trim(name)
      cx%opts%pcm_eps = real(eps, dp)
      cx%opts%pcm_lebedev = leb
      cx%opts%pcm_radii_scale = scale
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_pcm

   function trc_set_pcm_radii(handle, natm, radii) result(status) bind(c, name="trc_set_pcm_radii")
      !! Override the PCM cavity radii table (trc_pcm_radii.F90) with
      !! explicit, FINAL (already-scaled) per-atom radii in bohr,
      !! trc_set_molecule's own atom order -- for a caller whose own PCM
      !! reference used a different van der Waals table or scale than
      !! terco's default (pyscf's modified Bondi, radii_scale 1.2): mqc's
      !! own convention is plain Bondi (hydrogen 1.20 Angstrom, not
      !! terco's 1.10) times 1.2, which the two backends otherwise
      !! disagree on by construction (water cpcm/PBE0: E_diel -0.011577
      !! here against -0.010200 there, 556 against 566 kept surface
      !! points) -- not a bug in either, a different cavity. This makes
      !! them agree by construction instead.
      !!
      !! natm = 0, or a NULL radii, clears the override, back to the
      !! table and radii_scale; natm must otherwise equal the molecule's
      !! own atom count. Invalidates the last SCF result, as trc_set_pcm
      !! does. Kept across trc_set_charge (the molecule, and so the
      !! cavity's atoms, are unchanged); cleared by trc_set_molecule,
      !! which can change the atom count and order the override was
      !! given in.
      !!
      !! A GHOST atom (trc_set_elements) would get no PCM sphere, so an
      !! entry here for one is IGNORED, not refused: the override is only
      !! ever read for an atom that still has a sphere to place. (PCM with
      !! ghosts is refused at trc_run_scf for now; see elements_refusal.)
      type(c_ptr), value :: handle
      integer(c_int), value :: natm
      type(c_ptr), value :: radii
      integer(c_int) :: status
      type(context_box), pointer :: cx
      real(c_double), pointer :: rp(:)
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (natm == 0 .or. .not. c_associated(radii)) then
         if (allocated(cx%opts%pcm_radii_override)) deallocate (cx%opts%pcm_radii_override)
         call invalidate_runs(cx)
         status = TRC_OK
         return
      end if
      status = TRC_ERR_STATE
      if (.not. cx%have_mol) then
         call refuse(cx, "trc_set_pcm_radii: set the molecule first")
         return
      end if
      status = TRC_ERR_BADARG
      if (int(natm) /= cx%natm) then
         call refuse(cx, "trc_set_pcm_radii: natm "//trim(itoa(int(natm)))// &
                     " does not match the molecule's "//trim(itoa(cx%natm))//" atoms")
         return
      end if
      if (allocated(cx%opts%pcm_radii_override)) deallocate (cx%opts%pcm_radii_override)
      call c_f_pointer(radii, rp, [int(natm)])
      allocate (cx%opts%pcm_radii_override(cx%natm))
      cx%opts%pcm_radii_override = real(rp, dp)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_pcm_radii

   function trc_pcm_energy(handle, e_diel, q_total, npoints) result(status) bind(c, name="trc_pcm_energy")
      !! The continuum's part of the last SCF: E_diel = q.v/2 (already in
      !! trc_energy's total), the total apparent surface charge, and the
      !! surface points the cavity kept. Zeros when no continuum was set.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: e_diel, q_total
      integer(c_int), intent(out) :: npoints
      integer(c_int) :: status
      type(context_box), pointer :: cx
      e_diel = 0.0_c_double
      q_total = 0.0_c_double
      npoints = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      e_diel = real(cx%res%e_pcm, c_double)
      q_total = real(cx%res%pcm_qtotal, c_double)
      npoints = int(cx%res%pcm_npoints, c_int)
      status = TRC_OK
   end function trc_pcm_energy

   function trc_set_convergence(handle, conv_energy, conv_diis, max_iter, ndiis) result(status) &
      bind(c, name="trc_set_convergence")
      type(c_ptr), value :: handle
      real(c_double), value :: conv_energy, conv_diis
      integer(c_int), value :: max_iter, ndiis
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (conv_energy <= 0.0_c_double) then
         call refuse(cx, "trc_set_convergence: conv_energy must be positive")
         return
      end if
      if (conv_diis <= 0.0_c_double) then
         call refuse(cx, "trc_set_convergence: conv_diis must be positive (the commutator norm gate)")
         return
      end if
      if (max_iter < 1) then
         call refuse(cx, "trc_set_convergence: max_iter must be at least 1, got "//trim(itoa(int(max_iter))))
         return
      end if
      if (ndiis < 1) then
         call refuse(cx, "trc_set_convergence: ndiis must be at least 1, got "//trim(itoa(int(ndiis))))
         return
      end if
      cx%opts%conv_energy = real(conv_energy, dp)
      cx%opts%conv_diis = real(conv_diis, dp)
      cx%opts%max_iteration = int(max_iter)
      cx%opts%ndiis = int(ndiis)
      status = TRC_OK
   end function trc_set_convergence

   function trc_set_lindep(handle, threshold) result(status) bind(c, name="trc_set_lindep")
      !! Canonical orthogonalisation threshold: an eigenvalue of S, normalised
      !! to a unit diagonal first (pyscf's `remove_linear_dep_`/ORCA's own
      !! convention -- S itself is not unit-diagonal), below `threshold` is
      !! linear dependence and its direction is dropped from the SCF (and,
      !! for a positive threshold, from the minao guess's projection).
      !! Default 1e-8. A
      !! diffuse basis on a large molecule can need more: GPU4PySCF
      !! converges a def2-TZVPD nitrosamine anion only at 5e-6 (40 functions
      !! dropped). 0 means plain symmetric orthogonalisation in the SCF,
      !! which stops when S is not numerically positive definite; the minao
      !! guess's projection always keeps a floor, so at 0 it uses its own
      !! default (1e-8) rather than none. Takes effect at the next
      !! trc_run_scf.
      type(c_ptr), value :: handle
      real(c_double), value :: threshold
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      ! Written so a NaN fails it too: every comparison with NaN is false.
      if (.not. (threshold >= 0.0_c_double .and. threshold < 1.0_c_double)) then
         call refuse(cx, "trc_set_lindep: threshold must be in [0, 1)")
         return
      end if
      cx%opts%lindep_thresh = real(threshold, dp)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_lindep

   function trc_set_screening(handle, thresh) result(status) bind(c, name="trc_set_screening")
      type(c_ptr), value :: handle
      real(c_double), value :: thresh
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (thresh <= 0.0_c_double) then
         call refuse(cx, "trc_set_screening: the threshold must be positive; 1e-12 is the default")
         return
      end if
      cx%opts%eri_thresh = real(thresh, dp)
      call drop_eri(cx)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_screening

   function trc_set_incremental(handle, on) result(status) bind(c, name="trc_set_incremental")
      !!
      !! Incremental Fock builds: after the first iteration, G is accumulated
      !! from the density DIFFERENCE, which screens far harder as the SCF
      !! converges (trc_scf_options_t%incremental has the measurements,
      !! trc_scf_incremental the schedule and its error argument; convergence
      !! is declared on a full build only). Nonzero on, the default of the
      !! library and of the terco CLI; 0 off. Not used under trc_set_df.
      !!
      !! Incremental Fock builds, on (nonzero, the default) or off (0): after the
      !! first iteration the two-electron matrix is built from the change in the
      !! density and accumulated, with a full build on the iteration convergence
      !! is declared on (see trc_scf_incremental.F90). Not used with
      !! trc_set_df, whose builds are always full. Takes effect at the next
      !! trc_run_scf.
      type(c_ptr), value :: handle
      integer(c_int), value :: on
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%opts%incremental = on /= 0
      ! Asked for, not defaulted: under trc_set_df this is the case that
      ! warns (scf_settings_t%incr_df_requested).
      cx%opts%incremental_requested = on /= 0
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_incremental

   function trc_set_level_shift(handle, shift) result(status) bind(c, name="trc_set_level_shift")
      !! The virtual-orbital level shift, hartree; 0 turns it off.
      !! trc_scf_options_t%level_shift's own comment: F += mu (S - S D S
      !! / occ), applied ONLY WHILE DIIS (AND ADIIS) ARE OFF -- the
      !! damped start before either has engaged (trc_scf_driver.F90's own
      !! "level shift while DIIS and A/EDIIS are off" block). It is a
      !! CONVERGENCE AID for that early phase: once the commutator is
      !! small enough for CDIIS (or ADIIS takes over first), this stops
      !! being applied, however large `shift` is set. To keep the shift on
      !! through DIIS until the commutator falls below a threshold -- the
      !! sense a persistent level shift has in, for instance, a Fukui-ion
      !! deck's convergence recipe -- also set `level_shift_until` with
      !! trc_set_scf_stabilise.
      type(c_ptr), value :: handle
      real(c_double), value :: shift
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (shift < 0.0_c_double) then
         call refuse(cx, "trc_set_level_shift: shift must be >= 0 (0 turns it off)")
         return
      end if
      cx%opts%level_shift = real(shift, dp)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_level_shift

   function trc_set_scf_accel(handle, adiis, ndamp, damp, diis_start) result(status) &
      bind(c, name="trc_set_scf_accel")
      !! The SCF's convergence aids beyond trc_set_convergence's DIIS size
      !! and trc_set_level_shift (trc_scf_options_t's own comments have the
      !! measurements behind each default):
      !!
      !!   adiis       1 turns on ADIIS (Hu & Yang) between the damped start
      !!               and CDIIS; 0 off (the default). It earns its keep on
      !!               hard cases -- small gaps, charged open shells -- where
      !!               CDIIS alone stalls with |FDS - SDF| stuck near 1e-2.
      !!   ndamp       damped steps before DIIS; -1 by spin (0 closed shell,
      !!               4 open shell), the default.
      !!   damp        weight of the new density while damping, (0, 1];
      !!               default 0.3.
      !!   diis_start  commutator norm below which DIIS may start; -1 by spin,
      !!               the default.
      !!
      !! Takes effect at the next trc_run_scf, for every SCF the handle runs
      !! after it (trc_fukui_hirshfeld's three included).
      type(c_ptr), value :: handle
      integer(c_int), value :: adiis, ndamp
      real(c_double), value :: damp, diis_start
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (adiis /= 0 .and. adiis /= 1) then
         call refuse(cx, "trc_set_scf_accel: adiis must be 0 or 1")
         return
      end if
      if (ndamp < -1) then
         call refuse(cx, "trc_set_scf_accel: ndamp must be >= 0, or -1 for the by-spin default")
         return
      end if
      ! Written so a NaN fails it too.
      if (.not. (damp > 0.0_c_double .and. damp <= 1.0_c_double)) then
         call refuse(cx, "trc_set_scf_accel: damp must be in (0, 1]")
         return
      end if
      if (.not. (diis_start > 0.0_c_double .or. diis_start == -1.0_c_double)) then
         call refuse(cx, "trc_set_scf_accel: diis_start must be > 0, or -1 for the by-spin default")
         return
      end if
      cx%opts%adiis = adiis == 1
      cx%opts%ndamp = int(ndamp)
      cx%opts%damp = real(damp, dp)
      cx%opts%diis_start = real(diis_start, dp)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_scf_accel

   function trc_set_soscf(handle, enable, soscf_start) result(status) bind(c, name="trc_set_soscf")
      !! Second-order SCF (trc_scf_options_t%soscf's own comment): once
      !! DIIS brings |FDS - SDF| below `soscf_start`, hand over to a
      !! trust-region Newton step on the orbital rotations
      !! (trc_scf_soscf.F90, ported from metalquicha's mqc_czt_soscf).
      !! Restricted Hartree-Fock only -- refused at the next trc_run_scf
      !! with an open shell, a functional, a continuum solvent, --df or
      !! more than one rank, never run silently as plain DIIS.
      !!
      !!   enable       1 turns --soscf on; 0 off (the default).
      !!   soscf_start  commutator norm at which DIIS hands over; -1 (or
      !!                any value <= 0) for the library's own default
      !!                (1e-2).
      !!
      !! Takes effect at the next trc_run_scf, for every SCF the handle
      !! runs after it.
      type(c_ptr), value :: handle
      integer(c_int), value :: enable
      real(c_double), value :: soscf_start
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (enable /= 0 .and. enable /= 1) then
         call refuse(cx, "trc_set_soscf: enable must be 0 or 1")
         return
      end if
      ! Any value <= 0 (not only -1) means "the library's own default" --
      ! the only value this refuses is a NaN, which fails this comparison
      ! with itself.
      if (soscf_start /= soscf_start) then
         call refuse(cx, "trc_set_soscf: soscf_start must be a number (NaN given)")
         return
      end if
      cx%opts%soscf = enable == 1
      cx%opts%soscf_start = real(soscf_start, dp)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_soscf

   function trc_set_scf_stabilise(handle, mom, level_shift_until) result(status) &
      bind(c, name="trc_set_scf_stabilise")
      !! Two aids for small-gap SCFs (charged open shells, a Fukui ion)
      !! where CDIIS stalls with the occupation flipping between iterations.
      !! Both act on the eigenproblem of rank 0 alone, so unlike trc_set_soscf
      !! they are not refused with an open shell, a functional, a continuum
      !! solvent, --df or more than one rank (O3+ 6-31G* with both aids gives
      !! the same energy and iteration count on one, two and three devices,
      !! with and without IEF-PCM):
      !!
      !!   mom                1 occupies by maximum overlap with the previous
      !!                      density, starting at the first iteration with
      !!                      DIIS on and either a starting density the caller
      !!                      chose (trc_set_guess GIVEN, PROJECTED) or
      !!                      |FDS - SDF| < 0.1, and staying on; aufbau before
      !!                      that. The guesses terco builds itself (SAD, SADQ,
      !!                      SAP, MINAO, GWH, core) wait for the 0.1 gate. 0
      !!                      aufbau throughout (the default).
      !!   level_shift_until  keep trc_set_level_shift's shift on through
      !!                      DIIS until |FDS - SDF| falls below this; 0 (the
      !!                      default) drops it when DIIS starts. An iteration
      !!                      that can converge is never shifted. A shift this
      !!                      keeps on is dropped for the rest of the run, with
      !!                      one message, once the commutator has not improved
      !!                      by a factor 2 over 10 such iterations: a
      !!                      threshold below where the shifted run parks must
      !!                      not stop a run from converging.
      !!
      !! Takes effect at the next trc_run_scf, for every SCF the handle runs
      !! after it (trc_fukui_hirshfeld's three included). With `mom` a symmetry
      !! request of on/auto runs in C1 and a named group is refused. (ABI 1.26.)
      type(c_ptr), value :: handle
      integer(c_int), value :: mom
      real(c_double), value :: level_shift_until
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (mom /= 0 .and. mom /= 1) then
         call refuse(cx, "trc_set_scf_stabilise: mom must be 0 or 1")
         return
      end if
      ! Written so a NaN fails it too.
      if (.not. (level_shift_until >= 0.0_c_double)) then
         call refuse(cx, "trc_set_scf_stabilise: level_shift_until must be >= 0")
         return
      end if
      cx%opts%mom = mom == 1
      cx%opts%level_shift_until = real(level_shift_until, dp)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_scf_stabilise

   function trc_set_gdm(handle, on, start, max_rotation) result(status) bind(c, name="trc_set_gdm")
      !! Geometric direct minimisation (Van Voorhis and Head-Gordon, Mol. Phys.
      !! 100, 1713 (2002)), an aid for SCFs that DIIS cannot converge: an
      !! L-BFGS minimisation over occupied-virtual orbital rotations that takes
      !! over from DIIS once |FDS - SDF| < `start`, and accepts a step only if
      !! the energy does not rise (trc_scf_options_t%gdm has the details).
      !!
      !!   on            1 turns GDM on; 0 off (the default).
      !!   start         commutator norm at which DIIS hands over; 0 for the
      !!                 library's default (0.1). Must be >= 0.
      !!   max_rotation  largest element of the orbital rotation (kappa) of one step; 0 for the
      !!                 library's default (0.2). Must be >= 0.
      !!
      !! Works with restricted and unrestricted references, functionals
      !! (VV10 included), continuum solvents, density fitting and several
      !! ranks; refused at the next trc_run_scf together with fractional
      !! occupations and with trc_set_soscf. Measured caveats: it keeps the
      !! occupation it starts from, so started too early from a poor guess it
      !! can land on a higher state (the run warns when the final orbitals are
      !! not in aufbau order); with trc_set_scf_stabilise's mom, a non-aufbau
      !! occupation held by MOM at the handover makes GDM decline and the run
      !! continues as a MOM run; and where DIIS works it is slower (about 1.8
      !! times the iterations on a flat mode), so it is an aid for stalled
      !! cases, not a default. A 39-atom open-shell cation (UKS
      !! wB97X-V/def2-SVP, IEF-PCM) that DIIS left unconverged after 100
      !! iterations converged in 46, to the same energy on 1, 2 and 3 GPUs.
      !!
      !! Takes effect at the next trc_run_scf, for every SCF the handle runs
      !! after it (trc_fukui_hirshfeld's three included). With `on` a symmetry
      !! request of on/auto runs in C1 and a named group is refused. (ABI 1.27.)
      type(c_ptr), value :: handle
      integer(c_int), value :: on
      real(c_double), value :: start
      real(c_double), value :: max_rotation
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (on /= 0 .and. on /= 1) then
         call refuse(cx, "trc_set_gdm: on must be 0 or 1")
         return
      end if
      ! Written so a NaN fails these too, and an infinity.
      if (.not. (start >= 0.0_c_double .and. start <= huge(start))) then
         call refuse(cx, "trc_set_gdm: start must be finite and >= 0")
         return
      end if
      if (.not. (max_rotation >= 0.0_c_double .and. max_rotation <= huge(max_rotation))) then
         call refuse(cx, "trc_set_gdm: max_rotation must be finite and >= 0")
         return
      end if
      cx%opts%gdm = on == 1
      cx%opts%gdm_start = real(start, dp)
      cx%opts%gdm_max_rotation = real(max_rotation, dp)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_gdm

   function trc_set_df(handle, on) result(status) bind(c, name="trc_set_df")
      !!
      !! Density-fitted J and K (`--df`). Needs a jkfit basis too
      !! (`trc_set_jkfit_json`, separate from `trc_set_aux_json`'s rifit set
      !! because one run can do DF-SCF and RI-MP2 with two different auxiliary
      !! bases) before `trc_run_scf` -- `trc_run_scf` reports that, not this,
      !! since nothing here can tell whether one was already set by the time
      !! this is called.
      !!
      type(c_ptr), value :: handle
      integer(c_int), value :: on
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%opts%df = on /= 0
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_df

   function trc_set_jkfit_json(handle, path) result(status) bind(c, name="trc_set_jkfit_json")
      !!
      !! The fitting (jkfit) basis for `--df`, a MolSSI BSE JSON file, read for
      !! the molecule already set -- the same file format `trc_set_aux_json`
      !! reads, into a SEPARATE slot (`cx%jb`). Follows the orbital basis's
      !! own convention, exactly `basis_json`'s rule for the rifit (`aux`)
      !! set: Cartesian when the orbital basis is (`force_cartesian`, or an
      !! orbital basis already loaded that is not itself spherical), its own
      !! JSON tag otherwise (def2-universal-jkfit is spherical, matching a
      !! spherical orbital basis -- `trc_scf_df.F90`'s `df_jk_setup` folds it,
      !! see that module's own header). Clears any fit already built on the
      !! previous jkfit basis.
      !!
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_basis_t) :: b
      type(error_t) :: err
      character(len=1024) :: fpath
      integer :: i
      logical :: force_cart_this
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_mol) then
         call refuse(cx, "trc_set_jkfit_json: set the molecule first; the file is read for its elements")
         return
      end if
      fpath = ""
      do i = 1, len(fpath)
         if (path(i) == c_null_char) exit
         fpath(i:i) = path(i)
      end do
      force_cart_this = cx%opts%force_cartesian
      if (cx%have_basis) force_cart_this = force_cart_this .or. .not. cx%bb%b%spherical
      call trc_basis_from_json(trim(fpath), cx%natm, cx%elements, cx%at_r, b, err, &
                               force_cart=force_cart_this, overrides=trc_basis_json_overrides(charges=cx%at_z))
      if (err%has_error()) then
         cx%message = err%get_message()
         status = TRC_ERR_BADARG
         return
      end if
      if (cx%have_jkfit) call cx%jb%b%release()
      cx%jb%b = b
      call cx%jb%b%to_device()
      cx%have_jkfit = .true.
      cx%jkfit_path = fpath
      call b%release()
      if (cx%df_fit_ok) call cx%dfjk%release()
      cx%df_fit_ok = .false.
      status = TRC_OK
   end function trc_set_jkfit_json

   function trc_set_jkfit_libcint(handle, atm, natm, bas, nshell, env, nenv, cartesian) result(status) &
      bind(c, name="trc_set_jkfit_libcint")
      !!
      !! The same fitting basis as `trc_set_jkfit_json`, from libcint's packed
      !! `atm`/`bas`/`env` instead of a JSON file -- the same shape
      !! `trc_set_aux_libcint` takes. `cartesian` zero tags it spherical,
      !! exactly as `basis_libcint` above; refused rather than coerced if it
      !! disagrees with the orbital basis already set (pyscf's `auxmol.cart =
      !! mol.cart`), since there is no file tag here to silently override.
      !!
      !! The --df fitting basis from libcint's packed arrays, the same
      !! shape and `cartesian` convention as trc_set_aux_libcint; refused
      !! rather than coerced if it disagrees with the orbital basis
      !! already set (pyscf's auxmol.cart = mol.cart rule).
      type(c_ptr), value :: handle
      integer(c_int), value :: natm, nshell, nenv, cartesian
      integer(c_int), intent(in) :: atm(*), bas(*)
      real(c_double), intent(in) :: env(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_basis_t) :: b
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (natm <= 0 .or. nshell <= 0 .or. nenv <= 0) then
         call refuse(cx, "trc_set_jkfit_libcint: natm, nshell and nenv must all be positive")
         return
      end if
      call context_from_libcint(cx, b, atm, natm, bas, nshell, env, nenv)
      b%spherical = (cartesian == 0)
      if (cx%have_basis .and. b%spherical .neqv. cx%bb%b%spherical) then
         call refuse(cx, "trc_set_jkfit_libcint: jkfit basis is "// &
                     trim(merge("spherical", "Cartesian", b%spherical))//", but the orbital basis "// &
                     "already set is "//trim(merge("spherical", "Cartesian", cx%bb%b%spherical))// &
                     " -- match cartesian flags (pyscf's auxmol.cart = mol.cart rule)")
         call b%release()
         return
      end if
      if (cx%have_jkfit) call cx%jb%b%release()
      cx%jb%b = b
      call cx%jb%b%to_device()
      cx%have_jkfit = .true.
      cx%jkfit_path = ""
      call b%release()
      if (cx%df_fit_ok) call cx%dfjk%release()
      cx%df_fit_ok = .false.
      status = TRC_OK
   end function trc_set_jkfit_libcint

   function trc_set_batching(handle, res) result(status) bind(c, name="trc_set_batching")
      !!
      !! How finely the shell pairs are batched by their Schwarz bound: `res`
      !! buckets per decade. The pre-launch screen admits a pair of batches
      !! when their bounds multiply above the threshold, so a coarse bucket
      !! admits everything within its decade and leaves the rest to the test
      !! inside the kernel, where a rejected quartet has already cost a thread.
      !! Finer buckets catch more before the launch, at more and smaller
      !! batches. 1 is decades and is the default; 4 is the finest the bins are
      !! sized for. Rebuilds the ERI object, as a threshold change does.
      !!
      type(c_ptr), value :: handle
      integer(c_int), value :: res
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (res < 1 .or. res > 4) then
         call refuse(cx, "trc_set_batching: res is buckets per decade, 1 to 4; got "//trim(itoa(int(res))))
         return
      end if
      cx%opts%batch_res = int(res)
      call drop_eri(cx)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_batching

   function trc_set_force_cartesian(handle, flag) result(status) bind(c, name="trc_set_force_cartesian")
      !! Force the Cartesian AO space on every basis this context loads
      !! from here on, regardless of what a JSON file's function_type says
      !! (trc_scf_options_t%force_cartesian). `flag` non-zero sets it.
      !!
      !! NOT RETROACTIVE: a basis already loaded (trc_set_basis_json) kept
      !! whichever space it was built in at that call -- the same way
      !! trc_set_ao_norm's own comment describes for a TRC_GUESS_GIVEN
      !! density already copied. Call this BEFORE trc_set_basis_json/
      !! trc_set_aux_json for it to take effect on that basis; a caller
      !! wanting it to also apply to a basis already loaded has to load
      !! the file again.
      type(c_ptr), value :: handle
      integer(c_int), value :: flag
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%opts%force_cartesian = (flag /= 0)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_force_cartesian

   function trc_set_guess(handle, kind, dguess, nspin) result(status) bind(c, name="trc_set_guess")
      !! `kind` one of TRC_GUESS_*. For TRC_GUESS_GIVEN, `dguess` is
      !! (nao, nao, nspin) column-major and is COPIED here; the caller's array
      !! is free afterwards. The basis must be set first for that copy.
      !!
      !! CONTRAVARIANT under trc_set_ao_norm: a density given in
      !! TRC_AO_NORM_UNIT is converted to terco's own shell-normalised
      !! convention here, once, at the copy -- D_terco = N D_given N (see
      !! trc_ao_norm.F90's header; this is the "guess coming IN" direction,
      !! the covariant congruence run forward). Everything downstream of
      !! this copy, including trc_run_scf's own iteration, only ever sees
      !! terco's native convention.
      type(c_ptr), value :: handle
      integer(c_int), value :: kind, nspin
      type(c_ptr), value :: dguess
      integer(c_int) :: status
      type(context_box), pointer :: cx
      real(c_double), pointer :: dg(:, :, :)
      real(dp), allocatable :: nrm(:)
      integer :: n, s
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (kind < TRC_GUESS_CORE .or. kind > TRC_GUESS_MINAO) then
         call refuse(cx, "trc_set_guess: kind "//trim(itoa(int(kind))) &
                     //" -- 0 core, 1 GWH, 2 SAD, 3 given, 4 SADQ, 5 SAP, 6 projected, 7 minao")
         return
      end if
      if (allocated(cx%dguess)) deallocate (cx%dguess)
      if (kind == TRC_GUESS_GIVEN) then
         if (.not. c_associated(dguess)) then
            call refuse(cx, "trc_set_guess: kind 3 (given) needs a density pointer")
            return
         end if
         if (nspin < 1 .or. nspin > 2) then
            call refuse(cx, "trc_set_guess: nspin must be 1 or 2, got "//trim(itoa(int(nspin))))
            return
         end if
         status = TRC_ERR_STATE
         if (.not. cx%have_basis) then
            call refuse(cx, "trc_set_guess: set the basis before giving a density; its size comes from there")
            return
         end if
         ! The SCF's own space (nao_sph if this basis is spherical) -- a
         ! caller supplying a guess density sizes it from `trc_nao`, which
         ! now reports the same number (scf_space_nao).
         n = scf_space_nao(cx%bb)
         call c_f_pointer(dguess, dg, [n, n, int(nspin)])
         allocate (cx%dguess(n, n, nspin))
         cx%dguess = real(dg, dp)
         if (cx%bb%ao_norm_kind == TRC_AO_NORM_UNIT) then
            allocate (nrm(n))
            call ao_norm_vector(cx%bb%b%nshell, cx%bb%b%sh_l, cx%bb%b%sh_ao, n, cx%bb%ao_norm_kind, nrm)
            do s = 1, int(nspin)
               call ao_norm_scale_cov(nrm, cx%dguess(:, :, s))
            end do
            deallocate (nrm)
         end if
      end if
      cx%guess_kind = int(kind)
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_guess

   function trc_set_ao_norm(handle, kind) result(status) bind(c, name="trc_set_ao_norm")
      !! How this context's AO-indexed C API entries normalise a Cartesian
      !! shell's components: TRC_AO_NORM_SHELL (0, the default -- terco's
      !! own convention, and libcint's) or TRC_AO_NORM_UNIT (1 -- every
      !! component individually normalised to 1, GAMESS's convention; see
      !! trc_ao_norm.F90's header for the closed form and which entries
      !! convert). Defaulting to SHELL means no caller that never calls
      !! this sees any difference from before this entry existed.
      !!
      !! Order-independent of trc_set_basis* and trc_set_aux*: settable before
      !! or after either, and takes effect on whichever basis is present now
      !! and on any set afterwards. NOT retroactive on an already-copied
      !! TRC_GUESS_GIVEN density, though -- that conversion happened once,
      !! at trc_set_guess's own call, under whatever mode was active then;
      !! call this before trc_set_guess if the two must agree.
      type(c_ptr), value :: handle
      integer(c_int), value :: kind
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (kind /= TRC_AO_NORM_SHELL .and. kind /= TRC_AO_NORM_UNIT) then
         call refuse(cx, "trc_set_ao_norm: kind must be 0 (shell) or 1 (unit)")
         return
      end if
      ! TRC_AO_NORM_UNIT rescales CARTESIAN components individually
      ! (GAMESS's convention); it says nothing about a SPHERICAL AO, which
      ! has no single Cartesian component to rescale -- a d_z2 is already a
      ! fixed linear combination of six of them, each carrying its own
      ! ratio. Combining the two would need a second, different
      ! normalisation convention for spherical AOs that nothing here
      ! defines, so this is refused rather than silently doing one of the
      ! two things it could plausibly mean. Cartesian bases (the default
      ! for every basis without a "gto_spherical" tag, or any basis loaded
      ! with force_cartesian) are unaffected.
      if (kind == TRC_AO_NORM_UNIT) then
         if ((cx%have_basis .and. cx%bb%b%spherical) .or. (cx%have_aux .and. cx%ab%b%spherical)) then
            call refuse(cx, "trc_set_ao_norm: TRC_AO_NORM_UNIT only applies to a Cartesian "// &
                        "basis; this context's basis is spherical (its JSON basis was "// &
                        "'gto_spherical' and force_cartesian was not set) -- set "// &
                        "force_cartesian, or load a Cartesian basis, before asking for UNIT")
            return
         end if
      end if
      cx%ao_norm_kind = int(kind)
      if (cx%have_basis) cx%bb%ao_norm_kind = cx%ao_norm_kind
      if (cx%have_aux) cx%ab%ao_norm_kind = cx%ao_norm_kind
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_ao_norm

   function trc_get_ao_norm(handle, kind) result(status) bind(c, name="trc_get_ao_norm")
      !! The AO normalisation this context is set to -- TRC_AO_NORM_SHELL
      !! unless trc_set_ao_norm was called with TRC_AO_NORM_UNIT.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: kind
      integer(c_int) :: status
      type(context_box), pointer :: cx
      kind = TRC_AO_NORM_SHELL
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      kind = int(cx%ao_norm_kind, c_int)
      status = TRC_OK
   end function trc_get_ao_norm

   function trc_set_comm(handle, fcomm) result(status) bind(c, name="trc_set_comm")
      !! `fcomm` is the Fortran handle of ANY intra-communicator the caller
      !! already has open and collective over -- MPI_Comm_c2f from C, or
      !! the integer a Fortran caller holds (mpi_f08's MPI_VAL, or the
      !! legacy `mpi` module's handle directly); -1 means one rank, no MPI.
      !! It need not be MPI_COMM_WORLD: GAMESS, for example, hands this
      !! DDI's compute communicator, whose data-server ranks are not part
      !! of it and never call trc_run_scf/trc_run_rimp2 at all. terco
      !! duplicates whatever `fcomm` names (MPI_Comm_dup) the first time a
      !! run needs it, so every rank of THAT communicator must reach the
      !! run together; the caller keeps ownership of its own communicator,
      !! since only terco's duplicate is ever freed.
      type(c_ptr), value :: handle
      integer(c_int), value :: fcomm
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%fcomm = int(fcomm)
      status = TRC_OK
   end function trc_set_comm

   function trc_set_verbose(handle, level) result(status) bind(c, name="trc_set_verbose")
      type(c_ptr), value :: handle
      integer(c_int), value :: level
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%opts%verbose = level > 0
      status = TRC_OK
   end function trc_set_verbose

   function trc_set_rimp2(handle, nfrozen, aux_block) result(status) bind(c, name="trc_set_rimp2")
      !! `nfrozen` -1 counts the core from the elements; `aux_block` <= 0 is
      !! the whole auxiliary basis at once.
      type(c_ptr), value :: handle
      integer(c_int), value :: nfrozen, aux_block
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%nfrozen = int(nfrozen)
      cx%aux_block = int(aux_block)
      cx%rimp2_ok = .false.
      status = TRC_OK
   end function trc_set_rimp2

   function trc_set_rccsd(handle, triples, nfrozen, aux_block) result(status) bind(c, name="trc_set_rccsd")
      !! RI-CCSD, and with `triples` 1 the perturbative (T), for
      !! trc_run_rccsd (closed-shell or, on a UHF reference, open-shell); the auxiliary basis is trc_set_aux_json's,
      !! the one RI-MP2 reads. `nfrozen` is the number of frozen core orbitals (of each spin for an unrestricted
      !! reference); -1 counts the core from the elements, as trc_set_rimp2 does. `aux_block`
      !! is the auxiliary functions per three-index block while the integrals
      !! are built; 0 is the whole auxiliary basis at once, and the energy
      !! does not depend on it. These are this method's own settings: RI-MP2's
      !! (trc_set_rimp2) are left as they are. Clears a stored RI-CCSD result.
      type(c_ptr), value :: handle
      integer(c_int), value :: triples, nfrozen, aux_block
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (triples /= 0 .and. triples /= 1) then
         call refuse(cx, "trc_set_rccsd: triples must be 0 (CCSD only) or 1 (CCSD(T))")
         return
      end if
      if (nfrozen < -1) then
         call refuse(cx, "trc_set_rccsd: nfrozen must be a count >= 0, or -1 for the elements' own core")
         return
      end if
      if (aux_block < 0) then
         call refuse(cx, "trc_set_rccsd: aux_block must be >= 0 (0 is the whole auxiliary basis at once)")
         return
      end if
      cx%cc_triples = triples == 1
      cx%cc_nfrozen = int(nfrozen)
      cx%cc_aux_block = int(aux_block)
      cx%ccsd_ok = .false.
      call drop_ccsd_amplitudes(cx)
      status = TRC_OK
   end function trc_set_rccsd

   function trc_set_rccsd_convergence(handle, conv_energy, conv_amplitude, max_iterations, diis_size) &
      result(status) bind(c, name="trc_set_rccsd_convergence")
      !! The RI-CCSD iteration's stopping rule: it stops as converged when BOTH
      !! the change of the correlation energy between iterations is below
      !! `conv_energy` (Eh) and the largest change of any amplitude is below
      !! `conv_amplitude`. `max_iterations` caps the iterations and `diis_size`
      !! is the DIIS history length (1 switches DIIS off). Each 0 keeps the
      !! default: 1e-8, 1e-6, 100 and 8. A negative, NaN or infinite value is
      !! refused. A run that does not converge returns TRC_ERR_NOCONV.
      !! Clears a stored RI-CCSD result.
      type(c_ptr), value :: handle
      real(c_double), value :: conv_energy, conv_amplitude
      integer(c_int), value :: max_iterations, diis_size
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      ! Written so a NaN and an infinity fail: every comparison with a NaN is false.
      if (.not. (conv_energy >= 0.0_c_double .and. conv_energy <= huge(1.0_c_double))) then
         call refuse(cx, "trc_set_rccsd_convergence: conv_energy must be finite and >= 0 (0 keeps 1e-8)")
         return
      end if
      if (.not. (conv_amplitude >= 0.0_c_double .and. conv_amplitude <= huge(1.0_c_double))) then
         call refuse(cx, "trc_set_rccsd_convergence: conv_amplitude must be finite and >= 0 (0 keeps 1e-6)")
         return
      end if
      if (max_iterations < 0) then
         call refuse(cx, "trc_set_rccsd_convergence: max_iterations must be >= 0 (0 keeps 100)")
         return
      end if
      if (diis_size < 0) then
         call refuse(cx, "trc_set_rccsd_convergence: diis_size must be >= 0 (0 keeps 8, 1 is no DIIS)")
         return
      end if
      cx%cc_conv_energy = real(conv_energy, dp)
      cx%cc_conv_amplitude = real(conv_amplitude, dp)
      cx%cc_max_iterations = int(max_iterations)
      cx%cc_diis_size = int(diis_size)
      cx%ccsd_ok = .false.
      call drop_ccsd_amplitudes(cx)
      status = TRC_OK
   end function trc_set_rccsd_convergence

   function trc_set_rccsd_algorithm(handle, ladder, triples_routine, triples_budget_mib) result(status) &
      bind(c, name="trc_set_rccsd_algorithm")
      !! How the particle-particle ladder is formed, which routine computes (T)
      !! and how much memory the tiled one may take; none of them changes the
      !! energy. `ladder` is 0 to choose by operation count, 1 to assemble the
      !! (ac|bd) integrals in column batches, 2 to contract the three-index
      !! factors directly and never form them. `triples_routine` is 0 for the
      !! build's default (the ijk routine in a device build, the reference
      !! one in a host build), 1 for the reference routine, which runs on the
      !! host from the host copies, 2 for the tiled routine, the device one
      !! over virtual triples, which also runs on the host, more slowly, 3 for
      !! the ijk routine, the device one over occupied triples, 4 for the vtile
      !! routine, the device one over occupied triples in tiles of virtuals, whose
      !! memory is set by the tile width and holds no array of v^3 (it shares the tiles over ranks; its
      !! budget is the whole plan, 0 sizes it from 80 % of the free device memory), 5 (ABI 1.42) for the vblock
      !! routine, the device one over blocks of three virtual tiles and blocks of occupied orbitals, whose device
      !! memory is set by the two widths alone (planned from the free device memory, or from the budget as the whole
      !! plan); it shares its units over ranks, and reads t2 from the node's amplitude store when
      !! `TERCO_RCCSD_T_STORE=on`. `auto` still picks ijk.
      !! `triples_budget_mib`
      !! is the memory, in MiB and not necessarily whole, of the working tile of
      !! the routine that runs: the tiled routine's W (6 o^3 doubles, 48 o^3
      !! bytes per triple of virtuals, o active occupied orbitals) or the ijk
      !! routine's Q (24 v^3 bytes per occupied triple, v virtual orbitals).
      !! 0 is the routine's default: 1024 MiB for the tiled routine, 2048 MiB
      !! for the ijk one. Only the ijk routine raises its default to one
      !! triple when that is more, so its default never refuses; the tiled
      !! routine does not, and its 1024 MiB default does not hold one triple
      !! from o = 282. The reference routine has no budget. A budget below one
      !! triple of the routine that runs (the default one counts: the ijk
      !! routine in a device build and over several ranks; 1024 MiB holds one
      !! ijk triple only up to v = 355) makes the (T) step refuse once the
      !! RI-CCSD has converged (trc_run_rccsd returns TRC_ERR_UNSUPPORTED, the
      !! converged RI-CCSD stays readable). The tile is not all of (T)'s
      !! memory: the tiled routine's repacked amplitudes come on top, and the
      !! ijk routine's cache of integral slices is sized by the code, not by
      !! the budget: on a device build from the free device memory as
      !! max(min(0.8 free, free - 2 GiB) - the rest of its plan, 0) bytes,
      !! never fewer than 4 slices (so it can exceed 80 % of the free memory)
      !! nor more than 2 o; in a host build, or when the free memory is
      !! unknown, 16 GiB under the same clamp. A
      !! negative, NaN or infinite budget, or one above 1e12 MiB, is refused.
      !! An unrestricted (UHF) reference has its own ladder and (T): trc_run_rccsd refuses `ladder` 1 or 2 and
      !! `triples_routine` 2 to 5 (tiled, ijk, vtile, vblock) for it; `triples_routine` 0 is its GEMM
      !! routine in every build (on the device in a device build, on the CPU in a host build), 1 its host
      !! reference (small systems only), and the budget is the
      !! GEMM routine's tile (2048 MiB by default, raised to one triple; a triple takes about 16 v^3 bytes, v the larger
      !! virtual count of the two spins: the two frames of a mixed-spin tile). An explicit budget below one triple makes
      !! the (T) refuse as above, and
      !! trc_run_rccsd warns of it before the iterations.
      !! Clears a stored RI-CCSD result.
      type(c_ptr), value :: handle
      integer(c_int), value :: ladder, triples_routine
      real(c_double), value :: triples_budget_mib
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (ladder < 0 .or. ladder > 2) then
         call refuse(cx, "trc_set_rccsd_algorithm: ladder must be 0 (auto), 1 (assembled) or 2 (direct)")
         return
      end if
      if (triples_routine < 0 .or. triples_routine > 5) then
         call refuse(cx, "trc_set_rccsd_algorithm: triples_routine must be 0 (the build's default), 1 (reference), "// &
                     "2 (tiled), 3 (ijk), 4 (vtile) or 5 (vblock)")
         return
      end if
      ! Written so a NaN and an infinity fail: every comparison with a NaN is false. The upper bound keeps the byte
      ! count inside 64 bits.
      if (.not. (triples_budget_mib >= 0.0_c_double .and. triples_budget_mib <= 1.0e12_c_double)) then
         call refuse(cx, "trc_set_rccsd_algorithm: triples_budget_mib must be finite, >= 0 and at most 1e12 "// &
                     "(0 keeps 1024)")
         return
      end if
      cx%cc_ladder = int(ladder)
      cx%cc_triples_routine = int(triples_routine)
      cx%cc_triples_mib = real(triples_budget_mib, dp)
      cx%ccsd_ok = .false.
      call drop_ccsd_amplitudes(cx)
      status = TRC_OK
   end function trc_set_rccsd_algorithm

   function trc_set_rccsd_vv_stream(handle, mode) result(status)
      !! Whether the RI-CCSD ladder takes its tiles of the fitted (vv|P) from the host copy and sends them to the device,
      !! so that the device never needs to hold (vv|P) for it: 0 auto (on where (vv|P) is more than a quarter of the free
      !! device memory), 1 on, -1 off. On needs the half ladder form (`trc_set_rccsd_algorithm` ladder 0): an assembled
      !! or direct one is refused when the run starts. The energy does not change. The environment variable
      !! TERCO_RCCSD_VV_STREAM stands in for 0. Clears a stored RI-CCSD result.
      !! NOT a C entry point: a `bind(c)` function here is an additive ABI change (TRC_ABI_MINOR) that is not made yet, so
      !! only Fortran callers (the CLI) reach it.
      type(c_ptr), value :: handle
      integer(c_int), value :: mode
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (mode < -1 .or. mode > 1) then
         call refuse(cx, "trc_set_rccsd_vv_stream: mode must be -1 (off), 0 (auto) or 1 (on)")
         return
      end if
      cx%cc_vv_stream = int(mode)
      cx%ccsd_ok = .false.
      status = TRC_OK
   end function trc_set_rccsd_vv_stream

   function trc_set_rccsd_vv_shared(handle, mode) result(status)
      !! Whether the host copy of the streamed RI-CCSD (vv|P) is ONE array per node, in an MPI shared-memory window the ranks
      !! of the node map, instead of a private copy on every rank: 0 auto (shared when the stream is on and some node of the
      !! run has more than one rank), 1 on (needs the stream on and a communicator), -1 off. The energy does not change; the
      !! host memory of a node drops from one copy per rank to one. The environment variable TERCO_RCCSD_VV_SHARED stands in
      !! for 0. Clears a stored RI-CCSD result.
      !! NOT a C entry point, as `trc_set_rccsd_vv_stream`: only Fortran callers (the CLI) reach it.
      type(c_ptr), value :: handle
      integer(c_int), value :: mode
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (mode < -1 .or. mode > 1) then
         call refuse(cx, "trc_set_rccsd_vv_shared: mode must be -1 (off), 0 (auto) or 1 (on)")
         return
      end if
      cx%cc_vv_shared = int(mode)
      cx%ccsd_ok = .false.
      status = TRC_OK
   end function trc_set_rccsd_vv_shared

   function trc_set_rccsd_gather(handle, mode) result(status) bind(c, name="trc_set_rccsd_gather")
      !! Whether a multi-rank RI-CCSD solve that took the slab route gathers its converged t2 onto the ranks: 0 auto (the memory
      !! verdict of the node decides), -1 off (the solve ends slabs-only: only the vblock (T) reads the amplitudes, through the
      !! node's amplitude store). There is no "on": a gather the memory verdict refused cannot be forced, so any other value is
      !! refused. The energy does not change. A solve that did not take the slab route, or one rank, ignores it. Over ranks the
      !! worst setting wins, so every rank ends the same way. Clears a stored RI-CCSD result.
      type(c_ptr), value :: handle
      integer(c_int), value :: mode
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (mode /= 0 .and. mode /= -1) then
         call refuse(cx, "trc_set_rccsd_gather: mode must be -1 (off) or 0 (auto)")
         return
      end if
      cx%cc_gather = int(mode)
      cx%ccsd_ok = .false.
      status = TRC_OK
   end function trc_set_rccsd_gather

   subroutine trc_build_comm(fcomm, comm, ok, status)
      !! THE ONE PLACE `fcomm` (a caller's Fortran communicator handle, as
      !! every C entry point below receives it) becomes terco's own comm_t.
      !! Every entry that takes or stores an `fcomm` -- capi_scf_mpi,
      !! capi_rimp2, and trc_run_scf/trc_run_rimp2/trc_context_eri through
      !! the context's cx%fcomm -- calls this rather than repeating the
      !! conversion.
      !!
      !! `fcomm` of -1 means one rank, no MPI: `ok` comes back .false. and
      !! `comm` is not built, so the caller takes its non-collective path.
      !! Any other value is the Fortran handle of an intra-communicator the
      !! caller already has open: MPI_Comm_c2f from C, the MPI_VAL of an
      !! mpi_f08 handle, or the plain integer the legacy `mpi` module uses.
      !! ANY such communicator is accepted -- there is no MPI_COMM_WORLD
      !! check here, deliberately, because GAMESS's DDI hands libraries its
      !! *compute* communicator, not MPI_COMM_WORLD: DDI's data-server
      !! ranks sit in MPI_COMM_WORLD but never call into terco, so waiting
      !! on MPI_COMM_WORLD from inside terco would hang on the first
      !! collective. A fragment method's per-fragment sub-communicator is
      !! the same story. This IS collective, over whatever communicator
      !! `fcomm` names: comm_from_handle duplicates it (MPI_Comm_dup), so
      !! every rank of that communicator must call this together.
      !!
      !! The duplicate is what makes ownership work: terco's `comm` is its
      !! own copy, so `comm%finalize()` after the run frees only that copy.
      !! The caller's own handle is never touched and stays open for
      !! whatever else it is used for (other DDI traffic, another library)
      !! during and after this call.
      !!
      !! A communicator of size 1 -- a one-rank fragment -- needs no special
      !! case: MPI_Comm_dup and the node split below are both defined, and
      !! well-behaved, on a single-rank communicator.
      !!
      !! Binds this rank's device by NODE-LOCAL rank, not by comm%rank():
      !! a DDI compute communicator or a fragment sub-communicator is not
      !! guaranteed to be node-ordered (rank 0 and rank 1 of it need not be
      !! on the same node, or even adjacent on one), so binding by comm%rank()
      !! directly could stack two ranks of one node on the same device
      !! while another device sat idle. Splitting by shared memory
      !! (comm%split(), MPI_COMM_TYPE_SHARED under the hood) finds the
      !! ranks that actually share a node; the node communicator is scratch
      !! and is freed here, before returning.
      integer(c_int), intent(in) :: fcomm
      type(comm_t), intent(out) :: comm
      logical, intent(out) :: ok
      integer(c_int), intent(out) :: status
      type(comm_t) :: node_comm
      integer :: dev
      ok = .false.
      status = TRC_OK
      if (fcomm == -1) return
      comm = comm_from_handle(int(fcomm))
      if (comm%is_null()) then
         status = TRC_ERR_BADARG
         return
      end if
      node_comm = comm%split()
      dev = trc_bind_device(node_comm%rank())
      call node_comm%finalize()
      ok = .true.
   end subroutine trc_build_comm

   subroutine log_function_counts(cx)
      !! The sizes first, before any guess runs: a SAD guess on a large
      !! system takes long enough that a wrong basis file should show now,
      !! not after it.
      type(context_box), intent(in) :: cx
      call global_logger%info("   basis functions  : "//to_string(scf_space_nao(cx%bb))// &
                              merge(" (spherical)", " (Cartesian)", cx%bb%b%spherical))
      if (cx%have_jkfit .and. cx%opts%df) then
         call global_logger%info("   auxiliary (JK)   : "//to_string(scf_space_nao(cx%jb))//" functions")
      end if
      if (cx%have_aux) then
         call global_logger%info("   auxiliary (RI)   : "//to_string(scf_space_nao(cx%ab))//" functions")
      end if
   end subroutine log_function_counts

   logical function projected_guess_check(cx, n, nspin, status) result(ok)
      !! Whether the PROJECTED guess has a previous orbital set to project: one
      !! must exist (`cx%bb%cmo` is stored by any run with at least one
      !! iteration, right after the trc_scf_run call in `trc_run_scf`, gated on
      !! `iterations == 0`, not on `converged`, so "converged" would overstate
      !! what is required), at THIS run's own size and spin, with integer
      !! occupations. Not ok: `cx%message` and `status` say why.
      type(context_box), intent(inout) :: cx
      integer, intent(in) :: n, nspin
      integer(c_int), intent(inout) :: status
      ok = .false.
      if (.not. allocated(cx%bb%cmo)) then
         cx%message = "trc_run_scf: guess projected but no previous SCF has run yet"
         status = TRC_ERR_STATE
      else if (cx%opts%frac_occ) then
         cx%message = "trc_run_scf: guess projected does not support fractional occupation "// &
                      "(scf_context_project_density's occupations are integer)"
         status = TRC_ERR_STATE
      else if (size(cx%bb%cmo, 1) /= n .or. size(cx%bb%cmo, 3) /= nspin) then
         cx%message = "trc_run_scf: guess projected needs a previous SCF at the SAME size "// &
                      "and spin as this one (basis/molecule/unrestricted must not have changed)"
         status = TRC_ERR_STATE
      else
         ok = .true.
      end if
   end function projected_guess_check

   logical function df_fit_ensure(cx, nalpha) result(ok)
      !! --df: the fit made once per (molecule, basis, jkfit) and carried across
      !! runs. Not ok: `cx%message` says why.
      type(context_box), intent(inout) :: cx
      integer, intent(in) :: nalpha
      type(trc_pairlist_t) :: pl
      type(error_t) :: dferr
      ok = .false.
      if (.not. cx%have_jkfit) then
         cx%message = "trc_run_scf: --df needs a jkfit basis (trc_set_jkfit_json)"
         return
      end if
      call pl%build(cx%bb%b, cx%opts%eri_thresh)
      call pl%to_device()
      call cx%dfjk%setup(cx%bb%b, cx%jb%b, pl, cx%la, dferr, nocc_hint=max(nalpha, 1))
      call pl%release()
      if (dferr%has_error()) then
         cx%message = dferr%get_message()
         return
      end if
      cx%df_fit_ok = .true.
      ok = .true.
   end function df_fit_ensure

   recursive function trc_run_scf(handle) result(status) bind(c, name="trc_run_scf")
      !! Needs the molecule and the basis. Builds the guess it was asked for,
      !! runs, keeps everything in the context.
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_scf_options_t) :: opts
      type(comm_t) :: comm
      type(error_t) :: err
      real(dp), allocatable :: dg(:, :, :), hsap(:, :)
      type(trc_scf_guess_t), allocatable :: guess
         !! Allocated for the guesses that are not a density (SAP's Hamiltonian,
         !! the projected previous orbitals); an unallocated actual argument is
         !! an absent `guess`.
      integer :: nelec, nunp, nalpha, nbeta, nspin, n, nc
      integer :: nocc(2)
      logical :: collective, talk
      type(trc_sym_scf_t), allocatable :: ssym
         !! Allocated only for a run in a group of more than one operation: an
         !! unallocated actual argument is an absent `sym`, so every other run
         !! takes exactly the path it always took.
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%scf_ok = .false.
      cx%rimp2_ok = .false.
      cx%ccsd_ok = .false.
      cx%scf_loaded = .false.
      call drop_ccsd_amplitudes(cx)
      cx%tddft_ok = .false.
      cx%rimp2_timed = .false.   ! trc_timing must not report the previous run's rimp2.*
      cx%grad_ok = .false.
      cx%sym_active = .false.
      cx%sym_ran = .false.
      cx%opts%grid_rotation = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
      call scf_inputs_check(cx, "trc_run_scf", status)
      if (status /= TRC_OK) return
      status = TRC_ERR_BADARG
      if (len(elements_refusal(cx)) > 0) then
         cx%message = "trc_run_scf: "//elements_refusal(cx)
         return
      end if
      if (len(ecp_guess_refusal(cx)) > 0) then
         status = TRC_ERR_UNSUPPORTED
         cx%message = "trc_run_scf: "//ecp_guess_refusal(cx)
         return
      end if
      ! `n` is the SCF's own space (nao_sph if spherical); `nc` is always
      ! the Cartesian count, for the one place below (SAP) that still
      ! builds something in Cartesian space before handing it to the SCF.
      n = scf_space_nao(cx%bb)
      nc = cx%bb%b%nao
      nelec = nint(sum(cx%at_z)) - cx%charge
      nunp = cx%multiplicity - 1
      status = TRC_ERR_BADARG
      if (nelec <= 0 .or. nunp > nelec .or. mod(nelec - nunp, 2) /= 0) then
         cx%message = "trc_run_scf: charge and multiplicity do not fit the electron count "// &
                      "(must be a positive number of electrons)"
         return
      end if
      nalpha = (nelec + nunp)/2
      nbeta = nelec - nalpha
      if (nalpha > n) then
         cx%message = "trc_run_scf: more electrons than functions"
         return
      end if
      ! A shell above this build's four-centre kernels has no kernel: its
      ! integrals came out as NaN and the run died much later in the
      ! eigensolver. Checked even under --df, whose SAD guess still runs
      ! four-centre atomic SCFs; trc_max_angular_momentum gives the
      ! ceilings up front.
      if (.not. cx%opts%df .or. cx%guess_kind == TRC_GUESS_SAD .or. cx%guess_kind == TRC_GUESS_SADQ) then
         block
            character(len=:), allocatable :: refusal
            refusal = eri_lmax_refusal(cx%bb%b)
            if (len(refusal) > 0) then
               status = TRC_ERR_UNSUPPORTED
               cx%message = "trc_run_scf: "//refusal
               return
            end if
         end block
      end if
      call scf_settings_spin_rule(nalpha, nbeta, cx%opts%unrestricted, cx%opts%frac_occ, cx%opts%nelec_frac, nspin, nocc)
      ! The communicator first, so the guess below binds the same device
      ! the SCF will and says what it did once, on rank 0, not once per
      ! rank. Every `return` from here on frees it.
      call trc_build_comm(cx%fcomm, comm, collective, status)
      if (status /= TRC_OK) return
      ! A frame an earlier symmetric run moved the molecule to is kept only for
      ! a run that continues it; any other run starts from the caller's own.
      if (cx%sym_moved .and. (.not. symmetry_wanted(cx) .or. .not. cx%sym_frame_ok)) call restore_input_frame(cx)
      ! Symmetry before the guess: it moves the molecule to the standard frame,
      ! and the guess is built on the basis where it then stands.
      if (symmetry_wanted(cx) .or. allocated(cx%sym_req%irrep_nelec)) then
         call symmetry_setup(cx, nspin, nocc, collective, ssym, status)
         if (status /= TRC_OK) then
            if (collective) call comm%finalize()
            return
         end if
         if (allocated(ssym)) then
            cx%sym_run_opts = cx%opts
            cx%sym_run_guess = cx%guess_kind
         end if
      end if
      status = TRC_ERR_BADARG   ! what the guess's own failures below report
      talk = cx%opts%verbose
      cx%log_root = .true.
      if (collective) cx%log_root = comm%rank() == 0
      if (collective) talk = talk .and. cx%log_root
      ! Once per context; a later run only grows the workspace to n.
      call cx%la%init(n)
      ! The sizes first, before any guess runs: a SAD guess on a large
      ! system takes long enough that a wrong basis file should show now,
      ! not after it.
      if (talk) call log_function_counts(cx)
      ! --- the guess, BEFORE the --df fit below -----------------------------
      ! SAD/SADQ's atomic sub-SCFs (trc_sad_build/trc_sadq_build) run the
      ! ordinary four-centre `eri%fock_resident` path regardless of
      ! `cx%opts%df` -- SAD never fits its own tiny aux basis, by design (see
      ! trc_sad.F90's own header). The FIRST four-centre kernel launch of the
      ! process -- here, the SAD atom's, however tiny its own basis is --
      ! pays a one-time cost that is never given back for the rest of the
      ! process: measured on a V100, ~4.7 GiB when it runs with ~24 GiB
      ! already committed (the order this file had before), ~8.9 GiB when it
      ! runs first against ~31 GiB free. It is NOT a fixed, problem-size-
      ! independent reservation -- its size tracks how much is free when it
      ! fires, which is exactly why paying it HERE, first, matters: every
      ! allocation after it (`cx%dfjk%setup`'s B, and its own free-memory-
      ! aware block sizing in `scf_df_choose_setup_block`/`choose_qb`) then sees the
      ! device's true remaining budget instead of one this cost is about to
      ! shrink out from under it. Measured consequence at w40 cc-pVDZ --df
      ! (1000 functions, naux 10640, B alone ~19.8 GiB): with the fit BEFORE
      ! the guess (the old order), `scf_df_choose_setup_block` sized its (mu nu|P)
      ! scratch against free memory that had not yet paid this cost, and the
      ! run died with CUDA_ERROR_OUT_OF_MEMORY inside that scratch's own
      ! allocation; with the fit AFTER (this order), the same run converges
      ! in 12 iterations with free memory flat at ~1.09 GiB from the first
      ! Fock build on. The two blocks set disjoint state (`dg`/`hsap`/
      ! `opts%guess` here, `cx%dfjk`/`cx%df_fit_ok` below) and neither reads
      ! the other's, so swapping their order changes nothing but the order
      ! memory gets claimed in.
      opts = run_options(cx)
      select case (cx%guess_kind)
      case (TRC_GUESS_CORE)
         opts%guess = "core"
      case (TRC_GUESS_GWH)
         opts%guess = "gwh"
      case (TRC_GUESS_SAD, TRC_GUESS_SADQ)
         ! SADQ is SAD with the molecule's charge on its atoms (trc_sad);
         ! split out, as minao_guess_build is, to keep this dispatch short.
         call sad_guess_build(cx, nelec, nspin, cx%guess_kind == TRC_GUESS_SADQ, talk, dg, err)
         if (err%has_error()) then
            cx%message = err%get_message()
            if (collective) call comm%finalize()
            return
         end if
      case (TRC_GUESS_SAP)
         ! SAP hands back a one-electron operator, not a density, so it goes
         ! in through `guess%hamiltonian` below rather than `dg`; sap_guess_build (below,
         ! split out for the same reason as sad_guess_build) builds it from
         ! the analytic one-electron matrices and a quadrature over free-atom
         ! potentials, transformed to this SCF's own space exactly as SAD's
         ! own density is.
         call sap_guess_build(cx%bb%b, cx%opts%eri_thresh, n, nc, talk, hsap, err)
         if (err%has_error()) then
            cx%message = err%get_message()
            if (collective) call comm%finalize()
            return
         end if
      case (TRC_GUESS_MINAO)
         ! No free-atom SCF and nothing cached (unlike SAD/SADQ above): this
         ! is a single cross-basis projection -- minao_guess_build, below,
         ! split out of this dispatch to keep it off trc_run_scf's own line
         ! count.
         call minao_guess_build(cx%bb%b, n, nspin, opts%lindep_thresh, opts%eri_thresh, dg, err)
         if (err%has_error()) then
            cx%message = err%get_message()
            if (collective) call comm%finalize()
            return
         end if
      case (TRC_GUESS_GIVEN)
         if (.not. allocated(cx%dguess)) then
            cx%message = "trc_run_scf: guess GIVEN but no density was given"
            status = TRC_ERR_STATE
            if (collective) call comm%finalize()
            return
         end if
         if (size(cx%dguess, 3) /= nspin) then
            cx%message = "trc_run_scf: the given density has the wrong spin count for this molecule"
            if (collective) call comm%finalize()
            return
         end if
         dg = cx%dguess
      case (TRC_GUESS_PROJECTED)
         ! `dg` stays unallocated here -- the new overlap this guess needs
         ! to project into only exists once `trc_scf_run`'s own
         ! `scf_context%setup` has built it, so the projection itself runs
         ! INSIDE that call (its `guess%orbitals`), not here.
         ! `projected_guess_check` only validates that there IS a previous
         ! orbital set, at THIS run's own size, to project.
         if (.not. projected_guess_check(cx, n, nspin, status)) then
            if (collective) call comm%finalize()
            return
         end if
         allocate (guess)
         guess%orbitals = cx%bb%cmo
      case default
         cx%message = "trc_run_scf: unknown guess kind"
         if (collective) call comm%finalize()
         return
      end select
      ! The guess just paid (or re-confirmed already-paid) the SAD atomic
      ! sub-SCF's own one-time CUDA local-memory reservation -- see
      ! trc_release_local_mem_reservation's own header. Nothing left in a
      ! --df run ever launches that four-centre class again (scf_fock_build_g skips
      ! eri%fock_resident entirely under --df), so give it back before `the
      ! fit` below sizes its own scratch against free memory that cost is
      ! about to vacate: that ordering is this branch's own fix for the w40
      ! OOM, and shrinking the reservation here is what makes the memory it
      ! freed actually available rather than merely counted as "free" by a
      ! query that cannot tell the difference.
      if (cx%opts%df) call trc_release_local_mem_reservation()
      ! --- --df: fit once per (molecule, basis, jkfit), carried across runs
      if (cx%opts%df .and. .not. cx%df_fit_ok) then
         if (.not. df_fit_ensure(cx, nalpha)) then
            if (collective) call comm%finalize()
            return
         end if
      end if
      if (allocated(hsap)) then
         allocate (guess)
         guess%hamiltonian = hsap
      end if
      if (collective) then
         call trc_scf_run(cx%bb%b, nalpha, nbeta, opts, cx%res, dguess=dg, comm=comm, guess=guess, la=cx%la, &
                          scf_dfjk=cx%dfjk, grid_cache=cx%kgrid, pair_eri_cache=cx%peri, ecp=cx%ecp)
      else
         call trc_scf_run(cx%bb%b, nalpha, nbeta, opts, cx%res, dguess=dg, guess=guess, la=cx%la, scf_dfjk=cx%dfjk, &
                          grid_cache=cx%kgrid, pair_eri_cache=cx%peri, sym=ssym, ecp=cx%ecp)
      end if
      if (collective) call comm%finalize()
      if (cx%res%sym_declined) then
         ! An on/auto request meets a basis with linear dependences: the SO
         ! blocks would drop different functions than C1 does, so this run is C1.
         call note_c1_fallback(cx, "a basis with linear dependences (functions dropped)")
         if (allocated(ssym)) call ssym%release()
         call restore_input_frame(cx)
         cx%sym_suppressed = .true.
         status = trc_run_scf(handle)
         cx%sym_suppressed = .false.
         return
      end if
      cx%message = cx%res%message
      if (len_trim(cx%res%message) > 0 .and. cx%res%iterations == 0) then
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      ! the orbitals, where the old RI-MP2 entry also looks for them
      if (allocated(cx%bb%cmo)) deallocate (cx%bb%cmo, cx%bb%eps)
      allocate (cx%bb%cmo(n, n, nspin), cx%bb%eps(n, nspin))
      cx%bb%cmo = cx%res%cmo
      cx%bb%eps = cx%res%eps
      cx%cmo_standard = cx%sym_moved
      cx%bb%nalpha = nalpha
      cx%bb%nbeta = nbeta
      cx%nalpha = nalpha
      cx%nbeta = nbeta
      cx%scf_ok = .true.
      if (allocated(ssym)) then
         cx%sym_active = .true.
         call ssym%release()
      end if
      ! The settings `cx%kgrid` was just built at (empty/false if `opts%dft`
      ! was false), snapshotted for `trc_run_gradient`'s own staleness
      ! check -- see `context_box%kgrid`'s own header.
      cx%kgrid_level = opts%grid_level
      cx%kgrid_max_pts = opts%grid_max_pts
      cx%kgrid_rho_tol = opts%rho_tol
      cx%kgrid_nlc_level = opts%nlc_grid_level
      cx%kgrid_rotation = opts%grid_rotation
      status = merge(TRC_OK, TRC_ERR_NOCONV, cx%res%converged)
   end function trc_run_scf

   logical function trc_symmetry_requested(handle) result(wanted)
      !! Whether the caller EXPLICITLY asked for symmetry (not a bind(c) entry:
      !! for the geometry optimiser, which moves the atoms between runs and so
      !! cannot share a standard frame with a symmetric SCF, and refuses). The
      !! on/auto request is not one: see trc_symmetry_suppress_default.
      type(c_ptr), intent(in) :: handle
      type(context_box), pointer :: cx
      wanted = .false.
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      wanted = symmetry_wanted(cx) .and. .not. sym_lenient(cx)
   end function trc_symmetry_requested

   pure logical function sym_lenient(cx) result(lenient)
      !! Whether the request is an on/auto one that reports in the input frame
      !! and runs in C1 where symmetry is not supported. Fixed irrep occupations
      !! (trc_set_irrep_nelec) make it strict, as a named group is: they only
      !! mean something in a symmetric run, never in a silent C1.
      type(context_box), intent(in) :: cx
      lenient = cx%sym_req%lenient .and. .not. allocated(cx%sym_req%irrep_nelec)
   end function sym_lenient

   pure logical function symmetry_wanted(cx) result(wanted)
      !! A symmetry request that is more than "no symmetry": `auto`, or a
      !! group other than C1 (a requested C1 runs the old path unchanged).
      type(context_box), intent(in) :: cx
      wanted = cx%sym_req%mode /= SYM_OFF .and. .not. (cx%sym_req%mode == SYM_EXPLICIT .and. cx%sym_req%group == "C1") &
               .and. .not. cx%sym_suppressed
   end function symmetry_wanted

   pure logical function report_input_frame(cx) result(input)
      !! Whether the getters return the caller's input frame: the molecule is
      !! held in a standard frame, and the report frame is `input` (1), or
      !! left to the default rule (-1) with an on/auto symmetry request.
      type(context_box), intent(in) :: cx
      input = .false.
      if (.not. cx%sym_moved) return
      select case (cx%sym_report)
      case (1)
         input = .true.
      case (0)
         input = .false.
      case default
         input = sym_lenient(cx)
      end select
   end function report_input_frame

   subroutine restore_input_frame(cx)
      !! Put the molecule (and every basis centre) back on the coordinates the
      !! caller gave, and forget the frame. Invalidates the runs.
      type(context_box), intent(inout) :: cx
      real(dp), allocatable :: dl(:, :, :)
      logical :: ok
      integer :: s
      if (.not. cx%sym_moved) return
      if (cx%cmo_standard .and. allocated(cx%bb%cmo)) then
         ! The orbitals stay for a later projected guess, which projects them
         ! onto the input geometry: C_input = D C_standard, whatever the report
         ! frame (the getters' to_input_orbitals depends on it, this does not).
         call frame_rot_blocks(cx, dl, ok)
         if (ok) then
            do s = 1, size(cx%bb%cmo, 3)
               call sym_frame_rotate_rows(cx%bb%b, dl, cx%bb%cmo(:, :, s))
            end do
         else
            deallocate (cx%bb%cmo, cx%bb%eps)
         end if
      end if
      cx%cmo_standard = .false.
      call hessian_set_geometry(cx, cx%at_r_input)
      cx%sym_moved = .false.
      cx%sym_frame_ok = .false.
   end subroutine restore_input_frame

   subroutine frame_rot_blocks(cx, dl, ok)
      !! The per-shell AO rotation blocks of the held standard frame
      !! (trc_sym_frame): `C_input = D C_standard`.
      type(context_box), intent(in) :: cx
      real(dp), allocatable, intent(out) :: dl(:, :, :)
      logical, intent(out) :: ok
      type(error_t) :: err
      call sym_frame_rot_blocks(cx%sym_geom%rot, cx%bb%b%spherical, maxval(cx%bb%b%sh_l), dl, err)
      ok = .not. err%has_error()
   end subroutine frame_rot_blocks

   subroutine to_input_orbitals(cx, c)
      !! `c(n, n, nspin)` orbitals of the held standard frame, in place, to
      !! the input frame. A no-op unless the getters report the input frame.
      type(context_box), intent(in) :: cx
      real(dp), intent(inout) :: c(:, :, :)
      real(dp), allocatable :: dl(:, :, :)
      logical :: ok
      integer :: s
      if (.not. report_input_frame(cx)) return
      call frame_rot_blocks(cx, dl, ok)
      if (.not. ok) return
      do s = 1, size(c, 3)
         call sym_frame_rotate_rows(cx%bb%b, dl, c(:, :, s))
      end do
   end subroutine to_input_orbitals

   subroutine to_input_density(cx, d)
      !! As to_input_orbitals, for `d(n, n, nspin)`: `D_in = D D_std D^T`.
      type(context_box), intent(in) :: cx
      real(dp), intent(inout) :: d(:, :, :)
      real(dp), allocatable :: dl(:, :, :)
      logical :: ok
      integer :: s
      if (.not. report_input_frame(cx)) return
      call frame_rot_blocks(cx, dl, ok)
      if (.not. ok) return
      do s = 1, size(d, 3)
         call sym_frame_rotate_dmat(cx%bb%b, dl, d(:, :, s))
      end do
   end subroutine to_input_density

   function geometry_for_report(cx) result(r)
      !! The geometry the getters return: the held one, or the symmetrised
      !! geometry in the input frame.
      type(context_box), intent(in) :: cx
      real(dp) :: r(3, cx%natm)
      if (report_input_frame(cx)) then
         r = sym_frame_to_input(cx%sym_geom%rot, cx%sym_geom%shift, cx%at_r)
      else
         r = cx%at_r
      end if
   end function geometry_for_report

   function gradient_for_report(cx) result(g)
      !! `cx%grad` rotated back to the input frame (each atomic vector by
      !! rot^T), when the getters report it.
      type(context_box), intent(in) :: cx
      real(dp) :: g(3, cx%natm)
      integer :: a
      g = cx%grad
      if (.not. report_input_frame(cx)) return
      do a = 1, cx%natm
         g(:, a) = matmul(transpose(cx%sym_geom%rot), cx%grad(:, a))
      end do
   end function gradient_for_report

   subroutine sym_to_c1(handle, cx, what, rerun)
      !! A default symmetry request meets a path the symmetric SCF does not
      !! support (`what` names it): the context runs in C1 from now on (until
      !! trc_set_symmetry), logging one line. The caller refuses an explicit
      !! request instead. When the last SCF was symmetric its frame, orbitals
      !! and density are the standard frame's, so with `rerun` the SCF is
      !! repeated in C1 on the caller's own coordinates.
      type(c_ptr), intent(in) :: handle
      type(context_box), intent(inout) :: cx
      character(len=*), intent(in) :: what
      logical, intent(in) :: rerun
      logical :: again
      integer(c_int) :: st, guess_now
      type(trc_scf_options_t) :: opts_now
      call note_c1_fallback(cx, what)
      again = cx%sym_moved .and. cx%scf_ok .and. rerun
      cx%sym_suppressed = .true.
      call restore_input_frame(cx)
      if (again) then
         ! The SCF as it was run, whatever the caller has set since (the entry
         ! that follows is about that SCF); a failed repeat leaves the context
         ! without a result, which the caller's own state check reports.
         opts_now = cx%opts
         guess_now = cx%guess_kind
         cx%opts = cx%sym_run_opts
         cx%guess_kind = cx%sym_run_guess
         st = trc_run_scf(handle)
         cx%opts = opts_now
         ! the held grids (kgrid) are now the C1 rerun's, built on the input axes
         cx%opts%grid_rotation = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
         cx%guess_kind = guess_now
         if (st /= TRC_OK .and. st /= TRC_ERR_NOCONV) cx%scf_ok = .false.
      end if
   end subroutine sym_to_c1

   subroutine note_c1_fallback(cx, what)
      type(context_box), intent(in) :: cx
      character(len=*), intent(in) :: what
      if (cx%opts%verbose) call global_logger%info("   symmetry         : on (auto), but "//what// &
                                                   " is not supported with symmetry yet: running in C1")
   end subroutine note_c1_fallback

   subroutine trc_symmetry_suppress_default(handle)
      !! For the geometry optimiser (a Fortran-only entry, not bind(c)): the
      !! default symmetry request runs in C1 from now on, because the
      !! optimiser moves the atoms between runs and a symmetric run would
      !! move them to its own frame. An explicit request is left alone (the
      !! caller refuses it with trc_symmetry_requested).
      type(c_ptr), intent(in) :: handle
      type(context_box), pointer :: cx
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (.not. symmetry_wanted(cx)) return
      if (sym_lenient(cx)) call sym_to_c1(handle, cx, "a geometry optimisation", .false.)
   end subroutine trc_symmetry_suppress_default

   subroutine sym_unsupported(cx, collective, why, what)
      !! What a symmetric run of this context cannot do yet, or an empty `why`.
      !! `why` is the refusal an explicit request gets; `what` names the
      !! feature for the line an on/auto request logs when it falls back.
      type(context_box), intent(in) :: cx
      logical, intent(in) :: collective
      character(len=:), allocatable, intent(out) :: why, what
      why = ""
      what = ""
      if (collective) then
         ! The irrep labels of the orbitals live on the rank that ran the SCF and
         ! are not broadcast; refusing is the whole of MPI support for now.
         what = "more than one rank"
         why = "trc_run_scf: symmetry is not supported with more than one rank yet (the orbital irrep "// &
               "labels are not broadcast); use symmetry = off"
      else if (cx%opts%df) then
         what = "density fitting"
         why = "trc_run_scf: symmetry is not supported with density fitting yet; use symmetry = off"
      else if (len_trim(cx%opts%pcm_model) > 0) then
         what = "PCM"
         why = "trc_run_scf: symmetry is not supported with PCM yet; use symmetry = off"
      else if (cx%opts%frac_occ) then
         what = "fractional occupations"
         why = "trc_run_scf: symmetry is not supported with fractional occupations; use symmetry = off"
      else if (cx%guess_kind == TRC_GUESS_GIVEN .or. cx%guess_kind == TRC_GUESS_PROJECTED) then
         what = "a given or projected guess"
         why = "trc_run_scf: a given or projected guess is in the input frame, and a symmetric run moves "// &
               "the molecule to the standard frame; use symmetry = off with that guess"
      else if (cx%opts%soscf .and. sym_lenient(cx)) then
         ! An explicit request meets the driver's own refusal, as before.
         what = "second-order SCF"
         why = "trc_run_scf: second-order SCF is not supported with symmetry"
      else if (cx%opts%mom .and. sym_lenient(cx)) then
         ! MOM chooses occupations across irreps; an explicit request meets
         ! the driver's own refusal, as --soscf does.
         what = "the maximum overlap method"
         why = "trc_run_scf: mom is not supported with symmetry"
      else if (cx%opts%gdm .and. sym_lenient(cx)) then
         what = "geometric direct minimisation"
         why = "trc_run_scf: gdm is not supported with symmetry"
      end if
   end subroutine sym_unsupported

   subroutine symmetry_setup(cx, nspin, nocc, collective, ssym, status)
      !! Everything a symmetric run needs before the guess: the refusals for
      !! the paths that do not support symmetry yet, the detection (once per
      !! geometry), the move to the standard frame, the SO basis, and the
      !! fixed irrep occupations. Leaves `ssym` unallocated when the group
      !! used is C1. `status` is TRC_OK or the reason, with `cx%message` set.
      type(context_box), intent(inout) :: cx
      integer, intent(in) :: nspin
      integer, intent(in) :: nocc(2)
      logical, intent(in) :: collective
      type(trc_sym_scf_t), allocatable, intent(inout) :: ssym
      integer(c_int), intent(out) :: status
      type(error_t) :: err
      type(trc_sym_geom_t) :: geom
      character(len=3) :: name
      character(len=:), allocatable :: why, what
      integer :: s

      status = TRC_ERR_UNSUPPORTED
      if (.not. symmetry_wanted(cx)) then
         cx%message = "trc_run_scf: irrep_nelec fixes occupations per irrep and needs a symmetry request "// &
                      "other than off/C1 (trc_set_symmetry)"
         status = TRC_ERR_BADARG
         return
      end if
      ! What the symmetric SCF cannot do yet: an explicit request is refused with
      ! the reason; an on/auto request runs this SCF in C1 instead.
      call sym_unsupported(cx, collective, why, what)
      if (len(why) > 0) then
         if (sym_lenient(cx)) then
            call note_c1_fallback(cx, what)
            call restore_input_frame(cx)
            status = TRC_OK
         else
            cx%message = why
         end if
         return
      end if

      if (.not. cx%sym_frame_ok) then
         if (cx%sym_req%mode == SYM_EXPLICIT) then
            geom = sym_geom_detect(cx%at_r, cx%elements, err, tol=cx%sym_req%tol, ghost=cx%at_z == 0.0_dp, &
                                   basis_id=sym_ao_atom_classes(cx%bb%b, cx%elements, cx%ecp), &
                                   requested=cx%sym_req%group)
         else
            geom = sym_geom_detect(cx%at_r, cx%elements, err, tol=cx%sym_req%tol, ghost=cx%at_z == 0.0_dp, &
                                   basis_id=sym_ao_atom_classes(cx%bb%b, cx%elements, cx%ecp))
         end if
         if (err%has_error()) then
            cx%message = "trc_run_scf: "//err%get_message()
            status = TRC_ERR_BADARG
            return
         end if
         name = sym_run_choose_group(cx%sym_req, geom, err)
         if (err%has_error()) then
            cx%message = "trc_run_scf: "//err%get_message()
            status = TRC_ERR_BADARG
            return
         end if
         cx%sym_geom = geom
         cx%sym_used = name
         ! The molecule (and every basis centre) goes to the symmetrised,
         ! standard-frame geometry; the SCF and any gradient run there.
         if (name /= "C1") then
            if (allocated(cx%at_r_input)) deallocate (cx%at_r_input)
            cx%at_r_input = cx%at_r
            call hessian_set_geometry(cx, geom%r_std)
            cx%sym_moved = .true.
         end if
         cx%sym_frame_ok = .true.
      end if
      cx%sym_ran = .true.
      status = TRC_OK
      if (cx%sym_used == "C1") then
         if (allocated(cx%sym_req%irrep_nelec)) then
            status = TRC_ERR_BADARG
            cx%message = "trc_run_scf: irrep_nelec needs a point group other than C1; this molecule's supported "// &
                         "group is C1"
         end if
         return
      end if

      allocate (ssym)
      ssym%skeleton = cx%sym_req%skeleton
      ssym%decline_lindep = sym_lenient(cx)
      ! An on/auto request reports in the input frame, so its DFT and VV10 grids are
      ! the grids of the input axes (the Lebedev points rotated into the standard
      ! frame); an explicit request keeps the lab-oriented, group-symmetric grid.
      if (sym_lenient(cx)) cx%opts%grid_rotation = reshape(cx%sym_geom%rot, [9])
      ssym%geom = cx%sym_geom
      ssym%ao = sym_ao_build(cx%bb%b, cx%sym_geom, err)
      if (err%has_error()) then
         ! Detection already keeps apart atoms whose shells differ, so this is
         ! a basis the SO construction cannot map. Put the molecule back (the
         ! next run detects again); an on/auto request then runs in C1.
         deallocate (ssym)
         cx%opts%grid_rotation = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
         call restore_input_frame(cx)
         if (sym_lenient(cx)) then
            call note_c1_fallback(cx, "this basis ("//err%get_message()//")")
            cx%sym_used = "C1"
            status = TRC_OK
         else
            cx%message = "trc_run_scf: "//err%get_message()
            status = TRC_ERR_UNSUPPORTED
         end if
         return
      end if
      if (allocated(cx%sym_irrep_dim)) deallocate (cx%sym_irrep_dim)
      cx%sym_irrep_dim = ssym%ao%irrep_dim
      if (allocated(cx%sym_irrep_nocc)) deallocate (cx%sym_irrep_nocc)
      if (allocated(cx%sym_req%irrep_nelec)) then
         call sym_run_parse_irrep_nelec(cx%sym_req%irrep_nelec, ssym%ao%group, nspin, cx%sym_irrep_nocc, err)
         if (err%has_error()) then
            cx%message = "trc_run_scf: "//err%get_message()
            status = TRC_ERR_BADARG
            deallocate (ssym)
            return
         end if
         do s = 1, nspin
            if (sum(cx%sym_irrep_nocc(:, s)) /= nocc(s)) then
               cx%message = "trc_run_scf: irrep_nelec does not add up to the electron count of spin channel "// &
                            to_string(s)//" ("//to_string(sum(cx%sym_irrep_nocc(:, s))*merge(2, 1, nspin == 1))// &
                            " electrons given, "//to_string(nocc(s)*merge(2, 1, nspin == 1))//" needed)"
               status = TRC_ERR_BADARG
               deallocate (ssym)
               return
            end if
         end do
         ssym%irrep_nocc = cx%sym_irrep_nocc
      end if
   end subroutine symmetry_setup

   subroutine minao_guess_build(b, n, nspin, lindep_thresh, eri_thresh, dg, err)
      !!
      !! TRC_GUESS_MINAO's density, both spins -- split out of trc_run_scf's own
      !! dispatch purely to keep that procedure's own line count down; every
      !! other guess kind's block stays inline there.
      !!
      type(trc_basis_t), intent(in) :: b
      integer, intent(in) :: n, nspin
      real(dp), intent(in) :: lindep_thresh, eri_thresh
      real(dp), allocatable, intent(out) :: dg(:, :, :)
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: dminao(:, :)
      call trc_minao_build(b, dminao, err, threshold=lindep_thresh, eri_thresh=eri_thresh)
      if (err%has_error()) return
      allocate (dg(n, n, nspin))
      if (nspin == 1) then
         dg(:, :, 1) = dminao
      else
         dg(:, :, 1) = 0.5_dp*dminao
         dg(:, :, 2) = 0.5_dp*dminao
      end if
   end subroutine minao_guess_build

   pure function trc_guess_is_user_chosen(kind) result(chosen)
      !! Whether a TRC_GUESS_* kind starts the SCF from a density the caller
      !! chose, for `trc_scf_options_t%mom_follow_guess`: a given one (which a
      !! restart or a Hessian displacement is) or a projected previous orbital
      !! set. The densities terco builds itself (SAD, SADQ, MINAO, and the
      !! core, GWH and SAP operators) are not: maximum overlap occupation must
      !! wait for the commutator gate before it follows them.
      integer, intent(in) :: kind
      logical :: chosen
      chosen = kind == TRC_GUESS_GIVEN .or. kind == TRC_GUESS_PROJECTED
   end function trc_guess_is_user_chosen

   function run_options(cx) result(opts)
      !! The options one trc_run_scf hands to trc_scf_run: the context's own,
      !! plus `mom_follow_guess` (`trc_guess_is_user_chosen`).
      type(context_box), intent(in) :: cx
      type(trc_scf_options_t) :: opts
      opts = cx%opts
      opts%mom_follow_guess = trc_guess_is_user_chosen(cx%guess_kind)
   end function run_options

   subroutine sad_guess_build(cx, nelec, nspin, sadq, talk, dg, err)
      !!
      !! TRC_GUESS_SAD/SADQ's density, both spins -- split out of trc_run_scf's
      !! own dispatch for the same reason as minao_guess_build.
      !!
      !! `cx%bb%b`/`cx%la`/`cx%ecp` travel together here (docs/CODE_STRUCTURE.md's
      !! "bundle the arguments that travel together"): all three are the
      !! calling context's own, so this takes `cx` itself rather than one
      !! dummy per field -- `la`/`ecp` joined `b` this way when phase 3
      !! added the ECP-aware free atom (this module's own header).
      type(context_box), intent(inout) :: cx
      integer, intent(in) :: nelec, nspin
      logical, intent(in) :: sadq   !! TRC_GUESS_SADQ rather than plain SAD
      logical, intent(in) :: talk
      real(dp), allocatable, intent(out) :: dg(:, :, :)
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: dsad(:, :)
      integer :: n
      n = merge(cx%bb%b%nao_sph, cx%bb%b%nao, cx%bb%b%spherical)   ! this SCF's own space, scf_space_nao's rule
      if (sadq) then
         call trc_sadq_build(cx%bb%b, nelec, dsad, err, verbose=talk, la=cx%la, ecp=cx%ecp)
      else
         call trc_sad_build(cx%bb%b, dsad, err, verbose=talk, la=cx%la, ecp=cx%ecp)
      end if
      if (err%has_error()) return
      allocate (dg(n, n, nspin))
      if (nspin == 1) then
         dg(:, :, 1) = dsad
      else
         dg(:, :, 1) = 0.5_dp*dsad
         dg(:, :, 2) = 0.5_dp*dsad
      end if
   end subroutine sad_guess_build

   subroutine sap_guess_build(b, eri_thresh, n, nc, talk, hsap, err)
      !!
      !! TRC_GUESS_SAP's one-electron guess operator (not a density -- it goes
      !! in through trc_run_scf's own `hguess`, not `dg`) -- split out of that
      !! dispatch for the same reason as minao_guess_build/sad_guess_build.
      !!
      !! `trc_sap_build` itself stays entirely Cartesian (`hsap_c`, `nc`): it is
      !! built from the analytic one-electron matrices and a quadrature over
      !! free-atom potentials, neither of which this feature touches. The one
      !! transform this guess needs is here, at the boundary, the same as SAD's
      !! own (trc_sad.F90) -- except SAD produces its density already in the
      !! matching space because its atomic sub-SCFs run on a `subset` basis
      !! that carries `spherical` itself, where SAP's grid/one-electron
      !! machinery has no such basis-level hook to carry it through.
      !!
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in) :: eri_thresh
      integer, intent(in) :: n, nc
      logical, intent(in) :: talk
      real(dp), allocatable, intent(out) :: hsap(:, :)
      type(error_t), intent(inout) :: err
      type(trc_pairlist_t) :: pl
      real(dp), allocatable :: s1(:, :), t1(:, :), v1(:, :), hsap_c(:, :)
      call pl%build(b, eri_thresh)
      call pl%to_device()
      allocate (s1(nc, nc), t1(nc, nc), v1(nc, nc), hsap_c(nc, nc))
      !$acc enter data create(s1, t1, v1)
      call trc_1e(b, pl, s1, t1, v1)
      !$acc update self(s1, t1, v1)
      !$acc exit data delete(s1, t1, v1)
      call trc_sap_build(b, pl, t1, v1, hsap_c, err, verbose=talk)
      call pl%release()
      deallocate (s1, t1, v1)
      if (.not. err%has_error()) then
         allocate (hsap(n, n))
         if (b%spherical) then
            ! trc_sap_build already copied `hsap_c` back to the host and
            ! dropped its own device copy, so it has to go back up for the
            ! transform -- which, like every other matrix this SCF
            ! touches, runs on the device.
            !$acc enter data copyin(hsap_c) create(hsap)
            call sph_cart_to_sph(b, hsap_c, hsap)
            !$acc update self(hsap)
            !$acc exit data delete(hsap_c, hsap)
         else
            hsap = hsap_c
         end if
      end if
      deallocate (hsap_c)
   end subroutine sap_guess_build

   function gradient_upfront_refusal(cx) result(refusal)
      !!
      !! The part of gradient_capability_check that the molecule, basis and ECP
      !! settle before any SCF runs, so trc_check_gradient_upfront (a geometry
      !! optimiser's pre-check) gives the same message trc_run_gradient would.
      !! Zero-length when nothing here objects.
      !!
      type(context_box), intent(in) :: cx
      character(len=:), allocatable :: refusal
      refusal = ""
      ! The ECP term has its own ceilings (the derivative raises each shell by
      ! one l), which the energy does not share.
      if (cx%ecp%has_ecp .and. cx%have_basis) then
         if (cx%bb%b%nshell > 0) then
            refusal = trc_ecp_gradient_refusal(cx%bb%b, cx%ecp)
            if (len(refusal) > 0) then
               refusal = "the analytic gradient of a molecule with an effective core potential: "//refusal
               return
            end if
         end if
      end if
      ! With no kernels for the basis's l, every later path would end in
      ! grad_bins' error stop, not a refusal.
      refusal = eri_grad_lmax_refusal(cx%bb%b)
   end function gradient_upfront_refusal

   function trc_check_gradient_upfront(handle) result(status)
      !! Whether trc_run_gradient will refuse this context for a reason its
      !! molecule, basis and ECP settle before any SCF runs (a g basis function
      !! with an ECP attached, l above this build's gradient kernels): TRC_OK
      !! when nothing known up front refuses it, otherwise TRC_ERR_UNSUPPORTED
      !! with the message (trc_message) trc_run_gradient would give. A geometry
      !! optimiser asks this before its first step (trc_dlfind_optimize): a
      !! refusal at the first gradient would otherwise reach DL-FIND, whose only
      !! answer to a failed evaluation is `error stop`. Fortran only, not part
      !! of the C ABI: trc_opt_run reaches it through trc_dlfind_optimize.
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=:), allocatable :: refusal
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. (cx%have_mol .and. cx%have_basis)) then
         cx%message = "trc_check_gradient_upfront: set the molecule and the basis first"
         return
      end if
      refusal = gradient_upfront_refusal(cx)
      status = TRC_OK
      if (len(refusal) > 0) then
         status = TRC_ERR_UNSUPPORTED
         cx%message = "trc_run_gradient: "//refusal
      end if
   end function trc_check_gradient_upfront

   subroutine gradient_capability_check(cx, have_func, func, refusal, refusal_status)
      !!
      !! What trc_run_gradient refuses, factored out so trc_run_hessian can
      !! make the SAME check up front -- before spending any SCF time on a
      !! displacement loop that would fail at the first gradient anyway. Also
      !! resolves cx%opts%functional into `func`/`have_func`, since
      !! trc_run_gradient's own grid-reuse logic (its header) needs them too
      !! and must not look the name up twice under two different outcomes.
      !! `refusal` comes back zero-length when nothing here objects.
      !!
      type(context_box), intent(in) :: cx
      logical, intent(out) :: have_func
      type(trc_xc_functional_t), intent(out) :: func
      character(len=:), allocatable, intent(out) :: refusal
      integer(c_int), intent(out) :: refusal_status
      !! TRC_ERR_UNSUPPORTED for everything below, EXCEPT the missing
      !! --df fit: that one is TRC_ERR_STATE (a setting the caller can
      !! still fix, by calling trc_run_scf again), matching
      !! trc_run_gradient's own status before this check was factored
      !! out -- test/check_grad_df_refusals.F90 checks that distinction.
      refusal = ""
      refusal_status = TRC_ERR_UNSUPPORTED
      have_func = len_trim(cx%opts%functional) > 0
      refusal = gradient_upfront_refusal(cx)
      if (len(refusal) > 0) return
      if (ccsd_energy_held(cx)) then
         ! The RI-CCSD gradient (trc_rccsd_grad.F90) has its own scope; nothing below applies to it.
         refusal = rccsd_gradient_settings_refusal(cx)
         ! A (T) that failed after a converged RI-CCSD leaves trc_energy at the RI-CCSD total. Differentiating that
         ! would hand a caller who asked for (T) the CCSD gradient, so there is none.
         if (len(refusal) == 0 .and. cx%cc_triples .and. .not. cx%ccsd%has_triples) then
            refusal = "the (T) of the last trc_run_rccsd failed, so there is no RI-CCSD(T) gradient; for the "// &
                      "RI-CCSD one, set trc_set_rccsd without (T) and run it again"
         end if
         return
      end if
      if (have_func) then
         ! `cx%opts%functional` only ever holds a name trc_set_method/
         ! scf_entry already validated (xc_functional_by_name succeeded,
         ! func%missing empty), so this lookup cannot fail -- it is
         ! re-done here only to read the fields below, not to re-validate.
         if (.not. xc_functional_by_name(cx%opts%functional, func)) then
            refusal = "functional '"//trim(cx%opts%functional)//"' failed to re-resolve -- this should be unreachable"
            return
         end if
      end if
      if (cx%rimp2_ok) then
         ! The RI-MP2 gradient (trc_rimp2_grad.F90): an RHF reference, or a
         ! restricted KS one -- a double hybrid, E_KS + c E_RI-MP2, or a
         ! plain functional's E_KS + E_RI-MP2 -- four-centre or --df, plus
         ! the fitted correlation, on any number of ranks (rank 0 computes it). Anything else that reached
         ! RI-MP2 has no correlation gradient yet. The reference's own scope
         ! (PCM, a spin-component-scaled double hybrid, a KS kernel trc_cpks
         ! lacks, an unrestricted reference) is rimp2_grad_reference_refusal's,
         ! shared with the CLI's up-front --opt/--hessian check so the two
         ! give the same message; what only a finished SCF knows follows.
         refusal = rimp2_grad_reference_refusal(have_func, func, cx%res%nspin, len_trim(cx%opts%pcm_model) > 0)
         if (len(refusal) > 0) return
         if (cx%scf_loaded) then
            refusal = RIMP2_LOADED_REFUSAL
            refusal_status = TRC_ERR_UNSUPPORTED
         else if (cx%opts%df .and. .not. cx%df_fit_ok) then
            refusal = "the RI-MP2 gradient over a --df reference needs the density fit the SCF ran with"
            refusal_status = TRC_ERR_STATE
         else if (cx%res%n_lindep > 0) then
            refusal = "the RI-MP2 gradient needs every basis function, and canonical orthogonalisation "// &
                      "dropped "//to_string(cx%res%n_lindep)//" (trc_set_lindep)"
         end if
         if (len(refusal) > 0) return
      end if
      if (have_func) then
         ! A meta-GGA's own gradient runs (trc_xc_grad's tau term). A double
         ! hybrid on a meta-GGA base (none is registered) stays refused
         ! whatever the RI-MP2 state: its relaxed gradient needs a meta-GGA
         ! CPKS kernel, which trc_cpks refuses.
         if (func%family == XC_FAMILY_MGGA .and. xc_is_double_hybrid(func)) then
            refusal = "meta-GGA double hybrid ('"//trim(cx%opts%functional)//"') gradient not implemented"
            return
         end if
      end if
      ! The RI-MP2 gradient over a --df reference was checked above, and has
      ! its own spherical-capable fitted derivative (scf_grad_df_bilinear).
      if (cx%opts%df .and. .not. cx%rimp2_ok) then
         ! The fitted gradient differentiates the SAME fit the SCF converged
         ! with (`cx%dfjk`'s B and metric Cholesky factor), so it needs that
         ! fit still in place, and inherits the DF-SCF's own scope:
         ! restricted, no range separation. trc_scf_settings
         ! and trc_scf_df already refuse the SCF outside it; checked again
         ! here so the message names the gradient -- and BEFORE the fit
         ! check, because a result taken from a file (trc_load_scf) reaches
         ! this point without ever having met the DF-SCF's own refusals.
         if (cx%res%nspin /= 1) then
            refusal = "--df gradient is restricted (closed-shell) only, as --df is"
            return
         end if
         if (have_func) then
            if (func%exx_lr /= 0.0_dp) then
               refusal = "--df with a range-separated functional is refused (the DF-SCF fits no erf exchange)"
               return
            end if
         end if
         if (.not. cx%df_fit_ok) then
            refusal = "--df gradient needs the density fit the SCF ran with"
            refusal_status = TRC_ERR_STATE
            return
         end if
      end if
   end subroutine gradient_capability_check

   subroutine move_basis_centre(b, atom_index, r)
      !!
      !! Move one atom's basis centre to `r` in a basis already built --
      !! EVERY shell whose sh_at (trc_api.F90's own exact-match shell->atom
      !! map, set by basis_build/basis_from_libcint regardless of which
      !! trc_set_basis_*/trc_set_aux_*/trc_set_jkfit_* path built it) equals
      !! `atom_idx`, plus the basis's own at_r(:,atom_idx) -- rather than
      !! rebuilding the basis from its JSON/libcint/array source. This is the
      !! cheap, source-independent route trc_run_hessian's displacement loop
      !! needs 6N times per Hessian: exponents and contraction coefficients
      !! never depend on an atom's position, only the centre each shell is
      !! built on does, so moving it is exact, not an approximation of a
      !! rebuild. A shell with sh_at == 0 (a ghost/probe function, sapcmp's
      !! far-field check -- trc_api.F90's own comment) is left alone: it is
      !! not ON any molecule atom, so no displacement of one moves it.
      !!
      !! `!$acc update device` when this basis is device-resident, which on a
      !! GPU build it always is (take_basis calls to_device): the kernels must
      !! not read a device copy that still holds the OLD centre under -acc's
      !! separate memory.
      !!
      type(trc_basis_t), intent(inout) :: b
      integer, intent(in) :: atom_index
      real(dp), intent(in) :: r(3)
      integer :: i
      if (atom_index < 1 .or. atom_index > b%natm) return
      b%at_r(:, atom_index) = r
      do i = 1, b%nshell
         if (b%sh_at(i) == atom_index) b%sh_r(:, i) = r
      end do
      if (b%on_device) then
         !$acc update device(b%sh_r, b%at_r)
      end if
   end subroutine move_basis_centre

   subroutine hessian_set_geometry(cx, at_r)
      !!
      !! Move every atom of this context to `at_r` (3, natm) -- the orbital
      !! basis, and the auxiliary/jkfit bases if present, all follow -- then
      !! invalidate exactly as trc_set_molecule does for a geometry change:
      !! the last SCF/gradient/polarizability/Hessian result, the DFT grid
      !! cache (a NEW geometry's grid, not the old one, is what the next
      !! trc_run_scf must build), and the --df fit (its metric and
      !! three-centre tensor are geometry-dependent, same as
      !! trc_set_molecule's own comment on `df_fit_ok`). Used only by
      !! trc_run_hessian's displacement loop today; `cx%natm`/`cx%have_mol`
      !! are unchanged (same molecule, same atom count and order), so unlike
      !! trc_set_molecule this never touches `cx%at_z` or the PCM radii
      !! override.
      !!
      type(context_box), intent(inout) :: cx
      real(dp), intent(in) :: at_r(:, :)
      integer :: a
      cx%at_r = at_r
      do a = 1, cx%natm
         call move_basis_centre(cx%bb%b, a, at_r(:, a))
         if (cx%have_aux) call move_basis_centre(cx%ab%b, a, at_r(:, a))
         if (cx%have_jkfit) call move_basis_centre(cx%jb%b, a, at_r(:, a))
      end do
      call invalidate_runs(cx)
      call drop_input_frame_handles(cx)
      if (cx%df_fit_ok) call cx%dfjk%release()
      cx%df_fit_ok = .false.
   end subroutine hessian_set_geometry

   function trc_set_geometry(handle, xyz) result(status) bind(c, name="trc_set_geometry")
      !! Move every atom to a NEW geometry, same molecule and atom order
      !! `trc_set_molecule` built (same count, same nuclear charges, same
      !! charge/multiplicity) -- the one call a geometry optimiser's step
      !! loop needs between gradients. Built on `hessian_set_geometry`
      !! (trc_run_hessian's own displacement primitive, PRIVATE until now):
      !! moves the orbital basis's centres in place, and the auxiliary/
      !! jkfit bases' if present, then invalidates exactly as that routine
      !! does -- the last SCF/gradient/polarizability/Hessian result, the
      !! DFT grid cache and the --df fit, all geometry-dependent.
      !!
      !! `trc_set_molecule` is NOT a substitute for this: it replaces
      !! `cx%at_z`/`cx%at_r` and invalidates the same things, but it never
      !! touches a basis already built (`cx%bb`/`cx%ab`/`cx%jb`) -- the
      !! shells stay at their OLD centres, which is correct for setting up
      !! a NEW molecule before any basis exists, and wrong for moving the
      !! atoms of one that already has one. A caller wanting the latter
      !! (an optimiser, or trc_run_hessian's own displacements) uses this.
      !!
      !! `xyz` is atom-major Bohr (x1 y1 z1 x2 ...), the same convention
      !! `trc_set_molecule` takes and `trc_gradient` returns, length
      !! 3*natm. A guess density/orbitals carried across the move (SAD
      !! stays SAD; TRC_GUESS_GIVEN's density and TRC_GUESS_PROJECTED's
      !! "this context's last converged orbitals" are both still valid at
      !! the new geometry -- that overlap-reprojection is exactly what
      !! TRC_GUESS_PROJECTED is for) is a caller choice, not this call's.
      type(c_ptr), value :: handle
      real(c_double), intent(in) :: xyz(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      real(dp), allocatable :: new_r(:, :)
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_mol) then
         call refuse(cx, "trc_set_geometry: set the molecule first")
         return
      end if
      if (.not. cx%have_basis) then
         call refuse(cx, "trc_set_geometry: set the basis first -- this moves an existing "// &
                     "basis's centres, it does not build one")
         return
      end if
      allocate (new_r(3, cx%natm))
      new_r = reshape(real(xyz(1:3*cx%natm), dp), [3, cx%natm])
      cx%sym_frame_ok = .false.
      cx%sym_moved = .false.
      call hessian_set_geometry(cx, new_r)
      deallocate (new_r)
      status = TRC_OK
   end function trc_set_geometry

   subroutine gradient_pcm_build(cx, pcm, perr)
      !! The continuum for the gradient, built fresh at the SAME settings
      !! `trc_run_scf` built its own with (`cx%opts%pcm_*`), at a geometry
      !! `cx%scf_ok` already guarantees is unchanged.
      type(context_box), intent(inout) :: cx
      type(trc_pcm_t), intent(inout) :: pcm
      type(error_t), intent(out) :: perr
      call pcm%init(pcm_model_from_name(cx%opts%pcm_model), cx%opts%pcm_eps, perr)
      if (perr%has_error()) return
      if (allocated(cx%opts%pcm_radii_override)) then
         call pcm%build(cx%la, cx%bb%b, cx%opts%pcm_lebedev, cx%opts%pcm_radii_scale, perr, &
                        radii_override=cx%opts%pcm_radii_override)
      else
         call pcm%build(cx%la, cx%bb%b, cx%opts%pcm_lebedev, cx%opts%pcm_radii_scale, perr)
      end if
   end subroutine gradient_pcm_build

   function trc_run_gradient(handle) result(status) bind(c, name="trc_run_gradient")
      !! The full analytic RHF/UHF nuclear gradient at the converged SCF
      !! this context already holds (trc_scf_grad%trc_scf_gradient: the
      !! one-electron terms, eri%gradient's two-electron part, and nuclear
      !! repulsion -- see that module's own header for the assembly order
      !! and the factor of 1/2). When the orbital basis is spherical,
      !! `trc_scf_gradient` itself folds D and W to the Cartesian space the
      !! derivative kernels need (T D T^T) before touching an integral;
      !! nothing here has to know which case it is in.
      !!
      !! Reuses `cx%la` (initialised once per context by `trc_run_scf`,
      !! released only at `trc_destroy`) rather than a `trc_linalg_t` of
      !! its own: a second handle here would need its own release before
      !! going out of scope (trc_linalg_t has no finalizer), for no reason
      !! -- the gradient's GEMMs are the same size `cx%la` was already
      !! sized for.
      !!
      !! NOT refused any more: a functional with VV10 nonlocal correlation
      !! (wB97X-V). `trc_scf_gradient` adds trc_vv10_grad%vv10_grad_add's
      !! term on top of the semilocal one, on VV10's own grid
      !! (`cx%opts%nlc_grid_level`, the SAME level the SCF itself converged
      !! it on). Meta-GGAs run too (trc_xc_grad's tau term), wB97M-V
      !! included: a meta-GGA with VV10 and its own range-separated
      !! exchange, each piece the same one its GGA counterpart uses.
      !!
      !! REFUSED, clearly, rather than attempted:
      !!   - a double hybrid on a meta-GGA base (none is registered): its
      !!     relaxed gradient would need a meta-GGA CPKS kernel.
      !!   - RI-MP2 over anything but a restricted RHF or LDA/GGA KS
      !!     reference on one rank: an unrestricted one (UHF, UKS), a
      !!     meta-GGA, range-separated or VV10 functional, a
      !!     spin-component-scaled double hybrid (none is registered), a
      !!     multi-rank context, or dropped functions
      !!     (gradient_capability_check's own messages).
      !!
      !! RI-CCSD (ABI 1.39) AND RI-CCSD(T) (ABI 1.41). After a converged
      !! trc_run_rccsd this is d(E_RHF + E_RI-CCSD)/dR, or with (T)
      !! d(E_RHF + E_RI-CCSD(T))/dR, frozen core included, as the run's
      !! trc_set_rccsd had it (trc_rccsd_grad%trc_rccsd_gradient: with (T) a
      !! reverse pass over the triples, then Lambda, densities, Z-vector,
      !! derivative integrals). The (T) of the gradient is always the
      !! occupied-driven reverse pass with its own sizes: trc_set_rccsd_algorithm's
      !! `triples_routine` and budget choose how the energy's (T) is computed only.
      !! The integrals are rebuilt and the solver restarted from the amplitudes
      !! the run left on the host (one iteration on water/cc-pVDZ), so no device
      !! memory is held between the two calls. trc_set_rccsd_convergence's
      !! thresholds, iteration limit and DIIS size also drive the Lambda
      !! equations: the gradient is as converged as they are (water/cc-pVDZ with
      !! the SCF and amplitudes at their defaults: 1e-8 Eh/Bohr from pyscf, 1.2e-8
      !! with (T)).
      !! trc_set_rccsd's aux_block does not bound the gradient's own three-index
      !! blocks, which are sized from the free device memory. Refused,
      !! TRC_ERR_UNSUPPORTED (what the settings decide, trc_check_rccsd_gradient
      !! says before the SCF): an open shell (the open-shell RI-CCSD(T) has no
      !! gradient) or Kohn-Sham reference, an effective core potential, PCM, a
      !! --df reference, an SCF taken from a file (trc_load_scf), a basis above
      !! the derivative kernels' ceilings, ghost atoms, a frozen orbital
      !! degenerate with a correlated one, more than one rank, device memory
      !! that does not fit, and a run whose (T) failed after the RI-CCSD
      !! converged.
      !! TRC_ERR_NOCONV when the Lambda or Z-vector equations do not converge.
      !! After a RI-CCSD that did not converge the gradient is the SCF's, as
      !! trc_energy is. trc_run_hessian still refuses after RI-CCSD.
      !!
      !! RI-MP2 AND DOUBLE HYBRIDS. After a successful trc_run_rimp2 the
      !! energy this context reports (trc_energy) is E_ref + c E_RI-MP2 --
      !! E_ref the RHF or KS energy, c a double hybrid's PT2 fraction or one
      !! -- and this differentiates THAT: trc_rimp2_grad%trc_rimp2_gradient,
      !! with the same frozen core, pair-list threshold and (for a KS
      !! reference) functional and grid settings the energy used. A
      !! four-centre reference keeps its Z-vector against the exact orbital
      !! Hessian (CPHF, or CPKS with the XC kernel); a --df one
      !! (trc_set_df) differentiates the fitted SCF it converged, its
      !! Z-vector, potentials and two-electron derivative all over
      !! `cx%dfjk` (the XC kernel and potential derivative on the SCF's
      !! grid). A later trc_run_scf clears the RI-MP2 result, and the
      !! gradient is the SCF's again. (ABI 1.15: a double hybrid's
      !! gradient was refused before.)
      !!   - --df outside the DF-SCF's own scope (unrestricted,
      !!     range-separated -- the SCF refuses those first), or with the fit
      !!     gone. A --df gradient otherwise runs the FITTED J/K gradient
      !!     (trc_scf_grad_df.F90) over `cx%dfjk`, the fit the SCF used.
      !!     (ABI 1.34: a spherical orbital basis was refused before.)
      !!
      !! NOT refused any more: PCM (C-PCM/IEF-PCM). `trc_scf_run` releases
      !! its own continuum at the end of a run, the same as its pair list
      !! and ERI engine (trc_scf_grad.F90's own header), so this rebuilds
      !! one fresh, below, at `cx%opts%pcm_model`/`pcm_eps`/`pcm_lebedev`/
      !! `pcm_radii_scale`/`pcm_radii_override` -- the SAME settings
      !! `trc_run_scf` built its own continuum with, at a geometry
      !! `cx%scf_ok` already guarantees is unchanged. `trc_scf_gradient`
      !! solves it at this run's own density (one more triangular solve
      !! through the already-factored K) and adds grad_qv + grad_nuc +
      !! grad_solver (`trc_pcm_grad%pcm_grad_add`'s own header).
      !!
      !! A multi-rank context (`cx%fcomm /= -1`) is NOT refused: the
      !! gradient is not rank-split yet, so rank 0 computes it alone and
      !! broadcasts it, with a warning (see the comment at the call). Only
      !! rank 0's device rebuilds the full pair list, Schwarz screen and ERI
      !! structures for it, which is the memory a split SCF avoided; a real
      !! split is the follow-up. `eri%gradient` itself already supports one
      !! (`this%rank`/`this%nranks`, `sum_ranks`'s allreduce) once
      !! `trc_scf_gradient` passes its `eri%build` a `comm`.
      !!
      !! A plain LDA/GGA functional, a GLOBAL hybrid of one (b3lyp and
      !! friends), or a RANGE-SEPARATED hybrid (wb97x and friends: nonzero
      !! `func%omega`/`exx_lr`, `nlc_b`/`nlc_c` still zero) is NOT refused:
      !! `func` is looked up again here (same `xc_functional_by_name`
      !! trc_set_method already validated the name with) and handed to
      !! `trc_scf_gradient`, along with the SAME grid settings
      !! (`cx%opts%grid_level`, `grid_max_pts`, `rho_tol`) the SCF itself
      !! converged with -- the gradient's quadrature has to be the SCF's,
      !! or the two are not derivatives of the same energy.
      !! `trc_scf_gradient` itself builds the erf(omega r)/r long-range
      !! exchange term (a second eri%gradient pass, its own header) and
      !! trc_xc_grad%xc_grad_add computes the functional's semilocal
      !! GGA part exactly as for any other GGA -- see that module's own
      !! header on why `omega`/`exx_lr` do not affect it.
      !!
      !! GRID REUSE. `cx%kgrid`, the SCF's own grid(s) kept alive since
      !! `trc_run_scf` (`context_box%kgrid`'s own header), is handed
      !! straight to `trc_scf_gradient` when it is built AND matches
      !! every setting the gradient's quadrature has to match the SCF's
      !! on (`reuse_grid`/`reuse_nlc`, below) -- the same list this
      !! routine's own header already promises (grid level, max points
      !! per batch, rho_tol, nlc grid level); geometry and basis are
      !! covered for free, because ANY change to either would have
      !! cleared `cx%scf_ok` (`invalidate_runs`) before this point could
      !! ever be reached. Otherwise `trc_scf_gradient` rebuilds exactly as
      !! it always has -- this is a pure performance path, never a
      !! correctness one: `grid`/`xg` are read-only there, so a mismatch
      !! caught here is the only thing standing between "reuse" and
      !! "quietly wrong".
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_xc_functional_t) :: func
      type(trc_xc_functional_t), allocatable :: gfunc
         !! `func` when there is one (an unallocated actual argument is an
         !! absent `func`: the Hartree-Fock gradient).
      type(trc_scf_grad_reuse_t) :: greuse
         !! Which of `cx%kgrid`'s grids match the SCF's settings (see GRID REUSE).
      logical :: reuse_grid, reuse_nlc
      logical :: have_func, have_pcm
      character(len=:), allocatable :: refusal
      type(comm_t) :: comm
      logical :: collective, root
      real(dp), allocatable :: gbuf(:)
      type(trc_pcm_t) :: pcm_local
      type(error_t) :: perr
      type(trc_scf_grad_sym_t), allocatable :: gsym
         !! Allocated for a symmetric run: the four-centre term is then built
         !! as a skeleton over the group's pair orbits and projected (unless
         !! `gsym%skeleton` declines the skeleton), and so is the finished
         !! gradient unless `gsym%project` is false. It is in the standard
         !! frame the SCF ran in.
         !! The skeleton four-centre GRADIENT follows the same verdict as the
         !! skeleton Fock build, `cx%res%sym_skeleton` -- the size rule's, or
         !! whatever TRC_SYM_SKELETON / --sym-skeleton / [scf] symmetry_skeleton /
         !! trc_set_symmetry_skeleton forced (trc_scf_driver consults
         !! sym_run_skeleton_size_rule and reports the result). One decision for both
         !! builds, because the two share the property that made the rule
         !! necessary: a skeleton is not always the smaller plan. On a PLANAR Cs
         !! molecule every pair orbit is a singleton, so the restriction to
         !! representatives drops nothing while a diagonal bin pair still becomes
         !! the full rectangle at weight 1/2, and the gradient plan GROWS --
         !! HOCl/6-31G* 9355 work items against 9142.
         !! Letting the gradient decide for itself would have run the
         !! bigger plan on exactly the molecules the rule exists to protect.
         !! The projection is NOT gated on it: it costs one pass over 3N numbers
         !! and is what zeroes the components the group forbids.
      integer :: nocc_s(2)
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%grad_ok = .false.
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) then
         cx%message = "trc_run_gradient: run the SCF first"
         return
      end if
      if (cx%sym_active) then
         ! The gradient rebuilds D from the first nocc orbitals, so fixed
         ! irrep occupations that are not the aufbau ones would be wrong.
         if (allocated(cx%sym_irrep_nocc)) then
            nocc_s = [cx%nalpha, cx%nbeta]
            if (.not. sym_run_aufbau_matches(cx%res%mo_irrep, nocc_s(1:cx%res%nspin), cx%sym_irrep_nocc)) then
               cx%message = "trc_run_gradient: the fixed irrep occupations are not the aufbau occupation, and "// &
                            "the gradient rebuilds the density by aufbau; run without irrep_nelec, or with the "// &
                            "aufbau counts"
               status = TRC_ERR_UNSUPPORTED
               return
            end if
         end if
      end if
      if (cx%tddft_ok) then
         ! The energy this context holds is E_SCF + omega of the target root.
         call tddft_gradient_run(cx, status)
         return
      end if
      call gradient_capability_check(cx, have_func, func, refusal, status)
      if (len(refusal) > 0) then
         cx%message = "trc_run_gradient: "//refusal
         return
      end if
      ! The FINISHED gradient is projected onto the symmetric subspace, which
      ! is exact for a symmetric grid (HF, or an explicit request). The default
      ! request's DFT grid is the input axes' grid, which breaks the symmetry at
      ! the grid's own (first-order) error; projecting would move the gradient
      ! by that much away from the symmetry-off one, so it is left as computed.
      !
      ! The GROUP is handed over in that case too: the four-centre term
      ! is then a SKELETON build, which is not a gradient until it is
      ! projected, and trc_scf_gradient projects that term alone, inside
      ! two_electron_4c, leaving the DFT grid story exactly as it was. The
      ! four-centre term is equivariant to round-off, so this moves no number
      ! a default DFT run reports today.
      if (cx%sym_active) then
         allocate (gsym)
         gsym%geometry = cx%sym_geom
         gsym%project = .not. (have_func .and. sym_lenient(cx))
         gsym%skeleton = cx%res%sym_skeleton
      end if
      if (ccsd_energy_held(cx)) then
         ! The energy this context holds is E_RHF + E_RI-CCSD (gradient_capability_check has refused the references
         ! the gradient does not take).
         call rccsd_gradient_run(cx, status)
         return
      end if
      if (cx%rimp2_ok) then
         ! The energy this context holds is E_RHF + E_RI-MP2: differentiate
         ! that (gradient_capability_check has refused every case it cannot).
         call rimp2_gradient_run_ranks(cx, status)
         return
      end if
      have_pcm = len_trim(cx%opts%pcm_model) > 0
      ! GRID REUSE -- see this function's own header.
      reuse_grid = have_func .and. cx%kgrid%grid_built .and. &
                   cx%kgrid_level == cx%opts%grid_level .and. cx%kgrid_max_pts == cx%opts%grid_max_pts .and. &
                   cx%kgrid_rho_tol == cx%opts%rho_tol .and. all(cx%kgrid_rotation == cx%opts%grid_rotation)
      reuse_nlc = reuse_grid .and. cx%kgrid%nlc_built .and. (func%nlc_b /= 0.0_dp .or. func%nlc_c /= 0.0_dp) .and. &
                  cx%kgrid_nlc_level == cx%opts%nlc_grid_level
      greuse%semilocal = reuse_grid
      greuse%nlc = reuse_nlc
      if (have_func) gfunc = func
      ! More than one rank: the SCF ran split, but the gradient is not split
      ! yet, so rank 0 computes it alone on its own device and broadcasts
      ! it, and every rank's trc_gradient returns the same numbers. That is
      ! safe because every rank holds the whole converged SCF: the
      ! orbitals, the full XC grids (only the XC evaluation is split, by
      ! batch) and, for --df, the full fitted tensor (cx%dfjk%setup takes
      ! no communicator). It costs one GPU's time and memory for the
      ! gradient, hence the warning.
      call trc_build_comm(cx%fcomm, comm, collective, status)
      if (status /= TRC_OK) return
      root = .true.
      if (collective) then
         root = comm%rank() == 0
         if (root .and. comm%size() > 1) then
            call global_logger%warning("trc_run_gradient: the gradient is single GPU for now; rank 0 "// &
                                       "computes it and broadcasts it to the other ranks")
         end if
      end if
      if (allocated(cx%grad)) deallocate (cx%grad)
      allocate (cx%grad(3, cx%natm))
      if (root) then
         if (have_pcm) then
            ! Rebuilt fresh, at the SAME settings `trc_run_scf` built its
            ! own continuum with -- see this function's own header, "NOT
            ! refused any more: PCM". `trc_scf_gradient` solves `pcm_local` at
            ! its own `dtot` (one more triangular solve) and adds the term on
            ! top; this never touches `pcm_local%on_device` across ranks,
            ! since only `root` ever builds or uses it.
            call gradient_pcm_build(cx, pcm_local, perr)
            if (perr%has_error()) then
               cx%message = "trc_run_gradient: PCM: "//perr%get_message()
               if (collective) call comm%finalize()
               status = TRC_ERR_STATE
               return
            end if
         end if
         if (cx%opts%df) then
            ! The pair list at the threshold the fit's own was built with
            ! (trc_run_scf's `pl%build(cx%bb%b, cx%opts%eri_thresh)`), so the
            ! derivative runs over exactly the (mu nu|P) the energy used.
            call trc_scf_gradient(cx%bb%b, cx%la, cx%res%nspin, cx%nalpha, cx%nbeta, &
                                  cx%bb%cmo, cx%bb%eps, cx%opts%eri_thresh, cx%grad, &
                                  func=gfunc, grid_level=cx%opts%grid_level, &
                                  grid_max_pts=cx%opts%grid_max_pts, rho_tol=cx%opts%rho_tol, &
                                  grid_response=cx%grad_grid_response, &
                                  nlc_grid_level=cx%opts%nlc_grid_level, grid_rotation=reshape(cx%opts%grid_rotation, [3, 3]), &
                                  dfjk=cx%dfjk, aux=cx%jb%b, verbose=cx%opts%verbose, &
                                  grid_cache=cx%kgrid, grid_reuse=greuse, pair_eri_cache=cx%peri, sym=gsym, ecp=cx%ecp)
         else
            call trc_scf_gradient(cx%bb%b, cx%la, cx%res%nspin, cx%nalpha, cx%nbeta, &
                                  cx%bb%cmo, cx%bb%eps, scf_settings_eri_thresh_env(cx%opts%eri_thresh), cx%grad, &
                                  func=gfunc, grid_level=cx%opts%grid_level, &
                                  grid_max_pts=cx%opts%grid_max_pts, rho_tol=cx%opts%rho_tol, &
                                  grid_response=cx%grad_grid_response, &
                                  nlc_grid_level=cx%opts%nlc_grid_level, grid_rotation=reshape(cx%opts%grid_rotation, [3, 3]), &
                                  verbose=cx%opts%verbose, &
                                  grid_cache=cx%kgrid, grid_reuse=greuse, pair_eri_cache=cx%peri, sym=gsym, ecp=cx%ecp)
         end if
         ! --- PCM, added on top of the vacuum gradient above: its own
         ! density/pair list (pcm_grad_scf_add's own header explains why
         ! it is not threaded through trc_scf_gradient's own argument
         ! list), then grad_qv + grad_nuc + grad_solver. ---
         if (have_pcm) then
            call pcm_grad_scf_add(cx%bb%b, cx%la, [cx%nalpha, cx%nbeta], cx%bb%cmo, cx%bb%eps, &
                                  scf_settings_eri_thresh_env(cx%opts%eri_thresh), pcm_local, cx%grad)
            call pcm_local%release()
         end if
      end if
      if (collective) then
         allocate (gbuf(3*cx%natm))
         if (root) gbuf = reshape(cx%grad, [3*cx%natm])
         call bcast(comm, gbuf, 3*cx%natm, 0)
         cx%grad = reshape(gbuf, [3, cx%natm])
         deallocate (gbuf)
         call comm%finalize()
      end if
      cx%grad_ok = .true.
      status = TRC_OK
   end function trc_run_gradient

   function trc_gradient(handle, grad) result(status) bind(c, name="trc_gradient")
      !! (3, natm), Eh/Bohr, column-major (x, y, z fastest, then atom, the
      !! same atom order `trc_set_molecule` was given) -- after a
      !! successful `trc_run_gradient`. NOT AO-indexed data (see
      !! trc_capi.F90's own "AO NORMALISATION" header): a nuclear gradient
      !! is a derivative of the SCF energy, which does not depend on which
      !! AO normalisation convention computed it, so `trc_set_ao_norm`
      !! plays no role here.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: grad(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%grad_ok) return
      grad(1:3*cx%natm) = real(reshape(gradient_for_report(cx), [3*cx%natm]), c_double)
      status = TRC_OK
   end function trc_gradient

   function rccsd_gradient_settings_refusal(cx) result(why)
      !! What the RI-CCSD gradient does not take, from the context's settings alone, or "". The library cannot read
      !! any of this off the orbitals, so rccsd_gradient_run also declares it in the gradient's options.
      type(context_box), intent(in) :: cx
      character(len=:), allocatable :: why

      why = ""
      if (cx%ccsd_ok .and. cx%ccsd_open) then
         ! uccsd_store keeps no amplitudes and ccsd_energy_held does not tell the two solvers apart, so a stored
         ! open-shell result must not reach rccsd_gradient_run
         why = "the open-shell RI-CCSD has no analytic gradient (only the closed-shell RI-CCSD and RI-CCSD(T) have)"
      else
         ! the library's own wording, so this check and the gradient cannot drift apart
         why = rccsd_grad_reference_refusal(cx%ecp%has_ecp, len_trim(cx%opts%pcm_model) > 0, &
                                            len_trim(cx%opts%functional) > 0, cx%opts%df)
      end if
      if (len(why) == 0 .and. cx%scf_loaded) then
         why = "the RI-CCSD gradient does not take an SCF loaded from a file (a save file does not record whether "// &
               "J and K were fitted): run the SCF"
      end if
   end function rccsd_gradient_settings_refusal

   function trc_check_rccsd_gradient(handle) result(status) bind(c, name="trc_check_rccsd_gradient")
      !! Whether an RI-CCSD or RI-CCSD(T) gradient (trc_run_scf, trc_run_rccsd,
      !! trc_run_gradient) will be refused for this context's CURRENT
      !! settings, answered before any SCF runs: TRC_OK when nothing known up
      !! front refuses it, otherwise the status and message (trc_message) --
      !! TRC_ERR_STATE without a molecule, a basis or an auxiliary basis;
      !! TRC_ERR_UNSUPPORTED for an open shell or
      !! trc_set_unrestricted (with or without (T)), a functional, an effective core potential,
      !! PCM, density fitting (trc_set_df), an SCF loaded from a file,
      !! symmetry with a named group, l above the derivative kernels'
      !! ceilings, more than one rank. Collective over trc_set_comm's
      !! communicator. What only a finished run knows (convergence, dropped
      !! functions, the occupation, degeneracies, memory) is not checked.
      !! (ABI 1.39; (T) accepted since 1.41.)
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=:), allocatable :: why
      integer :: nelec, nranks

      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (symmetry_wanted(cx) .and. .not. sym_lenient(cx)) then
         cx%message = "trc_check_rccsd_gradient: symmetry is not supported with RI-CCSD yet; use symmetry = off"
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      status = TRC_ERR_STATE
      if (.not. (cx%have_mol .and. cx%have_basis)) then
         cx%message = "trc_check_rccsd_gradient: set the molecule and the basis first"
         return
      end if
      if (.not. cx%have_aux) then
         cx%message = "trc_check_rccsd_gradient: no auxiliary basis was set (trc_set_aux_json)"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      why = rccsd_gradient_settings_refusal(cx)
      nelec = nint(sum(cx%at_z)) - cx%charge
      if (len(why) == 0 .and. (cx%multiplicity /= 1 .or. mod(nelec, 2) /= 0 .or. cx%opts%unrestricted)) then
         why = "an open shell or unrestricted reference is not supported by the RI-CCSD gradient"
      end if
      if (len(why) == 0) why = gradient_upfront_refusal(cx)
      if (len(why) == 0) then
         if (maxval(cx%bb%b%sh_l) > min(DF_LMAX, DFG_LMAX) .or. maxval(cx%ab%b%sh_l) > min(DF_LMAX_AUX, DFG_LMAX_AUX)) then
            why = "a basis is above the density-fitting (derivative) kernels' ceiling (TERCO_DF_LMAX, TERCO_DF_LMAX_AUX)"
         end if
      end if
      if (len(why) > 0) then
         cx%message = "trc_check_rccsd_gradient: "//why
         return
      end if
      call context_nranks(cx, nranks, status)
      if (status /= TRC_OK) return
      if (nranks > 1) then
         cx%message = "trc_check_rccsd_gradient: the RI-CCSD gradient runs on one rank only"
         status = TRC_ERR_UNSUPPORTED
      end if
   end function trc_check_rccsd_gradient

   subroutine context_nranks(cx, nranks, status)
      !! The ranks of trc_set_comm's communicator, 1 without one. Collective.
      type(context_box), intent(in) :: cx
      integer, intent(out) :: nranks
      integer(c_int), intent(out) :: status
      type(comm_t) :: comm
      logical :: collective

      nranks = 1
      call trc_build_comm(cx%fcomm, comm, collective, status)
      if (status /= TRC_OK) return
      if (collective) then
         nranks = comm%size()
         call comm%finalize()
      end if
   end subroutine context_nranks

   subroutine rccsd_gradient_run(cx, status)
      !! trc_run_gradient's RI-CCSD branch, on a context gradient_capability_check accepted: the amplitudes again
      !! from the kept host copies (the solver's state was released after trc_run_rccsd), then trc_rccsd_gradient.
      !! Reads the SCF's orbitals and energies only, not its density fit: a fitted reference is refused.
      type(context_box), intent(inout) :: cx
      integer(c_int), intent(out) :: status
      type(trc_pairlist_t) :: pl
      type(trc_rccsd_options_t) :: opts
      type(trc_rccsd_triples_options_t) :: triples_opts
      type(trc_rccsd_state_t) :: state
      integer :: nranks

      if (allocated(cx%grad)) deallocate (cx%grad)
      call context_nranks(cx, nranks, status)
      if (status /= TRC_OK) return
      if (nranks > 1) then
         ! Every rank of the communicator is here with the same count, so all refuse together.
         cx%message = "trc_run_gradient: the RI-CCSD gradient runs on one rank only"
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      if (.not. allocated(cx%cc_t2)) then
         cx%message = "trc_run_gradient: the RI-CCSD amplitudes are not held (the run was over several ranks, or "// &
                      "settings changed): run trc_run_rccsd again"
         status = TRC_ERR_STATE
         return
      end if
      call rccsd_options(cx, opts, triples_opts)
      call trc_release_local_mem_reservation()
      call state%amps%init(cx%ccsd%no, cx%ccsd%nv)
      if (state%amps%status%has_error()) then
         cx%message = "trc_run_gradient: "//state%amps%status%get_message()
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      state%amps%t1 = cx%cc_t1
      state%amps%t2 = cx%cc_t2
      state%use_start = .true.
      if (cx%opts%verbose) then
         call global_logger%info("  rccsd gradient: rebuilding the integrals and restarting from the converged amplitudes")
      end if
      call pl%build(cx%bb%b, cx%opts%eri_thresh)
      call pl%to_device()
      call trc_rccsd_solve(cx%bb%b, cx%ab%b, pl, cx%res%cmo(:, :, 1), cx%res%eps(:, 1), opts, cx%la, state)
      if (state%result%refused) then
         cx%message = "trc_run_gradient: "//trim(state%result%message)
         status = TRC_ERR_UNSUPPORTED
      else if (.not. state%result%converged) then
         cx%message = "trc_run_gradient: the RI-CCSD did not converge again from its own amplitudes: "// &
                      trim(state%result%message)
         status = TRC_ERR_NOCONV
      else
         call rccsd_gradient_differentiate(cx, pl, state, status)
      end if
      call state%release()
      call pl%release()
   end subroutine rccsd_gradient_run

   subroutine rccsd_gradient_differentiate(cx, pl, state, status)
      !! trc_rccsd_gradient on the converged `state`, into `cx%grad`. The reference's kind is declared from the
      !! context, which the library cannot read off the orbitals, and (T) from the held result, so that the gradient
      !! is of the energy trc_energy reports. `canonical_rotations` stays off: the CCSD energy is invariant to the
      !! active-active rotations it would solve, and the (T) response brings the full oo and vv densities itself
      !! (trc_rccsd_grad, THE (T) TERMS).
      type(context_box), intent(inout) :: cx
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_rccsd_state_t), intent(in) :: state
      integer(c_int), intent(out) :: status
      type(trc_rccsd_grad_t) :: job

      job%opts%nbeta = cx%nbeta
      job%opts%has_ecp = cx%ecp%has_ecp
      job%opts%has_pcm = len_trim(cx%opts%pcm_model) > 0
      job%opts%kohn_sham = len_trim(cx%opts%functional) > 0
      job%opts%fitted_reference = cx%opts%df
      job%opts%canonical_rotations = .false.
      job%opts%triples = cx%ccsd%has_triples
      if (cx%cc_conv_amplitude > 0.0_dp) then
         job%opts%lambda%conv_amplitude = cx%cc_conv_amplitude
         job%opts%lambda%conv_norm = 10.0_dp*cx%cc_conv_amplitude
      end if
      if (cx%cc_max_iterations > 0) job%opts%lambda%max_iterations = cx%cc_max_iterations
      if (cx%cc_diis_size > 0) job%opts%lambda%diis_size = cx%cc_diis_size
      job%opts%lambda%ladder%form = cx%cc_ladder
      job%opts%eri_threshold = scf_settings_eri_thresh_env(cx%opts%eri_thresh)
      job%opts%decontract = cx%opts%decontract
      job%opts%verbose = cx%opts%verbose
      call trc_rccsd_gradient(cx%bb%b, cx%ab%b, pl, cx%res%cmo(:, :, 1), cx%res%eps(:, 1), state, job, cx%la)
      if (.not. job%res%ok) then
         status = merge(TRC_ERR_NOCONV, TRC_ERR_UNSUPPORTED, job%res%unconverged)
         cx%message = "trc_run_gradient: "//trim(job%res%message)
         return
      end if
      call move_alloc(job%grad, cx%grad)
      cx%grad_ok = .true.
      status = TRC_OK
   end subroutine rccsd_gradient_differentiate

   function trc_check_rimp2_gradient(handle) result(status) bind(c, name="trc_check_rimp2_gradient")
      !! Whether an RI-MP2/double-hybrid gradient (trc_run_scf, trc_run_rimp2,
      !! trc_run_gradient) will be refused for this context's CURRENT
      !! settings, answered from the settings alone, before any SCF runs:
      !! TRC_OK when nothing known up front refuses it, otherwise the status
      !! and message (trc_message) trc_run_rimp2 or trc_run_gradient would
      !! give -- no auxiliary basis, l above this build's kernels, a
      !! reference outside the gradient's scope (unrestricted, PCM, a
      !! spin-component-scaled double hybrid, a functional with no CPKS
      !! kernel), more than one rank. A geometry optimiser asks this before
      !! its first step (trc_opt_run with trc_opt_set_rimp2): a refusal
      !! there would otherwise reach DL-FIND, whose only answer to a failed
      !! evaluation is `error stop`. What only a finished SCF knows
      !! (functions dropped by canonical orthogonalisation, trc_set_lindep)
      !! is not, and cannot be, checked here.
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_xc_functional_t) :: func
      logical :: have_func
      character(len=:), allocatable :: refusal
      integer :: nelec, nalpha, nbeta, nspin
      integer :: nocc(2)
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (symmetry_wanted(cx)) then
         if (sym_lenient(cx)) then
            call sym_to_c1(handle, cx, "the CPHF/CPKS-based RI-MP2 gradient", .true.)
         else
            cx%message = "trc_check_rimp2_gradient: symmetry is not supported with CPHF/CPKS-based RI-MP2 gradients yet; "// &
                         "use symmetry = off"
            status = TRC_ERR_UNSUPPORTED
            return
         end if
      end if
      status = TRC_ERR_STATE
      if (.not. (cx%have_mol .and. cx%have_basis)) then
         cx%message = "trc_check_rimp2_gradient: set the molecule and the basis first"
         return
      end if
      if (.not. cx%have_aux) then
         cx%message = "trc_run_rimp2: no auxiliary basis was set"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      if (maxval(cx%bb%b%sh_l) > DF_LMAX) then
         cx%message = "trc_run_rimp2: the orbital basis has l = "// &
                      trim(itoa(int(maxval(cx%bb%b%sh_l))))//", above this build's density-fitting "// &
                      "ceiling "//trim(itoa(DF_LMAX))//" (TERCO_DF_LMAX)"
         return
      end if
      if (maxval(cx%ab%b%sh_l) > DF_LMAX_AUX) then
         cx%message = "trc_run_rimp2: the auxiliary basis has l = "// &
                      trim(itoa(int(maxval(cx%ab%b%sh_l))))//", above this build's density-fitting "// &
                      "auxiliary ceiling "//trim(itoa(DF_LMAX_AUX))//" (TERCO_DF_LMAX + 1)"
         return
      end if
      refusal = eri_grad_lmax_refusal(cx%bb%b)
      if (len(refusal) > 0) then
         cx%message = "trc_run_gradient: "//refusal
         return
      end if
      have_func = len_trim(cx%opts%functional) > 0
      if (have_func) have_func = xc_functional_by_name(cx%opts%functional, func)
      ! trc_run_scf's own spin rule, on the same charge, multiplicity and
      ! trc_set_unrestricted; a count that does not fit is trc_run_scf's to
      ! refuse, so it is left to it.
      nelec = nint(sum(cx%at_z)) - cx%charge
      nalpha = (nelec + cx%multiplicity - 1)/2
      nbeta = nelec - nalpha
      call scf_settings_spin_rule(nalpha, nbeta, cx%opts%unrestricted, cx%opts%frac_occ, cx%opts%nelec_frac, nspin, nocc)
      refusal = rimp2_grad_reference_refusal(have_func, func, nspin, len_trim(cx%opts%pcm_model) > 0)
      if (len(refusal) == 0 .and. have_func) then
         if (func%family == XC_FAMILY_MGGA .and. xc_is_double_hybrid(func)) then
            refusal = "meta-GGA double hybrid ('"//trim(cx%opts%functional)//"') gradient not implemented"
         end if
      end if
      if (len(refusal) == 0 .and. cx%scf_loaded) refusal = RIMP2_LOADED_REFUSAL
      if (len(refusal) > 0) then
         cx%message = "trc_run_gradient: "//refusal
         return
      end if
      status = TRC_OK
   end function trc_check_rimp2_gradient

   function trc_set_hessian_step(handle, step) result(status) bind(c, name="trc_set_hessian_step")
      !! The Cartesian displacement trc_run_hessian's central differences
      !! use, in Bohr; must be positive. Default 0.005: its truncation
      !! error, about 1e-5 Eh/Bohr^2 on water/STO-3G, sits well above the
      !! SCF noise trc_run_hessian's tightened convergence leaves.
      !! Unchanged until this is called. Invalidates the last
      !! trc_run_hessian result (a Hessian at the OLD step is not a
      !! Hessian at the new one), not the SCF/gradient it is built from.
      type(c_ptr), value :: handle
      real(c_double), value :: step
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (step <= 0.0_c_double) then
         call refuse(cx, "trc_set_hessian_step: step must be positive, got "//trim(to_string(real(step, dp))))
         return
      end if
      cx%hess_step = real(step, dp)
      cx%hess_ok = .false.
      status = TRC_OK
   end function trc_set_hessian_step

   function trc_hessian_step(handle, step) result(status) bind(c, name="trc_hessian_step")
      !! The displacement trc_run_hessian would use (or last used) --
      !! trc_set_hessian_step's own default or override.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: step
      integer(c_int) :: status
      type(context_box), pointer :: cx
      step = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      step = real(cx%hess_step, c_double)
      status = TRC_OK
   end function trc_hessian_step

   function trc_run_hessian(handle) result(status) bind(c, name="trc_run_hessian")
      !! A finite-difference Cartesian Hessian from this context's own
      !! analytic gradient, central differences at trc_set_hessian_step's
      !! own h (default 0.005 Bohr) around the converged SCF this context
      !! already holds (trc_run_scf; trc_gradient's reference "run the
      !! SCF first" state requirement, same as trc_run_gradient):
      !!
      !!   H[k,j] = (g_j(x + h e_k) - g_j(x - h e_k)) / (2h)     Eh/Bohr^2
      !!
      !! k = 3*(atom-1)+{x,y,z}, 1-based, row = the displaced coordinate,
      !! then symmetrised, H <- (H + H^T)/2. 6N displaced SCF+gradient
      !! pairs plus one more to restore the reference state (below).
      !!
      !! REFUSED UP FRONT, before any displacement spends SCF time:
      !!   - no SCF yet, or one that did not converge (TRC_ERR_STATE);
      !!   - more than one rank (trc_set_comm): the loop below is already
      !!     written so a later split is "rank r takes k = r, r+P, ..."
      !!     plus a reduction over the gradients, but nothing here runs
      !!     that split yet (TRC_ERR_UNSUPPORTED);
      !!   - anything trc_run_gradient itself would refuse (an RI-MP2/
      !!     double-hybrid reference outside the RI-MP2 gradient's scope,
      !!     --df outside its own scope -- gradient_capability_check, the
      !!     SAME check trc_run_gradient makes, so the two can never
      !!     disagree about what runs);
      !!   - PCM: the analytic PCM gradient is validated, a finite
      !!     difference of it is not yet;
      !!   - a non-positive step (trc_set_hessian_step already refuses
      !!     one, so this is the backstop, not the primary gate).
      !!
      !! RI-MP2 AND DOUBLE HYBRIDS. When this context holds an RI-MP2
      !! result (trc_run_rimp2 after the reference SCF), every displaced
      !! SCF is followed by its own trc_run_rimp2, so each gradient is the
      !! correlated one trc_run_gradient returns there -- the derivative of
      !! E_ref + c E_RI-MP2, the energy trc_energy reports (c a double
      !! hybrid's PT2 fractions, or one) -- and the Hessian is that
      !! energy's. The restored reference gets its trc_run_rimp2 again too.
      !! (ABI 1.19: this was refused before.) Without an RI-MP2 result the
      !! Hessian is the SCF energy's, as trc_run_gradient's gradient is.
      !!
      !! SCF CONVERGENCE AT THE DISPLACED POINTS. FD noise is of order
      !! (gradient error)/(2h) = 100x the gradient error at h = 0.005, so
      !! the displaced SCFs need tighter convergence than a single point
      !! (water/STO-3G: HESSIAN_MAX_CONV_ENERGY/HESSIAN_MAX_CONV_DIIS
      !! below say how much). This context's OWN conv_energy/conv_diis (trc_set_
      !! convergence) are tightened to at least those floors for every
      !! displaced SCF -- never loosened, so a caller who already asked
      !! for tighter still gets it -- and restored to the caller's own
      !! values before this returns, success or failure.
      !!
      !! WARM START. Every displaced SCF starts from THIS run's own
      !! converged density (TRC_GUESS_GIVEN), not the previous
      !! displacement's -- no guess drift accumulates across 6N points.
      !! The reference density, this context's guess kind/density and
      !! conv_energy/conv_diis are all restored before returning.
      !!
      !! A displaced SCF that fails to converge, or a gradient that
      !! fails, stops the loop (TRC_ERR_NOCONV or whatever status that
      !! call returned) rather than filling the Hessian with whatever
      !! that point produced; the context is still restored to the
      !! reference geometry/density before returning, as on success.
      !!
      !! RESTORING THE REFERENCE STATE. After the loop (success or
      !! failure), the geometry goes back to the one this context held
      !! when trc_run_hessian was called, and the reference SCF is RE-RUN
      !! (warm-started from its own converged density, so it reconverges
      !! in very few iterations) rather than merely remembered -- cheap
      !! next to 6N displaced solves, and it leaves cx%res/cx%grad in
      !! whatever state an ordinary trc_run_scf leaves them (grad_ok
      !! false; call trc_run_gradient again for the reference gradient).
      !! This context's guess kind/density, as set before this call, are
      !! restored afterwards too, for the same reason the convergence
      !! settings are: trc_run_hessian's own internal warm start must not
      !! leak into what a caller sees after it returns.
      !!
      !! trc_hessian reads the result out; cx%hess is deallocated and
      !! hess_ok left false on any failure, so a caller cannot read a
      !! partial Hessian by mistake.
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_xc_functional_t) :: func
      logical :: have_func
      character(len=:), allocatable :: refusal
      real(dp), parameter :: HESSIAN_MAX_CONV_ENERGY = 1.0e-12_dp
      real(dp), parameter :: HESSIAN_MAX_CONV_DIIS = 1.0e-9_dp
      !! Measured on water/STO-3G against pyscf's analytic Hessian: at
      !! the CLI's own defaults (econv 1e-10, gconv/conv_diis 1e-5) the
      !! FD Hessian disagreed with pyscf's analytic one by far more than
      !! the h=0.005 truncation error alone predicts; tightening conv_diis
      !! (the DIIS commutator gate, trc_scf_options_t%conv_diis's own
      !! comment) to 1e-9 and conv_energy to 1e-12 brought the worst
      !! element back down to the truncation-error floor (~1e-5
      !! Eh/Bohr^2 at this h). conv_diis is the tighter requirement here:
      !! it gates the orthogonalised commutator |FDS-SDF|, which is what
      !! actually bounds the gradient's own residual error, not the
      !! energy (quadratic in the density error, and so a much blunter
      !! instrument for a quantity -- the gradient -- linear in it).
      integer :: natm, ndof, k, atom, comp, isign
      real(dp) :: h, sgn
      real(dp), allocatable :: ref_at_r(:, :), disp_r(:, :), d0(:, :, :)
      real(dp), allocatable :: gplus(:), gminus(:)
      real(dp) :: ref_conv_energy, ref_conv_diis, new_conv_energy, new_conv_diis
      integer :: ref_guess_kind
      real(dp), allocatable :: ref_dguess(:, :, :)
      logical :: failed
      character(len=256) :: fail_message
      integer(c_int) :: fail_status, st
      type(timer_type) :: wall_timer, k_timer
      integer :: niter_plus, niter_minus
      character(len=256) :: logline
      logical :: correlated, restore_rimp2_failed

      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (symmetry_wanted(cx)) then
         if (sym_lenient(cx)) then
            call sym_to_c1(handle, cx, "the finite-difference Hessian", .true.)
         else
            cx%message = "trc_run_hessian: symmetry is not supported with the finite-difference Hessian and frequencies yet; "// &
                         "use symmetry = off"
            status = TRC_ERR_UNSUPPORTED
            return
         end if
      end if

      status = TRC_ERR_STATE
      if (.not. cx%scf_ok .or. .not. cx%res%converged) then
         cx%message = "trc_run_hessian: run a converged SCF first"
         return
      end if

      status = TRC_ERR_UNSUPPORTED
      if (cx%fcomm /= -1) then
         cx%message = "trc_run_hessian: more than one rank (trc_set_comm) is not supported yet -- "// &
                      "run this context single-rank; the displacement loop is already indexed so a "// &
                      "later split needs only a reduction over the gradients, not a redesign"
         return
      end if

      if (cx%tddft_ok) then
         cx%message = "trc_run_hessian: an excited-state Hessian is not implemented (run the SCF again to drop the "// &
                      "TDDFT result)"
         return
      end if
      if (ccsd_energy_held(cx)) then
         cx%message = "trc_run_hessian: the "//ccsd_method_name(cx)//" Hessian (finite differences of its gradient) "// &
                      "is not implemented (run the SCF again to drop the "//ccsd_method_name(cx)//" result)"
         return
      end if
      call gradient_capability_check(cx, have_func, func, refusal, status)
      if (len(refusal) > 0) then
         cx%message = "trc_run_hessian: "//refusal
         return
      end if
      ! The analytic PCM gradient is validated (pyscf, finite differences);
      ! a Hessian from finite differences of it is not, so it stays refused.
      if (len_trim(cx%opts%pcm_model) > 0) then
         status = TRC_ERR_UNSUPPORTED
         cx%message = "trc_run_hessian: a PCM Hessian is not validated yet (the PCM gradient is)"
         return
      end if
      ! Each displacement reruns the SCF, which clears the RI-MP2 result, so
      ! a correlated reference reruns trc_run_rimp2 after every displaced
      ! SCF (and after the restoring one): the gradients differenced below
      ! are then those of the energy trc_energy reports, E_ref + c E_RI-MP2.
      correlated = cx%rimp2_ok

      status = TRC_ERR_BADARG
      h = cx%hess_step
      if (h <= 0.0_dp) then
         cx%message = "trc_run_hessian: the displacement step must be positive (trc_set_hessian_step)"
         return
      end if

      natm = cx%natm
      ndof = 3*natm
      allocate (ref_at_r(3, natm), disp_r(3, natm))
      ref_at_r = cx%at_r
      allocate (d0, source=cx%res%dmat)
      ref_guess_kind = cx%guess_kind
      if (ref_guess_kind == TRC_GUESS_GIVEN .and. allocated(cx%dguess)) allocate (ref_dguess, source=cx%dguess)

      ref_conv_energy = cx%opts%conv_energy
      ref_conv_diis = cx%opts%conv_diis
      new_conv_energy = min(cx%opts%conv_energy, HESSIAN_MAX_CONV_ENERGY)
      new_conv_diis = min(cx%opts%conv_diis, HESSIAN_MAX_CONV_DIIS)
      if (new_conv_energy < ref_conv_energy .or. new_conv_diis < ref_conv_diis) then
         write (logline, "(a,es9.2,a,es9.2,a)") "trc_run_hessian: tightening the displaced SCFs' convergence to "// &
            "dE ", new_conv_energy, ", |FDS-SDF| ", new_conv_diis, &
            " (FD noise is of order 100x the gradient error at h=0.005 Bohr)"
         call global_logger%info(trim(logline))
      end if
      cx%opts%conv_energy = new_conv_energy
      cx%opts%conv_diis = new_conv_diis

      if (allocated(cx%hess)) deallocate (cx%hess)
      allocate (cx%hess(ndof, ndof))
      cx%hess = 0.0_dp
      allocate (gplus(ndof), gminus(ndof))

      failed = .false.
      fail_status = TRC_OK
      fail_message = ""
      call wall_timer%start()
      ! 2 ndof displaced SCFs and gradients run quietly: say so before the first one
      call global_logger%info("trc_run_hessian: starting, "//to_string(2*ndof)//" displaced gradients (finite differences)")

      k_loop: do k = 1, ndof
         atom = (k - 1)/3 + 1
         comp = mod(k - 1, 3) + 1
         call k_timer%start()
         do isign = 1, 2
            sgn = merge(1.0_dp, -1.0_dp, isign == 1)
            disp_r = ref_at_r
            disp_r(comp, atom) = ref_at_r(comp, atom) + sgn*h
            call hessian_set_geometry(cx, disp_r)
            cx%guess_kind = TRC_GUESS_GIVEN
            cx%dguess = d0
            call hessian_displaced_gradient(handle, cx, correlated, &
                                            " at displacement "//trim(to_string(k))//"/"//trim(to_string(ndof))// &
                                            merge(" (+h)", " (-h)", isign == 1), st, fail_message)
            if (st /= TRC_OK) then
               failed = .true.
               fail_status = st
               exit k_loop
            end if
            if (isign == 1) then
               niter_plus = cx%res%iterations
               gplus = reshape(cx%grad, [ndof])
            else
               niter_minus = cx%res%iterations
               gminus = reshape(cx%grad, [ndof])
            end if
         end do
         cx%hess(k, :) = (gplus - gminus)/(2.0_dp*h)
         ! One line per coordinate, not per SCF -- 6N of these at the
         ! INFO level is already as much as a Hessian run should print.
         write (logline, "(a,i0,a,i0,a,i0,a,i0,a,i0,a,f0.3,a)") "trc_run_hessian: displacement ", k, "/", &
            ndof, " (atom ", atom, ", xyz "//merge("x", merge("y", "z", comp == 2), comp == 1)// &
            "): SCF iterations +h/-h ", niter_plus, "/", niter_minus, &
            ", ", k_timer%get_elapsed_time(), " s"
         call global_logger%info(trim(logline))
      end do k_loop

      ! Restore the reference geometry and a consistent converged state
      ! regardless of success or failure -- see this function's own
      ! header.
      call hessian_set_geometry(cx, ref_at_r)
      cx%guess_kind = TRC_GUESS_GIVEN
      cx%dguess = d0
      st = trc_run_scf(handle)
      ! The reference RI-MP2 result too, so trc_energy reports the same
      ! correlated total it did before this call.
      restore_rimp2_failed = .false.
      if (correlated .and. st == TRC_OK) then
         st = trc_run_rimp2(handle)
         restore_rimp2_failed = st /= TRC_OK
      end if
      cx%opts%conv_energy = ref_conv_energy
      cx%opts%conv_diis = ref_conv_diis
      cx%guess_kind = ref_guess_kind
      if (ref_guess_kind == TRC_GUESS_GIVEN .and. allocated(ref_dguess)) then
         cx%dguess = ref_dguess
      else if (allocated(cx%dguess)) then
         deallocate (cx%dguess)
      end if

      if (failed) then
         cx%message = fail_message
         ! The caller must also learn that the context no longer holds a
         ! converged SCF, not only why the loop stopped.
         if (restore_rimp2_failed) then
            cx%message = trim(fail_message)//"; the restored reference's RI-MP2 then failed too"
         else if (st /= TRC_OK) then
            cx%message = trim(fail_message)//"; restoring the reference SCF then failed too"
         end if
         cx%hess_ok = .false.
         if (allocated(cx%hess)) deallocate (cx%hess)
         status = fail_status
         return
      end if
      if (st /= TRC_OK .and. restore_rimp2_failed) then
         cx%message = "trc_run_hessian: every displacement succeeded and the reference SCF reconverged, "// &
                      "but its RI-MP2 failed: "//trim(cx%message)
         cx%hess_ok = .false.
         if (allocated(cx%hess)) deallocate (cx%hess)
         status = st
         return
      end if
      if (st /= TRC_OK) then
         cx%message = "trc_run_hessian: every displacement succeeded, but restoring the reference SCF "// &
                      "did not reconverge: "//trim(cx%message)
         cx%hess_ok = .false.
         if (allocated(cx%hess)) deallocate (cx%hess)
         status = st
         return
      end if

      cx%hess = 0.5_dp*(cx%hess + transpose(cx%hess))
      cx%hess_ok = .true.
      write (logline, "(a,f0.3,a)") "trc_run_hessian: total time ", wall_timer%get_elapsed_time(), " s"
      call global_logger%info(trim(logline))
      status = TRC_OK
   end function trc_run_hessian

   subroutine hessian_displaced_gradient(handle, cx, correlated, where, status, message)
      !! One of trc_run_hessian's displaced points, the geometry already
      !! moved: the SCF, the RI-MP2 when the reference is correlated, and
      !! the gradient. On failure `status` is the failing call's and
      !! `message` names the step and `where` (" at displacement k/n (+h)").
      type(c_ptr), intent(in) :: handle
      type(context_box), intent(inout) :: cx
      logical, intent(in) :: correlated
      character(len=*), intent(in) :: where
      integer(c_int), intent(out) :: status
      character(len=*), intent(out) :: message
      message = ""
      status = trc_run_scf(handle)
      if (status /= TRC_OK) then
         message = "trc_run_hessian: the SCF"//where//" did not converge: "//trim(cx%message)
         return
      end if
      if (correlated) then
         status = trc_run_rimp2(handle)
         if (status /= TRC_OK) then
            message = "trc_run_hessian: RI-MP2"//where//" failed: "//trim(cx%message)
            return
         end if
      end if
      status = trc_run_gradient(handle)
      if (status /= TRC_OK) message = "trc_run_hessian: the gradient"//where//" failed: "//trim(cx%message)
   end subroutine hessian_displaced_gradient

   function trc_hessian(handle, hess) result(status) bind(c, name="trc_hessian")
      !! (3*natm, 3*natm), Eh/Bohr^2, column-major, row/column k =
      !! 3*(atom-1)+{x,y,z} (trc_set_molecule's own atom order) -- after a
      !! successful trc_run_hessian. NOT AO-indexed data, same as
      !! trc_gradient: a Hessian is a second derivative of the SCF
      !! energy, independent of any AO normalisation convention.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: hess(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: ndof
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%hess_ok) return
      ndof = 3*cx%natm
      hess(1:ndof*ndof) = real(reshape(cx%hess, [ndof*ndof]), c_double)
      status = TRC_OK
   end function trc_hessian

   function reference_is_aufbau(cx) result(aufbau)
      !! Whether the converged SCF this context holds occupies its lowest
      !! orbitals. A maximum-overlap run can hold an excited determinant;
      !! the post-SCF methods that divide by eps_a - eps_i (RI-MP2, the
      !! CPHF/CPKS response) are only meaningful on an aufbau one. Fractional
      !! occupations have no integer split to test and pass.
      type(context_box), intent(in) :: cx
      logical :: aufbau
      integer :: nocc(2)
      aufbau = .true.
      if (cx%opts%frac_occ .or. .not. allocated(cx%res%eps)) return
      nocc = [cx%nalpha, cx%nbeta]
      aufbau = scf_settings_is_aufbau(size(cx%res%eps, 1), cx%res%nspin, &
                                  size(cx%res%eps, 1) - cx%res%n_lindep, nocc, cx%res%eps)
   end function reference_is_aufbau

   function trc_run_polarizability(handle) result(status) bind(c, name="trc_run_polarizability")
      !! The static dipole polarizability at the converged SCF this
      !! context already holds: CPHF (trc_cphf%trc_scf_polarizability)
      !! for RHF or UHF, Hartree-Fock only; CPKS
      !! (trc_cpks%trc_scf_polarizability_rks) when a functional is set --
      !! restricted only, trc_cpks has no unrestricted entry. Builds its
      !! own pair list and ERI engine at the context's own screening
      !! threshold, and (for CPKS) its own XC grid from `cx%res%grid_r`/
      !! `grid_w` -- the SAME quadrature `trc_run_scf` converged the
      !! density with, since a CPKS response built on a different grid is
      !! not a derivative of the energy that converged. All three are
      !! released before returning; `cx%la` is reused, as `trc_run_gradient`
      !! reuses it.
      !!
      !! REFUSED, as `trc_run_gradient` is and for the same reasons: a
      !! correlated (RI-MP2 or double-hybrid) reference, `--df`, PCM, or a
      !! multi-rank context. An unrestricted functional reference is
      !! refused here too (`trc_cpks` has nothing else to call). A
      !! meta-GGA or double-hybrid functional cannot reach this point at
      !! all -- `trc_set_method` already refused it.
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_pairlist_t) :: pl
      type(trc_eri_t) :: eri
      type(trc_xc_functional_t) :: func
      type(trc_xc_functional_t) :: func_policy
      type(trc_decontract_options_t) :: policy
      type(trc_xc_grid_t) :: xg
      type(dft_grid_t) :: mgrid
      type(dft_grid_options_t) :: gopts
      type(error_t) :: gerr
      type(trc_cphf_options_t) :: copts
      type(trc_cphf_result_t) :: cres
      logical :: have_func
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (symmetry_wanted(cx)) then
         if (sym_lenient(cx)) then
            call sym_to_c1(handle, cx, "CPHF/CPKS", .true.)
         else
            cx%message = "trc_run_polarizability: symmetry is not supported with CPHF/CPKS yet; use symmetry = off"
            status = TRC_ERR_UNSUPPORTED
            return
         end if
      end if
      cx%polar_ok = .false.
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) then
         cx%message = "trc_run_polarizability: run the SCF first"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      if (cx%bb%b%spherical) then
         ! trc_cphf/trc_cpks know nothing of nao_sph: `cmo`/`eps` there are
         ! explicit-shape dummies at `b%nao`, the CARTESIAN count, while
         ! `cx%bb%cmo`/`cx%bb%eps` (what this entry would otherwise hand
         ! them) are sized at nao_sph for a spherical basis -- a silent
         ! shape mismatch, not merely an unimplemented case. Refused
         ! rather than risked.
         cx%message = "trc_run_polarizability: CPHF/CPKS are Cartesian-only; "// &
                      "set force_cartesian before loading the basis"
         return
      end if
      if (.not. reference_is_aufbau(cx)) then
         cx%message = "trc_run_polarizability: the response needs an aufbau reference; this SCF holds a "// &
                      "non-aufbau occupation (kept by mom, or reached by gdm), whose orbital energy "// &
                      "denominators are not those of a ground state"
         return
      end if
      if (cx%rimp2_ok) then
         cx%message = "trc_run_polarizability: RI-MP2/double-hybrid response not implemented"
         return
      end if
      if (ccsd_energy_held(cx)) then
         cx%message = "trc_run_polarizability: "//ccsd_method_name(cx)//" response not implemented"
         return
      end if
      if (cx%opts%df) then
         cx%message = "trc_run_polarizability: --df response not implemented"
         return
      end if
      if (len_trim(cx%opts%pcm_model) > 0) then
         cx%message = "trc_run_polarizability: PCM response not implemented (no cavity/charge response)"
         return
      end if
      if (cx%fcomm /= -1) then
         cx%message = "trc_run_polarizability: the response path is not rank-split; run it on a single rank"
         return
      end if
      have_func = len_trim(cx%opts%functional) > 0
      if (have_func .and. cx%res%nspin /= 1) then
         cx%message = "trc_run_polarizability: CPKS (a functional is set) is restricted only"
         return
      end if
      ! `trc_cphf`/`trc_cpks` take a pair list and an ERI engine directly,
      ! not `cx%peri` (there is no response-side cache to hand them), so
      ! the build right below would otherwise sit ALONGSIDE the SCF's own
      ! engine, still resident in `cx%peri` since `trc_run_scf` -- doubling
      ! peak ERI device memory for no reason, since nothing reads the old
      ! one once the response starts. Released here instead of reused: a
      ! `trc_run_gradient` call after this one simply rebuilds its own,
      ! same cost as before `cx%peri` existed, which is cheap next to not
      ! fitting in device memory at all.
      call cx%peri%release()
      call pl%build(cx%bb%b, cx%opts%eri_thresh)
      call pl%to_device()
      ! The SCF's split policy, resolved for this method's exchange the way
      ! the SCF resolved it, so the response runs on the SCF's working basis.
      policy = decontract_options_for_exchange(cx%opts%decontract, 1.0_dp, 0.0_dp)
      if (have_func) then
         if (xc_functional_by_name(cx%opts%functional, func_policy)) then
            policy = decontract_options_for_exchange(cx%opts%decontract, func_policy%exx, func_policy%exx_lr)
         end if
      end if
      call eri%build(cx%bb%b, cx%opts%eri_thresh, decontract=policy)
      copts%conv_residual = 1.0e-8_dp
      copts%max_iteration = 100
      copts%verbose = cx%opts%verbose
      if (have_func) then
         if (.not. xc_functional_by_name(cx%opts%functional, func)) then
            cx%message = "trc_run_polarizability: functional '"//trim(cx%opts%functional)// &
                         "' failed to re-resolve -- this should be unreachable"
            call pl%release()
            call eri%release()
            return
         end if
         if (allocated(cx%res%grid_w)) then
            call xg%build(size(cx%res%grid_w), cx%res%grid_r, cx%res%grid_w, cx%bb%b, max_pts=cx%opts%grid_max_pts)
         else
            ! A result read with trc_load_scf has no grid of its own: regenerate the SCF's from the settings
            gopts%angular_rotation = cx%opts%grid_rotation
            call dft_grid_build(cx%bb%b%at_r, cx%bb%b%at_elem, mgrid, gerr, level=cx%opts%grid_level, options=gopts)
            if (gerr%has_error()) then
               cx%message = "trc_run_polarizability: "//gerr%get_message()
               status = TRC_ERR_STATE
               call pl%release()
               call eri%release()
               return
            end if
            call xg%build_from_grid(mgrid, cx%bb%b, max_pts=cx%opts%grid_max_pts)
         end if
         call xg%to_device()
         call trc_scf_polarizability_rks(cx%bb%b, pl, eri, xg, func, cx%nalpha, cx%bb%cmo(:, :, 1), &
                                         cx%bb%eps(:, 1), cx%res%dmat(:, :, 1), cx%alpha, copts, cres, cx%la)
         call xg%release()
      else
         call trc_scf_polarizability(cx%bb%b, pl, eri, cx%nalpha, cx%nbeta, cx%res, cx%alpha, copts, cres, cx%la)
      end if
      call pl%release()
      call eri%release()
      if (.not. cres%converged) then
         cx%message = "trc_run_polarizability: "//trim(cres%message)
         status = TRC_ERR_NOCONV
         return
      end if
      cx%polar_ok = .true.
      status = TRC_OK
   end function trc_run_polarizability

   function trc_polarizability(handle, alpha) result(status) bind(c, name="trc_polarizability")
      !! The static dipole polarizability tensor `trc_run_polarizability`
      !! computed, a.u., column-major (3, 3).
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: alpha(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%polar_ok) return
      alpha(1:9) = real(reshape(cx%alpha, [9]), c_double)
      status = TRC_OK
   end function trc_polarizability

   function trc_set_tddft(handle, nroots, tda, singlet, target_root, grid_response) result(status) &
      bind(c, name="trc_set_tddft")
      !! What trc_run_tddft computes: the lowest `nroots` roots (at least 1),
      !! in the Tamm-Dancoff approximation when `tda` is non-zero (CIS for
      !! Hartree-Fock) and the full RPA (TDHF, Casida) when it is zero;
      !! `singlet` must be non-zero (triplets are not implemented and are
      !! TRC_ERR_UNSUPPORTED); `target_root` is the root, 1-based and at most
      !! `nroots`, whose gradient trc_run_gradient returns and whose total
      !! energy trc_tddft_energy reports; `grid_response` (non-zero, the
      !! default of a context that never calls this) differentiates the
      !! Kohn-Sham grid's points and partition weights too, the exact
      !! derivative of this library's energy, and zero gives the Pulay-only
      !! gradient (pyscf's). Drops a stored TDDFT result.
      type(c_ptr), value :: handle
      integer(c_int), value :: nroots, tda, singlet, target_root, grid_response
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (nroots < 1) then
         cx%message = "trc_set_tddft: nroots must be at least 1"
         return
      end if
      if (target_root < 1 .or. target_root > nroots) then
         cx%message = "trc_set_tddft: target_root "//to_string(int(target_root))//" is outside 1.."// &
                      to_string(int(nroots))
         return
      end if
      if (singlet == 0_c_int) then
         status = TRC_ERR_UNSUPPORTED
         cx%message = "trc_set_tddft: only singlet excitations are implemented (triplets are refused)"
         return
      end if
      cx%td_opts%nroots = int(nroots)
      cx%td_opts%tda = tda /= 0_c_int
      cx%td_opts%singlet = .true.
      cx%td_opts%target_root = int(target_root)
      cx%td_opts%grid_response = grid_response /= 0_c_int
      cx%tddft_ok = .false.
      cx%grad_ok = .false.
      status = TRC_OK
   end function trc_set_tddft

   function trc_set_tddft_convergence(handle, conv_tol, max_iteration, cpks_tol, cpks_max_iteration, roots_per_sweep) &
      result(status) bind(c, name="trc_set_tddft_convergence")
      !! The solver's settings; a zero resets that setting to its default (a call replaces all five). `conv_tol` (1e-8) is
      !! the Davidson residual norm of the excitation energies, `max_iteration`
      !! (50) its iteration limit, `cpks_tol` (1e-9) and `cpks_max_iteration`
      !! (100) the Z-vector's residual and iteration limit for the gradient,
      !! `roots_per_sweep` the trc_tddft_grad batching (a tuning knob that does
      !! not change the numbers). A tolerance must be finite and not negative, otherwise TRC_ERR_BADARG.
      !! Drops a stored TDDFT result.
      type(c_ptr), value :: handle
      real(c_double), value :: conv_tol, cpks_tol
      integer(c_int), value :: max_iteration, cpks_max_iteration, roots_per_sweep
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_tddft_run_options_t) :: defaults
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (.not. (conv_tol >= 0.0_c_double .and. conv_tol <= huge(1.0_c_double) .and. cpks_tol >= 0.0_c_double .and. &
                 cpks_tol <= huge(1.0_c_double)) .or. max_iteration < 0 .or. cpks_max_iteration < 0 .or. &
          roots_per_sweep < 0) then
         cx%message = "trc_set_tddft_convergence: a tolerance is negative, NaN or infinite, or a count is negative"
         return
      end if
      cx%td_opts%conv_tol = merge(real(conv_tol, dp), defaults%conv_tol, conv_tol > 0.0_c_double)
      cx%td_opts%max_iteration = merge(int(max_iteration), defaults%max_iteration, max_iteration > 0)
      cx%td_opts%cpks_tol = merge(real(cpks_tol, dp), defaults%cpks_tol, cpks_tol > 0.0_c_double)
      cx%td_opts%cpks_max_iteration = merge(int(cpks_max_iteration), defaults%cpks_max_iteration, cpks_max_iteration > 0)
      cx%td_opts%roots_per_sweep = int(roots_per_sweep)
      cx%tddft_ok = .false.
      cx%grad_ok = .false.
      status = TRC_OK
   end function trc_set_tddft_convergence

   function trc_set_tddft_missed_root_iterations(handle, n) result(status) &
      bind(c, name="trc_set_tddft_missed_root_iterations")
      !! The most Davidson iterations after the probe in which Ritz pairs beyond the
      !! buffer are still iterated, the guard against a missed root (default 0, which
      !! is what trc_set_tddft_convergence leaves alone; it was 24 before). 0 iterates
      !! none: the pairs that might hide a root are reported open (the window check and
      !! its warning) and the run needs fewer matvecs; a larger value, 24 for instance,
      !! trades matvecs against the missed-root guarantee. A negative `n` is TRC_ERR_BADARG.
      !! A caller that goes on to differentiate a root it followed by index (trc_run_gradient,
      !! trc_opt_set_tddft) should set 24: at 0 a missed candidate can make the returned root
      !! another state, and the gradient is then that state's. The terco CLI does so for
      !! --grad and --opt. Drops a stored TDDFT result. (ABI 1.31.)
      type(c_ptr), value :: handle
      integer(c_int), value :: n
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (n < 0) then
         cx%message = "trc_set_tddft_missed_root_iterations: the iteration count is negative"
         status = TRC_ERR_BADARG
         return
      end if
      cx%td_opts%missed_root_iterations = int(n)
      cx%tddft_ok = .false.
      cx%grad_ok = .false.
      status = TRC_OK
   end function trc_set_tddft_missed_root_iterations

   function trc_set_tddft_density_screen(handle, on) result(status) &
      bind(c, name="trc_set_tddft_density_screen")
      !! Whether the excited-state matvec of trc_run_tddft screens its two-electron
      !! integrals by the trial densities (non-zero, the default) or not (zero).
      !! Screened, a quartet is dropped when its Schwarz bound times the largest
      !! density block of its launch is below the integral threshold, the SCF Fock
      !! build's criterion; the trial vectors are orthonormal, so the bound does not
      !! tighten as the solve converges. Unscreened is slower, and the run logs a
      !! warning that says so. The coupled-perturbed (Z-vector) solve of the
      !! gradient never screens this way. Drops a stored TDDFT result. (ABI 1.32.)
      type(c_ptr), value :: handle
      integer(c_int), value :: on
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%td_opts%density_screen = on /= 0_c_int
      cx%tddft_ok = .false.
      cx%grad_ok = .false.
      status = TRC_OK
   end function trc_set_tddft_density_screen

   logical function tddft_grid_reusable(cx) result(reusable)
      !! The SCF's own grid and partition, kept in `cx%kgrid`, still match the
      !! settings the response must use (the list trc_run_gradient checks).
      type(context_box), intent(in) :: cx
      reusable = len_trim(cx%opts%functional) > 0 .and. cx%kgrid%grid_built .and. &
                 cx%kgrid_level == cx%opts%grid_level .and. cx%kgrid_max_pts == cx%opts%grid_max_pts .and. &
                 cx%kgrid_rho_tol == cx%opts%rho_tol .and. all(cx%kgrid_rotation == cx%opts%grid_rotation)
   end function tddft_grid_reusable

   function tddft_context_refusal(cx, who) result(refusal)
      !! What a TDDFT call refuses about the context itself, once an SCF is held.
      type(context_box), intent(in) :: cx
      character(len=*), intent(in) :: who
      character(len=:), allocatable :: refusal
      refusal = ""
      if (.not. reference_is_aufbau(cx)) then
         refusal = who//": the response needs an aufbau reference (this SCF holds a non-aufbau occupation)"
      else if (cx%rimp2_ok) then
         refusal = who//": RI-MP2/double-hybrid excited states are not implemented"
      else if (ccsd_energy_held(cx)) then
         refusal = who//": "//ccsd_method_name(cx)//" excited states are not implemented"
      else if (cx%fcomm /= -1) then
         refusal = who//": the response path is not rank-split; run it on a single rank"
      else if (cx%res%n_lindep > 0) then
         refusal = who//": canonical orthogonalisation dropped "//to_string(cx%res%n_lindep)// &
                   " functions (trc_set_lindep); the response needs orbitals that are square in the basis"
      end if
   end function tddft_context_refusal

   function tddft_failure_status(err) result(status)
      !! A refusal (validation) is UNSUPPORTED; a solve that failed is NOCONV.
      type(error_t), intent(in) :: err
      integer(c_int) :: status
      status = merge(TRC_ERR_UNSUPPORTED, TRC_ERR_NOCONV, err%get_code() == ERROR_VALIDATION)
   end function tddft_failure_status

   function trc_check_tddft(handle, gradient) result(status) bind(c, name="trc_check_tddft")
      !! Whether trc_run_tddft (and, when `gradient` is non-zero,
      !! trc_run_gradient after it) will be refused for this context's CURRENT
      !! settings, answered from the settings alone, before any SCF runs:
      !! TRC_OK, or TRC_ERR_UNSUPPORTED with the message (trc_message) the run
      !! would give -- a triplet, an unrestricted reference, a meta-GGA,
      !! range-separated, VV10 or double-hybrid functional, an f basis,
      !! a continuum solvent, more than one rank, an RI-MP2 or RI-CCSD
      !! result held, and with `gradient` a --df reference (the excited-state gradient over a
      !! fit is not implemented yet; the energies are, ABI 1.36). A geometry optimiser asks this
      !! before its first step.
      !! What only a finished SCF knows (functions dropped by canonical
      !! orthogonalisation) is not, and cannot be, checked here.
      type(c_ptr), value :: handle
      integer(c_int), value :: gradient
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=:), allocatable :: refusal
      character(len=256) :: reason
      integer :: nelec, nalpha, nbeta, nspin
      integer :: nocc(2)
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. (cx%have_mol .and. cx%have_basis)) then
         cx%message = "trc_check_tddft: set the molecule and the basis first"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      reason = trc_tddft_run_refusal(cx%opts, cx%td_opts, cx%bb%b, gradient=gradient /= 0_c_int)
      if (len_trim(reason) > 0) then
         cx%message = trim(reason)
         return
      end if
      nelec = nint(sum(cx%at_z)) - cx%charge
      nalpha = (nelec + cx%multiplicity - 1)/2
      nbeta = nelec - nalpha
      call scf_settings_spin_rule(nalpha, nbeta, cx%opts%unrestricted, cx%opts%frac_occ, cx%opts%nelec_frac, nspin, nocc)
      if (nspin /= 1) then
         cx%message = "trc_tddft: only a closed-shell restricted reference is implemented (UHF/UKS is refused)"
         return
      end if
      if (cx%fcomm /= -1) then
         cx%message = "trc_tddft: the response path is not rank-split; run it on a single rank"
         return
      end if
      if (gradient /= 0_c_int) then
         refusal = gradient_upfront_refusal(cx)
         if (len(refusal) == 0 .and. cx%ecp%has_ecp) refusal = TDDFT_ECP_REFUSAL
         if (len(refusal) > 0) then
            cx%message = "trc_run_gradient: "//refusal
            return
         end if
      end if
      status = TRC_OK
   end function trc_check_tddft

   function trc_run_tddft(handle) result(status) bind(c, name="trc_run_tddft")
      !! The excitation energies, oscillator strengths and (RPA) de-excitation
      !! weights of the lowest trc_set_tddft roots at the converged
      !! closed-shell SCF this context holds, TDA or full RPA, Hartree-Fock or
      !! a LDA/GGA/global-hybrid functional (trc_tddft_run.F90's header has the
      !! method). Builds its own pair list and ERI engine at the context's
      !! screening threshold and, for Kohn-Sham, reuses the SCF's grid when the
      !! context kept it. Results: trc_tddft_nroots, trc_tddft_energies,
      !! trc_tddft_character, trc_tddft_energy. (ABI 1.35: a spherical orbital
      !! basis was refused before. ABI 1.36: a --df reference was refused before; it
      !! is now solved over the fit the SCF converged with, and the pair
      !! list is the transition dipoles' alone.)
      !!
      !! After it, trc_run_gradient is the gradient of the TARGET root's total
      !! energy (trc_set_tddft), grid response included unless it was turned
      !! off; a later trc_run_scf drops the result and the gradient is the
      !! SCF's again. trc_run_hessian refuses.
      !!
      !! Refused with TRC_ERR_STATE (no converged SCF, or a --df fit dropped
      !! since the SCF) or TRC_ERR_UNSUPPORTED (trc_check_tddft's list, and
      !! a non-aufbau reference, RI-MP2/RI-CCSD results held, more than one
      !! rank, symmetry that is not lenient);
      !! TRC_ERR_NOCONV when the Davidson iteration does not converge.
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=:), allocatable :: refusal
      character(len=256) :: reason
      type(trc_tddft_run_request_t) :: req
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (symmetry_wanted(cx)) then
         if (sym_lenient(cx)) then
            call sym_to_c1(handle, cx, "TDDFT", .true.)
         else
            cx%message = "trc_run_tddft: symmetry is not supported with TDDFT yet; use symmetry = off"
            status = TRC_ERR_UNSUPPORTED
            return
         end if
      end if
      cx%tddft_ok = .false.
      cx%grad_ok = .false.
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok .or. .not. cx%res%converged) then
         cx%message = "trc_run_tddft: run a converged SCF first"
         return
      end if
      ! A state problem, not an unsupported option: trc_set_jkfit_* drops the fit and leaves the SCF result.
      if (cx%opts%df .and. .not. cx%df_fit_ok) then
         cx%message = "trc_run_tddft: the --df fit of the SCF is gone; run the SCF again"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      refusal = tddft_context_refusal(cx, "trc_run_tddft")
      if (len(refusal) > 0) then
         cx%message = refusal
         return
      end if
      reason = trc_tddft_run_refusal(cx%opts, cx%td_opts, cx%bb%b)
      if (len_trim(reason) > 0) then
         cx%message = "trc_run_tddft: "//trim(reason)
         return
      end if
      cx%td_opts%verbose = cx%opts%verbose
      ! The response builds its own engine (as trc_run_polarizability does), so the SCF's would only sit beside it.
      call cx%peri%release()
      if (cx%opts%df .and. tddft_grid_reusable(cx)) then
         req = trc_tddft_run_request_t(cx%nalpha, cx%opts, cx%td_opts)
         call trc_tddft_run_solve_fitted_grid(cx%bb%b, cx%la, cx%res, req, cx%td, cx%dfjk, cx%kgrid)
      else if (cx%opts%df) then
         call trc_tddft_run_solve_fitted(cx%bb%b, cx%la, cx%res, cx%nalpha, cx%opts, cx%td_opts, cx%td, cx%dfjk)
      else if (tddft_grid_reusable(cx)) then
         call trc_tddft_run_solve(cx%bb%b, cx%la, cx%res, cx%nalpha, cx%opts, cx%td_opts, cx%td, cx%kgrid)
      else
         call trc_tddft_run_solve(cx%bb%b, cx%la, cx%res, cx%nalpha, cx%opts, cx%td_opts, cx%td)
      end if
      if (.not. cx%td%converged) then
         cx%message = "trc_run_tddft: "//cx%td%err%get_message()
         status = tddft_failure_status(cx%td%err)
         return
      end if
      cx%tddft_ok = .true.
      status = TRC_OK
   end function trc_run_tddft

   subroutine tddft_gradient_run(cx, status)
      !! trc_run_gradient after trc_run_tddft: the gradient of the target root.
      type(context_box), intent(inout) :: cx
      integer(c_int), intent(out) :: status
      type(trc_tddft_run_options_t) :: opts
      type(trc_xc_functional_t) :: func
      logical :: have_func
      character(len=:), allocatable :: refusal
      ! The ground-state gradient's own limits apply to the excited state's too (l above the gradient kernels'
      ! ceiling is refused here rather than at an error stop), and the excited-state density has no U_ECP term yet.
      call gradient_capability_check(cx, have_func, func, refusal, status)
      if (len(refusal) > 0) then
         cx%message = "trc_run_gradient: "//refusal
         return
      end if
      if (cx%ecp%has_ecp) then
         cx%message = "trc_run_gradient: "//TDDFT_ECP_REFUSAL
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      opts = cx%td_opts
      opts%verbose = cx%opts%verbose
      call cx%peri%release()
      if (tddft_grid_reusable(cx)) then
         call trc_tddft_run_gradient(cx%bb%b, cx%la, cx%res, cx%nalpha, cx%opts, opts, cx%td, cx%kgrid)
      else
         call trc_tddft_run_gradient(cx%bb%b, cx%la, cx%res, cx%nalpha, cx%opts, opts, cx%td)
      end if
      if (cx%td%err%has_error()) then
         cx%message = "trc_run_gradient: "//cx%td%err%get_message()
         status = tddft_failure_status(cx%td%err)
         return
      end if
      if (allocated(cx%grad)) deallocate (cx%grad)
      allocate (cx%grad(3, cx%natm), source=cx%td%grad)
      cx%grad_ok = .true.
      status = TRC_OK
   end subroutine tddft_gradient_run

   function trc_tddft_nroots(handle, nroots) result(status) bind(c, name="trc_tddft_nroots")
      !! The number of roots trc_run_tddft solved: the length of the arrays
      !! trc_tddft_energies and trc_tddft_character fill (3 times it for the
      !! transition dipoles).
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nroots
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nroots = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%tddft_ok) return
      nroots = int(cx%td%nroots, c_int)
      status = TRC_OK
   end function trc_tddft_nroots

   function trc_tddft_window_open(handle, nopen) result(status) bind(c, name="trc_tddft_window_open")
      !! The number of candidate Ritz pairs the missed-root check of the last trc_run_tddft
      !! left open (not iterated, cut short, or abandoned; 0 when the window is closed).
      !! Open candidates do not by themselves mean a root is missing: it is a root of a
      !! symmetry the guesses do not reach that they might hide. Iterate them with
      !! trc_set_tddft_missed_root_iterations. TRC_ERR_STATE when no TDDFT result is
      !! stored. (ABI 1.33.)
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nopen
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nopen = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%tddft_ok) return
      nopen = int(cx%td%td%nwindow_open, c_int)
      status = TRC_OK
   end function trc_tddft_window_open

   function trc_tddft_energies(handle, n, omega, oscillator, ynorm, dipole) result(status) &
      bind(c, name="trc_tddft_energies")
      !! The roots of the last trc_run_tddft, ascending: `omega` excitation
      !! energies (hartree), `oscillator` strengths (length gauge), `ynorm` the
      !! sum of Y squared of the normalised (X, Y) (X.X - Y.Y = 1; zero for the
      !! TDA) and `dipole` (3, nroots), column-major, the transition dipoles
      !! <0|r|n> in atomic units. Each array holds trc_tddft_nroots values (the
      !! last 3 times that); `n` is the number of roots the caller's arrays hold,
      !! and fewer than trc_tddft_nroots is TRC_ERR_BADARG (nothing is written).
      type(c_ptr), value :: handle
      integer(c_int), value :: n
      real(c_double), intent(out) :: omega(*), oscillator(*), ynorm(*), dipole(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: nr
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%tddft_ok) return
      nr = cx%td%nroots
      if (n < nr) then
         status = TRC_ERR_BADARG
         cx%message = "trc_tddft_energies: the arrays hold "//to_string(int(n))//" roots, "//to_string(nr)//" were solved"
         return
      end if
      omega(1:nr) = real(cx%td%omega, c_double)
      oscillator(1:nr) = real(cx%td%osc, c_double)
      ynorm(1:nr) = real(cx%td%ynorm, c_double)
      dipole(1:3*nr) = real(reshape(cx%td%tdip, [3*nr]), c_double)
      status = TRC_OK
   end function trc_tddft_energies

   function trc_tddft_character(handle, n, hole, particle, weight) result(status) bind(c, name="trc_tddft_character")
      !! The dominant orbital pair of each root of the last trc_run_tddft:
      !! `hole`, the occupied orbital counted down from the HOMO (1 = HOMO),
      !! `particle`, the virtual counted up from the LUMO (1 = LUMO), and the
      !! pair's `weight`, its share of X^2 - Y^2. Orbital phases and the order
      !! within a degenerate pair do not enter, so the pair is comparable
      !! between geometries: an optimiser follows a state by it. Each array
      !! holds trc_tddft_nroots values; `n` is the number the caller's arrays
      !! hold, and fewer is TRC_ERR_BADARG (nothing is written).
      type(c_ptr), value :: handle
      integer(c_int), value :: n
      integer(c_int), intent(out) :: hole(*), particle(*)
      real(c_double), intent(out) :: weight(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: nr
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%tddft_ok) return
      nr = cx%td%nroots
      if (n < nr) then
         status = TRC_ERR_BADARG
         cx%message = "trc_tddft_character: the arrays hold "//to_string(int(n))//" roots, "//to_string(nr)//" were solved"
         return
      end if
      hole(1:nr) = int(cx%td%hole, c_int)
      particle(1:nr) = int(cx%td%particle, c_int)
      weight(1:nr) = real(cx%td%weight, c_double)
      status = TRC_OK
   end function trc_tddft_character

   function trc_tddft_target_root(handle, target_root, nroots) result(status) bind(c, name="trc_tddft_target_root")
      !! The root trc_set_tddft named as the target (1-based) and the number of roots it asked for: what the
      !! gradient and trc_tddft_energy follow. It answers before any run, from the settings, so an optimiser reads the
      !! root from the context instead of holding a second copy.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: target_root, nroots
      integer(c_int) :: status
      type(context_box), pointer :: cx
      target_root = 0
      nroots = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      target_root = int(cx%td_opts%target_root, c_int)
      nroots = int(cx%td_opts%nroots, c_int)
      status = TRC_OK
   end function trc_tddft_target_root

   function trc_tddft_energy(handle, energy) result(status) bind(c, name="trc_tddft_energy")
      !! The total energy of the target root (trc_set_tddft): the SCF energy
      !! plus its excitation energy, hartree. This is the energy
      !! trc_run_gradient differentiates after trc_run_tddft; trc_energy stays
      !! the ground state's.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: energy
      integer(c_int) :: status
      type(context_box), pointer :: cx
      energy = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%tddft_ok) return
      energy = real(cx%res%energy + cx%td%omega(cx%td_opts%target_root), c_double)
      status = TRC_OK
   end function trc_tddft_energy

   elemental integer function trc_core_orbitals(z) result(res)
      !! Frozen-core orbitals for one element, by period: the count a frozen core of -1 (by element) takes for an
      !! atom of nuclear charge `z`. Public for the CLI, which resolves -1 before the SCF to refuse early.
      real(dp), intent(in) :: z
      integer :: iz
      iz = nint(z)
      if (iz <= 2) then
         res = 0
      else if (iz <= 10) then
         res = 1
      else if (iz <= 18) then
         res = 5
      else if (iz <= 36) then
         res = 9
      else if (iz <= 54) then
         res = 18
      else
         res = 27
      end if
   end function trc_core_orbitals

   integer function frozen_core_count(setting, cx) result(nfrozen)
      !! The frozen core a method asked for (`setting`: trc_set_rimp2's or trc_set_rccsd's), or, for -1, the elements'
      !! own. RI-MP2 and RI-CCSD each keep their own setting and share this rule.
      integer, intent(in) :: setting
      type(context_box), intent(in) :: cx
      integer :: i
      nfrozen = setting
      if (nfrozen < 0) then
         nfrozen = 0
         do i = 1, cx%natm
            nfrozen = nfrozen + trc_core_orbitals(cx%at_z(i))
         end do
      end if
   end function frozen_core_count

   subroutine rimp2_gradient_run_ranks(cx, status)
      !! trc_run_gradient's RI-MP2 entry on any number of ranks. The RI-MP2
      !! gradient is not split over ranks yet, so rank 0 computes it alone
      !! and broadcasts the gradient, the deferred energy parts and its
      !! status, exactly as the SCF gradient does: every rank holds the whole
      !! converged SCF, so the other ranks need nothing from the solver, and
      !! a failure on rank 0 reaches them as the same status instead of a
      !! hang in the broadcast. It costs one GPU's time and memory.
      type(context_box), intent(inout) :: cx
      integer(c_int), intent(out) :: status
      type(comm_t) :: comm
      logical :: collective, root
      real(dp), allocatable :: buffer(:)
      integer :: nbuf
      call trc_build_comm(cx%fcomm, comm, collective, status)
      if (status /= TRC_OK) return
      if (.not. collective) then
         call rimp2_gradient_run(cx, status)
         return
      end if
      root = comm%rank() == 0
      nbuf = 4 + 3*cx%natm
      allocate (buffer(nbuf))
      buffer = 0.0_dp
      if (root) then
         if (comm%size() > 1) then
            call global_logger%warning("trc_run_gradient: the RI-MP2 gradient is single GPU for now; rank 0 "// &
                                       "computes it and broadcasts it to the other ranks")
         end if
         call rimp2_gradient_run(cx, status)
         buffer(1) = real(status, dp)
         buffer(2) = cx%e_os
         buffer(3) = cx%e_ss
         if (cx%rimp2_deferred) buffer(4) = 1.0_dp
         if (status == TRC_OK) buffer(5:) = reshape(cx%grad, [3*cx%natm])
      end if
      call bcast(comm, buffer, nbuf, 0)
      if (.not. root) then
         status = int(buffer(1), c_int)
         if (status == TRC_OK) then
            cx%e_os = buffer(2)
            cx%e_ss = buffer(3)
            cx%rimp2_deferred = buffer(4) > 0.5_dp
            if (allocated(cx%grad)) deallocate (cx%grad)
            allocate (cx%grad(3, cx%natm))
            cx%grad = reshape(buffer(5:), [3, cx%natm])
            cx%grad_ok = .true.
         else
            cx%message = "trc_run_gradient: the RI-MP2 gradient failed on rank 0"
         end if
      end if
      deallocate (buffer)
      call comm%finalize()
   end subroutine rimp2_gradient_run_ranks

   subroutine rimp2_gradient_run(cx, status)
      !! trc_run_gradient's RI-MP2 branch: d(E_ref + c E_RI-MP2)/dR at the
      !! orbitals the SCF left in `cx%bb`, over the SAME pair-list threshold
      !! and frozen core trc_run_rimp2 used, so the gradient differentiates
      !! the energy trc_energy reports: E_ref the RHF or the KS energy (with
      !! the SCF's own grid settings), c a double hybrid's PT2 fraction or
      !! one (trc_energy's own weighting). One rank
      !! (gradient_capability_check).
      type(context_box), intent(inout) :: cx
      integer(c_int), intent(out) :: status
      type(trc_rimp2_grad_t) :: job
      if (len_trim(cx%opts%functional) > 0) then
         ! Re-resolved, as gradient_capability_check did: the name was
         ! validated when it was set.
         if (.not. xc_functional_by_name(cx%opts%functional, job%opts%func)) then
            status = TRC_ERR_UNSUPPORTED
            cx%message = "trc_run_gradient: functional '"//trim(cx%opts%functional)//"' failed to re-resolve"
            return
         end if
         if (xc_is_double_hybrid(job%opts%func)) job%opts%pt2_scale = job%opts%func%pt2_cos
         job%opts%grid_level = cx%opts%grid_level
         job%opts%grid_max_pts = cx%opts%grid_max_pts
         job%opts%rho_tol = cx%opts%rho_tol
      end if
      job%opts%nocc = cx%nalpha
      job%opts%ecp = cx%ecp
      job%opts%nfrozen = frozen_core_count(cx%nfrozen, cx)
      job%opts%aux_block = max(cx%aux_block, 0)
      job%opts%pair_threshold = cx%opts%eri_thresh
      job%opts%eri_threshold = scf_settings_eri_thresh_env(cx%opts%eri_thresh)
      job%opts%decontract = cx%opts%decontract
      job%opts%verbose = cx%opts%verbose
      if (allocated(cx%grad)) deallocate (cx%grad)
      if (cx%opts%df) then
         ! The --df reference: its Z-vector, potentials and two-electron
         ! derivative all over the fit the SCF converged with.
         call trc_rimp2_gradient(cx%bb%b, cx%ab%b, cx%bb%cmo(:, :, 1), cx%bb%eps(:, 1), job, cx%la, &
                                 dfjk=cx%dfjk, jkaux=cx%jb%b)
      else
         call trc_rimp2_gradient(cx%bb%b, cx%ab%b, cx%bb%cmo(:, :, 1), cx%bb%eps(:, 1), job, cx%la)
      end if
      ! The energy trc_run_rimp2 deferred comes from these amplitudes (the
      ! same B and pairs, so the same numbers to round-off), even if a
      ! later step failed.
      if (job%res%has_energy .and. cx%rimp2_deferred) then
         cx%e_os = job%res%e_os
         cx%e_ss = job%res%e_ss
         cx%rimp2_deferred = .false.
      end if
      if (.not. job%res%ok) then
         status = merge(TRC_ERR_NOCONV, TRC_ERR_UNSUPPORTED, job%res%unconverged)
         cx%message = "trc_run_gradient: "//trim(job%res%message)
         return
      end if
      call move_alloc(job%grad, cx%grad)
      cx%grad_ok = .true.
      status = TRC_OK
   end subroutine rimp2_gradient_run

   function trc_run_rimp2(handle) result(status) bind(c, name="trc_run_rimp2")
      !! Needs a converged SCF in the context (restricted, or unrestricted --
      !! UHF or UKS, cx%res%nspin == 2) and an auxiliary basis. An
      !! unrestricted reference refuses more than one rank below (see
      !! trc_urimp2_run's own header for why the restricted ring is not a
      !! clean generalisation here). The orbital basis may be spherical:
      !! `cx%res%cmo`/`eps` (at whatever space the SCF ran in) are folded
      !! into the Cartesian, zero-padded space `trc_rimp2_run`/
      !! `trc_urimp2_run` themselves run in by `rimp2_driver_mo_to_cart`
      !! (trc_rimp2_driver.F90's own header says why the pad is exact).
      !! On one rank with a closed-shell reference the pair energies are
      !! deferred: computed by the first trc_energy or trc_rimp2_energy, or
      !! taken from the amplitudes of a trc_run_gradient that comes first,
      !! which then runs no separate energy step. The numbers are the same
      !! either way (to round-off); only when the work happens moves.
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(comm_t) :: comm
      integer :: nfrozen
      logical :: collective
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (symmetry_wanted(cx)) then
         if (sym_lenient(cx)) then
            call sym_to_c1(handle, cx, "RI-MP2", .true.)
         else
            cx%message = "trc_run_rimp2: symmetry is not supported with RI-MP2 yet; use symmetry = off"
            status = TRC_ERR_UNSUPPORTED
            return
         end if
      end if
      cx%rimp2_ok = .false.
      ! One method owns the energy and the gradient at a time: the later run wins, as RI-MP2 and RI-CCSD do.
      cx%tddft_ok = .false.
      cx%grad_ok = .false.
      cx%rimp2_timed = .false.
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) then
         cx%message = "trc_run_rimp2: run the SCF first"
         return
      end if
      if (.not. cx%have_aux) then
         cx%message = "trc_run_rimp2: no auxiliary basis was set"
         return
      end if
      ! cfg%nspin is always 1 (nalpha == nbeta, restricted) or 2 (nalpha /=
      ! nbeta, UHF/UKS) -- trc_scf_driver's own rule -- so nothing is
      ! refused here on the reference's shape; ROHF does not exist in this
      ! build, so the spin check alone is enough.
      if (.not. reference_is_aufbau(cx)) then
         status = TRC_ERR_UNSUPPORTED
         cx%message = "trc_run_rimp2: RI-MP2 needs an aufbau reference; this SCF holds a non-aufbau "// &
                      "occupation (kept by mom, or reached by gdm), whose orbital energy "// &
                      "denominators are not those of a ground state"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      ! A status, not the DF kernels' own error stop: a host passing an
      ! auxiliary basis (a *-rifit set carries f/g on heavy atoms) above
      ! what this build's density fitting was generated for gets a refusal
      ! it can report, rather than the whole process -- every MPI rank --
      ! stopping. trc_max_angular_momentum gives the ceilings up front.
      if (maxval(cx%bb%b%sh_l) > DF_LMAX) then
         cx%message = "trc_run_rimp2: the orbital basis has l = "// &
                      trim(itoa(int(maxval(cx%bb%b%sh_l))))//", above this build's density-fitting "// &
                      "ceiling "//trim(itoa(DF_LMAX))//" (TERCO_DF_LMAX)"
         return
      end if
      if (maxval(cx%ab%b%sh_l) > DF_LMAX_AUX) then
         cx%message = "trc_run_rimp2: the auxiliary basis has l = "// &
                      trim(itoa(int(maxval(cx%ab%b%sh_l))))//", above this build's density-fitting "// &
                      "auxiliary ceiling "//trim(itoa(DF_LMAX_AUX))//" (TERCO_DF_LMAX + 1)"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      if (cx%nfrozen < 0 .and. cx%ecp%has_ecp) then
         ! The by-element count (trc_core_orbitals) is wrong on an ECP atom:
         ! it would count core orbitals by the BARE element, but the basis
         ! already has no shells for the ECP's own replaced core, and
         ! cx%at_z is the REDUCED charge -- ECP_DESIGN.md's DECIDED rule 3
         ! (mqc's own refusal): an explicit --frozen/trc_set_rimp2 is
         ! honoured, the automatic per-element count is not.
         cx%message = "trc_run_rimp2: frozen_core is automatic (by element) and this molecule has "// &
                      "an effective core potential attached; give an explicit frozen-core count "// &
                      "(--frozen/trc_set_rimp2) instead"
         return
      end if
      status = TRC_ERR_BADARG
      nfrozen = frozen_core_count(cx%nfrozen, cx)
      if (nfrozen >= cx%nalpha .or. nfrozen >= cx%nbeta) then
         cx%message = "trc_run_rimp2: every occupied orbital is frozen in at least one spin channel"
         return
      end if
      call trc_build_comm(cx%fcomm, comm, collective, status)
      if (status /= TRC_OK) return
      ! UHF/UKS RI-MP2 (cx%res%nspin == 2) refuses more than one rank --
      ! see trc_urimp2_run's own header for why the restricted ring is not
      ! a clean generalisation to the aa/bb/ab blocks an open-shell run
      ! needs. Refused here, before building the pair list, so nothing
      ! below runs for a request that cannot complete.
      if (cx%res%nspin == 2 .and. collective) then
         status = TRC_ERR_UNSUPPORTED
         cx%message = "trc_run_rimp2: unrestricted RI-MP2 runs on one rank only this round "// &
                      "-- the restricted ring distributes one block of B and lets it meet "// &
                      "itself, which does not generalise cleanly to the aa/bb/ab blocks an "// &
                      "open-shell reference needs (see trc_urimp2_run's own header)"
         call comm%finalize()
         return
      end if
      ! One rank and a closed shell: accept the run and leave the pair
      ! energies until something needs them. An RI-MP2 gradient
      ! (trc_run_gradient next) computes them from its own amplitudes, so
      ! the 2.9 s energy step never runs (gly10/cc-pVDZ --df, V100: the
      ! gradient's own pair energies take 0.2 s); any
      ! reader (trc_energy, trc_rimp2_energy) runs it then (rimp2_settle),
      ! with the settings in force now -- every setter they depend on
      ! clears `rimp2_ok`. More than one rank stays eager: a reader is not
      ! a collective call, and the ring is.
      ! One correlated method owns trc_energy at a time: the later run wins, and only a run that got past every
      ! refusal above replaces the other's result.
      cx%ccsd_ok = .false.
      call drop_ccsd_amplitudes(cx)
      cx%rimp2_ok = .true.
      if (cx%res%nspin == 1 .and. .not. collective) then
         cx%rimp2_deferred = .true.
         status = TRC_OK
         return
      end if
      call rimp2_pair_energies(cx, comm, collective)
      cx%rimp2_deferred = .false.
      if (collective) call comm%finalize()
      status = TRC_OK
   end function trc_run_rimp2

   subroutine rccsd_refusal(cx, status)
      !! Why trc_run_rccsd cannot run on this context, in `cx%message` and
      !! `status`; TRC_OK (and the message untouched) when it can. Every
      !! request the method does not cover is named here, before any work.
      type(context_box), intent(inout) :: cx
      integer(c_int), intent(out) :: status
      type(comm_t) :: comm
      logical :: collective
      integer :: nfrozen, nranks

      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) then
         cx%message = "trc_run_rccsd: run the SCF first"
         return
      end if
      if (.not. cx%res%converged) then
         cx%message = "trc_run_rccsd: the SCF did not converge; coupled cluster needs a converged reference"
         return
      end if
      if (.not. cx%have_aux) then
         cx%message = "trc_run_rccsd: no auxiliary basis was set (trc_set_aux_json)"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      ! An open shell is always unrestricted here (trc_scf_driver's spin rule; there is no ROHF), so this cannot
      ! happen today; it keeps the open-shell solver from ever reading a second spin that is not there.
      if (cx%res%nspin /= 2 .and. cx%nalpha /= cx%nbeta) then
         cx%message = "trc_run_rccsd: an open-shell RI-CCSD needs an unrestricted (UHF) reference"
         return
      end if
      if (len_trim(cx%opts%functional) > 0) then
         cx%message = "trc_run_rccsd: RI-CCSD needs a Hartree-Fock reference; this one is Kohn-Sham ("// &
                      trim(cx%opts%functional)//")"
         return
      end if
      if (cx%ecp%has_ecp) then
         cx%message = "trc_run_rccsd: RI-CCSD does not support an effective core potential"
         return
      end if
      if (cx%res%n_lindep > 0) then
         cx%message = "trc_run_rccsd: canonical orthogonalisation dropped "//trim(itoa(cx%res%n_lindep))// &
                      " linearly dependent functions, and RI-CCSD needs every orbital of the basis; set a smaller "// &
                      "threshold (trc_set_lindep; --lindep or [basis] linear_dependence on the command line, 0 drops "// &
                      "none) or use a basis without the near-duplicate functions, then run the SCF again"
         return
      end if
      ! As RI-MP2: the amplitude equations divide by eps_i - eps_a, which are a ground state's only on an aufbau reference
      if (.not. reference_is_aufbau(cx)) then
         cx%message = "trc_run_rccsd: RI-CCSD needs an aufbau reference; this SCF holds a non-aufbau "// &
                      "occupation (kept by mom, or reached by gdm), whose orbital energy "// &
                      "denominators are not those of a ground state"
         return
      end if
      ! A status, not the DF kernels' own error stop (see trc_run_rimp2).
      if (maxval(cx%bb%b%sh_l) > DF_LMAX) then
         cx%message = "trc_run_rccsd: the orbital basis has l = "//trim(itoa(int(maxval(cx%bb%b%sh_l))))// &
                      ", above this build's density-fitting ceiling "//trim(itoa(DF_LMAX))//" (TERCO_DF_LMAX)"
         return
      end if
      if (maxval(cx%ab%b%sh_l) > DF_LMAX_AUX) then
         cx%message = "trc_run_rccsd: the auxiliary basis has l = "//trim(itoa(int(maxval(cx%ab%b%sh_l))))// &
                      ", above this build's density-fitting auxiliary ceiling "//trim(itoa(DF_LMAX_AUX))// &
                      " (TERCO_DF_LMAX_AUX)"
         return
      end if
      status = TRC_ERR_BADARG
      nfrozen = frozen_core_count(cx%cc_nfrozen, cx)
      if (nfrozen >= cx%nalpha) then
         cx%message = "trc_run_rccsd: every occupied orbital is frozen"
         return
      end if
      nranks = 1
      call trc_build_comm(cx%fcomm, comm, collective, status)
      if (status /= TRC_OK) return
      if (collective) then
         nranks = comm%size()
         call comm%finalize()
      end if
      status = TRC_OK
      if (cx%res%nspin == 2) then
         call uccsd_refusal(cx, nranks, status)
         return
      end if
      if (nranks > 1 .and. cx%cc_triples .and. (cx%cc_triples_routine == 1 .or. cx%cc_triples_routine == 2)) then
         ! The settings are the same on every rank, so every rank refuses together, before any work. Over ranks only
         ! the ijk, vtile and vblock routines share the (T) (trc_rccsd_triples, RANKS);
         ! triples_routine 0 (auto) picks ijk
         ! there, host build or not, so only an explicit reference or tiled choice is refused.
         status = TRC_ERR_UNSUPPORTED
         cx%message = "trc_run_rccsd: over "//trim(itoa(nranks))//" ranks the (T) runs only with the ijk, "// &
                      "vtile or vblock routine (trc_set_rccsd_algorithm triples_routine 0, 3, 4 or 5); the "// &
                      "reference (1) and the tiled routine (2) run on one rank"
      end if
   end subroutine rccsd_refusal

   subroutine uccsd_refusal(cx, nranks, status)
      !! The refusals of an unrestricted reference that the closed-shell run does not have, after the common ones of
      !! rccsd_refusal; TRC_OK when none applies. A frozen core larger than a spin's occupied count, or one that empties
      !! a spin while the other keeps two or more correlated electrons, is TRC_ERR_BADARG, as every occupied orbital
      !! frozen is (rccsd_refusal). Fewer than two correlated electrons in all is not refused: the run gives exactly
      !! zero (trc_uccsd_ints). A spin with no occupied orbital at all (triplet H2) is refused by the integrals' own
      !! check, whose message trc_run_rccsd passes on as TRC_ERR_UNSUPPORTED.
      type(context_box), intent(inout) :: cx
      integer, intent(in) :: nranks
      integer(c_int), intent(out) :: status
      integer :: nfrozen, act_a, act_b

      status = TRC_ERR_BADARG
      nfrozen = frozen_core_count(cx%cc_nfrozen, cx)
      if (nfrozen > min(cx%nalpha, cx%nbeta)) then
         cx%message = "trc_run_rccsd: the frozen core of "//trim(itoa(nfrozen))//" orbitals per spin is more than "// &
                      "the "//trim(itoa(min(cx%nalpha, cx%nbeta)))//" occupied orbitals of the "// &
                      trim(merge("beta ", "alpha", cx%nbeta <= cx%nalpha))//" spin"
         return
      end if
      act_a = cx%nalpha - nfrozen
      act_b = cx%nbeta - nfrozen
      if (nfrozen > 0 .and. min(act_a, act_b) == 0 .and. act_a + act_b >= 2) then
         cx%message = "trc_run_rccsd: the frozen core of "//trim(itoa(nfrozen))//" orbitals per spin leaves the "// &
                      trim(merge("beta ", "alpha", act_b == 0))//" spin without an active occupied orbital while "// &
                      "the other keeps "//trim(itoa(max(act_a, act_b)))//"; a spin without one is not supported yet "// &
                      "(freeze fewer orbitals)"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      if (nranks > 1) then
         cx%message = "trc_run_rccsd: the open-shell (unrestricted) RI-CCSD runs on one rank only; this context has "// &
                      trim(itoa(nranks))//" ranks (trc_set_comm)"
         return
      end if
      if (cx%cc_ladder /= 0) then
         cx%message = "trc_run_rccsd: the ladder forms of trc_set_rccsd_algorithm (1 assembled, 2 direct) are the "// &
                      "closed-shell ones; an unrestricted reference runs its own chunked ladder: set ladder 0 (auto)"
         return
      end if
      if (cx%cc_triples .and. cx%cc_triples_routine >= 2) then
         cx%message = "trc_run_rccsd: the (T) routines 2 (tiled), 3 (ijk), 4 (vtile) and 5 (vblock) of "// &
                      "trc_set_rccsd_algorithm are closed-shell ones; an unrestricted reference has the GEMM routine "// &
                      "(0, auto) and the host reference (1)"
         return
      end if
      ! The streamed and the node-shared (vv|P) are the closed-shell solver's: the open-shell one keeps no (vv|P) block
      ! for them to stream. Off (-1) and auto (0) are what it does anyway; only on (1) is refused.
      if (cx%cc_vv_stream == 1 .or. cx%cc_vv_shared == 1) then
         cx%message = "trc_run_rccsd: the streamed and the node-shared "// &
                      "(vv|P) (trc_set_rccsd_vv_stream, trc_set_rccsd_vv_shared: Fortran-only, not in the C ABI) are "// &
                      "closed-shell options; an unrestricted reference builds its own integrals: leave them "// &
                      "off or auto"
         return
      end if
      status = TRC_OK
   end subroutine uccsd_refusal

   subroutine rccsd_options(cx, opts, triples_opts)
      !! The driver's and the (T) step's options from the context's settings;
      !! a 0 setting leaves the driver's own default in place.
      type(context_box), intent(in) :: cx
      type(trc_rccsd_options_t), intent(out) :: opts
      type(trc_rccsd_triples_options_t), intent(out) :: triples_opts

      opts%nocc = cx%nalpha
      opts%nbeta = cx%nbeta
      opts%nfrozen = frozen_core_count(cx%cc_nfrozen, cx)
      opts%aux_block = cx%cc_aux_block
      opts%has_ecp = cx%ecp%has_ecp
      opts%verbose = cx%opts%verbose
      if (cx%cc_conv_energy > 0.0_dp) opts%conv_energy = cx%cc_conv_energy
      if (cx%cc_conv_amplitude > 0.0_dp) opts%conv_amplitude = cx%cc_conv_amplitude
      if (cx%cc_max_iterations > 0) opts%max_iterations = cx%cc_max_iterations
      if (cx%cc_diis_size > 0) opts%diis_size = cx%cc_diis_size
      opts%ladder%form = cx%cc_ladder
      opts%vv_stream = cx%cc_vv_stream
      opts%vv_shared = cx%cc_vv_shared
      opts%gather = cx%cc_gather
      triples_opts%verbose = cx%opts%verbose
      ! the virtual-tiled (T) decides itself where (vv|P) is read from (`rccsd_triples_finish`: a quarter of the free device
      ! memory maps it, else it streams), so the solve does not put it back; the stream forced on or off for the run is forced
      ! for the (T) too
      if (cx%cc_triples .and. (cx%cc_triples_routine == 4 .or. cx%cc_triples_routine == 5)) opts%remap_vv = .false.
      triples_opts%device%vv_stream = cx%cc_vv_stream
      if (cx%cc_triples_routine == 1) triples_opts%use_device = .false.
      if (cx%cc_triples_routine == 2) then
         triples_opts%use_device = .true.
         triples_opts%device_routine = RCCSD_TRIPLES_DEVICE_ABC
      end if
      if (cx%cc_triples_routine == 3) then
         triples_opts%use_device = .true.
         triples_opts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
      end if
      if (cx%cc_triples_routine == 4) then
         triples_opts%use_device = .true.
         triples_opts%device_routine = RCCSD_TRIPLES_DEVICE_VTILE
      end if
      if (cx%cc_triples_routine == 5) then
         triples_opts%use_device = .true.
         triples_opts%device_routine = RCCSD_TRIPLES_DEVICE_VBLOCK
      end if
      ! A positive budget never rounds to 0 bytes, which would mean the routine's default budget.
      if (cx%cc_triples_mib > 0.0_dp) then
         triples_opts%device%budget_bytes = max(1_int64, int(cx%cc_triples_mib*1048576.0_dp, int64))
      end if
   end subroutine rccsd_options

   subroutine rccsd_budget_warning(cx, triples_opts)
      !! Before the iterations: an explicit (T) budget that cannot hold one triple of the routine that will run. The
      !! contract stays (the CCSD runs, the (T) refuses after it and the converged CCSD is readable), so this only says
      !! so early. The per-triple bytes are the routines' own functions; the default budgets are not tested here (the
      !! ijk one never refuses, the tiled one is documented). The reference routine has no budget.
      type(context_box), intent(in) :: cx
      type(trc_rccsd_triples_options_t), intent(in) :: triples_opts
      integer(int64) :: per_triple, budget
      integer :: no, nv
      character(len=:), allocatable :: routine, msg

      budget = triples_opts%device%budget_bytes
      if (budget <= 0 .or. .not. triples_opts%use_device) return
      ! the virtual-tiled routine's plan depends on the tile width and the auxiliary count: its own refusal says it
      if (triples_opts%device_routine == RCCSD_TRIPLES_DEVICE_VTILE .or. &
          triples_opts%device_routine == RCCSD_TRIPLES_DEVICE_VBLOCK) return
      no = cx%nalpha - frozen_core_count(cx%cc_nfrozen, cx)
      nv = size(cx%res%eps, 1) - cx%nalpha
      if (triples_opts%device_routine == RCCSD_TRIPLES_DEVICE_IJK) then
         per_triple = rccsd_triples_ijk_triple_bytes(nv)
         routine = "ijk"
      else
         per_triple = rccsd_triples_dev_triple_bytes(no)
         routine = "tiled"
      end if
      if (budget < per_triple) then
         msg = "trc_run_rccsd: the (T) budget of "//to_string(budget)//" bytes does not hold one triple of the "// &
               routine//" routine ("//to_string(per_triple)//" bytes); the RI-CCSD will run and (T) will be refused "// &
               "after it converges. Raise the budget to at least "//to_string(per_triple)//" bytes or choose another routine"
         call global_logger%warning(msg)
      end if
   end subroutine rccsd_budget_warning

   subroutine rccsd_execute(cx, status)
      !! The solve and, for a converged CCSD that asked for it, (T), on a
      !! context rccsd_refusal accepted. The integrals and amplitudes the
      !! solver leaves behind are released on every path out. A (T) that fails
      !! after a converged CCSD returns the (T) status and message and keeps the
      !! CCSD result (`has_triples` false), so the CCSD energy is not lost.
      type(context_box), intent(inout) :: cx
      integer(c_int), intent(out) :: status
      type(trc_pairlist_t) :: pl
      type(trc_rccsd_options_t) :: opts
      type(trc_rccsd_triples_options_t) :: triples_opts
      type(trc_rccsd_state_t) :: state
      type(error_t) :: err
      type(comm_t) :: comm
      logical :: collective

      call rccsd_options(cx, opts, triples_opts)
      ! The context's communicator, as RI-MP2 takes it (trc_build_comm: collective, binds this rank's device). A
      ! failure here is the same on every rank (the same handle), so each returns without a collective call begun.
      call trc_build_comm(cx%fcomm, comm, collective, status)
      if (status /= TRC_OK) then
         cx%message = "trc_run_rccsd: the communicator of trc_set_comm could not be used"
         return
      end if
      if (collective) then
         opts%comm = comm
         opts%has_comm = .true.
         triples_opts%comm = comm
         triples_opts%has_comm = .true.
         if (comm%size() > 1 .and. cx%cc_triples_routine == 0) then
            ! auto over ranks: the occupied-driven routine, which runs on the host too in a host build
            triples_opts%use_device = .true.
            triples_opts%device_routine = RCCSD_TRIPLES_DEVICE_IJK
         end if
      end if
      if (cx%cc_triples .and. (.not. collective .or. comm%rank() == 0)) call rccsd_budget_warning(cx, triples_opts)
      ! The SCF's four-centre kernels leave CUDA local memory reserved for their largest stack frame (about 9 GiB
      ! on a V100, see trc_release_local_mem_reservation), and nothing below launches a four-centre kernel: the
      ! integrals are the density-fitting ones, whose frames fit the reduced limit. Giving it back before the
      ! solver allocates leaves that memory to the amplitudes and the integrals. Reading the code is the evidence:
      ! the --df path makes the same call for the same reason and a later trc_run_scf grows the limit again on
      ! its own first four-centre launch, after state%release() has returned the memory. A no-op on the host.
      call trc_release_local_mem_reservation()
      ! The SCF's density-fitting object (B packed, the K blocks and their workspace) is not read by anything
      ! below: the solver fits its own (ij|P), (ia|P), (ab|P) over `cx%ab`. Kept, it is device memory the
      ! amplitudes cannot have -- 16 GB at (H2O)6 aug-cc-pVQZ, which with it resident refuses the W scratch.
      ! Clearing `df_fit_ok` makes a later trc_run_scf fit again, as a new basis or molecule already does.
      if (cx%df_fit_ok) call cx%dfjk%release()
      cx%df_fit_ok = .false.
      call pl%build(cx%bb%b, cx%opts%eri_thresh)
      call pl%to_device()
      ! cx%res%cmo/eps are at the SCF's own space, the spherical count for a
      ! spherical basis, which is the space the driver takes.
      call trc_rccsd_solve(cx%bb%b, cx%ab%b, pl, cx%res%cmo(:, :, 1), cx%res%eps(:, 1), opts, cx%la, state)
      call pl%release()
      cx%ccsd = state%result
      if (state%result%refused) then
         cx%message = trim(state%result%message)
         status = TRC_ERR_UNSUPPORTED
         call state%release()
         if (collective) call comm%finalize()
         return
      end if
      cx%ccsd_ok = .true.
      ! One correlated method owns trc_energy at a time: the later run wins, here as in trc_run_rimp2.
      cx%rimp2_ok = .false.
      cx%message = trim(state%result%message)
      status = TRC_OK
      if (.not. state%result%converged) then
         status = TRC_ERR_NOCONV
         call state%release()
         if (collective) call comm%finalize()
         return
      end if
      ! For a gradient that can follow (one rank, a reference it takes): trc_run_gradient starts from these.
      ! The copy is o^2 v^2 doubles and the caller may want only the energy: when the host cannot hold it, keep
      ! none (stat=), and trc_run_gradient then says the amplitudes are not held.
      if (.not. allocated(state%rank_seconds) .and. len(rccsd_gradient_settings_refusal(cx)) == 0) then
         call keep_ccsd_amplitudes(cx, state%amps%t1, state%amps%t2)
      end if
      if (cx%cc_triples) then
         ! a solve that left the amplitudes as the ranks' slabs (the whole t2 could not be gathered): only the vblock routine
         ! reads them, from the node's amplitude store, so `auto` takes it; an explicit other routine is refused with the reason
         if (collective .and. cx%cc_triples_routine == 0 .and. state%result%slabs_only) then
            triples_opts%use_device = .true.
            triples_opts%device_routine = RCCSD_TRIPLES_DEVICE_VBLOCK
         end if
         call rccsd_triples_finish(state, err, triples_opts)
         if (err%has_error()) then
            cx%message = "trc_run_rccsd: (T) failed: "//err%get_message()
            status = TRC_ERR_UNSUPPORTED
         else
            cx%ccsd = state%result
         end if
      end if
      call state%release()
      if (collective) call comm%finalize()
   end subroutine rccsd_execute

   subroutine uccsd_options(cx, bopts, opts, triples_opts)
      !! The unrestricted integrals', solver's and (T)'s options from the context's settings (rccsd_options' rules: a 0
      !! setting keeps the solver's default). The (T) routine: 0 (auto) the GEMM routine, 1 the host reference
      !! (uccsd_refusal has refused 2 to 5); a budget is the GEMM routine's tile.
      type(context_box), intent(in) :: cx
      type(trc_uccsd_ints_options_t), intent(out) :: bopts
      type(trc_uccsd_options_t), intent(out) :: opts
      type(trc_uccsd_triples_options_t), intent(out) :: triples_opts

      bopts%nalpha = cx%nalpha
      bopts%nbeta = cx%nbeta
      bopts%nfrozen = frozen_core_count(cx%cc_nfrozen, cx)
      bopts%aux_block = cx%cc_aux_block
      bopts%has_ecp = cx%ecp%has_ecp
      opts%verbose = cx%opts%verbose
      if (cx%cc_conv_energy > 0.0_dp) opts%conv_energy = cx%cc_conv_energy
      if (cx%cc_conv_amplitude > 0.0_dp) opts%conv_amplitude = cx%cc_conv_amplitude
      if (cx%cc_max_iterations > 0) opts%max_iterations = cx%cc_max_iterations
      if (cx%cc_diis_size > 0) opts%diis_size = cx%cc_diis_size
      triples_opts%verbose = cx%opts%verbose
      ! 0 keeps trc_uccsd_triples' default, the GEMM routine of trc_uccsd_triples_dev in every build
      if (cx%cc_triples_routine == 1) triples_opts%use_device = .false.
      ! A positive budget never rounds to 0 bytes, which would mean the routine's default budget.
      if (cx%cc_triples_mib > 0.0_dp) then
         triples_opts%device%budget_bytes = max(1_int64, int(cx%cc_triples_mib*1048576.0_dp, int64))
      end if
   end subroutine uccsd_options

   subroutine uccsd_store(cx, res, e_mp2_spin)
      !! An unrestricted run's result into the context: the numbers both kinds of run have into `cx%ccsd` (the alpha
      !! spaces as its `no` and `nv`), the rest into the open-shell fields
      type(context_box), intent(inout) :: cx
      type(trc_uccsd_result_t), intent(in) :: res
      real(dp), intent(in) :: e_mp2_spin(3)

      cx%ccsd = trc_rccsd_result_t()
      cx%ccsd%converged = res%converged
      cx%ccsd%refused = res%refused
      cx%ccsd%finite = res%finite
      cx%ccsd%iterations = res%iterations
      cx%ccsd%no = res%noa
      cx%ccsd%nv = res%nva
      cx%ccsd%naux = res%naux
      cx%ccsd%nfrozen = res%nfrozen
      cx%ccsd%diis_restarts = res%diis_restarts
      cx%ccsd%e_mp2 = res%e_mp2
      cx%ccsd%e_ccsd = res%e_ccsd
      cx%ccsd%e_singles = res%e_singles
      cx%ccsd%e_doubles = res%e_doubles
      cx%ccsd%de = res%de
      cx%ccsd%step_max = res%step_max
      cx%ccsd%step_norm2 = res%step_norm2
      cx%ccsd%t1_diagnostic = res%t1_diagnostic
      cx%ccsd%message = res%message
      cx%ccsd_open = .true.
      cx%ccsd_mp2_spin = e_mp2_spin
      cx%ccsd_t_spin = 0.0_dp
      cx%ccsd_spaces = [res%noa, res%nob, res%nva, res%nvb]
   end subroutine uccsd_store

   subroutine uccsd_budget_warning(cx, triples_opts)
      !! rccsd_budget_warning for an unrestricted reference: an explicit (T) budget below one triple of the GEMM routine
      !! (trc_uccsd_triples' uccsd_triples_triple_bytes) is said before the iterations; the contract is the same (the
      !! CCSD runs, the (T) refuses after it). The reference routine has no budget.
      type(context_box), intent(in) :: cx
      type(trc_uccsd_triples_options_t), intent(in) :: triples_opts
      integer(int64) :: per_triple, budget
      integer :: nfrozen, nmo

      budget = triples_opts%device%budget_bytes
      if (budget <= 0 .or. .not. triples_opts%use_device) return
      nfrozen = frozen_core_count(cx%cc_nfrozen, cx)
      nmo = size(cx%res%eps, 1)
      per_triple = uccsd_triples_triple_bytes(cx%nalpha - nfrozen, nmo - cx%nalpha, cx%nbeta - nfrozen, nmo - cx%nbeta)
      if (per_triple > 0 .and. budget < per_triple) then
         call global_logger%warning("trc_run_rccsd: the (T) budget of "//to_string(budget)//" bytes does not hold "// &
                                    "one triple of the open-shell GEMM routine ("//to_string(per_triple)// &
                                    " bytes); the RI-CCSD will run and (T) will be refused after it converges. Raise "// &
                                    "the budget to at least "//to_string(per_triple)//" bytes")
      end if
   end subroutine uccsd_budget_warning

   subroutine uccsd_execute(cx, status)
      !! rccsd_execute for an unrestricted reference (cx%res%nspin == 2), on one rank: the fitted integrals of both
      !! spins (trc_uccsd_ints), the iterations (trc_uccsd_solve) and, for a converged CCSD that asked for it, (T)
      !! (trc_uccsd_triples). The same contract: a refusal of the integrals or the solver is TRC_ERR_UNSUPPORTED with
      !! its message, a CCSD that did not converge TRC_ERR_NOCONV without (T), a (T) that fails after a converged
      !! CCSD the (T) status with the CCSD kept. Integrals and amplitudes are released on every path out.
      type(context_box), intent(inout) :: cx
      integer(c_int), intent(out) :: status
      type(trc_pairlist_t) :: pl
      type(trc_uccsd_ints_t) :: ints
      type(trc_uccsd_ints_options_t) :: bopts
      type(trc_uccsd_options_t) :: opts
      type(trc_uccsd_triples_options_t) :: triples_opts
      type(trc_uccsd_state_t) :: state
      type(error_t) :: err
      real(dp) :: e_t, e_aa, e_bb, e_ab, seconds
      real(dp) :: e_case(UCCSD_T_NCASE)

      call uccsd_options(cx, bopts, opts, triples_opts)
      ! No trc_build_comm here, unlike rccsd_execute: for a context with a communicator that call duplicates it and
      ! binds this rank's device by its node-local rank, and rccsd_refusal has just made it (and freed the duplicate)
      ! on this same handle; without one it does nothing. uccsd_refusal accepts one rank only, so the binding stands
      ! and nothing below needs the communicator (no collective call).
      if (cx%cc_triples) call uccsd_budget_warning(cx, triples_opts)
      ! As rccsd_execute, for the same reasons: the four-centre kernels' local-memory reservation and the SCF's
      ! density fitting are given back before the integrals and the amplitudes are allocated.
      call trc_release_local_mem_reservation()
      if (cx%df_fit_ok) call cx%dfjk%release()
      cx%df_fit_ok = .false.
      call pl%build(cx%bb%b, cx%opts%eri_thresh)
      call pl%to_device()
      ! cx%res%cmo/eps are (nmo, nmo, 2) and (nmo, 2) at the SCF's own space, alpha then beta: the layout the
      ! integrals take.
      call ints%build(cx%bb%b, cx%ab%b, pl, cx%res%cmo, cx%res%eps, cx%la, bopts)
      call pl%release()
      if (ints%status%has_error()) then
         cx%message = "trc_run_rccsd: "//ints%status%get_message()
         status = TRC_ERR_UNSUPPORTED
         call ints%release()
         return
      end if
      call ints%mp2_energy(e_aa, e_bb, e_ab)
      call trc_uccsd_solve(ints, opts, cx%la, state)
      if (state%result%refused) then
         cx%message = trim(state%result%message)
         status = TRC_ERR_UNSUPPORTED
         call state%release()
         call ints%release()
         return
      end if
      call uccsd_store(cx, state%result, [e_aa, e_bb, e_ab])
      cx%ccsd_ok = .true.
      ! One correlated method owns trc_energy at a time: the later run wins, here as in trc_run_rimp2.
      cx%rimp2_ok = .false.
      cx%message = trim(state%result%message)
      status = TRC_OK
      if (.not. state%result%converged) then
         status = TRC_ERR_NOCONV
      else if (cx%cc_triples) then
         call uccsd_triples_run(ints, state%amps, e_t, err, triples_opts, e_case=e_case, seconds=seconds)
         if (err%has_error()) then
            cx%message = "trc_run_rccsd: (T) failed: "//err%get_message()
            status = TRC_ERR_UNSUPPORTED
         else
            cx%ccsd%has_triples = .true.
            cx%ccsd%e_t = e_t
            cx%ccsd%e_ccsd_t = cx%ccsd%e_ccsd + e_t
            cx%ccsd%seconds_triples = seconds
            cx%ccsd_t_spin = e_case
         end if
      end if
      call state%release()
      call ints%release()
   end subroutine uccsd_execute

   function trc_run_rccsd(handle) result(status) bind(c, name="trc_run_rccsd")
      !! RI-CCSD, and (T) when trc_set_rccsd asked for it, on the converged
      !! Hartree-Fock reference in the context, with the auxiliary basis
      !! trc_set_aux_json set. A restricted (RHF) reference runs the
      !! closed-shell solver, whose equations are those of the DF-CCSD and (T)
      !! of PySCF's rccsd/ccsd_t. An unrestricted (UHF) one, open-shell or a
      !! closed shell forced unrestricted (trc_set_unrestricted), runs the
      !! open-shell solver (PySCF's uccsd/uccsd_t, canonical UHF orbitals), on
      !! one rank; trc_rccsd_spin_energies and trc_rccsd_spin_dimensions give its
      !! spin parts and spaces (ABI 1.40: refused before).
      !!
      !! Refused, with TRC_ERR_STATE: no SCF has run, it did not converge, or
      !! no auxiliary basis was set. Refused, with TRC_ERR_UNSUPPORTED, each
      !! with its reason in trc_message: a Kohn-Sham reference, an effective core potential, linearly
      !! dependent functions dropped (the message names trc_set_lindep), a
      !! non-aufbau reference (an occupation kept by mom or reached by gdm, as
      !! for trc_run_rimp2), the (T) routine over several ranks (above), a basis
      !! above this build's density-fitting ceilings (TERCO_DF_LMAX,
      !! TERCO_DF_LMAX_AUX). A frozen core that leaves no
      !! occupied orbital is TRC_ERR_BADARG. A continuum solvent is not
      !! refused, as for RI-MP2: the correlation is computed on the orbitals of
      !! the solvated SCF without a solvent response of its own. For an
      !! unrestricted reference also TRC_ERR_UNSUPPORTED: more than one rank,
      !! the closed-shell ladder forms (trc_set_rccsd_algorithm ladder 1 or 2),
      !! the closed-shell (T) routines (triples_routine 2 to 5, with (T)), the streamed or node-shared
      !! (vv|P) set on (the Fortran-only trc_set_rccsd_vv_stream / trc_set_rccsd_vv_shared), a
      !! spin with no occupied orbital at all while the other has two or more
      !! (triplet H2; the integrals' message, passed on), and the open-shell
      !! solver's own refusals (device memory, with the sizes); and
      !! TRC_ERR_BADARG for a frozen core larger than either spin's occupied
      !! count or one that leaves a spin without an active occupied orbital
      !! while the other keeps two or more. Fewer than two correlated electrons
      !! in all (the H atom; Li or Na with its core frozen) is not refused: the
      !! run succeeds at once with every correlation energy exactly 0 (MP2,
      !! CCSD and (T)), converged with 0 iterations, and says so in the log.
      !!
      !! RI-MP2 and RI-CCSD share trc_energy, and the later run wins: a
      !! successful trc_run_rccsd drops a stored RI-MP2 result, and
      !! trc_run_rimp2 drops a stored RI-CCSD one. A refused run leaves the
      !! other method's result alone; it drops its own method's earlier one
      !! (as trc_run_rimp2 does), the result being that of the call just made.
      !!
      !! TRC_ERR_NOCONV when the iteration does not converge; the last
      !! energies are then in trc_rccsd_energy (converged = 0), (T) is not run
      !! and trc_energy is the SCF energy. When the CCSD converged but (T)
      !! failed (for example for device memory), the return is the (T) status
      !! (TRC_ERR_UNSUPPORTED) with its message; trc_rccsd_energy still gives
      !! the converged CCSD with has_triples = 0, and trc_energy is the CCSD
      !! total. Device memory, with o active occupied orbitals, v virtual
      !! orbitals, naux auxiliary functions and diis the DIIS size: the
      !! iterations hold 14.8 o^2 v^2 + (o^2 + o v + v^2) naux + 2 diis (o v +
      !! o^2 v^2) doubles plus about 1.2 GB of ladder scratch (the coefficient
      !! 14.8 was fitted before the dense (ia|bc) block of o v^3 doubles was
      !! removed and has not been re-derived since, so it may be off by an
      !! unknown amount). (T) adds, by routine: the ijk one (the default in a
      !! device build and over ranks) 2 o^2 v^2 + 2 o^3 v doubles, its tile of
      !! trc_set_rccsd_algorithm (2 GiB by default) and a cache of integral
      !! slices sized from the free device memory (16 GiB on a host); the
      !! tiled one 2 o^2 v^2 + o^3 v doubles, its tile (1 GiB by default) and
      !! a dense (ia|bc) copy of o v^3 doubles built on entry. docs/sphinx/cli.md has the details
      !! worked out. Over ranks (trc_set_comm, one rank per device, every rank
      !! calls this together): the integrals are built on every rank, the CCSD
      !! iterations run on the first and its result and amplitudes reach the
      !! others, and the (T) is shared (the ijk, vtile and vblock routines
      !! share it, and triples_routine 0 picks ijk over several ranks; 1 (reference) or 2 (tiled) is
      !! TRC_ERR_UNSUPPORTED there). Every rank returns the same status and
      !! energies. After a converged closed-shell run trc_run_gradient is the
      !! RI-CCSD gradient, or the RI-CCSD(T) one with (T) (its own header: only for the
      !! references it takes), and trc_run_hessian and trc_run_polarizability
      !! refuse; after an open-shell run all three refuse. When the gradient
      !! can follow, the converged amplitudes (o v + o^2 v^2 doubles) stay in
      !! host memory until the result is dropped. The device memory of the
      !! open-shell solver and of its (T) is set out in trc_uccsd_driver's and
      !! trc_uccsd_triples_dev's headers.
      !!
      !! On a handle with trc_set_df the call releases the SCF's density fit
      !! before the solve, converged or not (the solver fits its own integrals
      !! and the amplitudes need that device memory: 16 GB at (H2O)6
      !! aug-cc-pVQZ). Until trc_run_scf runs again, which fits anew,
      !! trc_run_tddft returns TRC_ERR_STATE, and trc_run_rimp2 fits its own
      !! integrals where it would have reused the SCF's (the same energy). The
      !! RI-CCSD gradient does not use the fit; where no RI-CCSD result is held
      !! (the run did not converge), a trc_run_gradient that needs the fit
      !! returns TRC_ERR_STATE until then.
      type(c_ptr), value :: handle
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      ! As RI-MP2: the symmetric SCF's orbitals are in its standard frame, which this path does not use
      if (symmetry_wanted(cx)) then
         if (sym_lenient(cx)) then
            call sym_to_c1(handle, cx, "RI-CCSD", .true.)
         else
            cx%message = "trc_run_rccsd: symmetry is not supported with RI-CCSD yet; use symmetry = off"
            status = TRC_ERR_UNSUPPORTED
            return
         end if
      end if
      cx%ccsd_ok = .false.
      call drop_ccsd_amplitudes(cx)
      cx%tddft_ok = .false.
      cx%grad_ok = .false.
      cx%ccsd_open = .false.
      call rccsd_refusal(cx, status)
      if (status /= TRC_OK) return
      if (cx%res%nspin == 2) then
         call uccsd_execute(cx, status)
      else
         call rccsd_execute(cx, status)
      end if
   end function trc_run_rccsd

   function trc_rccsd_energy(handle, e_mp2, e_ccsd, e_t, t1_diagnostic, iterations, converged, has_triples) &
      result(status) bind(c, name="trc_rccsd_energy")
      !! The last trc_run_rccsd, converged or not. All energies are
      !! CORRELATION energies in Hartree: `e_mp2` the RI-MP2 correlation of the
      !! same reference and frozen core, `e_ccsd` the RI-CCSD one (the last
      !! iterate when `converged` is 0), `e_t` the (T) correction (0 unless
      !! `has_triples` is 1). Add trc_energy's SCF part for totals: after a
      !! converged run trc_energy is already the CCSD (or CCSD(T)) total.
      !! `t1_diagnostic` is sqrt(|t1|^2 / (2 o)) (for an unrestricted reference
      !! sqrt((|t1a|^2 + |t1b|^2) / (2 (oa + ob))), the closed-shell one when the
      !! spins are equal); `iterations` the CCSD
      !! iterations run. TRC_ERR_STATE when no run has left a result.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: e_mp2, e_ccsd, e_t, t1_diagnostic
      integer(c_int), intent(out) :: iterations, converged, has_triples
      integer(c_int) :: status
      type(context_box), pointer :: cx
      e_mp2 = 0.0_c_double
      e_ccsd = 0.0_c_double
      e_t = 0.0_c_double
      t1_diagnostic = 0.0_c_double
      iterations = 0
      converged = 0
      has_triples = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%ccsd_ok) return
      e_mp2 = real(cx%ccsd%e_mp2, c_double)
      e_ccsd = real(cx%ccsd%e_ccsd, c_double)
      t1_diagnostic = real(cx%ccsd%t1_diagnostic, c_double)
      iterations = int(cx%ccsd%iterations, c_int)
      converged = merge(1_c_int, 0_c_int, cx%ccsd%converged)
      if (cx%ccsd%has_triples) then
         has_triples = 1_c_int
         e_t = real(cx%ccsd%e_t, c_double)
      end if
      status = TRC_OK
   end function trc_rccsd_energy

   function trc_rccsd_energy_parts(handle, e_singles, e_doubles) result(status) &
      bind(c, name="trc_rccsd_energy_parts")
      !! The RI-CCSD correlation energy of the last trc_run_rccsd, converged or
      !! not, as the two parts of the energy functional, in Hartree. With
      !! L(i,a,j,b) = 2 (ia|jb) - (ib|ja) over the correlated occupied and the
      !! virtual orbitals, `e_doubles` is sum L t2(i,j,a,b), what t2 alone
      !! gives, and `e_singles` is sum L t1(i,a) t1(j,b), the t1 t1 part. Their
      !! sum is trc_rccsd_energy's `e_ccsd`. There is no f_ov t1 term: the
      !! reference is canonical Hartree-Fock. (T) is not in either;
      !! trc_rccsd_energy reports it. For an unrestricted reference the two are
      !! the t2 and the t1 t1 parts of the spin-orbital functional, summed over
      !! the spin blocks (trc_uccsd_inter). TRC_ERR_STATE when no run has left a
      !! result. (ABI 1.29.)
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: e_singles, e_doubles
      integer(c_int) :: status
      type(context_box), pointer :: cx
      e_singles = 0.0_c_double
      e_doubles = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%ccsd_ok) return
      e_singles = real(cx%ccsd%e_singles, c_double)
      e_doubles = real(cx%ccsd%e_doubles, c_double)
      status = TRC_OK
   end function trc_rccsd_energy_parts

   function trc_rccsd_dimensions(handle, nfrozen, nactive_occ, nvirtual, naux) result(status) &
      bind(c, name="trc_rccsd_dimensions")
      !! The orbital spaces of the last trc_run_rccsd, converged or not:
      !! `nfrozen` the frozen core orbitals actually used (the elements' own
      !! count when trc_set_rccsd asked for -1), `nactive_occ` the correlated
      !! occupied orbitals, `nvirtual` the virtual orbitals and `naux` the
      !! auxiliary functions. After an unrestricted run `nfrozen` is per spin and
      !! `nactive_occ` and `nvirtual` are the ALPHA spaces
      !! (trc_rccsd_spin_dimensions has both). TRC_ERR_STATE when no run has left a result.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nfrozen, nactive_occ, nvirtual, naux
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nfrozen = 0
      nactive_occ = 0
      nvirtual = 0
      naux = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%ccsd_ok) return
      nfrozen = int(cx%ccsd%nfrozen, c_int)
      nactive_occ = int(cx%ccsd%no, c_int)
      nvirtual = int(cx%ccsd%nv, c_int)
      naux = int(cx%ccsd%naux, c_int)
      status = TRC_OK
   end function trc_rccsd_dimensions

   ! TODO(JORGE): fix: 9 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   function trc_rccsd_spin_energies(handle, open_shell, e_mp2_aa, e_mp2_bb, e_mp2_ab, e_t_aaa, e_t_bbb, e_t_aab, &
                                    e_t_abb) result(status) bind(c, name="trc_rccsd_spin_energies")
      !! The spin parts of the last trc_run_rccsd, converged or not, in Hartree. `open_shell` is 1 when the run took
      !! the unrestricted solver (a UHF reference), 0 for the closed-shell one, whose parts are all reported as 0.
      !! `e_mp2_aa`, `e_mp2_bb` and `e_mp2_ab` are the alpha-alpha, beta-beta and alpha-beta parts of the RI-MP2
      !! correlation energy (their sum is trc_rccsd_energy's `e_mp2`); `e_t_aaa`, `e_t_bbb`, `e_t_aab` and `e_t_abb`
      !! the four spin cases of (T), each with the 1/4 of its sum already in it (their sum is `e_t`; all 0 unless
      !! trc_rccsd_energy reports `has_triples` 1). TRC_ERR_STATE when no run has left a result. (ABI 1.40.)
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: open_shell
      real(c_double), intent(out) :: e_mp2_aa, e_mp2_bb, e_mp2_ab, e_t_aaa, e_t_bbb, e_t_aab, e_t_abb
      integer(c_int) :: status
      type(context_box), pointer :: cx
      open_shell = 0
      e_mp2_aa = 0.0_c_double
      e_mp2_bb = 0.0_c_double
      e_mp2_ab = 0.0_c_double
      e_t_aaa = 0.0_c_double
      e_t_bbb = 0.0_c_double
      e_t_aab = 0.0_c_double
      e_t_abb = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%ccsd_ok) return
      status = TRC_OK
      if (.not. cx%ccsd_open) return
      open_shell = 1
      e_mp2_aa = real(cx%ccsd_mp2_spin(1), c_double)
      e_mp2_bb = real(cx%ccsd_mp2_spin(2), c_double)
      e_mp2_ab = real(cx%ccsd_mp2_spin(3), c_double)
      if (.not. cx%ccsd%has_triples) return
      e_t_aaa = real(cx%ccsd_t_spin(1), c_double)
      e_t_bbb = real(cx%ccsd_t_spin(2), c_double)
      e_t_aab = real(cx%ccsd_t_spin(3), c_double)
      e_t_abb = real(cx%ccsd_t_spin(4), c_double)
   end function trc_rccsd_spin_energies

   function trc_rccsd_spin_dimensions(handle, nactive_occ_alpha, nactive_occ_beta, nvirtual_alpha, nvirtual_beta) &
      result(status) bind(c, name="trc_rccsd_spin_dimensions")
      !! The orbital spaces of each spin of the last trc_run_rccsd, converged or not: the correlated occupied and the
      !! virtual orbitals of the alpha and of the beta spin (the frozen core, the same count in each spin, and the
      !! auxiliary functions are trc_rccsd_dimensions'). A closed-shell run reports its spaces for both spins.
      !! TRC_ERR_STATE when no run has left a result. (ABI 1.40.)
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nactive_occ_alpha, nactive_occ_beta, nvirtual_alpha, nvirtual_beta
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nactive_occ_alpha = 0
      nactive_occ_beta = 0
      nvirtual_alpha = 0
      nvirtual_beta = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%ccsd_ok) return
      if (cx%ccsd_open) then
         nactive_occ_alpha = int(cx%ccsd_spaces(1), c_int)
         nactive_occ_beta = int(cx%ccsd_spaces(2), c_int)
         nvirtual_alpha = int(cx%ccsd_spaces(3), c_int)
         nvirtual_beta = int(cx%ccsd_spaces(4), c_int)
      else
         nactive_occ_alpha = int(cx%ccsd%no, c_int)
         nactive_occ_beta = int(cx%ccsd%no, c_int)
         nvirtual_alpha = int(cx%ccsd%nv, c_int)
         nvirtual_beta = int(cx%ccsd%nv, c_int)
      end if
      status = TRC_OK
   end function trc_rccsd_spin_dimensions

   logical function ccsd_energy_held(cx) result(held)
      !! True when trc_energy includes an RI-CCSD result: a stored one that converged. After one that did not,
      !! trc_energy is the SCF energy and an SCF gradient or response is legitimate.
      type(context_box), intent(in) :: cx
      held = .false.
      if (.not. cx%ccsd_ok) return
      held = cx%ccsd%converged
   end function ccsd_energy_held

   function ccsd_method_name(cx) result(name)
      !! "RI-CCSD(T)" or "RI-CCSD", as the stored result was computed
      type(context_box), intent(in) :: cx
      character(len=:), allocatable :: name
      if (cx%ccsd%has_triples) then
         name = "RI-CCSD(T)"
      else
         name = "RI-CCSD"
      end if
   end function ccsd_method_name

   subroutine rimp2_settle(cx)
      !! Run the RI-MP2 energy trc_run_rimp2 deferred, if it did and
      !! nothing has computed it since (one rank: trc_run_rimp2's own rule).
      type(context_box), intent(inout) :: cx
      type(comm_t) :: comm
      if (.not. (cx%rimp2_ok .and. cx%rimp2_deferred)) return
      call rimp2_pair_energies(cx, comm, .false.)
      cx%rimp2_deferred = .false.
   end subroutine rimp2_settle

   subroutine rimp2_pair_energies(cx, comm, collective)
      !! cx%e_os and cx%e_ss: trc_rimp2_run/trc_urimp2_run on the context's
      !! converged SCF, over `comm` when `collective` (restricted only;
      !! trc_run_rimp2 has checked everything else).
      type(context_box), intent(inout) :: cx
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: collective
      type(trc_pairlist_t) :: pl
      type(trc_rimp2_result_t) :: res
      type(trc_rimp2_options_t) :: rimp2_opts
      real(dp), allocatable :: cmo_a(:, :), eps_a(:), cmo_ab(:, :, :), eps_ab(:, :)
      integer :: nc
      ! `cx%res%cmo`/`eps` are at the SCF's own space (`scf_space_nao`:
      ! `nao_sph` when `cx%bb%b%spherical`, the Cartesian `nao` otherwise)
      ! -- `trc_rimp2_run`/`trc_urimp2_run` themselves stay Cartesian-
      ! interface, so a spherical orbital basis is folded here, once, the
      ! same fold-and-pad `rimp2_driver_mo_to_cart` is for (see its own header).
      ! A Cartesian basis copies straight through (nc == the SCF's own
      ! space already).
      nc = cx%bb%b%nao
      rimp2_opts%nfrozen = frozen_core_count(cx%nfrozen, cx)
      rimp2_opts%aux_block = cx%aux_block
      if (rimp2_opts%aux_block <= 0) rimp2_opts%aux_block = cx%ab%b%nao
      rimp2_opts%verbose = cx%opts%verbose
      if (cx%res%nspin == 2) then
         allocate (cmo_ab(nc, nc, 2), eps_ab(nc, 2))
      else
         allocate (cmo_a(nc, nc), eps_a(nc))
      end if
      if (cx%bb%b%spherical) then
         if (cx%res%nspin == 2) then
            call rimp2_driver_mo_to_cart(cx%bb%b, cx%res%cmo(:, :, 1), cx%res%eps(:, 1), cmo_ab(:, :, 1), eps_ab(:, 1))
            call rimp2_driver_mo_to_cart(cx%bb%b, cx%res%cmo(:, :, 2), cx%res%eps(:, 2), cmo_ab(:, :, 2), eps_ab(:, 2))
         else
            call rimp2_driver_mo_to_cart(cx%bb%b, cx%res%cmo(:, :, 1), cx%res%eps(:, 1), cmo_a, eps_a)
         end if
      else
         if (cx%res%nspin == 2) then
            cmo_ab(:, :, 1) = cx%res%cmo(:, :, 1)
            cmo_ab(:, :, 2) = cx%res%cmo(:, :, 2)
            eps_ab(:, 1) = cx%res%eps(:, 1)
            eps_ab(:, 2) = cx%res%eps(:, 2)
         else
            cmo_a = cx%res%cmo(:, :, 1)
            eps_a = cx%res%eps(:, 1)
         end if
      end if
      call pl%build(cx%bb%b, cx%opts%eri_thresh)
      call pl%to_device()
      if (cx%res%nspin == 2) then
         ! Unrestricted: no DF chaining (--df is closed-shell only), one
         ! rank only (checked above).
         call trc_urimp2_run(cx%bb%b, cx%ab%b, pl, cx%nalpha, cx%nbeta, cmo_ab, eps_ab, res, &
                             opts=rimp2_opts, la=cx%la)
      else
         if (collective) then
            rimp2_opts%comm = comm
            rimp2_opts%has_comm = .true.
         end if
         ! Chained off --df's fit, ONLY when RI-MP2's own auxiliary basis is
         ! exactly the jkfit one (same JSON path), not merely the same shape:
         ! trc_rimp2_run checks dimensions, not that the basis is the same
         ! one, and a path match is this handle's own way to be sure of that.
         if (cx%df_fit_ok .and. cx%dfjk%is_ready() .and. len_trim(cx%jkfit_path) > 0 .and. &
             cx%jkfit_path == cx%aux_path) then
            call trc_rimp2_run(cx%bb%b, cx%ab%b, pl, cx%nalpha, cmo_a, eps_a, res, &
                               opts=rimp2_opts, la=cx%la, packed_b=cx%dfjk%bpk)
         else
            call trc_rimp2_run(cx%bb%b, cx%ab%b, pl, cx%nalpha, cmo_a, eps_a, res, &
                               opts=rimp2_opts, la=cx%la)
         end if
      end if
      call pl%release()
      cx%e_os = res%e_os
      cx%e_ss = res%e_ss
      cx%rimp2_timed = allocated(res%step_t)
      if (cx%rimp2_timed) then
         cx%rimp2_t_total = res%t_total
         cx%rimp2_step_name = res%step_name
         cx%rimp2_step_t = res%step_t
      end if
   end subroutine rimp2_pair_energies

   function trc_save_scf(handle, path) result(status) bind(c, name="trc_save_scf")
      !! Write the context's SCF result -- orbitals, orbital energies,
      !! density, energies -- to `path` (NUL-terminated), with the molecule,
      !! basis and method it belongs to; trc_load_scf reads it back. One
      !! rank is enough: every rank holds the same result.
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=256) :: msg
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) then
         cx%message = "trc_save_scf: run the SCF first"
         return
      end if
      if (report_input_frame(cx)) then
         ! The file is read back in a context holding the caller's own
         ! coordinates, so it carries them (the position check on load is
         ! 1e-8 Bohr; the symmetrised ones differ by up to the symmetry
         ! tolerance) and the orbitals and density in the input frame.
         block
            type(trc_scf_result_t) :: res_in
            res_in = cx%res
            call to_input_orbitals(cx, res_in%cmo)
            call to_input_density(cx, res_in%dmat)
            if (allocated(res_in%grid_r)) deallocate (res_in%grid_r, res_in%grid_w)
            call refresh_input_basis(cx)
            call trc_scf_save(c_path(path), cx%bb_in%b, cx%at_z, cx%at_r_input, cx%charge, cx%multiplicity, &
                              cx%nalpha, cx%nbeta, cx%opts%functional, cx%opts%pcm_model, cx%opts%pcm_eps, &
                              res_in, msg, ecp=cx%ecp)
         end block
      else
         call trc_scf_save(c_path(path), cx%bb%b, cx%at_z, cx%at_r, cx%charge, cx%multiplicity, &
                           cx%nalpha, cx%nbeta, cx%opts%functional, cx%opts%pcm_model, cx%opts%pcm_eps, &
                           cx%res, msg, ecp=cx%ecp)
      end if
      cx%message = msg
      status = merge(TRC_OK, TRC_ERR_BADARG, len_trim(msg) == 0)
   end function trc_save_scf

   function trc_load_scf(handle, path) result(status) bind(c, name="trc_load_scf")
      !! In place of trc_run_scf: take the SCF result from a file
      !! trc_save_scf wrote, so a correlated step (trc_run_rimp2) can follow
      !! without repeating the SCF. The molecule, basis, method and solvent
      !! must be set as for trc_run_scf, and must be the ones the file was
      !! made with; anything else is refused, naming the difference. Every
      !! rank reads the file itself. TRC_ERR_NOCONV if the saved SCF had not
      !! converged, as trc_run_scf would have said.
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=256) :: msg
      integer :: nelec, nunp, nalpha, nbeta, nspin, n
      integer :: nocc(2)
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (symmetry_wanted(cx)) then
         if (sym_lenient(cx)) then
            call sym_to_c1(handle, cx, "restarting from a saved SCF", .false.)
         else
            cx%message = "trc_load_scf: symmetry is not supported with restarting from a saved SCF yet; use symmetry = off"
            status = TRC_ERR_UNSUPPORTED
            return
         end if
      end if
      cx%scf_ok = .false.
      cx%rimp2_ok = .false.
      cx%ccsd_ok = .false.
      call drop_ccsd_amplitudes(cx)
      cx%tddft_ok = .false.
      cx%rimp2_timed = .false.
      cx%grad_ok = .false.
      cx%polar_ok = .false.
      ! A loaded result has no grid of its own -- any grid `trc_run_scf`
      ! kept on this handle belongs to a DIFFERENT (possibly stale) run,
      ! so `trc_run_gradient` must rebuild (this function's own header,
      ! and trc_capi.F90's REUSE note on `context_box%kgrid`).
      call cx%kgrid%release()
      call cx%peri%release()
      cx%kgrid_level = -1
      cx%kgrid_max_pts = -1
      cx%kgrid_nlc_level = -1
      cx%kgrid_rho_tol = -1.0_dp
      call scf_inputs_check(cx, "trc_load_scf", status)
      if (status /= TRC_OK) return
      ! The same electron count and spin trc_run_scf would use.
      nelec = nint(sum(cx%at_z)) - cx%charge
      nunp = cx%multiplicity - 1
      nalpha = (nelec + nunp)/2
      nbeta = nelec - nalpha
      call scf_settings_spin_rule(nalpha, nbeta, cx%opts%unrestricted, cx%opts%frac_occ, cx%opts%nelec_frac, nspin, nocc)
      ! The file restores energies, orbitals and the density only. What an earlier trc_run_scf on this
      ! handle recorded (iteration table, events, grid and counters) describes a different run: clear it,
      ! so trc_scf_history_size, trc_scf_events and trc_diagnostics report an empty record.
      cx%res%n_history = 0
      cx%res%n_increments = 0
      cx%res%gdm_steps = 0
      cx%res%gdm_rejected = 0
      cx%res%gdm_off_aufbau = 0
      cx%res%gdm_declined = .false.
      cx%res%shift_dropped = .false.
      cx%res%soscf_switch = 0
      cx%res%mom_kept_max = 0
      cx%res%sym_declined = .false.
      cx%res%sym_skeleton = .false.
      cx%res%sym_atom_orbits = 0
      cx%res%timings%n_fock = 0
      if (allocated(cx%res%grid_r)) deallocate (cx%res%grid_r)
      if (allocated(cx%res%grid_w)) deallocate (cx%res%grid_w)
      if (allocated(cx%res%grid_r_nlc)) deallocate (cx%res%grid_r_nlc)
      if (allocated(cx%res%grid_w_nlc)) deallocate (cx%res%grid_w_nlc)
      status = TRC_ERR_BADARG
      call trc_scf_load(c_path(path), cx%bb%b, cx%at_z, cx%at_r, cx%charge, cx%multiplicity, nspin, &
                        cx%opts%functional, cx%opts%pcm_model, cx%opts%pcm_eps, cx%res, msg, &
                        ecp=cx%ecp)
      cx%message = msg
      if (len_trim(msg) > 0) return
      n = scf_space_nao(cx%bb)
      ! The GEMM/eigensolver handles trc_run_scf would have made: a loaded
      ! result goes straight to trc_run_gradient or trc_run_rimp2, which
      ! reuse `cx%la` and would otherwise call cuBLAS with no handle.
      call cx%la%init(n)
      if (allocated(cx%bb%cmo)) deallocate (cx%bb%cmo, cx%bb%eps)
      allocate (cx%bb%cmo(n, n, nspin), cx%bb%eps(n, nspin))
      cx%bb%cmo = cx%res%cmo
      cx%bb%eps = cx%res%eps
      cx%cmo_standard = cx%sym_moved
      cx%bb%nalpha = nalpha
      cx%bb%nbeta = nbeta
      cx%nalpha = nalpha
      cx%nbeta = nbeta
      cx%scf_ok = .true.
      cx%scf_loaded = .true.
      status = merge(TRC_OK, TRC_ERR_NOCONV, cx%res%converged)
   end function trc_load_scf

   function c_path(path) result(fpath)
      !! A NUL-terminated C path as a Fortran string.
      character(kind=c_char), intent(in) :: path(*)
      character(len=:), allocatable :: fpath
      integer :: i
      i = 0
      do while (path(i + 1) /= c_null_char)
         i = i + 1
      end do
      allocate (character(len=i) :: fpath)
      do i = 1, len(fpath)
         fpath(i:i) = path(i)
      end do
   end function c_path

   function trc_cart_order() result(order_id) bind(c, name="trc_cart_order")
      !! ---- read back ---------------------------------------------------------
      !! 0 (lexicographic) or 1 (gamess): the within-shell Cartesian order every
      !! AO-indexed array this API exchanges uses, fixed at compile time
      !! (TRC_CART_ORDER) and the same for every handle -- no handle argument,
      !! and it always succeeds.
      integer(c_int) :: order_id
      order_id = int(trc_cart_order_id(), c_int)
   end function trc_cart_order

   function trc_abi_version(major, minor) result(status) bind(c, name="trc_abi_version")
      !! This build's ABI version (TRC_ABI_MAJOR, TRC_ABI_MINOR above), so
      !! a host can compare it against the constants the header it
      !! compiled against carries before trusting any other entry point.
      !! Bump TRC_ABI_MINOR for an additive change (a new entry point, a
      !! new enum value appended at the end); bump TRC_ABI_MAJOR, and
      !! reset TRC_ABI_MINOR to 0, for anything that changes an existing
      !! signature or an existing enum value's meaning. No handle; always
      !! succeeds.
      integer(c_int), intent(out) :: major, minor
      integer(c_int) :: status
      major = TRC_ABI_MAJOR
      minor = TRC_ABI_MINOR
      status = TRC_OK
   end function trc_abi_version

   function trc_select_device(rank, dev) result(status) bind(c, name="trc_select_device")
      !! Bind this process to a GPU by its node-local rank: device
      !! mod(rank, number of devices), what trc_api's trc_bind_device does
      !! for terco's own MPI runs. A host code that runs one single-rank
      !! context per process and never calls trc_set_comm (one fragment per
      !! rank, say) calls this once, before the first trc_create, or every
      !! rank lands on device 0. `dev` is the device chosen, -1 on a build
      !! without the GPU or a node without one. Process-wide; no handle;
      !! always succeeds.
      integer(c_int), value :: rank
      integer(c_int), intent(out) :: dev
      integer(c_int) :: status
      dev = int(trc_bind_device(int(rank)), c_int)
      status = TRC_OK
   end function trc_select_device

   function trc_select_device_env(dev) result(status) bind(c, name="trc_select_device_env")
      !! trc_select_device by the node-local rank the launcher exports
      !! (OMPI_COMM_WORLD_LOCAL_RANK, PALS_LOCAL_RANKID, MPI_LOCALRANKID,
      !! MV2_COMM_WORLD_LOCAL_RANK, then SLURM_LOCALID), with no MPI needed.
      !! Call it BEFORE MPI_Init. A GPU-aware MPI records the current device
      !! there, and a process that switches devices later loses CUDA IPC
      !! between the node's ranks under Cray MPICH. trc_set_comm's own bind
      !! then picks the same device and leaves it alone. `dev` is the device
      !! chosen, -1 when no launcher variable is set (nothing is bound), on
      !! a build without the GPU, or on a node without one. Process-wide; no
      !! handle; always succeeds.
      integer(c_int), intent(out) :: dev
      integer(c_int) :: status
      dev = int(trc_bind_device_env(), c_int)
      status = TRC_OK
   end function trc_select_device_env

   function trc_physical_constant(id, value) result(status) bind(c, name="trc_physical_constant")
      !! One of trc_constants' own CODATA 2018 values, by the TRC_CONST_*
      !! selector above, so a host that keeps its own copy of these (a
      !! GAMESS-input front end converting Angstrom to Bohr, say) can read
      !! terco's instead of carrying a second literal that can drift from
      !! this library's. Process-wide; no handle; TRC_ERR_BADARG and
      !! `value` left at 0 for an `id` this build does not know (an older
      !! caller asking for a selector a newer header added, or a typo).
      !!
      !!   TRC_CONST_BOHR_TO_ANGSTROM    Bohr radius, Angstrom
      !!   TRC_CONST_HARTREE_TO_EV       Hartree energy, eV
      !!   TRC_CONST_HARTREE_TO_KCALMOL  Hartree energy, kcal/mol (the
      !!                                 thermochemical calorie)
      !!   TRC_CONST_AMU_TO_ME           atomic mass unit, electron masses
      !!   TRC_CONST_KB_SI               Boltzmann constant, J/K
      !!   TRC_CONST_NA_SI               Avogadro constant, mol^-1
      integer(c_int), value :: id
      real(c_double), intent(out) :: value
      integer(c_int) :: status
      value = 0.0_c_double
      status = TRC_ERR_BADARG
      select case (id)
      case (TRC_CONST_BOHR_TO_ANGSTROM)
         value = real(BOHR_TO_ANGSTROM, c_double)
      case (TRC_CONST_HARTREE_TO_EV)
         value = real(HARTREE_TO_EV, c_double)
      case (TRC_CONST_HARTREE_TO_KCALMOL)
         value = real(HARTREE_TO_KCALMOL, c_double)
      case (TRC_CONST_AMU_TO_ME)
         value = real(AMU_TO_ME, c_double)
      case (TRC_CONST_KB_SI)
         value = real(KB_SI, c_double)
      case (TRC_CONST_NA_SI)
         value = real(NA_SI, c_double)
      case default
         return
      end select
      status = TRC_OK
   end function trc_physical_constant

   function trc_functional_info(name, flags, exx, c_os, c_ss) result(status) bind(c, name="trc_functional_info")
      !! Look up a functional by name (case-insensitive, trc_xc_functional's
      !! own table) without a context: `flags` is a bitmask --
      !!
      !!   1  known      -- runnable today (trc_set_method would accept it)
      !!   2  hybrid     -- exx or exx_lr nonzero (some exact exchange)
      !!   4  range-separated -- omega nonzero
      !!   8  VV10       -- nlc_b nonzero (nonlocal correlation)
      !!   16 meta-GGA   -- depends on the kinetic-energy density tau; runs
      !!      (bit 1) unless it also needs the density Laplacian (r2SCAN-L),
      !!      which terco does not evaluate (bit 64)
      !!   32 double hybrid -- xc_is_double_hybrid (pt2_cos or pt2_css nonzero)
      !!   64 listed but not runnable -- trc_xc_functional_t%missing is set;
      !!      bit 1 is then NOT set, and `exx`/`c_os`/`c_ss`/the other bits
      !!      reflect only whatever the table's own entry set before
      !!      giving up (most "missing" entries set nothing at all, so
      !!      every other bit and output reads zero -- that is the table's
      !!      gap, not this entry's)
      !!
      !! `exx` is the fraction of ordinary (full-range) exact exchange;
      !! `c_os`/`c_ss` are the opposite-/same-spin RI-MP2 weights a double
      !! hybrid adds on top (both 0 for anything that is not one). An
      !! unknown name returns a non-OK status with flags = 0 and every
      !! output zeroed, rather than TRC_OK with nothing found.
      character(kind=c_char), intent(in) :: name(*)
      integer(c_int), intent(out) :: flags
      real(c_double), intent(out) :: exx, c_os, c_ss
      integer(c_int) :: status
      type(trc_xc_functional_t) :: f
      character(len=24) :: fname
      integer :: i
      flags = 0
      exx = 0.0_c_double
      c_os = 0.0_c_double
      c_ss = 0.0_c_double
      fname = ""
      do i = 1, len(fname)
         if (name(i) == c_null_char) exit
         fname(i:i) = name(i)
      end do
      status = TRC_ERR_UNSUPPORTED
      if (.not. xc_functional_by_name(trim(fname), f)) return
      status = TRC_OK
      if (len_trim(f%missing) > 0) then
         flags = ibset(flags, 6)                                    ! 64: listed, not runnable
         if (index(f%missing, "Laplacian") > 0) flags = ibset(flags, 4)  ! 16: meta-GGA
      else
         flags = ibset(flags, 0)                                    ! 1: known/runnable
         if (f%family == XC_FAMILY_MGGA) flags = ibset(flags, 4)    ! 16: meta-GGA
      end if
      if (f%exx /= 0.0_dp .or. f%exx_lr /= 0.0_dp) flags = ibset(flags, 1)  ! 2: hybrid
      if (f%omega /= 0.0_dp) flags = ibset(flags, 2)                       ! 4: range-separated
      if (f%nlc_b /= 0.0_dp) flags = ibset(flags, 3)                       ! 8: VV10
      if (xc_is_double_hybrid(f)) flags = ibset(flags, 5)                  ! 32: double hybrid
      exx = real(f%exx, c_double)
      c_os = real(f%pt2_cos, c_double)
      c_ss = real(f%pt2_css, c_double)
   end function trc_functional_info

   function trc_functional_list(buf, buflen, reqlen) result(status) bind(c, name="trc_functional_list")
      !! XC_AVAILABLE_FUNCTIONALS -- every name trc_set_method/
      !! trc_functional_info can look up that terco can actually run today
      !! -- space-separated and NUL-terminated into `buf` (capacity
      !! `buflen` bytes, NUL included). `reqlen` is ALWAYS set to the
      !! number of bytes that call needed, NUL included, whether or not it
      !! fit: a caller queries it with `buflen = 0` (`buf` is never
      !! touched then) and allocates exactly `reqlen` bytes for a second,
      !! filling call. Returns TRC_ERR_BADARG, leaving `buf` untouched, if
      !! `buflen` is positive but smaller than `reqlen`.
      character(kind=c_char), intent(out) :: buf(*)
      integer(c_int), value :: buflen
      integer(c_int), intent(out) :: reqlen
      integer(c_int) :: status
      integer :: i, k
      k = 0
      do i = 1, len_trim(XC_AVAILABLE_FUNCTIONALS)
         if (XC_AVAILABLE_FUNCTIONALS(i:i) == ",") cycle
         k = k + 1
      end do
      reqlen = int(k + 1, c_int)
      status = TRC_OK
      if (buflen <= 0) return
      if (buflen < reqlen) then
         status = TRC_ERR_BADARG
         return
      end if
      k = 0
      do i = 1, len_trim(XC_AVAILABLE_FUNCTIONALS)
         if (XC_AVAILABLE_FUNCTIONALS(i:i) == ",") cycle
         k = k + 1
         buf(k) = XC_AVAILABLE_FUNCTIONALS(i:i)
      end do
      buf(k + 1) = c_null_char
   end function trc_functional_list

   function trc_nao(handle, nao) result(status) bind(c, name="trc_nao")
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nao
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nao = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_basis) return
      nao = int(scf_space_nao(cx%bb), c_int)
      status = TRC_OK
   end function trc_nao

   function trc_nmo(handle, nmo) result(status) bind(c, name="trc_nmo")
      !! Molecular-orbital count: `trc_nao`'s own AO count minus whatever
      !! canonical orthogonalisation dropped as linearly dependent at the
      !! last `trc_run_scf` (`trc_scf_result_t%n_lindep` -- 0 for every
      !! compact basis, nonzero only for a diffuse one close to linear
      !! dependency). Before the first `trc_run_scf` that count is
      !! unknown, so `nmo` is `trc_nao`'s own number.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nmo
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nmo = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_basis) return
      if (cx%scf_ok) then
         nmo = int(scf_space_nao(cx%bb) - cx%res%n_lindep, c_int)
      else
         nmo = int(scf_space_nao(cx%bb), c_int)
      end if
      status = TRC_OK
   end function trc_nmo

   function trc_mo_occupations(handle, occ) result(status) bind(c, name="trc_mo_occupations")
      !! Occupation numbers, (nmo, nspin) column-major (`trc_nmo`'s own
      !! size), for the last converged `trc_run_scf`: 2.0 per orbital up
      !! to `nalpha` and restricted (nspin 1), or 1.0 up to `nalpha`/
      !! `nbeta` on each spin's own column (nspin 2); 0 above. REFUSED
      !! (TRC_ERR_UNSUPPORTED) if this context's guess used fractional
      !! occupation: that per-orbital Aufbau split is private to
      !! `trc_scf_run` (its own `frac_occupations`) and not re-derivable
      !! from the stored result alone -- unreachable through this C API
      !! today, since nothing here sets fractional occupation, but
      !! refused rather than silently wrong for a Fortran-driver-built
      !! context that did.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: occ(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: n, nspin, k, i, s
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) then
         cx%message = "trc_mo_occupations: run the SCF first"
         return
      end if
      status = TRC_ERR_UNSUPPORTED
      if (cx%opts%frac_occ) then
         cx%message = "trc_mo_occupations: this context's guess used fractional occupation; "// &
                      "its per-orbital Aufbau split is not exposed here"
         return
      end if
      n = int(scf_space_nao(cx%bb)) - cx%res%n_lindep
      nspin = cx%res%nspin
      k = 0
      if (cx%sym_active .and. allocated(cx%sym_irrep_nocc)) then
         ! Fixed irrep occupations: the occupied orbitals are the lowest of each
         ! irrep, not the lowest overall.
         do s = 1, nspin
            occ(k + 1:k + n) = merge(real(3 - nspin, c_double), 0.0_c_double, &
                                     sym_run_fixed_occupation(cx%res%mo_irrep(1:n, s), cx%sym_irrep_nocc(:, s)))
            k = k + n
         end do
         status = TRC_OK
         return
      end if
      do s = 1, nspin
         do i = 1, n
            k = k + 1
            if (nspin == 1) then
               occ(k) = merge(2.0_c_double, 0.0_c_double, i <= cx%nalpha)
            else if (s == 1) then
               occ(k) = merge(1.0_c_double, 0.0_c_double, i <= cx%nalpha)
            else
               occ(k) = merge(1.0_c_double, 0.0_c_double, i <= cx%nbeta)
            end if
         end do
      end do
      status = TRC_OK
   end function trc_mo_occupations

   function trc_is_spherical(handle, flag) result(status) bind(c, name="trc_is_spherical")
      !! Non-zero if the orbital basis this context holds is running in
      !! the spherical AO space (nao_sph of trc_nao, rather than the
      !! Cartesian nao) -- the basis's own JSON function_type unless
      !! force_cartesian overrode it. For a caller checking which space
      !! `trc_nao`'s number, and every AO-indexed array it sizes, is in.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: flag
      integer(c_int) :: status
      type(context_box), pointer :: cx
      flag = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_basis) return
      flag = merge(1_c_int, 0_c_int, cx%bb%b%spherical)
      status = TRC_OK
   end function trc_is_spherical

   function trc_nspin(handle, nspin) result(status) bind(c, name="trc_nspin")
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nspin
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nspin = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      nspin = int(cx%res%nspin, c_int)
      status = TRC_OK
   end function trc_nspin

   function trc_energy(handle, energy) result(status) bind(c, name="trc_energy")
      !! The SCF total, plus the RI-MP2 correlation if that ran: the FULL
      !! E_os + E_ss for a plain post-SCF RI-MP2 (any functional, or
      !! Hartree-Fock), or c_os E_os + c_ss E_ss for a double hybrid --
      !! trc_rimp2_energy below always reports the raw, unscaled E_os/E_ss
      !! either way, so a caller after the PT2 part alone never sees this
      !! weighting. A caller asking for a double hybrid's total needs
      !! nothing beyond the ordinary trc_run_scf/trc_run_rimp2/trc_energy
      !! sequence any RI-MP2 run already uses -- the weighting is applied
      !! here, once, from the functional's own pt2_cos/pt2_css.
      !!
      !! After a CONVERGED trc_run_rccsd it is the SCF total plus the CCSD
      !! correlation energy, plus the (T) correction when the run asked for
      !! it: the CCSD or the CCSD(T) total. A CCSD that did not converge adds
      !! nothing here (trc_rccsd_energy has its last iterate).
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: energy
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_xc_functional_t) :: func
      energy = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      energy = real(cx%res%energy, c_double)
      call rimp2_settle(cx)
      if (cx%rimp2_ok) then
         if (len_trim(cx%opts%functional) > 0 .and. xc_functional_by_name(cx%opts%functional, func)) then
            if (xc_is_double_hybrid(func)) then
               energy = energy + real(func%pt2_cos*cx%e_os + func%pt2_css*cx%e_ss, c_double)
               status = TRC_OK
               return
            end if
         end if
         energy = energy + real(cx%e_os + cx%e_ss, c_double)
      end if
      if (cx%ccsd_ok) then
         ! Only a converged CCSD is an energy; the last iterate of a failed
         ! one is reachable through trc_rccsd_energy, not here.
         if (cx%ccsd%converged) then
            energy = energy + real(cx%ccsd%e_ccsd, c_double)
            if (cx%ccsd%has_triples) energy = energy + real(cx%ccsd%e_t, c_double)
         end if
      end if
      status = TRC_OK
   end function trc_energy

   function trc_energy_parts(handle, e_nuc, e_one, e_two, e_xc) result(status) bind(c, name="trc_energy_parts")
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: e_nuc, e_one, e_two, e_xc
      integer(c_int) :: status
      type(context_box), pointer :: cx
      e_nuc = 0.0_c_double
      e_one = 0.0_c_double
      e_two = 0.0_c_double
      e_xc = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      e_nuc = real(cx%res%e_nuc, c_double)
      e_one = real(cx%res%e_one, c_double)
      e_two = real(cx%res%e_two, c_double)
      e_xc = real(cx%res%e_xc, c_double)
      status = TRC_OK
   end function trc_energy_parts

   function trc_converged(handle, flag) result(status) bind(c, name="trc_converged")
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: flag
      integer(c_int) :: status
      type(context_box), pointer :: cx
      flag = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      flag = merge(1_c_int, 0_c_int, cx%res%converged)
      status = TRC_OK
   end function trc_converged

   function trc_iterations(handle, niter) result(status) bind(c, name="trc_iterations")
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: niter
      integer(c_int) :: status
      type(context_box), pointer :: cx
      niter = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      niter = int(cx%res%iterations, c_int)
      status = TRC_OK
   end function trc_iterations

   function trc_nelec_grid(handle, nelec) result(status) bind(c, name="trc_nelec_grid")
      !! The electron count the Kohn-Sham grid integrated the converged density to, the sanity check of a
      !! DFT run (it should sit within the quadrature error of the molecule's electron count). 0 for a
      !! Hartree-Fock run, which has no grid. A result loaded with trc_load_scf reports the count the saved
      !! run stored in the file (the history, events and diagnostics, which the file does not hold, are empty).
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: nelec
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nelec = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      nelec = real(cx%res%nelec_grid, c_double)
      status = TRC_OK
   end function trc_nelec_grid

   function trc_scf_history_size(handle, nrows) result(status) bind(c, name="trc_scf_history_size")
      !! The rows of the last SCF's iteration table that trc_scf_history copies out: one per iteration the
      !! SCF printed, the second-order phase's included. 0 for a result loaded with trc_load_scf.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nrows
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nrows = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      nrows = int(cx%res%n_history, c_int)
      status = TRC_OK
   end function trc_scf_history_size

   function trc_scf_history(handle, nrows, energy, delta_e, rms_density, commutator, mode, flags) result(status) &
      bind(c, name="trc_scf_history")
      !! The SCF's iteration table, `nrows` (trc_scf_history_size) entries of each array: the total energy, its
      !! change from the previous iteration (the first row's is the first energy itself: the table starts from 0),
      !! the density change sqrt(sum dD^2)/nao, summed over both spins of an unrestricted run (the table's RMS(D);
      !! -1 on a second-order step, which has none), the commutator norm sqrt(sum errv^2) of the orthogonalised
      !! errv = X^T (FDS - SDF) X, summed over both spins of an unrestricted run (the DIIS error that
      !! trc_set_convergence's conv_diis gates, not the AO-basis norm of FDS - SDF), the accelerator that stepped the orbitals
      !! (0 plain or damped, 1 CDIIS, 2 ADIIS, 3 the diagonalisation GDM hands over from, 4 a GDM step,
      !! 5 a second-order step) and the sum of the bits 1 (the Fock build was an increment), 2 (the level
      !! shift was applied) and 4 (MOM followed the density). What the run already decided; nothing is
      !! recomputed.
      type(c_ptr), value :: handle
      integer(c_int), value :: nrows
      real(c_double), intent(out) :: energy(*), delta_e(*), rms_density(*), commutator(*)
      integer(c_int), intent(out) :: mode(*), flags(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: n
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      status = TRC_ERR_BADARG
      n = cx%res%n_history
      if (nrows < n) then
         cx%message = "trc_scf_history: nrows is smaller than trc_scf_history_size"
         return
      end if
      if (n > 0) then
         energy(1:n) = real(cx%res%hist_energy(1:n), c_double)
         delta_e(1:n) = real(cx%res%hist_delta_e(1:n), c_double)
         rms_density(1:n) = real(cx%res%hist_rms_d(1:n), c_double)
         commutator(1:n) = real(cx%res%hist_commutator(1:n), c_double)
         mode(1:n) = int(cx%res%hist_mode(1:n), c_int)
         flags(1:n) = int(cx%res%hist_flags(1:n), c_int)
      end if
      status = TRC_OK
   end function trc_scf_history

   function trc_scf_events(handle, events) result(status) bind(c, name="trc_scf_events")
      !! What the last SCF decided, TRC_SCF_NEVENTS (10) integers: (1) Fock builds taken as increments, (2) GDM steps (rejected
      !! trials included), (3) GDM trials rejected, (4) GDM's off-aufbau virtuals at the end, (5) GDM declined
      !! at the handover because MOM held a non-aufbau occupation, (6) the level-shift stall guard dropped
      !! the shift, (7) the DIIS iteration the second-order phase took over after (0 never), (8) the most
      !! orbitals MOM held above the aufbau set, (9) functions dropped as linearly dependent, (10) the
      !! symmetric run was declined and ran in C1. Flags are 0 or 1.
      !! After trc_load_scf all are 0 except (9), which the file restores.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: events(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      events(1:TRC_SCF_NEVENTS) = 0_c_int
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      events(1) = int(cx%res%n_increments, c_int)
      events(2) = int(cx%res%gdm_steps, c_int)
      events(3) = int(cx%res%gdm_rejected, c_int)
      events(4) = int(cx%res%gdm_off_aufbau, c_int)
      events(5) = merge(1_c_int, 0_c_int, cx%res%gdm_declined)
      events(6) = merge(1_c_int, 0_c_int, cx%res%shift_dropped)
      events(7) = int(cx%res%soscf_switch, c_int)
      events(8) = int(cx%res%mom_kept_max, c_int)
      events(9) = int(cx%res%n_lindep, c_int)
      events(10) = merge(1_c_int, 0_c_int, cx%res%sym_declined)
      status = TRC_OK
   end function trc_scf_events

   function trc_diagnostics(handle, values) result(status) bind(c, name="trc_diagnostics")
      !! Counters the last SCF already holds, TRC_NDIAGNOSTICS (8) integers, 0 where the run had no such thing:
      !! (1) points of the Kohn-Sham grid, (2) points of VV10's grid, (3) the symmetric run used the skeleton Fock
      !! build, (4) atoms inequivalent under the symmetry group (the size rule's count), (5) functions of the
      !! RI-MP2/RI-CCSD auxiliary basis, (6) functions of the density-fitting J/K auxiliary basis, (7) Fock
      !! builds of the main loop, (8) an effective core potential is attached.
      !! After trc_load_scf, (1)-(4) and (7) are 0; (5), (6) and (8) describe the handle's setup (the auxiliary basis
      !! sets and the ECP set before the load), not the file's run.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: values(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      values(1:TRC_NDIAGNOSTICS) = 0_c_int
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      if (allocated(cx%res%grid_w)) values(1) = int(size(cx%res%grid_w), c_int)
      if (allocated(cx%res%grid_w_nlc)) values(2) = int(size(cx%res%grid_w_nlc), c_int)
      values(3) = merge(1_c_int, 0_c_int, cx%res%sym_skeleton)
      values(4) = int(cx%res%sym_atom_orbits, c_int)
      if (cx%have_aux) values(5) = int(scf_space_nao(cx%ab), c_int)
      if (cx%jb%b%nao > 0) values(6) = int(scf_space_nao(cx%jb), c_int)
      values(7) = int(cx%res%timings%n_fock, c_int)
      values(8) = merge(1_c_int, 0_c_int, cx%ecp%has_ecp)
      status = TRC_OK
   end function trc_diagnostics

   function trc_set_gradient_grid_response(handle, flag) result(status) bind(c, name="trc_set_gradient_grid_response")
      !! Whether the Kohn-Sham ground-state gradient (trc_run_gradient, and the Hessian built from it)
      !! differentiates the grid's points and partition weights too. Non-zero, the default of a context that
      !! never calls this, is the exact derivative of this library's energy; zero gives the Pulay terms only,
      !! pyscf's default, which differs by about 1e-5 Eh/Bohr on water PBE. No effect for Hartree-Fock. The
      !! RI-MP2 and TDDFT gradients keep their own settings (trc_set_tddft). Drops the stored gradient.
      type(c_ptr), value :: handle
      integer(c_int), value :: flag
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      cx%grad_grid_response = flag /= 0_c_int
      cx%grad_ok = .false.
      cx%hess_ok = .false.
      status = TRC_OK
   end function trc_set_gradient_grid_response

   function trc_density(handle, dmat) result(status) bind(c, name="trc_density")
      !! (nao, nao, nspin), column-major; restricted holds the total. After a
      !! symmetric run reported in the input frame, rotated back exactly
      !! (D_in = D D_std D^T, trc_sym_frame).
      !!
      !! CONTRAVARIANT under trc_set_ao_norm: D_out = N^-1 D_terco N^-1 per
      !! spin slice when UNIT. Scaled on a COPY -- `cx%res%dmat` itself
      !! stays in terco's own convention, because trc_run_rimp2 and a
      !! second trc_run_scf both read it as such internally.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: dmat(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      real(dp), allocatable :: d(:, :, :), nrm(:)
      integer :: n, ns, s
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      n = scf_space_nao(cx%bb)
      ns = cx%res%nspin
      d = cx%res%dmat
      call to_input_density(cx, d)
      if (cx%bb%ao_norm_kind == TRC_AO_NORM_UNIT) then
         allocate (nrm(n))
         call ao_norm_vector(cx%bb%b%nshell, cx%bb%b%sh_l, cx%bb%b%sh_ao, n, cx%bb%ao_norm_kind, nrm)
         do s = 1, ns
            call ao_norm_scale_contra(nrm, d(:, :, s))
         end do
         deallocate (nrm)
      end if
      dmat(1:n*n*ns) = real(reshape(d, [n*n*ns]), c_double)
      status = TRC_OK
   end function trc_density

   function trc_hirshfeld_charges(handle, charges) result(status) bind(c, name="trc_hirshfeld_charges")
      !! Hirshfeld atomic charges from the converged density, one per atom
      !! in `trc_set_molecule`'s own order -- `trc_hirshfeld.F90`'s
      !! stockholder partition (Hirshfeld, Theor. Chim. Acta 44, 129
      !! (1977)), with the free atoms H-Kr's fixed wB97X/def2-TZVP recipe.
      !! Works for RHF/UHF/RKS/UKS and with C-PCM/IEF-PCM (the charge
      !! analysis never touches the solvent operator, only the converged
      !! density). TRC_ERR_BADARG for an element outside H-Kr, or for an
      !! effective core potential attached (refused separately -- the
      !! free-atom reference is all-electron, state_hirshfeld_charges);
      !! TRC_ERR_STATE when the free-atom data file cannot be read (set
      !! TRC_HIRSHFELD_DATA).
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: charges(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(error_t) :: err
      real(dp), allocatable :: q(:)
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return

      call state_hirshfeld_charges(cx, q, err)
      if (err%has_error()) then
         cx%message = err%get_message()
         status = hirshfeld_status(err)
         return
      end if
      charges(1:cx%bb%b%natm) = real(q, c_double)
      status = TRC_OK
   end function trc_hirshfeld_charges

   subroutine state_hirshfeld_charges(cx, q, error)
      !! The converged density THIS context currently holds, Hirshfeld-
      !! condensed -- trc_hirshfeld_charges' own conversion (the total
      !! density in the SCF's own space, then into the Cartesian AO space
      !! `trc_hirshfeld_populations` reads, the same transform
      !! `trc_scf_fock`'s own XC call goes through, sph_to_cart's `d_c` --
      !! see trc_sph.F90's own header), factored out here so
      !! trc_fukui_hirshfeld can call it at N, N+1 and N-1 without three
      !! copies of the same transform.
      type(context_box), intent(inout) :: cx
      real(dp), allocatable, intent(out) :: q(:)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: d_total_cart(:, :)

      ! The free-atom reference (trc_hirshfeld_populations' own proatom
      ! table) is all-electron at the atom's bare Z; a molecule with an
      ! ECP attached has a valence-only basis and a reduced charge, so the
      ! stockholder partition's electron-count budget would not match --
      ! refused rather than silently wrong. Covers trc_hirshfeld_charges
      ! and every one of trc_fukui_hirshfeld's three states, both of which
      ! call this.
      if (cx%ecp%has_ecp) then
         call error%set(ERROR_VALIDATION, "hirshfeld charges: not supported with an effective "// &
                        "core potential attached (the free-atom reference is all-electron)")
         return
      end if

      call state_total_density_cart(cx, d_total_cart)
      if (report_input_frame(cx)) then
         call refresh_input_basis(cx)
         call trc_hirshfeld_populations(cx%bb_in%b, d_total_cart, q, error)
      else
         call trc_hirshfeld_populations(cx%bb%b, d_total_cart, q, error)
      end if
   end subroutine state_hirshfeld_charges

   subroutine state_total_density_cart(cx, d_total_cart, status)
      !! The converged total density (alpha plus beta) this context holds, in
      !! terco's Cartesian AO space -- what a charge analysis reads. The SCF's
      !! own space is spherical when `b%spherical`; sph_sph_to_cart is the
      !! transform trc_scf_fock's own XC call goes through (trc_sph.F90).
      type(context_box), intent(in) :: cx
      real(dp), allocatable, intent(out) :: d_total_cart(:, :)
      integer, intent(out), optional :: status
         !! When present, a failed host allocation is reported here (nonzero) instead of stopping the run

      real(dp), allocatable :: d_total_sph(:, :), dl(:, :, :)
      integer :: n, ierr
      logical :: ok

      n = scf_space_nao(cx%bb)
      ierr = 0
      if (present(status)) then
         status = 0
         allocate (d_total_sph(n, n), stat=ierr)
         if (ierr /= 0) then
            status = ierr
            return
         end if
      else
         allocate (d_total_sph(n, n))
      end if
      if (cx%res%nspin == 1) then
         d_total_sph = cx%res%dmat(:, :, 1)
      else
         d_total_sph = cx%res%dmat(:, :, 1) + cx%res%dmat(:, :, 2)
      end if
      ! Atomic charges are invariant, but the grids that define them are not
      ! (a Becke grid is oriented in the lab frame, the CHELPG lattice is
      ! axis-aligned), so they are evaluated in the frame the results are
      ! reported in: the density rotated back here, the basis of
      ! `charge_basis` on the input-frame centres.
      if (report_input_frame(cx)) then
         call frame_rot_blocks(cx, dl, ok)
         if (ok) call sym_frame_rotate_dmat(cx%bb%b, dl, d_total_sph)
      end if
      if (cx%bb%b%spherical) then
         if (present(status)) then
            allocate (d_total_cart(cx%bb%b%nao, cx%bb%b%nao), stat=ierr)
            if (ierr /= 0) then
               status = ierr
               return
            end if
         else
            allocate (d_total_cart(cx%bb%b%nao, cx%bb%b%nao))
         end if
         call sph_sph_to_cart(cx%bb%b, d_total_sph, d_total_cart)
      else
         call move_alloc(d_total_sph, d_total_cart)
      end if
   end subroutine state_total_density_cart

   function trc_dipole_moment(handle, mu) result(status) bind(c, name="trc_dipole_moment")
      !! The electric dipole moment of the converged SCF determinant (a MOM
      !! excited state when MOM held one), atomic units, x y z: mu = sum_A Z_A R_A - Tr(D r) with the TOTAL density D,
      !! origin at (0, 0, 0) of the frame the getters report (the input frame
      !! when the molecule was moved to a standard one; a named point group
      !! reports the standard frame). The vector of a charged molecule depends
      !! on that origin. Z_A is the charge the
      !! SCF used: 0 on a ghost, Z minus the core electrons on an ECP atom.
      !! A PCM run reports the polarised solute's own dipole, without the
      !! apparent surface charges. Works for RHF/UHF/RKS/UKS and any
      !! occupation. TRC_ERR_UNSUPPORTED when the basis has a shell above d
      !! (the dipole integrals stop there), or when host memory for the scratch
      !! cannot be had; a device out-of-memory cannot be caught. A pure
      !! function of the converged density: a Cartesian or spherical basis
      !! and either AO normalisation give the same vector. (ABI 1.38.)
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: mu(3)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_pairlist_t) :: pl
      real(dp), allocatable :: d_total_cart(:, :)
      real(dp) :: mu_host(3)
      integer :: alloc_status
      character(len=:), allocatable :: why
      mu = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return

      call state_total_density_cart(cx, d_total_cart, alloc_status)
      if (alloc_status /= 0) then
         cx%message = "trc_dipole_moment: not enough host memory for the density"
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      if (report_input_frame(cx)) call refresh_input_basis(cx)
      if (report_input_frame(cx)) then
         call pl%build(cx%bb_in%b, 1.0e-12_dp)
         call pl%to_device()
         call scf_properties_dipole_moment(cx%bb_in%b, pl, d_total_cart, cx%at_z, geometry_for_report(cx), mu_host, why)
      else
         call pl%build(cx%bb%b, 1.0e-12_dp)
         call pl%to_device()
         call scf_properties_dipole_moment(cx%bb%b, pl, d_total_cart, cx%at_z, cx%at_r, mu_host, why)
      end if
      call pl%release()
      if (len(why) > 0) then
         cx%message = "trc_dipole_moment: "//why
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      mu = real(mu_host, c_double)
      status = TRC_OK
   end function trc_dipole_moment

   function trc_spin_square(handle, s2, multiplicity) result(status) bind(c, name="trc_spin_square")
      !! <S^2> of the converged unrestricted determinant (a MOM excited state's
      !! own, when MOM held one) and the multiplicity
      !! 2S + 1 = sqrt(4 <S^2> + 1) it implies, as pyscf's `spin_square`:
      !! Sz (Sz + 1) + N_beta - Tr(D_a S D_b S). Hartree-Fock and Kohn-Sham
      !! alike (the Kohn-Sham orbitals' determinant). TRC_ERR_UNSUPPORTED for a
      !! restricted run (nspin 1: the value would be zero by construction, ask
      !! only an unrestricted one) and for fractional occupations. A
      !! property of the density matrices and the overlap, so it does not
      !! depend on the report frame. (ABI 1.38.)
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: s2, multiplicity
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_pairlist_t) :: pl
      real(dp), allocatable :: da(:, :), db(:, :)
      real(dp) :: s2_host
      integer :: scratch_status
      s2 = 0.0_c_double
      multiplicity = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      status = TRC_ERR_UNSUPPORTED
      if (cx%res%nspin /= 2) then
         cx%message = "trc_spin_square: only an unrestricted run has a spin expectation to report"
         return
      end if
      if (cx%opts%frac_occ) then
         cx%message = "trc_spin_square: not defined for fractional occupations"
         return
      end if

      allocate (da(cx%bb%b%nao, cx%bb%b%nao), stat=scratch_status)
      if (scratch_status == 0) allocate (db(cx%bb%b%nao, cx%bb%b%nao), stat=scratch_status)
      if (scratch_status /= 0) then
         cx%message = "trc_spin_square: not enough host memory for the densities"
         return
      end if
      if (cx%bb%b%spherical) then
         call sph_sph_to_cart(cx%bb%b, cx%res%dmat(:, :, 1), da)
         call sph_sph_to_cart(cx%bb%b, cx%res%dmat(:, :, 2), db)
      else
         da = cx%res%dmat(:, :, 1)
         db = cx%res%dmat(:, :, 2)
      end if
      call cx%la%init(cx%bb%b%nao)
      call pl%build(cx%bb%b, 1.0e-12_dp)
      call pl%to_device()
      call scf_properties_spin_square(cx%bb%b, pl, cx%la, da, db, [cx%nalpha, cx%nbeta], s2_host, scratch_status)
      call pl%release()
      if (scratch_status /= 0) then
         cx%message = "trc_spin_square: not enough memory for the overlap scratch"
         status = TRC_ERR_UNSUPPORTED
         return
      end if
      s2 = real(s2_host, c_double)
      multiplicity = real(scf_properties_multiplicity(s2_host), c_double)
      status = TRC_OK
   end function trc_spin_square

   function trc_chelpg_charges(handle, charges) result(status) bind(c, name="trc_chelpg_charges")
      !! CHELPG atomic charges from the converged density, one per atom in
      !! `trc_set_molecule`'s own order: point charges on the nuclei fitted
      !! to the molecule's electrostatic potential on Breneman and Wiberg's
      !! grid (J. Comput. Chem. 11, 361 (1990); 0.3 Angstrom spacing, 2.8
      !! Angstrom head space, Bondi radii), constrained to sum to the
      !! molecular charge -- `trc_chelpg.F90`, metalquicha's recipe. Works
      !! for RHF/UHF/RKS/UKS (the total density) and with C-PCM/IEF-PCM (the
      !! potential fitted is the solute's own, its nuclei and its polarised
      !! density, without the apparent surface charges). TRC_ERR_BADARG for a ghost
      !! atom, an element without a tabulated radius, or a basis above this
      !! build's potential-integral ceiling. Every rank of a multi-rank run
      !! computes the same charges (the analysis is replicated, like
      !! trc_hirshfeld_charges). (ABI 1.21.)
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: charges(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(error_t) :: err
      real(dp), allocatable :: q(:), d_total_cart(:, :)
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return

      call state_total_density_cart(cx, d_total_cart)
      if (report_input_frame(cx)) then
         call refresh_input_basis(cx)
         call trc_chelpg_charges_from(cx%bb_in%b, d_total_cart, real(cx%charge, dp), q, err)
      else
         call trc_chelpg_charges_from(cx%bb%b, d_total_cart, real(cx%charge, dp), q, err)
      end if
      if (err%has_error()) then
         cx%message = err%get_message()
         status = TRC_ERR_BADARG
         return
      end if
      charges(1:cx%bb%b%natm) = real(q, c_double)
      status = TRC_OK
   end function trc_chelpg_charges

   function trc_fukui_hirshfeld(handle, f_plus, f_minus, f_zero, q_n, q_np1, q_nm1) &
      result(status) bind(c, name="trc_fukui_hirshfeld")
      !! Hirshfeld-condensed Fukui indices by finite difference in the
      !! electron count, ported from metalquicha's mqc_czt_fukui
      !! (fukui_indices/fukui_from_states, "hirshfeld" scheme only): three
      !! SCFs on THIS handle -- the converged neutral already here, plus
      !! N+1 and N-1, both doublets --
      !!
      !!   f_A+ = q_A(N) - q_A(N+1)      f_A- = q_A(N-1) - q_A(N)
      !!
      !! condensed by trc_hirshfeld_populations, the SAME partition for all
      !! three states (mqc_czt_fukui.f90's own header: "the three
      !! calculations share one czt_molecule_t, so they see the same
      !! geometry and the same basis functions by construction" -- here,
      !! the same context_box, and trc_set_charge keeps the SAME basis and
      !! --df fit across all three, its own header).
      !!
      !! ONLY for a closed-shell neutral (multiplicity 1, at least two
      !! electrons): mqc's own fukui_indices refuses anything else,
      !! verbatim -- a radical's ions are not both doublets, and guessing
      !! what they should be is a caller decision this entry point does
      !! not make.
      !!
      !! Each ion runs UNSEEDED, from the handle's own guess kind (so
      !! `--guess minao` reaches the ions: a SAD guess stalls an NA-040-type
      !! nitrosamine anion that minao converges), except that SAD becomes
      !! SADQ, the charged-atom guess the CLI picks for any ion, and a guess
      !! that is a stored density (TRC_GUESS_GIVEN, TRC_GUESS_PROJECTED)
      !! belongs to the neutral, so the ions fall back to TRC_GUESS_GWH,
      !! mqc's own default when no neutral orbitals are offered. A caller wanting the
      !! neutral's orbitals to seed the ions instead (mqc's "neutral"
      !! mode) drives the three states by hand: trc_set_charge,
      !! trc_set_guess(TRC_GUESS_GIVEN, ...) and trc_run_scf, exactly what
      !! this function does internally but with its own density.
      !!
      !! Leaves the handle's charge and multiplicity as it found them:
      !! restored after the two ion SCFs, and the neutral SCF is RE-RUN
      !! (warm-started from its own converged density) before this
      !! returns, success or failure -- trc_run_hessian's own restore
      !! pattern (same file, below), because cx%res has to match
      !! cx%charge/cx%multiplicity again, not merely the two scalar
      !! fields.
      !!
      !! TRC_ERR_STATE: no converged SCF yet. TRC_ERR_BADARG: multiplicity
      !! is not 1, fewer than two electrons, an element outside
      !! Hirshfeld's H-Kr recipe, or the condensed indices failing their
      !! one-electron sum rule. TRC_ERR_NOCONV: an ion did not converge.
      !! With more than one rank (trc_set_comm) every rank must make this
      !! call, as for trc_run_scf: the three SCFs are collective, and the
      !! Hirshfeld analysis is replicated (every rank holds the same density
      !! and returns the same indices).
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: f_plus(*), f_minus(*), f_zero(*)
      real(c_double), intent(out) :: q_n(*), q_np1(*), q_nm1(*)
      integer(c_int) :: status

      status = trc_fukui_scheme(handle, "hirshfeld", f_plus, f_minus, f_zero, q_n, q_np1, q_nm1)
   end function trc_fukui_hirshfeld

   function trc_fukui_scheme(handle, scheme, f_plus, f_minus, f_zero, q_n, q_np1, q_nm1) &
      result(status)
      !! Condensed Fukui indices from the atomic charges of `scheme`:
      !! "hirshfeld" (`trc_fukui_hirshfeld`, whose header documents the three
      !! SCFs, the ion guesses, the closed-shell requirement and the restore
      !! of the handle) or "chelpg". With "chelpg" each of the N, N+1 and
      !! N-1 densities gets its own CHELPG fit (`trc_chelpg_charges`, on
      !! that state's own molecular charge) on the same grid -- the grid
      !! depends on geometry and radii only -- and the indices are the same
      !! combinations of the three charge sets, `trc_fukui_indices`. Unlike
      !! Hirshfeld's stockholder shares, CHELPG charges are not a partition
      !! of the density difference, so a CHELPG f can be negative; the sum
      !! rule (each of f+ and f- sums to one) still holds, because the fit
      !! is constrained to the molecular charge. TRC_ERR_BADARG for any other
      !! `scheme`. Same statuses and collective-call rule as
      !! `trc_fukui_hirshfeld`; the C ABI is unchanged.
      type(c_ptr), value :: handle
      character(len=*), intent(in) :: scheme
      real(c_double), intent(out) :: f_plus(*), f_minus(*), f_zero(*)
      real(c_double), intent(out) :: q_n(*), q_np1(*), q_nm1(*)
      integer(c_int) :: status

      type(context_box), pointer :: cx
      type(error_t) :: err
      real(dp), allocatable :: q_neutral(:), q_anion(:), q_cation(:)
      real(dp), allocatable :: fp(:), fm(:), fz(:)
      real(dp), allocatable :: d0(:, :, :), ref_dguess(:, :, :)
      integer :: ref_charge, ref_multiplicity, ref_guess_kind, nelec, ion_guess_kind
      integer(c_int) :: st, fail_status
      logical :: failed
      character(len=256) :: fail_message
      character(len=:), allocatable :: tag

      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (symmetry_wanted(cx)) then
         if (sym_lenient(cx)) then
            call sym_to_c1(handle, cx, "Fukui indices", .true.)
         else
            cx%message = "trc_fukui_hirshfeld: symmetry is not supported with Fukui indices yet; use symmetry = off"
            status = TRC_ERR_UNSUPPORTED
            return
         end if
      end if

      tag = "trc_fukui_"//trim(scheme)
      if (scheme /= "hirshfeld" .and. scheme /= "chelpg") then
         status = TRC_ERR_BADARG
         cx%message = "trc_fukui_scheme: unknown population scheme '"//trim(scheme)// &
                      "': use hirshfeld or chelpg"
         return
      end if

      status = TRC_ERR_STATE
      if (.not. cx%scf_ok .or. .not. cx%res%converged) then
         cx%message = trim(tag)//": run a converged SCF first"
         return
      end if

      status = TRC_ERR_BADARG
      if (cx%multiplicity /= 1) then
         cx%message = trim(tag)//": Fukui indices need a closed-shell neutral "// &
                      "(multiplicity 1); this handle's multiplicity is "// &
                      trim(itoa(cx%multiplicity))//", and its ions would not both be doublets"
         return
      end if
      nelec = nint(sum(cx%at_z)) - cx%charge
      if (nelec < 2) then
         cx%message = trim(tag)//": fewer than two electrons; no closed shell to "// &
                      "remove one from"
         return
      end if

      call fukui_stage_label(cx, "N (reference, the SCF above)", cx%charge, nelec)
      call state_scheme_charges(cx, scheme, q_neutral, err)
      if (err%has_error()) then
         status = scheme_status(scheme, err)
         cx%message = trim(tag)//": the neutral's charges: "//err%get_message()
         return
      end if

      ! Save the reference state -- trc_run_hessian's own pattern, below.
      ref_charge = cx%charge
      ref_multiplicity = cx%multiplicity
      allocate (d0, source=cx%res%dmat)
      ref_guess_kind = cx%guess_kind
      if (ref_guess_kind == TRC_GUESS_GIVEN .and. allocated(cx%dguess)) then
         allocate (ref_dguess, source=cx%dguess)
      end if
      ! The ions start from the handle's own guess kind, with two changes:
      ! SAD becomes SADQ (the charged-atom guess, the CLI's own default for
      ! any ion), and a stored density (GIVEN, PROJECTED) belongs to the
      ! neutral, so the ions fall back to GWH, mqc's own unseeded default.
      select case (ref_guess_kind)
      case (TRC_GUESS_SAD)
         ion_guess_kind = TRC_GUESS_SADQ
      case (TRC_GUESS_GIVEN, TRC_GUESS_PROJECTED)
         ion_guess_kind = TRC_GUESS_GWH
      case default
         ion_guess_kind = ref_guess_kind
      end select

      failed = .false.
      fail_status = TRC_OK
      fail_message = ""

      ! The anion, N+1 electrons, a doublet, unseeded.
      call fukui_stage_label(cx, "N+1 (anion)", ref_charge - 1, nelec + 1)
      st = trc_set_charge(handle, int(ref_charge - 1, c_int), 2_c_int)
      if (st == TRC_OK) then
         cx%guess_kind = ion_guess_kind
         st = trc_run_scf(handle)
      end if
      if (st /= TRC_OK .or. .not. cx%res%converged) then
         failed = .true.
         fail_status = merge(TRC_ERR_NOCONV, st, st == TRC_OK)
         fail_message = trim(tag)//": the anion (N+1): "//trim(cx%message)
      else
         call state_scheme_charges(cx, scheme, q_anion, err)
         if (err%has_error()) then
            failed = .true.
            fail_status = scheme_status(scheme, err)
            fail_message = trim(tag)//": the anion's charges: "//err%get_message()
         end if
      end if

      ! The cation, N-1 electrons, a doublet.
      if (.not. failed) then
         call fukui_stage_label(cx, "N-1 (cation)", ref_charge + 1, nelec - 1)
         st = trc_set_charge(handle, int(ref_charge + 1, c_int), 2_c_int)
         if (st == TRC_OK) then
            cx%guess_kind = ion_guess_kind
            st = trc_run_scf(handle)
         end if
         if (st /= TRC_OK .or. .not. cx%res%converged) then
            failed = .true.
            fail_status = merge(TRC_ERR_NOCONV, st, st == TRC_OK)
            fail_message = trim(tag)//": the cation (N-1): "//trim(cx%message)
         else
            call state_scheme_charges(cx, scheme, q_cation, err)
            if (err%has_error()) then
               failed = .true.
               fail_status = scheme_status(scheme, err)
               fail_message = trim(tag)//": the cation's charges: "//err%get_message()
            end if
         end if
      end if

      if (.not. failed) then
         call trc_fukui_indices(q_neutral, q_anion, q_cation, fp, fm, fz, err)
         if (err%has_error()) then
            failed = .true.
            fail_status = TRC_ERR_BADARG
            fail_message = trim(tag)//": "//err%get_message()
         end if
      end if

      ! Restore the reference state regardless of success or failure --
      ! trc_run_hessian's own pattern (same file): cx%res has to match
      ! cx%charge/cx%multiplicity again, not merely the two scalar fields.
      st = trc_set_charge(handle, int(ref_charge, c_int), int(ref_multiplicity, c_int))
      cx%guess_kind = TRC_GUESS_GIVEN
      cx%dguess = d0
      st = trc_run_scf(handle)
      cx%guess_kind = ref_guess_kind
      if (ref_guess_kind == TRC_GUESS_GIVEN .and. allocated(ref_dguess)) then
         cx%dguess = ref_dguess
      else if (allocated(cx%dguess)) then
         deallocate (cx%dguess)
      end if

      if (failed) then
         cx%message = fail_message
         if (st /= TRC_OK) then
            cx%message = trim(fail_message)//"; restoring the reference SCF then failed too"
         end if
         status = fail_status
         return
      end if
      if (st /= TRC_OK) then
         cx%message = trim(tag)//": the ions converged, but restoring the reference "// &
                      "SCF did not reconverge: "//trim(cx%message)
         status = st
         return
      end if

      f_plus(1:size(fp)) = real(fp, c_double)
      f_minus(1:size(fm)) = real(fm, c_double)
      f_zero(1:size(fz)) = real(fz, c_double)
      q_n(1:size(q_neutral)) = real(q_neutral, c_double)
      q_np1(1:size(q_anion)) = real(q_anion, c_double)
      q_nm1(1:size(q_cation)) = real(q_cation, c_double)
      status = TRC_OK
   end function trc_fukui_scheme

   subroutine fukui_stage_label(cx, stage, charge, nelec)
      !! One log line naming the Fukui SCF stage about to run (or, for N,
      !! already run), so a log with three SCF tables says which is which.
      !! "Anion" and "cation" are relative to the reference: for a reference
      !! of charge -1, N+1 is the dianion and N-1 the neutral. Rank 0 only,
      !! as the SCF tables it heads are.
      type(context_box), intent(in) :: cx
      character(len=*), intent(in) :: stage
      integer, intent(in) :: charge, nelec
      if (.not. cx%log_root) return
      call global_logger%info("")
      call global_logger%info("   Fukui: "//stage//" SCF -- charge "//to_string(charge)// &
                              ", "//to_string(nelec)//" electrons")
   end subroutine fukui_stage_label


   subroutine state_scheme_charges(cx, scheme, q, error)
      !! The charges of the converged density THIS context holds, by
      !! `scheme` ("hirshfeld" or "chelpg"): `trc_fukui_scheme` calls it at
      !! each of N, N+1 and N-1. CHELPG is constrained to `cx%charge`, which
      !! `trc_set_charge` has already moved to the state being analysed.
      !! `inout` for state_hirshfeld_charges, which may rebuild the
      !! input-frame basis of a symmetric run.
      type(context_box), intent(inout) :: cx
      character(len=*), intent(in) :: scheme
      real(dp), allocatable, intent(out) :: q(:)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: d_total_cart(:, :)

      if (scheme == "chelpg") then
         call state_total_density_cart(cx, d_total_cart)
         call trc_chelpg_charges_from(cx%bb%b, d_total_cart, real(cx%charge, dp), q, error)
      else
         call state_hirshfeld_charges(cx, q, error)
      end if
   end subroutine state_scheme_charges

   pure integer(c_int) function scheme_status(scheme, err) result(status)
      !! The C status for a failed charge analysis by `scheme`: CHELPG's
      !! refusals (a ghost, an element without a radius, a basis above the
      !! potential-integral ceiling) are all TRC_ERR_BADARG, as in
      !! `trc_chelpg_charges`; Hirshfeld's go through `hirshfeld_status`.
      character(len=*), intent(in) :: scheme
      type(error_t), intent(in) :: err
      if (scheme == "chelpg") then
         status = TRC_ERR_BADARG
      else
         status = hirshfeld_status(err)
      end if
   end function scheme_status

   pure integer(c_int) function hirshfeld_status(err) result(status)
      !! The C status for a failed Hirshfeld analysis: the data file is the
      !! environment's to fix (TRC_ERR_STATE), anything else is the
      !! molecule (an element outside H-Kr, TRC_ERR_BADARG).
      type(error_t), intent(in) :: err
      if (err%code == ERROR_IO) then
         status = TRC_ERR_STATE
      else
         status = TRC_ERR_BADARG
      end if
   end function hirshfeld_status

   function trc_mo_coefficients(handle, cmo) result(status) bind(c, name="trc_mo_coefficients")
      !! After a symmetric run reported in the input frame the orbitals are
      !! rotated back exactly (C_in = D C_std, trc_sym_frame).
      !!
      !! CONTRAVARIANT under trc_set_ao_norm, on the AO (row) index only:
      !! C_out = N^-1 C_terco per spin slice when UNIT -- see trc_density
      !! for why this scales a copy, not `cx%res%cmo` itself.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: cmo(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      real(dp), allocatable :: c(:, :, :), nrm(:)
      integer :: n, ns, s
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      n = scf_space_nao(cx%bb)
      ns = cx%res%nspin
      c = cx%res%cmo
      call to_input_orbitals(cx, c)
      if (cx%bb%ao_norm_kind == TRC_AO_NORM_UNIT) then
         allocate (nrm(n))
         call ao_norm_vector(cx%bb%b%nshell, cx%bb%b%sh_l, cx%bb%b%sh_ao, n, cx%bb%ao_norm_kind, nrm)
         do s = 1, ns
            call ao_norm_scale_contra_row(nrm, c(:, :, s))
         end do
         deallocate (nrm)
      end if
      cmo(1:n*n*ns) = real(reshape(c, [n*n*ns]), c_double)
      status = TRC_OK
   end function trc_mo_coefficients

   function trc_mo_energies(handle, eps) result(status) bind(c, name="trc_mo_energies")
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: eps(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: n, ns
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      n = scf_space_nao(cx%bb)
      ns = cx%res%nspin
      eps(1:n*ns) = real(reshape(cx%res%eps, [n*ns]), c_double)
      status = TRC_OK
   end function trc_mo_energies

   function trc_rimp2_energy(handle, e_os, e_ss) result(status) bind(c, name="trc_rimp2_energy")
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: e_os, e_ss
      integer(c_int) :: status
      type(context_box), pointer :: cx
      e_os = 0.0_c_double
      e_ss = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%rimp2_ok) return
      call rimp2_settle(cx)
      e_os = real(cx%e_os, c_double)
      e_ss = real(cx%e_ss, c_double)
      status = TRC_OK
   end function trc_rimp2_energy

   function trc_set_symmetry(handle, group, tol) result(status) bind(c, name="trc_set_symmetry")
      !! Point-group symmetry for the SCF (ABI 1.23). Off by default: a fresh
      !! context's request is "off" ("default" is a name for it), so nothing
      !! changes until a caller asks. "on" (or "auto") asks for the largest
      !! Abelian group of the molecule, D2h or a subgroup (symmetric and
      !! spherical tops and linear molecules use their largest Abelian
      !! subgroup), reports in the caller's input frame and runs in C1, with
      !! one log line, where the symmetric SCF is not supported. A group name
      !! is strict, and must be the detected group
      !! or a subgroup of it (else trc_run_scf refuses). `tol` is the geometry
      !! tolerance in Bohr, or 0 for the default (1e-5). With a group other
      !! than C1, trc_run_scf moves the molecule to the symmetrised, oriented
      !! standard frame and runs the SCF, and any gradient, there; trc_geometry,
      !! trc_gradient, trc_mo_coefficients, trc_density and the borrowed
      !! handles report that frame for a named group and the input frame for
      !! "on"/"auto" (trc_set_symmetry_report_frame overrides).
      !! A named group is refused at the run, not here, for: density
      !! fitting, PCM, fractional occupations, SOSCF, more than one rank, a
      !! given or projected guess, RI-MP2, CPHF/CPKS, the Hessian, Fukui
      !! indices and restarts; an on/auto request falls back to C1 there.
      !! A request longer than 32 characters is refused.
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: group(*)
      real(c_double), value :: tol
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(trc_sym_request_t) :: req
      type(error_t) :: err
      character(len=32) :: text
      integer :: i
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      text = ""
      status = TRC_ERR_BADARG
      do i = 1, len(text)
         if (group(i) == c_null_char) exit
         text(i:i) = group(i)
      end do
      if (i > len(text)) then
         if (group(i) /= c_null_char) then
            call refuse(cx, "trc_set_symmetry: the request is longer than "//to_string(len(text))//" characters")
            return
         end if
      end if
      if (tol < 0.0_c_double) then
         call refuse(cx, "trc_set_symmetry: tol is a distance in Bohr and cannot be negative")
         return
      end if
      req = cx%sym_req
      call sym_run_parse_request(trim(text), req, err)
      if (err%has_error()) then
         call refuse(cx, "trc_set_symmetry: "//err%get_message())
         return
      end if
      if (tol > 0.0_c_double) req%tol = real(tol, dp)
      cx%sym_req = req
      cx%sym_suppressed = .false.
      cx%sym_frame_ok = .false.
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_symmetry

   function trc_set_symmetry_skeleton(handle, on) result(status) bind(c, name="trc_set_symmetry_skeleton")
      !! Under a symmetry request (trc_set_symmetry), force the Fock matrix
      !! AND the four-centre gradient to be built from the orbit
      !! representatives of the integral quartets and symmetrized (on = 1), or
      !! force the full builds and symmetrize those (on = 0); on = -1 hands the
      !! choice back to the size rule (trc_sym_run's sym_run_skeleton_size_rule),
      !! which is also the choice without this call. Any other value is refused
      !! (TRC_ERR_BADARG). TRC_SYM_SKELETON=0/1 in the environment overrides
      !! all three. One verdict covers both builds, because both grow rather
      !! than shrink on a molecule whose every pair orbit is a singleton. The
      !! same SCF and the same gradient either way, to round-off; only the
      !! number of integrals computed differs. No effect without a group other
      !! than C1, with density fitting or over more than one rank (those take
      !! the full build).
      type(c_ptr), value :: handle
      integer(c_int), value :: on
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      if (sym_run_skeleton_request(int(on)) < 0) then
         call refuse(cx, "trc_set_symmetry_skeleton: on must be -1 (the size rule), 0 (off) or 1 (on)")
         status = TRC_ERR_BADARG
         return
      end if
      cx%sym_req%skeleton = sym_run_skeleton_request(int(on))
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_symmetry_skeleton

   function trc_set_symmetry_report_frame(handle, frame) result(status) bind(c, name="trc_set_symmetry_report_frame")
      !! The frame a symmetric run reports in: the geometry (trc_geometry), the
      !! gradient, the orbitals, the density and the borrowed basis/ERI handles
      !! (trc_context_basis/eri). 1 = the caller's input frame (the molecule
      !! symmetrised in it), 0 = the group's standard frame, -1 = the default:
      !! the input frame when the symmetry request is the default one, the
      !! standard frame when trc_set_symmetry asked for it. Energies, orbital
      !! energies, irrep labels, occupations and atomic charges do not depend
      !! on it.
      type(c_ptr), value :: handle
      integer(c_int), value :: frame
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_BADARG
      if (frame < -1 .or. frame > 1) then
         call refuse(cx, "trc_set_symmetry_report_frame: frame must be -1 (default), 0 (standard) or 1 (input)")
         return
      end if
      cx%sym_report = int(frame)
      status = TRC_OK
   end function trc_set_symmetry_report_frame

   function trc_symmetry_report_frame(handle, frame) result(status) bind(c, name="trc_symmetry_report_frame")
      !! The frame the getters return now: 1 = the caller's input frame (every
      !! run without symmetry, and a symmetric run reported in it), 0 = the
      !! standard frame of the group the last run used. TRC_ERR_STATE before
      !! a successful run.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: frame
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      frame = 1_c_int
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) return
      frame = merge(0_c_int, 1_c_int, cx%sym_moved .and. .not. report_input_frame(cx))
      status = TRC_OK
   end function trc_symmetry_report_frame

   function trc_set_irrep_nelec(handle, spec) result(status) bind(c, name="trc_set_irrep_nelec")
      !! Fix the electrons per irrep, as pyscf's irrep_nelec: "A'=6,A\"=2" for
      !! a restricted run (even counts), "A'=4/3,A\"=1/1" (alpha/beta) for an
      !! unrestricted one; irreps not listed hold none. An empty string
      !! restores the aufbau occupation. The labels are checked against the
      !! group when trc_run_scf runs. A gradient is refused for occupations
      !! that differ from the aufbau ones. Set, they make an on/auto request
      !! strict (refused, never run in C1, where symmetry is not supported),
      !! whether trc_set_symmetry comes before or after. A specification
      !! longer than 256 characters is refused.
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: spec(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=256) :: text
      integer :: i
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      text = ""
      do i = 1, len(text)
         if (spec(i) == c_null_char) exit
         text(i:i) = spec(i)
      end do
      if (i > len(text)) then
         if (spec(i) /= c_null_char) then
            call refuse(cx, "trc_set_irrep_nelec: the specification is longer than "//to_string(len(text))//" characters")
            status = TRC_ERR_BADARG
            return
         end if
      end if
      if (allocated(cx%sym_req%irrep_nelec)) deallocate (cx%sym_req%irrep_nelec)
      if (len_trim(text) > 0) then
         cx%sym_req%irrep_nelec = trim(text)
         ! Fixed irrep occupations only mean something in a symmetric run, so
         ! they make the request strict (`sym_lenient`), decided at the run:
         ! in whichever order trc_set_symmetry comes, and undone by "".
         cx%sym_suppressed = .false.
      end if
      call invalidate_runs(cx)
      status = TRC_OK
   end function trc_set_irrep_nelec

   function trc_symmetry_group(handle, buf, buflen) result(status) bind(c, name="trc_symmetry_group")
      !! The point group the last trc_run_scf used ("C1" when it ran without
      !! symmetry), NUL-terminated into `buf` of `buflen` chars. TRC_ERR_STATE
      !! unless a symmetry request ran.
      type(c_ptr), value :: handle
      character(kind=c_char), intent(out) :: buf(*)
      integer(c_int), value :: buflen
      integer(c_int) :: status
      status = sym_text_out(handle, 1, 0, buf, buflen)
   end function trc_symmetry_group

   function trc_symmetry_detected(handle, buf, buflen) result(status) bind(c, name="trc_symmetry_detected")
      !! The largest point group found in the geometry, before the cap to the
      !! groups this build supports (so "C2v" for water while only Cs is used).
      type(c_ptr), value :: handle
      character(kind=c_char), intent(out) :: buf(*)
      integer(c_int), value :: buflen
      integer(c_int) :: status
      status = sym_text_out(handle, 2, 0, buf, buflen)
   end function trc_symmetry_detected

   function trc_symmetry_irrep_name(handle, irrep, buf, buflen) result(status) bind(c, name="trc_symmetry_irrep_name")
      !! The name of irrep `irrep` (1-based, the order of trc_mo_irreps) of the
      !! group used. TRC_ERR_STATE unless the last run was symmetric.
      type(c_ptr), value :: handle
      integer(c_int), value :: irrep
      character(kind=c_char), intent(out) :: buf(*)
      integer(c_int), value :: buflen
      integer(c_int) :: status
      status = sym_text_out(handle, 3, int(irrep), buf, buflen)
   end function trc_symmetry_irrep_name

   function sym_text_out(handle, what, irrep, buffer, buflen) result(status)
      !! The three text getters above: 1 group used, 2 group detected, 3 irrep name.
      type(c_ptr), value :: handle
      integer, intent(in) :: what, irrep
      character(kind=c_char), intent(out) :: buffer(*)
      integer(c_int), value :: buflen
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=3) :: text
      integer :: i, n
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%sym_ran .or. .not. cx%scf_ok) return
      select case (what)
      case (1)
         text = cx%sym_used
      case (2)
         text = cx%sym_geom%detected
      case default
         if (.not. cx%sym_active) return
         status = TRC_ERR_BADARG
         if (irrep < 1 .or. irrep > cx%sym_geom%group%order) return
         text = cx%sym_geom%group%irrep_names(irrep)
      end select
      n = min(len_trim(text), int(buflen) - 1)
      do i = 1, n
         buffer(i) = text(i:i)
      end do
      if (buflen > 0) buffer(n + 1) = c_null_char
      status = TRC_OK
   end function sym_text_out

   function trc_symmetry_residual(handle, residual) result(status) bind(c, name="trc_symmetry_residual")
      !! The largest displacement (Bohr) symmetrisation made to any atom of the
      !! input geometry; 0 for C1.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: residual
      integer(c_int) :: status
      type(context_box), pointer :: cx
      residual = 0.0_c_double
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%sym_ran) return
      residual = real(cx%sym_geom%residual, c_double)
      status = TRC_OK
   end function trc_symmetry_residual

   function trc_symmetry_frame(handle, rot, shift) result(status) bind(c, name="trc_symmetry_frame")
      !! The orientation of the standard frame: x_std = rot (x - shift) for an
      !! input-frame point x (Bohr). `rot` is 9 doubles, row-major (rot[3*i+j]);
      !! `shift` is the centre of nuclear charge, 3 doubles. The identity and
      !! zero for C1.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: rot(*), shift(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: i, j
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%sym_ran) return
      do i = 1, 3
         do j = 1, 3
            rot(3*(i - 1) + j) = real(cx%sym_geom%rot(i, j), c_double)
         end do
         shift(i) = real(cx%sym_geom%shift(i), c_double)
      end do
      status = TRC_OK
   end function trc_symmetry_frame

   function trc_symmetry_nirrep(handle, nirrep) result(status) bind(c, name="trc_symmetry_nirrep")
      !! The number of irreps of the group used. TRC_ERR_STATE unless the last
      !! run was symmetric (group other than C1).
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: nirrep
      integer(c_int) :: status
      type(context_box), pointer :: cx
      nirrep = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%sym_active .or. .not. cx%scf_ok) return
      nirrep = int(cx%sym_geom%group%order, c_int)
      status = TRC_OK
   end function trc_symmetry_nirrep

   function trc_symmetry_irrep_dim(handle, dim) result(status) bind(c, name="trc_symmetry_irrep_dim")
      !! The number of symmetry-adapted basis functions of each irrep
      !! (trc_symmetry_nirrep entries), summing to trc_nao.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: dim(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%sym_active .or. .not. cx%scf_ok) return
      dim(1:size(cx%sym_irrep_dim)) = int(cx%sym_irrep_dim, c_int)
      status = TRC_OK
   end function trc_symmetry_irrep_dim

   function trc_mo_irreps(handle, irreps) result(status) bind(c, name="trc_mo_irreps")
      !! The irrep of each molecular orbital, 1-based into the irrep order of
      !! trc_symmetry_irrep_name, laid out like trc_mo_energies ((nao, nspin),
      !! column-major); 0 for an orbital canonical orthogonalisation dropped.
      !! TRC_ERR_STATE unless the last run was symmetric.
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: irreps(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: n, ns
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%sym_active .or. .not. cx%scf_ok) return
      if (.not. allocated(cx%res%mo_irrep)) return
      n = scf_space_nao(cx%bb)
      ns = cx%res%nspin
      irreps(1:n*ns) = int(reshape(cx%res%mo_irrep(1:n, 1:ns), [n*ns]), c_int)
      status = TRC_OK
   end function trc_mo_irreps

   function trc_geometry(handle, xyz) result(status) bind(c, name="trc_geometry")
      !! The geometry the context holds now, atom-major Bohr (3*natm): the
      !! input, or after a symmetric run the symmetrised geometry in the
      !! frame the results are reported in (trc_symmetry_report_frame): the
      !! caller's input frame by default, the group's standard frame under an
      !! explicit trc_set_symmetry request.
      type(c_ptr), value :: handle
      real(c_double), intent(out) :: xyz(*)
      integer(c_int) :: status
      type(context_box), pointer :: cx
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_mol) return
      xyz(1:3*cx%natm) = real(reshape(geometry_for_report(cx), [3*cx%natm]), c_double)
      status = TRC_OK
   end function trc_geometry

   function trc_message(handle, buf, buflen) result(status) bind(c, name="trc_message")
      !! The last message, NUL-terminated into `buf` of `buflen` chars.
      type(c_ptr), value :: handle
      character(kind=c_char), intent(out) :: buf(*)
      integer(c_int), value :: buflen
      integer(c_int) :: status
      type(context_box), pointer :: cx
      integer :: i, n
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      n = min(len_trim(cx%message), int(buflen) - 1)
      do i = 1, n
         buf(i) = cx%message(i:i)
      end do
      if (buflen > 0) buf(n + 1) = c_null_char
      status = TRC_OK
   end function trc_message

   function trc_timing_count(handle, n) result(status) bind(c, name="trc_timing_count")
      !! The number of entries trc_timing lists for the context's last run,
      !! so a caller loops index = 0 .. n-1 and never has to read an error
      !! as the end of the list. TRC_ERR_STATE before any SCF has run
      !! (or after a setter invalidated it), TRC_ERR_UNSUPPORTED if the
      !! run has more entries than the library lists (never a shortened list).
      type(c_ptr), value :: handle
      integer(c_int), intent(out) :: n
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=TRC_TIMING_NAME_MAX) :: names(MAX_TIMINGS)
      real(dp) :: vals(MAX_TIMINGS)
      integer :: m
      logical :: overflow
      n = 0
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) then
         cx%message = "trc_timing_count: run the SCF first"
         return
      end if
      call collect_timings(cx, names, vals, m, overflow)
      if (overflow) then
         status = TRC_ERR_UNSUPPORTED
         cx%message = "trc_timing_count: the run has more timings than the library lists ("// &
                      to_string(MAX_TIMINGS)//") or a name longer than TRC_TIMING_NAME_MAX"
         return
      end if
      n = int(m, c_int)
      status = TRC_OK
   end function trc_timing_count

   function trc_timing(handle, index, name, name_len, value) result(status) bind(c, name="trc_timing")
      !! The stage times of the context's last run, one named value per call,
      !! in the order the stages ran: `index` counts from 0 up to
      !! trc_timing_count - 1, `name` receives a NUL-terminated dotted name
      !! ("scf.fock_first", "rimp2.step.cholesky", ...) in `name_len` chars,
      !! `value` the seconds, or a count when the last name component starts
      !! with "n_". A buffer of TRC_TIMING_NAME_MAX chars always suffices;
      !! a shorter one that cannot hold the name and its NUL is refused with
      !! TRC_ERR_BADARG (trc_message says the length needed), never cut.
      !! An index outside 0 .. n-1 is TRC_ERR_BADARG too. Only stages the run
      !! had are listed: "scf.*" after trc_run_scf, "dft.*" with a functional,
      !! "dfjk.*" with density fitting, "pcm.*" with a continuum, "rimp2.*"
      !! once the RI-MP2 energy step of the latest trc_run_rimp2 has run (not
      !! when a gradient took the pair energies from its amplitudes).
      !! TRC_ERR_STATE before any SCF. The times are the library's own timers
      !! (the ones the verbose tables print): each Fock, XC and step-table
      !! timer stops after a synchronous device call or an explicit device
      !! wait. A new method adds names under its own prefix; no existing name
      !! changes.
      type(c_ptr), value :: handle
      integer(c_int), value :: index, name_len
      character(kind=c_char), intent(out) :: name(*)
      real(c_double), intent(out) :: value
      integer(c_int) :: status
      type(context_box), pointer :: cx
      character(len=TRC_TIMING_NAME_MAX) :: names(MAX_TIMINGS)
      real(dp) :: vals(MAX_TIMINGS)
      integer :: n, i, nc
      logical :: overflow
      value = 0.0_c_double
      if (name_len > 0) name(1) = c_null_char
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%scf_ok) then
         cx%message = "trc_timing: run the SCF first"
         return
      end if
      call collect_timings(cx, names, vals, n, overflow)
      if (overflow) then
         status = TRC_ERR_UNSUPPORTED
         cx%message = "trc_timing: the run has more timings than the library lists ("// &
                      to_string(MAX_TIMINGS)//") or a name longer than TRC_TIMING_NAME_MAX"
         return
      end if
      status = TRC_ERR_BADARG
      if (index < 0 .or. index >= n) then
         cx%message = "trc_timing: index "//to_string(int(index))//" is outside 0 .. "//to_string(n - 1)
         return
      end if
      nc = len_trim(names(index + 1))
      if (name_len < nc + 1) then
         cx%message = "trc_timing: name_len "//to_string(int(name_len))//" cannot hold '"// &
                      trim(names(index + 1))//"'; it needs "//to_string(nc + 1)// &
                      " (TRC_TIMING_NAME_MAX always suffices)"
         return
      end if
      do i = 1, nc
         name(i) = names(index + 1)(i:i)
      end do
      name(nc + 1) = c_null_char
      value = real(vals(index + 1), c_double)
      status = TRC_OK
   end function trc_timing

   subroutine collect_timings(cx, names, vals, n, overflow)
      !! `trc_timing`'s list, built on demand from what the last run left in
      !! the context. Stages the run did not have are left out. `overflow`:
      !! an entry did not fit (too many, or a name longer than `names`);
      !! the callers turn it into an error instead of a shortened list.
      type(context_box), intent(in) :: cx
      character(len=*), intent(out) :: names(:)
      real(dp), intent(out) :: vals(:)
      integer, intent(out) :: n
      logical, intent(out) :: overflow
      integer :: k
      character(len=24), allocatable :: dnames(:)
      real(dp), allocatable :: dt(:)
      n = 0
      overflow = .false.
      ! A result loaded from a file (trc_load_scf) ran no loop: wall is 0.
      if (cx%res%timings%wall > 0.0_dp) then
         associate (tm => cx%res%timings)
            call add_timing("scf.wall", tm%wall)
            call add_timing("scf.setup", tm%setup)
            call add_timing("scf.n_iterations", real(cx%res%iterations, dp))
            call add_timing("scf.n_fock_builds", real(tm%n_fock, dp))
            call add_timing("scf.fock_first", tm%fock_first)
            call add_timing("scf.fock_total", tm%fock_total)
            if (tm%n_fock >= 2) then
               call add_timing("scf.fock_mean_after_first", (tm%fock_total - tm%fock_first)/real(tm%n_fock - 1, dp))
            end if
            if (tm%has_grid) then
               call add_timing("dft.grid", tm%grid)
               call add_timing("dft.xc", tm%xc)
               if (tm%has_vv10) call add_timing("dft.vv10", tm%vv10)
            end if
            if (tm%has_df) then
               call add_timing("dfjk.total", tm%fock_total)
               call cx%dfjk%step_times(dnames, dt)
               if (allocated(dt)) then
                  do k = 1, size(dt)
                     call add_timing("dfjk.step."//trim(timing_key(dnames(k))), dt(k))
                  end do
               end if
            end if
            if (tm%has_pcm) then
               call add_timing("pcm.setup", tm%pcm_setup)
               call add_timing("pcm.per_iteration", tm%pcm_total/real(max(1, cx%res%iterations), dp))
               call add_timing("pcm.total", tm%pcm_total)
            end if
         end associate
      end if
      if (cx%tddft_ok .and. allocated(cx%td%td%step_t)) then
         ! The density-fitted excitation solve's step table; the four-centre one has none.
         call add_timing("tddft.total", sum(cx%td%td%step_t))
         do k = 1, size(cx%td%td%step_t)
            call add_timing("tddft.step."//trim(timing_key(cx%td%td%step_names(k))), cx%td%td%step_t(k))
         end do
      end if
      if (cx%rimp2_ok .and. cx%rimp2_timed) then
         call add_timing("rimp2.total", cx%rimp2_t_total)
         do k = 1, size(cx%rimp2_step_t)
            call add_timing("rimp2.step."//trim(timing_key(cx%rimp2_step_name(k))), cx%rimp2_step_t(k))
         end do
      end if

   contains

      subroutine add_timing(key, t)
         character(len=*), intent(in) :: key
         real(dp), intent(in) :: t
         if (n >= size(vals) .or. len(key) > len(names)) then
            overflow = .true.
            return
         end if
         n = n + 1
         names(n) = key
         vals(n) = t
      end subroutine add_timing

   end subroutine collect_timings

   pure function timing_key(label) result(key)
      !! A step table's printed label as a JSON-friendly key: lower case,
      !! every run of other characters one underscore ("metric (P|Q)" ->
      !! "metric_p_q").
      character(len=*), intent(in) :: label
      character(len=len(label)) :: key
      integer :: i, m
      logical :: sep
      character :: ch
      key = ""
      m = 0
      sep = .false.
      do i = 1, len_trim(label)
         ch = label(i:i)
         if (ch >= "A" .and. ch <= "Z") ch = achar(iachar(ch) + 32)
         if ((ch >= "a" .and. ch <= "z") .or. (ch >= "0" .and. ch <= "9")) then
            if (sep .and. m > 0) then
               m = m + 1
               key(m:m) = "_"
            end if
            m = m + 1
            key(m:m) = ch
            sep = .false.
         else
            sep = .true.
         end if
      end do
   end function timing_key

   function trc_context_basis(handle, basis) result(status) bind(c, name="trc_context_basis")
      !! ---- borrowed handles for the Fock family ------------------------------
      !! The basis handle inside the context: BORROWED, never destroyed by
      !! the caller, valid until the context is destroyed or the basis reset.
      !! After a symmetric run whose results are reported in the input frame
      !! (an on/auto request) it is a copy of the basis on the input-frame
      !! centres, so that it goes with trc_density, trc_mo_coefficients and
      !! trc_geometry; it is rebuilt after the geometry changes. A handle
      !! borrowed BEFORE such a run is the context's own basis, whose centres
      !! the run moved to the standard frame.
      !! Refused (TRC_ERR_STATE) while an effective core potential is
      !! attached: a basis handle cannot carry it, so trc_scf/trc_compute_1e
      !! on it would leave the core potential out.
      type(c_ptr), value :: handle
      type(c_ptr), intent(out) :: basis
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(basis_box), pointer :: bp
      basis = c_null_ptr
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_basis) return
      ! The borrowed handle carries the shells and the (reduced) charges but
      ! not the ECP: trc_scf/trc_compute_1e on it would run the valence-only
      ! basis with no core potential. Nothing reaches U_ECP through a basis
      ! handle, so it is not lent while one is attached.
      if (cx%ecp%has_ecp) then
         call refuse(cx, "trc_context_basis: an effective core potential is attached, and a basis "// &
                     "handle cannot carry it (trc_scf/trc_compute_1e on it would leave U_ECP out) -- "// &
                     "run through the context (trc_run_scf) instead")
         return
      end if
      ! Through a pointer: a component of the box has no TARGET attribute of
      ! its own, and c_loc of it is what nvfortran warns about.
      bp => cx%bb
      if (report_input_frame(cx)) then
         ! The orbitals and the density are reported in the input frame, so the
         ! basis they go with is the input-frame one: the same shells, centred
         ! on the symmetrised input-frame coordinates.
         call refresh_input_basis(cx)
         bp => cx%bb_in
      end if
      basis = c_loc(bp)
      status = TRC_OK
   end function trc_context_basis

   subroutine refresh_input_basis(cx)
      !! `cx%bb_in`: a copy of the held basis with the centres in the input
      !! frame, built on first use. It is dropped whenever the geometry or the
      !! basis changes (`drop_input_frame_handles`), so a later call only
      !! brings the AO normalisation up to date; the box and its arrays keep
      !! their addresses, which a borrowed handle and the ERI context built on
      !! them depend on.
      type(context_box), intent(inout) :: cx
      real(dp), allocatable :: r_in(:, :)
      integer :: a
      if (allocated(cx%bb_in)) then
         cx%bb_in%ao_norm_kind = cx%bb%ao_norm_kind
         return
      end if
      allocate (cx%bb_in)
      cx%bb_in%b = cx%bb%b
      cx%bb_in%b%on_device = .false.
      cx%bb_in%ao_norm_kind = cx%bb%ao_norm_kind
      r_in = geometry_for_report(cx)
      do a = 1, cx%natm
         call move_basis_centre(cx%bb_in%b, a, r_in(:, a))
      end do
      call cx%bb_in%b%to_device()
   end subroutine refresh_input_basis

   function trc_context_eri(handle, eri) result(status) bind(c, name="trc_context_eri")
      !! The ERI context at the context's screening threshold, built on first
      !! use. BORROWED, as trc_context_basis.
      type(c_ptr), value :: handle
      type(c_ptr), intent(out) :: eri
      integer(c_int) :: status
      type(context_box), pointer :: cx
      type(eri_box), pointer :: ep
      type(comm_t) :: comm
      logical :: collective
      eri = c_null_ptr
      status = TRC_ERR_NULL
      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, cx)
      status = TRC_ERR_STATE
      if (.not. cx%have_basis) return
      if (report_input_frame(cx)) then
         call input_frame_eri(cx, ep, status)
         if (status == TRC_OK) eri = c_loc(ep)
         return
      end if
      if (.not. allocated(cx%eb)) then
         allocate (cx%eb)
         call trc_build_comm(cx%fcomm, comm, collective, status)
         if (status /= TRC_OK) then
            deallocate (cx%eb)
            return
         end if
         if (collective) then
            call cx%eb%e%build(cx%bb%b, cx%opts%eri_thresh, comm, batch_res=cx%opts%batch_res, &
                              decontract=cx%opts%decontract)
         else
            call cx%eb%e%build(cx%bb%b, cx%opts%eri_thresh, batch_res=cx%opts%batch_res, &
                              decontract=cx%opts%decontract)
         end if
      end if
      ep => cx%eb
      eri = c_loc(ep)
      status = TRC_OK
   end function trc_context_eri

   subroutine input_frame_eri(cx, ep, status)
      !! The ERI context of the input-frame basis (trc_context_basis), built on
      !! first use and dropped when the geometry or the basis changes.
      type(context_box), intent(inout), target :: cx
      type(eri_box), pointer, intent(out) :: ep
      integer(c_int), intent(out) :: status
      type(comm_t) :: comm
      logical :: collective
      status = TRC_OK
      if (.not. allocated(cx%eb_in)) then
         call refresh_input_basis(cx)
         allocate (cx%eb_in)
         call trc_build_comm(cx%fcomm, comm, collective, status)
         if (status /= TRC_OK) then
            deallocate (cx%eb_in)
            return
         end if
         if (collective) then
            call cx%eb_in%e%build(cx%bb_in%b, cx%opts%eri_thresh, comm, batch_res=cx%opts%batch_res)
         else
            call cx%eb_in%e%build(cx%bb_in%b, cx%opts%eri_thresh, batch_res=cx%opts%batch_res)
         end if
      end if
      ep => cx%eb_in
   end subroutine input_frame_eri

end module trc_capi
