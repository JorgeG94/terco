#
# The unit tests: what `ctest --test-dir build` runs (test/CMakeLists.txt says
# what belongs here and what goes to validation/). Paths are relative to test/.
#
enable_testing()
# Keep the executables in build/test/, where they were before the suites split.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${TERCO_TEST_BINARY_DIR})

#
# Correctness with NOTHING external: closed forms and identities.
#
# Runs first because it is the one that can run anywhere. The oracle-backed
# checks below are stronger evidence -- an independent implementation catches
# a shared misunderstanding that an identity cannot -- but they need a 6 MB
# recorded file, and pyscf, and someone with neither should still be able to
# tell whether this library works.
#
terco_add_check(check_selftest check_selftest.F90)
target_link_libraries(check_selftest PRIVATE test-drive::test-drive)
#
# trc_linalg's shape-inferred forms (gemm_mat, dot_2d/3d, syev_mat, sandwich,
# density) against the raw forms they must stay bitwise identical to -- see
# check_linalg_mat.F90's own header. No basis, no pyscf: it is dense linear
# algebra, not integrals.
#
terco_add_check(check_linalg_mat check_linalg_mat.F90)
target_link_libraries(check_linalg_mat PRIVATE test-drive::test-drive)
# The imaginary-frequency response's nodes, dense solver, assembly and memory rule on small model matrices (check_imagfreq_dense.F90's header).
terco_add_check(check_imagfreq_dense check_imagfreq_dense.F90)
target_link_libraries(check_imagfreq_dense PRIVATE test-drive::test-drive)
# The first and second moments behind its drives and the localisation, s to f, against pyscf (check_moments.F90's header).
terco_add_check(check_moments check_moments.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_moments PRIVATE test-drive::test-drive)
# Foster-Boys sweeps, orbital order, centroid shifts and memory rule on small model matrices (check_localize.F90's header).
terco_add_check(check_localize check_localize.F90)
target_link_libraries(check_localize PRIVATE test-drive::test-drive)
# The EFP2 interaction energy of fragments, from potentials in test/efp/, against metalquicha's (check_efp_energy.F90's header).
terco_add_check(check_efp_energy check_efp_energy.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_efp_energy PRIVATE test-drive::test-drive terco_test_basis)
# Its gradient, term by term, against finite differences of that energy (check_efp_gradient.F90's header).
terco_add_check(check_efp_gradient check_efp_gradient.F90)
target_link_libraries(check_efp_gradient PRIVATE test-drive::test-drive terco_test_basis)
# trc_contract's reorderings and pairwise contractions against plain loops (see check_contract.F90's header).
terco_add_check(check_contract check_contract.F90)
target_link_libraries(check_contract PRIVATE test-drive::test-drive)
# The McMurchie-Davidson J engine against the Fock build's own J.
terco_add_check(check_mdj check_mdj.F90 NEEDS_BASIS)
target_link_libraries(check_mdj PRIVATE test-drive::test-drive)
# The RI-MP2 Hessian's fitted derivative integrals against differences of trc_df_3c and trc_df_2c.
terco_add_check(check_df_hess_integrals check_df_hess_integrals.F90 NEEDS_BASIS)
target_link_libraries(check_df_hess_integrals PRIVATE test-drive::test-drive)
# The same cases on the gather Hermite kernels. Only a TERCO_MDJ_GATHER_ALL
# build has them beside the symmetric default, and TRC_MDJ_SYM_LMAX=-1 selects
# them at run time (trc_mdj's sym_lmax_choice).
if(TERCO_MDJ_GATHER_ALL)
  add_test(NAME terco/check_mdj_gather COMMAND check_mdj)
  set_tests_properties(
    terco/check_mdj_gather PROPERTIES WORKING_DIRECTORY ${TERCO_TEST_SOURCE_DIR}
                                      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TRC_MDJ_SYM_LMAX=-1")
endif()
# The magnetic-field derivative integrals over gauge-including orbitals (trc_giao, trc_giao_k), element by element
# against libcint's (pyscf_refs/giao_ints.ref).
terco_add_check(check_giao_ints check_giao_ints.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_giao_ints PRIVATE test-drive::test-drive)
# The exchange-only bin launch's density screens: J blocks do not keep a
# quartet when jfac = 0, and the exchange tiles (trc_bin_tiles) prune the
# plan without dropping a quartet the kernels would keep.
terco_add_check(check_exchange_screen check_exchange_screen.F90 NEEDS_BASIS)
target_link_libraries(check_exchange_screen PRIVATE test-drive::test-drive)
# The step tables' SI-prefixed counts (2.45 PFLOP, not 2453056.2 GFLOP).
terco_add_check(check_si check_si.F90)
target_link_libraries(check_si PRIVATE test-drive::test-drive)
terco_add_check(check_progress check_progress.F90)
target_link_libraries(check_progress PRIVATE test-drive::test-drive)
# The work, rate and per-GPU arithmetic of the multi-rank RI-CCSD(T) report (src/post_hf/ccsd/trc_rccsd_report.F90):
# the job's work is the sum over every rank, not rank 0's.
terco_add_check(check_rccsd_report check_rccsd_report.F90)
target_link_libraries(check_rccsd_report PRIVATE test-drive::test-drive)
# The packed DIIS kernels of RI-CCSD (src/post_hf/ccsd/trc_rccsd_diis.F90) against plain loops over (i,j,a,b): an ifx
# miscompilation of a value computed in a do concurrent and passed by reference shows here, not in the energies.
terco_add_check(check_rccsd_diis check_rccsd_diis.F90)
target_link_libraries(check_rccsd_diis PRIVATE test-drive::test-drive)
# The staging array of the RI-CCSD transfers (src/post_hf/ccsd/trc_rccsd_xfer.F90): its size and its refusal.
terco_add_check(check_rccsd_xfer check_rccsd_xfer.F90)
target_link_libraries(check_rccsd_xfer PRIVATE test-drive::test-drive)
# AUTO's choice of ladder form (rccsd_ladder_auto_form) at the measured A100 case o 24, v 660, naux 1452: the half
# form when its working set fits the free device memory, the sizing budget when the memory is unknown. No basis.
terco_add_check(check_rccsd_ladder_select check_rccsd_ladder_select.F90)
target_link_libraries(check_rccsd_ladder_select PRIVATE test-drive::test-drive)
# The Abelian point-group tables (trc_sym_group): closure, character
# orthogonality, irrep names and order against pyscf 2.14.0's param.py.
terco_add_check(check_sym_group check_sym_group.F90)
target_link_libraries(check_sym_group PRIVATE test-drive::test-drive)
# Point-group detection, orientation and symmetrization (trc_sym_geom): water,
# HOCl and CH2Cl2 against the frames pyscf 2.14.0 picks (sym_geom_frames.ref),
# a requested subgroup on tilted axes, noisy tops, invariance, perm.
terco_add_check(check_sym_geom check_sym_geom.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_geom PRIVATE test-drive::test-drive)
# AO signed permutations and the SO basis (trc_sym_ao): U^T U = I, U^T S U and
# U^T H U block-diagonal, per-irrep SO counts against pyscf's mol.symm_orb
# (pyscf_refs/sym_so_dims.ref), Cartesian and spherical, 6-31G* and cc-pVDZ,
# and the uncontracted l = 0..3 set (skips itself below TERCO_LMAX=3).
terco_add_check(check_sym_ao check_sym_ao.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_ao PRIVATE test-drive::test-drive)
set_tests_properties(terco/check_sym_ao PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
set_target_properties(check_sym_ao PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_sym_ao)
terco_add_check(check_sym_ao_f check_sym_ao.F90 NEEDS_BASIS NEEDS_PYSCF_REF ARGS f)
target_link_libraries(check_sym_ao_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_ao_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_sym_ao_f)
set_tests_properties(terco/check_sym_ao_f PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
# The exact AO rotation between the standard frame and the user's input frame
# (trc_sym_frame): a basis built on rotated atoms has S = D^T S_in D and the
# same for T + V, Cartesian and spherical, every l up to this build's LMAX.
terco_add_check(check_sym_frame check_sym_frame.F90 NEEDS_BASIS)
target_link_libraries(check_sym_frame PRIVATE test-drive::test-drive)
# What a symmetry request means (trc_sym_run): subgroups, groups not supported
# yet, the electrons-per-irrep text and the occupation helpers. No SCF.
terco_add_check(check_sym_run check_sym_run.F90)
target_link_libraries(check_sym_run PRIVATE test-drive::test-drive)
# Shell-pair orbit tables of the skeleton Fock build (trc_sym_pairs), no integrals:
# closure, partition, the sum-of-weights identity against the full quartet
# count, orbit-invariant Q and dsh, orbit counts of the S13 prototype, on water,
# B2H6, benzene and naphthalene. Registered twice, as check_sym_ci is (_f: the
# uncontracted l = 0..3 set, skipped below TERCO_LMAX=3).
terco_add_check(check_sym_pairs check_sym_pairs.F90 NEEDS_BASIS)
target_link_libraries(check_sym_pairs PRIVATE test-drive::test-drive)
set_target_properties(check_sym_pairs PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_sym_pairs)
terco_add_check(check_sym_pairs_f check_sym_pairs.F90 NEEDS_BASIS ARGS f)
target_link_libraries(check_sym_pairs_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_pairs_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_sym_pairs_f)
set_tests_properties(terco/check_sym_pairs_f PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
# Weighted-segment fusion in the bin Fock launch (W2 of the segment-fusion
# plan): the launch count of a skeleton build equals the number of distinct
# (class, mask) groups in its plan, so no group is split by the segment weight
# as it was before W2. check_sym_fock pins eri%nwork, which fusion does not
# move, and so pins nothing about the launches.
terco_add_check(check_sym_fusion check_sym_fusion.F90 NEEDS_BASIS)
target_link_libraries(check_sym_fusion PRIVATE test-drive::test-drive)
# An active TRC_LAUNCH_CAP re-splits a class run by quartet count, which this
# check does not model, so it skips rather than asserting -- report that as a
# skip, as the check_sym_fock_* variants do, not as a pass.
set_tests_properties(terco/check_sym_fusion PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
# The basis reader refuses an element whose basis needs an effective core
# potential (def2 from Rb on) instead of running it all-electron -- see
# check_basis_ecp_refused.F90's own header.
terco_add_check(check_basis_ecp_refused check_basis_ecp_refused.F90 NEEDS_BASIS)
target_link_libraries(check_basis_ecp_refused PRIVATE test-drive::test-drive)
# The scalar ECP one-electron matrix (trc_ecp_matrix) against pyscf's
# intor('ECPscalar'), fed the same def2-svp.json -- see
# check_ecp_matrix.F90's own header for the seven molecules.
foreach(case hi_svp ih_far xe csh snh4 i2 ch3i)
  set(dump ${TERCO_TEST_BINARY_DIR}/ecp_matrix_probe_${case}.bin)
  terco_add_check(check_ecp_matrix_${case} check_ecp_matrix.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${case} ${dump})
  target_link_libraries(check_ecp_matrix_${case} PRIVATE test-drive::test-drive)
  set_target_properties(check_ecp_matrix_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${TERCO_TEST_BINARY_DIR}/mod_check_ecp_matrix_${case})
endforeach()
# The ECP matrix's 3-centre screen against the unscreened build -- see
# check_ecp_screen.F90's own header.
terco_add_check(check_ecp_screen check_ecp_screen.F90 NEEDS_BASIS)
target_link_libraries(check_ecp_screen PRIVATE test-drive::test-drive)
# The step-timing tables' layout: work/rate columns only where something
# counted -- see check_step_table_report.F90's own header.
terco_add_check(check_step_table_report check_step_table_report.F90)
target_link_libraries(check_step_table_report PRIVATE test-drive::test-drive)
# trc_constants' derived relations (ANGSTROM_TO_BOHR vs BOHR_TO_ANGSTROM,
# KB_HARTREE, HARTREE_TO_KCALMOL, HARTREE_TO_CM1, all against the OTHER
# CODATA 2018 values on the same file) and the atomic-mass tables, H/C/O/P
# and the out-of-range refusal. No basis, no pyscf: these are closed-form
# identities and a lookup table.
terco_add_check(check_constants check_constants.F90)
target_link_libraries(check_constants PRIVATE test-drive::test-drive)
#
# The staleness guard over every committed pyscf reference under
# test/pyscf_refs/ (see that directory's README.md and check_staleness.py's
# own header). Standard-library Python only -- no pyscf, no numpy -- so it
# runs in CI like every other check here, and fails loudly (not silently)
# when a reference's own recorded inputs (geometry, basis JSON, the
# Fortran source that builds a fixed density or grid, or generate.py
# itself) have changed since it was written.
#
if(Python3_FOUND)
  add_test(NAME terco/check_pyscf_refs_fresh
           COMMAND ${Python3_EXECUTABLE} ${TERCO_TEST_SOURCE_DIR}/pyscf_refs/check_staleness.py)
  set_tests_properties(
    terco/check_pyscf_refs_fresh
    PROPERTIES WORKING_DIRECTORY ${TERCO_TEST_SOURCE_DIR})
  # refhash.py's own tests: an edit to one generator restales only its
  # references, a shared helper exactly its users', a comment none.
  add_test(NAME terco/check_refhash
           COMMAND ${Python3_EXECUTABLE} ${TERCO_TEST_SOURCE_DIR}/pyscf_refs/test_refhash.py)
endif()
#
# The translated XC kernels against libxc, through the values
# test/pyscf_refs/generate.py's gen_xc_kernels() records in reference_xc.dat.
# Every derivative to second order, both spin cases, eleven decades of
# density. Needs no GPU and no pyscf to run; pyscf only to regenerate it.
#
terco_add_check(check_xc check_xc.F90)
target_link_libraries(check_xc PRIVATE test-drive::test-drive)
# The dispatcher of the second derivatives, meta-GGAs included (reference_xc.dat
# has none for them).
terco_add_check(check_xc_fxc check_xc_fxc.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_xc_fxc PRIVATE test-drive::test-drive)
# becke_partition_derivatives' O(n_atoms^2) production routine against a
# hand-kept copy of the O(n_atoms^3) implementation it replaced, over
# every point of a real water and formamide grid, both partition/adjust
# combinations trc_dft_partition.F90 offers.
terco_add_check(check_dft_partition_deriv check_dft_partition_deriv.F90 NEEDS_BASIS)
target_link_libraries(check_dft_partition_deriv PRIVATE test-drive::test-drive)
#
# Basis functions on grid points: the numerical overlap against trc_1e's
# analytic one, and the batched, screened evaluation against the unscreened
# one. (check_ao itself -- the pyscf comparison on top of it -- is
# registered further down, alongside check_mult and check_xc_energy's.)
#
# Four-centre integrals and the Fock digestion, against libfint's own numbers
# recorded in reference.dat.
terco_add_check(check_binfock check_binfock.F90)
target_link_libraries(check_binfock PRIVATE test-drive::test-drive)
# The same check with every bin split into chunks of at most 3 pairs
# (TRC_BIN_CAP; trc_bins.F90's split_large_bins). A real system only splits
# past 32768 pairs in a bin, around 14,000 basis functions; this is that
# path at a size CI can run, against the same oracle and tolerance.
add_test(NAME terco/check_binfock_split COMMAND check_binfock)
set_tests_properties(terco/check_binfock_split PROPERTIES
  WORKING_DIRECTORY ${TERCO_TEST_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_BIN_CAP=3")
# The Rys-quadrature diagonal Schwarz bound (trc_schwarz_rys.F90,
# schwarz_bounds_rys) against the HGP whole-block one it replaces
# (schwarz_bounds_hgp): same hp_* primitive-pair data, same Q, agreement
# checked to round-off. Water/formamide in cc-pVDZ on every build; water in
# cc-pVQZ (g on O) only when the build's own LMAX reaches 4.
# One ctest entry per case (the case name is the argument); the g and h ones
# self-skip below their ceiling.
add_executable(check_schwarz_rys_vs_hgp ${TERCO_TEST_SOURCE_DIR}/check_schwarz_rys_vs_hgp.F90)
target_compile_definitions(check_schwarz_rys_vs_hgp PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_schwarz_rys_vs_hgp PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io
                                                       test-drive::test-drive)
target_include_directories(check_schwarz_rys_vs_hgp PRIVATE ${CMAKE_BINARY_DIR}/modules)
foreach(case water_dz formamide_dz water_qz water_5z)
  add_test(NAME terco/check_schwarz_rys_vs_hgp_${case} COMMAND check_schwarz_rys_vs_hgp ${case})
  set_tests_properties(terco/check_schwarz_rys_vs_hgp_${case} PROPERTIES
    WORKING_DIRECTORY ${TERCO_TEST_SOURCE_DIR}
    ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
    SKIP_REGULAR_EXPRESSION "SKIP")
endforeach()
# The decontraction transform against an external answer: C^T S_p C = S and
# C^T T_p C = T, from trc_1e, which shares nothing with the four-centre path.
terco_add_check(check_decontract check_decontract.F90 NEEDS_BASIS ARGS water.xyz basis_sets/cc-pvdz.json)
target_link_libraries(check_decontract PRIVATE test-drive::test-drive)
# Second row: twelve silicon s primitives under four contraction columns, the
# case the whole exercise exists for.
add_test(NAME terco/check_decontract_si COMMAND check_decontract sih4.xyz basis_sets/cc-pvdz.json)
set_tests_properties(terco/check_decontract_si PROPERTIES WORKING_DIRECTORY ${TERCO_TEST_SOURCE_DIR}
                                                   ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")
# Geometric direct minimisation's numerical core (trc_scf_gdm.F90): the L-BFGS
# two-loop recursion against a dense BFGS update, the curvature guard, a
# convex quadratic, and the preconditioner, step-control and descent helpers.
terco_add_check(check_scf_gdm check_scf_gdm.F90)
target_link_libraries(check_scf_gdm PRIVATE test-drive::test-drive)
# build_631g against trc_basis_from_json, on water through a five-water
# cluster -- the one check allowed to call build_631g for its own basis
# (see that subroutine's comment in trc_test_basis.F90). Water through
# five waters, not one geometry: a per-shell coefficient scale error can
# still agree with the reference to several digits at a single small
# geometry, which is what let the common_fac_sp regression this check
# guards against go unnoticed before.
terco_add_check(check_basis_631g_ref check_basis_631g_ref.F90 NEEDS_BASIS)
target_link_libraries(check_basis_631g_ref PRIVATE test-drive::test-drive)
# The spherical averaging itself (trc_sad.F90's `average_atom_density`):
# determinism, block proportionality and trace preservation on a free
# O/cc-pVTZ atom's s/p/d/f shells, plus Tr(D S) = Z through the full
# trc_sad_build pipeline when this build's one-/two-electron ceiling
# reaches f (see sad_sphavg.F90's own header).
terco_add_check(sad_sphavg sad_sphavg.F90 NEEDS_BASIS)
target_link_libraries(sad_sphavg PRIVATE test-drive::test-drive)
# The public API end to end: overlap, kinetic, nuclear attraction, the two- and
# three-centre Coulomb integrals, and the multipoles, all against libfint.
terco_add_check(check_api check_api.F90)
target_link_libraries(check_api PRIVATE test-drive::test-drive)
# The one-electron kernels on their own, block by block, against libfint.
#
# There is deliberately no separate density-fitting check here: `check_df.F90`
# called the two- and three-centre dispatchers directly and went stale when
# they started taking pre-computed primitive-pair data instead of raw shells.
# `check_api` compares the same integrals against the same oracle through the
# public API, which is the only way a consumer can reach them anyway.
terco_add_check(check_1e check_1e.F90)
target_link_libraries(check_1e PRIVATE test-drive::test-drive)
#
# The folded and enumerated digestions, on a symmetric density.
#
# They must agree for ANY symmetric density -- that is the premise of having
# two of them -- so this is a control rather than a comparison. It exists
# because they did NOT agree at LMAX=2 for a month, and nothing was looking:
# only the non-symmetric build reaches one_bin_item_nosym, so every other
# check passes without executing a line of it.
#
terco_add_check(check_nosym check_nosym.F90 NEEDS_BASIS ARGS water.xyz)
target_link_libraries(check_nosym PRIVATE test-drive::test-drive)
# Its own module directory: check_nosym_f below compiles the same source,
# whose module would otherwise race into one shared directory (same fix as
# check_df_grad_ints_${case}'s own comment).
set_target_properties(check_nosym PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_nosym)
# 6-31G needs only l <= 1, so this only self-skips (SKIP + stop 0, same
# check_nosym.F90 branch check_nosym_f's comment below describes) at
# TERCO_LMAX=0 -- a build that drops even p functions. Covered for the
# same reason check_nosym_f is, below.
set_tests_properties(terco/check_nosym PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
#
# The same comparison with f functions, which is the only test that exercises
# the hybrid dispatch: at LMAX=3 with the unrolled set generated at 2, `fock`
# splits the work between the two paths and `fock_nosym` does not, so they
# agree only if the split is exact.
#
# Registered at every ceiling and skipped from inside when the build cannot
# reach l = 3, so it never silently stops testing anything: a build that CAN
# run it always does.
#
terco_add_check(check_nosym_f check_nosym.F90 NEEDS_BASIS ARGS water.xyz 3)
target_link_libraries(check_nosym_f PRIVATE test-drive::test-drive)
set_target_properties(check_nosym_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_nosym_f)
# At TERCO_LMAX < 3 this prints "SKIP: ..." and `stop 0` instead of running
# anything (see check_nosym.F90's own header) -- a pass by exit code, with
# nothing checked. SKIP_REGULAR_EXPRESSION makes ctest report that as
# "Skipped" rather than "Passed" so a CI matrix that never raises TERCO_LMAX
# cannot mistake silence for coverage.
set_tests_properties(terco/check_nosym_f PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
#
# eri%fock_nosym_many: J and K of several non-symmetric densities in one pass
# (the TDDFT matvec). Batch against single-density fock_nosym, an
# antisymmetric density, and pyscf's get_jk(hermi=0)
# (test/pyscf_refs/fock_nosym_many_*.ref, generate.py's gen_fock_nosym_many).
# water/6-31G* reaches d (Cartesian), so every digestion branch with dij, dkl
# and dpq both set and unset runs.
#
terco_add_check(check_fock_nosym_many check_fock_nosym_many.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                ARGS water.xyz basis_sets/6-31gs.json ${TERCO_TEST_BINARY_DIR}/fock_nosym_many_probe_water_631gs.bin water_631gs)
target_link_libraries(check_fock_nosym_many PRIVATE test-drive::test-drive)
#
# eri%fock_split_many: the same J - K/2 of non-symmetric densities from the
# folded kernels (symmetric part with J and K, antisymmetric part K-only with
# the antisymmetric fold) against fock_nosym_many, with negative controls.
# h2o2/6-31G* reaches d; the cc-pVTZ variant needs f and SKIPs below
# TERCO_LMAX=3 (as check_rys_grad_fd_ccpvtz).
#
terco_add_check(check_fock_split check_fock_split.F90 NEEDS_BASIS
                ARGS h2o2.xyz basis_sets/6-31gs.json)
target_link_libraries(check_fock_split PRIVATE test-drive::test-drive)
set_target_properties(check_fock_split PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_fock_split)
# cc-pVDZ: general contraction (decontracted working basis), ~6 s on the host.
terco_add_check(check_fock_split_ccpvdz check_fock_split.F90 NEEDS_BASIS
                ARGS h2o2.xyz basis_sets/cc-pvdz.json)
target_link_libraries(check_fock_split_ccpvdz PRIVATE test-drive::test-drive)
set_target_properties(check_fock_split_ccpvdz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_fock_split_ccpvdz)
#
# Rys against HGP, same density and screening, on water/6-31G* and
# water/cc-pVDZ. GPU 2, not the fleet default of
# 0 `terco_add_check` otherwise sets, to stay off the GPUs other work on
# this host uses.
#
terco_add_check(check_rys_vs_hgp_631gs check_rys_vs_hgp.F90 NEEDS_BASIS
                ARGS basis_sets/6-31gs.json)
terco_add_check(check_rys_vs_hgp_ccpvdz check_rys_vs_hgp.F90 NEEDS_BASIS
                ARGS basis_sets/cc-pvdz.json)
target_link_libraries(check_rys_vs_hgp_631gs PRIVATE test-drive::test-drive)
target_link_libraries(check_rys_vs_hgp_ccpvdz PRIVATE test-drive::test-drive)
# Both targets compile the SAME source, which now defines a module -- each
# needs its own Fortran_MODULE_DIRECTORY or the two .mod writes race (same
# fix as check_df_grad_ints_${case}'s own comment below).
set_target_properties(check_rys_vs_hgp_631gs PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_rys_vs_hgp_631gs)
set_target_properties(check_rys_vs_hgp_ccpvdz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_rys_vs_hgp_ccpvdz)
set_tests_properties(
  terco/check_rys_vs_hgp_631gs terco/check_rys_vs_hgp_ccpvdz
  PROPERTIES ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
#
# eri%gradient (Rys, the only scheme it has) against a central difference
# of eri%fock's energy through HGP, RHF and UHF, water/6-31G* and
# water/cc-pVDZ. TRC_RYS_CLASSES=none, deliberately -- the default routes
# some d classes to the Rys energy kernels, and the finite-difference
# reference must go through HGP, so this cross-validates the gradient's
# algebra against an UNRELATED energy path, not Rys against itself.
#
terco_add_check(check_rys_grad_fd_631gs check_rys_grad_fd.F90 NEEDS_BASIS
                ARGS basis_sets/6-31gs.json)
target_link_libraries(check_rys_grad_fd_631gs PRIVATE test-drive::test-drive)
# Its own module directory: both targets compile the same source, whose
# module would otherwise race into one shared directory.
set_target_properties(check_rys_grad_fd_631gs PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_rys_grad_fd_631gs)
terco_add_check(check_rys_grad_fd_ccpvdz check_rys_grad_fd.F90 NEEDS_BASIS
                ARGS basis_sets/cc-pvdz.json)
target_link_libraries(check_rys_grad_fd_ccpvdz PRIVATE test-drive::test-drive)
set_target_properties(check_rys_grad_fd_ccpvdz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_rys_grad_fd_ccpvdz)
terco_add_check(check_rys_grad_fd_ccpvtz check_rys_grad_fd.F90 NEEDS_BASIS
                ARGS basis_sets/cc-pvtz.json)
target_link_libraries(check_rys_grad_fd_ccpvtz PRIVATE test-drive::test-drive)
set_target_properties(check_rys_grad_fd_ccpvtz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_rys_grad_fd_ccpvtz)
set_tests_properties(
  terco/check_rys_grad_fd_631gs terco/check_rys_grad_fd_ccpvdz terco/check_rys_grad_fd_ccpvtz
  PROPERTIES ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_RYS_CLASSES=none")
set_tests_properties(terco/check_rys_grad_fd_ccpvtz PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
#
# The MD Coulomb gradient (eri%gradient with j_engine = TRC_J_ENGINE_MDJ, trc_mdj
# `gradient`) against terco's own Rys gradient for the same quantity, RHF and
# UHF, dense and banded densities, the full gradient for HF, a pure functional,
# a global and a range-separated hybrid, translational invariance, rotation and
# a finite difference of the J energy. 6-31G* (segmented, d on Cl), cc-pVDZ
# (general contraction) and cc-pVDZ split into primitives, three molecules.
#
foreach(_case 631gs:basis_sets/6-31gs.json ccpvdz:basis_sets/cc-pvdz.json
              ccpvdz_split:basis_sets/cc-pvdz.json,split)
  string(REGEX REPLACE ":.*" "" _tag "${_case}")
  string(REGEX REPLACE "^[^:]*:" "" _args "${_case}")
  string(REPLACE "," ";" _args "${_args}")
  terco_add_check(check_mdj_grad_${_tag} check_mdj_grad.F90 NEEDS_BASIS ARGS ${_args})
  target_link_libraries(check_mdj_grad_${_tag} PRIVATE test-drive::test-drive)
  set_target_properties(check_mdj_grad_${_tag} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${TERCO_TEST_BINARY_DIR}/mod_check_mdj_grad_${_tag})
endforeach()
# cc-pVTZ reaches f: SKIPs below TERCO_LMAX=3 (as check_rys_grad_fd_ccpvtz).
terco_add_check(check_mdj_grad_ccpvtz check_mdj_grad.F90 NEEDS_BASIS ARGS basis_sets/cc-pvtz.json)
target_link_libraries(check_mdj_grad_ccpvtz PRIVATE test-drive::test-drive)
set_target_properties(check_mdj_grad_ccpvtz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_mdj_grad_ccpvtz)
set_tests_properties(terco/check_mdj_grad_ccpvtz PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
# (TRC_MDJ_QLEN, trc_mdj's chunk_length), so H2O2's high-l classes have several
# chunks and the rank-share test sees a chunk past the first that no rank takes.
# 6-31G* needs 2 kets per chunk and cc-pVDZ 8 to catch a rank stride of
# nranks+1 there; each run takes about as long as the default one.
add_test(NAME terco/check_mdj_grad_631gs_qlen COMMAND check_mdj_grad_631gs basis_sets/6-31gs.json)
set_tests_properties(terco/check_mdj_grad_631gs_qlen PROPERTIES
  WORKING_DIRECTORY ${TERCO_TEST_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_MDJ_QLEN=2")
add_test(NAME terco/check_mdj_grad_ccpvdz_qlen COMMAND check_mdj_grad_ccpvdz basis_sets/cc-pvdz.json)
set_tests_properties(terco/check_mdj_grad_ccpvdz_qlen PROPERTIES
  WORKING_DIRECTORY ${TERCO_TEST_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_MDJ_QLEN=8")
#
# eri%gradient_pairs (one gradient per column from a pool of densities and a
# pair table, one sweep over the integral derivatives) against eri%gradient,
# split densities, single-column calls and, for an antisymmetric density,
# finite differences of Tr(A K[A]) built from eri%fock_nosym. water and
# hydrogen peroxide, 6-31G*.
#
terco_add_check(check_grad_pairs check_grad_pairs.F90 NEEDS_BASIS
                ARGS basis_sets/6-31gs.json)
target_link_libraries(check_grad_pairs PRIVATE test-drive::test-drive)
set_tests_properties(terco/check_grad_pairs PROPERTIES
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_RYS_CLASSES=none")
#
# eri%gradient's long-range (erf(omega*r12)/r12) exchange term alone
# against a central difference of E_K^lr(D) -- the omega > 0 analogue of
# check_rys_grad_fd, RHF only (see check_lr_exchange_grad_fd.F90's own
# header for why). water/6-31G* and water/cc-pVDZ, omega = 0.3 and 0.4
# (wB97X-V/wB97X and wB97's own values, src/xc/trc_xc_functional.F90) in
# one binary, plus a bit-identity check at omega = 0.
#
terco_add_check(check_lr_exchange_grad_fd_631gs check_lr_exchange_grad_fd.F90 NEEDS_BASIS
                ARGS basis_sets/6-31gs.json)
target_link_libraries(check_lr_exchange_grad_fd_631gs PRIVATE test-drive::test-drive)
set_target_properties(check_lr_exchange_grad_fd_631gs PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_lr_exchange_grad_fd_631gs)
terco_add_check(check_lr_exchange_grad_fd_ccpvdz check_lr_exchange_grad_fd.F90 NEEDS_BASIS
                ARGS basis_sets/cc-pvdz.json)
target_link_libraries(check_lr_exchange_grad_fd_ccpvdz PRIVATE test-drive::test-drive)
set_target_properties(check_lr_exchange_grad_fd_ccpvdz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_lr_exchange_grad_fd_ccpvdz)
set_tests_properties(
  terco/check_lr_exchange_grad_fd_631gs terco/check_lr_exchange_grad_fd_ccpvdz
  PROPERTIES ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
# trc_xc_grad's basis-function (Pulay) term ALONE, against a finite
# difference that holds the grid itself fixed too -- no SCF, no grid
# response on either side of the comparison -- see
# check_xc_grad_fixedgrid_fd.F90's own header for why this is the test
# that pins the formula down to ~1e-9, independent of check_xc_grad_fd's
# SCF-based (and therefore noisier) comparison above.
terco_add_check(check_xc_grad_fixedgrid_fd check_xc_grad_fixedgrid_fd.F90 NEEDS_BASIS)
target_link_libraries(check_xc_grad_fixedgrid_fd PRIVATE test-drive::test-drive)
#
# Cartesian multipoles through the octupole, against a reference
# test/pyscf_refs/generate.py recorded from pyscf. No pyscf in CI, ever --
# see test/pyscf_refs/README.md: the Fortran program below reads
# test/pyscf_refs/mult.ref back and does the comparison itself.
#
terco_add_check(check_mult check_mult.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_mult PRIVATE test-drive::test-drive)
#
# Basis function values and gradients, elementwise against a committed
# pyscf eval_ao reference (test/pyscf_refs/ao.ref).
#
terco_add_check(check_ao check_ao.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_ao PRIVATE test-drive::test-drive)
# VV10's E_nlc and potential on the same grid and density, against
# test/pyscf_refs/vv10.ref: water/6-31G* and water/cc-pVDZ (RKS), the OH
# radical/cc-pVDZ (UKS).
terco_add_check(check_vv10_vs_pyscf check_vv10_vs_pyscf.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_vv10_vs_pyscf PRIVATE test-drive::test-drive)
# The minao initial guess (trc_minao's trc_minao_build / TRC_GUESS_MINAO):
# the occupation table, self-projection in its own basis, the two refusals,
# and water/cc-pVDZ + silane/def2-SVP against test/pyscf_refs/minao.ref.
terco_add_check(check_minao check_minao.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_minao PRIVATE test-drive::test-drive)
# The gradient after a TRC_BIN_SORT resort reads rebuilt quartet tables
# (quartets%a included) -- see the file's header.
terco_add_check(check_bin_sort_grad check_bin_sort_grad.F90 NEEDS_BASIS)
target_link_libraries(check_bin_sort_grad PRIVATE test-drive::test-drive)
# eri%gradient against a committed pyscf int2e_ip1 contraction (pyscf's
# own Gradients class assumes a converged SCF density; this is a fixed,
# non-SCF density, same reasoning as check_rys_grad_fd). RHF and UHF,
# water/6-31G*, water/cc-pVDZ and water/cc-pVTZ (f; skips below LMAX=3).
foreach(b 631gs ccpvdz ccpvtz)
  if(b STREQUAL "631gs")
    set(json basis_sets/6-31gs.json)
  elseif(b STREQUAL "ccpvdz")
    set(json basis_sets/cc-pvdz.json)
  else()
    set(json basis_sets/cc-pvtz.json)
  endif()
  set(dump ${TERCO_TEST_BINARY_DIR}/rys_grad_probe_${b}.bin)
  terco_add_check(check_rys_grad_vs_pyscf_${b} check_rys_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${json} ${dump} ${b})
  target_link_libraries(check_rys_grad_vs_pyscf_${b} PRIVATE test-drive::test-drive)
  # Both ${b} targets compile the SAME source, which now defines a module --
  # each needs its own Fortran_MODULE_DIRECTORY or the two .mod writes race
  # (same fix as check_df_grad_ints_${case}'s own comment below).
  set_target_properties(check_rys_grad_vs_pyscf_${b} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${TERCO_TEST_BINARY_DIR}/mod_check_rys_grad_vs_pyscf_${b})
endforeach()
# The long-range exchange gradient term alone (j_scale=0, k_scale=1, omega)
# against a committed pyscf int2e_ip1 contraction under
# mol.with_range_coulomb(omega) -- the omega > 0 analogue of
# check_rys_grad_vs_pyscf, RHF only. Two omega values (0.3, 0.4) in one
# binary/reference -- see check_lr_exchange_grad_vs_pyscf.F90's own header.
# cc-pVTZ is the f case and skips below LMAX=3.
foreach(b 631gs ccpvdz ccpvtz)
  if(b STREQUAL "631gs")
    set(json basis_sets/6-31gs.json)
  elseif(b STREQUAL "ccpvdz")
    set(json basis_sets/cc-pvdz.json)
  else()
    set(json basis_sets/cc-pvtz.json)
  endif()
  set(dump ${TERCO_TEST_BINARY_DIR}/lr_exchange_grad_probe_${b}.bin)
  terco_add_check(check_lr_exchange_grad_vs_pyscf_${b} check_lr_exchange_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${json} ${dump} ${b})
  target_link_libraries(check_lr_exchange_grad_vs_pyscf_${b} PRIVATE test-drive::test-drive)
  set_target_properties(check_lr_exchange_grad_vs_pyscf_${b} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${TERCO_TEST_BINARY_DIR}/mod_check_lr_exchange_grad_vs_pyscf_${b})
endforeach()
# trc_1e_gradient against committed pyscf int1e_ipovlp/int1e_ipkin/
# int1e_ipnuc(+Hellmann-Feynman) contractions, each term separated (see
# check_1e_grad_vs_pyscf.F90's own header), at a fixed non-SCF density --
# water/6-31G*, water/cc-pVDZ, formamide/cc-pVDZ, and water/cc-pVTZ (f;
# skips below LMAX=3).
foreach(case water_631gs water_ccpvdz formamide_ccpvdz water_ccpvtz)
  if(case STREQUAL "water_631gs")
    set(xyz water.xyz)
    set(json basis_sets/6-31gs.json)
  elseif(case STREQUAL "water_ccpvdz")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
  elseif(case STREQUAL "water_ccpvtz")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvtz.json)
  else()
    set(xyz formamide.xyz)
    set(json basis_sets/cc-pvdz.json)
  endif()
  set(dump ${TERCO_TEST_BINARY_DIR}/onee_grad_probe_${case}.bin)
  terco_add_check(check_1e_grad_vs_pyscf_${case} check_1e_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${xyz} ${json} ${dump} ${case})
  target_link_libraries(check_1e_grad_vs_pyscf_${case} PRIVATE test-drive::test-drive)
  set_target_properties(check_1e_grad_vs_pyscf_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${TERCO_TEST_BINARY_DIR}/mod_check_1e_grad_vs_pyscf_${case})
endforeach()
#
# trc_df_2c ((P|Q)) and trc_df_3c ((mu nu|P)) against a committed pyscf
# int2c2e/aux_e2(int3c2e) reference (test/pyscf_refs/df_vs_pyscf.ref) -- the
# density-fitting analogue of the eri%fock comparison above, and the first
# one that can exercise a g SHELL (l=4), on the auxiliary basis.
# check_df_vs_pyscf.F90 skips itself (stop 0, after printing SKIP) when
# either basis needs more l than this build's DF_LMAX/DF_LMAX_AUX reach
# (gen_df.py's two ceilings, src/CMakeLists.txt's TERCO_DF_LMAX), same
# convention as check_rys_fock_vs_pyscf.F90's TRC_LMAX skip -- registered
# unconditionally, nothing to run at the shipped ceiling (DF_LMAX=2,
# DF_LMAX_AUX=3), and running water/cc-pVTZ (f on O) against cc-pVTZ-RI
# (g on O, scripts/pyscf_basis_to_json.py's cc-pvtz-rifit.json) for real
# once DF_LMAX reaches 3 -- a missing reference there is a hard FAIL.
#
set(dump ${TERCO_TEST_BINARY_DIR}/df_vs_pyscf_probe.bin)
terco_add_check(check_df_vs_pyscf check_df_vs_pyscf.F90
                NEEDS_BASIS NEEDS_PYSCF_REF ARGS water.xyz basis_sets/cc-pvtz.json
                basis_sets/cc-pvtz-rifit.json ${dump})
target_link_libraries(check_df_vs_pyscf PRIVATE test-drive::test-drive)
# Same self-skip convention as check_rys_fock_vs_pyscf above, one level up.
set_tests_properties(terco/check_df_vs_pyscf
  PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
#
# The density-fitting DERIVATIVE integrals (scripts/gen_df_grad.py) against
# pyscf's int3c2e_ip1/ip2 and int2c2e_ip1: raw one-hot tensors from the host
# class dispatch, and the device drivers' Y/Z contraction against both those
# and test/pyscf_refs/dfg_ints_<case>.ref -- see check_df_grad_ints.F90's
# header. def2-universal-jkfit carries g auxiliary shells, so this covers the
# shipped DFG_LMAX_AUX = 4 ceiling.
#
foreach(case IN ITEMS water_631gs water_ccpvdz formamide_ccpvdz)
  string(REGEX MATCH "^[a-z]+" _mol "${case}")
  if(case MATCHES "631gs$")
    set(_bas basis_sets/6-31gs.json)
  else()
    set(_bas basis_sets/cc-pvdz.json)
  endif()
  set(dump ${TERCO_TEST_BINARY_DIR}/dfg_ints_${case}_probe.bin)
  terco_add_check(check_df_grad_ints_${case} check_df_grad_ints.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${_mol}.xyz ${_bas}
                  basis_sets/def2-universal-jkfit.json ${dump} ${case})
  target_link_libraries(check_df_grad_ints_${case} PRIVATE test-drive::test-drive)
  set_tests_properties(terco/check_df_grad_ints_${case}
    PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
  # Its own module directory: both cases compile the same source, whose
  # helper module would otherwise race into one shared directory.
  set_target_properties(check_df_grad_ints_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${TERCO_TEST_BINARY_DIR}/mod_check_df_grad_ints_${case})
endforeach()
#
# The polarisable continuum's cavity, S and D, and charge solve, with no
# integrals: Born-ion and sphere identities, the refusals, and pyscf's own
# surface arrays from test/pyscf_refs/pcm_cavity_water.ref.
#
terco_add_check(check_pcm_cavity check_pcm_cavity.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_pcm_cavity PRIVATE test-drive::test-drive)
#
# Harmonic vibrational analysis and RRHO thermochemistry (trc_vib.F90,
# trc_thermo.F90) against pyscf's own analytic RHF/STO-3G Hessian,
# harmonic_analysis and thermo on water/HCN/planar-NH3
# (test/pyscf_refs/vib_thermo_*.ref) -- plus the TR-invariance and
# linear-molecule properties no stored number can check.
#
terco_add_check(check_vib_thermo_vs_pyscf check_vib_thermo_vs_pyscf.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_vib_thermo_vs_pyscf PRIVATE test-drive::test-drive)
# The dipole-integral gradient against finite differences, and the IR and Raman
# intensity formulas on closed forms (check_dipole_grad.F90's header).
terco_add_check(check_dipole_grad check_dipole_grad.F90 NEEDS_BASIS)
target_link_libraries(check_dipole_grad PRIVATE test-drive::test-drive)
#
# Its solute-surface integrals (gen_1e.py's --pcm kernels) on fixed inputs
# against pyscf's int3c2e/fakemol path: water/6-31G* (d) at every ceiling,
# water/cc-pVTZ (f on O) for real at TERCO_LMAX=3 and skipped below it, the
# same convention as check_rys_fock_vs_pyscf.
#
foreach(case water_631gs water_ccpvtz)
  if(case STREQUAL "water_631gs")
    set(json basis_sets/6-31gs.json)
  else()
    set(json basis_sets/cc-pvtz.json)
  endif()
  set(dump ${TERCO_TEST_BINARY_DIR}/pcm_ints_probe_${case}.bin)
  terco_add_check(check_pcm_ints_${case} check_pcm_ints.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS water.xyz ${json} ${dump} ${case})
  target_link_libraries(check_pcm_ints_${case} PRIVATE test-drive::test-drive)
  set_target_properties(check_pcm_ints_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${TERCO_TEST_BINARY_DIR}/mod_check_pcm_ints_${case})
  set_tests_properties(terco/check_pcm_ints_${case} PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
endforeach()
#
# Negative tests: trc_df_2c and trc_df_3c must refuse a basis above the
# ceiling the DF dispatchers were generated for, by `error stop`, rather
# than read an unwritten block (each is a one-case test-drive suite whose
# pass condition is that error stop; if the guard is lost the case fails
# instead). Nothing above exercises this -- every
# check builds within the ceiling on purpose -- so without these nothing
# notices if the guard in trc_api.F90 is ever lost. Each hands the entry
# point a shell one l above THIS build's DF_LMAX/DF_LMAX_AUX
# (trc_df_kernels), so the test is valid whatever the ceiling is, not only
# at the shipped one. PASS_REGULAR_EXPRESSION matches the error-stop
# message itself rather than WILL_FAIL, so a different crash -- a segfault
# before the guard runs -- does not count as this test passing.
#
terco_add_check(check_df_2c_ceiling check_df_2c_ceiling.F90 NEEDS_BASIS)
target_link_libraries(check_df_2c_ceiling PRIVATE test-drive::test-drive)
set_tests_properties(terco/check_df_2c_ceiling PROPERTIES
  PASS_REGULAR_EXPRESSION "trc_df_2c: auxiliary basis above DF_LMAX_AUX")
terco_add_check(check_df_3c_ceiling check_df_3c_ceiling.F90 NEEDS_BASIS)
target_link_libraries(check_df_3c_ceiling PRIVATE test-drive::test-drive)
set_tests_properties(terco/check_df_3c_ceiling PROPERTIES
  PASS_REGULAR_EXPRESSION "trc_df_3c: orbital basis above DF_LMAX")
# The same for the one-electron integrals and their gradient, which had no
# guard: an f shell in an LMAX=2 build wrote past trc_1e's block.
terco_add_check(check_one_e_ceiling check_one_e_ceiling.F90 NEEDS_BASIS)
target_link_libraries(check_one_e_ceiling PRIVATE test-drive::test-drive)
set_tests_properties(terco/check_one_e_ceiling PROPERTIES
  PASS_REGULAR_EXPRESSION "trc_1e: basis above ONE_E_LMAX")
# Diffuse and tight primitives on two centres, l up to the build's ceiling, against
# pyscf: the nuclear attraction's transfer about a fixed centre cancels there (gen_1e.py).
terco_add_check(check_one_e_cancellation check_one_e_cancellation.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_one_e_cancellation PRIVATE test-drive::test-drive)
terco_add_check(check_one_e_grad_ceiling check_one_e_grad_ceiling.F90 NEEDS_BASIS)
target_link_libraries(check_one_e_grad_ceiling PRIVATE test-drive::test-drive)
set_tests_properties(terco/check_one_e_grad_ceiling PROPERTIES
  PASS_REGULAR_EXPRESSION "trc_1e_gradient: basis above ONE_E_GRAD_LMAX")
# trc_basis_shell_count/trc_basis_shell_max_primitives/trc_basis_shell_info/
# trc_basis_shell_primitives/trc_basis_is_spherical and
# trc_physical_constant: cyclone's own two gaps (reading a context's basis
# shells back, and terco's own CODATA 2018 instead of a second copy).
add_executable(check_capi_shells ${TERCO_TEST_SOURCE_DIR}/check_capi_shells.F90)
target_compile_definitions(check_capi_shells PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_shells PRIVATE ${main_lib} terco_test_basis terco_c_interfaces
                                                 test-drive::test-drive)
add_test(NAME terco/check_capi_shells COMMAND check_capi_shells)
set_tests_properties(terco/check_capi_shells PROPERTIES WORKING_DIRECTORY ${TERCO_TEST_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")
# The eri-level half: fock_resident_many_lent with the density screen off
# against fock_resident per density, at a threshold loose enough that the
# screen shows (check_fock_many_screen.F90's own header).
terco_add_check(check_fock_many_screen check_fock_many_screen.F90 NEEDS_BASIS)
target_link_libraries(check_fock_many_screen PRIVATE test-drive::test-drive)
#
# trc_xc_fxc_rks_apply_many (src/xc/trc_xc.F90): the XC kernel response of
# several trial densities against one cached collocation, for SVWN (LDA),
# PBE and B3LYP (GGA) on water/6-31G*: batch against the loop, non-symmetric
# against symmetrised input, and pyscf's nr_rks_fxc (generate.py's
# gen_fxc_apply_many). One executable, one ARGS set per functional.
#
foreach(_f svwn pbe b3lyp)
  terco_add_check(check_fxc_apply_many_${_f} check_fxc_apply_many.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                  ARGS water.xyz basis_sets/6-31gs.json water 6-31gs ${_f}
                       ${TERCO_TEST_BINARY_DIR}/fxc_apply_many_probe_${_f}.bin)
  target_link_libraries(check_fxc_apply_many_${_f} PRIVATE test-drive::test-drive)
  # Same source, three targets: each needs its own module directory.
  set_target_properties(check_fxc_apply_many_${_f} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${TERCO_TEST_BINARY_DIR}/mod_check_fxc_apply_many_${_f})
endforeach()
# The unique-pair build: primitive pairs and
# Schwarz bounds of the orbit representatives only, images rebuilt from them.
terco_add_check(check_sym_unique check_sym_unique.F90 NEEDS_BASIS)
target_link_libraries(check_sym_unique PRIVATE test-drive::test-drive)
set_target_properties(check_sym_unique PROPERTIES Fortran_MODULE_DIRECTORY
                      ${TERCO_TEST_BINARY_DIR}/mod_check_sym_unique)

# The f (cc-pVTZ) cases skip themselves below TERCO_LMAX=3. Without this ctest
# would count a skip as a pass and claim f had been checked.
set_tests_properties(
  terco/check_rys_grad_vs_pyscf_ccpvtz
  terco/check_lr_exchange_grad_vs_pyscf_ccpvtz
  terco/check_1e_grad_vs_pyscf_water_ccpvtz
  PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# These pin counts taken on the FULLY split working basis (validation/'s
# TRC_DECON_SHELL_COST loop has the reason), so they run with every
# contraction split.
foreach(_t check_sym_pairs check_sym_unique)
  set_property(TEST terco/${_t} APPEND PROPERTY ENVIRONMENT "TRC_DECON_SHELL_COST=0")
endforeach()

# A test that names no WORKING_DIRECTORY runs in build/test, as it did before
# the suites split (ctest's default is this directory's own build directory).
get_property(_tests DIRECTORY PROPERTY TESTS)
foreach(_t IN LISTS _tests)
  get_test_property(${_t} WORKING_DIRECTORY _wd)
  if(NOT _wd)
    set_tests_properties(${_t} PROPERTIES WORKING_DIRECTORY ${TERCO_TEST_BINARY_DIR})
  endif()
endforeach()
unset(_tests)
unset(_wd)
# The (T) response of RI-CCSD(T) (src/post_hf/ccsd/trc_rccsd_triples_response.F90), host reference: the adjoints against
# finite differences of terco's own E(T), and the Lambda sources, one-particle density and g3 increments against pyscf's
# (T) terms (pyscf_refs/ccsd_t_response_*.ref, generate.py's gen_ccsd_t_response). No SCF: pyscf's amplitudes and
# factors are in the references.
terco_add_check(check_rccsd_triples_response check_rccsd_triples_response.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_triples_response PRIVATE test-drive::test-drive)
# The device reverse pass of the (T) response (src/post_hf/ccsd/trc_rccsd_triples_reverse.F90) against the host reference
# above, on random problems (tile, slice cache and block size, eviction and flush of the slot adjoints), against pyscf's
# (T) terms, and its memory plan, refusals and int32 guard. The host build runs the same kernels on the host.
terco_add_check(check_rccsd_triples_reverse check_rccsd_triples_reverse.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_triples_reverse PRIVATE test-drive::test-drive)
# Distributed multipoles (src/scf/analysis/trc_dma.F90) at fixed orbitals against pyscf (pyscf_refs/dma.ref), with f
# functions and six-fold ties, plus the sum rule, translation, rotation and the refusals. No SCF, any TERCO_LMAX.
# The split of diffuse pairs onto a grid (trc_dma_grid.F90) likewise, against pyscf_refs/dma_split.ref.
terco_add_check(check_dma check_dma.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_dma PRIVATE test-drive::test-drive)
# The electrostatic damping fit of a fragment potential (src/scf/analysis/trc_esp_damping.F90) at fixed orbitals and
# multipoles against libcint and numpy (pyscf_refs/esp_damping.ref): grid, potential, both fits; the routes against each
# other, and the refusals. No SCF.
terco_add_check(check_esp_damping check_esp_damping.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_esp_damping PRIVATE test-drive::test-drive)
