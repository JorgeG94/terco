#
# New checks are test-drive suites (a module of named unit tests, `check`
# with a message, run_testsuite); see AGENTS.md. The older checks are plain
# programs and move over when they are next touched.
#
find_package("test-drive" REQUIRED)

#
# The checks.
#
# Every one compares against something outside terco -- libfint through a
# recorded oracle, pyscf, or another of terco's own paths that must agree by
# construction. None of them assert a number this library produced and then
# froze, because that tests only that nothing changed.
#
# They run on the GPU, so they cannot run in CI on a machine without one.
# `CUDA_VISIBLE_DEVICES=0` pins them to one device: terco is single-GPU today,
# and a four-GPU machine otherwise reports timings that are not what they look
# like.
#

#
# The test programs supply their own basis. terco ships no basis set -- a
# consumer passes exponents and coefficients -- so the tests have to build one,
# and they may as well share the code.
#
set(TERCO_TEST_DEFS TRC_LMAX=${TERCO_LMAX} TRC_FOCK6)

add_library(terco_test_basis STATIC trc_test_basis.F90)
target_compile_definitions(terco_test_basis PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(terco_test_basis PUBLIC ${main_lib})
set_target_properties(terco_test_basis PROPERTIES Fortran_MODULE_DIRECTORY
                                                  ${CMAKE_BINARY_DIR}/modules)

#
# The reader for the committed pyscf references under test/pyscf_refs/ (see
# that directory's README.md and pyscf_ref_io.F90's own header). Every check
# that used to hand a dump to a `*_ref.py` companion links this instead, and
# compares in Fortran against a file test/pyscf_refs/generate.py wrote
# offline -- pyscf itself never runs in CI.
#
add_library(terco_pyscf_ref_io STATIC pyscf_ref_io.F90 golden_io.F90)
target_compile_definitions(terco_pyscf_ref_io PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(terco_pyscf_ref_io PUBLIC ${main_lib})
set_target_properties(terco_pyscf_ref_io PROPERTIES Fortran_MODULE_DIRECTORY
                                                     ${CMAKE_BINARY_DIR}/modules)

#
# What the RI-CCSD(T) checks share: molecules, tight SCF, MO dipole probes.
#
add_library(terco_rccsd_test_support STATIC rccsd_test_support.F90)
target_compile_definitions(terco_rccsd_test_support PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(terco_rccsd_test_support PUBLIC ${main_lib})
set_target_properties(terco_rccsd_test_support PROPERTIES Fortran_MODULE_DIRECTORY
                                                          ${CMAKE_BINARY_DIR}/modules)

#
# The converged-energy records of those references, for the checks that drive
# RI-CCSD(T) through the C ABI and the CLI.
#
add_library(terco_rccsd_ref_energies STATIC rccsd_ref_energies.F90)
target_compile_definitions(terco_rccsd_ref_energies PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(terco_rccsd_ref_energies PUBLIC ${main_lib} terco_pyscf_ref_io)
set_target_properties(terco_rccsd_ref_energies PROPERTIES Fortran_MODULE_DIRECTORY
                                                         ${CMAKE_BINARY_DIR}/modules)
# ... and of the open-shell ones (uccsd_ints_*.ref), with the radicals' CODATA geometry reader.
add_library(terco_uccsd_ref_energies STATIC uccsd_ref_energies.F90)
target_compile_definitions(terco_uccsd_ref_energies PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(terco_uccsd_ref_energies PUBLIC ${main_lib} terco_pyscf_ref_io)
set_target_properties(terco_uccsd_ref_energies PROPERTIES Fortran_MODULE_DIRECTORY
                                                         ${CMAKE_BINARY_DIR}/modules)

#
# The library's definitions are PRIVATE -- TRC_FOCK6 is an
# implementation choice and no consumer should need them. A test can, though:
# `check_binfock` compares against a raw oracle and has to know whether the
# digestion folded the eight-fold symmetry into six updates or enumerated it,
# because the two return different things to combine.
#
# Passing them here rather than making them PUBLIC keeps that knowledge where
# it belongs. Getting this wrong is not a build failure -- the test compiles,
# runs, takes the unfolded branch and reports a worst error of 5e+01 as though
# the kernels were broken.
#
function(terco_add_check name source)
  cmake_parse_arguments(ARG "NEEDS_BASIS;NEEDS_PYSCF_REF" "" "ARGS" ${ARGN})
  add_executable(${name} ${source})
  target_compile_definitions(${name} PRIVATE ${TERCO_TEST_DEFS})
  target_link_libraries(${name} PRIVATE ${main_lib})
  if(ARG_NEEDS_BASIS)
    target_link_libraries(${name} PRIVATE terco_test_basis)
  endif()
  if(ARG_NEEDS_PYSCF_REF)
    target_link_libraries(${name} PRIVATE terco_pyscf_ref_io)
  endif()
  target_include_directories(${name} PRIVATE ${CMAKE_BINARY_DIR}/modules)
  add_test(NAME terco/${name} COMMAND ${name} ${ARG_ARGS})
  # The oracles (reference.dat/reference1e.dat/reference_df.dat/
  # reference_xc.dat/pyscf_refs/*.ref) are read by relative path, so the
  # tests run from test/. TERCO_CART_ORDER is not needed by the Fortran
  # side (it already knows its own TRC_CART_ORDER at compile time), but is
  # set here anyway for uniformity with test/pyscf_refs/generate.py, which
  # DOES need it when regenerating a reference by hand outside this build.
  set_tests_properties(
    terco/${name} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                             ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
endfunction()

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

# trc_contract's reorderings and pairwise contractions against plain loops (see check_contract.F90's header).
terco_add_check(check_contract check_contract.F90)
target_link_libraries(check_contract PRIVATE test-drive::test-drive)

# A signalling-NaN SCF guess density -- what a density read past the end
# of an undersized buffer (src/opt/trc_dlfind_bridge.F90's own --opt-neb
# per-image density) can hand back -- comes back through trc_run_scf's
# own status/message, not `error stop` inside the eigensolver. See
# check_scf_diag_failure.F90's own header.
terco_add_check(check_scf_diag_failure check_scf_diag_failure.F90 NEEDS_BASIS)
target_link_libraries(check_scf_diag_failure PRIVATE test-drive::test-drive)

# The McMurchie-Davidson J engine against the Fock build's own J.
terco_add_check(check_mdj check_mdj.F90 NEEDS_BASIS)
target_link_libraries(check_mdj PRIVATE test-drive::test-drive)
# The same cases on the gather Hermite kernels. Only a TERCO_MDJ_GATHER_ALL
# build has them beside the symmetric default, and TRC_MDJ_SYM_LMAX=-1 selects
# them at run time (trc_mdj's sym_lmax_choice).
if(TERCO_MDJ_GATHER_ALL)
  add_test(NAME terco/check_mdj_gather COMMAND check_mdj)
  set_tests_properties(
    terco/check_mdj_gather PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TRC_MDJ_SYM_LMAX=-1")
endif()
# Which engine forms J in a resident build (eri_mdj_size_rule), and that the
# two give the same G.
terco_add_check(check_mdj_rule check_mdj_rule.F90 NEEDS_BASIS)
target_link_libraries(check_mdj_rule PRIVATE test-drive::test-drive)

# The exchange-only bin launch's density screens: J blocks do not keep a
# quartet when jfac = 0, and the exchange tiles (trc_bin_tiles) prune the
# plan without dropping a quartet the kernels would keep.
terco_add_check(check_exchange_screen check_exchange_screen.F90 NEEDS_BASIS)
target_link_libraries(check_exchange_screen PRIVATE test-drive::test-drive)

# The step tables' SI-prefixed counts (2.45 PFLOP, not 2453056.2 GFLOP).
terco_add_check(check_si check_si.F90)
target_link_libraries(check_si PRIVATE test-drive::test-drive)

# The work, rate and per-GPU arithmetic of the multi-rank RI-CCSD(T) report (src/post_hf/ccsd/trc_rccsd_report.F90):
# the job's work is the sum over every rank, not rank 0's.
terco_add_check(check_rccsd_report check_rccsd_report.F90)
target_link_libraries(check_rccsd_report PRIVATE test-drive::test-drive)

# The fitted integral blocks of RI-CCSD(T) (src/post_hf/ccsd/trc_rccsd_ints.F90)
# against pyscf's DF-RCCSD integrals, as sign-invariant dipole probes of each
# block (test/pyscf_refs/rccsd_ints_*.ref, generate.py's gen_rccsd_ints), plus
# E_MP2 from the ovov block against trc_rimp2_run. cc-pVDZ-RIFIT carries f
# auxiliary shells on O: a build below that ceiling prints SKIP.
terco_add_check(check_rccsd_ints check_rccsd_ints.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_ints PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_ints PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The fitted integral blocks of open-shell RI-CCSD(T) (src/post_hf/ccsd/trc_uccsd_ints.F90), per spin and mixed,
# the MP2 amplitudes and the energy functional (trc_uccsd_inter.F90) against pyscf's DF-UCCSD on a UHF reference
# (test/pyscf_refs/uccsd_ints_*.ref, generate.py's gen_uccsd_ints); UMP2 against trc_urimp2_run; water through the
# unrestricted type against the restricted one; the frozen core; the refusals. Same SKIP guard.
add_library(terco_uccsd_test_support STATIC uccsd_test_support.F90 uccsd_oracle.F90)
target_compile_definitions(terco_uccsd_test_support PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(terco_uccsd_test_support PUBLIC ${main_lib})
set_target_properties(terco_uccsd_test_support PROPERTIES Fortran_MODULE_DIRECTORY
                                                          ${CMAKE_BINARY_DIR}/modules)
terco_add_check(check_uccsd_ints check_uccsd_ints.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_uccsd_ints PRIVATE test-drive::test-drive terco_rccsd_test_support terco_uccsd_test_support)
set_tests_properties(terco/check_uccsd_ints PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The open-shell RI-CCSD amplitude iteration (src/post_hf/ccsd/trc_uccsd_dress, _ladder, _update, _diis, _driver):
# one update against pyscf's probes and against a dense spin-orbital oracle (uccsd_oracle.F90), the dressed factors
# and the ladders against host loops, the converged energies with and without DIIS, the failure and memory
# refusals, and water's closed shell against the restricted solver. Same SKIP guard.
terco_add_check(check_uccsd_run check_uccsd_run.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_uccsd_run PRIVATE test-drive::test-drive terco_rccsd_test_support terco_uccsd_test_support)
set_tests_properties(terco/check_uccsd_run PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The (T) correction of open-shell RI-CCSD(T) (src/post_hf/ccsd/trc_uccsd_triples*.F90): the device routine and the
# host reference against pyscf's E_T_FIXED (uccsd_ints_*.ref, gen_uccsd_ints) for NH2, HO2 and triplet O2, against
# each other per spin case at fixed and perturbed amplitudes, water through both spins against the restricted (T),
# the tile and slice-cache plans, the device memory check, the empty spin cases and the refusals. Same SKIP guard.
terco_add_check(check_uccsd_triples check_uccsd_triples.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_uccsd_triples PRIVATE test-drive::test-drive terco_rccsd_test_support terco_uccsd_test_support)
set_tests_properties(terco/check_uccsd_triples PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# tau, Foo, Fvv, Fov, Loo, Lvv, the energy functional and the MP2 amplitudes
# (src/post_hf/ccsd/trc_rccsd_inter.F90) at FIXED amplitudes against the same
# references (gen_rccsd_ints), plus independent host loops. Same SKIP guard.
terco_add_check(check_rccsd_inter check_rccsd_inter.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_inter PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_inter PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The packed DIIS kernels of RI-CCSD (src/post_hf/ccsd/trc_rccsd_diis.F90) against plain loops over (i,j,a,b): an ifx
# miscompilation of a value computed in a do concurrent and passed by reference shows here, not in the energies.
terco_add_check(check_rccsd_diis check_rccsd_diis.F90)
target_link_libraries(check_rccsd_diis PRIVATE test-drive::test-drive)

# The staging array of the RI-CCSD transfers (src/post_hf/ccsd/trc_rccsd_xfer.F90): its size and its refusal.
terco_add_check(check_rccsd_xfer check_rccsd_xfer.F90)
target_link_libraries(check_rccsd_xfer PRIVATE test-drive::test-drive)

# Woooo, Wvoov and Wvovo (src/post_hf/ccsd/trc_rccsd_w.F90) at the same FIXED
# amplitudes against the same references, plus independent host einsum loops. Same SKIP guard.
terco_add_check(check_rccsd_w check_rccsd_w.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_w PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_w PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The particle-particle ladder (assembled and direct forms) and its t1 dressing
# (src/post_hf/ccsd/trc_rccsd_ladder.F90) at the same FIXED amplitudes against the same
# references (gen_rccsd_ints: P_ladder, P_ladder_w, P_dressing), plus independent host
# loops, batch-size independence and refusals. Same SKIP guard.
terco_add_check(check_rccsd_ladder check_rccsd_ladder.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_ladder PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_ladder PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The ladder of an arbitrary o^2 v^2 tensor (rccsd_ladder_tensor, what the Lambda equations take of l2): a random
# tensor without symmetry and a pair-symmetric one in every form, dressed and undressed, against host loops over b_vv
# and b_ov; tau_symmetric refused outside the half form; the dressing row of the step table (a follower records bt). No
# reference file.
terco_add_check(check_rccsd_ladder_tensor check_rccsd_ladder_tensor.F90 NEEDS_BASIS)
target_link_libraries(check_rccsd_ladder_tensor PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_ladder_tensor PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
add_test(NAME terco/check_rccsd_ladder_tensor_chunked COMMAND check_rccsd_ladder_tensor)
set_tests_properties(
  terco/check_rccsd_ladder_tensor_chunked
  PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} SKIP_REGULAR_EXPRESSION "SKIP" ENVIRONMENT
             "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TERCO_RCCSD_LADDER_D_CHUNK=1")

# The once-per-solve intermediates of the CCSD Lambda equations (src/post_hf/ccsd/trc_rccsd_lambda_inter.F90) at
# random amplitudes against host loops with the (ia|bc) formed from the factors, frozen core 1 and 0, forced blocks,
# the least contraction scratch and the refusals. No reference file. The second entry runs it with the environment's
# block cap.
terco_add_check(check_rccsd_lambda_inter check_rccsd_lambda_inter.F90 NEEDS_BASIS)
target_link_libraries(check_rccsd_lambda_inter PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_lambda_inter PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
add_test(NAME terco/check_rccsd_lambda_inter_chunked COMMAND check_rccsd_lambda_inter)
set_tests_properties(
  terco/check_rccsd_lambda_inter_chunked
  PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} SKIP_REGULAR_EXPRESSION "SKIP" ENVIRONMENT
             "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TERCO_LAMBDA_WOOVO_CHUNK=2")

# One update of the CCSD Lambda equations (src/post_hf/ccsd/trc_rccsd_lambda_update.F90) at random amplitudes and
# multipliers: against pyscf's dense update_lambda in host loops (rccsd_lambda_host), against a finite-difference
# adjoint of terco's own CCSD residual, every ladder form and forced small blocks, and the refusals. No reference
# file. The second entry caps the blocks of the intermediates and of the half ladder from the environment.
terco_add_check(check_rccsd_lambda_update check_rccsd_lambda_update.F90 NEEDS_BASIS)
target_sources(check_rccsd_lambda_update PRIVATE rccsd_lambda_host.F90)
target_link_libraries(check_rccsd_lambda_update PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_lambda_update PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
add_test(NAME terco/check_rccsd_lambda_update_chunked COMMAND check_rccsd_lambda_update)
set_tests_properties(
  terco/check_rccsd_lambda_update_chunked
  PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} SKIP_REGULAR_EXPRESSION "SKIP" ENVIRONMENT
             "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TERCO_LAMBDA_WOOVO_CHUNK=2;TERCO_RCCSD_LADDER_D_CHUNK=1")

# AUTO's choice of ladder form (rccsd_ladder_auto_form) at the measured A100 case o 24, v 660, naux 1452: the half
# form when its working set fits the free device memory, the sizing budget when the memory is unknown. No basis.
terco_add_check(check_rccsd_ladder_select check_rccsd_ladder_select.F90)
target_link_libraries(check_rccsd_ladder_select PRIVATE test-drive::test-drive)

# The amplitude update, DIIS and the iteration driver (src/post_hf/ccsd/trc_rccsd_update.F90, _diis.F90,
# _driver.F90) against pyscf's update_amps, the converged DF-CCSD energy and amplitudes of the same references,
# plus an independent host implementation of update_amps and DIIS on a linear problem. Same SKIP guard.
terco_add_check(check_rccsd_run check_rccsd_run.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_run PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_run PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# A RI-CCSD(T) whose arrays do not fit on the device is refused with the allocation named, not aborted
# (src/core/trc_device_memory.F90). The free memory is capped by the options' test hook, so a host build reaches
# every refusal: the integral blocks, the W scratch, the amplitudes, the DIIS history, the update and the (T) scratch.
terco_add_check(check_rccsd_memory check_rccsd_memory.F90 NEEDS_BASIS)
target_link_libraries(check_rccsd_memory PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_memory PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The perturbative triples (src/post_hf/ccsd/trc_rccsd_triples.F90, the host reference) against pyscf's (T) at the
# converged and at the fixed amplitudes of the same references, an independent all-(a,b,c) host evaluation, c batch
# invariance and the refusals. Same SKIP guard.
terco_add_check(check_rccsd_triples check_rccsd_triples.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_triples PRIVATE test-drive::test-drive terco_rccsd_test_support)
set_tests_properties(terco/check_rccsd_triples PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# RI-CCSD(T) through the C ABI (trc_set_rccsd, trc_set_rccsd_convergence, trc_set_rccsd_algorithm, trc_run_rccsd,
# trc_rccsd_energy): the energies against the same references, the setters' arguments, every refusal, the
# invalidation of a stored result and a run that does not converge. Same SKIP guard.
terco_add_check(check_capi_rccsd check_capi_rccsd.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_capi_rccsd PRIVATE test-drive::test-drive terco_rccsd_ref_energies terco_c_interfaces)
set_tests_properties(terco/check_capi_rccsd PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The open-shell RI-CCSD(T) through the same C ABI on a UHF reference: NH2 and triplet O2 against pyscf's
# DF-UCCSD(T) (uccsd_ints_*.ref), the spin parts, the refusals an unrestricted reference adds, a run that does not
# converge, and closed-shell water still on the restricted solver. Same SKIP guard.
terco_add_check(check_capi_uccsd check_capi_uccsd.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_capi_uccsd PRIVATE test-drive::test-drive terco_rccsd_ref_energies terco_uccsd_ref_energies
                      terco_c_interfaces)
set_tests_properties(terco/check_capi_uccsd PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The RI-CCSD and RI-CCSD(T) gradient references (pyscf_refs/ccsd_grad_water_*.ref, generate.py's gen_ccsd_grad): water
# distorted to C1, STO-3G and cc-pVDZ, frozen core 0 and 1. check_ccsd_grad_ref anchors their energies to terco's own
# RI-CCSD(T) and checks them against themselves (densities reproduce the energy, no net force); check_ccsd_grad_fd
# checks their gradient against five-point finite differences of terco's energy, before any terco gradient exists.
add_library(terco_ccsd_grad_support STATIC ccsd_grad_support.F90)
target_compile_definitions(terco_ccsd_grad_support PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(terco_ccsd_grad_support PUBLIC ${main_lib} terco_pyscf_ref_io terco_rccsd_test_support
                                                     terco_c_interfaces)
set_target_properties(terco_ccsd_grad_support PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)

terco_add_check(check_ccsd_grad_ref check_ccsd_grad_ref.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_ccsd_grad_ref PRIVATE test-drive::test-drive terco_ccsd_grad_support)
set_tests_properties(terco/check_ccsd_grad_ref PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The RI-CCSD Lambda solver (src/post_hf/ccsd/trc_rccsd_lambda.F90) against the Lambda norms and overlaps of the same
# references (it reads them, it is not on their "# files:" lines), DIIS on device and host, non-convergence, refusals.
terco_add_check(check_rccsd_lambda check_rccsd_lambda.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_lambda PRIVATE test-drive::test-drive terco_ccsd_grad_support)
set_tests_properties(terco/check_rccsd_lambda PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The unrelaxed RI-CCSD densities (src/post_hf/ccsd/trc_rccsd_density.F90) against the dense two-particle density
# in host loops (rccsd_density_host) at random and at converged amplitudes, and against the density probes of the
# same references (read, not on their "# files:" lines). The second entry caps the vvvv slabs from the environment.
terco_add_check(check_rccsd_density check_rccsd_density.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_sources(check_rccsd_density PRIVATE rccsd_density_host.F90)
target_link_libraries(check_rccsd_density PRIVATE test-drive::test-drive terco_ccsd_grad_support)
set_tests_properties(terco/check_rccsd_density PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
add_test(NAME terco/check_rccsd_density_chunked COMMAND check_rccsd_density)
set_tests_properties(
  terco/check_rccsd_density_chunked
  PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} SKIP_REGULAR_EXPRESSION "SKIP" ENVIRONMENT
             "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TERCO_CCDENS_D_CHUNK=1")

# The analytic RI-CCSD gradient (src/post_hf/ccsd/trc_rccsd_grad.F90) against the same references' GRAD (read, not
# on their "# files:" lines), against finite differences of terco's energy (degenerate and two-frozen-orbital cases)
# and its refusals. One finite-difference coordinate a case; the LONG entry does all of them.
terco_add_check(check_rccsd_grad check_rccsd_grad.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_rccsd_grad PRIVATE test-drive::test-drive terco_ccsd_grad_support)
set_tests_properties(terco/check_rccsd_grad PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
add_test(NAME terco/check_rccsd_grad_long COMMAND check_rccsd_grad long)
set_tests_properties(
  terco/check_rccsd_grad_long
  PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} SKIP_REGULAR_EXPRESSION "SKIP" LABELS LONG
             ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")

# The same gradient through the C ABI (trc_run_gradient after trc_run_rccsd, trc_check_rccsd_gradient): the same
# references, and the refusals the context decides.
terco_add_check(check_capi_rccsd_grad check_capi_rccsd_grad.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_capi_rccsd_grad PRIVATE test-drive::test-drive terco_ccsd_grad_support)
set_tests_properties(terco/check_capi_rccsd_grad PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

terco_add_check(check_ccsd_grad_fd check_ccsd_grad_fd.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_ccsd_grad_fd PRIVATE test-drive::test-drive terco_ccsd_grad_support)
# LONG: 144 SCF and RI-CCSD(T) runs, about 40 s on the host; the nightly run keeps it,
# check_ccsd_grad_fd_short runs on every PR.
set_tests_properties(terco/check_ccsd_grad_fd PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP" LABELS LONG)
add_test(NAME terco/check_ccsd_grad_fd_short COMMAND check_ccsd_grad_fd short)
set_tests_properties(
  terco/check_ccsd_grad_fd_short
  PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} SKIP_REGULAR_EXPRESSION "SKIP"
             ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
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
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_ao)
terco_add_check(check_sym_ao_f check_sym_ao.F90 NEEDS_BASIS NEEDS_PYSCF_REF ARGS f)
target_link_libraries(check_sym_ao_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_ao_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_ao_f)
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

# The SO-blocked SCF for Cs (trc_sym_scf, trc_scf_run's sym argument): the
# central oracle (symmetry vs C1 on the symmetrised geometry; RHF, UHF,
# B3LYP), irrep occupations and per-irrep orbital energies against pyscf
# (pyscf_refs/sym_scf_cs.ref), gradient symmetrisation, fixed occupations.
terco_add_check(check_sym_scf_cs check_sym_scf_cs.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_scf_cs PRIVATE test-drive::test-drive)

# The SCF with the skeleton Fock build (S14.3): for every group, the skeleton
# run against the C1 run and the S4 run (skeleton = .false.: full build, then
# symmetrize), RHF/UHF/B3LYP/wB97X, incremental on and off, and the plan's
# quartet counts (a silent fallback to the full build fails).
terco_add_check(check_sym_scf_skeleton check_sym_scf_skeleton.F90 NEEDS_BASIS)
target_link_libraries(check_sym_scf_skeleton PRIVATE test-drive::test-drive)

# Point group C2 (gauche H2O2 and N2H4: the rotation moves every atom): detection
# and pyscf's frame, SALC block-diagonality, the central oracle (RHF, UHF,
# B3LYP) and pyscf anchors (pyscf_refs/sym_c2.ref), gradient symmetrisation.
terco_add_check(check_sym_c2 check_sym_c2.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_c2 PRIVATE test-drive::test-drive)
# The point group C2v: frame and origin against pyscf, the SO basis
# (pyscf_refs/sym_c2v_so_dims.ref), the central oracle for RHF/UHF/B3LYP on
# water, formaldehyde, NH2 and nonplanar CH2Cl2 with the HOMO irrep, electrons
# per irrep and orbital energies per irrep against pyscf (pyscf_refs/sym_c2v.ref),
# the B1/B2 labels for a rotated input, gradient symmetrisation, fixed occupations.
terco_add_check(check_sym_c2v check_sym_c2v.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_c2v PRIVATE test-drive::test-drive)
# Requested subgroups: Cs and C2 requested on C2v molecules (water, nonplanar
# and axis-aligned CH2Cl2, NH2): pyscf's frame, SO dimensions, irrep occupations
# and orbital energies (pyscf_refs/sym_subgroup.ref), energy equal to C2v and C1.
terco_add_check(check_sym_subgroup check_sym_subgroup.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_subgroup PRIVATE test-drive::test-drive)
# The point group Ci (an inversion centre only): detection, the AO signs
# (-1)^l, block-diagonal S and H, the central oracle for RHF, UHF and B3LYP,
# and the gradient, on meso-CHFCl-CHFCl and N2H2F2 against pyscf
# (pyscf_refs/sym_ci.ref). Registered twice, as check_sym_ao is: the _f one is
# the uncontracted l = 0..3 set and skips below TERCO_LMAX=3.
terco_add_check(check_sym_ci check_sym_ci.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_ci PRIVATE test-drive::test-drive)
set_target_properties(check_sym_ci PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_ci)
terco_add_check(check_sym_ci_f check_sym_ci.F90 NEEDS_BASIS NEEDS_PYSCF_REF ARGS f)
target_link_libraries(check_sym_ci_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_ci_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_ci_f)
set_tests_properties(terco/check_sym_ci_f PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# Shell-pair orbit tables of the skeleton Fock build (trc_sym_pairs), no integrals:
# closure, partition, the sum-of-weights identity against the full quartet
# count, orbit-invariant Q and dsh, orbit counts of the S13 prototype, on water,
# B2H6, benzene and naphthalene. Registered twice, as check_sym_ci is (_f: the
# uncontracted l = 0..3 set, skipped below TERCO_LMAX=3).
terco_add_check(check_sym_pairs check_sym_pairs.F90 NEEDS_BASIS)
target_link_libraries(check_sym_pairs PRIVATE test-drive::test-drive)
set_target_properties(check_sym_pairs PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_pairs)
terco_add_check(check_sym_pairs_f check_sym_pairs.F90 NEEDS_BASIS ARGS f)
target_link_libraries(check_sym_pairs_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_pairs_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_pairs_f)
set_tests_properties(terco/check_sym_pairs_f PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# The skeleton Fock build (S14.2): symmetrized skeleton G against the full G for
# every enabled group, Cartesian and spherical, J/K/J+K, tiles on and off,
# incremental, random and converged densities, the exchange tiles (naphthalene
# per pull request; pentacene/hexacene, LONG), and the plan's quartet counts
# against the S13 prototype (water, B2H6; benzene and naphthalene, LONG).
# check_sym_fock_long holds the large systems; see its comment below.
# The quick variants rerun a small matrix under the engine routing (Rys / HGP),
# an orbit-closed bin split (TRC_BIN_CAP) and the orbit-aware sort (TRC_BIN_SORT);
# _f is the uncontracted l = 0..3 set (skipped below TERCO_LMAX=3).
terco_add_check(check_sym_fock check_sym_fock.F90 NEEDS_BASIS)
target_link_libraries(check_sym_fock PRIVATE test-drive::test-drive)
set_target_properties(check_sym_fock PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_fock)
foreach(_v hgp:TRC_RYS_CLASSES=none rys:TRC_RYS_CLASSES=all cap:TRC_BIN_CAP=40 sort:TRC_BIN_SORT=1)
  string(REPLACE ":" ";" _p "${_v}")
  list(GET _p 0 _n)
  list(GET _p 1 _e)
  terco_add_check(check_sym_fock_${_n} check_sym_fock.F90 NEEDS_BASIS ARGS quick)
  target_link_libraries(check_sym_fock_${_n} PRIVATE test-drive::test-drive)
  set_target_properties(check_sym_fock_${_n} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_fock_${_n})
  set_tests_properties(terco/check_sym_fock_${_n} PROPERTIES ENVIRONMENT
                       "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};${_e}")
endforeach()
# The McMurchie-Davidson engines' skeleton bra (S14.4): MD J forced on the
# uncontracted l = 0..3 set (skipped below TERCO_LMAX=3), MD J chosen by the
# size rule on an extended system, and MD J + MD exchange on water cc-pVQZ
# (skipped below TERCO_LMAX=4). Each checks the engine's own work counter.
foreach(_v md:TRC_MDJ=1 mdq:TRC_MDJ=1 mdrule: mdg:)
  string(REPLACE ":" ";" _p "${_v}")
  list(GET _p 0 _n)
  list(LENGTH _p _np)
  set(_env "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
  if(_np GREATER 1)
    list(GET _p 1 _e)
    if(NOT "${_e}" STREQUAL "")
      list(APPEND _env "${_e}")
    endif()
  endif()
  terco_add_check(check_sym_fock_${_n} check_sym_fock.F90 NEEDS_BASIS ARGS ${_n})
  target_link_libraries(check_sym_fock_${_n} PRIVATE test-drive::test-drive)
  set_target_properties(check_sym_fock_${_n} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_fock_${_n})
  set_tests_properties(terco/check_sym_fock_${_n} PROPERTIES ENVIRONMENT
                       "${_env}" SKIP_REGULAR_EXPRESSION "SKIP")
endforeach()
# mdq again with TRC_MDJ_SYM_LMAX=-1, in a TERCO_MDJ_GATHER_ALL build only (the
# only build that reads that variable, trc_mdj's sym_lmax_choice). The skeleton
# bra does not depend on it: mdj_skeleton_bra_available() is MDJ_GATHER_ALL .or.
# MDJ_SYM_LMAX < 0, fixed at build time, and the skeleton J always runs the
# gather kernels over the orbit representatives (bins_rep_weights). So in that
# build the plain check_sym_fock_mdq already asserts the restricted bra (pq(2)
# < pq(1)) and catches a wrong representative weight. What the variable changes
# is the FULL build: every (lp, lq) runs the gather kernels in both orders, none
# the symmetric ones, so this entry compares the skeleton against a full J from
# the same kernels, and its (P, Q) count from that path. A
# -DTERCO_MDJ_SYM_LMAX=-1 build has the restricted bra in plain mdq too; no CI
# job configures one.
if(TERCO_MDJ_GATHER_ALL)
  terco_add_check(check_sym_fock_mdq_bra check_sym_fock.F90 NEEDS_BASIS ARGS mdq)
  target_link_libraries(check_sym_fock_mdq_bra PRIVATE test-drive::test-drive)
  set_target_properties(check_sym_fock_mdq_bra PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_fock_mdq_bra)
  set_tests_properties(terco/check_sym_fock_mdq_bra PROPERTIES ENVIRONMENT
                       "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_MDJ=1;TRC_MDJ_SYM_LMAX=-1;TRC_DECON_SHELL_COST=0"
                       SKIP_REGULAR_EXPRESSION "SKIP")
endif()
# What runs where for the skeleton MD J Fock build:
#   mdq (every build, every pull request): MD J FORCED (TRC_MDJ=1) on contracted
#     water cc-pVDZ (both AO spaces) and B2H6 6-31G*. Needs no f function. In a
#     default build (symmetric Hermite kernels only) the skeleton build falls
#     back to the full MD J, and mdq asserts that fallback (pq(2) == pq(1));
#     the restricted skeleton bra (pq(2) < pq(1)) is checked only in a
#     TERCO_MDJ_GATHER_ALL build (the CI job that configures it) or a
#     TERCO_MDJ_SYM_LMAX=-1 one.
#   md (LMAX >= 3 only, skips below; every pull request): forced, the uncontracted
#     l = 0..3 set, water in both AO spaces. B2H6 in that set is mdlong (LONG).
#   mdrule (LONG, nightly only): eri%mdj_extended, the size rule choosing MD J
#     with nothing forced. It needs an extended system: the smallest found is
#     naphthalene in d-aug-cc-pVDZ (454 functions; benzene scores +0.23 against
#     -0.06, so the rule declines it), 6-7 minutes on the host. No per-PR check
#     reaches the size rule's choice, only the forced route.
set_tests_properties(terco/check_sym_fock_mdrule PROPERTIES LABELS LONG)
# The skeleton Fock build's size rule (sym_run_skeleton_size_rule): the atom
# orbits and the verdict for every system it was measured on, and the same SCF
# whichever path it takes. Three entries: the rule in charge, and
# TRC_SYM_SKELETON forcing each way.
foreach(_v auto: on:TRC_SYM_SKELETON=1 off:TRC_SYM_SKELETON=0)
  string(REPLACE ":" ";" _p "${_v}")
  list(GET _p 0 _n)
  list(LENGTH _p _np)
  set(_env "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
  if(_np GREATER 1)
    list(GET _p 1 _e)
    if(NOT "${_e}" STREQUAL "")
      list(APPEND _env "${_e}")
    endif()
  endif()
  terco_add_check(check_sym_skeleton_rule_${_n} check_sym_skeleton_rule.F90 NEEDS_BASIS)
  target_link_libraries(check_sym_skeleton_rule_${_n} PRIVATE test-drive::test-drive)
  set_target_properties(check_sym_skeleton_rule_${_n} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_skeleton_rule_${_n})
  set_tests_properties(terco/check_sym_skeleton_rule_${_n} PROPERTIES ENVIRONMENT "${_env}")
endforeach()
# Parity skipping: the Fock matrix with the
# dead-axis masks and the engine frame against the one without, on the planar
# and the mixed-mask molecules; _f is the uncontracted l = 0..3 set.
terco_add_check(check_sym_parity check_sym_parity.F90 NEEDS_BASIS)
target_link_libraries(check_sym_parity PRIVATE test-drive::test-drive)
set_target_properties(check_sym_parity PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_parity)
terco_add_check(check_sym_parity_f check_sym_parity.F90 NEEDS_BASIS ARGS f)
target_link_libraries(check_sym_parity_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_parity_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_parity_f)
set_tests_properties(terco/check_sym_parity_f PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
terco_add_check(check_sym_fock_f check_sym_fock.F90 NEEDS_BASIS ARGS f)
target_link_libraries(check_sym_fock_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_fock_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_fock_f)
set_tests_properties(terco/check_sym_fock_f PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# B2H6 in the three l = 0..3 variants (check_sym_fock_f, check_sym_fock_md,
# check_sym_parity_f): 4 of every 5 minutes of them on the host. Water in both
# AO spaces stays on every pull request; B2H6 (the D2h orbits that move atoms)
# runs here, LONG.
foreach(_v fock_flong:check_sym_fock.F90:flong fock_mdlong:check_sym_fock.F90:mdlong
           parity_flong:check_sym_parity.F90:flong)
  string(REPLACE ":" ";" _p "${_v}")
  list(GET _p 0 _n)
  list(GET _p 1 _src)
  list(GET _p 2 _mode)
  set(_env "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
  if("${_mode}" STREQUAL "mdlong")
    list(APPEND _env "TRC_MDJ=1")
  endif()
  terco_add_check(check_sym_${_n} ${_src} NEEDS_BASIS ARGS ${_mode})
  target_link_libraries(check_sym_${_n} PRIVATE test-drive::test-drive)
  set_target_properties(check_sym_${_n} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_${_n})
  set_tests_properties(terco/check_sym_${_n} PROPERTIES ENVIRONMENT "${_env}"
                       SKIP_REGULAR_EXPRESSION "SKIP" LABELS LONG)
endforeach()

# The skeleton nuclear gradient (S16): the projected skeleton gradient against
# the full one on the same engine, for every enabled group, Cartesian and
# spherical, J/K/J+K/long-range, RHF and UHF, random and converged densities,
# the range-separated two-pass sum, the work and survivor counts, the raw
# skeleton's translational invariance, that the raw skeleton is NOT a
# gradient, the production path (trc_scf_gradient with sym_geom) against C1
# with the forbidden components, and a finite difference of the reconverged
# SCF energy. _cap lowers TRC_BIN_CAP so split_large_bins fires; _f is the
# uncontracted l = 0..3 set WITH the split (skipped below TERCO_LMAX=3), the
# only combination that can hand grad_classes a class ordering its filter
# drops.
terco_add_check(check_sym_grad check_sym_grad.F90 NEEDS_BASIS)
target_link_libraries(check_sym_grad PRIVATE test-drive::test-drive)
set_target_properties(check_sym_grad PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_grad)
terco_add_check(check_sym_grad_cap check_sym_grad.F90 NEEDS_BASIS ARGS quick)
target_link_libraries(check_sym_grad_cap PRIVATE test-drive::test-drive)
set_target_properties(check_sym_grad_cap PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_grad_cap)
set_tests_properties(terco/check_sym_grad_cap PROPERTIES ENVIRONMENT
                     "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_BIN_CAP=40")
terco_add_check(check_sym_grad_f check_sym_grad.F90 NEEDS_BASIS ARGS f)
target_link_libraries(check_sym_grad_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_grad_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_grad_f)
set_tests_properties(terco/check_sym_grad_f PROPERTIES ENVIRONMENT
                     "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_BIN_CAP=40"
                     SKIP_REGULAR_EXPRESSION "SKIP")

# The larger systems of the four checks above and of check_sym_unique: the
# acenes, benzene, naphthalene, SF6 and the converged-density runs that took
# most of their time (host, loaded: check_sym_fock 390 s, check_sym_grad 725 s,
# check_sym_parity 305 s, check_sym_unique 300 s before the split). Each file's
# "long" mode runs exactly those cases, so every mechanism is still covered on
# every pull request by the small molecules and the large ones run nightly
# (TERCO_LONG_TESTS=ON).
foreach(_c fock grad parity unique)
  terco_add_check(check_sym_${_c}_long check_sym_${_c}.F90 NEEDS_BASIS ARGS long)
  target_link_libraries(check_sym_${_c}_long PRIVATE test-drive::test-drive)
  set_target_properties(check_sym_${_c}_long PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_${_c}_long)
  set_tests_properties(terco/check_sym_${_c}_long PROPERTIES LABELS LONG)
endforeach()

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

# Point group D2 (twisted ethylene and tetrafluoroethylene): detection and pyscf's
# frame (x, y order), SALC block-diagonality, the central oracle (RHF, UHF,
# B3LYP) and pyscf anchors (pyscf_refs/sym_d2.ref), the requested subgroup
# D2 -> C2, gradient symmetrisation.
terco_add_check(check_sym_d2 check_sym_d2.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_d2 PRIVATE test-drive::test-drive)
# The point group C2h (trans-N2H2, trans-glyoxal, anti ClH2C-CH2Cl): detection,
# frame against pyscf, SO dimensions (pyscf_refs/sym_c2h.ref), SALC
# block-diagonality, the central oracle for RHF/UHF/B3LYP with irrep occupations
# and orbital energies per irrep against pyscf, gradient symmetrisation.
# Registered twice, as check_sym_ci is (_f: the uncontracted l = 0..3 set).
terco_add_check(check_sym_c2h check_sym_c2h.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_c2h PRIVATE test-drive::test-drive)
set_target_properties(check_sym_c2h PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_c2h)
terco_add_check(check_sym_c2h_f check_sym_c2h.F90 NEEDS_BASIS NEEDS_PYSCF_REF ARGS f)
target_link_libraries(check_sym_c2h_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_c2h_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_c2h_f)
set_tests_properties(terco/check_sym_c2h_f PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
# Cs, C2 and Ci requested on C2h molecules in pyscf's frame
# (pyscf_refs/sym_c2h_subgroup.ref), energy equal to C2h and C1.
terco_add_check(check_sym_c2h_subgroup check_sym_c2h_subgroup.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_c2h_subgroup PRIVATE test-drive::test-drive)
# The point group D2h, the last Abelian group (planar ethylene and naphthalene,
# nonplanar diborane): detection, pyscf's frame (principal axes plus
# _adjust_planar_d2h), SALC block-diagonality, the central oracle for
# RHF/UHF/B3LYP with irrep occupations and orbital energies per irrep against
# pyscf (pyscf_refs/sym_d2h.ref), gradient symmetrisation. Registered twice
# (_f: the uncontracted l = 0..3 set), as check_sym_ci is.
terco_add_check(check_sym_d2h check_sym_d2h.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_d2h PRIVATE test-drive::test-drive)
set_target_properties(check_sym_d2h PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_d2h)
terco_add_check(check_sym_d2h_f check_sym_d2h.F90 NEEDS_BASIS NEEDS_PYSCF_REF ARGS f)
target_link_libraries(check_sym_d2h_f PRIVATE test-drive::test-drive)
set_target_properties(check_sym_d2h_f PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_d2h_f)
set_tests_properties(terco/check_sym_d2h_f PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
# C2v, C2h, Cs, C2 and Ci requested on D2h molecules in pyscf's frame
# (pyscf_refs/sym_d2h_subgroup.ref), energy equal to D2h and C1.
terco_add_check(check_sym_d2h_subgroup check_sym_d2h_subgroup.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_d2h_subgroup PRIVATE test-drive::test-drive)
# Symmetric and spherical tops, linear molecules and atoms (benzene, NH3, CH4, SF6,
# N2, CO, HCN, O2, Ne, O): the group and frame pyscf's detect_symm / get_subgroup
# give (trc_sym_tops), SO dimensions, the central oracle for RHF/UHF/B3LYP with the
# anchors in pyscf_refs/sym_tops.ref, benzene as C2v and Cs, gradient symmetrisation.
terco_add_check(check_sym_tops check_sym_tops.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_sym_tops PRIVATE test-drive::test-drive)

# The basis reader refuses an element whose basis needs an effective core
# potential (def2 from Rb on) instead of running it all-electron -- see
# check_basis_ecp_refused.F90's own header.
terco_add_check(check_basis_ecp_refused check_basis_ecp_refused.F90 NEEDS_BASIS)
target_link_libraries(check_basis_ecp_refused PRIVATE test-drive::test-drive)

# The scalar ECP one-electron matrix (trc_ecp_matrix) against pyscf's
# intor('ECPscalar'), fed the same def2-svp.json -- see
# check_ecp_matrix.F90's own header for the seven molecules.
foreach(case hi_svp ih_far xe csh snh4 i2 ch3i)
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/ecp_matrix_probe_${case}.bin)
  terco_add_check(check_ecp_matrix_${case} check_ecp_matrix.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${case} ${dump})
  target_link_libraries(check_ecp_matrix_${case} PRIVATE test-drive::test-drive)
  set_target_properties(check_ecp_matrix_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_ecp_matrix_${case})
endforeach()

# The ECP matrix's 3-centre screen against the unscreened build -- see
# check_ecp_screen.F90's own header.
terco_add_check(check_ecp_screen check_ecp_screen.F90 NEEDS_BASIS)
target_link_libraries(check_ecp_screen PRIVATE test-drive::test-drive)

# The ECP term of the analytic gradient: the derivative integrals against
# differences of the ECP matrix (one and two ECP atoms) and, over f shells,
# against pyscf's; RHF, UHF and RI-MP2 gradients against pyscf; the _f test an
# f-basis RHF gradient (skips below TERCO_LMAX=3); the _long test (LONG) the
# heavier integral and pyscf cases, and the _fd test (LONG) the HF, PBE, UHF
# and RI-MP2 gradients against differences of the energy -- see
# check_ecp_grad.F90's own header.
terco_add_check(check_ecp_grad check_ecp_grad.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_ecp_grad PRIVATE terco_c_interfaces test-drive::test-drive)
add_test(NAME terco/check_ecp_grad_f COMMAND check_ecp_grad f)
set_tests_properties(terco/check_ecp_grad_f PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
  SKIP_REGULAR_EXPRESSION "SKIPPED")
# The energy-difference half reconverges about fifty SCFs in def2-SVP (~3.5 min on one CPU thread) and,
# at TERCO_LMAX >= 3, twenty in def2-TZVP (several minutes more): nightly.
add_test(NAME terco/check_ecp_grad_fd COMMAND check_ecp_grad fd)
# LONG: with these the pull-request test took 84 s (nvfortran host, ctest -j 12).
add_test(NAME terco/check_ecp_grad_long COMMAND check_ecp_grad long)
set_tests_properties(terco/check_ecp_grad_fd terco/check_ecp_grad_long PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
  LABELS LONG)

# ECP phase 3: RHF/UHF/RKS on HI, the I atom, I2 and H2 with a ghost iodine
# in def2-SVP against pyscf (ecp_scf.ref, generate.py's gen_ecp_scf; mqc's
# own numbers are a secondary print only), plus the guess/Hirshfeld/gradient
# refusals and a restart-file round trip -- see check_ecp_scf.F90's own
# header.
add_executable(check_ecp_scf check_ecp_scf.F90)
target_compile_definitions(check_ecp_scf PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_ecp_scf PRIVATE ${main_lib} terco_c_interfaces terco_pyscf_ref_io
                                             test-drive::test-drive)
target_include_directories(check_ecp_scf PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/check_ecp_scf COMMAND check_ecp_scf)
set_tests_properties(terco/check_ecp_scf PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                     ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# The C API's ECP state: trc_set_ecp_json, the partial-ECP refusal, a
# refused basis load leaving the context as it was, the basis/charge guard,
# the arrays/libcint/trc_context_basis refusals, RI-MP2's frozen-core
# refusal and the restart file's ECP checks -- see check_ecp_capi.F90's own
# header.
terco_add_check(check_ecp_capi check_ecp_capi.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_ecp_capi PRIVATE terco_c_interfaces test-drive::test-drive)

# The step-timing tables' layout: work/rate columns only where something
# counted -- see check_step_table_report.F90's own header.
terco_add_check(check_step_table_report check_step_table_report.F90)
target_link_libraries(check_step_table_report PRIVATE test-drive::test-drive)

# A basis above this build's four-centre ceiling is refused with a message,
# not run into NaN integrals and an eigensolver failure.
terco_add_check(check_lmax_refusal check_lmax_refusal.F90)
target_link_libraries(check_lmax_refusal PRIVATE test-drive::test-drive terco_c_interfaces)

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
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  add_test(NAME terco/check_pyscf_refs_fresh
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/pyscf_refs/check_staleness.py)
  set_tests_properties(
    terco/check_pyscf_refs_fresh
    PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
  # refhash.py's own tests: an edit to one generator restales only its
  # references, a shared helper exactly its users', a comment none.
  add_test(NAME terco/check_refhash
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/pyscf_refs/test_refhash.py)
endif()

#
# The translated XC kernels against libxc, through the values
# test/pyscf_refs/generate.py's gen_xc_kernels() records in reference_xc.dat.
# Every derivative to second order, both spin cases, eleven decades of
# density. Needs no GPU and no pyscf to run; pyscf only to regenerate it.
#
terco_add_check(check_xc check_xc.F90)
target_link_libraries(check_xc PRIVATE test-drive::test-drive)

# The quadrature against closed forms: Lebedev moments, the partition of
# unity, an exact radial Gaussian, and sums of Gaussians and Slaters over
# water integrating to the atom count.
terco_add_check(check_grid check_grid.F90 NEEDS_BASIS)
target_link_libraries(check_grid PRIVATE test-drive::test-drive)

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
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_BIN_CAP=3")
# The Rys-quadrature diagonal Schwarz bound (trc_schwarz_rys.F90,
# schwarz_bounds_rys) against the HGP whole-block one it replaces
# (schwarz_bounds_hgp): same hp_* primitive-pair data, same Q, agreement
# checked to round-off. Water/formamide in cc-pVDZ on every build; water in
# cc-pVQZ (g on O) only when the build's own LMAX reaches 4.
# One ctest entry per case (the case name is the argument); the g and h ones
# self-skip below their ceiling.
add_executable(check_schwarz_rys_vs_hgp check_schwarz_rys_vs_hgp.F90)
target_compile_definitions(check_schwarz_rys_vs_hgp PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_schwarz_rys_vs_hgp PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io
                                                       test-drive::test-drive)
target_include_directories(check_schwarz_rys_vs_hgp PRIVATE ${CMAKE_BINARY_DIR}/modules)
foreach(case water_dz formamide_dz water_qz water_5z)
  add_test(NAME terco/check_schwarz_rys_vs_hgp_${case} COMMAND check_schwarz_rys_vs_hgp ${case})
  set_tests_properties(terco/check_schwarz_rys_vs_hgp_${case} PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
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
set_tests_properties(terco/check_decontract_si PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                   ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")
# The split policy (trc_decontract_options_t): which groups the shell price
# and the diffuse split cut up, by shell count, and that the RHF energy is the
# same under every policy.
terco_add_check(check_decontract_policy check_decontract_policy.F90 NEEDS_BASIS)
target_link_libraries(check_decontract_policy PRIVATE test-drive::test-drive)
# Only the kept-whole energy on the larger systems (w5, (H2S)4, disiloxane):
# the pull-request run takes (H2O)3, (H2S)2 and SiH4, which hold each shape.
add_test(NAME terco/check_decontract_policy_long COMMAND check_decontract_policy long)
set_tests_properties(terco/check_decontract_policy_long PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
  LABELS LONG)
# Dropping a general contraction's redundant primitives (trc_basis_json's
# prune_block) against pyscf's cc-pVDZ counts and against the energy the
# unpruned (BSE-literal) basis gives.
terco_add_check(check_prune_primitives check_prune_primitives.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_prune_primitives PRIVATE test-drive::test-drive)
# trc_scf_file (restart) must refuse a saved SCF whose basis was pruned
# differently from the one being loaded into -- cc-pVDZ's general
# contraction changes shape under TRC_PRUNE_PRIMITIVES, so a save/load pair
# that disagrees on it is exactly the "different basis file of the same
# size" case trc_scf_file.F90's own header already promises to catch.
terco_add_check(check_scf_file_prune check_scf_file_prune.F90 NEEDS_BASIS)
target_link_libraries(check_scf_file_prune PRIVATE test-drive::test-drive)
terco_add_check(check_scf_lindep_gap check_scf_lindep_gap.F90 NEEDS_BASIS)
target_link_libraries(check_scf_lindep_gap PRIVATE test-drive::test-drive)
# Second-order SCF (--soscf, trc_scf_soscf.F90): water (DIIS and --soscf
# agree, and match pyscf), the O2- case where plain DIIS stalls above the
# true minimum and --soscf escapes it, and the open-shell refusal -- see
# check_soscf.F90's own header for the pyscf references.
terco_add_check(check_soscf check_soscf.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_soscf PRIVATE test-drive::test-drive)
# Geometric direct minimisation's numerical core (trc_scf_gdm.F90): the L-BFGS
# two-loop recursion against a dense BFGS update, the curvature guard, a
# convex quadratic, and the preconditioner, step-control and descent helpers.
terco_add_check(check_scf_gdm check_scf_gdm.F90)
target_link_libraries(check_scf_gdm PRIVATE test-drive::test-drive)
# GDM as a step mode of trc_scf_run (trc_scf_gdm_step.F90), end to end: HF, UHF,
# RKS/UKS, PCM, density fitting and a linearly dependent basis against pyscf, the
# default handover, the rejected-step path, the returned orbitals, the refusals
# and the "no downhill step" stop -- see check_scf_gdm_run.F90's own header.
terco_add_check(check_scf_gdm_run check_scf_gdm_run.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_scf_gdm_run PRIVATE test-drive::test-drive)
# The SCF convergence aids (`mom`, `level_shift_until`): the MOM ordering on a
# synthetic problem, ground states against the plain runs and pyscf, the shift
# kept on through DIIS and its stall guard, MOM holding a swapped HOMO/LUMO
# occupation against pyscf's maximum overlap method (pyscf_refs/scf_mom.ref),
# and trc_set_scf_stabilise through the C ABI.
terco_add_check(check_scf_stabilise check_scf_stabilise.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_scf_stabilise PRIVATE terco_c_interfaces test-drive::test-drive)

# trc_set_gdm through the C ABI: bad arguments, and each of its three values
# reaching the SCF -- see check_capi_gdm.F90's own header.
terco_add_check(check_capi_gdm check_capi_gdm.F90 NEEDS_BASIS
                ARGS ${CMAKE_CURRENT_BINARY_DIR})
target_link_libraries(check_capi_gdm PRIVATE terco_c_interfaces test-drive::test-drive)

# RI-MP2 and the CPHF response refuse a mom-held non-aufbau reference -- see
# check_post_scf_aufbau.F90's own header.
terco_add_check(check_post_scf_aufbau check_post_scf_aufbau.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_post_scf_aufbau PRIVATE terco_c_interfaces test-drive::test-drive)
# build_631g against trc_basis_from_json, on water through a five-water
# cluster -- the one check allowed to call build_631g for its own basis
# (see that subroutine's comment in trc_test_basis.F90). Water through
# five waters, not one geometry: a per-shell coefficient scale error can
# still agree with the reference to several digits at a single small
# geometry, which is what let the common_fac_sp regression this check
# guards against go unnoticed before.
terco_add_check(check_basis_631g_ref check_basis_631g_ref.F90 NEEDS_BASIS)
target_link_libraries(check_basis_631g_ref PRIVATE test-drive::test-drive)
# The spherical (pure) AO space against pyscf's cart=False: water in
# def2-SVP and cc-pVDZ, a three-water cluster in def2-SVP, SiH4 in
# cc-pVDZ, and the OH radical open-shell in cc-pVDZ. See check_spherical.F90's
# own header for the reference numbers' provenance and def2-svp.json's own
# (copied from gmshpc's data/basis, itself the Basis Set Exchange's JSON
# bundle -- same source and format as every other file in basis_sets/).
terco_add_check(check_spherical check_spherical.F90 NEEDS_BASIS)
target_link_libraries(check_spherical PRIVATE test-drive::test-drive)
terco_add_check(sad_atoms sad_atoms.F90 NEEDS_BASIS)
target_link_libraries(sad_atoms PRIVATE test-drive::test-drive)
terco_add_check(sadq_atoms sadq_atoms.F90 NEEDS_BASIS)
target_link_libraries(sadq_atoms PRIVATE test-drive::test-drive)
# The spherical averaging itself (trc_sad.F90's `average_atom_density`):
# determinism, block proportionality and trace preservation on a free
# O/cc-pVTZ atom's s/p/d/f shells, plus Tr(D S) = Z through the full
# trc_sad_build pipeline when this build's one-/two-electron ceiling
# reaches f (see sad_sphavg.F90's own header).
terco_add_check(sad_sphavg sad_sphavg.F90 NEEDS_BASIS)
target_link_libraries(sad_sphavg PRIVATE test-drive::test-drive)
terco_add_check(sap_guess sap_guess.F90 NEEDS_BASIS)
target_link_libraries(sap_guess PRIVATE test-drive::test-drive)
terco_add_check(sapcmp sapcmp.F90 NEEDS_BASIS)
target_link_libraries(sapcmp PRIVATE test-drive::test-drive)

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
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_nosym)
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
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_nosym_f)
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
                ARGS water.xyz basis_sets/6-31gs.json ${CMAKE_CURRENT_BINARY_DIR}/fock_nosym_many_probe_water_631gs.bin water_631gs)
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
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_fock_split)
terco_add_check(check_fock_split_ccpvtz check_fock_split.F90 NEEDS_BASIS
                ARGS h2o2.xyz basis_sets/cc-pvtz.json)
target_link_libraries(check_fock_split_ccpvtz PRIVATE test-drive::test-drive)
set_target_properties(check_fock_split_ccpvtz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_fock_split_ccpvtz)
# cc-pVTZ runs the enumerated nosym kernel with f functions: minutes on the host.
set_tests_properties(terco/check_fock_split_ccpvtz PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP" LABELS LONG)
# cc-pVDZ: general contraction (decontracted working basis), ~6 s on the host.
terco_add_check(check_fock_split_ccpvdz check_fock_split.F90 NEEDS_BASIS
                ARGS h2o2.xyz basis_sets/cc-pvdz.json)
target_link_libraries(check_fock_split_ccpvdz PRIVATE test-drive::test-drive)
set_target_properties(check_fock_split_ccpvdz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_fock_split_ccpvdz)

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
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_rys_vs_hgp_631gs)
set_target_properties(check_rys_vs_hgp_ccpvdz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_rys_vs_hgp_ccpvdz)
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
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_rys_grad_fd_631gs)
terco_add_check(check_rys_grad_fd_ccpvdz check_rys_grad_fd.F90 NEEDS_BASIS
                ARGS basis_sets/cc-pvdz.json)
target_link_libraries(check_rys_grad_fd_ccpvdz PRIVATE test-drive::test-drive)
set_target_properties(check_rys_grad_fd_ccpvdz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_rys_grad_fd_ccpvdz)
terco_add_check(check_rys_grad_fd_ccpvtz check_rys_grad_fd.F90 NEEDS_BASIS
                ARGS basis_sets/cc-pvtz.json)
target_link_libraries(check_rys_grad_fd_ccpvtz PRIVATE test-drive::test-drive)
set_target_properties(check_rys_grad_fd_ccpvtz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_rys_grad_fd_ccpvtz)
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
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_mdj_grad_${_tag})
endforeach()
# cc-pVTZ reaches f: SKIPs below TERCO_LMAX=3 (as check_rys_grad_fd_ccpvtz).
terco_add_check(check_mdj_grad_ccpvtz check_mdj_grad.F90 NEEDS_BASIS ARGS basis_sets/cc-pvtz.json)
target_link_libraries(check_mdj_grad_ccpvtz PRIVATE test-drive::test-drive)
set_target_properties(check_mdj_grad_ccpvtz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_mdj_grad_ccpvtz)
set_tests_properties(terco/check_mdj_grad_ccpvtz PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
# LONG: only the whole (density count, functional) matrix and the rank shares
# on CH2Cl2 (~35 s of each basis's pull-request time before they moved here).
# The pull-request run takes the rank shares on H2O2, whose high-l classes
# (pd, dd) have a single MD chunk by default: a chunk taken twice is still
# caught there (every rank then takes that one chunk), but a wrong rank stride
# that leaves a chunk past the first to no rank is not. The _qlen
# registrations below force several chunks per class to catch that per PR. The
# exchange segments' share of the rank-share test has not been checked this way.
foreach(_case 631gs:basis_sets/6-31gs.json ccpvdz:basis_sets/cc-pvdz.json
              ccpvdz_split:basis_sets/cc-pvdz.json,split)
  string(REGEX REPLACE ":.*" "" _tag "${_case}")
  string(REGEX REPLACE "^[^:]*:" "" _args "${_case}")
  string(REPLACE "," ";" _args "${_args}")
  add_test(NAME terco/check_mdj_grad_${_tag}_long COMMAND check_mdj_grad_${_tag} ${_args} long)
  set_tests_properties(terco/check_mdj_grad_${_tag}_long PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
    LABELS LONG)
endforeach()
# The pull-request executables again with the MD ket chunk length forced short
# (TRC_MDJ_QLEN, trc_mdj's chunk_length), so H2O2's high-l classes have several
# chunks and the rank-share test sees a chunk past the first that no rank takes.
# 6-31G* needs 2 kets per chunk and cc-pVDZ 8 to catch a rank stride of
# nranks+1 there; each run takes about as long as the default one.
add_test(NAME terco/check_mdj_grad_631gs_qlen COMMAND check_mdj_grad_631gs basis_sets/6-31gs.json)
set_tests_properties(terco/check_mdj_grad_631gs_qlen PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_MDJ_QLEN=2")
add_test(NAME terco/check_mdj_grad_ccpvdz_qlen COMMAND check_mdj_grad_ccpvdz basis_sets/cc-pvdz.json)
set_tests_properties(terco/check_mdj_grad_ccpvdz_qlen PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_MDJ_QLEN=8")

#
# The density screen of the two-electron gradient: only the density blocks of
# the terms a launch has (Coulomb when jfac /= 0, exchange when kfac /= 0, a pair
# table's weights likewise) are counted. Fused launches bit for bit the old
# six-block screen; exchange-only and Coulomb-only launches keep fewer quartets
# and stay within the dropped quartets' bound of the unscreened gradient; pair
# tables with no Coulomb or no exchange weight; the MD Coulomb switch's full
# gradients against the fused ones; the exchange tiles of the MD route's
# exchange-only pass (same survivors, smaller plan, RHF and UHF, on the head of
# gly40). Glycine tripeptide (its first 20 atoms; all 24 in the LONG run), STO-3G.
#
terco_add_check(check_grad_screen check_grad_screen.F90 NEEDS_BASIS
                ARGS basis_sets/sto-3g.json)
target_link_libraries(check_grad_screen PRIVATE test-drive::test-drive)
set_tests_properties(terco/check_grad_screen PROPERTIES
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_RYS_CLASSES=none")
# LONG: only the tests whose input the pull-request run shrinks (not the chain
# tile tests), on the full tripeptide (24 atoms) and benzene for the MD switch;
# the pull-request run takes its first 20 atoms and trans glyoxal.
add_test(NAME terco/check_grad_screen_long COMMAND check_grad_screen basis_sets/sto-3g.json long)
set_tests_properties(terco/check_grad_screen_long PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_RYS_CLASSES=none"
  LABELS LONG)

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

# The same with f functions (cc-pVTZ: the (31|30), (33|10) ... pair kernels).
# Skips on a build below LMAX=3 (check_grad_pairs.F90's setup). LONG: 370 s on
# a loaded host at LMAX=3.
terco_add_check(check_grad_pairs_ccpvtz check_grad_pairs.F90 NEEDS_BASIS
                ARGS basis_sets/cc-pvtz.json)
target_link_libraries(check_grad_pairs_ccpvtz PRIVATE test-drive::test-drive)
set_target_properties(check_grad_pairs_ccpvtz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_grad_pairs_ccpvtz)
set_tests_properties(terco/check_grad_pairs_ccpvtz PROPERTIES
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_RYS_CLASSES=none"
  SKIP_REGULAR_EXPRESSION "SKIP" LABELS LONG)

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
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_lr_exchange_grad_fd_631gs)
terco_add_check(check_lr_exchange_grad_fd_ccpvdz check_lr_exchange_grad_fd.F90 NEEDS_BASIS
                ARGS basis_sets/cc-pvdz.json)
target_link_libraries(check_lr_exchange_grad_fd_ccpvdz PRIVATE test-drive::test-drive)
set_target_properties(check_lr_exchange_grad_fd_ccpvdz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_lr_exchange_grad_fd_ccpvdz)
set_tests_properties(
  terco/check_lr_exchange_grad_fd_631gs terco/check_lr_exchange_grad_fd_ccpvdz
  PROPERTIES ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")

# The FULL analytic gradient (eri%gradient + trc_1e_gradient + nuclear
# repulsion) against finite differences of terco's own fully reconverged
# SCF energy -- RHF water, UHF OH -- see check_full_grad_fd.F90's header.
terco_add_check(check_full_grad_fd check_full_grad_fd.F90 NEEDS_BASIS)
target_link_libraries(check_full_grad_fd PRIVATE test-drive::test-drive)

# The incremental Fock build against full builds, run for run: RHF, UHF, a
# range-separated UKS and C-PCM -- see check_scf_incremental.F90's own header.
terco_add_check(check_scf_incremental check_scf_incremental.F90 NEEDS_BASIS)
target_link_libraries(check_scf_incremental PRIVATE test-drive::test-drive)

# The analytic PCM (C-PCM/IEF-PCM) gradient term (trc_pcm_grad's grad_qv +
# grad_nuc + grad_solver) against finite differences of terco's own fully
# reconverged SCF energy -- water (both models) and formamide (IEF-PCM,
# whose atoms sit close enough to exercise the switching-function
# derivative) -- see check_pcm_grad_fd.F90's own header.
terco_add_check(check_pcm_grad_fd check_pcm_grad_fd.F90 NEEDS_BASIS)
target_link_libraries(check_pcm_grad_fd PRIVATE test-drive::test-drive)

# The same PCM gradient term against pyscf's own solvent-wrapped
# Gradients class (water/6-31G*, both models) -- see
# check_pcm_grad_vs_pyscf.F90's own header.
terco_add_check(check_pcm_grad_vs_pyscf check_pcm_grad_vs_pyscf.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_pcm_grad_vs_pyscf PRIVATE test-drive::test-drive)
# Both targets compile the same source module: separate module directories.
set_target_properties(check_pcm_grad_vs_pyscf PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_pcm_grad_vs_pyscf)
# The same on water/cc-pVTZ, the f case (skips below LMAX=3).
terco_add_check(check_pcm_grad_vs_pyscf_ccpvtz check_pcm_grad_vs_pyscf.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                ARGS basis_sets/cc-pvtz.json pcm_grad_ccpvtz.ref)
target_link_libraries(check_pcm_grad_vs_pyscf_ccpvtz PRIVATE test-drive::test-drive)
set_target_properties(check_pcm_grad_vs_pyscf_ccpvtz PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_pcm_grad_vs_pyscf_ccpvtz)

#
# The SCF/gradient reuse added for a sequence of nearby geometries (the FD
# Hessian, a later geometry optimiser): trc_pair_eri_cache_t and
# project_density (trc_scf_context.F90) -- see check_scf_reuse.F90's own
# header.
#
terco_add_check(check_scf_reuse check_scf_reuse.F90 NEEDS_BASIS)
target_link_libraries(check_scf_reuse PRIVATE test-drive::test-drive terco_c_interfaces)

# The same full analytic gradient, on SPHERICAL cc-pVDZ bases (water/RHF,
# formamide/RHF, OH/UHF), against pyscf's own Gradients class at a
# converged density -- the one check that exercises trc_scf_gradient's own
# spherical fold (see check_full_grad_vs_pyscf.F90's own header).
terco_add_check(check_full_grad_vs_pyscf check_full_grad_vs_pyscf.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_full_grad_vs_pyscf PRIVATE test-drive::test-drive)

# The FULL KS-DFT gradient, SAME recipe as check_xc_grad_vs_pyscf.F90
# (terco's own converged orbitals and grid, no pyscf SCF) but with NO
# force_cart: cc-pVDZ comes back SPHERICAL here, exercising
# trc_scf_gradient's fold TOGETHER with the XC term (see
# check_dft_grad_vs_pyscf.F90's own header) -- water/formamide RKS
# PBE/B3LYP on spherical cc-pVDZ and Cartesian 6-31G*, and UKS PBE/B3LYP
# NH2 from a fixed (core-guess) initial density -- B3LYP NH2 is the
# GLOBAL-hybrid UKS case (nonzero func%exx, omega/exx_lr still zero).
foreach(case water_pbe_ccpvdz_sph water_b3lyp_ccpvdz_sph
             formamide_pbe_ccpvdz_sph formamide_b3lyp_ccpvdz_sph
             formamide_pbe_631gs formamide_b3lyp_631gs
             nh2_pbe_ccpvdz_sph nh2_b3lyp_ccpvdz_sph
             water_wb97x_ccpvdz_sph nh2_wb97x_ccpvdz_sph
             water_wb97xv_ccpvdz_sph nh2_wb97xv_ccpvdz_sph
             water_r2scan_ccpvdz_sph water_tpss_ccpvdz_sph water_m06l_ccpvdz_sph
             formamide_r2scan_ccpvdz_sph formamide_r2scan_631gs nh2_r2scan_ccpvdz_sph
             water_wb97mv_ccpvdz_sph nh2_wb97mv_ccpvdz_sph
             water_wb97xv_ccpvtz_sph)
  if(case MATCHES "^(water|nh2|formamide)_(r2scan|tpss|m06l|wb97mv)_(631gs|ccpvdz_sph)$")
    # Meta-GGAs (trc_xc_grad.F90's META-GGA): RKS and, on NH2, UKS;
    # wB97M-V is the meta-GGA with VV10 and erf exchange.
    set(xyz ${CMAKE_MATCH_1}.xyz)
    set(func ${CMAKE_MATCH_2})
    if(func STREQUAL "wb97mv")
      set(func wb97m-v)
    endif()
    if(CMAKE_MATCH_3 STREQUAL "631gs")
      set(json basis_sets/6-31gs.json)
    else()
      set(json basis_sets/cc-pvdz.json)
    endif()
  elseif(case STREQUAL "water_pbe_ccpvdz_sph")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func pbe)
  elseif(case STREQUAL "water_b3lyp_ccpvdz_sph")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func b3lyp)
  elseif(case STREQUAL "formamide_pbe_ccpvdz_sph")
    set(xyz formamide.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func pbe)
  elseif(case STREQUAL "formamide_b3lyp_ccpvdz_sph")
    set(xyz formamide.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func b3lyp)
  elseif(case STREQUAL "formamide_pbe_631gs")
    set(xyz formamide.xyz)
    set(json basis_sets/6-31gs.json)
    set(func pbe)
  elseif(case STREQUAL "formamide_b3lyp_631gs")
    set(xyz formamide.xyz)
    set(json basis_sets/6-31gs.json)
    set(func b3lyp)
  elseif(case STREQUAL "nh2_b3lyp_ccpvdz_sph")
    set(xyz nh2.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func b3lyp)
  elseif(case STREQUAL "water_wb97x_ccpvdz_sph")
    # Range-separated hybrid, spherical, RKS -- the full assembled
    # wB97X gradient (semilocal GGA term + trc_scf_grad.F90's own
    # long-range exchange pass) through trc_scf_gradient, SPHERICAL
    # fold included, guarded against pyscf's own analytic gradient.
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func wb97x)
  elseif(case STREQUAL "nh2_wb97x_ccpvdz_sph")
    # Same, UKS (ndens=2): the erf long-range exchange gradient's
    # unrestricted (per-spin-channel) pass, guarded for real rather
    # than only the RHF path check_lr_exchange_grad_vs_pyscf.F90 covers.
    set(xyz nh2.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func wb97x)
  elseif(case STREQUAL "water_wb97xv_ccpvdz_sph")
    # VV10 nonlocal correlation (wB97X-V), RKS, spherical -- the semilocal
    # GGA term, the erf long-range exchange gradient, AND
    # trc_vv10_grad%vv10_gradient_add's nonlocal term, all three assembled
    # by trc_scf_gradient. grid_response left at trc_scf_gradient's own
    # default (OFF, this program's own `.false.` below) -- pyscf's own
    # nlc gradient has no grid-response term to match against, see
    # trc_vv10_grad.F90's own header.
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func wb97x-v)
  elseif(case STREQUAL "nh2_wb97xv_ccpvdz_sph")
    # Same, UKS (ndens=2, fixed core-guess density) -- VV10 reads the
    # TOTAL density only (trc_vv10_grad.F90's own header), so this is the
    # one case that checks the UKS reduction (dtot = dens_a + dens_b)
    # for real.
    set(xyz nh2.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func wb97x-v)
  elseif(case STREQUAL "water_wb97xv_ccpvtz_sph")
    # The f case of the one above it, RKS: every term of the wB97X-V
    # gradient (1e, Coulomb + erf exchange 4c, GGA XC, VV10) through an f
    # shell and the spherical fold. Skips below LMAX=3.
    set(xyz water.xyz)
    set(json basis_sets/cc-pvtz.json)
    set(func wb97x-v)
  else()
    set(xyz nh2.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func pbe)
  endif()
  set(glev 3)
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/dft_grad_probe_${case}.bin)
  terco_add_check(check_dft_grad_vs_pyscf_${case} check_dft_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${xyz} ${json} ${func} ${glev} ${dump} ${case})
  target_link_libraries(check_dft_grad_vs_pyscf_${case} PRIVATE test-drive::test-drive)
  # Its own module directory: every case compiles the same source, whose
  # module would otherwise race into one shared directory.
  set_target_properties(check_dft_grad_vs_pyscf_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_dft_grad_vs_pyscf_${case})
endforeach()

# The CLI's --grad against a direct trc_run_gradient/trc_gradient call on
# the same molecule/basis/guess -- see check_cli_grad.F90's own header.
# Needs the terco_cli executable itself (src/cli/CMakeLists.txt, added AFTER
# this directory by the root CMakeLists.txt, but still within the same
# configure run -- $<TARGET_FILE:...> is a generator expression, resolved
# at generate time, so the forward reference is fine); TERCO_BUILD_APP is
# a separate switch from TERCO_ENABLE_TESTING, so this is guarded on it
# rather than assumed.
if(TERCO_BUILD_APP)
  set(_cli_grad_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_grad_probe.json)
  terco_add_check(check_cli_grad check_cli_grad.F90 NEEDS_BASIS
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_grad_probe})
  target_link_libraries(check_cli_grad PRIVATE test-drive::test-drive)
  # `add_dependencies(check_cli_grad terco_cli)` belongs in
  # src/cli/CMakeLists.txt, not here: that target does not exist yet in THIS
  # directory's own configure pass (src/cli/ is added after test/ by the root
  # CMakeLists.txt), only by generate time -- which is exactly why the
  # ARGS above is a generator expression and the explicit build-order
  # dependency is not.
  unset(_cli_grad_probe)

  # The same comparison, for a KS-DFT gradient (--func pbe): the CLI's
  # --grad is NOT refused for an LDA/GGA functional any more (this
  # branch's own lift of trc_run_gradient's DFT refusal) -- see
  # check_cli_grad_dft.F90's own header.
  set(_cli_grad_dft_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_grad_dft_probe.json)
  terco_add_check(check_cli_grad_dft check_cli_grad_dft.F90 NEEDS_BASIS
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_grad_dft_probe})
  target_link_libraries(check_cli_grad_dft PRIVATE test-drive::test-drive)
  unset(_cli_grad_dft_probe)

  # --rimp2 --grad through the CLI: its JSON gradient against metalquicha's
  # RI-MP2 references (four-centre and --df), and a UHF reference refused --
  # see check_cli_grad_rimp2.F90's own header.
  set(_cli_grad_rimp2_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_grad_rimp2_probe.json)
  terco_add_check(check_cli_grad_rimp2 check_cli_grad_rimp2.F90
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_grad_rimp2_probe})
  target_link_libraries(check_cli_grad_rimp2 PRIVATE test-drive::test-drive)
  unset(_cli_grad_rimp2_probe)

  # The same comparison for --df --grad (B3LYP: fitted J, fitted K, XC) --
  # see check_cli_grad_df.F90's own header.
  set(_cli_grad_df_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_grad_df_probe.json)
  terco_add_check(check_cli_grad_df check_cli_grad_df.F90 NEEDS_BASIS
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_grad_df_probe})
  target_link_libraries(check_cli_grad_df PRIVATE test-drive::test-drive)
  unset(_cli_grad_df_probe)

  # --tddft through the CLI: energies, the [tddft] TOML table, the gradient with
  # and without the grid response, and the refusals -- see check_cli_tddft.F90's
  # own header.
  set(_cli_tddft_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_tddft_probe.json)
  terco_add_check(check_cli_tddft check_cli_tddft.F90 NEEDS_PYSCF_REF
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_tddft_probe})
  target_link_libraries(check_cli_tddft PRIVATE test-drive::test-drive)
  foreach(_mode grad grid refusals)
    add_test(NAME terco/check_cli_tddft_${_mode}
             COMMAND check_cli_tddft $<TARGET_FILE:terco_cli> ${_cli_tddft_probe}_${_mode}.json ${_mode})
    set_tests_properties(terco/check_cli_tddft_${_mode} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                         ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
  endforeach()
  unset(_cli_tddft_probe)

  # trc_main's own CLI-string lowercasing (--func, --guess, ...) --
  # see check_cli_lowercase.F90's own header for the nvfortran miscompile
  # this guards against.
  set(_cli_lowercase_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_lowercase_probe.json)
  terco_add_check(check_cli_lowercase check_cli_lowercase.F90
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_lowercase_probe})
  target_link_libraries(check_cli_lowercase PRIVATE test-drive::test-drive)
  unset(_cli_lowercase_probe)

  # The SCF's own account of a non-converged run, and the stall guard's line,
  # on the CLI's output -- see check_cli_stabilise.F90's own header.
  terco_add_check(check_cli_stabilise check_cli_stabilise.F90
                  ARGS $<TARGET_FILE:terco_cli> ${CMAKE_CURRENT_BINARY_DIR}/cli_stabilise.out)
  target_link_libraries(check_cli_stabilise PRIVATE test-drive::test-drive)

  # --gdm, --gdm-start, --gdm-max-rotation and their [scf.convergence] keys
  # reaching the SCF -- see check_cli_gdm.F90's own header.
  terco_add_check(check_cli_gdm check_cli_gdm.F90
                  ARGS $<TARGET_FILE:terco_cli> ${CMAKE_CURRENT_BINARY_DIR}/cli_gdm_work)
  target_link_libraries(check_cli_gdm PRIVATE test-drive::test-drive)

  # The end-of-SCF HOMO/LUMO energies in the CLI's --json, RHF and UHF,
  # against pyscf -- see check_cli_homo_lumo.F90's own header.
  set(_cli_homo_lumo_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_homo_lumo_probe.json)
  terco_add_check(check_cli_homo_lumo check_cli_homo_lumo.F90 NEEDS_BASIS
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_homo_lumo_probe})
  target_link_libraries(check_cli_homo_lumo PRIVATE test-drive::test-drive)
  unset(_cli_homo_lumo_probe)

  # The "timings" and "build" objects of the CLI's --json: which keys per
  # option, finite and positive values, the nesting of the stage times --
  # see check_cli_timings.F90's own header.
  set(_cli_timings_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_timings_probe.json)
  terco_add_check(check_cli_timings check_cli_timings.F90 NEEDS_BASIS
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_timings_probe})
  target_link_libraries(check_cli_timings PRIVATE test-drive::test-drive)
  unset(_cli_timings_probe)

  # The TOML input files (docs/INPUT.md): same numbers as the equivalent
  # flags, paths relative to the file, the "input" echo with a flag
  # overriding the file, and every malformed file refused by name -- see
  # check_cli_input.F90's own header.
  set(_cli_input_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_input_work)
  terco_add_check(check_cli_input check_cli_input.F90
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_input_workdir})
  target_link_libraries(check_cli_input PRIVATE test-drive::test-drive)
  unset(_cli_input_workdir)

  # What --json carries beyond the energies: orbital sets, the SCF's iteration table and events, the RI-MP2
  # total, the polarizability, the Pulay-only gradient and the file a failed run still writes -- see
  # check_cli_json.F90's own header.
  set(_cli_json_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_json_work)
  terco_add_check(check_cli_json check_cli_json.F90 NEEDS_PYSCF_REF
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_json_workdir})
  target_link_libraries(check_cli_json PRIVATE test-drive::test-drive terco_rccsd_ref_energies)
  # The error codes and stages the CLI writes, compared with docs/sphinx/output.md
  target_sources(check_cli_json PRIVATE ${PROJECT_SOURCE_DIR}/src/cli/trc_run_codes.F90)
  unset(_cli_json_workdir)

  # The dipole moment and the unrestricted <S^2> in --json against pyscf's dip_moment and spin_square (spherical and
  # Cartesian bases, DFT, an ECP, a charged molecule, UHF/UKS, a spin-contaminated radical) -- see
  # check_cli_properties.F90's own header.
  set(_cli_properties_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_properties_work)
  terco_add_check(check_cli_properties check_cli_properties.F90 NEEDS_PYSCF_REF
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_properties_workdir})
  target_link_libraries(check_cli_properties PRIVATE test-drive::test-drive)
  unset(_cli_properties_workdir)

  # RI-CCSD(T) through the CLI: the flags, a TOML file, the summary and the JSON against pyscf's DF-CCSD(T),
  # the convergence flags, a CCSD that does not converge and every refusal -- see check_cli_rccsd.F90's own
  # header. Same SKIP guard as the integral-level checks.
  set(_cli_rccsd_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_rccsd_work)
  terco_add_check(check_cli_rccsd check_cli_rccsd.F90 NEEDS_PYSCF_REF
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_rccsd_workdir})
  target_link_libraries(check_cli_rccsd PRIVATE test-drive::test-drive terco_rccsd_ref_energies terco_ccsd_grad_support)
  set_tests_properties(terco/check_cli_rccsd PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
  unset(_cli_rccsd_workdir)
  # The open-shell RI-CCSD(T) through the CLI (an odd electron count, --uhf N): the JSON, box and summary against
  # pyscf's DF-UCCSD(T), the exit statuses, the open-shell refusals and closed-shell water unchanged -- see
  # check_cli_uccsd.F90's own header.
  set(_cli_uccsd_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_uccsd_work)
  terco_add_check(check_cli_uccsd check_cli_uccsd.F90 NEEDS_PYSCF_REF
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_uccsd_workdir})
  target_link_libraries(check_cli_uccsd PRIVATE test-drive::test-drive terco_rccsd_ref_energies
                        terco_uccsd_ref_energies)
  set_tests_properties(terco/check_cli_uccsd PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
  unset(_cli_uccsd_workdir)
  # The symmetry keywords through the CLI (--symmetry, --symmetry-tol,
  # --irrep-nelec, the TOML keys): HOCl symmetry=auto against pyscf's electrons
  # per irrep and energy and against a symmetry-off run on the symmetrised
  # geometry, the report, symmetry off unchanged, and every refusal -- see
  # check_sym_cli.F90's own header.
  set(_sym_cli_workdir ${CMAKE_CURRENT_BINARY_DIR}/sym_cli_work)
  terco_add_check(check_sym_cli check_sym_cli.F90 NEEDS_PYSCF_REF
                  ARGS $<TARGET_FILE:terco_cli> ${_sym_cli_workdir})
  target_link_libraries(check_sym_cli PRIVATE test-drive::test-drive)
  unset(_sym_cli_workdir)

  # Effective core potentials through the CLI: the basis's own ECP and the
  # valence electron count, --ecp and a TOML [basis] ecp, and a partial ECP
  # refused -- see check_cli_ecp.F90's own header.
  set(_cli_ecp_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_ecp_work)
  terco_add_check(check_cli_ecp check_cli_ecp.F90 NEEDS_PYSCF_REF
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_ecp_workdir})
  target_link_libraries(check_cli_ecp PRIVATE test-drive::test-drive)
  unset(_cli_ecp_workdir)

  # The incremental Fock build's switches through the CLI: on by default,
  # off with --no-incremental or a TOML `incremental = false`, contradictory
  # switches refused -- see check_cli_incremental.F90's own header.
  set(_cli_incremental_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_incremental_work)
  terco_add_check(check_cli_incremental check_cli_incremental.F90
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_incremental_workdir})
  target_link_libraries(check_cli_incremental PRIVATE test-drive::test-drive)
  unset(_cli_incremental_workdir)

  # --hessian's JSON (frequencies, ZPE, thermal corrections, G_tot)
  # against pyscf's own analytic RHF/STO-3G Hessian and harmonic_
  # analysis/thermo, water -- see check_cli_hessian.F90's own header for
  # the tolerances and why they are what they are.
  set(_cli_hessian_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_hessian_probe.json)
  terco_add_check(check_cli_hessian check_cli_hessian.F90 NEEDS_PYSCF_REF
                  ARGS $<TARGET_FILE:terco_cli> ${_cli_hessian_probe})
  target_link_libraries(check_cli_hessian PRIVATE test-drive::test-drive)
  unset(_cli_hessian_probe)

  #
  # --opt (DL-FIND). The stub refusal runs in EVERY build (TERCO_BUILD_APP
  # alone, not TERCO_ENABLE_DLFIND) -- it is exactly the path the default
  # TERCO_ENABLE_DLFIND=OFF build takes, and it costs nothing to check
  # even with DL-FIND on (where it is skipped, below: there is nothing
  # "without DL-FIND built" to assert there).
  #
  # The geometry and the basis path are spelled out here: _xyz and _env
  # belong to src/cli/CMakeLists.txt, which is configured after this file.
  # No WILL_FAIL: PASS_REGULAR_EXPRESSION already decides the result, and
  # WILL_FAIL would invert it.
  set(_opt_xyz ${PROJECT_SOURCE_DIR}/test)
  set(_opt_env "TERCO_BASIS_PATH=${PROJECT_SOURCE_DIR}/test/basis_sets")
  if(NOT TERCO_ENABLE_DLFIND)
    # $<TARGET_FILE:terco_cli>, not a bare target name: terco_cli is not
    # defined yet in THIS directory's configure pass (app/ is added AFTER
    # test/ by the root CMakeLists.txt) -- same forward-reference as
    # terco_add_check's own ARGS above, see that comment.
    add_test(NAME terco/cli_opt_refused_without_dlfind
             COMMAND $<TARGET_FILE:terco_cli> ${_opt_xyz}/water.xyz -b sto-3g --opt --silent)
    set_tests_properties(
      terco/cli_opt_refused_without_dlfind
      PROPERTIES ENVIRONMENT "${_opt_env}" PASS_REGULAR_EXPRESSION
                 "TERCO_ENABLE_DLFIND=OFF")
  endif()

  if(TERCO_ENABLE_DLFIND)
    # The CLI's --opt --json end to end: the "optimization" JSON block,
    # and that <name>_opt.xyz/_traj.xyz were actually written -- see
    # check_cli_opt.F90's own header.
    set(_cli_opt_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_probe.json)
    set(_cli_opt_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_work)
    terco_add_check(check_cli_opt check_cli_opt.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_probe} ${_cli_opt_workdir})
    target_link_libraries(check_cli_opt PRIVATE test-drive::test-drive)
    unset(_cli_opt_probe)
    unset(_cli_opt_workdir)

    # --opt --tddft: the geometry optimisation of an excited state (CIS formaldehyde S1)
    # -- see check_cli_tddft_opt.F90's own header.
    set(_cli_tddft_opt_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_tddft_opt_probe.json)
    set(_cli_tddft_opt_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_tddft_opt_work)
    terco_add_check(check_cli_tddft_opt check_cli_tddft_opt.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_tddft_opt_probe} ${_cli_tddft_opt_workdir})
    target_link_libraries(check_cli_tddft_opt PRIVATE test-drive::test-drive)
    unset(_cli_tddft_opt_probe)
    unset(_cli_tddft_opt_workdir)

    # --logger's effect on --opt/--opt-freq's own output -- the step
    # table at info, the SCF driver's full per-iteration table only at
    # verbose/debug, never a per-displacement SCF table under --opt-freq's
    # FD Hessian -- see check_cli_opt_logging.F90's own header.
    set(_cli_opt_logging_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_logging_work)
    terco_add_check(check_cli_opt_logging check_cli_opt_logging.F90
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_logging_workdir})
    target_link_libraries(check_cli_opt_logging PRIVATE test-drive::test-drive)
    unset(_cli_opt_logging_workdir)

    # The loose sanity check against metalquicha's own quoted water/HCN
    # optimisations (mqc's basis differs from terco's by ~2e-8 Eh) --
    # see check_opt_vs_mqc.F90's own header. A scratch work dir, same
    # reasoning as check_cli_opt's own _cli_opt_workdir: --opt now writes
    # <geometry>_opt.xyz/_traj.xyz into the CLI's CWD (app/main.F90), so
    # the CLI runs with that CWD set to a dir under the BUILD tree, never
    # test/ itself (this check's own WORKING_DIRECTORY, ctest's convention).
    set(_cli_opt_mqc_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_mqc_probe.json)
    set(_cli_opt_mqc_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_mqc_work)
    terco_add_check(check_opt_vs_mqc check_opt_vs_mqc.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_mqc_probe} ${_cli_opt_mqc_workdir})
    target_link_libraries(check_opt_vs_mqc PRIVATE test-drive::test-drive)
    unset(_cli_opt_mqc_probe)
    unset(_cli_opt_mqc_workdir)

    # The real anchor: terco's --opt (tight --opt-gtol 1e-5) against
    # pyscf's own analytic RHF/STO-3G gradient driving scipy's L-BFGS-B
    # (test/pyscf_refs/generate.py's gen_opt, opt_water.ref/opt_hcn.ref)
    # -- a different language, SCF implementation and optimiser. hcn.xyz
    # starts from the exact geometry gen_opt's "hcn" case does; water.xyz
    # does not (see check_opt_vs_pyscf.F90's own header) -- both converge
    # to the same minimum regardless, which is what this check compares.
    # See check_opt_vs_pyscf.F90's own header for the tolerances. A
    # separate work dir PER CASE, so the water and hcn ctest cases (which
    # can run concurrently under -j) never share a CWD.
    # water_cpcm: the same water start in a C-PCM continuum (eps 78.3553,
    # gen_opt's pcm="C-PCM"), the anchor for --opt --pcm.
    foreach(case water hcn water_cpcm)
      set(_cli_opt_pyscf_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_pyscf_probe_${case}.json)
      set(_cli_opt_pyscf_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_pyscf_work_${case})
      set(_cli_opt_pyscf_xyz ${case}.xyz)
      set(_cli_opt_pyscf_extra "")
      if(case STREQUAL "water_cpcm")
        set(_cli_opt_pyscf_xyz water.xyz)
        set(_cli_opt_pyscf_extra "--pcm cpcm --eps 78.3553")
      endif()
      terco_add_check(check_opt_vs_pyscf_${case} check_opt_vs_pyscf.F90 NEEDS_PYSCF_REF
                      ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_pyscf_xyz} opt_${case} ${_cli_opt_pyscf_probe}
                           ${_cli_opt_pyscf_workdir} ${_cli_opt_pyscf_extra})
      target_link_libraries(check_opt_vs_pyscf_${case} PRIVATE test-drive::test-drive)
      # Its own module directory: both cases compile the same source, whose
      # helper module would otherwise race into one shared directory (see
      # check_df_grad_ints_${case}'s own comment above for the same fix).
      set_target_properties(check_opt_vs_pyscf_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                            ${CMAKE_CURRENT_BINARY_DIR}/mod_check_opt_vs_pyscf_${case})
      unset(_cli_opt_pyscf_probe)
      unset(_cli_opt_pyscf_workdir)
      unset(_cli_opt_pyscf_xyz)
      unset(_cli_opt_pyscf_extra)
    endforeach()

    # The SAME water/hcn vs pyscf+scipy comparison as check_opt_vs_pyscf_*
    # above, but through terco_opt.h ONLY -- terco.h for the context
    # (molecule, basis, method) and trc_opt_capi.F90's own handles for the
    # optimiser, never trc_dlfind_bridge's Fortran types directly, and no
    # terco_cli subprocess at all. See check_capi_opt.F90's own header.
    # Needs terco_c_interfaces (defined below, in this same directory --
    # a forward reference, same as check_lmax_refusal's own above) and
    # terco::terco_opt (src/opt/CMakeLists.txt, added by the root
    # CMakeLists.txt before this directory).
    terco_add_check(check_capi_opt check_capi_opt.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
    target_link_libraries(check_capi_opt PRIVATE test-drive::test-drive terco_c_interfaces
                                                 terco_opt_c_interfaces terco::terco_opt)

    # The excited-state optimisation's state watch (gap window, pair change, strict mode) on synthetic roots --
    # see check_opt_followed_state.F90's own header.
    terco_add_check(check_opt_followed_state check_opt_followed_state.F90)
    target_link_libraries(check_opt_followed_state PRIVATE test-drive::test-drive terco::terco_opt)

    # --opt with RI-MP2 and a double hybrid through terco_opt.h
    # (trc_opt_set_rimp2): each step's energy is the correlated total whose
    # gradient DL-FIND gets -- see check_opt_correlated.F90's own header.
    terco_add_check(check_opt_correlated check_opt_correlated.F90 NEEDS_BASIS)
    target_link_libraries(check_opt_correlated PRIVATE test-drive::test-drive terco_c_interfaces
                                                       terco_opt_c_interfaces terco::terco_opt)

    # Every --opt-algorithm/--opt-coords combination terco exposes
    # converges water/STO-3G to the existing opt_water anchor -- see
    # check_opt_algorithms.F90's own header. One shared work dir: the
    # runs inside this single ctest case are sequential (test-drive's own
    # parallel=.false.), so they can reuse it.
    set(_cli_opt_alg_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_algorithms_work)
    terco_add_check(check_opt_algorithms check_opt_algorithms.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_alg_workdir})
    target_link_libraries(check_opt_algorithms PRIVATE test-drive::test-drive)
    unset(_cli_opt_alg_workdir)

    # Invalid --opt-* combinations are refused before DL-FIND ever runs --
    # see check_opt_refusals.F90's own header. None of these ever reach
    # the write-the-xyz-outputs code (every case is refused before DL-FIND
    # runs at all), but the CLI still writes its --silent run's redirected
    # stdout somewhere, so it gets a work dir too, for the same reason as
    # every other check here.
    set(_cli_opt_refusals_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_refusals_work)
    terco_add_check(check_opt_refusals check_opt_refusals.F90
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_refusals_workdir})
    target_link_libraries(check_opt_refusals PRIVATE test-drive::test-drive)
    unset(_cli_opt_refusals_workdir)

    # The transition-state search: P-RFO (Cartesian, terco's own
    # analytic-from-FD Hessian) and the dimer method (no Hessian) on the
    # HCN<->HNC isomerisation, agreeing with each other and showing
    # exactly one imaginary mode -- see check_opt_ts.F90's own header.
    set(_cli_opt_ts_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_ts_work)
    terco_add_check(check_opt_ts check_opt_ts.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_ts_workdir})
    target_link_libraries(check_opt_ts PRIVATE test-drive::test-drive)
    unset(_cli_opt_ts_workdir)

    # --opt-connect: both the dimer method and P-RFO (the pinned
    # libdlfind's terco-patches branch fixes the crash the latter used
    # to hit) -- see check_opt_connect.F90's own header.
    set(_cli_opt_connect_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_connect_work)
    terco_add_check(check_opt_connect check_opt_connect.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_connect_workdir})
    target_link_libraries(check_opt_connect PRIVATE test-drive::test-drive)
    unset(_cli_opt_connect_workdir)

    # --opt-algorithm stochastic, a fast fixed-seed global search --
    # see check_opt_global.F90's own header.
    set(_cli_opt_global_probe ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_global_probe.json)
    set(_cli_opt_global_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_global_work)
    terco_add_check(check_opt_global check_opt_global.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_global_probe} ${_cli_opt_global_workdir})
    target_link_libraries(check_opt_global PRIVATE test-drive::test-drive)
    unset(_cli_opt_global_probe)
    unset(_cli_opt_global_workdir)

    # --opt-neb / climbing-image NEB on HCN<->HNC -- see check_opt_neb.F90's
    # own header for why its settings are what they are (measured to
    # finish cleanly on this delicate 3-atom system without ever hitting
    # terco's own overlap-matrix diagonalisation failure).
    set(_cli_opt_neb_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_neb_work)
    terco_add_check(check_opt_neb check_opt_neb.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_neb_workdir})
    target_link_libraries(check_opt_neb PRIVATE test-drive::test-drive)
    unset(_cli_opt_neb_workdir)
    set_tests_properties(terco/check_opt_neb PROPERTIES LABELS LONG)   # ~70-100 s on a gcc-15 CI runner; nightly only

    # --opt-frozen: water with atom 1 frozen -- see check_opt_frozen.F90's
    # own header.
    set(_cli_opt_frozen_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_frozen_work)
    terco_add_check(check_opt_frozen check_opt_frozen.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_frozen_workdir})
    target_link_libraries(check_opt_frozen PRIVATE test-drive::test-drive)
    unset(_cli_opt_frozen_workdir)

    # --opt-constrain: water's H-O-H angle (HDLC) against a from-scratch
    # 2-parameter scipy minimisation of the two free O-H bond lengths
    # (test/pyscf_refs/generate.py's gen_opt_constrained,
    # opt_constrained_water_angle.ref), plus a bond constraint checked for
    # internal consistency only -- see check_opt_constrain.F90's own header.
    set(_cli_opt_constrain_workdir ${CMAKE_CURRENT_BINARY_DIR}/cli_opt_constrain_work)
    terco_add_check(check_opt_constrain check_opt_constrain.F90 NEEDS_PYSCF_REF
                    ARGS $<TARGET_FILE:terco_cli> ${_cli_opt_constrain_workdir})
    target_link_libraries(check_opt_constrain PRIVATE test-drive::test-drive)
    unset(_cli_opt_constrain_workdir)

    # An installed DLFIND=ON terco can start at all: cmake --install to a
    # scratch prefix, then run the installed binary for real (not just
    # check libdlfind.so landed in lib/) -- see
    # test/install_dlfind_check.cmake's own header for why this needs its
    # own check (Findlibdlfind.cmake's EXCLUDE_FROM_ALL drops libdlfind's
    # own install() rules, so without src/cli/CMakeLists.txt's explicit
    # install(TARGETS dlfind ...) the installed binary fails at load,
    # silently as far as the REST of this test suite is concerned since
    # none of it runs installed). Fast: one install (copying what is
    # already built) and one `terco --version`.
    add_test(
      NAME terco/install_dlfind
      COMMAND
        ${CMAKE_COMMAND} -DCMAKE_COMMAND=${CMAKE_COMMAND} -DBUILD_DIR=${CMAKE_BINARY_DIR}
        -DPREFIX=${CMAKE_CURRENT_BINARY_DIR}/install_dlfind_check_prefix -P
        ${CMAKE_CURRENT_SOURCE_DIR}/install_dlfind_check.cmake)

    # A static libterco needs a static libterco_opt: see
    # check_static_terco_opt.cmake's own header (the multi-rank MPI_IN_PLACE
    # hang). Linux ELF only, where objdump reads the NEEDED entries.
    if(NOT TERCO_BUILD_SHARED
       AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
       AND CMAKE_OBJDUMP)
      add_test(
        NAME terco/static_terco_opt
        COMMAND
          ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:terco_cli> -DOPT=$<TARGET_FILE:terco_opt>
          -DOBJDUMP=${CMAKE_OBJDUMP} -P ${CMAKE_CURRENT_SOURCE_DIR}/check_static_terco_opt.cmake)
    endif()
  endif()
endif()

# The FULL KS-DFT gradient (the above, plus trc_xc_grad's LDA/GGA
# exchange-correlation term) against finite differences of terco's own
# fully reconverged KS-DFT energy, at two grid levels -- RKS SVWN/PBE on
# water, UKS PBE on the OH radical -- see check_xc_grad_fd.F90's header.
terco_add_check(check_xc_grad_fd check_xc_grad_fd.F90 NEEDS_BASIS)
target_link_libraries(check_xc_grad_fd PRIVATE test-drive::test-drive)
# LONG: over half of the whole suite's time (1091 of 1973 s on a gcc-15 CI
# runner, 1920 s on a slow one), so pull requests skip it (`ctest -LE LONG`)
# and the nightly scheduled CI run on main runs it with everything else.
# scf_robust, scf_dh and check_df_grad_fd are LONG for the same reason.
set_tests_properties(terco/check_xc_grad_fd PROPERTIES LABELS LONG)

# The VV10 gradient's own formula, isolated from the SCF entirely: a
# fixed-density finite difference of E_nlc[D] alone -- see
# check_vv10_grad_fixedd_fd.F90's own header for why this is a sharper
# gate than check_xc_grad_fd's reconverged-SCF wB97X-V case.
terco_add_check(check_vv10_grad_fixedd_fd check_vv10_grad_fixedd_fd.F90 NEEDS_BASIS)
target_link_libraries(check_vv10_grad_fixedd_fd PRIVATE test-drive::test-drive)
# LONG: the L2 (denser VV10 grid) cases and the second hydrogen; the full four-case
# run takes about 90 s (host, one thread).
# check_vv10_grad_fixedd_fd_short runs the two L1 cases (RKS and UKS) on every PR.
set_tests_properties(terco/check_vv10_grad_fixedd_fd PROPERTIES LABELS LONG)
add_test(NAME terco/check_vv10_grad_fixedd_fd_short COMMAND check_vv10_grad_fixedd_fd short)
set_tests_properties(terco/check_vv10_grad_fixedd_fd_short PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")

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

# E_xc and V_xc on the same grid and density, twenty functionals, RKS and
# UKS, against test/pyscf_refs/xc_energy.ref.
terco_add_check(check_xc_energy check_xc_energy.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_xc_energy PRIVATE test-drive::test-drive)
# LONG: all 52 functionals, 246 s (host, ctest -j 10). check_xc_energy_short runs
# 11 of them on every PR, one per distinct composition path (see pr_names in
# check_xc_energy.F90); the nightly run keeps the full list.
set_tests_properties(terco/check_xc_energy PROPERTIES LABELS LONG)
add_test(NAME terco/check_xc_energy_short COMMAND check_xc_energy short)
set_tests_properties(terco/check_xc_energy_short PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")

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

terco_add_check(check_hirshfeld check_hirshfeld.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_hirshfeld PRIVATE test-drive::test-drive)

# CHELPG charges (trc_chelpg) against mqc's recipe in pyscf (chelpg.ref) and
# mqc's own Fortran numbers, plus the sum rule, translation and atom-order
# invariance, the grid's exclusion rule and the refusals -- see the file's
# own header.
terco_add_check(check_chelpg check_chelpg.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_chelpg PRIVATE test-drive::test-drive terco_c_interfaces)

# Hirshfeld-condensed Fukui indices (trc_capi's trc_fukui_hirshfeld) against
# metalquicha's own fukui_indices at its own test_fukui case, and the
# CHELPG-condensed variant (trc_fukui_scheme) against pyscf
# (fukui_chelpg.ref) -- see the file's own header.
terco_add_check(check_fukui check_fukui.F90 NEEDS_PYSCF_REF)
target_link_libraries(check_fukui PRIVATE test-drive::test-drive terco_c_interfaces)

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
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/rys_grad_probe_${b}.bin)
  terco_add_check(check_rys_grad_vs_pyscf_${b} check_rys_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${json} ${dump} ${b})
  target_link_libraries(check_rys_grad_vs_pyscf_${b} PRIVATE test-drive::test-drive)
  # Both ${b} targets compile the SAME source, which now defines a module --
  # each needs its own Fortran_MODULE_DIRECTORY or the two .mod writes race
  # (same fix as check_df_grad_ints_${case}'s own comment below).
  set_target_properties(check_rys_grad_vs_pyscf_${b} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_rys_grad_vs_pyscf_${b})
endforeach()

# The FULL KS-DFT gradient against pyscf's own grad.RKS/grad.UKS, at
# terco's own converged orbitals AND terco's own grid (see
# check_xc_grad_vs_pyscf.F90's header) -- SVWN/PBE/B3LYP on water and
# formamide, UKS PBE on the OH radical.
foreach(case water_svwn_631gs water_pbe_631gs water_b3lyp_631gs
             water_svwn_ccpvdz water_pbe_ccpvdz water_b3lyp_ccpvdz
             formamide_pbe_ccpvdz formamide_b3lyp_ccpvdz
             oh_pbe_631gs)
  if(case STREQUAL "water_svwn_631gs")
    set(xyz water.xyz)
    set(json basis_sets/6-31gs.json)
    set(func svwn)
    set(glev 3)
  elseif(case STREQUAL "water_pbe_631gs")
    set(xyz water.xyz)
    set(json basis_sets/6-31gs.json)
    set(func pbe)
    set(glev 3)
  elseif(case STREQUAL "water_b3lyp_631gs")
    set(xyz water.xyz)
    set(json basis_sets/6-31gs.json)
    set(func b3lyp)
    set(glev 3)
  elseif(case STREQUAL "water_svwn_ccpvdz")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func svwn)
    set(glev 3)
  elseif(case STREQUAL "water_pbe_ccpvdz")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func pbe)
    set(glev 3)
  elseif(case STREQUAL "water_b3lyp_ccpvdz")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func b3lyp)
    set(glev 3)
  elseif(case STREQUAL "formamide_pbe_ccpvdz")
    set(xyz formamide.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func pbe)
    set(glev 3)
  elseif(case STREQUAL "formamide_b3lyp_ccpvdz")
    set(xyz formamide.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func b3lyp)
    set(glev 3)
  else()
    set(xyz oh.xyz)
    set(json basis_sets/6-31gs.json)
    set(func pbe)
    set(glev 3)
  endif()
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/xc_grad_probe_${case}.bin)
  terco_add_check(check_xc_grad_vs_pyscf_${case} check_xc_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${xyz} ${json} ${func} ${glev} ${dump} ${case})
  target_link_libraries(check_xc_grad_vs_pyscf_${case} PRIVATE test-drive::test-drive)
  # Every ${case} target in both foreach loops below compiles the SAME
  # source, which now defines a module -- each needs its own
  # Fortran_MODULE_DIRECTORY or the .mod writes race (same fix as
  # check_df_grad_ints_${case}'s own comment below).
  set_target_properties(check_xc_grad_vs_pyscf_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_xc_grad_vs_pyscf_${case})
endforeach()

# The SAME full KS-DFT gradient, grid_response=.true. on BOTH sides (see
# check_xc_grad_vs_pyscf.F90's header, and generate.py's gen_xc_grad
# docstring on why pyscf's own grid is built fresh here rather than
# overridden) -- RKS SVWN/PBE on water, UKS PBE on NH2 (a genuinely
# open-shell, non-degenerate-SOMO case -- check_xc_grad_fd.F90's own
# header explains why NH2 and not OH).
foreach(case water_svwn_631gs water_pbe_631gs nh2_pbe_631gs
             water_wb97x_631gs water_wb97x_ccpvdz
             water_r2scan_631gs water_tpss_631gs water_m06l_631gs
             nh2_r2scan_631gs nh2_tpss_631gs formamide_r2scan_631gs)
  if(case MATCHES "^(water|nh2|formamide)_(r2scan|tpss|m06l)_(631gs|ccpvdz)$")
    # Meta-GGAs: the tau term in all three grid-response channels
    # (trc_xc_grad.F90's META-GGA), RKS and, on NH2, UKS.
    set(xyz ${CMAKE_MATCH_1}.xyz)
    set(func ${CMAKE_MATCH_2})
    if(CMAKE_MATCH_3 STREQUAL "631gs")
      set(json basis_sets/6-31gs.json)
    else()
      set(json basis_sets/cc-pvdz.json)
    endif()
    set(glev 3)
  elseif(case STREQUAL "water_svwn_631gs")
    set(xyz water.xyz)
    set(json basis_sets/6-31gs.json)
    set(func svwn)
    set(glev 3)
  elseif(case STREQUAL "water_pbe_631gs")
    set(xyz water.xyz)
    set(json basis_sets/6-31gs.json)
    set(func pbe)
    set(glev 3)
  elseif(case STREQUAL "water_wb97x_631gs")
    # Range-separated hybrid (wB97X: nonzero omega/exx_lr -- see
    # src/xc/trc_xc_grad.F90's own header on why lifting the refusal
    # there is safe): the semilocal GGA part is this grid-response term,
    # the erf(omega r)/r long-range exchange is trc_scf_grad.F90's own
    # (grad-rsh's) eri%gradient second pass, grid-independent.
    set(xyz water.xyz)
    set(json basis_sets/6-31gs.json)
    set(func wb97x)
    set(glev 3)
  elseif(case STREQUAL "water_wb97x_ccpvdz")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
    set(func wb97x)
    set(glev 3)
  else()
    set(xyz nh2.xyz)
    set(json basis_sets/6-31gs.json)
    set(func pbe)
    set(glev 3)
  endif()
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/xc_grad_probe_gridresp_${case}.bin)
  terco_add_check(check_xc_grad_vs_pyscf_gridresp_${case} check_xc_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${xyz} ${json} ${func} ${glev} ${dump} ${case} 1)
  target_link_libraries(check_xc_grad_vs_pyscf_gridresp_${case} PRIVATE test-drive::test-drive)
  set_target_properties(check_xc_grad_vs_pyscf_gridresp_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_xc_grad_vs_pyscf_gridresp_${case})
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
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/lr_exchange_grad_probe_${b}.bin)
  terco_add_check(check_lr_exchange_grad_vs_pyscf_${b} check_lr_exchange_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${json} ${dump} ${b})
  target_link_libraries(check_lr_exchange_grad_vs_pyscf_${b} PRIVATE test-drive::test-drive)
  set_target_properties(check_lr_exchange_grad_vs_pyscf_${b} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_lr_exchange_grad_vs_pyscf_${b})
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
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/onee_grad_probe_${case}.bin)
  terco_add_check(check_1e_grad_vs_pyscf_${case} check_1e_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${xyz} ${json} ${dump} ${case})
  target_link_libraries(check_1e_grad_vs_pyscf_${case} PRIVATE test-drive::test-drive)
  set_target_properties(check_1e_grad_vs_pyscf_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_1e_grad_vs_pyscf_${case})
endforeach()

#
# eri%fock against a committed pyscf raw int2e reference, on a fixed
# density -- the first comparison that can exercise an f shell (l=3).
# check_rys_fock_vs_pyscf.F90 skips itself (stop 0, after printing SKIP)
# when the basis needs more l than this build's TRC_LMAX reaches, exactly
# the way check_nosym_f does, so it is registered unconditionally and at
# every ceiling: a build that CAN reach f always runs it -- this exercises the ordinary eri%fock dispatch,
# whichever scheme ends up routing an f class once TERCO_LMAX reaches 3.
#
# water/cc-pVDZ has no f on O and passes TODAY, at LMAX=2: the proof that
# the AO permutation and the per-AO normalisation this shares with the
# rys_grad case (pyscf's cart=True does not keep a JSON's literal shell
# order, and its Cartesian d/f components are not all unit-normalised the
# way this build's are) are right before any f kernel exists to test.
# water/cc-pVTZ (f on O) and formamide/def2-TZVP (f on C, N and O --
# formamide.xyz, an idealised planar geometry) are the f cases: at
# TERCO_LMAX=3 they run for real against test/pyscf_refs/rys_fock_*.ref,
# which the LMAX=3 CI job requires to exist (see check_rys_fock_vs_pyscf.F90's
# own FAIL-not-SKIP branch for a missing reference at that ceiling).
#
foreach(case water_ccpvdz water_ccpvtz formamide_def2tzvp)
  # The gate is 1e-9 by default, tightened per case where measurement
  # leaves ample margin: water/cc-pVTZ measures 8e-13, four orders of
  # magnitude under even 1e-10, so it is passed explicitly here.
  # Formamide/def2-TZVP measures 2.6e-11 -- a real size effect (more atoms,
  # more AOs, not noise) -- and keeps the 1e-9 default rather than risk a
  # false red on a larger system tested later.
  set(tol 1e-9)
  if(case STREQUAL "water_ccpvdz")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
  elseif(case STREQUAL "water_ccpvtz")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvtz.json)
    set(tol 1e-10)
  else()
    set(xyz formamide.xyz)
    set(json basis_sets/def2-tzvp.json)
  endif()
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/rys_fock_probe_${case}.bin)
  terco_add_check(check_rys_fock_vs_pyscf_${case} check_rys_fock_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${xyz} ${json} ${dump} ${tol})
  target_link_libraries(check_rys_fock_vs_pyscf_${case} PRIVATE test-drive::test-drive)
  set_target_properties(check_rys_fock_vs_pyscf_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_rys_fock_vs_pyscf_${case})
  # The build-side LMAX self-skip still prints "SKIP" and exits 0 at
  # TERCO_LMAX < 3 -- ctest calls that "Skipped", not "Passed". At
  # TERCO_LMAX>=3 a MISSING reference is a hard FAIL instead (see
  # ref_require in pyscf_ref_io.F90), never silently skipped.
  set_tests_properties(terco/check_rys_fock_vs_pyscf_${case}
    PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
endforeach()

#
# omega > 0 (erf(0.3*r12)/r12, wB97X-V's long-range exchange operator)
# against a committed pyscf range-separated J/K
# (test/pyscf_refs/erf_fock_*.ref, from mol.with_range_coulomb/scf.hf.get_jk
# -- see check_erf_fock_vs_pyscf.F90's own header for the J/K-isolation
# trick). water/6-31G* and water/cc-pVDZ exercise s/p only; formamide/cc-pVDZ
# puts d functions on every heavy atom. Each case runs three ways:
# eri%fock through HGP (TRC_RYS_CLASSES=none), eri%fock through Rys
# (TRC_RYS_CLASSES=all), and eri%fock_nosym (the enumerated/general path) --
# the same substitution has to be right in all three, and all three compare
# against the SAME reference file (the fixed density and pyscf's J/K do not
# depend on which terco kernel path produced the number under test).
#
foreach(case water_631gs water_ccpvdz formamide_ccpvdz)
  if(case STREQUAL "water_631gs")
    set(xyz water.xyz)
    set(json basis_sets/6-31gs.json)
  elseif(case STREQUAL "water_ccpvdz")
    set(xyz water.xyz)
    set(json basis_sets/cc-pvdz.json)
  else()
    set(xyz formamide.xyz)
    set(json basis_sets/cc-pvdz.json)
  endif()
  foreach(path hgp nosym)
    set(dump ${CMAKE_CURRENT_BINARY_DIR}/erf_fock_probe_${case}_${path}.bin)
    if(path STREQUAL "nosym")
      set(nosym_flag 1)
    else()
      set(nosym_flag 0)
    endif()
    terco_add_check(check_erf_fock_vs_pyscf_${case}_${path}
                    check_erf_fock_vs_pyscf.F90
                    NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${xyz} ${json} ${dump} ${nosym_flag} ${case})
    target_link_libraries(check_erf_fock_vs_pyscf_${case}_${path} PRIVATE test-drive::test-drive)
    set_target_properties(check_erf_fock_vs_pyscf_${case}_${path} PROPERTIES Fortran_MODULE_DIRECTORY
                          ${CMAKE_CURRENT_BINARY_DIR}/mod_check_erf_fock_vs_pyscf_${case}_${path})
  endforeach()
  # "hgp" is HGP for every class: the default sends some d classes to Rys.
  set_tests_properties(terco/check_erf_fock_vs_pyscf_${case}_hgp
    PROPERTIES ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_RYS_CLASSES=none")
  # Same as the "hgp" case above, but routed through the Rys kernels
  # instead of HGP's (TRC_RYS_CLASSES=all).
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/erf_fock_probe_${case}_rys.bin)
  terco_add_check(check_erf_fock_vs_pyscf_${case}_rys
                  check_erf_fock_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${xyz} ${json} ${dump} 0 ${case})
  target_link_libraries(check_erf_fock_vs_pyscf_${case}_rys PRIVATE test-drive::test-drive)
  set_target_properties(check_erf_fock_vs_pyscf_${case}_rys PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_erf_fock_vs_pyscf_${case}_rys)
  set_tests_properties(terco/check_erf_fock_vs_pyscf_${case}_rys
    PROPERTIES ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_RYS_CLASSES=all")
endforeach()

#
# The same omega = 0.3 J/K on water/cc-pVQZ, whose g shell on O sends the
# exchange classes above TERCO_RYS_G_LTOT to McMurchie-Davidson exchange
# (trc_mdg) and the lower g classes to Rys: the matrix-level check of the
# erf operator in both. eri%fock only (the enumerated path has no g), and
# TRC_MDG_CART=1: the basis is spherical, and MD's spherical path is only
# exact after the caller's fold, which this Cartesian comparison never
# applies (check_rsh_g_vs_pyscf runs the spherical path in a full SCF).
# Self-skips below TERCO_LMAX=4.
#
set(dump ${CMAKE_CURRENT_BINARY_DIR}/erf_fock_probe_water_ccpvqz_md.bin)
terco_add_check(check_erf_fock_vs_pyscf_water_ccpvqz_md check_erf_fock_vs_pyscf.F90
                NEEDS_BASIS NEEDS_PYSCF_REF
                ARGS water.xyz basis_sets/cc-pvqz-pyscf17.json ${dump} 0 water_ccpvqz)
target_link_libraries(check_erf_fock_vs_pyscf_water_ccpvqz_md PRIVATE test-drive::test-drive)
set_target_properties(check_erf_fock_vs_pyscf_water_ccpvqz_md PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_erf_fock_vs_pyscf_water_ccpvqz_md)
set_tests_properties(terco/check_erf_fock_vs_pyscf_water_ccpvqz_md PROPERTIES
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_MDG_CART=1"
  SKIP_REGULAR_EXPRESSION "SKIP")

# Range-separated hybrids (wB97X RKS and UKS, wB97X-V) on cc-pVQZ: full SCF
# energies against pyscf on terco's own grid (test/pyscf_refs/rsh_g_*.ref).
# One ctest entry per case. Self-skips below TERCO_LMAX=4.
add_executable(check_rsh_g_vs_pyscf check_rsh_g_vs_pyscf.F90)
target_compile_definitions(check_rsh_g_vs_pyscf PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_rsh_g_vs_pyscf PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io
                                                   test-drive::test-drive)
target_include_directories(check_rsh_g_vs_pyscf PRIVATE ${CMAKE_BINARY_DIR}/modules)
foreach(case water_wb97x nh2_wb97x water_wb97xv)
  add_test(NAME terco/check_rsh_g_vs_pyscf_${case} COMMAND check_rsh_g_vs_pyscf ${case})
  set_tests_properties(terco/check_rsh_g_vs_pyscf_${case} PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
    SKIP_REGULAR_EXPRESSION "SKIP")
endforeach()
# The same water energy with every bin split into chunks of at most 8 pairs
# (TRC_BIN_CAP), as check_binfock_split does up to d. A split bin's chunks sit
# past every original bin index, so a low-l chunk meets a g bin as the BRA,
# and only the class with (la, lb) >= (lc, ld) has a kernel above f: without
# the reordering in bins_plan_emit and trc_bin_tiles' put_seg this stops with
# "a class above d has no Rys kernel in this build". A real system gets there
# past 32768 pairs in a bin (353 atoms in cc-pVQZ).
add_test(NAME terco/check_rsh_g_vs_pyscf_water_wb97x_split COMMAND check_rsh_g_vs_pyscf water_wb97x)
set_tests_properties(terco/check_rsh_g_vs_pyscf_water_wb97x_split PROPERTIES
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_BIN_CAP=8"
  SKIP_REGULAR_EXPRESSION "SKIP")

#
# Shells of angular momentum h (l = 5) against pyscf: S, T, V, J and K of a
# fixed density as row sums, and RHF, UHF, GGA, meta-GGA and hybrid SCF
# energies, spherical and Cartesian, plus the real cc-pV5Z for water. One
# ctest entry per case (the case name is the argument), each self-skipping
# below TERCO_LMAX=5. The cc-pV5Z case is the long one.
#
add_executable(check_h_vs_pyscf check_h_vs_pyscf.F90)
target_compile_definitions(check_h_vs_pyscf PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_h_vs_pyscf PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io
                                               test-drive::test-drive)
target_include_directories(check_h_vs_pyscf PRIVATE ${CMAKE_BINARY_DIR}/modules)
foreach(case refusals ints_hco sph_overlap_hco rhf_water_min rhf_water_min_cart uhf_hco_min lda_water_min pbe_n2_min
             b3lyp_hco_min r2scan_water_min wb97x_water_min rhf_water_min_sym rhf_water_prims rhf_n2_prims pbe_water_prims rhf_water_cc5z)
  add_test(NAME terco/check_h_vs_pyscf_${case} COMMAND check_h_vs_pyscf ${case})
  set_tests_properties(terco/check_h_vs_pyscf_${case} PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
    SKIP_REGULAR_EXPRESSION "SKIP")
endforeach()
# The cases that take over a minute on the host (the Cartesian one, the
# open-shell ones, the multi-primitive RHF and the real cc-pV5Z one): nightly only.
foreach(case rhf_water_min_cart uhf_hco_min b3lyp_hco_min rhf_water_prims rhf_water_cc5z)
  set_tests_properties(terco/check_h_vs_pyscf_${case} PROPERTIES LABELS LONG)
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
set(dump ${CMAKE_CURRENT_BINARY_DIR}/df_vs_pyscf_probe.bin)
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
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/dfg_ints_${case}_probe.bin)
  terco_add_check(check_df_grad_ints_${case} check_df_grad_ints.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${_mol}.xyz ${_bas}
                  basis_sets/def2-universal-jkfit.json ${dump} ${case})
  target_link_libraries(check_df_grad_ints_${case} PRIVATE test-drive::test-drive)
  set_tests_properties(terco/check_df_grad_ints_${case}
    PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
  # Its own module directory: both cases compile the same source, whose
  # helper module would otherwise race into one shared directory.
  set_target_properties(check_df_grad_ints_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_df_grad_ints_${case})
endforeach()

# The --df analytic gradient (fitted J and K, trc_scf_grad_df.F90) against a
# Richardson central finite difference of terco's own reconverged --df energy
# -- RHF, RKS PBE, RKS B3LYP on water/6-31G* and, on water/cc-pVDZ, B3LYP over
# spherical orbitals and fitting set and over each mixed pair; see check_df_grad_fd.F90.
terco_add_check(check_df_grad_fd check_df_grad_fd.F90 NEEDS_BASIS)
target_link_libraries(check_df_grad_fd PRIVATE test-drive::test-drive)
# LONG: 277 s for the six cases on a loaded workstation (gfortran 15), the
# three cc-pVDZ ones most of it; the nightly run keeps it (see
# check_xc_grad_fd above), check_df_grad_fd_formamide runs on every PR.
set_tests_properties(terco/check_df_grad_fd PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP" LABELS LONG)
# The same, RHF on formamide/cc-pVDZ (cond(M) = 8.6e13), independent of
# pyscf: ~25 s on 4 CPU cores.
add_test(NAME terco/check_df_grad_fd_formamide COMMAND check_df_grad_fd formamide)
set_tests_properties(
  terco/check_df_grad_fd_formamide
  PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} SKIP_REGULAR_EXPRESSION "SKIP"
             ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")

# The full --df gradient against pyscf's own df.grad.rhf/rks at terco's
# converged orbitals (and grid), def2-universal-jkfit --
# test/pyscf_refs/dfg_<case>.ref, see check_df_grad_vs_pyscf.F90. Cases
# without a suffix are Cartesian; _sph is a spherical cc-pVDZ over the
# spherical auxiliary set. Mixed pairs are checked against finite differences
# (check_df_grad_fd), as pyscf's three-centre integrals take one cart flag.
foreach(case IN ITEMS water_hf_631gs formamide_hf_ccpvdz water_pbe_631gs water_b3lyp_631gs
                      formamide_b3lyp_ccpvdz water_r2scan_631gs water_tpssh_631gs
                      water_hf_ccpvdz_sph water_pbe_ccpvdz_sph water_b3lyp_ccpvdz_sph
                      formamide_hf_ccpvdz_sph formamide_pbe_ccpvdz_sph formamide_b3lyp_ccpvdz_sph)
  string(REGEX MATCH "^[a-z]+" _mol "${case}")
  string(REGEX MATCH "_(hf|pbe|b3lyp|r2scan|tpssh)_" _fn "${case}")
  string(REPLACE "_" "" _fn "${_fn}")
  if(case MATCHES "631gs$")
    set(_bas basis_sets/6-31gs.json)
  else()
    set(_bas basis_sets/cc-pvdz.json)
  endif()
  set(_space cart)
  if(case MATCHES "_sph$")
    set(_space sph)
  endif()
  # The formamide gate is the fit's conditioning floor (measured: the gap is
  # the (P|Q) values through cond(M) = 8.6e13), see the program's `tol`
  # comment; water's is the gradient's own.
  # The spherical auxiliary set is not that ill-conditioned: formamide agrees
  # to 2e-12 there (measured), so its gate is water's.
  if(_mol STREQUAL "formamide" AND NOT _space STREQUAL "sph")
    set(_tol 5e-9)
  else()
    set(_tol 1e-10)
  endif()
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/dfg_${case}_probe.bin)
  terco_add_check(check_df_grad_vs_pyscf_${case} check_df_grad_vs_pyscf.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS ${_mol}.xyz ${_bas}
                  basis_sets/def2-universal-jkfit.json ${_fn} 3 ${dump} ${case} ${_tol} ${_space})
  target_link_libraries(check_df_grad_vs_pyscf_${case} PRIVATE test-drive::test-drive)
  set_target_properties(check_df_grad_vs_pyscf_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_df_grad_vs_pyscf_${case})
  set_tests_properties(terco/check_df_grad_vs_pyscf_${case}
    PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
endforeach()
# The --grad --df refusals (UHF, range-separated, no fit) and the spherical control at the C
# API, by status and message, never the library's error stop -- see
# check_grad_df_refusals.F90.
terco_add_check(check_grad_df_refusals check_grad_df_refusals.F90 NEEDS_BASIS
                ARGS ${CMAKE_CURRENT_BINARY_DIR}/grad_df_refusals.scf)
target_link_libraries(check_grad_df_refusals PRIVATE test-drive::test-drive)

# The occupied-chunked path (trc_scf_grad_df.F90's MEMORY note), forced on
# with TERCO_DFG_OCC_CHUNK=5: formamide's 12 occupied orbitals in chunks of
# 5, 5 and 2, against the same reference.
add_test(NAME terco/check_df_grad_vs_pyscf_formamide_b3lyp_ccpvdz_chunked
         COMMAND check_df_grad_vs_pyscf_formamide_b3lyp_ccpvdz formamide.xyz basis_sets/cc-pvdz.json
                 basis_sets/def2-universal-jkfit.json b3lyp 3
                 ${CMAKE_CURRENT_BINARY_DIR}/dfg_chunked_probe.bin formamide_b3lyp_ccpvdz 5e-9)
set_tests_properties(
  terco/check_df_grad_vs_pyscf_formamide_b3lyp_ccpvdz_chunked
  PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} SKIP_REGULAR_EXPRESSION "SKIP"
             ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TERCO_DFG_OCC_CHUNK=5")
# The same chunking over a spherical orbital and auxiliary basis, where X is
# expanded onto the Cartesian auxiliary functions block by block per chunk.
add_test(NAME terco/check_df_grad_vs_pyscf_formamide_b3lyp_ccpvdz_sph_chunked
         COMMAND check_df_grad_vs_pyscf_formamide_b3lyp_ccpvdz_sph formamide.xyz basis_sets/cc-pvdz.json
                 basis_sets/def2-universal-jkfit.json b3lyp 3
                 ${CMAKE_CURRENT_BINARY_DIR}/dfg_chunked_sph_probe.bin formamide_b3lyp_ccpvdz_sph 1e-10 sph)
set_tests_properties(
  terco/check_df_grad_vs_pyscf_formamide_b3lyp_ccpvdz_sph_chunked
  PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} SKIP_REGULAR_EXPRESSION "SKIP"
             ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TERCO_DFG_OCC_CHUNK=5")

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
  set(dump ${CMAKE_CURRENT_BINARY_DIR}/pcm_ints_probe_${case}.bin)
  terco_add_check(check_pcm_ints_${case} check_pcm_ints.F90
                  NEEDS_BASIS NEEDS_PYSCF_REF ARGS water.xyz ${json} ${dump} ${case})
  target_link_libraries(check_pcm_ints_${case} PRIVATE test-drive::test-drive)
  set_target_properties(check_pcm_ints_${case} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_pcm_ints_${case})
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

#
# Programs that drive a complete RHF through the public API need LAPACK and
# terco does not -- the eigenproblem is the CALLER's half of the contract.
# terco's own contract is: given a density, return a Fock matrix; given a
# basis, return one-electron matrices. Everything above that, including the
# diagonalisation and DIIS, stays with whoever is driving.
#
find_package(LAPACK REQUIRED)

# The shipped Fortran interface to the C ABI (include/trc_c_interfaces.f90),
# driven by an RHF loop and every other entry point: a changed signature in
# trc_capi.F90 shows up as a wrong number here (link_gfortran.F90's header).
terco_add_check(link_gfortran link_gfortran.F90 NEEDS_BASIS ARGS water.xyz)
target_link_libraries(link_gfortran PRIVATE terco_c_interfaces LAPACK::LAPACK test-drive::test-drive)


#
# The library's own SCF driver, resident on the device: water RHF and four
# functionals restricted, the OH radical UHF and PBE unrestricted, in 6-31G
# uncontracted to primitives. Writes rks_probe.bin for the same-grid pyscf
# comparison registered above.
#
add_executable(scf_rks scf_rks.F90)
target_compile_definitions(scf_rks PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_rks PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io LAPACK::LAPACK test-drive::test-drive)
target_include_directories(scf_rks PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/scf_rks COMMAND scf_rks)
set_tests_properties(
  terco/scf_rks PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                           ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# The same harness for the meta-GGAs (tau): water r2SCAN, TPSS, M06-L, SCAN,
# TPSSh, r2SCAN0, M06, M06-2X restricted, OH r2SCAN, TPSS, M06-L, TPSSh
# unrestricted, against pyscf on terco's own grid (pyscf_refs/mgga.ref).
#
add_executable(scf_mgga scf_mgga.F90)
target_compile_definitions(scf_mgga PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_mgga PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io LAPACK::LAPACK test-drive::test-drive)
target_include_directories(scf_mgga PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/scf_mgga COMMAND scf_mgga)
set_tests_properties(
  terco/scf_mgga PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                            ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# Density-fitted RHF/RKS (trc_scf_df.F90, `--df`'s library entry): water and
# formamide, cc-pVDZ and 6-31G*, Hartree-Fock/PBE/B3LYP, against pyscf's own
# density_fit on the SAME auxiliary basis (def2-universal-jkfit), at rks.ref's
# closed-shell tolerance (test/pyscf_refs/scf_df.ref, generate.py's
# gen_scf_df). def2-universal-jkfit needs g auxiliary functions on O/C/N,
# within the shipped DF_LMAX_AUX=4 ceiling since that became the default
# (see the top-level CMakeLists.txt's TERCO_DF_LMAX_AUX), so this runs for
# real in a plain build; scf_df.F90 still self-skips (every case a
# test-drive skip_test, whose "SKIP" output SKIP_REGULAR_EXPRESSION below
# matches), for anyone who lowers TERCO_DF_LMAX_AUX back down.
#
add_executable(scf_df scf_df.F90)
target_compile_definitions(scf_df PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_df PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io LAPACK::LAPACK test-drive::test-drive)
target_include_directories(scf_df PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/scf_df COMMAND scf_df)
set_tests_properties(
  terco/scf_df PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                          ENVIRONMENT "CUDA_VISIBLE_DEVICES=0"
                          SKIP_REGULAR_EXPRESSION "SKIP")

#
# The SCF with a polarisable continuum against pyscf's .PCM(): converged
# energies and E_diel, and both again at pyscf's own converged density
# (test/pyscf_refs/pcm_scf_main.ref, pcm_scf_f.ref). `main` is water and
# formamide (HF, B3LYP, wB97X-V; C-PCM and IEF-PCM), the OH radical
# unrestricted, and one spherical case; `f` is water/cc-pVTZ, run for real at
# TERCO_LMAX=3 and skipped below it.
#
add_executable(scf_pcm scf_pcm.F90)
target_compile_definitions(scf_pcm PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_pcm PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io test-drive::test-drive)
target_include_directories(scf_pcm PRIVATE ${CMAKE_BINARY_DIR}/modules)
foreach(set main f)
  add_test(NAME terco/scf_pcm_${set} COMMAND scf_pcm ${set})
  set_tests_properties(
    terco/scf_pcm_${set} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                    ENVIRONMENT "CUDA_VISIBLE_DEVICES=0"
                                    SKIP_REGULAR_EXPRESSION "SKIP")
endforeach()

#
# The hard-case set for SCF robustness (M2, Part B): A/EDIIS ahead of CDIIS
# and canonical orthogonalisation at their measured defaults, on four small
# systems chosen because plain damped DIIS is weak on each for a different
# reason -- see scf_robust.F90's header. Compares against pyscf's own
# converged energy, committed in test/pyscf_refs/scf_robust.ref.
#
add_executable(scf_robust scf_robust.F90)
target_compile_definitions(scf_robust PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_robust PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io LAPACK::LAPACK test-drive::test-drive)
target_include_directories(scf_robust PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/scf_robust COMMAND scf_robust)
set_tests_properties(
  terco/scf_robust PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                              ENVIRONMENT "CUDA_VISIBLE_DEVICES=0"
                              LABELS LONG)   # ~210 s on a gcc-15 CI runner; nightly only

# The SAD guess read from mqc's JSON blocks, against terco's own start.
add_executable(scf_sad scf_sad.F90)
target_compile_definitions(scf_sad PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_sad PRIVATE ${main_lib} terco_test_basis LAPACK::LAPACK test-drive::test-drive)
target_include_directories(scf_sad PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/scf_sad COMMAND scf_sad)
set_tests_properties(
  terco/scf_sad PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                           ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# RI-MP2 on the RHF reference, against pyscf's DF-MP2 on the same sets.
# The shipped C-interface declarations, compiled once: two targets compiling
# the same source both write trc_c_interfaces.mod, and Ninja refuses that.
add_library(terco_c_interfaces STATIC ${PROJECT_SOURCE_DIR}/include/trc_c_interfaces.f90)
set_target_properties(terco_c_interfaces PROPERTIES Fortran_MODULE_DIRECTORY
                                                    ${CMAKE_CURRENT_BINARY_DIR}/c_interfaces)
target_include_directories(terco_c_interfaces INTERFACE ${CMAKE_CURRENT_BINARY_DIR}/c_interfaces)

# libterco_opt's own shipped C-interface declarations (include/
# trc_opt_c_interfaces.f90), same reason as terco_c_interfaces above --
# check_capi_opt.F90's only consumer. TERCO_ENABLE_DLFIND only: the file
# still exists either way (tools/gen_capi_headers.py has no reason to
# skip it), but nothing needs it compiled when the library it declares is
# not built.
if(TERCO_ENABLE_DLFIND)
  add_library(terco_opt_c_interfaces STATIC ${PROJECT_SOURCE_DIR}/include/trc_opt_c_interfaces.f90)
  set_target_properties(terco_opt_c_interfaces PROPERTIES Fortran_MODULE_DIRECTORY
                                                          ${CMAKE_CURRENT_BINARY_DIR}/opt_c_interfaces)
  target_include_directories(terco_opt_c_interfaces INTERFACE ${CMAKE_CURRENT_BINARY_DIR}/opt_c_interfaces)
endif()

add_executable(scf_rimp2 scf_rimp2.F90)
target_compile_definitions(scf_rimp2 PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_rimp2 PRIVATE ${main_lib} terco_test_basis terco_c_interfaces terco_pyscf_ref_io LAPACK::LAPACK test-drive::test-drive)

# The context surface against the Fortran drivers, through the compiled
# interface declarations like scf_rimp2.
add_executable(context_scf context_scf.F90)
target_compile_definitions(context_scf PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(context_scf PRIVATE ${main_lib} terco_test_basis terco_c_interfaces LAPACK::LAPACK test-drive::test-drive)
add_test(NAME terco/context_scf COMMAND context_scf)
set_tests_properties(terco/context_scf PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# trc_set_basis_libcint/trc_set_aux_libcint/trc_set_jkfit_libcint with
# cartesian = 0 (spherical), against the equivalent trc_set_*_json path.
add_executable(check_capi_libcint_sph check_capi_libcint_sph.F90)
target_compile_definitions(check_capi_libcint_sph PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_libcint_sph PRIVATE ${main_lib} terco_test_basis terco_c_interfaces LAPACK::LAPACK
                                                       test-drive::test-drive)
add_test(NAME terco/check_capi_libcint_sph COMMAND check_capi_libcint_sph)
set_tests_properties(terco/check_capi_libcint_sph PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# trc_basis_shell_count/trc_basis_shell_max_primitives/trc_basis_shell_info/
# trc_basis_shell_primitives/trc_basis_is_spherical and
# trc_physical_constant: cyclone's own two gaps (reading a context's basis
# shells back, and terco's own CODATA 2018 instead of a second copy).
add_executable(check_capi_shells check_capi_shells.F90)
target_compile_definitions(check_capi_shells PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_shells PRIVATE ${main_lib} terco_test_basis terco_c_interfaces
                                                 test-drive::test-drive)
add_test(NAME terco/check_capi_shells COMMAND check_capi_shells)
set_tests_properties(terco/check_capi_shells PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# trc_run_polarizability/trc_polarizability (CPHF/CPKS) and trc_nmo/
# trc_mo_occupations, through the context API, against the SAME pyscf
# references test/scf_cphf.F90 and test/scf_cpks.F90 check their own
# Fortran drivers with.
add_executable(check_capi_polarizability check_capi_polarizability.F90)
target_compile_definitions(check_capi_polarizability PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_polarizability PRIVATE ${main_lib} terco_test_basis terco_c_interfaces
                                                        terco_pyscf_ref_io test-drive::test-drive)
add_test(NAME terco/check_capi_polarizability COMMAND check_capi_polarizability)
set_tests_properties(terco/check_capi_polarizability PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# trc_set_unrestricted, trc_set_level_shift and trc_set_charge, through
# the context API: forced UHF on a closed shell matches RHF, a level
# shift only changes the path (not the converged energy), and an
# ionisation series on one --df handle matches fresh handles while
# reusing the fit.
add_executable(check_capi_charge_unrestricted check_capi_charge_unrestricted.F90)
target_compile_definitions(check_capi_charge_unrestricted PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_charge_unrestricted PRIVATE ${main_lib} terco_test_basis terco_c_interfaces
                                                               test-drive::test-drive)
add_test(NAME terco/check_capi_charge_unrestricted COMMAND check_capi_charge_unrestricted)
set_tests_properties(terco/check_capi_charge_unrestricted PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# trc_set_pcm_radii, through the context API: an override equal to
# terco's own table is bit-identical to the table path; an override at
# mqc's own radii convention (plain Bondi x 1.2) matches an independent
# pyscf reference built with the same convention.
add_executable(check_capi_pcm_radii check_capi_pcm_radii.F90)
target_compile_definitions(check_capi_pcm_radii PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_pcm_radii PRIVATE ${main_lib} terco_test_basis terco_c_interfaces
                                                    terco_pyscf_ref_io test-drive::test-drive)
add_test(NAME terco/check_capi_pcm_radii COMMAND check_capi_pcm_radii)
set_tests_properties(terco/check_capi_pcm_radii PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# Ghost atoms (trc_set_elements, ABI 1.7) through the C ABI: the
# refusals (element 0, all-ghost, trc_set_elements after a JSON basis,
# natm mismatch) and a water dimer (monomer A real, monomer B ghost)
# RHF energy/gradient and B3LYP energy against pyscf. See
# check_capi_ghost.F90's own header.
add_executable(check_capi_ghost check_capi_ghost.F90)
target_compile_definitions(check_capi_ghost PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_ghost PRIVATE ${main_lib} terco_test_basis terco_c_interfaces terco_pyscf_ref_io
                                                test-drive::test-drive)
add_test(NAME terco/check_capi_ghost COMMAND check_capi_ghost)
set_tests_properties(terco/check_capi_ghost PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# The symmetry entries of the C ABI (trc_set_symmetry, trc_set_irrep_nelec and
# the getters, ABI 1.23), through include/trc_c_interfaces.f90: the round trip
# against a C1 run on the reported geometry, the frame, labels, fixed irrep
# occupations and every refusal. The C side is link_c.c. See
# check_capi_sym.F90's own header.
terco_add_check(check_capi_sym check_capi_sym.F90 NEEDS_BASIS)
target_link_libraries(check_capi_sym PRIVATE terco_c_interfaces test-drive::test-drive)

#
# trc_run_rimp2 then trc_run_gradient: no separate RI-MP2 energy step, and
# the energy trc_rimp2_energy/trc_energy report after the gradient equals an
# energy-only handle's to 1e-12 (exact, --df and --df chained references).
# See check_capi_rimp2_grad.F90's own header.
add_executable(check_capi_rimp2_grad check_capi_rimp2_grad.F90)
target_compile_definitions(check_capi_rimp2_grad PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_rimp2_grad PRIVATE ${main_lib} terco_test_basis terco_c_interfaces
                                                     test-drive::test-drive)
add_test(NAME terco/check_capi_rimp2_grad COMMAND check_capi_rimp2_grad ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(terco/check_capi_rimp2_grad PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                       ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# The C ABI's TDDFT entry points through the generated interface module: the
# gradient of a chosen root (Hartree-Fock TDA and RPA, PBE with and without
# the grid response) against pyscf, the state they keep, and the refusals. See
# check_capi_tddft.F90's own header.
add_executable(check_capi_tddft check_capi_tddft.F90)
target_compile_definitions(check_capi_tddft PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_tddft PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io terco_c_interfaces
                                                test-drive::test-drive)
add_test(NAME terco/check_capi_tddft COMMAND check_capi_tddft)
add_test(NAME terco/check_capi_tddft_pbe COMMAND check_capi_tddft pbe)
set_tests_properties(terco/check_capi_tddft terco/check_capi_tddft_pbe
                     PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# trc_timing / trc_timing_count through the C ABI: the status before any SCF,
# an enumeration that ends by its count, a short name buffer refused rather
# than cut, and the RI-MP2 timings not outliving their run. See
# check_capi_timing.F90's own header.
add_executable(check_capi_timing check_capi_timing.F90)
target_compile_definitions(check_capi_timing PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_timing PRIVATE ${main_lib} terco_test_basis terco_c_interfaces
                                                test-drive::test-drive)
add_test(NAME terco/check_capi_timing COMMAND check_capi_timing)
set_tests_properties(terco/check_capi_timing PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# The SCF record of the C ABI after a run and then a load on one handle: the loaded result has an empty table, no
# events and no counters. See check_capi_scf_record.F90's own header.
add_executable(check_capi_scf_record check_capi_scf_record.F90)
target_compile_definitions(check_capi_scf_record PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_capi_scf_record PRIVATE ${main_lib} terco_test_basis terco_c_interfaces
                                                    test-drive::test-drive)
add_test(NAME terco/check_capi_scf_record COMMAND check_capi_scf_record
         ${CMAKE_CURRENT_BINARY_DIR}/check_capi_scf_record_scf.tmp)
set_tests_properties(terco/check_capi_scf_record PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# trc_run_hessian/trc_hessian (the finite-difference Cartesian Hessian),
# through the context API, against pyscf's own ANALYTIC RHF/STO-3G
# Hessian already in test/pyscf_refs/vib_thermo_{water,hcn,
# nh3_planar}.ref (check_vib_thermo_vs_pyscf.F90's own references); plus
# trc_run_hessian's up-front refusal of a meta-GGA, before any
# displacement runs.
add_executable(check_fd_hessian_vs_pyscf check_fd_hessian_vs_pyscf.F90)
target_compile_definitions(check_fd_hessian_vs_pyscf PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_fd_hessian_vs_pyscf PRIVATE ${main_lib} terco_c_interfaces terco_pyscf_ref_io
                      test-drive::test-drive)
add_test(NAME terco/check_fd_hessian_vs_pyscf COMMAND check_fd_hessian_vs_pyscf)
set_tests_properties(terco/check_fd_hessian_vs_pyscf PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                  ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# terco driven from C, through include/terco.h only -- the C-side proof
# trc_c_interfaces.f90 is for a Fortran caller (test/link_gfortran.F90,
# which compiles it with the project compiler).
# Needs the C compiler, which nothing else in this build does; enabled
# here, scoped to this one target, rather than at the top level.
#
enable_language(C)
add_executable(link_c link_c.c)
# Linked against libterco's own FILE, not the CMake target name: going
# through the target name pulls in terco's PUBLIC usage requirements,
# including -cudalib=cublas,cusolver under TERCO_ENABLE_GPU (top-level
# CMakeLists.txt) -- an nvfortran flag the C compiler linking this
# executable does not understand. Linking nvfortran itself as the
# driver instead does understand that flag, but then supplies its OWN
# `main` (expecting a Fortran program's `MAIN_` entry), which collides
# with link_c.c's own `main` -- worse, not better. The file path sidesteps
# both: the shared library already carries cuBLAS/cuSOLVER as its own
# linked dependencies, so nothing here needs to ask for them again.
#
# A STATIC libterco.a carries none of its dependencies (pic, json-fortran,
# BLAS, the Fortran runtime), so the file alone cannot link. There it goes
# through the target, with the Fortran compiler as the link driver (which
# also understands -cudalib), told not to add its own `main`.
if(TERCO_BUILD_SHARED)
  add_dependencies(link_c ${main_lib})
  target_link_libraries(link_c PRIVATE $<TARGET_FILE:${main_lib}>)
else()
  target_link_libraries(link_c PRIVATE ${main_lib})
  set_target_properties(link_c PROPERTIES LINKER_LANGUAGE Fortran)
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    target_link_options(link_c PRIVATE -Mnomain)
  elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM" OR CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
    target_link_options(link_c PRIVATE -nofor-main)
  endif()
endif()
target_include_directories(link_c PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../include)
# link_c.c calls sqrt/fabs directly, so it needs libm on its own command line.
# Linking libterco by FILE (above) does not propagate the library's own NEEDED
# entries as link inputs, and a linker defaulting to --no-copy-dt-needed-entries
# then fails with "DSO missing from command line".
target_link_libraries(link_c PRIVATE m)
# With nvc as the C compiler, a C main has to be linked with the OpenACC
# multicore runtime itself: without -acc=multicore the energy comes back as
# the nuclear repulsion alone (9.19 for water). Any other C compiler gets the
# runtime through libterco.so's own NEEDED entries (libacchost, libnvomp, ...)
# and would reject the flag; gcc 13 links and passes without it.
if(TERCO_ENABLE_MULTICORE AND CMAKE_C_COMPILER_ID STREQUAL "NVHPC")
  target_link_options(link_c PRIVATE -acc=multicore)
endif()
# The same holds for the GPU, and matters more: a C main linked without -acc=gpu
# gets libacchost (the HOST OpenACC runtime), so acc_get_num_devices() answers 0,
# trc_bind_device leaves the device -1, and trc_select_device reports -1 on a
# machine that has GPUs -- against its own documented contract -- after which the
# first cuSOLVER call fails. -gpu must carry the options the library was built
# with (TERCO_GPU_OPTS, exported by cmake/CMakeLists.txt), not just the arch.
if(TERCO_ENABLE_GPU AND CMAKE_C_COMPILER_ID STREQUAL "NVHPC")
  target_link_options(link_c PRIVATE -acc=gpu -gpu=${TERCO_GPU_OPTS})
endif()
set_target_properties(link_c PROPERTIES BUILD_RPATH "$<TARGET_FILE_DIR:${main_lib}>")
add_test(NAME terco/link_c COMMAND link_c)
set_tests_properties(terco/link_c PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                             ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# GAMESS's per-component AO normalisation (trc_set_ao_norm): the factor
# itself against scripts/cartorder.py's recorded reference, l = 0..4, then
# the overlap diagonal, the SCF energy, Tr(D S) and a guess round trip, all
# in both TRC_AO_NORM_SHELL and TRC_AO_NORM_UNIT, on water/cc-pVDZ (real d
# functions). See check_ao_norm.F90's own header for why each check is
# there and reference_ao_norm.dat's header for how it was generated.
add_executable(check_ao_norm check_ao_norm.F90)
target_compile_definitions(check_ao_norm PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_ao_norm PRIVATE ${main_lib} terco_test_basis terco_c_interfaces test-drive::test-drive)
target_include_directories(check_ao_norm PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/check_ao_norm COMMAND check_ao_norm)
set_tests_properties(terco/check_ao_norm PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                                    ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

target_include_directories(scf_rimp2 PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/scf_rimp2 COMMAND scf_rimp2)
set_tests_properties(
  terco/scf_rimp2 PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                             ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# The same with both sets from MolSSI BSE JSON, the files mqc ships: cc-pVDZ
# in its Cartesian form with cc-pVDZ-RI, general contractions split per
# column as the mqc bridge splits them.
add_test(NAME terco/scf_rimp2_ccpvdz
         COMMAND scf_rimp2 water.xyz basis_sets/cc-pvdz.json basis_sets/cc-pvdz-rifit.json
                 rimp2_ccpvdz_probe.bin)
set_tests_properties(
  terco/scf_rimp2_ccpvdz PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                    ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# UNRESTRICTED RI-MP2 (trc_urimp2_run): OH, triplet O2, NH2 in 6-31G* and
# cc-pVDZ with cc-pVDZ-RIFIT against pyscf's own UHF + DF-UMP2, plus a
# closed-shell-as-UHF self-check against the restricted path.
add_executable(scf_rimp2_uhf scf_rimp2_uhf.F90)
target_compile_definitions(scf_rimp2_uhf PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_rimp2_uhf PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io LAPACK::LAPACK test-drive::test-drive)
target_include_directories(scf_rimp2_uhf PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/scf_rimp2_uhf COMMAND scf_rimp2_uhf)
set_tests_properties(
  terco/scf_rimp2_uhf PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                 ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

# The analytic RI-MP2 gradient (src/post_hf/rimp2/trc_rimp2_grad.F90) against
# metalquicha's pyscf-validated references (water cc-pVDZ, water 6-31G with
# a frozen core, NH3 def2-SVP) and against finite differences of terco's own
# RHF + RI-MP2 energy (formamide and water, Cartesian and spherical, frozen
# core on and off). See the file's own header for the provenance.
terco_add_check(check_rimp2_grad check_rimp2_grad.F90 NEEDS_BASIS)
target_link_libraries(check_rimp2_grad PRIVATE test-drive::test-drive)

# The analytic double-hybrid gradient (trc_rimp2_grad.F90 over a Kohn-Sham
# reference: b2plyp, b2gp-plyp, mpw2plyp) against Richardson finite
# differences of terco's own DH energy (--df Cartesian and spherical, and the
# exact reference) and of pyscf's, plus the identity that defines the new
# d/dR Tr(P V_xc[D]) term (trc_xc_grad_potential.F90). See its header.
terco_add_check(check_dh_grad check_dh_grad.F90 NEEDS_BASIS)
target_link_libraries(check_dh_grad PRIVATE terco_c_interfaces test-drive::test-drive)
# trc_run_hessian over a double-hybrid reference (RI-MP2 rerun at every
# displacement): the Hessian against second differences of the DH energy,
# the energy/gradient pairing --opt relies on, and the refusals it keeps.
terco_add_check(check_hessian_dh check_hessian_dh.F90 NEEDS_BASIS)
target_link_libraries(check_hessian_dh PRIVATE terco_c_interfaces test-drive::test-drive)
# Formamide (no symmetry, spherical) against pyscf and finite differences, and
# the exact reference: ~3 min on four host cores, so nightly only.
add_test(NAME terco/check_dh_grad_long COMMAND check_dh_grad long)
set_tests_properties(
  terco/check_dh_grad_long PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
                                      LABELS LONG)

# Double hybrids (b2plyp, b2gp-plyp -- trc_xc_functional.F90): the SCF
# (four-centre AND --df, cc-pVDZ-RIFIT doing double duty as --df's jkfit
# too) then RI-MP2 (plain and chained off --df's fit) on water and
# formamide, cc-pVDZ and 6-31G*, plus OH/b2plyp UKS from a fixed density,
# against pyscf's own custom-hybrid KS ('0.53*HF + 0.47*B88, 0.73*LYP')
# plus DF-MP2/DF-UMP2 (test/pyscf_refs/dh.ref, generate.py's gen_dh).
add_executable(scf_dh scf_dh.F90)
target_compile_definitions(scf_dh PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_dh PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io LAPACK::LAPACK test-drive::test-drive)
target_include_directories(scf_dh PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/scf_dh COMMAND scf_dh)
set_tests_properties(
  terco/scf_dh PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                          ENVIRONMENT "CUDA_VISIBLE_DEVICES=0"
                          LABELS LONG)   # ~130-150 s on a gcc-15 CI runner; nightly only

# SPHERICAL-basis RI-MP2 and `--df`: restricted RI-MP2 (water, formamide,
# cc-pVDZ + cc-pVDZ-RIFIT), unrestricted RI-MP2 (OH, from a fixed initial
# density), `--df` HF/B3LYP (water, formamide, def2-universal-jkfit) and
# B2PLYP (water, four-centre AND --df, chained) -- all spherical, against
# pyscf's own `cart=False` on the identical sets (test/pyscf_refs/
# sph_corr.ref, generate.py's gen_sph_corr). The Cartesian counterpart of
# each of these is scf_rimp2(_uhf)/scf_df/scf_dh, unchanged by this file.
add_executable(scf_sph_corr scf_sph_corr.F90)
target_compile_definitions(scf_sph_corr PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(scf_sph_corr PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io LAPACK::LAPACK test-drive::test-drive)
target_include_directories(scf_sph_corr PRIVATE ${CMAKE_BINARY_DIR}/modules)
add_test(NAME terco/scf_sph_corr COMMAND scf_sph_corr)
set_tests_properties(
  terco/scf_sph_corr PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                                ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")

#
# Coupled-perturbed HF (src/scf/response/trc_cphf.F90): the static dipole
# polarizability, RHF on water/formamide and UHF on the OH radical, each
# against test/pyscf_refs/generate.py's gen_cphf/gen_cphf_uhf
# (pyscf.prop.polarizability). Four RHF cases share scf_cphf.F90, one
# executable per (molecule, basis) pair -- a different name/ARGS per
# terco_add_check call, same source -- and the UHF case is its own
# program (trc_cphf_solve_uhf's coupled spin channels).
#
terco_add_check(scf_cphf scf_cphf.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
terco_add_check(scf_cphf_ccpvdz scf_cphf.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                 ARGS water.xyz basis_sets/cc-pvdz.json water cc-pvdz cphf_ccpvdz_probe.bin)
terco_add_check(scf_cphf_formamide scf_cphf.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                 ARGS formamide.xyz basis_sets/6-31gs.json formamide 6-31gs cphf_formamide_probe.bin)
terco_add_check(scf_cphf_formamide_ccpvdz scf_cphf.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                 ARGS formamide.xyz basis_sets/cc-pvdz.json formamide cc-pvdz cphf_formamide_ccpvdz_probe.bin)
foreach(_t scf_cphf scf_cphf_ccpvdz scf_cphf_formamide scf_cphf_formamide_ccpvdz)
  target_link_libraries(${_t} PRIVATE test-drive::test-drive)
  # All four targets compile the SAME source, which now defines a module --
  # each needs its own Fortran_MODULE_DIRECTORY or the .mod writes race
  # (same fix as check_df_grad_ints_${case}'s own comment below).
  set_target_properties(${_t} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_${_t})
endforeach()
terco_add_check(scf_cphf_uhf scf_cphf_uhf.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(scf_cphf_uhf PRIVATE test-drive::test-drive)

#
# Coupled-perturbed KS (src/scf/response/trc_cpks.F90): the static dipole
# polarizability, RKS on water and formamide for SVWN (LDA), PBE and
# B3LYP (GGA/hybrid-GGA), 6-31G*, against test/pyscf_refs/generate.py's
# gen_cpks (pyscf.prop.polarizability.rks, grid matched to terco's own --
# see scf_cpks.F90's own header). One executable, one ARGS set per case.
#
terco_add_check(scf_cpks scf_cpks.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                 ARGS water.xyz basis_sets/6-31gs.json water 6-31gs svwn cpks_svwn_probe.bin)
terco_add_check(scf_cpks_pbe scf_cpks.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                 ARGS water.xyz basis_sets/6-31gs.json water 6-31gs pbe cpks_pbe_probe.bin)
terco_add_check(scf_cpks_b3lyp scf_cpks.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                 ARGS water.xyz basis_sets/6-31gs.json water 6-31gs b3lyp cpks_b3lyp_probe.bin)
terco_add_check(scf_cpks_formamide_pbe scf_cpks.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                 ARGS formamide.xyz basis_sets/6-31gs.json formamide 6-31gs pbe cpks_formamide_pbe_probe.bin)
foreach(_t scf_cpks scf_cpks_pbe scf_cpks_b3lyp scf_cpks_formamide_pbe)
  target_link_libraries(${_t} PRIVATE test-drive::test-drive)
  # All four targets compile the SAME source, which now defines a module --
  # each needs its own Fortran_MODULE_DIRECTORY or the .mod writes race
  # (same fix as check_df_grad_ints_${case}'s own comment below).
  set_target_properties(${_t} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_${_t})
endforeach()

#
# Batched coupled-perturbed solves (trc_cphf_cg_t, opts%max_batch): every
# right-hand side of a group iterates its own CG, the matvecs share one Fock
# (and f_xc) pass. Against an independent textbook CG on its own matvec (built
# from fock_resident and trc_xc_fxc_rks), with a recomputed residual per column;
# check_fock_many_screen tests the density_screen=.false. Fock pass alone.
#
terco_add_check(check_cpks_batched check_cpks_batched.F90 NEEDS_BASIS)
target_link_libraries(check_cpks_batched PRIVATE test-drive::test-drive)
# The eri-level half: fock_resident_many_lent with the density screen off
# against fock_resident per density, at a threshold loose enough that the
# screen shows (check_fock_many_screen.F90's own header).
terco_add_check(check_fock_many_screen check_fock_many_screen.F90 NEEDS_BASIS)
target_link_libraries(check_fock_many_screen PRIVATE test-drive::test-drive)

#
# TDA/CIS singlet excitation energies and oscillator strengths
# (src/scf/response/trc_tddft.F90) against pyscf's tdscf TDA (generate.py's
# gen_tddft): water (4 roots) and formamide (6 roots), 6-31G*, HF, SVWN, PBE
# and B3LYP, and methane (Td, 5 roots: the cut falls inside degenerate triplets).
# One executable, one ARGS set per case.
#
foreach(_m water:4 formamide:6 ch4:5)
  string(REPLACE ":" ";" _ml ${_m})
  list(GET _ml 0 _mol)
  list(GET _ml 1 _nr)
  foreach(_f hf svwn pbe b3lyp)
    set(_xyz ${_mol}.xyz)
    if(_mol STREQUAL "ch4")
      set(_xyz tops_ch4.xyz)
    endif()
    terco_add_check(check_tddft_${_mol}_${_f} check_tddft.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                    ARGS ${_xyz} basis_sets/6-31gs.json ${_mol} 6-31gs ${_f} ${_nr}
                         ${CMAKE_CURRENT_BINARY_DIR}/tddft_${_mol}_${_f}_probe.bin)
    target_link_libraries(check_tddft_${_mol}_${_f} PRIVATE test-drive::test-drive)
    set_target_properties(check_tddft_${_mol}_${_f} PROPERTIES Fortran_MODULE_DIRECTORY
                          ${CMAKE_CURRENT_BINARY_DIR}/mod_check_tddft_${_mol}_${_f})
  endforeach()
endforeach()

#
# TDA/CIS excited-state nuclear gradients (src/scf/response/trc_tddft_grad.F90)
# against pyscf's grad.tdrks/tdrhf (generate.py's gen_tddft_grad): water and
# formamide (6-31G, 3 roots; HF, SVWN, PBE and B3LYP) and non-planar H2O2
# (HF and PBE); each case also checks roots-per-sweep chunking (default 2), a
# root alone against the batch and the refusals. The _fd cases difference
# E_SCF + omega on non-planar H2O2: Hartree-Fock, and PBE with the grid
# response (the grid rebuilt at every displacement).
#
foreach(_mol water formamide h2o2)
  foreach(_f hf svwn pbe b3lyp)
    if(_mol STREQUAL "h2o2" AND NOT (_f STREQUAL "hf" OR _f STREQUAL "pbe"))
      continue()
    endif()
    terco_add_check(check_tddft_grad_${_mol}_${_f} check_tddft_grad.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                    ARGS ${_mol}.xyz basis_sets/6-31g.json ${_mol} 6-31g ${_f} 3
                         ${CMAKE_CURRENT_BINARY_DIR}/tddft_grad_${_mol}_${_f}_probe.bin)
    target_link_libraries(check_tddft_grad_${_mol}_${_f} PRIVATE test-drive::test-drive)
    set_target_properties(check_tddft_grad_${_mol}_${_f} PROPERTIES Fortran_MODULE_DIRECTORY
                          ${CMAKE_CURRENT_BINARY_DIR}/mod_check_tddft_grad_${_mol}_${_f})
  endforeach()
endforeach()
foreach(_f hf:3 pbe:2)
  string(REPLACE ":" ";" _fl ${_f})
  list(GET _fl 0 _func)
  list(GET _fl 1 _nr)
  terco_add_check(check_tddft_grad_fd_${_func} check_tddft_grad.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                  ARGS h2o2.xyz basis_sets/6-31g.json h2o2 6-31g ${_func} ${_nr}
                       ${CMAKE_CURRENT_BINARY_DIR}/tddft_grad_fd_${_func}_probe.bin fd)
  target_link_libraries(check_tddft_grad_fd_${_func} PRIVATE test-drive::test-drive)
  set_target_properties(check_tddft_grad_fd_${_func} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_tddft_grad_fd_${_func})
endforeach()
# LONG: formamide SVWN/PBE/B3LYP (180-270 s each on a loaded host) and the
# PBE finite difference (about 210 s) are most of these checks' time. Pull
# requests still run water with all four functionals, formamide HF, both
# H2O2 cases and the Hartree-Fock finite difference; the nightly scheduled
# run on main (TERCO_LONG_TESTS=ON) runs the rest.
set_tests_properties(terco/check_tddft_grad_formamide_svwn terco/check_tddft_grad_formamide_pbe
                     terco/check_tddft_grad_formamide_b3lyp terco/check_tddft_grad_fd_pbe
                     PROPERTIES LABELS LONG)

#
# Full-RPA (TDHF / Casida TDDFT) excited-state nuclear gradients
# (src/scf/response/trc_tddft_rpa_grad.F90) against pyscf's grad.tdrhf/tdrks with
# Y /= 0 (generate.py's gen_tddft_rpa_grad; exact dense amplitudes and Z-vector):
# water and formamide, 6-31G, 3 roots, HF, SVWN, PBE and B3LYP, and the non-planar
# gauche hydrogen peroxide, HF and B3LYP. The invariants that hold for any molecule
# (roots-per-sweep chunking, a root alone against the batch, the TDA limit, the
# refusals, the degeneracy warning) run once, in the water Hartree-Fock case, which
# takes no mode argument; every other case passes `pyscf` and runs the comparison with
# pyscf only. The last two are the finite-difference checks of E_SCF + omega on h2o2 (HF,
# and B3LYP with the grid response).
#
set(_rpa_grad_cases water:hf water:svwn water:pbe water:b3lyp formamide:hf formamide:svwn formamide:pbe
                    formamide:b3lyp h2o2:hf h2o2:b3lyp)
foreach(_case ${_rpa_grad_cases})
  string(REPLACE ":" ";" _parts ${_case})
  list(GET _parts 0 _mol)
  list(GET _parts 1 _f)
  if(_case STREQUAL "water:hf")
    set(_mode "")
  else()
    set(_mode pyscf)
  endif()
  terco_add_check(check_tddft_rpa_grad_${_mol}_${_f} check_tddft_rpa_grad.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                  ARGS ${_mol}.xyz basis_sets/6-31g.json ${_mol} 6-31g ${_f} 3
                       ${CMAKE_CURRENT_BINARY_DIR}/tddft_rpa_grad_${_mol}_${_f}_probe.bin ${_mode})
  target_link_libraries(check_tddft_rpa_grad_${_mol}_${_f} PRIVATE test-drive::test-drive)
  set_target_properties(check_tddft_rpa_grad_${_mol}_${_f} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_tddft_rpa_grad_${_mol}_${_f})
endforeach()
foreach(_f hf:3 b3lyp:2)
  string(REPLACE ":" ";" _fl ${_f})
  list(GET _fl 0 _func)
  list(GET _fl 1 _nr)
  terco_add_check(check_tddft_rpa_grad_fd_${_func} check_tddft_rpa_grad.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                  ARGS h2o2.xyz basis_sets/6-31g.json h2o2 6-31g ${_func} ${_nr}
                       ${CMAKE_CURRENT_BINARY_DIR}/tddft_rpa_grad_fd_${_func}_probe.bin fd)
  target_link_libraries(check_tddft_rpa_grad_fd_${_func} PRIVATE test-drive::test-drive)
  set_target_properties(check_tddft_rpa_grad_fd_${_func} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_tddft_rpa_grad_fd_${_func})
endforeach()
# LONG: the Kohn-Sham cases on formamide and H2O2 and the B3LYP finite
# difference are minutes each on a loaded host (see the PR body for the
# measurements). Pull requests still run the water Hartree-Fock case with
# every invariant, one pyscf comparison per functional class (HF on formamide
# and water, LDA, GGA and hybrid on water) and the Hartree-Fock finite
# difference; the nightly scheduled run on main (TERCO_LONG_TESTS=ON) runs the rest.
set_tests_properties(terco/check_tddft_rpa_grad_formamide_svwn terco/check_tddft_rpa_grad_formamide_pbe
                     terco/check_tddft_rpa_grad_formamide_b3lyp terco/check_tddft_rpa_grad_h2o2_b3lyp
                     terco/check_tddft_rpa_grad_fd_b3lyp
                     PROPERTIES LABELS LONG)

# Full RPA (TDHF / Casida) singlet excitation energies, oscillator strengths and
# ||Y||^2 (src/scf/response/trc_tddft.F90, tda = .false.) against pyscf's tdscf
# TDHF / TDDFT (generate.py's gen_rpa), plus the RPA's own internal checks and
# error paths: the same molecules, basis and functionals as the TDA above.
# One executable, one ARGS set per case.
#
foreach(_m water:4 formamide:6 ch4:5)
  string(REPLACE ":" ";" _ml ${_m})
  list(GET _ml 0 _mol)
  list(GET _ml 1 _nr)
  foreach(_f hf svwn pbe b3lyp)
    set(_xyz ${_mol}.xyz)
    if(_mol STREQUAL "ch4")
      set(_xyz tops_ch4.xyz)
    endif()
    terco_add_check(check_tddft_rpa_${_mol}_${_f} check_tddft_rpa.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                    ARGS ${_xyz} basis_sets/6-31gs.json ${_mol} 6-31gs ${_f} ${_nr}
                         ${CMAKE_CURRENT_BINARY_DIR}/tddft_rpa_${_mol}_${_f}_probe.bin)
    target_link_libraries(check_tddft_rpa_${_mol}_${_f} PRIVATE test-drive::test-drive)
    set_target_properties(check_tddft_rpa_${_mol}_${_f} PROPERTIES Fortran_MODULE_DIRECTORY
                          ${CMAKE_CURRENT_BINARY_DIR}/mod_check_tddft_rpa_${_mol}_${_f})
  endforeach()
endforeach()

#
# TDA and RPA singlet excitation energies and oscillator strengths of water and
# formaldehyde over the shipped basis sets (Cartesian AO space: TDDFT refuses a
# spherical one) for HF, PBE and B3LYP, against pyscf at terco's own grid
# (test/pyscf_refs/tddft_basis_*.ref, generate.py's gen_tddft_basis), plus the
# solver's own invariants. One executable, one test per (molecule, basis,
# functional): check_tddft_basis_<mol>_<basis>_<functional>. A basis tag is
# the reference's name for it; TDDFT_BASIS_FILES in generate.py maps it to
# basis_sets/<file>.json and the case tables here and in generate.py must
# agree: a case without a reference fails in ref_require.
#
# Bases with f functions (cc-pVTZ, def2-TZVP) have no reference: the oscillator
# strengths need dipole integrals, which stop at d at every TERCO_LMAX
# (MULT_LMAX in src/CMakeLists.txt: the f multipole classes cost 20 minutes of
# nvfortran each), so trc_tddft refuses them with an error that names the
# limit. They are registered as EXPECTED-REFUSAL cases (_tb_refusal below): at
# TERCO_LMAX=3 the SCF runs and both solves must return that error; at
# TERCO_LMAX=2 the program prints "SKIP: <basis> needs l" (ctest: Skipped,
# never Passed; the anchored SKIP_REGULAR_EXPRESSION matches only that line)
# because the basis is above LMAX. Only the cases in
# _tb_short run on a pull request; the rest are LONG (nightly,
# TERCO_LONG_TESTS=ON).
#
# There is no bare terco/check_tddft_basis test: with its defaults it would
# repeat a case and write a probe file into the source tree.
add_executable(check_tddft_basis check_tddft_basis.F90)
target_compile_definitions(check_tddft_basis PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_tddft_basis PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io
                      test-drive::test-drive)
target_include_directories(check_tddft_basis PRIVATE ${CMAKE_BINARY_DIR}/modules)
# One entry per (molecule, basis): mol:tag:file:functionals. The same table is
# TDDFT_BASIS_CASES in generate.py. Pure PBE only for the cheap bases (a
# second Kohn-Sham functional on top of B3LYP buys little on a diffuse set).
set(_tb_cases
    water:sto-3g:sto-3g:hf,pbe,b3lyp
    water:3-21g:3-21g:hf,pbe,b3lyp
    water:6-31g:6-31g:hf,pbe,b3lyp
    water:6-31pg:6-31+g:hf,b3lyp
    water:6-31gss:6-31g_st__st_:hf,pbe,b3lyp
    water:6-311gss:6-311g_st__st_:hf,b3lyp
    water:cc-pvdz:cc-pvdz:hf,pbe,b3lyp
    water:aug-cc-pvdz:aug-cc-pvdz:hf,b3lyp
    water:def2-svp:def2-svp:hf,pbe,b3lyp
    water:def2-svpd:def2-svpd:hf,b3lyp
    formaldehyde:sto-3g:sto-3g:hf,pbe,b3lyp
    formaldehyde:3-21g:3-21g:hf,pbe,b3lyp
    formaldehyde:6-31g:6-31g:hf,pbe,b3lyp
    # formaldehyde/6-31+G/HF is the case that exposed a missed root: the third
    # TDA root (0.348172 Eh, a symmetry sector the guesses do not reach) was
    # never returned (see "MISSED ROOTS" in src/scf/response/trc_tddft.F90).
    # check_tddft_basis compares the lowest roots with the dense eigenvalues of
    # A for exactly that reason.
    formaldehyde:6-31pg:6-31+g:hf,b3lyp
    formaldehyde:6-31gss:6-31g_st__st_:hf,pbe,b3lyp
    formaldehyde:6-311gss:6-311g_st__st_:hf,b3lyp
    formaldehyde:cc-pvdz:cc-pvdz:hf,pbe,b3lyp
    formaldehyde:aug-cc-pvdz:aug-cc-pvdz:hf,b3lyp
    formaldehyde:def2-svp:def2-svp:hf,pbe,b3lyp
    formaldehyde:def2-svpd:def2-svpd:hf,b3lyp)
# The pull-request tier: every Hartree-Fock case that has no more than a few
# seconds of cost, B3LYP on one case per basis family and PBE on water/6-31G.
# Everything else is LONG (nightly, TERCO_LONG_TESTS=ON): a Kohn-Sham case
# costs 5 to 150 s at one thread.
set(_tb_short
    water:sto-3g:hf water:3-21g:hf water:6-31g:hf water:6-31pg:hf water:6-31gss:hf
    water:cc-pvdz:hf water:def2-svp:hf
    formaldehyde:sto-3g:hf formaldehyde:3-21g:hf formaldehyde:6-31g:hf
    water:sto-3g:b3lyp water:6-31pg:b3lyp water:6-31gss:b3lyp water:cc-pvdz:b3lyp water:def2-svp:b3lyp
    formaldehyde:6-31g:b3lyp formaldehyde:6-31pg:hf
    water:6-31g:pbe)
foreach(_c ${_tb_cases})
  string(REPLACE ":" ";" _cl ${_c})
  list(GET _cl 0 _mol)
  list(GET _cl 1 _tag)
  list(GET _cl 2 _file)
  list(GET _cl 3 _fl)
  string(REPLACE "," ";" _funcs ${_fl})
  set(_ctrl 6-31g)
  if(_tag STREQUAL "6-31g")
    set(_ctrl sto-3g)
  endif()
  foreach(_f ${_funcs})
    set(_t terco/check_tddft_basis_${_mol}_${_tag}_${_f})
    add_test(NAME ${_t}
             COMMAND check_tddft_basis ${_mol}.xyz ../basis_sets/${_file}.json ${_mol} ${_tag} ${_f} 3
                     ${CMAKE_CURRENT_BINARY_DIR}/tddft_basis_${_mol}_${_tag}_${_f}_probe.bin ${_ctrl})
    set_tests_properties(${_t} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                         ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
                         SKIP_REGULAR_EXPRESSION "SKIP: [^ ]+ needs l")
    if(NOT "${_mol}:${_tag}:${_f}" IN_LIST _tb_short)
      set_tests_properties(${_t} PROPERTIES LABELS LONG)
    endif()
  endforeach()
endforeach()

# Dense-only cases: no pyscf reference (HNC's lowest roots are all dark, so f
# cannot be compared), only the solver against the dense eigenvalues of A and the
# RPA problem for nroots = 3 and for 1 to 6 (control argument "none"). HNC
# (test/hnc_minimum.xyz) / 6-31+G / HF: with nroots = 1 the old solver's RPA did
# not converge in 50 iterations (residual 3.3e-4: max_space = 12 left no room for
# the Ritz pairs the missed-root check iterates).
foreach(_c hnc_minimum:6-31pg:6-31+g:hf)
  string(REPLACE ":" ";" _cl ${_c})
  list(GET _cl 0 _mol)
  list(GET _cl 1 _tag)
  list(GET _cl 2 _file)
  list(GET _cl 3 _f)
  set(_t terco/check_tddft_basis_dense_${_mol}_${_tag}_${_f})
  add_test(NAME ${_t}
           COMMAND check_tddft_basis ${_mol}.xyz ../basis_sets/${_file}.json ${_mol} ${_tag} ${_f} 3
                   ${CMAKE_CURRENT_BINARY_DIR}/tddft_basis_dense_${_mol}_${_tag}_${_f}_probe.bin none)
  set_tests_properties(${_t} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                       ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
                       SKIP_REGULAR_EXPRESSION "SKIP: [^ ]+ needs l")
endforeach()

# The checks that need no SCF and no reference run once, as the case `unit`: the
# f-basis refusal up front (any TERCO_LMAX) and the window rule on a synthetic
# Ritz set.
add_test(NAME terco/check_tddft_basis_unit
         COMMAND check_tddft_basis water.xyz ../basis_sets/cc-pvtz.json water unit hf)
set_tests_properties(terco/check_tddft_basis_unit PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                     ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")

# Expected refusals: a basis with f shells (above MULT_LMAX) has no TDDFT
# reference, trc_tddft must refuse it with an error that names the limit. The
# program then runs the SCF and checks both solves return that error rather than
# error-stopping the process in trc_multipoles. Needs TERCO_LMAX=3 for the SCF:
# at 2 the program prints "SKIP: <basis> needs l" (Skipped). One executable,
# one test per case.
set(_tb_refusal water:cc-pvtz:cc-pvtz:hf water:def2-tzvp:def2-tzvp:hf water:aug-cc-pvtz:aug-cc-pvtz:hf)
foreach(_c ${_tb_refusal})
  string(REPLACE ":" ";" _cl ${_c})
  list(GET _cl 0 _mol)
  list(GET _cl 1 _tag)
  list(GET _cl 2 _file)
  list(GET _cl 3 _f)
  set(_t terco/check_tddft_basis_refused_${_mol}_${_tag}_${_f})
  add_test(NAME ${_t}
           COMMAND check_tddft_basis ${_mol}.xyz ../basis_sets/${_file}.json ${_mol} ${_tag} ${_f} 3
                   ${CMAKE_CURRENT_BINARY_DIR}/tddft_basis_refused_${_mol}_${_tag}_${_f}_probe.bin 6-31g)
  set_tests_properties(${_t} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                       ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
                       SKIP_REGULAR_EXPRESSION "SKIP: [^ ]+ needs l")
  if(NOT "${_mol}:${_tag}:${_f}" STREQUAL "water:cc-pvtz:hf")
    set_tests_properties(${_t} PROPERTIES LABELS LONG)
  endif()
endforeach()
# The Fortran entry of TDDFT/TDHF (src/scf/response/trc_tddft_run.F90): TDA and
# RPA energies, the TDA and RPA gradients against the references of the solver
# and gradient checks above, the grid response on by default and equal to a
# finite difference, and the refusals. See check_tddft_api.F90's own header.
#
terco_add_check(check_tddft_api check_tddft_api.F90 NEEDS_BASIS NEEDS_PYSCF_REF)
target_link_libraries(check_tddft_api PRIVATE test-drive::test-drive)
# The two gradients and the finite difference (four SCFs) are runs of the same program of their own.
foreach(_mode grad_tda grad_rpa fd fd_sph missed_root density_screen rpa_route)
  add_test(NAME terco/check_tddft_api_${_mode} COMMAND check_tddft_api ${_mode})
  set_tests_properties(terco/check_tddft_api_${_mode} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                       ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
endforeach()
# LONG: the finite difference took 22-33 s on a loaded host build; nightly only.
set_tests_properties(terco/check_tddft_api_fd terco/check_tddft_api_fd_sph PROPERTIES LABELS LONG)

# TDA and RPA excited states of a SPHERICAL basis (cc-pVDZ) through the Fortran entry, against
# pyscf with mol.cart = False (generate.py's tddft_sph_* cases): energies, oscillator strengths and
# ||Y||^2 for water and formamide with HF, PBE and B3LYP, and the TDA and RPA gradients (the
# trailing `grad` argument) of water with all three and of formamide with HF. See
# check_tddft_sph.F90's own header.
# One executable, one test per case (one (molecule, functional) per process, the probe file named after it).
add_executable(check_tddft_sph check_tddft_sph.F90)
target_compile_definitions(check_tddft_sph PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(check_tddft_sph PRIVATE ${main_lib} terco_test_basis terco_pyscf_ref_io test-drive::test-drive)
target_include_directories(check_tddft_sph PRIVATE ${CMAKE_BINARY_DIR}/modules)
foreach(_c water:hf:grad water:pbe:grad water:b3lyp:grad formamide:hf:grad formamide:hf formamide:pbe formamide:b3lyp)
  string(REPLACE ":" ";" _cl ${_c})
  list(GET _cl 0 _mol)
  list(GET _cl 1 _f)
  list(LENGTH _cl _ncl)
  set(_grad "")
  if(_ncl GREATER 2)
    set(_grad grad)
  endif()
  # The energies-only formamide Hartree-Fock case has its own name and probe file (the gradient one is LONG).
  set(_sfx "")
  if(_mol STREQUAL "formamide" AND _f STREQUAL "hf" AND NOT _grad)
    set(_sfx _energies)
  endif()
  set(_t terco/check_tddft_sph_${_mol}_${_f}${_sfx})
  add_test(NAME ${_t}
           COMMAND check_tddft_sph ${_mol}.xyz ${_mol} ${_f}
                   ${CMAKE_CURRENT_BINARY_DIR}/tddft_sph_${_mol}_${_f}${_sfx}_probe.bin ${_grad})
  set_tests_properties(${_t} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                       ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
endforeach()
# LONG: the formamide gradient and Kohn-Sham cases took 42-95 s on a loaded host build (the six gradients of
# Hartree-Fock 57-95 s), the size of the Cartesian formamide Kohn-Sham checks above and the check_tddft_basis tier;
# nightly only. Every pull request runs the water cases (3-39 s), with the spherical grid response (the `grad` water
# Kohn-Sham cases' own test), and formamide Hartree-Fock energies only, the one case with more than one d shell.
set_tests_properties(terco/check_tddft_sph_formamide_hf terco/check_tddft_sph_formamide_pbe
                     terco/check_tddft_sph_formamide_b3lyp PROPERTIES LABELS LONG)

# TDA and RPA excited states over a density-fitted (--df) reference (src/scf/response/trc_tddft_df.F90),
# def2-universal-jkfit, against pyscf's TDA/TDDFT on mf.density_fit with the same auxiliary basis
# (generate.py's tddft_df_* cases): water and formamide, HF, PBE and B3LYP, Cartesian 6-31G* (cart) and
# spherical cc-pVDZ (sph), energies, oscillator strengths and ||Y||^2; plus the fitted roots against a
# four-centre run. The blocked-chunk and refusal checks run separately (the extras tests below). See
# check_tddft_df.F90's own header.
foreach(_space IN ITEMS cart sph)
  if(_space STREQUAL "cart")
    set(_bas basis_sets/6-31gs.json)
  else()
    set(_bas basis_sets/cc-pvdz.json)
  endif()
  foreach(_mol IN ITEMS water formamide)
    foreach(_f IN ITEMS hf pbe b3lyp)
      set(_t check_tddft_df_${_mol}_${_space}_${_f})
      terco_add_check(${_t} check_tddft_df.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                      ARGS ${_mol}.xyz ${_bas} basis_sets/def2-universal-jkfit.json ${_mol} ${_space} ${_f}
                           ${CMAKE_CURRENT_BINARY_DIR}/tddft_df_${_mol}_${_space}_${_f}_probe.bin)
      target_link_libraries(${_t} PRIVATE test-drive::test-drive)
      set_target_properties(${_t} PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/mod_${_t})
      set_tests_properties(terco/${_t} PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")
      # LONG: formamide Kohn-Sham, two SCFs and four solves took 150-200 s on a loaded host build; nightly only.
      if(_mol STREQUAL "formamide" AND NOT _f STREQUAL "hf")
        set_tests_properties(terco/${_t} PROPERTIES LABELS LONG)
      endif()
    endforeach()
  endforeach()
endforeach()
# The blocked-chunk and refusal checks do not depend on the molecule, the functional or the space: the "extras"
# mode runs them once for HF (exchange on) and once for PBE (exchange off, the one-element blocks) on water
# Cartesian, not in every program above.
foreach(_f IN ITEMS hf pbe)
  add_test(NAME terco/check_tddft_df_extras_${_f}
           COMMAND check_tddft_df_water_cart_${_f} water.xyz basis_sets/6-31gs.json basis_sets/def2-universal-jkfit.json
                   water cart ${_f} ${CMAKE_CURRENT_BINARY_DIR}/tddft_df_extras_${_f}_probe.bin extras)
  set_tests_properties(terco/check_tddft_df_extras_${_f} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                       ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}"
                       SKIP_REGULAR_EXPRESSION "SKIP")
endforeach()
# The same program with the blocked, rebuilt path forced through the environment switches: chunks of eight
# auxiliary functions, none kept resident, against the same pyscf anchors.
add_test(NAME terco/check_tddft_df_water_cart_hf_envblocks
         COMMAND check_tddft_df_water_cart_hf water.xyz basis_sets/6-31gs.json basis_sets/def2-universal-jkfit.json water cart hf
                 ${CMAKE_CURRENT_BINARY_DIR}/tddft_df_water_cart_hf_env_probe.bin)
set_tests_properties(terco/check_tddft_df_water_cart_hf_envblocks PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                     SKIP_REGULAR_EXPRESSION "SKIP"
                     ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TERCO_TDDFT_DF_BLOCK=8;TERCO_TDDFT_DF_RESIDENT=0")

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
                       ${CMAKE_CURRENT_BINARY_DIR}/fxc_apply_many_probe_${_f}.bin)
  target_link_libraries(check_fxc_apply_many_${_f} PRIVATE test-drive::test-drive)
  # Same source, three targets: each needs its own module directory.
  set_target_properties(check_fxc_apply_many_${_f} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_fxc_apply_many_${_f})
endforeach()

#
# The third functional derivative contracted with two densities
# (trc_xc_kxc_rks_apply, src/xc/trc_xc.F90), LDA and GGA, against pyscf's
# libxc eval_xc(deriv=3) (test/pyscf_refs/generate.py's gen_kxc, grid
# matched to terco's own), plus symmetry, a finite difference of
# trc_xc_fxc_rks, batch == loop and the refusals. One executable, one ARGS
# set per functional.
#
foreach(_f svwn pbe b3lyp)
  terco_add_check(check_xc_kxc_${_f} check_xc_kxc.F90 NEEDS_BASIS NEEDS_PYSCF_REF
                   ARGS water.xyz basis_sets/6-31gs.json water 6-31gs ${_f} kxc_${_f}_probe.bin)
  target_link_libraries(check_xc_kxc_${_f} PRIVATE test-drive::test-drive)
  set_target_properties(check_xc_kxc_${_f} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_xc_kxc_${_f})
endforeach()

#
# The batched XC response gradient (trc_xc_grad_response_many,
# src/xc/trc_xc_grad_response.F90): nuclear finite differences of Tr(P V_xc)
# and 1/2 Tr(T f_xc T) with the grid rebuilt, the density-step identities,
# batch == loop, T = 0 against xc_grad_potential_add and the refusals. One
# executable, one ARGS set per functional.
#
foreach(_f svwn pbe b3lyp)
  terco_add_check(check_xc_grad_response_${_f} check_xc_grad_response.F90 NEEDS_BASIS ARGS ${_f})
  target_link_libraries(check_xc_grad_response_${_f} PRIVATE test-drive::test-drive)
  set_target_properties(check_xc_grad_response_${_f} PROPERTIES Fortran_MODULE_DIRECTORY
                        ${CMAKE_CURRENT_BINARY_DIR}/mod_check_xc_grad_response_${_f})
  # b3lyp is LONG: its semilocal part runs the same GGA path as pbe (a different
  # kernel mix, scaled by the exact-exchange fraction), at 31 s of the 100 s the
  # three took on the host; svwn (no gradient part) and pbe run on every PR.
  if(_f STREQUAL "b3lyp")
    set_tests_properties(terco/check_xc_grad_response_${_f} PROPERTIES LABELS LONG)
  endif()
endforeach()

#
# step_table_t%reduce: a step table's time, work and bytes over the ranks
# (RI-MP2's table is the job's, not rank 0's share). A test-drive suite,
# registered on one, two and four ranks when MPI is on (no
# CUDA_VISIBLE_DEVICES: the point is one card per rank).
add_executable(check_step_table_mpi check_step_table_mpi.F90)
target_link_libraries(check_step_table_mpi PRIVATE ${main_lib} test-drive::test-drive)
target_include_directories(check_step_table_mpi PRIVATE ${CMAKE_BINARY_DIR}/modules)

if(TERCO_ENABLE_MPI)
  # The launcher beside the compiler wrapper, not the first mpiexec on PATH:
  # an executable linked against NVHPC's OpenMPI launched by another
  # OpenMPI's mpiexec fails at load with an undefined MPI symbol, because
  # the launcher points it at the wrong runtime. (_mpiexec and _npflag are
  # read by standalone/CMakeLists.txt too.)
  get_filename_component(_mpi_bindir "${CMAKE_Fortran_COMPILER}" DIRECTORY)
  if(EXISTS "${_mpi_bindir}/mpiexec")
    set(_mpiexec "${_mpi_bindir}/mpiexec")
    set(_npflag "-np")
  else()
    find_package(MPI REQUIRED COMPONENTS Fortran)
    set(_mpiexec "${MPIEXEC_EXECUTABLE}")
    set(_npflag "${MPIEXEC_NUMPROC_FLAG}")
  endif()
  foreach(np 1 2 4)
    add_test(NAME terco/check_step_table_mpi_np${np}
             COMMAND ${_mpiexec} ${_npflag} ${np} $<TARGET_FILE:check_step_table_mpi>)
  endforeach()
else()
  add_test(NAME terco/check_step_table_mpi COMMAND check_step_table_mpi)
endif()

#
# The programs that stay plain (benchmarks, generators, demos, the MPI
# programs and the SCF driver) live in standalone/: see its CMakeLists.txt.
# Added here, after every helper library and the MPI launcher above exist.
#
set(TERCO_TEST_DIR ${CMAKE_CURRENT_SOURCE_DIR})
add_subdirectory(standalone)

#
# The golden tier ("Two tiers" in test/pyscf_refs/README.md): terco checked
# against its own stored numbers, at a tolerance far tighter than the pyscf
# anchors'. Each check below records its quantities (golden_io.F90) into
# golden_out/ while it runs its pyscf comparison, and terco/golden/<case>
# then diffs them against test/goldens/<case>.gold. The fixture orders the two; the check
# itself never runs twice.
#
if(Python3_FOUND)
  set(TERCO_GOLDEN_OUT ${CMAKE_CURRENT_BINARY_DIR}/golden_out)
  file(MAKE_DIRECTORY ${TERCO_GOLDEN_OUT})
  function(terco_add_golden producer case)
    set_property(TEST terco/${producer} APPEND PROPERTY ENVIRONMENT "TERCO_GOLDEN_OUT=${TERCO_GOLDEN_OUT}")
    set_property(TEST terco/${producer} APPEND PROPERTY FIXTURES_SETUP golden_${case})
    add_test(NAME terco/golden/${case}
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/goldens/compare_goldens.py
                     ${case} ${TERCO_GOLDEN_OUT})
    set_tests_properties(terco/golden/${case} PROPERTIES FIXTURES_REQUIRED golden_${case}
                                                         SKIP_REGULAR_EXPRESSION "^SKIP")
  endfunction()
  terco_add_golden(scf_rks scf_rks)
  terco_add_golden(check_sym_ci sym_ci)
  terco_add_golden(scf_mgga scf_mgga)
  terco_add_golden(scf_df scf_df)
  terco_add_golden(scf_robust scf_robust)
  # LONG with scf_robust: ctest pulls a fixture's setup test back into any
  # run that selects a test requiring it, so an unlabelled golden check
  # would run scf_robust under -LE LONG anyway.
  set_tests_properties(terco/golden/scf_robust PROPERTIES LABELS LONG)
  terco_add_golden(check_sym_c2v sym_c2v)
  terco_add_golden(check_sym_c2h sym_c2h)
  terco_add_golden(scf_rimp2 scf_rimp2)
  terco_add_golden(scf_rimp2_ccpvdz scf_rimp2_ccpvdz)
  foreach(set main f)
    terco_add_golden(scf_pcm_${set} scf_pcm_${set})
  endforeach()
  foreach(case water_ccpvdz water_ccpvtz formamide_def2tzvp)
    terco_add_golden(check_rys_fock_vs_pyscf_${case} rys_fock_${case})
  endforeach()
  terco_add_golden(check_sym_c2 sym_c2)
  terco_add_golden(check_sym_d2 sym_d2)
  terco_add_golden(check_sym_d2h sym_d2h)
  terco_add_golden(check_sym_tops sym_tops)
  foreach(case water_631gs water_ccpvdz formamide_ccpvdz)
    foreach(path hgp nosym rys)
      terco_add_golden(check_erf_fock_vs_pyscf_${case}_${path} erf_fock_${case}_${path})
    endforeach()
  endforeach()
endif()

# The f (cc-pVTZ) gradient checks skip themselves below TERCO_LMAX=3. Without
# this, ctest would count a skip as a pass, and a plain ctest on the default
# build would claim f gradients had been checked.
set_tests_properties(
  terco/check_rys_grad_vs_pyscf_ccpvtz
  terco/check_lr_exchange_grad_vs_pyscf_ccpvtz
  terco/check_1e_grad_vs_pyscf_water_ccpvtz
  terco/check_dft_grad_vs_pyscf_water_wb97xv_ccpvtz_sph
  terco/check_pcm_grad_vs_pyscf_ccpvtz
  PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP")

# TERCO_LONG_TESTS=OFF (the default): every check labelled LONG above is
# registered DISABLED, so `ctest` lists it as not run instead of spending
# most of the suite's time on it. Configure with -DTERCO_LONG_TESTS=ON to
# run them (`ctest -L LONG` for those alone).
if(NOT TERCO_LONG_TESTS)
  get_property(_terco_tests DIRECTORY PROPERTY TESTS)
  foreach(_t IN LISTS _terco_tests)
    get_test_property(${_t} LABELS _labels)
    if(_labels AND "LONG" IN_LIST _labels)
      set_tests_properties(${_t} PROPERTIES DISABLED TRUE)
    endif()
  endforeach()
endif()

# The unique-pair build: primitive pairs and
# Schwarz bounds of the orbit representatives only, images rebuilt from them.
terco_add_check(check_sym_unique check_sym_unique.F90 NEEDS_BASIS)
target_link_libraries(check_sym_unique PRIVATE test-drive::test-drive)
set_target_properties(check_sym_unique PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_unique)
# The skeleton oracle on the merged scheme's build (all pairs formed).
terco_add_check(check_sym_fock_nouniq check_sym_fock.F90 NEEDS_BASIS ARGS quick)
target_link_libraries(check_sym_fock_nouniq PRIVATE test-drive::test-drive)
set_target_properties(check_sym_fock_nouniq PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_check_sym_fock_nouniq)
set_tests_properties(terco/check_sym_fock_nouniq PROPERTIES ENVIRONMENT
                     "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER};TRC_UNIQUE_PAIRS=0")
# These checks pin counts measured on the FULLY split working basis: the S13
# prototype's admitted quartets, the MD J size rule's verdict, the unique-pair
# storage ratio and the engines' work counters. trc_decontract's policy
# (split a general contraction only when it pays, DECON_SHELL_COST_DEFAULT)
# keeps some cc-pVDZ contractions whole and so changes the shell list those
# counts are over (water C2v: 3081 admitted quartets against 14627); the
# integrals over either working basis are exact (trc_decontract). So they run
# with every contraction split, the basis the numbers were taken on.
# The symmetric SCF and gradient checks against pyscf run on the default policy.
foreach(_t check_sym_pairs check_sym_fock check_sym_fock_hgp check_sym_fock_rys check_sym_fock_cap
           check_sym_fock_sort check_sym_fock_md check_sym_fock_mdq check_sym_fock_mdrule check_sym_fock_mdg
           check_sym_unique check_sym_fock_nouniq check_sym_fock_long check_sym_unique_long
           check_sym_fock_mdlong)
  set_property(TEST terco/${_t} APPEND PROPERTY ENVIRONMENT "TRC_DECON_SHELL_COST=0")
endforeach()
