#
# Two suites, split by what they exercise:
#
#   unit/CMakeLists.txt        UNIT TESTS: one routine or module on the smallest
#                              input that reaches it, in seconds, with no SCF, no
#                              `terco` command line and no C-ABI workflow. These
#                              are what `ctest --test-dir build` runs.
#   validation/CMakeLists.txt  CHECKS: whole molecules through the SCF, gradients,
#                              response, post-HF, the CLI and the C ABI against
#                              pyscf anchors and goldens, MPI, and everything LONG.
#                              They are not in the top-level ctest run; run them
#                              with test/validation.sh (its own --help).
#
# New checks are test-drive suites (a module of named unit tests, `check`
# with a message, run_testsuite); see AGENTS.md. The older checks are plain
# programs and move over when they are next touched.
#
find_package("test-drive" REQUIRED)

#
# Every check compares against something outside terco -- libfint through a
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
# The test programs read their oracles (reference*.dat, pyscf_refs/*.ref,
# basis_sets/, the .xyz files) by paths relative to this directory, and the
# two suites below register from their own subdirectories, so both name this
# one explicitly rather than CMAKE_CURRENT_SOURCE_DIR. Their executables and
# scratch files stay in this build directory (build/test/) as before the split.
set(TERCO_TEST_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set(TERCO_TEST_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR})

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
# metalquicha's fragment potentials against terco's, for the Fortran, C ABI and CLI checks of MAKEFP.
#
add_library(terco_makefp_reference STATIC makefp_reference.F90)
target_compile_definitions(terco_makefp_reference PRIVATE ${TERCO_TEST_DEFS})
target_link_libraries(terco_makefp_reference PUBLIC terco_pyscf_ref_io test-drive::test-drive)
set_target_properties(terco_makefp_reference PROPERTIES Fortran_MODULE_DIRECTORY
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
  if(IS_ABSOLUTE "${source}")
    add_executable(${name} ${source})
  else()
    add_executable(${name} ${TERCO_TEST_SOURCE_DIR}/${source})
  endif()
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
    terco/${name} PROPERTIES WORKING_DIRECTORY ${TERCO_TEST_SOURCE_DIR}
                             ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;TERCO_CART_ORDER=${TERCO_CART_ORDER}")
endfunction()

# Python runs the reference staleness guard (unit) and the golden comparisons
# (validation); without it both are left out.
find_package(Python3 COMPONENTS Interpreter)

# Each suite calls enable_testing() itself and this directory does not, so
# neither is a subdirectory of the other's test tree: the top-level
# CMakeLists.txt points `ctest --test-dir build` at unit/ only.
add_subdirectory(unit)
add_subdirectory(validation)
