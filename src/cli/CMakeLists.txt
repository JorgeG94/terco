#
# The `terco` command (main.F90): an SCF on an xyz file, from the shell.
#
# It drives the library through its context API, so it adds no physics of its
# own; what it adds is argument handling (pic_cli), an xyz reader and the
# lookup that turns `--basis def2-svp` into a file. The target is terco_cli
# because `terco` is already the library's; the executable is still `terco`.
#
include(GNUInstallDirs)

set(TERCO_BASIS_INSTALL_DIR "${CMAKE_INSTALL_DATADIR}/terco/basis_sets")

#
# --opt (DL-FIND), behind TERCO_ENABLE_DLFIND -- see that option's own
# comment in the root CMakeLists.txt for the licensing reason it defaults
# OFF, and src/opt/CMakeLists.txt for libterco_opt itself, which is where
# libdlfind is now fetched and linked (never into ${main_lib}, which is
# what keeps the LGPL relink obligation and DL-FIND's `error stop` out of
# the library).
#
# With the option ON, terco_cli gets module `trc_dlfind_bridge` from
# libterco_opt (linked below); with it OFF, from trc_dlfind_stub.F90,
# compiled straight into terco_cli, same public interface
# (trc_dlfind_optimize) either way, so main.F90 never branches on which
# build this is: the stub refuses --opt with a message instead of failing
# to link.
#
if(TERCO_ENABLE_DLFIND)
  set(_dlfind_bridge_src)
else()
  set(_dlfind_bridge_src trc_dlfind_stub.F90)
endif()

add_executable(
  terco_cli
  ${PROJECT_SOURCE_DIR}/app/main.F90
  trc_app.F90
  trc_run_codes.F90
  trc_run.F90
  trc_run_report.F90
  trc_run_opt.F90
  trc_run_json.F90
  trc_run_cc.F90
  trc_run_excited.F90
  trc_run_coupling.F90
  trc_run_shielding.F90
  trc_run_fragment.F90
  trc_run_efp_file.F90
  trc_run_efp_energy.F90
  trc_run_input.F90
  ${_dlfind_bridge_src})
set_target_properties(
  terco_cli PROPERTIES OUTPUT_NAME terco Fortran_MODULE_DIRECTORY
                                         ${CMAKE_CURRENT_BINARY_DIR}/modules)
# What this build is, for `terco --version` and the JSON summary's "build"
# object (the performance-regression bench keys its goldens on it).
if(TERCO_ENABLE_GPU)
  set(_terco_device "yes")
else()
  set(_terco_device "no")
endif()
if(TERCO_ENABLE_MPI)
  set(_terco_mpi "yes")
else()
  set(_terco_mpi "no")
endif()
if(TERCO_ENABLE_MULTICORE)
  set(_terco_multicore "yes")
else()
  set(_terco_multicore "no")
endif()
# The binary's own commit. Captured when CMake configures, so it is the commit
# of the last configure: a later `git pull` that does not reconfigure leaves it
# stale. "unknown" outside a git checkout (a tarball).
find_package(Git QUIET)
set(_terco_commit "unknown")
if(GIT_FOUND)
  execute_process(
    COMMAND ${GIT_EXECUTABLE} describe --always --dirty
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    OUTPUT_VARIABLE _terco_describe
    OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE _terco_describe_rc
    ERROR_QUIET)
  if(_terco_describe_rc EQUAL 0 AND NOT "${_terco_describe}" STREQUAL "")
    set(_terco_commit "${_terco_describe}")
  endif()
endif()
if("${TERCO_DF_LMAX}" STREQUAL "")
  set(_terco_df_lmax "${TERCO_LMAX}")
else()
  set(_terco_df_lmax "${TERCO_DF_LMAX}")
endif()
target_compile_definitions(
  terco_cli
  PRIVATE TERCO_VERSION="${PROJECT_VERSION}"
          TERCO_BUILD_DEVICE="${_terco_device}"
          TERCO_BUILD_GPU_ARCH="${TERCO_GPU_ARCH}"
          TERCO_BUILD_LMAX="${TERCO_LMAX}"
          TERCO_BUILD_DF_LMAX="${_terco_df_lmax}"
          TERCO_BUILD_DF_LMAX_AUX="${TERCO_DF_LMAX_AUX}"
          TERCO_BUILD_CART_ORDER="${TERCO_CART_ORDER}"
          TERCO_BUILD_MPI="${_terco_mpi}"
          TERCO_BUILD_MULTICORE="${_terco_multicore}"
          TERCO_BUILD_COMMIT="${_terco_commit}"
          TERCO_BUILD_COMPILER="${CMAKE_Fortran_COMPILER_ID}"
          TERCO_BUILD_COMPILER_VERSION="${CMAKE_Fortran_COMPILER_VERSION}"
          TERCO_BUILD_TYPE="${CMAKE_BUILD_TYPE}"
          TERCO_BASIS_DIR="${CMAKE_INSTALL_PREFIX}/${TERCO_BASIS_INSTALL_DIR}"
          TERCO_SOURCE_BASIS_DIR="${PROJECT_SOURCE_DIR}/basis_sets:${PROJECT_SOURCE_DIR}/test/basis_sets")
# pic-mpi: the CLI initialises and finalises MPI, and asks for the world
# communicator's Fortran handle, itself (app/main.F90) -- the library only
# ever sees the handle trc_set_comm hands it.
# toml-f reads the TOML input files (src/cli/trc_run_input.F90); only the CLI
# links it.
find_package("toml-f" REQUIRED)
target_link_libraries(terco_cli PRIVATE ${main_lib} pic::pic pic-mpi::pic-mpi toml-f::toml-f)
if(TERCO_ENABLE_DLFIND)
  target_compile_definitions(terco_cli PRIVATE TERCO_ENABLE_DLFIND)
  # terco::terco_opt (src/opt/CMakeLists.txt, added by the root
  # CMakeLists.txt before this directory) carries trc_dlfind_bridge's own
  # .mod, libdlfind's link requirement and libdlfind's own install() rule
  # -- terco_cli needs none of that spelled out again here.
  target_link_libraries(terco_cli PRIVATE terco::terco_opt)
endif()
unset(_dlfind_bridge_src)
# Find libterco next to the install's bin/, wherever the prefix is moved to.
# The library installs to lib/ (the root CMakeLists.txt), not LIBDIR.
if(APPLE)
  set_target_properties(terco_cli PROPERTIES INSTALL_RPATH "@loader_path/../lib")
else()
  set_target_properties(terco_cli PROPERTIES INSTALL_RPATH "$ORIGIN/../lib")
endif()

install(TARGETS terco_cli RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# test/check_cli_grad (test/CMakeLists.txt, added before this directory by
# the root CMakeLists.txt) runs this executable as a subprocess, given its
# path through a generator expression -- but ctest itself does not know
# that check_cli_grad's own build needs terco_cli built first unless told,
# so that ordering is declared here, now that both targets exist.
if(TERCO_ENABLE_TESTING AND TARGET check_cli_grad)
  add_dependencies(check_cli_grad terco_cli)
endif()
if(TERCO_ENABLE_TESTING AND TARGET check_cli_grad_df)
  add_dependencies(check_cli_grad_df terco_cli)
endif()
if(TERCO_ENABLE_TESTING AND TARGET check_cli_lowercase)
  add_dependencies(check_cli_lowercase terco_cli)
endif()
if(TERCO_ENABLE_TESTING AND TARGET check_sym_cli)
  add_dependencies(check_sym_cli terco_cli)
endif()
if(TERCO_ENABLE_TESTING AND TARGET check_cli_hessian)
  add_dependencies(check_cli_hessian terco_cli)
endif()
if(TERCO_ENABLE_TESTING AND TARGET check_cli_opt)
  add_dependencies(check_cli_opt terco_cli)
endif()
if(TERCO_ENABLE_TESTING AND TARGET check_cli_opt_logging)
  add_dependencies(check_cli_opt_logging terco_cli)
endif()
if(TERCO_ENABLE_TESTING AND TARGET check_cli_makefp)
  add_dependencies(check_cli_makefp terco_cli)
endif()
if(TERCO_ENABLE_TESTING AND TARGET check_cli_efp)
  add_dependencies(check_cli_efp terco_cli)
endif()
if(TERCO_ENABLE_TESTING AND TARGET check_opt_vs_mqc)
  add_dependencies(check_opt_vs_mqc terco_cli)
endif()
foreach(_opt_pyscf_case water hcn)
  if(TERCO_ENABLE_TESTING AND TARGET check_opt_vs_pyscf_${_opt_pyscf_case})
    add_dependencies(check_opt_vs_pyscf_${_opt_pyscf_case} terco_cli)
  endif()
endforeach()
unset(_opt_pyscf_case)

# The shipped basis library (basis_sets/, tools/fetch_basis.py: Basis Set
# Exchange JSON, unmodified), so `--basis def2-tzvpd` works out of the box
# after an install. The tests' own files go in first: sap_helfem_large.json,
# minao.json and hirshfeld_proatoms.json are not basis sets but data the
# guesses and Hirshfeld read, found the same way. The library is installed
# second so that where a name is in both (cc-pvtz.json: the test copy is
# four elements, converted from pyscf) the full BSE file is the one left.
install(
  DIRECTORY ${PROJECT_SOURCE_DIR}/test/basis_sets/
  DESTINATION ${TERCO_BASIS_INSTALL_DIR}
  FILES_MATCHING
  PATTERN "*.json")
install(
  DIRECTORY ${PROJECT_SOURCE_DIR}/basis_sets/
  DESTINATION ${TERCO_BASIS_INSTALL_DIR}
  FILES_MATCHING
  PATTERN "*.json")

# The command line's own checks (cli_*) are in test/validation/cli.cmake.
