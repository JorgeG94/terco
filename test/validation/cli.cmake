#
# The command line's own checks: terco_cli (src/cli/CMakeLists.txt) run on
# whole molecules, its report matched by PASS_REGULAR_EXPRESSION. Included
# from validation/CMakeLists.txt when TERCO_BUILD_APP builds the program;
# they run from build/app, where they ran when src/cli registered them.
#
get_property(_cli_before DIRECTORY PROPERTY TESTS)
# From the source tree, not the install: TERCO_BASIS_PATH points at the
# test basis sets, and each case checks an energy terco already pins
# elsewhere.
set(_env "TERCO_BASIS_PATH=${PROJECT_SOURCE_DIR}/test/basis_sets"
         "CUDA_VISIBLE_DEVICES=0")
set(_xyz ${PROJECT_SOURCE_DIR}/test)

# Water RHF/6-31G: scf_mpi's E_RHF (-75.983974465718), here from the SAD
# guess rather than GWH, through a basis given by name.
add_test(NAME terco/cli_rhf COMMAND terco_cli ${_xyz}/water.xyz --basis 6-31g)
set_tests_properties(
  terco/cli_rhf PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION
                           "TOTAL ENERGY +-75\\.98397446")

# A basis named with "*": 6-31G* resolves to the shipped 6-31gs.json (BSE's
# own 6-31g_st_.json first, when a basis directory has it; BSE keeps "+"). Water RHF/6-31G*
# is test/pyscf_refs/cphf_water_6-31gs.ref's E_SCF, -76.0105049954.
add_test(NAME terco/cli_basis_star COMMAND terco_cli ${_xyz}/water.xyz --basis 6-31G*)
set_tests_properties(
  terco/cli_basis_star PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION
                                  "TOTAL ENERGY +-76\\.010504")

# The shipped library (basis_sets/, Basis Set Exchange 0.12) by name, under
# BSE's own file names: "+" kept, "*" as _st_. Water RHF, pyscf 2.x anchors:
# aug-cc-pVDZ with pyscf's bundled data (-76.0413935200), 6-31+G* Cartesian
# with the BSE file itself (-76.0174413767; pyscf's bundled Pople data is
# cut to 7 digits and sits 1.6e-8 away).
set(_lib_env "TERCO_BASIS_PATH=${PROJECT_SOURCE_DIR}/basis_sets" "CUDA_VISIBLE_DEVICES=0")
add_test(NAME terco/cli_library_aug COMMAND terco_cli ${_xyz}/water.xyz -b aug-cc-pVDZ
                                              --econv 1e-11 --gconv 1e-8)
set_tests_properties(
  terco/cli_library_aug PROPERTIES ENVIRONMENT "${_lib_env}" PASS_REGULAR_EXPRESSION
                                   "TOTAL ENERGY +-76\\.0413935[12]")
add_test(NAME terco/cli_library_pople COMMAND terco_cli ${_xyz}/water.xyz -b 6-31+G* --cart
                                                --econv 1e-11 --gconv 1e-8)
set_tests_properties(
  terco/cli_library_pople PROPERTIES ENVIRONMENT "${_lib_env}" PASS_REGULAR_EXPRESSION
                                     "TOTAL ENERGY +-76\\.01744137")

# g functions: def2-QZVP puts them on oxygen, so this is the shortest run
# that reaches the g classes, which only an LMAX=4 build has (the MD exchange
# pass owns the high ones). Before launch_classes stopped asking the Rys
# router about those classes, this stopped with "a class above d has no Rys
# kernel in this build". pyscf 2.15 RHF/def2-QZVP on test/water.xyz (117
# spherical functions): -76.066738102093; terco's is within 3e-12.
if(TERCO_LMAX GREATER 3)
  add_test(NAME terco/cli_library_def2qzvp_g COMMAND terco_cli ${_xyz}/water.xyz -b def2-qzvp
                                                     --econv 1e-11 --gconv 1e-8)
  set_tests_properties(
    terco/cli_library_def2qzvp_g PROPERTIES ENVIRONMENT "${_lib_env}" PASS_REGULAR_EXPRESSION
                                            "TOTAL ENERGY +-76\\.06673810")
endif()

# The same through every other guess, so each one stays reachable from the
# command line and converges to the same state.
foreach(g sap gwh core minao)
  add_test(NAME terco/cli_guess_${g} COMMAND terco_cli ${_xyz}/water.xyz -b
                                              6-31g --guess ${g})
  set_tests_properties(
    terco/cli_guess_${g} PROPERTIES ENVIRONMENT "${_env}"
                                    PASS_REGULAR_EXPRESSION
                                    "TOTAL ENERGY +-75\\.98397446")
endforeach()

# --lindep reaches the orthogonalisation: at 0.3 water/6-31G loses two
# functions and its energy rises (terco's own number for that basis).
add_test(NAME terco/cli_lindep COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g
                                       --lindep 0.3)
set_tests_properties(
  terco/cli_lindep
  PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION
             "2 function\\(s\\) dropped.*TOTAL ENERGY +-75\\.96606683")

# A NaN threshold is refused, not passed through as "no dependence" (the
# CLI's real parser already rejects it; trc_set_lindep refuses it too,
# check_fukui).
add_test(NAME terco/cli_lindep_nan COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g
                                           --lindep nan)
set_tests_properties(
  terco/cli_lindep_nan
  PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION
             "lindep.*(not a real|must be in)")

# Hirshfeld charges from outside the source tree: the free-atom table has
# to be found the way a basis is, not relative to the working directory.
# The O charge is terco's own (check_hirshfeld validates the method).
add_test(NAME terco/cli_charges_hirshfeld
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --charges hirshfeld)
set_tests_properties(
  terco/cli_charges_hirshfeld
  PROPERTIES ENVIRONMENT "${_env}" WORKING_DIRECTORY
             ${CMAKE_BINARY_DIR}/app PASS_REGULAR_EXPRESSION
             "1  O +-0\\.342803")

# CHELPG charges through the CLI, alone and beside Hirshfeld's, and an
# unknown scheme refused before the SCF. The O charge is terco's own
# (check_chelpg validates the method against pyscf and mqc).
add_test(NAME terco/cli_charges_chelpg
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --charges chelpg)
set_tests_properties(
  terco/cli_charges_chelpg
  PROPERTIES ENVIRONMENT "${_env}" WORKING_DIRECTORY
             ${CMAKE_BINARY_DIR}/app PASS_REGULAR_EXPRESSION
             "chelpg charges.*1  O +-0\\.944615")
add_test(NAME terco/cli_charges_hirshfeld_chelpg
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --charges hirshfeld,chelpg)
set_tests_properties(
  terco/cli_charges_hirshfeld_chelpg
  PROPERTIES ENVIRONMENT "${_env}" WORKING_DIRECTORY
             ${CMAKE_BINARY_DIR}/app PASS_REGULAR_EXPRESSION
             "hirshfeld charges.*1  O +-0\\.342803.*chelpg charges.*1  O +-0\\.944615")
add_test(NAME terco/cli_charges_unknown
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --charges mulliken)
set_tests_properties(
  terco/cli_charges_unknown
  PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION
             "unknown --charges 'mulliken'")

# --fukui without --guess runs from minao (the default it sets, which the
# ions inherit; the NA-040 anion needs it), and f+, f- and f0 each sum to
# one electron.
add_test(NAME terco/cli_fukui_hirshfeld
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --fukui hirshfeld)
set_tests_properties(
  terco/cli_fukui_hirshfeld
  PROPERTIES ENVIRONMENT "${_env}" WORKING_DIRECTORY
             ${CMAKE_BINARY_DIR}/app PASS_REGULAR_EXPRESSION
             "guess +: minao.*sum +1\\.000000 +1\\.000000 +1\\.000000")

# The CHELPG-condensed variant: each of N, N+1 and N-1 is fitted on its own
# density (check_fukui validates the three charge sets and the indices
# against pyscf). The O values are terco's own at water/6-31G; O's f+ is
# negative, which Hirshfeld's (0.295041, above) never is.
add_test(NAME terco/cli_fukui_chelpg
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --fukui chelpg)
set_tests_properties(
  terco/cli_fukui_chelpg
  PROPERTIES ENVIRONMENT "${_env}" WORKING_DIRECTORY
             ${CMAKE_BINARY_DIR}/app PASS_REGULAR_EXPRESSION
             "guess +: minao.*CHELPG-condensed Fukui.*1  O +-0\\.159473 +0\\.776391 +0\\.308459.*sum +1\\.000000 +1\\.000000 +1\\.000000")
# Each Fukui SCF stage is labelled in the log, so the three SCF tables can
# be told apart; the charges and electron counts are relative to the
# reference (water: 0 and 10).
add_test(NAME terco/cli_fukui_stage_labels
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --fukui hirshfeld)
set_tests_properties(
  terco/cli_fukui_stage_labels
  PROPERTIES ENVIRONMENT "${_env}" WORKING_DIRECTORY
             ${CMAKE_BINARY_DIR}/app PASS_REGULAR_EXPRESSION
             "Fukui: N \\(reference, the SCF above\\) SCF -- charge 0, 10 electrons.*Fukui: N\\+1 \\(anion\\) SCF -- charge -1, 11 electrons.*Fukui: N-1 \\(cation\\) SCF -- charge 1, 9 electrons")
add_test(NAME terco/cli_fukui_unknown
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --fukui mulliken)
set_tests_properties(
  terco/cli_fukui_unknown
  PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION
             "unknown --fukui 'mulliken': use hirshfeld or chelpg")

# Every convergence aid reaches the SCF and converges to the same state --
# but NOT in the same number of iterations as the defaults, which is what
# this test actually has to show: an energy match alone would still pass
# if main.F90 silently dropped every one of these options on the floor,
# since DIIS converges this system to the same state either way. Measured
# with this binary: water/6-31G/SAD takes 9 iterations with no flags
# (terco/cli_rhf) and 11 with --diis 20 --adiis --damp 0.5 --damp-steps 2
# --diis-start 0.1 --level-shift 0.5, so pin the "SCF : N iterations" line
# to 11, not just the energy.
add_test(NAME terco/cli_scf_accel
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --diis 20 --adiis --damp 0.5
                 --damp-steps 2 --diis-start 0.1 --level-shift 0.5)
set_tests_properties(
  terco/cli_scf_accel
  PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION
             "SCF +: +11 iterations, converged.*TOTAL ENERGY +-75\\.98397446")
# And a value outside its range is refused, not passed on.
add_test(NAME terco/cli_scf_accel_refused
         COMMAND terco_cli ${_xyz}/water.xyz -b 6-31g --damp 0)
set_tests_properties(
  terco/cli_scf_accel_refused PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION
                                         "--damp must be in")

# A missing geometry is an error with a message, not a crash.
# A double hybrid whose SCF stops unconverged never runs RI-MP2, so its
# TOTAL ENERGY is the SCF energy, never the unset double-hybrid total (0).
add_test(NAME terco/cli_dh_unconverged COMMAND terco_cli ${_xyz}/water.xyz -b
                                               6-31g -f b2plyp --iterations 1)
set_tests_properties(
  terco/cli_dh_unconverged
  PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION
             "TOTAL ENERGY +-7[0-9]\\." FAIL_REGULAR_EXPRESSION
             "TOTAL ENERGY +-?0\\.0+ ")

# A meta-GGA's gradient runs through the CLI (its numbers are checked by
# test/check_xc_grad_vs_pyscf and check_xc_grad_fd; this is the wiring).
add_test(NAME terco/cli_grad_mgga COMMAND terco_cli ${_xyz}/water.xyz -b
                                          6-31g -f r2scan --grad)
set_tests_properties(
  terco/cli_grad_mgga
  PROPERTIES ENVIRONMENT "${_env}" PASS_REGULAR_EXPRESSION "max \\|gradient\\| +: +[0-9]"
             FAIL_REGULAR_EXPRESSION "not implemented")

add_test(NAME terco/cli_missing_file COMMAND terco_cli no_such_file.xyz)
set_tests_properties(terco/cli_missing_file PROPERTIES WILL_FAIL TRUE)

# --save-scf, then RI-MP2 alone from the file with --restart: the same
# energies as the run that saved it, and a refusal for a run it does not
# fit (another basis, method or charge).
add_test(
  NAME terco/cli_restart
  COMMAND
    ${CMAKE_COMMAND} -DTERCO=$<TARGET_FILE:terco_cli> -DXYZ=${_xyz}/water.xyz
    -DWORK=${CMAKE_BINARY_DIR}/app/cli_restart -P
    ${PROJECT_SOURCE_DIR}/test/cli_restart_check.cmake)
set_tests_properties(terco/cli_restart PROPERTIES ENVIRONMENT "${_env}"
                                                  PASS_REGULAR_EXPRESSION "restart: RI-MP2 identical")

#
# The CLI itself over ranks -- mirroring test/standalone/scf_mpi.F90's own launcher
# logic (same reason for the compiler-wrapper's own mpiexec, not the
# first one on PATH), since this is a different driver over the same
# trc_set_comm/trc_run_scf and needs its own check: np 1, np 2 and np 3
# must agree on water RHF, B3LYP and wB97X-V (RKS, VV10), and on NH2
# radical wB97X-V (UKS, VV10), and for --riccsd-t on E_CCSD and E(T), the
# rank-0 report and the refusals over ranks -- see cli_mpi_check.py's own
# header.
# Registered only when this build can run it.
#
if(TERCO_ENABLE_MPI)
  find_package(Python3 COMPONENTS Interpreter)
  get_filename_component(_mpi_bindir "${CMAKE_Fortran_COMPILER}" DIRECTORY)
  if(EXISTS "${_mpi_bindir}/mpiexec")
    set(_cli_mpiexec "${_mpi_bindir}/mpiexec")
    set(_cli_npflag "-np")
  else()
    find_package(MPI REQUIRED COMPONENTS Fortran)
    set(_cli_mpiexec "${MPIEXEC_EXECUTABLE}")
    set(_cli_npflag "${MPIEXEC_NUMPROC_FLAG}")
  endif()
  if(Python3_FOUND)
    add_test(
      NAME terco/cli_mpi
      COMMAND
        ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/cli_mpi_check.py
        ${_cli_mpiexec} ${_cli_npflag} $<TARGET_FILE:terco_cli> ${_xyz}/water.xyz
        ${PROJECT_SOURCE_DIR}/test/basis_sets ${_xyz}/nh2.xyz)
    set_tests_properties(terco/cli_mpi PROPERTIES WORKING_DIRECTORY
                                                   ${PROJECT_SOURCE_DIR}/app
                                                   TIMEOUT 900)
  endif()
  unset(_cli_mpiexec)
  unset(_cli_npflag)
endif()

get_property(_cli_after DIRECTORY PROPERTY TESTS)
foreach(_t IN LISTS _cli_after)
  if(NOT _t IN_LIST _cli_before)
    get_test_property(${_t} WORKING_DIRECTORY _wd)
    if(NOT _wd)
      set_tests_properties(${_t} PROPERTIES WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/app)
    endif()
  endif()
endforeach()
unset(_cli_before)
unset(_cli_after)
