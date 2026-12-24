module trc_run_codes
   !! The `error.code` and `error.stage` values of the CLI's `--json` failure file, in one place, with the one-line meaning
   !! docs/sphinx/output.md repeats (check_cli_json compares the two).
   implicit none
   private
   public :: run_label_t, RUN_ERROR_CODES, RUN_STAGES
   public :: RUN_CODE_INVALID_INPUT, RUN_CODE_RUN_FAILED, RUN_CODE_INVALID_OPTION, RUN_CODE_INVALID_INPUT_FILE, &
             RUN_CODE_NO_GEOMETRY, RUN_CODE_IMPOSSIBLE_ELECTRONS, RUN_CODE_UNKNOWN_GUESS, RUN_CODE_OPTIMIZATION_FAILED, &
             RUN_CODE_BAD_ARGUMENT, RUN_CODE_UNSUPPORTED, RUN_CODE_INVALID_STATE, RUN_CODE_SCF_NOT_CONVERGED, &
             RUN_CODE_LIBRARY_ERROR, RUN_CODE_TRIPLES_FAILED

   type :: run_label_t
      character(len=32) :: name = ""      !! the identifier written to `--json`
      character(len=88) :: meaning = ""   !! what it says, one line
   end type run_label_t

   ! The `error.code` values of `--json`, as named constants; `RUN_ERROR_CODES` lists them with their meaning
   ! and docs/sphinx/output.md repeats that list.
   character(len=*), parameter :: RUN_CODE_INVALID_INPUT = "invalid_input"
   character(len=*), parameter :: RUN_CODE_RUN_FAILED = "run_failed"
   character(len=*), parameter :: RUN_CODE_INVALID_OPTION = "invalid_option"
   character(len=*), parameter :: RUN_CODE_INVALID_INPUT_FILE = "invalid_input_file"
   character(len=*), parameter :: RUN_CODE_NO_GEOMETRY = "no_geometry"
   character(len=*), parameter :: RUN_CODE_IMPOSSIBLE_ELECTRONS = "impossible_electron_count"
   character(len=*), parameter :: RUN_CODE_UNKNOWN_GUESS = "unknown_guess"
   character(len=*), parameter :: RUN_CODE_OPTIMIZATION_FAILED = "optimization_failed"
   character(len=*), parameter :: RUN_CODE_BAD_ARGUMENT = "bad_argument"
   character(len=*), parameter :: RUN_CODE_UNSUPPORTED = "unsupported"
   character(len=*), parameter :: RUN_CODE_INVALID_STATE = "invalid_state"
   character(len=*), parameter :: RUN_CODE_SCF_NOT_CONVERGED = "scf_not_converged"
   character(len=*), parameter :: RUN_CODE_LIBRARY_ERROR = "library_error"
   character(len=*), parameter :: RUN_CODE_TRIPLES_FAILED = "triples_failed"

   type(run_label_t), parameter :: RUN_ERROR_CODES(*) = [ &
      run_label_t(RUN_CODE_INVALID_INPUT, "an option or value was refused before the run started (the default at stage input)"), &
      run_label_t(RUN_CODE_RUN_FAILED, "a failure after the input was accepted that has no more specific code"), &
      run_label_t(RUN_CODE_INVALID_OPTION, "the command line could not be parsed: an unknown option or a missing value"), &
      run_label_t(RUN_CODE_INVALID_INPUT_FILE, "the TOML input file could not be read or holds an invalid key"), &
      run_label_t(RUN_CODE_NO_GEOMETRY, "no geometry file was given"), &
      run_label_t(RUN_CODE_IMPOSSIBLE_ELECTRONS, "the charge and --uhf do not fit the molecule's electron count"), &
      run_label_t(RUN_CODE_UNKNOWN_GUESS, "--guess names no initial guess"), &
      run_label_t(RUN_CODE_OPTIMIZATION_FAILED, "the geometry optimiser failed (not merely unconverged)"), &
      run_label_t(RUN_CODE_BAD_ARGUMENT, "the library refused an argument (TRC_ERR_BADARG)"), &
      run_label_t(RUN_CODE_UNSUPPORTED, "the library or the input check refused a combination that is not implemented"), &
      run_label_t(RUN_CODE_INVALID_STATE, "the library call came in the wrong order (TRC_ERR_STATE)"), &
      run_label_t(RUN_CODE_SCF_NOT_CONVERGED, "a step that needs a converged SCF found none (TRC_ERR_NOCONV)"), &
      run_label_t(RUN_CODE_LIBRARY_ERROR, "any other library error"), &
      run_label_t(RUN_CODE_TRIPLES_FAILED, "(T) failed after a converged RI-CCSD, whose energies the file keeps")]
   type(run_label_t), parameter :: RUN_STAGES(*) = [ &
      run_label_t("input", "reading and checking the command line, the TOML file and the geometry"), &
      run_label_t("setup", "handing the molecule, basis and settings to the library"), &
      run_label_t("scf", "the SCF"), &
      run_label_t("rimp2", "the RI-MP2 correlation energy, including reading it back after the gradient"), &
      run_label_t("ccsd", "RI-CCSD and (T)"), &
      run_label_t("tddft", "the excited states"), &
      run_label_t("gradient", "the analytic gradient"), &
      run_label_t("polarizability", "the static polarizability (CPHF/CPKS)"), &
      run_label_t("spin_spin_coupling", "the Fermi-contact spin-spin couplings"), &
      run_label_t("nmr", "the nuclear magnetic shieldings"), &
      run_label_t("makefp", "the effective fragment potential"), &
      run_label_t("efp", "the interaction energy of effective fragments"), &
      run_label_t("hessian", "the Hessian and the vibrational analysis"), &
      run_label_t("ir-raman", "the IR intensities and Raman activities"), &
      run_label_t("optimization", "the geometry optimiser, with the SCFs it runs"), &
      run_label_t("analysis", "the population, charge and Fukui analyses"), &
      run_label_t("output", "writing the summary and the other output files")]
   !! The `error.stage` values of `--json`.

end module trc_run_codes
