submodule (trc_run) trc_run_json
   !! The `--json` summary writer of the `terco` command (bodies of `trc_run`).
   use json_module, only: json_core, json_value
   use pic_strings, only: to_string
   use trc_app, only: BOHR_PER_ANGSTROM, app_element_symbol
   use trc_constants, only: HARTREE_TO_EV
   use trc_efp_gradient, only: EFP_GRAD_ELECTROSTATICS, EFP_GRAD_POLARIZATION, EFP_GRAD_REPULSION, EFP_GRAD_DISPERSION, &
                               EFP_GRAD_TRANSFER
   use, intrinsic :: iso_c_binding, only: c_null_char
   use trc_capi, only: trc_timing, trc_timing_count, TRC_OK, TRC_TIMING_NAME_MAX
   use trc_run_input, only: run_input_echo
   use trc_run_codes, only: RUN_CODE_TRIPLES_FAILED
   use trc_sym_run, only: sym_run_occupied_counts
   implicit none

   integer, parameter :: KEY_LEN = int(TRC_TIMING_NAME_MAX)
   !! The longest dotted timing name `trc_timing` hands out, its NUL included.

   integer, parameter :: SCHEMA_VERSION = 1
   !! The layout of the file: bumped when a key is renamed, removed or changes meaning (adding one does not).

contains

   module subroutine run_write_json(r, path)
      !! The run's JSON summary, built with json-fortran, which escapes the
      !! strings and writes the reals at full precision. The key names and
      !! their order are an interface: scripts and the check_cli_grad tests
      !! read them.
      type(run_t), intent(in) :: r
      character(len=*), intent(in) :: path
      type(json_core) :: json
      type(json_value), pointer :: root, eobj
      call json%initialize()
      call json%create_object(root, "")
      call json%add(root, "program", "terco")
      call json%add(root, "schema_version", SCHEMA_VERSION)
      call json%add(root, "version", VERSION)
      call json%add(root, "status", run_status(r))
      if (r%cc_t_failed) then
         ! The run exits 1 (app/main.F90): the file carries the error a failed run's file has, and the RI-CCSD
         ! energies below with it, which still stand.
         call json%create_object(eobj, "error")
         call json%add(eobj, "code", RUN_CODE_TRIPLES_FAILED)
         call json%add(eobj, "message", trim(r%cc_message))
         call json%add(eobj, "stage", "ccsd")
         call json%add(root, eobj)
      end if
      call run_input_echo(r%cli, json, root)
      call json%add(root, "geometry", r%geom)
      call json%add(root, "method", method(r))
      call json%add(root, "basis", r%basis_path)
      call json%add(root, "guess", r%guess)
      call json%add(root, "charge", r%chrg)
      call json%add(root, "unpaired electrons", r%uhf)
      call json%add(root, "number of basis functions", int(r%nao))
      call json%add(root, "spherical", r%sph /= 0)
      call json%add(root, "iterations", int(r%niter))
      call json%add(root, "converged", r%conv /= 0)
      call json%add(root, "nuclear repulsion energy", real(r%enuc, dp))
      call json%add(root, "one-electron energy", real(r%eone, dp))
      call json%add(root, "two-electron energy", real(r%etwo, dp))
      call json%add(root, "exchange-correlation energy", real(r%exc, dp))
      if (len(r%pcm) > 0) then
         call json%add(root, "solvation model", r%pcm)
         call json%add(root, "dielectric constant", r%eps)
         call json%add(root, "solvation energy", real(r%epcm, dp))
         call json%add(root, "solvation surface points", int(r%npcm))
      end if
      if (r%rimp2 .and. r%conv /= 0) then
         call json%add(root, "mp2 opposite-spin energy", real(r%eos, dp))
         call json%add(root, "mp2 same-spin energy", real(r%ess, dp))
         ! The two parts summed, and the SCF energy plus them: "total energy" below stays the SCF's own.
         call json%add(root, "mp2 correlation energy", real(r%eos + r%ess, dp))
         if (.not. r%dh) call json%add(root, "mp2 total energy", real(r%etot + r%eos + r%ess, dp))
      end if
      if (r%rimp2 .and. r%conv /= 0 .and. r%dh) then
         call json%add(root, "pt2 opposite-spin fraction", real(r%pt2_cos, dp))
         call json%add(root, "pt2 same-spin fraction", real(r%pt2_css, dp))
         call json%add(root, "pt2 correlation energy", real(r%pt2_cos*r%eos + r%pt2_css*r%ess, dp))
         call json%add(root, "scf energy", real(r%etot, dp))
         call json%add(root, "total energy", real(r%etot_dh, dp))
      else
         call json%add(root, "scf energy", real(r%etot, dp))
         call json%add(root, "total energy", real(r%etot, dp))
      end if
      if (r%cc .and. r%cc_ran) call add_ccsd(json, root, r)
      if (r%tddft_ran) call add_tddft(json, root, r)
      if (r%tddft_ran) call add_excited_states(json, root, r)
      ! The final SCF's frontier orbitals, Eh: the restricted (or alpha) set,
      ! and for an unrestricted run the beta set under its own keys.
      if (r%has_homo(1)) call json%add(root, "homo energy", r%homo(1))
      if (r%has_lumo(1)) call json%add(root, "lumo energy", r%lumo(1))
      if (r%nspin == 2) then
         if (r%has_homo(2)) call json%add(root, "beta homo energy", r%homo(2))
         if (r%has_lumo(2)) call json%add(root, "beta lumo energy", r%lumo(2))
      end if
      if (r%has_scf_record) call add_scf_record(json, root, r)
      if (r%has_dipole) call add_dipole(json, root, r)
      if (r%has_spin_square) then
         call json%add(root, "s squared", r%spin_square)
         call json%add(root, "spin multiplicity", r%spin_multiplicity)
      end if
      if (r%polar_ran) call add_polarizability(json, root, r)
      if (r%coupling_ran) call add_spin_coupling(json, root, r)
      if (r%nmr_ran) call add_nmr(json, root, r)
      if (r%makefp_ran) call run_makefp_json(json, root, r)
      if (r%sym_ran) call add_symmetry(json, root, r)
      if (r%grad .and. allocated(r%gradient)) call add_gradient(json, root, r)
      if (r%hessian .and. r%hess_ok) call add_hessian(json, root, r)
      if (allocated(r%ir_km_mol)) call add_vibrational_intensities(json, root, r)
      if (r%opt) call add_optimization(json, root, r)
      if (allocated(r%hirshfeld_charges) .or. allocated(r%chelpg_charges)) call add_charges(json, root, r)
      if (len(r%fukui) > 0 .and. allocated(r%fukui_f_plus)) call add_fukui(json, root, r)
      call add_build(json, root)
      call add_timings(json, root, r)
      call json%print(root, path)
      if (json%failed()) then
         call json%destroy(root)
         call run_die(r, "cannot write "//path)
      end if
      call json%destroy(root)
   end subroutine run_write_json

   module subroutine run_write_efp_json(r, energy, gradient, potentials, type_of)
      type(run_t), intent(in) :: r
      type(trc_efp_energy_t), intent(in) :: energy
      type(trc_efp_gradient_t), intent(in) :: gradient
      character(len=*), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      type(json_core) :: json
      type(json_value), pointer :: root, obj

      call start_efp_json(r, trim(merge("EFP refined", "EFP2       ", energy%is_refined)), potentials, type_of, json, root, obj)
      call json%add(obj, "placement misfit", energy%worst_misfit)
      call json%add(obj, "mean placement misfit", energy%mean_misfit)
      call json%add(obj, "placed by best fit", r%cli%is_set("efp-fit"))
      call json%add(obj, "electrostatic energy", energy%electrostatics)
      if (energy%has_polarization) call json%add(obj, "polarization energy", energy%polarization)
      if (energy%has_repulsion) call json%add(obj, "exchange-repulsion energy", energy%exchange_repulsion)
      if (energy%has_e6) then
         call json%add(obj, "dispersion energy", energy%dispersion)
         call json%add(obj, "dispersion e6", energy%dispersion_e6)
         if (energy%has_e7) call json%add(obj, "dispersion e7", energy%dispersion_e7)
         if (energy%has_e8) call json%add(obj, "dispersion e8", energy%dispersion_e8)
      end if
      if (energy%has_transfer) call json%add(obj, "charge-transfer energy", energy%charge_transfer)
      call json%add(obj, "interaction energy", energy%total)
      call json%add(obj, "charge penetration", energy%has_penetration)
      call json%add(obj, "electrostatics of densities", energy%has_density)
      if (energy%has_density) call json%add(obj, "density pairs", energy%density_pairs)
      call json%add(obj, "induction iterations", energy%induction_iterations)
      call json%add(obj, "close pairs", energy%close_pairs)
      if (allocated(gradient%shift)) call add_efp_gradient(json, obj, energy, gradient)
      call end_efp_json(r, json, root, obj)
   end subroutine run_write_efp_json

   module subroutine run_write_efp_quantum_json(r, energy, potentials, type_of)
      type(run_t), intent(in) :: r
      type(trc_efp_quantum_energy_t), intent(in) :: energy
      character(len=*), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      type(json_core) :: json
      type(json_value), pointer :: root, obj

      call start_efp_json(r, "EFP quantum pairs", potentials, type_of, json, root, obj)
      call json%add(obj, "placement misfit", energy%worst_misfit)
      call json%add(obj, "mean placement misfit", energy%mean_misfit)
      call json%add(obj, "placed by best fit", r%cli%is_set("efp-fit"))
      call json%add(obj, "first-order energy", energy%first_order)
      call json%add(obj, "relaxation energy", energy%relaxation)
      call json%add(obj, "far electrostatic energy", energy%far_electrostatics)
      call json%add(obj, "many-body induction energy", energy%many_body)
      call json%add(obj, "correlation electrostatic energy", energy%correlation)
      call json%add(obj, "dispersion energy", energy%dispersion)
      call json%add(obj, "dispersion e6", energy%dispersion_e6)
      call json%add(obj, "dispersion e8", energy%dispersion_e8)
      call json%add(obj, "interaction energy", energy%total)
      call json%add(obj, "close pairs", energy%close_pairs)
      call end_efp_json(r, json, root, obj)
   end subroutine run_write_efp_quantum_json

   subroutine start_efp_json(r, method, potentials, type_of, json, root, obj)
      !! What every --efp file begins with; `obj` is its "efp" block
      type(run_t), intent(in) :: r
      character(len=*), intent(in) :: method
      character(len=*), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(out) :: root, obj
      type(json_value), pointer :: names
      integer :: k

      call json%initialize()
      call json%create_object(root, "")
      call json%add(root, "program", "terco")
      call json%add(root, "schema_version", SCHEMA_VERSION)
      call json%add(root, "version", VERSION)
      call json%add(root, "status", "ok")
      call run_input_echo(r%cli, json, root)
      call json%add(root, "geometry", r%geom)
      call json%add(root, "method", method)
      call json%create_object(obj, "efp")
      call json%add(obj, "fragments", size(type_of))
      call json%create_array(names, "potentials")
      do k = 1, size(potentials)
         call json%add(names, "", trim(potentials(k)))
      end do
      call json%add(obj, names)
      call json%add(obj, "potential of fragment", type_of)
   end subroutine start_efp_json

   subroutine end_efp_json(r, json, root, obj)
      !! The build, the time, and the file itself
      type(run_t), intent(in) :: r
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(inout) :: root, obj
      type(json_value), pointer :: timings

      call json%add(root, obj)
      call add_build(json, root)
      call json%create_object(timings, "timings")
      call json%add(timings, "total_wall", r%wall%get_elapsed_time())
      call json%add(root, timings)
      call json%print(root, r%json)
      if (json%failed()) then
         call json%destroy(root)
         call run_die(r, "cannot write "//r%json)
      end if
      call json%destroy(root)
   end subroutine end_efp_json

   subroutine add_efp_gradient(json, efp, energy, gradient)
      !! "gradient": the total and every term computed, one [x, y, z] for each fragment
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: efp
      type(trc_efp_energy_t), intent(in) :: energy
      type(trc_efp_gradient_t), intent(in) :: gradient
      type(json_value), pointer :: obj, terms

      call json%create_object(obj, "gradient")
      call add_rows(obj, "origin", gradient%origin)
      call add_rows(obj, "shift", sum(gradient%shift, dim=2))
      call add_rows(obj, "turn", sum(gradient%turn, dim=2))
      call json%create_object(terms, "terms")
      call add_term("electrostatic", EFP_GRAD_ELECTROSTATICS, .true.)
      call add_term("polarization", EFP_GRAD_POLARIZATION, energy%has_polarization)
      call add_term("exchange-repulsion", EFP_GRAD_REPULSION, energy%has_repulsion)
      call add_term("dispersion", EFP_GRAD_DISPERSION, energy%has_e6)
      call add_term("charge-transfer", EFP_GRAD_TRANSFER, energy%has_transfer)
      call json%add(obj, terms)
      call json%add(efp, obj)

   contains

      subroutine add_term(name, k, computed)
         character(len=*), intent(in) :: name
         integer, intent(in) :: k
         logical, intent(in) :: computed
         type(json_value), pointer :: term
         if (.not. computed) return
         call json%create_object(term, name)
         call add_rows(term, "shift", gradient%shift(:, k, :))
         call add_rows(term, "turn", gradient%turn(:, k, :))
         call json%add(terms, term)
      end subroutine add_term

      subroutine add_rows(parent, name, rows)
         type(json_value), pointer, intent(in) :: parent
         character(len=*), intent(in) :: name
         real(dp), intent(in) :: rows(:, :)
         type(json_value), pointer :: list
         integer :: f
         call json%create_array(list, name)
         do f = 1, size(rows, 2)
            call json%add(list, "", rows(:, f))
         end do
         call json%add(parent, list)
      end subroutine add_rows

   end subroutine add_efp_gradient

   function run_status(r) result(status)
      !! "ok" for a run that did what it was asked, "not converged" for one whose SCF, RI-CCSD or optimisation did
      !! not converge (the exit status is 2, the numbers are the last iterate), and "error" for a (T) that failed
      !! after a converged RI-CCSD (the exit status is 1, as app/main.F90 decides it in that order); a failure that
      !! stops the run writes "error" instead (`run_write_error_json`).
      type(run_t), intent(in) :: r
      character(len=:), allocatable :: status
      status = "ok"
      if (r%conv == 0) status = "not converged"
      if (r%cc_ran .and. .not. r%cc_converged) status = "not converged"
      if (r%opt .and. .not. r%opt_converged) status = "not converged"
      ! Set only after a converged SCF and RI-CCSD, and --riccsd refuses --opt: nothing else can be unconverged here
      if (r%cc_t_failed) status = "error"
   end function run_status

   module subroutine run_write_error_json(r, message, code)
      !! A failed run's file: {"status": "error", "error": {"message", "stage"}}. When the optimiser already wrote its
      !! own failure block into the file, that block is kept and the status and error added to it. A write that fails
      !! is ignored: this runs on the way out of `run_die`, which must not fail again.
      type(run_t), intent(in) :: r
      character(len=*), intent(in) :: message, code
      type(json_core) :: json
      type(json_value), pointer :: root, eobj
      logical :: have, found
      integer :: ival
      character(len=:), allocatable :: sval
      call json%initialize()
      have = .false.
      if (r%json_prewritten) then
         call json%parse(file=r%json, p=root)
         have = .not. json%failed()
         if (.not. have) call json%clear_exceptions()
      end if
      if (.not. have) then
         call json%create_object(root, "")
         call json%add(root, "program", "terco")
         call json%add(root, "schema_version", SCHEMA_VERSION)
         call json%add(root, "version", VERSION)
      else
         ! The optimiser's own block carries neither key
         call json%get(root, "schema_version", ival, found)
         if (json%failed()) call json%clear_exceptions()
         if (.not. found) call json%add(root, "schema_version", SCHEMA_VERSION)
         call json%get(root, "version", sval, found)
         if (json%failed()) call json%clear_exceptions()
         if (.not. found) call json%add(root, "version", VERSION)
      end if
      call json%add(root, "status", "error")
      call json%create_object(eobj, "error")
      call json%add(eobj, "code", code)
      call json%add(eobj, "message", message)
      call json%add(eobj, "stage", trim(r%stage))
      call json%add(root, eobj)
      call json%print(root, r%json)
      if (json%failed()) call json%clear_exceptions()
      call json%destroy(root)
   end subroutine run_write_error_json

   subroutine add_scf_record(json, root, r)
      !! The final SCF as the library holds it: every orbital energy and occupation (restricted or alpha; the beta set under
      !! "beta ..." keys for an unrestricted run), the electron count the Kohn-Sham grid integrated, and the
      !! convergence record: the iteration table and the events the run decided. Everything is what the run already
      !! tracked; the table has one row per iteration, the second-order phase's included.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: cobj, hobj, eobj
      integer, parameter :: LAST_MODE = 5   !! the "soscf" entry of ACCEL
      character(len=14), parameter :: ACCEL(0:LAST_MODE) = [character(len=14) :: "plain", "cdiis", "adiis", "gdm handover", "gdm", &
                                                     "soscf"]
      integer :: k
      call json%add(root, "orbital energies", r%mo_eps(:, 1))
      if (allocated(r%mo_occ)) call json%add(root, "orbital occupations", r%mo_occ(:, 1))
      if (r%nspin == 2) then
         call json%add(root, "beta orbital energies", r%mo_eps(:, 2))
         if (allocated(r%mo_occ)) call json%add(root, "beta orbital occupations", r%mo_occ(:, 2))
      end if
      if (len(r%func) > 0) call json%add(root, "grid electron count", r%nelec_grid)

      call json%create_object(cobj, "scf convergence")
      call json%add(cobj, "converged", r%conv /= 0)
      call json%add(cobj, "iterations", int(r%niter))
      call json%add(cobj, "restarted from file", len(r%restart) > 0)
      if (r%nhist > 0) then
         ! A second-order run that stops on a rejected step ends in a row of change 0: report the last step that moved
         ! the energy, so a stalled run does not read as zero change.
         k = r%nhist
         do while (k > 1 .and. r%hist_delta_e(k) == 0.0_dp)
            k = k - 1
         end do
         call json%add(cobj, "final energy change", r%hist_delta_e(k))
         call json%add(cobj, "final commutator norm", r%hist_commutator(r%nhist))
         call json%create_object(hobj, "history")
         call json%add(hobj, "energy", r%hist_energy)
         call json%add(hobj, "energy change", r%hist_delta_e)
         call json%add(hobj, "density rms change", r%hist_rms_d)
         call json%add(hobj, "commutator norm", r%hist_commutator)
         call json%add(hobj, "accelerator", [(ACCEL(max(0, min(LAST_MODE, r%hist_mode(k)))), k=1, r%nhist)], trim_str=.true.)
         call json%add(hobj, "incremental fock", [(iand(r%hist_flags(k), 1) /= 0, k=1, r%nhist)])
         call json%add(hobj, "level shift", [(iand(r%hist_flags(k), 2) /= 0, k=1, r%nhist)])
         call json%add(hobj, "mom", [(iand(r%hist_flags(k), 4) /= 0, k=1, r%nhist)])
         call json%add(cobj, hobj)
      end if
      call json%create_object(eobj, "events")
      call json%add(eobj, "incremental fock builds", r%scf_events(1))
      call json%add(eobj, "gdm steps", r%scf_events(2))
      call json%add(eobj, "gdm rejected steps", r%scf_events(3))
      call json%add(eobj, "gdm off-aufbau virtuals", r%scf_events(4))
      call json%add(eobj, "gdm declined", r%scf_events(5) /= 0)
      call json%add(eobj, "level shift dropped", r%scf_events(6) /= 0)
      call json%add(eobj, "soscf switch iteration", r%scf_events(7))
      call json%add(eobj, "mom orbitals kept", r%scf_events(8))
      call json%add(eobj, "linearly dependent functions dropped", r%scf_events(9))
      call json%add(eobj, "symmetry declined", r%scf_events(10) /= 0)
      call json%add(cobj, eobj)
      call json%add(root, cobj)
      call add_diagnostics(json, root, r)
   end subroutine add_scf_record

   subroutine add_diagnostics(json, root, r)
      !! What the run already counted: the grids' sizes, the electrons the grid integrated, the Fock builds, the
      !! auxiliary basis sizes, the symmetric Fock build's kind and whether an ECP is attached. Nothing here
      !! is measured for the file: the library keeps them (trc_diagnostics) and the kernels are untouched.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: dobj
      call json%create_object(dobj, "diagnostics")
      call json%add(dobj, "fock builds", r%diag(7))
      call json%add(dobj, "density fitted", r%df)
      if (len(r%func) > 0) then
         call json%add(dobj, "grid points", r%diag(1))
         call json%add(dobj, "grid electron count", r%nelec_grid)
         if (r%diag(2) > 0) call json%add(dobj, "nlc grid points", r%diag(2))
      end if
      if (r%diag(5) > 0) call json%add(dobj, "auxiliary functions", r%diag(5))
      if (r%diag(6) > 0) call json%add(dobj, "jk auxiliary functions", r%diag(6))
      if (r%sym_ran .and. r%sym_active) then
         call json%add(dobj, "symmetry skeleton fock build", r%diag(3) /= 0)
         call json%add(dobj, "symmetry atom orbits", r%diag(4))
      end if
      call json%add(dobj, "ecp attached", r%diag(8) /= 0)
      call json%add(dobj, "ecp core electrons", r%ecp_core)
      call json%add(root, dobj)
   end subroutine add_diagnostics

   subroutine add_dipole(json, root, r)
      !! The ground-state dipole moment, atomic units, origin at zero: the x y z vector and its length.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: dobj
      call json%create_object(dobj, "dipole moment")
      call json%add(dobj, "vector", r%dipole)
      call json%add(dobj, "magnitude", norm2(r%dipole))
      call json%add(dobj, "units", "au")
      call json%add(root, dobj)
   end subroutine add_dipole

   subroutine add_polarizability(json, root, r)
      !! The static dipole polarizability, atomic units: the 3x3 tensor as rows, and the isotropic value (trace / 3).
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: pobj, rows
      integer :: i
      call json%create_object(pobj, "polarizability")
      call json%create_array(rows, "tensor")
      do i = 1, 3
         call json%add(rows, "", r%alpha(i, :))
      end do
      call json%add(pobj, rows)
      call json%add(pobj, "isotropic", (r%alpha(1, 1) + r%alpha(2, 2) + r%alpha(3, 3))/3.0_dp)
      call json%add(root, pobj)
   end subroutine add_polarizability

   subroutine add_spin_coupling(json, root, r)
      !! The indirect spin-spin couplings, with metalquicha's keys: the terms computed (the Fermi contact only), the
      !! isotope and g factor of every atom, and the two symmetric matrices, atoms in input order.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: cobj, list, item
      integer :: i
      call json%create_object(cobj, "spin_spin_coupling")
      call json%create_array(list, "terms")
      call json%add(list, "", "fermi_contact")
      call json%add(cobj, list)
      call json%create_array(list, "atoms")
      do i = 1, r%natm
         call json%create_object(item, "")
         call json%add(item, "atom", i)
         call json%add(item, "element", trim(app_element_symbol(r%z(i))))
         call json%add(item, "isotope", run_isotope_label(r, i))
         call json%add(item, "g_factor", r%g_factor(i))
         call json%add(list, item)
      end do
      call json%add(cobj, list)
      call json%create_array(list, "j_hz")
      do i = 1, r%natm
         call json%add(list, "", r%j_hz(:, i))
      end do
      call json%add(cobj, list)
      call json%create_array(list, "reduced_1e19_T2_per_J")
      do i = 1, r%natm
         call json%add(list, "", r%k_reduced(:, i))
      end do
      call json%add(cobj, list)
      call json%add(root, cobj)
   end subroutine add_spin_coupling

   subroutine add_nmr(json, root, r)
      !! The nuclear magnetic shieldings, ppm, in metalquicha's layout: per atom the invariants, the tensor and its
      !! diamagnetic and paramagnetic parts, rows the field direction and columns the nuclear moment's.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: obj, atoms, atom
      integer :: ia
      call json%create_object(obj, "nmr_shielding")
      call json%add(obj, "units", "ppm")
      call json%add(obj, "gauge", "giao")
      call json%create_array(atoms, "atoms")
      do ia = 1, size(r%nmr_isotropic)
         call json%create_object(atom, "")
         call json%add(atom, "atom", ia)
         call json%add(atom, "element", trim(app_element_symbol(r%z(ia))))
         call json%add(atom, "isotropic", r%nmr_isotropic(ia))
         call json%add(atom, "anisotropy", r%nmr_anisotropy(ia))
         call add_tensor(json, atom, "tensor", r%nmr_sigma(:, :, ia))
         call add_tensor(json, atom, "diamagnetic", r%nmr_dia(:, :, ia))
         call add_tensor(json, atom, "paramagnetic", r%nmr_para(:, :, ia))
         call json%add(atoms, atom)
      end do
      call json%add(obj, atoms)
      call json%add(root, obj)
   end subroutine add_nmr

   subroutine add_tensor(json, parent, name, tensor)
      !! A 3x3 tensor as an array of its rows.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tensor(3, 3)
      type(json_value), pointer :: rows
      integer :: i
      call json%create_array(rows, name)
      do i = 1, 3
         call json%add(rows, "", tensor(i, :))
      end do
      call json%add(parent, rows)
   end subroutine add_tensor

   subroutine add_ccsd(json, root, r)
      !! RI-CCSD(T): the correlation energies, and the totals only when the CCSD converged, so a script that reads a
      !! total cannot take the last iterate of a failed run for an energy ("ri-ccsd converged" says which it was).
      !! The keys are the labels of the summary rows. None has a parenthesis: json-fortran reads one in a key path
      !! as an array index.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      call json%add(root, "ri-ccsd converged", r%cc_converged)
      call json%add(root, "ri-ccsd iterations", int(r%cc_niter))
      call json%add(root, "ri-ccsd frozen core orbitals", int(r%cc_nfrozen))
      call json%add(root, "ri-ccsd active occupied", int(r%cc_nactive))
      call json%add(root, "ri-ccsd virtual orbitals", int(r%cc_nvirtual))
      call json%add(root, "ri-ccsd auxiliary functions", int(r%cc_naux))
      call json%add(root, "ri-mp2 correlation energy", real(r%cc_e_mp2, dp))
      call json%add(root, "ri-ccsd correlation energy", real(r%cc_e_ccsd, dp))
      call json%add(root, "ri-ccsd t1 diagnostic", real(r%cc_t1_diagnostic, dp))
      if (r%cc_has_triples) call json%add(root, "ri-ccsd triples correction", real(r%cc_e_t, dp))
      if (r%cc_open) call add_ccsd_open(json, root, r)
      if (r%cc_t_failed) call json%add(root, "ri-ccsd triples error", trim(r%cc_message))
      if (.not. r%cc_converged) return
      call json%add(root, "ri-ccsd total energy", real(r%etot + r%cc_e_ccsd, dp))
      if (r%cc_has_triples) call json%add(root, "ri-ccsd triples total energy", real(r%etot + r%cc_e_ccsd + r%cc_e_t, dp))
   end subroutine add_ccsd

   subroutine add_ccsd_open(json, root, r)
      !! The open-shell (unrestricted) RI-CCSD(T)'s own keys: the spaces of each spin (the keys above without a spin
      !! are the alpha ones) and the spin parts of the RI-MP2 and of the (T). Absent for a closed shell.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      call json%add(root, "ri-ccsd unrestricted", .true.)
      call json%add(root, "ri-ccsd active occupied alpha", int(r%cc_nactive_spin(1)))
      call json%add(root, "ri-ccsd active occupied beta", int(r%cc_nactive_spin(2)))
      call json%add(root, "ri-ccsd virtual orbitals alpha", int(r%cc_nvirtual_spin(1)))
      call json%add(root, "ri-ccsd virtual orbitals beta", int(r%cc_nvirtual_spin(2)))
      call json%add(root, "ri-mp2 alpha-alpha energy", real(r%cc_e_mp2_spin(1), dp))
      call json%add(root, "ri-mp2 beta-beta energy", real(r%cc_e_mp2_spin(2), dp))
      call json%add(root, "ri-mp2 alpha-beta energy", real(r%cc_e_mp2_spin(3), dp))
      if (.not. r%cc_has_triples) return
      call json%add(root, "ri-ccsd triples aaa", real(r%cc_e_t_spin(1), dp))
      call json%add(root, "ri-ccsd triples bbb", real(r%cc_e_t_spin(2), dp))
      call json%add(root, "ri-ccsd triples aab", real(r%cc_e_t_spin(3), dp))
      call json%add(root, "ri-ccsd triples abb", real(r%cc_e_t_spin(4), dp))
   end subroutine add_ccsd_open

   subroutine add_tddft(json, root, r)
      !! TDDFT/TDHF: the roots' excitation energies (Eh and eV), oscillator strengths, ||Y||^2 (zero for the TDA),
      !! transition dipoles, multiplicities (1 or 3; an open shell's roots have none) and dominant orbital pairs, and
      !! the target root's total energy,
      !! the one --grad and --opt differentiate, and `candidates open`, the Ritz pairs the missed-root check left
      !! open (0 when none). Arrays are per root, in ascending energy; the root numbers count from 1.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: rows, obj
      integer :: k
      call json%create_object(obj, "tddft")
      call json%add(obj, "approximation", merge("tda", "rpa", r%tddft_tda))
      call json%add(obj, "spin", r%tddft_spin)
      call json%add(obj, "roots", r%tddft_n)
      call json%add(obj, "candidates open", r%tddft_open)
      call json%add(obj, "target root", r%tddft_root)
      call json%add(obj, "target root total energy", real(r%tddft_etot, dp))
      if (len(r%func) > 0) call json%add(obj, "grid response", r%tddft_grid_response)
      call json%add(obj, "excitation energies", r%tddft_omega)
      call json%add(obj, "excitation energies ev", r%tddft_omega*HARTREE_TO_EV)
      if (all(r%tddft_spins > 0)) call json%add(obj, "multiplicities", r%tddft_spins)
      if (allocated(r%tddft_spin_square)) call json%add(obj, "spin squares", r%tddft_spin_square)
      call json%add(obj, "oscillator strengths", r%tddft_osc)
      call json%add(obj, "y norms", r%tddft_ynorm)
      call json%add(obj, "dominant hole", r%tddft_hole)
      call json%add(obj, "dominant particle", r%tddft_particle)
      if (any(r%tddft_hole_spin > 0)) then
         call json%add(obj, "dominant hole spin", r%tddft_hole_spin)
         call json%add(obj, "dominant particle spin", r%tddft_particle_spin)
      end if
      call json%add(obj, "dominant weight", r%tddft_weight)
      call json%create_array(rows, "transition dipoles")
      do k = 1, r%tddft_n
         call json%add(rows, "", r%tddft_dipole(:, k))
      end do
      call json%add(obj, rows)
      call json%add(root, obj)
   end subroutine add_tddft

   subroutine add_excited_states(json, root, r)
      !! The same roots under metalquicha's keys, "excited_states", one object per state, so that its plotting and
      !! validation scripts read a terco run unchanged. `transition_dipole` is in atomic units, as there.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: obj, states, entry
      real(dp) :: ground
      integer :: k

      ground = real(r%tddft_etot, dp) - r%tddft_omega(r%tddft_root)
      call json%create_object(obj, "excited_states")
      call json%add(obj, "n_states", r%tddft_n)
      if (allocated(r%tddft_spin_square)) then
         call json%add(obj, "method", "sf-tda")
         call json%add(obj, "spin", "spin-flip")
      else
         call json%add(obj, "method", merge("tda", "rpa", r%tddft_tda))
         call json%add(obj, "spin", r%tddft_spin)
      end if
      call json%create_array(states, "states")
      do k = 1, r%tddft_n
         call json%create_object(entry, "")
         call json%add(entry, "state", k)
         call json%add(entry, "spin", state_spin(r%tddft_spins(k)))
         call json%add(entry, "excitation_energy_hartree", r%tddft_omega(k))
         call json%add(entry, "excitation_energy_ev", r%tddft_omega(k)*HARTREE_TO_EV)
         call json%add(entry, "total_energy_hartree", ground + r%tddft_omega(k))
         if (allocated(r%tddft_spin_square)) then
            ! No dipole transition reaches a spin-flipped state, so metalquicha writes neither.
            call json%add(entry, "spin_square", r%tddft_spin_square(k))
         else
            call json%add(entry, "oscillator_strength", r%tddft_osc(k))
            call json%add(entry, "transition_dipole", r%tddft_dipole(:, k))
         end if
         call json%add(states, entry)
      end do
      call json%add(obj, states)
      call json%add(root, obj)
   end subroutine add_excited_states

   pure function state_spin(code) result(word)
      !! metalquicha's word for a root's spin, from trc_tddft_spins' code.
      integer, intent(in) :: code
      character(len=:), allocatable :: word
      select case (code)
      case (3)
         word = "triplet"
      case (-1)
         word = "unrestricted"
      case (-2)
         word = "spin-flip"
      case default
         word = "singlet"
      end select
   end function state_spin

   subroutine add_build(json, root)
      !! What this binary was built as, so a benchmark can tell a device
      !! build from a host one and an LMAX=2 build from an LMAX=3 one.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(json_value), pointer :: bobj
      call json%create_object(bobj, "build")
      call json%add(bobj, "device", BUILD_DEVICE == "yes")
      if (BUILD_DEVICE == "yes") call json%add(bobj, "gpu_arch", BUILD_GPU_ARCH)   ! a host build has none
      call json%add(bobj, "lmax", BUILD_LMAX)
      call json%add(bobj, "df_lmax", BUILD_DF_LMAX)
      call json%add(bobj, "df_lmax_aux", BUILD_DF_LMAX_AUX)
      call json%add(bobj, "cart_order", BUILD_CART_ORDER)
      call json%add(bobj, "mpi", BUILD_MPI == "yes")
      call json%add(bobj, "multicore", BUILD_MULTICORE == "yes")
      call json%add(bobj, "commit", BUILD_COMMIT)
      call json%add(bobj, "compiler", BUILD_COMPILER)
      call json%add(bobj, "compiler_version", BUILD_COMPILER_VERSION)
      call json%add(bobj, "build_type", BUILD_TYPE)
      call json%add(root, bobj)
   end subroutine add_build

   subroutine add_timings(json, root, r)
      !! The "timings" object, seconds (counts under keys starting "n_"):
      !! "total_wall" always; the library's stage times (trc_timing, each
      !! dotted name "group.key" or "group.sub.key" becomes nested objects,
      !! so a later method adds its own group without touching these); and
      !! "gradient": {"total"} with --grad. Not the library's stages for
      !! --opt, --hessian or --fukui: those run SCFs at other geometries or
      !! charges after the one the run is about, so the context's last SCF
      !! is not a timing of it.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: tobj, group, sub
      character(len=1, kind=c_char) :: buffer(KEY_LEN)
      character(len=KEY_LEN) :: key
      character(len=24) :: gname, sname
      real(c_double) :: value
      integer :: ientry, nc, p1, p2, nentries
      integer(c_int) :: rc, cnt
      logical :: in_group, in_sub

      call json%create_object(tobj, "timings")
      call json%add(tobj, "total_wall", r%wall%get_elapsed_time())
      if (.not. (r%opt .or. r%hessian .or. len(r%fukui) > 0)) then
         in_group = .false.
         in_sub = .false.
         gname = ""
         sname = ""
         rc = trc_timing_count(r%h, cnt)
         if (rc /= TRC_OK) call run_die(r, "trc_timing_count failed, status "//to_string(int(rc)))
         nentries = int(cnt)
         do ientry = 0, nentries - 1
            rc = trc_timing(r%h, int(ientry, c_int), buffer, int(KEY_LEN, c_int), value)
            if (rc /= TRC_OK) call run_die(r, "trc_timing("//to_string(ientry)//") failed, status "//to_string(int(rc)))
            nc = 0
            do while (nc < KEY_LEN)
               if (buffer(nc + 1) == c_null_char) exit
               nc = nc + 1
            end do
            key = ""
            do p1 = 1, nc
               key(p1:p1) = buffer(p1)
            end do
            ! group.key, or group.sub.key
            p1 = index(key, ".")
            p2 = p1 + index(key(p1 + 1:), ".")
            if (p2 == p1) p2 = 0
            if (.not. in_group .or. key(1:p1 - 1) /= gname) then
               if (in_group) call json%add(tobj, group)
               in_sub = .false.
               gname = key(1:p1 - 1)
               call json%create_object(group, trim(gname))
               in_group = .true.
            end if
            if (p2 > 0) then
               if (.not. in_sub .or. key(p1 + 1:p2 - 1) /= sname) then
                  if (in_sub) call json%add(group, sub)
                  sname = key(p1 + 1:p2 - 1)
                  call json%create_object(sub, trim(sname))
                  in_sub = .true.
               end if
               call add_value(json, sub, key(p2 + 1:nc), value)
            else
               if (in_sub) call json%add(group, sub)
               in_sub = .false.
               call add_value(json, group, key(p1 + 1:nc), value)
            end if
         end do
         if (in_sub) call json%add(group, sub)
         if (in_group) call json%add(tobj, group)
      end if
      if (r%grad .and. allocated(r%gradient)) then
         call json%create_object(group, "gradient")
         call json%add(group, "total", r%grad_timer%get_elapsed_time())
         call json%add(tobj, group)
      end if
      call json%add(root, tobj)

   end subroutine add_timings

   subroutine add_value(json, parent, name, v)
      !! One timing leaf: an integer when the key starts with "n_" (a count),
      !! else seconds.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      character(len=*), intent(in) :: name
      real(c_double), intent(in) :: v
      if (name(1:min(2, len(name))) == "n_") then
         call json%add(parent, name, nint(v))
      else
         call json%add(parent, name, real(v, dp))
      end if
   end subroutine add_value

   subroutine add_symmetry(json, root, r)
      !! The "symmetry" object, only when a symmetry request ran: groups, the
      !! symmetrisation residual, and for a group of more than one operation the
      !! frame, the geometry (Angstrom; the input symmetrised in the input frame
      !! for an on/auto request, else the standard frame the SCF ran on, which
      !! is also the frame of the gradient and the orbitals), the irreps with their
      !! SO dimensions and occupied orbitals, and each orbital's irrep.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: sobj, rows, occ
      integer :: ia, ir, s, m, nmo
      integer, allocatable :: cnt(:, :)
      character(len=:), allocatable :: key

      call json%create_object(sobj, "symmetry")
      call json%add(root, sobj)
      call json%add(sobj, "requested", r%symmetry)
      call json%add(sobj, "detected group", trim(r%sym_detected))
      call json%add(sobj, "group", trim(r%sym_used))
      call json%add(sobj, "residual", r%sym_residual)
      if (r%sym_active) then
         if (r%sym_input_frame) then
            call json%add(sobj, "frame", "input: the geometry (the input symmetrised in it) and the gradient of this "// &
                          "run are in your input frame; frame rotation and frame origin map it to the standard frame")
         else
            call json%add(sobj, "frame", "standard: the geometry, gradient and orbitals of this run are in it")
         end if
         call json%create_array(rows, "frame rotation")
         do ia = 1, 3
            call json%add(rows, "", r%sym_rot(ia, :))
         end do
         call json%add(sobj, rows)
         call json%add(sobj, "frame origin", r%sym_shift)
         call json%create_array(rows, "geometry")
         do ia = 1, r%natm
            call json%add(rows, "", r%geom_std(:, ia)/BOHR_PER_ANGSTROM)
         end do
         call json%add(sobj, rows)
         call json%create_array(rows, "irreps")
         do ir = 1, r%sym_nirrep
            call json%add(rows, "", trim(r%sym_irrep_names(ir)))
         end do
         call json%add(sobj, rows)
         if (allocated(r%sym_irrep_dim)) call json%add(sobj, "irrep dimensions", r%sym_irrep_dim)
         if (allocated(r%sym_mo_irrep)) then
            nmo = size(r%sym_occ, 1)
            allocate (cnt(r%sym_nirrep, r%nspin))
            do s = 1, r%nspin
               key = merge("orbital irreps     ", "beta orbital irreps", s == 1)
               call json%create_array(rows, trim(key))
               do m = 1, nmo
                  call json%add(rows, "", trim(r%sym_irrep_names(max(1, r%sym_mo_irrep(m, s)))))
               end do
               call json%add(sobj, rows)
               cnt(:, s) = sym_run_occupied_counts(r%sym_mo_irrep(1:nmo, s), r%sym_occ(:, s) > 0.0_dp, r%sym_nirrep)
            end do
            call json%create_object(occ, "occupied orbitals per irrep")
            do ir = 1, r%sym_nirrep
               if (r%nspin == 1) then
                  call json%add(occ, trim(r%sym_irrep_names(ir)), cnt(ir, 1))
               else
                  call json%add(occ, trim(r%sym_irrep_names(ir)), cnt(ir, :))
               end if
            end do
            call json%add(sobj, occ)
         end if
      end if
   end subroutine add_symmetry

   subroutine add_gradient(json, root, r)
      !! The analytic gradient as an array of [x, y, z] triples, one per atom
      !! in `r%gradient`'s own (and `trc_set_molecule`'s) atom order, plus the
      !! RMS and max per-atom norm `gradient_summary` also prints.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: rows
      integer :: ia
      call json%add(root, "gradient status", "validated: single rank (rank 0 alone on a multi-rank run)")
      ! Only the Kohn-Sham ground-state gradient has the switch: the RI-MP2/double-hybrid gradient always
      ! differentiates the grid, and the excited-state gradient has its own ("grid response" of the tddft block).
      if (len(r%func) > 0 .and. .not. r%rimp2 .and. .not. r%tddft) call json%add(root, "gradient grid response", &
                                                                                  r%grad_grid_response)
      ! Which energy it differentiates: with --rimp2 the SCF energy plus the
      ! two MP2 components above, not "total energy" (the SCF's own); a
      ! double hybrid's weights them by its PT2 fraction (its own total).
      if (r%dh) then
         call json%add(root, "gradient of", "double hybrid total: scf energy + pt2 fraction x mp2 correlation")
      else if (r%rimp2) then
         call json%add(root, "gradient of", "scf energy + mp2 correlation")
      else if (r%cc .and. r%cc_has_triples) then
         call json%add(root, "gradient of", "scf energy + ri-ccsd(t) correlation")
      else if (r%cc) then
         call json%add(root, "gradient of", "scf energy + ri-ccsd correlation")
      else if (r%tddft) then
         call json%add(root, "gradient of", "scf energy + excitation energy of tddft root "//to_string(r%tddft_root))
      else
         call json%add(root, "gradient of", "scf energy")
      end if
      call json%create_array(rows, "gradient")
      do ia = 1, r%natm
         call json%add(rows, "", r%gradient(:, ia))
      end do
      call json%add(root, rows)
      call json%add(root, "gradient rms", sqrt(sum(r%gradient**2)/real(3*r%natm, dp)))
      call json%add(root, "gradient max", sqrt(maxval(sum(r%gradient**2, dim=1))))
   end subroutine add_gradient

   subroutine add_charges(json, root, r)
      !! Each requested scheme's charges as an array, one per atom in
      !! `trc_set_molecule`'s atom order, plus its sum: Hirshfeld's and
      !! CHELPG's side by side when --charges names both.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      call json%add(root, "charges scheme", r%charges)
      if (allocated(r%hirshfeld_charges)) then
         call json%add(root, "hirshfeld charges", r%hirshfeld_charges)
         call json%add(root, "hirshfeld charges sum", sum(r%hirshfeld_charges))
      end if
      if (allocated(r%chelpg_charges)) then
         call json%add(root, "chelpg charges", r%chelpg_charges)
         call json%add(root, "chelpg charges sum", sum(r%chelpg_charges))
      end if
   end subroutine add_charges

   subroutine add_fukui(json, root, r)
      !! Fukui indices condensed with `r%fukui`'s charges (hirshfeld or
      !! chelpg), one array per index in
      !! `r%fukui_f_plus`'s own (and `trc_set_molecule`'s) atom order, plus
      !! each array's sum and the three states' own charges
      !! (N, N+1, N-1) they were differenced from.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: section
      call json%create_object(section, "fukui")
      call json%add(root, section)
      call json%add(section, "population scheme", r%fukui)
      call json%add(section, "f+", r%fukui_f_plus)
      call json%add(section, "f-", r%fukui_f_minus)
      call json%add(section, "f0", r%fukui_f_zero)
      call json%add(section, "f+ sum", sum(r%fukui_f_plus))
      call json%add(section, "f- sum", sum(r%fukui_f_minus))
      call json%add(section, "charges neutral (N)", r%fukui_q_n)
      call json%add(section, "charges anion (N+1)", r%fukui_q_np1)
      call json%add(section, "charges cation (N-1)", r%fukui_q_nm1)
   end subroutine add_fukui

   subroutine add_hessian(json, root, r)
      !!
      !! --hessian's JSON: three blocks, as asked for -- "hessian" (the
      !! matrix itself, its method and, for finite differences, the step), "frequencies"
      !! (trc_vibrational_analysis's own per-mode output) and
      !! "thermochemistry" (trc_thermo_result_t, trc_thermo.F90's own
      !! fields, nothing recomputed here). Row/column k = 3*(atom-1)+
      !! {x,y,z}, the same order `trc_hessian` and `trc_set_molecule` use.
      !!
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: hobj, hrows, fobj, tobj, tsub
      integer :: ia, ndof

      ndof = 3*r%natm

      call json%create_object(hobj, "hessian")
      call json%add(hobj, "method", r%hess_method)
      if (r%hess_method == "fd") call json%add(hobj, "step_bohr", r%hess_step)
      call json%create_array(hrows, "matrix")
      do ia = 1, ndof
         call json%add(hrows, "", r%hess(ia, :))
      end do
      call json%add(hobj, hrows)
      call json%add(root, hobj)

      call json%create_object(fobj, "frequencies")
      call json%add(fobj, "n_modes", size(r%freq_cm1))
      call json%add(fobj, "n_imaginary", r%thermo%n_imaginary)
      call json%add(fobj, "is_linear", r%is_linear)
      call json%add(fobj, "frequencies_cm1", r%freq_cm1)
      call json%add(fobj, "reduced_masses_amu", r%redmass_amu)
      call json%add(fobj, "force_constants_hartree_bohr2", r%force_const)
      call json%add(root, fobj)

      call json%create_object(tobj, "thermochemistry")
      call json%add(tobj, "temperature_K", r%thermo%temperature_k)
      call json%add(tobj, "pressure_atm", r%pressure_atm)
      call json%add(tobj, "symmetry_number", r%sym_number)
      call json%add(tobj, "spin_multiplicity", r%mult)
      call json%add(tobj, "masses", r%masses_kind)
      call json%add(tobj, "zero_point_energy_hartree", r%thermo%zpe_hartree)

      call json%create_object(tsub, "thermal_corrections_hartree")
      call json%add(tsub, "to_energy", r%thermo%delta_e_hartree)
      call json%add(tsub, "to_enthalpy", r%thermo%delta_h_hartree)
      call json%add(tsub, "to_gibbs", r%thermo%delta_g_hartree)
      call json%add(tobj, tsub)

      call json%create_object(tsub, "total_energies_hartree")
      call json%add(tsub, "electronic", r%thermo%e_elec_hartree)
      call json%add(tsub, "electronic_plus_zpe", r%thermo%e_zpe_hartree)
      call json%add(tsub, "electronic_plus_thermal_E", r%thermo%e_tot_hartree)
      call json%add(tsub, "electronic_plus_thermal_H", r%thermo%h_tot_hartree)
      call json%add(tsub, "electronic_plus_thermal_G", r%thermo%g_tot_hartree)
      call json%add(tobj, tsub)

      call json%create_object(tsub, "entropy_cal_mol_K")
      call json%add(tsub, "translational", r%thermo%s_trans_calmolk)
      call json%add(tsub, "rotational", r%thermo%s_rot_calmolk)
      call json%add(tsub, "vibrational", r%thermo%s_vib_calmolk)
      call json%add(tsub, "electronic", r%thermo%s_elec_calmolk)
      call json%add(tsub, "total", r%thermo%s_tot_calmolk)
      call json%add(tobj, tsub)

      call json%create_object(tsub, "heat_capacity_cal_mol_K")
      call json%add(tsub, "translational", r%thermo%cv_trans_calmolk)
      call json%add(tsub, "rotational", r%thermo%cv_rot_calmolk)
      call json%add(tsub, "vibrational", r%thermo%cv_vib_calmolk)
      call json%add(tsub, "electronic", r%thermo%cv_elec_calmolk)
      call json%add(tsub, "total", r%thermo%cv_tot_calmolk)
      call json%add(tobj, tsub)

      call json%add(root, tobj)
   end subroutine add_hessian

   subroutine add_vibrational_intensities(json, root, r)
      !! --ir and --raman: "vibrational_analysis", one entry per mode in the order of "frequencies". The object and its
      !! keys are metalquicha's, so that its spectrum scripts read this file as they read its own.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: vobj, rows
      integer :: i
      call json%create_object(vobj, "vibrational_analysis")
      call json%add(vobj, "n_modes", size(r%freq_cm1))
      call json%add(vobj, "frequencies_cm1", r%freq_cm1)
      call json%add(vobj, "ir_intensities_km_mol", r%ir_km_mol)
      if (allocated(r%raman_a4_amu)) then
         call json%add(vobj, "raman_activities_A4_amu", r%raman_a4_amu)
         call json%add(vobj, "raman_depolarization_ratios", r%raman_depol)
         call json%create_array(rows, "polarizability_bohr3")
         do i = 1, 3
            call json%add(rows, "", r%alpha(i, :))
         end do
         call json%add(vobj, rows)
      end if
      call json%add(root, vobj)
   end subroutine add_vibrational_intensities

   subroutine add_optimization(json, root, r)
      !!
      !! --opt's JSON block: converged, step/evaluation counts, the final
      !! energy and gradient, the coordinate system, the trajectory's
      !! per-step energies and the final geometry. The final geometry is in
      !! Angstrom, named accordingly so a reader never has to guess the unit
      !! the way it would from a bare "final_geometry".
      !!
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: oobj, rows, csub
      integer :: ia

      call json%create_object(oobj, "optimization")
      call json%add(oobj, "converged", r%opt_converged)
      call json%add(oobj, "steps", r%opt_steps)
      call json%add(oobj, "energy_evaluations", r%opt_evals)
      call json%add(oobj, "final_energy", real(r%etot_total, dp))
      call json%add(oobj, "final_gradient_max", r%opt_gmax)
      call json%add(oobj, "final_gradient_rms", r%opt_grms)
      call json%add(oobj, "gradient_tolerance", r%opt_gtol)
      call json%add(oobj, "coordinates", opt_coords_name(r%opt_coords_kind))
      call json%add(oobj, "guess", trim(r%opt_guess_arg))
      call json%add(oobj, "target", opt_target_name(r%opt_target_kind))
      if (r%opt_target_kind == 1) then
         call json%add(oobj, "saddle_method", opt_saddle_method_name(r%opt_saddle_method_kind))
      else
         call json%add(oobj, "algorithm", opt_algorithm_name(r%opt_algorithm_kind))
      end if
      call json%add(oobj, "connect", r%opt_connect)
      call json%add(oobj, "hessian_evaluations", r%opt_hess_evals)
      if (r%tddft) then
         call json%add(oobj, "tddft_state_changes", r%opt_state_changes)
         call json%add(oobj, "tddft_gap_warnings", r%opt_gap_warnings)
      end if
      if (allocated(r%opt_traj_energy)) then
         call json%add(oobj, "trajectory_energies", r%opt_traj_energy)
      end if
      if (allocated(r%opt_final_xyz)) then
         call json%create_array(rows, "final_geometry_angstrom")
         do ia = 1, r%natm
            call json%add(rows, "", r%opt_final_xyz(:, ia)/BOHR_PER_ANGSTROM)
         end do
         call json%add(oobj, rows)
      end if
      if (r%opt_connect) then
         ! Each sub-search's OWN convergence verdict and gradient, never
         ! another sub-search's -- the top-level converged/final_gradient_max
         ! above are the TS search's own (trc_dlfind_bridge's own override),
         ! but a reader who wants the two downhill minima's separately
         ! finds them here instead of having to infer them.
         call json%add(oobj, "ts_found", r%opt_have_ts)
         if (r%opt_have_ts) then
            call json%create_object(csub, "ts")
            call json%add(csub, "energy", r%opt_ts_energy)
            call json%add(csub, "converged", r%opt_ts_converged)
            call json%add(csub, "final_gradient_max", r%opt_ts_gmax)
            call json%add(oobj, csub)
         end if
         call json%add(oobj, "minimum_minus_found", r%opt_have_min_minus)
         if (r%opt_have_min_minus) then
            call json%create_object(csub, "minimum_minus")
            call json%add(csub, "energy", r%opt_min_minus_energy)
            call json%add(csub, "converged", r%opt_min_minus_converged)
            call json%add(csub, "final_gradient_max", r%opt_min_minus_gmax)
            call json%add(oobj, csub)
         end if
         call json%add(oobj, "minimum_plus_found", r%opt_have_min_plus)
         if (r%opt_have_min_plus) then
            call json%create_object(csub, "minimum_plus")
            call json%add(csub, "energy", r%opt_min_plus_energy)
            call json%add(csub, "converged", r%opt_min_plus_converged)
            call json%add(csub, "final_gradient_max", r%opt_min_plus_gmax)
            call json%add(oobj, csub)
         end if
      end if
      ! --opt-neb's own block: the image energies, the max-energy
      ! (climbing) image and whether the run converged, plus the
      ! per-image geometry so a JSON reader never has to go back to the
      ! multi-frame xyz for it.
      if (r%opt_neb_have) call add_neb(json, oobj, r)
      call json%add(root, oobj)
   end subroutine add_optimization

   subroutine add_neb(json, oobj, r)
      !!
      !! --opt-neb's own JSON block, nested under "optimization": image
      !! energies, the max-energy ("climbing") image's index and geometry, and
      !! whether this run converged by the SAME criterion the rest of --opt's
      !! JSON uses (the max Cartesian gradient component of the optimised
      !! images against --opt-gtol -- trc_dlfind_bridge's own result assembly
      !! excludes frozen endpoints from that test, see its own comment).
      !!
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: oobj
      type(run_t), intent(in) :: r
      type(json_value), pointer :: nobj, rows, geomrows
      integer :: k, ia

      call json%create_object(nobj, "neb")
      call json%add(nobj, "n_images", r%opt_neb_n_images)
      call json%add(nobj, "endpoints", trim(r%opt_neb_endpoints_arg))
      call json%add(nobj, "climbing_image_requested", r%opt_neb_climb)
      call json%add(nobj, "climbing_image_index", r%opt_neb_climb_image)
      call json%add(nobj, "climbing_image_energy", r%opt_neb_image_energy(r%opt_neb_climb_image))
      call json%add(nobj, "image_energies", r%opt_neb_image_energy)
      if (allocated(r%opt_neb_scf_iters)) call json%add(nobj, "scf_iterations_per_image", r%opt_neb_scf_iters)
      call json%create_array(rows, "climbing_image_geometry_angstrom")
      do ia = 1, r%natm
         call json%add(rows, "", r%opt_neb_image_xyz(:, ia, r%opt_neb_climb_image)/BOHR_PER_ANGSTROM)
      end do
      call json%add(nobj, rows)
      call json%create_array(geomrows, "path_geometries_angstrom")
      do k = 1, r%opt_neb_n_images
         block
            type(json_value), pointer :: framerows
            call json%create_array(framerows, "")
            do ia = 1, r%natm
               call json%add(framerows, "", r%opt_neb_image_xyz(:, ia, k)/BOHR_PER_ANGSTROM)
            end do
            call json%add(geomrows, framerows)
         end block
      end do
      call json%add(nobj, geomrows)
      call json%add(oobj, nobj)
   end subroutine add_neb

end submodule trc_run_json
