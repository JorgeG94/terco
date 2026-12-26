submodule (trc_run) trc_run_efp_energy
   !! The CLI side of the interaction energy of effective fragments (`--efp`, `--efp-*`) and its gradient (`--grad`): the
   !! options, the potentials, the calls into the library and the report (bodies of `trc_run`).
   use pic_strings, only: to_string
   use pic_types, only: int64
   use trc_constants, only: HARTREE_TO_KCALMOL
   use trc_efp_density, only: efp_charges_t
   use trc_efp_energy, only: trc_efp_energy_options_t, trc_efp_energy_compute
   use trc_efp_gradient, only: trc_efp_gradient_compute
   use trc_efp_quantum, only: trc_efp_quantum_options_t, trc_efp_quantum_energy_t, trc_efp_quantum_compute
   use trc_efp_quantum_pair, only: efp_quantum_pair_correlate, efp_quantum_pair_options_t
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_read, only: trc_efp_read_file
   use trc_efp_system, only: efp_system_assign
   use trc_app, only: app_resolve_basis
   use trc_run_input, only: run_input_first_outside
   implicit none

   ! An option as the user met it: the flag, and the TOML key that gives the same setting.
   character(len=*), parameter :: N_POTENTIALS = "--efp ([efp] potentials)"
   character(len=*), parameter :: N_DAMPING = "--efp-damping ([efp] damping)"
   character(len=*), parameter :: N_FITTING = "--efp-fitting-basis ([efp] fitting_basis)"
   character(len=*), parameter :: N_MEMORY = "--efp-memory ([efp] memory)"
   real(dp), parameter :: BYTES_PER_GIB = 1073741824.0_dp

contains

   module subroutine run_efp(r, xyz)
      type(run_t), intent(inout) :: r
      real(dp), intent(in) :: xyz(:, :)
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_energy_options_t) :: options
      type(trc_efp_energy_t) :: energy
      type(trc_efp_gradient_t) :: gradient
      type(mass_error_t) :: error
      character(len=:), allocatable :: files(:)
      integer, allocatable :: type_of(:)
      integer :: k

      call parse_options(r, options)
      options%timings = .not. r%cli%is_set("silent")
      call split_file_names(r, files)
      allocate (potentials(size(files)))
      do k = 1, size(files)
         call trc_efp_read_file(trim(files(k)), potentials(k), error)
         if (error%has_error()) call run_die(r, error%get_message())
      end do
      call efp_system_assign(potentials, r%z, xyz, type_of, error, options%best_fit)
      if (error%has_error()) call run_die(r, error%get_message())
      if (options%refined .or. r%cli%is_set("efp-quantum")) call warn_of_other_potentials(files)
      r%stage = "efp"
      if (r%cli%is_set("efp-quantum")) then
         call run_quantum(r, potentials, type_of, xyz, options, files)
         call run_quit(r, 0)
      end if
      if (r%cli%is_set("efp-density") .or. options%refined) then
         call density_energy(r, potentials, type_of, xyz, options, energy, error)
      else
         call trc_efp_energy_compute(potentials, type_of, xyz, energy, error, options)
      end if
      if (error%has_error()) call run_die(r, error%get_message())
      if (r%cli%is_set("grad")) then
         call trc_efp_gradient_compute(potentials, type_of, xyz, gradient, error, options)
         if (error%has_error()) call run_die(r, error%get_message())
      end if
      call report(files, type_of, energy, options%best_fit)
      if (allocated(gradient%shift)) call report_gradient(gradient)
      if (len(r%json) > 0) call run_write_efp_json(r, energy, gradient, files, type_of)
      call run_quit(r, 0)
   end subroutine run_efp

   subroutine density_energy(r, potentials, type_of, xyz, options, energy, error)
      !! --efp-density: EFP2 with the electrostatics of the molecules' PBE0 densities, from one SCF for each potential;
      !! --efp-refined: the refined energy, which takes the orbitals of the same SCF too
      type(run_t), intent(inout) :: r
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: xyz(:, :)
      type(trc_efp_energy_options_t), intent(in) :: options
      type(trc_efp_energy_t), intent(out) :: energy
      type(mass_error_t), intent(inout) :: error
      type(efp_quantum_pair_options_t) :: scf
      type(trc_efp_potential_t), allocatable :: corrected(:)
      type(efp_charges_t) :: charges

      call fitting_basis(r, scf%fitting_basis)
      scf%exchange = options%refined
      call efp_quantum_pair_correlate(potentials, scf, corrected, error, charges)
      if (error%has_error()) return
      call trc_efp_energy_compute(potentials, type_of, xyz, energy, error, options, charges)
   end subroutine density_energy

   subroutine fitting_basis(r, path)
      !! The file of --efp-fitting-basis or its default, --jkfit's
      type(run_t), intent(inout) :: r
      character(len=:), allocatable, intent(out) :: path
      character(len=:), allocatable :: name

      name = "def2-universal-jkfit"
      if (r%cli%is_set("efp-fitting-basis")) call r%cli%get("efp-fitting-basis", name, r%err)
      call run_check(r, N_FITTING)
      call app_resolve_basis(name, path, r%err)
      if (r%err%has_error()) call run_die(r, N_FITTING//": "//r%err%get_message())
   end subroutine fitting_basis

   subroutine warn_of_other_potentials(files)
      !! Say which potentials are not what the energies with fitted numbers were fitted with. The second line of a file of
      !! terco's says how its tensors were shifted, the fourth names the basis.
      character(len=*), intent(in) :: files(:)
      character(len=512) :: line(4)
      integer :: k, u, ios

      do k = 1, size(files)
         line = ""
         open (newunit=u, file=trim(files(k)), status="old", action="read", iostat=ios)
         if (ios /= 0) cycle
         read (u, "(a)", iostat=ios) line
         close (u)
         if (index(line(2), "SHIFT EXACT") > 0 .and. index(line(4), "BASIS SET=def2-tzvpd") > 0) cycle
         call global_logger%warning("terco: "//trim(files(k))//" was not made with --make-efp3 (def2-TZVPD, "// &
                                    "--make-efp-shift exact), for which this energy was fitted: expect larger errors")
      end do
   end subroutine warn_of_other_potentials

   subroutine run_quantum(r, potentials, type_of, xyz, shared, files)
      !! --efp-quantum: the close pairs from Hartree-Fock theory (`trc_efp_quantum`)
      type(run_t), intent(inout) :: r
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: xyz(:, :)
      type(trc_efp_energy_options_t), intent(in) :: shared
         !! The options both energies have
      character(len=*), intent(in) :: files(:)
      type(trc_efp_quantum_options_t) :: options
      type(trc_efp_quantum_energy_t) :: energy
      type(mass_error_t) :: error

      options%best_fit = shared%best_fit
      options%timings = shared%timings
      if (r%cli%is_set("efp-fitting-basis")) then
         call fitting_basis(r, options%pair%fitting_basis)
      end if
      call trc_efp_quantum_compute(potentials, type_of, xyz, energy, error, options)
      if (error%has_error()) call run_die(r, error%get_message())
      call report_quantum(files, type_of, energy)
      if (len(r%json) > 0) call run_write_efp_quantum_json(r, energy, files, type_of)
   end subroutine run_quantum

   subroutine report_quantum(files, type_of, energy)
      character(len=*), intent(in) :: files(:)
      integer, intent(in) :: type_of(:)
      type(trc_efp_quantum_energy_t), intent(in) :: energy
      character(len=*), parameter :: RULE = "   "//repeat("-", 62)
      integer :: k

      call global_logger%info("")
      call global_logger%info("   effective fragments: "//to_string(size(type_of))//", of which "// &
                              to_string(energy%close_pairs)//" pairs are close and treated by Hartree-Fock theory")
      do k = 1, size(files)
         call global_logger%info("     "//to_string(count(type_of == k))//" x "//trim(files(k)))
      end do
      call global_logger%info(RULE)
      call global_logger%info("   fragment interaction energy           Hartree         kcal/mol")
      call global_logger%info(RULE)
      call report_line("first order, frozen", energy%first_order)
      call report_line("relaxation", energy%relaxation)
      call report_line("far electrostatics", energy%far_electrostatics)
      call report_line("many-body induction", energy%many_body)
      call report_line("correlation, electrost.", energy%correlation)
      call report_line("dispersion", energy%dispersion)
      call report_line("  E6", energy%dispersion_e6)
      call report_line("  E8", energy%dispersion_e8)
      call global_logger%info(RULE)
      call report_line("total", energy%total)
      call global_logger%info(RULE)
   end subroutine report_quantum

   subroutine report_line(name, value)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: value
      character(len=100) :: buffer
      write (buffer, "(3x,a24,f24.12,f15.6)") name//repeat(" ", 24), value, value*HARTREE_TO_KCALMOL
      call global_logger%info(trim(buffer))
   end subroutine report_line

   subroutine parse_options(r, options)
      !! The options and what they cannot be combined with
      type(run_t), intent(inout) :: r
      type(trc_efp_energy_options_t), intent(out) :: options
      character(len=:), allocatable :: other
      real(dp) :: memory

      if (.not. r%cli%is_set("efp")) then
         call run_die(r, "the --efp-* options (the [efp] table) need --efp ([efp] potentials)")
      end if
      other = run_input_first_outside(r%cli, [character(len=16) :: "efp", "output"], also="grad")
      if (r%cli%is_set("save-scf")) other = "--save-scf"
      if (len(other) > 0) then
         call run_die(r, "--efp: "//other//" has no meaning here: the energy comes from the potentials alone, without an SCF", &
                      RUN_CODE_UNSUPPORTED)
      end if
      if (r%nranks > 1) call run_die(r, "--efp: the energy is not rank-split; run it on a single rank", RUN_CODE_UNSUPPORTED)
      if (r%cli%is_set("efp-quantum") .and. r%cli%is_set("grad")) then
         call run_die(r, "--efp-quantum: there is no gradient of this energy; leave out --grad or --efp-quantum", &
                      RUN_CODE_UNSUPPORTED)
      end if
      if (r%cli%is_set("efp-density") .and. r%cli%is_set("efp-quantum")) then
         call run_die(r, "--efp-density and --efp-quantum are two different energies: give one of them")
      end if
      if (r%cli%is_set("efp-density") .and. r%cli%is_set("grad")) then
         call run_die(r, "--efp-density: there is no gradient of this energy; leave out --grad or --efp-density", &
                      RUN_CODE_UNSUPPORTED)
      end if
      options%refined = r%cli%is_set("efp-refined")
      if (options%refined .and. (r%cli%is_set("efp-density") .or. r%cli%is_set("efp-quantum"))) then
         call run_die(r, "--efp-refined, --efp-density and --efp-quantum are different energies: give one of them")
      end if
      if (options%refined .and. r%cli%is_set("grad")) then
         call run_die(r, "--efp-refined: there is no gradient of this energy; leave out --grad or --efp-refined", &
                      RUN_CODE_UNSUPPORTED)
      end if
      if (r%cli%is_set("efp-fitting-basis") .and. .not. (r%cli%is_set("efp-quantum") .or. r%cli%is_set("efp-density") &
                                                         .or. options%refined)) then
         call run_die(r, N_FITTING//" needs --efp-refined, --efp-density or --efp-quantum")
      end if
      options%best_fit = r%cli%is_set("efp-fit")
      if (r%cli%is_set("efp-damping") .and. (r%cli%is_set("efp-quantum") .or. options%refined)) then
         call run_die(r, N_DAMPING//" is EFP2's: --efp-refined and --efp-quantum have a damping of their own")
      end if
      if (r%cli%is_set("efp-damping")) then
         call r%cli%get("efp-damping", options%induction%damping, r%err)
         call run_check(r, N_DAMPING)
         if (.not. (options%induction%damping >= 0.0_dp .and. options%induction%damping <= 2.0_dp)) then
            call run_die(r, N_DAMPING//" must be between 0 (none) and 2 per square Bohr")
         end if
      end if
      if (r%cli%is_set("efp-memory")) then
         call r%cli%get("efp-memory", memory, r%err)
         call run_check(r, N_MEMORY)
         if (.not. (memory > 0.0_dp .and. memory <= 1.0e6_dp)) call run_die(r, N_MEMORY//" must be positive and at most "// &
                                                                            "1e6 GiB")
         options%memory_bytes = max(1_int64, int(memory*BYTES_PER_GIB, int64))
      end if
   end subroutine parse_options

   subroutine split_file_names(r, files)
      !! The file names between the commas.
      !! Not `split`: nvfortran sees pic_tokenizer's here, through pic_cli and in spite of its `only`, and refuses a second
      !! declaration.
      type(run_t), intent(inout) :: r
      character(len=:), allocatable, intent(out) :: files(:)
      character(len=:), allocatable :: list
      integer :: n, k, first, comma

      call r%cli%get("efp", list, r%err)
      call run_check(r, N_POTENTIALS)
      n = 1
      do k = 1, len(list)
         if (list(k:k) == ",") n = n + 1
      end do
      allocate (character(len=max(1, len(list))) :: files(n))
      first = 1
      do k = 1, n
         comma = index(list(first:), ",")
         if (comma == 0) comma = len(list) - first + 2
         files(k) = adjustl(list(first:first + comma - 2))
         first = first + comma
         if (len_trim(files(k)) == 0) call run_die(r, N_POTENTIALS//" has an empty file name in '"//list//"'")
      end do
   end subroutine split_file_names

   subroutine report(files, type_of, energy, best_fit)
      character(len=*), intent(in) :: files(:)
      integer, intent(in) :: type_of(:)
      type(trc_efp_energy_t), intent(in) :: energy
      logical, intent(in) :: best_fit
      character(len=*), parameter :: RULE = "   "//repeat("-", 62)
      character(len=:), allocatable :: missing
      character(len=100) :: buffer
      integer :: k

      call global_logger%info("")
      call global_logger%info("   effective fragments: "//to_string(size(type_of)))
      do k = 1, size(files)
         call global_logger%info("     "//to_string(count(type_of == k))//" x "//trim(files(k)))
      end do
      write (buffer, "(a,es9.2,a)") "     largest misfit of a geometry onto its potential", energy%worst_misfit, " Bohr rms"
      call global_logger%info(trim(buffer))
      if (best_fit) then
         write (buffer, "(a,es9.2,a)") "     placed by best fit (--efp-fit), mean misfit    ", energy%mean_misfit, " Bohr rms"
         call global_logger%info(trim(buffer))
      end if
      if (energy%has_density) then
         call global_logger%info("     electrostatics of PBE0 densities, "//to_string(energy%density_pairs)// &
                                 " pair(s) beyond multipoles")
      end if
      call global_logger%info(RULE)
      buffer = "   EFP2 interaction energy               Hartree         kcal/mol"
      if (energy%is_refined) buffer = "   refined EFP energy                    Hartree         kcal/mol"
      call global_logger%info(trim(buffer))
      call global_logger%info(RULE)
      call line("electrostatics", energy%electrostatics, .true.)
      call line("polarization", energy%polarization, energy%has_polarization)
      call line("exchange repulsion", energy%exchange_repulsion, energy%has_repulsion)
      call line("dispersion", energy%dispersion, energy%has_e6)
      call line("  E6", energy%dispersion_e6, energy%has_e6)
      if (.not. energy%is_refined) call line("  E7", energy%dispersion_e7, energy%has_e7)
      call line("  E8", energy%dispersion_e8, energy%has_e8)
      call line("charge transfer", energy%charge_transfer, energy%has_transfer)
      call global_logger%info(RULE)
      call line("total", energy%total, .true.)
      call global_logger%info(RULE)

      missing = ""
      call note(energy%has_penetration, "charge penetration (SCREEN2)")
      call note(energy%has_polarization, "polarization (POLARIZABLE POINTS)")
      call note(energy%has_repulsion, "exchange repulsion (PROJECTION BASIS SET, PROJECTION WAVEFUNCTION, FOCK MATRIX "// &
                "ELEMENTS, LMO CENTROIDS)")
      call note(energy%has_e6, "dispersion (DYNAMIC POLARIZABLE POINTS and what exchange repulsion needs)")
      call note(energy%has_e7 .or. .not. energy%has_e6 .or. energy%is_refined, "E7 (DIPOLE-QUADRUPOLE DYNAMIC POLARIZABLE POINTS)")
      call note(energy%has_e8 .or. .not. energy%has_e6, "E8 (LMOQQPOL DYNAMIC POLARIZABLE POINTS)")
      call note(energy%has_transfer, "charge transfer (CTVEC, CTFOK)")
      if (len(missing) > 0) call global_logger%warning("terco: left out, because a potential has no data for it: "//missing)

   contains

      subroutine line(name, value, computed)
         character(len=*), intent(in) :: name
         real(dp), intent(in) :: value
         logical, intent(in) :: computed
         if (computed) then
            write (buffer, "(3x,a24,f24.12,f15.6)") name//repeat(" ", 24), value, value*HARTREE_TO_KCALMOL
         else
            write (buffer, "(3x,a24,a24)") name//repeat(" ", 24), "not computed"
         end if
         call global_logger%info(trim(buffer))
      end subroutine line

      subroutine note(have, what)
         logical, intent(in) :: have
         character(len=*), intent(in) :: what
         if (have) return
         if (len(missing) > 0) missing = missing//"; "
         missing = missing//what
      end subroutine note

   end subroutine report

   subroutine report_gradient(gradient)
      !! The total for each fragment; the terms are in the --json file
      type(trc_efp_gradient_t), intent(in) :: gradient
      character(len=*), parameter :: RULE = "   "//repeat("-", 100)
      character(len=120) :: buffer
      integer :: f

      call global_logger%info("")
      call global_logger%info("   gradient of the interaction energy: moving each rigid fragment, and turning it about the "// &
                              "mean of its nuclei")
      call global_logger%info(RULE)
      write (buffer, "(3x,a10,a45,a45)") "fragment", "dE/dx, dE/dy, dE/dz (Hartree/Bohr)", "about x, y, z (Hartree/radian)"
      call global_logger%info(trim(buffer))
      call global_logger%info(RULE)
      do f = 1, size(gradient%shift, 3)
         write (buffer, "(3x,i10,6f15.9)") f, sum(gradient%shift(:, :, f), dim=2), sum(gradient%turn(:, :, f), dim=2)
         call global_logger%info(trim(buffer))
      end do
      call global_logger%info(RULE)
   end subroutine report_gradient

end submodule trc_run_efp_energy
