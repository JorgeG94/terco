module trc_efp_energy
   !! The EFP2 interaction energy of a set of rigid fragments:
   !!
   !!     E = electrostatics + polarisation + exchange repulsion + dispersion (E6 + E7 + E8) + charge transfer
   !!
   !! The first two are computed for the whole system, the polarisation because the induced dipoles are solved together. The
   !! others are sums over fragment pairs. The method is metalquicha's (mqc_czt_efp_energy, MIT), checked term by term.
   !!
   !! **Missing data.** A term that some potential lacks the data for is left out, for all fragments, and
   !! `trc_efp_energy_t%has_` says so.
   !!
   !! **Electrostatics from densities.** Given `efp_charges_t` (`efp_quantum_pair_correlate` makes it), the electrostatic
   !! energy is that of the fragments' charge densities, fitted with Gaussians (`trc_efp_density`): the potentials'
   !! multipoles and their SCREEN2 exponents are not used in it. Fragments too far apart to overlap interact by the
   !! multipoles of the same densities, which cost less: at the default `density_cut` that changes the energy of 64 waters by
   !! 0.001 of 95 kcal/mol. Still only sums over pairs, with no SCF of a pair.
   !!
   !! Mean absolute errors against CCSD(T), kcal/mol, in def2-TZVPD with an induction damping of 0.6, from SCREEN2 and
   !! from densities: 0.86 and 0.61 for 20 S22 dimers, 0.67 and 0.55 for 59 of S66 (hydrogen-bonded 0.70 and 0.71,
   !! dispersion-bound 0.53 and 0.49, mixed 0.81 and 0.38). Of hydrogen bonds of 1.75 Angstrom, 16 dimers, it is 1.50 and
   !! 1.68, nearly all too strong: with the electrostatics right the error is that of the other terms.
   !!
   !! **Memory.** The orbital matrices of the close pairs take the most, 0.6 MB for two waters with 83 functions each. They
   !! are made in blocks of pairs that fit a share of the free device memory (`memory_bytes` sets the size by hand).
   use pic_types, only: dp, int64
   use pic_logger, only: logger => global_logger, performance_level
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_device_memory, only: device_memory_free_bytes
   use trc_efp_density, only: efp_charges_t, efp_density_system_t, efp_density_place, efp_density_energies
   use trc_efp_integrals, only: efp_pair_block_t, efp_integrals_close_pairs, efp_integrals_pair_words, &
                                efp_integrals_own_pairs, WANT_LMO, WANT_TRANSFER, WANT_SELF
   use trc_efp_multipole, only: efp_multipole_electrostatics, efp_multipole_pairs, efp_multipole_field, &
                                efp_multipole_induction, efp_induction_t
   use trc_efp_pair, only: efp_pair_dispersion, efp_pair_overlap_terms, efp_pair_transfer, E_REPULSION, E_DISP6, E_DISP7, &
                           E_DISP8, N_TERM
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_slopes, only: efp_slopes_pair_words
   use trc_efp_system, only: trc_efp_system_t, trc_efp_system_build, FR_TYPE
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_step_table, only: step_table_t
   implicit none
   private

   public :: trc_efp_energy_t, trc_efp_energy_options_t
   public :: trc_efp_energy_compute
   public :: efp_energy_choose_block

   type :: trc_efp_energy_options_t
      type(efp_induction_t) :: induction
         !! No damping by default, as metalquicha; GAMESS uses 0.6 in clusters
      real(dp) :: overlap_cut = 1.0e-6_dp
         !! A fragment pair whose orbitals cannot overlap by more has no exchange repulsion, charge transfer or damping. The
         !! energy left out is of second order in it: under 1e-12 a pair, water in cc-pVDZ and 6-311++G(3df,3pd).
      real(dp) :: density_cut = 1.0e-6_dp
         !! With `efp_charges_t`: a pair whose orbitals cannot overlap by more has the energy of its multipoles
      logical :: best_fit = .false.
         !! Put each potential where it fits a distorted fragment best, instead of refusing one that is not its potential's
         !! geometry. The energy is that of the placed potentials.
      integer(int64) :: memory_bytes = 0_int64
         !! Device memory for one block of close pairs; zero takes a share of what is free
      logical :: timings = .true.
         !! Print the step table when the logger shows performance lines
   end type trc_efp_energy_options_t

   type :: trc_efp_energy_t
      !! Hartree
      real(dp) :: electrostatics = 0.0_dp
      real(dp) :: polarization = 0.0_dp
      real(dp) :: exchange_repulsion = 0.0_dp
      real(dp) :: dispersion = 0.0_dp
         !! The sum of the next three
      real(dp) :: dispersion_e6 = 0.0_dp, dispersion_e7 = 0.0_dp, dispersion_e8 = 0.0_dp
      real(dp) :: charge_transfer = 0.0_dp
      real(dp) :: total = 0.0_dp
      logical :: has_penetration = .false., has_polarization = .false., has_repulsion = .false., has_e6 = .false., &
                 has_e7 = .false., has_e8 = .false., has_transfer = .false.
         !! The terms the potentials have data for
      logical :: has_density = .false.
         !! The electrostatics are those of charge densities
      integer :: induction_iterations = 0
      integer :: close_pairs = 0
      integer :: density_pairs = 0
         !! Pairs whose electrostatic energy is that of their densities, not of multipoles
      integer :: blocks = 0
         !! Blocks the close pairs were computed in
      real(dp) :: worst_misfit = 0.0_dp
         !! Bohr rms, the worst fit of a potential's atoms onto a fragment's
      real(dp) :: mean_misfit = 0.0_dp
   end type trc_efp_energy_t

   integer, parameter :: ST_PLACE = 1, ST_ELECTRO = 2, ST_FIELD = 3, ST_INDUCTION = 4, ST_DISPERSION = 5, ST_CLOSE = 6, &
                         ST_PLAN = 7, ST_OVERLAP = 8, ST_POTENTIAL = 9, ST_ORBITALS = 10, ST_REPULSION = 11, ST_TRANSFER = 12
   integer, parameter :: N_STEP = 12
   character(len=*), parameter :: STEP_NAMES(N_STEP) = [character(len=22) :: "placement", "electrostatics", "static field", &
                                                        "induced dipoles", "dispersion", "close pairs", "block layout", &
                                                        "overlap, kinetic", "multipole potential", "to orbitals", &
                                                        "repulsion, damping", "charge transfer"]

contains

   subroutine trc_efp_energy_compute(potentials, type_of, coordinates, energy, error, options, charges)
      !! Fragment f is `potentials(type_of(f))`; `coordinates`, (3, atoms) in Bohr, has the atoms of the fragments one after
      !! another. Each fragment must be its potential's own geometry, moved rigidly, unless
      !! `options%best_fit`.
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: coordinates(:, :)
      type(trc_efp_energy_t), intent(out) :: energy
      type(error_t), intent(inout) :: error
      type(trc_efp_energy_options_t), intent(in), optional :: options
      type(efp_charges_t), intent(in), optional :: charges
         !! Take the electrostatics from these. In the order of `potentials`

      type(trc_efp_energy_options_t) :: opts
      type(trc_efp_system_t) :: system
      type(trc_linalg_t) :: lp
      type(step_table_t) :: steps
      type(timer_type) :: whole, clock
      integer :: level

      if (error%has_error()) return
      if (present(options)) opts = options
      call whole%start()
      call steps%init("efp", STEP_NAMES)
      call lp%init(1)
      call steps%step_on(lp, ST_PLACE, clock)
      call trc_efp_system_build(potentials, type_of, coordinates, system, error, opts%best_fit)
      call steps%step_off(lp, ST_PLACE, clock)
      if (.not. error%has_error()) then
         energy%worst_misfit = system%worst_misfit
         energy%mean_misfit = system%mean_misfit
         energy%has_density = present(charges)
         energy%has_penetration = system%has_screen .or. energy%has_density
         energy%has_polarization = system%has_static
         energy%has_repulsion = system%has_overlap
         energy%has_e6 = system%has_dispersion .and. system%has_overlap
         energy%has_e7 = energy%has_e6 .and. system%has_dipquad
         energy%has_e8 = energy%has_e6 .and. system%has_quadquad
         energy%has_transfer = system%has_transfer
      end if
      if (.not. error%has_error() .and. system%n_fragments > 1) then
         call steps%step_on(lp, ST_ELECTRO, clock)
         if (present(charges)) then
            call density_electrostatics(system, charges, type_of, coordinates, opts, energy, error)
         else
            energy%electrostatics = efp_multipole_electrostatics(system)
         end if
         call steps%step_off(lp, ST_ELECTRO, clock)
         if (.not. error%has_error()) call polarization(system, lp, opts, steps, energy, error)
         if (.not. error%has_error()) call pair_terms(system, lp, opts, steps, energy, error)
      end if
      energy%dispersion = energy%dispersion_e6 + energy%dispersion_e7 + energy%dispersion_e8
      energy%total = energy%electrostatics + energy%polarization + energy%exchange_repulsion + energy%dispersion + &
                     energy%charge_transfer
      ! Two points in one place
      if (.not. error%has_error() .and. .not. abs(energy%total) < huge(1.0_dp)) then
         call error%set(ERROR_VALIDATION, "fragment interaction: the energy is not a number; two fragments may be in the "// &
                        "same place")
      end if
      call logger%configuration(level=level)
      if (opts%timings .and. level >= performance_level .and. .not. error%has_error()) then
         call logger%performance("  efp: "//to_string(system%n_fragments)//" fragments, "//to_string(system%n_points)// &
                                 " multipole points, "//to_string(system%n_lmo)//" localised orbitals, "// &
                                 to_string(energy%close_pairs)//" close pairs in "//to_string(energy%blocks)//" block(s)")
         call steps%report(whole%get_elapsed_time(), 0, 1)
      end if
      call system%release()
      call lp%release()
   end subroutine trc_efp_energy_compute

   subroutine density_electrostatics(system, charges, type_of, coordinates, opts, energy, error)
      !! The multipoles of all pairs, with those of the overlapping pairs taken off again and their densities in their place
      type(trc_efp_system_t), intent(in) :: system
      type(efp_charges_t), intent(in) :: charges
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: coordinates(:, :)
      type(trc_efp_energy_options_t), intent(in) :: opts
      type(trc_efp_energy_t), intent(inout) :: energy
      type(error_t), intent(inout) :: error
      type(trc_efp_system_t) :: multipoles
      type(efp_density_system_t) :: placed
      integer, allocatable :: pairs(:, :)
      real(dp), allocatable :: pair(:)

      if (.not. system%has_overlap) then
         call error%set(ERROR_VALIDATION, "fragment interaction: the electrostatics of densities need the orbitals of every "// &
                        "potential")
         return
      end if
      call efp_integrals_close_pairs(system, opts%density_cut, pairs, error)
      if (error%has_error()) return
      energy%density_pairs = size(pairs, 2)
      call trc_efp_system_build(charges%potentials, type_of, coordinates, multipoles, error, opts%best_fit)
      if (.not. error%has_error()) then
         multipoles%has_screen = .false.
         energy%electrostatics = efp_multipole_electrostatics(multipoles) - efp_multipole_pairs(multipoles, pairs)
      end if
      call multipoles%release()
      call efp_density_place(charges%densities, type_of, coordinates, placed, error, opts%best_fit)
      if (.not. error%has_error()) then
         allocate (pair(size(pairs, 2)))
         call efp_density_energies(placed, pairs, pair)
         energy%electrostatics = energy%electrostatics + sum(pair)
      end if
      call placed%release()
   end subroutine density_electrostatics

   subroutine polarization(system, lp, opts, steps, energy, error)
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(trc_efp_energy_options_t), intent(in) :: opts
      type(step_table_t), intent(inout) :: steps
      type(trc_efp_energy_t), intent(inout) :: energy
      type(error_t), intent(inout) :: error
      real(dp), allocatable :: field(:, :), dipole(:, :)
      type(timer_type) :: clock

      if (.not. system%has_static) return
      allocate (field(3, system%n_lmo), dipole(3, system%n_lmo))
      !$acc enter data create(field, dipole)
      call steps%step_on(lp, ST_FIELD, clock)
      call efp_multipole_field(system, opts%induction%damping, field)
      call steps%step_off(lp, ST_FIELD, clock)
      call steps%step_on(lp, ST_INDUCTION, clock)
      call efp_multipole_induction(system, lp, opts%induction, field, dipole, energy%polarization, &
                                   energy%induction_iterations, error)
      call steps%step_off(lp, ST_INDUCTION, clock)
      !$acc exit data delete(field, dipole)
   end subroutine polarization

   subroutine pair_terms(system, lp, opts, steps, energy, error)
      !! The dispersion of all pairs, then the close pairs block by block
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(trc_efp_energy_options_t), intent(in) :: opts
      type(step_table_t), intent(inout) :: steps
      type(trc_efp_energy_t), intent(inout) :: energy
      type(error_t), intent(inout) :: error

      type(efp_pair_block_t) :: block, own
      type(timer_type) :: clock
      integer, allocatable :: pairs(:, :), own_group(:)
      real(dp) :: transfer
      real(dp) :: terms(N_TERM), part(N_TERM)
      integer :: want, first, last

      if (.not. system%has_overlap .and. .not. system%has_transfer) return
      terms = 0.0_dp
      if (energy%has_e6) then
         call steps%step_on(lp, ST_DISPERSION, clock)
         call efp_pair_dispersion(system, terms)
         call steps%step_off(lp, ST_DISPERSION, clock)
      end if
      call steps%step_on(lp, ST_CLOSE, clock)
      call efp_integrals_close_pairs(system, opts%overlap_cut, pairs, error)
      call steps%step_off(lp, ST_CLOSE, clock)
      if (error%has_error()) return
      energy%close_pairs = size(pairs, 2)
      want = 0
      if (system%has_overlap) want = want + WANT_LMO
      if (system%has_transfer) want = want + WANT_TRANSFER

      if (system%has_transfer .and. size(pairs, 2) > 0) call own_kinetic(system, lp, steps, own, own_group, error)
      last = 0
      do while (last < size(pairs, 2) .and. .not. error%has_error())
         first = last + 1
         call efp_energy_choose_block(system, pairs, want, .false., opts%memory_bytes, first, last, error)
         if (error%has_error()) exit
         energy%blocks = energy%blocks + 1
         call steps%step_on(lp, ST_PLAN, clock)
         call block%plan(system, pairs(:, first:last), want, error)
         call steps%step_off(lp, ST_PLAN, clock)
         if (error%has_error()) exit
         call orbital_matrices(system, lp, steps, block)
         if (system%has_overlap) then
            call steps%step_on(lp, ST_REPULSION, clock)
            call efp_pair_overlap_terms(system, block, energy%has_e6, part)
            call steps%step_off(lp, ST_REPULSION, clock)
            terms = terms + part
         end if
         if (system%has_transfer) then
            call steps%step_on(lp, ST_TRANSFER, clock)
            call efp_pair_transfer(system, block, own, own_group, transfer)
            call steps%step_off(lp, ST_TRANSFER, clock)
            energy%charge_transfer = energy%charge_transfer + transfer
         end if
      end do
      call block%release()
      call own%release()
      energy%exchange_repulsion = terms(E_REPULSION)
      energy%dispersion_e6 = terms(E_DISP6)
      ! With a tensor missing in one potential, the pairs of the others still have a value here.
      if (energy%has_e7) energy%dispersion_e7 = terms(E_DISP7)
      if (energy%has_e8) energy%dispersion_e8 = terms(E_DISP8)
   end subroutine pair_terms

   subroutine orbital_matrices(system, lp, steps, block)
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(step_table_t), intent(inout) :: steps
      type(efp_pair_block_t), intent(inout) :: block
      type(timer_type) :: clock
      call steps%step_on(lp, ST_OVERLAP, clock)
      call block%overlaps(system)
      call steps%step_off(lp, ST_OVERLAP, clock)
      call steps%step_on(lp, ST_POTENTIAL, clock)
      call block%potentials(system)
      call steps%step_off(lp, ST_POTENTIAL, clock)
      call steps%step_on(lp, ST_ORBITALS, clock)
      call block%to_orbitals(system)
      call steps%step_off(lp, ST_ORBITALS, clock)
   end subroutine orbital_matrices

   subroutine own_kinetic(system, lp, steps, own, own_group, error)
      !! The kinetic energy between a potential's own orbitals
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(step_table_t), intent(inout) :: steps
      type(efp_pair_block_t), intent(inout) :: own
      integer, allocatable, intent(out) :: own_group(:)
      type(error_t), intent(inout) :: error
      integer, allocatable :: pairs(:, :)
      call efp_integrals_own_pairs(system, pairs, own_group)
      call own%plan(system, pairs, WANT_SELF, error)
      if (.not. error%has_error()) call orbital_matrices(system, lp, steps, own)
   end subroutine own_kinetic

   subroutine efp_energy_choose_block(system, pairs, want, gradient, limit, first, last, error)
      !! The pairs `first` to `last` that fit the memory. A block needs one pair at least.
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: want
      logical, intent(in) :: gradient
         !! Make room for the weights of the gradient too
      integer, intent(in) :: pairs(:, :)
      integer(int64), intent(in) :: limit
      integer, intent(in) :: first
      integer, intent(out) :: last
      type(error_t), intent(inout) :: error
      real(dp), parameter :: SHARE = 0.7_dp
         !! Of the free device memory
      integer(int64), parameter :: UNKNOWN = 1000000000_int64
         !! Bytes, when the free memory is not known (a host build)
      integer(int64), parameter :: ELEMENTS = 1000000000_int64
         !! In one block at most: the launches have fewer tasks than it has elements, and their index is a default integer
      integer(int64) :: room, words, n
      integer :: k
      logical :: alike

      room = limit
      if (room <= 0) then
         n = device_memory_free_bytes()
         room = UNKNOWN
         if (n >= 0) room = int(SHARE*real(n, dp), int64)
      end if
      words = 0
      last = first - 1
      n = 0
      do k = first, size(pairs, 2)
         alike = k > first
         if (alike) alike = all(system%fragment(FR_TYPE, pairs(:, k)) == system%fragment(FR_TYPE, pairs(:, k - 1)))
         if (.not. alike) then
            n = efp_integrals_pair_words(system, pairs(:, k), want)
            if (gradient) n = n + efp_slopes_pair_words(system, pairs(:, k), want)
         end if
         words = words + n
         if (8*words > room .or. (words > ELEMENTS .and. k > first)) exit
         last = k
      end do
      if (last < first) then
         call error%set(ERROR_VALIDATION, "fragment interaction: the orbital matrices of one fragment pair need "// &
                        to_string(8*n/1048576 + 1)//" MiB of device memory, and "//to_string(room/1048576)// &
                        " MiB are allowed: use smaller fragments or projection bases")
      end if
   end subroutine efp_energy_choose_block

end module trc_efp_energy
