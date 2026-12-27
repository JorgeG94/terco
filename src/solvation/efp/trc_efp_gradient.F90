module trc_efp_gradient
   !! The gradient of the EFP2 interaction energy with respect to moving each rigid fragment.
   !!
   !! A fragment has six coordinates. `shift` is dE/dX, `turn` is dE/dw for a right-handed turn v -> v + w x v about
   !! `origin`, the axes fixed in space. Both are derivatives: the force and the torque are minus these. The terms are kept
   !! apart, in the order of the `EFP_GRAD_` constants. The method is metalquicha's (mqc_czt_efp_gradient, MIT).
   !!
   !! It is the gradient of what `trc_efp_energy_compute` returns for the same options: the same terms are left out, and the
   !! same pairs. The close pairs are computed in blocks, as there.
   !!
   !! A trajectory asks for the energy and the gradient of one set of fragments again and again: `trc_efp_gradient_at` takes
   !! a system that is already on the device and gives both from one set of induced dipoles and orbital matrices.
   use pic_types, only: dp
   use pic_logger, only: logger => global_logger, performance_level
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_efp_energy, only: trc_efp_energy_t, trc_efp_energy_options_t, efp_energy_choose_block, efp_energy_describe, &
                             efp_energy_dispersion, efp_energy_finish
   use trc_efp_integrals, only: efp_pair_block_t, efp_integrals_close_pairs, efp_integrals_own_pairs, WANT_LMO, &
                                WANT_TRANSFER, WANT_SELF
   use trc_efp_multipole, only: efp_multipole_electrostatics, efp_multipole_field, efp_multipole_induction, &
                                efp_induction_t
   use trc_efp_multipole_grad, only: efp_multipole_grad_electrostatics, efp_multipole_grad_polarization
   use trc_efp_pair, only: efp_pair_dispersion, efp_pair_overlap_terms, efp_pair_transfer, N_TERM
   use trc_efp_pair_grad, only: efp_pair_grad_dispersion, efp_pair_grad_overlap, efp_pair_grad_transfer
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_slopes, only: efp_pair_slopes_t, N_FEEL
   use trc_efp_system, only: trc_efp_system_t, trc_efp_system_build, FR_CENTRE
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_step_table, only: step_table_t
   implicit none
   private

   public :: trc_efp_gradient_t
   public :: trc_efp_gradient_compute
   public :: trc_efp_gradient_at

   integer, parameter, public :: EFP_GRAD_ELECTROSTATICS = 1, EFP_GRAD_POLARIZATION = 2, EFP_GRAD_REPULSION = 3, &
                                 EFP_GRAD_DISPERSION = 4, EFP_GRAD_TRANSFER = 5, N_EFP_GRAD = 5

   type :: trc_efp_gradient_t
      real(dp), allocatable :: shift(:, :, :)
         !! (3, N_EFP_GRAD, fragments), Hartree/Bohr
      real(dp), allocatable :: turn(:, :, :)
         !! (3, N_EFP_GRAD, fragments), Hartree/radian
      real(dp), allocatable :: origin(:, :)
         !! (3, fragments) Bohr, the mean of each fragment's nuclei
      integer :: close_pairs = 0
      integer :: blocks = 0
         !! Blocks the close pairs were computed in
   end type trc_efp_gradient_t

   integer, parameter :: ST_ELECTRO = 1, ST_POLAR = 2, ST_DISPERSION = 3, ST_CLOSE = 4, ST_PLAN = 5, ST_MATRICES = 6, &
                         ST_WEIGHTS = 7, ST_BACK = 8, ST_OVERLAP = 9, ST_POTENTIAL = 10, ST_COLLECT = 11, ST_ENERGY = 12, &
                         ST_PLACE = 13
   integer, parameter :: N_STEP = 13
   character(len=*), parameter :: STEP_NAMES(N_STEP) = [character(len=22) :: "electrostatics", "polarization", &
                                                        "dispersion", "close pairs", "block layout", "orbital matrices", &
                                                        "weights", "weights to functions", "overlap slopes", &
                                                        "potential slopes", "sum over pairs", "energies", "placement"]

contains

   subroutine trc_efp_gradient_compute(potentials, type_of, coordinates, gradient, error, options)
      !! The arguments of `trc_efp_energy_compute`
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: coordinates(:, :)
      type(trc_efp_gradient_t), intent(out) :: gradient
      type(error_t), intent(inout) :: error
      type(trc_efp_energy_options_t), intent(in), optional :: options

      type(trc_efp_energy_options_t) :: opts
      type(trc_efp_system_t) :: system
      type(trc_linalg_t) :: lp
      type(timer_type) :: clock

      if (error%has_error()) return
      if (present(options)) opts = options
      call lp%init(1)
      call clock%start()
      call trc_efp_system_build(potentials, type_of, coordinates, system, error, opts%best_fit)
      call lp%sync()
      call clock%stop()
      if (.not. error%has_error()) then
         call trc_efp_gradient_at(system, lp, opts, gradient, error, placement=clock%get_elapsed_time())
      end if
      call system%release()
      call lp%release()
   end subroutine trc_efp_gradient_compute

   subroutine trc_efp_gradient_at(system, lp, opts, gradient, error, energy, placement)
      !! The gradient of a placed system, and the energy it is the gradient of
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(trc_efp_energy_options_t), intent(in) :: opts
         !! `refined` has no gradient and is an error
      type(trc_efp_gradient_t), intent(out) :: gradient
      type(error_t), intent(inout) :: error
      type(trc_efp_energy_t), intent(out), optional :: energy
         !! What `trc_efp_energy_compute` gives without charges
      real(dp), intent(in), optional :: placement
         !! Seconds the placement took, for the step table

      type(step_table_t) :: steps
      type(timer_type) :: whole, clock
      real(dp), allocatable :: feel(:, :, :)
      real(dp) :: seconds
      integer :: f, n, first, last, level

      if (error%has_error()) return
      if (opts%refined) then
         call error%set(ERROR_VALIDATION, "fragment interaction: the refined energy has no gradient")
         return
      end if
      call whole%start()
      call steps%init("efp gradient", STEP_NAMES)
      n = system%n_fragments
      allocate (gradient%origin(3, n), feel(N_FEEL, n, N_EFP_GRAD))
      feel = 0.0_dp
      do f = 1, n
         first = system%fragment(FR_CENTRE, f) + 1
         last = system%n_centres
         if (f < n) last = system%fragment(FR_CENTRE, f + 1)
         gradient%origin(:, f) = sum(system%centre(:, first:last), dim=2)/real(last - first + 1, dp)
      end do
      if (present(energy)) call efp_energy_describe(system, energy)
      if (n > 1) then
         call steps%step_on(lp, ST_ELECTRO, clock)
         call efp_multipole_grad_electrostatics(system, gradient%origin, feel(:, :, EFP_GRAD_ELECTROSTATICS))
         call steps%step_off(lp, ST_ELECTRO, clock)
         if (present(energy)) then
            call steps%step_on(lp, ST_ENERGY, clock)
            energy%electrostatics = efp_multipole_electrostatics(system)
            call steps%step_off(lp, ST_ENERGY, clock)
         end if
         call steps%step_on(lp, ST_POLAR, clock)
         call polarization(system, lp, opts, gradient%origin, feel(:, :, EFP_GRAD_POLARIZATION), error, energy)
         call steps%step_off(lp, ST_POLAR, clock)
         if (.not. error%has_error()) call pair_terms(system, lp, opts, steps, gradient, feel, error, energy)
      end if
      if (present(energy)) then
         energy%close_pairs = gradient%close_pairs
         energy%blocks = gradient%blocks
         call efp_energy_finish(energy, error)
      end if
      ! Two points in one place
      if (.not. error%has_error()) then
         if (.not. all(abs(feel) < huge(1.0_dp))) then
            call error%set(ERROR_VALIDATION, "fragment interaction: the gradient is not a number; two fragments may be in "// &
                           "the same place")
         end if
      end if
      if (error%has_error()) return
      allocate (gradient%shift(3, N_EFP_GRAD, n), gradient%turn(3, N_EFP_GRAD, n))
      do f = 1, n
         gradient%shift(:, :, f) = feel(1:3, f, :)
         gradient%turn(:, :, f) = feel(4:6, f, :)
      end do
      call logger%configuration(level=level)
      if (opts%timings .and. level >= performance_level) then
         call logger%performance("  efp gradient: "//to_string(n)//" fragments, "//to_string(gradient%close_pairs)// &
                                 " close pairs in "//to_string(gradient%blocks)//" block(s)")
         seconds = whole%get_elapsed_time()
         if (present(placement)) then
            call steps%add_time(ST_PLACE, placement)
            seconds = seconds + placement
         end if
         call steps%report(seconds, 0, 1)
      end if
   end subroutine trc_efp_gradient_at

   subroutine polarization(system, lp, opts, origin, feel, error, energy)
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(trc_efp_energy_options_t), intent(in) :: opts
      real(dp), intent(in), contiguous :: origin(:, :)
      real(dp), intent(inout) :: feel(:, :)
      type(error_t), intent(inout) :: error
      type(trc_efp_energy_t), intent(inout), optional :: energy
      type(efp_induction_t) :: second
      real(dp), allocatable :: field(:, :), mu(:, :), nu(:, :)
      real(dp) :: first, other
      integer :: iterations

      if (.not. system%has_static) return
      allocate (field(3, system%n_lmo), mu(3, system%n_lmo), nu(3, system%n_lmo))
      !$acc enter data create(field, mu, nu)
      call efp_multipole_field(system, opts%induction%damping, field)
      call efp_multipole_induction(system, lp, opts%induction, field, mu, first, iterations, error)
      if (present(energy)) then
         energy%polarization = first
         energy%induction_iterations = iterations
      end if
      if (.not. error%has_error()) then
         second = opts%induction
         second%transposed = .true.
         call efp_multipole_induction(system, lp, second, field, nu, other, iterations, error)
      end if
      if (.not. error%has_error()) then
         call efp_multipole_grad_polarization(system, opts%induction%damping, mu, nu, origin, feel)
      end if
      !$acc exit data delete(field, mu, nu)
   end subroutine polarization

   subroutine pair_terms(system, lp, opts, steps, gradient, feel, error, energy)
      !! The dispersion of all pairs, then the close pairs block by block: `pair_terms` of `trc_efp_energy`
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(trc_efp_energy_options_t), intent(in) :: opts
      type(step_table_t), intent(inout) :: steps
      type(trc_efp_gradient_t), intent(inout) :: gradient
      real(dp), intent(inout) :: feel(:, :, :)
         !! (N_FEEL, fragments, N_EFP_GRAD)
      type(error_t), intent(inout) :: error
      type(trc_efp_energy_t), intent(inout), optional :: energy
      type(efp_pair_block_t) :: block, own
      type(efp_pair_slopes_t) :: slopes
      type(timer_type) :: clock
      integer, allocatable :: pairs(:, :), own_pairs(:, :), own_group(:)
      real(dp) :: terms(N_TERM), part(N_TERM)
      real(dp) :: transfer
      integer :: want, first, last
      logical :: has_dispersion

      if (.not. system%has_overlap .and. .not. system%has_transfer) return
      has_dispersion = system%has_dispersion .and. system%has_overlap
      terms = 0.0_dp
      if (has_dispersion) then
         call steps%step_on(lp, ST_DISPERSION, clock)
         call efp_pair_grad_dispersion(system, gradient%origin, feel(:, :, EFP_GRAD_DISPERSION))
         call steps%step_off(lp, ST_DISPERSION, clock)
         if (present(energy)) then
            call steps%step_on(lp, ST_ENERGY, clock)
            call efp_pair_dispersion(system, terms)
            ! For a return without close pairs
            call efp_energy_dispersion(terms, energy)
            call steps%step_off(lp, ST_ENERGY, clock)
         end if
      end if
      call steps%step_on(lp, ST_CLOSE, clock)
      call efp_integrals_close_pairs(system, opts%overlap_cut, pairs, error)
      call steps%step_off(lp, ST_CLOSE, clock)
      if (error%has_error()) return
      gradient%close_pairs = size(pairs, 2)
      if (gradient%close_pairs == 0) return
      want = 0
      if (system%has_overlap) want = want + WANT_LMO
      if (system%has_transfer) then
         want = want + WANT_TRANSFER
         call steps%step_on(lp, ST_MATRICES, clock)
         call efp_integrals_own_pairs(system, own_pairs, own_group)
         call own%plan(system, own_pairs, WANT_SELF, error)
         if (.not. error%has_error()) then
            call own%overlaps(system)
            call own%to_orbitals(system)
         end if
         call steps%step_off(lp, ST_MATRICES, clock)
      end if

      last = 0
      do while (last < size(pairs, 2) .and. .not. error%has_error())
         first = last + 1
         call efp_energy_choose_block(system, pairs, want, .true., opts%memory_bytes, first, last, error)
         if (error%has_error()) exit
         gradient%blocks = gradient%blocks + 1
         call steps%step_on(lp, ST_PLAN, clock)
         call block%plan(system, pairs(:, first:last), want, error)
         if (.not. error%has_error()) call slopes%plan(system, block, want)
         call steps%step_off(lp, ST_PLAN, clock)
         if (error%has_error()) exit
         call steps%step_on(lp, ST_MATRICES, clock)
         call block%overlaps(system)
         call block%potentials(system)
         call block%to_orbitals(system)
         call steps%step_off(lp, ST_MATRICES, clock)
         if (present(energy)) then
            call steps%step_on(lp, ST_ENERGY, clock)
            if (system%has_overlap) then
               call efp_pair_overlap_terms(system, block, has_dispersion, part)
               terms = terms + part
            end if
            if (system%has_transfer) then
               call efp_pair_transfer(system, block, own, own_group, transfer)
               energy%charge_transfer = energy%charge_transfer + transfer
            end if
            call steps%step_off(lp, ST_ENERGY, clock)
         end if
         call steps%step_on(lp, ST_WEIGHTS, clock)
         if (system%has_overlap) call efp_pair_grad_overlap(system, block, has_dispersion, gradient%origin, slopes)
         if (system%has_transfer) call efp_pair_grad_transfer(system, block, own, own_group, slopes)
         call steps%step_off(lp, ST_WEIGHTS, clock)
         call steps%step_on(lp, ST_BACK, clock)
         call slopes%back_transform(system, block)
         call steps%step_off(lp, ST_BACK, clock)
         call steps%step_on(lp, ST_OVERLAP, clock)
         call slopes%overlaps(system, block, gradient%origin)
         call steps%step_off(lp, ST_OVERLAP, clock)
         call steps%step_on(lp, ST_POTENTIAL, clock)
         call slopes%potentials(system, block, gradient%origin)
         call steps%step_off(lp, ST_POTENTIAL, clock)
         call steps%step_on(lp, ST_COLLECT, clock)
         call slopes%collect(block%pair, gradient%origin, feel(:, :, EFP_GRAD_REPULSION:EFP_GRAD_TRANSFER))
         call steps%step_off(lp, ST_COLLECT, clock)
         ! Freed before the next block asks how much memory there is
         call slopes%release()
         call block%release()
      end do
      call slopes%release()
      call block%release()
      call own%release()
      if (present(energy)) call efp_energy_dispersion(terms, energy)
   end subroutine pair_terms

end module trc_efp_gradient
