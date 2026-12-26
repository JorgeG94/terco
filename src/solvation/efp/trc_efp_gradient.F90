module trc_efp_gradient
   !! The gradient of the EFP2 interaction energy with respect to moving each rigid fragment.
   !!
   !! A fragment has six coordinates. `shift` is dE/dX, `turn` is dE/dw for a right-handed turn v -> v + w x v about
   !! `origin`, the axes fixed in space. Both are derivatives: the force and the torque are minus these. The terms are kept
   !! apart, in the order of the `EFP_GRAD_` constants. The method is metalquicha's (mqc_czt_efp_gradient, MIT).
   !!
   !! It is the gradient of what `trc_efp_energy_compute` returns for the same options: the same terms are left out, and the
   !! same pairs. The close pairs are computed in blocks, as there.
   use pic_types, only: dp
   use pic_logger, only: logger => global_logger, performance_level
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_efp_energy, only: trc_efp_energy_options_t, efp_energy_choose_block
   use trc_efp_integrals, only: efp_pair_block_t, efp_integrals_close_pairs, efp_integrals_own_pairs, WANT_LMO, &
                                WANT_TRANSFER, WANT_SELF
   use trc_efp_multipole, only: efp_multipole_field, efp_multipole_induction, efp_induction_t
   use trc_efp_multipole_grad, only: efp_multipole_grad_electrostatics, efp_multipole_grad_polarization
   use trc_efp_pair_grad, only: efp_pair_grad_dispersion, efp_pair_grad_overlap, efp_pair_grad_transfer
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_slopes, only: efp_pair_slopes_t, N_FEEL
   use trc_efp_system, only: trc_efp_system_t, trc_efp_system_build, FR_CENTRE
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use dbg_trace, only: trr, tri, trl
   use trc_step_table, only: step_table_t
   implicit none
   private

   public :: trc_efp_gradient_t
   public :: trc_efp_gradient_compute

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

   integer, parameter :: ST_PLACE = 1, ST_ELECTRO = 2, ST_POLAR = 3, ST_DISPERSION = 4, ST_CLOSE = 5, ST_PLAN = 6, &
                         ST_MATRICES = 7, ST_WEIGHTS = 8, ST_BACK = 9, ST_OVERLAP = 10, ST_POTENTIAL = 11, ST_COLLECT = 12
   integer, parameter :: N_STEP = 12
   character(len=*), parameter :: STEP_NAMES(N_STEP) = [character(len=22) :: "placement", "electrostatics", "polarization", &
                                                        "dispersion", "close pairs", "block layout", "orbital matrices", &
                                                        "weights", "weights to functions", "overlap slopes", &
                                                        "potential slopes", "sum over pairs"]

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
      type(step_table_t) :: steps
      type(timer_type) :: whole, clock
      real(dp), allocatable :: feel(:, :, :)
      integer :: f, n, first, atoms, level

      if (error%has_error()) return
      if (present(options)) opts = options
      call whole%start()
      call steps%init("efp gradient", STEP_NAMES)
      call lp%init(1)
      call steps%step_on(lp, ST_PLACE, clock)
      call trc_efp_system_build(potentials, type_of, coordinates, system, error, opts%best_fit)
      call steps%step_off(lp, ST_PLACE, clock)
      if (.not. error%has_error()) then
         n = system%n_fragments
         allocate (gradient%origin(3, n), feel(N_FEEL, n, N_EFP_GRAD))
         feel = 0.0_dp
         do f = 1, n
            first = system%fragment(FR_CENTRE, f)
            atoms = potentials(type_of(f))%n_atoms
            gradient%origin(:, f) = sum(system%centre(:, first + 1:first + atoms), dim=2)/real(atoms, dp)
         end do
         if (n > 1) then
            call steps%step_on(lp, ST_ELECTRO, clock)
            call efp_multipole_grad_electrostatics(system, gradient%origin, feel(:, :, EFP_GRAD_ELECTROSTATICS))
            call steps%step_off(lp, ST_ELECTRO, clock)
            call steps%step_on(lp, ST_POLAR, clock)
            call polarization(system, lp, opts, gradient%origin, feel(:, :, EFP_GRAD_POLARIZATION), error)
            call steps%step_off(lp, ST_POLAR, clock)
            if (.not. error%has_error()) call pair_terms(system, lp, opts, steps, gradient, feel, error)
         end if
      end if
      ! Two points in one place
      if (.not. error%has_error()) then
         if (.not. all(abs(feel) < huge(1.0_dp))) then
            call error%set(ERROR_VALIDATION, "fragment interaction: the gradient is not a number; two fragments may be in "// &
                           "the same place")
         end if
      end if
      if (.not. error%has_error()) then
         allocate (gradient%shift(3, N_EFP_GRAD, n), gradient%turn(3, N_EFP_GRAD, n))
         do f = 1, n
            gradient%shift(:, :, f) = feel(1:3, f, :)
            gradient%turn(:, :, f) = feel(4:6, f, :)
         end do
         call logger%configuration(level=level)
         if (opts%timings .and. level >= performance_level) then
            call logger%performance("  efp gradient: "//to_string(n)//" fragments, "//to_string(gradient%close_pairs)// &
                                    " close pairs in "//to_string(gradient%blocks)//" block(s)")
            call steps%report(whole%get_elapsed_time(), 0, 1)
         end if
      end if
      call system%release()
      call lp%release()
   end subroutine trc_efp_gradient_compute

   subroutine polarization(system, lp, opts, origin, feel, error)
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(trc_efp_energy_options_t), intent(in) :: opts
      real(dp), intent(in), contiguous :: origin(:, :)
      real(dp), intent(inout) :: feel(:, :)
      type(error_t), intent(inout) :: error
      type(efp_induction_t) :: second
      real(dp), allocatable :: field(:, :), mu(:, :), nu(:, :)
      real(dp) :: energy
      integer :: iterations

      if (.not. system%has_static) return
      allocate (field(3, system%n_lmo), mu(3, system%n_lmo), nu(3, system%n_lmo))
      !$acc enter data create(field, mu, nu)
      call efp_multipole_field(system, opts%induction%damping, field)
      call efp_multipole_induction(system, lp, opts%induction, field, mu, energy, iterations, error)
      if (.not. error%has_error()) then
         second = opts%induction
         second%transposed = .true.
         call efp_multipole_induction(system, lp, second, field, nu, energy, iterations, error)
      end if
      if (.not. error%has_error()) then
         call efp_multipole_grad_polarization(system, opts%induction%damping, mu, nu, origin, feel)
      end if
      !$acc exit data delete(field, mu, nu)
   end subroutine polarization

   subroutine pair_terms(system, lp, opts, steps, gradient, feel, error)
      !! The dispersion of all pairs, then the close pairs block by block: `pair_terms` of `trc_efp_energy`
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(trc_efp_energy_options_t), intent(in) :: opts
      type(step_table_t), intent(inout) :: steps
      type(trc_efp_gradient_t), intent(inout) :: gradient
      real(dp), intent(inout) :: feel(:, :, :)
         !! (N_FEEL, fragments, N_EFP_GRAD)
      type(error_t), intent(inout) :: error
      type(efp_pair_block_t) :: block, own
      type(efp_pair_slopes_t) :: slopes
      type(timer_type) :: clock
      integer, allocatable :: pairs(:, :), own_pairs(:, :), own_group(:)
      integer :: want, first, last
      logical :: has_dispersion

      if (.not. system%has_overlap .and. .not. system%has_transfer) return
      has_dispersion = system%has_dispersion .and. system%has_overlap
      if (has_dispersion) then
         call steps%step_on(lp, ST_DISPERSION, clock)
         call efp_pair_grad_dispersion(system, gradient%origin, feel(:, :, EFP_GRAD_DISPERSION))
         call steps%step_off(lp, ST_DISPERSION, clock)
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
         write (0, '(a)') 'DBG call'
         call tri('system.fragment', size(system%fragment, kind=8), system%fragment)
         call tri('system.type_row', size(system%type_row, kind=8), system%type_row)
         call trl('system.orbital_at', size(system%orbital_at, kind=8), system%orbital_at)
         call trr('system.points', size(system%points, kind=8), system%points)
         call tri('system.point_owner', size(system%point_owner, kind=8), system%point_owner)
         call tri('system.lmo_owner', size(system%lmo_owner, kind=8), system%lmo_owner)
         call trr('system.lmo', size(system%lmo, kind=8), system%lmo)
         call trr('system.dynamic', size(system%dynamic, kind=8), system%dynamic)
         call trr('system.orbitals', size(system%orbitals, kind=8), system%orbitals)
         call trr('system.centre', size(system%centre, kind=8), system%centre)
         call tri('system.shell', size(system%shell, kind=8), system%shell)
         call trr('system.shell_e', size(system%shell_e, kind=8), system%shell_e)
         call trr('system.shell_c', size(system%shell_c, kind=8), system%shell_c)
         call trr('system.fock', size(system%fock, kind=8), system%fock)
         call trr('system.energy', size(system%energy, kind=8), system%energy)
         call tri('block.pair', size(block%pair, kind=8), block%pair)
         call tri('block.pair_group', size(block%pair_group, kind=8), block%pair_group)
         call trl('block.group', size(block%group, kind=8), block%group)
         call trl('block.job', size(block%job, kind=8), block%job)
         call trl('block.transform', size(block%transform, kind=8), block%transform)
         call trr('block.mo', size(block%mo, kind=8), block%mo)
         call trr('own.mo', size(own%mo, kind=8), own%mo)
         call trl('slopes.layout', size(slopes%layout, kind=8), slopes%layout)
         call trl('slopes.job', size(slopes%job, kind=8), slopes%job)
         call trl('slopes.back', size(slopes%back, kind=8), slopes%back)
         call tri('hermite', size(slopes%hermite, kind=8), slopes%hermite)
         call tri('power', size(slopes%power, kind=8), slopes%power)
         write (0, '(a,3es24.15)') 'DBG origin', gradient%origin
         call steps%step_off(lp, ST_MATRICES, clock)
         call steps%step_on(lp, ST_WEIGHTS, clock)
         if (system%has_overlap) call efp_pair_grad_overlap(system, block, has_dispersion, gradient%origin, slopes)
         if (system%has_transfer) call efp_pair_grad_transfer(system, block, own, own_group, slopes)
         call steps%step_off(lp, ST_WEIGHTS, clock)
         call steps%step_on(lp, ST_BACK, clock)
         call slopes%back_transform(system, block)
         call steps%step_off(lp, ST_BACK, clock)
         call steps%step_on(lp, ST_OVERLAP, clock)
         call trr('slopes.weight', size(slopes%weight, kind=8), slopes%weight)
         call trr('slopes.density', size(slopes%density, kind=8), slopes%density)
         write (0, '(a,6es24.15)') 'DBG feel0', slopes%feel
         call slopes%overlaps(system, block, gradient%origin)
         write (0, '(a,6es24.15)') 'DBG feel1', slopes%feel
         call steps%step_off(lp, ST_OVERLAP, clock)
         call steps%step_on(lp, ST_POTENTIAL, clock)
         call slopes%potentials(system, block, gradient%origin)
         call steps%step_off(lp, ST_POTENTIAL, clock)
         call steps%step_on(lp, ST_COLLECT, clock)
         call slopes%collect(block%pair, gradient%origin, feel(:, :, EFP_GRAD_REPULSION:EFP_GRAD_TRANSFER))
         write (0, '(a,6es24.15)') 'DBG total', feel(:, :, EFP_GRAD_REPULSION:EFP_GRAD_TRANSFER)
         call steps%step_off(lp, ST_COLLECT, clock)
         ! Freed before the next block asks how much memory there is
         call slopes%release()
         call block%release()
      end do
      call slopes%release()
      call block%release()
      call own%release()
   end subroutine pair_terms

end module trc_efp_gradient
