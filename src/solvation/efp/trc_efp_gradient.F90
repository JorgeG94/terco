module trc_efp_gradient
   !! The gradient of the EFP2 interaction energy with respect to moving each rigid fragment.
   !!
   !! A fragment has six coordinates. `shift` is dE/dX, `turn` is dE/dw for a right-handed turn v -> v + w x v about
   !! `origin`, the axes fixed in space. Both are derivatives: the force and the torque are minus these. The terms are kept
   !! apart, in the order of the `EFP_GRAD_` constants. The method is metalquicha's (mqc_czt_efp_gradient, MIT).
   use pic_types, only: dp
   use trc_efp_energy, only: trc_efp_energy_options_t
   use trc_efp_multipole, only: efp_multipole_field, efp_multipole_induction, efp_induction_t
   use trc_efp_multipole_grad, only: efp_multipole_grad_electrostatics, efp_multipole_grad_polarization, N_FEEL
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_system, only: trc_efp_system_t, trc_efp_system_build, FR_CENTRE
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   implicit none
   private

   public :: trc_efp_gradient_t
   public :: trc_efp_gradient_compute

   integer, parameter, public :: EFP_GRAD_ELECTROSTATICS = 1, EFP_GRAD_POLARIZATION = 2, N_EFP_GRAD = 2

   type :: trc_efp_gradient_t
      real(dp), allocatable :: shift(:, :, :)
         !! (3, N_EFP_GRAD, fragments), Hartree/Bohr
      real(dp), allocatable :: turn(:, :, :)
         !! (3, N_EFP_GRAD, fragments), Hartree/radian
      real(dp), allocatable :: origin(:, :)
         !! (3, fragments) Bohr, the mean of each fragment's nuclei
   end type trc_efp_gradient_t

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
      real(dp), allocatable :: feel(:, :, :)
      integer :: f, n, first, atoms

      if (error%has_error()) return
      if (present(options)) opts = options
      call lp%init(1)
      call trc_efp_system_build(potentials, type_of, coordinates, system, error, opts%best_fit)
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
            call efp_multipole_grad_electrostatics(system, gradient%origin, feel(:, :, EFP_GRAD_ELECTROSTATICS))
            call polarization(system, lp, opts, gradient%origin, feel(:, :, EFP_GRAD_POLARIZATION), error)
         end if
      end if
      if (.not. error%has_error()) then
         allocate (gradient%shift(3, N_EFP_GRAD, n), gradient%turn(3, N_EFP_GRAD, n))
         do f = 1, n
            gradient%shift(:, :, f) = feel(1:3, f, :)
            gradient%turn(:, :, f) = feel(4:6, f, :)
         end do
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

end module trc_efp_gradient
