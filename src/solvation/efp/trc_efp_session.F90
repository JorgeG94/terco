module trc_efp_session
   !! The EFP2 energy and gradient of one set of fragments, at one geometry after another.
   !!
   !! Potentials are added, fragments named, and then `run` is called for every geometry. The potentials and the placed
   !! arrays stay on the device from the first `run` until something else than the positions changes, or `release`: a step
   !! of a trajectory sends a rotation, a shift and the nuclei of each fragment and gets the gradient back.
   !!
   !! No step depends on the one before it: the same positions give the same numbers whatever was computed in between, so
   !! that a trajectory can be restarted.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_efp_energy, only: trc_efp_energy_t, trc_efp_energy_options_t, trc_efp_energy_at
   use trc_efp_gradient, only: trc_efp_gradient_t, trc_efp_gradient_at
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_read, only: trc_efp_read_file
   use trc_efp_system, only: trc_efp_system_t, trc_efp_system_prepare, trc_efp_system_move
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   implicit none
   private

   public :: trc_efp_session_t

   type :: trc_efp_session_t
      type(trc_efp_potential_t), allocatable :: potentials(:)
      integer, allocatable :: type_of(:)
         !! Of each fragment, its place in `potentials`
      type(trc_efp_energy_options_t), private :: options
      type(trc_efp_system_t), private :: system
      type(trc_linalg_t), private :: lp
      type(trc_efp_energy_t) :: energy
      type(trc_efp_gradient_t) :: gradient
      logical :: timings = .true.
         !! Print the step table of every `run`, when the logger shows performance lines
      logical :: has_energy = .false., has_gradient = .false.
         !! Of the last `run`
   contains
      procedure :: add_potential => session_add_potential
      procedure :: set_fragments => session_set_fragments
      procedure :: set_options => session_set_options
      procedure :: run => session_run
      procedure :: release => session_release
      procedure, private :: drop => session_drop
   end type trc_efp_session_t

contains

   subroutine session_drop(this)
      !! Free the device arrays and forget the results; the potentials, fragments and options stay
      class(trc_efp_session_t), intent(inout) :: this

      if (this%system%mapped) then
         call this%system%release()
         call this%lp%release()
      end if
      this%has_energy = .false.
      this%has_gradient = .false.
   end subroutine session_drop

   subroutine session_release(this)
      class(trc_efp_session_t), intent(inout) :: this

      call this%drop()
      if (allocated(this%potentials)) deallocate (this%potentials)
      if (allocated(this%type_of)) deallocate (this%type_of)
   end subroutine session_release

   subroutine session_add_potential(this, path, error)
      !! Read a potential file. It is the last of `potentials`; the fragments have to be named again.
      class(trc_efp_session_t), intent(inout) :: this
      character(len=*), intent(in) :: path
      type(error_t), intent(inout) :: error
      type(trc_efp_potential_t), allocatable :: longer(:)
      type(trc_efp_potential_t) :: potential
      integer :: n, k

      call trc_efp_read_file(path, potential, error)
      if (error%has_error()) return
      call this%drop()
      if (allocated(this%type_of)) deallocate (this%type_of)
      n = 0
      if (allocated(this%potentials)) n = size(this%potentials)
      allocate (longer(n + 1))
      do k = 1, n
         longer(k) = this%potentials(k)
      end do
      longer(n + 1) = potential
      call move_alloc(longer, this%potentials)
   end subroutine session_add_potential

   subroutine session_set_fragments(this, type_of, error)
      !! Fragment f is `potentials(type_of(f))`
      class(trc_efp_session_t), intent(inout) :: this
      integer, intent(in) :: type_of(:)
      type(error_t), intent(inout) :: error
      integer :: n, f

      n = 0
      if (allocated(this%potentials)) n = size(this%potentials)
      if (size(type_of) < 1) then
         call error%set(ERROR_VALIDATION, "fragment interaction: no fragments")
         return
      end if
      do f = 1, size(type_of)
         if (type_of(f) >= 1 .and. type_of(f) <= n) cycle
         call error%set(ERROR_VALIDATION, "fragment interaction: fragment "//to_string(f)//" names potential "// &
                        to_string(type_of(f))//", and "//to_string(n)//" are loaded")
         return
      end do
      call this%drop()
      this%type_of = type_of
   end subroutine session_set_fragments

   subroutine session_set_options(this, options)
      class(trc_efp_session_t), intent(inout) :: this
      type(trc_efp_energy_options_t), intent(in) :: options

      call this%drop()
      this%options = options
   end subroutine session_set_options

   subroutine session_run(this, coordinates, want_gradient, error)
      !! The energy, and with `want_gradient` the gradient, of the fragments at `coordinates`
      class(trc_efp_session_t), intent(inout) :: this
      real(dp), intent(in) :: coordinates(:, :)
         !! (3, atoms), Bohr: the atoms of the fragments one after another, each in its potential's order
      logical, intent(in) :: want_gradient
      type(error_t), intent(inout) :: error
      type(timer_type) :: clock

      this%has_energy = .false.
      this%has_gradient = .false.
      if (error%has_error()) return
      if (.not. allocated(this%type_of)) then
         call error%set(ERROR_VALIDATION, "fragment interaction: no fragments")
         return
      end if
      if (.not. this%system%mapped) then
         call trc_efp_system_prepare(this%potentials, this%type_of, this%system, error, this%options%best_fit)
         if (error%has_error()) return
         call this%lp%init(1)
      end if
      this%options%timings = this%timings
      call clock%start()
      call trc_efp_system_move(this%system, coordinates, error)
      if (error%has_error()) return
      call this%lp%sync()
      call clock%stop()
      if (want_gradient) then
         call trc_efp_gradient_at(this%system, this%lp, this%options, this%gradient, error, this%energy, &
                                  clock%get_elapsed_time())
      else
         call trc_efp_energy_at(this%system, this%lp, this%options, this%energy, error, clock%get_elapsed_time())
      end if
      if (error%has_error()) return
      this%has_energy = .true.
      this%has_gradient = want_gradient
   end subroutine session_run

end module trc_efp_session
