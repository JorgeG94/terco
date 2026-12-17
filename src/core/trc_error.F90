module trc_error
   !! The error type the grid modules report through. They came from metalquicha, where `error_t`
   !! carries a code, a message and a call stack. This is the subset they use (`set`, `has_error`,
   !! `get_message`, `clear`) with the same names, so the code moved with only its module prefix
   !! changed. There is no stack, because nothing in terco pushes onto it.
   !!
   !! terco's API has no other error path: a wrong argument to the integral code is a programming
   !! error. A grid request is user input (a level, a count, a scheme), so refusing a bad one is part
   !! of the contract.
   !!
   implicit none
   private

   public :: error_t
   public :: SUCCESS, ERROR_GENERIC, ERROR_VALIDATION, ERROR_IO

   integer, parameter :: SUCCESS = 0
   integer, parameter :: ERROR_GENERIC = 1
   integer, parameter :: ERROR_VALIDATION = 4  ! metalquicha's value, kept
   integer, parameter :: ERROR_IO = 5          ! a data file terco ships is missing or unreadable

   type :: error_t
      integer :: code = SUCCESS
      character(len=:), allocatable :: message
   contains
      procedure :: has_error => error_has_error
      procedure :: set => error_set
      procedure :: clear => error_clear
      procedure :: get_code => error_get_code
      procedure :: get_message => error_get_message
   end type error_t

contains

   pure function error_has_error(this) result(has_err)
      class(error_t), intent(in) :: this
      logical :: has_err
      has_err = (this%code /= SUCCESS)
   end function error_has_error

   pure subroutine error_set(this, code, message)
      class(error_t), intent(inout) :: this
      integer, intent(in) :: code
      character(len=*), intent(in) :: message
      this%code = code
      this%message = trim(message)
   end subroutine error_set

   pure subroutine error_clear(this)
      class(error_t), intent(inout) :: this
      this%code = SUCCESS
      if (allocated(this%message)) deallocate (this%message)
   end subroutine error_clear

   pure function error_get_code(this) result(code)
      class(error_t), intent(in) :: this
      integer :: code
      code = this%code
   end function error_get_code

   pure function error_get_message(this) result(message)
      class(error_t), intent(in) :: this
      character(len=:), allocatable :: message
      if (allocated(this%message)) then
         message = this%message
      else
         message = ""
      end if
   end function error_get_message

end module trc_error
