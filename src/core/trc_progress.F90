module trc_progress
   !!
   !! Progress lines for a loop that can run for many seconds without a word:
   !!
   !!     call progress%start("  imagfreq: coulomb builds", npair, opts%verbose)
   !!     do ...
   !!        call progress%update(done)
   !!     end do
   !!
   !! A line is printed only when `LINE_SECONDS` have passed since the start or the last one, so a loop that takes less
   !! prints nothing. Call `update` after the device work it reports has finished, or it counts launches, not results.
   !!
   use pic_types, only: dp
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   implicit none
   private

   public :: trc_progress_t

   real(dp), parameter :: LINE_SECONDS = 2.0_dp
      !! Seconds between lines

   type :: trc_progress_t
      private
      character(len=:), allocatable :: label
      integer :: total = 0
      logical :: enabled = .false.
      real(dp) :: interval = LINE_SECONDS
      real(dp) :: last = 0.0_dp
      type(timer_type) :: clock
      integer, public :: lines = 0
      !! Lines printed since `start`
   contains
      procedure :: start => progress_start
      procedure :: update => progress_update
   end type trc_progress_t

contains

   subroutine progress_start(this, label, total, enabled, interval)
      !! `total` is the count `update` reaches at the end; `interval` replaces the two seconds.
      class(trc_progress_t), intent(inout) :: this
      character(len=*), intent(in) :: label
      integer, intent(in) :: total
      logical, intent(in) :: enabled
      real(dp), intent(in), optional :: interval
      this%label = label
      this%total = total
      this%enabled = enabled
      this%interval = LINE_SECONDS
      if (present(interval)) this%interval = interval
      this%last = 0.0_dp
      this%lines = 0
      call this%clock%start()
   end subroutine progress_start

   subroutine progress_update(this, done)
      !! `done` of the total are finished. The time left assumes that the rest runs at the mean rate so far.
      class(trc_progress_t), intent(inout) :: this
      integer, intent(in) :: done
      real(dp) :: elapsed
      if (.not. this%enabled .or. done < 1 .or. done >= this%total) return
      elapsed = this%clock%get_elapsed_time()
      if (elapsed - this%last < this%interval) return
      this%last = elapsed
      this%lines = this%lines + 1
      call global_logger%info(this%label//" "//to_string(done)//"/"//to_string(this%total)//" ("// &
                              to_string(nint(100.0_dp*done/this%total))//"%), "//to_string(nint(elapsed))// &
                              " s, about "//to_string(nint(elapsed*(this%total - done)/done))//" s left")
   end subroutine progress_update

end module trc_progress
