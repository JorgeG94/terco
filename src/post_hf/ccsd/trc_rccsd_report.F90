module trc_rccsd_report
   !! Arithmetic for the per-rank and whole-job lines of a distributed RI-CCSD(T) report.
   !! The step table shows rank 0's share only, so the job line sums every rank's counted
   !! work over the wall seconds, and gives the mean per GPU (one rank per GPU). Each rank
   !! counts its own GEMMs, including ladder passes on followers, and the counts are
   !! gathered rather than derived on rank 0. Work every rank does in full (the integral
   !! build) is counted once per rank.
   use pic_types, only: dp
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_step_table, only: step_table_t
   use trc_rccsd_steps, only: RCCSD_ST_INTEGRALS, RCCSD_ST_INTER, RCCSD_ST_ENERGY
   implicit none
   private

   public :: trc_rccsd_job_rate_t, rccsd_report_job, rccsd_report_rate, rccsd_report_counted_flops
   public :: rccsd_report_compute_seconds, rccsd_report_spread

   type :: trc_rccsd_job_rate_t
      !! The whole job's throughput
      real(dp) :: flops = 0.0_dp      !! the work of all ranks together
      real(dp) :: seconds = 0.0_dp    !! the wall seconds it took
      real(dp) :: rate = 0.0_dp       !! flops/seconds in FLOP/s, 0 when there are no seconds
      real(dp) :: per_rank = 0.0_dp   !! rate over the number of ranks (one GPU each)
   end type trc_rccsd_job_rate_t

contains

   elemental function rccsd_report_rate(flops, seconds) result(rate)
      !! flops/seconds in FLOP/s; 0 for no seconds
      real(dp), intent(in) :: flops, seconds
      real(dp) :: rate

      rate = 0.0_dp
      if (seconds > 0.0_dp) rate = flops/seconds
   end function rccsd_report_rate

   pure function rccsd_report_job(flops, seconds) result(job)
      !! The job over `size(flops)` ranks: the sum of every rank's work (not rank 0's) over the wall `seconds`
      real(dp), intent(in) :: flops(:)  !! each rank's own counted work
      real(dp), intent(in) :: seconds   !! the job's wall seconds (the slowest rank's)
      type(trc_rccsd_job_rate_t) :: job

      job%flops = sum(flops)
      job%seconds = seconds
      job%rate = rccsd_report_rate(job%flops, seconds)
      job%per_rank = job%rate/real(max(size(flops), 1), dp)
   end function rccsd_report_job

   function rccsd_report_counted_flops(stab) result(flops)
      !! The work a rank's step table counts, the sum its "total" row prints: the flop rows only (a bytes row counts
      !! bytes, not operations)
      type(step_table_t), intent(in) :: stab
      real(dp) :: flops

      flops = stab%total_flops()
   end function rccsd_report_counted_flops

   pure function rccsd_report_compute_seconds(t) result(seconds)
      !! The seconds a rank computed: the integral build and the stages of the iterations, `t` being the step table's
      !! row seconds. The rows under the integrals row are inside it, and the transfers and the wait at the ladder's
      !! agreement are not computing.
      real(dp), intent(in) :: t(:)
      real(dp) :: seconds

      seconds = t(RCCSD_ST_INTEGRALS) + sum(t(RCCSD_ST_INTER:RCCSD_ST_ENERGY))
   end function rccsd_report_compute_seconds

   subroutine rccsd_report_spread(tag, names, col)
      !! The least, mean and greatest of each column over the ranks, as the table printed in place of a line per rank:
      !! a header naming the number of ranks and where the per-rank lines are, then one row per column. `col(k, r)` is
      !! column k of rank r; `names` has one name per column (at most 28 characters). Every row starts with `tag`.
      character(len=*), intent(in) :: tag
      character(len=*), intent(in) :: names(:)
      real(dp), intent(in) :: col(:, :)

      character(len=300) :: line
      integer :: k, n

      n = size(col, 2)
      line = tag//" over the "//to_string(n)//" ranks"
      line(len(tag) + 32:) = "      least       mean   greatest   (a line per rank with --logger verbose)"
      call global_logger%info(trim(line))
      do k = 1, size(names)
         ! f11.3 holds up to 9999999.999; a larger column (a work count) goes to es11.3 rather than a row of stars
         if (maxval(abs(col(k, :))) < 1.0e7_dp) then
            write (line, "(a,a28,3f11.3)") tag//"   ", names(k), minval(col(k, :)), sum(col(k, :))/real(n, dp), &
               maxval(col(k, :))
         else
            write (line, "(a,a28,3es11.3)") tag//"   ", names(k), minval(col(k, :)), sum(col(k, :))/real(n, dp), &
               maxval(col(k, :))
         end if
         call global_logger%info(trim(line))
      end do
   end subroutine rccsd_report_spread

end module trc_rccsd_report
