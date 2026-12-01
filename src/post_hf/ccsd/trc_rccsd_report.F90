module trc_rccsd_report
   !! The arithmetic behind the per-rank and whole-job lines of a distributed RI-CCSD(T) report.
   !!
   !! WHY. The step table of a run over several ranks is rank 0's own (its work, its rate), so read alone it looks like
   !! the job's throughput when it is one rank's share of it. The report adds each rank's counted work and rate, and one
   !! line for the job: the work of all ranks over the wall seconds, and the mean per GPU (one rank per GPU).
   !!
   !! WHAT THE JOB'S WORK IS. The FLOP the hardware executed over the wall seconds. Work every rank does in full (the
   !! integral build, here) is counted once per rank, N times in the job's total, which is not the work of one
   !! single-rank run.
   !!
   !! WHERE THE WORK COMES FROM. Each rank counts its own GEMMs in its step table (a follower's ladder passes included,
   !! `rccsd_ladder_partial` records into the table it is given), so `rccsd_report_counted_flops` is exactly what
   !! the table prints as the rank's total, and the ranks' counts are gathered, not derived on rank 0 from the d ranges:
   !! a formula there would be exact only while the ranges, the pair symmetry and the iteration count are rederived the
   !! way the ranks used them. In the (T) each rank's counted GEMM flops come back from the routine itself.
   use pic_types, only: dp
   use trc_step_table, only: step_table_t
   use trc_rccsd_steps, only: RCCSD_ST_INTEGRALS, RCCSD_ST_INTER, RCCSD_ST_ENERGY
   implicit none
   private

   public :: trc_rccsd_job_rate_t, rccsd_report_job, rccsd_report_rate, rccsd_report_counted_flops
   public :: rccsd_report_compute_seconds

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

end module trc_rccsd_report
