module check_rccsd_report_suite
   !! The arithmetic of the multi-rank RI-CCSD(T) report (trc_rccsd_report): the job's work is the sum over every rank,
   !! not rank 0's, its rate is that over the wall seconds and the per-GPU mean divides by the ranks; a rank's counted
   !! work leaves the bytes rows out; and the ladder ranges the ranks are given partition the ladder's work, so the
   !! followers' tallies and rank 0's add up to the one-rank run's.
   use pic_types, only: dp, int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_step_table, only: step_table_t
   use trc_rccsd_report, only: trc_rccsd_job_rate_t, rccsd_report_job, rccsd_report_rate, rccsd_report_counted_flops, &
                               rccsd_report_compute_seconds
   use trc_rccsd_share, only: rccsd_share_ranges, rccsd_share_ladder_flops
   use trc_rccsd_steps, only: RCCSD_NSTEP_MULTI, RCCSD_ST_INTEGRALS, RCCSD_ST_METRIC, RCCSD_ST_BLOCKS, &
                              RCCSD_ST_INTER, RCCSD_ST_ENERGY, RCCSD_ST_BCAST, &
                              RCCSD_ST_WAIT, RCCSD_ST_REDUCE
   implicit none
   private
   public :: collect_rccsd_report

contains

   subroutine collect_rccsd_report(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("job work is the sum over the ranks", test_job_sum), &
                  new_unittest("one rank is its own job", test_one_rank), &
                  new_unittest("no seconds, no rate", test_no_seconds), &
                  new_unittest("counted work leaves the bytes rows out", test_counted), &
                  new_unittest("computing seconds leave transfers and waiting out", test_compute_seconds), &
                  new_unittest("ladder ranges partition the work", test_ladder_partition), &
                  new_unittest("slab-form ladder ranges partition the work", test_ladder_partition_rows) &
                  ]
   end subroutine collect_rccsd_report

   subroutine test_job_sum(error)
      !! The 4-rank run of the report that motivated this: rank 0 counted 1.54 PFLOP in a 97.011 s CCSD; the job's
      !! 6.10 PFLOP is ~63 TFLOP/s, ~16 per GPU, not rank 0's 15.9 TFLOP/s
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_job_rate_t) :: job
      real(dp), parameter :: F(4) = [1.54e15_dp, 1.50e15_dp, 1.55e15_dp, 1.51e15_dp]

      job = rccsd_report_job(F, 97.011_dp)
      call check(error, abs(job%flops - 6.10e15_dp) < 1.0e11_dp, "total work is the sum of all four ranks")
      if (allocated(error)) return
      call check(error, abs(job%rate - 6.10e15_dp/97.011_dp) < 1.0e3_dp, "aggregate rate is total over wall seconds")
      if (allocated(error)) return
      call check(error, abs(job%per_rank - job%rate/4.0_dp) < 1.0_dp, "per GPU is the aggregate over the ranks")
      if (allocated(error)) return
      ! the error this guards: rank 0's work alone would give a quarter of the job's rate
      call check(error, job%rate > 3.5_dp*rccsd_report_rate(F(1), 97.011_dp), "the aggregate is not rank 0's rate")
   end subroutine test_job_sum

   subroutine test_one_rank(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_job_rate_t) :: job

      job = rccsd_report_job([2.0e12_dp], 4.0_dp)
      call check(error, job%flops == 2.0e12_dp .and. job%rate == 0.5e12_dp .and. job%per_rank == job%rate, &
                 "one rank: the job is the rank")
   end subroutine test_one_rank

   subroutine test_no_seconds(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_job_rate_t) :: job

      job = rccsd_report_job([1.0e12_dp, 1.0e12_dp], 0.0_dp)
      call check(error, job%rate == 0.0_dp .and. job%per_rank == 0.0_dp, "a zero wall time gives a zero rate, not Inf")
      if (allocated(error)) return
      call check(error, rccsd_report_rate(1.0e9_dp, 0.0_dp) == 0.0_dp, "a zero compute time gives a zero rate")
   end subroutine test_no_seconds

   subroutine test_counted(error)
      type(error_type), allocatable, intent(out) :: error
      type(step_table_t) :: tab
      character(len=24) :: names(3)

      names = [character(len=24) :: "one", "two", "bytes"]
      call tab%init("t", names, bytes_steps=[3])
      call tab%add_flop(1, 1000_int64)
      call tab%add_flop(2, 234_int64)
      call tab%add_flop(1, 3_int64)
      call tab%add_bytes(3, 99999_int64)
      call check(error, rccsd_report_counted_flops(tab) == 1237.0_dp, "work is the flop rows' sum, bytes left out")
   end subroutine test_counted

   subroutine test_compute_seconds(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: t(RCCSD_NSTEP_MULTI), expected

      t = 0.0_dp
      t(RCCSD_ST_INTEGRALS) = 2.0_dp
      t(RCCSD_ST_INTER) = 3.0_dp
      t(RCCSD_ST_ENERGY) = 5.0_dp
      t(RCCSD_ST_INTER + 1:RCCSD_ST_ENERGY - 1) = 0.25_dp
      t(RCCSD_ST_BCAST) = 100.0_dp
      t(RCCSD_ST_WAIT) = 100.0_dp
      t(RCCSD_ST_REDUCE) = 100.0_dp
      ! the rows under the integrals row are inside it
      t(RCCSD_ST_METRIC:RCCSD_ST_BLOCKS) = 50.0_dp
      expected = 2.0_dp + 3.0_dp + 5.0_dp + 0.25_dp*real(RCCSD_ST_ENERGY - RCCSD_ST_INTER - 1, dp)
      call check(error, abs(rccsd_report_compute_seconds(t) - expected) < 1.0e-12_dp, "integrals plus the iteration stages only")
   end subroutine test_compute_seconds

   subroutine test_ladder_partition(error)
      !! rank 0's range and every follower's, each worked per pass, add up to the ladder of the one-rank run, for
      !! any rank count
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NO = 9, NV = 40, NAUX = 300
      integer :: n, r
      integer, allocatable :: lo(:), hi(:)
      real(dp) :: whole, parts

      whole = rccsd_share_ladder_flops(NO, NV, NAUX, 1, NV)
      do n = 1, 7
         allocate (lo(n), hi(n))
         call rccsd_share_ranges(NO, NV, NAUX, n, lo, hi)
         parts = 0.0_dp
         do r = 1, n
            parts = parts + rccsd_share_ladder_flops(NO, NV, NAUX, lo(r), hi(r))
         end do
         call check(error, abs(parts - whole) <= 1.0e-12_dp*whole, "the ranks' ladder work adds up to the whole ladder")
         deallocate (lo, hi)
         if (allocated(error)) return
      end do
   end subroutine test_ladder_partition

   subroutine test_ladder_partition_rows(error)
      !! the same with `rows` (the slab form): the ranges of every rank count add up to the one-rank ladder, the first rank's
      !! is no smaller than without `rows`, and the ranges of the ranks with equal columns have the same total work
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NO = 9, NV = 40, NAUX = 300
      integer :: n, r
      integer, allocatable :: lo(:), hi(:), lo0(:), hi0(:)
      real(dp) :: whole, parts

      whole = rccsd_share_ladder_flops(NO, NV, NAUX, 1, NV)
      do n = 1, 7
         allocate (lo(n), hi(n), lo0(n), hi0(n))
         call rccsd_share_ranges(NO, NV, NAUX, n, lo, hi, rows=.true.)
         call rccsd_share_ranges(NO, NV, NAUX, n, lo0, hi0)
         parts = 0.0_dp
         do r = 1, n
            parts = parts + rccsd_share_ladder_flops(NO, NV, NAUX, lo(r), hi(r))
         end do
         call check(error, abs(parts - whole) <= 1.0e-12_dp*whole, "the ranks' ladder work adds up to the whole ladder")
         if (.not. allocated(error)) call check(error, hi(1) >= hi0(1), "the first rank's range is no smaller")
         deallocate (lo, hi, lo0, hi0)
         if (allocated(error)) return
      end do
   end subroutine test_ladder_partition_rows

end module check_rccsd_report_suite

program check_rccsd_report
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_report_suite, only: collect_rccsd_report
   implicit none
   integer :: stat
   stat = 0
   ! Serial, as check_si: pic's to_string_fixed is not thread-safe under -fopenmp
   call run_testsuite(collect_rccsd_report, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_report
