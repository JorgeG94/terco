module trc_rccsd_dist
   !!
   !! The top of an iteration of an RI-CCSD run over the ranks of a communicator, one rank per device: the amplitudes from
   !! the first rank to the others. Every rank runs the same loop (trc_rccsd_driver, `run_iterations`; module
   !! trc_rccsd_driver, RANKS has the whole scheme) and calls `rccsd_dist_amps` at the top of each iteration. There is no
   !! control word: every rank leaves the loop at the same iteration, from numbers the first rank broadcast.
   !!
   !! `rccsd_dist_amps` (collective, one call per iteration on every rank) sends the amplitudes, device to device
   !! (trc_rccsd_xfer: point to point from the first rank to each other, the unique half of t2 when tau has the pair
   !! symmetry, through the host or MPI device buffers by the run-time switch of trc_mpi_device). The row RCCSD_ST_BCAST is
   !! this step, its bytes counted on the first rank as the sum over the receivers; it also takes the seconds and the bytes
   !! of the distributed DIIS's communication (`rccsd_ddiis_account`), counted on each rank as what it sent. With the
   !! DISTRIBUTED DIIS (trc_rccsd_ddiis, `dd%active`) only iteration 1 sends: after it every rank holds the iteration's
   !! amplitudes already, the DIIS having gathered them at the end of the one before.
   use pic_mpi_lib, only: comm_t
   use trc_linalg, only: trc_linalg_t
   use trc_step_table, only: step_table_t
   use pic_timer, only: timer_type
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_update, only: trc_rccsd_update_t
   use trc_rccsd_steps, only: RCCSD_ST_BCAST, rccsd_steps_open, rccsd_steps_close
   use trc_rccsd_xfer, only: rccsd_xfer_amps_down, rccsd_xfer_amps_bytes
   use trc_rccsd_ddiis, only: trc_rccsd_ddiis_t
   use pic_types, only: int64
   implicit none
   private

   public :: rccsd_dist_amps

contains

   subroutine rccsd_dist_amps(comm, lead, iteration, upd, amps, la, stab, dd)
      !! Collective. The amplitudes of iteration `iteration` (>= 1) to the ranks that need them, on every rank in the same
      !! place of the loop. The ranks that get them are decided from the one share table every rank holds: a follower whose
      !! range is empty and that owns no virtual d takes part in no transfer (it still takes every other collective call of
      !! the iteration).
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: lead
      integer, intent(in) :: iteration
      type(trc_rccsd_update_t), intent(inout) :: upd
      type(trc_rccsd_amps_t), intent(inout) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout) :: stab
      type(trc_rccsd_ddiis_t), intent(in) :: dd

      type(timer_type) :: tc
      logical :: active(comm%size())
      integer :: r

      if (dd%active .and. iteration > 1) return
      ! a rank needs the amplitudes when it runs ladder passes or owns virtuals d (the partial sums of the intermediates)
      active = upd%range_hi >= upd%range_lo
      do r = 0, comm%size() - 1
         if (upd%layout%nb(r) > 0) active(r + 1) = .true.
      end do
      active(1) = .true.
      if (.not. active(comm%rank() + 1)) return
      call rccsd_steps_open(stab, la, RCCSD_ST_BCAST, tc)
      call rccsd_xfer_amps_down(comm, lead, upd%xf, amps, upd%tau_symmetric, active)
      call rccsd_steps_close(stab, la, RCCSD_ST_BCAST, tc)
      if (lead) call stab%add_bytes(RCCSD_ST_BCAST, int(count(active) - 1, int64)* &
                                    rccsd_xfer_amps_bytes(upd%no, upd%nv, upd%tau_symmetric))
   end subroutine rccsd_dist_amps

end module trc_rccsd_dist
