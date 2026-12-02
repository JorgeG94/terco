module trc_rccsd_dist
   !!
   !! The iterations of an RI-CCSD run over the ranks of a communicator, one rank per device: what every rank does at the
   !! top of an iteration and what a rank other than the first does for the rest of it. The first rank runs the
   !! iteration itself (trc_rccsd_driver, trc_rccsd_update); module trc_rccsd_driver (RANKS) has the whole scheme.
   !!
   !! THE TOP OF AN ITERATION (`rccsd_dist_start`, collective, one call per iteration on every rank):
   !!   1. the control word, one integer from the first rank: 0 to stop, else 2 it + (1 if tau has the pair symmetry the
   !!      half ladder's one-contraction path needs, else 0). The ladder's path must be the same on every rank, so the
   !!      flag travels with the word instead of being decided twice;
   !!   2. when it is not 0, the amplitudes, device to device (trc_rccsd_xfer: point to point from the first rank to each
   !!      other, the unique half of t2 when tau has the pair symmetry, through the host or MPI device buffers by the
   !!      run-time switch of trc_mpi_device). The row RCCSD_ST_BCAST is this whole step, its bytes counted on the first
   !!      rank as the sum over the receivers.
   !! With the DISTRIBUTED DIIS (trc_rccsd_ddiis, `dd%active`) every iteration but the first sends no amplitudes: every
   !! rank holds the iteration's amplitudes already, the DIIS having gathered them, and each rank takes part in the DIIS
   !! after the update (`rccsd_dist_follow`).
   !! A follower that gets 0 leaves its loop. The first rank sends 0 when it leaves the loop for any reason of its
   !! own (converged, the limit, a NaN, a refusal in a stage after the ladder's sum); a failure the ranks agreed on inside
   !! the iteration (trc_rccsd_update, `ladder_over_ranks`) stopped them all already and no word is due.
   use pic_mpi_lib, only: comm_t
   use trc_linalg, only: trc_linalg_t
   use trc_step_table, only: step_table_t
   use pic_timer, only: timer_type
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_update, only: trc_rccsd_update_t
   use trc_rccsd_steps, only: RCCSD_ST_BCAST, RCCSD_ST_DIIS, rccsd_steps_open, rccsd_steps_close
   use trc_rccsd_mpi, only: rccsd_mpi_control
   use trc_rccsd_xfer, only: rccsd_xfer_amps_down, rccsd_xfer_amps_bytes
   use trc_rccsd_diis, only: trc_rccsd_diis_t
   use trc_rccsd_ddiis, only: trc_rccsd_ddiis_t, rccsd_ddiis_push, rccsd_ddiis_next, rccsd_ddiis_account
   use pic_types, only: int64
   implicit none
   private

   public :: rccsd_dist_start, rccsd_dist_follow, rccsd_dist_word

contains

   pure function rccsd_dist_word(iteration, tau_symmetric) result(word)
      !! The control word of iteration `iteration` (>= 1); 0 is the stop word
      integer, intent(in) :: iteration
      logical, intent(in) :: tau_symmetric
      integer :: word

      word = 2*iteration + merge(1, 0, tau_symmetric)
   end function rccsd_dist_word

   function rccsd_dist_start(comm, lead, word, upd, amps, la, stab, dd) result(received)
      !! Collective. The top of an iteration on every rank; `word` is read on the first rank only. Returns the word and
      !! sets `upd%tau_symmetric` from it on a follower. With an active `dd` the amplitudes are sent in iteration 1 only.
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: lead
      integer, intent(in) :: word
      type(trc_rccsd_update_t), intent(inout) :: upd
      type(trc_rccsd_amps_t), intent(inout) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout) :: stab
      type(trc_rccsd_ddiis_t), intent(in), optional :: dd
      integer :: received

      type(timer_type) :: tc
      logical :: active(comm%size())

      received = rccsd_mpi_control(comm, word)
      if (received == 0) return
      if (.not. lead) upd%tau_symmetric = mod(received, 2) == 1
      ! the distributed DIIS gathered this iteration's amplitudes on every rank at the end of the last one
      if (present(dd)) then
         if (dd%active .and. received/2 > 1) return
      end if
      ! the ranks that get the amplitudes are decided from the one share table every rank holds: a follower whose range
      ! is empty takes the control word and the agreement and nothing else
      active = upd%range_hi >= upd%range_lo
      active(1) = .true.
      if (.not. active(comm%rank() + 1)) return
      call rccsd_steps_open(stab, la, RCCSD_ST_BCAST, tc)
      call rccsd_xfer_amps_down(comm, lead, upd%xf, amps, upd%tau_symmetric, active)
      call rccsd_steps_close(stab, la, RCCSD_ST_BCAST, tc)
      if (lead) call stab%add_bytes(RCCSD_ST_BCAST, int(count(active) - 1, int64)* &
                                    rccsd_xfer_amps_bytes(upd%no, upd%nv, upd%tau_symmetric))
   end function rccsd_dist_start

   subroutine rccsd_dist_follow(comm, upd, ints, amps, la, stab, dd, diis)
      !! A rank other than the first, from its first control word to the end of the iterations: receive the amplitudes,
      !! run the share, until the stop word or an agreed failure. `upd` was initialised as a follower and given its share.
      !! With an active `dd` (and the segmented `diis` of this rank) it also takes part in the DIIS of every iteration
      !! after the share, which hands it the next amplitudes (trc_rccsd_ddiis).
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_update_t), intent(inout) :: upd
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(inout) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout) :: stab
      type(trc_rccsd_ddiis_t), intent(inout), optional :: dd
      type(trc_rccsd_diis_t), intent(inout), optional :: diis

      type(timer_type) :: tc
      integer :: word
      logical :: use_dd, extrapolated

      use_dd = .false.
      if (present(dd) .and. present(diis)) use_dd = dd%active
      do
         if (use_dd) then
            word = rccsd_dist_start(comm, .false., 0, upd, amps, la, stab, dd)
         else
            word = rccsd_dist_start(comm, .false., 0, upd, amps, la, stab)
         end if
         if (word == 0) exit
         call upd%follow(ints, amps, la, stab)
         if (upd%agreed_stop) exit
         if (use_dd) then
            call rccsd_steps_open(stab, la, RCCSD_ST_DIIS, tc)
            call rccsd_ddiis_push(comm, dd, diis, la, amps, amps, word/2 >= dd%diis_start)
            ! the finiteness is the same on every rank: they all gather, or none does (the first rank stops the run)
            if (diis%finite) call rccsd_ddiis_next(comm, dd, diis, la, amps, extrapolated)
            call rccsd_steps_close(stab, la, RCCSD_ST_DIIS, tc)
            call rccsd_ddiis_account(dd, stab)
         end if
      end do
   end subroutine rccsd_dist_follow

end module trc_rccsd_dist
