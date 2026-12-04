module trc_rccsd_ddiis
   !!
   !! The DIIS of a multi-rank RI-CCSD run with the history DISTRIBUTED over the ranks (design:
   !! .claude/notes/RCCSD_DIST_AMPS_DESIGN.md, step 3). Each rank keeps only its own positions of the packed DIIS vector,
   !! its compact segment (trc_rccsd_layout, THE DIIS SEGMENTS; t1 travels with rank 0's first block), in a
   !! `trc_rccsd_diis_t` initialised with `seg_len` (trc_rccsd_diis, SEGMENTS). It is used when the amplitudes have the
   !! pair symmetry (the packed history exists only then) and the history has two entries or more; otherwise the first
   !! rank keeps the whole history and sends the amplitudes down as before (trc_rccsd_dist).
   !!
   !! SLAB FORM. When the new t2 is formed as slabs (trc_rccsd_slab; `rccsd_ddiis_push_slab`) step 1 below is local: every
   !! rank forms its error and vector segments from its own slab and nothing is packed on the first rank or scattered; steps 2
   !! to 4 are the same.
   !!
   !! PER ITERATION, after the update (collective, a statement of its own for every collective call on every rank):
   !!   1. the first rank measures the whole step (`step_of`: max |new - old| over t1 and t2, bitwise what `push`
   !!      measures), packs the ERROR vector in DIIS order and SCATTERS it: each rank receives its segment of it
   !!      (`rccsd_exch_scatter_segments`, root 0); then the same for the new amplitudes' packed VECTOR. The first rank
   !!      holds both whole vectors in turn in `full`;
   !!   2. every rank forms its partial inner products (`seg_partial`: <e, e> and <e, e_j> over its segment) and the
   !!      ranks sum them (one allreduce of at most diis_size + 1 doubles); the step maximum goes through an allreduce
   !!      MAX (the first rank's value, the others' 0), so every rank holds the same `step_max`, `step_norm2`, B;
   !!   3. every rank decides from that alone whether the step is finite, appends its segments, solves the same small
   !!      system and restarts the history alike (`seg_commit`);
   !!   4. every rank extrapolates its segment (`seg_next`), and the extrapolated segments are ALLGATHERED into the whole
   !!      vector on every rank, which unpacks it into the amplitudes (`rccsd_diis_unpack`): t1 and t2 of the next
   !!      iteration, on the first rank and on the followers alike. This replaces the amplitudes' broadcast of every
   !!      iteration but the first (trc_rccsd_dist).
   !! Memory of a rank, o v = N: the history 2 size N (N + 1)/2/ranks doubles, the two staged segments N (N + 1)/2/ranks
   !! each, and `full`, N + N (N + 1)/2 doubles (the first rank packs into it, every rank gathers into it: the whole
   !! vector, once). The staging and `full` go with the slabs of the next steps.
   !!
   !! WHAT THE RANKS SHARE. The history length and the first iteration of the history are rank 0's (they travel with the
   !! decision to distribute, trc_rccsd_driver): a rank's own options would give the allreduce of the inner products
   !! different counts. Whether the history sits on the device or the host is each rank's own choice from its own memory.
   !!
   !! MEMORY. `full` (the whole vector) and the two staged segments are device buffers, not zeroed (the host copy of
   !! np doubles is never touched): they are written before they are read. If any rank cannot hold them or its segment,
   !! the driver agrees on it and ends the run with a refusal on every rank, naming the bytes (the slab route has no
   !! first-rank history to go back to: trc_rccsd_driver, SLAB ROUTE).
   !!
   !! COMMUNICATION IS TRANSFER. The seconds the scatters, the allreduces and the allgather take, and the bytes this rank
   !! sent in them, are moved by `rccsd_ddiis_account` from the DIIS row to the transfer row of the step table, so the
   !! per-rank report does not count them as compute.
   !!
   !! FAILURE. Nothing in an iteration's DIIS fails on one rank: the sizes are checked in `init`, which the caller
   !! agrees, and every status the exchanges can return is a function of arguments the ranks share, set before a
   !! message. A step that is not finite is known to every rank from the same allreduced number; none of them then
   !! gathers, and the caller stops the run the way the first rank always has. No call returns between two collective
   !! calls. No internal procedures (NVHPC 26.5 + HPC-X): these are module procedures.
   use pic_types, only: dp, int64, int32
   use pic_timer, only: timer_type
   use trc_step_table, only: step_table_t
   use trc_rccsd_steps, only: RCCSD_ST_BCAST, RCCSD_ST_DIIS
   use pic_mpi_lib, only: comm_t, allreduce, MPI_MAX
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_fits
   use pic_strings, only: to_string
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_diis, only: trc_rccsd_diis_t, rccsd_diis_pack, rccsd_diis_pack_err, rccsd_diis_unpack, SQRT2
   use trc_rccsd_exch, only: trc_rccsd_exch_t, rccsd_exch_scatter_segments, rccsd_exch_allgather_segments, &
                             rccsd_exch_slab_to_diis_seg, RCCSD_EXCH_SEG_DIIS
   use trc_rccsd_slab, only: rccsd_slab_step, rccsd_slab_step_whole, rccsd_slab_step_max
   use trc_rccsd_layout, only: trc_rccsd_dslab_t
   implicit none
   private

   public :: trc_rccsd_ddiis_t, rccsd_ddiis_push, rccsd_ddiis_push_slab, rccsd_ddiis_next, rccsd_ddiis_account


   type :: trc_rccsd_ddiis_t
      !! The exchanges and the whole-vector buffer of the distributed history; the history itself is a segmented
      !! `trc_rccsd_diis_t` the caller owns
      type(error_t) :: status                 !! set by `init`, and by `push` when an exchange refused
      type(trc_rccsd_exch_t) :: ex
      type(comm_t) :: comm                    !! the communicator `init` was given (`rccsd_ddiis_push_slab` reduces over it)
      real(dp), allocatable :: full(:)        !! the whole packed DIIS vector, o v + o v (o v + 1)/2, on the device
      real(dp), allocatable :: unit(:)        !! (1) the weight 1 of the unpack, on the device
      logical :: active = .false.             !! `init` succeeded: this run's DIIS is distributed
      integer :: diis_start = 1               !! the first iteration whose step enters the history
      integer(int64) :: seg_len = 0           !! this rank's segment, for `trc_rccsd_diis_t%init(seg_len=)`
      integer :: no = 0
      integer :: nv = 0
      real(dp) :: comm_seconds = 0.0_dp        !! seconds spent in the DIIS's communication since `rccsd_ddiis_account`
      integer(int64) :: comm_bytes = 0        !! bytes this rank sent in it since `rccsd_ddiis_account`
   contains
      procedure :: init => ddiis_init
      procedure :: release => ddiis_release
   end type trc_rccsd_ddiis_t

contains

   subroutine ddiis_init(this, comm, no, nv, diis_start, ok)
      !! The exchanges (no buffers), the whole-vector buffer and the segment length of this rank. `ok` false, with
      !! `status`, for a segment (or a block of one) above 2^31-1 elements, which the history's columns and the messages
      !! index with default integers, or too little device memory. The whole vector may pass 2^31-1 elements: it is
      !! packed, scattered, gathered and unpacked with 64-bit indices.
      !! No MPI call: the caller agrees `ok` across the ranks before the first iteration.
      class(trc_rccsd_ddiis_t), intent(inout) :: this
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: no, nv, diis_start
      logical, intent(out) :: ok

      integer(int64) :: np
      integer :: stat

      call this%release()
      call this%status%clear()
      ok = .false.
      call this%ex%init(comm, no, nv, ok, light=.true.)
      if (.not. ok) then
         call this%status%set(ERROR_VALIDATION, this%ex%status%get_message())
         return
      end if
      ok = .false.
      np = this%ex%lay%diis_total()
      if (this%ex%lay%diis_max_len() > int(huge(0_int32), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: a segment of the packed DIIS vector of (o "// &
                              to_string(no)//", v "//to_string(nv)//") on "//to_string(comm%size())//" ranks has "// &
                              to_string(this%ex%lay%diis_max_len())//" elements, above the limit of 2^31-1: use more ranks")
         call this%release()
         return
      end if
      if (.not. device_memory_fits(this%status, "trc_rccsd_ddiis: the whole DIIS vector (o "//to_string(no)//", v "// &
                                   to_string(nv)//")", 8_int64*np)) then
         call this%release()
         return
      end if
      allocate (this%full(np), stat=stat)
      if (stat == 0) allocate (this%unit(1), stat=stat)
      if (stat /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: the whole DIIS vector could not be allocated")
         call this%release()
         return
      end if
      ! `full` is written before it is read (the first rank packs it, the allgather fills every position) and is not
      ! zeroed: the host copy of np doubles is never touched
      this%unit = 1.0_dp
      !$acc enter data create(this%full)
      !$acc enter data copyin(this%unit)
      this%no = no
      this%nv = nv
      this%comm = comm
      this%diis_start = diis_start
      this%seg_len = this%ex%lay%diis_len(comm%rank())
      this%active = .true.
      ok = .true.
   end subroutine ddiis_init

   subroutine ddiis_release(this)
      !! Frees the buffers; safe on an empty type
      class(trc_rccsd_ddiis_t), intent(inout) :: this

      call this%ex%release()
      if (allocated(this%full)) then
         !$acc exit data delete(this%full)
         deallocate (this%full)
      end if
      if (allocated(this%unit)) then
         !$acc exit data delete(this%unit)
         deallocate (this%unit)
      end if
      this%active = .false.
      this%seg_len = 0
      this%no = 0
      this%nv = 0
      this%comm_seconds = 0.0_dp
      this%comm_bytes = 0
   end subroutine ddiis_release

   subroutine rccsd_ddiis_push(comm, dd, diis, la, old, new, keep)
      !! Steps 1 to 3 of the module header, collective on every rank. `old` and `new` are read on the first rank only
      !! (a follower may pass any amplitudes of its own). On return every rank has the same `diis%finite`,
      !! `step_max`, `step_norm2` and overlap table; a refused exchange (the same on every rank) is `dd%status`, with
      !! `diis%finite` false.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_ddiis_t), intent(inout) :: dd
      type(trc_rccsd_diis_t), intent(inout) :: diis
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_amps_t), intent(in) :: old, new
      logical, intent(in) :: keep

      type(error_t) :: st_e, st_v
      type(timer_type) :: tc
      real(dp) :: smax
      logical :: lead
      integer(int64) :: total

      lead = comm%rank() == 0
      call dd%status%clear()
      smax = 0.0_dp
      total = dd%ex%lay%diis_total()
      if (lead) then
         smax = diis%step_of(old, new)
         call rccsd_diis_pack_err(dd%no, dd%nv, old%t1, old%t2, new%t1, new%t2, dd%full)
      end if
      ! the communication is timed apart from the arithmetic around it (rccsd_ddiis_account moves it to the transfer row)
      call la%sync()
      call tc%start()
      call rccsd_exch_scatter_segments(comm, dd%ex, 0, RCCSD_EXCH_SEG_DIIS, dd%full, diis%se, st_e)
      call la%sync()
      dd%comm_seconds = dd%comm_seconds + tc%get_elapsed_time()
      if (lead) call rccsd_diis_pack(dd%no, dd%nv, new%t1, new%t2, dd%full)
      call la%sync()
      call tc%start()
      call rccsd_exch_scatter_segments(comm, dd%ex, 0, RCCSD_EXCH_SEG_DIIS, dd%full, diis%sv, st_v)
      call la%sync()
      dd%comm_seconds = dd%comm_seconds + tc%get_elapsed_time()
      if (lead) dd%comm_bytes = dd%comm_bytes + 16_int64*(total - dd%ex%lay%diis_len(0))
      call diis%seg_partial(la, keep)
      call tc%start()
      ! each collective call in a statement of its own
      call allreduce(comm, diis%red)
      call allreduce(comm, smax, op=MPI_MAX)
      dd%comm_seconds = dd%comm_seconds + tc%get_elapsed_time()
      ! the payload of the two allreduces, not what MPI moves (a tree or a ring sends it several times)
      dd%comm_bytes = dd%comm_bytes + 8_int64*(size(diis%red) + 1)
      call diis%seg_commit(keep, smax)
      if (st_e%has_error() .or. st_v%has_error()) then
         if (st_e%has_error()) then
            call dd%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: "//st_e%get_message())
         else
            call dd%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: "//st_v%get_message())
         end if
         diis%finite = .false.
      end if
   end subroutine rccsd_ddiis_push

   subroutine rccsd_ddiis_push_slab(dd, diis, la, old, t1n, s, work, keep)
      !! Steps 1 to 3 of the module header for the SLAB form of the new amplitudes (trc_rccsd_slab), collective on every
      !! rank over the communicator `init` was given: no vector is packed on the first rank and scattered; every rank forms
      !! its own error and vector segments from its slab `s` (the new t2 of its columns, pair-exact, so it is its own transpose:
      !! `rccsd_exch_slab_to_diis_seg` of the slab with itself) and `old`'s columns. The vector segment is the slab's pair
      !! average (0.5 (x + x) = x: the slab's own numbers); the error segment is that of the step slab - old, off-diagonal
      !! times sqrt(2), bitwise what `rccsd_diis_pack_err` gives for pair-symmetric amplitudes. The first rank adds the t1 block
      !! (`t1n`, o v values, read there only; `old%t1` the old t1) to the first positions of its two segments and to the step
      !! maximum; every rank takes the maximum of |step| over its slab (`work`, a slab-shaped array, is overwritten), and the MPI
      !! maximum of these is `step_max`, exactly what the first rank measured over the whole before. The rest is
      !! `rccsd_ddiis_push`'s: the partial inner products, one allreduce of them and one MAX, `seg_commit`.
      type(trc_rccsd_ddiis_t), intent(inout) :: dd
      type(trc_rccsd_diis_t), intent(inout) :: diis
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_amps_t), intent(in) :: old
      real(dp), intent(inout) :: t1n(*)
      real(dp), intent(inout), contiguous :: s(:, :, :, :)
      real(dp), intent(inout), contiguous :: work(:, :, :, :)
      logical, intent(in) :: keep

      type(error_t) :: st_e, st_v
      type(timer_type) :: tc
      type(trc_rccsd_dslab_t) :: sl
      real(dp) :: smax
      integer :: np, nov
      integer(int64) :: n

      call dd%status%clear()
      sl = dd%ex%lay%dslab(dd%comm%rank())
      nov = dd%no*dd%nv
      n = int(dd%no, int64)*dd%no*dd%nv*sl%ncol
      smax = 0.0_dp
      ! the vector segment, then the step slab, its maximum and the error segment
      call rccsd_exch_slab_to_diis_seg(dd%ex, s, s, diis%sv, st_v)
      if (allocated(old%t2own)) then
         ! the slab route: the old columns are the rank's own
         call rccsd_slab_step(dd%no, dd%nv, sl, s, old%t2own, work)
      else
         call rccsd_slab_step_whole(dd%no, dd%nv, sl, s, old%t2, work)
      end if
      if (n > 0) then
         np = int(min(int(diis%npart, int64), n))
         call rccsd_slab_step_max(int(n), work, diis%part, np)
         !$acc update self(diis%part(1:np))
         smax = maxval(diis%part(1:np))
      end if
      call rccsd_exch_slab_to_diis_seg(dd%ex, work, work, diis%se, st_e, offscale=SQRT2)
      if (dd%comm%rank() == 0) then
         call kernel_t1_segment(nov, t1n, old%t1, diis%sv, diis%se)
         !$acc update self(diis%se(1:nov))
         smax = max(smax, maxval(abs(diis%se(1:nov))))
      end if
      call diis%seg_partial(la, keep)
      call tc%start()
      ! each collective call in a statement of its own
      call allreduce(dd%comm, diis%red)
      call allreduce(dd%comm, smax, op=MPI_MAX)
      dd%comm_seconds = dd%comm_seconds + tc%get_elapsed_time()
      ! the payload of the two allreduces, not what MPI moves (a tree or a ring sends it several times)
      dd%comm_bytes = dd%comm_bytes + 8_int64*(size(diis%red) + 1)
      call diis%seg_commit(keep, smax)
      if (st_e%has_error() .or. st_v%has_error()) then
         if (st_e%has_error()) then
            call dd%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: "//st_e%get_message())
         else
            call dd%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: "//st_v%get_message())
         end if
         diis%finite = .false.
      end if
   end subroutine rccsd_ddiis_push_slab

   subroutine kernel_t1_segment(n, t1n, t1, sv, se)
      !! sv(1:n) = t1n, se(1:n) = t1n - t1: the t1 block of the first rank's two DIIS segments
      integer, intent(in) :: n
      real(dp), intent(in) :: t1n(n), t1(n)
      real(dp), intent(inout) :: sv(n), se(n)
      integer :: t

      do concurrent(t=1:n)
         sv(t) = t1n(t)
         se(t) = t1n(t) - t1(t)
      end do
   end subroutine kernel_t1_segment

   subroutine rccsd_ddiis_next(comm, dd, diis, la, amps, extrapolated)
      !! Step 4 of the module header, collective on every rank, called by every rank when `rccsd_ddiis_push` left
      !! `diis%finite` true (the same on every rank): the next amplitudes into `amps` on every rank
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_ddiis_t), intent(inout) :: dd
      type(trc_rccsd_diis_t), intent(inout) :: diis
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_amps_t), intent(inout) :: amps
      logical, intent(out) :: extrapolated

      type(error_t) :: st
      type(timer_type) :: tc

      call diis%seg_next(la, extrapolated)
      call la%sync()
      call tc%start()
      call rccsd_exch_allgather_segments(comm, dd%ex, RCCSD_EXCH_SEG_DIIS, diis%sv, dd%full, st)
      call la%sync()
      dd%comm_seconds = dd%comm_seconds + tc%get_elapsed_time()
      ! the ring forwards every segment but the one it receives last, that of rank + 1
      dd%comm_bytes = dd%comm_bytes + 8_int64*(dd%ex%lay%diis_total() - &
                                               dd%ex%lay%diis_len(mod(comm%rank() + 1, comm%size())))
      if (st%has_error()) call dd%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: "//st%get_message())
      call rccsd_diis_unpack(dd%no, dd%nv, dd%full, dd%unit, amps%t1, amps%t2)
   end subroutine rccsd_ddiis_next

   subroutine rccsd_ddiis_account(dd, stab)
      !! After the DIIS step of the table has closed: the seconds the DIIS spent in communication move from its row to the
      !! transfer row RCCSD_ST_BCAST (the amplitudes' row, which the distributed DIIS replaces after iteration 1), with
      !! the bytes this rank sent, so the per-rank report counts them as transfer and not as compute. Local.
      type(trc_rccsd_ddiis_t), intent(inout) :: dd
      type(step_table_t), intent(inout) :: stab

      if (stab%n >= RCCSD_ST_BCAST) then
         call stab%add_time(RCCSD_ST_BCAST, dd%comm_seconds)
         call stab%add_time(RCCSD_ST_DIIS, -dd%comm_seconds)
         call stab%add_bytes(RCCSD_ST_BCAST, dd%comm_bytes)
      end if
      dd%comm_seconds = 0.0_dp
      dd%comm_bytes = 0
   end subroutine rccsd_ddiis_account

end module trc_rccsd_ddiis
