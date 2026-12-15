module trc_rccsd_ddiis
   !!
   !! The DIIS of a multi-rank RI-CCSD run with the history DISTRIBUTED over the ranks (design:
   !! .claude/notes/RCCSD_DIST_AMPS_DESIGN.md, step 3). Each rank keeps only its own positions of the packed DIIS vector,
   !! its compact segment (trc_rccsd_layout, THE DIIS SEGMENTS; t1 travels with rank 0's first block), in a
   !! `trc_rccsd_diis_t` initialised with `seg_len` (trc_rccsd_diis, SEGMENTS). It is used when the amplitudes have the
   !! pair symmetry (the packed history exists only then) and the history has two entries or more; otherwise the first
   !! rank keeps the whole history and sends the amplitudes down as before (trc_rccsd_dist).
   !!
   !! PER ITERATION, after the update (collective, a statement of its own for every collective call on every rank):
   !!   1. every rank forms its error and vector segments from its own slab of the new t2 (`rccsd_ddiis_push_slab`);
   !!   2. every rank forms its partial inner products (`seg_partial`: <e, e> and <e, e_j> over its segment) and the
   !!      ranks sum them (one allreduce of at most diis_size + 1 doubles); the step maximum goes through an allreduce
   !!      MAX, so every rank holds the same `step_max`, `step_norm2`, B;
   !!   3. every rank decides from that alone whether the step is finite, appends its segments, solves the same small
   !!      system and restarts the history alike (`seg_commit`);
   !!   4. every rank extrapolates its segment (`seg_next`), and `rccsd_ddiis_next` turns it into the next amplitudes:
   !!      t1 (rank 0's head of the segment) is broadcast, and t2 is the rank's own slab, the segment's lower triangle
   !!      plus its pair transpose. No whole vector and no whole t2 is formed on any rank.
   !! Memory of a rank, o v = N: the history 2 size N (N + 1)/2/ranks doubles and the two staged segments N (N + 1)/2/ranks
   !! each; the slab scratch of step 4 is the update's.
   !!
   !! WHAT THE RANKS SHARE. The history length and the first iteration of the history are rank 0's (they travel with the
   !! decision to distribute, trc_rccsd_driver): a rank's own options would give the allreduce of the inner products
   !! different counts. Whether the history sits on the device or the host is each rank's own choice from its own memory.
   !!
   !! MEMORY. The two staged segments are device buffers, not zeroed: they are written before they are read. If any rank
   !! cannot hold them or its segment,
   !! the driver agrees on it and ends the run with a refusal on every rank, naming the bytes (the slab route has no
   !! first-rank history to go back to: trc_rccsd_driver, SLAB ROUTE).
   !!
   !! COMMUNICATION IS TRANSFER. The seconds the allreduces, the t1 broadcast and the transpose take, and the bytes this rank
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
   use pic_strings, only: to_string
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_diis, only: trc_rccsd_diis_t, SQRT2
   use trc_rccsd_mpi, only: rccsd_mpi_bcast_values
   use trc_rccsd_exch, only: trc_rccsd_exch_t, rccsd_exch_slab_to_diis_seg, rccsd_exch_diis_seg_to_slab, rccsd_exch_transpose
   use trc_rccsd_slab, only: rccsd_slab_step, rccsd_slab_step_whole, rccsd_slab_step_max
   use trc_rccsd_layout, only: trc_rccsd_dslab_t
   implicit none
   private

   public :: trc_rccsd_ddiis_t, rccsd_ddiis_push_slab, rccsd_ddiis_next, rccsd_ddiis_account


   type :: trc_rccsd_ddiis_t
      !! The exchanges of the distributed history (no whole vector exists on any rank); the history itself is a segmented
      !! `trc_rccsd_diis_t` the caller owns
      type(error_t) :: status                 !! set by `init`, and by `push` when an exchange refused
      type(trc_rccsd_exch_t) :: ex
      type(comm_t) :: comm                    !! the communicator `init` was given (`rccsd_ddiis_push_slab` reduces over it)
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
      !! The exchanges (no buffers) and the segment length of this rank. `ok` false, with `status`, for a segment (or a
      !! block of one) above 2^31-1 elements, which the history's columns and the messages index with default integers.
      !! The whole vector is never held: it may pass 2^31-1 elements.
      !! No MPI call: the caller agrees `ok` across the ranks before the first iteration.
      class(trc_rccsd_ddiis_t), intent(inout) :: this
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: no, nv, diis_start
      logical, intent(out) :: ok


      call this%release()
      call this%status%clear()
      ok = .false.
      call this%ex%init(comm, no, nv, ok, light=.true.)
      if (.not. ok) then
         call this%status%set(ERROR_VALIDATION, this%ex%status%get_message())
         return
      end if
      ok = .false.
      if (this%ex%lay%diis_max_len() > int(huge(0_int32), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: a segment of the packed DIIS vector of (o "// &
                              to_string(no)//", v "//to_string(nv)//") on "//to_string(comm%size())//" ranks has "// &
                              to_string(this%ex%lay%diis_max_len())//" elements, above the limit of 2^31-1: use more ranks")
         call this%release()
         return
      end if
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
      this%active = .false.
      this%seg_len = 0
      this%no = 0
      this%nv = 0
      this%comm_seconds = 0.0_dp
      this%comm_bytes = 0
   end subroutine ddiis_release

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

   subroutine rccsd_ddiis_next(comm, dd, diis, la, ex, amps, work, extrapolated)
      !! Step 4 of the module header, collective on every rank, called by every rank when `rccsd_ddiis_push_slab` left
      !! `diis%finite` true (the same on every rank): the next amplitudes. t1 is the first o v entries of rank 0's extrapolated
      !! segment, broadcast to every rank; t2 is the rank's own slab `amps%t2own`: the lower triangle of its segment
      !! (`rccsd_exch_diis_seg_to_slab`, the diagonal at 1/2) plus its pair transpose (`rccsd_exch_transpose`, which needs the
      !! update's exchange `ex`, made with its transpose buffers), so the whole t2 is neither formed nor sent. `work` is a
      !! slab-shaped scratch (o, o, v, ncol), overwritten.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_ddiis_t), intent(inout) :: dd
      type(trc_rccsd_diis_t), intent(inout) :: diis
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_exch_t), intent(inout) :: ex
      type(trc_rccsd_amps_t), intent(inout) :: amps
      real(dp), intent(inout), contiguous :: work(:, :, :, :)
      logical, intent(out) :: extrapolated

      type(error_t) :: st_s, st_t
      type(timer_type) :: tc
      integer(int64) :: nov, n, no8, sent
      real(dp), allocatable :: t1flat(:)
      integer :: r, me

      call diis%seg_next(la, extrapolated)
      me = comm%rank()
      nov = int(dd%no, int64)*dd%nv
      allocate (t1flat(nov))
      t1flat = 0.0_dp
      if (me == 0) then
         !$acc update self(diis%sv(1:nov))
         t1flat = diis%sv(1:nov)
      end if
      call la%sync()
      call tc%start()
      call rccsd_mpi_bcast_values(comm, t1flat)
      dd%comm_seconds = dd%comm_seconds + tc%get_elapsed_time()
      amps%t1 = reshape(t1flat, [dd%no, dd%nv])
      !$acc update device(amps%t1)
      call rccsd_exch_diis_seg_to_slab(ex, diis%sv, 0.5_dp, amps%t2own, st_s)
      call la%sync()
      call tc%start()
      call rccsd_exch_transpose(comm, ex, amps%t2own, work, st_t)
      call la%sync()
      dd%comm_seconds = dd%comm_seconds + tc%get_elapsed_time()
      ! the sub-slabs this rank sent in the transpose, and t1 where it was the root
      no8 = dd%no
      sent = 0
      do r = 0, comm%size() - 1
         if (r /= me) sent = sent + no8*no8*ex%lay%nb(r)*ex%lay%nb(me)
      end do
      dd%comm_bytes = dd%comm_bytes + 8_int64*sent
      if (me == 0) dd%comm_bytes = dd%comm_bytes + 8_int64*nov*(comm%size() - 1)
      if (st_s%has_error()) call dd%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: "//st_s%get_message())
      if (st_t%has_error()) call dd%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: "//st_t%get_message())
      n = size(amps%t2own, kind=int64)
      if (n > 0) call kernel_add_slab(n, work, amps%t2own)
   end subroutine rccsd_ddiis_next

   subroutine kernel_add_slab(n, x, y)
      !! y = y + x
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         y(t) = y(t) + x(t)
      end do
   end subroutine kernel_add_slab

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
