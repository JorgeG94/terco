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
   !! FAILURE. Nothing in an iteration's DIIS fails on one rank: the sizes are checked in `init`, which the caller
   !! agrees, and every status the exchanges can return is a function of arguments the ranks share, set before a
   !! message. A step that is not finite is known to every rank from the same allreduced number; none of them then
   !! gathers, and the caller stops the run the way the first rank always has. No call returns between two collective
   !! calls. No internal procedures (NVHPC 26.5 + HPC-X): these are module procedures.
   use pic_types, only: dp, int64, int32
   use pic_mpi_lib, only: comm_t, allreduce, MPI_MAX
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_fits
   use pic_strings, only: to_string
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_diis, only: trc_rccsd_diis_t, rccsd_diis_pack, rccsd_diis_pack_err, rccsd_diis_unpack
   use trc_rccsd_exch, only: trc_rccsd_exch_t, rccsd_exch_scatter_segments, rccsd_exch_allgather_segments, &
                             RCCSD_EXCH_SEG_DIIS
   implicit none
   private

   public :: trc_rccsd_ddiis_t, rccsd_ddiis_push, rccsd_ddiis_next

   type :: trc_rccsd_ddiis_t
      !! The exchanges and the whole-vector buffer of the distributed history; the history itself is a segmented
      !! `trc_rccsd_diis_t` the caller owns
      type(error_t) :: status                 !! set by `init`, and by `push` when an exchange refused
      type(trc_rccsd_exch_t) :: ex
      real(dp), allocatable :: full(:)        !! the whole packed DIIS vector, o v + o v (o v + 1)/2, on the device
      real(dp), allocatable :: unit(:)        !! (1) the weight 1 of the unpack, on the device
      logical :: active = .false.             !! `init` succeeded: this run's DIIS is distributed
      integer :: diis_start = 1               !! the first iteration whose step enters the history
      integer(int64) :: seg_len = 0           !! this rank's segment, for `trc_rccsd_diis_t%init(seg_len=)`
      integer :: no = 0
      integer :: nv = 0
   contains
      procedure :: init => ddiis_init
      procedure :: release => ddiis_release
   end type trc_rccsd_ddiis_t

contains

   subroutine ddiis_init(this, comm, no, nv, diis_start, ok)
      !! The exchanges (no buffers), the whole-vector buffer and the segment length of this rank. `ok` false, with
      !! `status`, for a vector above 2^31-1 elements, a message above the 32-bit count, or too little device memory.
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
      if (np > int(huge(0_int32), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: the packed DIIS vector of (o "//to_string(no)//", v "// &
                              to_string(nv)//") has "//to_string(np)//" elements, above the limit of 2^31-1")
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
      this%full = 0.0_dp
      this%unit = 1.0_dp
      !$acc enter data copyin(this%full, this%unit)
      this%no = no
      this%nv = nv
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
      real(dp) :: smax
      logical :: lead

      lead = comm%rank() == 0
      call dd%status%clear()
      smax = 0.0_dp
      if (lead) then
         smax = diis%step_of(old, new)
         call rccsd_diis_pack_err(dd%no, dd%nv, old%t1, old%t2, new%t1, new%t2, dd%full)
      end if
      call rccsd_exch_scatter_segments(comm, dd%ex, 0, RCCSD_EXCH_SEG_DIIS, dd%full, diis%se, st_e)
      if (lead) call rccsd_diis_pack(dd%no, dd%nv, new%t1, new%t2, dd%full)
      call rccsd_exch_scatter_segments(comm, dd%ex, 0, RCCSD_EXCH_SEG_DIIS, dd%full, diis%sv, st_v)
      call diis%seg_partial(la, keep)
      ! each collective call in a statement of its own
      call allreduce(comm, diis%red)
      call allreduce(comm, smax, op=MPI_MAX)
      call diis%seg_commit(keep, smax)
      if (st_e%has_error() .or. st_v%has_error()) then
         call dd%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: "//merge(st_e%get_message(), st_v%get_message(), st_e%has_error()))
         diis%finite = .false.
      end if
   end subroutine rccsd_ddiis_push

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

      call diis%seg_next(la, extrapolated)
      call rccsd_exch_allgather_segments(comm, dd%ex, RCCSD_EXCH_SEG_DIIS, diis%sv, dd%full, st)
      if (st%has_error()) call dd%status%set(ERROR_VALIDATION, "trc_rccsd_ddiis: "//st%get_message())
      call rccsd_diis_unpack(dd%no, dd%nv, dd%full, dd%unit, amps%t1, amps%t2)
   end subroutine rccsd_ddiis_next

end module trc_rccsd_ddiis
