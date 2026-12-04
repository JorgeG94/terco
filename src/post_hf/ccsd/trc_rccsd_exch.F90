#include "inc/trc_dc_index.inc"

module trc_rccsd_exch
   !!
   !! The communication a distributed RI-CCSD iteration needs on top of trc_rccsd_layout's split of the amplitudes by
   !! their last virtual index (design: .claude/notes/RCCSD_DIST_AMPS_DESIGN.md, step 2). The iteration calls the segment
   !! allgather (the distributed DIIS, trc_rccsd_ddiis), the packed reduce, the upper-triangle add and the transpose (the slab
   !! form of the update, trc_rccsd_update); the segment scatter only when the DIIS history is not formed from slabs. Every
   !! primitive is checked on its own (test/standalone/rccsd_exch_mpi.F90).
   !!
   !!   rccsd_exch_ring_shift       a slab to rank + 1, the slab of rank - 1 in (RI-MP2's ring pass)
   !!   rccsd_exch_transpose        the pair transpose of a slab: T(i,j,a,b) = S(j,i,b,a) for the rank's own b
   !!   rccsd_exch_packed_reduce    each owner gets the sum over ranks of its own packed segments (a reduce-scatter)
   !!   rccsd_exch_packed_allgather every rank gets the whole packed vector (xfer packing, segments in place)
   !!   rccsd_exch_allgather_segments  every rank's COMPACT segment (either packing) to the whole vector on every rank
   !!   rccsd_exch_packed_to_slab   local: the whole packed vector to this rank's slab (the p > q elements from the
   !!   rccsd_exch_slab_to_packed   pair), and the inverse for the p <= q elements of its own segments
   !!   rccsd_exch_packed_upper_add  local: the upper triangle of the packed columns a rank owns, added to its slab (the diagonal
   !!                               weighted; the reduced ladder of trc_rccsd_update's slab form)
   !!
   !! THE TWO PATHS. As in trc_rccsd_xfer, whose message layer (`rccsd_xfer_post_array`, `rccsd_xfer_recv_array`, in
   !! MSG_CHUNK pieces) this uses:
   !! `direct` (trc_mpi_device_direct, TERCO_MPI_DEVICE; read once by `init`) hands MPI the device addresses inside
   !! `host_data use_device`; otherwise a send is preceded by `update self` and a receive followed by `update device`.
   !! Every array handed to a primitive is a DEVICE array in a GPU build (mapped by the caller; the exchange's own
   !! buffers are mapped by `init`), the host array itself in a host build, where the directives do nothing. `init` takes
   !! an optional `direct` that forces the choice: a host build has no device, but the direct branch (the explicit-count
   !! pic-mpi calls, which pass the buffer without a temporary) runs on host arrays there, which is how the tests cover it.
   !!
   !! THE RING'S VISITING BUFFER. `rccsd_exch_ring_shift` sends from `vis(:, cur)` at the next step. On the host path
   !! the copy it sends is the HOST copy that the previous step's receive left (the receive goes through the host array
   !! and then updates the device), and it does not `update self` again. So `vis` must not be modified between the steps
   !! of a pass, neither on the device nor on the host: a consumer reads the visiting slab and leaves it alone.
   !!
   !! SCHEDULES. Every exchange step posts its send non-blocking, then receives, then waits, so no order of ranks can
   !! deadlock (RI-MP2's ring_shift pattern). The pairwise steps d = 1 .. N-1 send to (rank + d) mod N and receive from
   !! (rank - d) mod N. A message that would be empty is neither sent nor expected: both ends know its size from the
   !! layout.
   !!
   !! ORDER OF A SUM. The reduce adds the contributions in ring order: the rank's own first, then those of rank - 1,
   !! rank - 2, ... (modulo N), so the result differs between owners at round-off, not on one owner between runs. A test
   !! reference reproduces the order exactly, so it can be compared bitwise.
   !!
   !! SEGMENTS OF OTHER PACKINGS. The packed reduce and allgather work in the xfer packing on full-length vectors. The
   !! DIIS history (trc_rccsd_diis, the lower triangle with a t1 block, the pair AVERAGE as an element) and a rank's
   !! share of any vector are kept COMPACT: only the positions of the rank's two blocks, block 1 then block 2
   !! (`rccsd_exch_scatter_segments` sends root's whole vector to the owners that way, and the conversions to and from the
   !! slab read and write it). A pair needs its partner from the owner of a: `rccsd_exch_slab_to_diis_seg` takes the
   !! slab and its `rccsd_exch_transpose`, and `rccsd_exch_*_seg_to_slab` fill one triangle of the slab (diagonal
   !! times a weight) for the transpose to complete.
   !!
   !! NOT TESTED. A message above MSG_CHUNK (2^30 doubles) is cut into pieces by trc_rccsd_xfer's layer; no test here is
   !! large enough to take that branch.
   !!
   !! FAILURES AND AGREEMENT. Every primitive returns `status`. A runtime refusal that every rank reaches alike (a
   !! step out of range, an unknown packing, a root that is no rank, an exchange used before `init`) is a `status` set
   !! BEFORE the first message, with no collective call made. A wrong ARRAY (the shape of a slab, the length of a
   !! vector) is a programming error and `error stop`s with a message: a status on one rank would leave the others
   !! waiting in the exchange, and the stop ends the whole job. Inside a primitive nothing returns between two collective
   !! calls (no early return, no `stop`, no branch on data), so the ranks stay in step. Rank-dependent failures (an
   !! allocation, the device memory, a size above the 32-bit message count) can therefore only arise in `init`, which
   !! makes no collective call itself: its `ok` and `status` must be AGREED by the caller (trc_rccsd_mpi's
   !! `rccsd_mpi_agree_text`) before the first primitive, and no primitive is called when any rank refused. No primitive
   !! has an internal procedure (a `contains` in a procedure that calls MPI breaks under NVHPC 26.5 + HPC-X): these are
   !! module procedures.
   !!
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, request_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use trc_mpi_device, only: trc_mpi_device_direct
   use trc_rccsd_layout, only: trc_rccsd_layout_t, rccsd_layout_ring_holder
   use trc_rccsd_xfer, only: rccsd_xfer_send_array, rccsd_xfer_post_array, rccsd_xfer_wait_array, rccsd_xfer_recv_array
   use pic_strings, only: to_string
   implicit none
   private

   public :: trc_rccsd_exch_t
   public :: rccsd_exch_ring_shift, rccsd_exch_transpose, rccsd_exch_packed_reduce, rccsd_exch_packed_allgather
   public :: rccsd_exch_packed_to_slab, rccsd_exch_slab_to_packed
   public :: rccsd_exch_scatter_segments, rccsd_exch_allgather_segments, rccsd_exch_slab_to_diis_seg, rccsd_exch_diis_seg_to_slab
   public :: rccsd_exch_upper_seg_to_slab, rccsd_exch_packed_upper_add
   public :: RCCSD_EXCH_SEG_UPPER, RCCSD_EXCH_SEG_DIIS
   public :: rccsd_exch_buffer_lengths

   integer, parameter :: RCCSD_EXCH_SEG_UPPER = 1  !! the packing of trc_rccsd_xfer: upper triangle p <= q, no t1
   integer, parameter :: RCCSD_EXCH_SEG_DIIS = 2   !! the packing of trc_rccsd_diis: t1, then the lower triangle p >= q
   ! the tags; REDUCE, GATHER and SCATTER take + k (k = 1, 2), so each family has its own range
   integer, parameter :: TAG_RING = 51, TAG_TRANS = 52, TAG_REDUCE = 60, TAG_GATHER = 64, TAG_SCATTER = 68

   type :: trc_rccsd_exch_t
      !! The layout, the path and the buffers of the exchanges of one rank
      type(error_t) :: status                 !! set by `init` when it refuses (`ok` is then false)
      type(trc_rccsd_layout_t) :: lay
      integer :: rank = 0
      logical :: direct = .false.             !! MPI is handed device addresses (module header)
      integer(int64) :: max_slab = 0          !! the largest slab, o o v nb_r, over the ranks
      integer(int64) :: sbuf_len = 0          !! elements `sbuf` needs (set by `init` with or without `lend`)
      integer(int64) :: rbuf_len = 0          !! elements `rbuf` needs
      real(dp), allocatable :: sbuf(:)        !! the sub-slab a transpose step sends
      real(dp), allocatable :: rbuf(:)        !! what a transpose step or a reduce step receives
   contains
      procedure :: init => exch_init
      procedure :: release => exch_release
   end type trc_rccsd_exch_t

contains

   pure subroutine rccsd_exch_buffer_lengths(lay, nsub, nblk)
      !! The doubles of the exchange buffers of a layout: `nsub`, the largest sub-slab of the transpose (o^2 nb(r) nb(q) over
      !! the pairs of ranks: the send buffer's length, and the receive buffer's at least), and `nblk`, the largest packed block
      !! (or DIIS block) of the segment calls (the receive buffer is max(nsub, nblk)). One place for `init` and for the ledger of
      !! the slab form (trc_rccsd_ledger)
      type(trc_rccsd_layout_t), intent(in) :: lay
      integer(int64), intent(out) :: nsub, nblk

      integer :: r, k
      integer(int64) :: nbmax

      nsub = 0
      nblk = 0
      nbmax = 0
      do r = 0, lay%nranks - 1
         nbmax = max(nbmax, int(lay%nb(r), int64))
         do k = 1, 2
            nblk = max(nblk, lay%packed_last(r, k) - lay%packed_first(r, k) + 1, &
                       lay%diis_last(r, k) - lay%diis_first(r, k) + 1)
         end do
      end do
      nsub = int(lay%no, int64)*lay%no*nbmax*nbmax
   end subroutine rccsd_exch_buffer_lengths

   subroutine exch_init(this, comm, no, nv, ok, direct, light, lend)
      !! Sets up the exchanges of rank `comm%rank()` of `comm%size()` for (no, nv): the layout, the path, and the two
      !! buffers (one transpose step's sub-slab; one transpose step's receive or one packed block's, whichever is the
      !! larger). `ok` false, with `status` saying why, when the sizes are invalid, a message of a multi-rank run would
      !! exceed the 32-bit count of one message (a slab, a sub-slab, a packed block), the buffers do not fit the free
      !! device memory, or the allocation failed (nothing is left allocated). Makes no MPI call; the caller agrees the
      !! outcome across ranks (module header). `direct` forces the path (a test on the host build). `light` (default
      !! false) allocates no buffers: only the segment calls (`rccsd_exch_scatter_segments`,
      !! `rccsd_exch_allgather_segments`, the local conversions) work then, and only a segment's message size is checked;
      !! the transpose and the packed reduce `error stop` without their buffers, and the ring's `vis` size check is off.
      !! `lend` (default false) checks every size as without it and records the buffers' lengths (`sbuf_len`, `rbuf_len`) but
      !! allocates nothing: the caller gives `sbuf` and `rbuf` their storage (a `move_alloc` from an array that is idle, the same
      !! allocation so its device mapping goes with it) around each call that reads them and takes it back after.
      class(trc_rccsd_exch_t), intent(inout) :: this
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: no, nv
      logical, intent(out) :: ok
      logical, intent(in), optional :: direct
      logical, intent(in), optional :: light
      logical, intent(in), optional :: lend

      integer :: n, r, stat
      integer(int64) :: nsub, nblk, lim
      logical :: lay_ok, bare, lent

      call this%release()
      call this%status%clear()
      ok = .false.
      n = comm%size()
      call this%lay%init(no, nv, n, lay_ok)
      if (.not. lay_ok) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_exch: invalid sizes (o "//to_string(no)//", v "//to_string(nv)// &
                              ", ranks "//to_string(n)//")")
         return
      end if
      this%rank = comm%rank()
      this%direct = trc_mpi_device_direct()
      if (present(direct)) this%direct = direct
      bare = .false.
      if (present(light)) bare = light
      lent = .false.
      if (present(lend)) lent = lend
      lim = int(huge(0_int32), int64)
      call rccsd_exch_buffer_lengths(this%lay, nsub, nblk)
      do r = 0, n - 1
         this%max_slab = max(this%max_slab, this%lay%slab_elems(r))
      end do
      if (bare) nsub = 0
      if (bare) this%max_slab = 0
      if (n > 1) then
         ! one message is one 32-bit count (rccsd_xfer_post_array chunks above MSG_CHUNK, but the buffers are indexed by it)
         if (max(this%max_slab, nsub, nblk) > lim) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_exch: a slab, sub-slab or packed block of (o "//to_string(no)// &
                                 ", v "//to_string(nv)//") on "//to_string(n)//" ranks exceeds 2^31 - 1 elements: use more ranks")
            call this%release()
            return
         end if
      else
         nsub = 0
         nblk = 0
      end if
      if (bare) then
         ! the segment calls need no buffer; the arrays below stay empty
         ok = .true.
         return
      end if
      this%sbuf_len = nsub
      this%rbuf_len = max(nsub, nblk)
      if (lent) then
         ok = .true.
         return
      end if
      if (.not. device_memory_fits(this%status, "trc_rccsd_exch: the exchange buffers (o "//to_string(no)//", v "// &
                                   to_string(nv)//", ranks "//to_string(n)//")", 8_int64*(nsub + max(nsub, nblk)))) then
         call this%release()
         return
      end if
      allocate (this%sbuf(nsub), stat=stat)
      if (stat == 0) allocate (this%rbuf(max(nsub, nblk)), stat=stat)
      if (stat /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_exch: the exchange buffers could not be allocated")
         call this%release()
         return
      end if
      !$acc enter data create(this%sbuf, this%rbuf)
      ok = .true.
   end subroutine exch_init

   subroutine exch_release(this)
      !! Frees the buffers; safe on an empty type
      class(trc_rccsd_exch_t), intent(inout) :: this

      if (allocated(this%sbuf)) then
         !$acc exit data delete(this%sbuf)
         deallocate (this%sbuf)
      end if
      if (allocated(this%rbuf)) then
         !$acc exit data delete(this%rbuf)
         deallocate (this%rbuf)
      end if
      this%max_slab = 0
      this%sbuf_len = 0
      this%rbuf_len = 0
      this%lay%nranks = 1
      this%lay%no = 0
      this%lay%nv = 0
   end subroutine exch_release

   function usable(ex, comm, status) result(ok)
      !! The checks every primitive starts with: `init` ran and the communicator is the one it was set up for
      type(trc_rccsd_exch_t), intent(in) :: ex
      type(comm_t), intent(in) :: comm
      type(error_t), intent(inout) :: status
      logical :: ok

      ok = .false.
      if (ex%lay%no < 1) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: used before a successful init")
      else if (comm%size() /= ex%lay%nranks .or. comm%rank() /= ex%rank) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: the communicator is not the one init was given")
      else
         ok = .true.
      end if
   end function usable

   subroutine require_slab(ex, x, what)
      !! x is a slab of this rank, (o, o, v, nb_r). A wrong shape is a programming error, not a runtime refusal, and one
      !! rank returning a status while the others go on into the exchange would leave them waiting: it stops this rank
      !! with the message (`error stop`), which ends the whole MPI job.
      type(trc_rccsd_exch_t), intent(in) :: ex
      real(dp), intent(in) :: x(:, :, :, :)
      character(len=*), intent(in) :: what

      if (any(shape(x) /= [ex%lay%no, ex%lay%no, ex%lay%nv, ex%lay%nb(ex%rank)])) then
         error stop "trc_rccsd_exch: "//what//" is not a slab (o, o, v, nb_rank)"
      end if
   end subroutine require_slab

   subroutine require_length(n, want, what)
      !! A vector of the wrong length: a programming error, `error stop` as for a wrong slab shape
      integer(int64), intent(in) :: n, want
      character(len=*), intent(in) :: what

      if (n /= want) error stop "trc_rccsd_exch: "//what//" has the wrong length"
   end subroutine require_length

   function seg_first(ex, kind, r, k) result(p)
      !! The first position of rank r's k-th block in a vector of packing `kind`
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: kind, r, k
      integer(int64) :: p

      p = merge(ex%lay%diis_first(r, k), ex%lay%packed_first(r, k), kind == RCCSD_EXCH_SEG_DIIS)
   end function seg_first

   function seg_last(ex, kind, r, k) result(p)
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: kind, r, k
      integer(int64) :: p

      p = merge(ex%lay%diis_last(r, k), ex%lay%packed_last(r, k), kind == RCCSD_EXCH_SEG_DIIS)
   end function seg_last

   function seg_total(ex, kind) result(n)
      !! The length of the whole vector of packing `kind`
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: kind
      integer(int64) :: n

      n = merge(ex%lay%diis_total(), ex%lay%nhalf(), kind == RCCSD_EXCH_SEG_DIIS)
   end function seg_total

   function seg_len(ex, kind, r) result(n)
      !! The positions of both of rank r's blocks: the length of its compact segment
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: kind, r
      integer(int64) :: n

      n = seg_last(ex, kind, r, 1) - seg_first(ex, kind, r, 1) + seg_last(ex, kind, r, 2) - seg_first(ex, kind, r, 2) + 2
   end function seg_len

   function seg_off(ex, kind, r, k) result(off)
      !! The compact segment of rank r holds its block 1 and then its block 2; position P of block k is element
      !! P + seg_off of it
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: kind, r, k
      integer(int64) :: off

      off = 1 - seg_first(ex, kind, r, k)
      if (k == 2) off = off + seg_last(ex, kind, r, 1) - seg_first(ex, kind, r, 1) + 1
   end function seg_off

   subroutine rccsd_exch_ring_shift(comm, ex, xr, vis, cur, step, status)
      !! One shift of the ring: the slab held (the rank's own `xr` at step 0, else the visiting buffer vis(:, cur)) goes
      !! to rank + 1 and the held slab of rank - 1 arrives in the other buffer, which becomes `cur`. After `step + 1`
      !! shifts vis(1:slab_elems(h), cur) holds the slab of rank h = `rccsd_layout_ring_holder(rank, N, step + 1)`, in
      !! that rank's own column order; a full pass is step = 0 .. N - 2 and sees every other rank's slab once. `vis`
      !! is (max_slab, 2). At N = 1 the shift is a local copy of the own slab (nothing is sent). Collective at N > 1.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      real(dp), intent(inout), contiguous, target :: xr(:, :, :, :)
      real(dp), intent(inout), contiguous, target :: vis(:, :)
      integer, intent(inout) :: cur
      integer, intent(in) :: step
      type(error_t), intent(out) :: status

      type(request_t), allocatable :: reqs(:)
      integer :: nranks, nxt, nreq, left, right
      integer(int64) :: nsend, nrecv

      if (.not. usable(ex, comm, status)) return
      nranks = ex%lay%nranks
      call require_slab(ex, xr, "xr")
      if (size(vis, 1, int64) < ex%max_slab .or. size(vis, 2) /= 2) error stop "trc_rccsd_exch: vis is not (max_slab, 2)"
      if (step < 0 .or. step > max(nranks - 2, 0)) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: ring step "//to_string(step)//" out of 0 .. N - 2")
         return
      end if
      if (step > 0) then
         if (cur < 1 .or. cur > 2) then
            call status%set(ERROR_VALIDATION, "trc_rccsd_exch: cur is not 1 or 2")
            return
         end if
      end if
      nsend = ex%lay%slab_elems(rccsd_layout_ring_holder(ex%rank, nranks, step))
      nrecv = ex%lay%slab_elems(rccsd_layout_ring_holder(ex%rank, nranks, step + 1))
      nxt = merge(1, 3 - cur, step == 0)
      if (nranks == 1) then
         call kernel_copy(nsend, xr, vis(:, nxt))
         cur = nxt
         return
      end if
      right = mod(ex%rank + 1, nranks)
      left = mod(ex%rank - 1 + nranks, nranks)
      if (step == 0) then
         if (.not. ex%direct) then
            !$acc update self(xr)
         end if
         call rccsd_xfer_post_array(comm, ex%direct, int(nsend, int64), xr, right, TAG_RING, reqs, nreq)
      else
         ! no `update self` here: the visiting slab arrived through rccsd_xfer_recv_array, which on the host path
         ! receives into the host array and then updates the device, so the host copy is current on both paths
         call rccsd_xfer_post_array(comm, ex%direct, int(nsend, int64), vis(1:nsend, cur), right, TAG_RING, reqs, nreq)
      end if
      if (nrecv > 0) call rccsd_xfer_recv_array(comm, ex%direct, int(nrecv, int64), vis(1:nrecv, nxt), left, TAG_RING)
      call rccsd_xfer_wait_array(reqs, nreq)
      cur = nxt
   end subroutine rccsd_exch_ring_shift

   subroutine rccsd_exch_transpose(comm, ex, s, t, status)
      !! The pair transpose of a distributed slab. `s` is this rank's slab S(i,j,a,b), b in its columns, a over 1 .. v.
      !! On return t(i,j,a,bl) = S(j,i,b,a) for every a in 1 .. v and every column bl (virtual b) of this rank, where
      !! S(j,i,b,a) is element (j,i,b,al) of the slab of owner(a): rank q sends S_q(:,:,B_r,B_q) to r, the sub-slab of its
      !! slab whose third index runs over r's columns and whose fourth over its own, and r transposes the occupied pair
      !! and puts it at a = its columns of q. So t is again a slab of this rank; S + t is symmetric under
      !! (i,j,a,b) <-> (j,i,b,a). `s` and `t` must be different arrays. At N = 1 it is a local transpose. Collective at
      !! N > 1: N - 1 pairwise steps, ~o^2 nb_r nb_q doubles each.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      real(dp), intent(in), contiguous :: s(:, :, :, :)
      real(dp), intent(inout), contiguous, target :: t(:, :, :, :)
      type(error_t), intent(out) :: status

      type(request_t), allocatable :: reqs(:)
      integer :: nranks, rank, d, dest, src, k, kk, nreq, no, nv, nbr
      integer(int64) :: ns, nr, no8, nv8, nbr8

      if (.not. usable(ex, comm, status)) return
      call require_slab(ex, s, "s")
      call require_slab(ex, t, "t")
      if (.not. allocated(ex%sbuf)) error stop "trc_rccsd_exch: the transpose needs an exchange initialised without `light`"
      nranks = ex%lay%nranks
      rank = ex%rank
      no = ex%lay%no
      nv = ex%lay%nv
      nbr = ex%lay%nb(rank)
      no8 = no
      nv8 = nv
      nbr8 = nbr
      ! the own block pairs: a and b both in this rank's columns
      do k = 1, 2
         do kk = 1, 2
            call kernel_transpose_self(no8, nv8, nbr8, int(ex%lay%width(rank, k), int64), &
                                       int(ex%lay%edge(ex%lay%block_index(rank, k)), int64), col0(ex, rank, k), &
                                       int(ex%lay%width(rank, kk), int64), &
                                       int(ex%lay%edge(ex%lay%block_index(rank, kk)), int64), col0(ex, rank, kk), s, t)
         end do
      end do
      do d = 1, nranks - 1
         dest = mod(rank + d, nranks)
         src = mod(rank - d + nranks, nranks)
         ! S(:,:,B_dest,B_rank) to dest; local layout (o o, nb_dest, nb_rank)
         do k = 1, 2
            call kernel_pack_block(no8*no8, nv8, nbr8, int(ex%lay%nb(dest), int64), int(ex%lay%width(dest, k), int64), &
                                 int(ex%lay%edge(ex%lay%block_index(dest, k)), int64), col0(ex, dest, k), s, ex%sbuf)
         end do
         ns = no8*no8*ex%lay%nb(dest)*nbr8
         nr = no8*no8*nbr8*ex%lay%nb(src)
         if (.not. ex%direct .and. ns > 0) then
            !$acc update self(ex%sbuf(1:ns))
         end if
         if (ns > 0) then
            call rccsd_xfer_post_array(comm, ex%direct, int(ns, int64), ex%sbuf, dest, TAG_TRANS, reqs, nreq)
         else
            nreq = 0
         end if
         if (nr > 0) call rccsd_xfer_recv_array(comm, ex%direct, int(nr, int64), ex%rbuf, src, TAG_TRANS)
         do k = 1, 2
            call kernel_scatter_block(no8, nv8, nbr8, int(ex%lay%nb(src), int64), int(ex%lay%width(src, k), int64), &
                                    int(ex%lay%edge(ex%lay%block_index(src, k)), int64), col0(ex, src, k), ex%rbuf, t)
         end do
         if (nreq > 0) call rccsd_xfer_wait_array(reqs, nreq)
      end do
   end subroutine rccsd_exch_transpose

   function col0(ex, r, k) result(c)
      !! The local column (1-based) of the first virtual of rank r's k-th block
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: r, k
      integer(int64) :: c

      c = 1
      if (k == 2) c = 1 + ex%lay%width(r, 1)
   end function col0

   subroutine rccsd_exch_packed_reduce(comm, ex, part, status)
      !! Reduce-scatter of a packed vector by owned segment. Every rank holds a FULL-length packed partial `part`
      !! (nhalf = N (N + 1)/2 doubles, N = o v). On return the positions of this rank's two blocks (layout
      !! `packed_first/last`) of `part` hold, in ring order (module header), the sum over all ranks of the partials'
      !! values there; the other positions are left unspecified (they still hold the rank's partial). Collective at
      !! N > 1: N - 1 pairwise steps of the owner's two segments, ~nhalf / N doubles each.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      real(dp), intent(inout), contiguous, target :: part(:)
      type(error_t), intent(out) :: status

      type(request_t), allocatable :: reqs1(:), reqs2(:)
      integer :: nranks, rank, d, dest, src, k, nreq1, nreq2
      integer(int64) :: nhalf
      integer(int64) :: f(2), l(2), fd(2), ld(2)

      if (.not. usable(ex, comm, status)) return
      nhalf = ex%lay%nhalf()
      call require_length(size(part, kind=int64), nhalf, "the packed partial (o v (o v + 1)/2)")
      if (.not. allocated(ex%rbuf)) error stop "trc_rccsd_exch: the packed reduce needs an exchange initialised without `light`"
      nranks = ex%lay%nranks
      rank = ex%rank
      do k = 1, 2
         f(k) = ex%lay%packed_first(rank, k)
         l(k) = ex%lay%packed_last(rank, k)
      end do
      do d = 1, nranks - 1
         dest = mod(rank + d, nranks)
         src = mod(rank - d + nranks, nranks)
         do k = 1, 2
            fd(k) = ex%lay%packed_first(dest, k)
            ld(k) = ex%lay%packed_last(dest, k)
         end do
         if (.not. ex%direct) then
            if (ld(1) >= fd(1)) then
               !$acc update self(part(fd(1):ld(1)))
            end if
            if (ld(2) >= fd(2)) then
               !$acc update self(part(fd(2):ld(2)))
            end if
         end if
         nreq1 = 0
         nreq2 = 0
         if (ld(1) >= fd(1)) then
            call rccsd_xfer_post_array(comm, ex%direct, ld(1) - fd(1) + 1, part(fd(1):ld(1)), dest, &
                                       TAG_REDUCE + 1, reqs1, nreq1)
         end if
         if (ld(2) >= fd(2)) then
            call rccsd_xfer_post_array(comm, ex%direct, ld(2) - fd(2) + 1, part(fd(2):ld(2)), dest, &
                                       TAG_REDUCE + 2, reqs2, nreq2)
         end if
         do k = 1, 2
            if (l(k) < f(k)) cycle
            call rccsd_xfer_recv_array(comm, ex%direct, l(k) - f(k) + 1, ex%rbuf, src, TAG_REDUCE + k)
            call kernel_add_seg(l(k) - f(k) + 1, f(k), nhalf, ex%rbuf, part)
         end do
         if (nreq1 > 0) call rccsd_xfer_wait_array(reqs1, nreq1)
         if (nreq2 > 0) call rccsd_xfer_wait_array(reqs2, nreq2)
      end do
   end subroutine rccsd_exch_packed_reduce

   subroutine rccsd_exch_packed_allgather(comm, ex, packed, status)
      !! Every rank's two packed segments (positions of its blocks, in place in `packed`, nhalf doubles) to every other
      !! rank's `packed`, which on return holds the whole vector. A ring of N - 1 steps: step s passes the segments of
      !! rank - s on to rank + 1 and takes those of rank - s - 1 from rank - 1, straight into their place, so no buffer
      !! and (N - 1)/N of the vector per rank. Collective at N > 1.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      real(dp), intent(inout), contiguous, target :: packed(:)
      type(error_t), intent(out) :: status

      if (.not. usable(ex, comm, status)) return
      call require_length(size(packed, kind=int64), ex%lay%nhalf(), "the packed vector (o v (o v + 1)/2)")
      call gather_ring(comm, ex, RCCSD_EXCH_SEG_UPPER, packed)
   end subroutine rccsd_exch_packed_allgather

   subroutine rccsd_exch_allgather_segments(comm, ex, kind, seg, full, status)
      !! The inverse of `rccsd_exch_scatter_segments`, to every rank: each rank's COMPACT segment `seg` (the positions of
      !! its two blocks, block 1 then block 2; `kind` is `RCCSD_EXCH_SEG_UPPER` or `RCCSD_EXCH_SEG_DIIS`, whose rank 0
      !! first block carries the t1 block) is placed at its positions of `full`, the whole vector of that packing, and
      !! the ring of `rccsd_exch_packed_allgather` hands every rank the others' blocks, so `full` holds the whole vector
      !! on return, on every rank. `full` is written everywhere (its previous content is not read). Collective at
      !! N > 1; the ring moves (N - 1)/N of the vector per rank.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: kind
      real(dp), intent(in), contiguous :: seg(:)
      real(dp), intent(inout), contiguous, target :: full(:)
      type(error_t), intent(out) :: status

      integer :: k
      integer(int64) :: f, l, n, c0

      if (.not. usable(ex, comm, status)) return
      if (kind /= RCCSD_EXCH_SEG_UPPER .and. kind /= RCCSD_EXCH_SEG_DIIS) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: unknown segment packing "//to_string(kind))
         return
      end if
      call require_length(size(seg, kind=int64), seg_len(ex, kind, ex%rank), "the compact segment")
      call require_length(size(full, kind=int64), seg_total(ex, kind), "the whole vector")
      do k = 1, 2
         f = seg_first(ex, kind, ex%rank, k)
         l = seg_last(ex, kind, ex%rank, k)
         n = l - f + 1
         if (n <= 0) cycle
         c0 = f + seg_off(ex, kind, ex%rank, k)
         call kernel_copy(n, seg(c0:c0 + n - 1), full(f:l))
      end do
      call gather_ring(comm, ex, kind, full)
   end subroutine rccsd_exch_allgather_segments

   subroutine gather_ring(comm, ex, kind, full)
      !! The ring of the allgathers: the rank's own blocks are already in place in `full` (device copy); no checks
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: kind
      real(dp), intent(inout), contiguous, target :: full(:)

      type(request_t), allocatable :: reqs1(:), reqs2(:)
      integer :: nranks, rank, s, hold, from, k, left, right, nreq1, nreq2
      integer(int64) :: fs(2), ls(2), fr(2), lr(2)

      nranks = ex%lay%nranks
      rank = ex%rank
      right = mod(rank + 1, nranks)
      left = mod(rank - 1 + nranks, nranks)
      do s = 0, nranks - 2
         hold = rccsd_layout_ring_holder(rank, nranks, s)
         from = rccsd_layout_ring_holder(rank, nranks, s + 1)
         do k = 1, 2
            fs(k) = seg_first(ex, kind, hold, k)
            ls(k) = seg_last(ex, kind, hold, k)
            fr(k) = seg_first(ex, kind, from, k)
            lr(k) = seg_last(ex, kind, from, k)
         end do
         ! at step 0 the rank's own segments are the device's; after that they came in through rccsd_xfer_recv_array, which on the
         ! host path leaves the host copy current too
         if (.not. ex%direct .and. s == 0) then
            if (ls(1) >= fs(1)) then
               !$acc update self(full(fs(1):ls(1)))
            end if
            if (ls(2) >= fs(2)) then
               !$acc update self(full(fs(2):ls(2)))
            end if
         end if
         nreq1 = 0
         nreq2 = 0
         if (ls(1) >= fs(1)) call rccsd_xfer_post_array(comm, ex%direct, ls(1) - fs(1) + 1, full(fs(1):ls(1)), right, &
                                             TAG_GATHER + 1, reqs1, nreq1)
         if (ls(2) >= fs(2)) call rccsd_xfer_post_array(comm, ex%direct, ls(2) - fs(2) + 1, full(fs(2):ls(2)), right, &
                                             TAG_GATHER + 2, reqs2, nreq2)
         do k = 1, 2
            if (lr(k) >= fr(k)) call rccsd_xfer_recv_array(comm, ex%direct, lr(k) - fr(k) + 1, full(fr(k):lr(k)), left, &
                                                TAG_GATHER + k)
         end do
         if (nreq1 > 0) call rccsd_xfer_wait_array(reqs1, nreq1)
         if (nreq2 > 0) call rccsd_xfer_wait_array(reqs2, nreq2)
      end do
   end subroutine gather_ring

   subroutine rccsd_exch_packed_to_slab(ex, packed, slab, status)
      !! Local. The whole packed vector (after `rccsd_exch_packed_allgather`) to this rank's slab: slab(i,j,a,b) for its
      !! columns b is the packed value of the pair p = (i,a), q = (j,b), at p + q (q - 1)/2 when p <= q and else the pair
      !! (q, p) -- the element of the owner of a. So a pair-symmetric t2 comes back whole from its packed half.
      type(trc_rccsd_exch_t), intent(in) :: ex
      real(dp), intent(in), contiguous :: packed(:)
      real(dp), intent(inout), contiguous :: slab(:, :, :, :)
      type(error_t), intent(out) :: status

      integer :: k
      integer(int64) :: nhalf

      if (ex%lay%no < 1) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: used before a successful init")
         return
      end if
      nhalf = ex%lay%nhalf()
      call require_slab(ex, slab, "slab")
      call require_length(size(packed, kind=int64), nhalf, "the packed vector (o v (o v + 1)/2)")
      do k = 1, 2
         call kernel_packed_to_slab(int(ex%lay%no, int64), int(ex%lay%nv, int64), int(ex%lay%width(ex%rank, k), int64), &
                                    int(ex%lay%edge(ex%lay%block_index(ex%rank, k)), int64), col0(ex, ex%rank, k), &
                                    int(ex%lay%nb(ex%rank), int64), nhalf, packed, slab)
      end do
   end subroutine rccsd_exch_packed_to_slab

   subroutine rccsd_exch_slab_to_packed(ex, slab, packed, status)
      !! Local. This rank's slab to its two packed segments: packed(p + q (q - 1)/2) = slab(i,j,a,b) for p = (i,a) <=
      !! q = (j,b), b in its columns (the positions `packed_first/last` of its blocks, every one of them). The other
      !! positions of `packed` are not touched.
      type(trc_rccsd_exch_t), intent(in) :: ex
      real(dp), intent(in), contiguous :: slab(:, :, :, :)
      real(dp), intent(inout), contiguous :: packed(:)
      type(error_t), intent(out) :: status

      integer :: k
      integer(int64) :: nhalf

      if (ex%lay%no < 1) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: used before a successful init")
         return
      end if
      nhalf = ex%lay%nhalf()
      call require_slab(ex, slab, "slab")
      call require_length(size(packed, kind=int64), nhalf, "the packed vector (o v (o v + 1)/2)")
      do k = 1, 2
         call kernel_slab_to_packed(int(ex%lay%no, int64), int(ex%lay%nv, int64), int(ex%lay%width(ex%rank, k), int64), &
                                    int(ex%lay%edge(ex%lay%block_index(ex%rank, k)), int64), col0(ex, ex%rank, k), &
                                    int(ex%lay%nb(ex%rank), int64), nhalf, slab, packed)
      end do
   end subroutine rccsd_exch_slab_to_packed

   subroutine rccsd_exch_scatter_segments(comm, ex, root, kind, vec, seg, status)
      !! Root to owners. `root` holds the whole vector `vec` in the packing `kind` (`RCCSD_EXCH_SEG_UPPER`: nhalf
      !! doubles; `RCCSD_EXCH_SEG_DIIS`: o v + nhalf, t1 first); every rank, root included, ends with its own COMPACT
      !! segment `seg` (length seg_len = the positions of its two blocks, block 1 then block 2; for the DIIS packing
      !! rank 0's block 1 carries the t1 block). Only the owner's positions travel: no rank but root needs the whole
      !! vector. `vec` is read on root only (other ranks may pass any array, even of size 0). Root sends to the ranks in
      !! turn, each block in one blocking send; the receivers post their receives in the same order, so it cannot
      !! deadlock. Collective at N > 1.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: root, kind
      real(dp), intent(inout), contiguous, target :: vec(:)
      real(dp), intent(inout), contiguous, target :: seg(:)
      type(error_t), intent(out) :: status

      integer :: nranks, rank, q, k
      integer(int64) :: f, l, n, c0

      if (.not. usable(ex, comm, status)) return
      nranks = ex%lay%nranks
      rank = ex%rank
      if (kind /= RCCSD_EXCH_SEG_UPPER .and. kind /= RCCSD_EXCH_SEG_DIIS) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: unknown segment packing "//to_string(kind))
         return
      end if
      if (root < 0 .or. root >= nranks) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: root "//to_string(root)//" is not a rank")
         return
      end if
      call require_length(size(seg, kind=int64), seg_len(ex, kind, rank), "the compact segment")
      if (rank == root) then
         call require_length(size(vec, kind=int64), seg_total(ex, kind), "the whole vector")
         do q = 0, nranks - 1
            do k = 1, 2
               f = seg_first(ex, kind, q, k)
               l = seg_last(ex, kind, q, k)
               n = l - f + 1
               if (n <= 0) cycle
               c0 = f + seg_off(ex, kind, q, k)
               if (q == root) then
                  call kernel_copy(n, vec(f:l), seg(c0:c0 + n - 1))
               else
                  if (.not. ex%direct) then
                     !$acc update self(vec(f:l))
                  end if
                  call rccsd_xfer_send_array(comm, ex%direct, int(n, int64), vec(f:l), q, TAG_SCATTER + k)
               end if
            end do
         end do
      else
         do k = 1, 2
            f = seg_first(ex, kind, rank, k)
            l = seg_last(ex, kind, rank, k)
            n = l - f + 1
            if (n <= 0) cycle
            c0 = f + seg_off(ex, kind, rank, k)
            call rccsd_xfer_recv_array(comm, ex%direct, int(n, int64), seg(c0:c0 + n - 1), root, TAG_SCATTER + k)
         end do
      end if
   end subroutine rccsd_exch_scatter_segments

   subroutine rccsd_exch_slab_to_diis_seg(ex, slab, tslab, seg, status, offscale)
      !! Local. The t2 part of this rank's compact DIIS segment from its slab `slab` and the slab's pair transpose
      !! `tslab` (`rccsd_exch_transpose`): for p = (i,a) >= q = (j,b), b in its columns, position
      !! o v + p + (q - 1)(2 o v - q)/2 holds 0.5 (slab(i,j,a,b) + tslab(i,j,a,b)), which is trc_rccsd_diis's
      !! (a2(s) + a2(r))/2 with the partner r = (j,i,b,a) (and a2(s) itself on the diagonal, where 0.5 (x + x) = x).
      !! A slab that is already pair-exact (`rccsd_slab_finish`) is its own transpose: pass it as both. With `offscale`
      !! the off-diagonal elements (p > q) are multiplied by it after the average: sqrt(2) makes the ERROR vector of
      !! trc_rccsd_diis (`rccsd_diis_pack_err`), bitwise the same as its packed_step_item; 1 (the default) leaves the
      !! vector as it was. The t1 block of rank 0's segment (its first o v elements) is not touched: the caller fills it.
      type(trc_rccsd_exch_t), intent(in) :: ex
      real(dp), intent(in), contiguous :: slab(:, :, :, :), tslab(:, :, :, :)
      real(dp), intent(inout), contiguous :: seg(:)
      type(error_t), intent(out) :: status
      real(dp), intent(in), optional :: offscale

      integer :: k
      real(dp) :: scale

      if (ex%lay%no < 1) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: used before a successful init")
         return
      end if
      scale = 1.0_dp
      if (present(offscale)) scale = offscale
      call require_slab(ex, slab, "slab")
      call require_slab(ex, tslab, "tslab")
      call require_length(size(seg, kind=int64), seg_len(ex, RCCSD_EXCH_SEG_DIIS, ex%rank), "the compact DIIS segment")
      do k = 1, 2
         call kernel_slab_to_diis(int(ex%lay%no, int64), int(ex%lay%nv, int64), int(ex%lay%width(ex%rank, k), int64), &
                                  int(ex%lay%edge(ex%lay%block_index(ex%rank, k)), int64), col0(ex, ex%rank, k), &
                                  int(ex%lay%nb(ex%rank), int64), seg_off(ex, RCCSD_EXCH_SEG_DIIS, ex%rank, k), &
                                  size(seg, kind=int64), scale, slab, tslab, seg)
      end do
   end subroutine rccsd_exch_slab_to_diis_seg

   subroutine rccsd_exch_packed_upper_add(ex, packed, wdiag, slab, status)
      !! Local. Adds the upper triangle of a packed vector to this rank's slab: slab(i,j,a,b) += packed(p + q (q - 1)/2)
      !! for its columns b and p = (i,a) < q = (j,b), `wdiag` times it at p = q, nothing at p > q (the transpose of the
      !! slab completes it). `packed` is a full-length vector in trc_rccsd_xfer's packing of which only the positions of
      !! this rank's two blocks are read: what `rccsd_exch_packed_reduce` leaves there. With wdiag = 1/2, slab + its
      !! transpose holds the whole symmetric tensor of the packed half, the diagonal once.
      type(trc_rccsd_exch_t), intent(in) :: ex
      real(dp), intent(in), contiguous :: packed(:)
      real(dp), intent(in) :: wdiag
      real(dp), intent(inout), contiguous :: slab(:, :, :, :)
      type(error_t), intent(out) :: status

      integer :: k
      integer(int64) :: nhalf

      if (ex%lay%no < 1) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: used before a successful init")
         return
      end if
      nhalf = ex%lay%nhalf()
      call require_slab(ex, slab, "slab")
      call require_length(size(packed, kind=int64), nhalf, "the packed vector (o v (o v + 1)/2)")
      do k = 1, 2
         call kernel_packed_upper_add(int(ex%lay%no, int64), int(ex%lay%nv, int64), int(ex%lay%width(ex%rank, k), int64), &
                                      int(ex%lay%edge(ex%lay%block_index(ex%rank, k)), int64), col0(ex, ex%rank, k), &
                                      int(ex%lay%nb(ex%rank), int64), nhalf, wdiag, packed, slab)
      end do
   end subroutine rccsd_exch_packed_upper_add

   subroutine rccsd_exch_diis_seg_to_slab(ex, seg, wdiag, slab, status)
      !! Local. This rank's compact DIIS segment to the lower part of its slab: slab(i,j,a,b) for its columns b is the
      !! segment's value at p = (i,a) > q = (j,b), `wdiag` times it at p = q, and 0 at p < q (those come from the
      !! owner of a). With wdiag = 1/2, `slab` + its `rccsd_exch_transpose` is the whole symmetric tensor, the
      !! diagonal once. The t1 block of rank 0's segment is ignored.
      type(trc_rccsd_exch_t), intent(in) :: ex
      real(dp), intent(in), contiguous :: seg(:)
      real(dp), intent(in) :: wdiag
      real(dp), intent(inout), contiguous :: slab(:, :, :, :)
      type(error_t), intent(out) :: status

      if (ex%lay%no < 1) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: used before a successful init")
         return
      end if
      call seg_to_slab(ex, RCCSD_EXCH_SEG_DIIS, seg, wdiag, slab)
   end subroutine rccsd_exch_diis_seg_to_slab

   subroutine rccsd_exch_upper_seg_to_slab(ex, seg, wdiag, slab, status)
      !! Local. As `rccsd_exch_diis_seg_to_slab` for a compact segment of trc_rccsd_xfer's packing: slab(i,j,a,b) is
      !! the segment's value at p <= q (`wdiag` times it at p = q) and 0 at p > q: the upper part of the slab.
      type(trc_rccsd_exch_t), intent(in) :: ex
      real(dp), intent(in), contiguous :: seg(:)
      real(dp), intent(in) :: wdiag
      real(dp), intent(inout), contiguous :: slab(:, :, :, :)
      type(error_t), intent(out) :: status

      if (ex%lay%no < 1) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_exch: used before a successful init")
         return
      end if
      call seg_to_slab(ex, RCCSD_EXCH_SEG_UPPER, seg, wdiag, slab)
   end subroutine rccsd_exch_upper_seg_to_slab

   subroutine seg_to_slab(ex, kind, seg, wdiag, slab)
      type(trc_rccsd_exch_t), intent(in) :: ex
      integer, intent(in) :: kind
      real(dp), intent(in), contiguous :: seg(:)
      real(dp), intent(in) :: wdiag
      real(dp), intent(inout), contiguous :: slab(:, :, :, :)
      integer :: k

      call require_slab(ex, slab, "slab")
      call require_length(size(seg, kind=int64), seg_len(ex, kind, ex%rank), "the compact segment")
      do k = 1, 2
         call kernel_seg_to_slab(int(ex%lay%no, int64), int(ex%lay%nv, int64), int(ex%lay%width(ex%rank, k), int64), &
                                 int(ex%lay%edge(ex%lay%block_index(ex%rank, k)), int64), col0(ex, ex%rank, k), &
                                 int(ex%lay%nb(ex%rank), int64), kind, seg_off(ex, kind, ex%rank, k), &
                                 size(seg, kind=int64), wdiag, seg, slab)
      end do
   end subroutine seg_to_slab

   !
   ! the kernels: one flattened index each, items are pure `routine seq` with explicit-shape dummies
   !

   pure function tri_pos(kind, p, q, nov) result(k)
      !! The position of the pair (p, q) in the vector of packing `kind` when it is in the stored triangle, else 0:
      !! upper (xfer) p <= q at p + q (q - 1)/2; DIIS p >= q at nov + p + (q - 1)(2 nov - q)/2 (after the t1 block)
      !$acc routine seq
      integer(int64), intent(in) :: kind, p, q, nov
      integer(int64) :: k

      k = 0
      if (kind == RCCSD_EXCH_SEG_DIIS) then
         if (p >= q) k = nov + p + (q - 1)*(2*nov - q)/2
      else
         if (p <= q) k = p + q*(q - 1)/2
      end if
   end function tri_pos

   subroutine kernel_seg_to_slab(o, v, w, g0, lc0, nbr, kind, off, nseg, wdiag, seg, slab)
      !! slab(i, j, a, lc0 + y - 1) = seg(tri_pos + off) (times wdiag on the diagonal), 0 outside the triangle,
      !! y = 1 .. w, the block b = g0 + y
      integer(int64), intent(in) :: o, v, w, g0, lc0, nbr, off, nseg
      integer, intent(in) :: kind
      real(dp), intent(in) :: wdiag
      real(dp), intent(in) :: seg(nseg)
      real(dp), intent(inout) :: slab(o*o*v*nbr)
      integer(int64) :: t, nov

      nov = o*v
      do concurrent(t=1:o*o*v*w)
         call seg_to_slab_item(TRC_DC_INDEX(t), o, v, w, g0, lc0, nbr, int(kind, int64), nov, off, nseg, wdiag, seg, slab)
      end do
   end subroutine kernel_seg_to_slab

   pure subroutine seg_to_slab_item(t, o, v, w, g0, lc0, nbr, kind, nov, off, nseg, wdiag, seg, slab)
      !$acc routine seq
      integer(int64), intent(in) :: t, o, v, w, g0, lc0, nbr, kind, nov, off, nseg
      real(dp), intent(in) :: wdiag
      real(dp), intent(in) :: seg(nseg)
      real(dp), intent(inout) :: slab(o*o*v*nbr)
      integer(int64) :: r, i, j, a, y, p, q, k, c
      real(dp) :: x

      r = t - 1
      i = mod(r, o) + 1
      r = r/o
      j = mod(r, o) + 1
      r = r/o
      a = mod(r, v) + 1
      y = r/v + 1
      p = i + o*(a - 1)
      q = j + o*(g0 + y - 1)
      c = i + o*(j - 1) + o*o*((a - 1) + v*(lc0 + y - 2))
      k = tri_pos(kind, p, q, nov)
      x = 0.0_dp
      if (k > 0) then
         x = seg(k + off)
         if (p == q) x = wdiag*x
      end if
      slab(c) = x
   end subroutine seg_to_slab_item

   subroutine kernel_slab_to_diis(o, v, w, g0, lc0, nbr, off, nseg, offscale, slab, tslab, seg)
      !! seg(tri_pos + off) = 0.5 (slab + tslab), times offscale where p > q, at the elements p >= q of the block
      !! b = g0 + y, y = 1 .. w
      integer(int64), intent(in) :: o, v, w, g0, lc0, nbr, off, nseg
      real(dp), intent(in) :: offscale
      real(dp), intent(in) :: slab(o*o*v*nbr), tslab(o*o*v*nbr)
      real(dp), intent(inout) :: seg(nseg)
      integer(int64) :: t, nov

      nov = o*v
      do concurrent(t=1:o*o*v*w)
         call slab_to_diis_item(TRC_DC_INDEX(t), o, v, w, g0, lc0, nbr, nov, off, nseg, offscale, slab, tslab, seg)
      end do
   end subroutine kernel_slab_to_diis

   pure subroutine slab_to_diis_item(t, o, v, w, g0, lc0, nbr, nov, off, nseg, offscale, slab, tslab, seg)
      !$acc routine seq
      integer(int64), intent(in) :: t, o, v, w, g0, lc0, nbr, nov, off, nseg
      real(dp), intent(in) :: offscale
      real(dp), intent(in) :: slab(o*o*v*nbr), tslab(o*o*v*nbr)
      real(dp), intent(inout) :: seg(nseg)
      integer(int64) :: r, i, j, a, y, p, q, k, c
      real(dp) :: x

      r = t - 1
      i = mod(r, o) + 1
      r = r/o
      j = mod(r, o) + 1
      r = r/o
      a = mod(r, v) + 1
      y = r/v + 1
      p = i + o*(a - 1)
      q = j + o*(g0 + y - 1)
      c = i + o*(j - 1) + o*o*((a - 1) + v*(lc0 + y - 2))
      k = tri_pos(int(RCCSD_EXCH_SEG_DIIS, int64), p, q, nov)
      if (k > 0) then
         x = 0.5_dp*(slab(c) + tslab(c))
         if (p /= q) x = offscale*x
         seg(k + off) = x
      end if
   end subroutine slab_to_diis_item

   subroutine kernel_copy(n, x, y)
      !! y(1:n) = x(1:n)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         y(t) = x(t)
      end do
   end subroutine kernel_copy

   subroutine kernel_pack_block(o2, v, nbr, nbd, w, g0, lc0, s, sbuf)
      !! sbuf(ij, lc0 + y - 1, al) = s(ij, g0 + y, al), y = 1 .. w: the third-index block b = g0 + 1 .. g0 + w of the
      !! slab s (o2, v, nbr) into columns lc0 .. of the (o2, nbd, nbr) send buffer
      integer(int64), intent(in) :: o2, v, nbr, nbd, w, g0, lc0
      real(dp), intent(in) :: s(o2*v*nbr)
      real(dp), intent(inout) :: sbuf(o2*nbd*nbr)
      integer(int64) :: t

      do concurrent(t=1:o2*w*nbr)
         call pack_block_item(TRC_DC_INDEX(t), o2, v, nbr, nbd, w, g0, lc0, s, sbuf)
      end do
   end subroutine kernel_pack_block

   pure subroutine pack_block_item(t, o2, v, nbr, nbd, w, g0, lc0, s, sbuf)
      !$acc routine seq
      integer(int64), intent(in) :: t, o2, v, nbr, nbd, w, g0, lc0
      real(dp), intent(in) :: s(o2*v*nbr)
      real(dp), intent(inout) :: sbuf(o2*nbd*nbr)
      integer(int64) :: r, ij, y, al

      r = t - 1
      ij = mod(r, o2) + 1
      r = r/o2
      y = mod(r, w) + 1
      al = r/w + 1
      sbuf(ij + o2*((lc0 + y - 2) + nbd*(al - 1))) = s(ij + o2*((g0 + y - 1) + v*(al - 1)))
   end subroutine pack_block_item

   subroutine kernel_scatter_block(o, v, nbr, nbs, w, g0, lc0, rbuf, t3)
      !! t3(i, j, g0 + x, bl) = rbuf(j, i, bl, lc0 + x - 1), x = 1 .. w: the sender's sub-slab rbuf (o o, nbr, nbs),
      !! transposed in the occupied pair, into the third-index block g0 + 1 .. g0 + w of the slab t3 (o o, v, nbr)
      integer(int64), intent(in) :: o, v, nbr, nbs, w, g0, lc0
      real(dp), intent(in) :: rbuf(o*o*nbr*nbs)
      real(dp), intent(inout) :: t3(o*o*v*nbr)
      integer(int64) :: t

      do concurrent(t=1:o*o*w*nbr)
         call scatter_block_item(TRC_DC_INDEX(t), o, v, nbr, nbs, w, g0, lc0, rbuf, t3)
      end do
   end subroutine kernel_scatter_block

   pure subroutine scatter_block_item(t, o, v, nbr, nbs, w, g0, lc0, rbuf, t3)
      !$acc routine seq
      integer(int64), intent(in) :: t, o, v, nbr, nbs, w, g0, lc0
      real(dp), intent(in) :: rbuf(o*o*nbr*nbs)
      real(dp), intent(inout) :: t3(o*o*v*nbr)
      integer(int64) :: r, i, j, x, bl, o2

      o2 = o*o
      r = t - 1
      i = mod(r, o) + 1
      r = r/o
      j = mod(r, o) + 1
      r = r/o
      x = mod(r, w) + 1
      bl = r/w + 1
      t3(i + o*(j - 1) + o2*((g0 + x - 1) + v*(bl - 1))) = rbuf(j + o*(i - 1) + o2*((bl - 1) + nbr*(lc0 + x - 2)))
   end subroutine scatter_block_item

   subroutine kernel_transpose_self(o, v, nbr, wa, ga, la, wb, gb, lb, s, t3)
      !! t3(i, j, ga + x, lb + y - 1) = s(j, i, gb + y, la + x - 1), x = 1 .. wa, y = 1 .. wb: the part of the
      !! transpose whose a and b are both this rank's, a in the block (ga, la) and b in the block (gb, lb)
      integer(int64), intent(in) :: o, v, nbr, wa, ga, la, wb, gb, lb
      real(dp), intent(in) :: s(o*o*v*nbr)
      real(dp), intent(inout) :: t3(o*o*v*nbr)
      integer(int64) :: t

      do concurrent(t=1:o*o*wa*wb)
         call transpose_self_item(TRC_DC_INDEX(t), o, v, nbr, wa, ga, la, wb, gb, lb, s, t3)
      end do
   end subroutine kernel_transpose_self

   pure subroutine transpose_self_item(t, o, v, nbr, wa, ga, la, wb, gb, lb, s, t3)
      !$acc routine seq
      integer(int64), intent(in) :: t, o, v, nbr, wa, ga, la, wb, gb, lb
      real(dp), intent(in) :: s(o*o*v*nbr)
      real(dp), intent(inout) :: t3(o*o*v*nbr)
      integer(int64) :: r, i, j, x, y, o2

      o2 = o*o
      r = t - 1
      i = mod(r, o) + 1
      r = r/o
      j = mod(r, o) + 1
      r = r/o
      x = mod(r, wa) + 1
      y = r/wa + 1
      t3(i + o*(j - 1) + o2*((ga + x - 1) + v*(lb + y - 2))) = s(j + o*(i - 1) + o2*((gb + y - 1) + v*(la + x - 2)))
   end subroutine transpose_self_item

   subroutine kernel_add_seg(n, first, nhalf, rbuf, part)
      !! part(first + t - 1) += rbuf(t), t = 1 .. n
      integer(int64), intent(in) :: n, first, nhalf
      real(dp), intent(in) :: rbuf(n)
      real(dp), intent(inout) :: part(nhalf)
      integer(int64) :: t

      do concurrent(t=1:n)
         part(first + t - 1) = part(first + t - 1) + rbuf(t)
      end do
   end subroutine kernel_add_seg

   subroutine kernel_packed_to_slab(o, v, w, g0, lc0, nbr, nhalf, packed, slab)
      !! slab(i, j, a, lc0 + y - 1) = the packed value of the pair (i,a), (j, g0 + y), y = 1 .. w, for every i, j, a
      integer(int64), intent(in) :: o, v, w, g0, lc0, nbr, nhalf
      real(dp), intent(in) :: packed(nhalf)
      real(dp), intent(inout) :: slab(o*o*v*nbr)
      integer(int64) :: t

      do concurrent(t=1:o*o*v*w)
         call packed_to_slab_item(TRC_DC_INDEX(t), o, v, w, g0, lc0, nbr, nhalf, packed, slab)
      end do
   end subroutine kernel_packed_to_slab

   pure subroutine packed_to_slab_item(t, o, v, w, g0, lc0, nbr, nhalf, packed, slab)
      !$acc routine seq
      integer(int64), intent(in) :: t, o, v, w, g0, lc0, nbr, nhalf
      real(dp), intent(in) :: packed(nhalf)
      real(dp), intent(inout) :: slab(o*o*v*nbr)
      integer(int64) :: r, i, j, a, y, p, q, lo, hi

      r = t - 1
      i = mod(r, o) + 1
      r = r/o
      j = mod(r, o) + 1
      r = r/o
      a = mod(r, v) + 1
      y = r/v + 1
      p = i + o*(a - 1)
      q = j + o*(g0 + y - 1)
      lo = min(p, q)
      hi = max(p, q)
      slab(i + o*(j - 1) + o*o*((a - 1) + v*(lc0 + y - 2))) = packed(lo + hi*(hi - 1)/2)
   end subroutine packed_to_slab_item

   subroutine kernel_slab_to_packed(o, v, w, g0, lc0, nbr, nhalf, slab, packed)
      !! packed(p + q (q - 1)/2) = slab(i, j, a, lc0 + y - 1) for p = (i,a) <= q = (j, g0 + y), y = 1 .. w
      integer(int64), intent(in) :: o, v, w, g0, lc0, nbr, nhalf
      real(dp), intent(in) :: slab(o*o*v*nbr)
      real(dp), intent(inout) :: packed(nhalf)
      integer(int64) :: t

      do concurrent(t=1:o*o*v*w)
         call slab_to_packed_item(TRC_DC_INDEX(t), o, v, w, g0, lc0, nbr, nhalf, slab, packed)
      end do
   end subroutine kernel_slab_to_packed

   pure subroutine slab_to_packed_item(t, o, v, w, g0, lc0, nbr, nhalf, slab, packed)
      !$acc routine seq
      integer(int64), intent(in) :: t, o, v, w, g0, lc0, nbr, nhalf
      real(dp), intent(in) :: slab(o*o*v*nbr)
      real(dp), intent(inout) :: packed(nhalf)
      integer(int64) :: r, i, j, a, y, p, q

      r = t - 1
      i = mod(r, o) + 1
      r = r/o
      j = mod(r, o) + 1
      r = r/o
      a = mod(r, v) + 1
      y = r/v + 1
      p = i + o*(a - 1)
      q = j + o*(g0 + y - 1)
      if (p <= q) packed(p + q*(q - 1)/2) = slab(i + o*(j - 1) + o*o*((a - 1) + v*(lc0 + y - 2)))
   end subroutine slab_to_packed_item

   subroutine kernel_packed_upper_add(o, v, w, g0, lc0, nbr, nhalf, wdiag, packed, slab)
      !! slab(i, j, a, lc0 + y - 1) += packed(p + q (q - 1)/2) for p = (i,a) < q = (j, g0 + y), wdiag times it at p = q
      integer(int64), intent(in) :: o, v, w, g0, lc0, nbr, nhalf
      real(dp), intent(in) :: wdiag
      real(dp), intent(in) :: packed(nhalf)
      real(dp), intent(inout) :: slab(o*o*v*nbr)
      integer(int64) :: t

      do concurrent(t=1:o*o*v*w)
         call packed_upper_add_item(TRC_DC_INDEX(t), o, v, lc0, g0, nbr, nhalf, wdiag, packed, slab)
      end do
   end subroutine kernel_packed_upper_add

   pure subroutine packed_upper_add_item(t, o, v, lc0, g0, nbr, nhalf, wdiag, packed, slab)
      !$acc routine seq
      integer(int64), intent(in) :: t, o, v, lc0, g0, nbr, nhalf
      real(dp), intent(in) :: wdiag
      real(dp), intent(in) :: packed(nhalf)
      real(dp), intent(inout) :: slab(o*o*v*nbr)
      integer(int64) :: r, i, j, a, y, p, q, c

      r = t - 1
      i = mod(r, o) + 1
      r = r/o
      j = mod(r, o) + 1
      r = r/o
      a = mod(r, v) + 1
      y = r/v + 1
      p = i + o*(a - 1)
      q = j + o*(g0 + y - 1)
      if (p > q) return
      c = i + o*(j - 1) + o*o*((a - 1) + v*(lc0 + y - 2))
      if (p == q) then
         slab(c) = slab(c) + wdiag*packed(p + q*(q - 1)/2)
      else
         slab(c) = slab(c) + packed(p + q*(q - 1)/2)
      end if
   end subroutine packed_upper_add_item

end module trc_rccsd_exch
