module trc_rccsd_vvstore
   !!
   !! One host copy of the fitted (vv|P) per NODE, in an MPI shared-memory window that every rank of the node maps.
   !!
   !! The streamed RI-CCSD build (trc_rccsd_ints) keeps b_vv(a + nv (c-1), P) on the host, and a private copy per rank is
   !! 8 nv^2 naux bytes each (67 GB at the target size). The ranks of a node hold the same numbers, so the store gives
   !! them one array: the first rank of the node communicator owns the memory (pic-mpi `win_allocate_shared`), the others
   !! map it, and the build writes disjoint parts of it from different ranks (`trc_rccsd_ints`, STREAMED BUILD).
   !!
   !! THE POINTER NEVER LEAVES THIS MODULE. The window's memory is a `real(dp), pointer, contiguous` (the language forces
   !! one: it comes from `c_f_pointer` of MPI memory), a private component of the store; it is host memory only, never named
   !! in an OpenACC directive and never mapped. Every reader and writer is a procedure of this module taking the store and
   !! passing the array on as the explicit-shape `(nv nv, naux)` actual of a trc_rccsd_vvtile routine, as the private
   !! `ints%b_vv` is passed everywhere else: one code path for both.
   !!
   !! COLLECTIVE CALLS. `open` (over the run communicator, then the node communicator), `sync` and `close` (over the node
   !! communicator) are collective: every rank of that communicator calls them, in the same order, or the others wait.
   !! Nothing in this module has an internal `contains` procedure (an NVHPC 26.5 + HPC-X defect with collective calls in
   !! one). `close` is idempotent and safe on a store that was never opened, so every exit path can call it.
   !!
   !! VISIBILITY. A write by one rank is visible to the others after the writer's `win%sync()`, a barrier of the node and
   !! each reader's `win%sync()`; a barrier alone is not enough on weakly ordered hardware. `sync` is that whole sequence and
   !! every rank calls it (a rank that wrote nothing makes the same calls). The store is zeroed by its owner at `open` (the
   !! first touch puts the pages on the owner's NUMA domain) and published by the last step of `open`, so a writer's first
   !! store cannot be overwritten by that zero.
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, win_t, win_allocate_shared, allreduce, MPI_MAX
   use trc_rccsd_vvtile, only: rccsd_vvtile_gather, rccsd_vvtile_scatter, rccsd_vvtile_columns, rccsd_vvtile_runs
   use pic_blas_interfaces, only: pic_gemm_x
   implicit none
   private

   public :: trc_rccsd_vvstore_t
   public :: rccsd_vvstore_open, rccsd_vvstore_sync, rccsd_vvstore_close, rccsd_vvstore_node_size
   public :: rccsd_vvstore_elements, rccsd_vvstore_dims_ok
   public :: rccsd_vvstore_gather, rccsd_vvstore_scatter, rccsd_vvstore_columns, rccsd_vvstore_runs
   public :: rccsd_vvstore_copy_out, rccsd_vvstore_ovvv

   type :: trc_rccsd_vvstore_t
      !! The node communicator, the window and the array, with the sizes it was opened for
      type(comm_t) :: node                !! the single-node communicator of the ranks sharing the window
      type(win_t) :: win                  !! the window; its memory is `p`
      real(dp), pointer, contiguous, private :: p(:, :) => null()
      !! the (nv nv, naux) array, the same memory on every rank of the node
      integer :: nv = 0                   !! virtual orbitals
      integer :: naux = 0                 !! auxiliary functions
      integer :: node_rank = 0            !! this rank in `node`; rank 0 owns the memory
      integer :: node_size = 1            !! ranks sharing the window
      logical :: is_open = .false.        !! the window exists on this rank
   end type trc_rccsd_vvstore_t

contains

   pure function rccsd_vvstore_elements(nv, naux) result(n)
      !! nv^2 naux in 64 bits: the number of doubles of (vv|P)
      integer, intent(in) :: nv, naux
      integer(int64) :: n

      n = int(nv, int64)*int(nv, int64)*int(naux, int64)
   end function rccsd_vvstore_elements

   pure function rccsd_vvstore_dims_ok(nv, naux) result(ok)
      !! The array is passed everywhere as the explicit-shape `(nv nv, naux)`: its first extent must be a default integer.
      !! The element count may be any 64-bit number.
      integer, intent(in) :: nv, naux
      logical :: ok

      ok = nv >= 1 .and. naux >= 1
      if (ok) ok = int(nv, int64)*int(nv, int64) <= int(huge(0_int32), int64)
   end function rccsd_vvstore_dims_ok

   function rccsd_vvstore_node_size(comm) result(biggest)
      !! The largest number of ranks of `comm` on one node, on every rank of `comm`. Collective over `comm`: a split into node
      !! communicators, their size, one allreduce, and the split freed. What the automatic choice of the shared store reads
      !! (shared when some node has more than one rank).
      type(comm_t), intent(in) :: comm
      integer :: biggest

      type(comm_t) :: node
      integer(int32) :: n(1)

      node = comm%split()
      n(1) = int(node%size(), int32)
      call node%finalize()
      call allreduce(comm, n, op=MPI_MAX)
      biggest = int(n(1))
   end function rccsd_vvstore_node_size

   subroutine rccsd_vvstore_open(store, comm, nv, naux)
      !! Opens the window for (nv nv, naux): the node communicator of `comm`, the shared allocation and the zero of its
      !! owner, then one `sync`, so that every rank sees a zero array before any rank writes. Collective over `comm` (the
      !! split) and then over the node. A store that is open is closed first (collective too). The caller has checked
      !! `rccsd_vvstore_dims_ok`; an allocation the node cannot satisfy ends the program inside MPI.
      type(trc_rccsd_vvstore_t), intent(inout) :: store
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: nv, naux

      call rccsd_vvstore_close(store)
      store%node = comm%split()
      store%node_rank = store%node%rank()
      store%node_size = store%node%size()
      store%nv = nv
      store%naux = naux
      call win_allocate_shared(store%node, int(nv, int64)*int(nv, int64), int(naux, int64), store%p, store%win)
      store%is_open = .true.
      if (store%node_rank == 0) store%p = 0.0_dp
      call rccsd_vvstore_sync(store)
   end subroutine rccsd_vvstore_open

   subroutine rccsd_vvstore_sync(store)
      !! Publishes every rank's writes to the others: the writer's `win%sync()`, a barrier of the node, the reader's. A no-op
      !! on a store that is not open. Collective over the node: every rank of it calls it, writers or not.
      type(trc_rccsd_vvstore_t), intent(inout) :: store

      if (.not. store%is_open) return
      call store%win%sync()
      call store%node%barrier()
      call store%win%sync()
   end subroutine rccsd_vvstore_sync

   subroutine rccsd_vvstore_close(store)
      !! Frees the window and the node communicator, collective over the node; idempotent, and safe on a store that was never
      !! opened (then nothing is called). The pointer is nullified here, as `win%finalize` leaves it dangling.
      type(trc_rccsd_vvstore_t), intent(inout) :: store

      if (.not. store%is_open) return
      nullify (store%p)
      call store%win%finalize()
      call store%node%finalize()
      store%nv = 0
      store%naux = 0
      store%node_rank = 0
      store%node_size = 1
      store%is_open = .false.
   end subroutine rccsd_vvstore_close

   subroutine rccsd_vvstore_gather(store, nrow, row0, tile)
      !! tile(a + nv (r-1), P) = (vv|P) row a + nv (row0+r-2), r = 1..nrow, all P (`rccsd_vvtile_gather`)
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0
      real(dp), intent(out) :: tile(store%nv*nrow, store%naux)

      call rccsd_vvtile_gather(store%nv, nrow, row0, store%naux, store%p, tile)
   end subroutine rccsd_vvstore_gather

   subroutine rccsd_vvstore_scatter(store, nrow, row0, p0, np, tile)
      !! The inverse for the columns p0..p0+np-1 (`rccsd_vvtile_scatter`): the writes of one rank into rows and columns that
      !! no other rank writes between two `sync`s
      type(trc_rccsd_vvstore_t), intent(inout) :: store
      integer, intent(in) :: nrow, row0, p0, np
      real(dp), intent(in) :: tile(store%nv*nrow, np)

      call rccsd_vvtile_scatter(store%nv, nrow, row0, p0, np, store%naux, tile, store%p)
   end subroutine rccsd_vvstore_scatter

   subroutine rccsd_vvstore_columns(store, nrow, row0, p0, p1, tile)
      !! The columns p0..p1 of the rows row0.. of (vv|P) into the packed `tile` (`rccsd_vvtile_columns`): a send goes a
      !! block of columns at a time
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0, p0, p1
      real(dp), intent(inout) :: tile(store%nv*nrow, store%naux)

      call rccsd_vvtile_columns(store%nv, nrow, row0, store%naux, p0, p1, store%p, tile)
   end subroutine rccsd_vvstore_columns

   subroutine rccsd_vvstore_runs(store, nrun, runs, ncol, rows)
      !! The slab form's raw rows from the store (`rccsd_vvtile_runs`)
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrun, ncol
      integer, intent(in) :: runs(3, nrun)  !! (first virtual, count, first column of `rows` minus 1) of each run
      real(dp), intent(inout) :: rows(store%nv*ncol, store%naux)

      call rccsd_vvtile_runs(store%nv, store%naux, nrun, runs, store%p, ncol, rows)
   end subroutine rccsd_vvstore_runs

   subroutine rccsd_vvstore_copy_out(store, dst)
      !! dst = (vv|P), the private copy of one rank (the (T) reads a private array on the device)
      type(trc_rccsd_vvstore_t), intent(in) :: store
      real(dp), intent(out) :: dst(store%nv*store%nv, store%naux)

      dst = store%p
   end subroutine rccsd_vvstore_copy_out

   subroutine rccsd_vvstore_ovvv(store, nov, b_ov, ovvv)
      !! ovvv(ia, bc) = sum_P b_ov(ia, P) (vv|P)(bc, P), the host GEMM of `fill_ovvv` with the store as the right factor
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nov
      real(dp), intent(in) :: b_ov(nov, store%naux)
      real(dp), intent(inout) :: ovvv(nov, store%nv*store%nv)

      call pic_gemm_x("N", "T", nov, store%nv*store%nv, store%naux, 1.0_dp, b_ov, nov, store%p, store%nv*store%nv, 0.0_dp, &
                      ovvv, nov)
   end subroutine rccsd_vvstore_ovvv

end module trc_rccsd_vvstore
