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
   !! one: pic-mpi's `win_allocate_shared` hands it back as such), a private component of the store; it is host memory only,
   !! never named in an OpenACC directive and never mapped. Its only appearances are as the pointer actual of that one call
   !! and as the array passed on by the procedures of this module: each takes the store and passes the array as the
   !! explicit-shape `(nv nv, naux)` actual of a trc_rccsd_vvtile routine, as the private `ints%b_vv` is passed everywhere
   !! else: one code path for both. The state of the store (`is_open`, `node_size`, `node_rank`) is read through functions.
   !!
   !! SPLIT OVER THE NODES. One copy per node still costs every node 8 nv^2 naux bytes. With `split` a node holds only the
   !! rows of a contiguous block of the virtuals c (`first_row` to `last_row`; the blocks of the nodes are balanced and in the
   !! order of the nodes' first ranks), so its window is (nv nloc, naux) and the memory per node falls with the number of
   !! nodes. The build writes a node's own rows only (every rank has the half transforms of all of them), so no write crosses
   !! nodes. After the last write `expose` makes a second window over the run communicator on the same memory; from then on
   !! every reader below takes the rows of its own node from memory and the others with `MPI_Get`, one per column and node, and
   !! a flush before it returns. Every rank exposes its node's rows, and a reader asks the member of the target node with its own
   !! node rank, so that the traffic of a node is spread over its ranks (and their network cards). On one node nothing is
   !! split, and no window over the run exists.
   !!
   !! COLLECTIVE CALLS. `open` (over the run communicator, then the node communicator), `sync` and `close` (over the node
   !! communicator) are collective: every rank of that communicator calls them, in the same order, or the others wait. On a
   !! split store `expose` and `close` are collective over the RUN communicator, and what decides a close must be agreed over
   !! it (`rccsd_vvstore_any`).
   !! Nothing in this module has an internal `contains` procedure (an NVHPC 26.5 + HPC-X defect with collective calls in
   !! one). `close` is idempotent and safe on a store that was never opened, so every exit path can call it.
   !!
   !! VISIBILITY. A write by one rank is visible to the others after the writer's `win%sync()`, a barrier of the node and
   !! each reader's `win%sync()`; a barrier alone is not enough on weakly ordered hardware. `sync` is that whole sequence and
   !! every rank calls it (a rank that wrote nothing makes the same calls). `open` does not fill the array: the build writes
   !! every element (the writers' first touch places the pages), and the tests assert that by comparing the whole array with
   !! the private build's, which a missed element (not zero in the serial backend's plain allocation) would fail.
   !!
   !! BACKING MEMORY. Open MPI backs the window with a file in the node's /dev/shm, which must hold 8 nv^2 naux bytes (plus
   !! the other jobs'). There is no standard-Fortran way to read the free space of a tmpfs, so it is NOT checked here: the
   !! requirement is in the docs of the option and in the log line before the open, and an allocation the node cannot satisfy
   !! ends the program inside MPI. The host memory the copy-out needs is checked (`rccsd_vvstore_host_available`).
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, win_t, win_allocate_shared, win_create, allreduce, allgather, MPI_MAX, &
                          MPI_SUM
   use trc_rccsd_vvtile, only: rccsd_vvtile_gather, rccsd_vvtile_scatter, rccsd_vvtile_columns, rccsd_vvtile_runs, &
                               rccsd_vvtile_pblock
   use pic_blas_interfaces, only: pic_gemm_x
   implicit none
   private

   public :: trc_rccsd_vvstore_t
   public :: rccsd_vvstore_open, rccsd_vvstore_sync, rccsd_vvstore_close, rccsd_vvstore_node_size
   public :: rccsd_vvstore_host_available, rccsd_vvstore_meminfo_available, rccsd_vvstore_node_memory
   public :: rccsd_vvstore_elements, rccsd_vvstore_dims_ok
   public :: rccsd_vvstore_gather, rccsd_vvstore_scatter, rccsd_vvstore_columns, rccsd_vvstore_runs
   public :: rccsd_vvstore_pblock
   public :: rccsd_vvstore_copy_out, rccsd_vvstore_ovvv
   public :: rccsd_vvstore_expose, rccsd_vvstore_any, rccsd_vvstore_split_rows, rccsd_vvstore_place
   public :: rccsd_vvstore_post, rccsd_vvstore_land

   integer(int64), parameter :: PANEL_ELEMENTS = 134217728_int64
   !! doubles of the panel `rccsd_vvstore_ovvv` reads a split store through (2^27, 1 GiB)

   type :: trc_rccsd_vvstore_t
      !! The node communicator, the window and the array, with the sizes it was opened for
      type(comm_t), private :: node       !! the single-node communicator of the ranks sharing the window
      type(win_t), private :: win         !! the window; its memory is `p`
      real(dp), pointer, contiguous, private :: p(:, :) => null()
      !! the (nv nloc, naux) array, the same memory on every rank of the node; nloc is nv unless the store is split
      integer :: nv = 0                   !! virtual orbitals
      integer :: naux = 0                 !! auxiliary functions
      integer, private :: rank_ = 0       !! this rank in `node`; rank 0 owns the memory (`node_rank`)
      integer, private :: size_ = 1       !! ranks sharing the window (`node_size`)
      logical, private :: open_ = .false.  !! the window exists on this rank (`is_open`)
      type(comm_t), private :: run         !! split store: a duplicate of the run communicator
      type(win_t), private :: far          !! split store: the window over `run` on the same memory (`expose`)
      logical, private :: split_ = .false.    !! the rows are divided over the nodes (`is_split`)
      logical, private :: exposed_ = .false.  !! `far` exists: the rows of the other nodes can be read
      integer, private :: inode_ = 1       !! this node's number, 1..nnode_, in the order of the nodes' first ranks
      integer, private :: nnode_ = 1       !! nodes the rows are divided over (`nodes`)
      integer, allocatable, private :: row1(:)
      !! (nnode_ + 1): node n holds the virtuals row1(n)..row1(n+1)-1
      integer, allocatable, private :: target_(:)
      !! (nnode_): the rank of `run` this rank reads node n's rows from
   contains
      procedure :: is_open => store_is_open
      procedure :: node_rank => store_node_rank
      procedure :: node_size => store_node_size
      procedure :: is_split => store_is_split
      procedure :: nodes => store_nodes
      procedure :: first_row => store_first_row
      procedure :: last_row => store_last_row
      procedure :: node_bytes => store_node_bytes
   end type trc_rccsd_vvstore_t

contains

   pure function store_is_open(store) result(open)
      !! The window exists on this rank
      class(trc_rccsd_vvstore_t), intent(in) :: store
      logical :: open

      open = store%open_
   end function store_is_open

   pure function store_node_rank(store) result(r)
      !! This rank in the node communicator; rank 0 owns the memory (0 when not open)
      class(trc_rccsd_vvstore_t), intent(in) :: store
      integer :: r

      r = store%rank_
   end function store_node_rank

   pure function store_node_size(store) result(n)
      !! The ranks sharing the window (1 when not open)
      class(trc_rccsd_vvstore_t), intent(in) :: store
      integer :: n

      n = store%size_
   end function store_node_size

   pure function store_is_split(store) result(split)
      !! The rows are divided over several nodes
      class(trc_rccsd_vvstore_t), intent(in) :: store
      logical :: split

      split = store%split_
   end function store_is_split

   pure function store_nodes(store) result(n)
      !! The nodes the rows are divided over (1 when the store is not split)
      class(trc_rccsd_vvstore_t), intent(in) :: store
      integer :: n

      n = store%nnode_
   end function store_nodes

   pure function store_first_row(store) result(c)
      !! The first virtual c whose rows this node holds
      class(trc_rccsd_vvstore_t), intent(in) :: store
      integer :: c

      c = 1
      if (store%split_) c = store%row1(store%inode_)
   end function store_first_row

   pure function store_last_row(store) result(c)
      !! The last virtual c whose rows this node holds (`first_row` - 1 on a node without rows: more nodes than virtuals)
      class(trc_rccsd_vvstore_t), intent(in) :: store
      integer :: c

      c = store%nv
      if (store%split_) c = store%row1(store%inode_ + 1) - 1
   end function store_last_row

   pure function store_node_bytes(store) result(bytes)
      !! The bytes of this node's window (0 when the store is not open)
      class(trc_rccsd_vvstore_t), intent(in) :: store
      integer(int64) :: bytes

      bytes = 0_int64
      if (store%open_) bytes = 8_int64*size(store%p, kind=int64)
   end function store_node_bytes

   pure function rccsd_vvstore_place(store) result(text)
      !! Where the rows of an open store are, for a log line
      type(trc_rccsd_vvstore_t), intent(in) :: store
      character(len=48) :: text

      text = "the node's shared window"
      if (store%split_) text = "the shared windows of all nodes, MPI_Get"
   end function rccsd_vvstore_place

   pure function rccsd_vvstore_split_rows(nv, nnode, n) result(first)
      !! The first virtual of node n (1..nnode) of a split store; n = nnode + 1 gives nv + 1. Blocks differ by one at most
      integer, intent(in) :: nv, nnode, n
      integer :: first

      first = 1 + int(int(n - 1, int64)*int(nv, int64)/int(max(nnode, 1), int64))
   end function rccsd_vvstore_split_rows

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

   subroutine rccsd_vvstore_open(store, comm, nv, naux, split, node_color)
      !! Opens the window for (nv nv, naux): the node communicator of `comm` and the shared allocation (not filled: see the
      !! module header), then one `sync` so that every rank has mapped it before any rank writes. Collective over `comm` (the
      !! split) and then over the node. A store that is open is closed first (collective too). The caller has checked
      !! `rccsd_vvstore_dims_ok`; an allocation the node cannot satisfy ends the program inside MPI.
      !! `split` (the same on every rank): the rows are divided over the nodes, where there is more than one (module header).
      !! `node_color` at 0 or above is a TEST HOOK: ranks of one colour are taken for a node, so that one real node can hold
      !! a split store. Ranks of different real nodes are never one node, whatever their colours.
      type(trc_rccsd_vvstore_t), intent(inout) :: store
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: nv, naux
      logical, intent(in), optional :: split
      integer, intent(in), optional :: node_color

      integer :: nloc

      call rccsd_vvstore_close(store)
      call node_of(comm, store%node, node_color)
      store%rank_ = store%node%rank()
      store%size_ = store%node%size()
      store%nv = nv
      store%naux = naux
      nloc = nv
      if (present(split)) then
         if (split) call split_rows(store, comm)
      end if
      if (store%split_) nloc = store%last_row() - store%first_row() + 1
      call win_allocate_shared(store%node, int(nv, int64)*int(nloc, int64), int(naux, int64), store%p, store%win)
      store%open_ = .true.
      call rccsd_vvstore_sync(store)
   end subroutine rccsd_vvstore_open

   subroutine node_of(comm, node, node_color)
      !! The communicator of the ranks of `comm` on this node, or of this rank's `node_color` when it is 0 or above (test hook).
      !! Collective over `comm`
      type(comm_t), intent(in) :: comm
      type(comm_t), intent(out) :: node
      integer, intent(in), optional :: node_color

      type(comm_t) :: real_node
      integer :: color

      color = -1
      if (present(node_color)) color = node_color
      node = comm%split()
      if (color >= 0) then
         ! split again inside the real node: a colour that ranks of several nodes share cannot make one window of theirs
         real_node = node
         node = real_node%split_by(color)
         call real_node%finalize()
      end if
   end subroutine node_of

   subroutine split_rows(store, comm)
      !! The nodes of `comm`, numbered in the order of their first ranks, the block of virtuals of each and the rank this one
      !! reads each of them from. One node: the store stays whole. Collective over `comm`
      type(trc_rccsd_vvstore_t), intent(inout) :: store
      type(comm_t), intent(in) :: comm

      integer(int32), allocatable :: node_rank(:), number(:)
      integer(int32) :: first(1)
      integer :: nranks, r, n, want

      nranks = comm%size()
      allocate (node_rank(nranks), number(nranks))
      call allgather(comm, int(store%rank_, int32), node_rank)
      n = count(node_rank == 0)
      if (n <= 1) return
      ! a node's number is the count of first ranks up to its own, which its first rank finds and the others take from it
      first(1) = 0_int32
      if (store%rank_ == 0) first(1) = int(count(node_rank(1:comm%rank() + 1) == 0), int32)
      call allreduce(store%node, first, op=MPI_MAX)
      call allgather(comm, first(1), number)
      store%inode_ = int(first(1))
      store%nnode_ = n
      allocate (store%row1(n + 1), store%target_(n))
      do r = 1, n + 1
         store%row1(r) = rccsd_vvstore_split_rows(store%nv, n, r)
      end do
      do r = 1, nranks
         want = mod(store%rank_, count(number == number(r)))
         if (node_rank(r) == want) store%target_(number(r)) = r - 1
      end do
      store%run = comm%duplicate()
      store%split_ = .true.
   end subroutine split_rows

   subroutine rccsd_vvstore_expose(store)
      !! After the last write and its `sync`: the window over the run communicator on this node's rows, with a shared
      !! passive epoch held until `close`. Until then only the node's own rows can be read. Collective over the run on a split
      !! store; nothing on another. The array must not be written afterwards.
      type(trc_rccsd_vvstore_t), intent(inout) :: store

      real(dp), pointer, contiguous :: flat(:)

      if (.not. store%split_ .or. store%exposed_) return
      flat(1:size(store%p, kind=int64)) => store%p
      store%far = win_create(store%run, flat, 8_int64*size(flat, kind=int64))
      call store%far%lock_all()
      call store%run%barrier()
      store%exposed_ = .true.
   end subroutine rccsd_vvstore_expose

   function rccsd_vvstore_any(store, flag) result(anyone)
      !! True when `flag` is true on some rank that a `close` of the store waits for: the run of a split store, else the node.
      !! Collective over them
      type(trc_rccsd_vvstore_t), intent(in) :: store
      logical, intent(in) :: flag
      logical :: anyone

      integer(int32) :: n(1)

      n(1) = merge(1_int32, 0_int32, flag)
      if (store%split_) then
         call allreduce(store%run, n, op=MPI_MAX)
      else
         call allreduce(store%node, n, op=MPI_MAX)
      end if
      anyone = n(1) > 0
   end function rccsd_vvstore_any

   subroutine rccsd_vvstore_sync(store)
      !! Publishes every rank's writes to the others: the writer's `win%sync()`, a barrier of the node, the reader's. A no-op
      !! on a store that is not open. Collective over the node: every rank of it calls it, writers or not.
      type(trc_rccsd_vvstore_t), intent(inout) :: store

      if (.not. store%open_) return
      call store%win%sync()
      call store%node%barrier()
      call store%win%sync()
   end subroutine rccsd_vvstore_sync

   subroutine rccsd_vvstore_close(store)
      !! Frees the window and the node communicator, collective over the node (over the run when the store is split: no rank may
      !! still be reading another node's rows); idempotent, and safe on a store that was never opened (then nothing is called). The
      !! pointer is nullified here, as `win%finalize` leaves it dangling.
      type(trc_rccsd_vvstore_t), intent(inout) :: store

      if (.not. store%open_) return
      if (store%exposed_) then
         call store%far%unlock_all()
         call store%far%finalize()
      end if
      if (store%split_) call store%run%finalize()
      if (allocated(store%row1)) deallocate (store%row1)
      if (allocated(store%target_)) deallocate (store%target_)
      store%exposed_ = .false.
      store%split_ = .false.
      store%inode_ = 1
      store%nnode_ = 1
      nullify (store%p)
      call store%win%finalize()
      call store%node%finalize()
      store%nv = 0
      store%naux = 0
      store%rank_ = 0
      store%size_ = 1
      store%open_ = .false.
   end subroutine rccsd_vvstore_close

   function rccsd_vvstore_host_available(store, cap) result(bytes)
      !! The host memory available on this node (MemAvailable of /proc/meminfo, read by node rank 0 as plain Fortran text and
      !! shared with the node by one allreduce), the same on every rank of the node; -1 when it cannot be read (no such file).
      !! `cap` above 0 stands in for it (test hook). Collective over the node: every rank of it calls this.
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer(int64), intent(in), optional :: cap
      integer(int64) :: bytes

      real(dp) :: x

      x = -1.0_dp
      if (store%rank_ == 0) then
         x = real(rccsd_vvstore_meminfo_available(), dp)
         if (present(cap)) then
            if (cap > 0) x = real(cap, dp)
         end if
      end if
      call allreduce(store%node, x, op=MPI_MAX)
      bytes = nint(x, int64)
   end function rccsd_vvstore_host_available

   subroutine rccsd_vvstore_node_memory(comm, avail, nsize, nnode, node_color)
      !! The host memory available on THIS rank's node (MemAvailable of /proc/meminfo, read by the node's first rank and shared by
      !! one allreduce over the node; -1 when it cannot be read) and the number of ranks of `comm` on that node, on every rank.
      !! For a decision about arrays every rank of a node would hold at once. Collective over `comm`: a split into node
      !! communicators, the allreduce over the node, the split freed. No window is needed (`rccsd_vvstore_host_available` reads the
      !! open store's node). `nnode`: the number of nodes of `comm`; `node_color`: the test hook of `rccsd_vvstore_open`
      type(comm_t), intent(in) :: comm
      integer(int64), intent(out) :: avail
      integer, intent(out) :: nsize
      integer, intent(out), optional :: nnode
      integer, intent(in), optional :: node_color

      type(comm_t) :: node
      real(dp) :: x
      integer(int32) :: n(1)

      call node_of(comm, node, node_color)
      nsize = node%size()
      x = -1.0_dp
      if (node%rank() == 0) x = real(rccsd_vvstore_meminfo_available(), dp)
      call allreduce(node, x, op=MPI_MAX)
      avail = nint(x, int64)
      if (present(nnode)) then
         n(1) = merge(1_int32, 0_int32, node%rank() == 0)
         call allreduce(comm, n, op=MPI_SUM)
         nnode = int(n(1))
      end if
      call node%finalize()
   end subroutine rccsd_vvstore_node_memory

   function rccsd_vvstore_meminfo_available() result(bytes)
      !! MemAvailable of /proc/meminfo in bytes, -1 when the file or the line is not there (the one reader: the (T) amplitude
      !! store, trc_rccsd_t2store, calls it too)
      integer(int64) :: bytes

      character(len=128) :: line
      integer :: unit, ios
      integer(int64) :: kb

      bytes = -1_int64
      open (newunit=unit, file="/proc/meminfo", status="old", action="read", iostat=ios)
      if (ios /= 0) return
      do
         read (unit, "(a)", iostat=ios) line
         if (ios /= 0) exit
         if (line(1:13) == "MemAvailable:") then
            read (line(14:), *, iostat=ios) kb
            if (ios == 0) bytes = kb*1024_int64
            exit
         end if
      end do
      close (unit)
   end function rccsd_vvstore_meminfo_available

   subroutine fetch(store, nrow, row0, p0, np, ld, tile)
      !! The one reader of a split store: tile(a + nv (r-1), q) = (vv|P) row a + nv (row0+r-2), column p0+q-1, for r = 1..nrow
      !! and q = 1..np, in an array of leading dimension `ld`. The gets are posted before the copy of the node's own rows, so
      !! they travel meanwhile; the flush at the end completes them. Rows of another node need `expose` (the build's own tiles
      !! are its node's). Not collective.
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0, p0, np, ld
      real(dp), intent(inout), asynchronous :: tile(ld, np)

      call post_far(store, nrow, row0, p0, np, ld, tile)
      call copy_near(store, nrow, row0, p0, np, ld, tile)
      call land_far(store, nrow, row0)
   end subroutine fetch

   subroutine post_far(store, nrow, row0, p0, np, ld, tile)
      !! The gets of `fetch` for the rows of the other nodes; `land_far` for the same rows completes them
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0, p0, np, ld
      real(dp), intent(inout), asynchronous :: tile(ld, np)

      integer :: n, lo, hi, q, num, at
      integer(int64) :: from, rows

      do n = 1, store%nnode_
         if (n == store%inode_) cycle
         lo = max(row0, store%row1(n))
         hi = min(row0 + nrow, store%row1(n + 1)) - 1
         if (lo > hi) cycle
         if (.not. store%exposed_) error stop "trc_rccsd_vvstore: a row of another node was read before expose"
         num = store%nv*(hi - lo + 1)
         at = 1 + store%nv*(lo - row0)
         rows = int(store%nv, int64)*int(store%row1(n + 1) - store%row1(n), int64)
         from = int(store%nv, int64)*int(lo - store%row1(n), int64) + rows*int(p0 - 1, int64)
         do q = 1, np
            call store%far%get_dp(store%target_(n), from + rows*int(q - 1, int64), num, tile(at, q))
         end do
      end do
   end subroutine post_far

   subroutine copy_near(store, nrow, row0, p0, np, ld, tile)
      !! The rows of `fetch` that this node holds, from its window
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0, p0, np, ld
      real(dp), intent(inout) :: tile(ld, np)

      integer :: lo, hi, q, num, at
      integer(int64) :: from

      lo = max(row0, store%row1(store%inode_))
      hi = min(row0 + nrow, store%row1(store%inode_ + 1)) - 1
      if (lo > hi) return
      num = store%nv*(hi - lo + 1)
      at = store%nv*(lo - row0)
      from = int(store%nv, int64)*int(lo - store%row1(store%inode_), int64)
      do q = 1, np
         tile(at + 1:at + num, q) = store%p(from + 1:from + num, p0 + q - 1)
      end do
   end subroutine copy_near

   subroutine land_far(store, nrow, row0)
      !! Completes the gets `post_far` made for these rows: a flush of each node that holds some of them
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0

      integer :: n

      do n = 1, store%nnode_
         if (n == store%inode_) cycle
         if (max(row0, store%row1(n)) < min(row0 + nrow, store%row1(n + 1))) call store%far%flush(store%target_(n))
      end do
   end subroutine land_far

   subroutine rccsd_vvstore_post(store, nrow, row0, tile)
      !! Starts `rccsd_vvstore_gather` on a split store: the rows of the other nodes are on their way when this returns, and
      !! `rccsd_vvstore_land` with the same arguments finishes the tile. Between the two `tile` is neither read, written nor
      !! freed. Nothing on a store that is not split.
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0
      real(dp), intent(inout), asynchronous :: tile(store%nv*nrow, store%naux)

      if (store%split_) call post_far(store, nrow, row0, 1, store%naux, store%nv*nrow, tile)
   end subroutine rccsd_vvstore_post

   subroutine rccsd_vvstore_land(store, nrow, row0, tile)
      !! The end of `rccsd_vvstore_post`: `tile` is then what `rccsd_vvstore_gather` makes it. Nothing on a store that is not
      !! split
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0
      real(dp), intent(inout), asynchronous :: tile(store%nv*nrow, store%naux)

      if (.not. store%split_) return
      call copy_near(store, nrow, row0, 1, store%naux, store%nv*nrow, tile)
      call land_far(store, nrow, row0)
   end subroutine rccsd_vvstore_land

   subroutine rccsd_vvstore_gather(store, nrow, row0, tile)
      !! tile(a + nv (r-1), P) = (vv|P) row a + nv (row0+r-2), r = 1..nrow, all P (`rccsd_vvtile_gather`)
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0
      real(dp), intent(out) :: tile(store%nv*nrow, store%naux)

      if (store%split_) then
         call fetch(store, nrow, row0, 1, store%naux, store%nv*nrow, tile)
         return
      end if
      call rccsd_vvtile_gather(store%nv, nrow, row0, store%naux, store%p, tile)
   end subroutine rccsd_vvstore_gather

   subroutine rccsd_vvstore_scatter(store, nrow, row0, p0, np, tile)
      !! The inverse for the columns p0..p0+np-1 (`rccsd_vvtile_scatter`): the writes of one rank into rows and columns that
      !! no other rank writes between two `sync`s. On a split store the rows are the node's own (`first_row` to `last_row`)
      type(trc_rccsd_vvstore_t), intent(inout) :: store
      integer, intent(in) :: nrow, row0, p0, np
      real(dp), intent(in) :: tile(store%nv*nrow, np)

      integer :: q
      integer(int64) :: at

      if (store%split_) then
         if (row0 < store%first_row() .or. row0 + nrow - 1 > store%last_row()) then
            error stop "trc_rccsd_vvstore: a write into the rows of another node"
         end if
         at = int(store%nv, int64)*int(row0 - store%first_row(), int64)
         do q = 1, np
            store%p(at + 1:at + store%nv*nrow, p0 + q - 1) = tile(:, q)
         end do
         return
      end if
      call rccsd_vvtile_scatter(store%nv, nrow, row0, p0, np, store%naux, tile, store%p)
   end subroutine rccsd_vvstore_scatter

   subroutine rccsd_vvstore_columns(store, nrow, row0, p0, p1, tile)
      !! The columns p0..p1 of the rows row0.. of (vv|P) into the packed `tile` (`rccsd_vvtile_columns`): a send goes a
      !! block of columns at a time
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrow, row0, p0, p1
      real(dp), intent(inout) :: tile(store%nv*nrow, store%naux)

      if (store%split_) then
         if (p1 >= p0) call fetch(store, nrow, row0, p0, p1 - p0 + 1, store%nv*nrow, tile(1, p0))
         return
      end if
      call rccsd_vvtile_columns(store%nv, nrow, row0, store%naux, p0, p1, store%p, tile)
   end subroutine rccsd_vvstore_columns

   subroutine rccsd_vvstore_pblock(store, p0, p1, panel)
      !! The columns p0..p1 of (vv|P), all rows, into the packed `panel` (`rccsd_vvtile_pblock`): what the streamed (T) sends
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: p0, p1
      real(dp), intent(inout) :: panel(store%nv*store%nv, p1 - p0 + 1)

      if (store%split_) then
         call fetch(store, store%nv, 1, p0, p1 - p0 + 1, store%nv*store%nv, panel)
         return
      end if
      call rccsd_vvtile_pblock(store%nv, store%naux, p0, p1, store%p, panel)
   end subroutine rccsd_vvstore_pblock

   subroutine rccsd_vvstore_runs(store, nrun, runs, ncol, rows)
      !! The slab form's raw rows from the store (`rccsd_vvtile_runs`)
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nrun, ncol
      integer, intent(in) :: runs(3, nrun)  !! (first virtual, count, first column of `rows` minus 1) of each run
      real(dp), intent(inout) :: rows(store%nv*ncol, store%naux)

      integer :: k

      if (store%split_) then
         do k = 1, nrun
            if (runs(2, k) <= 0) cycle
            call fetch(store, runs(2, k), runs(1, k), 1, store%naux, store%nv*ncol, rows(1 + store%nv*runs(3, k), 1))
         end do
         return
      end if
      call rccsd_vvtile_runs(store%nv, store%naux, nrun, runs, store%p, ncol, rows)
   end subroutine rccsd_vvstore_runs

   subroutine rccsd_vvstore_copy_out(store, dst)
      !! dst = (vv|P), the private copy of one rank (the (T) reads a private array on the device)
      type(trc_rccsd_vvstore_t), intent(in) :: store
      real(dp), intent(out) :: dst(store%nv*store%nv, store%naux)

      if (store%split_) then
         call fetch(store, store%nv, 1, 1, store%naux, store%nv*store%nv, dst)
         return
      end if
      dst = store%p
   end subroutine rccsd_vvstore_copy_out

   subroutine rccsd_vvstore_ovvv(store, nov, b_ov, ovvv)
      !! ovvv(ia, bc) = sum_P b_ov(ia, P) (vv|P)(bc, P), the host GEMM of `fill_ovvv` with the store as the right factor
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nov
      real(dp), intent(in) :: b_ov(nov, store%naux)
      real(dp), intent(inout) :: ovvv(nov, store%nv*store%nv)

      real(dp), allocatable :: panel(:, :)
      integer :: nv2, p0, np, npmax

      if (store%split_) then
         ! a panel of auxiliary functions at a time, summed: no whole (vv|P) on this rank
         nv2 = store%nv*store%nv
         npmax = int(max(1_int64, min(int(store%naux, int64), PANEL_ELEMENTS/int(nv2, int64))))
         allocate (panel(nv2, npmax))
         ovvv = 0.0_dp
         do p0 = 1, store%naux, npmax
            np = min(npmax, store%naux - p0 + 1)
            call fetch(store, store%nv, 1, p0, np, nv2, panel)
            call pic_gemm_x("N", "T", nov, nv2, np, 1.0_dp, b_ov(:, p0:p0 + np - 1), nov, panel, nv2, 1.0_dp, ovvv, nov)
         end do
         return
      end if
      call pic_gemm_x("N", "T", nov, store%nv*store%nv, store%naux, 1.0_dp, b_ov, nov, store%p, store%nv*store%nv, 0.0_dp, &
                      ovvv, nov)
   end subroutine rccsd_vvstore_ovvv

end module trc_rccsd_vvstore
