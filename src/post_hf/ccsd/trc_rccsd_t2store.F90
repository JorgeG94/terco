module trc_rccsd_t2store
   !!
   !! One host copy of the converged CCSD amplitudes t2 per NODE, in an MPI shared-memory window, in the layout the
   !! perturbative triples want. The (T) at large size cannot keep the whole t2 (o^2 v^2 doubles) and its repack on a
   !! device: the amplitudes wait here, on the host, once per node (not once per rank), and a consumer pulls from it, block
   !! by block, what its tile needs: a pair block t2(o3, o2, :, :), or a panel of columns of the last virtual index.
   !!
   !! LAYOUT. Pair-major, `t2p(w, f, o3, o2) = t2(o3, o2, w, f)`: for one ordered occupied pair (o3, o2) the v x v block
   !! t2(o3, o2, :, :) is ONE contiguous run, and the slab of the last virtual index f = b0..b1 of a rank is the contiguous
   !! run of v nb elements inside it. The memory is one 2-D window array `p(v v, o o)` with `p(w + v (f-1), o3 + o (o2-1))`
   !! = t2(o3, o2, w, f): both extents are 64-bit when allocated and must be default integers (`rccsd_t2store_dims_ok`: v^2
   !! and o^2 at most 2^31-1), so no index of this module overflows; the element count o^2 v^2 may be any 64-bit number.
   !! Native order (i, j, a, b) is what every other part of the CCSD uses: `put_slab` and `get_panel` convert, on the host.
   !!
   !! THE POINTER NEVER LEAVES THIS MODULE, as in trc_rccsd_vvstore: a private `real(dp), pointer, contiguous` component
   !! that pic-mpi's `win_allocate_shared` fills, host only, never named in an OpenACC clause, never mapped. Readers hand
   !! out copies (`get_pair`, `get_pairs`, `get_panel`) into the caller's own arrays.
   !!
   !! COLLECTIVE CALLS. `open` (over the run communicator, then the node), `sync`, `close`, `fill_from_whole` (node) and
   !! `fill_from_slabs` (run) are collective: every rank of that communicator calls them in the same order. Nothing in this
   !! module has an internal `contains` procedure (an NVHPC 26.5 + HPC-X defect with collective calls in one). `close` is
   !! idempotent and safe on a store never opened. `open` does not fill the window; a consumer reads only what a fill wrote.
   !!
   !! NODES. The node is the communicator `comm%split()` gives (the ranks sharing memory), or, as a TEST HOOK, the
   !! `comm%split_by(node_color)` the caller asks for (the tests make fake nodes out of ranks of one real one). Each rank
   !! records the run-communicator rank of its node's first rank (`leader`); with one allgather over the run communicator
   !! every rank knows every rank's node, which is all the exchange schedule needs.
   !!
   !! FILLING. After the solve the amplitudes may be
   !!   whole on every rank (today)  `fill_from_whole`: each rank of a node writes its share of the columns f from its own
   !!                                t2; no message at all
   !!   slabs, rank r owning f = b0..b1  `fill_from_slabs`: a partition of 1..v over ALL ranks of the run. Each rank writes
   !!                                its slab into its own node's window; for every OTHER node it sends the slab to exactly
   !!                                one rank of that node, `rccsd_t2store_route(leaders, slab, node)` (the member
   !!                                `mod(slab, members)` of that node, so the receiving is spread over the node's ranks);
   !!                                that rank receives it into a host buffer and writes it with `put_slab`.
   !!                                DEADLOCK-FREE: a rank first posts ALL its sends non-blocking (each reads the caller's
   !!                                slab; nothing waits on them yet), then receives the slabs routed to it one at a time in
   !!                                ascending slab order with blocking receives, then waits for its sends. A receive waits
   !!                                only for a send that was posted before its sender began receiving, so no cycle of
   !!                                waits exists. A message above `chunk` elements (default 2^30, one 32-bit MPI count)
   !!                                goes in pieces of that size on one tag (MPI keeps the order of a pair and tag).
   !! slabs of the slab route's zig-zag layout (two runs per rank, `trc_rccsd_dslab_t`)  `fill_from_blocks`: the same exchange, the
   !!                                runs of all ranks covering 1..v in any rank order. `pair_gap` then tests the pair symmetry
   !!                                t2(i,j,a,b) = t2(j,i,b,a) in the window, each rank of a node reading its share of the pairs
   !!                                (a (T) that has no whole t2 to test needs this: the halves of a pair are on different ranks)
   !! Both end with `sync` on every node. The window bytes are 8 o^2 v^2 per node, the receive buffer 8 o^2 v nb of the
   !! largest slab per receiving rank.
   !!
   !! HOST MEMORY. `open` checks MemAvailable of the node against the window plus the receive buffers its ranks will allocate
   !! (per rank the largest slab from another node routed to it, `cols_of_rank`; none on one node)
   !! (`rccsd_vvstore_meminfo_available`, the same reader as the (vv|P) store) and refuses, agreed over the run
   !! communicator, with a non-blank `reason`, before anything is allocated. /dev/shm itself is not checked.
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, win_t, win_allocate_shared, allreduce, allgather, bcast, isend, recv, request_t, waitall, &
                          MPI_MAX, MPI_SUM
   use pic_strings, only: to_string
   use trc_rccsd_layout, only: trc_rccsd_dslab_t
   use trc_rccsd_vvstore, only: rccsd_vvstore_meminfo_available
   implicit none
   private

   public :: trc_rccsd_t2store_t, trc_rccsd_t2store_hooks_t, T2STORE_RESERVE_BYTES
   public :: rccsd_t2store_open, rccsd_t2store_sync, rccsd_t2store_close
   public :: rccsd_t2store_put_slab, rccsd_t2store_get_pair, rccsd_t2store_get_pairs, rccsd_t2store_get_panel
   public :: rccsd_t2store_get_panel_pairs, rccsd_t2store_get_orbital
   public :: rccsd_t2store_fill_from_whole, rccsd_t2store_fill_from_slabs, rccsd_t2store_fill_from_blocks
   public :: rccsd_t2store_pair_gap
   public :: rccsd_t2store_elements, rccsd_t2store_dims_ok, rccsd_t2store_block, rccsd_t2store_route, rccsd_t2store_inbound
   public :: rccsd_t2store_node_bytes

   integer(int64), parameter :: MSG_CHUNK = 2_int64**30  !! doubles per message (MPI counts are 32-bit), as RI-MP2's ring
   integer, parameter :: SLAB_TAG = 7301  !! the tag of every slab message

   integer(int64), parameter :: T2STORE_RESERVE_BYTES = 268435456_int64
   !! Host memory `open` leaves free beyond the window and the receive buffers (the same 256 MiB margin as the private
   !! copy of (vv|P) in trc_rccsd_ints, which keeps its constant private): MemAvailable equal to the window is not enough

   type :: trc_rccsd_t2store_hooks_t
      !! Test hooks of `open`, bundled to keep its argument count down
      integer :: node_color = -1          !! 0 or more: the node is the ranks of equal color (fake nodes in a one-node test)
      integer(int64) :: avail_cap = 0_int64  !! above 0: stands in for the node's MemAvailable, in bytes
   end type trc_rccsd_t2store_hooks_t

   type :: trc_rccsd_t2store_t
      !! The node communicator, the window and the array, with the sizes it was opened for
      type(comm_t), private :: node       !! the single-node communicator of the ranks sharing the window
      type(win_t), private :: win         !! the window; its memory is `p`
      real(dp), pointer, contiguous, private :: p(:, :) => null()
      !! the (v v, o o) array, the same memory on every rank of the node
      integer :: no = 0                   !! occupied orbitals
      integer :: nv = 0                   !! virtual orbitals
      integer, private :: rank_ = 0       !! this rank in `node`
      integer, private :: size_ = 1       !! ranks sharing the window
      integer, private :: leader_ = 0     !! the rank in the run communicator of node rank 0
      integer, private :: run_rank_ = -1  !! this rank in the communicator `open` was given
      integer, private :: run_size_ = 0   !! the size of that communicator
      integer(int64) :: buffer_bytes = 0_int64  !! this rank's receive buffer as `open` charged it (`cols_of_rank`)
      logical, private :: open_ = .false.  !! the window exists on this rank
   contains
      procedure :: is_open => store_is_open
      procedure :: node_rank => store_node_rank
      procedure :: node_size => store_node_size
      procedure :: leader => store_leader
   end type trc_rccsd_t2store_t

contains

   pure function store_is_open(store) result(open)
      !! The window exists on this rank
      class(trc_rccsd_t2store_t), intent(in) :: store
      logical :: open

      open = store%open_
   end function store_is_open

   pure function store_node_rank(store) result(r)
      !! This rank in the node communicator (0 when not open)
      class(trc_rccsd_t2store_t), intent(in) :: store
      integer :: r

      r = store%rank_
   end function store_node_rank

   pure function store_node_size(store) result(n)
      !! The ranks sharing the window (1 when not open)
      class(trc_rccsd_t2store_t), intent(in) :: store
      integer :: n

      n = store%size_
   end function store_node_size

   pure function store_leader(store) result(r)
      !! The rank, in the communicator the store was opened over, of the first rank of this node
      class(trc_rccsd_t2store_t), intent(in) :: store
      integer :: r

      r = store%leader_
   end function store_leader

   pure function rccsd_t2store_elements(no, nv) result(n)
      !! o^2 v^2 in 64 bits: the number of doubles of t2
      integer, intent(in) :: no, nv
      integer(int64) :: n

      n = int(no, int64)*int(no, int64)*int(nv, int64)*int(nv, int64)
   end function rccsd_t2store_elements

   pure function rccsd_t2store_node_bytes(no, nv) result(n)
      !! The bytes of the window, per node
      integer, intent(in) :: no, nv
      integer(int64) :: n

      n = 8_int64*rccsd_t2store_elements(no, nv)
   end function rccsd_t2store_node_bytes

   pure function rccsd_t2store_dims_ok(no, nv) result(ok)
      !! Both extents of the window array, v^2 and o^2, must be default integers
      integer, intent(in) :: no, nv
      logical :: ok

      ok = no >= 1 .and. nv >= 1
      if (ok) ok = int(nv, int64)*int(nv, int64) <= int(huge(0_int32), int64) .and. &
                   int(no, int64)*int(no, int64) <= int(huge(0_int32), int64)
   end function rccsd_t2store_dims_ok

   pure subroutine rccsd_t2store_block(n, parts, part, f0, f1)
      !! The contiguous block of 1..n that part `part` (0-based) of `parts` owns: the first mod(n, parts) parts get one more.
      !! An empty block is f1 = f0 - 1 (more parts than n).
      integer, intent(in) :: n, parts, part
      integer, intent(out) :: f0, f1

      integer :: base, extra

      base = n/parts
      extra = mod(n, parts)
      f0 = part*base + min(part, extra) + 1
      f1 = f0 + base + merge(1, 0, part < extra) - 1
   end subroutine rccsd_t2store_block

   pure function rccsd_t2store_route(leaders, slab, node) result(rank)
      !! The rank that receives the slab of rank `slab` on the node whose first rank is `node`: member mod(slab, members) of
      !! that node, its members in ascending rank. `leaders(r+1)` is the first rank of rank r's node. 0-based ranks. -1 if
      !! `node` is no node's first rank.
      integer, intent(in) :: leaders(:)
      integer, intent(in) :: slab, node
      integer :: rank

      integer :: m, k, r

      rank = -1
      m = count(leaders == node)
      if (m == 0) return
      k = mod(slab, m)
      do r = 0, size(leaders) - 1
         if (leaders(r + 1) /= node) cycle
         if (k == 0) then
            rank = r
            return
         end if
         k = k - 1
      end do
   end function rccsd_t2store_route

   pure subroutine rccsd_t2store_inbound(leaders, me, n, slabs)
      !! The slabs rank `me` receives, ascending: those of the ranks on OTHER nodes that are routed to it. `n` of them.
      integer, intent(in) :: leaders(:)
      integer, intent(in) :: me
      integer, intent(out) :: n
      integer, intent(out) :: slabs(size(leaders))

      integer :: s

      n = 0
      slabs = -1
      do s = 0, size(leaders) - 1
         if (leaders(s + 1) == leaders(me + 1)) cycle
         if (rccsd_t2store_route(leaders, s, leaders(me + 1)) /= me) cycle
         n = n + 1
         slabs(n) = s
      end do
   end subroutine rccsd_t2store_inbound

   subroutine rccsd_t2store_open(store, comm, no, nv, reason, extra, hooks, cols_of_rank)
      !! Opens the window for t2(no, no, nv, nv): the node communicator, the host-memory check, the shared allocation (not
      !! filled), then one `sync` so every rank has mapped it before any writes. Collective over `comm` and then over the
      !! node. A store that is open is closed first (collective too). `reason` is blank on success; it is not blank, on
      !! every rank of `comm` alike, when the sizes are not allowed (`rccsd_t2store_dims_ok`) or when a node's MemAvailable is
      !! below the window, plus per rank one receive buffer and `extra` bytes (what the caller allocates on the host
      !! afterwards, e.g. its staging), plus `T2STORE_RESERVE_BYTES`: MemAvailable equal to the window does not pass. Nothing
      !! is allocated then. MemAvailable unreadable passes. `hooks` is for tests.
      !! The receive buffer is charged from `cols_of_rank` (the columns of the slab of each rank of `comm`, the same array on
      !! every rank; absent: no buffer), exactly what the fills allocate: per rank the largest slab routed to it by
      !! `rccsd_t2store_route` from ANOTHER node, so none on a single node. `store%buffer_bytes` is this rank's charge.
      type(trc_rccsd_t2store_t), intent(inout) :: store
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: no, nv
      character(len=*), intent(out) :: reason
      integer(int64), intent(in), optional :: extra
      type(trc_rccsd_t2store_hooks_t), intent(in), optional :: hooks
      integer, intent(in), optional :: cols_of_rank(:)

      integer(int64) :: need, avail, buffer, slab_bytes
      integer(int32) :: flag(1)
      integer(int32) :: lead
      real(dp) :: x(1), total(1)
      integer :: cols, nin, s
      integer, allocatable :: leaders(:), inbound(:)

      call rccsd_t2store_close(store)
      reason = ""
      if (.not. rccsd_t2store_dims_ok(no, nv)) then
         reason = "trc_rccsd_t2store: v^2 or o^2 does not fit a default integer (o "//to_string(no)//", v "//to_string(nv)//")"
      end if
      ! the sizes are the same on every rank (the caller agrees them), so this return is collective-consistent
      if (len_trim(reason) > 0) return
      store%node = comm%split()
      if (present(hooks)) then
         if (hooks%node_color >= 0) then
            call store%node%finalize()
            store%node = comm%split_by(hooks%node_color)
         end if
      end if
      store%rank_ = store%node%rank()
      store%size_ = store%node%size()
      store%run_rank_ = comm%rank()
      store%run_size_ = comm%size()
      lead = int(comm%rank(), int32)
      call bcast(store%node, lead, 1_int32, 0_int32)
      store%leader_ = int(lead)
      cols = 0
      if (present(cols_of_rank)) then
         ! the slabs this rank receives are those of the other nodes' ranks routed to it (`fill_from_slabs` and
         ! `fill_from_blocks` allocate the largest one): the leaders of all ranks are one allgather, every rank calls it
         allocate (leaders(comm%size()), inbound(comm%size()))
         call gather_ints(comm, store%leader_, leaders)
         cols = 0
         if (size(cols_of_rank) == comm%size()) then
            call rccsd_t2store_inbound(leaders, comm%rank(), nin, inbound)
            do s = 1, nin
               cols = max(cols, cols_of_rank(inbound(s) + 1))
            end do
         end if
      end if
      slab_bytes = 8_int64*int(no, int64)*int(no, int64)*int(nv, int64)*int(cols, int64)
      store%buffer_bytes = slab_bytes
      buffer = slab_bytes
      if (present(extra)) buffer = buffer + max(extra, 0_int64)
      ! the node's buffers: the sum over its ranks (they differ with `cols_of_rank`)
      total(1) = real(buffer, dp)
      call allreduce(store%node, total, op=MPI_SUM)
      need = rccsd_t2store_node_bytes(no, nv) + nint(total(1), int64) + T2STORE_RESERVE_BYTES
      x(1) = -1.0_dp
      if (store%rank_ == 0) then
         x(1) = real(rccsd_vvstore_meminfo_available(), dp)
         if (present(hooks)) then
            if (hooks%avail_cap > 0) x(1) = real(hooks%avail_cap, dp)
         end if
      end if
      call allreduce(store%node, x, op=MPI_MAX)
      avail = nint(x(1), int64)
      flag(1) = 0
      if (avail >= 0 .and. avail < need) then
         flag(1) = 1
         reason = "trc_rccsd_t2store: this node has "//to_string(avail)//" bytes of host memory available and the amplitude "// &
                  "store needs "//to_string(need)//" (window "//to_string(rccsd_t2store_node_bytes(no, nv))//" plus "// &
                  to_string(nint(total(1), int64))//" bytes of buffers of "//to_string(store%size_)//" ranks plus a reserve of "// &
                  to_string(T2STORE_RESERVE_BYTES)//")"
      end if
      call allreduce(comm, flag, op=MPI_MAX)
      if (flag(1) /= 0) then
         if (len_trim(reason) == 0) reason = "trc_rccsd_t2store: another node has too little host memory for the store"
         call store%node%finalize()
         store%rank_ = 0
         store%size_ = 1
         store%leader_ = 0
         store%run_rank_ = -1
         store%run_size_ = 0
         store%buffer_bytes = 0_int64
         return
      end if
      store%no = no
      store%nv = nv
      call win_allocate_shared(store%node, int(nv, int64)*int(nv, int64), int(no, int64)*int(no, int64), store%p, store%win)
      store%open_ = .true.
      call rccsd_t2store_sync(store)
   end subroutine rccsd_t2store_open

   subroutine rccsd_t2store_sync(store)
      !! Publishes every rank's writes to the others: the writer's `win%sync()`, a barrier of the node, the reader's. A no-op
      !! on a store that is not open. Collective over the node, writers or not.
      type(trc_rccsd_t2store_t), intent(inout) :: store

      if (.not. store%open_) return
      call store%win%sync()
      call store%node%barrier()
      call store%win%sync()
   end subroutine rccsd_t2store_sync

   subroutine rccsd_t2store_close(store)
      !! Frees the window and the node communicator, collective over the node; idempotent, and safe on a store never opened
      type(trc_rccsd_t2store_t), intent(inout) :: store

      if (.not. store%open_) return
      nullify (store%p)
      call store%win%finalize()
      call store%node%finalize()
      store%no = 0
      store%nv = 0
      store%rank_ = 0
      store%size_ = 1
      store%leader_ = 0
      store%run_rank_ = -1
      store%run_size_ = 0
      store%buffer_bytes = 0_int64
      store%open_ = .false.
   end subroutine rccsd_t2store_close

   pure function range_ok(store, f0, f1) result(ok)
      !! The store is open and f0..f1 lies inside 1..v (an empty range, f1 = f0 - 1, is fine)
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: f0, f1
      logical :: ok

      ok = store%open_
      if (ok) ok = f0 >= 1 .and. f1 <= store%nv .and. f1 >= f0 - 1
   end function range_ok

   subroutine rccsd_t2store_put_slab(store, b0, b1, slab, ok)
      !! The columns f = b0..b1 of every pair from `slab(i, j, a, f-b0+1)`, terco's native order, into pair-major. Local:
      !! no communication; ranks of a node write disjoint column ranges between two `sync`s. b1 = b0 - 1 writes nothing.
      !! `ok` is false, and nothing is touched, when the store is not open or b0..b1 is outside 1..v.
      type(trc_rccsd_t2store_t), intent(inout) :: store
      integer, intent(in) :: b0, b1
      real(dp), intent(in) :: slab(store%no, store%no, store%nv, b1 - b0 + 1)
      logical, intent(out) :: ok

      ok = range_ok(store, b0, b1)
      if (.not. ok) return
      call slab_to_window(store%no*store%no, store%nv, b0, b1 - b0 + 1, slab, store%p)
   end subroutine rccsd_t2store_put_slab

   subroutine slab_to_window(npair, nv, b0, nb, slab, window)
      !! window(w + nv (b0+f-2), c) = slab(c, w, f): the transpose of an (o^2, v) matrix per column f, in tiles so that both
      !! the strided side and the contiguous side stay in cache (a plain loop was 0.7 GB/s on the host)
      integer, intent(in) :: npair, nv, b0, nb
      real(dp), intent(in) :: slab(npair, nv, nb)
      real(dp), intent(inout) :: window(nv*nv, npair)

      integer, parameter :: TILE = 32
      integer :: f, w0, c0, w, c

      do f = 1, nb
         do c0 = 1, npair, TILE
            do w0 = 1, nv, TILE
               do c = c0, min(c0 + TILE - 1, npair)
                  do w = w0, min(w0 + TILE - 1, nv)
                     window(w + nv*(b0 + f - 2), c) = slab(c, w, f)
                  end do
               end do
            end do
         end do
      end do
   end subroutine slab_to_window

   subroutine window_to_panel(npair, nv, f0, nb, window, panel)
      !! panel(c, w, f) = window(w + nv (f0+f-2), c): the inverse, tiled the same way
      integer, intent(in) :: npair, nv, f0, nb
      real(dp), intent(in) :: window(nv*nv, npair)
      real(dp), intent(out) :: panel(npair, nv, nb)

      integer, parameter :: TILE = 32
      integer :: f, w0, c0, w, c

      do f = 1, nb
         do c0 = 1, npair, TILE
            do w0 = 1, nv, TILE
               do c = c0, min(c0 + TILE - 1, npair)
                  do w = w0, min(w0 + TILE - 1, nv)
                     panel(c, w, f) = window(w + nv*(f0 + f - 2), c)
                  end do
               end do
            end do
         end do
      end do
   end subroutine window_to_panel

   pure function pair_ok(store, o3, o2) result(ok)
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: o3, o2
      logical :: ok

      ok = store%open_
      if (ok) ok = o3 >= 1 .and. o3 <= store%no .and. o2 >= 1 .and. o2 <= store%no
   end function pair_ok

   subroutine rccsd_t2store_get_pair(store, o3, o2, block, ok)
      !! block(w, f) = t2(o3, o2, w, f): one contiguous run of the window. `ok` is false, `block` untouched, when the store
      !! is not open or the pair is outside 1..o
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: o3, o2
      real(dp), intent(out) :: block(store%nv, store%nv)
      logical, intent(out) :: ok

      integer :: col

      ok = pair_ok(store, o3, o2)
      if (.not. ok) return
      col = o3 + store%no*(o2 - 1)
      call copy_run(int(store%nv, int64)*store%nv, store%p(:, col), block)
   end subroutine rccsd_t2store_get_pair

   subroutine copy_run(n, src, dst)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: src(n)
      real(dp), intent(out) :: dst(n)

      dst = src
   end subroutine copy_run

   subroutine rccsd_t2store_get_pairs(store, npair, pairs, blocks, ok)
      !! blocks(:, :, k) = the v x v block of the ordered pair (pairs(1, k), pairs(2, k)); `ok` false when any pair is bad
      !! (or the store is not open), the blocks before it written
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: npair
      integer, intent(in) :: pairs(2, npair)
      real(dp), intent(out) :: blocks(store%nv, store%nv, npair)
      logical, intent(out) :: ok

      integer :: k

      ok = store%open_
      do k = 1, npair
         if (.not. ok) return
         call rccsd_t2store_get_pair(store, pairs(1, k), pairs(2, k), blocks(:, :, k), ok)
      end do
   end subroutine rccsd_t2store_get_pairs

   subroutine rccsd_t2store_get_panel(store, f0, f1, panel, ok)
      !! panel(i, j, a, f-f0+1) = t2(i, j, a, f) for f = f0..f1: the last-index panel of all pairs back in native order (a
      !! transposing copy: for verification; the consumers read `get_panel_pairs`). `ok` false, nothing read, when the store
      !! is not open or f0..f1 is outside 1..v
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: f0, f1
      real(dp), intent(out) :: panel(store%no, store%no, store%nv, f1 - f0 + 1)
      logical, intent(out) :: ok

      ok = range_ok(store, f0, f1)
      if (.not. ok) return
      call window_to_panel(store%no*store%no, store%nv, f0, f1 - f0 + 1, store%p, panel)
   end subroutine rccsd_t2store_get_panel

   subroutine rccsd_t2store_get_panel_pairs(store, f0, f1, block, ok)
      !! block(w + nv (f-f0), pair) = t2(o3, o2, w, f), pair = o3 + no (o2-1), for f = f0..f1: the same panel in PAIR-MAJOR
      !! order, one contiguous run of v nb doubles per pair (a plain copy, several times faster than the native-order panel).
      !! `ok` false, nothing read, when the store is not open or f0..f1 is outside 1..v
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: f0, f1
      real(dp), intent(out) :: block(store%nv*(f1 - f0 + 1), store%no*store%no)
      logical, intent(out) :: ok

      integer :: c

      ok = range_ok(store, f0, f1)
      if (.not. ok) return
      do c = 1, store%no*store%no
         call copy_run(int(store%nv, int64)*(f1 - f0 + 1), store%p(1 + store%nv*(f0 - 1):store%nv*f1, c), block(:, c))
      end do
   end subroutine rccsd_t2store_get_panel_pairs

   subroutine rccsd_t2store_get_orbital(store, o, block, ok)
      !! block(w + nv (f-1), m) = t2(m, o, w, f) for m = 1..no: the pairs (m, o) of one second occupied index are consecutive
      !! columns of the window, so this is ONE contiguous run of v^2 o doubles (what a slice of the (T) needs). `ok` false,
      !! nothing read, when the store is not open or o is outside 1..no
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: o
      real(dp), intent(out) :: block(store%nv*store%nv, store%no)
      logical, intent(out) :: ok

      ok = pair_ok(store, 1, o)
      if (.not. ok) return
      call copy_run(int(store%nv, int64)*store%nv*store%no, store%p(:, 1 + store%no*(o - 1):store%no*o), block)
   end subroutine rccsd_t2store_get_orbital

   subroutine rccsd_t2store_fill_from_whole(store, t2, ok)
      !! Every rank holds the whole t2: each rank of the node writes its block of the columns f (`rccsd_t2store_block` over
      !! the node) and the node syncs. No message. Collective over the node. `ok` false (nothing written, no sync) on a
      !! store that is not open.
      type(trc_rccsd_t2store_t), intent(inout) :: store
      real(dp), intent(in) :: t2(store%no, store%no, store%nv, store%nv)
      logical, intent(out) :: ok

      integer :: f0, f1

      ok = store%open_
      if (.not. ok) return
      call rccsd_t2store_block(store%nv, store%size_, store%rank_, f0, f1)
      if (f1 >= f0) call rccsd_t2store_put_slab(store, f0, f1, t2(:, :, :, f0:f1), ok)
      call rccsd_t2store_sync(store)
   end subroutine rccsd_t2store_fill_from_whole

   subroutine rccsd_t2store_post(comm, n, x, dest, chunk, reqs, nreq)
      !! x(1:n) to `dest` in pieces of `chunk`, non-blocking; the requests are appended at reqs(nreq+1:)
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: n, chunk
      real(dp), intent(in) :: x(*)
      integer, intent(in) :: dest
      type(request_t), intent(inout) :: reqs(:)
      integer, intent(inout) :: nreq

      integer(int64) :: k, m

      k = 1
      do while (k <= n)
         m = min(chunk, n - k + 1)
         nreq = nreq + 1
         call isend(comm, x(k:k + m - 1), dest, SLAB_TAG, reqs(nreq))
         k = k + m
      end do
   end subroutine rccsd_t2store_post

   subroutine rccsd_t2store_take(comm, n, x, source, chunk)
      !! x(1:n) from `source`, blocking, in pieces of `chunk`
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: n, chunk
      real(dp), intent(inout) :: x(*)
      integer, intent(in) :: source

      integer(int64) :: k, m

      k = 1
      do while (k <= n)
         m = min(chunk, n - k + 1)
         call recv(comm, x(k:k + m - 1), int(m, int32), source, SLAB_TAG)
         k = k + m
      end do
   end subroutine rccsd_t2store_take

   subroutine rccsd_t2store_fill_from_slabs(store, comm, b0, b1, slab, ok, reason, chunk)
      !! Rank r of `comm` owns the columns f = b0..b1 (`slab(i, j, a, f-b0+1)`); over ALL ranks the ranges are a partition
      !! of 1..v in rank order (a rank may own none: b1 = b0 - 1). Each rank writes its slab into its node's window and
      !! sends it to one rank of every other node (module header, FILLING); the receivers write what they get; then every
      !! node syncs. Collective over `comm`, which is the communicator the store was opened over. `ok` is the same on every
      !! rank: false (nothing written or sent) when the ranges are not a partition or a receive buffer cannot be allocated.
      !! TEST HOOK: `chunk` the message piece in elements (default 2^30).
      type(trc_rccsd_t2store_t), intent(inout) :: store
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: b0, b1
      real(dp), intent(in) :: slab(store%no, store%no, store%nv, b1 - b0 + 1)
      logical, intent(out) :: ok
      character(len=*), intent(out) :: reason
      integer(int64), intent(in), optional :: chunk

      integer, allocatable :: leaders(:), lo(:), hi(:), inbound(:)
      real(dp), allocatable :: staging(:)
      type(request_t), allocatable :: reqs(:)
      integer(int64) :: ch, nslab, nbuf, per
      integer(int32) :: flag(1)
      integer :: n, me, r, s, nin, nreq, stat, nodes, nchunk, dest, expect, maxcols
      logical :: wrote

      ch = MSG_CHUNK
      if (present(chunk)) ch = min(max(chunk, 1_int64), MSG_CHUNK)
      n = comm%size()
      me = comm%rank()
      reason = ""
      ! the communicator must be the one `open` was given: agreed before anything else is collective in a way that could hang
      flag(1) = 0
      if (.not. store%open_) flag(1) = 1
      if (store%open_) then
         if (store%run_size_ /= n .or. store%run_rank_ /= me) flag(1) = 1
      end if
      call allreduce(comm, flag, op=MPI_MAX)
      if (flag(1) /= 0) then
         ok = .false.
         reason = "trc_rccsd_t2store: fill_from_slabs needs the communicator the store was opened over, on every rank"
         return
      end if
      allocate (leaders(n), lo(n), hi(n), inbound(n))
      call gather_ints(comm, store%leader_, leaders)
      call gather_ints(comm, b0, lo)
      call gather_ints(comm, b1, hi)
      ! a partition of 1..v in rank order: the same answer on every rank, from the same gathered numbers
      ok = lo(1) == 1 .and. hi(n) == store%nv
      expect = 1
      maxcols = 0
      do r = 1, n
         if (lo(r) /= expect .or. hi(r) < lo(r) - 1) ok = .false.
         expect = hi(r) + 1
         maxcols = max(maxcols, hi(r) - lo(r) + 1)
      end do
      if (.not. ok) then
         reason = "trc_rccsd_t2store: the column ranges of the ranks are not a partition of 1..v in rank order"
         return
      end if
      ! the receive buffer: the largest slab routed to this rank, allocated before anything moves and agreed
      call rccsd_t2store_inbound(leaders, me, nin, inbound)
      nbuf = 0
      per = int(store%no, int64)*int(store%no, int64)*int(store%nv, int64)
      do s = 1, nin
         nbuf = max(nbuf, per*int(hi(inbound(s) + 1) - lo(inbound(s) + 1) + 1, int64))
      end do
      nodes = count([(leaders(r) == r - 1, r=1, n)])
      nchunk = 0
      nslab = per*int(b1 - b0 + 1, int64)
      if (nslab > 0) nchunk = int((nslab + ch - 1)/ch)
      allocate (staging(nbuf), stat=stat)
      if (stat == 0) allocate (reqs(max((nodes - 1)*nchunk, 1)), stat=stat)
      flag(1) = merge(1_int32, 0_int32, stat /= 0)
      call allreduce(comm, flag, op=MPI_MAX)
      if (flag(1) /= 0) then
         ok = .false.
         reason = "trc_rccsd_t2store: a receive buffer of the slab exchange could not be allocated"
         return
      end if
      ! this rank's own slab into its node's window, and the sends to every other node, all posted before any receive
      if (b1 >= b0) then
         call rccsd_t2store_put_slab(store, b0, b1, slab, wrote)
         ok = ok .and. wrote
      end if
      nreq = 0
      do r = 1, n
         if (leaders(r) /= r - 1) cycle
         if (r - 1 == store%leader_ .or. nslab == 0) cycle
         dest = rccsd_t2store_route(leaders, me, r - 1)
         call rccsd_t2store_post(comm, nslab, slab, dest, ch, reqs, nreq)
      end do
      ! the slabs routed here, one at a time, ascending
      do s = 1, nin
         r = inbound(s)
         nslab = per*int(hi(r + 1) - lo(r + 1) + 1, int64)
         if (nslab == 0) cycle
         call rccsd_t2store_take(comm, nslab, staging, r, ch)
         call rccsd_t2store_put_slab(store, lo(r + 1), hi(r + 1), staging, wrote)
         ok = ok .and. wrote
      end do
      if (nreq > 0) call waitall(reqs(1:nreq))
      call rccsd_t2store_sync(store)
   end subroutine rccsd_t2store_fill_from_slabs

   subroutine rccsd_t2store_fill_from_blocks(store, comm, sl, slab, ok, reason, chunk, staged_bytes)
      !! `fill_from_slabs` for the slab route's own layout (trc_rccsd_layout): a rank owns TWO runs of columns f, the virtuals
      !! `sl%first1` for `sl%count1` and `sl%first2` for `sl%count2`, and its slab holds them in that order (`slab(i, j, a, l)`,
      !! l = 1..count1 then count1+1..ncol: the local order of `trc_rccsd_dslab_t`). Over ALL ranks the runs, the empty ones
      !! apart, cover 1..v exactly once, in any rank order (the zig-zag gives rank r the blocks r and 2N-1-r). A run may be
      !! empty (count 0); a rank may own nothing. The exchange is that of `fill_from_slabs`, one message per (slab, node)
      !! holding both runs: each rank writes its runs into its node's window, sends the slab to one rank of every other node
      !! (`rccsd_t2store_route`) and writes what it receives. Collective over `comm`, the communicator the store was opened
      !! over. `ok` and `reason` are the same on every rank: false, with nothing written or sent, when the runs do not cover
      !! 1..v or a receive buffer cannot be allocated. `staged_bytes` returns the size of this rank's receive buffer as
      !! allocated (0 when no slab of another node is routed to it). TEST HOOK: `chunk` the message piece in elements
      !! (default 2^30).
      type(trc_rccsd_t2store_t), intent(inout) :: store
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_dslab_t), intent(in) :: sl
      real(dp), intent(in) :: slab(store%no, store%no, store%nv, sl%count1 + sl%count2)
      logical, intent(out) :: ok
      character(len=*), intent(out) :: reason
      integer(int64), intent(in), optional :: chunk
      integer(int64), intent(out), optional :: staged_bytes

      integer, allocatable :: leaders(:), g1(:), h1(:), g2(:), h2(:), inbound(:), cover(:)
      real(dp), allocatable :: staging(:)
      type(request_t), allocatable :: reqs(:)
      integer(int64) :: ch, nslab, nbuf, per
      integer(int32) :: flag(1)
      integer :: n, me, r, s, nin, nreq, stat, nodes, nchunk, dest, run, f, lo, cnt, k, f1, c1, f2, c2
      logical :: wrote

      f1 = sl%first1
      c1 = sl%count1
      f2 = sl%first2
      c2 = sl%count2
      ch = MSG_CHUNK
      if (present(chunk)) ch = min(max(chunk, 1_int64), MSG_CHUNK)
      n = comm%size()
      me = comm%rank()
      reason = ""
      if (present(staged_bytes)) staged_bytes = 0_int64
      ! the communicator must be the one `open` was given: agreed before anything else is collective in a way that could hang
      flag(1) = 0
      if (.not. store%open_) flag(1) = 1
      if (store%open_) then
         if (store%run_size_ /= n .or. store%run_rank_ /= me) flag(1) = 1
      end if
      call allreduce(comm, flag, op=MPI_MAX)
      if (flag(1) /= 0) then
         ok = .false.
         reason = "trc_rccsd_t2store: fill_from_blocks needs the communicator the store was opened over, on every rank"
         return
      end if
      allocate (leaders(n), g1(n), h1(n), g2(n), h2(n), inbound(n))
      call gather_ints(comm, store%leader_, leaders)
      call gather_ints(comm, f1, g1)
      call gather_ints(comm, c1, h1)
      call gather_ints(comm, f2, g2)
      call gather_ints(comm, c2, h2)
      ! the runs tile 1..v exactly once: a difference array, the same answer on every rank from the same gathered numbers
      allocate (cover(store%nv + 1))
      cover = 0
      ok = .true.
      do r = 1, n
         do k = 1, 2
            lo = merge(g1(r), g2(r), k == 1)
            cnt = merge(h1(r), h2(r), k == 1)
            if (cnt < 0) ok = .false.
            if (cnt <= 0) cycle
            if (lo < 1 .or. lo + cnt - 1 > store%nv) then
               ok = .false.
               cycle
            end if
            cover(lo) = cover(lo) + 1
            cover(lo + cnt) = cover(lo + cnt) - 1
         end do
      end do
      run = 0
      do f = 1, store%nv
         run = run + cover(f)
         if (run /= 1) ok = .false.
      end do
      if (.not. ok) then
         reason = "trc_rccsd_t2store: the column runs of the ranks do not cover 1..v exactly once"
         return
      end if
      ! the receive buffer: the largest slab routed to this rank, allocated before anything moves and agreed
      call rccsd_t2store_inbound(leaders, me, nin, inbound)
      nbuf = 0
      per = int(store%no, int64)*int(store%no, int64)*int(store%nv, int64)
      do s = 1, nin
         nbuf = max(nbuf, per*int(h1(inbound(s) + 1) + h2(inbound(s) + 1), int64))
      end do
      nodes = count([(leaders(r) == r - 1, r=1, n)])
      nchunk = 0
      nslab = per*int(c1 + c2, int64)
      if (nslab > 0) nchunk = int((nslab + ch - 1)/ch)
      allocate (staging(nbuf), stat=stat)
      if (stat == 0) allocate (reqs(max((nodes - 1)*nchunk, 1)), stat=stat)
      if (present(staged_bytes) .and. stat == 0) staged_bytes = 8_int64*size(staging, kind=int64)
      flag(1) = merge(1_int32, 0_int32, stat /= 0)
      call allreduce(comm, flag, op=MPI_MAX)
      if (flag(1) /= 0) then
         ok = .false.
         reason = "trc_rccsd_t2store: a receive buffer of the slab exchange could not be allocated"
         return
      end if
      ! this rank's own runs into its node's window, and the sends to every other node, all posted before any receive
      if (c1 > 0) then
         call rccsd_t2store_put_slab(store, f1, f1 + c1 - 1, slab, wrote)
         ok = ok .and. wrote
      end if
      if (c2 > 0) then
         call rccsd_t2store_put_slab(store, f2, f2 + c2 - 1, slab(1, 1, 1, c1 + 1), wrote)
         ok = ok .and. wrote
      end if
      nreq = 0
      do r = 1, n
         if (leaders(r) /= r - 1) cycle
         if (r - 1 == store%leader_ .or. nslab == 0) cycle
         dest = rccsd_t2store_route(leaders, me, r - 1)
         call rccsd_t2store_post(comm, nslab, slab, dest, ch, reqs, nreq)
      end do
      ! the slabs routed here, one at a time, ascending
      do s = 1, nin
         r = inbound(s)
         nslab = per*int(h1(r + 1) + h2(r + 1), int64)
         if (nslab == 0) cycle
         call rccsd_t2store_take(comm, nslab, staging, r, ch)
         if (h1(r + 1) > 0) then
            call rccsd_t2store_put_slab(store, g1(r + 1), g1(r + 1) + h1(r + 1) - 1, staging, wrote)
            ok = ok .and. wrote
         end if
         if (h2(r + 1) > 0) then
            call rccsd_t2store_put_slab(store, g2(r + 1), g2(r + 1) + h2(r + 1) - 1, staging(per*h1(r + 1) + 1), wrote)
            ok = ok .and. wrote
         end if
      end do
      if (nreq > 0) call waitall(reqs(1:nreq))
      call rccsd_t2store_sync(store)
   end subroutine rccsd_t2store_fill_from_blocks

   subroutine rccsd_t2store_pair_gap(store, gap, big, finite)
      !! This rank's share of the pair-symmetry test of the amplitudes in the window: the largest |t2(i,j,a,b) - t2(j,i,b,a)|
      !! (`gap`) and the largest |t2| (`big`) over the occupied pairs i <= j that fall to this rank (pairs dealt round-robin
      !! over the node), and whether every element read was finite. The window is the node's whole t2, so the ranks of every
      !! node together read all of it and a pair whose two halves a fill took from different ranks is compared too. Local, no
      !! message: the caller reduces the three over the run communicator after the fill's `sync`. A store that is not open gives
      !! (0, 0, false). Tiles of 32 x 32 keep the transposed side in cache.
      type(trc_rccsd_t2store_t), intent(in) :: store
      real(dp), intent(out) :: gap, big
      logical, intent(out) :: finite

      integer, parameter :: TILE = 32
      integer :: o3, o2, nv, w0, f0, w, f, wend, fend, npair
      real(dp) :: x, y

      gap = 0.0_dp
      big = 0.0_dp
      finite = store%open_
      if (.not. store%open_) return
      nv = store%nv
      npair = 0
      do o2 = 1, store%no
         do o3 = 1, o2
            npair = npair + 1
            if (mod(npair - 1, store%size_) /= store%rank_) cycle
            do f0 = 1, nv, TILE
               fend = min(f0 + TILE - 1, nv)
               do w0 = 1, nv, TILE
                  wend = min(w0 + TILE - 1, nv)
                  do f = f0, fend
                     do w = w0, wend
                        x = store%p(w + nv*(f - 1), o3 + store%no*(o2 - 1))
                        y = store%p(f + nv*(w - 1), o2 + store%no*(o3 - 1))
                        if (.not. (abs(x) <= huge(1.0_dp) .and. abs(y) <= huge(1.0_dp))) then
                           finite = .false.
                        else
                           gap = max(gap, abs(x - y))
                           big = max(big, abs(x), abs(y))
                        end if
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine rccsd_t2store_pair_gap

   subroutine gather_ints(comm, mine, gathered)
      !! gathered(r+1) = `mine` of rank r, on every rank of `comm`
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: mine
      integer, intent(out) :: gathered(:)

      integer(int32), allocatable :: g(:)

      allocate (g(size(gathered)))
      call allgather(comm, int(mine, int32), g)
      gathered = int(g)
   end subroutine gather_ints

end module trc_rccsd_t2store
