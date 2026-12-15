module rccsd_t2store_cases
   !!
   !! The node-shared store of the converged RI-CCSD amplitudes (src/post_hf/ccsd/trc_rccsd_t2store.F90) over MPI ranks, or in a
   !! build without MPI as a one-rank check. The ranks of the run are split into FAKE NODES (the store's `node_color` hook:
   !! `rank/node_div`), since every rank of a test run shares one real node: with `node_div` 1 every rank is a node, with 2
   !! pairs of ranks (np 3: nodes of 2 and 1), with the run size one node. For each of those and several (o, v), with v not
   !! divisible by the ranks and, at np 4, a rank owning no column:
   !!   whole      the store is first filled with a sentinel, then `fill_from_whole` of a reference t2 (random with the pair
   !!              symmetry t2(i,j,a,b) = t2(j,i,b,a)): every `get_pair` is the reference block bit for bit, and so is every
   !!              `get_panel`, on every rank of every node; `get_pairs` is `get_pair` of a list
   !!   slabs      the sentinel again, then `fill_from_slabs` of the ranks' slabs (a partition of 1..v with empty slabs when
   !!              ranks > v), with the default message size and with a tiny one that cuts every slab into ragged pieces: the
   !!              same bits everywhere, so nothing of the sentinel is left on any node
   !!   blocks     the same with the slab route's own layout (`trc_rccsd_layout`: a rank owns the blocks r and 2N-1-r of the
   !!              columns, two runs, either possibly empty), default and tiny messages: the same bits everywhere; runs that
   !!              overlap, leave a hole or reach past v are refused on every rank; `pair_gap` is 0 on the symmetric reference
   !!              (every pair read by some rank of every node) and is the size of the perturbation when one element of ONE
   !!              rank's slab is made asymmetric (its partner element is in another rank's slab)
   !!   guard      only the columns 2..3 are written over the sentinel: they, and only they, change
   !!   refusals   columns that are no partition, a node short of host memory (the hook, on one node only) and sizes that
   !!              overflow the window extents: `ok` false on EVERY rank, nothing opened
   !! With TERCO_T2STORE_BENCH=1 it also times, per rank, the read of the whole store in ~1 GiB panels into a plain array
   !! (a: native order and pair-major), the `update device` of that array (b) and both (TERCO_T2STORE_BENCH_GB, default 4,
   !! sizes the store).
   !!
   !! A collective-MPI program: no internal procedures (NVHPC 26.5 + HPC-X). The cases are module procedures.
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, allreduce, allgather, bcast, MPI_MAX
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t
   use trc_rccsd_t2store, only: trc_rccsd_t2store_t, rccsd_t2store_open, rccsd_t2store_sync, rccsd_t2store_close, &
                                rccsd_t2store_put_slab, rccsd_t2store_get_pair, rccsd_t2store_get_pairs, &
                                rccsd_t2store_get_panel, rccsd_t2store_fill_from_whole, rccsd_t2store_fill_from_slabs, &
                                rccsd_t2store_block, rccsd_t2store_get_panel_pairs, rccsd_t2store_fill_from_blocks, &
                                rccsd_t2store_pair_gap, rccsd_t2store_node_bytes, &
                                trc_rccsd_t2store_hooks_t, T2STORE_RESERVE_BYTES, rccsd_t2store_get_orbital
   implicit none
   private
   public :: run_all, run_bench

contains

   function real_node_base(comm) result(base)
      !! An offset that makes the fake-node colours of the cases a refinement of the REAL nodes: colour + base. A shared-memory
      !! window (the store's) needs every rank of its communicator on one real node, so on a run over several nodes a fake
      !! node must not span two of them. The real node is named by the run rank of its first rank; on one node base is 0 for
      !! every rank and the cases are as before. Collective over `comm`.
      type(comm_t), intent(in) :: comm
      integer :: base

      type(comm_t) :: node
      integer(int32) :: lead

      node = comm%split()
      lead = int(comm%rank(), int32)
      call bcast(node, lead, 1_int32, 0_int32)
      call node%finalize()
      base = int(lead)*comm%size()
   end function real_node_base

   pure function reference(i, j, a, b) result(x)
      !! t2(i,j,a,b), a function of the position with every bit in use and t2(i,j,a,b) = t2(j,i,b,a) exactly. It is NOT
      !! symmetric under i <-> j alone, so a transpose that swaps the occupied pair only is seen.
      integer, intent(in) :: i, j, a, b
      real(dp) :: x

      integer :: p, q, lo, hi

      p = i + 101*a
      q = j + 101*b
      lo = min(p, q)
      hi = max(p, q)
      x = 1.0_dp/real(1 + mod(lo*7 + hi*13 + i*3 + a, 89), dp) - 0.4_dp + 1.0e-3_dp*sqrt(real(lo + 2*hi, dp))
   end function reference

   subroutine fill_reference(no, nv, t2)
      integer, intent(in) :: no, nv
      real(dp), intent(out) :: t2(no, no, nv, nv)

      integer :: i, j, a, b

      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  t2(i, j, a, b) = reference(i, j, a, b)
               end do
            end do
         end do
      end do
   end subroutine fill_reference

   function bits_equal(n, x, y) result(ok)
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n), y(n)
      logical :: ok

      integer :: k

      ok = .true.
      do k = 1, n
         if (transfer(x(k), 0_int64) /= transfer(y(k), 0_int64)) ok = .false.
      end do
   end function bits_equal

   subroutine report(comm, what, good, nbad)
      type(comm_t), intent(in) :: comm
      character(len=*), intent(in) :: what
      logical, intent(in) :: good
      integer(int32), intent(inout) :: nbad

      if (.not. good) then
         nbad = nbad + 1
         write (*, "(a,i0,2a)") "rccsd_t2store_mpi: rank ", comm%rank(), " FAILED: ", what
      end if
   end subroutine report

   subroutine check_store(comm, store, no, nv, t2, what, nbad)
      !! Every pair block and every panel of the store against the reference, bit for bit; get_pairs against get_pair
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_t2store_t), intent(in) :: store
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(no, no, nv, nv)
      character(len=*), intent(in) :: what
      integer(int32), intent(inout) :: nbad

      real(dp) :: block(nv, nv), blocks(nv, nv, 3)
      real(dp), allocatable :: panel(:, :, :, :), pairmajor(:, :), orbital(:, :)
      integer :: o2, o3, f, f0, f1, pairs(2, 3), c
      logical :: good, got

      good = .true.
      do o2 = 1, no
         do o3 = 1, no
            call rccsd_t2store_get_pair(store, o3, o2, block, got)
            if (.not. got) good = .false.
            if (.not. bits_equal(nv*nv, block, t2(o3, o2, :, :))) good = .false.
         end do
      end do
      call report(comm, what//": every ordered pair block is t2(o3, o2, :, :)", good, nbad)
      pairs(:, 1) = [1, no]
      pairs(:, 2) = [no, 1]
      pairs(:, 3) = [no, no]
      call rccsd_t2store_get_pairs(store, 3, pairs, blocks, got)
      good = got
      do f = 1, 3
         if (.not. bits_equal(nv*nv, blocks(:, :, f), t2(pairs(1, f), pairs(2, f), :, :))) good = .false.
      end do
      call report(comm, what//": get_pairs is get_pair of the list", good, nbad)
      good = .true.
      do f0 = 1, nv, 2
         f1 = min(f0 + 1, nv)
         allocate (panel(no, no, nv, f1 - f0 + 1))
         call rccsd_t2store_get_panel(store, f0, f1, panel, got)
         if (.not. got .or. .not. bits_equal(no*no*nv*(f1 - f0 + 1), panel, t2(:, :, :, f0:f1))) good = .false.
         deallocate (panel)
      end do
      call report(comm, what//": every panel is t2(:, :, :, f0:f1) in native order", good, nbad)
      good = .true.
      do f0 = 1, nv, 3
         f1 = min(f0 + 2, nv)
         allocate (pairmajor(nv*(f1 - f0 + 1), no*no))
         call rccsd_t2store_get_panel_pairs(store, f0, f1, pairmajor, got)
         if (.not. got) good = .false.
         do c = 1, no*no
            if (.not. bits_equal(nv*(f1 - f0 + 1), pairmajor(:, c), t2(1 + mod(c - 1, no), 1 + (c - 1)/no, :, f0:f1))) &
               good = .false.
         end do
         deallocate (pairmajor)
      end do
      call report(comm, what//": every pair-major panel run is t2(o3, o2, :, f0:f1)", good, nbad)
      good = .true.
      allocate (orbital(nv*nv, no))
      do o2 = 1, no
         call rccsd_t2store_get_orbital(store, o2, orbital, got)
         if (.not. got) good = .false.
         do o3 = 1, no
            if (.not. bits_equal(nv*nv, orbital(:, o3), t2(o3, o2, :, :))) good = .false.
         end do
      end do
      deallocate (orbital)
      call report(comm, what//": get_orbital(o) is t2(m, o, :, :) for every m, one run of the window", good, nbad)
   end subroutine check_store

   subroutine fill_sentinel(store, no, nv)
      !! Every rank of the node writes its block of columns of a constant that is no amplitude, and the node syncs
      type(trc_rccsd_t2store_t), intent(inout) :: store
      integer, intent(in) :: no, nv
      real(dp), allocatable :: junk(:, :, :, :)
      integer :: f0, f1
      logical :: got

      call rccsd_t2store_block(nv, store%node_size(), store%node_rank(), f0, f1)
      allocate (junk(no, no, nv, max(f1 - f0 + 1, 0)))
      junk = -123.5_dp
      if (f1 >= f0) call rccsd_t2store_put_slab(store, f0, f1, junk, got)
      call rccsd_t2store_sync(store)
   end subroutine fill_sentinel

   subroutine blocks_case(comm, store, no, nv, t2r, tag, nbad)
      !! `fill_from_blocks` of the slab route's zig-zag layout, its refusals and `pair_gap` (module header, blocks)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_t2store_t), intent(inout) :: store
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2r(no, no, nv, nv)
      character(len=*), intent(in) :: tag
      integer(int32), intent(inout) :: nbad

      real(dp) :: t2(no, no, nv, nv)
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl, bad
      real(dp), allocatable :: slab(:, :, :, :), junk(:, :, :, :)
      real(dp) :: x(2), y(2), gap, big
      character(len=200) :: reason
      logical :: laid, ok, finite, mine
      integer :: l, f, pass, c1, c2, f1, f2

      ! the reference is not pair-symmetric (its docstring says so, the terms i*3 + a say otherwise): its symmetrisation is, to
      ! the bit (a sum of two numbers is commutative), which is what `pair_gap` is asked about
      do f = 1, nv
         do l = 1, nv
            do pass = 1, no
               do c1 = 1, no
                  t2(c1, pass, l, f) = 0.5_dp*(t2r(c1, pass, l, f) + t2r(pass, c1, f, l))
               end do
            end do
         end do
      end do
      call lay%init(no, nv, comm%size(), laid)
      sl = lay%dslab(comm%rank())
      allocate (slab(no, no, nv, sl%ncol))
      do l = 1, sl%ncol
         slab(:, :, :, l) = t2(:, :, :, sl%global(l))
      end do
      do f = 1, 2
         call fill_sentinel(store, no, nv)
         if (f == 1) then
            call rccsd_t2store_fill_from_blocks(store, comm, sl, slab, ok, reason)
         else
            call rccsd_t2store_fill_from_blocks(store, comm, sl, slab, ok, reason, chunk=5_int64)
         end if
         call report(comm, trim(tag)//": fill_from_blocks is accepted", ok .and. len_trim(reason) == 0, nbad)
         call check_store(comm, store, no, nv, t2, trim(tag)//" fill_from_blocks"//merge(" chunk 5", "        ", f == 2), nbad)
         call rccsd_t2store_sync(store)
      end do
      ! the filled store of a symmetric t2 has no gap, and the reduction over the ranks reads every pair somewhere
      call rccsd_t2store_pair_gap(store, gap, big, finite)
      x = [gap, big]
      call allreduce(comm, x, op=MPI_MAX)
      call report(comm, trim(tag)//": pair_gap of the symmetric reference is zero, the amplitudes are seen and finite", &
                  x(1) == 0.0_dp .and. x(2) > 0.0_dp .and. finite, nbad)
      ! one element of one rank's slab made asymmetric: its partner t2(2,1,b,1) is in the slab of another rank (or the same
      ! column), and the gap the ranks reduce to is the size of the change
      if (no >= 2) then
         mine = comm%rank() == comm%size() - 1 .and. sl%count1 > 0
         if (mine) slab(1, 2, 1, 1) = slab(1, 2, 1, 1) + 0.25_dp
         x = [merge(1.0_dp, 0.0_dp, mine), 0.0_dp]
         call allreduce(comm, x, op=MPI_MAX)
         call rccsd_t2store_fill_from_blocks(store, comm, sl, slab, ok, reason)
         call rccsd_t2store_pair_gap(store, gap, big, finite)
         y = [gap, big]
         call allreduce(comm, y, op=MPI_MAX)
         call report(comm, trim(tag)//": pair_gap sees one asymmetric element of one rank's slab", &
                     ok .and. merge(abs(y(1) - 0.25_dp) <= 1.0e-12_dp, y(1) == 0.0_dp, x(1) > 0.5_dp), nbad)
         if (mine) slab(1, 2, 1, 1) = slab(1, 2, 1, 1) - 0.25_dp
         ! restore the store for the cases after this one
         call rccsd_t2store_fill_from_blocks(store, comm, sl, slab, ok, reason)
         call rccsd_t2store_sync(store)
      end if
      ! runs that are no cover of 1..v: an overlap (rank 0 claims one column more), a hole (one less, or two when it has them),
      ! a run past v. Every rank refuses with a reason and the store is as the last fill left it
      do pass = 1, 3
         c1 = sl%count1
         c2 = sl%count2
         f1 = sl%first1
         f2 = sl%first2
         if (comm%rank() == 0) then
            if (pass == 1) c1 = c1 + 1
            ! rank 0 always owns a column (the last block holds v): one fewer leaves a hole
            if (pass == 2 .and. c1 > 0) c1 = c1 - 1
            if (pass == 2 .and. c1 == 0 .and. sl%count1 == 0) c2 = c2 - 1
            if (pass == 3) f2 = nv + 1
            if (pass == 3) c2 = 1
         end if
         allocate (junk(no, no, nv, max(c1 + c2, 0)))
         junk = 0.0_dp
         bad = sl
         bad%first1 = f1
         bad%count1 = c1
         bad%first2 = f2
         bad%count2 = c2
         bad%ncol = c1 + c2
         call rccsd_t2store_fill_from_blocks(store, comm, bad, junk, ok, reason)
         deallocate (junk)
         call report(comm, trim(tag)//": runs that are no cover of 1..v are refused on every rank (case "//to_string(pass)//")", &
                     .not. ok .and. len_trim(reason) > 0, nbad)
         call check_store(comm, store, no, nv, t2, trim(tag)//" after a refused block fill", nbad)
         call rccsd_t2store_sync(store)
      end do
      ! the store holds the reference again for the cases that follow
      call rccsd_t2store_fill_from_whole(store, t2r, ok)
   end subroutine blocks_case

   subroutine one_case(comm, no, nv, node_div, cyclic, nbad)
      !! `cyclic`: the node of rank r is mod(r, node_div) (node_div nodes), else r/node_div (nodes of node_div ranks)
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: no, nv, node_div
      logical, intent(in) :: cyclic
      integer(int32), intent(inout) :: nbad

      type(trc_rccsd_t2store_t) :: store
      type(trc_rccsd_t2store_hooks_t) :: hooks
      type(comm_t) :: other
      real(dp), allocatable :: t2(:, :, :, :), junk(:, :, :, :), panel(:, :, :, :), orbital(:, :)
      real(dp) :: block(nv, nv)
      character(len=200) :: reason
      character(len=64) :: tag
      logical :: ok, good, got
      integer :: b0, b1, color, o2, o3, f, f0, k
      integer(int32), allocatable :: colors(:)

      tag = "o "//to_string(no)//" v "//to_string(nv)//merge(" cyclic ", " div    ", cyclic)//to_string(node_div)
      allocate (t2(no, no, nv, nv))
      call fill_reference(no, nv, t2)
      color = real_node_base(comm) + merge(mod(comm%rank(), node_div), comm%rank()/node_div, cyclic)
      allocate (colors(comm%size()))
      call allgather(comm, int(color, int32), colors)
      hooks%node_color = color
      call rccsd_t2store_open(store, comm, no, nv, reason, hooks=hooks, cols_of_rank=[(nv/comm%size() + 1, k=0, comm%size() - 1)])
      ok = len_trim(reason) == 0
      call report(comm, trim(tag)//": open succeeds", ok .and. store%is_open() .and. store%no == no .and. store%nv == nv, nbad)
      call report(comm, trim(tag)//": the node is the ranks of one color", &
                  store%node_size() == count(colors == color) .and. &
                  store%leader() == minval([(k, k=0, comm%size() - 1)], mask=colors == color), nbad)
      ! whole t2 on every rank
      call fill_sentinel(store, no, nv)
      call rccsd_t2store_fill_from_whole(store, t2, got)
      call report(comm, trim(tag)//": fill_from_whole is accepted", got, nbad)
      call check_store(comm, store, no, nv, t2, trim(tag)//" fill_from_whole", nbad)
      call rccsd_t2store_sync(store)  ! every rank is done reading before the next write
      ! slabs, default message size and a tiny one; the sentinel first so that a hole shows
      do f = 1, 2
         call fill_sentinel(store, no, nv)
         call rccsd_t2store_block(nv, comm%size(), comm%rank(), b0, b1)
         if (f == 1) then
            call rccsd_t2store_fill_from_slabs(store, comm, b0, b1, t2(:, :, :, b0:b1), ok, reason)
         else
            call rccsd_t2store_fill_from_slabs(store, comm, b0, b1, t2(:, :, :, b0:b1), ok, reason, chunk=5_int64)
         end if
         call report(comm, trim(tag)//": fill_from_slabs is accepted", ok, nbad)
         call check_store(comm, store, no, nv, t2, trim(tag)//" fill_from_slabs"//merge(" chunk 5", "        ", f == 2), nbad)
         call rccsd_t2store_sync(store)  ! every rank is done reading before the next write
      end do
      call blocks_case(comm, store, no, nv, t2, tag, nbad)
      ! columns that are not a partition: refused everywhere, the store keeps what it had
      call rccsd_t2store_block(nv, comm%size(), comm%rank(), b0, b1)
      if (comm%rank() == 0) b1 = b1 - 1
      if (comm%size() == 1) b1 = nv - 1
      allocate (junk(no, no, nv, max(b1 - b0 + 1, 0)))
      junk = 0.0_dp
      call rccsd_t2store_fill_from_slabs(store, comm, b0, b1, junk, ok, reason)
      call report(comm, trim(tag)//": columns that are no partition are refused on every rank", &
                  .not. ok .and. len_trim(reason) > 0, nbad)
      call check_store(comm, store, no, nv, t2, trim(tag)//" after a refused fill", nbad)
      call rccsd_t2store_sync(store)  ! every rank is done reading before the next write
      deallocate (junk)
      ! guard: columns 2..3 only, over the sentinel
      if (nv >= 3) then
         call fill_sentinel(store, no, nv)
         if (store%node_rank() == 0) call rccsd_t2store_put_slab(store, 2, 3, t2(:, :, :, 2:3), got)
         call rccsd_t2store_sync(store)
         good = .true.
         do f0 = 1, nv
            allocate (panel(no, no, nv, 1))
            call rccsd_t2store_get_panel(store, f0, f0, panel, got)
            if (f0 == 2 .or. f0 == 3) then
               if (.not. bits_equal(no*no*nv, panel, t2(:, :, :, f0))) good = .false.
            else
               if (any(panel /= -123.5_dp)) good = .false.
            end if
            deallocate (panel)
         end do
         call report(comm, trim(tag)//": a put_slab changes its columns and nothing else", good, nbad)
         call rccsd_t2store_sync(store)
      end if
      ! pairs of one column in one panel: the contiguous run claim, o3 and o2 are not interchangeable
      if (no >= 2) then
         call rccsd_t2store_fill_from_whole(store, t2, got)
         call rccsd_t2store_get_pair(store, 1, 2, block, got)
         o3 = 1
         o2 = 2
         call report(comm, trim(tag)//": the pair (1, 2) is t2(1, 2, :, :), not t2(2, 1, :, :)", &
                     bits_equal(nv*nv, block, t2(o3, o2, :, :)) .and. .not. bits_equal(nv*nv, block, t2(o2, o3, :, :)), nbad)
         call rccsd_t2store_sync(store)
      end if
      ! out-of-range requests on the open store are refused and touch nothing
      allocate (panel(no, no, nv, 2))
      panel = 5.0_dp
      call rccsd_t2store_get_panel(store, 0, 1, panel, got)
      good = .not. got .and. all(panel == 5.0_dp)
      call rccsd_t2store_get_panel(store, nv, nv + 1, panel, got)
      good = good .and. .not. got .and. all(panel == 5.0_dp)
      call rccsd_t2store_get_pair(store, 0, 1, block, got)
      good = good .and. .not. got
      call rccsd_t2store_get_pair(store, 1, no + 1, block, got)
      good = good .and. .not. got
      call rccsd_t2store_put_slab(store, nv, nv + 1, panel, got)
      good = good .and. .not. got
      allocate (orbital(nv*nv, no))
      orbital = 5.0_dp
      call rccsd_t2store_get_orbital(store, 0, orbital, got)
      good = good .and. .not. got .and. all(orbital == 5.0_dp)
      call rccsd_t2store_get_orbital(store, no + 1, orbital, got)
      good = good .and. .not. got .and. all(orbital == 5.0_dp)
      deallocate (orbital)
      call report(comm, trim(tag)//": a column or pair out of range is refused", good, nbad)
      deallocate (panel)
      ! the communicator `open` was given is the only one fill_from_slabs takes
      if (comm%size() > 1) then
         other = comm%split_by(mod(comm%rank(), 2))
         call rccsd_t2store_block(nv, other%size(), other%rank(), b0, b1)
         allocate (junk(no, no, nv, max(b1 - b0 + 1, 0)))
         junk = 0.0_dp
         call rccsd_t2store_fill_from_slabs(store, other, b0, b1, junk, ok, reason)
         call report(comm, trim(tag)//": another communicator is refused on every rank", .not. ok .and. len_trim(reason) > 0, nbad)
         deallocate (junk)
         call other%finalize()
      end if
      call rccsd_t2store_close(store)
      call report(comm, trim(tag)//": close", .not. store%is_open(), nbad)
      call rccsd_t2store_close(store)
   end subroutine one_case

   subroutine refusals(comm, nbad)
      !! The agreed refusals of `open`: a node short of host memory (the hook, on ONE node: every rank must still say no), the
      !! reserve above the window and the caller's `extra` bytes, sizes that overflow the window's extents, and the calls on a
      !! store that was never opened
      type(comm_t), intent(in) :: comm
      integer(int32), intent(inout) :: nbad

      type(trc_rccsd_t2store_t) :: store, never
      type(trc_rccsd_t2store_hooks_t) :: hooks
      character(len=200) :: reason
      real(dp) :: block(2, 2), slab(1, 1, 1, 1), t2(1, 1, 1, 1), panel(1, 1, 1, 1)
      logical :: ok, good
      integer(int64) :: window

      hooks%node_color = real_node_base(comm) + comm%rank()/2
      if (comm%size() >= 2) then
         if (comm%rank() < 2) hooks%avail_cap = 1000_int64
         call rccsd_t2store_open(store, comm, 4, 9, reason, hooks=hooks)
         call report(comm, "a node short of host memory: open refuses on every rank", &
                     .not. store%is_open() .and. len_trim(reason) > 0, nbad)
         call rccsd_t2store_close(store)
      end if
      ! headroom: MemAvailable equal to the window is not enough, the reserve on top of it is, and a byte of `extra` per
      ! rank takes it away again
      hooks%node_color = -1
      window = rccsd_t2store_node_bytes(3, 4)
      hooks%avail_cap = window
      call rccsd_t2store_open(store, comm, 3, 4, reason, hooks=hooks)
      good = .not. store%is_open() .and. len_trim(reason) > 0
      hooks%avail_cap = window + T2STORE_RESERVE_BYTES - 1
      call rccsd_t2store_open(store, comm, 3, 4, reason, hooks=hooks)
      good = good .and. .not. store%is_open() .and. len_trim(reason) > 0
      hooks%avail_cap = window + T2STORE_RESERVE_BYTES
      call rccsd_t2store_open(store, comm, 3, 4, reason, extra=1_int64, hooks=hooks)
      good = good .and. .not. store%is_open() .and. len_trim(reason) > 0
      call rccsd_t2store_open(store, comm, 3, 4, reason, hooks=hooks)
      good = good .and. store%is_open() .and. len_trim(reason) == 0
      call report(comm, "headroom: the window alone is refused, window plus the reserve opens, `extra` counts", good, nbad)
      call rccsd_t2store_close(store)
      call rccsd_t2store_open(store, comm, 46341, 10, reason)
      call report(comm, "o^2 above the default integer: refused, nothing opened", &
                  len_trim(reason) > 0 .and. .not. store%is_open(), nbad)
      call rccsd_t2store_open(store, comm, 10, 46341, reason)
      call report(comm, "v^2 above the default integer: refused, nothing opened", &
                  len_trim(reason) > 0 .and. .not. store%is_open(), nbad)
      ! the real memory is enough for a small store: a refusal is not the default
      call rccsd_t2store_open(store, comm, 3, 4, reason)
      ok = len_trim(reason) == 0
      call report(comm, "a small store opens on the real node", ok .and. store%is_open(), nbad)
      call rccsd_t2store_close(store)
      ! a store that is not open: every access refuses and dereferences nothing
      block = 7.0_dp
      good = .true.
      call rccsd_t2store_get_pair(never, 1, 1, block, ok)
      good = good .and. .not. ok .and. all(block == 7.0_dp)
      call rccsd_t2store_get_panel(never, 1, 1, panel, ok)
      good = good .and. .not. ok
      call rccsd_t2store_put_slab(never, 1, 1, slab, ok)
      good = good .and. .not. ok
      call rccsd_t2store_get_orbital(never, 1, block, ok)
      good = good .and. .not. ok
      call rccsd_t2store_fill_from_whole(never, t2, ok)
      good = good .and. .not. ok
      call rccsd_t2store_fill_from_slabs(never, comm, 1, 1, slab, ok, reason)
      good = good .and. .not. ok .and. len_trim(reason) > 0
      call report(comm, "a store that is not open refuses every read, write and fill", good, nbad)
   end subroutine refusals

   subroutine buffer_case(comm, node_div, nbad)
      !! The host-memory charge of `open` for the receive buffers (`cols_of_rank`) is what `fill_from_blocks` allocates: none on
      !! one node, per rank the largest slab of another node routed to it otherwise. The allocation is read back from the fill
      !! (`staged_bytes`), not recomputed here; and a node whose memory holds the window and the reserve only opens when no
      !! buffer is charged
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: node_div
      integer(int32), intent(inout) :: nbad

      integer, parameter :: NO = 2, NV = 9
      type(trc_rccsd_t2store_t) :: store
      type(trc_rccsd_t2store_hooks_t) :: hooks
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      real(dp), allocatable :: t2(:, :, :, :), slab(:, :, :, :)
      integer, allocatable :: cols(:)
      character(len=200) :: reason
      character(len=48) :: tag
      integer(int64) :: charged, staged
      integer(int32) :: flags(2)
      logical :: laid, ok, one_node, charged_ok, opened
      integer(int32), allocatable :: colors(:)
      integer :: k

      hooks%node_color = real_node_base(comm) + comm%rank()/node_div
      allocate (colors(comm%size()))
      call allgather(comm, int(hooks%node_color, int32), colors)
      one_node = all(colors == colors(1))
      tag = "buffers, nodes of "//to_string(node_div)
      allocate (t2(NO, NO, NV, NV))
      call fill_reference(NO, NV, t2)
      call lay%init(NO, NV, comm%size(), laid)
      sl = lay%dslab(comm%rank())
      allocate (slab(NO, NO, NV, sl%ncol), cols(comm%size()))
      cols = [(lay%nb(k), k=0, comm%size() - 1)]
      do k = 1, sl%ncol
         slab(:, :, :, k) = t2(:, :, :, sl%global(k))
      end do
      call rccsd_t2store_open(store, comm, NO, NV, reason, hooks=hooks, cols_of_rank=cols)
      charged = store%buffer_bytes
      call report(comm, trim(tag)//": open succeeds", len_trim(reason) == 0 .and. store%is_open(), nbad)
      call fill_sentinel(store, NO, NV)
      call rccsd_t2store_fill_from_blocks(store, comm, sl, slab, ok, reason, staged_bytes=staged)
      charged_ok = charged == staged
      flags = [merge(0_int32, 1_int32, charged_ok), merge(1_int32, 0_int32, staged > 0)]
      call allreduce(comm, flags, op=MPI_MAX)
      call report(comm, trim(tag)//": the bytes charged are the bytes the fill allocated, on every rank", ok .and. flags(1) == 0, &
                  nbad)
      call report(comm, trim(tag)//": a receive buffer exists exactly when there is another node", &
                  merge(flags(2) == 0, flags(2) == 1, one_node), nbad)
      call rccsd_t2store_close(store)
      ! MemAvailable of each node: the window and the reserve and nothing more
      hooks%avail_cap = rccsd_t2store_node_bytes(NO, NV) + T2STORE_RESERVE_BYTES
      call rccsd_t2store_open(store, comm, NO, NV, reason, hooks=hooks, cols_of_rank=cols)
      opened = store%is_open()
      call rccsd_t2store_close(store)
      call report(comm, trim(tag)//": the window plus the reserve opens only when no buffer is charged", &
                  merge(opened, .not. opened, one_node) .and. merge(len_trim(reason) == 0, len_trim(reason) > 0, one_node), nbad)
   end subroutine buffer_case

   subroutine run_all(comm, nbad)
      !! Every case; `nbad` is the largest failure count over the ranks
      type(comm_t), intent(in) :: comm
      integer(int32), intent(out) :: nbad

      type(trc_rccsd_t2store_t) :: never
      integer :: sizes(2, 5), k, div, divs(3), n

      nbad = 0
      call rccsd_t2store_close(never)
      call rccsd_t2store_sync(never)
      call report(comm, "close and sync on a store never opened", .not. never%is_open(), nbad)
      sizes = reshape([3, 7, 2, 3, 1, 5, 6, 37, 2, 1], [2, 5])
      n = comm%size()
      divs = [1, 2, n]
      do k = 1, 5
         do div = 1, 3
            if (div == 3 .and. (divs(3) == 1 .or. divs(3) == 2)) cycle
            if (div == 2 .and. divs(2) == divs(1)) cycle
            call one_case(comm, sizes(1, k), sizes(2, k), divs(div), .false., nbad)
         end do
         ! the other layout of nodes: ranks dealt round the nodes, so a node is not a run of consecutive ranks
         if (n >= 2) call one_case(comm, sizes(1, k), sizes(2, k), 2, .true., nbad)
         if (n >= 4) call one_case(comm, sizes(1, k), sizes(2, k), 3, .true., nbad)
      end do
      if (n >= 2) call refusals(comm, nbad)
      call buffer_case(comm, n, nbad)
      if (n >= 3) call buffer_case(comm, 2, nbad)
      if (n >= 3) call buffer_case(comm, 1, nbad)
      call allreduce(comm, nbad, op=MPI_MAX)
   end subroutine run_all

   subroutine run_bench(comm, gigabytes, nbad)
      !! (a) the read of the whole store in ~1 GiB panels into a plain array, (b) `update device` of that array, per rank
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: gigabytes
      integer(int32), intent(inout) :: nbad

      type(trc_rccsd_t2store_t) :: store
      type(timer_type) :: clock
      real(dp), allocatable :: stage(:, :, :, :), slab(:, :, :, :), pairmajor(:, :)
      real(dp) :: t_get, t_dev, t_get2, t_dev2, bytes
      character(len=300) :: reason
      integer, parameter :: no = 16
      integer :: nv, f0, f1, nbp, step, b0, b1, f, c0, c1
      logical :: ok

      nv = int(sqrt(gigabytes*2.0_dp**30/8.0_dp)/real(no, dp))
      call rccsd_t2store_open(store, comm, no, nv, reason)
      ok = len_trim(reason) == 0
      call report(comm, "bench: the store opens ("//trim(reason)//")", ok, nbad)
      if (.not. ok) return
      ! synthetic data, each rank of the node writing its block of columns in chunks of at most ~128 MiB
      call rccsd_t2store_block(nv, store%node_size(), store%node_rank(), b0, b1)
      step = max(1, int(2_int64**24/(int(no, int64)*no*nv)))
      do f = b0, b1, step
         c0 = f
         c1 = min(f + step - 1, b1)
         allocate (slab(no, no, nv, c1 - c0 + 1))
         slab = real(c0, dp)
         call rccsd_t2store_put_slab(store, c0, c1, slab, ok)
         deallocate (slab)
      end do
      call rccsd_t2store_sync(store)
      nbp = max(1, min(nv, int(2_int64**27/(int(no, int64)*no*nv))))
      allocate (stage(no, no, nv, nbp), pairmajor(nv*nbp, no*no))
      stage = 0.0_dp  ! first touch outside the timers: the staging arrays are reused by a real run
      pairmajor = 0.0_dp
      !$acc enter data create(stage)
      !$acc enter data create(pairmajor)
      t_get = 0.0_dp
      t_dev = 0.0_dp
      t_get2 = 0.0_dp
      t_dev2 = 0.0_dp
      bytes = 0.0_dp
      do f0 = 1, nv, nbp
         f1 = min(f0 + nbp - 1, nv)
         ! native order: the transposing copy
         call clock%start()
         call rccsd_t2store_get_panel(store, f0, f1, stage(:, :, :, 1:f1 - f0 + 1), ok)
         call clock%stop()
         t_get = t_get + clock%get_elapsed_time()
         call clock%start()
         !$acc update device(stage)
         call clock%stop()
         t_dev = t_dev + clock%get_elapsed_time()
         ! pair-major: one contiguous run of v nb doubles per pair
         call clock%start()
         call rccsd_t2store_get_panel_pairs(store, f0, f1, pairmajor(1:nv*(f1 - f0 + 1), :), ok)
         call clock%stop()
         t_get2 = t_get2 + clock%get_elapsed_time()
         call clock%start()
         !$acc update device(pairmajor)
         call clock%stop()
         t_dev2 = t_dev2 + clock%get_elapsed_time()
         bytes = bytes + 8.0_dp*real(no, dp)*no*nv*(f1 - f0 + 1)
      end do
      !$acc exit data delete(pairmajor)
      !$acc exit data delete(stage)
      deallocate (stage, pairmajor)
      call global_logger%performance("rccsd_t2store bench rank "//to_string(comm%rank())//": "//to_string(bytes/2.0_dp**30)// &
                                     " GiB, native-order panel: window->array "// &
                                     to_string(bytes/1.0e9_dp/max(t_get, 1.0e-12_dp))//" GB/s, update device "// &
                                     to_string(bytes/1.0e9_dp/max(t_dev, 1.0e-12_dp))//" GB/s, both "// &
                                     to_string(bytes/1.0e9_dp/max(t_get + t_dev, 1.0e-12_dp))//" GB/s")
      call global_logger%performance("rccsd_t2store bench rank "//to_string(comm%rank())//": pair-major panel: window->array "// &
                                     to_string(bytes/1.0e9_dp/max(t_get2, 1.0e-12_dp))//" GB/s, update device "// &
                                     to_string(bytes/1.0e9_dp/max(t_dev2, 1.0e-12_dp))//" GB/s, both "// &
                                     to_string(bytes/1.0e9_dp/max(t_get2 + t_dev2, 1.0e-12_dp))//" GB/s")
      call rccsd_t2store_close(store)
   end subroutine run_bench

end module rccsd_t2store_cases

program rccsd_t2store_mpi
   use pic_types, only: dp, int32
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use rccsd_t2store_cases, only: run_all, run_bench
   implicit none

   type(comm_t) :: comm
   integer(int32) :: nbad
   character(len=32) :: text
   integer :: len, ios
   real(dp) :: gb

   call pic_mpi_init()
   comm = comm_world()
   call run_all(comm, nbad)
   call get_environment_variable("TERCO_T2STORE_BENCH", text, len)
   if (len > 0 .and. trim(text) == "1") then
      gb = 4.0_dp
      call get_environment_variable("TERCO_T2STORE_BENCH_GB", text, len)
      if (len > 0) then
         read (text, *, iostat=ios) gb
         if (ios /= 0) gb = 4.0_dp
      end if
      call run_bench(comm, gb, nbad)
   end if
   if (comm%rank() == 0) print "(a,i0,a)", merge("rccsd_t2store_mpi: PASS (", "rccsd_t2store_mpi: FAIL (", nbad == 0), &
      comm%size(), " ranks)"
   call comm%finalize()
   call pic_mpi_finalize()
   if (nbad /= 0) stop 1
end program rccsd_t2store_mpi
