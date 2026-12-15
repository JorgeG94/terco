module check_rccsd_t2store_suite
   !! The pure index and schedule functions of the RI-CCSD amplitude store (src/post_hf/ccsd/trc_rccsd_t2store.F90), as a
   !! test-drive suite: the dealing of the columns over the ranks of a node, and the route of every slab to exactly one rank
   !! of every other node, for one rank, one node, several nodes and uneven nodes. The windowed store itself is
   !! test/standalone/rccsd_t2store_mpi.F90.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: int64
   use pic_strings, only: to_string
   use trc_rccsd_t2store, only: rccsd_t2store_block, rccsd_t2store_route, rccsd_t2store_inbound, rccsd_t2store_dims_ok, &
                                rccsd_t2store_elements
   implicit none
   private
   public :: collect_t2store

contains

   subroutine collect_t2store(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("blocks partition 1..n", test_blocks), &
                  new_unittest("one rank receives nothing", test_one_rank), &
                  new_unittest("one node receives nothing", test_one_node), &
                  new_unittest("every (slab, node) pair exactly once", test_cover), &
                  new_unittest("uneven nodes", test_uneven), &
                  new_unittest("receiving is spread over a node", test_spread), &
                  new_unittest("sizes in 64 bits", test_sizes) &
                  ]
   end subroutine collect_t2store

   subroutine test_blocks(error)
      !! for every n and parts: the blocks are contiguous, in order, cover 1..n, differ in size by at most one
      type(error_type), allocatable, intent(out) :: error
      integer :: n, parts, p, f0, f1, expect, smallest, biggest

      do n = 1, 13
         do parts = 1, 16
            expect = 1
            smallest = n
            biggest = 0
            do p = 0, parts - 1
               call rccsd_t2store_block(n, parts, p, f0, f1)
               call check(error, f0, expect, "blocks: contiguous start, n "//to_string(n))
               if (allocated(error)) return
               call check(error, f1 >= f0 - 1, "blocks: never a negative size")
               if (allocated(error)) return
               expect = f1 + 1
               smallest = min(smallest, f1 - f0 + 1)
               biggest = max(biggest, f1 - f0 + 1)
            end do
            call check(error, expect, n + 1, "blocks: cover 1..n")
            if (allocated(error)) return
            call check(error, biggest - smallest <= 1, "blocks: sizes differ by at most one")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_blocks

   subroutine test_one_rank(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: n, slabs(1)

      call rccsd_t2store_inbound([0], 0, n, slabs)
      call check(error, n, 0, "np 1: nothing is received")
   end subroutine test_one_rank

   subroutine test_one_node(error)
      !! four ranks on one node: no rank sends or receives
      type(error_type), allocatable, intent(out) :: error
      integer :: n, slabs(4), me

      do me = 0, 3
         call rccsd_t2store_inbound([0, 0, 0, 0], me, n, slabs)
         call check(error, n, 0, "one node: nothing is received")
         if (allocated(error)) return
      end do
   end subroutine test_one_node

   subroutine cover(error, leaders, what)
      !! For every slab s and every node L other than its own: exactly one rank receives it, it is on L, and `inbound` of that
      !! rank lists s; nobody receives a slab of its own node
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: leaders(:)
      character(len=*), intent(in) :: what

      integer :: n, s, node, hits, r, k, nin, got
      integer :: slabs(size(leaders))

      n = size(leaders)
      do s = 0, n - 1
         do node = 0, n - 1
            if (leaders(node + 1) /= node) cycle
            if (node == leaders(s + 1)) cycle
            hits = 0
            do r = 0, n - 1
               call rccsd_t2store_inbound(leaders, r, nin, slabs)
               got = count(slabs(1:nin) == s)
               if (leaders(r + 1) == node) hits = hits + got
               if (got > 0) call check(error, leaders(r + 1) /= leaders(s + 1), what//": a slab never goes within its node")
               if (allocated(error)) return
            end do
            call check(error, hits, 1, what//": every (slab, node) pair exactly once")
            if (allocated(error)) return
            k = rccsd_t2store_route(leaders, s, node)
            call check(error, k >= 0 .and. k < n, what//": the route is a rank")
            if (allocated(error)) return
            call check(error, leaders(k + 1), node, what//": the route lands on the node")
            if (allocated(error)) return
         end do
      end do
      ! ascending order of the inbound list of each rank
      do r = 0, n - 1
         call rccsd_t2store_inbound(leaders, r, nin, slabs)
         do k = 2, nin
            call check(error, slabs(k) > slabs(k - 1), what//": inbound is ascending")
            if (allocated(error)) return
         end do
      end do
   end subroutine cover

   subroutine test_cover(error)
      type(error_type), allocatable, intent(out) :: error

      call cover(error, [0, 0, 2, 2], "2x2")
      if (allocated(error)) return
      call cover(error, [0, 1, 2, 3], "4x1")
      if (allocated(error)) return
      call cover(error, [0, 0, 0, 3, 3, 3, 6, 6, 6], "3x3")
   end subroutine test_cover

   subroutine test_uneven(error)
      type(error_type), allocatable, intent(out) :: error

      call cover(error, [0, 0, 2], "2+1")
      if (allocated(error)) return
      call cover(error, [0, 1, 1, 1, 4, 4], "1+3+2")
      if (allocated(error)) return
      ! the receiver of slab s on node [0, 1]: member mod(s, 2), here node 0 = {0, 1}
      call check(error, rccsd_t2store_route([0, 0, 2], 2, 0), 0, "2+1: slab 2 goes to member 0 of the pair")
      if (allocated(error)) return
      call check(error, rccsd_t2store_route([0, 0, 2], 0, 2), 2, "2+1: the single rank takes every slab")
      if (allocated(error)) return
      call check(error, rccsd_t2store_route([0, 0, 2], 1, 1), -1, "a rank that is no node's first is no node")
   end subroutine test_uneven

   subroutine test_spread(error)
      !! 8 ranks on 2 nodes of 4: the 4 slabs of the other node go to 4 different ranks of this one
      type(error_type), allocatable, intent(out) :: error
      integer :: leaders(8), s, seen(0:7)

      leaders = [0, 0, 0, 0, 4, 4, 4, 4]
      seen = 0
      do s = 4, 7
         seen(rccsd_t2store_route(leaders, s, 0)) = seen(rccsd_t2store_route(leaders, s, 0)) + 1
      end do
      call check(error, all(seen(0:3) == 1) .and. all(seen(4:7) == 0), "spread: one slab each over the node's ranks")
   end subroutine test_spread

   subroutine test_sizes(error)
      type(error_type), allocatable, intent(out) :: error

      call check(error, rccsd_t2store_elements(100, 3000), 90000000000_int64, "elements o^2 v^2 above 2^31-1")
      if (allocated(error)) return
      call check(error, rccsd_t2store_dims_ok(46340, 46340), "dims at the limit")
      if (allocated(error)) return
      call check(error, .not. rccsd_t2store_dims_ok(46341, 10), "o^2 over the limit refused")
      if (allocated(error)) return
      call check(error, .not. rccsd_t2store_dims_ok(10, 46341), "v^2 over the limit refused")
      if (allocated(error)) return
      call check(error, .not. rccsd_t2store_dims_ok(0, 10), "no occupied refused")
   end subroutine test_sizes

end module check_rccsd_t2store_suite

program check_rccsd_t2store
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_t2store_suite, only: collect_t2store
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_t2store, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_t2store
