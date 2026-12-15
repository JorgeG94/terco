module rccsd_vvstore_cases
   !!
   !! The node-shared store of the RI-CCSD (vv|P) (src/post_hf/ccsd/trc_rccsd_vvstore.F90) over MPI ranks, or in a build
   !! without MPI as a one-rank check (pic-mpi's serial backend allocates the window plainly, the same code runs).
   !!   writers     every rank of the node writes the columns P with mod(P, node size) = its node rank, a pure function of
   !!               (row, P), then the rows with mod(row, node size) = its node rank of a second pattern; after `sync` EVERY rank
   !!               reads EVERY element back bit for bit. A rank that got a private copy instead of the node's memory reads
   !!               the zeros of the others' columns and fails
   !!   fill        `open` does not fill the array (the build writes every element): every element read back below was written
!!               by a rank in this test, so a store that mapped less than all of its array, or another rank's memory, fails
   !!   checksum    the sum of the array, taken by each rank in one fixed order, is the same bits on every rank
   !!   reuse       open, use and close twice in one process, with other sizes; close twice; close on a store never opened
   !!   size        the element count and the index limit are 64-bit arithmetic: sizes whose product is above 2^31-1 are
   !!               only checked as numbers, nothing of that size is allocated
   !!   node size   the largest node size of the run is the one the stores report
   !!
   !! A collective-MPI program: no internal procedures (NVHPC 26.5 + HPC-X). The cases are module procedures.
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, allreduce, MPI_MAX, MPI_MIN
   use trc_rccsd_vvstore, only: trc_rccsd_vvstore_t, rccsd_vvstore_open, rccsd_vvstore_sync, rccsd_vvstore_close, &
                                rccsd_vvstore_node_size, rccsd_vvstore_elements, rccsd_vvstore_dims_ok, &
                                rccsd_vvstore_gather, rccsd_vvstore_scatter, rccsd_vvstore_host_available
   implicit none
   private
   public :: run_all

contains

   pure function pattern(row, col, salt) result(x)
      !! A number that is a function of its position, with every bit in use (a sum in another order differs)
      integer, intent(in) :: row, col, salt
      real(dp) :: x

      x = 1.0_dp/real(1 + mod(row*7 + col*13 + salt*5, 97), dp) - 0.37_dp + 1.0e-3_dp*real(salt, dp)*sqrt(real(row + col, dp))
   end function pattern

   subroutine report(comm, what, good, nbad)
      type(comm_t), intent(in) :: comm
      character(len=*), intent(in) :: what
      logical, intent(in) :: good
      integer(int32), intent(inout) :: nbad

      if (.not. good) then
         nbad = nbad + 1
         write (*, "(a,i0,2a)") "rccsd_vvstore_mpi: rank ", comm%rank(), " FAILED: ", what
      end if
   end subroutine report

   function same_bits(a, b) result(ok)
      real(dp), intent(in) :: a, b
      logical :: ok

      ok = transfer(a, 0_int64) == transfer(b, 0_int64)
   end function same_bits

   subroutine write_columns(store, nv, naux)
      !! This rank's columns of the first pattern, one column at a time (disjoint columns between the ranks of the node)
      type(trc_rccsd_vvstore_t), intent(inout) :: store
      integer, intent(in) :: nv, naux

      real(dp) :: col(nv*nv, 1)
      integer :: p, r

      do p = 1, naux
         if (mod(p, store%node_size()) /= store%node_rank()) cycle
         do r = 1, nv*nv
            col(r, 1) = pattern(r, p, 1)
         end do
         call rccsd_vvstore_scatter(store, nv, 1, p, 1, col)
      end do
   end subroutine write_columns

   subroutine write_rows(store, nv, naux)
      !! This rank's rows of the second pattern: the rows c of (vv|P) whose c-block of nv rows it owns, all columns (disjoint
      !! row ranges between the ranks, the way the tiles of the solve are dealt)
      type(trc_rccsd_vvstore_t), intent(inout) :: store
      integer, intent(in) :: nv, naux

      real(dp) :: tile(nv, naux)
      integer :: c, a, p

      do c = 1, nv
         if (mod(c, store%node_size()) /= store%node_rank()) cycle
         do p = 1, naux
            do a = 1, nv
               tile(a, p) = pattern(a + nv*(c - 1), p, 2)
            end do
         end do
         call rccsd_vvstore_scatter(store, 1, c, 1, naux, tile)
      end do
   end subroutine write_rows

   subroutine read_all(store, nv, naux, salt, good, checksum)
      !! Every element of the array against pattern(., ., salt), bit for bit, and the sum of it in one fixed order
      type(trc_rccsd_vvstore_t), intent(in) :: store
      integer, intent(in) :: nv, naux, salt
      logical, intent(out) :: good
      real(dp), intent(out) :: checksum

      real(dp) :: tile(nv*nv, naux)
      integer :: r, p

      call rccsd_vvstore_gather(store, nv, 1, tile)
      good = .true.
      checksum = 0.0_dp
      do p = 1, naux
         do r = 1, nv*nv
            if (salt == 0) then
               if (.not. same_bits(tile(r, p), 0.0_dp)) good = .false.
            else
               if (.not. same_bits(tile(r, p), pattern(r, p, salt))) good = .false.
            end if
            checksum = checksum + tile(r, p)
         end do
      end do
   end subroutine read_all

   subroutine agree_bits(comm, value, same)
      !! True when `value` is the same bits on every rank of `comm`
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: value
      logical, intent(out) :: same

      real(dp) :: lo(1), hi(1)

      lo(1) = value
      hi(1) = value
      call allreduce(comm, lo, op=MPI_MIN)
      call allreduce(comm, hi, op=MPI_MAX)
      same = same_bits(lo(1), hi(1)) .and. same_bits(lo(1), value)
   end subroutine agree_bits

   subroutine one_size(comm, nv, naux, nbad)
      !! open, the zero, the two writes, the two reads and the checksum, close, for one size
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: nv, naux
      integer(int32), intent(inout) :: nbad

      type(trc_rccsd_vvstore_t) :: store
      logical :: good, same
      real(dp) :: sum1

      call rccsd_vvstore_open(store, comm, nv, naux)
      call report(comm, "open: the store is open with the sizes asked", &
                  store%is_open() .and. store%nv == nv .and. store%naux == naux .and. store%node_size() >= 1 .and. &
                  store%node_rank() >= 0 .and. store%node_rank() < store%node_size(), nbad)
      call report(comm, "host memory: the hook is what every rank of the node reads, and the real figure is the same on all", &
                  rccsd_vvstore_host_available(store, 12345_int64) == 12345_int64 .and. &
                  rccsd_vvstore_host_available(store) /= 0_int64, nbad)
      call write_columns(store, nv, naux)
      call rccsd_vvstore_sync(store)
      call read_all(store, nv, naux, 1, good, sum1)
      call report(comm, "every rank reads every column the ranks wrote, bit for bit", good, nbad)
      call agree_bits(comm, sum1, same)
      call report(comm, "the checksum of the array is the same bits on every rank", same, nbad)
      ! the rows: a second write over the whole array, by other ranks than wrote the first, after the reads are over
      call rccsd_vvstore_sync(store)
      call write_rows(store, nv, naux)
      call rccsd_vvstore_sync(store)
      call read_all(store, nv, naux, 2, good, sum1)
      call report(comm, "every rank reads every row the ranks wrote, bit for bit", good, nbad)
      call agree_bits(comm, sum1, same)
      call report(comm, "the checksum after the row writes is the same bits on every rank", same, nbad)
      call rccsd_vvstore_sync(store)
      call rccsd_vvstore_close(store)
      call report(comm, "close: the store is closed", .not. store%is_open() .and. store%nv == 0, nbad)
      call rccsd_vvstore_close(store)
      call report(comm, "close twice is harmless", .not. store%is_open(), nbad)
   end subroutine one_size

   subroutine run_all(comm, nbad)
      !! Every case; `nbad` is the largest failure count over the ranks
      type(comm_t), intent(in) :: comm
      integer(int32), intent(out) :: nbad

      type(trc_rccsd_vvstore_t) :: never, again
      integer :: biggest
      integer(int64) :: n

      nbad = 0
      ! close on a store that was never opened: nothing to free, nothing to call, and no collective
      call rccsd_vvstore_close(never)
      call report(comm, "close on a store that was never opened", .not. never%is_open(), nbad)
      call rccsd_vvstore_sync(never)
      call report(comm, "sync on a store that is not open does nothing", .not. never%is_open(), nbad)
      ! the sizes: 64-bit arithmetic and the index limit of the explicit-shape first extent
      n = rccsd_vvstore_elements(3000, 5000)
      call report(comm, "elements of (3000, 5000) is 4.5e10, above 2^31-1", n == 45000000000_int64 .and. n > huge(0_int32), &
                  nbad)
      n = rccsd_vvstore_elements(46341, 100000)
      call report(comm, "elements of (46341, 100000) is 46341^2 100000", n == 214748828100000_int64, nbad)
      call report(comm, "dims_ok: nv^2 at the default-integer limit passes, one above does not", &
                  rccsd_vvstore_dims_ok(46340, 5) .and. .not. rccsd_vvstore_dims_ok(46341, 5) .and. &
                  .not. rccsd_vvstore_dims_ok(0, 5) .and. .not. rccsd_vvstore_dims_ok(5, 0), nbad)
      ! two sizes one after the other in one process (the second also with fewer columns than ranks may be)
      call one_size(comm, 7, 13, nbad)
      call one_size(comm, 5, 3, nbad)
      ! the same store variable opened twice without a close in between: the second open closes the first (collective)
      call rccsd_vvstore_open(again, comm, 4, 9)
      call rccsd_vvstore_open(again, comm, 6, 11)
      call report(comm, "a second open of an open store reopens it with the new sizes", &
                  again%is_open() .and. again%nv == 6 .and. again%naux == 11, nbad)
      call rccsd_vvstore_close(again)
      call rccsd_vvstore_close(again)
      ! the node size the stores report is the largest node size of the run
      call rccsd_vvstore_open(again, comm, 3, 4)
      biggest = rccsd_vvstore_node_size(comm)
      call report(comm, "the largest node size is the size of a store's node on some rank and at most the run's", &
                  biggest >= again%node_size() .and. biggest <= comm%size(), nbad)
      call rccsd_vvstore_close(again)
      call allreduce(comm, nbad, op=MPI_MAX)
   end subroutine run_all

end module rccsd_vvstore_cases

program rccsd_vvstore_mpi
   use pic_types, only: int32
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use rccsd_vvstore_cases, only: run_all
   implicit none

   type(comm_t) :: comm
   integer(int32) :: nbad

   call pic_mpi_init()
   comm = comm_world()
   call run_all(comm, nbad)
   if (comm%rank() == 0) print "(a,i0,a)", merge("rccsd_vvstore_mpi: PASS (", "rccsd_vvstore_mpi: FAIL (", nbad == 0), &
      comm%size(), " ranks)"
   call comm%finalize()
   call pic_mpi_finalize()
   if (nbad /= 0) stop 1
end program rccsd_vvstore_mpi
