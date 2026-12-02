module rccsd_exch_cases
   !!
   !! The exchanges of the distributed RI-CCSD layout (src/post_hf/ccsd/trc_rccsd_exch.F90) over MPI ranks, each primitive
   !! against a reference built WITHOUT the primitive: every rank's data is a pure function of (rank, index), so every
   !! rank can rebuild what any other holds and compute what it should have received. Bitwise (no tolerance) everywhere:
   !! the exchanges move numbers, and the reduce adds them in the stated ring order, which the reference reproduces.
   !! The numbers are not round (1 / (1 + mod(...)) - 0.37), so a sum in another order differs in the last bits.
   !!
   !!   ring pass     after each of the N - 1 shifts of a full pass the visiting buffer holds the slab of
   !!                 `rccsd_layout_ring_holder(rank, N, step + 1)`, all of it
   !!   transpose     t(i,j,a,b) = S(j,i,b,a) for the rank's b and every a, S(j,i,b,a) read from the slab of owner(a)
   !!   reduce        the rank's two packed segments of the partial hold the ring-order sum of every rank's partial
   !!   allgather     every rank holds the whole vector; a pair-symmetric tensor cut into slabs, `slab_to_packed`,
   !!                 allgathered equals the real pack of the whole tensor, and `packed_to_slab` gives the slab back
   !!   refusals      a bad step, a slab or a partial of the wrong shape come back as a status on every rank with no
   !!                 message sent; they run FIRST, so every healthy exchange after them shows the ranks stayed in step
   !!
   !! Sizes: (o, v) = (2, 7), (3, 5), (1, 3), (2, 1); the last two have v < 2N from 2 ranks on, so some blocks and
   !! slabs are empty. Each runs on both paths of the exchange: the host path and the direct one (the explicit-count
   !! pic-mpi calls inside `host_data use_device`; on a host build the host arrays go through them, which is what the
   !! `direct` argument of `init` is for).
   !!
   !! A collective-MPI program: no internal procedures (NVHPC 26.5 + HPC-X). The cases are module procedures.
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, allreduce, MPI_MAX
   use pic_strings, only: to_string
   use trc_error, only: error_t
   use trc_rccsd_layout, only: rccsd_layout_ring_holder
   use trc_rccsd_exch, only: trc_rccsd_exch_t, rccsd_exch_ring_shift, rccsd_exch_transpose, rccsd_exch_packed_reduce, &
                             rccsd_exch_packed_allgather, rccsd_exch_packed_to_slab, rccsd_exch_slab_to_packed
   use trc_rccsd_xfer, only: rccsd_xfer_pack
   implicit none
   private
   public :: run_all

   integer, parameter :: SALT_RING = 1, SALT_TRANS = 2, SALT_RED = 3, SALT_GATH = 4

contains

   pure function val(q, idx, salt) result(x)
      !! A deterministic number of rank q, position idx
      integer, intent(in) :: q, idx, salt
      real(dp) :: x

      x = 1.0_dp/real(1 + mod(idx*7919 + q*104729 + salt*1301 + 17, 100003), dp) - 0.37_dp
   end function val

   pure function sym_val(p, q) result(x)
      !! A pair-symmetric number of the pair (p, q): the same for (p, q) and (q, p)
      integer, intent(in) :: p, q
      real(dp) :: x

      x = 1.0_dp/real(1 + mod(min(p, q)*131 + max(p, q)*7919, 100003), dp) + 0.25_dp
   end function sym_val

   subroutine fill_n(n, q, salt, x)
      !! x(t) = val(q, t, salt), t = 1 .. n
      integer, intent(in) :: n, q, salt
      real(dp), intent(out) :: x(n)
      integer :: t

      do t = 1, n
         x(t) = val(q, t, salt)
      end do
   end subroutine fill_n

   subroutine report(comm, what, good, nbad)
      type(comm_t), intent(in) :: comm
      character(len=*), intent(in) :: what
      logical, intent(in) :: good
      integer(int32), intent(inout) :: nbad

      if (.not. good) then
         nbad = nbad + 1
         write (*, "(a,i0,2a)") "rccsd_exch_mpi: rank ", comm%rank(), " FAILED: ", what
      end if
   end subroutine report

   subroutine run_all(comm, nbad)
      !! Every case on every size and path; `nbad` is the largest failure count over the ranks
      type(comm_t), intent(in) :: comm
      integer(int32), intent(out) :: nbad

      integer, parameter :: OS(*) = [2, 3, 1, 2], VS(*) = [7, 5, 3, 1]
      integer :: ic, ip

      nbad = 0
      do ic = 1, size(OS)
         do ip = 1, 2
            call one_size(comm, OS(ic), VS(ic), ip == 2, nbad)
         end do
      end do
      call allreduce(comm, nbad, op=MPI_MAX)
   end subroutine run_all

   subroutine one_size(comm, o, v, direct, nbad)
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: o, v
      logical, intent(in) :: direct
      integer(int32), intent(inout) :: nbad

      type(trc_rccsd_exch_t) :: ex
      logical :: ok

      call ex%init(comm, o, v, ok, direct)
      call report(comm, "init (o "//to_string(o)//", v "//to_string(v)//")", ok, nbad)
      if (.not. ok) then
         call ex%release()
         return
      end if
      call refusal_case(comm, ex, nbad)
      call ring_case(comm, ex, nbad)
      call transpose_case(comm, ex, nbad)
      call reduce_case(comm, ex, nbad)
      call gather_case(comm, ex, nbad)
      call ex%release()
   end subroutine one_size

   subroutine refusal_case(comm, ex, nbad)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      integer(int32), intent(inout) :: nbad

      real(dp), allocatable :: xr(:, :, :, :), bad(:, :, :, :), vis(:, :), part(:)
      type(error_t) :: st
      integer :: cur

      allocate (xr(ex%lay%no, ex%lay%no, ex%lay%nv, ex%lay%nb(ex%rank)))
      allocate (bad(ex%lay%no, ex%lay%no, ex%lay%nv, ex%lay%nb(ex%rank) + 1))
      allocate (vis(max(ex%max_slab, 1_int64), 2), part(ex%lay%nhalf() + 1))
      xr = 0.0_dp
      bad = 0.0_dp
      vis = 0.0_dp
      part = 0.0_dp
      cur = 1
      call rccsd_exch_ring_shift(comm, ex, xr, vis, cur, 99, st)
      call report(comm, "a ring step out of range is refused", st%has_error(), nbad)
      call rccsd_exch_ring_shift(comm, ex, bad, vis, cur, 0, st)
      call report(comm, "a ring slab of the wrong shape is refused", st%has_error(), nbad)
      call rccsd_exch_transpose(comm, ex, bad, xr, st)
      call report(comm, "a transpose input of the wrong shape is refused", st%has_error(), nbad)
      call rccsd_exch_packed_reduce(comm, ex, part, st)
      call report(comm, "a packed partial of the wrong length is refused", st%has_error(), nbad)
      call rccsd_exch_packed_allgather(comm, ex, part, st)
      call report(comm, "a packed vector of the wrong length is refused", st%has_error(), nbad)
   end subroutine refusal_case

   subroutine ring_case(comm, ex, nbad)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      integer(int32), intent(inout) :: nbad

      real(dp), allocatable :: xr(:, :, :, :), vis(:, :)
      integer :: n, r, step, cur, h, t
      type(error_t) :: st
      logical :: good

      n = ex%lay%nranks
      r = ex%rank
      allocate (xr(ex%lay%no, ex%lay%no, ex%lay%nv, ex%lay%nb(r)), vis(max(ex%max_slab, 1_int64), 2))
      call fill_n(size(xr), r, SALT_RING, xr)
      vis = -7.0_dp
      !$acc enter data copyin(xr, vis)
      cur = 1
      do step = 0, max(n - 2, 0)
         call rccsd_exch_ring_shift(comm, ex, xr, vis, cur, step, st)
         call report(comm, "ring_shift status, step "//to_string(step), .not. st%has_error(), nbad)
         h = rccsd_layout_ring_holder(r, n, step + 1)
         !$acc update self(vis)
         good = .true.
         do t = 1, int(ex%lay%slab_elems(h))
            if (vis(t, cur) /= val(h, t, SALT_RING)) good = .false.
         end do
         call report(comm, "ring_shift: the visiting slab is rank "//to_string(h)//"'s, step "//to_string(step), good, nbad)
      end do
      !$acc exit data delete(xr, vis)
   end subroutine ring_case

   subroutine transpose_case(comm, ex, nbad)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      integer(int32), intent(inout) :: nbad

      real(dp), allocatable :: s(:, :, :, :), tt(:, :, :, :)
      integer :: o, v, r, i, j, a, bl, b, q, al, idx
      type(error_t) :: st
      logical :: good

      o = ex%lay%no
      v = ex%lay%nv
      r = ex%rank
      allocate (s(o, o, v, ex%lay%nb(r)), tt(o, o, v, ex%lay%nb(r)))
      call fill_n(size(s), r, SALT_TRANS, s)
      tt = -5.0_dp
      !$acc enter data copyin(s, tt)
      call rccsd_exch_transpose(comm, ex, s, tt, st)
      call report(comm, "transpose status", .not. st%has_error(), nbad)
      !$acc update self(tt)
      good = .true.
      do bl = 1, ex%lay%nb(r)
         b = ex%lay%global_col(r, bl)
         do a = 1, v
            q = ex%lay%owner(a)
            al = ex%lay%local_col(a)
            do j = 1, o
               do i = 1, o
                  ! S(j,i,b,a) is element (j,i,b,al) of rank q's slab
                  idx = j + o*(i - 1) + o*o*((b - 1) + v*(al - 1))
                  if (tt(i, j, a, bl) /= val(q, idx, SALT_TRANS)) good = .false.
               end do
            end do
         end do
      end do
      call report(comm, "transpose: t(i,j,a,b) = S(j,i,b,a) of the owner of a, bitwise", good, nbad)
      !$acc exit data delete(s, tt)
   end subroutine transpose_case

   subroutine reduce_case(comm, ex, nbad)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      integer(int32), intent(inout) :: nbad

      real(dp), allocatable :: part(:)
      integer :: n, r, d, k
      integer(int64) :: pos
      real(dp) :: acc
      type(error_t) :: st
      logical :: good

      n = ex%lay%nranks
      r = ex%rank
      allocate (part(ex%lay%nhalf()))
      call fill_n(size(part), r, SALT_RED, part)
      !$acc enter data copyin(part)
      call rccsd_exch_packed_reduce(comm, ex, part, st)
      call report(comm, "packed_reduce status", .not. st%has_error(), nbad)
      !$acc update self(part)
      good = .true.
      do k = 1, 2
         do pos = ex%lay%packed_first(r, k), ex%lay%packed_last(r, k)
            ! ring order: own, then rank - 1, rank - 2, ...
            acc = val(r, int(pos), SALT_RED)
            do d = 1, n - 1
               acc = acc + val(modulo(r - d, n), int(pos), SALT_RED)
            end do
            if (part(pos) /= acc) good = .false.
         end do
      end do
      call report(comm, "packed_reduce: owned segments are the ring-order sum of the partials, bitwise", good, nbad)
      !$acc exit data delete(part)
   end subroutine reduce_case

   subroutine gather_case(comm, ex, nbad)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      integer(int32), intent(inout) :: nbad

      real(dp), allocatable :: packed(:), want(:), slab(:, :, :, :), slab2(:, :, :, :), full(:, :, :, :)
      integer :: o, v, r, q, k, i, j, a, b, c
      integer(int64) :: pos, nhalf
      type(error_t) :: st
      logical :: good

      o = ex%lay%no
      v = ex%lay%nv
      r = ex%rank
      nhalf = ex%lay%nhalf()
      ! (1) an allgather of arbitrary segment contents: rank q's positions hold val(q, pos)
      allocate (packed(nhalf), want(nhalf))
      packed = -9.0_dp
      do q = 0, ex%lay%nranks - 1
         do k = 1, 2
            do pos = ex%lay%packed_first(q, k), ex%lay%packed_last(q, k)
               want(pos) = val(q, int(pos), SALT_GATH)
               if (q == r) packed(pos) = want(pos)
            end do
         end do
      end do
      !$acc enter data copyin(packed)
      call rccsd_exch_packed_allgather(comm, ex, packed, st)
      call report(comm, "packed_allgather status", .not. st%has_error(), nbad)
      !$acc update self(packed)
      call report(comm, "packed_allgather: every rank holds every segment, bitwise", all(packed == want), nbad)
      !$acc exit data delete(packed)
      ! (2) a pair-symmetric tensor: slab -> packed segments -> allgather -> equals the real pack -> slab again
      allocate (full(o, o, v, v), slab(o, o, v, ex%lay%nb(r)), slab2(o, o, v, ex%lay%nb(r)))
      do b = 1, v
         do a = 1, v
            do j = 1, o
               do i = 1, o
                  full(i, j, a, b) = sym_val(i + o*(a - 1), j + o*(b - 1))
               end do
            end do
         end do
      end do
      do c = 1, ex%lay%nb(r)
         slab(:, :, :, c) = full(:, :, :, ex%lay%global_col(r, c))
      end do
      slab2 = -3.0_dp
      packed = -9.0_dp
      !$acc enter data copyin(packed, slab, slab2)
      call rccsd_exch_slab_to_packed(ex, slab, packed, st)
      call report(comm, "slab_to_packed status", .not. st%has_error(), nbad)
      call rccsd_exch_packed_allgather(comm, ex, packed, st)
      call report(comm, "packed_allgather status (symmetric tensor)", .not. st%has_error(), nbad)
      !$acc update self(packed)
      call rccsd_xfer_pack(o, v, full, want)
      good = all(packed == want)
      call report(comm, "slab_to_packed + allgather equal the real pack of the whole tensor, bitwise", good, nbad)
      call rccsd_exch_packed_to_slab(ex, packed, slab2, st)
      call report(comm, "packed_to_slab status", .not. st%has_error(), nbad)
      !$acc update self(slab2)
      call report(comm, "packed_to_slab gives the slab back, bitwise (p > q elements from the owner of a)", all(slab2 == slab), nbad)
      !$acc exit data delete(packed, slab, slab2)
   end subroutine gather_case

end module rccsd_exch_cases

program rccsd_exch_mpi
   use pic_types, only: int32
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use rccsd_exch_cases, only: run_all
   implicit none

   type(comm_t) :: comm
   integer(int32) :: nbad

   call pic_mpi_init()
   comm = comm_world()
   call run_all(comm, nbad)
   if (comm%rank() == 0) print "(a,i0,a)", merge("rccsd_exch_mpi: PASS (", "rccsd_exch_mpi: FAIL (", nbad == 0), comm%size(), " ranks)"
   call pic_mpi_finalize()
   if (nbad /= 0) stop 1
end program rccsd_exch_mpi
