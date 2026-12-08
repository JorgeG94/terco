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
   !!   scatter       root's whole vector, in the xfer packing and in the DIIS packing, arrives as each owner's compact
   !!                 segment (positions of its two blocks, block 1 then 2), for root 0 and for the last rank
   !!   DIIS / upper  a NON-symmetric tensor: slab_to_diis_seg (slab and its transpose) equals the REAL DIIS pack
   !!                 (`rccsd_diis_pack`) at the rank's positions, t2 part; diis_seg_to_slab (diagonal 1/2) plus its
   !!                 transpose rebuilds the pair average 0.5 (x + x'), bitwise; and a scattered upper segment with
   !!                 upper_seg_to_slab plus the transpose rebuilds a symmetric tensor from its own segment alone;
   !!                 slab_to_diis_seg with offscale sqrt(2) equals the REAL DIIS error pack (`rccsd_diis_pack_err`); and
   !!                 packed_upper_add (twice, diagonal 1/2) plus the transpose is twice the symmetric tensor of a packed
   !!                 vector, bitwise
   !!   seg allgather every rank's COMPACT segment, a pure function of (rank, position), in either packing, gathered into
   !!                 the whole vector on every rank: bitwise the function at every position (rank 0's t1 block included);
   !!                 after a scatter of root's vector, a gather gives root's vector back everywhere. Both also on an
   !!                 exchange initialised `light` (no buffers), the one the distributed DIIS uses
   !!   refusals      a bad step, a bad root and a bad packing come back as a status on every rank with no message
   !!                 sent; they run FIRST, so every healthy exchange after them shows the ranks stayed in step. (A slab or
   !!                 vector of the wrong shape is an `error stop`, not testable here.)
   !!
   !! Sizes: (o, v) = (2, 7), (3, 5), (1, 3), (2, 1); the last two have v < 2N from 2 ranks on, so some blocks and
   !! slabs are empty. Each runs on both paths of the exchange: the host path and the direct one (the explicit-count
   !! pic-mpi calls inside `host_data use_device`; on a host build the host arrays go through them, which is what the
   !! `direct` argument of `init` is for). A GPU build runs the path `trc_mpi_device_direct()` picks (TERCO_MPI_DEVICE=0
   !! selects the host path: ctest registers that variant too) and never forces the direct one, which a non-CUDA-aware MPI
   !! would crash on. Messages above MSG_CHUNK are not exercised.
   !!
   !! A collective-MPI program: no internal procedures (NVHPC 26.5 + HPC-X). The cases are module procedures.
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, allreduce, MPI_MAX
   use pic_strings, only: to_string
   use trc_error, only: error_t
   use trc_rccsd_layout, only: rccsd_layout_ring_holder
   use trc_rccsd_exch, only: trc_rccsd_exch_t, rccsd_exch_ring_shift, rccsd_exch_transpose, rccsd_exch_packed_reduce, &
                             rccsd_exch_packed_allgather, rccsd_exch_packed_to_slab, rccsd_exch_slab_to_packed, &
                             rccsd_exch_scatter_segments, rccsd_exch_allgather_segments, rccsd_exch_slab_to_diis_seg, rccsd_exch_diis_seg_to_slab, rccsd_exch_packed_upper_add, &
                             rccsd_exch_upper_seg_to_slab, RCCSD_EXCH_SEG_UPPER, RCCSD_EXCH_SEG_DIIS
   use trc_rccsd_xfer, only: rccsd_xfer_pack
   use trc_rccsd_diis, only: rccsd_diis_pack, rccsd_diis_pack_err
   implicit none
   private
   public :: run_all

   integer, parameter :: SALT_RING = 1, SALT_TRANS = 2, SALT_RED = 3, SALT_GATH = 4, SALT_SCAT = 5, SALT_ASYM = 6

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
      integer :: ic
#ifndef TRC_DEVICE
      integer :: ip
#endif

      nbad = 0
      do ic = 1, size(OS)
#ifdef TRC_DEVICE
         ! the path the build and TERCO_MPI_DEVICE choose; never forced (a non-CUDA-aware MPI crashes on device addresses)
         call one_size(comm, OS(ic), VS(ic), .false., nbad)
#else
         do ip = 1, 2
            call one_size(comm, OS(ic), VS(ic), ip == 2, nbad)
         end do
#endif
      end do
      call allreduce(comm, nbad, op=MPI_MAX)
   end subroutine run_all

   subroutine one_size(comm, o, v, direct, nbad)
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: o, v
      logical, intent(in) :: direct   !! forced on a host build only (unused on a device build)
      integer(int32), intent(inout) :: nbad

      type(trc_rccsd_exch_t) :: ex, exl
      logical :: ok, okl

#ifdef TRC_DEVICE
      call ex%init(comm, o, v, ok)
      call exl%init(comm, o, v, okl, light=.true.)
#else
      call ex%init(comm, o, v, ok, direct)
      call exl%init(comm, o, v, okl, direct, light=.true.)
#endif
      call report(comm, "light init (o "//to_string(o)//", v "//to_string(v)//")", okl, nbad)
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
      call scatter_case(comm, ex, 0, nbad)
      call scatter_case(comm, ex, comm%size() - 1, nbad)
      call gather_seg_case(comm, ex, nbad)
      call diis_case(comm, ex, nbad)
      if (okl) then
         call scatter_case(comm, exl, 0, nbad)
         call gather_seg_case(comm, exl, nbad)
      end if
      call ex%release()
      call exl%release()
   end subroutine one_size

   subroutine refusal_case(comm, ex, nbad)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      integer(int32), intent(inout) :: nbad

      real(dp), allocatable :: xr(:, :, :, :), vis(:, :), seg(:), vec(:)
      type(error_t) :: st
      integer :: cur

      allocate (xr(ex%lay%no, ex%lay%no, ex%lay%nv, ex%lay%nb(ex%rank)))
      allocate (vis(max(ex%max_slab, 1_int64), 2), seg(1), vec(1))
      xr = 0.0_dp
      vis = 0.0_dp
      cur = 1
      call rccsd_exch_ring_shift(comm, ex, xr, vis, cur, 99, st)
      call report(comm, "a ring step out of range is refused", st%has_error(), nbad)
      call rccsd_exch_scatter_segments(comm, ex, -1, RCCSD_EXCH_SEG_UPPER, vec, seg, st)
      call report(comm, "a root that is no rank is refused", st%has_error(), nbad)
      call rccsd_exch_scatter_segments(comm, ex, 0, 77, vec, seg, st)
      call report(comm, "an unknown packing is refused", st%has_error(), nbad)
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
      !$acc enter data copyin(full) create(want)
      call rccsd_xfer_pack(o, v, full, want)
      !$acc update self(want)
      !$acc exit data delete(full, want)
      good = all(packed == want)
      call report(comm, "slab_to_packed + allgather equal the real pack of the whole tensor, bitwise", good, nbad)
      call rccsd_exch_packed_to_slab(ex, packed, slab2, st)
      call report(comm, "packed_to_slab status", .not. st%has_error(), nbad)
      !$acc update self(slab2)
      call report(comm, "packed_to_slab gives the slab back, bitwise (p > q elements from the owner of a)", all(slab2 == slab), nbad)
      !$acc exit data delete(packed, slab, slab2)
   end subroutine gather_case

   subroutine scatter_case(comm, ex, root, nbad)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      integer, intent(in) :: root
      integer(int32), intent(inout) :: nbad

      real(dp), allocatable :: vec(:), seg(:)
      integer :: kind, k, r
      integer(int64) :: pos, f, l, c, nvec
      type(error_t) :: st
      logical :: good

      r = ex%rank
      do kind = RCCSD_EXCH_SEG_UPPER, RCCSD_EXCH_SEG_DIIS
         if (kind == RCCSD_EXCH_SEG_UPPER) then
            nvec = ex%lay%nhalf()
         else
            nvec = ex%lay%diis_total()
         end if
         ! the whole vector only on root; the others pass a different array that must never be read
         if (r == root) then
            allocate (vec(nvec))
            call fill_n(int(nvec), 0, SALT_SCAT + kind, vec)
         else
            allocate (vec(1))
            vec = -4.0_dp
         end if
         if (kind == RCCSD_EXCH_SEG_UPPER) then
            allocate (seg(ex%lay%packed_len(r)))
         else
            allocate (seg(ex%lay%diis_len(r)))
         end if
         seg = -8.0_dp
         !$acc enter data copyin(vec, seg)
         call rccsd_exch_scatter_segments(comm, ex, root, kind, vec, seg, st)
         call report(comm, "scatter status", .not. st%has_error(), nbad)
         !$acc update self(seg)
         good = .true.
         c = 0
         do k = 1, 2
            if (kind == RCCSD_EXCH_SEG_UPPER) then
               f = ex%lay%packed_first(r, k)
               l = ex%lay%packed_last(r, k)
            else
               f = ex%lay%diis_first(r, k)
               l = ex%lay%diis_last(r, k)
            end if
            do pos = f, l
               c = c + 1
               if (seg(c) /= val(0, int(pos), SALT_SCAT + kind)) good = .false.
            end do
         end do
         call report(comm, "scatter_segments: every owner holds its blocks of root "//to_string(root)//"'s vector, kind "// &
                     to_string(kind)//", compact, bitwise", good .and. c == size(seg), nbad)
         !$acc exit data delete(vec, seg)
         deallocate (vec, seg)
      end do
   end subroutine scatter_case

   subroutine gather_seg_case(comm, ex, nbad)
      !! `rccsd_exch_allgather_segments` in both packings: segments that are a pure function of (rank, position), and a
      !! scatter followed by a gather
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      integer(int32), intent(inout) :: nbad

      real(dp), allocatable :: seg(:), full(:), want(:), vec(:)
      integer :: kind, k, q, r
      integer(int64) :: pos, f, l, c, nvec
      type(error_t) :: st
      logical :: good

      r = ex%rank
      do kind = RCCSD_EXCH_SEG_UPPER, RCCSD_EXCH_SEG_DIIS
         nvec = merge(ex%lay%nhalf(), ex%lay%diis_total(), kind == RCCSD_EXCH_SEG_UPPER)
         allocate (full(nvec), want(nvec), vec(nvec))
         ! what every rank must end with: position pos of rank q's block is val(q, pos)
         want = -5.0_dp
         do q = 0, ex%lay%nranks - 1
            do k = 1, 2
               f = merge(ex%lay%packed_first(q, k), ex%lay%diis_first(q, k), kind == RCCSD_EXCH_SEG_UPPER)
               l = merge(ex%lay%packed_last(q, k), ex%lay%diis_last(q, k), kind == RCCSD_EXCH_SEG_UPPER)
               do pos = f, l
                  want(pos) = val(q, int(pos), SALT_GATH + 10*kind)
               end do
            end do
         end do
         allocate (seg(merge(ex%lay%packed_len(r), ex%lay%diis_len(r), kind == RCCSD_EXCH_SEG_UPPER)))
         c = 0
         do k = 1, 2
            f = merge(ex%lay%packed_first(r, k), ex%lay%diis_first(r, k), kind == RCCSD_EXCH_SEG_UPPER)
            l = merge(ex%lay%packed_last(r, k), ex%lay%diis_last(r, k), kind == RCCSD_EXCH_SEG_UPPER)
            do pos = f, l
               c = c + 1
               seg(c) = val(r, int(pos), SALT_GATH + 10*kind)
            end do
         end do
         full = -7.0_dp
         !$acc enter data copyin(seg, full)
         call rccsd_exch_allgather_segments(comm, ex, kind, seg, full, st)
         call report(comm, "allgather_segments status", .not. st%has_error(), nbad)
         !$acc update self(full)
         call report(comm, "allgather_segments: every rank holds every rank's compact segment in place, kind "// &
                     to_string(kind)//", bitwise", all(full == want), nbad)
         !$acc exit data delete(seg, full)
         deallocate (seg)
         ! a scatter of root's vector and a gather of the segments it made: the vector back, on every rank
         call fill_n(int(nvec), 0, SALT_GATH + 100 + kind, vec)
         allocate (seg(merge(ex%lay%packed_len(r), ex%lay%diis_len(r), kind == RCCSD_EXCH_SEG_UPPER)))
         seg = -8.0_dp
         full = -6.0_dp
         if (r == 0) full = vec
         !$acc enter data copyin(seg, full)
         call rccsd_exch_scatter_segments(comm, ex, 0, kind, full, seg, st)
         call report(comm, "scatter before the gather: status", .not. st%has_error(), nbad)
         !$acc exit data delete(full)
         full = -6.0_dp
         !$acc enter data copyin(full)
         call rccsd_exch_allgather_segments(comm, ex, kind, seg, full, st)
         call report(comm, "scatter then allgather: status", .not. st%has_error(), nbad)
         !$acc update self(full)
         good = all(full == vec)
         call report(comm, "scatter then allgather gives root's vector back on every rank, kind "//to_string(kind)//", bitwise", &
                     good, nbad)
         !$acc exit data delete(seg, full)
         deallocate (seg, full, want, vec)
      end do
   end subroutine gather_seg_case

   subroutine diis_case(comm, ex, nbad)
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_exch_t), intent(inout) :: ex
      integer(int32), intent(inout) :: nbad

      real(dp), allocatable :: full(:, :, :, :), slab(:, :, :, :), tslab(:, :, :, :), lo(:, :, :, :), tlo(:, :, :, :)
      real(dp), allocatable :: a1(:), vref(:), seg(:), verr(:), seg2(:), z2(:, :, :, :)
      integer :: o, v, r, c, nov, i, j, a, b, k
      integer(int64) :: pos, f, l, cc
      type(error_t) :: st
      logical :: good

      o = ex%lay%no
      v = ex%lay%nv
      r = ex%rank
      nov = o*v
      allocate (full(o, o, v, v), slab(o, o, v, ex%lay%nb(r)), tslab(o, o, v, ex%lay%nb(r)))
      allocate (lo(o, o, v, ex%lay%nb(r)), tlo(o, o, v, ex%lay%nb(r)))
      allocate (a1(nov), vref(ex%lay%diis_total()), seg(ex%lay%diis_len(r)))
      ! a tensor WITHOUT pair symmetry: the DIIS element is the average of the pair
      call fill_n(size(full), 7, SALT_ASYM, full)
      a1 = 0.0_dp
      do c = 1, ex%lay%nb(r)
         slab(:, :, :, c) = full(:, :, :, ex%lay%global_col(r, c))
      end do
      tslab = -2.0_dp
      seg = -6.0_dp
      vref = -1.0_dp
      !$acc enter data copyin(full, slab, tslab, a1, seg) create(vref)
      call rccsd_exch_transpose(comm, ex, slab, tslab, st)
      call report(comm, "diis_case: transpose status", .not. st%has_error(), nbad)
      call rccsd_exch_slab_to_diis_seg(ex, slab, tslab, seg, st)
      call report(comm, "slab_to_diis_seg status", .not. st%has_error(), nbad)
      call rccsd_diis_pack(o, v, a1, full, vref)
      !$acc update self(seg, vref)
      good = .true.
      cc = 0
      do k = 1, 2
         f = ex%lay%diis_first(r, k)
         l = ex%lay%diis_last(r, k)
         do pos = f, l
            cc = cc + 1
            if (pos > nov) then
               if (seg(cc) /= vref(pos)) good = .false.
            else
               if (seg(cc) /= -6.0_dp) good = .false.   ! the t1 block is the caller's: untouched
            end if
         end do
      end do
      call report(comm, "slab_to_diis_seg equals the real DIIS pack at the rank's positions (t1 untouched), bitwise", good, nbad)
      ! the same segment as the ERROR vector (off-diagonal times sqrt(2)): the real DIIS error pack of (old = 0, new = full)
      allocate (verr(ex%lay%diis_total()), seg2(ex%lay%diis_len(r)), z2(o, o, v, v))
      z2 = 0.0_dp
      seg2 = -6.0_dp
      verr = -1.0_dp
      !$acc enter data copyin(seg2, z2, verr)
      call rccsd_exch_slab_to_diis_seg(ex, slab, tslab, seg2, st, offscale=1.4142135623730951_dp)
      call report(comm, "slab_to_diis_seg (error) status", .not. st%has_error(), nbad)
      call rccsd_diis_pack_err(o, v, a1, z2, a1, full, verr)
      !$acc update self(seg2, verr)
      good = .true.
      cc = 0
      do k = 1, 2
         f = ex%lay%diis_first(r, k)
         l = ex%lay%diis_last(r, k)
         do pos = f, l
            cc = cc + 1
            if (pos > nov) then
               if (seg2(cc) /= verr(pos)) good = .false.
            else
               if (seg2(cc) /= -6.0_dp) good = .false.
            end if
         end do
      end do
      call report(comm, "slab_to_diis_seg with offscale sqrt(2) equals the real DIIS error pack, bitwise", good, nbad)
      !$acc exit data delete(seg2, z2, verr)
      deallocate (verr, seg2, z2)
      ! DIIS segment -> lower part of the slab (diagonal 1/2), plus its transpose: the pair average
      lo = 5.0_dp
      !$acc enter data copyin(lo) create(tlo)
      call rccsd_exch_diis_seg_to_slab(ex, seg, 0.5_dp, lo, st)
      call report(comm, "diis_seg_to_slab status", .not. st%has_error(), nbad)
      call rccsd_exch_transpose(comm, ex, lo, tlo, st)
      !$acc update self(lo, tlo)
      good = .true.
      do c = 1, ex%lay%nb(r)
         b = ex%lay%global_col(r, c)
         do a = 1, v
            do j = 1, o
               do i = 1, o
                  if (lo(i, j, a, c) + tlo(i, j, a, c) /= 0.5_dp*(full(i, j, a, b) + full(j, i, b, a))) good = .false.
               end do
            end do
         end do
      end do
      call report(comm, "diis_seg_to_slab + transpose rebuilds the pair average, bitwise (diagonal once)", good, nbad)
      !$acc exit data delete(full, slab, tslab, a1, seg, vref, lo, tlo)
      ! an upper segment of a symmetric tensor, scattered from root, rebuilds the tensor with the transpose
      deallocate (a1, vref, seg)
      allocate (vref(ex%lay%nhalf()), seg(ex%lay%packed_len(r)))
      do b = 1, v
         do a = 1, v
            do j = 1, o
               do i = 1, o
                  full(i, j, a, b) = sym_val(i + o*(a - 1), j + o*(b - 1))
               end do
            end do
         end do
      end do
      !$acc enter data copyin(full) create(vref)
      call rccsd_xfer_pack(o, v, full, vref)
      !$acc update self(vref)
      !$acc exit data delete(full, vref)
      seg = -1.0_dp
      !$acc enter data copyin(vref, seg, lo) create(tlo)
      call rccsd_exch_scatter_segments(comm, ex, ex%lay%nranks - 1, RCCSD_EXCH_SEG_UPPER, vref, seg, st)
      call report(comm, "scatter of the xfer pack status", .not. st%has_error(), nbad)
      call rccsd_exch_upper_seg_to_slab(ex, seg, 0.5_dp, lo, st)
      call report(comm, "upper_seg_to_slab status", .not. st%has_error(), nbad)
      call rccsd_exch_transpose(comm, ex, lo, tlo, st)
      !$acc update self(lo, tlo)
      good = .true.
      do c = 1, ex%lay%nb(r)
         b = ex%lay%global_col(r, c)
         do a = 1, v
            do j = 1, o
               do i = 1, o
                  if (lo(i, j, a, c) + tlo(i, j, a, c) /= sym_val(i + o*(a - 1), j + o*(b - 1))) good = .false.
               end do
            end do
         end do
      end do
      call report(comm, "upper segment + transpose rebuilds the symmetric tensor from its own segment, bitwise", good, nbad)
      ! the whole packed vector (every position valid): packed_upper_add twice onto zero, diagonal 1/2, and the transpose
      lo = 0.0_dp
      !$acc update device(lo)
      call rccsd_exch_packed_upper_add(ex, vref, 0.5_dp, lo, st)
      call rccsd_exch_packed_upper_add(ex, vref, 0.5_dp, lo, st)
      call report(comm, "packed_upper_add status", .not. st%has_error(), nbad)
      call rccsd_exch_transpose(comm, ex, lo, tlo, st)
      !$acc update self(lo, tlo)
      good = .true.
      do c = 1, ex%lay%nb(r)
         b = ex%lay%global_col(r, c)
         do a = 1, v
            do j = 1, o
               do i = 1, o
                  if (lo(i, j, a, c) + tlo(i, j, a, c) /= 2.0_dp*sym_val(i + o*(a - 1), j + o*(b - 1))) good = .false.
               end do
            end do
         end do
      end do
      call report(comm, "packed_upper_add (twice) + transpose is twice the symmetric tensor of the packed vector, bitwise", &
                  good, nbad)
      !$acc exit data delete(vref, seg, lo, tlo)
   end subroutine diis_case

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
