module check_rccsd_layout_suite
   !!
   !! The split of the RI-CCSD amplitudes by virtual index over the ranks (trc_rccsd_layout), as a test-drive suite, in
   !! one process (no MPI): the 2N blocks cover 1 .. v exactly once and are disjoint, the owner and the local column of
   !! every virtual agree with the ranges and round-trip, v < 2N leaves empty blocks without a gap, N = 1 is the whole
   !! range in order (slab = full, one packed vector), the ladder columns and the packed lengths balance across ranks
   !! within a stated bound (measured over v < 400, N <= 16, o in 1, 2, 3, 5, 24: ladder spread at most 1.25 (v + 1),
   !! packed spread at most o^2 v; the bounds asserted are 2 (v + 1) and 2 o^2 v) and sum to the whole, and the packed segments are
   !! the positions the REAL pack of trc_rccsd_xfer writes: an array whose element holds its own (i,j,a,b) is packed and
   !! every packed position must lie in the segment of the owner of the b it came from, every position in exactly one.
   !! The same for the DIIS packing (trc_rccsd_diis, lower triangle, t1 first), packed by the real `rccsd_diis_pack`, t1
   !! prefix included: its positions 1 .. o v belong to rank 0's first segment.
   !! At the production sizes, (o, v) = (24, 1002) and (24, 2300) (o v = 55200, o v (o v + 1) overflows 32 bits), the
   !! 2N DIIS blocks taken in block order are contiguous from position 1 to the whole vector's length (the DIIS's own
   !! `rccsd_diis_packed_len`), and each rank's segment fits a 32-bit count.
   !! The kernels run on the device in a GPU build, so the arrays given to the real packs are mapped here.
   !! The index arithmetic of the packed vector at the sizes where a default integer overflows, with no array of that size:
   !! (o, v, N) = (42, 1590, 16) (the uracil dimer, 2.23e9 elements) and (130, 858, 64) (heme, 6.2e9): every block's first and
   !! last position, packed and DIIS, against a reference that adds the columns one by one in 64 bits, the blocks tiling
   !! 1 .. total, the pack's and the DIIS's position of sampled elements of t2 (past 2^31-1 among them) against a
   !! decoding by division, and the one extent that stays 32-bit, a rank's segment: where it is above 2^31-1 (heme on two ranks,
   !! a one-rank history of the uracil dimer) the ranks must be more.
   !!
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int32, int64
   use pic_strings, only: to_string
   use trc_rccsd_layout, only: trc_rccsd_layout_t, rccsd_layout_ring_holder, rccsd_layout_min_slab_ranks
   use trc_rccsd_xfer, only: rccsd_xfer_pack, rccsd_xfer_packed_position
   use trc_rccsd_diis, only: rccsd_diis_pack, rccsd_diis_packed_len, rccsd_diis_pair_position
   implicit none
   private
   public :: collect_rccsd_layout

   integer, parameter :: NV_LIST(*) = [1, 2, 3, 4, 7, 8, 11, 20, 33, 64]
   integer, parameter :: NR_LIST(*) = [1, 2, 3, 4, 5, 8]

contains

   subroutine collect_rccsd_layout(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("blocks cover 1..v once, owners and local columns agree", test_cover), &
                  new_unittest("v < 2N: empty blocks, no gap", test_small_v), &
                  new_unittest("one rank: the slab is the whole range, the segment the whole vector", test_one_rank), &
                  new_unittest("ladder columns and packed lengths balance within the bound", test_balance), &
                  new_unittest("packed segments are the positions kernel_pack writes", test_segments_vs_pack), &
                  new_unittest("DIIS segments are the positions the real DIIS pack writes, t1 on rank 0", test_diis_segments), &
                  new_unittest("DIIS segments at the production sizes (o v above 46340): 64-bit, contiguous", test_diis_production), &
                  new_unittest("64-bit offsets of the packed vector at o 42 v 1590 and o 130 v 858 against column sums", &
                               test_index64_blocks), &
                  new_unittest("64-bit positions of t2 elements past 2^31-1 in the pack and the DIIS pack", test_index64_elements), &
                  new_unittest("a segment above 2^31-1 elements is the one extent no 64-bit index helps", test_segment_limit), &
                  new_unittest("ring schedule: every (rank, slab) pair meets exactly once, N = 1..6, empty slabs too", &
                               test_ring_schedule), &
                  new_unittest("per-slab extents at o 42 v 1590 (16 ranks) and o 130 v 858 (64): 32-bit, the whole array is not", &
                               test_slab_extents), &
                  new_unittest("the slab limit names a rank count at which two slabs are a 32-bit extent", test_min_slab_ranks), &
                  new_unittest("the worked example of the module header", test_worked_example), &
                  new_unittest("ring holder and refused sizes", test_misc) &
                  ]
   end subroutine collect_rccsd_layout

   subroutine make(lay, o, v, n)
      type(trc_rccsd_layout_t), intent(out) :: lay
      integer, intent(in) :: o, v, n
      logical :: ok

      call lay%init(o, v, n, ok)
      if (.not. ok) error stop "check_rccsd_layout: layout refused a valid size"
   end subroutine make

   subroutine test_cover(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer :: iv, in, v, n, r, k, b, b0, b1, cnt(0:200), nbsum, c

      do iv = 1, size(NV_LIST)
         do in = 1, size(NR_LIST)
            v = NV_LIST(iv)
            n = NR_LIST(in)
            call make(lay, 2, v, n)
            cnt = 0
            nbsum = 0
            do r = 0, n - 1
               nbsum = nbsum + lay%nb(r)
               c = 0
               do k = 1, 2
                  call lay%range(r, k, b0, b1)
                  call check(error, b1 >= b0 - 1, "a range has a non-negative width")
                  if (allocated(error)) return
                  call check(error, abs(b1 - b0 + 1 - v/(2*n)) <= 1, "block widths are floor or ceil of v / 2N")
                  if (allocated(error)) return
                  do b = b0, b1
                     cnt(b) = cnt(b) + 1
                     call check(error, lay%owner(b) == r, "owner(b) is the rank whose range holds b")
                     if (allocated(error)) return
                     c = c + 1
                     call check(error, lay%local_col(b) == c, "local columns count up through the blocks in order")
                     if (allocated(error)) return
                     call check(error, lay%global_col(r, c) == b, "global_col inverts local_col")
                     if (allocated(error)) return
                  end do
               end do
               call check(error, c == lay%nb(r), "nb is the number of owned virtuals")
               if (allocated(error)) return
            end do
            call check(error, all(cnt(1:v) == 1) .and. cnt(0) == 0 .and. all(cnt(v + 1:200) == 0), &
                       "every virtual in exactly one block of one rank")
            if (allocated(error)) return
            call check(error, nbsum == v, "the slabs add up to v columns")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_cover

   subroutine test_small_v(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer :: r, k, b0, b1, nempty, last

      ! v = 3 over N = 4 ranks: eight blocks, three of width one, five empty
      call make(lay, 3, 3, 4)
      nempty = 0
      last = 0
      do k = 0, 7
         call check(error, lay%edge(k + 1) >= lay%edge(k), "the edges do not decrease")
         if (allocated(error)) return
      end do
      do r = 0, 3
         do k = 1, 2
            call lay%range(r, k, b0, b1)
            if (b1 < b0) nempty = nempty + 1
         end do
      end do
      call check(error, nempty == 5, "five of the eight blocks are empty at v = 3, N = 4")
      if (allocated(error)) return
      call check(error, lay%owner(1) >= 0 .and. lay%owner(2) >= 0 .and. lay%owner(3) >= 0, "every virtual is owned")
      if (allocated(error)) return
      do r = 0, 3
         call check(error, lay%slab_elems(r) == int(9, int64)*3*lay%nb(r), "slab_elems is o o v nb")
         if (allocated(error)) return
         last = last + lay%nb(r)
      end do
      call check(error, last == 3, "the columns add up to v")
      if (allocated(error)) return
      ! v = 0: nothing owned anywhere
      call make(lay, 2, 0, 3)
      call check(error, lay%nb(0) == 0 .and. lay%nb(2) == 0 .and. lay%packed_len(1) == 0, "v = 0: empty everywhere")
   end subroutine test_small_v

   subroutine test_one_rank(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer :: v, b, b0, b1, c0, c1, o

      do v = 1, 9
         o = 3
         call make(lay, o, v, 1)
         call lay%range(0, 1, b0, b1)
         call lay%range(0, 2, c0, c1)
         call check(error, b0 == 1 .and. c1 == v .and. c0 == b1 + 1, "the two blocks are 1 .. v in order")
         if (allocated(error)) return
         call check(error, lay%nb(0) == v, "the slab has every column")
         if (allocated(error)) return
         do b = 1, v
            call check(error, lay%local_col(b) == b .and. lay%owner(b) == 0, "local column = global column")
            if (allocated(error)) return
         end do
         call check(error, lay%packed_first(0, 1) == 1 .and. lay%packed_last(0, 2) == lay%nhalf(), &
                    "the segments span the whole packed vector")
         if (allocated(error)) return
         call check(error, lay%packed_last(0, 1) + 1 == lay%packed_first(0, 2), "the two segments are adjacent")
         if (allocated(error)) return
         call check(error, lay%slab_elems(0) == int(o*o*v*v, int64) .and. lay%block_slab_offset(0, 1) == 0 .and. &
                    lay%block_slab_offset(0, 2) == int(o*o*v*(b1), int64), "slab = the full o o v v array")
         if (allocated(error)) return
         call check(error, lay%ladder_cols(0) == int(v, int64)*(v + 1)/2, "all the ladder columns")
         if (allocated(error)) return
      end do
   end subroutine test_one_rank

   subroutine test_balance(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer :: iv, in, io, v, n, o, r
      integer(int64) :: lmin, lmax, pmin, pmax, lsum, psum
      integer, parameter :: VS(*) = [20, 60, 133, 400, 1002]
      integer, parameter :: NS(*) = [1, 2, 3, 4, 7, 8, 16]
      integer, parameter :: OS(*) = [1, 5, 24]

      do iv = 1, size(VS)
         do in = 1, size(NS)
            do io = 1, size(OS)
               v = VS(iv)
               n = NS(in)
               o = OS(io)
               call make(lay, o, v, n)
               lmin = huge(0_int64)
               lmax = 0
               pmin = huge(0_int64)
               pmax = 0
               lsum = 0
               psum = 0
               do r = 0, n - 1
                  lmin = min(lmin, lay%ladder_cols(r))
                  lmax = max(lmax, lay%ladder_cols(r))
                  pmin = min(pmin, lay%packed_len(r))
                  pmax = max(pmax, lay%packed_len(r))
                  lsum = lsum + lay%ladder_cols(r)
                  psum = psum + lay%packed_len(r)
               end do
               call check(error, lsum == int(v, int64)*(v + 1)/2, "the ladder columns of the ranks add up to v (v + 1)/2")
               if (allocated(error)) return
               call check(error, psum == lay%nhalf(), "the packed lengths add up to the whole vector")
               if (allocated(error)) return
               call check(error, lmax - lmin <= 2_int64*(v + 1), "ladder columns per rank within 2 (v + 1) of each other")
               if (allocated(error)) return
               call check(error, pmax - pmin <= 2_int64*o*o*v, "packed length per rank within 2 o^2 v of each other")
               if (allocated(error)) return
            end do
         end do
      end do
      ! at a production size the spread is a fraction of a percent
      call make(lay, 24, 1002, 4)
      lmax = maxval([(lay%ladder_cols(r), r=0, 3)])
      lmin = minval([(lay%ladder_cols(r), r=0, 3)])
      call check(error, real(lmax - lmin, dp) < 0.01_dp*real(lmax, dp), "ladder balance under 1% at (24, 1002), N = 4")
      if (allocated(error)) return
      pmax = maxval([(lay%packed_len(r), r=0, 3)])
      pmin = minval([(lay%packed_len(r), r=0, 3)])
      call check(error, real(pmax - pmin, dp) < 0.01_dp*real(pmax, dp), "packed balance under 1% at (24, 1002), N = 4")
   end subroutine test_balance

   subroutine test_segments_vs_pack(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer :: o, v, n, r, k, i, j, a, b, t, iv, in
      integer(int64) :: nhalf, kk, f, l
      real(dp), allocatable :: x(:), packed(:)
      integer, allocatable :: seen(:), who(:)
      integer, parameter :: VS(*) = [1, 2, 5, 7, 12]
      integer, parameter :: NS(*) = [1, 2, 3, 4, 7]

      o = 3
      do iv = 1, size(VS)
         do in = 1, size(NS)
            v = VS(iv)
            n = NS(in)
            call make(lay, o, v, n)
            nhalf = lay%nhalf()
            allocate (x(o*o*v*v), packed(nhalf), seen(nhalf), who(nhalf))
            ! element t holds its own flat index
            do t = 1, o*o*v*v
               x(t) = real(t, dp)
            end do
            packed = -1.0_dp
            !$acc enter data copyin(x, packed)
            call rccsd_xfer_pack(o, v, x, packed)
            !$acc update self(packed)
            !$acc exit data delete(x, packed)
            seen = 0
            who = -1
            do r = 0, n - 1
               do k = 1, 2
                  f = lay%packed_first(r, k)
                  l = lay%packed_last(r, k)
                  do kk = f, l
                     seen(kk) = seen(kk) + 1
                     who(kk) = r
                  end do
               end do
            end do
            call check(error, all(seen == 1), "every packed position is in exactly one segment")
            if (allocated(error)) return
            do kk = 1, nhalf
               t = nint(packed(kk))
               call check(error, t >= 1, "kernel_pack wrote every packed position")
               if (allocated(error)) return
               ! t = i + o (j - 1) + o^2 (a - 1) + o^2 v (b - 1)
               i = mod(t - 1, o) + 1
               j = mod((t - 1)/o, o) + 1
               a = mod((t - 1)/(o*o), v) + 1
               b = (t - 1)/(o*o*v) + 1
               call check(error, lay%owner(b) == who(kk), "the position holds an element of a column b of the segment's owner")
               if (allocated(error)) return
               ! and it is a p <= q element of column q = (j, b)
               call check(error, i + o*(a - 1) <= j + o*(b - 1), "the position is a p <= q element")
               if (allocated(error)) return
            end do
            deallocate (x, packed, seen, who)
         end do
      end do
   end subroutine test_segments_vs_pack

   subroutine test_diis_production(error)
      !! The 2N blocks in block order tile 1 .. total exactly; sizes beyond 32 bits are the point
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer, parameter :: OS(*) = [24, 24, 24], VS(*) = [1002, 2300, 2300], NS(*) = [4, 4, 8]
      integer :: ic, j, r, k
      integer(int64) :: next, total, f, l, longest

      do ic = 1, size(OS)
         call make(lay, OS(ic), VS(ic), NS(ic))
         total = rccsd_diis_packed_len(OS(ic), VS(ic))
         call check(error, lay%diis_total() == total, "diis_total equals the DIIS's packed length at (24, "// &
                    to_string(VS(ic))//")")
         if (allocated(error)) return
         next = 1
         longest = 0
         do j = 0, 2*NS(ic) - 1
            r = min(j, 2*NS(ic) - 1 - j)
            k = merge(1, 2, j == r)
            f = lay%diis_first(r, k)
            l = lay%diis_last(r, k)
            call check(error, f == next, "block "//to_string(j)//" starts where the one before ended (24, "// &
                       to_string(VS(ic))//", ranks "//to_string(NS(ic))//")")
            if (allocated(error)) return
            next = l + 1
         end do
         call check(error, next == total + 1, "the blocks end at the end of the vector")
         if (allocated(error)) return
         do r = 0, NS(ic) - 1
            longest = max(longest, lay%diis_len(r))
         end do
         call check(error, longest < int(huge(0_int32), int64), "a segment fits a 32-bit count")
         if (allocated(error)) return
      end do
   end subroutine test_diis_production

   subroutine test_index64_blocks(error)
      !! Every block of (o, v, N) = (42, 1590, 16) and (130, 858, 64) against the sum over columns, in 64 bits
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer, parameter :: OS(*) = [42, 130], VS(*) = [1590, 858], NS(*) = [16, 64]
      integer(int64), allocatable :: cumd(:), cump(:)
      integer(int64) :: nov, q, next_d, next_p, f, l, fp, lp, sum_len
      integer :: ic, j, r, k, b0, b1

      do ic = 1, size(OS)
         call make(lay, OS(ic), VS(ic), NS(ic))
         nov = int(OS(ic), int64)*VS(ic)
         allocate (cumd(0:nov), cump(0:nov))
         ! column q of the DIIS lower triangle has N - q + 1 elements, column q of the packed upper triangle q
         cumd(0) = 0
         cump(0) = 0
         do q = 1, nov
            cumd(q) = cumd(q - 1) + nov - q + 1
            cump(q) = cump(q - 1) + q
         end do
         call check(error, nov + cumd(nov) == lay%diis_total() .and. cump(nov) == lay%nhalf(), &
                    "the totals are the sums of all columns at (o "//to_string(OS(ic))//", v "//to_string(VS(ic))//")")
         if (allocated(error)) return
         call check(error, lay%diis_total() > int(huge(0_int32), int64), "the vector is past 2^31-1 elements")
         if (allocated(error)) return
         next_d = 1
         next_p = 1
         sum_len = 0
         do j = 0, 2*NS(ic) - 1
            r = min(j, 2*NS(ic) - 1 - j)
            k = merge(1, 2, j == r)
            call lay%range(r, k, b0, b1)
            f = nov + cumd(int(OS(ic), int64)*(b0 - 1)) + 1
            if (r == 0 .and. k == 1) f = 1
            l = nov + cumd(int(OS(ic), int64)*b1)
            fp = cump(int(OS(ic), int64)*(b0 - 1)) + 1
            lp = cump(int(OS(ic), int64)*b1)
            call check(error, lay%diis_first(r, k) == f .and. lay%diis_last(r, k) == l, &
                       "DIIS block "//to_string(j)//" first and last are the column sums")
            if (allocated(error)) return
            call check(error, lay%packed_first(r, k) == fp .and. lay%packed_last(r, k) == lp, &
                       "packed block "//to_string(j)//" first and last are the column sums")
            if (allocated(error)) return
            call check(error, f == next_d .and. fp == next_p, "block "//to_string(j)//" starts where the one before ended")
            if (allocated(error)) return
            next_d = l + 1
            next_p = lp + 1
            sum_len = sum_len + (l - f + 1)
         end do
         call check(error, next_d == lay%diis_total() + 1 .and. next_p == lay%nhalf() + 1 .and. sum_len == lay%diis_total(), &
                    "the blocks tile 1 .. total and their lengths add up")
         if (allocated(error)) return
         sum_len = 0
         do r = 0, NS(ic) - 1
            sum_len = sum_len + lay%diis_len(r)
         end do
         call check(error, sum_len == lay%diis_total(), "the segments of the ranks add up to the vector")
         if (allocated(error)) return
         call check(error, lay%diis_max_len() < int(huge(0_int32), int64), "the longest segment is a 32-bit extent")
         if (allocated(error)) return
         deallocate (cumd, cump)
      end do
   end subroutine test_index64_blocks

   subroutine test_index64_elements(error)
      !! The pack's and the DIIS pack's position of elements of t2 past 2^31-1 against a decoding by division
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: OS(*) = [42, 130], VS(*) = [1590, 858]
      integer(int64) :: n2, t, ts(8), nov, p, q, i, j, a, b, tt, kref, rref, k, r, kx
      integer :: ic, m

      do ic = 1, size(OS)
         nov = int(OS(ic), int64)*VS(ic)
         n2 = nov*nov
         call check(error, n2 > int(huge(0_int32), int64), "o^2 v^2 is past 2^31-1")
         if (allocated(error)) return
         ts = [1_int64, 2_int64, int(huge(0_int32), int64) - 1, int(huge(0_int32), int64), int(huge(0_int32), int64) + 1, &
               n2/3 + 7, n2 - 1, n2]
         do m = 1, size(ts)
            t = ts(m)
            ! (i,j,a,b) of position t by division, 0-based
            tt = t - 1
            i = mod(tt, int(OS(ic), int64))
            tt = tt/OS(ic)
            j = mod(tt, int(OS(ic), int64))
            tt = tt/OS(ic)
            a = mod(tt, int(VS(ic), int64))
            b = tt/VS(ic)
            p = i + 1 + OS(ic)*a
            q = j + 1 + OS(ic)*b
            kref = 0
            if (p <= q) kref = p + q*(q - 1)/2
            call check(error, rccsd_xfer_packed_position(t, OS(ic), VS(ic)) == kref, &
                       "the pack's position of element "//to_string(t)//" at (o "//to_string(OS(ic))//")")
            if (allocated(error)) return
            ! the DIIS pack: lower triangle, column q has N - q + 1 elements (p >= q)
            kx = 0
            if (p >= q) kx = (q - 1)*nov - (q - 1)*(q - 2)/2 + (p - q + 1)
            rref = 1 + j + OS(ic)*i + int(OS(ic), int64)*OS(ic)*(b + VS(ic)*a)
            call rccsd_diis_pair_position(t, OS(ic), VS(ic), k, r)
            call check(error, k == kx .and. r == rref, "the DIIS pack's position and partner of element "//to_string(t)// &
                       " at (o "//to_string(OS(ic))//")")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_index64_elements

   subroutine test_segment_limit(error)
      !! A rank's segment is a column of the history and one message: above 2^31-1 elements it cannot be represented, however
      !! the whole vector is indexed. The ranks must be more
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer(int64), parameter :: LIM = int(huge(0_int32), int64)

      call make(lay, 130, 858, 2)
      call check(error, lay%diis_max_len() > LIM, "heme on two ranks: a segment is above 2^31-1 elements")
      if (allocated(error)) return
      call make(lay, 130, 858, 64)
      call check(error, lay%diis_max_len() <= LIM, "heme on 64 ranks: every segment is a 32-bit extent")
      if (allocated(error)) return
      call make(lay, 42, 1590, 1)
      call check(error, lay%diis_max_len() > LIM, "the uracil dimer on one rank: the whole vector is the segment")
      if (allocated(error)) return
      call make(lay, 42, 1590, 16)
      call check(error, lay%diis_max_len() <= LIM, "the uracil dimer on 16 ranks: every segment is a 32-bit extent")
   end subroutine test_segment_limit

   subroutine test_ring_schedule(error)
      !! The visiting schedule of the ring pass is `rccsd_layout_ring_holder`: at step s rank r holds the slab of rank
      !! (r - s) mod N. Over the N steps every rank meets every slab exactly once (step 0 is its own), whatever the widths,
      !! including ranks without columns (v < N); and at each step the holders are a permutation of the ranks, so every
      !! slab is on exactly one rank and a shift moves each slab one rank on
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer :: n, v, r, s, h, seen(0:5, 0:5), cols
      integer :: at_step(0:5)

      do n = 1, 6
         do v = 1, 9, 4
            call make(lay, 2, v, n)
            seen = 0
            cols = 0
            do s = 0, n - 1
               at_step = -1
               do r = 0, n - 1
                  h = rccsd_layout_ring_holder(r, n, s)
                  seen(r, h) = seen(r, h) + 1
                  at_step(r) = h
                  if (s == 0) call check(error, h == r, "step 0 is the rank's own slab")
                  if (allocated(error)) return
               end do
               call check(error, all([(count(at_step(0:n - 1) == h) == 1, h=0, n - 1)]), "each slab is held once per step")
               if (allocated(error)) return
            end do
            call check(error, all(seen(0:n - 1, 0:n - 1) == 1), "every (rank, slab) pair meets exactly once, N = "// &
                       to_string(n)//", v = "//to_string(v))
            if (allocated(error)) return
            do r = 0, n - 1
               cols = cols + lay%nb(r)
            end do
            call check(error, cols == v, "the slabs hold every column once (some ranks hold none when v < N)")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_ring_schedule

   subroutine test_min_slab_ranks(error)
      !! `rccsd_layout_min_slab_ranks` (the "use at least R ranks" of the slab route's refusal): at R the widest rank's two slabs
      !! 2 o^2 v nb are below 2^31-1, and one rank fewer than the plain quotient is not enough
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer, parameter :: OS(*) = [42, 130, 24], VS(*) = [1590, 858, 1002]
      integer(int64), parameter :: LIM = int(huge(0_int32), int64)
      integer :: ic, r, nr
      integer(int64) :: widest

      do ic = 1, size(OS)
         nr = rccsd_layout_min_slab_ranks(OS(ic), VS(ic))
         call make(lay, OS(ic), VS(ic), nr)
         widest = 0
         do r = 0, nr - 1
            widest = max(widest, 2_int64*lay%slab_elems(r))
         end do
         call check(error, widest <= LIM, "two slabs at the named rank count are a 32-bit extent (o "//to_string(OS(ic))//")")
         if (allocated(error)) return
         call check(error, 2_int64*OS(ic)**2*VS(ic)**2 > LIM*(nr - 2) .or. nr == 2, "the named count is not far above the need")
         if (allocated(error)) return
         ! the refusal's other side: at the evenly divided count minus the uneven-split slack the widest rank's slabs pass the
         ! limit, so `update_init` must refuse there (the count it names is then the first that fits)
         if (nr > 2) then
            call make(lay, OS(ic), VS(ic), nr - 2)
            widest = 0
            do r = 0, nr - 3
               widest = max(widest, 2_int64*lay%slab_elems(r))
            end do
            call check(error, widest > LIM, "two slabs two ranks below the named count pass a 32-bit extent (o "// &
                       to_string(OS(ic))//")")
            if (allocated(error)) return
         end if
      end do
   end subroutine test_min_slab_ranks

   subroutine test_slab_extents(error)
      !! o^2 v ncol (a slab, a visiting buffer) is a 32-bit extent at the production sizes where o^2 v^2 is not; the buffers of
      !! the ring pass are sized for the widest slab
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer, parameter :: OS(*) = [42, 130], VS(*) = [1590, 858], NS(*) = [16, 64]
      integer(int64), parameter :: LIM = int(huge(0_int32), int64)
      integer(int64) :: widest, whole
      integer :: ic, r

      do ic = 1, 2
         call make(lay, OS(ic), VS(ic), NS(ic))
         whole = int(OS(ic), int64)**2*VS(ic)**2
         widest = 0
         do r = 0, NS(ic) - 1
            widest = max(widest, lay%slab_elems(r))
         end do
         call check(error, whole > LIM, "o^2 v^2 is past 2^31-1")
         if (allocated(error)) return
         call check(error, widest > 0 .and. widest <= LIM .and. widest == int(OS(ic), int64)**2*VS(ic)*maxval([(lay%nb(r), r=0, NS(ic) - 1)]), &
                    "the widest slab o^2 v nb is a 32-bit extent")
         if (allocated(error)) return
      end do
   end subroutine test_slab_extents

   subroutine test_diis_segments(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer :: o, v, n, r, k, i, j, a, b, t, iv, in, nov, pass, ntot
      integer(int64) :: kk, f, l
      real(dp), allocatable :: a1(:), a2(:), vv(:)
      integer, allocatable :: seen(:), who(:), hit(:)
      integer, parameter :: VS(*) = [1, 2, 5, 7, 12]
      integer, parameter :: NS(*) = [1, 2, 3, 4, 7]

      o = 3
      do iv = 1, size(VS)
         do in = 1, size(NS)
            v = VS(iv)
            n = NS(in)
            nov = o*v
            call make(lay, o, v, n)
            ntot = nov + nov*(nov + 1)/2
            call check(error, lay%diis_total() == ntot, "diis_total is o v + N (N + 1)/2")
            if (allocated(error)) return
            allocate (a1(nov), a2(o*o*v*v), vv(ntot), seen(ntot), who(ntot), hit(ntot))
            seen = 0
            who = -1
            do r = 0, n - 1
               do k = 1, 2
                  f = lay%diis_first(r, k)
                  l = lay%diis_last(r, k)
                  do kk = f, l
                     seen(kk) = seen(kk) + 1
                     who(kk) = r
                  end do
               end do
            end do
            call check(error, all(seen == 1), "every DIIS position is in exactly one segment")
            if (allocated(error)) return
            call check(error, lay%diis_first(0, 1) == 1 .and. lay%diis_last(0, 1) >= nov, "rank 0's first segment holds t1")
            if (allocated(error)) return
            call check(error, sum([(lay%diis_len(r), r=0, n - 1)]) == ntot, "the DIIS lengths add up to the whole vector")
            if (allocated(error)) return
            ! t1 prefix: a1(t) = t, a2 = 0: positions 1 .. o v are rank 0's
            hit = 0
            do t = 1, nov
               a1(t) = real(t, dp)
            end do
            ! pass 1: a2(s) = flat index on the strictly lower (p > q) elements only, 0 elsewhere: the packed value is
            ! half of it. pass 2: on the diagonal only: the packed value is the index itself.
            do pass = 1, 2
               a2 = 0.0_dp
               do b = 1, v
                  do a = 1, v
                     do j = 1, o
                        do i = 1, o
                           t = i + o*(j - 1) + o*o*(a - 1) + o*o*v*(b - 1)
                           if (pass == 1 .and. i + o*(a - 1) > j + o*(b - 1)) a2(t) = real(t, dp)
                           if (pass == 2 .and. i + o*(a - 1) == j + o*(b - 1)) a2(t) = real(t, dp)
                        end do
                     end do
                  end do
               end do
               vv = -1.0_dp
               !$acc enter data copyin(a1, a2) create(vv)
               call rccsd_diis_pack(o, v, a1, a2, vv)
               !$acc update self(vv)
               !$acc exit data delete(a1, a2, vv)
               do kk = nov + 1, ntot
                  if (vv(kk) == 0.0_dp) cycle
                  t = nint(vv(kk)*merge(2.0_dp, 1.0_dp, pass == 1))
                  b = (t - 1)/(o*o*v) + 1
                  call check(error, lay%owner(b) == who(kk), "a DIIS t2 position lies in the segment of the owner of its b")
                  if (allocated(error)) return
                  hit(kk) = hit(kk) + 1
               end do
               if (pass == 1) then
                  do kk = 1, nov
                     call check(error, nint(vv(kk)) == int(kk) .and. who(kk) == 0, "the t1 prefix is rank 0's")
                     if (allocated(error)) return
                  end do
               end if
            end do
            call check(error, all(hit(nov + 1:ntot) == 1), "every DIIS t2 position was written by the real pack")
            if (allocated(error)) return
            deallocate (a1, a2, vv, seen, who, hit)
         end do
      end do
   end subroutine test_diis_segments

   subroutine test_worked_example(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      integer :: b0, b1, r

      call make(lay, 2, 20, 3)
      call check(error, all([(lay%edge(r), r=0, 6)] == [0, 3, 6, 10, 13, 16, 20]), "edges 0 3 6 10 13 16 20")
      if (allocated(error)) return
      call lay%range(0, 2, b0, b1)
      call check(error, b0 == 17 .and. b1 == 20, "rank 0's second block is 17..20")
      if (allocated(error)) return
      call check(error, lay%nb(0) == 7 .and. lay%nb(1) == 6 .and. lay%nb(2) == 7, "slab widths 7 6 7")
      if (allocated(error)) return
      call check(error, lay%owner(15) == 1 .and. lay%local_col(15) == 5, "b = 15: rank 1, column 5")
      if (allocated(error)) return
      call check(error, lay%owner(19) == 0 .and. lay%local_col(19) == 6, "b = 19: rank 0, column 6")
      if (allocated(error)) return
      call check(error, lay%packed_first(0, 2) == 529 .and. lay%packed_last(0, 2) == 820, "rank 0's second segment 529..820")
      if (allocated(error)) return
      call check(error, lay%packed_first(1, 1) == 22 .and. lay%packed_last(1, 1) == 78, "rank 1's first segment 22..78")
      if (allocated(error)) return
      call check(error, lay%packed_len(0) == 313 .and. lay%packed_len(1) == 234 .and. lay%packed_len(2) == 273, &
                 "packed lengths 313 234 273")
      if (allocated(error)) return
      call check(error, lay%ladder_cols(0) == 67 .and. lay%ladder_cols(1) == 66 .and. lay%ladder_cols(2) == 77, &
                 "ladder columns 67 66 77")
   end subroutine test_worked_example

   subroutine test_misc(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      logical :: ok

      call check(error, rccsd_layout_ring_holder(0, 4, 1) == 3 .and. rccsd_layout_ring_holder(2, 4, 0) == 2 .and. &
                 rccsd_layout_ring_holder(1, 4, 3) == 2, "ring holder is rank - step modulo N")
      if (allocated(error)) return
      call lay%init(0, 5, 2, ok)
      call check(error, .not. ok, "no < 1 refused")
      if (allocated(error)) return
      call lay%init(2, 5, 0, ok)
      call check(error, .not. ok, "nranks < 1 refused")
      if (allocated(error)) return
      call lay%init(2, -1, 2, ok)
      call check(error, .not. ok, "nv < 0 refused")
      if (allocated(error)) return
      call make(lay, 2, 5, 2)
      call check(error, lay%owner(0) == -1 .and. lay%owner(6) == -1 .and. lay%local_col(6) == 0 .and. lay%global_col(0, 99) == 0, &
                 "queries outside the range answer -1 / 0")
   end subroutine test_misc

end module check_rccsd_layout_suite

program check_rccsd_layout
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_layout_suite, only: collect_rccsd_layout
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_rccsd_layout, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_layout
