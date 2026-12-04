module trc_rccsd_layout
   !!
   !! How the amplitudes of RI-CCSD are split over the ranks of a run by their last virtual index b (design:
   !! .claude/notes/RCCSD_DIST_AMPS_DESIGN.md, section 2). Pure: no MPI, no device, no state beyond three integers, so
   !! every rank computes the same answer and the tests can check it in one process.
   !!
   !! THE BLOCKS. With N ranks the virtuals 1..v are cut into 2N contiguous blocks. Block j (j = 0 .. 2N-1) holds
   !! b = edge(j) + 1 .. edge(j+1), where edge(j) = floor(j v / (2N)) (the products are 64-bit). The blocks cover 1..v exactly
   !! once, in order; their widths are floor(v / 2N) or ceil(v / 2N); with v < 2N some are empty (width 0, edge(j) =
   !! edge(j+1)). Rank r (0-based) owns blocks r and 2N - 1 - r ("first" and "second", k = 1 and 2): the zig-zag, so a
   !! cost that grows with b (the ladder's columns c >= d, the packed DIIS columns) is the same on every rank to within
   !! the rounding of the block edges.
   !!
   !! THE SLAB of rank r is x(o, o, v, nb_r), nb_r the width of its two blocks, the columns in LOCAL order: the first
   !! block's, then the second's. At N = 1 the blocks are 0 and 1, which together are 1..v in order, so the slab is the
   !! whole array.
   !!
   !! THE PACKED SEGMENTS. The packed (upper triangle) vector of trc_rccsd_xfer and trc_rccsd_diis puts the pair
   !! p = (i,a), q = (j,b) (each as i + o (a - 1), N = o v of them) with p <= q at position p + q (q - 1) / 2: column q
   !! holds q elements, starting after the q (q - 1) / 2 of the columns before it. The columns of one b are the o
   !! consecutive q = o (b - 1) + 1 .. o b, so a block of b = b0 .. b1 is the CONTIGUOUS range of packed positions
   !! Q0 (Q0 + 1) / 2 + 1 .. Q1 (Q1 + 1) / 2, with Q0 = o (b0 - 1) and Q1 = o b1. Rank r's segment is its two ranges.
   !!
   !! THE DIIS SEGMENTS. trc_rccsd_diis packs another way (its `pair_indices`): the vector is the t1 block (o v values),
   !! then the LOWER triangle p >= q of t2 column by column, k = o v + p + (q - 1) (2 N - q)/2, N = o v, and an
   !! element is the average (T(p,q) + T(q,p))/2. Column q holds N - q + 1 elements, so the columns of one b (q = o (b-1)
   !! + 1 .. o b) are again one contiguous run: with cum(Q) = Q N - Q (Q - 1)/2 the t2 elements of columns 1 .. Q, a block
   !! b0 .. b1 is o v + cum(Q0) + 1 .. o v + cum(Q1). The t1 block precedes column 1, so it is joined to rank 0's FIRST
   !! block (block 0, which holds b = 1 even when empty): rank 0's first DIIS segment starts at position 1.
   !! `diis_first/last/len/total` give the ranges, lengths and the whole length o v + N (N + 1)/2.
   !!
   !! WORKED EXAMPLE, v = 20, N = 3 (2N = 6 blocks, edge(j) = floor(20 j / 6) = 0 3 6 10 13 16 20):
   !!   block 0 = 1..3   block 1 = 4..6   block 2 = 7..10   block 3 = 11..13   block 4 = 14..16   block 5 = 17..20
   !!   rank 0: blocks 0 and 5 = 1..3 and 17..20 (nb 7)   rank 1: 4..6 and 14..16 (nb 6)   rank 2: 7..10 and 11..13 (nb 7)
   !!   owner(15) = 1, local_col(15) = 3 + 2 = 5; owner(19) = 0, local_col(19) = 3 + 3 = 6.
   !!   With o = 2 (columns q = 2 (b - 1) + 1 .. 2 b, N = o v = 40, 820 packed positions in all):
   !!     rank 0: 1..21 and 529..820 (313 positions)   rank 1: 22..78 and 352..528 (234)   rank 2: 79..210 and 211..351 (273)
   !!   (rank 2's two ranges happen to be adjacent: blocks 2 and 3 are neighbours). The ladder columns (c >= d, d owned) are
   !!   67, 66 and 77 on the three ranks. v = 20 is far too small for the zig-zag to balance; the test pins the bound
   !!   (about v + 1 columns, o v positions per block edge) and shows it holds, and shrinks in relative terms, at large v.
   !!
   use pic_types, only: int32, int64
   implicit none
   private

   public :: trc_rccsd_layout_t, rccsd_layout_ring_holder, rccsd_layout_min_slab_ranks, &
             trc_rccsd_dslab_t, rccsd_layout_dslab_full, &
             trc_rccsd_dims_t, trc_rccsd_split_t

   type :: trc_rccsd_dims_t
      !! The orbital counts a routine's arrays are sized by, plain integers so a caller bundles them in one argument
      integer :: no = 0  !! active occupied orbitals
      integer :: nv = 0  !! virtual orbitals
   end type trc_rccsd_dims_t

   type :: trc_rccsd_split_t
      !! A split of the virtuals over `nranks` ranks as rank `rank` (0-based), plain integers
      integer :: nranks = 1  !! ranks
      integer :: rank = 0    !! this rank
   end type trc_rccsd_split_t

   type :: trc_rccsd_dslab_t
      !! The virtuals a rank owns as the columns of its slab, in LOCAL order: the first block's, then the second's. The
      !! partial sums of the intermediates (trc_rccsd_inter, `slab`) run over exactly these. Plain integers, so a
      !! kernel takes them as scalars. The default is every virtual (a one-rank run); `rccsd_layout_dslab_full`.
      integer :: first1 = 1   !! the first virtual of the first block
      integer :: count1 = 0   !! its width
      integer :: first2 = 1   !! the first virtual of the second block
      integer :: count2 = 0   !! its width
      integer :: ncol = 0     !! count1 + count2, the columns of the slab
   contains
      procedure :: global => dslab_global
      procedure :: local => dslab_local
      procedure :: merged => dslab_merged
   end type trc_rccsd_dslab_t

   type :: trc_rccsd_layout_t
      !! The three numbers every query is a function of
      integer :: no = 0      !! occupied orbitals o (the packed columns come o per virtual)
      integer :: nv = 0      !! virtual orbitals v
      integer :: nranks = 1  !! ranks N, one slab each
   contains
      procedure :: init => layout_init
      procedure :: edge => layout_edge
      procedure :: block_of => layout_block_of
      procedure :: block_index => layout_block_index
      procedure :: range => layout_range
      procedure :: width => layout_width
      procedure :: nb => layout_nb
      procedure :: owner => layout_owner
      procedure :: local_col => layout_local_col
      procedure :: global_col => layout_global_col
      procedure :: slab_elems => layout_slab_elems
      procedure :: block_slab_offset => layout_block_slab_offset
      procedure :: dslab => layout_dslab
      procedure :: nhalf => layout_nhalf
      procedure :: packed_first => layout_packed_first
      procedure :: packed_last => layout_packed_last
      procedure :: packed_len => layout_packed_len
      procedure :: ladder_cols => layout_ladder_cols
      procedure :: diis_total => layout_diis_total
      procedure :: diis_first => layout_diis_first
      procedure :: diis_last => layout_diis_last
      procedure :: diis_len => layout_diis_len
      procedure :: diis_max_len => layout_diis_max_len
   end type trc_rccsd_layout_t

contains

   pure subroutine layout_init(this, no, nv, nranks, ok)
      !! Sets the layout; `ok` false (and the layout empty) for no < 1, nv < 0, nranks < 1, or an o v whose packed
      !! triangle o v (o v + 1) / 2 would not fit 64 bits' index arithmetic with 32-bit o v
      class(trc_rccsd_layout_t), intent(inout) :: this
      integer, intent(in) :: no, nv, nranks
      logical, intent(out) :: ok

      this%no = 0
      this%nv = 0
      this%nranks = 1
      ok = no >= 1 .and. nv >= 0 .and. nranks >= 1
      if (ok) ok = int(no, int64)*nv <= int(huge(0_int32), int64)
      if (.not. ok) return
      this%no = no
      this%nv = nv
      this%nranks = nranks
   end subroutine layout_init

   pure function layout_edge(this, j) result(e)
      !! floor(j v / 2N): the last virtual of blocks before j (j = 0 .. 2N)
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: j
      integer :: e

      e = int((int(j, int64)*this%nv)/(2_int64*this%nranks))
   end function layout_edge

   pure function layout_block_of(this, b) result(j)
      !! The block holding virtual b (1 .. v), 0-based; -1 outside 1 .. v
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: b
      integer :: j

      j = -1
      if (b < 1 .or. b > this%nv) return
      ! edge(j) < b <= edge(j + 1)  <=>  j + 1 >= ceil(b 2N / v), the smallest such j
      j = int((int(b, int64)*2_int64*this%nranks + this%nv - 1)/this%nv) - 1
   end function layout_block_of

   pure function layout_block_index(this, r, k) result(j)
      !! The block rank r owns as its k-th (k = 1: block r, k = 2: block 2N - 1 - r)
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r, k
      integer :: j

      j = merge(r, 2*this%nranks - 1 - r, k == 1)
   end function layout_block_index

   pure subroutine layout_range(this, r, k, b0, b1)
      !! b0 .. b1, the virtuals of rank r's k-th block; b1 = b0 - 1 when it is empty
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r, k
      integer, intent(out) :: b0, b1
      integer :: j

      j = this%block_index(r, k)
      b0 = this%edge(j) + 1
      b1 = this%edge(j + 1)
   end subroutine layout_range

   pure function layout_width(this, r, k) result(w)
      !! The number of virtuals in rank r's k-th block
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r, k
      integer :: w
      integer :: j

      j = this%block_index(r, k)
      w = this%edge(j + 1) - this%edge(j)
   end function layout_width

   pure function layout_nb(this, r) result(n)
      !! The columns of rank r's slab
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r
      integer :: n

      n = this%width(r, 1) + this%width(r, 2)
   end function layout_nb

   pure function layout_owner(this, b) result(r)
      !! The rank that owns virtual b; -1 outside 1 .. v
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: b
      integer :: r
      integer :: j

      j = this%block_of(b)
      r = -1
      if (j >= 0) r = min(j, 2*this%nranks - 1 - j)
   end function layout_owner

   pure function layout_local_col(this, b) result(c)
      !! The column of virtual b in its owner's slab (1 .. nb); 0 outside 1 .. v
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: b
      integer :: c
      integer :: j, r

      c = 0
      j = this%block_of(b)
      if (j < 0) return
      r = min(j, 2*this%nranks - 1 - j)
      c = b - this%edge(j)
      if (j /= r) c = c + this%width(r, 1)
   end function layout_local_col

   pure function layout_global_col(this, r, c) result(b)
      !! The virtual in column c of rank r's slab; 0 outside 1 .. nb_r
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r, c
      integer :: b
      integer :: w1

      b = 0
      if (c < 1 .or. c > this%nb(r)) return
      w1 = this%width(r, 1)
      if (c <= w1) then
         b = this%edge(r) + c
      else
         b = this%edge(this%block_index(r, 2)) + (c - w1)
      end if
   end function layout_global_col

   pure function layout_slab_elems(this, r) result(n)
      !! o o v nb_r doubles in rank r's slab
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r
      integer(int64) :: n

      n = int(this%no, int64)*this%no*this%nv*this%nb(r)
   end function layout_slab_elems

   pure function layout_block_slab_offset(this, r, k) result(off)
      !! The number of elements before the k-th block's first column in rank r's slab
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r, k
      integer(int64) :: off

      off = 0
      if (k == 2) off = int(this%no, int64)*this%no*this%nv*this%width(r, 1)
   end function layout_block_slab_offset

   pure function layout_dslab(this, r) result(s)
      !! The virtuals of rank r's two blocks as one `trc_rccsd_dslab_t`
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r
      type(trc_rccsd_dslab_t) :: s
      integer :: b0, b1

      call this%range(r, 1, b0, b1)
      s%first1 = b0
      s%count1 = b1 - b0 + 1
      call this%range(r, 2, b0, b1)
      s%first2 = b0
      s%count2 = b1 - b0 + 1
      s%ncol = s%count1 + s%count2
   end function layout_dslab

   pure function rccsd_layout_dslab_full(nv) result(s)
      !! Every virtual 1 .. nv as the first block (what the layout of one rank gives, up to where the two blocks split)
      integer, intent(in) :: nv
      type(trc_rccsd_dslab_t) :: s

      s%first1 = 1
      s%count1 = nv
      s%first2 = nv + 1
      s%count2 = 0
      s%ncol = nv
   end function rccsd_layout_dslab_full

   pure function dslab_global(this, c) result(d)
      !! The virtual in column c (1 .. ncol) of the slab; 0 outside
      class(trc_rccsd_dslab_t), intent(in) :: this
      integer, intent(in) :: c
      integer :: d

      d = 0
      if (c < 1 .or. c > this%ncol) return
      d = merge(this%first1 + c - 1, this%first2 + (c - this%count1) - 1, c <= this%count1)
   end function dslab_global

   pure function dslab_local(this, d) result(c)
      !! The column of virtual d in the slab; 0 when the slab does not own it
      class(trc_rccsd_dslab_t), intent(in) :: this
      integer, intent(in) :: d
      integer :: c

      c = 0
      if (d >= this%first1 .and. d < this%first1 + this%count1) then
         c = d - this%first1 + 1
      else if (d >= this%first2 .and. d < this%first2 + this%count2) then
         c = this%count1 + d - this%first2 + 1
      end if
   end function dslab_local

   pure subroutine dslab_merged(this, n, first, count, col0)
      !! The runs of consecutive virtuals the slab holds, as GEMM ranges: n = 0, 1 or 2 runs, run k being the virtuals
      !! first(k) .. first(k) + count(k) - 1 at the slab columns col0(k) + 1 .. col0(k) + count(k). The two blocks are
      !! ONE run when the second starts where the first ends (a one-rank layout, or the last rank's), so a one-rank
      !! GEMM over the slab is the same single call as over everything. Empty blocks give no run.
      class(trc_rccsd_dslab_t), intent(in) :: this
      integer, intent(out) :: n
      integer, intent(out) :: first(2), count(2), col0(2)

      n = 0
      first = 1
      count = 0
      col0 = 0
      if (this%count1 > 0) then
         n = 1
         first(1) = this%first1
         count(1) = this%count1
      end if
      if (this%count2 > 0) then
         if (n == 1 .and. this%first1 + this%count1 == this%first2) then
            count(1) = count(1) + this%count2
         else
            n = n + 1
            first(n) = this%first2
            count(n) = this%count2
            col0(n) = this%count1
         end if
      end if
   end subroutine dslab_merged

   pure function layout_nhalf(this) result(n)
      !! The length of the whole packed vector, N (N + 1) / 2 with N = o v
      class(trc_rccsd_layout_t), intent(in) :: this
      integer(int64) :: n
      integer(int64) :: m

      m = int(this%no, int64)*this%nv
      n = m*(m + 1)/2
   end function layout_nhalf

   pure function layout_packed_first(this, r, k) result(p)
      !! The first packed position of rank r's k-th block (the one after the last when the block is empty)
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r, k
      integer(int64) :: p
      integer :: b0, b1
      integer(int64) :: q0

      call this%range(r, k, b0, b1)
      q0 = int(this%no, int64)*(b0 - 1)
      p = q0*(q0 + 1)/2 + 1
   end function layout_packed_first

   pure function layout_packed_last(this, r, k) result(p)
      !! The last packed position of rank r's k-th block (first - 1 when the block is empty)
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r, k
      integer(int64) :: p
      integer :: b0, b1
      integer(int64) :: q1

      call this%range(r, k, b0, b1)
      q1 = int(this%no, int64)*b1
      p = q1*(q1 + 1)/2
   end function layout_packed_last

   pure function layout_packed_len(this, r) result(n)
      !! The packed positions of both of rank r's blocks
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r
      integer(int64) :: n
      integer :: k

      n = 0
      do k = 1, 2
         n = n + this%packed_last(r, k) - this%packed_first(r, k) + 1
      end do
   end function layout_packed_len

   pure function layout_ladder_cols(this, r) result(n)
      !! The columns (c, d) with c >= d and d in rank r's blocks, the count the half-form ladder's cost grows with:
      !! sum over d of v - d + 1
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r
      integer(int64) :: n
      integer :: k, b0, b1
      integer(int64) :: w

      n = 0
      do k = 1, 2
         call this%range(r, k, b0, b1)
         w = b1 - b0 + 1
         if (w > 0) n = n + w*(this%nv + 1) - w*(int(b0, int64) + b1)/2
      end do
   end function layout_ladder_cols

   pure function layout_diis_total(this) result(n)
      !! The whole DIIS vector: o v + N (N + 1)/2, N = o v
      class(trc_rccsd_layout_t), intent(in) :: this
      integer(int64) :: n

      n = int(this%no, int64)*this%nv + this%nhalf()
   end function layout_diis_total

   pure function diis_cum(this, q) result(c)
      !! The t2 elements of the DIIS (lower triangle, column-major) columns 1 .. q: q N - q (q - 1)/2
      class(trc_rccsd_layout_t), intent(in) :: this
      integer(int64), intent(in) :: q
      integer(int64) :: c
      integer(int64) :: nov

      nov = int(this%no, int64)*this%nv
      c = q*nov - q*(q - 1)/2
   end function diis_cum

   pure function layout_diis_first(this, r, k) result(p)
      !! The first position of rank r's k-th block in the DIIS vector; 1 for rank 0's first block (it carries t1)
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r, k
      integer(int64) :: p
      integer :: b0, b1

      call this%range(r, k, b0, b1)
      p = int(this%no, int64)*this%nv + diis_cum(this, int(this%no, int64)*(b0 - 1)) + 1
      if (r == 0 .and. k == 1) p = 1
   end function layout_diis_first

   pure function layout_diis_last(this, r, k) result(p)
      !! The last position of rank r's k-th block in the DIIS vector (first - 1 when it is empty)
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r, k
      integer(int64) :: p
      integer :: b0, b1

      call this%range(r, k, b0, b1)
      p = int(this%no, int64)*this%nv + diis_cum(this, int(this%no, int64)*b1)
   end function layout_diis_last

   pure function layout_diis_len(this, r) result(n)
      !! The DIIS positions of both of rank r's blocks (t1 included on rank 0)
      class(trc_rccsd_layout_t), intent(in) :: this
      integer, intent(in) :: r
      integer(int64) :: n
      integer :: k

      n = 0
      do k = 1, 2
         n = n + this%diis_last(r, k) - this%diis_first(r, k) + 1
      end do
   end function layout_diis_len

   pure function layout_diis_max_len(this) result(n)
      !! The longest DIIS segment of any rank: the one extent of the packed vector that a default integer must hold (a
      !! segment is a column of the history, its staging and its messages), the whole vector being 64-bit throughout
      class(trc_rccsd_layout_t), intent(in) :: this
      integer(int64) :: n
      integer :: r

      n = 0
      do r = 0, this%nranks - 1
         n = max(n, this%diis_len(r))
      end do
   end function layout_diis_max_len

   pure function rccsd_layout_min_slab_ranks(no, nv) result(n)
      !! The fewest ranks for which the two slabs of the slab route (2 o^2 v ncol, the widest rank's) stay below 2^31-1 elements,
      !! the default-integer kernel index: 2 o^2 v^2/(2^31-1) rounded up, plus one for the uneven split of the columns
      integer, intent(in) :: no, nv
      integer :: n

      n = int((2_int64*no*no*nv*nv)/int(huge(0_int32), int64)) + 2
   end function rccsd_layout_min_slab_ranks

   pure function rccsd_layout_ring_holder(rank, nranks, step) result(r)
      !! The rank whose slab a rank holds after `step` shifts of the ring (a shift passes the held slab to rank + 1 and
      !! takes one from rank - 1): rank - step, modulo N. Step 0 is its own.
      integer, intent(in) :: rank, nranks, step
      integer :: r

      r = modulo(rank - step, nranks)
   end function rccsd_layout_ring_holder

end module trc_rccsd_layout
