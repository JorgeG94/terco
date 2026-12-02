!
! The particle-particle ladders of an open-shell (UHF reference) RI-CCSD amplitude update, on the T1-dressed
! factors. Three of them, none of which ever holds (ab|cd), the dressed b_vv or anything else with three or
! four virtual indices whole:
!
!     same spin (alpha, and beta by the same code)   L(i,j,a,b) = 1/2 sum_cd <ab||cd>~ t2(i,j,c,d)
!                                                               = sum_{c<d} [(ac|bd)~ - (ad|bc)~] t2(i,j,c,d)
!     mixed                                          L(i,J,a,B) = sum_cD (ac|BD)~ t2ab(i,J,c,D)
!
! with (ac|bd)~ = sum_P B~(a,c,P) B~(b,d,P) and B~(a,c,P) = b_vv(a,c,P) - sum_k t(k,a) b_ov(k,c,P) (each spin
! its own; trc_uccsd_dress). The dressed integrals have no (ac) <-> (ca) symmetry, but the pair symmetry
! (ac|bd)~ = (bd|ac)~ holds, which is all the same-spin form uses.
!
! BLOCKS. The virtual range of the contracted index is cut into chunks of `nch` (the last may be shorter). For a
! block of a row chunk c0..c0+nc-1 and a column chunk d0..d0+nd-1:
!   1. each chunk's dressed factor, store(a,c',P) = B~(a,c0+c'-1,P), is a copy of its b_vv columns and ONE strided
!      batched GEMM over P (m = v, n = nc, k = o): never more than a chunk of B~ exists;
!   2. C((a,c'),(b,d')) = sum_P B~(a,c,P) B~(b,d,P): ONE GEMM (m = v nc, n = v' nd, k = naux);
!   3. one kernel re-sorts C into W, one gathers the amplitudes of the block's (c,d) columns into taus;
!   4. ONE GEMM accumulates taus W^T into the result.
! SAME SPIN: only the blocks with the row chunk at or before the column chunk are visited (c < d), and inside the
! diagonal block only c' < d'; W holds only a < b rows, W(ab,cd) = C(a,c,b,d) - C(b,c,a,d) (both elements of one
! block, since (ad|bc)~ = C((b,c),(a,d))), and taus only i < j rows. The result is accumulated PACKED, in a buffer
! of npo npv doubles (npo = o(o-1)/2, npv = v(v-1)/2) the caller lends, and added at the end to z(i,j,a,b) at
! i < j, a < b only: the update antisymmetrises z once for all its terms (trc_uccsd_update), which turns that one
! element into the four of the orbit. The contraction is m = npo, n = npv, k = the block's (c < d) columns: a
! quarter of the full one, and the build is v^4 naux / 2 over all blocks.
! MIXED: every block (row chunks of alpha c, column chunks of beta D), W((a,B),(c',D')) = C(a,c',B,D') and the
! contraction accumulates straight into z_ab(iJ; aB) (m = oa ob, n = va vb, k = nc nd).
! A row chunk is dressed again for every column chunk it meets: v nc o naux MACs against the v nc v nd naux of the
! block's C, a fraction o / (v nd) of it.
!
! MEMORY (vmax = max(va, vb), omax = max(oa, ob), P the auxiliary functions; 8 bytes a double, host and device):
! the two dressed chunks 2 vmax nch P, C and W 2 vmax^2 nch^2, taus omax^2 nch^2. `nch` is the largest that fits
! `budget` unless `chunk` asks for one. With no budget given it is DEFAULT_BUDGET, capped at FREE_FRACTION of the
! free device memory at `init`: near the memory limit a smaller chunk runs (the same energy to round-off) where the
! full default would be refused. The same-spin result is the caller's buffer.
!
! DETERMINISM. Blocks are visited in a fixed order and every GEMM accumulates with beta = 1; a chunk size regroups
! the sums inside the GEMMs (round-off only), checked by check_uccsd_run.
!
! RESIDENCY. The scratch exists on the host AND on the device (`enter data` in `init`, `exit data` in `release`); the
! device copy is the one used. A kernel gets an array only as an explicit-shape dummy of a `kernel_*` routine.
#include "inc/trc_dc_index.inc"

module trc_uccsd_ladder
   use pic_types, only: dp, int64
   use trc_uccsd_ints, only: trc_uccsd_ints_t, trc_uccsd_spin_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_rccsd_steps, only: rccsd_steps_gemm_flops
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits, device_memory_free_bytes
   use pic_strings, only: to_string
   implicit none
   private

   integer(int64), parameter :: DEFAULT_BUDGET = 2684354560_int64
   !! bytes of the ladder's scratch when the caller gives no budget: the restricted half form's default, whose GEMMs
   !! have the same shapes (v^2 x v nch x naux and o^2 x v^2 x nch^2)
   real(dp), parameter :: FREE_FRACTION = 0.5_dp
   !! the automatic budget is at most this share of the free device memory: trc_rccsd_ladder's DIRECT_FREE_FRACTION,
   !! leaving room for what is mapped after the ladder (the DIIS history's device slots)

   public :: trc_uccsd_ladder_t, uccsd_ladder_bytes, uccsd_ladder_same, uccsd_ladder_mixed

   type :: trc_uccsd_ladder_t
      !! The block scratch of the three ladders (module header)
      type(error_t) :: status  !! set by `init`
      integer :: nch = 0       !! virtuals per chunk
      integer :: stamp = 0     !! `ints%stamp` at `init`
      integer(int64) :: flops = 0_int64  !! 2 m n k of the GEMMs since the last reset (the caller resets it)
      real(dp), allocatable :: rowf(:)   !! (vmax nch P) the row chunk's dressed factor
      real(dp), allocatable :: colf(:)   !! (vmax nch P) the column chunk's dressed factor
      real(dp), allocatable :: cbuf(:)   !! (vmax^2 nch^2) C of a block
      real(dp), allocatable :: w2(:)     !! (vmax^2 nch^2) W of a block
      real(dp), allocatable :: taus(:)   !! (omax^2 nch^2) the amplitudes of a block's columns
   contains
      procedure :: init => ladder_init
      procedure :: release => ladder_release
   end type trc_uccsd_ladder_t

contains

   pure function uccsd_ladder_bytes(noa, nva, nob, nvb, naux, nch) result(n)
      !! Device bytes of the scratch at chunk size nch (module header, MEMORY)
      integer, intent(in) :: noa, nva, nob, nvb, naux, nch
      integer(int64) :: n
      integer(int64) :: v, o, c

      v = max(nva, nvb)
      o = max(noa, nob)
      c = nch
      n = 8_int64*(2*v*c*naux + 2*v*v*c*c + o*o*c*c)
   end function uccsd_ladder_bytes

   subroutine ladder_init(this, ints, chunk, budget)
      !! The scratch for these integrals: `chunk` virtuals per chunk when above 0, else the largest that fits
      !! `budget` bytes (when 0: DEFAULT_BUDGET, at most FREE_FRACTION of the free device memory). `status` says why
      !! when it does not fit on the device.
      class(trc_uccsd_ladder_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints
      integer, intent(in) :: chunk
      integer(int64), intent(in) :: budget

      integer :: noa, nva, nob, nvb, naux, vmax, omax
      integer(int64) :: limit, free

      call this%release()
      call this%status%clear()
      if (ints%stamp == 0) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_ladder: init before the integrals were built")
         return
      end if
      noa = ints%spin(UCCSD_ALPHA)%no
      nva = ints%spin(UCCSD_ALPHA)%nv
      nob = ints%spin(UCCSD_BETA)%no
      nvb = ints%spin(UCCSD_BETA)%nv
      naux = ints%naux
      vmax = max(nva, nvb)
      omax = max(noa, nob)
      if (chunk > 0) then
         this%nch = min(chunk, vmax)
      else
         limit = budget
         if (limit <= 0) then
            limit = DEFAULT_BUDGET
            free = device_memory_free_bytes()
            if (free > 0) limit = min(limit, int(FREE_FRACTION*real(free, dp), int64))
         end if
         this%nch = vmax
         do while (this%nch > 1 .and. uccsd_ladder_bytes(noa, nva, nob, nvb, naux, this%nch) > limit)
            this%nch = this%nch - 1
         end do
      end if
      ! taus (omax^2 nch^2, the bound of kernel_gather_same) is not covered by the virtual terms when o > v
      if (int(vmax, int64)*vmax*this%nch*this%nch > int(huge(0), int64) .or. &
          int(vmax, int64)*this%nch*naux > int(huge(0), int64) .or. &
          int(omax, int64)*omax*this%nch*this%nch > int(huge(0), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_ladder: a block of "//to_string(this%nch)// &
                              " virtuals would exceed 2^31-1 elements; ask for a smaller chunk")
         this%nch = 0
         return
      end if
      if (.not. device_memory_fits(this%status, "trc_uccsd_ladder: the ladder's blocks ("//to_string(this%nch)// &
                                   " virtuals per chunk)", uccsd_ladder_bytes(noa, nva, nob, nvb, naux, this%nch), &
                                   hint="ask for a smaller ladder chunk")) then
         this%nch = 0
         return
      end if
      allocate (this%rowf(vmax*this%nch*naux), this%colf(vmax*this%nch*naux))
      allocate (this%cbuf(vmax*vmax*this%nch*this%nch), this%w2(vmax*vmax*this%nch*this%nch))
      allocate (this%taus(omax*omax*this%nch*this%nch))
      ! the host copies are never read; zeroed so that nothing maps memory never touched
      this%rowf = 0.0_dp
      this%colf = 0.0_dp
      this%cbuf = 0.0_dp
      this%w2 = 0.0_dp
      this%taus = 0.0_dp
      !$acc enter data create(this%rowf, this%colf, this%cbuf, this%w2, this%taus)
      this%stamp = ints%stamp
   end subroutine ladder_init

   subroutine ladder_release(this)
      !! Frees the scratch, both copies; safe on an empty type
      class(trc_uccsd_ladder_t), intent(inout) :: this

      if (allocated(this%rowf)) then
         !$acc exit data delete(this%rowf, this%colf, this%cbuf, this%w2, this%taus)
         deallocate (this%rowf, this%colf, this%cbuf, this%w2, this%taus)
      end if
      this%nch = 0
      this%stamp = 0
   end subroutine ladder_release

   subroutine dress_chunk(lad, sp, t1, c0, nc, store, la)
      !! store(a,c',P) = B~(a, c0+c'-1, P) = b_vv(a,c,P) - sum_k t(k,a) b_ov(k,c,P), c' = 1..nc
      type(trc_uccsd_ladder_t), intent(inout) :: lad
      type(trc_uccsd_spin_t), intent(in) :: sp
      real(dp), intent(in) :: t1(sp%no, sp%nv)
      integer, intent(in) :: c0, nc
      real(dp), intent(inout) :: store(*)
      type(trc_linalg_t), intent(in) :: la

      type(trc_gemm_batch_t) :: g
      integer :: o, v, np

      o = sp%no
      v = sp%nv
      np = size(sp%b_vv, 2)
      call kernel_chunk_copy(v, nc, c0, np, sp%b_vv, store)
      ! per P: buf_P(a; c') -= t1^T(a; k) b_ov_P(k; c0..c0+nc-1)
      g = trc_gemm_batch(v, nc, o, np, lda=o, ldb=o, ldc=v, sa=0_int64, sb=int(o, int64)*v, sc=int(v, int64)*nc, &
                         transa="T")
      call la%gemm_batched(g, t1, sp%b_ov(o*(c0 - 1) + 1, 1), store, alpha=-1.0_dp, beta=1.0_dp)
      lad%flops = lad%flops + rccsd_steps_gemm_flops(v, nc, o, np)
   end subroutine dress_chunk

   subroutine uccsd_ladder_same(lad, sp, t1, t2, lp, z, la)
      !! z(i,j,a,b) += sum_{c<d} <ab||cd>~ t2(i,j,c,d) at i < j, a < b (only there: module header). `lp` is lent
      !! scratch of at least o(o-1)/2 v(v-1)/2 doubles, device-mapped
      type(trc_uccsd_ladder_t), intent(inout) :: lad
      type(trc_uccsd_spin_t), intent(in) :: sp
      real(dp), intent(in) :: t1(sp%no, sp%nv), t2(sp%no, sp%no, sp%nv, sp%nv)
      real(dp), intent(inout) :: lp(*)
      real(dp), intent(inout) :: z(sp%no, sp%no, sp%nv, sp%nv)
      type(trc_linalg_t), intent(in) :: la

      integer :: o, v, np, npo, npv, nchunk, ic, jd, c0, nc, d0, nd, ncol, diag

      o = sp%no
      v = sp%nv
      np = size(sp%b_vv, 2)
      npo = o*(o - 1)/2
      npv = v*(v - 1)/2
      if (npo == 0 .or. npv == 0) return
      call kernel_zero(npo*npv, lp)
      nchunk = (v + lad%nch - 1)/lad%nch
      do jd = 1, nchunk
         d0 = (jd - 1)*lad%nch + 1
         nd = min(lad%nch, v - d0 + 1)
         call dress_chunk(lad, sp, t1, d0, nd, lad%colf, la)
         do ic = 1, jd
            c0 = (ic - 1)*lad%nch + 1
            nc = min(lad%nch, v - c0 + 1)
            if (ic == jd) then
               diag = 1
               ncol = nc*(nc - 1)/2
               if (ncol == 0) cycle
               call la%gemm("N", "T", v*nc, v*nd, np, 1.0_dp, lad%colf, v*nc, lad%colf, v*nd, 0.0_dp, lad%cbuf, v*nc)
            else
               diag = 0
               ncol = nc*nd
               call dress_chunk(lad, sp, t1, c0, nc, lad%rowf, la)
               call la%gemm("N", "T", v*nc, v*nd, np, 1.0_dp, lad%rowf, v*nc, lad%colf, v*nd, 0.0_dp, lad%cbuf, v*nc)
            end if
            lad%flops = lad%flops + rccsd_steps_gemm_flops(v*nc, v*nd, np)
            call kernel_resort_same(v, nc, nd, diag, npv, ncol, lad%cbuf, lad%w2)
            call kernel_gather_same(o, v, c0, nc, d0, nd, diag, npo, ncol, t2, lad%taus)
            call la%gemm("N", "T", npo, npv, ncol, 1.0_dp, lad%taus, npo, lad%w2, npv, 1.0_dp, lp, npo)
            lad%flops = lad%flops + rccsd_steps_gemm_flops(npo, npv, ncol)
         end do
      end do
      call kernel_add_packed(o, v, npo, npv, lp, z)
   end subroutine uccsd_ladder_same

   subroutine uccsd_ladder_mixed(lad, ints, t1a, t1b, t2ab, z, la)
      !! z(i,J,a,B) += sum_cD (ac|BD)~ t2ab(i,J,c,D)
      type(trc_uccsd_ladder_t), intent(inout) :: lad
      type(trc_uccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: t1a(ints%spin(UCCSD_ALPHA)%no, ints%spin(UCCSD_ALPHA)%nv)
      real(dp), intent(in) :: t1b(ints%spin(UCCSD_BETA)%no, ints%spin(UCCSD_BETA)%nv)
      real(dp), intent(in) :: t2ab(ints%spin(UCCSD_ALPHA)%no, ints%spin(UCCSD_BETA)%no, ints%spin(UCCSD_ALPHA)%nv, &
                                   ints%spin(UCCSD_BETA)%nv)
      real(dp), intent(inout) :: z(ints%spin(UCCSD_ALPHA)%no, ints%spin(UCCSD_BETA)%no, ints%spin(UCCSD_ALPHA)%nv, &
                                   ints%spin(UCCSD_BETA)%nv)
      type(trc_linalg_t), intent(in) :: la

      integer :: oa, ob, va, vb, np, ic, jd, c0, nc, d0, nd

      oa = ints%spin(UCCSD_ALPHA)%no
      ob = ints%spin(UCCSD_BETA)%no
      va = ints%spin(UCCSD_ALPHA)%nv
      vb = ints%spin(UCCSD_BETA)%nv
      np = ints%naux
      do jd = 1, (vb + lad%nch - 1)/lad%nch
         d0 = (jd - 1)*lad%nch + 1
         nd = min(lad%nch, vb - d0 + 1)
         call dress_chunk(lad, ints%spin(UCCSD_BETA), t1b, d0, nd, lad%colf, la)
         do ic = 1, (va + lad%nch - 1)/lad%nch
            c0 = (ic - 1)*lad%nch + 1
            nc = min(lad%nch, va - c0 + 1)
            call dress_chunk(lad, ints%spin(UCCSD_ALPHA), t1a, c0, nc, lad%rowf, la)
            call la%gemm("N", "T", va*nc, vb*nd, np, 1.0_dp, lad%rowf, va*nc, lad%colf, vb*nd, 0.0_dp, lad%cbuf, va*nc)
            call kernel_resort_mixed(va, vb, nc, nd, lad%cbuf, lad%w2)
            call kernel_gather_mixed(oa, ob, va, vb, c0, nc, d0, nd, t2ab, lad%taus)
            call la%gemm("N", "T", oa*ob, va*vb, nc*nd, 1.0_dp, lad%taus, oa*ob, lad%w2, va*vb, 1.0_dp, z, oa*ob)
            lad%flops = lad%flops + rccsd_steps_gemm_flops(va*nc, vb*nd, np) + rccsd_steps_gemm_flops(oa*ob, va*vb, nc*nd)
         end do
      end do
   end subroutine uccsd_ladder_mixed

   subroutine kernel_zero(n, h)
      !! ---------------------------------------------------------------------
      !! the kernels: explicit-shape dummies, one `do concurrent` over ONE flattened
      !! index whose body calls an item routine of this module
      !! ---------------------------------------------------------------------
      !! h = 0
      integer, intent(in) :: n
      real(dp), intent(out) :: h(n)
      integer :: t

      do concurrent(t=1:n)
         h(t) = 0.0_dp
      end do
   end subroutine kernel_zero

   subroutine kernel_chunk_copy(nv, nc, c0, naux, b_vv, store)
      !! store(a,c',P) = b_vv(a + nv (c0 + c' - 2), P)
      integer, intent(in) :: nv, nc, c0, naux
      real(dp), intent(in) :: b_vv(nv*nv, naux)
      real(dp), intent(out) :: store(nv*nc*naux)
      integer :: t

      do concurrent(t=1:nv*nc*naux)
         store(t) = chunk_item(TRC_DC_INDEX(t), nv, nc, c0, naux, b_vv)
      end do
   end subroutine kernel_chunk_copy

   subroutine kernel_resort_same(nv, nc, nd, diag, npv, ncol, cbuf, w2)
      !! w2(pair(a,b), col(c',d')) = cbuf(a,c',b,d') - cbuf(b,c',a,d') for a < b (and c' < d' in a diagonal block)
      integer, intent(in) :: nv, nc, nd, diag, npv, ncol
      real(dp), intent(in) :: cbuf(nv, nc, nv, nd)
      real(dp), intent(out) :: w2(npv*ncol)
      integer :: t, dest

      do concurrent(t=1:nv*nc*nv*nd) local(dest)
         dest = resort_same_dest(TRC_DC_INDEX(t), nv, nc, diag, npv)
         if (dest > 0) w2(dest) = resort_same_value(TRC_DC_INDEX(t), nv, nc, nd, cbuf)
      end do
   end subroutine kernel_resort_same

   subroutine kernel_gather_same(no, nv, c0, nc, d0, nd, diag, npo, ncol, t2, taus)
      !! taus(pair(i,j), col(c',d')) = t2(i,j,c0+c'-1,d0+d'-1) for i < j (and c' < d' in a diagonal block)
      integer, intent(in) :: no, nv, c0, nc, d0, nd, diag, npo, ncol
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp), intent(out) :: taus(npo*ncol)
      integer :: t, dest

      do concurrent(t=1:no*no*nc*nd) local(dest)
         dest = gather_same_dest(TRC_DC_INDEX(t), no, nc, diag, npo)
         if (dest > 0) taus(dest) = gather_value(TRC_DC_INDEX(t), no, no, nv, nv, c0, nc, d0, t2)
      end do
   end subroutine kernel_gather_same

   subroutine kernel_add_packed(no, nv, npo, npv, lp, z)
      !! z(i,j,a,b) += lp(pair(i,j), pair(a,b)) for i < j and a < b
      integer, intent(in) :: no, nv, npo, npv
      real(dp), intent(in) :: lp(npo, npv)
      real(dp), intent(inout) :: z(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         z(t) = z(t) + packed_value(TRC_DC_INDEX(t), no, nv, npo, npv, lp)
      end do
   end subroutine kernel_add_packed

   subroutine kernel_resort_mixed(va, vb, nc, nd, cbuf, w2)
      !! w2(a,B,c',D') = cbuf(a,c',B,D')
      integer, intent(in) :: va, vb, nc, nd
      real(dp), intent(in) :: cbuf(va, nc, vb, nd)
      real(dp), intent(out) :: w2(va*vb*nc*nd)
      integer :: t

      do concurrent(t=1:va*vb*nc*nd)
         w2(t) = resort_mixed_item(TRC_DC_INDEX(t), va, vb, nc, nd, cbuf)
      end do
   end subroutine kernel_resort_mixed

   subroutine kernel_gather_mixed(oa, ob, va, vb, c0, nc, d0, nd, t2ab, taus)
      !! taus(i,J,c',D') = t2ab(i,J,c0+c'-1,d0+D'-1)
      integer, intent(in) :: oa, ob, va, vb, c0, nc, d0, nd
      real(dp), intent(in) :: t2ab(oa, ob, va, vb)
      real(dp), intent(out) :: taus(oa*ob*nc*nd)
      integer :: t

      do concurrent(t=1:oa*ob*nc*nd)
         taus(t) = gather_value(TRC_DC_INDEX(t), oa, ob, va, vb, c0, nc, d0, t2ab)
      end do
   end subroutine kernel_gather_mixed

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies. A flat
      !! 1-based index t is a position, first index fastest.
      !! ---------------------------------------------------------------------
      !! t - 1 = (i1-1) + n1 ((i2-1) + n2 ((i3-1) + n3 (i4-1)))
      !$acc routine seq
      integer, intent(in) :: t, n1, n2, n3
      integer, intent(out) :: i1, i2, i3, i4
      integer :: q

      q = t - 1
      i1 = mod(q, n1) + 1
      q = q/n1
      i2 = mod(q, n2) + 1
      q = q/n2
      i3 = mod(q, n3) + 1
      i4 = q/n3 + 1
   end subroutine split4

   pure function pair(x, y) result(p)
      !! The 1-based index of the pair x < y among all such pairs, y slowest
      !$acc routine seq
      integer, intent(in) :: x, y
      integer :: p

      p = x + ((y - 1)*(y - 2))/2
   end function pair

   pure function block_col(cp, dq, nc, diag) result(col)
      !! The column of (c', d') in a block: pair(c', d') in a diagonal block (0 unless c' < d'), else c' + nc (d'-1)
      !$acc routine seq
      integer, intent(in) :: cp, dq, nc, diag
      integer :: col

      if (diag == 1) then
         col = 0
         if (cp < dq) col = pair(cp, dq)
      else
         col = cp + nc*(dq - 1)
      end if
   end function block_col

   pure function chunk_item(t, nv, nc, c0, naux, b_vv) result(v)
      !! b_vv(a, c0+c'-1, P) at position t of (nv, nc, naux)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: nv, nc, c0, naux
      real(dp), intent(in) :: b_vv(nv*nv, naux)
      real(dp) :: v
      integer :: a, cp, p, q

      q = t - 1
      a = mod(q, nv) + 1
      q = q/nv
      cp = mod(q, nc) + 1
      p = q/nc + 1
      v = b_vv(a + nv*(c0 + cp - 2), p)
   end function chunk_item

   pure function resort_same_dest(t, nv, nc, diag, npv) result(dest)
      !! Position in w2(npv, ncol) of cbuf position t of (nv[a], nc[c'], nv[b], nd[d']); 0 unless a < b and the
      !! column is one of the block's
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: nv, nc, diag, npv
      integer :: dest
      integer :: a, cp, b, dq, col

      call split4(t, nv, nc, nv, a, cp, b, dq)
      dest = 0
      if (a >= b) return
      col = block_col(cp, dq, nc, diag)
      if (col == 0) return
      dest = pair(a, b) + npv*(col - 1)
   end function resort_same_dest

   pure function resort_same_value(t, nv, nc, nd, cbuf) result(w)
      !! cbuf(a,c',b,d') - cbuf(b,c',a,d') at cbuf position t
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: nv, nc, nd
      real(dp), intent(in) :: cbuf(nv, nc, nv, nd)
      real(dp) :: w
      integer :: a, cp, b, dq

      call split4(t, nv, nc, nv, a, cp, b, dq)
      w = cbuf(a, cp, b, dq) - cbuf(b, cp, a, dq)
   end function resort_same_value

   pure function gather_same_dest(t, no, nc, diag, npo) result(dest)
      !! Position in taus(npo, ncol) of position t of (no[i], no[j], nc[c'], nd[d']); 0 unless i < j and the column
      !! is one of the block's
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nc, diag, npo
      integer :: dest
      integer :: i, j, cp, dq, col

      call split4(t, no, no, nc, i, j, cp, dq)
      dest = 0
      if (i >= j) return
      col = block_col(cp, dq, nc, diag)
      if (col == 0) return
      dest = pair(i, j) + npo*(col - 1)
   end function gather_same_dest

   pure function gather_value(t, n1, n2, nv1, nv2, c0, nc, d0, t2) result(v)
      !! t2(i,j,c0+c'-1,d0+d'-1) at position t of (n1[i], n2[j], nc[c'], nd[d'])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: n1, n2, nv1, nv2, c0, nc, d0
      real(dp), intent(in) :: t2(n1, n2, nv1, nv2)
      real(dp) :: v
      integer :: i, j, cp, dq

      call split4(t, n1, n2, nc, i, j, cp, dq)
      v = t2(i, j, c0 + cp - 1, d0 + dq - 1)
   end function gather_value

   pure function packed_value(t, no, nv, npo, npv, lp) result(v)
      !! lp(pair(i,j), pair(a,b)) at position t of (no, no, nv, nv) when i < j and a < b, else 0
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, npo, npv
      real(dp), intent(in) :: lp(npo, npv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      v = 0.0_dp
      if (i < j .and. a < b) v = lp(pair(i, j), pair(a, b))
   end function packed_value

   pure function resort_mixed_item(t, va, vb, nc, nd, cbuf) result(v)
      !! cbuf(a,c',B,D') at position t of (va[a], vb[B], nc[c'], nd[D'])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: va, vb, nc, nd
      real(dp), intent(in) :: cbuf(va, nc, vb, nd)
      real(dp) :: v
      integer :: a, b, cp, dq

      call split4(t, va, vb, nc, a, b, cp, dq)
      v = cbuf(a, cp, b, dq)
   end function resort_mixed_item

end module trc_uccsd_ladder
