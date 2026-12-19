module trc_rccsd_share
   !!
   !! How the particle-particle ladder of an RI-CCSD iteration is cut over the ranks (one rank per device).
   !!
   !! The unit is the virtual index d of the half form (trc_rccsd_ladder). A rank's passes run over a
   !! contiguous range d_lo..d_hi, and the ladder is linear in that range, so the ranks' partial arrays sum
   !! to the whole. Virtual d owns the columns (c,d) with c >= d, each costing the same
   !! (rccsd_ladder_column_flops).
   !!
   !! Schedule (trc_rccsd_update): the first rank runs its ladder share and all its other work while the
   !! others run theirs, then takes their partial ladders. Its time is (ladder + O) / rate, a follower's is
   !! ladder / rate. O is the first rank's other work (rccsd_share_other_flops). With L the whole ladder and
   !! n ranks, the first rank gets s0 = max(0, (L + O)/n - O) and each other rank (L - s0)/(n - 1), so flops
   !! are equal. If O alone exceeds an equal share, the first rank gets an EMPTY range. Cuts go to the
   !! nearest whole d. The rule counts flops, not seconds, so it is a starting point; the log shows each
   !! rank's ladder seconds. It is a pure function of (no, nv, naux, ranks).
   !!
   !! Counted flops (TFLOP). adenine cc-pVDZ (nv 130, naux 630): L 0.361, O 0.518. The ladder is the smaller part,
   !! so the first rank keeps no pass at 2 or 4 ranks. (H2O)9 cc-pVTZ (nv 477, naux 1269): L 133.1, O 66.9. At
   !! 2 ranks the split is 1 : 3 (d 1..64 and d 65..477).
   !!
   use pic_types, only: dp, int64
   use trc_rccsd_inter, only: rccsd_inter_flops
   use trc_rccsd_w, only: rccsd_w_flops
   use trc_rccsd_ladder, only: rccsd_ladder_column_flops, rccsd_ladder_correction_flops
   use trc_rccsd_update, only: rccsd_update_t1_flops, rccsd_update_t2_flops, rccsd_update_ring_flops
   implicit none
   private

   public :: rccsd_share_ranges, rccsd_share_other_flops, rccsd_share_columns, rccsd_share_ladder_flops

contains

   pure function rccsd_share_columns(nv, k) result(n)
      !! Columns (c,d), c >= d, of the first k virtuals d: sum over d = 1..k of nv - d + 1
      integer, intent(in) :: nv, k
      integer(int64) :: n

      n = int(k, int64)*nv - (int(k, int64)*(k - 1))/2
   end function rccsd_share_columns

   pure function rccsd_share_ladder_flops(no, nv, naux, d_lo, d_hi) result(flops)
      !! Flops of the half-form passes over d = d_lo..d_hi (0 for an empty range)
      integer, intent(in) :: no, nv, naux, d_lo, d_hi
      real(dp) :: flops

      flops = 0.0_dp
      if (d_hi < d_lo) return
      flops = rccsd_ladder_column_flops(no, nv, naux)* &
              real(rccsd_share_columns(nv, d_hi) - rccsd_share_columns(nv, d_lo - 1), dp)
   end function rccsd_share_ladder_flops

   pure function rccsd_share_other_flops(no, nv, naux) result(flops)
      !! The counted flops of what only the first rank does in an iteration: tau and the one-particle intermediates, W,
      !! the T1 and T2 equations, the three rings and the t1 t1 correction of the dressed ladder
      integer, intent(in) :: no, nv, naux
      real(dp) :: flops

      flops = real(rccsd_inter_flops(no, nv, naux), dp) + real(rccsd_w_flops(no, nv, naux), dp) + &
              real(rccsd_update_t1_flops(no, nv, naux), dp) + real(rccsd_update_t2_flops(no, nv, naux), dp) + &
              real(rccsd_update_ring_flops(no, nv), dp) + real(rccsd_ladder_correction_flops(no, nv), dp)
   end function rccsd_share_other_flops

   pure subroutine rccsd_share_ranges(no, nv, naux, nranks, d_lo, d_hi)
      !! The d range of each rank, ranks 0..nranks-1 at index 1..nranks: contiguous, in order, disjoint, covering 1..nv.
      !! An empty range has d_hi = d_lo - 1. Module header for the rule.
      integer, intent(in) :: no, nv, naux, nranks
      integer, intent(out) :: d_lo(nranks), d_hi(nranks)

      real(dp) :: unit, total, other, first, target_cols, goal
      integer :: r, previous, k

      if (nranks <= 1) then
         d_lo = 1
         d_hi = nv
         return
      end if
      unit = rccsd_ladder_column_flops(no, nv, naux)
      total = unit*real(rccsd_share_columns(nv, nv), dp)
      other = rccsd_share_other_flops(no, nv, naux)
      first = max(0.0_dp, (total + other)/real(nranks, dp) - other)
      first = min(first, total)
      previous = 0
      do r = 1, nranks - 1
         ! the cumulative column count at the end of rank r-1 (r = 1 is the first rank)
         target_cols = first/unit + real(r - 1, dp)*(real(rccsd_share_columns(nv, nv), dp) - first/unit)/ &
                       real(nranks - 1, dp)
         k = previous
         do while (k < nv)
            if (real(rccsd_share_columns(nv, k), dp) >= target_cols) exit
            k = k + 1
         end do
         if (k > previous) then
            goal = real(rccsd_share_columns(nv, k), dp) - target_cols
            if (target_cols - real(rccsd_share_columns(nv, k - 1), dp) < goal) k = k - 1
         end if
         d_lo(r) = previous + 1
         d_hi(r) = k
         previous = k
      end do
      d_lo(nranks) = previous + 1
      d_hi(nranks) = nv
   end subroutine rccsd_share_ranges

end module trc_rccsd_share
