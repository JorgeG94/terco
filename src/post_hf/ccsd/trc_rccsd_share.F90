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
   !! rank's ladder seconds. It is a pure function of (no, nv, naux, ranks, rows).
   !!
   !! The partial sums of the intermediates (trc_rccsd_update, PARTIAL SUMS) are a part of that work, spread over all the
   !! ranks, which `rccsd_share_other_flops` still charges to the first rank in full: in the form above the first rank's
   !! ladder share is a little too small, by about those flops over the rank count. That form is the one of the run
   !! without the slab form of the new t2 (`rows` absent), and its ranges are kept as they were.
   !!
   !! THE SLAB FORM (`rows` present: trc_rccsd_update, SLABS). Every rank that owns columns (virtuals b of the layout, `ncol`
   !! of them) does ITS OWN rows of all that: the partial Foo, Fvv, Fov, the tau term of Woooo, the T1 terms and the ladder's Y,
   !! the replicated Loo, Lvv and N1, the terms of S (the T2 equation's GEMMs times ncol / v), the rows of D and Wvovo
   !! (`rccsd_w_wring_rows_flops`) and the ring rows (`rccsd_slab_ring_rows_flops`). The ladder itself is NOT cut by d in the
   !! slab form: each rank forms the owned half ladder of its own columns (trc_rccsd_ladder, THE OWNED FORM), ncol / v of the
   !! whole, G and X of the correction included, so these ranges are not what runs there. They are kept for the form without
   !! slabs and for the ranks that receive amplitudes. The model below describes that cut: the other work of a rank is a
   !! function of its ncol (`rccsd_share_other_flops(..., rows=.true., ncol=, first=)`) and the ranks differ: O_r. The aim is
   !! the same, equal flops in all, which is a water level T:
   !!
   !!     rank r's ladder  s_r = max(0, T - O_r),   T = (L + sum of O_r over the ranks with s_r > 0) / their count
   !!
   !! (the ranks whose O_r is above the level take no ladder and are left out of the level, repeated until none is). With
   !! equal ncol on every rank and a first rank that only adds the correction, the first rank's range is smaller than a
   !! follower's by that correction alone, not by the whole of W and the rings as in the form above.
   !!
   !! bt, the t1-dressed factor, is formed by every rank for the rows its passes take, 2 o v naux flops each: v - d_lo + 1
   !! rows (the old whole bt, v rows, from d_lo = 1) in the untiled plan. That is rank-dependent, by at most one whole bt,
   !! 2 o v^2 naux, which is 2 o / v^2 of the ladder of all (0.3 % at adenine, o 25, v 130; 0.03 % at (H2O)9): far below
   !! the granularity of a cut (one d is 1 / v of the ladder), so the model leaves it out and `rccsd_share_ladder_flops`
   !! counts columns only.
   !!
   !! Counted flops (TFLOP). adenine cc-pVDZ (nv 130, naux 630): L 0.361, O 0.518. The ladder is the smaller part,
   !! so the first rank keeps no pass at 2 or 4 ranks. (H2O)9 cc-pVTZ (nv 477, naux 1269): L 133.1, O 66.9. At
   !! 2 ranks the split is 1 : 3 (d 1..64 and d 65..477).
   !!
   use pic_types, only: dp, int64
   use trc_rccsd_inter, only: rccsd_inter_flops, rccsd_inter_part_flops
   use trc_rccsd_w, only: rccsd_w_flops, rccsd_w_woooo_part_flops, rccsd_w_wring_rows_flops
   use trc_rccsd_ladder, only: rccsd_ladder_column_flops, rccsd_ladder_correction_flops, rccsd_ladder_y_part_flops
   use trc_rccsd_update, only: rccsd_update_t1_flops, rccsd_update_t2_flops, rccsd_update_ring_flops, &
                               rccsd_update_t1_part_flops
   use trc_rccsd_slab, only: rccsd_slab_ring_rows_flops
   use trc_rccsd_layout, only: trc_rccsd_layout_t
   use trc_rccsd_steps, only: rccsd_steps_gemm_flops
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

   pure function rccsd_share_other_flops(no, nv, naux, rows, ncol, first) result(flops)
      !! The counted flops of the work of a rank that is not its ladder. Without `rows` (or false): what only the first rank does,
      !! all of it: tau and the one-particle intermediates, W, the T1 and T2 equations, the rings and the t1 t1 correction of the
      !! dressed ladder. With `rows` true (the slab form): what ONE rank does, which is a function of `ncol`, the columns it owns
      !! (default nv, a rank that owns all): the partial Foo, Fvv, Fov, Woooo and T1 terms and Y over ncol, the replicated Loo, Lvv
      !! and N1 (nothing for ncol = 0 on a follower), the terms of S (the T2 equation without rings, times ncol / v), the rows of
      !! D and Wvovo and the ring rows; and, with `first` (default false), the G and X of the t1 t1 correction, which only the
      !! first rank forms (its Y is the partial one of every rank), and the replicated part whatever its ncol.
      integer, intent(in) :: no, nv, naux
      logical, intent(in), optional :: rows
      integer, intent(in), optional :: ncol
      logical, intent(in), optional :: first
      real(dp) :: flops

      integer :: nc
      logical :: lead

      flops = 0.0_dp
      if (present(rows)) then
         if (rows) then
            nc = nv
            if (present(ncol)) nc = ncol
            lead = .false.
            if (present(first)) lead = first
            if (nc > 0 .or. lead) then
               flops = real(rccsd_inter_flops(no, nv, naux) - rccsd_inter_part_flops(no, nv, nv), dp)
            end if
            if (nc > 0) then
               flops = flops + real(rccsd_inter_part_flops(no, nv, nc), dp) + real(rccsd_w_woooo_part_flops(no, nv, nc), dp) + &
                       real(rccsd_update_t1_part_flops(no, nv, naux, nc), dp) + &
                       real(rccsd_ladder_y_part_flops(no, nv, nc), dp) + &
                       real(rccsd_update_t2_flops(no, nv, naux), dp)*real(nc, dp)/real(max(nv, 1), dp) + &
                       real(rccsd_w_wring_rows_flops(no, nv, naux, nc), dp) + real(rccsd_slab_ring_rows_flops(no, nv, nc), dp)
            end if
            if (lead) flops = flops + real(rccsd_ladder_correction_flops(no, nv) - &
                                           rccsd_steps_gemm_flops(no*no, no*no, nv*nv), dp)
            return
         end if
      end if
      flops = real(rccsd_inter_flops(no, nv, naux), dp) + real(rccsd_w_flops(no, nv, naux), dp) + &
              real(rccsd_update_t1_flops(no, nv, naux), dp) + real(rccsd_update_t2_flops(no, nv, naux), dp) + &
              real(rccsd_update_ring_flops(no, nv), dp) + real(rccsd_ladder_correction_flops(no, nv), dp)
   end function rccsd_share_other_flops

   pure subroutine rccsd_share_ranges(no, nv, naux, nranks, d_lo, d_hi, rows)
      !! The d range of each rank, ranks 0..nranks-1 at index 1..nranks: contiguous, in order, disjoint, covering 1..nv.
      !! An empty range has d_hi = d_lo - 1. Module header for the rule. With `rows` true the ranges are those of the slab form
      !! (the water level of the header, each rank's other work from its columns in `trc_rccsd_layout`); absent or false, the
      !! first rank's other work is the whole of it and the others have none.
      integer, intent(in) :: no, nv, naux, nranks
      integer, intent(out) :: d_lo(nranks), d_hi(nranks)
      logical, intent(in), optional :: rows

      type(trc_rccsd_layout_t) :: layout
      real(dp) :: unit, total, other, first, target_cols, goal, level, cum
      real(dp) :: oth(nranks), share(nranks), cuts(nranks)
      logical :: active(nranks)
      logical :: slab, ok, again
      integer :: r, previous, k, worst

      if (nranks <= 1) then
         d_lo = 1
         d_hi = nv
         return
      end if
      slab = .false.
      if (present(rows)) slab = rows
      unit = rccsd_ladder_column_flops(no, nv, naux)
      total = unit*real(rccsd_share_columns(nv, nv), dp)
      cuts = 0.0_dp
      if (slab) then
         call layout%init(no, nv, nranks, ok)
         do r = 1, nranks
            if (ok) then
               oth(r) = rccsd_share_other_flops(no, nv, naux, rows=.true., ncol=layout%nb(r - 1), first=r == 1)
            else
               oth(r) = rccsd_share_other_flops(no, nv, naux, rows=.true., ncol=0, first=r == 1)
            end if
         end do
         ! the water level: ranks above it take no ladder and leave the level, until none is
         active = .true.
         do
            level = (total + sum(oth, mask=active))/real(count(active), dp)
            again = .false.
            worst = 0
            do r = 1, nranks
               if (active(r) .and. oth(r) > level) then
                  if (worst == 0) then
                     worst = r
                  else if (oth(r) > oth(worst)) then
                     worst = r
                  end if
               end if
            end do
            if (worst > 0 .and. count(active) > 1) then
               active(worst) = .false.
               again = .true.
            end if
            if (.not. again) exit
         end do
         do r = 1, nranks
            share(r) = merge(max(0.0_dp, level - oth(r)), 0.0_dp, active(r))
         end do
         cum = 0.0_dp
         do r = 1, nranks - 1
            cum = cum + share(r)
            cuts(r) = min(cum/unit, real(rccsd_share_columns(nv, nv), dp))
         end do
      else
         other = rccsd_share_other_flops(no, nv, naux)
         first = max(0.0_dp, (total + other)/real(nranks, dp) - other)
         first = min(first, total)
         do r = 1, nranks - 1
            ! the cumulative column count at the end of rank r-1 (r = 1 is the first rank)
            cuts(r) = first/unit + real(r - 1, dp)*(real(rccsd_share_columns(nv, nv), dp) - first/unit)/real(nranks - 1, dp)
         end do
      end if
      previous = 0
      do r = 1, nranks - 1
         target_cols = cuts(r)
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
