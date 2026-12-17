module trc_grad
   !!
   !! Two-electron gradient over the binned shell-pair plan the Fock build uses:
   !! one launch per angular-momentum class, Rys only (no HGP gradient).
   !!
   !! Range separation: `omega` gives erf(omega*r12)/r12. It is applied only in the
   !! COMPACT pass (grad_classes/rysg_compact_dispatch), not in the screen pass, whose
   !! Schwarz bound stays the plain Coulomb one and still bounds the attenuated
   !! integral. omega == 0 is bit-identical to the unattenuated path.
   !!
   !! Screening uses the energy/Fock threshold `thresh`. Gamma carries the density
   !! weights per quartet. The derivative integrals exceed the energy Schwarz product,
   !! so the bound is not rigorous; its accuracy is measured. On a 450-atom water
   !! cluster (6-31G*, converged 1e-13 density), the gradient at thresh = 1e-10 differs
   !! from the one at 1e-13 by at most 3.9e-7 Eh/Bohr (rms 8.5e-8), about 40x below a
   !! tight optimisation's max-force criterion (1.5e-5). See test/check_rys_grad_fd.F90.
   !!
   !! The density factor counts only the density blocks of terms the launch has: the
   !! Coulomb blocks when jfac /= 0, the exchange blocks when kfac /= 0 (decided once per
   !! launch in grad_classes, so no warp diverges). A launch with both terms counts all
   !! six blocks, as before. A launch with neither does not launch.
   !!
   !! MD exchange pass (eri%grad_j_engine route, launch flag grad_k_product): the
   !! exchange density factor is a product of blocks, P = max(D_ac D_bd, D_ad D_bc).
   !! The test drops a quartet when Q * P <= thresh * m, with m = grad_k_margin_of(ndens):
   !! GRAD_K_PRODUCT_MARGIN for RHF, a quarter of it for UHF (so both drop the same bound).
   !! Other launches (Coulomb-containing, pair tables, long-range pass) keep the
   !! single-block test.
   !!
   !! Tiles (trc_bin_tiles, bin_tiles_reach) also skip exchange tile pairs that cannot
   !! survive the same product test, so only the screen pass's visits (nwork) shrink.
   !! RHF def2-SVP, thresh 1e-12, one V100, MD route on, whole-bin -> tiled:
   !! glycine 20-mer 1.27 -> 1.23 s, 50-mer 5.28 -> 4.67 s, 100-mer 18.6 -> 14.3 s,
   !! 40 waters 1.28 -> 1.29 s (gradients equal to 1e-12). TRC_EXCHANGE_TILES=0 disables.
   use pic_types, only: dp, int32, int64
   use trc_bins, only: pair_bins_t, trc_bin_plan_t
   use trc_bin_tiles, only: bin_tiles_requested, bin_tiles_reach, bin_tiles_plan
   use trc_eri_data, only: trc_shell_pairs_t, trc_pair_quartets_t, trc_bin_launch_t
   use trc_rys_grad_kernels, only: rysg_has_class, rysg_screen_dispatch, &
                                   rysg_compact_dispatch, rysg_pairs_dispatch, RYSG_PAIRS_NCB
   implicit none
   private
   public :: grad_bins, trc_grad_pair_t, trc_grad_pairtab_t, RYSG_PAIRS_NCB
   public :: GRAD_K_PRODUCT_MARGIN, grad_k_margin_of, GRAD_COMPACT_CAP

   type :: trc_grad_pair_t
      !! One separable contribution to a column's gradient: the derivative, at
      !! fixed density, of  Tr(D_left (coulomb J - exchange K)[D_right]), with
      !! J and K built from the integrals as they move. A cross pair
      !! (left /= right) counts BOTH orderings, so it needs no mirror entry; a
      !! pair with left == right counts once.
      integer(int32) :: left = 0
      !! Pool index of the left density.
      integer(int32) :: right = 0
      !! Pool index of the right density.
      integer(int32) :: column = 0
      !! Output column (1..ncol) the pair adds to.
      real(dp) :: coulomb = 0.0_dp
      !! Weight of the J term; the closed-shell energy 1/2 D.J[D] is 0.5.
      real(dp) :: exchange = 0.0_dp
      !! Weight of the K term; the closed-shell energy -1/4 D.K[D] is 0.25.
   end type trc_grad_pair_t

   type :: trc_grad_pairtab_t
      !! The pair table one kernel sweep reads, in the kernels' own terms: the
      !! columns of the sweep, each owning a run of pairs, with the weights
      !! already folded (both orderings, antisymmetry). Built by
      !! eri_gradient_pairs; `pstart` has ncb + 1 entries. The default table
      !! is the one column of eri%gradient: no pairs (`pl` unallocated), the
      !! RHF/UHF contraction of the density.
      integer :: ncb = 1
      !! Gradient columns the sweep fills, 1..RYSG_PAIRS_NCB.
      integer, allocatable :: pstart(:), pl(:), pr(:)
      real(dp), allocatable :: pj(:), pk(:)
      real(dp), allocatable :: gp(:, :, :, :)
      !! The compact pass's lane-private gradient copies (3, natm, GRAD_NPRIV,
      !! ncb), allocated and released by grad_bins. Carried here, not as a
      !! component of trc_eri_t or a further argument: nvfortran 26.5 has
      !! hung or ICE'd on both.
   end type trc_grad_pairtab_t

   real(dp), parameter :: GRAD_K_PRODUCT_MARGIN = 1.0e-2_dp
   !! The margin m of the exchange-only product screen (the MD Coulomb gradient route):
   !! a quartet is dropped when Q*max(D_ac D_bd, D_ad D_bc) <= thresh*m (RHF). The host
   !! passes it to the screen as the launch scalar `kmarg`; check_grad_screen pins it.
   !!
   !! Why not m = 1: the screen multiplies |Gamma| by the ENERGY Schwarz product, and the
   !! derivative integrals are larger, so a bare product bound drops far too many quartets
   !! (about 100x error). Measured on one V100, NVHPC 26.9, def2-SVP, thresh 1e-12, RHF:
   !! gly20 exchange-pass time 1.86 s with the single-block screen, 1.23 s at m = 1e-2
   !! (error matched), 1.02 s at m = 1 but with 13x the error (3.8e-10). 40 waters
   !! 1.75 -> 1.27 s, gly50 7.14 -> 5.32 s at m = 1e-2.
   !!
   !! Calibration is limited. A small system (gly3, 6-31G*, converged RHF density) gave
   !! errors up to 2.1x the single-block screen's at 1e-12 (both below 1e-11). Whole SCF
   !! gradients over 12 cases (HF/DFT, UHF/RHF, def2-SVP/TZVP/aug-cc-pVDZ, RI-MP2) differ
   !! from the fused route by under 1e-10 everywhere, and the MD route's error is at most
   !! 1.3x the fused one. UHF uses a quarter of the margin (see the module header). The
   !! long-range pass of range-separated hybrids is not measured.
   !!
   !! Pair tables (`gradient_pairs`) keep the single-block test: their weights pk can exceed
   !! 1, so a fixed margin would have to scale with the largest column sum, which is not
   !! measured.

   integer, parameter :: GCLASS_RADIX = 11
   !! Same fixed radix as trc_rys_select's RYS_CLASS_RADIX -- duplicated as a
   !! literal rather than imported, for the same reason: importing would
   !! pull in a module this one has no other use for, for one integer.

   integer(int64), parameter :: GRAD_COMPACT_CAP = 2_int64**25
   !! Memory bound for ORDERED SURVIVOR COMPACTION's per-batch scratch (out_seg, out_iab,
   !! out_icd: three 4-byte integer arrays plus an 8-byte counter). Class runs and oversized
   !! segments are walked in batches of at most this many work items, so scratch stays
   !! under 3*4*GRAD_COMPACT_CAP bytes (~384 MiB) however large the system is. No class run
   !! on w150 6-31G* needs more than one batch.

   integer, parameter :: GRAD_NPRIV = 32
   !! LANE-PRIVATE GRADIENT COPIES: how many copies gp(3, natm, GRAD_NPRIV)
   !! of the gradient the compact pass adds into (survivor i into copy
   !! mod(i-1, GRAD_NPRIV)+1; see scripts/gen_rys_grad.py's compact
   !! driver). One per lane of a warp. Measured on (ss|ss)+(ps|ss), w150
   !! 6-31G* 1e-13, V100, compact pass: 3.11 s with one grad, 1.93 s with
   !! 8 copies, 1.91 s with 32, 1.91 s with 64. 32 copies are 345 KB at
   !! 450 atoms: L2-resident, zeroed and summed once per eri%gradient
   !! (the two tiny kernels are microseconds). Whole eri%gradient on w150:
   !! 17.9 -> 16.4 s at 1e-13, 9.29 -> 8.80 s at 1e-10, with classes of
   !! L > 3 left on copy 1 (gen_rys_grad.py).

contains

   subroutine grad_bins(b, pairs, quartets, launch, dsh, dmat, grad, ptab)
      !! Walk admitted bin pairs on the host (the plan binkernel_fock_bins builds), sort by
      !! class, and run `grad_classes` over the contiguous class runs. There is no
      !! density-weighted bin screen: Gamma does not admit the bin-level bound a symmetric
      !! Fock density does (as in `eri_fock_nosym`), so launches walk the Schwarz-screened
      !! plan. The exception is the MD route's exchange-only product pass, planned on the
      !! exchange tiles (PLANNING, module header).
      !!
      !! SKELETON (launch%skeleton): as in the skeleton Fock build, only the orbit
      !! representatives of the cheaper side of each bin pair are walked, weighted by orbit
      !! size. That is 1.47x (C2v water) to 3.85x (D2h pentacene) fewer work items. The
      !! result is not a gradient until trc_scf_gradient's two_electron_4c projects it over
      !! the group. The compact pass takes the bin strides sSA/sSB, not just the segment
      !! extents, because segments are sub-ranges of their bins.
      !!
      type(pair_bins_t), intent(in) :: b
      type(trc_shell_pairs_t), intent(in) :: pairs
      !! The shells (ao_off, sh_at, natm) and their pairs, device-resident.
      type(trc_pair_quartets_t), intent(inout) :: quartets
      !! The bin-interleaved pairs, `a` included, device-resident. Its exchange
      !! tiles (`tiles`, host only) take this build's reach when the plan is
      !! tiled.
      type(trc_bin_launch_t), intent(inout) :: launch
      !! thresh, jfac, kfac, omega, ranks, the density's shape and
      !! `skeleton`; nwork and nkept come back. omega is
      !! the range-separation parameter, bohr^-1, as eri_fock's; zero is the
      !! ordinary Coulomb operator the screen is already built for -- see
      !! grad_classes for why the SCREEN pass takes no omega of its
      !! own.
      real(dp), intent(in)    :: dsh(pairs%nbas, pairs%nbas)
      real(dp), intent(in)    :: dmat(launch%ndens, launch%nao, launch%nao)
      type(trc_grad_pairtab_t), intent(inout) :: ptab
      !! Carries the column count of `grad`. Without pairs (`pl` unallocated,
      !! the default table): the one-column RHF/UHF contraction of `dmat`.
      !! With them: each column contracted from the same integral derivatives,
      !! `dmat` being the pool the table indexes.
      real(dp), intent(inout) :: grad(3, pairs%natm, ptab%ncb)

      type(trc_bin_plan_t) :: plan
      integer :: ga, gc, gs, gcol, natm, ncol
      real(dp) :: gsum
      logical :: cnt_j, cnt_k, tiled
      real(dp) :: kmarg

      natm = pairs%natm
      ncol = ptab%ncb
      ! The pair kernels hold RYSG_PAIRS_NCB columns of private scratch;
      ! a larger block would index past it.
      if (ncol < 1 .or. ncol > RYSG_PAIRS_NCB) error stop &
         "terco: grad_bins: a pair table must carry between 1 and RYSG_PAIRS_NCB columns"
      if (ncol > 1 .and. .not. allocated(ptab%pl)) error stop "terco: grad_bins: a multi-column sweep needs pairs"
      ! Neither term: Gamma is zero, there is nothing to contract, and no plan
      ! is built or launched, so the work counters read what ran (zero).
      call grad_terms(launch, ptab, cnt_j, cnt_k)
      if (.not. (cnt_j .or. cnt_k)) then
         launch%nwork = 0
         launch%nkept = 0
         return
      end if
      if (launch%skeleton) then
         if (.not. quartets%orb%built) error stop "terco: a skeleton gradient needs the bins' pair orbits"
         ! CANONICAL emission: the
         ! cheaper side is still the one that is cut, so the whole 1.47x-3.85x
         ! work reduction is kept, but the emitted descriptor is ordered by
         ! angular momentum so that (sLA, sLB) >= (sLC, sLD). Every class the
         ! plan can then present is inside the gradient filter's own built set
         ! by construction rather than by the bin ordering, so no new kernel
         ! and no new class run -- and so no extra launch -- comes with it.
         call plan%build_skeleton(b, quartets%orb, launch%thresh, quartets%bin_pbase, canonical=.true.)
      else
         ! The exchange-only product pass is planned on the exchange tiles
         ! (trc_bin_tiles, GRADIENT PRODUCT TEST): tile pairs whose every
         ! quartet the screen kernel's own test would reject are never
         ! launched, so the survivors and the gradient are unchanged. Only
         ! with that test (kmarg > 0, which excludes a pair table, a Coulomb
         ! term and the single-block passes) and not for a skeleton plan.
         ! `dsh` is device-resident here, as bin_tiles_reach needs.
         kmarg = grad_screen_kmargin(launch, ptab, cnt_j, cnt_k)
         tiled = kmarg > 0.0_dp .and. quartets%tiles%built .and. bin_tiles_requested()
         if (tiled) tiled = quartets%tiles%nbas == pairs%nbas
         if (tiled) then
            call bin_tiles_reach(quartets%tiles, dsh, kmarg)
            call bin_tiles_plan(quartets%tiles, plan, b, launch%thresh, quartets%bin_pbase)
            ! The gradient has kernels for canonical classes only, and the
            ! tile planner writes the walk order.
            call plan%canonicalise()
         else
            call plan%build(b, launch%thresh, quartets%bin_pbase, .false., canonical=.true.)
         end if
      end if
      launch%nwork = plan%nwork
      launch%nkept = 0
      if (plan%nwork == 0) then
         call plan%release()
         return
      end if
      call plan%sort_by_class(GCLASS_RADIX)

      ! The kernels read the segment's orbit weight themselves, so one launch
      ! still covers a whole class run. A plan with no weights -- every
      ! non-skeleton build -- is handed an array of ones rather than a branch
      ! in the kernels' per-segment prologue, exactly as the Fock launcher
      ! does it (binkernel_fock_bins). AFTER the sort, for the same reason:
      ! sort_by_class folds nint(2*sW) into its key whenever sW is allocated,
      ! and an unweighted plan has to keep the segment order it has today.
      if (.not. allocated(plan%sW)) then
         allocate (plan%sW(plan%nseg))
         plan%sW = 1.0_dp
      end if

      !$acc enter data copyin(plan%sA, plan%sNB, plan%sOA, plan%sOB, plan%sPA, plan%sPB, &
      !$acc                   plan%sSA, plan%sSB, plan%sD, plan%sW, plan%sOff)
      allocate (ptab%gp(3, natm, GRAD_NPRIV, ncol))
      !$acc enter data create(ptab%gp)
      do concurrent(gcol=1:ncol, gs=1:GRAD_NPRIV, ga=1:natm, gc=1:3)
         ptab%gp(gc, ga, gs, gcol) = 0.0_dp
      end do
      if (allocated(ptab%pl)) then
         !$acc enter data copyin(ptab%pstart, ptab%pl, ptab%pr, ptab%pj, ptab%pk)
      end if
      call grad_classes(plan, b, pairs, quartets, launch, dsh, dmat, ptab)
      if (allocated(ptab%pl)) then
         !$acc exit data delete(ptab%pstart, ptab%pl, ptab%pr, ptab%pj, ptab%pk)
      end if
      ! Sum the copies into grad, on the device (grad is already there:
      ! eri_gradient's enter data).
      do concurrent(gcol=1:ncol, ga=1:natm, gc=1:3) local(gsum, gs)
         gsum = 0.0_dp
         do gs = 1, GRAD_NPRIV
            gsum = gsum + ptab%gp(gc, ga, gs, gcol)
         end do
         grad(gc, ga, gcol) = grad(gc, ga, gcol) + gsum
      end do
      !$acc exit data delete(ptab%gp)
      deallocate (ptab%gp)
      !$acc exit data delete(plan%sA, plan%sNB, plan%sOA, plan%sOB, plan%sPA, plan%sPB, &
      !$acc                  plan%sSA, plan%sSB, plan%sD, plan%sW, plan%sOff)
      call plan%release()
   end subroutine grad_bins

   subroutine grad_terms(launch, ptab, cnt_j, cnt_k)
      !! Which terms a launch has, so the screen counts the density blocks of
      !! those only (the module's SCREENING paragraph). A pair table has a
      !! term when any pair of the sweep gives it a weight: one survivor list
      !! serves every column and pair, so a term absent from all of them is
      !! the only one that may be dropped. `launch%grad_all_blocks` (a test
      !! hook) forces both.
      type(trc_bin_launch_t), intent(in) :: launch
      type(trc_grad_pairtab_t), intent(in) :: ptab
      logical, intent(out) :: cnt_j, cnt_k
      if (allocated(ptab%pl)) then
         cnt_j = any(ptab%pj /= 0.0_dp)
         cnt_k = any(ptab%pk /= 0.0_dp)
      else
         cnt_j = launch%jfac /= 0.0_dp
         cnt_k = launch%kfac /= 0.0_dp
      end if
      if (launch%grad_all_blocks) then
         cnt_j = .true.
         cnt_k = .true.
      end if
   end subroutine grad_terms

   pure function grad_k_margin_of(ndens) result(m)
      !! The margin of the exchange-only product screen for a density count:
      !! GRAD_K_PRODUCT_MARGIN for RHF, a quarter of it for UHF (the module's
      !! paragraph on the MD-route exchange pass: UHF's Gamma_K constant in P is four times
      !! RHF's, so the same Gamma bound needs a quarter of the margin).
      integer, intent(in) :: ndens
      real(dp) :: m
      m = GRAD_K_PRODUCT_MARGIN
      if (ndens == 2) m = 0.25_dp*GRAD_K_PRODUCT_MARGIN
   end function grad_k_margin_of

   function grad_screen_kmargin(launch, ptab, cnt_j, cnt_k) result(kmarg)
      !! The `kmarg` the screen pass is given: the product test's margin for
      !! the exchange-only launch behind the MD Coulomb gradient
      !! (`launch%grad_k_product`, set by eri_gradient; not inferred from
      !! jfac = 0, which the long-range pass of a range-separated hybrid and a
      !! K-only caller have too), zero (the single-block test) otherwise.
      !! Zero too for a pair table (the
      !! parameter's comment says why) and under the test hook
      !! `launch%grad_k_single`, which keeps the single-block exchange screen
      !! as the comparison the product test is judged against.
      type(trc_bin_launch_t), intent(in) :: launch
      type(trc_grad_pairtab_t), intent(in) :: ptab
      logical, intent(in) :: cnt_j, cnt_k
      real(dp) :: kmarg
      kmarg = 0.0_dp
      if (.not. launch%grad_k_product) return
      if (allocated(ptab%pl) .or. launch%grad_k_single .or. launch%grad_all_blocks) return
      if (cnt_k .and. .not. cnt_j) kmarg = grad_k_margin_of(launch%ndens)
   end function grad_screen_kmargin

   subroutine grad_classes(plan, b, pairs, quartets, launch, dsh, dmat, ptab)
      !! Ordered survivor compaction for one class run [c0, c1] of the class-sorted plan.
      !! `rysg_screen_dispatch` builds a dense (seg, iab, icd) survivor list, then
      !! `rysg_compact_dispatch` runs over exactly those survivors (technique:
      !! scripts/gen_rys_grad.py screen_and_compact_text; dispatchers:
      !! scripts/gen_rys_grad_dispatch.py).
      !!
      !! MPI ranks take a contiguous slice of the class's segment range, not an interleaved
      !! stride, so every work item runs once and the summed gradient is unchanged. A slice
      !! stays segment-contiguous, so the screen pass's RUNLEN=32 chunks keep a shared ket.
      !! Ranks must hold identical `dsh` (a tiled plan depends on the density). Load balance
      !! is not measured: MPI is outside today's validation. nranks=1 gives the whole range.
      !!
      !! Batching walks a rank's slice in segment-aligned batches of at most GRAD_COMPACT_CAP
      !! work items. A segment larger than that is walked in [w0, w1] windows.
      !!
      !! omega reaches only `rysg_compact_dispatch`, never the screen: the Schwarz bound
      !! stays valid for omega > 0 (pointwise larger), so the screen takes no omega.
      !!
      type(trc_bin_plan_t), intent(in) :: plan
      !! Sorted by class, its arrays already on the device.
      type(pair_bins_t), intent(in) :: b
      type(trc_shell_pairs_t), intent(in) :: pairs
      type(trc_pair_quartets_t), intent(in) :: quartets
      type(trc_bin_launch_t), intent(inout) :: launch
      !! `intent(inout)`: the screen pass's own survivor count is summed into
      !! launch%nkept here, which is what the oracle's "the skeleton plan is
      !! smaller than the full one" assertion reads (eri%nkept). It is the
      !! atomic counter this pass already copies back per batch, so it costs
      !! nothing -- unlike the Fock path's count_kept, which is a whole extra
      !! pass and stays behind TRC_KEPT_STATS.
      real(dp), intent(in)    :: dsh(pairs%nbas, pairs%nbas)
      real(dp), intent(in)    :: dmat(launch%ndens, launch%nao, launch%nao)
      type(trc_grad_pairtab_t), intent(inout) :: ptab
      !! `gp` holds the lane-private gradient copies grad_bins sums into grad,
      !! one set per column. With pairs (`pl` allocated) the pair-table
      !! kernels run instead of the RHF/UHF ones.

      integer :: c0, c1, key, nseg, nseg_run, seg_lo, seg_hi, b0, b1
      integer, allocatable :: out_seg(:), out_iab(:), out_icd(:)
      integer :: nmax
      logical :: cnt_j, cnt_k
      real(dp) :: kmarg
      integer(int64) :: w0, w1, gend, nout
      integer(int64) :: ctr(1)
      !! A 1-element array, not a bare scalar: nvfortran's mem:separate
      !! present-table lookup for an atomic-capture target threaded through
      !! two subroutine layers hangs on a bare scalar here (same finding as
      !! the (ps|ss) prototype's own ctr).

      call grad_terms(launch, ptab, cnt_j, cnt_k)
      if (.not. (cnt_j .or. cnt_k)) return
      kmarg = grad_screen_kmargin(launch, ptab, cnt_j, cnt_k)

      nseg = plan%nseg
      c0 = 1
      do while (c0 <= nseg)
         key = plan%class_key(c0, GCLASS_RADIX)
         c1 = c0
         do while (c1 < nseg)
            if (plan%class_key(c1 + 1, GCLASS_RADIX) /= key) exit
            c1 = c1 + 1
         end do
         if (.not. rysg_has_class(key)) error stop &
            "terco: grad_bins met a class the build did not generate a gradient kernel for"
         nseg_run = c1 - c0 + 1
         seg_lo = c0 + int((int(launch%rank, int64)*int(nseg_run, int64))/int(launch%nranks, int64))
         seg_hi = c0 + int((int(launch%rank + 1, int64)*int(nseg_run, int64))/int(launch%nranks, int64)) - 1

         b0 = seg_lo
         do while (b0 <= seg_hi)
            b1 = b0
            do while (b1 < seg_hi)
               if (plan%sOff(b1 + 2) - plan%sOff(b0) > GRAD_COMPACT_CAP) exit
               b1 = b1 + 1
            end do

            ! Batches of more than one segment are at most GRAD_COMPACT_CAP
            ! work items by construction, so this inner loop runs more than
            ! once only for a single segment larger than that.
            w0 = plan%sOff(b0) + 1
            gend = plan%sOff(b1 + 1)
            do while (w0 <= gend)
               w1 = min(gend, w0 + GRAD_COMPACT_CAP - 1)
               nmax = int(w1 - w0 + 1)
               allocate (out_seg(nmax), out_iab(nmax), out_icd(nmax))
               ctr(1) = 0_int64
               !$acc enter data create(out_seg, out_iab, out_icd) copyin(ctr)
               call rysg_screen_dispatch(key, b0, b1, w0, w1, nseg, plan%sOff, plan%sA, plan%sNB, &
                                         plan%sOA, plan%sOB, plan%sPA, plan%sPB, plan%sD, &
                                         b%npair, b%sp_i, b%sp_j, b%sp_q, launch%thresh, cnt_j, cnt_k, kmarg, dsh, pairs%nbas, &
                                         pairs%sh_at, out_seg, out_iab, out_icd, nmax, ctr)
               !$acc update host(ctr)
               nout = min(ctr(1), int(nmax, int64))
               launch%nkept = launch%nkept + nout  ! this rank's survivors (trc_eri_t%nkept)
               if (allocated(ptab%pl)) then
                  call rysg_pairs_dispatch(key, nout, out_seg, out_iab, out_icd, nseg, plan%sA, plan%sNB, &
                                           plan%sOA, plan%sOB, plan%sPA, plan%sPB, plan%sSA, plan%sSB, &
                                           plan%sD, plan%sW, &
                                           b%npair, b%sp_i, b%sp_j, b%sp_q, &
                                           launch%thresh*1.0e-3_dp*launch%pcut_scale, launch%omega, &
                                           pairs%nbas, launch%nao, pairs%ao_off, pairs%sh_at, pairs%natm, &
                                           quartets%nqp, quartets%z, quartets%c, quartets%a, &
                                           quartets%px, quartets%py, quartets%pz, &
                                           quartets%ax, quartets%ay, quartets%az, &
                                           quartets%abx, quartets%aby, quartets%abz, quartets%n, &
                                           launch%ndens, dmat, ptab%ncb, ptab%pstart, ptab%pl, ptab%pr, &
                                           ptab%pj, ptab%pk, GRAD_NPRIV, ptab%gp)
               else
                  call rysg_compact_dispatch(key, nout, out_seg, out_iab, out_icd, nseg, plan%sA, plan%sNB, &
                                             plan%sOA, plan%sOB, plan%sPA, plan%sPB, plan%sSA, plan%sSB, &
                                             plan%sD, plan%sW, &
                                             b%npair, b%sp_i, b%sp_j, b%sp_q, launch%thresh*1.0e-3_dp*launch%pcut_scale, &
                                             launch%jfac, launch%kfac, launch%omega, pairs%nbas, launch%nao, &
                                             pairs%ao_off, pairs%sh_at, pairs%natm, &
                                             quartets%nqp, quartets%z, quartets%c, quartets%a, &
                                             quartets%px, quartets%py, quartets%pz, &
                                             quartets%ax, quartets%ay, quartets%az, &
                                             quartets%abx, quartets%aby, quartets%abz, quartets%n, &
                                             launch%ndens, dmat, GRAD_NPRIV, ptab%gp)
               end if
               !$acc exit data delete(out_seg, out_iab, out_icd, ctr)
               deallocate (out_seg, out_iab, out_icd)
               w0 = w1 + 1
            end do
            b0 = b1 + 1
         end do
         c0 = c1 + 1
      end do
   end subroutine grad_classes

end module trc_grad
