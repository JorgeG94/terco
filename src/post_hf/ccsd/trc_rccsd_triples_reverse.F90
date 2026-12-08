!
! The (T) response of closed-shell RI-CCSD(T) on the DEVICE: one reverse-mode pass over the occupied-driven (T)
! (trc_rccsd_triples_ijk), in the same U frames, the same A' slice cache, the same B' table (tvb) and the same runs of k as
! the energy. It returns what the host reference (trc_rccsd_triples_response) returns, in the same type: E(T), the
! adjoints t1bar, t2bar, b_oo_bar, b_ov_bar, b_vv_bar, the Lambda sources, the (T) increment of g3 and the (T) density.
! The equations and their meaning are in the header of the host reference; this one is about how they are laid out.
!
! ONE PASS. For an occupied triple (i,j,k), i >= j >= k, the forward products of the energy fill the frames U1, U2, U3 of
! the tile (rccsd_triples_ijk_run_products, the same call). Then, for the triples of the tile:
!
!   point kernel   one `do concurrent` over the flattened (p,q,r,triple) index: W and V at the six permutations of the point,
!                  R(W) and R(W + V) over the denominator D, and four values written at the point: Wbar = c R(2W + V)/D,
!                  Vbar = c R(W)/D, the energy term c (W + V) R(W)/D and its derivative with respect to D. (The energy of
!                  the response is summed over all of (p,q,r), where the forward energy kernel takes p >= q >= r.)
!   sums           the energy, dE/dD summed over the point (the diagonal of the oo density) and over each virtual index
!                  (the diagonal of the vv density) by matrix-vector products with a vector of ones, then one small kernel
!   V adjoints     Vbar contracted with t1 and with ovov: matrix-vector products into per-triple buffers, then one kernel per
!                  role of V with ONE writer per element of ovovbar and t1bar (the three roles of V are separate launches:
!                  their blocks coincide when two occupied indices are equal). The sums and these products are launched per
!                  TILE, not per triple (strided-batched GEMMs, the stride the size of one triple's block, and two kernels):
!                  a few launches a tile where one call each per triple is some 14 times the number of triples
!   Ubar           Wbar in the three frames, written over the U frames (they are not needed any more) by a kernel with one
!                  writer per element, the two merges of the i = j and j = k cases included: array m at (x,y,z) is the sum of
!                  Wbar(x,y,z) (frame 1), Wbar(x,z,y) (frame 2) and Wbar(z,x,y) (frame 3) over the frames the array map
!                  assigns to m. No atomics anywhere.
!   Abar, Bbar     each forward product has two reverse products. Over a run k = k0..kb at one (i,j) they are wide GEMMs
!                  like the forward ones: Abar(slot) += Ubar(run) B'^T is one call with contraction length nv nk, and
!                  tvbbar += A'^T Ubar(run) one call with n = nv nk (the transposed, short-m shape: m = nv + no). The two
!                  per-triple products of A2'(k) are one call each per triple.
!
! ABAR CACHE. Every slot of the slice cache has an adjoint array of its size (`abar`), accumulated while the slice is cached.
! When a slot is rebuilt for another slice (the cache evicts it inside `rccsd_triples_ijk_pin_block`) or at the end, its
! adjoint is flushed: for a slot of layout 2 first with x and y exchanged, then
!
!     b_ov_bar(o,x;P) += sum_{y f} Abar(x,y,f) b_vv(y f;P)      b_vv_bar(y f;P) += sum_x Abar(x,y,f) b_ov(o,x;P)
!     t2bar(m,o,y,x)  += Abar(x,y,nv+m)
!
! and the adjoint is zeroed. Flushes are linear, so the two layouts of an orbital, or a slice evicted and built again,
! flush separately; the flushes are as many as the builds. The flush is found after the pin of a block triple (the slot
! holding a slice other than the one its adjoint belongs to), so the helpers of the energy are used as they are.
!
! B' ADJOINTS. The B' products of a run are written at the positions of tvb2 (for the products whose B' is read as
! tvb2(:,:,k,j)) or of tvb: `tvbbar2` and `tvbbar` accumulate them separately and are merged at the end, as the adjoint of
! tvb(:,:,o2,o3) = tvbbar(:,:,o2,o3) + tvbbar2(:,:,o3,o2). Its rows f give t2bar(o3,o2,w,f), its rows nv + m the adjoint of
! ooov, which with ovovbar becomes b_oo_bar and b_ov_bar by four GEMMs. No array of the pass has the shape (o,v,v,v) but
! the slice cache and its adjoint, which the plan sizes as the energy sizes its own.
!
! OFF-DIAGONAL DENSITY. The invariance identity of the host reference: the rotation numerators from the adjoints by
! GEMMs on the device, the elements from them on the host. The pairs closer than `direct_threshold` are NOT computed here
! (the direct form of the near-degenerate pairs is a later step): their elements are left at zero, and `n_direct_oo`,
! `n_direct_vv` of the result count them, with a warning in the log. `direct_vs_invariance` is 0.
!
! DEVICE MEMORY, doubles: what the energy plan holds (tvb and tvb2, the slots, the Q tile of 3 nv^3 T, vm, vt, bo, ...) plus
! the adjoints of the slots (one slice each), tvbbar and tvbbar2, four cubes nv^3 T (Wbar, Vbar, the energy term and its D
! derivative), the V-adjoint and sum buffers, t2bar, ovovbar, ooovbar (o^3 v), t1bar and the b adjoints of the three
! blocks (v^2 naux the largest). `rccsd_triples_reverse_bytes` counts them; `init` refuses a plan that does not fit under the
! least slot count (4, or 2 no) by name, before anything is allocated. Every GEMM dimension is checked below 2^31 - 1
! (`rccsd_triples_reverse_gemm_limit`), also by name.
!
! RESIDENCY AND RANKS. As the energy: `ints` and `amps` current on the device, one part (the response is not split over
! ranks here). The kernels and their item routines take every array as an explicit-shape or assumed-size dummy and name
! no `x%component`.
#include "inc/trc_dc_index.inc"

module trc_rccsd_triples_reverse
   use pic_types, only: dp, int64
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_si, only: si_string
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_dev_options_t
   use trc_rccsd_triples_ijk, only: trc_rccsd_triples_ijk_scratch_t, rccsd_triples_ijk_pack_tvb, &
                                    rccsd_triples_ijk_reset_slice_cache, rccsd_triples_ijk_pin_block, &
                                    rccsd_triples_ijk_run_products, rccsd_triples_ijk_gather_v, &
                                    rccsd_triples_ijk_gather_bo, rccsd_triples_ijk_tvb2_pos, &
                                    rccsd_triples_ijk_block_first, rccsd_triples_ijk_block_last, &
                                    rccsd_triples_ijk_canonical_index
   use trc_rccsd_triples_response, only: trc_rccsd_triples_response_t, RCCSD_TRIPLES_RESPONSE_DIRECT_GAP, &
                                         RCCSD_TRIPLES_RESPONSE_MIN_GAP, rccsd_triples_response_finite, &
                                         rccsd_triples_response_clear
   implicit none
   private

   public :: trc_rccsd_triples_reverse_options_t, trc_rccsd_triples_reverse_scratch_t
   public :: rccsd_triples_reverse_run, rccsd_triples_reverse_run_scratch
   public :: rccsd_triples_reverse_bytes, rccsd_triples_reverse_triple_bytes, rccsd_triples_reverse_min_bytes
   public :: rccsd_triples_reverse_gemm_limit

   integer(int64), parameter :: DEFAULT_BUDGET = 2147483648_int64  !! bytes of the cubes of a tile when `budget_bytes` is 0
   integer(int64), parameter :: INT32_MAX = 2147483647_int64

   type :: trc_rccsd_triples_reverse_options_t
      !! Plain values only
      integer(int64) :: budget_bytes = 0   !! bytes the cubes of a tile may take (7 nv^3 doubles a triple); 0 means 2 GiB
      integer(int64) :: tile_triples = 0   !! triples per tile; above 0 it replaces the budget (tests)
      integer(int64) :: slice_bytes = 0    !! bytes of cached slices (each with its adjoint); 0 sizes them from the free memory
      real(dp) :: direct_threshold = RCCSD_TRIPLES_RESPONSE_DIRECT_GAP
      !! a pair with |e_p - e_q| below this is not computed by this pass (module header); at least
      !! `RCCSD_TRIPLES_RESPONSE_MIN_GAP`
      logical :: verbose = .false.         !! the summary: tiles, times, flops, rates
   end type trc_rccsd_triples_reverse_options_t

   type :: trc_rccsd_triples_reverse_scratch_t
      !! The device arrays of one reverse pass and the plan they were sized for, see the module header
      type(error_t) :: status   !! set by `init`: a refusal leaves its message here and the type empty
      type(trc_rccsd_triples_ijk_scratch_t) :: ts  !! the energy's plan: slice cache, B', the Q tile, the V gathers
      integer :: no = 0
      integer :: nv = 0
      integer :: naux = 0
      integer :: stamp = 0                  !! `ints%stamp` of the integrals `init` planned for
      integer(int64) :: bytes = 0           !! device bytes of everything the plan holds
      integer(int64) :: ntiles = 0
      integer(int64) :: nflush = 0          !! slot adjoints flushed in the last run
      real(dp) :: direct_threshold = RCCSD_TRIPLES_RESPONSE_DIRECT_GAP
      real(dp) :: seconds_point = 0.0_dp, seconds_sums = 0.0_dp, seconds_abar = 0.0_dp, seconds_bbar = 0.0_dp
      real(dp) :: seconds_flush = 0.0_dp, seconds_final = 0.0_dp
      real(dp) :: flops_abar = 0.0_dp, flops_bbar = 0.0_dp
      integer, allocatable :: abar_key(:)   !! the slice key (orbital, layout) each slot's adjoint belongs to, 0 for none
      real(dp), allocatable :: abar(:)      !! adjoints of the slots, (nv, nv, nv + no, nslot)
      real(dp), allocatable :: tvbbar(:)    !! (nv + no, nv, no, no), adjoint at the positions of tvb
      real(dp), allocatable :: tvbbar2(:)   !! the same at the positions of tvb2
      real(dp), allocatable :: wb(:)        !! Wbar, (nv^3, ncap)
      real(dp), allocatable :: vb(:)        !! Vbar
      real(dp), allocatable :: ec(:)        !! the energy term at each point
      real(dp), allocatable :: dd(:)        !! its derivative with respect to D
      real(dp), allocatable :: ones(:)      !! nv^2 ones
      real(dp), allocatable :: red(:)       !! (nv, 4, ncap): sums of ec and of dd over the point and over each position
      real(dp), allocatable :: hs(:)        !! (nv, nv, ncap) scratch of the sums over two indices
      real(dp), allocatable :: m2c(:)       !! (nv, nv, ncap): the V operand of role 2, ovov(i,:,k,:), of each triple, packed
      real(dp), allocatable :: ovb(:)       !! (nv, nv, 3, ncap): Vbar contracted with t1, the three roles
      real(dp), allocatable :: tb(:)        !! (nv, 3, ncap): Vbar contracted with ovov, the three roles
      real(dp), allocatable :: rows(:)      !! (nv, naux): the b_ov rows of a flushed slot
      real(dp), allocatable :: etrip(:)     !! energy of each triple of the tile, ncap
      real(dp), allocatable :: dsum(:)      !! dE/dD summed over each triple of the tile, ncap
      real(dp), allocatable :: gvd(:)       !! (nv): minus the diagonal of the vv density, summed over the triples
      real(dp), allocatable :: t1bar(:)     !! (no, nv)
      real(dp), allocatable :: t2bar(:)     !! (no, no, nv, nv)
      real(dp), allocatable :: ovovbar(:)   !! (no, nv, no, nv)
      real(dp), allocatable :: ooovbar(:)   !! (no, no, no, nv)
      real(dp), allocatable :: b_oo_bar(:)  !! (no^2, naux)
      real(dp), allocatable :: b_ov_bar(:)  !! (no nv, naux)
      real(dp), allocatable :: b_vv_bar(:)  !! (nv^2, naux)
      real(dp), allocatable :: ao(:)        !! (no, no): A_occ of the invariance identity
      real(dp), allocatable :: av(:)        !! (nv, nv): A_vir
   contains
      procedure :: init => scratch_init
      procedure :: release => scratch_release
   end type trc_rccsd_triples_reverse_scratch_t

contains

   pure function rccsd_triples_reverse_triple_bytes(nv) result(bytes)
      !! Bytes of the cubes of one occupied triple, 56 nv^3 (Q and the Ubar frames: 3, Wbar, Vbar, the energy term and its D
      !! derivative: 4 more): the least a budget must hold
      integer, intent(in) :: nv
      integer(int64) :: bytes

      bytes = 56_int64*nv*nv*nv
   end function rccsd_triples_reverse_triple_bytes

   pure function reverse_extra_bytes(no, nv, naux, ncap) result(bytes)
      !! The device bytes of the arrays of this pass that the energy's plan does not hold (the slot adjoints are counted
      !! with the slots)
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(in) :: ncap
      integer(int64) :: bytes

      integer(int64) :: o, v, o2, v2, v3, kk

      o = no
      v = nv
      o2 = o*o
      v2 = v*v
      v3 = v2*v
      kk = v + o
      bytes = 8_int64*(2_int64*kk*v*o2 + 4_int64*v3*ncap + v2 + 2_int64*v2*ncap + 4_int64*v*ncap + 3_int64*v2*ncap + &
                       3_int64*v*ncap + v*naux + 2_int64*ncap + v + o*v + o2*v2 + o2*v2 + o2*o*v + o2*naux + o*v*naux + &
                       v2*naux + o2 + v2)
   end function reverse_extra_bytes

   pure function forward_bytes(no, nv, naux, ncap) result(bytes)
      !! The device bytes of the energy's plan but the slots: B' and its transpose, the Q tile, bo, the row and column
      !! sums, the V gathers, the per-triple energies and the integer tables (trc_rccsd_triples_ijk, DEVICE MEMORY)
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(in) :: ncap
      integer(int64) :: bytes

      integer(int64) :: v, o

      v = nv
      o = no
      bytes = 8_int64*(2_int64*(v + o)*v*o*o + 3_int64*v*v*v*ncap + v*naux + v*v*ncap + 3_int64*v*v*ncap + &
                       4_int64*v*ncap + ncap) + 28_int64*ncap
   end function forward_bytes

   pure function rccsd_triples_reverse_bytes(no, nv, naux, ncap, nslot) result(bytes)
      !! The device bytes of a reverse pass with tiles of `ncap` occupied triples and `nslot` slices cached, each with its
      !! adjoint: what `init` checks against the free memory, and what it logs as the device scratch
      integer, intent(in) :: no, nv, naux, nslot
      integer(int64), intent(in) :: ncap
      integer(int64) :: bytes

      bytes = forward_bytes(no, nv, naux, ncap) + reverse_extra_bytes(no, nv, naux, ncap) + &
              2_int64*nslot*8_int64*nv*nv*(nv + no)
   end function rccsd_triples_reverse_bytes

   pure function rccsd_triples_reverse_min_bytes(no, nv, naux) result(bytes)
      !! The least device memory a reverse pass can run in: one triple a tile and the least slot count, min(4, 2 no)
      integer, intent(in) :: no, nv, naux
      integer(int64) :: bytes

      bytes = rccsd_triples_reverse_bytes(no, nv, naux, 1_int64, min(4, 2*no))
   end function rccsd_triples_reverse_min_bytes

   function rccsd_triples_reverse_gemm_limit(no, nv, naux, ncap) result(why)
      !! Empty when every dimension a GEMM of the pass takes (m, n, k and the leading dimensions, all default integers)
      !! is below 2^31 - 1, else the first one that is not, by name. The sizes of the arrays themselves are 64-bit
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(in) :: ncap
      character(len=:), allocatable :: why

      integer, parameter :: NDIM = 9
      character(len=48), parameter :: NAME(NDIM) = [character(len=48) :: "nv^2 (slice rows)", "nv + no (slice columns)", &
         "nv times the run of k (wide GEMM columns)", "no^2", "no nv (b_ov rows)", "no nv^2 (t2 contraction of A_occ)", &
         "no naux (b_oo contraction of A_occ)", "nv naux (b_ov, b_vv contraction)", "naux"]
      integer(int64) :: dims(NDIM)
      integer(int64) :: o, v, nk
      integer :: n

      o = no
      v = nv
      nk = max(min(ncap, o), 1_int64)
      dims = [v*v, v + o, v*nk, o*o, o*v, o*v*v, o*naux, v*naux, int(naux, int64)]
      why = ""
      do n = 1, NDIM
         if (dims(n) > INT32_MAX) then
            why = trim(NAME(n))//" = "//to_string(dims(n))//" would pass 2^31-1"
            return
         end if
      end do
   end function rccsd_triples_reverse_gemm_limit

   subroutine scratch_init(this, ints, opts)
      ! ---------------------------------------------------------------------
      ! the scratch
      ! ---------------------------------------------------------------------
      !! Plans the tile and the slice cache with their adjoints and maps the arrays; a refusal is in `this%status` and
      !! leaves the type empty, with nothing allocated
      class(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_reverse_options_t), intent(in) :: opts

      type(trc_rccsd_triples_dev_options_t) :: dopts
      character(len=:), allocatable :: why
      integer(int64) :: no, nv, naux, budget, per_triple, ncap, ntotal
      integer :: ierr, nslot

      call this%release()
      call this%status%clear()
      if (ints%stamp == 0 .or. .not. allocated(ints%b_oo) .or. .not. allocated(ints%b_ov) .or. .not. allocated(ints%b_vv) .or. &
          .not. allocated(ints%ooov) .or. .not. allocated(ints%ovov) .or. .not. allocated(ints%eps_o) .or. &
          .not. allocated(ints%eps_v)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: the integral blocks are empty (no successful build)")
         return
      end if
      if (ints%no < 1 .or. ints%nv < 1) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: no occupied or no virtual orbitals: no triples")
         return
      end if
      if (opts%budget_bytes < 0 .or. opts%tile_triples < 0 .or. opts%slice_bytes < 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: a negative budget or tile size")
         return
      end if
      if (.not. opts%direct_threshold >= RCCSD_TRIPLES_RESPONSE_MIN_GAP) then
         ! below this a degenerate pair is divided by a gap of zero or of round-off size
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: direct_threshold must be at least "// &
                              to_string(RCCSD_TRIPLES_RESPONSE_MIN_GAP, "es8.1"))
         return
      end if
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      ntotal = no*(no + 1)*(no + 2)/6
      per_triple = rccsd_triples_reverse_triple_bytes(ints%nv)
      budget = merge(opts%budget_bytes, max(DEFAULT_BUDGET, per_triple), opts%budget_bytes > 0)
      if (opts%tile_triples > 0) then
         ncap = min(opts%tile_triples, ntotal)
      else
         ncap = min(budget/per_triple, ntotal)
      end if
      if (ncap < 1) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: the budget of "//to_string(budget)// &
                              " bytes does not hold one occupied triple ("//to_string(per_triple)//" bytes of cubes)")
         return
      end if
      why = rccsd_triples_reverse_gemm_limit(ints%no, ints%nv, ints%naux, ncap)
      if (len(why) > 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: a GEMM dimension of the pass: "//why//" ("// &
                              to_string(ints%no)//" occupied, "//to_string(ints%nv)//" virtual, "//to_string(ints%naux)// &
                              " auxiliary)")
         return
      end if
      ! the energy's plan, with the adjoints of the slots and the other arrays of this pass counted into it: the slice
      ! cache takes what the free memory leaves, and the whole is checked against it before anything is allocated
      dopts%tile_triples = ncap
      dopts%slice_bytes = opts%slice_bytes
      call this%ts%init(ints, dopts, extra_bytes=reverse_extra_bytes(ints%no, ints%nv, ints%naux, ncap), slot_copies=2)
      if (this%ts%status%has_error()) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: "//this%ts%status%get_message()// &
                              " (the reverse pass needs at least "//to_string(rccsd_triples_reverse_min_bytes(ints%no, ints%nv, &
                              ints%naux))//" bytes: one triple a tile and "//to_string(min(4, 2*ints%no))//" slices cached)")
         call this%ts%release()
         return
      end if
      nslot = this%ts%nslot
      this%no = ints%no
      this%nv = ints%nv
      this%naux = ints%naux
      this%direct_threshold = opts%direct_threshold
      call allocate_arrays(this, ints%no, ints%nv, ints%naux, ncap, nslot, ierr)
      if (ierr /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: the host arrays of the plan could not be allocated")
         call scratch_free(this)
         return
      end if
      !$acc enter data create(this%abar, this%tvbbar, this%tvbbar2, this%wb, this%vb, this%ec, this%dd, this%ones, this%red, &
      !$acc                   this%hs, this%m2c, this%ovb, this%tb, this%rows, this%etrip, this%dsum, this%gvd, this%t1bar, &
      !$acc                   this%t2bar, this%ovovbar, this%ooovbar, this%b_oo_bar, this%b_ov_bar, this%b_vv_bar, this%ao, this%av)
      this%stamp = ints%stamp
      this%bytes = this%ts%bytes
   end subroutine scratch_init

   subroutine allocate_arrays(this, no, nv, naux, ncap, nslot, ierr)
      !! The arrays of the pass on the host (their device copies are mapped by the caller)
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: this
      integer, intent(in) :: no, nv, naux, nslot
      integer(int64), intent(in) :: ncap
      integer, intent(out) :: ierr

      integer(int64) :: o, v, kk

      o = no
      v = nv
      kk = v + o
      ierr = 0
      allocate (this%abar_key(nslot), stat=ierr)
      if (ierr == 0) allocate (this%abar(nslot*v*v*kk), stat=ierr)
      if (ierr == 0) allocate (this%tvbbar(kk*v*o*o), stat=ierr)
      if (ierr == 0) allocate (this%tvbbar2(kk*v*o*o), stat=ierr)
      if (ierr == 0) allocate (this%wb(v*v*v*ncap), stat=ierr)
      if (ierr == 0) allocate (this%vb(v*v*v*ncap), stat=ierr)
      if (ierr == 0) allocate (this%ec(v*v*v*ncap), stat=ierr)
      if (ierr == 0) allocate (this%dd(v*v*v*ncap), stat=ierr)
      if (ierr == 0) allocate (this%ones(v*v), stat=ierr)
      if (ierr == 0) allocate (this%red(v*4*ncap), stat=ierr)
      if (ierr == 0) allocate (this%hs(v*v*ncap), stat=ierr)
      if (ierr == 0) allocate (this%m2c(v*v*ncap), stat=ierr)
      if (ierr == 0) allocate (this%ovb(v*v*3*ncap), stat=ierr)
      if (ierr == 0) allocate (this%tb(v*3*ncap), stat=ierr)
      if (ierr == 0) allocate (this%rows(v*naux), stat=ierr)
      if (ierr == 0) allocate (this%etrip(ncap), stat=ierr)
      if (ierr == 0) allocate (this%dsum(ncap), stat=ierr)
      if (ierr == 0) allocate (this%gvd(v), stat=ierr)
      if (ierr == 0) allocate (this%t1bar(o*v), stat=ierr)
      if (ierr == 0) allocate (this%t2bar(o*o*v*v), stat=ierr)
      if (ierr == 0) allocate (this%ovovbar(o*v*o*v), stat=ierr)
      if (ierr == 0) allocate (this%ooovbar(o*o*o*v), stat=ierr)
      if (ierr == 0) allocate (this%b_oo_bar(o*o*naux), stat=ierr)
      if (ierr == 0) allocate (this%b_ov_bar(o*v*naux), stat=ierr)
      if (ierr == 0) allocate (this%b_vv_bar(v*v*naux), stat=ierr)
      if (ierr == 0) allocate (this%ao(o*o), stat=ierr)
      if (ierr == 0) allocate (this%av(v*v), stat=ierr)
   end subroutine allocate_arrays

   subroutine scratch_free(this)
      !! Frees what is allocated; the device copies only for the arrays `init` mapped (all or none)
      class(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: this

      if (this%stamp /= 0) then
         !$acc exit data delete(this%abar, this%tvbbar, this%tvbbar2, this%wb, this%vb, this%ec, this%dd, this%ones, this%red, &
         !$acc                  this%hs, this%m2c, this%ovb, this%tb, this%rows, this%etrip, this%dsum, this%gvd, this%t1bar, &
         !$acc                  this%t2bar, this%ovovbar, this%ooovbar, this%b_oo_bar, this%b_ov_bar, this%b_vv_bar, this%ao, &
         !$acc                  this%av)
      end if
      if (allocated(this%abar_key)) deallocate (this%abar_key)
      if (allocated(this%abar)) deallocate (this%abar)
      if (allocated(this%tvbbar)) deallocate (this%tvbbar)
      if (allocated(this%tvbbar2)) deallocate (this%tvbbar2)
      if (allocated(this%wb)) deallocate (this%wb)
      if (allocated(this%vb)) deallocate (this%vb)
      if (allocated(this%ec)) deallocate (this%ec)
      if (allocated(this%dd)) deallocate (this%dd)
      if (allocated(this%ones)) deallocate (this%ones)
      if (allocated(this%red)) deallocate (this%red)
      if (allocated(this%hs)) deallocate (this%hs)
      if (allocated(this%m2c)) deallocate (this%m2c)
      if (allocated(this%ovb)) deallocate (this%ovb)
      if (allocated(this%tb)) deallocate (this%tb)
      if (allocated(this%rows)) deallocate (this%rows)
      if (allocated(this%etrip)) deallocate (this%etrip)
      if (allocated(this%dsum)) deallocate (this%dsum)
      if (allocated(this%gvd)) deallocate (this%gvd)
      if (allocated(this%t1bar)) deallocate (this%t1bar)
      if (allocated(this%t2bar)) deallocate (this%t2bar)
      if (allocated(this%ovovbar)) deallocate (this%ovovbar)
      if (allocated(this%ooovbar)) deallocate (this%ooovbar)
      if (allocated(this%b_oo_bar)) deallocate (this%b_oo_bar)
      if (allocated(this%b_ov_bar)) deallocate (this%b_ov_bar)
      if (allocated(this%b_vv_bar)) deallocate (this%b_vv_bar)
      if (allocated(this%ao)) deallocate (this%ao)
      if (allocated(this%av)) deallocate (this%av)
      call this%ts%release()
      this%no = 0
      this%nv = 0
      this%naux = 0
      this%stamp = 0
      this%bytes = 0
   end subroutine scratch_free

   subroutine scratch_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: this

      call scratch_free(this)
   end subroutine scratch_release

   subroutine rccsd_triples_reverse_run(ints, amps, resp, status, opts, seconds)
      ! ---------------------------------------------------------------------
      ! the entry points
      ! ---------------------------------------------------------------------
      !! The (T) response on the device from the DEVICE copies of `ints` and `amps`, in the type of the host reference
      !! (`rccsd_triples_response_run` of trc_rccsd_triples_response, whose header says what each field is). Refused, with
      !! `resp` empty and the reason in `status`: the refusals of `init`, empty or mismatched inputs, and a result (E(T),
      !! an adjoint or the density) that is NaN or infinite
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(out) :: resp
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_reverse_options_t), intent(in), optional :: opts
      real(dp), intent(out), optional :: seconds  !! device wall seconds of the whole call

      type(trc_rccsd_triples_reverse_options_t) :: o
      type(trc_rccsd_triples_reverse_scratch_t) :: rs
      type(timer_type) :: clock
      type(trc_linalg_t) :: la

      if (present(seconds)) seconds = 0.0_dp
      if (present(opts)) o = opts
      call la%init(1)
      call clock%start()
      call rs%init(ints, o)
      if (rs%status%has_error()) then
         call status%set(ERROR_VALIDATION, rs%status%get_message())
      else
         call rccsd_triples_reverse_run_scratch(ints, amps, rs, la, resp, status)
         call la%sync()
         if (present(seconds)) seconds = clock%get_elapsed_time()
         if (o%verbose .and. .not. status%has_error()) call log_summary(ints, rs, resp%e_t, clock%get_elapsed_time())
      end if
      call rs%release()
      call la%release()
   end subroutine rccsd_triples_reverse_run

   subroutine rccsd_triples_reverse_run_scratch(ints, amps, rs, la, resp, status)
      !! One pass with a scratch that `rs%init` planned for these integrals; see `rccsd_triples_reverse_run`
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_triples_response_t), intent(out) :: resp
      type(error_t), intent(out) :: status

      character(len=:), allocatable :: why
      type(timer_type) :: clock
      real(dp), allocatable :: e_canon(:), d_canon(:)
      integer :: s, i, j, k, nt, ib, jb, kb, nblocks, k1, nvalid
      logical :: cached

      why = inputs_refusal(ints, amps, rs)
      if (len(why) > 0) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: "//why)
         return
      end if
      call start_run(ints, amps, rs, la)
      allocate (e_canon(rs%ts%ntotal), d_canon(rs%ts%ntotal))
      e_canon = 0.0_dp
      d_canon = 0.0_dp
      nblocks = (rs%no + rs%ts%nblock - 1)/rs%ts%nblock
      do ib = 1, nblocks
         do jb = 1, ib
            do kb = 1, jb
               call la%sync()
               call clock%start()
               call rccsd_triples_ijk_pin_block(ints, amps, rs%ts, la, ib, jb, kb, cached)
               if (.not. cached) then
                  call status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: the slice cache cannot hold the slices of a "// &
                                  "block triple ("//to_string(rs%ts%nslot)//" slots, blocks of "//to_string(rs%ts%nblock)//")")
                  return
               end if
               call flush_replaced(ints, rs, la)
               call la%sync()
               rs%seconds_flush = rs%seconds_flush + clock%get_elapsed_time()
               do i = rccsd_triples_ijk_block_first(rs%ts, ib), rccsd_triples_ijk_block_last(rs%ts, ib)
                  do j = rccsd_triples_ijk_block_first(rs%ts, jb), min(rccsd_triples_ijk_block_last(rs%ts, jb), i)
                     k = rccsd_triples_ijk_block_first(rs%ts, kb)
                     k1 = min(rccsd_triples_ijk_block_last(rs%ts, kb), j)
                     do while (k <= k1)
                        nt = int(min(rs%ts%ncap, int(k1 - k + 1, int64)))
                        do s = 1, nt
                           rs%ts%trip(:, s) = [i, j, k + s - 1]
                        end do
                        call tile_reverse(ints, amps, rs, la, nt, nvalid)
                        do s = 1, nvalid
                           e_canon(rccsd_triples_ijk_canonical_index(i, j, k + s - 1)) = rs%etrip(s)
                           d_canon(rccsd_triples_ijk_canonical_index(i, j, k + s - 1)) = rs%dsum(s)
                        end do
                        k = k + nt
                        rs%ntiles = rs%ntiles + 1
                     end do
                  end do
               end do
            end do
         end do
      end do
      call finish_run(ints, amps, rs, la, e_canon, d_canon, resp, status)
   end subroutine rccsd_triples_reverse_run_scratch

   function inputs_refusal(ints, amps, rs) result(why)
      !! Empty when the inputs can be used with the scratch, else the reason
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_reverse_scratch_t), intent(in) :: rs
      character(len=:), allocatable :: why

      why = ""
      if (rs%stamp == 0 .or. .not. allocated(rs%abar)) then
         why = "the scratch is not initialised"
      else if (ints%stamp == 0 .or. .not. allocated(ints%b_oo) .or. .not. allocated(ints%b_ov) .or. &
               .not. allocated(ints%b_vv) .or. .not. allocated(ints%ooov) .or. .not. allocated(ints%ovov) .or. &
               .not. allocated(ints%eps_o) .or. .not. allocated(ints%eps_v)) then
         why = "the integral blocks are empty (no successful build)"
      else if (rs%stamp /= ints%stamp) then
         why = "the scratch was planned for an earlier build of the integrals (stale stamp): init it again"
      else if (rs%no /= ints%no .or. rs%nv /= ints%nv .or. rs%naux /= ints%naux) then
         why = "the scratch has the sizes of other integrals"
      else if (.not. allocated(amps%t1) .or. .not. allocated(amps%t2)) then
         why = "the amplitudes are not allocated"
      else if (amps%no /= ints%no .or. amps%nv /= ints%nv) then
         why = "the amplitudes are of another size than the integrals"
      else if (any(shape(amps%t1) /= [ints%no, ints%nv]) .or. any(shape(amps%t2) /= [ints%no, ints%no, ints%nv, ints%nv])) then
         why = "the amplitude arrays do not have the shape (no, nv) and (no, no, nv, nv)"
      else if (any(shape(ints%b_oo) /= [ints%no*ints%no, ints%naux]) .or. &
               any(shape(ints%b_ov) /= [ints%no*ints%nv, ints%naux]) .or. &
               any(shape(ints%b_vv) /= [ints%nv*ints%nv, ints%naux]) .or. &
               any(shape(ints%ooov) /= [ints%no, ints%no, ints%no, ints%nv]) .or. &
               any(shape(ints%ovov) /= [ints%no, ints%nv, ints%no, ints%nv]) .or. &
               size(ints%eps_o) /= ints%no .or. size(ints%eps_v) /= ints%nv) then
         why = "the integral blocks do not have the shapes of (no, nv, naux)"
      end if
      if (len(why) > 0) why = trim(why)//" ("//to_string(ints%no)//" occupied, "//to_string(ints%nv)//" virtual)"
   end function inputs_refusal

   subroutine start_run(ints, amps, rs, la)
      !! Zeroes every accumulator, packs B' and empties the slice cache
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la

      integer(int64) :: o, v, kk, naux
      type(timer_type) :: clock

      o = rs%no
      v = rs%nv
      kk = v + o
      naux = rs%naux
      rs%ntiles = 0
      rs%nflush = 0
      rs%seconds_point = 0.0_dp
      rs%seconds_sums = 0.0_dp
      rs%seconds_abar = 0.0_dp
      rs%seconds_bbar = 0.0_dp
      rs%seconds_flush = 0.0_dp
      rs%seconds_final = 0.0_dp
      rs%flops_abar = 0.0_dp
      rs%flops_bbar = 0.0_dp
      rs%ts%seconds_wide = 0.0_dp
      rs%ts%seconds_per = 0.0_dp
      rs%ts%seconds_energy = 0.0_dp
      rs%ts%seconds_gather = 0.0_dp
      rs%ts%flops_wide = 0.0_dp
      rs%ts%flops_per = 0.0_dp
      rs%ts%ntiles = 0
      rs%ts%ngathers = 0
      rs%ts%ngemm_builds = 0
      rs%ts%ncopy_builds = 0
      rs%ts%ncomputed = 0
      call la%sync()
      call clock%start()
      call kernel_zero(int(size(rs%abar), int64), rs%abar)
      call kernel_zero(kk*v*o*o, rs%tvbbar)
      call kernel_zero(kk*v*o*o, rs%tvbbar2)
      call kernel_zero(v, rs%gvd)
      call kernel_zero(o*v, rs%t1bar)
      call kernel_zero(o*o*v*v, rs%t2bar)
      call kernel_zero(o*v*o*v, rs%ovovbar)
      call kernel_zero(o*o*naux, rs%b_oo_bar)
      call kernel_zero(o*v*naux, rs%b_ov_bar)
      call kernel_zero(v*v*naux, rs%b_vv_bar)
      call kernel_fill(v*v, 1.0_dp, rs%ones)
      rs%abar_key = 0
      call rccsd_triples_ijk_pack_tvb(ints, amps, rs%ts)
      call rccsd_triples_ijk_reset_slice_cache(rs%ts)
      call la%sync()
      rs%ts%seconds_gather = rs%ts%seconds_gather + clock%get_elapsed_time()
   end subroutine start_run

   subroutine tile_reverse(ints, amps, rs, la, nt, nvalid)
      ! ---------------------------------------------------------------------
      ! one tile's steps
      ! ---------------------------------------------------------------------
      !! The forward products of the `nt` triples (i,j,k0..k1) of `ts%trip`, then everything the response does with them
      !! (module header); `nvalid` is the number of triples computed (the i = j = k triple at the end of an i = j run is
      !! skipped), whose energies and dE/dD sums are in `rs%etrip` and `rs%dsum`
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: nt
      integer, intent(out) :: nvalid

      type(timer_type) :: clock

      call rccsd_triples_ijk_run_products(rs%ts, la, nt)
      nvalid = nt
      if (rs%ts%amap(4, nt) == 0) nvalid = nt - 1
      if (nvalid < 1) return
      !$acc update device(rs%ts%trip(1:3, 1:nt), rs%ts%amap(1:4, 1:nt))
      call rccsd_triples_ijk_gather_v(ints, amps, rs%ts, nvalid)
      call la%sync()
      call clock%start()
      call kernel_point(rs%no, rs%nv, nvalid, rs%ts%ncap, rs%ts%q, rs%ts%vm, rs%ts%vt, ints%eps_o, ints%eps_v, rs%ts%trip, &
                        rs%ts%amap, rs%wb, rs%vb, rs%ec, rs%dd)
      call la%sync()
      rs%seconds_point = rs%seconds_point + clock%get_elapsed_time()
      call clock%start()
      call sums_and_v_adjoints(rs, la, nvalid)
      call la%sync()
      rs%seconds_sums = rs%seconds_sums + clock%get_elapsed_time()
      call clock%start()
      call kernel_ubar(rs%nv, nvalid, rs%ts%ncap, rs%wb, rs%ts%amap, rs%ts%q)
      call la%sync()
      rs%seconds_point = rs%seconds_point + clock%get_elapsed_time()
      call reverse_products(rs, la, nvalid)
      !$acc update self(rs%etrip(1:nvalid), rs%dsum(1:nvalid))
   end subroutine tile_reverse

   subroutine sums_and_v_adjoints(rs, la, nt)
      !! The per-triple sums of the energy and of dE/dD, then Vbar contracted with t1 and ovov and accumulated. Every
      !! product is one launch over the `nt` triples of the tile: its operands advance by the same stride from one triple
      !! to the next (nv^3 for the cubes, 4 nv, 3 nv or 3 nv^2 for the per-triple buffers). The two contractions of role 2,
      !! over an index in the middle of the cube, are a kernel and a GEMM over the cube's last index and the triples
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: nt

      type(trc_gemm_batch_t) :: g
      integer :: nv, nv2
      integer(int64) :: n1, n2, n3, ncap

      nv = rs%nv
      nv2 = nv*nv
      n1 = int(nv, int64)
      n2 = n1*nv
      n3 = n2*nv
      ncap = rs%ts%ncap
      ! red(nv, 4, triple). Columns 1 and 2: the energy term and dE/dD summed over (q,r) for each p; column 4: dE/dD
      ! summed over (p,q) for each r
      g = trc_gemm_batch(m=nv, n=1, k=nv2, count=nt, lda=nv, ldb=nv2, ldc=nv, sa=n3, sb=0_int64, sc=4*n1)
      call la%gemm_batched(g, rs%ec, rs%ones, rs%red)
      call la%gemm_batched(g, rs%dd, rs%ones, rs%red(1 + n1))
      g = trc_gemm_batch(m=nv, n=1, k=nv2, count=nt, lda=nv2, ldb=nv2, ldc=nv, sa=n3, sb=0_int64, sc=4*n1, transa="T")
      call la%gemm_batched(g, rs%dd, rs%ones, rs%red(1 + 3*n1))
      ! column 3, summed over (p,r) for each q: first over p into hs(q,r,triple), then over r
      g = trc_gemm_batch(m=nv, n=1, k=nv, count=nv*nt, lda=nv, ldb=nv, ldc=nv, sa=n2, sb=0_int64, sc=n1, transa="T")
      call la%gemm_batched(g, rs%dd, rs%ones, rs%hs)
      g = trc_gemm_batch(m=nv, n=1, k=nv, count=nt, lda=nv, ldb=nv, ldc=nv, sa=n2, sb=0_int64, sc=4*n1)
      call la%gemm_batched(g, rs%hs, rs%ones, rs%red(1 + 2*n1))
      ! Vbar against t1 (ovb) and against ovov (the t1 adjoint tb), the three roles of V. Role 1
      g = trc_gemm_batch(m=nv2, n=1, k=nv, count=nt, lda=nv2, ldb=nv, ldc=nv2, sa=n3, sb=3*n1, sc=3*n2)
      call la%gemm_batched(g, rs%vb, rs%ts%vt(1 + 2*n1), rs%ovb)
      g = trc_gemm_batch(m=nv, n=1, k=nv2, count=nt, lda=nv2, ldb=nv2, ldc=nv, sa=n3, sb=3*n2, sc=3*n1, transa="T")
      call la%gemm_batched(g, rs%vb, rs%ts%vm, rs%tb)
      ! role 2: ovb(p,r,2) = sum_q Vbar(p,q,r) t(q); tb(q,2) = sum_pr Vbar(p,q,r) M2(p,r), by way of hs(q,r)
      call kernel_ovb2(nv, nt, ncap, rs%vb, rs%ts%vt, rs%ovb)
      call kernel_pack_m2(nv, nt, ncap, rs%ts%vm, rs%m2c)
      g = trc_gemm_batch(m=nv, n=1, k=nv, count=nv*nt, lda=nv, ldb=nv, ldc=nv, sa=n2, sb=n1, sc=n1, transa="T")
      call la%gemm_batched(g, rs%vb, rs%m2c, rs%hs)
      g = trc_gemm_batch(m=nv, n=1, k=nv, count=nt, lda=nv, ldb=nv, ldc=nv, sa=n2, sb=0_int64, sc=3*n1)
      call la%gemm_batched(g, rs%hs, rs%ones, rs%tb(1 + n1))
      ! role 3
      g = trc_gemm_batch(m=nv2, n=1, k=nv, count=nt, lda=nv, ldb=nv, ldc=nv2, sa=n3, sb=3*n1, sc=3*n2, transa="T")
      call la%gemm_batched(g, rs%vb, rs%ts%vt, rs%ovb(1 + 2*n2))
      g = trc_gemm_batch(m=nv, n=1, k=nv2, count=nt, lda=nv, ldb=nv2, ldc=nv, sa=n3, sb=3*n2, sc=3*n1)
      call la%gemm_batched(g, rs%vb, rs%ts%vm(1 + 2*n2), rs%tb(1 + 2*n1))
      call kernel_red_final(nv, nt, ncap, rs%red, rs%etrip, rs%dsum)
      call kernel_gv_acc(nv, nt, ncap, rs%red, rs%gvd)
      call kernel_acc_t1bar(rs%no, nv, nt, ncap, rs%tb, rs%ts%trip, rs%t1bar)
      call kernel_acc_ov1(rs%no, nv, nt, ncap, rs%ovb, rs%ts%trip, rs%ovovbar)
      call kernel_acc_ov2(rs%no, nv, nt, ncap, rs%ovb, rs%ts%trip, rs%ovovbar)
      call kernel_acc_ov3(rs%no, nv, nt, ncap, rs%ovb, rs%ts%trip, rs%ovovbar)
   end subroutine sums_and_v_adjoints

   subroutine reverse_products(rs, la, nt)
      !! The reverse of the products of `rccsd_triples_ijk_run_products`, with the same calls: first the adjoints of the
      !! slices, then those of B'
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: nt

      type(timer_type) :: clock

      call la%sync()
      call clock%start()
      call product_group(rs, la, nt, .true.)
      call la%sync()
      rs%seconds_abar = rs%seconds_abar + clock%get_elapsed_time()
      call clock%start()
      call product_group(rs, la, nt, .false.)
      call la%sync()
      rs%seconds_bbar = rs%seconds_bbar + clock%get_elapsed_time()
   end subroutine reverse_products

   subroutine product_group(rs, la, nt, for_abar)
      !! The reverse products of the run, in the order of the forward ones; `for_abar` selects Abar += Ubar B'^T, else
      !! Bbar += A'^T Ubar
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: nt
      logical, intent(in) :: for_abar

      integer :: i, j, k0, kb, k2, k, s, sa, sb, sc, sk, no

      no = rs%no
      i = rs%ts%trip(1, 1)
      j = rs%ts%trip(2, 1)
      k0 = rs%ts%trip(3, 1)
      kb = rs%ts%trip(3, nt)
      k2 = min(kb, j - 1)
      sa = rs%ts%orb_slot(i)
      sb = rs%ts%orb_slot(j)
      sc = rs%ts%orb_slot(j + no)
      ! U1: A'(i) with B'(j,k) = tvb2(k,j), A2'(j) with B'(i,k) = tvb2(k,i)
      call one_product(rs, la, for_abar, 1, 1, kb - k0 + 1, sa, rccsd_triples_ijk_tvb2_pos(rs%ts, k0, j))
      call one_product(rs, la, for_abar, 1, 1, kb - k0 + 1, sc, rccsd_triples_ijk_tvb2_pos(rs%ts, k0, i))
      ! U2: A'(i) with B'(k,j) = tvb(k,j), k <= k2
      if (k2 >= k0) call one_product(rs, la, for_abar, 2, 1, k2 - k0 + 1, sa, &
                                     rccsd_triples_ijk_tvb2_pos(rs%ts, k0, j))
      ! U3: A'(j) with B'(k,i) = tvb(k,i), unless U3 = U2
      if (i /= j) call one_product(rs, la, for_abar, 3, 1, kb - k0 + 1, sb, &
                                   rccsd_triples_ijk_tvb2_pos(rs%ts, k0, i))
      ! the swapped terms of U2 and U3 have the slot A2'(k): one product per triple
      do s = 1, kb - k0 + 1
         k = k0 + s - 1
         sk = rs%ts%orb_slot(k + no)
         if (k <= k2) call one_product(rs, la, for_abar, 2, s, 1, sk, rccsd_triples_ijk_tvb2_pos(rs%ts, i, j))
         if (i /= j) call one_product(rs, la, for_abar, 3, s, 1, sk, rccsd_triples_ijk_tvb2_pos(rs%ts, j, i))
      end do
   end subroutine product_group

   subroutine one_product(rs, la, for_abar, u, s0, nk, slot, pos)
      !! Frame u of the triples s0..s0+nk-1 against the slot's slice and the nk column blocks of B' from `pos`, which is a
      !! position of tvb2 for frame 1 and of tvb for frames 2 and 3. With `for_abar`, Abar(slot) += Ubar B'^T, contraction
      !! nv nk; else the B' adjoint (the same positions of tvbbar2 or tvbbar) += A'^T Ubar, n = nv nk
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in) :: for_abar
      integer, intent(in) :: u, s0, nk, slot
      integer(int64), intent(in) :: pos

      logical :: in_tvb2
      integer :: nv, nv2, kk
      integer(int64) :: nv3, gbase, qbase

      in_tvb2 = u == 1
      nv = rs%nv
      nv2 = nv*nv
      kk = nv + rs%no
      nv3 = int(nv, int64)**3
      gbase = 1_int64 + int(slot - 1, int64)*nv2*kk
      qbase = 1_int64 + (int(u - 1, int64)*rs%ts%ncap + (s0 - 1))*nv3
      if (for_abar) then
         rs%flops_abar = rs%flops_abar + 2.0_dp*real(nv2, dp)*kk*nv*nk
      else
         rs%flops_bbar = rs%flops_bbar + 2.0_dp*real(nv2, dp)*kk*nv*nk
      end if
      if (for_abar) then
         if (in_tvb2) then
            call la%gemm("N", "T", nv2, kk, nv*nk, 1.0_dp, rs%ts%q(qbase), nv2, rs%ts%tvb2(pos), kk, 1.0_dp, &
                         rs%abar(gbase), nv2)
         else
            call la%gemm("N", "T", nv2, kk, nv*nk, 1.0_dp, rs%ts%q(qbase), nv2, rs%ts%tvb(pos), kk, 1.0_dp, &
                         rs%abar(gbase), nv2)
         end if
      else
         if (in_tvb2) then
            call la%gemm("T", "N", kk, nv*nk, nv2, 1.0_dp, rs%ts%gs(gbase), nv2, rs%ts%q(qbase), nv2, 1.0_dp, &
                         rs%tvbbar2(pos), kk)
         else
            call la%gemm("T", "N", kk, nv*nk, nv2, 1.0_dp, rs%ts%gs(gbase), nv2, rs%ts%q(qbase), nv2, 1.0_dp, &
                         rs%tvbbar(pos), kk)
         end if
      end if
   end subroutine one_product

   subroutine flush_replaced(ints, rs, la)
      !! After the pin of a block triple: the adjoint of every slot whose slice was replaced is flushed and zeroed, and
      !! every slot's adjoint is booked to the slice it now holds
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la

      integer :: slot

      do slot = 1, rs%ts%nslot
         if (rs%abar_key(slot) /= 0 .and. rs%abar_key(slot) /= rs%ts%slot_orb(slot)) call flush_slot(ints, rs, la, slot)
         rs%abar_key(slot) = rs%ts%slot_orb(slot)
      end do
   end subroutine flush_replaced

   subroutine flush_slot(ints, rs, la, slot)
      !! The adjoint of the slice the slot's adjoint belongs to, into b_ov_bar, b_vv_bar and t2bar (module header), then
      !! zeroed
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: slot

      integer :: key, o, layout, nv, nv2, kk, no, naux
      integer(int64) :: g0

      no = rs%no
      nv = rs%nv
      nv2 = nv*nv
      kk = nv + no
      naux = rs%naux
      key = rs%abar_key(slot)
      o = mod(key - 1, no) + 1
      layout = (key - 1)/no + 1
      g0 = 1_int64 + int(slot - 1, int64)*nv2*kk
      if (layout == 2) call kernel_swap_full(nv, kk, rs%abar(g0))
      ! b_ov_bar(o,x;P) += sum_{(y f)} Abar(x,(y f)) b_vv((y f);P)
      call la%gemm("N", "N", nv, naux, nv2, 1.0_dp, rs%abar(g0), nv, ints%b_vv, nv2, 0.0_dp, rs%rows, nv)
      call kernel_add_bov(no, nv, naux, o, rs%rows, rs%b_ov_bar)
      ! b_vv_bar((y f);P) += sum_x Abar(x,(y f)) b_ov(o,x;P)
      call rccsd_triples_ijk_gather_bo(ints, rs%ts, o)
      call la%gemm("T", "N", nv2, naux, nv, 1.0_dp, rs%abar(g0), nv, rs%ts%bo, nv, 1.0_dp, rs%b_vv_bar, nv2)
      call kernel_add_t2bar(no, nv, o, rs%abar(g0), rs%t2bar)
      call kernel_zero(int(nv2, int64)*kk, rs%abar(g0))
      rs%nflush = rs%nflush + 1
   end subroutine flush_slot

   subroutine finish_run(ints, amps, rs, la, e_canon, d_canon, resp, status)
      !! Flushes the slots that remain, turns the B' adjoint into t2bar, b_oo_bar and b_ov_bar, symmetrises, forms the
      !! rotation numerators and fills the result
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(in) :: e_canon(:), d_canon(:)
      type(trc_rccsd_triples_response_t), intent(inout) :: resp
      type(error_t), intent(inout) :: status

      type(timer_type) :: clock
      real(dp), allocatable :: mo(:, :), mv(:, :)
      integer :: no, nv, naux, slot, i, j, k, n, p, q, a, b
      real(dp) :: gap

      no = rs%no
      nv = rs%nv
      naux = rs%naux
      call la%sync()
      call clock%start()
      do slot = 1, rs%ts%nslot
         if (rs%abar_key(slot) /= 0) call flush_slot(ints, rs, la, slot)
      end do
      call la%sync()
      rs%seconds_flush = rs%seconds_flush + clock%get_elapsed_time()
      call clock%start()
      call kernel_t2bar_from_b(no, nv, rs%tvbbar, rs%tvbbar2, rs%t2bar)
      call kernel_ooovbar(no, nv, rs%tvbbar, rs%tvbbar2, rs%ooovbar)
      call la%gemm("N", "N", no*no, naux, no*nv, 1.0_dp, rs%ooovbar, no*no, ints%b_ov, no*nv, 1.0_dp, rs%b_oo_bar, no*no)
      call la%gemm("T", "N", no*nv, naux, no*no, 1.0_dp, rs%ooovbar, no*no, ints%b_oo, no*no, 1.0_dp, rs%b_ov_bar, no*nv)
      call la%gemm("N", "N", no*nv, naux, no*nv, 1.0_dp, rs%ovovbar, no*nv, ints%b_ov, no*nv, 1.0_dp, rs%b_ov_bar, no*nv)
      call la%gemm("T", "N", no*nv, naux, no*nv, 1.0_dp, rs%ovovbar, no*nv, ints%b_ov, no*nv, 1.0_dp, rs%b_ov_bar, no*nv)
      call kernel_sym_t2(no, nv, rs%t2bar)
      call kernel_sym_pair(no, naux, rs%b_oo_bar)
      call kernel_sym_pair(nv, naux, rs%b_vv_bar)
      call rotation_numerators(ints, amps, rs, la)
      call la%sync()
      !$acc update self(rs%t1bar, rs%t2bar, rs%b_oo_bar, rs%b_ov_bar, rs%b_vv_bar, rs%gvd, rs%ao, rs%av)
      rs%seconds_final = rs%seconds_final + clock%get_elapsed_time()
      ! the result, on the host, in the type of the host reference
      resp%no = no
      resp%nv = nv
      resp%naux = naux
      resp%e_t = 0.0_dp
      allocate (resp%t1bar(no, nv), resp%t2bar(no, no, nv, nv), resp%gamma_oo(no, no), resp%gamma_vv(nv, nv))
      resp%t1bar = reshape(rs%t1bar, [no, nv])
      resp%t2bar = reshape(rs%t2bar, [no, no, nv, nv])
      resp%b_oo_bar = reshape(rs%b_oo_bar, [no*no, naux])
      resp%b_ov_bar = reshape(rs%b_ov_bar, [no*nv, naux])
      resp%b_vv_bar = reshape(rs%b_vv_bar, [nv*nv, naux])
      resp%gamma_oo = 0.0_dp
      resp%gamma_vv = 0.0_dp
      n = 0
      do i = 1, no
         do j = 1, i
            do k = 1, j
               n = n + 1
               resp%e_t = resp%e_t + e_canon(n)
               resp%gamma_oo(i, i) = resp%gamma_oo(i, i) + d_canon(n)
               resp%gamma_oo(j, j) = resp%gamma_oo(j, j) + d_canon(n)
               resp%gamma_oo(k, k) = resp%gamma_oo(k, k) + d_canon(n)
            end do
         end do
      end do
      do a = 1, nv
         resp%gamma_vv(a, a) = -rs%gvd(a)
      end do
      allocate (mo(no, no), mv(nv, nv))
      mo = reshape(rs%ao, [no, no])
      mo = mo - transpose(mo)
      mv = reshape(rs%av, [nv, nv])
      mv = mv - transpose(mv)
      resp%n_direct_oo = 0
      resp%n_direct_vv = 0
      resp%direct_vs_invariance = 0.0_dp
      do p = 1, no
         do q = 1, p - 1
            gap = ints%eps_o(p) - ints%eps_o(q)
            if (abs(gap) < rs%direct_threshold) then
               resp%n_direct_oo = resp%n_direct_oo + 1
            else
               resp%gamma_oo(p, q) = mo(p, q)/(2.0_dp*gap)
               resp%gamma_oo(q, p) = resp%gamma_oo(p, q)
            end if
         end do
      end do
      do a = 1, nv
         do b = 1, a - 1
            gap = ints%eps_v(a) - ints%eps_v(b)
            if (abs(gap) < rs%direct_threshold) then
               resp%n_direct_vv = resp%n_direct_vv + 1
            else
               resp%gamma_vv(a, b) = mv(a, b)/(2.0_dp*gap)
               resp%gamma_vv(b, a) = resp%gamma_vv(a, b)
            end if
         end do
      end do
      if (resp%n_direct_oo + resp%n_direct_vv > 0) then
         call global_logger%warning("trc_rccsd_triples_reverse: "//to_string(resp%n_direct_oo)//" occupied and "// &
                                    to_string(resp%n_direct_vv)//" virtual orbital pairs closer than "// &
                                    to_string(rs%direct_threshold, "es9.2")//" Eh: their density elements are left at zero "// &
                                    "(the direct form of near-degenerate pairs is not computed by this pass)")
      end if
      call fill_outputs(ints, resp)
      if (.not. rccsd_triples_response_finite(resp)) then
         call rccsd_triples_response_clear(resp)
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_reverse: E(T), an adjoint or the density is NaN or "// &
                         "infinite (a zero denominator or a non-finite amplitude or factor)")
      end if
   end subroutine finish_run

   subroutine fill_outputs(ints, resp)
      !! The Lambda sources and the g3 increments, in the conventions of the host reference
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_response_t), intent(inout) :: resp

      integer :: no, nv, i, j, a, b

      no = ints%no
      nv = ints%nv
      allocate (resp%l1_source(no, nv), resp%l2_source(no, no, nv, nv))
      do a = 1, nv
         do i = 1, no
            resp%l1_source(i, a) = 0.5_dp*resp%t1bar(i, a)/(ints%eps_o(i) - ints%eps_v(a))
         end do
      end do
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  resp%l2_source(i, j, a, b) = (2.0_dp*resp%t2bar(i, j, a, b) + resp%t2bar(j, i, a, b))/3.0_dp &
                                               /(ints%eps_o(i) + ints%eps_o(j) - ints%eps_v(a) - ints%eps_v(b))
               end do
            end do
         end do
      end do
      resp%g3_oo = resp%b_oo_bar
      resp%g3_ov = 0.5_dp*resp%b_ov_bar
      resp%g3_vv = resp%b_vv_bar
   end subroutine fill_outputs

   subroutine rotation_numerators(ints, amps, rs, la)
      !! A_occ(p,q) and A_vir(p,q) of the invariance identity (host reference header), into rs%ao and rs%av, by GEMMs
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_reverse_scratch_t), intent(inout) :: rs
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv, naux, no2, b, p

      no = rs%no
      nv = rs%nv
      naux = rs%naux
      no2 = no*no
      call la%gemm("N", "T", no, no, nv, 1.0_dp, rs%t1bar, no, amps%t1, no, 0.0_dp, rs%ao, no)
      call la%gemm("N", "T", no, no, no*nv*nv, 2.0_dp, rs%t2bar, no, amps%t2, no, 1.0_dp, rs%ao, no)
      call la%gemm("N", "T", no, no, no*naux, 2.0_dp, rs%b_oo_bar, no, ints%b_oo, no, 1.0_dp, rs%ao, no)
      call la%gemm("N", "T", no, no, nv*naux, 1.0_dp, rs%b_ov_bar, no, ints%b_ov, no, 1.0_dp, rs%ao, no)
      call la%gemm("T", "N", nv, nv, no, 1.0_dp, rs%t1bar, no, amps%t1, no, 0.0_dp, rs%av, nv)
      do b = 1, nv
         call la%gemm("T", "N", nv, nv, no2, 2.0_dp, rs%t2bar(1_int64 + int(no2, int64)*nv*(b - 1)), no2, &
                      amps%t2(1, 1, 1, b), no2, 1.0_dp, rs%av, nv)
      end do
      call la%gemm("N", "T", nv, nv, nv*naux, 2.0_dp, rs%b_vv_bar, nv, ints%b_vv, nv, 1.0_dp, rs%av, nv)
      do p = 1, naux
         call la%gemm("T", "N", nv, nv, no, 1.0_dp, rs%b_ov_bar(1_int64 + int(no, int64)*nv*(p - 1)), no, &
                      ints%b_ov(1, p), no, 1.0_dp, rs%av, nv)
      end do
   end subroutine rotation_numerators

   subroutine log_summary(ints, rs, e_t, seconds)
      !! The verbose table: tiles, device time by stage, counted flops and the GEMM rates of the reverse products
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_reverse_scratch_t), intent(in) :: rs
      real(dp), intent(in) :: e_t, seconds

      character(len=240) :: line
      real(dp) :: fwd_s

      write (line, "(a,i0,a,i0,a,f20.12,a,f9.2,a)") "  rccsd (T) response device: no ", ints%no, " nv ", ints%nv, "   E(T) ", &
         e_t, "   ", seconds, " s"
      call global_logger%info(trim(line))
      write (line, "(a,i0,a,i0,a,i0,a,f9.1,a,i0,a,i0,a,i0,a)") "    ", rs%ntiles, " tiles of up to ", rs%ts%ncap, &
         " occupied triples (", rs%ts%ntotal, " in all), device scratch ", real(rs%bytes, dp)/1.0e6_dp, " MB with ", &
         rs%ts%nslot, " slices cached (and their adjoints), blocks of ", rs%ts%nblock, " occupied orbitals; slot adjoints "// &
         "flushed "//to_string(rs%nflush)
      call global_logger%info(trim(line))
      fwd_s = rs%ts%seconds_wide + rs%ts%seconds_per
      write (line, "(a,f9.3,a,f9.3,a,f9.3,a,f9.3,a,f9.3,a,f9.3)") "    seconds: forward gemms ", fwd_s, "  point kernels ", &
         rs%seconds_point, "  sums and V ", rs%seconds_sums, "  Abar gemms ", rs%seconds_abar, "  Bbar gemms ", rs%seconds_bbar, &
         "  flushes and slices ", rs%seconds_flush + rs%ts%seconds_gather
      call global_logger%info(trim(line))
      line = "    flops: forward "//si_string(rs%ts%flops_wide + rs%ts%flops_per, "FLOP")//" ("// &
             si_string((rs%ts%flops_wide + rs%ts%flops_per)/max(fwd_s, tiny(1.0_dp)), "FLOP/s")//")  Abar "// &
             si_string(rs%flops_abar, "FLOP")//" ("//si_string(rs%flops_abar/max(rs%seconds_abar, tiny(1.0_dp)), "FLOP/s")// &
             ")  Bbar "//si_string(rs%flops_bbar, "FLOP")//" ("// &
             si_string(rs%flops_bbar/max(rs%seconds_bbar, tiny(1.0_dp)), "FLOP/s")//")"
      call global_logger%info(trim(line))
   end subroutine log_summary

   subroutine kernel_zero(n, x)
      ! ---------------------------------------------------------------------
      ! the kernels. Each takes its arrays as explicit-shape dummies and runs one `do concurrent` over ONE flattened
      ! index, whose body calls an item routine of this module and writes the elements that index owns. No `x%name`
      ! appears in any; every element has one writer, so there are no atomics.
      ! ---------------------------------------------------------------------
      !! x = 0
      integer(int64), intent(in) :: n
      real(dp), intent(out) :: x(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         x(t) = 0.0_dp
      end do
   end subroutine kernel_zero

   subroutine kernel_fill(n, value, x)
      !! x = value
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: value
      real(dp), intent(out) :: x(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         x(t) = value
      end do
   end subroutine kernel_fill

   subroutine kernel_point(no, nv, nt, ncap, qq, vm, vt, eps_o, eps_v, trip, amap, wb, vb, ec, dd)
      !! Wbar, Vbar, the energy term and its D derivative at every point (p,q,r) of the first `nt` triples of the tile
      integer, intent(in) :: no, nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: qq(3_int64*nv*nv*nv*ncap)
      real(dp), intent(in) :: vm(nv, nv, 3, ncap), vt(nv, 3, ncap), eps_o(no), eps_v(nv)
      integer, intent(in) :: trip(3, ncap), amap(4, ncap)
      real(dp), intent(out) :: wb(int(nv, int64)*nv*nv*ncap), vb(int(nv, int64)*nv*nv*ncap)
      real(dp), intent(out) :: ec(int(nv, int64)*nv*nv*ncap), dd(int(nv, int64)*nv*nv*ncap)
      integer(int64) :: t, n

      n = int(nv, int64)*nv*nv*nt
      do concurrent(t=1:n)
         call point_item(TRC_DC_INDEX(t), no, nv, ncap, qq, vm, vt, eps_o, eps_v, trip, amap, wb(t), vb(t), ec(t), dd(t))
      end do
   end subroutine kernel_point

   subroutine kernel_ubar(nv, nt, ncap, wb, amap, qq)
      !! The three Ubar arrays over the Q tile, qq(nv^3, ncap, 3), from Wbar and the array map (module header)
      integer, intent(in) :: nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: wb(int(nv, int64)*nv*nv*ncap)
      integer, intent(in) :: amap(4, ncap)
      real(dp), intent(out) :: qq(3_int64*nv*nv*nv*ncap)
      integer(int64) :: t, n

      n = 3_int64*nv*nv*nv*ncap
      do concurrent(t=1:n)
         qq(t) = ubar_item(TRC_DC_INDEX(t), nv, ncap, nt, wb, amap)
      end do
   end subroutine kernel_ubar

   subroutine kernel_ovb2(nv, nt, ncap, vb, vt, ovb)
      !! ovb(p,r,2,s) = sum_q Vbar(p,q,r,s) t1(j,q), the t1 of the second orbital of triple s
      integer, intent(in) :: nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: vb(int(nv, int64)*nv*nv*ncap), vt(nv, 3, ncap)
      real(dp), intent(inout) :: ovb(nv, nv, 3, ncap)
      integer(int64) :: t, n

      n = int(nv, int64)*nv*nt
      do concurrent(t=1:n)
         call ovb2_item(TRC_DC_INDEX(t), nv, ncap, vb, vt, ovb)
      end do
   end subroutine kernel_ovb2

   subroutine kernel_pack_m2(nv, nt, ncap, vm, m2c)
      !! m2c(p,r,s) = vm(p,r,2,s): the role 2 operand of the triples one after the other, the stride a batched GEMM needs
      integer, intent(in) :: nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: vm(nv, nv, 3, ncap)
      real(dp), intent(inout) :: m2c(int(nv, int64)*nv*ncap)
      integer(int64) :: t, n

      n = int(nv, int64)*nv*nt
      do concurrent(t=1:n)
         m2c(t) = m2_item(TRC_DC_INDEX(t), nv, ncap, vm)
      end do
   end subroutine kernel_pack_m2

   subroutine kernel_red_final(nv, nt, ncap, red, etrip, dsum)
      !! etrip(s) = sum of the energy term of triple s, dsum(s) = sum of dE/dD, from the sums over (q,r) for each p
      integer, intent(in) :: nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: red(int(nv, int64)*4*ncap)
      real(dp), intent(out) :: etrip(ncap), dsum(ncap)
      integer(int64) :: s

      do concurrent(s=1:int(nt, int64))
         etrip(s) = red_sum_item(TRC_DC_INDEX(s), nv, 1, red)
         dsum(s) = red_sum_item(TRC_DC_INDEX(s), nv, 2, red)
      end do
   end subroutine kernel_red_final

   subroutine kernel_gv_acc(nv, nt, ncap, red, gvd)
      !! gvd(a) += the sums of dE/dD over the three positions that hold a, over the triples of the tile in order
      integer, intent(in) :: nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: red(int(nv, int64)*4*ncap)
      real(dp), intent(inout) :: gvd(nv)
      integer :: a

      do concurrent(a=1:nv)
         gvd(a) = gvd(a) + gv_item(TRC_DC_INDEX(a), nv, nt, red)
      end do
   end subroutine kernel_gv_acc

   subroutine kernel_acc_t1bar(no, nv, nt, ncap, tb, trip, t1bar)
      !! t1bar(o,c) += the V contributions of the tile's triples that hold o (one writer per element)
      integer, intent(in) :: no, nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: tb(nv, 3, ncap)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(inout) :: t1bar(int(no, int64)*nv)
      integer(int64) :: t, n

      n = int(no, int64)*nv
      do concurrent(t=1:n)
         t1bar(t) = t1bar(t) + t1_acc_item(TRC_DC_INDEX(t), no, nv, nt, ncap, tb, trip)
      end do
   end subroutine kernel_acc_t1bar

   subroutine kernel_acc_ov1(no, nv, nt, ncap, ovb, trip, ovovbar)
      !! Role 1 of V: ovovbar(i,a,j,b) += the sum over the tile of ovb(a,b,1,s); one writer per (a,b)
      integer, intent(in) :: no, nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: ovb(nv, nv, 3, ncap)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(inout) :: ovovbar(int(no, int64)*nv*no*nv)
      integer(int64) :: t, n

      n = int(nv, int64)*nv
      do concurrent(t=1:n)
         call ov1_item(TRC_DC_INDEX(t), no, nv, nt, ncap, ovb, trip, ovovbar)
      end do
   end subroutine kernel_acc_ov1

   subroutine kernel_acc_ov2(no, nv, nt, ncap, ovb, trip, ovovbar)
      !! Role 2: ovovbar(i,a,k,c) += ovb(a,c,2,s); one writer per (a,c,s), the k of the triples being distinct
      integer, intent(in) :: no, nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: ovb(nv, nv, 3, ncap)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(inout) :: ovovbar(int(no, int64)*nv*no*nv)
      integer(int64) :: t, n

      n = int(nv, int64)*nv*nt
      do concurrent(t=1:n)
         call ov_role_item(TRC_DC_INDEX(t), 2, no, nv, ncap, ovb, trip, ovovbar)
      end do
   end subroutine kernel_acc_ov2

   subroutine kernel_acc_ov3(no, nv, nt, ncap, ovb, trip, ovovbar)
      !! Role 3: ovovbar(j,b,k,c) += ovb(b,c,3,s)
      integer, intent(in) :: no, nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: ovb(nv, nv, 3, ncap)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(inout) :: ovovbar(int(no, int64)*nv*no*nv)
      integer(int64) :: t, n

      n = int(nv, int64)*nv*nt
      do concurrent(t=1:n)
         call ov_role_item(TRC_DC_INDEX(t), 3, no, nv, ncap, ovb, trip, ovovbar)
      end do
   end subroutine kernel_acc_ov3

   subroutine kernel_swap_full(nv, kk, g)
      !! g(x,y,K) <-> g(y,x,K) over the nv + no columns of one slot adjoint
      integer, intent(in) :: nv, kk
      real(dp), intent(inout) :: g(int(nv, int64)*nv*kk)
      integer(int64) :: t, n

      n = int(nv, int64)*nv*kk
      do concurrent(t=1:n)
         call swap_full_item(TRC_DC_INDEX(t), nv, g)
      end do
   end subroutine kernel_swap_full

   subroutine kernel_add_bov(no, nv, naux, o, rows, b_ov_bar)
      !! b_ov_bar(o + no (x-1), P) += rows(x,P)
      integer, intent(in) :: no, nv, naux, o
      real(dp), intent(in) :: rows(int(nv, int64)*naux)
      real(dp), intent(inout) :: b_ov_bar(int(no, int64)*nv*naux)
      integer(int64) :: t, n

      n = int(nv, int64)*naux
      do concurrent(t=1:n)
         call add_bov_item(TRC_DC_INDEX(t), no, nv, o, rows, b_ov_bar)
      end do
   end subroutine kernel_add_bov

   subroutine kernel_add_t2bar(no, nv, o, abar, t2bar)
      !! t2bar(m,o,y,x) += Abar(x,y,nv+m) of one slot adjoint
      integer, intent(in) :: no, nv, o
      real(dp), intent(in) :: abar(int(nv, int64)*nv*(nv + no))
      real(dp), intent(inout) :: t2bar(int(no, int64)*no*nv*nv)
      integer(int64) :: t, n

      n = int(no, int64)*nv*nv
      do concurrent(t=1:n)
         call add_t2bar_item(TRC_DC_INDEX(t), no, nv, o, abar, t2bar)
      end do
   end subroutine kernel_add_t2bar

   subroutine kernel_t2bar_from_b(no, nv, tvbbar, tvbbar2, t2bar)
      !! t2bar(o3,o2,w,f) += tvbbar(f,w,o2,o3) + tvbbar2(f,w,o3,o2): the rows f of the adjoint of B'(o2,o3)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: tvbbar(int(nv + no, int64)*nv*no*no), tvbbar2(int(nv + no, int64)*nv*no*no)
      real(dp), intent(inout) :: t2bar(int(no, int64)*no*nv*nv)
      integer(int64) :: t, n

      n = int(no, int64)*no*nv*nv
      do concurrent(t=1:n)
         t2bar(t) = t2bar(t) + b_adjoint_item(TRC_DC_INDEX(t), no, nv, 1, tvbbar, tvbbar2)
      end do
   end subroutine kernel_t2bar_from_b

   subroutine kernel_ooovbar(no, nv, tvbbar, tvbbar2, ooovbar)
      !! ooovbar(o2,m,o3,w) = -(the adjoint of B'(o2,o3) at row nv + m, column w)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: tvbbar(int(nv + no, int64)*nv*no*no), tvbbar2(int(nv + no, int64)*nv*no*no)
      real(dp), intent(out) :: ooovbar(int(no, int64)*no*no*nv)
      integer(int64) :: t, n

      n = int(no, int64)*no*no*nv
      do concurrent(t=1:n)
         ooovbar(t) = -b_adjoint_item(TRC_DC_INDEX(t), no, nv, 2, tvbbar, tvbbar2)
      end do
   end subroutine kernel_ooovbar

   subroutine kernel_sym_t2(no, nv, x)
      !! x(i,j,a,b) <- (x(i,j,a,b) + x(j,i,b,a))/2, the pair owned by its smaller position
      integer, intent(in) :: no, nv
      real(dp), intent(inout) :: x(int(no, int64)*no*nv*nv)
      integer(int64) :: t, n

      n = int(no, int64)*no*nv*nv
      do concurrent(t=1:n)
         call sym_t2_item(TRC_DC_INDEX(t), no, nv, x)
      end do
   end subroutine kernel_sym_t2

   subroutine kernel_sym_pair(n1, naux, x)
      !! x(p,q,P) <- (x(p,q,P) + x(q,p,P))/2 over (n1 n1, naux)
      integer, intent(in) :: n1, naux
      real(dp), intent(inout) :: x(int(n1, int64)*n1*naux)
      integer(int64) :: t, n

      n = int(n1, int64)*n1*naux
      do concurrent(t=1:n)
         call sym_pair_item(TRC_DC_INDEX(t), n1, naux, x)
      end do
   end subroutine kernel_sym_pair

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      ! ---------------------------------------------------------------------
      ! the item routines: pure, `routine seq`, explicit-shape or assumed-size dummies, scalars only. A flat 1-based index t is the
      ! position in the array that is written, first index fastest. A call in a `do concurrent` body passes the loop
      ! index through the TRC_DC_INDEX macro (inc/trc_dc_index.inc).
      ! ---------------------------------------------------------------------
      !! t - 1 = (i1-1) + n1 ((i2-1) + n2 ((i3-1) + n3 (i4-1))), 64-bit t
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: n1, n2, n3
      integer, intent(out) :: i1, i2, i3, i4
      integer(int64) :: r

      r = t - 1
      i1 = int(mod(r, int(n1, int64))) + 1
      r = r/n1
      i2 = int(mod(r, int(n2, int64))) + 1
      r = r/n2
      i3 = int(mod(r, int(n3, int64))) + 1
      i4 = int(r/n3) + 1
   end subroutine split4

   pure function w_at(p, q, r, nv, b1, b2, b3, qq, qn) result(w)
      !! W(p,q,r) = U1(p,q,r) + U2(p,r,q) + U3(q,r,p), the arrays of the frames starting b1, b2, b3 elements into qq
      !$acc routine seq
      integer, intent(in) :: p, q, r, nv
      integer(int64), intent(in) :: b1, b2, b3, qn
      real(dp), intent(in) :: qq(qn)
      real(dp) :: w
      integer(int64) :: n1, n2

      n1 = int(nv, int64)
      n2 = n1*nv
      w = qq(b1 + p + n1*(q - 1) + n2*(r - 1)) &
          + qq(b2 + p + n1*(r - 1) + n2*(q - 1)) &
          + qq(b3 + q + n1*(r - 1) + n2*(p - 1))
   end function w_at

   pure function v_at(x, y, z, nv, ncap, s, vm, vt) result(v)
      !! V(x,y,z) = M1(x,y) tk(z) + M2(x,z) tj(y) + M3(y,z) ti(x) of triple s of the tile
      !$acc routine seq
      integer, intent(in) :: x, y, z, nv, s
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: vm(nv, nv, 3, ncap), vt(nv, 3, ncap)
      real(dp) :: v

      v = vm(x, y, 1, s)*vt(z, 3, s) + vm(x, z, 2, s)*vt(y, 2, s) + vm(y, z, 3, s)*vt(x, 1, s)
   end function v_at

   pure subroutine point_item(t, no, nv, ncap, qq, vm, vt, eps_o, eps_v, trip, amap, wbv, vbv, ev, ddv)
      !! At the point (p,q,r) of triple s, position t of (nv, nv, nv, nt): with W and X = W + V at the six permutations,
      !! D, R f = 4 f(pqr) + f(qrp) + f(rpq) - 2 (f(rqp) + f(prq) + f(qpr)) and c = m/3 (1 or 2):
      !!   wbv = c (R W + R X)/D,  vbv = c R W / D,  ev = c X(pqr) R W / D,  ddv = -ev/D
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: qq(3_int64*nv*nv*nv*ncap)
      real(dp), intent(in) :: vm(nv, nv, 3, ncap), vt(nv, 3, ncap), eps_o(no), eps_v(nv)
      integer, intent(in) :: trip(3, ncap), amap(4, ncap)
      real(dp), intent(out) :: wbv, vbv, ev, ddv
      integer :: p, q, r, s
      integer(int64) :: qn, n3, base, b1, b2, b3
      real(dp) :: w1, w2, w3, w4, w5, w6, x1, x2, x3, x4, x5, x6, rw, rx, d, c

      call split4(t, nv, nv, nv, p, q, r, s)
      qn = 3_int64*nv*nv*nv*ncap
      n3 = int(nv, int64)*nv*nv
      base = int(s - 1, int64)*n3
      b1 = base + (amap(1, s) - 1)*ncap*n3
      b2 = base + (amap(2, s) - 1)*ncap*n3
      b3 = base + (amap(3, s) - 1)*ncap*n3
      w1 = w_at(p, q, r, nv, b1, b2, b3, qq, qn)
      w2 = w_at(q, r, p, nv, b1, b2, b3, qq, qn)
      w3 = w_at(r, p, q, nv, b1, b2, b3, qq, qn)
      w4 = w_at(r, q, p, nv, b1, b2, b3, qq, qn)
      w5 = w_at(p, r, q, nv, b1, b2, b3, qq, qn)
      w6 = w_at(q, p, r, nv, b1, b2, b3, qq, qn)
      x1 = w1 + v_at(p, q, r, nv, ncap, s, vm, vt)
      x2 = w2 + v_at(q, r, p, nv, ncap, s, vm, vt)
      x3 = w3 + v_at(r, p, q, nv, ncap, s, vm, vt)
      x4 = w4 + v_at(r, q, p, nv, ncap, s, vm, vt)
      x5 = w5 + v_at(p, r, q, nv, ncap, s, vm, vt)
      x6 = w6 + v_at(q, p, r, nv, ncap, s, vm, vt)
      d = eps_o(trip(1, s)) + eps_o(trip(2, s)) + eps_o(trip(3, s)) - eps_v(p) - eps_v(q) - eps_v(r)
      c = 2.0_dp
      if (trip(1, s) == trip(2, s) .or. trip(2, s) == trip(3, s)) c = 1.0_dp
      rw = (4.0_dp*w1 + w2 + w3 - 2.0_dp*(w4 + w5 + w6))/d
      rx = (4.0_dp*x1 + x2 + x3 - 2.0_dp*(x4 + x5 + x6))/d
      wbv = c*(rw + rx)
      vbv = c*rw
      ev = c*x1*rw
      ddv = -ev/d
   end subroutine point_item

   pure function ubar_item(t, nv, ncap, nt, wb, amap) result(v)
      !! Position t of the Q tile (nv^3, ncap, 3) as Ubar: array m at (x,y,z) of triple s is the sum of Wbar(x,y,z) (frame 1),
      !! Wbar(x,z,y) (frame 2) and Wbar(z,x,y) (frame 3) over the frames the array map gives to m; 0 beyond the `nt` triples
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: nv, nt
      real(dp), intent(in) :: wb(int(nv, int64)*nv*nv*ncap)
      integer, intent(in) :: amap(4, ncap)
      real(dp) :: v
      integer :: x, y, z, rest, s, m
      integer(int64) :: n1, n2, base

      call split4(t, nv, nv, nv, x, y, z, rest)
      s = int(mod(int(rest - 1, int64), ncap)) + 1
      m = int((rest - 1)/ncap) + 1
      v = 0.0_dp
      if (s > nt) return
      n1 = int(nv, int64)
      n2 = n1*nv
      base = int(s - 1, int64)*n2*nv
      if (amap(1, s) == m) v = v + wb(base + x + n1*(y - 1) + n2*(z - 1))
      if (amap(2, s) == m) v = v + wb(base + x + n1*(z - 1) + n2*(y - 1))
      if (amap(3, s) == m) v = v + wb(base + z + n1*(x - 1) + n2*(y - 1))
   end function ubar_item

   pure subroutine ovb2_item(t, nv, ncap, vb, vt, ovb)
      !! ovb(p,r,2,s) = sum_q vb(p,q,r,s) vt(q,2,s), position t of (nv[p], nv[r], nt)
      !$acc routine seq
      integer(int64), intent(in) :: t, ncap
      integer, intent(in) :: nv
      real(dp), intent(in) :: vb(int(nv, int64)*nv*nv*ncap), vt(nv, 3, ncap)
      real(dp), intent(inout) :: ovb(nv, nv, 3, ncap)
      integer :: p, r, q, unused, s
      integer(int64) :: n1, n2, base
      real(dp) :: acc

      call split4(t, nv, nv, 1, p, r, unused, s)
      n1 = int(nv, int64)
      n2 = n1*nv
      base = p + n2*(r - 1) + n2*n1*(s - 1)
      acc = 0.0_dp
      do q = 1, nv
         acc = acc + vb(base + n1*(q - 1))*vt(q, 2, s)
      end do
      ovb(p, r, 2, s) = acc
   end subroutine ovb2_item

   pure function m2_item(t, nv, ncap, vm) result(v)
      !! vm(p,r,2,s), position t of (nv[p], nv[r], nt)
      !$acc routine seq
      integer(int64), intent(in) :: t, ncap
      integer, intent(in) :: nv
      real(dp), intent(in) :: vm(nv, nv, 3, ncap)
      real(dp) :: v
      integer :: p, r, unused, s

      call split4(t, nv, nv, 1, p, r, unused, s)
      v = vm(p, r, 2, s)
   end function m2_item

   pure function red_sum_item(s, nv, m, red) result(e)
      !! The sum over a of red(a,m,s)
      !$acc routine seq
      integer(int64), intent(in) :: s
      integer, intent(in) :: nv, m
      real(dp), intent(in) :: red(*)
      real(dp) :: e
      integer :: a

      e = 0.0_dp
      do a = 1, nv
         e = e + red(a + int(nv, int64)*((m - 1) + 4*(s - 1)))
      end do
   end function red_sum_item

   pure function gv_item(a, nv, nt, red) result(g)
      !! The sums of dE/dD over the three positions that hold a, over triples 1..nt in order
      !$acc routine seq
      integer, intent(in) :: a, nv, nt
      real(dp), intent(in) :: red(*)
      real(dp) :: g
      integer :: s
      integer(int64) :: b

      g = 0.0_dp
      do s = 1, nt
         b = int(nv, int64)*4*(s - 1) + a
         g = g + (red(b + nv) + red(b + 2*nv) + red(b + 3*nv))
      end do
   end function gv_item

   pure function t1_acc_item(t, no, nv, nt, ncap, tb, trip) result(v)
      !! The V contributions to t1bar(o,c), position t of (no, nv): role 1 is the t1 of the third orbital of a triple, role
      !! 2 of the second, role 3 of the first
      !$acc routine seq
      integer(int64), intent(in) :: t, ncap
      integer, intent(in) :: no, nv, nt
      real(dp), intent(in) :: tb(nv, 3, ncap)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: v
      integer :: o, c, s, unused, unused2

      call split4(t, no, nv, 1, o, c, unused, unused2)
      v = 0.0_dp
      do s = 1, nt
         if (trip(3, s) == o) v = v + tb(c, 1, s)
         if (trip(2, s) == o) v = v + tb(c, 2, s)
         if (trip(1, s) == o) v = v + tb(c, 3, s)
      end do
   end function t1_acc_item

   pure subroutine ov1_item(t, no, nv, nt, ncap, ovb, trip, ovovbar)
      !! ovovbar(i,a,j,b) += sum_s ovb(a,b,1,s) for position t of (nv[a], nv[b]); i and j are those of every triple of the run
      !$acc routine seq
      integer(int64), intent(in) :: t, ncap
      integer, intent(in) :: no, nv, nt
      real(dp), intent(in) :: ovb(nv, nv, 3, ncap)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(inout) :: ovovbar(int(no, int64)*nv*no*nv)
      integer :: a, b, s, unused, unused2
      integer(int64) :: pos
      real(dp) :: sum_s

      call split4(t, nv, nv, 1, a, b, unused, unused2)
      sum_s = 0.0_dp
      do s = 1, nt
         sum_s = sum_s + ovb(a, b, 1, s)
      end do
      pos = trip(1, 1) + int(no, int64)*(a - 1) + int(no, int64)*nv*(trip(2, 1) - 1) + int(no, int64)*nv*no*(b - 1)
      ovovbar(pos) = ovovbar(pos) + sum_s
   end subroutine ov1_item

   pure subroutine ov_role_item(t, role, no, nv, ncap, ovb, trip, ovovbar)
      !! Role 2: ovovbar(i,a,k,c) += ovb(a,c,2,s); role 3: ovovbar(j,b,k,c) += ovb(b,c,3,s), position t of (nv, nv, nt)
      !$acc routine seq
      integer(int64), intent(in) :: t, ncap
      integer, intent(in) :: role, no, nv
      real(dp), intent(in) :: ovb(nv, nv, 3, ncap)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(inout) :: ovovbar(int(no, int64)*nv*no*nv)
      integer :: a, c, s, unused, o1
      integer(int64) :: pos

      call split4(t, nv, nv, 1, a, c, unused, s)
      o1 = trip(role - 1, s)
      pos = o1 + int(no, int64)*(a - 1) + int(no, int64)*nv*(trip(3, s) - 1) + int(no, int64)*nv*no*(c - 1)
      ovovbar(pos) = ovovbar(pos) + ovb(a, c, role, s)
   end subroutine ov_role_item

   pure subroutine swap_full_item(t, nv, g)
      !! g(x,y,K) <-> g(y,x,K), by the thread that owns the smaller position of the pair
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nv
      real(dp), intent(inout) :: g(*)
      integer(int64) :: x, y, kcol, q
      real(dp) :: held

      x = mod(t - 1, int(nv, int64))
      y = mod((t - 1)/nv, int(nv, int64))
      kcol = (t - 1)/(int(nv, int64)*nv)
      q = 1 + y + nv*(x + nv*kcol)
      if (q > t) then
         held = g(t)
         g(t) = g(q)
         g(q) = held
      end if
   end subroutine swap_full_item

   pure subroutine add_bov_item(t, no, nv, o, rows, b_ov_bar)
      !! b_ov_bar(o + no (x-1), P) += rows(x,P), position t of (nv, naux)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, o
      real(dp), intent(in) :: rows(*)
      real(dp), intent(inout) :: b_ov_bar(*)
      integer(int64) :: x, p, pos

      x = mod(t - 1, int(nv, int64)) + 1
      p = (t - 1)/nv + 1
      pos = o + int(no, int64)*(x - 1) + int(no, int64)*nv*(p - 1)
      b_ov_bar(pos) = b_ov_bar(pos) + rows(t)
   end subroutine add_bov_item

   pure subroutine add_t2bar_item(t, no, nv, o, abar, t2bar)
      !! t2bar(m,o,y,x) += Abar(x,y,nv+m), position t of (no[m], nv[y], nv[x])
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, o
      real(dp), intent(in) :: abar(*)
      real(dp), intent(inout) :: t2bar(*)
      integer :: m, y, x, unused
      integer(int64) :: pos

      call split4(t, no, nv, nv, m, y, x, unused)
      pos = m + int(no, int64)*(o - 1) + int(no, int64)*no*(y - 1) + int(no, int64)*no*nv*(x - 1)
      t2bar(pos) = t2bar(pos) + abar(x + int(nv, int64)*(y - 1) + int(nv, int64)*nv*(nv + m - 1))
   end subroutine add_t2bar_item

   pure function b_adjoint_item(t, no, nv, kind, tvbbar, tvbbar2) result(v)
      !! The adjoint of B'(o2,o3) = tvbbar(:,:,o2,o3) + tvbbar2(:,:,o3,o2) at its row f and column w (kind 1: position t of
      !! t2bar(o3,o2,w,f)) or at its row nv + m (kind 2: position t of ooov(o2,m,o3,w))
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, kind
      real(dp), intent(in) :: tvbbar(*), tvbbar2(*)
      real(dp) :: v
      integer :: o2, o3, w, f, m
      integer(int64) :: kk, row, w0, p1, p2

      kk = int(nv + no, int64)
      if (kind == 1) then
         call split4(t, no, no, nv, o3, o2, w, f)
         row = f
      else
         call split4(t, no, no, no, o2, m, o3, w)
         row = nv + m
      end if
      w0 = kk*(w - 1)
      p1 = row + w0 + kk*nv*((o2 - 1) + int(no, int64)*(o3 - 1))
      p2 = row + w0 + kk*nv*((o3 - 1) + int(no, int64)*(o2 - 1))
      v = tvbbar(p1) + tvbbar2(p2)
   end function b_adjoint_item

   pure subroutine sym_t2_item(t, no, nv, x)
      !! x(i,j,a,b) and x(j,i,b,a) both become their mean, written by the thread of the smaller position
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(inout) :: x(*)
      integer :: i, j, a, b
      integer(int64) :: q
      real(dp) :: avg

      call split4(t, no, no, nv, i, j, a, b)
      q = j + int(no, int64)*(i - 1) + int(no, int64)*no*(b - 1) + int(no, int64)*no*nv*(a - 1)
      if (q > t) then
         avg = 0.5_dp*(x(t) + x(q))
         x(t) = avg
         x(q) = avg
      end if
   end subroutine sym_t2_item

   pure subroutine sym_pair_item(t, n1, naux, x)
      !! x(p,q,P) and x(q,p,P) both become their mean, written by the thread of the smaller position
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: n1, naux
      real(dp), intent(inout) :: x(*)
      integer :: p, q, pp, unused
      integer(int64) :: pos
      real(dp) :: avg

      call split4(t, n1, n1, naux, p, q, pp, unused)
      pos = q + int(n1, int64)*(p - 1) + int(n1, int64)*n1*(pp - 1)
      if (pos > t) then
         avg = 0.5_dp*(x(t) + x(pos))
         x(t) = avg
         x(pos) = avg
      end if
   end subroutine sym_pair_item

end module trc_rccsd_triples_reverse
