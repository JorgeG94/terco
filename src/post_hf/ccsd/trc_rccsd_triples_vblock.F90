!
! The perturbative triples (T) of closed-shell RI-CCSD on the DEVICE, in BLOCKS OF THREE VIRTUAL TILES ("vblock"): the same
! quantity as `rccsd_triples_ijk_run` (trc_rccsd_triples_ijk), `rccsd_triples_vtile_run` (trc_rccsd_triples_vtile) and the host
! reference (trc_rccsd_triples), computed so that every device array depends on the tile width m and the occupied block bo
! alone: no Y, no whole B' or t2, no pass over (vv|P), no array of size nv^3, o^2 v^2 or v^2 naux.
!
! UNITS AND KINDS. The virtuals are cut into tiles of width m (the last one shorter). The work unit is a triple of tiles
! C <= B <= A, in the canonical order C ascending, then B, then A. The energy of the ijk header is a sum over a >= b >= c, each
! summand quadratic in a W whose six terms read the amplitudes only at orderings of that same (a,b,c), so the set {a >= b >= c}
! can be partitioned freely: (a,b,c) belongs to the unit (tile(a), tile(b), tile(c)). Inside a unit every array of T is read at an
! ordering of (a,b,c), and a "kind" is one arrangement (Tx,Ty,Tz) of the unit's three tiles: 6 kinds when the tiles are distinct,
! 3 when two coincide, 1 when all do. The kinds of all units cover the cube nv^3 exactly once (an ordered triple (x,y,z) of
! virtuals sorts to one unit and sits in one kind of it), and the cells a >= b >= c of all units cover nv (nv + 1) (nv + 2) / 6.
!
! WORK DEAL. The units are dealt to parts (one per rank) in contiguous ranges of the canonical list, cut by prefix sums of a
! cost model (the cells of every kind, m_x m_y m_z, plus a constant of m^3 for the packs and slices of a unit) that depends on
! (nv, m, parts) alone, so every rank derives the same deal. A unit goes to the part its mid-point of the prefix sum falls in:
! the largest load is at most the mean plus the dearest unit, and a part has no unit when there are more parts than units.
! Contiguous ranges keep C and B (and the slices of the pair (B,C)) resident while A varies.
!
! THE PRODUCTS. With the terms of the ijk header, for an ordered occupied triple (r1,r2,r3) and virtuals (u,v,w)
!     T_(r1,r2,r3)(u,v,w) = sum_K L_r1(Tu,Tv)((u,v), K) B'_Tw(K, w, r2, r3),       W(p,q,r) = sum over the six arrangements
!     (r1,r2,r3) = sigma(i,j,k) of T_(r1,r2,r3) at the virtuals sigma(p,q,r)
! (verified: the energy agrees with the reference and ijk). The occupied orbitals are cut into blocks of bo and the triples
! of blocks I >= J >= K visited in canonical order. For each distinct arrangement beta = (X,Y,Z) of the three blocks, each kind
! (Tx,Ty,Tz) and each r3 in Z, ONE strided batched GEMM over r1 in X:
!     A = the slices of r1 (m_x m_y) x K, stride m_x m_y K            lda = m_x m_y
!     B = B'_Tz(:, :, Y, r3), K x (m_z b_y), contiguous because (w, o2) are adjacent, shared by the batch (stride 0)  ldb = K
!     C = Q(beta, kind), (m_x m_y) x (m_z b_y), stride m_x m_y m_z b_y, r3 after r1:  Q(xy, z, r2, r1, r3)
! which `trc_gemm_batch_t` expresses exactly (sb = 0). The T of every ordered triple of the arrangement is computed, which is
! the set the six W need, so the occupied triples i = j and the arrangements of equal blocks need no special case; a canonical
! triple (i >= j >= k) is energised once, and the i = j = k triples only on request (`diagonal_triples`). The six arrangements
! of a block triple with two equal blocks collapse to three, with all equal to one (`rccsd_triples_vblock_kinds` of the blocks).
!
! THE ENERGY. vtile's V/D/R/s_v algebra (`row_energy_item` there), one `do concurrent` over the flattened (c in C, b in B,
! occupied triple), each item looping a in A with a >= b: its six W are 36 reads of Q (`w_at`), the energy of the rows is added
! in index order per triple, the triples of a unit go to the host and the unit's column of `e_unit(triple, unit)` is filled at
! the triple's canonical position. E(T) is `rccsd_triples_vtile_canonical` of that matrix: the units added in ascending order,
! then the triples with m_o and the 1/3, so E(T) does not depend on bo at all but through the rounding of the GEMMs. The
! (ov|ov) block V reads is vmu, built from b_ov (not read from ints%ovov).
!
! CACHES. The tiles of a unit take ROLES in order of first appearance (equal tiles share one): role r lives in slot r of B' and
! the rows, each keyed by its tile, repacked only when the tile changes. The slices are keyed by their ordered tile pair in six
! slots: while A runs over its tiles, (B,C) and (C,B) are built once.
!
! DEVICE MEMORY (`rccsd_triples_vblock_plan_bytes`), doubles unless noted, o occupied, v virtual, K = v + o, m tile width, bo
! occupied block, both clipped to the sizes of the problem:
!     panel            o^2 v m            the t2 columns (f, w in T; pair) of the tile: where a store panel or the device t2 lands
!     B' slots         3 K m o^2          B'_T(K, w in T, o2, o3) = [t2(o3,o2,w,f) ; -ooov(o2,m',o3,w)], a slot per tile
!     row slots        3 v m naux         the rows (f, y in T) of (vv|P), packed (v m, naux): the slices read these, not b_vv
!     slices           6 o m^2 K          L_r(Tx,Ty)(x,y,K) = [(r x|f y) | t2(m',r,y,x)], one slot per ordered pair of tiles
!     slice GEMM out   o v m^2            (r x | f y) before it is permuted into a slice
!     b_ov rows        3 o m naux         b_ov(r, x in A, B, C; P), for the (ov|ov) block of the unit
!     vmu              9 o^2 m^2          ovov(r, p, s, q) for p and q in A, B, C
!     Q                36 bo^3 m^3        T_kind(x,y,z; r1,r2,r3) of the six arrangements of the block triple and the six kinds
!     energy rows      m^2 bo^3 + bo^3    the energy of each (c, b, occupied triple) row, and of each triple
!     tables           4 (3 bo^3 + 128) bytes: the occupied triples of the block triple (int32) and the small control table
!     staged ooov     8 o^3 m (store route only)  ooov(:, :, :, w in the tile) of the host copy, where the device ooov is not read
! Nothing is nv^3 and none of it grows with the system but the B' slots (3 K m o^2). b_ov (o v naux), t1 and the eps vectors are
! the integrals' and amplitudes' own and not counted.
!
! ROUTES. Where the inputs of a unit come from is chosen by the state of the integrals and the call, not by the numbers:
!   rows of (vv|P)   the mapped b_vv on the device; or, when b_vv is off the device (a private host array) or the node's (vv|P)
!                    window is open, a host gather of the tile's rows (`rccsd_vvtile_gather`, `rccsd_vvstore_gather`) into the
!                    slot's section of `rows` and `update device` of exactly that section
!   t2 and ooov      the device t2 and ooov; or, with an open amplitude store (`rccsd_triples_vblock_compute`'s `store`), the
!                    tile's panel read from the store with `rccsd_t2store_get_panel_pairs` and the ooov rows of the tile copied
!                    from the HOST ooov, both sent to the device by `update device`. The store holds block(w + nv (f-f0), pair) =
!                    t2(o3,o2,w,f) with f the tile: by t2(i,j,a,b) = t2(j,i,b,a) that is exactly panel(f, w, o2, o3), the layout
!                    `bprime_item` reads, so no permutation is needed (the amplitudes have the symmetry)
! A store-fed run reads none of amps%t2, ints%ooov, ints%ovov on the device; vmu comes from b_ov. It checks only what its route
! reads on the device (`amps%t2_check`, `ints%oo_check`, `ints%vv_check`).
!
! PARTS. `parts`/`part` in the options run the contiguous range of units `rccsd_triples_vblock_deal` gives that part; the unit
! energy matrix is zero elsewhere, so the sum of the parts' matrices is the one-part matrix and E(T) of the sum, in canonical
! order, the one-part E(T). The tile and slice keys are reset at the start of every run, so a scratch reused for another range
! trusts nothing it cached.
#include "inc/trc_dc_index.inc"

module trc_rccsd_triples_vblock
   use pic_types, only: dp, int32, int64
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_t2store, only: trc_rccsd_t2store_t, rccsd_t2store_get_panel_pairs
   use trc_rccsd_triples_vtile, only: rccsd_triples_vtile_canonical
   use trc_rccsd_vvstore, only: rccsd_vvstore_gather
   use trc_rccsd_vvtile, only: rccsd_vvtile_gather
   use trc_si, only: si_string
   implicit none
   private

   public :: rccsd_triples_vblock_tile_count, rccsd_triples_vblock_tile_first, rccsd_triples_vblock_tile_size
   public :: rccsd_triples_vblock_units, rccsd_triples_vblock_kinds, rccsd_triples_vblock_unit_cells
   public :: rccsd_triples_vblock_unit_cost, rccsd_triples_vblock_deal, rccsd_triples_vblock_plan_bytes
   public :: trc_rccsd_triples_vblock_options_t, trc_rccsd_triples_vblock_scratch_t
   public :: rccsd_triples_vblock_scratch_bytes, rccsd_triples_vblock_stage_tile, rccsd_triples_vblock_pack_bprime
   public :: rccsd_triples_vblock_stage_rows, rccsd_triples_vblock_stage_slice, rccsd_triples_vblock_stage_vmu
   public :: rccsd_triples_vblock_update_host, rccsd_triples_vblock_run, trc_rccsd_triples_vblock_stats_t
   public :: rccsd_triples_vblock_compute, rccsd_triples_vblock_run_scratch, trc_rccsd_triples_vblock_out_t

   integer, parameter :: MAX_KINDS = 6       !! arrangements of three distinct tiles
   integer, parameter :: SLICE_SLOTS = 6     !! ordered pairs of three distinct tiles
   integer, parameter :: CONTROL_INTS = 128  !! entries of the small control table `ctl` of the kernels
   integer, parameter :: CTL_X0 = 0          !! ctl(1:3): the first virtual of the tile of each role
   integer, parameter :: CTL_SZ = 3          !! ctl(4:6): the virtuals of the tile of each role
   integer, parameter :: CTL_B0 = 6          !! ctl(7:9): the first occupied orbital of the block of each block role
   integer, parameter :: CTL_BS = 9          !! ctl(10:12): the orbitals of the block of each block role
   integer, parameter :: CTL_KID = 12        !! ctl(13:39): the slot of Q of a kind, by the roles of its three tiles
   integer, parameter :: CTL_BID = 39        !! ctl(40:66): the slot of Q of an arrangement, by the roles of its three blocks
   integer, parameter :: CTL_ROLE = 66       !! ctl(67:69): the roles of the tiles A, B, C of the unit
   integer, parameter :: CTL_BROLE = 69      !! ctl(70:72): the roles of the blocks I, J, K of the block triple
   integer(int64), parameter :: INT32_MAX = 2147483647_int64

   type :: trc_rccsd_triples_vblock_options_t
      !! Plain values only. Not trc_rccsd_triples_dev_options_t: it has no occupied block
      integer :: virtual_tile = 0   !! virtuals per tile, m; 0 takes min(nv, 16) until the planner exists
      integer :: occ_block = 0      !! occupied orbitals per block, bo; 0 takes min(no, 4) until the planner exists
      logical :: diagonal_triples = .false.  !! also compute the i = j = k triples (round-off zeros), tests
      integer(int64) :: budget_bytes = 0     !! bytes the scratch may take; 0 takes whatever the device has free
      logical :: verbose = .false.  !! the summary: tiles, blocks, scratch, seconds and flops by stage
      logical :: store_fed = .false.  !! the t2 panels come from an open amplitude store (an argument of the run), not the device t2
      integer :: parts = 1          !! the units are dealt to this many parts (one per rank), in contiguous ranges
      integer :: part = 1           !! the part this call runs, 1..parts
   end type trc_rccsd_triples_vblock_options_t

   type :: trc_rccsd_triples_vblock_stats_t
      !! What one `rccsd_triples_vblock_run` measured
      real(dp) :: seconds = 0.0_dp  !! device wall seconds of the whole call
      real(dp) :: flops = 0.0_dp    !! the GEMM flops the call counted
      real(dp) :: flops_products = 0.0_dp  !! of them, the T products alone (not the slices and vmu)
      integer(int64) :: bytes_store = 0  !! bytes read from the amplitude store (t2 panels)
      integer(int64) :: bytes_rows = 0   !! bytes of (vv|P) rows gathered on the host (a host-fed row source)
      integer(int64) :: bytes_sent = 0   !! bytes `update device` sent: panels, ooov rows and rows
      real(dp) :: seconds_feed = 0.0_dp  !! host gathers and `update device`, apart from the compute stages
      logical :: rows_host = .false.  !! the rows came from the host (private unmapped b_vv or the node's window)
      logical :: store_fed = .false.  !! the t2 panels came from the store
   end type trc_rccsd_triples_vblock_stats_t

   type :: trc_rccsd_triples_vblock_out_t
      !! What `rccsd_triples_vblock_compute` and `_run_scratch` hand back besides E(T)
      real(dp) :: e_t = 0.0_dp                  !! E(T) of the unit energies of the part
      type(trc_rccsd_triples_vblock_stats_t) :: stats
      real(dp), allocatable :: triple_energies(:)   !! m_o E_ijk / 3 in the order i >= j >= k, k fastest
      real(dp), allocatable :: unit_energies(:, :)  !! the (triple, unit) matrix of the partial E_ijk, zeros outside the part
   end type trc_rccsd_triples_vblock_out_t

   type :: unit_plan_t
      !! What a unit shares between its block triples: the tiles (A, B, C), their roles and the slice slots of their pairs
      integer :: unit(3) = 0        !! the tiles A, B, C
      integer :: nr = 0             !! distinct tiles of the unit
      integer :: role_tile(3) = 0   !! the tile of each role
      integer :: tile_roles(3) = 0  !! the role of A, B, C
      integer :: slice_of(3, 3) = 0  !! the slice slot of the ordered pair of roles
   end type unit_plan_t

   type :: trc_rccsd_triples_vblock_scratch_t
      !! The device arrays of one vblock (T) and the plan they were sized for, see the module header
      type(error_t) :: status   !! set by `init`: a refusal leaves its message here and the type empty
      integer :: no = 0
      integer :: nv = 0
      integer :: naux = 0
      integer :: stamp = 0      !! `ints%stamp` of the integrals `init` planned for
      integer :: mtile = 0      !! virtuals per tile, m
      integer :: obl = 0        !! occupied orbitals per block, bo
      integer :: ntiles = 0     !! tiles, ceiling(nv / m)
      integer :: u_first = 1    !! the first and last canonical unit of this part (`select_part`); an empty part has last < first
      integer :: u_last = 0
      logical :: fed = .false.  !! the t2 panels and the ooov rows come from the host (store route): `oov` exists
      logical :: rows_host = .false.  !! the row slots are filled from the host (set by each run from the state of the integrals)
      integer(int64) :: bytes_store = 0, bytes_rows = 0, bytes_sent = 0  !! staged bytes of the last run
      real(dp) :: seconds_feed = 0.0_dp  !! host gathers and `update device`, last run
      integer(int64) :: nblock_triples = 0  !! block triples with work, summed over the units of the last run
      logical :: diagonal = .false.
      logical :: verbose = .false.  !! log the summary after a run (set by the caller of `run_scratch`)
      integer(int64) :: bytes = 0  !! device bytes of the arrays below
      integer :: bp_tile(3) = 0    !! the tile each B' slot (and row slot) holds, 0 none
      integer :: rows_tile(3) = 0
      integer :: sl_key(2, SLICE_SLOTS) = 0  !! the (Tx, Ty) of each slice slot, 0 none
      real(dp) :: seconds_pack = 0.0_dp, seconds_slice = 0.0_dp, seconds_vmu = 0.0_dp, seconds_gemm = 0.0_dp
      real(dp) :: seconds_energy = 0.0_dp  !! device seconds by stage, last run
      real(dp) :: flops_slice = 0.0_dp, flops_vmu = 0.0_dp, flops_gemm = 0.0_dp  !! counted GEMM flops, last run
      real(dp), allocatable :: oov(:)    !! store route: ooov(:, :, :, w in the tile) of the host copy, (no^3, m)
      real(dp), allocatable :: panel(:)  !! the t2 columns of a tile, (nv m, no^2): panel(f + nv (w - w0), o2 + no (o3 - 1))
      real(dp), allocatable :: bp(:)     !! 3 slots of B'_T(K, w, o2, o3), K = nv + no
      real(dp), allocatable :: rows(:)   !! 3 slots of the rows (f, y in T) of (vv|P), packed (nv m_T, naux)
      real(dp), allocatable :: sl(:)     !! 6 slots of the slices L_r(Tx,Ty), (m_x m_y, K, no)
      real(dp), allocatable :: stg(:)    !! the slice GEMM's output (no m_x, nv m_y)
      real(dp), allocatable :: bv(:)     !! b_ov(r, p in the three tiles; P), (no 3m, naux)
      real(dp), allocatable :: vmu(:)    !! ovov(r, p, s, q), p, q in the three tiles: (no 3m, no 3m)
      real(dp), allocatable :: q(:)      !! T of the block triple: 6 arrangements x 6 kinds x (m^3 bo^3)
      real(dp), allocatable :: part(:)   !! the energy of each (c, b, occupied triple) row, (m, m, bo^3)
      real(dp), allocatable :: etri(:)   !! the energy of each occupied triple of the block triple
      integer, allocatable :: trip(:, :)  !! (i,j,k) of each occupied triple of the block triple, (3, bo^3)
      integer, allocatable :: ctl(:)     !! the control table of the kernels
   contains
      procedure :: init => scratch_init
      procedure :: release => scratch_release
      procedure :: select_part => scratch_select_part
   end type trc_rccsd_triples_vblock_scratch_t

contains

   pure function rccsd_triples_vblock_tile_count(nv, m) result(n)
      !! Tiles of width m (the last one shorter) over nv virtuals
      integer, intent(in) :: nv, m
      integer :: n

      n = (nv + m - 1)/m
   end function rccsd_triples_vblock_tile_count

   pure function rccsd_triples_vblock_tile_first(m, tile) result(first)
      !! The first virtual (1-based) of a tile (1-based)
      integer, intent(in) :: m, tile
      integer :: first

      first = (tile - 1)*m + 1
   end function rccsd_triples_vblock_tile_first

   pure function rccsd_triples_vblock_tile_size(nv, m, tile) result(n)
      !! The virtuals of a tile: m, or fewer for the last
      integer, intent(in) :: nv, m, tile
      integer :: n

      n = min(m, nv - (tile - 1)*m)
   end function rccsd_triples_vblock_tile_size

   pure subroutine rccsd_triples_vblock_units(nv, m, units)
      !! The units (A, B, C) as tile numbers, A >= B >= C, in the canonical order: C ascending, then B, then A
      integer, intent(in) :: nv, m
      integer, allocatable, intent(out) :: units(:, :)

      integer :: nt, ta, tb, tc, n

      nt = rccsd_triples_vblock_tile_count(nv, m)
      allocate (units(3, int(nt, int64)*(nt + 1)*(nt + 2)/6))
      n = 0
      do tc = 1, nt
         do tb = tc, nt
            do ta = tb, nt
               n = n + 1
               units(:, n) = [ta, tb, tc]
            end do
         end do
      end do
   end subroutine rccsd_triples_vblock_units

   pure subroutine rccsd_triples_vblock_kinds(unit, nk, kinds)
      !! The distinct arrangements (Tx, Ty, Tz) of the tiles of a unit (A, B, C), as tile numbers: nk = 6, 3 or 1. The order is
      !! that of the six permutations (1,2,3) (1,3,2) (2,1,3) (2,3,1) (3,1,2) (3,2,1) of the unit's entries, a repeat dropped
      integer, intent(in) :: unit(3)
      integer, intent(out) :: nk
      integer, intent(out) :: kinds(3, MAX_KINDS)

      integer, parameter :: PERM(3, MAX_KINDS) = reshape([1, 2, 3, 1, 3, 2, 2, 1, 3, 2, 3, 1, 3, 1, 2, 3, 2, 1], [3, MAX_KINDS])
      integer :: s, j
      logical :: seen

      nk = 0
      kinds = 0
      do s = 1, MAX_KINDS
         seen = .false.
         do j = 1, nk
            if (all(kinds(:, j) == unit(PERM(:, s)))) seen = .true.
         end do
         if (.not. seen) then
            nk = nk + 1
            kinds(:, nk) = unit(PERM(:, s))
         end if
      end do
   end subroutine rccsd_triples_vblock_kinds

   pure function rccsd_triples_vblock_unit_cells(nv, m, unit) result(n)
      !! The cells (a, b, c), a in A, b in B, c in C with a >= b >= c, of a unit: all m_A m_B m_C when the tiles differ,
      !! n (n + 1) / 2 times the other when two coincide and n (n + 1) (n + 2) / 6 when all do
      integer, intent(in) :: nv, m
      integer, intent(in) :: unit(3)
      integer(int64) :: n

      integer(int64) :: sa, sb, sc

      sa = rccsd_triples_vblock_tile_size(nv, m, unit(1))
      sb = rccsd_triples_vblock_tile_size(nv, m, unit(2))
      sc = rccsd_triples_vblock_tile_size(nv, m, unit(3))
      if (unit(1) == unit(3)) then
         n = sa*(sa + 1)*(sa + 2)/6
      else if (unit(1) == unit(2)) then
         n = sa*(sa + 1)/2*sc
      else if (unit(2) == unit(3)) then
         n = sa*(sb*(sb + 1)/2)
      else
         n = sa*sb*sc
      end if
   end function rccsd_triples_vblock_unit_cells

   pure function rccsd_triples_vblock_unit_cost(nv, m, unit) result(cost)
      !! The modelled cost of a unit: the cells of all its kinds, m_x m_y m_z, plus m^3 for the packs and slices
      integer, intent(in) :: nv, m
      integer, intent(in) :: unit(3)
      real(dp) :: cost

      integer :: nk, k, j
      integer :: kinds(3, MAX_KINDS)
      real(dp) :: cells

      call rccsd_triples_vblock_kinds(unit, nk, kinds)
      cost = real(m, dp)**3
      do k = 1, nk
         cells = 1.0_dp
         do j = 1, 3
            cells = cells*real(rccsd_triples_vblock_tile_size(nv, m, kinds(j, k)), dp)
         end do
         cost = cost + cells
      end do
   end function rccsd_triples_vblock_unit_cost

   pure subroutine rccsd_triples_vblock_deal(nv, m, parts, first, last, load)
      !! The contiguous range first(p)..last(p) of the canonical units of each part p = 1..parts (an empty part has
      !! last = first - 1), and its modelled load. A unit goes to the part its mid-point of the prefix sum of the cost model
      !! falls in
      integer, intent(in) :: nv, m, parts
      integer, allocatable, intent(out) :: first(:), last(:)
      real(dp), allocatable, intent(out) :: load(:)

      integer, allocatable :: units(:, :)
      real(dp), allocatable :: cost(:)
      real(dp) :: before, total
      integer :: u, nu, p

      call rccsd_triples_vblock_units(nv, m, units)
      nu = size(units, 2)
      allocate (cost(nu), first(parts), last(parts), load(parts))
      do u = 1, nu
         cost(u) = rccsd_triples_vblock_unit_cost(nv, m, units(:, u))
      end do
      total = sum(cost)
      first = nu + 1
      last = nu
      load = 0.0_dp
      before = 0.0_dp
      do u = 1, nu
         p = min(int((before + 0.5_dp*cost(u))*parts/total) + 1, parts)
         if (first(p) > nu) first(p) = u
         last(p) = u
         load(p) = load(p) + cost(u)
         before = before + cost(u)
      end do
      ! an empty part sits after the last unit it could have had, so its range reads first = last + 1
      do p = 1, parts
         if (last(p) < first(p)) then
            first(p) = 1
            last(p) = 0
            if (p > 1) then
               first(p) = last(p - 1) + 1
               last(p) = last(p - 1)
            end if
         end if
      end do
   end subroutine rccsd_triples_vblock_deal

   pure function rccsd_triples_vblock_plan_bytes(no, nv, naux, m, bo, fed) result(bytes)
      !! Device bytes of the scratch for tile width m and occupied block bo (module header, DEVICE MEMORY); m and bo are
      !! clipped to nv and no. `fed` (store route) adds the staged ooov rows, 8 o^3 m
      integer, intent(in) :: no, nv, naux, m, bo
      logical, intent(in), optional :: fed
      integer(int64) :: bytes

      integer(int64) :: o, v, x, k, mm, b

      o = no
      v = nv
      x = naux
      k = v + o
      mm = min(m, nv)
      b = min(bo, no)
      bytes = 8_int64*(o*o*v*mm + 3_int64*k*mm*o*o + 3_int64*v*mm*x + 6_int64*o*mm*mm*k + o*v*mm*mm + 3_int64*o*mm*x + &
                       9_int64*o*o*mm*mm + 36_int64*b*b*b*mm*mm*mm + mm*mm*b*b*b + b*b*b) + &
              4_int64*(3_int64*b*b*b + CONTROL_INTS)
      if (present(fed)) then
         if (fed) bytes = bytes + 8_int64*o*o*o*mm
      end if
   end function rccsd_triples_vblock_plan_bytes

   function rccsd_triples_vblock_scratch_bytes(ts) result(bytes)
      !! The bytes of the arrays a scratch holds, summed from their sizes: what `init` planned, to compare with the plan
      type(trc_rccsd_triples_vblock_scratch_t), intent(in) :: ts
      integer(int64) :: bytes

      bytes = 0
      if (allocated(ts%panel)) bytes = bytes + 8_int64*size(ts%panel, kind=int64)
      if (allocated(ts%oov)) bytes = bytes + 8_int64*size(ts%oov, kind=int64)
      if (allocated(ts%bp)) bytes = bytes + 8_int64*size(ts%bp, kind=int64)
      if (allocated(ts%rows)) bytes = bytes + 8_int64*size(ts%rows, kind=int64)
      if (allocated(ts%sl)) bytes = bytes + 8_int64*size(ts%sl, kind=int64)
      if (allocated(ts%stg)) bytes = bytes + 8_int64*size(ts%stg, kind=int64)
      if (allocated(ts%bv)) bytes = bytes + 8_int64*size(ts%bv, kind=int64)
      if (allocated(ts%vmu)) bytes = bytes + 8_int64*size(ts%vmu, kind=int64)
      if (allocated(ts%q)) bytes = bytes + 8_int64*size(ts%q, kind=int64)
      if (allocated(ts%part)) bytes = bytes + 8_int64*size(ts%part, kind=int64)
      if (allocated(ts%etri)) bytes = bytes + 8_int64*size(ts%etri, kind=int64)
      if (allocated(ts%trip)) bytes = bytes + 4_int64*size(ts%trip, kind=int64)
      if (allocated(ts%ctl)) bytes = bytes + 4_int64*size(ts%ctl, kind=int64)
   end function rccsd_triples_vblock_scratch_bytes

   subroutine scratch_init(this, ints, opts)
      !! ---------------------------------------------------------------------
      !! the scratch
      !! ---------------------------------------------------------------------
      !! Sizes the arrays for (m, bo) and maps them; a refusal is in `this%status` and leaves the type empty
      class(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_options_t), intent(in) :: opts

      integer(int64) :: o, v, x, k, mm, b
      integer :: m, bo, ierr

      call this%release()
      call this%status%clear()
      if (ints%stamp == 0 .or. .not. allocated(ints%b_ov) .or. .not. ints%has_vv() .or. .not. allocated(ints%ooov) .or. &
          .not. allocated(ints%eps_o) .or. .not. allocated(ints%eps_v)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the integral blocks are empty (no successful build)")
         return
      end if
      ! only what the route reads on the device: b_vv unless the rows come from the host, the ooov block unless the store feeds
      if (.not. rows_from_host(ints)) then
         if (.not. ints%vv_check("trc_rccsd_triples_vblock", this%status)) return
      end if
      if (.not. opts%store_fed) then
         if (.not. ints%oo_check("trc_rccsd_triples_vblock", this%status)) return
      end if
      if (opts%parts < 1 .or. opts%part < 1 .or. opts%part > opts%parts) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the part "//to_string(opts%part)//" of "// &
                              to_string(opts%parts)//" does not exist")
         return
      end if
      if (ints%no < 1 .or. ints%nv < 1) then
         call this%status%set(ERROR_VALIDATION, &
                              "trc_rccsd_triples_vblock: no occupied or no virtual orbitals: there are no triples")
         return
      end if
      if (opts%virtual_tile < 0 .or. opts%occ_block < 0 .or. opts%budget_bytes < 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: a negative virtual tile, occupied block or budget")
         return
      end if
      m = min(merge(opts%virtual_tile, 16, opts%virtual_tile > 0), ints%nv)
      bo = min(merge(opts%occ_block, 4, opts%occ_block > 0), ints%no)
      o = ints%no
      v = ints%nv
      x = ints%naux
      k = v + o
      mm = m
      b = bo
      ! the GEMM dimensions and leading dimensions are 32-bit: the slice GEMM's o m and v m, the vmu GEMM's 3 o m, the
      ! products' m^2 and K
      if (o*v > INT32_MAX .or. v*mm > INT32_MAX .or. 3_int64*o*mm > INT32_MAX .or. mm*mm*b > INT32_MAX .or. k > INT32_MAX) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: a GEMM dimension would pass 2^31-1 ("// &
                              to_string(ints%no)//" occupied, "//to_string(ints%nv)//" virtual, tile "//to_string(m)// &
                              ", block "//to_string(bo)//")")
         return
      end if
      this%bytes = rccsd_triples_vblock_plan_bytes(ints%no, ints%nv, ints%naux, m, bo, opts%store_fed)
      if (opts%budget_bytes > 0 .and. this%bytes > opts%budget_bytes) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the budget of "//to_string(opts%budget_bytes)// &
                              " bytes does not hold the plan for tiles of "//to_string(m)//" virtuals and blocks of "// &
                              to_string(bo)//" occupied orbitals: "//to_string(this%bytes)//" bytes (o "//to_string(ints%no)// &
                              ", v "//to_string(ints%nv)//", naux "//to_string(ints%naux)//")")
         this%bytes = 0
         return
      end if
      if (.not. device_memory_fits(this%status, "trc_rccsd_triples_vblock: the (T) scratch (o "//to_string(ints%no)//", v "// &
                                   to_string(ints%nv)//", naux "//to_string(ints%naux)//", tiles of "//to_string(m)// &
                                   " virtuals, blocks of "//to_string(bo)//" occupied orbitals)", this%bytes, &
                                   hint="lower --cc-triples-budget or use --cc-triples reference (the host)")) then
         this%bytes = 0
         return
      end if
      this%no = ints%no
      this%nv = ints%nv
      this%naux = ints%naux
      this%mtile = m
      this%obl = bo
      this%ntiles = rccsd_triples_vblock_tile_count(ints%nv, m)
      this%diagonal = opts%diagonal_triples
      this%fed = opts%store_fed
      call this%select_part(opts%parts, opts%part)
      ierr = 0
      if (this%fed) allocate (this%oov(o*o*o*mm), stat=ierr)
      if (ierr == 0) allocate (this%panel(o*o*v*mm), stat=ierr)
      if (ierr == 0) allocate (this%bp(3_int64*k*mm*o*o), stat=ierr)
      if (ierr == 0) allocate (this%rows(3_int64*v*mm*x), stat=ierr)
      if (ierr == 0) allocate (this%sl(6_int64*o*mm*mm*k), stat=ierr)
      if (ierr == 0) allocate (this%stg(o*v*mm*mm), stat=ierr)
      if (ierr == 0) allocate (this%bv(3_int64*o*mm*x), stat=ierr)
      if (ierr == 0) allocate (this%vmu(9_int64*o*o*mm*mm), stat=ierr)
      if (ierr == 0) allocate (this%q(36_int64*b*b*b*mm*mm*mm), stat=ierr)
      if (ierr == 0) allocate (this%part(mm*mm*b*b*b), stat=ierr)
      if (ierr == 0) allocate (this%etri(b*b*b), stat=ierr)
      if (ierr == 0) allocate (this%trip(3, b*b*b), stat=ierr)
      if (ierr == 0) allocate (this%ctl(CONTROL_INTS), stat=ierr)
      if (ierr /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the host arrays of the plan could not be allocated")
         call scratch_free(this)
         return
      end if
      this%ctl = 0
      this%trip = 0
      !$acc enter data create(this%panel, this%bp, this%rows, this%sl, this%stg, this%bv, this%vmu, this%q, this%part, &
      !$acc                   this%etri, this%trip, this%ctl)
      if (this%fed) then
         !$acc enter data create(this%oov)
      end if
      this%stamp = ints%stamp
   end subroutine scratch_init

   subroutine scratch_free(this)
      !! Frees what is allocated; the device copies only when `init` mapped them (all or none)
      class(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: this

      if (this%stamp /= 0) then
         !$acc exit data delete(this%panel, this%bp, this%rows, this%sl, this%stg, this%bv, this%vmu, this%q, this%part, &
         !$acc                  this%etri, this%trip, this%ctl)
         if (this%fed) then
            !$acc exit data delete(this%oov)
         end if
      end if
      if (allocated(this%oov)) deallocate (this%oov)
      if (allocated(this%panel)) deallocate (this%panel)
      if (allocated(this%bp)) deallocate (this%bp)
      if (allocated(this%rows)) deallocate (this%rows)
      if (allocated(this%sl)) deallocate (this%sl)
      if (allocated(this%stg)) deallocate (this%stg)
      if (allocated(this%bv)) deallocate (this%bv)
      if (allocated(this%vmu)) deallocate (this%vmu)
      if (allocated(this%q)) deallocate (this%q)
      if (allocated(this%part)) deallocate (this%part)
      if (allocated(this%etri)) deallocate (this%etri)
      if (allocated(this%trip)) deallocate (this%trip)
      if (allocated(this%ctl)) deallocate (this%ctl)
      this%no = 0
      this%nv = 0
      this%naux = 0
      this%stamp = 0
      this%mtile = 0
      this%obl = 0
      this%ntiles = 0
      this%u_first = 1
      this%u_last = 0
      this%fed = .false.
      this%rows_host = .false.
      this%bytes = 0
      this%bp_tile = 0
      this%rows_tile = 0
      this%sl_key = 0
   end subroutine scratch_free

   subroutine scratch_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: this

      call scratch_free(this)
   end subroutine scratch_release

   subroutine scratch_select_part(this, parts, part)
      !! This scratch runs the contiguous range of canonical units of `part` of `parts` (`rccsd_triples_vblock_deal`)
      class(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: this
      integer, intent(in) :: parts, part

      integer, allocatable :: first(:), last(:)
      real(dp), allocatable :: load(:)

      call rccsd_triples_vblock_deal(this%nv, this%mtile, parts, first, last, load)
      this%u_first = first(part)
      this%u_last = last(part)
   end subroutine scratch_select_part

   function rows_from_host(ints) result(host)
      !! The row slots are filled from the host (vv|P): it is in the node's window, or a private copy that is off the device
      type(trc_rccsd_ints_t), intent(in) :: ints
      logical :: host

      host = ints%vv_store%is_open() .or. .not. ints%vv_mapped
   end function rows_from_host

   subroutine lap(la, clock, acc)
      !! Adds the device seconds since the clock was started to `acc` and restarts it
      type(trc_linalg_t), intent(in) :: la
      type(timer_type), intent(inout) :: clock
      real(dp), intent(inout) :: acc

      call la%sync()
      acc = acc + clock%get_elapsed_time()
      call clock%start()
   end subroutine lap

   subroutine rccsd_triples_vblock_update_host(ts)
      !! `update self` of the staged arrays: for a test that reads them on the host
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts

      !$acc update self(ts%panel, ts%bp, ts%rows, ts%sl, ts%stg, ts%bv, ts%vmu, ts%q, ts%part, ts%etri)
   end subroutine rccsd_triples_vblock_update_host

   subroutine rccsd_triples_vblock_stage_tile(ints, amps, ts, la, slot, tile, store)
      !! Slot `slot` of B' and of the rows holds `tile` afterwards. The t2 panel comes from the device t2 (resident route, the
      !! one place the device t2 is read) or from the open amplitude `store` (store route: the panel and the ooov rows of the
      !! tile are filled on the host and sent), B' is packed from it and from ooov; the rows come from the mapped b_vv or,
      !! when `ts%rows_host`, from the host (vv|P). A slot that already holds the tile is left alone
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: slot, tile
      type(trc_rccsd_t2store_t), intent(in), optional :: store

      type(timer_type) :: clock

      if (ts%bp_tile(slot) /= tile) then
         if (ts%fed) then
            if (.not. present(store)) then
               call ts%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the store route needs the amplitude store")
               return
            end if
            call feed_tile(ints, ts, la, tile, store)
            if (ts%status%has_error()) return
         end if
         call la%sync()
         call clock%start()
         if (.not. ts%fed) then
            call kernel_panel_from_t2(ts%no, ts%nv, ts%mtile, rccsd_triples_vblock_tile_first(ts%mtile, tile), &
                                      rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, tile), amps%t2, ts%panel)
         end if
         call rccsd_triples_vblock_pack_bprime(ints, ts, slot, tile)
         call lap(la, clock, ts%seconds_pack)
      end if
      if (ts%rows_tile(slot) /= tile) then
         call la%sync()
         call clock%start()
         call rccsd_triples_vblock_stage_rows(ints, ts, slot, tile)
         if (ts%rows_host) then
            call lap(la, clock, ts%seconds_feed)
         else
            call lap(la, clock, ts%seconds_pack)
         end if
      end if
   end subroutine rccsd_triples_vblock_stage_tile

   subroutine feed_tile(ints, ts, la, tile, store)
      !! Store route: `ts%panel(1:nv m_T no^2)` = the tile's t2 columns for every pair from the store (a plain copy, the layout
      !! of `panel_item`: block(w + nv (f-f0), pair) = t2(o3,o2,w,f) is panel(f, w, o2, o3) = t2(o3,o2,w,f) by t2(i,j,a,b) =
      !! t2(j,i,b,a), which the amplitudes have), and `ts%oov(1:no^3 m_T)` = ooov(:, :, :, w in the tile) of the HOST copy, each
      !! sent with `update device` of exactly that section
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: tile
      type(trc_rccsd_t2store_t), intent(in) :: store

      type(timer_type) :: clock
      integer :: w0, mx
      integer(int64) :: n, n3
      logical :: ok

      w0 = rccsd_triples_vblock_tile_first(ts%mtile, tile)
      mx = rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, tile)
      n = int(ts%nv, int64)*mx*ts%no*ts%no
      n3 = int(ts%no, int64)*ts%no*ts%no*mx
      call la%sync()
      call clock%start()
      call rccsd_t2store_get_panel_pairs(store, w0, w0 + mx - 1, ts%panel, ok)
      if (.not. ok) then
         call ts%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the amplitude store refused the panel of the tile "// &
                            to_string(tile)//" (not open, or the columns are outside it)")
         return
      end if
      call copy_ooov_tile(ts%no, ts%nv, mx, w0, ints%ooov, ts%oov)
      !$acc update device(ts%panel(1:n))
      !$acc update device(ts%oov(1:n3))
      call lap(la, clock, ts%seconds_feed)
      ts%bytes_store = ts%bytes_store + 8_int64*n
      ts%bytes_sent = ts%bytes_sent + 8_int64*(n + n3)
   end subroutine feed_tile

   subroutine copy_ooov_tile(no, nv, mx, w0, ooov, oov)
      !! oov(:, w) = ooov(:, :, :, w0 + w - 1) for w = 1..mx, on the host: the virtual index is the slowest, so it is one run
      integer, intent(in) :: no, nv, mx, w0
      real(dp), intent(in) :: ooov(no*no*no, nv)
      real(dp), intent(inout) :: oov(no*no*no, *)

      oov(:, 1:mx) = ooov(:, w0:w0 + mx - 1)
   end subroutine copy_ooov_tile

   subroutine rccsd_triples_vblock_pack_bprime(ints, ts, slot, tile)
      !! B'_T(K, w, o2, o3) of slot `slot` from `ts%panel` (the tile's t2 columns for every pair) and ooov:
      !! [t2(o3,o2,w,f) ; -ooov(o2,m',o3,w)], K = nv + no, w the tile's virtuals. The ooov rows are the device ooov
      !! (resident route) or the tile's staged rows `ts%oov` (store route)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      integer, intent(in) :: slot, tile

      integer :: w0, mx

      w0 = rccsd_triples_vblock_tile_first(ts%mtile, tile)
      mx = rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, tile)
      if (ts%fed) then
         call kernel_pack_bprime(ts%no, ts%nv, ts%mtile, slot, mx, ts%panel, ts%oov, size(ts%oov, kind=int64), 1, ts%bp)
      else
         call kernel_pack_bprime(ts%no, ts%nv, ts%mtile, slot, mx, ts%panel, ints%ooov, size(ints%ooov, kind=int64), w0, ts%bp)
      end if
      ts%bp_tile(slot) = tile
   end subroutine rccsd_triples_vblock_pack_bprime

   subroutine rccsd_triples_vblock_stage_rows(ints, ts, slot, tile)
      !! The rows (f, y in the tile) of (vv|P) of slot `slot`, packed (nv m_T, naux): the ROW SOURCE. On the device a gather
      !! from the mapped b_vv. With `ts%rows_host` (the node's window is open, or b_vv is a private host array off the device)
      !! the slot's section is gathered on the host and sent with `update device` of exactly that section
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      integer, intent(in) :: slot, tile

      integer :: y0, my
      integer(int64) :: off, n

      y0 = rccsd_triples_vblock_tile_first(ts%mtile, tile)
      my = rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, tile)
      if (ts%rows_host) then
         off = int(slot - 1, int64)*ts%nv*ts%mtile*ts%naux
         n = int(ts%nv, int64)*my*ts%naux
         if (ints%vv_store%is_open()) then
            call rccsd_vvstore_gather(ints%vv_store, my, y0, ts%rows(off + 1))
         else
            call rccsd_vvtile_gather(ts%nv, my, y0, ts%naux, ints%b_vv, ts%rows(off + 1))
         end if
         !$acc update device(ts%rows(off + 1:off + n))
         ts%bytes_rows = ts%bytes_rows + 8_int64*n
         ts%bytes_sent = ts%bytes_sent + 8_int64*n
      else
         call kernel_gather_rows(ts%nv, ts%naux, ts%mtile, slot, y0, my, ints%b_vv, ts%rows)
      end if
      ts%rows_tile(slot) = tile
   end subroutine rccsd_triples_vblock_stage_rows

   subroutine rccsd_triples_vblock_stage_slice(ints, ts, la, sl_slot, tile_x, tile_y, slot_y)
      !! The slice slot `sl_slot` holds L_r(Tx,Ty)(x,y,K) = [(r x|f y) | t2(m',r,y,x)] for every occupied r, packed
      !! (m_x m_y, K, no): the integral part is ONE GEMM of the rows b_ov(r, x in Tx; P) against the rows of Ty (slot
      !! `slot_y`), the t2 columns are rows f in Tx of B'_Ty = t2(m',r,y,f), read from the slot of Ty on the device
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: sl_slot, tile_x, tile_y, slot_y

      type(timer_type) :: clock
      integer :: no, nv, naux, m, mx, my, x0, kd
      integer(int64) :: rows_off

      no = ts%no
      nv = ts%nv
      naux = ts%naux
      m = ts%mtile
      kd = nv + no
      mx = rccsd_triples_vblock_tile_size(nv, m, tile_x)
      my = rccsd_triples_vblock_tile_size(nv, m, tile_y)
      x0 = rccsd_triples_vblock_tile_first(m, tile_x)
      rows_off = int(slot_y - 1, int64)*nv*m*naux
      call la%sync()
      call clock%start()
      ! (r x | f y) = sum_P b_ov(r + no (x-1), P) rows_Ty(f + nv (y-1), P): rows (r, x in Tx) are one contiguous block of b_ov
      call la%gemm("N", "T", no*mx, nv*my, naux, 1.0_dp, ints%b_ov(1 + no*(x0 - 1), 1), no*nv, ts%rows(rows_off + 1), nv*my, &
                   0.0_dp, ts%stg, no*mx)
      call kernel_perm_slice(no, nv, mx, my, x0, int(slot_y - 1, int64)*kd*m*no*no, int(sl_slot - 1, int64)*no*m*m*kd, &
                             ts%stg, ts%bp, size(ts%bp, kind=int64), ts%sl, size(ts%sl, kind=int64))
      call lap(la, clock, ts%seconds_slice)
      ts%flops_slice = ts%flops_slice + 2.0_dp*no*mx*nv*my*naux
      ts%sl_key(:, sl_slot) = [tile_x, tile_y]
   end subroutine rccsd_triples_vblock_stage_slice

   subroutine rccsd_triples_vblock_stage_vmu(ints, ts, la, tiles)
      !! vmu(r + no (p'-1), s + no (q'-1)) = ovov(r, p, s, q) = sum_P b_ov(r,p;P) b_ov(s,q;P) for p, q in the tiles A, B, C
      !! of a unit (p' = the position of p in the three tiles of m positions each: a short tile leaves zeros), as one GEMM of
      !! the gathered rows b_ov(r, p; P) with itself: ijk's `fed_vm`, without the whole (ov|ov) block on the device
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: tiles(3)

      type(timer_type) :: clock
      integer :: j, n3

      do j = 1, 3
         ts%ctl(CTL_X0 + j) = rccsd_triples_vblock_tile_first(ts%mtile, tiles(j))
         ts%ctl(CTL_SZ + j) = rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, tiles(j))
      end do
      !$acc update device(ts%ctl(1:CONTROL_INTS))
      call la%sync()
      call clock%start()
      call kernel_gather_bv(ts%no, ts%nv, ts%naux, ts%mtile, ints%b_ov, ts%ctl, ts%bv)
      n3 = 3*ts%no*ts%mtile
      call la%gemm("N", "T", n3, n3, ts%naux, 1.0_dp, ts%bv, n3, ts%bv, n3, 0.0_dp, ts%vmu, n3)
      call lap(la, clock, ts%seconds_vmu)
      ts%flops_vmu = ts%flops_vmu + 2.0_dp*n3*n3*ts%naux
   end subroutine rccsd_triples_vblock_stage_vmu

   subroutine kernel_panel_from_t2(no, nv, mtile, w0, mx, t2, panel)
      !! ---------------------------------------------------------------------
      !! the kernels. Each takes its arrays as explicit-shape dummies and runs one
      !! `do concurrent` over ONE flattened index, whose body calls an item routine
      !! of this module and assigns one array element. No `x%name` appears in any.
      !! ---------------------------------------------------------------------
      !! panel(f + nv (wl-1), o2 + no (o3-1)) = t2(o3,o2,w0+wl-1,f) for the mx columns of the tile: the panel source from
      !! the t2 on the device
      integer, intent(in) :: no, nv, mtile, w0, mx
      real(dp), intent(in) :: t2(int(no, int64)*no*nv*nv)
      real(dp), intent(out) :: panel(int(no, int64)*no*nv*mtile)
      integer(int64) :: t, n

      n = int(no, int64)*no*nv*mx
      do concurrent(t=1:n)
         panel(t) = panel_item(TRC_DC_INDEX(t), no, nv, mx, w0, t2)
      end do
   end subroutine kernel_panel_from_t2

   subroutine kernel_pack_bprime(no, nv, mtile, slot, mx, panel, ooov, nooov, ow0, bp)
      !! B'_T of slot `slot` from the panel and the ooov array (`nooov` doubles: the whole ooov, whose tile starts at virtual
      !! ow0 = w0, or the staged rows of the tile, which start at ow0 = 1)
      integer, intent(in) :: no, nv, mtile, slot, mx, ow0
      integer(int64), intent(in) :: nooov
      real(dp), intent(in) :: panel(int(no, int64)*no*nv*mtile)
      real(dp), intent(in) :: ooov(nooov)
      real(dp), intent(inout) :: bp(3_int64*(nv + no)*mtile*no*no)
      integer(int64) :: t, n, off

      n = int(nv + no, int64)*mx*no*no
      off = int(slot - 1, int64)*(nv + no)*mtile*no*no
      do concurrent(t=1:n)
         bp(off + t) = bprime_item(TRC_DC_INDEX(t), no, nv, mx, ow0, panel, ooov)
      end do
   end subroutine kernel_pack_bprime

   subroutine kernel_gather_rows(nv, naux, mtile, slot, y0, my, b_vv, rows)
      !! rows of slot `slot`: (f + nv (yl-1), P) = b_vv(f + nv (y0+yl-2), P), packed (nv my, naux)
      integer, intent(in) :: nv, naux, mtile, slot, y0, my
      real(dp), intent(in) :: b_vv(int(nv, int64)*nv*naux)
      real(dp), intent(inout) :: rows(3_int64*nv*mtile*naux)
      integer(int64) :: t, n, off

      n = int(nv, int64)*my*naux
      off = int(slot - 1, int64)*nv*mtile*naux
      do concurrent(t=1:n)
         rows(off + t) = rows_item(TRC_DC_INDEX(t), nv, my, y0, b_vv)
      end do
   end subroutine kernel_gather_rows

   subroutine kernel_perm_slice(no, nv, mx, my, x0, boff, soff, stg, bp, nbp, sl, nsl)
      !! The slice of one (Tx, Ty): the integral columns from the GEMM output `stg`, the t2 columns from B'_Ty, whose slot
      !! starts at element boff + 1 of `bp`; written from element soff + 1 of `sl`
      integer, intent(in) :: no, nv, mx, my, x0
      integer(int64), intent(in) :: boff, soff, nbp, nsl
      real(dp), intent(in) :: stg(int(no, int64)*mx*nv*my)
      real(dp), intent(in) :: bp(nbp)
      real(dp), intent(inout) :: sl(nsl)
      integer(int64) :: t, n

      n = int(mx, int64)*my*(nv + no)*no
      do concurrent(t=1:n)
         sl(soff + t) = slice_item(TRC_DC_INDEX(t), no, nv, mx, my, x0, boff, stg, bp)
      end do
   end subroutine kernel_perm_slice

   subroutine kernel_gather_bv(no, nv, naux, mtile, b_ov, ctl, bv)
      !! bv(r + no (p'-1), P) = b_ov(r + no (x-1), P) for the virtual x at position p' of the three tiles, 0 past a short tile
      integer, intent(in) :: no, nv, naux, mtile
      real(dp), intent(in) :: b_ov(int(no, int64)*nv*naux)
      integer, intent(in) :: ctl(CONTROL_INTS)
      real(dp), intent(out) :: bv(3_int64*no*mtile*naux)
      integer(int64) :: t, n

      n = 3_int64*no*mtile*naux
      do concurrent(t=1:n)
         bv(t) = bv_item(TRC_DC_INDEX(t), no, nv, mtile, b_ov, ctl)
      end do
   end subroutine kernel_gather_bv

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies, scalars
      !! only. A flat 1-based index t is the position in the array that is written,
      !! first index fastest. A call in a `do concurrent` body passes the loop index through the TRC_DC_INDEX macro
      !! (inc/trc_dc_index.inc). The same routine as trc_rccsd_triples_vtile's private `split4`, which cannot be used from here
      !! ---------------------------------------------------------------------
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

   pure function panel_item(t, no, nv, mx, w0, t2) result(v)
      !! panel(f, wl, o2, o3), position t of (nv, mx, no, no): t2(o3,o2,w0+wl-1,f)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, mx, w0
      real(dp), intent(in) :: t2(int(no, int64)*no*nv*nv)
      real(dp) :: v
      integer :: f, wl, o2, o3

      call split4(t, nv, mx, no, f, wl, o2, o3)
      v = t2(o3 + int(no, int64)*(o2 - 1) + int(no, int64)*no*(w0 + wl - 2) + int(no, int64)*no*nv*(f - 1))
   end function panel_item

   pure function bprime_item(t, no, nv, mx, ow0, panel, ooov) result(v)
      !! B'(r, wl, o2, o3), position t of (nv + no, mx, no, no): the panel for r <= nv, else -ooov(o2, r-nv, o3, w), w the
      !! virtual number ow0 + wl - 1 of the ooov array read
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, mx, ow0
      real(dp), intent(in) :: panel(int(no, int64)*no*nv*mx)
      real(dp), intent(in) :: ooov(*)
      real(dp) :: v
      integer :: r, wl, o2, o3

      call split4(t, nv + no, mx, no, r, wl, o2, o3)
      if (r <= nv) then
         v = panel(r + int(nv, int64)*(wl - 1) + int(nv, int64)*mx*((o2 - 1) + int(no, int64)*(o3 - 1)))
      else
         v = -ooov(o2 + int(no, int64)*(r - nv - 1) + int(no, int64)*no*(o3 - 1) + int(no, int64)*no*no*(ow0 + wl - 2))
      end if
   end function bprime_item

   pure function rows_item(t, nv, my, y0, b_vv) result(v)
      !! rows(rr, P), position t of (nv my, naux): b_vv(rr + nv (y0-1), P)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nv, my, y0
      real(dp), intent(in) :: b_vv(*)
      real(dp) :: v
      integer(int64) :: n

      n = int(nv, int64)*my
      v = b_vv(mod(t - 1, n) + 1 + int(nv, int64)*(y0 - 1) + int(nv, int64)*nv*((t - 1)/n))
   end function rows_item

   pure function slice_item(t, no, nv, mx, my, x0, boff, stg, bp) result(v)
      !! L_r(xy, K), position t of (m_x m_y, nv + no, no): K <= nv the GEMM output stg(r + no (xl-1), f + nv (yl-1)); K > nv
      !! the t2 column t2(m', r, y, x) = B'_Ty(x, yl, r, m'), the row x of the slot of Ty
      !$acc routine seq
      integer(int64), intent(in) :: t, boff
      integer, intent(in) :: no, nv, mx, my, x0
      real(dp), intent(in) :: stg(int(no, int64)*mx*nv*my)
      real(dp), intent(in) :: bp(*)
      real(dp) :: v
      integer :: xy, kc, r, unused, xl, yl, kd
      integer(int64) :: o64

      o64 = no
      kd = nv + no
      call split4(t, mx*my, kd, no, xy, kc, r, unused)
      xl = mod(xy - 1, mx) + 1
      yl = (xy - 1)/mx + 1
      if (kc <= nv) then
         v = stg(r + o64*(xl - 1) + o64*mx*((kc - 1) + int(nv, int64)*(yl - 1)))
      else
         v = bp(boff + (x0 - 1 + xl) + int(kd, int64)*((yl - 1) + int(my, int64)*((r - 1) + o64*(kc - nv - 1))))
      end if
   end function slice_item

   pure function bv_item(t, no, nv, mtile, b_ov, ctl) result(v)
      !! bv(r + no (p'-1), P), position t of (no 3 m, naux): the b_ov row of the virtual at position p' of the three tiles
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, mtile
      real(dp), intent(in) :: b_ov(*)
      integer, intent(in) :: ctl(CONTROL_INTS)
      real(dp) :: v
      integer :: r, up, p, role, xl

      call split4(t, no, 3*mtile, 1, r, up, xl, p)
      role = (up - 1)/mtile + 1
      xl = mod(up - 1, mtile) + 1
      if (xl > ctl(CTL_SZ + role)) then
         v = 0.0_dp
      else
         v = b_ov(r + int(no, int64)*(ctl(CTL_X0 + role) + xl - 2) + int(no, int64)*nv*(p - 1))
      end if
   end function bv_item

   subroutine rccsd_triples_vblock_run(ints, amps, e_t, status, opts, stats, triple_energies, unit_energies)
      !! ---------------------------------------------------------------------
      !! the entry points
      !! ---------------------------------------------------------------------
      !! E(T) in Hartree on the device from the DEVICE copies of `ints` and `amps`: `rccsd_triples_vblock_compute` without a
      !! store, and the outputs as separate arguments
      !!
      !! `triple_energies`, when present, is allocated to no (no + 1) (no + 2) / 6 in the order of the occupied
      !! triples i >= j >= k (k fastest): each entry is m_o E_ijk / 3 and E(T) is their sum in that order, as ijk's.
      !! `unit_energies`, when present, is the (triple, unit) matrix of the partial energies E_ijk of each unit, before m_o and
      !! the 1/3; E(T) is `rccsd_triples_vtile_canonical` of it, the units added in ascending order
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: e_t
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_vblock_options_t), intent(in), optional :: opts
      type(trc_rccsd_triples_vblock_stats_t), intent(out), optional :: stats
      real(dp), intent(out), allocatable, optional :: triple_energies(:)
      real(dp), intent(out), allocatable, optional :: unit_energies(:, :)

      type(trc_rccsd_triples_vblock_out_t) :: out

      call rccsd_triples_vblock_compute(ints, amps, e_t, status, opts, out)
      if (present(stats)) stats = out%stats
      if (present(triple_energies)) then
         if (allocated(out%triple_energies)) call move_alloc(out%triple_energies, triple_energies)
      end if
      if (present(unit_energies)) then
         if (allocated(out%unit_energies)) call move_alloc(out%unit_energies, unit_energies)
      end if
   end subroutine rccsd_triples_vblock_run

   subroutine rccsd_triples_vblock_compute(ints, amps, e_t, status, opts, out, store)
      !! E(T) in Hartree of this part of the units (`opts%parts`, `opts%part`; the whole of them by default): initialises the
      !! scratch, runs it and releases it. With `store` (an open amplitude store filled from t2) the t2 panels and the ooov
      !! rows come from the host and none of `amps%t2`, `ints%ooov`, `ints%ovov` is read on the device. Whether the rows of
      !! (vv|P) come from the host follows the integrals: the node's window is open, or b_vv is off the device
      !!
      !! Refused, with `e_t` = 0 and the reason in `status`: empty integrals, amplitudes missing or of another size than the
      !! integrals, a budget or device memory that does not hold the plan, a GEMM dimension above 2^31-1, a store that is not
      !! open or of other sizes, and a result that is NaN or infinite. A part returns the energies of its own units in
      !! `out%unit_energies` (zeros elsewhere) and E(T) of that matrix
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: e_t
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_vblock_options_t), intent(in), optional :: opts
      type(trc_rccsd_triples_vblock_out_t), intent(inout), optional :: out
      type(trc_rccsd_t2store_t), intent(in), optional :: store

      type(trc_rccsd_triples_vblock_options_t) :: o
      type(trc_rccsd_triples_vblock_out_t) :: local
      type(trc_rccsd_triples_vblock_scratch_t) :: ts
      type(trc_linalg_t) :: la

      e_t = 0.0_dp
      if (present(opts)) o = opts
      o%store_fed = o%store_fed .or. present(store)
      if (o%store_fed .and. .not. present(store)) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the store route needs the amplitude store")
         return
      end if
      call la%init(1)
      call ts%init(ints, o)
      if (ts%status%has_error()) then
         call status%set(ERROR_VALIDATION, ts%status%get_message())
      else
         ts%verbose = o%verbose
         call rccsd_triples_vblock_run_scratch(ints, amps, ts, la, e_t, status, local, store)
      end if
      call ts%release()
      call la%release()
      if (present(out)) call move_out(local, out)
   end subroutine rccsd_triples_vblock_compute

   subroutine move_out(from, to)
      !! to = from, the arrays moved
      type(trc_rccsd_triples_vblock_out_t), intent(inout) :: from, to

      to%stats = from%stats
      to%e_t = from%e_t
      if (allocated(to%triple_energies)) deallocate (to%triple_energies)
      if (allocated(to%unit_energies)) deallocate (to%unit_energies)
      if (allocated(from%triple_energies)) call move_alloc(from%triple_energies, to%triple_energies)
      if (allocated(from%unit_energies)) call move_alloc(from%unit_energies, to%unit_energies)
   end subroutine move_out

   subroutine rccsd_triples_vblock_run_scratch(ints, amps, ts, la, e_t, status, out, store)
      !! One run of the part `ts` was initialised for (`ts%select_part`) on a scratch that may have run before: the staged tile
      !! and slice keys are reset at the start of the range, so nothing cached by an earlier run is trusted. `e_t` is E(T) of
      !! the unit energies of the part, summed in canonical order (the sum of the parts' matrices gives the one-part E(T))
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(out) :: e_t
      type(error_t), intent(inout) :: status
      type(trc_rccsd_triples_vblock_out_t), intent(inout) :: out
      type(trc_rccsd_t2store_t), intent(in), optional :: store

      type(timer_type) :: clock
      real(dp), allocatable :: e_unit(:, :)

      e_t = 0.0_dp
      out%stats = trc_rccsd_triples_vblock_stats_t()
      call clock%start()
      call ts%status%clear()
      ts%rows_host = rows_from_host(ints)
      if (.not. device_inputs_ok(ints, amps, ts, status, store)) return
      call run_units(ints, amps, ts, la, e_unit, status, store)
      call la%sync()
      if (.not. status%has_error() .and. ts%status%has_error()) call status%set(ERROR_VALIDATION, ts%status%get_message())
      if (.not. status%has_error()) then
         call rccsd_triples_vtile_canonical(ts%no, e_unit, e_t, out%triple_energies)
         if (.not. abs(e_t) <= huge(1.0_dp)) then
            e_t = 0.0_dp
            call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: E(T) is NaN or infinite (a zero denominator or a "// &
                            "non-finite amplitude or integral)")
         end if
      end if
      out%e_t = e_t
      out%stats%seconds = clock%get_elapsed_time()
      out%stats%flops = ts%flops_slice + ts%flops_vmu + ts%flops_gemm
      out%stats%flops_products = ts%flops_gemm
      out%stats%bytes_store = ts%bytes_store
      out%stats%bytes_rows = ts%bytes_rows
      out%stats%bytes_sent = ts%bytes_sent
      out%stats%seconds_feed = ts%seconds_feed
      out%stats%rows_host = ts%rows_host
      out%stats%store_fed = ts%fed
      if (ts%verbose .and. .not. status%has_error()) call log_summary(ts, e_t, out%stats%seconds)
      if (allocated(e_unit)) call move_alloc(e_unit, out%unit_energies)
   end subroutine rccsd_triples_vblock_run_scratch

   function device_inputs_ok(ints, amps, ts, status, store) result(ok)
      !! The device arrays the route reads are present, and the other inputs are usable: b_vv unless the rows come from the host,
      !! t2 and the ooov block unless the store feeds; the store open and of the sizes of the scratch. Else false, `status` set
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(in) :: ts
      type(error_t), intent(inout) :: status
      type(trc_rccsd_t2store_t), intent(in), optional :: store
      logical :: ok
      character(len=:), allocatable :: why

      ok = .false.
      if (ts%fed) then
         if (.not. present(store)) then
            call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the store route needs the amplitude store")
            return
         end if
         if (.not. store%is_open()) then
            call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the amplitude store is not open")
            return
         end if
         if (store%no /= ts%no .or. store%nv /= ts%nv) then
            call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the amplitude store was opened for other sizes")
            return
         end if
      else
         if (.not. amps%t2_check("trc_rccsd_triples_vblock", status)) return
         if (.not. ints%oo_check("trc_rccsd_triples_vblock", status)) return
      end if
      if (.not. ts%rows_host) then
         if (.not. ints%vv_check("trc_rccsd_triples_vblock", status)) return
      end if
      why = inputs_refusal(ints, amps, ts)
      if (len(why) > 0) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: "//why)
         return
      end if
      ok = .true.
   end function device_inputs_ok

   subroutine run_units(ints, amps, ts, la, e_unit, status, store)
      !! The units of the part in canonical order: stage its tiles, slices and vmu, then every block triple; e_unit(triple,
      !! unit) is the unit's energy of each occupied triple, zero for the units of other parts
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      real(dp), allocatable, intent(out) :: e_unit(:, :)
      type(error_t), intent(inout) :: status
      type(trc_rccsd_t2store_t), intent(in), optional :: store

      integer, allocatable :: units(:, :)
      integer :: u, nu, nblocks, ib, jb, kb
      type(unit_plan_t) :: plan
      integer(int64) :: ntotal

      ts%seconds_pack = 0.0_dp
      ts%seconds_slice = 0.0_dp
      ts%seconds_vmu = 0.0_dp
      ts%seconds_gemm = 0.0_dp
      ts%seconds_energy = 0.0_dp
      ts%seconds_feed = 0.0_dp
      ts%flops_slice = 0.0_dp
      ts%flops_vmu = 0.0_dp
      ts%flops_gemm = 0.0_dp
      ts%bytes_store = 0
      ts%bytes_rows = 0
      ts%bytes_sent = 0
      ts%nblock_triples = 0
      ! the start of the range: no tile or slice staged by an earlier run is trusted
      ts%bp_tile = 0
      ts%rows_tile = 0
      ts%sl_key = 0
      call rccsd_triples_vblock_units(ts%nv, ts%mtile, units)
      nu = size(units, 2)
      ntotal = int(ts%no, int64)*(ts%no + 1)*(ts%no + 2)/6
      allocate (e_unit(ntotal, nu))
      e_unit = 0.0_dp
      nblocks = (ts%no + ts%obl - 1)/ts%obl
      do u = ts%u_first, min(ts%u_last, nu)
         call stage_unit(ints, amps, ts, la, units(:, u), plan, store)
         if (ts%status%has_error()) return
         do ib = 1, nblocks
            do jb = 1, ib
               do kb = 1, jb
                  call run_block_triple(amps, ints, ts, la, plan, [ib, jb, kb], e_unit(:, u))
               end do
            end do
         end do
      end do
   end subroutine run_units

   subroutine stage_unit(ints, amps, ts, la, unit, plan, store)
      !! What a unit shares between its block triples. The tiles of the unit (A, B, C) get ROLES in the order of first
      !! appearance (equal tiles share one), role r living in slot r of B' and the rows; every kind gets its slot of Q and
      !! the slices of its ordered tile pairs are found in the slice cache or built; vmu of the roles' tiles; the control
      !! table of the tiles. `slice_of(rx, ry)` is the slice slot of the pair of roles
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: unit(3)
      type(unit_plan_t), intent(out) :: plan
      type(trc_rccsd_t2store_t), intent(in), optional :: store

      integer :: nk, j, k, s, rx, ry, npair, slot, nr
      integer :: kinds(3, MAX_KINDS), pairs(2, MAX_KINDS), role_tile(3)
      logical :: have, needed

      nr = 0
      role_tile = unit(1)
      plan%unit = unit
      do j = 1, 3
         plan%tile_roles(j) = 0
         do k = 1, nr
            if (role_tile(k) == unit(j)) plan%tile_roles(j) = k
         end do
         if (plan%tile_roles(j) == 0) then
            nr = nr + 1
            role_tile(nr) = unit(j)
            plan%tile_roles(j) = nr
         end if
      end do
      plan%nr = nr
      plan%role_tile = role_tile
      do j = 1, nr
         call rccsd_triples_vblock_stage_tile(ints, amps, ts, la, j, role_tile(j), store)
         if (ts%status%has_error()) return
      end do
      call rccsd_triples_vblock_stage_vmu(ints, ts, la, role_tile)
      ! the kinds: slot kk of Q for the roles of its tiles, and the ordered tile pairs they need
      call rccsd_triples_vblock_kinds(unit, nk, kinds)
      ts%ctl(CTL_KID + 1:CTL_KID + 27) = 0
      npair = 0
      do k = 1, nk
         rx = role_of(kinds(1, k), role_tile, nr)
         ry = role_of(kinds(2, k), role_tile, nr)
         ts%ctl(CTL_KID + 1 + (rx - 1) + 3*(ry - 1) + 9*(role_of(kinds(3, k), role_tile, nr) - 1)) = k
         have = .false.
         do s = 1, npair
            if (all(pairs(:, s) == [kinds(1, k), kinds(2, k)])) have = .true.
         end do
         if (.not. have) then
            npair = npair + 1
            pairs(:, npair) = [kinds(1, k), kinds(2, k)]
         end if
      end do
      ts%ctl(CTL_ROLE + 1:CTL_ROLE + 3) = plan%tile_roles
      plan%slice_of = 0
      do k = 1, npair
         slot = 0
         do s = 1, SLICE_SLOTS
            if (ts%sl_key(1, s) == pairs(1, k) .and. ts%sl_key(2, s) == pairs(2, k)) slot = s
         end do
         if (slot == 0) then
            ! evict a slot whose pair this unit does not need
            do s = SLICE_SLOTS, 1, -1
               needed = .false.
               do j = 1, npair
                  if (ts%sl_key(1, s) == pairs(1, j) .and. ts%sl_key(2, s) == pairs(2, j)) needed = .true.
               end do
               if (.not. needed) slot = s
            end do
            call rccsd_triples_vblock_stage_slice(ints, ts, la, slot, pairs(1, k), pairs(2, k), &
                                                  role_of(pairs(2, k), role_tile, nr))
         end if
         plan%slice_of(role_of(pairs(1, k), role_tile, nr), role_of(pairs(2, k), role_tile, nr)) = slot
      end do
   end subroutine stage_unit

   pure function role_of(tile, role_tile, nr) result(role)
      !! The role (1..nr) of a tile among the distinct tiles of a unit
      integer, intent(in) :: tile, nr
      integer, intent(in) :: role_tile(3)
      integer :: role, k

      role = 1
      do k = 1, nr
         if (role_tile(k) == tile) role = k
      end do
   end function role_of

   subroutine run_block_triple(amps, ints, ts, la, plan, blocks, e_col)
      !! The block triple I >= J >= K of occupied orbitals of one unit: the products T of every arrangement of the blocks and
      !! every kind (batched over the first orbital), then the energy of the canonical occupied triples in it, added to
      !! `e_col` at their canonical positions
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      type(unit_plan_t), intent(in) :: plan
      integer, intent(in) :: blocks(3)
      real(dp), intent(inout) :: e_col(:)

      type(timer_type) :: clock
      integer :: no, bo, nbeta, nk, ntri, i, j, k, nr, jj, s, nrow
      integer :: betas(3, MAX_KINDS), kinds(3, MAX_KINDS), broles(3), b0(3), bsz(3)
      integer(int64), allocatable :: cidx(:)

      no = ts%no
      bo = ts%obl
      ! block roles in the order of first appearance, and the first orbital and size of each role's block
      nr = 0
      do jj = 1, 3
         broles(jj) = 0
         do k = 1, nr
            if (b0(k) == (blocks(jj) - 1)*bo + 1) broles(jj) = k
         end do
         if (broles(jj) == 0) then
            nr = nr + 1
            b0(nr) = (blocks(jj) - 1)*bo + 1
            bsz(nr) = min(bo, no - b0(nr) + 1)
            broles(jj) = nr
         end if
      end do
      ! the canonical triples of the block triple
      allocate (cidx(bo*bo*bo))
      ntri = 0
      do i = (blocks(1) - 1)*bo + 1, min(blocks(1)*bo, no)
         do j = (blocks(2) - 1)*bo + 1, min(blocks(2)*bo, no)
            do k = (blocks(3) - 1)*bo + 1, min(blocks(3)*bo, no)
               if (j > i .or. k > j) cycle
               if (i == k .and. .not. ts%diagonal) cycle
               ntri = ntri + 1
               ts%trip(:, ntri) = [i, j, k]
               cidx(ntri) = canonical_index(i, j, k)
            end do
         end do
      end do
      if (ntri == 0) return
      ! the rows (c in the tile of C, b in the tile of B) of one triple, packed with the tiles' own sizes
      nrow = rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, plan%unit(3))* &
             rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, plan%unit(2))
      ts%nblock_triples = ts%nblock_triples + 1
      call rccsd_triples_vblock_kinds(blocks, nbeta, betas)
      call rccsd_triples_vblock_kinds(plan%unit, nk, kinds)
      ts%ctl(CTL_BID + 1:CTL_BID + 27) = 0
      do s = 1, nbeta
         ts%ctl(CTL_BID + 1 + (block_role(betas(1, s), blocks, broles) - 1) + 3*(block_role(betas(2, s), blocks, broles) - 1) + &
                9*(block_role(betas(3, s), blocks, broles) - 1)) = s
      end do
      ts%ctl(CTL_B0 + 1:CTL_B0 + 3) = 0
      ts%ctl(CTL_BS + 1:CTL_BS + 3) = 0
      ts%ctl(CTL_B0 + 1:CTL_B0 + nr) = b0(1:nr)
      ts%ctl(CTL_BS + 1:CTL_BS + nr) = bsz(1:nr)
      ts%ctl(CTL_BROLE + 1:CTL_BROLE + 3) = broles
      !$acc update device(ts%ctl(1:CONTROL_INTS))
      !$acc update device(ts%trip(1:3, 1:ntri))
      call la%sync()
      call clock%start()
      call block_products(ts, la, plan, nbeta, betas, nk, kinds)
      call lap(la, clock, ts%seconds_gemm)
      call kernel_energy_rows(no, ts%nv, ts%mtile, int(ts%mtile, int64)**3*bo*bo*bo, nrow, ntri, ts%q, size(ts%q, kind=int64), &
                              ts%vmu, size(ts%vmu, kind=int64), amps%t1, ints%eps_o, ints%eps_v, ts%trip, size(ts%trip, 2), &
                              ts%ctl, ts%part, size(ts%part, kind=int64))
      call kernel_energy_sum(nrow, ntri, ts%part, size(ts%part, kind=int64), ts%etri, size(ts%etri, kind=int64))
      call lap(la, clock, ts%seconds_energy)
      !$acc update self(ts%etri(1:ntri))
      do s = 1, ntri
         e_col(cidx(s)) = ts%etri(s)
      end do
   end subroutine run_block_triple

   pure function block_role(block, blocks, broles) result(role)
      !! The role of a block among the blocks of the block triple
      integer, intent(in) :: block
      integer, intent(in) :: blocks(3), broles(3)
      integer :: role, k

      role = 1
      do k = 1, 3
         if (blocks(k) == block) role = broles(k)
      end do
   end function block_role

   subroutine block_products(ts, la, plan, nbeta, betas, nk, kinds)
      !! Q(beta, kind)(xy, z, r2, r1, r3) = T_(r1,r2,r3)(x,y,z) = sum_K L_r1(Tx,Ty)(xy, K) B'_Tz(K, z, r2, r3): for every
      !! arrangement beta = (X, Y, Z) of the blocks and every kind (Tx, Ty, Tz), and every r3 in Z, ONE strided batched GEMM
      !! over r1 in X: A = the slice of r1 ((m_x m_y) x K, stride m_x m_y K), B = the columns (z, r2 in Y) of B'_Tz at r3
      !! ((K) x (m_z b_y), contiguous, shared by the batch: stride 0), C ((m_x m_y) x (m_z b_y), stride m_x m_y m_z b_y)
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      type(unit_plan_t), intent(in) :: plan
      integer, intent(in) :: nbeta, nk
      integer, intent(in) :: betas(3, MAX_KINDS), kinds(3, MAX_KINDS)

      type(trc_gemm_batch_t) :: g
      integer :: no, nv, m, bo, kd, ib, ik, r3, mx, my, mz, bx, by, bz, ox, oy, oz, rx, ry, rz, nr
      integer(int64) :: qcap, a_off, b_off, c_off

      no = ts%no
      nv = ts%nv
      m = ts%mtile
      bo = ts%obl
      kd = nv + no
      qcap = int(m, int64)**3*bo*bo*bo
      nr = plan%nr
      do ib = 1, nbeta
         ox = (betas(1, ib) - 1)*bo + 1
         oy = (betas(2, ib) - 1)*bo + 1
         oz = (betas(3, ib) - 1)*bo + 1
         bx = min(bo, no - ox + 1)
         by = min(bo, no - oy + 1)
         bz = min(bo, no - oz + 1)
         do ik = 1, nk
            mx = rccsd_triples_vblock_tile_size(nv, m, kinds(1, ik))
            my = rccsd_triples_vblock_tile_size(nv, m, kinds(2, ik))
            mz = rccsd_triples_vblock_tile_size(nv, m, kinds(3, ik))
            rx = role_of(kinds(1, ik), plan%role_tile, nr)
            ry = role_of(kinds(2, ik), plan%role_tile, nr)
            rz = role_of(kinds(3, ik), plan%role_tile, nr)
            g = trc_gemm_batch(mx*my, mz*by, kd, bx, lda=mx*my, ldb=kd, ldc=mx*my, sa=int(mx*my, int64)*kd, sb=0_int64, &
                               sc=int(mx*my, int64)*mz*by)
            do r3 = oz, oz + bz - 1
               a_off = int(plan%slice_of(rx, ry) - 1, int64)*no*m*m*kd + int(ox - 1, int64)*mx*my*kd
               b_off = int(rz - 1, int64)*kd*m*no*no + int(kd, int64)*mz*((oy - 1) + int(no, int64)*(r3 - 1))
               c_off = (int(ib - 1, int64)*MAX_KINDS + (ik - 1))*qcap + int(r3 - oz, int64)*mx*my*mz*by*bx
               call la%gemm_batched(g, ts%sl(a_off + 1), ts%bp(b_off + 1), ts%q(c_off + 1))
               ts%flops_gemm = ts%flops_gemm + 2.0_dp*mx*my*mz*by*kd*bx
            end do
         end do
      end do
   end subroutine block_products

   subroutine kernel_energy_rows(no, nv, mtile, qcap, nrow, ntri, q, nq, vmu, nvmu, t1, eps_o, eps_v, trip, ncap, ctl, part, npart)
      !! part(cl, bl, s) = sum over a of the energy of (a,b,c) for the occupied triple s of the block triple: the rows
      !! (c in the tile of C, b in the tile of B)
      integer, intent(in) :: no, nv, mtile, nrow, ntri, ncap
      integer(int64), intent(in) :: qcap, nq, nvmu, npart
      real(dp), intent(in) :: q(nq)
      real(dp), intent(in) :: vmu(nvmu)
      real(dp), intent(in) :: t1(no, nv), eps_o(no), eps_v(nv)
      integer, intent(in) :: trip(3, ncap)
      integer, intent(in) :: ctl(CONTROL_INTS)
      real(dp), intent(out) :: part(npart)
      integer(int64) :: t, n

      n = int(nrow, int64)*ntri
      do concurrent(t=1:n)
         part(t) = row_energy_item(TRC_DC_INDEX(t), no, nv, mtile, qcap, q, vmu, t1, eps_o, eps_v, trip, ctl)
      end do
   end subroutine kernel_energy_rows

   subroutine kernel_energy_sum(nrow, ntri, part, npart, etri, netri)
      !! etri(s) = the rows of the triple s added in index order
      integer, intent(in) :: nrow, ntri
      integer(int64), intent(in) :: npart, netri
      real(dp), intent(in) :: part(npart)
      real(dp), intent(out) :: etri(netri)
      integer(int64) :: s

      do concurrent(s=1:int(ntri, int64))
         etri(s) = run_sum_item(TRC_DC_INDEX(s), nrow, part)
      end do
   end subroutine kernel_energy_sum

   pure function run_sum_item(t, n, x) result(e)
      !! x((t-1) n + 1) + ... + x(t n), added in index order
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: n
      real(dp), intent(in) :: x(*)
      real(dp) :: e
      integer :: r

      e = 0.0_dp
      do r = 1, n
         e = e + x((t - 1)*n + r)
      end do
   end function run_sum_item

   pure function sig_digit(s, n) result(d)
      !! The n-th entry (1..3) of the s-th (1..6) arrangement of 1 2 3 in the order of the ijk header's W = Q1(p,q,r) +
      !! Q2(p,r,q) + Q3(q,p,r) + Q4(q,r,p) + Q5(r,p,q) + Q6(r,q,p): 123 132 213 231 312 321
      !$acc routine seq
      integer, intent(in) :: s, n
      integer :: d, code

      if (s == 1) then
         code = 123
      else if (s == 2) then
         code = 132
      else if (s == 3) then
         code = 213
      else if (s == 4) then
         code = 231
      else if (s == 5) then
         code = 312
      else
         code = 321
      end if
      if (n == 1) then
         d = code/100
      else if (n == 2) then
         d = mod(code/10, 10)
      else
         d = mod(code, 10)
      end if
   end function sig_digit

   pure function w_at(p1, p2, p3, vl, rv, ol, br, q, qcap, ctl) result(w)
      !! W(p,q,r) of one (a,b,c) and occupied triple, the sum of the six T reads: for each occupied arrangement
      !! (r1,r2,r3) = (o_s1, o_s2, o_s3) the virtuals (u,v,w) = (p_s1, p_s2, p_s3), read from Q(beta, kind) with beta the
      !! blocks of (r1,r2,r3) and kind the tiles of (u,v,w). p1..p3 pick among (a,b,c) = 1, 2, 3; `vl` are their positions
      !! in their tiles, `rv` the roles of their tiles, `ol` the positions of (i,j,k) in their blocks and `br` the roles of
      !! their blocks
      !$acc routine seq
      integer, intent(in) :: p1, p2, p3
      integer, intent(in) :: vl(3), rv(3), ol(3), br(3)
      integer(int64), intent(in) :: qcap
      real(dp), intent(in) :: q(*)
      integer, intent(in) :: ctl(CONTROL_INTS)
      real(dp) :: w
      integer :: s, n1, n2, n3, u1, u2, u3, beta, kind, mx, my, mz, bx, by
      integer :: pick(3)
      integer(int64) :: pos

      pick = [p1, p2, p3]
      w = 0.0_dp
      do s = 1, 6
         n1 = sig_digit(s, 1)
         n2 = sig_digit(s, 2)
         n3 = sig_digit(s, 3)
         u1 = pick(n1)
         u2 = pick(n2)
         u3 = pick(n3)
         beta = ctl(CTL_BID + 1 + (br(n1) - 1) + 3*(br(n2) - 1) + 9*(br(n3) - 1))
         kind = ctl(CTL_KID + 1 + (rv(u1) - 1) + 3*(rv(u2) - 1) + 9*(rv(u3) - 1))
         mx = ctl(CTL_SZ + rv(u1))
         my = ctl(CTL_SZ + rv(u2))
         mz = ctl(CTL_SZ + rv(u3))
         bx = ctl(CTL_BS + br(n1))
         by = ctl(CTL_BS + br(n2))
         pos = (int(beta - 1, int64)*MAX_KINDS + (kind - 1))*qcap + 1 + (vl(u1) + mx*(vl(u2) - 1) - 1) + &
               int(mx, int64)*my*((vl(u3) - 1) + int(mz, int64)*((ol(n2) - 1) + int(by, int64)*((ol(n1) - 1) + &
                                                                                                  int(bx, int64)*(ol(n3) - 1))))
         w = w + q(pos)
      end do
   end function w_at

   pure function ov_at(vmu, ld, no, r, s, up, uq) result(v)
      !! ovov(r, p, s, q) from vmu for the virtuals at positions up and uq of the three tiles
      !$acc routine seq
      integer, intent(in) :: ld, no, r, s, up, uq
      real(dp), intent(in) :: vmu(*)
      real(dp) :: v

      v = vmu((r + no*(up - 1)) + int(ld, int64)*((s + no*(uq - 1)) - 1))
   end function ov_at

   pure function row_energy_item(t, no, nv, mtile, qcap, q, vmu, t1, eps_o, eps_v, trip, ctl) result(e)
      !! sum_{a >= b} 1/(s_v D) sum_P X(P) R(P) for the virtual pair (b,c), c in the tile of C and b in the tile of B (0 when
      !! c > b), of one occupied triple: position t of (m_C, m_B, ntri). The operations are the ijk routine's (vtile's
      !! `row_energy_item`); only the six W differ: each is read from Q, see `w_at`
      !$acc routine seq
      integer(int64), intent(in) :: t, qcap
      integer, intent(in) :: no, nv, mtile
      real(dp), intent(in) :: q(*)
      real(dp), intent(in) :: vmu(*)
      real(dp), intent(in) :: t1(no, nv), eps_o(no), eps_v(nv)
      integer, intent(in) :: trip(3, *)
      integer, intent(in) :: ctl(CONTROL_INTS)
      real(dp) :: e
      integer :: ra, rb, rc, cl, bl, al, s, unused, a, b, c, i, j, k, n, n2, ld
      integer :: rv(3), vl(3), ol(3), br(3), up(3), orb(3)
      real(dp) :: w1, w2, w3, w4, w5, w6, s_even, s_odd, x, d, sv, eo
      real(dp) :: m1(3, 3), m2(3, 3), m3(3, 3), ti(3), tj(3), tk(3)

      e = 0.0_dp
      ra = ctl(CTL_ROLE + 1)
      rb = ctl(CTL_ROLE + 2)
      rc = ctl(CTL_ROLE + 3)
      call split4(t, ctl(CTL_SZ + rc), ctl(CTL_SZ + rb), 1, cl, bl, unused, s)
      c = ctl(CTL_X0 + rc) + cl - 1
      b = ctl(CTL_X0 + rb) + bl - 1
      if (c > b) return
      i = trip(1, s)
      j = trip(2, s)
      k = trip(3, s)
      orb = [i, j, k]
      rv = [ra, rb, rc]
      br = ctl(CTL_BROLE + 1:CTL_BROLE + 3)
      do n = 1, 3
         ol(n) = orb(n) - ctl(CTL_B0 + br(n)) + 1
      end do
      eo = eps_o(i) + eps_o(j) + eps_o(k)
      ld = 3*no*mtile
      do al = 1, ctl(CTL_SZ + ra)
         a = ctl(CTL_X0 + ra) + al - 1
         if (a < b) cycle
         vl = [al, bl, cl]
         do n = 1, 3
            up(n) = (rv(n) - 1)*mtile + vl(n)
         end do
         ! the orderings: even (a,b,c), (b,c,a), (c,a,b); odd (a,c,b), (b,a,c), (c,b,a)
         w1 = w_at(1, 2, 3, vl, rv, ol, br, q, qcap, ctl)
         w2 = w_at(2, 3, 1, vl, rv, ol, br, q, qcap, ctl)
         w3 = w_at(3, 1, 2, vl, rv, ol, br, q, qcap, ctl)
         w4 = w_at(1, 3, 2, vl, rv, ol, br, q, qcap, ctl)
         w5 = w_at(2, 1, 3, vl, rv, ol, br, q, qcap, ctl)
         w6 = w_at(3, 2, 1, vl, rv, ol, br, q, qcap, ctl)
         do n = 1, 3
            do n2 = 1, 3
               m1(n, n2) = ov_at(vmu, ld, no, i, j, up(n), up(n2))
               m2(n, n2) = ov_at(vmu, ld, no, i, k, up(n), up(n2))
               m3(n, n2) = ov_at(vmu, ld, no, j, k, up(n), up(n2))
            end do
         end do
         ti = [t1(i, a), t1(i, b), t1(i, c)]
         tj = [t1(j, a), t1(j, b), t1(j, c)]
         tk = [t1(k, a), t1(k, b), t1(k, c)]
         s_even = w1 + w2 + w3
         s_odd = w4 + w5 + w6
         ! V(p,q,r) = M1(p,q) tk(r) + M2(p,r) tj(q) + M3(q,r) ti(p) at each ordering; M1(1,2) = ovov(i,a,j,b), ti(1) = t1(i,a)
         x = (w1 + (m1(1, 2)*tk(3) + m2(1, 3)*tj(2) + m3(2, 3)*ti(1)))*(3.0_dp*w1 + s_even - 2.0_dp*s_odd) &
             + (w2 + (m1(2, 3)*tk(1) + m2(2, 1)*tj(3) + m3(3, 1)*ti(2)))*(3.0_dp*w2 + s_even - 2.0_dp*s_odd) &
             + (w3 + (m1(3, 1)*tk(2) + m2(3, 2)*tj(1) + m3(1, 2)*ti(3)))*(3.0_dp*w3 + s_even - 2.0_dp*s_odd) &
             + (w4 + (m1(1, 3)*tk(2) + m2(1, 2)*tj(3) + m3(3, 2)*ti(1)))*(3.0_dp*w4 + s_odd - 2.0_dp*s_even) &
             + (w5 + (m1(2, 1)*tk(3) + m2(2, 3)*tj(1) + m3(1, 3)*ti(2)))*(3.0_dp*w5 + s_odd - 2.0_dp*s_even) &
             + (w6 + (m1(3, 2)*tk(1) + m2(3, 1)*tj(2) + m3(2, 1)*ti(3)))*(3.0_dp*w6 + s_odd - 2.0_dp*s_even)
         sv = 1.0_dp
         if (a == c) then
            sv = 6.0_dp
         else if (a == b .or. b == c) then
            sv = 2.0_dp
         end if
         d = eo - eps_v(a) - eps_v(b) - eps_v(c)
         e = e + x/(sv*d)
      end do
   end function row_energy_item

   pure function canonical_index(i, j, k) result(n)
      !! The position of the triple i >= j >= k in the order i = 1..no, j = 1..i, k = 1..j, k fastest (the twin of the private
      !! function of trc_rccsd_triples_vtile)
      integer, intent(in) :: i, j, k
      integer(int64) :: n

      n = int(i - 1, int64)*i*(i + 1)/6 + int(j - 1, int64)*j/2 + k
   end function canonical_index

   function inputs_refusal(ints, amps, ts) result(why)
      !! Empty when the inputs can be used with the scratch, else the reason
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(in) :: ts
      character(len=:), allocatable :: why

      why = ""
      if (ts%stamp == 0 .or. .not. allocated(ts%q)) then
         why = "the scratch is not initialised"
      else if (ints%stamp == 0 .or. .not. allocated(ints%b_ov) .or. .not. ints%has_vv() .or. &
               .not. allocated(ints%ooov) .or. .not. allocated(ints%eps_o) .or. .not. allocated(ints%eps_v)) then
         why = "the integral blocks are empty (no successful build)"
      else if (.not. ts%rows_host .and. .not. (ints%vv_mapped .and. allocated(ints%b_vv))) then
         why = "(vv|P) is not on the device ("//trim(ints%vv_why)//")"
      else if (ts%stamp /= ints%stamp) then
         why = "the scratch was planned for an earlier build of the integrals (stale stamp): init it again"
      else if (ts%no /= ints%no .or. ts%nv /= ints%nv .or. ts%naux /= ints%naux) then
         why = "the scratch has the sizes of other integrals"
      else if (.not. allocated(amps%t1) .or. (.not. ts%fed .and. .not. allocated(amps%t2))) then
         why = "the amplitudes are not allocated"
      else if (amps%no /= ints%no .or. amps%nv /= ints%nv) then
         why = "the amplitudes are of another size than the integrals"
      else if (any(shape(amps%t1) /= [ints%no, ints%nv])) then
         why = "t1 does not have the shape (no, nv)"
      else if (.not. ts%fed .and. any(shape(amps%t2) /= [ints%no, ints%no, ints%nv, ints%nv])) then
         why = "t2 does not have the shape (no, no, nv, nv)"
      else if (any(shape(ints%b_ov) /= [ints%no*ints%nv, ints%naux]) .or. &
               ints%vv_elements() /= int(ints%nv, int64)*ints%nv*ints%naux .or. &
               any(shape(ints%ooov) /= [ints%no, ints%no, ints%no, ints%nv]) .or. &
               size(ints%eps_o) /= ints%no .or. size(ints%eps_v) /= ints%nv) then
         why = "the integral blocks do not have the shapes of (no, nv)"
      end if
      if (len(why) > 0) why = trim(why)//" ("//to_string(ints%no)//" occupied, "//to_string(ints%nv)//" virtual)"
   end function inputs_refusal

   subroutine log_summary(ts, e_t, seconds)
      !! The verbose table: units, block triples, scratch, device time by stage, counted flops and the rates
      type(trc_rccsd_triples_vblock_scratch_t), intent(in) :: ts
      real(dp), intent(in) :: e_t, seconds

      character(len=400) :: line
      integer(int64) :: nunits
      real(dp) :: flops_all, secs_all

      nunits = int(ts%ntiles, int64)*(ts%ntiles + 1)*(ts%ntiles + 2)/6
      write (line, "(a,i0,a,i0,a,i0,a,f20.12,a,f9.2,a)") "  rccsd (T) device vblock: no ", ts%no, " nv ", ts%nv, " naux ", &
         ts%naux, "   E(T)  ", e_t, "   ", seconds, " s"
      call global_logger%info(trim(line))
      write (line, "(a,i0,a,i0,a,i0,a,i0,a,f9.1,a)") "    ", ts%ntiles, " tiles of up to ", ts%mtile, " virtuals, ", nunits, &
         " units, blocks of ", ts%obl, " occupied orbitals, device scratch ", real(ts%bytes, dp)/1.0e6_dp, " MB"
      call global_logger%info(trim(line))
      write (line, "(a,i0,a,i0,a,i0,a)") "    ", ts%nblock_triples, " block triples run over units ", ts%u_first, " to ", &
         ts%u_last, " (this part)"
      call global_logger%info(trim(line))
      write (line, "(a,a,a,a,f9.1,a,f9.1,a,f9.3,a)") "    route: t2 from ", &
         merge("the amplitude store", "the device t2      ", ts%fed), ", rows of (vv|P) from ", &
         merge("the host  ", "the device", ts%rows_host), real(ts%bytes_store, dp)/1.0e6_dp, &
         " MB read from the store, ", real(ts%bytes_sent, dp)/1.0e6_dp, " MB sent to the device, gather and update device ", &
         ts%seconds_feed, " s"
      call global_logger%info(trim(line))
      write (line, "(a,f9.3,a,f9.3,a,f9.3,a,f9.3,a,f9.3)") "    seconds: packs and rows ", ts%seconds_pack, "  slices ", &
         ts%seconds_slice, "  vmu ", ts%seconds_vmu, "  product gemms ", ts%seconds_gemm, "  energy ", ts%seconds_energy
      call global_logger%info(trim(line))
      secs_all = ts%seconds_slice + ts%seconds_vmu + ts%seconds_gemm
      flops_all = ts%flops_slice + ts%flops_vmu + ts%flops_gemm
      line = "    flops: slices "//si_string(ts%flops_slice, "FLOP")//" ("// &
             si_string(ts%flops_slice/max(ts%seconds_slice, tiny(1.0_dp)), "FLOP/s")//")  vmu "// &
             si_string(ts%flops_vmu, "FLOP")//" ("//si_string(ts%flops_vmu/max(ts%seconds_vmu, tiny(1.0_dp)), "FLOP/s")// &
             ")  products "//si_string(ts%flops_gemm, "FLOP")//" ("// &
             si_string(ts%flops_gemm/max(ts%seconds_gemm, tiny(1.0_dp)), "FLOP/s")//")  all "// &
             si_string(flops_all, "FLOP")//" ("//si_string(flops_all/max(secs_all, tiny(1.0_dp)), "FLOP/s")//")"
      call global_logger%info(trim(line))
   end subroutine log_summary

end module trc_rccsd_triples_vblock
