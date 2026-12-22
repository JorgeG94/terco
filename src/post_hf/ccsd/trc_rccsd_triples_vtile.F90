!
! The perturbative triples (T) of closed-shell RI-CCSD on the DEVICE, in tiles of the SMALLEST virtual index c: the same
! quantity as `rccsd_triples_ijk_run` (trc_rccsd_triples_ijk) and the host reference (trc_rccsd_triples), computed so
! that no array of size nv^3 exists. The ijk routine keeps three nv^3 arrays per occupied triple and a cache of
! o-orbital slices (o nv^2 (nv + o) doubles each, 2 o of them to run at full speed): at o = 24, v = 1002 that is 66.6 GB.
! This routine holds Y (below), a few slices of width m and the slabs of a few triples, and its size is set by the tile
! width m, not by the cube of the virtual space.
!
! THE PARTITION. With E_ijk = sum_{a>=b>=c} (summand of the ijk routine, see its header for q, W, V, D, R, s_v and the
! 1/3), every entry belongs to the tile of its MINIMUM c alone. For a tile C = [c0, c1] let L = [c0, nv] (n = nv - c0 + 1
! entries, m = |C|): an entry (a,b,c) with c in C has a and b in L, whichever they are, so equal indices across a tile
! boundary need nothing special (a = b = c is in the tile of c, with s_v = 6 as in the ijk routine). The energy of an
! (occupied triple, tile) is kept apart and the tiles are added in ascending order, so E(T) depends on the tile width only
! through the rounding of the GEMMs (tested).
!
! SLABS. For an occupied triple (i,j,k) the ijk header defines three frame arrays U1, U2, U3 (orbitals (a1,a2,a3) = (i,j,k),
! (i,k,j), (j,k,i)) with W(p,q,r) = U1(p,q,r) + U2(p,r,q) + U3(q,r,p) and, for a frame (a1,a2,a3),
!
!     U(x,y,z) = T_(a1,a2,a3)(x,y,z) + T_(a2,a1,a3)(y,x,z),
!     T_(r1,r2,r3)(u,v,w) = sum_f (r1 u|f v) t2(r3,r2,w,f) - sum_m t2(m,r1,v,u) ooov(r2,m,r3,w).
!
! An entry of the tile reads U at the three positions of its virtuals, with c at ONE of the positions, so a frame needs
! only three slabs, whichever position holds the member of C (all in doubles, n = nv - c0 + 1, m = tile width):
!
!     Z3 (x in L, y in L, z in C)   (n, n, m)    Z2 (x in L, y in C, z in L)   (n, m, n)
!     Z1 (x in C, y in L, z in L), STORED as (y, x, z)                         (n, m, n)
!
! and the position of c in each of the six orderings of (a,b,c), that fixes which slab each of the 18 reads comes from,
! is static, with W(p,q,r) = Uf1(p,q,r) + Uf2(p,r,q) + Uf3(q,r,p) at the kinds (Uf1, Uf2, Uf3):
!     (a,b,c) Z3 Z2 Z2   (b,c,a) Z2 Z3 Z1   (c,a,b) Z1 Z1 Z3   (a,c,b) Z2 Z3 Z1   (b,a,c) Z3 Z2 Z2   (c,b,a) Z1 Z1 Z3.
! A degenerate triple reads the arrays of the frame it equals (i = j: U3 = U2; j = k: U2 = U1), none is computed twice.
!
! HOW EACH SLAB IS FORMED, with the factors b_ov(o,x;P) and b_vv(f,y;P) (the reference's own index order: (o x|f y) =
! sum_P b_ov(o x,P) b_vv(f + nv (y-1),P), no symmetry of b_vv is used):
!  - Z2, Z1: tall GEMMs of an integral-and-t2 slice by the columns of B' (the ijk header), (n m) x n x (nv + o), with the
!    slice Lc1_o(x,y,K) = [(o x|f y) | t2(m',o,y,x)] (x in L, y in C) or Lc2_o(x,y,K) = [(o y|f x) | t2(m',o,x,y)]:
!        Z2 = Lc1_a1 B'(a2,a3) + Lc2_a2 B'(a1,a3),      Z1 (stored (y,x,z)) = Lc2_a1 B'(a2,a3) + Lc1_a2 B'(a1,a3).
!    The slices of all o orbitals of a tile are two GEMMs (b_ov rows (o, x in L) or (o, y in C), b_vv rows (f, y in C) or
!    (f, x in L), both contiguous blocks read in place) and one permuting kernel each.
!  - Z3, whose z is the t2 column: contracting the amplitude first, Y(y,P,r3,r2,w) = sum_f b_vv(f,y;P) t2(r3,r2,w,f)
!    for the o^2 ordered pairs and the m columns w of C (ONE GEMM per tile, o^2 nv naux m doubles: the largest array),
!    then Z3 particle = bo_a1(L,:) Y_(a3,a2)(L,:,w)^T + Y_(a3,a1)(L,:,w) bo_a2(L,:)^T, batched over w. The hole part of Z3,
!    -sum_m [t2(m,a1,y,x) ooov(a2,m,a3,z) + t2(m,a2,x,y) ooov(a1,m,a3,z)], is two more batched GEMMs of K = o (batched over
!    y, C(x,z) = A^T B with A the (m, x) block of t2 read in place and B the rows nv + m of B', which already hold
!    -ooov(o2,m,o3,w)): no new scratch. (The other order, integrals first, is the o nv^3 block this routine exists to avoid.)
!
! WORK. The Z3 products contract over naux where the ijk routine's contract over nv + o (naux/(nv + o) is 3.7 for
! (H2O)12 cc-pVDZ: naux 1008, nv 228, o 48), Y is an extra GEMM, and the x index of Z1 and Z2 runs over L. Counted and
! logged. Measured on (H2O)12 cc-pVDZ (o 48, nv 228, naux 1008, 19600 occupied triples), E(T) -0.035128361692, the same
! to all 12 printed digits as ijk's (67.8 s on one A100 80 GB: scratch 15.3 GB, 0.74 PFLOP at 14.8 TFLOP/s). This
! routine on one V100 16 GB at m = 4 (57 tiles, scratch 18.9 GB of which Y 16.9), seconds: 1819 (Y 8.0, slices 0.3,
! Z1 Z2 gemms 331.7 at 1.52 TFLOP/s, Z3 particle gemms 1156.0 at 0.80 TFLOP/s, Z3 hole gemms 186.9, energy 131.5; 1.53
! PFLOP at 0.91 TFLOP/s). The GEMMs of thin tiles are slow: a product of a 228 x 228 x 1008 batch of 4 is 0.4 GFLOP,
! far below what fills the device, and the particle GEMMs of Z3 are now the largest stage. With the hole part as a
! kernel (a loop over the occupied index of strided amplitudes per element of the slab) the same run took 2317 s, the
! hole 682.1 s.
!
! DEVICE MEMORY, doubles, for a tile width m and T occupied triples per group (`rccsd_triples_vtile_plan_bytes`, times 8):
!     tvb (nv + o) nv o^2 + bo_all nv naux o + Y o^2 nv naux m + slices 2 o nv m (nv + o) + staging o nv^2 m
!     + Q 9 nv^2 m T + vm 3 nv^2 T + vt 3 nv T + row sums nv m T + column sums nv T + energies T, and 28 T bytes of triple tables.
! The slices and Q are sized at c0 = 1 (n = nv). Nothing is nv^3. At o = 24, nv = 1002, naux = 1968 and T = 24: 17.1 GB at
! m = 1, 28.5 GB at m = 2 (Y 9.1 GB a unit of m). `budget_bytes` caps all of it (0: 80% of the free device memory and
! at least 2 GiB short of all of it, 16 GiB on the host); `virtual_tile` forces m, and 0 takes the largest m the budget
! holds at T = 24 (`tile_triples` forces T; with the default, T falls to what m = 1 holds if 24 does not fit).
!
! ENERGY. As in the ijk header: V from compact copies, one `do concurrent` over the flattened (c in C, b in L, triple)
! whose item loops a = b..nv, then column and triple sums added in index order; the partial energy of each (triple,
! tile) goes to the host, and E_ijk is the sum over the tiles in order, then the canonical sum with m_o as ijk.
!
! RESIDENCY OF (vv|P). Two routes, `rccsd_triples_vtile_streamed` decides per rank:
!  - RESIDENT: b_vv is mapped on the device (`ints%vv_mapped`) and the GEMMs read it in place. The default whenever it is mapped.
!  - STREAMED: the GEMMs read two device staging arrays that are filled from the host (vv|P) a piece at a time, so that
!    (vv|P) need not be on the device and no rank needs a private host copy: the host source is the rank's private b_vv when
!    there is one (not mapped), else the node's shared window through the store (`ints%vv_store`, trc_rccsd_vvstore), which
!    stays open. Taken when b_vv is not mapped, or when `opts%vv_stream` is 1 (a forced stream: the mapped array then stays
!    mapped and unread, which is how a small molecule tests the route). Where the solve left a private b_vv off the device,
!    `rccsd_triples_finish` maps it back when it is at most a quarter of the free device memory (`vtile_prepare`), else the
!    route is streamed. Per tile, in `tile_setup`:
!      Y and layout 2 of the slices: blocks of P columns (all nv^2 rows, `rccsd_vvtile_pblock`) go to ysrc (nv^2, pb) with
!         pb = 1 GiB / (8 nv^2) columns or all naux, by `update device`. For each block the Y GEMM writes the rows
!         nv (p0 - 1) + 1 .. of Y (ldc nv naux), and the layout-2 GEMM, whose B is the rows (f, x in L) of the same block, is
!         accumulated into the slice GEMM's output (beta 0 for the first block, then 1);
!      layout 1: the rows (f, y in C) (`rccsd_vvtile_gather`) go to rsrc, nv m naux doubles, and one GEMM reads them.
!    The streamed GEMMs are the resident ones cut by P (Y, layout 2) or fed from a packed copy (layout 1): the same sums, equal
!    to rounding and not bitwise, as the BLAS picks its kernel and its K accumulation by the shape of the product.
!    COST. A tile sends 8 nv^2 naux bytes (all of (vv|P), in the P blocks) plus 8 nv m naux (the rows of C): the streamed
!    route is limited by the host-device link for the thin tiles (a tile of width m does 2 o^2 nv^2 naux m flops of Y against
!    8 nv^2 naux bytes sent), the price of not holding (vv|P) on the device. (vv|P) is symmetric in (f,y), so a send of its
!    packed triangle would halve the Y traffic; it is not done. The log gives the route, the bytes sent and the seconds in
!    gather + `update device` apart from the GEMM times, and where the staging narrowed the tile width.
!    MEMORY. The device (and the host, whose copies the arrays are) holds ysrc 8 nv^2 pb + rsrc 8 nv m naux bytes more; the
!    plan (`rccsd_triples_vtile_plan_bytes`) counts them.
!
! DEVICE ARRAYS AND INDICES, as the ijk module: `ints` and `amps` must be current on the device (b_vv only on the resident
! route); the scratch maps its own arrays (`enter data create` in `init`, `exit data delete` in `release`). Every flat index
! is 64-bit. The GEMM dimensions and leading dimensions are 32-bit: the largest are nv naux (the Y GEMM), o nv, o^2 nv and
! nv^2; they are checked in `init` and refused when they pass 2^31 - 1.
!
! RANKS. `opts%parts` and `opts%part` share the work by tiles: every part computes ALL occupied triples for its own tiles of
! c, with no communication inside the routine. The deal (`rccsd_triples_vtile_tile_deal`) is greedy on a model of the cost
! of a tile: the tile of [c0, c1] has n = nv - c + 1 rows (a >= b >= c) per c, so a c costs ~ n^2 and the tiles of low c are
! the dear ones. The tiles are taken in ascending order (descending cost) and each goes to the least-loaded part, a tie to
! the lowest part: the largest load is at most the mean plus the dearest tile (tested), the table is computed from nv, m
! and parts alone, so every rank derives the same one. It is not contiguous c ranges: those would need a tile width per
! rank, and the width is what must be the same everywhere. Every part MUST use the same m and T (the owner table depends on
! m, the groups on T): `rccsd_triples_vtile_plan_widths` is the local plan, the caller takes the MIN over the ranks and
! forces it through `virtual_tile` and `tile_triples` (trc_rccsd_triples, finish_ranks). The route of RESIDENCY is each
! rank's own (a rank that streams plans with its staging arrays, so its width may be the smaller one); nothing else depends
! on it. A part stores the energy of each
! (triple, tile) it computed at its canonical position and zeros elsewhere; summing the matrices of all parts (each entry
! has one non-zero term: exact) and `rccsd_triples_vtile_canonical` give E(T) with the same bits as one part with the same
! m and T, as the tiles are added in ascending order in both. With parts above 1 the `e_t` and `triple_energies` a run
! returns are those of the part's own tiles and are not E(T): reduce `tile_energies`.
#include "inc/trc_dc_index.inc"

module trc_rccsd_triples_vtile
   use pic_types, only: dp, int32, int64
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_si, only: si_string
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_free_bytes, device_memory_fits
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_vvtile, only: rccsd_vvtile_gather, rccsd_vvtile_pblock, rccsd_vvtile_pblock_cols
   use trc_rccsd_vvstore, only: rccsd_vvstore_gather, rccsd_vvstore_pblock, rccsd_vvstore_place
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_dev_options_t
   implicit none
   private

   public :: trc_rccsd_triples_vtile_scratch_t, trc_rccsd_triples_vtile_stats_t
   public :: rccsd_triples_vtile_run, rccsd_triples_vtile_run_scratch, rccsd_triples_vtile_plan_bytes
   public :: rccsd_triples_vtile_y_bytes, rccsd_triples_vtile_plan_widths, rccsd_triples_vtile_tile_deal
   public :: rccsd_triples_vtile_canonical, rccsd_triples_vtile_streamed, rccsd_triples_vtile_resident_width

   integer(int64), parameter :: DEFAULT_HOST_BUDGET = 17179869184_int64
   !! plan bytes on the host, or when the free memory is unknown
   integer(int64), parameter :: PLAN_RESERVE = 2147483648_int64
   !! the least device memory left free when the plan is sized from free memory
   real(dp), parameter :: PLAN_FREE_FRACTION = 0.8_dp  !! share of the free device memory the plan may take
   real(dp), parameter :: PROGRESS_SECONDS = 30.0_dp
   !! the first part logs its progress through its tiles no more often than this: the routine is otherwise silent from
   !! its start to its summary, minutes to hours
   integer(int64), parameter :: DEFAULT_GROUP = 24_int64  !! occupied triples per group (T) when the options give none
   integer(int64), parameter :: INT32_MAX = 2147483647_int64

   type :: trc_rccsd_triples_vtile_stats_t
      !! What one `rccsd_triples_vtile_run` measured
      real(dp) :: seconds = 0.0_dp  !! device wall seconds of the whole call
      real(dp) :: flops = 0.0_dp    !! the GEMM flops the call counted
      logical :: streamed = .false.      !! (vv|P) was read through the staging arrays (module header, RESIDENCY)
      real(dp) :: bytes_sent = 0.0_dp    !! streamed route: bytes sent to the device
      real(dp) :: seconds_send = 0.0_dp  !! streamed route: seconds in the host gathers and `update device`
   end type trc_rccsd_triples_vtile_stats_t

   type :: trc_rccsd_triples_vtile_scratch_t
      !! The device arrays of one virtual-tiled (T) and the plan they were sized for, see the module header
      type(error_t) :: status   !! set by `init`: a refusal leaves its message here and the type empty
      integer :: no = 0
      integer :: nv = 0
      integer :: naux = 0
      integer :: stamp = 0               !! `ints%stamp` of the integrals `init` planned for
      integer :: mtile = 0               !! virtuals per tile, m
      integer :: ntiles = 0              !! tiles of one run, ceiling(nv / m)
      integer :: nparts = 1              !! parts the tiles are dealt to
      integer :: my_part = 0             !! this part, 0 <= my_part < nparts
      integer :: ntiles_mine = 0         !! tiles dealt to this part
      real(dp) :: share = 1.0_dp         !! modelled share of the work of this part, from the deal
      integer(int64) :: ncap = 0         !! occupied triples per group, T
      integer(int64) :: ntotal = 0       !! no (no + 1) (no + 2) / 6
      integer(int64) :: bytes = 0        !! device bytes of the arrays below
      integer(int64) :: ncomputed = 0    !! occupied triples computed in the last run
      logical :: diagonal = .false.      !! compute the i = j = k triples
      logical :: streamed = .false.      !! (vv|P) is read through the staging arrays `ysrc` and `rsrc` (module header, RESIDENCY)
      integer :: pblock = 0              !! streamed route: auxiliary functions per block of the Y send
      integer(int64) :: bytes_sent = 0   !! streamed route: bytes sent to the device in the last run
      real(dp) :: seconds_send = 0.0_dp  !! streamed route: seconds in the host gathers and `update device`, last run
      real(dp) :: seconds_setup = 0.0_dp, seconds_y = 0.0_dp, seconds_slice1 = 0.0_dp, seconds_slice2 = 0.0_dp
      real(dp) :: seconds_z12 = 0.0_dp, seconds_z3 = 0.0_dp, seconds_hole = 0.0_dp, seconds_energy = 0.0_dp  !! last run
      real(dp) :: flops_y = 0.0_dp, flops_slice = 0.0_dp, flops_z12 = 0.0_dp, flops_z3 = 0.0_dp  !! counted GEMM flops
      real(dp) :: flops_hole = 0.0_dp  !! counted flops of the Z3 hole GEMMs
      real(dp), allocatable :: ysrc(:, :)  !! streamed route: a block of columns of (vv|P), (nv^2, pblock)
      real(dp), allocatable :: rsrc(:)   !! streamed route: a row tile of (vv|P), packed (nv m', naux) with m' <= m rows
      real(dp), allocatable :: tvb(:)    !! B' of every (o2,o3), (nv + no, nv, no, no): t2(o3,o2,w,f), then -ooov(o2,m,o3,w)
      real(dp), allocatable :: bo(:)     !! b_ov(o,x;P) as (x, P, o)
      real(dp), allocatable :: ya(:)     !! Y(y,P,r3,r2,w), w in the tile: (nv, naux, no, no, m)
      real(dp), allocatable :: sl(:)     !! the slices Lc1_o, Lc2_o: ((n, m, nv + no), no, 2)
      real(dp), allocatable :: stg(:)    !! the slice GEMMs' output before the permutation, no nv^2 m
      real(dp), allocatable :: q(:)      !! the slabs of the group, (n^2 m, 3 kinds, 3 frames, T)
      real(dp), allocatable :: part(:)   !! row sums of the energy, (m, n, T)
      real(dp), allocatable :: vm(:)     !! per triple ovov(i,p,j,q), ovov(i,p,k,q), ovov(j,p,k,q): (nv, nv, 3, T)
      real(dp), allocatable :: vt(:)     !! per triple t1(i,p), t1(j,p), t1(k,p): (nv, 3, T)
      real(dp), allocatable :: col(:)    !! column sums of the rows, (nv, T)
      real(dp), allocatable :: etrip(:)  !! partial energy of each triple of the group for the tile, T
      integer, allocatable :: trip(:, :)  !! (i,j,k) of each triple of the group, 3 x T
      integer, allocatable :: amap(:, :)  !! per triple: the frame whose slabs hold U1..U3, then 1, 4 x T
      integer(int64), allocatable :: cidx(:)  !! canonical position of each triple of the group (host only), T
      integer, allocatable :: owner(:)    !! the part each tile is dealt to, ntiles
   contains
      procedure :: init => scratch_init
      procedure :: release => scratch_release
   end type trc_rccsd_triples_vtile_scratch_t

contains

   pure function rccsd_triples_vtile_y_bytes(no, nv, naux, m) result(bytes)
      !! Bytes of Y for a tile width m, 8 no^2 nv naux m: the array that decides the width
      integer, intent(in) :: no, nv, naux, m
      integer(int64) :: bytes

      bytes = 8_int64*no*no*nv*naux*m
   end function rccsd_triples_vtile_y_bytes

   pure function rccsd_triples_vtile_plan_bytes(no, nv, naux, m, ncap, pblock) result(bytes)
      !! Device bytes of the scratch for a tile width m and ncap occupied triples per group (module header, DEVICE MEMORY).
      !! With `pblock` above 0 (the streamed route, that many auxiliary functions per block of the Y send) the two staging
      !! arrays are counted too: 8 nv^2 pblock + 8 nv m naux
      integer, intent(in) :: no, nv, naux, m
      integer(int64), intent(in) :: ncap
      integer, intent(in), optional :: pblock
      integer(int64) :: bytes

      integer(int64) :: o, v, x, k, mm

      o = no
      v = nv
      x = naux
      k = v + o
      mm = m
      bytes = 8_int64*(k*v*o*o + v*x*o + v*x*o*o*mm + 2_int64*o*v*mm*k + o*v*v*mm + 9_int64*v*v*mm*ncap + &
                       3_int64*v*v*ncap + 3_int64*v*ncap + mm*v*ncap + v*ncap + ncap) + 28_int64*ncap
      if (present(pblock)) then
         if (pblock > 0) bytes = bytes + 8_int64*(v*v*pblock + v*mm*x)
      end if
   end function rccsd_triples_vtile_plan_bytes

   function rccsd_triples_vtile_streamed(ints, opts) result(streamed)
      !! The route of a run on this rank: streamed when `opts%vv_stream` is 1, or 0 and b_vv is not on the device; resident
      !! when it is -1 or (0 and mapped). A rank-local answer: the caller that runs over ranks agrees it (trc_rccsd_triples)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_dev_options_t), intent(in) :: opts
      logical :: streamed

      streamed = opts%vv_stream > 0 .or. (opts%vv_stream == 0 .and. .not. (ints%vv_mapped .and. allocated(ints%b_vv)))
   end function rccsd_triples_vtile_streamed

   function rccsd_triples_vtile_resident_width(ints, opts) result(mtile)
      !! The tile width this rank's plan would take on the resident route (no staging arrays), for the log of how much the
      !! staging of the streamed route narrowed it
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_dev_options_t), intent(in) :: opts
      integer :: mtile

      type(trc_rccsd_triples_dev_options_t) :: resident
      integer(int64) :: budget, t

      resident = opts
      resident%vv_stream = -1
      call plan_core(ints, resident, budget, t, mtile)
   end function rccsd_triples_vtile_resident_width

   subroutine rccsd_triples_vtile_plan_widths(ints, opts, mtile, ncap)
      !! The tile width and group size this rank's device (or `opts`) would run with. Several ranks must run with the
      !! SAME pair: each calls this, and the caller takes the minimum of both over the ranks (module header, RANKS)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_dev_options_t), intent(in) :: opts
      integer, intent(out) :: mtile, ncap

      integer(int64) :: budget, t

      call plan_core(ints, opts, budget, t, mtile)
      ncap = int(t)
   end subroutine rccsd_triples_vtile_plan_widths

   pure subroutine rccsd_triples_vtile_tile_deal(nv, mtile, parts, owner, load)
      !! The part (0-based) each tile of width `mtile` goes to, and each part's modelled load (module header, RANKS)
      integer, intent(in) :: nv, mtile, parts
      integer, allocatable, intent(out) :: owner(:)
      real(dp), allocatable, intent(out) :: load(:)

      integer :: it, nt, c, p, c0, c1
      real(dp) :: cost

      nt = (nv + mtile - 1)/mtile
      allocate (owner(nt), load(parts))
      load = 0.0_dp
      do it = 1, nt
         c0 = (it - 1)*mtile + 1
         c1 = min(c0 + mtile - 1, nv)
         cost = 0.0_dp
         do c = c0, c1
            cost = cost + real(nv - c + 1, dp)**2
         end do
         p = minloc(load, 1)
         owner(it) = p - 1
         load(p) = load(p) + cost
      end do
   end subroutine rccsd_triples_vtile_tile_deal

   subroutine rccsd_triples_vtile_canonical(no, e_tile, e_t, triple_energies)
      !! E(T) from the (triple, tile) energies of ALL parts summed: the tiles of each triple added in ascending order, then
      !! the triples in canonical order with the multiplicity m_o, as the ijk routine
      integer, intent(in) :: no
      real(dp), intent(in) :: e_tile(:, :)
      real(dp), intent(out) :: e_t
      real(dp), intent(out), allocatable, optional :: triple_energies(:)

      integer(int64) :: n
      integer :: i, j, k, it
      real(dp) :: mo, e_triple, e_sum

      if (present(triple_energies)) then
         if (allocated(triple_energies)) deallocate (triple_energies)
         allocate (triple_energies(size(e_tile, 1)))
      end if
      e_sum = 0.0_dp
      n = 0
      do i = 1, no
         do j = 1, i
            do k = 1, j
               n = n + 1
               e_triple = 0.0_dp
               do it = 1, size(e_tile, 2)
                  e_triple = e_triple + e_tile(n, it)
               end do
               mo = 6.0_dp
               if (i == k) then
                  mo = 1.0_dp
               else if (i == j .or. j == k) then
                  mo = 3.0_dp
               end if
               e_sum = e_sum + mo*e_triple
               if (present(triple_energies)) triple_energies(n) = mo*e_triple/3.0_dp
            end do
         end do
      end do
      e_t = e_sum/3.0_dp
   end subroutine rccsd_triples_vtile_canonical

   subroutine plan_core(ints, opts, budget, ncap, m)
      !! The budget, the group T and the tile width m a rank's own free device memory (or the options) allow
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_dev_options_t), intent(in) :: opts
      integer(int64), intent(out) :: budget, ncap
      integer, intent(out) :: m

      integer(int64) :: nv, free, lo, hi, mid, ntotal
      integer :: pb

      nv = ints%nv
      pb = 0
      if (rccsd_triples_vtile_streamed(ints, opts)) pb = rccsd_vvtile_pblock_cols(ints%nv, ints%naux, opts%vv_pblock)
      ntotal = int(ints%no, int64)*(ints%no + 1)*(ints%no + 2)/6
      ! the budget of the whole plan
      free = device_memory_free_bytes()
      if (opts%budget_bytes > 0) then
         budget = opts%budget_bytes
      else if (free > 0) then
         budget = max(min(int(PLAN_FREE_FRACTION*real(free, dp), int64), free - PLAN_RESERVE), 0_int64)
      else
         budget = DEFAULT_HOST_BUDGET
      end if
      ! the group: forced, else 24 triples, fewer when even m = 1 does not hold them
      if (opts%tile_triples > 0) then
         ncap = min(opts%tile_triples, ntotal)
      else
         ncap = min(DEFAULT_GROUP, ntotal)
         do while (ncap > 1 .and. rccsd_triples_vtile_plan_bytes(ints%no, ints%nv, ints%naux, 1, ncap, pb) > budget)
            ncap = ncap/2
         end do
      end if
      ! the width: forced, else the largest the budget holds (the plan grows with m)
      if (opts%virtual_tile > 0) then
         m = int(min(int(opts%virtual_tile, int64), nv))
      else
         lo = 1
         hi = nv
         do while (lo < hi)
            mid = (lo + hi + 1)/2
            if (rccsd_triples_vtile_plan_bytes(ints%no, ints%nv, ints%naux, int(mid), ncap, pb) <= budget) then
               lo = mid
            else
               hi = mid - 1
            end if
         end do
         m = int(lo)
      end if
   end subroutine plan_core

   subroutine scratch_init(this, ints, opts)
      !! ---------------------------------------------------------------------
      !! the scratch
      !! ---------------------------------------------------------------------
      !! Plans the tile width and the group, and maps the arrays; a refusal is in `this%status` and leaves the type empty
      class(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_dev_options_t), intent(in) :: opts

      integer(int64) :: no, nv, naux, budget, bytes, ncap
      integer :: ierr, m, pb
      logical :: streamed
      character(len=:), allocatable :: how_with, how_comma

      call this%release()
      call this%status%clear()
      if (ints%stamp == 0 .or. .not. allocated(ints%b_ov) .or. .not. ints%has_vv() .or. .not. allocated(ints%ooov) .or. &
          .not. allocated(ints%ovov) .or. .not. allocated(ints%eps_o) .or. .not. allocated(ints%eps_v)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: the integral blocks are empty (no successful build)")
         return
      end if
      streamed = rccsd_triples_vtile_streamed(ints, opts)
      if (.not. streamed) then
         ! the resident route reads the mapped array: with the stream forced off and (vv|P) off the device it is refused
         if (.not. allocated(ints%b_vv)) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: (vv|P) is not on the device and the resident "// &
                                 "route was asked for (it is in the shared window; vv_stream must not be -1)")
            return
         end if
         if (.not. ints%vv_check("trc_rccsd_triples_vtile", this%status)) return
      end if
      if (.not. ints%oo_check("trc_rccsd_triples_vtile", this%status)) return
      if (ints%no < 1 .or. ints%nv < 1) then
         call this%status%set(ERROR_VALIDATION, &
                              "trc_rccsd_triples_vtile: no occupied or no virtual orbitals: there are no triples")
         return
      end if
      if (opts%budget_bytes < 0 .or. opts%tile_triples < 0 .or. opts%virtual_tile < 0 .or. opts%vv_pblock < 0 .or. &
          opts%vv_stream < -1 .or. opts%vv_stream > 1) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: a negative budget, tile, virtual tile or "// &
                              "block of auxiliary functions, or vv_stream outside -1..1")
         return
      end if
      if (opts%slice_bytes /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: slice_bytes does not apply: the slices are sized "// &
                              "by the tile width (virtual_tile)")
         return
      end if
      if (opts%parts < 1 .or. opts%part < 0 .or. opts%part >= opts%parts) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: parts "//to_string(opts%parts)//", part "// &
                              to_string(opts%part)//": need parts >= 1 and 0 <= part < parts")
         return
      end if
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      ! the GEMM dimensions and leading dimensions (32-bit): the Y GEMM's nv naux, the slices' o nv, the amplitudes' o^2 nv
      if (nv*naux > INT32_MAX .or. no*nv > INT32_MAX .or. no*no*nv > INT32_MAX .or. no*no*opts%virtual_tile > INT32_MAX .or. &
          (nv + no)*nv > INT32_MAX .or. nv*nv > INT32_MAX) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: a GEMM dimension would pass 2^31-1 ("// &
                              to_string(ints%no)//" occupied, "//to_string(ints%nv)//" virtual, "//to_string(ints%naux)// &
                              " auxiliary)")
         return
      end if
      this%ntotal = no*(no + 1)*(no + 2)/6
      call plan_core(ints, opts, budget, ncap, m)
      pb = 0
      how_with = ""
      how_comma = ""
      if (streamed) then
         pb = rccsd_vvtile_pblock_cols(ints%nv, ints%naux, opts%vv_pblock)
         how_with = " with (vv|P) streamed in blocks of "//to_string(pb)//" auxiliary functions"
         how_comma = ", (vv|P) streamed in blocks of "//to_string(pb)//" auxiliary functions"
      end if
      bytes = rccsd_triples_vtile_plan_bytes(ints%no, ints%nv, ints%naux, m, ncap, pb)
      if (bytes > budget .and. (opts%budget_bytes > 0)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: the budget of "//to_string(budget)// &
                              " bytes does not hold the plan for a tile of "//to_string(m)//" virtuals and "// &
                              to_string(ncap)//" occupied triples"// &
                              how_with// &
                              ": "//to_string(bytes)//" bytes, of which Y "// &
                              to_string(rccsd_triples_vtile_y_bytes(ints%no, ints%nv, ints%naux, m))//" (o "// &
                              to_string(ints%no)//", v "//to_string(ints%nv)//", naux "//to_string(ints%naux)//")")
         return
      end if
      this%no = ints%no
      this%nv = ints%nv
      this%naux = ints%naux
      this%mtile = m
      this%ncap = ncap
      this%streamed = streamed
      this%pblock = pb
      this%ntiles = int((nv + m - 1)/m)
      this%nparts = opts%parts
      this%my_part = opts%part
      block
         real(dp), allocatable :: load(:)
         call rccsd_triples_vtile_tile_deal(int(nv), m, opts%parts, this%owner, load)
         this%ntiles_mine = count(this%owner == opts%part)
         this%share = load(opts%part + 1)/max(sum(load), tiny(1.0_dp))
      end block
      if (.not. device_memory_fits(this%status, "trc_rccsd_triples_vtile: the (T) scratch (o "//to_string(ints%no)//", v "// &
                            to_string(ints%nv)//", naux "//to_string(ints%naux)//", tiles of "//to_string(m)// &
                            " virtuals, "//to_string(ncap)//" triples a group, Y "// &
                            to_string(rccsd_triples_vtile_y_bytes(ints%no, ints%nv, ints%naux, m))//" bytes"// &
                            how_comma//")", &
                            bytes, &
                            hint="lower --cc-triples-budget or use --cc-triples reference (the host)")) then
         call scratch_free(this)
         return
      end if
      call alloc_arrays(this, ierr)
      this%diagonal = opts%diagonal_triples
      if (ierr /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: the host arrays of the plan could not be allocated")
         call scratch_free(this)
         return
      end if
      !$acc enter data create(this%tvb, this%bo, this%ya, this%sl, this%stg, this%q, this%part, this%vm, this%vt, this%col, &
      !$acc                   this%etrip, this%trip, this%amap)
      if (streamed) then
         !$acc enter data create(this%ysrc, this%rsrc)
      end if
      this%stamp = ints%stamp
      this%bytes = bytes
   end subroutine scratch_init

   subroutine alloc_arrays(this, ierr)
      !! The arrays of the plan (host and, once mapped, device); `ierr` is the first failing allocation's status
      type(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: this
      integer, intent(out) :: ierr

      integer(int64) :: o, v, x, k, mm, t

      o = this%no
      v = this%nv
      x = this%naux
      k = v + o
      mm = this%mtile
      t = this%ncap
      ierr = 0
      if (this%streamed) then
         allocate (this%ysrc(v*v, this%pblock), stat=ierr)
         if (ierr == 0) allocate (this%rsrc(v*mm*x), stat=ierr)
      end if
      if (ierr == 0) allocate (this%tvb(k*v*o*o), stat=ierr)
      if (ierr == 0) allocate (this%bo(v*x*o), stat=ierr)
      if (ierr == 0) allocate (this%ya(v*x*o*o*mm), stat=ierr)
      if (ierr == 0) allocate (this%sl(2_int64*o*v*mm*k), stat=ierr)
      if (ierr == 0) allocate (this%stg(o*v*v*mm), stat=ierr)
      if (ierr == 0) allocate (this%q(9_int64*v*v*mm*t), stat=ierr)
      if (ierr == 0) allocate (this%part(mm*v*t), stat=ierr)
      if (ierr == 0) allocate (this%vm(v*v*3*t), stat=ierr)
      if (ierr == 0) allocate (this%vt(v*3*t), stat=ierr)
      if (ierr == 0) allocate (this%col(v*t), stat=ierr)
      if (ierr == 0) allocate (this%etrip(t), stat=ierr)
      if (ierr == 0) allocate (this%trip(3, t), stat=ierr)
      if (ierr == 0) allocate (this%amap(4, t), stat=ierr)
      if (ierr == 0) allocate (this%cidx(t), stat=ierr)
   end subroutine alloc_arrays

   subroutine scratch_free(this)
      !! Frees what is allocated; the device copies only for the arrays `init` mapped (all or none)
      class(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: this

      if (this%stamp /= 0) then
         !$acc exit data delete(this%tvb, this%bo, this%ya, this%sl, this%stg, this%q, this%part, this%vm, this%vt, this%col, &
         !$acc                  this%etrip, this%trip, this%amap)
         if (this%streamed) then
            !$acc exit data delete(this%ysrc, this%rsrc)
         end if
      end if
      if (allocated(this%ysrc)) deallocate (this%ysrc)
      if (allocated(this%rsrc)) deallocate (this%rsrc)
      if (allocated(this%tvb)) deallocate (this%tvb)
      if (allocated(this%bo)) deallocate (this%bo)
      if (allocated(this%ya)) deallocate (this%ya)
      if (allocated(this%sl)) deallocate (this%sl)
      if (allocated(this%stg)) deallocate (this%stg)
      if (allocated(this%q)) deallocate (this%q)
      if (allocated(this%part)) deallocate (this%part)
      if (allocated(this%vm)) deallocate (this%vm)
      if (allocated(this%vt)) deallocate (this%vt)
      if (allocated(this%col)) deallocate (this%col)
      if (allocated(this%etrip)) deallocate (this%etrip)
      if (allocated(this%trip)) deallocate (this%trip)
      if (allocated(this%amap)) deallocate (this%amap)
      if (allocated(this%cidx)) deallocate (this%cidx)
      if (allocated(this%owner)) deallocate (this%owner)
      this%no = 0
      this%nv = 0
      this%naux = 0
      this%stamp = 0
      this%streamed = .false.
      this%pblock = 0
      this%mtile = 0
      this%ntiles = 0
      this%ntiles_mine = 0
      this%nparts = 1
      this%my_part = 0
      this%share = 1.0_dp
      this%ncap = 0
      this%ntotal = 0
      this%bytes = 0
   end subroutine scratch_free

   subroutine scratch_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: this

      call scratch_free(this)
   end subroutine scratch_release

   subroutine rccsd_triples_vtile_run(ints, amps, e_t, status, opts, stats, triple_energies, tile_energies)
      !! ---------------------------------------------------------------------
      !! the entry points
      !! ---------------------------------------------------------------------
      !! E(T) in Hartree on the device from the DEVICE copies of `ints` and `amps`, in tiles of virtuals
      !!
      !! Refused, with `e_t` = 0 and the reason in `status`: empty integrals, amplitudes missing or of another size
      !! than the integrals, no occupied or no virtual orbitals, a budget that does not hold the plan, more than one
      !! part, a GEMM dimension above 2^31-1, and a result that is NaN or infinite. `triple_energies`, when present, is
      !! allocated to no (no + 1) (no + 2) / 6 in the order of the occupied triples i >= j >= k (k fastest); each entry is
      !! m_o E_ijk / 3 and E(T) is their sum in that order, as the ijk routine's. `tile_energies`, when present, is the
      !! (triple, tile) matrix of the partial energies E_ijk of each tile of c, before m_o and the 1/3.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: e_t
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_dev_options_t), intent(in), optional :: opts
      type(trc_rccsd_triples_vtile_stats_t), intent(out), optional :: stats  !! the seconds and GEMM flops of the call
      real(dp), intent(out), allocatable, optional :: triple_energies(:)
      real(dp), intent(out), allocatable, optional :: tile_energies(:, :)

      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_rccsd_triples_vtile_scratch_t) :: ts
      type(timer_type) :: clock
      type(trc_linalg_t) :: la
      logical :: t2ok
      character(len=256) :: t2why

      e_t = 0.0_dp
      if (present(stats)) stats = trc_rccsd_triples_vtile_stats_t()
      if (present(opts)) o = opts
      call amps%t2_check(t2ok, t2why)
      if (.not. t2ok) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: "//trim(t2why))
         return
      end if
      call la%init(1)
      call clock%start()
      call ts%init(ints, o)
      if (ts%status%has_error()) then
         call status%set(ERROR_VALIDATION, ts%status%get_message())
      else
         call rccsd_triples_vtile_run_scratch(ints, amps, ts, la, e_t, status, triple_energies, tile_energies)
         call la%sync()
         if (present(stats)) then
            stats%seconds = clock%get_elapsed_time()
            stats%flops = ts%flops_y + ts%flops_slice + ts%flops_z12 + ts%flops_z3 + ts%flops_hole
            stats%streamed = ts%streamed
            stats%bytes_sent = real(ts%bytes_sent, dp)
            stats%seconds_send = ts%seconds_send
         end if
         if (o%verbose .and. .not. status%has_error()) call log_summary(ints, ts, o, e_t, clock%get_elapsed_time())
      end if
      call ts%release()
      call la%release()
   end subroutine rccsd_triples_vtile_run

   subroutine rccsd_triples_vtile_run_scratch(ints, amps, ts, la, e_t, status, triple_energies, tile_energies)
      !! One (T) with a scratch that `ts%init` planned for these integrals; see `rccsd_triples_vtile_run`
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(out) :: e_t
      type(error_t), intent(out) :: status
      real(dp), intent(out), allocatable, optional :: triple_energies(:)
      real(dp), intent(out), allocatable, optional :: tile_energies(:, :)

      character(len=:), allocatable :: why
      type(timer_type) :: clock, wall
      real(dp), allocatable :: e_tile(:, :)
      real(dp) :: elapsed, logged
      integer :: it, c0, c1, i, j, k, nt, ndone
      logical :: t2ok
      character(len=256) :: t2why

      e_t = 0.0_dp
      call amps%t2_check(t2ok, t2why)
      if (.not. t2ok) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: "//trim(t2why))
         return
      end if
      why = inputs_refusal(ints, amps, ts)
      if (len(why) > 0) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: "//why)
         return
      end if
      ts%seconds_setup = 0.0_dp
      ts%seconds_y = 0.0_dp
      ts%seconds_slice1 = 0.0_dp
      ts%seconds_slice2 = 0.0_dp
      ts%seconds_z12 = 0.0_dp
      ts%seconds_z3 = 0.0_dp
      ts%seconds_hole = 0.0_dp
      ts%seconds_energy = 0.0_dp
      ts%flops_y = 0.0_dp
      ts%flops_slice = 0.0_dp
      ts%flops_z12 = 0.0_dp
      ts%flops_z3 = 0.0_dp
      ts%flops_hole = 0.0_dp
      ts%seconds_send = 0.0_dp
      ts%bytes_sent = 0
      ts%ncomputed = 0
      call la%sync()
      call clock%start()
      call kernel_pack_tvb(ts%no, ts%nv, amps%t2, ints%ooov, ts%tvb)
      call kernel_gather_bo(ts%no, ts%nv, ts%naux, ints%b_ov, ts%bo)
      call lap(la, clock, ts%seconds_setup)
      allocate (e_tile(ts%ntotal, ts%ntiles))
      e_tile = 0.0_dp
      ndone = 0
      logged = 0.0_dp
      call wall%start()
      if (ts%my_part == 0) then
         call global_logger%info("  rccsd (T) vtile: part 0 of "//to_string(ts%nparts)//" starts its "// &
                                 to_string(ts%ntiles_mine)//" of "//to_string(ts%ntiles)//" tiles of up to "// &
                                 to_string(ts%mtile)//" virtuals, device scratch "// &
                                 to_string(real(ts%bytes, dp)/1.0e6_dp, "f0.1")//" MB")
      end if
      do it = 1, ts%ntiles
         if (ts%owner(it) /= ts%my_part) cycle
         c0 = (it - 1)*ts%mtile + 1
         c1 = min(c0 + ts%mtile - 1, ts%nv)
         call tile_setup(ints, amps, ts, la, c0, c1)
         nt = 0
         do i = 1, ts%no
            do j = 1, i
               do k = 1, j
                  if (i == k .and. .not. ts%diagonal) cycle
                  nt = nt + 1
                  ts%trip(:, nt) = [i, j, k]
                  ts%cidx(nt) = canonical_index(i, j, k)
                  if (int(nt, int64) == ts%ncap) then
                     call run_group(ints, amps, ts, la, c0, c1, nt, e_tile(:, it))
                     nt = 0
                  end if
               end do
            end do
         end do
         if (nt > 0) call run_group(ints, amps, ts, la, c0, c1, nt, e_tile(:, it))
         ndone = ndone + 1
         if (ts%my_part == 0) then
            ! the early tiles are the long ones (L = [c0, nv] shrinks), so the time left is less than the count suggests
            call la%sync()
            elapsed = wall%get_elapsed_time()
            if (elapsed - logged >= PROGRESS_SECONDS .or. ndone == ts%ntiles_mine) then
               logged = elapsed
               call global_logger%info("  rccsd (T) vtile: part 0 has done "//to_string(ndone)//" of its "// &
                                       to_string(ts%ntiles_mine)//" tiles (virtuals up to "//to_string(c1)//" of "// &
                                       to_string(ts%nv)//") in "//to_string(elapsed, "f0.1")//" s")
            end if
         end if
      end do
      ts%ncomputed = merge(count_triples(ts%no, ts%diagonal), 0_int64, ts%ntiles_mine > 0)
      call rccsd_triples_vtile_canonical(ts%no, e_tile, e_t, triple_energies)
      if (present(tile_energies)) then
         if (allocated(tile_energies)) deallocate (tile_energies)
         call move_alloc(e_tile, tile_energies)
      end if
      if (.not. abs(e_t) <= huge(1.0_dp)) then
         e_t = 0.0_dp
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vtile: E(T) is NaN or infinite (a zero denominator or a "// &
                         "non-finite amplitude or integral)")
      end if
   end subroutine rccsd_triples_vtile_run_scratch

   pure function count_triples(no, diagonal) result(n)
      !! The occupied triples a run computes
      integer, intent(in) :: no
      logical, intent(in) :: diagonal
      integer(int64) :: n

      n = int(no, int64)*(no + 1)*(no + 2)/6
      if (.not. diagonal) n = n - no
   end function count_triples

   subroutine lap(la, clock, acc)
      !! Adds the device seconds since the clock was started to `acc` and restarts it
      type(trc_linalg_t), intent(in) :: la
      type(timer_type), intent(inout) :: clock
      real(dp), intent(inout) :: acc

      call la%sync()
      acc = acc + clock%get_elapsed_time()
      call clock%start()
   end subroutine lap

   function inputs_refusal(ints, amps, ts) result(why)
      !! Empty when the inputs can be used with the scratch, else the reason
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vtile_scratch_t), intent(in) :: ts
      character(len=:), allocatable :: why

      why = ""
      if (ts%stamp == 0 .or. .not. allocated(ts%q)) then
         why = "the scratch is not initialised"
      else if (ints%stamp == 0 .or. .not. allocated(ints%b_ov) .or. .not. ints%has_vv() .or. &
               .not. allocated(ints%ooov) .or. .not. allocated(ints%ovov) .or. .not. allocated(ints%eps_o) .or. &
               .not. allocated(ints%eps_v)) then
         why = "the integral blocks are empty (no successful build)"
      else if (ts%streamed .and. .not. allocated(ts%rsrc)) then
         why = "the scratch has no staging arrays for the streamed route"
      else if (.not. ts%streamed .and. .not. (ints%vv_mapped .and. allocated(ints%b_vv))) then
         why = "(vv|P) is not on the device ("//trim(ints%vv_why)//") and the scratch was planned for the resident route"
      else if (ts%stamp /= ints%stamp) then
         why = "the scratch was planned for an earlier build of the integrals (stale stamp): init it again"
      else if (ts%no /= ints%no .or. ts%nv /= ints%nv .or. ts%naux /= ints%naux) then
         why = "the scratch has the sizes of other integrals"
      else if (.not. allocated(amps%t1) .or. .not. allocated(amps%t2)) then
         why = "the amplitudes are not allocated"
      else if (amps%no /= ints%no .or. amps%nv /= ints%nv) then
         why = "the amplitudes are of another size than the integrals"
      else if (any(shape(amps%t1) /= [ints%no, ints%nv]) .or. any(shape(amps%t2) /= [ints%no, ints%no, ints%nv, ints%nv])) then
         why = "the amplitude arrays do not have the shape (no, nv) and (no, no, nv, nv)"
      else if (any(shape(ints%b_ov) /= [ints%no*ints%nv, ints%naux]) .or. &
               ints%vv_elements() /= int(ints%nv, int64)*ints%nv*ints%naux .or. &
               any(shape(ints%ooov) /= [ints%no, ints%no, ints%no, ints%nv]) .or. &
               any(shape(ints%ovov) /= [ints%no, ints%nv, ints%no, ints%nv]) .or. &
               size(ints%eps_o) /= ints%no .or. size(ints%eps_v) /= ints%nv) then
         why = "the integral blocks do not have the shapes of (no, nv)"
      end if
      if (len(why) > 0) why = trim(why)//" ("//to_string(ints%no)//" occupied, "//to_string(ints%nv)//" virtual)"
   end function inputs_refusal

   pure function canonical_index(i, j, k) result(n)
      !! The position of the triple i >= j >= k in the order i = 1..no, j = 1..i, k = 1..j, k fastest
      integer, intent(in) :: i, j, k
      integer(int64) :: n

      n = int(i - 1, int64)*i*(i + 1)/6 + int(j - 1, int64)*j/2 + k
   end function canonical_index

   pure function tvb_pos(ts, w0, p, q) result(pos)
      !! Position of the column block (:, w0:, p, q) of tvb, (nv + no, nv, no, no)
      type(trc_rccsd_triples_vtile_scratch_t), intent(in) :: ts
      integer, intent(in) :: w0, p, q
      integer(int64) :: pos

      pos = 1_int64 + int(ts%nv + ts%no, int64)*(w0 - 1) + int(ts%nv + ts%no, int64)*ts%nv*((p - 1) + int(ts%no, int64)*(q - 1))
   end function tvb_pos

   pure function slice_pos(ts, nl, mm, o, layout) result(pos)
      !! Position of the slice of orbital o and layout 1 or 2 in `sl`, each (n, m, nv + no)
      type(trc_rccsd_triples_vtile_scratch_t), intent(in) :: ts
      integer, intent(in) :: nl, mm, o, layout
      integer(int64) :: pos

      pos = 1_int64 + (int(layout - 1, int64)*ts%no + (o - 1))*nl*mm*(ts%nv + ts%no)
   end function slice_pos

   pure function slab_pos(nl, mm, s, f, kind) result(pos)
      !! Position of the slab (kind 1 Z1, 2 Z2, 3 Z3) of frame f of the group's triple s in `q`
      integer, intent(in) :: nl, mm, s, f, kind
      integer(int64) :: pos

      pos = 1_int64 + (int(s - 1, int64)*9 + (f - 1)*3 + (kind - 1))*nl*nl*mm
   end function slab_pos

   subroutine tile_setup(ints, amps, ts, la, c0, c1)
      !! What the tile c0..c1 shares between its triples: Y, and the slices of every orbital in both layouts
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: c0, c1

      type(timer_type) :: clock
      integer :: no, nv, naux, nl, mm, p0, np
      real(dp) :: v

      no = ts%no
      nv = ts%nv
      naux = ts%naux
      nl = nv - c0 + 1
      mm = c1 - c0 + 1
      v = real(nv, dp)
      call la%sync()
      call clock%start()
      ! Y(y,P,(r3,r2,w)) = sum_f b_vv(f,(y,P)) t2((r3,r2,w),f): "T","T", b_vv read in place as (nv, nv naux), the columns
      ! w of the tile of t2 as (no^2 mm, nv) with the leading dimension no^2 nv
      if (ts%streamed) then
         ! a block of P columns at a time: the GEMM of the block writes the rows nv (p0 - 1) + 1 .. of Y (ldc nv naux). The
         ! staged block holds every row of (vv|P) for its columns, so it also gives layout 2 (below), accumulated over the
         ! blocks into `stg`, which nothing else uses before layout 2 is permuted
         do p0 = 1, naux, ts%pblock
            np = min(ts%pblock, naux - p0 + 1)
            call send_pblock(ints, ts, p0, np)
            call lap(la, clock, ts%seconds_send)
            call la%gemm("T", "T", nv*np, no*no*mm, nv, 1.0_dp, ts%ysrc, nv, amps%t2(1, 1, c0, 1), no*no*nv, 0.0_dp, &
                         ts%ya(1 + int(nv, int64)*(p0 - 1)), nv*naux)
            call lap(la, clock, ts%seconds_y)
            ! layout 2, Lc2_o(x,y,f) = (o y|f x): rows (o,y), columns (f,x), x in L = rows nv (c0 - 1) + 1 .. of the block
            call la%gemm("N", "T", no*mm, nv*nl, np, 1.0_dp, ints%b_ov(1 + no*(c0 - 1), p0), no*nv, &
                         ts%ysrc(1 + nv*(c0 - 1), 1), nv*nv, merge(0.0_dp, 1.0_dp, p0 == 1), ts%stg, no*mm)
            call lap(la, clock, ts%seconds_slice2)
         end do
         call kernel_perm_slice(no, nv, nl, mm, c0, 2, ts%stg, amps%t2, ts%sl)
         call lap(la, clock, ts%seconds_slice2)
         ! layout 1, Lc1_o(x,y,f) = (o x|f y), x in L, y in C: rows (o,x), columns (f,y) = the rows of C, sent for this
         call send_rows(ints, ts, c0, mm)
         call lap(la, clock, ts%seconds_send)
         call la%gemm("N", "T", no*nl, nv*mm, naux, 1.0_dp, ints%b_ov(1 + no*(c0 - 1), 1), no*nv, ts%rsrc, nv*mm, 0.0_dp, &
                      ts%stg, no*nl)
         call kernel_perm_slice(no, nv, nl, mm, c0, 1, ts%stg, amps%t2, ts%sl)
         call lap(la, clock, ts%seconds_slice1)
      else
         call la%gemm("T", "T", nv*naux, no*no*mm, nv, 1.0_dp, ints%b_vv, nv, amps%t2(1, 1, c0, 1), no*no*nv, 0.0_dp, ts%ya, &
                      nv*naux)
         call lap(la, clock, ts%seconds_y)
         ! layout 1, Lc1_o(x,y,f) = (o x|f y), x in L, y in C: rows (o,x), columns (f,y)
         call la%gemm("N", "T", no*nl, nv*mm, naux, 1.0_dp, ints%b_ov(1 + no*(c0 - 1), 1), no*nv, &
                      ints%b_vv(1 + nv*(c0 - 1), 1), nv*nv, 0.0_dp, ts%stg, no*nl)
         call kernel_perm_slice(no, nv, nl, mm, c0, 1, ts%stg, amps%t2, ts%sl)
         call lap(la, clock, ts%seconds_slice1)
         ! layout 2, Lc2_o(x,y,f) = (o y|f x): rows (o,y), columns (f,x)
         call la%gemm("N", "T", no*mm, nv*nl, naux, 1.0_dp, ints%b_ov(1 + no*(c0 - 1), 1), no*nv, &
                      ints%b_vv(1 + nv*(c0 - 1), 1), nv*nv, 0.0_dp, ts%stg, no*mm)
         call kernel_perm_slice(no, nv, nl, mm, c0, 2, ts%stg, amps%t2, ts%sl)
         call lap(la, clock, ts%seconds_slice2)
      end if
      ts%flops_y = ts%flops_y + 2.0_dp*v*naux*no*no*mm*v
      ts%flops_slice = ts%flops_slice + 2.0_dp*no*(real(nl, dp)*nv*mm + real(mm, dp)*nv*nl)*naux
   end subroutine tile_setup

   subroutine send_pblock(ints, ts, p0, np)
      !! ysrc(:, 1:np) = the columns p0..p0+np-1 of (vv|P) from the host source (the store when its window is open, else the
      !! private b_vv), then `update device` of exactly that section. The caller has synchronised the device (`lap`) so no
      !! GEMM still reads ysrc
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: ts
      integer, intent(in) :: p0, np

      if (ints%vv_store%is_open()) then
         call rccsd_vvstore_pblock(ints%vv_store, p0, p0 + np - 1, ts%ysrc)
      else
         call rccsd_vvtile_pblock(ts%nv, ts%naux, p0, p0 + np - 1, ints%b_vv, ts%ysrc)
      end if
      !$acc update device(ts%ysrc(:, 1:np))
      ts%bytes_sent = ts%bytes_sent + 8_int64*ts%nv*ts%nv*np
   end subroutine send_pblock

   subroutine send_rows(ints, ts, row0, nrow)
      !! rsrc(1:nv nrow naux) = the rows (a, row0..row0+nrow-1) of (vv|P), packed (nv nrow, naux), from the host source, then
      !! `update device` of exactly that section. nrow <= the tile width the staging array was sized for
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: ts
      integer, intent(in) :: row0, nrow

      integer(int64) :: n

      n = int(ts%nv, int64)*nrow*ts%naux
      if (ints%vv_store%is_open()) then
         call rccsd_vvstore_gather(ints%vv_store, nrow, row0, ts%rsrc(1))
      else
         call rccsd_vvtile_gather(ts%nv, nrow, row0, ts%naux, ints%b_vv, ts%rsrc(1))
      end if
      !$acc update device(ts%rsrc(1:n))
      ts%bytes_sent = ts%bytes_sent + 8_int64*n
   end subroutine send_rows

   subroutine run_group(ints, amps, ts, la, c0, c1, nt, e_col)
      !! The `nt` triples of ts%trip for the tile c0..c1: the slabs of each, then the energy kernels; the partial energy
      !! of triple s goes to e_col at its canonical position
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: c0, c1, nt
      real(dp), intent(inout) :: e_col(:)

      type(timer_type) :: clock
      integer :: s, i, j, k

      do s = 1, nt
         i = ts%trip(1, s)
         j = ts%trip(2, s)
         k = ts%trip(3, s)
         ts%amap(1, s) = 1
         ts%amap(2, s) = merge(1, 2, k == j)
         ts%amap(3, s) = merge(ts%amap(2, s), 3, i == j)
         ts%amap(4, s) = 1
      end do
      !$acc update device(ts%trip(1:3, 1:nt), ts%amap(1:4, 1:nt))
      do s = 1, nt
         call triple_slabs(amps, ts, la, c0, c1, s)
      end do
      call la%sync()
      call clock%start()
      call tile_energy(ints, amps, ts, nt, c0, c1 - c0 + 1)
      call lap(la, clock, ts%seconds_energy)
      !$acc update self(ts%etrip(1:nt))
      do s = 1, nt
         e_col(ts%cidx(s)) = ts%etrip(s)
      end do
   end subroutine run_group

   subroutine triple_slabs(amps, ts, la, c0, c1, s)
      !! The slabs Z1, Z2, Z3 of every frame the triple s of the group needs (module header, SLABS)
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: c0, c1, s

      type(timer_type) :: clock
      type(trc_gemm_batch_t) :: g1, g2, h1, h2
      integer :: no, nv, naux, nl, mm, kk, f, a1, a2, a3, i, j, k, mrows
      integer(int64) :: z1, z2, z3, ysz
      no = ts%no
      nv = ts%nv
      naux = ts%naux
      nl = nv - c0 + 1
      mm = c1 - c0 + 1
      kk = nv + no
      mrows = nl*mm
      i = ts%trip(1, s)
      j = ts%trip(2, s)
      k = ts%trip(3, s)
      ysz = int(nv, int64)*naux*no*no
      g1 = trc_gemm_batch(nl, nl, naux, mm, lda=nv, ldb=nv, ldc=nl, sa=0_int64, sb=ysz, sc=int(nl, int64)*nl, &
                          transa="N", transb="T")
      g2 = trc_gemm_batch(nl, nl, naux, mm, lda=nv, ldb=nv, ldc=nl, sa=ysz, sb=0_int64, sc=int(nl, int64)*nl, &
                          transa="N", transb="T")
      ! hole part of Z3, one GEMM over m (K = no) per y: C(x,z) = A^T B with A the (m, x) block of t2 (x strided)
      h1 = trc_gemm_batch(nl, mm, no, nl, lda=no*no*nv, ldb=kk, ldc=nl*nl, sa=int(no, int64)*no, sb=0_int64, &
                          sc=int(nl, int64), transa="T", transb="N")
      h2 = trc_gemm_batch(nl, mm, no, nl, lda=no*no, ldb=kk, ldc=nl*nl, sa=int(no, int64)*no*nv, sb=0_int64, &
                          sc=int(nl, int64), transa="T", transb="N")
      call la%sync()
      call clock%start()
      do f = 1, 3
         if (ts%amap(f, s) /= f) cycle
         select case (f)
         case (1)
            a1 = i
            a2 = j
            a3 = k
         case (2)
            a1 = i
            a2 = k
            a3 = j
         case default
            a1 = j
            a2 = k
            a3 = i
         end select
         z1 = slab_pos(nl, mm, s, f, 1)
         z2 = slab_pos(nl, mm, s, f, 2)
         ! Z2 = Lc1_a1 B'(a2,a3) + Lc2_a2 B'(a1,a3);  Z1 (stored (y,x,z)) = Lc2_a1 B'(a2,a3) + Lc1_a2 B'(a1,a3)
         call la%gemm("N", "N", mrows, nl, kk, 1.0_dp, ts%sl(slice_pos(ts, nl, mm, a1, 1)), mrows, &
                      ts%tvb(tvb_pos(ts, c0, a2, a3)), kk, 0.0_dp, ts%q(z2), mrows)
         call la%gemm("N", "N", mrows, nl, kk, 1.0_dp, ts%sl(slice_pos(ts, nl, mm, a2, 2)), mrows, &
                      ts%tvb(tvb_pos(ts, c0, a1, a3)), kk, 1.0_dp, ts%q(z2), mrows)
         call la%gemm("N", "N", mrows, nl, kk, 1.0_dp, ts%sl(slice_pos(ts, nl, mm, a1, 2)), mrows, &
                      ts%tvb(tvb_pos(ts, c0, a2, a3)), kk, 0.0_dp, ts%q(z1), mrows)
         call la%gemm("N", "N", mrows, nl, kk, 1.0_dp, ts%sl(slice_pos(ts, nl, mm, a2, 1)), mrows, &
                      ts%tvb(tvb_pos(ts, c0, a1, a3)), kk, 1.0_dp, ts%q(z1), mrows)
         ts%flops_z12 = ts%flops_z12 + 4.0_dp*2.0_dp*mrows*nl*kk
      end do
      call lap(la, clock, ts%seconds_z12)
      do f = 1, 3
         if (ts%amap(f, s) /= f) cycle
         select case (f)
         case (1)
            a1 = i
            a2 = j
            a3 = k
         case (2)
            a1 = i
            a2 = k
            a3 = j
         case default
            a1 = j
            a2 = k
            a3 = i
         end select
         z3 = slab_pos(nl, mm, s, f, 3)
         ! Z3 particle = bo_a1(L,:) Y_(a3,a2)(L,:,w)^T + Y_(a3,a1)(L,:,w) bo_a2(L,:)^T, batched over w in C
         call la%gemm_batched(g1, ts%bo(c0 + int(nv, int64)*naux*(a1 - 1)), &
                              ts%ya(c0 + int(nv, int64)*naux*((a3 - 1) + int(no, int64)*(a2 - 1))), ts%q(z3), 1.0_dp, 0.0_dp)
         call la%gemm_batched(g2, ts%ya(c0 + int(nv, int64)*naux*((a3 - 1) + int(no, int64)*(a1 - 1))), &
                              ts%bo(c0 + int(nv, int64)*naux*(a2 - 1)), ts%q(z3), 1.0_dp, 1.0_dp)
         ts%flops_z3 = ts%flops_z3 + 2.0_dp*2.0_dp*nl*nl*real(naux, dp)*mm
      end do
      call lap(la, clock, ts%seconds_z3)
      do f = 1, 3
         if (ts%amap(f, s) /= f) cycle
         select case (f)
         case (1)
            a1 = i
            a2 = j
            a3 = k
         case (2)
            a1 = i
            a2 = k
            a3 = j
         case default
            a1 = j
            a2 = k
            a3 = i
         end select
         z3 = slab_pos(nl, mm, s, f, 3)
         ! -sum_m [t2(m,a1,y,x) ooov(a2,m,a3,z) + t2(m,a2,x,y) ooov(a1,m,a3,z)]: tvb holds -ooov(o2,m,o3,w) as its rows
         ! nv + m of B'(o2,o3), so each term is a GEMM over m, batched over y (x is the strided t2 column in both)
         call la%gemm_batched(h1, amps%t2(1, a1, c0, c0), ts%tvb(tvb_pos(ts, c0, a2, a3) + nv), ts%q(z3), 1.0_dp, 1.0_dp)
         call la%gemm_batched(h2, amps%t2(1, a2, c0, c0), ts%tvb(tvb_pos(ts, c0, a1, a3) + nv), ts%q(z3), 1.0_dp, 1.0_dp)
         ts%flops_hole = ts%flops_hole + 2.0_dp*2.0_dp*nl*nl*real(no, dp)*mm
      end do
      call lap(la, clock, ts%seconds_hole)
   end subroutine triple_slabs

   subroutine tile_energy(ints, amps, ts, nt, c0, mm)
      !! The energy kernels over the `nt` triples of the group for the tile c0..c0+mm-1; the sums stay on the device
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vtile_scratch_t), intent(inout) :: ts
      integer, intent(in) :: nt, c0, mm

      call kernel_gather_vm(ts%no, ts%nv, nt, ts%ncap, ints%ovov, ts%trip, ts%vm)
      call kernel_gather_vt(ts%no, ts%nv, nt, ts%ncap, amps%t1, ts%trip, ts%vt)
      call kernel_energy_rows(ts%no, ts%nv, mm, c0, nt, ts%ncap, ts%q, ts%vm, ts%vt, ints%eps_o, ints%eps_v, ts%trip, &
                              ts%amap, ts%part)
      call kernel_energy_cols(ts%nv, mm, c0, nt, ts%ncap, ts%part, ts%col)
      call kernel_energy_sum(ts%nv, c0, nt, ts%ncap, ts%col, ts%etrip)
   end subroutine tile_energy

   subroutine log_summary(ints, ts, opts, e_t, seconds)
      !! The verbose table: tiles, scratch, device time by stage, counted flops and the rates
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vtile_scratch_t), intent(in) :: ts
      type(trc_rccsd_triples_dev_options_t), intent(in) :: opts
      real(dp), intent(in) :: e_t, seconds

      character(len=320) :: line
      integer :: m_resident
      character(len=80) :: source
      real(dp) :: flops_all, secs_all

      write (line, "(a,i0,a,i0,a,f20.12,a,f9.2,a)") "  rccsd (T) device vtile: no ", ints%no, " nv ", ints%nv, &
         "   E(T)              ", e_t, "   ", seconds, " s"
      call global_logger%info(trim(line))
      write (line, "(a,i0,a,i0,a,i0,a,i0,a,f9.1,a,f9.1,a)") "    ", ts%ntiles, " tiles of up to ", ts%mtile, &
         " virtuals, groups of up to ", ts%ncap, " of the ", ts%ntotal, " occupied triples, device scratch ", &
         real(ts%bytes, dp)/1.0e6_dp, " MB (Y ", real(rccsd_triples_vtile_y_bytes(ints%no, ints%nv, ints%naux, ts%mtile), dp)/ &
         1.0e6_dp, " MB)"
      call global_logger%info(trim(line))
      if (ts%streamed) then
         if (ints%vv_store%is_open()) then
            source = rccsd_vvstore_place(ints%vv_store)
         else if (ints%vv_mapped) then
            source = "the private host array (the mapped device array stays unread)"
         else
            source = "the private host array"
         end if
         write (line, "(a,f12.1,a,i0,a,f9.3,a)") "    (vv|P) streamed from "//trim(source)//": ", &
            real(ts%bytes_sent, dp)/1.0e6_dp, " MB sent (Y in blocks of ", ts%pblock, " auxiliary functions), gather and "// &
            "update device ", ts%seconds_send, " s (not in the stage times below)"
      else
         line = "    (vv|P) read in place on the device"
      end if
      call global_logger%info(trim(line))
      if (ts%streamed) then
         m_resident = rccsd_triples_vtile_resident_width(ints, opts)
         if (m_resident > ts%mtile) then
            call global_logger%info("    the staging arrays narrowed the tile: the resident plan would take "// &
                                    to_string(m_resident)//" virtuals, this one "//to_string(ts%mtile))
         end if
      end if
      if (ts%nparts > 1) then
         write (line, "(a,i0,a,i0,a,i0,a,f6.1,a)") "    part ", ts%my_part, " of ", ts%nparts, ": ", ts%ntiles_mine, &
            " tiles, modelled share ", 100.0_dp*ts%share, " %"
         call global_logger%info(trim(line))
      end if
      write (line, "(a,f9.3,a,f9.3,a,f9.3,a,f9.3,a,f9.3,a,f9.3,a,f9.3,a,f9.3)") "    seconds: repacks ", ts%seconds_setup, &
         "  Y build ", ts%seconds_y, "  slices (x in L, y in C) ", ts%seconds_slice1, "  slices (y in C, x in L, swapped) ", &
         ts%seconds_slice2, "  Z1 Z2 gemms ", ts%seconds_z12, "  Z3 particle gemms ", ts%seconds_z3, "  Z3 hole gemms ", &
         ts%seconds_hole, "  energy ", ts%seconds_energy
      call global_logger%info(trim(line))
      secs_all = ts%seconds_y + ts%seconds_slice1 + ts%seconds_slice2 + ts%seconds_z12 + ts%seconds_z3 + ts%seconds_hole
      flops_all = ts%flops_y + ts%flops_slice + ts%flops_z12 + ts%flops_z3 + ts%flops_hole
      line = "    flops: Y "//si_string(ts%flops_y, "FLOP")//"  slices "//si_string(ts%flops_slice, "FLOP")//"  Z1 Z2 "// &
             si_string(ts%flops_z12, "FLOP")//" ("//si_string(ts%flops_z12/max(ts%seconds_z12, tiny(1.0_dp)), "FLOP/s")// &
             ")  Z3 "//si_string(ts%flops_z3, "FLOP")//" ("// &
             si_string(ts%flops_z3/max(ts%seconds_z3, tiny(1.0_dp)), "FLOP/s")//")  Z3 hole "// &
             si_string(ts%flops_hole, "FLOP")//" ("// &
             si_string(ts%flops_hole/max(ts%seconds_hole, tiny(1.0_dp)), "FLOP/s")//")  all "//si_string(flops_all, "FLOP")// &
             " ("//si_string(flops_all/max(secs_all, tiny(1.0_dp)), "FLOP/s")//")"
      call global_logger%info(trim(line))
   end subroutine log_summary

   subroutine kernel_pack_tvb(no, nv, t2, ooov, tvb)
      !! ---------------------------------------------------------------------
      !! the kernels. Each takes its arrays as explicit-shape dummies and runs one
      !! `do concurrent` over ONE flattened index, whose body calls an item routine
      !! of this module and assigns one array element. No `x%name` appears in any.
      !! ---------------------------------------------------------------------
      !! tvb(f,w,o2,o3) = t2(o3,o2,w,f) for f <= nv, tvb(nv+m,w,o2,o3) = -ooov(o2,m,o3,w): B' of every (o2,o3)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(int(no, int64)*no*nv*nv)
      real(dp), intent(in) :: ooov(int(no, int64)*no*no*nv)
      real(dp), intent(out) :: tvb(int(nv + no, int64)*nv*no*no)
      integer(int64) :: t, n

      n = int(nv + no, int64)*nv*no*no
      do concurrent(t=1:n)
         tvb(t) = tvb_item(TRC_DC_INDEX(t), no, nv, t2, ooov)
      end do
   end subroutine kernel_pack_tvb

   subroutine kernel_gather_bo(no, nv, naux, b_ov, bo)
      !! bo(x,P,o) = b_ov(o + no (x-1), P): the strided rows of every occupied orbital, contiguous for the Z3 GEMMs
      integer, intent(in) :: no, nv, naux
      real(dp), intent(in) :: b_ov(int(no, int64)*nv*naux)
      real(dp), intent(out) :: bo(int(nv, int64)*naux*no)
      integer(int64) :: t, n

      n = int(nv, int64)*naux*no
      do concurrent(t=1:n)
         bo(t) = bo_item(TRC_DC_INDEX(t), no, nv, naux, b_ov)
      end do
   end subroutine kernel_gather_bo

   subroutine kernel_perm_slice(no, nv, nl, mm, c0, layout, stg, t2, sl)
      !! The slices of layout 1 or 2 of every orbital, (n, m, nv + no) each: the integral columns from the GEMM output
      !! `stg`, the t2 columns gathered
      integer, intent(in) :: no, nv, nl, mm, c0, layout
      real(dp), intent(in) :: stg(int(no, int64)*nv*nv*mm)
      real(dp), intent(in) :: t2(int(no, int64)*no*nv*nv)
      real(dp), intent(inout) :: sl(2_int64*no*nl*mm*(nv + no))
      integer(int64) :: t, n, off

      n = int(no, int64)*nl*mm*(nv + no)
      off = int(layout - 1, int64)*n
      do concurrent(t=1:n)
         sl(off + t) = slice_item(TRC_DC_INDEX(t), no, nv, nl, mm, c0, layout, stg, t2)
      end do
   end subroutine kernel_perm_slice

   subroutine kernel_gather_vm(no, nv, nt, ncap, ovov, trip, vm)
      !! vm(:,:,1,s) = ovov(i,:,j,:), vm(:,:,2,s) = ovov(i,:,k,:), vm(:,:,3,s) = ovov(j,:,k,:) for (i,j,k) = trip(:,s)
      integer, intent(in) :: no, nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(out) :: vm(int(nv, int64)*nv*3*ncap)
      integer(int64) :: t, n

      n = int(nv, int64)*nv*3*nt
      do concurrent(t=1:n)
         vm(t) = vm_item(TRC_DC_INDEX(t), no, nv, ncap, ovov, trip)
      end do
   end subroutine kernel_gather_vm

   subroutine kernel_gather_vt(no, nv, nt, ncap, t1, trip, vt)
      !! vt(:,1,s) = t1(i,:), vt(:,2,s) = t1(j,:), vt(:,3,s) = t1(k,:) for (i,j,k) = trip(:,s)
      integer, intent(in) :: no, nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: t1(no, nv)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(out) :: vt(int(nv, int64)*3*ncap)
      integer(int64) :: t, n

      n = int(nv, int64)*3*nt
      do concurrent(t=1:n)
         vt(t) = vt_item(TRC_DC_INDEX(t), no, nv, ncap, t1, trip)
      end do
   end subroutine kernel_gather_vt

   subroutine kernel_energy_rows(no, nv, mm, c0, nt, ncap, q, vm, vt, eps_o, eps_v, trip, amap, part)
      !! part(c,b,s) = sum_{a>=b} of the energy of (a,b,c) for occupied triple s, c = c0..c0+mm-1 and b in L (0 for c > b)
      integer, intent(in) :: no, nv, mm, c0, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: q(9_int64*(nv - c0 + 1)*(nv - c0 + 1)*mm*ncap)
      real(dp), intent(in) :: vm(nv, nv, 3, ncap), vt(nv, 3, ncap), eps_o(no), eps_v(nv)
      integer, intent(in) :: trip(3, ncap), amap(4, ncap)
      real(dp), intent(out) :: part(int(mm, int64)*nv*ncap)
      integer(int64) :: t, n

      n = int(mm, int64)*(nv - c0 + 1)*nt
      do concurrent(t=1:n)
         part(t) = row_energy_item(TRC_DC_INDEX(t), no, nv, mm, c0, ncap, q, vm, vt, eps_o, eps_v, trip, amap)
      end do
   end subroutine kernel_energy_rows

   subroutine kernel_energy_cols(nv, mm, c0, nt, ncap, part, col)
      !! col(b,s) = sum_c part(c,b,s), in index order, b in L
      integer, intent(in) :: nv, mm, c0, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: part(int(mm, int64)*nv*ncap)
      real(dp), intent(out) :: col(int(nv, int64)*ncap)
      integer(int64) :: t, n

      n = int(nv - c0 + 1, int64)*nt
      do concurrent(t=1:n)
         col(t) = run_sum_item(TRC_DC_INDEX(t), mm, int(mm, int64)*nv*ncap, part)
      end do
   end subroutine kernel_energy_cols

   subroutine kernel_energy_sum(nv, c0, nt, ncap, col, etrip)
      !! etrip(s) = sum_b col(b,s), in index order
      integer, intent(in) :: nv, c0, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: col(int(nv, int64)*ncap)
      real(dp), intent(out) :: etrip(ncap)
      integer(int64) :: s

      do concurrent(s=1:int(nt, int64))
         etrip(s) = run_sum_item(TRC_DC_INDEX(s), nv - c0 + 1, int(nv, int64)*ncap, col)
      end do
   end subroutine kernel_energy_sum

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies, scalars
      !! only. A flat 1-based index t is the position in the array that is written,
      !! first index fastest.
      !! A call in a `do concurrent` body passes the loop index through the TRC_DC_INDEX macro:
      !! see inc/trc_dc_index.inc (an ifx miscompilation of the plain variable).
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

   pure function tvb_item(t, no, nv, t2, ooov) result(v)
      !! tvb(r,w,o2,o3): t2(o3,o2,w,r) for r <= nv, else -ooov(o2,r-nv,o3,w); position t of (nv + no, nv, no, no)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(int(no, int64)*no*nv*nv)
      real(dp), intent(in) :: ooov(int(no, int64)*no*no*nv)
      real(dp) :: v
      integer :: r, w, o2, o3

      call split4(t, nv + no, nv, no, r, w, o2, o3)
      if (r <= nv) then
         v = t2(o3 + int(no, int64)*(o2 - 1) + int(no, int64)*no*(w - 1) + int(no, int64)*no*nv*(r - 1))
      else
         v = -ooov(o2 + int(no, int64)*(r - nv - 1) + int(no, int64)*no*(o3 - 1) + int(no, int64)*no*no*(w - 1))
      end if
   end function tvb_item

   pure function bo_item(t, no, nv, naux, b_ov) result(v)
      !! b_ov(o + no (x-1), P) at position t of (nv, naux, no)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, naux
      real(dp), intent(in) :: b_ov(int(no, int64)*nv*naux)
      real(dp) :: v
      integer :: x, p, o, unused

      call split4(t, nv, naux, no, x, p, o, unused)
      v = b_ov(o + int(no, int64)*(x - 1) + int(no, int64)*nv*(p - 1))
   end function bo_item

   pure function slice_item(t, no, nv, nl, mm, c0, layout, stg, t2) result(v)
      !! Element t of the slices of one layout, (n, m, nv + no) per orbital, orbital slowest. Layout 1: [(o x|f y) | t2(m',o,y,x)]
      !! with the GEMM output stg(o, x, f, y) of rows (o,x) and columns (f,y); layout 2: [(o y|f x) | t2(m',o,x,y)] from
      !! stg(o, y, f, x). x is the position in L, y the position in C
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, nl, mm, c0, layout
      real(dp), intent(in) :: stg(int(no, int64)*nv*nv*mm)
      real(dp), intent(in) :: t2(int(no, int64)*no*nv*nv)
      real(dp) :: v
      integer :: xl, yc, kcol, o, x, y
      integer(int64) :: o64

      o64 = no
      call split4(t, nl, mm, nv + no, xl, yc, kcol, o)
      x = c0 - 1 + xl
      y = c0 - 1 + yc
      if (kcol <= nv) then
         if (layout == 1) then
            v = stg(o + o64*(xl - 1) + o64*nl*((kcol - 1) + int(nv, int64)*(yc - 1)))
         else
            v = stg(o + o64*(yc - 1) + o64*mm*((kcol - 1) + int(nv, int64)*(xl - 1)))
         end if
      else
         kcol = kcol - nv
         if (layout == 1) then
            v = t2(kcol + o64*(o - 1) + o64*no*(y - 1) + o64*no*nv*(x - 1))
         else
            v = t2(kcol + o64*(o - 1) + o64*no*(x - 1) + o64*no*nv*(y - 1))
         end if
      end if
   end function slice_item

   pure function run_sum_item(t, n, nx, x) result(e)
      !! x((t-1) n + 1) + ... + x(t n), added in index order
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: nx
      integer, intent(in) :: n
      real(dp), intent(in) :: x(nx)
      real(dp) :: e
      integer :: r

      e = 0.0_dp
      do r = 1, n
         e = e + x((t - 1)*n + r)
      end do
   end function run_sum_item

   pure function zval(qq, qn, base, n2m, nl, mm, c0, f, kind, p1, p2, p3) result(z)
      !! The entry (p1,p2,p3) of the array U of frame f, read from its slab of kind 1 (Z1, stored (p2,p1,p3)), 2 (Z2) or
      !! 3 (Z3): the entry whose virtual of C sits at position 1, 2 or 3; `base` is the triple's first element of q
      !$acc routine seq
      integer(int64), intent(in) :: qn, base, n2m
      real(dp), intent(in) :: qq(qn)
      integer, intent(in) :: nl, mm, c0, f, kind, p1, p2, p3
      real(dp) :: z
      integer(int64) :: off, i1, i2, i3

      off = base + (int(f - 1, int64)*3 + (kind - 1))*n2m
      i1 = p1 - c0
      i2 = p2 - c0
      i3 = p3 - c0
      if (kind == 3) then
         z = qq(off + 1 + i1 + nl*i2 + int(nl, int64)*nl*i3)
      else if (kind == 2) then
         z = qq(off + 1 + i1 + nl*i2 + int(nl, int64)*mm*i3)
      else
         z = qq(off + 1 + i2 + nl*i1 + int(nl, int64)*mm*i3)
      end if
   end function zval

   pure function w_at(p, q, r, k1, k2, k3, qq, qn, base, n2m, nl, mm, c0, f1, f2, f3) result(w)
      !! W(p,q,r) = U1(p,q,r) + U2(p,r,q) + U3(q,r,p) with the slab kinds k1, k2, k3 where c sits in each (module header)
      !$acc routine seq
      integer, intent(in) :: p, q, r, k1, k2, k3, nl, mm, c0, f1, f2, f3
      integer(int64), intent(in) :: qn, base, n2m
      real(dp), intent(in) :: qq(qn)
      real(dp) :: w

      w = zval(qq, qn, base, n2m, nl, mm, c0, f1, k1, p, q, r) &
          + zval(qq, qn, base, n2m, nl, mm, c0, f2, k2, p, r, q) &
          + zval(qq, qn, base, n2m, nl, mm, c0, f3, k3, q, r, p)
   end function w_at

   pure function vm_item(t, no, nv, ncap, ovov, trip) result(v)
      !! vm(p,q,m,s), position t of (nv, nv, 3, nt): ovov(i,p,j,q), ovov(i,p,k,q), ovov(j,p,k,q) for m = 1, 2, 3
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: v
      integer :: p, q, m, s

      call split4(t, nv, nv, 3, p, q, m, s)
      if (m == 1) then
         v = ovov(trip(1, s), p, trip(2, s), q)
      else if (m == 2) then
         v = ovov(trip(1, s), p, trip(3, s), q)
      else
         v = ovov(trip(2, s), p, trip(3, s), q)
      end if
   end function vm_item

   pure function vt_item(t, no, nv, ncap, t1, trip) result(v)
      !! vt(p,m,s), position t of (nv, 3, nt): t1(o,p) for o the m-th orbital of triple s
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: v
      integer :: p, m, s, unused

      call split4(t, nv, 3, 1, p, m, unused, s)
      v = t1(trip(m, s), p)
   end function vt_item

   pure function row_energy_item(t, no, nv, mm, c0, ncap, qq, vm, vt, eps_o, eps_v, trip, amap) result(e)
      !! sum_{a >= b} 1/(s_v D) sum_P X(P) R(P) for the virtual pair (b,c), c in C, b >= c in L, of one occupied triple:
      !! position t of (m[c], n[b], nt[s]); 0 when c > b
      !!
      !! The operations are the ijk routine's; only the six W differ: each is read from the slab where c sits
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: no, nv, mm, c0
      real(dp), intent(in) :: qq(9_int64*(nv - c0 + 1)*(nv - c0 + 1)*mm*ncap)
      real(dp), intent(in) :: vm(nv, nv, 3, ncap), vt(nv, 3, ncap), eps_o(no), eps_v(nv)
      integer, intent(in) :: trip(3, ncap), amap(4, ncap)
      real(dp) :: e
      integer :: a, b, c, s, ci, bl, nl, f1, f2, f3
      integer(int64) :: base, qn, n2m
      real(dp) :: w1, w2, w3, w4, w5, w6, s_even, s_odd, x, d, sv, eo, epsb, epsc
      real(dp) :: m1bc, m1cb, m2bc, m2cb, m3bc, m3cb, tib, tic, tjb, tjc, tkb, tkc
      real(dp) :: m1ab, m1ac, m1ba, m1ca, m2ab, m2ac, m2ba, m2ca, m3ab, m3ac, m3ba, m3ca, tia, tja, tka

      e = 0.0_dp
      call split4(t, mm, nv - c0 + 1, 1, ci, bl, a, s)
      c = c0 - 1 + ci
      b = c0 - 1 + bl
      if (c > b) return
      if (amap(4, s) == 0) return
      nl = nv - c0 + 1
      n2m = int(nl, int64)*nl*mm
      qn = 9_int64*n2m*ncap
      base = int(s - 1, int64)*9*n2m
      f1 = amap(1, s)
      f2 = amap(2, s)
      f3 = amap(3, s)
      eo = eps_o(trip(1, s)) + eps_o(trip(2, s)) + eps_o(trip(3, s))
      epsb = eps_v(b)
      epsc = eps_v(c)
      m1bc = vm(b, c, 1, s)
      m1cb = vm(c, b, 1, s)
      m2bc = vm(b, c, 2, s)
      m2cb = vm(c, b, 2, s)
      m3bc = vm(b, c, 3, s)
      m3cb = vm(c, b, 3, s)
      tib = vt(b, 1, s)
      tic = vt(c, 1, s)
      tjb = vt(b, 2, s)
      tjc = vt(c, 2, s)
      tkb = vt(b, 3, s)
      tkc = vt(c, 3, s)
      do a = b, nv
         ! the orderings: even (a,b,c), (b,c,a), (c,a,b); odd (a,c,b), (b,a,c), (c,b,a); the kinds are the slabs c sits in
         w1 = w_at(a, b, c, 3, 2, 2, qq, qn, base, n2m, nl, mm, c0, f1, f2, f3)
         w2 = w_at(b, c, a, 2, 3, 1, qq, qn, base, n2m, nl, mm, c0, f1, f2, f3)
         w3 = w_at(c, a, b, 1, 1, 3, qq, qn, base, n2m, nl, mm, c0, f1, f2, f3)
         w4 = w_at(a, c, b, 2, 3, 1, qq, qn, base, n2m, nl, mm, c0, f1, f2, f3)
         w5 = w_at(b, a, c, 3, 2, 2, qq, qn, base, n2m, nl, mm, c0, f1, f2, f3)
         w6 = w_at(c, b, a, 1, 1, 3, qq, qn, base, n2m, nl, mm, c0, f1, f2, f3)
         m1ab = vm(a, b, 1, s)
         m1ac = vm(a, c, 1, s)
         m1ba = vm(b, a, 1, s)
         m1ca = vm(c, a, 1, s)
         m2ab = vm(a, b, 2, s)
         m2ac = vm(a, c, 2, s)
         m2ba = vm(b, a, 2, s)
         m2ca = vm(c, a, 2, s)
         m3ab = vm(a, b, 3, s)
         m3ac = vm(a, c, 3, s)
         m3ba = vm(b, a, 3, s)
         m3ca = vm(c, a, 3, s)
         tia = vt(a, 1, s)
         tja = vt(a, 2, s)
         tka = vt(a, 3, s)
         s_even = w1 + w2 + w3
         s_odd = w4 + w5 + w6
         ! V(p,q,r) = M1(p,q) tk(r) + M2(p,r) tj(q) + M3(q,r) ti(p) at each ordering
         x = (w1 + (m1ab*tkc + m2ac*tjb + m3bc*tia))*(3.0_dp*w1 + s_even - 2.0_dp*s_odd) &
             + (w2 + (m1bc*tka + m2ba*tjc + m3ca*tib))*(3.0_dp*w2 + s_even - 2.0_dp*s_odd) &
             + (w3 + (m1ca*tkb + m2cb*tja + m3ab*tic))*(3.0_dp*w3 + s_even - 2.0_dp*s_odd) &
             + (w4 + (m1ac*tkb + m2ab*tjc + m3cb*tia))*(3.0_dp*w4 + s_odd - 2.0_dp*s_even) &
             + (w5 + (m1ba*tkc + m2bc*tja + m3ac*tib))*(3.0_dp*w5 + s_odd - 2.0_dp*s_even) &
             + (w6 + (m1cb*tka + m2ca*tjb + m3ba*tic))*(3.0_dp*w6 + s_odd - 2.0_dp*s_even)
         sv = 1.0_dp
         if (a == c) then
            sv = 6.0_dp
         else if (a == b .or. b == c) then
            sv = 2.0_dp
         end if
         d = eo - eps_v(a) - epsb - epsc
         e = e + x/(sv*d)
      end do
   end function row_energy_item

end module trc_rccsd_triples_vtile
