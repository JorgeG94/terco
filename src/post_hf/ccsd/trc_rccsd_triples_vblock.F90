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
!     T_(r1,r2,r3)(u,v,w) = sum_K L_r1(Tu,Tv)((u,v), K) B'_Tw(K, w, r3, r2),
!     U_(r1,r2,r3)(u,v,w) = T_(r1,r2,r3)(u,v,w) + T_(r2,r1,r3)(v,u,w),
!     W(p,q,r) = U_ijk(p,q,r) + U_ikj(p,r,q) + U_jki(q,r,p)
! (the ijk header's three frames; the six T of the sum over arrangements sigma(i,j,k) of the virtuals sigma(p,q,r) come in
! three pairs that differ by the exchange of the first two). The occupied orbitals are cut into blocks of bo and the triples
! of blocks I >= J >= K visited in canonical order. U is computed for the three frames of the blocks, beta = (I,J,K), (I,K,J)
! and (J,K,I) (`frame_blocks`: 3, 2 or 1 distinct), and each kind (Tx,Ty,Tz); X, Y, Z are the blocks of beta, r1 in X, r2 in Y
! and r3 in Z. B' is packed (K, w, o3, o2), r3 next to w. Per (beta, kind), both into Q(beta, kind)(xy, z, r3, r2, r1):
!   first term   ONE batched GEMM over r1 in X:  A = L_r1(Tx,Ty), (m_x m_y) x K, stride m_x m_y K;  B = B'_Tz(:, :, Z, Y), the
!                columns (w, r3 in Z, r2 in Y) packed contiguously for the pair of blocks (`bpp`, K x (m_z b_z b_y), shared by the
!                batch: stride 0, ldb = K);  C = Q(:, :, :, :, r1), (m_x m_y) x (m_z b_z b_y), stride m_x m_y m_z b_z b_y;  beta = 0
!   second term  for each r1 in X, ONE batched GEMM over r2 in Y:  A = L2_r2(Tx,Ty)(x,y,K) = L_r2(Ty,Tx)(y,x,K), the swapped
!                slice in the order (x,y) (slots 7..12 of `sl`, one more permuting copy when a slice is staged);  B = B'_Tz at
!                o2 = r1, (w, r3 in Z) contiguous in place, (K) x (m_z b_z), shared;  C = Q(:, :, :, r2, r1), stride m_x m_y m_z
!                b_z;
!                beta = 1
! which `trc_gemm_batch_t` expresses exactly (sb = 0). Launches 1 + bo per (beta, kind) over 3 betas and 6 kinds, 18 (1 + bo) per
! block triple, N = m b^2 and m b, the flops of the six-array form (each T is computed once). The second term cannot take the
! pair-packed columns: (z, r3, r1) at fixed r2 is not one matrix of the layout (z, r3, r2, r1). The T of every ordered triple of
! the arrangement is computed, so the occupied triples i = j and the arrangements of equal blocks need no special case; a canonical
! triple (i >= j >= k) is energised once, and the i = j = k triples only on request (`diagonal_triples`).
!
! THE ENERGY. vtile's V/D/R/s_v algebra (`row_energy_item` there), one `do concurrent` over the flattened (c in C, b in B,
! occupied triple), each item looping a in A with a >= b: its six W are 18 reads of Q (`u_base` places them once per row), the
! energy of the rows is added
! in index order per triple, the triples of a unit go to the host and are put at their canonical positions in the unit's column
! of partial energies E_ijk. The result of a unit is ONE number, e_unit(u) = sum over the unit's occupied triples, in canonical
! order i >= j >= k, of m_o E_ijk (m_o = 6, 3 or 1 as in `rccsd_triples_vtile_canonical`), and E(T) = (sum of e_unit(u) over the
! units in ascending order) / 3. That is the arithmetic of `rccsd_triples_vtile_canonical` with the two sums exchanged (it adds
! the units of a triple first, then the triples): the same value to round-off, NOT the same bits. What never exists unless the
! caller asks is the (triple, unit) matrix: o^3/6 x units doubles (18 GB per rank at o 42, v 1590, m 16). The per-triple
! energies m_o E_ijk / 3 are accumulated over the units on the host as o^3/6 doubles, in the matrix form's own order (so they
! are its bits). The matrix is built only for `opts%unit_matrix` and refused above `opts%matrix_max_bytes`. A tile width that
! gives more than MAX_UNITS units is refused (`rccsd_triples_vblock_min_tile`). E(T) does not depend on bo but through the
! rounding of the GEMMs. The (ov|ov) block V reads is vmu, built from b_ov (not read from ints%ovov).
!
! CACHES. B' and the rows have three slots, KEYED BY TILE: a unit finds the slot that already holds each of its tiles and puts
! each missing tile in a slot whose tile the unit does not need, the lowest tile number first (an empty slot is lowest). A tile
! is therefore staged at most once per contiguous run of units that need it (A = B and the moves of B and C do not restage).
! The slices are keyed by their ordered tile pair in six slots: while A runs over its tiles, (B,C) and (C,B) are built once.
!
! DEVICE MEMORY (`rccsd_triples_vblock_plan_bytes`), in doubles unless noted. o occupied, v virtual, K = v + o, naux auxiliary
! functions, m tile width, bo occupied block (both clipped to the sizes of the problem). Each line says what the array scales
! with at a fixed (m, bo): the tile arrays grow with the system sizes o, v, naux, none with the rank count (each rank holds the
! whole plan; parts only cut the unit list) and none is nv^3:
!     panel            o^2 v m            linear in v, quadratic in o: the t2 columns (f, w in T; pair) of the tile
!     B' pair slots    3 K m bo^2         independent of the system but K: B'_T(K, w, o3 in Z, o2 in Y) of one pair of blocks
!     B' slots         3 K m o^2          linear in v, quadratic in o: B'_T(K, w in T, o3, o2) = [t2(o3,o2,w,f) ; -ooov(o2,m',o3,w)]
!     row slots        3 v m naux         linear in v and naux: the rows (f, y in T) of (vv|P), packed (v m, naux)
!     slices           12 o m^2 K         linear in o and v: L_r(Tx,Ty)(x,y,K) = [(r x|f y) | t2(m',r,y,x)], a slot per ordered
!     pair, and the
!                                         same slices with x and y exchanged (the second term of U)
!     slice GEMM out   o v m^2            linear in o and v: (r x | f y) before it is permuted into a slice
!     b_ov rows        3 o m naux         linear in o and naux: b_ov(r, x in A, B, C; P), for the (ov|ov) block of the unit
!     vmu              9 o^2 m^2          quadratic in o: ovov(r, p, s, q) for p and q in the roles of the unit
!     Q                18 bo^3 m^3        independent of the system: U_kind(x,y,z; r1,r2,r3) of three arrangements and six kinds
!     energy rows      m^2 bo^3 + bo^3    independent of the system: the energy of each (c, b, occupied triple) row and triple
!     tables           4 (3 bo^3 + 128) bytes: the occupied triples of the block triple (int32) and the small control table
!     staged ooov      o^3 m (store route only)  cubic in o: ooov(:, :, :, w in the tile) of the host copy
! Host side, not on the device: the unit vector (units doubles), the occupied-triple energies (o^3/6 doubles, two of them) and
! the unit list (12 bytes per unit).
!
! HOST MEMORY. Every device scratch array has a host twin (`enter data create` needs a host array) that is ALLOCATED but not
! touched unless the route moves data through it; an untouched allocation is virtual memory only. Written or read on the host:
!   all routes  the control table, the triple table, the triple energies (a few kB)
!   host rows   the row slots: 3 v m naux doubles (the three tiles' sections, `update device` of each)
!   store route the panel (o^2 v m) and the staged ooov rows (o^3 m)
! The device-only arrays (B' slots, slices, slice GEMM output, b_ov rows, vmu, Q, energy rows) are never read or written on the
! host and are not initialised there. `rccsd_triples_vblock_host_touched` gives both numbers and `stats%bytes_host_touched` what
! the run touched. At o 42, v 1590, naux 3328 (GB of 10^9 bytes):
!                          allocated   touched: device rows   host rows   host rows and store
!     m 48, bo 8           35.6        0                      6.1         7.2
!     m 16, bo 4            5.5        0                      2.0         2.4
! (the control tables, a few kB, are added to each).
!
! ROUTES. Where the inputs of a unit come from is chosen by the state of the integrals and the call, not by the numbers:
!   rows of (vv|P)   the mapped b_vv on the device; or, when b_vv is off the device (a private host array) or the node's (vv|P)
!                    window is open, a host gather of the tile's rows (`rccsd_vvtile_gather`, `rccsd_vvstore_gather`) into the
!                    slot's section of `rows` and `update device` of exactly that section
!   t2 and ooov      the device t2 and ooov, exact for ANY t2; or, with an open amplitude store (`rccsd_triples_vblock_compute`'s
!                    `store`), the tile's panel read from the store with `rccsd_t2store_get_panel_pairs` and the ooov rows of the
!                    tile copied from the HOST ooov, both sent to the device by `update device`. The store holds block(w + nv
!                    (f-f0), pair) = t2(o3,o2,w,f) for f in the tile, the tile on the LAST virtual index; B' needs the tile on
!                    the THIRD, t2(o3,o2,w in tile,f), which the store has only strided (v^2 o^2 doubles to read per tile). By
!                    t2(i,j,a,b) = t2(j,i,b,a) it is the stored block of the swapped pair, a plain copy, but only for pair-
!                    symmetric amplitudes: for others the copy is E(T)[P t2], off by 1e-1 Eh in a random test with no error. So
!                    the store route REFUSES unless `opts%t2_symmetric` says the amplitudes have the symmetry (the driver sets
!                    it after its own test of the host t2, `t2_pair_symmetric`, or, when the amplitudes are the ranks' slabs, of
!                    the filled store (`rccsd_t2store_pair_gap`), which every rank agrees on before the store is used; a
!                    converged closed-shell CCSD t2 has it to round-off). The ooov rows of the tile come from the host ooov when
!                    it is whole, else (the slab route holds only its own columns of it) from ONE GEMM of b_oo with the tile's
!                    rows of b_ov on the device, o^3 m naux flops per staging and nothing sent (`ts%oov_gemm`)
! A store-fed run reads none of amps%t2, ints%ooov, ints%ovov on the device; vmu comes from b_ov. It checks only what its route
! reads on the device (`amps%t2_check`, `ints%oo_check`, `ints%vv_check`). amps%t1, ints%b_ov, ints%eps_o and ints%eps_v are read
! on the device in every route (b_oo too, for the GEMM route of the ooov rows) and are ASSUMED MAPPED: no public state
! records it, so only their allocation, shapes and (host) finiteness are checked.
!
! PARTS. `parts`/`part` in the options run the contiguous range of units `rccsd_triples_vblock_deal` gives that part; the unit
! vector is zero elsewhere, so the sum of the parts' vectors is the one-part vector and E(T) of the sum, in canonical order, the
! one-part E(T). A part may have no units (more parts than units): it runs nothing and returns zeros. The tile and slice keys are
! reset at the start of every run, so a scratch reused for another range trusts nothing it cached.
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
   public :: rccsd_triples_vblock_min_tile, rccsd_triples_vblock_unit_refusal, rccsd_triples_vblock_matrix_refusal
   public :: rccsd_triples_vblock_host_touched, rccsd_triples_vblock_canonical, rccsd_triples_vblock_probe
   public :: rccsd_triples_vblock_plan_widths, rccsd_triples_vblock_plan_score, rccsd_triples_vblock_budget
   public :: rccsd_triples_vblock_plan_budget, rccsd_triples_vblock_plan_floor, rccsd_triples_vblock_min_plan_bytes
   public :: rccsd_triples_vblock_units_of, rccsd_triples_vblock_rows_resident
   public :: trc_rccsd_triples_vblock_probe_t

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
   integer, parameter :: CTL_NR = 72         !! ctl(73): the distinct tiles of the unit, the roles of vmu
   integer(int64), parameter :: INT32_MAX = 2147483647_int64
   integer(int64), parameter :: MAX_UNITS = 16777216_int64  !! most units a run accepts: the unit list and vector cost 20 bytes each
   integer(int64), parameter :: PLAN_RESERVE = 2147483648_int64  !! the least device memory left free when the plan is sized from it
   real(dp), parameter :: PROGRESS_SECONDS = 30.0_dp
   !! part 1 logs its progress through its units no more often than this: the routine is otherwise silent from its plan to
   !! its summary, minutes to hours
   real(dp), parameter :: PLAN_FREE_FRACTION = 0.8_dp  !! share of the free device memory the plan may take
   integer(int64), parameter :: DEFAULT_BUDGET = 17179869184_int64  !! plan bytes when the free memory is unknown (the host)
   integer(int64), parameter :: UNKNOWN_DEVICE_BUDGET = 2147483648_int64
   !! plan bytes when a DEVICE build cannot say how much memory is free: small, because the plan is mapped and a plan the
   !! device cannot hold is a crash, not a refusal
   integer, parameter :: PLAN_MIN_TILE = 8
   !! the planner never picks a tile narrower than this (or nv when nv is smaller): at 2.5 GiB free it gave (8, 12) with 4,495
   !! units and at 2.0 GiB (1, 1) with 2 million units, runs that never finish
   integer, parameter :: UNITS_PER_RANK = 8
   !! the planner wants at least this many units per rank where a tile of the floor width allows it: the deal is balanced to
   !! the mean plus one unit, so 20 units over 8 ranks (2.5 each) is a bound of 40% off
   integer, parameter :: SCORE_M_CAP = 64  !! tile widths above this add no modelled rate
   integer, parameter :: SCORE_B_CAP = 8
   !! occupied blocks above this add no modelled rate: 8 is the widest block measured; halving Q (U) lets 12 and 16 fit, but a
   !! rate for them is a guess, so the planner takes the smaller block of equal score until the probe says otherwise
   integer, parameter :: NBLOCK_CHOICES = 7
   integer, parameter :: BLOCK_CHOICES(NBLOCK_CHOICES) = [1, 2, 4, 6, 8, 12, 16]  !! the occupied block widths the planner tries
   integer(int64), parameter :: MATRIX_MAX_BYTES = 268435456_int64  !! default bound of the (triple, unit) matrix, 2^28 bytes

   type :: trc_rccsd_triples_vblock_options_t
      !! Plain values only. Not trc_rccsd_triples_dev_options_t: it has no occupied block
      integer :: virtual_tile = 0   !! virtuals per tile, m; 0 takes min(nv, 16) (the driver plans its own)
      integer :: occ_block = 0      !! occupied orbitals per block, bo; 0 takes min(no, 4) (the driver plans its own)
      logical :: diagonal_triples = .false.  !! also compute the i = j = k triples (round-off zeros), tests
      integer(int64) :: budget_bytes = 0     !! bytes the scratch may take; 0 takes whatever the device has free
      logical :: verbose = .false.  !! the summary: tiles, blocks, scratch, seconds and flops by stage
      logical :: progress = .false.
      !! the plan line and the progress lines, from the lowest-numbered part that has a unit (a long run is otherwise silent from
      !! its plan to its end: minutes to hours); off for the many one-part calls of the tests
      logical :: store_fed = .false.  !! the t2 panels come from an open amplitude store (an argument of the run), not the device t2
      logical :: t2_symmetric = .false.
      !! t2(i,j,a,b) = t2(j,i,b,a) holds. The store route copies the stored panel of the swapped pair, which is B' only for
      !! symmetric amplitudes, so it refuses unless this is true (the driver passes it after its own test of the amplitudes,
      !! `t2_pair_symmetric`); the resident
      !! route is exact either way
      logical :: unit_matrix = .false.  !! also build `out%unit_matrix`, the (triple, unit) matrix (small problems, tests)
      integer(int64) :: matrix_max_bytes = MATRIX_MAX_BYTES  !! the matrix is refused above this many bytes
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
      integer(int64) :: bytes_host_touched = 0  !! bytes of the host twins of the scratch the run wrote or read (HOST MEMORY)
      integer(int64) :: stagings = 0     !! tiles staged (B' and rows) by the run
      real(dp) :: seconds_feed = 0.0_dp  !! host gathers and `update device`, apart from the compute stages
      logical :: rows_host = .false.  !! the rows came from the host (private unmapped b_vv or the node's window)
      logical :: store_fed = .false.  !! the t2 panels came from the store
   end type trc_rccsd_triples_vblock_stats_t

   type :: trc_rccsd_triples_vblock_out_t
      !! What `rccsd_triples_vblock_compute` and `_run_scratch` hand back besides E(T)
      real(dp) :: e_t = 0.0_dp                  !! E(T) of the unit energies of the part
      type(trc_rccsd_triples_vblock_stats_t) :: stats
      real(dp), allocatable :: triple_energies(:)   !! m_o E_ijk / 3 in the order i >= j >= k, k fastest
      real(dp), allocatable :: unit_energies(:)
      !! e_unit(u) of every canonical unit: the sum of m_o E_ijk over the occupied triples of the unit (module header, THE ENERGY);
      !! zero outside the part. E(T) = `rccsd_triples_vblock_canonical` of it
      real(dp), allocatable :: unit_matrix(:, :)
      !! only when asked (`opts%unit_matrix`): the (triple, unit) matrix of the partial E_ijk, before m_o and the 1/3, zeros
      !! outside the part
   end type trc_rccsd_triples_vblock_out_t

   type :: trc_rccsd_triples_vblock_probe_t
      !! What `rccsd_triples_vblock_probe` measured: one block triple of the largest kind
      integer :: m = 0, bo = 0   !! the tile width and block the probe ran (clipped to nv/3 and no/3)
      integer :: ngemm = 0       !! batched products issued back to back per block triple: 18 (1 + bo) (3 frames, 6 kinds)
      real(dp) :: flops_products = 0.0_dp   !! GEMM flops of those products
      integer(int64) :: cells = 0  !! (a, b, c, occupied triple) entries the energy kernel evaluates: m^3 bo^3
      real(dp), allocatable :: seconds_products(:), seconds_energy(:)  !! device seconds of each repeat
      character(len=200) :: refusal = ""  !! why nothing ran, blank when it did
   end type trc_rccsd_triples_vblock_probe_t

   type :: unit_sums_t
      !! What `run_units` sums: per unit, per occupied triple over the units, and the matrix when asked
      real(dp), allocatable :: unit(:)       !! e_unit(u)
      real(dp), allocatable :: triple(:)     !! the sum over the units of the partial E_ijk of each canonical triple
      real(dp), allocatable :: matrix(:, :)  !! the (triple, unit) matrix of the partial E_ijk, only with `ts%matrix`
   end type unit_sums_t

   type :: unit_plan_t
      !! What a unit shares between its block triples: the tiles (A, B, C), their roles and the slice slots of their pairs
      integer :: unit(3) = 0        !! the tiles A, B, C
      integer :: nr = 0             !! distinct tiles of the unit
      integer :: role_tile(3) = 0   !! the tile of each role
      integer :: tile_roles(3) = 0  !! the role of A, B, C
      integer :: slice_of(3, 3) = 0  !! the slice slot of the ordered pair of roles
      integer :: slot_of(3) = 0      !! the B' and row slot holding the tile of each role
   end type unit_plan_t

   type :: trc_rccsd_triples_vblock_scratch_t
      !! The device arrays of one vblock (T) and the plan they were sized for, see the module header
      type(error_t) :: status   !! set by `init`: a refusal leaves its message here and the type empty
      integer :: no = 0
      integer :: nv = 0
      integer :: naux = 0
      integer :: stamp = 0      !! `ints%stamp` of the integrals `init` planned for
      integer :: nparts = 1, which = 1  !! the units are dealt to this many parts; this scratch runs `which` (1-based)
      integer :: mtile = 0      !! virtuals per tile, m
      integer :: obl = 0        !! occupied orbitals per block, bo
      integer :: ntiles = 0     !! tiles, ceiling(nv / m)
      integer :: u_first = 1    !! the first and last canonical unit of this part (`select_part`); an empty part has last < first
      integer :: u_last = 0
      logical :: fed = .false.  !! the t2 panels and the ooov rows come from the host (store route): `oov` exists
      logical :: oov_gemm = .false.
      !! store route without a whole host ooov (the slab route's own columns, or none): the rows of a tile are one GEMM of
      !! b_oo with the tile's rows of b_ov on the device, not a copy of the host array
      logical :: rows_host = .false.  !! the row slots are filled from the host (set by each run from the state of the integrals)
      integer(int64) :: bytes_store = 0, bytes_rows = 0, bytes_sent = 0  !! staged bytes of the last run
      integer(int64) :: stagings = 0  !! tiles staged in the last run
      integer(int64) :: host_touched = 0  !! bytes of the host twins the last run wrote or read
      integer(int64) :: panel_touched = 0, oov_touched = 0  !! bytes of the panel and of the staged ooov the host wrote, last run
      integer(int64) :: rows_touched(3) = 0  !! bytes of each row slot the host wrote, last run
      logical :: matrix = .false.  !! the run builds the (triple, unit) matrix (`opts%unit_matrix`)
      logical :: t2_symmetric = .false.  !! the amplitudes are pair-symmetric (`opts%t2_symmetric`): the store route may run
      real(dp) :: seconds_feed = 0.0_dp  !! host gathers and `update device`, last run
      integer(int64) :: nblock_triples = 0  !! block triples with work, summed over the units of the last run
      logical :: diagonal = .false.
      logical :: verbose = .false.  !! log the summary after a run (set by the caller of `run_scratch`)
      logical :: progress = .false.  !! log the plan and the progress of this part when it is the `lead` (`opts%progress`)
      integer :: lead = 1       !! the lowest-numbered part with a unit: the one that logs (part 1 may be empty)
      integer(int64) :: units_all = 0, units_max = 0  !! units of the whole run and of its largest part (`select_part`)
      integer(int64) :: bytes = 0  !! device bytes of the arrays below
      integer :: bp_tile(3) = 0    !! the tile each B' slot (and row slot) holds, 0 none
      integer :: rows_tile(3) = 0
      integer :: sl_key(2, SLICE_SLOTS) = 0  !! the (Tx, Ty) of each slice slot, 0 none
      real(dp) :: seconds_pack = 0.0_dp, seconds_slice = 0.0_dp, seconds_vmu = 0.0_dp, seconds_gemm = 0.0_dp
      real(dp) :: seconds_energy = 0.0_dp  !! device seconds by stage, last run
      real(dp) :: flops_slice = 0.0_dp, flops_vmu = 0.0_dp, flops_gemm = 0.0_dp  !! counted GEMM flops, last run
      real(dp), allocatable :: oov(:)    !! store route: ooov(:, :, :, w in the tile) of the host copy, (no^3, m)
      real(dp), allocatable :: panel(:)  !! the t2 columns of a tile, (nv m, no^2): panel(f + nv (w - w0), o2 + no (o3 - 1))
      real(dp), allocatable :: bp(:)     !! 3 slots of B'_T(K, w, o3, o2), K = nv + no
      real(dp), allocatable :: bpp(:)    !! 3 slots of B'_T(K, w, o3 in Z, o2 in Y) of one pair of blocks (Y, Z), K m bo^2 each
      real(dp), allocatable :: rows(:)   !! 3 slots of the rows (f, y in T) of (vv|P), packed (nv m_T, naux)
      real(dp), allocatable :: sl(:)
      !! 12 slots: 1..6 the slices L_r(Tx,Ty), (m_x m_y, K, no), and 7..12 the same numbers with the two tile indices exchanged,
      !! slot 6 + s = L_r(Tx,Ty)(x,y,K) stored at (y + m_y (x-1)): the slice of the swapped term of U
      real(dp), allocatable :: stg(:)    !! the slice GEMM's output (no m_x, nv m_y)
      real(dp), allocatable :: bv(:)     !! b_ov(r, p in the three tiles; P), (no 3m, naux)
      real(dp), allocatable :: vmu(:)
      !! ovov(r, p, s, q), p, q in the roles' tiles: vmu(p' + vd (r-1), q' + vd (s-1)), vd = nroles m, up to (3 m no)^2
      real(dp), allocatable :: q(:)      !! U of the block triple: 3 arrangements x 6 kinds x (m^3 bo^3)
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
      bytes = 8_int64*(o*o*v*mm + 3_int64*k*mm*o*o + 3_int64*k*mm*b*b + 3_int64*v*mm*x + 12_int64*o*mm*mm*k + o*v*mm*mm + &
                       3_int64*o*mm*x + 9_int64*o*o*mm*mm + 18_int64*b*b*b*mm*mm*mm + mm*mm*b*b*b + b*b*b) + &
              4_int64*(3_int64*b*b*b + CONTROL_INTS)
      if (present(fed)) then
         if (fed) bytes = bytes + 8_int64*o*o*o*mm
      end if
   end function rccsd_triples_vblock_plan_bytes

   pure function rccsd_triples_vblock_host_touched(no, nv, naux, m, bo, fed, rows_host, oov_host) result(touched)
      !! The bytes of the host twins of the scratch (module header, HOST MEMORY) a run of the route writes or reads: the
      !! control tables, plus the three row slots with `rows_host`, plus the panel and the staged ooov rows with `fed` (store
      !! route). Every twin is allocated whether touched or not (`rccsd_triples_vblock_plan_bytes`). m and bo are clipped
      integer, intent(in) :: no, nv, naux, m, bo
      logical, intent(in) :: fed, rows_host
      logical, intent(in), optional :: oov_host  !! the staged ooov rows are filled on the host (default true); false: by GEMM
      integer(int64) :: touched

      integer(int64) :: o, v, x, mm, b
      logical :: staged

      o = no
      v = nv
      x = naux
      mm = min(m, nv)
      b = min(bo, no)
      touched = 4_int64*(3_int64*b*b*b + CONTROL_INTS) + 8_int64*b*b*b
      if (rows_host) touched = touched + 8_int64*3_int64*v*mm*x
      if (fed) touched = touched + 8_int64*o*o*v*mm
      if (fed) then
         staged = .true.
         if (present(oov_host)) staged = oov_host
         if (staged) touched = touched + 8_int64*o*o*o*mm
      end if
   end function rccsd_triples_vblock_host_touched

   pure function rccsd_triples_vblock_budget(free_bytes) result(budget)
      !! The bytes a plan may take of `free_bytes` of free device memory: PLAN_FREE_FRACTION of it, but at least PLAN_RESERVE
      !! stays free. Unknown free memory (<= 0, the host) gives a fixed 16 GiB
      integer(int64), intent(in) :: free_bytes
      integer(int64) :: budget

      if (free_bytes > 0) then
         budget = max(min(int(PLAN_FREE_FRACTION*real(free_bytes, dp), int64), free_bytes - PLAN_RESERVE), 0_int64)
      else
         budget = DEFAULT_BUDGET
      end if
   end function rccsd_triples_vblock_budget

   pure function rccsd_triples_vblock_plan_budget(requested, free_bytes) result(budget)
      !! The bytes the plan of one rank may take: `requested` (the user's budget, 0 for none) never above what
      !! `rccsd_triples_vblock_budget` allows of the free memory, so a request beyond the device is planned for the device
      !! rather than refused at the mapping. Unknown free memory (<= 0): the requested bytes, else a small conservative budget on a
      !! device build (the plan is mapped; 16 GiB there is a crash on a 16 GiB card) or 16 GiB on the host build
      integer(int64), intent(in) :: requested, free_bytes
      integer(int64) :: budget

      if (free_bytes > 0) then
         budget = rccsd_triples_vblock_budget(free_bytes)
         if (requested > 0) budget = min(requested, budget)
      else
#ifdef TRC_DEVICE
         budget = UNKNOWN_DEVICE_BUDGET
         if (requested > 0) budget = requested
#else
         budget = DEFAULT_BUDGET
         if (requested > 0) budget = requested
#endif
      end if
   end function rccsd_triples_vblock_plan_budget

   pure function rccsd_triples_vblock_rows_resident(no, nv, naux, fed, requested, free_bytes) result(resident)
      !! The rows of (vv|P) are read from b_vv on the device: it is not mapped yet and, mapped, would leave room for the
      !! smallest plan the planner accepts (`rccsd_triples_vblock_min_plan_bytes` against the budget of the free memory that
      !! remains, `rccsd_triples_vblock_plan_budget`, `requested` the user's budget). Otherwise the rows come from the host
      !! (a gather and an `update device` per tile). Unknown free memory (zero or less) is false: nothing is known to fit
      integer, intent(in) :: no, nv, naux
      logical, intent(in) :: fed
      integer(int64), intent(in) :: requested, free_bytes
      logical :: resident

      integer(int64) :: vv_bytes

      resident = .false.
      if (free_bytes <= 0) return
      vv_bytes = 8_int64*nv*nv*naux
      if (vv_bytes >= free_bytes) return
      resident = rccsd_triples_vblock_min_plan_bytes(no, nv, naux, fed) <= &
                 rccsd_triples_vblock_plan_budget(requested, free_bytes - vv_bytes)
   end function rccsd_triples_vblock_rows_resident

   pure function rccsd_triples_vblock_plan_score(m, bo, nv) result(score)
      !! The modelled rate of a (tile, block) pair, a relative number. The block triple's products are batched GEMMs with
      !! M = m^2, N = m bo (m bo^2 for the first term of U) and bo matrices, so the rate grows with the tile and the block
      !! alike. Measured on a V100 (o 42, v 1590, naux 3328; 7.1 TFLOP/s for a large square DGEMM): (m, bo) = (16, 4) 0.74
      !! TFLOP/s, (24, 4) 2.47, (32, 4) 3.08, (32, 8) 5.97. m^2 bo is monotone in all four and is what the planner maximises,
      !! each factor capped where the rate saturates (the caps are a guess above the measured widths). The tile is the MEAN
      !! width nv / tiles, not m: a short last tile does the work of a narrow one (56 x 4 + 4 at nv 228: 49% of the launches
      !! did 5.2% of the flops), so the balanced tiling of the same number of tiles scores higher
      integer, intent(in) :: m, bo, nv
      integer(int64) :: score

      real(dp) :: width

      width = real(nv, dp)/real(rccsd_triples_vblock_tile_count(nv, max(m, 1)), dp)
      score = nint(1000.0_dp*min(width, real(SCORE_M_CAP, dp))**2, int64)*min(bo, SCORE_B_CAP)
   end function rccsd_triples_vblock_plan_score

   pure function rccsd_triples_vblock_plan_floor(nv) result(m)
      !! The narrowest tile the planner picks by itself: the narrowest BALANCED width (the last tile at least half a tile, or
      !! one tile) of PLAN_MIN_TILE or more, or nv when that is smaller, and never below `rccsd_triples_vblock_min_tile` (the
      !! unit-count bound): 8 at nv 228 (28 tiles of 8 and one of 4), 10 at nv 19 (8 and 9 would leave a last tile of 3 and 1)
      integer, intent(in) :: nv
      integer :: m

      integer :: nt, last

      m = 0
      if (nv < 1) return
      m = max(min(PLAN_MIN_TILE, nv), min(rccsd_triples_vblock_min_tile(nv), nv))
      do while (m < nv)
         nt = rccsd_triples_vblock_tile_count(nv, m)
         last = nv - (nt - 1)*m
         if (nt == 1 .or. 2*last >= m) exit
         m = m + 1
      end do
   end function rccsd_triples_vblock_plan_floor

   pure function rccsd_triples_vblock_min_plan_bytes(no, nv, naux, fed) result(bytes)
      !! The device bytes of the smallest plan the planner accepts: the floor tile and blocks of one occupied orbital
      integer, intent(in) :: no, nv, naux
      logical, intent(in) :: fed
      integer(int64) :: bytes

      bytes = rccsd_triples_vblock_plan_bytes(no, nv, naux, rccsd_triples_vblock_plan_floor(nv), 1, fed)
   end function rccsd_triples_vblock_min_plan_bytes

   pure subroutine rccsd_triples_vblock_plan_widths(no, nv, naux, budget, fed, m, bo, nranks)
      !! The tile width m and occupied block bo of the largest modelled rate (`rccsd_triples_vblock_plan_score`, ties to the
      !! narrower tile, then the smaller block: the same rate for less memory and more units) whose plan bytes
      !! (`rccsd_triples_vblock_plan_bytes`, `fed` for the store route) fit `budget`
      !! (`rccsd_triples_vblock_plan_budget`). m runs over every width from the floor (`rccsd_triples_vblock_plan_floor`) to
      !! nv whose last tile is at least half a tile (balanced: 4 tiles of 57 at nv 228, not 56 x 4 + 4); bo over 1, 2, 4, 6, 8,
      !! 12, 16 clipped to no. With `nranks` > 1 the choice must give at least UNITS_PER_RANK units per rank when any fitting
      !! candidate does (a narrower balanced tile over fewer units); when none does, the most units. On entry an m or bo
      !! above 0 is forced (clipped to nv, no) and only the other is searched, with no floor or balance. Nothing fitting
      !! gives m = bo = 0: the caller refuses (`rccsd_triples_vblock_min_plan_bytes` is what it needs)
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(in) :: budget
      logical, intent(in) :: fed
      integer, intent(inout) :: m, bo
      integer, intent(in), optional :: nranks

      integer(int64) :: best_sc, sc, units, want, best_units, k1, bk1
      integer :: cm, cb, mlo, ib, m_forced, bo_forced, nt, last, bm, bb
      logical :: found, better

      if (nv < 1 .or. no < 1) then
         m = 0
         bo = 0
         return
      end if
      m_forced = min(max(m, 0), nv)
      bo_forced = min(max(bo, 0), no)
      mlo = rccsd_triples_vblock_plan_floor(nv)
      want = 0
      if (present(nranks)) then
         if (nranks > 1) want = int(UNITS_PER_RANK, int64)*nranks
      end if
      found = .false.
      bm = 0
      bb = 0
      bk1 = -1
      best_sc = -1
      best_units = -1
      do cm = merge(m_forced, mlo, m_forced > 0), merge(m_forced, nv, m_forced > 0)
         if (m_forced == 0) then
            nt = rccsd_triples_vblock_tile_count(nv, cm)
            last = nv - (nt - 1)*cm
            if (nt > 1 .and. 2*last < cm) cycle
         end if
         units = rccsd_triples_vblock_units_of(nv, cm)
         do ib = 1, size(BLOCK_CHOICES)
            cb = min(BLOCK_CHOICES(ib), no)
            if (bo_forced > 0) cb = bo_forced
            if (rccsd_triples_vblock_plan_bytes(no, nv, naux, cm, cb, fed) <= budget) then
               sc = rccsd_triples_vblock_plan_score(cm, cb, nv)
               k1 = merge(1_int64, 0_int64, units >= want)
               ! lexicographic: enough units, then (when too few) the most units, then the rate, then the narrower tile and block
               better = .not. found
               if (found) then
                  if (k1 /= bk1) then
                     better = k1 > bk1
                  else if (k1 == 0 .and. units /= best_units) then
                     better = units > best_units
                  else if (sc /= best_sc) then
                     better = sc > best_sc
                  else if (cm /= bm) then
                     better = cm < bm
                  else
                     better = cb < bb
                  end if
               end if
               if (better) then
                  found = .true.
                  bk1 = k1
                  best_units = units
                  best_sc = sc
                  bm = cm
                  bb = cb
               end if
            end if
            if (bo_forced > 0) exit
         end do
      end do
      m = bm
      bo = bb
   end subroutine rccsd_triples_vblock_plan_widths

   pure function rccsd_triples_vblock_units_of(nv, m) result(n)
      !! The number of units of tiles of width m over nv virtuals
      integer, intent(in) :: nv, m
      integer(int64) :: n, nt

      nt = rccsd_triples_vblock_tile_count(nv, m)
      n = nt*(nt + 1)*(nt + 2)/6
   end function rccsd_triples_vblock_units_of

   pure function rccsd_triples_vblock_min_tile(nv) result(m)
      !! The smallest tile width whose unit count is accepted (at most MAX_UNITS = 2^24 units)
      integer, intent(in) :: nv
      integer :: m

      m = 1
      do while (m < nv)
         if (rccsd_triples_vblock_units_of(nv, m) <= MAX_UNITS) exit
         m = m + 1
      end do
   end function rccsd_triples_vblock_min_tile

   pure function rccsd_triples_vblock_unit_refusal(nv, m) result(why)
      !! Empty when tiles of width m over nv virtuals give an acceptable number of units, else the reason, naming the smallest
      !! width that is accepted
      integer, intent(in) :: nv, m
      character(len=:), allocatable :: why

      why = ""
      if (rccsd_triples_vblock_units_of(nv, m) > MAX_UNITS) then
         why = "tiles of "//to_string(m)//" virtuals over "//to_string(nv)//" give "// &
               to_string(rccsd_triples_vblock_units_of(nv, m))//" units (at most "//to_string(MAX_UNITS)// &
               "): the smallest tile width accepted at "//to_string(nv)//" virtuals is "// &
               to_string(rccsd_triples_vblock_min_tile(nv))
      end if
   end function rccsd_triples_vblock_unit_refusal

   pure function rccsd_triples_vblock_matrix_refusal(no, nv, m, max_bytes) result(why)
      !! Empty when the (triple, unit) matrix of o (o + 1) (o + 2) / 6 triples and the units of tiles of width m fits in
      !! `max_bytes`, else the reason
      integer, intent(in) :: no, nv, m
      integer(int64), intent(in) :: max_bytes
      character(len=:), allocatable :: why

      integer(int64) :: bytes, ntotal

      why = ""
      ntotal = int(no, int64)*(no + 1)*(no + 2)/6
      bytes = 8_int64*ntotal*rccsd_triples_vblock_units_of(nv, m)
      if (bytes > max_bytes .or. bytes < 0) then
         why = "the (triple, unit) matrix of "//to_string(ntotal)//" triples and "// &
               to_string(rccsd_triples_vblock_units_of(nv, m))//" units would take "//to_string(bytes)// &
               " bytes (limit "//to_string(max_bytes)//"): ask for the unit vector and the triple energies instead, or raise "// &
               "matrix_max_bytes for a small problem"
      end if
   end function rccsd_triples_vblock_matrix_refusal

   pure function rccsd_triples_vblock_canonical(unit_energies) result(e_t)
      !! E(T) of the unit vector: the units added in ascending order, then the 1/3 (module header, THE ENERGY)
      real(dp), intent(in) :: unit_energies(:)
      real(dp) :: e_t

      integer(int64) :: u

      e_t = 0.0_dp
      do u = 1, size(unit_energies, kind=int64)
         e_t = e_t + unit_energies(u)
      end do
      e_t = e_t/3.0_dp
   end function rccsd_triples_vblock_canonical

   pure function occupied_weight(i, j, k) result(mo)
      !! The multiplicity of the canonical occupied triple i >= j >= k: 6, 3 when two are equal, 1 when all three are
      !! (`rccsd_triples_vtile_canonical`)
      integer, intent(in) :: i, j, k
      real(dp) :: mo

      mo = 6.0_dp
      if (i == k) then
         mo = 1.0_dp
      else if (i == j .or. j == k) then
         mo = 3.0_dp
      end if
   end function occupied_weight

   function rccsd_triples_vblock_scratch_bytes(ts) result(bytes)
      !! The bytes of the arrays a scratch holds, summed from their sizes: what `init` planned, to compare with the plan
      type(trc_rccsd_triples_vblock_scratch_t), intent(in) :: ts
      integer(int64) :: bytes

      bytes = 0
      if (allocated(ts%panel)) bytes = bytes + 8_int64*size(ts%panel, kind=int64)
      if (allocated(ts%oov)) bytes = bytes + 8_int64*size(ts%oov, kind=int64)
      if (allocated(ts%bp)) bytes = bytes + 8_int64*size(ts%bp, kind=int64)
      if (allocated(ts%bpp)) bytes = bytes + 8_int64*size(ts%bpp, kind=int64)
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

   ! ---------------------------------------------------------------------
   ! the scratch
   ! ---------------------------------------------------------------------
   subroutine scratch_init(this, ints, opts)
      !! Sizes the arrays for (m, bo) and maps them; a refusal is in `this%status` and leaves the type empty
      class(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_options_t), intent(in) :: opts

      integer(int64) :: o, v, x, k, mm, b
      integer :: m, bo, ierr
      character(len=:), allocatable :: why
      logical :: gemm

      call this%release()
      call this%status%clear()
      gemm = opts%store_fed .and. .not. ooov_whole(ints)
      if (ints%stamp == 0 .or. .not. allocated(ints%b_ov) .or. .not. ints%has_vv() .or. &
          .not. (gemm .or. ooov_whole(ints)) .or. (gemm .and. .not. allocated(ints%b_oo)) .or. &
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
      if (opts%store_fed .and. .not. opts%t2_symmetric) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the store route reads the stored panel of the "// &
                              "swapped occupied pair, which is exact only for t2(i,j,a,b) = t2(j,i,b,a): set t2_symmetric when "// &
                              "the amplitudes have it, else use the device t2")
         return
      end if
      m = min(merge(opts%virtual_tile, 16, opts%virtual_tile > 0), ints%nv)
      bo = min(merge(opts%occ_block, 4, opts%occ_block > 0), ints%no)
      why = rccsd_triples_vblock_unit_refusal(ints%nv, m)
      if (len(why) > 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: "//why)
         return
      end if
      if (opts%unit_matrix) then
         why = rccsd_triples_vblock_matrix_refusal(ints%no, ints%nv, m, opts%matrix_max_bytes)
         if (len(why) > 0) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: "//why)
            return
         end if
      end if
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
      this%oov_gemm = gemm
      this%t2_symmetric = opts%t2_symmetric
      this%matrix = opts%unit_matrix
      this%nparts = opts%parts
      this%which = opts%part
      this%progress = opts%progress
      call this%select_part(opts%parts, opts%part)
      ierr = 0
      if (this%fed) allocate (this%oov(o*o*o*mm), stat=ierr)
      if (ierr == 0) allocate (this%panel(o*o*v*mm), stat=ierr)
      if (ierr == 0) allocate (this%bp(3_int64*k*mm*o*o), stat=ierr)
      if (ierr == 0) allocate (this%bpp(3_int64*k*mm*b*b), stat=ierr)
      if (ierr == 0) allocate (this%rows(3_int64*v*mm*x), stat=ierr)
      if (ierr == 0) allocate (this%sl(12_int64*o*mm*mm*k), stat=ierr)
      if (ierr == 0) allocate (this%stg(o*v*mm*mm), stat=ierr)
      if (ierr == 0) allocate (this%bv(3_int64*o*mm*x), stat=ierr)
      if (ierr == 0) allocate (this%vmu(9_int64*o*o*mm*mm), stat=ierr)
      if (ierr == 0) allocate (this%q(18_int64*b*b*b*mm*mm*mm), stat=ierr)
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
      !$acc enter data create(this%panel, this%bp, this%bpp, this%rows, this%sl, this%stg, this%bv, this%vmu, this%q, this%part, &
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
         !$acc exit data delete(this%panel, this%bp, this%bpp, this%rows, this%sl, this%stg, this%bv, this%vmu, this%q, this%part, &
         !$acc                  this%etri, this%trip, this%ctl)
         if (this%fed) then
            !$acc exit data delete(this%oov)
         end if
      end if
      if (allocated(this%oov)) deallocate (this%oov)
      if (allocated(this%panel)) deallocate (this%panel)
      if (allocated(this%bp)) deallocate (this%bp)
      if (allocated(this%bpp)) deallocate (this%bpp)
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
      this%lead = 1
      this%units_all = 0
      this%units_max = 0
      this%progress = .false.
      this%fed = .false.
      this%oov_gemm = .false.
      this%t2_symmetric = .false.
      this%matrix = .false.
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
      integer :: q

      call rccsd_triples_vblock_deal(this%nv, this%mtile, parts, first, last, load)
      this%u_first = first(part)
      this%u_last = last(part)
      this%lead = 1
      do q = parts, 1, -1
         if (last(q) >= first(q)) this%lead = q
      end do
      this%units_all = rccsd_triples_vblock_units_of(this%nv, this%mtile)
      this%units_max = maxval(last - first + 1)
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

      !$acc update self(ts%panel, ts%bp, ts%bpp, ts%rows, ts%sl, ts%stg, ts%bv, ts%vmu, ts%q, ts%part, ts%etri)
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
         ts%stagings = ts%stagings + 1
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
      !! of `bprime_item`: the store's block(x + nv (t-1), o3 + no (o2-1)) = t2(o3,o2,x,w0+t-1) read at pair (o2,o3) is
      !! panel(f, t, o2, o3) = t2(o2,o3,f,w) = t2(o3,o2,w,f) only by t2(i,j,a,b) = t2(j,i,b,a): `init` refused the run unless
      !! `t2_symmetric` says the amplitudes have it), and `ts%oov(1:no^3 m_T)` = ooov(:, :, :, w in the tile) of the HOST copy, each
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
      !$acc update device(ts%panel(1:n))
      ts%panel_touched = max(ts%panel_touched, 8_int64*n)
      ts%bytes_store = ts%bytes_store + 8_int64*n
      if (ts%oov_gemm) then
         ! no whole ooov on the host (the slab route keeps only its own columns): ooov(ij, k, w) = sum_P b_oo(ij, P) b_ov(k + no
         ! (w-1), P), the rows of the tile contiguous in b_ov, one GEMM on the device into the staging array: o^3 m naux
         ! flops and nothing to send
         call la%gemm("N", "T", ts%no*ts%no, ts%no*mx, ts%naux, 1.0_dp, ints%b_oo, ts%no*ts%no, &
                      ints%b_ov(1 + ts%no*(w0 - 1), 1), ts%no*ts%nv, 0.0_dp, ts%oov, ts%no*ts%no)
         ts%flops_slice = ts%flops_slice + 2.0_dp*ts%no*ts%no*ts%no*mx*ts%naux
         ts%bytes_sent = ts%bytes_sent + 8_int64*n
      else
         call copy_ooov_tile(ts%no, ts%nv, mx, w0, ints%ooov, ts%oov)
         !$acc update device(ts%oov(1:n3))
         ts%oov_touched = max(ts%oov_touched, 8_int64*n3)
         ts%bytes_sent = ts%bytes_sent + 8_int64*(n + n3)
      end if
      call lap(la, clock, ts%seconds_feed)
   end subroutine feed_tile

   pure function ooov_whole(ints) result(whole)
      !! The whole (ij|ka) is held on the host (o o o v): not the slab route's own columns
      type(trc_rccsd_ints_t), intent(in) :: ints
      logical :: whole

      whole = allocated(ints%ooov) .and. .not. ints%ooov_own
   end function ooov_whole

   subroutine copy_ooov_tile(no, nv, mx, w0, ooov, oov)
      !! oov(:, w) = ooov(:, :, :, w0 + w - 1) for w = 1..mx, on the host: the virtual index is the slowest, so it is one run
      integer, intent(in) :: no, nv, mx, w0
      real(dp), intent(in) :: ooov(no*no*no, nv)
      real(dp), intent(inout) :: oov(no*no*no, *)

      oov(:, 1:mx) = ooov(:, w0:w0 + mx - 1)
   end subroutine copy_ooov_tile

   subroutine rccsd_triples_vblock_pack_bprime(ints, ts, slot, tile)
      !! B'_T(K, w, o3, o2) of slot `slot` from `ts%panel` (the tile's t2 columns for every pair) and ooov:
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
         ts%rows_touched(slot) = max(ts%rows_touched(slot), 8_int64*n)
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
                             size(ts%stg, kind=int64), ts%stg, size(ts%bp, kind=int64), ts%bp, size(ts%sl, kind=int64), ts%sl)
      call kernel_swap_slice(no, nv, mx, my, int(sl_slot - 1, int64)*no*m*m*kd, int(SLICE_SLOTS + sl_slot - 1, int64)*no*m*m*kd, &
                             size(ts%sl, kind=int64), ts%sl)
      call lap(la, clock, ts%seconds_slice)
      ts%flops_slice = ts%flops_slice + 2.0_dp*no*mx*nv*my*naux
      ts%sl_key(:, sl_slot) = [tile_x, tile_y]
   end subroutine rccsd_triples_vblock_stage_slice

   subroutine rccsd_triples_vblock_stage_vmu(ints, ts, la, tiles, nroles)
      !! vmu(p' + vd (r-1), q' + vd (s-1)) = ovov(r, p, s, q), vd = nroles m, = sum_P b_ov(r,p;P) b_ov(s,q;P) for p, q in the
      !! tiles of the
      !! first `nroles` roles (default 3) of a unit (p' = the position of p in the roles' tiles of m positions each: a short
      !! tile leaves zeros), as one GEMM of the gathered rows b_ov(r, p; P) with itself: ijk's `fed_vm`, without the whole
      !! (ov|ov) block on the device. The virtual is the fastest index of both the rows and the columns, so that the lanes of the
      !! energy kernel (c fastest) read consecutive rows; the matrix is (nroles m no) square, `ctl(CTL_NR + 1)` tells the kernel
      !! its vd (a unit with two distinct tiles has two roles, with one has one)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: tiles(3)
      integer, intent(in), optional :: nroles

      type(timer_type) :: clock
      integer :: j, nr, n3

      nr = 3
      if (present(nroles)) nr = nroles
      do j = 1, 3
         ts%ctl(CTL_X0 + j) = rccsd_triples_vblock_tile_first(ts%mtile, tiles(j))
         ts%ctl(CTL_SZ + j) = rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, tiles(j))
      end do
      !$acc update device(ts%ctl(1:CONTROL_INTS))
      call la%sync()
      call clock%start()
      n3 = nr*ts%no*ts%mtile
      call kernel_gather_bv(ts%no, ts%nv, ts%naux, ts%mtile, nr, ints%b_ov, ts%ctl, ts%bv)
      call la%gemm("N", "T", n3, n3, ts%naux, 1.0_dp, ts%bv, n3, ts%bv, n3, 0.0_dp, ts%vmu, n3)
      call lap(la, clock, ts%seconds_vmu)
      ts%flops_vmu = ts%flops_vmu + 2.0_dp*n3*n3*ts%naux
   end subroutine rccsd_triples_vblock_stage_vmu

   ! ---------------------------------------------------------------------
   ! the kernels. Each takes its arrays as explicit-shape dummies of the FULL extent of the
   ! mapped actual (not of the section it reads) and runs one `do concurrent` over ONE
   ! flattened index, whose body calls an item routine of this module and assigns one array
   ! element. No `x%name` appears in any.
   ! ---------------------------------------------------------------------
   subroutine kernel_panel_from_t2(no, nv, mtile, w0, mx, t2, panel)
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

   subroutine kernel_perm_slice(no, nv, mx, my, x0, boff, soff, nstg, stg, nbp, bp, nsl, sl)
      !! The slice of one (Tx, Ty): the integral columns from the GEMM output `stg` (all of the mapped `ts%stg`, `nstg`
      !! doubles, of which the first no mx nv my are read), the t2 columns from B'_Ty, whose slot starts at element boff + 1
      !! of `bp`; written from element soff + 1 of `sl`
      integer, intent(in) :: no, nv, mx, my, x0
      integer(int64), intent(in) :: boff, soff, nstg, nbp, nsl
      real(dp), intent(in) :: stg(nstg)
      real(dp), intent(in) :: bp(nbp)
      real(dp), intent(inout) :: sl(nsl)
      integer(int64) :: t, n

      n = int(mx, int64)*my*(nv + no)*no
      do concurrent(t=1:n)
         sl(soff + t) = slice_item(TRC_DC_INDEX(t), no, nv, mx, my, x0, boff, stg, bp)
      end do
   end subroutine kernel_perm_slice

   subroutine kernel_pack_pair(no, kd, mz, bz, by, oz, oy, off, nbp, bp, nbpp, bpp, boff)
      !! B'_Tz(K, w, r3 in Z, r2 in Y) of the pair of blocks (Y, Z) into `bpp` from element boff + 1, from the slot of B' that
      !! starts at element off + 1 of `bp`: the columns (w, r3, r2) contiguous, so that one product has N = m_z b_z b_y
      integer, intent(in) :: no, kd, mz, bz, by, oz, oy
      integer(int64), intent(in) :: off, nbp, nbpp, boff
      real(dp), intent(in) :: bp(nbp)
      real(dp), intent(inout) :: bpp(nbpp)
      integer(int64) :: t, n

      n = int(kd, int64)*mz*bz*by
      do concurrent(t=1:n)
         bpp(boff + t) = pair_item(TRC_DC_INDEX(t), no, kd, mz, bz, by, oz, oy, off, bp)
      end do
   end subroutine kernel_pack_pair

   subroutine kernel_swap_slice(no, nv, mx, my, soff, poff, nsl, sl)
      !! The swapped copy of the slice of one (Tx, Ty): slot `soff` is read and slot `poff` written, both offsets into `sl`
      integer, intent(in) :: no, nv, mx, my
      integer(int64), intent(in) :: soff, poff, nsl
      real(dp), intent(inout) :: sl(nsl)
      integer(int64) :: t, n

      n = int(mx, int64)*my*(nv + no)*no
      do concurrent(t=1:n)
         sl(poff + t) = swap_item(TRC_DC_INDEX(t), no, nv, mx, my, soff, sl)
      end do
   end subroutine kernel_swap_slice

   subroutine kernel_gather_bv(no, nv, naux, mtile, nroles, b_ov, ctl, bv)
      !! bv(p' + nroles m (r-1), P) = b_ov(r + no (x-1), P) for the virtual x at position p' of the first `nroles` tiles, 0 past a
      !! short tile: packed (nroles m no, naux), the first no nroles m naux doubles of `bv`
      integer, intent(in) :: no, nv, naux, mtile, nroles
      real(dp), intent(in) :: b_ov(int(no, int64)*nv*naux)
      integer, intent(in) :: ctl(CONTROL_INTS)
      real(dp), intent(out) :: bv(3_int64*no*mtile*naux)
      integer(int64) :: t, n

      n = int(nroles, int64)*no*mtile*naux
      do concurrent(t=1:n)
         bv(t) = bv_item(TRC_DC_INDEX(t), no, nv, mtile, nroles, b_ov, ctl)
      end do
   end subroutine kernel_gather_bv

   ! ---------------------------------------------------------------------
   ! the item routines: pure, `routine seq`, explicit-shape or assumed-size dummies, scalars
   ! only. A flat 1-based index t is the position in the array that is written, first index
   ! fastest. A call in a `do concurrent` body passes the loop index through the TRC_DC_INDEX
   ! macro (inc/trc_dc_index.inc).
   ! ---------------------------------------------------------------------
   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! The same routine as trc_rccsd_triples_vtile's private `split4`, which cannot be used from here:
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
      !! B'(r, wl, o3, o2), position t of (nv + no, mx, no, no): the panel for r <= nv, else -ooov(o2, r-nv, o3, w), w the
      !! virtual number ow0 + wl - 1 of the ooov array read
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, mx, ow0
      real(dp), intent(in) :: panel(int(no, int64)*no*nv*mx)
      real(dp), intent(in) :: ooov(*)
      real(dp) :: v
      integer :: r, wl, o2, o3

      call split4(t, nv + no, mx, no, r, wl, o3, o2)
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
      !! the t2 column t2(m', r, y, x) = B'_Ty(x, yl, m', r), the row x of the slot of Ty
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
         v = bp(boff + (x0 - 1 + xl) + int(kd, int64)*((yl - 1) + int(my, int64)*((kc - nv - 1) + o64*(r - 1))))
      end if
   end function slice_item

   pure function pair_item(t, no, kd, mz, bz, by, oz, oy, off, bp) result(v)
      !! B'(K, w, r3, r2), position t of (K, m_z, b_z, b_y): the element of the slot at o3 = oz + r3 - 1, o2 = oy + r2 - 1
      !$acc routine seq
      integer(int64), intent(in) :: t, off
      integer, intent(in) :: no, kd, mz, bz, by, oz, oy
      real(dp), intent(in) :: bp(*)
      real(dp) :: v
      integer :: r, w, r3, r2

      call split4(t, kd, mz, bz, r, w, r3, r2)
      v = bp(off + r + int(kd, int64)*((w - 1) + int(mz, int64)*((oz + r3 - 2) + int(no, int64)*(oy + r2 - 2))))
   end function pair_item

   pure function swap_item(t, no, nv, mx, my, soff, sl) result(v)
      !! P(y + m_y (x-1), K, r), position t of (m_y m_x, nv + no, no): L_r(Tx,Ty)(x, y, K), the slice stored at (x + m_x (y-1)).
      !! The second term of U reads it as the slice of the exchanged pair, in the order its output is written
      !$acc routine seq
      integer(int64), intent(in) :: t, soff
      integer, intent(in) :: no, nv, mx, my
      real(dp), intent(in) :: sl(*)
      real(dp) :: v
      integer :: yx, kc, r, unused, xl, yl

      call split4(t, mx*my, nv + no, no, yx, kc, r, unused)
      yl = mod(yx - 1, my) + 1
      xl = (yx - 1)/my + 1
      v = sl(soff + (xl + mx*(yl - 1)) + int(mx, int64)*my*((kc - 1) + int(nv + no, int64)*(r - 1)))
   end function swap_item

   pure function bv_item(t, no, nv, mtile, nroles, b_ov, ctl) result(v)
      !! bv(p' + nroles m (r-1), P), position t of (nroles m no, naux): the b_ov row of the virtual at position p' of the tiles,
      !! the virtual fastest
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, mtile, nroles
      real(dp), intent(in) :: b_ov(*)
      integer, intent(in) :: ctl(CONTROL_INTS)
      real(dp) :: v
      integer :: r, up, p, role, xl

      call split4(t, nroles*mtile, no, 1, up, r, xl, p)
      role = (up - 1)/mtile + 1
      xl = mod(up - 1, mtile) + 1
      if (xl > ctl(CTL_SZ + role)) then
         v = 0.0_dp
      else
         v = b_ov(r + int(no, int64)*(ctl(CTL_X0 + role) + xl - 2) + int(no, int64)*nv*(p - 1))
      end if
   end function bv_item

   ! ---------------------------------------------------------------------
   ! the entry points
   ! ---------------------------------------------------------------------
   subroutine rccsd_triples_vblock_run(ints, amps, e_t, status, opts, stats, triple_energies, unit_energies)
      !! E(T) in Hartree on the device from the DEVICE copies of `ints` and `amps`: `rccsd_triples_vblock_compute` without a
      !! store, and the outputs as separate arguments
      !!
      !! `triple_energies`, when present, is allocated to no (no + 1) (no + 2) / 6 in the order of the occupied
      !! triples i >= j >= k (k fastest): each entry is m_o E_ijk / 3 and E(T) is their sum in that order, as ijk's, to round-off.
      !! `unit_energies`, when present, is the vector of the units' e_unit(u) = sum_triples m_o E_ijk (module header, THE ENERGY);
      !! E(T) is `rccsd_triples_vblock_canonical` of it. The (triple, unit) matrix (`opts%unit_matrix`, a small problem only) is
      !! in `out%unit_matrix` of `rccsd_triples_vblock_compute`
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: e_t
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_vblock_options_t), intent(in), optional :: opts
      type(trc_rccsd_triples_vblock_stats_t), intent(out), optional :: stats
      real(dp), intent(out), allocatable, optional :: triple_energies(:)
      real(dp), intent(out), allocatable, optional :: unit_energies(:)

      type(trc_rccsd_triples_vblock_out_t) :: out
      type(trc_rccsd_triples_vblock_options_t) :: o

      if (present(opts)) o = opts
      call rccsd_triples_vblock_compute(ints, amps, e_t, status, o, out)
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
      !! rows come from the host and none of `amps%t2`, `ints%ooov`, `ints%ovov` is read on the device; `opts%t2_symmetric`
      !! must then be true. Whether the rows of (vv|P) come from the host follows the integrals: the node's window is open, or
      !! b_vv is off the device
      !!
      !! Refused, with `e_t` = 0 and the reason in `status`: empty integrals, amplitudes missing or of another size than the
      !! integrals, a budget or device memory that does not hold the plan, a GEMM dimension above 2^31-1, more units than
      !! `rccsd_triples_vblock_min_tile` allows, a (triple, unit) matrix above its bound, a store route without
      !! `t2_symmetric`, a store that is not open or of other sizes, and a result that is NaN or infinite. A part returns the
      !! energies of its own units in `out%unit_energies` (zeros elsewhere) and E(T) of that vector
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
      if (allocated(to%unit_matrix)) deallocate (to%unit_matrix)
      if (allocated(from%triple_energies)) call move_alloc(from%triple_energies, to%triple_energies)
      if (allocated(from%unit_energies)) call move_alloc(from%unit_energies, to%unit_energies)
      if (allocated(from%unit_matrix)) call move_alloc(from%unit_matrix, to%unit_matrix)
   end subroutine move_out

   subroutine rccsd_triples_vblock_run_scratch(ints, amps, ts, la, e_t, status, out, store)
      !! One run of the part `ts` was initialised for (`ts%select_part`) on a scratch that may have run before: the staged tile
      !! and slice keys are reset at the start of the range, so nothing cached by an earlier run is trusted. `e_t` is E(T) of
      !! the unit vector of the part, summed in canonical order (the sum of the parts' vectors gives the one-part E(T))
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(out) :: e_t
      type(error_t), intent(inout) :: status
      type(trc_rccsd_triples_vblock_out_t), intent(inout) :: out
      type(trc_rccsd_t2store_t), intent(in), optional :: store

      type(timer_type) :: clock
      type(unit_sums_t) :: sums
      integer(int64) :: n_small

      e_t = 0.0_dp
      out%stats = trc_rccsd_triples_vblock_stats_t()
      call clock%start()
      call ts%status%clear()
      ts%rows_host = rows_from_host(ints)
      if (.not. device_inputs_ok(ints, amps, ts, status, store)) return
      if ((ts%progress .or. ts%verbose) .and. ts%which == ts%lead) call log_plan(ts)
      call run_units(ints, amps, ts, la, sums, status, store)
      call la%sync()
      if (.not. status%has_error() .and. ts%status%has_error()) call status%set(ERROR_VALIDATION, ts%status%get_message())
      if (.not. status%has_error()) then
         e_t = rccsd_triples_vblock_canonical(sums%unit)
         call triple_energies_of(ts%no, sums%triple, out%triple_energies)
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
      out%stats%stagings = ts%stagings
      n_small = 4_int64*(size(ts%trip, kind=int64) + size(ts%ctl, kind=int64)) + 8_int64*size(ts%etri, kind=int64)
      ts%host_touched = n_small + sum(ts%rows_touched) + ts%panel_touched + ts%oov_touched
      out%stats%bytes_host_touched = ts%host_touched
      if (ts%verbose .and. .not. status%has_error()) call log_summary(ts, e_t, out%stats%seconds)
      if (allocated(sums%unit)) call move_alloc(sums%unit, out%unit_energies)
      if (allocated(sums%matrix)) call move_alloc(sums%matrix, out%unit_matrix)
   end subroutine rccsd_triples_vblock_run_scratch

   subroutine triple_energies_of(no, e_tri, triple_energies)
      !! m_o E_ijk / 3 of every canonical occupied triple from the sums of the partial energies over the units, as
      !! `rccsd_triples_vtile_canonical` forms them
      integer, intent(in) :: no
      real(dp), intent(in) :: e_tri(:)
      real(dp), allocatable, intent(out) :: triple_energies(:)

      integer(int64) :: n
      integer :: i, j, k

      allocate (triple_energies(size(e_tri)))
      n = 0
      do i = 1, no
         do j = 1, i
            do k = 1, j
               n = n + 1
               triple_energies(n) = occupied_weight(i, j, k)*e_tri(n)/3.0_dp
            end do
         end do
      end do
   end subroutine triple_energies_of

   function device_inputs_ok(ints, amps, ts, status, store) result(ok)
      !! The device arrays the route reads are present, and the other inputs are usable: b_vv unless the rows come from the host,
      !! t2 and the ooov block unless the store feeds; the store open and of the sizes of the scratch. Else false, `status` set.
      !! NOT checked, because no public state records it: that amps%t1, ints%b_ov, ints%eps_o and ints%eps_v are mapped (they
      !! are the integrals' and amplitudes' own `enter data`, read on the device in every route); only their allocation,
      !! shapes and host finiteness are
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(in) :: ts
      type(error_t), intent(inout) :: status
      type(trc_rccsd_t2store_t), intent(in), optional :: store
      logical :: ok
      character(len=:), allocatable :: why
      logical :: t2ok
      character(len=256) :: t2why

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
         if (.not. ts%t2_symmetric) then
            call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the store route needs t2_symmetric (pair-symmetric "// &
                            "amplitudes): the scratch was not initialised with it")
            return
         end if
      else
         call amps%t2_check(t2ok, t2why)
         if (.not. t2ok) then
            call status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: "//trim(t2why))
            return
         end if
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

   subroutine run_units(ints, amps, ts, la, sums, status, store)
      !! The units of the part in canonical order: stage its tiles, slices and vmu, then every block triple. The unit's column
      !! of partial energies (one per canonical occupied triple, `col`) is weighted and summed in canonical triple order into
      !! sums%unit(u), added into sums%triple (the sum over units of each triple) and, only when asked, stored as the matrix
      !! column u.
      !! Zero for the units of other parts
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      type(unit_sums_t), intent(out) :: sums
      type(error_t), intent(inout) :: status
      type(trc_rccsd_t2store_t), intent(in), optional :: store

      integer, allocatable :: units(:, :)
      real(dp), allocatable :: col(:)
      integer :: u, nu, nblocks, ib, jb, kb
      type(unit_plan_t) :: plan
      integer(int64) :: ntotal
      type(timer_type) :: run_clock
      real(dp) :: last_log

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
      ts%stagings = 0
      ts%panel_touched = 0
      ts%oov_touched = 0
      ts%rows_touched = 0
      ts%nblock_triples = 0
      ! the start of the range: no tile or slice staged by an earlier run is trusted
      ts%bp_tile = 0
      ts%rows_tile = 0
      ts%sl_key = 0
      call rccsd_triples_vblock_units(ts%nv, ts%mtile, units)
      nu = size(units, 2)
      ntotal = int(ts%no, int64)*(ts%no + 1)*(ts%no + 2)/6
      allocate (sums%unit(nu), sums%triple(ntotal), col(ntotal))
      sums%unit = 0.0_dp
      sums%triple = 0.0_dp
      if (ts%matrix) then
         allocate (sums%matrix(ntotal, nu))
         sums%matrix = 0.0_dp
      end if
      nblocks = (ts%no + ts%obl - 1)/ts%obl
      call run_clock%start()
      last_log = 0.0_dp
      do u = ts%u_first, min(ts%u_last, nu)
         call stage_unit(ints, amps, ts, la, units(:, u), plan, store)
         if (ts%status%has_error()) return
         col = 0.0_dp
         do ib = 1, nblocks
            do jb = 1, ib
               do kb = 1, jb
                  call run_block_triple(amps, ints, ts, la, plan, [ib, jb, kb], col)
               end do
            end do
         end do
         sums%unit(u) = weighted_sum(ts%no, col)
         sums%triple = sums%triple + col
         if (ts%matrix) sums%matrix(:, u) = col
         if ((ts%progress .or. ts%verbose) .and. ts%which == ts%lead .and. u < min(ts%u_last, nu)) then
            if (run_clock%get_elapsed_time() - last_log >= PROGRESS_SECONDS) then
               last_log = run_clock%get_elapsed_time()
               call global_logger%info("  rccsd (T) vblock: unit "//to_string(u - ts%u_first + 1)//" of "// &
                                       to_string(min(ts%u_last, nu) - ts%u_first + 1)//" of part "// &
                                       to_string(ts%which)//" done, "//to_string(last_log, "f0.0")//" s")
            end if
         end if
      end do
   end subroutine run_units

   pure function weighted_sum(no, col) result(e)
      !! sum over the canonical triples i >= j >= k, in order, of m_o col(n): the unit's e_unit
      integer, intent(in) :: no
      real(dp), intent(in) :: col(:)
      real(dp) :: e

      integer(int64) :: n
      integer :: i, j, k

      e = 0.0_dp
      n = 0
      do i = 1, no
         do j = 1, i
            do k = 1, j
               n = n + 1
               e = e + occupied_weight(i, j, k)*col(n)
            end do
         end do
      end do
   end function weighted_sum

   subroutine plan_unit(unit, ctl, plan, pairs, npair)
      !! What a unit shares between its block triples, apart from the caches. The tiles of the unit (A, B, C) get ROLES in the
      !! order of first appearance (equal tiles share one); every kind gets its slot of Q for the roles of its three tiles
      !! (`ctl`, host side); `pairs(:, 1:npair)` are the distinct ordered tile pairs the kinds need slices of
      integer, intent(in) :: unit(3)
      integer, intent(inout) :: ctl(CONTROL_INTS)
      type(unit_plan_t), intent(out) :: plan
      integer, intent(out) :: pairs(2, MAX_KINDS)
      integer, intent(out) :: npair

      integer :: nk, j, k, s, rx, ry, nr
      integer :: kinds(3, MAX_KINDS), role_tile(3)
      logical :: have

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
      call rccsd_triples_vblock_kinds(unit, nk, kinds)
      ctl(CTL_KID + 1:CTL_KID + 27) = 0
      npair = 0
      pairs = 0
      do k = 1, nk
         rx = role_of(kinds(1, k), role_tile, nr)
         ry = role_of(kinds(2, k), role_tile, nr)
         ctl(CTL_KID + 1 + (rx - 1) + 3*(ry - 1) + 9*(role_of(kinds(3, k), role_tile, nr) - 1)) = k
         have = .false.
         do s = 1, npair
            if (all(pairs(:, s) == [kinds(1, k), kinds(2, k)])) have = .true.
         end do
         if (.not. have) then
            npair = npair + 1
            pairs(:, npair) = [kinds(1, k), kinds(2, k)]
         end if
      end do
      ctl(CTL_ROLE + 1:CTL_ROLE + 3) = plan%tile_roles
      ctl(CTL_NR + 1) = nr
   end subroutine plan_unit

   subroutine stage_unit(ints, amps, ts, la, unit, plan, store)
      !! What a unit needs on the device. B' and the rows have three slots KEYED BY TILE: a role whose tile a slot holds uses
      !! that slot; a missing tile goes into a slot whose tile this unit does not need, the one holding the lowest tile number
      !! (an empty slot is tile 0), so every tile is staged at most once per contiguous run of units that need it. Then vmu of
      !! the roles' tiles, and the slices of the ordered tile pairs, found in the slice cache or built.
      !! `plan%slot_of(role)` is the slot of a role, `plan%slice_of(rx, ry)` the slice slot of the pair of roles
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: unit(3)
      type(unit_plan_t), intent(out) :: plan
      type(trc_rccsd_t2store_t), intent(in), optional :: store

      integer :: j, k, s, best, npair, slot, nr
      integer :: pairs(2, MAX_KINDS)
      logical :: used(3)
      logical :: needed

      call plan_unit(unit, ts%ctl, plan, pairs, npair)
      nr = plan%nr
      used = .false.
      plan%slot_of = 0
      do j = 1, nr
         do s = 1, 3
            if (ts%bp_tile(s) == plan%role_tile(j) .and. .not. used(s)) then
               plan%slot_of(j) = s
               used(s) = .true.
               exit
            end if
         end do
      end do
      do j = 1, nr
         if (plan%slot_of(j) /= 0) cycle
         best = 0
         do s = 1, 3
            if (used(s)) cycle
            needed = .false.
            do k = 1, nr
               if (ts%bp_tile(s) == plan%role_tile(k)) needed = .true.
            end do
            if (needed) cycle
            if (best == 0) then
               best = s
            else if (ts%bp_tile(s) < ts%bp_tile(best)) then
               best = s
            end if
         end do
         plan%slot_of(j) = best
         used(best) = .true.
         call rccsd_triples_vblock_stage_tile(ints, amps, ts, la, best, plan%role_tile(j), store)
         if (ts%status%has_error()) return
      end do
      ! a slot that held a needed tile with stale rows (only a failed stage leaves that) is brought up to date here
      do j = 1, nr
         call rccsd_triples_vblock_stage_tile(ints, amps, ts, la, plan%slot_of(j), plan%role_tile(j), store)
         if (ts%status%has_error()) return
      end do
      call rccsd_triples_vblock_stage_vmu(ints, ts, la, plan%role_tile, nr)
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
                                                  plan%slot_of(role_of(pairs(2, k), plan%role_tile, nr)))
         end if
         plan%slice_of(role_of(pairs(1, k), plan%role_tile, nr), role_of(pairs(2, k), plan%role_tile, nr)) = slot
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

   pure subroutine frame_blocks(blocks, nbeta, betas)
      !! The arrangements (X, Y, Z) of the blocks (I, J, K) that U is computed for: the three frames of the energy,
      !! (I,J,K), (I,K,J) and (J,K,I), the arrangement of the occupied orbitals (i,j,k), (i,k,j), (j,k,i), a repeat dropped
      !! (nbeta = 3, 2 when two blocks are equal, 1 when all are). The other three arrangements are the first two blocks
      !! exchanged and are the second term of the U of these
      integer, intent(in) :: blocks(3)
      integer, intent(out) :: nbeta
      integer, intent(out) :: betas(3, MAX_KINDS)

      integer, parameter :: FRAME(3, 3) = reshape([1, 2, 3, 1, 3, 2, 2, 3, 1], [3, 3])
      integer :: s, j
      logical :: seen

      nbeta = 0
      betas = 0
      do s = 1, 3
         seen = .false.
         do j = 1, nbeta
            if (all(betas(:, j) == blocks(FRAME(:, s)))) seen = .true.
         end do
         if (.not. seen) then
            nbeta = nbeta + 1
            betas(:, nbeta) = blocks(FRAME(:, s))
         end if
      end do
   end subroutine frame_blocks

   subroutine block_tables(no, bo, blocks, ctl, nbeta, betas, nbr)
      !! The tables of a block triple I >= J >= K of occupied blocks, written to the host control table `ctl`: block roles in
      !! the order of first appearance and the first orbital and size of each role's block, and the slot of Q of every
      !! arrangement of the blocks that U is computed for (`frame_blocks`) by the roles of its three blocks. `betas` are the
      !! arrangements, `nbr` the distinct blocks
      integer, intent(in) :: no, bo
      integer, intent(in) :: blocks(3)
      integer, intent(inout) :: ctl(CONTROL_INTS)
      integer, intent(out) :: nbeta, nbr
      integer, intent(out) :: betas(3, MAX_KINDS)

      integer :: jj, k, s
      integer :: broles(3), b0(3), bsz(3)

      b0 = 0
      bsz = 0
      nbr = 0
      do jj = 1, 3
         broles(jj) = 0
         do k = 1, nbr
            if (b0(k) == (blocks(jj) - 1)*bo + 1) broles(jj) = k
         end do
         if (broles(jj) == 0) then
            nbr = nbr + 1
            b0(nbr) = (blocks(jj) - 1)*bo + 1
            bsz(nbr) = min(bo, no - b0(nbr) + 1)
            broles(jj) = nbr
         end if
      end do
      call frame_blocks(blocks, nbeta, betas)
      ctl(CTL_BID + 1:CTL_BID + 27) = 0
      do s = 1, nbeta
         ctl(CTL_BID + 1 + (block_role(betas(1, s), blocks, broles) - 1) + 3*(block_role(betas(2, s), blocks, broles) - 1) + &
             9*(block_role(betas(3, s), blocks, broles) - 1)) = s
      end do
      ctl(CTL_B0 + 1:CTL_B0 + 3) = 0
      ctl(CTL_BS + 1:CTL_BS + 3) = 0
      ctl(CTL_B0 + 1:CTL_B0 + nbr) = b0(1:nbr)
      ctl(CTL_BS + 1:CTL_BS + nbr) = bsz(1:nbr)
      ctl(CTL_BROLE + 1:CTL_BROLE + 3) = broles
   end subroutine block_tables

   subroutine run_block_triple(amps, ints, ts, la, plan, blocks, col)
      !! The block triple I >= J >= K of occupied orbitals of one unit: the products T of every arrangement of the blocks and
      !! every kind (batched over the first orbital), then the energy of the canonical occupied triples in it, put into `col`
      !! at their canonical positions
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      type(unit_plan_t), intent(in) :: plan
      integer, intent(in) :: blocks(3)
      real(dp), intent(inout) :: col(:)

      type(timer_type) :: clock
      integer :: no, bo, nbeta, nk, ntri, i, j, k, s, nrow, nbr
      integer :: betas(3, MAX_KINDS), kinds(3, MAX_KINDS)
      integer(int64), allocatable :: cidx(:)

      no = ts%no
      bo = ts%obl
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
      call block_tables(no, bo, blocks, ts%ctl, nbeta, betas, nbr)
      call rccsd_triples_vblock_kinds(plan%unit, nk, kinds)
      !$acc update device(ts%ctl(1:CONTROL_INTS))
      !$acc update device(ts%trip(1:3, 1:ntri))
      call la%sync()
      call clock%start()
      call block_products(ts, la, plan, nbeta, betas, nk, kinds)
      call lap(la, clock, ts%seconds_gemm)
      call block_energy(no, ts%nv, ts, amps%t1, ints%eps_o, ints%eps_v, nrow, ntri)
      call lap(la, clock, ts%seconds_energy)
      !$acc update self(ts%etri(1:ntri))
      do s = 1, ntri
         col(cidx(s)) = ts%etri(s)
      end do
   end subroutine run_block_triple

   subroutine block_energy(no, nv, ts, t1, eps_o, eps_v, nrow, ntri)
      !! The energy of the `ntri` occupied triples of the staged block triple: the rows (`kernel_energy_rows`), then the rows
      !! of each triple added in index order (`kernel_energy_sum`), into `ts%etri` on the device. t1, eps_o and eps_v are the
      !! mapped arrays of the amplitudes and integrals
      integer, intent(in) :: no, nv, nrow, ntri
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      real(dp), intent(in) :: t1(no, nv), eps_o(no), eps_v(nv)

      call kernel_energy_rows(no, nv, ts%mtile, int(ts%mtile, int64)**3*ts%obl*ts%obl*ts%obl, nrow, ntri, ts%q, &
                              size(ts%q, kind=int64), ts%vmu, size(ts%vmu, kind=int64), t1, eps_o, eps_v, ts%trip, &
                              size(ts%trip, 2), ts%ctl, ts%part, size(ts%part, kind=int64))
      call kernel_energy_sum(nrow, ntri, ts%part, size(ts%part, kind=int64), ts%etri, size(ts%etri, kind=int64))
   end subroutine block_energy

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
      !! Q(beta, kind)(xy, z, r3, r2, r1) = U_(r1,r2,r3)(x,y,z) = T_(r1,r2,r3)(x,y,z) + T_(r2,r1,r3)(y,x,z), the six T of the
      !! energy folded into three U: for every frame beta = (X, Y, Z) of the blocks (`frame_blocks`) and every kind
      !! (Tx, Ty, Tz), with T_(r1,r2,r3)(x,y,z) = sum_K L_r1(Tx,Ty)(xy, K) B'_Tz(K, z, r3, r2):
      !!   first term, ONE strided batched GEMM over r1 in X: A = the slices of r1 ((m_x m_y) x K, stride m_x m_y K), B = the
      !!   columns (z, r3 in Z, r2 in Y) of B'_Tz packed for the pair of blocks (`kernel_pack_pair`, (K) x (m_z b_z b_y),
      !!   shared by the batch: stride 0), C = Q(:, :, :, :, r1) ((m_x m_y) x (m_z b_z b_y), stride m_x m_y m_z b_z b_y), beta = 0
      !!   second term, for every r1 in X, ONE batched GEMM over r2 in Y: A = the swapped slices L_r2(Ty,Tx)(y,x) stored in the
      !!   order (x,y) (slots 7..12 of `sl`), B = the columns (z, r3 in Z) of B'_Tz at o2 = r1 (in place), C = Q(:, :, :, r2, r1)
      !!   (stride m_x m_y m_z b_z), beta = 1
      !! 1 + bo GEMMs per (frame, kind) instead of the 2 bo of a layout with N = m b both ways: the second term cannot take the
      !! pair-packed columns, its columns (z, r3, r1) would not be one matrix of the layout (z, r3, r2, r1). 18 reads of Q per
      !! (a,b,c) entry and occupied triple instead of 36
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      type(unit_plan_t), intent(in) :: plan
      integer, intent(in) :: nbeta, nk
      integer, intent(in) :: betas(3, MAX_KINDS), kinds(3, MAX_KINDS)

      type(trc_gemm_batch_t) :: g1, g2
      integer :: no, nv, m, bo, kd, ib, ik, r, mx, my, mz, bx, by, bz, ox, oy, oz, rx, ry, rz, nr
      integer(int64) :: qcap, a_off, b_off, c_off, slab
      logical :: packed(3)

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
         packed = .false.
         do ik = 1, nk
            mx = rccsd_triples_vblock_tile_size(nv, m, kinds(1, ik))
            my = rccsd_triples_vblock_tile_size(nv, m, kinds(2, ik))
            mz = rccsd_triples_vblock_tile_size(nv, m, kinds(3, ik))
            rx = role_of(kinds(1, ik), plan%role_tile, nr)
            ry = role_of(kinds(2, ik), plan%role_tile, nr)
            rz = plan%slot_of(role_of(kinds(3, ik), plan%role_tile, nr))
            slab = int(mx*my, int64)*mz*bz
            if (.not. packed(rz)) then
               call kernel_pack_pair(no, kd, mz, bz, by, oz, oy, int(rz - 1, int64)*kd*m*no*no, size(ts%bp, kind=int64), ts%bp, &
                                     size(ts%bpp, kind=int64), ts%bpp, int(rz - 1, int64)*kd*m*bo*bo)
               packed(rz) = .true.
            end if
            c_off = (int(ib - 1, int64)*MAX_KINDS + (ik - 1))*qcap
            a_off = int(plan%slice_of(rx, ry) - 1, int64)*no*m*m*kd + int(ox - 1, int64)*mx*my*kd
            b_off = int(rz - 1, int64)*kd*m*bo*bo
            g1 = trc_gemm_batch(mx*my, mz*bz*by, kd, bx, lda=mx*my, ldb=kd, ldc=mx*my, sa=int(mx*my, int64)*kd, sb=0_int64, &
                                sc=slab*by)
            call la%gemm_batched(g1, ts%sl(a_off + 1), ts%bpp(b_off + 1), ts%q(c_off + 1), beta=0.0_dp)
            ts%flops_gemm = ts%flops_gemm + 2.0_dp*mx*my*mz*bz*by*kd*bx
            g2 = trc_gemm_batch(mx*my, mz*bz, kd, by, lda=mx*my, ldb=kd, ldc=mx*my, sa=int(mx*my, int64)*kd, sb=0_int64, sc=slab)
            do r = ox, ox + bx - 1
               a_off = int(SLICE_SLOTS + plan%slice_of(ry, rx) - 1, int64)*no*m*m*kd + int(oy - 1, int64)*mx*my*kd
               b_off = int(rz - 1, int64)*kd*m*no*no + int(kd, int64)*mz*((oz - 1) + int(no, int64)*(r - 1))
               call la%gemm_batched(g2, ts%sl(a_off + 1), ts%bp(b_off + 1), ts%q(c_off + int(r - ox, int64)*slab*by + 1), &
                                    beta=1.0_dp)
               ts%flops_gemm = ts%flops_gemm + 2.0_dp*mx*my*mz*bz*kd*by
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

   pure subroutine u_base(n1, n2, n3, u1, u2, u3, vl, rv, ol, br, qcap, ctl, base, stride)
      !! Where U_(o_n1,o_n2,o_n3)(v_u1,v_u2,v_u3) sits in Q(beta, kind)(xy, z, r3, r2, r1) with the virtual a (u = 1) at its
      !! first position of its tile: `base` is the 1-based element and `stride` the elements one more position of a adds
      !! (1, m_x or m_x m_y by where a stands among u1..u3). n1..n3 pick among the occupied (i,j,k) = 1, 2, 3 and u1..u3 among
      !! the virtuals (a,b,c) = 1, 2, 3; `vl` are their positions in their tiles (the entry for a is not read: it is the
      !! first), `rv` the roles of their tiles, `ol` the positions of (i,j,k) in their blocks and `br` the roles of their blocks
      !$acc routine seq
      integer, intent(in) :: n1, n2, n3, u1, u2, u3
      integer, intent(in) :: vl(3), rv(3), ol(3), br(3)
      integer(int64), intent(in) :: qcap
      integer, intent(in) :: ctl(CONTROL_INTS)
      integer(int64), intent(out) :: base
      integer, intent(out) :: stride

      integer :: beta, kind, mx, my, mz, by, bz, v1, v2, v3
      integer(int64) :: mxy

      beta = ctl(CTL_BID + 1 + (br(n1) - 1) + 3*(br(n2) - 1) + 9*(br(n3) - 1))
      kind = ctl(CTL_KID + 1 + (rv(u1) - 1) + 3*(rv(u2) - 1) + 9*(rv(u3) - 1))
      mx = ctl(CTL_SZ + rv(u1))
      my = ctl(CTL_SZ + rv(u2))
      mz = ctl(CTL_SZ + rv(u3))
      by = ctl(CTL_BS + br(n2))
      bz = ctl(CTL_BS + br(n3))
      v1 = merge(1, vl(u1), u1 == 1)
      v2 = merge(1, vl(u2), u2 == 1)
      v3 = merge(1, vl(u3), u3 == 1)
      mxy = int(mx, int64)*my
      base = (int(beta - 1, int64)*MAX_KINDS + (kind - 1))*qcap + 1 + (v1 - 1) + mx*(v2 - 1) + &
             mxy*((v3 - 1) + int(mz, int64)*((ol(n3) - 1) + int(bz, int64)*((ol(n2) - 1) + int(by, int64)*(ol(n1) - 1))))
      stride = merge(1, merge(mx, mx*my, u2 == 1), u1 == 1)
   end subroutine u_base

   pure function ov_at(vmu, vd, no, r, s, up, uq) result(v)
      !! ovov(r, p, s, q) from vmu for the virtuals at positions up and uq of the three tiles: vmu(up + vd (r-1), uq + vd (s-1))
      !! with vd = nroles m, the virtual fastest, so that the lanes of a warp (c fastest) read consecutive rows
      !$acc routine seq
      integer, intent(in) :: vd, no, r, s, up, uq
      real(dp), intent(in) :: vmu(*)
      real(dp) :: v

      v = vmu((up + vd*(r - 1)) + int(vd, int64)*no*((uq + vd*(s - 1)) - 1))
   end function ov_at

   pure function row_energy_item(t, no, nv, mtile, qcap, q, vmu, t1, eps_o, eps_v, trip, ctl) result(e)
      !! sum_{a >= b} 1/(s_v D) sum_P X(P) R(P) for the virtual pair (b,c), c in the tile of C and b in the tile of B (0 when
      !! c > b), of one occupied triple: position t of (m_C, m_B, ntri). The operations are the ijk routine's (vtile's
      !! `row_energy_item`). W(p,q,r) = U_ijk(p,q,r) + U_ikj(p,r,q) + U_jki(q,r,p): three reads of Q for each of the six
      !! orderings, 18 per a. Everything that does not depend on a is done once per row, before the loop over a: the
      !! positions of the 18 reads in Q (`u_base`: the element at the first a and the stride of one more a, the lookups of
      !! the control table, the roles and the block sizes), t1(.,b), t1(.,c), eps_v(b), eps_v(c) and the six (ov|ov) values
      !! that hold b and c only
      !$acc routine seq
      integer(int64), intent(in) :: t, qcap
      integer, intent(in) :: no, nv, mtile
      real(dp), intent(in) :: q(*)
      real(dp), intent(in) :: vmu(*)
      real(dp), intent(in) :: t1(no, nv), eps_o(no), eps_v(nv)
      integer, intent(in) :: trip(3, *)
      integer, intent(in) :: ctl(CONTROL_INTS)
      real(dp) :: e
      integer, parameter :: N_ORDER = 6   ! the orderings of (a,b,c)
      integer, parameter :: PICK(3, N_ORDER) = reshape([1, 2, 3, 2, 3, 1, 3, 1, 2, 1, 3, 2, 2, 1, 3, 3, 2, 1], [3, N_ORDER])
      integer, parameter :: FRAME(3, 3) = reshape([1, 2, 3, 1, 3, 2, 2, 3, 1], [3, 3])
      integer :: ra, rb, rc, cl, bl, al, s, unused, a, b, c, i, j, k, n, o, ld, upa, upb, upc
      integer :: rv(3), vl(3), ol(3), br(3), stride(3, N_ORDER)
      integer(int64) :: base(3, N_ORDER)
      real(dp) :: w1, w2, w3, w4, w5, w6, s_even, s_odd, x, d, sv, eo, eb, ec
      real(dp) :: ti1, tj1, tk1, tib, tic, tjb, tjc, tkb, tkc
      real(dp) :: m1bc, m1cb, m2bc, m2cb, m3bc, m3cb, m1ab, m1ac, m1ba, m1ca, m2ab, m2ac, m2ba, m2ca, m3ab, m3ac, m3ba, m3ca
      integer :: orb(3)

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
      vl = [1, bl, cl]
      ! the orderings: even (a,b,c), (b,c,a), (c,a,b); odd (a,c,b), (b,a,c), (c,b,a), each with its three frames
      do o = 1, N_ORDER
         do n = 1, 3
            call u_base(FRAME(1, n), FRAME(2, n), FRAME(3, n), PICK(FRAME(1, n), o), PICK(FRAME(2, n), o), PICK(FRAME(3, n), o), &
                        vl, rv, ol, br, qcap, ctl, base(n, o), stride(n, o))
         end do
      end do
      eo = eps_o(i) + eps_o(j) + eps_o(k)
      eb = eps_v(b)
      ec = eps_v(c)
      tib = t1(i, b)
      tic = t1(i, c)
      tjb = t1(j, b)
      tjc = t1(j, c)
      tkb = t1(k, b)
      tkc = t1(k, c)
      ld = ctl(CTL_NR + 1)*mtile
      upb = (rb - 1)*mtile + bl
      upc = (rc - 1)*mtile + cl
      m1bc = ov_at(vmu, ld, no, i, j, upb, upc)
      m1cb = ov_at(vmu, ld, no, i, j, upc, upb)
      m2bc = ov_at(vmu, ld, no, i, k, upb, upc)
      m2cb = ov_at(vmu, ld, no, i, k, upc, upb)
      m3bc = ov_at(vmu, ld, no, j, k, upb, upc)
      m3cb = ov_at(vmu, ld, no, j, k, upc, upb)
      do al = 1, ctl(CTL_SZ + ra)
         a = ctl(CTL_X0 + ra) + al - 1
         if (a < b) cycle
         upa = (ra - 1)*mtile + al
         w1 = q(base(1, 1) + stride(1, 1)*(al - 1))
         w1 = w1 + q(base(2, 1) + stride(2, 1)*(al - 1))
         w1 = w1 + q(base(3, 1) + stride(3, 1)*(al - 1))
         w2 = q(base(1, 2) + stride(1, 2)*(al - 1))
         w2 = w2 + q(base(2, 2) + stride(2, 2)*(al - 1))
         w2 = w2 + q(base(3, 2) + stride(3, 2)*(al - 1))
         w3 = q(base(1, 3) + stride(1, 3)*(al - 1))
         w3 = w3 + q(base(2, 3) + stride(2, 3)*(al - 1))
         w3 = w3 + q(base(3, 3) + stride(3, 3)*(al - 1))
         w4 = q(base(1, 4) + stride(1, 4)*(al - 1))
         w4 = w4 + q(base(2, 4) + stride(2, 4)*(al - 1))
         w4 = w4 + q(base(3, 4) + stride(3, 4)*(al - 1))
         w5 = q(base(1, 5) + stride(1, 5)*(al - 1))
         w5 = w5 + q(base(2, 5) + stride(2, 5)*(al - 1))
         w5 = w5 + q(base(3, 5) + stride(3, 5)*(al - 1))
         w6 = q(base(1, 6) + stride(1, 6)*(al - 1))
         w6 = w6 + q(base(2, 6) + stride(2, 6)*(al - 1))
         w6 = w6 + q(base(3, 6) + stride(3, 6)*(al - 1))
         m1ab = ov_at(vmu, ld, no, i, j, upa, upb)
         m1ac = ov_at(vmu, ld, no, i, j, upa, upc)
         m1ba = ov_at(vmu, ld, no, i, j, upb, upa)
         m1ca = ov_at(vmu, ld, no, i, j, upc, upa)
         m2ab = ov_at(vmu, ld, no, i, k, upa, upb)
         m2ac = ov_at(vmu, ld, no, i, k, upa, upc)
         m2ba = ov_at(vmu, ld, no, i, k, upb, upa)
         m2ca = ov_at(vmu, ld, no, i, k, upc, upa)
         m3ab = ov_at(vmu, ld, no, j, k, upa, upb)
         m3ac = ov_at(vmu, ld, no, j, k, upa, upc)
         m3ba = ov_at(vmu, ld, no, j, k, upb, upa)
         m3ca = ov_at(vmu, ld, no, j, k, upc, upa)
         ti1 = t1(i, a)
         tj1 = t1(j, a)
         tk1 = t1(k, a)
         s_even = w1 + w2 + w3
         s_odd = w4 + w5 + w6
         ! V(p,q,r) = M1(p,q) tk(r) + M2(p,r) tj(q) + M3(q,r) ti(p) at each ordering; M1(1,2) = ovov(i,a,j,b), ti(1) = t1(i,a);
         ! the factors with the index 1 are those of a, with 2 and 3 only those of b and c
         x = (w1 + (m1ab*tkc + m2ac*tjb + m3bc*ti1))*(3.0_dp*w1 + s_even - 2.0_dp*s_odd) &
             + (w2 + (m1bc*tk1 + m2ba*tjc + m3ca*tib))*(3.0_dp*w2 + s_even - 2.0_dp*s_odd) &
             + (w3 + (m1ca*tkb + m2cb*tj1 + m3ab*tic))*(3.0_dp*w3 + s_even - 2.0_dp*s_odd) &
             + (w4 + (m1ac*tkb + m2ab*tjc + m3cb*ti1))*(3.0_dp*w4 + s_odd - 2.0_dp*s_even) &
             + (w5 + (m1ba*tkc + m2bc*tj1 + m3ac*tib))*(3.0_dp*w5 + s_odd - 2.0_dp*s_even) &
             + (w6 + (m1cb*tk1 + m2ca*tjb + m3ba*tic))*(3.0_dp*w6 + s_odd - 2.0_dp*s_even)
         sv = 1.0_dp
         if (a == c) then
            sv = 6.0_dp
         else if (a == b .or. b == c) then
            sv = 2.0_dp
         end if
         d = eo - eps_v(a) - eb - ec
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
               .not. (ts%oov_gemm .or. ooov_whole(ints)) .or. (ts%oov_gemm .and. .not. allocated(ints%b_oo)) .or. &
               .not. allocated(ints%eps_o) .or. .not. allocated(ints%eps_v)) then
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
               (.not. ts%oov_gemm .and. any(shape(ints%ooov) /= [ints%no, ints%no, ints%no, ints%nv])) .or. &
               (ts%oov_gemm .and. any(shape(ints%b_oo) /= [ints%no*ints%no, ints%naux])) .or. &
               size(ints%eps_o) /= ints%no .or. size(ints%eps_v) /= ints%nv) then
         why = "the integral blocks do not have the shapes of (no, nv)"
      end if
      if (len(why) > 0) why = trim(why)//" ("//to_string(ints%no)//" occupied, "//to_string(ints%nv)//" virtual)"
   end function inputs_refusal

   subroutine rccsd_triples_vblock_probe(no, nv, m_in, bo_in, repeats, res)
      !! What the standalone probe `time_vblock_gemm` times of ONE block triple, on synthetic data of the real sizes and through
      !! the routine's own `block_products` and energy kernels: a unit of three distinct full tiles (A, B, C) = (3, 2, 1) and a
      !! block triple of three distinct full blocks (3, 2, 1), the largest case (three frames, six kinds, all rows live).
      !! `m_in` and `bo_in` are clipped to nv/3 and no/3 for that; a refusal (too small a problem, no memory) is in
      !! `res%refusal`. Each repeat syncs the device before and after the section; the products are the whole sequence of
      !! 18 (1 + bo) batched GEMMs (the two terms of U) issued back to back (one sync), the energy the two kernels of
      !! `block_energy`. Host data are the
      !! values of a plain host loop sent with `update device`; the numbers are meaningless, the timings are not
      integer, intent(in) :: no, nv, m_in, bo_in, repeats
      type(trc_rccsd_triples_vblock_probe_t), intent(out) :: res

      type(trc_rccsd_triples_vblock_scratch_t) :: ts
      type(trc_linalg_t) :: la
      type(timer_type) :: clock
      type(unit_plan_t) :: plan
      real(dp), allocatable :: t1(:, :), eps_o(:), eps_v(:)
      integer :: m, bo, kd, k, i, j, l, nbeta, nk, nbr, ntri, nrow, ierr, rep, npair
      integer :: pairs(2, MAX_KINDS), betas(3, MAX_KINDS), kinds(3, MAX_KINDS)
      integer(int64) :: n

      m = min(m_in, nv/3)
      bo = min(bo_in, no/3)
      res%m = m
      res%bo = bo
      if (m < 1 .or. bo < 1 .or. repeats < 1) then
         res%refusal = "the probe needs nv >= 3 m and no >= 3 bo (three distinct tiles and blocks)"
         return
      end if
      kd = nv + no
      ts%no = no
      ts%nv = nv
      ts%naux = 1
      ts%mtile = m
      ts%obl = bo
      ts%ntiles = rccsd_triples_vblock_tile_count(nv, m)
      ierr = 0
      allocate (ts%panel(1), stat=ierr)
      if (ierr == 0) allocate (ts%rows(1), stat=ierr)
      if (ierr == 0) allocate (ts%stg(1), stat=ierr)
      if (ierr == 0) allocate (ts%bv(1), stat=ierr)
      if (ierr == 0) allocate (ts%bp(3_int64*kd*m*no*no), stat=ierr)
      if (ierr == 0) allocate (ts%bpp(3_int64*kd*m*bo*bo), stat=ierr)
      if (ierr == 0) allocate (ts%sl(12_int64*no*m*m*kd), stat=ierr)
      if (ierr == 0) allocate (ts%vmu(9_int64*no*no*m*m), stat=ierr)
      if (ierr == 0) allocate (ts%q(18_int64*bo*bo*bo*m*m*m), stat=ierr)
      if (ierr == 0) allocate (ts%part(int(m, int64)*m*bo*bo*bo), stat=ierr)
      if (ierr == 0) allocate (ts%etri(bo*bo*bo), stat=ierr)
      if (ierr == 0) allocate (ts%trip(3, bo*bo*bo), stat=ierr)
      if (ierr == 0) allocate (ts%ctl(CONTROL_INTS), stat=ierr)
      if (ierr == 0) allocate (t1(no, nv), stat=ierr)
      if (ierr == 0) allocate (eps_o(no), stat=ierr)
      if (ierr == 0) allocate (eps_v(nv), stat=ierr)
      if (ierr /= 0) then
         res%refusal = "the probe's host arrays could not be allocated"
         call scratch_free(ts)
         return
      end if
      ts%ctl = 0
      ts%trip = 0
      ! synthetic values by plain host loops (module header: only the arrays a route moves are touched on the host; these are
      ! the probe's inputs)
      do n = 1, size(ts%bp, kind=int64)
         ts%bp(n) = 1.0e-3_dp*real(mod(n*7919_int64, 1009_int64) - 504, dp)
      end do
      do n = 1, size(ts%sl, kind=int64)
         ts%sl(n) = 1.0e-3_dp*real(mod(n*104729_int64, 1013_int64) - 506, dp)
      end do
      do n = 1, size(ts%vmu, kind=int64)
         ts%vmu(n) = 1.0e-3_dp*real(mod(n*7907_int64, 997_int64) - 498, dp)
      end do
      ts%q = 0.0_dp
      ts%part = 0.0_dp
      ts%etri = 0.0_dp
      do j = 1, nv
         do i = 1, no
            t1(i, j) = 1.0e-3_dp*real(mod(i*31 + j*17, 101) - 50, dp)
         end do
      end do
      do i = 1, no
         eps_o(i) = -1.0_dp - 0.01_dp*real(i, dp)
      end do
      do j = 1, nv
         eps_v(j) = 1.0_dp + 0.001_dp*real(j, dp)
      end do
      !$acc enter data create(ts%panel, ts%bp, ts%bpp, ts%rows, ts%sl, ts%stg, ts%bv, ts%vmu, ts%q, ts%part, ts%etri, &
      !$acc                   ts%trip, ts%ctl)
      !$acc enter data copyin(t1, eps_o, eps_v)
      ts%stamp = -1
      !$acc update device(ts%bp, ts%sl, ts%vmu, ts%q, ts%part, ts%etri)
      ! the tables: tiles A, B, C = 3, 2, 1 (roles 1, 2, 3, slots 1, 2, 3), slice slot k for the k-th ordered pair, blocks 3, 2, 1
      call plan_unit([3, 2, 1], ts%ctl, plan, pairs, npair)
      do j = 1, 3
         plan%slot_of(j) = j
         ts%ctl(CTL_X0 + j) = rccsd_triples_vblock_tile_first(m, plan%role_tile(j))
         ts%ctl(CTL_SZ + j) = rccsd_triples_vblock_tile_size(nv, m, plan%role_tile(j))
      end do
      plan%slice_of = 0
      do k = 1, npair
         plan%slice_of(role_of(pairs(1, k), plan%role_tile, plan%nr), role_of(pairs(2, k), plan%role_tile, plan%nr)) = k
      end do
      call block_tables(no, bo, [3, 2, 1], ts%ctl, nbeta, betas, nbr)
      call rccsd_triples_vblock_kinds(plan%unit, nk, kinds)
      ntri = 0
      do i = 2*bo + 1, 3*bo
         do j = bo + 1, 2*bo
            do l = 1, bo
               ntri = ntri + 1
               ts%trip(:, ntri) = [i, j, l]
            end do
         end do
      end do
      nrow = m*m
      !$acc update device(ts%ctl(1:CONTROL_INTS))
      !$acc update device(ts%trip(1:3, 1:ntri))
      call la%init(1)
      res%ngemm = nbeta*nk*(1 + bo)
      res%cells = int(m, int64)**3*bo*bo*bo
      allocate (res%seconds_products(repeats), res%seconds_energy(repeats))
      ! one warm-up of each, then the timed repeats
      ts%flops_gemm = 0.0_dp
      call block_products(ts, la, plan, nbeta, betas, nk, kinds)
      call block_energy(no, nv, ts, t1, eps_o, eps_v, nrow, ntri)
      call la%sync()
      res%flops_products = ts%flops_gemm
      do rep = 1, repeats
         call la%sync()
         call clock%start()
         call block_products(ts, la, plan, nbeta, betas, nk, kinds)
         call la%sync()
         res%seconds_products(rep) = clock%get_elapsed_time()
         call clock%start()
         call block_energy(no, nv, ts, t1, eps_o, eps_v, nrow, ntri)
         call la%sync()
         res%seconds_energy(rep) = clock%get_elapsed_time()
      end do
      !$acc exit data delete(t1, eps_o, eps_v)
      call scratch_free(ts)
      call la%release()
   end subroutine rccsd_triples_vblock_probe

   subroutine log_plan(ts)
      !! The plan, before the first unit: tile and block widths, units, device scratch and the route
      type(trc_rccsd_triples_vblock_scratch_t), intent(in) :: ts

      call global_logger%info("  rccsd (T) vblock plan: tiles of "//to_string(ts%mtile)//" virtuals ("//to_string(ts%ntiles)// &
                              " tiles), blocks of "//to_string(ts%obl)//" occupied orbitals, "// &
                              to_string(ts%units_all)//" units in all ("//to_string(ts%u_last - ts%u_first + 1)//" in part "// &
                              to_string(ts%which)//" of "//to_string(ts%nparts)//", "//to_string(ts%units_max)// &
                              " in the largest), device scratch "// &
                              to_string(real(ts%bytes, dp)/2.0_dp**30, "f0.2")//" GiB, t2 from "// &
                              trim(merge("the amplitude store", "the device t2      ", ts%fed))//", rows of (vv|P) from "// &
                              trim(merge("the host  ", "the device", ts%rows_host)))
   end subroutine log_plan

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
      write (line, "(a,f9.1,a,f9.1,a,i0,a)") "    host: ", real(ts%bytes, dp)/1.0e6_dp, " MB allocated as twins of the scratch, ", &
         real(ts%host_touched, dp)/1.0e6_dp, " MB touched; ", ts%stagings, " tile stagings"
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
