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
! Nothing is nv^3 and none of it grows with the system but the B' slots (3 K m o^2). b_ov (o v naux), t1 and the eps vectors are
! the integrals' and amplitudes' own and not counted.
#include "inc/trc_dc_index.inc"

module trc_rccsd_triples_vblock
   use pic_types, only: dp, int32, int64
   implicit none
   private

   public :: rccsd_triples_vblock_tile_count, rccsd_triples_vblock_tile_first, rccsd_triples_vblock_tile_size
   public :: rccsd_triples_vblock_units, rccsd_triples_vblock_kinds, rccsd_triples_vblock_unit_cells
   public :: rccsd_triples_vblock_unit_cost, rccsd_triples_vblock_deal, rccsd_triples_vblock_plan_bytes

   integer, parameter :: MAX_KINDS = 6       !! arrangements of three distinct tiles
   integer, parameter :: CONTROL_INTS = 128  !! entries of the small control table of the kernels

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

   pure function rccsd_triples_vblock_plan_bytes(no, nv, naux, m, bo) result(bytes)
      !! Device bytes of the scratch for tile width m and occupied block bo (module header, DEVICE MEMORY); m and bo are
      !! clipped to nv and no
      integer, intent(in) :: no, nv, naux, m, bo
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
   end function rccsd_triples_vblock_plan_bytes

end module trc_rccsd_triples_vblock
