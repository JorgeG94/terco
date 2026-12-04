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
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   implicit none
   private

   public :: rccsd_triples_vblock_tile_count, rccsd_triples_vblock_tile_first, rccsd_triples_vblock_tile_size
   public :: rccsd_triples_vblock_units, rccsd_triples_vblock_kinds, rccsd_triples_vblock_unit_cells
   public :: rccsd_triples_vblock_unit_cost, rccsd_triples_vblock_deal, rccsd_triples_vblock_plan_bytes
   public :: trc_rccsd_triples_vblock_options_t, trc_rccsd_triples_vblock_scratch_t
   public :: rccsd_triples_vblock_scratch_bytes, rccsd_triples_vblock_stage_tile, rccsd_triples_vblock_pack_bprime
   public :: rccsd_triples_vblock_stage_rows, rccsd_triples_vblock_stage_slice, rccsd_triples_vblock_stage_vmu
   public :: rccsd_triples_vblock_update_host

   integer, parameter :: MAX_KINDS = 6       !! arrangements of three distinct tiles
   integer, parameter :: SLICE_SLOTS = 6     !! ordered pairs of three distinct tiles
   integer, parameter :: CONTROL_INTS = 128  !! entries of the small control table `ctl` of the kernels
   integer, parameter :: CTL_X0 = 0          !! ctl(1:3): the first virtual of the tile of each role
   integer, parameter :: CTL_SZ = 3          !! ctl(4:6): the virtuals of the tile of each role
   integer(int64), parameter :: INT32_MAX = 2147483647_int64

   type :: trc_rccsd_triples_vblock_options_t
      !! Plain values only. Not trc_rccsd_triples_dev_options_t: it has no occupied block
      integer :: virtual_tile = 0   !! virtuals per tile, m; 0 takes min(nv, 16) until the planner exists
      integer :: occ_block = 0      !! occupied orbitals per block, bo; 0 takes min(no, 4) until the planner exists
      logical :: diagonal_triples = .false.  !! also compute the i = j = k triples (round-off zeros), tests
      integer(int64) :: budget_bytes = 0     !! bytes the scratch may take; 0 takes whatever the device has free
      logical :: verbose = .false.  !! the summary: tiles, blocks, scratch, seconds and flops by stage
   end type trc_rccsd_triples_vblock_options_t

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
      logical :: diagonal = .false.
      integer(int64) :: bytes = 0  !! device bytes of the arrays below
      integer :: bp_tile(3) = 0    !! the tile each B' slot (and row slot) holds, 0 none
      integer :: rows_tile(3) = 0
      integer :: sl_key(2, SLICE_SLOTS) = 0  !! the (Tx, Ty) of each slice slot, 0 none
      real(dp) :: seconds_pack = 0.0_dp, seconds_slice = 0.0_dp, seconds_vmu = 0.0_dp, seconds_gemm = 0.0_dp
      real(dp) :: seconds_energy = 0.0_dp  !! device seconds by stage, last run
      real(dp) :: flops_slice = 0.0_dp, flops_vmu = 0.0_dp, flops_gemm = 0.0_dp  !! counted GEMM flops, last run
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

   function rccsd_triples_vblock_scratch_bytes(ts) result(bytes)
      !! The bytes of the arrays a scratch holds, summed from their sizes: what `init` planned, to compare with the plan
      type(trc_rccsd_triples_vblock_scratch_t), intent(in) :: ts
      integer(int64) :: bytes

      bytes = 0
      if (allocated(ts%panel)) bytes = bytes + 8_int64*size(ts%panel, kind=int64)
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
          .not. allocated(ints%ovov) .or. .not. allocated(ints%eps_o) .or. .not. allocated(ints%eps_v)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_triples_vblock: the integral blocks are empty (no successful build)")
         return
      end if
      if (.not. ints%vv_check("trc_rccsd_triples_vblock", this%status)) return
      if (.not. ints%oo_check("trc_rccsd_triples_vblock", this%status)) return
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
      this%bytes = rccsd_triples_vblock_plan_bytes(ints%no, ints%nv, ints%naux, m, bo)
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
      ierr = 0
      allocate (this%panel(o*o*v*mm), stat=ierr)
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
      this%stamp = ints%stamp
   end subroutine scratch_init

   subroutine scratch_free(this)
      !! Frees what is allocated; the device copies only when `init` mapped them (all or none)
      class(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: this

      if (this%stamp /= 0) then
         !$acc exit data delete(this%panel, this%bp, this%rows, this%sl, this%stg, this%bv, this%vmu, this%q, this%part, &
         !$acc                  this%etri, this%trip, this%ctl)
      end if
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

   subroutine rccsd_triples_vblock_stage_tile(ints, amps, ts, la, slot, tile)
      !! Slot `slot` of B' and of the rows holds `tile` afterwards: the t2 panel from the device t2 (the one place the device
      !! t2 is read; a store-fed route fills `ts%panel` itself and calls `rccsd_triples_vblock_pack_bprime`), B' from it and
      !! from ooov, the rows from the mapped b_vv. A slot that already holds the tile is left alone
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: slot, tile

      type(timer_type) :: clock

      if (ts%bp_tile(slot) /= tile) then
         call la%sync()
         call clock%start()
         call kernel_panel_from_t2(ts%no, ts%nv, ts%mtile, rccsd_triples_vblock_tile_first(ts%mtile, tile), &
                                   rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, tile), amps%t2, ts%panel)
         call rccsd_triples_vblock_pack_bprime(ints, ts, slot, tile)
         call lap(la, clock, ts%seconds_pack)
      end if
      if (ts%rows_tile(slot) /= tile) then
         call la%sync()
         call clock%start()
         call rccsd_triples_vblock_stage_rows(ints, ts, slot, tile)
         call lap(la, clock, ts%seconds_pack)
      end if
   end subroutine rccsd_triples_vblock_stage_tile

   subroutine rccsd_triples_vblock_pack_bprime(ints, ts, slot, tile)
      !! B'_T(K, w, o2, o3) of slot `slot` from `ts%panel` (the tile's t2 columns for every pair) and ooov:
      !! [t2(o3,o2,w,f) ; -ooov(o2,m',o3,w)], K = nv + no, w the tile's virtuals
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      integer, intent(in) :: slot, tile

      call kernel_pack_bprime(ts%no, ts%nv, ts%mtile, slot, rccsd_triples_vblock_tile_first(ts%mtile, tile), &
                              rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, tile), ts%panel, ints%ooov, ts%bp)
      ts%bp_tile(slot) = tile
   end subroutine rccsd_triples_vblock_pack_bprime

   subroutine rccsd_triples_vblock_stage_rows(ints, ts, slot, tile)
      !! The rows (f, y in the tile) of (vv|P) of slot `slot`, packed (nv m_T, naux): the ROW SOURCE, here a gather from the
      !! mapped b_vv on the device. A host-fed route fills the slot from the host (vv|P) and sets `ts%rows_tile` itself
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_vblock_scratch_t), intent(inout) :: ts
      integer, intent(in) :: slot, tile

      call kernel_gather_rows(ts%nv, ts%naux, ts%mtile, slot, rccsd_triples_vblock_tile_first(ts%mtile, tile), &
                              rccsd_triples_vblock_tile_size(ts%nv, ts%mtile, tile), ints%b_vv, ts%rows)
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
                             ts%stg, ts%bp, ts%sl)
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

   subroutine kernel_pack_bprime(no, nv, mtile, slot, w0, mx, panel, ooov, bp)
      !! B'_T of slot `slot` from the panel and ooov
      integer, intent(in) :: no, nv, mtile, slot, w0, mx
      real(dp), intent(in) :: panel(int(no, int64)*no*nv*mtile)
      real(dp), intent(in) :: ooov(int(no, int64)*no*no*nv)
      real(dp), intent(inout) :: bp(3_int64*(nv + no)*mtile*no*no)
      integer(int64) :: t, n, off

      n = int(nv + no, int64)*mx*no*no
      off = int(slot - 1, int64)*(nv + no)*mtile*no*no
      do concurrent(t=1:n)
         bp(off + t) = bprime_item(TRC_DC_INDEX(t), no, nv, mx, w0, panel, ooov)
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

   subroutine kernel_perm_slice(no, nv, mx, my, x0, boff, soff, stg, bp, sl)
      !! The slice of one (Tx, Ty): the integral columns from the GEMM output `stg`, the t2 columns from B'_Ty, whose slot
      !! starts at element boff + 1 of `bp`; written from element soff + 1 of `sl`
      integer, intent(in) :: no, nv, mx, my, x0
      integer(int64), intent(in) :: boff, soff
      real(dp), intent(in) :: stg(int(no, int64)*mx*nv*my)
      real(dp), intent(in) :: bp(*)
      real(dp), intent(inout) :: sl(*)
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

   pure function bprime_item(t, no, nv, mx, w0, panel, ooov) result(v)
      !! B'(r, wl, o2, o3), position t of (nv + no, mx, no, no): the panel for r <= nv, else -ooov(o2, r-nv, o3, w)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, mx, w0
      real(dp), intent(in) :: panel(int(no, int64)*no*nv*mx)
      real(dp), intent(in) :: ooov(int(no, int64)*no*no*nv)
      real(dp) :: v
      integer :: r, wl, o2, o3

      call split4(t, nv + no, mx, no, r, wl, o2, o3)
      if (r <= nv) then
         v = panel(r + int(nv, int64)*(wl - 1) + int(nv, int64)*mx*((o2 - 1) + int(no, int64)*(o3 - 1)))
      else
         v = -ooov(o2 + int(no, int64)*(r - nv - 1) + int(no, int64)*no*(o3 - 1) + int(no, int64)*no*no*(w0 + wl - 2))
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

end module trc_rccsd_triples_vblock
