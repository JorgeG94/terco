module trc_rccsd_vvtile
   !! Tiles of the fitted (vv|P), b_vv(a + nv (c-1), P), a row range c0..c1 at a time, between the host array and a packed tile.
   !!
   !! A c-tile is a STRIDED part of b_vv (rows a + nv (c-1) of every column P), so it is gathered on the host into a packed
   !! (nv nrow, naux) array and sent, and scattered back after the device has worked on it. The host array is an
   !! explicit-shape dummy `(nv nv, naux)` everywhere, so that its actual may be the private `ints%b_vv` or, later, memory
   !! of a shared window. Plain host loops, never a kernel: the pages they touch are host pages.
   use pic_types, only: dp, int32, int64
   implicit none
   private

   public :: rccsd_vvtile_gather, rccsd_vvtile_scatter, rccsd_vvtile_rows, rccsd_vvtile_columns, rccsd_vvtile_runs
   public :: rccsd_vvtile_pblock, rccsd_vvtile_pblock_cols

   integer(int64), parameter :: TILE_ELEMENTS = 134217728_int64
   !! default cap of a tile: 2^27 doubles, 1 GiB (the size `update device` and the GEMMs of the ladder take well)

contains

   subroutine rccsd_vvtile_gather(nv, nrow, row0, naux, src, tile)
      !! tile(a + nv (r-1), P) = src(a + nv (row0+r-2), P), r = 1..nrow
      integer, intent(in) :: nv, nrow, row0, naux
      real(dp), intent(in) :: src(nv*nv, naux)
      real(dp), intent(out) :: tile(nv*nrow, naux)
      integer :: p

      do p = 1, naux
         tile(:, p) = src(1 + nv*(row0 - 1):nv*(row0 - 1 + nrow), p)
      end do
   end subroutine rccsd_vvtile_gather

   subroutine rccsd_vvtile_scatter(nv, nrow, row0, p0, np, naux, tile, dst)
      !! The inverse for the columns p0..p0+np-1 of `dst`: dst(a + nv (row0+r-2), p0+q-1) = tile(a + nv (r-1), q).
      !! `tile` holds np columns (a block of auxiliary functions), `dst` all naux.
      integer, intent(in) :: nv, nrow, row0, p0, np, naux
      real(dp), intent(in) :: tile(nv*nrow, np)
      real(dp), intent(inout) :: dst(nv*nv, naux)
      integer :: q

      do q = 1, np
         dst(1 + nv*(row0 - 1):nv*(row0 - 1 + nrow), p0 + q - 1) = tile(:, q)
      end do
   end subroutine rccsd_vvtile_scatter

   subroutine rccsd_vvtile_columns(nv, nrow, row0, naux, p0, p1, src, tile)
      !! The columns p0..p1 of `rccsd_vvtile_gather`: tile(:, p) = src(1 + nv (row0-1) : nv (row0-1+nrow), p) for the packed
      !! (nv nrow, naux) `tile`, the rest of which is left alone (a send goes a block of columns at a time).
      integer, intent(in) :: nv, nrow, row0, naux, p0, p1
      real(dp), intent(in) :: src(nv*nv, naux)
      real(dp), intent(inout) :: tile(nv*nrow, naux)
      integer :: p

      do p = p0, p1
         tile(:, p) = src(1 + nv*(row0 - 1):nv*(row0 - 1 + nrow), p)
      end do
   end subroutine rccsd_vvtile_columns

   subroutine rccsd_vvtile_runs(nv, naux, nrun, runs, src, ncol, rows)
      !! rows(1 + nv c0 : nv (c0 + count), P) = src(1 + nv (first - 1) : nv (first - 1 + count), P) for each run k of consecutive
      !! virtuals, (first, count, c0) = runs(:, k), and every P: the host fill of the slab form's raw rows
      !! (`rccsd_ints_keep_rows`), one contiguous block per run and column.
      integer, intent(in) :: nv, naux, nrun, ncol
      integer, intent(in) :: runs(3, nrun)
      real(dp), intent(in) :: src(nv*nv, naux)
      real(dp), intent(inout) :: rows(nv*ncol, naux)
      integer :: k, p

      do p = 1, naux
         do k = 1, nrun
            rows(1 + nv*runs(3, k):nv*(runs(3, k) + runs(2, k)), p) = &
               src(1 + nv*(runs(1, k) - 1):nv*(runs(1, k) - 1 + runs(2, k)), p)
         end do
      end do
   end subroutine rccsd_vvtile_runs

   subroutine rccsd_vvtile_pblock(nv, naux, p0, p1, src, panel)
      !! panel(:, q) = src(:, p0+q-1), q = 1..p1-p0+1: a block of auxiliary functions, ALL rows, which is a contiguous column
      !! range of the host array (the streamed (T) sends the whole of (vv|P) a block of columns at a time)
      integer, intent(in) :: nv, naux, p0, p1
      real(dp), intent(in) :: src(nv*nv, naux)
      real(dp), intent(inout) :: panel(nv*nv, p1 - p0 + 1)
      integer :: p

      do p = p0, p1
         panel(:, p - p0 + 1) = src(:, p)
      end do
   end subroutine rccsd_vvtile_pblock

   pure function rccsd_vvtile_pblock_cols(nv, naux, requested) result(cols)
      !! Auxiliary functions per block of `rccsd_vvtile_pblock`: the caller's `requested` (cut to 1..naux) or, at 0, as many
      !! as keep a block of nv^2 rows within TILE_ELEMENTS (1 GiB), the whole array when it is smaller. Not a function of the
      !! free device memory: the same on every rank and in every run. At least one column.
      integer, intent(in) :: nv, naux, requested
      integer :: cols

      integer(int64) :: per_col

      per_col = max(int(nv, int64)*nv, 1_int64)
      if (requested > 0) then
         cols = min(requested, max(naux, 1))
         return
      end if
      cols = int(max(1_int64, min(int(max(naux, 1), int64), TILE_ELEMENTS/per_col)))
   end function rccsd_vvtile_pblock_cols

   pure function rccsd_vvtile_rows(nv, naux, requested) result(rows)
      !! Rows c per tile of the streamed build: the caller's `requested` (cut to 1..nv) or, at 0, as many as keep a tile of
      !! nv rows naux columns within TILE_ELEMENTS and a default-integer index. Deliberately not a function of the free
      !! device memory: the tile height regroups the host BLAS's solve, so it must be the same on every rank and in every run.
      !! At least one row (the build refuses a system whose single row is above an index).
      integer, intent(in) :: nv, naux, requested
      integer :: rows

      integer(int64) :: cap, per_row

      per_row = max(int(nv, int64)*max(naux, 1), 1_int64)
      if (requested > 0) then
         ! a tile above a default-integer index is cut, as the ladder's is
         rows = int(max(1_int64, min(int(requested, int64), int(nv, int64), int(huge(0_int32), int64)/per_row)))
         return
      end if
      cap = min(TILE_ELEMENTS, int(huge(0_int32), int64))
      rows = int(max(1_int64, min(int(nv, int64), cap/per_row)))
   end function rccsd_vvtile_rows

end module trc_rccsd_vvtile
