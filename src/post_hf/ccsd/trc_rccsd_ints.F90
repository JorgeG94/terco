#include "inc/trc_dc_index.inc"

module trc_rccsd_ints
   !!
   !! Density-fitted integral blocks of a closed-shell RI-CCSD(T) calculation.
   !!
   !! With J = (P|Q) = L L^T and B^P_pq = sum_Q (pq|Q) (L^-T)_QP, each integral is
   !! (pq|rs) = sum_P B^P_pq B^P_rs. Orbitals are RHF canonical, with the first `nfrozen`
   !! occupied orbitals frozen. i,j,k,l run over the no active occupied orbitals and
   !! a,b,c over the nv virtuals.
   !!
   !! Blocks are stored with the first index fastest: oooo, ooov, oovv and ovov.
   !! Factors use a compound index with the first orbital fastest, e.g. b_ov(i + (a-1) no, P),
   !! so that b_oo b_ov^T is ooov seen as a (no*no, no*nv) matrix.
   !! (ab|cd) and (ia|bc) are never formed. Contractions use b_ov and b_vv directly,
   !! and `fill_ovvv` gives a dense (ia|bc) block only for legacy (T) routines and tests.
   !!
   !! The 3c pipeline is that of trc_rimp2_driver.F90, with the same metric and kernels.
   !! Only the half transform differs: oo, ov and vv blocks come out of one tensor,
   !! each by strided GEMM batches.
   !!
   !! Residency: after `build` every array exists on the host and the device, equal (a STREAMED BUILD, below,
   !! leaves b_vv on the host only).
   !! Each component is mapped on its own. Kernels get blocks only as explicit-shape
   !! dummies, never as `ints%...` inside `do concurrent` (an illegal address under
   !! mem:separate that the host build does not show).
   !!
   !! SLAB ROUTE (`opts%own_cols`, the driver's multi-rank run): ovov and oovv are built and held ONLY as the columns of the last
   !! virtual index the rank owns (o v o ncol, o o v ncol, the slab's local column order), from b_ov and the rank's rows of
   !! (vv|P); no whole o^2 v^2 array exists on the rank. `rccsd_ints_cols` tells a reader how to index them; `form_whole_ovov`
   !! makes the whole (ia|jb) after the solve, for the (T).
   !!
   !! Memory: b_vv (nv^2 naux, 396 MB at nv 265, naux 705) is the largest array.
   !! `aux_block` = 0 holds the whole auxiliary basis in the transients at once.
   !!
   !! Stamp: each successful `build` sets a new nonzero `stamp` (0 after `release`).
   !! Scratch that packs integral-only data at its own `init` refuses to run after
   !! `build` is called again, and must then be re-`init`ed.
   !!
   !! Ranks: `build` makes no MPI call and each rank builds the whole tensor (trc_rccsd_driver), except with
   !! `vv_shared`, where it is collective (SHARED below).
   !!
   !! STREAMED BUILD (`vv_stream`). b_vv is then never whole on the device while it is made: each block of auxiliary functions
   !! makes its (vv|P) columns a tile of rows c at a time in a staging array (`vv_tile` rows, nv rows npmax columns), which is
   !! sent to the host array; the triangular solve and (ij|ab) = B_oo B_vv^T then run per tile of rows (the right solve is
   !! row-independent): host gather, `update device`, solve, the oovv columns of that tile, `update self`, scatter back. The
   !! device holds a tile, not nv^2 naux (`rccsd_ints_peak_bytes`, which the build's own count of its arrays equals).
   !! Every host access to b_vv goes through explicit-shape `(nv nv, naux)` dummies (trc_rccsd_vvtile). The numbers are the
   !! whole build's up to the host BLAS blocking its solve by the row count (2.7e-14 at most, one tile of all rows: the same
   !! bits). The streamed build leaves b_vv on the host only (`vv_mapped` false, `vv_why` the reason a device reader gives): the
   !! driver maps it (`map_vv`) for a run whose iterations read it whole, leaves it off for the slab form, which reads its
   !! own rows (`rccsd_ints_keep_rows`, from the host copy while it is off), and maps it before the (T). Every reader of b_vv on
   !! the device calls `vv_check` and refuses, with that reason, when it is off.
   !!
   !! SHARED (`vv_shared`, with `vv_stream`, over a communicator). The host (vv|P) is then the node's ONE array in an MPI
   !! shared-memory window (`vv_store`, trc_rccsd_vvstore) and `b_vv` is not allocated: `has_vv`, `vv_elements` say whether and
   !! how much (vv|P) the host holds. The build is COLLECTIVE over `opts%comm`, in this order on every rank: the local checks
   !! and ONE agreement over all the ranks (a rank refused, or given a refusal by the caller in `opts%refused`, refuses every
   !! rank with its text, before anything is opened); the open of the window (the node split, the allocation, the owner's
   !! zero, a sync); the aux blocks, each block's (vv|P) columns made and written by node rank mod(block, node size) alone
   !! (the others only do their own b_oo and b_ov); a sync; the triangular solve dealt over the node's ranks by tile of rows
   !! (gather from the window, solve on the rank's device, scatter back: rows no other rank touches); a sync; and every rank
   !! streams all the solved tiles once for its own (ij|ab). Each node builds its own complete copy, a node of one rank all
   !! of it. The tile height does not depend on the rank count and the solve of a tile is the private build's, so the window
   !! holds the private array's bits. Nothing after the open returns early, so no rank can be left in a sync. `release`
   !! closes the window (collective over the node), and `unshare` turns it into a private `b_vv` (the (T) and the runs
   !! without the slab form read the whole array on the device).
   !!
   !! SHARED PIPELINE. The closed-shell `build` keeps its own auxiliary-block loop: the streamed and the node-shared
   !! (vv|P) and the device-memory ledger live inside it. Only the unrestricted integrals (trc_uccsd_ints) call
   !! `rccsd_ints_fit`, which takes the active orbitals of both spins side by side (the metric, its factor and every
   !! (mu nu|P) block are made once and transformed once per spin), and `rccsd_ints_fit_peak_bytes`;
   !! `rccsd_ints_active_cart` and the piece timers are shared the same way. The two loops must make the same blocks in
   !! the same order (both take them from `rccsd_ints_next_block`); the cross-check is the water case of
   !! test/check_uccsd_ints.F90 and test/check_uccsd_run.F90, which runs a closed shell through the unrestricted type
   !! against the restricted one.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use pic_types, only: dp, int32, int64
   use pic_timer, only: timer_type
   use pic_profiler, only: profiler_start, profiler_stop
   use pic_blas_interfaces, only: pic_gemm_x
   use trc_rccsd_steps, only: RCCSD_ST_METRIC, RCCSD_ST_CHOLESKY, RCCSD_ST_3C, RCCSD_ST_HALF, RCCSD_ST_TRSM, &
                              RCCSD_ST_BLOCKS, RCCSD_STEP_NAME, rccsd_steps_gemm_flops, rccsd_steps_trsm_flops, &
                              rccsd_steps_potrf_flops
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cart, only: ncart => cart_ncart_of
   use trc_integrals, only: trc_df_2c, trc_df_3c
   use trc_df_kernels, only: DF_LMAX, DF_LMAX_AUX
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_sph, only: sph_metric_cart_to_sph, sph_mo_to_cart, sph_aux3c_to_sph
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use trc_rccsd_vvtile, only: rccsd_vvtile_scatter, rccsd_vvtile_gather, rccsd_vvtile_rows, rccsd_vvtile_runs
   use trc_rccsd_vvstore, only: trc_rccsd_vvstore_t, rccsd_vvstore_open, rccsd_vvstore_sync, rccsd_vvstore_close, &
                                rccsd_vvstore_gather, rccsd_vvstore_scatter, rccsd_vvstore_runs, rccsd_vvstore_copy_out, &
                                rccsd_vvstore_ovvv, rccsd_vvstore_elements, rccsd_vvstore_dims_ok, rccsd_vvstore_host_available, &
                                rccsd_vvstore_expose, rccsd_vvstore_any
   use trc_rccsd_mpi, only: rccsd_mpi_agree_text, rccsd_mpi_min_ints, RCCSD_MPI_TEXT_LEN
   use pic_mpi_lib, only: comm_t
   use trc_rccsd_layout, only: trc_rccsd_dslab_t
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   implicit none
   private

   integer(int64), parameter :: HOST_MARGIN_BYTES = 268435456_int64
   !! host memory kept free beside the private copies of (vv|P) that `unshare` makes (256 MiB)
   integer :: build_counter = 0  !! last stamp handed out; only ever increases, so a rebuilt type never repeats one

   public :: trc_rccsd_ints_t, trc_rccsd_ints_options_t, rccsd_ints_keep_rows, rccsd_ints_drop_rows
   public :: rccsd_ints_peak_bytes, rccsd_ints_ledger_peak, rccsd_ints_cols, rccsd_ints_ooov_cols
   public :: HOST_MARGIN_BYTES
   public :: rccsd_ints_fit, rccsd_ints_active_cart, rccsd_ints_fit_peak_bytes, rccsd_ints_piece_on, rccsd_ints_piece_off
   public :: rccsd_ints_next_stamp

   type :: vv_block_t
      !! One block of auxiliary functions of the streamed build: plain sizes
      integer :: no = 0, nao = 0, nact = 0  !! occupied, AO and active counts
      integer :: np = 0, p0 = 0             !! functions in the block, its first column
      integer :: nct = 0, nxvv = 0          !! rows c per tile, size of the staging array
      integer :: deal_rank = 0, deal_size = 1  !! this rank's place among the ranks dealing the (block, tile) pairs
      integer :: c_first = 0, c_last = 0    !! the virtuals c whose rows those ranks make (1 to nv unless the store is split)
   end type vv_block_t

   integer(int64), save :: ledger_live = 0_int64, ledger_peak = 0_int64
   !! The device bytes the last `build` held by its own count (every array it creates or deletes, `ledger_add`), and the most
   !! it held at once: what `rccsd_ints_peak_bytes` predicts, held against it by check_rccsd_memory

   type :: trc_rccsd_ints_options_t
      !! What `build` needs to know about the reference besides its orbitals. Plain values only.
      integer :: nalpha = 0     !! doubly occupied orbitals (alpha electrons)
      integer :: nbeta = 0      !! beta electrons; anything but `nalpha` is an open shell and is refused
      integer :: nfrozen = 0    !! the lowest `nfrozen` occupied orbitals are left out of the correlation
      integer :: aux_block = 0  !! auxiliary functions per (mu nu|P) block; 0 means all at once (no number changes)
      logical :: has_ecp = .false.  !! the calculation carries an effective core potential: refused
      logical :: vv_stream = .false.
      !! build (vv|P) without the whole array on the device: per auxiliary block a staging tile, the solve and the
      !! (ij|ab) block per tile of rows c, the host array complete at the end (`vv_tile` rows a tile). b_vv is left on
      !! the host only: the driver maps it (`map_vv`) where the run needs it
      integer :: vv_tile = 0        !! rows c per tile of the streamed build; 0: as many as `rccsd_vvtile_rows` plans
      logical :: vv_shared = .false.
      !! with `vv_stream`: the host (vv|P) is the ONE copy of the node, in the shared-memory window of `ints%vv_store`, and
      !! `ints%b_vv` is not allocated (see STREAMED BUILD, SHARED). The build is then COLLECTIVE over `comm`: every rank of it
      !! calls it together, with the same sizes
      logical :: vv_split = .false.
      !! with `vv_shared`: the rows of the window are divided over the nodes of `comm`, where there are several
      !! (trc_rccsd_vvstore, SPLIT OVER THE NODES)
      integer :: node_color = -1             !! TEST HOOK: at 0 or above, ranks of one colour are taken for a node
      type(comm_t) :: comm                   !! the run's communicator, read when `vv_shared`
      logical :: own_cols = .false.
      !! the SLAB ROUTE: `ovov` and `oovv` are built and held only as the columns of the last virtual index `own` names (see
      !! `trc_rccsd_ints_t`); no whole o^2 v^2 array exists on the rank, on the host or the device
      type(trc_rccsd_dslab_t) :: own   !! the virtuals this rank owns, read when `own_cols`
      character(len=RCCSD_MPI_TEXT_LEN) :: refused = ""
      !! read when `vv_shared`: a refusal the caller already has on this rank (blank: none). The build then takes part in the
      !! agreement every rank makes before the window is opened, and refuses on every rank with the lowest rank's text
   end type trc_rccsd_ints_options_t

   type :: trc_rccsd_ints_t
      !! The fitted MO integral blocks of one RHF reference, see the module header
      type(error_t) :: status  !! set by `build`: a refusal leaves its message here and the type empty
      integer :: no = 0       !! active occupied orbitals
      integer :: nv = 0       !! virtual orbitals
      integer :: naux = 0     !! auxiliary functions (spherical count when the auxiliary basis is)
      integer :: nfrozen = 0  !! frozen occupied orbitals, the lowest by index
      integer :: stamp = 0    !! 0 when empty, else a new value per successful `build`; scratch types compare it
      logical :: vv_mapped = .true.
      !! b_vv is on the device (`map_vv`, `unmap_vv`); a device reader needs it true. True by default, so that a type whose
      !! b_vv a caller allocated and mapped itself is taken as mapped; the streamed build sets it false until `map_vv`
      character(len=200) :: vv_why = ""
      !! why b_vv is not on the device while `vv_mapped` is false (the text a refused reader gives); blank otherwise
      logical :: oo_mapped = .true.
      !! the device copies of oooo, ooov, oovv and ovov are all present (`unmap_oo`, `map_oo`; every build maps the four, the
      !! streamed one maps oovv first and the others after the solve; after the slab route oovv is not held and the flag covers
      !! the three that are); the host arrays are kept either way. A (T) routine that
      !! reads them on the device needs it true (`oo_check`); the store-fed occupied-driven (T) reads none of them there and
      !! takes them off the device before it plans its scratch
      real(dp), allocatable :: oooo(:, :, :, :)   !! (ij|kl)
      real(dp), allocatable :: ooov(:, :, :, :)   !! (ij|ka)
      real(dp), allocatable :: oovv(:, :, :, :)   !! (ij|ab); with `own_cols` (no, no, nv, ncol): the columns b of `own`
      real(dp), allocatable :: ovov(:, :, :, :)   !! (ia|jb); with `own_cols` (no, nv, no, ncol): the columns b of `own`
      logical :: ooov_own = .false.
      !! `ooov` holds only the columns of `own` (o^3 ncol, in the slab's LOCAL order); `rccsd_ints_ooov_cols` indexes it
      logical :: own_cols = .false.
      !! `ovov` and `oovv` hold only the slab route's own columns, in the slab's LOCAL order (`own%local`); a reader of them
      !! indexes the column with `rccsd_ints_cols` and offsets runs by `col0`, not by the virtual. False: the whole arrays
      type(trc_rccsd_dslab_t) :: own    !! the columns held when `own_cols`
      real(dp), allocatable :: b_oo(:, :)         !! (ij, P), i fastest
      real(dp), allocatable :: b_ov(:, :)         !! (ia, P), i fastest
      real(dp), allocatable :: b_vv(:, :)         !! (ab, P), a fastest; NOT allocated while `vv_store` is open
      type(trc_rccsd_vvstore_t) :: vv_store       !! the node's one host copy of (vv|P), open after a shared build
      real(dp), allocatable :: eps_o(:)           !! active occupied orbital energies
      real(dp), allocatable :: eps_v(:)           !! virtual orbital energies
      real(dp) :: seconds(RCCSD_ST_METRIC:RCCSD_ST_BLOCKS) = 0.0_dp
      !! device seconds of the last `build` per piece, indexed by the RCCSD_ST_* row (trc_rccsd_steps) it fills
      integer(int64) :: flops(RCCSD_ST_METRIC:RCCSD_ST_BLOCKS) = 0_int64
      !! 2 m n k summed over the GEMMs (and the solves and the factorisation) that piece executed, as called
   contains
      procedure :: build => rccsd_ints_build
      procedure :: release => rccsd_ints_release
      procedure :: map_vv => rccsd_ints_map_vv
      procedure :: unmap_vv => rccsd_ints_unmap_vv
      procedure :: vv_check => rccsd_ints_vv_check
      procedure :: unmap_oo => rccsd_ints_unmap_oo
      procedure :: map_oo => rccsd_ints_map_oo
      procedure :: oo_check => rccsd_ints_oo_check
      procedure :: has_vv => rccsd_ints_has_vv
      procedure :: vv_elements => rccsd_ints_vv_elements
      procedure :: unshare => rccsd_ints_unshare
      procedure :: mp2_energy => rccsd_ints_mp2_energy
      procedure :: mp2_partial => rccsd_ints_mp2_partial
      procedure :: fill_ovvv => rccsd_ints_fill_ovvv
      procedure :: form_whole_ovov => rccsd_ints_form_whole_ovov
      procedure :: form_whole_ooov => rccsd_ints_form_whole_ooov
      procedure :: form_whole_oovv => rccsd_ints_form_whole_oovv
   end type trc_rccsd_ints_t

contains

   subroutine rccsd_ints_keep_rows(ints, sl, rows, stat, from_host)
      !! The raw rows of b_vv of the virtuals of the slab `sl`, as the allocatable `rows(nv ncol, naux)` the caller owns, mapped
      !! (`enter data create`, host and device): rows(x + nv (al-1), P) = b_vv(x + nv (c-1), P) with c the virtual of the slab's
      !! local column al (first block's, then second's), x all virtuals. b_vv is symmetric in its two virtuals, so these are
      !! also the rows c of b_vv: the slab form's W rows, T1 and Lvv terms read them and not the whole b_vv. `stat` is 0 when
      !! it worked, else nothing is allocated or mapped: 1 no (vv|P) (`has_vv`), 2 more than 2^31-1 elements (default-integer
      !! index), or the `allocate` stat. A slab without columns allocates nothing. The caller checks the device memory
      !! (`device_memory_fits`).
      !!
      !! Filled on the device from the device b_vv by default: the host mirror of `rows` is then NOT written (its pages stay
      !! untouched; `update self` brings them if a test wants them). `from_host` true fills the host mirror from the HOST
      !! b_vv, one contiguous column block per run of consecutive virtuals and per P, and sends it with `update device` in
      !! column sections of about 1 GB: the way to fill it once the device b_vv is unmapped (a section of a mapped array is
      !! sent at 17-18 GB/s where a gathered staging array and `update device` gets 6-10, A100, pageable memory). The host
      !! gather is plain loops and array sections, which -stdpar=gpu leaves on the host.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_dslab_t), intent(in) :: sl
      real(dp), allocatable, intent(inout) :: rows(:, :)
      integer, intent(out) :: stat
      logical, intent(in), optional :: from_host

      integer :: nv, ncol, naux, nrun, k, p0, p1, pstep
      integer :: vfirst(2), vcount(2), col0(2), runs(3, 2)
      logical :: host

      stat = 0
      call rccsd_ints_drop_rows(rows)
      host = .not. ints%vv_mapped
      if (present(from_host)) host = host .or. from_host
      ncol = sl%ncol
      if (ncol <= 0) return
      nv = ints%nv
      naux = ints%naux
      if (.not. ints%has_vv()) then
         stat = 1
         return
      end if
      if (int(nv, int64)*ncol*naux > int(huge(0_int32), int64)) then
         stat = 2
         return
      end if
      allocate (rows(nv*ncol, naux), stat=stat)
      if (stat /= 0) return
      !$acc enter data create(rows)
      if (.not. host) then
         call kernel_rows_gather(nv, ncol, naux, sl%first1, sl%count1, sl%first2, ints%b_vv, rows)
         return
      end if
      call sl%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         runs(:, k) = [vfirst(k), vcount(k), col0(k)]
      end do
      ! the host source is the node's shared copy where there is one, else this rank's private array: one loop either way
      if (ints%vv_store%is_open()) then
         call rccsd_vvstore_runs(ints%vv_store, nrun, runs, ncol, rows)
      else
         call rccsd_vvtile_runs(nv, naux, nrun, runs, ints%b_vv, ncol, rows)
      end if
      pstep = max(1, int(1000000000_int64/(8_int64*nv*ncol)))
      do p0 = 1, naux, pstep
         p1 = min(naux, p0 + pstep - 1)
         !$acc update device(rows(:, p0:p1))
      end do
   end subroutine rccsd_ints_keep_rows

   subroutine rccsd_ints_drop_rows(rows)
      !! Unmaps and frees `rows` of `rccsd_ints_keep_rows`; safe when it is not allocated
      real(dp), allocatable, intent(inout) :: rows(:, :)

      if (.not. allocated(rows)) return
      !$acc exit data delete(rows)
      deallocate (rows)
   end subroutine rccsd_ints_drop_rows

   subroutine kernel_rows_gather(nv, ncol, naux, f1, c1, f2, b_vv, rows)
      !! rows(x, al, P) = b_vv(x, c, P), c the virtual of the slab's column al (f1, c1, f2: its first block's first virtual
      !! and width, its second block's first virtual)
      integer, intent(in) :: nv, ncol, naux, f1, c1, f2
      real(dp), intent(in) :: b_vv(nv*nv, naux)
      real(dp), intent(out) :: rows(nv*ncol, naux)
      integer :: t

      do concurrent(t=1:nv*ncol*naux)
         rows(mod(t - 1, nv*ncol) + 1, (t - 1)/(nv*ncol) + 1) = rows_item(TRC_DC_INDEX(t), nv, ncol, naux, f1, c1, f2, b_vv)
      end do
   end subroutine kernel_rows_gather

   pure function rows_item(t, nv, ncol, naux, f1, c1, f2, b_vv) result(v)
      !! Element t of rows(nv, ncol, naux): b_vv(x + nv (c-1), P) of the virtual c of local column al
      !$acc routine seq
      integer, intent(in) :: t, nv, ncol, naux, f1, c1, f2
      real(dp), intent(in) :: b_vv(nv*nv, naux)
      real(dp) :: v
      integer :: x, al, p, c

      x = mod(t - 1, nv) + 1
      al = mod((t - 1)/nv, ncol) + 1
      p = (t - 1)/(nv*ncol) + 1
      if (al <= c1) then
         c = f1 + al - 1
      else
         c = f2 + (al - c1) - 1
      end if
      v = b_vv(x + nv*(c - 1), p)
   end function rows_item

   subroutine rccsd_ints_release(ints)
      !! Frees the host and device copies; safe on a type that holds nothing. COLLECTIVE over the node communicator while the
      !! shared (vv|P) store is open (`vv_store`): every rank of the node must call it, on every path that gets here.
      class(trc_rccsd_ints_t), intent(inout) :: ints

      if (allocated(ints%oooo)) then
         if (ints%oo_mapped) then
            !$acc exit data delete(ints%oooo)
         end if
         deallocate (ints%oooo)
      end if
      if (allocated(ints%ooov)) then
         if (ints%oo_mapped) then
            !$acc exit data delete(ints%ooov)
         end if
         deallocate (ints%ooov)
      end if
      if (allocated(ints%oovv)) then
         if (ints%oo_mapped) then
            !$acc exit data delete(ints%oovv)
         end if
         deallocate (ints%oovv)
      end if
      if (allocated(ints%ovov)) then
         if (ints%oo_mapped) then
            !$acc exit data delete(ints%ovov)
         end if
         deallocate (ints%ovov)
      end if
      if (allocated(ints%b_oo)) then
         !$acc exit data delete(ints%b_oo)
         deallocate (ints%b_oo)
      end if
      if (allocated(ints%b_ov)) then
         !$acc exit data delete(ints%b_ov)
         deallocate (ints%b_ov)
      end if
      if (allocated(ints%b_vv)) then
         if (ints%vv_mapped) then
            !$acc exit data delete(ints%b_vv)
         end if
         deallocate (ints%b_vv)
      end if
      ! COLLECTIVE over the node when the shared store is open (every rank of the node calls `release`); a no-op otherwise
      call rccsd_vvstore_close(ints%vv_store)
      ints%vv_mapped = .true.
      ints%oo_mapped = .true.
      if (allocated(ints%eps_o)) then
         !$acc exit data delete(ints%eps_o)
         deallocate (ints%eps_o)
      end if
      if (allocated(ints%eps_v)) then
         !$acc exit data delete(ints%eps_v)
         deallocate (ints%eps_v)
      end if
      ints%own_cols = .false.
      ints%ooov_own = .false.
      ints%own = trc_rccsd_dslab_t()
      ints%no = 0
      ints%nv = 0
      ints%naux = 0
      ints%nfrozen = 0
      ints%stamp = 0
      ints%seconds = 0.0_dp
      ints%flops = 0_int64
   end subroutine rccsd_ints_release

   subroutine rccsd_ints_cols(ints, sl, f1, c1, f2, nvc)
      !! How a reader indexes the last index of `ints%ovov` and `ints%oovv` for the columns of the slab `sl`: the triple
      !! (f1, c1, f2) `rccsd_slab_virtual` turns a local column into a column of the array with, and `nvc`, the array's last
      !! extent (what a kernel declares its dummy with). Whole arrays: the slab's own triple and v, the column is the virtual.
      !! `own_cols`: the arrays hold the slab's columns only, so the column is the local one, (1, ncol, 1) maps it to itself
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_dslab_t), intent(in) :: sl
      integer, intent(out) :: f1, c1, f2, nvc

      if (ints%own_cols) then
         f1 = 1
         c1 = sl%ncol
         f2 = 1
         nvc = sl%ncol
      else
         f1 = sl%first1
         c1 = sl%count1
         f2 = sl%first2
         nvc = ints%nv
      end if
   end subroutine rccsd_ints_cols

   subroutine rccsd_ints_ooov_cols(ints, sl, f1, c1, f2, nvc)
      !! `rccsd_ints_cols` for `ints%ooov`. With `ooov_own` the array holds the slab's columns and a local column maps to
      !! itself; otherwise it is whole and the slab's own triple and v say which virtual a local column is
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_dslab_t), intent(in) :: sl
      integer, intent(out) :: f1, c1, f2, nvc

      if (ints%ooov_own) then
         f1 = 1
         c1 = sl%ncol
         f2 = 1
         nvc = sl%ncol
      else
         f1 = sl%first1
         c1 = sl%count1
         f2 = sl%first2
         nvc = ints%nv
      end if
   end subroutine rccsd_ints_ooov_cols

   function rccsd_ints_peak_bytes(b, aux, nblk, no, nv, tile_rows, ncol) result(peak)
      !! Device bytes the largest stage of `build` holds at once: the orbitals, then with the fitted factors (b_oo,
      !! b_ov, b_vv) the metric (jm, and jmc and the fold's intermediate while the Cartesian one is
      !! transformed), then jm with the batch of 3c integrals and their half transform (and the Cartesian batch when
      !! the auxiliary basis is spherical) for the largest block of auxiliary shells
      !! the loop of `build` takes, then the factors with the four rank-four blocks.
      !! With `tile_rows` above 0 (the streamed build) b_vv is not on the device: the factors are b_oo and b_ov, the aux loop
      !! also holds a staging tile of nv tile_rows npmax doubles, the solve one tile of nv tile_rows naux doubles with the
      !! (ij|ab) block, and the last stage the four blocks without b_vv. Mapping b_vv afterwards (`map_vv`) is not part of it.
      !! With `ncol` (the slab route, `own_cols`) ovov and oovv are the o^2 v ncol doubles of the rank's own columns each, not
      !! o^2 v^2.
      type(trc_basis_t), intent(in) :: b, aux
      integer, intent(in) :: nblk, no, nv, tile_rows
      integer, intent(in), optional :: ncol
      integer(int64) :: peak

      integer :: s0, s1, p0, p0c, np, npc, npmax, npcmax, nao, nact, naux, naux_c
      integer(int64) :: fixed, blocks, cact, nao8, nact8, naux8, no8, nv8, stage_start, stage_metric, stage_3c, stage_blocks
      integer(int64) :: stage_solve, stage_vv, ocols

      nao = b%nao
      nact = no + nv
      naux_c = aux%nao
      naux = merge(aux%nao_sph, aux%nao, aux%spherical)
      ocols = nv
      if (present(ncol)) ocols = ncol
      nao8 = nao
      nact8 = nact
      naux8 = naux
      no8 = no
      nv8 = nv
      ! the block sizes the loop of `build` will take
      npmax = 0
      npcmax = 0
      s0 = 1
      do while (s0 <= aux%nshell)
         call rccsd_ints_next_block(aux, nblk, s0, s1, p0, np, p0c, npc)
         npmax = max(npmax, np)
         npcmax = max(npcmax, npc)
         s0 = s1 + 1
      end do
      ! eps and the fitted blocks stay; cact (the active orbitals in the Cartesian space) lives until the solves
      fixed = 8_int64*(no8 + nv8)
      blocks = 8_int64*naux8*(no8*no8 + no8*nv8 + nv8*nv8)
      cact = 8_int64*nao8*nact8
      stage_start = fixed + cact
      if (b%spherical) stage_start = stage_start + 8_int64*b%nao_sph*nact8  ! csph, while cact is made
      stage_metric = fixed + cact + blocks + 8_int64*naux8*naux8
      ! jmc, and the column-folded intermediate `sph_metric_cart_to_sph` maps while jm and jmc are both mapped
      if (aux%spherical) stage_metric = stage_metric + 8_int64*naux_c*naux_c + 8_int64*naux_c*naux8
      stage_3c = fixed + cact + blocks + 8_int64*naux8*naux8 + 8_int64*(nao8*nao8*npmax + nact8*nao8*npmax)
      if (aux%spherical) stage_3c = stage_3c + 8_int64*nao8*nao8*npcmax
      stage_blocks = fixed + blocks + 8_int64*(no8**4 + no8**3*ocols + 2_int64*no8*no8*nv8*ocols)
      if (tile_rows > 0) then
         ! no b_vv on the device: take its bytes out of every stage that held it, add the staging and the solve's tile
         stage_vv = 8_int64*naux8*nv8*nv8
         stage_metric = stage_metric - stage_vv
         stage_3c = stage_3c - stage_vv + 8_int64*nv8*tile_rows*npmax
         stage_solve = fixed + blocks - stage_vv + 8_int64*naux8*naux8 + 8_int64*nv8*tile_rows*naux8 + &
                       8_int64*no8*no8*nv8*ocols
         stage_blocks = stage_blocks - stage_vv
         peak = max(stage_start, stage_metric, stage_3c, stage_solve, stage_blocks)
      else
         peak = max(stage_start, stage_metric, stage_3c, stage_blocks)
      end if
   end function rccsd_ints_peak_bytes

   function rccsd_ints_fit_peak_bytes(b, aux, nblk, nact, fixed, factors, blocks) result(peak)
      !! Device bytes the largest stage of a build holds at once: `fixed` (bytes held throughout: the orbital
      !! energies) and the active orbitals (cact, and csph while a spherical set is folded), then with the fitted
      !! factors (`factors` bytes) the metric (jm, and jmc and the fold's intermediate while the Cartesian one is
      !! transformed), then jm with the batch of 3c integrals and their half transform (and the Cartesian batch when
      !! the auxiliary basis is spherical) for the largest block of auxiliary shells `rccsd_ints_fit` takes, then the
      !! factors with the dense rank-four blocks (`blocks` bytes). `nact` counts the active orbitals of every spin
      !! the build transforms (they sit side by side in cact and in the half transform).
      type(trc_basis_t), intent(in) :: b, aux
      integer, intent(in) :: nblk, nact
      integer(int64), intent(in) :: fixed, factors, blocks
      integer(int64) :: peak

      integer :: s0, s1, p0, np, p0c, npc, npmax, npcmax
      integer(int64) :: cact, nao8, nact8, naux8, naux_c8, stage_start, stage_metric, stage_3c, stage_blocks

      nao8 = b%nao
      nact8 = nact
      naux_c8 = aux%nao
      naux8 = merge(aux%nao_sph, aux%nao, aux%spherical)
      ! the block sizes the loop of `rccsd_ints_fit` will take
      npmax = 0
      npcmax = 0
      s0 = 1
      do while (s0 <= aux%nshell)
         call rccsd_ints_next_block(aux, nblk, s0, s1, p0, np, p0c, npc)
         npmax = max(npmax, np)
         npcmax = max(npcmax, npc)
         s0 = s1 + 1
      end do
      ! the orbital energies and the fitted factors stay; cact (the active orbitals in the Cartesian space) lives
      ! until the solves
      cact = 8_int64*nao8*nact8
      stage_start = fixed + cact
      if (b%spherical) stage_start = stage_start + 8_int64*b%nao_sph*nact8  ! csph, while cact is made
      stage_metric = fixed + cact + factors + 8_int64*naux8*naux8
      ! jmc, and the column-folded intermediate `sph_metric_cart_to_sph` maps while jm and jmc are both mapped
      if (aux%spherical) stage_metric = stage_metric + 8_int64*naux_c8*naux_c8 + 8_int64*naux_c8*naux8
      stage_3c = fixed + cact + factors + 8_int64*naux8*naux8 + 8_int64*(nao8*nao8*npmax + nact8*nao8*npmax)
      if (aux%spherical) stage_3c = stage_3c + 8_int64*nao8*nao8*npcmax
      stage_blocks = fixed + factors + blocks
      peak = max(stage_start, stage_metric, stage_3c, stage_blocks)
   end function rccsd_ints_fit_peak_bytes

   subroutine rccsd_ints_next_block(aux, nblk, s0, s1, p0, np, p0c, npc)
      !! The block of auxiliary shells that starts at shell `s0`: shells s0..s1 hold at most `nblk` Cartesian
      !! functions (and at least one shell); it starts at function `p0` of the (spherical, when the basis is) fitted
      !! index and holds `np` of them, `p0c` and `npc` in the Cartesian count
      type(trc_basis_t), intent(in) :: aux
      integer, intent(in) :: nblk, s0
      integer, intent(out) :: s1, p0, np, p0c, npc

      integer :: ish

      s1 = s0
      do ish = s0 + 1, aux%nshell
         if (aux%sh_ao(ish) + ncart(aux%sh_l(ish)) - aux%sh_ao(s0) > nblk) exit
         s1 = ish
      end do
      p0c = aux%sh_ao(s0)
      npc = aux%sh_ao(s1) + ncart(aux%sh_l(s1)) - p0c
      if (aux%spherical) then
         p0 = aux%sh_ao_sph(s0)
         np = sum(2*aux%sh_l(s0:s1) + 1)
      else
         p0 = p0c
         np = npc
      end if
   end subroutine rccsd_ints_next_block

   function rccsd_ints_next_stamp() result(stamp)
      !! A new build stamp, shared by the restricted and the unrestricted integrals so that no two builds of either
      !! carry the same one
      integer :: stamp
      build_counter = build_counter + 1
      stamp = build_counter
   end function rccsd_ints_next_stamp

   subroutine rccsd_ints_piece_on(la, tag, k, tc)
      !! Opens piece `k` of a build: once the device is idle the clock starts and the NVTX range "<tag>: <row name>"
      !! opens, as a step table's `step_on` does (a build cannot take the driver's table)
      type(trc_linalg_t), intent(in) :: la
      character(len=*), intent(in) :: tag
      integer, intent(in) :: k
      type(timer_type), intent(out) :: tc

      call la%sync()
      call tc%start()
      call profiler_start(tag//": "//trim(adjustl(RCCSD_STEP_NAME(k))), nvtx_only=.true.)
   end subroutine rccsd_ints_piece_on

   subroutine rccsd_ints_piece_off(seconds, flops, la, tag, k, tc, f)
      !! Closes piece `k` after the same sync and adds its time and the flops `f` it executed to `seconds(k)` and
      !! `flops(k)` (a build's own per-piece arrays)
      real(dp), intent(inout) :: seconds(RCCSD_ST_METRIC:RCCSD_ST_BLOCKS)
      integer(int64), intent(inout) :: flops(RCCSD_ST_METRIC:RCCSD_ST_BLOCKS)
      type(trc_linalg_t), intent(in) :: la
      character(len=*), intent(in) :: tag
      integer, intent(in) :: k
      type(timer_type), intent(in) :: tc
      integer(int64), intent(in) :: f

      call la%sync()
      seconds(k) = seconds(k) + tc%get_elapsed_time()
      flops(k) = flops(k) + f
      call profiler_stop(tag//": "//trim(adjustl(RCCSD_STEP_NAME(k))))
   end subroutine rccsd_ints_piece_off

   subroutine piece_on(la, k, tc)
      !! `rccsd_ints_piece_on` with the closed-shell tag, for the pieces of `build`
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: k
      type(timer_type), intent(out) :: tc

      call rccsd_ints_piece_on(la, "rccsd", k, tc)
   end subroutine piece_on

   subroutine piece_off(ints, la, k, tc, flops)
      !! `rccsd_ints_piece_off` into the type's own per-piece arrays, with the closed-shell tag
      class(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: k
      type(timer_type), intent(in) :: tc
      integer(int64), intent(in) :: flops

      call rccsd_ints_piece_off(ints%seconds, ints%flops, la, "rccsd", k, tc, flops)
   end subroutine piece_off

   subroutine rccsd_ints_check(b, aux, cmo, eps, opts, error)
      !! Every refusal, before anything is allocated or mapped
      type(trc_basis_t), intent(in) :: b, aux
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_ints_options_t), intent(in) :: opts
      type(error_t), intent(inout) :: error

      integer :: nmo, nalpha, nbeta, nfrozen

      nmo = merge(b%nao_sph, b%nao, b%spherical)
      nalpha = opts%nalpha
      nbeta = opts%nbeta
      nfrozen = opts%nfrozen
      if (opts%has_ecp) then
         call error%set(ERROR_VALIDATION, "trc_rccsd_ints: an ECP is not supported")
         return
      end if
      if (nalpha /= nbeta) then
         call error%set(ERROR_VALIDATION, "trc_rccsd_ints: an open shell is not supported, nalpha /= nbeta")
         return
      end if
      if (nfrozen < 0 .or. nfrozen > nalpha) then
         call error%set(ERROR_VALIDATION, "trc_rccsd_ints: the frozen-core count must lie between 0 and nocc")
         return
      end if
      if (nalpha - nfrozen < 1) then
         call error%set(ERROR_VALIDATION, "trc_rccsd_ints: no active occupied orbital to correlate")
         return
      end if
      if (nmo - nalpha < 1) then
         call error%set(ERROR_VALIDATION, "trc_rccsd_ints: no virtual orbital to correlate")
         return
      end if
      if (size(cmo, 1) /= nmo .or. size(cmo, 2) /= nmo .or. size(eps) /= nmo) then
         call error%set(ERROR_VALIDATION, "trc_rccsd_ints: the orbitals are not sized by the basis's own space "// &
                        "(spherical count for a spherical basis)")
         return
      end if
      if (maxval(b%sh_l) > DF_LMAX) then
         call error%set(ERROR_VALIDATION, "trc_rccsd_ints: the orbital basis carries angular momentum above "// &
                        "what the density-fitting kernels were generated for (gen_df.py --lmax)")
         return
      end if
      if (maxval(aux%sh_l) > DF_LMAX_AUX) then
         call error%set(ERROR_VALIDATION, "trc_rccsd_ints: the auxiliary basis carries angular momentum above "// &
                        "what the density-fitting kernels were generated for (gen_df.py --lmax-aux)")
         return
      end if
   end subroutine rccsd_ints_check

   subroutine build_precheck(b, aux, cmo, eps, opts, nct, status)
      !! Everything `build` can refuse before it allocates or maps anything, on this rank: the inputs (`rccsd_ints_check`),
      !! a shared store without the stream, a row of (vv|P) or a first extent above a default-integer index, and the build's
      !! own device-memory check, the largest set of arrays it holds at once (a refusal leaves the type empty, as the others
      !! do; the later stages check their own). `nct` is the rows c per tile of the streamed build (0 when it does not stream).
      !! No collective call: a shared build agrees the outcome over the ranks itself, before the window is opened.
      type(trc_basis_t), intent(in) :: b, aux
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_ints_options_t), intent(in) :: opts
      integer, intent(out) :: nct
      type(error_t), intent(inout) :: status

      integer :: no, nv, naux
      logical :: stream
      character(len=:), allocatable :: how

      nct = 0
      call rccsd_ints_check(b, aux, cmo, eps, opts, status)
      if (status%has_error()) return
      no = opts%nalpha - opts%nfrozen
      nv = merge(b%nao_sph, b%nao, b%spherical) - opts%nalpha
      naux = merge(aux%nao_sph, aux%nao, aux%spherical)
      stream = opts%vv_stream
      if (opts%vv_shared .and. .not. stream) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_ints: the shared (vv|P) store is the streamed build's: vv_shared needs "// &
                         "vv_stream")
         return
      end if
      if (stream) then
         if (int(nv, int64)*naux > int(huge(0_int32), int64)) then
            call status%set(ERROR_VALIDATION, "trc_rccsd_ints: the streamed build needs a row of (vv|P) (v naux = "// &
                            to_string(int(nv, int64)*naux)//" numbers) below 2^31-1 for the default-integer index")
            return
         end if
         if (opts%vv_shared .and. .not. rccsd_vvstore_dims_ok(nv, naux)) then
            call status%set(ERROR_VALIDATION, "trc_rccsd_ints: the shared (vv|P) store needs v^2 ("// &
                            to_string(int(nv, int64)*nv)//") below 2^31-1 for the default-integer index")
            return
         end if
         nct = rccsd_vvtile_rows(nv, naux, opts%vv_tile)
      end if
      if (opts%own_cols) then
         ! the readers of the slabs index o^2 v ncol (ovov, oovv) with default integers
         if (int(no, int64)*no*nv*opts%own%ncol > int(huge(0_int32), int64)) then
            call status%set(ERROR_VALIDATION, "trc_rccsd_ints: the rank's slab of (ia|jb) and (ij|ab), o^2 v x "// &
                            to_string(opts%own%ncol)//" columns = "//to_string(int(no, int64)*no*nv*opts%own%ncol)// &
                            " elements, is above 2^31-1 (default-integer kernel index): add ranks, which narrows the slab")
            return
         end if
      end if
      how = ""
      if (stream) how = ", (vv|P) streamed in tiles of "//to_string(nct)//" rows"
      if (.not. device_memory_fits(status, "trc_rccsd_ints: the fitted integral blocks (o "//to_string(no)//", v "// &
                                   to_string(nv)//", "//to_string(naux)//" auxiliary functions"// &
                                   how//")", &
                                   rccsd_ints_peak_bytes(b, aux, merge(opts%aux_block, aux%nao, opts%aux_block > 0), no, nv, &
                                                         nct, merge(opts%own%ncol, nv, opts%own_cols)))) return
   end subroutine build_precheck

   subroutine block_gemms(ints, la, stream, flops)
      !! The rank-four blocks of the build from the fitted factors, one GEMM each, into the arrays `build` allocated and mapped;
      !! `flops` the GEMMs' 2 m n k. oovv is not formed here when `stream` (the tiles of the solve did it). With `own_cols`
      !! ovov and oovv are the runs of the rank's own virtuals only: ovov(:,:,:,b) = b_ov b_ov(rows (j,b))^T, the rows (j,b) of a
      !! run contiguous in b_ov, and oovv(:,:,:,b) = b_oo b_vv(rows (a,b))^T, the rows of a run contiguous in b_vv
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in) :: stream
      integer(int64), intent(out) :: flops

      integer :: no, nv, naux, k, nrun
      integer :: ofirst(2), ocount(2), ocol0(2)

      no = ints%no
      nv = ints%nv
      naux = ints%naux
      call la%gemm("N", "T", no*no, no*no, naux, 1.0_dp, ints%b_oo, no*no, ints%b_oo, no*no, 0.0_dp, ints%oooo, no*no)
      flops = rccsd_steps_gemm_flops(no*no, no*no, naux)
      if (.not. ints%own_cols) then
         call la%gemm("N", "T", no*no, no*nv, naux, 1.0_dp, ints%b_oo, no*no, ints%b_ov, no*nv, 0.0_dp, ints%ooov, no*no)
         flops = flops + rccsd_steps_gemm_flops(no*no, no*nv, naux)
         if (.not. stream) then
            call la%gemm("N", "T", no*no, nv*nv, naux, 1.0_dp, ints%b_oo, no*no, ints%b_vv, nv*nv, 0.0_dp, ints%oovv, no*no)
            flops = flops + rccsd_steps_gemm_flops(no*no, nv*nv, naux)
         end if
         call la%gemm("N", "T", no*nv, no*nv, naux, 1.0_dp, ints%b_ov, no*nv, ints%b_ov, no*nv, 0.0_dp, ints%ovov, no*nv)
         flops = flops + rccsd_steps_gemm_flops(no*nv, no*nv, naux)
         return
      end if
      call ints%own%merged(nrun, ofirst, ocount, ocol0)
      do k = 1, nrun
         ! ooov(:,:,:,b) = b_oo b_ov(rows (l,b))^T: the columns (l,b) of a run are contiguous rows of b_ov
         call la%gemm("N", "T", no*no, no*ocount(k), naux, 1.0_dp, ints%b_oo, no*no, ints%b_ov(1 + no*(ofirst(k) - 1), 1), &
                      no*nv, 0.0_dp, ints%ooov(1, 1, 1, 1 + ocol0(k)), no*no)
         flops = flops + rccsd_steps_gemm_flops(no*no, no*ocount(k), naux)
         call la%gemm("N", "T", no*nv, no*ocount(k), naux, 1.0_dp, ints%b_ov, no*nv, ints%b_ov(1 + no*(ofirst(k) - 1), 1), &
                      no*nv, 0.0_dp, ints%ovov(1, 1, 1, 1 + ocol0(k)), no*nv)
         flops = flops + rccsd_steps_gemm_flops(no*nv, no*ocount(k), naux)
         if (stream) cycle
         call la%gemm("N", "T", no*no, nv*ocount(k), naux, 1.0_dp, ints%b_oo, no*no, ints%b_vv(1 + nv*(ofirst(k) - 1), 1), &
                      nv*nv, 0.0_dp, ints%oovv(1, 1, 1, 1 + ocol0(k)), no*no)
         flops = flops + rccsd_steps_gemm_flops(no*no, nv*ocount(k), naux)
      end do
   end subroutine block_gemms

   subroutine tile_oovv(ints, la, nrow, c0, vtile, flops)
      !! The (ij|ab) columns of one tile of the streamed build: oovv(:,:,:,c0:c0+nrow-1) = B_oo tile^T (the columns of the
      !! (o o, v v) matrix are the rows of the tile) for a whole array; with `own_cols` only the part of each of the rank's
      !! runs of virtuals that lies in the tile, into the run's local columns. `flops`: what the GEMMs did
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: nrow, c0
      real(dp), intent(in) :: vtile(*)
      integer(int64), intent(out) :: flops

      integer :: no, nv, naux, k, nrun, lo, hi
      integer :: vfirst(2), vcount(2), col0(2)

      no = ints%no
      nv = ints%nv
      naux = ints%naux
      flops = 0_int64
      if (.not. ints%own_cols) then
         ! oovv(:,:,:,c0:c1) = B_oo tile^T: the columns c0..c1 of the (o o, v v) matrix are these rows
         call la%gemm("N", "T", no*no, nv*nrow, naux, 1.0_dp, ints%b_oo, no*no, vtile, nv*nrow, 0.0_dp, &
                      ints%oovv(1, 1, 1, c0), no*no)
         flops = rccsd_steps_gemm_flops(no*no, nv*nrow, naux)
         return
      end if
      call ints%own%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         lo = max(vfirst(k), c0)
         hi = min(vfirst(k) + vcount(k) - 1, c0 + nrow - 1)
         if (lo > hi) cycle
         call la%gemm("N", "T", no*no, nv*(hi - lo + 1), naux, 1.0_dp, ints%b_oo, no*no, vtile(1 + nv*(lo - c0)), nv*nrow, &
                      0.0_dp, ints%oovv(1, 1, 1, 1 + col0(k) + lo - vfirst(k)), no*no)
         flops = flops + rccsd_steps_gemm_flops(no*no, nv*(hi - lo + 1), naux)
      end do
   end subroutine tile_oovv

   function tile_has_own(ints, nrow, c0) result(has)
      !! Whether `tile_oovv` does anything with the tile c0..c0+nrow-1: always for a whole oovv, with `own_cols` when one of
      !! the rank's own virtuals is in it. A tile without one is not read from the store nor sent to the device
      type(trc_rccsd_ints_t), intent(in) :: ints
      integer, intent(in) :: nrow, c0
      logical :: has

      integer :: k, nrun
      integer :: vfirst(2), vcount(2), col0(2)

      has = .not. ints%own_cols
      if (has) return
      call ints%own%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         has = has .or. max(vfirst(k), c0) <= min(vfirst(k) + vcount(k), c0 + nrow) - 1
      end do
   end function tile_has_own

   subroutine agree_dealing(comm, vals, text)
      !! Collective over `comm`. Blank `text` when every entry of `vals` is the same number on every rank, else the first entry
      !! that is not, by name, with its smallest and largest value: the same text on every rank.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: vals(:)
      character(len=*), intent(out) :: text

      integer, parameter :: NDEAL = 7  !! the numbers `agree_dealing` compares
      character(len=*), parameter :: NAMES(NDEAL) = [character(len=44) :: "virtual orbitals", "active occupied orbitals", &
                                                  "auxiliary functions", "rows of a tile of (vv|P) (c_tile)", &
                                                  "auxiliary functions per block (aux_block)", "auxiliary shells", &
                                                  "functions of the largest block"]
      integer(int32) :: lohi(2*size(vals))
      integer :: k, n

      n = size(vals)
      lohi(1:n) = int(vals, int32)
      lohi(n + 1:2*n) = -int(vals, int32)
      call rccsd_mpi_min_ints(comm, lohi)
      text = ""
      do k = 1, n
         if (lohi(k) /= -lohi(n + k)) then
            text = "trc_rccsd_ints: the shared (vv|P) build deals its work by the "//trim(NAMES(k))//", which differs between "// &
                   "ranks (from "//to_string(int(lohi(k)))//" to "//to_string(int(-lohi(n + k)))//"): every rank must be given "// &
                   "the same"
            return
         end if
      end do
   end subroutine agree_dealing

   subroutine rccsd_ints_build(ints, b, aux, pl, cmo, eps, la, opts)
      !! Builds every block from the RHF orbitals. `cmo` (nmo, nmo) and `eps` (nmo) come from the SCF,
      !! occupied first, in the space of the basis (the SPHERICAL count for a spherical basis: no
      !! cartesian padding as `trc_rimp2_run` needs). The basis and pair list are device-resident
      !! as the SCF leaves them; `la` belongs to the caller, who releases it.
      !! Success or refusal is reported in `ints%status` (a refusal leaves the type empty).
      class(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_ints_options_t), intent(in) :: opts

      integer :: nalpha, nfrozen, nao, nmo, no, nv, nact, naux, naux_c, nblk, s0, s1, p0, np, p0c, npc
      real(dp), allocatable :: jm(:, :), jmc(:, :), tens(:, :, :), tcart3(:, :, :), half(:, :, :)
      real(dp), allocatable :: cact(:, :)
      type(trc_basis_t) :: aux_subset
      type(trc_gemm_batch_t) :: shape
      type(timer_type) :: tc
      real(dp), allocatable :: xvv(:), vtile(:)
      integer :: nct, c0, nrow, npmax, npcmax, ncolo
      logical :: stream, mapped, shared, failed, anyone
      integer :: ipair, itile, npairs
      integer(int64) :: bflops
      character(len=RCCSD_MPI_TEXT_LEN) :: text
      type(vv_block_t) :: aux_part

      call ints%release()
      call ints%status%clear()
      ledger_live = 0_int64
      ledger_peak = 0_int64
      shared = opts%vv_shared
      call build_precheck(b, aux, cmo, eps, opts, nct, ints%status)
      if (shared) then
         ! Every rank takes part in ONE agreement before the window is opened: a rank refused here (its memory, a row that
         ! is too long, the caller's own refusal) makes every rank refuse with the lowest such rank's reason, so no rank is
         ! left in the collective open. After it nothing below returns early.
         failed = ints%status%has_error() .or. len_trim(opts%refused) > 0
         text = ""
         if (failed) text = trim(opts%refused)
         if (ints%status%has_error()) text = ints%status%get_message()
         if (failed .and. len_trim(text) == 0) text = "trc_rccsd_ints: the shared (vv|P) build was refused"
         anyone = rccsd_mpi_agree_text(opts%comm, text, failed)
         if (anyone) then
            call ints%status%clear()
            call ints%status%set(ERROR_VALIDATION, trim(text))
            return
         end if
         ! What defines the dealing must be the same number on every rank, or the ranks deal different work and read other
         ! ranks' tiles at the wrong places: one more agreement (the same outcome on every rank), still before the open
         nblk = aux%nao
         if (opts%aux_block > 0) nblk = opts%aux_block
         call aux_block_sizes(aux, nblk, npmax, npcmax)
         call agree_dealing(opts%comm, [merge(b%nao_sph, b%nao, b%spherical) - opts%nalpha, opts%nalpha - opts%nfrozen, &
                                        merge(aux%nao_sph, aux%nao, aux%spherical), nct, nblk, aux%nshell, npmax], text)
         if (len_trim(text) > 0) then
            call ints%status%set(ERROR_VALIDATION, trim(text))
            return
         end if
      else if (ints%status%has_error()) then
         return
      end if
      nalpha = opts%nalpha
      nfrozen = opts%nfrozen
      stream = opts%vv_stream
      no = nalpha - nfrozen
      nv = merge(b%nao_sph, b%nao, b%spherical) - nalpha
      nblk = aux%nao
      if (opts%aux_block > 0) nblk = opts%aux_block

      ! Nothing below can return early: every `enter data` has its `exit data`
      ! before the routine ends. The kernels and library calls stop the program
      ! on their own failures (a metric that is not positive definite, an
      ! integral class the build lacks).
      nao = b%nao
      nmo = merge(b%nao_sph, b%nao, b%spherical)
      no = nalpha - nfrozen
      nv = nmo - nalpha
      nact = no + nv
      naux_c = aux%nao
      naux = merge(aux%nao_sph, aux%nao, aux%spherical)
      nblk = naux_c
      if (opts%aux_block > 0) nblk = opts%aux_block
      ints%no = no
      ints%nv = nv
      ints%naux = naux
      ints%nfrozen = nfrozen

      allocate (ints%eps_o(no), ints%eps_v(nv))
      ints%eps_o = eps(nfrozen + 1:nalpha)
      ints%eps_v = eps(nalpha + 1:nmo)
      !$acc enter data copyin(ints%eps_o, ints%eps_v)
      call ledger_add(8_int64*(no + nv))

      ! Active orbitals in the Cartesian AO space the 3c kernels work in,
      ! occupied then virtual: columns 1:no and no+1:nact.
      allocate (cact(nao, nact))
      call rccsd_ints_active_cart(b, nact, cmo(:, nfrozen + 1:nmo), cact)
      call ledger_add(8_int64*nao*nact)
      if (b%spherical) call ledger_transient(8_int64*nmo*nact)  ! csph, alive only inside the fold

      allocate (ints%b_oo(no*no, naux), ints%b_ov(no*nv, naux))
      ! Touch the host mirror before the closing `update self` writes it (why: at the rank-four blocks).
      ints%b_oo = 0.0_dp
      ints%b_ov = 0.0_dp
      if (shared) then
         ! the node's one host copy: collective (the node split, the window, the zero of its owner, one sync). Every rank
         ! got here together, past the agreement above
         call rccsd_vvstore_open(ints%vv_store, opts%comm, nv, naux, split=opts%vv_split, node_color=opts%node_color)
      else
         allocate (ints%b_vv(nv*nv, naux))
         ints%b_vv = 0.0_dp
      end if
      if (stream) then
         ! b_vv stays on the host until the solve has made it: only b_oo and b_ov are on the device
         !$acc enter data create(ints%b_oo, ints%b_ov)
         ints%vv_mapped = .false.
         call ledger_add(8_int64*naux*(int(no, int64)*no + int(no, int64)*nv))
      else
         !$acc enter data create(ints%b_oo, ints%b_ov, ints%b_vv)
         call ledger_add(8_int64*naux*(int(no, int64)*no + int(no, int64)*nv + int(nv, int64)*nv))
      end if

      ! The metric and its Cholesky factor, L in the lower triangle.
      call la%init(naux)
      call piece_on(la, RCCSD_ST_METRIC, tc)
      allocate (jm(naux, naux))
      !$acc enter data create(jm)
      call ledger_add(8_int64*naux*naux)
      if (aux%spherical) then
         allocate (jmc(naux_c, naux_c))
         !$acc enter data create(jmc)
         call ledger_add(8_int64*naux_c*naux_c)
         call trc_df_2c(aux, jmc)
         ! the folded intermediate of the Cartesian-to-spherical map, alive only inside it
         call ledger_transient(8_int64*naux_c*naux)
         call sph_metric_cart_to_sph(aux, la, jmc, jm)
         !$acc exit data delete(jmc)
         deallocate (jmc)
         call ledger_add(-8_int64*naux_c*naux_c)
      else
         call trc_df_2c(aux, jm)
      end if
      call piece_off(ints, la, RCCSD_ST_METRIC, tc, 0_int64)
      call piece_on(la, RCCSD_ST_CHOLESKY, tc)
      call la%potrf(naux, jm, naux)
      call piece_off(ints, la, RCCSD_ST_CHOLESKY, tc, rccsd_steps_potrf_flops(naux))

      ! X(pq, P) = sum_mu,nu C(mu,p) (mu nu|P) C(nu,q) for the three blocks,
      ! a block of auxiliary shells at a time.
      if (stream) then
         call aux_block_sizes(aux, nblk, npmax, npcmax)
         allocate (xvv(int(nv, int64)*nct*npmax))
         !$acc enter data create(xvv)
         call ledger_add(8_int64*nv*nct*npmax)
      end if
      s0 = 1
      ipair = 0
      do while (s0 <= aux%nshell)
         call rccsd_ints_next_block(aux, nblk, s0, s1, p0, np, p0c, npc)
         call aux%subset(s0, s1, aux_subset)
         call aux_subset%to_device()
         allocate (tens(nao, nao, np), half(nact, nao, np))
         !$acc enter data create(tens, half)
         call ledger_add(8_int64*nao*nao*np + 8_int64*nact*nao*np)
         call piece_on(la, RCCSD_ST_3C, tc)
         if (aux%spherical) then
            allocate (tcart3(nao, nao, npc))
            !$acc enter data create(tcart3)
            call ledger_add(8_int64*nao*nao*npc)
            call trc_df_3c(b, pl, aux_subset, tcart3)
            call sph_aux3c_to_sph(aux_subset, nao, tcart3, tens, la)
            !$acc exit data delete(tcart3)
            deallocate (tcart3)
            call ledger_add(-8_int64*nao*nao*npc)
         else
            call trc_df_3c(b, pl, aux_subset, tens)
         end if
         call piece_off(ints, la, RCCSD_ST_3C, tc, 0_int64)
         call piece_on(la, RCCSD_ST_HALF, tc)
         ! half(p, nu, P) = sum_mu C(mu, p) (mu nu|P), all active p at once
         call la%gemm("T", "N", nact, nao*np, nao, 1.0_dp, cact, nao, tens, nao, 0.0_dp, half, nact)
         ! then one strided batch over P per block: out(p, q, P) = sum_nu half(p, nu, P) C(nu, q)
         shape = trc_gemm_batch(no, no, nao, np, lda=nact, ldb=nao, ldc=no, &
                                sa=int(nact, int64)*nao, sb=0_int64, sc=int(no, int64)*no)
         call la%gemm_batched(shape, half, cact, ints%b_oo(1, p0))
         shape = trc_gemm_batch(no, nv, nao, np, lda=nact, ldb=nao, ldc=no, &
                                sa=int(nact, int64)*nao, sb=0_int64, sc=int(no, int64)*nv)
         call la%gemm_batched(shape, half, cact(1, no + 1), ints%b_ov(1, p0))
         ! Over the ranks of a node the (block, tile of rows) pairs of (vv|P) are dealt in turn: pair q is made and written by
         ! node rank mod(q, node size) alone (every rank has the half transform of every block, for its own b_oo and b_ov), so
         ! a run in one block of auxiliary functions is shared too. A private build is the one rank that does all of them.
         bflops = 0_int64
         if (stream) then
            aux_part = vv_block_t(no, nao, nact, np, p0, nct, size(xvv), 0, 1, 1, nv)
            if (shared) then
               aux_part%deal_rank = ints%vv_store%node_rank()
               aux_part%deal_size = ints%vv_store%node_size()
               aux_part%c_first = ints%vv_store%first_row()
               aux_part%c_last = ints%vv_store%last_row()
            end if
            call stage_vv_block(ints, la, half, cact, xvv, aux_part, ipair, bflops)
         else
            shape = trc_gemm_batch(nv, nv, nao, np, lda=nact, ldb=nao, ldc=nv, &
                                   sa=int(nact, int64)*nao, sb=0_int64, sc=int(nv, int64)*nv)
            call la%gemm_batched(shape, half(no + 1, 1, 1), cact(1, no + 1), ints%b_vv(1, p0))
         end if
         call piece_off(ints, la, RCCSD_ST_HALF, tc, rccsd_steps_gemm_flops(nact, nao*np, nao) + &
                        rccsd_steps_gemm_flops(no, no, nao, np) + rccsd_steps_gemm_flops(no, nv, nao, np) + &
                        merge(bflops, rccsd_steps_gemm_flops(nv, nv, nao, np), stream))
         !$acc exit data delete(tens, half)
         deallocate (tens, half)
         call ledger_add(-8_int64*nao*nao*np - 8_int64*nact*nao*np)
         call aux_subset%release()
         s0 = s1 + 1
      end do
      ! every column of (vv|P) is in the window: the writers' stores are published to the whole node (collective over it)
      if (shared) call rccsd_vvstore_sync(ints%vv_store)
      !$acc exit data delete(cact)
      deallocate (cact)
      call ledger_add(-8_int64*nao*nact)
      if (stream) then
         !$acc exit data delete(xvv)
         deallocate (xvv)
         call ledger_add(-8_int64*nv*nct*npmax)
      end if

      ! B = X L^-T: solve B L^T = X from the right.
      call piece_on(la, RCCSD_ST_TRSM, tc)
      call la%trsm("R", "L", "T", no*no, naux, 1.0_dp, jm, naux, ints%b_oo, no*no)
      call la%trsm("R", "L", "T", no*nv, naux, 1.0_dp, jm, naux, ints%b_ov, no*nv)
      if (.not. stream) call la%trsm("R", "L", "T", nv*nv, naux, 1.0_dp, jm, naux, ints%b_vv, nv*nv)
      call piece_off(ints, la, RCCSD_ST_TRSM, tc, rccsd_steps_trsm_flops(no*no, naux) + rccsd_steps_trsm_flops(no*nv, naux) + &
                     merge(0_int64, rccsd_steps_trsm_flops(nv*nv, naux), stream))

      ! (pq|rs) = sum_P B_pq,P B_rs,P. The rank-four destinations go to the
      ! GEMM by sequence association: no reshaping temporary.
      ncolo = nv
      if (opts%own_cols) ncolo = opts%own%ncol
      ints%own_cols = opts%own_cols
      if (opts%own_cols) ints%own = opts%own
      ints%ooov_own = opts%own_cols
      allocate (ints%oooo(no, no, no, no), ints%ooov(no, no, no, ncolo), ints%oovv(no, no, nv, ncolo))
      allocate (ints%ovov(no, nv, no, ncolo))
      ! The host pages must exist before the `update self` below. On a GH200 a
      ! pageable device-to-host copy into memory that was allocated but never
      ! touched faults the pages in from the GPU side: the 2.98 GB (ia|bc) of a
      ! (no 20, nv 265) run, when it was built here, took 10.6 s that way, 0.01 s
      ! once touched, while the touch itself costs 0.1 s on the host. An x86 host
      ! stages the copy and does not show it. Zero on the host, before the GEMMs:
      ! on the host build these arrays are the GEMM output itself.
      ints%oooo = 0.0_dp
      ints%ooov = 0.0_dp
      ints%oovv = 0.0_dp
      ints%ovov = 0.0_dp
      if (stream) then
         ! the streamed solve forms oovv a tile at a time, so it is mapped while the tiles pass; the other three after them
         !$acc enter data create(ints%oovv)
         call ledger_add(8_int64*no*no*nv*ncolo)
         allocate (vtile(int(nv, int64)*nct*naux))
         !$acc enter data create(vtile)
         call ledger_add(8_int64*nv*nct*naux)
         if (shared) then
            ! The solve is dealt over the ranks of the node by tile (row independent: each tile is gathered from the window,
            ! solved on this rank's device and scattered back, rows no other rank touches), published, and then every rank
            ! streams ALL the solved tiles once for its own oovv. The tile height and the BLAS are the private build's, so
            ! the window holds the same bits as the private array would. A split store has each node solve its own rows,
            ! in tiles that start at the node's first row: the BLAS may round those differently (2.9e-14 measured)
            itile = 0
            do c0 = ints%vv_store%first_row(), ints%vv_store%last_row(), nct
               nrow = min(nct, ints%vv_store%last_row() - c0 + 1)
               if (mod(itile, ints%vv_store%node_size()) == ints%vv_store%node_rank()) then
                  call rccsd_vvstore_gather(ints%vv_store, nrow, c0, vtile)
                  call la%sync()
                  !$acc update device(vtile(1:nv*nrow*naux))
                  call piece_on(la, RCCSD_ST_TRSM, tc)
                  call la%trsm("R", "L", "T", nv*nrow, naux, 1.0_dp, jm, naux, vtile, nv*nrow)
                  call piece_off(ints, la, RCCSD_ST_TRSM, tc, rccsd_steps_trsm_flops(nv*nrow, naux))
                  !$acc update self(vtile(1:nv*nrow*naux))
                  call rccsd_vvstore_scatter(ints%vv_store, nrow, c0, 1, naux, vtile)
               end if
               itile = itile + 1
            end do
            call rccsd_vvstore_sync(ints%vv_store)
            ! the last write is done: from here the readers may ask for the rows of the other nodes (collective over the run)
            call rccsd_vvstore_expose(ints%vv_store)
            do c0 = 1, nv, nct
               nrow = min(nct, nv - c0 + 1)
               if (.not. tile_has_own(ints, nrow, c0)) cycle
               call rccsd_vvstore_gather(ints%vv_store, nrow, c0, vtile)
               call la%sync()
               !$acc update device(vtile(1:nv*nrow*naux))
               call piece_on(la, RCCSD_ST_BLOCKS, tc)
               call tile_oovv(ints, la, nrow, c0, vtile, bflops)
               call piece_off(ints, la, RCCSD_ST_BLOCKS, tc, bflops)
            end do
         else
            do c0 = 1, nv, nct
               nrow = min(nct, nv - c0 + 1)
               call rccsd_vvtile_gather(nv, nrow, c0, naux, ints%b_vv, vtile)
               call la%sync()
               !$acc update device(vtile(1:nv*nrow*naux))
               call piece_on(la, RCCSD_ST_TRSM, tc)
               call la%trsm("R", "L", "T", nv*nrow, naux, 1.0_dp, jm, naux, vtile, nv*nrow)
               call piece_off(ints, la, RCCSD_ST_TRSM, tc, rccsd_steps_trsm_flops(nv*nrow, naux))
               call piece_on(la, RCCSD_ST_BLOCKS, tc)
               call tile_oovv(ints, la, nrow, c0, vtile, bflops)
               call piece_off(ints, la, RCCSD_ST_BLOCKS, tc, bflops)
               !$acc update self(vtile(1:nv*nrow*naux))
               call rccsd_vvtile_scatter(nv, nrow, c0, 1, naux, naux, vtile, ints%b_vv)
            end do
         end if
         !$acc exit data delete(vtile)
         deallocate (vtile)
         call ledger_add(-8_int64*nv*nct*naux)
      end if
      !$acc exit data delete(jm)
      deallocate (jm)
      call ledger_add(-8_int64*naux*naux)
      !$acc enter data create(ints%oooo, ints%ooov, ints%ovov)
      if (.not. stream) then
         !$acc enter data create(ints%oovv)
      end if
      call ledger_add(8_int64*(int(no, int64)**4 + int(no, int64)**3*ncolo + int(no, int64)*no*nv*ncolo))
      if (.not. stream) call ledger_add(8_int64*no*no*nv*ncolo)
      call piece_on(la, RCCSD_ST_BLOCKS, tc)
      call block_gemms(ints, la, stream, bflops)
      call piece_off(ints, la, RCCSD_ST_BLOCKS, tc, bflops)
      ! Into host pages already touched at allocation (why: at the rank-four blocks).
      !$acc update self(ints%b_oo, ints%b_ov, ints%oooo, ints%ooov, ints%oovv, ints%ovov)
      if (.not. stream) then
         !$acc update self(ints%b_vv)
      end if
      ints%oo_mapped = .true.
      ints%stamp = rccsd_ints_next_stamp()
      ! A streamed build leaves b_vv on the host only: the driver maps it (`map_vv`) for the runs whose iterations read it
      ! whole and leaves it off the device where they do not; `vv_why` is what a device reader that finds it so says.
      if (shared) then
         ints%vv_why = "the streamed (vv|P) is kept in the node's shared host window: a private copy is mapped only for "// &
                       "the readers that need it whole"
      else if (stream) then
         ints%vv_why = "the streamed (vv|P) is kept on the host: it is mapped only for the readers that need it whole"
      end if
   end subroutine rccsd_ints_build

   subroutine rccsd_ints_form_whole_ovov(ints, la, ok, why)
      !! After the iterations of the slab route: the rank's own columns of ovov and oovv are given back (`own_cols` ends) and the
      !! WHOLE ovov (o^2 v^2, host and device, the one GEMM b_ov b_ov^T) is formed from b_ov for the readers that sweep every
      !! column after the solve (the (T) gather of vm). oovv is not formed: nothing after the solve reads it. When the whole
      !! array does not fit the free device memory or the host, `ok` is false with the reason in `why`, ovov is NOT allocated
      !! and the (T) refuses ("not built"); the slabs are gone either way. A type that is not `own_cols` is left as it is.
      class(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_linalg_t), intent(in) :: la
      logical, intent(out) :: ok
      character(len=*), intent(out) :: why

      type(error_t) :: fit
      integer :: no, nv, st

      ok = .true.
      why = ""
      if (.not. ints%own_cols) return
      no = ints%no
      nv = ints%nv
      if (allocated(ints%oovv)) then
         !$acc exit data delete(ints%oovv)
         deallocate (ints%oovv)
      end if
      if (allocated(ints%ovov)) then
         !$acc exit data delete(ints%ovov)
         deallocate (ints%ovov)
      end if
      ints%own_cols = .false.
      ints%own = trc_rccsd_dslab_t()
      if (int(no, int64)*no*nv*nv > int(huge(0_int32), int64)) then
         ok = .false.
         why = "the whole (ia|jb) has more than 2^31-1 elements (default-integer kernel index)"
         return
      end if
      ok = device_memory_fits(fit, "trc_rccsd_ints: the whole (ia|jb) after the slab route", 8_int64*no*nv*no*nv)
      if (.not. ok) then
         why = fit%get_message()
         return
      end if
      allocate (ints%ovov(no, nv, no, nv), stat=st)
      if (st /= 0) then
         ok = .false.
         why = "the host allocation of the whole (ia|jb) failed"
         return
      end if
      ints%ovov = 0.0_dp
      !$acc enter data create(ints%ovov)
      call la%gemm("N", "T", no*nv, no*nv, ints%naux, 1.0_dp, ints%b_ov, no*nv, ints%b_ov, no*nv, 0.0_dp, ints%ovov, no*nv)
      call la%sync()
      !$acc update self(ints%ovov)
   end subroutine rccsd_ints_form_whole_ovov

   subroutine rccsd_ints_form_whole_ooov(ints, la, ok, why)
      !! After the iterations of the slab route: the rank's own columns of ooov are given back (`ooov_own` ends) and the WHOLE
      !! ooov (o^3 v, host and device, the one GEMM b_oo b_ov^T, 2 o^3 v naux flops) is formed for the readers that sweep every
      !! column after the solve (the (T)). When it does not fit the free device memory or the host, `ok` is false with the reason
      !! in `why`, ooov is NOT allocated and the (T) refuses ("not built"); the own columns are gone either way. A type whose
      !! ooov is whole is left as it is. Like `form_whole_ovov`, a rank that fails here fails alone: the caller makes the (T)'s
      !! agreement.
      class(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_linalg_t), intent(in) :: la
      logical, intent(out) :: ok
      character(len=*), intent(out) :: why

      type(error_t) :: fit
      integer :: no, nv, st

      ok = .true.
      why = ""
      if (.not. ints%ooov_own) return
      no = ints%no
      nv = ints%nv
      if (allocated(ints%ooov)) then
         !$acc exit data delete(ints%ooov)
         deallocate (ints%ooov)
      end if
      ints%ooov_own = .false.
      if (int(no, int64)*no*no*nv > int(huge(0_int32), int64)) then
         ok = .false.
         why = "the whole (ij|ka) has more than 2^31-1 elements (default-integer kernel index)"
         return
      end if
      ok = device_memory_fits(fit, "trc_rccsd_ints: the whole (ij|ka) after the slab route", 8_int64*no*no*no*nv)
      if (.not. ok) then
         why = fit%get_message()
         return
      end if
      allocate (ints%ooov(no, no, no, nv), stat=st)
      if (st /= 0) then
         ok = .false.
         why = "the host allocation of the whole (ij|ka) failed"
         return
      end if
      ints%ooov = 0.0_dp
      !$acc enter data create(ints%ooov)
      call la%gemm("N", "T", no*no, no*nv, ints%naux, 1.0_dp, ints%b_oo, no*no, ints%b_ov, no*nv, 0.0_dp, ints%ooov, no*no)
      call la%sync()
      !$acc update self(ints%ooov)
   end subroutine rccsd_ints_form_whole_ooov

   subroutine rccsd_ints_form_whole_oovv(ints, la, ok, why)
      !! The WHOLE oovv (o^2 v^2, host and device, one GEMM b_oo b_vv^T) formed from the factors, for a type whose `oovv` is
      !! not held (after `form_whole_ovov`): what a reader of the whole update needs after the slab route (the checks that run
      !! more iterations from the solve's state). Needs (vv|P) on the device (`vv_mapped`) and in `b_vv`. `ok` false with the
      !! reason in `why` when it is not, or does not fit; a type that holds an `oovv` is left as it is
      class(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_linalg_t), intent(in) :: la
      logical, intent(out) :: ok
      character(len=*), intent(out) :: why

      type(error_t) :: fit
      integer :: no, nv, st

      ok = .true.
      why = ""
      if (allocated(ints%oovv)) return
      no = ints%no
      nv = ints%nv
      if (.not. ints%oo_mapped) then
         ! the new oovv would be mapped while `oo_mapped` says the blocks are off: a later `map_oo` would enter it twice
         ok = .false.
         why = "(ij|kl), (ij|ka) and (ia|jb) are off the device (unmap_oo): map_oo first"
         return
      end if
      if (.not. allocated(ints%b_vv) .or. .not. ints%vv_mapped) then
         ok = .false.
         why = "(vv|P) is not held on the device"
         return
      end if
      if (int(no, int64)*no*nv*nv > int(huge(0_int32), int64)) then
         ok = .false.
         why = "the whole (ij|ab) has more than 2^31-1 elements (default-integer kernel index)"
         return
      end if
      ok = device_memory_fits(fit, "trc_rccsd_ints: the whole (ij|ab)", 8_int64*no*no*nv*nv)
      if (.not. ok) then
         why = fit%get_message()
         return
      end if
      allocate (ints%oovv(no, no, nv, nv), stat=st)
      if (st /= 0) then
         ok = .false.
         why = "the host allocation of the whole (ij|ab) failed"
         return
      end if
      ints%oovv = 0.0_dp
      !$acc enter data create(ints%oovv)
      call la%gemm("N", "T", no*no, nv*nv, ints%naux, 1.0_dp, ints%b_oo, no*no, ints%b_vv, nv*nv, 0.0_dp, ints%oovv, no*no)
      call la%sync()
      !$acc update self(ints%oovv)
   end subroutine rccsd_ints_form_whole_oovv

   subroutine rccsd_ints_map_vv(ints, ok)
      !! b_vv onto the device (`enter data copyin`), from the host array, which holds it whole. Not mapped, with `ints%vv_why`
      !! saying so, when it does not fit in the free device memory; a no-op when it is mapped. `ints%vv_mapped` follows.
      class(trc_rccsd_ints_t), intent(inout) :: ints
      logical, intent(out) :: ok

      type(error_t) :: why

      ok = .true.
      if (ints%vv_mapped .or. .not. allocated(ints%b_vv)) return
      ok = device_memory_fits(why, "trc_rccsd_ints: (vv|P) on the device (v "//to_string(ints%nv)//", "// &
                              to_string(ints%naux)//" auxiliary functions)", 8_int64*size(ints%b_vv, kind=int64))
      if (.not. ok) then
         ! not an error of the build: the reason a device reader gives while the array is off the device
         ints%vv_why = why%get_message()
         return
      end if
      !$acc enter data copyin(ints%b_vv)
      ints%vv_mapped = .true.
      ints%vv_why = ""
   end subroutine rccsd_ints_map_vv

   subroutine rccsd_ints_unmap_vv(ints)
      !! b_vv off the device (`exit data delete` on the name it was entered with); the host array is kept
      class(trc_rccsd_ints_t), intent(inout) :: ints

      if (.not. ints%vv_mapped) return
      !$acc exit data delete(ints%b_vv)
      ints%vv_mapped = .false.
      ints%vv_why = "the (vv|P) array was taken off the device (unmap_vv)"
   end subroutine rccsd_ints_unmap_vv

   subroutine rccsd_ints_unmap_oo(ints)
      !! oooo, ooov, oovv and ovov off the device (`exit data delete` on the names they were entered with, in `build`); the host
      !! arrays are kept. What a store-fed (T) does before it plans its scratch: it reads none of them on the device (it stages
      !! the ooov blocks it needs from the host copy), and they are the biggest arrays after (vv|P) (2 o^2 v^2 doubles). A
      !! no-op when they are off. `oo_mapped` follows; the device (T) routines that read them refuse while it is false
      class(trc_rccsd_ints_t), intent(inout) :: ints

      if (.not. ints%oo_mapped) return
      if (allocated(ints%oooo)) then
         !$acc exit data delete(ints%oooo)
      end if
      if (allocated(ints%ooov)) then
         !$acc exit data delete(ints%ooov)
      end if
      if (allocated(ints%oovv)) then
         !$acc exit data delete(ints%oovv)
      end if
      if (allocated(ints%ovov)) then
         !$acc exit data delete(ints%ovov)
      end if
      ints%oo_mapped = .false.
   end subroutine rccsd_ints_unmap_oo

   subroutine rccsd_ints_map_oo(ints, ok, why)
      !! The inverse of `unmap_oo`: those of oooo, ooov, oovv and ovov that are held onto the device from the host arrays
      !! (`enter data copyin`, each on the name `unmap_oo` deleted). After the slab route oovv is not held (`form_whole_ovov`
      !! gives it back), so only the held arrays are counted and mapped. Not mapped, `ok` false and `why` the reason (the bytes
      !! against the free device memory), when they do not fit; a no-op when they are mapped
      class(trc_rccsd_ints_t), intent(inout) :: ints
      logical, intent(out) :: ok
      character(len=*), intent(out), optional :: why

      type(error_t) :: fit
      integer(int64) :: bytes

      ok = .true.
      if (present(why)) why = ""
      if (ints%oo_mapped .or. .not. allocated(ints%ovov)) return
      bytes = 8_int64*size(ints%ovov, kind=int64)
      if (allocated(ints%oooo)) bytes = bytes + 8_int64*size(ints%oooo, kind=int64)
      if (allocated(ints%ooov)) bytes = bytes + 8_int64*size(ints%ooov, kind=int64)
      if (allocated(ints%oovv)) bytes = bytes + 8_int64*size(ints%oovv, kind=int64)
      ok = device_memory_fits(fit, "trc_rccsd_ints: (ij|kl), (ij|ka), (ij|ab) and (ia|jb) on the device (o "// &
                              to_string(ints%no)//", v "//to_string(ints%nv)//")", bytes)
      if (.not. ok) then
         if (present(why)) why = fit%get_message()
         return
      end if
      if (allocated(ints%oooo)) then
         !$acc enter data copyin(ints%oooo)
      end if
      if (allocated(ints%ooov)) then
         !$acc enter data copyin(ints%ooov)
      end if
      if (allocated(ints%oovv)) then
         !$acc enter data copyin(ints%oovv)
      end if
      !$acc enter data copyin(ints%ovov)
      ints%oo_mapped = .true.
   end subroutine rccsd_ints_map_oo

   function rccsd_ints_oo_check(ints, who, status) result(ok)
      !! True when oooo, ooov, oovv and ovov are on the device; else false with `status` set to a refusal of `who` that names
      !! `unmap_oo` (a store-fed (T) took them off) and says how to get them back
      class(trc_rccsd_ints_t), intent(in) :: ints
      character(len=*), intent(in) :: who
      type(error_t), intent(inout) :: status
      logical :: ok

      ok = ints%oo_mapped
      if (.not. ok) then
         call status%set(ERROR_VALIDATION, trim(who)//": (ij|kl), (ij|ka), (ij|ab) and (ia|jb) are not on the device: a "// &
                         "store-fed (T) took them off it (unmap_oo); map_oo puts them back")
      end if
   end function rccsd_ints_oo_check

   function rccsd_ints_has_vv(ints) result(has)
      !! (vv|P) is held on the host: as this rank's private `b_vv` or in the node's shared window (`vv_store`)
      class(trc_rccsd_ints_t), intent(in) :: ints
      logical :: has

      has = allocated(ints%b_vv) .or. ints%vv_store%is_open()
   end function rccsd_ints_has_vv

   function rccsd_ints_vv_elements(ints) result(n)
      !! The number of doubles of the host (vv|P), wherever it is held (0 when there is none)
      class(trc_rccsd_ints_t), intent(in) :: ints
      integer(int64) :: n

      n = 0_int64
      if (allocated(ints%b_vv)) then
         n = size(ints%b_vv, kind=int64)
      else if (ints%vv_store%is_open()) then
         n = rccsd_vvstore_elements(ints%nv, ints%naux)
      end if
   end function rccsd_ints_vv_elements

   subroutine rccsd_ints_unshare(ints, text, host_avail_cap)
      !! A shared (vv|P) becomes this rank's private `b_vv` (allocated, filled from the window) and the window is closed: what
      !! the readers of the whole array on the device (the device (T), a run that maps it) need. Every rank of the node holds a
      !! private copy afterwards, so the host memory is CHECKED first: node rank 0 reads MemAvailable (`host_avail_cap` above 0
      !! stands in for it, a test hook), the node needs `node_size` copies and a margin, and where it does not have them
      !! nothing is copied and the window stays open (`text` says how many bytes against how many, the same on every rank of
      !! the node; the caller agrees it over the run and refuses). An unreadable MemAvailable lets the copy go on, with a warning
      !! from node rank 0. On success `vv_mapped` is false and `vv_why` says the copy is not mapped yet. COLLECTIVE over the
      !! node while the window is open, a no-op when it is not (blank `text`): every rank of the node calls it. A split store
      !! makes it collective over the run, and a refusal of one node everyone's.
      class(trc_rccsd_ints_t), intent(inout) :: ints
      character(len=*), intent(out), optional :: text
      integer(int64), intent(in), optional :: host_avail_cap

      character(len=RCCSD_MPI_TEXT_LEN) :: why
      integer(int64) :: need, avail, copy
      integer :: nv, naux, st
      logical :: failed

      why = ""
      if (present(text)) text = ""
      if (.not. ints%vv_store%is_open()) return
      nv = ints%nv
      naux = ints%naux
      copy = 8_int64*nv*nv*naux
      need = int(ints%vv_store%node_size(), int64)*copy + HOST_MARGIN_BYTES
      avail = rccsd_vvstore_host_available(ints%vv_store, host_avail_cap)
      failed = avail >= 0_int64 .and. avail < need
      if (avail < 0_int64 .and. ints%vv_store%node_rank() == 0) then
         call global_logger%warning("trc_rccsd_ints: MemAvailable of this node could not be read: the private copies of (vv|P) "// &
                                    "are made without checking the host memory")
      end if
      if (failed) then
         why = "the host of this node cannot hold the private copies of (vv|P) the device (T) needs: "// &
               to_string(ints%vv_store%node_size())//" ranks x "//to_string(copy)//" bytes plus a margin of "// &
               to_string(HOST_MARGIN_BYTES)//" is "//to_string(need)//" bytes and "//to_string(avail)// &
               " are available (MemAvailable); the window stays open (--cc-vv-shared off keeps a private copy from the start)"
      else
         allocate (ints%b_vv(nv*nv, naux), stat=st)
         if (st /= 0) then
            if (allocated(ints%b_vv)) deallocate (ints%b_vv)
            failed = .true.
            why = "the host could not allocate a private copy of (vv|P) ("//to_string(copy)//" bytes); the window stays open"
         end if
      end if
      if (ints%vv_store%is_split()) then
         ! the close below waits for every rank of the run: one that cannot copy keeps the store open on all of them
         if (rccsd_vvstore_any(ints%vv_store, failed) .and. .not. failed) then
            failed = .true.
            why = "another node could not hold the private copies of (vv|P): the windows stay open"
            if (allocated(ints%b_vv)) deallocate (ints%b_vv)
         end if
      end if
      if (failed) then
         if (present(text)) text = why
         ints%vv_why = trim(why)
         return
      end if
      call rccsd_vvstore_copy_out(ints%vv_store, ints%b_vv)
      ints%vv_why = "the (vv|P) array was copied out of the node's shared window and is not mapped yet"
      ints%vv_mapped = .false.
      call rccsd_vvstore_close(ints%vv_store)
   end subroutine rccsd_ints_unshare

   function rccsd_ints_vv_check(ints, who, status) result(ok)
      !! True when b_vv is on the device. Otherwise false and `status` says, naming `who`, that a device reader met it off the
      !! device and why (`vv_why`): the one refusal every reader of b_vv on the device gives instead of an illegal address.
      class(trc_rccsd_ints_t), intent(in) :: ints
      character(len=*), intent(in) :: who
      type(error_t), intent(inout) :: status
      logical :: ok

      ok = ints%vv_mapped
      if (ok) return
      call status%set(ERROR_VALIDATION, who//": (vv|P) is not on the device ("//trim(ints%vv_why)//")")
   end function rccsd_ints_vv_check

   subroutine ledger_add(bytes)
      !! The device bytes the build holds change by `bytes` (negative: freed); the peak follows
      integer(int64), intent(in) :: bytes

      ledger_live = ledger_live + bytes
      ledger_peak = max(ledger_peak, ledger_live)
   end subroutine ledger_add

   subroutine ledger_transient(bytes)
      !! `bytes` more are alive for a moment on top of what is held (an array a library routine makes inside)
      integer(int64), intent(in) :: bytes

      ledger_peak = max(ledger_peak, ledger_live + bytes)
   end subroutine ledger_transient

   function rccsd_ints_ledger_peak() result(bytes)
      !! The most device bytes the last `build` held at once, counted array by array as it created and deleted them
      !! (not the mapping of b_vv after a streamed build): what `rccsd_ints_peak_bytes` is held against
      integer(int64) :: bytes

      bytes = ledger_peak
   end function rccsd_ints_ledger_peak

   subroutine aux_block_sizes(aux, nblk, npmax, npcmax)
      !! The largest block of auxiliary functions (spherical count when the basis is) and of Cartesian ones the loop of
      !! `build` takes at `nblk` Cartesian functions a block
      type(trc_basis_t), intent(in) :: aux
      integer, intent(in) :: nblk
      integer, intent(out) :: npmax, npcmax

      integer :: s0, s1, p0, p0c, np, npc

      npmax = 0
      npcmax = 0
      s0 = 1
      do while (s0 <= aux%nshell)
         call rccsd_ints_next_block(aux, nblk, s0, s1, p0, np, p0c, npc)
         npmax = max(npmax, np)
         npcmax = max(npcmax, npc)
         s0 = s1 + 1
      end do
   end subroutine aux_block_sizes

   subroutine stage_vv_block(ints, la, half, cact, xvv, aux_part, ipair, flops)
      !! The (vv|P) columns of one block of auxiliary functions, a tile of rows c at a time: a strided batch over P into the
      !! staging array `xvv` (packed (nv nrow, np)), then `update self` and a host copy into the block's columns of
      !! `ints%b_vv` or, over the ranks of a node, into the shared window (`ints%vv_store`: only this rank writes these columns).
      !! The device holds a tile, never the whole of b_vv. The arrays are explicit-shape: the GEMM wants the mapped arrays
      !! themselves.
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_linalg_t), intent(in) :: la
      type(vv_block_t), intent(in) :: aux_part
      real(dp), intent(in) :: half(aux_part%nact, aux_part%nao, aux_part%np), cact(aux_part%nao, aux_part%nact)
      real(dp), intent(inout) :: xvv(aux_part%nxvv)
      integer, intent(inout) :: ipair     !! the running number of the (block, tile) pairs, the same on every rank that deals them
      integer(int64), intent(inout) :: flops  !! the GEMM flops this rank did here, added to

      type(trc_gemm_batch_t) :: shape
      integer :: c0, nrow, nv

      nv = ints%nv
      do c0 = aux_part%c_first, aux_part%c_last, aux_part%nct
         ipair = ipair + 1
         if (mod(ipair - 1, aux_part%deal_size) /= aux_part%deal_rank) cycle
         nrow = min(aux_part%nct, aux_part%c_last - c0 + 1)
         shape = trc_gemm_batch(nv, nrow, aux_part%nao, aux_part%np, lda=aux_part%nact, ldb=aux_part%nao, ldc=nv, &
                                sa=int(aux_part%nact, int64)*aux_part%nao, sb=0_int64, sc=int(nv, int64)*nrow)
         call la%gemm_batched(shape, half(aux_part%no + 1, 1, 1), cact(1, aux_part%no + c0), xvv)
         flops = flops + rccsd_steps_gemm_flops(shape%m, shape%n, shape%k, shape%count)
         call la%sync()
         !$acc update self(xvv(1:nv*nrow*aux_part%np))
         if (ints%vv_store%is_open()) then
            call rccsd_vvstore_scatter(ints%vv_store, nrow, c0, aux_part%p0, aux_part%np, xvv)
         else
            call rccsd_vvtile_scatter(nv, nrow, c0, aux_part%p0, aux_part%np, ints%naux, xvv, ints%b_vv)
         end if
      end do
   end subroutine stage_vv_block

   subroutine rccsd_ints_active_cart(b, nact, cin, cact)
      !! The active orbitals `cin` (nmo, nact; the spherical count for a spherical basis) in the Cartesian AO space
      !! the 3c kernels work in. `cact` (allocated by the caller) comes back MAPPED on the device and written there
      !! (and on the host for a Cartesian basis); the caller deletes it (`exit data delete(cact)`) when done.
      type(trc_basis_t), intent(in) :: b
      integer, intent(in) :: nact
      real(dp), intent(in) :: cin(merge(b%nao_sph, b%nao, b%spherical), nact)
      real(dp), intent(inout) :: cact(b%nao, nact)

      real(dp), allocatable :: csph(:, :)

      if (b%spherical) then
         allocate (csph(b%nao_sph, nact))
         csph = cin
         !$acc enter data copyin(csph) create(cact)
         call sph_mo_to_cart(b, nact, csph, cact)
         !$acc exit data delete(csph)
         deallocate (csph)
      else
         cact = cin
         !$acc enter data copyin(cact)
      end if
   end subroutine rccsd_ints_active_cart

   ! TODO(JORGE): fix: 20 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine rccsd_ints_fit(b, aux, pl, la, nblk, nact, cact, tag, seconds, flops, no1, nv1, b_oo1, b_ov1, b_vv1, &
                          no2, nv2, b_oo2, b_ov2, b_vv2)
      !! The fitted factors B = X L^-T of one spin (`no1`, `nv1` into `b_oo1`, `b_ov1`, `b_vv1`) or of two (the second
      !! into `b_oo2`, ...), every one (pq, P) with the first orbital fastest and P over the whole (spherical, when
      !! the basis is) auxiliary set.
      !!
      !! `cact` (nao Cartesian, nact) holds each spin's active orbitals, occupied then virtual, the first spin in
      !! columns 1:no1+nv1 and the second after them; it and the factor arrays are mapped by the caller and the
      !! factors come back on the DEVICE only. The metric and its Cholesky factor are made once (`la%init` sized to
      !! them here), every block of (mu nu|P) once, and one half transform per block covers every spin's columns:
      !! half(p, nu, P) = sum_mu C(mu, p) (mu nu|P); the three blocks of each spin then come out of it by a strided
      !! batch of GEMMs each. Every array this routine maps it also deletes.
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nblk, nact
      real(dp), intent(in) :: cact(b%nao, nact)
      character(len=*), intent(in) :: tag  !! the NVTX range prefix of the pieces
      real(dp), intent(inout) :: seconds(RCCSD_ST_METRIC:RCCSD_ST_BLOCKS)
      integer(int64), intent(inout) :: flops(RCCSD_ST_METRIC:RCCSD_ST_BLOCKS)
      integer, intent(in) :: no1, nv1
      real(dp), intent(inout) :: b_oo1(*), b_ov1(*), b_vv1(*)
      integer, intent(in), optional :: no2, nv2
      real(dp), intent(inout), optional :: b_oo2(*), b_ov2(*), b_vv2(*)

      integer :: nao, naux, naux_c, s0, s1, p0, np, p0c, npc, nspin
      integer(int64) :: f
      real(dp), allocatable :: jm(:, :), jmc(:, :), tens(:, :, :), tcart3(:, :, :), half(:, :, :)
      type(trc_basis_t) :: aux_subset
      type(timer_type) :: tc

      nao = b%nao
      naux_c = aux%nao
      naux = merge(aux%nao_sph, aux%nao, aux%spherical)
      nspin = 1
      if (present(no2)) nspin = 2

      ! The metric and its Cholesky factor, L in the lower triangle.
      call la%init(naux)
      call rccsd_ints_piece_on(la, tag, RCCSD_ST_METRIC, tc)
      allocate (jm(naux, naux))
      !$acc enter data create(jm)
      if (aux%spherical) then
         allocate (jmc(naux_c, naux_c))
         !$acc enter data create(jmc)
         call trc_df_2c(aux, jmc)
         call sph_metric_cart_to_sph(aux, la, jmc, jm)
         !$acc exit data delete(jmc)
         deallocate (jmc)
      else
         call trc_df_2c(aux, jm)
      end if
      call rccsd_ints_piece_off(seconds, flops, la, tag, RCCSD_ST_METRIC, tc, 0_int64)
      call rccsd_ints_piece_on(la, tag, RCCSD_ST_CHOLESKY, tc)
      call la%potrf(naux, jm, naux)
      call rccsd_ints_piece_off(seconds, flops, la, tag, RCCSD_ST_CHOLESKY, tc, rccsd_steps_potrf_flops(naux))

      ! X(pq, P) = sum_mu,nu C(mu,p) (mu nu|P) C(nu,q) for the three blocks of each spin,
      ! a block of auxiliary shells at a time.
      s0 = 1
      do while (s0 <= aux%nshell)
         call rccsd_ints_next_block(aux, nblk, s0, s1, p0, np, p0c, npc)
         call aux%subset(s0, s1, aux_subset)
         call aux_subset%to_device()
         allocate (tens(nao, nao, np), half(nact, nao, np))
         !$acc enter data create(tens, half)
         call rccsd_ints_piece_on(la, tag, RCCSD_ST_3C, tc)
         if (aux%spherical) then
            allocate (tcart3(nao, nao, npc))
            !$acc enter data create(tcart3)
            call trc_df_3c(b, pl, aux_subset, tcart3)
            call sph_aux3c_to_sph(aux_subset, nao, tcart3, tens, la)
            !$acc exit data delete(tcart3)
            deallocate (tcart3)
         else
            call trc_df_3c(b, pl, aux_subset, tens)
         end if
         call rccsd_ints_piece_off(seconds, flops, la, tag, RCCSD_ST_3C, tc, 0_int64)
         call rccsd_ints_piece_on(la, tag, RCCSD_ST_HALF, tc)
         ! half(p, nu, P) = sum_mu C(mu, p) (mu nu|P), all active p of every spin at once
         call la%gemm("T", "N", nact, nao*np, nao, 1.0_dp, cact, nao, tens, nao, 0.0_dp, half, nact)
         f = rccsd_steps_gemm_flops(nact, nao*np, nao)
         call spin_factors(0, no1, nv1, b_oo1, b_ov1, b_vv1)
         if (nspin == 2) call spin_factors(no1 + nv1, no2, nv2, b_oo2, b_ov2, b_vv2)
         call rccsd_ints_piece_off(seconds, flops, la, tag, RCCSD_ST_HALF, tc, f)
         !$acc exit data delete(tens, half)
         deallocate (tens, half)
         call aux_subset%release()
         s0 = s1 + 1
      end do

      ! B = X L^-T: solve B L^T = X from the right.
      call rccsd_ints_piece_on(la, tag, RCCSD_ST_TRSM, tc)
      call la%trsm("R", "L", "T", no1*no1, naux, 1.0_dp, jm, naux, b_oo1, no1*no1)
      call la%trsm("R", "L", "T", no1*nv1, naux, 1.0_dp, jm, naux, b_ov1, no1*nv1)
      call la%trsm("R", "L", "T", nv1*nv1, naux, 1.0_dp, jm, naux, b_vv1, nv1*nv1)
      f = rccsd_steps_trsm_flops(no1*no1, naux) + rccsd_steps_trsm_flops(no1*nv1, naux) + &
          rccsd_steps_trsm_flops(nv1*nv1, naux)
      if (nspin == 2) then
         call la%trsm("R", "L", "T", no2*no2, naux, 1.0_dp, jm, naux, b_oo2, no2*no2)
         call la%trsm("R", "L", "T", no2*nv2, naux, 1.0_dp, jm, naux, b_ov2, no2*nv2)
         call la%trsm("R", "L", "T", nv2*nv2, naux, 1.0_dp, jm, naux, b_vv2, nv2*nv2)
         f = f + rccsd_steps_trsm_flops(no2*no2, naux) + rccsd_steps_trsm_flops(no2*nv2, naux) + &
             rccsd_steps_trsm_flops(nv2*nv2, naux)
      end if
      call rccsd_ints_piece_off(seconds, flops, la, tag, RCCSD_ST_TRSM, tc, f)
      !$acc exit data delete(jm)
      deallocate (jm)

   contains

      subroutine spin_factors(c0, no, nv, b_oo, b_ov, b_vv)
         !! One strided batch over P per block for the spin whose columns of cact (and rows of half) start after
         !! `c0`: out(p, q, P) = sum_nu half(c0 + p, nu, P) C(nu, c0 + q), into the columns p0:p0+np-1 of the factors
         integer, intent(in) :: c0, no, nv
         real(dp), intent(inout) :: b_oo(no*no, naux), b_ov(no*nv, naux), b_vv(nv*nv, naux)
         type(trc_gemm_batch_t) :: shape

         shape = trc_gemm_batch(no, no, nao, np, lda=nact, ldb=nao, ldc=no, &
                                sa=int(nact, int64)*nao, sb=0_int64, sc=int(no, int64)*no)
         call la%gemm_batched(shape, half(c0 + 1, 1, 1), cact(1, c0 + 1), b_oo(1, p0))
         shape = trc_gemm_batch(no, nv, nao, np, lda=nact, ldb=nao, ldc=no, &
                                sa=int(nact, int64)*nao, sb=0_int64, sc=int(no, int64)*nv)
         call la%gemm_batched(shape, half(c0 + 1, 1, 1), cact(1, c0 + no + 1), b_ov(1, p0))
         shape = trc_gemm_batch(nv, nv, nao, np, lda=nact, ldb=nao, ldc=nv, &
                                sa=int(nact, int64)*nao, sb=0_int64, sc=int(nv, int64)*nv)
         call la%gemm_batched(shape, half(c0 + no + 1, 1, 1), cact(1, c0 + no + 1), b_vv(1, p0))
         f = f + rccsd_steps_gemm_flops(no, no, nao, np) + rccsd_steps_gemm_flops(no, nv, nao, np) + &
             rccsd_steps_gemm_flops(nv, nv, nao, np)
      end subroutine spin_factors

   end subroutine rccsd_ints_fit

   subroutine rccsd_ints_fill_ovvv(ints, ovvv, la)
      !! Fills the caller's array with ovvv(i,a,b,c) = (ia|bc) = sum_P b_ov(ia,P) b_vv(bc,P), one GEMM
      !! (m = o v, n = v^2, k = naux). With `la` the device copies are used and the DEVICE copy of `ovvv` is
      !! written (the caller has mapped it); without, the host copies and the host BLAS fill the HOST copy.
      !!
      !! For the consumers that still want the dense block (the (T) reference and the virtual-triple device
      !! routine, and the tests): it is o v^3 doubles, which is what the CCSD iterations no longer hold.
      class(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(inout) :: ovvv(ints%no*ints%nv, ints%nv*ints%nv)
      !! (no, nv, nv, nv) in the caller, by sequence association: the GEMM's (o v, v^2) matrix
      type(trc_linalg_t), intent(in), optional :: la

      integer :: nov, nv2

      nov = ints%no*ints%nv
      nv2 = ints%nv*ints%nv
      if (ints%vv_store%is_open()) then
         ! the host (vv|P) is the node's shared one: the host GEMM reads it from the window, and a device caller gets the result
         call rccsd_vvstore_ovvv(ints%vv_store, nov, ints%b_ov, ovvv)
         if (present(la)) then
            !$acc update device(ovvv)
         end if
      else if (present(la) .and. .not. ints%vv_mapped) then
         ! b_vv is off the device: the host fills the host copy of the caller's array, which is then sent
         call pic_gemm_x("N", "T", nov, nv2, ints%naux, 1.0_dp, ints%b_ov, nov, ints%b_vv, nv2, 0.0_dp, ovvv, nov)
         !$acc update device(ovvv)
      else if (present(la)) then
         call la%gemm("N", "T", nov, nv2, ints%naux, 1.0_dp, ints%b_ov, nov, ints%b_vv, nv2, 0.0_dp, ovvv, nov)
      else
         call pic_gemm_x("N", "T", nov, nv2, ints%naux, 1.0_dp, ints%b_ov, nov, ints%b_vv, nv2, 0.0_dp, ovvv, nov)
      end if
   end subroutine rccsd_ints_fill_ovvv

   function rccsd_ints_mp2_energy(ints) result(energy)
      !! E_MP2 = sum_ijab (ia|jb) [2 (ia|jb) - (ib|ja)] / (e_i + e_j - e_a - e_b)
      !!
      !! From the host copy of `ovov`, summed in one fixed order (i fastest,
      !! then a, j, b), so the number does not depend on the thread count. Needs the WHOLE `ovov`: on the slab route
      !! (`own_cols`, the array holds the rank's columns only) the sum would read past it, so the result is NaN and the
      !! caller uses `mp2_partial` over the ranks
      class(trc_rccsd_ints_t), intent(in) :: ints
      real(dp) :: energy

      integer :: i, j, a, b
      real(dp) :: iajb

      if (.not. allocated(ints%ovov) .or. ints%own_cols) then
         energy = ieee_value(0.0_dp, ieee_quiet_nan)
         return
      end if
      if (size(ints%ovov, 4) /= ints%nv) then
         energy = ieee_value(0.0_dp, ieee_quiet_nan)
         return
      end if
      energy = 0.0_dp
      do b = 1, ints%nv
         do j = 1, ints%no
            do a = 1, ints%nv
               do i = 1, ints%no
                  iajb = ints%ovov(i, a, j, b)
                  energy = energy + iajb*(2.0_dp*iajb - ints%ovov(i, b, j, a))/ &
                           (ints%eps_o(i) + ints%eps_o(j) - ints%eps_v(a) - ints%eps_v(b))
               end do
            end do
         end do
      end do
   end function rccsd_ints_mp2_energy

   subroutine rccsd_ints_mp2_partial(ints, part)
      !! The slab route's share of E_MP2: part(b) for each virtual b of the rank's own columns (`own`), the sum over i, j, a
      !! of (ia|jb) [2 (ia|jb) - (ib|ja)] / D, and zero for every other b, so the ranks' arrays add (exactly: disjoint
      !! entries) to the whole sum. (ib|ja) = (ja|ib) is read from the own column b by the pair symmetry. A host loop over the
      !! host copy of `ovov`, which `build` refreshed (`update self`) and the iterations do not touch; local
      class(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(out) :: part(ints%nv)

      integer :: i, j, a, bl, b
      real(dp) :: iajb, s

      part = 0.0_dp
      if (.not. ints%own_cols .or. .not. allocated(ints%ovov)) return
      do bl = 1, ints%own%ncol
         b = ints%own%global(bl)
         s = 0.0_dp
         do j = 1, ints%no
            do a = 1, ints%nv
               do i = 1, ints%no
                  iajb = ints%ovov(i, a, j, bl)
                  s = s + iajb*(2.0_dp*iajb - ints%ovov(j, a, i, bl))/ &
                      (ints%eps_o(i) + ints%eps_o(j) - ints%eps_v(a) - ints%eps_v(b))
               end do
            end do
         end do
         part(b) = s
      end do
   end subroutine rccsd_ints_mp2_partial

end module trc_rccsd_ints
