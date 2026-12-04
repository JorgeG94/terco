module check_rccsd_ladder_tiles_suite
   !!
   !! The half-form ladder's block / tile / pass loop (src/post_hf/ccsd/trc_rccsd_ladder.F90, `ladder_half`) on water
   !! cc-pVDZ with cc-pVDZ-RIFIT (frozen core 1, o = 4, v = 19): per block of d_block virtuals d the dressed rows
   !! `btd`, per tile of c_tile rows c the dressed rows `ctile`, then the passes of the block that meet the tile. Fixed
   !! pair-symmetric tau, random t1.
   !!   untiled     with one d block and one c tile (the automatic plan) the ladder is the pre-change one BIT FOR BIT on a
   !!               host build: the reference here is a private copy of the old whole-bt path (bt = b_vv - t1^T b_ov by one
   !!               GEMM, then the passes over c = d0..v), for the dressed partial and the undressed ladder, the whole d range
   !!               (a share d_lo > 1 dresses a part of the rows of b_ov by the strided batched GEMM, which rounds a last bit
   !!               differently from the old single GEMM: not claimed bitwise, held by the tiled-agreement test and
   !!               check_rccsd_ladder_tensor's share test)
   !!               several pass sizes, both tau paths. A device build runs the reference's BLAS on the host
   !!               against cuBLAS, so there it is held to TOL_BATCH
   !!   tiled       c_tile in {1, 3, nv} x d_block in {1, 2, whole} agree with the untiled run to TOL_BATCH (a tile only
   !!               regroups the sum over (c,d)), on both tau paths, dressed and undressed
   !!   source      the host source (`ls%vv_source`: gather on the host, `update device` in column blocks) is the resident
   !!               source bit for bit at every plan above
   !!               (one tile that holds the block's rows d is also the B operand: btd is then empty, so the untiled plan holds
   !!               the v^2 naux the old bt did)
   !!   owned       the OWNED form (`rccsd_ladder_owned_panel`: the rank owns the output columns b of a last-index slab and
   !!               meets one visiting panel tau(:,:,:,c0:c1) at a time): ranks 1, 2, 3 in one process, each handed every panel
   !!               ALONE (no whole tau in the call, and the fixture's tau overwritten by 1e30 meanwhile), S + S^T of the
   !!               slabs equals the whole dressed ladder `rccsd_ladder_build` to TOL_BATCH, at c_tile in {1, 3, nv} x d_batch in
   !!               {1, 2}, both tile sources; at c_tile 1 and d_batch 1 the ranks' GEMM flops add up to the d-range form's
   !!   planner     the bytes the planner counts are the bytes the scratch allocates, array by array, and no tile or block
   !!               has more than 2^31 - 1 elements, at the plans above and at v 1002, naux 2300 on 80 GB
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_blas_interfaces, only: pic_gemm
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t
   use trc_rccsd_ladder, only: trc_rccsd_ladder_t, trc_rccsd_lscratch_t, trc_rccsd_ladder_options_t, rccsd_ladder_pp, &
                               rccsd_ladder_partial, rccsd_ladder_half_plan_options, RCCSD_LADDER_HALF, RCCSD_VV_HOST, &
                               RCCSD_VV_RESIDENT, rccsd_ladder_build, rccsd_ladder_dressing, ladder_send_elements
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_ints, only: rccsd_ints_keep_rows, rccsd_ints_drop_rows
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t, rccsd_layout_dslab_full
   use trc_rccsd_ladder, only: trc_rccsd_ownpanel_t, rccsd_ladder_owned_prepare, rccsd_ladder_owned_panel, &
                               rccsd_ladder_owned_correct, rccsd_ladder_owned, rccsd_ladder_y_part, rccsd_ladder_owned_alloc, &
                               rccsd_ladder_owned_free
   use rccsd_test_support, only: MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_ladder_tiles, release_fixture

   real(dp), parameter :: TOL_BATCH = 1.0e-12_dp  !! any batch size against the default one, max abs: the constant of
   !! check_rccsd_ladder (TOL_BATCH there)
   integer(int64), parameter :: INDEX_MAX = int(huge(0), int64)

   logical :: built = .false.
   logical :: supported = .true.
   type(trc_basis_t) :: bas, aux
   type(trc_pairlist_t) :: pl
   type(trc_rccsd_ints_t) :: ints
   type(trc_rccsd_amps_t) :: amps
   type(trc_rccsd_inter_t) :: inter
   type(trc_linalg_t) :: la

contains

   subroutine collect_check_rccsd_ladder_tiles(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("one block, one tile: the old whole-bt path bit for bit", test_untiled_bitwise), &
                   new_unittest("tiles and blocks agree with untiled", test_tiled_agree), &
                   new_unittest("host source is the resident source bit for bit", test_host_source), &
                   new_unittest("build with the correction, b_vv untouched", test_build), &
                   new_unittest("owned ladder from one visiting panel at a time equals the whole ladder", test_owned), &
                   new_unittest("a row of (vv|P) above an index is refused", test_row_refused), &
                   new_unittest("planner bytes are allocated bytes", test_planner_bytes)]
   end subroutine collect_check_rccsd_ladder_tiles

   subroutine test_untiled_bitwise(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: opts
      type(trc_rccsd_lscratch_t) :: ls
      type(trc_rccsd_ladder_t) :: lad
      real(dp), allocatable :: want(:, :, :, :)
      real(dp) :: worst, tol
      integer :: nv, g, dressed, db, dbs(3), r, lo(2), hi(2)
      logical :: sym

      call ensure_fixture()
      if (.not. supported) return
      nv = ints%nv
      dbs = [nv, 3, 1]
      lo = [1, 3]
      hi = [nv, nv - 2]
      tol = 0.0_dp
#ifdef TRC_DEVICE
      tol = TOL_BATCH
#endif
      call lad%init(ints%no, nv)
      opts%form = RCCSD_LADDER_HALF
      do g = 1, 2
         sym = g == 1
         do dressed = 0, 1
            do r = 1, 2
            ! a dressed share is not claimed bitwise (module header)
            if (dressed == 1 .and. r == 2) cycle
            do db = 1, size(dbs)
                  opts%d_batch = dbs(db)
                  call ls%init(ints, opts)
                  call check(error, .not. ls%status%has_error(), "scratch: "//ls%status%get_message())
                  if (allocated(error)) return
                  ls%d_lo = lo(r)
                  ls%d_hi = hi(r)
                  if (dressed == 1) then
                     call rccsd_ladder_partial(ints, amps, inter, lad, ls, la, tau_symmetric=sym)
                  else
                     call rccsd_ladder_pp(ints, inter, lad, ls, la, sym)
                  end if
                  call check(error, .not. ls%status%has_error(), "ladder: "//ls%status%get_message())
                  if (allocated(error)) return
                  call lad%pull()
                  call old_path(dressed == 1, sym, lo(r), hi(r), opts%d_batch, want)
                  worst = maxval(abs(lad%h - want))
                  call check(error, worst <= tol, "untiled against the old whole-bt path: "// &
                             merge("dressed  ", "undressed", dressed == 1)//", sym "//to_string(sym)//", d "// &
                             to_string(lo(r))//".."//to_string(hi(r))//", d_batch "//to_string(opts%d_batch)// &
                             ": max abs difference "//to_string(worst, "es9.2"))
                  call ls%release()
                  if (allocated(error)) return
               end do
            end do
            end do
         end do
      call lad%release()
   end subroutine test_untiled_bitwise

   subroutine old_path(dressed, sym, d_lo, d_hi, d_batch, h)
      !! The half form as it was before the tiles, written out here on host arrays: bt by ONE GEMM over all of
      !! (c,P) (a copy of b_vv, then bt = b_vv - t1^T b_ov), then per pass of d = d0.. the whole row range c = d0..v by one
      !! GEMM, its c >= d columns re-sorted with their weight into W2, tau gathered on the same columns and contracted by
      !! one GEMM (two for a general tau), and h from N (and N') at the end. The pass size is `half_pass_size` of the ladder
      !! module for c_tile = v.
      logical, intent(in) :: dressed, sym
      integer, intent(in) :: d_lo, d_hi, d_batch
      real(dp), allocatable, intent(out) :: h(:, :, :, :)

      real(dp), allocatable :: bt(:, :), bt2(:, :), bov2(:, :), cb(:, :), w2(:, :), taus(:, :), taus2(:, :)
      real(dp), allocatable :: nacc(:, :), nprime(:, :), hh(:, :)
      integer :: no, nv, naux, no2, nv2, d0, nd, nvc, nct, ncol, col, a, b, c, d, i, j, cap

      no = ints%no
      nv = ints%nv
      naux = ints%naux
      no2 = no*no
      nv2 = nv*nv
      allocate (bt(nv2, naux))
      bt = ints%b_vv
      if (dressed) then
         bt2 = reshape(bt, [nv, nv*naux])
         bov2 = reshape(ints%b_ov, [no, nv*naux])
         call pic_gemm(amps%t1, bov2, bt2, "T", "N", -1.0_dp, 1.0_dp)
         bt = reshape(bt2, [nv2, naux])
      end if
      allocate (nacc(no2, nv2), nprime(no2, nv2), hh(no2, nv2))
      nacc = 0.0_dp
      nprime = 0.0_dp
      hh = 0.0_dp
      cap = d_batch*nv - (d_batch*(d_batch - 1))/2
      d0 = d_lo
      do while (d0 <= d_hi)
         nvc = nv - d0 + 1
         nct = nvc
         nd = min(nvc, (nv*d_batch)/nct)
         ! half_pass_size of the module: a pass from d0 holds no more columns than the first pass of the plan
         do while (nd > 1 .and. nd*nvc - (nd*(nd - 1))/2 > cap)
            nd = nd - 1
         end do
         nd = max(nd, 1)
         nd = min(nd, d_hi - d0 + 1)
         ncol = nd*nct - (nd*(nd - 1))/2
         allocate (cb(nv*nct, nv*nd), w2(nv2, ncol), taus(no2, ncol), taus2(no2, ncol))
         call pic_gemm(bt(1 + nv*(d0 - 1):nv2, :), bt(1 + nv*(d0 - 1):nv*(d0 - 1 + nd), :), cb, "N", "T", 1.0_dp, 0.0_dp)
         col = 0
         do d = d0, d0 + nd - 1
            do c = d, nv
               col = col + 1
               do b = 1, nv
                  do a = 1, nv
                     w2(a + nv*(b - 1), col) = cb(a + nv*(c - d0), b + nv*(d - d0))
                  end do
               end do
               if (c == d) w2(:, col) = 0.5_dp*w2(:, col)
               do j = 1, no
                  do i = 1, no
                     if (sym) then
                        taus(i + no*(j - 1), col) = 0.5_dp*(tau_at(i, j, c, d) + tau_at(j, i, d, c))
                     else
                        taus(i + no*(j - 1), col) = tau_at(i, j, c, d)
                        taus2(i + no*(j - 1), col) = tau_at(i, j, d, c)
                     end if
                  end do
               end do
            end do
         end do
         if (sym) then
            call pic_gemm(taus, w2, nacc, "N", "T", 1.0_dp, 1.0_dp)
         else
            call pic_gemm(taus, w2, hh, "N", "T", 1.0_dp, 1.0_dp)
            call pic_gemm(taus2, w2, nprime, "N", "T", 1.0_dp, 1.0_dp)
         end if
         deallocate (cb, w2, taus, taus2)
         d0 = d0 + nd
      end do
      allocate (h(no, no, nv, nv))
      h = 0.0_dp
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  if (sym) then
                     h(i, j, a, b) = nacc(i + no*(j - 1), a + nv*(b - 1)) + nacc(j + no*(i - 1), b + nv*(a - 1))
                  else
                     h(i, j, a, b) = hh(i + no*(j - 1), a + nv*(b - 1)) + nprime(i + no*(j - 1), b + nv*(a - 1))
                  end if
               end do
            end do
         end do
      end do
   end subroutine old_path

   function tau_at(i, j, c, d) result(v)
      integer, intent(in) :: i, j, c, d
      real(dp) :: v

      v = inter%tau(i, j, c, d)
   end function tau_at

   subroutine run_plan(opts, d_lo, d_hi, sym, dressed, source, h)
      !! One ladder (dressed partial or undressed) at the plan in `opts`, its result on the host
      type(trc_rccsd_ladder_options_t), intent(in) :: opts
      integer, intent(in) :: d_lo, d_hi, source
      logical, intent(in) :: sym, dressed
      real(dp), allocatable, intent(out) :: h(:, :, :, :)

      type(trc_rccsd_lscratch_t) :: ls
      type(trc_rccsd_ladder_t) :: lad

      call ls%init(ints, opts)
      if (ls%status%has_error()) error stop "check_rccsd_ladder_tiles: scratch: "//ls%status%get_message()
      ls%d_lo = d_lo
      ls%d_hi = d_hi
      ls%vv_source = source
      call lad%init(ints%no, ints%nv)
      if (dressed) then
         call rccsd_ladder_partial(ints, amps, inter, lad, ls, la, tau_symmetric=sym)
      else
         call rccsd_ladder_pp(ints, inter, lad, ls, la, sym)
      end if
      if (ls%status%has_error()) error stop "check_rccsd_ladder_tiles: ladder: "//ls%status%get_message()
      call lad%pull()
      h = lad%h
      call lad%release()
      call ls%release()
   end subroutine run_plan

   subroutine test_tiled_agree(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: opts
      real(dp), allocatable :: want(:, :, :, :), got(:, :, :, :)
      integer :: nv, tiles(3), blocks(3), k, m, g, dressed, r, lo(2), hi(2), dbat
      real(dp) :: worst

      call ensure_fixture()
      if (.not. supported) return
      nv = ints%nv
      tiles = [1, 3, nv]
      blocks = [1, 2, 0]
      lo = [1, 3]
      hi = [nv, nv - 2]
      opts%form = RCCSD_LADDER_HALF
      do dbat = 0, 2, 2
         opts%d_batch = dbat
         do g = 1, 2
            do dressed = 0, 1
               do r = 1, 2
                  opts%c_tile = nv
                  opts%d_block = 0
                  call run_plan(opts, lo(r), hi(r), g == 1, dressed == 1, RCCSD_VV_RESIDENT, want)
                  call check(error, maxval(abs(want)) > 1.0e-3_dp, "the ladder is not trivially small")
                  if (allocated(error)) return
                  do k = 1, size(tiles)
                     do m = 1, size(blocks)
                        opts%c_tile = tiles(k)
                        opts%d_block = blocks(m)
                        call run_plan(opts, lo(r), hi(r), g == 1, dressed == 1, RCCSD_VV_RESIDENT, got)
                        worst = maxval(abs(got - want))
                        call check(error, worst < TOL_BATCH, "c_tile "//to_string(tiles(k))//", d_block "// &
                                   to_string(blocks(m))//", d_batch "//to_string(dbat)//", sym "//to_string(g == 1)// &
                                   ", dressed "//to_string(dressed == 1)//", d "//to_string(lo(r))//".."// &
                                   to_string(hi(r))//": max abs difference to untiled "//to_string(worst, "es9.2"))
                        if (allocated(error)) return
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine test_tiled_agree

   subroutine test_host_source(error)
      !! The host source against the resident one, over several `update device` column blocks: the block size is lowered
      !! to a few columns of a tile (`ladder_send_elements`, 1 GB by default, far above the sizes here), so every tile is
      !! sent in pieces, including a last piece shorter than the others. Whole range and a share, dressed and undressed.
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: opts
      real(dp), allocatable :: want(:, :, :, :), got(:, :, :, :)
      integer :: nv, tiles(3), blocks(3), k, m, g, dressed, r, lo(2), hi(2), sends, n_send
      integer(int64) :: saved, send_sizes(2)
      real(dp) :: worst

      call ensure_fixture()
      if (.not. supported) return
      nv = ints%nv
      tiles = [1, 3, nv]
      blocks = [1, 2, 0]
      lo = [1, 3]
      hi = [nv, nv - 2]
      opts%form = RCCSD_LADDER_HALF
      opts%d_batch = 2
      saved = ladder_send_elements
      ! 7 nv numbers: a tile of one row is sent in 7 columns at a time (naux is not a multiple of 7), a tile of 3 rows in 2
      send_sizes = [7_int64*nv, int(nv, int64)*nv*2]
      n_send = size(send_sizes)
      do sends = 1, n_send
         ladder_send_elements = send_sizes(sends)
         do g = 1, 2
            do dressed = 0, 1
               do r = 1, 2
                  do k = 1, size(tiles)
                     do m = 1, size(blocks)
                        opts%c_tile = tiles(k)
                        opts%d_block = blocks(m)
                        call run_plan(opts, lo(r), hi(r), g == 1, dressed == 1, RCCSD_VV_RESIDENT, want)
                        call run_plan(opts, lo(r), hi(r), g == 1, dressed == 1, RCCSD_VV_HOST, got)
                        worst = maxval(abs(got - want))
                        call check(error, worst == 0.0_dp, "host source in blocks of "//to_string(send_sizes(sends))// &
                                   " numbers, c_tile "//to_string(tiles(k))//", d_block "//to_string(blocks(m))//", sym "// &
                                   to_string(g == 1)//", dressed "//to_string(dressed == 1)//", d "//to_string(lo(r))// &
                                   ".."//to_string(hi(r))//": max abs difference to the resident source "// &
                                   to_string(worst, "es9.2"))
                        if (allocated(error)) then
                           ladder_send_elements = saved
                           return
                        end if
                     end do
                  end do
               end do
            end do
         end do
      end do
      ladder_send_elements = saved
   end subroutine test_host_source

   subroutine test_build(error)
      !! `rccsd_ladder_build` (the passes AND the t1 t1 correction): a tiled plan agrees with the untiled one to TOL_BATCH,
      !! both are the undressed ladder plus the dressing (`rccsd_ladder_pp` then `rccsd_ladder_dressing`, which do not touch
      !! the tiles) to TOL_BATCH, and neither build, nor a share's partial build, changes the integrals' b_vv (a tile is a
      !! copy; nothing is formed in place of it: the device copy is read back and must be the host one, bit for bit)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: opts
      type(trc_rccsd_lscratch_t) :: ls
      type(trc_rccsd_ladder_t) :: lad
      real(dp), allocatable :: keep(:, :), untiled(:, :, :, :), tiled(:, :, :, :), parts(:, :, :, :)
      real(dp) :: scale, gap_tiles, gap_parts, dev_build, dev_partial
      integer :: nv, g
      logical :: sym

      call ensure_fixture()
      if (.not. supported) return
      nv = ints%nv
      keep = ints%b_vv
      opts%form = RCCSD_LADDER_HALF
      opts%d_batch = 2
      call lad%init(ints%no, nv)
      do g = 1, 2
         sym = g == 1
         opts%c_tile = 0
         opts%d_block = 0
         call ls%init(ints, opts)
         call rccsd_ladder_build(ints, amps, inter, lad, ls, la, tau_symmetric=sym)
         call check(error, .not. ls%status%has_error(), "build: "//ls%status%get_message())
         if (allocated(error)) return
         call lad%pull()
         untiled = lad%h
         ! the undressed ladder plus the dressing of the same scratch
         call rccsd_ladder_pp(ints, inter, lad, ls, la, sym)
         call rccsd_ladder_dressing(ints, amps, inter, lad, ls, la)
         call check(error, .not. ls%status%has_error(), "pp + dressing: "//ls%status%get_message())
         if (allocated(error)) return
         call lad%pull()
         parts = lad%h
         call ls%release()
         opts%c_tile = 3
         opts%d_block = 2
         call ls%init(ints, opts)
         call rccsd_ladder_build(ints, amps, inter, lad, ls, la, tau_symmetric=sym)
         call check(error, .not. ls%status%has_error(), "tiled build: "//ls%status%get_message())
         if (allocated(error)) return
         call lad%pull()
         tiled = lad%h
         !$acc update self(ints%b_vv)
         dev_build = maxval(abs(ints%b_vv - keep))
         ints%b_vv = keep
         ls%d_lo = 3
         ls%d_hi = nv - 2
         call rccsd_ladder_partial(ints, amps, inter, lad, ls, la, tau_symmetric=sym)
         call check(error, .not. ls%status%has_error(), "partial: "//ls%status%get_message())
         if (allocated(error)) return
         !$acc update self(ints%b_vv)
         dev_partial = maxval(abs(ints%b_vv - keep))
         ints%b_vv = keep
         call ls%release()
         scale = maxval(abs(untiled))
         gap_tiles = maxval(abs(tiled - untiled))
         gap_parts = maxval(abs(parts - untiled))
         call check(error, scale > 1.0e-3_dp, "the dressed ladder is not trivially small")
         if (allocated(error)) return
         call check(error, gap_tiles < TOL_BATCH, "tiled build (c_tile 3, d_block 2) against untiled, sym "//to_string(sym)// &
                    ": max abs difference "//to_string(gap_tiles, "es9.2"))
         if (allocated(error)) return
         call check(error, gap_parts < TOL_BATCH, "build against pp + dressing, sym "//to_string(sym)// &
                    ": max abs difference "//to_string(gap_parts, "es9.2"))
         if (allocated(error)) return
         call check(error, dev_build == 0.0_dp .and. dev_partial == 0.0_dp, "b_vv on the device is the host copy after a "// &
                    "build ("//to_string(dev_build, "es9.2")//") and a partial build ("//to_string(dev_partial, "es9.2")//")")
         if (allocated(error)) return
      end do
      call lad%release()
   end subroutine test_build

   subroutine owned_slabs(opts, source, k, panel_width, sfull, flops)
      !! The owned ladder of every rank of k, each in its own scratch: dressed own rows, the t1 t1 correction from the whole Y,
      !! and every panel of tau of `panel_width` columns handed ALONE (a copy on the device; the fixture's tau holds 1e30
      !! meanwhile). The slabs go to `sfull` (o, o, v, v) by global column; `flops` is the sum of the ranks' GEMM tallies
      type(trc_rccsd_ladder_options_t), intent(in) :: opts
      integer, intent(in) :: source, k, panel_width
      real(dp), allocatable, intent(out) :: sfull(:, :, :, :)
      integer(int64), intent(out) :: flops

      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_lscratch_t) :: ls
      type(trc_rccsd_ladder_t) :: lad
      real(dp), allocatable :: rows(:, :), sl_s(:, :, :, :), pan(:, :, :, :), tau0(:, :, :, :)
      integer :: no, nv, naux, r, nb, bl, c0, nc, stat
      logical :: ok

      no = ints%no
      nv = ints%nv
      naux = ints%naux
      allocate (sfull(no, no, nv, nv))
      sfull = 0.0_dp
      flops = 0_int64
      call lay%init(no, nv, k, ok)
      call lad%init(no, nv)
      tau0 = inter%tau
      do r = 0, k - 1
         sl = lay%dslab(r)
         if (k == 1) sl = rccsd_layout_dslab_full(nv)
         nb = sl%ncol
         if (nb == 0) cycle
         call ls%init(ints, opts)
         if (ls%status%has_error()) error stop "check_rccsd_ladder_tiles: scratch: "//ls%status%get_message()
         ls%vv_source = source
         call rccsd_ladder_owned_alloc(ls, int(nv, int64)*nb*naux, stat)
         if (stat /= 0) error stop "check_rccsd_ladder_tiles: bown"
         ! the whole Y of these amplitudes, for the correction
         call rccsd_ladder_y_part(ints, inter, lad, ls, la, rccsd_layout_dslab_full(nv))
         call rccsd_ints_keep_rows(ints, sl, rows, stat)
         if (stat /= 0) error stop "check_rccsd_ladder_tiles: raw rows"
         call rccsd_ladder_owned_prepare(ints, amps, sl, rows, ls, la)
         allocate (sl_s(no, no, nv, nb))
         sl_s = 0.0_dp
         !$acc enter data copyin(sl_s)
         ! no whole tau from here on: the fixture's tau is overwritten, and the panels come from copies of the host's
         inter%tau = 1.0e30_dp
         !$acc update device(inter%tau)
         c0 = 1
         if (panel_width == 0) then
            ! the loop over the whole tau (the update's call), the fixture's tau back
            inter%tau = tau0
            !$acc update device(inter%tau)
            call rccsd_ladder_owned(ints, amps, inter%tau, ls, la, sl_s)
            if (ls%status%has_error()) error stop "check_rccsd_ladder_tiles: owned loop: "//ls%status%get_message()
            c0 = nv + 1
         end if
         do while (c0 <= nv)
            nc = min(panel_width, nv - c0 + 1)
            allocate (pan(no, no, nv, nc))
            pan = tau0(:, :, :, c0:c0 + nc - 1)
            !$acc enter data copyin(pan)
            call rccsd_ladder_owned_panel(ints, amps, trc_rccsd_ownpanel_t(c0, nc), pan, ls, la, sl_s)
            !$acc exit data delete(pan)
            deallocate (pan)
            if (ls%status%has_error()) error stop "check_rccsd_ladder_tiles: owned: "//ls%status%get_message()
            c0 = c0 + nc
         end do
         inter%tau = tau0
         !$acc update device(inter%tau)
         call rccsd_ladder_owned_correct(ints, amps, ls, la, sl_s)
         if (ls%status%has_error()) error stop "check_rccsd_ladder_tiles: owned correction: "//ls%status%get_message()
         !$acc update self(sl_s)
         !$acc exit data delete(sl_s)
         do bl = 1, nb
            sfull(:, :, :, sl%global(bl)) = sl_s(:, :, :, bl)
         end do
         flops = flops + ls%flops_pp
         deallocate (sl_s)
         call rccsd_ints_drop_rows(rows)
         call rccsd_ladder_owned_free(ls)
         call ls%release()
      end do
      call lad%release()
   end subroutine owned_slabs

   subroutine test_owned(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: opts
      type(trc_rccsd_lscratch_t) :: ls
      type(trc_rccsd_ladder_t) :: lad
      real(dp), allocatable :: want(:, :, :, :), sfull(:, :, :, :), got(:, :, :, :)
      integer(int64) :: flops
      real(dp) :: worst
      integer :: nv, no, ks(3), kk, db, ct, src, i, j, a, b, widths(3), w
      integer :: tiles(3), dbs(2)

      call ensure_fixture()
      if (.not. supported) return
      nv = ints%nv
      no = ints%no
      ks = [1, 2, 3]
      tiles = [1, 3, nv]
      dbs = [1, 2]
      opts%form = RCCSD_LADDER_HALF
      ! the whole dressed ladder, d range 1 .. v
      call lad%init(no, nv)
      call ls%init(ints, opts)
      call rccsd_ladder_build(ints, amps, inter, lad, ls, la, tau_symmetric=.true.)
      call check(error, .not. ls%status%has_error(), "the whole ladder: "//ls%status%get_message())
      if (allocated(error)) return
      call lad%pull()
      want = lad%h
      call ls%release()
      call lad%release()
      call check(error, maxval(abs(want)) > 1.0e-3_dp, "the ladder is not trivially small")
      if (allocated(error)) return
      allocate (got(no, no, nv, nv))
      do src = 0, 1
         do ct = 1, size(tiles)
            do db = 1, size(dbs)
               opts%c_tile = tiles(ct)
               opts%d_batch = dbs(db)
               widths = [tiles(ct), nv, 0]
               do w = 1, 3
                  ! a wider panel than c_tile is cut in tiles inside the call; the tile-wide panel is what the loop over tau hands
                  if (w == 2 .and. tiles(ct) == nv) cycle
                  ! 0: the loop over the whole tau, whose tiles are c_tile wide: the same as the first width
                  if (w == 3 .and. (db == 2 .or. src == 1)) cycle
                  do kk = 1, size(ks)
                     call owned_slabs(opts, src, ks(kk), widths(w), sfull, flops)
                     ! S + S^T: S^T(i,j,a,b) = S(j,i,b,a)
                     do b = 1, nv
                        do a = 1, nv
                           do j = 1, no
                              do i = 1, no
                                 got(i, j, a, b) = sfull(i, j, a, b) + sfull(j, i, b, a)
                              end do
                           end do
                        end do
                     end do
                     worst = maxval(abs(got - want))
                     call check(error, worst < TOL_BATCH, "owned ladder, "//to_string(ks(kk))//" ranks, source "// &
                                to_string(src)//", c_tile "//to_string(tiles(ct))//", d_batch "//to_string(dbs(db))// &
                                ", panels of "//to_string(widths(w))//" (0: the loop over tau): S + S^T against the whole dressed ladder, max abs "// &
                                "difference "//to_string(worst, "es9.2"))
                     if (allocated(error)) return
                  end do
               end do
            end do
         end do
      end do
      ! the work is the d-range form's, cut by output columns: at c_tile 1 and d_batch 1 every (c,d) column is one pass of each
      ! form, and the tallies of the ranks add up to the d-range form's
      opts%c_tile = 1
      opts%d_batch = 1
      call lad%init(no, nv)
      call ls%init(ints, opts)
      call rccsd_ladder_partial(ints, amps, inter, lad, ls, la, tau_symmetric=.true.)
      call owned_slabs(opts, 0, 3, 1, sfull, flops)
      call check(error, flops == ls%flops_pp, "GEMM flops of the three ranks' owned passes, "//to_string(flops)// &
                 ", against the d-range form's "//to_string(ls%flops_pp))
      call ls%release()
      call lad%release()
   end subroutine test_owned

   subroutine test_row_refused(error)
      !! v naux above 2^31 - 1: even a one-row tile has no default-integer index (kernel_gather_rows), so the half form is
      !! refused at `init` with the reason, nothing allocated; the other forms are not. The integrals here are an empty
      !! shell of those sizes (no arrays are read before the plan: o 1, v 40000, naux 60000)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: fake
      type(trc_rccsd_ladder_options_t) :: opts
      type(trc_rccsd_lscratch_t) :: ls

      fake%no = 1
      fake%nv = 40000
      fake%naux = 60000
      fake%stamp = 1
      allocate (fake%b_vv(1, 1), fake%b_ov(1, 1), fake%ovov(1, 1, 1, 1))
      opts%form = RCCSD_LADDER_HALF
      call ls%init(fake, opts)
      call check(error, ls%status%has_error() .and. index(ls%status%get_message(), "2^31-1") > 0 .and. &
                 .not. allocated(ls%ctile) .and. .not. allocated(ls%taut), &
                 "the half form is refused for v naux above 2^31-1: '"//ls%status%get_message()//"'")
      call ls%release()
      deallocate (fake%b_vv, fake%b_ov, fake%ovov)
   end subroutine test_row_refused

   subroutine test_planner_bytes(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ladder_options_t) :: opts
      type(trc_rccsd_lscratch_t) :: ls
      integer(int64) :: held, nv8
      integer :: nv, tiles(3), blocks(3), k, m, ct, db, dblk

      call ensure_fixture()
      if (.not. supported) return
      nv = ints%nv
      tiles = [1, 3, 0]
      blocks = [1, 2, 0]
      opts%form = RCCSD_LADDER_HALF
      opts%d_batch = 2
      do k = 1, size(tiles)
         do m = 1, size(blocks)
            opts%c_tile = tiles(k)
            opts%d_block = blocks(m)
            call ls%init(ints, opts)
            call check(error, .not. ls%status%has_error(), "scratch: "//ls%status%get_message())
            if (allocated(error)) return
            held = 8_int64*(size(ls%taut, kind=int64) + size(ls%ovpack, kind=int64) + size(ls%zmat, kind=int64) + &
                            size(ls%cmat, kind=int64) + size(ls%cbuf, kind=int64) + size(ls%w2, kind=int64) + &
                            size(ls%taus, kind=int64) + size(ls%taus2, kind=int64) + size(ls%ctile, kind=int64) + &
                            size(ls%btd, kind=int64) + size(ls%ovovp, kind=int64) + size(ls%ymat, kind=int64) + &
                            size(ls%gmat, kind=int64))
            call check(error, held == ls%bytes, "c_tile "//to_string(tiles(k))//", d_block "//to_string(blocks(m))// &
                       ": the planner counts "//to_string(ls%bytes)//" bytes, the arrays hold "//to_string(held))
            if (allocated(error)) return
            nv8 = nv
            call check(error, size(ls%ctile, kind=int64) == nv8*ls%c_tile*ls%naux .and. &
                       size(ls%btd, kind=int64) == nv8*merge(0, ls%d_block, ls%c_tile >= nv)*ls%naux, &
                       "ctile is v c_tile naux and btd v d_block naux, or empty when one tile covers every row c")
            if (allocated(error)) return
            ! the untiled plan costs what the whole bt did: v^2 naux for the dressed factor, no btd
            if (ls%c_tile >= nv) then
               call check(error, size(ls%btd) == 0 .and. size(ls%ctile, kind=int64) == nv8*nv*ls%naux, &
                          "untiled: ctile alone holds the dressed factor ("//to_string(size(ls%ctile, kind=int64))// &
                          " numbers), btd is empty")
            end if
            if (allocated(error)) return
            call check(error, ls%c_tile == merge(tiles(k), nv, tiles(k) > 0) .and. &
                       ls%d_block == merge(blocks(m), merge(nv, ls%c_tile, ls%c_tile >= nv), blocks(m) > 0), &
                       "the plan is the caller's; else the whole range untiled, d_block = c_tile tiled")
            if (allocated(error)) return
            call ls%release()
         end do
      end do
      ! the index cap: at v 1002, naux 2300 neither buffer has more than 2^31 - 1 elements, whatever the tile asked for
      opts = trc_rccsd_ladder_options_t()
      opts%form = RCCSD_LADDER_HALF
      call rccsd_ladder_half_plan_options(28, 1002, 2300, opts, 80_int64*1000000000_int64, ct, db, dblk)
      call check(error, int(ct, int64)*1002*2300 <= INDEX_MAX .and. int(dblk, int64)*1002*2300 <= INDEX_MAX .and. &
                 ct >= 1 .and. dblk >= 1 .and. dblk < 1002, "v 1002, naux 2300: tile "//to_string(ct)//" and block "// &
                 to_string(dblk)//" rows are cut to an index")
      if (allocated(error)) return
      opts%c_tile = 1002
      opts%d_block = 1002
      call rccsd_ladder_half_plan_options(28, 1002, 2300, opts, 80_int64*1000000000_int64, ct, db, dblk)
      call check(error, int(ct, int64)*1002*2300 <= INDEX_MAX .and. int(dblk, int64)*1002*2300 <= INDEX_MAX, &
                 "a caller's whole tile and block are cut to an index too: "//to_string(ct)//", "//to_string(dblk))
   end subroutine test_planner_bytes

   subroutine ensure_fixture()
      type(trc_scf_result_t) :: res
      type(trc_rccsd_ints_options_t) :: bopts
      integer, allocatable :: zint(:), seed(:)
      integer :: nocc, nseed, dev, no, nv, a, b, i, j
      real(dp), allocatable :: t0(:, :, :, :)

      if (built) return
      built = .true.
      dev = trc_bind_device(0)
      call load_molecule(1, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_ladder_tiles: this build's density-fitting kernels stop below the RIFIT shells"
         return
      end if
      call run_scf(bas, nocc, res)
      call la%init(2)
      bopts%nalpha = nocc
      bopts%nbeta = nocc
      bopts%nfrozen = MOL_NFROZEN(1)
      call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
      if (ints%status%has_error()) error stop "check_rccsd_ladder_tiles: build: "//ints%status%get_message()
      no = ints%no
      nv = ints%nv
      call random_seed(size=nseed)
      allocate (seed(nseed))
      seed = 20261203
      call random_seed(put=seed)
      allocate (t0(no, no, nv, nv))
      call random_number(t0)
      t0 = t0 - 0.5_dp
      call inter%init(no, nv)
      ! pair-symmetric tau(i,j,a,b) = tau(j,i,b,a), as every production tau is
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  inter%tau(i, j, a, b) = 0.5_dp*(t0(i, j, a, b) + t0(j, i, b, a))
               end do
            end do
         end do
      end do
      !$acc update device(inter%tau)
      call amps%init(no, nv)
      call random_number(amps%t1)
      amps%t1 = 0.2_dp*(amps%t1 - 0.5_dp)
      call amps%push()
   end subroutine ensure_fixture

   subroutine release_fixture()
      ! every release below is safe on what was never built
      call inter%release()
      call amps%release()
      call ints%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine release_fixture

end module check_rccsd_ladder_tiles_suite

program check_rccsd_ladder_tiles
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_ladder_tiles_suite, only: collect_check_rccsd_ladder_tiles, release_fixture
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_ladder_tiles, error_unit, stat, parallel=.false.)
   call release_fixture()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_ladder_tiles
