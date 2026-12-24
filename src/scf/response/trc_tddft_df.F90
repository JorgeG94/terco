module trc_tddft_df
   !!
   !! The two-electron part of the TDA and RPA excitation operators over a density-fitted
   !! (--df) RHF/RKS reference, with every four-centre integral replaced by the fit the
   !! SCF converged with, (pq|rs) = sum_Q B^Q_pq B^Q_rs (B = T L^-T, `df_jk_t%bpk`):
   !!
   !!     J[x]_ia  = sum_jb (ia|jb) x_jb
   !!     K1[x]_ia = sum_jb (ij|ab) x_jb
   !!     K2[x]_ia = sum_jb (ib|ja) x_jb
   !!
   !! `trc_tddft` combines them (its header has the derivation): TDA 2 J - c_x K1; RPA
   !! (A+B) 4 J - c_x (K1 + K2) and (A-B) -c_x (K1 - K2). A triplet has no J
   !! (`df_request_t%coulomb`): its J products are skipped. The XC kernel is not here.
   !!
   !! `setup` takes the packed B over from `df_jk_t` (a move, no copy) and `restore`
   !! returns it, so no application needs the fit passed down.
   !!
   !! Tensors are built once per solve from one pass over the packed B, for chunks of np
   !! auxiliary functions in the fit's Cartesian AO space (a spherical auxiliary set is
   !! already folded into B): boo(i, j, Q) (exchange only), bov(Q, i, a), and bvv(a, Q, b)
   !! (exchange only). They come from one half-transform GEMM and three batched GEMMs, the
   !! construction `df_rotation_t` uses for CPHF.
   !!
   !! One application on nvec trial vectors is done chunk by chunk (outer) and in groups of
   !! at most VMAX vectors (inner). Each product is one GEMM or one batched GEMM, with the
   !! auxiliary contraction always inside a GEMM, so no reduction kernel is needed. bov
   !! stores the auxiliary index fastest, so the K2 pairs are contiguous. K2 contracts x
   !! with the small occupied index first, which is about nvir/nocc times fewer flops than
   !! the virtual-first order.
   !!
   !! Memory: bvv is nvir^2 naux doubles and may not fit beside the packed B. `setup`
   !! sizes the chunk `qblk` and the number of resident chunks `nres` from the device's
   !! free memory (half a gigabyte kept back). Non-resident chunks are rebuilt from the
   !! packed B inside each application, on the device, so a solve that does not fit is
   !! slower, not refused. If not one auxiliary function fits, the solve stops with `err`.
   !! TERCO_TDDFT_DF_BLOCK=<q> and TERCO_TDDFT_DF_RESIDENT=<m> force the blocked and rebuilt
   !! paths on a small molecule for testing; `tddft_df_set_blocks` does the same for a test
   !! program.
   !!
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_scf_df, only: df_jk_t
   use trc_scf_df_response, only: scf_df_response_unpack_columns
   use trc_device_memory, only: device_memory_free_bytes
   use trc_step_table, only: step_table_t
   use pic_timer, only: timer_type
   implicit none
   private

   public :: df_excitation_t, df_request_t, tddft_df_set_blocks
   public :: tddft_df_combine_tda, tddft_df_combine_tda_j, tddft_df_combine_rpa, tddft_df_combine_rpa_j
   public :: ST_DF_SETUP, ST_DF_STREAM, ST_DF_J, ST_DF_K1, ST_DF_K2, ST_DF_FXC, ST_DF_REST, ST_DF_HOST

   integer, parameter :: ST_DF_SETUP = 1, ST_DF_STREAM = 2, ST_DF_J = 3, ST_DF_K1 = 4, ST_DF_K2 = 5, &
                         ST_DF_FXC = 6, ST_DF_REST = 7, ST_DF_HOST = 8, N_STEPS = 8
   !! The rows of `df_excitation_t%tbl`: the MO blocks at setup, the blocks rebuilt inside applications, the
   !! Coulomb, (ij|ab) and (ib|ja) products, the XC kernel (filled by trc_tddft) and everything else of an
   !! application (reorderings, combinations, the diagonal, the transfers of the trial vectors) and the Davidson
   !! iteration's own host work between two applications (subspace, Ritz vectors, residuals, orthogonalisation).
   character(len=24), parameter :: STEP_NAMES(N_STEPS) = [character(len=24) :: "MO blocks (setup)", &
                                                          "MO blocks (rebuilt)", "coulomb  (ia|jb)", &
                                                          "exchange (ij|ab)", "exchange (ib|ja)", &
                                                          "xc kernel", "rest of the matvec", "davidson (host)"]

   integer, parameter :: VMAX = 16
   !! Trial vectors per pass over the blocks: the Davidson's new vectors of an iteration are 5 to 30.
   integer(int64), parameter, public :: DF_RESERVE = 536870912_int64
   !! Device bytes kept back for the libraries.
   integer(int64), parameter :: UNKNOWN_FREE = huge(0_int64)/4
   !! What an unknown free memory counts as (the host build has no device to ask, as `device_memory_fits`: every
   !! request fits), far from overflowing the sums below.

   integer, save :: force_qblk = 0
   integer, save :: force_resident = -1
   logical, save :: env_read = .false.

   type :: df_blocks_t
      !! The MO blocks of consecutive auxiliary functions, flat: for a chunk of np functions starting at p0,
      !! boo (nocc, nocc, np), bov (np, nocc, nvir) and bvv (nvir, np, nvir) (module header). Resident blocks hold
      !! every chunk, chunk c at the offset of its first function; the slot holds one chunk at the start.
      logical :: slot = .false.
      real(dp), allocatable :: boo(:), bov(:), bvv(:)
      !! Device-resident.
   end type df_blocks_t

   type :: df_plan_t
      !! The sizes `choose_blocks` plans from.
      integer :: n = 0, nocc = 0, nvir = 0, naux = 0
      logical :: exchange = .false.
      logical :: k2 = .false.
      integer :: nvec_max = VMAX
   end type df_plan_t

   type :: df_request_t
      !! What the caller will ask of the blocks.
      logical :: exchange = .false.
      !! Exchange blocks (a hybrid reference).
      logical :: k2 = .false.
      !! K2 products will be asked for (the RPA with exchange): the K2 scratch is allocated only then.
      integer :: nvec_max = VMAX
      !! The most trial vectors one application will be given; sizes the per-group scratch reserve.
      integer(int64) :: extra_bytes = 0
      !! Device bytes left to the caller beside this object.
      logical :: coulomb = .true.
      !! J products will be asked for; false (a triplet) and `jx` is returned zero without a launch over the blocks.
   end type df_request_t

   type :: df_pass_t
      !! One chunk against one group of vectors: the chunk's first auxiliary function and size, the group's size,
      !! its first vector and its place in the group-major scratch.
      integer :: p0 = 1, np = 0, g = 0, g0 = 0, grp = 1
      logical :: want_k2 = .false.
   end type df_pass_t

   type :: df_excitation_t
      !! The fitted MO blocks of one fit and one set of orbitals, device-resident, and the scratch of an application.
      logical :: ready = .false.
      integer :: n = 0, nocc = 0, nvir = 0, naux = 0, npack = 0
      integer :: qblk = 0
      !! Auxiliary functions per chunk.
      integer :: nres = 0
      !! Auxiliary functions (a whole number of chunks, or all) whose blocks stay resident.
      integer :: ngrp = 0
      !! Vector groups the group-major scratch below has room for.
      integer :: max_nvec = 0, max_ngrp = 0
      !! The most vectors, and vector groups, one `apply` received (what the solve actually asked of the blocks).
      logical :: exchange = .false.
      !! boo and bvv exist (a hybrid reference).
      logical :: coulomb = .true.
      !! J is formed (`df_request_t%coulomb`).
      logical :: k2 = .false.
      !! The K2 scratch exists (`df_request_t%k2`).
      real(dp), allocatable :: bpk(:, :)
      !! The fit's packed B, taken over from the `df_jk_t` by `setup` and handed back by `restore`; device-resident.
      real(dp), allocatable :: cmo(:, :)
      !! (n, nocc + nvir): the fit's AO orbitals, occupied first; device-resident.
      type(df_blocks_t) :: res, slot
      !! The resident chunks, and the slot a rebuilt chunk is made in (allocated only when some chunk is not resident).
      real(dp), allocatable :: tens(:, :, :), half(:)
      !! One chunk of unpacked B and its half-transform; device-resident, held only for the rebuilt chunks.
      real(dp), allocatable :: w(:), tq(:)
      !! An application's scratch, per chunk: the K1 and K2 intermediates and the Coulomb vector; device-resident.
      real(dp), allocatable :: xk(:), xq(:), k1t(:), k2t(:)
      !! Per group of at most VMAX vectors (group-major, nocc nvir VMAX each): x reordered for K1 and for K2 and
      !! the two accumulators; device-resident, held only with exchange.
      type(step_table_t) :: tbl
   contains
      procedure :: setup => df_excitation_setup
      procedure :: apply => df_excitation_apply
      procedure :: mo_integrals => df_excitation_mo_integrals
      procedure :: release => df_excitation_release
      procedure :: restore => df_excitation_restore
      procedure :: report => df_excitation_report
      procedure :: scratch_bytes => df_excitation_scratch_bytes
   end type df_excitation_t

contains

   subroutine tddft_df_set_blocks(qblk, resident)
      !! TESTING: force the chunk to `qblk` auxiliary functions (0 lifts it) and keep at most `resident` functions'
      !! blocks resident (a negative value lifts it, 0 rebuilds every chunk in every application). Read by the next
      !! `setup`; the environment's TERCO_TDDFT_DF_BLOCK and TERCO_TDDFT_DF_RESIDENT are read the first time `setup`
      !! runs, this overrides them.
      integer, intent(in) :: qblk, resident
      force_qblk = qblk
      force_resident = resident
      env_read = .true.
   end subroutine tddft_df_set_blocks

   subroutine read_block_environment()
      !! The two testing switches of the module header, once.
      character(len=32) :: v
      integer :: st, q
      if (env_read) return
      env_read = .true.
      call get_environment_variable("TERCO_TDDFT_DF_BLOCK", v, status=st)
      if (st == 0) then
         read (v, *, iostat=st) q
         if (st == 0 .and. q >= 1) force_qblk = q
      end if
      call get_environment_variable("TERCO_TDDFT_DF_RESIDENT", v, status=st)
      if (st == 0) then
         read (v, *, iostat=st) q
         if (st == 0 .and. q >= 0) force_resident = q
      end if
   end subroutine read_block_environment

   subroutine choose_blocks(plan, extra, qblk, nres, err)
      !! The chunk and the resident functions of the module header, from the free device memory less `extra` (bytes the
      !! caller will hold beside this object). `err` carries the sizes when not even one auxiliary function fits.
      type(df_plan_t), intent(in) :: plan
      integer(int64), intent(in) :: extra
      integer, intent(out) :: qblk, nres
      type(error_t), intent(inout) :: err
      integer(int64) :: free, avail, per_res, per_apply, per_build, fixed, per_all, left
      integer(int64) :: n8, no8, nv8, nrow, v8, ngrp8
      integer :: nchunk

      n8 = plan%n
      no8 = plan%nocc
      nv8 = plan%nvir
      v8 = VMAX
      nrow = merge(no8 + nv8, no8, plan%exchange)
      per_res = 8_int64*(no8*nv8 + merge(no8*no8 + nv8*nv8, 0_int64, plan%exchange))
      ! Per auxiliary function of the chunk: the Coulomb vector, and with exchange the K1/K2 intermediate (a pure
      ! functional has none, a third of the budget otherwise charged for nothing).
      per_apply = 8_int64*(merge(no8*v8*max(nv8, no8), 0_int64, plan%exchange) + v8)
      per_build = 8_int64*(n8*n8 + nrow*n8)
      ! The group-major scratch, for the groups of the largest application: x reordered for K1 and the K1
      ! accumulator, and with K2 the reordering and accumulator of K2 as well.
      ngrp8 = (max(plan%nvec_max, 1) + VMAX - 1)/VMAX
      fixed = merge(8_int64*(2_int64 + merge(2_int64, 0_int64, plan%k2))*no8*nv8*v8*ngrp8, 0_int64, plan%exchange)
      free = device_memory_free_bytes()
      if (free < 0) free = UNKNOWN_FREE
      avail = free - DF_RESERVE - extra
      per_all = per_res + per_apply + per_build
      if (avail < fixed + per_all) then
         call err%set(ERROR_VALIDATION, "trc_tddft: the density-fitted excitation operator needs at least "// &
                      to_string(real(fixed + per_all, dp)/1.0e9_dp, "f8.3")//" GB of device memory (one auxiliary "// &
                      "function of "//to_string(plan%naux)//", "//to_string(plan%nocc)//" occupied and "// &
                      to_string(plan%nvir)//" virtual orbitals) beside "// &
                      to_string(real(DF_RESERVE + extra, dp)/1.0e9_dp, "f8.3")//" GB held back for the libraries and "// &
                      "the caller, and "//to_string(real(free, dp)/1.0e9_dp, "f8.3")// &
                      " GB are free: use a smaller basis or a device with more memory")
         qblk = 0
         nres = 0
         return
      end if
      ! A third of what is left goes to the chunk's scratch, the rest to resident blocks.
      qblk = int(min(int(plan%naux, int64), max(1_int64, (avail/3 - fixed)/per_all)))
      call read_block_environment()
      if (force_qblk >= 1) qblk = min(qblk, force_qblk)
      nchunk = (plan%naux + qblk - 1)/qblk
      left = avail - fixed - int(qblk, int64)*per_all
      nres = int(min(int(nchunk, int64), left/(per_res*int(qblk, int64))))*qblk
      if (nres >= plan%naux) nres = plan%naux
      if (force_resident >= 0 .and. force_resident < plan%naux) nres = min(nres, (force_resident/qblk)*qblk)
   end subroutine choose_blocks

   subroutine allocate_blocks(blocks, plan, nfunc, slot)
      !! Storage for the blocks of `nfunc` auxiliary functions, on the device.
      type(df_blocks_t), intent(inout) :: blocks
      type(df_plan_t), intent(in) :: plan
      integer, intent(in) :: nfunc
      logical, intent(in) :: slot
      integer(int64) :: no8, nv8
      no8 = plan%nocc
      nv8 = plan%nvir
      blocks%slot = slot
      allocate (blocks%bov(max(1_int64, no8*nv8*nfunc)))
      !$acc enter data create(blocks%bov)
      if (plan%exchange) then
         allocate (blocks%boo(max(1_int64, no8*no8*nfunc)), blocks%bvv(max(1_int64, nv8*nv8*nfunc)))
         !$acc enter data create(blocks%boo, blocks%bvv)
      else
         ! Never read without exchange, but passed along: one element keeps the actual argument defined.
         allocate (blocks%boo(1), blocks%bvv(1))
      end if
   end subroutine allocate_blocks

   subroutine free_blocks(blocks, exchange)
      type(df_blocks_t), intent(inout) :: blocks
      logical, intent(in) :: exchange
      if (allocated(blocks%bov)) then
         !$acc exit data delete(blocks%bov)
         deallocate (blocks%bov)
      end if
      if (allocated(blocks%boo) .and. exchange) then
         !$acc exit data delete(blocks%boo, blocks%bvv)
      end if
      if (allocated(blocks%boo)) deallocate (blocks%boo)
      if (allocated(blocks%bvv)) deallocate (blocks%bvv)
   end subroutine free_blocks

   subroutine df_excitation_setup(this, dfjk, lp, cocc, cvir, req, err)
      !! The MO blocks of `dfjk`'s fit for the orbitals `cocc` (n, nocc) and `cvir` (n, nvir) (host, the fit's AO
      !! space), as `req` says (exchange blocks, K2 scratch, the largest application, the bytes left to the caller). The packed B
      !! moves from `dfjk` into this object until `restore`. `err` carries a memory refusal; nothing is taken then.
      class(df_excitation_t), intent(inout) :: this
      type(df_jk_t), intent(inout) :: dfjk
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: cocc(:, :), cvir(:, :)
      type(df_request_t), intent(in) :: req
      type(error_t), intent(inout) :: err
      type(df_plan_t) :: plan
      logical :: exchange
      integer(int64) :: no8, nv8, nrow
      integer :: n, naux, npack, no, nv, c, nchunk, p0, np
      type(timer_type) :: tc

      call this%release()
      if (allocated(this%bpk) .or. .not. allocated(dfjk%bpk)) then
         call err%set(ERROR_VALIDATION, "trc_tddft: the density-fitted excitation operator needs the fit's packed B "// &
                      "in place: it is lent to another operator, or the fit was released")
         return
      end if
      call dfjk%dims(n, naux, npack)
      no = size(cocc, 2)
      nv = size(cvir, 2)
      if (size(cocc, 1) /= n .or. size(cvir, 1) /= n) then
         call err%set(ERROR_VALIDATION, "trc_tddft: the orbitals are not in the fit's AO space (" &
                      //to_string(size(cocc, 1))//" functions against the fit's "//to_string(n)//")")
         return
      end if
      exchange = req%exchange
      plan = df_plan_t(n, no, nv, naux, exchange, req%k2 .and. exchange, req%nvec_max)
      call choose_blocks(plan, req%extra_bytes, this%qblk, this%nres, err)
      if (err%has_error()) return
      this%exchange = exchange
      this%coulomb = req%coulomb
      this%k2 = plan%k2
      this%n = n
      this%nocc = no
      this%nvir = nv
      this%naux = naux
      this%npack = npack
      no8 = no
      nv8 = nv
      nrow = merge(no8 + nv8, no8, exchange)
      nchunk = (naux + this%qblk - 1)/this%qblk
      call global_logger%info("  tddft df: "//to_string(naux)//" auxiliary functions in "//to_string(nchunk)// &
                              " chunk(s) of "//to_string(this%qblk)//", "//to_string(this%nres)//" resident, exchange "// &
                              "blocks "//merge("on ", "off", exchange))
      call this%tbl%init("tddft df", STEP_NAMES)

      call move_alloc(dfjk%bpk, this%bpk)
      allocate (this%cmo(n, no + nv))
      this%cmo(:, 1:no) = cocc
      this%cmo(:, no + 1:no + nv) = cvir
      !$acc enter data copyin(this%cmo)
      call allocate_blocks(this%res, plan, this%nres, .false.)
      if (this%nres < naux) call allocate_blocks(this%slot, plan, this%qblk, .true.)
      allocate (this%tens(n, n, this%qblk), this%half(nrow*int(n, int64)*int(this%qblk, int64)))
      !$acc enter data create(this%tens, this%half)
      this%ready = .true.

      call this%tbl%step_on(lp, ST_DF_SETUP, tc)
      do c = 1, nchunk
         p0 = (c - 1)*this%qblk + 1
         np = min(this%qblk, naux - p0 + 1)
         if (p0 + np - 1 > this%nres) exit
         call build_chunk(this, lp, this%res, p0, np)
      end do
      call this%tbl%step_off(lp, ST_DF_SETUP, tc)
      ! The unpack and half-transform scratch is needed again only by chunks rebuilt inside an application.
      if (this%nres >= naux) then
         !$acc exit data delete(this%tens, this%half)
         deallocate (this%tens, this%half)
      end if
   end subroutine df_excitation_setup

   subroutine build_chunk(this, lp, blocks, p0, np)
      !! The blocks of auxiliary functions p0 .. p0 + np - 1 into `blocks` (at their own position when resident, at
      !! the start for the slot): one unpack, one half-transform GEMM, three batched GEMMs (module header).
      type(df_excitation_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      type(df_blocks_t), intent(inout) :: blocks
      integer, intent(in) :: p0, np
      type(trc_gemm_batch_t) :: gb
      integer :: n, no, nv, nrow
      integer(int64) :: n8, nrow8, first, ob, ov, vv

      n = this%n
      no = this%nocc
      nv = this%nvir
      n8 = n
      nrow = merge(no + nv, no, this%exchange)
      nrow8 = nrow
      first = merge(0, p0 - 1, blocks%slot)
      ob = first*no*no
      ov = first*no*nv
      vv = first*nv*nv
      call scf_df_response_unpack_columns(n, this%npack, this%naux, np, p0, this%bpk, this%tens)
      ! half(p, nu q) = sum_mu C(mu, p) B^q(mu, nu), p over the occupied (and virtual) orbitals.
      call lp%gemm("T", "N", nrow, n*np, n, 1.0_dp, this%cmo, n, this%tens, n, 0.0_dp, this%half, nrow)
      ! B^q_ia = half_o^q C_v, as (i, a, q) into the unpack scratch (free once the half-transform is made), then
      ! turned to (q, i, a): the auxiliary index fastest makes the K2 products plain GEMMs (module header).
      gb = trc_gemm_batch(no, nv, n, np, lda=nrow, ldb=n, ldc=no, sa=nrow8*n8, sb=0_int64, sc=int(no, int64)*nv)
      call lp%gemm_batched(gb, this%half, this%cmo(1, no + 1), this%tens)
      call lp%transpose(no*nv, np, this%tens, no*nv, blocks%bov(ov + 1), np)
      if (.not. this%exchange) return
      ! B^q_ij = half_o^q C_o
      gb = trc_gemm_batch(no, no, n, np, lda=nrow, ldb=n, ldc=no, sa=nrow8*n8, sb=0_int64, sc=int(no, int64)**2)
      call lp%gemm_batched(gb, this%half, this%cmo, blocks%boo(ob + 1))
      ! B^q_ab = half_v^q C_v, written as (b, q, a): the (b, q) pair contiguous for the contractions
      gb = trc_gemm_batch(nv, nv, n, np, lda=nrow, ldb=n, ldc=nv*np, sa=nrow8*n8, sb=0_int64, sc=int(nv, int64))
      call lp%gemm_batched(gb, this%half(no + 1), this%cmo(1, no + 1), blocks%bvv(vv + 1))
   end subroutine build_chunk

   subroutine df_excitation_apply(this, lp, nvec, x, jx, k1, k2, want_k2)
      !! jx(:, k) = J[x_k] and, with exchange, k1(:, k) = K1[x_k] and (`want_k2`) k2(:, k) = K2[x_k] for the nvec
      !! vectors x(:, k) (nocc nvir flattened), all device-resident, in one pass over the blocks: the chunks are the
      !! outer loop and the groups of at most VMAX vectors the inner one (module header). `k1` is not touched
      !! without exchange, `k2` unless `want_k2`; `jx` is zero without `coulomb`.
      class(df_excitation_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc*this%nvir, nvec)
      real(dp), intent(inout) :: jx(this%nocc*this%nvir, nvec)
      real(dp), intent(inout), optional :: k1(this%nocc*this%nvir, nvec), k2(this%nocc*this%nvir, nvec)
      !! `k1` is needed with exchange, `k2` with `want_k2`; a pure functional's caller allocates neither.
      logical, intent(in) :: want_k2
      type(df_pass_t) :: pass
      type(timer_type) :: tc
      integer :: c, nchunk, grp, ngrp, no, nv, nov
      logical :: resident

      if (.not. this%ready) error stop "trc_tddft_df: apply before setup"
      if (want_k2 .and. .not. this%k2) error stop "trc_tddft_df: K2 asked for without df_request_t%k2"
      no = this%nocc
      nv = this%nvir
      nov = no*nv
      ngrp = (nvec + VMAX - 1)/VMAX
      this%max_nvec = max(this%max_nvec, nvec)
      this%max_ngrp = max(this%max_ngrp, ngrp)
      call ensure_scratch(this, ngrp)
      nchunk = (this%naux + this%qblk - 1)/this%qblk
      call this%tbl%step_on(lp, ST_DF_REST, tc)
      if (this%exchange) then
         do grp = 1, ngrp
            pass%g0 = (grp - 1)*VMAX
            pass%g = min(VMAX, nvec - pass%g0)
            call reorder_x(no, nv, pass%g, x(1, pass%g0 + 1), this%xk((grp - 1)*nov*VMAX + 1))
            if (want_k2) call reorder_xq(no, nv, pass%g, x(1, pass%g0 + 1), this%xq((grp - 1)*nov*VMAX + 1))
         end do
      end if
      if (.not. this%coulomb) call zero_vector(int(nov, int64)*nvec, jx)
      call this%tbl%step_off(lp, ST_DF_REST, tc)
      do c = 1, nchunk
         ! A triplet of a pure functional has no product to form.
         if (.not. (this%coulomb .or. this%exchange)) exit
         pass%p0 = (c - 1)*this%qblk + 1
         pass%np = min(this%qblk, this%naux - pass%p0 + 1)
         pass%want_k2 = want_k2
         resident = pass%p0 + pass%np - 1 <= this%nres
         if (.not. resident) then
            call this%tbl%step_on(lp, ST_DF_STREAM, tc)
            call build_chunk(this, lp, this%slot, pass%p0, pass%np)
            call this%tbl%step_off(lp, ST_DF_STREAM, tc)
         end if
         do grp = 1, ngrp
            pass%grp = grp
            pass%g0 = (grp - 1)*VMAX
            pass%g = min(VMAX, nvec - pass%g0)
            if (resident) then
               call chunk_products(this, lp, this%res, pass, x(1, pass%g0 + 1), jx(1, pass%g0 + 1))
            else
               call chunk_products(this, lp, this%slot, pass, x(1, pass%g0 + 1), jx(1, pass%g0 + 1))
            end if
         end do
      end do
      call this%tbl%step_on(lp, ST_DF_REST, tc)
      if (this%exchange) then
         do grp = 1, ngrp
            pass%g0 = (grp - 1)*VMAX
            pass%g = min(VMAX, nvec - pass%g0)
            call restore_k1(no, nv, pass%g, this%k1t((grp - 1)*nov*VMAX + 1), k1(1, pass%g0 + 1))
            if (want_k2) call restore_k2(no, nv, pass%g, this%k2t((grp - 1)*nov*VMAX + 1), k2(1, pass%g0 + 1))
         end do
      end if
      call this%tbl%step_off(lp, ST_DF_REST, tc)
   end subroutine df_excitation_apply

   subroutine df_excitation_mo_integrals(this, lp, coul, exch)
      !! The two fitted MO integral blocks the orbital Hessian is made of, whole: coul((i, a), (j, b)) = (ia|jb)
      !! and exch(b, (i, j), a) = (ij|ab), each compound index running its first member fastest. They are what
      !! `apply` contracts with trial vectors; for a problem small enough to hold nov^2 doubles twice, one GEMM
      !! and one batched GEMM per chunk replace nov vectors through `apply`, with (nvir + 3 nocc)/2 times fewer
      !! operations. Both arrays are device-resident; the object must have been set up with exchange.
      class(df_excitation_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(inout) :: coul(this%nocc*this%nvir, this%nocc*this%nvir)
      real(dp), intent(inout) :: exch(this%nvir, this%nocc*this%nocc, this%nvir)
      integer :: c, p0, np

      if (.not. this%ready) error stop "trc_tddft_df: mo_integrals before setup"
      if (.not. this%exchange) error stop "trc_tddft_df: mo_integrals needs the exchange blocks"
      do c = 1, (this%naux + this%qblk - 1)/this%qblk
         p0 = (c - 1)*this%qblk + 1
         np = min(this%qblk, this%naux - p0 + 1)
         if (p0 + np - 1 <= this%nres) then
            call chunk_integrals(this, lp, this%res, p0, np, coul, exch)
         else
            call build_chunk(this, lp, this%slot, p0, np)
            call chunk_integrals(this, lp, this%slot, p0, np, coul, exch)
         end if
      end do
   end subroutine df_excitation_mo_integrals

   subroutine chunk_integrals(this, lp, blocks, p0, np, coul, exch)
      !! One chunk's part of `mo_integrals`. The first chunk starts the accumulations (beta = 0), the others add.
      type(df_excitation_t), intent(in) :: this
      type(trc_linalg_t), intent(inout) :: lp
      type(df_blocks_t), intent(in) :: blocks
      integer, intent(in) :: p0, np
      real(dp), intent(inout) :: coul(this%nocc*this%nvir, this%nocc*this%nvir)
      real(dp), intent(inout) :: exch(this%nvir, this%nocc*this%nocc, this%nvir)
      type(trc_gemm_batch_t) :: gb
      integer :: no, nv, nov
      integer(int64) :: first
      real(dp) :: beta

      no = this%nocc
      nv = this%nvir
      nov = no*nv
      first = merge(0, p0 - 1, blocks%slot)
      beta = merge(0.0_dp, 1.0_dp, p0 == 1)
      call lp%gemm("T", "N", nov, nov, np, 1.0_dp, blocks%bov(first*no*nv + 1), np, blocks%bov(first*no*nv + 1), np, &
                   beta, coul, nov)
      ! exch(b, ij, a) += sum_Q B_vv(b, Q, a) B_oo(ij, Q), batched over a: B_vv keeps Q between its orbitals.
      gb = trc_gemm_batch(nv, no*no, np, nv, lda=nv, ldb=no*no, ldc=nv, sa=int(nv, int64)*np, sb=0_int64, &
                          sc=int(nv, int64)*no*no, transb="T")
      call lp%gemm_batched(gb, blocks%bvv(first*nv*nv + 1), blocks%boo(first*no*no + 1), exch, beta=beta)
   end subroutine chunk_integrals

   function df_excitation_scratch_bytes(this) result(bytes)
      !! Bytes of the device storage `choose_blocks` budgets, as now allocated: the resident blocks (counted only
      !! when some are resident, the one-element placeholders are not), the slot, the unpack and half-transform
      !! scratch, the per-chunk scratch and the group-major vectors. Not the orbitals or the lent packed B.
      class(df_excitation_t), intent(in) :: this
      integer(int64) :: bytes
      bytes = 0
      if (this%nres > 0) bytes = bytes + blocks_bytes(this%res, this%exchange)
      bytes = bytes + blocks_bytes(this%slot, this%exchange)
      if (allocated(this%tens)) bytes = bytes + 8_int64*size(this%tens, kind=int64)
      if (allocated(this%half)) bytes = bytes + 8_int64*size(this%half, kind=int64)
      if (allocated(this%w)) bytes = bytes + 8_int64*size(this%w, kind=int64)
      if (allocated(this%tq)) bytes = bytes + 8_int64*size(this%tq, kind=int64)
      if (allocated(this%xk)) bytes = bytes + 8_int64*size(this%xk, kind=int64)
      if (allocated(this%k1t)) bytes = bytes + 8_int64*size(this%k1t, kind=int64)
      if (allocated(this%xq)) bytes = bytes + 8_int64*size(this%xq, kind=int64)
      if (allocated(this%k2t)) bytes = bytes + 8_int64*size(this%k2t, kind=int64)
   end function df_excitation_scratch_bytes

   pure function blocks_bytes(blocks, exchange) result(bytes)
      !! The blocks' bytes; without exchange `boo` and `bvv` are one-element placeholders, not storage.
      type(df_blocks_t), intent(in) :: blocks
      logical, intent(in) :: exchange
      integer(int64) :: bytes
      bytes = 0
      if (allocated(blocks%bov)) bytes = bytes + 8_int64*size(blocks%bov, kind=int64)
      if (allocated(blocks%boo) .and. exchange) bytes = bytes + 8_int64*size(blocks%boo, kind=int64)
      if (allocated(blocks%bvv) .and. exchange) bytes = bytes + 8_int64*size(blocks%bvv, kind=int64)
   end function blocks_bytes

   subroutine ensure_scratch(this, ngrp)
      !! The per-application scratch, on the device: the per-chunk intermediates once, the group-major vectors for
      !! at least `ngrp` groups (grown, never shrunk, until `release`).
      type(df_excitation_t), intent(inout) :: this
      integer, intent(in) :: ngrp
      integer(int64) :: no8, nv8, sz

      no8 = this%nocc
      nv8 = this%nvir
      if (.not. allocated(this%tq)) then
         allocate (this%tq(int(this%qblk, int64)*VMAX))
         !$acc enter data create(this%tq)
      end if
      if (.not. this%exchange) return
      if (.not. allocated(this%w)) then
         allocate (this%w(no8*VMAX*max(nv8, no8)*this%qblk))
         !$acc enter data create(this%w)
      end if
      if (ngrp <= this%ngrp) return
      if (allocated(this%xk)) then
         !$acc exit data delete(this%xk, this%k1t)
         deallocate (this%xk, this%k1t)
      end if
      if (allocated(this%xq)) then
         !$acc exit data delete(this%xq, this%k2t)
         deallocate (this%xq, this%k2t)
      end if
      sz = no8*nv8*VMAX*ngrp
      allocate (this%xk(sz), this%k1t(sz))
      !$acc enter data create(this%xk, this%k1t)
      if (this%k2) then
         allocate (this%xq(sz), this%k2t(sz))
         !$acc enter data create(this%xq, this%k2t)
      end if
      this%ngrp = ngrp
   end subroutine ensure_scratch

   subroutine chunk_products(this, lp, blocks, pass, x, jx)
      !! One chunk's contributions of np auxiliary functions to J, K1 and K2 of the g vectors of `pass` (module
      !! header): J into `jx`, K1 and K2 into the group's slices of the accumulators. The first chunk starts the
      !! accumulations (beta = 0), the others add.
      type(df_excitation_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      type(df_blocks_t), intent(inout) :: blocks
      type(df_pass_t), intent(in) :: pass
      real(dp), intent(in) :: x(this%nocc*this%nvir, pass%g)
      real(dp), intent(inout) :: jx(this%nocc*this%nvir, pass%g)
      type(trc_gemm_batch_t) :: gb
      type(timer_type) :: tc
      integer :: no, nv, nov, np, g
      integer(int64) :: first, ob, ov, vv, xo
      real(dp) :: beta

      no = this%nocc
      nv = this%nvir
      nov = no*nv
      np = pass%np
      g = pass%g
      first = merge(0, pass%p0 - 1, blocks%slot)
      ob = first*no*no
      ov = first*no*nv
      vv = first*nv*nv
      xo = int(pass%grp - 1, int64)*nov*VMAX
      beta = merge(0.0_dp, 1.0_dp, pass%p0 == 1)
      ! J: t = B_ov^T x, J += B_ov t
      if (this%coulomb) then
         call this%tbl%step_on(lp, ST_DF_J, tc)
         call lp%gemm("N", "N", np, g, nov, 1.0_dp, blocks%bov(ov + 1), np, x, nov, 0.0_dp, this%tq, np)
         call lp%gemm("T", "N", nov, g, np, 1.0_dp, blocks%bov(ov + 1), np, this%tq, np, beta, jx, nov)
         call this%tbl%step_off(lp, ST_DF_J, tc)
         call this%tbl%add_flop(ST_DF_J, 4_int64*np*nov*g)
      end if
      if (.not. this%exchange) return
      ! K1: W(i, k, b, Q) = sum_j B_oo(j, i, Q) x(j, k, b), K1(i, k, a) += W((i, k), (b, Q)) B_vv((b, Q), a)
      call this%tbl%step_on(lp, ST_DF_K1, tc)
      gb = trc_gemm_batch(no, g*nv, no, np, lda=no, ldb=no, ldc=no, sa=int(no, int64)**2, sb=0_int64, &
                          sc=int(no, int64)*g*nv, transa="T")
      call lp%gemm_batched(gb, blocks%boo(ob + 1), this%xk(xo + 1), this%w)
      call lp%gemm("N", "N", no*g, nv, nv*np, 1.0_dp, this%w, no*g, blocks%bvv(vv + 1), nv*np, beta, &
                   this%k1t(xo + 1), no*g)
      call this%tbl%step_off(lp, ST_DF_K1, tc)
      call this%tbl%add_flop(ST_DF_K1, 2_int64*np*no*g*nv*(no + nv))
      if (.not. pass%want_k2) return
      ! K2: u(Q, (j, k), i) = sum_b B_ov(Q, i, b) x(b, (j, k)), batched over i; then
      ! K2((k, i), a) += sum_(Q, j) u((Q, j), (k, i)) B_ov((Q, j), a)
      call this%tbl%step_on(lp, ST_DF_K2, tc)
      gb = trc_gemm_batch(np, no*g, nv, no, lda=np*no, ldb=nv, ldc=np, sa=int(np, int64), sb=0_int64, &
                          sc=int(np, int64)*no*g)
      call lp%gemm_batched(gb, blocks%bov(ov + 1), this%xq(xo + 1), this%w)
      call lp%gemm("T", "N", g*no, nv, np*no, 1.0_dp, this%w, np*no, blocks%bov(ov + 1), np*no, beta, &
                   this%k2t(xo + 1), g*no)
      call this%tbl%step_off(lp, ST_DF_K2, tc)
      call this%tbl%add_flop(ST_DF_K2, 4_int64*np*no*no*nv*g)
   end subroutine chunk_products

   subroutine zero_vector(n, x)
      !! x := 0, on the device.
      integer(int64), intent(in) :: n
      real(dp), intent(out) :: x(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         x(i) = 0.0_dp
      end do
   end subroutine zero_vector

   subroutine reorder_x(no, nv, g, x, xk)
      !! xk(j, k, b) = x(j, b, k): the vectors beside each other along the second index, so one GEMM
      !! against a shared block serves every vector.
      integer, intent(in) :: no, nv, g
      real(dp), intent(in) :: x(no*nv*g)
      real(dp), intent(out) :: xk(no*g*nv)
      integer(int64) :: t, no8, nv8
      integer :: j, b, k
      no8 = no
      nv8 = nv
      do concurrent(t=0:no8*nv8*g - 1) local(j, b, k)
         j = int(mod(t, no8)) + 1
         b = int(mod(t/no8, nv8)) + 1
         k = int(t/(no8*nv8)) + 1
         xk(j + no*(k - 1) + no*g*(b - 1)) = x(t + 1)
      end do
   end subroutine reorder_x

   subroutine reorder_xq(no, nv, g, x, xq)
      !! xq(b, j, k) = x(j, b, k): the virtual index fastest, the K2 products' right operand.
      integer, intent(in) :: no, nv, g
      real(dp), intent(in) :: x(no*nv*g)
      real(dp), intent(out) :: xq(nv*no*g)
      integer(int64) :: t, no8, nv8
      integer :: j, b, k
      no8 = no
      nv8 = nv
      do concurrent(t=0:no8*nv8*g - 1) local(j, b, k)
         j = int(mod(t, no8)) + 1
         b = int(mod(t/no8, nv8)) + 1
         k = int(t/(no8*nv8)) + 1
         xq(b + nv*(j - 1) + nv*no*(k - 1)) = x(t + 1)
      end do
   end subroutine reorder_xq

   subroutine restore_k1(no, nv, g, k1t, k1)
      !! k1(i, a, k) = k1t(i, k, a), the inverse of `reorder_x`'s layout.
      integer, intent(in) :: no, nv, g
      real(dp), intent(in) :: k1t(no*g*nv)
      real(dp), intent(out) :: k1(no*nv*g)
      integer(int64) :: t, no8, nv8
      integer :: i, a, k
      no8 = no
      nv8 = nv
      do concurrent(t=0:no8*nv8*g - 1) local(i, a, k)
         i = int(mod(t, no8)) + 1
         a = int(mod(t/no8, nv8)) + 1
         k = int(t/(no8*nv8)) + 1
         k1(t + 1) = k1t(i + no*(k - 1) + no*g*(a - 1))
      end do
   end subroutine restore_k1

   subroutine restore_k2(no, nv, g, k2t, k2)
      !! k2(i, a, k) = k2t(k, i, a): the K2 accumulator's layout back to the amplitudes'.
      integer, intent(in) :: no, nv, g
      real(dp), intent(in) :: k2t(g*no*nv)
      real(dp), intent(out) :: k2(no*nv*g)
      integer(int64) :: t, no8, nv8
      integer :: i, a, k
      no8 = no
      nv8 = nv
      do concurrent(t=0:no8*nv8*g - 1) local(i, a, k)
         i = int(mod(t, no8)) + 1
         a = int(mod(t/no8, nv8)) + 1
         k = int(t/(no8*nv8)) + 1
         k2(t + 1) = k2t(k + g*(i - 1) + g*no*(a - 1))
      end do
   end subroutine restore_k2

   subroutine tddft_df_combine_tda(nov, nvec, jscale, kscale, jx, k1, ax)
      !! ax := jscale J + (-kscale) K1 over the amplitudes flattened to one index, on the device.
      integer, intent(in) :: nov, nvec
      real(dp), intent(in) :: jscale, kscale
      real(dp), intent(in) :: jx(nov, nvec), k1(nov, nvec)
      real(dp), intent(out) :: ax(nov, nvec)
      integer(int64) :: t
      integer :: p, k
      do concurrent(t=0:int(nov, int64)*nvec - 1) local(p, k)
         p = int(mod(t, int(nov, int64))) + 1
         k = int(t/int(nov, int64)) + 1
         ax(p, k) = jscale*jx(p, k) - kscale*k1(p, k)
      end do
   end subroutine tddft_df_combine_tda

   subroutine tddft_df_combine_tda_j(nov, nvec, jscale, jx, ax)
      !! ax := jscale J (a pure functional: no exchange), on the device.
      integer, intent(in) :: nov, nvec
      real(dp), intent(in) :: jscale
      real(dp), intent(in) :: jx(nov, nvec)
      real(dp), intent(out) :: ax(nov, nvec)
      integer(int64) :: t
      integer :: p, k
      do concurrent(t=0:int(nov, int64)*nvec - 1) local(p, k)
         p = int(mod(t, int(nov, int64))) + 1
         k = int(t/int(nov, int64)) + 1
         ax(p, k) = jscale*jx(p, k)
      end do
   end subroutine tddft_df_combine_tda_j

   subroutine tddft_df_combine_rpa(nov, nvec, cx, jx, k1, k2, ax)
      !! ax(:, :, 1) := 4 J - c_x (K1 + K2) (A+B without its diagonal and XC kernel) and ax(:, :, 2) :=
      !! -c_x (K1 - K2) (A-B without its diagonal), on the device.
      integer, intent(in) :: nov, nvec
      real(dp), intent(in) :: cx
      real(dp), intent(in) :: jx(nov, nvec), k1(nov, nvec), k2(nov, nvec)
      real(dp), intent(out) :: ax(nov, nvec, 2)
      integer(int64) :: t
      integer :: p, k
      do concurrent(t=0:int(nov, int64)*nvec - 1) local(p, k)
         p = int(mod(t, int(nov, int64))) + 1
         k = int(t/int(nov, int64)) + 1
         ax(p, k, 1) = 4.0_dp*jx(p, k) - cx*(k1(p, k) + k2(p, k))
         ax(p, k, 2) = -cx*(k1(p, k) - k2(p, k))
      end do
   end subroutine tddft_df_combine_rpa

   subroutine tddft_df_combine_rpa_j(nov, nvec, jx, ax)
      !! ax(:, :, 1) := 4 J and ax(:, :, 2) := 0 (a pure functional: A-B is the diagonal), on the device.
      integer, intent(in) :: nov, nvec
      real(dp), intent(in) :: jx(nov, nvec)
      real(dp), intent(out) :: ax(nov, nvec, 2)
      integer(int64) :: t
      integer :: p, k
      do concurrent(t=0:int(nov, int64)*nvec - 1) local(p, k)
         p = int(mod(t, int(nov, int64))) + 1
         k = int(t/int(nov, int64)) + 1
         ax(p, k, 1) = 4.0_dp*jx(p, k)
         ax(p, k, 2) = 0.0_dp
      end do
   end subroutine tddft_df_combine_rpa_j

   subroutine df_excitation_report(this, t_total)
      !! The step table, one line per row.
      class(df_excitation_t), intent(in) :: this
      real(dp), intent(in) :: t_total
      if (allocated(this%tbl%names)) call this%tbl%report(t_total, 0, 1)
   end subroutine df_excitation_report

   subroutine df_excitation_restore(this, dfjk)
      !! Hand the packed B back to the `df_jk_t` it came from and free everything else. Safe on an object that was
      !! never set up. Call it once the solve is over, on every path.
      class(df_excitation_t), intent(inout) :: this
      type(df_jk_t), intent(inout) :: dfjk
      call this%release()
      if (allocated(this%bpk)) call move_alloc(this%bpk, dfjk%bpk)
   end subroutine df_excitation_restore

   subroutine df_excitation_release(this)
      !! Free the blocks and the scratch. The packed B stays with this object until `restore` (it is not ours to free).
      class(df_excitation_t), intent(inout) :: this
      if (this%ready) then
         !$acc exit data delete(this%cmo)
         if (allocated(this%tens)) then
            !$acc exit data delete(this%tens, this%half)
         end if
         if (allocated(this%xk)) then
            !$acc exit data delete(this%xk, this%k1t)
         end if
         if (allocated(this%xq)) then
            !$acc exit data delete(this%xq, this%k2t)
         end if
         if (allocated(this%w)) then
            !$acc exit data delete(this%w)
         end if
         if (allocated(this%tq)) then
            !$acc exit data delete(this%tq)
         end if
      end if
      call free_blocks(this%res, this%exchange)
      call free_blocks(this%slot, this%exchange)
      if (allocated(this%cmo)) deallocate (this%cmo)
      if (allocated(this%tens)) deallocate (this%tens)
      if (allocated(this%half)) deallocate (this%half)
      if (allocated(this%xk)) deallocate (this%xk, this%k1t)
      if (allocated(this%xq)) deallocate (this%xq, this%k2t)
      if (allocated(this%w)) deallocate (this%w)
      if (allocated(this%tq)) deallocate (this%tq)
      this%ready = .false.
      this%exchange = .false.
      this%k2 = .false.
      this%nres = 0
      this%qblk = 0
      this%ngrp = 0
   end subroutine df_excitation_release

end module trc_tddft_df
