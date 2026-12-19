#include "inc/trc_dc_index.inc"

module trc_scf_df
   !!
   !! Density-fitted J and K for a restricted reference, resident on the device. Arrays this object owns are
   !! Cartesian-sized (`n = b%nao`) whatever the orbital basis's `spherical`; the spherical caller folds S/H/D/F at the
   !! boundary. The auxiliary basis follows its own `aux%spherical`.
   !!
   !! With M = (P|Q) = L L^T and T(mu nu, P) = (mu nu|P): B(mu nu, Q) = sum_P T(mu nu, P) (L^-T)_PQ, so that
   !! (mu nu|lam sig) = sum_Q B(mu nu, Q) B(lam sig, Q). B is symmetric in (mu, nu) and stored packed (mu >= nu): 21 GB
   !! against 43 GB dense at w40 cc-pVDZ.
   !!
   !! Per iteration, J is two bandwidth-bound GEMVs on the packed storage:
   !!     gamma(Q) = sum_{mu>=nu} w(mu,nu) B(mu nu, Q) D(mu,nu),  w = 2 off the diagonal, 1 on it;   J = B gamma.
   !! K needs a factor D = Y Y^T. The density need not be idempotent (damping, SAD/SAP), so it is always diagonalised, and
   !! every eigenvalue with |n_k| > EVAL_REL_TOL max|n| is kept: K[D] = K[D_pos] - K[D_neg]. Per auxiliary block: unpack
   !! B_q densely, X_q = B_q Y (one strided GEMM batch), then K += Z Z^T over lower panels, mirrored once at the end.
   !!
   !! G = j_scale J[D] - (k_scale/2) K[D] for the total density, the convention of `trc_eri_t%fock_resident`, so --df and the
   !! four-centre path agree up to the fitting error. pack_index is module-level and `!$acc routine seq`, because a
   !! `do concurrent` body can only call same-module routine seq procedures.
   !!
   !! SETUP, ONCE PER GEOMETRY: metric, Cholesky, (mu nu|P) by auxiliary block packed into `bpk`, then B = T L^-T in one trsm.
   !! `setup` is create-once (the `ready` flag), so a handle that survives several trc_scf_run calls does this once. RI-MP2
   !! reads `bpk` read-only: it is already contracted against L^-T over the same auxiliary basis.
   use pic_types, only: dp, int64
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cart, only: ncart => cart_ncart_of
   use trc_integrals, only: trc_df_2c, trc_df_3c
   use trc_df_kernels, only: DF_LMAX, DF_LMAX_AUX
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_sph, only: sph_metric_cart_to_sph, sph_aux3c_to_sph
   use trc_step_table, only: step_table_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_free_bytes
   use, intrinsic :: iso_fortran_env, only: output_unit
#ifdef TRC_DEVICE
#ifdef TERCO_HIP
   use trc_hip, only: acc_get_property => hip_get_property, acc_get_device_num => hip_get_device_num, &
                      acc_get_device_type => hip_get_device_type, acc_property_free_memory
#else
   use openacc, only: acc_get_property, acc_get_device_num, acc_get_device_type, &
                      acc_property_free_memory
#endif
#endif
   implicit none
   private

   public :: df_jk_t, scf_df_choose_setup_block

   integer, parameter :: NSTEP = 11
   integer, parameter :: ST_METRIC = 1, ST_CHOL = 2, ST_3C = 3, ST_PACK = 4, ST_TRSM = 5, &
                         ST_JGAM = 6, ST_JBLD = 7, ST_DFAC = 8, ST_UNPK = 9, ST_KHLF = 10, ST_KSYRK = 11
   character(len=18), parameter :: NAMES(NSTEP) = [character(len=18) :: &
                                                   "metric (P|Q)", "Cholesky", "(mu nu|P)", "pack B", &
                                                   "B = T L^-T", "J gamma", "J build", "density factor", &
                                                   "unpack B", "K half-transform", "K accum (gemm)"]
   real(dp), parameter :: EVAL_REL_TOL = 1.0e-10_dp
   !! The cut is RELATIVE to the density factor's own largest |eigenvalue|, not an absolute 1e-12. An absolute cut kept
   !! eigenvalues down at machine noise on a damped density's continuous spectrum: about 240 factor columns with no
   !! physical weight at w40, nocc=200 (measured). A dropped n_k changes K by at most |n_k| max|(mu nu|lam sig)|, which
   !! is bounded by max|n| here, so each dropped eigenvalue biases K by at most EVAL_REL_TOL max|n| ~ 1e-10 electrons.
   !! That is two orders below the 1e-8 |FDS-SDF| gate, and O(10) dropped eigenvalues per iteration still sum below it.
   !! w20/w40 cc-pVDZ and cc-pVTZ energies are unchanged to 1e-10 Eh against the old absolute cut.

   type :: df_jk_t
      private
      logical :: ready = .false.
      integer :: n = 0, naux = 0, npack = 0
      integer :: qb = 1       !! auxiliary functions per K block, chosen at setup
      integer :: omax = 0     !! current capacity of the density-factor workspace
      real(dp), allocatable, public :: bpk(:, :)      !! (npack, naux): B, packed mu >= nu
      !! B itself, already L^-T applied, device-resident; public for READING
      !! only, allocated exactly when `is_ready()`. A chained RI-MP2 step
      !! reads it directly instead of rebuilding it: L^-T acts only on the
      !! auxiliary index and the occupied/virtual half-transform only on
      !! (mu, nu), so the two commute, and the half-transform run on THIS is
      !! exactly RI-MP2's own B, no further triangular solve needed.
      real(dp), allocatable, public :: chol(:, :)      !! (naux, naux): L, the metric's Cholesky
      !! factor (M = (P|Q) = L L^T), RETAINED past setup rather than freed --
      !! unlike the energy build, which never needs L again once B = T L^-T
      !! has absorbed it, the DF GRADIENT (trc_scf_grad_df.F90) needs one
      !! more triangular solve against the SAME L to turn the Cholesky-space
      !! coefficients `build` already computes (gamma(Q), and the occupied
      !! half-transform) into the actual fitting coefficients the analytic
      !! derivative's envelope-theorem formula is stationary in. Keeping L
      !! resident is what lets that solve skip rebuilding the metric or its
      !! factorisation -- the paper's point (Stocks/Palethorpe/Barca 2024,
      !! .claude/notes/papers/): never recompute a 2c/3c integral's VALUE.
      real(dp), allocatable :: dpk(:), jpk(:), gq(:)   !! J's packed density/result, and gamma(Q)
      real(dp), allocatable :: dsc(:, :), evals(:)     !! the density-factor eigenproblem
      real(dp), allocatable :: ypos(:, :), yneg(:, :)  !! (n, omax)
      real(dp), allocatable :: bblk(:, :, :)           !! (n, n, qb): one unpacked aux block
      real(dp), allocatable :: zpos(:, :), zneg(:, :)  !! (n, omax*qb): the half-transform
      real(dp), allocatable :: kpos(:, :), kneg(:, :)  !! (n, n): K's two factors, accumulated over blocks
      type(step_table_t) :: tbl
   contains
      procedure :: setup => df_jk_setup
      procedure :: build => df_jk_build
      procedure :: release => df_jk_release
      procedure :: report => df_jk_report
      procedure :: step_times => df_jk_step_times
      procedure :: dims => df_jk_dims
      procedure :: is_ready => df_jk_is_ready
   end type df_jk_t

contains

   subroutine df_jk_setup(this, b, aux, pl, lp, err, nocc_hint, aux_block)
      !! `b` the orbital basis, `aux` the fitting basis (def2-universal-jkfit by default), `pl` the orbital pair list,
      !! `lp` the linear-algebra handles. `nocc_hint` sizes the density-factor workspace; a wrong guess costs a
      !! reallocation in `build`, not a wrong answer. `aux_block` is the (mu nu|P) block size in auxiliary functions,
      !! independent of `qb`, the per-iteration K block chosen from free device memory (`choose_qb`).
      !!
      !! Idempotent: a second call on an object that already built `bpk` returns at once (the trc_linalg_t%init rule).
      !! A handle that survives several `trc_scf_run` calls on one geometry need not track whether this is the first call.
      class(df_jk_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: lp
      type(error_t), intent(out) :: err
      integer, intent(in), optional :: nocc_hint
      integer, intent(in), optional :: aux_block

      type(trc_basis_t) :: aux_subset
      real(dp), allocatable :: jmc(:, :), tens(:, :, :), tsph(:, :, :)
      integer :: n, naux, naux_c, npack, ablk, omax0
      integer :: s0, s1, ish, p0, p0s, np, nps, mu, nu, q
      type(timer_type) :: tc

      call err%clear()
      if (this%ready) return
      ! The orbital basis `b` is only ever read here at its CARTESIAN size
      ! (`n = b%nao`, never `b%nao_sph`) -- `d_c`/`gmat_c` in `build`
      ! below are the Cartesian-space scratch trc_scf_fock.F90's `scf_fock_to_cart`/
      ! `scf_fock_to_sph` fold the SCF's own (spherical, if `b%spherical`) matrices
      ! through at the call site -- so nothing here needs `b%spherical`
      ! at all, and a spherical orbital basis is not refused.
      if (maxval(b%sh_l) > DF_LMAX) then
         call err%set(ERROR_VALIDATION, "trc_scf_df: the orbital basis carries angular momentum "// &
                      "above what the density-fitting kernels were generated for (gen_df.py --lmax)")
         return
      end if
      if (maxval(aux%sh_l) > DF_LMAX_AUX) then
         call err%set(ERROR_VALIDATION, "trc_scf_df: the auxiliary basis carries angular momentum "// &
                      "above what the density-fitting kernels were generated for (gen_df.py --lmax-aux)")
         return
      end if

      n = b%nao
      ! The auxiliary basis follows its OWN `spherical` tag, independent of the orbital basis's. trc_capi sets it to
      ! match by construction (pyscf's auxmol.cart = mol.cart), but this object only ever reads aux%spherical.
      ! `naux_c` (the Cartesian count) sizes the (mu nu|P) kernel calls and block walk; `naux` (spherical-folded when
      ! aux%spherical) is every other dimension below: the metric, its Cholesky factor, bpk's columns, and this%naux.
      naux_c = aux%nao
      naux = merge(aux%nao_sph, aux%nao, aux%spherical)
      npack = n*(n + 1)/2
      this%n = n
      this%naux = naux
      this%npack = npack

      ! `lp` may already be initialised by the caller at the SCF's own space (b%nao_sph when spherical), which can be
      ! smaller than the Cartesian n of the density-factor syev here. trc_linalg_t%init only grows its workspace, so
      ! calling it here with the size `build` needs is always safe, and a no-op when the caller sized it larger.
      ! (A spherical --df run was the first to make the two sizes differ.)
      call lp%init(n)

      call dbg_mem("before B")
      allocate (this%bpk(npack, naux))
      !$acc enter data create(this%bpk)
      call dbg_mem("after B")
      call this%tbl%init("dfjk", NAMES, bytes_steps=[ST_JGAM, ST_JBLD, ST_UNPK])

      ! --- the metric and its Cholesky factor -------------------------------
      ! Stored in `this%chol`, not a local metric: the energy build never
      ! needs it again after the trsm below absorbs it into B, but the
      ! gradient (trc_scf_grad_df.F90) does -- see this type's own `chol`
      ! field comment. Same lifetime as `bpk` from here on.
      ! M = (P|Q) is built Cartesian (the kernel's only space) and folded,
      ! M_sph = T^T M_cart T, BEFORE the Cholesky factor -- the same
      ! `sph_cart_to_sph` the SCF driver folds S/H/D/F through, with the
      ! auxiliary basis standing in for the orbital one it is normally
      ! called on (trc_sph.F90's own transforms take any `trc_basis_t`).
      allocate (this%chol(naux, naux))
      !$acc enter data create(this%chol)
      call dbg_mem("after metric alloc")
      call this%tbl%step_on(lp, ST_METRIC, tc)
      if (aux%spherical) then
         allocate (jmc(naux_c, naux_c))
         !$acc enter data create(jmc)
         call trc_df_2c(aux, jmc)
         call sph_metric_cart_to_sph(aux, lp, jmc, this%chol)
         !$acc exit data delete(jmc)
         deallocate (jmc)
      else
         call trc_df_2c(aux, this%chol)
      end if
      call this%tbl%step_off(lp, ST_METRIC, tc)
      call this%tbl%step_on(lp, ST_CHOL, tc)
      call lp%potrf(naux, this%chol, naux)
      call this%tbl%step_off(lp, ST_CHOL, tc)
      call this%tbl%add_flop(ST_CHOL, int(naux, int64)**3/3)
      call dbg_mem("after Cholesky")

      ! The setup block size is queried AFTER bpk and the metric's Cholesky factor are resident: naux^2 * 8 bytes
      ! (~226 MB at w40's naux=5320) plus cuSOLVER's workspace. An earlier query, taken before the Cholesky step, approved
      ! a block that then ran out of memory. A dense (n, n, naux/4) tensor at w40 (n=1000, naux=5320) would need another
      ! 10.6 GB, so the size is free-memory aware, as `choose_qb` and RI-MP2's `k_group` are.
      ablk = scf_df_choose_setup_block(n, naux_c, aux%spherical)
      if (present(aux_block)) ablk = max(aux_block, 1)
      call dbg_mem("ablk chosen (ablk="//itoa_dbg(ablk)//")")

      ! --- (mu nu|P), one auxiliary block at a time, packed as it lands ----
      ! `p0`/`np` below are the block's EFFECTIVE (spherical, when
      ! `aux%spherical`) offset/width -- what `bpk`'s own column index
      ! runs over -- kept distinct from the block's CARTESIAN `p0`/`np`
      ! only where the two differ, read out of `aux_subset` after `subset` cuts
      ! it (never across a shell, so `aux_subset%nao_sph` is exactly this
      ! block's own spherical width).
      s0 = 1
      do while (s0 <= aux%nshell)
         s1 = s0
         do ish = s0 + 1, aux%nshell
            if (aux%sh_ao(ish) + ncart(aux%sh_l(ish)) - aux%sh_ao(s0) > ablk) exit
            s1 = ish
         end do
         p0 = aux%sh_ao(s0)
         np = aux%sh_ao(s1) + ncart(aux%sh_l(s1)) - p0
         call aux%subset(s0, s1, aux_subset)
         call aux_subset%to_device()
         allocate (tens(n, n, np))
         !$acc enter data create(tens)
         if (s0 == 1) call dbg_mem("after first (mn|P) block alloc (np="//itoa_dbg(np)//")")
         call this%tbl%step_on(lp, ST_3C, tc)
         call trc_df_3c(b, pl, aux_subset, tens)
         call this%tbl%step_off(lp, ST_3C, tc)
         call this%tbl%step_on(lp, ST_PACK, tc)
         if (aux%spherical) then
            p0s = aux%sh_ao_sph(s0)
            nps = aux_subset%nao_sph
            allocate (tsph(n, n, nps))
            !$acc enter data create(tsph)
            call sph_aux3c_to_sph(aux_subset, n, tens, tsph, lp)
            do concurrent(q=1:nps, mu=1:n, nu=1:n, nu <= mu)
               this%bpk(pack_index(TRC_DC_INDEX(mu), TRC_DC_INDEX(nu)), p0s - 1 + q) = tsph(mu, nu, q)
            end do
            !$acc exit data delete(tsph)
            deallocate (tsph)
         else
            do concurrent(q=1:np, mu=1:n, nu=1:n, nu <= mu)
               this%bpk(pack_index(TRC_DC_INDEX(mu), TRC_DC_INDEX(nu)), p0 - 1 + q) = tens(mu, nu, q)
            end do
         end if
         call this%tbl%step_off(lp, ST_PACK, tc)
         !$acc exit data delete(tens)
         deallocate (tens)
         call aux_subset%release()
         s0 = s1 + 1
      end do

      call dbg_mem("after (mn|P) + pack, before trsm")
      ! --- B = T L^-T: one triangular solve, every packed row at once ------
      ! `this%chol` is READ here, not consumed: trsm solves against it and
      ! leaves it untouched, so -- unlike the old local `jm`, freed right
      ! after this call -- it stays resident for the gradient to reuse.
      call this%tbl%step_on(lp, ST_TRSM, tc)
      call lp%trsm("R", "L", "T", npack, naux, 1.0_dp, this%chol, naux, this%bpk, npack)
      call this%tbl%step_off(lp, ST_TRSM, tc)
      call this%tbl%add_flop(ST_TRSM, int(npack, int64)*int(naux, int64)*int(naux, int64))
      call dbg_mem("after trsm")

      ! --- fixed-size per-iteration scratch, and the density-factor one ----
      allocate (this%dpk(npack), this%jpk(npack), this%gq(naux))
      allocate (this%dsc(n, n), this%evals(n))
      allocate (this%kpos(n, n), this%kneg(n, n))
      omax0 = max(n/4, 1)
      if (present(nocc_hint)) omax0 = max(nocc_hint, 1)
      this%qb = choose_qb(n, naux, omax0)
      call dbg_mem("qb chosen (qb="//itoa_dbg(this%qb)//", omax0="//itoa_dbg(omax0)//")")
      allocate (this%bblk(n, n, this%qb))
      !$acc enter data create(this%dpk, this%jpk, this%gq, this%dsc, this%evals, this%kpos, this%kneg, &
      !$acc                    this%bblk)
      call dbg_mem("after fixed scratch + bblk")
      call grow_yz(this, omax0)
      call dbg_mem("after ypos/yneg/zpos/zneg (setup done)")

      this%ready = .true.
   end subroutine df_jk_setup

   subroutine df_jk_build(this, lp, d_c, gmat_c, j_scale, k_scale)
      !! G = j_scale J[D] - (k_scale/2) K[D] for the total density, as `trc_eri_t%fock_resident` returns it
      !! (scf_fock_build_g branches on `cfg%df` into this instead of the four-centre call, never both). `gmat_c` is
      !! OVERWRITTEN, not accumulated into: restricted only (P1). K is skipped when k_scale == 0 (a pure functional);
      !! J alone is two GEMVs.
      class(df_jk_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: d_c(this%n, this%n)
      real(dp), intent(inout) :: gmat_c(this%n, this%n)
      real(dp), intent(in) :: j_scale, k_scale
      integer :: n, naux, npack
      integer :: mu, nu, k, q0, qb_cur, qq, i
      integer(int64) :: t, n8
      integer :: npos, nneg, ktot, ib, r0, r1, nb_panel
      integer, parameter :: NB_KPANEL = 8
      !! K's accumulation (below) is split into this many column panels,
      !! each a GEMM over its own diagonal block down to row n -- only the
      !! lower triangle, block by block -- rather than one GEMM over the
      !! whole dense (redundant) square. More panels means less redundant
      !! work (the executed/full-dense ratio is (NB_KPANEL+1)/(2*NB_KPANEL)
      !! -- 0.5625 at 8) but a smaller N per GEMM; 8 keeps every panel's
      !! N >= 125 at w40 (n=1000) while buying back most of the savings a
      !! much larger panel count would.
      real(dp) :: eval_cut
      type(timer_type) :: tc
      type(trc_gemm_batch_t) :: gemm_shape

      n = this%n
      n8 = int(n, int64)
      naux = this%naux
      npack = this%npack
      nb_panel = (n + NB_KPANEL - 1)/NB_KPANEL

      ! --- J: two GEMVs on the packed storage -------------------------------
      call this%tbl%step_on(lp, ST_JGAM, tc)
      do concurrent(mu=1:n, nu=1:n, nu <= mu)
         this%dpk(pack_index(TRC_DC_INDEX(mu), TRC_DC_INDEX(nu))) = merge(1.0_dp, 2.0_dp, mu == nu)*d_c(mu, nu)
      end do
      call lp%gemv("T", npack, naux, 1.0_dp, this%bpk, npack, this%dpk, 0.0_dp, this%gq)
      call this%tbl%step_off(lp, ST_JGAM, tc)
      call this%tbl%add_bytes(ST_JGAM, 8_int64*int(npack, int64)*int(naux, int64))

      call this%tbl%step_on(lp, ST_JBLD, tc)
      call lp%gemv("N", npack, naux, 1.0_dp, this%bpk, npack, this%gq, 0.0_dp, this%jpk)
      do concurrent(mu=1:n, nu=1:n)
         gmat_c(mu, nu) = j_scale*this%jpk(pack_index(max(mu, nu), min(mu, nu)))
      end do
      call this%tbl%step_off(lp, ST_JBLD, tc)
      call this%tbl%add_bytes(ST_JBLD, 8_int64*int(npack, int64)*int(naux, int64))

      if (k_scale == 0.0_dp) return

      ! --- the density factor: D = Y_pos Y_pos^T - Y_neg Y_neg^T ------------
      call this%tbl%step_on(lp, ST_DFAC, tc)
      do concurrent(mu=1:n, nu=1:n)
         this%dsc(mu, nu) = d_c(mu, nu)
      end do
      call lp%syev(this%dsc, this%evals)
      !$acc update self(this%evals)
      eval_cut = EVAL_REL_TOL*maxval(abs(this%evals))
      npos = 0
      nneg = 0
      do k = 1, n
         if (this%evals(k) > eval_cut) npos = npos + 1
         if (this%evals(k) < -eval_cut) nneg = nneg + 1
      end do
      call dbg_rank(npos, nneg)
      if (max(npos, nneg) > this%omax) call grow_yz(this, max(npos, nneg))
      do concurrent(i=1:n, k=1:npos)
         this%ypos(i, k) = this%dsc(i, n - npos + k)*sqrt(this%evals(n - npos + k))
      end do
      do concurrent(i=1:n, k=1:nneg)
         this%yneg(i, k) = this%dsc(i, k)*sqrt(-this%evals(k))
      end do
      call this%tbl%step_off(lp, ST_DFAC, tc)

      do concurrent(mu=1:n, nu=1:n)
         this%kpos(mu, nu) = 0.0_dp
         this%kneg(mu, nu) = 0.0_dp
      end do

      ! --- K, one auxiliary block at a time ---------------------------------
      q0 = 1
      do while (q0 <= naux)
         qb_cur = min(this%qb, naux - q0 + 1)

         ! One flat index over the whole (n, n, qb_cur) block, both
         ! triangles read from the one packed copy. The three-index forms
         ! (every ordering measured: 89-118 GB/s) ran their q loop
         ! sequentially inside each thread (nvfortran -Minfo), and the
         ! staging alternative -- triangular copy into a second (n, n, qb)
         ! buffer, then one cuBLAS geam per qq to symmetrise -- reached
         ! only 134 GB/s at w40, launch-bound at 8 MB per call. The DF
         ! gradient's own unpack (trc_scf_grad_df.F90) is the same loop.
         call this%tbl%step_on(lp, ST_UNPK, tc)
         do concurrent(t=0:n8*n8*int(qb_cur, int64) - 1) local(mu, nu, qq)
            mu = int(mod(t, n8)) + 1
            nu = int(mod(t/n8, n8)) + 1
            qq = int(t/(n8*n8)) + 1
            this%bblk(mu, nu, qq) = this%bpk(pack_index(max(mu, nu), min(mu, nu)), q0 - 1 + qq)
         end do
         call this%tbl%step_off(lp, ST_UNPK, tc)
         call this%tbl%add_bytes(ST_UNPK, 8_int64*int(n, int64)*int(n, int64)*int(qb_cur, int64))

         call this%tbl%step_on(lp, ST_KHLF, tc)
         if (npos > 0) then
            ! Z_q = B_q Y for every q of the block, Y shared (sb = 0).
            gemm_shape = trc_gemm_batch(n, npos, n, qb_cur, sb=0_int64)
            call lp%gemm_batched(gemm_shape, this%bblk, this%ypos, this%zpos)
         end if
         if (nneg > 0) then
            gemm_shape = trc_gemm_batch(n, nneg, n, qb_cur, sb=0_int64)
            call lp%gemm_batched(gemm_shape, this%bblk, this%yneg, this%zneg)
         end if
         call this%tbl%step_off(lp, ST_KHLF, tc)
         call this%tbl%add_flop(ST_KHLF, 2_int64*int(n, int64)**2*int(npos + nneg, int64)*int(qb_cur, int64))

         ! K += Z Z^T is a plain GEMM per column panel, not cuBLAS dsyrk. dsyrk touches only the upper triangle, but it ran
         ! at 38% of this V100's FP64 peak (2947 GFLOP/s at w40 cc-pVDZ), against 90%+ for a GEMM. Each NB_KPANEL panel is
         ! a GEMM over its diagonal block down to row n, so the redundant upper half is mostly never computed: executed
         ! flops fall to (NB_KPANEL+1)/(2 NB_KPANEL) of a dense product (0.5625 at 8). The zpos/kpos sub-matrix arguments
         ! are ordinary sequence association, resolved by host_data use_device as elsewhere in this file.
         ! add_flop counts EXECUTED flops (2 M N K per panel). The useful lower-triangle flops, n (n+1) k, over that total
         ! give the fraction of the savings NB_KPANEL actually buys.
         call this%tbl%step_on(lp, ST_KSYRK, tc)
         if (npos > 0) then
            ktot = npos*qb_cur
            do ib = 1, NB_KPANEL
               r0 = 1 + (ib - 1)*nb_panel
               r1 = min(ib*nb_panel, n)
               if (r0 > n) exit
               call lp%gemm("N", "T", n - r0 + 1, r1 - r0 + 1, ktot, 1.0_dp, this%zpos(r0, 1), n, &
                            this%zpos(r0, 1), n, 1.0_dp, this%kpos(r0, r0), n)
               call this%tbl%add_flop(ST_KSYRK, &
                                      2_int64*int(n - r0 + 1, int64)*int(r1 - r0 + 1, int64)*int(ktot, int64))
            end do
         end if
         if (nneg > 0) then
            ktot = nneg*qb_cur
            do ib = 1, NB_KPANEL
               r0 = 1 + (ib - 1)*nb_panel
               r1 = min(ib*nb_panel, n)
               if (r0 > n) exit
               call lp%gemm("N", "T", n - r0 + 1, r1 - r0 + 1, ktot, 1.0_dp, this%zneg(r0, 1), n, &
                            this%zneg(r0, 1), n, 1.0_dp, this%kneg(r0, r0), n)
               call this%tbl%add_flop(ST_KSYRK, &
                                      2_int64*int(n - r0 + 1, int64)*int(r1 - r0 + 1, int64)*int(ktot, int64))
            end do
         end if
         call this%tbl%step_off(lp, ST_KSYRK, tc)

         q0 = q0 + qb_cur
      end do

      ! The panelled accumulation above only ever wrote the lower
      ! triangle (row >= column) of kpos/kneg -- mirror it before this
      ! object's own K result (both triangles, since gmat_c is dense) is
      ! read out.
      do concurrent(mu=1:n, nu=1:n, nu > mu)
         this%kpos(mu, nu) = this%kpos(nu, mu)
         this%kneg(mu, nu) = this%kneg(nu, mu)
      end do

      do concurrent(mu=1:n, nu=1:n)
         gmat_c(mu, nu) = gmat_c(mu, nu) - 0.5_dp*k_scale*(this%kpos(mu, nu) - this%kneg(mu, nu))
      end do
   end subroutine df_jk_build

   pure subroutine df_jk_dims(this, n, naux, npack)
      !! This object's dimensions, and whether `setup` has already fitted `bpk`
      !! -- what a chained RI-MP2 step checks before reusing it instead of
      !! redoing the metric/Cholesky/3c/trsm on the same auxiliary basis (see
      !! `bpk` above, and trc_rimp2_driver.F90's own `dfjk` argument).
      class(df_jk_t), intent(in) :: this
      integer, intent(out) :: n, naux, npack
      n = this%n
      naux = this%naux
      npack = this%npack
   end subroutine df_jk_dims

   pure logical function df_jk_is_ready(this) result(r)
      !! The fit is usable: set up and its packed B in place (not lent to another object, such as
      !! trc_tddft_df's excitation operator, for the length of a solve).
      class(df_jk_t), intent(in) :: this
      r = this%ready .and. allocated(this%bpk)
   end function df_jk_is_ready

   subroutine df_jk_release(this)
      class(df_jk_t), intent(inout) :: this
      if (.not. this%ready) return
      !$acc exit data delete(this%bpk, this%chol, this%dpk, this%jpk, this%gq, this%dsc, this%evals, &
      !$acc                  this%kpos, this%kneg, this%bblk)
      if (allocated(this%ypos)) then
         !$acc exit data delete(this%ypos, this%yneg, this%zpos, this%zneg)
      end if
      deallocate (this%bpk, this%chol, this%dpk, this%jpk, this%gq, this%dsc, this%evals, this%kpos, this%kneg, &
                 this%bblk)
      if (allocated(this%ypos)) deallocate (this%ypos, this%yneg, this%zpos, this%zneg)
      this%ready = .false.
      this%omax = 0
   end subroutine df_jk_release

   subroutine df_jk_step_times(this, names, t)
      !! The setup/per-iteration table: time, GFLOP(/s) or GB/s per step, and
      !! one "all dense algebra" row over the GEMM/factorisation-shaped steps
      !! (Cholesky, trsm, the half-transform, the K panels) -- J's two GEMVs and the
      !! density factor are bandwidth- or eigensolver-bound and left out of it,
      !! exactly as RI-MP2 leaves its own screening-dependent integral step out.
      !! The step table's labels and accumulated seconds, for `--json`.
      class(df_jk_t), intent(in) :: this
      character(len=*), allocatable, intent(out) :: names(:)
      real(dp), allocatable, intent(out) :: t(:)
      if (.not. allocated(this%tbl%names)) return
      names = this%tbl%names
      t = this%tbl%t
   end subroutine df_jk_step_times

   subroutine df_jk_report(this, t_total, rank, nranks)
      class(df_jk_t), intent(in) :: this
      real(dp), intent(in) :: t_total
      integer, intent(in) :: rank, nranks
      logical :: mask(NSTEP)
      mask = .false.
      mask([ST_CHOL, ST_TRSM, ST_KHLF, ST_KSYRK]) = .true.
      call this%tbl%report(t_total, rank, nranks, subtotal_mask=mask, subtotal_label="all dense algebra")
   end subroutine df_jk_report

   subroutine grow_yz(this, want_o)
      !!
      !! The density-factor workspace: Y_pos/Y_neg (n, omax) and the half-
      !! transform's Z_pos/Z_neg (n, omax*qb). Grows, never shrinks -- the same
      !! rule `trc_linalg_t%grow_workspace` follows -- so a density that
      !! occasionally needs more factors than the setup hint costs one
      !! reallocation, not a wrong answer.
      !!
      type(df_jk_t), intent(inout) :: this
      integer, intent(in) :: want_o
      if (want_o <= this%omax .and. allocated(this%ypos)) return
      if (allocated(this%ypos)) then
         !$acc exit data delete(this%ypos, this%yneg, this%zpos, this%zneg)
         deallocate (this%ypos, this%yneg, this%zpos, this%zneg)
      end if
      this%omax = max(want_o, 1)
      allocate (this%ypos(this%n, this%omax), this%yneg(this%n, this%omax))
      allocate (this%zpos(this%n, this%omax*this%qb), this%zneg(this%n, this%omax*this%qb))
      !$acc enter data create(this%ypos, this%yneg, this%zpos, this%zneg)
   end subroutine grow_yz

   integer function choose_qb(n, naux, omax) result(qb)
      !! Auxiliary functions per K block: enough that k = omax*qb (the contraction length of the K half-transform and
      !! accumulation GEMMs) reaches `K_TARGET`, since a GEMM only clears ~90% of FP64 peak once that length is in the
      !! thousands. QB_DEFAULT alone did that for omax of a hundred or more, but not for a small occupied count (`omax`
      !! is read off D's eigenvalues at every build). Capped by free device memory, with half a gigabyte kept back for the
      !! libraries' workspace, as RI-MP2's `k_group`. The host build uses a fixed default: there is no device memory query.
      integer, intent(in) :: n, naux, omax
      integer, parameter :: QB_DEFAULT = 64
      integer, parameter :: K_TARGET = 4096
      integer :: qb_target
#ifdef TRC_DEVICE
      integer(int64) :: free, per_q, fixed
#endif
      qb_target = max(QB_DEFAULT, (K_TARGET + max(omax, 1) - 1)/max(omax, 1))
#ifdef TRC_DEVICE
      free = int(acc_get_property(acc_get_device_num(acc_get_device_type()), acc_get_device_type(), &
                                  acc_property_free_memory), int64)
      per_q = 8_int64*(int(n, int64)*int(n, int64) + 2_int64*int(n, int64)*int(max(omax, 1), int64))
      fixed = 512_int64*1024*1024
      qb = int(min(int(qb_target, int64), max(1_int64, (free - fixed)/max(per_q, 1_int64))))
#else
      qb = qb_target
#endif
      qb = max(1, min(qb, naux))
   end function choose_qb

   pure function itoa_dbg(i) result(t)
      !! Auxiliary functions per (mu nu|P) SETUP block: naux/4 unless the device's free memory, AFTER `bpk` (the largest
      !! single allocation) is resident, would not hold the dense (n, n, ablk) scratch of that block's build. Then as many
      !! as fit, with half a gigabyte kept back, as in `choose_qb`.
      !!
      !! TERCO_DF_MEM_DEBUG=1 prints one line per stage with the free device memory, flushed at once: a device OOM kills
      !! the process before an unflushed print reaches the pipe. Debug only; the host build prints 0.
      !!
      !! Plain integer-to-string, for `dbg_mem`'s labels only.
      integer, intent(in) :: i
      character(len=16) :: t
      write (t, "(i0)") i
   end function itoa_dbg

   subroutine dbg_mem(label)
      character(len=*), intent(in) :: label
      character(len=8) :: v
      integer(int64) :: free
      call get_environment_variable("TERCO_DF_MEM_DEBUG", v)
      if (trim(v) /= "1") return
#ifdef TRC_DEVICE
      free = int(acc_get_property(acc_get_device_num(acc_get_device_type()), acc_get_device_type(), &
                                  acc_property_free_memory), int64)
#else
      free = 0_int64
#endif
      block
         character(len=1024) :: logline
         write (logline, "(a,a,a,f10.3,a)") "trc_scf_df: ", label, ": free ", real(free, dp)/1024.0_dp**3, " GiB"
         call global_logger%info(trim(logline))
      end block
      flush (output_unit)
   end subroutine dbg_mem

   subroutine dbg_rank(npos, nneg)
      !!
      !! TERCO_DF_RANK_DEBUG=1: the density factor's rank (npos, nneg) every
      !! `build` call, one line each -- the K half-transform/accumulation's
      !! own cost is linear in npos+nneg, so this is what the relative cut
      !! above (EVAL_REL_TOL) actually buys, iteration by iteration, next to
      !! the old absolute 1e-12 cut. Debug only; a no-op otherwise.
      !!
      integer, intent(in) :: npos, nneg
      character(len=8) :: v
      call get_environment_variable("TERCO_DF_RANK_DEBUG", v)
      if (trim(v) /= "1") return
      block
         character(len=1024) :: logline
         write (logline, "(a,i0,a,i0)") "trc_scf_df: density factor rank: npos=", npos, " nneg=", nneg
         call global_logger%info(trim(logline))
      end block
      flush (output_unit)
   end subroutine dbg_rank

   integer function scf_df_choose_setup_block(n, naux, spherical) result(ablk)
      !! Auxiliary functions per (mu nu|P) setup block: as many as naux/4 unless the device's free memory (after `bpk`
      !! is resident) would not hold the dense scratch tensors of that block, then as many as fit with half a gigabyte
      !! kept back; the same pattern as `choose_qb`. A spherical auxiliary basis holds TWO dense
      !! (n, n, ablk) tensors at once, the Cartesian block and its spherical fold (`tens` and `tsph` in
      !! `df_jk_setup`), so it counts twice: sized for one, w40 def2-SVP (n = 1000, 17 GB of packed B on a 32 GB
      !! V100) took every free byte for `tens` and failed allocating `tsph` with 0.5 GB free.
      integer, intent(in) :: n, naux
      logical, intent(in) :: spherical
#ifdef TRC_DEVICE
      integer(int64), parameter :: SETUP_TENSOR_CAP = 2_int64*1024*1024*1024  ! bytes of a block's dense tensors
#endif
      integer(int64) :: free, per_q, fixed
      ! Through the one free-memory query, so the test hook (`device_memory_set_cap`) drives it on the host; unknown
      ! (no device) means it fits.
      free = device_memory_free_bytes()
      if (free < 0) free = huge(0_int64)/2
      per_q = 8_int64*int(n, int64)*int(n, int64)*merge(2_int64, 1_int64, spherical)
      fixed = 512_int64*1024*1024
      ablk = int(min(int(max(naux/4, 1), int64), max(1_int64, (free - fixed)/max(per_q, 1_int64))))
#ifdef TRC_DEVICE
      ! A block's dense tensors (the Cartesian one and, for a spherical auxiliary basis, its fold) are freed after every
      ! pass, but NVHPC's OpenACC memory manager (26.11, GH200) keeps the freed blocks and does not return them to
      ! CUDA, so they stay counted as used for the rest of the process: 31 GB of the two at (H2O)6 aug-cc-pVQZ (n 1290,
      ! ablk 670), the memory the RI-CCSD that follows then lacked (NV_ACC_MEM_MANAGE=0 gives it back). Capped at
      ! SETUP_TENSOR_CAP so that at most that much is kept; the setup takes more passes of the same total work.
      ablk = int(min(int(ablk, int64), max(1_int64, SETUP_TENSOR_CAP/max(per_q, 1_int64))))
#endif
      ablk = max(1, min(ablk, naux))
   end function scf_df_choose_setup_block

   pure integer function pack_index(mu, nu) result(p)
      !! idx(mu, nu) = mu(mu-1)/2 + nu, mu >= nu, 1-based: the packed row a
      !! (mu, nu) pair (either order) lives at. Module-level and pure (not
      !! type-bound) so a `do concurrent` body may call it directly.
      !$acc routine seq
      integer, intent(in) :: mu, nu
      p = mu*(mu - 1)/2 + nu
   end function pack_index

end module trc_scf_df
