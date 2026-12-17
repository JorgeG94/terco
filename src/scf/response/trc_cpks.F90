module trc_cpks
   !!
   !! Coupled-perturbed Kohn-Sham: trc_cphf's orbital-Hessian solve with the
   !! exchange-correlation kernel response added, for restricted LDA and GGA. The
   !! foundation for double-hybrid gradients. Only one term is added to trc_cphf's
   !! equation; the solver is the same.
   !!
   !! RKS equation. With D_U = C_vir U C_occ^T + transpose, the orbital Hessian is
   !!     [A U]_ai = 2 [C_vir^T (J[D_U] - (a_x/2) K[D_U] + f_xc[D_U]) C_occ]_ai
   !! where a_x is the functional's exact-exchange fraction and f_xc[D_U] is
   !! trc_xc_fxc_rks, evaluated on the same grid batches as the ground-state potential.
   !!
   !! Not supported, each refused by `cpks_refuse_reason` before the CG loop:
   !! UKS (the spin-resolved kernel is not computed by trc_xc_fxc_rks), meta-GGA,
   !! range-separated hybrids (need a short-range K response) and VV10 (no second
   !! derivative of the nonlocal term).
   !!
   !! Ranks: fock_resident reduces G across ranks, so each rank holds the full G[D_U]
   !! and computes the full XC response redundantly. The result is identical on every rank.
   !!
   !! Solver: trc_cphf's preconditioned CG, one recurrence per right-hand side, with
   !! f_xc folded into the Fock-like build before the back-transforms. Right-hand
   !! sides still iterating share one integral pass per matvec. The XC response is one
   !! trc_xc_fxc_rks call per density. The collocation-cached many-density form is
   !! slower here (V100, B3LYP/cc-pVDZ: 8 densities, 49-373 ms against 25-254 ms).
   !!
   !! --df reference (trc_cpks_fitted_t): the response is the fitted one, so the J and K
   !! parts come from trc_scf_df_response's df_rotation_t and the XC part is the grid
   !! kernel, never fitted. trc_cpks_kernel_t collocates once through its own cache.
   !! This serves the double-hybrid gradient's Z-vector (trc_rimp2_grad.F90).
   !!
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_integrals, only: trc_multipoles, TRC_NMULT, integrals_multipole_lmax_refusal
   use trc_eri, only: trc_eri_t, trc_fock_options_t
   use trc_linalg, only: trc_linalg_t
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t
   use trc_xc, only: trc_xc_fxc_rks, trc_xc_fxc_cache_t, trc_xc_fxc_rks_apply, &
                  trc_xc_response_refuse_reason
   use trc_cphf, only: trc_cphf_options_t, trc_cphf_result_t, trc_cphf_cg_t, &
                       cphf_zero_matrix, cphf_copy_matrix, cphf_neg_matrix, &
                       cphf_axpy_matrix, cphf_precond_matrix, cphf_combine_p, cphf_add_diag, &
                       cphf_refuse_polarizability
   use trc_scf_df, only: df_jk_t
   use trc_scf_df_response, only: df_rotation_t
   implicit none
   private

   public :: trc_cpks_solve_rks, trc_scf_polarizability_rks, cpks_refuse_reason
   public :: trc_cpks_kernel_t, trc_cpks_fitted_t

   type :: trc_cpks_kernel_t
      !! The XC kernel's share of a restricted orbital Hessian, f_xc[X], projected on the
      !! orbitals. A fitted CPKS solve adds it to the fitted J - (a_x/2) K, because the
      !! MO-basis blocks of trc_scf_df_response cannot carry a grid term. `cache` holds
      !! the collocated grid, built once from `dmat` and reused by every CG iteration.
      !! Arrays are mapped on their own, never the type.
      type(trc_xc_functional_t) :: func
      integer :: n = 0, nocc = 0, nvir = 0
      integer(int64) :: budget = 0
      !! trc_xc_fxc_rks_apply's chunk cap in doubles; zero is its own
      !! default. Unrelated to how much of the grid `cache` keeps
      !! resident, which is sized from free device memory on its own.
      logical :: ready = .false.
      real(dp), allocatable :: cocc(:, :), cvir(:, :)
      !! (n, nocc), (n, nvir): the orbitals, Cartesian AO.
      real(dp), allocatable :: xden(:, :), xden_t(:, :), vresp(:, :), half(:, :)
      !! (n, n) trial density and its transpose, (n, n) f_xc[X], (n, nocc) f_xc[X] C_o.
      type(trc_xc_fxc_cache_t) :: cache
   contains
      procedure :: setup => cpks_kernel_setup
      procedure :: add_rotation => cpks_kernel_add_rotation
      procedure :: add_general => cpks_kernel_add_general
      procedure :: release => cpks_kernel_release
   end type trc_cpks_kernel_t

   type :: trc_cpks_fitted_t
      !! The restricted Kohn-Sham orbital Hessian of a --df reference, and its
      !! CG solve: the fitted J - (a_x/2) K in the MO basis (`rot`,
      !! trc_scf_df_response's df_rotation_t at k_scale = a_x) plus the
      !! unfitted XC kernel on the grid (`kernel`). The KS analogue of
      !! trc_cphf_solve_rhf_fitted, same CG, same convergence, breakdown and
      !! NaN handling. `opts` is read and `res` written by `solve`.
      type(df_rotation_t) :: rot
      type(trc_cpks_kernel_t) :: kernel
      type(trc_cphf_options_t) :: opts
      type(trc_cphf_result_t) :: res
   contains
      procedure :: apply => cpks_fitted_apply
      procedure :: solve => cpks_fitted_solve
      procedure :: release => cpks_fitted_release
   end type trc_cpks_fitted_t

contains

   pure function cpks_refuse_reason(func) result(msg)
      !!
      !! Why this functional cannot run through trc_cpks, or an empty string if
      !! it can: meta-GGA (never reaches `ok=.true.` with an empty `missing`
      !! today -- see trc_xc_functional.F90's own table, so this arm is mostly
      !! future-proofing), a range-separated hybrid (`omega`/`exx_lr` nonzero)
      !! or VV10 (`nlc_b`/`nlc_c` nonzero).
      !!
      type(trc_xc_functional_t), intent(in) :: func
      character(len=256) :: msg
      msg = trc_xc_response_refuse_reason(func, "trc_cpks")
   end function cpks_refuse_reason

   subroutine trc_cpks_solve_rks(b, eri, lp, xg, func, nao, nocc, nvirt, cmo, eps, dmat, ncomp, bvec, u, &
                                 opts, res, budget)
      !!
      !! RKS CPKS: `ncomp` right-hand sides solved by trc_cphf_solve_rhf's batched CG,
      !! with the XC kernel response folded into `matvec`. `res%iterations(c)` is the
      !! count for column c. `cmo`, `bvec` and `u` are on the device, `eps` and `dmat` on
      !! the host. `xg` must be the grid the ground-state XC build used, so the quadrature
      !! error is the same linear operator in every CG iteration.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      integer, intent(in) :: nao, nocc, nvirt, ncomp
      real(dp), intent(in) :: cmo(nao, nocc + nvirt)
      real(dp), intent(in) :: eps(nocc + nvirt)
      real(dp), intent(in) :: dmat(nao, nao)
      real(dp), intent(in) :: bvec(nvirt, nocc, ncomp)
      real(dp), intent(inout) :: u(nvirt, nocc, ncomp)
      type(trc_cphf_options_t), intent(in) :: opts
      type(trc_cphf_result_t), intent(out) :: res
      integer(int64), intent(in), optional :: budget

      real(dp), allocatable :: d_u(:, :, :), d_ut(:, :), g_u(:, :, :), v_resp(:, :, :)
      real(dp), allocatable :: temporary_no(:, :), temporary_no2(:, :), work(:)
      type(trc_cphf_cg_t) :: cg
      type(trc_fock_options_t) :: fopts
      real(dp) :: ax
      integer :: nbmax, c0, nc
      character(len=256) :: reason

      reason = cpks_refuse_reason(func)
      if (len_trim(reason) > 0) then
         res%converged = .false.
         res%message = reason
         allocate (res%iterations(ncomp))
         res%iterations = 0
         return
      end if
      ax = func%exx

      nbmax = max(1, min(opts%max_batch, ncomp))
      allocate (d_u(nao, nao, nbmax), d_ut(nao, nao), g_u(nao, nao, nbmax), v_resp(nao, nao, nbmax))
      allocate (temporary_no(nao, nocc), temporary_no2(nao, nocc))
      !$acc enter data create(d_u, d_ut, g_u, v_resp, temporary_no, temporary_no2)
      !$acc enter data copyin(dmat)
      if (nbmax > 1) then
         allocate (work(eri%fock_work_size(nbmax)))
         !$acc enter data create(work)
      end if
      ! density_screen off: a trial vector must not drive the screen
      ! (trc_cphf.F90's header).
      fopts = trc_fock_options_t(k_scale=ax, j_scale=1.0_dp, density_screen=.false.)
      call cg%init(nvirt, nocc, nbmax, eps, opts)

      allocate (res%iterations(ncomp))
      res%iterations = 0
      res%converged = .true.
      res%message = ""

      c0 = 1
      do while (c0 <= ncomp)
         nc = min(nbmax, ncomp - c0 + 1)
         call cg%begin(lp, ncomp, bvec, u, c0, nc)
         do while (cg%na > 0)
            call matvec()
            call cg%advance(lp, ncomp, u)
         end do
         call cg%report(res, "cpks", opts%verbose)
         c0 = c0 + nc
      end do

      call cg%release()
      if (nbmax > 1) then
         !$acc exit data delete(work)
         deallocate (work)
      end if
      !$acc exit data delete(dmat)
      !$acc exit data delete(d_u, d_ut, g_u, v_resp, temporary_no, temporary_no2)

   contains

      subroutine matvec()
         !! [A p]_ai = 2 [C_vir^T (J[D_p] - (a_x/2) K[D_p] + f_xc[D_p]) C_occ]_ai
         !! + (e_a-e_i) p_ai -- this module's own header -- for every active
         !! column: all the D_p, ONE Fock pass over them, the f_xc responses,
         !! all the A p. Only the Fock pass is shared; f_xc is one
         !! `trc_xc_fxc_rks` per density, as before.
         integer :: k, kk
         do k = 1, cg%na
            kk = cg%act(k)
            call lp%gemm_mat(cmo(:, nocc + 1:nocc + nvirt), cg%p(:, :, kk), temporary_no)
            call lp%gemm_mat(temporary_no, cmo(:, 1:nocc), d_u(:, :, k), transb="T")
            call lp%transpose(nao, nao, d_u(:, :, k), nao, d_ut, nao)
            call cphf_axpy_matrix(nao, nao, 1.0_dp, d_ut, d_u(:, :, k))
         end do
         if (nbmax == 1) then
            call eri%fock_resident(b, d_u(:, :, 1), g_u(:, :, 1), opts=fopts)
         else
            call eri%fock_resident_many_lent(b, cg%na, d_u, g_u, fopts, work)
         end if
         ! The kernel response is per density: its grid pass is not shared
         ! (see this module's header).
         do k = 1, cg%na
            call trc_xc_fxc_rks(b, xg, func, dmat, d_u(:, :, k), v_resp(:, :, k), budget, lp)
         end do
         do k = 1, cg%na
            kk = cg%act(k)
            call cphf_axpy_matrix(nao, nao, 1.0_dp, v_resp(:, :, k), g_u(:, :, k))
            call lp%gemm_mat(g_u(:, :, k), cmo(:, 1:nocc), temporary_no2)
            call lp%gemm_mat(cmo(:, nocc + 1:nocc + nvirt), temporary_no2, cg%ap(:, :, kk), transa="T", alpha=2.0_dp)
            call cphf_add_diag(nvirt, nocc, cg%diagv, cg%p(:, :, kk), cg%ap(:, :, kk))
         end do
      end subroutine matvec

   end subroutine trc_cpks_solve_rks

   recursive subroutine trc_scf_polarizability_rks(b, pl, eri, xg, func, nocc, cmo, eps, dmat, alpha, opts, res, &
                                                   la, budget)
      !!
      !! Static dipole polarizability through trc_cpks_solve_rks: same
      !! construction as trc_cphf's `trc_scf_polarizability_rhf` (its own
      !! comment on the symmetrised alpha_xy applies verbatim), with the
      !! ground-state density and functional threaded through to the solver.
      !! `cmo`/`eps`/`dmat` are `res_scf%cmo(:,:,1)`/`res_scf%eps(:,1)`/
      !! `res_scf%dmat(:,:,1)`, HOST, exactly as trc_scf_run hands them back;
      !! `xg` is built from `res_scf%grid_r`/`grid_w` by the caller, so the
      !! quadrature here is the one the SCF converged against.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      integer, intent(in) :: nocc
      real(dp), intent(in) :: cmo(b%nao, b%nao), eps(b%nao), dmat(b%nao, b%nao)
      real(dp), intent(out) :: alpha(3, 3)
      type(trc_cphf_options_t), intent(in) :: opts
      type(trc_cphf_result_t), intent(out) :: res
      type(trc_linalg_t), intent(inout), optional :: la
      !! The caller's handles; absent, made and released for this call.
      integer(int64), intent(in), optional :: budget

      real(dp), allocatable :: mmat(:, :, :), temporary(:, :), bvec(:, :, :), u(:, :, :)
      integer :: nao, nvirt, x, y
      character(len=256) :: reason

      reason = cpks_refuse_reason(func)
      if (len_trim(reason) == 0) reason = integrals_multipole_lmax_refusal(b)
      if (len_trim(reason) > 0) then
         call cphf_refuse_polarizability(trim(reason), alpha, res)
         return
      end if

      nao = b%nao
      nvirt = nao - nocc
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(nao)
            call trc_scf_polarizability_rks(b, pl, eri, xg, func, nocc, cmo, eps, dmat, alpha, opts, res, la_local, &
                                            budget)
            call la_local%release()
         end block
         return
      end if

      allocate (mmat(nao, nao, TRC_NMULT))
      call trc_multipoles(b, pl, [0.0_dp, 0.0_dp, 0.0_dp], mmat)

      allocate (temporary(nao, nocc), bvec(nvirt, nocc, 3), u(nvirt, nocc, 3))
      !$acc enter data copyin(cmo, mmat) create(temporary, bvec, u)
      do x = 1, 3
         call la%gemm_mat(mmat(:, :, x), cmo(:, 1:nocc), temporary)
         call la%gemm_mat(cmo(:, nocc + 1:nao), temporary, bvec(:, :, x), transa="T")
      end do

      call trc_cpks_solve_rks(b, eri, la, xg, func, nao, nocc, nvirt, cmo, eps, dmat, 3, bvec, u, opts, res, budget)

      do y = 1, 3
         do x = 1, 3
            alpha(x, y) = -2.0_dp*(la%dot_2d(bvec(:, :, x), u(:, :, y)) + la%dot_2d(bvec(:, :, y), u(:, :, x)))
         end do
      end do

      !$acc exit data delete(cmo, mmat, temporary, bvec, u)
      deallocate (mmat, temporary, bvec, u)
   end subroutine trc_scf_polarizability_rks

   subroutine cpks_kernel_setup(this, b, xg, func, dmat, cmo, nocc, la)
      !! Keep the functional and the orbitals `cmo` (n, nmo), occupied
      !! columns first -- host arrays, the Cartesian AO space the grid's
      !! collocation runs in -- on the device, and build `cache` from the
      !! reference density `dmat` (n, n), once, for every CPKS/Z-vector CG
      !! iteration this kernel runs through (trc_xc_fxc_cache_t's own
      !! header). `dmat` need not stay resident after this call: the cache
      !! keeps its own share of it (coefp and, where it fits, the
      !! collocation itself). `la` is the caller's GEMM handles, passed
      !! through to the cache's own build; absent, it makes and releases
      !! its own.
      class(trc_cpks_kernel_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(:, :), cmo(:, :)
      integer, intent(in) :: nocc
      type(trc_linalg_t), intent(inout), optional :: la
      integer :: n
      call this%release()
      n = size(cmo, 1)
      this%func = func
      this%n = n
      this%nocc = nocc
      this%nvir = size(cmo, 2) - nocc
      allocate (this%cocc(n, nocc), this%cvir(n, this%nvir))
      allocate (this%xden(n, n), this%xden_t(n, n), this%vresp(n, n), this%half(n, nocc))
      this%cocc = cmo(:, 1:nocc)
      this%cvir = cmo(:, nocc + 1:size(cmo, 2))
      !$acc enter data copyin(this%cocc, this%cvir) create(this%xden, this%xden_t, this%vresp, this%half)
      if (present(la)) then
         call this%cache%setup(b, xg, func, dmat, la)
      else
         call this%cache%setup(b, xg, func, dmat)
      end if
      this%ready = .true.
   end subroutine cpks_kernel_setup

   subroutine cpks_kernel_add_rotation(this, b, xg, lp, u, au, goo)
      !! For the rotation D_U = C_v U C_o^T + (C_v U C_o^T)^T: au += 2 C_v^T
      !! f_xc[D_U] C_o (the orbital Hessian's convention, trc_cpks_solve_rks's
      !! matvec) and goo += C_o^T f_xc[D_U] C_o, each when present. u (nvir,
      !! nocc), au and goo device-resident.
      class(trc_cpks_kernel_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: u(:, :)
      real(dp), intent(inout), optional :: au(:, :), goo(:, :)
      if (.not. this%ready) error stop "trc_cpks: kernel used before setup"
      call lp%gemm_mat(this%cvir, u, this%half)
      call lp%gemm_mat(this%half, this%cocc, this%xden, transb="T")
      call lp%transpose(this%n, this%n, this%xden, this%n, this%xden_t, this%n)
      call cphf_axpy_matrix(this%n, this%n, 1.0_dp, this%xden_t, this%xden)
      call kernel_response(this, b, xg, lp)
      if (present(au)) call lp%gemm_mat(this%cvir, this%half, au, transa="T", alpha=2.0_dp, beta=1.0_dp)
      if (present(goo)) call lp%gemm_mat(this%cocc, this%half, goo, transa="T", beta=1.0_dp)
   end subroutine cpks_kernel_add_rotation

   subroutine cpks_kernel_add_general(this, b, xg, lp, xao, gvo, goo)
      !! gvo += C_v^T f_xc[X] C_o and goo += C_o^T f_xc[X] C_o for a general
      !! symmetric AO X (n, n): a relaxed density. Every array device-resident.
      class(trc_cpks_kernel_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: xao(:, :)
      real(dp), intent(inout) :: gvo(:, :), goo(:, :)
      if (.not. this%ready) error stop "trc_cpks: kernel used before setup"
      call cphf_copy_matrix(this%n, this%n, xao, this%xden)
      call kernel_response(this, b, xg, lp)
      call lp%gemm_mat(this%cvir, this%half, gvo, transa="T", beta=1.0_dp)
      call lp%gemm_mat(this%cocc, this%half, goo, transa="T", beta=1.0_dp)
   end subroutine cpks_kernel_add_general

   subroutine kernel_response(this, b, xg, lp)
      !! this%half := f_xc[this%xden] C_o, through this%vresp -- against
      !! `this%cache` (cpks_kernel_setup), not a fresh collocation: every
      !! CG iteration through this routine reuses it.
      type(trc_cpks_kernel_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_linalg_t), intent(inout) :: lp
      if (this%budget > 0) then
         call trc_xc_fxc_rks_apply(b, xg, this%cache, this%xden, this%vresp, this%budget, lp)
      else
         call trc_xc_fxc_rks_apply(b, xg, this%cache, this%xden, this%vresp, la=lp)
      end if
      call lp%gemm_mat(this%vresp, this%cocc, this%half)
   end subroutine kernel_response

   subroutine cpks_kernel_release(this)
      class(trc_cpks_kernel_t), intent(inout) :: this
      if (this%ready) then
         !$acc exit data delete(this%cocc, this%cvir, this%xden, this%xden_t, this%vresp, this%half)
      end if
      call this%cache%release()
      if (allocated(this%cocc)) deallocate (this%cocc)
      if (allocated(this%cvir)) deallocate (this%cvir)
      if (allocated(this%xden)) deallocate (this%xden)
      if (allocated(this%xden_t)) deallocate (this%xden_t)
      if (allocated(this%vresp)) deallocate (this%vresp)
      if (allocated(this%half)) deallocate (this%half)
      this%ready = .false.
   end subroutine cpks_kernel_release

   subroutine cpks_fitted_apply(this, b, xg, dfjk, lp, u, au)
      !! au := 2 C_v^T (J_fit - (a_x/2) K_fit + f_xc)[D_U] C_o, the orbital
      !! Hessian's two-electron and kernel part (no (e_a - e_i) diagonal).
      !! u and au (nvir, nocc) device-resident.
      class(trc_cpks_fitted_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(df_jk_t), intent(in) :: dfjk
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: u(:, :)
      real(dp), intent(inout) :: au(:, :)
      call this%rot%apply(dfjk, lp, u, au)
      call this%kernel%add_rotation(b, xg, lp, u, au=au)
   end subroutine cpks_fitted_apply

   subroutine cpks_fitted_solve(this, b, xg, dfjk, lp, bvec, u)
      !! (e_a - e_i) u_ai + [A u]_ai = -b_ai for every right-hand side of
      !! `bvec` (nvir, nocc, ncomp), A this type's orbital Hessian, `xg` the
      !! grid the reference converged on: trc_cphf_solve_rhf_fitted's CG
      !! with `apply` as its matvec. bvec and u device-resident; this%res
      !! says how it went (non-convergence, breakdown and NaN reported, never
      !! passed as converged -- trc_cphf_solve_rhf's own comment).
      class(trc_cpks_fitted_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(df_jk_t), intent(in) :: dfjk
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: bvec(:, :, :)
      real(dp), intent(inout) :: u(:, :, :)

      real(dp), allocatable :: r(:, :), z(:, :), p(:, :), ap(:, :), diagv(:, :)
      real(dp) :: rz, rz_old, pap, alpha_cg, beta_cg, resid
      integer :: nocc, nvirt, ncomp, it, comp, i, a
      logical :: broke
      character(len=256) :: reason

      ! Reset field by field: a structure constructor of a type with an
      ! allocatable component is one nvfortran has miscompiled.
      if (allocated(this%res%iterations)) deallocate (this%res%iterations)
      this%res%converged = .true.
      this%res%message = ""
      nvirt = this%rot%nvir
      nocc = this%rot%nocc
      ncomp = size(bvec, 3)
      allocate (this%res%iterations(ncomp))
      this%res%iterations = 0
      reason = cpks_refuse_reason(this%kernel%func)
      if (len_trim(reason) > 0) then
         this%res%converged = .false.
         this%res%message = reason
         return
      end if
      if (size(bvec, 1) /= nvirt .or. size(bvec, 2) /= nocc .or. this%kernel%nocc /= nocc .or. &
          this%kernel%nvir /= nvirt) error stop "trc_cpks: the fitted solve's right-hand side, rotation and "// &
         "kernel disagree on the orbitals"
      allocate (r(nvirt, nocc), z(nvirt, nocc), p(nvirt, nocc), ap(nvirt, nocc), diagv(nvirt, nocc))
      do i = 1, nocc
         do a = 1, nvirt
            diagv(a, i) = this%rot%eps(nocc + a) - this%rot%eps(i)
         end do
      end do
      !$acc enter data create(r, z, p, ap)
      !$acc enter data copyin(diagv)
      this%res%converged = .true.
      this%res%message = ""
      do comp = 1, ncomp
         call cphf_neg_matrix(nvirt, nocc, bvec(:, :, comp), r)
         call cphf_zero_matrix(nvirt, nocc, u(:, :, comp))
         call cphf_precond_matrix(nvirt, nocc, diagv, r, z)
         call cphf_copy_matrix(nvirt, nocc, z, p)
         rz = lp%dot_2d(r, z)
         resid = sqrt(lp%dot_2d(r, r))
         it = 0
         broke = .false.
         ! `.not. (resid < conv)`: a NaN residual must read as not converged
         ! (trc_cphf_solve_rhf's own comment).
         do while (it < this%opts%max_iteration .and. .not. (resid < this%opts%conv_residual))
            call this%apply(b, xg, dfjk, lp, p, ap)
            call cphf_add_diag(nvirt, nocc, diagv, p, ap)
            pap = lp%dot_2d(p, ap)
            if (.not. (pap > 0.0_dp)) then
               broke = .true.
               exit
            end if
            alpha_cg = rz/pap
            call cphf_axpy_matrix(nvirt, nocc, alpha_cg, p, u(:, :, comp))
            call cphf_axpy_matrix(nvirt, nocc, -alpha_cg, ap, r)
            resid = sqrt(lp%dot_2d(r, r))
            it = it + 1
            if (resid < this%opts%conv_residual) exit
            call cphf_precond_matrix(nvirt, nocc, diagv, r, z)
            rz_old = rz
            rz = lp%dot_2d(r, z)
            beta_cg = rz/rz_old
            call cphf_combine_p(nvirt, nocc, z, beta_cg, p)
         end do
         this%res%iterations(comp) = it
         if (broke) then
            this%res%converged = .false.
            this%res%message = "trc_cpks: CG breakdown (p^T A p <= 0, or NaN) on a right-hand side"
         else if (.not. (resid < this%opts%conv_residual)) then
            this%res%converged = .false.
            this%res%message = "trc_cpks: a right-hand side did not converge"
         end if
         if (this%opts%verbose) then
            block
               character(len=1024) :: logline
               write (logline, "(a,i0,a,i0,a,es9.2)") &
                  "   cpks (fitted) rhs ", comp, ": ", it, " iterations, residual ", resid
               call global_logger%info(trim(logline))
            end block
         end if
      end do
      !$acc exit data delete(diagv)
      !$acc exit data delete(r, z, p, ap)
   end subroutine cpks_fitted_solve

   subroutine cpks_fitted_release(this)
      class(trc_cpks_fitted_t), intent(inout) :: this
      call this%rot%release()
      call this%kernel%release()
   end subroutine cpks_fitted_release

end module trc_cpks
