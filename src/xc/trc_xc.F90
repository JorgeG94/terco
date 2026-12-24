!
! The exchange-correlation integrator: density in, energy and potential matrix out, every grid loop inside `do concurrent`.
!
! For a closed-shell density D and a functional f(rho, sigma):
!     E_xc = sum_g w_g rho_g eps(rho_g, sigma_g),
!     V_uv = sum_g w_g [ v_rho chi_u chi_v + 2 v_sigma grad rho . (grad chi_u chi_v + chi_u grad chi_v) ].
! The factor of two on the sigma term and the symmetrisation are where a GGA goes wrong by a few mEh while converging;
! check_xc_energy compares V_uv element by element against libxc. UKS uses sigma_aa, sigma_ab, sigma_bb with the same
! kernels. A meta-GGA adds tau = 1/2 sum_uv D_uv grad chi_u . grad chi_v (libxc's and pyscf's convention) and its potential.
!
! Per chunk of batches, the "Batch Dense D" pipeline (Stocks and Barca, JCTC 2025, 21, 10263): collocate chi and its
! gradient once per point; X = chi D (GEMM); the functional and Z = w (v_rho/2 chi + 2 v_sigma grad rho . grad chi);
! V_b = chi^T Z (GEMM); scatter V_uv += V_b(u,v) + V_b(v,u), atomic because batches share functions.
! Per-point contraction instead of GEMMs took 0.6 s per iteration on cholesterol, against under 0.1 s expected.
!
! Padding and storage: one cuBLAS call per batch cost 37 us, three quarters of the time. So points and functions are
! padded (XC_NP_PAD, XC_NL_PAD) and batches are stored in padded-shape order, so each run of equal shape is one
! strided-batched GEMM. c_off(ib) gives a batch's tile; the pair kernels walk storage order through `ord`.
!
! Loop bodies live in `routine seq` procedures that the loops call. Inline, nvfortran parallelises the local-basis loops
! across a block and gives each point a whole block: two orders of magnitude slower.
!
! Chunks are cut so the value tile fits `budget` doubles. Density screening skips a batch whose bound
! sum_uv |D_uv| m_u m_v (m_u the largest value of function u on the batch) is below `rho_tol`.
! Ranks: batches are dealt round-robin by cost; V, E_xc and the electron count are summed, and V is broadcast from rank 0
! (an allreduce does not give identical bits everywhere). E_xc and the electron count are summed on the host, since
! `do concurrent` has no portable reduction.
#include "inc/trc_dc_index.inc"

module trc_xc
   use pic_types, only: dp, int64
   use trc_basis_types, only: trc_basis_t
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_eval_point, xc_eval_point_polar, &
      xc_eval_point_fxc, xc_eval_point_mgga, xc_eval_point_mgga_polar, XC_MAX_KERNELS, &
      XC_FAMILY_MGGA
   use trc_xc_functional_fxc, only: xc_eval_point_fxc_polar, XC_NX, XC_NF
   use trc_collocation, only: collocation_shell, NCART_MAX
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use pic_timer, only: timer_type
   use trc_error, only: error_t, ERROR_VALIDATION
   use pic_mpi_lib, only: comm_t, allreduce, bcast, MPI_SUM
   implicit none
   private

   public :: trc_xc_rks, trc_xc_uks, trc_xc_fxc_rks, trc_xc_rho, XC_RHO_TOL
   public :: trc_xc_options_t, trc_xc_options, trc_xc_result_t
   public :: XC_NP_PAD, XC_NL_PAD, xc_sort_by_shape
   public :: XC_BUDGET, xc_screen, xc_zero, xc_collocate, xc_gather, xc_resp_scatter_many
   public :: trc_xc_kernel_points_rks, trc_xc_kernel_points_t
   public :: trc_xc_fxc_cache_t, trc_xc_fxc_rks_apply, trc_xc_fxc_rks_apply_many, trc_xc_fxc_vec_chunk, trc_xc_fxc_vec_bytes
   public :: trc_xc_fxc_rks_apply_many_lent
   public :: trc_xc_kxc_rks_apply, trc_xc_kxc_refuse_reason, trc_xc_response_refuse_reason, XC_KXC_STEP
   public :: trc_xc_grad_coef_rks, trc_xc_grad_coef_t

   real(dp), parameter :: XC_RHO_TOL = 1.0e-12_dp
   !! A batch whose bound on rho is below this is skipped. The functionals'
   !! own density thresholds are 1e-12 to 1e-32; check_xc_energy measures
   !! what this value costs against an unscreened evaluation.
   integer, parameter :: XC_NP_PAD = 128   !! tile rows are padded to a multiple of this
   integer, parameter :: XC_NL_PAD = 32    !! and tile columns to a multiple of this
   integer(int64), parameter :: XC_BUDGET = 8388608_int64
   !! Default cap on the stored basis values per chunk, in doubles: 8M,
   !! 256 MB with the gradients.
   real(dp), parameter :: XC_KXC_STEP = 1.0e-5_dp
   !! trc_xc_kxc_rks_apply's central-difference step: the largest relative change of rho or |grad rho| along B.
   !! Its deviation from pyscf's analytic kxc (water/6-31G*, test/check_xc_kxc.F90) comes from three sources:
   !!   FD truncation   about 0.6 step**2 (6e-11 at 1e-5, 6e-9 at 1e-4);
   !!   round-off       about 1.5e-16/step (1.5e-11 at 1e-5);
   !!   input mismatch  a floor of about 1.4e-9 (the AO mapping into pyscf's basis, and the SCF density's own noise).
   !! 1e-5 sits where truncation and round-off are both well under that floor. A per-point cut at XC_RHO_TOL (not used
   !! by trc_xc_fxc_rks) moved the B3LYP trace by 1.5e-9.
   real(dp), parameter :: XC_KXC_TMAX = 1.0e30_dp
   !! Cap on the step t itself, so a denormal relative size of B (t of
   !! 1e300 or Inf) cannot make rho + t rho_B overflow into 0*Inf.
   real(dp), parameter :: XC_KXC_RHO_MIN = 1.0e-32_dp
   !! Densities at or under this give zero, where the kernels' own
   !! thresholds already do (and the relative step needs rho > 0).
   integer, parameter :: XC_FXC_NCOEF = 7
   !! trc_xc_fxc_cache_t's coefp columns: grad rho(1:3), vsigma, v2rho2,
   !! v2rhosigma, v2sigma2.
   integer, parameter :: XC_FXC_NPOLAR = 24
   !! The same of an unrestricted reference (`setup_polar`): grad rho_a(1:3), grad rho_b(1:3), then
   !! `xc_eval_point_fxc_polar`'s output for a GGA, in libxc's order: vsigma(3), v2rho2(3), v2rhosigma(6), v2sigma2(6).

   type :: trc_xc_options_t
      !! How trc_xc_rks/trc_xc_uks run; build it with `trc_xc_options`,
      !! whose absent arguments leave these defaults.
      integer(int64) :: budget = XC_BUDGET
      !! Caps the stored basis values per chunk, in doubles; the gradients
      !! take three times as much again, and a meta-GGA three more tiles
      !! per spin. At least 1.
      real(dp) :: rho_tol = XC_RHO_TOL
      !! Density screening threshold on the per-batch bound of rho; zero
      !! screens nothing.
      type(comm_t) :: comm
      !! Split the batches over its ranks (RANKS in this module's header):
      !! a copy of the caller's handle, read only when `has_comm`.
      logical :: has_comm = .false.
   end type trc_xc_options_t

   type :: trc_xc_kernel_points_t
      !! Per grid point, what d/dR Tr(P V_xc[D]) needs (trc_xc_grad_potential):
      !! the coefficients of the two densities' derivatives in the integrand
      !! G = sum_g w_g [v_rho rho_P + 2 v_sigma grad rho . grad rho_P], v at the
      !! reference density D. Filled by trc_xc_kernel_points_rks on the
      !! device, in xg's own point order, zero on a batch its `active` drops;
      !! each array mapped on its own, unmapped by `release`.
      integer :: npts = 0
      real(dp), allocatable :: coef_d(:)
      !! (npts): f_rr rho_P + 2 f_rs grad rho . grad rho_P, what multiplies d rho.
      real(dp), allocatable :: vec_d(:, :)
      !! (3, npts): 2 f_rs rho_P grad rho + 4 f_ss (grad rho . grad rho_P) grad rho
      !! + 2 v_sigma grad rho_P, what multiplies d grad rho.
      real(dp), allocatable :: vrho(:), vsigma(:)
      !! (npts): the potential at D, what multiplies d rho_P and (with grho) d grad rho_P.
      real(dp), allocatable :: grho(:, :)
      !! (3, npts): grad rho of D.
      real(dp), allocatable :: energy(:)
      !! (npts): the integrand itself, unweighted (the partition response's).
   contains
      procedure :: release => xc_kernel_points_release
   end type trc_xc_kernel_points_t

   type :: trc_xc_grad_coef_t
      !! Per grid point and channel, what trc_xc_grad_response_many's force
      !! sweep needs (trc_xc_grad_coef_rks fills it, on the device, in xg's own
      !! point order, zero on a batch its `active` drops). Column I of ncol has
      !! channels 3 (I - 1) + 1 .. 3 I: the reference density D, the column's
      !! P and its T. A channel's force is sum_g w_g [a drho_s + b . d grad rho_s]
      !! (unweighted a, b), s the density it reads.
      integer :: npts = 0
      integer :: ncol = 0
      !! Set by trc_xc_grad_coef_rks, from the density slots it is given.
      integer, allocatable :: active(:)
      !! (nbatch), set by the caller: 1 for a batch that is kept.
      integer(int64) :: tcap = XC_BUDGET
      !! Set by the caller: the most doubles one tile of a chunk may hold.
      logical :: no_kxc = .false.
      !! Set by the caller, a diagnostic: leave out the k_xc part of the D
      !! channel (what a gradient built on f_xc alone gives). The negative
      !! control of the tests.
      real(dp), allocatable :: cf(:, :, :)
      !! (4, npts, 3 ncol): a, then b(1:3).
      real(dp), allocatable :: energy(:, :)
      !! (npts, ncol): the column's integrand, unweighted -- Tr(P V) and
      !! 1/2 E''[T, T] per point -- which the partition's response needs.
   contains
      procedure :: release => xc_grad_coef_release
   end type trc_xc_grad_coef_t

   type :: trc_xc_fxc_cache_t
      !! Across one CPKS/Z-vector CG solve, f_xc[D_U] is linear in a FIXED reference density `dmat`, so the collocated
      !! chi/grad-chi tiles and the ground state's rho, grad rho and kernel second derivatives never change between
      !! iterations. `fxc_cache_setup` computes them once; `trc_xc_fxc_rks_apply` reuses them and redoes only the
      !! trial density's gather, GEMM and point contraction.
      !!
      !! RESIDENCY: batches 1..nres (natural order; their tiles are stored in the global shape order, see `rpt`) stay
      !! on the device as far as fxc_cache_budget_bytes (free device memory, as in trc_scf_df_response) allows. The rest
      !! are recollocated on every call, with no second rho/sigma pass: `coefp` holds the reference share for every batch.
      logical :: ready = .false.
      logical :: mapped = .false.
      !! npp/nlp/c_off/coefp/rpt (and chi/gchi when nres_chi > 0) are on the
      !! device: false only for an empty grid, which fxc_cache_setup
      !! returns on before mapping anything.
      logical :: triplet = .false.
      !! `coefp` holds the spin-difference (triplet) kernel, folded into the singlet's columns
      !! (`xc_fxc_setup_point_body_triplet`), so every apply routine works on either unchanged. Set it before
      !! `setup`; `release` clears it.
      logical :: polar = .false.
      !! `coefp` holds every spin block of an unrestricted reference's kernel (XC_FXC_NPOLAR columns, `setup_polar`).
      !! The densities of an apply then come in pairs, alpha of trial vector k at 2 k - 1 and its beta at 2 k, and
      !! so do the responses.
      integer :: nbatch = 0, nres = 0
      integer, allocatable :: npp(:), nlp(:)
      !! (nbatch): padded point/function counts per batch, as in
      !! trc_xc_fxc_rks's own npp/nlp.
      integer, allocatable :: c_off(:)
      !! (nbatch+1): batch ib's offset into `chi`/`gchi` when ib <= nres
      !! (resident, global across the whole solve); -1 otherwise.
      integer(int64) :: nres_chi = 0
      real(dp), allocatable :: chi(:), gchi(:, :)
      !! (nres_chi), (nres_chi, 3): the resident batches' collocation.
      real(dp), allocatable :: coefp(:, :)
      !! (npts, 7): grad rho(1:3), vsigma, v2rho2, v2rhosigma, v2sigma2 at
      !! `dmat`, every point, resident or not.
      integer, allocatable :: rpt(:), rpt_off(:)
      !! The resident batches' points as ONE list in the global shape order (`fxc_resident_order`), so a run of resident
      !! batches is a contiguous slice: rpt(rpt_off(k) + 1 : rpt_off(k + 1)) are the global point indices of the k-th batch
      !! of that order. `rpt` (4 bytes a point, against coefp's 56) stays on the device for the cache's life; `rpt_off`
      !! stays on the host. The point kernel then launches once per chunk, not once per batch. 40 waters, PBE,
      !! def2-SVP Cartesian, 5 roots TDA, V100, NVHPC 26.9: per batch the point kernel was 154,070 launches of 96 us
      !! (14.8 s of a 53.9 s excited-state phase, with 161,650 host-to-device copies); per chunk it is 1,155 launches and
      !! 1.6 s (phase 35.3 s, 4,400 copies), the same excitation energies.
   contains
      procedure :: setup => fxc_cache_setup
      procedure :: setup_polar => fxc_cache_setup_polar
      procedure :: release => fxc_cache_release
   end type trc_xc_fxc_cache_t

   type :: xc_fxc_apply_t
      !! How `fxc_apply_core` runs, bundled so the routine stays within the
      !! argument limit.
      integer(int64) :: budget = 0
      !! Chunk / vector-scratch cap in doubles; <= 0 is the default cap.
      logical :: symmetrize = .true.
      !! Symmetrise each density ((D + D^T)/2) before the gather; false only
      !! for a caller that guarantees a symmetric density.
      logical :: lent = .false.
      !! `v_resp` is already present on the device and stays there: it is
      !! zeroed by a kernel, never uploaded, and not copied back (a host
      !! caller's `v_resp` is zeroed on the host, uploaded and pulled back).
   end type xc_fxc_apply_t

   type, extends(trc_xc_options_t) :: xc_run_t
      !! What `xc_drive` runs with: the caller's options and the spin count.
      integer :: nspin = 1
   end type xc_run_t

   type :: trc_xc_result_t
      !! What trc_xc_rks/trc_xc_uks return besides the potential.
      real(dp) :: exc = 0.0_dp      !! E_xc
      real(dp) :: nelec = 0.0_dp    !! the electron count integrated on the grid
      real(dp) :: t_points = 0.0_dp
      !! Wall time in the point kernel, for the benchmark. A `do
      !! concurrent` under -stdpar returns when the device is done, so the
      !! clock around it is the kernel's.
      real(dp) :: t_pairs = 0.0_dp
      !! Wall time in the pair kernel, measured the same way.
      integer :: n_skipped = 0      !! batches the density screening removed
   end type trc_xc_result_t

contains

   function trc_xc_options(budget, rho_tol, comm) result(options)
      !!
      !! A trc_xc_options_t from the caller's own optional settings, passed
      !! straight through: an absent one keeps its default. `comm` is copied
      !! (a communicator handle and its cached rank and size).
      !!
      integer(int64), intent(in), optional :: budget
      real(dp), intent(in), optional :: rho_tol
      type(comm_t), intent(in), optional :: comm
      type(trc_xc_options_t) :: options

      if (present(budget)) options%budget = max(budget, 1_int64)
      if (present(rho_tol)) options%rho_tol = rho_tol
      if (present(comm)) then
         options%comm = comm
         options%has_comm = .true.
      end if
   end function trc_xc_options

   recursive subroutine trc_xc_rks(b, xg, func, dmat, vxc, result, options, la)
      !!
      !! E_xc, V_xc and the integrated electron count for a closed-shell density.
      !! `la` is the caller's GEMM handles; absent, the call makes a set and
      !! releases it (the recursive call below, with its own).
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao)
      real(dp), intent(out) :: vxc(b%nao, b%nao)
      type(trc_xc_result_t), intent(out) :: result
      type(trc_xc_options_t), intent(in), optional :: options   !! absent, every default
      type(trc_linalg_t), intent(inout), optional :: la
      type(xc_run_t) :: run

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_rks(b, xg, func, dmat, vxc, result, options, la_local)
            call la_local%release()
         end block
         return
      end if
      if (present(options)) run%trc_xc_options_t = options
      run%nspin = 1
      call xc_drive(b, xg, func, run, dmat, vxc, result, la)
   end subroutine trc_xc_rks

   recursive subroutine trc_xc_uks(b, xg, func, dmat, vxc, result, options, la)
      !!
      !! The same for a spin-polarised density: D(:,:,1) is alpha, D(:,:,2)
      !! beta, and the potentials come back in the same slots.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao, 2)
      real(dp), intent(out) :: vxc(b%nao, b%nao, 2)
      type(trc_xc_result_t), intent(out) :: result
      type(trc_xc_options_t), intent(in), optional :: options
      type(trc_linalg_t), intent(inout), optional :: la   !! as trc_xc_rks's
      type(xc_run_t) :: run

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_uks(b, xg, func, dmat, vxc, result, options, la_local)
            call la_local%release()
         end block
         return
      end if
      if (present(options)) run%trc_xc_options_t = options
      run%nspin = 2
      call xc_drive(b, xg, func, run, dmat, vxc, result, la)
   end subroutine trc_xc_uks

   recursive subroutine trc_xc_rho(b, xg, dmat, rho, budget, la)
      !!
      !! rho at every point of `xg`, in xg's own (permuted) order, for a density
      !! analysis that wants the values rather than a functional of them (the
      !! Hirshfeld partition). xc_drive's first half -- collocate, gather, X_b =
      !! chi_b D_b by batched GEMM -- then a point kernel that keeps rho = sum_u
      !! X_u chi_u. No density screening and no rank split: every point is
      !! asked for. `dmat` need not be symmetric-positive (a spin density is
      !! fine). `b` and `xg` must already be on the device, as for trc_xc_rks.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      real(dp), intent(in) :: dmat(b%nao, b%nao)
      real(dp), intent(out) :: rho(xg%npts)
      integer(int64), intent(in), optional :: budget   !! as trc_xc_options_t's
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer(int64) :: cap, need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, k, nb, k0, k1, cnt, mp, ml, nwork
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:)
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), zt(:, :), dloc(:, :)

      rho = 0.0_dp
      if (xg%npts == 0) return
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_rho(b, xg, dmat, rho, budget, la_local)
            call la_local%release()
         end block
         return
      end if
      cap = XC_BUDGET
      if (present(budget)) cap = max(budget, 1_int64)

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch))
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc enter data copyin(dmat, npp, nlp) create(rho)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = b0 + k - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, 1), zt(nchi, 1), dloc(max(npairs, 1), 1))
         !$acc enter data create(chi, gchi, xt, zt, dloc) copyin(c_off, pr_off, ord, pb_off, wk_off)
         ! Padding must be zero, as in xc_drive: it feeds the GEMM.
         call xc_zero(nchi, 1, chi, zt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, 1, b%nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, 1), xt(c_off(ib) + 1, 1))
            end if
            k0 = k1 + 1
         end do
         call xc_rho_points(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, xg%nbatch, &
                            nchi, chi, xt, rho)

         !$acc exit data delete(chi, gchi, xt, zt, dloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, zt, dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc update self(rho)
      !$acc exit data delete(dmat, npp, nlp, rho)
   end subroutine trc_xc_rho

   subroutine xc_rho_points(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, nchi, chi, xt, rho)
      integer, intent(in) :: np, p0, npts, nbatch
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), xt(nchi, 1)
      real(dp), intent(inout) :: rho(npts)
      integer :: g

      do concurrent(g=1:np)
         rho(p0 + g - 1) = xc_rho_point_body(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                             nchi, chi, xt)
      end do
   end subroutine xc_rho_points

   pure function xc_rho_point_body(gg, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, nchi, chi, xt) &
      result(rho)
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), xt(nchi, 1)
      real(dp) :: rho
      integer :: ib, nloc, ld, off, u, i

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         rho = rho + xt(i, 1)*chi(i)
      end do
   end function xc_rho_point_body

   subroutine xc_drive(b, xg, func, run, dmat, vxc, result, la)
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      type(xc_run_t), intent(in) :: run
      real(dp), intent(in) :: dmat(b%nao, b%nao, run%nspin)
      real(dp), intent(out) :: vxc(b%nao, b%nao, run%nspin)
      type(trc_xc_result_t), intent(out) :: result
      type(trc_linalg_t), intent(inout) :: la

      integer(int64) :: cap
      real(dp) :: exc, nelec, t_points, t_pairs, rho_tol
      integer(int64) :: need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, rank, nranks, k, s, nb, k0, k1, cnt, mp, ml, nspin
      integer, allocatable :: c_off(:), pr_off(:), active(:), order(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:)
      integer :: nwork
      real(dp), allocatable :: cost(:)
      real(dp) :: es(2)
      logical :: split
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), zt(:, :), dloc(:, :), vloc(:, :), eg(:), ng(:)
      real(dp), allocatable :: yt(:, :, :)
      !! meta-GGA only: (d chi/dx) D per direction and spin, then the tau
      !! potential tile in the same storage (see the module header)
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)
      type(timer_type) :: tm
      logical :: mgga
      integer :: x

      nspin = run%nspin
      mgga = func%family == XC_FAMILY_MGGA
      kid = func%kid
      coef = func%coef
      cap = max(run%budget, 1_int64)
      rho_tol = run%rho_tol
      vxc = 0.0_dp
      exc = 0.0_dp
      nelec = 0.0_dp
      t_points = 0.0_dp
      t_pairs = 0.0_dp
      if (xg%npts == 0) return

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1), active(xg%nbatch))
      allocate (npp(xg%nbatch), nlp(xg%nbatch))

      ! Ranks: cost-sorted round-robin ownership. A batch another rank owns
      ! starts inactive here and is never even bounded.
      rank = 0
      nranks = 1
      split = .false.
      if (run%has_comm) then
         rank = run%comm%rank()
         nranks = run%comm%size()
         split = nranks > 1
      end if
      active = 1
      if (split) then
         allocate (cost(xg%nbatch), order(xg%nbatch))
         do ib = 1, xg%nbatch
            nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
            npb = xg%b_off(ib + 1) - xg%b_off(ib)
            cost(ib) = real(npb, dp)*real(nloc, dp)*real(4 + nloc, dp)
            order(ib) = ib
         end do
         call sort_desc(xg%nbatch, cost, order)
         do k = 1, xg%nbatch
            if (mod(k - 1, nranks) /= rank) active(order(k)) = 0
         end do
      end if

      !$acc data copyin(dmat, kid, coef) copy(active, vxc) create(npp, nlp)
      ! Density screening: bound rho on each owned batch, on the device where
      ! the density is, and drop what cannot reach the tolerance.
      call xc_screen(xg%nbatch, nspin, b%nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, xg%b_amax, &
                     rho_tol, active)
      !$acc update self(active)
      ! What the screen removed, not what the other ranks own.
      result%n_skipped = count(active == 0) - (xg%nbatch - n_owned(xg%nbatch, rank, nranks))

      ! A caller that keeps vxc resident (the SCF) has its device copy
      ! untouched by the host zeroing above; the accumulation must start
      ! from zero there too. Inside the region vxc is present either way.
      !$acc update device(vxc)
      ! Padded tile shape of every batch; inactive ones have no functions.
      do ib = 1, xg%nbatch
         nloc = (xg%b_aooff(ib + 1) - xg%b_aooff(ib))*active(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc update device(npp, nlp)
      b0 = 1
      do while (b0 <= xg%nbatch)
         ! The chunk: as many batches as the budget holds, and at least one.
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         ! Storage order: by padded shape, so equal shapes are contiguous.
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = b0 + k - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         ! Offsets in storage order: tiles (point fastest), and (u,v) pairs.
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k + 1) = npairs
            ! Collocation work items: (shell, point) of every active batch,
            ! point fastest, so a warp holds one shell at consecutive points.
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))*active(ib)
            wk_off(k + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, nspin), zt(nchi, nspin))
         allocate (dloc(max(npairs, 1), nspin), vloc(max(npairs, 1), nspin), eg(np), ng(np))
         !$acc enter data create(chi, gchi, xt, zt, dloc, vloc, eg, ng) copyin(c_off, pr_off, ord, pb_off, wk_off)
         if (mgga) then
            allocate (yt(nchi, 3, nspin))
            !$acc enter data create(yt)
         end if

         call tm%start()
         ! Padding rows and columns must be zero, not whatever the allocation
         ! held: a NaN there would poison the GEMM. chi feeds both GEMMs, Z
         ! the second; X, D_b and V_b are written in full.
         call xc_zero(nchi, nspin, chi, zt)
         ! A meta-GGA's GEMMs read grad chi too, so its padding must be zero
         ! as well; Y and W then come out zero there without further help.
         if (mgga) call xc_zero_grad(nchi, gchi)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, nspin, b%nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         ! X_b = chi_b D_b: one strided-batched GEMM per run of equal shape.
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, nspin
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
                  if (mgga) then
                     ! Y_x = (d chi/dx)_b D_b, for tau.
                     do x = 1, 3
                        call la%gemm_batched(gemm_shape, gchi(c_off(ib) + 1, x), dloc(pr_off(ib) + 1, s), &
                                             yt(c_off(ib) + 1, x, s))
                     end do
                  end if
               end do
            end if
            k0 = k1 + 1
         end do
         if (mgga) then
            call xc_points_mgga(np, p0, nspin, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, &
                                active, xg%nbatch, func%nk, kid, coef, nchi, chi, gchi, xt, zt, yt, eg, ng)
         else
            call xc_points(np, p0, nspin, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, active, &
                           xg%nbatch, func%nk, kid, coef, nchi, chi, gchi, xt, zt, eg, ng)
         end if
         t_points = t_points + tm%get_elapsed_time()
         call tm%start()

         !$acc update self(eg, ng)
         exc = exc + sum(eg)
         nelec = nelec + sum(ng)

         ! V_b = chi_b^T Z_b, same grouping, then into V with its transpose.
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(ml, ml, mp, cnt, transa="T")
               do s = 1, nspin
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), zt(c_off(ib) + 1, s), vloc(pr_off(ib) + 1, s))
                  if (mgga) then
                     ! V_b += sum_x (d chi/dx)_b^T W_x, W_x in Y_x's storage.
                     do x = 1, 3
                        call la%gemm_batched(gemm_shape, gchi(c_off(ib) + 1, x), yt(c_off(ib) + 1, x, s), &
                                             vloc(pr_off(ib) + 1, s), beta=1.0_dp)
                     end do
                  end if
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_scatter(npairs, nb, ord, pb_off, nspin, b%nao, vxc, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                         nlp, xg%nbatch, vloc)
         t_pairs = t_pairs + tm%get_elapsed_time()

         !$acc exit data delete(chi, gchi, xt, zt, dloc, vloc, eg, ng, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, zt, dloc, vloc, eg, ng, ord, pb_off, wk_off)
         if (mgga) then
            !$acc exit data delete(yt)
            deallocate (yt)
         end if
         b0 = b1 + 1
      end do
      !$acc end data

      ! Across ranks: sum, then rank 0's copy everywhere. A resident caller's
      ! V lives on the device and the data region above did not bring it
      ! back, so fetch it, reduce on the host, and put the result back.
      if (split) then
         !$acc update self(vxc) if_present
         call sum_ranks(run%comm, vxc, b%nao*b%nao*nspin)
         !$acc update device(vxc) if_present
         es = [exc, nelec]
         call sum_ranks(run%comm, es, 2)
         exc = es(1)
         nelec = es(2)
      end if
      result%exc = exc
      result%nelec = nelec
      result%t_points = t_points
      result%t_pairs = t_pairs
   end subroutine xc_drive

   recursive subroutine trc_xc_fxc_rks(b, xg, func, dmat, dmat_u, v_resp, budget, la)
      !! The CPKS XC kernel response, restricted: f_xc[D_U]_uv = integral phi_u phi_v (v2rho2 rho_U + v2rhosigma dsigma_U)
      !! for LDA, plus the GGA sigma-response through grad rho (ground state) and grad rho_U (trial). xc_resp_point_body
      !! has the per-point formula. Same batches and collocate-then-GEMM pipeline as `trc_xc_rks`, except that two densities
      !! are gathered per batch: `dmat` (fixed for a whole CPKS solve) and `dmat_u` (rebuilt every CG iteration). The point
      !! kernel evaluates second derivatives.
      !!
      !! No density screening and no rank splitting. Every CG iteration must apply the SAME linear operator, and screening
      !! on the trial density (which the solve drives to zero) would change it from one matvec to the next. ERI screening
      !! (`density_screen` in trc_eri.F90) has the same requirement.
      !!
      !! `dmat` and `dmat_u` are device-resident (as trc_cphf's `cmo`/`D_U`): the caller copies `dmat` in before the CG loop
      !! and keeps `dmat_u` resident. `v_resp` is written in full, not accumulated into.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao), dmat_u(b%nao, b%nao)
      real(dp), intent(out) :: v_resp(b%nao, b%nao)
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer :: nao
      integer(int64) :: need, nchi, cap
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, nb, k0, k1, cnt, mp, ml, s
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:)
      integer :: nwork
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), zt(:, :), dloc(:, :), vloc(:), dpack(:, :, :)
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)

      nao = b%nao
      kid = func%kid
      coef = func%coef
      v_resp = 0.0_dp
      if (xg%npts == 0) return
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_fxc_rks(b, xg, func, dmat, dmat_u, v_resp, budget, la_local)
            call la_local%release()
         end block
         return
      end if
      cap = XC_BUDGET
      if (present(budget)) cap = max(budget, 1_int64)

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch))
      allocate (dpack(nao, nao, 2))


      !$acc data copyin(dmat, dmat_u, kid, coef) copy(v_resp) create(npp, nlp, dpack)
      !$acc update device(v_resp)
      call xc_pack2(nao, dmat, dmat_u, dpack)
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc update device(npp, nlp)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k0 = 1, nb
            ord(k0) = b0 + k0 - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k0 = 1, nb
            ib = ord(k0)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k0 + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k0 + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, 2), zt(nchi, 1))
         allocate (dloc(max(npairs, 1), 2), vloc(max(npairs, 1)))
         !$acc enter data create(chi, gchi, xt, zt, dloc, vloc) copyin(c_off, pr_off, ord, pb_off, wk_off)

         call xc_zero(nchi, 1, chi, zt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, 2, nao, dpack, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, 2
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_resp_points(np, p0, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, &
                             xg%nbatch, func%nk, kid, coef, nchi, chi, gchi, xt, zt)

         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(ml, ml, mp, cnt, transa="T")
               call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), zt(c_off(ib) + 1, 1), vloc(pr_off(ib) + 1))
            end if
            k0 = k1 + 1
         end do
         call xc_resp_scatter(npairs, nb, ord, pb_off, nao, v_resp, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                              nlp, xg%nbatch, vloc)

         !$acc exit data delete(chi, gchi, xt, zt, dloc, vloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, zt, dloc, vloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc end data
   end subroutine trc_xc_fxc_rks

   integer(int64) function fxc_cache_budget_bytes() result(bytes)
      !! Device bytes free for trc_xc_fxc_cache_t's resident chi/grad-chi
      !! tiles: 48 bytes per padded (point, function) slot kept (chi, its
      !! three gradient tiles, and the largest tile `trc_xc_fxc_rks_apply`
      !! holds alongside them at once -- X = chi dmat_u and the response
      !! tile Z, one each), 1.5 GB held back for the libraries and a CG
      !! iteration's own small working chunk (trc_scf_df_response's
      !! cache_budget pattern). The host build keeps up to 2 GB, so the
      !! cached path is exercised there too, not only under -stdpar=gpu.
#ifdef TRC_DEVICE
      bytes = fxc_free_bytes() - 1536_int64*1024*1024
#else
      bytes = fxc_free_bytes()
#endif
      bytes = max(bytes, 0_int64)
   end function fxc_cache_budget_bytes

   integer(int64) function fxc_free_bytes() result(bytes)
      !! Free device bytes right now (a fixed 2 GB on the host build), the one
      !! place the response code asks the device: fxc_cache_budget_bytes
      !! (cache residency, at setup) and trc_xc_fxc_vec_chunk (vector scratch,
      !! at apply time, when the resident tiles are already counted out).
#ifdef TRC_DEVICE
#ifdef TERCO_HIP
      use trc_hip, only: acc_get_property => hip_get_property, acc_get_device_num => hip_get_device_num, &
                         acc_get_device_type => hip_get_device_type, acc_property_free_memory
#else
      use openacc, only: acc_get_property, acc_get_device_num, acc_get_device_type, &
                         acc_property_free_memory
#endif
      bytes = int(acc_get_property(acc_get_device_num(acc_get_device_type()), acc_get_device_type(), &
                                   acc_property_free_memory), int64)
#else
      bytes = 2_int64*1024*1024*1024
#endif
   end function fxc_free_bytes

   subroutine fxc_resident_order(nres, npp, nlp, sord)
      !! sord(1:nres) := 1..nres, shape-sorted (xc_sort_by_shape): the
      !! GLOBAL order a cache's resident chi/grad-chi are stored in, so
      !! that a strided batched GEMM over a run of matching (npp, nlp)
      !! never crosses a batch this run excludes, whatever per-call cap
      !! later splits the run into. Deterministic (an insertion sort on
      !! fixed inputs), so trc_xc_fxc_rks_apply recomputes the identical
      !! sequence from the same `cache%npp`/`cache%nlp` every call, rather
      !! than this type carrying a redundant field for it.
      integer, intent(in) :: nres
      integer, intent(in) :: npp(:), nlp(:)
      integer, intent(out) :: sord(nres)
      integer :: k
      do k = 1, nres
         sord(k) = k
      end do
      call xc_sort_by_shape(nres, npp, nlp, sord)
   end subroutine fxc_resident_order

   subroutine fxc_cache_setup(this, b, xg, func, dmat, la, res_budget, chunk_cap)
      !! Collocate every batch once against `dmat` and fill `coefp`, and keep chi/grad-chi resident for as many batches as
      !! fxc_cache_budget_bytes allows (this%nres). Their storage follows the GLOBAL shape order (fxc_resident_order, over
      !! every candidate batch): a strided batched GEMM needs runs of equal padded shape laid out back to back, and only a
      !! global sort guarantees that under any per-call split. So the point kernel walks the chunk's slice of `rpt` (one
      !! launch per chunk). `dmat` need not stay resident after this call; `la` absent: made and released here.
      !!
      !! `res_budget` (bytes) replaces fxc_cache_budget_bytes as the residency limit, so a test can force the overflow path
      !! on a small system (too small for any batch leaves nres = 0). `chunk_cap` (doubles) replaces XC_BUDGET as the cap on
      !! one chunk's basis tile, so a test can split the resident region. Absent both, the device budget applies and batch 1
      !! is always kept resident. The built cache does not depend on `chunk_cap`.
      !!
      !! With `this%triplet` set beforehand, `coefp` is filled with the kernel of a spin polarisation, (f_aa - f_ab)/2, of the
      !! closed shell `dmat`: the response of the alpha potential to a trial m = D_a - D_b.
      class(trc_xc_fxc_cache_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao)
      type(trc_linalg_t), intent(inout), optional :: la
      integer(int64), intent(in), optional :: res_budget
      integer(int64), intent(in), optional :: chunk_cap

      this%polar = .false.
      call fxc_cache_build(this, b, xg, func, dmat, la, res_budget, chunk_cap)
   end subroutine fxc_cache_setup

   subroutine fxc_cache_setup_polar(this, b, xg, func, dmats, la, res_budget)
      !! `setup` for an unrestricted reference, `dmats` its alpha and beta densities: the spin-resolved kernel
      !! (`polar`). Applied by the same routines as the restricted one, to pairs of densities.
      class(trc_xc_fxc_cache_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmats(b%nao, b%nao, 2)
      type(trc_linalg_t), intent(inout), optional :: la
      integer(int64), intent(in), optional :: res_budget
      this%polar = .true.
      call fxc_cache_build(this, b, xg, func, dmats, la, res_budget)
   end subroutine fxc_cache_setup_polar

   recursive subroutine fxc_cache_build(this, b, xg, func, dmat, la, res_budget, chunk_cap)
      !! The body of both setups: the closed shell's total density or, with `polar` set, the alpha and beta ones.
      class(trc_xc_fxc_cache_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao, *)
      type(trc_linalg_t), intent(inout), optional :: la
      integer(int64), intent(in), optional :: res_budget
      integer(int64), intent(in), optional :: chunk_cap

      integer :: s
      integer :: nao
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, nb, k0, k1, cnt, mp, ml, nwork, k, q0, g
      integer, allocatable :: pr_off(:), ord(:), pb_off(:), wk_off(:), sord(:)
      integer(int64) :: cap, need, nchi, resbytes
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), xt_res(:, :), dloc(:, :)
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)
      logical :: triplet, polar
      integer :: nd

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call fxc_cache_build(this, b, xg, func, dmat, la_local, res_budget, chunk_cap)
            call la_local%release()
         end block
         return
      end if

      triplet = this%triplet
      polar = this%polar
      call this%release()
      this%triplet = triplet
      this%polar = polar
      nd = merge(2, 1, polar)
      nao = b%nao
      kid = func%kid
      coef = func%coef
      this%nbatch = xg%nbatch
      allocate (this%coefp(max(xg%npts, 1), merge(XC_FXC_NPOLAR, XC_FXC_NCOEF, this%polar)))
      this%coefp = 0.0_dp
      allocate (this%npp(max(xg%nbatch, 1)), this%nlp(max(xg%nbatch, 1)), this%c_off(xg%nbatch + 1))
      this%c_off = -1
      allocate (this%rpt(1), this%rpt_off(1))
      this%rpt = 0
      this%rpt_off = 0
      this%nres = 0
      this%nres_chi = 0
      this%ready = .true.
      if (xg%nbatch == 0 .or. xg%npts == 0) return

      allocate (pr_off(xg%nbatch + 1))
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         this%npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         this%nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do

      if (present(res_budget)) then
         resbytes = max(res_budget, 0_int64)
      else
         resbytes = fxc_cache_budget_bytes()
         ! The spin-resolved kernel's further columns, 136 bytes a point, are not in that budget's reserve.
         if (this%polar) resbytes = max(resbytes - 8_int64*(XC_FXC_NPOLAR - XC_FXC_NCOEF)*xg%npts, 0_int64)
      end if
      need = 0
      do ib = 1, xg%nbatch
         if (need + 48_int64*int(this%npp(ib), int64)*int(this%nlp(ib), int64) > resbytes &
             .and. (ib > 1 .or. present(res_budget))) exit
         need = need + 48_int64*int(this%npp(ib), int64)*int(this%nlp(ib), int64)
         this%nres = ib
      end do
      allocate (sord(max(this%nres, 1)))
      if (this%nres > 0) call fxc_resident_order(this%nres, this%npp, this%nlp, sord)
      do k = 1, this%nres
         ib = sord(k)
         this%c_off(ib) = int(this%nres_chi)
         this%nres_chi = this%nres_chi + int(this%npp(ib), int64)*int(this%nlp(ib), int64)
      end do
      if (this%nres_chi > 0) then
         allocate (this%chi(this%nres_chi), this%gchi(this%nres_chi, 3))
         !$acc enter data create(this%chi, this%gchi)
         call xc_zero_resident(this%nres_chi, this%chi, this%gchi)
      end if
      if (this%nres > 0) then
         deallocate (this%rpt, this%rpt_off)
         allocate (this%rpt_off(this%nres + 1))
         this%rpt_off(1) = 0
         do k = 1, this%nres
            ib = sord(k)
            this%rpt_off(k + 1) = this%rpt_off(k) + (xg%b_off(ib + 1) - xg%b_off(ib))
         end do
         allocate (this%rpt(max(this%rpt_off(this%nres + 1), 1)))
         do k = 1, this%nres
            ib = sord(k)
            do g = 1, xg%b_off(ib + 1) - xg%b_off(ib)
               this%rpt(this%rpt_off(k) + g) = xg%b_off(ib) + g - 1
            end do
         end do
      end if

      !$acc data copyin(dmat(:, :, 1:nd), kid, coef)
      !$acc enter data copyin(this%npp, this%nlp, this%c_off, this%rpt) create(this%coefp)
      this%mapped = .true.
      cap = XC_BUDGET
      if (present(chunk_cap)) cap = max(chunk_cap, 1_int64)
      if (this%nres_chi > 0) then
         ! One X = chi dmat tile, sized once over the WHOLE resident
         ! region (this%c_off's offsets span it, not a sub-chunk): every
         ! resident sub-chunk below writes and reads only its own slice,
         ! so this is one allocation for the whole setup, not one per
         ! sub-chunk.
         allocate (xt_res(this%nres_chi, nd))
         !$acc enter data create(xt_res)
      end if
      b0 = 1
      do while (b0 <= this%nres)
         ! Resident: a run of the GLOBAL shape order sord(b0:b1), grown by
         ! the per-call cap; chi/grad-chi written straight into
         ! this%chi/this%gchi at their already fixed offsets -- no local
         ! c_off, no reallocation, and sord(b0:b1) is already shape-sorted
         ! (a contiguous run of a sorted sequence), so no per-chunk re-sort.
         need = 0
         b1 = b0 - 1
         do k = b0, this%nres
            ib = sord(k)
            if (need + int(this%npp(ib), int64)*int(this%nlp(ib), int64) > cap .and. k > b0) exit
            need = need + int(this%npp(ib), int64)*int(this%nlp(ib), int64)
            b1 = k
         end do
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = sord(b0 + k - 1)
         end do
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            pr_off(ib) = npairs
            npairs = npairs + this%nlp(ib)*this%nlp(ib)
            pb_off(k + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k + 1) = nwork
         end do
         allocate (dloc(max(npairs, 1), nd))
         !$acc enter data create(dloc) copyin(ord, pb_off, wk_off)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           this%c_off, this%npp, xg%nbatch, this%nres_chi, this%chi, this%gchi)
         call xc_gather(npairs, nb, ord, pb_off, nd, nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        this%nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = this%npp(ib)
            ml = this%nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (this%npp(ord(k1 + 1)) /= mp .or. this%nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, nd
                  call la%gemm_batched(gemm_shape, this%chi(this%c_off(ib) + 1), dloc(pr_off(ib) + 1, s), &
                                       xt_res(this%c_off(ib) + 1, s))
               end do
            end if
            k0 = k1 + 1
         end do
         ! One launch for the chunk: its points are a contiguous slice of rpt.
         q0 = this%rpt_off(b0)
         if (this%polar) then
            call xc_fxc_setup_listed_polar(this%rpt_off(b1 + 1) - q0, q0, xg%npts, size(this%rpt), this%rpt, &
                                           xg%batch_of, xg%b_off, xg%b_aooff, this%c_off, this%npp, xg%nbatch, &
                                           func%nk, kid, coef, this%nres_chi, this%chi, this%gchi, xt_res, this%coefp)
         else if (this%triplet) then
            call xc_fxc_setup_listed_triplet(this%rpt_off(b1 + 1) - q0, q0, xg%npts, size(this%rpt), this%rpt, &
                                             xg%batch_of, xg%b_off, xg%b_aooff, this%c_off, this%npp, xg%nbatch, &
                                             func%nk, kid, coef, this%nres_chi, this%chi, this%gchi, xt_res, this%coefp)
         else
            call xc_fxc_setup_listed(this%rpt_off(b1 + 1) - q0, q0, xg%npts, size(this%rpt), this%rpt, xg%batch_of, &
                                     xg%b_off, xg%b_aooff, this%c_off, this%npp, xg%nbatch, func%nk, kid, coef, &
                                     this%nres_chi, this%chi, this%gchi, xt_res, this%coefp)
         end if
         !$acc exit data delete(dloc, ord, pb_off, wk_off)
         deallocate (dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      if (this%nres_chi > 0) then
         !$acc exit data delete(xt_res)
         deallocate (xt_res)
      end if
      b0 = this%nres + 1
      do while (b0 <= xg%nbatch)
         ! Overflow: exactly trc_xc_fxc_rks's own chunking, one spin,
            ! chi/grad-chi transient (never kept).
            need = 0
            b1 = b0 - 1
            do ib = b0, xg%nbatch
               if (need + int(this%npp(ib), int64)*int(this%nlp(ib), int64) > cap .and. ib > b0) exit
               need = need + int(this%npp(ib), int64)*int(this%nlp(ib), int64)
               b1 = ib
            end do
            nchi = max(need, 1_int64)
            p0 = xg%b_off(b0)
            np = xg%b_off(b1 + 1) - p0
            nb = b1 - b0 + 1
            allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
            do k = 1, nb
               ord(k) = b0 + k - 1
            end do
            call xc_sort_by_shape(nb, this%npp, this%nlp, ord)
            need = 0
            npairs = 0
            nwork = 0
            pb_off(1) = 0
            wk_off(1) = 0
            do k = 1, nb
               ib = ord(k)
               this%c_off(ib) = int(need)
               pr_off(ib) = npairs
               need = need + int(this%npp(ib), int64)*int(this%nlp(ib), int64)
               npairs = npairs + this%nlp(ib)*this%nlp(ib)
               pb_off(k + 1) = npairs
               nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
               wk_off(k + 1) = nwork
            end do
            allocate (chi(nchi), gchi(nchi, 3), xt(nchi, nd), dloc(max(npairs, 1), nd))
            !$acc enter data create(chi, gchi, xt, dloc) copyin(ord, pb_off, wk_off)
            !$acc update device(this%c_off)
            call xc_zero_grad_only(nchi, chi)
            call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                              xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                              this%c_off, this%npp, xg%nbatch, nchi, chi, gchi)
            call xc_gather(npairs, nb, ord, pb_off, nd, nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                           this%nlp, xg%nbatch, dloc)
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = this%npp(ib)
               ml = this%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (this%npp(ord(k1 + 1)) /= mp .or. this%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
                  do s = 1, nd
                     call la%gemm_batched(gemm_shape, chi(this%c_off(ib) + 1), dloc(pr_off(ib) + 1, s), &
                                          xt(this%c_off(ib) + 1, s))
                  end do
               end if
               k0 = k1 + 1
            end do
            if (this%polar) then
               call xc_fxc_setup_points_polar(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, this%c_off, &
                                              this%npp, xg%nbatch, func%nk, kid, coef, nchi, chi, gchi, xt, this%coefp)
            else if (this%triplet) then
               call xc_fxc_setup_points_triplet(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, this%c_off, &
                                                this%npp, xg%nbatch, func%nk, kid, coef, nchi, chi, gchi, xt, this%coefp)
            else
               call xc_fxc_setup_points(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, this%c_off, this%npp, &
                                        xg%nbatch, func%nk, kid, coef, nchi, chi, gchi, xt, this%coefp)
            end if
            ! Reset to the "not resident" sentinel: this batch's local
            ! offset above has no meaning once this chunk is gone. Before
            ! `ord` is freed: reading it after the deallocate below was a
            ! use-after-free that small systems survived by luck and gly10
            ! (B2PLYP --df gradient) did not.
            do k = 1, nb
               this%c_off(ord(k)) = -1
            end do
            !$acc exit data delete(chi, gchi, xt, dloc, ord, pb_off, wk_off)
            deallocate (chi, gchi, xt, dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      ! The device copy still holds the last chunk's offsets; the apply
      ! reads the sentinel.
      !$acc update device(this%c_off)
      !$acc end data
      ! this%npp, this%nlp, this%c_off, this%coefp, this%rpt (and this%chi/this%gchi,
      ! entered above when nres_chi > 0) stay mapped for
      ! trc_xc_fxc_rks_apply's whole life; fxc_cache_release unmaps them.
   end subroutine fxc_cache_build

   recursive subroutine trc_xc_fxc_rks_apply(b, xg, cache, dmat_u, v_resp, budget, la)
      !! v_resp := f_xc[dmat_u] at the reference density `cache` was built
      !! from (trc_xc_fxc_rks's own formula): the one-density case of
      !! `trc_xc_fxc_rks_apply_many`, which documents the pipeline. Identical
      !! to the former single-density code: `dmat_u` MUST be symmetric (to
      !! roundoff is enough, as the CPKS callers' densities are) and is used
      !! as is, with no symmetrising copy -- use `trc_xc_fxc_rks_apply_many`
      !! for a possibly non-symmetric density. `budget` <= 0 or absent is the
      !! default chunk cap. `dmat_u` is device-resident; `la` absent, made and
      !! released here.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      real(dp), intent(in) :: dmat_u(b%nao, b%nao)
      real(dp), intent(out) :: v_resp(b%nao, b%nao)
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la

      type(xc_fxc_apply_t) :: opts

      opts%symmetrize = .false.
      if (present(budget)) opts%budget = budget
      call fxc_apply_core(b, xg, cache, 1, dmat_u, v_resp, opts, la)
   end subroutine trc_xc_fxc_rks_apply

   function trc_xc_fxc_vec_bytes(b, xg, cache, budget) result(bytes)
      !! Device bytes ONE trial density in flight costs `trc_xc_fxc_rks_apply_many`: the quantity
      !! `trc_xc_fxc_vec_chunk` divides the free memory by (nao^2 + 2 T + 2 P doubles, its header has T and P). A
      !! caller that gives the rest of the device to something else leaves this much per vector it wants
      !! in one pass, and at least one; with none left the first call fails allocating the X and Z tiles. 0 for an
      !! empty cache.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer(int64), intent(in), optional :: budget
      integer(int64) :: bytes
      integer(int64) :: cap, need, pairs, tile, pmax, per_vec
      integer :: k, ib, b0
      integer, allocatable :: sord(:)
      logical :: given

      bytes = 0
      if (.not. cache%ready .or. xg%npts == 0) return
      given = .false.
      if (present(budget)) given = budget > 0
      cap = XC_BUDGET
      if (given) cap = budget

      tile = cache%nres_chi
      pmax = 0
      allocate (sord(max(cache%nres, 1)))
      if (cache%nres > 0) call fxc_resident_order(cache%nres, cache%npp, cache%nlp, sord)
      b0 = 1
      do while (b0 <= cache%nres)
         need = 0
         pairs = 0
         k = b0
         do while (k <= cache%nres)
            ib = sord(k)
            if (need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64) > cap .and. k > b0) exit
            need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
            pairs = pairs + int(cache%nlp(ib), int64)**2
            k = k + 1
         end do
         pmax = max(pmax, pairs)
         b0 = k
      end do
      deallocate (sord)
      b0 = cache%nres + 1
      do while (b0 <= xg%nbatch)
         need = 0
         pairs = 0
         ib = b0
         do while (ib <= xg%nbatch)
            if (need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
            pairs = pairs + int(cache%nlp(ib), int64)**2
            ib = ib + 1
         end do
         tile = max(tile, need)
         pmax = max(pmax, pairs)
         b0 = ib
      end do
      per_vec = int(b%nao, int64)**2 + 2_int64*tile + 2_int64*pmax
      bytes = 8_int64*per_vec
   end function trc_xc_fxc_vec_bytes

   function trc_xc_fxc_vec_chunk(b, xg, cache, nvec, budget) result(nvc)
      !! How many of `nvec` trial densities `trc_xc_fxc_rks_apply_many` takes per pass (>= 1; the last pass takes the rest).
      !!
      !! One density in flight costs, in doubles: nao^2 (its symmetrised copy), 2 T (X = chi D and the response tile Z,
      !! T the largest tile held at once) and 2 P (gathered slices and pair tiles, P the largest chunk's sum of nlp^2).
      !! The cache's residency already counts one X and one Z, so a second density is the first real extra cost. The cap
      !! is `budget` doubles when given (> 0), else half the free device memory less 256 MB (2 GB on the host build).
      !! Water/6-31G* (19 AOs, 34k points, all batches resident) takes about 0.9 MB per density; a 500-function molecule
      !! with a 1 GB resident region takes ~2 GB per density, which is what this bounds.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer, intent(in) :: nvec
      integer(int64), intent(in), optional :: budget
      integer :: nvc

      integer(int64) :: limit, per_vec
      logical :: given

      nvc = max(nvec, 1)
      if (.not. cache%ready .or. xg%npts == 0 .or. nvec <= 1) return
      given = .false.
      if (present(budget)) given = budget > 0
      per_vec = trc_xc_fxc_vec_bytes(b, xg, cache, budget)/8_int64
      if (given) then
         limit = budget
      else
         ! Half the free memory in doubles (bytes/16), less 256 MB (32M doubles).
         limit = max(fxc_free_bytes()/16_int64 - 33554432_int64, 0_int64)
      end if
      nvc = int(max(1_int64, min(int(nvec, int64), limit/max(per_vec, 1_int64))))
   end function trc_xc_fxc_vec_chunk

   recursive subroutine trc_xc_fxc_rks_apply_many(b, xg, cache, nvec, dmats_u, v_resp, budget, la)
      !! The many-trial-density f_xc response; see `fxc_apply_core` for the
      !! pipeline. Every density is symmetrised first, so a non-symmetric
      !! `dmats_u(:, :, k)` is fine. `budget` (doubles) caps both the
      !! basis-value chunk and the vector scratch; <= 0 or absent is the
      !! default cap (a present 0 is NOT a one-double cap). `la` absent, made
      !! and released here.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer, intent(in) :: nvec
      real(dp), intent(in) :: dmats_u(b%nao, b%nao, max(nvec, 1))
      real(dp), intent(out) :: v_resp(b%nao, b%nao, max(nvec, 1))
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la

      type(xc_fxc_apply_t) :: opts

      if (present(budget)) opts%budget = budget
      call fxc_apply_core(b, xg, cache, nvec, dmats_u, v_resp, opts, la)
   end subroutine trc_xc_fxc_rks_apply_many

   recursive subroutine trc_xc_fxc_rks_apply_many_lent(b, xg, cache, nvec, dmats_u, v_resp, budget, la)
      !! `trc_xc_fxc_rks_apply_many` for a `v_resp` that is already present on
      !! the device and stays there, as `dmats_u` is: the routine zeroes it
      !! with a kernel, so no nao^2 nvec of zeros goes up, and does not pull it
      !! down (the host copy is left stale). The host-array routine uploads the
      !! host zeros and copies the result back. The TDDFT matvecs take this
      !! one: on a V100 (40 waters, def2-SVP Cartesian, TDA, NVHPC 26.9) the
      !! upload and download were 40 to 56 MB each per Davidson iteration.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer, intent(in) :: nvec
      real(dp), intent(in) :: dmats_u(b%nao, b%nao, max(nvec, 1))
      !! Present on the device.
      real(dp), intent(out) :: v_resp(b%nao, b%nao, max(nvec, 1))
      !! Present on the device, written in full there; the host copy is stale.
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la

      type(xc_fxc_apply_t) :: opts

      opts%lent = .true.
      if (present(budget)) opts%budget = budget
      call fxc_apply_core(b, xg, cache, nvec, dmats_u, v_resp, opts, la)
   end subroutine trc_xc_fxc_rks_apply_many_lent

   recursive subroutine fxc_apply_core(b, xg, cache, nvec, dmats_u, v_resp, opts, la)
      !! v_resp(:, :, k) := f_xc[dmats_u(:, :, k)] for k = 1..nvec at the reference density `cache` was built from
      !! (restricted, LDA and GGA): the many-density form of the TDDFT matvec. Per batch the cached chi/grad-chi are read
      !! once (or collocated, for a batch the cache does not hold resident), and each density's gather, X = chi D,
      !! contraction and V = chi^T Z run against them. `cache` supplies the ground state's rho, grad rho and kernel for every k.
      !!
      !! With opts%symmetrize, `dmats_u` may be non-symmetric (a TDDFT transition density X + Y is not symmetric). The
      !! response depends only on (D + D^T)/2, but the point kernel's grad rho = 2 sum_uv D_uv chi_u grad chi_v is correct
      !! only for symmetric D, so each density is symmetrised (xc_symmetrize) before the gather. For a symmetric input that
      !! is the identity. The output is symmetric (xc_resp_scatter_vb adds V + V^T).
      !!
      !! `dmats_u` is device-resident as in trc_xc_fxc_rks_apply; `v_resp` is written in full. nvec <= 0 only zeroes it.
      !! Scratch beyond the cache is per density in flight nao^2 + 2 T + 2 P (trc_xc_fxc_vec_chunk); a larger nvec runs in
      !! passes, each re-collocating the batches the cache does not hold. opts%budget bounds both the basis chunk and this
      !! scratch. With opts%symmetrize false the density is read as is (no copy): the caller guarantees symmetry.
      !! `la` absent: made and released here.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer, intent(in) :: nvec
      real(dp), intent(in) :: dmats_u(b%nao, b%nao, max(nvec, 1))
      real(dp), intent(out) :: v_resp(b%nao, b%nao, max(nvec, 1))
      type(xc_fxc_apply_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout), optional :: la

      integer :: nao
      integer(int64) :: cap, need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, np, p0, npairs, nb, k0, k1, cnt, mp, ml, k, q0
      integer :: nvc, v0, nv
      integer, allocatable :: pr_off(:), ord(:), pb_off(:), sord(:), c_off_local(:)
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:), zt(:), dloc(:), vloc(:), dsym(:, :, :)
      real(dp), allocatable :: xt_res(:), zt_res(:)
      integer(int64) :: nv8
      integer :: nwork
      integer, allocatable :: wk_off(:)

      nao = b%nao
      if (nvec < 1) then
         call fxc_zero_resp(opts%lent, nao, max(nvec, 1), v_resp)
         return
      end if
      call fxc_zero_resp(opts%lent, nao, nvec, v_resp)
      if (xg%npts == 0 .or. .not. cache%ready) return
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call fxc_apply_core(b, xg, cache, nvec, dmats_u, v_resp, opts, la_local)
            call la_local%release()
         end block
         return
      end if
      cap = XC_BUDGET
      if (opts%budget > 0) cap = opts%budget
      nvc = trc_xc_fxc_vec_chunk(b, xg, cache, nvec, opts%budget)
      if (cache%polar) then
         if (mod(nvec, 2) /= 0) error stop "trc_xc: an unrestricted kernel takes densities in alpha, beta pairs"
         ! A trial vector's alpha and beta densities share a pass: the kernel couples them.
         nvc = max(2, 2*(nvc/2))
      end if

      allocate (pr_off(xg%nbatch + 1))
      !$acc data copyin(dmats_u) copy(v_resp)
      if (.not. opts%lent) then
         !$acc update device(v_resp)
      end if
      allocate (sord(max(cache%nres, 1)))
      if (cache%nres > 0) call fxc_resident_order(cache%nres, cache%npp, cache%nlp, sord)

      do v0 = 1, nvec, nvc
         nv = min(nvc, nvec - v0 + 1)
         nv8 = nv
         if (opts%symmetrize) then
            allocate (dsym(nao, nao, nv))
            !$acc enter data create(dsym)
            call xc_symmetrize(nao, nvec, v0, nv, dmats_u, nv, 1, dsym)
         end if
         if (cache%nres_chi > 0) then
            ! X = chi D_k and the response tile Z_k, sized once over the
            ! WHOLE resident region (cache%c_off's offsets span it): every
            ! resident sub-chunk below writes and reads only its own slice,
            ! so this is one allocation per pass, not one per sub-chunk --
            ! the same reasoning fxc_cache_setup's own xt_res comment gives.
            allocate (xt_res(cache%nres_chi*nv), zt_res(cache%nres_chi*nv))
            !$acc enter data create(xt_res, zt_res)
         end if

         ! Resident batches walk the GLOBAL shape order (sord, from fxc_resident_order), the order cache%c_off was
         ! assigned over. A per-chunk sort of a natural-order run can disagree, and a strided batched GEMM over a
         ! mismatched run reads and writes the wrong batches' slices. The point kernel walks the chunk's slice of
         ! cache%rpt, one launch per chunk.
         ! The resident region is zeroed once per pass, not per chunk: the point kernel writes every row it owns and
         ! never a batch's padding, and clearing per chunk was quadratic in the resident size.
         if (cache%nres > 0) call xc_zero_zt(cache%nres_chi*int(nv, int64), zt_res)
         b0 = 1
         do while (b0 <= cache%nres)
            need = 0
            b1 = b0 - 1
            do k = b0, cache%nres
               ib = sord(k)
               if (need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64) > cap .and. k > b0) exit
               need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
               b1 = k
            end do
            nb = b1 - b0 + 1
            allocate (ord(nb), pb_off(nb + 1))
            do k = 1, nb
               ord(k) = sord(b0 + k - 1)
            end do
            npairs = 0
            pb_off(1) = 0
            do k = 1, nb
               ib = ord(k)
               pr_off(ib) = npairs
               npairs = npairs + cache%nlp(ib)*cache%nlp(ib)
               pb_off(k + 1) = npairs
            end do
            allocate (dloc(max(npairs, 1)*nv8), vloc(max(npairs, 1)*nv8))
            !$acc enter data create(dloc, vloc) copyin(ord, pb_off)
            if (opts%symmetrize) then
               call xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dsym, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                                 cache%nlp, xg%nbatch, dloc)
            else
               call xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dmats_u(:, :, v0:v0 + nv - 1), xg%b_aooff, &
                                 size(xg%b_ao), xg%b_ao, cache%nlp, xg%nbatch, dloc)
            end if
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = cache%npp(ib)
               ml = cache%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (cache%npp(ord(k1 + 1)) /= mp .or. cache%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(mp, ml*nv, ml, cnt, lda=mp, ldb=ml, ldc=mp, sa=int(mp, int64)*ml, &
                                              sb=int(ml, int64)*ml*nv, sc=int(mp, int64)*ml*nv)
                  call la%gemm_batched(gemm_shape, cache%chi(cache%c_off(ib) + 1), dloc(pr_off(ib)*nv8 + 1), &
                                       xt_res(cache%c_off(ib)*nv8 + 1))
               end if
               k0 = k1 + 1
            end do
            ! One launch for the whole chunk: its points are the contiguous
            ! slice cache%rpt(q0 + 1 : q0 + np), already on the device.
            q0 = cache%rpt_off(b0)
            np = cache%rpt_off(b1 + 1) - q0
            if (cache%polar) then
               call xc_fxc_apply_listed_polar(np, nv, q0, xg%npts, size(cache%rpt), cache%rpt, xg%w, xg%batch_of, &
                                              xg%b_off, xg%b_aooff, cache%c_off, cache%npp, cache%nlp, xg%nbatch, &
                                              cache%nres_chi, cache%chi, cache%gchi, xt_res, cache%coefp, zt_res)
            else
               call xc_fxc_apply_listed_vb(np, nv, q0, xg%npts, size(cache%rpt), cache%rpt, xg%w, xg%batch_of, &
                                           xg%b_off, xg%b_aooff, cache%c_off, cache%npp, cache%nlp, xg%nbatch, &
                                           cache%nres_chi, cache%chi, cache%gchi, xt_res, cache%coefp, zt_res)
            end if
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = cache%npp(ib)
               ml = cache%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (cache%npp(ord(k1 + 1)) /= mp .or. cache%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(ml, ml*nv, mp, cnt, lda=mp, ldb=mp, ldc=ml, sa=int(mp, int64)*ml, &
                                              sb=int(mp, int64)*ml*nv, sc=int(ml, int64)*ml*nv, transa="T")
                  call la%gemm_batched(gemm_shape, cache%chi(cache%c_off(ib) + 1), &
                                       zt_res(cache%c_off(ib)*nv8 + 1), vloc(pr_off(ib)*nv8 + 1))
               end if
               k0 = k1 + 1
            end do
            call xc_resp_scatter_vb(npairs, nb, nv, v0, nvec, ord, pb_off, nao, v_resp, xg%b_aooff, &
                                    size(xg%b_ao), xg%b_ao, cache%nlp, xg%nbatch, vloc)
            !$acc exit data delete(dloc, vloc, ord, pb_off)
            deallocate (dloc, vloc, ord, pb_off)
            b0 = b1 + 1
         end do
         if (cache%nres_chi > 0) then
            !$acc exit data delete(xt_res, zt_res)
            deallocate (xt_res, zt_res)
         end if

         b0 = cache%nres + 1
         do while (b0 <= xg%nbatch)
            need = 0
            b1 = b0 - 1
            do ib = b0, xg%nbatch
               if (need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64) > cap .and. ib > b0) exit
               need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
               b1 = ib
            end do
            nchi = max(need, 1_int64)
            p0 = xg%b_off(b0)
            np = xg%b_off(b1 + 1) - p0
            nb = b1 - b0 + 1
            allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
            do k = 1, nb
               ord(k) = b0 + k - 1
            end do
            call xc_sort_by_shape(nb, cache%npp, cache%nlp, ord)
            need = 0
            npairs = 0
            nwork = 0
            pb_off(1) = 0
            wk_off(1) = 0
            allocate (c_off_local(xg%nbatch + 1))
            do k = 1, nb
               ib = ord(k)
               c_off_local(ib) = int(need)
               pr_off(ib) = npairs
               need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
               npairs = npairs + cache%nlp(ib)*cache%nlp(ib)
               pb_off(k + 1) = npairs
               nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
               wk_off(k + 1) = nwork
            end do
            allocate (chi(nchi), gchi(nchi, 3), xt(nchi*nv8), zt(nchi*nv8), dloc(max(npairs, 1)*nv8), &
                      vloc(max(npairs, 1)*nv8))
            !$acc enter data create(chi, gchi, xt, zt, dloc, vloc) copyin(c_off_local, ord, pb_off, wk_off)
            call xc_zero_grad_only(nchi, chi)
            call xc_zero_zt(nchi*int(nv, int64), zt)
            call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, &
                              b%sh_r, xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                              c_off_local, cache%npp, xg%nbatch, nchi, chi, gchi)
            if (opts%symmetrize) then
               call xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dsym, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                                 cache%nlp, xg%nbatch, dloc)
            else
               call xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dmats_u(:, :, v0:v0 + nv - 1), xg%b_aooff, &
                                 size(xg%b_ao), xg%b_ao, cache%nlp, xg%nbatch, dloc)
            end if
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = cache%npp(ib)
               ml = cache%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (cache%npp(ord(k1 + 1)) /= mp .or. cache%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(mp, ml*nv, ml, cnt, lda=mp, ldb=ml, ldc=mp, sa=int(mp, int64)*ml, &
                                              sb=int(ml, int64)*ml*nv, sc=int(mp, int64)*ml*nv)
                  call la%gemm_batched(gemm_shape, chi(c_off_local(ib) + 1), dloc(pr_off(ib)*nv8 + 1), &
                                       xt(c_off_local(ib)*nv8 + 1))
               end if
               k0 = k1 + 1
            end do
            if (cache%polar) then
               call xc_fxc_apply_points_polar(np, nv, p0, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, &
                                              c_off_local, cache%npp, cache%nlp, xg%nbatch, nchi, chi, gchi, xt, &
                                              cache%coefp, zt)
            else
               call xc_fxc_apply_points_vb(np, nv, p0, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off_local, &
                                           cache%npp, cache%nlp, xg%nbatch, nchi, chi, gchi, xt, cache%coefp, zt)
            end if
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = cache%npp(ib)
               ml = cache%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (cache%npp(ord(k1 + 1)) /= mp .or. cache%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(ml, ml*nv, mp, cnt, lda=mp, ldb=mp, ldc=ml, sa=int(mp, int64)*ml, &
                                              sb=int(mp, int64)*ml*nv, sc=int(ml, int64)*ml*nv, transa="T")
                  call la%gemm_batched(gemm_shape, chi(c_off_local(ib) + 1), zt(c_off_local(ib)*nv8 + 1), &
                                       vloc(pr_off(ib)*nv8 + 1))
               end if
               k0 = k1 + 1
            end do
            call xc_resp_scatter_vb(npairs, nb, nv, v0, nvec, ord, pb_off, nao, v_resp, xg%b_aooff, &
                                    size(xg%b_ao), xg%b_ao, cache%nlp, xg%nbatch, vloc)
            !$acc exit data delete(chi, gchi, xt, zt, dloc, vloc, c_off_local, ord, pb_off, wk_off)
            deallocate (chi, gchi, xt, zt, dloc, vloc, c_off_local, ord, pb_off, wk_off)
            b0 = b1 + 1
         end do
         if (opts%symmetrize) then
            !$acc exit data delete(dsym)
            deallocate (dsym)
         end if
      end do
      if (.not. opts%lent) then
         !$acc update self(v_resp)
      end if
      !$acc end data
      deallocate (pr_off, sord)
   end subroutine fxc_apply_core

   subroutine fxc_zero_resp(lent, nao, nvec, v_resp)
      !! v_resp := 0: on the host, or for a `lent` (device-resident) result on
      !! the device, one density at a time.
      logical, intent(in) :: lent
      integer, intent(in) :: nao, nvec
      real(dp), intent(out) :: v_resp(nao, nao, nvec)
      integer :: k
      if (.not. lent) then
         v_resp = 0.0_dp
         return
      end if
      do k = 1, nvec
         call fxc_zero_square(nao, v_resp(:, :, k))
      end do
   end subroutine fxc_zero_resp

   subroutine fxc_zero_square(n, a)
      integer, intent(in) :: n
      real(dp), intent(out) :: a(n, n)
      integer :: i, j
      do concurrent(j=1:n, i=1:n)
         a(i, j) = 0.0_dp
      end do
   end subroutine fxc_zero_square

   subroutine fxc_cache_release(this)
      class(trc_xc_fxc_cache_t), intent(inout) :: this
      if (this%mapped) then
         if (this%nres_chi > 0) then
            !$acc exit data delete(this%chi, this%gchi)
         end if
         !$acc exit data delete(this%npp, this%nlp, this%c_off, this%coefp, this%rpt)
      end if
      if (allocated(this%npp)) deallocate (this%npp)
      if (allocated(this%nlp)) deallocate (this%nlp)
      if (allocated(this%c_off)) deallocate (this%c_off)
      if (allocated(this%chi)) deallocate (this%chi)
      if (allocated(this%gchi)) deallocate (this%gchi)
      if (allocated(this%coefp)) deallocate (this%coefp)
      if (allocated(this%rpt)) deallocate (this%rpt)
      if (allocated(this%rpt_off)) deallocate (this%rpt_off)
      this%ready = .false.
      this%mapped = .false.
      this%triplet = .false.
      this%polar = .false.
      this%nbatch = 0
      this%nres = 0
      this%nres_chi = 0
   end subroutine fxc_cache_release

   subroutine xc_zero_resident(nchi, chi, gchi)
      !! The resident chi/grad-chi tiles' one-time zero, so that an
      !! overflow (never-resident) column's padding reads zero the one
      !! time a collocated resident neighbour's GEMM run folds it in.
      integer(int64), intent(in) :: nchi
      real(dp), intent(out) :: chi(nchi), gchi(nchi, 3)
      integer(int64) :: i
      integer :: x
      do concurrent(i=1:nchi)
         chi(i) = 0.0_dp
      end do
      do concurrent(i=1:nchi, x=1:3)
         gchi(i, x) = 0.0_dp
      end do
   end subroutine xc_zero_resident

   subroutine xc_zero_grad_only(nchi, chi)
      !! chi's padding only (an overflow chunk's own gchi is written in
      !! full by xc_collocate_body's padded columns too -- see
      !! xc_collocate_body: only chi needs a pre-zero before collocate for
      !! this cache's own setup pass, which never reads gchi's padding).
      integer(int64), intent(in) :: nchi
      real(dp), intent(out) :: chi(nchi)
      integer(int64) :: i
      do concurrent(i=1:nchi)
         chi(i) = 0.0_dp
      end do
   end subroutine xc_zero_grad_only

   subroutine xc_zero_zt(n, zt)
      !! zt's padding only, every apply call: unlike chi (resident, zeroed
      !! once at setup) zt is rebuilt from the trial densities every time.
      !! `zt` is the whole (nchi, nv) tile seen as one run of n = nchi*nv.
      integer(int64), intent(in) :: n
      real(dp), intent(out) :: zt(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         zt(i) = 0.0_dp
      end do
   end subroutine xc_zero_zt

   pure subroutine xc_fxc_setup_point_body(gg, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                           nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! coefp(gg, :) := grad rho(1:3), vsigma, v2rho2, v2rhosigma,
      !! v2sigma2 at the ground state, from xt = chi D (D the reference
      !! density) -- the "ground" half of trc_xc_fxc_rks's own
      !! xc_resp_point_body, split out so it runs once per cache instead
      !! of once per CG iteration.
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NCOEF)

      integer :: ib, nloc, ld, off, u, i
      real(dp) :: x, sigma, vsigma, v2rho2, v2rhosigma, v2sigma2, rho
      real(dp) :: grho(3)

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      grho = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         rho = rho + x*chi(i)
         grho(1) = grho(1) + 2.0_dp*x*gchi(i, 1)
         grho(2) = grho(2) + 2.0_dp*x*gchi(i, 2)
         grho(3) = grho(3) + 2.0_dp*x*gchi(i, 3)
      end do
      sigma = grho(1)**2 + grho(2)**2 + grho(3)**2
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vsigma, v2rho2, v2rhosigma, v2sigma2)
      coefp(gg, 1) = grho(1)
      coefp(gg, 2) = grho(2)
      coefp(gg, 3) = grho(3)
      coefp(gg, 4) = vsigma
      coefp(gg, 5) = v2rho2
      coefp(gg, 6) = v2rhosigma
      coefp(gg, XC_FXC_NCOEF) = v2sigma2
   end subroutine xc_fxc_setup_point_body

   subroutine xc_fxc_setup_points(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                  nk, kid, coef, nchi, chi, gchi, xt, coefp)
      integer, intent(in) :: np, p0, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NCOEF)
      integer :: g

      do concurrent(g=1:np)
         call xc_fxc_setup_point_body(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                      nk, kid, coef, nchi, chi, gchi, xt, coefp)
      end do
   end subroutine xc_fxc_setup_points

   subroutine xc_fxc_setup_listed(nq, q0, npts, nlist, plist, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                  nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! xc_fxc_setup_points over the points plist(q0 + 1 : q0 + nq) instead of
      !! a contiguous range: one launch for any set of batches, however their
      !! points are scattered in the grid's order.
      integer, intent(in) :: nq, q0, npts, nlist, nbatch, nk
      integer, intent(in) :: plist(nlist)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NCOEF)
      integer :: q

      do concurrent(q=1:nq)
         call xc_fxc_setup_point_body(plist(q0 + q), npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                      nk, kid, coef, nchi, chi, gchi, xt, coefp)
      end do
   end subroutine xc_fxc_setup_listed

   pure subroutine xc_fxc_setup_point_body_triplet(gg, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                                   nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! `xc_fxc_setup_point_body` for a trial spin polarisation m = D_a - D_b of the closed shell. With
      !! rho_a = rho_b = rho/2 the three sigmas are sigma/4, d rho_a = -d rho_b = m/2, d sigma_aa =
      !! -d sigma_bb = grad rho . grad m / 2 and d sigma_ab = 0, so the alpha potential's response has the
      !! singlet's form with
      !!     v2rho2     -> (f_a,a - f_a,b)/2
      !!     v2rhosigma -> (f_a,aa - f_a,bb)/4
      !!     v2sigma2   -> (f_aa,aa - f_aa,bb)/8
      !!     vsigma     -> (f_aa - f_ab/2)/2   (first derivatives in sigma)
      !! and `coefp` takes those in the singlet's columns.
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NCOEF)

      integer :: ib, nloc, ld, off, u, i
      real(dp) :: x, sigma, rho
      real(dp) :: xs(XC_NX), v(XC_NX), f(XC_NF)
      real(dp) :: grho(3)

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      grho = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         rho = rho + x*chi(i)
         grho(1) = grho(1) + 2.0_dp*x*gchi(i, 1)
         grho(2) = grho(2) + 2.0_dp*x*gchi(i, 2)
         grho(3) = grho(3) + 2.0_dp*x*gchi(i, 3)
      end do
      sigma = grho(1)**2 + grho(2)**2 + grho(3)**2
      ! x = (rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, tau_b); meta-GGAs are refused before this.
      xs(1:2) = 0.5_dp*rho
      xs(3:5) = 0.25_dp*sigma
      xs(6:7) = 0.0_dp
      call xc_eval_point_fxc_polar(nk, kid, coef, xs, v, f)
      coefp(gg, 1) = grho(1)
      coefp(gg, 2) = grho(2)
      coefp(gg, 3) = grho(3)
      coefp(gg, 4) = 0.5_dp*v(3) - 0.25_dp*v(4)
      coefp(gg, 5) = 0.5_dp*(f(1) - f(2))
      coefp(gg, 6) = 0.25_dp*(f(4) - f(6))
      coefp(gg, XC_FXC_NCOEF) = 0.125_dp*(f(14) - f(16))
   end subroutine xc_fxc_setup_point_body_triplet

   subroutine xc_fxc_setup_points_triplet(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                          nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! `xc_fxc_setup_points` with the triplet kernel.
      integer, intent(in) :: np, p0, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NCOEF)
      integer :: g

      do concurrent(g=1:np)
         call xc_fxc_setup_point_body_triplet(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                              nk, kid, coef, nchi, chi, gchi, xt, coefp)
      end do
   end subroutine xc_fxc_setup_points_triplet

   subroutine xc_fxc_setup_listed_triplet(nq, q0, npts, nlist, plist, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                          nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! `xc_fxc_setup_listed` with the triplet kernel.
      integer, intent(in) :: nq, q0, npts, nlist, nbatch, nk
      integer, intent(in) :: plist(nlist)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NCOEF)
      integer :: q

      do concurrent(q=1:nq)
         call xc_fxc_setup_point_body_triplet(plist(q0 + q), npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                              nk, kid, coef, nchi, chi, gchi, xt, coefp)
      end do
   end subroutine xc_fxc_setup_listed_triplet

   pure subroutine xc_fxc_setup_point_body_polar(gg, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                                 nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! `xc_fxc_setup_point_body` at an unrestricted reference, from xt(:, s) = chi D_s: the two density gradients
      !! and every spin block of the kernel (XC_FXC_NPOLAR's columns).
      !$acc routine seq
      integer, parameter :: NPACK = 6
      integer, intent(in) :: gg, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NPOLAR)

      integer :: ib, nloc, ld, off, u, i, s
      real(dp) :: x
      real(dp) :: rho(2), grho(3, 2), xs(XC_NX), v(XC_NX), f(XC_NF)

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      do s = 1, 2
         rho(s) = 0.0_dp
         grho(1, s) = 0.0_dp
         grho(2, s) = 0.0_dp
         grho(3, s) = 0.0_dp
         do u = 1, nloc
            i = off + (u - 1)*ld
            x = xt(i, s)
            rho(s) = rho(s) + x*chi(i)
            grho(1, s) = grho(1, s) + 2.0_dp*x*gchi(i, 1)
            grho(2, s) = grho(2, s) + 2.0_dp*x*gchi(i, 2)
            grho(3, s) = grho(3, s) + 2.0_dp*x*gchi(i, 3)
         end do
      end do
      ! x = (rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, tau_b); meta-GGAs are refused before this.
      xs(1:2) = rho
      xs(3) = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
      xs(4) = grho(1, 1)*grho(1, 2) + grho(2, 1)*grho(2, 2) + grho(3, 1)*grho(3, 2)
      xs(5) = grho(1, 2)**2 + grho(2, 2)**2 + grho(3, 2)**2
      xs(6:7) = 0.0_dp
      call xc_eval_point_fxc_polar(nk, kid, coef, xs, v, f)
      do i = 1, 3
         coefp(gg, i) = grho(i, 1)
         coefp(gg, 3 + i) = grho(i, 2)
         coefp(gg, 6 + i) = v(2 + i)
         coefp(gg, 9 + i) = f(i)
      end do
      do i = 1, NPACK
         coefp(gg, 12 + i) = f(3 + i)
         coefp(gg, 18 + i) = f(13 + i)
      end do
   end subroutine xc_fxc_setup_point_body_polar

   subroutine xc_fxc_setup_points_polar(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                        nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! `xc_fxc_setup_points` with every spin block of the kernel.
      integer, intent(in) :: np, p0, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NPOLAR)
      integer :: g

      do concurrent(g=1:np)
         call xc_fxc_setup_point_body_polar(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                            nk, kid, coef, nchi, chi, gchi, xt, coefp)
      end do
   end subroutine xc_fxc_setup_points_polar

   subroutine xc_fxc_setup_listed_polar(nq, q0, npts, nlist, plist, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                        nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! `xc_fxc_setup_listed` with every spin block of the kernel.
      integer, intent(in) :: nq, q0, npts, nlist, nbatch, nk
      integer, intent(in) :: plist(nlist)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NPOLAR)
      integer :: q

      do concurrent(q=1:nq)
         call xc_fxc_setup_point_body_polar(plist(q0 + q), npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                            nk, kid, coef, nchi, chi, gchi, xt, coefp)
      end do
   end subroutine xc_fxc_setup_listed_polar

   pure subroutine xc_fxc_apply_point_body_vb(gg, nv, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, nbatch, &
                                              nchi, chi, gchi, xt, coefp, zt)
      !! zt(:, 1:nv) at point gg from the trial densities' xt = chi D_k and the ground state's coefp
      !! (fxc_cache_setup) -- the "trial" half of trc_xc_fxc_rks's xc_resp_point_body, once per trial density k; the
      !! point's kernel coefficients are read once, one thread per point. Layout of `fxc_apply_core`: batch ib's block of xt and
      !! zt starts at c_off(ib) nv and holds (point, function, vector) with the point fastest, so the vector k of
      !! function u at this point is element (u - 1) npp + (k - 1) npp nlp of the block (one GEMM per batch serves
      !! every vector).
      !$acc routine seq
      integer, intent(in) :: gg, nv, npts, nbatch
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), nlp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi*nv)
      real(dp), intent(in) :: coefp(npts, XC_FXC_NCOEF)
      real(dp), intent(inout) :: zt(nchi*nv)

      integer :: ib, nloc, ld, off, u, k
      integer(int64) :: i, j, kstride, base
      real(dp) :: wg, xu, dsig_u, vsigma, v2rho2, v2rhosigma, v2sigma2, rho_u, zg_r
      real(dp) :: grho(3), grho_u(3), zv_r(3)

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      kstride = int(ld, int64)*nlp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      base = int(c_off(ib), int64)*nv + (gg - b_off(ib))
      wg = w(gg)
      grho(1) = coefp(gg, 1)
      grho(2) = coefp(gg, 2)
      grho(3) = coefp(gg, 3)
      vsigma = coefp(gg, 4)
      v2rho2 = coefp(gg, 5)
      v2rhosigma = coefp(gg, 6)
      v2sigma2 = coefp(gg, XC_FXC_NCOEF)
      do k = 1, nv
         rho_u = 0.0_dp
         grho_u = 0.0_dp
         do u = 1, nloc
            i = off + int(u - 1, int64)*ld
            j = base + int(u - 1, int64)*ld + int(k - 1, int64)*kstride + 1
            xu = xt(j)
            rho_u = rho_u + xu*chi(i)
            grho_u(1) = grho_u(1) + 2.0_dp*xu*gchi(i, 1)
            grho_u(2) = grho_u(2) + 2.0_dp*xu*gchi(i, 2)
            grho_u(3) = grho_u(3) + 2.0_dp*xu*gchi(i, 3)
         end do
         dsig_u = 2.0_dp*(grho(1)*grho_u(1) + grho(2)*grho_u(2) + grho(3)*grho_u(3))
         zg_r = wg*(v2rho2*rho_u + v2rhosigma*dsig_u)
         zv_r(1) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(1) + wg*2.0_dp*vsigma*grho_u(1)
         zv_r(2) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(2) + wg*2.0_dp*vsigma*grho_u(2)
         zv_r(3) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(3) + wg*2.0_dp*vsigma*grho_u(3)
         do u = 1, nloc
            i = off + int(u - 1, int64)*ld
            j = base + int(u - 1, int64)*ld + int(k - 1, int64)*kstride + 1
            zt(j) = 0.5_dp*zg_r*chi(i) + zv_r(1)*gchi(i, 1) + zv_r(2)*gchi(i, 2) + zv_r(3)*gchi(i, 3)
         end do
      end do
   end subroutine xc_fxc_apply_point_body_vb

   subroutine xc_fxc_apply_points_vb(np, nv, p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, nbatch, &
                                     nchi, chi, gchi, xt, coefp, zt)
      !! The points p0 .. p0 + np - 1 through `xc_fxc_apply_point_body_vb`: one launch for an overflow chunk.
      integer, intent(in) :: np, nv, p0, npts, nbatch
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), nlp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi*nv)
      real(dp), intent(in) :: coefp(npts, XC_FXC_NCOEF)
      real(dp), intent(inout) :: zt(nchi*nv)
      integer :: g

      do concurrent(g=1:np)
         call xc_fxc_apply_point_body_vb(p0 + g - 1, nv, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, nbatch, &
                                         nchi, chi, gchi, xt, coefp, zt)
      end do
   end subroutine xc_fxc_apply_points_vb

   subroutine xc_fxc_apply_listed_vb(nq, nv, q0, npts, nlist, plist, w, batch_of, b_off, b_aooff, c_off, npp, nlp, &
                                     nbatch, nchi, chi, gchi, xt, coefp, zt)
      !! The points plist(q0 + 1 : q0 + nq) through `xc_fxc_apply_point_body_vb`: one launch for a whole chunk of batches;
      !! each point writes only its own rows of zt.
      integer, intent(in) :: nq, nv, q0, npts, nlist, nbatch
      integer, intent(in) :: plist(nlist)
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), nlp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi*nv)
      real(dp), intent(in) :: coefp(npts, XC_FXC_NCOEF)
      real(dp), intent(inout) :: zt(nchi*nv)
      integer :: q

      do concurrent(q=1:nq)
         call xc_fxc_apply_point_body_vb(plist(q0 + q), nv, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, &
                                         nbatch, nchi, chi, gchi, xt, coefp, zt)
      end do
   end subroutine xc_fxc_apply_listed_vb

   pure subroutine xc_fxc_apply_point_body_polar(gg, nv, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, nbatch, &
                                                 nchi, chi, gchi, xt, coefp, zt)
      !! `xc_fxc_apply_point_body_vb` for an unrestricted reference: vectors 2 p - 1 and 2 p are the alpha and beta
      !! densities of trial p, and each spin's potential responds to both. With d sigma_aa = 2 grad rho_a . grad rho'_a,
      !! d sigma_ab = grad rho_a . grad rho'_b + grad rho_b . grad rho'_a and d sigma_bb likewise, the alpha potential's
      !! response is d v_a = sum of its row of the kernel and the vector
      !!     2 d f_aa grad rho_a + d f_ab grad rho_b + 2 f_aa grad rho'_a + f_ab grad rho'_b,
      !! f_aa, f_ab the derivatives in sigma; beta with the spins exchanged.
      !$acc routine seq
      integer, intent(in) :: gg, nv, npts, nbatch
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), nlp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi*nv)
      real(dp), intent(in) :: coefp(npts, XC_FXC_NPOLAR)
      real(dp), intent(inout) :: zt(nchi*nv)

      integer :: ib, nloc, ld, off, u, p, s, x
      integer(int64) :: i, j, kstride, base
      real(dp) :: xu, d_aa, d_ab, d_bb, f_aa, f_ab, f_bb
      real(dp) :: c(XC_FXC_NPOLAR), rho_u(2), grho_u(3, 2), zg(2), zv(3, 2)

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      kstride = int(ld, int64)*nlp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      base = int(c_off(ib), int64)*nv + (gg - b_off(ib))
      do x = 1, XC_FXC_NPOLAR
         c(x) = coefp(gg, x)
      end do
      do p = 1, nv/2
         do s = 1, 2
            rho_u(s) = 0.0_dp
            grho_u(1, s) = 0.0_dp
            grho_u(2, s) = 0.0_dp
            grho_u(3, s) = 0.0_dp
            do u = 1, nloc
               i = off + int(u - 1, int64)*ld
               j = base + int(u - 1, int64)*ld + int(2*p + s - 3, int64)*kstride + 1
               xu = xt(j)
               rho_u(s) = rho_u(s) + xu*chi(i)
               grho_u(1, s) = grho_u(1, s) + 2.0_dp*xu*gchi(i, 1)
               grho_u(2, s) = grho_u(2, s) + 2.0_dp*xu*gchi(i, 2)
               grho_u(3, s) = grho_u(3, s) + 2.0_dp*xu*gchi(i, 3)
            end do
         end do
         d_aa = 2.0_dp*(c(1)*grho_u(1, 1) + c(2)*grho_u(2, 1) + c(3)*grho_u(3, 1))
         d_ab = c(1)*grho_u(1, 2) + c(2)*grho_u(2, 2) + c(3)*grho_u(3, 2) + &
                c(4)*grho_u(1, 1) + c(5)*grho_u(2, 1) + c(6)*grho_u(3, 1)
         d_bb = 2.0_dp*(c(4)*grho_u(1, 2) + c(5)*grho_u(2, 2) + c(6)*grho_u(3, 2))
         zg(1) = w(gg)*(c(10)*rho_u(1) + c(11)*rho_u(2) + c(13)*d_aa + c(14)*d_ab + c(15)*d_bb)
         zg(2) = w(gg)*(c(11)*rho_u(1) + c(12)*rho_u(2) + c(16)*d_aa + c(17)*d_ab + c(18)*d_bb)
         f_aa = c(13)*rho_u(1) + c(16)*rho_u(2) + c(19)*d_aa + c(20)*d_ab + c(21)*d_bb
         f_ab = c(14)*rho_u(1) + c(17)*rho_u(2) + c(20)*d_aa + c(22)*d_ab + c(23)*d_bb
         f_bb = c(15)*rho_u(1) + c(18)*rho_u(2) + c(21)*d_aa + c(23)*d_ab + c(24)*d_bb
         do x = 1, 3
            zv(x, 1) = w(gg)*(2.0_dp*f_aa*c(x) + f_ab*c(3 + x) + 2.0_dp*c(7)*grho_u(x, 1) + c(8)*grho_u(x, 2))
            zv(x, 2) = w(gg)*(2.0_dp*f_bb*c(3 + x) + f_ab*c(x) + 2.0_dp*c(9)*grho_u(x, 2) + c(8)*grho_u(x, 1))
         end do
         do s = 1, 2
            do u = 1, nloc
               i = off + int(u - 1, int64)*ld
               j = base + int(u - 1, int64)*ld + int(2*p + s - 3, int64)*kstride + 1
               zt(j) = 0.5_dp*zg(s)*chi(i) + zv(1, s)*gchi(i, 1) + zv(2, s)*gchi(i, 2) + zv(3, s)*gchi(i, 3)
            end do
         end do
      end do
   end subroutine xc_fxc_apply_point_body_polar

   subroutine xc_fxc_apply_points_polar(np, nv, p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, nbatch, &
                                        nchi, chi, gchi, xt, coefp, zt)
      !! `xc_fxc_apply_points_vb` for alpha, beta pairs.
      integer, intent(in) :: np, nv, p0, npts, nbatch
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), nlp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi*nv)
      real(dp), intent(in) :: coefp(npts, XC_FXC_NPOLAR)
      real(dp), intent(inout) :: zt(nchi*nv)
      integer :: g

      do concurrent(g=1:np)
         call xc_fxc_apply_point_body_polar(p0 + g - 1, nv, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, nbatch, &
                                            nchi, chi, gchi, xt, coefp, zt)
      end do
   end subroutine xc_fxc_apply_points_polar

   subroutine xc_fxc_apply_listed_polar(nq, nv, q0, npts, nlist, plist, w, batch_of, b_off, b_aooff, c_off, npp, nlp, &
                                        nbatch, nchi, chi, gchi, xt, coefp, zt)
      !! `xc_fxc_apply_listed_vb` for alpha, beta pairs: one launch for a whole chunk of batches.
      integer, intent(in) :: nq, nv, q0, npts, nlist, nbatch
      integer, intent(in) :: plist(nlist)
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), nlp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi*nv)
      real(dp), intent(in) :: coefp(npts, XC_FXC_NPOLAR)
      real(dp), intent(inout) :: zt(nchi*nv)
      integer :: q

      do concurrent(q=1:nq)
         call xc_fxc_apply_point_body_polar(plist(q0 + q), nv, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, &
                                            nbatch, nchi, chi, gchi, xt, coefp, zt)
      end do
   end subroutine xc_fxc_apply_listed_polar

   subroutine xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, dloc)
      !! `xc_gather` for nv densities into the vector-inside layout of `fxc_apply_core`: batch kb's block starts at
      !! pb_off(kb) nv and holds (u, v, vector) with u fastest, padding written as zero. One thread per
      !! (batch, u, v), looping over the vectors.
      integer, intent(in) :: npairs, nb, nv, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nv)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(out) :: dloc(max(npairs, 1)*int(nv, int64))
      integer :: t

      do concurrent(t=1:npairs)
         call xc_gather_vb_body(TRC_DC_INDEX(t), nb, ord, pb_off, nv, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, &
                                npairs, dloc)
      end do
   end subroutine xc_gather_vb

   pure subroutine xc_gather_vb_body(t, nb, ord, pb_off, nv, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, npairs, dloc)
      !$acc routine seq
      integer, intent(in) :: t, nb, nv, nao, nbao, nbatch, npairs
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nv)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(inout) :: dloc(npairs*int(nv, int64))
      integer :: k, ib, tt, nloc, ld, u, v, s
      integer(int64) :: at

      call pair_batch(t, nb, pb_off, k, tt)
      ib = ord(k)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      at = int(pb_off(k), int64)*nv + tt + 1
      do s = 1, nv
         if (u > nloc .or. v > nloc) then
            dloc(at + int(s - 1, int64)*ld*ld) = 0.0_dp
         else
            dloc(at + int(s - 1, int64)*ld*ld) = dmat(b_ao(b_aooff(ib) + u - 1), b_ao(b_aooff(ib) + v - 1), s)
         end if
      end do
   end subroutine xc_gather_vb_body

   subroutine xc_resp_scatter_vb(npairs, nb, nv, v0, nvec, ord, pb_off, nao, vxc, b_aooff, nbao, b_ao, nlp, &
                                 nbatch, vloc)
      !! `xc_resp_scatter_many` over the vector-inside layout (`xc_gather_vb`): vxc(u, v, v0 + k - 1) += vloc(u, v, k) +
      !! vloc(v, u, k) for each of the nv pair tiles.
      integer, intent(in) :: npairs, nb, nv, v0, nvec, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(inout) :: vxc(nao, nao, nvec)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(max(npairs, 1)*int(nv, int64))
      integer(int64) :: tk
      integer :: t, k, au, av
      real(dp) :: acc_a

      if (npairs < 1) return
#ifdef TRC_DEVICE
      do concurrent(tk=1:int(npairs, int64)*nv) local(t, k, au, av, acc_a)
         t = int(mod(tk - 1_int64, int(npairs, int64))) + 1
         k = int((tk - 1_int64)/npairs) + 1
         call xc_resp_scatter_vb_body(TRC_DC_INDEX(t), TRC_DC_INDEX(k), nb, ord, pb_off, b_aooff, nbao, b_ao, &
                                      nlp, nbatch, npairs, nv, vloc, au, av, acc_a)
         if (au > 0) then
            !$acc atomic update
            vxc(au, av, v0 + k - 1) = vxc(au, av, v0 + k - 1) + acc_a
         end if
      end do
#else
      do tk = 1, int(npairs, int64)*nv
         t = int(mod(tk - 1_int64, int(npairs, int64))) + 1
         k = int((tk - 1_int64)/npairs) + 1
         call xc_resp_scatter_vb_body(t, k, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, nv, &
                                      vloc, au, av, acc_a)
         if (au > 0) vxc(au, av, v0 + k - 1) = vxc(au, av, v0 + k - 1) + acc_a
      end do
#endif
   end subroutine xc_resp_scatter_vb

   pure subroutine xc_resp_scatter_vb_body(t, k, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, nv, &
                                           vloc, au, av, acc_a)
      !$acc routine seq
      integer, intent(in) :: t, k, nb, nbao, nbatch, npairs, nv
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(npairs*int(nv, int64))
      integer, intent(out) :: au, av
      real(dp), intent(out) :: acc_a
      integer :: kb, ib, tt, nloc, ld, u, v
      integer(int64) :: at, tvu

      call pair_batch(t, nb, pb_off, kb, tt)
      ib = ord(kb)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      acc_a = 0.0_dp
      au = 0
      av = 0
      if (u > nloc .or. v > nloc) return
      at = int(pb_off(kb), int64)*nv + int(k - 1, int64)*ld*ld
      tvu = at + (u - 1)*ld + v
      acc_a = vloc(at + tt + 1) + vloc(tvu)
      au = b_ao(b_aooff(ib) + u - 1)
      av = b_ao(b_aooff(ib) + v - 1)
   end subroutine xc_resp_scatter_vb_body

   subroutine xc_symmetrize(nao, nvec, v0, nv, dmats, nd, d0, dsym)
      !! dsym(:, :, d0 + k - 1) := (D + D^T)/2 of dmats(:, :, v0 + k - 1), k = 1..nv.
      !! One thread per output element; for an exactly symmetric D the two
      !! halves are the same double, so the result is D bit for bit.
      integer, intent(in) :: nao, nvec, v0, nv, nd, d0
      real(dp), intent(in) :: dmats(nao, nao, nvec)
      real(dp), intent(inout) :: dsym(nao, nao, nd)
      integer(int64) :: t, nn
      integer :: i, j, k

      nn = int(nao, int64)*int(nao, int64)
      do concurrent(t=1:nn*int(nv, int64)) local(i, j, k)
         k = int((t - 1_int64)/nn) + 1
         j = int(mod(t - 1_int64, nn))/nao + 1
         i = mod(int(mod(t - 1_int64, nn)), nao) + 1
         dsym(i, j, d0 + k - 1) = 0.5_dp*(dmats(i, j, v0 + k - 1) + dmats(j, i, v0 + k - 1))
      end do
   end subroutine xc_symmetrize

   subroutine xc_resp_scatter_many(npairs, nb, nv, v0, nvec, ord, pb_off, nao, vxc, b_aooff, nbao, b_ao, nlp, &
                                   nbatch, vloc)
      !! xc_resp_scatter's twin for nv densities at once: vxc(u, v, v0 + k - 1)
      !! += vloc(u, v, k) + vloc(v, u, k) for each of the nv pair tiles.
      integer, intent(in) :: npairs, nb, nv, v0, nvec, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(inout) :: vxc(nao, nao, nvec)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(max(npairs, 1), nv)
      integer(int64) :: tk
      integer :: t, k, au, av
      real(dp) :: acc_a

      if (npairs < 1) return
#ifdef TRC_DEVICE
      do concurrent(tk=1:int(npairs, int64)*nv) local(t, k, au, av, acc_a)
         t = int(mod(tk - 1_int64, int(npairs, int64))) + 1
         k = int((tk - 1_int64)/npairs) + 1
         call xc_resp_scatter_many_body(TRC_DC_INDEX(t), TRC_DC_INDEX(k), nb, ord, pb_off, b_aooff, nbao, b_ao, &
                                        nlp, nbatch, npairs, nv, vloc, au, av, acc_a)
         if (au > 0) then
            !$acc atomic update
            vxc(au, av, v0 + k - 1) = vxc(au, av, v0 + k - 1) + acc_a
         end if
      end do
#else
      do tk = 1, int(npairs, int64)*nv
         t = int(mod(tk - 1_int64, int(npairs, int64))) + 1
         k = int((tk - 1_int64)/npairs) + 1
         call xc_resp_scatter_many_body(t, k, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, nv, &
                                        vloc, au, av, acc_a)
         if (au > 0) vxc(au, av, v0 + k - 1) = vxc(au, av, v0 + k - 1) + acc_a
      end do
#endif
   end subroutine xc_resp_scatter_many

   pure subroutine xc_resp_scatter_many_body(t, k, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, nv, &
                                             vloc, au, av, acc_a)
      !$acc routine seq
      integer, intent(in) :: t, k, nb, nbao, nbatch, npairs, nv
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(npairs, nv)
      integer, intent(out) :: au, av
      real(dp), intent(out) :: acc_a
      integer :: kb, ib, tt, nloc, ld, u, v, tvu

      call pair_batch(t, nb, pb_off, kb, tt)
      ib = ord(kb)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      acc_a = 0.0_dp
      au = 0
      av = 0
      if (u > nloc .or. v > nloc) return
      tvu = pb_off(kb) + (u - 1)*ld + v
      acc_a = vloc(t, k) + vloc(tvu, k)
      au = b_ao(b_aooff(ib) + u - 1)
      av = b_ao(b_aooff(ib) + v - 1)
   end subroutine xc_resp_scatter_many_body

   pure function trc_xc_response_refuse_reason(func, caller) result(msg)
      !! Why a response built on the functional's second or third
      !! derivatives (trc_cpks, trc_xc_kxc_rks_apply) cannot run `func`, or
      !! an empty string if it can: an unavailable functional, a
      !! range-separated hybrid, a meta-GGA or VV10. `caller` prefixes the
      !! message.
      type(trc_xc_functional_t), intent(in) :: func
      character(len=*), intent(in) :: caller
      character(len=256) :: msg
      msg = ""
      if (len_trim(func%missing) > 0) then
         msg = caller//": functional '"//trim(func%name)//"' is not available: "//trim(func%missing)
      else if (func%omega /= 0.0_dp .or. func%exx_lr /= 0.0_dp) then
         msg = caller//": range-separated hybrids are refused -- the response needs a second, " &
               //"short-range-screened exchange term ('"//trim(func%name)//"') that is not built"
      else if (func%family == XC_FAMILY_MGGA) then
         msg = caller//": meta-GGA ('"//trim(func%name)//"') has no response term here -- " &
               //"its higher derivatives (tau included) are not translated"
      else if (func%nlc_b /= 0.0_dp .or. func%nlc_c /= 0.0_dp) then
         msg = caller//": VV10 nonlocal correlation ('"//trim(func%name)//"') has no response " &
               //"term here -- its higher derivatives are not implemented"
      end if
   end function trc_xc_response_refuse_reason

   pure function trc_xc_kxc_refuse_reason(func) result(msg)
      !! trc_xc_response_refuse_reason for trc_xc_kxc_rks_apply.
      type(trc_xc_functional_t), intent(in) :: func
      character(len=256) :: msg
      msg = trc_xc_response_refuse_reason(func, "trc_xc_kxc")
   end function trc_xc_kxc_refuse_reason

   recursive subroutine trc_xc_kxc_rks_apply(b, xg, func, dmats, v_kxc, err, budget, la)
      !! The third functional derivative of E_xc contracted with two densities, restricted LDA/GGA, for `nvec` pairs:
      !! v_kxc(:,:,k)_uv = d/dt f_xc[D + t B_k](A_k)_uv at t = 0, so Tr(C v_kxc(:,:,k)) = E_xc'''[A_k, B_k, C]. This is the
      !! g_xc term of the TDDFT gradient's right-hand side (Furche and Ahlrichs 2002), with A_k, B_k the (X+Y) AO densities
      !! of root k.
      !!
      !! ExchCXX has no third derivatives, so the derivative along B is a central difference, point by point, of the
      !! analytic response of trc_xc_fxc_rks. Its per-point formula is repeated in xc_kxc_zterms, not shared, so the fxc
      !! results stay bit for bit. The step t per point makes the largest relative change of rho or |grad rho| equal
      !! XC_KXC_STEP (its comment has the measured error). A point with rho at or under XC_KXC_RHO_MIN contributes zero.
      !! There is no per-point screen at XC_RHO_TOL, as in trc_xc_fxc_rks: a 1e-12 cut moved the B3LYP deviation from
      !! pyscf by 1.5e-9 relative. No batch-level screen either.
      !!
      !! `dmats(:, :, 1:2*nvec+1)` packs ground-state D (slice 1), A_k (slices 2..nvec+1) and B_k (slices nvec+2..2*nvec+1),
      !! with nvec = size(v_kxc, 3). Each is symmetrised on entry. Any other depth is refused in `err`. `budget` caps the chunk.
      !! The ground-state gather and collocation are redone per call: trc_xc_fxc_cache_t holds f_xc at the ground density,
      !! but the difference needs it at rho +- t rho_B, and the cache keeps no rho. `err` non-empty means `v_kxc` is left zero.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmats(:, :, :)
      real(dp), intent(out) :: v_kxc(:, :, :)
      type(error_t), intent(out) :: err
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer :: nao, ns, nvec
      integer(int64) :: need, nchi, cap
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, nb, k0, k1, cnt, mp, ml, s, kv
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:)
      integer :: nwork
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), zt(:, :), dloc(:, :), vloc(:, :), dpack(:, :, :)
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)
      character(len=256) :: why

      v_kxc = 0.0_dp
      why = trc_xc_kxc_refuse_reason(func)
      if (len_trim(why) > 0) then
         call err%set(ERROR_VALIDATION, trim(why))
         return
      end if
      nao = b%nao
      nvec = size(v_kxc, 3)
      if (size(v_kxc, 1) /= nao .or. size(v_kxc, 2) /= nao .or. size(dmats, 1) /= nao .or. size(dmats, 2) /= nao &
          .or. size(dmats, 3) /= 1 + 2*nvec) then
         call err%set(ERROR_VALIDATION, "trc_xc_kxc_rks_apply: dmats must be (nao, nao, 1 + 2 nvec) and v_kxc (nao, nao, nvec)")
         return
      end if
      kid = func%kid
      coef = func%coef
      if (xg%npts == 0 .or. nvec < 1) return
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_kxc_rks_apply(b, xg, func, dmats, v_kxc, err, budget, la_local)
            call la_local%release()
         end block
         return
      end if
      ns = 1 + 2*nvec
      cap = XC_BUDGET
      if (present(budget)) then
         if (budget > 0) cap = budget
      end if
      ! trc_xc_fxc_rks sizes its chunk for 7 tiles (chi, three gradients,
      ! two X, one Z); this holds 4 + ns + nvec.
      cap = max((cap*7_int64)/int(4 + ns + nvec, int64), 1_int64)

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch))
      allocate (dpack(nao, nao, ns))

      !$acc data copyin(dmats, kid, coef) copy(v_kxc) create(npp, nlp, dpack)
      !$acc update device(v_kxc)
      ! Slot 1 = sym(D), 2..nvec+1 = sym(A_k), nvec+2..2 nvec+1 = sym(B_k).
      call xc_symmetrize(nao, ns, 1, ns, dmats, ns, 1, dpack)
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc update device(npp, nlp)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k0 = 1, nb
            ord(k0) = b0 + k0 - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k0 = 1, nb
            ib = ord(k0)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k0 + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k0 + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, ns), zt(nchi, nvec))
         allocate (dloc(max(npairs, 1), ns), vloc(max(npairs, 1), nvec))
         !$acc enter data create(chi, gchi, xt, zt, dloc, vloc) copyin(c_off, pr_off, ord, pb_off, wk_off)

         call xc_zero(nchi, nvec, chi, zt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, ns, nao, dpack, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, ns
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_kxc_points(np, p0, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, &
                            xg%nbatch, func%nk, kid, coef, nvec, nchi, chi, gchi, xt, zt)

         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(ml, ml, mp, cnt, transa="T")
               do kv = 1, nvec
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), zt(c_off(ib) + 1, kv), vloc(pr_off(ib) + 1, kv))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_resp_scatter_many(npairs, nb, nvec, 1, nvec, ord, pb_off, nao, v_kxc, xg%b_aooff, size(xg%b_ao), &
                                   xg%b_ao, nlp, xg%nbatch, vloc)

         !$acc exit data delete(chi, gchi, xt, zt, dloc, vloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, zt, dloc, vloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc end data
   end subroutine trc_xc_kxc_rks_apply

   subroutine xc_kxc_points(np, p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                            nk, kid, coef, nvec, nchi, chi, gchi, xt, zt)
      !! One thread per point: xc_kxc_point_body.
      integer, intent(in) :: np, p0, npts, nbatch, nk, nvec
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1 + 2*nvec)
      real(dp), intent(inout) :: zt(nchi, nvec)
      integer :: g

      do concurrent(g=1:np)
         call xc_kxc_point_body(p0 + g - 1, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                nk, kid, coef, nvec, nchi, chi, gchi, xt, zt)
      end do
   end subroutine xc_kxc_points

   pure subroutine xc_kxc_zterms(nk, kid, coef, rho, grho, rho_u, grho_u, zg, zv)
      !! trc_xc_fxc_rks's per-point response, unweighted: the trial density
      !! (rho_u, grho_u) through f_xc at (rho, grho). Tr(C V) = sum_g w
      !! (zg rho_C + zv . grad rho_C), the formula in xc_resp_point_body.
      !$acc routine seq
      integer, intent(in) :: nk
      integer, intent(in) :: kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      real(dp), intent(in) :: rho, rho_u
      real(dp), intent(in) :: grho(3), grho_u(3)
      real(dp), intent(out) :: zg
      real(dp), intent(out) :: zv(3)
      real(dp) :: sigma, dsig_u, vsigma, v2rho2, v2rhosigma, v2sigma2, fac

      sigma = grho(1)**2 + grho(2)**2 + grho(3)**2
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vsigma, v2rho2, v2rhosigma, v2sigma2)
      dsig_u = 2.0_dp*(grho(1)*grho_u(1) + grho(2)*grho_u(2) + grho(3)*grho_u(3))
      zg = v2rho2*rho_u + v2rhosigma*dsig_u
      fac = 2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)
      zv(1) = fac*grho(1) + 2.0_dp*vsigma*grho_u(1)
      zv(2) = fac*grho(2) + 2.0_dp*vsigma*grho_u(2)
      zv(3) = fac*grho(3) + 2.0_dp*vsigma*grho_u(3)
   end subroutine xc_kxc_zterms

   pure subroutine xc_kxc_point_body(gg, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                     nk, kid, coef, nvec, nchi, chi, gchi, xt, zt)
      !! Point gg of trc_xc_kxc_rks_apply: the ground state's rho, grad rho
      !! from slot 1 of X, then for each pair k the central difference of
      !! xc_kxc_zterms along (rho_B, grad rho_B) with (rho_A, grad rho_A)
      !! fixed, written as the response tile zt(:, k) (same layout and the
      !! 0.5 on the rho part as xc_resp_point_body).
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk, nvec
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1 + 2*nvec)
      real(dp), intent(inout) :: zt(nchi, nvec)

      integer :: ib, nloc, ld, off, u, i, k
      real(dp) :: wg, x, xa, xb, sigma, rho, rho_a, rho_b, rel, t, gscale, zg_p, zg_m, dzg
      real(dp) :: grho(3), grho_a(3), grho_b(3), gp(3), gm(3), zv_p(3), zv_m(3), dzv(3)
      logical :: live

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      wg = w(gg)
      rho = 0.0_dp
      grho = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         rho = rho + x*chi(i)
         grho(1) = grho(1) + 2.0_dp*x*gchi(i, 1)
         grho(2) = grho(2) + 2.0_dp*x*gchi(i, 2)
         grho(3) = grho(3) + 2.0_dp*x*gchi(i, 3)
      end do
      sigma = grho(1)**2 + grho(2)**2 + grho(3)**2
      live = rho > XC_KXC_RHO_MIN
      gscale = sqrt(sigma)
      if (live) gscale = gscale + rho**(4.0_dp/3.0_dp)

      do k = 1, nvec
         rho_a = 0.0_dp
         rho_b = 0.0_dp
         grho_a = 0.0_dp
         grho_b = 0.0_dp
         do u = 1, nloc
            i = off + (u - 1)*ld
            xa = xt(i, 1 + k)
            xb = xt(i, 1 + nvec + k)
            rho_a = rho_a + xa*chi(i)
            rho_b = rho_b + xb*chi(i)
            grho_a(1) = grho_a(1) + 2.0_dp*xa*gchi(i, 1)
            grho_a(2) = grho_a(2) + 2.0_dp*xa*gchi(i, 2)
            grho_a(3) = grho_a(3) + 2.0_dp*xa*gchi(i, 3)
            grho_b(1) = grho_b(1) + 2.0_dp*xb*gchi(i, 1)
            grho_b(2) = grho_b(2) + 2.0_dp*xb*gchi(i, 2)
            grho_b(3) = grho_b(3) + 2.0_dp*xb*gchi(i, 3)
         end do
         dzg = 0.0_dp
         dzv = 0.0_dp
         if (live) then
            ! The step is relative to the local density and gradient (so the
            ! perturbed rho stays positive and sigma changes by a bounded
            ! fraction), not to B's absolute size.
            rel = max(abs(rho_b)/rho, sqrt(grho_b(1)**2 + grho_b(2)**2 + grho_b(3)**2)/gscale)
            if (rel > 0.0_dp) then
               t = min(XC_KXC_STEP/rel, XC_KXC_TMAX)
               gp = grho + t*grho_b
               gm = grho - t*grho_b
               call xc_kxc_zterms(nk, kid, coef, rho + t*rho_b, gp, rho_a, grho_a, zg_p, zv_p)
               call xc_kxc_zterms(nk, kid, coef, rho - t*rho_b, gm, rho_a, grho_a, zg_m, zv_m)
               dzg = (zg_p - zg_m)/(2.0_dp*t)
               dzv = (zv_p - zv_m)/(2.0_dp*t)
            end if
         end if
         do u = 1, nloc
            i = off + (u - 1)*ld
            zt(i, k) = wg*(0.5_dp*dzg*chi(i) + dzv(1)*gchi(i, 1) + dzv(2)*gchi(i, 2) + dzv(3)*gchi(i, 3))
         end do
      end do
   end subroutine xc_kxc_point_body

   recursive subroutine trc_xc_kernel_points_rks(b, xg, func, dmat, pmat, active, pts, la)
      !! trc_xc_kernel_points_t at every point of `xg` for the reference density `dmat` and a second, symmetric density
      !! `pmat` (a relaxed correlation density: indefinite, traceless), restricted. The front half is trc_xc_fxc_rks's
      !! (collocate, gather both densities, X = chi D and chi P by batched GEMM), then one thread per point evaluates the
      !! first (xc_eval_point) and second (xc_eval_point_fxc) derivatives at D. Batches with active(ib) == 0 are left zero,
      !! so the points that never carried V_xc[D] carry nothing here either. Both densities are host arrays; `b` and `xg`
      !! are on the device; `pts` is allocated and mapped here.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao), pmat(b%nao, b%nao)
      integer, intent(in) :: active(xg%nbatch)
      type(trc_xc_kernel_points_t), intent(inout) :: pts
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer(int64) :: need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, k, nb, k0, k1, cnt, mp, ml, nwork, s
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:), act(:)
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), dloc(:, :), dpack(:, :, :)
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_kernel_points_rks(b, xg, func, dmat, pmat, active, pts, la_local)
            call la_local%release()
         end block
         return
      end if
      call pts%release()
      pts%npts = xg%npts
      allocate (pts%coef_d(max(xg%npts, 1)), pts%vec_d(3, max(xg%npts, 1)), pts%vrho(max(xg%npts, 1)), &
                pts%vsigma(max(xg%npts, 1)), pts%grho(3, max(xg%npts, 1)), pts%energy(max(xg%npts, 1)))
      pts%coef_d = 0.0_dp
      pts%vec_d = 0.0_dp
      pts%vrho = 0.0_dp
      pts%vsigma = 0.0_dp
      pts%grho = 0.0_dp
      pts%energy = 0.0_dp
      !$acc enter data copyin(pts%coef_d, pts%vec_d, pts%vrho, pts%vsigma, pts%grho, pts%energy)
      if (xg%npts == 0) return
      kid = func%kid
      coef = func%coef

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch), act(xg%nbatch), dpack(b%nao, b%nao, 2))
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         act(ib) = active(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc enter data copyin(dmat, pmat, npp, nlp, act, kid, coef) create(dpack)
      call xc_pack2(b%nao, dmat, pmat, dpack)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > XC_BUDGET .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = b0 + k - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, 2), dloc(max(npairs, 1), 2))
         !$acc enter data create(chi, gchi, xt, dloc) copyin(c_off, pr_off, ord, pb_off, wk_off)
         ! Padding must be zero, as in xc_drive: it feeds the GEMM.
         call xc_zero(nchi, 1, chi, xt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, 2, b%nao, dpack, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, 2
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_kernel_points(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, act, xg%nbatch, &
                               func%nk, kid, coef, nchi, chi, gchi, xt, pts%coef_d, pts%vec_d, pts%vrho, &
                               pts%vsigma, pts%grho, pts%energy)

         !$acc exit data delete(chi, gchi, xt, dloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc exit data delete(dmat, pmat, npp, nlp, act, kid, coef, dpack)
   end subroutine trc_xc_kernel_points_rks

   subroutine xc_kernel_points_release(this)
      class(trc_xc_kernel_points_t), intent(inout) :: this
      if (allocated(this%coef_d)) then
         !$acc exit data delete(this%coef_d, this%vec_d, this%vrho, this%vsigma, this%grho, this%energy)
         deallocate (this%coef_d, this%vec_d, this%vrho, this%vsigma, this%grho, this%energy)
      end if
      this%npts = 0
   end subroutine xc_kernel_points_release

   subroutine xc_kernel_points(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, kid, &
                               coef, nchi, chi, gchi, xt, coef_d, vec_d, vrho, vsigma, grho, energy)
      !!
      !! The point kernel of trc_xc_kernel_points_rks: one thread per point of
      !! the chunk, reading its row of chi D (xt slot 1) and chi P (slot 2).
      !!
      integer, intent(in) :: np, p0, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: coef_d(npts), vec_d(3, npts), vrho(npts), vsigma(npts), grho(3, npts), &
                                 energy(npts)
      integer :: g

      do concurrent(g=1:np)
         call xc_kernel_point_body(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, &
                                   kid, coef, nchi, chi, gchi, xt, coef_d, vec_d, vrho, vsigma, grho, energy)
      end do
   end subroutine xc_kernel_points

   pure subroutine xc_kernel_point_body(gg, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, kid, &
                                        coef, nchi, chi, gchi, xt, coef_d, vec_d, vrho, vsigma, grho, energy)
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: coef_d(npts), vec_d(3, npts), vrho(npts), vsigma(npts), grho(3, npts), &
                                 energy(npts)
      integer :: ib, nloc, ld, off, u, i, k
      real(dp) :: x, xp, rho, rho_p, sigma, gdotp, eps, vr, vs, vs2, frr, frs, fss
      real(dp) :: gr(3), gp(3)

      ib = batch_of(gg)
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      rho_p = 0.0_dp
      gr = 0.0_dp
      gp = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         xp = xt(i, 2)
         rho = rho + x*chi(i)
         rho_p = rho_p + xp*chi(i)
         do k = 1, 3
            gr(k) = gr(k) + 2.0_dp*x*gchi(i, k)
            gp(k) = gp(k) + 2.0_dp*xp*gchi(i, k)
         end do
      end do
      sigma = gr(1)**2 + gr(2)**2 + gr(3)**2
      gdotp = gr(1)*gp(1) + gr(2)*gp(2) + gr(3)*gp(3)
      call xc_eval_point(nk, kid, coef, rho, sigma, eps, vr, vs)
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vs2, frr, frs, fss)
      coef_d(gg) = frr*rho_p + 2.0_dp*frs*gdotp
      do k = 1, 3
         vec_d(k, gg) = 2.0_dp*frs*rho_p*gr(k) + 4.0_dp*fss*gdotp*gr(k) + 2.0_dp*vs*gp(k)
         grho(k, gg) = gr(k)
      end do
      vrho(gg) = vr
      vsigma(gg) = vs
      energy(gg) = vr*rho_p + 2.0_dp*vs*gdotp
   end subroutine xc_kernel_point_body

   subroutine xc_grad_coef_release(this)
      class(trc_xc_grad_coef_t), intent(inout) :: this
      if (allocated(this%cf)) then
         !$acc exit data delete(this%cf, this%energy)
         deallocate (this%cf, this%energy)
      end if
      this%npts = 0
      this%ncol = 0
   end subroutine xc_grad_coef_release

   recursive subroutine trc_xc_grad_coef_rks(b, xg, func, dpack, pts, la)
      !! trc_xc_grad_coef_t at every point of `xg`, restricted LDA/GGA, for the reference density and columns, each a
      !! relaxed density P_I and a transition density T_I. `dpack` (nao, nao, 1 + 2 ncol) holds the symmetric slices D,
      !! P_1..P_ncol, T_1..T_ncol, already on the device (the caller symmetrises). One grid sweep serves all columns:
      !! collocate once, X = chi D_s per slot, then one thread per point writes every column's channels.
      !!
      !! With f the functional at D, rho_T and sigma' = 2 grad rho . grad rho_T, the channels of column I are:
      !!   P : a = v_rho,  b = 2 v_sigma grad rho
      !!   T : (a, b) = trc_xc_kxc_rks_apply's xc_kxc_zterms at (rho_T, grad rho_T), i.e. the
      !!       derivative of 1/2 E''[T,T] with respect to the density T
      !!   D : f_rr rho_P + 2 f_rs grad rho . grad rho_P, and 2 f_rs rho_P grad rho + 4 f_ss (grad rho . grad rho_P) grad rho
      !!       + 2 v_sigma grad rho_P, PLUS the derivative of Psi = 1/2 (rho_T zg + grad rho_T . zv) with respect to rho
      !!       and to each component of grad rho. That is a central difference of Psi, with the step rule of
      !!       trc_xc_kxc_rks_apply. Psi is skipped where rho_T and grad rho_T vanish, and where rho <= XC_KXC_RHO_MIN.
      !! The column's energy is v_rho rho_P + 2 v_sigma grad rho . grad rho_P + Psi.
      !! Scratch per chunk of batches: chi, grad chi (4 tiles), 1 + 2 ncol X tiles and as many pair tiles, each <= `tcap` doubles.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dpack(:, :, :)
      !! ncol = (size(dpack, 3) - 1)/2 columns.
      type(trc_xc_grad_coef_t), intent(inout) :: pts
      !! In: `active`, `tcap` and `no_kxc` (this type's comments). Out: `cf`
      !! and `energy`, device-resident, released by `pts%release()`.
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer(int64) :: need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, k, nb, k0, k1, cnt, mp, ml, nwork, s, ns
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:), act(:)
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), dloc(:, :)
      logical :: kxc
      integer :: ncol
      integer(int64) :: tcap
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_grad_coef_rks(b, xg, func, dpack, pts, la_local)
            call la_local%release()
         end block
         return
      end if
      ncol = (size(dpack, 3) - 1)/2
      tcap = pts%tcap
      call pts%release()
      pts%npts = xg%npts
      pts%ncol = ncol
      allocate (pts%cf(4, max(xg%npts, 1), 3*ncol), pts%energy(max(xg%npts, 1), ncol))
      pts%cf = 0.0_dp
      pts%energy = 0.0_dp
      !$acc enter data copyin(pts%cf, pts%energy)
      if (xg%npts == 0) return
      kid = func%kid
      coef = func%coef
      ns = 1 + 2*ncol
      kxc = .not. pts%no_kxc

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch), act(xg%nbatch))
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         act(ib) = 0
         if (npb > 0 .and. nloc > 0) act(ib) = pts%active(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc*act(ib) + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc enter data copyin(npp, nlp, act, kid, coef)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > tcap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = b0 + k - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))*act(ib)
            wk_off(k + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, ns), dloc(max(npairs, 1), ns))
         !$acc enter data create(chi, gchi, xt, dloc) copyin(c_off, pr_off, ord, pb_off, wk_off)
         ! Padding must be zero, as in xc_drive: it feeds the GEMM.
         call xc_zero(nchi, 1, chi, xt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, ns, b%nao, dpack, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, ns
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_grad_coef_points(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, act, xg%nbatch, &
                                  func%nk, kid, coef, ncol, kxc, nchi, chi, gchi, xt, pts%cf, pts%energy)

         !$acc exit data delete(chi, gchi, xt, dloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc exit data delete(npp, nlp, act, kid, coef)
   end subroutine trc_xc_grad_coef_rks

   subroutine xc_grad_coef_points(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, kid, coef, &
                                  ncol, kxc, nchi, chi, gchi, xt, cf, energy)
      !! One thread per point of the chunk: xc_grad_coef_point_body.
      integer, intent(in) :: np, p0, npts, nbatch, nk, ncol
      logical, intent(in) :: kxc
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1 + 2*ncol)
      real(dp), intent(inout) :: cf(4, npts, 3*ncol), energy(npts, ncol)
      integer :: g

      do concurrent(g=1:np)
         call xc_grad_coef_point_body(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, &
                                      kid, coef, ncol, kxc, nchi, chi, gchi, xt, cf, energy)
      end do
   end subroutine xc_grad_coef_points

   pure subroutine xc_psi(nk, kid, coef, rho, grho, rho_t, grho_t, psi)
      !! Psi = 1/2 (rho_T zg + grad rho_T . zv): the integrand of 1/2 E''[T, T]
      !! at (rho, grad rho), from xc_kxc_zterms (so Tr(T f_xc[T]) = 2 sum w Psi).
      !$acc routine seq
      integer, intent(in) :: nk
      integer, intent(in) :: kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      real(dp), intent(in) :: rho, rho_t
      real(dp), intent(in) :: grho(3), grho_t(3)
      real(dp), intent(out) :: psi
      real(dp) :: zg
      real(dp) :: zv(3)

      call xc_kxc_zterms(nk, kid, coef, rho, grho, rho_t, grho_t, zg, zv)
      psi = 0.5_dp*(rho_t*zg + grho_t(1)*zv(1) + grho_t(2)*zv(2) + grho_t(3)*zv(3))
   end subroutine xc_psi

   pure subroutine xc_grad_coef_point_body(gg, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, kid, &
                                           coef, ncol, kxc, nchi, chi, gchi, xt, cf, energy)
      !! Point gg of trc_xc_grad_coef_rks (its header has the channels).
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk, ncol
      logical, intent(in) :: kxc
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1 + 2*ncol)
      real(dp), intent(inout) :: cf(4, npts, 3*ncol), energy(npts, ncol)

      integer :: ib, nloc, ld, off, u, i, k, m, cd
      real(dp) :: x, xp, xq, rho, rho_p, rho_t, sigma, gdotp, eps, vr, vs, vs2, frr, frs, fss
      real(dp) :: zg, psi, psi_p, psi_m, gscale, h, hg, da, en, tnorm
      real(dp) :: zv(3)
      real(dp) :: gr(3), gp(3), gtv(3), gs(3), db(3)
      logical :: live

      ib = batch_of(gg)
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      gr = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         rho = rho + x*chi(i)
         gr(1) = gr(1) + 2.0_dp*x*gchi(i, 1)
         gr(2) = gr(2) + 2.0_dp*x*gchi(i, 2)
         gr(3) = gr(3) + 2.0_dp*x*gchi(i, 3)
      end do
      sigma = gr(1)**2 + gr(2)**2 + gr(3)**2
      call xc_eval_point(nk, kid, coef, rho, sigma, eps, vr, vs)
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vs2, frr, frs, fss)
      live = rho > XC_KXC_RHO_MIN
      gscale = sqrt(sigma)
      if (live) gscale = gscale + rho**(4.0_dp/3.0_dp)

      do k = 1, ncol
         rho_p = 0.0_dp
         rho_t = 0.0_dp
         gp = 0.0_dp
         gtv = 0.0_dp
         do u = 1, nloc
            i = off + (u - 1)*ld
            xp = xt(i, 1 + k)
            xq = xt(i, 1 + ncol + k)
            rho_p = rho_p + xp*chi(i)
            rho_t = rho_t + xq*chi(i)
            do m = 1, 3
               gp(m) = gp(m) + 2.0_dp*xp*gchi(i, m)
               gtv(m) = gtv(m) + 2.0_dp*xq*gchi(i, m)
            end do
         end do
         gdotp = gr(1)*gp(1) + gr(2)*gp(2) + gr(3)*gp(3)
         cd = 3*(k - 1) + 1

         ! The P term, xc_kernel_point_body's coefficients.
         da = frr*rho_p + 2.0_dp*frs*gdotp
         do m = 1, 3
            db(m) = 2.0_dp*frs*rho_p*gr(m) + 4.0_dp*fss*gdotp*gr(m) + 2.0_dp*vs*gp(m)
            cf(1 + m, gg, cd + 1) = 2.0_dp*vs*gr(m)
         end do
         cf(1, gg, cd + 1) = vr
         en = vr*rho_p + 2.0_dp*vs*gdotp

         ! The T term: its own channel is f_xc[T], and Psi's derivative with
         ! respect to rho and grad rho (T fixed) goes onto D's.
         call xc_kxc_zterms(nk, kid, coef, rho, gr, rho_t, gtv, zg, zv)
         cf(1, gg, cd + 2) = zg
         cf(2, gg, cd + 2) = zv(1)
         cf(3, gg, cd + 2) = zv(2)
         cf(4, gg, cd + 2) = zv(3)
         psi = 0.5_dp*(rho_t*zg + gtv(1)*zv(1) + gtv(2)*zv(2) + gtv(3)*zv(3))
         en = en + psi
         tnorm = abs(rho_t) + abs(gtv(1)) + abs(gtv(2)) + abs(gtv(3))
         if (kxc .and. live .and. tnorm > 0.0_dp) then
            h = XC_KXC_STEP*rho
            call xc_psi(nk, kid, coef, rho + h, gr, rho_t, gtv, psi_p)
            call xc_psi(nk, kid, coef, rho - h, gr, rho_t, gtv, psi_m)
            da = da + (psi_p - psi_m)/(2.0_dp*h)
            hg = XC_KXC_STEP*gscale
            do m = 1, 3
               gs = gr
               gs(m) = gr(m) + hg
               call xc_psi(nk, kid, coef, rho, gs, rho_t, gtv, psi_p)
               gs(m) = gr(m) - hg
               call xc_psi(nk, kid, coef, rho, gs, rho_t, gtv, psi_m)
               db(m) = db(m) + (psi_p - psi_m)/(2.0_dp*hg)
            end do
         end if
         cf(1, gg, cd) = da
         cf(2, gg, cd) = db(1)
         cf(3, gg, cd) = db(2)
         cf(4, gg, cd) = db(3)
         energy(gg, k) = en
      end do
   end subroutine xc_grad_coef_point_body

   subroutine xc_pack2(nao, a, bb, dpack)
      !! dpack(:,:,1) = a, dpack(:,:,2) = bb -- packs the ground and trial
      !! densities into one array so a single `xc_gather` call (nspin = 2)
      !! fetches both per-batch tiles, rather than two differently-shaped calls.
      integer, intent(in) :: nao
      real(dp), intent(in) :: a(nao, nao), bb(nao, nao)
      real(dp), intent(inout) :: dpack(nao, nao, 2)
      integer :: i, j
      do concurrent(j=1:nao, i=1:nao)
         dpack(i, j, 1) = a(i, j)
         dpack(i, j, 2) = bb(i, j)
      end do
   end subroutine xc_pack2

   subroutine xc_resp_points(np, p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                             nk, kid, coef, nchi, chi, gchi, xt, zt)
      !!
      !! Kernel 3 for the response pass: one thread per point, reading the
      !! ground state's row of X (slot 1) and the trial density's (slot 2),
      !! writing the single response tile `zt(:,1)`. See trc_xc_fxc_rks's own
      !! header for the formula.
      !!
      integer, intent(in) :: np, p0, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: zt(nchi, 1)
      integer :: g

      do concurrent(g=1:np)
         call xc_resp_point_body(p0 + g - 1, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                 nk, kid, coef, nchi, chi, gchi, xt, zt)
      end do
   end subroutine xc_resp_points

   pure subroutine xc_resp_point_body(gg, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                      nk, kid, coef, nchi, chi, gchi, xt, zt)
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: zt(nchi, 1)

      integer :: ib, nloc, ld, off, u, i
      real(dp) :: wg, x, xu, sigma, dsig_u, vsigma, v2rho2, v2rhosigma, v2sigma2
      real(dp) :: rho, rho_u, zg_r
      real(dp) :: grho(3), grho_u(3), zv_r(3)

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      wg = w(gg)
      rho = 0.0_dp
      grho = 0.0_dp
      rho_u = 0.0_dp
      grho_u = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         xu = xt(i, 2)
         rho = rho + x*chi(i)
         rho_u = rho_u + xu*chi(i)
         grho(1) = grho(1) + 2.0_dp*x*gchi(i, 1)
         grho(2) = grho(2) + 2.0_dp*x*gchi(i, 2)
         grho(3) = grho(3) + 2.0_dp*x*gchi(i, 3)
         grho_u(1) = grho_u(1) + 2.0_dp*xu*gchi(i, 1)
         grho_u(2) = grho_u(2) + 2.0_dp*xu*gchi(i, 2)
         grho_u(3) = grho_u(3) + 2.0_dp*xu*gchi(i, 3)
      end do
      sigma = grho(1)**2 + grho(2)**2 + grho(3)**2
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vsigma, v2rho2, v2rhosigma, v2sigma2)
      ! dsigma_U = 2 grad(rho).grad(rho_U) -- sigma's own response to the
      ! trial density, through the UNPERTURBED grad(rho) (ground state).
      dsig_u = 2.0_dp*(grho(1)*grho_u(1) + grho(2)*grho_u(2) + grho(3)*grho_u(3))
      zg_r = wg*(v2rho2*rho_u + v2rhosigma*dsig_u)
      ! The GGA term has two pieces: the second-derivative response
      ! multiplying the UNPERTURBED grad(rho) (vsigma's own value changes),
      ! plus vsigma (unperturbed) multiplying the TRIAL gradient directly
      ! (the explicit grad(rho) factor in the energy path's own vxc becomes
      ! grad(rho_U) here) -- trc_xc_fxc_rks's own header.
      zv_r(1) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(1) + wg*2.0_dp*vsigma*grho_u(1)
      zv_r(2) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(2) + wg*2.0_dp*vsigma*grho_u(2)
      zv_r(3) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(3) + wg*2.0_dp*vsigma*grho_u(3)
      do u = 1, nloc
         i = off + (u - 1)*ld
         zt(i, 1) = 0.5_dp*zg_r*chi(i) + zv_r(1)*gchi(i, 1) + zv_r(2)*gchi(i, 2) + zv_r(3)*gchi(i, 3)
      end do
   end subroutine xc_resp_point_body

   subroutine xc_resp_scatter(npairs, nb, ord, pb_off, nao, vxc, b_aooff, nbao, b_ao, nlp, nbatch, vloc)
      !!
      !! Kernel 4 for the response pass: V_resp(u,v) += V_b(u,v) + V_b(v,u),
      !! one output channel -- xc_scatter's own twin, duplicated rather than
      !! made generic over nspin because its `vxc` here is genuinely rank 2
      !! (trc_cpks has one response matrix, not a per-spin pair).
      !!
      integer, intent(in) :: npairs, nb, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(inout) :: vxc(nao, nao)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(max(npairs, 1))
      integer :: t, au, av
      real(dp) :: acc_a

#ifdef TRC_DEVICE
      do concurrent(t=1:npairs) local(au, av, acc_a)
         call xc_resp_scatter_body(TRC_DC_INDEX(t), nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                                   au, av, acc_a)
         if (au > 0) then
            !$acc atomic update
            vxc(au, av) = vxc(au, av) + acc_a
         end if
      end do
#else
      do t = 1, npairs
         call xc_resp_scatter_body(t, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                                   au, av, acc_a)
         if (au > 0) vxc(au, av) = vxc(au, av) + acc_a
      end do
#endif
   end subroutine xc_resp_scatter

   pure subroutine xc_resp_scatter_body(t, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                                        au, av, acc_a)
      !$acc routine seq
      integer, intent(in) :: t, nb, nbao, nbatch, npairs
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(npairs)
      integer, intent(out) :: au, av
      real(dp), intent(out) :: acc_a
      integer :: k, ib, tt, nloc, ld, u, v, tvu

      call pair_batch(t, nb, pb_off, k, tt)
      ib = ord(k)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      acc_a = 0.0_dp
      au = 0
      av = 0
      if (u > nloc .or. v > nloc) return
      tvu = pb_off(k) + (u - 1)*ld + v
      acc_a = vloc(t) + vloc(tvu)
      au = b_ao(b_aooff(ib) + u - 1)
      av = b_ao(b_aooff(ib) + v - 1)
   end subroutine xc_resp_scatter_body

   subroutine sum_ranks(comm, g, n)
      !! Sum a contiguous array over the ranks, then rank 0's copy everywhere.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: n
      real(dp), intent(inout) :: g(n)
      call allreduce(comm, g, op=MPI_SUM)
      call bcast(comm, g, n, 0)
   end subroutine sum_ranks

   pure integer function n_owned(nbatch, rank, nranks) result(n)
      !! Batches a rank owns under the round-robin: the k with mod(k-1,nranks)=rank.
      integer, intent(in) :: nbatch, rank, nranks
      n = nbatch/nranks
      if (mod(nbatch, nranks) > rank) n = n + 1
   end function n_owned

   subroutine xc_screen(nbatch, nspin, nao, dmat, b_aooff, nbao, b_ao, b_amax, rho_tol, active)
      !!
      !! Density screen: one thread per batch bounds |rho| on it through the
      !! stored per-function maxima and clears its flag if the bound is under
      !! the tolerance. A batch already inactive (another rank's) is skipped.
      !!
      integer, intent(in) :: nbatch, nspin, nao, nbao
      real(dp), intent(in) :: rho_tol
      real(dp), intent(in) :: dmat(nao, nao, nspin), b_amax(nbao)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao)
      integer, intent(inout) :: active(nbatch)
      integer :: ib
      do concurrent(ib=1:nbatch)
         call xc_screen_body(TRC_DC_INDEX(ib), nbatch, nspin, nao, dmat, b_aooff, nbao, b_ao, b_amax, rho_tol, active(ib))
      end do
   end subroutine xc_screen

   pure subroutine xc_screen_body(ib, nbatch, nspin, nao, dmat, b_aooff, nbao, b_ao, b_amax, rho_tol, flag)
      !$acc routine seq
      integer, intent(in) :: ib, nbatch, nspin, nao, nbao
      real(dp), intent(in) :: rho_tol
      real(dp), intent(in) :: dmat(nao, nao, nspin), b_amax(nbao)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao)
      integer, intent(inout) :: flag
      integer :: s, u, v, au, av
      real(dp) :: bound, su
      if (flag == 0) return
      bound = 0.0_dp
      do s = 1, nspin
         do u = b_aooff(ib), b_aooff(ib + 1) - 1
            au = b_ao(u)
            su = 0.0_dp
            do v = b_aooff(ib), b_aooff(ib + 1) - 1
               av = b_ao(v)
               su = su + abs(dmat(av, au, s))*b_amax(v)
            end do
            bound = bound + su*b_amax(u)
         end do
      end do
      if (bound <= rho_tol) flag = 0
   end subroutine xc_screen_body

   subroutine xc_sort_by_shape(n, npp, nlp, ord)
      !! Insertion sort of `ord` by (npp, nlp) ascending; a chunk's worth of batches.
      integer, intent(in) :: n
      integer, intent(in) :: npp(:), nlp(:)
      integer, intent(inout) :: ord(n)
      integer :: i, j, t
      do i = 2, n
         t = ord(i)
         j = i - 1
         do while (j >= 1)
            if (.not. later(ord(j), t)) exit
            ord(j + 1) = ord(j)
            j = j - 1
         end do
         ord(j + 1) = t
      end do
   contains
      pure logical function later(a, b) result(res)
         integer, intent(in) :: a, b
         res = npp(a) > npp(b) .or. (npp(a) == npp(b) .and. nlp(a) > nlp(b))
      end function later
   end subroutine xc_sort_by_shape

   subroutine sort_desc(n, cost, order)
      !! Insertion sort of `order` by descending `cost`; a few thousand batches.
      integer, intent(in) :: n
      real(dp), intent(in) :: cost(n)
      integer, intent(inout) :: order(n)
      integer :: i, j, t
      do i = 2, n
         t = order(i)
         j = i - 1
         do while (j >= 1)
            if (cost(order(j)) >= cost(t)) exit
            order(j + 1) = order(j)
            j = j - 1
         end do
         order(j + 1) = t
      end do
   end subroutine sort_desc

   pure subroutine pair_batch(t, nb, pb_off, k, tt)
      !!
      !! Which stored batch (1..nb, storage order) owns pair t: the last k with
      !! pb_off(k) < t.
      !!
      !$acc routine seq
      integer, intent(in) :: t, nb
      integer, intent(in) :: pb_off(nb + 1)
      integer, intent(out) :: k, tt
      integer :: lo, hi, mid
      lo = 1
      hi = nb
      do while (lo < hi)
         mid = (lo + hi + 1)/2
         if (pb_off(mid) < t) then
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      k = lo
      tt = t - pb_off(k) - 1
   end subroutine pair_batch

   subroutine xc_zero(nchi, nspin, chi, zt)
      !! Zero the tiles whose padding the GEMMs read.
      integer(int64), intent(in) :: nchi
      integer, intent(in) :: nspin
      real(dp), intent(out) :: chi(nchi), zt(nchi, nspin)
      integer(int64) :: i
      integer :: s
      do concurrent(i=1:nchi)
         chi(i) = 0.0_dp
      end do
      do concurrent(i=1:nchi, s=1:nspin)
         zt(i, s) = 0.0_dp
      end do
   end subroutine xc_zero

   subroutine xc_zero_grad(nchi, gchi)
      !! Zero the gradient tiles, whose padding only a meta-GGA's GEMMs read.
      !! One flattened index rather than (i, x): the outer extent is small.
      integer(int64), intent(in) :: nchi
      real(dp), intent(out) :: gchi(nchi*3)
      integer(int64) :: i
      do concurrent(i=1:3*nchi)
         gchi(i) = 0.0_dp
      end do
   end subroutine xc_zero_grad

   subroutine xc_collocate(nwork, nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, &
                           b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, nchi, chi, gchi)
      !!
      !! Kernel 1: collocation -- one thread per (shell, point), Algorithm 2 of
      !! Stocks and Barca. Work item t maps to a stored batch, then a shell of
      !! its local list and a point of its box, point fastest: the threads of a
      !! warp evaluate one shell -- one l, one contraction, no divergence -- at
      !! consecutive points, and write consecutive tile addresses. Tile layout
      !! is (points, functions), point fastest, the (npp x nlp) column-major
      !! matrix the GEMMs read.
      !!
      integer, intent(in) :: nwork, nb, maxnp, nshell, npts, nbsh, nbatch
      integer, intent(in) :: ord(nb), wk_off(nb + 1)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      integer, intent(in) :: b_off(nbatch + 1), b_shoff(nbatch + 1), b_sh(nbsh), b_shao(nbsh)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(inout) :: chi(nchi), gchi(nchi, 3)
      integer :: t

      do concurrent(t=1:nwork)
         call xc_collocate_body(TRC_DC_INDEX(t), nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, &
                                b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, nchi, chi, gchi)
      end do
   end subroutine xc_collocate

   pure subroutine xc_collocate_body(t, nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, &
                                     b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, nchi, chi, gchi)
      !$acc routine seq
      integer, intent(in) :: t, nb, maxnp, nshell, npts, nbsh, nbatch
      integer, intent(in) :: ord(nb), wk_off(nb + 1)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      integer, intent(in) :: b_off(nbatch + 1), b_shoff(nbatch + 1), b_sh(nbsh), b_shao(nbsh)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(inout) :: chi(nchi), gchi(nchi, 3)
      integer :: k, ib, tt, npb, ks, gl, gg, ish, l, nc, m, ld, off, iao
      real(dp) :: d(3), cs(NCART_MAX), gs(3, NCART_MAX)

      call pair_batch(t, nb, wk_off, k, tt)
      ib = ord(k)
      npb = b_off(ib + 1) - b_off(ib)
      ks = tt/npb
      gl = tt - ks*npb
      gg = b_off(ib) + gl
      ish = b_sh(b_shoff(ib) + ks)
      iao = b_shao(b_shoff(ib) + ks)
      l = sh_l(ish)
      d(1) = r(1, gg) - sh_r(1, ish)
      d(2) = r(2, gg) - sh_r(2, ish)
      d(3) = r(3, gg) - sh_r(3, ish)
      call collocation_shell(l, sh_np(ish), sh_e(1:sh_np(ish), ish), sh_c(1:sh_np(ish), ish), d, cs, gs)
      nc = (l + 1)*(l + 2)/2
      ld = npp(ib)
      off = c_off(ib) + gl + 1
      do m = 1, nc
         chi(off + (iao + m - 1)*ld) = cs(m)
         gchi(off + (iao + m - 1)*ld, 1) = gs(1, m)
         gchi(off + (iao + m - 1)*ld, 2) = gs(2, m)
         gchi(off + (iao + m - 1)*ld, 3) = gs(3, m)
      end do
   end subroutine xc_collocate_body

   subroutine xc_gather(npairs, nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, dloc)
      !!
      !! Kernel 2: the density slice of every batch -- one thread per stored
      !! (b, u, v), padding included and written as zero.
      !!
      integer, intent(in) :: npairs, nb, nspin, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nspin)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(out) :: dloc(max(npairs, 1), nspin)
      integer :: t

      do concurrent(t=1:npairs)
         call xc_gather_body(TRC_DC_INDEX(t), nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, npairs, dloc)
      end do
   end subroutine xc_gather

   pure subroutine xc_gather_body(t, nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, npairs, dloc)
      !$acc routine seq
      integer, intent(in) :: t, nb, nspin, nao, nbao, nbatch, npairs
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nspin)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(inout) :: dloc(npairs, nspin)
      integer :: k, ib, tt, nloc, ld, u, v, s

      call pair_batch(t, nb, pb_off, k, tt)
      ib = ord(k)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      if (u > nloc .or. v > nloc) then
         do s = 1, nspin
            dloc(t, s) = 0.0_dp
         end do
      else
         do s = 1, nspin
            dloc(t, s) = dmat(b_ao(b_aooff(ib) + u - 1), b_ao(b_aooff(ib) + v - 1), s)
         end do
      end if
   end subroutine xc_gather_body

   subroutine xc_points(np, p0, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                        nk, kid, coef, nchi, chi, gchi, xt, zt, eg, ng)
      !!
      !! Kernel 3: the functional -- one thread per point. Reads its row of
      !! chi, grad chi and X = chi D, writes its row of Z and its energy term.
      !!
      integer, intent(in) :: np, p0, nspin, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, nspin)
      real(dp), intent(inout) :: zt(nchi, nspin)
      real(dp), intent(out) :: eg(np), ng(np)
      integer :: g

      do concurrent(g=1:np)
         call xc_point_body(p0 + g - 1, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                            nk, kid, coef, nchi, chi, gchi, xt, zt, eg(g), ng(g))
      end do
   end subroutine xc_points

   pure subroutine xc_point_body(gg, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                 nk, kid, coef, nchi, chi, gchi, xt, zt, eg, ng)
      !$acc routine seq
      integer, intent(in) :: gg, nspin, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, nspin)
      real(dp), intent(inout) :: zt(nchi, nspin)
      real(dp), intent(out) :: eg, ng

      integer :: ib, nloc, ld, off, u, s, i
      real(dp) :: wg, x, sigma, eps, vrho, vsigma
      real(dp) :: rho(2), grho(3, 2), zg(2), zv(3, 2)
      real(dp) :: s_aa, s_ab, s_bb, va, vb, v_aa, v_ab, v_bb

      ib = batch_of(gg)
      eg = 0.0_dp
      ng = 0.0_dp
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      wg = w(gg)
      ! rho = sum_u X_u chi_u, grad rho = 2 sum_u X_u grad chi_u (D symmetric)
      rho = 0.0_dp
      grho = 0.0_dp
      do s = 1, nspin
         do u = 1, nloc
            i = off + (u - 1)*ld
            x = xt(i, s)
            rho(s) = rho(s) + x*chi(i)
            grho(1, s) = grho(1, s) + 2.0_dp*x*gchi(i, 1)
            grho(2, s) = grho(2, s) + 2.0_dp*x*gchi(i, 2)
            grho(3, s) = grho(3, s) + 2.0_dp*x*gchi(i, 3)
         end do
      end do
      if (nspin == 1) then
         sigma = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         call xc_eval_point(nk, kid, coef, rho(1), sigma, eps, vrho, vsigma)
         eg = wg*rho(1)*eps
         ng = wg*rho(1)
         zg(1) = wg*vrho
         zv(1, 1) = 2.0_dp*wg*vsigma*grho(1, 1)
         zv(2, 1) = 2.0_dp*wg*vsigma*grho(2, 1)
         zv(3, 1) = 2.0_dp*wg*vsigma*grho(3, 1)
      else
         s_aa = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         s_bb = grho(1, 2)**2 + grho(2, 2)**2 + grho(3, 2)**2
         s_ab = grho(1, 1)*grho(1, 2) + grho(2, 1)*grho(2, 2) + grho(3, 1)*grho(3, 2)
         call xc_eval_point_polar(nk, kid, coef, rho(1), rho(2), s_aa, s_ab, s_bb, &
                                  eps, va, vb, v_aa, v_ab, v_bb)
         eg = wg*(rho(1) + rho(2))*eps
         ng = wg*(rho(1) + rho(2))
         zg(1) = wg*va
         zg(2) = wg*vb
         zv(1, 1) = wg*(2.0_dp*v_aa*grho(1, 1) + v_ab*grho(1, 2))
         zv(2, 1) = wg*(2.0_dp*v_aa*grho(2, 1) + v_ab*grho(2, 2))
         zv(3, 1) = wg*(2.0_dp*v_aa*grho(3, 1) + v_ab*grho(3, 2))
         zv(1, 2) = wg*(2.0_dp*v_bb*grho(1, 2) + v_ab*grho(1, 1))
         zv(2, 2) = wg*(2.0_dp*v_bb*grho(2, 2) + v_ab*grho(2, 1))
         zv(3, 2) = wg*(2.0_dp*v_bb*grho(3, 2) + v_ab*grho(3, 1))
      end if
      ! Z_u = zg/2 chi_u + zv . grad chi_u: chi^T Z plus its transpose is
      ! sum_g zg chi_u chi_v + zv . (grad chi_u chi_v + chi_u grad chi_v).
      do s = 1, nspin
         do u = 1, nloc
            i = off + (u - 1)*ld
            zt(i, s) = 0.5_dp*zg(s)*chi(i) + zv(1, s)*gchi(i, 1) + zv(2, s)*gchi(i, 2) + zv(3, s)*gchi(i, 3)
         end do
      end do
   end subroutine xc_point_body

   subroutine xc_points_mgga(np, p0, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                             nk, kid, coef, nchi, chi, gchi, xt, zt, yt, eg, ng)
      !!
      !! Kernel 3 for a meta-GGA: xc_point_body plus tau. Reads its row of Y_x
      !! = (d chi/dx) D as well, and overwrites it with W_x = w v_tau/4 d chi/dx
      !! (the module header). A separate kernel rather than a branch in
      !! xc_point_body, so the LDA/GGA one compiles to exactly what it did.
      !!
      integer, intent(in) :: np, p0, nspin, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, nspin)
      real(dp), intent(inout) :: zt(nchi, nspin), yt(nchi, 3, nspin)
      real(dp), intent(out) :: eg(np), ng(np)
      integer :: g

      do concurrent(g=1:np)
         call xc_point_mgga_body(p0 + g - 1, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                 nk, kid, coef, nchi, chi, gchi, xt, zt, yt, eg(g), ng(g))
      end do
   end subroutine xc_points_mgga

   pure subroutine xc_point_mgga_body(gg, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                      nk, kid, coef, nchi, chi, gchi, xt, zt, yt, eg, ng)
      !$acc routine seq
      integer, intent(in) :: gg, nspin, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, nspin)
      real(dp), intent(inout) :: zt(nchi, nspin), yt(nchi, 3, nspin)
      real(dp), intent(out) :: eg, ng

      integer :: ib, nloc, ld, off, u, s, i
      real(dp) :: wg, x, sigma, eps, vrho, vsigma
      real(dp) :: rho(2), grho(3, 2), tau(2), vtau(2), zg(2), zv(3, 2), zw(2)
      real(dp) :: s_aa, s_ab, s_bb, va, vb, v_aa, v_ab, v_bb

      ib = batch_of(gg)
      eg = 0.0_dp
      ng = 0.0_dp
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      wg = w(gg)
      ! rho and grad rho as xc_point_body; tau = 1/2 sum_u Y_u . grad chi_u
      rho = 0.0_dp
      grho = 0.0_dp
      tau = 0.0_dp
      do s = 1, nspin
         do u = 1, nloc
            i = off + (u - 1)*ld
            x = xt(i, s)
            rho(s) = rho(s) + x*chi(i)
            grho(1, s) = grho(1, s) + 2.0_dp*x*gchi(i, 1)
            grho(2, s) = grho(2, s) + 2.0_dp*x*gchi(i, 2)
            grho(3, s) = grho(3, s) + 2.0_dp*x*gchi(i, 3)
            tau(s) = tau(s) + yt(i, 1, s)*gchi(i, 1) + yt(i, 2, s)*gchi(i, 2) + yt(i, 3, s)*gchi(i, 3)
         end do
         tau(s) = 0.5_dp*tau(s)
      end do
      vtau = 0.0_dp
      if (nspin == 1) then
         sigma = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         call xc_eval_point_mgga(nk, kid, coef, rho(1), sigma, tau(1), eps, vrho, vsigma, vtau(1))
         eg = wg*rho(1)*eps
         ng = wg*rho(1)
         zg(1) = wg*vrho
         zv(1, 1) = 2.0_dp*wg*vsigma*grho(1, 1)
         zv(2, 1) = 2.0_dp*wg*vsigma*grho(2, 1)
         zv(3, 1) = 2.0_dp*wg*vsigma*grho(3, 1)
      else
         s_aa = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         s_bb = grho(1, 2)**2 + grho(2, 2)**2 + grho(3, 2)**2
         s_ab = grho(1, 1)*grho(1, 2) + grho(2, 1)*grho(2, 2) + grho(3, 1)*grho(3, 2)
         call xc_eval_point_mgga_polar(nk, kid, coef, rho(1), rho(2), s_aa, s_ab, s_bb, tau(1), tau(2), &
                                       eps, va, vb, v_aa, v_ab, v_bb, vtau(1), vtau(2))
         eg = wg*(rho(1) + rho(2))*eps
         ng = wg*(rho(1) + rho(2))
         zg(1) = wg*va
         zg(2) = wg*vb
         zv(1, 1) = wg*(2.0_dp*v_aa*grho(1, 1) + v_ab*grho(1, 2))
         zv(2, 1) = wg*(2.0_dp*v_aa*grho(2, 1) + v_ab*grho(2, 2))
         zv(3, 1) = wg*(2.0_dp*v_aa*grho(3, 1) + v_ab*grho(3, 2))
         zv(1, 2) = wg*(2.0_dp*v_bb*grho(1, 2) + v_ab*grho(1, 1))
         zv(2, 2) = wg*(2.0_dp*v_bb*grho(2, 2) + v_ab*grho(2, 1))
         zv(3, 2) = wg*(2.0_dp*v_bb*grho(3, 2) + v_ab*grho(3, 1))
      end if
      ! W_x,u = w v_tau/4 d chi_u/dx: (d chi/dx)^T W plus its transpose is
      ! sum_g w v_tau/2 grad chi_u . grad chi_v.
      zw = 0.25_dp*wg*vtau
      do s = 1, nspin
         do u = 1, nloc
            i = off + (u - 1)*ld
            zt(i, s) = 0.5_dp*zg(s)*chi(i) + zv(1, s)*gchi(i, 1) + zv(2, s)*gchi(i, 2) + zv(3, s)*gchi(i, 3)
            yt(i, 1, s) = zw(s)*gchi(i, 1)
            yt(i, 2, s) = zw(s)*gchi(i, 2)
            yt(i, 3, s) = zw(s)*gchi(i, 3)
         end do
      end do
   end subroutine xc_point_mgga_body

   subroutine xc_scatter(npairs, nb, ord, pb_off, nspin, nao, vxc, b_aooff, nbao, b_ao, nlp, nbatch, vloc)
      !!
      !! Kernel 4: V_uv += V_b(u,v) + V_b(v,u) -- one thread per stored (b, u, v);
      !! a padding element has nothing to add and says so with au = 0.
      !!
      integer, intent(in) :: npairs, nb, nspin, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(inout) :: vxc(nao, nao, nspin)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(max(npairs, 1), nspin)
      integer :: t, au, av
      real(dp) :: acc_a, acc_b

      ! Two batches can share a global (u, v), so iterations write the same
      ! element: on the device the atomic makes that correct, but it is not
      ! what `do concurrent` promises, and a host compiler that takes the
      ! promise at its word -- ifx does -- reorders the read-modify-writes
      ! and the matrix comes out wrong while the energy, from the other
      ! kernel, is exact. So the concurrent form only under OpenACC, where
      ! the atomic exists; a plain loop otherwise. terco's Fock digestion
      ! is arranged the same way.
      ! Two complete loops rather than one with its header under #ifdef:
      ! the locality lint reads the source before the preprocessor does.
#ifdef TRC_DEVICE
      do concurrent(t=1:npairs) local(au, av, acc_a, acc_b)
         call xc_scatter_body(TRC_DC_INDEX(t), nb, ord, pb_off, nspin, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                              au, av, acc_a, acc_b)
         if (au > 0) then
            !$acc atomic update
            vxc(au, av, 1) = vxc(au, av, 1) + acc_a
            if (nspin == 2) then
               !$acc atomic update
               vxc(au, av, 2) = vxc(au, av, 2) + acc_b
            end if
         end if
      end do
#else
      do t = 1, npairs
         call xc_scatter_body(t, nb, ord, pb_off, nspin, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                              au, av, acc_a, acc_b)
         if (au > 0) then
            vxc(au, av, 1) = vxc(au, av, 1) + acc_a
            if (nspin == 2) vxc(au, av, 2) = vxc(au, av, 2) + acc_b
         end if
      end do
#endif
   end subroutine xc_scatter

   pure subroutine xc_scatter_body(t, nb, ord, pb_off, nspin, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                                   au, av, acc_a, acc_b)
      !$acc routine seq
      integer, intent(in) :: t, nb, nspin, nbao, nbatch, npairs
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(npairs, nspin)
      integer, intent(out) :: au, av
      real(dp), intent(out) :: acc_a, acc_b
      integer :: k, ib, tt, nloc, ld, u, v, tvu

      call pair_batch(t, nb, pb_off, k, tt)
      ib = ord(k)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      acc_a = 0.0_dp
      acc_b = 0.0_dp
      au = 0
      av = 0
      if (u > nloc .or. v > nloc) return
      tvu = pb_off(k) + (u - 1)*ld + v   ! the (v, u) element
      acc_a = vloc(t, 1) + vloc(tvu, 1)
      if (nspin == 2) acc_b = vloc(t, 2) + vloc(tvu, 2)
      au = b_ao(b_aooff(ib) + u - 1)
      av = b_ao(b_aooff(ib) + v - 1)
   end subroutine xc_scatter_body

end module trc_xc
