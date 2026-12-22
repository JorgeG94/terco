module trc_triplet_response
   !!
   !! The static response of a closed-shell RHF/RKS reference to a real perturbation that acts on the alpha and
   !! beta electrons with opposite signs (a triplet operator, e.g. a nucleus's Fermi-contact field): trc_cphf's
   !! linear system with the triplet orbital Hessian,
   !!     (e_a - e_i) U_ai + 2 [C_vir^T (-(a_x/2) K[D_U] + f_xc^T[D_U]) C_occ]_ai = -B_ai,
   !! D_U = C_vir U C_occ^T + transpose. The Coulomb term vanishes with the total density response, and f_xc^T is
   !! the spin-difference kernel (f_aa - f_ab)/2, held in a triplet trc_xc_fxc_cache_t. U is the alpha
   !! rotation; the beta one is -U.
   !!
   !! Solver: trc_cphf's batched preconditioned CG (trc_cphf_cg_t). The right-hand sides still iterating share one
   !! exchange pass and one pass over the grid. The matrix is the triplet stability matrix of the reference: when it
   !! is not positive the CG breaks down, and the message names the instability.
   !!
   !! Screening is off (`density_screen=.false.`), as for every coupled-perturbed solve.
   !!
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t
   use trc_eri, only: trc_eri_t, trc_fock_options_t
   use trc_linalg, only: trc_linalg_t
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc, only: trc_xc_fxc_cache_t, trc_xc_fxc_rks_apply_many_lent, trc_xc_response_refuse_reason
   use trc_cphf, only: trc_cphf_options_t, trc_cphf_result_t, trc_cphf_cg_t, cphf_axpy_matrix, cphf_zero_matrix, &
                       cphf_add_diag
   use trc_tddft, only: trc_tddft_reference_t
   implicit none
   private

   public :: trc_triplet_response_t

   type :: trc_triplet_response_t
      !! The triplet orbital Hessian of one reference and its solver. `setup`, any number of `solve`s, `release`.
      !! Device arrays are mapped on their own, never the type.
      integer :: n = 0, nocc = 0, nvir = 0, nb = 0
      real(dp) :: ax = 1.0_dp
      !! Exact-exchange fraction.
      logical :: dft = .false.
      logical :: ready = .false.
      type(trc_cphf_options_t) :: opts
      type(trc_xc_fxc_cache_t) :: cache
      real(dp), allocatable :: eps(:)
      real(dp), allocatable :: cocc(:, :), cvir(:, :)
      !! (n, nocc), (n, nvir).
      real(dp), allocatable :: du(:, :, :), gu(:, :, :), vu(:, :, :)
      !! (n, n, nb): trial densities, exchange, XC response (nb = 0 without a functional).
      real(dp), allocatable :: dt(:, :), half(:, :)
      !! (n, n), (n, nocc) scratch.
   contains
      procedure :: setup => triplet_setup
      procedure :: solve => triplet_solve
      procedure :: release => triplet_release
   end type trc_triplet_response_t

contains

   subroutine triplet_setup(this, b, la, ref, opts, max_batch, reason, xg)
      !! The orbitals of `ref` on the device, the scratch for `max_batch` right-hand sides at a time, and for a
      !! functional the triplet kernel on `xg`, the grid the reference converged on. `reason` is empty, or says why
      !! the functional has no response here (and nothing is built).
      class(trc_triplet_response_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_reference_t), intent(in) :: ref
      type(trc_cphf_options_t), intent(in) :: opts
      integer, intent(in) :: max_batch
      character(len=256), intent(out) :: reason
      type(trc_xc_grid_t), intent(in), optional :: xg
      integer :: nx

      call this%release()
      reason = ""
      if (ref%dft) then
         reason = trc_xc_response_refuse_reason(ref%func, "trc_triplet_response")
         if (len_trim(reason) == 0 .and. .not. present(xg)) then
            reason = "trc_triplet_response: a functional needs the SCF's xc grid"
         end if
      end if
      if (len_trim(reason) > 0) return
      this%opts = opts
      this%n = b%nao
      this%nocc = ref%nocc
      this%nvir = size(ref%cmo, 2) - ref%nocc
      this%nb = max(1, max_batch)
      this%dft = ref%dft
      this%ax = 1.0_dp
      if (ref%dft) this%ax = ref%func%exx
      nx = merge(this%nb, 0, this%dft)
      allocate (this%eps, source=ref%eps)
      allocate (this%cocc(this%n, this%nocc), this%cvir(this%n, this%nvir))
      this%cocc = ref%cmo(:, 1:this%nocc)
      this%cvir = ref%cmo(:, this%nocc + 1:)
      allocate (this%du(this%n, this%n, this%nb), this%gu(this%n, this%n, this%nb), this%vu(this%n, this%n, nx))
      allocate (this%dt(this%n, this%n), this%half(this%n, this%nocc))
      !$acc enter data copyin(this%cocc, this%cvir) create(this%du, this%gu, this%vu, this%dt, this%half)
      this%ready = .true.
      if (this%dft) then
         this%cache%triplet = .true.
         call this%cache%setup(b, xg, ref%func, ref%dmat, la)
      end if
   end subroutine triplet_setup

   subroutine triplet_solve(this, b, eri, la, bvec, u, res, xg)
      !! The solution `u` (nvir, nocc, ncomp) for every right-hand side of `bvec`, both on the device; at most
      !! `max_batch` of `setup` share a pass. `res` is as trc_cphf_solve_rhf's.
      class(trc_triplet_response_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: bvec(:, :, :)
      real(dp), intent(inout) :: u(:, :, :)
      type(trc_cphf_result_t), intent(out) :: res
      type(trc_xc_grid_t), intent(in), optional :: xg
      type(trc_cphf_cg_t) :: cg
      integer :: c0, nc, ncomp
      logical :: broke

      if (.not. this%ready) error stop "trc_triplet_response: used before setup"
      ncomp = size(bvec, 3)
      allocate (res%iterations(ncomp))
      res%iterations = 0
      res%converged = .true.
      res%message = ""
      broke = .false.
      call cg%init(this%nvir, this%nocc, this%nb, this%eps, this%opts)
      do c0 = 1, ncomp, this%nb
         nc = min(this%nb, ncomp - c0 + 1)
         call cg%begin(la, ncomp, bvec, u, c0, nc)
         do while (cg%na > 0)
            call triplet_matvec(this, b, eri, la, cg, xg)
            call cg%advance(la, ncomp, u)
         end do
         call cg%report(res, "triplet_response", this%opts%verbose)
         broke = broke .or. any(cg%broke(1:nc))
      end do
      call cg%release()
      if (broke) then
         res%message = "trc_triplet_response: the triplet orbital Hessian of the reference is not positive (or NaN): "// &
                       "the closed shell is triplet-unstable and this response has no solution; use a functional, "// &
                       "or an unrestricted reference"
      end if
   end subroutine triplet_solve

   subroutine triplet_matvec(this, b, eri, la, cg, xg)
      !! cg%ap := the triplet orbital Hessian times cg%p for every active column.
      class(trc_triplet_response_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_cphf_cg_t), intent(inout) :: cg
      type(trc_xc_grid_t), intent(in), optional :: xg
      integer :: k, kk, na

      na = cg%na
      do k = 1, na
         kk = cg%act(k)
         call la%gemm_mat(this%cvir, cg%p(:, :, kk), this%half)
         call la%gemm_mat(this%half, this%cocc, this%du(:, :, k), transb="T")
         call la%transpose(this%n, this%n, this%du(:, :, k), this%n, this%dt, this%n)
         ! X + X^T is symmetric to the last bit, which the folded pass requires.
         call cphf_axpy_matrix(this%n, this%n, 1.0_dp, this%dt, this%du(:, :, k))
      end do
      if (this%ax /= 0.0_dp) then
         call eri%fock_folded_many_lent(b, na, this%du(:, :, 1:na), this%gu(:, :, 1:na), &
                                        trc_fock_options_t(j_scale=0.0_dp, k_scale=this%ax, density_screen=.false.))
      else
         do k = 1, na
            call cphf_zero_matrix(this%n, this%n, this%gu(:, :, k))
         end do
      end if
      if (this%dft) then
         call trc_xc_fxc_rks_apply_many_lent(b, xg, this%cache, na, this%du(:, :, 1:na), this%vu(:, :, 1:na), la=la)
      end if
      do k = 1, na
         kk = cg%act(k)
         if (this%dft) call cphf_axpy_matrix(this%n, this%n, 1.0_dp, this%vu(:, :, k), this%gu(:, :, k))
         call la%gemm_mat(this%gu(:, :, k), this%cocc, this%half)
         call la%gemm_mat(this%cvir, this%half, cg%ap(:, :, kk), transa="T", alpha=2.0_dp)
         call cphf_add_diag(this%nvir, this%nocc, cg%diagv, cg%p(:, :, kk), cg%ap(:, :, kk))
      end do
   end subroutine triplet_matvec

   subroutine triplet_release(this)
      class(trc_triplet_response_t), intent(inout) :: this
      if (this%ready) then
         !$acc exit data delete(this%cocc, this%cvir, this%du, this%gu, this%vu, this%dt, this%half)
         deallocate (this%eps, this%cocc, this%cvir, this%du, this%gu, this%vu, this%dt, this%half)
      end if
      call this%cache%release()
      this%ready = .false.
   end subroutine triplet_release

end module trc_triplet_response
