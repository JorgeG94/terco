module trc_cphf
   !!
   !! Coupled-perturbed Hartree-Fock: the orbital-response linear system, and the static dipole
   !! polarizability built on it as the validating property. Intended as the base for RI-MP2's
   !! Z-vector and a later coupled-perturbed Kohn-Sham variant. Only the ground-state orbital
   !! Hessian system and the polarizability are implemented here.
   !!
   !! RHF equation: (e_a - e_i) U_ai + [A U]_ai = -B_ai, with the orbital Hessian action
   !!     D_U = C_vir U C_occ^T + transpose,   [A U]_ai = 2 [C_vir^T G[D_U] C_occ]_ai,
   !!     G[D_U] = J[D_U] - K[D_U]/2.
   !! This is eri%fock_resident(b, D_U, G_U, j_scale=1, k_scale=1, density_screen=.false.).
   !! The trial density is not the physical one and must not drive the Schwarz screen. The
   !! result is the standard RHF orbital Hessian (Pople, Krishnan, Schlegel and Binkley,
   !! Int. J. Quantum Chem. 16, 225 (1979); Helgaker, Jorgensen and Olsen, ch. 10).
   !!
   !! UHF equation: each spin's response picks up J from the other spin's trial density, and
   !! its own K. [A U]^s = C_vir,s^T (J[D_U^a + D_U^b] - K[D_U^s]) C_occ,s. J is one
   !! shared by both spins, and K is each spin's own on the undoubled density. There is no extra factor
   !! of 2: RHF's 2 comes from folding two identical spin channels, which UHF does not do.
   !! In total and spin densities, T = D^a + D^b and M = D^a - D^b, the two potentials are
   !! (J[T] - K[T]/2) +- (-K[M]/2): two digestions a column (trc_cphf_problem_t), where J[T],
   !! K[D^a] and K[D^b] on their own are three.
   !!
   !! Solver: preconditioned conjugate gradient, with (e_a - e_i) as the diagonal
   !! preconditioner (the Hessian is SPD for a stable ground state). All right-hand sides run
   !! in one CG loop with their own alpha, beta and residuals, so each column's iterates equal a
   !! solo solve. Their matvecs share one pass over the integrals per iteration
   !! (eri%fock_resident_many_lent, density_screen off except for the analytic Hessian). A
   !! converged column drops out. The sharing pays because the quartet is evaluated once for several densities. The Z-vector of
   !! every root of an excited-state gradient is the intended customer.
   !! trc_cphf_options_t%max_batch caps the columns in flight (about 4 nao^2 doubles per column
   !! for HF, 6 for UHF, 5 with the XC response). 1 gives one column per pass. The UHF solve runs
   !! the same CG on the two spins' rotations stacked into one vector. The density-fitted solve is
   !! still one column at a time.
   !!
   !! Residency: cmo, the right-hand sides and the solution must already be on the device. Only
   !! eps and the CG scalars (dot products, read back as in DIIS) cross the bus.
   !!
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_integrals, only: trc_multipoles, TRC_NMULT, integrals_multipole_lmax_refusal
   use trc_eri, only: trc_eri_t, trc_fock_options_t, TRC_J_ENGINE_AUTO, TRC_J_ENGINE_BINS
   use trc_linalg, only: trc_linalg_t
   use trc_scf_settings, only: trc_scf_result_t
   use trc_cphf_fit, only: trc_cphf_fit_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_df_response, only: df_rotation_t
   implicit none
   private

   public :: trc_cphf_options_t, trc_cphf_result_t, trc_cphf_cg_t
   public :: trc_cphf_solve_rhf, trc_cphf_solve_uhf, trc_cphf_solve_channels, trc_cphf_solve_rhf_fitted
   public :: trc_cphf_orbitals_t, trc_cphf_exchange_t, trc_cphf_kernel_t, trc_cphf_problem_t
   public :: trc_scf_polarizability_rhf, trc_scf_polarizability_uhf, trc_scf_polarizability
   public :: cphf_refuse_polarizability, cphf_screen_scale
   ! Shared with trc_cpks (the CPKS extension of this solver): the same CG
   ! loop, the same elementwise `do concurrent` helpers -- see this
   ! module's header on why they are split out as explicit-shape-dummy
   ! subroutines rather than inlined.
   public :: cphf_zero_matrix, cphf_copy_matrix, cphf_neg_matrix, cphf_add_matrix, cphf_axpy_matrix, &
             cphf_precond_matrix, cphf_combine_p, cphf_add_diag

   type, abstract :: trc_cphf_kernel_t
      !! What a functional adds to the response potential besides exact exchange.
   contains
      procedure(kernel_add), deferred :: add
   end type trc_cphf_kernel_t

   abstract interface
      subroutine kernel_add(this, b, lp, n, d, g)
         !! g(:, :, k, s) += the potential of the response density d(:, :, k, :), k = 1..n. One
         !! spin index: d is the total density. Symmetric, Cartesian, device-resident.
         import :: trc_cphf_kernel_t, trc_basis_t, trc_linalg_t, dp
         implicit none
         class(trc_cphf_kernel_t), intent(inout) :: this
         type(trc_basis_t), intent(in) :: b
         type(trc_linalg_t), intent(inout) :: lp
         integer, intent(in) :: n
         real(dp), intent(in), contiguous :: d(:, :, :, :)
         real(dp), intent(inout), contiguous :: g(:, :, :, :)
      end subroutine kernel_add
   end interface

   type :: trc_cphf_exchange_t
      !! Exact exchange: `full` of 1/r12 and `lr` of erf(omega r12)/r12.
      real(dp) :: full = 1.0_dp, lr = 0.0_dp, omega = 0.0_dp
   end type trc_cphf_exchange_t

   type :: trc_cphf_orbitals_t
      !! One spin's orbitals, or a closed shell's.
      integer :: nocc = 0, nvirt = 0
      real(dp), allocatable :: c(:, :)
      !! (Cartesian functions, nocc + nvirt), occupied first, device-resident.
      real(dp), allocatable :: eps(:)
      !! Host.
   end type trc_cphf_orbitals_t

   type :: trc_cphf_problem_t
      !! What the coupled-perturbed equations are of: the orbitals, the exchange fractions and the
      !! functional; and the response potential G_s[D] = J[D_a + D_b] - K[D_s] + f_xc[D] of up to `nb` densities
      !! at once, or J[D] - K[D]/2 + f_xc[D] of a closed shell's total one. Fill `d`, `build`, read `g`.
      type(trc_cphf_orbitals_t), allocatable :: orb(:)
      !! (spins), the caller's to fill and release.
      type(trc_cphf_exchange_t) :: exchange
      class(trc_cphf_kernel_t), allocatable :: kernel
      !! A functional's part, if any.
      class(trc_cphf_kernel_t), allocatable :: solvent
      !! A continuum's, if any.
      type(trc_cphf_fit_t), allocatable :: fit
      !! Fitted integrals, borrowed from the SCF, its `k_scale` set: a closed shell without long-range
      !! exchange. `build` then reads the densities from fit%y too, d = y C_o^T + C_o y^T, and the
      !! exchange comes back as fit%kc, to add to g C_o.
      logical :: density_screen = .false.
      !! Screen the integrals of `build` by the densities as well. In trc_cphf_solve_channels the
      !! search directions shrink as the solve converges, so later passes skip more, and what they
      !! skip is an absolute error of the integral threshold's size in the residual: harmless while
      !! far below conv_residual, divergence otherwise (cphf_screen_scale). Gly10/STO-3G at 1e-12:
      !! 43% fewer quartets over the solve and the same 10 iterations.
      integer :: nao = 0, nb = 0, nspin = 0
      real(dp), allocatable :: d(:, :, :, :), g(:, :, :, :)
      !! (nao, nao, nb, nspin), device-resident.
      real(dp), allocatable :: glr(:, :, :)
      !! The long-range pass's result, one nao^2 otherwise.
      real(dp), allocatable :: work(:)
      integer :: nov = 0
      !! Rotations, over the spins (`init`).
      real(dp), allocatable :: half(:, :), dt(:, :)
      !! `rotation_density`'s and `apply`'s.
   contains
      procedure :: init => potential_init
      !! The buffers of `build`.
      procedure :: build => potential_build
      procedure :: rotation_density => potential_rotation_density
      procedure :: apply => potential_apply
      procedure :: release => potential_release
   end type trc_cphf_problem_t

   type :: trc_cphf_options_t
      real(dp) :: conv_residual = 1.0e-8_dp
      !! Converged when the Frobenius norm of the residual (e_a-e_i) U +
      !! [A U] + B drops below this, for every right-hand side.
      integer :: max_iteration = 100
      logical :: verbose = .false.
      logical :: keep_residual = .false.
      !! Return the residuals in trc_cphf_result_t%residual (trc_cphf_solve_rhf and
      !! trc_cphf_solve_channels).
      integer :: max_batch = 8
      !! Right-hand sides whose matvecs share one pass over the integrals
      !! (RHF and RKS exact solves). The scratch is that many Fock-sized
      !! matrices (about 4 nao^2 doubles each for HF, 5 with the XC response),
      !! so the cap keeps it modest for a large basis, where the extra
      !! columns buy little: the integral evaluation is shared, but each
      !! density's digestion is not. Eight is about 250 MB for HF and 320 MB
      !! for KS at nao = 1000, more for a decontracted basis (the Fock pass's
      !! scratch is sized by the working basis). Right-hand sides beyond it
      !! are solved in further groups of at most this many. 1 solves one
      !! column at a time, the previous behaviour; a value below 1 is read as 1.
   end type trc_cphf_options_t

   type :: trc_cphf_cg_t
      !! Preconditioned CG over a group of right-hand sides at once, one
      !! independent recurrence per column: the same arithmetic, column by
      !! column, as a loop that solves them one after another, with the
      !! matvec left to the caller so that every column still iterating can
      !! be fed to one batched Fock build. Usage: `init`, then per group
      !! `begin`; while `na > 0`, fill `ap(:, :, act(k))` with A p for
      !! k = 1..na (`p` holds each column's search direction) and `advance`;
      !! then `report`; finally `release`. Device arrays (r, z, p, ap,
      !! diagv) are mapped on their own, never the type.
      integer :: nvirt = 0, nocc = 0, nb = 0, nc = 0
      !! The columns the state holds, and those of the current group.
      logical :: started = .false.
      !! Set by `begin`; `advance` before it is an error.
      integer :: na = 0
      !! Columns still iterating; their group-local indices are act(1:na).
      integer :: c0 = 0
      !! First column (of the caller's right-hand sides) of the current group.
      integer :: maxit = 0
      real(dp) :: tol = 0.0_dp
      integer, allocatable :: act(:), it(:)
      logical, allocatable :: broke(:)
      real(dp), allocatable :: rz(:), resid(:)
      real(dp), allocatable :: r(:, :, :), z(:, :, :), p(:, :, :), ap(:, :, :), diagv(:, :)
      !! r, z, p, ap are (nvirt, nocc, nb); diagv (nvirt, nocc).
   contains
      procedure :: init => cg_init
      procedure :: init_diagonal => cg_init_diagonal
      procedure :: begin => cg_begin
      procedure :: advance => cg_advance
      procedure :: report => cg_report
      procedure :: release => cg_release
   end type trc_cphf_cg_t

   type :: trc_cphf_result_t
      logical :: converged = .true.
      integer, allocatable :: iterations(:)   !! CG iterations, one per right-hand side
      character(len=256) :: message = ""
      real(dp), allocatable :: residual(:, :, :)
      !! (nvirt, nocc, right-hand sides), or (stacked rotations, 1, right-hand sides) from
      !! trc_cphf_solve_channels, on the
      !! host, with keep_residual: the -B - A U each
      !! column stopped at, which a property linear in U needs to remove its first-order
      !! error (trc_scf_hess).
   end type trc_cphf_result_t

contains

   subroutine trc_cphf_solve_rhf(b, eri, lp, nao, nocc, nvirt, cmo, eps, ncomp, bvec, u, opts, res)
      !!
      !! RHF CPHF: `ncomp` right-hand sides, solved together (this module's
      !! own header: one CG recurrence per column, the matvecs of the columns
      !! still iterating built in one batched Fock pass, in groups of at most
      !! `opts%max_batch`). `cmo` (nao, nocc + nvirt), `bvec` (nvirt, nocc, ncomp) and `u`
      !! (same shape, overwritten with the solution) must already be
      !! device-resident; `eps` (nocc + nvirt) is host, read once to build the diagonal
      !! preconditioner. `res%iterations(c)` is column c's own count.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: nao, nocc, nvirt, ncomp
      real(dp), intent(in) :: cmo(nao, nocc + nvirt)
      !! Occupied columns 1:nocc, virtual nocc+1:nocc+nvirt, ascending orbital
      !! energy -- trc_scf_driver's own convention.
      real(dp), intent(in) :: eps(nocc + nvirt)
      real(dp), intent(in) :: bvec(nvirt, nocc, ncomp)
      real(dp), intent(inout) :: u(nvirt, nocc, ncomp)
      type(trc_cphf_options_t), intent(in) :: opts
      type(trc_cphf_result_t), intent(out) :: res

      real(dp), allocatable :: d_u(:, :, :), d_ut(:, :), g_u(:, :, :)
      real(dp), allocatable :: temporary_no(:, :), temporary_no2(:, :), work(:)
      type(trc_cphf_cg_t) :: cg
      type(trc_fock_options_t) :: fopts
      integer :: nbmax, c0, nc

      nbmax = max(1, min(opts%max_batch, ncomp))
      allocate (d_u(nao, nao, nbmax), d_ut(nao, nao), g_u(nao, nao, nbmax))
      allocate (temporary_no(nao, nocc), temporary_no2(nao, nocc))
      !$acc enter data create(d_u, d_ut, g_u, temporary_no, temporary_no2)
      if (nbmax > 1) then
         allocate (work(eri%fock_work_size(nbmax)))
         !$acc enter data create(work)
      end if
      ! density_screen off: a trial vector must not drive the screen
      ! (this module's header).
      fopts = trc_fock_options_t(k_scale=1.0_dp, j_scale=1.0_dp, density_screen=.false.)
      call cg%init(nvirt, nocc, nbmax, eps, opts)

      allocate (res%iterations(ncomp))
      res%iterations = 0
      res%converged = .true.
      res%message = ""
      if (opts%keep_residual) allocate (res%residual(nvirt, nocc, ncomp))

      c0 = 1
      do while (c0 <= ncomp)
         nc = min(nbmax, ncomp - c0 + 1)
         call cg%begin(lp, ncomp, bvec, u, c0, nc)
         do while (cg%na > 0)
            call matvec()
            call cg%advance(lp, ncomp, u)
         end do
         call cg%report(res, "cphf", opts%verbose)
         if (opts%keep_residual) then
            !$acc update self(cg%r)
            res%residual(:, :, c0:c0 + nc - 1) = cg%r(:, :, 1:nc)
         end if
         c0 = c0 + nc
      end do

      call cg%release()
      if (nbmax > 1) then
         !$acc exit data delete(work)
         deallocate (work)
      end if
      !$acc exit data delete(d_u, d_ut, g_u, temporary_no, temporary_no2)

   contains

      subroutine matvec()
         !! [A p]_ai = 2 [C_vir^T G[D_p] C_occ]_ai + (e_a-e_i) p_ai for every
         !! active column, D_p the symmetrised AO density this p rotates into
         !! (this module's header): all the D_p, one Fock pass, all the A p.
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
         do k = 1, cg%na
            kk = cg%act(k)
            call lp%gemm_mat(g_u(:, :, k), cmo(:, 1:nocc), temporary_no2)
            call lp%gemm_mat(cmo(:, nocc + 1:nocc + nvirt), temporary_no2, cg%ap(:, :, kk), transa="T", alpha=2.0_dp)
            call cphf_add_diag(nvirt, nocc, cg%diagv, cg%p(:, :, kk), cg%ap(:, :, kk))
         end do
      end subroutine matvec

   end subroutine trc_cphf_solve_rhf

   subroutine cg_init(this, nvirt, nocc, nb, eps, opts)
      !! Size the state for groups of up to `nb` columns, and map it. `eps`
      !! (host, indexed over all orbitals, occupied first) gives the diagonal
      !! preconditioner (e_a - e_i); `opts` the tolerance and iteration cap.
      class(trc_cphf_cg_t), intent(inout) :: this
      integer, intent(in) :: nvirt, nocc, nb
      real(dp), intent(in) :: eps(:)
      type(trc_cphf_options_t), intent(in) :: opts
      real(dp), allocatable :: diagonal(:, :)
      integer :: i, a
      allocate (diagonal(nvirt, nocc))
      do i = 1, nocc
         do a = 1, nvirt
            diagonal(a, i) = eps(nocc + a) - eps(i)
         end do
      end do
      call this%init_diagonal(nvirt, nocc, nb, diagonal, opts)
   end subroutine cg_init

   subroutine cg_init_diagonal(this, nvirt, nocc, nb, diagonal, opts)
      !! `init` for a preconditioner the caller forms (host). The recurrence only sees vectors,
      !! so (nvirt, nocc) may be any shape of them.
      class(trc_cphf_cg_t), intent(inout) :: this
      integer, intent(in) :: nvirt, nocc, nb
      real(dp), intent(in) :: diagonal(nvirt, nocc)
      type(trc_cphf_options_t), intent(in) :: opts
      call this%release()
      this%nvirt = nvirt
      this%nocc = nocc
      this%nb = nb
      this%maxit = opts%max_iteration
      this%tol = opts%conv_residual
      allocate (this%act(nb), this%it(nb), this%broke(nb), this%rz(nb), this%resid(nb))
      allocate (this%r(nvirt, nocc, nb), this%z(nvirt, nocc, nb), this%p(nvirt, nocc, nb), &
                this%ap(nvirt, nocc, nb), this%diagv(nvirt, nocc))
      this%diagv = diagonal
      this%it = 0
      this%broke = .false.
      this%na = 0
      !$acc enter data create(this%r, this%z, this%p, this%ap)
      !$acc enter data copyin(this%diagv)
   end subroutine cg_init_diagonal

   subroutine cg_begin(this, lp, ncomp, bvec, u, c0, nc)
      !! Start columns c0 .. c0+nc-1 of `bvec` (nvirt, nocc, ncomp), device
      !! resident, as the group's columns 1..nc: u = 0, r = -b, z = r/diag,
      !! p = z, and the loop-entry test of each column (`.not. (resid < tol)`,
      !! so a NaN right-hand side starts iterating and is caught by the
      !! breakdown guard of `advance` instead of passing as converged).
      class(trc_cphf_cg_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: ncomp, c0, nc
      real(dp), intent(in) :: bvec(this%nvirt, this%nocc, ncomp)
      real(dp), intent(inout) :: u(this%nvirt, this%nocc, ncomp)
      integer :: k, nv, no
      nv = this%nvirt
      no = this%nocc
      if (nc > this%nb) error stop "trc_cphf: a CG group larger than the state was sized for"
      this%c0 = c0
      this%na = 0
      this%started = .true.
      do k = 1, nc
         call cphf_neg_matrix(nv, no, bvec(:, :, c0 + k - 1), this%r(:, :, k))
         call cphf_zero_matrix(nv, no, u(:, :, c0 + k - 1))
         call cphf_precond_matrix(nv, no, this%diagv, this%r(:, :, k), this%z(:, :, k))
         call cphf_copy_matrix(nv, no, this%z(:, :, k), this%p(:, :, k))
         this%rz(k) = lp%dot_2d(this%r(:, :, k), this%z(:, :, k))
         this%resid(k) = sqrt(lp%dot_2d(this%r(:, :, k), this%r(:, :, k)))
         this%it(k) = 0
         this%broke(k) = .false.
         if (this%it(k) < this%maxit .and. .not. (this%resid(k) < this%tol)) then
            this%na = this%na + 1
            this%act(this%na) = k
         end if
      end do
      this%nc = nc
   end subroutine cg_begin

   subroutine cg_advance(this, lp, ncomp, u)
      !! One CG step for every active column, given `ap` = A p for each
      !! (filled by the caller): that column's own alpha = rz/(p.Ap), its
      !! own beta, residual and iteration count. A column leaves the active
      !! set when its residual drops below tol (converged), at the iteration
      !! cap, or on a breakdown (p.Ap <= 0, or NaN -- NaN > 0 is false): then
      !! it stops BEFORE the update, never falling through to an Inf/NaN alpha
      !! that the residual test could not catch either (trc_cphf_solve_rhf's
      !! old comment, which still holds).
      class(trc_cphf_cg_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: ncomp
      real(dp), intent(inout) :: u(this%nvirt, this%nocc, ncomp)
      integer :: j, k, nn, nv, no, col
      real(dp) :: pap, alpha_cg, beta_cg, rz_old
      if (.not. this%started) error stop "trc_cphf: CG advance before begin"
      nv = this%nvirt
      no = this%nocc
      nn = 0
      do j = 1, this%na
         k = this%act(j)
         col = this%c0 + k - 1
         pap = lp%dot_2d(this%p(:, :, k), this%ap(:, :, k))
         if (.not. (pap > 0.0_dp)) then
            this%broke(k) = .true.
            cycle
         end if
         alpha_cg = this%rz(k)/pap
         call cphf_axpy_matrix(nv, no, alpha_cg, this%p(:, :, k), u(:, :, col))
         call cphf_axpy_matrix(nv, no, -alpha_cg, this%ap(:, :, k), this%r(:, :, k))
         this%resid(k) = sqrt(lp%dot_2d(this%r(:, :, k), this%r(:, :, k)))
         this%it(k) = this%it(k) + 1
         if (this%resid(k) < this%tol) cycle
         call cphf_precond_matrix(nv, no, this%diagv, this%r(:, :, k), this%z(:, :, k))
         rz_old = this%rz(k)
         this%rz(k) = lp%dot_2d(this%r(:, :, k), this%z(:, :, k))
         beta_cg = this%rz(k)/rz_old
         call cphf_combine_p(nv, no, this%z(:, :, k), beta_cg, this%p(:, :, k))
         if (this%it(k) < this%maxit) then
            nn = nn + 1
            this%act(nn) = k
         end if
      end do
      this%na = nn
   end subroutine cg_advance

   subroutine cg_report(this, res, label, verbose)
      !! Copy the finished group's iteration counts into `res%iterations`
      !! and fold its outcome into res%converged and res%message, column by
      !! column in order (so the message is that of the last column that
      !! failed, as when the columns were solved one after another).
      !! `label` ("cphf", "cpks") names the solver in the message and log.
      class(trc_cphf_cg_t), intent(in) :: this
      type(trc_cphf_result_t), intent(inout) :: res
      character(len=*), intent(in) :: label
      logical, intent(in) :: verbose
      integer :: k
      character(len=1024) :: logline
      do k = 1, this%nc
         res%iterations(this%c0 + k - 1) = this%it(k)
         if (this%broke(k)) then
            res%converged = .false.
            res%message = "trc_"//label//": CG breakdown (p^T A p <= 0, or NaN) on a right-hand side"
         else if (.not. (this%resid(k) < this%tol)) then
            res%converged = .false.
            res%message = "trc_"//label//": a right-hand side did not converge"
         end if
         if (verbose) then
            write (logline, "(a,a,i0,a,i0,a,es9.2)") "   ", label//" rhs ", this%c0 + k - 1, ": ", this%it(k), &
               " iterations, residual ", this%resid(k)
            call global_logger%info(trim(logline))
         end if
      end do
   end subroutine cg_report

   subroutine cg_release(this)
      class(trc_cphf_cg_t), intent(inout) :: this
      if (allocated(this%r)) then
         !$acc exit data delete(this%diagv)
         !$acc exit data delete(this%r, this%z, this%p, this%ap)
      end if
      if (allocated(this%act)) deallocate (this%act, this%it, this%broke, this%rz, this%resid)
      if (allocated(this%r)) deallocate (this%r, this%z, this%p, this%ap, this%diagv)
      this%na = 0
      this%nc = 0
      this%started = .false.
   end subroutine cg_release

   subroutine trc_cphf_solve_rhf_fitted(resp, dfjk, lp, bvec, u, opts, res)
      !!
      !! RHF CPHF with the DENSITY-FITTED orbital Hessian: the same equation and PCG as
      !! trc_cphf_solve_rhf, but the operator is (J_fit - K_fit/2)[D_U] from `resp`
      !! (trc_scf_df_response's df_rotation_t). A --df SCF is stationary for the fitted energy,
      !! so a Z-vector or property over that reference must use this operator, not the exact one.
      !! No screening is involved. Convergence, breakdown and NaN handling are as in
      !! trc_cphf_solve_rhf.
      !!
      type(df_rotation_t), intent(inout) :: resp
      type(df_jk_t), intent(in) :: dfjk
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: bvec(:, :, :)
      real(dp), intent(inout) :: u(:, :, :)
      type(trc_cphf_options_t), intent(in) :: opts
      type(trc_cphf_result_t), intent(out) :: res

      real(dp), allocatable :: r(:, :), z(:, :), p(:, :), ap(:, :), diagv(:, :)
      real(dp) :: rz, rz_old, pap, alpha_cg, beta_cg, resid
      integer :: nocc, nvirt, ncomp, it, comp, i, a
      logical :: broke

      nvirt = resp%nvir
      nocc = resp%nocc
      ncomp = size(bvec, 3)
      if (size(bvec, 1) /= nvirt .or. size(bvec, 2) /= nocc) error stop &
         "trc_cphf_solve_rhf_fitted: the right-hand side does not match the response's orbitals"
      allocate (r(nvirt, nocc), z(nvirt, nocc), p(nvirt, nocc), ap(nvirt, nocc), diagv(nvirt, nocc))
      do i = 1, nocc
         do a = 1, nvirt
            diagv(a, i) = resp%eps(nocc + a) - resp%eps(i)
         end do
      end do
      !$acc enter data create(r, z, p, ap)
      !$acc enter data copyin(diagv)

      allocate (res%iterations(ncomp))
      res%converged = .true.
      res%message = ""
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
         do while (it < opts%max_iteration .and. .not. (resid < opts%conv_residual))
            ! [A p] = 2 C_v^T G_fit[D_p] C_o + (e_a - e_i) p
            call resp%apply(dfjk, lp, p, ap)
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
            if (resid < opts%conv_residual) exit
            call cphf_precond_matrix(nvirt, nocc, diagv, r, z)
            rz_old = rz
            rz = lp%dot_2d(r, z)
            beta_cg = rz/rz_old
            call cphf_combine_p(nvirt, nocc, z, beta_cg, p)
         end do
         res%iterations(comp) = it
         if (broke) then
            res%converged = .false.
            res%message = "trc_cphf: CG breakdown (p^T A p <= 0, or NaN) on a right-hand side"
         else if (.not. (resid < opts%conv_residual)) then
            res%converged = .false.
            res%message = "trc_cphf: a right-hand side did not converge"
         end if
         if (opts%verbose) then
            block
               character(len=1024) :: logline
               write (logline, "(a,i0,a,i0,a,es9.2)") &
                  "   cphf (fitted) rhs ", comp, ": ", it, " iterations, residual ", resid
               call global_logger%info(trim(logline))
            end block
         end if
      end do

      !$acc exit data delete(diagv)
      !$acc exit data delete(r, z, p, ap)
   end subroutine trc_cphf_solve_rhf_fitted

   subroutine trc_cphf_solve_uhf(b, eri, lp, nao, noa, nva, nob, nvb, cmo_a, cmo_b, eps_a, eps_b, &
                                 ncomp, bvec_a, bvec_b, u_a, u_b, opts, res)
      !!
      !! trc_cphf_solve_channels for UHF, for right-hand sides and solutions held one array per spin.
      !! `cmo_a`/`cmo_b`, the right-hand sides and the solutions must already be
      !! device-resident; `eps_a`/`eps_b` are host.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: nao, noa, nva, nob, nvb, ncomp
      real(dp), intent(in) :: cmo_a(nao, noa + nva), cmo_b(nao, nob + nvb)
      real(dp), intent(in) :: eps_a(noa + nva), eps_b(nob + nvb)
      real(dp), intent(in) :: bvec_a(nva, noa, ncomp), bvec_b(nvb, nob, ncomp)
      real(dp), intent(inout) :: u_a(nva, noa, ncomp), u_b(nvb, nob, ncomp)
      type(trc_cphf_options_t), intent(in) :: opts
      type(trc_cphf_result_t), intent(out) :: res

      type(trc_cphf_problem_t) :: cp
      real(dp), allocatable :: bs(:, :), us(:, :)
      integer :: na, nb, comp

      na = nva*noa
      nb = nvb*nob
      allocate (cp%orb(2))
      call set_orbitals(cp%orb(1), nao, noa, nva, cmo_a, eps_a)
      call set_orbitals(cp%orb(2), nao, nob, nvb, cmo_b, eps_b)
      allocate (bs(na + nb, ncomp), us(na + nb, ncomp))
      !$acc enter data create(bs, us)
      do comp = 1, ncomp
         if (na > 0) call cphf_copy_matrix(na, 1, bvec_a(1, 1, comp), bs(1, comp))
         if (nb > 0) call cphf_copy_matrix(nb, 1, bvec_b(1, 1, comp), bs(na + 1, comp))
      end do
      call cp%init(eri, nao, max(1, min(opts%max_batch, ncomp)))
      call trc_cphf_solve_channels(b, eri, lp, cp, bs, us, opts, res)
      call cp%release()
      do comp = 1, ncomp
         if (na > 0) call cphf_copy_matrix(na, 1, us(1, comp), u_a(1, 1, comp))
         if (nb > 0) call cphf_copy_matrix(nb, 1, us(na + 1, comp), u_b(1, 1, comp))
      end do
      !$acc exit data delete(bs, us)
      !$acc exit data delete(cp%orb(1)%c, cp%orb(2)%c)
   end subroutine trc_cphf_solve_uhf

   subroutine set_orbitals(orb, nao, nocc, nvirt, cmo, eps)
      !! A copy of resident orbitals as a mapped trc_cphf_orbitals_t.
      type(trc_cphf_orbitals_t), intent(inout) :: orb
      integer, intent(in) :: nao, nocc, nvirt
      real(dp), intent(in) :: cmo(nao, nocc + nvirt), eps(nocc + nvirt)
      orb%nocc = nocc
      orb%nvirt = nvirt
      allocate (orb%c(nao, nocc + nvirt))
      allocate (orb%eps, source=eps)
      !$acc enter data create(orb%c)
      call cphf_copy_matrix(nao, nocc + nvirt, cmo, orb%c)
   end subroutine set_orbitals

   subroutine trc_cphf_solve_channels(b, eri, lp, cp, bvec, u, opts, res)
      !!
      !! The coupled-perturbed equations of a closed shell (one element of cp%orb) or of two spins. Each
      !! column of `bvec` and `u` stacks the spins' (nvirt, nocc) rotations, one vector to the CG because
      !! the matvec couples them (this module's header). Batched as trc_cphf_solve_rhf, in
      !! groups of cp%nb. A spin may have no occupied or no virtual orbitals.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_cphf_problem_t), intent(inout) :: cp
      !! With its buffers made (`init`).
      real(dp), intent(in), contiguous :: bvec(:, :)
      real(dp), intent(inout), contiguous :: u(:, :)
      !! (rotations over the spins, right-hand sides), device-resident.
      type(trc_cphf_options_t), intent(in) :: opts
      !! max_batch is not read: cp%nb is the batch.
      type(trc_cphf_result_t), intent(out) :: res

      real(dp), allocatable :: diagonal(:, :)
      real(dp), allocatable :: scale(:)
      !! What each active column's trial density is divided by (cphf_screen_scale), one without the
      !! density screen.
      type(trc_cphf_cg_t) :: cg
      integer :: ncomp, c0, nc, nov, i, a, s, n

      ncomp = size(bvec, 2)
      nov = 0
      do s = 1, size(cp%orb)
         nov = nov + cp%orb(s)%nvirt*cp%orb(s)%nocc
      end do
      allocate (res%iterations(ncomp))
      res%iterations = 0
      res%converged = .true.
      res%message = ""
      if (opts%keep_residual) allocate (res%residual(nov, 1, ncomp))
      if (nov == 0) return

      allocate (diagonal(nov, 1), scale(cp%nb))
      n = 0
      do s = 1, size(cp%orb)
         do i = 1, cp%orb(s)%nocc
            do a = 1, cp%orb(s)%nvirt
               n = n + 1
               diagonal(n, 1) = cp%orb(s)%eps(cp%orb(s)%nocc + a) - cp%orb(s)%eps(i)
            end do
         end do
      end do
      call cg%init_diagonal(nov, 1, cp%nb, diagonal, opts)

      c0 = 1
      do while (c0 <= ncomp)
         nc = min(cp%nb, ncomp - c0 + 1)
         call cg%begin(lp, ncomp, bvec, u, c0, nc)
         do while (cg%na > 0)
            call matvec()
            call cg%advance(lp, ncomp, u)
         end do
         call cg%report(res, "cphf", opts%verbose)
         if (opts%keep_residual) then
            !$acc update self(cg%r)
            res%residual(:, :, c0:c0 + nc - 1) = cg%r(:, :, 1:nc)
         end if
         c0 = c0 + nc
      end do

      call cg%release()

   contains

      subroutine matvec()
         !! A p for every active column.
         integer :: k, kk
         scale = 1.0_dp
         if (cp%density_screen .and. .not. allocated(cp%fit)) then
            do k = 1, cg%na
               scale(k) = cphf_screen_scale(sqrt(lp%dot_2d(cg%p(:, :, cg%act(k)), cg%p(:, :, cg%act(k)))), &
                                            eri%thresh, opts%conv_residual)
            end do
         end if
         call cp%apply(b, eri, lp, cg%act(1:cg%na), scale, cg%p, cg%ap)
         do k = 1, cg%na
            kk = cg%act(k)
            call cphf_add_diag(nov, 1, cg%diagv, cg%p(:, :, kk), cg%ap(:, :, kk))
         end do
      end subroutine matvec

   end subroutine trc_cphf_solve_channels

   pure real(dp) function cphf_screen_scale(pnorm, thresh, tol) result(scale)
      !! The divisor of a search direction of norm `pnorm` before a density-screened build. One, the
      !! direction at its own size, while the integral threshold is at most SCREEN_MARGIN*tol. A
      !! looser threshold divides by less, down to the norm itself, which makes the screen's error
      !! relative to the direction. Always the own size, at a threshold of 1e-6 and tol = 1e-5,
      !! diverges for acetate/6-31G and takes 41 iterations for 7 on water/d-aug-cc-pVDZ.
      real(dp), intent(in) :: pnorm, thresh, tol
      real(dp), parameter :: SCREEN_MARGIN = 1.0e-5_dp
      scale = 1.0_dp
      if (thresh > SCREEN_MARGIN*tol) scale = min(1.0_dp, max(pnorm, SCREEN_MARGIN*tol/thresh))
      if (.not. (scale > 0.0_dp)) scale = 1.0_dp
   end function cphf_screen_scale

   subroutine potential_init(this, eri, nao, nb)
      class(trc_cphf_problem_t), intent(inout) :: this
      type(trc_eri_t), intent(in) :: eri
      integer, intent(in) :: nao, nb
      integer :: nspin
      nspin = size(this%orb)
      this%nao = nao
      this%nb = nb
      this%nspin = nspin
      this%nov = sum(this%orb%nocc*this%orb%nvirt)
      allocate (this%d(nao, nao, nb, nspin), this%g(nao, nao, nb, nspin))
      allocate (this%half(nao, max(1, maxval(this%orb%nocc))), this%dt(nao, nao))
      if (allocated(this%fit)) then
         allocate (this%work(1))
         call this%fit%init(this%orb(1)%nocc, nb)
      else
         allocate (this%work(eri%fock_work_size(nb)))
      end if
      if (this%exchange%lr /= 0.0_dp) then
         allocate (this%glr(nao, nao, nb))
      else
         allocate (this%glr(1, 1, 1))
      end if
      !$acc enter data create(this%d, this%g, this%glr, this%work, this%half, this%dt)
   end subroutine potential_init

   subroutine potential_release(this)
      class(trc_cphf_problem_t), intent(inout) :: this
      if (.not. allocated(this%d)) return
      !$acc exit data delete(this%d, this%g, this%glr, this%work, this%half, this%dt)
      deallocate (this%d, this%g, this%glr, this%work, this%half, this%dt)
      if (allocated(this%fit)) call this%fit%release()
   end subroutine potential_release

   subroutine potential_rotation_density(this, lp, s, alpha, x, beta, d)
      !! d := beta d + alpha (C_vir x C_occ^T + transpose), one spin's density of its rotations x. Leaves
      !! alpha C_vir x in `half`.
      class(trc_cphf_problem_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: s
      real(dp), intent(in) :: alpha, beta
      real(dp), intent(in) :: x(*)
      real(dp), intent(inout) :: d(this%nao, this%nao)
      integer :: n, no, nv
      n = this%nao
      no = this%orb(s)%nocc
      nv = this%orb(s)%nvirt
      if (no*nv == 0) then
         if (beta == 0.0_dp) call cphf_zero_matrix(n, n, d)
         return
      end if
      call lp%gemm("N", "N", n, no, nv, alpha, this%orb(s)%c(:, no + 1:no + nv), n, x, nv, 0.0_dp, this%half, n)
      if (beta == 0.0_dp) then
         call lp%gemm("N", "T", n, n, no, 1.0_dp, this%half, n, this%orb(s)%c, n, 0.0_dp, this%dt, n)
         call lp%transpose(n, n, this%dt, n, d, n)
         call cphf_axpy_matrix(n, n, 1.0_dp, this%dt, d)
      else
         call lp%gemm("N", "T", n, n, no, 1.0_dp, this%half, n, this%orb(s)%c, n, beta, d, n)
         call lp%gemm("N", "T", n, n, no, 1.0_dp, this%orb(s)%c, n, this%half, n, 1.0_dp, d, n)
      end if
   end subroutine potential_rotation_density

   subroutine potential_apply(this, b, eri, lp, cols, scale, x, ax)
      !! The two-electron part of A x for the columns `cols` of x, at most `nb`, into the same columns of ax: the
      !! trial densities, their potentials, and each spin's occupied-virtual block.
      class(trc_cphf_problem_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: cols(:)
      real(dp), intent(in) :: scale(:)
      !! What each trial density is divided by for the pass, and its potential multiplied by after it.
      real(dp), intent(in) :: x(this%nov, *)
      real(dp), intent(inout) :: ax(this%nov, *)
      !! Each column stacks the spins' (nvirt, nocc) rotations. Device-resident.
      integer :: s, k, no, nv, n, ov0
      n = this%nao
      ov0 = 0
      do s = 1, this%nspin
         do k = 1, size(cols)
            call this%rotation_density(lp, s, 2.0_dp/(this%nspin*scale(k)), x(ov0 + 1, cols(k)), 0.0_dp, this%d(:, :, k, s))
            if (allocated(this%fit)) call cphf_copy_matrix(n, this%orb(s)%nocc, this%half, this%fit%y(:, :, k))
         end do
         ov0 = ov0 + this%orb(s)%nocc*this%orb(s)%nvirt
      end do
      call this%build(b, eri, lp, size(cols))
      ov0 = 0
      do s = 1, this%nspin
         no = this%orb(s)%nocc
         nv = this%orb(s)%nvirt
         if (no*nv == 0) cycle
         do k = 1, size(cols)
            call lp%gemm("N", "N", n, no, n, 1.0_dp, this%g(:, :, k, s), n, this%orb(s)%c, n, 0.0_dp, this%half, n)
            if (allocated(this%fit)) call cphf_axpy_matrix(n, no, 1.0_dp, this%fit%kc(:, :, k), this%half)
            call lp%gemm("T", "N", nv, no, n, scale(k), this%orb(s)%c(:, no + 1:no + nv), n, this%half, n, 0.0_dp, &
                         ax(ov0 + 1, cols(k)), nv)
         end do
         ov0 = ov0 + no*nv
      end do
      call lp%sync()
   end subroutine potential_apply

   subroutine potential_build(this, b, eri, lp, n)
      !! g from the first n densities of d, unscreened by them (this module's header) unless
      !! `density_screen` is set.
      class(trc_cphf_problem_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n
      integer :: k
      if (this%nspin == 2) then
         do k = 1, n
            call cphf_sum_difference(this%nao, 1.0_dp, this%d(:, :, k, 1), this%d(:, :, k, 2))
         end do
      end if
      if (allocated(this%fit)) then
         call this%fit%build(lp, this%orb(1)%c, n, this%d, this%g)
      else
         call exchange_pass(this, b, eri, n, 1, 1.0_dp)
      end if
      if (this%nspin == 2) then
         call exchange_pass(this, b, eri, n, 2, 0.0_dp)
         do k = 1, n
            call cphf_sum_difference(this%nao, 1.0_dp, this%g(:, :, k, 1), this%g(:, :, k, 2))
            call cphf_sum_difference(this%nao, 0.5_dp, this%d(:, :, k, 1), this%d(:, :, k, 2))
         end do
      end if
      if (allocated(this%kernel)) call this%kernel%add(b, lp, n, this%d, this%g)
      if (allocated(this%solvent)) call this%solvent%add(b, lp, n, this%d, this%g)
   end subroutine potential_build

   subroutine exchange_pass(this, b, eri, n, s, j_scale)
      !! g(:, :, :, s) = j_scale J[d] - (exact exchange of d)/2 for d = d(:, :, :, s).
      type(trc_cphf_problem_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      integer, intent(in) :: n, s
      real(dp), intent(in) :: j_scale
      integer :: k, engine
      ! The screen must not change which engine forms J: MD J takes one density at a time, and
      ! sharing the quartets between the columns is worth more. So: what an unscreened build picks.
      engine = TRC_J_ENGINE_AUTO
      if (this%density_screen .and. this%exchange%full /= 0.0_dp .and. .not. eri%has_f) engine = TRC_J_ENGINE_BINS
      if (j_scale /= 0.0_dp .or. this%exchange%full /= 0.0_dp) then
         call eri%fock_resident_many_lent(b, n, this%d(:, :, :, s), this%g(:, :, :, s), &
                                          trc_fock_options_t(j_scale=j_scale, k_scale=this%exchange%full, j_engine=engine, &
                                                             density_screen=this%density_screen), this%work)
      else
         do k = 1, n
            call cphf_zero_matrix(this%nao, this%nao, this%g(:, :, k, s))
         end do
      end if
      if (this%exchange%lr == 0.0_dp) return
      call eri%fock_resident_many_lent(b, n, this%d(:, :, :, s), this%glr, &
                                       trc_fock_options_t(j_scale=0.0_dp, k_scale=this%exchange%lr, &
                                                          omega=this%exchange%omega, density_screen=this%density_screen), this%work)
      do k = 1, n
         call cphf_axpy_matrix(this%nao, this%nao, 1.0_dp, this%glr(:, :, k), this%g(:, :, k, s))
      end do
   end subroutine exchange_pass

   subroutine cphf_sum_difference(n, alpha, x, y)
      !! (x, y) := alpha (x + y, x - y)
      integer, intent(in) :: n
      real(dp), intent(in) :: alpha
      real(dp), intent(inout) :: x(n, n), y(n, n)
      integer :: i, j
      real(dp) :: t
      do concurrent(j=1:n, i=1:n) local(t)
         t = x(i, j)
         x(i, j) = alpha*(t + y(i, j))
         y(i, j) = alpha*(t - y(i, j))
      end do
   end subroutine cphf_sum_difference

   recursive subroutine trc_scf_polarizability_rhf(b, pl, eri, nocc, cmo, eps, alpha, opts, res, la)
      !!
      !! Static dipole polarizability, RHF: alpha_xy = -2 [sum_ai mu^x_ai U^y_ai + sum_ai mu^y_ai
      !! U^x_ai] (symmetrised), with U solving (e_a - e_i) U^y + [A U^y] = -mu^y. A static field
      !! adds no AO-basis response, so the right-hand side is just the occ-virt dipole block.
      !! `cmo` and `eps` are the host arrays trc_scf_run returns. `pl` and `eri` are built on the
      !! same basis `b`, not necessarily the one trc_scf_run used internally.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      integer, intent(in) :: nocc
      real(dp), intent(in) :: cmo(b%nao, b%nao), eps(b%nao)
      real(dp), intent(out) :: alpha(3, 3)
      type(trc_cphf_options_t), intent(in) :: opts
      type(trc_cphf_result_t), intent(out) :: res
      type(trc_linalg_t), intent(inout), optional :: la
      !! The caller's handles; absent, made and released for this call.

      real(dp), allocatable :: mmat(:, :, :), temporary(:, :), bvec(:, :, :), u(:, :, :)
      integer :: nao, nvirt, x, y
      character(len=:), allocatable :: reason

      reason = integrals_multipole_lmax_refusal(b)
      if (len(reason) > 0) then
         call cphf_refuse_polarizability(reason, alpha, res)
         return
      end if
      nao = b%nao
      nvirt = nao - nocc
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(nao)
            call trc_scf_polarizability_rhf(b, pl, eri, nocc, cmo, eps, alpha, opts, res, la_local)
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

      call trc_cphf_solve_rhf(b, eri, la, nao, nocc, nvirt, cmo, eps, 3, bvec, u, opts, res)

      ! alpha_xy = -2 [sum_ai mu^x_ai U^y_ai + sum_ai mu^y_ai U^x_ai], the
      ! symmetrised form pyscf's rhf.polarizability computes (e2 + e2^T):
      ! a not-fully-converged CG residual breaks mu^x.U^y = mu^y.U^x, so
      ! the symmetrised sum is needed to cancel that asymmetry, not just
      ! a cosmetic average.
      do y = 1, 3
         do x = 1, 3
            alpha(x, y) = -2.0_dp*(la%dot_2d(bvec(:, :, x), u(:, :, y)) + la%dot_2d(bvec(:, :, y), u(:, :, x)))
         end do
      end do

      !$acc exit data delete(cmo, mmat, temporary, bvec, u)
      deallocate (mmat, temporary, bvec, u)
   end subroutine trc_scf_polarizability_rhf

   recursive subroutine trc_scf_polarizability_uhf(b, pl, eri, noa, nob, cmo_a, cmo_b, eps_a, eps_b, alpha, opts, &
                                                   res, la)
      !!
      !! Static dipole polarizability, UHF: alpha_xy = -sum_s sum_ai mu^x_ai,s
      !! U^y_ai,s -- the sum over both spin channels already carries RHF's
      !! factor of 2 (one identical contribution per spin there; two distinct
      !! ones, each counted once, here).
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      integer, intent(in) :: noa, nob
      real(dp), intent(in) :: cmo_a(b%nao, b%nao), cmo_b(b%nao, b%nao), eps_a(b%nao), eps_b(b%nao)
      real(dp), intent(out) :: alpha(3, 3)
      type(trc_cphf_options_t), intent(in) :: opts
      type(trc_cphf_result_t), intent(out) :: res
      type(trc_linalg_t), intent(inout), optional :: la
      !! The caller's handles; absent, made and released for this call.

      real(dp), allocatable :: mmat(:, :, :), temporary_a(:, :), temporary_b(:, :)
      real(dp), allocatable :: bvec_a(:, :, :), bvec_b(:, :, :), u_a(:, :, :), u_b(:, :, :)
      integer :: nao, nva, nvb, x, y
      character(len=:), allocatable :: reason

      reason = integrals_multipole_lmax_refusal(b)
      if (len(reason) > 0) then
         call cphf_refuse_polarizability(reason, alpha, res)
         return
      end if
      nao = b%nao
      nva = nao - noa
      nvb = nao - nob
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(nao)
            call trc_scf_polarizability_uhf(b, pl, eri, noa, nob, cmo_a, cmo_b, eps_a, eps_b, alpha, opts, res, &
                                            la_local)
            call la_local%release()
         end block
         return
      end if

      allocate (mmat(nao, nao, TRC_NMULT))
      call trc_multipoles(b, pl, [0.0_dp, 0.0_dp, 0.0_dp], mmat)

      allocate (temporary_a(nao, noa), temporary_b(nao, nob))
      allocate (bvec_a(nva, noa, 3), bvec_b(nvb, nob, 3), u_a(nva, noa, 3), u_b(nvb, nob, 3))
      !$acc enter data copyin(cmo_a, cmo_b, mmat) create(temporary_a, temporary_b, bvec_a, bvec_b, u_a, u_b)
      do x = 1, 3
         call la%gemm_mat(mmat(:, :, x), cmo_a(:, 1:noa), temporary_a)
         call la%gemm_mat(cmo_a(:, noa + 1:nao), temporary_a, bvec_a(:, :, x), transa="T")
         call la%gemm_mat(mmat(:, :, x), cmo_b(:, 1:nob), temporary_b)
         call la%gemm_mat(cmo_b(:, nob + 1:nao), temporary_b, bvec_b(:, :, x), transa="T")
      end do

      call trc_cphf_solve_uhf(b, eri, la, nao, noa, nva, nob, nvb, cmo_a, cmo_b, eps_a, eps_b, &
                              3, bvec_a, bvec_b, u_a, u_b, opts, res)

      ! alpha_xy = -[sum_s sum_ai mu^x_ai,s U^y_ai,s + (x<->y)] -- pyscf's
      ! uhf.polarizability e2 + e2^T; see trc_scf_polarizability_rhf's own
      ! comment on why the symmetrised form, not the bare one, is right.
      do y = 1, 3
         do x = 1, 3
            alpha(x, y) = -(la%dot_2d(bvec_a(:, :, x), u_a(:, :, y)) + la%dot_2d(bvec_b(:, :, x), u_b(:, :, y)) + &
                            la%dot_2d(bvec_a(:, :, y), u_a(:, :, x)) + la%dot_2d(bvec_b(:, :, y), u_b(:, :, x)))
         end do
      end do

      !$acc exit data delete(cmo_a, cmo_b, mmat, temporary_a, temporary_b, bvec_a, bvec_b, u_a, u_b)
      deallocate (mmat, temporary_a, temporary_b, bvec_a, bvec_b, u_a, u_b)
   end subroutine trc_scf_polarizability_uhf

   subroutine cphf_refuse_polarizability(reason, alpha, res)
      !! A polarizability that cannot run: unconverged, the reason in
      !! `res%message`, alpha zero, one zero iteration count per field axis.
      character(len=*), intent(in) :: reason
      real(dp), intent(out) :: alpha(3, 3)
      type(trc_cphf_result_t), intent(inout) :: res
      res%converged = .false.
      res%message = reason
      allocate (res%iterations(3))
      res%iterations = 0
      alpha = 0.0_dp
   end subroutine cphf_refuse_polarizability

   subroutine trc_scf_polarizability(b, pl, eri, nalpha, nbeta, res_scf, alpha, opts, res, la)
      !!
      !! Dispatch on `res%nspin`: the one entry point a caller holding a
      !! converged `trc_scf_result_t` needs. `nalpha`/`nbeta` are the same
      !! electron counts the SCF run itself took -- trc_scf_result_t does not
      !! carry them (trc_scf_driver.F90's own `cfg%nocc` is private to that
      !! run), so the caller passes them again, exactly as scf_rimp2.F90 does
      !! for `trc_rimp2_run`'s `nocc`.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      integer, intent(in) :: nalpha, nbeta
      type(trc_scf_result_t), intent(in) :: res_scf
      real(dp), intent(out) :: alpha(3, 3)
      type(trc_cphf_options_t), intent(in) :: opts
      type(trc_cphf_result_t), intent(out) :: res
      type(trc_linalg_t), intent(inout), optional :: la

      if (res_scf%nspin == 1) then
         call trc_scf_polarizability_rhf(b, pl, eri, nalpha, res_scf%cmo(:, :, 1), res_scf%eps(:, 1), &
                                         alpha, opts, res, la)
      else
         call trc_scf_polarizability_uhf(b, pl, eri, nalpha, nbeta, res_scf%cmo(:, :, 1), res_scf%cmo(:, :, 2), &
                                         res_scf%eps(:, 1), res_scf%eps(:, 2), alpha, opts, res, la)
      end if
   end subroutine trc_scf_polarizability

   subroutine cphf_zero_matrix(m, n, a)
      !! ----------------------------------------------------------------------
      !! Explicit-shape elementwise helpers shared by the RHF/UHF CG loops
      !! above: never touching anything but their own dummies, so each is a
      !! legal `do concurrent` body on its own -- see trc_scf_fock.F90's own
      !! header for why that split matters on the GPU build.
      !! ----------------------------------------------------------------------
      !! One flat index, here and in the helpers below: a stacked vector comes in with n = 1, and
      !! nvfortran 26.5 has skipped the last outer slice of a two-index loop with a small n.
      integer, intent(in) :: m, n
      real(dp), intent(inout) :: a(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         a(i) = 0.0_dp
      end do
   end subroutine cphf_zero_matrix

   subroutine cphf_copy_matrix(m, n, a, c)
      integer, intent(in) :: m, n
      real(dp), intent(in) :: a(int(m, int64)*n)
      real(dp), intent(inout) :: c(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         c(i) = a(i)
      end do
   end subroutine cphf_copy_matrix

   subroutine cphf_neg_matrix(m, n, a, c)
      integer, intent(in) :: m, n
      real(dp), intent(in) :: a(int(m, int64)*n)
      real(dp), intent(inout) :: c(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         c(i) = -a(i)
      end do
   end subroutine cphf_neg_matrix

   subroutine cphf_add_matrix(m, n, a, bb, c)
      integer, intent(in) :: m, n
      real(dp), intent(in) :: a(int(m, int64)*n), bb(int(m, int64)*n)
      real(dp), intent(inout) :: c(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         c(i) = a(i) + bb(i)
      end do
   end subroutine cphf_add_matrix

   subroutine cphf_axpy_matrix(m, n, alpha, x, y)
      !! y := y + alpha*x
      integer, intent(in) :: m, n
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: x(int(m, int64)*n)
      real(dp), intent(inout) :: y(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         y(i) = y(i) + alpha*x(i)
      end do
   end subroutine cphf_axpy_matrix

   subroutine cphf_precond_matrix(m, n, diagv, r, z)
      !! z := r / diagv, the diagonal (e_a-e_i) preconditioner.
      integer, intent(in) :: m, n
      real(dp), intent(in) :: diagv(int(m, int64)*n), r(int(m, int64)*n)
      real(dp), intent(inout) :: z(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         z(i) = r(i)/diagv(i)
      end do
   end subroutine cphf_precond_matrix

   subroutine cphf_combine_p(m, n, z, beta, p)
      !! p := z + beta*p
      integer, intent(in) :: m, n
      real(dp), intent(in) :: beta
      real(dp), intent(in) :: z(int(m, int64)*n)
      real(dp), intent(inout) :: p(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         p(i) = z(i) + beta*p(i)
      end do
   end subroutine cphf_combine_p

   subroutine cphf_add_diag(m, n, diagv, pin, apout)
      !! apout := apout + diagv * pin (elementwise)
      integer, intent(in) :: m, n
      real(dp), intent(in) :: diagv(int(m, int64)*n), pin(int(m, int64)*n)
      real(dp), intent(inout) :: apout(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         apout(i) = apout(i) + diagv(i)*pin(i)
      end do
   end subroutine cphf_add_diag

end module trc_cphf
