module trc_scf_hess
   !!
   !! The analytic nuclear Hessian of a converged Hartree-Fock or Kohn-Sham energy, restricted
   !! closed-shell or unrestricted, with exact four-centre integrals or, for a closed shell, with density-fitted ones.
   !! Pople, Krishnan, Schlegel and Binkley, Int. J. Quantum Chem. Symp. 13, 225 (1979); the working equations below are for
   !! real orbitals.
   !!
   !! With W the energy-weighted density, F^x the Fock matrix's derivative at fixed density,
   !! and G[X] = J[X] - K[X]/2:
   !!
   !!   E^xy = V_nn^xy + Tr D h^xy - Tr W S^xy + 1/2 Tr D G^xy[D]          (skeleton)
   !!        + 4 U^y.B^x - 2 S^y_oo.F^x_oo - 2 S^x_oo.(F^y + G[D^y])_oo
   !!        + 4 Tr S^x_oo e S^y_oo                                        (response)
   !!
   !!   D^x = -2 C_o S^x_oo C_o^T,   B^x_ai = F^x_ai - S^x_ai e_i + G[D^x]_ai,   A U^x = -B^x
   !!
   !! with A trc_cphf's orbital Hessian. The solver stops at a residual r^x = -B^x - A U^x that
   !! is not zero, and U.B is linear in it. Subtracting 4 U^x.r^y makes the result stationary in U, so
   !! the error is of second order: formamide/6-31G* is at 2e-8 Eh/Bohr^2 with residuals of
   !! 1e-4 and at 1e-9 with 1e-5, where the plain formula needs three to four decades more. The response
   !! then folds into two symmetrised products of one matrix of columns each,
   !!
   !!   R + R^T,  R^xy = 2 U^x.(B - r)^y - 2 S^x_oo.Q^y,
   !!   Q^y_ij = F^y_ij + G[D^y]_ij/2 - (e_i + e_j) S^y_ij/2.
   !!
   !! The iterations can use looser integrals than the result. With G~ the looser G, A~ U^x = -B~^x
   !! is solved, and then one pass at the SCF's threshold gives G[P^x], P^x = D^x + D_U the whole first-order
   !! density, and from it the true residual r^x = -b^x - G[P^x]_ai - (e_a - e_i) U^x_ai, b^x = F^x_ai - S^x_ai e_i. If
   !! that is too large it is solved for again. G is symmetric, 4 U^y.G[D^x] = -2 S^x_oo.G[D_U^y]_oo, so
   !! the pass that checks U also serves the assembly, and G[D^x] alone is never needed at full precision:
   !!
   !!   R^xy = 2 U^x.(b - r)^y - 2 S^x_oo.Q^y,   Q^y_ij = F^y_ij + G[P^y]_ij/2 - (e_i + e_j) S^y_ij/2.
   !!
   !! Unrestricted, every matrix above has a spin, G_s[X] = J[X_a + X_b] - K[X_s], D^x_s =
   !! -C_o S^x_oo C_o^T, and the response is the sum over the spins with 1 for each 2 of R. A column
   !! stacks the two spins, so the products are the same. The two-electron skeleton and F^x_s
   !! need no integrals of their own: in T = D_a + D_b and M = D_a - D_b,
   !!
   !!   sum_s Tr D_s K[D_s] = (Tr T K[T] + Tr M K[M])/2,   F_s = (J[T] - K[T]/2) +- (-K[M]/2),
   !!
   !! the closed-shell kernels on T and then, exchange only, on M.
   !!
   !! Kohn-Sham: K is scaled by the functional's exact exchange, a range-separated one adds a pass
   !! over erf(omega r12)/r12, and the functional adds its second derivatives to the skeleton, to
   !! F^x and to G[D^x] (trc_xc_hess).
   !!
   !! In a polarisable continuum the solvation energy adds to the skeleton, to F^x and to G[X]
   !! (trc_scf_hess_pcm).
   !!
   !! Density-fitted: the two-electron skeleton and F^x come from trc_df_hess, G[X] from trc_cphf_fit. The
   !! rest is the same.
   !!
   !! Work and memory. The perturbations are taken in batches of atoms. A batch holds its
   !! F^x (3 matrices per atom) on the device, transforms them, solves the CPHF equations for
   !! its columns and leaves U, B - r, S_oo and Q on the host: 2 nvirt nocc + 2 nocc^2 doubles
   !! per column, and nothing of size nao^2 per column outlives its batch. The batch follows
   !! from the free device memory (choose_batch).
   !!
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cphf_fit, only: trc_cphf_fit_t
   use trc_cphf, only: trc_cphf_options_t, trc_cphf_result_t, trc_cphf_solve_channels, &
                       trc_cphf_orbitals_t, trc_cphf_problem_t
   use trc_cphf_shared, only: trc_cphf_space_t, SCREEN_ERROR
   use trc_decontract, only: trc_decontract_options_t, decon_t
   use trc_df_hess, only: trc_df_hess_t, trc_df_hess_refusal
   use trc_device_memory, only: device_memory_free_bytes
   use trc_ecp_hess, only: trc_ecp_hess_skeleton, trc_ecp_hess_matrices, trc_ecp_hess_refusal, trc_ecp_hess_bytes
   use trc_ecp_types, only: trc_ecp_t
   use trc_eri, only: trc_eri_t, trc_fock_options_t
   use trc_error, only: error_t, ERROR_VALIDATION, ERROR_GENERIC
   use trc_scf_context, only: trc_grid_cache_t
   use trc_scf_hess_pcm, only: trc_hess_continuum_t, trc_hess_pcm_t
   use trc_hess_integrals, only: trc_hess_operator_t, hess_integrals_one_electron, hess_integrals_two_electron, &
                                 hess_integrals_core_matrices, hess_integrals_fock_matrices, TRC_HESS_LMAX
   use trc_linalg, only: trc_linalg_t
   use trc_sph, only: sph_mo_to_cart
   use trc_scf_df, only: df_jk_t
   use trc_step_table, only: step_table_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_is_double_hybrid
   use trc_xc_hess, only: trc_xc_hess_t
   implicit none
   private
   public :: SCF_HESS_MEMORY_SHARE, SCF_HESS_MEMORY_RESERVE
   public :: trc_hess_options_t, trc_hess_orbitals_t, trc_hess_fitted_t, trc_hess_result_t, scf_hess_nuclear_repulsion
   public :: trc_scf_hessian_rhf, trc_scf_hessian_uhf, trc_scf_hessian_ks, trc_scf_hessian_fitted
   public :: scf_hess_expand_orbitals, scf_hess_column_products
   ! The two above serve the RI-MP2 Hessian too (trc_rimp2_hess).

   type :: trc_hess_options_t
      real(dp) :: eri_thresh = 1.0e-10_dp
      !! The SCF's integral threshold.
      type(trc_decontract_options_t) :: decontract
      !! The SCF's split policy for general contractions.
      type(trc_ecp_t) :: ecp
      !! The effective core potential in the SCF's core Hamiltonian, if any.
      type(trc_hess_continuum_t) :: continuum
      !! The polarisable continuum the SCF ran in, if any.
      real(dp) :: conv_residual = 1.0e-5_dp
      !! The CPHF residual norm each perturbation is solved to; the Hessian's error is
      !! quadratic in it (module header).
      integer :: max_iteration = 100
      integer :: atom_batch = 0
      !! Atoms whose derivative Fock matrices are held at once. 0: TRC_HESS_ATOM_BATCH if
      !! set, else what the device's free memory holds.
      integer :: cphf_batch = 0
      !! Densities per pass over the integrals, in the CPHF matvecs and in G[D^x]. 0: up to
      !! CPHF_BATCH_MAX, fewer if the device memory asks for it.
      logical :: shared_space = .true.
      !! Solve the CPHF equations of a batch in one space (trc_cphf_shared), where the device memory holds
      !! one. Otherwise one by one.
      real(dp) :: inner_threshold = 1.0e-8_dp
      !! With the shared space and the density screen: the integral threshold the CPHF iterations start with,
      !! where that is looser than eri_thresh. They finish at eri_thresh, and so is the residual the
      !! solution is accepted by (module header). 0: iterate at eri_thresh throughout. One GH200, HF, the whole
      !! Hessian at 0, 1e-8 and 1e-7: 53, 48 and 51 s (decaglycine/6-31G*), 297, 230 and 246 s (a 123-atom silica
      !! slice/6-31G). One equation at a time takes 76 and 379 s.
      logical :: density_screen = .true.
      !! Screen the integrals of the CPHF matvecs and of G[D^x] by the densities.
      !! TRC_HESS_DENSITY_SCREEN=0 or 1 overrides it.
      logical :: keep_response = .false.
      !! Return the CPHF solutions in trc_hess_result_t%u, and a closed shell's F^x and potentials in %fx and %gx.
      logical :: verbose = .false.
      !! Log the timing table, at PERFORMANCE.
      integer :: df_aux_block = 0, df_occ_block = 0
      !! Over a density-fitted reference, the auxiliary functions and the occupied orbitals on the
      !! device at a time. 0: from its free memory.
   end type trc_hess_options_t

   type :: trc_hess_orbitals_t
      !! The converged orbitals, on the host. One spin index: a closed shell. Two: unrestricted.
      integer, allocatable :: nocc(:)
      !! (spins) occupied orbitals, the lowest. One of two may be zero.
      real(dp), allocatable :: c(:, :, :)
      !! (basis functions, orbitals, spins) in the SCF's own space (spherical or Cartesian),
      !! ascending energies. Fewer orbitals than functions when the SCF dropped linear dependencies.
      real(dp), allocatable :: eps(:, :)
      !! (orbitals, spins)
   end type trc_hess_orbitals_t

   type, extends(trc_hess_orbitals_t) :: trc_hess_fitted_t
      !! A closed-shell reference with density-fitted integrals (--df).
      type(trc_xc_functional_t) :: func
      !! Without kernels: Hartree-Fock.
      type(trc_basis_t) :: aux
      !! The fitting basis, on the orbital basis' atoms.
   end type trc_hess_fitted_t

   type :: trc_hess_result_t
      real(dp), allocatable :: hess(:, :)
      !! (3 natm, 3 natm) Eh/Bohr^2, x, y, z of atom 1 first. Not allocated after an error.
      real(dp), allocatable :: u(:, :)
      !! With keep_response: (rotations, 3 natm) U_ai of dC_i = sum_a C_a U_ai + ..., alpha's
      !! (nvirt, nocc) and then beta's.
      real(dp), allocatable :: fx(:, :)
      !! With keep_response and one spin: (orbitals^2, 3 natm) the derivative of the MO Fock matrix at fixed
      !! coefficients, C^T F^x C over all orbitals.
      real(dp), allocatable :: gx(:, :)
      !! The same of the potential of the density's whole derivative, C^T G[D^x + D_U] C. Only where the solve
      !! ends with those potentials (inner_threshold); otherwise not allocated.
      integer :: atom_batch = 0
      !! The atoms per batch used.
      integer :: max_iterations = 0
      !! The slowest perturbation's CPHF iterations.
      real(dp) :: first_threshold = 0.0_dp
      !! The integral threshold the CPHF iterations started with: looser than eri_thresh where
      !! trc_hess_options_t%inner_threshold was used.
      integer(int64) :: nkept_d2 = 0, nkept_fx = 0
      !! Quartets evaluated for the second derivatives and, over all batches, for F^x.
   end type trc_hess_result_t

   integer, parameter :: CPHF_BATCH_MAX = 12
   !! About 4.5 nao^2 doubles each, 6.5 unrestricted (trc_cphf). Eight is its own default; a Hessian has 3 natm
   !! right-hand sides to share a pass, and the gain per column flattens.

   integer, parameter :: SPACE_ROUNDS = 8, SPACE_MIN = 100
   !! The shared CPHF space holds this many vectors for each equation, and at least so many. Seven rounds
   !! took 5.7 (trc_cphf_shared's slice).

   real(dp), parameter :: SCF_HESS_MEMORY_SHARE = 0.8_dp
   !! Of the free device memory, what the batches may plan with.
   real(dp), parameter :: SCF_HESS_MEMORY_RESERVE = 1.0e9_dp
   !! Bytes kept for the quartet survivor lists (trc_hess_integrals' COMPACT_CAP) and small arrays.
   !! Not the kernels' private arrays: CUDA reserves local memory once for every resident thread, and the SCF's
   !! (dd|dd) Fock kernel (59568 B a thread, trc_linalg's trc_release_local_mem_reservation) took three times what
   !! the Hessian's largest d class declares (about 20 kB), before device_memory_free_bytes was asked.

   integer, parameter :: STEP_SETUP = 1, STEP_D2_1E = 2, STEP_D2_2E = 3, STEP_FX_1E = 4, STEP_FX_2E = 5, &
                         STEP_MO = 6, STEP_G = 7, STEP_CPHF = 8, STEP_ASSEMBLE = 9, STEP_D2_XC = 10, STEP_FX_XC = 11, &
                         STEP_ECP = 12, STEP_PCM = 13

   type :: column_store_t
      !! What every perturbation leaves on the host, one column each.
      real(dp), allocatable :: u(:, :), v(:, :)
      !! (rotations, 3 natm) U and B - r, alpha's (nvirt, nocc) and then beta's.
      real(dp), allocatable :: s(:, :), q(:, :)
      !! (occupied pairs, 3 natm) S_oo and Q, alpha's (nocc, nocc) and then beta's.
   end type column_store_t

   type :: channel_t
      !! What one spin (or the closed shell) needs besides its orbitals: where its blocks sit in
      !! the stacked columns, and the orbitals over the engine's working basis.
      integer :: nocc = 0
      real(dp), allocatable :: cw(:, :)
      real(dp) :: sgn = 1.0_dp
      !! Of the spin density's exchange in this spin's Fock matrix.
      integer :: o0 = 0, ov0 = 0, oo0 = 0
      !! Before this spin: occupied orbitals, rotations, occupied pairs.
   end type channel_t

   type :: hess_job_t
      !! One Hessian's orbitals, settings and results so far. The arrays are mapped one by
      !! one, never the type.
      integer :: nmo = 0, nw = 0
      !! All orbitals of a spin, and the functions of the engine's working basis.
      integer :: nspin = 1
      real(dp) :: occ = 2.0_dp
      !! Electrons an occupied orbital holds.
      type(trc_cphf_problem_t) :: cp
      !! The orbitals of each spin, and the response potential.
      type(channel_t), allocatable :: ch(:)
      !! (nspin)
      integer :: nocc = 0, nov = 0, noo = 0
      !! Over the spins: occupied orbitals, rotations, occupied pairs.
      real(dp), allocatable :: dw(:, :), mw(:, :)
      !! The total and, unrestricted, the spin density over the working basis.
      logical :: kohn_sham = .false.
      !! `cp`'s kernel is the functional's trc_xc_hess_t.
      real(dp), allocatable :: dc(:, :, :)
      !! (nao, nao, nspin) the density over b's Cartesian functions, the total one of a closed shell.
      type(trc_hess_operator_t), allocatable :: total(:), spin(:)
      !! The four-centre passes over the total and over the spin density.
      logical :: fitted = .false.
      type(trc_basis_t) :: aux
      type(trc_df_hess_t) :: df
      !! The fitted two-electron terms, in place of those passes.
      type(trc_pairlist_t) :: pl
      integer :: nfock = 1
      !! Columns per Fock pass.
      integer :: atoms(2) = 0
      !! The first and last atom of the batch at hand.
      type(trc_hess_options_t) :: opts
      type(trc_hess_result_t) :: res
      real(dp), allocatable :: all_fx(:, :, :), all_gx(:, :, :)
      !! (nmo, nmo, a batch's perturbations), device: F^x and the last potentials over all orbitals, while
      !! the result's %fx and %gx are formed.
      type(column_store_t) :: cols
      type(step_table_t) :: steps
   end type hess_job_t

   type :: batch_t
      !! The perturbations solved for together. Device-resident, mapped one by one.
      integer :: ncol = 0
      real(dp) :: inner = 0.0_dp
      !! The integral threshold the solve starts at, the engine's own or looser.
      type(trc_cphf_space_t) :: space
      real(dp), allocatable :: fmo(:, :, :)
      !! (nmo, occupied, columns), alpha's occupied orbitals and then beta's: F^x, and then `fold_overlap`'s matrix.
      real(dp), allocatable :: gmo(:, :, :)
      !! G of the first-order density, over the same.
      real(dp), allocatable :: u(:, :), r(:, :), s_oo(:, :), q(:, :)
      !! The stacked columns (column_store_t).
   end type batch_t

contains

   subroutine trc_scf_hessian_rhf(b, lp, nocc, cmo, eps, opts, res, error)
      !! The Hessian of the RHF energy at converged orbitals, into res%hess.
      type(trc_basis_t), intent(inout) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: nocc
      !! Doubly occupied orbitals.
      real(dp), intent(in) :: cmo(:, :)
      !! (basis functions, orbitals) on the host, in the SCF's own space (spherical or Cartesian),
      !! ascending energies. Fewer orbitals than functions when the SCF dropped linear dependencies.
      real(dp), intent(in) :: eps(:)
      type(trc_hess_options_t), intent(in) :: opts
      type(trc_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: error
      type(trc_hess_orbitals_t) :: orbitals
      type(trc_grid_cache_t) :: no_grids
      type(hess_job_t) :: job
      job%opts = opts
      orbitals%nocc = [nocc]
      orbitals%c = reshape(cmo, [size(cmo, 1), size(cmo, 2), 1])
      orbitals%eps = reshape(eps, [size(eps), 1])
      call hessian_driver(b, lp, job, orbitals, trc_xc_functional_t(), no_grids, res, error)
   end subroutine trc_scf_hessian_rhf

   subroutine trc_scf_hessian_uhf(b, lp, nocc, cmo, eps, opts, res, error)
      !! The Hessian of the UHF energy at converged orbitals, into res%hess.
      type(trc_basis_t), intent(inout) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: nocc(2)
      !! Occupied orbitals of each spin, the lowest. One may be zero.
      real(dp), intent(in) :: cmo(:, :, :)
      !! (basis functions, orbitals, 2) on the host, as trc_scf_hessian_rhf's.
      real(dp), intent(in) :: eps(:, :)
      type(trc_hess_options_t), intent(in) :: opts
      type(trc_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: error
      type(trc_hess_orbitals_t) :: orbitals
      type(trc_grid_cache_t) :: no_grids
      type(hess_job_t) :: job
      job%opts = opts
      allocate (orbitals%nocc, source=nocc)
      allocate (orbitals%c, source=cmo)
      allocate (orbitals%eps, source=eps)
      call hessian_driver(b, lp, job, orbitals, trc_xc_functional_t(), no_grids, res, error)
   end subroutine trc_scf_hessian_uhf

   subroutine trc_scf_hessian_ks(b, lp, orbitals, func, grids, opts, res, error)
      !! The Hessian of the RKS or UKS energy at converged orbitals, into res%hess. The grid's
      !! points and weights are held fixed (trc_xc_hess).
      type(trc_basis_t), intent(inout) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_hess_orbitals_t), intent(in) :: orbitals
      type(trc_xc_functional_t), intent(in) :: func
      !! Any but a double hybrid, whose perturbative part has no Hessian here.
      type(trc_grid_cache_t), intent(in) :: grids
      !! The SCF's, with its nonlocal grid for a functional with VV10.
      type(trc_hess_options_t), intent(in) :: opts
      type(trc_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: error
      type(hess_job_t) :: job
      job%opts = opts
      if (func%nk < 1) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian: the functional is empty")
      else if (xc_is_double_hybrid(func)) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian has no term for a double hybrid's perturbative part")
      else if (.not. grids%grid_built .or. (func%nlc_b /= 0.0_dp .and. .not. grids%nlc_built)) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian needs the SCF's integration grids")
      else
         call hessian_driver(b, lp, job, orbitals, func, grids, res, error)
      end if
   end subroutine trc_scf_hessian_ks

   subroutine trc_scf_hessian_fitted(b, lp, dfjk, reference, grids, opts, res, error)
      !! The Hessian of a density-fitted RHF or RKS energy at converged orbitals, into res%hess.
      type(trc_basis_t), intent(inout) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(df_jk_t), intent(inout) :: dfjk
      !! The SCF's fit. Its tensors are borrowed for the call.
      type(trc_hess_fitted_t), intent(in) :: reference
      type(trc_grid_cache_t), intent(in) :: grids
      !! The SCF's, as trc_scf_hessian_ks'. Not read for Hartree-Fock.
      type(trc_hess_options_t), intent(in) :: opts
      type(trc_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: error
      character(len=:), allocatable :: why
      type(hess_job_t) :: job
      why = trc_df_hess_refusal(b, reference%aux, dfjk)
      if (size(reference%nocc) /= 1 .or. reference%func%exx_lr /= 0.0_dp) then
         why = "a closed shell without long-range exchange only, as the fitted SCF"
      else if (xc_is_double_hybrid(reference%func)) then
         why = "no term for a double hybrid's perturbative part"
      else if (reference%func%nk > 0 .and. .not. grids%grid_built) then
         why = "it needs the SCF's integration grids"
      else if (reference%func%nlc_b /= 0.0_dp .and. .not. grids%nlc_built) then
         why = "it needs the SCF's integration grids"
      end if
      if (len(why) > 0) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian over a density fit: "//why)
         return
      end if
      job%opts = opts
      job%fitted = .true.
      job%aux = reference%aux
      allocate (job%cp%fit)
      call job%cp%fit%borrow(dfjk)
      call hessian_driver(b, lp, job, reference%trc_hess_orbitals_t, reference%func, grids, res, error)
      call job%cp%fit%give_back(dfjk)
   end subroutine trc_scf_hessian_fitted

   subroutine hessian_driver(b, lp, job, orbitals, func, grids, res, error)
      !! `func` without kernels: Hartree-Fock.
      type(trc_basis_t), intent(inout) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(hess_job_t), intent(inout) :: job
      !! New but for `opts` and, over a density fit, `fitted`, `aux` and the borrowed cp%fit.
      type(trc_hess_orbitals_t), intent(in) :: orbitals
      type(trc_xc_functional_t), intent(in) :: func
      type(trc_grid_cache_t), intent(in) :: grids
      type(trc_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: error

      type(trc_eri_t) :: eri
      type(timer_type) :: tc
      real(dp), allocatable :: half(:, :), resp(:, :)
      character(len=:), allocatable :: ecp_refusal
      character(len=8) :: screen
      integer :: ndof, a0, a1, s

      call get_environment_variable("TRC_HESS_DENSITY_SCREEN", screen)
      if (screen == "0" .or. screen == "1") job%opts%density_screen = screen == "1"
      job%cp%density_screen = job%opts%density_screen
      job%nspin = size(orbitals%nocc)
      job%occ = 2.0_dp/job%nspin
      job%nmo = size(orbitals%eps, 1)
      call choose_operators(job, func)
      if (maxval(b%sh_l) > TRC_HESS_LMAX) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian has kernels up to l = "//to_string(TRC_HESS_LMAX)// &
                        " in this build; the basis has l = "//to_string(maxval(b%sh_l)))
         return
      end if
      if (any(b%sh_at(1:b%nshell) == 0)) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian: a shell centre matches no atom")
         return
      end if
      if (maxval(orbitals%nocc) < 1 .or. minval(orbitals%nocc) < 0 .or. maxval(orbitals%nocc) > job%nmo .or. &
          size(orbitals%c, 2) /= job%nmo .or. size(orbitals%c, 1) /= merge(b%nao_sph, b%nao, b%spherical) .or. &
          size(orbitals%c, 3) /= job%nspin .or. size(orbitals%eps, 2) /= job%nspin) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian: the orbitals do not fit the basis or the electrons")
         return
      end if
      ecp_refusal = trc_ecp_hess_refusal(b, job%opts%ecp)
      if (len(ecp_refusal) > 0) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian: "//ecp_refusal)
         return
      end if
      ndof = 3*b%natm

      call job%steps%init("hessian", [character(len=20) :: "setup", "1e d2", "2e d2", "1e F^x, S^x", "2e F^x", &
                                      "MO transform", "G[D^x]", "CPHF", "assembly", "xc d2", "xc F^x", "ecp", "pcm d2, F^x"])
      if (job%opts%verbose) call global_logger%info("  hessian: analytic "// &
                                                merge("R", "U", job%nspin == 1)//merge("HF", "KS", func%nk == 0)//", "// &
                                                to_string(ndof)//" perturbations, "//to_string(b%nao)// &
                                                " basis functions")
      call job%steps%step_on(lp, STEP_SETUP, tc)
      call b%to_device()
      call job%pl%build(b, job%opts%eri_thresh)
      call job%pl%to_device()
      job%nw = b%nao
      if (.not. job%fitted) then
         call eri%build(b, job%opts%eri_thresh, decontract=job%opts%decontract)
         job%nw = eri%nao_w
      end if

      ! The densities follow from the orbitals, so nothing else is converted.
      allocate (job%cp%orb(job%nspin), job%ch(job%nspin))
      do s = 1, job%nspin
         job%ch(s)%nocc = orbitals%nocc(s)
         job%cp%orb(s)%nocc = orbitals%nocc(s)
         job%cp%orb(s)%nvirt = job%nmo - orbitals%nocc(s)
         job%ch(s)%sgn = merge(1.0_dp, -1.0_dp, s == 1)
         job%ch(s)%o0 = job%nocc
         job%ch(s)%ov0 = job%nov
         job%ch(s)%oo0 = job%noo
         job%nocc = job%nocc + job%ch(s)%nocc
         job%nov = job%nov + job%cp%orb(s)%nvirt*job%ch(s)%nocc
         job%noo = job%noo + job%ch(s)%nocc**2
         call channel_setup(b, eri%dec, orbitals%c(:, :, s), orbitals%eps(:, s), job%cp%orb(s), job%ch(s))
      end do
      allocate (job%dw(job%nw, job%nw), job%mw(job%nw, job%nw), job%dc(b%nao, b%nao, job%nspin), half(ndof, ndof))
      half = 0.0_dp
      !$acc enter data create(job%dw, job%mw, job%dc) copyin(half)
      call clear(size(job%dw, kind=int64), job%dw)
      call clear(size(job%mw, kind=int64), job%mw)
      call clear(size(job%dc, kind=int64), job%dc)
      do s = 1, job%nspin
         call add_density(lp, job%nw, job%ch(s)%nocc, job%occ, job%ch(s)%cw, job%dw)
         call add_density(lp, b%nao, job%ch(s)%nocc, job%occ, job%cp%orb(s)%c, job%dc(:, :, s))
         if (job%nspin == 2) call add_density(lp, job%nw, job%ch(s)%nocc, job%ch(s)%sgn, job%ch(s)%cw, job%mw)
      end do
      if (func%nk > 0) then
         job%kohn_sham = .true.
         allocate (trc_xc_hess_t :: job%cp%kernel)
         select type (xc => job%cp%kernel)
         type is (trc_xc_hess_t)
            call xc%setup(b, lp, func, grids%xg, grids%xg_nlc, job%dc)
         end select
      end if
      call job%steps%step_off(lp, STEP_SETUP, tc)
      if (len_trim(job%opts%continuum%model) > 0) allocate (trc_hess_pcm_t :: job%cp%solvent)
      if (allocated(job%cp%solvent)) then
         call job%steps%step_on(lp, STEP_PCM, tc)
         select type (solvent => job%cp%solvent)
         type is (trc_hess_pcm_t)
            call solvent%setup(b, lp, job%opts%continuum, job%opts%eri_thresh, error)
         end select
         call job%steps%step_off(lp, STEP_PCM, tc)
      end if
      if (job%fitted .and. .not. error%has_error()) then
         job%cp%fit%k_scale = job%cp%exchange%full
         job%cp%fit%aux_block = job%opts%df_aux_block
         job%df%aux_block = job%opts%df_aux_block
         job%df%occ_block = job%opts%df_occ_block
         associate (nocc => job%ch(1)%nocc)
            call job%df%setup(b, job%aux, job%cp%fit, lp, job%cp%orb(1)%c(:, 1:nocc), error)
         end associate
      end if

      if (.not. error%has_error()) call skeleton(job, b, eri, lp, half, error)

      if (.not. error%has_error()) call choose_batch(job, b, error)
      if (.not. error%has_error()) then
         if (job%opts%verbose) call global_logger%info("  hessian: "//to_string(job%res%atom_batch)//" atoms per batch, "// &
                                                   to_string(job%nfock)//" densities per Fock pass")
         allocate (job%cols%u(job%nov, ndof), job%cols%v(job%nov, ndof))
         allocate (job%cols%s(job%noo, ndof), job%cols%q(job%noo, ndof))
         a0 = 1
         do while (a0 <= b%natm .and. .not. error%has_error())
            a1 = min(b%natm, a0 + job%res%atom_batch - 1)
            call perturb_batch(job, b, eri, lp, a0, a1, half, error)
            a0 = a1 + 1
         end do
      end if

      if (.not. error%has_error()) then
         call job%steps%step_on(lp, STEP_ASSEMBLE, tc)
         !$acc update self(half)
         allocate (resp(ndof, ndof))
         resp = 0.0_dp
         if (job%nov > 0) call scf_hess_column_products(lp, job%nov, ndof, job%occ, job%cols%u, job%cols%v, resp)
         call scf_hess_column_products(lp, job%noo, ndof, -job%occ, job%cols%s, job%cols%q, resp)
         resp = resp + half
         resp = resp + transpose(resp)
         call scf_hess_nuclear_repulsion(b, resp)
         call job%steps%step_off(lp, STEP_ASSEMBLE, tc)
         ! A NaN is unordered: only "every element is finite" catches it.
         if (all(abs(resp) <= huge(1.0_dp))) then
            call move_alloc(resp, job%res%hess)
            if (job%opts%keep_response) call move_alloc(job%cols%u, job%res%u)
         else
            call error%set(ERROR_GENERIC, "the analytic Hessian is not finite")
         end if
      end if

      if (job%kohn_sham) then
         select type (xc => job%cp%kernel)
         type is (trc_xc_hess_t)
            call xc%release()
         end select
      end if
      if (allocated(job%cp%solvent)) then
         select type (solvent => job%cp%solvent)
         type is (trc_hess_pcm_t)
            call solvent%release()
         end select
      end if
      !$acc exit data delete(job%dw, job%mw, job%dc, half)
      do s = 1, job%nspin
         call channel_release(job%cp%orb(s), job%ch(s))
      end do
      call job%pl%release()
      if (job%fitted) then
         call job%df%release()
      else
         call eri%release()
      end if
      if (job%opts%verbose) call global_logger%performance("  hessian: at most "//to_string(job%res%max_iterations)// &
                                                " CPHF iterations, density screen "// &
                                                trim(merge("on ", "off", job%opts%density_screen .and. .not. job%fitted)))
      if (job%opts%verbose) call job%steps%report(sum(job%steps%t), 0, 1)
      if (job%opts%verbose .and. job%fitted) call job%df%steps%report(sum(job%df%steps%t), 0, 1)
      res = job%res
   end subroutine hessian_driver

   subroutine choose_operators(job, func)
      !! The two-electron passes: Coulomb and exchange of the total density, the exchange of the
      !! spin density, and the long-range exchange of both.
      type(hess_job_t), intent(inout) :: job
      type(trc_xc_functional_t), intent(in) :: func
      real(dp) :: exx, exx_lr
      exx = 1.0_dp
      exx_lr = 0.0_dp
      if (func%nk > 0) then
         exx = func%exx
         exx_lr = func%exx_lr
      end if
      job%cp%exchange%full = exx
      job%cp%exchange%lr = exx_lr
      job%cp%exchange%omega = func%omega
      allocate (job%spin(0))
      if (job%fitted) then
         allocate (job%total(0))
         return
      end if
      job%total = [trc_hess_operator_t(1.0_dp, exx, 0.0_dp)]
      if (exx /= 0.0_dp .and. job%nspin == 2) job%spin = [trc_hess_operator_t(0.0_dp, exx, 0.0_dp)]
      if (exx_lr /= 0.0_dp) then
         job%total = [job%total, trc_hess_operator_t(0.0_dp, exx_lr, func%omega)]
         if (job%nspin == 2) job%spin = [job%spin, trc_hess_operator_t(0.0_dp, exx_lr, func%omega)]
      end if
   end subroutine choose_operators

   subroutine channel_setup(b, dec, cmo, eps, orb, ch)
      !! A spin's orbitals over the Cartesian and the working functions, mapped.
      type(trc_basis_t), intent(in) :: b
      type(decon_t), intent(in) :: dec
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_cphf_orbitals_t), intent(inout) :: orb
      type(channel_t), intent(inout) :: ch
      real(dp), allocatable :: cs(:, :)
      integer :: nmo, nw
      nmo = size(eps)
      nw = merge(dec%nao_p, b%nao, dec%active)
      allocate (orb%c(b%nao, nmo), ch%cw(nw, nmo))
      allocate (orb%eps, source=eps)
      !$acc enter data create(orb%c) copyin(orb%eps)
      if (b%spherical) then
         allocate (cs, source=cmo)
         !$acc enter data copyin(cs)
         call sph_mo_to_cart(b, nmo, cs, orb%c)
         !$acc exit data delete(cs)
         !$acc update self(orb%c)
      else
         orb%c = cmo
         !$acc update device(orb%c)
      end if
      call scf_hess_expand_orbitals(dec, b%nao, nw, nmo, orb%c, ch%cw)
      !$acc enter data copyin(ch%cw)
   end subroutine channel_setup

   subroutine channel_release(orb, ch)
      type(trc_cphf_orbitals_t), intent(inout) :: orb
      type(channel_t), intent(inout) :: ch
      !$acc exit data delete(orb%c, orb%eps, ch%cw)
      deallocate (orb%c, orb%eps, ch%cw)
   end subroutine channel_release

   subroutine add_density(lp, n, nocc, alpha, c, d)
      !! d += alpha C_occ C_occ^T
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n, nocc
      real(dp), intent(in) :: alpha
      real(dp), intent(in), contiguous :: c(:, :)
      real(dp), intent(inout) :: d(n, n)
      if (nocc > 0) call lp%gemm_mat(c(:, 1:nocc), c(:, 1:nocc), d, transb="T", alpha=alpha, beta=1.0_dp)
   end subroutine add_density

   subroutine scf_hess_expand_orbitals(dec, nao, nw, nmo, c, cw)
      !! The orbitals over the engine's working basis (trc_decontract's expansion, one side).
      !! Host: once, nmo columns.
      type(decon_t), intent(in) :: dec
      integer, intent(in) :: nao, nw, nmo
      real(dp), intent(in) :: c(nao, nmo)
      real(dp), intent(out) :: cw(nw, nmo)
      integer :: i, p, k
      if (.not. dec%active) then
         cw = c
         return
      end if
      do i = 1, nmo
         do p = 1, nw
            cw(p, i) = 0.0_dp
            do k = dec%f_off(p), dec%f_off(p + 1) - 1
               cw(p, i) = cw(p, i) + dec%f_a(k)*c(dec%f_c(k), i)
            end do
         end do
      end do
   end subroutine scf_hess_expand_orbitals

   subroutine skeleton(job, b, eri, lp, half, error)
      !! The second derivatives of the integrals at fixed D and W, half of them, into `half`.
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(inout) :: half(3*b%natm, 3*b%natm)
      type(error_t), intent(inout) :: error
      type(timer_type) :: tc
      real(dp), allocatable :: dc(:, :), w(:, :), ce(:, :)
      integer(int64) :: nkept
      integer :: i, o0, s
      if (job%kohn_sham) then
         call job%steps%step_on(lp, STEP_D2_XC, tc)
         select type (xc => job%cp%kernel)
         type is (trc_xc_hess_t)
            call xc%skeleton(b, lp, job%dc, half)
         end select
         call job%steps%step_off(lp, STEP_D2_XC, tc)
      end if
      call job%steps%step_on(lp, STEP_D2_1E, tc)
      allocate (dc(b%nao, b%nao), w(b%nao, b%nao), ce(b%nao, job%nocc))
      do s = 1, job%nspin
         do i = 1, job%ch(s)%nocc
            ce(:, job%ch(s)%o0 + i) = job%cp%orb(s)%c(:, i)*job%cp%orb(s)%eps(i)
         end do
      end do
      !$acc enter data create(dc, w) copyin(ce)
      call clear(size(dc, kind=int64), dc)
      call clear(size(w, kind=int64), w)
      do s = 1, job%nspin
         associate (nocc => job%ch(s)%nocc)
            if (nocc == 0) cycle
            o0 = job%ch(s)%o0
            call add_density(lp, b%nao, nocc, job%occ, job%cp%orb(s)%c, dc)
            call lp%gemm_mat(job%cp%orb(s)%c(:, 1:nocc), ce(:, o0 + 1:o0 + nocc), w, transb="T", alpha=job%occ, beta=1.0_dp)
         end associate
      end do
      call hess_integrals_one_electron(b, job%pl, w, dc, half)
      call job%steps%step_off(lp, STEP_D2_1E, tc)
      if (job%opts%ecp%has_ecp) then
         call job%steps%step_on(lp, STEP_ECP, tc)
         call trc_ecp_hess_skeleton(b, job%opts%ecp, dc, half, error)
         call job%steps%step_off(lp, STEP_ECP, tc)
      end if
      if (allocated(job%cp%solvent)) then
         call job%steps%step_on(lp, STEP_PCM, tc)
         select type (solvent => job%cp%solvent)
         type is (trc_hess_pcm_t)
            call solvent%skeleton(b, lp, dc, half)
         end select
         call job%steps%step_off(lp, STEP_PCM, tc)
      end if
      !$acc exit data delete(dc, w, ce)
      if (error%has_error()) return
      call job%steps%step_on(lp, STEP_D2_2E, tc)
      if (job%fitted) call job%df%skeleton(b, job%pl, lp, job%cp%fit, half)
      do i = 1, size(job%total)
         call hess_integrals_two_electron(eri, job%dw, b%natm, half, nkept, job%total(i))
         job%res%nkept_d2 = job%res%nkept_d2 + nkept
      end do
      do i = 1, size(job%spin)
         call hess_integrals_two_electron(eri, job%mw, b%natm, half, nkept, job%spin(i))
         job%res%nkept_d2 = job%res%nkept_d2 + nkept
      end do
      call job%steps%step_off(lp, STEP_D2_2E, tc)
   end subroutine skeleton

   subroutine choose_batch(job, b, error)
      !! Atoms per batch and densities per Fock pass, from the free device memory. The two
      !! phases of a batch do not overlap: F^x (3 nw^2 an atom) is released before the CPHF
      !! solve allocates its Fock scratch (about 4.5 nw^2 a column, 6.5 with two spins).
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(error_t), intent(inout) :: error
      real(dp) :: free, sq, mo, fixed, fock, taken
      !! `taken`: what the batches may not have.
      character(len=16) :: value
      integer :: stat, len_value, asked, na, nfock, natm, nao
      natm = b%natm
      nao = b%nao
      nfock = min(CPHF_BATCH_MAX, 3*natm)
      if (job%opts%cphf_batch > 0) nfock = min(job%opts%cphf_batch, 3*natm)
      asked = job%opts%atom_batch
      if (asked <= 0) then
         call get_environment_variable("TRC_HESS_ATOM_BATCH", value, len_value, stat)
         if (stat == 0 .and. len_value > 0) then
            read (value, *, iostat=stat) asked
            if (stat /= 0 .or. asked < 1) then
               call error%set(ERROR_VALIDATION, "TRC_HESS_ATOM_BATCH must be a positive integer, got '"//trim(value)//"'")
               return
            end if
         end if
      end if
      na = natm
      free = real(device_memory_free_bytes(), dp)
      if (free >= 0.0_dp) then
         taken = SCF_HESS_MEMORY_RESERVE + real(trc_ecp_hess_bytes(b, job%opts%ecp, 1), dp)
         if (job%kohn_sham) then
            select type (xc => job%cp%kernel)
            type is (trc_xc_hess_t)
               taken = taken + xc%scratch_bytes(nfock)
            end select
         end if
         free = SCF_HESS_MEMORY_SHARE*free - taken
         sq = 8.0_dp*real(job%nw, dp)**2
         fock = merge(4.5_dp, 6.5_dp, job%nspin == 1)*sq
         if (job%fitted) then
            fock = 2.0_dp*sq + job%cp%fit%column_bytes(job%nocc)
         end if
         ! Per perturbation, over the whole batch: F, S, B, U and r in the MO basis.
         mo = 5.0_dp*8.0_dp*real(job%nmo, dp)*real(job%nocc, dp)
         do while (nfock > 1 .and. fock*nfock + 3.0_dp*mo > 0.5_dp*free)
            nfock = nfock - 1
         end do
         do
            fixed = 3.0_dp*8.0_dp*real(nao, dp)*real(nao + job%nmo, dp)
            if (job%fitted) fixed = max(fixed, job%df%block_bytes())
            na = int(min((free - fixed)/(3.0_dp*(sq + mo)), (free - fock*nfock)/(3.0_dp*mo), real(natm, dp)))
            ! The fitted pass sized its blocks before it knew what an atom takes beside them.
            if (na >= 1 .or. .not. job%fitted) exit
            if (.not. job%df%shrink()) exit
         end do
         if (na < 1 .and. asked < 1) then
            call error%set(ERROR_VALIDATION, "the analytic Hessian needs room for one atom's derivative Fock matrices, "// &
                           to_string(nint((3.0_dp*(sq + mo) + fixed + taken)/1.0e6_dp/SCF_HESS_MEMORY_SHARE))// &
                           " MB of free device memory")
            return
         end if
      end if
      if (asked > 0) na = min(asked, natm)
      job%res%atom_batch = na
      job%nfock = nfock
   end subroutine choose_batch

   subroutine perturb_batch(job, b, eri, lp, a0, a1, half, error)
      !! Atoms a0..a1: their derivative integrals in the MO basis, the right-hand sides, the
      !! CPHF solutions, and the columns the assembly reads.
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: a0, a1
      real(dp), intent(inout) :: half(3*b%natm, 3*b%natm)
      type(error_t), intent(inout) :: error

      type(batch_t) :: w
      type(timer_type) :: tc
      real(dp), allocatable :: smo(:, :, :)
      real(dp) :: thresh
      integer :: ncol, k0
      logical :: shared

      ncol = 3*(a1 - a0 + 1)
      k0 = 3*(a0 - 1)
      w%ncol = ncol
      allocate (w%fmo(job%nmo, job%nocc, ncol), smo(job%nmo, job%nocc, ncol), source=0.0_dp)
      !$acc enter data copyin(w%fmo, smo)
      job%atoms = [a0, a1]
      if (job%opts%keep_response .and. job%nspin == 1) then
         if (.not. allocated(job%res%fx)) allocate (job%res%fx(job%nmo**2, 3*b%natm))
         allocate (job%all_fx(job%nmo, job%nmo, ncol), source=0.0_dp)
         !$acc enter data copyin(job%all_fx)
      end if
      call derivative_matrices(job, b, eri, lp, half, w%fmo, smo, error)
      if (allocated(job%all_fx)) then
         !$acc exit data copyout(job%all_fx)
         job%res%fx(:, k0 + 1:k0 + ncol) = reshape(job%all_fx, [job%nmo**2, ncol])
         deallocate (job%all_fx)
      end if
      if (error%has_error()) then
         !$acc exit data delete(w%fmo, smo)
         return
      end if

      call job%steps%step_on(lp, STEP_G, tc)
      allocate (w%s_oo(job%noo, ncol), w%q(job%noo, ncol))
      !$acc enter data create(w%s_oo, w%q)
      call fold_overlap(job, ncol, smo, w%fmo, w%s_oo)
      !$acc exit data delete(smo)
      deallocate (smo)
      allocate (w%gmo(job%nmo, job%nocc, ncol), w%u(job%nov, ncol), w%r(job%nov, ncol))
      !$acc enter data create(w%gmo, w%u, w%r)
      call clear(size(w%gmo, kind=int64), w%gmo)
      call clear(size(w%u, kind=int64), w%u)
      call job%cp%init(eri, b%nao, min(job%nfock, ncol))
      shared = .false.
      if (job%opts%shared_space .and. job%nov > 0) then
         call w%space%init(job%cp, ncol, space_capacity(job, ncol))
         shared = w%space%capacity > 0
      end if
      thresh = eri%thresh
      w%inner = thresh
      if (shared .and. job%cp%density_screen .and. .not. job%fitted) then
         w%inner = max(thresh, job%opts%inner_threshold)
      end if
      job%res%first_threshold = w%inner
      eri%thresh = w%inner
      call response_potential(job, b, eri, lp, ncol, w%gmo, s_oo=w%s_oo)
      eri%thresh = thresh
      call job%steps%step_off(lp, STEP_G, tc)

      if (job%nov > 0) then
         call job%steps%step_on(lp, STEP_CPHF, tc)
         call residual(job, ncol, w%fmo, w%gmo, w%u, w%r)
         if (shared) then
            if (job%opts%keep_response .and. job%nspin == 1 .and. w%inner > thresh .and. .not. job%fitted) then
               allocate (job%all_gx(job%nmo, job%nmo, ncol))
               !$acc enter data create(job%all_gx)
               call clear(size(job%all_gx, kind=int64), job%all_gx)
            end if
            call solve_shared(job, b, eri, lp, w, error)
            if (allocated(job%all_gx)) then
               if (.not. allocated(job%res%gx)) allocate (job%res%gx(job%nmo**2, 3*b%natm))
               !$acc exit data copyout(job%all_gx)
               job%res%gx(:, k0 + 1:k0 + ncol) = reshape(job%all_gx, [job%nmo**2, ncol])
               deallocate (job%all_gx)
            end if
         else
            call solve_one_by_one(job, b, eri, lp, ncol, w%u, w%r, error)
         end if
         call w%space%release()
         ! r := B - r, B without G where gmo has the solution's own potential in it.
         call accepted_side(job, ncol, merge(0.0_dp, 1.0_dp, w%inner > thresh), w%fmo, w%gmo, w%r)
         !$acc update self(w%u, w%r)
         job%cols%u(:, k0 + 1:k0 + ncol) = w%u
         job%cols%v(:, k0 + 1:k0 + ncol) = w%r
         call job%steps%step_off(lp, STEP_CPHF, tc)
      end if
      call occupied_side(job, ncol, w%fmo, w%gmo, w%q)
      !$acc update self(w%s_oo, w%q)
      job%cols%s(:, k0 + 1:k0 + ncol) = w%s_oo
      job%cols%q(:, k0 + 1:k0 + ncol) = w%q
      call job%cp%release()
      !$acc exit data delete(w%fmo, w%gmo, w%u, w%r, w%s_oo, w%q)
   end subroutine perturb_batch

   integer function space_capacity(job, ncol) result(capacity)
      !! The trial vectors the CPHF space of `ncol` equations may hold, 0 if the device has too little
      !! memory left for it to pay.
      type(hess_job_t), intent(in) :: job
      integer, intent(in) :: ncol
      real(dp) :: free, column
      column = 8.0_dp*real(job%nov, dp)
      capacity = min(job%nov, max(SPACE_ROUNDS*ncol, SPACE_MIN))
      free = real(device_memory_free_bytes(), dp)
      if (free >= 0.0_dp) then
         ! Beside a vector and its product, the round's own two arrays.
         free = SCF_HESS_MEMORY_SHARE*free - SCF_HESS_MEMORY_RESERVE - 2.0_dp*column*ncol
         capacity = int(min(real(capacity, dp), max(0.0_dp, free/(2.0_dp*column))))
      end if
      if (capacity < min(job%nov, 3*ncol)) capacity = 0
   end function space_capacity

   subroutine solve_one_by_one(job, b, eri, lp, ncol, u, r, error)
      !! A u = r by conjugate gradients, one space for each equation. Leaves the residuals in r.
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: ncol
      real(dp), intent(inout) :: u(job%nov, ncol), r(job%nov, ncol)
      type(error_t), intent(inout) :: error
      type(trc_cphf_options_t) :: copts
      type(trc_cphf_result_t) :: cres
      copts%conv_residual = job%opts%conv_residual
      copts%max_iteration = job%opts%max_iteration
      copts%keep_residual = .true.
      call negate(size(r, kind=int64), r)
      call trc_cphf_solve_channels(b, eri, lp, job%cp, r, u, copts, cres)
      job%res%max_iterations = max(job%res%max_iterations, maxval(cres%iterations))
      call response_error(cres, error)
      r = reshape(cres%residual, shape(r))
      !$acc update device(r)
   end subroutine solve_one_by_one

   subroutine solve_shared(job, b, eri, lp, w, error)
      !! A u = r for the batch in one space. Leaves the residuals in r. An integral threshold `inner` looser
      !! than the engine's own serves the first iterations, down to what its error lets the residual reach.
      !! gmo then becomes G[D^x + D_U] at the engine's own, and what residual that shows is solved for in turn,
      !! with those integrals: the vectors are small by then, and the density screen drops most of the work.
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      type(batch_t), intent(inout) :: w
      type(error_t), intent(inout) :: error
      type(trc_cphf_result_t) :: cres
      real(dp), allocatable :: du(:, :)
      real(dp) :: thresh, now, worst
      integer :: k, iterations
      logical :: first
      w%space%opts%conv_residual = job%opts%conv_residual
      w%space%opts%max_iteration = job%opts%max_iteration
      thresh = eri%thresh
      now = w%inner
      if (w%inner > thresh) w%space%opts%conv_residual = max(SCREEN_ERROR*w%inner, job%opts%conv_residual)
      iterations = 0
      first = .true.
      allocate (du(job%nov, w%ncol))
      !$acc enter data create(du)
      do
         call clear(size(du, kind=int64), du)
         eri%thresh = now
         w%space%checked = now > thresh
         call w%space%solve(b, eri, lp, job%cp, w%r, du, cres)
         eri%thresh = thresh
         iterations = iterations + maxval(cres%iterations)
         call add(size(w%u, kind=int64), du, w%u)
         if (w%inner <= thresh) exit
         ! Looser integrals may break the solve down. The engine's own finish it.
         if (.not. cres%converged .and. (now <= thresh .or. iterations >= job%opts%max_iteration)) exit
         if (first) then
            call clear(size(w%gmo, kind=int64), w%gmo)
            call response_potential(job, b, eri, lp, w%ncol, w%gmo, s_oo=w%s_oo, u=du)
            first = .false.
         else
            call response_potential(job, b, eri, lp, w%ncol, w%gmo, u=du)
         end if
         call residual(job, w%ncol, w%fmo, w%gmo, w%u, w%r)
         worst = 0.0_dp
         do k = 1, w%ncol
            worst = max(worst, sqrt(lp%dot(job%nov, w%r(:, k), w%r(:, k))))
         end do
         if (job%opts%verbose) call global_logger%info("  hessian: CPHF residual "//to_string(worst, "es8.1")//" after "// &
                                                   to_string(int(w%space%nproduct))//" products")
         cres%converged = worst < job%opts%conv_residual
         if (cres%converged) exit
         w%space%opts%conv_residual = job%opts%conv_residual
         if (now > thresh) call w%space%empty()
         now = thresh
         w%space%opts%max_iteration = job%opts%max_iteration - iterations
      end do
      !$acc exit data delete(du)
      job%res%max_iterations = max(job%res%max_iterations, iterations)
      call response_error(cres, error)
   end subroutine solve_shared

   subroutine response_error(cres, error)
      type(trc_cphf_result_t), intent(in) :: cres
      type(error_t), intent(inout) :: error
      character(len=:), allocatable :: hint
      if (cres%converged) return
      ! NO2/6-31G from the default guess is the common case: a UHF saddle point 2 mEh above the minimum.
      hint = ""
      if (index(cres%message, "breakdown") > 0) hint = "; an SCF solution that is not a minimum "// &
                                                       "(an internal instability) does this, so try another guess"
      call error%set(ERROR_GENERIC, "the analytic Hessian: "//trim(cres%message)//hint)
   end subroutine response_error

   subroutine derivative_matrices(job, b, eri, lp, half, fmo, smo, error)
      !! F^x and S^x at fixed density of the batch's atoms, all orbitals by
      !! occupied, zero on entry; and the functional's term of the Hessian that shares its work,
      !! into `half`.
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(inout) :: half(3*b%natm, 3*b%natm)
      real(dp), intent(inout) :: fmo(job%nmo, job%nocc, 3*(job%atoms(2) - job%atoms(1) + 1))
      real(dp), intent(inout) :: smo(job%nmo, job%nocc, 3*(job%atoms(2) - job%atoms(1) + 1))
      type(error_t), intent(inout) :: error
      type(timer_type) :: tc
      real(dp), allocatable :: fx(:, :, :, :), ds(:, :, :)
      integer :: slot(b%natm)
      integer :: ns, a, nw, s, i
      integer(int64) :: nkept
      logical :: split

      ns = job%atoms(2) - job%atoms(1) + 1
      nw = job%nw
      ! The one-electron matrices are over b's functions, the two-electron ones over the
      ! engine's. The same functions unless the engine split a contraction; then one buffer
      ! and one transformation serve both.
      split = eri%dec%active
      slot = 0
      do a = job%atoms(1), job%atoms(2)
         slot(a) = a - job%atoms(1) + 1
      end do

      call job%steps%step_on(lp, STEP_FX_1E, tc)
      allocate (fx(b%nao, b%nao, 3, ns), ds(b%nao, b%nao, 3))
      !$acc enter data create(fx, ds)
      call clear(size(fx, kind=int64), fx)
      call clear(size(ds, kind=int64), ds)
      call hess_integrals_core_matrices(b, job%pl, slot, ns, fx, ds)
      call job%steps%step_off(lp, STEP_FX_1E, tc)
      if (job%opts%ecp%has_ecp) then
         call job%steps%step_on(lp, STEP_ECP, tc)
         call trc_ecp_hess_matrices(b, job%opts%ecp, slot, ns, fx, error)
         call job%steps%step_off(lp, STEP_ECP, tc)
         if (error%has_error()) then
            !$acc exit data delete(fx, ds)
            return
         end if
      end if
      if (allocated(job%cp%solvent)) then
         call job%steps%step_on(lp, STEP_PCM, tc)
         select type (solvent => job%cp%solvent)
         type is (trc_hess_pcm_t)
            call solvent%matrices(b, lp, slot, ns, fx)
         end select
         call job%steps%step_off(lp, STEP_PCM, tc)
      end if
      call job%steps%step_on(lp, STEP_MO, tc)
      do s = 1, job%nspin
         call overlap_to_mo(job%cp%orb(s), job%ch(s)%o0, b, lp, ds, job%atoms(1), smo)
      end do
      !$acc exit data delete(ds)
      deallocate (ds)
      call job%steps%step_off(lp, STEP_MO, tc)
      if (job%kohn_sham) then
         ! What every spin shares goes with the core matrices.
         call job%steps%step_on(lp, STEP_FX_XC, tc)
         call functional_matrices(job, b, lp, slot, 0, fx, half)
         if (job%nspin == 1) call functional_matrices(job, b, lp, slot, 1, fx, half)
         call job%steps%step_off(lp, STEP_FX_XC, tc)
      end if
      call job%steps%step_on(lp, STEP_MO, tc)
      if (split) then
         do s = 1, job%nspin
            call fold_to_mo(lp, job%ch(s), 1.0_dp, job%cp%orb(s)%c, fx, fmo)
         end do
         if (allocated(job%all_fx)) call fold_all(lp, job%cp%orb(1)%c, fx, job%all_fx)
         !$acc exit data delete(fx)
         deallocate (fx)
         allocate (fx(nw, nw, 3, ns))
         !$acc enter data create(fx)
         call clear(size(fx, kind=int64), fx)
      end if
      call job%steps%step_off(lp, STEP_MO, tc)

      call job%steps%step_on(lp, STEP_FX_2E, tc)
      if (job%fitted) call job%df%matrices(b, job%pl, lp, job%cp%fit, slot, fx)
      do i = 1, size(job%total)
         call hess_integrals_fock_matrices(eri, job%dw, b%natm, slot, ns, fx, nkept, job%total(i))
         job%res%nkept_fx = job%res%nkept_fx + nkept
      end do
      call job%steps%step_off(lp, STEP_FX_2E, tc)
      call job%steps%step_on(lp, STEP_MO, tc)
      do s = 1, job%nspin
         call fold_to_mo(lp, job%ch(s), 1.0_dp, job%ch(s)%cw, fx, fmo)
      end do
      if (allocated(job%all_fx)) call fold_all(lp, job%ch(1)%cw, fx, job%all_fx)
      call job%steps%step_off(lp, STEP_MO, tc)
      if (size(job%spin) > 0) then
         ! The spin density's exchange, in the same buffer.
         call job%steps%step_on(lp, STEP_FX_2E, tc)
         call clear(size(fx, kind=int64), fx)
         do i = 1, size(job%spin)
            call hess_integrals_fock_matrices(eri, job%mw, b%natm, slot, ns, fx, nkept, job%spin(i))
            job%res%nkept_fx = job%res%nkept_fx + nkept
         end do
         call job%steps%step_off(lp, STEP_FX_2E, tc)
         call job%steps%step_on(lp, STEP_MO, tc)
         do s = 1, job%nspin
            call fold_to_mo(lp, job%ch(s), job%ch(s)%sgn, job%ch(s)%cw, fx, fmo)
         end do
         call job%steps%step_off(lp, STEP_MO, tc)
      end if
      !$acc exit data delete(fx)
      deallocate (fx)
      if (job%kohn_sham .and. job%nspin == 2) then
         allocate (fx(b%nao, b%nao, 3, ns))
         !$acc enter data create(fx)
         do s = 1, job%nspin
            call job%steps%step_on(lp, STEP_FX_XC, tc)
            call clear(size(fx, kind=int64), fx)
            call functional_matrices(job, b, lp, slot, s, fx, half)
            call job%steps%step_off(lp, STEP_FX_XC, tc)
            call job%steps%step_on(lp, STEP_MO, tc)
            call fold_to_mo(lp, job%ch(s), 1.0_dp, job%cp%orb(s)%c, fx, fmo)
            call job%steps%step_off(lp, STEP_MO, tc)
         end do
         !$acc exit data delete(fx)
         deallocate (fx)
      end if
   end subroutine derivative_matrices

   subroutine functional_matrices(job, b, lp, slot, s, fx, half)
      !! trc_xc_hess_t%matrices of the functional.
      type(hess_job_t), intent(in) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: slot(b%natm)
      integer, intent(in) :: s
      real(dp), intent(inout) :: fx(b%nao, b%nao, 3, maxval(slot))
      real(dp), intent(inout) :: half(3*b%natm, 3*b%natm)
      select type (xc => job%cp%kernel)
      type is (trc_xc_hess_t)
         call xc%matrices(b, lp, job%dc, slot, s, fx, half)
      end select
   end subroutine functional_matrices

   subroutine fold_to_mo(lp, ch, alpha, c, m, fmo)
      !! fmo(:, i, k) += alpha C^T (M + M^T) C_i over one spin's occupied orbitals i, for each half
      !! matrix M = m(:, :, x, atom), k = x + 3 (atom - 1).
      type(trc_linalg_t), intent(inout) :: lp
      type(channel_t), intent(in) :: ch
      real(dp), intent(in) :: alpha
      real(dp), intent(in), contiguous :: c(:, :), m(:, :, :, :)
      real(dp), intent(inout), contiguous :: fmo(:, :, :)
      real(dp), allocatable :: t(:, :)
      integer :: a, x
      if (ch%nocc == 0) return
      allocate (t(size(c, 1), ch%nocc))
      !$acc enter data create(t)
      do a = 1, size(m, 4)
         do x = 1, 3
            call lp%gemm_mat(m(:, :, x, a), c(:, 1:ch%nocc), t)
            call lp%gemm_mat(m(:, :, x, a), c(:, 1:ch%nocc), t, transa="T", beta=1.0_dp)
            call lp%gemm_mat(c, t, fmo(:, ch%o0 + 1:ch%o0 + ch%nocc, 3*(a - 1) + x), transa="T", alpha=alpha, beta=1.0_dp)
         end do
      end do
      !$acc exit data delete(t)
   end subroutine fold_to_mo

   subroutine fold_all(lp, c, m, f)
      !! fold_to_mo over every orbital.
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in), contiguous :: c(:, :), m(:, :, :, :)
      real(dp), intent(inout), contiguous :: f(:, :, :)
      real(dp), allocatable :: t(:, :)
      integer :: a, x
      allocate (t(size(c, 1), size(c, 2)))
      !$acc enter data create(t)
      do a = 1, size(m, 4)
         do x = 1, 3
            call lp%gemm_mat(m(:, :, x, a), c, t)
            call lp%gemm_mat(m(:, :, x, a), c, t, transa="T", beta=1.0_dp)
            call lp%gemm_mat(c, t, f(:, :, 3*(a - 1) + x), transa="T", beta=1.0_dp)
         end do
      end do
      !$acc exit data delete(t)
   end subroutine fold_all

   subroutine overlap_to_mo(orb, o0, b, lp, ds, a0, smo)
      !! C^T S^x C_occ of the atoms from a0 on that `smo` has columns for, one spin's occupied
      !! orbitals. An atom's S^x is its rows of `ds` plus the
      !! transpose, so only those rows of C and of ds C enter: gathered into buffers of one
      !! size, zero below the atom's own count.
      type(trc_cphf_orbitals_t), intent(in) :: orb
      integer, intent(in) :: o0
      !! Occupied orbitals before this spin's in `smo`.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: a0
      real(dp), intent(in) :: ds(b%nao, b%nao, 3)
      real(dp), intent(inout), contiguous :: smo(:, :, :)
      real(dp), allocatable :: dsc(:, :, :), ca(:, :), da(:, :)
      integer, allocatable :: rows(:, :), nrow(:)
      integer :: a, x, k, sh, m, nr, nmo
      if (orb%nocc == 0) return
      nmo = orb%nocc + orb%nvirt
      allocate (nrow(b%natm), source=0)
      do sh = 1, b%nshell
         nrow(b%sh_at(sh)) = nrow(b%sh_at(sh)) + (b%sh_l(sh) + 1)*(b%sh_l(sh) + 2)/2
      end do
      nr = max(1, maxval(nrow))
      allocate (rows(nr, b%natm), source=0)
      nrow = 0
      do sh = 1, b%nshell
         a = b%sh_at(sh)
         do m = 0, (b%sh_l(sh) + 1)*(b%sh_l(sh) + 2)/2 - 1
            nrow(a) = nrow(a) + 1
            rows(nrow(a), a) = b%sh_ao(sh) + m
         end do
      end do
      allocate (dsc(b%nao, nmo, 3), ca(nr, nmo), da(nr, nmo))
      !$acc enter data create(dsc, ca, da) copyin(rows)
      do x = 1, 3
         call lp%gemm_mat(ds(:, :, x), orb%c, dsc(:, :, x))
      end do
      do a = a0, a0 + size(smo, 3)/3 - 1
         call gather_rows(b%nao, nmo, nr, rows(:, a), orb%c, ca)
         do x = 1, 3
            k = 3*(a - a0) + x
            call gather_rows(b%nao, nmo, nr, rows(:, a), dsc(:, :, x), da)
            call lp%gemm_mat(ca, da(:, 1:orb%nocc), smo(:, o0 + 1:o0 + orb%nocc, k), transa="T")
            call lp%gemm_mat(da, ca(:, 1:orb%nocc), smo(:, o0 + 1:o0 + orb%nocc, k), transa="T", beta=1.0_dp)
         end do
      end do
      !$acc exit data delete(dsc, ca, da, rows)
   end subroutine overlap_to_mo

   subroutine response_potential(job, b, eri, lp, ncol, gmo, s_oo, u)
      !! gmo(:, i, k) += C^T G[D] C_occ. D sums D^x = -(electrons an orbital) C_o S^x_oo C_o^T, the density the
      !! orthonormality of the moving basis imposes, with `s_oo`, and that of the rotations `u`, if given.
      !! A density fit takes the first alone. The same over all orbitals goes to job%all_gx, if allocated.
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: ncol
      real(dp), intent(inout) :: gmo(job%nmo, job%nocc, ncol)
      real(dp), intent(in), optional :: s_oo(job%noo, ncol), u(job%nov, ncol)
      real(dp), allocatable :: t(:, :)
      integer :: k0, k, n, s
      if (allocated(job%all_gx)) then
         allocate (t(b%nao, job%nmo))
         !$acc enter data create(t)
      end if
      do k0 = 0, ncol - 1, job%cp%nb
         n = min(job%cp%nb, ncol - k0)
         do s = 1, job%nspin
            do k = 1, n
               if (present(s_oo)) then
                  call overlap_density(job%cp, s, lp, job%occ, s_oo(job%ch(s)%oo0 + 1, k0 + k), job%cp%d(:, :, k, s))
                  ! Half the density's factor: d = y C_o^T + C_o y^T.
                  if (job%fitted) call lp%gemm("N", "N", b%nao, job%ch(s)%nocc, job%ch(s)%nocc, -0.5_dp*job%occ, &
                                               job%cp%orb(s)%c, b%nao, s_oo(1, k0 + k), job%ch(s)%nocc, 0.0_dp, &
                                               job%cp%fit%y(1, 1, k), b%nao)
               end if
               if (present(u)) call job%cp%rotation_density(lp, s, job%occ, u(job%ch(s)%ov0 + 1, k0 + k), &
                                                            merge(1.0_dp, 0.0_dp, present(s_oo)), job%cp%d(:, :, k, s))
            end do
         end do
         call job%cp%build(b, eri, lp, n)
         do s = 1, job%nspin
            do k = 1, n
               call potential_to_mo(job%cp%orb(s), job%ch(s)%o0, lp, job%cp%g(:, :, k, s), gmo(:, :, k0 + k))
               if (job%fitted) call lp%gemm_mat(job%cp%orb(s)%c, job%cp%fit%kc(:, :, k), gmo(:, :, k0 + k), transa="T", &
                                                beta=1.0_dp)
            end do
         end do
         if (.not. allocated(job%all_gx)) cycle
         do k = 1, n
            call lp%gemm_mat(job%cp%g(:, :, k, 1), job%cp%orb(1)%c, t)
            call lp%gemm_mat(job%cp%orb(1)%c, t, job%all_gx(:, :, k0 + k), transa="T", beta=1.0_dp)
         end do
      end do
      if (allocated(job%all_gx)) then
         !$acc exit data delete(t)
      end if
   end subroutine response_potential

   subroutine overlap_density(cp, s, lp, occ, soo, d)
      !! d = -occ C_o S_oo C_o^T for one spin.
      type(trc_cphf_problem_t), intent(inout) :: cp
      integer, intent(in) :: s
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: occ
      real(dp), intent(in) :: soo(*)
      real(dp), intent(inout), contiguous :: d(:, :)
      integer :: n, nocc
      n = size(d, 1)
      nocc = cp%orb(s)%nocc
      if (nocc == 0) then
         call clear(size(d, kind=int64), d)
         return
      end if
      call lp%gemm("N", "N", n, nocc, nocc, -occ, cp%orb(s)%c, n, soo, nocc, 0.0_dp, cp%half, n)
      call lp%gemm("N", "T", n, n, nocc, 1.0_dp, cp%half, n, cp%orb(s)%c, n, 0.0_dp, d, n)
   end subroutine overlap_density

   subroutine potential_to_mo(orb, o0, lp, g, gmo)
      !! Add one spin's C^T g C_occ to its columns of `gmo`, those after o0.
      type(trc_cphf_orbitals_t), intent(in) :: orb
      integer, intent(in) :: o0
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in), contiguous :: g(:, :)
      real(dp), intent(inout), contiguous :: gmo(:, :)
      real(dp), allocatable :: t(:, :)
      integer :: nocc
      nocc = orb%nocc
      if (nocc == 0) return
      allocate (t(size(g, 1), nocc))
      !$acc enter data create(t)
      call lp%gemm_mat(g, orb%c(:, 1:nocc), t)
      call lp%gemm_mat(orb%c, t, gmo(:, o0 + 1:o0 + nocc), transa="T", beta=1.0_dp)
      !$acc exit data delete(t)
   end subroutine potential_to_mo

   subroutine scf_hess_column_products(lp, m, ncol, alpha, a, b, p)
      !! p += alpha A^T B over host columns, on the device in square blocks of as many columns
      !! as its memory holds twice.
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: m, ncol
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: a(m, ncol), b(m, ncol)
      real(dp), intent(inout) :: p(ncol, ncol)
      real(dp), allocatable :: ablk(:, :), bblk(:, :), pblk(:, :)
      real(dp) :: free
      integer :: nb, i0, j0, ni, nj
      nb = ncol
      free = real(device_memory_free_bytes(), dp)
      if (free >= 0.0_dp) nb = int(max(1.0_dp, min(real(ncol, dp), SCF_HESS_MEMORY_SHARE*free/(2.0_dp*8.0_dp*(m + ncol)))))
      allocate (ablk(m, nb), bblk(m, nb), pblk(nb, nb))
      !$acc enter data create(ablk, bblk, pblk)
      do j0 = 0, ncol - 1, nb
         nj = min(nb, ncol - j0)
         bblk(:, 1:nj) = b(:, j0 + 1:j0 + nj)
         !$acc update device(bblk)
         do i0 = 0, ncol - 1, nb
            ni = min(nb, ncol - i0)
            ablk(:, 1:ni) = a(:, i0 + 1:i0 + ni)
            !$acc update device(ablk)
            call lp%gemm("T", "N", ni, nj, m, alpha, ablk, m, bblk, m, 0.0_dp, pblk, nb)
            !$acc update self(pblk)
            p(i0 + 1:i0 + ni, j0 + 1:j0 + nj) = p(i0 + 1:i0 + ni, j0 + 1:j0 + nj) + pblk(1:ni, 1:nj)
         end do
      end do
      !$acc exit data delete(ablk, bblk, pblk)
   end subroutine scf_hess_column_products

   subroutine scf_hess_nuclear_repulsion(b, h)
      !! The nuclear repulsion's second derivatives, added to h. Host.
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(inout) :: h(3*b%natm, 3*b%natm)
      integer :: i, j, x, y, ix, jy
      real(dp) :: d(3)
      real(dp) :: r, t
      do j = 1, b%natm
         do i = 1, b%natm
            if (i == j .or. b%at_z(i)*b%at_z(j) == 0.0_dp) cycle
            d = b%at_r(:, i) - b%at_r(:, j)
            r = norm2(d)
            do y = 1, 3
               jy = 3*(j - 1) + y
               do x = 1, 3
                  ix = 3*(i - 1) + x
                  t = 3.0_dp*d(x)*d(y)/r**5
                  if (x == y) t = t - 1.0_dp/r**3
                  t = t*b%at_z(i)*b%at_z(j)
                  h(ix, jy) = h(ix, jy) - t
                  h(ix, 3*(i - 1) + y) = h(ix, 3*(i - 1) + y) + t
               end do
            end do
         end do
      end do
   end subroutine scf_hess_nuclear_repulsion

   ! The elementwise device loops, each over explicit-shape dummies: a loop that names a
   ! derived type's component makes nvfortran map the whole object.

   subroutine clear(n, a)
      integer(int64), intent(in) :: n
      real(dp), intent(inout) :: a(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         a(i) = 0.0_dp
      end do
   end subroutine clear

   subroutine gather_rows(n, ncol, nr, rows, a, g)
      !! g(i, :) = a(rows(i), :), zero where rows(i) is 0.
      integer, intent(in) :: n, ncol, nr
      integer, intent(in) :: rows(nr)
      real(dp), intent(in) :: a(n, ncol)
      real(dp), intent(inout) :: g(nr, ncol)
      integer :: ij, i, j
      do concurrent(ij=0:nr*ncol - 1) local(i, j)
         j = ij/nr + 1
         i = ij - (j - 1)*nr + 1
         if (rows(i) > 0) then
            g(i, j) = a(rows(i), j)
         else
            g(i, j) = 0.0_dp
         end if
      end do
   end subroutine gather_rows

   subroutine fold_overlap(job, ncol, smo, fmo, s_oo)
      !! F^x := F^x - S^x e: with e_i in the virtual-occupied block, B without G[D^x], and with
      !! (e_i + e_j)/2 in the occupied one, Q without G[D^x]/2 (module header). And S^x_oo.
      type(hess_job_t), intent(in) :: job
      integer, intent(in) :: ncol
      real(dp), intent(in) :: smo(job%nmo, job%nocc, ncol)
      real(dp), intent(inout) :: fmo(job%nmo, job%nocc, ncol), s_oo(job%noo, ncol)
      integer :: s
      do s = 1, job%nspin
         call spin_fold(job%nmo, job%nocc, ncol, job%noo, job%ch(s)%nocc, job%ch(s)%o0, job%ch(s)%oo0, &
                        job%cp%orb(s)%eps, smo, fmo, s_oo)
      end do
   end subroutine fold_overlap

   subroutine occupied_side(job, ncol, fmo, gmo, q)
      !! Q (module header).
      type(hess_job_t), intent(in) :: job
      integer, intent(in) :: ncol
      real(dp), intent(in) :: fmo(job%nmo, job%nocc, ncol), gmo(job%nmo, job%nocc, ncol)
      real(dp), intent(inout) :: q(job%noo, ncol)
      integer :: s
      do s = 1, job%nspin
         call spin_occupied(job%nmo, job%nocc, ncol, job%noo, job%ch(s)%nocc, job%ch(s)%o0, job%ch(s)%oo0, fmo, gmo, q)
      end do
   end subroutine occupied_side

   subroutine residual(job, ncol, fmo, gmo, u, r)
      !! r = -B - (e_a - e_i) u, B with the potential in gmo.
      type(hess_job_t), intent(in) :: job
      integer, intent(in) :: ncol
      real(dp), intent(in) :: fmo(job%nmo, job%nocc, ncol), gmo(job%nmo, job%nocc, ncol), u(job%nov, ncol)
      real(dp), intent(inout) :: r(job%nov, ncol)
      integer :: s
      do s = 1, job%nspin
         call spin_residual(job%nmo, job%nocc, ncol, job%nov, job%ch(s)%nocc, job%ch(s)%o0, job%ch(s)%ov0, &
                            job%cp%orb(s)%eps, fmo, gmo, u, r)
      end do
   end subroutine residual

   subroutine accepted_side(job, ncol, g_scale, fmo, gmo, r)
      !! r := B - r, B with g_scale times the potential in gmo.
      type(hess_job_t), intent(in) :: job
      integer, intent(in) :: ncol
      real(dp), intent(in) :: g_scale
      real(dp), intent(in) :: fmo(job%nmo, job%nocc, ncol), gmo(job%nmo, job%nocc, ncol)
      real(dp), intent(inout) :: r(job%nov, ncol)
      integer :: s
      do s = 1, job%nspin
         call spin_accepted(job%nmo, job%nocc, ncol, job%nov, job%ch(s)%nocc, job%ch(s)%o0, job%ch(s)%ov0, g_scale, &
                            fmo, gmo, r)
      end do
   end subroutine accepted_side

   subroutine spin_fold(nmo, ntot, ncol, noo, nocc, o0, oo0, eps, s, f, s_oo)
      integer, intent(in) :: nmo, ntot, ncol, noo, nocc, o0, oo0
      real(dp), intent(in) :: eps(nmo), s(nmo, ntot, ncol)
      real(dp), intent(inout) :: f(nmo, ntot, ncol), s_oo(noo, ncol)
      integer(int64) :: flat
      integer :: p, i, k
      do concurrent(flat=0:int(nmo, int64)*nocc*ncol - 1) local(p, i, k)
         k = int(flat/(int(nmo, int64)*nocc)) + 1
         i = int(mod(flat/nmo, int(nocc, int64))) + 1
         p = int(mod(flat, int(nmo, int64))) + 1
         if (p > nocc) then
            f(p, o0 + i, k) = f(p, o0 + i, k) - eps(i)*s(p, o0 + i, k)
         else
            f(p, o0 + i, k) = f(p, o0 + i, k) - 0.5_dp*(eps(p) + eps(i))*s(p, o0 + i, k)
            s_oo(oo0 + (i - 1)*nocc + p, k) = s(p, o0 + i, k)
         end if
      end do
   end subroutine spin_fold

   subroutine spin_occupied(nmo, ntot, ncol, noo, nocc, o0, oo0, f, g, q)
      integer, intent(in) :: nmo, ntot, ncol, noo, nocc, o0, oo0
      real(dp), intent(in) :: f(nmo, ntot, ncol), g(nmo, ntot, ncol)
      real(dp), intent(inout) :: q(noo, ncol)
      integer(int64) :: flat
      integer :: p, i, k
      do concurrent(flat=0:int(nocc, int64)*nocc*ncol - 1) local(p, i, k)
         k = int(flat/(int(nocc, int64)*nocc)) + 1
         i = int(mod(flat/nocc, int(nocc, int64))) + 1
         p = int(mod(flat, int(nocc, int64))) + 1
         q(oo0 + (i - 1)*nocc + p, k) = f(p, o0 + i, k) + 0.5_dp*g(p, o0 + i, k)
      end do
   end subroutine spin_occupied

   subroutine spin_residual(nmo, ntot, ncol, nov, nocc, o0, ov0, eps, f, g, u, r)
      integer, intent(in) :: nmo, ntot, ncol, nov, nocc, o0, ov0
      real(dp), intent(in) :: eps(nmo), f(nmo, ntot, ncol), g(nmo, ntot, ncol), u(nov, ncol)
      real(dp), intent(inout) :: r(nov, ncol)
      integer(int64) :: flat, nrot
      integer :: a, i, k, ai
      nrot = int(nmo - nocc, int64)*nocc
      do concurrent(flat=0:nrot*ncol - 1) local(a, i, k, ai)
         k = int(flat/nrot) + 1
         ai = int(mod(flat, nrot))
         i = ai/(nmo - nocc) + 1
         a = nocc + mod(ai, nmo - nocc) + 1
         ai = ov0 + ai + 1
         r(ai, k) = -f(a, o0 + i, k) - g(a, o0 + i, k) - (eps(a) - eps(i))*u(ai, k)
      end do
   end subroutine spin_residual

   subroutine spin_accepted(nmo, ntot, ncol, nov, nocc, o0, ov0, g_scale, f, g, r)
      integer, intent(in) :: nmo, ntot, ncol, nov, nocc, o0, ov0
      real(dp), intent(in) :: g_scale
      real(dp), intent(in) :: f(nmo, ntot, ncol), g(nmo, ntot, ncol)
      real(dp), intent(inout) :: r(nov, ncol)
      integer(int64) :: flat, nrot
      integer :: a, i, k, ai
      nrot = int(nmo - nocc, int64)*nocc
      do concurrent(flat=0:nrot*ncol - 1) local(a, i, k, ai)
         k = int(flat/nrot) + 1
         ai = int(mod(flat, nrot))
         i = ai/(nmo - nocc) + 1
         a = nocc + mod(ai, nmo - nocc) + 1
         ai = ov0 + ai + 1
         r(ai, k) = f(a, o0 + i, k) + g_scale*g(a, o0 + i, k) - r(ai, k)
      end do
   end subroutine spin_accepted

   subroutine negate(n, x)
      integer(int64), intent(in) :: n
      real(dp), intent(inout) :: x(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         x(i) = -x(i)
      end do
   end subroutine negate

   subroutine add(n, x, y)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         y(i) = y(i) + x(i)
      end do
   end subroutine add

end module trc_scf_hess
