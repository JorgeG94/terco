module trc_rimp2_hess
   !!
   !! The analytic nuclear Hessian of E = E_RHF + E_RI-MP2, closed shell: the reference with exact
   !! four-centre integrals, the correlation with fitted ones, as the energy and the gradient
   !! (trc_rimp2_grad) have them. Core orbitals may be frozen. Follows metalquicha's
   !! mqc_czt_ri_mp2_hessian (MIT, same author), assembled differently: see "No second set of solves".
   !!
   !! NOTATION. i, j, k active occupied, c frozen, a, b virtual, p, q any orbital, P, Q auxiliary.
   !! J = (P|Q), I^P_pq = (pq|P), c = I J^-1, D_iajb = e_i + e_j - e_a - e_b, t = (ia|jb)/D,
   !! u_iajb = 2 t_iajb - t_ibja, Gamma = u c, gamma = Gamma^T c, G[X] = J[X] - K[X]/2 and
   !! T(X) = 2 C^T G[C X C^T] C. For a tensor A of I's shape and Gamma's G,
   !!
   !!   gp(A, G)_pi = sum_aP A^P_pa G^P_ia,   gp(A, G)_pa = sum_iP A^P_ip G^P_ia,   zero elsewhere.
   !!
   !! THE LAGRANGIAN. With the Hylleraas form of E_RI-MP2, L = 2 u.(ia|jb) + D.f + W.S is
   !! stationary in the amplitudes and in every orbital rotation, f the MO Fock matrix, and
   !!
   !!   D = d0 + p + z:  d0_ij = -2 (t u^T)_ij,  d0_ab = 2 (u^T t)_ab,
   !!                    p_ci = -2 gp(I, Gamma)_ci / (e_c - e_i),
   !!                    A z = -[T(d0 + p)_ai + 2 (gp_ai - gp_ia)]   (the Z-vector, trc_cphf's A),
   !!   W_pq = -(e_p D_pq + T(D)_pq [q occupied] + 2 gp(I, Gamma)_pq),
   !!
   !! symmetric at the solution. Its orbital derivative G_pq = sum_mu C_mu,p dL/dC_mu,q is zero.
   !!
   !! NO SECOND SET OF SOLVES. The gradient is dL/dX at fixed coefficients, and its derivative
   !! contains the responses z^Y, p^Y and W^Y, 3N more coupled-perturbed solves. But those are
   !! the multipliers of f_ai = f_ci = 0 and S = 1, whose own derivatives vanish along X, so their
   !! terms fold into the derivative of G at FIXED multipliers against U^X, dC = C U:
   !!
   !!   E^XY = L^XY + L^X.(C^Y, t^Y) + sum_pq U^X_pq (dG_pq/dY)|_(z, p, W fixed),
   !!
   !!   dG/dY = 2 F^Y D + 2 e_p d0^Y + 2 T(D)^Y [q occupied] + 4 gp(I, Gamma)^Y,
   !!
   !! F^Y the whole derivative of the MO Fock matrix. The only coupled-perturbed solves are the
   !! reference Hessian's own, plus one Z-vector. L^XY holds the second derivatives of the
   !! integrals; L^X.(C^Y, t^Y) is the gradient's expression with the AO densities C d0 C^T,
   !! C D C^T, C W C^T, D_HF, Gamma and gamma moving:
   !!
   !!   (d0^Y).F^X + 2 sum_pq U^Y_pq [F^X D + S^X W + 2 G^X[D]_pq [q occupied]]_pq
   !!      + 4 Gamma_ao^Y.(mu nu|P)^X - 2 gamma^Y.J^X,
   !!
   !! F^X and S^X at fixed coefficients. U is the CPHF solution in the virtual-occupied block,
   !! -S^X/2 in the occupied-occupied and virtual-virtual ones, and between frozen and active
   !! orbitals what keeps f_ci zero. The result is linear in the CPHF residual, unlike the
   !! reference's own Hessian, so its solves are tighter here. It comes out symmetric only if every
   !! response is right: `asymmetry` in the result is the check.
   !!
   !! A DOUBLE HYBRID, E = E_KS + c E_RI-MP2, has the same equations: h + G[D_HF] becomes the
   !! Kohn-Sham matrix and G[X] its derivative J[X] - a K[X]/2 + f_xc[X]. Only the functional is not
   !! linear in the density, so where Hartree-Fock has G^X[D] and P.G^XY[D_HF], a Kohn-Sham
   !! reference has the derivatives of V_xc^X and E_xc^XY along P, and dT(D)/dY also holds the third
   !! derivative f_xc'[D_KS^Y, P] (trc_xc_hess' along_*). c multiplies the result. The integration
   !! grid is held fixed, as in the reference's own Hessian.
   !!
   !! IN A PCM the reference carries the reaction field of its own density and the amplitudes see it through
   !! the orbitals only, as in the energy and the gradient. E_pcm is quadratic in the density, so it enters
   !! where the two-electron terms do: h + G[D_HF], G[X], and along P (trc_scf_hess_pcm's along_*).
   !!
   !! WORK AND MEMORY. The amplitudes and their derivatives are (nocc nvir)^2 naux per
   !! perturbation, the fitted integrals' transformations nao^2 nocc naux. t is held on the
   !! device, (nocc nvir)^2, with u = 2 t - t^T(ab) and one perturbation's u^Y when there is room:
   !! u^Y is symmetric, so half of its products are formed (whole_response). Else u^Y is formed a few
   !! occupied orbitals at a time, all of it (grouped_response).
   !! Perturbations run in batches of atoms, one (nocc nvir, naux) tensor each. The derivative
   !! integrals at fixed density are formed before them, once: a quartet's atoms may lie in as many as
   !! four batches. Seven nmo^2 matrices per perturbation stay on the host. One rank.
   !!
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cart, only: ncart => cart_ncart_of
   use trc_cphf, only: trc_cphf_options_t, trc_cphf_result_t, trc_cphf_solve_channels, trc_cphf_problem_t
   use trc_decontract, only: trc_decontract_options_t
   use trc_device_memory, only: device_memory_free_bytes, device_memory_fits
   use trc_df_hess_integrals, only: df_hess_integrals_3c_first, df_hess_integrals_3c_second, &
                                    df_hess_integrals_2c_first, df_hess_integrals_2c_second, DFH_LMAX, DFH_LMAX_AUX
   use trc_ecp_hess, only: trc_ecp_hess_skeleton, trc_ecp_hess_bytes
   use trc_ecp_types, only: trc_ecp_t
   use trc_eri, only: trc_eri_t
   use trc_error, only: error_t, ERROR_VALIDATION, ERROR_GENERIC
   use trc_hess_integrals, only: trc_hess_operator_t, hess_integrals_one_electron, hess_integrals_two_electron, &
                                 hess_integrals_core_matrices, hess_integrals_fock_matrices
   use trc_integrals, only: trc_df_3c
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_rimp2_relax, only: rimp2_relax_metric_factor, rimp2_relax_z_to_cart, rimp2_relax_next_aux_block, &
                              rimp2_relax_reorder_last_two, rimp2_relax_zero_vector
   use trc_scf_hess, only: trc_hess_options_t, trc_hess_orbitals_t, trc_hess_result_t, trc_scf_hessian_rhf, &
                           trc_scf_hessian_ks, scf_hess_expand_orbitals, scf_hess_column_products
   use trc_sph, only: sph_mo_to_cart, sph_metric_cart_to_sph, sph_cols_sph_to_cart_block, sph_fold_cols_cart_to_sph
   use trc_scf_driver, only: trc_grid_cache_t
   use trc_scf_hess_pcm, only: trc_hess_continuum_t, trc_hess_pcm_t
   use trc_step_table, only: step_table_t
   use trc_xc_functional, only: trc_xc_functional_t, XC_FAMILY_MGGA
   use trc_xc_hess, only: trc_xc_hess_t
   implicit none
   private
   public :: trc_rimp2_hessian, trc_rimp2_hess_options_t, trc_rimp2_hess_result_t, trc_rimp2_hess_refusal

   type :: trc_rimp2_hess_options_t
      real(dp) :: eri_thresh = 1.0e-10_dp
      !! The SCF's integral threshold, of the pair list the fitted integrals run over too.
      type(trc_decontract_options_t) :: decontract
      !! The SCF's split policy for general contractions.
      type(trc_ecp_t) :: ecp
      !! The effective core potential in the SCF's core Hamiltonian, if any.
      integer :: nfrozen = 0
      !! Core orbitals left out of the correlation, the lowest.
      real(dp) :: conv_residual = 1.0e-8_dp
      !! The residual norm of the CPHF and Z-vector solves; the error is linear in it.
      integer :: atom_batch = 0
      !! Atoms whose amplitude derivatives are formed together. 0: TRC_HESS_ATOM_BATCH if set,
      !! else what the device's free memory holds.
      integer :: aux_block = 0
      !! Cartesian auxiliary functions per block of (mu nu|P) and its derivatives. 0: from the memory.
      integer :: group_size = 0
      !! Active occupied orbitals whose amplitude derivatives are held at once. 0: from the memory.
      type(trc_xc_functional_t) :: func
      !! The Kohn-Sham reference's functional, an LDA or GGA with or without global exact exchange:
      !! its own semilocal part and `exx`. Without kernels: Hartree-Fock.
      type(trc_hess_continuum_t) :: continuum
      !! The polarisable continuum the SCF ran in, if any.
      real(dp) :: scale = 1.0_dp
      !! c in E = E_ref + c E_RI-MP2, a double hybrid's perturbative fraction.
      logical :: verbose = .false.
      !! Log the timing tables, at PERFORMANCE.
   end type trc_rimp2_hess_options_t

   type :: trc_rimp2_hess_result_t
      real(dp), allocatable :: hess(:, :)
      !! (3 natm, 3 natm) Eh/Bohr^2 of E_ref + c E_RI-MP2. Not allocated after an error.
      real(dp), allocatable :: correlation(:, :)
      !! c E_RI-MP2's part of it.
      real(dp) :: e_corr = 0.0_dp
      !! E_RI-MP2 of the amplitudes used, without c.
      real(dp) :: asymmetry = 0.0_dp
      !! Largest |H - H^T| element of the correlation part before it was symmetrised.
      integer :: atom_batch = 0
   end type trc_rimp2_hess_result_t

   integer, parameter :: ST_SETUP = 1, ST_FIT = 2, ST_AMP = 3, ST_ZVEC = 4, ST_D2_REF = 5, ST_D2_FIT = 6, ST_FX = 7, &
                         ST_G = 8, ST_INT = 9, ST_TRANS = 10, ST_DK = 11, ST_DT = 12, ST_DGAM = 13, ST_LAG = 14, &
                         ST_ASSEMBLE = 15, NSTEP = 15
   character(len=20), parameter :: STEP_NAME(NSTEP) = [character(len=20) :: &
                                   "setup", "(ia|P), fit", "amplitudes", "Z-vector", "reference d2", &
                                   "fitted d2", "F^x, S^x", "G[D^x]", "(mu nu|P)^x", "(ia|P)^x", "(ia|jb)^x", &
                                   "t^x, d0^x", "Gamma^x", "Lagrangian^x, 3c", "assembly"]

   integer, parameter :: GROUP_MAX = 8
   !! Occupied orbitals per amplitude group when memory allows (trc_rimp2_relax's NG_BEST).
   integer, parameter :: AUX_BLOCK_MAX = 256
   integer, parameter :: FOCK_BATCH_MAX = 12
   !! Densities per Fock pass, trc_scf_hess' CPHF_BATCH_MAX.
   real(dp), parameter :: MEMORY_SHARE = 0.85_dp
   !! Of the free device memory, what the batches may plan with.
   real(dp), parameter :: HOST_BUDGET = 4.0e9_dp
   !! Bytes the batches plan with on the host build.

   type :: work_t
      !! One Hessian's dimensions, settings and arrays. Device arrays are mapped one by one, never
      !! the type.
      integer :: n = 0, nw = 0, m = 0, nocc = 0, nf = 0, no = 0, nv = 0, nov = 0, nx = 0, nxc = 0, natm = 0, ndof = 0
      !! Cartesian functions, the engine's, orbitals; occupied, frozen, active, virtual; active times
      !! virtual; fitting functions, Cartesian ones; atoms, perturbations.
      integer :: ng = 1, nblk = 1, na = 1, nfock = 1, nskel = 1
      !! Occupied orbitals per group, auxiliary functions per block, atoms per batch, densities per
      !! Fock pass, atoms per pass of the derivative integrals at fixed density.
      logical :: whole = .false.
      !! u and one u^Y are held whole.
      real(dp), allocatable :: c(:, :), cw(:, :), eps(:)
      !! Orbitals over the Cartesian and over the engine's functions.
      real(dp), allocatable :: jl(:, :), dj(:, :, :)
      !! The metric's Cholesky factor, and d(P|Q)/dR(P).
      real(dp), allocatable :: cfit(:, :), gam(:, :), t(:, :)
      !! c and Gamma, (a + (i - 1) nv, P), and t, symmetric.
      real(dp), allocatable :: u(:, :)
      !! 2 t(b j, a i) - t(a j, b i), symmetric, if `whole`.
      real(dp), allocatable :: gamma2(:, :)
      real(dp), allocatable :: d0(:, :), d(:, :), wmo(:, :), gp0(:, :), t1(:, :)
      !! (m, m): d0, D, W, gp(I, Gamma) and T(D).
      integer, allocatable :: at_ao(:), at_aux(:), at_auxc(:)
      !! The atom of every orbital function, fitting function and Cartesian fitting function.
      real(dp), allocatable :: uvo(:, :, :)
      !! Host, (virtual, occupied, perturbations): the reference Hessian's CPHF solutions.
      real(dp), allocatable :: col_u(:, :), col_g(:, :), col_a(:, :), col_f(:, :), col_d(:, :)
      !! Host, (m^2, perturbations): U; dG; 2 (F D + S W) + 4 G^X[D] (occupied); F^X; d0^X.
      real(dp), allocatable :: col_s(:, :), col_gxd(:, :)
      !! Host, (m^2, perturbations): S^X and G^X[D] at fixed coefficients.
      real(dp), allocatable :: gx(:, :)
      !! Host, (m^2, perturbations): G[D_HF^X] over all orbitals, if the reference Hessian had it.
      real(dp), allocatable :: fitted(:, :)
      !! Host: 4 Gamma_ao^Y.(mu nu|P)^X - 2 gamma^Y.J^X, X the row.
      type(trc_pairlist_t) :: pl
      type(trc_cphf_problem_t) :: cp
      !! The reference's response potential and its orbitals.
      type(trc_hess_operator_t) :: op
      !! The reference's two-electron part.
      logical :: kohn_sham = .false.
      !! `cp`'s kernel is the functional's trc_xc_hess_t.
      real(dp) :: xc_bytes = 0.0_dp
      !! What its passes take of the device.
      real(dp) :: pcm_bytes = 0.0_dp
      !! What the continuum's take, `cp`'s solvent.
      real(dp), allocatable :: dks(:, :, :), prel(:, :, :)
      !! (n, n, 1), Kohn-Sham: the reference's density and P = C D C^T.
      type(trc_ecp_t) :: ecp
      type(step_table_t) :: steps
   end type work_t

   type :: batch_t
      !! One batch of atoms' device arrays, the last index the perturbation.
      integer :: a0 = 0, ny = 0
      !! The atom before the first, and the perturbations.
      real(dp), allocatable :: f(:, :, :), s(:, :, :), gxd(:, :, :)
      !! F^Y, S^Y and G^Y[D] at fixed coefficients, over all orbitals.
      real(dp), allocatable :: u(:, :, :), cy(:, :, :), df(:, :, :), dd0(:, :, :)
      !! U, C U, the whole derivative of the MO Fock matrix, d0^Y.
      real(dp), allocatable :: kd(:, :, :)
      !! f_xc'[D_KS^Y, P] over all orbitals, Kohn-Sham only.
      real(dp), allocatable :: ov(:, :, :)
      !! (nov, nx, perturbations): (ia|P)^Y, then Gamma^Y in its place.
      real(dp), allocatable :: ro(:, :, :), rv(:, :, :)
      !! gp(I, Gamma)^Y with its first index over the functions: active and virtual columns.
   end type batch_t

contains

   subroutine trc_rimp2_hessian(b, aux, la, orbitals, opts, res, error, grids)
      !! The Hessian of E_ref + c E_RI-MP2 at converged closed-shell orbitals, into res%hess.
      type(trc_basis_t), intent(inout) :: b, aux
      type(trc_linalg_t), intent(inout) :: la
      type(trc_hess_orbitals_t), intent(in) :: orbitals
      !! One spin channel on the host, in the SCF's own space (spherical or Cartesian), ascending
      !! energies, as many as there are functions: the space left when the SCF drops linear
      !! dependencies moves with the nuclei, which the equations do not have.
      type(trc_rimp2_hess_options_t), intent(in) :: opts
      type(trc_rimp2_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: error
      type(trc_grid_cache_t), intent(in), optional :: grids
      !! The SCF's integration grids, for a Kohn-Sham reference.

      type(work_t) :: w
      type(trc_xc_functional_t) :: func
      type(trc_hess_options_t) :: ref_opts
      type(trc_hess_result_t) :: ref
      type(trc_eri_t) :: eri
      character(len=:), allocatable :: why, held
      real(dp), allocatable :: half(:, :), corr(:, :)
      integer :: a0

      why = refusal(b, aux, orbitals, opts)
      if (len(why) == 0 .and. opts%func%nk > 0) then
         why = "a Kohn-Sham reference needs the SCF's integration grids"
         if (present(grids)) then
            if (grids%grid_built) why = ""
         end if
      end if
      if (len(why) > 0) then
         call error%set(ERROR_VALIDATION, "the analytic RI-MP2 Hessian: "//why)
         return
      end if

      ! Before the reference's own Hessian, which costs far more than finding out.
      call dimensions(w, b, aux, orbitals, opts)
      if (.not. fits_device(w, error)) return
      ref_opts%eri_thresh = opts%eri_thresh
      ref_opts%decontract = opts%decontract
      ref_opts%ecp = opts%ecp
      ref_opts%continuum = opts%continuum
      ref_opts%conv_residual = opts%conv_residual
      ref_opts%keep_response = .true.
      ref_opts%verbose = opts%verbose
      func = opts%func
      if (func%nk > 0) then
         ! The Kohn-Sham part of a double hybrid, whose perturbative one is this module's.
         func%pt2_cos = 0.0_dp
         func%pt2_css = 0.0_dp
         call trc_scf_hessian_ks(b, la, orbitals, func, grids, ref_opts, ref, error)
      else
         associate (nocc => orbitals%nocc(1))
            call trc_scf_hessian_rhf(b, la, nocc, orbitals%c(:, :, 1), orbitals%eps(:, 1), ref_opts, ref, error)
         end associate
      end if
      if (error%has_error()) return

      call setup(w, b, aux, la, eri, orbitals, opts)
      if (func%nk > 0) call kohn_sham_setup(w, b, la, func, grids)
      w%uvo = reshape(ref%u, [w%nv, w%nocc, w%ndof])
      call move_alloc(ref%fx, w%col_f)
      if (allocated(ref%gx)) call move_alloc(ref%gx, w%gx)
      call continuum_setup(w, b, la, opts, error)
      if (.not. error%has_error()) call choose_sizes(w, b, eri, opts, error)
      if (.not. error%has_error()) then
         call amplitudes(w, b, aux, la, res%e_corr)
         allocate (half(w%ndof, w%ndof), source=0.0_dp)
         !$acc enter data copyin(half)
         call fitted_skeleton(w, b, aux, la, half)
         call relaxation(w, b, eri, la, opts, error)
         if (.not. error%has_error()) then
            if (w%kohn_sham) call relaxed_kernel(w, b, la, func)
            call reference_skeleton(w, b, eri, la, half, error)
         end if
         if (error%has_error()) then
            !$acc exit data delete(half)
         end if
      end if
      if (.not. error%has_error()) then
         allocate (w%col_u(w%m**2, w%ndof), w%col_g(w%m**2, w%ndof), w%col_a(w%m**2, w%ndof), &
                   w%col_d(w%m**2, w%ndof))
         allocate (w%col_s(w%m**2, w%ndof), w%col_gxd(w%m**2, w%ndof))
         allocate (w%fitted(w%ndof, w%ndof), source=0.0_dp)
         held = to_string(w%ng)
         if (w%whole) held = "all"
         if (opts%verbose) call global_logger%info("  rimp2 hessian: "//to_string(w%na)//" atoms per batch, "// &
                                                   held//" occupied orbitals per group, "// &
                                                   to_string(w%nblk)//" auxiliary functions per block")
         do a0 = 0, w%natm - 1, w%nskel
            call derivative_matrices(w, b, eri, la, a0, half)
         end do
         if (w%whole) then
            allocate (w%u(w%nov, w%nov))
            !$acc enter data create(w%u)
            call spin_adapt(w%no, w%nv, w%nov, w%t, w%u)
         end if
         ! The densities of the passes below are the responses themselves, not search directions: what
         ! the screen skips is an error of the integral threshold's size in the potential.
         w%cp%density_screen = .true.
         do a0 = 0, w%natm - 1, w%na
            call perturb_batch(w, b, aux, eri, la, a0)
         end do
         !$acc exit data copyout(half)
      end if
      if (.not. error%has_error()) then
         call assemble(w, la, half, corr, res%asymmetry)
         corr = opts%scale*corr
         res%asymmetry = abs(opts%scale)*res%asymmetry
         ! A NaN is unordered: only "every element is finite" catches it.
         if (all(abs(corr) <= huge(1.0_dp))) then
            res%hess = ref%hess + corr
            call move_alloc(corr, res%correlation)
         else
            call error%set(ERROR_GENERIC, "the analytic RI-MP2 Hessian is not finite")
         end if
      end if
      res%atom_batch = w%na
      call teardown(w, eri)
      if (opts%verbose) then
         call global_logger%performance("  rimp2 hessian: asymmetry of the correlation part "// &
                                        to_string(res%asymmetry, "es9.2")//" Eh/Bohr^2")
         call w%steps%report(sum(w%steps%t), 0, 1)
      end if
   end subroutine trc_rimp2_hessian

   pure function trc_rimp2_hess_refusal(func) result(why)
      !! What this Hessian does not cover of a Kohn-Sham reference, or an empty string.
      type(trc_xc_functional_t), intent(in) :: func
      character(len=:), allocatable :: why
      why = ""
      if (func%nk > 0 .and. (func%family == XC_FAMILY_MGGA .or. func%exx_lr /= 0.0_dp .or. func%nlc_b /= 0.0_dp)) then
         why = "RI-MP2 over a Kohn-Sham reference with an LDA or GGA only, without range separation or VV10"
      else if (func%pt2_cos /= func%pt2_css) then
         why = "no double hybrid with spin-component scaling"
      end if
   end function trc_rimp2_hess_refusal

   function refusal(b, aux, orbitals, opts) result(why)
      !! Why this Hessian cannot run on these inputs, or "".
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_hess_orbitals_t), intent(in) :: orbitals
      type(trc_rimp2_hess_options_t), intent(in) :: opts
      character(len=:), allocatable :: why
      integer :: nocc
      why = ""
      if (size(orbitals%nocc) /= 1 .or. size(orbitals%c, 3) /= 1) then
         why = "a closed shell with one set of orbitals only"
         return
      end if
      why = trc_rimp2_hess_refusal(opts%func)
      if (len(why) > 0) return
      nocc = orbitals%nocc(1)
      if (size(orbitals%c, 2) /= size(orbitals%eps, 1) .or. &
          size(orbitals%c, 1) /= merge(b%nao_sph, b%nao, b%spherical)) then
         why = "the orbitals do not fit the basis"
      else if (size(orbitals%c, 2) < size(orbitals%c, 1)) then
         why = "needs every basis function, and canonical orthogonalisation dropped "// &
               to_string(size(orbitals%c, 1) - size(orbitals%c, 2))
      else if (nocc < 1 .or. nocc >= size(orbitals%eps, 1)) then
         why = "needs at least one occupied and one virtual orbital"
      else if (opts%nfrozen < 0 .or. opts%nfrozen >= nocc) then
         why = "the frozen core must leave at least one occupied orbital to correlate"
      else if (aux%natm /= b%natm) then
         why = "the auxiliary basis is on a different number of atoms than the orbital basis"
      else if (maxval(abs(aux%at_r - b%at_r)) > 1.0e-10_dp) then
         why = "the auxiliary basis is on a different geometry than the orbital basis"
      else if (any(b%sh_at(1:b%nshell) == 0) .or. any(aux%sh_at(1:aux%nshell) == 0)) then
         why = "a shell centre matches no atom"
      else if (maxval(b%sh_l) > DFH_LMAX .or. maxval(aux%sh_l) > DFH_LMAX_AUX) then
         why = "this build has kernels up to l = "//to_string(DFH_LMAX)//" for the orbital and l = "// &
               to_string(DFH_LMAX_AUX)//" for the auxiliary basis, which have l = "//to_string(maxval(b%sh_l))// &
               " and "//to_string(maxval(aux%sh_l))
      end if
   end function refusal

   subroutine dimensions(w, b, aux, orbitals, opts)
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_hess_orbitals_t), intent(in) :: orbitals
      type(trc_rimp2_hess_options_t), intent(in) :: opts
      w%n = b%nao
      ! The engine's working basis may be larger: setup corrects it.
      w%nw = b%nao
      w%m = size(orbitals%eps, 1)
      w%nocc = orbitals%nocc(1)
      w%nf = opts%nfrozen
      w%ecp = opts%ecp
      w%no = w%nocc - w%nf
      w%nv = w%m - w%nocc
      w%nov = w%no*w%nv
      w%nxc = aux%nao
      w%nx = merge(aux%nao_sph, aux%nao, aux%spherical)
      w%natm = b%natm
      w%ndof = 3*b%natm
   end subroutine dimensions

   pure subroutine needs(w, whole, resident, per_atom, per_group, per_aux)
      !! Device bytes: what stays, and what each atom, occupied orbital of a group and auxiliary
      !! function of a block adds.
      type(work_t), intent(in) :: w
      logical, intent(in) :: whole
      !! u and one u^Y are held whole, not in groups.
      real(dp), intent(out) :: resident, per_atom, per_group, per_aux
      real(dp) :: n
      n = real(w%n, dp)
      ! t (and u, u^Y), c, Gamma and two more tensors of their shape.
      resident = 8.0_dp*(merge(3.0_dp, 1.0_dp, whole)*real(w%nov, dp)**2 + 4.0_dp*real(w%nov, dp)*real(w%nx, dp)) &
                 + w%xc_bytes + w%pcm_bytes
      ! Three perturbations' tensors and MO matrices.
      per_atom = 3.0_dp*8.0_dp*(real(w%nov, dp)*real(w%nx, dp) + 8.0_dp*n*real(w%m, dp))
      if (w%kohn_sham) per_atom = per_atom + 3.0_dp*8.0_dp*n*real(w%m, dp)
      per_group = merge(1.0_dp, 3.0_dp, whole)*8.0_dp*real(w%nov, dp)*real(w%nv, dp)
      ! (mu nu|P), its three derivatives and one atom's, the derivative density, and the half-transformed ones.
      per_aux = 8.0_dp*(6.0_dp*n*n + 7.0_dp*n*real(w%no, dp))
   end subroutine needs

   logical function fits_device(w, error) result(fits)
      !! Whether the smallest batches fit, with `error` set when they do not.
      type(work_t), intent(in) :: w
      type(error_t), intent(inout) :: error
      real(dp) :: resident, per_atom, per_group, per_aux
      call needs(w, .false., resident, per_atom, per_group, per_aux)
      fits = device_memory_fits(error, "the analytic RI-MP2 Hessian (its amplitudes, "//to_string(w%nov)// &
                                " squared, stay on the device)", &
                                int(resident + per_atom + per_group + 32.0_dp*per_aux, int64), &
                                "use a smaller basis or a device with more memory")
   end function fits_device

   subroutine setup(w, b, aux, la, eri, orbitals, opts)
      !! The orbitals over both function sets, the atom maps and the engine.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(inout) :: b, aux
      type(trc_linalg_t), intent(inout) :: la
      type(trc_eri_t), intent(inout) :: eri
      type(trc_hess_orbitals_t), intent(in) :: orbitals
      type(trc_rimp2_hess_options_t), intent(in) :: opts
      type(timer_type) :: tc
      real(dp), allocatable :: cs(:, :)
      integer :: sh
      call w%steps%init("rimp2 hess", STEP_NAME)
      call w%steps%step_on(la, ST_SETUP, tc)
      call b%to_device()
      call aux%to_device()
      call w%pl%build(b, opts%eri_thresh)
      call w%pl%to_device()
      call eri%build(b, opts%eri_thresh, decontract=opts%decontract)
      w%nw = eri%nao_w

      allocate (w%c(w%n, w%m), w%cw(w%nw, w%m))
      allocate (w%eps, source=orbitals%eps(:, 1))
      !$acc enter data create(w%c) copyin(w%eps)
      if (b%spherical) then
         allocate (cs, source=orbitals%c(:, :, 1))
         !$acc enter data copyin(cs)
         call sph_mo_to_cart(b, w%m, cs, w%c)
         !$acc exit data delete(cs)
         !$acc update self(w%c)
      else
         w%c = orbitals%c(:, :, 1)
         !$acc update device(w%c)
      end if
      call scf_hess_expand_orbitals(eri%dec, w%n, w%nw, w%m, w%c, w%cw)
      !$acc enter data copyin(w%cw)

      allocate (w%at_ao(w%n), w%at_aux(w%nx), w%at_auxc(w%nxc))
      do sh = 1, b%nshell
         w%at_ao(b%sh_ao(sh):b%sh_ao(sh) + ncart(b%sh_l(sh)) - 1) = b%sh_at(sh)
      end do
      do sh = 1, aux%nshell
         w%at_auxc(aux%sh_ao(sh):aux%sh_ao(sh) + ncart(aux%sh_l(sh)) - 1) = aux%sh_at(sh)
         if (aux%spherical) w%at_aux(aux%sh_ao_sph(sh):aux%sh_ao_sph(sh) + 2*aux%sh_l(sh)) = aux%sh_at(sh)
      end do
      if (.not. aux%spherical) w%at_aux = w%at_auxc
      !$acc enter data copyin(w%at_ao, w%at_aux, w%at_auxc)

      allocate (w%jl(w%nx, w%nx), w%dj(w%nx, w%nx, 3), w%gamma2(w%nx, w%nx))
      allocate (w%d0(w%m, w%m), w%d(w%m, w%m), w%wmo(w%m, w%m), w%gp0(w%m, w%m), w%t1(w%m, w%m))
      !$acc enter data create(w%jl, w%dj, w%gamma2, w%d0, w%d, w%wmo, w%gp0, w%t1)
      call w%steps%step_off(la, ST_SETUP, tc)
   end subroutine setup

   subroutine kohn_sham_setup(w, b, la, func, grids)
      !! The functional's terms at the reference's density.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_functional_t), intent(in) :: func
      type(trc_grid_cache_t), intent(in) :: grids
      w%kohn_sham = .true.
      w%op%k = func%exx
      w%cp%exchange%full = func%exx
      allocate (w%dks(w%n, w%n, 1), w%prel(w%n, w%n, 1))
      !$acc enter data create(w%dks, w%prel)
      call la%gemm("N", "T", w%n, w%n, w%nocc, 2.0_dp, w%c, w%n, w%c, w%n, 0.0_dp, w%dks, w%n)
      allocate (trc_xc_hess_t :: w%cp%kernel)
      select type (xc => w%cp%kernel)
      type is (trc_xc_hess_t)
         call xc%setup(b, la, func, grids%xg, grids%xg_nlc, w%dks)
         w%xc_bytes = xc%along_bytes()
      end select
   end subroutine kohn_sham_setup

   subroutine continuum_setup(w, b, la, opts, error)
      !! The solvent's cavity and operators, if there is one.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rimp2_hess_options_t), intent(in) :: opts
      type(error_t), intent(inout) :: error
      if (len_trim(opts%continuum%model) == 0) return
      allocate (trc_hess_pcm_t :: w%cp%solvent)
      select type (solvent => w%cp%solvent)
      type is (trc_hess_pcm_t)
         call solvent%setup(b, la, opts%continuum, opts%eri_thresh, error)
         if (.not. error%has_error()) w%pcm_bytes = solvent%along_bytes(b%natm)
      end select
   end subroutine continuum_setup

   subroutine relaxed_kernel(w, b, la, func)
      !! P, and the functional's derivatives along it.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_functional_t), intent(in) :: func
      call ao_density(la, w%n, w%m, w%c, w%d, w%prel)
      select type (xc => w%cp%kernel)
      type is (trc_xc_hess_t)
         call xc%along_setup(b, la, func, w%dks, w%prel)
      end select
   end subroutine relaxed_kernel

   subroutine teardown(w, eri)
      type(work_t), intent(inout) :: w
      type(trc_eri_t), intent(inout) :: eri
      if (allocated(w%t)) then
         !$acc exit data delete(w%cfit, w%gam, w%t)
         deallocate (w%cfit, w%gam, w%t)
      end if
      if (allocated(w%u)) then
         !$acc exit data delete(w%u)
         deallocate (w%u)
      end if
      if (allocated(w%cp%orb)) then
         !$acc exit data delete(w%cp%orb(1)%c)
      end if
      if (w%kohn_sham) then
         select type (xc => w%cp%kernel)
         type is (trc_xc_hess_t)
            call xc%release()
         end select
         !$acc exit data delete(w%dks, w%prel)
      end if
      if (allocated(w%cp%solvent)) then
         select type (solvent => w%cp%solvent)
         type is (trc_hess_pcm_t)
            call solvent%release()
         end select
      end if
      !$acc exit data delete(w%c, w%eps, w%cw, w%at_ao, w%at_aux, w%at_auxc)
      !$acc exit data delete(w%jl, w%dj, w%gamma2, w%d0, w%d, w%wmo, w%gp0, w%t1)
      call w%pl%release()
      call eri%release()
   end subroutine teardown

   subroutine choose_sizes(w, b, eri, opts, error)
      !! The batches from the free device memory: what stays resident (t, c, Gamma and one more
      !! tensor of their shape), the group's three amplitude
      !! buffers, the auxiliary block, and what is left in atoms.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(in) :: eri
      type(trc_rimp2_hess_options_t), intent(in) :: opts
      type(error_t), intent(inout) :: error
      real(dp) :: free, resident, per_atom, per_group, per_aux, n, fock, transient
      character(len=16) :: value
      integer :: asked, stat, length
      asked = opts%atom_batch
      if (asked <= 0) then
         call get_environment_variable("TRC_HESS_ATOM_BATCH", value, length, stat)
         if (stat == 0 .and. length > 0) then
            read (value, *, iostat=stat) asked
            if (stat /= 0 .or. asked < 1) then
               call error%set(ERROR_VALIDATION, "TRC_HESS_ATOM_BATCH must be a positive integer, got '"//trim(value)//"'")
               return
            end if
         end if
      end if
      n = real(w%n, dp)
      call needs(w, .false., resident, per_atom, per_group, per_aux)
      fock = 8.0_dp*(2.0_dp*n*n + 2.5_dp*real(eri%nao_w, dp)**2)
      if (.not. fits_device(w, error)) return
      free = real(device_memory_free_bytes(), dp)
      if (free < 0.0_dp) then
         free = max(HOST_BUDGET, 2.0_dp*(resident + per_atom + per_group + 32.0_dp*per_aux))
      else
         free = MEMORY_SHARE*free - real(trc_ecp_hess_bytes(b, w%ecp, 2), dp)
      end if
      if (opts%group_size <= 0) then
         call needs(w, .true., resident, per_atom, per_group, per_aux)
         w%whole = free >= resident + per_atom + per_group + 32.0_dp*per_aux
         if (.not. w%whole) call needs(w, .false., resident, per_atom, per_group, per_aux)
      end if
      free = max(0.0_dp, free - resident)
      ! The batches' tensors are not there yet.
      w%nskel = max(1, int(min(real(w%natm, dp), free/(24.0_dp*(real(w%nw, dp)**2 + 3.0_dp*real(w%m, dp)**2)))))
      if (asked > 0) w%nskel = min(asked, w%natm)
      w%ng = max(1, min(GROUP_MAX, w%no, int(0.25_dp*free/per_group)))
      if (opts%group_size > 0) w%ng = min(opts%group_size, w%no)
      free = max(0.0_dp, free - per_group*w%ng)
      w%nblk = max(1, min(AUX_BLOCK_MAX, w%nxc, int(0.3_dp*free/per_aux)))
      if (opts%aux_block > 0) w%nblk = opts%aux_block
      free = max(0.0_dp, free - per_aux*w%nblk)
      w%na = max(1, int(min(real(w%natm, dp), free/per_atom)))
      if (asked > 0) w%na = min(asked, w%natm)
      ! What the Fock passes may use: arrays that live only between them.
      transient = per_aux*w%nblk + merge(8.0_dp*real(w%nov, dp)**2, per_group*w%ng, w%whole)
      w%nfock = max(1, int(min(real(min(FOCK_BATCH_MAX, 3*w%na), dp), transient/fock)))
   end subroutine choose_sizes

   subroutine amplitudes(w, b, aux, la, e_corr)
      !! The metric and its derivative, c, t, Gamma, gamma and d0.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(out) :: e_corr
      type(trc_basis_t) :: part
      type(timer_type) :: tc
      real(dp), allocatable :: iov(:, :), djc(:, :, :), tens(:, :, :), h(:, :, :), q(:, :, :), ug(:, :), moo(:, :), mvv(:, :)
      integer :: s0, s1, p0, np, x, i0, ni, row, i

      call w%steps%step_on(la, ST_FIT, tc)
      allocate (w%cfit(w%nov, w%nx), w%gam(w%nov, w%nx), w%t(w%nov, w%nov), iov(w%nov, w%nx))
      !$acc enter data create(w%cfit, w%gam, w%t, iov)
      call rimp2_relax_metric_factor(aux, la, w%nx, w%nxc, w%jl)
      allocate (djc(w%nxc, w%nxc, 3))
      !$acc enter data create(djc)
      call df_hess_integrals_2c_first(aux, djc)
      do x = 1, 3
         if (aux%spherical) then
            call sph_metric_cart_to_sph(aux, la, djc(1, 1, x), w%dj(1, 1, x))
         else
            call copy(w%nx**2, djc(1, 1, x), w%dj(1, 1, x))
         end if
      end do
      !$acc exit data delete(djc)
      deallocate (djc)

      s0 = 1
      do while (s0 <= aux%nshell)
         call rimp2_relax_next_aux_block(aux, s0, w%nblk, s1, p0, np)
         call aux%subset(s0, s1, part)
         call part%to_device()
         allocate (tens(w%n, w%n, np), h(w%n, np, w%no), q(w%nv, np, w%no))
         !$acc enter data create(tens, h, q)
         call trc_df_3c(b, w%pl, part, tens)
         call la%gemm("T", "N", w%n*np, w%no, w%n, 1.0_dp, tens, w%n, w%c(1, w%nf + 1), w%n, 0.0_dp, h, w%n*np)
         call la%gemm("T", "N", w%nv, np*w%no, w%n, 1.0_dp, w%c(1, w%nocc + 1), w%n, h, w%n, 0.0_dp, q, w%nv)
         call store_block(w, aux, part, la, s0, np, q, iov)
         !$acc exit data delete(tens, h, q)
         deallocate (tens, h, q)
         call part%release()
         s0 = s1 + 1
      end do
      call copy_big(int(w%nov, int64)*w%nx, iov, w%cfit)
      call solve_metric(w, la, w%nov, w%cfit)
      call w%steps%step_off(la, ST_FIT, tc)

      call w%steps%step_on(la, ST_AMP, tc)
      call la%gemm("N", "T", w%nov, w%nov, w%nx, 1.0_dp, w%cfit, w%nov, iov, w%nov, 0.0_dp, w%t, w%nov)
      call divide(w%no, w%nv, w%m, w%nf, 1, w%no, w%eps, w%t)
      allocate (ug(w%nov, w%nv*w%ng), moo(w%no, w%no), mvv(w%nv, w%nv))
      !$acc enter data create(ug, moo, mvv)
      call rimp2_relax_zero_vector(int(w%nv, int64)**2, mvv)
      do i0 = 1, w%no, w%ng
         ni = min(w%ng, w%no - i0 + 1)
         row = (i0 - 1)*w%nv + 1
         call spin_adapt(w%no, w%nv, w%nv*ni, w%t(1, row), ug)
         call la%gemm("T", "N", w%nv*ni, w%nx, w%nov, 1.0_dp, ug, w%nov, w%cfit, w%nov, 0.0_dp, w%gam(row, 1), w%nov)
         call la%gemm("T", "N", w%no, ni, w%nov*w%nv, 1.0_dp, w%t, w%nov*w%nv, ug, w%nov*w%nv, 0.0_dp, moo(1, i0), w%no)
         do i = 1, ni
            call la%gemm("T", "N", w%nv, w%nv, w%nov, 1.0_dp, w%t(1, row + (i - 1)*w%nv), w%nov, &
                         ug(1, (i - 1)*w%nv + 1), w%nov, 1.0_dp, mvv, w%nv)
         end do
      end do
      call correlation_blocks(w%m, w%nf, w%no, w%nv, 1.0_dp, moo, mvv, w%d0)
      call la%gemm("T", "N", w%nx, w%nx, w%nov, 1.0_dp, w%gam, w%nov, w%cfit, w%nov, 0.0_dp, w%gamma2, w%nx)
      e_corr = 0.0_dp
      do x = 1, w%nx
         e_corr = e_corr + la%dot(w%nov, w%gam(1, x), iov(1, x))
      end do
      !$acc exit data delete(ug, moo, mvv, iov)
      call w%steps%step_off(la, ST_AMP, tc)
   end subroutine amplitudes

   subroutine store_block(w, aux, part, la, s0, np, q, tov)
      !! A block's (a, P, i) over Cartesian P into the (a i, P) tensor `tov` over the fitting functions.
      type(work_t), intent(in) :: w
      type(trc_basis_t), intent(in) :: aux, part
      !! The whole auxiliary basis, and the block's shells, the first of which is aux's s0.
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: s0, np
      real(dp), intent(in) :: q(w%nv, np, w%no)
      real(dp), intent(inout) :: tov(w%nov, w%nx)
      real(dp), allocatable :: r(:, :, :)
      if (aux%spherical) then
         allocate (r(w%nv, w%no, np))
         !$acc enter data create(r)
         call rimp2_relax_reorder_last_two(w%nv, np, w%no, q, r)
         call sph_fold_cols_cart_to_sph(part, la, w%nov, r, tov(1, aux%sh_ao_sph(s0)))
         !$acc exit data delete(r)
      else
         call rimp2_relax_reorder_last_two(w%nv, np, w%no, q, tov(1, aux%sh_ao(s0)))
      end if
   end subroutine store_block

   subroutine load_block(w, aux, s0, s1, np, tov, q)
      !! The other way: the shells s0..s1 of `tov`, a density over the fitting functions, as (a, P, i)
      !! over the Cartesian ones.
      type(work_t), intent(in) :: w
      type(trc_basis_t), intent(in) :: aux
      integer, intent(in) :: s0, s1, np
      real(dp), intent(in) :: tov(w%nov, w%nx)
      real(dp), intent(inout) :: q(w%nv, np, w%no)
      real(dp), allocatable :: r(:, :, :)
      if (aux%spherical) then
         allocate (r(w%nv, w%no, np))
         !$acc enter data create(r)
         call sph_cols_sph_to_cart_block(aux, s0, s1, w%nov, tov, r)
         call rimp2_relax_reorder_last_two(w%nv, w%no, np, r, q)
         !$acc exit data delete(r)
      else
         call rimp2_relax_reorder_last_two(w%nv, w%no, np, tov(1, aux%sh_ao(s0)), q)
      end if
   end subroutine load_block

   subroutine solve_metric(w, la, nrow, x)
      !! x := x J^-1
      type(work_t), intent(in) :: w
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: nrow
      real(dp), intent(inout) :: x(nrow, w%nx)
      call la%trsm("R", "L", "T", nrow, w%nx, 1.0_dp, w%jl, w%nx, x, nrow)
      call la%trsm("R", "L", "N", nrow, w%nx, 1.0_dp, w%jl, w%nx, x, nrow)
   end subroutine solve_metric

   subroutine fitted_skeleton(w, b, aux, la, half)
      !! gp(I, Gamma), and the fitted integrals' second derivatives, half of them into `half`.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(inout) :: half(3*w%natm, 3*w%natm)
      type(trc_basis_t) :: part
      type(timer_type) :: tc
      real(dp), allocatable :: tens(:, :, :), h(:, :, :), gr(:, :, :), g(:, :, :), y(:, :, :), ro(:, :), rv(:, :)
      real(dp), allocatable :: zfit(:, :), z(:, :)
      integer :: s0, s1, p0, np, k

      call w%steps%step_on(la, ST_D2_FIT, tc)
      allocate (ro(w%n, w%no), rv(w%n, w%nv))
      !$acc enter data create(ro, rv)
      call rimp2_relax_zero_vector(int(w%n, int64)*w%no, ro)
      call rimp2_relax_zero_vector(int(w%n, int64)*w%nv, rv)
      s0 = 1
      do while (s0 <= aux%nshell)
         call rimp2_relax_next_aux_block(aux, s0, w%nblk, s1, p0, np)
         call aux%subset(s0, s1, part)
         call part%to_device()
         allocate (tens(w%n, w%n, np), h(w%n, np, w%no), gr(w%nv, np, w%no), g(w%n, np, w%no), y(w%n, w%n, np))
         !$acc enter data create(tens, h, gr, g, y)
         call trc_df_3c(b, w%pl, part, tens)
         call load_block(w, aux, s0, s1, np, w%gam, gr)
         associate (n => w%n, no => w%no, nv => w%nv)
            call la%gemm("T", "N", n*np, no, n, 1.0_dp, tens, n, w%c(1, w%nf + 1), n, 0.0_dp, h, n*np)
            call la%gemm("N", "N", n, np*no, nv, 1.0_dp, w%c(1, w%nocc + 1), n, gr, nv, 0.0_dp, g, n)
            call la%gemm("N", "N", n, no, n*np, 1.0_dp, tens, n, g, n*np, 1.0_dp, ro, n)
            call la%gemm("N", "T", n, nv, np*no, 1.0_dp, h, n, gr, nv, 1.0_dp, rv, n)
            call la%gemm("N", "T", n, n*np, no, 1.0_dp, w%c(1, w%nf + 1), n, g, n*np, 0.0_dp, y, n)
         end associate
         ! 4 Gamma_ao, symmetric: twice the one-sided density plus its transpose.
         do k = 1, np
            call symmetrise(w%n, 2.0_dp, y(1, 1, k))
         end do
         call df_hess_integrals_3c_second(b, w%pl, part, y, half)
         !$acc exit data delete(tens, h, gr, g, y)
         deallocate (tens, h, gr, g, y)
         call part%release()
         s0 = s1 + 1
      end do
      call rimp2_relax_zero_vector(int(w%m, int64)**2, w%gp0)
      call la%gemm("T", "N", w%m, w%no, w%n, 1.0_dp, w%c, w%n, ro, w%n, 0.0_dp, w%gp0(1, w%nf + 1), w%m)
      call la%gemm("T", "N", w%m, w%nv, w%n, 1.0_dp, w%c, w%n, rv, w%n, 0.0_dp, w%gp0(1, w%nocc + 1), w%m)
      !$acc exit data delete(ro, rv)

      allocate (zfit(w%nx, w%nx), z(w%nxc, w%nxc))
      !$acc enter data create(zfit, z)
      call copy(w%nx**2, w%gamma2, zfit)
      call symmetrise(w%nx, -1.0_dp, zfit)
      call rimp2_relax_z_to_cart(aux, la, w%nx, w%nxc, zfit, z)
      call df_hess_integrals_2c_second(aux, z, half)
      !$acc exit data delete(zfit, z)
      call w%steps%step_off(la, ST_D2_FIT, tc)
   end subroutine fitted_skeleton

   subroutine relaxation(w, b, eri, la, opts, error)
      !! D, T(D) and W: the frozen-active block, the Z-vector, the energy-weighted density.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rimp2_hess_options_t), intent(in) :: opts
      type(error_t), intent(inout) :: error
      type(trc_cphf_options_t) :: copts
      type(trc_cphf_result_t) :: cres
      type(timer_type) :: tc
      real(dp), allocatable :: rhs(:, :), z(:, :)

      call w%steps%step_on(la, ST_ZVEC, tc)
      call copy(w%m**2, w%d0, w%d)
      call frozen_active(w%m, w%nf, w%nocc, w%eps, w%gp0, w%d)

      allocate (w%cp%orb(1))
      w%cp%orb(1)%nocc = w%nocc
      w%cp%orb(1)%nvirt = w%nv
      allocate (w%cp%orb(1)%c, source=w%c)
      allocate (w%cp%orb(1)%eps, source=w%eps)
      !$acc enter data copyin(w%cp%orb(1)%c)
      allocate (rhs(w%nv*w%nocc, 1), z(w%nv*w%nocc, 1))
      !$acc enter data create(rhs, z)
      call w%cp%init(eri, w%n, 1)
      call potential_mo(w, b, eri, la, 1, w%d, w%t1)
      call symmetrise(w%m, 1.0_dp, w%t1)
      call z_right_hand_side(w%m, w%nocc, w%nv, w%t1, w%gp0, rhs)
      copts%conv_residual = opts%conv_residual
      call trc_cphf_solve_channels(b, eri, la, w%cp, rhs, z, copts, cres)
      if (cres%converged) then
         call add_rotation(w%m, w%nocc, w%nv, z, w%d)
         call potential_mo(w, b, eri, la, 1, w%d, w%t1)
         call symmetrise(w%m, 1.0_dp, w%t1)
         call energy_weighted(w%m, w%nocc, w%eps, w%d, w%t1, w%gp0, w%wmo)
         call symmetrise(w%m, 0.5_dp, w%wmo)
      else
         call error%set(ERROR_GENERIC, "the analytic RI-MP2 Hessian: the Z-vector did not converge -- "// &
                        trim(cres%message))
      end if
      call w%cp%release()
      !$acc exit data delete(rhs, z)
      call w%steps%step_off(la, ST_ZVEC, tc)
   end subroutine relaxation

   subroutine potential_mo(w, b, eri, la, nd, dmo, gmo)
      !! gmo(:, :, k) = C^T G[C dmo(:, :, k) C^T] C for `nd` symmetric MO densities.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nd
      real(dp), intent(in) :: dmo(w%m, w%m, nd)
      real(dp), intent(inout) :: gmo(w%m, w%m, nd)
      integer :: k0, nk
      do k0 = 0, nd - 1, w%cp%nb
         nk = min(w%cp%nb, nd - k0)
         call densities_to_ao(w, la, nk, dmo(1, 1, k0 + 1))
         call w%cp%build(b, eri, la, nk)
         call potentials_to_mo(w, la, nk, gmo(1, 1, k0 + 1))
      end do
   end subroutine potential_mo

   subroutine kernel_response_mo(w, b, la, nd, dmo, kmo)
      !! kmo(:, :, k) = C^T f_xc'[C dmo(:, :, k) C^T, P] C, of a Kohn-Sham reference.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nd
      real(dp), intent(in) :: dmo(w%m, w%m, nd)
      real(dp), intent(inout) :: kmo(w%m, w%m, nd)
      integer :: k0, nk
      do k0 = 0, nd - 1, w%cp%nb
         nk = min(w%cp%nb, nd - k0)
         call densities_to_ao(w, la, nk, dmo(1, 1, k0 + 1))
         call rimp2_relax_zero_vector(int(w%n, int64)**2*nk, w%cp%g)
         select type (xc => w%cp%kernel)
         type is (trc_xc_hess_t)
            call xc%along_add(b, la, nk, w%cp%d, w%cp%g)
         end select
         call potentials_to_mo(w, la, nk, kmo(1, 1, k0 + 1))
      end do
   end subroutine kernel_response_mo

   subroutine densities_to_ao(w, la, nk, dmo)
      !! The first `nk` of cp%d from MO densities.
      type(work_t), intent(inout) :: w
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nk
      real(dp), intent(in) :: dmo(w%m, w%m, nk)
      real(dp), allocatable :: half(:, :)
      integer :: k
      allocate (half(w%n, w%m))
      !$acc enter data create(half)
      do k = 1, nk
         call la%gemm("N", "N", w%n, w%m, w%m, 1.0_dp, w%c, w%n, dmo(1, 1, k), w%m, 0.0_dp, half, w%n)
         call la%gemm("N", "T", w%n, w%n, w%m, 1.0_dp, half, w%n, w%c, w%n, 0.0_dp, w%cp%d(1, 1, k, 1), w%n)
      end do
      !$acc exit data delete(half)
   end subroutine densities_to_ao

   subroutine potentials_to_mo(w, la, nk, gmo)
      !! The first `nk` of cp%g over the orbitals.
      type(work_t), intent(inout) :: w
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nk
      real(dp), intent(inout) :: gmo(w%m, w%m, nk)
      real(dp), allocatable :: half(:, :)
      integer :: k
      allocate (half(w%n, w%m))
      !$acc enter data create(half)
      do k = 1, nk
         call la%gemm("N", "N", w%n, w%m, w%n, 1.0_dp, w%cp%g(1, 1, k, 1), w%n, w%c, w%n, 0.0_dp, half, w%n)
         call la%gemm("T", "N", w%m, w%m, w%n, 1.0_dp, w%c, w%n, half, w%n, 0.0_dp, gmo(1, 1, k), w%m)
      end do
      !$acc exit data delete(half)
   end subroutine potentials_to_mo

   subroutine ao_density(la, n, m, c, dmo, dao)
      !! dao = C dmo C^T
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: n, m
      real(dp), intent(in) :: c(n, m), dmo(m, m)
      real(dp), intent(inout) :: dao(n, n)
      real(dp), allocatable :: half(:, :)
      allocate (half(n, m))
      !$acc enter data create(half)
      call la%gemm("N", "N", n, m, m, 1.0_dp, c, n, dmo, m, 0.0_dp, half, n)
      call la%gemm("N", "T", n, n, m, 1.0_dp, half, n, c, n, 0.0_dp, dao, n)
      !$acc exit data delete(half)
   end subroutine ao_density

   subroutine reference_skeleton(w, b, eri, la, half, error)
      !! P.h^XY + W.S^XY + Tr P G^XY[D_HF], half of it, into `half`; P and W the AO forms of D and W.
      !! Kohn-Sham: and E_xc^XY's derivative along P, but for what the atoms' passes add.
      !! The kernels take one density, E2(X) = 1/2 Tr X G^XY[X]. The bilinear form is
      !! (E2(D_HF + P) - E2(D_HF - P))/2: two passes.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(inout) :: half(3*w%natm, 3*w%natm)
      type(error_t), intent(inout) :: error
      type(timer_type) :: tc
      real(dp), allocatable :: p(:, :), wao(:, :), dhf(:, :), dpm(:, :), part(:, :)
      integer(int64) :: nkept
      integer :: s
      call w%steps%step_on(la, ST_D2_REF, tc)
      allocate (p(w%n, w%n), wao(w%n, w%n))
      !$acc enter data create(p, wao)
      call ao_density(la, w%n, w%m, w%c, w%d, p)
      call ao_density(la, w%n, w%m, w%c, w%wmo, wao)
      call scale(int(w%n, int64)**2, -1.0_dp, wao)     ! the kernels' overlap term is -W.S
      call hess_integrals_one_electron(b, w%pl, wao, p, half)
      call trc_ecp_hess_skeleton(b, w%ecp, p, half, error)
      if (allocated(w%cp%solvent) .and. .not. error%has_error()) then
         ! `wao` is spent: the reference's density.
         call la%gemm("N", "T", w%n, w%n, w%nocc, 2.0_dp, w%c, w%n, w%c, w%n, 0.0_dp, wao, w%n)
         select type (solvent => w%cp%solvent)
         type is (trc_hess_pcm_t)
            call solvent%along_skeleton(b, la, wao, p, half)
         end select
      end if
      !$acc exit data delete(p, wao)
      deallocate (p, wao)
      if (error%has_error()) return
      if (w%kohn_sham) then
         select type (xc => w%cp%kernel)
         type is (trc_xc_hess_t)
            call xc%along_skeleton(b, la, w%dks, w%prel, half)
         end select
      end if

      allocate (p(w%nw, w%nw), dhf(w%nw, w%nw), dpm(w%nw, w%nw), part(3*w%natm, 3*w%natm))
      !$acc enter data create(p, dhf, dpm, part)
      call ao_density(la, w%nw, w%m, w%cw, w%d, p)
      call la%gemm("N", "T", w%nw, w%nw, w%nocc, 2.0_dp, w%cw, w%nw, w%cw, w%nw, 0.0_dp, dhf, w%nw)
      do s = 1, -1, -2
         call rimp2_relax_zero_vector(int(w%ndof, int64)**2, part)
         call combine(int(w%nw, int64)**2, 1.0_dp, dhf, real(s, dp), p, dpm)
         call hess_integrals_two_electron(eri, dpm, w%natm, part, nkept, w%op)
         call axpy(int(w%ndof, int64)**2, 0.5_dp*s, part, half)
      end do
      !$acc exit data delete(p, dhf, dpm, part)
      call w%steps%step_off(la, ST_D2_REF, tc)
   end subroutine reference_skeleton

   subroutine perturb_batch(w, b, aux, eri, la, a0)
      !! The perturbations of the batch of atoms after a0: every response, and the columns the assembly
      !! reads.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: a0
      type(batch_t) :: bt
      integer :: ny, k0
      ny = 3*min(w%na, w%natm - a0)
      k0 = 3*a0
      bt%a0 = a0
      bt%ny = ny
      allocate (bt%f(w%m, w%m, ny), bt%s(w%m, w%m, ny), bt%gxd(w%m, w%m, ny))
      bt%f = reshape(w%col_f(:, k0 + 1:k0 + ny), shape(bt%f))
      bt%s = reshape(w%col_s(:, k0 + 1:k0 + ny), shape(bt%s))
      bt%gxd = reshape(w%col_gxd(:, k0 + 1:k0 + ny), shape(bt%gxd))
      !$acc enter data copyin(bt%f, bt%s, bt%gxd)

      allocate (bt%u(w%m, w%m, ny), bt%cy(w%n, w%m, ny), bt%df(w%m, w%m, ny), bt%dd0(w%m, w%m, ny))
      !$acc enter data create(bt%u, bt%cy, bt%df, bt%dd0)
      if (w%kohn_sham) then
         allocate (bt%kd(w%m, w%m, ny))
         !$acc enter data create(bt%kd)
      end if
      call orbital_response(w, b, eri, la, bt)

      allocate (bt%ov(w%nov, w%nx, ny))
      !$acc enter data create(bt%ov)
      call integral_response(w, b, aux, la, bt)
      call amplitude_response(w, la, bt)
      allocate (bt%ro(w%n, w%no, ny), bt%rv(w%n, w%nv, ny))
      !$acc enter data create(bt%ro, bt%rv)
      call lagrangian_response(w, b, aux, la, bt)
      !$acc exit data delete(bt%ov)
      deallocate (bt%ov)

      call store_columns(w, b, eri, la, bt)
      !$acc exit data delete(bt%f, bt%s, bt%gxd, bt%u, bt%cy, bt%df, bt%dd0, bt%ro, bt%rv)
      if (w%kohn_sham) then
         !$acc exit data delete(bt%kd)
      end if
   end subroutine perturb_batch

   subroutine derivative_matrices(w, b, eri, la, a0, half)
      !! S^Y and G^Y[P] of the `nskel` atoms after a0, C^T M C over all orbitals, to the host's columns.
      !! F^Y = h^Y + G^Y[D_HF] is the reference Hessian's. Kohn-Sham: G^Y[P] with V_xc^Y's derivative
      !! along P, and the rest of E_xc^XY's into `half`.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: a0
      real(dp), intent(inout) :: half(3*w%natm, 3*w%natm)
      type(timer_type) :: tc
      real(dp), allocatable :: s(:, :, :), gxd(:, :, :)
      real(dp), allocatable :: fx(:, :, :, :), ds(:, :, :), density(:, :), row(:, :)
      integer :: slot(w%natm)
      integer :: a, k, na, ny, col
      integer(int64) :: nkept
      call w%steps%step_on(la, ST_FX, tc)
      na = min(w%nskel, w%natm - a0)
      ny = 3*na
      allocate (s(w%m, w%m, ny), gxd(w%m, w%m, ny))
      !$acc enter data create(s, gxd)
      slot = 0
      do a = 1, na
         slot(a0 + a) = a
      end do
      allocate (fx(w%n, w%n, 3, na), ds(w%n, w%n, 3), row(w%n, w%n))
      !$acc enter data create(fx, ds, row)
      call rimp2_relax_zero_vector(size(fx, kind=int64), fx)
      ! ds too: the kernels write it only for the pairs in the list.
      call rimp2_relax_zero_vector(size(ds, kind=int64), ds)
      ! For S^Y: the reference's F^Y has this h^Y.
      call hess_integrals_core_matrices(b, w%pl, slot, na, fx, ds)
      do k = 1, ny
         a = (k + 2)/3
         ! An atom's S^Y is its rows of ds plus the transpose.
         call atom_rows(w%n, a0 + a, w%at_ao, ds(1, 1, k - 3*(a - 1)), row)
         call half_to_mo(la, w%n, w%m, w%c, row, 0.0_dp, s(1, 1, k))
      end do
      !$acc exit data delete(fx, ds, row)
      deallocate (fx, ds, row)

      allocate (fx(w%nw, w%nw, 3, na), density(w%nw, w%nw))
      !$acc enter data create(fx, density)
      call rimp2_relax_zero_vector(size(fx, kind=int64), fx)
      call ao_density(la, w%nw, w%m, w%cw, w%d, density)
      call hess_integrals_fock_matrices(eri, density, w%natm, slot, na, fx, nkept, w%op)
      do k = 1, ny
         a = (k + 2)/3
         call half_to_mo(la, w%nw, w%m, w%cw, fx(1, 1, k - 3*(a - 1), a), 0.0_dp, gxd(1, 1, k))
      end do
      !$acc exit data delete(fx, density)
      if (w%kohn_sham .or. allocated(w%cp%solvent)) then
         deallocate (fx)
         allocate (fx(w%n, w%n, 3, na))
         !$acc enter data create(fx)
         call rimp2_relax_zero_vector(size(fx, kind=int64), fx)
         if (w%kohn_sham) then
            select type (xc => w%cp%kernel)
            type is (trc_xc_hess_t)
               call xc%along_matrices(b, la, w%dks, w%prel, slot, fx, half)
            end select
         end if
         if (allocated(w%cp%solvent)) then
            select type (solvent => w%cp%solvent)
            type is (trc_hess_pcm_t)
               call solvent%along_matrices(b, la, slot, na, fx)
            end select
         end if
         do k = 1, ny
            a = (k + 2)/3
            call half_to_mo(la, w%n, w%m, w%c, fx(1, 1, k - 3*(a - 1), a), 1.0_dp, gxd(1, 1, k))
         end do
         !$acc exit data delete(fx)
      end if
      !$acc update self(s, gxd)
      do k = 1, ny
         col = 3*a0 + k
         w%col_s(:, col) = reshape(s(:, :, k), [w%m**2])
         w%col_gxd(:, col) = reshape(gxd(:, :, k), [w%m**2])
      end do
      !$acc exit data delete(s, gxd)
      call w%steps%step_off(la, ST_FX, tc)
   end subroutine derivative_matrices

   subroutine half_to_mo(la, n, m, c, h, beta, out)
      !! out = beta out + C^T (H + H^T) C
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: n, m
      real(dp), intent(in) :: c(n, m), h(n, n)
      real(dp), intent(in) :: beta
      real(dp), intent(inout) :: out(m, m)
      real(dp), allocatable :: t(:, :)
      allocate (t(n, m))
      !$acc enter data create(t)
      call la%gemm("N", "N", n, m, n, 1.0_dp, h, n, c, n, 0.0_dp, t, n)
      call la%gemm("T", "N", n, m, n, 1.0_dp, h, n, c, n, 1.0_dp, t, n)
      call la%gemm("T", "N", m, m, n, 1.0_dp, c, n, t, n, beta, out, m)
      !$acc exit data delete(t)
   end subroutine half_to_mo

   subroutine orbital_response(w, b, eri, la, bt)
      !! U, C U and the whole derivative of the MO Fock matrix.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(batch_t), intent(inout) :: bt
      type(timer_type) :: tc
      real(dp), allocatable :: uvo(:, :, :), g(:, :, :)
      integer :: k
      call w%steps%step_on(la, ST_G, tc)
      allocate (uvo, source=w%uvo(:, :, 3*bt%a0 + 1:3*bt%a0 + bt%ny))
      allocate (g(w%m, w%m, bt%ny))
      !$acc enter data copyin(uvo) create(g)
      ! bt%u holds D_HF's derivative until its potential is known.
      do k = 1, bt%ny
         call reference_density(w%m, w%nocc, w%nv, uvo(1, 1, k), bt%s(1, 1, k), bt%u(1, 1, k))
      end do
      if (allocated(w%gx)) then
         g = reshape(w%gx(:, 3*bt%a0 + 1:3*bt%a0 + bt%ny), shape(g))
         !$acc update device(g)
      end if
      if (w%kohn_sham .or. .not. allocated(w%gx)) then
         call w%cp%init(eri, w%n, min(w%nfock, bt%ny))
         if (.not. allocated(w%gx)) call potential_mo(w, b, eri, la, bt%ny, bt%u, g)
         if (w%kohn_sham) call kernel_response_mo(w, b, la, bt%ny, bt%u, bt%kd)
         call w%cp%release()
      end if
      do k = 1, bt%ny
         call rotation_matrix(w%m, w%nf, w%nocc, w%nv, w%eps, uvo(1, 1, k), bt%s(1, 1, k), bt%f(1, 1, k), g(1, 1, k), &
                              bt%u(1, 1, k))
         call fock_response(w%m, w%eps, bt%f(1, 1, k), g(1, 1, k), bt%u(1, 1, k), bt%df(1, 1, k))
         call la%gemm("N", "N", w%n, w%m, w%m, 1.0_dp, w%c, w%n, bt%u(1, 1, k), w%m, 0.0_dp, bt%cy(1, 1, k), w%n)
      end do
      !$acc exit data delete(uvo, g)
      call w%steps%step_off(la, ST_G, tc)
   end subroutine orbital_response

   subroutine integral_response(w, b, aux, la, bt)
      !! The whole derivative of (ia|P), C_v^T (T^Y C_o + T C_o^Y) + C_v^Y^T T C_o, in bt%ov.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_linalg_t), intent(inout) :: la
      type(batch_t), intent(inout) :: bt
      type(trc_basis_t) :: part
      type(timer_type) :: tc
      real(dp), allocatable :: tens(:, :, :), da(:, :, :, :), dt(:, :, :), h0(:, :, :), h(:, :, :), q(:, :, :)
      integer :: s0, s1, p0, np, k, a, x

      s0 = 1
      do while (s0 <= aux%nshell)
         call rimp2_relax_next_aux_block(aux, s0, w%nblk, s1, p0, np)
         call aux%subset(s0, s1, part)
         call part%to_device()
         allocate (tens(w%n, w%n, np), da(w%n, w%n, np, 3), dt(w%n, w%n, np))
         allocate (h0(w%n, np, w%no), h(w%n, np, w%no), q(w%nv, np, w%no))
         !$acc enter data create(tens, da, dt, h0, h, q)
         call w%steps%step_on(la, ST_INT, tc)
         call trc_df_3c(b, w%pl, part, tens)
         call df_hess_integrals_3c_first(b, w%pl, part, da)
         call w%steps%step_off(la, ST_INT, tc)
         call w%steps%step_on(la, ST_TRANS, tc)
         associate (n => w%n, no => w%no, nv => w%nv, o1 => w%nf + 1, v1 => w%nocc + 1)
            call la%gemm("T", "N", n*np, no, n, 1.0_dp, tens, n, w%c(1, o1), n, 0.0_dp, h0, n*np)
            do k = 1, bt%ny
               a = bt%a0 + (k + 2)/3
               x = k - 3*((k + 2)/3 - 1)
               call atom_derivative(n, np, a, w%at_ao, w%at_auxc(p0), da(1, 1, 1, x), dt)
               call la%gemm("T", "N", n*np, no, n, 1.0_dp, dt, n, w%c(1, o1), n, 0.0_dp, h, n*np)
               call la%gemm("T", "N", n*np, no, n, 1.0_dp, tens, n, bt%cy(1, o1, k), n, 1.0_dp, h, n*np)
               call la%gemm("T", "N", nv, np*no, n, 1.0_dp, w%c(1, v1), n, h, n, 0.0_dp, q, nv)
               call la%gemm("T", "N", nv, np*no, n, 1.0_dp, bt%cy(1, v1, k), n, h0, n, 1.0_dp, q, nv)
               call store_block(w, aux, part, la, s0, np, q, bt%ov(1, 1, k))
            end do
         end associate
         call w%steps%step_off(la, ST_TRANS, tc)
         !$acc exit data delete(tens, da, dt, h0, h, q)
         deallocate (tens, da, dt, h0, h, q)
         call part%release()
         s0 = s1 + 1
      end do
   end subroutine integral_response

   subroutine amplitude_response(w, la, bt)
      !! d0^Y and Gamma^Y = u^Y c + u c^Y, the latter over (ia|P)^Y in bt%ov, and -2 gamma^Y.J^X for
      !! every X, gamma^Y = Gamma^Y^T c + Gamma^T c^Y. With X = (ia|P)^Y - c J^Y/2,
      !!
      !!   c^Y = ((ia|P)^Y - c J^Y) J^-1,   (ia|jb)^Y = X c^T + c X^T,
      !!   D t^Y = (ia|jb)^Y + F^Y_ac t_icjb + F^Y_bc t_iajc - F^Y_ik t_kajb - F^Y_jk t_iakb.
      type(work_t), intent(inout) :: w
      type(trc_linalg_t), intent(inout) :: la
      type(batch_t), intent(inout) :: bt
      type(timer_type) :: tc
      real(dp), allocatable :: djy(:, :), cj(:, :), dc(:, :), moo(:, :), mvv(:, :), dg(:, :), contracted(:, :), du(:, :)
      integer(int64) :: ntensor
      integer :: k, a, x
      associate (no => w%no, nv => w%nv, nov => w%nov, nx => w%nx)
         ntensor = int(nov, int64)*nx
         allocate (djy(nx, nx), cj(nov, nx), dc(nov, nx), moo(no, no), mvv(nv, nv), dg(nx, nx), contracted(3, w%natm))
         !$acc enter data create(djy, cj, dc, moo, mvv, dg, contracted)
         if (w%whole) then
            allocate (du(nov, nov))
            !$acc enter data create(du)
         end if
         do k = 1, bt%ny
            a = bt%a0 + (k + 2)/3
            x = k - 3*((k + 2)/3 - 1)
            call w%steps%step_on(la, ST_TRANS, tc)
            call atom_metric(nx, a, w%at_aux, w%dj(1, 1, x), djy)
            call la%gemm("N", "N", nov, nx, nx, 1.0_dp, w%cfit, nov, djy, nx, 0.0_dp, cj, nov)
            call combine(ntensor, 1.0_dp, bt%ov(1, 1, k), -1.0_dp, cj, dc)
            call solve_metric(w, la, nov, dc)
            call axpy(ntensor, -0.5_dp, cj, bt%ov(1, 1, k))
            call w%steps%step_off(la, ST_TRANS, tc)
            if (w%whole) then
               call whole_response(w, la, bt%df(1, 1, k), dc, bt%ov(1, 1, k), du, moo, mvv)
            else
               ! `cj` is spent: Gamma^Y, while X is still read.
               call grouped_response(w, la, bt%df(1, 1, k), dc, bt%ov(1, 1, k), cj, moo, mvv)
               call copy_big(ntensor, cj, bt%ov(1, 1, k))
            end if
            ! t.u is stationary in the order of its factors: t^Y.u = t.u^Y, hence twice.
            call correlation_blocks(w%m, w%nf, no, nv, 2.0_dp, moo, mvv, bt%dd0(1, 1, k))
            call w%steps%step_on(la, ST_DGAM, tc)
            call la%gemm("T", "N", nx, nx, nov, 1.0_dp, bt%ov(1, 1, k), nov, w%cfit, nov, 0.0_dp, dg, nx)
            call la%gemm("T", "N", nx, nx, nov, 1.0_dp, w%gam, nov, dc, nov, 1.0_dp, dg, nx)
            call contract_metric(nx, w%natm, w%at_aux, dg, w%dj, contracted)
            !$acc update self(contracted)
            w%fitted(:, 3*bt%a0 + k) = w%fitted(:, 3*bt%a0 + k) - 2.0_dp*reshape(contracted, [w%ndof])
            call w%steps%step_off(la, ST_DGAM, tc)
         end do
         if (w%whole) then
            !$acc exit data delete(du)
         end if
         !$acc exit data delete(djy, cj, dc, moo, mvv, dg, contracted)
      end associate
   end subroutine amplitude_response

   subroutine whole_response(w, la, df, dc, ov, du, moo, mvv)
      !! One perturbation's t.u^Y blocks and Gamma^Y, u^Y held whole in `du`. The four terms of
      !! D t^Y and the two of (ia|jb)^Y are pairs of transposes, so
      !!
      !!   D t^Y = Z + Z^T,   Z(b j, a i) = sum_P X(b j, P) c(a i, P) + F^Y_bc t(c j, a i) - t(b j, a k) F^Y_ki,
      !!
      !! three GEMMs where the groups need six.
      type(work_t), intent(inout) :: w
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: df(w%m, w%m), dc(w%nov, w%nx)
      real(dp), intent(inout) :: ov(w%nov, w%nx)
      !! X on entry, Gamma^Y on return.
      real(dp), intent(inout) :: du(w%nov, w%nov), moo(w%no, w%no), mvv(w%nv, w%nv)
      type(timer_type) :: tc
      associate (no => w%no, nv => w%nv, nov => w%nov, nx => w%nx, m => w%m, o1 => w%nf + 1, v1 => w%nocc + 1)
         call w%steps%step_on(la, ST_DK, tc)
         call la%gemm("N", "T", nov, nov, nx, 1.0_dp, ov, nov, w%cfit, nov, 0.0_dp, du, nov)
         call w%steps%step_off(la, ST_DK, tc)
         call w%steps%step_on(la, ST_DT, tc)
         call la%gemm("N", "N", nv, no*nov, nv, 1.0_dp, df(v1, v1), m, w%t, nv, 1.0_dp, du, nv)
         call la%gemm("N", "N", nov*nv, no, no, -1.0_dp, w%t, nov*nv, df(o1, o1), m, 1.0_dp, du, nov*nv)
         call symmetric_response(no, nv, m, w%nf, w%eps, du)
         call la%gemm("T", "N", no, no, nov*nv, 1.0_dp, w%t, nov*nv, du, nov*nv, 0.0_dp, moo, no)
         ! Of either symmetric tensor's two virtual indices, the first is the one a GEMM can leave out.
         call la%gemm("N", "T", nv, nv, no*nov, 1.0_dp, w%t, nv, du, nv, 0.0_dp, mvv, nv)
         call w%steps%step_off(la, ST_DT, tc)
         call w%steps%step_on(la, ST_DGAM, tc)
         call la%gemm("N", "N", nov, nx, nov, 1.0_dp, du, nov, w%cfit, nov, 0.0_dp, ov, nov)
         call la%gemm("N", "N", nov, nx, nov, 1.0_dp, w%u, nov, dc, nov, 1.0_dp, ov, nov)
         call w%steps%step_off(la, ST_DGAM, tc)
      end associate
   end subroutine whole_response

   subroutine grouped_response(w, la, df, dc, ov, dgam, moo, mvv)
      !! The same with u^Y formed for a group of occupied orbitals at a time, the column index (a, i)
      !! of t(b j, a i), where the device cannot hold it whole.
      type(work_t), intent(inout) :: w
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: df(w%m, w%m), dc(w%nov, w%nx), ov(w%nov, w%nx)
      real(dp), intent(inout) :: dgam(w%nov, w%nx), moo(w%no, w%no), mvv(w%nv, w%nv)
      type(timer_type) :: tc
      type(trc_gemm_batch_t) :: shape_a, shape_j
      real(dp), allocatable :: ug(:, :), dt(:, :), du(:, :)
      integer :: i0, ni, row, i, col
      associate (no => w%no, nv => w%nv, nov => w%nov, nx => w%nx, m => w%m, o1 => w%nf + 1, v1 => w%nocc + 1)
         allocate (ug(nov, nv*w%ng), dt(nov, nv*w%ng), du(nov, nv*w%ng))
         !$acc enter data create(ug, dt, du)
         call rimp2_relax_zero_vector(size(mvv, kind=int64), mvv)
         do i0 = 1, no, w%ng
            ni = min(w%ng, no - i0 + 1)
            row = (i0 - 1)*nv + 1
            shape_a = trc_gemm_batch(nov, nv, nv, ni, ldb=m, sb=0_int64, transb="T")
            shape_j = trc_gemm_batch(nv, no, no, nv*ni, ldb=m, sb=0_int64)
            call w%steps%step_on(la, ST_DK, tc)
            call la%gemm("N", "T", nov, nv*ni, nx, 1.0_dp, ov, nov, w%cfit(row, 1), nov, 0.0_dp, dt, nov)
            call la%gemm("N", "T", nov, nv*ni, nx, 1.0_dp, w%cfit, nov, ov(row, 1), nov, 1.0_dp, dt, nov)
            call w%steps%step_off(la, ST_DK, tc)
            call w%steps%step_on(la, ST_DT, tc)
            call la%gemm_batched(shape_a, w%t(1, row), df(v1, v1), dt, beta=1.0_dp)
            call la%gemm("N", "N", nv, no*nv*ni, nv, 1.0_dp, df(v1, v1), m, w%t(1, row), nv, 1.0_dp, dt, nv)
            call la%gemm("N", "N", nov*nv, ni, no, -1.0_dp, w%t, nov*nv, df(o1, w%nf + i0), m, 1.0_dp, dt, nov*nv)
            call la%gemm_batched(shape_j, w%t(1, row), df(o1, o1), dt, alpha=-1.0_dp, beta=1.0_dp)
            call divide(no, nv, m, w%nf, i0, ni, w%eps, dt)
            call spin_adapt(no, nv, nv*ni, dt, du)
            call la%gemm("T", "N", no, ni, nov*nv, 1.0_dp, w%t, nov*nv, du, nov*nv, 0.0_dp, moo(1, i0), no)
            do i = 1, ni
               col = (i - 1)*nv
               call la%gemm("T", "N", nv, nv, nov, 1.0_dp, w%t(1, row + col), nov, du(1, col + 1), nov, 1.0_dp, mvv, nv)
            end do
            call w%steps%step_off(la, ST_DT, tc)
            call w%steps%step_on(la, ST_DGAM, tc)
            call spin_adapt(no, nv, nv*ni, w%t(1, row), ug)
            call la%gemm("T", "N", nv*ni, nx, nov, 1.0_dp, du, nov, w%cfit, nov, 0.0_dp, dgam(row, 1), nov)
            call la%gemm("T", "N", nv*ni, nx, nov, 1.0_dp, ug, nov, dc, nov, 1.0_dp, dgam(row, 1), nov)
            call w%steps%step_off(la, ST_DGAM, tc)
         end do
         !$acc exit data delete(ug, dt, du)
      end associate
   end subroutine grouped_response

   subroutine lagrangian_response(w, b, aux, la, bt)
      !! gp(I, Gamma)^Y with its first index over the functions, and 4 Gamma_ao^Y.(mu nu|P)^X for
      !! every X. With g = C_v Gamma and h = T C_o,
      !!
      !!   ro^Y = T^Y g + T g^Y,   rv^Y = h^Y Gamma^T + h Gamma^Y^T,   Gamma_ao^Y = C_o^Y g^T + C_o g^Y^T.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_linalg_t), intent(inout) :: la
      type(batch_t), intent(inout) :: bt
      type(trc_basis_t) :: part
      type(timer_type) :: tc
      real(dp), allocatable :: tens(:, :, :), da(:, :, :, :), dt(:, :, :), h0(:, :, :), h(:, :, :), g0(:, :, :), g(:, :, :)
      real(dp), allocatable :: gr(:, :, :), gy(:, :, :), y(:, :, :), contracted(:, :)
      integer :: s0, s1, p0, np, k, a, x

      allocate (contracted(3, w%natm))
      !$acc enter data create(contracted)
      call rimp2_relax_zero_vector(size(bt%ro, kind=int64), bt%ro)
      call rimp2_relax_zero_vector(size(bt%rv, kind=int64), bt%rv)
      s0 = 1
      do while (s0 <= aux%nshell)
         call rimp2_relax_next_aux_block(aux, s0, w%nblk, s1, p0, np)
         call aux%subset(s0, s1, part)
         call part%to_device()
         allocate (tens(w%n, w%n, np), da(w%n, w%n, np, 3), dt(w%n, w%n, np), y(w%n, w%n, np))
         allocate (h0(w%n, np, w%no), h(w%n, np, w%no), g0(w%n, np, w%no), g(w%n, np, w%no))
         allocate (gr(w%nv, np, w%no), gy(w%nv, np, w%no))
         !$acc enter data create(tens, da, dt, y, h0, h, g0, g, gr, gy)
         call w%steps%step_on(la, ST_INT, tc)
         call trc_df_3c(b, w%pl, part, tens)
         call df_hess_integrals_3c_first(b, w%pl, part, da)
         call w%steps%step_off(la, ST_INT, tc)
         call w%steps%step_on(la, ST_LAG, tc)
         call load_block(w, aux, s0, s1, np, w%gam, gr)
         associate (n => w%n, no => w%no, nv => w%nv, o1 => w%nf + 1, v1 => w%nocc + 1)
            call la%gemm("T", "N", n*np, no, n, 1.0_dp, tens, n, w%c(1, o1), n, 0.0_dp, h0, n*np)
            call la%gemm("N", "N", n, np*no, nv, 1.0_dp, w%c(1, v1), n, gr, nv, 0.0_dp, g0, n)
            do k = 1, bt%ny
               a = bt%a0 + (k + 2)/3
               x = k - 3*((k + 2)/3 - 1)
               call atom_derivative(n, np, a, w%at_ao, w%at_auxc(p0), da(1, 1, 1, x), dt)
               call load_block(w, aux, s0, s1, np, bt%ov(1, 1, k), gy)
               call la%gemm("N", "N", n, np*no, nv, 1.0_dp, bt%cy(1, v1, k), n, gr, nv, 0.0_dp, g, n)
               call la%gemm("N", "N", n, np*no, nv, 1.0_dp, w%c(1, v1), n, gy, nv, 1.0_dp, g, n)
               call la%gemm("N", "N", n, no, n*np, 1.0_dp, dt, n, g0, n*np, 1.0_dp, bt%ro(1, 1, k), n)
               call la%gemm("N", "N", n, no, n*np, 1.0_dp, tens, n, g, n*np, 1.0_dp, bt%ro(1, 1, k), n)
               call la%gemm("T", "N", n*np, no, n, 1.0_dp, dt, n, w%c(1, o1), n, 0.0_dp, h, n*np)
               call la%gemm("T", "N", n*np, no, n, 1.0_dp, tens, n, bt%cy(1, o1, k), n, 1.0_dp, h, n*np)
               call la%gemm("N", "T", n, nv, np*no, 1.0_dp, h, n, gr, nv, 1.0_dp, bt%rv(1, 1, k), n)
               call la%gemm("N", "T", n, nv, np*no, 1.0_dp, h0, n, gy, nv, 1.0_dp, bt%rv(1, 1, k), n)
               call la%gemm("N", "T", n, n*np, no, 1.0_dp, bt%cy(1, o1, k), n, g0, n*np, 0.0_dp, y, n)
               call la%gemm("N", "T", n, n*np, no, 1.0_dp, w%c(1, o1), n, g, n*np, 1.0_dp, y, n)
               call contract_tensor(n, np, w%natm, w%at_ao, w%at_auxc(p0), y, da, contracted)
               !$acc update self(contracted)
               w%fitted(:, 3*bt%a0 + k) = w%fitted(:, 3*bt%a0 + k) + 4.0_dp*reshape(contracted, [w%ndof])
            end do
         end associate
         call w%steps%step_off(la, ST_LAG, tc)
         !$acc exit data delete(tens, da, dt, y, h0, h, g0, g, gr, gy)
         deallocate (tens, da, dt, y, h0, h, g0, g, gr, gy)
         call part%release()
         s0 = s1 + 1
      end do
      !$acc exit data delete(contracted)
   end subroutine lagrangian_response

   subroutine store_columns(w, b, eri, la, bt)
      !! dG/dY and the other columns of the assembly (work_t), to the host.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(batch_t), intent(inout) :: bt
      type(timer_type) :: tc
      real(dp), allocatable :: density(:, :, :), g(:, :, :), dgp(:, :)
      integer :: k, col, m2
      call w%steps%step_on(la, ST_G, tc)
      m2 = w%m**2
      allocate (density(w%m, w%m, bt%ny), g(w%m, w%m, bt%ny))
      !$acc enter data create(density, g)
      ! The derivative of D's AO form at fixed multipliers, d0^Y + U D + D U^T.
      do k = 1, bt%ny
         call la%gemm("N", "N", w%m, w%m, w%m, 1.0_dp, bt%u(1, 1, k), w%m, w%d, w%m, 0.0_dp, density(1, 1, k), w%m)
         call symmetrise(w%m, 1.0_dp, density(1, 1, k))
         call axpy(int(m2, int64), 1.0_dp, bt%dd0(1, 1, k), density(1, 1, k))
      end do
      call w%cp%init(eri, w%n, min(w%nfock, bt%ny))
      call potential_mo(w, b, eri, la, bt%ny, density, g)
      call w%cp%release()
      call w%steps%step_off(la, ST_G, tc)

      call w%steps%step_on(la, ST_ASSEMBLE, tc)
      allocate (dgp(w%m, w%m))
      !$acc enter data create(dgp)
      do k = 1, bt%ny
         associate (m => w%m, n => w%n)
            ! gp(I, Gamma)^Y = C^T r^Y + U^T gp
            call la%gemm("T", "N", m, m, m, 1.0_dp, bt%u(1, 1, k), m, w%gp0, m, 0.0_dp, dgp, m)
            call la%gemm("T", "N", m, w%no, n, 1.0_dp, w%c, n, bt%ro(1, 1, k), n, 1.0_dp, dgp(1, w%nf + 1), m)
            call la%gemm("T", "N", m, w%nv, n, 1.0_dp, w%c, n, bt%rv(1, 1, k), n, 1.0_dp, dgp(1, w%nocc + 1), m)
            ! `density` is spent: dT(D) = 2 (G^Y[D] + G[D^Y]) + U^T T + T U there now.
            call la%gemm("N", "N", m, m, m, 1.0_dp, w%t1, m, bt%u(1, 1, k), m, 0.0_dp, density(1, 1, k), m)
            call symmetrise(m, 1.0_dp, density(1, 1, k))
            call axpy(int(m2, int64), 2.0_dp, bt%gxd(1, 1, k), density(1, 1, k))
            call axpy(int(m2, int64), 2.0_dp, g(1, 1, k), density(1, 1, k))
            if (w%kohn_sham) call axpy(int(m2, int64), 2.0_dp, bt%kd(1, 1, k), density(1, 1, k))
            ! `g` is spent too: dG/dY.
            call la%gemm("N", "N", m, m, m, 2.0_dp, bt%df(1, 1, k), m, w%d, m, 0.0_dp, g(1, 1, k), m)
            call stationarity_response(m, w%nocc, w%eps, bt%dd0(1, 1, k), density(1, 1, k), dgp, g(1, 1, k))
            ! 2 (F D + S W) + 4 G^Y[D] (occupied columns), in density
            call la%gemm("N", "N", m, m, m, 2.0_dp, bt%f(1, 1, k), m, w%d, m, 0.0_dp, density(1, 1, k), m)
            call la%gemm("N", "N", m, m, m, 2.0_dp, bt%s(1, 1, k), m, w%wmo, m, 1.0_dp, density(1, 1, k), m)
            call axpy(int(m, int64)*w%nocc, 4.0_dp, bt%gxd(1, 1, k), density(1, 1, k))
         end associate
      end do
      !$acc update self(bt%u, bt%dd0, g, density)
      do k = 1, bt%ny
         col = 3*bt%a0 + k
         w%col_u(:, col) = reshape(bt%u(:, :, k), [m2])
         w%col_g(:, col) = reshape(g(:, :, k), [m2])
         w%col_a(:, col) = reshape(density(:, :, k), [m2])
         w%col_d(:, col) = reshape(bt%dd0(:, :, k), [m2])
      end do
      !$acc exit data delete(density, g, dgp)
      call w%steps%step_off(la, ST_ASSEMBLE, tc)
   end subroutine store_columns

   subroutine assemble(w, la, half, corr, asymmetry)
      !! The correlation Hessian from the skeleton's half and the responses' columns.
      type(work_t), intent(inout) :: w
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: half(:, :)
      real(dp), allocatable, intent(out) :: corr(:, :)
      real(dp), intent(out) :: asymmetry
      type(timer_type) :: tc
      call w%steps%step_on(la, ST_ASSEMBLE, tc)
      corr = w%fitted
      call scf_hess_column_products(la, w%m**2, w%ndof, 1.0_dp, w%col_u, w%col_g, corr)
      call scf_hess_column_products(la, w%m**2, w%ndof, 1.0_dp, w%col_a, w%col_u, corr)
      call scf_hess_column_products(la, w%m**2, w%ndof, 1.0_dp, w%col_f, w%col_d, corr)
      asymmetry = maxval(abs(corr - transpose(corr)))
      corr = 0.5_dp*(corr + transpose(corr)) + half + transpose(half)
      call w%steps%step_off(la, ST_ASSEMBLE, tc)
   end subroutine assemble

   ! The elementwise device loops, each over explicit-shape dummies: a loop that names a
   ! derived type's component makes nvfortran map the whole object.

   subroutine copy(n, x, y)
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      call copy_big(int(n, int64), x, y)
   end subroutine copy

   subroutine copy_big(n, x, y)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer(int64) :: t
      do concurrent(t=1:n)
         y(t) = x(t)
      end do
   end subroutine copy_big

   subroutine scale(n, alpha, x)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: alpha
      real(dp), intent(inout) :: x(n)
      integer(int64) :: t
      do concurrent(t=1:n)
         x(t) = alpha*x(t)
      end do
   end subroutine scale

   subroutine axpy(n, alpha, x, y)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer(int64) :: t
      do concurrent(t=1:n)
         y(t) = y(t) + alpha*x(t)
      end do
   end subroutine axpy

   subroutine combine(n, alpha, x, beta, y, z)
      !! z = alpha x + beta y
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: alpha, beta
      real(dp), intent(in) :: x(n), y(n)
      real(dp), intent(inout) :: z(n)
      integer(int64) :: t
      do concurrent(t=1:n)
         z(t) = alpha*x(t) + beta*y(t)
      end do
   end subroutine combine

   subroutine symmetrise(n, alpha, a)
      !! a := alpha (a + a^T). An iteration owns the two elements of one unordered pair.
      integer, intent(in) :: n
      real(dp), intent(in) :: alpha
      real(dp), intent(inout) :: a(n, n)
      integer :: t, i, j
      real(dp) :: s
      do concurrent(t=0:n*n - 1) local(i, j, s)
         j = t/n + 1
         i = t - (j - 1)*n + 1
         if (i <= j) then
            s = alpha*(a(i, j) + a(j, i))
            a(i, j) = s
            a(j, i) = s
         end if
      end do
   end subroutine symmetrise

   subroutine spin_adapt(no, nv, ncol, t, u)
      !! u(b j, a i) = 2 t(b j, a i) - t(a j, b i), for `ncol` columns, whole sets of a.
      integer, intent(in) :: no, nv, ncol
      real(dp), intent(in) :: t(nv, no, nv, ncol/nv)
      real(dp), intent(inout) :: u(nv, no, nv, ncol/nv)
      integer(int64) :: s, nov8
      integer :: a, b, i, j, bj, ai
      nov8 = int(no, int64)*nv
      do concurrent(s=0:nov8*ncol - 1) local(a, b, i, j, bj, ai)
         ai = int(s/nov8)
         bj = int(s - ai*nov8)
         i = ai/nv + 1
         a = ai - (i - 1)*nv + 1
         j = bj/nv + 1
         b = bj - (j - 1)*nv + 1
         u(b, j, a, i) = 2.0_dp*t(b, j, a, i) - t(a, j, b, i)
      end do
   end subroutine spin_adapt

   subroutine divide(no, nv, m, nf, i0, ni, eps, t)
      !! t(b j, a i) := t(b j, a i)/(e_i + e_j - e_a - e_b), active occupied orbitals i0 .. i0 + ni - 1.
      integer, intent(in) :: no, nv, m, nf, i0, ni
      real(dp), intent(in) :: eps(m)
      real(dp), intent(inout) :: t(nv, no, nv, ni)
      integer(int64) :: s, nov8
      integer :: a, b, i, j, bj, ai
      nov8 = int(no, int64)*nv
      do concurrent(s=0:nov8*nv*ni - 1) local(a, b, i, j, bj, ai)
         ai = int(s/nov8)
         bj = int(s - ai*nov8)
         i = ai/nv + 1
         a = ai - (i - 1)*nv + 1
         j = bj/nv + 1
         b = bj - (j - 1)*nv + 1
         t(b, j, a, i) = t(b, j, a, i)/(eps(nf + i0 + i - 1) + eps(nf + j) - eps(nf + no + a) - eps(nf + no + b))
      end do
   end subroutine divide

   subroutine symmetric_response(no, nv, m, nf, eps, z)
      !! z := 2 y(b j, a i) - y(a j, b i), y = (z + z^T)/(e_i + e_j - e_a - e_b), in place. An iteration owns
      !! the four elements that {a, b} and {i, j} reach: y takes one value on each transposed pair of them.
      integer, intent(in) :: no, nv, m, nf
      real(dp), intent(in) :: eps(m)
      real(dp), intent(inout) :: z(nv, no, nv, no)
      integer(int64) :: s, nov8
      integer :: a, b, i, j, bj, ai
      real(dp) :: y, yx, denominator
      nov8 = int(no, int64)*nv
      do concurrent(s=0:nov8*nov8 - 1) local(a, b, i, j, bj, ai, y, yx, denominator)
         ai = int(s/nov8)
         bj = int(s - ai*nov8)
         i = ai/nv + 1
         a = ai - (i - 1)*nv + 1
         j = bj/nv + 1
         b = bj - (j - 1)*nv + 1
         if (j <= i .and. b <= a) then
            denominator = eps(nf + i) + eps(nf + j) - eps(nf + no + a) - eps(nf + no + b)
            y = (z(b, j, a, i) + z(a, i, b, j))/denominator
            yx = (z(a, j, b, i) + z(b, i, a, j))/denominator
            z(b, j, a, i) = 2.0_dp*y - yx
            z(a, i, b, j) = 2.0_dp*y - yx
            z(a, j, b, i) = 2.0_dp*yx - y
            z(b, i, a, j) = 2.0_dp*yx - y
         end if
      end do
   end subroutine symmetric_response

   subroutine correlation_blocks(m, nf, no, nv, factor, moo, mvv, d)
      !! d = factor (-(moo + moo^T) + (mvv + mvv^T)) in the active and the virtual block.
      integer, intent(in) :: m, nf, no, nv
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: moo(no, no), mvv(nv, nv)
      real(dp), intent(inout) :: d(m, m)
      integer :: t, p, q, nocc
      nocc = nf + no
      do concurrent(t=0:m*m - 1) local(p, q)
         q = t/m + 1
         p = t - (q - 1)*m + 1
         if (p > nocc .and. q > nocc) then
            d(p, q) = factor*(mvv(p - nocc, q - nocc) + mvv(q - nocc, p - nocc))
         else if (p > nf .and. q > nf .and. p <= nocc .and. q <= nocc) then
            d(p, q) = -factor*(moo(p - nf, q - nf) + moo(q - nf, p - nf))
         else
            d(p, q) = 0.0_dp
         end if
      end do
   end subroutine correlation_blocks

   subroutine frozen_active(m, nf, nocc, eps, gp, d)
      !! p_ci = -2 gp_ci/(e_c - e_i), both blocks of d.
      integer, intent(in) :: m, nf, nocc
      real(dp), intent(in) :: eps(m), gp(m, m)
      real(dp), intent(inout) :: d(m, m)
      integer :: t, c, i
      do concurrent(t=0:nf*(nocc - nf) - 1) local(c, i)
         i = t/nf + nf + 1
         c = t - (i - nf - 1)*nf + 1
         d(c, i) = -2.0_dp*gp(c, i)/(eps(c) - eps(i))
         d(i, c) = d(c, i)
      end do
   end subroutine frozen_active

   subroutine z_right_hand_side(m, nocc, nv, t1, gp, rhs)
      integer, intent(in) :: m, nocc, nv
      real(dp), intent(in) :: t1(m, m), gp(m, m)
      real(dp), intent(inout) :: rhs(nv, nocc)
      integer :: t, a, i
      do concurrent(t=0:nv*nocc - 1) local(a, i)
         i = t/nv + 1
         a = t - (i - 1)*nv + 1
         rhs(a, i) = t1(nocc + a, i) + 2.0_dp*(gp(nocc + a, i) - gp(i, nocc + a))
      end do
   end subroutine z_right_hand_side

   subroutine add_rotation(m, nocc, nv, z, d)
      integer, intent(in) :: m, nocc, nv
      real(dp), intent(in) :: z(nv, nocc)
      real(dp), intent(inout) :: d(m, m)
      integer :: t, a, i
      do concurrent(t=0:nv*nocc - 1) local(a, i)
         i = t/nv + 1
         a = t - (i - 1)*nv + 1
         d(nocc + a, i) = d(nocc + a, i) + z(a, i)
         d(i, nocc + a) = d(i, nocc + a) + z(a, i)
      end do
   end subroutine add_rotation

   subroutine energy_weighted(m, nocc, eps, d, t1, gp, w)
      integer, intent(in) :: m, nocc
      real(dp), intent(in) :: eps(m), d(m, m), t1(m, m), gp(m, m)
      real(dp), intent(inout) :: w(m, m)
      integer :: t, p, q
      do concurrent(t=0:m*m - 1) local(p, q)
         q = t/m + 1
         p = t - (q - 1)*m + 1
         w(p, q) = -(eps(p)*d(p, q) + 2.0_dp*gp(p, q))
         if (q <= nocc) w(p, q) = w(p, q) - t1(p, q)
      end do
   end subroutine energy_weighted

   subroutine reference_density(m, nocc, nv, uvo, s, d)
      !! The derivative of D_HF over the orbitals, 2 (U + U^T) in the occupied columns and rows.
      integer, intent(in) :: m, nocc, nv
      real(dp), intent(in) :: uvo(nv, nocc), s(m, m)
      real(dp), intent(inout) :: d(m, m)
      integer :: t, p, q
      do concurrent(t=0:m*m - 1) local(p, q)
         q = t/m + 1
         p = t - (q - 1)*m + 1
         if (p > nocc .and. q > nocc) then
            d(p, q) = 0.0_dp
         else if (p > nocc) then
            d(p, q) = 2.0_dp*uvo(p - nocc, q)
         else if (q > nocc) then
            d(p, q) = 2.0_dp*uvo(q - nocc, p)
         else
            d(p, q) = -2.0_dp*s(p, q)
         end if
      end do
   end subroutine reference_density

   subroutine rotation_matrix(m, nf, nocc, nv, eps, uvo, s, f, g, u)
      !! U of dC = C U (module header); g = C^T G[D_HF^Y] C.
      integer, intent(in) :: m, nf, nocc, nv
      real(dp), intent(in) :: eps(m), uvo(nv, nocc), s(m, m), f(m, m), g(m, m)
      real(dp), intent(inout) :: u(m, m)
      integer :: t, p, q
      do concurrent(t=0:m*m - 1) local(p, q)
         q = t/m + 1
         p = t - (q - 1)*m + 1
         if (p > nocc .and. q <= nocc) then
            u(p, q) = uvo(p - nocc, q)
         else if (p <= nocc .and. q > nocc) then
            u(p, q) = -s(p, q) - uvo(q - nocc, p)
         else if (p <= nf .and. q > nf .and. q <= nocc) then
            u(p, q) = -(f(p, q) - s(p, q)*eps(q) + g(p, q))/(eps(p) - eps(q))
         else if (q <= nf .and. p > nf .and. p <= nocc) then
            u(p, q) = -s(p, q) + (f(p, q) - s(p, q)*eps(p) + g(p, q))/(eps(q) - eps(p))
         else
            u(p, q) = -0.5_dp*s(p, q)
         end if
      end do
   end subroutine rotation_matrix

   subroutine fock_response(m, eps, f, g, u, df)
      !! df_pq = F^Y_pq + G[D_HF^Y]_pq + e_p U_pq + e_q U_qp
      integer, intent(in) :: m
      real(dp), intent(in) :: eps(m), f(m, m), g(m, m), u(m, m)
      real(dp), intent(inout) :: df(m, m)
      integer :: t, p, q
      do concurrent(t=0:m*m - 1) local(p, q)
         q = t/m + 1
         p = t - (q - 1)*m + 1
         df(p, q) = f(p, q) + g(p, q) + eps(p)*u(p, q) + eps(q)*u(q, p)
      end do
   end subroutine fock_response

   subroutine stationarity_response(m, nocc, eps, dd0, dt1, dgp, g)
      !! g += 2 e_p d0^Y + 2 T(D)^Y (occupied columns) + 4 gp^Y
      integer, intent(in) :: m, nocc
      real(dp), intent(in) :: eps(m), dd0(m, m), dt1(m, m), dgp(m, m)
      real(dp), intent(inout) :: g(m, m)
      integer :: t, p, q
      do concurrent(t=0:m*m - 1) local(p, q)
         q = t/m + 1
         p = t - (q - 1)*m + 1
         g(p, q) = g(p, q) + 2.0_dp*eps(p)*dd0(p, q) + 4.0_dp*dgp(p, q)
         if (q <= nocc) g(p, q) = g(p, q) + 2.0_dp*dt1(p, q)
      end do
   end subroutine stationarity_response

   subroutine atom_rows(n, atom, at, a, r)
      !! r = a in the rows of `atom`'s functions, zero elsewhere.
      integer, intent(in) :: n, atom
      integer, intent(in) :: at(n)
      real(dp), intent(in) :: a(n, n)
      real(dp), intent(inout) :: r(n, n)
      integer :: t, i, j
      do concurrent(t=0:n*n - 1) local(i, j)
         j = t/n + 1
         i = t - (j - 1)*n + 1
         r(i, j) = 0.0_dp
         if (at(i) == atom) r(i, j) = a(i, j)
      end do
   end subroutine atom_rows

   subroutine atom_metric(n, atom, at, dj, djy)
      !! (P|Q)^Y of one atom from d(P|Q)/dR(P).
      integer, intent(in) :: n, atom
      integer, intent(in) :: at(n)
      real(dp), intent(in) :: dj(n, n)
      real(dp), intent(inout) :: djy(n, n)
      integer :: t, p, q
      do concurrent(t=0:n*n - 1) local(p, q)
         q = t/n + 1
         p = t - (q - 1)*n + 1
         djy(p, q) = 0.0_dp
         if (at(p) == atom) djy(p, q) = dj(p, q)
         if (at(q) == atom) djy(p, q) = djy(p, q) + dj(q, p)
      end do
   end subroutine atom_metric

   subroutine atom_derivative(n, np, atom, at, atp, da, dt)
      !! (mu nu|P)^Y of one atom from d(mu nu|P)/dR(mu) (trc_df_hess_integrals' header).
      integer, intent(in) :: n, np, atom
      integer, intent(in) :: at(n), atp(np)
      real(dp), intent(in) :: da(n, n, np)
      real(dp), intent(inout) :: dt(n, n, np)
      integer(int64) :: t, n2
      integer :: mu, nu, p, r
      n2 = int(n, int64)**2
      do concurrent(t=0:n2*np - 1) local(mu, nu, p, r)
         p = int(t/n2) + 1
         r = int(t - (p - 1)*n2)
         nu = r/n + 1
         mu = r - (nu - 1)*n + 1
         dt(mu, nu, p) = 0.0_dp
         if (at(mu) == atom) dt(mu, nu, p) = da(mu, nu, p)
         if (at(nu) == atom) dt(mu, nu, p) = dt(mu, nu, p) + da(nu, mu, p)
         if (atp(p) == atom) dt(mu, nu, p) = dt(mu, nu, p) - da(mu, nu, p) - da(nu, mu, p)
      end do
   end subroutine atom_derivative

   subroutine contract_tensor(n, np, natm, at, atp, y, da, g)
      !! g(x, A) = sum y(mu, nu, P) (mu nu|P)^(A x) for every atom. An item is one (mu, P, x), its sum
      !! over nu private: + on mu's atom and - on P's.
      integer, intent(in) :: n, np, natm
      integer, intent(in) :: at(n), atp(np)
      real(dp), intent(in) :: y(n, n, np), da(n, n, np, 3)
      real(dp), intent(inout) :: g(3, natm)
      integer :: t, mu, nu, p, x, r
      real(dp) :: s
      call rimp2_relax_zero_vector(3_int64*natm, g)
      do concurrent(t=0:3*n*np - 1) local(mu, nu, p, x, r, s)
         x = t/(n*np) + 1
         r = t - (x - 1)*n*np
         p = r/n + 1
         mu = r - (p - 1)*n + 1
         s = 0.0_dp
         do nu = 1, n
            s = s + (y(mu, nu, p) + y(nu, mu, p))*da(mu, nu, p, x)
         end do
         !$acc atomic update
         g(x, at(mu)) = g(x, at(mu)) + s
         !$acc atomic update
         g(x, atp(p)) = g(x, atp(p)) - s
      end do
   end subroutine contract_tensor

   subroutine contract_metric(n, natm, at, z, dj, g)
      !! g(x, A) = sum z(P, Q) (P|Q)^(A x) for every atom.
      integer, intent(in) :: n, natm
      integer, intent(in) :: at(n)
      real(dp), intent(in) :: z(n, n), dj(n, n, 3)
      real(dp), intent(inout) :: g(3, natm)
      integer :: t, p, q, x
      real(dp) :: s
      call rimp2_relax_zero_vector(3_int64*natm, g)
      do concurrent(t=0:3*n - 1) local(p, q, x, s)
         x = t/n + 1
         p = t - (x - 1)*n + 1
         s = 0.0_dp
         do q = 1, n
            s = s + (z(p, q) + z(q, p))*dj(p, q, x)
         end do
         !$acc atomic update
         g(x, at(p)) = g(x, at(p)) + s
      end do
   end subroutine contract_metric

end module trc_rimp2_hess
