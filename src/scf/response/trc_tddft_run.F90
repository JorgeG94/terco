module trc_tddft_run
   !!
   !! TDDFT / TDHF excitation energies and the excited-state gradient of one root, from a
   !! converged closed-shell SCF. This is the entry the C ABI and the `terco` command line
   !! call, and the one to use from Fortran without assembling the pair list, integral
   !! engine, XC grid and reference by hand.
   !!
   !!     type(trc_tddft_run_options_t) :: opts
   !!     type(trc_tddft_run_result_t) :: res
   !!     call trc_scf_run(bas, nocc, nocc, sopts, scf)
   !!     opts%nroots = 4                ! TDA by default; opts%tda = .false. for the RPA
   !!     call trc_tddft_run_solve(bas, la, scf, nocc, sopts, opts, res)
   !!     opts%target_root = 2           ! 1-based
   !!     call trc_tddft_run_gradient(bas, la, scf, nocc, sopts, opts, res)
   !!     ! res%omega, res%osc, res%ynorm, res%grad (3, natm) of root 2
   !!
   !! It builds a pair list and four-centre engine at the SCF's screening threshold and
   !! decontraction policy, and for Kohn-Sham the XC grid. A caller that kept the SCF's
   !! `trc_grid_cache_t` passes it and nothing is rebuilt; otherwise the grid is
   !! regenerated from the same settings and its point count checked against the SCF's.
   !!
   !! Grid response is on by default: the SCF's grid moves with the nuclei, so the exact
   !! derivative of the excitation energy includes the motion of the points and partition
   !! weights. Set `grid_response` false for the Pulay-only gradient, which is what pyscf's
   !! tdrks computes (about 1e-5 Eh/bohr away on water PBE).
   !!
   !! Triplets: `opts%spin = TDDFT_SPIN_TRIPLET`, or TDDFT_SPIN_BOTH for both manifolds, each root
   !! labelled in `res%spin`. A triplet-unstable reference is an error that says so. Their gradients
   !! do not exist (refused).
   !!
   !! Refused in `res%err`, before any work (trc_tddft_run_refusal): UHF/UKS,
   !! meta-GGAs, range-separated and double hybrids, VV10, references with linearly
   !! dependent functions dropped (`scf%n_lindep > 0`, untested), f bases, roots outside
   !! 1..nroots, continuum solvents, and the gradient of a density-fitted reference.
   !!
   !! A density-fitted reference (`sopts%df`) is solved over the fit the SCF converged with
   !! (`dfjk`), so the energies are those of the fitted energy and the four-centre engine
   !! is never built. The pair list then serves only the transition dipoles.
   !!
   !! Spherical bases: integral, XC and multipole kernels stay Cartesian (trc_sph.F90), so
   !! the spherical orbitals are folded once per call in `tddft_run_state_build`, C_cart = T C_sph,
   !! and the density to T D T^T. The solver and gradient then run unchanged in Cartesian
   !! space with nmo = nao_sph, and every AO quantity is the exact Cartesian image of the
   !! spherical one. The fold is one host/device round trip per call, not per iteration.
   !!
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_eri, only: trc_eri_t
   use trc_scf_df, only: df_jk_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name
   use trc_dft_grid, only: dft_grid_t, dft_grid_build, dft_grid_options_t
   use trc_decontract, only: trc_decontract_options_t, decontract_options_for_exchange
   use trc_scf_settings, only: trc_scf_options_t, trc_scf_result_t, scf_settings_eri_thresh_env
   use trc_scf_context, only: trc_grid_cache_t
   use trc_sph, only: sph_mo_to_cart, sph_sph_to_cart
   use trc_tddft, only: trc_tddft_options_t, trc_tddft_result_t, trc_tddft_reference_t, trc_tddft_solve_rks, &
                        trc_tddft_solve_rks_fitted, trc_tddft_refuse_reason, &
                        TDDFT_SPIN_SINGLET, TDDFT_SPIN_TRIPLET, TDDFT_SPIN_BOTH
   use trc_tddft_grad, only: trc_tddft_grad_options_t, trc_tddft_gradient_rks
   use trc_tddft_rpa_grad, only: trc_tddft_rpa_gradient_rks
   implicit none
   private

   public :: trc_tddft_run_options_t, trc_tddft_run_result_t, trc_tddft_run_request_t, trc_tddft_run_solve_fitted_grid
   public :: trc_tddft_run_solve, trc_tddft_run_solve_fitted, trc_tddft_run_gradient, trc_tddft_run_refusal, trc_tddft_run_gap_note
   public :: trc_tddft_run_pair_label
   ! What trc_spin_coupling starts from too: the pair list, the engine, the grid and the folded reference of an SCF.
   public :: tddft_run_state_t, tddft_run_state_build, tddft_run_state_release
   public :: TDDFT_SPIN_SINGLET, TDDFT_SPIN_TRIPLET, TDDFT_SPIN_BOTH

   real(dp), parameter :: SCREEN_NEAR_DEGENERATE = 1.0e-6_dp
   !! Roots closer than this (hartree) have no unique gradient.

   type :: trc_tddft_run_options_t
      !! What to compute. Every default is the library's recommended one.
      integer :: nroots = 3
      !! Lowest roots wanted (at least 1); of each manifold with TDDFT_SPIN_BOTH.
      logical :: tda = .true.
      !! True: Tamm-Dancoff (CIS for Hartree-Fock). False: the full RPA.
      integer :: spin = TDDFT_SPIN_SINGLET
      !! TDDFT_SPIN_SINGLET, TDDFT_SPIN_TRIPLET or TDDFT_SPIN_BOTH: two solves on one reference, merged by
      !! energy into 2*nroots roots (`res%spin`). Gradients take the singlet alone.
      integer :: target_root = 1
      !! The root `trc_tddft_run_gradient` differentiates, 1-based, at most `nroots`.
      real(dp) :: conv_tol = 1.0e-8_dp
      !! The Davidson residual norm, tighter than trc_tddft's own 1e-6 because
      !! the gradient is first order in the amplitude error.
      integer :: max_iteration = 50
      !! Davidson iterations.
      integer :: missed_root_iterations = 0
      !! trc_tddft_options_t%missed_root_iterations: iterations after the probe in
      !! which candidate Ritz pairs beyond the buffer are still iterated. 0 iterates
      !! none (they are reported open; the default); a negative value is refused.
      logical :: density_screen = .true.
      !! trc_tddft_options_t%density_screen: screen the excited-state matvec's
      !! integrals by the trial densities (default), or not (slower; logged).
      !! The Z-vector of the gradient never screens this way.
      logical :: grid_response = .true.
      !! Kohn-Sham only: differentiate the grid's points and partition weights
      !! too, the exact derivative of terco's own energy. False: Pulay only.
      integer :: roots_per_sweep = 0
      !! trc_tddft_grad_options_t%roots_per_sweep; 0 takes its default. The
      !! gradient is of one root, so this changes nothing but the pass layout.
      real(dp) :: cpks_tol = 1.0e-9_dp
      !! The Z-vector's residual norm.
      integer :: cpks_max_iteration = 100
      logical :: verbose = .false.
   end type trc_tddft_run_options_t

   type :: trc_tddft_run_result_t
      !! The excitation energies of a solve, then the gradient of its target root.
      logical :: converged = .false.
      type(error_t) :: err
      !! The refusal or failure of the last call; no error when it succeeded.
      integer :: nroots = 0
      !! Roots held: the request's count, twice that when both manifolds were solved.
      integer :: iterations = 0
      !! Davidson iterations (the two solves' sum for both manifolds).
      integer :: nwindow_open = 0
      !! Candidate pairs the missed-root check left open (trc_tddft_result_t%nwindow_open), both solves'.
      logical :: tda = .true.
      !! The approximation of the solve this result holds; the gradient needs the same one.
      integer :: target_root = 0
      !! The root `grad` belongs to (0: no gradient yet).
      real(dp) :: e_scf = 0.0_dp
      !! The ground-state SCF energy the roots sit on.
      real(dp), allocatable :: omega(:)
      !! (nroots) excitation energies, hartree.
      integer, allocatable :: spin(:)
      !! (nroots) TDDFT_SPIN_SINGLET or TDDFT_SPIN_TRIPLET, each root's manifold.
      real(dp), allocatable :: osc(:)
      !! (nroots) oscillator strengths; zero for a triplet, by spin.
      real(dp), allocatable :: ynorm(:)
      !! (nroots) sum Y^2 (X.X - Y.Y = 1): zero for the TDA, the RPA's de-excitation weight.
      real(dp), allocatable :: tdip(:, :)
      !! (3, nroots) transition dipoles, atomic units.
      integer, allocatable :: hole(:), particle(:)
      !! (nroots) the dominant orbital pair of each root: the occupied orbital
      !! counted down from the HOMO (1 = HOMO) and the virtual counted up from
      !! the LUMO (1 = LUMO). Orbital phases and the order of a degenerate
      !! pair do not enter, so it is comparable between geometries.
      real(dp), allocatable :: weight(:)
      !! (nroots) the share of that pair, (X^2 - Y^2) of the pair over the sum.
      real(dp), allocatable :: grad(:, :)
      !! (3, natm) hartree/bohr: the full gradient of E_SCF + omega(target_root).
      integer :: cpks_iterations = 0
      type(trc_tddft_result_t) :: td
      !! The solver's own result, amplitudes included, for the gradient. Of the singlets when both were solved.
   end type trc_tddft_run_result_t

   type :: trc_tddft_run_request_t
      !! What a solve was asked for: the occupied count, the SCF's settings and the TDDFT options.
      integer :: nocc = 0
      type(trc_scf_options_t) :: sopts
      type(trc_tddft_run_options_t) :: opts
   end type trc_tddft_run_request_t

   type :: tddft_run_state_t
      !! What a solve or a gradient builds and tears down.
      type(trc_pairlist_t) :: pl
      type(trc_eri_t) :: eri
      type(trc_xc_grid_t) :: xg
      type(dft_grid_t) :: grid
      type(trc_xc_functional_t) :: func
      type(trc_tddft_reference_t) :: ref
      logical :: dft = .false.
      logical :: own_grid = .false.
      !! `xg` belongs to this state (to release); false when the cache's grid is used instead.
      logical :: from_cache = .false.
      !! The SCF's grid cache supplies the XC grid and its partition; `xg` is unused.
      logical :: built = .false.
      logical :: eri_built = .false.
      !! The four-centre engine exists (not for a density-fitted reference, which never uses it).
   end type tddft_run_state_t

contains

   function trc_tddft_run_refusal(sopts, opts, b, gradient) result(msg)
      !! Why this run cannot happen, or an empty string: the solver's own
      !! reasons (functional, spin), an unrestricted reference, an f basis,
      !! an out-of-range root, and with `gradient` the excited-state gradient of
      !! a density-fitted reference, which is not implemented yet. Answered from
      !! the settings alone.
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_tddft_run_options_t), intent(in) :: opts
      type(trc_basis_t), intent(in), optional :: b
      logical, intent(in), optional :: gradient
      character(len=256) :: msg
      type(trc_tddft_options_t) :: probe
      type(trc_xc_functional_t) :: func
      logical :: found

      probe%nroots = opts%nroots
      if (opts%spin /= TDDFT_SPIN_BOTH) probe%spin = opts%spin
      probe%missed_root_iterations = opts%missed_root_iterations
      msg = ""
      if (len_trim(sopts%functional) > 0) then
         found = xc_functional_by_name(trim(sopts%functional), func)
         if (.not. found) then
            msg = "trc_tddft: unknown functional '"//trim(sopts%functional)//"'"
         else
            msg = trc_tddft_refuse_reason(probe, func)
         end if
      else
         msg = trc_tddft_refuse_reason(probe)
      end if
      if (len_trim(msg) > 0) return
      if (opts%target_root < 1 .or. opts%target_root > opts%nroots) then
         msg = "trc_tddft: the target root "//to_string(opts%target_root)//" is outside 1.."//to_string(opts%nroots)
      else if (present(gradient) .and. opts%spin /= TDDFT_SPIN_SINGLET) then
         if (gradient) msg = "trc_tddft: excited-state gradients exist for singlets only; a triplet (or both-manifold) "// &
                             "run gives energies"
      end if
      if (len_trim(msg) > 0) return
      if (sopts%df .and. present(gradient)) then
         if (gradient) msg = "trc_tddft: the excited-state gradient over a density-fitted (--df) reference is not "// &
                             "implemented yet"
      end if
      if (len_trim(msg) > 0) return
      if (len_trim(sopts%pcm_model) > 0) then
         msg = "trc_tddft: a continuum solvent has no response here"
      end if
      if (len_trim(msg) > 0) return
      if (present(b)) then
         if (allocated(b%sh_l)) then
            ! The solver refuses an f basis too, but only after the SCF: the transition dipole needs
            ! multipole integrals, which stop at d. Asked here, a caller is refused before paying for it.
            msg = trc_tddft_refuse_reason(probe, lmax=maxval(b%sh_l))
         end if
      end if
   end function trc_tddft_run_refusal

   pure function trc_tddft_run_pair_label(hole, particle) result(text)
      !! "HOMO-1 -> LUMO+2": an orbital pair counted from the frontier orbitals (1 = HOMO, 1 = LUMO).
      integer, intent(in) :: hole, particle
      character(len=:), allocatable :: text
      text = "HOMO"
      if (hole > 1) text = text//"-"//to_string(hole - 1)
      text = text//" -> LUMO"
      if (particle > 1) text = text//"+"//to_string(particle - 1)
   end function trc_tddft_run_pair_label

   pure function trc_tddft_run_gap_note(omega, root, window) result(near)
      !! The nearest root of the set to `root` closer than `window` hartree
      !! (the index, 0 if none): the optimiser's check that the followed state
      !! is not about to cross another.
      real(dp), intent(in) :: omega(:)
      integer, intent(in) :: root
      real(dp), intent(in) :: window
      integer :: near
      integer :: k
      real(dp) :: best

      near = 0
      best = window
      do k = 1, size(omega)
         if (k == root) cycle
         if (abs(omega(k) - omega(root)) < best) then
            best = abs(omega(k) - omega(root))
            near = k
         end if
      end do
   end function trc_tddft_run_gap_note

   function run_reference_refusal(b, scf, reason) result(msg)
      !! `reason` if set, else why `scf` is not a reference this run can take: unrestricted, orbitals
      !! not square in the SCF's own space (nao_sph for a spherical basis, nao for a Cartesian one), or
      !! functions dropped for linear dependence (nmo < n; untested here, so refused).
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in) :: scf
      character(len=256), intent(in) :: reason
      character(len=256) :: msg
      integer :: nsp

      msg = reason
      if (len_trim(msg) > 0) return
      nsp = merge(b%nao_sph, b%nao, b%spherical)
      if (scf%nspin /= 1) then
         msg = "trc_tddft: needs a restricted reference (an unrestricted SCF is not implemented)"
      else if (scf%n_lindep /= 0) then
         msg = "trc_tddft: the reference dropped "//to_string(scf%n_lindep)//" functions for linear dependence, "// &
               "which is not implemented"
      else if (size(scf%cmo, 1) /= nsp .or. size(scf%cmo, 2) /= nsp) then
         msg = "trc_tddft: the reference's orbitals are not square in this basis ("//to_string(size(scf%cmo, 1))//" x "// &
               to_string(size(scf%cmo, 2))//", expected "//to_string(nsp)//" x "//to_string(nsp)//")"
      end if
   end function run_reference_refusal

   subroutine run_cartesian_orbitals(b, scf, ccart, dcart)
      !! The reference's orbitals and total density as Cartesian AO matrices: `scf`'s own for a Cartesian
      !! basis, C_cart = T C_sph (nao, nao_sph) and T D T^T for a spherical one (module header). The
      !! fold runs on the device and comes back to the host, where the reference is stored.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in) :: scf
      real(dp), allocatable, intent(out) :: ccart(:, :), dcart(:, :)
      real(dp), allocatable :: csph(:, :), dsph(:, :)
      integer :: ns

      if (.not. b%spherical) then
         ccart = scf%cmo(:, :, 1)
         dcart = scf%dmat(:, :, 1)
         return
      end if
      ns = b%nao_sph
      csph = scf%cmo(:, :, 1)
      dsph = scf%dmat(:, :, 1)
      allocate (ccart(b%nao, ns), dcart(b%nao, b%nao))
      !$acc enter data copyin(csph, dsph) create(ccart, dcart)
      call sph_mo_to_cart(b, ns, csph, ccart)
      call sph_sph_to_cart(b, dsph, dcart)
      !$acc update self(ccart, dcart)
      !$acc exit data delete(csph, dsph, ccart, dcart)
   end subroutine run_cartesian_orbitals

   subroutine tddft_run_state_build(b, scf, nocc, sopts, grid_response, state, err, cache)
      !! The pair list, the engine, the grid and the reference of `scf`.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      logical, intent(in) :: grid_response
      type(tddft_run_state_t), intent(inout) :: state
      type(error_t), intent(inout) :: err
      type(trc_grid_cache_t), intent(inout), optional :: cache
      type(trc_decontract_options_t) :: policy
      type(dft_grid_options_t) :: gopts
      real(dp) :: thresh
      real(dp), allocatable :: ccart(:, :), dcart(:, :)
      logical :: found, use_cache
      integer :: npoint

      state%dft = len_trim(sopts%functional) > 0
      thresh = scf_settings_eri_thresh_env(sopts%eri_thresh)
      policy = decontract_options_for_exchange(sopts%decontract, 1.0_dp, 0.0_dp)
      if (state%dft) then
         found = xc_functional_by_name(trim(sopts%functional), state%func)
         if (.not. found) then
            call err%set(ERROR_VALIDATION, "trc_tddft: unknown functional '"//trim(sopts%functional)//"'")
            return
         end if
         policy = decontract_options_for_exchange(sopts%decontract, state%func%exx, state%func%exx_lr)
      end if
      call run_cartesian_orbitals(b, scf, ccart, dcart)
      call state%pl%build(b, thresh)
      call state%pl%to_device()
      ! A fitted reference never touches the four-centre engine.
      if (.not. sopts%df) then
         call state%eri%build(b, thresh, decontract=policy)
         state%eri_built = .true.
      end if
      state%built = .true.
      if (.not. state%dft) then
         call state%ref%set(nocc, ccart, scf%eps(1:size(ccart, 2), 1), dcart)
         return
      end if
      npoint = 0
      if (allocated(scf%grid_w)) npoint = size(scf%grid_w)
      use_cache = .false.
      if (present(cache)) then
         use_cache = cache%grid_built .and. (cache%grid%n_points == npoint .or. npoint == 0)
      end if
      if (use_cache) then
         state%grid%partition = cache%grid%partition
         state%from_cache = .true.
      else if (grid_response .or. npoint == 0) then
         ! A result read back from a file has no grid of its own: regenerate it from the settings.
         gopts%angular_rotation = sopts%grid_rotation
         call dft_grid_build(b%at_r, b%at_elem, state%grid, err, level=sopts%grid_level, options=gopts)
         if (err%has_error()) return
         if (npoint > 0 .and. state%grid%n_points /= npoint) then
            call err%set(ERROR_VALIDATION, "trc_tddft: the rebuilt grid has "//to_string(state%grid%n_points)// &
                         " points, the SCF's has "//to_string(npoint)//"; the SCF grid settings changed")
            return
         end if
         call state%xg%build_from_grid(state%grid, b, max_pts=sopts%grid_max_pts)
         call state%xg%to_device()
         state%own_grid = .true.
      else
         call state%xg%build(npoint, scf%grid_r, scf%grid_w, b, max_pts=sopts%grid_max_pts)
         call state%xg%to_device()
         state%own_grid = .true.
      end if
      call state%ref%set(nocc, ccart, scf%eps(1:size(ccart, 2), 1), dcart, state%func)
   end subroutine tddft_run_state_build

   subroutine tddft_run_state_release(state)
      type(tddft_run_state_t), intent(inout) :: state
      if (.not. state%built) return
      if (state%own_grid) call state%xg%release()
      if (state%eri_built) call state%eri%release()
      call state%pl%release()
      state%built = .false.
      state%eri_built = .false.
   end subroutine tddft_run_state_release

   subroutine solve_on_state(b, la, state, topts, td, cache, dfjk)
      !! The solver on the state's grid, or the cache's; over `dfjk`'s fit when it is given.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(tddft_run_state_t), intent(inout) :: state
      type(trc_tddft_options_t), intent(in) :: topts
      type(trc_tddft_result_t), intent(out) :: td
      type(trc_grid_cache_t), intent(inout), optional :: cache
      type(df_jk_t), intent(inout), optional :: dfjk
      if (present(dfjk) .and. state%from_cache) then
         call trc_tddft_solve_rks_fitted(b, state%pl, la, state%ref, topts, td, dfjk, cache%xg)
      else if (present(dfjk)) then
         call trc_tddft_solve_rks_fitted(b, state%pl, la, state%ref, topts, td, dfjk, state%xg)
      else if (state%from_cache) then
         call trc_tddft_solve_rks(b, state%pl, state%eri, la, state%ref, topts, td, cache%xg)
      else
         call trc_tddft_solve_rks(b, state%pl, state%eri, la, state%ref, topts, td, state%xg)
      end if
   end subroutine solve_on_state

   subroutine gradient_on_state(b, la, state, tda, one, gopts, cache)
      !! The TDA or RPA gradient of a one-root result on the state's grid, or the cache's.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(tddft_run_state_t), intent(inout) :: state
      logical, intent(in) :: tda
      type(trc_tddft_result_t), intent(in) :: one
      type(trc_tddft_grad_options_t), intent(inout) :: gopts
      type(trc_grid_cache_t), intent(inout), optional :: cache
      if (state%from_cache) then
         if (tda) then
            call trc_tddft_gradient_rks(b, state%pl, state%eri, la, state%ref, one, gopts, cache%xg)
         else
            call trc_tddft_rpa_gradient_rks(b, state%pl, state%eri, la, state%ref, one, gopts, cache%xg)
         end if
      else
         if (tda) then
            call trc_tddft_gradient_rks(b, state%pl, state%eri, la, state%ref, one, gopts, state%xg)
         else
            call trc_tddft_rpa_gradient_rks(b, state%pl, state%eri, la, state%ref, one, gopts, state%xg)
         end if
      end if
   end subroutine gradient_on_state

   subroutine append_roots(td, nocc, res)
      !! The roots of one solve into `res`, in ascending order with those already there (a tie keeps
      !! the earlier solve's first): energies, strengths, ||Y||^2, and the dominant orbital pair with its share.
      type(trc_tddft_result_t), intent(in) :: td
      integer, intent(in) :: nocc
      type(trc_tddft_run_result_t), intent(inout) :: res
      type(trc_tddft_run_result_t) :: old
      real(dp), allocatable :: share(:, :)
      integer :: n0, nr, i, k, m
      integer :: best(2)

      n0 = 0
      if (allocated(res%omega)) then
         n0 = size(res%omega)
         call move_alloc(res%omega, old%omega)
         call move_alloc(res%spin, old%spin)
         call move_alloc(res%osc, old%osc)
         call move_alloc(res%tdip, old%tdip)
         call move_alloc(res%ynorm, old%ynorm)
         call move_alloc(res%hole, old%hole)
         call move_alloc(res%particle, old%particle)
         call move_alloc(res%weight, old%weight)
      end if
      nr = size(td%omega)
      allocate (res%omega(n0 + nr), res%spin(n0 + nr), res%osc(n0 + nr), res%tdip(3, n0 + nr), res%ynorm(n0 + nr), &
                res%hole(n0 + nr), res%particle(n0 + nr), res%weight(n0 + nr))
      allocate (share(size(td%xamp, 1), size(td%xamp, 2)))
      i = 1
      k = 1
      do m = 1, n0 + nr
         if (takes_old(i, k)) then
            res%omega(m) = old%omega(i)
            res%spin(m) = old%spin(i)
            res%osc(m) = old%osc(i)
            res%tdip(:, m) = old%tdip(:, i)
            res%ynorm(m) = old%ynorm(i)
            res%hole(m) = old%hole(i)
            res%particle(m) = old%particle(i)
            res%weight(m) = old%weight(i)
            i = i + 1
         else
            res%omega(m) = td%omega(k)
            res%spin(m) = td%spin
            res%osc(m) = td%osc(k)
            res%tdip(:, m) = td%tdip(:, k)
            res%ynorm(m) = sum(td%yamp(:, :, k)**2)
            share = td%xamp(:, :, k)**2 - td%yamp(:, :, k)**2
            best = maxloc(abs(share))
            res%hole(m) = nocc - best(1) + 1
            res%particle(m) = best(2)
            res%weight(m) = share(best(1), best(2))/sum(share)
            k = k + 1
         end if
      end do
      res%nroots = n0 + nr
      res%iterations = res%iterations + td%iterations
      res%nwindow_open = res%nwindow_open + td%nwindow_open

   contains

      pure function takes_old(i, k) result(old_first)
         !! Whether the next root is the earlier solve's `i`, not this one's `k`.
         integer, intent(in) :: i, k
         logical :: old_first
         old_first = .false.
         if (i > n0) return
         old_first = .true.
         if (k > nr) return
         old_first = old%omega(i) <= td%omega(k)
      end function takes_old

   end subroutine append_roots

   subroutine result_reset(res)
      !! No roots, no gradient, no error: what a failed or refused solve leaves, so a stale result cannot be read.
      type(trc_tddft_run_result_t), intent(inout) :: res
      res%converged = .false.
      res%err = error_t()
      res%nroots = 0
      res%iterations = 0
      res%target_root = 0
      if (allocated(res%grad)) deallocate (res%grad)
      res%nwindow_open = 0
      if (allocated(res%omega)) deallocate (res%omega, res%spin, res%osc, res%tdip, res%ynorm, res%hole, &
                                            res%particle, res%weight)
   end subroutine result_reset

   subroutine trc_tddft_run_solve(b, la, scf, nocc, sopts, opts, res, cache)
      !!
      !! The lowest `opts%nroots` roots (`opts%spin`: singlets, triplets or both) of the converged restricted SCF
      !! `scf` (orbitals in the SCF's own space: Cartesian, or spherical when `b%spherical`; `nocc` doubly occupied,
      !! `sopts` the settings the SCF ran with): `res%omega`, `res%osc`,
      !! `res%ynorm`, `res%tdip` and the dominant pairs. A refusal or a failed
      !! solve is in `res%err`. `cache` is the SCF's own grid cache, to save
      !! rebuilding the grid; the Kohn-Sham solve needs no partition. A density-fitted
      !! reference (`sopts%df`) is solved by `trc_tddft_run_solve_fitted`, which needs its fit.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_tddft_run_options_t), intent(in) :: opts
      type(trc_tddft_run_result_t), intent(inout) :: res
      type(trc_grid_cache_t), intent(inout), optional :: cache
      type(trc_tddft_run_request_t) :: req

      req = trc_tddft_run_request_t(nocc, sopts, opts)
      call run_solve(b, la, scf, req, res, cache)
   end subroutine trc_tddft_run_solve

   subroutine trc_tddft_run_solve_fitted(b, la, scf, nocc, sopts, opts, res, dfjk)
      !!
      !! `trc_tddft_run_solve` for a density-fitted (`sopts%df`) reference: the excitation energies of the fitted
      !! energy, over `dfjk`, the fit the SCF converged with (its `scf_dfjk`; module header). It is returned
      !! unchanged. The grid of a Kohn-Sham reference is rebuilt from the SCF's settings
      !! (`trc_tddft_run_solve_fitted_grid` takes the SCF's own).
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_tddft_run_options_t), intent(in) :: opts
      type(trc_tddft_run_result_t), intent(inout) :: res
      type(df_jk_t), intent(inout) :: dfjk
      type(trc_tddft_run_request_t) :: req

      req = trc_tddft_run_request_t(nocc, sopts, opts)
      call run_solve(b, la, scf, req, res, dfjk=dfjk)
   end subroutine trc_tddft_run_solve_fitted

   subroutine trc_tddft_run_solve_fitted_grid(b, la, scf, req, res, dfjk, cache)
      !!
      !! `trc_tddft_run_solve_fitted` for a Kohn-Sham reference whose SCF kept its grids in `cache` (the context's
      !! `kgrid`, valid for the settings of `req%sopts`: the caller checks): the XC grid and its batches are the
      !! SCF's own, not rebuilt from the grid points (0.26 s at 20 waters, def2-SVP, 480 functions). `req` is
      !! the occupied count, the SCF's settings and the TDDFT options.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      type(trc_tddft_run_request_t), intent(in) :: req
      type(trc_tddft_run_result_t), intent(inout) :: res
      type(df_jk_t), intent(inout) :: dfjk
      type(trc_grid_cache_t), intent(inout) :: cache

      call run_solve(b, la, scf, req, res, cache, dfjk)
   end subroutine trc_tddft_run_solve_fitted_grid

   subroutine run_solve(b, la, scf, req, res, cache, dfjk)
      !! The body of both solve entries: refusals, the state, the solver (over `dfjk`'s fit when given), the roots.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      type(trc_tddft_run_request_t), intent(in) :: req
      type(trc_tddft_run_result_t), intent(inout) :: res
      type(trc_grid_cache_t), intent(inout), optional :: cache
      type(df_jk_t), intent(inout), optional :: dfjk
      type(tddft_run_state_t) :: state
      type(trc_tddft_options_t) :: topts
      type(trc_tddft_result_t) :: triplets
      character(len=256) :: reason
      integer :: nfit, naux_fit, npack_fit

      call result_reset(res)
      res%tda = req%opts%tda
      reason = trc_tddft_run_refusal(req%sopts, req%opts, b)
      reason = run_reference_refusal(b, scf, reason)
      if (len_trim(reason) == 0) then
         if (req%sopts%df .and. .not. present(dfjk)) then
            reason = "trc_tddft: a density-fitted (--df) reference is solved by trc_tddft_run_solve_fitted, over the "// &
                     "fit its SCF converged with"
         else if (present(dfjk)) then
            if (.not. req%sopts%df) then
               reason = "trc_tddft: a fit was given for a reference that is not density-fitted"
            else if (.not. dfjk%is_ready()) then
               reason = "trc_tddft: the fit of the density-fitted (--df) reference is gone (it was released)"
            else
               call dfjk%dims(nfit, naux_fit, npack_fit)
               if (nfit /= b%nao) reason = "trc_tddft: the fit was built for another basis ("//to_string(nfit)// &
                                           " functions against "//to_string(b%nao)//")"
            end if
         end if
      end if
      if (len_trim(reason) > 0) then
         call res%err%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      call tddft_run_state_build(b, scf, req%nocc, req%sopts, .false., state, res%err, cache)
      if (res%err%has_error()) then
         call tddft_run_state_release(state)
         return
      end if
      topts%nroots = req%opts%nroots
      topts%tda = req%opts%tda
      topts%conv_tol = req%opts%conv_tol
      topts%max_iteration = req%opts%max_iteration
      topts%missed_root_iterations = req%opts%missed_root_iterations
      topts%density_screen = req%opts%density_screen
      topts%verbose = req%opts%verbose
      if (req%opts%spin /= TDDFT_SPIN_BOTH) topts%spin = req%opts%spin
      call solve_on_state(b, la, state, topts, res%td, cache, dfjk)
      if (res%td%converged .and. req%opts%spin == TDDFT_SPIN_BOTH) then
         topts%spin = TDDFT_SPIN_TRIPLET
         call solve_on_state(b, la, state, topts, triplets, cache, dfjk)
         res%td%converged = triplets%converged
         res%td%err = triplets%err
      end if
      call tddft_run_state_release(state)
      if (.not. res%td%converged) then
         res%err = res%td%err
         return
      end if
      res%e_scf = scf%energy
      call append_roots(res%td, req%nocc, res)
      if (req%opts%spin == TDDFT_SPIN_BOTH) call append_roots(triplets, req%nocc, res)
      res%converged = .true.
   end subroutine run_solve

   subroutine single_root(td, k, one)
      !! The solver result of root k alone (amplitudes and energy), so the
      !! gradient solves one Z-vector, not all of them.
      type(trc_tddft_result_t), intent(in) :: td
      integer, intent(in) :: k
      type(trc_tddft_result_t), intent(out) :: one
      one%converged = .true.
      one%nroots = 1
      one%spin = td%spin
      allocate (one%omega(1), source=td%omega(k:k))
      allocate (one%xamp(size(td%xamp, 1), size(td%xamp, 2), 1), source=td%xamp(:, :, k:k))
      allocate (one%yamp(size(td%xamp, 1), size(td%xamp, 2), 1), source=td%yamp(:, :, k:k))
   end subroutine single_root

   subroutine trc_tddft_run_gradient(b, la, scf, nocc, sopts, opts, res, cache)
      !!
      !! The nuclear gradient of E_SCF + omega of root `opts%target_root` of the
      !! solve in `res`, into `res%grad` (3, natm), hartree/bohr: the TDA
      !! gradient for a TDA solve, the RPA one otherwise. Kohn-Sham runs the
      !! grid response unless `opts%grid_response` is false (module header).
      !! A refusal or failure is in `res%err`.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_tddft_run_options_t), intent(in) :: opts
      type(trc_tddft_run_result_t), intent(inout) :: res
      type(trc_grid_cache_t), intent(inout), optional :: cache
      type(tddft_run_state_t) :: state
      type(trc_tddft_run_options_t) :: solved
      type(trc_tddft_result_t) :: one
      type(trc_tddft_grad_options_t) :: gopts
      character(len=256) :: reason

      res%err = error_t()
      if (allocated(res%grad)) deallocate (res%grad)
      res%target_root = 0
      if (.not. res%converged) then
         reason = "trc_tddft: solve the excitation energies first"
      else
         ! The root is checked against the roots the solve produced, not against the options' count.
         solved = opts
         solved%nroots = res%nroots
         reason = trc_tddft_run_refusal(sopts, solved, b, gradient=.true.)
         if (len_trim(reason) == 0 .and. (opts%tda .neqv. res%tda)) then
            reason = "trc_tddft: the gradient's approximation ("//merge("TDA", "RPA", opts%tda)// &
                     ") is not that of the solve ("//merge("TDA", "RPA", res%tda)//")"
         end if
         reason = run_reference_refusal(b, scf, reason)
      end if
      if (len_trim(reason) > 0) then
         call res%err%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      call warn_degenerate(res%omega, opts%target_root)
      call tddft_run_state_build(b, scf, nocc, sopts, opts%grid_response, state, res%err, cache)
      if (res%err%has_error()) then
         call tddft_run_state_release(state)
         return
      end if
      call single_root(res%td, opts%target_root, one)
      gopts%roots_per_sweep = opts%roots_per_sweep
      gopts%cpks_tol = opts%cpks_tol
      gopts%cpks_max_iteration = opts%cpks_max_iteration
      gopts%verbose = opts%verbose
      gopts%grid_response = opts%grid_response .and. state%dft
      if (gopts%grid_response) gopts%partition = state%grid%partition
      call gradient_on_state(b, la, state, opts%tda, one, gopts, cache)
      call tddft_run_state_release(state)
      if (gopts%err%has_error()) then
         res%err = gopts%err
         return
      end if
      res%grad = gopts%grad(:, :, 1)
      res%target_root = opts%target_root
      res%cpks_iterations = maxval(gopts%cpks_iterations)
   end subroutine trc_tddft_run_gradient

   subroutine warn_degenerate(omega, root)
      !! A root inside a degenerate multiplet has no unique gradient: say so.
      real(dp), intent(in) :: omega(:)
      integer, intent(in) :: root
      integer :: near
      near = trc_tddft_run_gap_note(omega, root, SCREEN_NEAR_DEGENERATE)
      if (near > 0) then
         call global_logger%warning("tddft: root "//to_string(root)//" is degenerate with root "//to_string(near)// &
                                    " (|d omega| < 1e-6): its gradient is not unique")
      end if
   end subroutine warn_degenerate

end module trc_tddft_run
