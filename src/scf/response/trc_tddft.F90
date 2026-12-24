module trc_tddft
   !! Excitation energies of a closed-shell RHF/RKS reference: the lowest `nroots`
   !! singlet or triplet roots by a block Davidson iteration, in the Tamm-Dancoff approximation
   !! (TDA; CIS for Hartree-Fock) or the full RPA (TDHF, or Casida for Kohn-Sham),
   !! with transition dipoles and oscillator strengths.
   !!
   !! TDA: A X = (e_a - e_i) X + C_occ^T (2 J[T] - c_x K[T] + 2 f_xc[T]) C_vir, with
   !! T = C_occ X C_vir^T (non-symmetric) and c_x the exact-exchange fraction. The
   !! exchange of a non-symmetric density is not that of its symmetric part, so the
   !! kernels act on the symmetric and antisymmetric parts of T separately
   !! (`fock_split_many_lent`). A is real symmetric and positive definite for a stable
   !! reference, and its eigenvalues are the excitation energies in hartree.
   !!
   !! RPA: with B the coupling, (A-B) m = w p and (A+B) p = w m, so w^2 is an
   !! eigenvalue of (A-B)(A+B). J and f_xc see only the symmetric part of T, and A-B
   !! has no J or f_xc term, so the antisymmetric batch carries K only. Folding the
   !! symmetric and antisymmetric parts this way measured 159 s against 2306 s for
   !! the enumerated kernel (40 waters, def2-SVP, PBE0, RPA, V100, NVHPC 26.9), with
   !! the same roots to eight decimals.
   !!
   !! Triplets (`options%spin`): the alpha and beta halves of the transition density
   !! have opposite signs, so the Coulomb term vanishes and f_xc becomes the
   !! spin-difference kernel (f_aa - f_ab)/2; K, A-B and everything of the solver are the
   !! singlet's. The operator holds the spin (`trc_tddft_op_t%spin`), the solver below it
   !! only labels its result. The transition dipole and the oscillator strength are zero by
   !! spin and no integral is evaluated for them. A triplet root at or below zero, or a
   !! non-positive A+B, is the triplet instability of the reference and is reported as that.
   !!
   !! The Davidson basis V serves both p and m (Stratmann, Scuseria, Frisch, J. Chem.
   !! Phys. 109, 8218 (1998)). The subspace matrices Ap = V^T (A+B) V and
   !! Am = V^T (A-B) V must be positive definite; if not, or if w^2 <= 0, the
   !! reference is unstable or the roots are complex, and that is an error. This
   !! tests the subspace only, so a returned result is not a stability certificate.
   !!
   !! Convention: X.X - Y.Y = 1 (TDA: Y = 0). pyscf's (X, Y) are normalised to 1/2,
   !! so X(terco) = sqrt(2) X(pyscf). The transition dipole is
   !! sqrt(2) sum_ia (X + Y)_ia <i|r|a> (length gauge) and f = (2/3) w |mu|^2.
   !!
   !! Solver: guesses are the unit vectors of the lowest orbital-energy differences;
   !! each iteration orthonormalises the diagonally preconditioned residual
   !! corrections and collapses the subspace to the Ritz vectors when it exceeds
   !! `max_space`. All roots iterate as one block, so degenerate multiplets converge
   !! together. Trial vectors are unit length, so the density screen stays valid
   !! (see `tddft_orthonormalise`).
   !!
   !! Missed roots: Davidson tracks the lowest Ritz values, and a root in a symmetry
   !! the guesses represent poorly can sit above that window and never be iterated
   !! (formaldehyde 6-31+G HF skipped its 0.348172 Eh root for nroots = 3 to 5). Four
   !! measures guard against this: (1) a buffer of max(2, nroots/2) extra Ritz
   !! vectors, iterated to a looser tolerance; (2) generous guesses; (3) one probe
   !! before convergence, using the next-lowest differences and two random vectors;
   !! (4) `tddft_window` iterates candidate Ritz pairs whose interval reaches below
   !! the window. Measure (4) is opt-in (`missed_root_iterations`, default 0), so
   !! candidates are reported (`res%window_open`) but not iterated. Without (4) the
   !! 0.348172 Eh root returned as 0.353367 Eh (TDA). Over 51 HF, B3LYP and PBE
   !! cases, the probe, measure (4) and the larger subspace took TDA matvecs from
   !! 1842 to 1928 and RPA from 3054 to 2939.
   !!
   !! The check is a heuristic, not a proof. `res%window_open` says when candidates
   !! were left open, and the flag, not the log, is what a caller must test.
   !!
   !! Breakdown, NaN or Inf, non-positive excitation energies or running out of
   !! iterations set `res%err` and `res%converged = .false.`. A NaN residual counts
   !! as not converged (`.not. (r < tol)`), as in trc_cpks.
   !!
   !! Density-fitted route (--df): the solver is given the fit (`dfjk`) and every
   !! (pq|rs) becomes sum_Q B^Q_pq B^Q_rs, so the excitation energies are the response
   !! of the fitted energy. The MO blocks stay on the device and are blocked over the
   !! auxiliary index (`trc_tddft_df.F90`). The XC kernel is not fitted.
   !!
   !! Open shells: trc_tddft_open extends the operator to an unrestricted reference and to collinear spin flip; the
   !! solver here serves them too (`TDDFT_SPIN_UNRESTRICTED`, `TDDFT_SPIN_FLIP`).
   !!
   !! Not supported here: meta-GGA, VV10, range-separated and double
   !! hybrids (`trc_tddft_refuse_reason` names each refusal), and bases with f
   !! functions (the transition dipole integrals stop at d). Refusals happen before
   !! any work, because a TDDFT result without oscillator strengths is a surprise.
   use pic_types, only: dp, int64, default_int
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use pic_sorting, only: sort_index
   use pic_rng, only: splitmix64_t, next_real_dp
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_integrals, only: trc_multipoles, TRC_NMULT, integrals_multipole_lmax_refusal
   use trc_mult_kernels, only: MULT_LMAX
   use trc_eri, only: trc_eri_t, trc_fock_options_t
   use trc_error, only: error_t, ERROR_GENERIC, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_device_memory, only: device_memory_free_bytes
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, XC_FAMILY_LDA, XC_FAMILY_GGA
   use trc_xc, only: trc_xc_fxc_cache_t, trc_xc_fxc_rks_apply_many_lent, trc_xc_fxc_vec_bytes
   use trc_scf_df, only: df_jk_t
   use trc_tddft_df, only: ST_DF_HOST, df_excitation_t, df_request_t, tddft_df_combine_tda, tddft_df_combine_tda_j, &
                           tddft_df_combine_rpa, tddft_df_combine_rpa_j, ST_DF_FXC, ST_DF_REST
   implicit none
   private

   public :: trc_tddft_options_t, trc_tddft_result_t, trc_tddft_op_t, trc_tddft_reference_t
   public :: trc_tddft_solve_rks, trc_tddft_solve_rks_fitted, trc_tddft_refuse_reason, tddft_set_pass_cap
   public :: tddft_window, tddft_window_t, tddft_space_t
   !! Public for the unit test of the window rule (a synthetic Ritz set).
   public :: tddft_solve_core, tddft_fail, tddft_zero_matrix, tddft_max_block, tddft_add_diag, tddft_add_diag_rpa
   public :: tddft_split_density
   !! What the open-shell operators of trc_tddft_open share.

   integer, parameter, public :: TDDFT_SPIN_SINGLET = 1
   !! `spin` of the options, the operator and the results: the manifold's multiplicity.
   integer, parameter, public :: TDDFT_SPIN_TRIPLET = 3
   integer, parameter, public :: TDDFT_SPIN_BOTH = 13
   !! Both manifolds of a closed shell: two solves, which `trc_tddft_run` makes and merges. No operator has it.
   integer, parameter, public :: TDDFT_SPIN_UNRESTRICTED = -1
   !! Spin-conserving roots of an unrestricted reference: no multiplicity, the reference is not a spin eigenfunction.
   integer, parameter, public :: TDDFT_SPIN_FLIP = -2
   !! Collinear spin flip, alpha to beta, from a high-spin unrestricted reference (TDA only).

   real(dp), parameter :: OSC_PREFACTOR = 2.0_dp/3.0_dp
   !! The 2/3 of the oscillator strength f = (2/3) w |mu|^2, atomic units.
   real(dp), parameter :: BUFFER_TOL = 1.0e-3_dp
   !! Residual the buffer Ritz vectors (those past `nroots`) are iterated to; at
   !! least 100 conv_tol. Their Ritz values are then good to ~1e-6.
   real(dp), parameter :: TIE_TOL = 1.0e-4_dp
   !! Orbital-energy differences closer than this (hartree) count as tied
   !! when the guesses are cut.
   real(dp), parameter :: ZERO_MODE = 1.0e-3_dp
   !! An unrestricted RPA root of |w^2| below this squared (hartree) is not an excitation but the rotation of an open
   !! shell inside a degenerate level (the pi hole of OH), which costs nothing; it is dropped and logged. The TDA
   !! keeps such a root at a small positive energy.
   real(dp), parameter :: SIGNED_RESOLVED = 0.1_dp
   !! `tddft_window`'s bound on the residual of a Ritz pair worth judging, hartree, when the roots have no sign (spin
   !! flip): half the root's energy, the bound otherwise, has no meaning there.
   real(dp), parameter :: PRECOND_FLOOR = 1.0e-4_dp
   !! The preconditioner's denominator (d - w) is kept at least this far from
   !! zero, sign preserved.
   integer, parameter :: XC_VECTORS_RESERVED = 2
   !! Trial densities' worth of f_xc scratch the fitted route leaves free on the device beside its MO blocks.
   integer, save :: pass_cap = 0
   !! TESTING (`tddft_set_pass_cap`): at most this many vectors per application of the fitted route, 0 for none.
   integer(int64), parameter :: XC_CACHE_SHARE = 4_int64
   !! The XC cache of a fitted solve takes at most this fraction of the free device memory.
   integer(int64), parameter :: XC_DF_FLOOR = 2147483648_int64
   !! Device bytes the XC cache of a fitted solve always leaves free (the MO blocks' minimum, the libraries).
   integer, parameter :: NRAND_PROBE = 2
   !! Random vectors in the probe, beside the unit vectors of the next-lowest
   !! orbital-energy differences.
   character(len=*), parameter :: SCREEN_OFF_MSG = &
      "trc_tddft: the density screen of the excited-state matvec is OFF (density_screen = false): every matvec "// &
      "evaluates all the integrals above the Schwarz threshold, so the run is slower than the default"
   !! Logged once per solve at warning level when `density_screen` is false: a parameter, so the message is
   !! one exact-length constant (NVHPC 26.9 mis-sized a concatenation built at run time).
   integer(int64), parameter :: PROBE_SEED = 20241118_int64
   !! Seed of the probe's random vectors (a date, nothing tuned: any value works).
   real(dp), parameter :: DROP_REL = 1.0e-6_dp
   !! A correction whose norm falls below this fraction of its norm before
   !! orthogonalisation lies inside the subspace and is dropped.

   type :: trc_tddft_options_t
      integer :: nroots = 3
      !! Lowest roots wanted.
      logical :: tda = .true.
      !! True: the Tamm-Dancoff approximation (CIS for Hartree-Fock). False:
      !! the full RPA (TDHF / Casida), see the module header.
      integer :: spin = TDDFT_SPIN_SINGLET
      !! The manifold: TDDFT_SPIN_SINGLET or TDDFT_SPIN_TRIPLET.
      real(dp) :: conv_tol = 1.0e-6_dp
      !! Converged when ||A X - w X|| (Frobenius, X normalised) is below this
      !! for every root; for the RPA the residual of the (X, Y) equation,
      !! sqrt((|r1|^2 + |r2|^2)/2) with X.X - Y.Y = 1 (module header). The
      !! excitation energy error is of order conv_tol^2/gap, the amplitude
      !! error of order conv_tol/gap.
      integer :: max_space = 0
      !! Largest subspace before the collapse; 0 takes 24*max(nroots, 3), that is
      !! 72 vectors for up to three roots (arrays of nocc*nvir x 72, ten of them
      !! for the RPA). Below three roots 12*nroots left no room for the Ritz pairs
      !! `tddft_window` iterates beside the wanted ones (nroots = 1 on
      !! HNC/6-31+G/HF: the RPA restarted every second iteration and did not
      !! converge in 50), and at 36 the extra pairs of formaldehyde/6-31+G/HF
      !! kept being collapsed away (RPA: 202 matvecs against 124 at 72). Raised to
      !! 3*(nroots + buffer) if smaller (4*(nroots + buffer) for the RPA, whose
      !! subspace holds p and m), and capped at the dimension of the problem.
      integer :: max_iteration = 50
      !! Most Davidson iterations (matvec passes).
      integer :: missed_root_iterations = 0
      !! Iterations after the probe in which Ritz pairs beyond the buffer are still
      !! iterated (`tddft_window`, module header). The default 0 reports them open
      !! (`window_open`, `nwindow_open`, the warning) without iterating them. A positive
      !! value (24 was the old default) is a safety bound, not a typical count: 40 waters,
      !! PBE0, TDA, V100 took 233 s at 24 and 108 s at 0, with the same five roots to
      !! eight decimals. Formaldehyde 6-31+G HF needs it: at 0 the third root is
      !! 0.353367 Eh (TDA) instead of 0.348172. A negative value is refused.
      logical :: density_screen = .true.
      !! Screen the matvec's two-electron integrals by the trial densities, as the SCF
      !! Fock build does. Per kernel launch (a chunk of a few densities,
      !! `eri_lent_chunk_size`) the bound is the largest density block per shell pair; a
      !! quartet is dropped when its Schwarz bound times that block is below the
      !! integral threshold. Trial vectors are orthonormal, so the bound does not
      !! tighten as the solve converges and the operator stays fixed from one matvec to
      !! the next. The coupled-perturbed solves (CPHF, CPKS, Z-vector) always run with
      !! the screen off, because their vectors shrink to zero.
      !! Measured on one V100 (NVHPC 26.9, TDA, 5 roots, roots identical to eight
      !! decimals screened or not): 40 waters, PBE0, budget 0 took 193 s before chunking,
      !! 146 s chunked and unscreened, 108 s chunked and screened. gly20 (1525
      !! functions) took 162 s before and 88 s now. On a water hexamer (150 functions)
      !! the screen is neutral (3.16 s against 3.49 s unscreened). False runs the
      !! unscreened matvec and the log says so.
      integer :: nguess = 0
      !! Unit-vector guesses; 0 takes max(2*nroots, nroots + 4), capped at the
      !! dimension and extended over a tie at the cut. A probe with the
      !! next-lowest differences runs before convergence is accepted.
      logical :: verbose = .false.
   end type trc_tddft_options_t

   type :: trc_tddft_result_t
      logical :: converged = .false.
      type(error_t) :: err
      !! The refusal, breakdown, NaN or non-convergence that stopped the solve;
      !! no error when `converged`.
      integer :: nroots = 0
      integer :: spin = TDDFT_SPIN_SINGLET
      !! The manifold the roots belong to. The gradients take a singlet only.
      integer :: iterations = 0
      !! Davidson iterations taken.
      integer :: nmatvec = 0
      !! Trial vectors multiplied by A in total.
      integer :: max_pass = 0
      !! The most trial vectors the Davidson iteration handed to one application of A: the guesses with their
      !! tie extension in the first pass, or the corrections (two per unconverged pair for the RPA) later.
      integer :: apply_budget = 0
      !! The fitted route's budget `nvec_max`: the vectors one fitted application was sized for; 0 otherwise.
      integer :: max_apply_vec = 0
      !! The most vectors the fitted products (`df_excitation_t%apply`) received in one call, after a pass above
      !! the budget was split into pieces; 0 for the four-centre route.
      integer :: max_apply_grp = 0
      !! The most groups of at most 16 vectors one fitted product call formed.
      integer :: nscreened_apply = 0
      !! Matvec passes (calls of `apply`/`apply_rpa`, one per Davidson iteration that had new
      !! vectors) that ran with the density screen on: the operator's own count, read back when
      !! the solve ends, so it shows what the matvec did and not what the options asked for.
      !! `iterations` or fewer with the default, 0 with `density_screen = .false.`.
      integer :: space = 0
      !! Subspace dimension at the end.
      integer :: ncollapse = 0
      !! Times the subspace collapsed onto the Ritz vectors.
      logical :: window_open = .false.
      !! True when the check for a missed root (header, MISSED ROOTS) ended with
      !! candidate Ritz pairs left open: `converged` is then still true and the
      !! returned roots are the ones found, but a root below the highest of them,
      !! in a symmetry the guesses do not reach, is not excluded. False on every
      !! other path (a refusal and a failure included).
      integer :: nwindow_open = 0
      !! How many candidates were left open.
      real(dp), allocatable :: omega(:)
      !! (nroots) excitation energies, hartree, ascending.
      real(dp), allocatable :: xamp(:, :, :)
      !! (nocc, nvir, nroots) amplitudes X_ia: orthonormal for the TDA, and
      !! for the RPA normalised X.X - Y.Y = 1 (module header).
      real(dp), allocatable :: yamp(:, :, :)
      !! (nocc, nvir, nroots) de-excitation amplitudes Y_ia; zero for the TDA.
      real(dp), allocatable :: tdip(:, :)
      !! (3, nroots) transition dipoles <0|r|n>, atomic units
      !! (sqrt(2) sum_ia (X + Y)_ia <i|r|a>); zero for a triplet.
      real(dp), allocatable :: osc(:)
      !! (nroots) oscillator strengths (2/3) w |mu|^2.
      integer :: nzero_modes = 0
      !! Zero modes of a degenerate open shell the unrestricted RPA dropped (`ZERO_MODE`).
      real(dp), allocatable :: spin_square(:)
      !! (nroots) <S^2> of each spin-flip root; not allocated for any other manifold.
      character(len=24), allocatable :: step_names(:)
      !! The density-fitted route's step table rows (`df_excitation_t%tbl`: MO blocks, J, K1, K2, f_xc, host work),
      !! read back when the solve ends; not allocated for a four-centre solve.
      real(dp), allocatable :: step_t(:)
      !! Seconds of each row of `step_names`.
      real(dp), allocatable :: resid(:)
      !! (nroots) the residual norms at the end (||A X - w X||; for the RPA
      !! the (X, Y) residual of `conv_tol`), from the solver's own
      !! bookkeeping; a caller who wants an independent figure multiplies by
      !! `trc_tddft_op_t%apply` / `apply_rpa`.
   end type trc_tddft_result_t

   type :: trc_tddft_reference_t
      !! The closed-shell SCF reference a solve starts from: the orbitals,
      !! their energies and the total density (copied, host), the number of
      !! occupied orbitals, and for Kohn-Sham the functional and an optional XC
      !! scratch budget. Filled by `set`. The grid the SCF converged on is not
      !! held here (it is device-mapped): the solve and the operator take it as
      !! an argument.
      integer :: nocc = 0
      real(dp), allocatable :: cmo(:, :), eps(:), dmat(:, :)
      !! (nao, nmo) orbitals, occupied first; (nmo); (nao, nao) total density.
      logical :: dft = .false.
      type(trc_xc_functional_t) :: func
      logical :: has_budget = .false.
      integer(int64) :: budget = 0
      !! trc_xc_fxc_rks_apply_many_lent's cap in doubles; unused unless has_budget.
   contains
      procedure :: set => tddft_reference_set
   end type trc_tddft_reference_t

   type :: tddft_window_t
      !! What `tddft_window` decides: act marks the iterated Ritz pairs,
      !! kept_index(1:nact) lists them in order, nopen counts the candidates the
      !! check leaves open. The caller allocates act and kept_index (one slot per
      !! Ritz pair).
      logical, allocatable :: act(:)
      integer, allocatable :: kept_index(:)
      integer :: nact = 0
      integer :: nopen = 0
   end type tddft_window_t

   type :: tddft_space_t
      !! The Davidson subspace: its orthonormal basis vs and A times it, avs
      !! (nov, mmax) with m columns in use, and the guess bookkeeping the probe
      !! needs: the ordering `ord` of the orbital-energy differences, the
      !! nguess guessed, nprobe unit plus nrand random probe vectors tp; dgn is
      !! the diagonal e_a - e_i in the amplitudes' flat order.
      integer :: m = 0, mmax = 0, nguess = 0, nprobe = 0
      integer :: nrand = 0
      !! Random vectors that follow the nprobe unit vectors of the probe.
      integer :: nt = 0
      !! Ritz vectors iterated: the wanted roots plus the buffer.
      integer :: nkcap = 0
      !! Most Ritz vectors iterated once the probe has run (the lowest nt always,
      !! plus those whose Ritz interval reaches the wanted window, see
      !! `tddft_window`).
      integer :: ncollapse = 0
      !! Collapses onto the Ritz vectors so far.
      logical :: signed = .false.
      !! The roots may be negative (spin flip): see SIGNED_RESOLVED.
      integer :: nzero = 0
      !! Zero modes (ZERO_MODE) the last RPA subspace held; its pairs are the last nzero columns.
      real(dp), allocatable :: vs(:, :), avs(:, :), tp(:, :), dgn(:)
      real(dp), allocatable :: ams(:, :)
      !! (nov, mmax) (A-B) times vs, the RPA's second product; avs then holds (A+B) vs.
      integer, allocatable :: ord(:)
   end type tddft_space_t

   type :: trc_tddft_op_t
      !! The matvec X -> A X of the module header, for any number of vectors
      !! in one integral pass. Holds the orbitals and the XC cache; the
      !! orbitals are device-resident for the life of the object (mapped on
      !! their own, never the type), the trial densities per call.
      integer :: nao = 0, nocc = 0, nvir = 0
      logical :: ready = .false.
      logical :: dft = .false.
      real(dp) :: cx = 1.0_dp
      !! Exact-exchange fraction applied to K.
      integer :: spin = TDDFT_SPIN_SINGLET
      !! The spin of the trial densities, set before `setup` (it picks the XC kernel): what a triplet changes
      !! is here and in `coulomb`, nothing in the solver.
      logical :: coulomb = .true.
      !! The Coulomb term exists: not for a triplet. Set by `setup`.
      logical :: density_screen = .false.
      !! Screen the matvec's integrals by the trial densities
      !! (`trc_tddft_options_t%density_screen`, which the solve copies here
      !! after `setup`). OFF by default, unlike the option: the screen is sound
      !! only for trial vectors kept at unit norm, which the solve guarantees
      !! and a caller that builds and applies the operator itself does not, so
      !! that caller opts in.
      logical :: count_survivors = .false.
      !! Test hook: `apply` and `apply_rpa` pass `count_survivors` to the folded builds, so `eri%nkept`
      !! reads back the quartets that survived both screens in the last call (for `apply_rpa`, summed over
      !! its symmetric and antisymmetric batches).
      integer :: napply_screened = 0
      !! Calls of `apply`/`apply_rpa` since `setup` that ran with `density_screen` true.
      logical :: force_antisym = .false.
      !! `apply_rpa` carries the antisymmetric half of its batch even when
      !! c_x = 0, where A-B is the diagonal: Ta is formed, its Fock results are
      !! zeroed on the device without a launch (K is not wanted, and the folded
      !! kernels' Coulomb half is not valid for an antisymmetric density) and
      !! the A-B transforms run on them. A test hook for that code path; it no
      !! longer measures that J[Ta] vanishes (`check_tddft_api`'s `rpa_route`
      !! does, against the enumerated kernel).
      logical :: has_budget = .false.
      integer(int64) :: budget = 0
      !! Passed to the XC response only when `has_budget`; absent it takes the
      !! routine's own default, which keeps all vectors in one pass.
      real(dp), allocatable :: cocc(:, :), cvir(:, :), de(:, :)
      !! (nao, nocc), (nao, nvir), (nocc, nvir) orbital-energy differences.
      type(trc_xc_functional_t) :: func
      type(trc_xc_fxc_cache_t) :: cache
      integer :: nvec_max = 16
      !! Most trial vectors one application will be given (`tddft_max_block`, set by the solver before `setup`): it
      !! sizes what the fitted route leaves free on the device for them.
      logical :: signed = .false.
      !! The roots are differences from a reference that need not be the lowest state (spin flip): a negative one is a
      !! result, not an instability.
      logical :: rpa = .false.
      !! The operator is applied through `apply_rpa` (set by the solver before `setup`).
      logical :: fitted = .false.
      !! The two-electron products come from the density-fitted MO blocks `dfx` (module header, THE FITTED ROUTE),
      !! not from the four-centre engine: `setup` was given the fit.
      type(df_excitation_t) :: dfx
      integer :: xc_cap = 0
      !! Vectors the fitted route's XC scratch below has room for.
      integer(int64) :: xc_vec_bytes = 0
      !! Device bytes one trial density in flight costs the f_xc response (X and Z tiles over the resident region, ...).
      real(dp), allocatable :: xc_half(:), xc_tmat(:), xc_vxc(:)
      !! The AO transition densities (nao, nao, nvec), the XC response (nao, nao, nvec) and the (nao, nvir) or
      !! (nocc, nao) half-transforms (per vector), allocated once and grown, not once per application;
      !! device-resident.
   contains
      procedure :: setup => tddft_op_setup
      procedure :: apply => tddft_op_apply
      procedure :: apply_rpa => tddft_op_apply_rpa
      procedure :: transition_dipoles => tddft_op_dipoles
      procedure :: release => tddft_op_release
      procedure :: restore_fit => tddft_op_restore_fit
   end type trc_tddft_op_t

contains

   pure function trc_tddft_refuse_reason(opts, func, nspin, lmax) result(msg)
      !!
      !! Why this calculation cannot run through trc_tddft, or an empty string if
      !! it can. `func` absent is Hartree-Fock (CIS); `nspin` is the reference's
      !! spin count (1 restricted; default 1); `lmax` is the highest angular
      !! momentum of a shell of the basis (`maxval(b%sh_l)`), refused above the
      !! dipole integrals' ceiling MULT_LMAX.
      !!
      type(trc_tddft_options_t), intent(in) :: opts
      type(trc_xc_functional_t), intent(in), optional :: func
      integer, intent(in), optional :: nspin, lmax
      character(len=256) :: msg
      logical :: open_shell
      msg = ""
      if (present(lmax)) then
         if (lmax > MULT_LMAX .and. opts%spin /= TDDFT_SPIN_FLIP) then
            msg = "trc_tddft: the basis has l = "//to_string(lmax)//" shells and the transition dipole needs "// &
                  "multipole integrals, which stop at l = "//to_string(MULT_LMAX)//" at every TERCO_LMAX (MULT_LMAX)"
            return
         end if
      end if
      open_shell = opts%spin == TDDFT_SPIN_UNRESTRICTED .or. opts%spin == TDDFT_SPIN_FLIP
      if (present(nspin)) then
         if (nspin /= 1 .and. .not. open_shell) then
            msg = "trc_tddft: singlet and triplet roots need a closed-shell restricted reference (UHF/UKS is refused)"
            return
         end if
         if (nspin /= 2 .and. open_shell) then
            msg = "trc_tddft: unrestricted and spin-flip roots need an unrestricted reference"
            return
         end if
      end if
      if (opts%spin == TDDFT_SPIN_FLIP .and. .not. opts%tda) then
         msg = "trc_tddft: spin flip is implemented in the Tamm-Dancoff approximation only"
      else if (opts%spin /= TDDFT_SPIN_SINGLET .and. opts%spin /= TDDFT_SPIN_TRIPLET .and. .not. open_shell) then
         msg = "trc_tddft: the solver takes one manifold, singlet or triplet (spin code "//to_string(opts%spin)// &
               " is refused; trc_tddft_run solves both)"
      else if (opts%nroots < 1) then
         msg = "trc_tddft: nroots must be at least 1"
      else if (opts%missed_root_iterations < 0) then
         msg = "trc_tddft: missed_root_iterations must be zero or more"
      else if (.not. present(func)) then
         msg = ""
      else if (len_trim(func%missing) > 0) then
         msg = "trc_tddft: functional '"//trim(func%name)//"' is not available: "//trim(func%missing)
      else if (func%omega /= 0.0_dp .or. func%exx_lr /= 0.0_dp) then
         msg = "trc_tddft: range-separated hybrids ('"//trim(func%name)//"') are refused -- the response needs " &
               //"a second, short-range-screened exchange term this module does not build"
      else if (func%nlc_b /= 0.0_dp .or. func%nlc_c /= 0.0_dp) then
         msg = "trc_tddft: VV10 nonlocal correlation ('"//trim(func%name)//"') has no response term here"
      else if (func%pt2_cos /= 0.0_dp .or. func%pt2_css /= 0.0_dp) then
         msg = "trc_tddft: double hybrids ('"//trim(func%name)//"') are refused -- the PT2 part of the " &
               //"excitation energy is not implemented"
      else if (func%family /= XC_FAMILY_LDA .and. func%family /= XC_FAMILY_GGA) then
         msg = "trc_tddft: only LDA and GGA kernels are implemented ('"//trim(func%name)//"' is a meta-GGA)"
      end if
   end function trc_tddft_refuse_reason

   subroutine tddft_reference_set(this, nocc, cmo, eps, dmat, func, budget)
      !! Copy a restricted SCF result in: `cmo` (nao, nmo, occupied columns
      !! first), `eps` (nmo), `dmat` (nao, nao total density), all host, as
      !! `trc_scf_run` returns them. `func` is given for Kohn-Sham and absent
      !! for Hartree-Fock; `budget` caps the XC scratch (doubles) and, left
      !! out, leaves the routine's default.
      class(trc_tddft_reference_t), intent(inout) :: this
      integer, intent(in) :: nocc
      real(dp), intent(in) :: cmo(:, :), eps(:), dmat(:, :)
      type(trc_xc_functional_t), intent(in), optional :: func
      integer(int64), intent(in), optional :: budget
      this%nocc = nocc
      this%cmo = cmo
      this%eps = eps
      this%dmat = dmat
      this%dft = present(func)
      if (present(func)) this%func = func
      this%has_budget = present(budget)
      if (present(budget)) this%budget = budget
   end subroutine tddft_reference_set

   subroutine tddft_op_setup(this, b, la, ref, err, xg, dfjk)
      !!
      !! Keep the orbitals of `ref` on the device and, for a functional, build
      !! the f_xc cache from its ground-state density. `err` is set, and
      !! nothing is mapped, if the functional is refused or its grid is
      !! missing.
      !!
      class(trc_tddft_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_reference_t), intent(in) :: ref
      type(error_t), intent(out) :: err
      type(trc_xc_grid_t), intent(in), optional :: xg
      !! The grid the SCF converged on, built and on the device; needed for a
      !! functional.
      type(df_jk_t), intent(inout), optional :: dfjk
      !! The fit a --df reference converged with: the operator then applies the fitted integrals
      !! (module header, THE FITTED ROUTE) and the four-centre engine is not used. Its packed B moves into the
      !! operator until `restore_fit`.
      type(trc_tddft_options_t) :: probe
      character(len=256) :: reason
      integer :: n, nocc, nvir, i, a
      integer(int64) :: free_dev, cache_cap
      logical :: triplet

      call this%release()
      triplet = this%spin == TDDFT_SPIN_TRIPLET
      reason = ""
      if (ref%dft) reason = trc_tddft_refuse_reason(probe, ref%func)
      if (len_trim(reason) > 0) then
         call err%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      if (ref%dft .and. .not. present(xg)) then
         call err%set(ERROR_VALIDATION, "trc_tddft: a functional needs the SCF's xc grid")
         return
      end if
      nocc = ref%nocc
      n = size(ref%cmo, 1)
      nvir = size(ref%cmo, 2) - nocc
      if (nocc < 1 .or. nvir < 1 .or. n /= b%nao .or. size(ref%eps) < size(ref%cmo, 2)) then
         call err%set(ERROR_VALIDATION, "trc_tddft: needs at least one occupied and one virtual orbital, " &
                      //"and orbitals of the basis's size")
         return
      end if
      this%nao = n
      this%nocc = nocc
      this%nvir = nvir
      this%has_budget = ref%has_budget
      this%budget = ref%budget
      allocate (this%cocc(n, nocc), this%cvir(n, nvir), this%de(nocc, nvir))
      this%cocc = ref%cmo(:, 1:nocc)
      this%cvir = ref%cmo(:, nocc + 1:nocc + nvir)
      do a = 1, nvir
         do i = 1, nocc
            this%de(i, a) = ref%eps(nocc + a) - ref%eps(i)
         end do
      end do
      this%cx = 1.0_dp
      this%coulomb = .not. triplet
      this%dft = ref%dft
      if (this%dft) then
         this%func = ref%func
         this%cx = ref%func%exx
      end if
      !$acc enter data copyin(this%cocc, this%cvir, this%de)
      if (this%dft) then
         this%cache%triplet = triplet
         if (present(dfjk)) then
            ! The fit's blocks and the cached basis values share what the SCF left. The cache takes at most
            ! 1/XC_CACHE_SHARE of it and always leaves XC_DF_FLOOR bytes (the blocks' minimum and the libraries'): unbounded
            ! it took every free byte after a 40-water SCF and the blocks found none (def2-SVP, 32 GB V100, 17 GB of
            ! packed B beside it). What does not stay resident is collocated again in every application.
            free_dev = device_memory_free_bytes()
            if (free_dev >= 0) then
               cache_cap = min(free_dev/XC_CACHE_SHARE, max(free_dev - XC_DF_FLOOR, 0_int64))
               call this%cache%setup(b, xg, ref%func, ref%dmat, la, res_budget=cache_cap)
            else
               call this%cache%setup(b, xg, ref%func, ref%dmat, la)
            end if
         else
            call this%cache%setup(b, xg, ref%func, ref%dmat, la)
         end if
         if (this%has_budget) then
            this%xc_vec_bytes = trc_xc_fxc_vec_bytes(b, xg, this%cache, this%budget)
         else
            this%xc_vec_bytes = trc_xc_fxc_vec_bytes(b, xg, this%cache)
         end if
      end if
      this%napply_screened = 0
      this%ready = .true.
      if (present(dfjk)) then
         call this%dfx%setup(dfjk, la, this%cocc, this%cvir, df_request_t(this%cx /= 0.0_dp, &
                             this%rpa .and. this%cx /= 0.0_dp, this%nvec_max, tddft_df_reserve(this), this%coulomb), err)
         if (err%has_error()) then
            call this%release()
            return
         end if
         this%fitted = .true.
      end if
   end subroutine tddft_op_setup

   pure function tddft_df_reserve(this) result(bytes)
      !! Device bytes the fitted route's applications allocate beside the MO blocks, for the largest block of
      !! vectors `nvec_max`: x, Ax (twice for the RPA), J, K1 and K2 of the applications (the last two only with
      !! exchange, K2 only for the RPA), the two half-transforms and, for a functional, the AO transition densities
      !! and XC response (nao^2 doubles each, per vector) and the XC kernel's own scratch (taken as one more such
      !! array per vector), and 256 MB of cuBLAS workspace.
      type(trc_tddft_op_t), intent(in) :: this
      integer(int64) :: bytes
      integer(int64) :: nov, nv, n2
      nov = int(this%nocc, int64)*this%nvir
      nv = this%nvec_max
      bytes = 8_int64*nov*nv*(2_int64 + merge(2_int64, 1_int64, this%rpa) + merge(1_int64, 0_int64, this%cx /= 0.0_dp) + &
                              merge(1_int64, 0_int64, this%rpa .and. this%cx /= 0.0_dp))
      bytes = bytes + 8_int64*this%nao*(this%nocc + this%nvir) + 268435456_int64
      if (this%dft) then
         n2 = int(this%nao, int64)**2
         bytes = bytes + 8_int64*3_int64*n2*nv
         ! The response's X and Z tiles over the cached basis values: huge per vector (2 T doubles, T the resident
         ! region), so the blocks must leave room for a few at once. Fewer in flight only means more passes over
         ! the resident region; none is an allocation failure (w30 def2-SVP RPA died there).
         bytes = bytes + this%xc_vec_bytes*min(nv, int(XC_VECTORS_RESERVED, int64))
      end if
   end function tddft_df_reserve

   subroutine tddft_set_pass_cap(nvec)
      !! TESTING: serve the fitted route's applications in pieces of at most `nvec` vectors, the budget a pass
      !! larger than `tddft_max_block` estimated (a tie at the guess cut) is split to; 0 lifts it.
      integer, intent(in) :: nvec
      pass_cap = max(nvec, 0)
   end subroutine tddft_set_pass_cap

   pure subroutine tddft_subspace_sizes(opts, nov, nt, mmax, nguess, nkcap)
      !! The sizes of the Davidson subspace, from the options and the number of occupied-virtual pairs: the
      !! block iterated `nt` (the roots wanted plus a buffer of Ritz vectors), the subspace limit `mmax`, the
      !! guesses `nguess` before the tie extension and the Ritz vectors `nkcap` a collapse keeps. One place for
      !! the solver and for `tddft_max_block`, so the memory budget cannot drift from what the solver does.
      type(trc_tddft_options_t), intent(in) :: opts
      integer, intent(in) :: nov
      integer, intent(out) :: nt, mmax, nguess, nkcap
      integer :: nr
      nr = opts%nroots
      mmax = opts%max_space
      if (mmax <= 0) mmax = 24*max(nr, 3)
      ! The block iterated is the nroots wanted plus a buffer of further Ritz vectors (see the header, MISSED ROOTS).
      nt = min(nr + max(2, nr/2), nov)
      mmax = min(max(mmax, merge(3, 4, opts%tda)*nt), nov)
      nguess = opts%nguess
      if (nguess <= 0) nguess = max(2*nr, nr + 4)
      nguess = min(max(nguess, nt), nov, mmax)
      ! The Ritz vectors kept across a collapse (nkcap of them, plus at most as many corrections) must fit:
      ! 2 nkcap <= mmax; the RPA keeps two vectors per pair and adds two per correction: 4 nkcap <= mmax.
      nkcap = max(nt, min(nt + max(2, nr), mmax/merge(2, 4, opts%tda)))
   end subroutine tddft_subspace_sizes

   pure function tddft_max_block(opts, nov) result(nblock)
      !! The vectors one fitted application is budgeted for: the guesses with the probe's vectors (the first and the
      !! probe's passes) or the corrections of the Ritz vectors iterated (later passes: one per pair, two for the
      !! RPA, which adds the sum and the difference of each; `nt` pairs is the usual largest), at most the subspace.
      !! It is a budget, not a bound: a larger pass (a tie at the guess cut, an open window of up to `nkcap` pairs)
      !! is split into pieces of this size by `tddft_op_apply` and `tddft_op_apply_rpa`, each piece rebuilding the
      !! non-resident chunks, so the rare larger pass costs time and never memory. Sizing for the RPA's 2 nkcap
      !! instead would double the XC reservation of every run.
      type(trc_tddft_options_t), intent(in) :: opts
      integer, intent(in) :: nov
      integer :: nblock
      integer :: nt, mmax, nguess, nkcap
      call tddft_subspace_sizes(opts, nov, nt, mmax, nguess, nkcap)
      nblock = min(mmax, max(nguess + NRAND_PROBE + 4, merge(1, 2, opts%tda)*nt))
   end function tddft_max_block

   subroutine tddft_add_diag(nov, nvec, de, x, ax)
      !! ax += (e_a - e_i) x for every vector, over the amplitudes and the
      !! vectors flattened to one index (the callers pass their (nocc, nvir,
      !! nvec) arrays by sequence association): a loop over a small run-time
      !! extent is one index, not a multi-index do concurrent.
      integer, intent(in) :: nov, nvec
      real(dp), intent(in) :: de(nov), x(nov, nvec)
      real(dp), intent(inout) :: ax(nov, nvec)
      integer(int64) :: t
      integer :: pair, k
      do concurrent(t=0:int(nov, int64)*nvec - 1) local(pair, k)
         pair = int(mod(t, int(nov, int64))) + 1
         k = int(t/int(nov, int64)) + 1
         ax(pair, k) = ax(pair, k) + de(pair)*x(pair, k)
      end do
   end subroutine tddft_add_diag

   subroutine tddft_op_apply(this, b, eri, la, nvec, x, ax, xg)
      !!
      !! ax(:, :, k) := A x(:, :, k) for k = 1..nvec, x and ax HOST arrays
      !! (nocc, nvir, nvec). ONE `fock_split_many_lent` and ONE `fxc_apply_many` call
      !! whatever nvec is. The fitted route runs passes above `nvec_max` in pieces.
      !! tmat and gmat stay on the device between the two cuBLAS transforms, so only
      !! x and ax cross per call. `xg` is needed exactly when `setup` was given a
      !! functional.
      !!
      class(trc_tddft_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc, this%nvir, nvec)
      real(dp), intent(out) :: ax(this%nocc, this%nvir, nvec)
      type(trc_xc_grid_t), intent(in), optional :: xg
      !! Needed exactly when `setup` was given a functional.
      real(dp), allocatable :: tmat(:, :, :), gmat(:, :, :), vxc(:, :, :), half(:, :), half_occ(:, :)
      integer :: n, nocc, nvir, k

      if (.not. this%ready) error stop "trc_tddft: operator used before setup"
      if (this%dft .and. .not. present(xg)) error stop "trc_tddft: a functional's matvec needs the xc grid"
      if (nvec < 1) return
      if (this%fitted) then
         ! The scratch of the fitted route was budgeted for nvec_max vectors at most; a larger pass (a tie at the guess
         ! cut) is served in pieces of that size rather than growing it past what the memory has left.
         do k = 1, nvec, max(this%nvec_max, 1)
            n = min(max(this%nvec_max, 1), nvec - k + 1)
            call tddft_op_apply_df(this, b, la, n, x(:, :, k:k + n - 1), ax(:, :, k:k + n - 1), xg)
         end do
         return
      end if
      n = this%nao
      nocc = this%nocc
      nvir = this%nvir
      allocate (tmat(n, n, nvec), gmat(n, n, nvec), half(n, nvir), half_occ(nocc, n))
      if (this%dft) then
         allocate (vxc(n, n, nvec))
      else
         allocate (vxc(1, 1, 1))
      end if
      !$acc enter data copyin(x) create(ax, tmat, gmat, vxc, half, half_occ)
      do k = 1, nvec
         call la%gemm_mat(this%cocc, x(:, :, k), half)
         call la%gemm_mat(half, this%cvir, tmat(:, :, k), transb="T")
      end do
      if (this%coulomb .or. this%cx /= 0.0_dp) then
         call eri%fock_split_many_lent(b, nvec, tmat, gmat, &
                                       trc_fock_options_t(j_scale=merge(2.0_dp, 0.0_dp, this%coulomb), &
                                                         k_scale=2.0_dp*this%cx, density_screen=this%density_screen, &
                                                         count_survivors=this%count_survivors))
         if (this%density_screen) this%napply_screened = this%napply_screened + 1
      else
         ! A triplet of a pure functional has no two-electron term at all.
         do k = 1, nvec
            call tddft_zero_matrix(n, gmat(:, :, k))
         end do
      end if
      if (this%dft) then
         ! Without a budget the routine's default keeps every vector in one pass.
         if (this%has_budget) then
            call trc_xc_fxc_rks_apply_many_lent(b, xg, this%cache, nvec, tmat, vxc, this%budget, la)
         else
            call trc_xc_fxc_rks_apply_many_lent(b, xg, this%cache, nvec, tmat, vxc, la=la)
         end if
      end if
      do k = 1, nvec
         call la%gemm_mat(this%cocc, gmat(:, :, k), half_occ, transa="T")
         call la%gemm_mat(half_occ, this%cvir, ax(:, :, k))
         if (this%dft) then
            call la%gemm_mat(this%cocc, vxc(:, :, k), half_occ, transa="T")
            call la%gemm_mat(half_occ, this%cvir, ax(:, :, k), alpha=2.0_dp, beta=1.0_dp)
         end if
      end do
      call tddft_add_diag(nocc*nvir, nvec, this%de, x, ax)
      !$acc update self(ax)
      !$acc exit data delete(x, ax, tmat, gmat, vxc, half, half_occ)
      deallocate (tmat, gmat, vxc, half, half_occ)
   end subroutine tddft_op_apply

   subroutine tddft_add_diag_rpa(nov, nvec, de, x, ax)
      !! ax(:, :, 1) += (e_a - e_i) x and ax(:, :, 2) += (e_a - e_i) x, the
      !! diagonal of both A+B and A-B, as `tddft_add_diag` over the flattened
      !! amplitudes.
      integer, intent(in) :: nov, nvec
      real(dp), intent(in) :: de(nov), x(nov, nvec)
      real(dp), intent(inout) :: ax(nov, nvec, 2)
      integer(int64) :: t
      integer :: pair, k
      do concurrent(t=0:int(nov, int64)*nvec - 1) local(pair, k)
         pair = int(mod(t, int(nov, int64))) + 1
         k = int(t/int(nov, int64)) + 1
         ax(pair, k, 1) = ax(pair, k, 1) + de(pair)*x(pair, k)
         ax(pair, k, 2) = ax(pair, k, 2) + de(pair)*x(pair, k)
      end do
   end subroutine tddft_add_diag_rpa

   subroutine tddft_split_density(n, nvec, antisym, tmat)
      !! tmat(:, :, k) (k = 1..nvec) holds the transition densities T; on
      !! return tmat(:, :, k) is the symmetric part (T + T^T)/2 and, when
      !! `antisym`, tmat(:, :, nvec + k) the antisymmetric part (T - T^T)/2.
      !! Device-resident (one density at a time), so `tmat` never visits the
      !! host.
      integer, intent(in) :: n, nvec
      logical, intent(in) :: antisym
      real(dp), intent(inout) :: tmat(n, n, *)
      integer :: k
      do k = 1, nvec
         if (antisym) call tddft_antisym_part(n, tmat(:, :, k), tmat(:, :, nvec + k))
         call tddft_sym_in_place(n, tmat(:, :, k))
      end do
   end subroutine tddft_split_density

   subroutine tddft_antisym_part(n, t, a)
      !! a := (t - t^T)/2.
      integer, intent(in) :: n
      real(dp), intent(in) :: t(n, n)
      real(dp), intent(out) :: a(n, n)
      integer :: i, j
      do concurrent(j=1:n, i=1:n)
         a(i, j) = 0.5_dp*(t(i, j) - t(j, i))
      end do
   end subroutine tddft_antisym_part

   subroutine tddft_sym_in_place(n, t)
      !! t := (t + t^T)/2 in place: the iteration at (i, j), i > j, owns both
      !! (i, j) and (j, i), and the diagonal (t + t)/2 is t exactly.
      integer, intent(in) :: n
      real(dp), intent(inout) :: t(n, n)
      integer :: i, j
      do concurrent(j=1:n, i=1:n)
         if (i > j) then
            t(i, j) = 0.5_dp*(t(i, j) + t(j, i))
            t(j, i) = t(i, j)
         end if
      end do
   end subroutine tddft_sym_in_place

   subroutine tddft_zero_matrix(n, g)
      !! g := 0, on the device.
      integer, intent(in) :: n
      real(dp), intent(out) :: g(n, n)
      integer :: i, j
      do concurrent(j=1:n, i=1:n)
         g(i, j) = 0.0_dp
      end do
   end subroutine tddft_zero_matrix

   subroutine tddft_op_apply_rpa(this, b, eri, la, nvec, x, ax, xg)
      !!
      !! ax(:, :, k, 1) := (A+B) x(:, :, k) and ax(:, :, k, 2) := (A-B) x(:, :, k) for
      !! k = 1..nvec, x and ax HOST arrays (nocc, nvir, nvec [, 2]). ONE
      !! `fock_folded_many_lent` call on the symmetric parts of T (j_scale = 4,
      !! k_scale = 4 c_x), a second on the antisymmetric parts with K only
      !! (`antisymmetric`) when c_x /= 0 or `force_antisym`, and ONE `fxc_apply_many`
      !! call on the symmetric parts. With `force_antisym` and c_x = 0 the antisymmetric
      !! half is zero and set without a launch. The module header derives the products.
      !!
      class(trc_tddft_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc, this%nvir, nvec)
      real(dp), intent(out) :: ax(this%nocc, this%nvir, nvec, 2)
      type(trc_xc_grid_t), intent(in), optional :: xg
      !! Needed exactly when `setup` was given a functional.
      real(dp), allocatable :: tmat(:, :, :), gmat(:, :, :), vxc(:, :, :), half(:, :), half_occ(:, :)
      real(dp), allocatable :: axp(:, :, :, :)
      integer :: n, nocc, nvir, k, ndens
      logical :: antisym
      integer(int64) :: nkept_sym

      if (.not. this%ready) error stop "trc_tddft: operator used before setup"
      if (this%dft .and. .not. present(xg)) error stop "trc_tddft: a functional's matvec needs the xc grid"
      if (nvec < 1) return
      if (this%fitted) then
         ! As in `tddft_op_apply`: pieces of at most nvec_max vectors, the budget of the scratch.
         allocate (axp(this%nocc, this%nvir, min(max(this%nvec_max, 1), nvec), 2))
         do k = 1, nvec, max(this%nvec_max, 1)
            n = min(max(this%nvec_max, 1), nvec - k + 1)
            call tddft_op_apply_rpa_df(this, b, la, n, x(:, :, k:k + n - 1), axp(:, :, 1:n, :), xg)
            ax(:, :, k:k + n - 1, :) = axp(:, :, 1:n, :)
         end do
         return
      end if
      n = this%nao
      nocc = this%nocc
      nvir = this%nvir
      antisym = this%cx /= 0.0_dp .or. this%force_antisym
      ndens = nvec
      if (antisym) ndens = 2*nvec
      allocate (tmat(n, n, ndens), gmat(n, n, ndens), half(n, nvir), half_occ(nocc, n))
      if (this%dft) then
         allocate (vxc(n, n, nvec))
      else
         allocate (vxc(1, 1, 1))
      end if
      !$acc enter data copyin(x) create(ax, tmat, gmat, vxc, half, half_occ)
      do k = 1, nvec
         call la%gemm_mat(this%cocc, x(:, :, k), half)
         call la%gemm_mat(half, this%cvir, tmat(:, :, k), transb="T")
      end do
      call tddft_split_density(n, nvec, antisym, tmat)
      nkept_sym = 0
      if (this%coulomb .or. this%cx /= 0.0_dp) then
         call eri%fock_folded_many_lent(b, nvec, tmat(:, :, 1:nvec), gmat(:, :, 1:nvec), &
                                        trc_fock_options_t(j_scale=merge(4.0_dp, 0.0_dp, this%coulomb), &
                                                          k_scale=4.0_dp*this%cx, density_screen=this%density_screen, &
                                                          count_survivors=this%count_survivors))
         nkept_sym = eri%nkept
         if (this%density_screen) this%napply_screened = this%napply_screened + 1
      else
         ! A triplet of a pure functional has no two-electron term at all.
         do k = 1, nvec
            call tddft_zero_matrix(n, gmat(:, :, k))
         end do
      end if
      if (antisym) then
         if (this%cx /= 0.0_dp) then
            call eri%fock_folded_many_lent(b, nvec, tmat(:, :, nvec + 1:ndens), gmat(:, :, nvec + 1:ndens), &
                                           trc_fock_options_t(j_scale=0.0_dp, k_scale=4.0_dp*this%cx, &
                                                             density_screen=this%density_screen, &
                                                             count_survivors=this%count_survivors), &
                                           antisymmetric=.true.)
            eri%nkept = eri%nkept + nkept_sym
         else
            do k = 1, nvec
               call tddft_zero_matrix(n, gmat(:, :, nvec + k))
            end do
         end if
      end if
      if (this%dft) then
         if (this%has_budget) then
            call trc_xc_fxc_rks_apply_many_lent(b, xg, this%cache, nvec, tmat, vxc, this%budget, la)
         else
            call trc_xc_fxc_rks_apply_many_lent(b, xg, this%cache, nvec, tmat, vxc, la=la)
         end if
      end if
      do k = 1, nvec
         call la%gemm_mat(this%cocc, gmat(:, :, k), half_occ, transa="T")
         call la%gemm_mat(half_occ, this%cvir, ax(:, :, k, 1))
         if (this%dft) then
            call la%gemm_mat(this%cocc, vxc(:, :, k), half_occ, transa="T")
            call la%gemm_mat(half_occ, this%cvir, ax(:, :, k, 1), alpha=4.0_dp, beta=1.0_dp)
         end if
         if (antisym) then
            call la%gemm_mat(this%cocc, gmat(:, :, nvec + k), half_occ, transa="T")
            call la%gemm_mat(half_occ, this%cvir, ax(:, :, k, 2))
         else
            ! A-B is the diagonal: a zero (alpha = 0 never reads the operands'
            ! values) for the diagonal to be added to, on the device as well.
            call la%gemm_mat(half_occ, this%cvir, ax(:, :, k, 2), alpha=0.0_dp)
         end if
      end do
      call tddft_add_diag_rpa(nocc*nvir, nvec, this%de, x, ax)
      !$acc update self(ax)
      !$acc exit data delete(x, ax, tmat, gmat, vxc, half, half_occ)
      deallocate (tmat, gmat, vxc, half, half_occ)
   end subroutine tddft_op_apply_rpa

   subroutine tddft_df_xc_scratch(this, nvec)
      !! Room, on the device, for `nvec` vectors' AO transition densities, XC responses and half-transforms.
      type(trc_tddft_op_t), intent(inout) :: this
      integer, intent(in) :: nvec
      integer(int64) :: n2, nh
      if (nvec <= this%xc_cap) return
      call tddft_df_xc_free(this)
      n2 = int(this%nao, int64)**2
      nh = int(this%nao, int64)*max(this%nvir, this%nocc)
      allocate (this%xc_tmat(n2*nvec), this%xc_vxc(n2*nvec), this%xc_half(nh*nvec))
      !$acc enter data create(this%xc_tmat, this%xc_vxc, this%xc_half)
      this%xc_cap = nvec
   end subroutine tddft_df_xc_scratch

   subroutine tddft_df_xc_free(this)
      !! Release the XC scratch of `tddft_df_xc_scratch` (device copies first) and forget its capacity.
      type(trc_tddft_op_t), intent(inout) :: this
      if (allocated(this%xc_tmat)) then
         !$acc exit data delete(this%xc_tmat, this%xc_vxc, this%xc_half)
         deallocate (this%xc_tmat, this%xc_vxc, this%xc_half)
      end if
      this%xc_cap = 0
   end subroutine tddft_df_xc_free

   subroutine tddft_df_xc_density(this, la, nvec, x, symmetrise)
      !! this%xc_tmat(:, :, k) = C_occ x_k C_vir^T, the AO transition densities the XC kernel takes, on the device, for
      !! every vector in two batched GEMMs; `symmetrise` replaces each by its symmetric part (the RPA's Ts).
      !! `x` is device-resident.
      type(trc_tddft_op_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc*this%nvir, nvec)
      logical, intent(in) :: symmetrise
      type(trc_gemm_batch_t) :: gb
      integer(int64) :: n8, no8, nv8

      n8 = this%nao
      no8 = this%nocc
      nv8 = this%nvir
      call tddft_df_xc_scratch(this, nvec)
      ! half(mu, a, k) = sum_i C_o(mu, i) x(i, a, k), then T_k = half_k C_v^T
      gb = trc_gemm_batch(this%nao, this%nvir, this%nocc, nvec, lda=this%nao, ldb=this%nocc, ldc=this%nao, &
                          sa=0_int64, sb=no8*nv8, sc=n8*nv8)
      call la%gemm_batched(gb, this%cocc, x, this%xc_half)
      gb = trc_gemm_batch(this%nao, this%nao, this%nvir, nvec, lda=this%nao, ldb=this%nao, ldc=this%nao, &
                          sa=n8*nv8, sb=0_int64, sc=n8*n8, transb="T")
      call la%gemm_batched(gb, this%xc_half, this%cvir, this%xc_tmat)
      if (symmetrise) call tddft_split_density(this%nao, nvec, .false., this%xc_tmat)
   end subroutine tddft_df_xc_density

   subroutine tddft_df_add_xc(this, b, la, xg, nvec, alpha, ax)
      !! ax(:, :, k) += alpha C_occ^T f_xc[T_k] C_vir for every vector (T_k = this%xc_tmat, from
      !! `tddft_df_xc_density`): the XC kernel on the grid, exactly as the four-centre matvec applies it (it is not
      !! fitted), the two MO transforms as two batched GEMMs. `ax` is device-resident (the first nvec slabs).
      type(trc_tddft_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: nvec
      real(dp), intent(in) :: alpha
      real(dp), intent(inout) :: ax(this%nocc*this%nvir, *)
      type(trc_gemm_batch_t) :: gb
      integer(int64) :: n8, no8, nv8

      n8 = this%nao
      no8 = this%nocc
      nv8 = this%nvir
      ! Without a budget the routine's default keeps every vector in one pass.
      if (this%has_budget) then
         call trc_xc_fxc_rks_apply_many_lent(b, xg, this%cache, nvec, this%xc_tmat, this%xc_vxc, this%budget, la)
      else
         call trc_xc_fxc_rks_apply_many_lent(b, xg, this%cache, nvec, this%xc_tmat, this%xc_vxc, la=la)
      end if
      ! half(i, mu, k) = C_o^T V_k, then ax_k += alpha half_k C_v
      gb = trc_gemm_batch(this%nocc, this%nao, this%nao, nvec, lda=this%nao, ldb=this%nao, ldc=this%nocc, &
                          sa=0_int64, sb=n8*n8, sc=no8*n8, transa="T")
      call la%gemm_batched(gb, this%cocc, this%xc_vxc, this%xc_half)
      gb = trc_gemm_batch(this%nocc, this%nvir, this%nao, nvec, lda=this%nocc, ldb=this%nao, ldc=this%nocc, &
                          sa=no8*n8, sb=0_int64, sc=no8*nv8)
      call la%gemm_batched(gb, this%xc_half, this%cvir, ax, alpha=alpha, beta=1.0_dp)
   end subroutine tddft_df_add_xc

   subroutine tddft_op_apply_df(this, b, la, nvec, x, ax, xg)
      !!
      !! `tddft_op_apply` over the fitted integrals (module header, THE FITTED ROUTE): ax(:, :, k) := A x(:, :, k) with
      !! A x = (e_a - e_i) x + 2 J[x] - c_x K1[x] + 2 f_xc, J, K1 from `dfx`
      !! (trc_tddft_df.F90) and f_xc as the four-centre route applies it. x and ax are HOST arrays; only they
      !! cross, nocc nvir nvec doubles each way.
      !!
      class(trc_tddft_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc, this%nvir, nvec)
      real(dp), intent(out) :: ax(this%nocc, this%nvir, nvec)
      type(trc_xc_grid_t), intent(in), optional :: xg
      real(dp), allocatable :: jx(:, :), k1(:, :), k2(:, :)
      integer :: nov
      type(timer_type) :: tc

      nov = this%nocc*this%nvir
      allocate (jx(nov, nvec))
      !$acc enter data copyin(x) create(ax, jx)
      if (this%cx /= 0.0_dp) then
         allocate (k1(nov, nvec))
         !$acc enter data create(k1)
      end if
      call this%dfx%apply(la, nvec, x, jx, k1, want_k2=.false.)
      call this%dfx%tbl%step_on(la, ST_DF_REST, tc)
      if (this%cx /= 0.0_dp) then
         call tddft_df_combine_tda(nov, nvec, 2.0_dp, this%cx, jx, k1, ax)
      else
         call tddft_df_combine_tda_j(nov, nvec, 2.0_dp, jx, ax)
      end if
      call this%dfx%tbl%step_off(la, ST_DF_REST, tc)
      if (this%dft) then
         call this%dfx%tbl%step_on(la, ST_DF_FXC, tc)
         call tddft_df_xc_density(this, la, nvec, x, .false.)
         call tddft_df_add_xc(this, b, la, xg, nvec, 2.0_dp, ax)
         call this%dfx%tbl%step_off(la, ST_DF_FXC, tc)
      end if
      call this%dfx%tbl%step_on(la, ST_DF_REST, tc)
      call tddft_add_diag(nov, nvec, this%de, x, ax)
      !$acc update self(ax)
      !$acc exit data delete(x, ax, jx)
      if (allocated(k1)) then
         !$acc exit data delete(k1)
      end if
      call this%dfx%tbl%step_off(la, ST_DF_REST, tc)
   end subroutine tddft_op_apply_df

   subroutine tddft_op_apply_rpa_df(this, b, la, nvec, x, ax, xg)
      !!
      !! `tddft_op_apply_rpa` over the fitted integrals: ax(:, :, k, 1) := (A+B) x_k = (e_a - e_i) x + 4 J[x] - c_x
      !! (K1[x] + K2[x]) + 4 f_xc[Ts], ax(:, :, k, 2) := (A-B) x_k = (e_a - e_i) x - c_x (K1[x] - K2[x]), the module
      !! header's products with (pq|rs) = sum_Q B^Q_pq B^Q_rs (K2 only with exchange). One pass over the fitted
      !! blocks serves both, for the nvec of one piece: `tddft_op_apply_rpa` splits a pass above `nvec_max` and every
      !! piece rebuilds the non-resident chunks.
      !!
      class(trc_tddft_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc, this%nvir, nvec)
      real(dp), intent(out) :: ax(this%nocc, this%nvir, nvec, 2)
      type(trc_xc_grid_t), intent(in), optional :: xg
      real(dp), allocatable :: jx(:, :), k1(:, :), k2(:, :)
      integer :: nov
      type(timer_type) :: tc

      nov = this%nocc*this%nvir
      allocate (jx(nov, nvec))
      !$acc enter data copyin(x) create(ax, jx)
      if (this%cx /= 0.0_dp) then
         allocate (k1(nov, nvec), k2(nov, nvec))
         !$acc enter data create(k1, k2)
      end if
      call this%dfx%apply(la, nvec, x, jx, k1, k2, this%cx /= 0.0_dp)
      call this%dfx%tbl%step_on(la, ST_DF_REST, tc)
      if (this%cx /= 0.0_dp) then
         call tddft_df_combine_rpa(nov, nvec, this%cx, jx, k1, k2, ax)
      else
         call tddft_df_combine_rpa_j(nov, nvec, jx, ax)
      end if
      call this%dfx%tbl%step_off(la, ST_DF_REST, tc)
      if (this%dft) then
         call this%dfx%tbl%step_on(la, ST_DF_FXC, tc)
         call tddft_df_xc_density(this, la, nvec, x, .true.)
         call tddft_df_add_xc(this, b, la, xg, nvec, 4.0_dp, ax)
         call this%dfx%tbl%step_off(la, ST_DF_FXC, tc)
      end if
      call this%dfx%tbl%step_on(la, ST_DF_REST, tc)
      call tddft_add_diag_rpa(nov, nvec, this%de, x, ax)
      !$acc update self(ax)
      !$acc exit data delete(x, ax, jx)
      if (allocated(k1)) then
         !$acc exit data delete(k1, k2)
      end if
      call this%dfx%tbl%step_off(la, ST_DF_REST, tc)
   end subroutine tddft_op_apply_rpa_df

   subroutine tddft_op_dipoles(this, b, pl, la, nvec, x, tdip)
      !! tdip(:, k) = sqrt(2) sum_ia x(i, a, k) <i|r|a>, the singlet transition
      !! dipole of an excitation with unit-norm amplitudes, origin at zero
      !! (immaterial: <i|a> = 0). x host (nocc, nvir, nvec). Zero, by spin, for a triplet or spin-flip operator.
      class(trc_tddft_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc, this%nvir, nvec)
      real(dp), intent(out) :: tdip(3, nvec)
      real(dp), allocatable :: mmat(:, :, :), dip(:, :, :), dmo(:, :, :), half(:, :)
      integer :: n, c, k

      if (.not. this%ready) error stop "trc_tddft: operator used before setup"
      if (this%spin == TDDFT_SPIN_TRIPLET .or. this%spin == TDDFT_SPIN_FLIP) then
         tdip = 0.0_dp
         return
      end if
      n = this%nao
      ! All TRC_NMULT components are evaluated for the 3 dipoles: terco has no
      ! dipole-only multipole routine (trc_cphf/trc_cpks do the same), and this
      ! runs once per solve.
      allocate (mmat(n, n, TRC_NMULT))
      call trc_multipoles(b, pl, [0.0_dp, 0.0_dp, 0.0_dp], mmat)
      allocate (dip(n, n, 3), dmo(this%nocc, this%nvir, 3), half(n, this%nvir))
      dip = mmat(:, :, 1:3)
      deallocate (mmat)
      !$acc enter data copyin(dip) create(dmo, half)
      do c = 1, 3
         call la%gemm_mat(dip(:, :, c), this%cvir, half)
         call la%gemm_mat(this%cocc, half, dmo(:, :, c), transa="T")
      end do
      !$acc update self(dmo)
      !$acc exit data delete(dip, dmo, half)
      do k = 1, nvec
         do c = 1, 3
            tdip(c, k) = sqrt(2.0_dp)*sum(x(:, :, k)*dmo(:, :, c))
         end do
      end do
      deallocate (dip, dmo, half)
   end subroutine tddft_op_dipoles

   subroutine tddft_op_restore_fit(this, dfjk)
      !! Hand the fit's packed B back to `dfjk` (a no-op for an operator without a fit). Call it after `release`.
      class(trc_tddft_op_t), intent(inout) :: this
      type(df_jk_t), intent(inout) :: dfjk
      call this%dfx%restore(dfjk)
   end subroutine tddft_op_restore_fit

   subroutine tddft_op_release(this)
      class(trc_tddft_op_t), intent(inout) :: this
      if (this%ready) then
         !$acc exit data delete(this%cocc, this%cvir, this%de)
      end if
      call this%cache%release()
      call tddft_df_xc_free(this)
      ! The step table of a fitted solve: where its matvecs spent their time.
      if (this%fitted) call this%dfx%report(sum(this%dfx%tbl%t))
      call this%dfx%release()
      this%fitted = .false.
      if (allocated(this%cocc)) deallocate (this%cocc)
      if (allocated(this%cvir)) deallocate (this%cvir)
      if (allocated(this%de)) deallocate (this%de)
      this%ready = .false.
      this%dft = .false.
      this%nao = 0
      this%nocc = 0
      this%nvir = 0
      this%budget = 0
   end subroutine tddft_op_release

   subroutine tddft_fail(res, code, msg)
      type(trc_tddft_result_t), intent(inout) :: res
      integer, intent(in) :: code
      character(len=*), intent(in) :: msg
      res%converged = .false.
      call res%err%set(code, msg)
   end subroutine tddft_fail

   subroutine tddft_report_window(res, nopen)
      !! Record the candidates the missed-root check left open (`tddft_window`):
      !! `res%window_open` / `res%nwindow_open`, and one warning in the log, which names
      !! the option that iterates them.
      type(trc_tddft_result_t), intent(inout) :: res
      integer, intent(in) :: nopen
      character(len=*), parameter :: HEAD = "trc_tddft: the missed-root check left "
      character(len=*), parameter :: TAIL = " candidate Ritz pair(s) not converged; the returned roots are converged, "// &
                                            "but a root below the highest of them, in a symmetry the guesses do "// &
                                            "not reach, is not excluded, and then a returned root may be a "// &
                                            "different state than the one wanted; raise missed_root_iterations "// &
                                            "(--tddft-missed-root-iterations) to iterate the candidates"
      character(len=:), allocatable :: num, msg
      res%nwindow_open = nopen
      res%window_open = nopen > 0
      if (nopen > 0) then
         ! Joined into an exact-length local: one nvfortran release mispasses the length of a message built in the call.
         num = to_string(nopen)
         allocate (character(len=len(HEAD) + len(num) + len(TAIL)) :: msg)
         msg = HEAD//num//TAIL
         call global_logger%warning(msg)
      end if
   end subroutine tddft_report_window

   subroutine tddft_orthonormalise(nov, m, mmax, vs, nc, tc, nnew)
      !! Orthonormalise the columns of tc(:, 1:nc) against vs(:, 1:m) and one
      !! another (classical Gram-Schmidt, twice), keeping those that stay
      !! above DROP_REL of their starting norm. The survivors are compacted into
      !! the first nnew columns of tc and appended to vs after column m. At most
      !! mmax - m are kept: vs has mmax columns, and when mmax is the problem
      !! dimension roundoff must not let a dependent vector past it.
      !! The projection against the m vectors already in the subspace, the long one, is two GEMMs per
      !! pass for every column at once (with at least two columns and two vectors); it was a dot product
      !! per vector pair, 0.3 s of a 20-water RPA solve. Only the few survivors of this call are
      !! projected one column at a time.
      integer, intent(in) :: nov, m, mmax, nc
      real(dp), intent(inout) :: vs(nov, *), tc(nov, nc)
      integer, intent(out) :: nnew
      real(dp) :: n1
      real(dp) :: n0(max(nc, 1)), projn(max(nc, 1))
      real(dp), allocatable :: projo(:, :)
      !! (m, nc): 19 MB at 200 roots, so on the heap, not an automatic array on the 8 MB default stack.
      integer :: j, p, q, mm
      allocate (projo(max(m, 1), max(nc, 1)))
      nnew = 0
      mm = m
      do j = 1, nc
         n0(j) = sqrt(sum(tc(:, j)**2))
      end do
      if (m >= 2 .and. nc >= 2) then
         do p = 1, 2
            call pic_gemm(vs(1:nov, 1:m), tc(:, 1:nc), projo(1:m, 1:nc), "T", "N", 1.0_dp, 0.0_dp)
            call pic_gemm(vs(1:nov, 1:m), projo(1:m, 1:nc), tc(:, 1:nc), "N", "N", -1.0_dp, 1.0_dp)
         end do
      else
         ! A GEMM with one column or one vector is a GEMV: kept off BLAS as a guard for the device build, which loads
         ! two OpenMP runtimes (nvomp and MKL's iomp5/gomp), where MKL's dgemv segfaulted. Remove the guard when
         ! GitHub issue #311 (the double OpenMP link) is fixed.
         do j = 1, nc
            do p = 1, 2
               do q = 1, m
                  projo(q, 1) = sum(vs(:, q)*tc(:, j))
               end do
               do q = 1, m
                  tc(:, j) = tc(:, j) - projo(q, 1)*vs(:, q)
               end do
            end do
         end do
      end if
      do j = 1, nc
         if (mm >= mmax) exit
         if (.not. (n0(j) > 0.0_dp)) cycle
         do p = 1, 2
            do q = m + 1, mm
               projn(q - m) = sum(vs(:, q)*tc(:, j))
            end do
            do q = m + 1, mm
               tc(:, j) = tc(:, j) - projn(q - m)*vs(:, q)
            end do
         end do
         n1 = sqrt(sum(tc(:, j)**2))
         if (.not. (n1 > DROP_REL*n0(j))) cycle
         mm = mm + 1
         nnew = nnew + 1
         vs(:, mm) = tc(:, j)/n1
      end do
      do j = 1, nnew
         tc(:, j) = vs(:, m + j)
      end do
   end subroutine tddft_orthonormalise

   subroutine tddft_probe_vectors(sp)
      !! Fill sp%tp with the probe: the unit vectors of the sp%nprobe
      !! next-lowest orbital-energy differences (none of which the guesses
      !! held) and sp%nrand random vectors. A random vector has weight in every
      !! symmetry sector, which no unit vector of the lowest differences can
      !! promise: a root whose sector has no pair among them is reached only
      !! through it. Each is weighted by 1/(e_a - e_i), which favours the
      !! low-lying pairs the low roots are made of. The numbers come from pic's
      !! SplitMix64 with a fixed seed (`pic_rng`: bit-identical on every
      !! compiler, thread count and rank), so a run reproduces.
      type(tddft_space_t), intent(inout) :: sp
      type(splitmix64_t) :: gen
      integer :: j, k, nov
      nov = size(sp%tp, 1)
      sp%tp = 0.0_dp
      do j = 1, sp%nprobe
         sp%tp(sp%ord(sp%nguess + j), j) = 1.0_dp
      end do
      call gen%seed(PROBE_SEED)
      do k = 1, sp%nrand
         do j = 1, nov
            sp%tp(j, sp%nprobe + k) = (2.0_dp*next_real_dp(gen) - 1.0_dp)/max(sp%dgn(j), PRECOND_FLOOR)
         end do
      end do
   end subroutine tddft_probe_vectors

   subroutine tddft_window(sp, nr, theta, rnorm, nkc, track, buffer_tol, win)
      !! Which of the nkc Ritz pairs (theta ascending, residual norms rnorm) are
      !! iterated, and how many candidates stay open.
      !!
      !! The lowest sp%nt are always iterated. A further pair is a CANDIDATE when its
      !! Ritz interval [theta - |r|, theta + |r|] reaches below the nr-th Ritz value,
      !! it is not converged (|r| >= `buffer_tol`) and |r| < theta/2. Pairs with
      !! |r| >= theta/2 (typically the random probe's pairs in the high spectrum) are
      !! too poorly resolved to judge, so they are neither iterated nor counted; a
      !! root only they could reach is outside what `window_open` reports.
      !!
      !! With `track` (after the probe, for at most `missed_root_iterations` iterations)
      !! the candidates are iterated, lowest first, until sp%nkcap - sp%nt are taken.
      !! Each costs one slot whatever its index; win%act and win%kept_index record the
      !! kept indices, and a collapse keeps exactly those. win%nopen counts the
      !! candidates left open at the end of a solve, and the solver reports it as
      !! `window_open`.
      type(tddft_space_t), intent(in) :: sp
      integer, intent(in) :: nr, nkc
      real(dp), intent(in) :: theta(:), rnorm(:)
      real(dp), intent(in) :: buffer_tol
      logical, intent(in) :: track
      type(tddft_window_t), intent(inout) :: win
      integer :: k, n
      real(dp) :: resolved
      win%nact = sp%nt
      win%act = .false.
      win%act(1:sp%nt) = .true.
      win%nopen = 0
      do k = sp%nt + 1, nkc
         resolved = 0.5_dp*theta(k)
         if (sp%signed) resolved = SIGNED_RESOLVED
         if (.not. (theta(k) - rnorm(k) < theta(nr) .and. rnorm(k) < resolved .and. rnorm(k) >= buffer_tol)) cycle
         win%nopen = win%nopen + 1
         if (track .and. win%nact < sp%nkcap) then
            win%act(k) = .true.
            win%nact = win%nact + 1
         end if
      end do
      n = 0
      do k = 1, nkc
         if (win%act(k)) then
            n = n + 1
            win%kept_index(n) = k
         end if
      end do
   end subroutine tddft_window

   subroutine tddft_probe(sp, xr, axr, nnew)
      !! Append the probe (`tddft_probe_vectors`) to the subspace, collapsing
      !! onto the Ritz vectors xr/axr first if there is no room. nnew is the
      !! number kept (0: all lay inside the space); sp%m advances by it.
      type(tddft_space_t), intent(inout) :: sp
      real(dp), intent(in) :: xr(:, :), axr(:, :)
      integer, intent(out) :: nnew
      integer :: nt, np
      nt = size(xr, 2)
      np = sp%nprobe + sp%nrand
      call tddft_probe_vectors(sp)
      if (sp%m + np > sp%mmax) then
         sp%vs(:, 1:nt) = xr
         sp%avs(:, 1:nt) = axr
         sp%m = nt
         sp%ncollapse = sp%ncollapse + 1
      end if
      call tddft_orthonormalise(size(xr, 1), sp%m, sp%mmax, sp%vs, np, sp%tp, nnew)
      sp%m = sp%m + nnew
   end subroutine tddft_probe

   subroutine tddft_rpa_collapse(sp, uc, vc)
      !! Collapse the RPA subspace onto the span of the current Ritz vectors p
      !! and m, whose coefficients in the subspace basis are the columns of
      !! uc and vc (m, nt): the orthonormalised span becomes the new basis and
      !! both products (A+B) V and (A-B) V are transformed with it, so no
      !! matvec is spent. A pair numerically inside the span is dropped.
      type(tddft_space_t), intent(inout) :: sp
      real(dp), intent(in) :: uc(:, :), vc(:, :)
      real(dp), allocatable :: cc(:, :), qm(:, :), work(:, :)
      integer :: m, nt, nq, nov
      m = sp%m
      nt = size(uc, 2)
      nov = size(sp%vs, 1)
      allocate (cc(m, 2*nt), qm(m, 2*nt), work(nov, 2*nt))
      cc(:, 1:nt) = uc(1:m, :)
      cc(:, nt + 1:2*nt) = vc(1:m, :)
      call tddft_orthonormalise(m, 0, 2*nt, qm, 2*nt, cc, nq)
      call pic_gemm(sp%vs(:, 1:m), qm(:, 1:nq), work(:, 1:nq), "N", "N", 1.0_dp, 0.0_dp)
      sp%vs(:, 1:nq) = work(:, 1:nq)
      call pic_gemm(sp%avs(:, 1:m), qm(:, 1:nq), work(:, 1:nq), "N", "N", 1.0_dp, 0.0_dp)
      sp%avs(:, 1:nq) = work(:, 1:nq)
      call pic_gemm(sp%ams(:, 1:m), qm(:, 1:nq), work(:, 1:nq), "N", "N", 1.0_dp, 0.0_dp)
      sp%ams(:, 1:nq) = work(:, 1:nq)
      sp%m = nq
      sp%ncollapse = sp%ncollapse + 1
   end subroutine tddft_rpa_collapse

   subroutine tddft_rpa_probe(sp, uc, vc, nnew, collapsed)
      !! As `tddft_probe` for the RPA subspace, after a collapse
      !! onto the Ritz vectors (uc, vc: `tddft_rpa_collapse`) if there is no room.
      !! uc and vc are coefficients in the basis the iteration started with, so
      !! once this iteration has collapsed (`collapsed`) they no longer describe
      !! sp%vs and a second collapse would keep arbitrary combinations; the
      !! space then holds the Ritz span already and the probe is only appended
      !! (what does not fit is dropped by the orthonormalisation).
      type(tddft_space_t), intent(inout) :: sp
      real(dp), intent(in) :: uc(:, :), vc(:, :)
      integer, intent(out) :: nnew
      logical, intent(in) :: collapsed
      integer :: np
      np = sp%nprobe + sp%nrand
      call tddft_probe_vectors(sp)
      if (sp%m + np > sp%mmax .and. .not. collapsed) call tddft_rpa_collapse(sp, uc, vc)
      call tddft_orthonormalise(size(sp%vs, 1), sp%m, sp%mmax, sp%vs, np, sp%tp, nnew)
      sp%m = sp%m + nnew
   end subroutine tddft_rpa_probe

   pure function tddft_triplet_unstable(what) result(msg)
      !! The error of a triplet-unstable reference; `what` is the evidence.
      character(len=*), intent(in) :: what
      character(len=:), allocatable :: msg
      msg = "trc_tddft: the reference is triplet-unstable: "//what//", so this closed shell is a saddle point "// &
            "against spin polarisation and a lower unrestricted solution exists; converge an unrestricted reference"
   end function tddft_triplet_unstable

   subroutine tddft_rpa_subspace(sp, spin, ap, am, w2, zc, err)
      !! The RPA subspace problem (module header): Ap = V^T (A+B) V and
      !! Am = V^T (A-B) V of the m columns in use, symmetrised, then the
      !! eigenvalues w2 (ascending) of Am^{1/2} Ap Am^{1/2} and its
      !! eigenvectors zc. On return `am` holds Am^{1/2}. `err` is set when Am
      !! or the product is not positive definite or LAPACK fails. Only the
      !! subspace is tested: instability along a direction V has not reached is
      !! not detected.
      type(tddft_space_t), intent(inout) :: sp
      integer, intent(in) :: spin
      !! The manifold, for the message: A+B holds the Coulomb term and the kernel, so its instability is the
      !! manifold's own; A-B is exchange alone, the same for both spins.
      real(dp), intent(inout) :: ap(:, :), am(:, :), zc(:, :)
      real(dp), intent(out) :: w2(:)
      character(len=*), intent(out) :: err
      real(dp), allocatable :: sam(:), work(:, :)
      integer :: m, j, k
      integer(default_int) :: linfo
      m = sp%m
      err = ""
      sp%nzero = 0
      allocate (sam(m), work(m, m))
      call pic_gemm(sp%vs(:, 1:m), sp%avs(:, 1:m), ap(1:m, 1:m), "T", "N", 1.0_dp, 0.0_dp)
      call pic_gemm(sp%vs(:, 1:m), sp%ams(:, 1:m), am(1:m, 1:m), "T", "N", 1.0_dp, 0.0_dp)
      do j = 1, m
         do k = 1, j - 1
            ap(k, j) = 0.5_dp*(ap(k, j) + ap(j, k))
            ap(j, k) = ap(k, j)
            am(k, j) = 0.5_dp*(am(k, j) + am(j, k))
            am(j, k) = am(k, j)
         end do
      end do
      zc(1:m, 1:m) = am(1:m, 1:m)
      call pic_syev(zc(1:m, 1:m), sam, "V", "U", linfo)
      if (linfo /= 0 .or. .not. all(ieee_is_finite(sam))) then
         err = "trc_tddft: the subspace eigenproblem broke down (NaN or LAPACK failure)"
         return
      end if
      if (.not. (sam(1) > 0.0_dp)) then
         err = "trc_tddft: A-B is not positive definite in the Davidson subspace ("//to_string(sam(1), "es10.2") &
               //"): the reference may be unstable and the RPA roots complex"
         return
      end if
      do j = 1, m
         work(:, j) = zc(1:m, j)*sqrt(sam(j))
      end do
      call pic_gemm(work, zc(1:m, 1:m), am(1:m, 1:m), "N", "T", 1.0_dp, 0.0_dp)
      call pic_gemm(ap(1:m, 1:m), am(1:m, 1:m), work, "N", "N", 1.0_dp, 0.0_dp)
      call pic_gemm(am(1:m, 1:m), work, zc(1:m, 1:m), "N", "N", 1.0_dp, 0.0_dp)
      do j = 1, m
         do k = 1, j - 1
            zc(k, j) = 0.5_dp*(zc(k, j) + zc(j, k))
         end do
      end do
      call pic_syev(zc(1:m, 1:m), w2(1:m), "V", "U", linfo)
      if (linfo /= 0 .or. .not. all(ieee_is_finite(w2(1:m)))) then
         err = "trc_tddft: the subspace eigenproblem broke down (NaN or LAPACK failure)"
         return
      end if
      if (spin == TDDFT_SPIN_UNRESTRICTED .and. w2(1) > -ZERO_MODE**2) then
         ! The zero modes go behind the excitations, where the lowest-root selection never reaches them.
         sp%nzero = count(w2(1:m) < ZERO_MODE**2)
         if (sp%nzero > 0) then
            sam = w2(1:m)
            w2(1:m) = cshift(sam, sp%nzero)
            work = zc(1:m, 1:m)
            zc(1:m, 1:m) = cshift(work, sp%nzero, dim=2)
         end if
         return
      end if
      if (.not. (w2(1) > 0.0_dp) .and. spin == TDDFT_SPIN_TRIPLET) then
         err = tddft_triplet_unstable("a triplet RPA root has w^2 = "//to_string(w2(1), "es10.2")//" Eh^2")
      else if (spin == TDDFT_SPIN_UNRESTRICTED) then
         err = "trc_tddft: the unrestricted reference is unstable: an RPA root has w^2 = "//to_string(w2(1), "es10.2")// &
               " Eh^2 (A+B is not positive definite), so a lower unrestricted solution exists; converge that one"
      else if (.not. (w2(1) > 0.0_dp)) then
         err = "trc_tddft: a non-positive RPA root w^2 ("//to_string(w2(1), "es10.2")//" Eh^2): A+B is not " &
               //"positive definite in the Davidson subspace, the reference may be unstable"
      end if
   end subroutine tddft_rpa_subspace

   subroutine tddft_rpa_iterate(b, eri, la, op, xg, opts, sp, res)
      !!
      !! The RPA block Davidson iteration of the module header, from the
      !! guesses in sp%vs(:, 1:sp%m) (set by `trc_tddft_solve_rks`, which also
      !! sizes the subspace). Fills res%omega, xamp, yamp, resid and space and
      !! sets res%converged, or sets res%err; the dipoles are the caller's.
      !! The control flow (buffer vectors, one probe before acceptance,
      !! breakdown, NaN, non-convergence) is that of the TDA loop.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      class(trc_tddft_op_t), intent(inout) :: op
      type(trc_xc_grid_t), intent(in), optional :: xg
      type(trc_tddft_options_t), intent(in) :: opts
      type(tddft_space_t), intent(inout) :: sp
      type(trc_tddft_result_t), intent(inout) :: res

      real(dp), allocatable :: ap(:, :), am(:, :), zc(:, :), w2(:), om(:), uc(:, :), vc(:, :)
      real(dp), allocatable :: pr(:, :), mr(:, :), r1(:, :), r2(:, :), tc(:, :), rnorm(:), dgn(:), prod(:, :, :, :)
      real(dp) :: buffer_threshold, dx, dy, nrm
      integer :: nov, nocc, nvir, nr, nt, nnew, nunc, nmain, m, j, k, ioff, c0, nkc, xiter
      type(tddft_window_t) :: win
      logical :: collapsed, have_th
      type(timer_type) :: th
      character(len=512) :: reason
      character(len=1024) :: logline
      logical :: done, probed

      nocc = op%nocc
      nvir = op%nvir
      nov = nocc*nvir
      nr = opts%nroots
      nt = sp%nt
      buffer_threshold = max(BUFFER_TOL, 100.0_dp*opts%conv_tol)
      allocate (ap(sp%mmax, sp%mmax), am(sp%mmax, sp%mmax), zc(sp%mmax, sp%mmax), w2(sp%mmax))
      ! Room for every Ritz pair of the subspace once the probe has run.
      allocate (om(sp%mmax), uc(sp%mmax, sp%mmax), vc(sp%mmax, sp%mmax), pr(nov, sp%mmax), mr(nov, sp%mmax))
      allocate (r1(nov, sp%mmax), r2(nov, sp%mmax), tc(nov, 2*sp%mmax), rnorm(sp%mmax), dgn(nov))
      allocate (win%act(sp%mmax), win%kept_index(sp%mmax))
      dgn = reshape(op%de, [nov])
      probed = .false.
      done = .false.
      xiter = 0
      win%nopen = 0
      nnew = sp%m
      res%iterations = 0
      res%nmatvec = 0
      res%max_pass = 0
      have_th = .false.

      do
         ! (A+B) and (A-B) on the vectors added since the last pass: one integral pass.
         if (nnew > 0) then
            c0 = sp%m - nnew + 1
            allocate (prod(nocc, nvir, nnew, 2))
            if (op%fitted .and. have_th) call op%dfx%tbl%add_time(ST_DF_HOST, th%get_elapsed_time())
            call op%apply_rpa(b, eri, la, nnew, sp%vs(:, c0:sp%m), prod, xg)
            call th%start()
            have_th = .true.
            sp%avs(:, c0:sp%m) = reshape(prod(:, :, :, 1), [nov, nnew])
            sp%ams(:, c0:sp%m) = reshape(prod(:, :, :, 2), [nov, nnew])
            deallocate (prod)
            res%nmatvec = res%nmatvec + nnew
            res%max_pass = max(res%max_pass, nnew)
            if (.not. all(ieee_is_finite(sp%avs(:, c0:sp%m))) .or. .not. all(ieee_is_finite(sp%ams(:, c0:sp%m)))) then
               call tddft_fail(res, ERROR_GENERIC, "trc_tddft: the matvec returned NaN or Inf")
               exit
            end if
         end if
         res%iterations = res%iterations + 1
         collapsed = .false.
         m = sp%m

         call tddft_rpa_subspace(sp, op%spin, ap, am, w2, zc, reason)
         if (len_trim(reason) > 0) then
            call tddft_fail(res, ERROR_GENERIC, trim(reason))
            exit
         end if

         ! Ritz vectors p = V u, m = V v (p.m = 1), the products on them and the
         ! residuals r1 = (A+B)p - w m, r2 = (A-B)m - w p of the lowest nt.
         ! The lowest nt, or all of them once the probe has run (`tddft_window`).
         nkc = m - sp%nzero
         if (nkc < nt) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: "//to_string(sp%nzero)//" zero mode(s) of a degenerate "// &
                            "open shell leave fewer excitations than were asked for (nroots = "//to_string(nr)//")")
            exit
         end if
         if (.not. probed) nkc = nt
         om(1:nkc) = sqrt(w2(1:nkc))
         call pic_gemm(am(1:m, 1:m), zc(1:m, 1:nkc), uc(1:m, 1:nkc), "N", "N", 1.0_dp, 0.0_dp)
         do k = 1, nkc
            uc(1:m, k) = uc(1:m, k)/sqrt(om(k))
         end do
         call pic_gemm(ap(1:m, 1:m), uc(1:m, 1:nkc), vc(1:m, 1:nkc), "N", "N", 1.0_dp, 0.0_dp)
         do k = 1, nkc
            vc(1:m, k) = vc(1:m, k)/om(k)
         end do
         call pic_gemm(sp%vs(:, 1:m), uc(1:m, 1:nkc), pr(:, 1:nkc), "N", "N", 1.0_dp, 0.0_dp)
         call pic_gemm(sp%vs(:, 1:m), vc(1:m, 1:nkc), mr(:, 1:nkc), "N", "N", 1.0_dp, 0.0_dp)
         call pic_gemm(sp%avs(:, 1:m), uc(1:m, 1:nkc), r1(:, 1:nkc), "N", "N", 1.0_dp, 0.0_dp)
         call pic_gemm(sp%ams(:, 1:m), vc(1:m, 1:nkc), r2(:, 1:nkc), "N", "N", 1.0_dp, 0.0_dp)
         do k = 1, nkc
            r1(:, k) = r1(:, k) - om(k)*mr(:, k)
            r2(:, k) = r2(:, k) - om(k)*pr(:, k)
            rnorm(k) = sqrt(0.5_dp*(sum(r1(:, k)**2) + sum(r2(:, k)**2)))
         end do
         if (all(ieee_is_finite(rnorm(1:nkc)))) then
            if (probed) xiter = xiter + 1
            call tddft_window(sp, nr, om, rnorm, nkc, probed .and. xiter <= opts%missed_root_iterations, buffer_threshold, win)
         else
            win%act(1:nkc) = .true.
            win%nact = nt
            win%kept_index(1:nt) = [(k, k=1, nt)]
            win%nopen = 0
         end if
         nunc = 0
         nmain = 0
         do k = 1, nkc
            if (.not. win%act(k)) cycle
            if (.not. (rnorm(k) < merge(opts%conv_tol, buffer_threshold, k <= nr))) then
               nunc = nunc + 1
               if (k <= nr) nmain = nmain + 1
            end if
         end do
         if (opts%verbose) then
            write (logline, "(a,i0,a,i0,a,i0,a,es9.2,a,f14.8)") "   tddft rpa it ", res%iterations, ": space ", m, &
               ", unconverged ", nunc, ", max resid ", maxval(rnorm(1:nr)), ", w1 ", om(1)
            call global_logger%info(trim(logline))
         end if
         if (.not. all(ieee_is_finite(rnorm(1:nkc)))) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: a residual is NaN or Inf")
            exit
         end if
         if (nunc == 0) then
            if (.not. probed .and. sp%nprobe + sp%nrand > 0) then
               probed = .true.
               call tddft_rpa_probe(sp, uc(:, 1:nt), vc(:, 1:nt), nnew, collapsed)
               if (nnew > 0) cycle
            end if
            done = .true.
            exit
         end if
         if (res%iterations >= opts%max_iteration) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: not converged in "//to_string(opts%max_iteration)// &
                            " iterations, residual "//to_string(maxval(rnorm(1:nr)), "es9.2")//" (conv_tol "// &
                            to_string(opts%conv_tol, "es9.2")//")")
            exit
         end if

         ! Preconditioned corrections of X and of Y for each unconverged root, packed first.
         ioff = 0
         do k = 1, nkc
            if (.not. win%act(k)) cycle
            if (rnorm(k) < merge(opts%conv_tol, buffer_threshold, k <= nr)) cycle
            ioff = ioff + 1
            do j = 1, nov
               dx = dgn(j) - om(k)
               if (abs(dx) < PRECOND_FLOOR) dx = sign(PRECOND_FLOOR, dx)
               dy = dgn(j) + om(k)
               tc(j, 2*ioff - 1) = -0.5_dp*(r1(j, k) + r2(j, k))/dx
               tc(j, 2*ioff) = 0.5_dp*(r2(j, k) - r1(j, k))/dy
            end do
         end do

         collapsed = sp%m + 2*nunc > sp%mmax
         if (collapsed) then
            call tddft_rpa_collapse(sp, uc(:, win%kept_index(1:win%nact)), vc(:, win%kept_index(1:win%nact)))
         end if
         call tddft_orthonormalise(nov, sp%m, sp%mmax, sp%vs, 2*nunc, tc, nnew)
         if (nnew == 0 .and. nmain == 0) then
            if (.not. probed .and. sp%nprobe + sp%nrand > 0) then
               probed = .true.
               call tddft_rpa_probe(sp, uc(:, 1:nt), vc(:, 1:nt), nnew, collapsed)
               if (nnew > 0) cycle
            end if
            done = .true.
            exit
         end if
         if (nnew == 0) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: breakdown, no usable new trial vector while "// &
                            to_string(nunc)//" root(s) are unconverged (residual "// &
                            to_string(maxval(rnorm(1:nr)), "es9.2")//")")
            exit
         end if
         sp%m = sp%m + nnew
      end do

      if (op%fitted .and. have_th) call op%dfx%tbl%add_time(ST_DF_HOST, th%get_elapsed_time())
      if (done) then
         call tddft_report_window(res, win%nopen)
         res%nzero_modes = sp%nzero
         if (sp%nzero > 0) then
            call global_logger%info("trc_tddft: "//to_string(sp%nzero)//" zero mode(s) dropped (|w^2| below 1e-6 Eh^2): "// &
                                    "the open shell rotates inside a degenerate level, which is not an excitation")
         end if
         res%space = sp%m
         res%ncollapse = sp%ncollapse
         allocate (res%omega(nr), res%xamp(nocc, nvir, nr), res%yamp(nocc, nvir, nr), res%resid(nr))
         res%omega = om(1:nr)
         res%resid = rnorm(1:nr)
         do k = 1, nr
            nrm = sum(pr(:, k)*mr(:, k))
            if (.not. (nrm > 0.0_dp)) then
               call tddft_fail(res, ERROR_GENERIC, "trc_tddft: a Ritz vector has non-positive X.X - Y.Y")
               exit
            end if
            res%xamp(:, :, k) = reshape(0.5_dp*(pr(:, k) + mr(:, k))/sqrt(nrm), [nocc, nvir])
            res%yamp(:, :, k) = reshape(0.5_dp*(pr(:, k) - mr(:, k))/sqrt(nrm), [nocc, nvir])
         end do
         if (.not. res%err%has_error()) res%converged = .true.
      end if
   end subroutine tddft_rpa_iterate

   function tddft_refusal(b, ref, opts) result(reason)
      !! Why this solve cannot run, or an empty string: the options, the functional, the basis' highest angular
      !! momentum and the multipole integrals the transition dipole needs.
      type(trc_basis_t), intent(in) :: b
      type(trc_tddft_reference_t), intent(in) :: ref
      type(trc_tddft_options_t), intent(in) :: opts
      character(len=256) :: reason
      if (ref%dft) then
         reason = trc_tddft_refuse_reason(opts, ref%func, lmax=maxval(b%sh_l))
      else
         reason = trc_tddft_refuse_reason(opts, lmax=maxval(b%sh_l))
      end if
      if (len_trim(reason) == 0) reason = integrals_multipole_lmax_refusal(b)
      if (len_trim(reason) > 0) reason = "trc_tddft: "//trim(reason)
   end function tddft_refusal

   subroutine trc_tddft_solve_rks(b, pl, eri, la, ref, opts, res, xg)
      !!
      !! The lowest `opts%nroots` roots of the manifold `opts%spin` (TDA, or
      !! the RPA when `opts%tda` is false) of the closed-shell
      !! reference `ref` (module header; `trc_tddft_reference_t%set` builds it
      !! from a `trc_scf_run` result, with the functional and its grid for
      !! Kohn-Sham and without for Hartree-Fock) and, for Kohn-Sham, `xg`, the
      !! grid the SCF converged on (built, on the device). `res%err` carries a
      !! refusal, a breakdown, a NaN or a failure to converge; `res%converged`
      !! is then false and the other fields are not to be used.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_reference_t), intent(in) :: ref
      type(trc_tddft_options_t), intent(in) :: opts
      type(trc_tddft_result_t), intent(out) :: res
      type(trc_xc_grid_t), intent(in), optional :: xg
      type(trc_tddft_op_t) :: op
      character(len=256) :: reason

      res%converged = .false.
      res%nroots = opts%nroots
      res%spin = opts%spin
      reason = tddft_refusal(b, ref, opts)
      if (len_trim(reason) > 0) then
         call tddft_fail(res, ERROR_VALIDATION, trim(reason))
         return
      end if
      op%spin = opts%spin
      call op%setup(b, la, ref, res%err, xg)
      if (res%err%has_error()) then
         res%converged = .false.
         call op%release()
         return
      end if
      call tddft_solve_core(b, pl, eri, la, op, opts, res, xg)
   end subroutine trc_tddft_solve_rks

   subroutine trc_tddft_solve_rks_fitted(b, pl, la, ref, opts, res, dfjk, xg)
      !!
      !! `trc_tddft_solve_rks` over a density-fitted (--df) reference: the matvec's two-electron products are the
      !! fitted ones, from `dfjk`, the object the SCF ran with (module header, THE FITTED ROUTE), and no four-centre
      !! engine is involved. `dfjk` is unchanged on return (its packed B lent to the operator meanwhile).
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_reference_t), intent(in) :: ref
      type(trc_tddft_options_t), intent(in) :: opts
      type(trc_tddft_result_t), intent(out) :: res
      type(df_jk_t), intent(inout) :: dfjk
      type(trc_xc_grid_t), intent(in), optional :: xg
      type(trc_tddft_op_t) :: op
      type(trc_eri_t) :: eri
      !! Never built: the fitted operator does not read it.
      character(len=256) :: reason

      res%converged = .false.
      res%nroots = opts%nroots
      res%spin = opts%spin
      reason = tddft_refusal(b, ref, opts)
      if (len_trim(reason) > 0) then
         call tddft_fail(res, ERROR_VALIDATION, trim(reason))
         return
      end if
      op%nvec_max = tddft_max_block(opts, ref%nocc*(size(ref%cmo, 2) - ref%nocc))
      if (pass_cap > 0) op%nvec_max = min(op%nvec_max, pass_cap)
      op%rpa = .not. opts%tda
      op%spin = opts%spin
      call op%setup(b, la, ref, res%err, xg, dfjk)
      if (res%err%has_error()) then
         res%converged = .false.
         call op%release()
         call op%restore_fit(dfjk)
         return
      end if
      call tddft_solve_core(b, pl, eri, la, op, opts, res, xg)
      if (allocated(op%dfx%tbl%names)) then
         allocate (res%step_names(size(op%dfx%tbl%names)), res%step_t(size(op%dfx%tbl%t)))
         res%step_names = op%dfx%tbl%names
         res%step_t = op%dfx%tbl%t
      end if
      call op%restore_fit(dfjk)
   end subroutine trc_tddft_solve_rks_fitted

   subroutine tddft_solve_core(b, pl, eri, la, op, opts, res, xg)
      !! The block Davidson iteration of the module header over the operator `op`, set up and ready, which this
      !! releases on every path out; fills `res`.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      class(trc_tddft_op_t), intent(inout) :: op
      type(trc_tddft_options_t), intent(in) :: opts
      type(trc_tddft_result_t), intent(inout) :: res
      type(trc_xc_grid_t), intent(in), optional :: xg

      real(dp), allocatable :: hsub(:, :), csub(:, :), wsub(:)
      real(dp), allocatable :: xr(:, :), axr(:, :), tc(:, :), rnorm(:), dgn(:), dsort(:)
      type(tddft_space_t) :: sp
      real(dp) :: den
      integer :: nov, nvir, nr, nt, nnew, nunc, nmain, nocc, i, a, j, k, ioff, nkc
      type(tddft_window_t) :: win
      integer :: xiter
      integer(default_int) :: linfo
      character(len=1024) :: logline
      logical :: done, probed, have_th
      real(dp) :: buffer_threshold
      type(timer_type) :: th

      op%density_screen = opts%density_screen
      if (.not. opts%density_screen .and. .not. op%fitted) call global_logger%warning(SCREEN_OFF_MSG)

      nocc = op%nocc
      nvir = op%nvir
      nov = nocc*nvir
      nr = opts%nroots
      if (nr > nov) then
         call tddft_fail(res, ERROR_VALIDATION, "trc_tddft: nroots = "//to_string(nr)// &
                         " exceeds the "//to_string(nov)//" occupied-virtual pairs")
         call op%release()
         return
      end if
      call tddft_subspace_sizes(opts, nov, nt, sp%mmax, sp%nguess, sp%nkcap)
      buffer_threshold = max(BUFFER_TOL, 100.0_dp*opts%conv_tol)
      sp%nt = nt
      sp%signed = op%signed

      allocate (sp%vs(nov, sp%mmax), sp%avs(nov, sp%mmax), hsub(sp%mmax, sp%mmax), csub(sp%mmax, sp%mmax), wsub(sp%mmax))
      ! Room for every Ritz vector of the subspace once the probe has run (see
      ! `tddft_window`); until then only the lowest nt are formed.
      allocate (xr(nov, sp%mmax), axr(nov, sp%mmax), tc(nov, sp%mmax), rnorm(sp%mmax))
      allocate (win%act(sp%mmax), win%kept_index(sp%mmax))
      allocate (dgn(nov), dsort(nov))
      allocate (sp%ord(nov))
      if (.not. opts%tda) allocate (sp%ams(nov, sp%mmax))

      ! Diagonal (e_a - e_i) in the flat (i fastest) ordering of the amplitudes;
      ! the guesses are its lowest entries.
      do a = 1, nvir
         do i = 1, nocc
            dgn(i + (a - 1)*nocc) = op%de(i, a)
         end do
      end do
      ! sort_index sorts its array in place; the preconditioner needs dgn as is.
      dsort = dgn
      call sort_index(dsort, sp%ord)
      ! Do not cut a cluster of (near-)degenerate differences in two: the
      ! partner left out is a direction the solve may never generate.
      do while (sp%nguess < min(nov, sp%mmax))
         if (dsort(sp%nguess + 1) - dsort(sp%nguess) >= TIE_TOL) exit
         sp%nguess = sp%nguess + 1
      end do
      ! The probe must fit beside the Ritz vectors it may collapse onto.
      sp%nprobe = max(min(sp%nguess, nov - sp%nguess, sp%mmax - merge(1, 2, opts%tda)*nt), 0)
      ! Two random vectors where there is room beside the unit probe and the
      ! Ritz vectors a collapse keeps, and anything is left outside the space.
      sp%nrand = max(min(NRAND_PROBE, nov - sp%nguess - sp%nprobe, sp%mmax - merge(1, 2, opts%tda)*sp%nkcap - sp%nprobe), 0)
      sp%dgn = dgn
      allocate (sp%tp(nov, max(sp%nprobe + sp%nrand, 1)))
      probed = .false.
      sp%vs(:, 1:sp%nguess) = 0.0_dp
      do j = 1, sp%nguess
         sp%vs(sp%ord(j), j) = 1.0_dp
      end do
      sp%m = sp%nguess
      nnew = sp%nguess
      res%iterations = 0
      res%nmatvec = 0
      res%max_pass = 0
      done = .false.
      xiter = 0
      win%nopen = 0
      have_th = .false.

      if (.not. opts%tda) then
         call tddft_rpa_iterate(b, eri, la, op, xg, opts, sp, res)
         if (res%converged) then
            allocate (res%tdip(3, nr), res%osc(nr))
            call op%transition_dipoles(b, pl, la, nr, res%xamp + res%yamp, res%tdip)
            do k = 1, nr
               res%osc(k) = OSC_PREFACTOR*res%omega(k)*sum(res%tdip(:, k)**2)
            end do
         end if
         res%nscreened_apply = op%napply_screened
      if (op%fitted) then
         res%apply_budget = op%nvec_max
         res%max_apply_vec = op%dfx%max_nvec
         res%max_apply_grp = op%dfx%max_ngrp
      end if
         call op%release()
         deallocate (sp%vs, sp%avs, sp%ams, hsub, csub, wsub, xr, axr, tc, rnorm, win%act, win%kept_index, dgn, dsort, &
                    sp%tp, sp%ord, sp%dgn)
         return
      end if

      do
         ! A on the vectors added since the last pass: one integral pass.
         if (nnew > 0) then
            if (op%fitted .and. have_th) call op%dfx%tbl%add_time(ST_DF_HOST, th%get_elapsed_time())
            call op%apply(b, eri, la, nnew, sp%vs(:, sp%m - nnew + 1:sp%m), sp%avs(:, sp%m - nnew + 1:sp%m), xg)
            call th%start()
            have_th = .true.
            res%nmatvec = res%nmatvec + nnew
            res%max_pass = max(res%max_pass, nnew)
            if (.not. all(ieee_is_finite(sp%avs(:, sp%m - nnew + 1:sp%m)))) then
               call tddft_fail(res, ERROR_GENERIC, "trc_tddft: the matvec returned NaN or Inf")
               exit
            end if
         end if
         res%iterations = res%iterations + 1

         ! Subspace problem.
         call pic_gemm(sp%vs(:, 1:sp%m), sp%avs(:, 1:sp%m), hsub(1:sp%m, 1:sp%m), "T", "N", 1.0_dp, 0.0_dp)
         do j = 1, sp%m
            do k = 1, j - 1
               hsub(k, j) = 0.5_dp*(hsub(k, j) + hsub(j, k))
            end do
         end do
         csub(1:sp%m, 1:sp%m) = hsub(1:sp%m, 1:sp%m)
         call pic_syev(csub(1:sp%m, 1:sp%m), wsub(1:sp%m), "V", "U", linfo)
         if (linfo /= 0 .or. .not. all(ieee_is_finite(wsub(1:sp%m)))) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: the subspace eigenproblem broke down (NaN or " &
                            //"LAPACK failure)")
            exit
         end if

         ! Ritz vectors, A times them, and the residuals of the lowest nt, or of
         ! all of them once the probe has run (`tddft_window` picks which count).
         nkc = merge(sp%m, nt, probed)
         call pic_gemm(sp%vs(:, 1:sp%m), csub(1:sp%m, 1:nkc), xr(:, 1:nkc), "N", "N", 1.0_dp, 0.0_dp)
         call pic_gemm(sp%avs(:, 1:sp%m), csub(1:sp%m, 1:nkc), axr(:, 1:nkc), "N", "N", 1.0_dp, 0.0_dp)
         do k = 1, nkc
            tc(:, k) = axr(:, k) - wsub(k)*xr(:, k)
            rnorm(k) = sqrt(sum(tc(:, k)**2))
         end do
         if (all(ieee_is_finite(rnorm(1:nkc)))) then
            if (probed) xiter = xiter + 1
            call tddft_window(sp, nr, wsub, rnorm, nkc, probed .and. xiter <= opts%missed_root_iterations, buffer_threshold, win)
         else
            win%act(1:nkc) = .true.
            win%nact = nt
            win%kept_index(1:nt) = [(k, k=1, nt)]
            win%nopen = 0
         end if
         nunc = 0
         nmain = 0
         do k = 1, nkc
            if (.not. win%act(k)) cycle
            if (.not. (rnorm(k) < merge(opts%conv_tol, buffer_threshold, k <= nr))) then
               nunc = nunc + 1
               if (k <= nr) nmain = nmain + 1
            end if
         end do
         if (opts%verbose) then
            write (logline, "(a,i0,a,i0,a,i0,a,es9.2,a,f14.8)") "   tddft it ", res%iterations, ": space ", sp%m, &
               ", unconverged ", nunc, ", max resid ", maxval(rnorm(1:nr)), ", w1 ", wsub(1)
            call global_logger%info(trim(logline))
         end if
         if (.not. all(ieee_is_finite(rnorm(1:nkc)))) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: a residual is NaN or Inf")
            exit
         end if
         if (nunc == 0) then
            ! One probe before accepting: unit vectors of the next-lowest
            ! differences, none of which the guesses held, and random vectors.
            ! A root whose character the guesses (and so the corrections, which
            ! stay in their span) never reached enters the subspace through
            ! it; its Ritz pair then starts above the window, so from here on
            ! `tddft_window` iterates it until it is inside or provably above.
            ! One more matvec pass at least.
            if (.not. probed .and. sp%nprobe + sp%nrand > 0) then
               probed = .true.
               call tddft_probe(sp, xr(:, 1:nt), axr(:, 1:nt), nnew)
               if (nnew > 0) cycle
            end if
            done = .true.
            exit
         end if
         if (res%iterations >= opts%max_iteration) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: not converged in "//to_string(opts%max_iteration)// &
                            " iterations, residual "//to_string(maxval(rnorm(1:nr)), "es9.2")//" (conv_tol "// &
                            to_string(opts%conv_tol, "es9.2")//")")
            exit
         end if

         ! Preconditioned corrections of the unconverged roots, packed first.
         ioff = 0
         do k = 1, nkc
            if (.not. win%act(k)) cycle
            if (rnorm(k) < merge(opts%conv_tol, buffer_threshold, k <= nr)) cycle
            ioff = ioff + 1
            do j = 1, nov
               den = dgn(j) - wsub(k)
               if (abs(den) < PRECOND_FLOOR) den = sign(PRECOND_FLOOR, den)
               tc(j, ioff) = -(axr(j, k) - wsub(k)*xr(j, k))/den
            end do
         end do

         ! Collapse onto the current Ritz vectors when there is no room.
         if (sp%m + nunc > sp%mmax) then
            sp%vs(:, 1:win%nact) = xr(:, win%kept_index(1:win%nact))
            sp%avs(:, 1:win%nact) = axr(:, win%kept_index(1:win%nact))
            sp%m = win%nact
            sp%ncollapse = sp%ncollapse + 1
         end if
         call tddft_orthonormalise(nov, sp%m, sp%mmax, sp%vs, nunc, tc, nnew)
         if (nnew == 0 .and. nmain == 0) then
            ! Only buffer vectors were still unconverged and their corrections
            ! lie inside the space: nothing more to learn from them. The probe
            ! still runs once, as on the ordinary converged path.
            if (.not. probed .and. sp%nprobe + sp%nrand > 0) then
               probed = .true.
               call tddft_probe(sp, xr(:, 1:nt), axr(:, 1:nt), nnew)
               if (nnew > 0) cycle
            end if
            done = .true.
            exit
         end if
         if (nnew == 0) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: breakdown, no usable new trial vector while "// &
                            to_string(nunc)//" root(s) are unconverged (residual "// &
                            to_string(maxval(rnorm(1:nr)), "es9.2")//")")
            exit
         end if
         sp%m = sp%m + nnew
      end do

      if (op%fitted .and. have_th) call op%dfx%tbl%add_time(ST_DF_HOST, th%get_elapsed_time())
      if (done) then
         call tddft_report_window(res, win%nopen)
         if (wsub(1) <= 0.0_dp .and. op%spin == TDDFT_SPIN_TRIPLET) then
            call tddft_fail(res, ERROR_GENERIC, tddft_triplet_unstable("its lowest triplet root is "// &
                                                                       to_string(wsub(1), "es10.2")//" Eh"))
         else if (wsub(1) <= 0.0_dp .and. op%spin == TDDFT_SPIN_UNRESTRICTED) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: the unrestricted reference is unstable: its lowest root is "// &
                            to_string(wsub(1), "es10.2")//" Eh, so a lower unrestricted solution exists; converge that one")
         else if (wsub(1) <= 0.0_dp .and. .not. op%signed) then
            call tddft_fail(res, ERROR_GENERIC, "trc_tddft: a non-positive excitation energy ("// &
                            to_string(wsub(1), "es10.2")//" Eh): the reference may be unstable (or a triplet-like " &
                            //"instability)")
         else
            res%space = sp%m
            res%ncollapse = sp%ncollapse
            allocate (res%omega(nr), res%xamp(nocc, nvir, nr), res%yamp(nocc, nvir, nr), res%tdip(3, nr), &
                      res%osc(nr), res%resid(nr))
            res%yamp = 0.0_dp
            res%omega = wsub(1:nr)
            res%resid = rnorm(1:nr)
            do k = 1, nr
               xr(:, k) = xr(:, k)/sqrt(sum(xr(:, k)**2))
               res%xamp(:, :, k) = reshape(xr(:, k), [nocc, nvir])
            end do
            call op%transition_dipoles(b, pl, la, nr, res%xamp, res%tdip)
            do k = 1, nr
               res%osc(k) = OSC_PREFACTOR*res%omega(k)*sum(res%tdip(:, k)**2)
            end do
            res%converged = .true.
         end if
      end if
      res%nscreened_apply = op%napply_screened
      if (op%fitted) then
         res%apply_budget = op%nvec_max
         res%max_apply_vec = op%dfx%max_nvec
         res%max_apply_grp = op%dfx%max_ngrp
      end if
      call op%release()
      deallocate (sp%vs, sp%avs, hsub, csub, wsub, xr, axr, tc, rnorm, win%act, win%kept_index, dgn, dsort, &
                 sp%tp, sp%ord, sp%dgn)
   end subroutine tddft_solve_core

end module trc_tddft
