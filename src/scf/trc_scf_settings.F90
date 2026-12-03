module trc_scf_settings
   !!
   !! trc_scf_options_t (the public knobs), trc_scf_result_t (what a run hands
   !! back) and scf_settings_t (those knobs turned into what the loop actually
   !! reads: a functional, a spin count, damping/DIIS thresholds, env overrides).
   !! `resolve` runs once, on the host, before anything is allocated or put on
   !! the device, and is the only place the run's rejections live (unknown or
   !! incomplete functional, --df's own restrictions) -- every other setup
   !! failure comes later, once real device state exists to release
   !! (trc_scf_context).
   !!
   !! WHY A SHARED SPIN RULE. `trc_run_scf`/`trc_load_scf` (trc_capi.F90) need
   !! nspin before trc_scf_run is even reachable -- to size the guess density and
   !! to validate a density handed in from outside -- so they used to carry their
   !! own copy of the nalpha/nbeta -> nspin rule, missing the `frac_occ` case
   !! this module's rule already resolves. `scf_settings_spin_rule` is that rule, pulled
   !! out so there is exactly one place it can drift from this module's own use
   !! of it.
   !!
   use pic_types, only: dp
   use pic_mpi_lib, only: comm_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name
   use trc_xc, only: XC_RHO_TOL
   use trc_pcm, only: pcm_model_from_name, PCM_MODEL_NONE, PCM_DEFAULT_LEBEDEV
   use trc_pcm_radii, only: PCM_DEFAULT_RADII_SCALE
   use trc_decontract, only: trc_decontract_options_t
   implicit none
   integer, parameter :: ROTATION_SIZE = 9
   !! A 3x3 rotation stored in column order (see the rotation components below).
   integer, parameter :: HIST_MODE_PLAIN = 0, HIST_MODE_CDIIS = 1, HIST_MODE_ADIIS = 2, HIST_MODE_GDM_HANDOVER = 3, &
                         HIST_MODE_GDM = 4, HIST_MODE_SOSCF = 5
   !! What stepped the orbitals on an iteration of `trc_scf_result_t%hist_mode`: the plain (damped) diagonalisation,
   !! CDIIS, ADIIS, the diagonalisation GDM hands over from, a GDM step, a second-order (`--soscf`) step.
   integer, parameter :: HIST_FLAG_INCREMENTAL = 1, HIST_FLAG_SHIFTED = 2, HIST_FLAG_MOM = 4
   !! Bits of `hist_flags`: the Fock build was an increment, F carried the level shift, MOM followed the density.
   private

   public :: trc_scf_options_t, trc_scf_guess_t, trc_scf_result_t, trc_scf_timings_t, scf_settings_t, scf_settings_spin_rule
   public :: scf_energies_t, scf_settings_eri_thresh_env, ROTATION_SIZE
   public :: scf_settings_homo_lumo_gap, scf_settings_is_aufbau, scf_settings_count_off_aufbau, AUFBAU_TOL
   public :: scf_settings_fock_densities
   ! incr_env/incr_reset_env/incr_real_env stay
   ! private: nothing outside this module uses them.
   public :: DEFAULT_NLC_GRID_LEVEL
   public :: DEFAULT_SOSCF_START
   public :: HIST_MODE_PLAIN, HIST_MODE_CDIIS, HIST_MODE_ADIIS, HIST_MODE_GDM_HANDOVER, HIST_MODE_GDM, HIST_MODE_SOSCF
   public :: HIST_FLAG_INCREMENTAL, HIST_FLAG_SHIFTED, HIST_FLAG_MOM
   public :: DEFAULT_GDM_START, DEFAULT_GDM_MAX_ROTATION, DEFAULT_GDM_SLACK

   real(dp), parameter :: DEFAULT_SOSCF_START = 1.0e-2_dp
   !! `trc_scf_options_t%soscf_start`'s own backend default, read here by
   !! `resolve` and by `trc_capi.F90`'s `trc_set_soscf` so the sentinel (0)
   !! means the same number everywhere it is spelled.
   real(dp), parameter :: DEFAULT_GDM_START = 1.0e-1_dp
   !! `trc_scf_options_t%gdm_start`'s backend default (sentinel 0): the
   !! commutator norm below which DIIS hands over to geometric direct
   !! minimisation. The stalls GDM is for sit at 1e-2..1e-1, the same scale
   !! as `MOM_START` in trc_scf_driver; a poor guess has a far larger one.
   real(dp), parameter :: DEFAULT_GDM_MAX_ROTATION = 0.2_dp
   !! `trc_scf_options_t%gdm_max_rotation`'s default (sentinel 0), radians:
   !! the largest element of the orbital rotation (kappa) of one GDM step. The
   !! value `trc_scf_soscf` uses for its own `MAX_ROTATION`.
   real(dp), parameter :: DEFAULT_GDM_SLACK = 1.0e-10_dp
   !! `trc_scf_options_t%gdm_slack`'s default (sentinel 0), Eh: the energy
   !! increase a GDM trial may show and still be accepted. It is the default
   !! `conv_energy`: a rise below the convergence threshold cannot matter.
   !! With full Fock builds it is the whole rule; a comparison that involves an
   !! incremental build gets a wider bound, 1e-8, instead
   !! (`trc_scf_gdm_step`'s header has the reasoning).
   real(dp), parameter :: AUFBAU_TOL = 1.0e-6_dp
   !! How far below an occupied level a virtual one may lie and the occupation
   !! still count as aufbau, Eh. Degenerate orbitals (an open-shell pi pair)
   !! split by round-off can be filled in either order, and the error of an
   !! orbital energy is second order in the commutator, so far below this at
   !! any convergence threshold in use; a swapped state lies a real excitation
   !! (0.1 Eh or more) away. A plain DIIS run fills by aufbau and can never
   !! fail the test: only a mom, gdm or SOSCF end point can. A converged
   !! Kohn-Sham ground state that is itself not aufbau (the 4s/3d kind) is
   !! refused by the post-SCF methods too, which is intended: their
   !! denominators assume the ordering.

   integer, parameter :: DEFAULT_NLC_GRID_LEVEL = 1
   !! VV10's own default grid level, coarser than the semilocal grid's
   !! own default (`trc_dft_grid`'s `DEFAULT_GRID_LEVEL = 3`) by
   !! convention (SG-1-like): VV10's double sum over grid points costs
   !! the square of this grid's size. Both `trc_scf_options_t%nlc_grid_level`
   !! below and `trc_scf_grad%trc_scf_gradient`'s own fallback (its
   !! `nlc_grid_level` argument absent) read this SAME constant, so the
   !! two cannot drift apart the way an SCF energy on one grid and its
   !! own gradient on another once did (feat/grad-vv10's own fix, see
   !! check_vv10_grad_fixedd_fd.F90).

   type :: trc_scf_options_t
      character(len=16) :: functional = ""   !! empty is Hartree-Fock
      character(len=8) :: guess = "gwh"
      !! Starting orbitals when no density is given: "gwh" (Wolfsberg-Helmholz
      !! over the overlap and the core Hamiltonian, the default) or "core".
      !! The core guess is hopeless past a few atoms -- cholesterol starts
      !! 660 hartree high and never recovers -- and GWH costs nothing.
      logical :: unrestricted = .false.      !! forced; an open shell is unrestricted regardless
      real(dp) :: conv_energy = 1.0e-10_dp
      real(dp) :: conv_density = 1.0e-7_dp   !! RMS change per element, printed; no longer gates
      real(dp) :: conv_diis = 1.0e-5_dp
      !! Frobenius norm of the orthogonalised commutator X^T (FDS - SDF) X, the DIIS
      !! error, below which the SCF is converged once the energy change is too. The
      !! density change used to gate and on cholesterol/PBE sat at the quadrature and
      !! screening noise floor: energy converged by iteration 40, then 37 more
      !! iterations waiting on an RMS change wandering between 1e-7 and 1e-6. PySCF
      !! stops on the gradient norm at sqrt(conv_tol) for the same reason.
      logical :: frac_occ = .false.
      !! FRACTIONAL OCCUPATIONS, for the free-atom runs behind the SAD guess. Each
      !! iteration fills a spin channel by aufbau, the degenerate frontier sharing
      !! what is left evenly, so the atom comes out spherical. Restricted fills
      !! `nelec_frac` electrons two per orbital; unrestricted fills `nalpha` and
      !! `nbeta` one per orbital in their own channels (carbon: two alpha thirds in
      !! each p, no beta p). `nalpha`/`nbeta` are ignored for the count only in the
      !! restricted case.
      real(dp) :: nelec_frac = 0.0_dp
      integer :: max_iteration = 100
      integer :: batch_res = 1
      !! Shell-pair batch resolution: buckets per decade of Schwarz bound
      !! when the pairs are binned. 1 is decades, which is what this always
      !! did; higher values make the pre-launch screen finer, at more and
      !! smaller batches. Settable through trc_set_batching.
      type(trc_decontract_options_t) :: decontract = trc_decontract_options_t()
      !! How the four-centre engine splits the basis into its working basis
      !! (trc_decontract). The integrals are exact in any working basis; the
      !! policy sets the cost and, at the screening threshold, what is
      !! dropped (trc_decontract's DECON_SHELL_COST_DEFAULT says how much).
      !! Gradients, the response solves and the RI-MP2 gradient build their
      !! own engines with it too. TRC_DECON_CUTOFF, TRC_DECON_DIFFUSE,
      !! TRC_DECON_SHELL_COST and TRC_DECON_SCREEN_WHOLE override it; with
      !! more than one rank, rank 0's environment decides.
      logical :: incremental = .true.
      !! Rebuild the two-electron matrix from the DENSITY DIFFERENCE, accumulating
      !! onto the last one. G is linear in D, so this is exact but for the
      !! screening, and the screening is the point: the difference shrinks as the
      !! SCF converges while D does not. trc_scf_incremental decides which builds
      !! are increments and carries the error argument; in short, the first build
      !! is full, every later one is an increment, and convergence is declared only
      !! on a full build, so the reported energy and density are a full build's.
      !! The exchange-correlation potential and the continuum are rebuilt in full
      !! from the density every iteration either way. Off for SAD's free atoms and
      !! under `df` (a full build every iteration, nothing to screen);
      !! TRC_INCREMENTAL=0 or 1 overrides it without a rebuild.
      !!
      !! Measured (V100, RHF cc-pVTZ, `eri_thresh` 3.16e-11, `conv_energy` 1e-8),
      !! full builds / these defaults: gly10 14 / 14 iterations, 69.9 / 45.4 s;
      !! gly20 14 / 14, 216.6 / 139.9 s; water20 12 / 12, 22.3 / 13.6 s; final
      !! energies within 2e-12 Eh. The defaults before this schedule (screen 1e-4
      !! tighter, from |FDS - SDF| < 1e-2, a full build every 20) took 69.8 s on
      !! gly10: the first increment came at iteration 9 and cost more than a full
      !! build. `incr_reset` and the three below are that schedule's knobs, each
      !! with an environment hook (TRC_INCR_RESET, TRC_INCR_THRESH_SCALE,
      !! TRC_INCR_EARLY_SCALE, TRC_INCR_EARLY_UNTIL, TRC_INCR_START).
      real(dp) :: incr_predict = 1.0_dp
      !! The build after one whose commutator, times its ratio to the one
      !! before, falls below `incr_predict * conv_diis` is full: the
      !! iteration predicted to converge (trc_scf_incremental, rule 2). 0
      !! turns the prediction off, so convergence is first met on an
      !! increment and retaken on the next, full, build (rule 1);
      !! TRC_INCR_PREDICT overrides it.
      logical :: incremental_requested = .false.
      !! The caller set `incremental` on itself (trc_set_incremental(1),
      !! TRC_INCREMENTAL=1) rather than leaving the default. Read only to
      !! decide how loudly `df` turning increments off is reported: a warning
      !! when they were asked for, an info line when they were the default.
      integer :: incr_reset = 30
      !! At most this many increments in a row before a full build (0: no
      !! limit). A loose cap only: the stall rule rebuilds as soon as the
      !! accumulated error shows (trc_scf_incremental, rule 3), and none of the
      !! measured runs reached 30 increments without one.
      real(dp) :: incr_thresh_scale = 1.0_dp
      !! Multiplies `eri_thresh` for an increment once |FDS - SDF| is below
      !! `incr_early_until`: the full build's own screen. It was 1e-4, chosen on
      !! a 450-atom water cluster in 6-31G where the energy bounced by 1e-4 to
      !! 1e-6 Eh at 1 -- before the Schwarz bounds were fixed (they were 4 pi too
      !! small). Re-measured on w172/6-31G (516 atoms, 2236 functions, 1e-12) at
      !! 1: 12 iterations as with full builds, the energy within 6e-11 Eh, no
      !! bounce. A tighter screen only costs time (gly10 cc-pVTZ, increments from
      !! iteration 2, before the exchange-only density screen: 57.0 s at 1,
      !! 72.5 s at 1e-2, 86.6 s at 1e-4, the same 14 iterations).
      real(dp) :: incr_early_scale = 100.0_dp
      !! Multiplies `eri_thresh` for an increment while the previous
      !! |FDS - SDF| is at least `incr_early_until`; leaving that phase takes a
      !! full build, which discards what the loose increments left in G. At 100
      !! the increments' accumulated error holds the commutator at 2e-5 (water20)
      !! to 5e-5 (gly10, gly20) when they run to convergence, so above 1e-2 it is
      !! invisible: the iterates match full builds to three digits in
      !! |FDS - SDF|. At 1000 that floor reaches ~5e-4 and gly20 took 16 iterations
      !! instead of 14.
      real(dp) :: incr_early_until = 1.0e-2_dp
      !! The commutator norm that ends the loose phase (above). 1e-3 kept gly20
      !! loose too long (the switch rebuild moved the commutator 10%, one more
      !! iteration); 1e-2 matched the full-build iteration counts everywhere.
      real(dp) :: incr_start = huge(1.0_dp)
      !! Do not increment until the previous commutator norm is below this; the
      !! default increments from iteration 2. The old 1e-2 held the increments
      !! back to iterations 7 to 9, so the first five builds were all full.
      integer :: ndiis = 10
      integer :: ndamp = -1                  !! damped steps before DIIS, at least
      !! The damped start, -1 meaning "by spin": a closed shell goes to DIIS from
      !! the first iteration (damping took cholesterol from 29 iterations to 51 and
      !! water from 10 to 19), while an open shell keeps four damped steps and a 0.5
      !! start, since UHF on OH from GWH oscillates for a hundred iterations without
      !! them. Any value >= 0 here, or a finite `diis_start`, is taken as given.
      real(dp) :: diis_start = -1.0_dp     !! commutator norm below which DIIS may start; -1 by spin
      !! DIIS also waits until the largest commutator element is below this;
      !! extrapolating from a wild guess wanders, damping does not.
      real(dp) :: damp = 0.3_dp              !! weight of the new density while damping
      logical :: adiis = .false.
      !! ADIIS (Hu & Yang, JCP 132, 054109) while damping has ended but the
      !! commutator is still too large for CDIIS (see `diis_start`): minimise an
      !! energy functional over the convex hull of the Fock/density history instead
      !! of the level-shifted Roothaan step. Off by default: `ndamp`/`level_shift`
      !! already reach the CDIIS window in the same iteration count on the existing
      !! suite. It earns its keep on hard cases (stretched bonds, small gaps,
      !! charged open shells); see the robustness test set.
      logical :: soscf = .false.
      !! Second-order SCF (`--soscf`): once Pulay DIIS brings the commutator
      !! below `soscf_start`, hand over to a trust-region Newton step on the
      !! orbital rotations (`trc_scf_soscf`), ported from metalquicha's
      !! `mqc_czt_soscf`. Opt in, because each Newton step costs a Krylov
      !! subspace of extra Fock builds (one per Hessian-vector product) on
      !! top of one more to try each backtracked step -- cheaper in
      !! iterations, not always cheaper in wall time. Restricted
      !! Hartree-Fock only, like the backend it was ported from: refused
      !! with an open shell, a functional, `--pcm` or `--df` (`resolve`,
      !! below), never run silently as plain DIIS.
      real(dp) :: soscf_start = 0.0_dp
      !! The commutator at which DIIS hands over to Newton; 0 means the
      !! backend's own default (1e-2, metalquicha's `DEFAULT_SOSCF_START`,
      !! the same scale as `ACCEL_SWITCH` there).
      logical :: gdm = .false.
      !! Geometric direct minimisation (Van Voorhis and Head-Gordon, Mol. Phys.
      !! 100, 1713 (2002)) as a step mode of the SCF loop (`trc_scf_gdm_step`):
      !! once the commutator is below `gdm_start`, and from then on, each
      !! iteration rotates the orbitals along a quasi-Newton (L-BFGS) direction
      !! in the occupied-virtual space instead of extrapolating and
      !! diagonalising, and a step is kept only if the energy went down. For
      !! the cases where every DIIS variant hovers on a shoulder. DIIS, ADIIS,
      !! damping and the level shift are off while it runs. MOM is not
      !! dropped at the handover: if it has latched, the handover
      !! diagonalisation occupies by maximum overlap. A state MOM holds off the
      !! aufbau occupation is a saddle point, which a minimiser leaves for the
      !! ground state (measured), so then GDM DECLINES and the run continues as
      !! `mom` (`trc_scf_result_t%gdm_declined`); if MOM merely latched on the
      !! aufbau occupation GDM goes on. A GDM run that ends on a non-aufbau
      !! state warns (`gdm_off_aufbau`). Refused together
      !! with `frac_occ` and `soscf` (`resolve`). Everything else (DFT, PCM,
      !! `df`, incremental Fock builds, unrestricted, several ranks) works as
      !! with DIIS: the step never builds a Fock matrix itself.
      real(dp) :: gdm_start = 0.0_dp
      !! The commutator norm below which DIIS hands over to GDM; 0 means
      !! `DEFAULT_GDM_START`. The handover iteration diagonalises plainly
      !! (undamped, unshifted, unextrapolated) so the density leaving it is
      !! exactly that of `cmo`; GDM steps run from the next iteration and never
      !! hand back. `huge(1.0_dp)` is GDM from iteration 2 (after the damped
      !! start of an open shell). CAUTION: GDM only rotates, so it keeps the
      !! occupation pattern of the handover diagonalisation and cannot see
      !! negative curvature. Started far from convergence (a large value, a
      !! poor guess) it can converge to a higher stationary state and report
      !! converged: water/6-31G* B3LYP from a core guess ended 0.82 Eh above
      !! the DIIS energy. The default hands over only once DIIS has settled the
      !! occupation; a run that ends non-aufbau logs a warning suggesting a
      !! smaller value.
      real(dp) :: gdm_max_rotation = 0.0_dp
      !! Largest element of the orbital rotation (kappa) of one GDM step, radians; 0 means
      !! `DEFAULT_GDM_MAX_ROTATION`. A step that overshoots is rejected and
      !! halved, so a large value only costs Fock builds; the check that
      !! exercises the rejection path sets it large on purpose.
      real(dp) :: gdm_slack = 0.0_dp
      !! The energy rise a GDM trial may show and still be accepted, hartree; 0
      !! means `DEFAULT_GDM_SLACK`. It applies whenever both energies compared
      !! come from full Fock builds; when either came from an incremental
      !! build it is widened to at least 1e-8 (the build's accumulated
      !! screening error). Negative demands a decrease of at least that
      !! much and is never widened, which is how the check of the "no
      !! downhill step" stop forces it.
      real(dp) :: level_shift = 1.0_dp
      !! Level shift on the virtual space while DIIS is off, in hartree.
      !! From a Wolfsberg-Helmholz guess cholesterol sits 20 hartree above
      !! its answer and a damped Roothaan step alone throws it 300 hartree
      !! away; raising the virtuals keeps the occupied space from collapsing.
      real(dp) :: level_shift_until = 0.0_dp
      !! Keep `level_shift` on through DIIS/ADIIS until the commutator norm
      !! falls below this; 0 (the default) drops it the iteration DIIS starts.
      !! An iteration whose commutator is below `conv_diis` is never shifted,
      !! with or without this option, so converged eigenvalues are unshifted.
      !! The shift goes onto the extrapolated Fock matrix, so the
      !! DIIS history and the commutator stay unshifted. For small-gap open
      !! shells, where CDIIS swaps occupied and virtual orbitals every few
      !! iterations and stalls with |FDS - SDF| near 1e-1.
      !! A stall guard stops it from trapping a run that would converge
      !! without it. The shift only damps the step, so with the threshold
      !! below the commutator a shifted DIIS can sit above it indefinitely
      !! (O3+ UHF/6-31G* converges in 36 iterations by default (SAD guess; 35
      !! from SADQ), and not in 100 with a threshold of 1e-3, the commutator
      !! parked at 2e-3 to 4e-3). So
      !! the shift this option keeps on is dropped for the rest of the run,
      !! and the SCF says so once, when the best commutator of the last
      !! `SHIFT_STALL_WINDOW` (10) iterations shifted through this option is
      !! not below `SHIFT_STALL_FACTOR` (0.5) times the best before them
      !! (`scf_shift_guard_t` in trc_scf_driver). Both read only the broadcast
      !! commutator and the iteration counts, so every rank drops it together.
      !! The shift of the damped start is not watched.
      logical :: mom = .false.
      !! Maximum overlap method (Gilbert, Besley & Gill, JPCA 112, 13164)
      !! while DIIS is on: occupy the orbitals that overlap most with the
      !! previous density, p_j = c_j^T S D S c_j (the sum of squared overlaps
      !! with the previous occupied space, `scf_driver_mom_weights`), instead
      !! of the lowest ones. Stops aufbau flipping the occupation of
      !! near-degenerate frontier orbitals between iterations. MOM starts, and
      !! then stays on, at the first iteration with DIIS on AND either
      !! `mom_follow_guess` (below) or a commutator norm below 0.1 (`MOM_START`
      !! in trc_scf_driver). Before that it is aufbau: DIIS is on from
      !! iteration 1 of a restricted run, and following a poor core guess
      !! there converged water to a determinant 8 Eh up. The SAD, SADQ, SAP,
      !! MINAO, GWH and core guesses are all built by terco and so wait for
      !! that gate. The occupied orbitals stay in columns 1:nocc of `cmo`
      !! (energy order within each block), so `eps` need not ascend across the
      !! occupied/virtual boundary; the HOMO-LUMO gap check is skipped then.
      !! Open shells, `--pcm`, `--df` and several ranks all combine with it:
      !! it only reorders the columns of the eigenvectors of rank 0 (the number of
      !! columns moved is broadcast with the other control values), and the
      !! density that follows goes through the same Fock build as before.
      !! With `--soscf`, MOM runs only until SOSCF takes over (see
      !! `trc_scf_soscf_run`).
      logical :: mom_follow_guess = .false.
      !! The starting density is one the CALLER chose, so `mom` follows its
      !! occupation from the first DIIS iteration even when it is not aufbau:
      !! a density handed in (trc_capi: TRC_GUESS_GIVEN, which includes the
      !! Hessian and Fukui restores) or a projected previous orbital set
      !! (TRC_GUESS_PROJECTED). False for every density terco builds, however
      !! it reaches `trc_scf_run` (SAD arrives as `dguess` too), so those wait
      !! for the commutator gate. Only read when `mom` is on.
      real(dp) :: lindep_thresh = 1.0e-8_dp
      !! Canonical orthogonalisation: an eigenvalue of S, normalised to a unit
      !! diagonal first (Sn = D S D, D = diag(1/sqrt(S_ii)) -- pyscf's
      !! `remove_linear_dep_`/ORCA's own convention; S itself is not
      !! unit-diagonal, every spherical d function has S_ii = 5/(4*pi)), below
      !! this is linear dependence, projected out of X rather than scaled by
      !! Sn^-1/4 (which would divide by nearly zero). Diffuse bases
      !! (def2-TZVPD, aug-cc-pVDZ) put several Sn eigenvalues below 1e-8 on
      !! anything but a single atom. 0 restores the old `error stop` when S
      !! is not numerically positive definite.
      real(dp) :: eri_thresh = 1.0e-12_dp
      logical :: df = .false.
      !! Density-fitted J and K (`--df`): ALWAYS fits both, never DF-J with
      !! 4c K. Restricted (closed-shell) reference and a Cartesian orbital
      !! basis only, for now; a range-separated functional needs the erf fit
      !! this milestone does not have. `--incremental` is refused with it --
      !! DF is a full build every iteration, and the increment buys nothing.
      !! A caller that sets this must also hand `trc_scf_run` a `dfjk`
      !! object already fitted on the same geometry (trc_capi.F90 owns one
      !! per context handle; see trc_scf_df.F90's own header on why it
      !! outlives a single run).
      integer :: grid_level = 3
      real(dp) :: grid_rotation(ROTATION_SIZE) = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
      !! Rotation of the Lebedev points of the DFT and VV10 grids
      !! (`dft_grid_options_t%angular_rotation`); the identity unless a
      !! symmetric run in a standard frame wants the grid of the user's axes.
      !! Rank 1, the 3x3 matrix in column order: ifx 2025.0 rejects an empty
      !! structure constructor of a type with a rank-2 component default
      !! (error #6595).
      integer :: nlc_grid_level = DEFAULT_NLC_GRID_LEVEL
      !! Grid level for VV10's nonlocal correlation, when the functional has
      !! it. Coarser than the semilocal grid by convention (SG-1-like): VV10
      !! is a double sum over grid points, so its cost goes as the square of
      !! this grid's size.
      integer :: grid_max_pts = 512
      real(dp) :: rho_tol = XC_RHO_TOL
      logical :: verbose = .false.
      logical :: force_cartesian = .false.
      !! Run the Cartesian AO space even when the basis says spherical
      !! (`trc_basis_t%spherical`, from a JSON basis's "gto_spherical"), for
      !! comparison against pyscf's cart=True or terco's Cartesian-only references.
      !! `trc_scf_run` does not read this: it reads `b%spherical`, already resolved
      !! by the caller (trc_capi.F90's `basis_json` applies this option to the
      !! loaded basis).
      character(len=8) :: pcm_model = ""
      !! Polarisable continuum: "" (off, the default), "cpcm" or "iefpcm"
      !! (trc_pcm). The surface, K and the nuclear potential are built once
      !! per run; each iteration solves for the charges at the current
      !! density and adds their full potential to the Fock matrix (both
      !! spins), and q.v/2 to the energy.
      real(dp) :: pcm_eps = 0.0_dp
      !! Solvent dielectric constant; required, > 1, when pcm_model is set
      !! (water is 78.3553). No solvent-name table, so nothing is assumed.
      integer :: pcm_lebedev = PCM_DEFAULT_LEBEDEV
      !! Lebedev points per atomic sphere; one of the orders with a fitted
      !! SWIG exponent (302, pyscf's default, here too)
      real(dp) :: pcm_radii_scale = PCM_DEFAULT_RADII_SCALE
      !! van der Waals radius to cavity radius (1.2, as pyscf and Q-Chem)
      real(dp), allocatable :: pcm_radii_override(:)
      !! Final, already-scaled per-atom cavity radii in bohr, trc_set_molecule's
      !! own atom order -- unallocated (the default) reads the table and
      !! pcm_radii_scale above instead. trc_set_pcm_radii's own route in;
      !! see trc_capi.F90 for why a caller would want this (matching another
      !! backend's own radii convention, rather than terco's).
   end type trc_scf_options_t

   type :: trc_scf_guess_t
      !! The two rarer guesses a caller can hand `trc_scf_run` besides a
      !! density (`dguess`), bundled as one optional argument (`guess`) so the
      !! run's argument list stays within the limit. Plain values (copies);
      !! an unallocated component is a guess not given. `dguess` beats
      !! `hamiltonian` beats `orbitals`, each beating the plain
      !! `trc_scf_options_t%guess` string.
      real(dp), allocatable :: hamiltonian(:, :)
      !! A guess HAMILTONIAN to occupy instead of hcore or the GWH matrix --
      !! how SAP gets in (see trc_sap), which cannot come through `dguess`
      !! because what it produces is a one-electron operator and not a
      !! density. Ignored if `dguess` is also given: a density the caller
      !! already has is more specific than a matrix to make one from.
      real(dp), allocatable :: orbitals(:, :, :)
      !! A PREVIOUS geometry's converged orbitals (SAME molecule/basis, so
      !! the same nao), re-orthonormalised into a guess density at THIS
      !! geometry's own overlap once `scf_context%setup` has built it
      !! (`trc_scf_context%scf_context_project_density`) -- trc_capi.F90's
      !! TRC_GUESS_PROJECTED, lowest priority of the three guess-density
      !! arguments (checked after `dguess` and `hamiltonian`, same as every
      !! other guess kind the plain `trc_scf_options_t%guess` string selects).
   end type trc_scf_guess_t

   type :: scf_energies_t
      !! What the SCF loop computes at each density, gathered so `trc_scf_run`
      !! hands it to the result in one `update` call. All zero until set.
      real(dp) :: total = 0.0_dp
      real(dp) :: one = 0.0_dp         !! Tr(D H)
      real(dp) :: two = 0.0_dp         !! Coulomb and exact exchange
      real(dp) :: xc = 0.0_dp
      real(dp) :: nelec_grid = 0.0_dp  !! what the grid integrated the density to
      real(dp) :: pcm = 0.0_dp         !! PCM dielectric energy q.v/2, included in `total`
      real(dp) :: pcm_qtotal = 0.0_dp  !! total apparent surface charge
   end type scf_energies_t

   type :: trc_scf_timings_t
      !! The SCF's own stage times, seconds, read off the loop's pic timers
      !! once the run ends (the Fock timer stops after a synchronous device
      !! kernel; the XC build syncs explicitly). `has_*` say which stages the run had; a stage it did not
      !! have stays 0 and is not reported.
      real(dp) :: wall = 0.0_dp        !! `trc_scf_run` from entry to the last iteration
      real(dp) :: setup = 0.0_dp       !! once per geometry: pairs, 1e, ERI context, linalg
      real(dp) :: fock_total = 0.0_dp  !! all Fock (two-electron) builds of the loop
      real(dp) :: fock_first = 0.0_dp  !! build 1, which carries one-off device and kernel setup
      integer :: n_fock = 0            !! Fock builds taken by the main loop
      real(dp) :: grid = 0.0_dp, xc = 0.0_dp, vv10 = 0.0_dp   !! xc excludes vv10
      real(dp) :: pcm_setup = 0.0_dp, pcm_total = 0.0_dp      !! cavity and K once; the loop's solves summed
      logical :: has_grid = .false., has_vv10 = .false., has_pcm = .false., has_df = .false.
   end type trc_scf_timings_t

   type :: trc_scf_result_t
      logical :: converged = .false.
      integer :: iterations = 0
      integer :: nspin = 1
      real(dp) :: energy = 0.0_dp      !! total
      real(dp) :: e_nuc = 0.0_dp
      real(dp) :: e_one = 0.0_dp       !! Tr(D H)
      real(dp) :: e_two = 0.0_dp       !! Coulomb and exact exchange
      real(dp) :: e_xc = 0.0_dp
      real(dp) :: nelec_grid = 0.0_dp  !! what the grid integrated the density to
      real(dp) :: e_pcm = 0.0_dp       !! PCM dielectric energy q.v/2, included in `energy`
      real(dp) :: pcm_qtotal = 0.0_dp  !! total apparent surface charge
      integer :: pcm_npoints = 0       !! surface points the cavity kept
      type(trc_scf_timings_t) :: timings
      integer :: n_increments = 0
      !! Fock builds taken from the density difference (trc_scf_incremental);
      !! the rest of `iterations` were full builds, the last one always.
      integer :: gdm_steps = 0
      !! Iterations that were GDM steps (`trc_scf_gdm_step`), counting the ones
      !! whose trial was rejected; 0 when GDM never took over.
      integer :: gdm_rejected = 0
      !! Of those, the trials rejected for not lowering the energy.
      real(dp) :: gdm_max_rise = 0.0_dp
      !! The largest rise of the energy from one ACCEPTED GDM point to the next,
      !! hartree; 0 when the energy only fell. A trial is accepted when it is at
      !! most `gdm_slack` above the accepted point, widened to 1e-8 when either
      !! energy came from an incremental Fock build (a real noise source); so
      !! this is at most the slack if no incremental build was involved and at
      !! most 1e-8 otherwise. Rank 0's: the other ranks never see an accepted point.
      real(dp) :: gdm_max_rise_full = 0.0_dp
      !! The same over the pairs of accepted points that both came from FULL
      !! Fock builds, which have no noise: at most the plain `gdm_slack`.
      real(dp) :: gdm_max_step = 0.0_dp
      !! The largest orbital-rotation element applied in any GDM trial of the
      !! run, radians; at most `gdm_max_rotation`. Rank 0's.
      integer :: gdm_off_aufbau = 0
      !! At the end of a GDM run: the virtual orbitals (over the spins) whose
      !! semicanonical energy lies more than 1e-6 Eh below the highest occupied
      !! one. Non-zero is not the aufbau state (likely an excited or saddle
      !! solution, see `gdm_start`): a warning is logged. On every rank.
      logical :: gdm_declined = .false.
      !! GDM was on but gave way at the handover because `mom` held a non-aufbau
      !! occupation (a saddle point a minimiser would leave); the run went on as
      !! a `mom` run and `gdm_steps` is 0.
      logical :: shift_dropped = .false.
      !! The stall guard of `level_shift_until` dropped the level shift during
      !! this run (it says so once in the log); false when the option is off.
      logical :: sym_declined = .false.
      !! The symmetric run was not made: `sym%decline_lindep` and functions were
      !! dropped (`message` says so, `iterations` is 0). The caller runs in C1.
      logical :: sym_skeleton = .false.
      !! The symmetric run used the SKELETON Fock build
      !! rather than the full build with F symmetrized after it: what
      !! `trc_sym_scf_t%skeleton` asked for, or what the size rule decided
      !! (trc_sym_run's sym_run_skeleton_size_rule). False for every run without a
      !! group. It changes no reported quantity -- the two paths agree to
      !! round-off -- so it is here to be measured and tested, not to be read
      !! as a result.
      integer :: sym_atom_orbits = 0
      !! Atoms inequivalent under the group, as the size rule counted them
      !! (`sym_geom_atom_orbits`); 0 when the rule was not consulted.
      integer :: n_lindep = 0
      !! Functions dropped by canonical orthogonalisation: S eigenvalues
      !! below `opts%lindep_thresh`. 0 for every compact basis; see
      !! `lindep_thresh` for why a diffuse one is different.
      integer :: soscf_switch = 0
      !! The DIIS iteration the second-order phase (`--soscf`) took over after; 0 when it never did.
      integer :: mom_kept_max = 0
      !! The most orbitals MOM held occupied above the aufbau set on any iteration (0 without `mom`).
      integer :: n_history = 0
      !! Rows of the iteration history below (the SCF's table, one row per iteration it printed, the
      !! second-order phase's included); 0 for a result loaded from a file.
      real(dp), allocatable :: hist_energy(:)       !! (n_history) total energy at the iteration
      real(dp), allocatable :: hist_delta_e(:)
      !! (n_history) energy minus the previous iteration's; the first row's is the first energy (the loop starts from 0)
      real(dp), allocatable :: hist_rms_d(:)
      !! (n_history) the table's RMS(D), sqrt(sum dD^2)/nao summed over both spins for UHF; -1 for a second-order step
      real(dp), allocatable :: hist_commutator(:)
      !! (n_history) sqrt(sum errv^2), errv = X^T (FDS - SDF) X summed over both spins for UHF: the DIIS error
      !! `conv_diis` gates (`scf_fock_commutator_error`), not the AO-basis norm of FDS - SDF
      integer, allocatable :: hist_mode(:)          !! (n_history) HIST_MODE_* above
      integer, allocatable :: hist_flags(:)         !! (n_history) sum of HIST_FLAG_*: the iteration's Fock build/shift/MOM
      real(dp), allocatable :: dmat(:, :, :)   !! (nao, nao, nspin); restricted holds the total
      real(dp), allocatable :: cmo(:, :, :)    !! (nao, nao, nspin) orbitals
      real(dp), allocatable :: eps(:, :)       !! (nao, nspin) orbital energies
      integer, allocatable :: mo_irrep(:, :)   !! (nao, nspin) irrep of each orbital (trc_sym_scf); unallocated without symmetry
      real(dp), allocatable :: grid_r(:, :)    !! (3, npts) the grid used, for a same-grid comparison
      real(dp), allocatable :: grid_w(:)
      real(dp), allocatable :: grid_r_nlc(:, :)  !! VV10's own (coarser) grid, unallocated when the
      real(dp), allocatable :: grid_w_nlc(:)     !! functional has no nonlocal correlation.
      character(len=256) :: message = ""
   contains
      procedure :: update => scf_result_update
      procedure :: record => scf_result_record
   end type trc_scf_result_t

   type :: scf_settings_t
      !! Everything `trc_scf_options_t` resolves to before the loop starts:
      !! immutable once `resolve` returns `ok`. Two kinds of field --
      !! policy read straight off `opts` with a functional lookup or a
      !! by-spin default folded in, and the env-hook overrides
      !! (`incr_env` and friends) read once here rather than once per
      !! iteration asking the same question.
      type(trc_xc_functional_t) :: func
      logical :: dft = .false.
      logical :: nlc = .false.
      real(dp) :: exx = 1.0_dp
      real(dp) :: exx_lr = 0.0_dp
      real(dp) :: omega = 0.0_dp
      integer :: nspin = 1
      integer :: nocc(2) = 0
      real(dp) :: occ = 2.0_dp
      integer :: ndamp = 0
      real(dp) :: diis_start = huge(1.0_dp)
      logical :: soscf = .false.
      real(dp) :: soscf_start = DEFAULT_SOSCF_START
      logical :: gdm = .false.
      real(dp) :: gdm_start = DEFAULT_GDM_START
      real(dp) :: gdm_max_rotation = DEFAULT_GDM_MAX_ROTATION
      real(dp) :: gdm_slack = DEFAULT_GDM_SLACK
      !! `opts%gdm_slack` with its sentinel (0) resolved (`gdm`, `gdm_start` and
      !! `gdm_max_rotation` above are resolved the same way).
      real(dp) :: conv_energy = 0.0_dp
      real(dp) :: conv_diis = 0.0_dp
      integer :: max_iteration = 0
      !! `opts%conv_energy`/`%conv_diis`/`%max_iteration`, resolved through
      !! so `trc_scf_soscf%trc_scf_soscf_run` reads its convergence test and
      !! remaining-iteration budget off `scf_config` alone, the same bundle
      !! every other per-iteration step takes, rather than `scf_options` as
      !! an extra argument.
      logical :: pcm_on = .false.
      logical :: incr_on = .false.
      logical :: incr_off_df = .false.
      !! Increments were on (by default or asked for) but `df` turned them off.
      logical :: incr_df_requested = .false.
      !! ... and they had been asked for explicitly (`incremental_requested`).
      logical :: df = .false.
      logical :: talk = .false.
      logical :: root = .true.
      real(dp) :: eri_thresh_run = 0.0_dp
      real(dp) :: incr_start_run = 0.0_dp
      real(dp) :: incr_scale_run = 0.0_dp
      real(dp) :: incr_early_scale_run = 0.0_dp
      real(dp) :: incr_early_until_run = 0.0_dp
      real(dp) :: incr_predict_run = 1.0_dp
      !! `opts%incr_predict`, or TRC_INCR_PREDICT: the next build is full once the
      !! commutator it is predicted to reach is below this times `conv_diis`.
      real(dp) :: incr_endgame_run = 0.0_dp
      !! Every build is full once |FDS - SDF| < this times `conv_diis`
      !! (trc_scf_incremental's rule 4). 0: the schedule's own prediction alone
      !! (rule 2). The default is `incr_endgame_default`: ENDGAME_FACTOR when
      !! `conv_diis` is within INCR_TIGHT_RATIO of the screening threshold,
      !! else 0. TRC_INCR_ENDGAME overrides it.
      integer :: incr_reset_run = 0
      real(dp) :: rho_tol = 0.0_dp   !! the XC batch screen, `opts%rho_tol`
   contains
      procedure :: resolve => scf_settings_resolve
   end type scf_settings_t

contains

   subroutine scf_result_record(this, energy, delta_e, rms_d, commutator, mode, flags)
      !!
      !! Appends one row to the iteration history: what the SCF's own table printed for the
      !! iteration, kept whether or not the run was talking. Grows by doubling; a plain
      !! allocate and move_alloc rather than a reallocating assignment, which nvfortran
      !! has miscompiled elsewhere in terco.
      !!
      class(trc_scf_result_t), intent(inout) :: this
      real(dp), intent(in) :: energy, delta_e, rms_d, commutator
      integer, intent(in) :: mode, flags
      real(dp), allocatable :: rtmp(:)
      integer, allocatable :: itmp(:)
      integer :: cap
      cap = 0
      if (allocated(this%hist_energy)) cap = size(this%hist_energy)
      if (this%n_history >= cap) then
         cap = max(32, 2*cap)
         allocate (rtmp(cap))
         if (this%n_history > 0) rtmp(1:this%n_history) = this%hist_energy(1:this%n_history)
         call move_alloc(rtmp, this%hist_energy)
         allocate (rtmp(cap))
         if (this%n_history > 0) rtmp(1:this%n_history) = this%hist_delta_e(1:this%n_history)
         call move_alloc(rtmp, this%hist_delta_e)
         allocate (rtmp(cap))
         if (this%n_history > 0) rtmp(1:this%n_history) = this%hist_rms_d(1:this%n_history)
         call move_alloc(rtmp, this%hist_rms_d)
         allocate (rtmp(cap))
         if (this%n_history > 0) rtmp(1:this%n_history) = this%hist_commutator(1:this%n_history)
         call move_alloc(rtmp, this%hist_commutator)
         allocate (itmp(cap))
         if (this%n_history > 0) itmp(1:this%n_history) = this%hist_mode(1:this%n_history)
         call move_alloc(itmp, this%hist_mode)
         allocate (itmp(cap))
         if (this%n_history > 0) itmp(1:this%n_history) = this%hist_flags(1:this%n_history)
         call move_alloc(itmp, this%hist_flags)
      end if
      this%n_history = this%n_history + 1
      this%hist_energy(this%n_history) = energy
      this%hist_delta_e(this%n_history) = delta_e
      this%hist_rms_d(this%n_history) = rms_d
      this%hist_commutator(this%n_history) = commutator
      this%hist_mode(this%n_history) = mode
      this%hist_flags(this%n_history) = flags
   end subroutine scf_result_record

   subroutine scf_result_update(this, energies, dmat)
      !!
      !! The end-of-run copy `trc_scf_run` used to spell out field by field: the
      !! converged density and the energies. Orbitals, grids and counts are set
      !! where they are produced.
      !!
      class(trc_scf_result_t), intent(inout) :: this
      type(scf_energies_t), intent(in) :: energies
      real(dp), intent(in) :: dmat(:, :, :)
      this%dmat = dmat
      this%energy = energies%total
      this%e_one = energies%one
      this%e_two = energies%two
      this%e_xc = energies%xc
      this%nelec_grid = energies%nelec_grid
      this%e_pcm = energies%pcm
      this%pcm_qtotal = energies%pcm_qtotal
   end subroutine scf_result_update

   function scf_settings_resolve(this, opts, nalpha, nbeta, comm, msg) result(ok)
      !!
      !! Everything `trc_scf_run` used to work out between its declarations and
      !! its first allocation, in the same order: the functional (and its
      !! rejections), the spin rule, the by-spin DIIS/damping defaults, whether
      !! PCM or the incremental build are on, and the env-hook overrides. `ok` is
      !! false only for the functional and --df rejections below; every other
      !! setup failure (grid, PCM) needs device state built first and is
      !! `trc_scf_context`'s to report.
      !!
      class(scf_settings_t), intent(out) :: this
      type(trc_scf_options_t), intent(in) :: opts
      integer, intent(in) :: nalpha, nbeta
      type(comm_t), intent(in), optional :: comm
      character(len=*), intent(out) :: msg
      logical :: ok
      ok = .true.
      msg = ""
      this%talk = opts%verbose
      this%rho_tol = opts%rho_tol
      this%root = .true.
      if (present(comm)) this%root = comm%rank() == 0
      this%talk = this%talk .and. this%root
      this%dft = len_trim(opts%functional) > 0
      this%nlc = .false.
      this%exx = 1.0_dp
      this%exx_lr = 0.0_dp
      this%omega = 0.0_dp
      if (this%dft) then
         if (.not. xc_functional_by_name(opts%functional, this%func)) then
            msg = "trc_scf: unknown functional "//trim(opts%functional)
            ok = .false.
            return
         end if
         ! A registered functional terco cannot evaluate yet (meta-GGA,
         ! dispersion, ...) comes back with `missing` set rather than as an
         ! unknown name; running it would converge on whatever subset of its
         ! pieces is present.
         if (len_trim(this%func%missing) > 0) then
            msg = "trc_scf: functional "//trim(opts%functional)// &
                  " is not available: "//trim(this%func%missing)
            ok = .false.
            return
         end if
         this%exx = this%func%exx
         this%nlc = this%func%nlc_b /= 0.0_dp
         ! VV10 over MPI: trc_vv10's vv10_drive splits pass 2's outer grid
         ! points into a contiguous range per rank and allreduces the
         ! result -- no rejection needed here.
         this%exx_lr = this%func%exx_lr
         this%omega = this%func%omega
      end if
      call scf_settings_spin_rule(nalpha, nbeta, opts%unrestricted, opts%frac_occ, opts%nelec_frac, &
                         this%nspin, this%nocc)
      this%occ = merge(2.0_dp, 1.0_dp, this%nspin == 1)
      this%ndamp = opts%ndamp
      if (this%ndamp < 0) this%ndamp = merge(4, 0, this%nspin == 2)
      this%diis_start = opts%diis_start
      if (this%diis_start < 0.0_dp) this%diis_start = merge(0.5_dp, huge(1.0_dp), this%nspin == 2)
      this%pcm_on = pcm_model_from_name(opts%pcm_model) /= PCM_MODEL_NONE
      ! Not for SAD's free-atom runs (`frac_occ`): a few functions, nothing
      ! to screen, and the guess stays the same density whatever the
      ! molecule's own setting.
      ! Nor for --df, a full build every iteration with no screening for a
      ! difference density to buy; the CLI refuses an explicit --incremental
      ! with it.
      this%incr_on = incr_env(opts%incremental) .and. .not. opts%frac_occ .and. .not. opts%df
      this%incr_off_df = incr_env(opts%incremental) .and. .not. opts%frac_occ .and. opts%df
      this%incr_df_requested = this%incr_off_df .and. (opts%incremental_requested .or. incr_env_set())
      this%df = opts%df
      if (this%df .and. this%nspin == 2) then
         msg = "trc_scf: --df supports a restricted (closed-shell) reference only, for now"
         ok = .false.
         return
      end if
      if (this%df .and. this%exx_lr /= 0.0_dp) then
         msg = "trc_scf: --df with a range-separated functional is refused -- the erf-attenuated "// &
               "fit does not exist yet, and mixing a fitted K with a 4-centre long-range one is "// &
               "never done silently"
         ok = .false.
         return
      end if
      this%soscf = opts%soscf
      this%soscf_start = opts%soscf_start
      if (this%soscf_start <= 0.0_dp) this%soscf_start = DEFAULT_SOSCF_START
      this%gdm = opts%gdm
      if (opts%gdm_start > 0.0_dp) this%gdm_start = opts%gdm_start
      if (opts%gdm_max_rotation > 0.0_dp) this%gdm_max_rotation = opts%gdm_max_rotation
      if (opts%gdm_slack /= 0.0_dp) this%gdm_slack = opts%gdm_slack
      this%conv_energy = opts%conv_energy
      this%conv_diis = opts%conv_diis
      this%max_iteration = opts%max_iteration
      if (this%gdm .and. opts%frac_occ) then
         msg = "trc_scf: --gdm refuses fractional occupations -- GDM rotates orbitals of a fixed "// &
               "integer occupation"
         ok = .false.
         return
      end if
      if (this%gdm .and. this%soscf) then
         msg = "trc_scf: --gdm refuses --soscf -- both replace the DIIS loop's orbital update; pick one"
         ok = .false.
         return
      end if
      if (this%soscf) then
         ! Restricted Hartree-Fock only, like the backend `trc_scf_soscf`
         ! was ported from (metalquicha's `mqc_czt_soscf`/`mqc_czt_rhf`):
         ! refused here, before anything is built, rather than silently
         ! falling back to plain DIIS -- the same reason `--df` with an
         ! unsupported combination is refused above instead of ignored.
         if (this%nspin == 2) then
            msg = "trc_scf: --soscf supports a restricted (closed-shell) reference only, for now"
            ok = .false.
            return
         end if
         if (this%dft) then
            msg = "trc_scf: --soscf supports Hartree-Fock only, for now -- "// &
                  "the orbital Hessian has no exchange-correlation kernel term here"
            ok = .false.
            return
         end if
         if (this%pcm_on) then
            msg = "trc_scf: --soscf refuses a continuum solvent -- the orbital Hessian has no "// &
                  "PCM response term here"
            ok = .false.
            return
         end if
         if (this%df) then
            msg = "trc_scf: --soscf refuses --df -- its Hessian-vector product runs the four-centre "// &
                  "engine directly and has no density-fitted form"
            ok = .false.
            return
         end if
         if (present(comm)) then
            if (comm%size() > 1) then
               msg = "trc_scf: --soscf runs on one rank only, for now"
               ok = .false.
               return
            end if
         end if
      end if
      this%eri_thresh_run = scf_settings_eri_thresh_env(opts%eri_thresh)
      this%incr_start_run = incr_real_env("TRC_INCR_START", opts%incr_start)
      this%incr_reset_run = incr_reset_env(opts%incr_reset)
      this%incr_scale_run = incr_real_env("TRC_INCR_THRESH_SCALE", opts%incr_thresh_scale)
      this%incr_early_scale_run = incr_real_env("TRC_INCR_EARLY_SCALE", opts%incr_early_scale)
      this%incr_early_until_run = incr_real_env("TRC_INCR_EARLY_UNTIL", opts%incr_early_until)
      this%incr_endgame_run = incr_real_env("TRC_INCR_ENDGAME", &
                                            incr_endgame_default(opts%conv_diis, this%eri_thresh_run))
      this%incr_predict_run = incr_real_env("TRC_INCR_PREDICT", opts%incr_predict)
   end function scf_settings_resolve

   pure subroutine scf_settings_spin_rule(nalpha, nbeta, unrestricted, frac_occ, nelec_frac, nspin, nocc)
      !!
      !! nalpha/nbeta (+ whether the case is forced unrestricted, and whether
      !! this is one of SAD's fractional-occupation atomic runs) -> nspin and
      !! the per-spin occupation count the guess and the loop both fill to.
      !! `trc_scf_run` and `trc_capi.F90`'s `trc_run_scf`/`trc_load_scf` all need
      !! this before a density exists to look at; one rule, called from both.
      !!
      integer, intent(in) :: nalpha, nbeta
      logical, intent(in) :: unrestricted, frac_occ
      real(dp), intent(in) :: nelec_frac
      integer, intent(out) :: nspin
      integer, intent(out) :: nocc(2)
      nspin = 1
      if ((nalpha /= nbeta .or. unrestricted) .and. .not. (frac_occ .and. .not. unrestricted)) nspin = 2
      nocc = [nalpha, nbeta]
      ! The guess fills whole orbitals at `nocc`; the loop refills by aufbau
      ! from `nelec_frac` every iteration (`trc_scf_fock`'s orbital step).
      if (frac_occ .and. nspin == 1) nocc = int(nelec_frac/2.0_dp)
   end subroutine scf_settings_spin_rule

   logical function incr_env(dflt) result(res)
      !! Experiment hook for the incremental build, so its effect can be
      !! measured through a driver that does not expose the option:
      !! TRC_INCREMENTAL=0 turns it off, 1 on, anything else leaves `dflt`.
      logical, intent(in) :: dflt
      character(len=8) :: v
      call get_environment_variable("TRC_INCREMENTAL", v)
      res = dflt
      if (trim(v) == "1") res = .true.
      if (trim(v) == "0") res = .false.
   end function incr_env

   logical function incr_env_set() result(res)
      !! TRC_INCREMENTAL=1: increments asked for through the environment.
      character(len=8) :: v
      call get_environment_variable("TRC_INCREMENTAL", v)
      res = (trim(v) == "1")
   end function incr_env_set

   integer function incr_reset_env(dflt) result(res)
      !! Full rebuild interval, and an integral threshold override. A
      !! difference build carries the same absolute screening error as a full
      !! one, so the error accumulates across increments and DIIS stalls
      !! before the energy converges; the cure is a tighter integral
      !! threshold on the difference builds, and resetting often enough that
      !! what does accumulate stays below it. Both are measured here rather
      !! than assumed.
      integer, intent(in) :: dflt
      character(len=8) :: v
      integer :: ios, k
      call get_environment_variable("TRC_INCR_RESET", v)
      res = dflt
      if (len_trim(v) > 0) then
         read (v, *, iostat=ios) k
         if (ios == 0 .and. k >= 0) res = k
      end if
   end function incr_reset_env

   pure real(dp) function incr_endgame_default(conv_diis, eri_thresh) result(factor)
      !! The default of `incr_endgame_run`. The screening error the increments
      !! add up keeps |FDS - SDF| from falling below a few tens of the
      !! screening threshold (measured: 1e-11 to 4e-11 for H2O2, |E| = 150, at
      !! 1e-12), whatever the iteration does. A run asking for a commutator
      !! within INCR_TIGHT_RATIO of the threshold sits on that floor: the stall
      !! rule rebuilds in full, the next increments put the error back, and the
      !! run needs many iterations or none (H2O2/6-31G at 1e-11: 38 against 23
      !! with full builds, and "did not converge" under a lower iteration cap
      !! or another toolchain's rounding). Building in full from
      !! ENDGAME_FACTOR times `conv_diis` on takes the increments out of that
      !! last stretch only. The default `conv_diis` (1e-5) is far from the
      !! floor and keeps its schedule unchanged.
      real(dp), intent(in) :: conv_diis, eri_thresh
      real(dp), parameter :: INCR_TIGHT_RATIO = 1.0e3_dp
      real(dp), parameter :: ENDGAME_FACTOR = 10.0_dp
      factor = 0.0_dp
      if (conv_diis < INCR_TIGHT_RATIO*eri_thresh) factor = ENDGAME_FACTOR
   end function incr_endgame_default

   real(dp) function incr_real_env(name, dflt) result(res)
      !! Experiment hook, like `incr_reset_env`: TRC_INCR_THRESH_SCALE,
      !! TRC_INCR_EARLY_SCALE, TRC_INCR_EARLY_UNTIL and TRC_INCR_START sweep
      !! their option without a rebuild. A positive number replaces `dflt`.
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: dflt
      character(len=16) :: v
      integer :: ios
      real(dp) :: t
      call get_environment_variable(name, v)
      res = dflt
      if (len_trim(v) > 0) then
         read (v, *, iostat=ios) t
         if (ios == 0 .and. t > 0.0_dp) res = t
      end if
   end function incr_real_env

   real(dp) function scf_settings_eri_thresh_env(dflt) result(res)
      real(dp), intent(in) :: dflt
      character(len=16) :: v
      integer :: ios
      real(dp) :: t
      call get_environment_variable("TRC_ERI_THRESH", v)
      res = dflt
      if (len_trim(v) > 0) then
         read (v, *, iostat=ios) t
         if (ios == 0 .and. t > 0.0_dp) res = t
      end if
   end function scf_settings_eri_thresh_env

   pure function scf_settings_homo_lumo_gap(nao, nspin, nmo, nocc, eps) result(gap)
      !! The smallest HOMO-LUMO gap over the spins, each spin's own LUMO
      !! minus its own HOMO, so a radical's beta LUMO below its alpha HOMO is
      !! not a negative gap. Only the first `nmo` levels are real: with
      !! functions dropped by canonical orthogonalisation the trailing
      !! nao - nmo are the lifted null states. huge() when no spin has both a
      !! HOMO and a LUMO.
      integer, intent(in) :: nao, nspin, nmo
      integer, intent(in) :: nocc(2)
      real(dp), intent(in) :: eps(nao, nspin)
      real(dp) :: gap
      integer :: s
      gap = huge(1.0_dp)
      do s = 1, nspin
         if (nocc(s) < 1 .or. nocc(s) >= nmo) cycle
         gap = min(gap, eps(nocc(s) + 1, s) - eps(nocc(s), s))
      end do
   end function scf_settings_homo_lumo_gap

   pure integer function scf_settings_count_off_aufbau(nmo, nocc, eps) result(n)
      !! Number of virtual levels (indices nocc+1:nmo) lying more than
      !! `AUFBAU_TOL` below the highest occupied one (0 for an aufbau state).
      !! Explicit-shape dummy and plain index loops on purpose: the GDM
      !! warning and the post-SCF refusal share it, and an array-section
      !! `count` of an allocatable component miscounted under nvfortran 26.9.
      integer, intent(in) :: nmo, nocc
      real(dp), intent(in) :: eps(nmo)
      integer :: i
      real(dp) :: homo
      n = 0
      if (nocc < 1 .or. nocc >= nmo) return
      homo = eps(1)
      do i = 2, nocc
         if (eps(i) > homo) homo = eps(i)
      end do
      do i = nocc + 1, nmo
         if (eps(i) < homo - AUFBAU_TOL) n = n + 1
      end do
   end function scf_settings_count_off_aufbau

   pure function scf_settings_is_aufbau(nao, nspin, nmo, nocc, eps) result(aufbau)
      !! Whether the occupation is the aufbau one: for every spin, no virtual
      !! level lies more than `AUFBAU_TOL` below an occupied one. The occupied
      !! orbitals sit in columns 1:nocc, so a maximum-overlap run that holds
      !! an excited determinant has a virtual column under the HOMO. Only the
      !! first `nmo` levels are real (see scf_settings_homo_lumo_gap).
      integer, intent(in) :: nao, nspin, nmo
      integer, intent(in) :: nocc(2)
      real(dp), intent(in) :: eps(nao, nspin)
      logical :: aufbau
      integer :: s
      aufbau = .true.
      do s = 1, nspin
         if (scf_settings_count_off_aufbau(nmo, nocc(s), eps(1:nmo, s)) > 0) aufbau = .false.
      end do
   end function scf_settings_is_aufbau

   pure function scf_settings_fock_densities(config) result(ndens)
      !! Densities in the widest four-centre pass of one Fock build: 2 for
      !! an unrestricted run with exact exchange (both spins' K together,
      !! trc_eri's `fock_resident_many_lent`), 1 otherwise. What sizes the
      !! scratch the SCF lends that build (trc_eri's `fock_work_size`).
      type(scf_settings_t), intent(in) :: config
      integer :: ndens
      ndens = 1
      if (config%nspin == 2 .and. (config%exx /= 0.0_dp .or. config%exx_lr /= 0.0_dp)) ndens = 2
   end function scf_settings_fock_densities

end module trc_scf_settings
