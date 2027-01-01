module trc_makefp
   !!
   !! Every number of an effective fragment potential (GAMESS MAKEFP, metalquicha's `efp_potential_t`) of one molecule
   !! from its converged closed-shell Hartree-Fock SCF, in one call:
   !!
   !!     type(trc_makefp_options_t) :: opts
   !!     type(trc_makefp_t) :: pot
   !!     call trc_scf_run(bas, nocc, nocc, sopts, scf, la=la, pair_eri_cache=cache)
   !!     call trc_makefp_run(bas, la, scf, nocc, sopts, opts, pot, pair_eri_cache=cache)
   !!     if (pot%err%has_error()) ...
   !!
   !! The stages are modules of their own, and the physics, the sign conventions and the refusals are described there:
   !! `trc_localize` (localised orbitals), `trc_dma` (distributed multipoles), `trc_imagfreq` (response),
   !! `trc_lmo_response` (its distribution over the orbitals) and `trc_esp_damping` (screening exponents). This module
   !! checks the reference, runs them in order and gives them what they share. Nothing is written to a file.
   !!
   !! **What the stages share.** A fragment of ten atoms spends a good part of its time in uploads, allocations and list
   !! building rather than in integrals, and a potential is usually made for many fragments in one process. So these are
   !! made once and lent:
   !!  - one shell-pair list, at the tightest threshold any stage asks for;
   !!  - the orbitals and the density, uploaded once: each stage maps what it reads with `enter data copyin`, which for an
   !!    array that is on the device already costs nothing;
   !!  - the nine moment matrices about the centre of mass, for the localisation and for the drives of the response;
   !!  - the SCF's integral engine (`pair_eri_cache`), for the exact response. Without it one is built;
   !!  - the response amplitudes, which stay on the device until they are distributed.
   !! A density-fitted SCF lends its fit instead (`dfjk`), as to `trc_imagfreq_solve`.
   !!
   !! **Units and order** are metalquicha's: atomic units, expansion points in Bohr, electronic multipoles negative and
   !! raw (not traceless), tensors with plain Cartesian indices. The AO coefficients are in terco's own order and
   !! normalisation (docs/sphinx/library.md gives the map to a GAMESS file's).
   !!
   use pic_types, only: dp, int64
   use pic_format, only: to_string_fixed
   use pic_logger, only: global_logger
   use pic_profiler, only: profiler_start, profiler_stop
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_constants, only: trc_atomic_mass_average
   use trc_dma, only: trc_dma_sites_t, trc_dma_t, trc_dma_sites, trc_dma_multipoles
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_esp_damping, only: trc_damping_centres_t, trc_damping_options_t, trc_damping_t, trc_damping_parameters
   use trc_imagfreq, only: trc_imagfreq_options_t, trc_imagfreq_result_t, trc_imagfreq_solve, trc_imagfreq_refusal, &
                           trc_imagfreq_memory_refusal, trc_imagfreq_centre, TRC_IMAGFREQ_USE_AUTO
   use trc_integrals, only: PCM_LMAX
   use trc_linalg, only: trc_linalg_t
   use trc_lmo_response, only: trc_lmo_response_options_t, trc_lmo_response_t, trc_lmo_response_run
   use trc_localize, only: trc_localize_options_t, trc_lmo_t, trc_localize_boys, trc_localize_refusal, &
                           localize_core_orbitals
   use trc_moments, only: trc_ao_moments_t, moments_lmax_refusal
   use trc_scf_context, only: trc_pair_eri_cache_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_settings, only: trc_scf_options_t, trc_scf_result_t
   implicit none
   private

   public :: trc_makefp_options_t, trc_makefp_t
   public :: trc_makefp_run, trc_makefp_refusal
   public :: MAKEFP_N_STAGE, MAKEFP_STAGES

   real(dp), parameter :: PAIR_THRESHOLD = 1.0e-14_dp
      !! The tightest of the stages' own: `trc_localize`'s. `trc_esp_damping` asks for 1e-13.

   real(dp), parameter :: DIFFUSE_EXPONENT = 0.08_dp
      !! Below this a basis counts as diffuse for the warning. The valence sets from 6-31G* to cc-pVTZ end above 0.09 for
      !! H to F; 6-31+G* has 0.044 on carbon and gives potentials that are wrong by tens of kcal/mol.

   integer, parameter :: ST_CHECK = 1, ST_SHARED = 2, ST_LOCALIZE = 3, ST_MULTIPOLES = 4, ST_RESPONSE = 5, &
                         ST_DISTRIBUTE = 6, ST_SCREENING = 7, ST_COLLECT = 8
   integer, parameter :: MAKEFP_N_STAGE = 8
   character(len=16), parameter :: MAKEFP_STAGES(MAKEFP_N_STAGE) = [character(len=16) :: "checks and sites", &
                                                                    "shared data", "localisation", "multipoles", &
                                                                    "response", "distribution", "screening", &
                                                                    "collect, release"]
      !! The rows of `trc_makefp_t%stage_seconds`. The first two and the last are the fixed cost of a call: no stage's
      !! own work is in them.

   type :: trc_makefp_options_t
      !! The defaults are metalquicha's; its keywords are named where they differ.
      integer :: ncore = -1
      !! Core orbitals that get no localised orbital; -1 counts them by element.
      logical :: quadrupole = .true.
      !! The dipole-quadrupole and quadrupole-quadrupole tensors (metalquicha's dispersion "all" against "dipole").
      real(dp), allocatable :: freq(:)
      !! Imaginary frequencies, hartree. Not allocated: the 12 nodes a potential file is defined with.
      real(dp) :: vdw_scale = 0.7_dp
      !! The screening grid's innermost layer in van der Waals radii.
      real(dp) :: diffuse_switch = 0.0_dp
      !! 1/bohr^2. Primitive pairs whose exponents add up to less give their multipoles through a divided grid
      !! (`trc_dma_grid`); 0 sends every pair to its nearest point, GAMESS's rule. `DMA_DIFFUSE_SWITCH` of trc_dma suits
      !! diffuse functions, with which GAMESS's rule gives charges of several electrons.
      logical :: exact_shift = .false.
      !! The quadrupole tensors that do not depend on the drives' origin (`trc_lmo_response`), not a file's convention.
      integer :: screen_sweeps = 12
      !! Most sweeps of a screening fit. More move the exponents: the fit is defined by its stopping point.
      integer :: localize_sweeps = 2000
      integer(int64) :: memory_limit = 0
      !! Device bytes the response may use; 0 asks the device for what is free.
      integer :: host_max_pairs = 0
      !! Run the response's matrix algebra in host LAPACK when nocc nvir is at most this (`trc_imagfreq_options_t`).
      integer :: solver = TRC_IMAGFREQ_USE_AUTO
      !! The response's solver (`TRC_IMAGFREQ_*` of trc_imagfreq): dense if it fits in memory, iterative if not.
      real(dp) :: tolerance = 1.0e-7_dp
      !! Relative residual of the iterative solver (metalquicha's `dynamic_tolerance`), and its most iterations.
      integer :: max_iteration = 60
      logical :: verbose = .false.
      !! Log a summary, the time per stage and each stage's own table.
   end type trc_makefp_options_t

   type :: trc_makefp_t
      !! One molecule's potential. After an error the arrays are not allocated.
      type(error_t) :: err
      logical :: converged = .false.
      integer :: natm = 0, npoint = 0, nao = 0, nocc = 0, ncore = 0, nlmo = 0, nfreq = 0
      !! `nocc` counts the cores, nlmo = nocc - ncore
      real(dp) :: energy = 0.0_dp
      !! The SCF energy, hartree.
      real(dp) :: origin(3) = 0.0_dp
      !! The centre of mass, bohr. No array below depends on it.

      real(dp), allocatable :: points(:, :)
      !! (3, npoint) expansion points, bohr: the atoms in input order, then the bond midpoints.
      integer, allocatable :: atoms(:, :)
      !! (2, npoint) (i, 0) for atom i, (i, j) with i > j for a midpoint: what a potential's labels say.
      real(dp), allocatable :: mass(:)
      !! (npoint) average atomic mass, amu, zero at a midpoint.
      real(dp), allocatable :: nuclear(:)
      !! (npoint) nuclear charge, zero at a midpoint.
      real(dp), allocatable :: electronic(:)
      !! (npoint) minus the electrons.
      real(dp), allocatable :: dipole(:, :)
      !! (3, npoint) x y z, e bohr. Dipole, quadrupole and octupole are the electrons' alone.
      real(dp), allocatable :: quadrupole(:, :)
      !! (6, npoint) xx yy zz xy xz yz, e bohr^2.
      real(dp), allocatable :: octupole(:, :)
      !! (10, npoint) xxx yyy zzz xxy xxz xyy yyz xzz yzz xyz, e bohr^3.
      real(dp), allocatable :: screen2(:)
      !! (npoint) exponents of the damping 1 - exp(-a r), 1/bohr: a file's SCREEN2.
      real(dp), allocatable :: screen(:)
      !! (npoint) exponents of the damping 1 - exp(-a r^2), 1/bohr^2: a file's SCREEN.
      real(dp) :: screen_rms(2) = 0.0_dp
      !! The two fits' misfits, `screen2` first, kcal/mol per unit charge.
      logical :: screen_converged(2) = .false.
      !! Whether a fit stopped before `screen_sweeps`. Not reaching it is no error, as in metalquicha.
      integer :: n_grid = 0
      !! Grid points of the fits.

      real(dp), allocatable :: centroid(:, :)
      !! (3, nlmo) of the localised orbitals, bohr. Their order is `trc_localize`'s, not a file's.
      real(dp), allocatable :: orbitals(:, :)
      !! (nao, nlmo) the localised orbitals.
      real(dp), allocatable :: fock(:, :)
      !! (nlmo, nlmo) the Fock matrix between them, hartree.
      real(dp), allocatable :: canonical(:, :)
      !! (nao, nao) every canonical orbital, occupied first.
      real(dp), allocatable :: occupied_energy(:)
      !! (nocc) hartree.

      real(dp), allocatable :: static_pol(:, :, :)
      !! (3, 3, nlmo) bohr^3. In every tensor the measuring operator's index comes before the driving one's.
      real(dp), allocatable :: freq(:), weight(:)
      !! (nfreq) imaginary frequencies, hartree, and their quadrature weights (zero for frequencies the caller chose).
      real(dp), allocatable :: dynamic_pol(:, :, :, :)
      !! (3, 3, nlmo, nfreq) bohr^3.
      real(dp), allocatable :: dipquad(:, :, :, :, :)
      !! (a, b, c, nlmo, nfreq) quadrupole (b, c) measured, dipole a driving, about the centroid, bohr^4. Not allocated
      !! without `quadrupole`, nor is the next.
      real(dp), allocatable :: quadquad(:, :, :, :, :, :)
      !! (a, b, c, d, nlmo, nfreq) (a, b) measured, (c, d) driving, about the centroid, with a file's factor 1/3, bohr^5.

      real(dp) :: response_residual = 0.0_dp
      !! The largest relative residual of the response equations.
      real(dp) :: spread = 0.0_dp
      !! The localised orbitals' total spread, bohr^2.
      logical :: engine_reused = .false.
      !! The response ran on the SCF's integral engine.
      real(dp) :: seconds = 0.0_dp
      real(dp) :: stage_seconds(MAKEFP_N_STAGE) = 0.0_dp
      !! Wall time of the call and of each of `MAKEFP_STAGES`.
   end type trc_makefp_t

contains

   subroutine trc_makefp_run(b, la, scf, nocc, sopts, opts, pot, dfjk, pair_eri_cache)
      !! The potential of `scf`, the converged SCF of `nocc` doubly occupied orbitals with settings `sopts` in the
      !! Cartesian basis `b` (on the device). `la` is initialised for `b%nao`. `dfjk` is the fit a density-fitted
      !! reference converged with, lent for the call. A failure is `pot%err`.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_makefp_options_t), intent(in) :: opts
      type(trc_makefp_t), intent(out) :: pot
      type(df_jk_t), intent(inout), optional :: dfjk
      type(trc_pair_eri_cache_t), intent(inout), optional :: pair_eri_cache
      !! What `trc_scf_run` kept under that name. Left as it was found.
      type(trc_dma_sites_t) :: sites
      type(timer_type) :: whole, clock
      character(len=:), allocatable :: reason
      integer :: ncore

      call whole%start()
      call stage_on(la, ST_CHECK, clock)
      reason = trc_makefp_refusal(b, sopts, nocc, nocc, opts)
      if (len(reason) == 0) then
         reason = trc_localize_refusal(b, scf, nocc, localize_options(opts), ncore)
         if (len(reason) > 0) reason = "trc_makefp: "//reason
      end if
      if (len(reason) == 0) reason = trc_imagfreq_refusal(b, scf, nocc, sopts, response_options(opts), dfjk)
      if (len(reason) == 0 .and. .not. b%on_device) reason = "trc_makefp: the basis is not on the device (its to_device)"
      if (len(reason) > 0) then
         call pot%err%set(ERROR_VALIDATION, reason)
      else
         call trc_dma_sites(b, sites, pot%err)
      end if
      call stage_off(la, pot, ST_CHECK, clock)
      if (pot%err%has_error()) return

      call run_stages(b, la, scf, scf%cmo(:, :, 1), scf%dmat(:, :, 1), nocc, sopts, opts, sites, pot, dfjk, pair_eri_cache)
      pot%seconds = whole%get_elapsed_time()
      if (pot%err%has_error()) return
      pot%converged = .true.
      if (opts%verbose) call report(pot)
   end subroutine trc_makefp_run

   subroutine run_stages(b, la, scf, cmo, density, nocc, sopts, opts, sites, pot, dfjk, pair_eri_cache)
      !! The stages, with the shared arrays mapped around them. `cmo` and `density` are the SCF's own arrays: the stages
      !! find them on the device by address.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      real(dp), intent(in) :: cmo(b%nao, b%nao), density(b%nao, b%nao)
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_makefp_options_t), intent(in) :: opts
      type(trc_dma_sites_t), intent(inout) :: sites
      type(trc_makefp_t), intent(inout) :: pot
      type(df_jk_t), intent(inout), optional :: dfjk
      type(trc_pair_eri_cache_t), intent(inout), optional :: pair_eri_cache
      type(trc_pairlist_t) :: pairs
      type(trc_ao_moments_t) :: ao_moments
      type(trc_lmo_t) :: lmo
      type(trc_dma_t) :: multipoles
      type(trc_imagfreq_result_t) :: response
      type(trc_lmo_response_t) :: tensors
      type(trc_damping_centres_t) :: centres
      type(trc_damping_t) :: damping
      type(timer_type) :: clock
      real(dp) :: origin(3)

      call stage_on(la, ST_SHARED, clock)
      call trc_imagfreq_centre(b, origin, pot%err)
      if (.not. pot%err%has_error()) then
         call pairs%build(b, PAIR_THRESHOLD)
         call pairs%to_device()
         !$acc enter data copyin(cmo, density)
         call ao_moments%build(b, pairs, origin)
      end if
      call stage_off(la, pot, ST_SHARED, clock)
      if (pot%err%has_error()) return

      stages: block
         call stage_on(la, ST_LOCALIZE, clock)
         call trc_localize_boys(b, la, scf, nocc, localize_options(opts), lmo, ao_moments)
         call stage_off(la, pot, ST_LOCALIZE, clock)
         pot%err = lmo%err
         if (pot%err%has_error()) exit stages

         call stage_on(la, ST_MULTIPOLES, clock)
         if (.not. opts%diffuse_switch > 0.0_dp) call warn_diffuse(b)
         call trc_dma_multipoles(b, density, sites, multipoles, pot%err, diffuse_switch=opts%diffuse_switch)
         call stage_off(la, pot, ST_MULTIPOLES, clock)
         if (pot%err%has_error()) exit stages

         call stage_on(la, ST_RESPONSE, clock)
         call trc_imagfreq_solve(b, la, scf, nocc, sopts, response_options(opts), response, dfjk, ao_moments, pair_eri_cache)
         call stage_off(la, pot, ST_RESPONSE, clock)
         pot%err = response%err
         if (pot%err%has_error()) exit stages

         call stage_on(la, ST_DISTRIBUTE, clock)
         call trc_lmo_response_run(la, lmo, response, &
                                   trc_lmo_response_options_t(memory_limit=opts%memory_limit, &
                                                              host_max_pairs=opts%host_max_pairs, &
                                                              exact_shift=opts%exact_shift, verbose=opts%verbose), &
                                   tensors)
         call response%release_device()
         call stage_off(la, pot, ST_DISTRIBUTE, clock)
         pot%err = tensors%err
         if (pot%err%has_error()) exit stages

         call stage_on(la, ST_SCREENING, clock)
         call move_alloc(sites%points, centres%points)
         call move_alloc(sites%atoms, centres%atoms)
         call move_alloc(multipoles%electronic, centres%electronic)
         call move_alloc(multipoles%dipole, centres%dipole)
         call move_alloc(multipoles%quadrupole, centres%quadrupole)
         call trc_damping_parameters(b, density, centres, damping, pot%err, &
                                     trc_damping_options_t(vdw_scale=opts%vdw_scale, max_sweeps=opts%screen_sweeps, &
                                                           show_progress=opts%verbose), &
                                     pairs=pairs)
         call stage_off(la, pot, ST_SCREENING, clock)
      end block stages

      call stage_on(la, ST_COLLECT, clock)
      call ao_moments%release()
      !$acc exit data delete(cmo, density)
      call pairs%release()
      if (.not. pot%err%has_error()) then
         pot%natm = b%natm
         pot%nao = b%nao
         pot%energy = scf%energy
         pot%canonical = cmo
         pot%screen_rms = [damping%exponential%rms, damping%gaussian%rms]
         pot%screen_converged = [damping%exponential%converged, damping%gaussian%converged]
         pot%n_grid = damping%n_points
         call move_alloc(damping%exponential%alpha, pot%screen2)
         call move_alloc(damping%gaussian%alpha, pot%screen)
         call move_alloc(multipoles%octupole, pot%octupole)
         call move_alloc(sites%nuclear, pot%nuclear)
         call collect_points(b, centres, pot)
         call collect_orbitals(lmo, response, tensors, pot)
      end if
      call stage_off(la, pot, ST_COLLECT, clock)
   end subroutine run_stages

   subroutine warn_diffuse(b)
      !! The nearest-point rule with diffuse functions gives no error and a wrong electrostatic energy: say so
      type(trc_basis_t), intent(in) :: b
      real(dp) :: least
      integer :: i
      least = huge(1.0_dp)
      do i = 1, b%nshell
         least = min(least, minval(b%sh_e(1:b%sh_np(i), i)))
      end do
      if (least >= DIFFUSE_EXPONENT) return
      call global_logger%warning("trc_makefp: the basis has diffuse functions (smallest exponent "// &
                                 to_string_fixed(least, 4)//"), with which the nearest-point multipoles are unreliable; "// &
                                 "use the split multipoles (--make-efp-multipoles split, trc_set_makefp_multipoles)")
   end subroutine warn_diffuse

   subroutine collect_points(b, centres, pot)
      !! The expansion points and the multipoles the screening fit had borrowed
      type(trc_basis_t), intent(in) :: b
      type(trc_damping_centres_t), intent(inout) :: centres
      type(trc_makefp_t), intent(inout) :: pot
      integer :: k
      call move_alloc(centres%points, pot%points)
      call move_alloc(centres%atoms, pot%atoms)
      call move_alloc(centres%electronic, pot%electronic)
      call move_alloc(centres%dipole, pot%dipole)
      call move_alloc(centres%quadrupole, pot%quadrupole)
      pot%npoint = size(pot%points, 2)
      allocate (pot%mass(pot%npoint))
      pot%mass = 0.0_dp
      do k = 1, b%natm
         pot%mass(k) = trc_atomic_mass_average(b%at_elem(k), pot%err)
      end do
   end subroutine collect_points

   subroutine collect_orbitals(lmo, response, tensors, pot)
      !! The localised orbitals and their tensors
      type(trc_lmo_t), intent(inout) :: lmo
      type(trc_imagfreq_result_t), intent(in) :: response
      type(trc_lmo_response_t), intent(inout) :: tensors
      type(trc_makefp_t), intent(inout) :: pot
      pot%nocc = lmo%nocc
      pot%ncore = lmo%ncore
      pot%nlmo = lmo%nlmo
      pot%spread = lmo%spread
      pot%origin = response%origin
      pot%response_residual = response%residual
      pot%engine_reused = response%engine_reused
      call move_alloc(lmo%centroid, pot%centroid)
      call move_alloc(lmo%coefficients, pot%orbitals)
      call move_alloc(lmo%fock, pot%fock)
      call move_alloc(lmo%energy, pot%occupied_energy)
      call move_alloc(tensors%freq, pot%freq)
      call move_alloc(tensors%weight, pot%weight)
      call move_alloc(tensors%static_pol, pot%static_pol)
      call move_alloc(tensors%dynamic_pol, pot%dynamic_pol)
      if (allocated(tensors%dipquad)) call move_alloc(tensors%dipquad, pot%dipquad)
      if (allocated(tensors%quadquad)) call move_alloc(tensors%quadquad, pot%quadquad)
      pot%nfreq = size(pot%freq)
   end subroutine collect_orbitals

   function trc_makefp_refusal(b, sopts, nalpha, nbeta, opts) result(msg)
      !! Why no potential can be made with these settings, or an empty string: everything that is known BEFORE an SCF,
      !! from the basis, the settings and the electron count. `trc_makefp_run` asks again, and then asks what only a
      !! finished SCF answers.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_options_t), intent(in) :: sopts
      integer, intent(in) :: nalpha, nbeta
      type(trc_makefp_options_t), intent(in) :: opts
      character(len=:), allocatable :: msg
      type(trc_dma_sites_t) :: sites
      type(error_t) :: err
      integer :: ncore

      msg = ""
      if (nalpha /= nbeta .or. sopts%unrestricted .or. sopts%frac_occ) then
         msg = "needs a restricted closed-shell reference; open shells and fractional occupations are not implemented"
      else if (len_trim(sopts%functional) > 0) then
         msg = "needs a Hartree-Fock reference; the Kohn-Sham response ("//trim(sopts%functional)//") is not implemented"
      else if (len_trim(sopts%pcm_model) > 0) then
         msg = "a continuum solvent is not supported: a fragment potential is the isolated molecule's"
      else if (b%spherical) then
         msg = "needs a Cartesian basis (load it with force_cart): a fragment potential is Cartesian by convention"
      else if (any(abs(b%at_z) > 0.0_dp .and. abs(b%at_z - real(b%at_elem, dp)) > 0.0_dp)) then
         msg = "effective core potentials (or altered nuclear charges) are not supported"
      else if (.not. (opts%vdw_scale > 0.0_dp .and. opts%vdw_scale < huge(1.0_dp))) then
         msg = "vdw_scale must be positive"
      else if (opts%screen_sweeps < 1) then
         msg = "screen_sweeps must be at least 1"
      else if (opts%localize_sweeps < 1) then
         msg = "localize_sweeps must be at least 1"
      end if
      if (len(msg) == 0) msg = moments_lmax_refusal(b)
      if (len(msg) == 0) then
         if (maxval(b%sh_l) > PCM_LMAX) msg = "the basis has l = "//to_string(maxval(b%sh_l))// &
                                              ", above this build's ceiling "//to_string(PCM_LMAX)//" for the screening "// &
                                              "fit's potential (configure with TERCO_LMAX=3)"
      end if
      if (len(msg) == 0) then
         ncore = opts%ncore
         if (ncore < 0) ncore = sum(localize_core_orbitals(b%at_z))
         if (ncore >= nalpha) msg = "no valence orbital is left: "//to_string(ncore)//" core of "//to_string(nalpha)// &
                                    " occupied"
      end if
      if (len(msg) == 0 .and. nalpha >= b%nao) msg = to_string(nalpha)//" occupied orbitals of "//to_string(b%nao)// &
                                                     " leave no virtual one to respond"
      if (len(msg) == 0) then
         ! Ghosts and elements without a bond radius
         call trc_dma_sites(b, sites, err)
         if (err%has_error()) msg = err%get_message()
      end if
      if (len(msg) == 0) msg = trc_imagfreq_memory_refusal(nalpha, b%nao - nalpha, response_options(opts))
      if (len(msg) > 0) msg = "trc_makefp: "//msg
   end function trc_makefp_refusal

   pure function localize_options(opts) result(stage)
      type(trc_makefp_options_t), intent(in) :: opts
      type(trc_localize_options_t) :: stage
      stage%ncore = opts%ncore
      stage%max_sweeps = opts%localize_sweeps
      stage%verbose = opts%verbose
   end function localize_options

   pure function response_options(opts) result(stage)
      type(trc_makefp_options_t), intent(in) :: opts
      type(trc_imagfreq_options_t) :: stage
      if (allocated(opts%freq)) stage%freq = opts%freq
      stage%quadrupole = opts%quadrupole
      stage%memory_limit = opts%memory_limit
      stage%host_max_pairs = opts%host_max_pairs
      stage%solver = opts%solver
      stage%tolerance = opts%tolerance
      stage%max_iteration = opts%max_iteration
      stage%keep_on_device = .true.
      stage%verbose = opts%verbose
   end function response_options

   ! ------------------------------------------------------------------ timing

   subroutine stage_on(la, k, clock)
      !! Open stage `k`: device work still queued is finished first, so a stage is charged only its own
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: k
      type(timer_type), intent(out) :: clock
      call la%sync()
      call profiler_start("makefp: "//trim(MAKEFP_STAGES(k)), nvtx_only=.true.)
      call clock%start()
   end subroutine stage_on

   subroutine stage_off(la, pot, k, clock)
      !! Close stage `k`
      type(trc_linalg_t), intent(in) :: la
      type(trc_makefp_t), intent(inout) :: pot
      integer, intent(in) :: k
      type(timer_type), intent(in) :: clock
      call la%sync()
      pot%stage_seconds(k) = pot%stage_seconds(k) + clock%get_elapsed_time()
      call profiler_stop("makefp: "//trim(MAKEFP_STAGES(k)))
   end subroutine stage_off

   subroutine report(pot)
      !! The size of the potential and the time per stage. Milliseconds: a small fragment's stages are fractions of one,
      !! which the step tables of the other methods, in seconds, round to zero.
      type(trc_makefp_t), intent(in) :: pot
      character(len=120) :: line
      real(dp) :: percent
      integer :: k
      call global_logger%info("  makefp: "//to_string(pot%npoint)//" expansion points, "//to_string(pot%nlmo)// &
                              " localised orbitals ("//to_string(pot%ncore)//" core left out), "// &
                              to_string(pot%nfreq)//" imaginary frequencies, "//to_string(pot%n_grid)// &
                              " screening points"//trim(merge(", the SCF's integral engine", &
                                                              repeat(" ", 27), pot%engine_reused)))
      percent = 0.0_dp
      if (pot%seconds > 0.0_dp) percent = 100.0_dp/pot%seconds
      write (line, "(a,a16,a12,a9)") "  makefp:   ", "stage           ", "ms", "%"
      call global_logger%performance(trim(line))
      do k = 1, MAKEFP_N_STAGE
         write (line, "(a,a16,f12.3,f9.1)") "  makefp:   ", MAKEFP_STAGES(k), 1.0e3_dp*pot%stage_seconds(k), &
            percent*pot%stage_seconds(k)
         call global_logger%performance(trim(line))
      end do
      write (line, "(a,a16,f12.3,f9.1)") "  makefp:   ", "outside stages  ", &
         1.0e3_dp*(pot%seconds - sum(pot%stage_seconds)), percent*(pot%seconds - sum(pot%stage_seconds))
      call global_logger%performance(trim(line))
      write (line, "(a,a16,f12.3,f9.1)") "  makefp:   ", "total           ", 1.0e3_dp*pot%seconds, 100.0_dp
      call global_logger%performance(trim(line))
   end subroutine report

end module trc_makefp
