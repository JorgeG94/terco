module check_makefp_suite
   !!
   !! A whole fragment potential in one call (trc_makefp_run), one (molecule, basis, exact or fitted) per process:
   !!  1. metalquicha's potential of the same molecule, every field (makefp_reference.F90, `makefp_*.ref`);
   !!  2. what the stages lend each other changes nothing: the same stages run one by one, each making its own pair
   !!     list, moments, uploads and integral engine, and with the SCF's engine against one of its own;
   !!  3. another molecule in between leaves nothing behind: A, B, A gives A's numbers again, and an error in between
   !!     too;
   !!  4. the options: dipole tensors only, a core count, chosen frequencies;
   !!  5. metalquicha's potential again, by way of the iterative response;
   !!  6. the refusals, each by name.
   !!
   !! Arguments: xyz basis.json aux.json|none reference.ref. Run from test/.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_df_kernels, only: DF_LMAX_AUX
   use trc_dma, only: trc_dma_sites_t, trc_dma_t, trc_dma_sites, trc_dma_multipoles
   use trc_error, only: error_t
   use trc_esp_damping, only: trc_damping_centres_t, trc_damping_t, trc_damping_parameters
   use trc_imagfreq, only: trc_imagfreq_options_t, trc_imagfreq_result_t, trc_imagfreq_solve, trc_imagfreq_centre, &
                           TRC_IMAGFREQ_USE_ITERATIVE
   use trc_integrals, only: PCM_LMAX
   use trc_linalg, only: trc_linalg_t
   use trc_lmo_response, only: trc_lmo_response_options_t, trc_lmo_response_t, trc_lmo_response_run
   use trc_localize, only: trc_localize_options_t, trc_lmo_t, trc_localize_boys
   use trc_makefp, only: trc_makefp_options_t, trc_makefp_t, trc_makefp_run, trc_makefp_refusal
   use trc_moments, only: trc_ao_moments_t
   use trc_scf_context, only: trc_pair_eri_cache_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_test_basis, only: read_xyz
   use makefp_reference, only: makefp_fields_t, compare_makefp, components_to_unit, largest_difference
   implicit none
   private
   public :: collect_makefp, makefp_setup, makefp_teardown
   public :: xyz_arg, basis_arg, aux_arg, ref_arg

   character(len=256) :: xyz_arg = "", basis_arg = "", aux_arg = "none", ref_arg = ""

   real(dp), parameter :: TOL_ROUTE = 1.0e-10_dp
   !! Relative to a field's largest element, for the same numbers made along another route.
   real(dp), parameter :: PAIR_THRESHOLD = 1.0e-14_dp
   !! trc_makefp's own

   type :: molecule_t
      !! A converged SCF with everything a potential borrows from it
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_linalg_t) :: la
      type(df_jk_t) :: dfjk
      type(trc_scf_options_t) :: sopts
      type(trc_scf_result_t) :: scf
      type(trc_pair_eri_cache_t) :: cache
      integer :: nocc = 0
   end type molecule_t

   type(molecule_t), save :: base
   type(trc_makefp_t), save :: potential

contains

   subroutine collect_makefp(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("vs metalquicha's potential, every field", test_anchor), &
                  new_unittest("the stages one by one give the same numbers", test_stages), &
                  new_unittest("another molecule in between leaves nothing behind", test_succession), &
                  new_unittest("options", test_options), &
                  new_unittest("iterative response vs metalquicha's potential", test_iterative), &
                  new_unittest("refusals", test_refusals) &
                  ]
   end subroutine collect_makefp

   function makefp_setup() result(skip)
      !! The molecule and its potential. Not empty: why this build cannot make it.
      character(len=:), allocatable :: skip
      type(trc_basis_t) :: probe
      type(error_t) :: err
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :)
      integer :: natm, dev
      dev = trc_bind_device(0)
      call read_xyz(trim(xyz_arg), natm, z, r)
      call trc_basis_from_json(trim(basis_arg), natm, z, r, probe, err, force_cart=.true.)
      call stop_on(err)
      skip = ""
      if (maxval(probe%sh_l) > PCM_LMAX) skip = "the basis needs a build with a larger TERCO_LMAX"
      if (trim(aux_arg) /= "none") then
         call trc_basis_from_json(trim(aux_arg), natm, z, r, probe, err, force_cart=.true.)
         call stop_on(err)
         if (maxval(probe%sh_l) > DF_LMAX_AUX) skip = "the auxiliary basis needs more angular momentum than DF_LMAX_AUX"
      end if
      if (len(skip) > 0) return
      call converge(trim(xyz_arg), trim(basis_arg), trim(aux_arg), base)
      call make(base, trc_makefp_options_t(verbose=.true.), potential)
      call stop_on(potential%err)
   end function makefp_setup

   subroutine makefp_teardown()
      call release(base)
   end subroutine makefp_teardown

   subroutine stop_on(err)
      type(error_t), intent(in) :: err
      if (.not. err%has_error()) return
      call global_logger%error("check_makefp: "//err%get_message())
      error stop 1
   end subroutine stop_on

   subroutine converge(xyz, basis, aux, m)
      !! `m` for the molecule of a file
      character(len=*), intent(in) :: xyz, basis, aux
      type(molecule_t), intent(inout) :: m
      type(error_t) :: err
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :)
      integer :: natm
      call read_xyz(xyz, natm, z, r)
      m%nocc = sum(z)/2
      m%sopts%df = aux /= "none"
      m%sopts%conv_energy = 1.0e-12_dp
      m%sopts%conv_density = 1.0e-10_dp
      m%sopts%conv_diis = 1.0e-10_dp
      m%sopts%max_iteration = 200
      call trc_basis_from_json(basis, natm, z, r, m%bas, err, force_cart=.true.)
      call stop_on(err)
      call m%bas%to_device()
      call m%la%init(m%bas%nao)
      if (m%sopts%df) then
         call trc_basis_from_json(aux, natm, z, r, m%aux, err, force_cart=.true.)
         call stop_on(err)
         call m%aux%to_device()
         call m%pl%build(m%bas, 1.0e-12_dp)
         call m%pl%to_device()
         call m%dfjk%setup(m%bas, m%aux, m%pl, m%la, err, nocc_hint=m%nocc)
         call stop_on(err)
         call trc_scf_run(m%bas, m%nocc, m%nocc, m%sopts, m%scf, la=m%la, scf_dfjk=m%dfjk)
      else
         call trc_scf_run(m%bas, m%nocc, m%nocc, m%sopts, m%scf, la=m%la, pair_eri_cache=m%cache)
      end if
   end subroutine converge

   subroutine release(m)
      type(molecule_t), intent(inout) :: m
      call m%cache%release()
      if (m%sopts%df) then
         call m%dfjk%release()
         call m%pl%release()
         call m%aux%release()
      end if
      call m%la%release()
      call m%bas%release()
   end subroutine release

   subroutine make(m, opts, pot, lend)
      type(molecule_t), intent(inout) :: m
      type(trc_makefp_options_t), intent(in) :: opts
      type(trc_makefp_t), intent(out) :: pot
      logical, intent(in), optional :: lend
      !! Lend the SCF's integral engine (true)
      logical :: engine
      engine = .true.
      if (present(lend)) engine = lend
      if (m%sopts%df) then
         call trc_makefp_run(m%bas, m%la, m%scf, m%nocc, m%sopts, opts, pot, dfjk=m%dfjk)
      else if (engine) then
         call trc_makefp_run(m%bas, m%la, m%scf, m%nocc, m%sopts, opts, pot, pair_eri_cache=m%cache)
      else
         call trc_makefp_run(m%bas, m%la, m%scf, m%nocc, m%sopts, opts, pot)
      end if
   end subroutine make

   subroutine flatten(pot, fields)
      type(trc_makefp_t), intent(in) :: pot
      type(makefp_fields_t), intent(out) :: fields
      integer :: n
      fields%npoint = pot%npoint
      fields%nlmo = pot%nlmo
      fields%nocc = pot%nocc
      fields%nao = pot%nao
      fields%nfreq = pot%nfreq
      fields%energy = pot%energy
      fields%points = reshape(pot%points, [size(pot%points)])
      fields%mass = pot%mass
      fields%nuclear = pot%nuclear
      fields%electronic = pot%electronic
      fields%dipole = reshape(pot%dipole, [size(pot%dipole)])
      fields%quadrupole = reshape(pot%quadrupole, [size(pot%quadrupole)])
      fields%octupole = reshape(pot%octupole, [size(pot%octupole)])
      fields%screen2 = pot%screen2
      fields%screen = pot%screen
      fields%centroid = reshape(pot%centroid, [size(pot%centroid)])
      fields%orbitals = reshape(pot%orbitals, [size(pot%orbitals)])
      fields%fock = reshape(pot%fock, [size(pot%fock)])
      fields%canonical = reshape(pot%canonical, [size(pot%canonical)])
      fields%energies = pot%occupied_energy
      fields%static_pol = reshape(pot%static_pol, [size(pot%static_pol)])
      n = size(pot%dynamic_pol)
      fields%dynamic_pol = reshape(pot%dynamic_pol, [n])
      if (allocated(pot%dipquad)) fields%dipquad = reshape(pot%dipquad, [3*n])
      if (allocated(pot%quadquad)) fields%quadquad = reshape(pot%quadquad, [9*n])
   end subroutine flatten

   subroutine test_anchor(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_with_reference(error, potential)
   end subroutine test_anchor

   subroutine compare_with_reference(error, pot)
      type(error_type), allocatable, intent(out) :: error
      type(trc_makefp_t), intent(in) :: pot
      type(makefp_fields_t) :: fields
      call flatten(pot, fields)
      call components_to_unit(base%bas, fields)
      call compare_makefp(error, trim(ref_arg), fields, base%bas%sh_l(1:base%bas%nshell))
   end subroutine compare_with_reference

   subroutine same(error, a, b, what)
      !! Two potentials of one molecule, each field relative to its largest element
      type(error_type), allocatable, intent(out) :: error
      type(trc_makefp_t), intent(in) :: a, b
      character(len=*), intent(in) :: what
      type(makefp_fields_t) :: fa, fb
      real(dp) :: worst
      worst = 0.0_dp
      call flatten(a, fa)
      call flatten(b, fb)
      call add(fa%points, fb%points)
      call add(fa%electronic, fb%electronic)
      call add(fa%dipole, fb%dipole)
      call add(fa%quadrupole, fb%quadrupole)
      call add(fa%octupole, fb%octupole)
      call add(fa%screen2, fb%screen2)
      call add(fa%screen, fb%screen)
      call add(fa%centroid, fb%centroid)
      call add(fa%orbitals, fb%orbitals)
      call add(fa%fock, fb%fock)
      call add(fa%energies, fb%energies)
      call add(fa%static_pol, fb%static_pol)
      call add(fa%dynamic_pol, fb%dynamic_pol)
      if (allocated(fa%quadquad) .and. allocated(fb%quadquad)) then
         call add(fa%dipquad, fb%dipquad)
         call add(fa%quadquad, fb%quadquad)
      end if
      call global_logger%info("makefp, "//what//": largest relative difference "//to_string(worst, "es8.1"))
      call check(error, worst < TOL_ROUTE, what//": "//to_string(worst, "es10.2"))

   contains

      subroutine add(x, y)
         real(dp), intent(in) :: x(:), y(:)
         worst = max(worst, largest_difference(x, y)/maxval(abs(x)))
      end subroutine add

   end subroutine same

   subroutine test_stages(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_makefp_t) :: alone
      type(trc_dma_sites_t) :: sites
      type(trc_dma_t) :: multipoles
      type(trc_pairlist_t) :: pairs
      type(trc_ao_moments_t) :: moments
      type(trc_lmo_t) :: lmo
      type(trc_imagfreq_result_t) :: response
      type(trc_lmo_response_t) :: tensors
      type(trc_damping_centres_t) :: centres
      type(trc_damping_t) :: damping
      type(error_t) :: err
      real(dp) :: origin(3)
      associate (m => base)
         call trc_dma_sites(m%bas, sites, err)
         call stop_on(err)
         call trc_dma_multipoles(m%bas, m%scf%dmat(:, :, 1), sites, multipoles, err)
         call stop_on(err)
         ! The moments about trc_makefp_run's origin: a molecule with a soft rotation of its orbitals (formamide,
         ! 50 sweeps) stops within 4e-9 of the maximum, at a place that the dipoles' round-off decides.
         call trc_imagfreq_centre(m%bas, origin, err)
         call stop_on(err)
         call pairs%build(m%bas, PAIR_THRESHOLD)
         call pairs%to_device()
         call moments%build(m%bas, pairs, origin)
         call trc_localize_boys(m%bas, m%la, m%scf, m%nocc, trc_localize_options_t(), lmo, moments)
         call moments%release()
         call pairs%release()
         call stop_on(lmo%err)
         if (m%sopts%df) then
            call trc_imagfreq_solve(m%bas, m%la, m%scf, m%nocc, m%sopts, trc_imagfreq_options_t(), response, m%dfjk)
         else
            call trc_imagfreq_solve(m%bas, m%la, m%scf, m%nocc, m%sopts, trc_imagfreq_options_t(), response)
         end if
         call stop_on(response%err)
         call trc_lmo_response_run(m%la, lmo, response, trc_lmo_response_options_t(), tensors)
         call stop_on(tensors%err)
         centres%points = sites%points
         centres%atoms = sites%atoms
         centres%electronic = multipoles%electronic
         centres%dipole = multipoles%dipole
         centres%quadrupole = multipoles%quadrupole
         call trc_damping_parameters(m%bas, m%scf%dmat(:, :, 1), centres, damping, err)
         call stop_on(err)
      end associate
      alone = potential
      alone%points = sites%points
      alone%electronic = multipoles%electronic
      alone%dipole = multipoles%dipole
      alone%quadrupole = multipoles%quadrupole
      alone%octupole = multipoles%octupole
      alone%screen2 = damping%exponential%alpha
      alone%screen = damping%gaussian%alpha
      alone%centroid = lmo%centroid
      alone%orbitals = lmo%coefficients
      alone%fock = lmo%fock
      alone%occupied_energy = lmo%energy
      alone%static_pol = tensors%static_pol
      alone%dynamic_pol = tensors%dynamic_pol
      alone%dipquad = tensors%dipquad
      alone%quadquad = tensors%quadquad
      call same(error, potential, alone, "stages one by one")
      if (allocated(error) .or. base%sopts%df) return

      call check(error, potential%engine_reused, "the response reuses the SCF's integral engine")
      if (allocated(error)) return
      call make(base, trc_makefp_options_t(), alone, lend=.false.)
      call stop_on(alone%err)
      call check(error,.not. alone%engine_reused, "no engine lent, none reused")
      if (allocated(error)) return
      call same(error, potential, alone, "an integral engine of its own")
   end subroutine test_stages

   subroutine test_succession(error)
      type(error_type), allocatable, intent(out) :: error
      type(molecule_t) :: other
      type(trc_makefp_t) :: pot, first
      type(trc_makefp_options_t) :: failing
      character(len=:), allocatable :: name
      ! Another size than any reference molecule, so that a stale array would not even fit
      name = "h2o2_c1.xyz"
      call converge(name, "basis_sets/6-31gs.json", trim(aux_arg), other)
      call make(other, trc_makefp_options_t(), first)
      call stop_on(first%err)
      call check(error, first%nao /= potential%nao .or. first%nlmo /= potential%nlmo, "the molecules differ")
      if (allocated(error)) return
      call make(base, trc_makefp_options_t(), pot)
      call stop_on(pot%err)
      call same(error, potential, pot, "after another molecule")
      if (allocated(error)) return
      ! A run that stops half way has to give everything back.
      failing%localize_sweeps = 1
      call make(other, failing, pot)
      call check(error, pot%err%has_error() .and. .not. pot%converged, "one localisation sweep is an error")
      if (allocated(error)) return
      call make(other, trc_makefp_options_t(), pot)
      call stop_on(pot%err)
      call same(error, first, pot, "after a failed run")
      call release(other)
   end subroutine test_succession

   subroutine test_options(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_makefp_options_t) :: opts
      type(trc_makefp_t) :: pot
      opts%quadrupole = .false.
      call make(base, opts, pot)
      call stop_on(pot%err)
      call check(error,.not. (allocated(pot%dipquad) .or. allocated(pot%quadquad)), "dipole tensors only")
      if (allocated(error)) return
      call same(error, potential, pot, "dipole tensors only")
      if (allocated(error)) return

      opts%ncore = 0
      opts%freq = [potential%freq(3), 0.4_dp]
      opts%vdw_scale = 0.9_dp
      call make(base, opts, pot)
      call stop_on(pot%err)
      call check(error, pot%nlmo == base%nocc .and. pot%nfreq == 2 .and. pot%n_grid /= potential%n_grid, &
                 "no core, two frequencies, another grid")
      if (allocated(error)) return
      ! Every electron pair is in an orbital now, so the shares add up to more than the valence ones did: the cores'.
      call check(error, abs(iso(pot%dynamic_pol(:, :, :, 1)) - iso(potential%dynamic_pol(:, :, :, 3))) < 5.0e-2_dp, &
                 "the frequency asked for: "//to_string(iso(pot%dynamic_pol(:, :, :, 1)), "f12.6")// &
                 to_string(iso(potential%dynamic_pol(:, :, :, 3)), "f12.6"))
   end subroutine test_options

   pure function iso(tensors) result(value)
      real(dp), intent(in) :: tensors(:, :, :)
      real(dp) :: value
      value = (sum(tensors(1, 1, :)) + sum(tensors(2, 2, :)) + sum(tensors(3, 3, :)))/3.0_dp
   end function iso

   subroutine test_iterative(error)
      !! Every field again, the response solved without its matrices to the default tolerance
      type(error_type), allocatable, intent(out) :: error
      type(trc_makefp_options_t) :: opts
      type(trc_makefp_t) :: pot
      opts%solver = TRC_IMAGFREQ_USE_ITERATIVE
      call make(base, opts, pot)
      call check(error, pot%converged, pot%err%get_message())
      if (allocated(error)) return
      call check(error, pot%response_residual > potential%response_residual .and. pot%response_residual <= opts%tolerance, &
                 "the residual is an iterative solver's: "//to_string(pot%response_residual, "es9.2"))
      if (allocated(error)) return
      call compare_with_reference(error, pot)
      if (allocated(error)) return
      opts%tolerance = 1.0e-2_dp
      call make(base, opts, pot)
      call check(error, pot%response_residual > 1.0e-6_dp, "the tolerance reaches the solver")
      if (allocated(error)) return
      opts%max_iteration = 1
      opts%tolerance = 1.0e-7_dp
      call make(base, opts, pot)
      call check(error, index(pot%err%get_message(), "did not converge in 1 iterations") > 0, "the iterations reach the solver")
   end subroutine test_iterative

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_makefp_options_t) :: opts, plain
      type(trc_scf_options_t) :: sopts
      type(trc_basis_t) :: bas
      type(trc_makefp_t) :: pot
      integer :: no
      no = base%nocc
      call expect(trc_makefp_refusal(base%bas, base%sopts, no, no, plain), "")
      call expect(trc_makefp_refusal(base%bas, base%sopts, no + 1, no - 1, plain), "closed-shell")
      sopts = base%sopts
      sopts%functional = "pbe"
      call expect(trc_makefp_refusal(base%bas, sopts, no, no, plain), "Kohn-Sham response (pbe)")
      sopts%functional = ""
      sopts%pcm_model = "cpcm"
      call expect(trc_makefp_refusal(base%bas, sopts, no, no, plain), "continuum solvent")
      sopts%pcm_model = ""
      bas = base%bas
      bas%spherical = .true.
      call expect(trc_makefp_refusal(bas, sopts, no, no, plain), "Cartesian basis")
      bas%spherical = .false.
      bas%at_z(1) = bas%at_z(1) - 2.0_dp
      call expect(trc_makefp_refusal(bas, sopts, no, no, plain), "effective core potentials")
      bas%at_z(1) = 0.0_dp
      call expect(trc_makefp_refusal(bas, sopts, no, no, plain), "ghost")
      opts%ncore = no
      call expect(trc_makefp_refusal(base%bas, sopts, no, no, opts), "no valence orbital")
      call expect(trc_makefp_refusal(base%bas, sopts, base%bas%nao, base%bas%nao, plain), "leave no virtual one")
      opts = plain
      opts%vdw_scale = -1.0_dp
      call expect(trc_makefp_refusal(base%bas, sopts, no, no, opts), "vdw_scale")
      opts = plain
      opts%screen_sweeps = 0
      call expect(trc_makefp_refusal(base%bas, sopts, no, no, opts), "screen_sweeps")
      opts = plain
      opts%memory_limit = 1000_int64
      call expect(trc_makefp_refusal(base%bas, sopts, no, no, opts), "against a limit")
      if (allocated(error)) return
      call make(base, opts, pot)
      call check(error, pot%err%has_error() .and. .not. pot%converged .and. .not. allocated(pot%points), &
                 "a refused run leaves an error and nothing else")

   contains

      subroutine expect(message, part)
         character(len=*), intent(in) :: message, part
         if (allocated(error)) return
         if (len(part) == 0) then
            call check(error, len(message) == 0, "refused: "//message)
         else
            call check(error, index(message, "trc_makefp: ") == 1 .and. index(message, part) > 0, &
                       "expected a refusal that names '"//part//"', got '"//message//"'")
         end if
      end subroutine expect

   end subroutine test_refusals

end module check_makefp_suite

program check_makefp
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use pic_logger, only: global_logger
   use check_makefp_suite, only: collect_makefp, makefp_setup, makefp_teardown, xyz_arg, basis_arg, aux_arg, ref_arg
   implicit none
   character(len=:), allocatable :: skip
   integer :: stat

   if (command_argument_count() /= 4) then
      call global_logger%error("usage: check_makefp xyz basis.json aux.json|none reference.ref")
      error stop 1
   end if
   call get_command_argument(1, xyz_arg)
   call get_command_argument(2, basis_arg)
   call get_command_argument(3, aux_arg)
   call get_command_argument(4, ref_arg)
   skip = makefp_setup()
   if (len(skip) > 0) then
      call global_logger%info("SKIP check_makefp: "//skip)
      stop 0
   end if
   stat = 0
   call run_testsuite(collect_makefp, error_unit, stat, parallel=.false.)
   call makefp_teardown()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_makefp
