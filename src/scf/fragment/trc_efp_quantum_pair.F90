module trc_efp_quantum_pair
   !! The Hartree-Fock interaction energy of close fragment pairs, started from the fragments' frozen orbitals.
   !!
   !! **What is computed.** For two placed fragments A and B, with the occupied orbitals and the basis their potentials
   !! store,
   !!
   !!     frozen  = E[A x B] - E_A - E_B    the antisymmetrised product of the two frozen determinants (Heitler-London:
   !!                                       first-order electrostatics and exchange, to all orders in the overlap)
   !!     relaxed = E_HF(AB) - E_A - E_B    after the orbitals have relaxed: induction, its exchange, charge transfer
   !!
   !! Nothing is expanded in multipoles or in powers of the overlap, so both hold at any distance. Neither is corrected for
   !! basis set superposition.
   !!
   !! **Correlation within a fragment** changes its charge distribution, and with it the electrostatics and the exchange
   !! repulsion: Hartree-Fock makes a carbonyl too polar and its molecules too small. `efp_quantum_pair_correlate` gives
   !! potentials the occupied orbitals of a hybrid functional, from one Kohn-Sham SCF each, and adds to their multipoles
   !! the change from the Hartree-Fock density to that functional's. The frozen energy of a pair with these orbitals less that
   !! with the potentials' own (both the energy of a determinant, without a functional) is the change of the first-order
   !! energy, for the third Fock matrix of its kind and no SCF. For water-hydrazine, a hydroxylamine dimer and hydrogen
   !! peroxide-formaldehyde with bonds of 1.75 to 1.9 Angstrom it is 1.05, 1.70 and 2.17 kcal/mol; the correlation of
   !! the electrostatics, the exchange and the induction in SAPT2+(3) is 1.38, 2.23 and 2.93, that of the electrostatics
   !! alone 0.17, -0.19 and 0.73.
   !!
   !! **Cost.** The frozen determinant is a good start: the SCF needs a few Fock builds (3 for a water dimer to 0.01
   !! kcal/mol, 5 for the formic acid dimer), against about a dozen from atomic densities. Its energy error is of second
   !! order in the commutator, so a loose threshold is enough. The builds are terco's own launches, one pair after another.
   !!
   !! **Device memory** is that of an SCF of the largest pair; nothing is kept between pairs.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use trc_batch, only: common_fac_sp
   use trc_basis_json, only: trc_basis_from_json
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_efp_density, only: efp_charges_t
   use trc_efp_density_fit, only: efp_density_fit, efp_density_fit_options_t
   use trc_efp_exchange_orbitals, only: efp_exchange_orbitals
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_system, only: trc_efp_system_t, trc_efp_system_build, FR_TYPE, FR_NAO, FR_NOCC, FR_CENTRE
   use trc_dma, only: trc_dma_sites_t, trc_dma_t, trc_dma_multipoles, DMA_DIFFUSE_SWITCH
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_driver, only: trc_scf_run
   use trc_scf_settings, only: trc_scf_options_t, trc_scf_result_t, trc_scf_guess_t
   implicit none
   private

   public :: efp_quantum_pair_options_t
   public :: efp_quantum_pair_energies
   public :: efp_quantum_pair_correlate

   integer, parameter, public :: PAIR_FROZEN = 1, PAIR_RELAXED = 2, PAIR_CHANGE = 3, N_PAIR_ENERGY = 3
      !! What `efp_quantum_pair_energies` gives of a pair

   type :: efp_quantum_pair_options_t
      character(len=:), allocatable :: fitting_basis
         !! A Coulomb-exchange fitting basis (Basis Set Exchange JSON) for density-fitted Fock builds; without one the
         !! integrals are computed directly
      real(dp) :: conv_energy = 1.0e-6_dp
      real(dp) :: conv_diis = 1.0e-3_dp
         !! The pairs' SCF; the fragments' own is converged as usual. At these the formic acid dimer is within 1e-3 kcal/mol
         !! of convergence.
      character(len=16) :: functional = "pbe0"
         !! Of `efp_quantum_pair_correlate`
      integer :: grid_level = 2
      type(efp_density_fit_options_t) :: density
         !! Of the densities `efp_quantum_pair_correlate` fits
      logical :: exchange = .false.
         !! Have `efp_quantum_pair_correlate` fill `efp_charges_t%exchange` too
   end type efp_quantum_pair_options_t

   type :: fragments_job_t
      !! A finished SCF of one or two fragments
      type(trc_basis_t) :: basis
      type(df_jk_t) :: fit
      type(trc_scf_result_t) :: res
   end type fragments_job_t

contains

   subroutine efp_quantum_pair_energies(potentials, system, pairs, options, energy, error, correlated)
      !! The energies, Hartree, of the fragments `pairs(:, k)`: frozen, relaxed, and the frozen energy with the occupied
      !! orbitals of `correlated` less that with the potentials' own
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_system_t), intent(inout) :: system
      integer, intent(in) :: pairs(:, :)
      type(efp_quantum_pair_options_t), intent(in) :: options
      real(dp), intent(out) :: energy(:, :)
         !! (N_PAIR_ENERGY, pairs)
      type(error_t), intent(inout) :: error
      type(trc_efp_system_t), intent(inout), optional :: correlated
         !! The same fragments with other occupied orbitals; without them the change is zero

      type(trc_linalg_t) :: la
      type(fragments_job_t) :: job
      real(dp), allocatable :: own(:), own_correlated(:)
      real(dp) :: separate, separate_correlated, first
      logical, allocatable :: known(:)
      integer :: k, side, f, t

      energy = 0.0_dp
      call check_potentials(potentials, error)
      if (error%has_error() .or. size(pairs, 2) == 0) return
      !$acc update self(system%orbitals)
      if (present(correlated)) then
         !$acc update self(correlated%orbitals)
      end if
      allocate (own(size(potentials)), own_correlated(size(potentials)), source=0.0_dp)
      allocate (known(size(potentials)), source=.false.)
      call la%init(1)
      do k = 1, size(pairs, 2)
         separate = 0.0_dp
         separate_correlated = 0.0_dp
         do side = 1, 2
            f = pairs(side, k)
            t = system%fragment(FR_TYPE, f)
            if (.not. known(t)) then
               call fragments_scf(potentials, system, [f], options, "", job, la, error)
               own(t) = job%res%energy
               if (present(correlated) .and. .not. error%has_error()) then
                  call determinant_energy(correlated, [f], options, job, la, own_correlated(t), error)
               end if
               known(t) = .true.
               call release_job(job)
            end if
            separate = separate + own(t)
            separate_correlated = separate_correlated + own_correlated(t)
            if (error%has_error()) exit
         end do
         if (error%has_error()) exit
         call fragments_scf(potentials, system, pairs(:, k), options, "", job, la, error)
         if (.not. error%has_error()) then
            ! The energy of an iteration is that of the density it starts from: the frozen determinant's is in the first row.
            energy(PAIR_FROZEN, k) = job%res%hist_energy(1) - separate
            energy(PAIR_RELAXED, k) = job%res%energy - separate
            if (present(correlated)) then
               call determinant_energy(correlated, pairs(:, k), options, job, la, first, error)
               energy(PAIR_CHANGE, k) = first - separate_correlated - energy(PAIR_FROZEN, k)
            end if
         end if
         call release_job(job)
         if (error%has_error()) exit
      end do
      call la%release()
   end subroutine efp_quantum_pair_energies

   subroutine check_potentials(potentials, error)
      !! What the orbitals of a pair need from its potentials
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(error_t), intent(inout) :: error
      integer :: t
      do t = 1, size(potentials)
         associate (p => potentials(t))
            if (.not. (p%has_transfer .and. p%n_shells > 0)) then
               call error%set(ERROR_VALIDATION, "quantum fragment pairs: potential '"//p%name//"' has no canonical "// &
                              "orbitals (PROJECTION BASIS SET, CTVEC)")
            else if (sum(p%element) /= 2*p%n_occ) then
               call error%set(ERROR_VALIDATION, "quantum fragment pairs: potential '"//p%name//"' is not of a neutral "// &
                              "closed-shell molecule with all its electrons: "//to_string(p%n_occ)//" occupied "// &
                              "orbitals for a nuclear charge of "//to_string(sum(p%element)))
            end if
         end associate
         if (error%has_error()) return
      end do
   end subroutine check_potentials

   subroutine fragments_scf(potentials, system, members, options, functional, job, la, error)
      !! The SCF of the fragments `members` together from their frozen orbitals, made orthogonal. `functional` is empty for
      !! Hartree-Fock. The caller releases `job`, after an error too.
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: members(:)
      type(efp_quantum_pair_options_t), intent(in) :: options
      character(len=*), intent(in) :: functional
      type(fragments_job_t), intent(inout) :: job
      type(trc_linalg_t), intent(inout) :: la
      type(error_t), intent(inout) :: error

      type(trc_scf_options_t) :: scf
      type(trc_scf_guess_t) :: guess
      character(len=:), allocatable :: who
      integer :: nocc

      call fragments_basis(potentials, system, members, job%basis)
      call fragments_orbitals(system, members, job%basis%nao, guess%orbitals, nocc)
      scf%verbose = .false.
      scf%functional = functional
      scf%grid_level = options%grid_level
      scf%df = allocated(options%fitting_basis)
      if (size(members) > 1) then
         scf%conv_energy = options%conv_energy
         scf%conv_diis = options%conv_diis
      end if
      call la%init(job%basis%nao)
      if (scf%df) then
         scf%incremental = .false.
         call density_fit(job%basis, options%fitting_basis, scf%eri_thresh, nocc, la, job%fit, error)
         if (error%has_error()) return
         call trc_scf_run(job%basis, nocc, nocc, scf, job%res, guess=guess, la=la, scf_dfjk=job%fit)
      else
         call trc_scf_run(job%basis, nocc, nocc, scf, job%res, guess=guess, la=la)
      end if
      who = "fragment "//to_string(members(1))
      if (size(members) > 1) who = "fragments "//to_string(members(1))//" and "//to_string(members(2))
      ! The negation is true for a NaN as well
      if (.not. (job%res%converged .and. abs(job%res%energy) < huge(1.0_dp)) .or. job%res%n_history < 1) then
         call error%set(ERROR_VALIDATION, "quantum fragment pairs: the SCF of "//who//" did not converge "// &
                        trim(job%res%message))
      end if
   end subroutine fragments_scf

   subroutine determinant_energy(system, members, options, job, la, energy, error)
      !! The Hartree-Fock energy of the determinant of the members' orbitals, made orthogonal, without relaxing it. `job` is
      !! the finished one of the same members, whose basis and fit are used again.
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: members(:)
      type(efp_quantum_pair_options_t), intent(in) :: options
      type(fragments_job_t), intent(inout) :: job
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(out) :: energy
      type(error_t), intent(inout) :: error
      type(trc_scf_options_t) :: scf
      type(trc_scf_guess_t) :: guess
      type(trc_scf_result_t) :: res
      integer :: nocc
      energy = 0.0_dp
      call fragments_orbitals(system, members, job%basis%nao, guess%orbitals, nocc)
      scf%verbose = .false.
      scf%max_iteration = 1
      scf%df = allocated(options%fitting_basis)
      if (scf%df) then
         scf%incremental = .false.
         call trc_scf_run(job%basis, nocc, nocc, scf, res, guess=guess, la=la, scf_dfjk=job%fit)
      else
         call trc_scf_run(job%basis, nocc, nocc, scf, res, guess=guess, la=la)
      end if
      if (res%n_history >= 1) energy = res%hist_energy(1)
      if (res%n_history < 1 .or. .not. abs(energy) < huge(1.0_dp)) then
         call error%set(ERROR_VALIDATION, "quantum fragment pairs: no energy of the correlated orbitals of fragment "// &
                        to_string(members(1))//" "//trim(res%message))
      end if
   end subroutine determinant_energy

   subroutine release_job(job)
      type(fragments_job_t), intent(inout) :: job
      call job%fit%release()
      call job%basis%release()
   end subroutine release_job

   subroutine efp_quantum_pair_correlate(potentials, options, corrected, error, charges)
      !! `corrected(t)` is `potentials(t)` with the occupied orbitals of the functional and the multipoles changed by those
      !! of its density less the Hartree-Fock one at the same points. Without a functional nothing is changed.
      !! `charges` are these multipoles and the density itself as Gaussians (`trc_efp_density_fit`), from the same SCF;
      !! they need `options%fitting_basis`. With `options%exchange` they have the localised orbitals as well.
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(efp_quantum_pair_options_t), intent(in) :: options
      type(trc_efp_potential_t), allocatable, intent(out) :: corrected(:)
      type(error_t), intent(inout) :: error
      type(efp_charges_t), intent(out), optional :: charges

      type(trc_linalg_t) :: la
      type(trc_efp_system_t) :: alone
      type(fragments_job_t) :: job
      type(trc_basis_t) :: aux
      real(dp), allocatable :: frozen(:, :), density(:, :)
      type(trc_dma_sites_t) :: sites
      type(trc_dma_t) :: before, after
      integer :: t

      call check_potentials(potentials, error)
      if (error%has_error()) return
      if (present(charges) .and. .not. allocated(options%fitting_basis)) then
         call error%set(ERROR_VALIDATION, "fragment densities: they need a Coulomb fitting basis")
         return
      end if
      corrected = potentials
      if (present(charges)) then
         allocate (charges%densities(size(potentials)))
         if (options%exchange) allocate (charges%exchange(size(potentials)))
      end if
      call la%init(1)
      do t = 1, size(potentials)
         associate (p => potentials(t))
            ! At the potential's own geometry nothing is turned.
            call trc_efp_system_build([p], [1], p%points(:, :p%n_atoms), alone, error)
            if (.not. error%has_error()) then
               !$acc update self(alone%orbitals)
               call fragments_scf([p], alone, [1], options, options%functional, job, la, error)
            end if
            if (.not. error%has_error()) then
               sites%points = p%points
               sites%nuclear = p%nuclear
               frozen = frozen_density(alone, 1)
               density = frozen
               if (len_trim(options%functional) > 0) density = job%res%dmat(:, :, 1)
               call trc_dma_multipoles(job%basis, frozen, sites, before, error, &
                                       diffuse_switch=DMA_DIFFUSE_SWITCH)
               call trc_dma_multipoles(job%basis, density, sites, after, error, &
                                       diffuse_switch=DMA_DIFFUSE_SWITCH)
            end if
            if (.not. error%has_error() .and. len_trim(options%functional) > 0) then
               corrected(t)%electronic = p%electronic + (after%electronic - before%electronic)
               corrected(t)%dipole = p%dipole + (after%dipole - before%dipole)
               corrected(t)%quadrupole = p%quadrupole + (after%quadrupole - before%quadrupole)
               corrected(t)%octupole = p%octupole + (after%octupole - before%octupole)
               corrected(t)%canonical(:, :p%n_occ) = job%res%cmo(:, :p%n_occ, 1)
            end if
            if (present(charges)) then
               if (.not. error%has_error()) call trc_basis_from_json(options%fitting_basis, job%basis%natm, &
                                                                     job%basis%at_elem, job%basis%at_r, aux, error, &
                                                                     force_cart=.true.)
               if (.not. error%has_error()) then
                  call aux%to_device()
                  call efp_density_fit(job%basis, density, job%fit, aux, la, charges%densities(t), error, options%density)
                  call aux%release()
               end if
               if (options%exchange .and. .not. error%has_error()) then
                  call efp_exchange_orbitals(p, job%basis, job%res, job%fit, la, charges%exchange(t), error)
               end if
            end if
            call release_job(job)
            call alone%release()
         end associate
         if (error%has_error()) exit
      end do
      if (present(charges)) charges%potentials = [(multipoles_only(corrected(t)), t=1, size(corrected))]
      call la%release()
   end subroutine efp_quantum_pair_correlate

   pure function multipoles_only(potential) result(bare)
      !! A potential without orbitals and response, so that placing it takes no memory for them
      type(trc_efp_potential_t), intent(in) :: potential
      type(trc_efp_potential_t) :: bare
      bare%name = potential%name
      bare%n_atoms = potential%n_atoms
      bare%n_points = potential%n_points
      bare%element = potential%element
      bare%valence = potential%valence
      bare%points = potential%points
      bare%electronic = potential%electronic
      bare%nuclear = potential%nuclear
      bare%dipole = potential%dipole
      bare%quadrupole = potential%quadrupole
      bare%octupole = potential%octupole
   end function multipoles_only

   function frozen_density(system, f) result(density)
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: f
      real(dp), allocatable :: density(:, :)
      integer :: n, i, mu
      n = system%fragment(FR_NAO, f)
      allocate (density(n, n), source=0.0_dp)
      do i = 1, system%fragment(FR_NOCC, f)
         associate (at => system%orbital_at(2, f) + int(i - 1, kind(system%orbital_at))*n)
            do mu = 1, n
               density(:, mu) = density(:, mu) + 2.0_dp*system%orbitals(at + 1:at + n)*system%orbitals(at + mu)
            end do
         end associate
      end do
   end function frozen_density

   subroutine density_fit(basis, path, threshold, nocc, la, fit, error)
      type(trc_basis_t), intent(in) :: basis
      character(len=*), intent(in) :: path
      real(dp), intent(in) :: threshold
      integer, intent(in) :: nocc
      type(trc_linalg_t), intent(inout) :: la
      type(df_jk_t), intent(inout) :: fit
      type(error_t), intent(inout) :: error
      type(trc_basis_t) :: aux
      type(trc_pairlist_t) :: list
      type(error_t) :: fit_error
      call trc_basis_from_json(path, basis%natm, basis%at_elem, basis%at_r, aux, error, force_cart=.true.)
      if (error%has_error()) return
      call aux%to_device()
      call list%build(basis, threshold)
      call list%to_device()
      call fit%setup(basis, aux, list, la, fit_error, nocc_hint=nocc)
      if (fit_error%has_error()) call error%set(ERROR_VALIDATION, "quantum fragment pairs: "//fit_error%get_message())
      call list%release()
      call aux%release()
   end subroutine density_fit

   subroutine fragments_basis(potentials, system, members, basis)
      !! The placed fragments' shells as one basis, on the device, the first fragment's first
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: members(:)
      type(trc_basis_t), intent(inout) :: basis
      real(dp), allocatable :: e(:, :), c(:, :), centre(:, :), nucleus(:, :), charge(:)
      integer, allocatable :: l(:), np(:)
      integer :: m, s, n, k, at, n_shells, n_atoms, most

      n_shells = 0
      n_atoms = 0
      most = 1
      do m = 1, size(members)
         associate (p => potentials(system%fragment(FR_TYPE, members(m))))
            n_shells = n_shells + p%n_shells
            n_atoms = n_atoms + p%n_atoms
            most = max(most, maxval(p%sh_np))
         end associate
      end do
      allocate (e(most, n_shells), c(most, n_shells), source=0.0_dp)
      allocate (l(n_shells), np(n_shells), centre(3, n_shells), nucleus(3, n_atoms), charge(n_atoms))
      n = 0
      at = 0
      do m = 1, size(members)
         associate (p => potentials(system%fragment(FR_TYPE, members(m))), row => system%fragment(FR_CENTRE, members(m)))
            do k = 1, p%n_atoms
               nucleus(:, at + k) = system%centre(:, row + k)
               charge(at + k) = real(p%element(k), dp)
            end do
            do s = 1, p%n_shells
               n = n + 1
               l(n) = p%sh_l(s)
               np(n) = p%sh_np(s)
               centre(:, n) = nucleus(:, at + p%sh_atom(s))
               e(:np(n), n) = p%sh_e(:np(n), s)
               ! The potential's coefficients carry the factor that `build` folds in.
               c(:np(n), n) = p%sh_c(:np(n), s)/common_fac_sp(l(n))
            end do
            at = at + p%n_atoms
         end associate
      end do
      call basis%build(n_shells, l, np, e, c, centre, n_atoms, charge, nucleus, most)
      call basis%to_device()
   end subroutine fragments_basis

   subroutine fragments_orbitals(system, members, nao, orbitals, nocc)
      !! The occupied orbitals of all members in the first columns; the SCF's guess orthonormalises them
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: members(:)
      integer, intent(in) :: nao
      real(dp), allocatable, intent(out) :: orbitals(:, :, :)
      integer, intent(out) :: nocc
      integer :: m, i, n, row
      allocate (orbitals(nao, nao, 1), source=0.0_dp)
      nocc = 0
      row = 0
      do m = 1, size(members)
         n = system%fragment(FR_NAO, members(m))
         do i = 1, system%fragment(FR_NOCC, members(m))
            associate (at => system%orbital_at(2, members(m)) + int(i - 1, kind(system%orbital_at))*n)
               orbitals(row + 1:row + n, nocc + i, 1) = system%orbitals(at + 1:at + n)
            end associate
         end do
         nocc = nocc + system%fragment(FR_NOCC, members(m))
         row = row + n
      end do
   end subroutine fragments_orbitals

end module trc_efp_quantum_pair
