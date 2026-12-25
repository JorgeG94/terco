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
   !! and, on request, how much correlation changes the electrostatic energy between the frozen fragments,
   !!
   !!     correlation = E_es[rho_A', rho_B'] - E_es[rho_A, rho_B]
   !!
   !! with rho the frozen Hartree-Fock densities and rho' those of a hybrid functional, one Kohn-Sham SCF a fragment.
   !! Hartree-Fock makes polar bonds, a carbonyl's above all, too polar: the change is +1.1 kcal/mol for the formic acid
   !! dimer with PBE0.
   !!
   !! Nothing is expanded in multipoles or in powers of the overlap, so both hold at any distance. Neither is corrected for
   !! basis set superposition.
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
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_system, only: trc_efp_system_t, FR_TYPE, FR_NAO, FR_NOCC, FR_CENTRE
   use trc_chelpg, only: trc_chelpg_potential
   use trc_eri, only: trc_eri_t, trc_fock_options_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_driver, only: trc_scf_run
   use trc_scf_settings, only: trc_scf_options_t, trc_scf_result_t, trc_scf_guess_t
   implicit none
   private

   public :: efp_quantum_pair_options_t
   public :: efp_quantum_pair_energies

   type :: efp_quantum_pair_options_t
      character(len=:), allocatable :: fitting_basis
         !! A Coulomb-exchange fitting basis (Basis Set Exchange JSON) for density-fitted Fock builds; without one the
         !! integrals are computed directly
      real(dp) :: conv_energy = 1.0e-6_dp
      real(dp) :: conv_diis = 1.0e-3_dp
         !! The pairs' SCF; the fragments' own is converged as usual. At these the formic acid dimer is within 1e-3 kcal/mol
         !! of convergence.
      character(len=16) :: functional = "pbe0"
         !! Of the fragments' correlated densities
      integer :: grid_level = 2
   end type efp_quantum_pair_options_t

   type :: fragments_job_t
      !! A finished SCF of one or two fragments
      type(trc_basis_t) :: basis
      type(df_jk_t) :: fit
      type(trc_scf_result_t) :: res
   end type fragments_job_t

   type :: density_t
      !! A placed fragment's electrons, (nao, nao), in its own basis functions
      real(dp), allocatable :: frozen(:, :), correlated(:, :)
   end type density_t

contains

   subroutine efp_quantum_pair_energies(potentials, system, pairs, options, frozen, relaxed, error, correlation)
      !! `frozen(k)`, `relaxed(k)` and `correlation(k)`, Hartree, of the fragments `pairs(:, k)`
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_system_t), intent(inout) :: system
      integer, intent(in) :: pairs(:, :)
      type(efp_quantum_pair_options_t), intent(in) :: options
      real(dp), intent(out) :: frozen(:), relaxed(:)
      type(error_t), intent(inout) :: error
      real(dp), intent(out), optional :: correlation(:)

      type(trc_linalg_t) :: la
      type(fragments_job_t) :: job
      type(density_t), allocatable :: density(:)
      real(dp), allocatable :: own(:)
      real(dp) :: separate
      logical, allocatable :: known(:)
      integer :: k, side, f, t

      frozen = 0.0_dp
      relaxed = 0.0_dp
      if (present(correlation)) correlation = 0.0_dp
      call check_potentials(potentials, error)
      if (error%has_error() .or. size(pairs, 2) == 0) return
      !$acc update self(system%orbitals)
      allocate (own(size(potentials)), source=0.0_dp)
      allocate (known(size(potentials)), source=.false.)
      allocate (density(system%n_fragments))
      call la%init(1)
      do k = 1, size(pairs, 2)
         separate = 0.0_dp
         do side = 1, 2
            f = pairs(side, k)
            t = system%fragment(FR_TYPE, f)
            if (.not. known(t)) then
               call fragments_scf(potentials, system, [f], options, "", job, la, error)
               own(t) = job%res%energy
               known(t) = .true.
               call release_job(job)
            end if
            separate = separate + own(t)
            if (present(correlation) .and. .not. allocated(density(f)%frozen) .and. .not. error%has_error()) then
               call fragments_scf(potentials, system, [f], options, options%functional, job, la, error)
               if (.not. error%has_error()) then
                  density(f)%correlated = job%res%dmat(:, :, 1)
                  density(f)%frozen = frozen_density(system, f)
               end if
               call release_job(job)
            end if
            if (error%has_error()) exit
         end do
         if (error%has_error()) exit
         call fragments_scf(potentials, system, pairs(:, k), options, "", job, la, error)
         if (.not. error%has_error()) then
            ! The energy of an iteration is that of the density it starts from: the frozen determinant's is in the first row.
            frozen(k) = job%res%hist_energy(1) - separate
            relaxed(k) = job%res%energy - separate
            if (present(correlation)) then
               call electrostatic_change(potentials, system, pairs(:, k), density, job, la, correlation(k), error)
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

   subroutine release_job(job)
      type(fragments_job_t), intent(inout) :: job
      call job%fit%release()
      call job%basis%release()
   end subroutine release_job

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

   subroutine electrostatic_change(potentials, system, pair, density, job, la, change, error)
      !! With d = rho' - rho: the nuclei of each fragment in the potential of the other's d, and of the electrons
      !! J(rho_A', rho_B') - J(rho_A, rho_B) = J(d_A, rho_B') + J(rho_A, d_B)
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: pair(2)
      type(density_t), intent(in) :: density(:)
      type(fragments_job_t), intent(inout) :: job
         !! Of the pair
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(out) :: change
      type(error_t), intent(inout) :: error

      type(trc_eri_t) :: eri
      type(trc_scf_options_t) :: defaults
      real(dp), allocatable :: d(:, :), g(:, :)
      integer :: n_a, n, turn

      change = 0.0_dp
      do turn = 1, 2
         change = change + nuclei_in_change(potentials, system, pair(turn), pair(3 - turn), density(pair(turn)), error)
         if (error%has_error()) return
      end do
      n_a = system%fragment(FR_NAO, pair(1))
      n = job%basis%nao
      if (.not. job%fit%is_ready()) call eri%build(job%basis, defaults%eri_thresh)
      allocate (d(n, n), g(n, n))
      !$acc enter data create(d, g)
      do turn = 1, 2
         d = 0.0_dp
         if (turn == 1) then
            d(n_a + 1:, n_a + 1:) = density(pair(2))%correlated
         else
            d(:n_a, :n_a) = density(pair(1))%frozen
         end if
         !$acc update device(d)
         if (job%fit%is_ready()) then
            call job%fit%build(la, d, g, 1.0_dp, 0.0_dp)
         else
            ! No density screen: the result is contracted with another density.
            call eri%fock_resident(job%basis, d, g, trc_fock_options_t(j_scale=1.0_dp, k_scale=0.0_dp, density_screen=.false.))
         end if
         !$acc update self(g)
         if (turn == 1) then
            change = change + sum(g(:n_a, :n_a)*(density(pair(1))%correlated - density(pair(1))%frozen))
         else
            change = change + sum(g(n_a + 1:, n_a + 1:)*(density(pair(2))%correlated - density(pair(2))%frozen))
         end if
      end do
      !$acc exit data delete(d, g)
      if (.not. job%fit%is_ready()) call eri%release()
   end subroutine electrostatic_change

   function nuclei_in_change(potentials, system, source, target, density, error) result(energy)
      !! The nuclei of the fragment `target` in the potential of the change of `source`'s density
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: source, target
      type(density_t), intent(in) :: density
      type(error_t), intent(inout) :: error
      real(dp) :: energy
      type(trc_basis_t) :: basis
      real(dp), allocatable :: before(:), after(:), nuclei(:, :)

      energy = 0.0_dp
      associate (p => potentials(system%fragment(FR_TYPE, target)), row => system%fragment(FR_CENTRE, target))
         nuclei = system%centre(:, row + 1:row + p%n_atoms)
         call fragments_basis(potentials, system, [source], basis)
         ! Each holds the potential of the source's nuclei too, which the difference takes out.
         call trc_chelpg_potential(basis, density%frozen, nuclei, before, error)
         call trc_chelpg_potential(basis, density%correlated, nuclei, after, error)
         if (.not. error%has_error()) energy = sum(p%element*(after - before))
      end associate
      call basis%release()
   end function nuclei_in_change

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
