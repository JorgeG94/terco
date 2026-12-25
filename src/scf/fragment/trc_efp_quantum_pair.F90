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
   end type efp_quantum_pair_options_t

contains

   subroutine efp_quantum_pair_energies(potentials, system, pairs, options, frozen, relaxed, error)
      !! `frozen(k)` and `relaxed(k)`, Hartree, of the fragments `pairs(:, k)`
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_system_t), intent(inout) :: system
      integer, intent(in) :: pairs(:, :)
      type(efp_quantum_pair_options_t), intent(in) :: options
      real(dp), intent(out) :: frozen(:), relaxed(:)
      type(error_t), intent(inout) :: error

      type(trc_linalg_t) :: la
      real(dp), allocatable :: own(:)
      real(dp) :: first, last
      logical, allocatable :: known(:)
      integer :: k, side, f, t

      frozen = 0.0_dp
      relaxed = 0.0_dp
      call check_potentials(potentials, error)
      if (error%has_error() .or. size(pairs, 2) == 0) return
      !$acc update self(system%orbitals)
      allocate (own(size(potentials)), source=0.0_dp)
      allocate (known(size(potentials)), source=.false.)
      call la%init(1)
      do k = 1, size(pairs, 2)
         do side = 1, 2
            f = pairs(side, k)
            t = system%fragment(FR_TYPE, f)
            if (known(t)) cycle
            call fragments_energy(potentials, system, [f], options, la, first, own(t), error)
            if (error%has_error()) exit
            known(t) = .true.
         end do
         if (error%has_error()) exit
         call fragments_energy(potentials, system, pairs(:, k), options, la, first, last, error)
         if (error%has_error()) exit
         associate (separate => own(system%fragment(FR_TYPE, pairs(1, k))) + own(system%fragment(FR_TYPE, pairs(2, k))))
            frozen(k) = first - separate
            relaxed(k) = last - separate
         end associate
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

   subroutine fragments_energy(potentials, system, members, options, la, first, last, error)
      !! The energy of the fragments `members` together: of their frozen orbitals, made orthogonal, and relaxed
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: members(:)
      type(efp_quantum_pair_options_t), intent(in) :: options
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(out) :: first, last
      type(error_t), intent(inout) :: error

      type(trc_basis_t) :: basis
      type(df_jk_t) :: fit
      type(trc_scf_options_t) :: scf
      type(trc_scf_result_t) :: res
      type(trc_scf_guess_t) :: guess
      character(len=:), allocatable :: who
      integer :: nocc

      first = 0.0_dp
      last = 0.0_dp
      call fragments_basis(potentials, system, members, basis)
      call fragments_orbitals(system, members, basis%nao, guess%orbitals, nocc)
      scf%verbose = .false.
      scf%df = allocated(options%fitting_basis)
      if (size(members) > 1) then
         scf%conv_energy = options%conv_energy
         scf%conv_diis = options%conv_diis
      end if
      call la%init(basis%nao)
      if (scf%df) then
         scf%incremental = .false.
         call density_fit(basis, options%fitting_basis, scf%eri_thresh, nocc, la, fit, error)
      end if
      if (.not. error%has_error()) then
         if (scf%df) then
            call trc_scf_run(basis, nocc, nocc, scf, res, guess=guess, la=la, scf_dfjk=fit)
         else
            call trc_scf_run(basis, nocc, nocc, scf, res, guess=guess, la=la)
         end if
         who = "fragment "//to_string(members(1))
         if (size(members) > 1) who = "fragments "//to_string(members(1))//" and "//to_string(members(2))
         ! The negation is true for a NaN as well
         if (.not. (res%converged .and. abs(res%energy) < huge(1.0_dp)) .or. res%n_history < 1) then
            call error%set(ERROR_VALIDATION, "quantum fragment pairs: the SCF of "//who//" did not converge "// &
                           trim(res%message))
         else
            ! The energy of an iteration is that of the density it starts from: the frozen determinant's is in the first row.
            first = res%hist_energy(1)
            last = res%energy
         end if
      end if
      if (scf%df) call fit%release()
      call basis%release()
   end subroutine fragments_energy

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
