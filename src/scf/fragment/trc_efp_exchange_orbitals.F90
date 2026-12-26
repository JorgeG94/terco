module trc_efp_exchange_orbitals
   !! What the refined exchange repulsion of `trc_efp_energy` needs of one molecule: its localised valence orbitals and what
   !! the molecule's Hartree-Fock operator makes of them.
   !!
   !! The operator is H + J - K/2 of the molecule's own density, whatever functional the orbitals are from, because the
   !! energy of an antisymmetrised product of the molecules is that of Hartree-Fock theory. F |i> is expressed in the
   !! molecule's own basis, S^-1 F c_i: one more set of orbital coefficients, that turns with the molecule, so that a pair
   !! takes one-electron overlaps only. Projecting F |i> on the occupied orbitals instead, as EFP2 does with its Fock
   !! matrix, assumes that they are its eigenfunctions.
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_efp_potential, only: trc_efp_potential_t, N_QUADRUPOLE, N_OCTUPOLE
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_integrals, only: trc_1e
   use trc_linalg, only: trc_linalg_t
   use trc_localize, only: trc_localize_options_t, trc_lmo_t, trc_localize_boys
   use trc_scf_df, only: df_jk_t
   use trc_scf_settings, only: trc_scf_result_t
   implicit none
   private

   public :: efp_exchange_orbitals

   real(dp), parameter :: PAIR_THRESHOLD = 1.0e-14_dp
      !! Overlap bound under which a shell pair's one-electron integrals are dropped

contains

   subroutine efp_exchange_orbitals(potential, basis, scf, fit, la, carrier, error)
      !! `carrier` is `potential` with nothing but what `efp_charges_t%exchange` lists
      type(trc_efp_potential_t), intent(in) :: potential
      type(trc_basis_t), intent(in) :: basis
         !! The potential's, on the device
      type(trc_scf_result_t), intent(in) :: scf
      type(df_jk_t), intent(inout) :: fit
         !! Set up for `basis`
      type(trc_linalg_t), intent(inout) :: la
      type(trc_efp_potential_t), intent(out) :: carrier
      type(error_t), intent(inout) :: error

      type(trc_localize_options_t) :: options
      type(trc_lmo_t) :: lmo
      real(dp), allocatable :: transformed(:, :)
      integer :: n

      if (error%has_error()) return
      call trc_localize_boys(basis, la, scf, potential%n_occ, options, lmo)
      if (lmo%err%has_error()) then
         error = lmo%err
         return
      end if
      n = lmo%nlmo
      allocate (transformed(basis%nao, n))
      call apply_operator(basis, fit, la, scf%dmat(:, :, 1), n, lmo%coefficients, transformed, error)
      if (error%has_error()) return

      carrier%name = potential%name
      carrier%n_atoms = potential%n_atoms
      carrier%element = potential%element
      carrier%valence = potential%valence
      carrier%n_points = potential%n_atoms
      carrier%points = potential%points(:, :potential%n_atoms)
      allocate (carrier%electronic(carrier%n_points), carrier%nuclear(carrier%n_points), source=0.0_dp)
      allocate (carrier%dipole(3, carrier%n_points), carrier%quadrupole(N_QUADRUPOLE, carrier%n_points), &
                carrier%octupole(N_OCTUPOLE, carrier%n_points), source=0.0_dp)
      carrier%n_shells = potential%n_shells
      carrier%nao = potential%nao
      carrier%sh_atom = potential%sh_atom
      carrier%sh_l = potential%sh_l
      carrier%sh_np = potential%sh_np
      carrier%sh_ao = potential%sh_ao
      carrier%sh_e = potential%sh_e
      carrier%sh_c = potential%sh_c
      carrier%n_lmo = 2*n
      carrier%orbitals = reshape([lmo%coefficients, transformed], [basis%nao, 2*n])
      carrier%static_points = reshape([lmo%centroid, lmo%centroid], [3, 2*n])
      ! The placed system has a tensor and a Fock matrix with every orbital; the exchange uses neither.
      allocate (carrier%static_pol(3, 3, 2*n), carrier%fock(2*n, 2*n), source=0.0_dp)
      carrier%has_static = .true.
      carrier%has_overlap = .true.
   end subroutine efp_exchange_orbitals

   subroutine apply_operator(basis, fit, la, density, n, orbitals, transformed, error)
      !! S^-1 (H + J[D] - K[D]/2) c for n orbitals c
      type(trc_basis_t), intent(in) :: basis
      type(df_jk_t), intent(inout) :: fit
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: density(basis%nao, basis%nao)
      integer, intent(in) :: n
      real(dp), intent(in) :: orbitals(basis%nao, n)
      real(dp), intent(out) :: transformed(basis%nao, n)
      type(error_t), intent(inout) :: error
      type(trc_pairlist_t) :: list
      real(dp), allocatable :: overlap(:, :), core(:, :), nuclear(:, :), two_electron(:, :)
      integer :: nao, info

      nao = basis%nao
      allocate (overlap(nao, nao), core(nao, nao), nuclear(nao, nao), two_electron(nao, nao))
      call list%build(basis, PAIR_THRESHOLD)
      call list%to_device()
      call trc_1e(basis, list, overlap, core, nuclear)
      call list%release()
      core = core + nuclear
      !$acc enter data copyin(overlap, core, density, orbitals) create(two_electron, transformed)
      call fit%build(la, density, two_electron, 1.0_dp, 1.0_dp)
      call la%gemm("N", "N", nao, n, nao, 1.0_dp, core, nao, orbitals, nao, 0.0_dp, transformed, nao)
      call la%gemm("N", "N", nao, n, nao, 1.0_dp, two_electron, nao, orbitals, nao, 1.0_dp, transformed, nao)
      call la%potrf(nao, overlap, nao, info)
      if (info == 0) then
         call la%trsm("L", "L", "N", nao, n, 1.0_dp, overlap, nao, transformed, nao)
         call la%trsm("L", "L", "T", nao, n, 1.0_dp, overlap, nao, transformed, nao)
      end if
      !$acc update self(transformed)
      !$acc exit data delete(overlap, core, density, orbitals, two_electron, transformed)
      if (info /= 0 .or. .not. sum(abs(transformed)) < huge(1.0_dp)) then
         call error%set(ERROR_VALIDATION, "fragment exchange: the basis of a potential is linearly dependent")
      end if
   end subroutine apply_operator

end module trc_efp_exchange_orbitals
