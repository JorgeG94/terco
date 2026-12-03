!
! Ground-state properties read off a converged density: the electric dipole
! moment and, for an unrestricted reference, the spin expectation <S^2>.
!
module trc_scf_properties
   !! Two one-shot observables of a converged SCF, both functions of the
   !! density matrices alone.
   !!
   !! **Dipole moment.** mu = sum_A Z_A R_A - sum_{mn} D_mn <m|r|n>, atomic
   !! units, origin at (0, 0, 0) (pyscf's `dip_moment` default). `D` is the
   !! TOTAL density (alpha plus beta), `Z_A` the nuclear charge the SCF used:
   !! zero on a ghost atom, and the bare Z minus the core electrons on an atom
   !! that carries an effective core potential, which is what the valence-only
   !! density neutralises. The solvent's apparent surface charges are not part
   !! of it: a PCM run reports the polarised solute's own dipole. For a
   !! charged molecule the value depends on the origin, as it does in pyscf.
   !!
   !! **<S^2>.** The single-determinant value on the held orbitals, pyscf's
   !! `spin_square`:
   !!
   !!     <S^2> = Sz (Sz + 1) + N_beta - sum_{i in alpha, j in beta} |<i|j>|^2
   !!
   !! with Sz = (N_alpha - N_beta) / 2 and the sum over the occupied overlaps
   !! written as Tr(D_a S D_b S), which is the same number for idempotent
   !! densities and does not care which orbitals an SCF with a maximum-overlap
   !! or fixed occupation chose to fill. 2S + 1 follows from it as
   !! sqrt(4 <S^2> + 1), as pyscf reports it.
   !!
   !! Both routines work in terco's Cartesian AO space: a caller holding a
   !! spherical density moves it there first (`sph_sph_to_cart`), which keeps
   !! the traces unchanged (Tr(T D T^T M) = Tr(D T^T M T)).
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_integrals, only: trc_multipoles, trc_1e, TRC_NMULT, integrals_multipole_lmax_refusal
   use trc_linalg, only: trc_linalg_t
   implicit none
   private

   public :: scf_properties_dipole_moment, scf_properties_spin_square, scf_properties_multiplicity

contains

   subroutine scf_properties_dipole_moment(b, pl, dmat, at_z, at_r, mu, message)
      !! The dipole moment of the density `dmat` and the nuclei, atomic units. On a refusal `mu` is zero and `message`
      !! says why (the dipole integrals stop at d shells); otherwise `message` is empty.
      type(trc_basis_t), intent(in) :: b
         !! The Cartesian basis, its centres in the frame of `at_r`
      type(trc_pairlist_t), intent(in) :: pl
         !! A pair list of `b`, on the device
      real(dp), intent(in) :: dmat(b%nao, b%nao)
         !! Total (alpha plus beta) density, Cartesian AO space
      real(dp), intent(in) :: at_z(:)
         !! (natm) nuclear charges the SCF used: 0 on a ghost, Z minus the core on an ECP atom
      real(dp), intent(in) :: at_r(:, :)
         !! (3, natm) nuclear positions, Bohr
      real(dp), intent(out) :: mu(3)
      character(len=:), allocatable, intent(out) :: message

      real(dp), allocatable :: mmat(:, :, :)
      integer :: c

      mu = 0.0_dp
      message = integrals_multipole_lmax_refusal(b)
      if (len(message) > 0) return
      allocate (mmat(b%nao, b%nao, TRC_NMULT))
      !$acc enter data create(mmat)
      call trc_multipoles(b, pl, [0.0_dp, 0.0_dp, 0.0_dp], mmat)
      !$acc update self(mmat)
      !$acc exit data delete(mmat)
      do c = 1, 3
         mu(c) = sum(at_z*at_r(c, :)) - sum(dmat*mmat(:, :, c))
      end do
      deallocate (mmat)
   end subroutine scf_properties_dipole_moment

   subroutine scf_properties_spin_square(b, pl, la, dmat_a, dmat_b, nalpha, nbeta, s2)
      !! <S^2> of the determinant the alpha and beta densities describe.
      type(trc_basis_t), intent(in) :: b
         !! The Cartesian basis
      type(trc_pairlist_t), intent(in) :: pl
         !! A pair list of `b`, on the device
      type(trc_linalg_t), intent(inout) :: la
         !! Initialised handles; the products run on the device in a GPU build
      real(dp), intent(in) :: dmat_a(b%nao, b%nao), dmat_b(b%nao, b%nao)
         !! Alpha and beta densities, Cartesian AO space
      integer, intent(in) :: nalpha, nbeta
      real(dp), intent(out) :: s2

      real(dp), allocatable :: smat(:, :), tmat(:, :), vmat(:, :), das(:, :), sdb(:, :)
      real(dp) :: sz, overlap_sum
      integer :: n

      n = b%nao
      allocate (smat(n, n), tmat(n, n), vmat(n, n), das(n, n), sdb(n, n))
      !$acc enter data create(smat, tmat, vmat)
      call trc_1e(b, pl, smat, tmat, vmat)
      !$acc exit data delete(tmat, vmat)
      !$acc enter data copyin(dmat_a, dmat_b) create(das, sdb)
      ! Tr(Da S Db S) = sum_ij (Da S)_ij (S Db)_ij, every matrix symmetric.
      call la%gemm_mat(dmat_a, smat, das)
      call la%gemm_mat(smat, dmat_b, sdb)
      overlap_sum = la%dot_2d(das, sdb)
      !$acc exit data delete(smat, dmat_a, dmat_b, das, sdb)
      sz = 0.5_dp*real(nalpha - nbeta, dp)
      s2 = sz*(sz + 1.0_dp) + real(nbeta, dp) - overlap_sum
      deallocate (smat, tmat, vmat, das, sdb)
   end subroutine scf_properties_spin_square

   pure function scf_properties_multiplicity(s2) result(multiplicity)
      !! 2S + 1 = sqrt(4 <S^2> + 1), the multiplicity a given <S^2> implies (pyscf's second `spin_square` value).
      real(dp), intent(in) :: s2
      real(dp) :: multiplicity
      multiplicity = sqrt(max(4.0_dp*s2 + 1.0_dp, 0.0_dp))
   end function scf_properties_multiplicity

end module trc_scf_properties
