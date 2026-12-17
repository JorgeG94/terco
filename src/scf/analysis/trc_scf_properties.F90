!
! Properties read off a converged density: the electric dipole
! moment and, for an unrestricted reference, the spin expectation <S^2>.
!
module trc_scf_properties
   !! Two one-shot observables of a converged SCF, both functions of the density matrices alone.
   !!
   !! **Dipole moment** of the SCF determinant held (an excited one under MOM):
   !! mu = sum_A Z_A R_A - sum_mn D_mn <m|r|n>, in atomic units with the origin at (0, 0, 0)
   !! (pyscf's `dip_moment` default). D is the total density, and Z_A is the nuclear charge the
   !! SCF used: zero on a ghost atom, and bare Z minus core electrons under an ECP. PCM surface
   !! charges are excluded. For a charged molecule the value depends on the origin, as in pyscf.
   !!
   !! **<S^2>** is the single-determinant value on the held orbitals (pyscf's `spin_square`):
   !! <S^2> = Sz (Sz + 1) + N_beta - Tr(D_a S D_b S), with Sz = (N_alpha - N_beta) / 2. The trace
   !! is the same for idempotent densities whichever orbitals were filled. 2S + 1 = sqrt(4 <S^2> + 1).
   !!
   !! Both work in terco's Cartesian AO space. A spherical density is moved there first
   !! (`sph_sph_to_cart`), which leaves the traces unchanged.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_integrals, only: trc_dipole_trace, trc_1e, integrals_multipole_lmax_refusal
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

      real(dp) :: electronic(3)
      integer :: c, status

      mu = 0.0_dp
      message = integrals_multipole_lmax_refusal(b)
      if (len(message) > 0) return
      call trc_dipole_trace(b, pl, [0.0_dp, 0.0_dp, 0.0_dp], dmat, electronic, status)
      if (status /= 0) then
         message = "not enough memory for the dipole integrals' scratch (status "//to_string(status)//")"
         return
      end if
      do c = 1, 3
         mu(c) = sum(at_z*at_r(c, :)) - electronic(c)
      end do
   end subroutine scf_properties_dipole_moment

   subroutine scf_properties_spin_square(b, pl, la, dmat_a, dmat_b, nelec, s2, status)
      !! <S^2> of the determinant the alpha and beta densities describe.
      type(trc_basis_t), intent(in) :: b
         !! The Cartesian basis
      type(trc_pairlist_t), intent(in) :: pl
         !! A pair list of `b`, on the device
      type(trc_linalg_t), intent(inout) :: la
         !! Initialised handles; the products run on the device in a GPU build
      real(dp), intent(in) :: dmat_a(b%nao, b%nao), dmat_b(b%nao, b%nao)
         !! Alpha and beta densities, Cartesian AO space
      integer, intent(in) :: nelec(2)
         !! Alpha and beta electron counts
      real(dp), intent(out) :: s2
      integer, intent(out) :: status
         !! Nonzero when the scratch matrices could not be allocated (`s2` is then zero)

      real(dp), allocatable :: smat(:, :), tmat(:, :), vmat(:, :), das(:, :), sdb(:, :)
      real(dp) :: sz, overlap_sum
      integer :: n

      n = b%nao
      s2 = 0.0_dp
      ! No overlap-only entry exists (the S/T/V kernel is one fused launch) and the SCF result does not keep S, so T and V
      ! are made and dropped; the scratch is five n^2 arrays at most, allocated here so that a failure is reported.
      allocate (smat(n, n), stat=status)
      if (status /= 0) return
      allocate (tmat(n, n), stat=status)
      if (status /= 0) return
      allocate (vmat(n, n), stat=status)
      if (status /= 0) return
      !$acc enter data create(smat, tmat, vmat)
      call trc_1e(b, pl, smat, tmat, vmat)
      !$acc exit data delete(tmat, vmat)
      deallocate (tmat, vmat)
      allocate (das(n, n), stat=status)
      if (status == 0) allocate (sdb(n, n), stat=status)
      if (status /= 0) then
         !$acc exit data delete(smat)
         return
      end if
      !$acc enter data copyin(dmat_a, dmat_b) create(das, sdb)
      ! Tr(Da S Db S) = sum_ij (Da S)_ij (S Db)_ij, every matrix symmetric.
      call la%gemm_mat(dmat_a, smat, das)
      call la%gemm_mat(smat, dmat_b, sdb)
      overlap_sum = la%dot_2d(das, sdb)
      !$acc exit data delete(smat, dmat_a, dmat_b, das, sdb)
      sz = 0.5_dp*real(nelec(1) - nelec(2), dp)
      s2 = sz*(sz + 1.0_dp) + real(nelec(2), dp) - overlap_sum
      deallocate (smat, das, sdb)
   end subroutine scf_properties_spin_square

   pure function scf_properties_multiplicity(s2) result(multiplicity)
      !! 2S + 1 = sqrt(4 <S^2> + 1), the multiplicity a given <S^2> implies (pyscf's second `spin_square` value).
      real(dp), intent(in) :: s2
      real(dp) :: multiplicity
      multiplicity = sqrt(max(4.0_dp*s2 + 1.0_dp, 0.0_dp))
   end function scf_properties_multiplicity

end module trc_scf_properties
