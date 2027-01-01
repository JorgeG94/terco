module trc_efp_density_fit
   !! A fragment's electron density as atom-centred Gaussians for `trc_efp_density`.
   !!
   !! **What is minimised**, with the charge held at the number of electrons,
   !!
   !!     sum_g [ V(g) - V_fit(g) ]^2 + w (rho - rho_fit | rho - rho_fit)
   !!
   !! over points g on scaled van der Waals spheres. The second term alone is the usual density fitting. Its error in a
   !! molecule's own Coulomb energy is of second order, but that in the energy of two molecules is of first order: with
   !! def2-universal-jkfit it is 0.9 to 1.5 kcal/mol for hydrogen bonds of 1.75 Angstrom, and more diffuse functions do
   !! not lower it. Here the same functions are held to the potential outside the molecule, which is what a neighbour
   !! feels, and the second term only settles what the points do not see.
   !!
   !! **Accuracy.** For 12 hydrogen-bonded dimers of small molecules, none used to choose the weight, the PBE0
   !! electrostatic energy is off by 0.12, 0.11, 0.08 and 0.07 kcal/mol on average at bonds of 1.75, 1.9, 2.05 and 2.3
   !! Angstrom, where it is -8 to -32, -6 to -23, -4 to -17 and -3 to -10; 0.27 at worst. Weights from 1e-2 to 1e-5 do as
   !! well; a smaller one leaves the coefficients large and the fit worse. Points deeper inside do harm: the fit then spends
   !! itself on the density near the nuclei.
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t
   use trc_chelpg, only: trc_chelpg_potential, trc_chelpg_vdw_radius
   use trc_constants, only: PI
   use trc_efp_density, only: efp_density_t, efp_density_from_fit, efp_density_charges, efp_density_point_matrix, DENSITY_LMAX
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_scf_df, only: df_jk_t
   implicit none
   private

   public :: efp_density_fit
   public :: efp_density_fit_options_t

   integer, parameter :: N_SPHERES = 5

   type :: efp_density_fit_options_t
      real(dp) :: coulomb_weight = 1.0e-3_dp
      integer :: points_per_sphere = 110
      real(dp) :: spheres(N_SPHERES) = [0.8_dp, 1.0_dp, 1.3_dp, 1.8_dp, 2.5_dp]
         !! Radii in van der Waals radii
   end type efp_density_fit_options_t

contains

   subroutine efp_density_fit(basis, density, fit, aux, lp, fitted, error, options)
      type(trc_basis_t), intent(in) :: basis
      real(dp), intent(in) :: density(basis%nao, basis%nao)
      type(df_jk_t), intent(in) :: fit
         !! Set up for `basis` and `aux`
      type(trc_basis_t), intent(in) :: aux
         !! Cartesian, on the device
      type(trc_linalg_t), intent(inout) :: lp
      type(efp_density_t), intent(out) :: fitted
      type(error_t), intent(inout) :: error
      type(efp_density_fit_options_t), intent(in), optional :: options

      type(efp_density_fit_options_t) :: opts
      real(dp), allocatable :: points(:, :), potential(:), packed(:), matrix(:, :), normal(:, :), rhs(:, :), &
                               charge(:), nuclear(:)
      real(dp) :: electrons, multiplier
      integer :: n, npt, info, i, j, g

      if (error%has_error()) return
      if (present(options)) opts = options
      if (maxval(aux%sh_l) > DENSITY_LMAX) then
         call error%set(ERROR_VALIDATION, "fragment densities: the fitting basis has functions above l = 4")
         return
      end if
      call sphere_points(basis, opts, points)
      npt = size(points, 2)
      n = aux%nao
      call trc_chelpg_potential(basis, density, points, potential, error)
      if (error%has_error()) return
      allocate (nuclear(npt), charge(n))
      do g = 1, npt
         nuclear(g) = sum([(basis%at_z(i)/norm2(points(:, g) - basis%at_r(:, i)), i=1, basis%natm)])
      end do
      potential = nuclear - potential
      charge = efp_density_charges(aux)
      electrons = sum(basis%at_z)

      allocate (packed(basis%nao*(basis%nao + 1)/2), matrix(npt, n), normal(n, n), rhs(n, 2))
      g = 0
      do i = 1, basis%nao
         do j = 1, i
            g = g + 1
            packed(g) = merge(1.0_dp, 2.0_dp, i == j)*density(i, j)
         end do
      end do
      rhs(:, 1) = 0.0_dp
      rhs(:, 2) = charge
      ! In the functions L^-1 P, orthonormal in the Coulomb metric L L^T: there the second term is a multiple of the unit
      ! matrix, and the normal equations are positive definite however dependent the fitting functions are.
      !$acc enter data copyin(packed, potential, rhs) create(matrix, normal)
      call efp_density_point_matrix(aux, npt, points, matrix)
      call lp%trsm("R", "L", "T", npt, n, 1.0_dp, fit%chol, n, matrix, npt)
      call lp%trsm("L", "L", "N", n, 1, 1.0_dp, fit%chol, n, rhs(:, 2:2), n)
      do concurrent(j=1:n, i=1:n)
         normal(i, j) = merge(opts%coulomb_weight, 0.0_dp, i == j)
      end do
      ! The Coulomb fit itself is B^T D here.
      call lp%gemv("T", size(packed), n, opts%coulomb_weight, fit%bpk, size(packed), packed, 0.0_dp, rhs)
      call lp%gemv("T", npt, n, 1.0_dp, matrix, npt, potential, 1.0_dp, rhs)
      call lp%gemm("T", "N", n, n, npt, 1.0_dp, matrix, npt, matrix, npt, 1.0_dp, normal, n)
      call lp%potrf(n, normal, n, info)
      if (info == 0) then
         call lp%trsm("L", "L", "N", n, 2, 1.0_dp, normal, n, rhs, n)
         call lp%trsm("L", "L", "T", n, 2, 1.0_dp, normal, n, rhs, n)
         call lp%trsm("L", "L", "T", n, 2, 1.0_dp, fit%chol, n, rhs, n)
      end if
      !$acc update self(rhs)
      multiplier = (electrons - dot_product(charge, rhs(:, 1)))/dot_product(charge, rhs(:, 2))
      charge = rhs(:, 1) + multiplier*rhs(:, 2)
      if (info /= 0 .or. .not. sum(abs(charge)) < huge(1.0_dp)) then
         call error%set(ERROR_VALIDATION, "fragment densities: the fit to the potential would not solve")
      else
         call efp_density_from_fit(aux, charge, fitted)
         call efp_density_point_matrix(aux, npt, points, matrix)
         !$acc enter data copyin(charge)
         call lp%gemv("N", npt, n, -1.0_dp, matrix, npt, charge, 1.0_dp, potential)
         !$acc update self(potential)
         !$acc exit data delete(charge)
         fitted%misfit = sqrt(sum(potential**2)/real(npt, dp))
      end if
      !$acc exit data delete(packed, potential, rhs, matrix, normal)
   end subroutine efp_density_fit

   subroutine sphere_points(basis, options, points)
      !! Spiral points on every sphere of every atom that are inside no other atom's sphere of the same scale
      type(trc_basis_t), intent(in) :: basis
      type(efp_density_fit_options_t), intent(in) :: options
      real(dp), allocatable, intent(out) :: points(:, :)
      real(dp), parameter :: GOLDEN = 1.6180339887498949_dp, UNKNOWN = 4.5_dp
         !! Bohr, the radius of an element without a tabulated one
      real(dp), allocatable :: radius(:), all_points(:, :)
      real(dp) :: r(3)
      real(dp) :: z, turn
      integer :: scale, a, b, i, n

      allocate (radius(basis%natm))
      do a = 1, basis%natm
         radius(a) = trc_chelpg_vdw_radius(basis%at_elem(a))
         if (radius(a) <= 0.0_dp) radius(a) = UNKNOWN
      end do
      allocate (all_points(3, basis%natm*size(options%spheres)*options%points_per_sphere))
      n = 0
      do scale = 1, size(options%spheres)
         do a = 1, basis%natm
            do i = 1, options%points_per_sphere
               z = 1.0_dp - (2.0_dp*real(i, dp) - 1.0_dp)/real(options%points_per_sphere, dp)
               turn = 2.0_dp*PI*real(i, dp)/GOLDEN
               r = basis%at_r(:, a) + options%spheres(scale)*radius(a)* &
                   [sqrt(1.0_dp - z*z)*cos(turn), sqrt(1.0_dp - z*z)*sin(turn), z]
               if (any([(b /= a .and. norm2(r - basis%at_r(:, b)) < options%spheres(scale)*radius(b), b=1, basis%natm)])) cycle
               n = n + 1
               all_points(:, n) = r
            end do
         end do
      end do
      points = all_points(:, :n)
   end subroutine sphere_points

end module trc_efp_density_fit
