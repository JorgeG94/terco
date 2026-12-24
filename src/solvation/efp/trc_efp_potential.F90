module trc_efp_potential
   !! One effective fragment potential (EFP2) in memory: what a MAKEFP calculation gives and an interaction energy uses.
   !! Atomic units throughout. `trc_efp_read` fills one from a `.efp` file.
   !!
   !! The orbital coefficients are over this build's Cartesian functions, in its component order and normalisation, and the
   !! contraction coefficients multiply x^i y^j z^k exp(-a r^2) as they stand.
   use pic_types, only: dp
   use trc_ao_norm, only: ao_norm_vector, TRC_AO_NORM_UNIT
   use trc_cart, only: cart_ncart_of
   use trc_cart_perm, only: cart_perm_powers
   implicit none
   private

   public :: trc_efp_potential_t
   public :: efp_potential_ao_order
   public :: EFP_LMAX, EFP_MAX_CART, N_DIPQUAD, N_QUADQUAD, N_QUADRUPOLE, N_OCTUPOLE

   integer, parameter :: EFP_LMAX = 3
      !! Highest angular momentum of a projection basis, in every build: the integrals of the interaction are generic
      !! routines, so TERCO_LMAX does not enter
   integer, parameter :: EFP_MAX_CART = (EFP_LMAX + 1)*(EFP_LMAX + 2)/2
   integer, parameter :: N_QUADRUPOLE = 6
   integer, parameter :: N_OCTUPOLE = 10
   integer, parameter :: N_DIPQUAD = 27
   integer, parameter :: N_QUADQUAD = 81

   type :: trc_efp_potential_t
      !! A part the potential lacks has its `has_` flag down, and the terms that need it are left out of an energy.
      character(len=:), allocatable :: name
      integer :: n_atoms = 0
         !! The first `n_atoms` expansion points are the atoms
      integer :: n_points = 0
      integer :: n_lmo = 0
      integer :: n_freq = 0
      integer :: n_shells = 0
      integer :: nao = 0
      integer :: n_occ = 0
         !! Occupied canonical orbitals, core included
      integer :: n_mo = 0
      integer, allocatable :: element(:)
         !! (n_atoms) atomic numbers
      real(dp), allocatable :: valence(:)
         !! (n_atoms) nuclear charge less two for each core orbital
      real(dp), allocatable :: points(:, :)
         !! (3, n_points)
      real(dp), allocatable :: electronic(:), nuclear(:)
         !! (n_points) the monopole's two parts
      real(dp), allocatable :: dipole(:, :), quadrupole(:, :), octupole(:, :)
         !! (3 | 6 | 10, n_points): X Y Z; XX YY ZZ XY XZ YZ; XXX YYY ZZZ XXY XXZ XYY YYZ XZZ YZZ XYZ, not traceless
      real(dp), allocatable :: screen(:)
         !! (n_points) exponents of the charge penetration (SCREEN2)
      real(dp), allocatable :: static_points(:, :), static_pol(:, :, :)
         !! (3, n_lmo), (3, 3, n_lmo): static polarisabilities, (dipole, field)
      real(dp), allocatable :: centroid(:, :)
         !! (3, n_lmo) where the dynamic polarisabilities sit
      real(dp), allocatable :: dynamic_pol(:, :, :, :)
         !! (3, 3, n_lmo, n_freq), (dipole, field)
      real(dp), allocatable :: dipquad(:, :, :)
         !! (27, n_lmo, n_freq): element (i, j, k), i the dipole, in slot 9 (i-1) + 3 (j-1) + k
      real(dp), allocatable :: quadquad(:, :, :)
         !! (81, n_lmo, n_freq): element (i, j, k, l) in slot 27 (i-1) + 9 (j-1) + 3 (k-1) + l
      integer, allocatable :: sh_atom(:), sh_l(:), sh_np(:), sh_ao(:)
         !! (n_shells); `sh_ao` is a shell's first function
      real(dp), allocatable :: sh_e(:, :), sh_c(:, :)
         !! (maximum of sh_np, n_shells)
      real(dp), allocatable :: orbitals(:, :), fock(:, :)
         !! (nao, n_lmo) localised valence orbitals and (n_lmo, n_lmo) their Fock matrix
      real(dp), allocatable :: canonical(:, :), energy(:)
         !! (nao, n_mo) occupied orbitals first, and the (n_occ) occupied orbitals' energies
      logical :: has_screen = .false.
      logical :: has_static = .false.
      logical :: has_dynamic = .false.
      logical :: has_dipquad = .false.
      logical :: has_quadquad = .false.
      logical :: has_overlap = .false.
         !! Basis, localised orbitals and Fock matrix
      logical :: has_transfer = .false.
         !! Basis, canonical orbitals and energies
   end type trc_efp_potential_t

contains

   subroutine efp_potential_ao_order(nshell, l, nao, order, norm)
      !! `order(i)` is the function of this build that a GAMESS file lists as its i-th, and `norm` (in this build's order)
      !! the factor that takes its coefficient to a component normalised by itself
      integer, intent(in) :: nshell
      integer, intent(in) :: l(nshell)
      integer, intent(in) :: nao
      integer, allocatable, intent(out) :: order(:)
      real(dp), allocatable, intent(out) :: norm(:)
      integer, parameter :: N_COMPONENTS = 20   ! of s, p, d and f together
      integer, parameter :: POWERS(3, N_COMPONENTS) = reshape([ &
                                                    0, 0, 0, &
                                                    1, 0, 0, 0, 1, 0, 0, 0, 1, &
                                                    2, 0, 0, 0, 2, 0, 0, 0, 2, 1, 1, 0, 1, 0, 1, 0, 1, 1, &
                                                    3, 0, 0, 0, 3, 0, 0, 0, 3, 2, 1, 0, 2, 0, 1, 1, 2, 0, 0, 2, 1, &
                                                    1, 0, 2, 0, 1, 2, 1, 1, 1], [3, N_COMPONENTS])
      integer, parameter :: FIRST(0:EFP_LMAX) = [0, 1, 4, 10]
      integer, allocatable :: offset(:)
      real(dp), allocatable :: scale(:)
      integer :: s, i, ic, base, px, py, pz

      allocate (order(nao), offset(nshell), scale(nao))
      base = 0
      do s = 1, nshell
         offset(s) = base + 1
         do i = 1, cart_ncart_of(l(s))
            do ic = 0, cart_ncart_of(l(s)) - 1
               call cart_perm_powers(l(s), ic, px, py, pz)
               if (all(POWERS(:, FIRST(l(s)) + i) == [px, py, pz])) order(base + i) = base + ic + 1
            end do
         end do
         base = base + cart_ncart_of(l(s))
      end do
      call ao_norm_vector(nshell, l, offset, nao, TRC_AO_NORM_UNIT, scale)
      norm = 1.0_dp/scale
   end subroutine efp_potential_ao_order

end module trc_efp_potential
