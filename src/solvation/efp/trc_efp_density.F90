!
! The electrostatic energy of fragments whose charge densities are fitted with Gaussians.
!
#include "inc/trc_dc_index.inc"

module trc_efp_density
   !! Fragments as smooth charge densities in place of expansion points.
   !!
   !! Multipoles have no charge penetration: at a hydrogen bond they miss several kcal/mol, which EFP2 puts back with a
   !! fitted exponent for each point. Here the electrons of a fragment are a sum of atom-centred Gaussians, the
   !! density-fitting expansion of its density, and the energy of two fragments is the Coulomb energy of their two charge
   !! distributions: exact but for the fit, at any distance, and still only a sum over pairs of sites. No integral over
   !! orbitals is left, so the cost of a fragment pair does not depend on the orbital basis.
   !!
   !! **Form.** A site is one primitive exponent of one shell on an atom, with coefficients of the Hermite Gaussians
   !! (d/dx)^t (d/dy)^u (d/dz)^v exp(-a r^2) up to t + u + v = l. Two of them interact through one tensor of derivatives of
   !! the Boys function. A nucleus is a site as well, of a charge so tight that it is a point (`NUCLEUS`), and the electrons
   !! count as negative: one kernel gives all four parts of the energy, whose large terms cancel inside the item.
   !!
   !! **Launches.** The item is one site of the first fragment of a pair against all sites of the second, over all pairs
   !! in one flat launch.
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t
   use trc_boys, only: BOYS_MMAX, boys_table, BOYS_NCHEB, BOYS_NGRID, BOYS_TMAX, BOYS_DT, BOYS_DTINV, boys_init
   use trc_cart, only: cart_ncart_of
   use trc_cart_perm, only: cart_perm_powers
   use trc_constants, only: PI
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_system, only: efp_system_superpose
   use trc_error, only: error_t, ERROR_VALIDATION
   implicit none
   private

   public :: efp_density_t, efp_density_system_t, efp_charges_t
   public :: efp_density_from_fit, efp_density_charges
   public :: efp_density_place
   public :: efp_density_energies
   public :: efp_density_point_matrix
   public :: DENSITY_LMAX, N_HERMITE

   integer, parameter :: DENSITY_LMAX = 4
      !! Highest l of a fitting shell: g functions of the universal fitting bases
   integer, parameter :: N_HERMITE = (DENSITY_LMAX + 1)*(DENSITY_LMAX + 2)*(DENSITY_LMAX + 3)/6
   integer, parameter :: N_TENSOR = (2*DENSITY_LMAX + 1)*(2*DENSITY_LMAX + 2)*(2*DENSITY_LMAX + 3)/6
   real(dp), parameter :: NUCLEUS = 1.0e10_dp
      !! 1/Bohr^2. A nucleus' exponent: at 1 Bohr from a point charge's potential by exp(-1e10)
   integer, parameter :: ST_X = 1, ST_EXPONENT = 4, N_ST = 4

   type :: efp_density_t
      !! One fragment's charge density in the frame of its potential
      integer :: n_atoms = 0
      integer :: n_sites = 0
      real(dp), allocatable :: points(:, :)
         !! (3, n_atoms) Bohr
      integer, allocatable :: atom(:), rank(:)
         !! (n_sites)
      real(dp), allocatable :: exponent(:)
      real(dp), allocatable :: hermite(:, :)
         !! (N_HERMITE, n_sites) by t + u + v, then descending t, then descending u; electrons negative
      real(dp) :: misfit = 0.0_dp
         !! Hartree/e, the root mean square error of the potential outside the molecule (`trc_efp_density_fit`)
   end type efp_density_t

   type :: efp_charges_t
      !! What `trc_efp_energy` takes from an SCF of every potential's molecule: for the electrostatics its density, in place of
      !! the potentials' own multipoles and screening, and for the refined energy its orbitals
      type(trc_efp_potential_t), allocatable :: potentials(:)
         !! With that density's multipoles, for fragments far apart
      type(efp_density_t), allocatable :: densities(:)
      type(trc_efp_potential_t), allocatable :: exchange(:)
         !! Only the basis, the valence charges and 2 n localised functions for n valence orbitals: these, then what the
         !! molecule's Hartree-Fock operator makes of each (`efp_pair_operator_exchange`)
   end type efp_charges_t

   type :: efp_density_system_t
      !! Many placed fragments, on the device between `efp_density_place` and `release`
      integer :: n_fragments = 0
      integer :: n_sites = 0
      logical :: mapped = .false.
      integer, allocatable :: first(:)
         !! (n_fragments + 1) sites before a fragment's
      integer, allocatable :: rank(:)
      real(dp), allocatable :: site(:, :), hermite(:, :)
         !! (N_ST | N_HERMITE, n_sites)
   contains
      procedure :: release => density_system_release
   end type efp_density_system_t

contains

   subroutine density_system_release(this)
      class(efp_density_system_t), intent(inout) :: this
      if (.not. this%mapped) return
      !$acc exit data delete(this%first, this%rank, this%site, this%hermite)
      this%mapped = .false.
      deallocate (this%first, this%rank, this%site, this%hermite)
      this%n_fragments = 0
   end subroutine density_system_release

   ! ------------------------------------------------------------------------------------------ from fitting functions

   pure function hermite_index(t, u, v) result(at)
      !! The slot of (t, u, v): by order, then descending t, then descending u
      !$acc routine seq
      integer, intent(in) :: t, u, v
      integer :: at, n
      n = t + u + v
      at = n*(n + 1)*(n + 2)/6 + (n - t)*(n - t + 1)/2 + v + 1
   end function hermite_index

   pure subroutine power_to_hermite(l, a, e)
      !! x^i exp(-a x^2) = sum_t e(t, i) (d/dx)^t exp(-a x^2) with d the derivative by the centre, i up to l
      !$acc routine seq
      integer, intent(in) :: l
      real(dp), intent(in) :: a
      real(dp), intent(out) :: e(0:DENSITY_LMAX, 0:DENSITY_LMAX)
      integer :: i, t
      e = 0.0_dp
      e(0, 0) = 1.0_dp
      do i = 0, l - 1
         do t = 0, i
            e(t + 1, i + 1) = e(t + 1, i + 1) + e(t, i)*0.5_dp/a
            if (t > 0) e(t - 1, i + 1) = e(t - 1, i + 1) + real(t, dp)*e(t, i)
         end do
      end do
   end subroutine power_to_hermite

   subroutine efp_density_from_fit(aux, coefficient, density)
      !! The sites of the electrons sum_P coefficient(P) P and of the nuclei. `aux` is host data here.
      type(trc_basis_t), intent(in) :: aux
      real(dp), intent(in) :: coefficient(aux%nao)
      type(efp_density_t), intent(out) :: density
      real(dp) :: e(0:DENSITY_LMAX, 0:DENSITY_LMAX)
      real(dp) :: factor
      integer :: s, k, n, l, m, px, py, pz, t, u, v, at

      density%n_atoms = aux%natm
      density%points = aux%at_r(:, :aux%natm)
      n = aux%natm + sum(aux%sh_np(:aux%nshell))
      density%n_sites = n
      allocate (density%atom(n), density%rank(n), density%exponent(n), density%hermite(N_HERMITE, n))
      density%hermite = 0.0_dp
      do n = 1, aux%natm
         density%atom(n) = n
         density%rank(n) = 0
         density%exponent(n) = NUCLEUS
         density%hermite(1, n) = aux%at_z(n)*(NUCLEUS/PI)**1.5_dp
      end do
      n = aux%natm
      do s = 1, aux%nshell
         l = aux%sh_l(s)
         do k = 1, aux%sh_np(s)
            n = n + 1
            density%atom(n) = aux%sh_at(s)
            density%rank(n) = l
            density%exponent(n) = aux%sh_e(k, s)
            call power_to_hermite(l, aux%sh_e(k, s), e)
            do m = 0, cart_ncart_of(l) - 1
               call cart_perm_powers(l, m, px, py, pz)
               factor = -aux%sh_c(k, s)*coefficient(aux%sh_ao(s) + m)
               do t = 0, px
                  do u = 0, py
                     do v = 0, pz
                        at = hermite_index(t, u, v)
                        density%hermite(at, n) = density%hermite(at, n) + factor*e(t, px)*e(u, py)*e(v, pz)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine efp_density_from_fit

   pure function efp_density_charges(aux) result(charge)
      !! The integral of every fitting function
      type(trc_basis_t), intent(in) :: aux
      real(dp) :: charge(aux%nao)
      real(dp) :: e(0:DENSITY_LMAX, 0:DENSITY_LMAX)
      integer :: s, k, m, px, py, pz
      charge = 0.0_dp
      do s = 1, aux%nshell
         do k = 1, aux%sh_np(s)
            call power_to_hermite(aux%sh_l(s), aux%sh_e(k, s), e)
            do m = 0, cart_ncart_of(aux%sh_l(s)) - 1
               call cart_perm_powers(aux%sh_l(s), m, px, py, pz)
               associate (q => charge(aux%sh_ao(s) + m))
                  q = q + aux%sh_c(k, s)*e(0, px)*e(0, py)*e(0, pz)*(PI/aux%sh_e(k, s))**1.5_dp
               end associate
            end do
         end do
      end do
   end function efp_density_charges

   ! --------------------------------------------------------------------------------------------------- placement

   subroutine efp_density_place(densities, type_of, coordinates, system, error, best_fit)
      !! Fragment f is `densities(type_of(f))`, moved onto its atoms in `coordinates`, which come fragment by fragment
      type(efp_density_t), intent(in) :: densities(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: coordinates(:, :)
      type(efp_density_system_t), intent(inout) :: system
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: best_fit
      real(dp) :: rotation(3, 3), shift(3)
      real(dp) :: misfit
      integer :: f, at, n, s
      logical :: fit

      if (error%has_error()) return
      fit = .false.
      if (present(best_fit)) fit = best_fit
      if (sum(densities(type_of)%n_atoms) /= size(coordinates, 2)) then
         call error%set(ERROR_VALIDATION, "fragment densities: the coordinates are not those of the fragments' atoms")
         return
      end if
      system%n_fragments = size(type_of)
      allocate (system%first(size(type_of) + 1))
      system%first(1) = 0
      do f = 1, size(type_of)
         system%first(f + 1) = system%first(f) + densities(type_of(f))%n_sites
      end do
      system%n_sites = system%first(size(type_of) + 1)
      allocate (system%rank(system%n_sites), system%site(N_ST, system%n_sites), system%hermite(N_HERMITE, system%n_sites))
      at = 0
      n = 0
      do f = 1, size(type_of)
         associate (d => densities(type_of(f)))
            call efp_system_superpose(d%points, coordinates(:, at + 1:at + d%n_atoms), fit, rotation, shift, misfit, error)
            if (error%has_error()) exit
            do s = 1, d%n_sites
               n = n + 1
               system%rank(n) = d%rank(s)
               system%site(ST_X:ST_X + 2, n) = matmul(rotation, d%points(:, d%atom(s))) + shift
               system%site(ST_EXPONENT, n) = d%exponent(s)
               call turn_hermite(d%rank(s), rotation, d%hermite(:, s), system%hermite(:, n))
            end do
            at = at + d%n_atoms
         end associate
      end do
      if (error%has_error()) then
         deallocate (system%first, system%rank, system%site, system%hermite)
         return
      end if
      !$acc enter data copyin(system)
      !$acc enter data copyin(system%first, system%rank, system%site, system%hermite)
      system%mapped = .true.
   end subroutine efp_density_place

   pure subroutine turn_hermite(l, rotation, own, placed)
      !! A derivative along an axis of the fragment is the sum of those along the axes in space times that axis' components,
      !! so (t, u, v) becomes a product of t + u + v such sums.
      integer, intent(in) :: l
      real(dp), intent(in) :: rotation(3, 3)
      real(dp), intent(in) :: own(N_HERMITE)
      real(dp), intent(out) :: placed(N_HERMITE)
      real(dp) :: product(N_HERMITE), next(N_HERMITE)
      integer :: t, u, v, n, step, axis, x, y, z, order

      placed = 0.0_dp
      do n = 0, l
         do t = n, 0, -1
            do u = n - t, 0, -1
               v = n - t - u
               if (abs(own(hermite_index(t, u, v))) <= 0.0_dp) cycle
               product = 0.0_dp
               product(1) = own(hermite_index(t, u, v))
               do step = 1, n
                  axis = merge(1, merge(2, 3, step <= t + u), step <= t)
                  next = 0.0_dp
                  order = step - 1
                  do x = order, 0, -1
                     do y = order - x, 0, -1
                        z = order - x - y
                        associate (value => product(hermite_index(x, y, z)))
                           next(hermite_index(x + 1, y, z)) = next(hermite_index(x + 1, y, z)) + rotation(1, axis)*value
                           next(hermite_index(x, y + 1, z)) = next(hermite_index(x, y + 1, z)) + rotation(2, axis)*value
                           next(hermite_index(x, y, z + 1)) = next(hermite_index(x, y, z + 1)) + rotation(3, axis)*value
                        end associate
                     end do
                  end do
                  product = next
               end do
               placed = placed + product
            end do
         end do
      end do
   end subroutine turn_hermite

   ! ------------------------------------------------------------------------------------------------------ energies

   subroutine efp_density_energies(system, pairs, energy)
      !! The electrostatic energy, Hartree, of each pair `pairs(:, k)` of fragments
      type(efp_density_system_t), intent(in) :: system
      integer, intent(in) :: pairs(:, :)
      real(dp), intent(out) :: energy(:)
      integer, allocatable :: task(:, :)
      integer :: k, s, n

      energy = 0.0_dp
      if (size(pairs, 2) == 0) return
      n = 0
      do k = 1, size(pairs, 2)
         n = n + system%first(pairs(1, k) + 1) - system%first(pairs(1, k))
      end do
      allocate (task(2, n))
      n = 0
      do k = 1, size(pairs, 2)
         do s = system%first(pairs(1, k)) + 1, system%first(pairs(1, k) + 1)
            n = n + 1
            task(:, n) = [s, k]
         end do
      end do
      call boys_init()
      call energy_launch(n, task, size(pairs, 2), pairs, system%n_fragments, system%first, system%n_sites, system%rank, &
                         system%site, system%hermite, energy)
   end subroutine efp_density_energies

   subroutine energy_launch(n_task, task, n_pairs, pairs, n_fragments, first, n, rank, site, hermite, energy)
      integer, intent(in) :: n_task, n_pairs, n_fragments, n
      integer, intent(in) :: task(2, n_task), pairs(2, n_pairs), first(n_fragments + 1), rank(n)
      real(dp), intent(in) :: site(N_ST, n), hermite(N_HERMITE, n)
      real(dp), intent(inout) :: energy(n_pairs)
      integer :: t
      !$acc enter data copyin(task, pairs, energy)
      do concurrent(t=1:n_task)
         call energy_item(TRC_DC_INDEX(t), n_task, task, n_pairs, pairs, n_fragments, first, n, rank, site, hermite, energy)
      end do
      !$acc update self(energy)
      !$acc exit data delete(task, pairs, energy)
   end subroutine energy_launch

   pure subroutine energy_item(i, n_task, task, n_pairs, pairs, n_fragments, first, n, rank, site, hermite, energy)
      !! One site against all of the pair's second fragment
      !$acc routine seq
      integer, intent(in) :: i, n_task, n_pairs, n_fragments, n
      integer, intent(in) :: task(2, n_task), pairs(2, n_pairs), first(n_fragments + 1), rank(n)
      real(dp), intent(in) :: site(N_ST, n), hermite(N_HERMITE, n)
      real(dp), intent(inout) :: energy(n_pairs)
      real(dp) :: tensor(N_TENSOR), r(3)
      real(dp) :: total, inner, sign, a, b
      integer :: s, other, pair, t, u, v, x, y, z, m, k

      s = task(1, i)
      pair = task(2, i)
      a = site(ST_EXPONENT, s)
      total = 0.0_dp
      do other = first(pairs(2, pair)) + 1, first(pairs(2, pair) + 1)
         b = site(ST_EXPONENT, other)
         r(1) = site(ST_X, s) - site(ST_X, other)
         r(2) = site(ST_X + 1, s) - site(ST_X + 1, other)
         r(3) = site(ST_X + 2, s) - site(ST_X + 2, other)
         call coulomb_tensor(rank(s) + rank(other), a*b/(a + b), r, tensor)
         ! The derivative by the second centre is minus that by the first.
         k = 0
         do m = 0, rank(other)
            sign = real(1 - 2*mod(m, 2), dp)
            do t = m, 0, -1
               do u = m - t, 0, -1
                  v = m - t - u
                  k = k + 1
                  inner = 0.0_dp
                  do x = 0, rank(s)
                     do y = 0, rank(s) - x
                        do z = 0, rank(s) - x - y
                           inner = inner + hermite(hermite_index(x, y, z), s)*tensor(hermite_index(t + x, u + y, v + z))
                        end do
                     end do
                  end do
                  total = total + sign*hermite(k, other)*inner*2.0_dp*PI**2.5_dp/(a*b*sqrt(a + b))
               end do
            end do
         end do
      end do
      !$acc atomic update
      energy(pair) = energy(pair) + total
   end subroutine energy_item

   pure subroutine coulomb_tensor(l, rho, r, tensor)
      !! The derivatives by `r` up to order l of F_0(rho r^2), McMurchie and Davidson's R_tuv
      !$acc routine seq
      integer, intent(in) :: l
      real(dp), intent(in) :: rho
      real(dp), intent(in) :: r(3)
      real(dp), intent(out) :: tensor(N_TENSOR)
      real(dp) :: boys(0:2*DENSITY_LMAX)
      real(dp) :: power
      integer :: m, k, t, u, v

      call boys_eval(l, rho*(r(1)*r(1) + r(2)*r(2) + r(3)*r(3)), boys)
      power = 1.0_dp
      do m = 0, l
         boys(m) = power*boys(m)
         power = -2.0_dp*rho*power
      end do
      ! From order m + 1 of the auxiliary index to m in place: an element needs those one and two orders below it, so the
      ! highest order goes first.
      tensor(1) = boys(l)
      do m = l - 1, 0, -1
         do k = l - m, 1, -1
            do t = k, 0, -1
               do u = k - t, 0, -1
                  v = k - t - u
                  if (t > 0) then
                     power = r(1)*tensor(hermite_index(t - 1, u, v))
                     if (t > 1) power = power + real(t - 1, dp)*tensor(hermite_index(t - 2, u, v))
                  else if (u > 0) then
                     power = r(2)*tensor(hermite_index(t, u - 1, v))
                     if (u > 1) power = power + real(u - 1, dp)*tensor(hermite_index(t, u - 2, v))
                  else
                     power = r(3)*tensor(hermite_index(t, u, v - 1))
                     if (v > 1) power = power + real(v - 1, dp)*tensor(hermite_index(t, u, v - 2))
                  end if
                  tensor(hermite_index(t, u, v)) = power
               end do
            end do
         end do
         tensor(1) = boys(m)
      end do
   end subroutine coulomb_tensor

   ! ---------------------------------------------------------------------------------------- potential of the functions

   subroutine efp_density_point_matrix(aux, n_points, points, matrix)
      !! The potential, positive, of every fitting function at every point: what a fit to the outer potential needs. `aux` is
      !! on the device, and `matrix` is left there: the caller has created it.
      type(trc_basis_t), intent(in) :: aux
      integer, intent(in) :: n_points
      real(dp), intent(in) :: points(3, n_points)
      real(dp), intent(inout) :: matrix(n_points, aux%nao)
      integer, allocatable :: power(:, :)
      integer :: l, m, k

      allocate (power(3, N_HERMITE))
      k = 0
      do l = 0, DENSITY_LMAX
         do m = 0, cart_ncart_of(l) - 1
            k = k + 1
            call cart_perm_powers(l, m, power(1, k), power(2, k), power(3, k))
         end do
      end do
      call boys_init()
      call point_launch(n_points*aux%nshell, n_points, points, aux%nshell, aux%nao, aux%maxnp, aux%sh_l, aux%sh_np, &
                        aux%sh_ao, aux%sh_e, aux%sh_c, aux%sh_r, power, matrix)
   end subroutine efp_density_point_matrix

   subroutine point_launch(n_task, n_points, points, n_shells, nao, maxnp, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, power, matrix)
      integer, intent(in) :: n_task, n_points, n_shells, nao, maxnp
      integer, intent(in) :: sh_l(n_shells), sh_np(n_shells), sh_ao(n_shells), power(3, N_HERMITE)
      real(dp), intent(in) :: points(3, n_points), sh_e(maxnp, n_shells), sh_c(maxnp, n_shells), sh_r(3, n_shells)
      real(dp), intent(inout) :: matrix(n_points, nao)
      integer :: t
      !$acc enter data copyin(points, power)
      do concurrent(t=1:n_task)
         call point_item(TRC_DC_INDEX(t), n_points, points, n_shells, nao, maxnp, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, &
                         power, matrix)
      end do
      !$acc exit data delete(points, power)
   end subroutine point_launch

   pure subroutine point_item(i, n_points, points, n_shells, nao, maxnp, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, power, matrix)
      !! One shell at one point
      !$acc routine seq
      integer, intent(in) :: i, n_points, n_shells, nao, maxnp
      integer, intent(in) :: sh_l(n_shells), sh_np(n_shells), sh_ao(n_shells), power(3, N_HERMITE)
      real(dp), intent(in) :: points(3, n_points), sh_e(maxnp, n_shells), sh_c(maxnp, n_shells), sh_r(3, n_shells)
      real(dp), intent(inout) :: matrix(n_points, nao)
      real(dp) :: tensor(N_TENSOR), e(0:DENSITY_LMAX, 0:DENSITY_LMAX), value((DENSITY_LMAX + 1)*(DENSITY_LMAX + 2)/2)
      real(dp) :: r(3)
      real(dp) :: sum_t
      integer :: s, g, l, k, m, t, u, v, px, py, pz, nc

      s = (i - 1)/n_points + 1
      g = i - (s - 1)*n_points
      l = sh_l(s)
      nc = (l + 1)*(l + 2)/2
      do m = 1, nc
         value(m) = 0.0_dp
      end do
      r(1) = sh_r(1, s) - points(1, g)
      r(2) = sh_r(2, s) - points(2, g)
      r(3) = sh_r(3, s) - points(3, g)
      do k = 1, sh_np(s)
         call coulomb_tensor(l, sh_e(k, s), r, tensor)
         call power_to_hermite(l, sh_e(k, s), e)
         do m = 1, nc
            px = power(1, l*nc/3 + m)
            py = power(2, l*nc/3 + m)
            pz = power(3, l*nc/3 + m)
            sum_t = 0.0_dp
            do t = 0, px
               do u = 0, py
                  do v = 0, pz
                     sum_t = sum_t + e(t, px)*e(u, py)*e(v, pz)*tensor(hermite_index(t, u, v))
                  end do
               end do
            end do
            value(m) = value(m) + sh_c(k, s)*sum_t*2.0_dp*PI/sh_e(k, s)
         end do
      end do
      do m = 1, nc
         matrix(g, sh_ao(s) + m - 1) = value(m)
      end do
   end subroutine point_item

#include "inc/trc_boys_eval.inc"

end module trc_efp_density
