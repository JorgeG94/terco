!
! The diffuse part of a distributed multipole analysis, integrated on a grid
! that is divided smoothly between the expansion points.
!
! The idea is A. J. Stone's (J. Chem. Theory Comput. 1, 1128 (2005)); no code of
! his was read. The grid's pieces are terco's own.
#include "inc/trc_dc_index.inc"

module trc_dma_grid
   !! What `trc_dma` cannot do with diffuse functions.
   !!
   !! **Why.** The analysis gives a primitive pair's whole density to the point nearest its centre. Two diffuse
   !! primitives on different atoms cover the molecule, and the density matrix of a nearly dependent basis holds many
   !! such pairs that cancel in space. Given to different points they do not cancel in the multipoles: indole in
   !! 6-311++G(3df,2p) gets charges of up to 7.5 e, in def2-TZVPD 23 e, and dropping one nearly dependent function, which
   !! moves the energy by 4e-5 Eh, moves the charges by up to 36 e (6-311++G).
   !!
   !! **What instead.** A pair of exponents a and b goes to the grid with the share exp(-ln 2 ((a + b)/s)^4), s the
   !! `diffuse_switch`, and keeps the rest where the nearest-point rule puts it. On the grid only the density counts, not
   !! the pairs it is made of, so what cancels has cancelled. Each point integrates the density times its own cell
   !! function (Becke, J. Chem. Phys. 88, 2547 (1988)).
   !!
   !! **The choices**, by the electrostatic potential of the multipoles against the wavefunction's, rms over 1.4 van der
   !! Waals radii (kcal/mol per unit charge; uracil, thymine and indole in 6-311++G(3df,2p), benzene, indole and adenine in
   !! def2-TZVPD): the nearest-point rule 0.7 to 5.4, mean 2.6; s = 0.35 with these cells 0.6 to 0.9.
   !!  * Everything on the grid is stable too, and worse (mean 1.1): the expansion of a cell's density converges more
   !!    slowly than that of a compact pair's about a near centre.
   !!  * One pass of Becke's polynomial, not the three of a density functional grid: the softer cells are closer to
   !!    spheres. There are no cusps to keep apart, the pairs that make them are not here.
   !!  * A share that falls gradually. A sharp cut is as good at its best and depends on where it falls between the
   !!    exponents of the basis.
   !!
   !! **Launch and ownership.** Every expansion point carries the same grid, so the moments are matrix products: the
   !! primitives on the points, times the density matrix, and the powers of the coordinates times the density. Three
   !! `do concurrent` over grid points beside them, each writing its own point's row. Blocks of expansion points only as
   !! memory asks for them.
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use trc_basis_types, only: trc_basis_t
   use trc_cart, only: cart_ncart_of
   use trc_cart_perm, only: cart_perm_powers
   use trc_constants, only: BOHR_TO_ANGSTROM
   use trc_device_memory, only: device_memory_fits, device_memory_free_bytes
   use trc_dft_radial, only: dft_radial_treutler_ahlrichs, dft_radial_volume_weights
   use trc_error, only: error_t
   use trc_lebedev, only: lebedev_grid
   use trc_linalg, only: trc_linalg_t
   implicit none
   private

   public :: dma_grid_moments, dma_grid_component_powers
   public :: DMA_LMAX, N_MOMENT, N_POWER, SHARE_POWER, LN2

   integer, parameter :: DMA_LMAX = 3
      !! Highest angular momentum of the analysis, in every build
   integer, parameter :: N_MOMENT = 20
      !! Charge, dipole, quadrupole, octupole
   integer, parameter :: N_POWER = (DMA_LMAX + 1)*(DMA_LMAX + 2)*(DMA_LMAX + 3)/6
      !! Cartesian components of all shells through DMA_LMAX
   integer, parameter :: SHARE_POWER = 4
   real(dp), parameter :: LN2 = 0.693147180559945309_dp

   real(dp), parameter :: SHARE_CUT = 1.0e-16_dp
      !! A primitive whose largest share is below this stays off the grid. At s = 0.35 that is above an exponent of 0.95.
   integer, parameter :: N_RADIAL = 50, N_ANGULAR = 194
      !! Indole's electrons in def2-TZVPD come out 4e-5 off, before `trc_dma` puts the sums right; 2e-4 with 30 x 110.
   integer, parameter :: RADIAL_ELEMENT = 6
      !! Whose radial scale every point gets: one grid for all is what makes the moments matrix products.
   real(dp), parameter :: RADIUS = 0.65_dp/BOHR_TO_ANGSTROM, RADIUS_HYDROGEN = 0.325_dp/BOHR_TO_ANGSTROM
      !! Sizes the cells are divided by. Stone's; only their ratio enters.
   real(dp), parameter :: MEMORY_SHARE = 0.5_dp
   integer(int64), parameter :: BLOCK_BYTES = 4000000000_int64
      !! A block of expansion points takes at most this, and at most MEMORY_SHARE of what is free.

contains

   subroutine dma_grid_component_powers(powers)
      !! x, y and z powers of the Cartesian components, l = 0 first, in this build's component order
      integer, intent(out) :: powers(3, N_POWER)
      integer :: ic, l, n
      n = 0
      do l = 0, DMA_LMAX
         do ic = 0, cart_ncart_of(l) - 1
            n = n + 1
            call cart_perm_powers(l, ic, powers(1, n), powers(2, n), powers(3, n))
         end do
      end do
   end subroutine dma_grid_component_powers

   subroutine dma_grid_moments(b, la, density, points, nuclear, diffuse_switch, moments, error)
      !! The populations' moments (positive for electrons, `trc_dma`'s order) of the diffuse pairs' shares
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in), contiguous :: density(:, :)
         !! Symmetric, over the Cartesian functions of `b`; a copy already on the device is used
      real(dp), intent(in), contiguous :: points(:, :)
      real(dp), intent(in) :: nuclear(:)
         !! Nuclear charges at the points: hydrogen has the smaller cell
      real(dp), intent(in) :: diffuse_switch
      real(dp), intent(out), contiguous :: moments(:, :)
         !! (N_MOMENT, points)
      type(error_t), intent(inout) :: error

      integer, allocatable :: prim_l(:), prim_ao(:), ao(:)
      real(dp), allocatable :: prim_e(:), prim_r(:, :), ao_prim(:, :)
      real(dp), allocatable :: x(:, :), w(:), poly(:, :), dprim(:, :), shift(:, :), inverse(:, :)
      real(dp), allocatable :: chi(:, :), chid(:, :), dist(:, :), rho(:)
      integer :: powers(3, N_POWER)
      integer :: n_prim, n_ao, n_site, n_grid, n_block, first, n, m
      integer(int64) :: site_bytes, room, free

      moments = 0.0_dp
      call diffuse_primitives(b, diffuse_switch, prim_l, prim_ao, prim_e, prim_r, ao, ao_prim)
      n_prim = size(prim_l)
      n_ao = size(ao)
      if (n_prim == 0) return
      n_site = size(points, 2)
      call site_grid(x, w, poly, error)
      if (error%has_error()) return
      n_grid = size(w)
      call cell_tables(points, nuclear, shift, inverse)
      call dma_grid_component_powers(powers)

      site_bytes = 8_int64*n_grid*(2*n_ao + n_site + 1)
      if (.not. device_memory_fits(error, "distributed multipoles: one point's grid", &
                                   site_bytes + 8_int64*(int(n_ao, int64)**2 + size(density, kind=int64)))) return
      room = BLOCK_BYTES
      free = device_memory_free_bytes()
      if (free >= 0_int64) room = min(room, int(MEMORY_SHARE*real(free, dp), int64))
      n_block = int(min(int(n_site, int64), max(1_int64, room/site_bytes)))
      m = n_grid*n_block
      allocate (dprim(n_ao, n_ao), chi(m, n_ao), chid(m, n_ao), dist(m, n_site), rho(m))
      !$acc enter data copyin(prim_l, prim_ao, prim_e, prim_r, ao, ao_prim, x, w, poly, shift, inverse, powers) &
      !$acc   copyin(points, density) create(dprim, chi, chid, dist, rho, moments)
      call diffuse_density(n_ao, b%nao, ao, ao_prim, diffuse_switch, density, dprim)
      do first = 1, n_site, n_block
         n = min(n_block, n_site - first + 1)
         m = n_grid*n
         call cell_weights(m, n_grid, n_site, first, x, w, points, shift, inverse, dist, rho)
         call primitives_on_grid(m, n_grid, n_site, first, x, points, n_prim, n_ao, prim_l, prim_ao, prim_e, prim_r, powers, chi)
         call la%gemm("N", "N", m, n_ao, n_ao, 1.0_dp, chi, m, dprim, n_ao, 0.0_dp, chid, m)
         call la%sync()
         call weigh_density(m, n_ao, chi, chid, rho)
         call la%gemm("T", "N", N_MOMENT, n, n_grid, 1.0_dp, poly, n_grid, rho, n_grid, 0.0_dp, moments(1, first), N_MOMENT)
      end do
      call la%sync()
      !$acc update self(moments)
      !$acc exit data delete(prim_l, prim_ao, prim_e, prim_r, ao, ao_prim, x, w, poly, shift, inverse, powers) &
      !$acc   delete(points, density, dprim, chi, chid, dist, rho, moments)
   end subroutine dma_grid_moments

   subroutine diffuse_primitives(b, diffuse_switch, prim_l, prim_ao, prim_e, prim_r, ao, ao_prim)
      !! The primitives with a share in any pair, as shells of their own
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in) :: diffuse_switch
      integer, allocatable, intent(out) :: prim_l(:), prim_ao(:), ao(:)
         !! Angular momentum and first function of each primitive shell; the contracted function each function is part of
      real(dp), allocatable, intent(out) :: prim_e(:), prim_r(:, :), ao_prim(:, :)
         !! Exponent and centre of each primitive shell; (2, functions) contraction coefficient and exponent
      real(dp) :: least, most
      integer :: i, k, c, np, n, pass

      least = huge(1.0_dp)
      do i = 1, b%nshell
         least = min(least, minval(b%sh_e(1:b%sh_np(i), i)))
      end do
      most = diffuse_switch*(-log(SHARE_CUT)/LN2)**(1.0_dp/SHARE_POWER) - least
      do pass = 1, 2
         np = 0
         n = 0
         do i = 1, b%nshell
            do k = 1, b%sh_np(i)
               if (b%sh_e(k, i) > most) cycle
               np = np + 1
               if (pass == 2) then
                  prim_l(np) = b%sh_l(i)
                  prim_ao(np) = n + 1
                  prim_e(np) = b%sh_e(k, i)
                  prim_r(:, np) = b%sh_r(:, i)
                  do c = 1, cart_ncart_of(b%sh_l(i))
                     ao(n + c) = b%sh_ao(i) + c - 1
                     ao_prim(:, n + c) = [b%sh_c(k, i), b%sh_e(k, i)]
                  end do
               end if
               n = n + cart_ncart_of(b%sh_l(i))
            end do
         end do
         if (pass == 1) allocate (prim_l(np), prim_ao(np), prim_e(np), prim_r(3, np), ao(n), ao_prim(2, n))
      end do
   end subroutine diffuse_primitives

   subroutine site_grid(x, w, poly, error)
      !! The grid every expansion point carries, about the origin, and the moments' powers of its coordinates
      real(dp), allocatable, intent(out) :: x(:, :), w(:), poly(:, :)
      type(error_t), intent(inout) :: error
      real(dp), allocatable :: r(:), dr(:), volume(:), sphere(:, :), angular(:)
      integer :: i, j, g

      call dft_radial_treutler_ahlrichs(N_RADIAL, RADIAL_ELEMENT, r, dr, error)
      call lebedev_grid(N_ANGULAR, sphere, angular, error)
      if (error%has_error()) return
      allocate (volume(N_RADIAL), x(3, N_RADIAL*N_ANGULAR), w(N_RADIAL*N_ANGULAR), poly(N_RADIAL*N_ANGULAR, N_MOMENT))
      call dft_radial_volume_weights(r, dr, volume)
      do i = 1, N_RADIAL
         do j = 1, N_ANGULAR
            g = (i - 1)*N_ANGULAR + j
            x(:, g) = r(i)*sphere(:, j)
            w(g) = volume(i)*angular(j)
            associate (a => x(1, g), b => x(2, g), c => x(3, g))
               poly(g, 1:4) = [1.0_dp, a, b, c]
               poly(g, 5:10) = [a*a, b*b, c*c, a*b, a*c, b*c]
               poly(g, 11:20) = [a*a*a, b*b*b, c*c*c, a*a*b, a*a*c, a*b*b, b*b*c, a*c*c, b*c*c, a*b*c]
            end associate
         end do
      end do
   end subroutine site_grid

   subroutine cell_tables(points, nuclear, shift, inverse)
      !! Becke's size adjustment (his appendix) and the inverse distances of the expansion points
      real(dp), intent(in) :: points(:, :), nuclear(:)
      real(dp), allocatable, intent(out) :: shift(:, :), inverse(:, :)
      real(dp) :: size_i, size_j, u
      integer :: i, j, n
      n = size(points, 2)
      allocate (shift(n, n), inverse(n, n), source=0.0_dp)
      do j = 1, n
         size_j = merge(RADIUS_HYDROGEN, RADIUS, nint(nuclear(j)) == 1)
         do i = 1, n
            if (i == j) cycle
            size_i = merge(RADIUS_HYDROGEN, RADIUS, nint(nuclear(i)) == 1)
            u = (size_i - size_j)/(size_i + size_j)
            shift(i, j) = max(-0.5_dp, min(0.5_dp, u/(u*u - 1.0_dp)))
            inverse(i, j) = 1.0_dp/norm2(points(:, i) - points(:, j))
         end do
      end do
   end subroutine cell_tables

   subroutine diffuse_density(n_ao, nao, ao, ao_prim, diffuse_switch, density, dprim)
      !! The density matrix over the diffuse primitives, each pair times its share
      integer, intent(in) :: n_ao, nao
      integer, intent(in) :: ao(n_ao)
      real(dp), intent(in) :: ao_prim(2, n_ao), density(nao, nao)
      real(dp), intent(in) :: diffuse_switch
      real(dp), intent(inout) :: dprim(n_ao, n_ao)
      integer :: i, j
      do concurrent(j=1:n_ao, i=1:n_ao)
         dprim(i, j) = density(ao(i), ao(j))*ao_prim(1, i)*ao_prim(1, j)* &
                       exp(-LN2*((ao_prim(2, i) + ao_prim(2, j))/diffuse_switch)**SHARE_POWER)
      end do
   end subroutine diffuse_density

   subroutine cell_weights(m, n_grid, n_site, first, x, w, points, shift, inverse, dist, rho)
      !! rho := each grid point's quadrature weight times the cell function of the expansion point that carries it
      integer, intent(in) :: m, n_grid, n_site, first
      real(dp), intent(in) :: x(3, n_grid), w(n_grid), points(3, n_site), shift(n_site, n_site), inverse(n_site, n_site)
      real(dp), intent(inout) :: dist(m, n_site), rho(m)
      integer :: g
      do concurrent(g=1:m)
         call cell_weight_item(TRC_DC_INDEX(g), m, n_grid, n_site, first, x, w, points, shift, inverse, dist, rho)
      end do
   end subroutine cell_weights

   pure subroutine cell_weight_item(g, m, n_grid, n_site, first, x, w, points, shift, inverse, dist, rho)
      !$acc routine seq
      integer, intent(in) :: g, m, n_grid, n_site, first
      real(dp), intent(in) :: x(3, n_grid), w(n_grid), points(3, n_site), shift(n_site, n_site), inverse(n_site, n_site)
      real(dp), intent(inout) :: dist(m, n_site), rho(m)
      real(dp) :: r1, r2, r3, mu, cell, own_cell, total
      integer :: own, t, i, j
      own = first + (g - 1)/n_grid
      t = g - (own - first)*n_grid
      r1 = x(1, t) + points(1, own)
      r2 = x(2, t) + points(2, own)
      r3 = x(3, t) + points(3, own)
      do i = 1, n_site
         dist(g, i) = sqrt((r1 - points(1, i))**2 + (r2 - points(2, i))**2 + (r3 - points(3, i))**2)
      end do
      total = 0.0_dp
      own_cell = 0.0_dp
      do i = 1, n_site
         cell = 1.0_dp
         do j = 1, n_site
            if (i == j) cycle
            mu = (dist(g, i) - dist(g, j))*inverse(i, j)
            mu = mu + shift(i, j)*(1.0_dp - mu*mu)
            cell = cell*0.5_dp*(1.0_dp - mu*(1.5_dp - 0.5_dp*mu*mu))
         end do
         total = total + cell
         if (i == own) own_cell = cell
      end do
      rho(g) = 0.0_dp
      ! All cells underflow only where there is no density.
      if (total > 0.0_dp) rho(g) = w(t)*own_cell/total
   end subroutine cell_weight_item

   subroutine primitives_on_grid(m, n_grid, n_site, first, x, points, n_prim, n_ao, prim_l, prim_ao, prim_e, prim_r, powers, chi)
      !! chi(g, i) := primitive function i at grid point g, without its coefficient
      integer, intent(in) :: m, n_grid, n_site, first, n_prim, n_ao
      real(dp), intent(in) :: x(3, n_grid), points(3, n_site), prim_e(n_prim), prim_r(3, n_prim)
      integer, intent(in) :: prim_l(n_prim), prim_ao(n_prim), powers(3, N_POWER)
      real(dp), intent(inout) :: chi(m, n_ao)
      integer :: t
      do concurrent(t=1:m*n_prim)
         call primitive_item(TRC_DC_INDEX(t), m, n_grid, n_site, first, x, points, n_prim, n_ao, prim_l, prim_ao, prim_e, &
                             prim_r, powers, chi)
      end do
   end subroutine primitives_on_grid

   pure subroutine primitive_item(t, m, n_grid, n_site, first, x, points, n_prim, n_ao, prim_l, prim_ao, prim_e, prim_r, &
                                  powers, chi)
      !$acc routine seq
      integer, intent(in) :: t, m, n_grid, n_site, first, n_prim, n_ao
      real(dp), intent(in) :: x(3, n_grid), points(3, n_site), prim_e(n_prim), prim_r(3, n_prim)
      integer, intent(in) :: prim_l(n_prim), prim_ao(n_prim), powers(3, N_POWER)
      real(dp), intent(inout) :: chi(m, n_ao)
      real(dp) :: px(0:DMA_LMAX), py(0:DMA_LMAX), pz(0:DMA_LMAX)
      real(dp) :: radial
      integer :: g, p, own, k, l, c, before
      p = (t - 1)/m + 1
      g = t - (p - 1)*m
      own = first + (g - 1)/n_grid
      k = g - (own - first)*n_grid
      l = prim_l(p)
      px(0) = 1.0_dp
      py(0) = 1.0_dp
      pz(0) = 1.0_dp
      px(1) = x(1, k) + points(1, own) - prim_r(1, p)
      py(1) = x(2, k) + points(2, own) - prim_r(2, p)
      pz(1) = x(3, k) + points(3, own) - prim_r(3, p)
      radial = exp(-prim_e(p)*(px(1)*px(1) + py(1)*py(1) + pz(1)*pz(1)))
      do c = 2, l
         px(c) = px(c - 1)*px(1)
         py(c) = py(c - 1)*py(1)
         pz(c) = pz(c - 1)*pz(1)
      end do
      before = l*(l + 1)*(l + 2)/6
      do c = 1, (l + 1)*(l + 2)/2
         chi(g, prim_ao(p) + c - 1) = radial*px(powers(1, before + c))*py(powers(2, before + c))*pz(powers(3, before + c))
      end do
   end subroutine primitive_item

   subroutine weigh_density(m, n_ao, chi, chid, rho)
      !! rho := rho times the density at each grid point
      integer, intent(in) :: m, n_ao
      real(dp), intent(in) :: chi(m, n_ao), chid(m, n_ao)
      real(dp), intent(inout) :: rho(m)
      real(dp) :: value
      integer :: g, i
      do concurrent(g=1:m) local(value, i)
         value = 0.0_dp
         do i = 1, n_ao
            value = value + chi(g, i)*chid(g, i)
         end do
         rho(g) = rho(g)*value
      end do
   end subroutine weigh_density

end module trc_dma_grid
