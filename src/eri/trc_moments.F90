!
! First and second Cartesian moments between basis functions, s to f, in every build.
!
#include "inc/trc_dc_index.inc"

module trc_moments
   !! The matrices <m| x |n>, ..., <m| y z |n> about any point: what the dipole and quadrupole drives of a response
   !! (`trc_imagfreq`) and the Foster-Boys localisation (`trc_localize`) read.
   !!
   !! Not a second `trc_multipoles`. That one goes to the octupole through generated kernels, one module per class, which
   !! stop at d whatever TERCO_LMAX is because their f classes cost 20 minutes of nvfortran, and it returns 39 full
   !! tensors. This one stops at the second moment, returns the 3 or 9 distinct components, and covers f with one short
   !! routine for every class: overlap moments factorise by axis, so a primitive pair needs three small tables of 1-D
   !! integrals and nothing per class. At nao = 2125 it holds 0.33 GB where 39 matrices take 1.4 GB.
   !!
   !! One `do concurrent` over the pair list. The list holds each pair of shells once, so an item owns its AO block and
   !! the mirror of it, and no atomics are needed.
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cart, only: cart_ncart_of
   use trc_cart_perm, only: cart_perm_powers
   use trc_constants, only: PI
   implicit none
   private

   public :: trc_moments_build, moments_lmax_refusal
   public :: trc_ao_moments_t
   public :: MOMENTS_LMAX, N_FIRST_MOMENTS, N_SECOND_MOMENTS

   integer, parameter :: MOMENTS_LMAX = 3
      !! Highest angular momentum, in every build: the highest l checked against a reference.
   integer, parameter :: N_FIRST_MOMENTS = 3
      !! x y z
   integer, parameter :: N_SECOND_MOMENTS = 9
      !! x y z xx yy zz xy xz yz
   integer, parameter :: N_POWER = (MOMENTS_LMAX + 1)*(MOMENTS_LMAX + 2)*(MOMENTS_LMAX + 3)/6
      !! Cartesian components of all shells through MOMENTS_LMAX

   type :: trc_ao_moments_t
      !! The nine matrices of one basis about one point, on the device from `build` to `release`, for callers that hand
      !! them to several users (`trc_makefp` to the localisation and the response).
      real(dp) :: origin(3) = 0.0_dp
      real(dp), allocatable :: values(:, :, :)
         !! (nao, nao, N_SECOND_MOMENTS); the host copy is never filled
   contains
      procedure :: build => ao_moments_build
      procedure :: release => ao_moments_release
   end type trc_ao_moments_t

contains

   subroutine ao_moments_build(this, b, pairs, origin)
      !! `trc_moments_build` with all components into an array of its own. `b` and `pairs` are on the device.
      class(trc_ao_moments_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pairs
      real(dp), intent(in) :: origin(3)
      call this%release()
      this%origin = origin
      allocate (this%values(b%nao, b%nao, N_SECOND_MOMENTS))
      !$acc enter data create(this%values)
      call trc_moments_build(b, pairs, origin, N_SECOND_MOMENTS, this%values)
   end subroutine ao_moments_build

   subroutine ao_moments_release(this)
      !! Safe on an object never built
      class(trc_ao_moments_t), intent(inout) :: this
      if (.not. allocated(this%values)) return
      !$acc exit data delete(this%values)
      deallocate (this%values)
   end subroutine ao_moments_release

   function moments_lmax_refusal(b) result(msg)
      !! "" when the moments cover every shell of `b`, otherwise why not
      type(trc_basis_t), intent(in) :: b
      character(len=:), allocatable :: msg
      msg = ""
      if (b%nshell == 0) return
      if (maxval(b%sh_l) > MOMENTS_LMAX) then
         msg = "the basis has a shell with l = "//to_string(maxval(b%sh_l))// &
               ", and the moment integrals stop at f (l = "//to_string(MOMENTS_LMAX)//")"
      end if
   end function moments_lmax_refusal

   subroutine trc_moments_build(b, pairs, origin, n_component, moments)
      !! `moments(:, :, c)` = <m| c |n>, positions from `origin`, for the first `n_component` of x y z xx yy zz xy xz yz:
      !! N_FIRST_MOMENTS or N_SECOND_MOMENTS. `b`, `pairs` and `moments` are device-resident; the result stays there.
      !! Pairs the list screened out are zero.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pairs
      real(dp), intent(in) :: origin(3)
      integer, intent(in) :: n_component
      real(dp), intent(inout) :: moments(b%nao, b%nao, n_component)
      integer :: powers(3, N_POWER)
      integer :: ic, l, n

      ! A caller asks moments_lmax_refusal first; this only keeps a missed call from indexing past the tables.
      if (maxval(b%sh_l) > MOMENTS_LMAX) error stop "terco: trc_moments_build: a shell above f"
      if (n_component /= N_FIRST_MOMENTS .and. n_component /= N_SECOND_MOMENTS) error stop &
         "terco: trc_moments_build: 3 or 9 components"
      n = 0
      do l = 0, MOMENTS_LMAX
         do ic = 0, cart_ncart_of(l) - 1
            n = n + 1
            call cart_perm_powers(l, ic, powers(1, n), powers(2, n), powers(3, n))
         end do
      end do
      call moments_launch(b%nshell, b%nao, b%maxnp, b%sh_l, b%sh_np, b%sh_ao, b%sh_e, b%sh_c, b%sh_r, &
                          pairs%npair, pairs%p_i, pairs%p_j, origin, powers, n_component, moments)
   end subroutine trc_moments_build

   subroutine moments_launch(nshell, nao, maxnp, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, npair, p_i, p_j, &
                             origin, powers, n_component, moments)
      !! Zero the matrices, then one item per shell pair
      integer, intent(in) :: nshell, nao, maxnp, npair, n_component
      integer, intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      integer, intent(in) :: p_i(npair), p_j(npair)
      real(dp), intent(in) :: origin(3)
      integer, intent(in) :: powers(3, N_POWER)
      real(dp), intent(inout) :: moments(nao, nao, n_component)
      integer(int64) :: t, n8
      integer :: ij, mu, nu, c

      !$acc enter data copyin(origin, powers)
      n8 = nao
      do concurrent(t=0:n8*n8*n_component - 1) local(mu, nu, c)
         mu = int(mod(t, n8)) + 1
         nu = int(mod(t/n8, n8)) + 1
         c = int(t/(n8*n8)) + 1
         moments(mu, nu, c) = 0.0_dp
      end do
      do concurrent(ij=1:npair)
         call moments_item(TRC_DC_INDEX(ij), nshell, nao, maxnp, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, npair, p_i, p_j, &
                           origin, powers, n_component, moments)
      end do
      !$acc exit data delete(origin, powers)
   end subroutine moments_launch

   pure subroutine moments_item(ij, nshell, nao, maxnp, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, npair, p_i, p_j, &
                                origin, powers, n_component, moments)
      !! One shell pair: its block summed over primitive pairs where it lives, then mirrored
      !$acc routine seq
      integer, intent(in) :: ij, nshell, nao, maxnp, npair, n_component
      integer, intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      integer, intent(in) :: p_i(npair), p_j(npair)
      real(dp), intent(in) :: origin(3)
      integer, intent(in) :: powers(3, N_POWER)
      real(dp), intent(inout) :: moments(nao, nao, n_component)
      real(dp) :: pa(3), pb(3), pc(3)
      real(dp) :: a, b, zeta, distance2, factor, p
      integer :: ish, jsh, ki, kj, c, mu, nu

      ish = p_i(ij)
      jsh = p_j(ij)
      distance2 = 0.0_dp
      do c = 1, 3
         distance2 = distance2 + (sh_r(c, ish) - sh_r(c, jsh))**2
      end do
      do ki = 1, sh_np(ish)
         a = sh_e(ki, ish)
         do kj = 1, sh_np(jsh)
            b = sh_e(kj, jsh)
            zeta = a + b
            do c = 1, 3
               p = (a*sh_r(c, ish) + b*sh_r(c, jsh))/zeta
               pa(c) = p - sh_r(c, ish)
               pb(c) = p - sh_r(c, jsh)
               pc(c) = p - origin(c)
            end do
            factor = sh_c(ki, ish)*sh_c(kj, jsh)*exp(-a*b/zeta*distance2)*(PI/zeta)*sqrt(PI/zeta)
            call add_primitive_pair(sh_l(ish), sh_l(jsh), sh_ao(ish), sh_ao(jsh), pa, pb, pc, 0.5_dp/zeta, factor, &
                                    powers, nao, n_component, moments)
         end do
      end do
      if (ish == jsh) return
      do c = 1, n_component
         do nu = sh_ao(jsh), sh_ao(jsh) + (sh_l(jsh) + 1)*(sh_l(jsh) + 2)/2 - 1
            do mu = sh_ao(ish), sh_ao(ish) + (sh_l(ish) + 1)*(sh_l(ish) + 2)/2 - 1
               moments(nu, mu, c) = moments(mu, nu, c)
            end do
         end do
      end do
   end subroutine moments_item

   pure subroutine add_primitive_pair(la, lb, ao_a, ao_b, pa, pb, pc, half, factor, powers, nao, n_component, moments)
      !! moments(block) += factor times the moments of one primitive pair
      !!
      !! s(k, i, j, axis) is the 1-D integral of (x - O)^k (x - A)^i (x - B)^j over the normalised product Gaussian, by
      !! Obara and Saika's recurrence: raising any index multiplies by P's distance from its centre and adds 1/(2 zeta)
      !! times each index lowered by one. `half` is 1/(2 zeta); `factor` carries the normalisation.
      !$acc routine seq
      integer, intent(in) :: la, lb, ao_a, ao_b, nao, n_component
      real(dp), intent(in) :: pa(3), pb(3), pc(3)
      real(dp), intent(in) :: half, factor
      integer, intent(in) :: powers(3, N_POWER)
      real(dp), intent(inout) :: moments(nao, nao, n_component)
      real(dp) :: s(0:2, 0:MOMENTS_LMAX, 0:MOMENTS_LMAX, 3)
      real(dp) :: x0, x1, x2, y0, y1, y2, z0, z1, z2, w
      integer :: axis, i, j, k, ma, mb, mu, nu, ia, ib

      do axis = 1, 3
         s(0, 0, 0, axis) = 1.0_dp
         s(1, 0, 0, axis) = pc(axis)
         s(2, 0, 0, axis) = pc(axis)*pc(axis) + half
         do i = 1, la
            do k = 0, 2
               w = pa(axis)*s(k, i - 1, 0, axis)
               if (i > 1) w = w + half*real(i - 1, dp)*s(k, i - 2, 0, axis)
               if (k > 0) w = w + half*real(k, dp)*s(k - 1, i - 1, 0, axis)
               s(k, i, 0, axis) = w
            end do
         end do
         do j = 1, lb
            do i = 0, la
               do k = 0, 2
                  w = pb(axis)*s(k, i, j - 1, axis)
                  if (j > 1) w = w + half*real(j - 1, dp)*s(k, i, j - 2, axis)
                  if (i > 0) w = w + half*real(i, dp)*s(k, i - 1, j - 1, axis)
                  if (k > 0) w = w + half*real(k, dp)*s(k - 1, i, j - 1, axis)
                  s(k, i, j, axis) = w
               end do
            end do
         end do
      end do

      do mb = 1, (lb + 1)*(lb + 2)/2
         ib = lb*(lb + 1)*(lb + 2)/6 + mb
         nu = ao_b + mb - 1
         do ma = 1, (la + 1)*(la + 2)/2
            ia = la*(la + 1)*(la + 2)/6 + ma
            mu = ao_a + ma - 1
            x0 = factor*s(0, powers(1, ia), powers(1, ib), 1)
            x1 = factor*s(1, powers(1, ia), powers(1, ib), 1)
            y0 = s(0, powers(2, ia), powers(2, ib), 2)
            y1 = s(1, powers(2, ia), powers(2, ib), 2)
            z0 = s(0, powers(3, ia), powers(3, ib), 3)
            z1 = s(1, powers(3, ia), powers(3, ib), 3)
            moments(mu, nu, 1) = moments(mu, nu, 1) + x1*y0*z0
            moments(mu, nu, 2) = moments(mu, nu, 2) + x0*y1*z0
            moments(mu, nu, 3) = moments(mu, nu, 3) + x0*y0*z1
            if (n_component == N_FIRST_MOMENTS) cycle
            x2 = factor*s(2, powers(1, ia), powers(1, ib), 1)
            y2 = s(2, powers(2, ia), powers(2, ib), 2)
            z2 = s(2, powers(3, ia), powers(3, ib), 3)
            moments(mu, nu, 4) = moments(mu, nu, 4) + x2*y0*z0
            moments(mu, nu, 5) = moments(mu, nu, 5) + x0*y2*z0
            moments(mu, nu, 6) = moments(mu, nu, 6) + x0*y0*z2
            moments(mu, nu, 7) = moments(mu, nu, 7) + x1*y1*z0
            moments(mu, nu, 8) = moments(mu, nu, 8) + x1*y0*z1
            moments(mu, nu, 9) = moments(mu, nu, 9) + x0*y1*z1
         end do
      end do
   end subroutine add_primitive_pair

end module trc_moments
