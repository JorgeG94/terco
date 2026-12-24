module trc_collocation
   !!
   !! Basis function values and derivatives on grid points: every Cartesian component of one shell at
   !! one point. libcint computes integrals, not values. Every XC quantity is built from these values,
   !! so they must be exactly the functions the overlap integrals use, or the density and the Fock
   !! matrix end up in different bases without any error.
   !!
   !! Two conventions from `trc_basis_t`:
   !!   * `sh_c` already contains libcint's normalisation and `common_fac_sp`, so nothing is normalised
   !!     here. A component is x^i y^j z^k sum_p c_p exp(-a_p r^2).
   !!   * Components follow the build's Cartesian order (TRC_CART_ORDER, lexicographic by default),
   !!     the order every AO-indexed integral uses. The table (scripts/gen_cartcomp.py) is generated
   !!     for the same order.
   !!
   !! Gradient: d/dx [x^i y^j z^k R] = i x^(i-1) y^j z^k R + x^(i+1) y^j z^k R', with R' carrying
   !! -2 a_p per primitive, so the radial part costs one extra multiply.
   !!
   !!
   use pic_types, only: dp
   use trc_tables, only: LMAX
   implicit none
   private

   public :: collocation_shell, collocation_shell_hessian, collocation_shell_third, NCART_MAX, XC_LMAX, NHESS, NTHIRD

   ! The ceiling is generous on purpose: the loop is generic in l and a d
   ! shell costs no more than it would with a generated kernel, since the
   ! exponentials dominate.
   integer, parameter :: XC_LMAX = max(4, LMAX)
   !! 4 (g), or the build's own ceiling above that (h): the per-thread chi/gchi
   !! arrays of the grid kernels are sized by it.
   integer, parameter :: NCART_MAX = (XC_LMAX + 1)*(XC_LMAX + 2)/2
   integer, parameter :: NHESS = 6   !! independent Cartesian second derivatives: xx, xy, xz, yy, yz, zz
   integer, parameter :: NTHIRD = 10  !! and third ones: xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz
   real(dp), parameter :: COLLOCATE_EXP_MAX = 34.5_dp   !! exp(-34.5) = 1e-15: a primitive past this is skipped

   ! CC_NX/CC_NY/CC_NZ/CC_OFF/CC_NCART: the flat (ix,iy,iz) table
   ! collocation_shell reads below, in the build's Cartesian order
   ! (TRC_CART_ORDER). OUTPUT layout -- see scripts/gen_cartcomp.py, whose
   ! header explains why this is a table and not a `select case`.
#include "trc_collocation_table.inc"

contains

   pure subroutine collocation_shell(l, np, e, c, d, chi, gchi)
      !$acc routine seq
      integer, intent(in) :: l, np
      real(dp), intent(in) :: e(np), c(np)
      real(dp), intent(in) :: d(3)   !! r - A, the point relative to the shell centre
      real(dp), intent(out) :: chi(NCART_MAX), gchi(3, NCART_MAX)
      real(dp) :: r2, rad, drad, ex, ang
      real(dp) :: xp(0:XC_LMAX + 1), yp(0:XC_LMAX + 1), zp(0:XC_LMAX + 1)
      integer :: p, ix, iy, iz, m

      r2 = d(1)*d(1) + d(2)*d(2) + d(3)*d(3)
      rad = 0.0_dp
      drad = 0.0_dp
      do p = 1, np
         ! The exponential is the cost of this kernel; a primitive whose
         ! argument is past COLLOCATE_EXP_MAX is below 1e-15 of its
         ! coefficient and is not evaluated (Stocks and Barca, Algorithm 2).
         ! The batch cutoff already keeps every shell here within 1e-10 of
         ! something, so most primitives pass; the diffuse tail of a
         ! contraction is what this skips.
         if (e(p)*r2 > COLLOCATE_EXP_MAX) cycle
         ex = c(p)*exp(-e(p)*r2)
         rad = rad + ex
         drad = drad - 2.0_dp*e(p)*ex
      end do

      xp(0) = 1.0_dp
      yp(0) = 1.0_dp
      zp(0) = 1.0_dp
      do m = 1, l + 1
         xp(m) = xp(m - 1)*d(1)
         yp(m) = yp(m - 1)*d(2)
         zp(m) = zp(m - 1)*d(3)
      end do

      ! (ix,iy,iz) comes from the flat table above rather than from nested
      ! loop counters now, so this loop follows the build's AO output order
      ! (TRC_CART_ORDER) instead of always producing lexicographic's; the
      ! per-point arithmetic itself -- one lookup and the same handful of
      ! multiplies -- is what the nested loop already cost.
      do m = 1, CC_OFF(l + 1) - CC_OFF(l)
         ix = CC_NX(CC_OFF(l) + m)
         iy = CC_NY(CC_OFF(l) + m)
         iz = CC_NZ(CC_OFF(l) + m)
         ang = xp(ix)*yp(iy)*zp(iz)
         chi(m) = ang*rad
         gchi(1, m) = xp(ix + 1)*yp(iy)*zp(iz)*drad
         gchi(2, m) = xp(ix)*yp(iy + 1)*zp(iz)*drad
         gchi(3, m) = xp(ix)*yp(iy)*zp(iz + 1)*drad
         if (ix > 0) gchi(1, m) = gchi(1, m) + real(ix, dp)*xp(ix - 1)*yp(iy)*zp(iz)*rad
         if (iy > 0) gchi(2, m) = gchi(2, m) + real(iy, dp)*xp(ix)*yp(iy - 1)*zp(iz)*rad
         if (iz > 0) gchi(3, m) = gchi(3, m) + real(iz, dp)*xp(ix)*yp(iy)*zp(iz - 1)*rad
      end do
   end subroutine collocation_shell

   pure subroutine collocation_shell_hessian(l, np, e, c, d, chi, gchi, hchi)
       !!
       !! As `collocation_shell`, plus the Hessian. Only the GGA gradient's second-derivative term
       !! (trc_xc_grad.F90's `hchi`) reads it. `collocation_shell` is unchanged, so energy callers
       !! pay only for values and gradients, and this is a separate entry point, not an optional
       !! argument, since optional dummies on `routine seq` procedures are fragile across compilers.
       !!
       !! d^2/dx_a dx_b [f R] = f_ab R + drad (f_a x_b + f_b x_a) + f delta_ab drad + f x_a x_b ddrad,
       !! with f the monomial, drad = dR/dx / x and ddrad = d(drad)/dx / x. Dividing by the coordinate
       !! keeps every term a plain multiply.
       !!
      !!
      !$acc routine seq
      integer, intent(in) :: l, np
      real(dp), intent(in) :: e(np), c(np)
      real(dp), intent(in) :: d(3)   !! r - A, the point relative to the shell centre
      real(dp), intent(out) :: chi(NCART_MAX), gchi(3, NCART_MAX), hchi(NHESS, NCART_MAX)
      !! hchi components, in order: xx, xy, xz, yy, yz, zz
      real(dp) :: r2, rad, drad, ddrad, ex, ang
      real(dp) :: xp(0:XC_LMAX + 1), yp(0:XC_LMAX + 1), zp(0:XC_LMAX + 1)
      real(dp) :: fx, fy, fz, fxx, fyy, fzz, fxy, fxz, fyz
      integer :: p, ix, iy, iz, m

      r2 = d(1)*d(1) + d(2)*d(2) + d(3)*d(3)
      rad = 0.0_dp
      drad = 0.0_dp
      ddrad = 0.0_dp
      do p = 1, np
         if (e(p)*r2 > COLLOCATE_EXP_MAX) cycle
         ex = c(p)*exp(-e(p)*r2)
         rad = rad + ex
         drad = drad - 2.0_dp*e(p)*ex
         ddrad = ddrad + 4.0_dp*e(p)*e(p)*ex
      end do

      xp(0) = 1.0_dp
      yp(0) = 1.0_dp
      zp(0) = 1.0_dp
      do m = 1, l + 1
         xp(m) = xp(m - 1)*d(1)
         yp(m) = yp(m - 1)*d(2)
         zp(m) = zp(m - 1)*d(3)
      end do

      do m = 1, CC_OFF(l + 1) - CC_OFF(l)
         ix = CC_NX(CC_OFF(l) + m)
         iy = CC_NY(CC_OFF(l) + m)
         iz = CC_NZ(CC_OFF(l) + m)
         ang = xp(ix)*yp(iy)*zp(iz)
         chi(m) = ang*rad

         fx = 0.0_dp
         fy = 0.0_dp
         fz = 0.0_dp
         if (ix > 0) fx = real(ix, dp)*xp(ix - 1)*yp(iy)*zp(iz)
         if (iy > 0) fy = real(iy, dp)*xp(ix)*yp(iy - 1)*zp(iz)
         if (iz > 0) fz = real(iz, dp)*xp(ix)*yp(iy)*zp(iz - 1)

         gchi(1, m) = fx*rad + ang*d(1)*drad
         gchi(2, m) = fy*rad + ang*d(2)*drad
         gchi(3, m) = fz*rad + ang*d(3)*drad

         fxx = 0.0_dp
         fyy = 0.0_dp
         fzz = 0.0_dp
         fxy = 0.0_dp
         fxz = 0.0_dp
         fyz = 0.0_dp
         if (ix > 1) fxx = real(ix*(ix - 1), dp)*xp(ix - 2)*yp(iy)*zp(iz)
         if (iy > 1) fyy = real(iy*(iy - 1), dp)*xp(ix)*yp(iy - 2)*zp(iz)
         if (iz > 1) fzz = real(iz*(iz - 1), dp)*xp(ix)*yp(iy)*zp(iz - 2)
         if (ix > 0 .and. iy > 0) fxy = real(ix*iy, dp)*xp(ix - 1)*yp(iy - 1)*zp(iz)
         if (ix > 0 .and. iz > 0) fxz = real(ix*iz, dp)*xp(ix - 1)*yp(iy)*zp(iz - 1)
         if (iy > 0 .and. iz > 0) fyz = real(iy*iz, dp)*xp(ix)*yp(iy - 1)*zp(iz - 1)

         hchi(1, m) = fxx*rad + 2.0_dp*fx*d(1)*drad + ang*drad + ang*d(1)*d(1)*ddrad
         hchi(2, m) = fxy*rad + drad*(fx*d(2) + fy*d(1)) + ang*d(1)*d(2)*ddrad
         hchi(3, m) = fxz*rad + drad*(fx*d(3) + fz*d(1)) + ang*d(1)*d(3)*ddrad
         hchi(4, m) = fyy*rad + 2.0_dp*fy*d(2)*drad + ang*drad + ang*d(2)*d(2)*ddrad
         hchi(5, m) = fyz*rad + drad*(fy*d(3) + fz*d(2)) + ang*d(2)*d(3)*ddrad
         hchi(6, m) = fzz*rad + 2.0_dp*fz*d(3)*drad + ang*drad + ang*d(3)*d(3)*ddrad
      end do
   end subroutine collocation_shell_hessian

   pure subroutine collocation_shell_third(l, np, e, c, d, hchi, tchi)
      !! The second and third derivatives of one shell at one point, for the exchange-correlation
      !! nuclear Hessian. The a-th derivative of x^n exp(-e x^2) is a polynomial in x times the
      !! exponential, of degree a in (-2 e); a mixed derivative is the product of three such
      !! polynomials, each power of (-2 e) contracted once over the primitives.
      !$acc routine seq
      integer, intent(in) :: l, np
      real(dp), intent(in) :: e(np), c(np)
      real(dp), intent(in) :: d(3)   !! r - A, the point relative to the shell centre
      real(dp), intent(out) :: hchi(NHESS, NCART_MAX), tchi(NTHIRD, NCART_MAX)
      integer, parameter :: MAXD = 3
      real(dp) :: pw(-MAXD:XC_LMAX + MAXD, 3), g(0:MAXD, 0:MAXD, 3), rad(0:MAXD)
      real(dp) :: r2, ex, x
      integer :: n(3)
      integer :: p, q, m, i

      r2 = d(1)*d(1) + d(2)*d(2) + d(3)*d(3)
      do q = 0, MAXD
         rad(q) = 0.0_dp
      end do
      do p = 1, np
         if (e(p)*r2 > COLLOCATE_EXP_MAX) cycle
         ex = c(p)*exp(-e(p)*r2)
         do q = 0, MAXD
            rad(q) = rad(q) + ex
            ex = -2.0_dp*e(p)*ex
         end do
      end do
      do i = 1, 3
         do m = -MAXD, -1
            pw(m, i) = 0.0_dp
         end do
         pw(0, i) = 1.0_dp
         do m = 1, l + MAXD
            pw(m, i) = pw(m - 1, i)*d(i)
         end do
      end do
      do m = 1, CC_OFF(l + 1) - CC_OFF(l)
         n(1) = CC_NX(CC_OFF(l) + m)
         n(2) = CC_NY(CC_OFF(l) + m)
         n(3) = CC_NZ(CC_OFF(l) + m)
         ! g(q, a, i): the coefficient of (-2 e)^q in the a-th derivative along i.
         do i = 1, 3
            x = real(n(i), dp)
            g(0, 0, i) = pw(n(i), i)
            g(0, 1, i) = x*pw(n(i) - 1, i)
            g(1, 1, i) = pw(n(i) + 1, i)
            g(0, 2, i) = x*(x - 1.0_dp)*pw(n(i) - 2, i)
            g(1, 2, i) = (2.0_dp*x + 1.0_dp)*pw(n(i), i)
            g(2, 2, i) = pw(n(i) + 2, i)
            g(0, 3, i) = x*(x - 1.0_dp)*(x - 2.0_dp)*pw(n(i) - 3, i)
            g(1, 3, i) = 3.0_dp*x*x*pw(n(i) - 1, i)
            g(2, 3, i) = 3.0_dp*(x + 1.0_dp)*pw(n(i) + 1, i)
            g(3, 3, i) = pw(n(i) + 3, i)
         end do
         hchi(1, m) = mixed(2, 0, 0, g, rad)
         hchi(2, m) = mixed(1, 1, 0, g, rad)
         hchi(3, m) = mixed(1, 0, 1, g, rad)
         hchi(4, m) = mixed(0, 2, 0, g, rad)
         hchi(5, m) = mixed(0, 1, 1, g, rad)
         hchi(6, m) = mixed(0, 0, 2, g, rad)
         tchi(1, m) = mixed(3, 0, 0, g, rad)
         tchi(2, m) = mixed(2, 1, 0, g, rad)
         tchi(3, m) = mixed(2, 0, 1, g, rad)
         tchi(4, m) = mixed(1, 2, 0, g, rad)
         tchi(5, m) = mixed(1, 1, 1, g, rad)
         tchi(6, m) = mixed(1, 0, 2, g, rad)
         tchi(7, m) = mixed(0, 3, 0, g, rad)
         tchi(8, m) = mixed(0, 2, 1, g, rad)
         tchi(9, m) = mixed(0, 1, 2, g, rad)
         tchi(10, m) = mixed(0, 0, 3, g, rad)
      end do
   end subroutine collocation_shell_third

   pure real(dp) function mixed(a, b, c, g, rad) result(value)
      !! The derivative of order a, b, c in x, y, z.
      !$acc routine seq
      integer, intent(in) :: a, b, c
      real(dp), intent(in) :: g(0:3, 0:3, 3), rad(0:3)
      integer :: i, j, k
      value = 0.0_dp
      do k = 0, c
         do j = 0, b
            do i = 0, a
               value = value + g(i, a, 1)*g(j, b, 2)*g(k, c, 3)*rad(i + j + k)
            end do
         end do
      end do
   end function mixed

end module trc_collocation
