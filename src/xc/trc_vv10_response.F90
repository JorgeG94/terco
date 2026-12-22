#include "inc/trc_dc_index.inc"

module trc_vv10_response
   !!
   !! VV10's second functional derivative on a grid, for the analytic Hessian (trc_xc_hess):
   !! the change of the energy's gradient in (rho, grad rho) at every point when those fields
   !! change at every point. trc_vv10 has the functional and pyscf's constants. In its terms,
   !!
   !!   E = sum_i w_i n_i (beta + 1/2 sum_j w_j n_j Phi_ij),   Phi = -3/(2 g g' s),  s = g + g',
   !!   g = R^2 W0(i) + K(i),   g' = R^2 W0(j) + K(j),
   !!
   !! and Phi_g, Phi_gg, Phi_gg' below are its derivatives in g and g'.
   !!
   !! Every pair of points is visited, once for the ground state and once for each group of up
   !! to VV10_COLUMNS responses: O(points^2), with no cutoff, as the energy's own pass.
   !! Points with a density below VV10_RHO_TOL are left out, as there.
   !!
   use pic_types, only: dp, int64
   use trc_constants, only: PI
   use trc_vv10, only: VV10_RHO_TOL, PI43
   implicit none
   private
   public :: trc_vv10_state_t, vv10_response_build, vv10_response_release, vv10_response_respond, VV10_COLUMNS

   integer, parameter :: VV10_COLUMNS = 12
   !! Responses that share a pass over the pairs. Their sums are private to an outer point.

   integer, parameter :: P_W = 1, P_N = 2, P_G = 3, P_K1 = 6, P_K2 = 7, P_O1 = 8, P_OS = 9, P_O11 = 10, P_O1S = 11, &
                         P_OSS = 12, P_U = 13, P_WW = 14, P_A = 15, P_B = 16, P_C = 17, P_ROWS = 17
   !! A point's weight, density, grad rho (3); K' and K''; W0's first and second derivatives in
   !! rho and sigma; and its sums U = sum n Phi_g, WW = sum n R^2 Phi_g, A = sum n Phi_gg,
   !! B with R^2, C with R^4.
   integer, parameter :: J_ROWS = 6
   !! What the inner loop reads of a point: x, y, z, K, W0, w n.

   type :: trc_vv10_state_t
      integer :: np = 0
      !! The points kept.
      integer, allocatable :: at(:)
      !! (np) their places in the grid.
      real(dp), allocatable :: pj(:, :), p(:, :)
      !! (J_ROWS, np), (P_ROWS, np). Device-resident.
   end type trc_vv10_state_t

contains

   subroutine vv10_response_build(this, npts, r, w, y, b, c, v)
      !! The ground state's sums, and v = w d(rho eps)/d(rho, grad rho), zero at the points left out.
      type(trc_vv10_state_t), intent(inout) :: this
      integer, intent(in) :: npts
      real(dp), intent(in) :: r(3, npts), w(npts), y(4, npts)
      !! Device-resident, y on the host too.
      real(dp), intent(in) :: b, c
      real(dp), intent(inout) :: v(4, npts)
      real(dp) :: kvv, beta
      integer :: g
      this%np = count(y(1, :) >= VV10_RHO_TOL)
      allocate (this%at(max(1, this%np)), this%pj(J_ROWS, max(1, this%np)), this%p(P_ROWS, max(1, this%np)))
      this%at = 0
      this%np = 0
      do g = 1, npts
         if (y(1, g) >= VV10_RHO_TOL) then
            this%np = this%np + 1
            this%at(this%np) = g
         end if
      end do
      kvv = 1.5_dp*b*PI*(9.0_dp*PI)**(-1.0_dp/6.0_dp)
      beta = (3.0_dp/(b*b))**0.75_dp/32.0_dp
      !$acc enter data copyin(this%at) create(this%pj, this%p)
      call points(this%np, this%at, npts, r, w, y, c, kvv, this%pj, this%p)
      call ground(this%np, this%at, npts, beta, this%pj, this%p, v)
   end subroutine vv10_response_build

   subroutine vv10_response_release(this)
      type(trc_vv10_state_t), intent(inout) :: this
      if (.not. allocated(this%at)) return
      !$acc exit data delete(this%at, this%pj, this%p)
      deallocate (this%at, this%pj, this%p)
      this%np = 0
   end subroutine vv10_response_release

   subroutine vv10_response_respond(this, npts, ncol, y, dv)
      !! dv(:, :, k) = the response of `v` to the fields y(:, :, k), k = 1..ncol.
      type(trc_vv10_state_t), intent(in) :: this
      integer, intent(in) :: npts, ncol
      real(dp), intent(in) :: y(4, npts, ncol)
      real(dp), intent(inout) :: dv(4, npts, ncol)
      real(dp), allocatable :: s(:, :, :)
      integer :: k0, n
      call clear(4*npts, ncol, dv)
      allocate (s(3, VV10_COLUMNS, max(1, this%np)))
      !$acc enter data create(s)
      do k0 = 0, ncol - 1, VV10_COLUMNS
         n = min(VV10_COLUMNS, ncol - k0)
         call sources(this%np, this%at, npts, this%p, n, y(:, :, k0 + 1:k0 + n), s)
         call pairs(this%np, this%at, npts, this%pj, this%p, n, y(:, :, k0 + 1:k0 + n), s, dv(:, :, k0 + 1:k0 + n))
      end do
      !$acc exit data delete(s)
   end subroutine vv10_response_respond

   subroutine clear(m, n, a)
      !! One flat index: n is a few columns, and nvfortran 26.5 has skipped the last outer slice
      !! of a two-index loop with a small outer extent.
      integer, intent(in) :: m, n
      real(dp), intent(inout) :: a(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         a(i) = 0.0_dp
      end do
   end subroutine clear

   subroutine points(np, at, npts, r, w, y, c, kvv, pj, p)
      integer, intent(in) :: np, npts
      integer, intent(in) :: at(np)
      real(dp), intent(in) :: r(3, npts), w(npts), y(4, npts)
      real(dp), intent(in) :: c, kvv
      real(dp), intent(inout) :: pj(J_ROWS, np), p(P_ROWS, np)
      integer :: i
      do concurrent(i=1:np)
         call point_item(r(1, at(i)), w(at(i)), y(1, at(i)), c, kvv, pj(1, i), p(1, i))
      end do
   end subroutine points

   pure subroutine point_item(r, w, y, c, kvv, pj, p)
      !! K = kvv n^(1/6) and W0 = sqrt(t), t = C sigma^2/n^4 + (4 pi/3) n, with their derivatives.
      !$acc routine seq
      real(dp), intent(in) :: r(3), y(4)
      real(dp), intent(in) :: w, c, kvv
      real(dp), intent(inout) :: pj(J_ROWS), p(P_ROWS)
      real(dp) :: n, sigma, k, o, t1, ts, t11, t1s, tss, cn4
      integer :: q
      n = y(1)
      sigma = y(2)*y(2) + y(3)*y(3) + y(4)*y(4)
      k = kvv*n**(1.0_dp/6.0_dp)
      cn4 = c/n**4
      o = sqrt(cn4*sigma*sigma + PI43*n)
      do q = 1, 3
         pj(q) = r(q)
         p(P_G + q - 1) = y(1 + q)
      end do
      pj(4) = k
      pj(5) = o
      pj(6) = w*n
      p(P_W) = w
      p(P_N) = n
      p(P_K1) = k/(6.0_dp*n)
      p(P_K2) = -5.0_dp*k/(36.0_dp*n*n)
      t1 = -4.0_dp*cn4*sigma*sigma/n + PI43
      ts = 2.0_dp*cn4*sigma
      t11 = 20.0_dp*cn4*sigma*sigma/(n*n)
      t1s = -8.0_dp*cn4*sigma/n
      tss = 2.0_dp*cn4
      p(P_O1) = 0.5_dp*t1/o
      p(P_OS) = 0.5_dp*ts/o
      p(P_O11) = (0.5_dp*t11 - p(P_O1)*p(P_O1))/o
      p(P_O1S) = (0.5_dp*t1s - p(P_O1)*p(P_OS))/o
      p(P_OSS) = (0.5_dp*tss - p(P_OS)*p(P_OS))/o
   end subroutine point_item

   subroutine ground(np, at, npts, beta, pj, p, v)
      integer, intent(in) :: np, npts
      integer, intent(in) :: at(np)
      real(dp), intent(in) :: beta
      real(dp), intent(in) :: pj(J_ROWS, np)
      real(dp), intent(inout) :: p(P_ROWS, np), v(4, npts)
      integer :: i
      call clear(4, npts, v)
      ! A plain do on the host, here and in `pairs`: ifx 2026.0 returns what a body's own reduction
      ! gives as exactly 0 under do concurrent (trc_vv10's vv10_kernel).
#ifdef TRC_DEVICE
      do concurrent(i=1:np)
         call ground_item(TRC_DC_INDEX(i), np, beta, pj, p(1, i), v(1, at(i)))
      end do
#else
      do i = 1, np
         call ground_item(i, np, beta, pj, p(1, i), v(1, at(i)))
      end do
#endif
   end subroutine ground

   pure subroutine ground_item(i, np, beta, pj, p, v)
      !$acc routine seq
      integer, intent(in) :: i, np
      real(dp), intent(in) :: beta
      real(dp), intent(in) :: pj(J_ROWS, np)
      real(dp), intent(inout) :: p(P_ROWS), v(4)
      real(dp) :: r2, g, gp, a, phi, t, sf, su, sw, saa, sb, sc
      integer :: j, q
      sf = 0.0_dp
      su = 0.0_dp
      sw = 0.0_dp
      saa = 0.0_dp
      sb = 0.0_dp
      sc = 0.0_dp
      do j = 1, np
         r2 = (pj(1, i) - pj(1, j))**2 + (pj(2, i) - pj(2, j))**2 + (pj(3, i) - pj(3, j))**2
         g = 1.0_dp/(r2*pj(5, i) + pj(4, i))
         gp = 1.0_dp/(r2*pj(5, j) + pj(4, j))
         ! 1/s = g gp/(g + gp) of the inverses.
         t = g*gp/(g + gp)
         phi = -1.5_dp*g*gp*t*pj(6, j)
         a = g + t
         sf = sf + phi
         su = su - phi*a
         sw = sw - phi*a*r2
         t = phi*(a*a + g*g + t*t)
         saa = saa + t
         sb = sb + t*r2
         sc = sc + t*r2*r2
      end do
      p(P_U) = su
      p(P_WW) = sw
      p(P_A) = saa
      p(P_B) = sb
      p(P_C) = sc
      v(1) = p(P_W)*(beta + sf + p(P_N)*(su*p(P_K1) + sw*p(P_O1)))
      do q = 1, 3
         v(1 + q) = p(P_W)*2.0_dp*p(P_N)*sw*p(P_OS)*p(P_G + q - 1)
      end do
   end subroutine ground_item

   pure subroutine local_changes(p, y, dk, do0, dsig)
      !! The first-order K, W0 and sigma of a point.
      !$acc routine seq
      real(dp), intent(in) :: p(P_ROWS), y(4)
      real(dp), intent(out) :: dk, do0, dsig
      dsig = 2.0_dp*(p(P_G)*y(2) + p(P_G + 1)*y(3) + p(P_G + 2)*y(4))
      dk = p(P_K1)*y(1)
      do0 = p(P_O1)*y(1) + p(P_OS)*dsig
   end subroutine local_changes

   subroutine sources(np, at, npts, p, n, y, s)
      !! w dn, w n dK and w n dW0 of every point.
      integer, intent(in) :: np, npts, n
      integer, intent(in) :: at(np)
      real(dp), intent(in) :: p(P_ROWS, np), y(4, npts, n)
      real(dp), intent(inout) :: s(3, VV10_COLUMNS, np)
      integer :: t, i, k
      real(dp) :: dk, do0, dsig
      do concurrent(t=0:np*n - 1) local(i, k, dk, do0, dsig)
         i = t/n + 1
         k = mod(t, n) + 1
         call local_changes(p(1, i), y(1, at(i), k), dk, do0, dsig)
         s(1, k, i) = p(P_W, i)*y(1, at(i), k)
         s(2, k, i) = p(P_W, i)*p(P_N, i)*dk
         s(3, k, i) = p(P_W, i)*p(P_N, i)*do0
      end do
   end subroutine sources

   subroutine pairs(np, at, npts, pj, p, n, y, s, dv)
      integer, intent(in) :: np, npts, n
      integer, intent(in) :: at(np)
      real(dp), intent(in) :: pj(J_ROWS, np), p(P_ROWS, np), y(4, npts, n), s(3, VV10_COLUMNS, np)
      real(dp), intent(inout) :: dv(4, npts, n)
      integer :: i
#ifdef TRC_DEVICE
      do concurrent(i=1:np)
         call pairs_item(TRC_DC_INDEX(i), np, at, npts, pj, p, n, y, s, dv)
      end do
#else
      do i = 1, np
         call pairs_item(i, np, at, npts, pj, p, n, y, s, dv)
      end do
#endif
   end subroutine pairs

   pure subroutine pairs_item(i, np, at, npts, pj, p, n, y, s, dv)
      !! The inner sums dF, dU, dW of every column, then the derivative of trc_vv10's
      !! v_rho = beta + F + n (U K' + W W0_rho) and v_sigma = n W W0_sigma.
      !$acc routine seq
      integer, intent(in) :: i, np, npts, n
      integer, intent(in) :: at(np)
      real(dp), intent(in) :: pj(J_ROWS, np), p(P_ROWS, np), y(4, npts, n), s(3, VV10_COLUMNS, np)
      real(dp), intent(inout) :: dv(4, npts, n)
      real(dp) :: sum3(3, VV10_COLUMNS)
      real(dp) :: r2, g, gp, t, a, ap, phi, phi1, phip, phi1p, x, u
      real(dp) :: dk, do0, dsig, df, du, dw, dn, vs, dvn, dvs
      integer :: j, k, q
      do k = 1, n
         do q = 1, 3
            sum3(q, k) = 0.0_dp
         end do
      end do
      do j = 1, np
         r2 = (pj(1, i) - pj(1, j))**2 + (pj(2, i) - pj(2, j))**2 + (pj(3, i) - pj(3, j))**2
         g = 1.0_dp/(r2*pj(5, i) + pj(4, i))
         gp = 1.0_dp/(r2*pj(5, j) + pj(4, j))
         t = g*gp/(g + gp)
         phi = -1.5_dp*g*gp*t
         a = g + t
         ap = gp + t
         phi1 = -phi*a
         phip = -phi*ap
         phi1p = phi*(a*ap + t*t)
         do k = 1, n
            x = s(2, k, j) + r2*s(3, k, j)
            u = s(1, k, j)*phi1 + x*phi1p
            sum3(1, k) = sum3(1, k) + s(1, k, j)*phi + x*phip
            sum3(2, k) = sum3(2, k) + u
            sum3(3, k) = sum3(3, k) + u*r2
         end do
      end do
      vs = p(P_N, i)*p(P_WW, i)*p(P_OS, i)
      do k = 1, n
         call local_changes(p(1, i), y(1, at(i), k), dk, do0, dsig)
         dn = y(1, at(i), k)
         df = sum3(1, k) + p(P_U, i)*dk + p(P_WW, i)*do0
         du = sum3(2, k) + p(P_A, i)*dk + p(P_B, i)*do0
         dw = sum3(3, k) + p(P_B, i)*dk + p(P_C, i)*do0
         dvn = df + dn*(p(P_U, i)*p(P_K1, i) + p(P_WW, i)*p(P_O1, i)) &
               + p(P_N, i)*(du*p(P_K1, i) + p(P_U, i)*p(P_K2, i)*dn + dw*p(P_O1, i) &
                            + p(P_WW, i)*(p(P_O11, i)*dn + p(P_O1S, i)*dsig))
         dvs = dn*p(P_WW, i)*p(P_OS, i) &
               + p(P_N, i)*(dw*p(P_OS, i) + p(P_WW, i)*(p(P_O1S, i)*dn + p(P_OSS, i)*dsig))
         dv(1, at(i), k) = p(P_W, i)*dvn
         do q = 1, 3
            dv(1 + q, at(i), k) = p(P_W, i)*2.0_dp*(dvs*p(P_G + q - 1, i) + vs*y(1 + q, at(i), k))
         end do
      end do
   end subroutine pairs_item

end module trc_vv10_response
