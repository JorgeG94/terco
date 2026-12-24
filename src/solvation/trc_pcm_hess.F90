!
! The dense part of the PCM's second derivatives: the cavity's and the charges'.
!
#include "inc/trc_dc_index.inc"

module trc_pcm_hess
   !!
   !! Second derivatives of the solvation energy at a fixed density, E = v^T K^-1 R v/2, and the first
   !! derivatives of its charges. The notation is trc_pcm's: K = S - c D A S, R = -f_eps I + c D A,
   !! c = f_eps/(2 pi), or c = 0 in C-PCM. With K q = R v, K^T l = v and the symmetrised charges
   !! s = (q + R^T l)/2,
   !!
   !!   E^x  = s.v^x + (l.R^x v - l.K^x q)/2
   !!   E^xy = s.v^xy + s^y.v^x + (l^y.a^x + r^x.v^y - b^x.q^y)/2 + l.(R^xy v - K^xy q)/2
   !!
   !!   a^x = R^x v - K^x q,   r^x = R^xT l,   b^x = K^xT l
   !!   K q^x = a^x + R v^x,   K^T l^x = v^x - b^x,   s^x = (q^x + r^x + R^T l^x)/2
   !!
   !! so everything first-order is a matrix of points by coordinates, from one solve with 3 natm right-hand
   !! sides, and the products are GEMMs. With t = v + S q, u = A t, w = D^T l, m = l - c A w, and L^x the
   !! derivative of ln F (F the switching function: A^x = A L^x, S_ii^x = -S_ii L^x),
   !!
   !!   a^x = c D^x u - S^x q + c D A (L^x t + S^x q)
   !!   r^x = c A (D^xT l + w L^x),   b^x = S^x m - S r^x
   !!   l.(R^xy v - K^xy q)/2 = (c l.D^xy u - m.S^xy q)/2
   !!        + sum_i [(c w A t - m S_ii q)_i L^x_i L^y_i + (c w A t + m S_ii q)_i L^xy_i]/2
   !!        + [c D^xT l.(A t L^y) + r^x.S^y q]/2 + the same with x and y exchanged
   !!
   !! A point moves with its atom and keeps its normal and its exponent, so S_ij and D_ij depend on
   !! r_i - r_j alone, and points of one atom do not contribute.
   !!
   !! Every item owns a row of its point, except those that add 3 by 3 blocks to the Hessian. All arrays
   !! are device-resident. The Hessian is formed in halves: H = half + half^T.
   !!
   use pic_types, only: dp
   use trc_constants, only: PI
   use trc_linalg, only: trc_linalg_t
   use trc_pcm, only: trc_pcm_t, PCM_MODEL_IEFPCM, pcm_s_fill, pcm_da_fill
   implicit none
   private
   public :: pcm_hess_nuclear_potential, pcm_hess_charges

contains

   subroutine pcm_hess_nuclear_potential(this, natm, at_z, at_r, dv, half)
      !! The nuclei's part of the potential's derivatives: added to dv(point, x, atom), and their second
      !! ones with the charges this%q to `half`.
      class(trc_pcm_t), intent(in) :: this
      integer, intent(in) :: natm
      real(dp), intent(in) :: at_z(natm), at_r(3, natm)
      real(dp), intent(inout) :: dv(this%surface%n_points, 3, natm), half(3, natm, 3, natm)
      integer :: k, n
      n = this%surface%n_points
      do concurrent(k=1:n)
         call nuclear_item(TRC_DC_INDEX(k), n, natm, this%surface%coords, this%surface%zeta, this%surface%parent, &
                           at_z, at_r, dv)
      end do
#ifdef TRC_DEVICE
      do concurrent(k=1:n)
         call nuclear_second_item(TRC_DC_INDEX(k), n, natm, this%surface%coords, this%surface%zeta, &
                                  this%surface%parent, this%q, at_z, at_r, half)
      end do
#else
      ! The items share `half`: a plain loop on the host (trc_pcm_grad's note).
      do k = 1, n
         call nuclear_second_item(k, n, natm, this%surface%coords, this%surface%zeta, &
                                  this%surface%parent, this%q, at_z, at_r, half)
      end do
#endif
   end subroutine pcm_hess_nuclear_potential

   subroutine pcm_hess_charges(this, la, natm, at_r, dv, dq, half)
      !! dq(point, coordinate): the derivatives s^x of the charges at a fixed density, and in `half` every
      !! term of E^xy but s.v^xy. `this` holds v and q of the density; dv is v^x, whole.
      class(trc_pcm_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: natm
      real(dp), intent(in) :: at_r(3, natm)
      real(dp), intent(in) :: dv(this%surface%n_points, 3*natm)
      real(dp), intent(out) :: dq(this%surface%n_points, 3*natm)
      real(dp), intent(inout) :: half(3*natm, 3*natm)

      real(dp), allocatable :: smat(:, :), dmat(:, :)
      real(dp), allocatable :: lam(:), q(:), sq(:), w(:), m(:), u(:), wl(:), wll(:), clam(:)
      real(dp), allocatable :: lx(:, :), sqx(:, :), smx(:, :), dux(:, :), dlx(:, :)
      real(dp), allocatable :: ax(:, :), rx(:, :), bx(:, :), qx(:, :), lamx(:, :), work(:, :)
      real(dp) :: c, f, sii
      logical :: ief
      integer :: ik, n, n3, i, k

      n = this%surface%n_points
      n3 = 3*natm
      ief = this%model == PCM_MODEL_IEFPCM
      f = this%f_eps
      c = merge(f/(2.0_dp*PI), 0.0_dp, ief)
      allocate (smat(n, n), lam(n), q(n), sq(n), w(n), m(n), u(n), wl(n), wll(n), clam(n))
      allocate (lx(n, n3), sqx(n, n3), smx(n, n3), dux(n, n3), dlx(n, n3))
      !$acc enter data create(smat, lam, q, sq, w, m, u, wl, wll, clam, lx, sqx, smx, dux, dlx)
      call pcm_s_fill(n, this%surface%coords, this%surface%zeta, this%surface%switch_f, smat)
      do concurrent(i=1:n)
         lam(i) = this%v(i)
         q(i) = -f*this%v(i)
         w(i) = 0.0_dp
      end do
      call la%getrs("T", n, 1, this%kmat, n, this%ipiv, lam, n)
      if (ief) then
         allocate (dmat(n, n))
         !$acc enter data create(dmat)
         do concurrent(i=1:n)
            wl(i) = 1.0_dp
         end do
         call pcm_da_fill(n, this%surface%coords, this%surface%normals, this%surface%zeta, this%surface%r_parent, wl, dmat)
         call la%gemv("N", n, n, 1.0_dp, this%rmat, n, this%v, 0.0_dp, q)
         call la%gemv("T", n, n, 1.0_dp, dmat, n, lam, 0.0_dp, w)
      end if
      call la%getrs("N", n, 1, this%kmat, n, this%ipiv, q, n)
      call la%gemv("N", n, n, 1.0_dp, smat, n, q, 0.0_dp, sq)
      do concurrent(i=1:n)
         u(i) = this%surface%area(i)*(this%v(i) + sq(i))
         m(i) = lam(i) - c*this%surface%area(i)*w(i)
         clam(i) = c*lam(i)
      end do

      do concurrent(i=1:n)
         call log_switch_item(TRC_DC_INDEX(i), n, natm, this%surface%coords, this%surface%parent, at_r, &
                              this%surface%r_switch, this%surface%r_inner, lx)
      end do
      do concurrent(i=1:n)
         call first_item(TRC_DC_INDEX(i), n, natm, this%surface%coords, this%surface%normals, this%surface%zeta, &
                         this%surface%parent, q, m, u, lam, sqx, smx, dux, dlx)
      end do
      do concurrent(ik=1:n*n3) local(i, k, sii)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         sii = this%surface%zeta(i)*sqrt(2.0_dp/PI)/this%surface%switch_f(i)
         sqx(i, k) = sqx(i, k) - sii*q(i)*lx(i, k)
         smx(i, k) = smx(i, k) - sii*m(i)*lx(i, k)
      end do

      allocate (ax(n, n3), rx(n, n3), bx(n, n3), qx(n, n3), lamx(n, n3), work(n, n3))
      !$acc enter data create(ax, rx, bx, qx, lamx, work)
      do concurrent(ik=1:n*n3) local(i, k)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         rx(i, k) = c*this%surface%area(i)*(dlx(i, k) + w(i)*lx(i, k))
         ax(i, k) = c*dux(i, k) - sqx(i, k)
         work(i, k) = u(i)*lx(i, k) + this%surface%area(i)*sqx(i, k)
         bx(i, k) = smx(i, k)
         dq(i, k) = 0.0_dp
      end do
      if (ief) then
         call la%gemm_mat(dmat, work, ax, alpha=c, beta=1.0_dp)
         call la%gemm_mat(smat, rx, bx, alpha=-1.0_dp, beta=1.0_dp)
      end if
      do concurrent(ik=1:n*n3) local(i, k)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         qx(i, k) = ax(i, k) - merge(0.0_dp, f*dv(i, k), ief)
         lamx(i, k) = dv(i, k) - bx(i, k)
      end do
      if (ief) call la%gemm_mat(this%rmat, dv, qx, beta=1.0_dp)
      call la%getrs("N", n, n3, this%kmat, n, this%ipiv, qx, n)
      call la%getrs("T", n, n3, this%kmat, n, this%ipiv, lamx, n)
      if (ief) call la%gemm_mat(this%rmat, lamx, dq, transa="T")
      do concurrent(ik=1:n*n3) local(i, k)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         dq(i, k) = 0.5_dp*(qx(i, k) + rx(i, k) + dq(i, k) - merge(0.0_dp, f*lamx(i, k), ief))
      end do

      ! The products of first derivatives. All but the last two are half of a symmetric sum.
      call la%gemm_mat(dv, dq, half, transa="T", alpha=0.5_dp, beta=1.0_dp)
      call la%gemm_mat(lamx, ax, half, transa="T", alpha=0.25_dp, beta=1.0_dp)
      call la%gemm_mat(rx, dv, half, transa="T", alpha=0.25_dp, beta=1.0_dp)
      call la%gemm_mat(bx, qx, half, transa="T", alpha=-0.25_dp, beta=1.0_dp)
      do concurrent(i=1:n) local(sii)
         sii = this%surface%zeta(i)*sqrt(2.0_dp/PI)/this%surface%switch_f(i)
         wll(i) = 0.5_dp*(c*w(i)*u(i) - m(i)*sii*q(i))
         wl(i) = 0.5_dp*(c*w(i)*u(i) + m(i)*sii*q(i))
      end do
      do concurrent(ik=1:n*n3) local(i, k)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         work(i, k) = wll(i)*lx(i, k) + c*u(i)*dlx(i, k)
      end do
      call la%gemm_mat(work, lx, half, transa="T", alpha=0.5_dp, beta=1.0_dp)
      call la%gemm_mat(rx, sqx, half, transa="T", alpha=0.5_dp, beta=1.0_dp)

#ifdef TRC_DEVICE
      do concurrent(i=1:n)
         call second_item(TRC_DC_INDEX(i), n, natm, this%surface%coords, this%surface%normals, this%surface%zeta, &
                          this%surface%parent, m, q, clam, u, half)
      end do
#else
      ! The items share `half`: a plain loop on the host (trc_pcm_grad's note).
      do i = 1, n
         call second_item(i, n, natm, this%surface%coords, this%surface%normals, this%surface%zeta, &
                          this%surface%parent, m, q, clam, u, half)
      end do
#endif
#ifdef TRC_DEVICE
      do concurrent(i=1:n)
         call log_switch_second_item(TRC_DC_INDEX(i), n, natm, this%surface%coords, this%surface%parent, at_r, &
                                     this%surface%r_switch, this%surface%r_inner, wl, half)
      end do
#else
      do i = 1, n
         call log_switch_second_item(i, n, natm, this%surface%coords, this%surface%parent, at_r, &
                                     this%surface%r_switch, this%surface%r_inner, wl, half)
      end do
#endif

      if (ief) then
         !$acc exit data delete(dmat)
         deallocate (dmat)
      end if
      !$acc exit data delete(ax, rx, bx, qx, lamx, work)
      !$acc exit data delete(smat, lam, q, sq, w, m, u, wl, wll, clam, lx, sqx, smx, dux, dlx)
   end subroutine pcm_hess_charges

   pure subroutine radial(r2, z, g, p, h)
      !! Of s(r) = erf(z r)/r: g = -s'/r, p = g'/r, h = p'/r. They are 2 z/sqrt(pi) (2 z^2)^m F_m(z^2 r^2), up to
      !! the sign, and the closed forms lose digits for close points; there the Boys functions' series.
      !$acc routine seq
      real(dp), intent(in) :: r2, z
      real(dp), intent(out) :: g, p, h
      real(dp) :: t, et, f1, f2, f3, term, a, ri2, erfr
      integer :: i
      t = z*z*r2
      et = exp(-t)
      a = 2.0_dp*z/sqrt(PI)
      if (t < 1.0_dp) then
         term = 1.0_dp/7.0_dp
         f3 = term
         do i = 1, 18
            term = term*2.0_dp*t/real(7 + 2*i, dp)
            f3 = f3 + term
         end do
         f3 = et*f3
         f2 = (2.0_dp*t*f3 + et)/5.0_dp
         f1 = (2.0_dp*t*f2 + et)/3.0_dp
         a = a*2.0_dp*z*z
         g = a*f1
         a = a*2.0_dp*z*z
         p = -a*f2
         h = a*2.0_dp*z*z*f3
      else
         ri2 = 1.0_dp/r2
         erfr = erf(sqrt(t))/sqrt(r2)
         g = (erfr - a*et)*ri2
         p = (a*et*(2.0_dp*z*z + 3.0_dp*ri2) - 3.0_dp*erfr*ri2)*ri2
         h = (15.0_dp*erfr*ri2*ri2 - a*et*(4.0_dp*z**4 + 10.0_dp*z*z*ri2 + 15.0_dp*ri2*ri2))*ri2
      end if
   end subroutine radial

   pure subroutine nuclear_item(k, n, natm, coords, zeta, parent, at_z, at_r, dv)
      !! Point k's row of the nuclear potential's derivatives.
      !$acc routine seq
      integer, intent(in) :: k, n, natm
      real(dp), intent(in) :: coords(3, n), zeta(n), at_z(natm), at_r(3, natm)
      integer, intent(in) :: parent(n)
      real(dp), intent(inout) :: dv(n, 3, natm)
      real(dp) :: g, p, h, f
      real(dp) :: d(3)
      integer :: ia, x, pa
      pa = parent(k)
      do ia = 1, natm
         if (ia == pa) cycle
         do x = 1, 3
            d(x) = coords(x, k) - at_r(x, ia)
         end do
         call radial(d(1)*d(1) + d(2)*d(2) + d(3)*d(3), zeta(k), g, p, h)
         do x = 1, 3
            f = at_z(ia)*g*d(x)
            dv(k, x, ia) = dv(k, x, ia) + f
            dv(k, x, pa) = dv(k, x, pa) - f
         end do
      end do
   end subroutine nuclear_item

   pure subroutine nuclear_second_item(k, n, natm, coords, zeta, parent, q, at_z, at_r, half)
      !! Point k's charge in the nuclei's second derivatives.
      !$acc routine seq
      integer, intent(in) :: k, n, natm
      real(dp), intent(in) :: coords(3, n), zeta(n), q(n), at_z(natm), at_r(3, natm)
      integer, intent(in) :: parent(n)
      real(dp), intent(inout) :: half(3, natm, 3, natm)
      real(dp) :: g, p, h
      real(dp) :: d(3), block(3, 3)
      integer :: ia, x, y
      do ia = 1, natm
         if (ia == parent(k)) cycle
         do x = 1, 3
            d(x) = coords(x, k) - at_r(x, ia)
         end do
         call radial(d(1)*d(1) + d(2)*d(2) + d(3)*d(3), zeta(k), g, p, h)
         do y = 1, 3
            do x = 1, 3
               block(x, y) = -q(k)*at_z(ia)*p*d(x)*d(y)
            end do
            block(y, y) = block(y, y) - q(k)*at_z(ia)*g
         end do
         call add_block(parent(k), TRC_DC_INDEX(ia), natm, block, half)
      end do
   end subroutine nuclear_second_item

   pure subroutine add_block(ia, ja, natm, block, half)
      !! The second derivatives `block` in r_ia - r_ja of a term, to `half`.
      !$acc routine seq
      integer, intent(in) :: ia, ja, natm
      real(dp), intent(in) :: block(3, 3)
      real(dp), intent(inout) :: half(3, natm, 3, natm)
      integer :: x, y
      do y = 1, 3
         do x = 1, 3
            !$acc atomic update
            half(x, ia, y, ia) = half(x, ia, y, ia) + 0.5_dp*block(x, y)
            !$acc atomic update
            half(x, ja, y, ja) = half(x, ja, y, ja) + 0.5_dp*block(x, y)
            !$acc atomic update
            half(x, ia, y, ja) = half(x, ia, y, ja) - block(x, y)
         end do
      end do
   end subroutine add_block

   pure subroutine log_switch(d, r_switch, r_inner, f1, f2)
      !! Of ln h((|d| - r_inner)/r_switch), h trc_pcm's pcm_switch_h: the gradient is f1 d, the second
      !! derivatives f1 I + f2 d d^T. Zero outside the switching shell.
      !$acc routine seq
      real(dp), intent(in) :: d(3)
      real(dp), intent(in) :: r_switch, r_inner
      real(dp), intent(out) :: f1, f2
      real(dp) :: r, x, h, h1, h2
      f1 = 0.0_dp
      f2 = 0.0_dp
      r = sqrt(d(1)*d(1) + d(2)*d(2) + d(3)*d(3))
      x = (r - r_inner)/r_switch
      if (x <= 0.0_dp .or. x >= 1.0_dp) return
      h = x**3*(10.0_dp - 15.0_dp*x + 6.0_dp*x**2)
      h1 = 30.0_dp*x*x*(1.0_dp - x)*(1.0_dp - x)/h
      h2 = 60.0_dp*x*(1.0_dp - 3.0_dp*x + 2.0_dp*x*x)/h
      f1 = h1/(r_switch*r)
      f2 = ((h2 - h1*h1)/(r_switch*r_switch) - f1)/(r*r)
   end subroutine log_switch

   pure subroutine log_switch_item(i, n, natm, coords, parent, at_r, r_switch, r_inner, lx)
      !! Point i's row of the derivatives of ln F.
      !$acc routine seq
      integer, intent(in) :: i, n, natm
      real(dp), intent(in) :: coords(3, n), at_r(3, natm), r_switch(natm), r_inner(natm)
      integer, intent(in) :: parent(n)
      real(dp), intent(out) :: lx(n, 3, natm)
      real(dp) :: f1, f2
      real(dp) :: d(3), own(3)
      integer :: ia, x
      own = 0.0_dp
      do ia = 1, natm
         do x = 1, 3
            lx(i, x, ia) = 0.0_dp
         end do
         if (ia == parent(i)) cycle
         do x = 1, 3
            d(x) = coords(x, i) - at_r(x, ia)
         end do
         call log_switch(d, r_switch(ia), r_inner(ia), f1, f2)
         do x = 1, 3
            lx(i, x, ia) = -f1*d(x)
            own(x) = own(x) + f1*d(x)
         end do
      end do
      do x = 1, 3
         lx(i, x, parent(i)) = own(x)
      end do
   end subroutine log_switch_item

   pure subroutine log_switch_second_item(i, n, natm, coords, parent, at_r, r_switch, r_inner, weight, half)
      !! weight(i) times the second derivatives of point i's ln F.
      !$acc routine seq
      integer, intent(in) :: i, n, natm
      real(dp), intent(in) :: coords(3, n), at_r(3, natm), r_switch(natm), r_inner(natm), weight(n)
      integer, intent(in) :: parent(n)
      real(dp), intent(inout) :: half(3, natm, 3, natm)
      real(dp) :: f1, f2
      real(dp) :: d(3), block(3, 3)
      integer :: ia, x, y
      do ia = 1, natm
         if (ia == parent(i)) cycle
         do x = 1, 3
            d(x) = coords(x, i) - at_r(x, ia)
         end do
         call log_switch(d, r_switch(ia), r_inner(ia), f1, f2)
         if (f1 == 0.0_dp .and. f2 == 0.0_dp) cycle
         do y = 1, 3
            do x = 1, 3
               block(x, y) = weight(i)*f2*d(x)*d(y)
            end do
            block(y, y) = block(y, y) + weight(i)*f1
         end do
         call add_block(parent(i), TRC_DC_INDEX(ia), natm, block, half)
      end do
   end subroutine log_switch_second_item

   pure subroutine first_item(i, n, natm, coords, normals, zeta, parent, q, m, u, lam, sqx, smx, dux, dlx)
      !! Point i's rows of S^x q, S^x m, D^x u and D^xT lam, S_ii^x apart.
      !$acc routine seq
      integer, intent(in) :: i, n, natm
      real(dp), intent(in) :: coords(3, n), normals(3, n), zeta(n), q(n), m(n), u(n), lam(n)
      integer, intent(in) :: parent(n)
      real(dp), intent(out) :: sqx(n, 3, natm), smx(n, 3, natm), dux(n, 3, natm), dlx(n, 3, natm)
      real(dp) :: g, p, h, dn, dni, s
      real(dp) :: d(3), t(4), own(3, 4)
      integer :: j, x, ia, ja
      ia = parent(i)
      do ja = 1, natm
         do x = 1, 3
            sqx(i, x, ja) = 0.0_dp
            smx(i, x, ja) = 0.0_dp
            dux(i, x, ja) = 0.0_dp
            dlx(i, x, ja) = 0.0_dp
         end do
      end do
      own = 0.0_dp
      do j = 1, n
         ja = parent(j)
         if (ja == ia) cycle
         do x = 1, 3
            d(x) = coords(x, i) - coords(x, j)
         end do
         call radial(d(1)*d(1) + d(2)*d(2) + d(3)*d(3), zeta(i)*zeta(j)/sqrt(zeta(i)**2 + zeta(j)**2), g, p, h)
         ! D_ij = g d.n_j and D_ji = -g d.n_i.
         dn = d(1)*normals(1, j) + d(2)*normals(2, j) + d(3)*normals(3, j)
         dni = d(1)*normals(1, i) + d(2)*normals(2, i) + d(3)*normals(3, i)
         do x = 1, 3
            s = -g*d(x)
            t(1) = s*q(j)
            t(2) = s*m(j)
            t(3) = (g*normals(x, j) + p*dn*d(x))*u(j)
            t(4) = -(g*normals(x, i) + p*dni*d(x))*lam(j)
            sqx(i, x, ja) = sqx(i, x, ja) - t(1)
            smx(i, x, ja) = smx(i, x, ja) - t(2)
            dux(i, x, ja) = dux(i, x, ja) - t(3)
            dlx(i, x, ja) = dlx(i, x, ja) - t(4)
            own(x, 1) = own(x, 1) + t(1)
            own(x, 2) = own(x, 2) + t(2)
            own(x, 3) = own(x, 3) + t(3)
            own(x, 4) = own(x, 4) + t(4)
         end do
      end do
      do x = 1, 3
         sqx(i, x, ia) = own(x, 1)
         smx(i, x, ia) = own(x, 2)
         dux(i, x, ia) = own(x, 3)
         dlx(i, x, ia) = own(x, 4)
      end do
   end subroutine first_item

   pure subroutine second_item(i, n, natm, coords, normals, zeta, parent, m, q, clam, u, half)
      !! Row i of (c l.D^xy u - m.S^xy q)/2 off the diagonal. The points of an atom are consecutive, so an
      !! atom's are gathered before they are added.
      !$acc routine seq
      integer, intent(in) :: i, n, natm
      real(dp), intent(in) :: coords(3, n), normals(3, n), zeta(n), m(n), q(n), clam(n), u(n)
      integer, intent(in) :: parent(n)
      real(dp), intent(inout) :: half(3, natm, 3, natm)
      real(dp) :: g, p, h, dn, ws, wd
      real(dp) :: d(3), block(3, 3)
      integer :: j, x, y
      block = 0.0_dp
      do j = 1, n
         if (parent(j) == parent(i)) cycle
         do x = 1, 3
            d(x) = coords(x, i) - coords(x, j)
         end do
         call radial(d(1)*d(1) + d(2)*d(2) + d(3)*d(3), zeta(i)*zeta(j)/sqrt(zeta(i)**2 + zeta(j)**2), g, p, h)
         dn = d(1)*normals(1, j) + d(2)*normals(2, j) + d(3)*normals(3, j)
         ws = -0.5_dp*m(i)*q(j)
         wd = 0.5_dp*clam(i)*u(j)
         do y = 1, 3
            do x = 1, 3
               block(x, y) = block(x, y) + (wd*h*dn - ws*p)*d(x)*d(y) &
                             + wd*p*(normals(x, j)*d(y) + d(x)*normals(y, j))
            end do
            block(y, y) = block(y, y) + wd*p*dn - ws*g
         end do
         if (j < n) then
            if (parent(j + 1) == parent(j)) cycle
         end if
         call add_block(parent(i), parent(j), natm, block, half)
         block = 0.0_dp
      end do
   end subroutine second_item

end module trc_pcm_hess
