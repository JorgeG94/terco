#include "inc/trc_dc_index.inc"

module trc_xc_d2
   !!
   !! The grid launches of the analytic Hessian's exchange-correlation terms, for trc_xc_hess.
   !!
   !! Everything is written in the fields a functional sees at a point: for each spin (or the
   !! total density of a closed shell) y = (rho, d rho/dx, d rho/dy, d rho/dz) and, for a
   !! meta-GGA, tau. `v` is the energy's gradient in them and `f` its second derivative, both
   !! times the quadrature weight. A potential matrix is V = M + M^T with
   !!
   !!   M_uv = int phi_u z_v + sum_k d_k phi_u z^k_v,
   !!   z = v_rho phi/2 + sum_k v_k d_k phi,   z^k = v_tau d_k phi/4.
   !!
   !! A chunk is a set of the grid's point batches. Its arrays hold one block per batch, of
   !! (points x stacked components, local functions x columns), so a batch's work is a few
   !! dense products; `tab` (TAB_ROWS, batches + 1) is where each block starts and how large
   !! it is. Launches run over all the blocks of a chunk at once.
   !!
   !! An LDA runs as a GGA whose gradient derivatives are zero.
   !!
   use pic_types, only: dp
   use trc_collocation, only: collocation_shell, collocation_shell_hessian, collocation_shell_third, NCART_MAX, &
                              NHESS, NTHIRD
   use trc_xc_functional, only: XC_MAX_KERNELS
   use trc_xc_functional_fxc, only: xc_eval_point_fxc_polar, XC_NX, XC_NF
   implicit none
   private
   public :: xc_d2_collocate, xc_d2_gather, xc_d2_fields, xc_d2_kernel, xc_d2_kernel_along, xc_d2_respond
   public :: xc_d2_respond_blocks, xc_d2_potential_rows
   public :: xc_d2_scatter_symmetric, xc_d2_scatter_half
   public :: xc_d2_moved_fields, xc_d2_moved_store, xc_d2_moved_rows, xc_d2_moved_scatter, xc_d2_edge_rows, xc_d2_edge_scatter
   public :: xc_d2_block_scatter, xc_d2_column_scatter, xc_d2_pair_contract, xc_d2_same_atom
   public :: TAB_ROWS, T_WORK, T_EL, T_SQ, T_PT, T_AN, T_A2, T_SH, T_NP, T_NL, T_G0, T_AO0, T_SH0, T_LA0, T_NAT, T_AT
   public :: TASK_ROWS, K_EL, K_SQ, K_BATCH, K_LA, K_SLOT

   integer, parameter :: T_WORK = 1, T_EL = 2, T_SQ = 3, T_PT = 4, T_AN = 5, T_A2 = 6, T_SH = 7
   !! Running sums over the chunk's batches: shells x points, points x functions, functions^2,
   !! points, points x atoms, atoms^2, shells.
   integer, parameter :: T_NP = 8, T_NL = 9, T_NAT = 10
   !! The batch's points, functions and atoms.
   integer, parameter :: T_G0 = 11, T_AO0 = 12, T_SH0 = 13, T_LA0 = 14
   !! What precedes the batch in the grid's points, function list, shell list and atom list.
   integer, parameter :: T_AT = 15
   !! Running sum: atoms.
   integer, parameter :: TAB_ROWS = 15

   integer, parameter :: K_EL = 1, K_SQ = 2, K_BATCH = 3, K_LA = 4, K_SLOT = 5
   !! A task is one displaced atom of one batch: the same running sums, the chunk's batch, the
   !! atom's place in the batch (from 0), and the matrix its derivatives go to.
   integer, parameter :: TASK_ROWS = 5

   integer, parameter :: HX(3, 3) = reshape([1, 2, 3, 2, 4, 5, 3, 5, 6], [3, 3])
   !! d_i d_j among the second derivatives.
   integer, parameter :: TX(3, NHESS) = reshape([1, 2, 3, 2, 4, 5, 3, 5, 6, 4, 7, 8, 5, 8, 9, 6, 9, 10], [3, 6])
   !! d_k of second derivative m among the third ones.
   integer, parameter :: NF_SPIN = 5, NF_MAX = 2*NF_SPIN
   !! Fields of a point, of one spin and of two.
   real(dp), parameter :: ALONG_STEP = 1.0e-3_dp
   !! xc_d2_kernel_along's step, the largest relative change of the density or its gradient. The
   !! four-point difference leaves a truncation in its fourth power and a round-off of about 1e-16
   !! over it.
   real(dp), parameter :: ALONG_RHO_MIN = 1.0e-32_dp, ALONG_TMAX = 1.0e30_dp
   !! trc_xc's XC_KXC_RHO_MIN and XC_KXC_TMAX: densities that give zero, and a cap on the step.

contains

   pure integer function owner(t, nb, row, rows, tab) result(k)
      !! The block that holds item t: the last k with tab(row, k) < t.
      !$acc routine seq
      integer, intent(in) :: t, nb, row, rows
      integer, intent(in) :: tab(rows, nb + 1)
      integer :: lo, hi, mid
      lo = 1
      hi = nb
      do while (lo < hi)
         mid = (lo + hi + 1)/2
         if (tab(row, mid) < t) then
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      k = lo
   end function owner

   subroutine xc_d2_collocate(nwork, nb, tab, ncomp, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, nbsh, b_sh, &
                              b_shao, n, ao)
      !! The functions and their first (ncomp = 4) and second (10) derivatives, stacked along
      !! the rows of each batch's block. One item per shell and point.
      integer, intent(in) :: nwork, nb, ncomp, maxnp, nshell, npts, nbsh, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), sh_l(nshell), sh_np(nshell), b_sh(nbsh), b_shao(nbsh)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      real(dp), intent(inout) :: ao(n)
      integer :: t
      do concurrent(t=1:nwork)
         call collocate_item(TRC_DC_INDEX(t), nb, tab, ncomp, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, nbsh, &
                             b_sh, b_shao, n, ao)
      end do
   end subroutine xc_d2_collocate

   pure subroutine collocate_item(t, nb, tab, ncomp, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, nbsh, b_sh, &
                                  b_shao, n, ao)
      !$acc routine seq
      integer, intent(in) :: t, nb, ncomp, maxnp, nshell, npts, nbsh, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), sh_l(nshell), sh_np(nshell), b_sh(nbsh), b_shao(nbsh)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      real(dp), intent(inout) :: ao(n)
      real(dp) :: d(3), c0(NCART_MAX), c1(3, NCART_MAX), c2(NHESS, NCART_MAX)
      integer :: k, tt, np, g, ks, ish, m, at, q
      k = owner(t, nb, T_WORK, TAB_ROWS, tab)
      tt = t - tab(T_WORK, k) - 1
      np = tab(T_NP, k)
      ks = tab(T_SH0, k) + tt/np + 1
      g = mod(tt, np) + 1
      ish = b_sh(ks)
      do q = 1, 3
         d(q) = r(q, tab(T_G0, k) + g) - sh_r(q, ish)
      end do
      if (ncomp > 4) then
         call collocation_shell_hessian(sh_l(ish), sh_np(ish), sh_e(1:sh_np(ish), ish), sh_c(1:sh_np(ish), ish), d, c0, c1, c2)
      else
         call collocation_shell(sh_l(ish), sh_np(ish), sh_e(1:sh_np(ish), ish), sh_c(1:sh_np(ish), ish), d, c0, c1)
      end if
      do m = 1, (sh_l(ish) + 1)*(sh_l(ish) + 2)/2
         at = (tab(T_EL, k) + (b_shao(ks) + m - 1)*np)*ncomp + g
         ao(at) = c0(m)
         do q = 1, 3
            ao(at + q*np) = c1(q, m)
         end do
         if (ncomp > 4) then
            do q = 1, NHESS
               ao(at + (3 + q)*np) = c2(q, m)
            end do
         end if
      end do
   end subroutine collocate_item

   subroutine xc_d2_gather(nsq, nb, tab, nbao, b_ao, nao, nmat, ns, nd, nds, total, d, n, dloc)
      !! The densities d(:, :, 1:nd, 1:nds) over each batch's functions, one after another; summed
      !! over the spins with `total`, else ns = nds.
      integer, intent(in) :: nsq, nb, nbao, nao, nmat, ns, nd, nds, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), b_ao(nbao)
      logical, intent(in) :: total
      real(dp), intent(in) :: d(nao, nao, nmat, nds)
      real(dp), intent(inout) :: dloc(n)
      integer :: t
      do concurrent(t=1:nsq*nd*ns)
         call gather_item(TRC_DC_INDEX(t), nsq, nb, tab, nbao, b_ao, nao, nmat, ns, nd, nds, total, d, n, dloc)
      end do
   end subroutine xc_d2_gather

   pure subroutine gather_item(t, nsq, nb, tab, nbao, b_ao, nao, nmat, ns, nd, nds, total, d, n, dloc)
      !$acc routine seq
      integer, intent(in) :: t, nsq, nb, nbao, nao, nmat, ns, nd, nds, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), b_ao(nbao)
      logical, intent(in) :: total
      real(dp), intent(in) :: d(nao, nao, nmat, nds)
      real(dp), intent(inout) :: dloc(n)
      integer :: id, tt, k, nl, u, v, m, s, au, av
      real(dp) :: x
      id = (t - 1)/nsq
      tt = t - id*nsq
      k = owner(tt, nb, T_SQ, TAB_ROWS, tab)
      tt = tt - tab(T_SQ, k) - 1
      nl = tab(T_NL, k)
      u = mod(tt, nl) + 1
      v = tt/nl + 1
      au = b_ao(tab(T_AO0, k) + u)
      av = b_ao(tab(T_AO0, k) + v)
      m = mod(id, nd) + 1
      if (total) then
         x = 0.0_dp
         do s = 1, nds
            x = x + d(au, av, m, s)
         end do
      else
         x = d(au, av, m, id/nd + 1)
      end if
      dloc(tab(T_SQ, k)*nd*ns + id*nl*nl + tt + 1) = x
   end subroutine gather_item

   subroutine xc_d2_fields(np, nb, tab, nc, ns, nd, ncx, global, nao, ao, nx, x, ldp, y)
      !! The fields of `nd` densities at the chunk's points from the half-transformed
      !! x = (phi, and for a meta-GGA d_k phi) D: y(:, point, density), the point counted in the
      !! chunk, or in the grid with `global`. ao has four components.
      integer, intent(in) :: np, nb, nc, ns, nd, ncx, nao, nx, ldp
      integer, intent(in) :: tab(TAB_ROWS, nb + 1)
      logical, intent(in) :: global
      real(dp), intent(in) :: ao(nao), x(nx)
      real(dp), intent(inout) :: y(nc*ns, ldp, nd)
      integer :: t
      do concurrent(t=1:np*nd*ns)
         call fields_item(TRC_DC_INDEX(t), np, nb, tab, nc, ns, nd, ncx, global, nao, ao, nx, x, ldp, y)
      end do
   end subroutine xc_d2_fields

   pure subroutine fields_item(t, np, nb, tab, nc, ns, nd, ncx, global, nao, ao, nx, x, ldp, y)
      !$acc routine seq
      integer, intent(in) :: t, np, nb, nc, ns, nd, ncx, nao, nx, ldp
      integer, intent(in) :: tab(TAB_ROWS, nb + 1)
      logical, intent(in) :: global
      real(dp), intent(in) :: ao(nao), x(nx)
      real(dp), intent(inout) :: y(nc*ns, ldp, nd)
      real(dp) :: a(NF_SPIN)
      real(dp) :: x0
      integer :: id, tt, k, g, npb, nl, u, q, ia, ix, at, c0
      id = (t - 1)/np
      tt = t - id*np
      k = owner(tt, nb, T_PT, TAB_ROWS, tab)
      g = tt - tab(T_PT, k)
      npb = tab(T_NP, k)
      nl = tab(T_NL, k)
      do q = 1, 5
         a(q) = 0.0_dp
      end do
      do u = 0, nl - 1
         ia = (tab(T_EL, k) + u*npb)*4 + g
         ix = (tab(T_EL, k)*nd*ns + (id*nl + u)*npb)*ncx + g
         x0 = x(ix)
         a(1) = a(1) + ao(ia)*x0
         do q = 1, 3
            a(1 + q) = a(1 + q) + 2.0_dp*ao(ia + q*npb)*x0
         end do
         if (ncx > 1) then
            do q = 1, 3
               a(5) = a(5) + 0.5_dp*ao(ia + q*npb)*x(ix + q*npb)
            end do
         end if
      end do
      at = tt
      if (global) at = tab(T_G0, k) + g
      c0 = (id/nd)*nc
      do q = 1, nc
         y(c0 + q, at, mod(id, nd) + 1) = a(q)
      end do
   end subroutine fields_item

   subroutine xc_d2_kernel(npts, w, nk, kid, coef, nc, ns, npk, y, v, f)
      !! v and f (packed upper triangle, by columns) at every point from the ground state's fields.
      integer, intent(in) :: npts, nk, nc, ns, npk
      integer, intent(in) :: kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      real(dp), intent(in) :: w(npts), y(nc*ns, npts)
      real(dp), intent(inout) :: v(nc*ns, npts), f(npk, npts)
      integer :: g
      do concurrent(g=1:npts)
         call kernel_item(w(g), nk, kid, coef, nc, ns, npk, y(1, g), v(1, g), f(1, g))
      end do
   end subroutine xc_d2_kernel

   pure subroutine kernel_item(w, nk, kid, coef, nc, ns, npk, y, v, f)
      !! The chain rule from the invariants u = (rho_a, rho_b, s_aa, s_ab, s_bb, tau_a, tau_b)
      !! to the fields: f = J^T h J + sum_m (de/du_m) d2 u_m. A closed shell is evaluated at
      !! rho_a = rho_b = rho/2, where de/d rho = de/d rho_a and f = (f_aa + f_ab)/2.
      !$acc routine seq
      real(dp), intent(in) :: w
      integer, intent(in) :: nk, nc, ns, npk
      integer, intent(in) :: kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS), y(nc*ns)
      real(dp), intent(inout) :: v(nc*ns), f(npk)
      real(dp) :: ya(NF_SPIN), yb(NF_SPIN)
      real(dp) :: u(XC_NX), du(XC_NX), h(XC_NF), hs(XC_NX, XC_NX), jac(XC_NX, NF_MAX)
      real(dp) :: hj(XC_NX, NF_MAX), full(NF_MAX, NF_MAX), dv(NF_MAX)
      real(dp) :: t
      integer :: i, j, m, n, ij
      do i = 1, 5
         ya(i) = 0.0_dp
         yb(i) = 0.0_dp
      end do
      do i = 1, nc
         if (ns == 2) then
            ya(i) = y(i)
            yb(i) = y(nc + i)
         else
            ya(i) = 0.5_dp*y(i)
            yb(i) = ya(i)
         end if
      end do
      do i = 1, NF_MAX
         do m = 1, XC_NX
            jac(m, i) = 0.0_dp
         end do
      end do
      jac(1, 1) = 1.0_dp
      jac(2, 6) = 1.0_dp
      jac(6, 5) = 1.0_dp
      jac(7, 10) = 1.0_dp
      u(1) = ya(1)
      u(2) = yb(1)
      u(3) = 0.0_dp
      u(4) = 0.0_dp
      u(5) = 0.0_dp
      u(6) = ya(5)
      u(7) = yb(5)
      do i = 2, 4
         u(3) = u(3) + ya(i)*ya(i)
         u(4) = u(4) + ya(i)*yb(i)
         u(5) = u(5) + yb(i)*yb(i)
         jac(3, i) = 2.0_dp*ya(i)
         jac(4, i) = yb(i)
         jac(4, 5 + i) = ya(i)
         jac(5, 5 + i) = 2.0_dp*yb(i)
      end do
      call xc_eval_point_fxc_polar(nk, kid, coef, u, du, h)
      call unpack(h, hs)
      do i = 1, NF_MAX
         dv(i) = 0.0_dp
         do m = 1, XC_NX
            dv(i) = dv(i) + du(m)*jac(m, i)
            t = 0.0_dp
            do n = 1, XC_NX
               t = t + hs(m, n)*jac(n, i)
            end do
            hj(m, i) = t
         end do
      end do
      do j = 1, NF_MAX
         do i = 1, NF_MAX
            t = 0.0_dp
            do m = 1, XC_NX
               t = t + jac(m, i)*hj(m, j)
            end do
            full(i, j) = t
         end do
      end do
      do i = 2, 4
         full(i, i) = full(i, i) + 2.0_dp*du(3)
         full(5 + i, 5 + i) = full(5 + i, 5 + i) + 2.0_dp*du(5)
         full(i, 5 + i) = full(i, 5 + i) + du(4)
         full(5 + i, i) = full(5 + i, i) + du(4)
      end do
      ! No cut at a low density: each functional has its own, and one at 1e-9 moved the water
      ! cation's M06-L Hessian by 6e-9 Eh/Bohr^2.
      do j = 1, nc*ns
         n = j + merge(5 - nc, 0, j > nc)
         v(j) = w*dv(n)
         do i = 1, j
            m = i + merge(5 - nc, 0, i > nc)
            ij = j*(j - 1)/2 + i
            if (ns == 2) then
               f(ij) = w*full(m, n)
            else
               f(ij) = 0.5_dp*w*(full(m, n) + full(m, 5 + n))
            end if
         end do
      end do
   end subroutine kernel_item

   subroutine xc_d2_kernel_along(npts, w, nk, kid, coef, nc, npk, y, yp, f, v1, f1)
      !! The derivatives of v and f along the fields yp of another density, closed shell, LDA or GGA:
      !! v1 = f yp, and f1 = d f(y + t yp)/dt by differences, point by point: the functionals have no
      !! third derivatives here.
      integer, intent(in) :: npts, nk, nc, npk
      integer, intent(in) :: kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      real(dp), intent(in) :: w(npts), y(nc, npts), yp(nc, npts), f(npk, npts)
      real(dp), intent(inout) :: v1(nc, npts), f1(npk, npts)
      integer :: g
      do concurrent(g=1:npts)
         call respond(nc, npk, f(1, g), yp(1, g), v1(1, g))
         call along_item(w(g), nk, kid, coef, nc, npk, y(1, g), yp(1, g), f1(1, g))
      end do
   end subroutine xc_d2_kernel_along

   pure subroutine along_item(w, nk, kid, coef, nc, npk, y, yp, f1)
      !$acc routine seq
      real(dp), intent(in) :: w
      integer, intent(in) :: nk, nc, npk
      integer, intent(in) :: kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS), y(nc), yp(nc)
      real(dp), intent(inout) :: f1(npk)
      real(dp) :: ys(NF_SPIN), vs(NF_SPIN), fs(NF_SPIN*(NF_SPIN + 1)/2)
      real(dp) :: rel, t, at, weight
      integer :: i, k
      do i = 1, npk
         f1(i) = 0.0_dp
      end do
      if (.not. y(1) > ALONG_RHO_MIN) return
      ! Relative to the local density and gradient, so that the density stays positive.
      rel = max(abs(yp(1))/y(1), sqrt(yp(2)**2 + yp(3)**2 + yp(4)**2)/ &
                (sqrt(y(2)**2 + y(3)**2 + y(4)**2) + y(1)**(4.0_dp/3.0_dp)))
      if (.not. rel > 0.0_dp) return
      t = min(ALONG_STEP/rel, ALONG_TMAX)
      ! (8 (f(t) - f(-t)) - (f(2t) - f(-2t)))/(12 t)
      do k = -2, 2
         if (k == 0) cycle
         at = real(k, dp)
         weight = 8.0_dp*at
         if (abs(k) == 2) weight = -0.5_dp*at
         do i = 1, nc
            ys(i) = y(i) + at*t*yp(i)
         end do
         call kernel_item(w, nk, kid, coef, nc, 1, npk, ys, vs, fs)
         do i = 1, npk
            f1(i) = f1(i) + weight*fs(i)
         end do
      end do
      do i = 1, npk
         f1(i) = f1(i)/(12.0_dp*t)
      end do
   end subroutine along_item

   pure subroutine unpack(h, hs)
      !! The seven invariants' second derivatives as a matrix, from libxc's order.
      !$acc routine seq
      real(dp), intent(in) :: h(XC_NF)
      real(dp), intent(out) :: hs(XC_NX, XC_NX)
      integer, parameter :: FIRST(XC_NF) = [1, 1, 2, 1, 1, 1, 2, 2, 2, 1, 1, 2, 2, 3, 3, 3, 4, 4, 5, &
                                            3, 3, 4, 4, 5, 5, 6, 6, 7]
      integer, parameter :: SECOND(XC_NF) = [1, 2, 2, 3, 4, 5, 3, 4, 5, 6, 7, 6, 7, 3, 4, 5, 4, 5, 5, &
                                             6, 7, 6, 7, 6, 7, 6, 7, 7]
      integer :: i
      do i = 1, XC_NF
         hs(FIRST(i), SECOND(i)) = h(i)
         hs(SECOND(i), FIRST(i)) = h(i)
      end do
   end subroutine unpack

   pure subroutine respond(nf, npk, f, y, dv)
      !! dv = f y
      !$acc routine seq
      integer, intent(in) :: nf, npk
      real(dp), intent(in) :: f(npk), y(nf)
      real(dp), intent(inout) :: dv(nf)
      integer :: i, j
      real(dp) :: t
      do i = 1, nf
         t = 0.0_dp
         do j = 1, nf
            t = t + f(max(i, j)*(max(i, j) - 1)/2 + min(i, j))*y(j)
         end do
         dv(i) = t
      end do
   end subroutine respond

   subroutine xc_d2_respond(np, nb, tab, nf, npk, npts, f, nd, y, dv)
      !! dv = f y at the chunk's points.
      integer, intent(in) :: np, nb, nf, npk, npts, nd
      integer, intent(in) :: tab(TAB_ROWS, nb + 1)
      real(dp), intent(in) :: f(npk, npts), y(nf, np, nd)
      real(dp), intent(inout) :: dv(nf, np, nd)
      integer :: t, k, g, id
      do concurrent(t=1:np*nd) local(k, g, id)
         id = (t - 1)/np + 1
         g = t - (id - 1)*np
         k = owner(TRC_DC_INDEX(g), nb, T_PT, TAB_ROWS, tab)
         call respond(nf, npk, f(1, tab(T_G0, k) + g - tab(T_PT, k)), y(1, g, id), dv(1, g, id))
      end do
   end subroutine xc_d2_respond

   subroutine xc_d2_respond_blocks(nan, nb, tab, nf, npk, npts, f, n, y, dv)
      !! dv = f y for the fields xc_d2_moved_fields leaves, in their layout.
      integer, intent(in) :: nan, nb, nf, npk, npts, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1)
      real(dp), intent(in) :: f(npk, npts), y(n)
      real(dp), intent(inout) :: dv(n)
      integer :: t, k, g, at, ta
      do concurrent(t=1:3*nan) local(k, g, at, ta)
         ta = (t - 1)/3 + 1
         k = owner(TRC_DC_INDEX(ta), nb, T_AN, TAB_ROWS, tab)
         at = 3*tab(T_AN, k)
         g = mod(t - 1 - at, tab(T_NP, k)) + 1
         at = (t - 1)*nf + 1
         call respond(nf, npk, f(1, tab(T_G0, k) + g), y(at), dv(at))
      end do
   end subroutine xc_d2_respond_blocks

   pure subroutine row_values(nc, v, phi, ld, z)
      !! z and, for a meta-GGA, the z^k of one function at one point (module header).
      !$acc routine seq
      integer, intent(in) :: nc, ld
      real(dp), intent(in) :: v(nc), phi(*)
      real(dp), intent(out) :: z(4)
      integer :: q
      z(1) = 0.5_dp*v(1)*phi(1)
      do q = 1, 3
         z(1) = z(1) + v(1 + q)*phi(1 + q*ld)
      end do
      if (nc == 5) then
         do q = 1, 3
            z(1 + q) = 0.25_dp*v(5)*phi(1 + q*ld)
         end do
      end if
   end subroutine row_values

   subroutine xc_d2_potential_rows(nel, nb, tab, nc, nf, s1, nsz, nd, ncx, ncomp, global, nao, ao, ldp, dv, n, z)
      !! z of the module header for the fields dv(:, point, 1:nd) of the spins s1 .. s1 + nsz - 1.
      integer, intent(in) :: nel, nb, nc, nf, s1, nsz, nd, ncx, ncomp, nao, ldp, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1)
      logical, intent(in) :: global
      real(dp), intent(in) :: ao(nao), dv(nf, ldp, nd)
      real(dp), intent(inout) :: z(n)
      integer :: t
      do concurrent(t=1:nel*nd*nsz)
         call potential_rows_item(TRC_DC_INDEX(t), nel, nb, tab, nc, nf, s1, nsz, nd, ncx, ncomp, global, nao, ao, ldp, &
                                  dv, n, z)
      end do
   end subroutine xc_d2_potential_rows

   pure subroutine potential_rows_item(t, nel, nb, tab, nc, nf, s1, nsz, nd, ncx, ncomp, global, nao, ao, ldp, dv, n, z)
      !$acc routine seq
      integer, intent(in) :: t, nel, nb, nc, nf, s1, nsz, nd, ncx, ncomp, nao, ldp, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1)
      logical, intent(in) :: global
      real(dp), intent(in) :: ao(nao), dv(nf, ldp, nd)
      real(dp), intent(inout) :: z(n)
      real(dp) :: zz(4)
      integer :: id, tt, k, np, u, g, at, q
      id = (t - 1)/nel
      tt = t - id*nel
      k = owner(tt, nb, T_EL, TAB_ROWS, tab)
      tt = tt - tab(T_EL, k) - 1
      np = tab(T_NP, k)
      u = tt/np
      g = mod(tt, np) + 1
      at = tab(T_PT, k) + g
      if (global) at = tab(T_G0, k) + g
      call row_values(nc, dv((s1 - 1 + id/nd)*nc + 1, at, mod(id, nd) + 1), &
                      ao((tab(T_EL, k) + u*np)*ncomp + g), np, zz)
      at = (tab(T_EL, k)*nd*nsz + (id*tab(T_NL, k) + u)*np)*ncx + g
      do q = 0, ncx - 1
         z(at + q*np) = zz(1 + q)
      end do
   end subroutine potential_rows_item

   subroutine xc_d2_scatter_symmetric(nsq, nb, tab, nbao, b_ao, nao, nd, ns, s1, n, m, nmat, g)
      !! g(:, :, k) += M + M^T for the matrices M of the k-th density and spin s1 of ns.
      integer, intent(in) :: nsq, nb, nbao, nao, nd, ns, s1, n, nmat
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), b_ao(nbao)
      real(dp), intent(in) :: m(n)
      real(dp), intent(inout) :: g(nao, nao, nmat)
      integer :: t, au, av, id
      real(dp) :: x
#ifdef TRC_DEVICE
      do concurrent(t=1:nsq*nd) local(au, av, id, x)
         call scatter_item(TRC_DC_INDEX(t), nsq, nb, tab, nbao, b_ao, nd, ns, s1, .true., n, m, au, av, id, x)
         !$acc atomic update
         g(au, av, id) = g(au, av, id) + x
      end do
#else
      do t = 1, nsq*nd
         call scatter_item(t, nsq, nb, tab, nbao, b_ao, nd, ns, s1, .true., n, m, au, av, id, x)
         g(au, av, id) = g(au, av, id) + x
      end do
#endif
   end subroutine xc_d2_scatter_symmetric

   subroutine xc_d2_scatter_half(nsq, nb, tab, nbao, b_ao, nao, nd, n, m, g)
      !! g(:, :, k) += M of the k-th density.
      integer, intent(in) :: nsq, nb, nbao, nao, nd, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), b_ao(nbao)
      real(dp), intent(in) :: m(n)
      real(dp), intent(inout) :: g(nao, nao, nd)
      integer :: t, au, av, id
      real(dp) :: x
#ifdef TRC_DEVICE
      do concurrent(t=1:nsq*nd) local(au, av, id, x)
         call scatter_item(TRC_DC_INDEX(t), nsq, nb, tab, nbao, b_ao, nd, 1, 1, .false., n, m, au, av, id, x)
         !$acc atomic update
         g(au, av, id) = g(au, av, id) + x
      end do
#else
      do t = 1, nsq*nd
         call scatter_item(t, nsq, nb, tab, nbao, b_ao, nd, 1, 1, .false., n, m, au, av, id, x)
         g(au, av, id) = g(au, av, id) + x
      end do
#endif
   end subroutine xc_d2_scatter_half

   pure subroutine scatter_item(t, nsq, nb, tab, nbao, b_ao, nd, ns, s1, symmetric, n, m, au, av, id, x)
      !$acc routine seq
      integer, intent(in) :: t, nsq, nb, nbao, nd, ns, s1, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), b_ao(nbao)
      logical, intent(in) :: symmetric
      real(dp), intent(in) :: m(n)
      integer, intent(out) :: au, av, id
      real(dp), intent(out) :: x
      integer :: tt, k, nl, u, v, at
      id = (t - 1)/nsq + 1
      tt = t - (id - 1)*nsq
      k = owner(tt, nb, T_SQ, TAB_ROWS, tab)
      tt = tt - tab(T_SQ, k) - 1
      nl = tab(T_NL, k)
      u = mod(tt, nl)
      v = tt/nl
      at = tab(T_SQ, k)*nd*ns + ((s1 - 1)*nd + id - 1)*nl*nl + 1
      x = m(at + u + v*nl)
      if (symmetric) x = x + m(at + v + u*nl)
      au = b_ao(tab(T_AO0, k) + u + 1)
      av = b_ao(tab(T_AO0, k) + v + 1)
   end subroutine scatter_item

   subroutine xc_d2_moved_fields(nan, nb, tab, nc, ns, nat, fn_off, nbao, fn, nao, ao, nx, x, n, y)
      !! The derivatives of the ground state's fields with respect to the centres of each
      !! batch's atoms at a fixed density: a block of (fields x points, 3 atoms) per batch.
      !! x = (phi, d_k phi) D, four components.
      integer, intent(in) :: nan, nb, nc, ns, nat, nbao, nao, nx, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), fn_off(nat + 1), fn(nbao)
      real(dp), intent(in) :: ao(nao), x(nx)
      real(dp), intent(inout) :: y(n)
      integer :: t
      do concurrent(t=1:nan*ns)
         call moved_fields_item(TRC_DC_INDEX(t), nan, nb, tab, nc, ns, nat, fn_off, nbao, fn, nao, ao, nx, x, n, y)
      end do
   end subroutine xc_d2_moved_fields

   pure subroutine moved_fields_item(t, nan, nb, tab, nc, ns, nat, fn_off, nbao, fn, nao, ao, nx, x, n, y)
      !$acc routine seq
      integer, intent(in) :: t, nan, nb, nc, ns, nat, nbao, nao, nx, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), fn_off(nat + 1), fn(nbao)
      real(dp), intent(in) :: ao(nao), x(nx)
      real(dp), intent(inout) :: y(n)
      real(dp) :: a(NF_SPIN, 3)
      real(dp) :: x0
      integer :: s, tt, k, np, la, g, i, u, ia, ix, q, p, at
      s = (t - 1)/nan
      tt = t - s*nan
      k = owner(tt, nb, T_AN, TAB_ROWS, tab)
      tt = tt - tab(T_AN, k) - 1
      np = tab(T_NP, k)
      la = tt/np
      g = mod(tt, np) + 1
      do q = 1, 3
         do p = 1, 5
            a(p, q) = 0.0_dp
         end do
      end do
      do i = fn_off(tab(T_LA0, k) + la + 1) + 1, fn_off(tab(T_LA0, k) + la + 2)
         u = fn(i)
         ia = (tab(T_EL, k) + u*np)*10 + g
         ix = (tab(T_EL, k)*ns + (s*tab(T_NL, k) + u)*np)*4 + g
         x0 = x(ix)
         do q = 1, 3
            a(1, q) = a(1, q) - 2.0_dp*ao(ia + q*np)*x0
            do p = 1, 3
               a(1 + p, q) = a(1 + p, q) - 2.0_dp*(ao(ia + (3 + HX(p, q))*np)*x0 + ao(ia + q*np)*x(ix + p*np))
               a(5, q) = a(5, q) - ao(ia + (3 + HX(p, q))*np)*x(ix + p*np)
            end do
         end do
      end do
      do q = 1, 3
         at = ((tab(T_AN, k)*3 + (la*3 + q - 1)*np + g - 1)*ns + s)*nc
         do p = 1, nc
            y(at + p) = a(p, q)
         end do
      end do
   end subroutine moved_fields_item

   subroutine xc_d2_moved_store(nan, nb, tab, nf, nat, at, natm, slot, n, y, npts, ncol, yg)
      !! The fields of the atoms with slot > 0 over the whole grid: yg(:, point, 3 (slot - 1) + x).
      integer, intent(in) :: nan, nb, nf, nat, natm, n, npts, ncol
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), at(nat), slot(natm)
      real(dp), intent(in) :: y(n)
      real(dp), intent(inout) :: yg(nf, npts, ncol)
      integer :: t, ta, k, tt, np, col, g, c, m
      do concurrent(t=1:3*nan) local(ta, k, tt, np, col, g, c, m)
         ta = (t - 1)/3 + 1
         k = owner(TRC_DC_INDEX(ta), nb, T_AN, TAB_ROWS, tab)
         np = tab(T_NP, k)
         tt = t - 1 - 3*tab(T_AN, k)
         g = mod(tt, np)
         m = tt/np
         col = slot(at(tab(T_LA0, k) + m/3 + 1))
         if (col > 0) then
            do c = 1, nf
               yg(c, tab(T_G0, k) + g + 1, 3*(col - 1) + mod(m, 3) + 1) = y((t - 1)*nf + c)
            end do
         end if
      end do
   end subroutine xc_d2_moved_store

   subroutine xc_d2_moved_rows(nel, ntask, task, nb, tab, nc, ns, s1, ncx, nao, ao, ny, dv, n, z)
      !! z for the response fields of each task's three displacements, spin s1.
      integer, intent(in) :: nel, ntask, nb, nc, ns, s1, ncx, nao, ny, n
      integer, intent(in) :: task(TASK_ROWS, ntask + 1), tab(TAB_ROWS, nb + 1)
      real(dp), intent(in) :: ao(nao), dv(ny)
      real(dp), intent(inout) :: z(n)
      integer :: t
      do concurrent(t=1:3*nel)
         call moved_rows_item(TRC_DC_INDEX(t), nel, ntask, task, nb, tab, nc, ns, s1, ncx, nao, ao, ny, dv, n, z)
      end do
   end subroutine xc_d2_moved_rows

   pure subroutine moved_rows_item(t, nel, ntask, task, nb, tab, nc, ns, s1, ncx, nao, ao, ny, dv, n, z)
      !$acc routine seq
      integer, intent(in) :: t, nel, ntask, nb, nc, ns, s1, ncx, nao, ny, n
      integer, intent(in) :: task(TASK_ROWS, ntask + 1), tab(TAB_ROWS, nb + 1)
      real(dp), intent(in) :: ao(nao), dv(ny)
      real(dp), intent(inout) :: z(n)
      real(dp) :: zz(4)
      integer :: q, tt, j, k, np, u, g, at, p
      q = (t - 1)/nel
      tt = t - q*nel
      j = owner(tt, ntask, K_EL, TASK_ROWS, task)
      tt = tt - task(K_EL, j) - 1
      k = task(K_BATCH, j)
      np = tab(T_NP, k)
      u = tt/np
      g = mod(tt, np) + 1
      at = ((tab(T_AN, k)*3 + (task(K_LA, j)*3 + q)*np + g - 1)*ns + s1 - 1)*nc + 1
      call row_values(nc, dv(at), ao((tab(T_EL, k) + u*np)*10 + g), np, zz)
      at = (task(K_EL, j)*3 + (q*tab(T_NL, k) + u)*np)*ncx + g
      do p = 0, ncx - 1
         z(at + p*np) = zz(1 + p)
      end do
   end subroutine moved_rows_item

   subroutine xc_d2_moved_scatter(nsq, ntask, task, nb, tab, nbao, b_ao, nao, n, m, nslot, fx)
      !! fx(:, :, x, slot) += M for each task's three matrices.
      integer, intent(in) :: nsq, ntask, nb, nbao, nao, n, nslot
      integer, intent(in) :: task(TASK_ROWS, ntask + 1), tab(TAB_ROWS, nb + 1), b_ao(nbao)
      real(dp), intent(in) :: m(n)
      real(dp), intent(inout) :: fx(nao, nao, 3, nslot)
      integer :: t, au, av, q, sl
      real(dp) :: x
#ifdef TRC_DEVICE
      do concurrent(t=1:3*nsq) local(au, av, q, sl, x)
         call moved_scatter_item(TRC_DC_INDEX(t), nsq, ntask, task, nb, tab, nbao, b_ao, n, m, au, av, q, sl, x)
         !$acc atomic update
         fx(au, av, q, sl) = fx(au, av, q, sl) + x
      end do
#else
      do t = 1, 3*nsq
         call moved_scatter_item(t, nsq, ntask, task, nb, tab, nbao, b_ao, n, m, au, av, q, sl, x)
         fx(au, av, q, sl) = fx(au, av, q, sl) + x
      end do
#endif
   end subroutine xc_d2_moved_scatter

   pure subroutine moved_scatter_item(t, nsq, ntask, task, nb, tab, nbao, b_ao, n, m, au, av, q, sl, x)
      !$acc routine seq
      integer, intent(in) :: t, nsq, ntask, nb, nbao, n
      integer, intent(in) :: task(TASK_ROWS, ntask + 1), tab(TAB_ROWS, nb + 1), b_ao(nbao)
      real(dp), intent(in) :: m(n)
      integer, intent(out) :: au, av, q, sl
      real(dp), intent(out) :: x
      integer :: tt, j, k, nl
      q = (t - 1)/nsq + 1
      tt = t - (q - 1)*nsq
      j = owner(tt, ntask, K_SQ, TASK_ROWS, task)
      tt = tt - task(K_SQ, j) - 1
      k = task(K_BATCH, j)
      nl = tab(T_NL, k)
      x = m(task(K_SQ, j)*3 + (q - 1)*nl*nl + tt + 1)
      au = b_ao(tab(T_AO0, k) + mod(tt, nl) + 1)
      av = b_ao(tab(T_AO0, k) + tt/nl + 1)
      sl = task(K_SLOT, j)
   end subroutine moved_scatter_item

   subroutine xc_d2_edge_rows(nel, nb, tab, nc, nf, s1, ncx, nao, ao, npts, v, n, p, z)
      !! d_x of the (phi, d_k phi) and of the z of each function, x = 1..3 after one another:
      !! what the explicit derivatives of a potential matrix are products of.
      integer, intent(in) :: nel, nb, nc, nf, s1, ncx, nao, npts, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1)
      real(dp), intent(in) :: ao(nao), v(nf, npts)
      real(dp), intent(inout) :: p(n), z(n)
      integer :: t
      do concurrent(t=1:3*nel)
         call edge_rows_item(TRC_DC_INDEX(t), nel, nb, tab, nc, nf, s1, ncx, nao, ao, npts, v, n, p, z)
      end do
   end subroutine xc_d2_edge_rows

   pure subroutine edge_rows_item(t, nel, nb, tab, nc, nf, s1, ncx, nao, ao, npts, v, n, p, z)
      !$acc routine seq
      integer, intent(in) :: t, nel, nb, nc, nf, s1, ncx, nao, npts, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1)
      real(dp), intent(in) :: ao(nao), v(nf, npts)
      real(dp), intent(inout) :: p(n), z(n)
      real(dp) :: phi(4), zz(4)
      integer :: q, tt, k, np, u, g, ia, at, i
      q = (t - 1)/nel
      tt = t - q*nel
      k = owner(tt, nb, T_EL, TAB_ROWS, tab)
      tt = tt - tab(T_EL, k) - 1
      np = tab(T_NP, k)
      u = tt/np
      g = mod(tt, np) + 1
      ia = (tab(T_EL, k) + u*np)*10 + g
      phi(1) = ao(ia + (q + 1)*np)
      do i = 1, 3
         phi(1 + i) = ao(ia + (3 + HX(i, q + 1))*np)
      end do
      call row_values(nc, v((s1 - 1)*nc + 1, tab(T_G0, k) + g), phi, 1, zz)
      at = (tab(T_EL, k)*3 + (q*tab(T_NL, k) + u)*np)*ncx + g
      do i = 0, ncx - 1
         p(at + i*np) = phi(1 + i)
         z(at + i*np) = zz(1 + i)
      end do
   end subroutine edge_rows_item

   subroutine xc_d2_edge_scatter(nsq, nb, tab, nbao, b_ao, nao, ao_atom, natm, slot, n, m, nslot, fx)
      !! fx(u, v, x, slot of u's atom) += m, blocks of (3 functions, functions).
      integer, intent(in) :: nsq, nb, nbao, nao, natm, n, nslot
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), b_ao(nbao), ao_atom(nao), slot(natm)
      real(dp), intent(in) :: m(n)
      real(dp), intent(inout) :: fx(nao, nao, 3, nslot)
      integer :: t, au, av, q, sl
      real(dp) :: x
#ifdef TRC_DEVICE
      do concurrent(t=1:3*nsq) local(au, av, q, sl, x)
         call edge_scatter_item(TRC_DC_INDEX(t), nsq, nb, tab, nbao, b_ao, nao, ao_atom, natm, slot, n, m, au, av, q, sl, x)
         if (sl > 0) then
            !$acc atomic update
            fx(au, av, q, sl) = fx(au, av, q, sl) + x
         end if
      end do
#else
      do t = 1, 3*nsq
         call edge_scatter_item(t, nsq, nb, tab, nbao, b_ao, nao, ao_atom, natm, slot, n, m, au, av, q, sl, x)
         if (sl > 0) fx(au, av, q, sl) = fx(au, av, q, sl) + x
      end do
#endif
   end subroutine xc_d2_edge_scatter

   pure subroutine edge_scatter_item(t, nsq, nb, tab, nbao, b_ao, nao, ao_atom, natm, slot, n, m, au, av, q, sl, x)
      !$acc routine seq
      integer, intent(in) :: t, nsq, nb, nbao, nao, natm, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), b_ao(nbao), ao_atom(nao), slot(natm)
      real(dp), intent(in) :: m(n)
      integer, intent(out) :: au, av, q, sl
      real(dp), intent(out) :: x
      integer :: tt, k, nl, u, v
      q = (t - 1)/nsq + 1
      tt = t - (q - 1)*nsq
      k = owner(tt, nb, T_SQ, TAB_ROWS, tab)
      tt = tt - tab(T_SQ, k) - 1
      nl = tab(T_NL, k)
      u = mod(tt, nl)
      v = tt/nl
      au = b_ao(tab(T_AO0, k) + u + 1)
      av = b_ao(tab(T_AO0, k) + v + 1)
      sl = slot(ao_atom(au))
      x = m(tab(T_SQ, k)*3 + v*3*nl + (q - 1)*nl + u + 1)
   end subroutine edge_scatter_item

   subroutine xc_d2_block_scatter(na2, nb, tab, nat, at, natm, slot, n, m, half)
      !! half(x, A, y, B) += m/2 for the atoms B with a slot, blocks of (3 atoms, 3 atoms).
      integer, intent(in) :: na2, nb, nat, natm, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), at(nat), slot(natm)
      real(dp), intent(in) :: m(n)
      real(dp), intent(inout) :: half(3, natm, 3, natm)
      integer :: t, ia, ib, x, y
      real(dp) :: h
#ifdef TRC_DEVICE
      do concurrent(t=1:9*na2) local(ia, ib, x, y, h)
         call block_scatter_item(TRC_DC_INDEX(t), nb, tab, nat, at, n, m, ia, ib, x, y, h)
         if (slot(ib) > 0) then
            !$acc atomic update
            half(x, ia, y, ib) = half(x, ia, y, ib) + 0.5_dp*h
         end if
      end do
#else
      do t = 1, 9*na2
         call block_scatter_item(t, nb, tab, nat, at, n, m, ia, ib, x, y, h)
         if (slot(ib) > 0) half(x, ia, y, ib) = half(x, ia, y, ib) + 0.5_dp*h
      end do
#endif
   end subroutine xc_d2_block_scatter

   pure subroutine block_scatter_item(t, nb, tab, nat, at, n, m, ia, ib, x, y, h)
      !$acc routine seq
      integer, intent(in) :: t, nb, nat, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), at(nat)
      real(dp), intent(in) :: m(n)
      integer, intent(out) :: ia, ib, x, y
      real(dp), intent(out) :: h
      integer :: k, tt, i, j
      k = owner((t - 1)/9 + 1, nb, T_A2, TAB_ROWS, tab)
      tt = t - 1 - 9*tab(T_A2, k)
      i = mod(tt, 3*tab(T_NAT, k))
      j = tt/(3*tab(T_NAT, k))
      ia = at(tab(T_LA0, k) + i/3 + 1)
      ib = at(tab(T_LA0, k) + j/3 + 1)
      x = mod(i, 3) + 1
      y = mod(j, 3) + 1
      h = m(t)
   end subroutine block_scatter_item

   subroutine xc_d2_column_scatter(nats, nb, tab, nat, at, ncol, atom_of, n, m, natm, half)
      !! half(x, A, y, B) += m/2, blocks of (3 atoms, ncol), column 3 (j - 1) + y that of atom
      !! B = atom_of(j).
      integer, intent(in) :: nats, nb, nat, ncol, n, natm
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), at(nat), atom_of(ncol/3)
      real(dp), intent(in) :: m(n)
      real(dp), intent(inout) :: half(3, natm, 3, natm)
      integer :: t, i, ia, ib, x, y
#ifdef TRC_DEVICE
      do concurrent(t=1:3*nats*ncol) local(i, ia, ib, x, y)
         call column_item(TRC_DC_INDEX(t), nats, nb, tab, nat, at, ncol, atom_of, i, ia, ib, x, y)
         !$acc atomic update
         half(x, ia, y, ib) = half(x, ia, y, ib) + 0.5_dp*m(i)
      end do
#else
      do t = 1, 3*nats*ncol
         call column_item(t, nats, nb, tab, nat, at, ncol, atom_of, i, ia, ib, x, y)
         half(x, ia, y, ib) = half(x, ia, y, ib) + 0.5_dp*m(i)
      end do
#endif
   end subroutine xc_d2_column_scatter

   pure subroutine column_item(t, nats, nb, tab, nat, at, ncol, atom_of, i, ia, ib, x, y)
      !$acc routine seq
      integer, intent(in) :: t, nats, nb, nat, ncol
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), at(nat), atom_of(ncol/3)
      integer, intent(out) :: i, ia, ib, x, y
      integer :: k, j, la
      j = (t - 1)/(3*nats)
      i = mod(t - 1, 3*nats)
      la = i/3 + 1
      x = mod(i, 3) + 1
      k = owner(la, nb, T_AT, TAB_ROWS, tab)
      la = la - tab(T_AT, k)
      ia = at(tab(T_LA0, k) + la)
      ib = atom_of(j/3 + 1)
      y = mod(j, 3) + 1
      i = (tab(T_AT, k)*ncol + j*tab(T_NAT, k) + la - 1)*3 + x
   end subroutine column_item

   subroutine xc_d2_pair_contract(na2, nb, tab, nat, at, fn_off, nbao, fn, ndl, dloc, n, w, natm, half)
      !! half(x, A, y, B) += 2 sum D_uv w(u x, v y) over u on A and v on B, blocks of
      !! (3 functions, 3 functions). One item per pair of a batch's atoms.
      integer, intent(in) :: na2, nb, nat, nbao, ndl, n, natm
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), at(nat), fn_off(nat + 1), fn(nbao)
      real(dp), intent(in) :: dloc(ndl), w(n)
      real(dp), intent(inout) :: half(3, natm, 3, natm)
      integer :: t, ia, ib, x, y
      real(dp) :: h(3, 3)
#ifdef TRC_DEVICE
      do concurrent(t=1:na2) local(ia, ib, x, y, h)
         call pair_contract_item(TRC_DC_INDEX(t), nb, tab, nat, at, fn_off, nbao, fn, ndl, dloc, n, w, ia, ib, h)
         do y = 1, 3
            do x = 1, 3
               !$acc atomic update
               half(x, ia, y, ib) = half(x, ia, y, ib) + h(x, y)
            end do
         end do
      end do
#else
      do t = 1, na2
         call pair_contract_item(t, nb, tab, nat, at, fn_off, nbao, fn, ndl, dloc, n, w, ia, ib, h)
         do y = 1, 3
            do x = 1, 3
               half(x, ia, y, ib) = half(x, ia, y, ib) + h(x, y)
            end do
         end do
      end do
#endif
   end subroutine xc_d2_pair_contract

   pure subroutine pair_contract_item(t, nb, tab, nat, at, fn_off, nbao, fn, ndl, dloc, n, w, ia, ib, h)
      !$acc routine seq
      integer, intent(in) :: t, nb, nat, nbao, ndl, n
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), at(nat), fn_off(nat + 1), fn(nbao)
      real(dp), intent(in) :: dloc(ndl), w(n)
      integer, intent(out) :: ia, ib
      real(dp), intent(out) :: h(3, 3)
      integer :: k, tt, nl, la, lb, i, j, u, v, x, y
      real(dp) :: d
      k = owner(t, nb, T_A2, TAB_ROWS, tab)
      tt = t - tab(T_A2, k) - 1
      nl = tab(T_NL, k)
      la = tab(T_LA0, k) + mod(tt, tab(T_NAT, k)) + 1
      lb = tab(T_LA0, k) + tt/tab(T_NAT, k) + 1
      ia = at(la)
      ib = at(lb)
      do y = 1, 3
         do x = 1, 3
            h(x, y) = 0.0_dp
         end do
      end do
      do j = fn_off(lb) + 1, fn_off(lb + 1)
         v = fn(j)
         do i = fn_off(la) + 1, fn_off(la + 1)
            u = fn(i)
            d = 2.0_dp*dloc(tab(T_SQ, k) + v*nl + u + 1)
            do y = 1, 3
               do x = 1, 3
                  h(x, y) = h(x, y) + d*w(9*tab(T_SQ, k) + ((y - 1)*nl + v)*3*nl + (x - 1)*nl + u + 1)
               end do
            end do
         end do
      end do
   end subroutine pair_contract_item

   subroutine xc_d2_same_atom(nsh, nb, tab, nc, nf, s1, ncx, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, sh_at, npts, r, v, &
                              nbsh, b_sh, b_shao, nx, xphi, nz, xz, natm, half)
      !! The terms with both derivatives on one function: half(x, A, y, A) += sum over u on A
      !! of int (d_xy phi_u) (z D)_u + (d_xy z_u) (phi D)_u and the d_k terms. One item per
      !! shell of a batch, over its points: the third derivatives are never stored.
      integer, intent(in) :: nsh, nb, nc, nf, s1, ncx, maxnp, nshell, npts, nbsh, nx, nz, natm
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), sh_l(nshell), sh_np(nshell), sh_at(nshell), b_sh(nbsh), b_shao(nbsh)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts), v(nf, npts)
      real(dp), intent(in) :: xphi(nx), xz(nz)
      real(dp), intent(inout) :: half(3, natm, 3, natm)
      integer :: t, ia, x, y
      real(dp) :: h(NHESS)
#ifdef TRC_DEVICE
      do concurrent(t=1:nsh) local(ia, x, y, h)
         call same_atom_item(TRC_DC_INDEX(t), nb, tab, nc, nf, s1, ncx, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, sh_at, &
                             npts, r, v, nbsh, b_sh, b_shao, nx, xphi, nz, xz, ia, h)
         do y = 1, 3
            do x = 1, 3
               !$acc atomic update
               half(x, ia, y, ia) = half(x, ia, y, ia) + h(HX(x, y))
            end do
         end do
      end do
#else
      do t = 1, nsh
         call same_atom_item(t, nb, tab, nc, nf, s1, ncx, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, sh_at, &
                             npts, r, v, nbsh, b_sh, b_shao, nx, xphi, nz, xz, ia, h)
         do y = 1, 3
            do x = 1, 3
               half(x, ia, y, ia) = half(x, ia, y, ia) + h(HX(x, y))
            end do
         end do
      end do
#endif
   end subroutine xc_d2_same_atom

   pure subroutine same_atom_item(t, nb, tab, nc, nf, s1, ncx, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, sh_at, npts, r, &
                                  v, nbsh, b_sh, b_shao, nx, xphi, nz, xz, ia, h)
      !$acc routine seq
      integer, intent(in) :: t, nb, nc, nf, s1, ncx, maxnp, nshell, npts, nbsh, nx, nz
      integer, intent(in) :: tab(TAB_ROWS, nb + 1), sh_l(nshell), sh_np(nshell), sh_at(nshell), b_sh(nbsh), b_shao(nbsh)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts), v(nf, npts)
      real(dp), intent(in) :: xphi(nx), xz(nz)
      integer, intent(out) :: ia
      real(dp), intent(out) :: h(NHESS)
      real(dp) :: d(3), c2(NHESS, NCART_MAX), c3(NTHIRD, NCART_MAX), phi(4), zz(4)
      integer :: k, ks, ish, np, g, m, i, q, ip, iz
      k = owner(t, nb, T_SH, TAB_ROWS, tab)
      ks = tab(T_SH0, k) + t - tab(T_SH, k)
      ish = b_sh(ks)
      ia = sh_at(ish)
      np = tab(T_NP, k)
      do i = 1, 6
         h(i) = 0.0_dp
      end do
      do g = 1, np
         do q = 1, 3
            d(q) = r(q, tab(T_G0, k) + g) - sh_r(q, ish)
         end do
         call collocation_shell_third(sh_l(ish), sh_np(ish), sh_e(1:sh_np(ish), ish), sh_c(1:sh_np(ish), ish), d, c2, c3)
         do m = 1, (sh_l(ish) + 1)*(sh_l(ish) + 2)/2
            ip = (tab(T_EL, k) + (b_shao(ks) + m - 1)*np)*4 + g
            iz = (tab(T_EL, k) + (b_shao(ks) + m - 1)*np)*ncx + g
            do i = 1, 6
               phi(1) = c2(i, m)
               do q = 1, 3
                  phi(1 + q) = c3(TX(q, i), m)
               end do
               call row_values(nc, v((s1 - 1)*nc + 1, tab(T_G0, k) + g), phi, 1, zz)
               do q = 0, ncx - 1
                  h(i) = h(i) + phi(1 + q)*xz(iz + q*np) + zz(1 + q)*xphi(ip + q*np)
               end do
            end do
         end do
      end do
   end subroutine same_atom_item

end module trc_xc_d2
