! Field and nuclear-moment integrals over gauge-including orbitals
#include "inc/trc_dc_index.inc"
module trc_giao
   !!
   !! The integrals of a nuclear magnetic shielding that are not two-electron exchange: the
   !! one-electron matrices differentiated through the gauge factor, the Coulomb matrix
   !! differentiated through it, and the nuclear-moment integrals contracted per nucleus. The
   !! exchange half is in trc_giao_k.
   !!
   !! CONVENTION. A gauge-including function carries a phase whose field derivative, taken
   !! between functions on R_i and R_j, is the real factor
   !!
   !!     G = (1/2) (R_i - R_j) x r
   !!
   !! (times the imaginary unit, dropped throughout). libcint's int1e_igovlp, igkin and ignuc and
   !! int2e_ig1 are MINUS the integrals of G here, checked element by element. The factor
   !! vanishes on one centre and changes sign with the pair, so G of a multiplicative operator
   !! is an antisymmetric matrix.
   !!
   !! REDUCTION. r = (r - R_i) + R_i turns G into integrals with the first function raised by
   !! one plus a shift of the plain ones. In Hermite Gaussians a raised function only changes
   !! the expansion coefficients of the bra, so
   !!
   !!   * the nuclear and the Coulomb matrix are one contraction (`gauge_contract`) of a Hermite
   !!     potential of order la + lb + 1 per primitive pair: the nuclei's, or the electron
   !!     density's, which trc_mdj's gradient stage already forms;
   !!   * the nuclear-moment integrals all hold the field F = grad(1/|r - C|) of the nucleus
   !!     and a function i, r_j j, d_b j or G_x i d_b j that does NOT depend on C. The density
   !!     is contracted into Hermite coefficients once per primitive pair (`moment_form`), and
   !!     each nucleus then costs one R tensor and nine dot products (`moment_eval`).
   !!
   !! The equations and their signs are metalquicha's mqc_czt_nmr/mqc_czt_giao, which are
   !! pyscf.prop.nmr.rhf's.
   !!
   use pic_types, only: dp
   use trc_boys, only: BOYS_MMAX, boys_table, BOYS_NCHEB, BOYS_NGRID, BOYS_TMAX, BOYS_DT, BOYS_DTINV
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_mdj, only: trc_mdj_t, mdj_raised_potential
   implicit none
   private
   public :: giao_pair_matrices, giao_nuclear, giao_coulomb, giao_moments, giao_block_length, GIAO_LMAX

   integer, parameter :: GIAO_LMAX = 2
   !! Highest shell these kernels are sized and validated for.
   integer, parameter :: IMAX = GIAO_LMAX + 1
   !! Highest one-dimensional power on either centre: raised, or differentiated.
   integer, parameter :: TMAX = 2*IMAX
   !! Highest one-dimensional Hermite order.
   integer, parameter :: NC2 = ((GIAO_LMAX + 1)*(GIAO_LMAX + 2)/2)**2
   !! Component pairs of the largest shell pair.
   integer, parameter :: LRMAX = 2*GIAO_LMAX + 3
   !! Highest R tensor: raised, differentiated, and the field's own gradient.
   integer, parameter :: NHR = (LRMAX + 1)*(LRMAX + 2)*(LRMAX + 3)/6
   integer, parameter :: LPOT = 2*GIAO_LMAX + 1
   integer, parameter :: NPOT = (LPOT + 1)*(LPOT + 2)*(LPOT + 3)/6
   !! Order and length of the Hermite potential `gauge_contract` reads.
   integer, parameter :: PAIR_CHUNK = 32
   !! Primitive pairs one (nucleus, chunk) item sums before its nine atomics.
   integer, parameter :: MOMENT_BLOCK_DOUBLES = 2**27
   !! Doubles in one block of `giao_moments`' Hermite coefficients (1 GB): one
   !! block unless the pair list is longer. TRC_NMR_BLOCK overrides it.
   integer, parameter :: NXY = 9
   !! Elements of a shielding tensor.
   real(dp), parameter :: PI = 3.14159265358979323846_dp
   real(dp), parameter :: TWO_PI = 2.0_dp*PI

contains

#include "inc/trc_boys_eval.inc"

   pure subroutine comp(l, ic, px, py, pz)
      !! (l, ic) -> powers, in the build's Cartesian order. A same-module copy of
      !! trc_hgp's, for the reason trc_binkernel's own copy gives.
      !$acc routine seq
      integer, intent(in)  :: l, ic
      integer, intent(out) :: px, py, pz
#include "trc_cart_comp.inc"
   end subroutine comp

   pure integer function hid(t, u, v) result(h)
      !! 1-based Hermite index of (t, u, v): degree-major, t then u descending, the
      !! order of scripts/md/hermite.py's `herm`.
      !$acc routine seq
      integer, intent(in) :: t, u, v
      integer :: n, m
      n = t + u + v
      m = u + v
      h = n*(n + 1)*(n + 2)/6 + m*(m + 1)/2 + v + 1
   end function hid

   pure integer function nherm(l) result(n)
      !$acc routine seq
      integer, intent(in) :: l
      n = (l + 1)*(l + 2)*(l + 3)/6
   end function nherm

   pure real(dp) function levi(i, j, k) result(s)
      !! The antisymmetric unit tensor.
      !$acc routine seq
      integer, intent(in) :: i, j, k
      s = real((i - j)*(j - k)*(k - i)/2, dp)
   end function levi

   pure subroutine e_tables(la, lb, hp, pa, pb, e)
      !! Hermite expansion coefficients E^{ij}_t in each direction for i <= la, j <= lb,
      !! without the exp(-ab/p |AB|^2), which the pair coefficient carries.
      !! hp = 1/(2p), pa = P - A, pb = P - B.
      !$acc routine seq
      integer,  intent(in)  :: la, lb
      real(dp), intent(in)  :: hp
      real(dp), intent(in)  :: pa(3), pb(3)
      real(dp), intent(out) :: e(0:TMAX, 0:IMAX, 0:IMAX, 3)
      integer :: d, i, j, t
      real(dp) :: s
      do d = 1, 3
         do j = 0, lb
            do i = 0, la
               do t = 0, TMAX
                  e(t, i, j, d) = 0.0_dp
               end do
            end do
         end do
         e(0, 0, 0, d) = 1.0_dp
         do j = 0, lb
            if (j > 0) then
               do t = 0, j
                  s = pb(d)*e(t, 0, j - 1, d)
                  if (t > 0) s = s + hp*e(t - 1, 0, j - 1, d)
                  if (t < TMAX) s = s + real(t + 1, dp)*e(t + 1, 0, j - 1, d)
                  e(t, 0, j, d) = s
               end do
            end if
            do i = 1, la
               do t = 0, i + j
                  s = pa(d)*e(t, i - 1, j, d)
                  if (t > 0) s = s + hp*e(t - 1, i - 1, j, d)
                  if (t < TMAX) s = s + real(t + 1, dp)*e(t + 1, i - 1, j, d)
                  e(t, i, j, d) = s
               end do
            end do
         end do
      end do
   end subroutine e_tables

   pure subroutine hermite_r(l, p, x, y, z, r, cur)
      !! R_tuv(p, (x,y,z)) for t+u+v <= l, the Hermite Coulomb tensor, into
      !! r(1:nherm(l), cur). The two columns are the recursion's two levels.
      !$acc routine seq
      integer,  intent(in)  :: l
      real(dp), intent(in)  :: p, x, y, z
      real(dp), intent(out) :: r(NHR, 0:1)
      integer,  intent(out) :: cur
      integer :: m, n, t, u, v, h, old
      real(dp) :: s
      real(dp) :: f(0:BOYS_MMAX), w(0:LRMAX)
      call boys_eval(l, p*(x*x + y*y + z*z), f)
      s = 1.0_dp
      do m = 0, l
         w(m) = s*f(m)
         s = -2.0_dp*p*s
      end do
      cur = 0
      r(1, 0) = w(l)
      do m = l - 1, 0, -1
         old = cur
         cur = 1 - cur
         r(1, cur) = w(m)
         h = 1
         do n = 1, l - m
            do t = n, 0, -1
               do u = n - t, 0, -1
                  v = n - t - u
                  h = h + 1
                  if (t > 0) then
                     s = x*r(hid(t - 1, u, v), old)
                     if (t > 1) s = s + real(t - 1, dp)*r(hid(t - 2, u, v), old)
                  else if (u > 0) then
                     s = y*r(hid(t, u - 1, v), old)
                     if (u > 1) s = s + real(u - 1, dp)*r(hid(t, u - 2, v), old)
                  else
                     s = z*r(hid(t, u, v - 1), old)
                     if (v > 1) s = s + real(v - 1, dp)*r(hid(t, u, v - 2), old)
                  end if
                  r(h, cur) = s
               end do
            end do
         end do
      end do
   end subroutine hermite_r

   pure real(dp) function e_dot(ax, ay, az, bx, by, bz, e, pot) result(s)
      !! sum_tuv E^{ax bx}_t E^{ay by}_u E^{az bz}_v pot_tuv
      !$acc routine seq
      integer,  intent(in) :: ax, ay, az, bx, by, bz
      real(dp), intent(in) :: e(0:TMAX, 0:IMAX, 0:IMAX, 3), pot(NPOT)
      integer :: t, u, v, h
      real(dp) :: su, sv
      s = 0.0_dp
      do t = 0, ax + bx
         su = 0.0_dp
         do u = 0, ay + by
            sv = 0.0_dp
            do v = 0, az + bz
               ! The index goes through h: with the call inside the subscript, nvfortran 26.9 at -O2 and above
               ! reads the potential at a wild address (error 717 on a V100; the host and -O1 are right).
               h = hid(t, u, v)
               sv = sv + e(v, az, bz, 3)*pot(h)
            end do
            su = su + e(u, ay, by, 2)*sv
         end do
         s = s + e(t, ax, bx, 1)*su
      end do
   end function e_dot

   pure subroutine gauge_contract(la, lb, e, pot, cf, ua, ra, block)
      !! block(ab, x) += cf <G_x a| V |b>, V given by its Hermite potential `pot` on the
      !! primitive pair: the potential of Lambda_tuv for t+u+v <= la+lb+1.
      !! ua = R_a - R_b, ra = R_a.
      !$acc routine seq
      integer,  intent(in) :: la, lb
      real(dp), intent(in) :: cf
      real(dp), intent(in) :: e(0:TMAX, 0:IMAX, 0:IMAX, 3), pot(NPOT), ua(3), ra(3)
      real(dp), intent(inout) :: block(NC2, 3)
      integer  :: ia, ib, n, ax, ay, az, bx, by, bz
      real(dp) :: x0, rx, ry, rz, h
      h = 0.5_dp*cf
      n = 0
      do ib = 0, (lb + 1)*(lb + 2)/2 - 1
         call comp(lb, ib, bx, by, bz)
         do ia = 0, (la + 1)*(la + 2)/2 - 1
            call comp(la, ia, ax, ay, az)
            n = n + 1
            x0 = e_dot(ax, ay, az, bx, by, bz, e, pot)
            rx = e_dot(ax + 1, ay, az, bx, by, bz, e, pot) + ra(1)*x0
            ry = e_dot(ax, ay + 1, az, bx, by, bz, e, pot) + ra(2)*x0
            rz = e_dot(ax, ay, az + 1, bx, by, bz, e, pot) + ra(3)*x0
            block(n, 1) = block(n, 1) + h*(ua(2)*rz - ua(3)*ry)
            block(n, 2) = block(n, 2) + h*(ua(3)*rx - ua(1)*rz)
            block(n, 3) = block(n, 3) + h*(ua(1)*ry - ua(2)*rx)
         end do
      end do
   end subroutine gauge_contract

   pure subroutine add_antisymmetric(la, lb, ma, mb, nao, block, w, h)
      !! h(a, b, x) += w block, h(b, a, x) -= w block. A shell pair owns its two blocks,
      !! so nothing else writes them in the same launch.
      !$acc routine seq
      integer,  intent(in) :: la, lb, ma, mb, nao
      real(dp), intent(in) :: w
      real(dp), intent(in) :: block(NC2, 3)
      real(dp), intent(inout) :: h(nao, nao, 3)
      integer :: x, ia, ib, n
      do x = 1, 3
         n = 0
         do ib = 0, (lb + 1)*(lb + 2)/2 - 1
            do ia = 0, (la + 1)*(la + 2)/2 - 1
               n = n + 1
               h(ma + ia, mb + ib, x) = h(ma + ia, mb + ib, x) + w*block(n, x)
               h(mb + ib, ma + ia, x) = h(mb + ib, ma + ia, x) - w*block(n, x)
            end do
         end do
      end do
   end subroutine add_antisymmetric

   ! ---- overlap, kinetic energy and angular momentum --------------------------

   subroutine giao_pair_matrices(b, p, wr, wt, hmat, smat)
      !! hmat += wr <i|(r - R_j) x grad|j> + wt <G i|T|j> and smat = <G i|j>, each
      !! (nao, nao, 3), last index the field direction. `b`, `p`, `hmat` and `smat` are
      !! on the device. The first is libcint's int1e_giao_irjxp.
      type(trc_basis_t),    intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(in) :: wr, wt
      real(dp), intent(inout) :: hmat(b%nao, b%nao, 3), smat(b%nao, b%nao, 3)
      call zero_cube(b%nao, smat)
      call pair_launch(p%npair, p%p_i, p%p_j, b%nshell, b%maxnp, b%nao, b%sh_l, b%sh_np, b%sh_ao, &
                       b%sh_e, b%sh_c, b%sh_r, wr, wt, hmat, smat)
   end subroutine giao_pair_matrices

   subroutine zero_cube(n, a)
      integer,  intent(in)    :: n
      real(dp), intent(inout) :: a(n*n*3)
      integer :: i
      do concurrent(i = 1:n*n*3)
         a(i) = 0.0_dp
      end do
   end subroutine zero_cube

   subroutine pair_launch(npair, p_i, p_j, nshell, maxnp, nao, sh_l, sh_np, sh_ao, sh_e, &
                          sh_c, sh_r, wr, wt, hmat, smat)
      integer,  intent(in) :: npair, nshell, maxnp, nao
      integer,  intent(in) :: p_i(npair), p_j(npair)
      integer,  intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: wr, wt
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      real(dp), intent(inout) :: hmat(nao, nao, 3), smat(nao, nao, 3)
      integer :: n
      do concurrent(n = 1:npair)
         call pair_item(TRC_DC_INDEX(n), npair, p_i, p_j, nshell, maxnp, nao, sh_l, sh_np, sh_ao, &
                        sh_e, sh_c, sh_r, wr, wt, hmat, smat)
      end do
   end subroutine pair_launch

   pure subroutine pair_item(n, npair, p_i, p_j, nshell, maxnp, nao, sh_l, sh_np, sh_ao, &
                             sh_e, sh_c, sh_r, wr, wt, hmat, smat)
      !! One shell pair, both orders: the kinetic and angular-momentum matrices are not
      !! antisymmetric on their own (only their sum in the first-order Fock matrix is).
      !$acc routine seq
      integer,  intent(in) :: n, npair, nshell, maxnp, nao
      integer,  intent(in) :: p_i(npair), p_j(npair)
      integer,  intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: wr, wt
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      real(dp), intent(inout) :: hmat(nao, nao, 3), smat(nao, nao, 3)

      integer  :: side, ii, jj, la, lb, ki, kj, d, x, i, j, ia, ib, k, y, z
      integer  :: a(3), c(3)
      real(dp) :: ea, eb, zeta, hp, cf, r2
      real(dp) :: ra(3), rb(3), ua(3), pa(3), pb(3)
      real(dp) :: s(-1:IMAX, -2:GIAO_LMAX + 2, 3)
      real(dp) :: v0, t00
      real(dp) :: s0(3), s1(3), t0(3), t1(3), q(3), g(3), vr(3), tr(3)
      real(dp) :: hb(NC2, 3), sb(NC2, 3)

      do side = 1, 2
         ii = p_i(n)
         jj = p_j(n)
         if (side == 2) then
            if (ii == jj) return
            ii = p_j(n)
            jj = p_i(n)
         end if
         la = sh_l(ii)
         lb = sh_l(jj)
         r2 = 0.0_dp
         do d = 1, 3
            ra(d) = sh_r(d, ii)
            rb(d) = sh_r(d, jj)
            ua(d) = ra(d) - rb(d)
            r2 = r2 + ua(d)*ua(d)
         end do
         do x = 1, 3
            do k = 1, NC2
               hb(k, x) = 0.0_dp
               sb(k, x) = 0.0_dp
            end do
         end do
         do ki = 1, sh_np(ii)
            ea = sh_e(ki, ii)
            do kj = 1, sh_np(jj)
               eb = sh_e(kj, jj)
               zeta = ea + eb
               hp = 0.5_dp/zeta
               cf = sh_c(ki, ii)*sh_c(kj, jj)*exp(-ea*eb/zeta*r2)*(PI/zeta)*sqrt(PI/zeta)
               do d = 1, 3
                  pa(d) = -eb/zeta*ua(d)
                  pb(d) = ea/zeta*ua(d)
                  do j = -2, GIAO_LMAX + 2
                     do i = -1, IMAX
                        s(i, j, d) = 0.0_dp
                     end do
                  end do
                  s(0, 0, d) = 1.0_dp
                  do j = 0, lb + 2
                     if (j > 0) s(0, j, d) = pb(d)*s(0, j - 1, d) + hp*real(j - 1, dp)*s(0, j - 2, d)
                     do i = 1, la + 1
                        s(i, j, d) = pa(d)*s(i - 1, j, d) &
                                     + hp*(real(i - 1, dp)*s(i - 2, j, d) &
                                           + real(j, dp)*s(i - 1, j - 1, d))
                     end do
                  end do
               end do
               k = 0
               do ib = 0, (lb + 1)*(lb + 2)/2 - 1
                  call comp(lb, ib, c(1), c(2), c(3))
                  do ia = 0, (la + 1)*(la + 2)/2 - 1
                     call comp(la, ia, a(1), a(2), a(3))
                     k = k + 1
                     do d = 1, 3
                        i = a(d)
                        j = c(d)
                        s0(d) = s(i, j, d)
                        s1(d) = s(i + 1, j, d)
                        ! -1/2 d^2 on the second function, plain and with the first raised.
                        t0(d) = eb*real(2*j + 1, dp)*s(i, j, d) - 2.0_dp*eb*eb*s(i, j + 2, d) &
                                - 0.5_dp*real(j*(j - 1), dp)*s(i, j - 2, d)
                        t1(d) = eb*real(2*j + 1, dp)*s(i + 1, j, d) - 2.0_dp*eb*eb*s(i + 1, j + 2, d) &
                                - 0.5_dp*real(j*(j - 1), dp)*s(i + 1, j - 2, d)
                        ! (r - R_j) and d/dr on the second function.
                        q(d) = s(i, j + 1, d)
                        g(d) = real(j, dp)*s(i, j - 1, d) - 2.0_dp*eb*s(i, j + 1, d)
                     end do
                     v0 = s0(1)*s0(2)*s0(3)
                     t00 = t0(1)*s0(2)*s0(3) + s0(1)*t0(2)*s0(3) + s0(1)*s0(2)*t0(3)
                     vr(1) = s1(1)*s0(2)*s0(3) + ra(1)*v0
                     vr(2) = s0(1)*s1(2)*s0(3) + ra(2)*v0
                     vr(3) = s0(1)*s0(2)*s1(3) + ra(3)*v0
                     tr(1) = t1(1)*s0(2)*s0(3) + s1(1)*(t0(2)*s0(3) + s0(2)*t0(3)) + ra(1)*t00
                     tr(2) = t1(2)*s0(1)*s0(3) + s1(2)*(t0(1)*s0(3) + s0(1)*t0(3)) + ra(2)*t00
                     tr(3) = t1(3)*s0(1)*s0(2) + s1(3)*(t0(1)*s0(2) + s0(1)*t0(2)) + ra(3)*t00
                     do x = 1, 3
                        y = mod(x, 3) + 1
                        z = mod(x + 1, 3) + 1
                        sb(k, x) = sb(k, x) + 0.5_dp*cf*(ua(y)*vr(z) - ua(z)*vr(y))
                        hb(k, x) = hb(k, x) + cf*(wt*0.5_dp*(ua(y)*tr(z) - ua(z)*tr(y)) &
                                                  + wr*s0(x)*(q(y)*g(z) - g(y)*q(z)))
                     end do
                  end do
               end do
            end do
         end do
         do x = 1, 3
            k = 0
            do ib = 0, (lb + 1)*(lb + 2)/2 - 1
               do ia = 0, (la + 1)*(la + 2)/2 - 1
                  k = k + 1
                  hmat(sh_ao(ii) + ia, sh_ao(jj) + ib, x) = hmat(sh_ao(ii) + ia, sh_ao(jj) + ib, x) + hb(k, x)
                  if (r2 > 0.0_dp) then
                     smat(sh_ao(ii) + ia, sh_ao(jj) + ib, x) = sb(k, x)
                  end if
               end do
            end do
         end do
      end do
   end subroutine pair_item

   ! ---- nuclear attraction ----------------------------------------------------

   subroutine giao_nuclear(b, p, w, hmat)
      !! hmat += w <G i|V_nuc|j>, V_nuc = -sum_C Z_C/|r - C|, all on the device.
      type(trc_basis_t),    intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(in) :: w
      real(dp), intent(inout) :: hmat(b%nao, b%nao, 3)
      call nuclear_launch(p%npair, p%p_i, p%p_j, b%nshell, b%maxnp, b%nao, b%natm, b%sh_l, b%sh_np, &
                          b%sh_ao, b%sh_e, b%sh_c, b%sh_r, b%at_z, b%at_r, w, hmat)
   end subroutine giao_nuclear

   subroutine nuclear_launch(npair, p_i, p_j, nshell, maxnp, nao, natm, sh_l, sh_np, sh_ao, &
                             sh_e, sh_c, sh_r, at_z, at_r, w, hmat)
      integer,  intent(in) :: npair, nshell, maxnp, nao, natm
      integer,  intent(in) :: p_i(npair), p_j(npair)
      integer,  intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      real(dp), intent(in) :: w
      real(dp), intent(in) :: at_z(natm), at_r(3, natm)
      real(dp), intent(inout) :: hmat(nao, nao, 3)
      integer :: n
      do concurrent(n = 1:npair)
         call nuclear_item(TRC_DC_INDEX(n), npair, p_i, p_j, nshell, maxnp, nao, natm, sh_l, sh_np, &
                           sh_ao, sh_e, sh_c, sh_r, at_z, at_r, w, hmat)
      end do
   end subroutine nuclear_launch

   pure subroutine nuclear_item(n, npair, p_i, p_j, nshell, maxnp, nao, natm, sh_l, sh_np, sh_ao, &
                                sh_e, sh_c, sh_r, at_z, at_r, w, hmat)
      !! One shell pair: the nuclei's Hermite potential on each primitive pair, contracted.
      !$acc routine seq
      integer,  intent(in) :: n, npair, nshell, maxnp, nao, natm
      integer,  intent(in) :: p_i(npair), p_j(npair)
      integer,  intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      real(dp), intent(in) :: w
      real(dp), intent(in) :: at_z(natm), at_r(3, natm)
      real(dp), intent(inout) :: hmat(nao, nao, 3)

      integer  :: ii, jj, la, lb, ki, kj, d, ic, h, cur, nh
      real(dp) :: ea, eb, zeta, cf, r2
      real(dp) :: ra(3), ua(3), pa(3), pb(3), pc(3)
      real(dp) :: e(0:TMAX, 0:IMAX, 0:IMAX, 3), r(NHR, 0:1), pot(NPOT), block(NC2, 3)

      ii = p_i(n)
      jj = p_j(n)
      la = sh_l(ii)
      lb = sh_l(jj)
      nh = nherm(la + lb + 1)
      r2 = 0.0_dp
      do d = 1, 3
         ra(d) = sh_r(d, ii)
         ua(d) = ra(d) - sh_r(d, jj)
         r2 = r2 + ua(d)*ua(d)
         do h = 1, NC2
            block(h, d) = 0.0_dp
         end do
      end do
      if (r2 == 0.0_dp) return
      do ki = 1, sh_np(ii)
         ea = sh_e(ki, ii)
         do kj = 1, sh_np(jj)
            eb = sh_e(kj, jj)
            zeta = ea + eb
            cf = sh_c(ki, ii)*sh_c(kj, jj)*exp(-ea*eb/zeta*r2)*TWO_PI/zeta
            do d = 1, 3
               pa(d) = -eb/zeta*ua(d)
               pb(d) = ea/zeta*ua(d)
            end do
            do h = 1, nh
               pot(h) = 0.0_dp
            end do
            do ic = 1, natm
               if (at_z(ic) == 0.0_dp) cycle
               do d = 1, 3
                  pc(d) = ra(d) + pa(d) - at_r(d, ic)
               end do
               call hermite_r(la + lb + 1, zeta, pc(1), pc(2), pc(3), r, cur)
               do h = 1, nh
                  pot(h) = pot(h) - at_z(ic)*r(h, cur)
               end do
            end do
            call e_tables(la + 1, lb, 0.5_dp/zeta, pa, pb, e)
            call gauge_contract(la, lb, e, pot, cf, ua, ra, block)
         end do
      end do
      call add_antisymmetric(la, lb, sh_ao(ii), sh_ao(jj), nao, block, w, hmat)
   end subroutine nuclear_item

   ! ---- the electrons' Coulomb potential --------------------------------------

   subroutine giao_coulomb(md, nao, dmat, w, hmat)
      !! hmat += w <G i|J[D]|j> for a symmetric density, over `md`'s basis; dmat (nao, nao)
      !! and hmat (nao, nao, 3) are on the device. No quartet is formed: the density's
      !! Hermite potential to one order above the pair's is the MD Coulomb gradient's own
      !! ket and Hermite stage, and only the bra contraction is new. It equals minus
      !! libcint's int2e_ig1 contracted with D over the second pair.
      type(trc_mdj_t), intent(inout) :: md
      integer,  intent(in) :: nao
      real(dp), intent(in) :: w
      real(dp), intent(in) :: dmat(nao, nao)
      real(dp), intent(inout) :: hmat(nao, nao, 3)
      real(dp), allocatable :: bnd(:)
      integer :: t, lp

      allocate (bnd(max(md%nhp_all, 1)))
      !$acc enter data create(bnd)
      call coulomb_bound(md%nhp_all, md%mp_z, md%mp_px, md%mp_py, md%mp_pz, md%mp_ax, md%mp_ay, &
                         md%mp_az, md%mp_bx, md%mp_by, md%mp_bz, md%mp_ip, bnd)
      call mdj_raised_potential(md, nao, dmat, bnd)
      !$acc exit data delete(bnd)
      deallocate (bnd)
      do t = 1, md%ntype
         if (md%ty_ns(t) == 0) cycle
         lp = md%ty_la(t) + md%ty_lb(t)
         call coulomb_launch(md%ty_la(t), md%ty_lb(t), md%ty_ns(t), md%ty_s0(t), md%cl_k0(lp), &
                             md%cl_nk(lp), md%gcl_hb(lp), md%nhp_all, md%mp_z, md%mp_px, md%mp_py, &
                             md%mp_pz, md%mp_ax, md%mp_ay, md%mp_az, md%mp_bx, md%mp_by, md%mp_bz, &
                             md%mp_c, md%nsp, md%sp_ao1, md%sp_ao2, md%sp_k0, &
                             md%sp_nk, md%ngt, md%gjt, nao, w, hmat)
      end do
   end subroutine giao_coulomb

   subroutine coulomb_bound(nhp, mp_z, mp_px, mp_py, mp_pz, mp_ax, mp_ay, mp_az, mp_bx, mp_by, &
                            mp_bz, mp_ip, bnd)
      !! The Coulomb norm of G times each pair distribution, for the (P, Q) screen: the plain
      !! bound times (1/2)|AB| (|P| + BOUND_EXTENT/sqrt(p)), the size of G over a distribution
      !! that decays as exp(-p |r - P|^2). BOUND_EXTENT covers the polynomial factors; the
      !! screen's own margin of 1e-3 sits on top.
      integer,  intent(in) :: nhp
      real(dp), intent(in) :: mp_z(nhp), mp_px(nhp), mp_py(nhp), mp_pz(nhp), mp_ip(nhp)
      real(dp), intent(in) :: mp_ax(nhp), mp_ay(nhp), mp_az(nhp), mp_bx(nhp), mp_by(nhp), mp_bz(nhp)
      real(dp), intent(inout) :: bnd(nhp)
      real(dp), parameter :: BOUND_EXTENT = 4.0_dp
      integer :: k
      do concurrent(k = 1:nhp)
         bnd(k) = mp_ip(k)*0.5_dp*sqrt((mp_ax(k) - mp_bx(k))**2 + (mp_ay(k) - mp_by(k))**2 &
                                       + (mp_az(k) - mp_bz(k))**2) &
                  *(sqrt(mp_px(k)**2 + mp_py(k)**2 + mp_pz(k)**2) + BOUND_EXTENT/sqrt(mp_z(k)))
      end do
   end subroutine coulomb_bound

   subroutine coulomb_launch(la, lb, ns, s0, k0, nk, hb, nhp, mp_z, mp_px, mp_py, mp_pz, mp_ax, mp_ay, &
                             mp_az, mp_bx, mp_by, mp_bz, mp_c, nsp, sp_ao1, sp_ao2, &
                             sp_k0, sp_nk, ngt, gjt, nao, w, hmat)
      integer,  intent(in) :: la, lb, ns, s0, k0, nk, hb, nhp, nsp, ngt, nao
      real(dp), intent(in) :: mp_z(nhp), mp_px(nhp), mp_py(nhp), mp_pz(nhp), mp_c(nhp)
      real(dp), intent(in) :: mp_ax(nhp), mp_ay(nhp), mp_az(nhp), mp_bx(nhp), mp_by(nhp), mp_bz(nhp)
      integer,  intent(in) :: sp_ao1(nsp), sp_ao2(nsp), sp_k0(nsp), sp_nk(nsp)
      real(dp), intent(in) :: w
      real(dp), intent(in) :: gjt(ngt)
      real(dp), intent(inout) :: hmat(nao, nao, 3)
      integer :: i
      do concurrent(i = 1:ns)
         call coulomb_item(TRC_DC_INDEX(i), la, lb, s0, k0, nk, hb, nhp, mp_z, mp_px, mp_py, mp_pz, mp_ax, &
                           mp_ay, mp_az, mp_bx, mp_by, mp_bz, mp_c, nsp, sp_ao1, sp_ao2, &
                           sp_k0, sp_nk, ngt, gjt, nao, w, hmat)
      end do
   end subroutine coulomb_launch

   pure subroutine coulomb_item(i, la, lb, s0, k0, nk, hb, nhp, mp_z, mp_px, mp_py, mp_pz, mp_ax, mp_ay, &
                                mp_az, mp_bx, mp_by, mp_bz, mp_c, nsp, sp_ao1, sp_ao2, &
                                sp_k0, sp_nk, ngt, gjt, nao, w, hmat)
      !! One shell pair of a type, both orders by antisymmetry.
      !$acc routine seq
      integer,  intent(in) :: i, la, lb, s0, k0, nk, hb, nhp, nsp, ngt, nao
      real(dp), intent(in) :: mp_z(nhp), mp_px(nhp), mp_py(nhp), mp_pz(nhp), mp_c(nhp)
      real(dp), intent(in) :: mp_ax(nhp), mp_ay(nhp), mp_az(nhp), mp_bx(nhp), mp_by(nhp), mp_bz(nhp)
      integer,  intent(in) :: sp_ao1(nsp), sp_ao2(nsp), sp_k0(nsp), sp_nk(nsp)
      real(dp), intent(in) :: w
      real(dp), intent(in) :: gjt(ngt)
      real(dp), intent(inout) :: hmat(nao, nao, 3)
      integer  :: s, k, kk, h, d
      real(dp) :: pa(3), pb(3), ra(3), ua(3)
      real(dp) :: e(0:TMAX, 0:IMAX, 0:IMAX, 3), pot(NPOT), block(NC2, 3)
      s = s0 + i
      do d = 1, 3
         do h = 1, NC2
            block(h, d) = 0.0_dp
         end do
      end do
      do k = 1, sp_nk(s)
         kk = sp_k0(s) + k
         pa(1) = mp_ax(kk)
         pa(2) = mp_ay(kk)
         pa(3) = mp_az(kk)
         pb(1) = mp_bx(kk)
         pb(2) = mp_by(kk)
         pb(3) = mp_bz(kk)
         ra(1) = mp_px(kk) - pa(1)
         ra(2) = mp_py(kk) - pa(2)
         ra(3) = mp_pz(kk) - pa(3)
         do d = 1, 3
            ua(d) = pb(d) - pa(d)
         end do
         if (ua(1)**2 + ua(2)**2 + ua(3)**2 == 0.0_dp) return
         do h = 1, nherm(la + lb + 1)
            pot(h) = gjt(hb + (h - 1)*nk + kk - k0)
         end do
         call e_tables(la + 1, lb, 0.5_dp/mp_z(kk), pa, pb, e)
         call gauge_contract(la, lb, e, pot, mp_c(kk), ua, ra, block)
      end do
      call add_antisymmetric(la, lb, sp_ao1(s), sp_ao2(s), nao, block, w, hmat)
   end subroutine coulomb_item

   ! ---- the nuclear moments, contracted per nucleus ---------------------------

   integer function giao_block_length(nper) result(n)
      !! Primitive pairs in one block when each holds `nper` doubles: MOMENT_BLOCK_DOUBLES'
      !! worth, or TRC_NMR_BLOCK pairs (the forced-chunk switch a test uses).
      integer, intent(in) :: nper
      character(len=16) :: text
      integer :: ios, v
      n = max(PAIR_CHUNK, MOMENT_BLOCK_DOUBLES/nper)
      text = " "
      call get_environment_variable("TRC_NMR_BLOCK", text)
      if (len_trim(text) == 0) return
      read (text, *, iostat=ios) v
      if (ios == 0 .and. v > 0) n = v
   end function giao_block_length

   subroutine giao_moments(b, p, para, ndm, dmat, sigma, nlaunch)
      !! The nuclear-moment integrals contracted with densities, sigma(x, y, atom) with x the
      !! field and y the moment, atomic units before the squared fine-structure constant.
      !!
      !! para = .false., the diamagnetic part, with dmat(:, :, 1) the total density D:
      !!    sum_ij D_ij [ (1/2) <i|F_x (r-R_j)_y|j> - delta_xy (1/2) <i|F.(r-R_j)|j>
      !!                  - <G_x i|(F x grad)_y|j> ]
      !! which is int1e_giao_a11part less its trace, plus int1e_a01gp.
      !!
      !! para = .true., the paramagnetic part, with dmat(:, :, x) the generator of the
      !! first-order density in field direction x:
      !!    -2 sum_ij dmat_ji(x) <i|(F x grad)_y|j>,  int1e_prinvxp.
      !!
      !! F = grad(1/|r - C|). `b`, `p` and `dmat` are on the device; `sigma` is host. The memory
      !! is one block of coefficients, never a matrix per nucleus; the launches are two per
      !! block and angular-momentum class, whatever the number of nuclei.
      type(trc_basis_t),    intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      logical, intent(in) :: para
      integer, intent(in) :: ndm
      !! 1, or 3 for the paramagnetic part
      real(dp), intent(in)  :: dmat(b%nao, b%nao, ndm)
      real(dp), intent(out) :: sigma(3, 3, b%natm)
      integer, intent(out), optional :: nlaunch
      !! Kernel launches made, for a test of the blocking.

      integer, allocatable :: tn(:), tk(:)
      integer :: lp, n, k, m, ntask, k0, nb, nh, lr, nblk, nrun
      real(dp) :: cut
      real(dp), allocatable :: gm(:)

      sigma = 0.0_dp
      nrun = 0
      ! A primitive pair whose coefficient is this far below the pair list's threshold
      ! cannot be seen in a shielding.
      cut = p%thresh*1.0e-4_dp
      allocate (tn(max(p%npp, 1)), tk(max(p%npp, 1)))
      !$acc enter data copyin(sigma) create(tn, tk)
      do lp = 0, 2*GIAO_LMAX
         ntask = 0
         do n = 1, p%npair
            if (b%sh_l(p%p_i(n)) + b%sh_l(p%p_j(n)) /= lp) cycle
            do k = 1, p%pp_n(n)
               m = p%pp_off(n) + k
               if (abs(p%pp_k(m))*TWO_PI/p%pp_z(m) < cut) cycle
               ntask = ntask + 1
               tn(ntask) = n
               tk(ntask) = k
            end do
         end do
         if (ntask == 0) cycle
         !$acc update device(tn(1:ntask), tk(1:ntask))
         lr = lp + 3
         if (para) lr = lp + 2
         nh = nherm(lr)
         nblk = min(ntask, giao_block_length(NXY*nh))
         allocate (gm(nh*NXY*nblk))
         !$acc enter data create(gm)
         do k0 = 0, ntask - 1, nblk
            nb = min(nblk, ntask - k0)
            call moment_form(para, k0, nb, nh, gm, ntask, tn, tk, p%npair, p%p_i, p%p_j, b%nshell, &
                             b%maxnp, b%nao, b%sh_l, b%sh_np, b%sh_ao, b%sh_e, b%sh_c, &
                             b%sh_r, ndm, dmat)
            call moment_eval(lr, k0, nb, nh, gm, ntask, tn, tk, p%npair, p%pp_off, p%npp, p%pp_z, &
                             p%pp_p, b%natm, b%at_r, sigma)
            nrun = nrun + 2
         end do
         !$acc exit data delete(gm)
         deallocate (gm)
      end do
      !$acc update self(sigma)
      !$acc exit data delete(sigma, tn, tk)
      deallocate (tn, tk)
      if (present(nlaunch)) nlaunch = nrun
   end subroutine giao_moments

   subroutine moment_form(para, k0, nb, nh, gm, ntask, tn, tk, npair, p_i, p_j, nshell, maxnp, nao, &
                          sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, ndm, dmat)
      logical,  intent(in) :: para
      integer,  intent(in) :: k0, nb, nh, ntask, npair, nshell, maxnp, nao, ndm
      real(dp), intent(inout) :: gm(nh, NXY, nb)
      integer,  intent(in) :: tn(ntask), tk(ntask), p_i(npair), p_j(npair)
      integer,  intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      real(dp), intent(in) :: dmat(nao, nao, ndm)
      integer :: k
      do concurrent(k = 1:nb)
         call moment_form_item(TRC_DC_INDEX(k), para, k0, nb, nh, gm, ntask, tn, tk, npair, p_i, p_j, &
                               nshell, maxnp, nao, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, ndm, dmat)
      end do
   end subroutine moment_form

   pure subroutine moment_line(d, raised, deriv, a, b, ra, eb, e, line)
      !! One direction's Hermite coefficients of x^raised times a, times d^deriv/dx b.
      !! ra is the first centre's coordinate: x = (x - A) + A.
      !$acc routine seq
      integer,  intent(in) :: d, a, b
      logical,  intent(in) :: raised, deriv
      real(dp), intent(in) :: ra, eb
      real(dp), intent(in) :: e(0:TMAX, 0:IMAX, 0:IMAX, 3)
      real(dp), intent(out) :: line(0:TMAX)
      integer :: t
      if (deriv) then
         do t = 0, TMAX
            line(t) = -2.0_dp*eb*e(t, a, b + 1, d)
         end do
         if (b > 0) then
            do t = 0, TMAX
               line(t) = line(t) + real(b, dp)*e(t, a, b - 1, d)
            end do
         end if
         if (raised) then
            do t = 0, TMAX
               line(t) = ra*line(t) - 2.0_dp*eb*e(t, a + 1, b + 1, d)
            end do
            if (b > 0) then
               do t = 0, TMAX
                  line(t) = line(t) + real(b, dp)*e(t, a + 1, b - 1, d)
               end do
            end if
         end if
      else
         do t = 0, TMAX
            line(t) = e(t, a, b, d)
         end do
         if (raised) then
            do t = 0, TMAX
               line(t) = ra*line(t) + e(t, a + 1, b, d)
            end do
         end if
      end if
   end subroutine moment_line

   pure subroutine moment_form_item(k, para, k0, nb, nh, gm, ntask, tn, tk, npair, p_i, p_j, nshell, &
                                    maxnp, nao, sh_l, sh_np, sh_ao, sh_e, sh_c, sh_r, ndm, dmat)
      !! gm(:, x + 3(y-1), k): the Hermite coefficients whose dot product with R(P - C) is
      !! this primitive pair's sigma_xy at the nucleus C. The gradient of 1/|r - C| is one
      !! Hermite order: the integral of Lambda_t F_f is (2 pi/p) R_{t + e_f}(P - C).
      !$acc routine seq
      integer,  intent(in) :: k, k0, nb, nh, ntask, npair, nshell, maxnp, nao, ndm
      logical,  intent(in) :: para
      real(dp), intent(inout) :: gm(nh, NXY, nb)
      integer,  intent(in) :: tn(ntask), tk(ntask), p_i(npair), p_j(npair)
      integer,  intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      real(dp), intent(in) :: dmat(nao, nao, ndm)

      integer  :: n, ii, jj, ki, kj, side, la, lb, d, x, y, z, h, ia, ib, mu, nu
      integer  :: a(3), c(3)
      integer  :: t, u, v, ic, id
      integer  :: tt(3), nt(3)
      real(dp) :: ea, eb, zeta, cf, cp, r2, term, q
      real(dp) :: ra(3), ua(3), pa(3), pb(3), w(3)
      real(dp) :: e(0:TMAX, 0:IMAX, 0:IMAX, 3), line(0:TMAX, 3), one(0:TMAX), coef(3)

      do x = 1, NXY
         do h = 1, nh
            gm(h, x, k) = 0.0_dp
         end do
      end do
      n = tn(k0 + k)
      do side = 1, 2
         ii = p_i(n)
         jj = p_j(n)
         ki = (tk(k0 + k) - 1)/sh_np(jj) + 1
         kj = tk(k0 + k) - (ki - 1)*sh_np(jj)
         if (side == 2) then
            if (ii == jj) return
            ! The other order of the pair: the operators act on the second function.
            h = ii
            ii = jj
            jj = h
            h = ki
            ki = kj
            kj = h
         end if
         la = sh_l(ii)
         lb = sh_l(jj)
         ea = sh_e(ki, ii)
         eb = sh_e(kj, jj)
         zeta = ea + eb
         r2 = 0.0_dp
         do d = 1, 3
            ra(d) = sh_r(d, ii)
            ua(d) = ra(d) - sh_r(d, jj)
            r2 = r2 + ua(d)*ua(d)
            pa(d) = -eb/zeta*ua(d)
            pb(d) = ea/zeta*ua(d)
         end do
         cp = sh_c(ki, ii)*sh_c(kj, jj)*exp(-ea*eb/zeta*r2)*TWO_PI/zeta
         call e_tables(la + 1, lb + 1, 0.5_dp/zeta, pa, pb, e)
         do ib = 0, (lb + 1)*(lb + 2)/2 - 1
            call comp(lb, ib, c(1), c(2), c(3))
            nu = sh_ao(jj) + ib
            do ia = 0, (la + 1)*(la + 2)/2 - 1
               call comp(la, ia, a(1), a(2), a(3))
               mu = sh_ao(ii) + ia
               if (para) then
                  do x = 1, 3
                     w(x) = 2.0_dp*cp*dmat(nu, mu, x)
                  end do
                  ! -w(x) <a|(F x grad)_y|b>
                  do id = 1, 3
                     do d = 1, 3
                        call moment_line(d, .false., d == id, a(d), c(d), 0.0_dp, eb, e, one)
                        do t = 0, TMAX
                           line(t, d) = one(t)
                        end do
                        nt(d) = a(d) + c(d) + merge(1, 0, d == id)
                     end do
                     do t = 0, nt(1)
                        do u = 0, nt(2)
                           q = line(t, 1)*line(u, 2)
                           do v = 0, nt(3)
                              term = q*line(v, 3)
                              do y = 1, 3
                                 if (y == id) cycle
                                 z = 6 - y - id
                                 tt(1) = t
                                 tt(2) = u
                                 tt(3) = v
                                 tt(z) = tt(z) + 1
                                 h = hid(tt(1), tt(2), tt(3))
                                 cf = -levi(y, z, id)*term
                                 do x = 1, 3
                                    gm(h, x + 3*(y - 1), k) = gm(h, x + 3*(y - 1), k) + cf*w(x)
                                 end do
                              end do
                           end do
                        end do
                     end do
                  end do
               else
                  w(1) = cp*dmat(mu, nu, 1)
                  ! (1/2) <a|F_x (r - R_b)_y|b>, less its trace.
                  do y = 1, 3
                     do d = 1, 3
                        nt(d) = a(d) + c(d) + merge(1, 0, d == y)
                        do t = 0, TMAX
                           line(t, d) = e(t, a(d), c(d) + merge(1, 0, d == y), d)
                        end do
                     end do
                     do t = 0, nt(1)
                        do u = 0, nt(2)
                           q = 0.5_dp*w(1)*line(t, 1)*line(u, 2)
                           do v = 0, nt(3)
                              term = q*line(v, 3)
                              do x = 1, 3
                                 tt(1) = t
                                 tt(2) = u
                                 tt(3) = v
                                 tt(x) = tt(x) + 1
                                 h = hid(tt(1), tt(2), tt(3))
                                 gm(h, x + 3*(y - 1), k) = gm(h, x + 3*(y - 1), k) + term
                                 if (x == y) then
                                    do d = 1, 9, 4
                                       gm(h, d, k) = gm(h, d, k) - term
                                    end do
                                 end if
                              end do
                           end do
                        end do
                     end do
                  end do
                  if (r2 == 0.0_dp) cycle
                  ! -<G_x a|(F x grad)_y|b>: G_x is (1/2) eps_x,z,ic u_z r_ic.
                  do ic = 1, 3
                     do x = 1, 3
                        coef(x) = 0.0_dp
                        if (x /= ic) coef(x) = 0.5_dp*w(1)*levi(x, 6 - x - ic, ic)*ua(6 - x - ic)
                     end do
                     do id = 1, 3
                        do d = 1, 3
                           call moment_line(d, d == ic, d == id, a(d), c(d), ra(d), eb, e, one)
                           do t = 0, TMAX
                              line(t, d) = one(t)
                           end do
                           nt(d) = a(d) + c(d) + merge(1, 0, d == id) + merge(1, 0, d == ic)
                        end do
                        do t = 0, nt(1)
                           do u = 0, nt(2)
                              q = line(t, 1)*line(u, 2)
                              do v = 0, nt(3)
                                 term = q*line(v, 3)
                                 do y = 1, 3
                                    if (y == id) cycle
                                    z = 6 - y - id
                                    tt(1) = t
                                    tt(2) = u
                                    tt(3) = v
                                    tt(z) = tt(z) + 1
                                    h = hid(tt(1), tt(2), tt(3))
                                    cf = -levi(y, z, id)*term
                                    do x = 1, 3
                                       if (x == ic) cycle
                                       gm(h, x + 3*(y - 1), k) = gm(h, x + 3*(y - 1), k) + cf*coef(x)
                                    end do
                                 end do
                              end do
                           end do
                        end do
                     end do
                  end do
               end if
            end do
         end do
      end do
   end subroutine moment_form_item

   subroutine moment_eval(lr, k0, nb, nh, gm, ntask, tn, tk, npair, pp_off, npp, pp_z, pp_p, natm, at_r, &
                          sigma)
      !! sigma(:, :, C) += gm . R(P - C): one item per (nucleus, chunk of primitive pairs).
      integer,  intent(in) :: lr, k0, nb, nh, ntask, npair, npp, natm
      real(dp), intent(in) :: gm(nh, NXY, nb), pp_z(npp), pp_p(3, npp), at_r(3, natm)
      integer,  intent(in) :: tn(ntask), tk(ntask), pp_off(npair)
      real(dp), intent(inout) :: sigma(NXY, natm)
      integer :: i, nchunk
      nchunk = (nb + PAIR_CHUNK - 1)/PAIR_CHUNK
      do concurrent(i = 1:natm*nchunk)
         call moment_eval_item(TRC_DC_INDEX(i), lr, k0, nb, nh, gm, ntask, tn, tk, npair, pp_off, npp, &
                               pp_z, pp_p, natm, at_r, sigma)
      end do
   end subroutine moment_eval

   pure subroutine moment_eval_item(i, lr, k0, nb, nh, gm, ntask, tn, tk, npair, pp_off, npp, pp_z, pp_p, &
                                    natm, at_r, sigma)
      !$acc routine seq
      integer,  intent(in) :: i, lr, k0, nb, nh, ntask, npair, npp, natm
      real(dp), intent(in) :: gm(nh, NXY, nb), pp_z(npp), pp_p(3, npp), at_r(3, natm)
      integer,  intent(in) :: tn(ntask), tk(ntask), pp_off(npair)
      real(dp), intent(inout) :: sigma(NXY, natm)
      integer  :: ic, k, m, h, x, cur, first
      real(dp) :: s
      real(dp) :: r(NHR, 0:1), acc(NXY)
      ! Nucleus fastest, so a warp's threads read one chunk's coefficients.
      ic = mod(i - 1, natm) + 1
      first = ((i - 1)/natm)*PAIR_CHUNK
      do x = 1, NXY
         acc(x) = 0.0_dp
      end do
      do k = first + 1, min(first + PAIR_CHUNK, nb)
         m = pp_off(tn(k0 + k)) + tk(k0 + k)
         call hermite_r(lr, pp_z(m), pp_p(1, m) - at_r(1, ic), pp_p(2, m) - at_r(2, ic), &
                        pp_p(3, m) - at_r(3, ic), r, cur)
         do x = 1, NXY
            s = 0.0_dp
            do h = 1, nh
               s = s + gm(h, x, k)*r(h, cur)
            end do
            acc(x) = acc(x) + s
         end do
      end do
      do x = 1, NXY
         !$acc atomic update
         sigma(x, ic) = sigma(x, ic) + acc(x)
      end do
   end subroutine moment_eval_item

end module trc_giao
