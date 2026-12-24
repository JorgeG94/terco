!
! The field-derivative exchange kernel, included into one module per class
! (scripts/gen_giao.py) whose parameters LA, LB, LC, LD, NROOTS and NDC are the
! loop bounds. See trc_giao_k for the equations and the screening.
!
   subroutine giao_k_launch(nwork, nbra, bra_i, bra_j, bra_w, bra_off, nket, ket_i, ket_j, ket_q, &
                            nbas, sh_ao, sh_r, npp, pp_off, pp_n, pp_p, pp_r, pp_c, cut, dsh, nao, dmat, kmat)
      integer,        intent(in) :: nbra, nket, nbas, npp, nao
      integer(int64), intent(in) :: nwork
      integer,        intent(in) :: bra_i(nbra), bra_j(nbra), ket_i(nket), ket_j(nket)
      integer(int64), intent(in) :: bra_off(nbra + 1)
      real(dp),       intent(in) :: bra_w(nbra), ket_q(nket)
      integer,        intent(in) :: sh_ao(nbas), pp_off(nbas*nbas), pp_n(nbas*nbas)
      real(dp),       intent(in) :: sh_r(3, nbas), pp_p(npp), pp_r(npp, 3), pp_c(npp)
      real(dp),       intent(in) :: cut
      real(dp),       intent(in) :: dsh(nbas, nbas), dmat(nao, nao)
      real(dp),       intent(inout) :: kmat(nao, nao, 3)
      integer(int64) :: t
      do concurrent(t = 1_int64:nwork)
         call giao_k_item(TRC_DC_INDEX(t), nbra, bra_i, bra_j, bra_w, bra_off, nket, ket_i, ket_j, ket_q, &
                          nbas, sh_ao, sh_r, npp, pp_off, pp_n, pp_p, pp_r, pp_c, cut, dsh, nao, dmat, kmat)
      end do
   end subroutine giao_k_launch

   pure subroutine comp(l, ic, px, py, pz)
      !! (l, ic) -> powers, in the build's Cartesian order.
      !$acc routine seq
      integer, intent(in)  :: l, ic
      integer, intent(out) :: px, py, pz
#include "trc_cart_comp.inc"
   end subroutine comp

   pure subroutine axis_table(c0, c1, b10, b01, b00, ab, cd, g00, h)
      !! One direction's integrals (a b|c d), a up to LA + 1, at one root: the two-dimensional
      !! recurrence on (0..LA+LB+1 | 0..LC+LD), then the transfers to d and to b.
      !$acc routine seq
      real(dp), intent(in)  :: c0, c1, b10, b01, b00, ab, cd, g00
      real(dp), intent(out) :: h(0:LA + 1, 0:LB, 0:LC, 0:LD)
      real(dp) :: g(0:LA + LB + 1, 0:LC + LD), t(0:LA + LB + 1, 0:LC)
      integer :: i, j, k, l
      g(0, 0) = g00
      g(1, 0) = c0*g00
      do i = 1, LA + LB
         g(i + 1, 0) = c0*g(i, 0) + real(i, dp)*b10*g(i - 1, 0)
      end do
      do k = 0, LC + LD - 1
         do i = 0, LA + LB + 1
            g(i, k + 1) = c1*g(i, k)
            if (k > 0) g(i, k + 1) = g(i, k + 1) + real(k, dp)*b01*g(i, k - 1)
            if (i > 0) g(i, k + 1) = g(i, k + 1) + real(i, dp)*b00*g(i - 1, k)
         end do
      end do
      do l = 0, LD
         do k = 0, LC
            do i = 0, LA + LB + 1
               t(i, k) = g(i, k)
            end do
         end do
         do j = 0, LB
            do k = 0, LC
               do i = 0, LA + 1
                  h(i, j, k, l) = t(i, k)
               end do
            end do
            ! (a b+1| = (a+1 b| + (A - B) (a b|, in place.
            if (j < LB) then
               do k = 0, LC
                  do i = 0, LA + LB - j
                     t(i, k) = t(i + 1, k) + ab*t(i, k)
                  end do
               end do
            end if
         end do
         do k = 0, LC + LD - 1
            if (k + l >= LC + LD) exit
            do i = 0, LA + LB + 1
               g(i, k) = g(i, k + 1) + cd*g(i, k)
            end do
         end do
      end do
   end subroutine axis_table

   pure subroutine giao_k_item(t, nbra, bra_i, bra_j, bra_w, bra_off, nket, ket_i, ket_j, ket_q, nbas, &
                               sh_ao, sh_r, npp, pp_off, pp_n, pp_p, pp_r, pp_c, cut, dsh, nao, dmat, kmat)
      !! One quartet, or NDC components of its last shell: V(x) = <G_x a b|c d> and its four
      !! exchange blocks. The bra pair stands for both orders, V changing sign with them; the
      !! ket pair for both of its own.
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer,        intent(in) :: nbra, nket, nbas, npp, nao
      integer,        intent(in) :: bra_i(nbra), bra_j(nbra), ket_i(nket), ket_j(nket)
      integer(int64), intent(in) :: bra_off(nbra + 1)
      real(dp),       intent(in) :: bra_w(nbra), ket_q(nket)
      integer,        intent(in) :: sh_ao(nbas), pp_off(nbas*nbas), pp_n(nbas*nbas)
      real(dp),       intent(in) :: sh_r(3, nbas), pp_p(npp), pp_r(npp, 3), pp_c(npp)
      real(dp),       intent(in) :: cut
      real(dp),       intent(in) :: dsh(nbas, nbas), dmat(nao, nao)
      real(dp),       intent(inout) :: kmat(nao, nao, 3)

      integer, parameter :: NA = (LA + 1)*(LA + 2)/2, NB = (LB + 1)*(LB + 2)/2
      integer, parameter :: NC = (LC + 1)*(LC + 2)/2, ND = (LD + 1)*(LD + 2)/2
      integer, parameter :: NCHUNK = ND/NDC
      real(dp), parameter :: TWO_PI_2_5 = 34.986836655249725_dp
      integer(int64) :: rest
      integer  :: lo, hi, mid, ib, ik, ch, i, j, k, l, d, x, kp, kq, rt, a, b, c, dd, ma, mb, mc, md
      integer  :: pwa(3, NA), pwb(3, NB), pwc(3, NC), pwd(3, NDC)
      real(dp) :: wd, zeta, eta, zpe, rho, tval, pref, size, s
      real(dp) :: u(3), ra(3), ab(3), cd(3)
      real(dp) :: w0
      real(dp) :: ru(NROOTS), rw(NROOTS), pq(3), pa(3), qc(3)
      real(dp) :: tx(0:LA + 1, 0:LB, 0:LC, 0:LD), ty(0:LA + 1, 0:LB, 0:LC, 0:LD)
      real(dp) :: tz(0:LA + 1, 0:LB, 0:LC, 0:LD)
      real(dp) :: px, py, pz, rx, ry, rz
      real(dp) :: v(3, NA, NB, NC, NDC)
      real(dp) :: djk, djl, dik, dil
      real(dp) :: k_il(3, NA, NDC), k_ik(3, NA, NC), k_jl(3, NB, NDC), k_jk(3, NB, NC)

      ! The bra of this item: bra_off(ib) < t <= bra_off(ib + 1).
      lo = 1
      hi = nbra
      do while (lo < hi)
         mid = (lo + hi + 1)/2
         if (bra_off(mid) < t) then
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      ib = lo
      rest = t - bra_off(ib) - 1_int64
      ik = int(rest/NCHUNK) + 1
      ch = int(mod(rest, int(NCHUNK, int64)))
      i = bra_i(ib)
      j = bra_j(ib)
      k = ket_i(ik)
      l = ket_j(ik)
      wd = max(dsh(j, k), dsh(j, l), dsh(i, k), dsh(i, l))
      if (bra_w(ib)*ket_q(ik)*wd < cut) return

      do d = 1, 3
         ra(d) = sh_r(d, i)
         ab(d) = ra(d) - sh_r(d, j)
         cd(d) = sh_r(d, k) - sh_r(d, l)
         u(d) = 0.5_dp*ab(d)
      end do
      size = sqrt(u(1)*u(1) + u(2)*u(2) + u(3)*u(3))
      do a = 1, NA
         call comp(LA, a - 1, pwa(1, a), pwa(2, a), pwa(3, a))
      end do
      do b = 1, NB
         call comp(LB, b - 1, pwb(1, b), pwb(2, b), pwb(3, b))
      end do
      do c = 1, NC
         call comp(LC, c - 1, pwc(1, c), pwc(2, c), pwc(3, c))
      end do
      do dd = 1, NDC
         call comp(LD, ch*NDC + dd - 1, pwd(1, dd), pwd(2, dd), pwd(3, dd))
      end do
      do dd = 1, NDC
         do c = 1, NC
            do b = 1, NB
               do a = 1, NA
                  do x = 1, 3
                     v(x, a, b, c, dd) = 0.0_dp
                  end do
               end do
            end do
         end do
      end do

      do kp = pp_off((i - 1)*nbas + j) + 1, pp_off((i - 1)*nbas + j) + pp_n((i - 1)*nbas + j)
         zeta = pp_p(kp)
         ! The gauge factor over this distribution, for the primitive cut.
         s = size*(sqrt(pp_r(kp, 1)**2 + pp_r(kp, 2)**2 + pp_r(kp, 3)**2) + 4.0_dp/sqrt(zeta))
         do d = 1, 3
            pa(d) = pp_r(kp, d) - ra(d)
         end do
         do kq = pp_off((k - 1)*nbas + l) + 1, pp_off((k - 1)*nbas + l) + pp_n((k - 1)*nbas + l)
            eta = pp_p(kq)
            zpe = zeta + eta
            pref = TWO_PI_2_5/(zeta*eta*sqrt(zpe))*pp_c(kp)*pp_c(kq)
            if (abs(pref)*s*wd < 1.0e-3_dp*cut) cycle
            rho = zeta*eta/zpe
            tval = 0.0_dp
            do d = 1, 3
               pq(d) = pp_r(kp, d) - pp_r(kq, d)
               qc(d) = pp_r(kq, d) - sh_r(d, k)
               tval = tval + rho*pq(d)*pq(d)
            end do
            call rys_roots(tval, ru, rw)
            do rt = 1, NROOTS
               w0 = ru(rt)
               call axis_table(pa(1) - w0*eta/zpe*pq(1), qc(1) + w0*zeta/zpe*pq(1), &
                               0.5_dp/zeta*(1.0_dp - w0*eta/zpe), 0.5_dp/eta*(1.0_dp - w0*zeta/zpe), &
                               0.5_dp*w0/zpe, ab(1), cd(1), pref*rw(rt), tx)
               call axis_table(pa(2) - w0*eta/zpe*pq(2), qc(2) + w0*zeta/zpe*pq(2), &
                               0.5_dp/zeta*(1.0_dp - w0*eta/zpe), 0.5_dp/eta*(1.0_dp - w0*zeta/zpe), &
                               0.5_dp*w0/zpe, ab(2), cd(2), 1.0_dp, ty)
               call axis_table(pa(3) - w0*eta/zpe*pq(3), qc(3) + w0*zeta/zpe*pq(3), &
                               0.5_dp/zeta*(1.0_dp - w0*eta/zpe), 0.5_dp/eta*(1.0_dp - w0*zeta/zpe), &
                               0.5_dp*w0/zpe, ab(3), cd(3), 1.0_dp, tz)
               do dd = 1, NDC
                  do c = 1, NC
                     do b = 1, NB
                        do a = 1, NA
                           px = tx(pwa(1, a), pwb(1, b), pwc(1, c), pwd(1, dd))
                           py = ty(pwa(2, a), pwb(2, b), pwc(2, c), pwd(2, dd))
                           pz = tz(pwa(3, a), pwb(3, b), pwc(3, c), pwd(3, dd))
                           ! The same with the coordinate multiplied in: x = (x - A) + A.
                           rx = tx(pwa(1, a) + 1, pwb(1, b), pwc(1, c), pwd(1, dd)) + ra(1)*px
                           ry = ty(pwa(2, a) + 1, pwb(2, b), pwc(2, c), pwd(2, dd)) + ra(2)*py
                           rz = tz(pwa(3, a) + 1, pwb(3, b), pwc(3, c), pwd(3, dd)) + ra(3)*pz
                           v(1, a, b, c, dd) = v(1, a, b, c, dd) + px*(u(2)*py*rz - u(3)*ry*pz)
                           v(2, a, b, c, dd) = v(2, a, b, c, dd) + py*(u(3)*rx*pz - u(1)*px*rz)
                           v(3, a, b, c, dd) = v(3, a, b, c, dd) + pz*(u(1)*px*ry - u(2)*rx*py)
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end do

      do x = 1, 3
         do dd = 1, NDC
            do a = 1, NA
               k_il(x, a, dd) = 0.0_dp
            end do
            do b = 1, NB
               k_jl(x, b, dd) = 0.0_dp
            end do
         end do
         do c = 1, NC
            do a = 1, NA
               k_ik(x, a, c) = 0.0_dp
            end do
            do b = 1, NB
               k_jk(x, b, c) = 0.0_dp
            end do
         end do
      end do
      ma = sh_ao(i) - 1
      mb = sh_ao(j) - 1
      mc = sh_ao(k) - 1
      md = sh_ao(l) - 1 + ch*NDC
      do dd = 1, NDC
         do c = 1, NC
            do b = 1, NB
               djk = dmat(mb + b, mc + c)
               djl = dmat(mb + b, md + dd)
               do a = 1, NA
                  dik = dmat(ma + a, mc + c)
                  dil = dmat(ma + a, md + dd)
                  do x = 1, 3
                     s = v(x, a, b, c, dd)
                     k_il(x, a, dd) = k_il(x, a, dd) + s*djk
                     k_ik(x, a, c) = k_ik(x, a, c) + s*djl
                     k_jl(x, b, dd) = k_jl(x, b, dd) - s*dik
                     k_jk(x, b, c) = k_jk(x, b, c) - s*dil
                  end do
               end do
            end do
         end do
      end do
      do x = 1, 3
         do dd = 1, NDC
            do a = 1, NA
               !$acc atomic update
               kmat(ma + a, md + dd, x) = kmat(ma + a, md + dd, x) + k_il(x, a, dd)
            end do
            do b = 1, NB
               !$acc atomic update
               kmat(mb + b, md + dd, x) = kmat(mb + b, md + dd, x) + k_jl(x, b, dd)
            end do
         end do
         if (k == l) cycle
         do c = 1, NC
            do a = 1, NA
               !$acc atomic update
               kmat(ma + a, mc + c, x) = kmat(ma + a, mc + c, x) + k_ik(x, a, c)
            end do
            do b = 1, NB
               !$acc atomic update
               kmat(mb + b, mc + c, x) = kmat(mb + b, mc + c, x) + k_jk(x, b, c)
            end do
         end do
      end do
   end subroutine giao_k_item
