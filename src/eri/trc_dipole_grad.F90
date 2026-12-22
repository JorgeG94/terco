#include "inc/trc_dc_index.inc"
module trc_dipole_grad
   !!
   !! Nuclear derivatives of the dipole integrals, contracted with several densities at once:
   !!
   !!     out(x, k, m, A) = sum_uv P^m_uv d<u| (r - O)_k |v>/dA_x,   k, x = 1..3
   !!
   !! the basis-function part of a dipole gradient (the operator's origin O stays fixed). An infrared
   !! intensity needs it for the density, a Raman activity for the three field-perturbed densities too.
   !!
   !! The item is a shell pair: one launch over the pair list whatever the number of densities. The
   !! 9 derivative blocks and the overlap block are summed over primitives in the item's scratch and
   !! contracted there, so no derivative matrix is formed. The ket's derivative needs no integrals:
   !! moving both centres and not O shifts <u|r_k|v> by delta_kx <u|v>.
   !!
   !! The accumulator has NLANE copies, as the one-electron gradient kernels do, and every write is
   !! atomic: pairs that share a lane and an atom run at the same time.
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_constants, only: PI
   use trc_tables, only: LMAX
   implicit none
   private

   public :: trc_dipole_gradient

   integer, parameter :: NLANE = 16
   !! Copies of the accumulator (72 nd natm NLANE bytes).
   integer, parameter :: NCART_MAX = (LMAX + 1)*(LMAX + 2)/2
   integer, parameter :: NCOMP = 10
   !! The overlap (1) and the derivative blocks 1 + x + 3 (k - 1).

contains

   subroutine trc_dipole_gradient(b, p, orig, nd, dmats, grad)
      !! grad(x, k, m, A) = Tr(P^m d r_k/dA_x) for the `nd` symmetric densities `dmats`, about
      !! `orig`. `b`, `p` and `dmats` are device-resident; `grad` is a host array, overwritten.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(in) :: orig(3)
      integer, intent(in) :: nd
      real(dp), intent(in) :: dmats(b%nao, b%nao, nd)
      real(dp), intent(out) :: grad(3, 3, nd, b%natm)
      real(dp), allocatable :: lanes(:, :, :, :, :)
      integer :: k

      allocate (lanes(3, 3, nd, b%natm, NLANE))
      lanes = 0.0_dp
      !$acc enter data copyin(lanes)
      call dipole_grad_launch(b%nshell, b%nao, b%natm, b%maxnp, b%sh_l, b%sh_np, b%sh_ao, b%sh_at, b%sh_e, &
                              b%sh_c, b%sh_r, p%npair, p%p_i, p%p_j, orig, nd, dmats, lanes)
      !$acc update self(lanes)
      !$acc exit data delete(lanes)
      grad = 0.0_dp
      do k = 1, NLANE
         grad = grad + lanes(:, :, :, :, k)
      end do
      deallocate (lanes)
   end subroutine trc_dipole_gradient

   subroutine dipole_grad_launch(nshell, nao, natm, maxnp, sh_l, sh_np, sh_ao, sh_at, sh_e, sh_c, sh_r, &
                                 npair, p_i, p_j, orig, nd, dmats, lanes)
      integer, intent(in) :: nshell, nao, natm, maxnp, npair, nd
      integer, intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell), sh_at(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      integer, intent(in) :: p_i(npair), p_j(npair)
      real(dp), intent(in) :: orig(3)
      real(dp), intent(in) :: dmats(nao, nao, nd)
      real(dp), intent(inout) :: lanes(3, 3, nd, natm, NLANE)
      integer :: ij
      real(dp) :: ox, oy, oz
      ! Scalars: a small host array read in the kernel would need a mapping of its own.
      ox = orig(1)
      oy = orig(2)
      oz = orig(3)
      do concurrent(ij=1:npair)
         call dipole_grad_item(TRC_DC_INDEX(ij), nshell, nao, natm, maxnp, sh_l, sh_np, sh_ao, sh_at, sh_e, sh_c, &
                               sh_r, npair, p_i, p_j, ox, oy, oz, nd, dmats, lanes)
      end do
   end subroutine dipole_grad_launch

   pure subroutine dipole_grad_item(ij, nshell, nao, natm, maxnp, sh_l, sh_np, sh_ao, sh_at, sh_e, sh_c, &
                                    sh_r, npair, p_i, p_j, ox, oy, oz, nd, dmats, lanes)
      !$acc routine seq
      integer, intent(in) :: ij
      integer, intent(in) :: nshell, nao, natm, maxnp, npair, nd
      integer, intent(in) :: sh_l(nshell), sh_np(nshell), sh_ao(nshell), sh_at(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell)
      integer, intent(in) :: p_i(npair), p_j(npair)
      real(dp), intent(in) :: ox, oy, oz
      real(dp), intent(in) :: dmats(nao, nao, nd)
      real(dp), intent(inout) :: lanes(3, 3, nd, natm, NLANE)
      integer :: ish, jsh, la, lb, na, nb, ia, ib, ip, jp, m, k, x, lane, ata, atb, c, slot, ka, kb, kc
      integer :: pa(3, NCART_MAX), pb(3, NCART_MAX)
      real(dp) :: ints(NCOMP, NCART_MAX, NCART_MAX)
      real(dp) :: f(4, 0:LMAX, 0:LMAX, 3)
      !! Per axis, over the bra and ket powers: 1 the overlap, 2 its derivative on the bra centre,
      !! 3 the moment about the origin, 4 the moment's derivative.
      real(dp) :: ra(3), rb(3), o(3)
      real(dp) :: cc, wt, dab, ga, gb
      real(dp) :: acc(NCOMP)

      ish = p_i(ij)
      jsh = p_j(ij)
      la = sh_l(ish)
      lb = sh_l(jsh)
      na = (la + 1)*(la + 2)/2
      nb = (lb + 1)*(lb + 2)/2
      do c = 1, 3
         ra(c) = sh_r(c, ish)
         rb(c) = sh_r(c, jsh)
      end do
      o(1) = ox
      o(2) = oy
      o(3) = oz
      do ia = 1, na
         call dipole_grad_powers(la, ia - 1, pa(1, ia), pa(2, ia), pa(3, ia))
      end do
      do ib = 1, nb
         call dipole_grad_powers(lb, ib - 1, pb(1, ib), pb(2, ib), pb(3, ib))
      end do
      do ib = 1, nb
         do ia = 1, na
            do c = 1, NCOMP
               ints(c, ia, ib) = 0.0_dp
            end do
         end do
      end do

      do jp = 1, sh_np(jsh)
         do ip = 1, sh_np(ish)
            cc = sh_c(ip, ish)*sh_c(jp, jsh)
            do c = 1, 3
               call dipole_grad_axis(la, lb, sh_e(ip, ish), sh_e(jp, jsh), ra(c), rb(c), o(c), f(:, :, :, c))
            end do
            do ib = 1, nb
               do ia = 1, na
                  ints(1, ia, ib) = ints(1, ia, ib) + cc*f(1, pa(1, ia), pb(1, ib), 1) &
                                   *f(1, pa(2, ia), pb(2, ib), 2)*f(1, pa(3, ia), pb(3, ib), 3)
                  do k = 1, 3
                     do x = 1, 3
                        slot = 1 + x + 3*(k - 1)
                        ka = 1 + merge(1, 0, x == 1) + merge(2, 0, k == 1)
                        kb = 1 + merge(1, 0, x == 2) + merge(2, 0, k == 2)
                        kc = 1 + merge(1, 0, x == 3) + merge(2, 0, k == 3)
                        ints(slot, ia, ib) = ints(slot, ia, ib) + cc*f(ka, pa(1, ia), pb(1, ib), 1) &
                                            *f(kb, pa(2, ia), pb(2, ib), 2)*f(kc, pa(3, ia), pb(3, ib), 3)
                     end do
                  end do
               end do
            end do
         end do
      end do

      ! The pair list holds each unordered pair once: an off-diagonal block counts twice.
      wt = merge(1.0_dp, 2.0_dp, ish == jsh)
      lane = mod(ij - 1, NLANE) + 1
      ata = sh_at(ish)
      atb = sh_at(jsh)
      do m = 1, nd
         do c = 1, NCOMP
            acc(c) = 0.0_dp
         end do
         do ib = 1, nb
            do ia = 1, na
               dab = wt*dmats(sh_ao(ish) + ia - 1, sh_ao(jsh) + ib - 1, m)
               do c = 1, NCOMP
                  acc(c) = acc(c) + dab*ints(c, ia, ib)
               end do
            end do
         end do
         do k = 1, 3
            do x = 1, 3
               ga = acc(1 + x + 3*(k - 1))
               gb = merge(acc(1), 0.0_dp, x == k) - ga
               !$acc atomic update
               lanes(x, k, m, ata, lane) = lanes(x, k, m, ata, lane) + ga
               !$acc atomic update
               lanes(x, k, m, atb, lane) = lanes(x, k, m, atb, lane) + gb
            end do
         end do
      end do
   end subroutine dipole_grad_item

   pure subroutine dipole_grad_axis(la, lb, ea, eb, ax, bx, ox, f)
      !! One axis of one primitive pair: overlap, moment and their bra derivatives for every pair of
      !! powers up to (la, lb), from the Obara-Saika overlap table raised by two on the bra.
      !$acc routine seq
      integer, intent(in) :: la, lb
      real(dp), intent(in) :: ea, eb, ax, bx, ox
      real(dp), intent(out) :: f(4, 0:LMAX, 0:LMAX)
      real(dp) :: s(0:LMAX + 2, 0:LMAX)
      real(dp) :: zeta, oo2z, pax, pbx, t, dn, mup, mdn
      integer :: i, j

      zeta = ea + eb
      oo2z = 0.5_dp/zeta
      pax = eb*(bx - ax)/zeta
      pbx = ea*(ax - bx)/zeta
      s(0, 0) = sqrt(PI/zeta)*exp(-ea*eb/zeta*(ax - bx)**2)
      do i = 0, la + 1
         t = pax*s(i, 0)
         if (i > 0) t = t + real(i, dp)*oo2z*s(i - 1, 0)
         s(i + 1, 0) = t
      end do
      do j = 0, lb - 1
         do i = 0, la + 2
            t = pbx*s(i, j)
            if (i > 0) t = t + real(i, dp)*oo2z*s(i - 1, j)
            if (j > 0) t = t + real(j, dp)*oo2z*s(i, j - 1)
            s(i, j + 1) = t
         end do
      end do
      do j = 0, lb
         do i = 0, la
            dn = 0.0_dp
            mdn = 0.0_dp
            if (i > 0) then
               dn = s(i - 1, j)
               mdn = s(i, j) + (ax - ox)*s(i - 1, j)
            end if
            mup = s(i + 2, j) + (ax - ox)*s(i + 1, j)
            f(1, i, j) = s(i, j)
            f(2, i, j) = 2.0_dp*ea*s(i + 1, j) - real(i, dp)*dn
            f(3, i, j) = s(i + 1, j) + (ax - ox)*s(i, j)
            f(4, i, j) = 2.0_dp*ea*mup - real(i, dp)*mdn
         end do
      end do
   end subroutine dipole_grad_axis

   pure subroutine dipole_grad_powers(l, ic, px, py, pz)
      !! Cartesian powers of component `ic` (from 0) in this build's order; a copy of the generated
      !! body because a device routine is not inlined across modules (trc_cart_comp.inc's header).
      !$acc routine seq
      integer, intent(in) :: l, ic
      integer, intent(out) :: px, py, pz
#include "trc_cart_comp.inc"
   end subroutine dipole_grad_powers

end module trc_dipole_grad
