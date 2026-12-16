!
! Angular factors for the effective-core-potential integrals, ported from
! libfint's cint_ecp_ang.f90 (Apache-2.0; PySCF's nr_ecp.c). Each ECP term is
! a radial quadrature times an angular factor set by the shells' l and the
! direction to the ECP centre. No factor depends on an exponent, so type-2
! factors are computed once per (shell pair, channel).
!
! ECP_ANG_C2S (from scripts/gen_ecp_tables.py, the gen_sph.py closed form,
! checked against pyscf to 1e-13 for l<=4) is applied forward and back for
! l>=2, as libfint does. l=0,1 use PySCF's closed constants instead.
!
! Fixed-size scratch only: these run inside `do concurrent` item routines,
! where automatic-size locals are not allowed (gpu-pitfalls.md). Buffers are
! sized to the module ceilings, so one routine set serves both the energy (f)
! and the gradient's raised bra (g).
!
module trc_ecp_angular
   use pic_types, only: dp
   use trc_ecp_quadrature, only: ECP_LMAX, ecp_quadrature_factorial2, ecp_quadrature_binom
   use trc_ecp_tables, only: ECP_ANG_LMAX, ECP_ANG_NCART_MAX, ECP_ANG_NSPH_MAX, ECP_ANG_C2S
   implicit none
   private

   public :: ECP_ORB_LMAX, ECP_BRA_LMAX
   public :: CART_POW_Y, CART_POW_Z
   public :: ecp_cache_3dfac, ecp_type2_facs_ang, ecp_type1_rad_ang
   public :: ecp_int_unit_xyz, ecp_ang_nuc_in_cart

   integer, parameter :: ECP_ORB_LMAX = 3
   !! Highest ORBITAL shell angular momentum the ECP path supports (f), for the
   !! energy and the gradient alike; checked by the driver. g and above are
   !! not validated.

   integer, parameter :: ECP_BRA_LMAX = ECP_ORB_LMAX + 1
   !! Highest angular momentum of a BRA the kernels are built for: the
   !! gradient's raised derivative shell, g for an f function. Only the
   !! gradient reaches it. With a projected channel of l it needs the angular
   !! tables up to ECP_BRA_LMAX + l <= ECP_ANG_LMAX, so l <= 4 (the driver
   !! refuses an h projector with an f basis).

   ! Cartesian (ly, lz) powers, lexicographic order, indexed from zero
   ! REGARDLESS of l: the first ncart(l) entries of this SAME array are
   ! shell l's own ordering, for every l = 0..8 -- a property of how the
   ! lexicographic enumeration nests, verified against cartorder.py's
   ! construction, not a coincidence of transcription. Sized to l=8
   ! (ECP_ANG_LMAX), the largest total angular momentum this module forms
   ! (li+lc or li+lj).
   integer, parameter :: CART_POW_Y(0:ECP_ANG_NCART_MAX - 1) = [ &
      0, 1, 0, 2, 1, 0, 3, 2, 1, 0, 4, 3, 2, 1, 0, 5, 4, 3, 2, 1, &
      0, 6, 5, 4, 3, 2, 1, 0, 7, 6, 5, 4, 3, 2, 1, 0, 8, 7, 6, 5, &
      4, 3, 2, 1, 0]
   integer, parameter :: CART_POW_Z(0:ECP_ANG_NCART_MAX - 1) = [ &
      0, 0, 1, 0, 1, 2, 0, 1, 2, 3, 0, 1, 2, 3, 4, 0, 1, 2, 3, 4, &
      5, 0, 1, 2, 3, 4, 5, 6, 0, 1, 2, 3, 4, 5, 6, 7, 0, 1, 2, 3, &
      4, 5, 6, 7, 8]

   integer, parameter :: OFFSET_CART(0:ECP_ANG_LMAX + 1) = [0, 1, 4, 10, 20, 35, 56, 84, 120, 165]
   !! Cumulative Cartesian counts, OFFSET_CART(l) = sum_{j<l} ncart(j).
   integer, parameter :: CART_CUM = 165
   !! Total Cartesian components through l=8: OFFSET_CART(9).

contains

   pure function cart_len(l) result(n)
      !$acc routine seq
      integer, intent(in) :: l
      integer :: n
      n = (l + 1)*(l + 2)/2
   end function cart_len

   pure subroutine unit_direction(r, unitr)
      !! Unit vector from a displacement, zero if there is none. Negated,
      !! as PySCF's C has it: the angular factors are built about the
      !! vector FROM the shell centre TOWARDS the ECP.
      !$acc routine seq
      real(dp), intent(in) :: r(3)
      real(dp), intent(out) :: unitr(3)
      real(dp) :: r2, norm
      r2 = r(1)*r(1) + r(2)*r(2) + r(3)*r(3)
      if (r(1) == 0.0_dp .and. r(2) == 0.0_dp .and. r(3) == 0.0_dp) then
         unitr = 0.0_dp
      else
         norm = -1.0_dp/sqrt(r2)
         unitr = r*norm
      end if
   end subroutine unit_direction

   pure subroutine ecp_ang_nuc_in_cart(omega, l, r)
      !! omega(0:cart_len(l)-1): PySCF's ECPang_nuc_in_cart, l=0,1 by
      !! closed constant, l>=2 by the c2s/s2c round trip through
      !! ECP_ANG_C2S -- see this module's own header.
      !$acc routine seq
      integer, intent(in) :: l
      real(dp), intent(in) :: r(3)
      real(dp), intent(out) :: omega(0:ECP_ANG_NCART_MAX - 1)

      real(dp) :: xx(0:ECP_ANG_LMAX), yy(0:ECP_ANG_LMAX), zz(0:ECP_ANG_LMAX)
      real(dp) :: asph(0:ECP_ANG_NSPH_MAX - 1)
      integer :: i, j, k, n, nf, nd, m, f

      select case (l)
      case (0)
         omega(0) = 0.07957747154594767_dp
      case (1)
         omega(0) = r(1)*0.2387324146378430_dp
         omega(1) = r(2)*0.2387324146378430_dp
         omega(2) = r(3)*0.2387324146378430_dp
      case default
         xx(0) = 1.0_dp
         yy(0) = 1.0_dp
         zz(0) = 1.0_dp
         do i = 1, l
            xx(i) = xx(i - 1)*r(1)
            yy(i) = yy(i - 1)*r(2)
            zz(i) = zz(i - 1)*r(3)
         end do
         nf = cart_len(l)
         nd = 2*l + 1
         n = 0
         do i = l, 0, -1
            do j = l - i, 0, -1
               k = l - i - j
               omega(n) = xx(i)*yy(j)*zz(k)
               n = n + 1
            end do
         end do
         ! Forward: asph(m) = sum_f ECP_ANG_C2S(f,m,l) * omega(f).
         do m = 0, nd - 1
            asph(m) = 0.0_dp
            do f = 0, nf - 1
               asph(m) = asph(m) + ECP_ANG_C2S(f + 1, m + 1, l)*omega(f)
            end do
         end do
         ! Backward: omega(f) := sum_m ECP_ANG_C2S(f,m,l) * asph(m).
         do f = 0, nf - 1
            omega(f) = 0.0_dp
            do m = 0, nd - 1
               omega(f) = omega(f) + ECP_ANG_C2S(f + 1, m + 1, l)*asph(m)
            end do
         end do
      end select
   end subroutine ecp_ang_nuc_in_cart

   pure real(dp) function ecp_int_unit_xyz(i, j, k) result(v)
      !! Integral of x^i y^j z^k over the unit sphere, divided by 4 pi.
      !! Zero unless every exponent is even.
      !$acc routine seq
      integer, intent(in) :: i, j, k
      if (mod(i, 2) /= 0 .or. mod(j, 2) /= 0 .or. mod(k, 2) /= 0) then
         v = 0.0_dp
      else
         v = ecp_quadrature_factorial2(i - 1)*ecp_quadrature_factorial2(j - 1)*ecp_quadrature_factorial2(k - 1) &
             /ecp_quadrature_factorial2(i + j + k + 1)
      end if
   end function ecp_int_unit_xyz

   pure subroutine ecp_cache_3dfac(facs, l, r)
      !! Binomial-expansion factors for shifting a Cartesian shell of
      !! angular momentum `l` (<= ECP_BRA_LMAX) to a new centre: three
      !! (l+1)x(l+1) blocks (x, y, z), fac(i,j) = binom(i,j) r^(i-j).
      !$acc routine seq
      integer, intent(in) :: l
      real(dp), intent(in) :: r(3)
      real(dp), intent(out) :: facs(0:3*(l + 1)*(l + 1) - 1)

      real(dp) :: xx(0:ECP_BRA_LMAX), yy(0:ECP_BRA_LMAX), zz(0:ECP_BRA_LMAX)
      real(dp) :: bfac
      integer :: l1, i, j, off, ox, oy, oz

      l1 = l + 1
      ox = 0
      oy = l1*l1
      oz = 2*l1*l1

      xx(0) = 1.0_dp
      yy(0) = 1.0_dp
      zz(0) = 1.0_dp
      do i = 1, l
         xx(i) = xx(i - 1)*r(1)
         yy(i) = yy(i - 1)*r(2)
         zz(i) = zz(i - 1)*r(3)
      end do

      facs(0:3*l1*l1 - 1) = 0.0_dp
      do i = 0, l
         do j = 0, i
            bfac = ecp_quadrature_binom(i, j)
            off = i*l1 + j
            facs(ox + off) = bfac*xx(i - j)
            facs(oy + off) = bfac*yy(i - j)
            facs(oz + off) = bfac*zz(i - j)
         end do
      end do
   end subroutine ecp_cache_3dfac

   pure subroutine ecp_type2_facs_ang(facs, li, lc, ri)
      !! Angular factors for the type-2 term: `facs` shaped (li+1, nfi, dlc,
      !! dlambda), dlc=2lc+1, dlambda=li+lc+1.
      !!
      !! Dispatches on `lc` to the ecp_type2_facs_ang_lc0..lc5 copies below.
      !! With `lc` a runtime argument driving the strides, the GPU build
      !! (nvfortran 26.5/26.9, cc70) silently gives wrong values for some
      !! entries, at any optimisation level. Host and PARAMETER-`lc` copies are
      !! correct, so `lc` must be compile-time. No standalone reproducer yet.
      !!
      !! If ECP_LMAX grows, add an lc# copy and `case`: `case default` falls
      !! back to lc5, which is silently wrong for any unhandled lc.
      !$acc routine seq
      integer, intent(in) :: li, lc
      real(dp), intent(in) :: ri(3)
      real(dp), intent(out) :: facs(0:(li + 1)*((li + 1)*(li + 2)/2)*(2*lc + 1)*(li + lc + 1) - 1)

      select case (lc)
      case (0)
         call ecp_type2_facs_ang_lc0(facs, li, ri)
      case (1)
         call ecp_type2_facs_ang_lc1(facs, li, ri)
      case (2)
         call ecp_type2_facs_ang_lc2(facs, li, ri)
      case (3)
         call ecp_type2_facs_ang_lc3(facs, li, ri)
      case (4)
         call ecp_type2_facs_ang_lc4(facs, li, ri)
      case default
         call ecp_type2_facs_ang_lc5(facs, li, ri)
      end select
   end subroutine ecp_type2_facs_ang

   pure subroutine ecp_type2_facs_ang_lc0(facs, li, ri)
      !$acc routine seq
      integer, intent(in) :: li
      real(dp), intent(in) :: ri(3)
      real(dp), intent(out) :: facs(0:(li + 1)*((li + 1)*(li + 2)/2)*1*(li + 1) - 1)

      real(dp) :: unitr(3)
      real(dp) :: omega_nuc(0:CART_CUM - 1)
      real(dp) :: buf(0:(ECP_LMAX + 1)*(ECP_LMAX + 2)/2 - 1)
      real(dp) :: omega(0:(ECP_BRA_LMAX + ECP_LMAX + 1)*(2*ECP_LMAX + 1) - 1)
      real(dp) :: fac3d(0:3*(ECP_BRA_LMAX + 1)*(ECP_BRA_LMAX + 1) - 1)
      real(dp) :: omega_scratch(0:ECP_ANG_NCART_MAX - 1)
      integer :: li1, dlc, dlambda, dlclmb, nfi
      integer, parameter :: lc = 0
      integer :: i, j, k, m, n, lmb, mi, loc
      integer :: need_even, pu, pv, pw, pr, ps, pt
      integer :: po, pf, ox, oy, oz, nf3
      real(dp) :: acc, fac

      call unit_direction(ri, unitr)

      li1 = li + 1
      dlc = lc*2 + 1
      dlambda = li + lc + 1
      dlclmb = dlambda*dlc
      nfi = cart_len(li)

      do i = 0, li + lc
         call ecp_ang_nuc_in_cart(omega_scratch, i, unitr)
         do loc = 0, cart_len(i) - 1
            omega_nuc(OFFSET_CART(i) + loc) = omega_scratch(loc)
         end do
      end do
      do i = 0, OFFSET_CART(min(li + lc + 1, ECP_ANG_LMAX + 1)) - 1
         omega_nuc(i) = omega_nuc(i)*4.0_dp*acos(-1.0_dp)
      end do

      ox = 0
      oy = li1*li1
      oz = 2*li1*li1
      call ecp_cache_3dfac(fac3d, li, ri)

      ! One (i, j, k) block of omega at a time, then every function it enters:
      ! the whole (li + 1)**3 array was 50 KB of every thread's stack at f and
      ! would be 110 KB at g. The terms reach each element of facs in the same
      ! (i, j, k) order as before, so the numbers do not change.
      nf3 = li1*nfi*dlclmb
      facs(0:nf3 - 1) = 0.0_dp
      do i = 0, li
         do j = 0, li - i
            do k = 0, li - i - j
               need_even = mod(lc + i + j + k, 2)

               po = need_even*dlc
               do lmb = need_even, li + lc, 2
                  do m = 0, cart_len(lc) - 1
                     pv = CART_POW_Y(m)
                     pw = CART_POW_Z(m)
                     pu = lc - pv - pw
                     acc = 0.0_dp
                     do n = 0, cart_len(lmb) - 1
                        ps = CART_POW_Y(n)
                        pt = CART_POW_Z(n)
                        pr = lmb - ps - pt
                        acc = acc + omega_nuc(OFFSET_CART(lmb) + n) &
                              *ecp_int_unit_xyz(i + pu + pr, j + pv + ps, k + pw + pt)
                     end do
                     buf(m) = acc
                  end do
                  select case (lc)
                  case (0)
                     omega(po) = buf(0)*0.282094791773878143_dp
                  case (1)
                     omega(po) = buf(0)*0.488602511902919921_dp
                     omega(po + 1) = buf(1)*0.488602511902919921_dp
                     omega(po + 2) = buf(2)*0.488602511902919921_dp
                  case default
                     do m = 0, 2*lc
                        acc = 0.0_dp
                        do n = 0, cart_len(lc) - 1
                           acc = acc + ECP_ANG_C2S(n + 1, m + 1, lc)*buf(n)
                        end do
                        omega(po + m) = acc
                     end do
                  end select
                  po = po + dlc*2
               end do

               do mi = 0, nfi - 1
                  ps = CART_POW_Y(mi)
                  pt = CART_POW_Z(mi)
                  pr = li - ps - pt
                  if (i > pr .or. j > ps .or. k > pt) cycle
                  fac = fac3d(ox + pr*li1 + i)*fac3d(oy + ps*li1 + j)*fac3d(oz + pt*li1 + k)
                  pf = ((i + j + k)*nfi + mi)*dlclmb
                  do m = 0, dlc - 1
                     do n = need_even, dlambda - 1, 2
                        facs(pf + m*dlambda + n) = facs(pf + m*dlambda + n) &
                                                   + fac*omega(n*dlc + m)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine ecp_type2_facs_ang_lc0

   pure subroutine ecp_type2_facs_ang_lc1(facs, li, ri)
      !$acc routine seq
      integer, intent(in) :: li
      real(dp), intent(in) :: ri(3)
      real(dp), intent(out) :: facs(0:(li + 1)*((li + 1)*(li + 2)/2)*3*(li + 2) - 1)

      real(dp) :: unitr(3)
      real(dp) :: omega_nuc(0:CART_CUM - 1)
      real(dp) :: buf(0:(ECP_LMAX + 1)*(ECP_LMAX + 2)/2 - 1)
      real(dp) :: omega(0:(ECP_BRA_LMAX + ECP_LMAX + 1)*(2*ECP_LMAX + 1) - 1)
      real(dp) :: fac3d(0:3*(ECP_BRA_LMAX + 1)*(ECP_BRA_LMAX + 1) - 1)
      real(dp) :: omega_scratch(0:ECP_ANG_NCART_MAX - 1)
      integer :: li1, dlc, dlambda, dlclmb, nfi
      integer, parameter :: lc = 1
      integer :: i, j, k, m, n, lmb, mi, loc
      integer :: need_even, pu, pv, pw, pr, ps, pt
      integer :: po, pf, ox, oy, oz, nf3
      real(dp) :: acc, fac

      call unit_direction(ri, unitr)

      li1 = li + 1
      dlc = lc*2 + 1
      dlambda = li + lc + 1
      dlclmb = dlambda*dlc
      nfi = cart_len(li)

      do i = 0, li + lc
         call ecp_ang_nuc_in_cart(omega_scratch, i, unitr)
         do loc = 0, cart_len(i) - 1
            omega_nuc(OFFSET_CART(i) + loc) = omega_scratch(loc)
         end do
      end do
      do i = 0, OFFSET_CART(min(li + lc + 1, ECP_ANG_LMAX + 1)) - 1
         omega_nuc(i) = omega_nuc(i)*4.0_dp*acos(-1.0_dp)
      end do

      ox = 0
      oy = li1*li1
      oz = 2*li1*li1
      call ecp_cache_3dfac(fac3d, li, ri)

      ! One (i, j, k) block of omega at a time, then every function it enters:
      ! the whole (li + 1)**3 array was 50 KB of every thread's stack at f and
      ! would be 110 KB at g. The terms reach each element of facs in the same
      ! (i, j, k) order as before, so the numbers do not change.
      nf3 = li1*nfi*dlclmb
      facs(0:nf3 - 1) = 0.0_dp
      do i = 0, li
         do j = 0, li - i
            do k = 0, li - i - j
               need_even = mod(lc + i + j + k, 2)

               po = need_even*dlc
               do lmb = need_even, li + lc, 2
                  do m = 0, cart_len(lc) - 1
                     pv = CART_POW_Y(m)
                     pw = CART_POW_Z(m)
                     pu = lc - pv - pw
                     acc = 0.0_dp
                     do n = 0, cart_len(lmb) - 1
                        ps = CART_POW_Y(n)
                        pt = CART_POW_Z(n)
                        pr = lmb - ps - pt
                        acc = acc + omega_nuc(OFFSET_CART(lmb) + n) &
                              *ecp_int_unit_xyz(i + pu + pr, j + pv + ps, k + pw + pt)
                     end do
                     buf(m) = acc
                  end do
                  select case (lc)
                  case (0)
                     omega(po) = buf(0)*0.282094791773878143_dp
                  case (1)
                     omega(po) = buf(0)*0.488602511902919921_dp
                     omega(po + 1) = buf(1)*0.488602511902919921_dp
                     omega(po + 2) = buf(2)*0.488602511902919921_dp
                  case default
                     do m = 0, 2*lc
                        acc = 0.0_dp
                        do n = 0, cart_len(lc) - 1
                           acc = acc + ECP_ANG_C2S(n + 1, m + 1, lc)*buf(n)
                        end do
                        omega(po + m) = acc
                     end do
                  end select
                  po = po + dlc*2
               end do

               do mi = 0, nfi - 1
                  ps = CART_POW_Y(mi)
                  pt = CART_POW_Z(mi)
                  pr = li - ps - pt
                  if (i > pr .or. j > ps .or. k > pt) cycle
                  fac = fac3d(ox + pr*li1 + i)*fac3d(oy + ps*li1 + j)*fac3d(oz + pt*li1 + k)
                  pf = ((i + j + k)*nfi + mi)*dlclmb
                  do m = 0, dlc - 1
                     do n = need_even, dlambda - 1, 2
                        facs(pf + m*dlambda + n) = facs(pf + m*dlambda + n) &
                                                   + fac*omega(n*dlc + m)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine ecp_type2_facs_ang_lc1

   pure subroutine ecp_type2_facs_ang_lc2(facs, li, ri)
      !$acc routine seq
      integer, intent(in) :: li
      real(dp), intent(in) :: ri(3)
      real(dp), intent(out) :: facs(0:(li + 1)*((li + 1)*(li + 2)/2)*5*(li + 3) - 1)

      real(dp) :: unitr(3)
      real(dp) :: omega_nuc(0:CART_CUM - 1)
      real(dp) :: buf(0:(ECP_LMAX + 1)*(ECP_LMAX + 2)/2 - 1)
      real(dp) :: omega(0:(ECP_BRA_LMAX + ECP_LMAX + 1)*(2*ECP_LMAX + 1) - 1)
      real(dp) :: fac3d(0:3*(ECP_BRA_LMAX + 1)*(ECP_BRA_LMAX + 1) - 1)
      real(dp) :: omega_scratch(0:ECP_ANG_NCART_MAX - 1)
      integer :: li1, dlc, dlambda, dlclmb, nfi
      integer, parameter :: lc = 2
      integer :: i, j, k, m, n, lmb, mi, loc
      integer :: need_even, pu, pv, pw, pr, ps, pt
      integer :: po, pf, ox, oy, oz, nf3
      real(dp) :: acc, fac

      call unit_direction(ri, unitr)

      li1 = li + 1
      dlc = lc*2 + 1
      dlambda = li + lc + 1
      dlclmb = dlambda*dlc
      nfi = cart_len(li)

      do i = 0, li + lc
         call ecp_ang_nuc_in_cart(omega_scratch, i, unitr)
         do loc = 0, cart_len(i) - 1
            omega_nuc(OFFSET_CART(i) + loc) = omega_scratch(loc)
         end do
      end do
      do i = 0, OFFSET_CART(min(li + lc + 1, ECP_ANG_LMAX + 1)) - 1
         omega_nuc(i) = omega_nuc(i)*4.0_dp*acos(-1.0_dp)
      end do

      ox = 0
      oy = li1*li1
      oz = 2*li1*li1
      call ecp_cache_3dfac(fac3d, li, ri)

      ! One (i, j, k) block of omega at a time, then every function it enters:
      ! the whole (li + 1)**3 array was 50 KB of every thread's stack at f and
      ! would be 110 KB at g. The terms reach each element of facs in the same
      ! (i, j, k) order as before, so the numbers do not change.
      nf3 = li1*nfi*dlclmb
      facs(0:nf3 - 1) = 0.0_dp
      do i = 0, li
         do j = 0, li - i
            do k = 0, li - i - j
               need_even = mod(lc + i + j + k, 2)

               po = need_even*dlc
               do lmb = need_even, li + lc, 2
                  do m = 0, cart_len(lc) - 1
                     pv = CART_POW_Y(m)
                     pw = CART_POW_Z(m)
                     pu = lc - pv - pw
                     acc = 0.0_dp
                     do n = 0, cart_len(lmb) - 1
                        ps = CART_POW_Y(n)
                        pt = CART_POW_Z(n)
                        pr = lmb - ps - pt
                        acc = acc + omega_nuc(OFFSET_CART(lmb) + n) &
                              *ecp_int_unit_xyz(i + pu + pr, j + pv + ps, k + pw + pt)
                     end do
                     buf(m) = acc
                  end do
                  select case (lc)
                  case (0)
                     omega(po) = buf(0)*0.282094791773878143_dp
                  case (1)
                     omega(po) = buf(0)*0.488602511902919921_dp
                     omega(po + 1) = buf(1)*0.488602511902919921_dp
                     omega(po + 2) = buf(2)*0.488602511902919921_dp
                  case default
                     do m = 0, 2*lc
                        acc = 0.0_dp
                        do n = 0, cart_len(lc) - 1
                           acc = acc + ECP_ANG_C2S(n + 1, m + 1, lc)*buf(n)
                        end do
                        omega(po + m) = acc
                     end do
                  end select
                  po = po + dlc*2
               end do

               do mi = 0, nfi - 1
                  ps = CART_POW_Y(mi)
                  pt = CART_POW_Z(mi)
                  pr = li - ps - pt
                  if (i > pr .or. j > ps .or. k > pt) cycle
                  fac = fac3d(ox + pr*li1 + i)*fac3d(oy + ps*li1 + j)*fac3d(oz + pt*li1 + k)
                  pf = ((i + j + k)*nfi + mi)*dlclmb
                  do m = 0, dlc - 1
                     do n = need_even, dlambda - 1, 2
                        facs(pf + m*dlambda + n) = facs(pf + m*dlambda + n) &
                                                   + fac*omega(n*dlc + m)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine ecp_type2_facs_ang_lc2

   pure subroutine ecp_type2_facs_ang_lc3(facs, li, ri)
      !$acc routine seq
      integer, intent(in) :: li
      real(dp), intent(in) :: ri(3)
      real(dp), intent(out) :: facs(0:(li + 1)*((li + 1)*(li + 2)/2)*7*(li + 4) - 1)

      real(dp) :: unitr(3)
      real(dp) :: omega_nuc(0:CART_CUM - 1)
      real(dp) :: buf(0:(ECP_LMAX + 1)*(ECP_LMAX + 2)/2 - 1)
      real(dp) :: omega(0:(ECP_BRA_LMAX + ECP_LMAX + 1)*(2*ECP_LMAX + 1) - 1)
      real(dp) :: fac3d(0:3*(ECP_BRA_LMAX + 1)*(ECP_BRA_LMAX + 1) - 1)
      real(dp) :: omega_scratch(0:ECP_ANG_NCART_MAX - 1)
      integer :: li1, dlc, dlambda, dlclmb, nfi
      integer, parameter :: lc = 3
      integer :: i, j, k, m, n, lmb, mi, loc
      integer :: need_even, pu, pv, pw, pr, ps, pt
      integer :: po, pf, ox, oy, oz, nf3
      real(dp) :: acc, fac

      call unit_direction(ri, unitr)

      li1 = li + 1
      dlc = lc*2 + 1
      dlambda = li + lc + 1
      dlclmb = dlambda*dlc
      nfi = cart_len(li)

      do i = 0, li + lc
         call ecp_ang_nuc_in_cart(omega_scratch, i, unitr)
         do loc = 0, cart_len(i) - 1
            omega_nuc(OFFSET_CART(i) + loc) = omega_scratch(loc)
         end do
      end do
      do i = 0, OFFSET_CART(min(li + lc + 1, ECP_ANG_LMAX + 1)) - 1
         omega_nuc(i) = omega_nuc(i)*4.0_dp*acos(-1.0_dp)
      end do

      ox = 0
      oy = li1*li1
      oz = 2*li1*li1
      call ecp_cache_3dfac(fac3d, li, ri)

      ! One (i, j, k) block of omega at a time, then every function it enters:
      ! the whole (li + 1)**3 array was 50 KB of every thread's stack at f and
      ! would be 110 KB at g. The terms reach each element of facs in the same
      ! (i, j, k) order as before, so the numbers do not change.
      nf3 = li1*nfi*dlclmb
      facs(0:nf3 - 1) = 0.0_dp
      do i = 0, li
         do j = 0, li - i
            do k = 0, li - i - j
               need_even = mod(lc + i + j + k, 2)

               po = need_even*dlc
               do lmb = need_even, li + lc, 2
                  do m = 0, cart_len(lc) - 1
                     pv = CART_POW_Y(m)
                     pw = CART_POW_Z(m)
                     pu = lc - pv - pw
                     acc = 0.0_dp
                     do n = 0, cart_len(lmb) - 1
                        ps = CART_POW_Y(n)
                        pt = CART_POW_Z(n)
                        pr = lmb - ps - pt
                        acc = acc + omega_nuc(OFFSET_CART(lmb) + n) &
                              *ecp_int_unit_xyz(i + pu + pr, j + pv + ps, k + pw + pt)
                     end do
                     buf(m) = acc
                  end do
                  select case (lc)
                  case (0)
                     omega(po) = buf(0)*0.282094791773878143_dp
                  case (1)
                     omega(po) = buf(0)*0.488602511902919921_dp
                     omega(po + 1) = buf(1)*0.488602511902919921_dp
                     omega(po + 2) = buf(2)*0.488602511902919921_dp
                  case default
                     do m = 0, 2*lc
                        acc = 0.0_dp
                        do n = 0, cart_len(lc) - 1
                           acc = acc + ECP_ANG_C2S(n + 1, m + 1, lc)*buf(n)
                        end do
                        omega(po + m) = acc
                     end do
                  end select
                  po = po + dlc*2
               end do

               do mi = 0, nfi - 1
                  ps = CART_POW_Y(mi)
                  pt = CART_POW_Z(mi)
                  pr = li - ps - pt
                  if (i > pr .or. j > ps .or. k > pt) cycle
                  fac = fac3d(ox + pr*li1 + i)*fac3d(oy + ps*li1 + j)*fac3d(oz + pt*li1 + k)
                  pf = ((i + j + k)*nfi + mi)*dlclmb
                  do m = 0, dlc - 1
                     do n = need_even, dlambda - 1, 2
                        facs(pf + m*dlambda + n) = facs(pf + m*dlambda + n) &
                                                   + fac*omega(n*dlc + m)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine ecp_type2_facs_ang_lc3

   pure subroutine ecp_type2_facs_ang_lc4(facs, li, ri)
      !$acc routine seq
      integer, intent(in) :: li
      real(dp), intent(in) :: ri(3)
      real(dp), intent(out) :: facs(0:(li + 1)*((li + 1)*(li + 2)/2)*9*(li + 5) - 1)

      real(dp) :: unitr(3)
      real(dp) :: omega_nuc(0:CART_CUM - 1)
      real(dp) :: buf(0:(ECP_LMAX + 1)*(ECP_LMAX + 2)/2 - 1)
      real(dp) :: omega(0:(ECP_BRA_LMAX + ECP_LMAX + 1)*(2*ECP_LMAX + 1) - 1)
      real(dp) :: fac3d(0:3*(ECP_BRA_LMAX + 1)*(ECP_BRA_LMAX + 1) - 1)
      real(dp) :: omega_scratch(0:ECP_ANG_NCART_MAX - 1)
      integer :: li1, dlc, dlambda, dlclmb, nfi
      integer, parameter :: lc = 4
      integer :: i, j, k, m, n, lmb, mi, loc
      integer :: need_even, pu, pv, pw, pr, ps, pt
      integer :: po, pf, ox, oy, oz, nf3
      real(dp) :: acc, fac

      call unit_direction(ri, unitr)

      li1 = li + 1
      dlc = lc*2 + 1
      dlambda = li + lc + 1
      dlclmb = dlambda*dlc
      nfi = cart_len(li)

      do i = 0, li + lc
         call ecp_ang_nuc_in_cart(omega_scratch, i, unitr)
         do loc = 0, cart_len(i) - 1
            omega_nuc(OFFSET_CART(i) + loc) = omega_scratch(loc)
         end do
      end do
      do i = 0, OFFSET_CART(min(li + lc + 1, ECP_ANG_LMAX + 1)) - 1
         omega_nuc(i) = omega_nuc(i)*4.0_dp*acos(-1.0_dp)
      end do

      ox = 0
      oy = li1*li1
      oz = 2*li1*li1
      call ecp_cache_3dfac(fac3d, li, ri)

      ! One (i, j, k) block of omega at a time, then every function it enters:
      ! the whole (li + 1)**3 array was 50 KB of every thread's stack at f and
      ! would be 110 KB at g. The terms reach each element of facs in the same
      ! (i, j, k) order as before, so the numbers do not change.
      nf3 = li1*nfi*dlclmb
      facs(0:nf3 - 1) = 0.0_dp
      do i = 0, li
         do j = 0, li - i
            do k = 0, li - i - j
               need_even = mod(lc + i + j + k, 2)

               po = need_even*dlc
               do lmb = need_even, li + lc, 2
                  do m = 0, cart_len(lc) - 1
                     pv = CART_POW_Y(m)
                     pw = CART_POW_Z(m)
                     pu = lc - pv - pw
                     acc = 0.0_dp
                     do n = 0, cart_len(lmb) - 1
                        ps = CART_POW_Y(n)
                        pt = CART_POW_Z(n)
                        pr = lmb - ps - pt
                        acc = acc + omega_nuc(OFFSET_CART(lmb) + n) &
                              *ecp_int_unit_xyz(i + pu + pr, j + pv + ps, k + pw + pt)
                     end do
                     buf(m) = acc
                  end do
                  select case (lc)
                  case (0)
                     omega(po) = buf(0)*0.282094791773878143_dp
                  case (1)
                     omega(po) = buf(0)*0.488602511902919921_dp
                     omega(po + 1) = buf(1)*0.488602511902919921_dp
                     omega(po + 2) = buf(2)*0.488602511902919921_dp
                  case default
                     do m = 0, 2*lc
                        acc = 0.0_dp
                        do n = 0, cart_len(lc) - 1
                           acc = acc + ECP_ANG_C2S(n + 1, m + 1, lc)*buf(n)
                        end do
                        omega(po + m) = acc
                     end do
                  end select
                  po = po + dlc*2
               end do

               do mi = 0, nfi - 1
                  ps = CART_POW_Y(mi)
                  pt = CART_POW_Z(mi)
                  pr = li - ps - pt
                  if (i > pr .or. j > ps .or. k > pt) cycle
                  fac = fac3d(ox + pr*li1 + i)*fac3d(oy + ps*li1 + j)*fac3d(oz + pt*li1 + k)
                  pf = ((i + j + k)*nfi + mi)*dlclmb
                  do m = 0, dlc - 1
                     do n = need_even, dlambda - 1, 2
                        facs(pf + m*dlambda + n) = facs(pf + m*dlambda + n) &
                                                   + fac*omega(n*dlc + m)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine ecp_type2_facs_ang_lc4

   pure subroutine ecp_type2_facs_ang_lc5(facs, li, ri)
      !$acc routine seq
      integer, intent(in) :: li
      real(dp), intent(in) :: ri(3)
      real(dp), intent(out) :: facs(0:(li + 1)*((li + 1)*(li + 2)/2)*11*(li + 6) - 1)

      real(dp) :: unitr(3)
      real(dp) :: omega_nuc(0:CART_CUM - 1)
      real(dp) :: buf(0:(ECP_LMAX + 1)*(ECP_LMAX + 2)/2 - 1)
      real(dp) :: omega(0:(ECP_BRA_LMAX + ECP_LMAX + 1)*(2*ECP_LMAX + 1) - 1)
      real(dp) :: fac3d(0:3*(ECP_BRA_LMAX + 1)*(ECP_BRA_LMAX + 1) - 1)
      real(dp) :: omega_scratch(0:ECP_ANG_NCART_MAX - 1)
      integer :: li1, dlc, dlambda, dlclmb, nfi
      integer, parameter :: lc = 5
      integer :: i, j, k, m, n, lmb, mi, loc
      integer :: need_even, pu, pv, pw, pr, ps, pt
      integer :: po, pf, ox, oy, oz, nf3
      real(dp) :: acc, fac

      call unit_direction(ri, unitr)

      li1 = li + 1
      dlc = lc*2 + 1
      dlambda = li + lc + 1
      dlclmb = dlambda*dlc
      nfi = cart_len(li)

      do i = 0, li + lc
         call ecp_ang_nuc_in_cart(omega_scratch, i, unitr)
         do loc = 0, cart_len(i) - 1
            omega_nuc(OFFSET_CART(i) + loc) = omega_scratch(loc)
         end do
      end do
      do i = 0, OFFSET_CART(min(li + lc + 1, ECP_ANG_LMAX + 1)) - 1
         omega_nuc(i) = omega_nuc(i)*4.0_dp*acos(-1.0_dp)
      end do

      ox = 0
      oy = li1*li1
      oz = 2*li1*li1
      call ecp_cache_3dfac(fac3d, li, ri)

      ! One (i, j, k) block of omega at a time, then every function it enters:
      ! the whole (li + 1)**3 array was 50 KB of every thread's stack at f and
      ! would be 110 KB at g. The terms reach each element of facs in the same
      ! (i, j, k) order as before, so the numbers do not change.
      nf3 = li1*nfi*dlclmb
      facs(0:nf3 - 1) = 0.0_dp
      do i = 0, li
         do j = 0, li - i
            do k = 0, li - i - j
               need_even = mod(lc + i + j + k, 2)

               po = need_even*dlc
               do lmb = need_even, li + lc, 2
                  do m = 0, cart_len(lc) - 1
                     pv = CART_POW_Y(m)
                     pw = CART_POW_Z(m)
                     pu = lc - pv - pw
                     acc = 0.0_dp
                     do n = 0, cart_len(lmb) - 1
                        ps = CART_POW_Y(n)
                        pt = CART_POW_Z(n)
                        pr = lmb - ps - pt
                        acc = acc + omega_nuc(OFFSET_CART(lmb) + n) &
                              *ecp_int_unit_xyz(i + pu + pr, j + pv + ps, k + pw + pt)
                     end do
                     buf(m) = acc
                  end do
                  select case (lc)
                  case (0)
                     omega(po) = buf(0)*0.282094791773878143_dp
                  case (1)
                     omega(po) = buf(0)*0.488602511902919921_dp
                     omega(po + 1) = buf(1)*0.488602511902919921_dp
                     omega(po + 2) = buf(2)*0.488602511902919921_dp
                  case default
                     do m = 0, 2*lc
                        acc = 0.0_dp
                        do n = 0, cart_len(lc) - 1
                           acc = acc + ECP_ANG_C2S(n + 1, m + 1, lc)*buf(n)
                        end do
                        omega(po + m) = acc
                     end do
                  end select
                  po = po + dlc*2
               end do

               do mi = 0, nfi - 1
                  ps = CART_POW_Y(mi)
                  pt = CART_POW_Z(mi)
                  pr = li - ps - pt
                  if (i > pr .or. j > ps .or. k > pt) cycle
                  fac = fac3d(ox + pr*li1 + i)*fac3d(oy + ps*li1 + j)*fac3d(oz + pt*li1 + k)
                  pf = ((i + j + k)*nfi + mi)*dlclmb
                  do m = 0, dlc - 1
                     do n = need_even, dlambda - 1, 2
                        facs(pf + m*dlambda + n) = facs(pf + m*dlambda + n) &
                                                   + fac*omega(n*dlc + m)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine ecp_type2_facs_ang_lc5

   pure subroutine ecp_type1_rad_ang(rad_ang, lmax, r, rad_all)
      !! Angular contraction of the type-1 (local) radial integrals.
      !! `rad_all` arrives indexed (total degree, lambda), `rad_ang` comes
      !! out over the three Cartesian powers, (lmax+1)^3. `rad_all` holds (lmax+1)^2 values, the extent the
      !! caller's slice has (the dummy may not claim more than the actual).
      !$acc routine seq
      integer, intent(in) :: lmax
      real(dp), intent(in) :: r(3)
      real(dp), intent(in) :: rad_all(0:(lmax + 1)*(lmax + 1) - 1)
      real(dp), intent(out) :: rad_ang(0:(lmax + 1)**3 - 1)

      real(dp) :: unitr(3)
      real(dp) :: omega_nuc(0:CART_CUM - 1)
      real(dp) :: omega_scratch(0:ECP_ANG_NCART_MAX - 1)
      integer :: d1, d2, d3, i, j, k, n, lmb, need_even, pr, ps, pt
      real(dp) :: acc

      call unit_direction(r, unitr)

      do i = 0, lmax
         call ecp_ang_nuc_in_cart(omega_scratch, i, unitr)
         do n = 0, cart_len(i) - 1
            omega_nuc(OFFSET_CART(i) + n) = omega_scratch(n)
         end do
      end do

      d1 = lmax + 1
      d2 = d1*d1
      d3 = d2*d1
      rad_ang(0:d3 - 1) = 0.0_dp

      do i = 0, lmax
         do j = 0, lmax - i
            do k = 0, lmax - i - j
               need_even = mod(i + j + k, 2)
               do lmb = need_even, lmax, 2
                  acc = 0.0_dp
                  do n = 0, cart_len(lmb) - 1
                     ps = CART_POW_Y(n)
                     pt = CART_POW_Z(n)
                     pr = lmb - ps - pt
                     acc = acc + omega_nuc(OFFSET_CART(lmb) + n) &
                           *ecp_int_unit_xyz(i + pr, j + ps, k + pt)
                  end do
                  rad_ang(i*d2 + j*d1 + k) = rad_ang(i*d2 + j*d1 + k) &
                                             + rad_all((i + j + k)*d1 + lmb)*acc
               end do
            end do
         end do
      end do
   end subroutine ecp_type1_rad_ang

end module trc_ecp_angular
