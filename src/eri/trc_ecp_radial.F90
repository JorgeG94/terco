module trc_ecp_radial
   !!
   !! Radial parts of the effective-core-potential integrals.
   !!
   !! Ported from libfint's src/cint_ecp_rad.f90 (Apache-2.0, from PySCF's
   !! pyscf/lib/gto/nr_ecp.c), with two departures that suit a `do concurrent` item:
   !!
   !!   * No general contractions. trc_basis_t never holds one (each coefficient column
   !!     is its own shell), so the nc/ic loops are not written.
   !!   * The radial part is evaluated on the whole finest grid (ECP_NRS points) once per
   !!     (ECP atom, channel). Each shell pair's adaptive level loop in trc_ecp.F90 then
   !!     slices the same cached array. The early-truncation scan is dropped. The
   !!     truncated tail is below 1e-50, so the result is unchanged at double precision.
   !!
   !! The adaptive level loop, which controls accuracy, lives in trc_ecp.F90. It calls
   !! the `_levels` routines here, which return every level's cumulative value at once.
   !!
   use pic_types, only: dp
   use trc_ecp_quadrature, only: ECP_NRS, ECP_EXPCUTOFF, ECP_CUTOFF, ECP_LMAX, &
                                 ECP_LEVEL0, ECP_LEVEL_MAX, ecp_quadrature_sph_ine
   use trc_ecp_angular, only: ECP_ORB_LMAX, ECP_BRA2_LMAX, ecp_cache_3dfac, CART_POW_Y, CART_POW_Z
   implicit none
   private

   public :: ecp_radial_rad_part, ecp_radial_type2_facs_rad, ecp_radial_type1_static_facs
   public :: ecp_radial_type1_rad_part_levels, ecp_radial_type2_lab_levels
   public :: ECP_NLEVEL

   integer, parameter :: ECP_NLEVEL = ECP_LEVEL_MAX - ECP_LEVEL0 + 1
   !! Highest level index + 1 (levels ECP_LEVEL0..ECP_LEVEL_MAX inclusive).

contains

   pure integer function cart_len(l) result(n)
      !$acc routine seq
      integer, intent(in) :: l
      n = (l + 1)*(l + 2)/2
   end function cart_len

   pure subroutine ecp_radial_rad_part(ur, rs, row0, row1, nrow, maxnp, ecp_rpow, ecp_np, ecp_e, ecp_c)
      !! U(r) on the WHOLE finest grid, summed over one group's rows
      !! (row0:row1), each row applying its OWN r-power to its OWN
      !! primitives -- see trc_ecp_types.F90 for why a channel can be more
      !! than one row.
      !$acc routine seq
      integer, intent(in) :: row0, row1, nrow, maxnp
      real(dp), intent(in) :: rs(0:ECP_NRS - 1)
      integer, intent(in) :: ecp_rpow(nrow), ecp_np(nrow)
      real(dp), intent(in) :: ecp_e(maxnp, nrow), ecp_c(maxnp, nrow)
      real(dp), intent(out) :: ur(0:ECP_NRS - 1)

      integer :: i, irow, kp, rpow, n
      real(dp) :: r2, s, rr

      do i = 0, ECP_NRS - 1
         r2 = rs(i)*rs(i)
         ur(i) = 0.0_dp
         do irow = row0, row1
            s = 0.0_dp
            do kp = 1, ecp_np(irow)
               s = s + ecp_c(kp, irow)*exp(-ecp_e(kp, irow)*r2)
            end do
            rpow = ecp_rpow(irow)
            rr = 1.0_dp
            do n = 1, rpow
               rr = rr*rs(i)
            end do
            ur(i) = ur(i) + s*rr
         end do
      end do
   end subroutine ecp_radial_rad_part

   pure subroutine ecp_radial_type2_facs_rad(facs, li, np, e, c, lc, rca, rs, start, inc, nrs)
      !! Radial factors for the type-2 (projected) term, one orbital
      !! shell's primitives against one ECP channel's own angular
      !! momentum `lc`: `facs(i*lilc1+j) `, i = 0..nrs-1 (the level's own
      !! grid slice), j the lambda ladder 0..li+lc. ECP_NRS*(li+lc+1)
      !! entries, of which the first `nrs*(li+lc+1)` are written.
      !$acc routine seq
      integer, intent(in) :: li, np, lc, start, inc, nrs
      real(dp), intent(in) :: rca
      real(dp), intent(in) :: e(np), c(np)
      real(dp), intent(in) :: rs(0:ECP_NRS - 1)
      real(dp), intent(out) :: facs(0:ECP_NRS*(li + lc + 1) - 1)

      integer :: lilc1, ip, i, j, flat_index
      real(dp) :: ka, ar2, t1, r2, rr
      real(dp) :: bess(0:ECP_BRA2_LMAX + ECP_LMAX)

      lilc1 = li + lc + 1
      facs(0:nrs*lilc1 - 1) = 0.0_dp

      do i = 0, nrs - 1
         rr = rs(start + i*inc)
         r2 = (rr - rca)*(rr - rca)
         do ip = 1, np
            ar2 = e(ip)*r2
            if (ar2 > ECP_EXPCUTOFF + 6.0_dp) cycle
            t1 = exp(-ar2)
            ka = 2.0_dp*e(ip)*rca
            call ecp_quadrature_sph_ine(bess, li + lc, ka*rr)
            do j = 0, li + lc
               flat_index = i*lilc1 + j
               facs(flat_index) = facs(flat_index) + c(ip)*bess(j)*t1
            end do
         end do
      end do
   end subroutine ecp_radial_type2_facs_rad

   pure subroutine ecp_radial_type1_static_facs(facs, li, ri)
      !! Centre-shift factors for the type-1 term, one block per Cartesian
      !! component of a shell of angular momentum `li` (<= ECP_BRA2_LMAX).
      !$acc routine seq
      integer, intent(in) :: li
      real(dp), intent(in) :: ri(3)
      real(dp), intent(out) :: facs(0:((li + 1)*(li + 2)/2)*(li + 1)**3 - 1)

      real(dp) :: fac3d(0:3*(ECP_BRA2_LMAX + 1)*(ECP_BRA2_LMAX + 1) - 1)
      integer :: d1, d2, d3, mi, i, j, k, px, py, pz, ox, oy, oz

      d1 = li + 1
      d2 = d1*d1
      d3 = d2*d1
      ox = 0
      oy = d1*d1
      oz = 2*d1*d1

      call ecp_cache_3dfac(fac3d, li, ri)

      facs(0:cart_len(li)*d3 - 1) = 0.0_dp
      do mi = 0, cart_len(li) - 1
         py = CART_POW_Y(mi)
         pz = CART_POW_Z(mi)
         px = li - py - pz
         do i = 0, px
            do j = 0, py
               do k = 0, pz
                  facs(mi*d3 + i*d2 + j*d1 + k) = &
                     fac3d(ox + px*d1 + i)*fac3d(oy + py*d1 + j)*fac3d(oz + pz*d1 + k)
               end do
            end do
         end do
      end do
   end subroutine ecp_radial_type1_static_facs

   pure subroutine ecp_radial_type1_rad_part_levels(rad_levels, ld, lmax, k, aij, ur, rs, ws)
      !! Type-1 (local) radial integrals for one primitive pair, all levels at once:
      !! `rad_levels(:, lvl)` is the cumulative value through level ECP_LEVEL0+lvl, as the
      !! sequential halving loop would have left it. The grid loop is fused with the
      !! angular ladder, so nothing scales with ECP_NRS except the trip count. The
      !! parity stride skips the odd (lab+i) terms, which integrate to zero over the
      !! sphere. `ld` >= (lmax+1)^2 is the caller's leading dimension.
      !$acc routine seq
      integer, intent(in) :: ld, lmax
      real(dp), intent(in) :: k, aij
      real(dp), intent(in) :: ur(0:ECP_NRS - 1), rs(0:ECP_NRS - 1), ws(0:ECP_NRS - 1)
      real(dp), intent(out) :: rad_levels(0:ld - 1, 0:ECP_NLEVEL - 1)

      integer :: lmax1, lab, i, n, lvl, level, nrs0, start, step, nrs
      real(dp) :: kaij, fac, temporary, rn, wtscale, rur0, rpow_n
      real(dp) :: bess(0:ECP_BRA2_LMAX + ECP_ORB_LMAX)

      lmax1 = lmax + 1
      kaij = k/(2.0_dp*aij)
      fac = kaij*kaij*aij

      nrs0 = 2**ECP_LEVEL0 - 1
      step = 2**(ECP_LEVEL_MAX - ECP_LEVEL0)
      start = step - 1
      wtscale = real(step, dp)

      do lvl = 0, ECP_NLEVEL - 1
         nrs = nrs0
         if (lvl == 0) then
            do i = 0, lmax1*lmax1 - 1
               rad_levels(i, lvl) = 0.0_dp
            end do
         else
            do i = 0, lmax1*lmax1 - 1
               rad_levels(i, lvl) = rad_levels(i, lvl - 1)*0.5_dp
            end do
         end if

         do n = 0, nrs - 1
            rn = rs(start + n*step)
            temporary = rn - kaij
            temporary = fac - aij*temporary*temporary
            if (ur(start + n*step) == 0.0_dp .or. temporary > ECP_CUTOFF &
                .or. temporary < -(ECP_EXPCUTOFF + 6.0_dp + 30.0_dp)) cycle
            rur0 = ur(start + n*step)*ws(start + n*step)*wtscale*exp(temporary)
            call ecp_quadrature_sph_ine(bess, lmax, k*rn)
            rpow_n = 1.0_dp
            do lab = 0, lmax
               do i = mod(lab, 2), lmax, 2
                  rad_levels(lab*lmax1 + i, lvl) = rad_levels(lab*lmax1 + i, lvl) + rur0*rpow_n*bess(i)
               end do
               rpow_n = rpow_n*rn
            end do
         end do

         if (lvl < ECP_NLEVEL - 1) then
            level = ECP_LEVEL0 + lvl
            nrs0 = 2**level - 1
            step = 2**(ECP_LEVEL_MAX - level)
            start = (start - 1)/2
            wtscale = wtscale*0.5_dp
         end if
      end do
   end subroutine ecp_radial_type1_rad_part_levels

   pure subroutine ecp_radial_type2_lab_levels(rad_levels, ld, lab, lilc1, ljlc1, ur, ws, rs, radi, radj)
      !! Type-2 (projected) radial integrals for one lambda value `lab`, all levels at
      !! once, as in ecp_radial_type1_rad_part_levels. `radi`/`radj` are read from the
      !! per-geometry cache that ecp_radial_type2_facs_rad fills, so `lilc1`/`ljlc1` must
      !! match the values the cache was built with. `rad_levels` is passed with the
      !! caller's leading dimension `ld`, not sliced: a sliced section would be
      !! non-contiguous and force a runtime-sized copy-in/copy-out in a `routine seq`.
      !$acc routine seq
      integer, intent(in) :: ld, lab, lilc1, ljlc1
      real(dp), intent(in) :: ur(0:ECP_NRS - 1), ws(0:ECP_NRS - 1), rs(0:ECP_NRS - 1)
      real(dp), intent(in) :: radi(0:ECP_NRS*lilc1 - 1), radj(0:ECP_NRS*ljlc1 - 1)
      real(dp), intent(out) :: rad_levels(0:ld - 1, 0:ECP_NLEVEL - 1)

      integer :: d2, i, j, n, pt, lvl, level, nrs0, start, step, nrs
      real(dp) :: wtscale, pointval, rn

      d2 = lilc1*ljlc1
      nrs0 = 2**ECP_LEVEL0 - 1
      step = 2**(ECP_LEVEL_MAX - ECP_LEVEL0)
      start = step - 1
      wtscale = real(step, dp)

      do lvl = 0, ECP_NLEVEL - 1
         nrs = nrs0
         if (lvl == 0) then
            do i = 0, d2 - 1
               rad_levels(i, lvl) = 0.0_dp
            end do
         else
            do i = 0, d2 - 1
               rad_levels(i, lvl) = rad_levels(i, lvl - 1)*0.5_dp
            end do
         end if

         do n = 0, nrs - 1
            ! `radi`/`radj` are K1b's cache, filled on the NATURAL grid
            ! index (start=0, inc=1, nrs=ECP_NRS -- the whole grid, once),
            ! not on this level's densified one: `pt`, not `n`, is the
            ! point this level's n-th sample actually is, and a cached
            ! factor is read at the point it was built for, exactly like
            ! `ur`/`ws`/`rs` themselves. Reading it at `n` instead (this
            ! port's own first version of this routine did) silently reads
            ! a DIFFERENT point's factor at every level but the finest.
            pt = start + n*step
            rn = rs(pt)
            pointval = ur(pt)*ws(pt)*wtscale*rn**lab
            do i = 0, lilc1 - 1
               do j = 0, ljlc1 - 1
                  rad_levels(i*ljlc1 + j, lvl) = rad_levels(i*ljlc1 + j, lvl) &
                     + pointval*radi(pt*lilc1 + i)*radj(pt*ljlc1 + j)
               end do
            end do
         end do

         if (lvl < ECP_NLEVEL - 1) then
            level = ECP_LEVEL0 + lvl
            nrs0 = 2**level - 1
            step = 2**(ECP_LEVEL_MAX - level)
            start = (start - 1)/2
            wtscale = wtscale*0.5_dp
         end if
      end do
   end subroutine ecp_radial_type2_lab_levels

end module trc_ecp_radial
