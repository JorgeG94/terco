#!/usr/bin/env python3
"""The three- and two-centre kernels of the analytic RI-MP2 Hessian (src/post_hf/rimp2).

One module per class, trc_dfh_<la><lb><lc>, la >= lb the orbital pair and lc the auxiliary
shell, with two item routines and their `do concurrent` launchers:

  _d1   the integrals' first derivatives with respect to the two orbital centres, as tensors:
        da(mu, nu, P, x) = d(mu nu|P)/dR_x(centre of mu), in both orders of the pair
  _d2   the second derivatives contracted with a density Y(mu, nu, P), into the Hessian

and the dispatcher trc_df_hess_kernels. The auxiliary centre follows from translational
invariance, so it is never raised: the tables stop at lc, and at la + 1 or la + 2.

The two-centre integrals (P|Q) are the class (l_P 0|l_Q) with a dummy s shell of exponent zero
and coefficient one, whose own derivatives vanish; lb = 0 is therefore generated up to the
auxiliary ceiling.

The form (Rys quadrature, loops of constant extent, a chunked ket) and the building blocks are
gen_hess.py's, whose docstring has the reasons.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from gen_hess import CART_POW, D2_SCRATCH, FX_SCRATCH, HEADER, HESS_LMAX, ROOTS, TABLE2E, USE_ROOTS, ket_chunk, ncart, sub

ARGS = """n1, n2, np, nsh, mnp, sh_np, sh_ao, sh_at, sh_e, sh_c, sh_r, &
                             nsx, mnx, ax_np, ax_ao, ax_at, ax_e, ax_c, ax_r, natm, pcut"""

DECLS = """      integer,  intent(in) :: n1, n2, np, nsh, mnp, nsx, mnx, natm
      integer,  intent(in) :: sh_np(nsh), sh_ao(nsh), sh_at(nsh), ax_np(nsx), ax_ao(nsx), ax_at(nsx)
      real(dp), intent(in) :: sh_e(mnp, nsh), sh_c(mnp, nsh), sh_r(3, nsh)
      real(dp), intent(in) :: ax_e(mnx, nsx), ax_c(mnx, nsx), ax_r(3, nsx)
      real(dp), intent(in) :: pcut
"""

LOCALS = """      integer :: k1, k2, k3, jrt, x, ia, jb, m, i, j, ij, ich, ic, icd0, icd1, k, l, mu0, nu0, la0
      integer :: im, jm, ip(3), jp(3), kpw(3, 0:@NFC@ - 1), ibr(3, @NAB@)
      real(dp) :: ab(3), ra(3), rb(3), rc(3), rab2, zeta, eta, zpe, kab, pref, al, be
      real(dp) :: rp(3), pq(3), ai2, aj2, rho, u2, dinv, c00, cp0, ri, rj, s0, sp, sm
      real(dp) :: ru(@NR@), rw(@NR@), h(0:@NA@, 0:@LB@, 0:@LC@, 0:0, 3)
"""

PROLOGUE = """      do x = 1, 3
         ra(x) = sh_r(x, ii); rb(x) = sh_r(x, jj); rc(x) = ax_r(x, kk)
         ab(x) = ra(x) - rb(x)
      end do
      rab2 = ab(1)*ab(1) + ab(2)*ab(2) + ab(3)*ab(3)
      mu0 = sh_ao(ii); nu0 = sh_ao(jj); la0 = ax_ao(kk)
      do k = 0, @NFC@ - 1
         call cart_pow(@LC@, k, kpw(1, k), kpw(2, k), kpw(3, k))
      end do
      do jb = 0, @NB@ - 1
         call cart_pow(@LB@, jb, jp(1), jp(2), jp(3))
         do ia = 0, @NFA@ - 1
            call cart_pow(@LA@, ia, ip(1), ip(2), ip(3))
            do x = 1, 3
               ibr(x, 1 + ia + @NFA@*jb) = 1 + ip(x) + @LA1@*jp(x)
            end do
         end do
      end do
"""

PRIM_OPEN = """         do k2 = 1, sh_np(jj)
            be = sh_e(k2, jj)
            do k1 = 1, sh_np(ii)
               al = sh_e(k1, ii)
               zeta = al + be
               kab = sh_c(k1, ii)*sh_c(k2, jj)*exp(-al*be/zeta*rab2)
               ai2 = 2.0_dp*al; aj2 = 2.0_dp*be
               do x = 1, 3
                  rp(x) = (al*ra(x) + be*rb(x))/zeta
                  pq(x) = rp(x) - rc(x)
               end do
               do k3 = 1, ax_np(kk)
                  eta = ax_e(k3, kk)
                  zpe = zeta + eta
                  pref = TWO_PI_2_5/(zeta*eta*sqrt(zpe))*kab*ax_c(k3, kk)
                  if (abs(pref) <= pcut) cycle
                  rho = zeta*eta/zpe
                  call roots@NR@(rho*(pq(1)*pq(1) + pq(2)*pq(2) + pq(3)*pq(3)), ru, rw)
                  do jrt = 1, @NR@
                     u2 = ru(jrt)/(1.0_dp - ru(jrt))*rho
                     dinv = 1.0_dp/(zeta*eta + u2*zpe)
                     do x = 1, 3
                        c00 = rp(x) - ra(x) - u2*eta*dinv*pq(x)
                        cp0 = u2*zeta*dinv*pq(x)
                        ! the prefactor and the weight ride on the z axis
                        call axis@ND@(c00, cp0, 0.5_dp*(eta + u2)*dinv, 0.5_dp*(zeta + u2)*dinv, 0.5_dp*u2*dinv, &
                                   ab(x), 0.0_dp, merge(pref*rw(jrt), 1.0_dp, x == 3), h(0, 0, 0, 0, x))
                     end do
"""

PRIM_CLOSE = """                  end do
               end do
            end do
         end do
"""

LAUNCH = """
   subroutine dfh_@TAG@_@KIND@(npq, pairs, nac, ord_a, """ + ARGS + """, @RESULT@)
@DOC@
      integer,  intent(in) :: npq, nac, pairs(2, npq), ord_a(nac)
""" + DECLS + """@RDECL@      integer :: t, iq, ka
      do concurrent(t=0:npq*nac - 1) local(iq, ka)
         ka = t/npq + 1
         iq = t - (ka - 1)*npq + 1
         call dfh_@TAG@_@KIND@_item(pairs(1, iq), pairs(2, iq), ord_a(ka), """ + ARGS + """, @RESULT@)
      end do
   end subroutine dfh_@TAG@_@KIND@

   pure subroutine dfh_@TAG@_@KIND@_item(ii, jj, kk, """ + ARGS + """, @RESULT@)
      !$acc routine seq
      integer,  intent(in) :: ii, jj, kk
""" + DECLS + "@RDECL@" + LOCALS

D1_DOC = """      !! The first derivatives of the shell pairs, the higher-l shell first, with the
      !! auxiliary shells ord_a, each block overwritten. `both`: also the (nu, mu) order. An
      !! item owns its blocks, so there are no atomics."""
D1_DECL = """      logical,  intent(in) :: both
      real(dp), intent(inout) :: da(n1, n2, np, 3)
"""

D1_ITEM = """      real(dp) :: va(@NAB@, @KCH@, 3, 2), f(@LAB@, 3, 3), gyz, gxz, gxy
      !! f, per axis: the integral and its A and B derivatives.
""" + PROLOGUE + """      do ich = 1, @NCH@
         icd0 = (ich - 1)*@KCH@
         icd1 = icd0 + @KCH@ - 1
         va = 0.0_dp
""" + PRIM_OPEN + """                     do ic = icd0, icd1
                        do x = 1, 3
                           k = kpw(x, ic)
                           do j = 0, @LB@
                              jm = max(j - 1, 0)
                              rj = real(j, dp)
                              do i = 0, @LA@
                                 im = max(i - 1, 0)
                                 ri = real(i, dp)
                                 ij = 1 + i + @LA1@*j
                                 s0 = h(i, j, k, 0, x)
                                 sp = h(i + 1, j, k, 0, x)
                                 f(ij, 1, x) = s0
                                 f(ij, 2, x) = ai2*sp - ri*h(im, j, k, 0, x)
                                 f(ij, 3, x) = aj2*(sp + ab(x)*s0) - rj*h(i, jm, k, 0, x)
                              end do
                           end do
                        end do
                        do m = 1, @NAB@
                           i = ibr(1, m); j = ibr(2, m); k = ibr(3, m)
                           gyz = f(j, 1, 2)*f(k, 1, 3)
                           gxz = f(i, 1, 1)*f(k, 1, 3)
                           gxy = f(i, 1, 1)*f(j, 1, 2)
                           do l = 1, 2
                              va(m, 1 + ic - icd0, 1, l) = va(m, 1 + ic - icd0, 1, l) + gyz*f(i, 1 + l, 1)
                              va(m, 1 + ic - icd0, 2, l) = va(m, 1 + ic - icd0, 2, l) + gxz*f(j, 1 + l, 2)
                              va(m, 1 + ic - icd0, 3, l) = va(m, 1 + ic - icd0, 3, l) + gxy*f(k, 1 + l, 3)
                           end do
                        end do
                     end do
""" + PRIM_CLOSE + """         do x = 1, 3
            do ic = icd0, icd1
               do jb = 0, @NB@ - 1
                  do ia = 0, @NFA@ - 1
                     m = 1 + ia + @NFA@*jb
                     da(mu0 + ia, nu0 + jb, la0 + ic, x) = va(m, 1 + ic - icd0, x, 1)
                     if (both .and. ii /= jj) da(nu0 + jb, mu0 + ia, la0 + ic, x) = va(m, 1 + ic - icd0, x, 2)
                  end do
               end do
            end do
         end do
      end do
   end subroutine dfh_@TAG@_d1_item
"""

D2_DOC = """      !! sum Y(mu, nu, P) (mu nu|P)^xy over the pairs in both orders, Y symmetric in them, half
      !! of it (H = hess + hess^T), added to `hess`. `both`: false for the two-centre integrals,
      !! whose pairs have one order."""
D2_DECL = """      logical,  intent(in) :: both
      real(dp), intent(in) :: y(n1, n2, np)
      real(dp), intent(inout) :: hess(3, natm, 3, natm)
"""

D2_ITEM = """      integer :: p, q, r, iat(3)
      real(dp) :: gm(@NAB@, @KCH@), g, w, wt, spp, sj1, sjp, sjm
      real(dp) :: f(@LAB@, 6, 3), vd(3, 3), vo(2, 2, 3), e(9, 9), gyz, gxz, gxy
      !! f, per axis: 1 the integral; 2, 3 its A and B derivatives; 4 AA, 5 AB, 6 BB.
""" + PROLOGUE + """      iat(1) = sh_at(ii); iat(2) = sh_at(jj); iat(3) = ax_at(kk)
      if (iat(1) == iat(3) .and. (iat(1) == iat(2) .or. .not. both)) return
      wt = 1.0_dp
      if (both .and. ii /= jj) wt = 2.0_dp
      vd = 0.0_dp
      vo = 0.0_dp
      do ich = 1, @NCH@
         icd0 = (ich - 1)*@KCH@
         icd1 = icd0 + @KCH@ - 1
         do ic = icd0, icd1
            do jb = 0, @NB@ - 1
               do ia = 0, @NFA@ - 1
                  gm(1 + ia + @NFA@*jb, 1 + ic - icd0) = wt*y(mu0 + ia, nu0 + jb, la0 + ic)
               end do
            end do
         end do
""" + PRIM_OPEN + """                     do ic = icd0, icd1
                        do x = 1, 3
                           k = kpw(x, ic)
                           do j = 0, @LB@
                              jm = max(j - 1, 0)
                              rj = real(j, dp)
                              do i = 0, @LA@
                                 im = max(i - 1, 0)
                                 ri = real(i, dp)
                                 ij = 1 + i + @LA1@*j
                                 s0 = h(i, j, k, 0, x)
                                 sp = h(i + 1, j, k, 0, x); spp = h(i + 2, j, k, 0, x)
                                 sm = h(im, j, k, 0, x)
                                 sj1 = sp + ab(x)*s0     ! (i, j+1)
                                 sjp = spp + ab(x)*sp    ! (i+1, j+1)
                                 sjm = s0 + ab(x)*sm     ! (i-1, j+1), used only for i > 0
                                 f(ij, 1, x) = s0
                                 f(ij, 2, x) = ai2*sp - ri*sm
                                 f(ij, 3, x) = aj2*sj1 - rj*h(i, jm, k, 0, x)
                                 f(ij, 4, x) = ai2*ai2*spp - ai2*(2.0_dp*ri + 1.0_dp)*s0 &
                                               + ri*(ri - 1.0_dp)*h(max(i - 2, 0), j, k, 0, x)
                                 f(ij, 5, x) = aj2*(ai2*sjp - ri*sjm) - rj*(ai2*h(i + 1, jm, k, 0, x) - ri*h(im, jm, k, 0, x))
                                 ! (i, j+2) = (i+1, j+1) + AB (i, j+1)
                                 f(ij, 6, x) = aj2*aj2*(sjp + ab(x)*sj1) - aj2*(2.0_dp*rj + 1.0_dp)*s0 &
                                               + rj*(rj - 1.0_dp)*h(i, max(j - 2, 0), k, 0, x)
                              end do
                           end do
                        end do
                        do m = 1, @NAB@
                           g = gm(m, 1 + ic - icd0)
                           i = ibr(1, m); j = ibr(2, m); k = ibr(3, m)
                           gyz = g*f(j, 1, 2)*f(k, 1, 3)
                           gxz = g*f(i, 1, 1)*f(k, 1, 3)
                           gxy = g*f(i, 1, 1)*f(j, 1, 2)
                           do p = 1, 3
                              vd(p, 1) = vd(p, 1) + gyz*f(i, 3 + p, 1)
                              vd(p, 2) = vd(p, 2) + gxz*f(j, 3 + p, 2)
                              vd(p, 3) = vd(p, 3) + gxy*f(k, 3 + p, 3)
                           end do
                           gyz = g*f(i, 1, 1); gxz = g*f(j, 1, 2); gxy = g*f(k, 1, 3)
                           do q = 1, 2
                              do p = 1, 2
                                 vo(p, q, 1) = vo(p, q, 1) + gxy*f(i, 1 + p, 1)*f(j, 1 + q, 2)
                                 vo(p, q, 2) = vo(p, q, 2) + gxz*f(i, 1 + p, 1)*f(k, 1 + q, 3)
                                 vo(p, q, 3) = vo(p, q, 3) + gyz*f(j, 1 + p, 2)*f(k, 1 + q, 3)
                              end do
                           end do
                        end do
                     end do
""" + PRIM_CLOSE + """      end do

      ! e(alpha P, beta Q), index alpha + 3 (P - 1).
      do x = 1, 3
         e(x, x) = vd(1, x)
         e(x, 3 + x) = vd(2, x); e(3 + x, x) = vd(2, x)
         e(3 + x, 3 + x) = vd(3, x)
      end do
      do q = 1, 2
         do p = 1, 2
            e(3*p - 2, 3*q - 1) = vo(p, q, 1); e(3*q - 1, 3*p - 2) = vo(p, q, 1)
            e(3*p - 2, 3*q) = vo(p, q, 2); e(3*q, 3*p - 2) = vo(p, q, 2)
            e(3*p - 1, 3*q) = vo(p, q, 3); e(3*q, 3*p - 1) = vo(p, q, 3)
         end do
      end do
      ! The auxiliary centre: minus the two orbital ones, in either index.
      do q = 1, 6
         do x = 1, 3
            e(6 + x, q) = -(e(x, q) + e(3 + x, q))
            e(q, 6 + x) = e(6 + x, q)
         end do
      end do
      do r = 1, 3
         do x = 1, 3
            e(6 + x, 6 + r) = -(e(6 + x, r) + e(6 + x, 3 + r))
         end do
      end do
      do q = 1, 9
         do p = 1, q
            w = e(p, q)
            if (p == q) w = 0.5_dp*w
            i = (p + 2)/3; j = (q + 2)/3
            x = p - 3*(i - 1); r = q - 3*(j - 1)
            !$acc atomic update
            hess(x, iat(i), r, iat(j)) = hess(x, iat(i), r, iat(j)) + w
         end do
      end do
   end subroutine dfh_@TAG@_d2_item
"""


def three_centre(la: int, lb: int, lc: int, order: int) -> str:
    tag = f"{la}{lb}{lc}"
    na, nb, nc = map(ncart, (la, lb, lc))
    ltot = la + lb + lc
    nr1, nr2 = (ltot + 1) // 2 + 1, (ltot + 2) // 2 + 1
    common = dict(TAG=tag, LA=la, LB=lb, LC=lc, LA1=la + 1, LAB=(la + 1) * (lb + 1), NFA=na, NB=nb, NFC=nc, NAB=na * nb)
    out = sub(HEADER, TITLE=f"RI-MP2 Hessian kernels, class ({la}{lb}|{lc}): first derivatives and contracted second ones.",
              ORDER=order).replace("gen_hess.py", "gen_df_hess.py")
    out += f"module trc_dfh_{tag}\n   use pic_types, only: dp\n"
    for n in sorted({nr1, nr2}):
        out += sub(USE_ROOTS, N=n)
    out += (f"   implicit none\n   private\n   public :: dfh_{tag}_d1, dfh_{tag}_d2\n"
            "   real(dp), parameter :: TWO_PI_2_5 = 34.986836655249725_dp\n\ncontains\n")
    out += CART_POW
    for n in sorted({nr1, nr2}):
        out += sub(ROOTS, N=n)
    for nd in (1, 2):
        out += sub(TABLE2E, ND=nd, NA=la + nd, LB=lb, NC=lc, LD=0, NN=la + lb + nd, MM=lc)
    for kind, item, doc, decl, result, nd, nr, per_ket, budget in (
            ("d1", D1_ITEM, D1_DOC, D1_DECL, "both, da", 1, nr1, 6 * na * nb, FX_SCRATCH),
            ("d2", D2_ITEM, D2_DOC, D2_DECL, "both, y, hess", 2, nr2, na * nb, D2_SCRATCH)):
        k = ket_chunk(budget, per_ket, nc, 1)
        text = (LAUNCH + item).replace("@DOC@", doc).replace("@RDECL@", decl).replace("@RESULT@", result)
        text = text.replace("@KIND@", kind)
        out += sub(text, ND=nd, NA=la + nd, NR=nr, KCH=k, NCH=nc // k, **common)
    return out + f"\nend module trc_dfh_{tag}\n"


def classes(lmax: int, lmax_aux: int):
    out = [(a, b) for a in range(lmax + 1) for b in range(a + 1)]
    out += [(a, 0) for a in range(lmax + 1, lmax_aux + 1)]
    return [(*p, c) for p in out for c in range(lmax_aux + 1)]


def dispatcher(lmax: int, lmax_aux: int) -> str:
    cls = classes(lmax, lmax_aux)
    out = """!
! Dispatch of the analytic RI-MP2 Hessian's three- and two-centre kernels.
!
! GENERATED by scripts/gen_df_hess.py -- do not edit.
!
module trc_df_hess_kernels
   use pic_types, only: dp
"""
    for c in cls:
        t = "".join(map(str, c))
        out += f"   use trc_dfh_{t}, only: dfh_{t}_d1, dfh_{t}_d2\n"
    out += f"""   implicit none
   private
   public :: df_hess_d1_dispatch, df_hess_d2_dispatch, DFH_LMAX, DFH_LMAX_AUX

   integer, parameter :: DFH_LMAX = {lmax}, DFH_LMAX_AUX = {lmax_aux}
   !! Highest orbital and auxiliary shells with kernels in this build.

contains
"""
    for kind, result, decl in (("d1", "both, da", D1_DECL), ("d2", "both, y, hess", D2_DECL)):
        out += (f"\n   subroutine df_hess_{kind}_dispatch(la, lb, lc, npq, pairs, nac, ord_a, " + ARGS + f", {result})\n"
                f"      !! One class (la lb|lc), la >= lb, through its `_{kind}` kernel.\n"
                "      integer,  intent(in) :: la, lb, lc, npq, nac, pairs(2, npq), ord_a(nac)\n" + DECLS + decl +
                "      select case (100*la + 10*lb + lc)\n")
        for c in cls:
            t = "".join(map(str, c))
            out += (f"      case ({100 * c[0] + 10 * c[1] + c[2]})\n"
                    f"         call dfh_{t}_{kind}(npq, pairs, nac, ord_a, {ARGS}, {result})\n")
        out += ('      case default\n         error stop "terco: no RI-MP2 Hessian kernel for a class (internal error)"\n'
                f"      end select\n   end subroutine df_hess_{kind}_dispatch\n")
    return out + "\nend module trc_df_hess_kernels\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lmax", type=int, required=True, help=f"highest orbital shell (stops at {HESS_LMAX})")
    ap.add_argument("--lmax-aux", type=int, required=True, help="highest auxiliary shell")
    ap.add_argument("--order", default="lexicographic", choices=["lexicographic", "gamess"])
    ap.add_argument("-o", "--out-dir", type=Path, required=True)
    a = ap.parse_args()
    lmax = min(a.lmax, HESS_LMAX)
    order = 1 if a.order == "gamess" else 0
    a.out_dir.mkdir(parents=True, exist_ok=True)
    for c in classes(lmax, a.lmax_aux):
        (a.out_dir / ("trc_dfh_" + "".join(map(str, c)) + ".F90")).write_text(three_centre(*c, order))
    (a.out_dir / "trc_df_hess_kernels.F90").write_text(dispatcher(lmax, a.lmax_aux))


if __name__ == "__main__":
    main()
