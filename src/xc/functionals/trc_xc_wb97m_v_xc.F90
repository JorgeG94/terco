module trc_xc_wb97m_v_xc
   !!
   !! WB97M_V_XC: range-separated hybrid meta-GGA exchange-correlation kernel, hand-written.
   !! ExchCXX (pinned 67be5c6) has no wB97M-V kernel. The form and every coefficient are
   !! Mardirossian and Head-Gordon, J. Chem. Phys. 144, 214110 (2016), Eqs. 3-28 and the
   !! "6 (Final)" column of Table 3. Nothing is translated from libxc (MPL-2.0). libxc and
   !! pyscf are only the numerical reference that check_xc.F90 compares against.
   !!
   !! This kernel is the semilocal part only, Eqs. 4-5. The exact-exchange and VV10 terms are
   !! added by the caller through exx, exx_lr, omega, nlc_b and nlc_c, as for wb97x_v_xc.
   !!
   !! Per spin: t = tau^UEG/tau with tau^UEG = (3/10)(6 pi^2)^(2/3) rho^(5/3), w = (t-1)/(t+1),
   !! s2 = |grad rho|^2/rho^(8/3), u = gamma s2/(1 + gamma s2), with gamma = 0.004 (exchange),
   !! 0.2 (same-spin correlation) and 0.006 (opposite-spin, on the averaged s2 and t).
   !! Opposite-spin correlation is a Stoll-decomposed term (Eq. 20) built from the total PW92
   !! energy density. Its eps_c is the MODIFIED PW92 (pw91_lda_mod_exc_vxc_polar), as libxc's
   !! LDA_C_PW_MOD: plain PW92 was off by ~3e-7 at a w = 0 check point.
   !!
   !! Each factor g(w,u) is a power series with the nonzero Table 3 coefficients (c_x, c_css,
   !! c_cos). No g depends on sigma_ab, so vsigma_ab is identically zero. Every derivative was
   !! checked against central differences at 1e-6.
   !!
   !! exc_vxc_unpolar calls the polarised core at rho_a = rho_b = rho/2, sigma_ss = sigma/4 and
   !! tau_s = tau/2, then reduces: vrho = (vrho_a + vrho_b)/2, vsigma = (vsigma_aa + vsigma_ab +
   !! vsigma_bb)/4, vtau = (vtau_a + vtau_b)/2.
   !!
   !! As for every translated meta-GGA, exc, exc_vxc and vxc_fxc_polar exist. The last is not the
   !! derivative of the code above it but of the formulas: the energy is five terms P(rho) g(t, s2),
   !! two exchange, two same-spin and one opposite-spin, and product_second does each of them.
   use pic_types, only: dp
   use trc_xc_pw91_lda_mod, only: pw91_lda_mod_exc_vxc_polar, pw91_lda_mod_vxc_fxc_polar
   use trc_xc_util, only: m_cbrt_3, m_cbrt_4, m_cbrt_one_ov_pi, m_pi, xc_cbrt, xc_erf
   implicit none
   private

   public :: wb97m_v_xc_exc_unpolar
   public :: wb97m_v_xc_exc_vxc_unpolar
   public :: wb97m_v_xc_exc_polar
   public :: wb97m_v_xc_exc_vxc_polar
   public :: wb97m_v_xc_vxc_fxc_polar

   integer, parameter :: NV = 6
   !! The variables of the second derivatives: rho_a, rho_b, sigma_aa, sigma_bb, tau_a, tau_b.

   ! Inputs are floored as libxc does (work_mgga_inc.c, read to match its thresholds): rho at
   ! dens_threshold (1e-13), tau at tau_threshold (1e-20), sigma at dens_threshold^(4/3) squared.
   ! wB97M-V has no XC_FLAGS_ENFORCE_FHC, so no sigma <= 8 rho tau clamp applies. Without the
   ! tau floor, a tau_b of 8.5e-21 gave vsigma_bb and vtau_b up to 70% off at check_xc's worst
   ! point. With the floor every check_xc output is below 1e-11, with no loosened tolerance.
   ! dens_tol is the skip threshold, and equals libxc's, so both codes skip at the same point.
   real(dp), parameter :: dens_tol = 1.0e-13_dp
   real(dp), parameter :: floor_rho = dens_tol
   real(dp), parameter :: floor_tau = 1.0e-20_dp
   real(dp), parameter :: floor_sigma = dens_tol**(4.0_dp/3.0_dp)*dens_tol**(4.0_dp/3.0_dp)

   ! Table 3's "6 (Final)" column. c_x,00 = 1 - c_x by the paper's one
   ! constraint (Section 5's UEG limit for exchange); c_x is the
   ! short-range exact-exchange fraction trc_xc_functional_t's `exx`
   ! carries, not anything this kernel reads.
   real(dp), parameter :: c_x00 = 0.85_dp
   real(dp), parameter :: c_x10 = 0.259_dp
   real(dp), parameter :: c_x01 = 1.007_dp

   real(dp), parameter :: c_css00 = 0.443_dp
   real(dp), parameter :: c_css10 = -4.535_dp
   real(dp), parameter :: c_css20 = -3.39_dp
   real(dp), parameter :: c_css43 = 4.278_dp
   real(dp), parameter :: c_css04 = -1.437_dp

   real(dp), parameter :: c_cos00 = 1.0_dp
   real(dp), parameter :: c_cos10 = 1.358_dp
   real(dp), parameter :: c_cos20 = 2.924_dp
   real(dp), parameter :: c_cos60 = -1.39_dp
   real(dp), parameter :: c_cos21 = -8.812_dp
   real(dp), parameter :: c_cos61 = 9.142_dp

   ! Becke's 1986 nonlinear exchange parameter and the two correlation ones
   ! fit to Ne/He in 1997 (Section 4's text beside Eqs. 15, 24, 28), and the
   ! range-separation omega wB97X-V's own fit left untouched (Section 5).
   real(dp), parameter :: gamma_x = 0.004_dp
   real(dp), parameter :: gamma_css = 0.2_dp
   real(dp), parameter :: gamma_cos = 0.006_dp
   real(dp), parameter :: omega_sr = 0.3_dp

   ! e_x,sigma^UEG = -c_ueg * rho_sigma^(4/3) (Eq. 9).
   real(dp), parameter :: c_ueg = 1.5_dp*m_cbrt_3*m_cbrt_one_ov_pi/m_cbrt_4
   ! tau_sigma^UEG = c_tau_ueg * rho_sigma^(5/3), the per-spin Thomas-Fermi
   ! kinetic-energy density: c_tau_ueg = (3/10)(6 pi^2)^(2/3) -- the
   ! standard spin-scaled constant (e.g. SCAN's and TPSS's own tau^unif),
   ! consistent with the well-known UNPOLARISED one, (3/10)(3 pi^2)^(2/3),
   ! at rho_a = rho_b = rho/2. Checked against pyscf's WB97M_V at a w = 0
   ! point (tau_sigma set to tau_sigma^UEG exactly) to the kernel's own
   ! tolerance; the module header's finite-difference check alone cannot
   ! catch a wrong overall tau scale, only a wrong rho/tau functional form.
   real(dp), parameter :: c_tau_ueg = 0.3_dp*(6.0_dp*m_pi*m_pi)**(2.0_dp/3.0_dp)

contains

   pure subroutine wb97m_v_xc_exc_unpolar(rho, sigma, tau, eps)
      !$acc routine seq
      real(dp), intent(in) :: rho, sigma, tau
      real(dp), intent(out) :: eps
      real(dp) :: vrho, vsigma, vtau
      call wb97m_v_xc_exc_vxc_unpolar(rho, sigma, tau, eps, vrho, vsigma, vtau)
   end subroutine wb97m_v_xc_exc_unpolar

   pure subroutine wb97m_v_xc_exc_vxc_unpolar(rho, sigma, tau, eps, vrho, vsigma, vtau)
      !$acc routine seq
      real(dp), intent(in) :: rho, sigma, tau
      real(dp), intent(out) :: eps, vrho, vsigma, vtau
      real(dp) :: rho_c, sigma_c, tau_c, rho_s, sigma_s, tau_s, e
      real(dp) :: vra, vrb, vsaa, vsab, vsbb, vta, vtb
      eps = 0.0_dp
      vrho = 0.0_dp
      vsigma = 0.0_dp
      vtau = 0.0_dp
      if (rho <= dens_tol) return
      rho_c = rho
      sigma_c = max(sigma, floor_sigma)
      tau_c = max(tau, floor_tau)
      ! The symmetric point of the polarised formula: an unpolarised
      ! density has rho_a = rho_b and, since grad rho_a = grad rho_b =
      ! grad rho / 2 throughout, sigma_aa = sigma_ab = sigma_bb = sigma/4
      ! and tau_a = tau_b = tau/2 (see the module header for the reduction).
      rho_s = 0.5_dp*rho_c
      sigma_s = 0.25_dp*sigma_c
      tau_s = 0.5_dp*tau_c
      call wb97m_v_core(rho_s, rho_s, sigma_s, sigma_s, sigma_s, tau_s, tau_s, &
         e, vra, vrb, vsaa, vsab, vsbb, vta, vtb)
      eps = e/rho_c
      vrho = 0.5_dp*(vra + vrb)
      vsigma = 0.25_dp*(vsaa + vsab + vsbb)
      vtau = 0.5_dp*(vta + vtb)
   end subroutine wb97m_v_xc_exc_vxc_unpolar

   pure subroutine wb97m_v_xc_exc_polar(rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, &
      tau_b, eps)
      !$acc routine seq
      real(dp), intent(in) :: rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, tau_b
      real(dp), intent(out) :: eps
      real(dp) :: vrho_a, vrho_b, vsigma_aa, vsigma_ab, vsigma_bb, vtau_a, vtau_b
      call wb97m_v_xc_exc_vxc_polar(rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, tau_b, &
         eps, vrho_a, vrho_b, vsigma_aa, vsigma_ab, vsigma_bb, vtau_a, vtau_b)
   end subroutine wb97m_v_xc_exc_polar

   pure subroutine wb97m_v_xc_exc_vxc_polar(rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, &
      tau_a, tau_b, eps, vrho_a, vrho_b, vsigma_aa, vsigma_ab, vsigma_bb, vtau_a, vtau_b)
      !$acc routine seq
      real(dp), intent(in) :: rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, tau_b
      real(dp), intent(out) :: eps, vrho_a, vrho_b, vsigma_aa, vsigma_ab, vsigma_bb, vtau_a, vtau_b
      real(dp) :: rho_a_c, rho_b_c, sigma_aa_c, sigma_bb_c, tau_a_c, tau_b_c, e
      eps = 0.0_dp
      vrho_a = 0.0_dp
      vrho_b = 0.0_dp
      vsigma_aa = 0.0_dp
      vsigma_ab = 0.0_dp
      vsigma_bb = 0.0_dp
      vtau_a = 0.0_dp
      vtau_b = 0.0_dp
      if (rho_a + rho_b <= dens_tol) return
      ! sigma_ab never enters this functional (see the module header), so
      ! it needs no Cauchy-Schwarz clamp -- it is read nowhere below.
      ! floor_rho/floor_tau/floor_sigma are libxc's own per-spin
      ! thresholds (module header), not dens_tol's SUM check: a lopsided
      ! case (rho_a >> rho_b, both above dens_tol's sum but rho_b alone
      ! below it) must still floor rho_b at libxc's per-spin value, not
      ! at the (coarser) total-density skip threshold.
      rho_a_c = max(rho_a, floor_rho)
      rho_b_c = max(rho_b, floor_rho)
      sigma_aa_c = max(sigma_aa, floor_sigma)
      sigma_bb_c = max(sigma_bb, floor_sigma)
      tau_a_c = max(tau_a, floor_tau)
      tau_b_c = max(tau_b, floor_tau)
      call wb97m_v_core(rho_a_c, rho_b_c, sigma_aa_c, sigma_ab, sigma_bb_c, tau_a_c, tau_b_c, &
         e, vrho_a, vrho_b, vsigma_aa, vsigma_ab, vsigma_bb, vtau_a, vtau_b)
      eps = e/(rho_a_c + rho_b_c)
   end subroutine wb97m_v_xc_exc_vxc_polar

   pure subroutine wb97m_v_core(rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, tau_b, &
      eps, vrho_a, vrho_b, vsigma_aa, vsigma_ab, vsigma_bb, vtau_a, vtau_b)
      !!
      !! The general two-spin formula, Eqs. 4-5 and 12-28 minus exact exchange
      !! and VV10. Inputs are assumed already floored away from zero by the
      !! callers above; `eps` returned here is rho*eps (an energy density, Eq.
      !! 8's convention), not eps itself -- both exported routines divide by
      !! their own total density afterwards.
      !!
      !$acc routine seq
      real(dp), intent(in) :: rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, tau_b
      real(dp), intent(out) :: eps, vrho_a, vrho_b, vsigma_aa, vsigma_ab, vsigma_bb, vtau_a, vtau_b
      real(dp) :: ex_a, dexa_drho, dexa_dsigma, dexa_dtau
      real(dp) :: ex_b, dexb_drho, dexb_dsigma, dexb_dtau
      real(dp) :: t_a, t_b, dta_drho, dta_dtau, dtb_drho, dtb_dtau
      real(dp) :: s2_a, s2_b, ds2a_drho, ds2a_dsigma, ds2b_drho, ds2b_dsigma
      real(dp) :: css_a, dcssa_drho, dcssa_dsigma, dcssa_dtau
      real(dp) :: css_b, dcssb_drho, dcssb_dsigma, dcssb_dtau
      real(dp) :: eps_aa, eps_bb, eps_full, e_aa, va1, vb1, e_bb, va2, vb2
      real(dp) :: e_full, va_full, vb_full, e_os
      real(dp) :: dva_os, dvb_os
      real(dp) :: t_ab, w_ab, s2_ab, u_ab, g_cos, dgcos_dw, dgcos_du
      real(dp) :: dwab_drhoa, dwab_dtaua, dwab_drhob, dwab_dtaub
      real(dp) :: duab_drhoa, duab_dsaa, duab_drhob, duab_dsbb
      real(dp) :: dwdt_ab, du_ab_ds2ab

      call exchange_spin(rho_a, sigma_aa, tau_a, ex_a, dexa_drho, dexa_dsigma, dexa_dtau, &
         t_a, dta_drho, dta_dtau, s2_a, ds2a_drho, ds2a_dsigma)
      call exchange_spin(rho_b, sigma_bb, tau_b, ex_b, dexb_drho, dexb_dsigma, dexb_dtau, &
         t_b, dtb_drho, dtb_dtau, s2_b, ds2b_drho, ds2b_dsigma)

      ! Same-spin correlation: e_c,sigma-sigma = rho_sigma*eps_c^PW92(rho_sigma, 0),
      ! the fully spin-polarised PW92 value, from pw91_lda's own polarised
      ! routine evaluated with the other spin's density at zero (Eq. 20's
      ! two subtracted integrals, read off the general two-density kernel
      ! rather than a separate zeta=1 formula).
      call pw91_lda_mod_exc_vxc_polar(rho_a, 0.0_dp, eps_aa, va1, vb1)
      e_aa = rho_a*eps_aa
      call pw91_lda_mod_exc_vxc_polar(0.0_dp, rho_b, eps_bb, va2, vb2)
      e_bb = rho_b*eps_bb
      call css_term(e_aa, va1, t_a, dta_drho, dta_dtau, s2_a, ds2a_drho, ds2a_dsigma, &
         css_a, dcssa_drho, dcssa_dsigma, dcssa_dtau)
      call css_term(e_bb, vb2, t_b, dtb_drho, dtb_dtau, s2_b, ds2b_drho, ds2b_dsigma, &
         css_b, dcssb_drho, dcssb_dsigma, dcssb_dtau)

      ! Opposite-spin correlation: e_c,ab = rho*eps_c^PW92(rho_a,rho_b) - the
      ! two same-spin pieces just computed (Eq. 20).
      call pw91_lda_mod_exc_vxc_polar(rho_a, rho_b, eps_full, va_full, vb_full)
      e_full = (rho_a + rho_b)*eps_full
      e_os = e_full - e_aa - e_bb
      dva_os = va_full - va1
      dvb_os = vb_full - vb2

      t_ab = 0.5_dp*(t_a + t_b)
      w_ab = (t_ab - 1.0_dp)/(t_ab + 1.0_dp)
      s2_ab = 0.5_dp*(s2_a + s2_b)
      u_ab = gamma_cos*s2_ab/(1.0_dp + gamma_cos*s2_ab)
      g_cos = c_cos00 + c_cos10*w_ab + c_cos20*w_ab**2 + c_cos60*w_ab**6 + &
         c_cos21*w_ab**2*u_ab + c_cos61*w_ab**6*u_ab
      dgcos_dw = c_cos10 + 2.0_dp*c_cos20*w_ab + 6.0_dp*c_cos60*w_ab**5 + &
         2.0_dp*c_cos21*w_ab*u_ab + 6.0_dp*c_cos61*w_ab**5*u_ab
      dgcos_du = c_cos21*w_ab**2 + c_cos61*w_ab**6

      dwdt_ab = 2.0_dp/(t_ab + 1.0_dp)**2
      dwab_drhoa = dwdt_ab*0.5_dp*dta_drho
      dwab_dtaua = dwdt_ab*0.5_dp*dta_dtau
      dwab_drhob = dwdt_ab*0.5_dp*dtb_drho
      dwab_dtaub = dwdt_ab*0.5_dp*dtb_dtau

      du_ab_ds2ab = gamma_cos/(1.0_dp + gamma_cos*s2_ab)**2
      duab_drhoa = du_ab_ds2ab*0.5_dp*ds2a_drho
      duab_dsaa = du_ab_ds2ab*0.5_dp*ds2a_dsigma
      duab_drhob = du_ab_ds2ab*0.5_dp*ds2b_drho
      duab_dsbb = du_ab_ds2ab*0.5_dp*ds2b_dsigma

      eps = ex_a + ex_b + css_a + css_b + e_os*g_cos

      vrho_a = dexa_drho + dcssa_drho + dva_os*g_cos + e_os*(dgcos_dw*dwab_drhoa + &
         dgcos_du*duab_drhoa)
      vrho_b = dexb_drho + dcssb_drho + dvb_os*g_cos + e_os*(dgcos_dw*dwab_drhob + &
         dgcos_du*duab_drhob)
      vsigma_aa = dexa_dsigma + dcssa_dsigma + e_os*dgcos_du*duab_dsaa
      vsigma_bb = dexb_dsigma + dcssb_dsigma + e_os*dgcos_du*duab_dsbb
      vsigma_ab = 0.0_dp
      vtau_a = dexa_dtau + dcssa_dtau + e_os*dgcos_dw*dwab_dtaua
      vtau_b = dexb_dtau + dcssb_dtau + e_os*dgcos_dw*dwab_dtaub
   end subroutine wb97m_v_core

   pure subroutine exchange_spin(rho, sigma, tau, ex, dex_drho, dex_dsigma, dex_dtau, &
      t, dt_drho, dt_dtau, s2, ds2_drho, ds2_dsigma)
      !!
      !! One spin's SR-mGGA exchange energy density (Eqs. 9-15) and its rho/
      !! sigma/tau derivatives, plus t_sigma, s2_sigma and their rho/sigma/tau
      !! derivatives for the caller to reuse building w_ab, s2_ab (css/cos
      !! share the same t_sigma and s2_sigma terco's exchange needs; only the
      !! GGA ingredient's gamma differs per use).
      !!
      !$acc routine seq
      real(dp), intent(in) :: rho, sigma, tau
      real(dp), intent(out) :: ex, dex_drho, dex_dsigma, dex_dtau
      real(dp), intent(out) :: t, dt_drho, dt_dtau, s2, ds2_drho, ds2_dsigma
      real(dp) :: rho13, rho43, kf, a, fx, dfx_da, e_ueg, de_ueg, h, dh_drho
      real(dp) :: tau_ueg, w, dw_dt, dw_drho, dw_dtau, u, du_ds2, du_drho, du_dsigma
      real(dp) :: gx, dgx_dw, dgx_du

      rho13 = xc_cbrt(rho)
      rho43 = rho*rho13  ! rho^(4/3)
      kf = xc_cbrt(6.0_dp*m_pi*m_pi*rho)
      a = omega_sr/kf
      call sr_attenuation(a, fx, dfx_da)
      e_ueg = -c_ueg*rho43
      de_ueg = -c_ueg*(4.0_dp/3.0_dp)*rho13
      h = e_ueg*fx
      dh_drho = de_ueg*fx + e_ueg*dfx_da*(-a/(3.0_dp*rho))

      tau_ueg = c_tau_ueg*rho*rho13*rho13  ! rho^(5/3) = rho * rho^(2/3)
      t = tau_ueg/tau
      dt_drho = (5.0_dp/3.0_dp)*tau_ueg/(rho*tau)
      dt_dtau = -t/tau
      w = (t - 1.0_dp)/(t + 1.0_dp)
      dw_dt = 2.0_dp/(t + 1.0_dp)**2
      dw_drho = dw_dt*dt_drho
      dw_dtau = dw_dt*dt_dtau

      s2 = sigma/(rho43*rho43)  ! rho^(8/3) = (rho^(4/3))^2
      ds2_drho = -(8.0_dp/3.0_dp)*s2/rho
      ds2_dsigma = 1.0_dp/(rho43*rho43)
      u = gamma_x*s2/(1.0_dp + gamma_x*s2)
      du_ds2 = gamma_x/(1.0_dp + gamma_x*s2)**2
      du_drho = du_ds2*ds2_drho
      du_dsigma = du_ds2*ds2_dsigma

      gx = c_x00 + c_x10*w + c_x01*u
      dgx_dw = c_x10
      dgx_du = c_x01

      ex = h*gx
      dex_drho = dh_drho*gx + h*(dgx_dw*dw_drho + dgx_du*du_drho)
      dex_dsigma = h*dgx_du*du_dsigma
      dex_dtau = h*dgx_dw*dw_dtau
   end subroutine exchange_spin

   pure subroutine sr_attenuation(a, fx, dfx_da)
      !!
      !! F_x(a), Eq. 11, and its derivative (hand-differentiated, checked by finite differences).
      !! The closed form is exact in double precision up to a ~ 4. Beyond that its two O(a^3)
      !! terms cancel to leave O(1/a^2). At a = 450 that costs about 11 digits, which showed up as
      !! a 70% miss in vtau/vsigma against libxc. sr_attenuation_large_a therefore uses the
      !! Taylor series in x = 1/a (to x^14), accurate to 1e-14 relative for a > 4, which is
      !! where the switch happens.
      !!
      !$acc routine seq
      real(dp), intent(in) :: a
      real(dp), intent(out) :: fx, dfx_da
      real(dp) :: inv_a, erf_term, exp_term, g, gprime

      if (a > 4.0_dp) then
         call sr_attenuation_large_a(a, fx, dfx_da)
         return
      end if
      inv_a = 1.0_dp/a
      erf_term = xc_erf(inv_a)
      exp_term = exp(-inv_a*inv_a)
      g = 2.0_dp*sqrt(m_pi)*erf_term - 3.0_dp*a + a**3 + (2.0_dp*a - a**3)*exp_term
      fx = 1.0_dp - (2.0_dp/3.0_dp)*a*g
      gprime = 2.0_dp*sqrt(m_pi)*erf_term - 6.0_dp*a + 4.0_dp*a**3 + &
         (2.0_dp*a - 4.0_dp*a**3)*exp_term
      dfx_da = -(2.0_dp/3.0_dp)*gprime
   end subroutine sr_attenuation

   pure subroutine sr_attenuation_large_a(a, fx, dfx_da)
      !!
      !! F_x(1/x) = x^2/9 - x^4/60 + x^6/420 - x^8/3240 + x^10/27720
      !!            - x^12/262080 + x^14/2721600
      !! dF_x/da(1/x) = -2x^3/9 + x^5/15 - x^7/70 + x^9/405 - x^11/2772
      !!                + x^13/21840 - x^15/194400
      !! (x = 1/a), from sympy's `series` of this module's own closed form
      !! around x = 0 -- not a different functional, the same F_x(a) written
      !! in the variable where it is well behaved.
      !!
      !$acc routine seq
      real(dp), intent(in) :: a
      real(dp), intent(out) :: fx, dfx_da
      real(dp) :: x, x2

      x = 1.0_dp/a
      x2 = x*x
      fx = x2*(1.0_dp/9.0_dp + x2*(-1.0_dp/60.0_dp + x2*(1.0_dp/420.0_dp + &
         x2*(-1.0_dp/3240.0_dp + x2*(1.0_dp/27720.0_dp + x2*(-1.0_dp/262080.0_dp + &
         x2/2721600.0_dp))))))
      dfx_da = x2*x*(-2.0_dp/9.0_dp + x2*(1.0_dp/15.0_dp + x2*(-1.0_dp/70.0_dp + &
         x2*(1.0_dp/405.0_dp + x2*(-1.0_dp/2772.0_dp + x2*(1.0_dp/21840.0_dp - &
         x2/194400.0_dp))))))
   end subroutine sr_attenuation_large_a

   pure subroutine css_term(e_css, dec_drho, t, dt_drho, dt_dtau, s2, ds2_drho, ds2_dsigma, &
      e, de_drho, de_dsigma, de_dtau)
      !!
      !! One spin's same-spin correlation energy density and derivatives
      !! (Eqs. 21-24): e_css*g_css(w,u), with e_css = rho_sigma*eps_c^PW92
      !! (rho_sigma,0) and its own rho-derivative (dec_drho) handed in by the
      !! caller (from pw91_lda_mod_exc_vxc_polar at the other spin's density
      !! zero), and w, s2 (hence t, its own derivatives) shared with exchange.
      !!
      !$acc routine seq
      real(dp), intent(in) :: e_css, dec_drho
      real(dp), intent(in) :: t, dt_drho, dt_dtau, s2, ds2_drho, ds2_dsigma
      real(dp), intent(out) :: e, de_drho, de_dsigma, de_dtau
      real(dp) :: w, dw_dt, dw_drho, dw_dtau, u, du_ds2, du_drho, du_dsigma
      real(dp) :: g, dg_dw, dg_du

      w = (t - 1.0_dp)/(t + 1.0_dp)
      dw_dt = 2.0_dp/(t + 1.0_dp)**2
      dw_drho = dw_dt*dt_drho
      dw_dtau = dw_dt*dt_dtau

      u = gamma_css*s2/(1.0_dp + gamma_css*s2)
      du_ds2 = gamma_css/(1.0_dp + gamma_css*s2)**2
      du_drho = du_ds2*ds2_drho
      du_dsigma = du_ds2*ds2_dsigma

      g = c_css00 + c_css10*w + c_css20*w**2 + c_css43*w**4*u**3 + c_css04*u**4
      dg_dw = c_css10 + 2.0_dp*c_css20*w + 4.0_dp*c_css43*w**3*u**3
      dg_du = 3.0_dp*c_css43*w**4*u**2 + 4.0_dp*c_css04*u**3

      e = e_css*g
      de_drho = dec_drho*g + e_css*(dg_dw*dw_drho + dg_du*du_drho)
      de_dsigma = e_css*dg_du*du_dsigma
      de_dtau = e_css*dg_dw*dw_dtau
   end subroutine css_term

   pure subroutine wb97m_v_xc_vxc_fxc_polar(rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, &
      tau_a, tau_b, vrho_a, vrho_b, vsigma_aa, vsigma_ab, vsigma_bb, vtau_a, vtau_b, &
      v2rho2_aa, v2rho2_ab, v2rho2_bb, &
      v2rhosigma_a_aa, v2rhosigma_a_ab, v2rhosigma_a_bb, &
      v2rhosigma_b_aa, v2rhosigma_b_ab, v2rhosigma_b_bb, &
      v2rhotau_a_a, v2rhotau_a_b, v2rhotau_b_a, v2rhotau_b_b, &
      v2sigma2_aa_aa, v2sigma2_aa_ab, v2sigma2_aa_bb, v2sigma2_ab_ab, v2sigma2_ab_bb, v2sigma2_bb_bb, &
      v2sigmatau_aa_a, v2sigmatau_aa_b, v2sigmatau_ab_a, v2sigmatau_ab_b, v2sigmatau_bb_a, v2sigmatau_bb_b, &
      v2tau2_aa, v2tau2_ab, v2tau2_bb)
      !! First and second derivatives of rho eps. sigma_ab is not read, and its derivatives are zero.
      !$acc routine seq
      real(dp), intent(in) :: rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, tau_b
      real(dp), intent(out) :: vrho_a, vrho_b, vsigma_aa, vsigma_ab, vsigma_bb, vtau_a, vtau_b
      real(dp), intent(out) :: v2rho2_aa, v2rho2_ab, v2rho2_bb
      real(dp), intent(out) :: v2rhosigma_a_aa, v2rhosigma_a_ab, v2rhosigma_a_bb
      real(dp), intent(out) :: v2rhosigma_b_aa, v2rhosigma_b_ab, v2rhosigma_b_bb
      real(dp), intent(out) :: v2rhotau_a_a, v2rhotau_a_b, v2rhotau_b_a, v2rhotau_b_b
      real(dp), intent(out) :: v2sigma2_aa_aa, v2sigma2_aa_ab, v2sigma2_aa_bb
      real(dp), intent(out) :: v2sigma2_ab_ab, v2sigma2_ab_bb, v2sigma2_bb_bb
      real(dp), intent(out) :: v2sigmatau_aa_a, v2sigmatau_aa_b, v2sigmatau_ab_a, v2sigmatau_ab_b
      real(dp), intent(out) :: v2sigmatau_bb_a, v2sigmatau_bb_b
      real(dp), intent(out) :: v2tau2_aa, v2tau2_ab, v2tau2_bb
      real(dp) :: v(NV), h(NV, NV)
      v = 0.0_dp
      h = 0.0_dp
      ! The thresholds of wb97m_v_xc_exc_vxc_polar.
      if (rho_a + rho_b > dens_tol) then
         call wb97m_v_second(max(rho_a, floor_rho), max(rho_b, floor_rho), max(sigma_aa, floor_sigma), &
            max(sigma_bb, floor_sigma), max(tau_a, floor_tau), max(tau_b, floor_tau), v, h)
      end if
      vrho_a = v(1)
      vrho_b = v(2)
      vsigma_aa = v(3)
      vsigma_ab = 0.0_dp
      vsigma_bb = v(4)
      vtau_a = v(5)
      vtau_b = v(6)
      v2rho2_aa = h(1, 1)
      v2rho2_ab = h(1, 2)
      v2rho2_bb = h(2, 2)
      v2rhosigma_a_aa = h(1, 3)
      v2rhosigma_a_ab = 0.0_dp
      v2rhosigma_a_bb = h(1, 4)
      v2rhosigma_b_aa = h(2, 3)
      v2rhosigma_b_ab = 0.0_dp
      v2rhosigma_b_bb = h(2, 4)
      v2rhotau_a_a = h(1, 5)
      v2rhotau_a_b = h(1, 6)
      v2rhotau_b_a = h(2, 5)
      v2rhotau_b_b = h(2, 6)
      v2sigma2_aa_aa = h(3, 3)
      v2sigma2_aa_ab = 0.0_dp
      v2sigma2_aa_bb = h(3, 4)
      v2sigma2_ab_ab = 0.0_dp
      v2sigma2_ab_bb = 0.0_dp
      v2sigma2_bb_bb = h(4, 4)
      v2sigmatau_aa_a = h(3, 5)
      v2sigmatau_aa_b = h(3, 6)
      v2sigmatau_ab_a = 0.0_dp
      v2sigmatau_ab_b = 0.0_dp
      v2sigmatau_bb_a = h(4, 5)
      v2sigmatau_bb_b = h(4, 6)
      v2tau2_aa = h(5, 5)
      v2tau2_ab = h(5, 6)
      v2tau2_bb = h(6, 6)
   end subroutine wb97m_v_xc_vxc_fxc_polar

   pure subroutine wb97m_v_second(rho_a, rho_b, sigma_aa, sigma_bb, tau_a, tau_b, v, h)
      !! v and h: the gradient and the Hessian of the energy density in the NV variables.
      !$acc routine seq
      real(dp), intent(in) :: rho_a, rho_b, sigma_aa, sigma_bb, tau_a, tau_b
      real(dp), intent(inout) :: v(NV), h(NV, NV)
      real(dp) :: rho(2), sigma(2), tau(2)
      real(dp) :: t(2), t1(NV, 2), t2(NV, NV, 2), s(2), s1(NV, 2), s2(NV, NV, 2)
      real(dp) :: tav1(NV), tav2(NV, NV), sav1(NV), sav2(NV, NV), p1(NV), p2(NV, NV), pos1(NV), pos2(NV, NV)
      real(dp) :: tav, sav, p, pos
      real(dp) :: eps, va, vb, faa, fab, fbb, fx, fx1, fx2, a, e, e1, e2
      real(dp) :: vs, vo, fs, r13
      integer :: k, i, j
      rho(1) = rho_a
      rho(2) = rho_b
      sigma(1) = sigma_aa
      sigma(2) = sigma_bb
      tau(1) = tau_a
      tau(2) = tau_b
      t1 = 0.0_dp
      t2 = 0.0_dp
      s1 = 0.0_dp
      s2 = 0.0_dp
      pos1 = 0.0_dp
      pos2 = 0.0_dp
      call pw91_lda_mod_exc_vxc_polar(rho(1), rho(2), eps, va, vb)
      call pw91_lda_mod_vxc_fxc_polar(rho(1), rho(2), va, vb, faa, fab, fbb)
      pos = (rho(1) + rho(2))*eps
      pos1(1) = va
      pos1(2) = vb
      pos2(1, 1) = faa
      pos2(1, 2) = fab
      pos2(2, 1) = fab
      pos2(2, 2) = fbb
      do k = 1, 2
         ! t = c rho^(5/3)/tau and s2 = sigma rho^(-8/3) of spin k.
         i = 2 + k
         j = 4 + k
         r13 = xc_cbrt(rho(k))
         t(k) = c_tau_ueg*rho(k)*r13*r13/tau(k)
         t1(k, k) = (5.0_dp/3.0_dp)*t(k)/rho(k)
         t1(j, k) = -t(k)/tau(k)
         t2(k, k, k) = (2.0_dp/3.0_dp)*t1(k, k)/rho(k)
         t2(k, j, k) = -t1(k, k)/tau(k)
         t2(j, k, k) = t2(k, j, k)
         t2(j, j, k) = -2.0_dp*t1(j, k)/tau(k)
         s1(i, k) = 1.0_dp/(rho(k)*r13)**2
         s(k) = sigma(k)*s1(i, k)
         s1(k, k) = -(8.0_dp/3.0_dp)*s(k)/rho(k)
         s2(k, k, k) = -(11.0_dp/3.0_dp)*s1(k, k)/rho(k)
         s2(k, i, k) = -(8.0_dp/3.0_dp)*s1(i, k)/rho(k)
         s2(i, k, k) = s2(k, i, k)
         ! Exchange: P = e_x^UEG F_x(a), a = omega/k_F ~ rho^(-1/3).
         a = omega_sr/xc_cbrt(6.0_dp*m_pi*m_pi*rho(k))
         call sr_attenuation(a, fx, fx1)
         fx2 = sr_attenuation_second(a)
         e = -c_ueg*rho(k)*r13
         e1 = (4.0_dp/3.0_dp)*e/rho(k)
         e2 = (1.0_dp/3.0_dp)*e1/rho(k)
         p1 = 0.0_dp
         p2 = 0.0_dp
         p = e*fx
         p1(k) = e1*fx - e*fx1*a/(3.0_dp*rho(k))
         p2(k, k) = e2*fx - 2.0_dp*e1*fx1*a/(3.0_dp*rho(k)) &
                    + e*(fx2*a*a + 4.0_dp*fx1*a)/(9.0_dp*rho(k)**2)
         call product_second(1, gamma_x, p, p1, p2, t(k), t1(:, k), t2(:, :, k), s(k), s1(:, k), s2(:, :, k), v, h)
         ! Same-spin correlation: P = the PW92 energy of this spin alone.
         if (k == 1) then
            call pw91_lda_mod_exc_vxc_polar(rho(k), 0.0_dp, eps, vs, vo)
            call pw91_lda_mod_vxc_fxc_polar(rho(k), 0.0_dp, vs, vo, fs, fab, fbb)
         else
            call pw91_lda_mod_exc_vxc_polar(0.0_dp, rho(k), eps, vo, vs)
            call pw91_lda_mod_vxc_fxc_polar(0.0_dp, rho(k), vo, vs, fbb, fab, fs)
         end if
         p = rho(k)*eps
         p1(k) = vs
         p2(k, k) = fs
         call product_second(2, gamma_css, p, p1, p2, t(k), t1(:, k), t2(:, :, k), s(k), s1(:, k), s2(:, :, k), v, h)
         pos = pos - p
         pos1(k) = pos1(k) - vs
         pos2(k, k) = pos2(k, k) - fs
      end do
      ! Opposite-spin correlation, on the averages of t and s2.
      tav = 0.5_dp*(t(1) + t(2))
      sav = 0.5_dp*(s(1) + s(2))
      do i = 1, NV
         tav1(i) = 0.5_dp*(t1(i, 1) + t1(i, 2))
         sav1(i) = 0.5_dp*(s1(i, 1) + s1(i, 2))
         do j = 1, NV
            tav2(j, i) = 0.5_dp*(t2(j, i, 1) + t2(j, i, 2))
            sav2(j, i) = 0.5_dp*(s2(j, i, 1) + s2(j, i, 2))
         end do
      end do
      call product_second(3, gamma_cos, pos, pos1, pos2, tav, tav1, tav2, sav, sav1, sav2, v, h)
   end subroutine wb97m_v_second

   pure subroutine product_second(term, gamma, p, p1, p2, t, t1, t2, s, s1, s2, v, h)
      !! Adds the gradient and the Hessian of p g(w(t), u(s)) from those of p, t and s, with
      !! w = (t - 1)/(t + 1), u = gamma s/(1 + gamma s) and g the power series of `term`:
      !! 1 exchange, 2 same-spin, 3 opposite-spin.
      !$acc routine seq
      integer, intent(in) :: term
      real(dp), intent(in) :: gamma, p, t, s
      real(dp), intent(in) :: p1(NV), p2(NV, NV), t1(NV), t2(NV, NV), s1(NV), s2(NV, NV)
      real(dp), intent(inout) :: v(NV), h(NV, NV)
      real(dp) :: w, w1, w2, u, u1, u2, g, gw, gu, gww, gwu, guu, gt, gs, gtt, gts, gss, gi, gj
      integer :: i, j
      w = (t - 1.0_dp)/(t + 1.0_dp)
      w1 = 2.0_dp/(t + 1.0_dp)**2
      w2 = -2.0_dp*w1/(t + 1.0_dp)
      u = gamma*s/(1.0_dp + gamma*s)
      u1 = gamma/(1.0_dp + gamma*s)**2
      u2 = -2.0_dp*gamma*u1/(1.0_dp + gamma*s)
      if (term == 1) then
         g = c_x00 + c_x10*w + c_x01*u
         gw = c_x10
         gu = c_x01
         gww = 0.0_dp
         gwu = 0.0_dp
         guu = 0.0_dp
      else if (term == 2) then
         g = c_css00 + c_css10*w + c_css20*w**2 + c_css43*w**4*u**3 + c_css04*u**4
         gw = c_css10 + 2.0_dp*c_css20*w + 4.0_dp*c_css43*w**3*u**3
         gu = 3.0_dp*c_css43*w**4*u**2 + 4.0_dp*c_css04*u**3
         gww = 2.0_dp*c_css20 + 12.0_dp*c_css43*w**2*u**3
         gwu = 12.0_dp*c_css43*w**3*u**2
         guu = 6.0_dp*c_css43*w**4*u + 12.0_dp*c_css04*u**2
      else
         g = c_cos00 + c_cos10*w + c_cos20*w**2 + c_cos60*w**6 + (c_cos21*w**2 + c_cos61*w**6)*u
         gw = c_cos10 + 2.0_dp*c_cos20*w + 6.0_dp*c_cos60*w**5 + (2.0_dp*c_cos21*w + 6.0_dp*c_cos61*w**5)*u
         gu = c_cos21*w**2 + c_cos61*w**6
         gww = 2.0_dp*c_cos20 + 30.0_dp*c_cos60*w**4 + (2.0_dp*c_cos21 + 30.0_dp*c_cos61*w**4)*u
         gwu = 2.0_dp*c_cos21*w + 6.0_dp*c_cos61*w**5
         guu = 0.0_dp
      end if
      gt = gw*w1
      gs = gu*u1
      gtt = gww*w1*w1 + gw*w2
      gts = gwu*w1*u1
      gss = guu*u1*u1 + gu*u2
      do j = 1, NV
         gj = gt*t1(j) + gs*s1(j)
         v(j) = v(j) + p1(j)*g + p*gj
         do i = 1, NV
            gi = gt*t1(i) + gs*s1(i)
            h(i, j) = h(i, j) + p2(i, j)*g + p1(i)*gj + p1(j)*gi &
                      + p*(gtt*t1(i)*t1(j) + gts*(t1(i)*s1(j) + s1(i)*t1(j)) + gss*s1(i)*s1(j) &
                           + gt*t2(i, j) + gs*s2(i, j))
         end do
      end do
   end subroutine product_second

   pure real(dp) function sr_attenuation_second(a) result(d2)
      !! F_x''(a), the derivative of sr_attenuation's dfx_da, switched to the series where it is.
      !$acc routine seq
      real(dp), intent(in) :: a
      real(dp) :: x2
      if (a > 4.0_dp) then
         x2 = 1.0_dp/(a*a)
         d2 = x2*x2*(2.0_dp/3.0_dp + x2*(-1.0_dp/3.0_dp + x2*(1.0_dp/10.0_dp + x2*(-1.0_dp/45.0_dp + &
              x2*(1.0_dp/252.0_dp + x2*(-1.0_dp/1680.0_dp + x2/12960.0_dp))))))
      else
         d2 = (4.0_dp - 8.0_dp*a*a) + (4.0_dp + 8.0_dp*a*a)*exp(-1.0_dp/(a*a))
      end if
   end function sr_attenuation_second

end module trc_xc_wb97m_v_xc
