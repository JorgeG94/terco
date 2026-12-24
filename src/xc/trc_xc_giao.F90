! The exchange-correlation matrix differentiated through the gauge factor
#include "inc/trc_dc_index.inc"
module trc_xc_giao
   !!
   !! What a Kohn-Sham reference adds to the first-order Fock matrix of a magnetic field over
   !! gauge-including orbitals. The density is unchanged to first order (its response is
   !! antisymmetric), so only the functions' own gauge factors contribute:
   !!
   !!    G(V_xc)^x_ij = int v_rho G_x chi_i chi_j + g . grad(G_x chi_i chi_j),
   !!    G = (1/2)(R_i - R_j) x r,   g = 2 v_sigma grad rho,
   !!
   !! LDA and GGA, the integral pyscf.prop.nmr.rks's get_vxc_giao forms with two extra
   !! collocations. Here the pair's factor is taken out of the integral instead,
   !!
   !!    G(V_xc)^x_ij = (1/2) eps_xab (R_i - R_j)_a W^b_ij,
   !!    W^b_ij = int (v_rho r_b + g_b) chi_i chi_j + r_b g . grad(chi_i chi_j),
   !!
   !! and W^b is an ordinary exchange-correlation matrix with v_rho replaced by v_rho r_b + g_b
   !! and g by r_b g: three right-hand sides on trc_xc's batches, collocated once.
   !!
   use pic_types, only: dp, int64
   use trc_basis_types, only: trc_basis_t
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_eval_point, XC_MAX_KERNELS
   use trc_xc, only: XC_BUDGET, XC_RHO_TOL, XC_NP_PAD, XC_NL_PAD, xc_sort_by_shape, xc_screen, xc_zero, &
                     xc_collocate, xc_gather, xc_resp_scatter_many
   implicit none
   private
   public :: trc_xc_giao_rks

   integer, parameter :: NMOM = 3
   !! The three Cartesian moments W^b.

contains

   subroutine trc_xc_giao_rks(b, xg, func, dmat, scale, hmat, la, budget)
      !! hmat += scale G(V_xc[D]) for a closed-shell total density D; (nao, nao, 3), last index
      !! the field direction. `b`, `xg`, `dmat` and `hmat` are on the device. The functional is
      !! LDA or GGA, its own exact exchange not included.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: scale
      real(dp), intent(in) :: dmat(b%nao, b%nao)
      real(dp), intent(inout) :: hmat(b%nao, b%nao, NMOM)
      type(trc_linalg_t), intent(inout) :: la
      integer(int64), intent(in), optional :: budget
      !! Doubles in one chunk's basis values, as trc_xc_options_t's.

      integer(int64) :: cap, need, nchi
      type(trc_gemm_batch_t) :: xgemm, vgemm
      integer :: b0, b1, ib, nloc, npb, npairs, k, nb, k0, k1, nwork, x, i
      integer, allocatable :: c_off(:), npp(:), nlp(:), active(:), ord(:), pb_off(:), wk_off(:)
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), zt(:, :), dloc(:, :), vloc(:, :), wmat(:, :, :), ao_r(:, :)
      integer  :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)

      if (xg%npts == 0) return
      cap = XC_BUDGET
      if (present(budget)) cap = max(budget, 1_int64)
      kid = func%kid
      coef = func%coef
      allocate (c_off(xg%nbatch + 1), npp(xg%nbatch), nlp(xg%nbatch), active(xg%nbatch))
      allocate (wmat(b%nao, b%nao, NMOM), ao_r(3, b%nao))
      do i = 1, b%nshell
         do k = 0, (b%sh_l(i) + 1)*(b%sh_l(i) + 2)/2 - 1
            ao_r(:, b%sh_ao(i) + k) = b%sh_r(:, i)
         end do
      end do
      active = 1
      !$acc enter data copyin(active, kid, coef, ao_r) create(npp, nlp, wmat)
      call zero_moments(b%nao*b%nao*NMOM, wmat)
      call xc_screen(xg%nbatch, 1, b%nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, xg%b_amax, XC_RHO_TOL, active)
      !$acc update self(active)
      do ib = 1, xg%nbatch
         nloc = (xg%b_aooff(ib + 1) - xg%b_aooff(ib))*active(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc update device(npp, nlp)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = b0 + k - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            c_off(ib) = int(need)
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))*active(ib)
            wk_off(k + 1) = nwork
         end do
         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, 1), zt(nchi, NMOM))
         allocate (dloc(max(npairs, 1), 1), vloc(max(npairs, 1), NMOM))
         !$acc enter data create(chi, gchi, xt, zt, dloc, vloc) copyin(c_off, ord, pb_off, wk_off)
         ! The padding feeds the GEMMs, so it must be zero.
         call xc_zero(nchi, NMOM, chi, zt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, 1, b%nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         ! X = chi D, one strided-batched GEMM per run of equal shape.
         k0 = 1
         do while (k0 <= nb)
            k1 = shape_run(k0, nb, ord, npp, nlp)
            ib = ord(k0)
            if (nlp(ib) > 0) then
               xgemm = trc_gemm_batch(npp(ib), nlp(ib), nlp(ib), k1 - k0 + 1)
               call la%gemm_batched(xgemm, chi(c_off(ib) + 1), dloc(pb_off(k0) + 1, 1), xt(c_off(ib) + 1, 1))
            end if
            k0 = k1 + 1
         end do
         call moment_points(xg%b_off(b1 + 1) - xg%b_off(b0), xg%b_off(b0), xg%npts, xg%r, xg%w, xg%batch_of, xg%b_off, &
                            xg%b_aooff, c_off, npp, active, xg%nbatch, func%nk, kid, coef, nchi, chi, gchi, xt, zt)
         k0 = 1
         do while (k0 <= nb)
            k1 = shape_run(k0, nb, ord, npp, nlp)
            ib = ord(k0)
            if (nlp(ib) > 0) then
               vgemm = trc_gemm_batch(nlp(ib), nlp(ib), npp(ib), k1 - k0 + 1, transa="T")
               do x = 1, NMOM
                  call la%gemm_batched(vgemm, chi(c_off(ib) + 1), zt(c_off(ib) + 1, x), vloc(pb_off(k0) + 1, x))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_resp_scatter_many(npairs, nb, NMOM, 1, NMOM, ord, pb_off, b%nao, wmat, xg%b_aooff, size(xg%b_ao), &
                                   xg%b_ao, nlp, xg%nbatch, vloc)
         !$acc exit data delete(chi, gchi, xt, zt, dloc, vloc, c_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, zt, dloc, vloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      call add_gauge(b%nao, ao_r, scale, wmat, hmat)
      !$acc exit data delete(active, kid, coef, ao_r, npp, nlp, wmat)
   end subroutine trc_xc_giao_rks

   pure integer function shape_run(k0, nb, ord, npp, nlp) result(k1)
      !! The last batch of the run of equal padded shape that starts at k0.
      integer, intent(in) :: k0, nb
      integer, intent(in) :: ord(nb), npp(:), nlp(:)
      k1 = k0
      do while (k1 < nb)
         if (npp(ord(k1 + 1)) /= npp(ord(k0)) .or. nlp(ord(k1 + 1)) /= nlp(ord(k0))) exit
         k1 = k1 + 1
      end do
   end function shape_run

   subroutine zero_moments(n, a)
      integer,  intent(in) :: n
      real(dp), intent(inout) :: a(n)
      integer :: i
      do concurrent(i=1:n)
         a(i) = 0.0_dp
      end do
   end subroutine zero_moments

   subroutine add_gauge(nao, ao_r, scale, wmat, hmat)
      !! hmat^x_ij += (scale/2) eps_xab (R_i - R_j)_a W^b_ij.
      integer,  intent(in) :: nao
      real(dp), intent(in) :: scale
      real(dp), intent(in) :: ao_r(3, nao), wmat(nao, nao, NMOM)
      real(dp), intent(inout) :: hmat(nao, nao, NMOM)
      integer  :: t, i, j
      real(dp) :: ux, uy, uz
      do concurrent(t=0:nao*nao - 1) local(i, j, ux, uy, uz)
         j = t/nao + 1
         i = t - (j - 1)*nao + 1
         ux = 0.5_dp*scale*(ao_r(1, i) - ao_r(1, j))
         uy = 0.5_dp*scale*(ao_r(2, i) - ao_r(2, j))
         uz = 0.5_dp*scale*(ao_r(3, i) - ao_r(3, j))
         hmat(i, j, 1) = hmat(i, j, 1) + uy*wmat(i, j, 3) - uz*wmat(i, j, 2)
         hmat(i, j, 2) = hmat(i, j, 2) + uz*wmat(i, j, 1) - ux*wmat(i, j, 3)
         hmat(i, j, 3) = hmat(i, j, 3) + ux*wmat(i, j, 2) - uy*wmat(i, j, 1)
      end do
   end subroutine add_gauge

   subroutine moment_points(np, p0, npts, r, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                            nk, kid, coef, nchi, chi, gchi, xt, zt)
      integer,  intent(in) :: np, p0, npts, nbatch, nk
      real(dp), intent(in) :: r(3, npts), w(npts)
      integer,  intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer,  intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: zt(nchi, NMOM)
      integer :: g
      do concurrent(g=1:np)
         call moment_point(p0 + g - 1, npts, r, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                           nk, kid, coef, nchi, chi, gchi, xt, zt)
      end do
   end subroutine moment_points

   pure subroutine moment_point(gg, npts, r, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                nk, kid, coef, nchi, chi, gchi, xt, zt)
      !! One grid point: rho and its gradient from X = chi D, the potential, and its row of
      !! Z^b, for which chi^T Z^b plus the transpose is W^b.
      !$acc routine seq
      integer,  intent(in) :: gg, npts, nbatch, nk
      real(dp), intent(in) :: r(3, npts), w(npts)
      integer,  intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer,  intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: zt(nchi, NMOM)
      integer  :: ib, nloc, off, u, i, m
      real(dp) :: rho, gx, gy, gz, eps, vrho, vsigma, slope, value
      real(dp) :: g(3)
      ib = batch_of(gg)
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      gx = 0.0_dp
      gy = 0.0_dp
      gz = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*npp(ib)
         rho = rho + xt(i, 1)*chi(i)
         gx = gx + 2.0_dp*xt(i, 1)*gchi(i, 1)
         gy = gy + 2.0_dp*xt(i, 1)*gchi(i, 2)
         gz = gz + 2.0_dp*xt(i, 1)*gchi(i, 3)
      end do
      call xc_eval_point(nk, kid, coef, rho, gx*gx + gy*gy + gz*gz, eps, vrho, vsigma)
      vrho = w(gg)*vrho
      g(1) = 2.0_dp*w(gg)*vsigma*gx
      g(2) = 2.0_dp*w(gg)*vsigma*gy
      g(3) = 2.0_dp*w(gg)*vsigma*gz
      do u = 1, nloc
         i = off + (u - 1)*npp(ib)
         value = chi(i)
         slope = 0.5_dp*vrho*value + g(1)*gchi(i, 1) + g(2)*gchi(i, 2) + g(3)*gchi(i, 3)
         do m = 1, NMOM
            zt(i, m) = r(m, gg)*slope + 0.5_dp*g(m)*value
         end do
      end do
   end subroutine moment_point

end module trc_xc_giao
