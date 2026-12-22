!
! The ECP Hessian's task kernels, INCLUDEd after trc_ecp_block.inc by the modules trc_ecp_hess_f, _g
! and _h, one per pair of block sizes (inc/trc_ecp_block_sizes.inc). A task is a (bra shell, ket shell,
! ECP atom) triple; bra and ket are real or derivative shells (trc_ecp_hess_types).
!
! With <i|U|j> of an ECP on atom C moving with v_i = [atom of i] - [C] (translational invariance), the
! second derivative of D.U is the sum over ordered pairs of
!    v_i v_i^T <dd i|U|j> + v_j v_j^T <i|U|dd j> + v_i v_j^T <d i|U|d j> + v_j v_i^T <d j|U|d i>^T.
! The kernels write half of it (H = h + h^T): v_i v_i^T <dd i|U|j> over ordered pairs, and
! v_i v_j^T <d i|U|d j> over the unordered ones, twice off the diagonal.
!
   pure subroutine ecp_hess_block(gctr, failed, ish, jsh, atm_id, g0, g1, ci, cj, ngroup, grp_l, &
                                  nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, natm, at_r, &
                                  rs, ws, ur, ncol, off, nx, x)
      !! `ecp_atom_block` over trc_ecp_hess_cache_t's packed columns.
      !$acc routine seq
      integer, intent(in) :: ish, jsh, atm_id, g0, g1, ci, cj, ngroup, nshell, maxnp, natm, ncol
      integer, intent(in) :: grp_l(ngroup), sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), at_r(3, natm)
      real(dp), intent(in) :: rs(0:ECP_NRS - 1), ws(0:ECP_NRS - 1), ur(0:ECP_NRS - 1, ngroup)
      integer(int64), intent(in) :: off(ncol), nx
      real(dp), intent(in) :: x(nx)
      real(dp), intent(out) :: gctr(NFBRA, NFKET)
      integer, intent(out) :: failed

      real(dp) :: ri(3), rj(3), rc(3)
      integer :: li, lj, npi, npj, g, lc, one_failed
      integer(int64) :: oi, oj

      li = sh_l(ish)
      lj = sh_l(jsh)
      npi = sh_np(ish)
      npj = sh_np(jsh)
      ri = sh_r(:, ish)
      rj = sh_r(:, jsh)
      rc = at_r(:, atm_id)
      gctr = 0.0_dp
      failed = 0
      do g = g0, g1
         oi = off(ci + g - g0) + 1
         oj = off(cj + g - g0) + 1
         lc = grp_l(g)
         if (lc == -1) then
            call ecp_type1_item(gctr, li, lj, npi, npj, sh_e(1:npi, ish), sh_c(1:npi, ish), &
                                sh_e(1:npj, jsh), sh_c(1:npj, jsh), ri, rj, rc, rs, ws, ur(:, g), &
                                x(oi), x(oj), one_failed)
         else
            call ecp_type2_item(gctr, li, lj, lc, rs, ws, ur(:, g), x(oi), x(oj), &
                                x(oi + ECP_NRS*(li + lc + 1)), x(oj + ECP_NRS*(lj + lc + 1)), one_failed)
         end if
         failed = max(failed, one_failed)
      end do
   end subroutine ecp_hess_block

   pure subroutine second_item(ish, jsh, atm_id, g0, g1, ci, cj, ngroup, grp_l, &
                               nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, natm, at_r, &
                               rs, ws, ur, ncol, off, nx, x, order, at, nf, ao, coef, weight, &
                               nao, density, hess, failed)
      !! One task's second derivatives, contracted with the density into its own numbers and added to
      !! the blocks of its atoms.
      !$acc routine seq
      integer, intent(in) :: ish, jsh, atm_id, g0, g1, ci, cj, ngroup, nshell, maxnp, natm, ncol, nf, nao
      integer, intent(in) :: grp_l(ngroup), sh_l(nshell), sh_np(nshell), order(nshell), at(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), at_r(3, natm)
      real(dp), intent(in) :: rs(0:ECP_NRS - 1), ws(0:ECP_NRS - 1), ur(0:ECP_NRS - 1, ngroup)
      integer(int64), intent(in) :: off(ncol), nx
      real(dp), intent(in) :: x(nx)
      integer, intent(in) :: ao(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, nf, nshell)
      real(dp), intent(in) :: coef(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, nf, nshell)
      real(dp), intent(in) :: weight, density(nao, nao)
      real(dp), intent(inout) :: hess(3, natm, 3, natm)
      integer, intent(out) :: failed

      integer, parameter :: PAIR(3, 3) = reshape([1, 2, 3, 2, 4, 5, 3, 5, 6], [3, 3])
      real(dp) :: gctr(NFBRA, NFKET)
      real(dp) :: w(ECP_HESS_COMPONENTS, 3)
      real(dp) :: t, v
      integer :: mi, mj, a, c, k, nca, ncb, nu, iat, jat

      call ecp_hess_block(gctr, failed, ish, jsh, atm_id, g0, g1, ci, cj, ngroup, grp_l, &
                          nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, natm, at_r, rs, ws, ur, ncol, off, nx, x)
      ! Orders 2 and 0, or 1 and 1.
      nca = merge(ECP_HESS_COMPONENTS, 3, order(ish) == 2)
      ncb = merge(3, 1, order(jsh) == 1)
      w = 0.0_dp
      do mj = 1, ncart_l(sh_l(jsh))
         do c = 1, ncb
            if (coef(1, c, mj, jsh) == 0.0_dp) cycle
            nu = ao(1, c, mj, jsh)
            do mi = 1, ncart_l(sh_l(ish))
               t = gctr(mi, mj)*coef(1, c, mj, jsh)
               do a = 1, nca
                  do k = 1, ECP_HESS_TERMS
                     w(a, c) = w(a, c) + t*coef(k, a, mi, ish)*density(ao(k, a, mi, ish), nu)
                  end do
               end do
            end do
         end do
      end do

      iat = at(ish)
      ! Both derivatives on the bra: v_i on either side.
      jat = merge(iat, at(jsh), order(ish) == 2)
      t = weight
      if (order(ish) == 1 .and. ish /= jsh) t = 2.0_dp*weight
      do c = 1, 3
         do a = 1, 3
            if (order(ish) == 2) then
               v = t*w(PAIR(a, c), 1)
            else
               v = t*w(a, c)
            end if
            !$acc atomic update
            hess(a, iat, c, jat) = hess(a, iat, c, jat) + v
            !$acc atomic update
            hess(a, iat, c, atm_id) = hess(a, iat, c, atm_id) - v
            !$acc atomic update
            hess(a, atm_id, c, jat) = hess(a, atm_id, c, jat) - v
            !$acc atomic update
            hess(a, atm_id, c, atm_id) = hess(a, atm_id, c, atm_id) + v
         end do
      end do
   end subroutine second_item

   pure subroutine first_item(ish, jsh, atm_id, g0, g1, ci, cj, ngroup, grp_l, &
                              nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, natm, at_r, &
                              rs, ws, ur, ncol, off, nx, x, at, nf, ao, coef, weight, &
                              nao, slot, nslot, fx, failed)
      !! One task's <d i|U|j>, the bra a first derivative and the ket real, added to the matrices of
      !! the bra's atom and, negative, of the ECP's.
      !$acc routine seq
      integer, intent(in) :: ish, jsh, atm_id, g0, g1, ci, cj, ngroup, nshell, maxnp, natm, ncol, nf, nao, nslot
      integer, intent(in) :: grp_l(ngroup), sh_l(nshell), sh_np(nshell), at(nshell), slot(natm)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), at_r(3, natm)
      real(dp), intent(in) :: rs(0:ECP_NRS - 1), ws(0:ECP_NRS - 1), ur(0:ECP_NRS - 1, ngroup)
      integer(int64), intent(in) :: off(ncol), nx
      real(dp), intent(in) :: x(nx)
      integer, intent(in) :: ao(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, nf, nshell)
      real(dp), intent(in) :: coef(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, nf, nshell)
      real(dp), intent(in) :: weight
      real(dp), intent(inout) :: fx(nao, nao, 3, nslot)
      integer, intent(out) :: failed

      real(dp) :: gctr(NFBRA, NFKET)
      real(dp) :: v
      integer :: mi, mj, a, mu, nu, si, sc

      call ecp_hess_block(gctr, failed, ish, jsh, atm_id, g0, g1, ci, cj, ngroup, grp_l, &
                          nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, natm, at_r, rs, ws, ur, ncol, off, nx, x)
      si = slot(at(ish))
      sc = slot(atm_id)
      do mj = 1, ncart_l(sh_l(jsh))
         nu = ao(1, 1, mj, jsh)
         do mi = 1, ncart_l(sh_l(ish))
            do a = 1, 3
               if (coef(1, a, mi, ish) == 0.0_dp) cycle
               v = weight*coef(1, a, mi, ish)*gctr(mi, mj)
               mu = ao(1, a, mi, ish)
               if (si > 0) then
                  !$acc atomic update
                  fx(mu, nu, a, si) = fx(mu, nu, a, si) + v
               end if
               if (sc > 0) then
                  !$acc atomic update
                  fx(mu, nu, a, sc) = fx(mu, nu, a, sc) - v
               end if
            end do
         end do
      end do
   end subroutine first_item

   subroutine second_tasks(db, ch, sh, cache, tk, launch, density, hess)
      !! Tasks launch(1)..launch(2) into `hess`, half of the second derivatives. Everything is device-resident but
      !! for `tk%failed`, which stays there too.
      type(trc_ecp_deriv_basis_t), intent(in) :: db
      type(trc_ecp_channels_t), intent(in) :: ch
      type(trc_ecp_hess_shells_t), intent(in) :: sh
      type(trc_ecp_hess_cache_t), intent(in) :: cache
      type(trc_ecp_hess_tasks_t), intent(inout) :: tk
      integer, intent(in) :: launch(2)
      real(dp), intent(in) :: density(sh%nao, sh%nao)
      real(dp), intent(inout) :: hess(3, sh%natm, 3, sh%natm)
      call second_kernel(launch(1), launch(2), tk%n, tk%bra, tk%ket, tk%atm, tk%ci, tk%cj, tk%failed, tk%weight, &
                         ch%natm_ecp, ch%atm_ecp, ch%atm_grp0, ch%atm_grp1, ch%ngroup, ch%grp_l, ch%rs, ch%ws, ch%ur, &
                         sh%ns, db%l, db%np, db%maxnp, db%e, db%c, db%r, sh%natm, db%at_r, &
                         cache%ncol, cache%off, cache%nx, cache%x, sh%order, sh%at, sh%nf, sh%ao, sh%coef, &
                         sh%nao, density, hess)
   end subroutine second_tasks

   subroutine first_tasks(db, ch, sh, cache, tk, launch, fx)
      !! Tasks launch(1)..launch(2) into `fx`, half of each derivative matrix.
      type(trc_ecp_deriv_basis_t), intent(in) :: db
      type(trc_ecp_channels_t), intent(in) :: ch
      type(trc_ecp_hess_shells_t), intent(in) :: sh
      type(trc_ecp_hess_cache_t), intent(in) :: cache
      type(trc_ecp_hess_tasks_t), intent(inout) :: tk
      integer, intent(in) :: launch(2)
      real(dp), intent(inout) :: fx(sh%nao, sh%nao, 3, sh%nslot)
      call first_kernel(launch(1), launch(2), tk%n, tk%bra, tk%ket, tk%atm, tk%ci, tk%cj, tk%failed, tk%weight, &
                        ch%natm_ecp, ch%atm_ecp, ch%atm_grp0, ch%atm_grp1, ch%ngroup, ch%grp_l, ch%rs, ch%ws, ch%ur, &
                        sh%ns, db%l, db%np, db%maxnp, db%e, db%c, db%r, sh%natm, db%at_r, &
                        cache%ncol, cache%off, cache%nx, cache%x, sh%at, sh%nf, sh%ao, sh%coef, &
                        sh%nao, sh%slot, sh%nslot, fx)
   end subroutine first_tasks

   subroutine second_kernel(t0, t1, ntask, bra, ket, atm, ci, cj, failed, weight, &
                            natm_ecp, atm_ecp, atm_grp0, atm_grp1, ngroup, grp_l, rs, ws, ur, &
                            nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, natm, at_r, &
                            ncol, off, nx, x, order, at, nf, ao, coef, nao, density, hess)
      integer, intent(in) :: t0, t1, ntask, natm_ecp, ngroup, nshell, maxnp, natm, ncol, nf, nao
      integer, intent(in) :: bra(ntask), ket(ntask), atm(ntask), ci(ntask), cj(ntask)
      integer, intent(inout) :: failed(ntask)
      integer, intent(in) :: atm_ecp(natm_ecp), atm_grp0(natm_ecp), atm_grp1(natm_ecp), grp_l(ngroup)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell), order(nshell), at(nshell)
      real(dp), intent(in) :: rs(0:ECP_NRS - 1), ws(0:ECP_NRS - 1), ur(0:ECP_NRS - 1, ngroup)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), at_r(3, natm)
      integer(int64), intent(in) :: off(ncol), nx
      real(dp), intent(in) :: x(nx)
      integer, intent(in) :: ao(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, nf, nshell)
      real(dp), intent(in) :: coef(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, nf, nshell)
      real(dp), intent(in) :: weight, density(nao, nao)
      real(dp), intent(inout) :: hess(3, natm, 3, natm)
      integer :: t, i, j, a

      do concurrent(t=t0:t1) local(i, j, a)
         i = bra(t)
         j = ket(t)
         a = atm(t)
         call second_item(TRC_DC_INDEX(i), TRC_DC_INDEX(j), atm_ecp(a), atm_grp0(a), atm_grp1(a), ci(t), cj(t), &
                          ngroup, grp_l, nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, natm, at_r, rs, ws, ur, &
                          ncol, off, nx, x, order, at, nf, ao, coef, weight, nao, density, hess, failed(t))
      end do
   end subroutine second_kernel

   subroutine first_kernel(t0, t1, ntask, bra, ket, atm, ci, cj, failed, weight, &
                           natm_ecp, atm_ecp, atm_grp0, atm_grp1, ngroup, grp_l, rs, ws, ur, &
                           nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, natm, at_r, &
                           ncol, off, nx, x, at, nf, ao, coef, nao, slot, nslot, fx)
      integer, intent(in) :: t0, t1, ntask, natm_ecp, ngroup, nshell, maxnp, natm, ncol, nf, nao, nslot
      integer, intent(in) :: bra(ntask), ket(ntask), atm(ntask), ci(ntask), cj(ntask)
      integer, intent(inout) :: failed(ntask)
      integer, intent(in) :: atm_ecp(natm_ecp), atm_grp0(natm_ecp), atm_grp1(natm_ecp), grp_l(ngroup)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell), at(nshell), slot(natm)
      real(dp), intent(in) :: rs(0:ECP_NRS - 1), ws(0:ECP_NRS - 1), ur(0:ECP_NRS - 1, ngroup)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), at_r(3, natm)
      integer(int64), intent(in) :: off(ncol), nx
      real(dp), intent(in) :: x(nx)
      integer, intent(in) :: ao(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, nf, nshell)
      real(dp), intent(in) :: coef(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, nf, nshell)
      real(dp), intent(in) :: weight
      real(dp), intent(inout) :: fx(nao, nao, 3, nslot)
      integer :: t, i, j, a

      do concurrent(t=t0:t1) local(i, j, a)
         i = bra(t)
         j = ket(t)
         a = atm(t)
         call first_item(TRC_DC_INDEX(i), TRC_DC_INDEX(j), atm_ecp(a), atm_grp0(a), atm_grp1(a), ci(t), cj(t), &
                         ngroup, grp_l, nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, natm, at_r, rs, ws, ur, &
                         ncol, off, nx, x, at, nf, ao, coef, weight, nao, slot, nslot, fx, failed(t))
      end do
   end subroutine first_kernel
