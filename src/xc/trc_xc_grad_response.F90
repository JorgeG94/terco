module trc_xc_grad_response
   !!
   !! The XC part of the excited-state (TDDFT) nuclear gradient, for many roots in one grid sweep.
   !! For each column I, it is the nuclear derivative at fixed AO matrices of
   !!
   !!     G_I = Tr(P_I V_xc[D]) + 1/2 E_xc''[T_I, T_I]
   !!
   !! with D the reference density, P_I a relaxed or difference density, and T_I a transition
   !! density. Restricted, f(rho, sigma) is the functional of the total density:
   !!
   !!     Tr(P V_xc[D]) = sum_g w_g [ f_rho rho_P + 2 f_sigma grad rho . grad rho_P ]
   !!     E_xc''[T, T]  = sum_g w_g [ f_rr rho_T^2 + 2 f_rs rho_T sigma' + f_ss sigma'^2
   !!                                 + 2 f_s |grad rho_T|^2 ],  sigma' = 2 grad rho . grad rho_T
   !!
   !! The caller owns the spin factor. Pass the same T that trc_xc_fxc_rks_apply_many was given
   !! (the Furche and Ahlrichs TDDFT gradient, J. Chem. Phys. 117, 7433 (2002)). Only the
   !! symmetric parts of P and T matter, so both are symmetrised.
   !!
   !! Moving parts: the basis functions (Pulay), and the grid points with their owners and Becke
   !! weights (trc_xc_grad's GRID RESPONSE). The matrices D, P_I and T_I do not move. The
   !! coefficients on each density's basis derivative are in the code, and the T coefficients are
   !! the T-derivative of Psi, that is, f_xc[T]. With T = 0 a column is exactly xc_grad_potential_add.
   !!
   !! One sweep: the force sweep collocates chi, grad chi and the Hessian once per chunk of batches
   !! for every column. The coefficient sweep is one more pass without Hessians. The Becke
   !! derivatives are recomputed per column.
   !!
   !! Screening: none by default, because the operator being differentiated is unscreened.
   !! options%screen_tol > 0 applies the density screen on D. options%gradient%rho_tol is not read.
   !! On water/6-31G* (SVWN, check_xc_grad_response), a 1e-12 screen changes a column by 1e-14, and
   !! a 1e-1 screen by 2e-2.
   !!
   !! Scratch: with npts points, nao orbitals and nc columns, the device holds about
   !! 13 npts nc (coefficients), nao^2 (1 + 2 nc) (density slots), (11 + 8 nc) T (chi, grad chi,
   !! Hessian and per-channel products for one chunk), (1 + 2 nc) Pr (pair tiles), and
   !! 3 nmu 32 nc (Pulay partials). `budget` (default 32 XC_GRAD_TILE_CAP, in doubles) bounds that.
   !! The plan takes the most columns per sweep for which the budget holds, shrinking the tile
   !! before the column count. More columns run in further sweeps. A budget too small for one
   !! column is exceeded with a warning from the plan, never silently.
   !!
   !! LDA and GGA, restricted, Cartesian AO only. Refusals are trc_xc_response_refuse_reason's.
   !! Validated by test/check_xc_grad_response.F90.
   use pic_types, only: dp, int64
   use trc_basis_types, only: trc_basis_t
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t
   use trc_linalg, only: trc_linalg_t
   use trc_xc, only: trc_xc_grad_coef_rks, trc_xc_grad_coef_t, trc_xc_response_refuse_reason, XC_NP_PAD, XC_NL_PAD
   use trc_xc_grad, only: xc_grad_drive_channels, xc_grad_options_t, xc_grad_step_names, xc_grad_batch_active, &
                          XC_GRAD_TILE_CAP, XC_GRAD_LANES
   use trc_dft_partition, only: dft_partition_becke_grad_contract
   use trc_step_table, only: step_table_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   implicit none
   private

   public :: trc_xc_grad_response_many, trc_xc_grad_response_plan, trc_xc_grad_response_options_t
   public :: xc_grad_response_core, xc_grad_response_hooks_t
   ! xc_grad_response_core: trc_xc_grad_response_many plus test hooks; not API.

   type :: trc_xc_grad_response_options_t
      !! The settings of trc_xc_grad_response_many, and its status on return.
      type(xc_grad_options_t) :: gradient = xc_grad_options_t()
      !! Grid response and the grid's partition, as xc_grad_add_on_grid's. Its
      !! density screen is not read: `screen_tol`.
      integer(int64) :: budget = 0_int64
      !! Doubles bounding a sweep's scratch (this module's header, SCRATCH);
      !! zero is 32 XC_GRAD_TILE_CAP.
      real(dp) :: screen_tol = 0.0_dp
      !! Density screen on D, as xc_grad_batch_active; zero: none.
      integer :: nsweep = 0
      !! Out: the grid sweeps made. Reset to 0 on entry.
      type(error_t) :: err
      !! Out: trc_xc_response_refuse_reason's message, or the partition's error.
      !! Cleared on entry, so one options object can be reused after a refusal.
   end type trc_xc_grad_response_options_t

   type, extends(trc_xc_grad_response_options_t) :: xc_grad_response_hooks_t
      !! The options of xc_grad_response_core: the test hooks on top.
      logical :: no_kxc = .false.
      !! Omit the k_xc part of the D channel (the negative control).
      integer(int64) :: tile_cap = 0_int64
      !! Replace the plan's tile cap (> 0), so two calls with different column
      !! counts share one chunking.
   end type xc_grad_response_hooks_t

contains

   subroutine xc_grad_response_chunks(xg, npp, nlp, tcap, nchunk, tile, pairs, nmu)
      !! The chunks xc_grad_drive_channels makes at tile cap `tcap` with every
      !! batch kept: their number, and the largest chunk's tile, pair-tile and
      !! function counts.
      type(trc_xc_grid_t), intent(in) :: xg
      integer(int64), intent(in) :: tcap
      integer(int64), intent(in) :: npp(xg%nbatch), nlp(xg%nbatch)
      integer, intent(out) :: nchunk
      integer(int64), intent(out) :: tile, pairs, nmu
      integer(int64) :: need, pr, mu
      integer :: ib, b0

      nchunk = 0
      tile = 1
      pairs = 1
      nmu = 1
      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         pr = 0
         mu = 0
         ib = b0
         do while (ib <= xg%nbatch)
            if (need + npp(ib)*nlp(ib) > tcap .and. ib > b0) exit
            need = need + npp(ib)*nlp(ib)
            pr = pr + nlp(ib)*nlp(ib)
            mu = mu + (xg%b_aooff(ib + 1) - xg%b_aooff(ib))
            ib = ib + 1
         end do
         nchunk = nchunk + 1
         tile = max(tile, need)
         pairs = max(pairs, pr)
         nmu = max(nmu, mu)
         b0 = ib
      end do
   end subroutine xc_grad_response_chunks

   subroutine trc_xc_grad_response_plan(b, xg, ncol, budget, nc, tcap, nchunk, need)
      !! The sweep shape trc_xc_grad_response_many uses for `ncol` columns at
      !! `budget` doubles (absent: 32 XC_GRAD_TILE_CAP; this module's header,
      !! SCRATCH): `nc` columns per sweep (>= 1), `tcap`, the doubles one tile
      !! of a chunk may hold, `nchunk` the chunks of batches a sweep makes at
      !! that cap, and `need` the doubles a sweep then holds. Warns when `need`
      !! exceeds the budget even for one column at one batch per chunk.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: ncol
      integer(int64), intent(in), optional :: budget
      integer, intent(out) :: nc
      integer(int64), intent(out) :: tcap
      integer, intent(out), optional :: nchunk
      integer(int64), intent(out), optional :: need

      integer(int64), allocatable :: npp(:), nlp(:)
      integer(int64) :: cap, tmin, tc, tile, pairs, nmu, tot, base, nao2
      integer :: ib, nct, nch, ntry
      logical :: fits

      cap = 32_int64*XC_GRAD_TILE_CAP
      if (present(budget)) cap = max(budget, 1_int64)
      allocate (npp(max(xg%nbatch, 1)), nlp(max(xg%nbatch, 1)))
      tmin = 1
      do ib = 1, xg%nbatch
         npp(ib) = ((int(xg%b_off(ib + 1) - xg%b_off(ib), int64) + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((int(xg%b_aooff(ib + 1) - xg%b_aooff(ib), int64) + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
         tmin = max(tmin, npp(ib)*nlp(ib))
      end do
      nao2 = int(b%nao, int64)**2
      fits = .false.
      nc = 1
      tcap = tmin
      nch = 0
      tot = 0
      do ntry = max(ncol, 1), 1, -1
         nct = ntry
         base = 13_int64*int(max(xg%npts, 1), int64)*nct + nao2*(1_int64 + 2_int64*nct)
         tc = (cap - base)/(11_int64 + 8_int64*nct + 1_int64 + 2_int64*nct)
         tc = max(tmin, min(tc, XC_GRAD_TILE_CAP))
         do
            call xc_grad_response_chunks(xg, npp, nlp, tc, nch, tile, pairs, nmu)
            tot = base + (11_int64 + 8_int64*nct)*tile + (1_int64 + 2_int64*nct)*pairs &
                  + 3_int64*nmu*XC_GRAD_LANES*nct
            if (tot <= cap) then
               fits = .true.
               exit
            end if
            if (tc <= tmin) exit
            tc = max(tmin, (tc*3_int64)/4_int64)
         end do
         if (fits .or. ntry == 1) then
            nc = nct
            tcap = tc
            exit
         end if
      end do
      if (.not. fits) then
         call global_logger%warning("trc_xc_grad_response_plan: budget of "//to_string(cap)//" doubles is too small " &
                                    //"for one column at one batch per chunk ("//to_string(tot)//" needed); exceeding it")
      end if
      if (present(nchunk)) nchunk = nch
      if (present(need)) need = tot
   end subroutine trc_xc_grad_response_plan

   subroutine trc_xc_grad_response_many(b, lp, func, xg, dmat, columns, grad, options)
      !!
      !! grad(:, :, I) += d/dR [ Tr(P_I V_xc[D]) + 1/2 E_xc''[T_I, T_I] ] for I = 1..ncol, with D,
      !! P_I and T_I fixed. The module header has the terms and the scratch.
      !!
      !! dmat (nao, nao) is the reference density. columns (nao, nao, 2, ncol) holds P (slice 1)
      !! and T (slice 2), both on the host in Cartesian AO space and symmetrised on entry. xg is the
      !! device-resident reference grid. grad (3, natm, ncol) is device-resident and added into.
      !! On return, options%err is set (grad is then untouched on a refusal), and nsweep counts the
      !! grid sweeps made.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_functional_t), intent(in) :: func
      type(trc_xc_grid_t), intent(in) :: xg
      real(dp), intent(in) :: dmat(:, :)
      real(dp), intent(in) :: columns(:, :, :, :)
      real(dp), intent(inout) :: grad(:, :, :)
      type(trc_xc_grad_response_options_t), intent(inout) :: options
      type(xc_grad_response_hooks_t) :: hooks

      hooks%trc_xc_grad_response_options_t = options
      call xc_grad_response_core(b, lp, func, xg, dmat, columns, grad, hooks)
      options = hooks%trc_xc_grad_response_options_t
   end subroutine trc_xc_grad_response_many

   subroutine xc_grad_response_core(b, lp, func, xg, dmat, columns, grad, options)
      !! trc_xc_grad_response_many with the test hooks of
      !! xc_grad_response_hooks_t, which are not API.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_functional_t), intent(in) :: func
      type(trc_xc_grid_t), intent(in) :: xg
      real(dp), intent(in) :: dmat(:, :)
      real(dp), intent(in) :: columns(:, :, :, :)
      real(dp), intent(inout) :: grad(:, :, :)
      type(xc_grad_response_hooks_t), intent(inout) :: options

      type(trc_xc_grad_coef_t) :: pts
      type(step_table_t) :: timing
      character(len=256) :: why
      real(dp), allocatable :: dpack(:, :, :), dsym1(:, :, :), gsw(:, :, :), ghost(:, :, :), grad_extra(:, :), pcoef(:)
      integer, allocatable :: active(:), at_elem(:)
      integer(int64) :: tcap
      integer :: n, ib, nc, c0, nci, k, icol, nsw, npts, nslot, ncol
      real(dp) :: tol
      integer(int64) :: budget

      ncol = size(columns, 4)
      options%nsweep = 0
      call options%err%clear()
      why = trc_xc_response_refuse_reason(func, "trc_xc_grad_response")
      if (len_trim(why) > 0) then
         call options%err%set(ERROR_VALIDATION, trim(why))
         return
      end if
      if (xg%npts == 0 .or. ncol < 1) return
      n = b%nao
      npts = xg%npts
      budget = options%budget
      if (budget <= 0) budget = 32_int64*XC_GRAD_TILE_CAP
      call trc_xc_grad_response_plan(b, xg, ncol, budget, nc, tcap)
      if (options%tile_cap > 0) tcap = options%tile_cap
      tol = options%screen_tol

      allocate (dsym1(n, n, 1), active(xg%nbatch))
      dsym1(:, :, 1) = 0.5_dp*(dmat + transpose(dmat))
      do ib = 1, xg%nbatch
         active(ib) = 0
         if (xg%b_off(ib + 1) > xg%b_off(ib) .and. xg%b_aooff(ib + 1) > xg%b_aooff(ib)) then
            active(ib) = 1
            if (tol > 0.0_dp) then
               if (.not. xc_grad_batch_active(ib, xg, n, 1, dsym1, tol)) active(ib) = 0
            end if
         end if
      end do
      call timing%init("xc response grad", xc_grad_step_names())
      allocate (ghost(3, b%natm, ncol), source=0.0_dp)
      allocate (at_elem(b%natm), source=b%at_elem)
      if (options%gradient%grid_response) allocate (grad_extra(3, b%natm), pcoef(npts))

      nsw = 0
      do c0 = 1, ncol, nc
         nci = min(nc, ncol - c0 + 1)
         nslot = 1 + 2*nci
         allocate (dpack(n, n, nslot), gsw(3, b%natm, nci))
         dpack(:, :, 1) = dsym1(:, :, 1)
         do k = 1, nci
            dpack(:, :, 1 + k) = 0.5_dp*(columns(:, :, 1, c0 + k - 1) + transpose(columns(:, :, 1, c0 + k - 1)))
            dpack(:, :, 1 + nci + k) = 0.5_dp*(columns(:, :, 2, c0 + k - 1) + transpose(columns(:, :, 2, c0 + k - 1)))
         end do
         gsw = 0.0_dp
         !$acc enter data copyin(dpack, gsw)
         pts%active = active
         pts%tcap = tcap
         pts%no_kxc = options%no_kxc
         call trc_xc_grad_coef_rks(b, xg, func, dpack, pts, lp)
         call xc_grad_drive_channels(b, lp, xg, dpack, pts, options%gradient%grid_response, gsw, timing)
         nsw = nsw + 1
         !$acc update self(gsw)
         ghost(:, :, c0:c0 + nci - 1) = ghost(:, :, c0:c0 + nci - 1) + gsw

         if (options%gradient%grid_response) then
            ! The partition's response, both pieces (trc_xc_grad's header, B
            ! and C), per column from the integrand times the quadrature
            ! weight alone.
            do k = 1, nci
               icol = c0 + k - 1
               grad_extra = 0.0_dp
               pcoef = xg%qw
               !$acc enter data copyin(pcoef)
               call xc_grad_response_scale(npts, nci, k, pts%energy, pcoef)
               call dft_partition_becke_grad_contract(xg%r, b%at_r, at_elem, xg%atom, pcoef, options%gradient%partition, &
                                                      grad_extra, options%err)
               !$acc exit data delete(pcoef)
               if (options%err%has_error()) exit
               ghost(:, :, icol) = ghost(:, :, icol) + grad_extra
            end do
         end if
         !$acc exit data delete(dpack, gsw)
         call pts%release()
         deallocate (dpack, gsw)
         if (options%err%has_error()) return
      end do

      !$acc update self(grad)
      grad = grad + ghost
      !$acc update device(grad)
      options%nsweep = nsw
   end subroutine xc_grad_response_core

   subroutine xc_grad_response_scale(npts, ncol, icol, energy, pcoef)
      !! pcoef(g) := energy(g, icol) pcoef(g).
      integer, intent(in) :: npts, ncol, icol
      real(dp), intent(in) :: energy(npts, ncol)
      real(dp), intent(inout) :: pcoef(npts)
      integer :: g
      do concurrent(g=1:npts)
         pcoef(g) = energy(g, icol)*pcoef(g)
      end do
   end subroutine xc_grad_response_scale

end module trc_xc_grad_response
