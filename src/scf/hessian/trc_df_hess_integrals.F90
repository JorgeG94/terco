module trc_df_hess_integrals
   !!
   !! The integral launches of the fitted terms of an analytic Hessian, density-fitted J and K
   !! (trc_df_hess) or RI-MP2 (trc_rimp2_hess), over the generated kernels
   !! (scripts/gen_df_hess.py). For (mu nu|P) and for (P|Q), two jobs each:
   !!
   !!   the first derivatives as a tensor (df_hess_integrals_3c_first, _2c_first), and
   !!   the second derivatives contracted with a density (_3c_second, _2c_second).
   !!
   !! A tensor holds the derivative with respect to the centre of its FIRST function,
   !! da(mu, nu, P, x) = d(mu nu|P)/dR_x(mu), for every ordered pair. That is all there is: with
   !! translational invariance an atom X has
   !!
   !!   (mu nu|P)^X = da(mu, nu, P) [mu on X] + da(nu, mu, P) [nu on X]
   !!                 - (da(mu, nu, P) + da(nu, mu, P)) [P on X]
   !!   (P|Q)^X     = dj(P, Q) [P on X] + dj(Q, P) [Q on X],
   !!
   !! so one evaluation serves every atom. A second-derivative job writes half of a symmetric
   !! result: the caller adds the transpose.
   !!
   use pic_types, only: dp, int64
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_df_hess_kernels, only: df_hess_d1_dispatch, df_hess_d2_dispatch, DFH_LMAX, DFH_LMAX_AUX
   use trc_hess_integrals, only: hess_integrals_pair_classes, hess_integrals_pair_class
   use trc_rys_select, only: rys_select_tables_init
   implicit none
   private
   public :: df_hess_integrals_3c_first, df_hess_integrals_3c_second
   public :: df_hess_integrals_2c_first, df_hess_integrals_2c_second
   public :: DFH_LMAX, DFH_LMAX_AUX

   real(dp), parameter :: PRIMITIVE_CUT = 1.0e-17_dp
   !! On a primitive triple's prefactor. Far below the pair list's threshold: the derivative of
   !! a steep function carries a power of its exponent.

   type :: shell_set_t
      !! The bra shells of a two-centre launch: the auxiliary ones and a last s shell of exponent
      !! zero and coefficient one, a constant function (gen_df_hess.py).
      integer, allocatable :: np(:), ao(:), at(:)
      real(dp), allocatable :: e(:, :), c(:, :), r(:, :)
   end type shell_set_t

contains

   subroutine df_hess_integrals_3c_first(b, pl, aux, da)
      !! da(mu, nu, P, x) of the module header, for the shells of `aux` (a subset's own numbering).
      !! Overwritten; zero for the pairs `pl` leaves out.
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(inout) :: da(b%nao, b%nao, aux%nao, 3)
      !! Device-resident, as everything the kernels read.
      real(dp) :: unused(1, 1, 3, 1)
      call clear_tensor(b%nao, 3*b%nao*aux%nao, da)
      call launch_3c(b, pl, aux, .false., da, unused)
   end subroutine df_hess_integrals_3c_first

   subroutine df_hess_integrals_3c_second(b, pl, aux, y, hess)
      !! hess += half of sum Y(mu, nu, P) (mu nu|P)^xy, Y symmetric in mu and nu.
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(inout) :: y(b%nao, b%nao, aux%nao)
      real(dp), intent(inout) :: hess(3, b%natm, 3, b%natm)
      call launch_3c(b, pl, aux, .true., y, hess)
   end subroutine df_hess_integrals_3c_second

   subroutine launch_3c(b, pl, aux, second, tensor, hess)
      !! One launch per class. `tensor` is Y of a second-derivative job, the result of the other.
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      logical, intent(in) :: second
      real(dp), intent(inout) :: tensor(b%nao, b%nao, *)
      real(dp), intent(inout) :: hess(3, b%natm, 3, *)
      integer, allocatable :: pairs(:, :), off(:, :), order(:), aoff(:)
      integer :: la, lb, lc, k
      if (maxval(b%sh_l) > DFH_LMAX .or. maxval(aux%sh_l) > DFH_LMAX_AUX) error stop &
         "terco: trc_df_hess_integrals: a shell above the kernels' ceiling (gen_df_hess.py)"
      call hess_integrals_pair_classes(b, pl, pairs, off)
      call shells_by_l(aux, order, aoff)
      !$acc enter data copyin(pairs, order)
      do la = 0, DFH_LMAX
         do lb = 0, la
            k = hess_integrals_pair_class(la, lb)
            if (off(2, k) == 0) cycle
            do lc = 0, DFH_LMAX_AUX
               if (aoff(lc + 1) == aoff(lc)) cycle
               if (second) then
                  call df_hess_d2_dispatch(la, lb, lc, off(2, k), pairs(1, off(1, k) + 1), aoff(lc + 1) - aoff(lc), &
                                           order(aoff(lc) + 1), b%nao, b%nao, aux%nao, b%nshell, b%maxnp, b%sh_np, &
                                           b%sh_ao, b%sh_at, b%sh_e, b%sh_c, b%sh_r, aux%nshell, aux%maxnp, aux%sh_np, &
                                           aux%sh_ao, aux%sh_at, aux%sh_e, aux%sh_c, aux%sh_r, b%natm, PRIMITIVE_CUT, &
                                           .true., tensor, hess)
               else
                  call df_hess_d1_dispatch(la, lb, lc, off(2, k), pairs(1, off(1, k) + 1), aoff(lc + 1) - aoff(lc), &
                                           order(aoff(lc) + 1), b%nao, b%nao, aux%nao, b%nshell, b%maxnp, b%sh_np, &
                                           b%sh_ao, b%sh_at, b%sh_e, b%sh_c, b%sh_r, aux%nshell, aux%maxnp, aux%sh_np, &
                                           aux%sh_ao, aux%sh_at, aux%sh_e, aux%sh_c, aux%sh_r, b%natm, PRIMITIVE_CUT, &
                                           .true., tensor)
               end if
            end do
         end do
      end do
      !$acc exit data delete(pairs, order)
   end subroutine launch_3c

   subroutine df_hess_integrals_2c_first(aux, dj)
      !! dj(P, Q, x) = d(P|Q)/dR_x(centre of P). Overwritten.
      type(trc_basis_t), intent(in) :: aux
      real(dp), intent(inout) :: dj(aux%nao, 1, aux%nao, 3)
      real(dp) :: unused(1, 1, 3, 1)
      call clear_tensor(aux%nao, 3*aux%nao, dj)
      call launch_2c(aux, .false., dj, unused)
   end subroutine df_hess_integrals_2c_first

   subroutine df_hess_integrals_2c_second(aux, z, hess)
      !! hess += half of sum Z(P, Q) (P|Q)^xy over all P and Q.
      type(trc_basis_t), intent(in) :: aux
      real(dp), intent(inout) :: z(aux%nao, 1, aux%nao)
      real(dp), intent(inout) :: hess(3, aux%natm, 3, aux%natm)
      call launch_2c(aux, .true., z, hess)
   end subroutine df_hess_integrals_2c_second

   subroutine launch_2c(aux, second, tensor, hess)
      type(trc_basis_t), intent(in) :: aux
      logical, intent(in) :: second
      real(dp), intent(inout) :: tensor(aux%nao, 1, *)
      real(dp), intent(inout) :: hess(3, aux%natm, 3, *)
      type(shell_set_t) :: bra
      integer, allocatable :: pairs(:, :), order(:), aoff(:)
      integer :: la, lc, n
      if (maxval(aux%sh_l) > DFH_LMAX_AUX) error stop &
         "terco: trc_df_hess_integrals: an auxiliary shell above the kernels' ceiling (gen_df_hess.py)"
      call rys_select_tables_init()
      call shells_by_l(aux, order, aoff)
      n = aux%nshell
      allocate (pairs(2, n))
      pairs(1, :) = order
      pairs(2, :) = n + 1
      bra%np = [aux%sh_np(1:n), 1]
      bra%ao = [aux%sh_ao(1:n), 1]
      bra%at = [aux%sh_at(1:n), 1]
      allocate (bra%e(aux%maxnp, n + 1), bra%c(aux%maxnp, n + 1), bra%r(3, n + 1), source=0.0_dp)
      bra%e(:, 1:n) = aux%sh_e(:, 1:n)
      bra%c(:, 1:n) = aux%sh_c(:, 1:n)
      bra%r(:, 1:n) = aux%sh_r(:, 1:n)
      bra%c(1, n + 1) = 1.0_dp
      !$acc enter data copyin(pairs, order, bra%np, bra%ao, bra%at, bra%e, bra%c, bra%r)
      do la = 0, DFH_LMAX_AUX
         if (aoff(la + 1) == aoff(la)) cycle
         do lc = 0, DFH_LMAX_AUX
            if (aoff(lc + 1) == aoff(lc)) cycle
            if (second) then
               call df_hess_d2_dispatch(la, 0, lc, aoff(la + 1) - aoff(la), pairs(1, aoff(la) + 1), &
                                        aoff(lc + 1) - aoff(lc), order(aoff(lc) + 1), aux%nao, 1, aux%nao, n + 1, &
                                        aux%maxnp, bra%np, bra%ao, bra%at, bra%e, bra%c, bra%r, n, aux%maxnp, &
                                        aux%sh_np, aux%sh_ao, aux%sh_at, aux%sh_e, aux%sh_c, aux%sh_r, aux%natm, &
                                        PRIMITIVE_CUT, .false., tensor, hess)
            else
               call df_hess_d1_dispatch(la, 0, lc, aoff(la + 1) - aoff(la), pairs(1, aoff(la) + 1), &
                                        aoff(lc + 1) - aoff(lc), order(aoff(lc) + 1), aux%nao, 1, aux%nao, n + 1, &
                                        aux%maxnp, bra%np, bra%ao, bra%at, bra%e, bra%c, bra%r, n, aux%maxnp, &
                                        aux%sh_np, aux%sh_ao, aux%sh_at, aux%sh_e, aux%sh_c, aux%sh_r, aux%natm, &
                                        PRIMITIVE_CUT, .false., tensor)
            end if
         end do
      end do
      !$acc exit data delete(pairs, order, bra%np, bra%ao, bra%at, bra%e, bra%c, bra%r)
   end subroutine launch_2c

   subroutine shells_by_l(aux, order, aoff)
      !! The shells grouped by l: those of l are order(aoff(l) + 1 : aoff(l + 1)).
      type(trc_basis_t), intent(in) :: aux
      integer, allocatable, intent(out) :: order(:), aoff(:)
      integer :: l, i, n
      allocate (order(aux%nshell), aoff(0:DFH_LMAX_AUX + 1))
      n = 0
      do l = 0, DFH_LMAX_AUX
         aoff(l) = n
         do i = 1, aux%nshell
            if (aux%sh_l(i) /= l) cycle
            n = n + 1
            order(n) = i
         end do
      end do
      aoff(DFH_LMAX_AUX + 1) = n
   end subroutine shells_by_l

   subroutine clear_tensor(m, n, a)
      integer, intent(in) :: m, n
      real(dp), intent(inout) :: a(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         a(i) = 0.0_dp
      end do
   end subroutine clear_tensor

end module trc_df_hess_integrals
