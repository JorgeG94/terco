!
! What two fragments feel through the integrals between them.
!
! An energy that is a function of the overlap, kinetic energy and multipole potential between orbitals is differentiated with
! respect to those matrices first (trc_efp_pair_grad), which is metalquicha's way (mqc_czt_efp_orbital_pair, MIT). There the
! derivatives of the integrals are matrices too; here the weights are taken back to the functions and no matrix of
! derivatives is stored.
#include "inc/trc_dc_index.inc"

module trc_efp_slopes
   !! Forces and torques from dE/dS, dE/dT and dE/dV.
   !!
   !! **Weights.** With M = X^T m Y, m over functions, dE = sum_ij W_ij dM_ij = sum_(mu nu) P_(mu nu) dm_(mu nu), where
   !! P = X W Y^T, and turning the orbitals X with their fragment is the same as turning each function about its atom. A
   !! shell pair needs its part of P and gives a force and a torque.
   !!
   !! **Only the left fragment is moved.** It never is the source of the potential: with the donor on the left, the
   !! acceptor's multipoles act. Moving both fragments of a pair together changes nothing, so `collect` has the other's half
   !! from the first, for each operator by itself.
   !!
   !! **Launches.** Four for a block of pairs: two for the weights, one for S and T, one for V. **Ownership.** A weight has
   !! one writer. The shell pairs of a fragment pair share its slot `feel`, one atomic for each number.
   use pic_types, only: dp, int64
   use trc_boys, only: BOYS_MMAX, boys_table, BOYS_NCHEB, BOYS_NGRID, BOYS_TMAX, BOYS_DT, BOYS_DTINV, boys_init
   use trc_cart, only: cart_ncart_of
   use trc_cart_perm, only: cart_perm_powers
   use trc_constants, only: PI
   use trc_efp_integrals, only: efp_pair_block_t, GROUP_FIRST, WANT_LMO, WANT_TRANSFER
   use trc_efp_potential, only: EFP_LMAX, EFP_MAX_CART
   use trc_efp_system, only: trc_efp_system_t, N_FR, N_SH, N_PT, FR_POINT, FR_NPOINT, FR_NLMO, FR_SHELL, FR_NSHELL, FR_NAO, &
                             FR_NOCC, FR_NMO, FR_CENTRE, SH_L, SH_NP, SH_AO, SH_CENTRE, PT_X, PT_Q, PT_D, PT_QUAD
   implicit none
   private

   public :: efp_pair_slopes_t
   public :: efp_slopes_pair_words
   public :: N_LAYOUT, LAYOUT_STRIDE, LAYOUT_W

   integer, parameter, public :: N_FEEL = 6
      !! dE/dx, dE/dw
   integer, parameter, public :: PULL_REPULSION = 1, PULL_DISPERSION = 2, PULL_TRANSFER = 3, N_PULL = 3
      !! The terms, kept apart

   ! The weights of a pair (A, B). "All" is every canonical orbital. A weight with two numbers is for the donors A and B;
   ! its left index belongs to the donor.
   integer, parameter, public :: W_S_REPULSION = 1    ! (localised A, localised B)
   integer, parameter, public :: W_T_REPULSION = 2
   integer, parameter, public :: W_S_DISPERSION = 3
   integer, parameter, public :: W_S_TRANSFER = 4     ! (all A, all B)
   integer, parameter, public :: W_T_ALL_OCC = 5      ! (all A, occupied B)
   integer, parameter, public :: W_T_OCC_ALL = 6      ! (occupied A, all B)
   integer, parameter, public :: W_V_DC = 6           ! + side: (occupied donor, virtual acceptor)
   integer, parameter, public :: W_V_DD = 8           ! + side: (occupied donor, all donor)
   integer, parameter :: MAX_BACK = 10
      !! The weights above; what follows is scratch of the charge transfer
   integer, parameter, public :: W_KINETIC = 10       ! + side: dE/d(kinetic sum), (occupied donor, virtual acceptor)
   integer, parameter, public :: W_T_VIRTUAL = 12     ! + side: <j|T|n~>, (occupied acceptor, virtual acceptor)
   integer, parameter, public :: W_X = 14             ! + side: sum_i S_ij W_KINETIC(i, n), as the last
   integer, parameter, public :: W_NORM = 16          ! + side: dE/d(norm of n~), (virtual acceptor)
   integer, parameter :: MAX_WEIGHT = 18

   integer, parameter :: LAYOUT_STRIDE = 1, LAYOUT_W = 1, N_LAYOUT = LAYOUT_W + MAX_WEIGHT
      !! Of a group of alike pairs: elements of `weight` from one pair to the next, and those before its first pair's
      !! weight W_x in LAYOUT_W + W_x

   ! A shell pair job. `side` is 1 for A; LOW and HIGH are the first and last of the six S and T weights present.
   integer, parameter :: JOB_BEFORE = 1, JOB_PAIRS = 2, JOB_FIRST = 3, JOB_AT = 4, JOB_STRIDE = 5, JOB_LEFT = 6, &
                         JOB_RIGHT = 7, JOB_NLEFT = 8, JOB_NRIGHT = 9, JOB_LOW = 10, JOB_HIGH = 11, JOB_ROWS = 11
   ! A back transformation: P = X W Y^T, P of (rows, columns) functions
   integer, parameter :: BK_BEFORE = 1, BK_BEFORE2 = 2, BK_PAIRS = 3, BK_FIRST = 4, BK_W = 5, BK_ROWS = 6, BK_COLS = 7, &
                         BK_LEFT = 8, BK_LSET = 9, BK_LSKIP = 10, BK_NL = 11, BK_RIGHT = 12, BK_RSET = 13, BK_RSKIP = 14, &
                         BK_NR = 15, BK_HALF = 16, BK_OUT = 17, BK_STRIDES = 17, N_BK = 20
      !! BK_STRIDES + 1, 2, 3: from one pair to the next in `weight`, `half` and `density`
   integer, parameter :: LOCALISED = 1, CANONICAL = 2
   integer, parameter :: MAX_JOBS = 4
   integer, parameter :: N_BUFFER = 3

   real(dp), parameter :: EXPONENT_CUT = 40.0_dp
      !! As in `trc_efp_integrals`
   integer, parameter :: MAX_DERIVATIVE = 2
   integer, parameter :: MAX_BRA = EFP_LMAX + 1, MAX_DENSITY = MAX_BRA + EFP_LMAX, MAX_HERMITE = MAX_DENSITY + MAX_DERIVATIVE
   integer, parameter :: N_HERMITE = (MAX_HERMITE + 1)*(MAX_HERMITE + 2)*(MAX_HERMITE + 3)/6
   integer, parameter :: N_DENSITY = (MAX_DENSITY + 1)*(MAX_DENSITY + 2)*(MAX_DENSITY + 3)/6
   integer, parameter :: N_STEP = 7
   integer, parameter :: N_POWER = (EFP_LMAX + 1)*(EFP_LMAX + 2)*(EFP_LMAX + 3)/6
   integer, parameter :: N_RAISED = (MAX_BRA + 1)*(MAX_BRA + 2)/2

   type :: efp_pair_slopes_t
      integer :: n_pairs = 0
      integer :: n_groups = 0
      integer :: n_back = 0
      integer :: n_job(2) = 0
         !! S and T, then V
      integer(int64) :: n_task(4) = 0
         !! Of the four launches
      logical :: mapped = .false.
      integer(int64), allocatable :: layout(:, :)
         !! (N_LAYOUT, n_groups)
      integer(int64), allocatable :: job(:, :, :)
         !! (JOB_ROWS, jobs, 2)
      integer(int64), allocatable :: back(:, :)
         !! (N_BK, n_back)
      integer :: hermite(N_STEP, N_HERMITE) = 0
      integer :: power(3, N_POWER) = 0
      real(dp), allocatable :: weight(:), half(:), density(:)
         !! On the device only
      real(dp), allocatable :: feel(:, :, :, :)
         !! (N_FEEL, N_PULL, 2, n_pairs) what A, and in the last but one index 2 what B, feels when moved alone, each from
         !! its own operators: see `collect`
   contains
      procedure :: plan => slopes_plan
      procedure :: back_transform => slopes_back_transform
      procedure :: overlaps => slopes_overlaps
      procedure :: potentials => slopes_potentials
      procedure :: collect => slopes_collect
      procedure :: release => slopes_release
   end type efp_pair_slopes_t

   type :: slopes_group_t
      !! The jobs of one pair of a group, with offsets that count from the pair's own start
      integer :: n_back = 0
      integer :: n_job(2) = 0
      integer(int64) :: used(N_BUFFER) = 0
      integer(int64) :: job(JOB_ROWS, MAX_JOBS, 2) = 0
      integer(int64) :: back(N_BK, MAX_BACK) = 0
      integer(int64) :: layout(N_LAYOUT) = 0
   end type slopes_group_t

contains

   ! --------------------------------------------------------------------------------------------- planning a block

   function efp_slopes_pair_words(system, pair, want) result(words)
      !! Real numbers one pair needs on the device, besides those of `efp_pair_block_t`
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: want
      integer, intent(in) :: pair(2)
      integer(int64) :: words
      type(slopes_group_t) :: plan
      call plan_group(system, pair, want, plan)
      words = sum(plan%used) + 2*N_PULL*N_FEEL
   end function efp_slopes_pair_words

   subroutine plan_group(system, pair, want, plan)
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: want
      integer, intent(in) :: pair(2)
      type(slopes_group_t), intent(out) :: plan
      integer(int64) :: p_at(MAX_BACK)
      integer :: nao(2), nsh(2), nlmo(2), nocc(2), nmo(2), nvir(2)
      integer :: low, high, k, side

      nao = system%fragment(FR_NAO, pair)
      nsh = system%fragment(FR_NSHELL, pair)
      nlmo = system%fragment(FR_NLMO, pair)
      nocc = system%fragment(FR_NOCC, pair)
      nmo = system%fragment(FR_NMO, pair)
      nvir = nmo - nocc

      ! The S and T weights lie one behind another.
      low = W_S_TRANSFER
      high = W_S_DISPERSION
      if (iand(want, WANT_LMO) /= 0) low = W_S_REPULSION
      if (iand(want, WANT_TRANSFER) /= 0) high = W_T_OCC_ALL
      do k = low, high
         select case (k)
         case (W_S_REPULSION, W_T_REPULSION, W_S_DISPERSION)
            call add_back(k, [1, LOCALISED, 0, nlmo(1)], [2, LOCALISED, 0, nlmo(2)])
         case (W_S_TRANSFER)
            call add_back(k, [1, CANONICAL, 0, nmo(1)], [2, CANONICAL, 0, nmo(2)])
         case (W_T_ALL_OCC)
            call add_back(k, [1, CANONICAL, 0, nmo(1)], [2, CANONICAL, 0, nocc(2)])
         case default
            call add_back(k, [1, CANONICAL, 0, nocc(1)], [2, CANONICAL, 0, nmo(2)])
         end select
      end do
      if (high >= low) call add_job(1, 1, 2, p_at(low))
      if (iand(want, WANT_TRANSFER) == 0) return
      do side = 1, 2
         call add_back(W_V_DC + side, [side, CANONICAL, 0, nocc(side)], [3 - side, CANONICAL, nocc(3 - side), nvir(3 - side)])
         call add_job(2, side, 3 - side, p_at(W_V_DC + side))
         call add_back(W_V_DD + side, [side, CANONICAL, 0, nocc(side)], [side, CANONICAL, 0, nmo(side)])
         call add_job(2, side, side, p_at(W_V_DD + side))
         call add_scratch(W_KINETIC + side, nocc(side)*nvir(3 - side))
         call add_scratch(W_T_VIRTUAL + side, nocc(3 - side)*nvir(3 - side))
         call add_scratch(W_X + side, nocc(3 - side)*nvir(3 - side))
         call add_scratch(W_NORM + side, nvir(3 - side))
      end do

   contains

      subroutine add_scratch(kind, n)
         integer, intent(in) :: kind, n
         plan%layout(LAYOUT_W + kind) = plan%used(1)
         plan%used(1) = plan%used(1) + n
      end subroutine add_scratch

      subroutine add_back(kind, left, right)
         !! `left` and `right`: the side, the set, the orbitals skipped and the number taken
         integer, intent(in) :: kind
         integer, intent(in) :: left(4), right(4)
         call add_scratch(kind, left(4)*right(4))
         p_at(kind) = plan%used(3)
         plan%n_back = plan%n_back + 1
         associate (row => plan%back(:, plan%n_back))
            row(BK_W) = plan%layout(LAYOUT_W + kind)
            row(BK_ROWS) = nao(left(1))
            row(BK_COLS) = nao(right(1))
            row(BK_LEFT:BK_NL) = left
            row(BK_RIGHT:BK_NR) = right
            row(BK_HALF) = plan%used(2)
            row(BK_OUT) = plan%used(3)
            plan%used(2) = plan%used(2) + row(BK_COLS)*row(BK_NL)
            plan%used(3) = plan%used(3) + row(BK_ROWS)*row(BK_COLS)
         end associate
      end subroutine add_back

      subroutine add_job(kind, left, right, at)
         integer, intent(in) :: kind, left, right
         integer(int64), intent(in) :: at
         plan%n_job(kind) = plan%n_job(kind) + 1
         associate (row => plan%job(:, plan%n_job(kind), kind))
            row(JOB_AT) = at
            row(JOB_LEFT) = left
            row(JOB_RIGHT) = right
            row(JOB_NLEFT) = nsh(left)
            row(JOB_NRIGHT) = nsh(right)
            row(JOB_LOW) = low
            row(JOB_HIGH) = high
         end associate
      end subroutine add_job

   end subroutine plan_group

   subroutine slopes_plan(this, system, block, want)
      !! Lay out the weights of the pairs of `block` and make room for them. The caller has checked that they fit, which
      !! also bounds the number of tasks.
      class(efp_pair_slopes_t), intent(inout) :: this
      type(trc_efp_system_t), intent(in) :: system
      type(efp_pair_block_t), intent(in) :: block
      integer, intent(in) :: want
      type(slopes_group_t) :: plan
      integer(int64) :: n
      integer(int64) :: used_before(N_BUFFER)
      integer :: g, first, kind, k

      call this%release()
      this%n_pairs = block%n_pairs
      this%n_groups = block%n_groups
      this%n_job = 0
      this%n_back = 0
      this%n_task = 0
      call hermite_steps(this%hermite)
      n = 0
      do k = 0, EFP_LMAX
         do kind = 0, cart_ncart_of(k) - 1
            n = n + 1
            call cart_perm_powers(k, kind, this%power(1, n), this%power(2, n), this%power(3, n))
         end do
      end do
      allocate (this%layout(N_LAYOUT, this%n_groups), source=0_int64)
      allocate (this%job(JOB_ROWS, MAX_JOBS*this%n_groups, 2), source=0_int64)
      allocate (this%back(N_BK, MAX_BACK*this%n_groups), source=0_int64)
      used_before = 0
      do g = 1, this%n_groups
         first = int(block%group(GROUP_FIRST, g))
         n = this%n_pairs - first
         if (g < this%n_groups) n = block%group(GROUP_FIRST, g + 1) - first
         call plan_group(system, block%pair(:, first + 1), want, plan)
         this%layout(LAYOUT_STRIDE, g) = plan%used(1)
         this%layout(LAYOUT_W + 1:, g) = plan%layout(LAYOUT_W + 1:) + used_before(1)
         do k = 1, plan%n_back
            this%n_back = this%n_back + 1
            associate (row => plan%back(:, k))
               row(BK_BEFORE) = this%n_task(1)
               row(BK_BEFORE2) = this%n_task(2)
               row(BK_PAIRS) = n
               row(BK_FIRST) = first
               row(BK_W) = row(BK_W) + used_before(1)
               row(BK_HALF) = row(BK_HALF) + used_before(2)
               row(BK_OUT) = row(BK_OUT) + used_before(3)
               row(BK_STRIDES + 1:) = plan%used
               this%n_task(1) = this%n_task(1) + n*row(BK_COLS)*row(BK_NL)
               this%n_task(2) = this%n_task(2) + n*row(BK_ROWS)*row(BK_COLS)
               this%back(:, this%n_back) = row
            end associate
         end do
         do kind = 1, 2
            do k = 1, plan%n_job(kind)
               this%n_job(kind) = this%n_job(kind) + 1
               associate (row => plan%job(:, k, kind))
                  row(JOB_BEFORE) = this%n_task(2 + kind)
                  row(JOB_PAIRS) = n
                  row(JOB_FIRST) = first
                  row(JOB_AT) = row(JOB_AT) + used_before(3)
                  row(JOB_STRIDE) = plan%used(3)
                  this%n_task(2 + kind) = this%n_task(2 + kind) + n*row(JOB_NLEFT)*row(JOB_NRIGHT)
                  this%job(:, this%n_job(kind), kind) = row
               end associate
            end do
         end do
         used_before = used_before + n*plan%used
      end do
      used_before = max(1_int64, used_before)
      allocate (this%weight(used_before(1)), this%half(used_before(2)), this%density(used_before(3)))
      allocate (this%feel(N_FEEL, N_PULL, 2, this%n_pairs), source=0.0_dp)
      !$acc enter data copyin(this%layout, this%job, this%back, this%feel)
      !$acc enter data create(this%weight, this%half, this%density)
      this%mapped = .true.
   end subroutine slopes_plan

   subroutine slopes_release(this)
      class(efp_pair_slopes_t), intent(inout) :: this
      if (this%mapped) then
         !$acc exit data delete(this%layout, this%job, this%back, this%feel)
         !$acc exit data delete(this%weight, this%half, this%density)
         this%mapped = .false.
      end if
      if (allocated(this%layout)) deallocate (this%layout, this%job, this%back)
      if (allocated(this%weight)) deallocate (this%weight, this%half, this%density, this%feel)
      this%n_pairs = 0
   end subroutine slopes_release

   subroutine slopes_collect(this, pair, origin, gradient)
      !! Adds a block to `gradient`, (N_FEEL, fragments, N_PULL). What B feels from its own operators is minus what A feels
      !! from them, and the turns differ by the arm between the origins.
      class(efp_pair_slopes_t), intent(inout) :: this
      integer, intent(in) :: pair(:, :)
      real(dp), intent(in) :: origin(:, :)
      real(dp), intent(inout) :: gradient(:, :, :)
      real(dp) :: arm(3), a(N_FEEL), b(N_FEEL)
      integer :: q, k
      !$acc update self(this%feel)
      write (0, '(a,2es25.16)') 'DBG weight ', sum(this%weight), sum(abs(this%weight))
      write (0, '(a,2es25.16)') 'DBG density', sum(this%density), sum(abs(this%density))
      write (0, '(a,3es25.16)') 'DBG origin ', origin
      do q = 1, this%n_pairs
         write (0, '(a,3i4)') 'DBG pair', q, pair(:, q)
         do k = 1, N_PULL
            write (0, '(a,i2,6es24.15)') 'DBG feel A', k, this%feel(:, k, 1, q)
            write (0, '(a,i2,6es24.15)') 'DBG feel B', k, this%feel(:, k, 2, q)
         end do
         arm = origin(:, pair(1, q)) - origin(:, pair(2, q))
         do k = 1, N_PULL
            a = this%feel(:, k, 1, q)
            b = this%feel(:, k, 2, q)
            a(:3) = a(:3) - b(:3)
            a(4:) = a(4:) - b(4:) + cross(arm, b(:3))
            b(:3) = -a(:3)
            b(4:) = -a(4:) - cross(arm, a(:3))
            write (0, '(a,i2,6es24.15)') 'DBG out  A', k, a
            write (0, '(a,i2,6es24.15)') 'DBG out  B', k, b
            gradient(:, pair(1, q), k) = gradient(:, pair(1, q), k) + a
            gradient(:, pair(2, q), k) = gradient(:, pair(2, q), k) + b
         end do
      end do
   end subroutine slopes_collect

   pure function cross(a, b) result(c)
      real(dp), intent(in) :: a(3), b(3)
      real(dp) :: c(3)
      c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
   end function cross

   ! ------------------------------------------------------------------------------------------ weights to functions

   subroutine slopes_back_transform(this, system, block)
      class(efp_pair_slopes_t), intent(inout) :: this
      type(trc_efp_system_t), intent(in) :: system
      type(efp_pair_block_t), intent(in) :: block
      call back_launch(int(this%n_task(1)), int(this%n_task(2)), this%n_back, this%back, this%n_pairs, block%pair, &
                       system%n_fragments, system%orbital_at, size(system%orbitals, kind=int64), system%orbitals, &
                       size(this%weight, kind=int64), this%weight, size(this%half, kind=int64), this%half, &
                       size(this%density, kind=int64), this%density)
   end subroutine slopes_back_transform

   subroutine back_launch(n_first, n_second, n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, &
                          n_weight, weight, n_half, half, n_dm, density)
      integer, intent(in) :: n_first, n_second, n_job, n_pairs, n_fragments
      integer(int64), intent(in) :: n_orbitals, n_weight, n_half, n_dm
      integer(int64), intent(in) :: job(N_BK, n_job), orbital_at(2, n_fragments)
      integer, intent(in) :: pair(2, n_pairs)
      real(dp), intent(in) :: orbitals(n_orbitals), weight(n_weight)
      real(dp), intent(inout) :: half(n_half), density(n_dm)
      integer :: t
      do concurrent(t=1:n_first)
         call right_item(TRC_DC_INDEX(t), n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, &
                         n_weight, weight, n_half, half)
      end do
      do concurrent(t=1:n_second)
         call left_item(TRC_DC_INDEX(t), n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, n_half, &
                        half, n_dm, density)
      end do
   end subroutine back_launch

   pure subroutine right_item(t, n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, n_weight, &
                              weight, n_half, half)
      !! half(nu, i) = sum_j Y(nu, j) W(i, j); neighbouring tasks are neighbouring functions nu
      !$acc routine seq
      integer, intent(in) :: t, n_job, n_pairs, n_fragments
      integer(int64), intent(in) :: n_orbitals, n_weight, n_half
      integer(int64), intent(in) :: job(N_BK, n_job), orbital_at(2, n_fragments)
      integer, intent(in) :: pair(2, n_pairs)
      real(dp), intent(in) :: orbitals(n_orbitals), weight(n_weight)
      real(dp), intent(inout) :: half(n_half)
      real(dp) :: value
      integer(int64) :: w_at, y_at, task, nu, i, q, cols, nl
      integer :: row, j

      call find_job(t, N_BK, BK_BEFORE, n_job, job, row)
      task = t - 1 - job(BK_BEFORE, row)
      cols = job(BK_COLS, row)
      nl = job(BK_NL, row)
      nu = mod(task, cols)
      task = task/cols
      i = mod(task, nl)
      q = task/nl
      w_at = job(BK_W, row) + q*job(BK_STRIDES + 1, row) + i + 1
      y_at = orbital_at(job(BK_RSET, row), pair(job(BK_RIGHT, row), job(BK_FIRST, row) + q + 1)) &
             + job(BK_RSKIP, row)*cols + nu + 1
      value = 0.0_dp
      do j = 0, int(job(BK_NR, row)) - 1
         value = value + weight(w_at + j*nl)*orbitals(y_at + j*cols)
      end do
      half(job(BK_HALF, row) + q*job(BK_STRIDES + 2, row) + i*cols + nu + 1) = value
   end subroutine right_item

   pure subroutine left_item(t, n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, n_half, half, &
                             n_dm, density)
      !! P(mu, nu) = sum_i X(mu, i) half(nu, i)
      !$acc routine seq
      integer, intent(in) :: t, n_job, n_pairs, n_fragments
      integer(int64), intent(in) :: n_orbitals, n_half, n_dm
      integer(int64), intent(in) :: job(N_BK, n_job), orbital_at(2, n_fragments)
      integer, intent(in) :: pair(2, n_pairs)
      real(dp), intent(in) :: orbitals(n_orbitals), half(n_half)
      real(dp), intent(inout) :: density(n_dm)
      real(dp) :: value
      integer(int64) :: h_at, x_at, task, mu, nu, q, rows, cols
      integer :: row, i

      call find_job(t, N_BK, BK_BEFORE2, n_job, job, row)
      task = t - 1 - job(BK_BEFORE2, row)
      rows = job(BK_ROWS, row)
      cols = job(BK_COLS, row)
      mu = mod(task, rows)
      task = task/rows
      nu = mod(task, cols)
      q = task/cols
      h_at = job(BK_HALF, row) + q*job(BK_STRIDES + 2, row) + nu + 1
      x_at = orbital_at(job(BK_LSET, row), pair(job(BK_LEFT, row), job(BK_FIRST, row) + q + 1)) &
             + job(BK_LSKIP, row)*rows + mu + 1
      value = 0.0_dp
      do i = 0, int(job(BK_NL, row)) - 1
         value = value + orbitals(x_at + i*rows)*half(h_at + i*cols)
      end do
      density(job(BK_OUT, row) + q*job(BK_STRIDES + 3, row) + nu*rows + mu + 1) = value
   end subroutine left_item

   ! --------------------------------------------------------------------------------------- one shell on the left moved

   pure subroutine left_moves(la, nb, power, w, m, arm, feel)
      !! What the left shell feels: adds to `feel`
      !!
      !! `m`(k, mb, s) are the integrals with x^i y^j z^l of total power la + s on the left, k = `raised_index`(j, l), those
      !! of s = 1 weighted with 2 a of each primitive. Moving the centre along x gives 2a x^(i+1) - i x^(i-1); a turn about z
      !! takes x^i y^j to i x^(i-1) y^(j+1) - j x^(i+1) y^(j-1), and so on cyclically.
      !$acc routine seq
      integer, intent(in) :: la, nb
      integer, intent(in) :: power(3, (la + 1)*(la + 2)/2)
         !! Of the shell's own components
      real(dp), intent(in) :: w(EFP_MAX_CART, EFP_MAX_CART), m(N_RAISED, EFP_MAX_CART, -1:1)
      real(dp), intent(in) :: arm(3)
      real(dp), intent(inout) :: feel(N_FEEL)
      real(dp) :: x, y, z
      real(dp) :: g(3), t(3)
      integer :: ma, mb, j, l, at, y_up, z_up, y_down, z_down, y_to_z, z_to_y

      g(1) = 0.0_dp
      g(2) = 0.0_dp
      g(3) = 0.0_dp
      t(1) = 0.0_dp
      t(2) = 0.0_dp
      t(3) = 0.0_dp
      do ma = 1, (la + 1)*(la + 2)/2
         x = real(power(1, ma), dp)
         y = real(power(2, ma), dp)
         z = real(power(3, ma), dp)
         j = power(2, ma)
         l = power(3, ma)
         ! Element 1 stands for one that its factor makes zero.
         call raised_index(j, l, at)
         call raised_index(j + 1, l, y_up)
         call raised_index(j, l + 1, z_up)
         call raised_index(j - 1, l, y_down)
         call raised_index(j, l - 1, z_down)
         call raised_index(j - 1, l + 1, y_to_z)
         call raised_index(j + 1, l - 1, z_to_y)
         do mb = 1, nb
            g(1) = g(1) + w(ma, mb)*m(at, mb, 1)
            g(2) = g(2) + w(ma, mb)*m(y_up, mb, 1)
            g(3) = g(3) + w(ma, mb)*m(z_up, mb, 1)
            if (power(1, ma) > 0) then
               g(1) = g(1) - w(ma, mb)*x*m(at, mb, -1)
               t(2) = t(2) - w(ma, mb)*x*m(z_up, mb, 0)
               t(3) = t(3) + w(ma, mb)*x*m(y_up, mb, 0)
            end if
            if (j > 0) then
               g(2) = g(2) - w(ma, mb)*y*m(y_down, mb, -1)
               t(1) = t(1) + w(ma, mb)*y*m(y_to_z, mb, 0)
               t(3) = t(3) - w(ma, mb)*y*m(y_down, mb, 0)
            end if
            if (l > 0) then
               g(3) = g(3) - w(ma, mb)*z*m(z_down, mb, -1)
               t(1) = t(1) - w(ma, mb)*z*m(z_to_y, mb, 0)
               t(2) = t(2) + w(ma, mb)*z*m(z_down, mb, 0)
            end if
         end do
      end do
      feel(1) = feel(1) + g(1)
      feel(2) = feel(2) + g(2)
      feel(3) = feel(3) + g(3)
      feel(4) = feel(4) + t(1) + arm(2)*g(3) - arm(3)*g(2)
      feel(5) = feel(5) + t(2) + arm(3)*g(1) - arm(1)*g(3)
      feel(6) = feel(6) + t(3) + arm(1)*g(2) - arm(2)*g(1)
   end subroutine left_moves

   pure subroutine raised_index(j, l, k)
      !! Position of x^i y^j z^l among the components of one total power; 1 if there is none
      !$acc routine seq
      integer, intent(in) :: j, l
      integer, intent(out) :: k
      k = 1
      if (j >= 0 .and. l >= 0) k = ((j + l)*(j + l + 1))/2 + l + 1
   end subroutine raised_index

   ! ----------------------------------------------------------------------------------- overlap and kinetic energy

   subroutine slopes_overlaps(this, system, block, origin)
      class(efp_pair_slopes_t), intent(inout) :: this
      type(trc_efp_system_t), intent(in) :: system
      type(efp_pair_block_t), intent(in) :: block
      real(dp), intent(in), contiguous :: origin(:, :)
      call overlap_launch(int(this%n_task(3)), this%n_job(1), this%job(:, :, 1), this%n_pairs, block%pair, &
                          system%n_fragments, system%fragment, size(system%shell, 2), system%max_prim, system%shell, &
                          system%shell_e, system%shell_c, system%n_centres, system%centre, origin, this%power, &
                          size(this%density, kind=int64), this%density, this%feel)
   end subroutine slopes_overlaps

   subroutine overlap_launch(n_task, n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                             n_centres, centre, origin, power, n_dm, density, feel)
      integer, intent(in) :: n_task, n_job, n_pairs, n_fragments, n_shells, max_prim, n_centres
      integer(int64), intent(in) :: n_dm
      integer(int64), intent(in) :: job(JOB_ROWS, n_job)
      integer, intent(in) :: pair(2, n_pairs), fragment(N_FR, n_fragments), shell(N_SH, n_shells), power(3, N_POWER)
      real(dp), intent(in) :: e(max_prim, n_shells), c(max_prim, n_shells), centre(3, n_centres), origin(3, n_fragments)
      real(dp), intent(in) :: density(n_dm)
      real(dp), intent(inout) :: feel(N_FEEL, N_PULL, 2, n_pairs)
      integer :: t
      !$acc enter data copyin(job, power, origin)
      do concurrent(t=1:n_task)
         call overlap_item(TRC_DC_INDEX(t), n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                           n_centres, centre, origin, power, n_dm, density, feel)
      end do
      !$acc exit data delete(job, power, origin)
   end subroutine overlap_launch

   pure subroutine overlap_item(t, n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                                n_centres, centre, origin, power, n_dm, density, feel)
      !! One shell of A moved against one of B, for all terms at once. The integrals are those of `trc_efp_integrals`.
      !$acc routine seq
      integer, intent(in) :: t, n_job, n_pairs, n_fragments, n_shells, max_prim, n_centres
      integer(int64), intent(in) :: n_dm
      integer(int64), intent(in) :: job(JOB_ROWS, n_job)
      integer, intent(in) :: pair(2, n_pairs), fragment(N_FR, n_fragments), shell(N_SH, n_shells), power(3, N_POWER)
      real(dp), intent(in) :: e(max_prim, n_shells), c(max_prim, n_shells), centre(3, n_centres), origin(3, n_fragments)
      real(dp), intent(in) :: density(n_dm)
      real(dp), intent(inout) :: feel(N_FEEL, N_PULL, 2, n_pairs)

      real(dp) :: s(0:MAX_BRA, 0:EFP_LMAX + 2, 3), k(0:MAX_BRA, 0:EFP_LMAX, 3)
      real(dp) :: m_s(N_RAISED, EFP_MAX_CART, -1:1), m_t(N_RAISED, EFP_MAX_CART, -1:1), w(EFP_MAX_CART, EFP_MAX_CART)
      real(dp) :: a, b, p, half, r2, factor, scale, pa, pb, x, y, z
      real(dp) :: ra(3), rb(3), arm(3), mine(N_FEEL, N_PULL)
      integer(int64) :: at, stride
      integer :: row, task, n, q, fa, fb, ish, jsh, la, lb, ki, kj, axis, i, j, l, r, ma, mb, na, nb, first_a, first_b, &
                 which, term, ix, iy, iz, jx, jy, jz

      call find_job(t, JOB_ROWS, JOB_BEFORE, n_job, job, row)
      task = int(t - 1 - job(JOB_BEFORE, row))
      n = int(job(JOB_PAIRS, row))
      q = mod(task, n)
      task = task/n
      fa = pair(1, int(job(JOB_FIRST, row)) + q + 1)
      fb = pair(2, int(job(JOB_FIRST, row)) + q + 1)
      ish = fragment(FR_SHELL, fa) + task/int(job(JOB_NRIGHT, row)) + 1
      jsh = fragment(FR_SHELL, fb) + mod(task, int(job(JOB_NRIGHT, row))) + 1
      la = shell(SH_L, ish)
      lb = shell(SH_L, jsh)
      na = ((la + 1)*(la + 2))/2
      nb = ((lb + 1)*(lb + 2))/2
      r2 = 0.0_dp
      do axis = 1, 3
         ra(axis) = centre(axis, fragment(FR_CENTRE, fa) + shell(SH_CENTRE, ish) + 1)
         rb(axis) = centre(axis, fragment(FR_CENTRE, fb) + shell(SH_CENTRE, jsh) + 1)
         arm(axis) = ra(axis) - origin(axis, fa)
         r2 = r2 + (ra(axis) - rb(axis))**2
      end do
      do r = -1, 1
         do mb = 1, nb
            do ma = 1, N_RAISED
               m_s(ma, mb, r) = 0.0_dp
               m_t(ma, mb, r) = 0.0_dp
            end do
         end do
      end do
      first_a = (la*(la + 1)*(la + 2))/6
      first_b = (lb*(lb + 1)*(lb + 2))/6

      do ki = 1, shell(SH_NP, ish)
         a = e(ki, ish)
         do kj = 1, shell(SH_NP, jsh)
            b = e(kj, jsh)
            p = a + b
            if (a*b/p*r2 > EXPONENT_CUT) cycle
            half = 0.5_dp/p
            factor = c(ki, ish)*c(kj, jsh)*exp(-a*b/p*r2)*(PI/p)*sqrt(PI/p)
            do axis = 1, 3
               pa = b/p*(rb(axis) - ra(axis))
               pb = a/p*(ra(axis) - rb(axis))
               s(0, 0, axis) = 1.0_dp
               do i = 1, la + 1
                  x = pa*s(i - 1, 0, axis)
                  if (i > 1) x = x + half*real(i - 1, dp)*s(i - 2, 0, axis)
                  s(i, 0, axis) = x
               end do
               do j = 1, lb + 2
                  do i = 0, la + 1
                     x = pb*s(i, j - 1, axis)
                     if (j > 1) x = x + half*real(j - 1, dp)*s(i, j - 2, axis)
                     if (i > 0) x = x + half*real(i, dp)*s(i - 1, j - 1, axis)
                     s(i, j, axis) = x
                  end do
               end do
               do j = 0, lb
                  do i = 0, la + 1
                     x = b*real(2*j + 1, dp)*s(i, j, axis) - 2.0_dp*b*b*s(i, j + 2, axis)
                     if (j > 1) x = x - 0.5_dp*real(j*(j - 1), dp)*s(i, j - 2, axis)
                     k(i, j, axis) = x
                  end do
               end do
            end do
            do r = -1, 1
               l = la + r
               if (l < 0) cycle
               scale = factor
               if (r == 1) scale = 2.0_dp*a*factor
               do mb = 1, nb
                  jx = power(1, first_b + mb)
                  jy = power(2, first_b + mb)
                  jz = power(3, first_b + mb)
                  ma = 0
                  do i = 0, l
                     ix = l - i
                     do iz = 0, i
                        iy = i - iz
                        ma = ma + 1
                        x = s(ix, jx, 1)
                        y = s(iy, jy, 2)
                        z = s(iz, jz, 3)
                        m_s(ma, mb, r) = m_s(ma, mb, r) + scale*x*y*z
                        m_t(ma, mb, r) = m_t(ma, mb, r) + scale*(k(ix, jx, 1)*y*z + x*k(iy, jy, 2)*z + x*y*k(iz, jz, 3))
                     end do
                  end do
               end do
            end do
         end do
      end do

      do term = 1, N_PULL
         do i = 1, N_FEEL
            mine(i, term) = 0.0_dp
         end do
      end do
      stride = int(fragment(FR_NAO, fa), int64)*fragment(FR_NAO, fb)
      at = job(JOB_AT, row) + q*job(JOB_STRIDE, row) + shell(SH_AO, ish) + int(shell(SH_AO, jsh), int64)*fragment(FR_NAO, fa)
      do which = int(job(JOB_LOW, row)), int(job(JOB_HIGH, row))
         do mb = 1, nb
            do ma = 1, na
               w(ma, mb) = density(at + ma + int(mb - 1, int64)*fragment(FR_NAO, fa))
            end do
         end do
         at = at + stride
         term = PULL_TRANSFER
         if (which <= W_T_REPULSION) term = PULL_REPULSION
         if (which == W_S_DISPERSION) term = PULL_DISPERSION
         if (which == W_T_REPULSION .or. which >= W_T_ALL_OCC) then
            call left_moves(la, nb, power(1, first_a + 1), w, m_t, arm, mine(1, term))
         else
            call left_moves(la, nb, power(1, first_a + 1), w, m_s, arm, mine(1, term))
         end if
      end do
      q = int(job(JOB_FIRST, row)) + q + 1
      do term = 1, N_PULL
         do i = 1, N_FEEL
            !$acc atomic update
            feel(i, term, 1, q) = feel(i, term, 1, q) + mine(i, term)
         end do
      end do
   end subroutine overlap_item

   ! ------------------------------------------------------------------------------------------ multipole potential

   subroutine slopes_potentials(this, system, block, origin)
      class(efp_pair_slopes_t), intent(inout) :: this
      type(trc_efp_system_t), intent(in) :: system
      type(efp_pair_block_t), intent(in) :: block
      real(dp), intent(in), contiguous :: origin(:, :)
      if (this%n_task(4) == 0) return
      call boys_init()
      call potential_launch(int(this%n_task(4)), this%n_job(2), this%job(:, :, 2), this%n_pairs, block%pair, &
                            system%n_fragments, system%fragment, size(system%shell, 2), system%max_prim, system%shell, &
                            system%shell_e, system%shell_c, system%n_centres, system%centre, origin, system%n_points, &
                            system%points, this%power, this%hermite, size(this%density, kind=int64), this%density, this%feel)
   end subroutine slopes_potentials

   subroutine potential_launch(n_task, n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                               n_centres, centre, origin, n_points, points, power, hermite, n_dm, density, feel)
      integer, intent(in) :: n_task, n_job, n_pairs, n_fragments, n_shells, max_prim, n_centres, n_points
      integer(int64), intent(in) :: n_dm
      integer(int64), intent(in) :: job(JOB_ROWS, n_job)
      integer, intent(in) :: pair(2, n_pairs), fragment(N_FR, n_fragments), shell(N_SH, n_shells), power(3, N_POWER)
      integer, intent(in) :: hermite(N_STEP, N_HERMITE)
      real(dp), intent(in) :: e(max_prim, n_shells), c(max_prim, n_shells), centre(3, n_centres), origin(3, n_fragments)
      real(dp), intent(in) :: points(N_PT, n_points), density(n_dm)
      real(dp), intent(inout) :: feel(N_FEEL, N_PULL, 2, n_pairs)
      integer :: t
      !$acc enter data copyin(job, power, hermite, origin)
      do concurrent(t=1:n_task)
         call potential_item(TRC_DC_INDEX(t), n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, &
                             c, n_centres, centre, origin, n_points, points, power, hermite, n_dm, density, feel)
      end do
      !$acc exit data delete(job, power, hermite, origin)
   end subroutine potential_launch

   pure subroutine potential_item(t, n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                                  n_centres, centre, origin, n_points, points, power, hermite, n_dm, density, feel)
      !! One shell of the donor moved, against one of the acceptor or of the donor itself, in the acceptor's potential.
      !! Between two shells of the donor V is symmetric: moving the left one of every ordered pair, with P + P^T, is moving
      !! both.
      !$acc routine seq
      integer, intent(in) :: t, n_job, n_pairs, n_fragments, n_shells, max_prim, n_centres, n_points
      integer(int64), intent(in) :: n_dm
      integer(int64), intent(in) :: job(JOB_ROWS, n_job)
      integer, intent(in) :: pair(2, n_pairs), fragment(N_FR, n_fragments), shell(N_SH, n_shells), power(3, N_POWER)
      integer, intent(in) :: hermite(N_STEP, N_HERMITE)
      real(dp), intent(in) :: e(max_prim, n_shells), c(max_prim, n_shells), centre(3, n_centres), origin(3, n_fragments)
      real(dp), intent(in) :: points(N_PT, n_points), density(n_dm)
      real(dp), intent(inout) :: feel(N_FEEL, N_PULL, 2, n_pairs)

      real(dp) :: field(N_DENSITY), d(0:MAX_DENSITY, 0:MAX_BRA, 0:EFP_LMAX, 3)
      real(dp) :: m(N_RAISED, EFP_MAX_CART, -1:1), w(EFP_MAX_CART, EFP_MAX_CART)
      real(dp) :: a, b, p, r2, factor, scale, value, ex, exy
      real(dp) :: ra(3), rb(3), arm(3), centre_p(3), mine(N_FEEL)
      integer(int64) :: at, start
      integer :: row, task, n, q, side, left, right, source, ish, jsh, la, lb, ki, kj, axis, ma, mb, na, nb, nrow
      integer :: first_a, first_b, tx, uy, vz, ix, iy, iz, jx, jy, jz, i, k, l, r, order

      call find_job(t, JOB_ROWS, JOB_BEFORE, n_job, job, row)
      task = int(t - 1 - job(JOB_BEFORE, row))
      n = int(job(JOB_PAIRS, row))
      q = mod(task, n)
      task = task/n
      side = int(job(JOB_LEFT, row))
      left = pair(side, int(job(JOB_FIRST, row)) + q + 1)
      right = pair(int(job(JOB_RIGHT, row)), int(job(JOB_FIRST, row)) + q + 1)
      source = pair(3 - side, int(job(JOB_FIRST, row)) + q + 1)
      ish = fragment(FR_SHELL, left) + task/int(job(JOB_NRIGHT, row)) + 1
      jsh = fragment(FR_SHELL, right) + mod(task, int(job(JOB_NRIGHT, row))) + 1
      la = shell(SH_L, ish)
      lb = shell(SH_L, jsh)
      na = ((la + 1)*(la + 2))/2
      nb = ((lb + 1)*(lb + 2))/2
      nrow = fragment(FR_NAO, left)
      r2 = 0.0_dp
      do axis = 1, 3
         ra(axis) = centre(axis, fragment(FR_CENTRE, left) + shell(SH_CENTRE, ish) + 1)
         rb(axis) = centre(axis, fragment(FR_CENTRE, right) + shell(SH_CENTRE, jsh) + 1)
         arm(axis) = ra(axis) - origin(axis, left)
         r2 = r2 + (ra(axis) - rb(axis))**2
      end do
      do r = -1, 1
         do mb = 1, nb
            do ma = 1, N_RAISED
               m(ma, mb, r) = 0.0_dp
            end do
         end do
      end do
      first_a = (la*(la + 1)*(la + 2))/6
      first_b = (lb*(lb + 1)*(lb + 2))/6
      order = la + lb + 1

      do ki = 1, shell(SH_NP, ish)
         a = e(ki, ish)
         do kj = 1, shell(SH_NP, jsh)
            b = e(kj, jsh)
            p = a + b
            if (a*b/p*r2 > EXPONENT_CUT) cycle
            factor = c(ki, ish)*c(kj, jsh)*exp(-a*b/p*r2)*2.0_dp*PI/p
            do axis = 1, 3
               centre_p(axis) = (a*ra(axis) + b*rb(axis))/p
               call hermite_expansion(la + 1, lb, centre_p(axis) - ra(axis), centre_p(axis) - rb(axis), 0.5_dp/p, &
                                      d(0, 0, 0, axis))
            end do
            do k = 1, N_DENSITY
               field(k) = 0.0_dp
            end do
            do k = fragment(FR_POINT, source) + 1, fragment(FR_POINT, source) + fragment(FR_NPOINT, source)
               call add_point(order, p, centre_p, points(1, k), hermite, field)
            end do
            do r = -1, 1
               l = la + r
               if (l < 0) cycle
               scale = factor
               if (r == 1) scale = 2.0_dp*a*factor
               do mb = 1, nb
                  jx = power(1, first_b + mb)
                  jy = power(2, first_b + mb)
                  jz = power(3, first_b + mb)
                  ma = 0
                  do i = 0, l
                     ix = l - i
                     do iz = 0, i
                        iy = i - iz
                        ma = ma + 1
                        value = 0.0_dp
                        do tx = 0, ix + jx
                           ex = d(tx, ix, jx, 1)
                           do uy = 0, iy + jy
                              exy = ex*d(uy, iy, jy, 2)
                              do vz = 0, iz + jz
                                 k = hermite_index(tx, uy, vz)
                                 value = value + exy*d(vz, iz, jz, 3)*field(k)
                              end do
                           end do
                        end do
                        m(ma, mb, r) = m(ma, mb, r) + scale*value
                     end do
                  end do
               end do
            end do
         end do
      end do

      start = job(JOB_AT, row) + q*job(JOB_STRIDE, row)
      at = start + shell(SH_AO, ish) + int(shell(SH_AO, jsh), int64)*nrow
      do mb = 1, nb
         do ma = 1, na
            w(ma, mb) = density(at + ma + int(mb - 1, int64)*nrow)
         end do
      end do
      if (left == right) then
         at = start + shell(SH_AO, jsh) + int(shell(SH_AO, ish), int64)*nrow
         do mb = 1, nb
            do ma = 1, na
               w(ma, mb) = w(ma, mb) + density(at + mb + int(ma - 1, int64)*nrow)
            end do
         end do
      end if
      do i = 1, N_FEEL
         mine(i) = 0.0_dp
      end do
      call left_moves(la, nb, power(1, first_a + 1), w, m, arm, mine)
      q = int(job(JOB_FIRST, row)) + q + 1
      do i = 1, N_FEEL
         !$acc atomic update
         feel(i, PULL_TRANSFER, side, q) = feel(i, PULL_TRANSFER, side, q) + mine(i)
      end do
   end subroutine potential_item

#include "inc/trc_boys_eval.inc"
#include "inc/trc_efp_hermite.inc"

end module trc_efp_slopes
