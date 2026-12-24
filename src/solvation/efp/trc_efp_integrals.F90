!
! One-electron integrals between fragments, in their orbitals: overlap, kinetic energy, and the potential of a fragment's
! multipoles.
!
! What is computed, and the rank the potential stops at, are metalquicha's (mqc_czt_efp_pair, MIT), which takes the integrals
! from libcint pair by pair. The recurrences here are Obara and Saika's for the overlaps and McMurchie and Davidson's for
! the potential.
#include "inc/trc_dc_index.inc"

module trc_efp_integrals
   !! Matrices over the orbitals of many fragment pairs at once.
   !!
   !! **Which pairs.** `efp_integrals_close_pairs` keeps the fragment pairs whose orbitals can overlap by more than a cut.
   !! The energies built from these matrices are of second order in an overlap.
   !!
   !! **Launches.** A block of pairs takes four: overlap and kinetic energy, multipole potential, and the two halves of the
   !! transformation to orbitals. The pair is part of the task index. Pairs of the same two potentials are neighbours, and
   !! of one shell pair the tasks of all such pairs run side by side: they have the same class and the same primitives.
   !! A task finds its job (one matrix of one group of alike pairs) by bisection, so no task list is stored.
   !!
   !! **Ownership.** A shell pair owns its part of a matrix, and an orbital pair its element: no atomics.
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use trc_boys, only: BOYS_MMAX, boys_table, BOYS_NCHEB, BOYS_NGRID, BOYS_TMAX, BOYS_DT, BOYS_DTINV, boys_init
   use trc_cart, only: cart_ncart_of
   use trc_cart_perm, only: cart_perm_powers
   use trc_constants, only: PI
   use trc_efp_potential, only: EFP_LMAX, EFP_MAX_CART
   use trc_efp_system, only: trc_efp_system_t, N_FR, N_SH, N_BD, N_PT, FR_TYPE, FR_POINT, FR_NPOINT, FR_NLMO, FR_SHELL, &
                             FR_NSHELL, FR_NAO, FR_NOCC, FR_NMO, FR_CENTRE, SH_L, SH_NP, SH_AO, SH_CENTRE, BD_EXP, BD_SUM, &
                             BD_OCC, BD_ALL, PT_X, PT_Q, PT_D, PT_QUAD
   use trc_error, only: error_t, ERROR_VALIDATION
   implicit none
   private

   public :: efp_pair_block_t
   public :: efp_integrals_close_pairs
   public :: efp_integrals_pair_words
   public :: GROUP_FIRST, GROUP_STRIDE, GROUP_MO, N_GROUP
   public :: WANT_LMO, WANT_TRANSFER, WANT_SELF

   ! The orbital matrices of a pair (A, B). "All" is every canonical orbital; a potential is named by its source.
   integer, parameter, public :: MO_S = 1            ! <localised A | localised B>
   integer, parameter, public :: MO_T = 2            ! the kinetic energy between them
   integer, parameter, public :: MO_S_ALL = 3        ! <all A | all B>
   integer, parameter, public :: MO_T_OCC_ALL = 4    ! <occupied A | T | all B>
   integer, parameter, public :: MO_T_ALL_OCC = 5    ! <all A | T | occupied B>
   integer, parameter, public :: MO_VB_AB = 6        ! <occupied A | V of B | virtual B>
   integer, parameter, public :: MO_VA_AB = 7        ! <virtual A | V of A | occupied B>
   integer, parameter, public :: MO_VB_AA = 8        ! <occupied A | V of B | all A>
   integer, parameter, public :: MO_VA_BB = 9        ! <occupied B | V of A | all B>
   integer, parameter, public :: MO_T_SELF = 10      ! <all A | T | all A>, of a pair (A, A)
   integer, parameter :: N_MO = 10

   integer, parameter :: WANT_LMO = 1, WANT_TRANSFER = 2, WANT_SELF = 4
      !! What a block computes, to be added up

   ! A group of alike pairs: pairs before it, elements of `mo` from one of its pairs to the next, and the element before the
   ! first pair's matrix MO_x in GROUP_MO + MO_x.
   integer, parameter :: GROUP_FIRST = 1, GROUP_STRIDE = 2, GROUP_MO = 2, N_GROUP = GROUP_MO + N_MO

   ! An integral job: one matrix (or the overlap and, right behind it, the kinetic energy) of a group. `side` is 1 for A.
   integer, parameter :: JOB_BEFORE = 1, JOB_PAIRS = 2, JOB_FIRST = 3, JOB_AT = 4, JOB_STRIDE = 5, JOB_LEFT = 6, &
                         JOB_RIGHT = 7, JOB_SOURCE = 8, JOB_NLEFT = 9, JOB_NRIGHT = 10, JOB_ROWS = 10
   ! A transformation job: X^T M Y, M of (rows, columns) functions
   integer, parameter :: TR_BEFORE = 1, TR_BEFORE2 = 2, TR_PAIRS = 3, TR_FIRST = 4, TR_M = 5, TR_M_STRIDE = 6, TR_ROWS = 7, &
                         TR_COLS = 8, TR_LEFT = 9, TR_LSET = 10, TR_LSKIP = 11, TR_NL = 12, TR_RIGHT = 13, TR_RSET = 14, &
                         TR_RSKIP = 15, TR_NR = 16, TR_HALF = 17, TR_HALF_STRIDE = 18, TR_OUT = 19, TR_OUT_STRIDE = 20, &
                         N_TR = 20
   integer, parameter :: LOCALISED = 1, CANONICAL = 2
      !! Orbital sets, the rows of the system's `orbital_at`

   integer, parameter :: MAX_JOBS = 4, MAX_TRANSFORMS = 9
      !! In one group

   real(dp), parameter :: EXPONENT_CUT = 40.0_dp
      !! A primitive pair with a b/(a + b) R^2 above this, a prefactor below 5e-18, is skipped
   integer, parameter :: MAX_DERIVATIVE = 2
      !! Of the potential of a point charge: the quadrupole's
   integer, parameter :: MAX_HERMITE = 2*EFP_LMAX + MAX_DERIVATIVE
   integer, parameter :: N_HERMITE = (MAX_HERMITE + 1)*(MAX_HERMITE + 2)*(MAX_HERMITE + 3)/6
   integer, parameter :: MAX_DENSITY = 2*EFP_LMAX
   integer, parameter :: N_DENSITY = (MAX_DENSITY + 1)*(MAX_DENSITY + 2)*(MAX_DENSITY + 3)/6
   integer, parameter :: N_STEP = 7
      !! Rows of `hermite`: the axis a Hermite index is lowered along, the indices one and two below it, the factor of the
      !! second, and the indices one above along x, y and z
   integer, parameter :: N_BUFFER = 3
      !! Buffers a block has: `ao`, `half` and `mo`
   integer, parameter :: N_POWER = (EFP_LMAX + 1)*(EFP_LMAX + 2)*(EFP_LMAX + 3)/6

   type :: efp_pair_block_t
      integer :: n_pairs = 0
      integer :: n_groups = 0
      integer :: n_transform = 0
      integer :: n_job(2) = 0
         !! Integral jobs: overlap and kinetic energy, then potentials
      integer(int64) :: n_task(4) = 0
         !! Of the four launches
      integer(int64) :: n_ao = 0, n_half = 0, n_mo = 0
      logical :: mapped = .false.
      integer, allocatable :: pair(:, :)
         !! (2, n_pairs) the fragments, sorted by their potentials
      integer, allocatable :: pair_group(:)
      integer(int64), allocatable :: group(:, :)
         !! (N_GROUP, n_groups)
      integer(int64), allocatable :: job(:, :, :)
         !! (JOB_ROWS, jobs, 2)
      integer(int64), allocatable :: transform(:, :)
         !! (N_TR, n_transform)
      integer :: hermite(N_STEP, N_HERMITE) = 0
      integer :: power(3, N_POWER) = 0
      real(dp), allocatable :: ao(:), half(:), mo(:)
         !! On the device only
   contains
      procedure :: plan => block_plan
      procedure :: overlaps => block_overlaps
      procedure :: potentials => block_potentials
      procedure :: to_orbitals => block_to_orbitals
      procedure :: release => block_release
   end type efp_pair_block_t

   type :: group_plan_t
      !! The jobs of one pair of a group, with offsets that count from the pair's own start
      integer :: n_transform = 0
      integer :: n_job(2) = 0
      integer(int64) :: used(N_BUFFER) = 0
         !! Length of the pair's part of each buffer
      integer(int64) :: job(JOB_ROWS, MAX_JOBS, 2) = 0
      integer(int64) :: transform(N_TR, MAX_TRANSFORMS) = 0
      integer(int64) :: group(N_GROUP) = 0
   end type group_plan_t

contains

   ! ------------------------------------------------------------------------------------------------ close pairs

   subroutine efp_integrals_close_pairs(system, cut, pairs, error)
      !! The fragment pairs (A, B), A < B, of which some shell pair may contribute more than `cut` to an orbital overlap,
      !! sorted by the two potentials
      type(trc_efp_system_t), intent(in) :: system
      real(dp), intent(in) :: cut
      integer, allocatable, intent(out) :: pairs(:, :)
         !! (2, close pairs)
      type(error_t), intent(inout) :: error
      integer, allocatable :: near(:), start(:)
      integer :: n, t, a, b, key, n_task

      n = system%n_fragments
      if (int(n, int64)*(n/2) > huge(1)) then
         call error%set(ERROR_VALIDATION, "fragment interaction: "//to_string(n)//" fragments are more than the pair "// &
                        "index holds")
         return
      end if
      n_task = n*(n/2)
      allocate (near(max(1, n_task)), source=0)
      if (n_task > 0) call close_launch(n_task, n, system%fragment, size(system%shell, 2), system%shell, &
                                        system%shell_bound, system%n_centres, system%centre, cut, near)

      ! A counting sort on the pair of potentials
      allocate (start(0:system%n_types**2), source=0)
      do t = 1, n_task
         if (near(t) == 0) cycle
         call pair_of(t, n, a, b)
         key = pair_key(system, a, b)
         start(key) = start(key) + 1
      end do
      do key = 1, system%n_types**2
         start(key) = start(key) + start(key - 1)
      end do
      allocate (pairs(2, start(system%n_types**2)))
      do t = n_task, 1, -1
         if (near(t) == 0) cycle
         call pair_of(t, n, a, b)
         key = pair_key(system, a, b)
         pairs(:, start(key)) = [a, b]
         start(key) = start(key) - 1
      end do
   end subroutine efp_integrals_close_pairs

   pure function pair_key(system, a, b) result(key)
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: a, b
      integer :: key
      key = (system%fragment(FR_TYPE, a) - 1)*system%n_types + system%fragment(FR_TYPE, b)
   end function pair_key

   pure subroutine pair_of(t, n, a, b)
      !! Task t of n (n/2): a fragment and the one k behind it, cyclically, in ascending order. With an even n the farthest
      !! partner is met twice; the second time a = b = 0.
      !$acc routine seq
      integer, intent(in) :: t, n
      integer, intent(out) :: a, b
      integer :: i, k, j
      i = mod(t - 1, n) + 1
      k = (t - 1)/n + 1
      j = mod(i + k - 1, n) + 1
      a = min(i, j)
      b = max(i, j)
      if (2*k == n .and. i > k) then
         a = 0
         b = 0
      end if
   end subroutine pair_of

   subroutine close_launch(n_task, n, fragment, n_shells, shell, bound, n_centres, centre, cut, near)
      integer, intent(in) :: n_task, n, n_shells, n_centres
      integer, intent(in) :: fragment(N_FR, n), shell(N_SH, n_shells)
      real(dp), intent(in) :: cut
      real(dp), intent(in) :: bound(N_BD, n_shells), centre(3, n_centres)
      integer, intent(inout) :: near(n_task)
      integer :: t
      !$acc enter data create(near)
      do concurrent(t=1:n_task)
         call close_item(TRC_DC_INDEX(t), n_task, n, fragment, n_shells, shell, bound, n_centres, centre, cut, near)
      end do
      !$acc update self(near)
      !$acc exit data delete(near)
   end subroutine close_launch

   pure subroutine close_item(t, n_task, n, fragment, n_shells, shell, bound, n_centres, centre, cut, near)
      !! An estimate of each shell pair from its two most diffuse primitives carrying all of the contraction: their overlap
      !! at the distance, times the powers of the distance the components have, times the largest coefficients of an
      !! occupied orbital on one side and any orbital on the other
      !$acc routine seq
      integer, intent(in) :: t, n_task, n, n_shells, n_centres
      integer, intent(in) :: fragment(N_FR, n), shell(N_SH, n_shells)
      real(dp), intent(in) :: cut
      real(dp), intent(in) :: bound(N_BD, n_shells), centre(3, n_centres)
      integer, intent(inout) :: near(n_task)
      real(dp) :: ea, eb, p, r, r2, weight, value
      integer :: a, b, i, j, ca, cb, c

      near(t) = 0
      call pair_of(t, n, a, b)
      if (a == 0) return
      do i = fragment(FR_SHELL, a) + 1, fragment(FR_SHELL, a) + fragment(FR_NSHELL, a)
         ca = fragment(FR_CENTRE, a) + shell(SH_CENTRE, i) + 1
         ea = bound(BD_EXP, i)
         do j = fragment(FR_SHELL, b) + 1, fragment(FR_SHELL, b) + fragment(FR_NSHELL, b)
            cb = fragment(FR_CENTRE, b) + shell(SH_CENTRE, j) + 1
            eb = bound(BD_EXP, j)
            r2 = 0.0_dp
            do c = 1, 3
               r2 = r2 + (centre(c, ca) - centre(c, cb))**2
            end do
            p = ea + eb
            r = sqrt(r2)
            weight = max(bound(BD_OCC, i)*bound(BD_ALL, j), bound(BD_ALL, i)*bound(BD_OCC, j))
            value = weight*bound(BD_SUM, i)*bound(BD_SUM, j)*(PI/p)*sqrt(PI/p)*exp(-ea*eb/p*r2) &
                    *(eb/p*r + 1.0_dp/sqrt(p))**shell(SH_L, i)*(ea/p*r + 1.0_dp/sqrt(p))**shell(SH_L, j)
            if (value > cut) then
               near(t) = 1
               return
            end if
         end do
      end do
   end subroutine close_item

   ! --------------------------------------------------------------------------------------------- planning a block

   function efp_integrals_pair_words(system, pair, want) result(words)
      !! Real numbers one pair needs on the device
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: want
      integer, intent(in) :: pair(2)
      integer(int64) :: words
      type(group_plan_t) :: plan
      call plan_group(system, pair, want, plan)
      words = sum(plan%used)
   end function efp_integrals_pair_words

   subroutine block_plan(this, system, pairs, want, error)
      !! Lay out the matrices `want` (WANT_x, added) of `pairs`, which must be sorted by potentials, and make room for them.
      !! The caller has checked that they fit.
      class(efp_pair_block_t), intent(inout) :: this
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: pairs(:, :)
      integer, intent(in) :: want
      type(error_t), intent(inout) :: error

      type(group_plan_t) :: plan
      integer(int64) :: n
      integer(int64) :: used_before(N_BUFFER)
      integer :: first, last, kind, k, pass

      call this%release()
      this%n_pairs = size(pairs, 2)
      this%pair = pairs
      allocate (this%pair_group(this%n_pairs))
      call hermite_steps(this%hermite)
      call shell_powers(this%power)
      do pass = 1, 2
         this%n_groups = 0
         this%n_job = 0
         this%n_transform = 0
         this%n_task = 0
         used_before = 0
         last = 0
         do while (last < this%n_pairs)
            first = last + 1
            do last = first, this%n_pairs - 1
               if (pair_key(system, pairs(1, last + 1), pairs(2, last + 1)) /= &
                   pair_key(system, pairs(1, first), pairs(2, first))) exit
            end do
            last = min(last, this%n_pairs)
            n = last - first + 1
            call plan_group(system, pairs(:, first), want, plan)
            this%n_groups = this%n_groups + 1
            this%pair_group(first:last) = this%n_groups
            do kind = 1, 2
               do k = 1, plan%n_job(kind)
                  this%n_job(kind) = this%n_job(kind) + 1
                  plan%job(JOB_BEFORE, k, kind) = this%n_task(kind)
                  plan%job(JOB_PAIRS, k, kind) = n
                  plan%job(JOB_FIRST, k, kind) = first - 1
                  plan%job(JOB_AT, k, kind) = plan%job(JOB_AT, k, kind) + used_before(1)
                  plan%job(JOB_STRIDE, k, kind) = plan%used(1)
                  this%n_task(kind) = this%n_task(kind) + n*n_shell_pairs(plan%job(:, k, kind))
                  if (pass == 2) this%job(:, this%n_job(kind), kind) = plan%job(:, k, kind)
               end do
            end do
            do k = 1, plan%n_transform
               this%n_transform = this%n_transform + 1
               associate (row => plan%transform(:, k))
                  row(TR_BEFORE) = this%n_task(3)
                  row(TR_BEFORE2) = this%n_task(4)
                  row(TR_PAIRS) = n
                  row(TR_FIRST) = first - 1
                  row(TR_M) = row(TR_M) + used_before(1)
                  row(TR_HALF) = row(TR_HALF) + used_before(2)
                  row(TR_OUT) = row(TR_OUT) + used_before(3)
                  row([TR_M_STRIDE, TR_HALF_STRIDE, TR_OUT_STRIDE]) = plan%used
                  this%n_task(3) = this%n_task(3) + n*row(TR_COLS)*row(TR_NL)
                  this%n_task(4) = this%n_task(4) + n*row(TR_NL)*row(TR_NR)
                  if (pass == 2) this%transform(:, this%n_transform) = row
               end associate
            end do
            if (pass == 2) then
               plan%group(GROUP_FIRST) = first - 1
               plan%group(GROUP_STRIDE) = plan%used(3)
               plan%group(GROUP_MO + 1:) = plan%group(GROUP_MO + 1:) + used_before(3)
               this%group(:, this%n_groups) = plan%group
            end if
            used_before = used_before + n*plan%used
         end do
         if (pass == 1) then
            allocate (this%group(N_GROUP, this%n_groups))
            allocate (this%job(JOB_ROWS, max(1, maxval(this%n_job)), 2), source=0_int64)
            allocate (this%transform(N_TR, max(1, this%n_transform)), source=0_int64)
         end if
      end do
      if (maxval(this%n_task) > huge(1)) then
         call error%set(ERROR_VALIDATION, "fragment interaction: "//to_string(this%n_pairs)//" fragment pairs give "// &
                        to_string(maxval(this%n_task))//" tasks, more than an index holds: lower the memory limit")
         return
      end if
      this%n_ao = used_before(1)
      this%n_half = used_before(2)
      this%n_mo = used_before(3)
      allocate (this%ao(max(1_int64, this%n_ao)), this%half(max(1_int64, this%n_half)), this%mo(max(1_int64, this%n_mo)))
      !$acc enter data copyin(this%pair, this%pair_group, this%group, this%job, this%transform)
      !$acc enter data create(this%ao, this%half, this%mo)
      this%mapped = .true.
   end subroutine block_plan

   subroutine block_release(this)
      class(efp_pair_block_t), intent(inout) :: this
      if (this%mapped) then
         !$acc exit data delete(this%pair, this%pair_group, this%group, this%job, this%transform)
         !$acc exit data delete(this%ao, this%half, this%mo)
         this%mapped = .false.
      end if
      if (allocated(this%pair)) deallocate (this%pair)
      if (allocated(this%pair_group)) deallocate (this%pair_group)
      if (allocated(this%group)) deallocate (this%group)
      if (allocated(this%job)) deallocate (this%job)
      if (allocated(this%transform)) deallocate (this%transform)
      if (allocated(this%ao)) deallocate (this%ao, this%half, this%mo)
      this%n_pairs = 0
   end subroutine block_release

   pure function n_shell_pairs(job) result(n)
      !! A block of one fragment with itself is symmetric, and only its lower triangle is computed
      integer(int64), intent(in) :: job(JOB_ROWS)
      integer(int64) :: n
      n = job(JOB_NLEFT)*job(JOB_NRIGHT)
      if (job(JOB_SOURCE) > 0 .and. job(JOB_LEFT) == job(JOB_RIGHT)) n = (job(JOB_NLEFT)*(job(JOB_NLEFT) + 1))/2
   end function n_shell_pairs

   subroutine plan_group(system, pair, want, plan)
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: want
      integer, intent(in) :: pair(2)
      type(group_plan_t), intent(out) :: plan
      integer(int64) :: s_at, t_at
      integer(int64) :: v_at(MAX_JOBS)
      integer :: nao(2), nsh(2), nlmo(2), nocc(2), nmo(2)

      nao = system%fragment(FR_NAO, pair)
      nsh = system%fragment(FR_NSHELL, pair)
      nlmo = system%fragment(FR_NLMO, pair)
      nocc = system%fragment(FR_NOCC, pair)
      nmo = system%fragment(FR_NMO, pair)

      s_at = 0
      t_at = int(nao(1), int64)*nao(2)
      call add_job(1, 1, 2, 0)
      plan%used(1) = 2*t_at
      if (iand(want, WANT_LMO) /= 0) then
         call add_transform(MO_S, s_at, [1, LOCALISED, 0, nlmo(1)], [2, LOCALISED, 0, nlmo(2)])
         call add_transform(MO_T, t_at, [1, LOCALISED, 0, nlmo(1)], [2, LOCALISED, 0, nlmo(2)])
      end if
      if (iand(want, WANT_SELF) /= 0) then
         call add_transform(MO_T_SELF, t_at, [1, CANONICAL, 0, nmo(1)], [2, CANONICAL, 0, nmo(2)])
      end if
      if (iand(want, WANT_TRANSFER) /= 0) then
         call add_potential(1, 1, 2, 2)
         call add_potential(2, 1, 2, 1)
         call add_potential(3, 1, 1, 2)
         call add_potential(4, 2, 2, 1)
         call add_transform(MO_S_ALL, s_at, [1, CANONICAL, 0, nmo(1)], [2, CANONICAL, 0, nmo(2)])
         call add_transform(MO_T_OCC_ALL, t_at, [1, CANONICAL, 0, nocc(1)], [2, CANONICAL, 0, nmo(2)])
         call add_transform(MO_T_ALL_OCC, t_at, [1, CANONICAL, 0, nmo(1)], [2, CANONICAL, 0, nocc(2)])
         call add_transform(MO_VB_AB, v_at(1), [1, CANONICAL, 0, nocc(1)], [2, CANONICAL, nocc(2), nmo(2) - nocc(2)])
         call add_transform(MO_VA_AB, v_at(2), [1, CANONICAL, nocc(1), nmo(1) - nocc(1)], [2, CANONICAL, 0, nocc(2)])
         call add_transform(MO_VB_AA, v_at(3), [1, CANONICAL, 0, nocc(1)], [1, CANONICAL, 0, nmo(1)])
         call add_transform(MO_VA_BB, v_at(4), [2, CANONICAL, 0, nocc(2)], [2, CANONICAL, 0, nmo(2)])
      end if

   contains

      subroutine add_job(kind, left, right, source)
         integer, intent(in) :: kind, left, right, source
         plan%n_job(kind) = plan%n_job(kind) + 1
         associate (row => plan%job(:, plan%n_job(kind), kind))
            row(JOB_AT) = plan%used(1)
            row(JOB_LEFT) = left
            row(JOB_RIGHT) = right
            row(JOB_SOURCE) = source
            row(JOB_NLEFT) = nsh(left)
            row(JOB_NRIGHT) = nsh(right)
         end associate
      end subroutine add_job

      subroutine add_potential(k, left, right, source)
         integer, intent(in) :: k, left, right, source
         v_at(k) = plan%used(1)
         call add_job(2, left, right, source)
         plan%used(1) = plan%used(1) + int(nao(left), int64)*nao(right)
      end subroutine add_potential

      subroutine add_transform(kind, at, left, right)
         !! `left` and `right`: the side, the set, the orbitals skipped and the number taken
         integer, intent(in) :: kind
         integer(int64), intent(in) :: at
         integer, intent(in) :: left(4), right(4)
         plan%n_transform = plan%n_transform + 1
         associate (row => plan%transform(:, plan%n_transform))
            row(TR_M) = at
            row(TR_ROWS) = nao(left(1))
            row(TR_COLS) = nao(right(1))
            row(TR_LEFT:TR_NL) = left
            row(TR_RIGHT:TR_NR) = right
            row(TR_HALF) = plan%used(2)
            row(TR_OUT) = plan%used(3)
            plan%group(GROUP_MO + kind) = plan%used(3)
            plan%used(2) = plan%used(2) + row(TR_COLS)*row(TR_NL)
            plan%used(3) = plan%used(3) + row(TR_NL)*row(TR_NR)
         end associate
      end subroutine add_transform

   end subroutine plan_group

   subroutine shell_powers(power)
      !! x, y and z powers of the Cartesian components, l = 0 first, in this build's component order
      integer, intent(out) :: power(3, N_POWER)
      integer :: l, ic, n
      n = 0
      do l = 0, EFP_LMAX
         do ic = 0, cart_ncart_of(l) - 1
            n = n + 1
            call cart_perm_powers(l, ic, power(1, n), power(2, n), power(3, n))
         end do
      end do
   end subroutine shell_powers

   pure function hermite_index(t, u, v) result(k)
      !! Position of a Hermite function, by total order
      !$acc routine seq
      integer, intent(in) :: t, u, v
      integer :: k, n
      n = t + u + v
      k = (n*(n + 1)*(n + 2))/6 + ((u + v)*(u + v + 1))/2 + v + 1
   end function hermite_index

   subroutine hermite_steps(step)
      !! See N_STEP. An index is lowered along the first axis it has; the indices above the highest order are zero.
      integer, intent(out) :: step(N_STEP, N_HERMITE)
      integer :: n, u, v, t, k, axis
      integer :: one(3), low(3)
      step = 0
      do n = 0, MAX_HERMITE
         do t = 0, n
            do u = 0, n - t
               v = n - t - u
               k = hermite_index(t, u, v)
               if (n < MAX_HERMITE) then
                  step(5, k) = hermite_index(t + 1, u, v)
                  step(6, k) = hermite_index(t, u + 1, v)
                  step(7, k) = hermite_index(t, u, v + 1)
               end if
               if (n == 0) cycle
               axis = 3
               if (u > 0) axis = 2
               if (t > 0) axis = 1
               one = 0
               one(axis) = 1
               low = [t, u, v] - one
               step(1, k) = axis
               step(2, k) = hermite_index(low(1), low(2), low(3))
               step(3, k) = 1
               step(4, k) = low(axis)
               if (low(axis) == 0) cycle
               low = low - one
               step(3, k) = hermite_index(low(1), low(2), low(3))
            end do
         end do
      end do
   end subroutine hermite_steps

   pure subroutine find_job(e, stride, row, n_job, before, j)
      !! The last job with fewer than `e` tasks before it, row `row` of the table `before`, by bisection
      !$acc routine seq
      integer, intent(in) :: e, stride, row, n_job
      integer(int64), intent(in) :: before(stride, n_job)
      integer, intent(out) :: j
      integer :: high, middle
      j = 1
      high = n_job
      do while (j < high)
         middle = (j + high + 1)/2
         if (before(row, middle) < e) then
            j = middle
         else
            high = middle - 1
         end if
      end do
   end subroutine find_job

   pure subroutine triangle(k, i, j)
      !! Element k of a lower triangle, all counted from zero
      !$acc routine seq
      integer, intent(in) :: k
      integer, intent(out) :: i, j
      i = int((sqrt(8.0_dp*real(k, dp) + 1.0_dp) - 1.0_dp)*0.5_dp)
      if ((i*(i + 1))/2 > k) i = i - 1
      if (((i + 1)*(i + 2))/2 <= k) i = i + 1
      j = k - (i*(i + 1))/2
   end subroutine triangle

   ! ----------------------------------------------------------------------------------- overlap and kinetic energy

   subroutine block_overlaps(this, system)
      !! S and T of every pair, over functions
      class(efp_pair_block_t), intent(inout) :: this
      type(trc_efp_system_t), intent(in) :: system
      call overlap_launch(int(this%n_task(1)), this%n_job(1), this%job(:, :, 1), this%n_pairs, this%pair, &
                          system%n_fragments, system%fragment, size(system%shell, 2), system%max_prim, system%shell, &
                          system%shell_e, system%shell_c, system%n_centres, system%centre, this%power, size(this%ao, kind=int64), &
                          this%ao)
   end subroutine block_overlaps

   subroutine overlap_launch(n_task, n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                             n_centres, centre, power, n_ao, ao)
      integer, intent(in) :: n_task, n_job, n_pairs, n_fragments, n_shells, max_prim, n_centres
      integer(int64), intent(in) :: n_ao
      integer(int64), intent(in) :: job(JOB_ROWS, n_job)
      integer, intent(in) :: pair(2, n_pairs), fragment(N_FR, n_fragments), shell(N_SH, n_shells), power(3, N_POWER)
      real(dp), intent(in) :: e(max_prim, n_shells), c(max_prim, n_shells), centre(3, n_centres)
      real(dp), intent(inout) :: ao(n_ao)
      integer :: t
      !$acc enter data copyin(job, power)
      do concurrent(t=1:n_task)
         call overlap_item(TRC_DC_INDEX(t), n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                           n_centres, centre, power, n_ao, ao)
      end do
      !$acc exit data delete(job, power)
   end subroutine overlap_launch

   pure subroutine overlap_item(t, n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                                n_centres, centre, power, n_ao, ao)
      !! One shell pair of one fragment pair. s(i, j) are normalised one-dimensional overlaps; the kinetic energy of a
      !! component is -1/2 of j (j-1) s(i, j-2) - 2 b (2j+1) s(i, j) + 4 b^2 s(i, j+2).
      !$acc routine seq
      integer, intent(in) :: t, n_job, n_pairs, n_fragments, n_shells, max_prim, n_centres
      integer(int64), intent(in) :: n_ao
      integer(int64), intent(in) :: job(JOB_ROWS, n_job)
      integer, intent(in) :: pair(2, n_pairs), fragment(N_FR, n_fragments), shell(N_SH, n_shells), power(3, N_POWER)
      real(dp), intent(in) :: e(max_prim, n_shells), c(max_prim, n_shells), centre(3, n_centres)
      real(dp), intent(inout) :: ao(n_ao)

      real(dp) :: s(0:EFP_LMAX, 0:EFP_LMAX + 2, 3), k(0:EFP_LMAX, 0:EFP_LMAX, 3)
      real(dp) :: block_s(EFP_MAX_CART, EFP_MAX_CART), block_t(EFP_MAX_CART, EFP_MAX_CART)
      real(dp) :: a, b, p, half, r2, factor, pa, pb, x, y, z
      real(dp) :: ra(3), rb(3)
      integer(int64) :: at
      integer :: row, task, n, q, fa, fb, ish, jsh, la, lb, ki, kj, axis, i, j, ma, mb, first_a, first_b, nrow, ncol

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
      nrow = fragment(FR_NAO, fa)
      ncol = fragment(FR_NAO, fb)
      r2 = 0.0_dp
      do axis = 1, 3
         ra(axis) = centre(axis, fragment(FR_CENTRE, fa) + shell(SH_CENTRE, ish) + 1)
         rb(axis) = centre(axis, fragment(FR_CENTRE, fb) + shell(SH_CENTRE, jsh) + 1)
         r2 = r2 + (ra(axis) - rb(axis))**2
      end do
      do mb = 1, EFP_MAX_CART
         do ma = 1, EFP_MAX_CART
            block_s(ma, mb) = 0.0_dp
            block_t(ma, mb) = 0.0_dp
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
               do i = 1, la
                  s(i, 0, axis) = pa*s(i - 1, 0, axis)
                  if (i > 1) s(i, 0, axis) = s(i, 0, axis) + half*real(i - 1, dp)*s(i - 2, 0, axis)
               end do
               do j = 1, lb + 2
                  do i = 0, la
                     x = pb*s(i, j - 1, axis)
                     if (j > 1) x = x + half*real(j - 1, dp)*s(i, j - 2, axis)
                     if (i > 0) x = x + half*real(i, dp)*s(i - 1, j - 1, axis)
                     s(i, j, axis) = x
                  end do
               end do
               do j = 0, lb
                  do i = 0, la
                     x = b*real(2*j + 1, dp)*s(i, j, axis) - 2.0_dp*b*b*s(i, j + 2, axis)
                     if (j > 1) x = x - 0.5_dp*real(j*(j - 1), dp)*s(i, j - 2, axis)
                     k(i, j, axis) = x
                  end do
               end do
            end do
            do mb = 1, ((lb + 1)*(lb + 2))/2
               do ma = 1, ((la + 1)*(la + 2))/2
                  x = s(power(1, first_a + ma), power(1, first_b + mb), 1)
                  y = s(power(2, first_a + ma), power(2, first_b + mb), 2)
                  z = s(power(3, first_a + ma), power(3, first_b + mb), 3)
                  block_s(ma, mb) = block_s(ma, mb) + factor*x*y*z
                  block_t(ma, mb) = block_t(ma, mb) &
                                    + factor*(k(power(1, first_a + ma), power(1, first_b + mb), 1)*y*z &
                                              + x*k(power(2, first_a + ma), power(2, first_b + mb), 2)*z &
                                              + x*y*k(power(3, first_a + ma), power(3, first_b + mb), 3))
               end do
            end do
         end do
      end do

      at = job(JOB_AT, row) + q*job(JOB_STRIDE, row) + shell(SH_AO, ish) + int(shell(SH_AO, jsh), int64)*nrow
      do mb = 1, ((lb + 1)*(lb + 2))/2
         do ma = 1, ((la + 1)*(la + 2))/2
            ao(at + ma) = block_s(ma, mb)
            ao(at + int(nrow, int64)*ncol + ma) = block_t(ma, mb)
         end do
         at = at + nrow
      end do
   end subroutine overlap_item

   ! ------------------------------------------------------------------------------------------ multipole potential

   subroutine block_potentials(this, system)
      !! The energy of an electron in the potential of a fragment's charges, dipoles and quadrupoles, over functions
      class(efp_pair_block_t), intent(inout) :: this
      type(trc_efp_system_t), intent(in) :: system
      if (this%n_task(2) == 0) return
      call boys_init()
      call potential_launch(int(this%n_task(2)), this%n_job(2), this%job(:, :, 2), this%n_pairs, this%pair, &
                            system%n_fragments, system%fragment, size(system%shell, 2), system%max_prim, system%shell, &
                            system%shell_e, system%shell_c, system%n_centres, system%centre, system%n_points, system%points, &
                            this%power, this%hermite, size(this%ao, kind=int64), this%ao)
   end subroutine block_potentials

   subroutine potential_launch(n_task, n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                               n_centres, centre, n_points, points, power, hermite, n_ao, ao)
      integer, intent(in) :: n_task, n_job, n_pairs, n_fragments, n_shells, max_prim, n_centres, n_points
      integer(int64), intent(in) :: n_ao
      integer(int64), intent(in) :: job(JOB_ROWS, n_job)
      integer, intent(in) :: pair(2, n_pairs), fragment(N_FR, n_fragments), shell(N_SH, n_shells), power(3, N_POWER)
      integer, intent(in) :: hermite(N_STEP, N_HERMITE)
      real(dp), intent(in) :: e(max_prim, n_shells), c(max_prim, n_shells), centre(3, n_centres), points(N_PT, n_points)
      real(dp), intent(inout) :: ao(n_ao)
      integer :: t
      !$acc enter data copyin(job, power, hermite)
      do concurrent(t=1:n_task)
         call potential_item(TRC_DC_INDEX(t), n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, &
                             c, n_centres, centre, n_points, points, power, hermite, n_ao, ao)
      end do
      !$acc exit data delete(job, power, hermite)
   end subroutine potential_launch

   pure subroutine potential_item(t, n_job, job, n_pairs, pair, n_fragments, fragment, n_shells, max_prim, shell, e, c, &
                                  n_centres, centre, n_points, points, power, hermite, n_ao, ao)
      !! One shell pair of one fragment pair in the potential of all the source's points: the potential is summed over the
      !! points for each Hermite function of a primitive pair, and only then contracted with the pair
      !$acc routine seq
      integer, intent(in) :: t, n_job, n_pairs, n_fragments, n_shells, max_prim, n_centres, n_points
      integer(int64), intent(in) :: n_ao
      integer(int64), intent(in) :: job(JOB_ROWS, n_job)
      integer, intent(in) :: pair(2, n_pairs), fragment(N_FR, n_fragments), shell(N_SH, n_shells), power(3, N_POWER)
      integer, intent(in) :: hermite(N_STEP, N_HERMITE)
      real(dp), intent(in) :: e(max_prim, n_shells), c(max_prim, n_shells), centre(3, n_centres), points(N_PT, n_points)
      real(dp), intent(inout) :: ao(n_ao)

      real(dp) :: field(N_DENSITY), density(0:MAX_DENSITY, 0:EFP_LMAX, 0:EFP_LMAX, 3)
      real(dp) :: matrix(EFP_MAX_CART, EFP_MAX_CART)
      real(dp) :: a, b, p, r2, factor, value, ex, exy
      real(dp) :: ra(3), rb(3), centre_p(3)
      integer(int64) :: at, start
      integer :: row, task, n, q, left, right, source, ish, jsh, la, lb, ki, kj, axis, ma, mb, na, nb, nrow
      integer :: first_a, first_b, tx, uy, vz, mx, my, mz, nx, ny, nz, k

      call find_job(t, JOB_ROWS, JOB_BEFORE, n_job, job, row)
      task = int(t - 1 - job(JOB_BEFORE, row))
      n = int(job(JOB_PAIRS, row))
      q = mod(task, n)
      task = task/n
      left = pair(int(job(JOB_LEFT, row)), int(job(JOB_FIRST, row)) + q + 1)
      right = pair(int(job(JOB_RIGHT, row)), int(job(JOB_FIRST, row)) + q + 1)
      source = pair(int(job(JOB_SOURCE, row)), int(job(JOB_FIRST, row)) + q + 1)
      if (left == right) then
         call triangle(task, ish, jsh)
      else
         ish = task/int(job(JOB_NRIGHT, row))
         jsh = mod(task, int(job(JOB_NRIGHT, row)))
      end if
      ish = fragment(FR_SHELL, left) + ish + 1
      jsh = fragment(FR_SHELL, right) + jsh + 1
      la = shell(SH_L, ish)
      lb = shell(SH_L, jsh)
      na = ((la + 1)*(la + 2))/2
      nb = ((lb + 1)*(lb + 2))/2
      nrow = fragment(FR_NAO, left)
      r2 = 0.0_dp
      do axis = 1, 3
         ra(axis) = centre(axis, fragment(FR_CENTRE, left) + shell(SH_CENTRE, ish) + 1)
         rb(axis) = centre(axis, fragment(FR_CENTRE, right) + shell(SH_CENTRE, jsh) + 1)
         r2 = r2 + (ra(axis) - rb(axis))**2
      end do
      do mb = 1, nb
         do ma = 1, na
            matrix(ma, mb) = 0.0_dp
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
            factor = c(ki, ish)*c(kj, jsh)*exp(-a*b/p*r2)*2.0_dp*PI/p
            do axis = 1, 3
               centre_p(axis) = (a*ra(axis) + b*rb(axis))/p
               call hermite_expansion(la, lb, centre_p(axis) - ra(axis), centre_p(axis) - rb(axis), 0.5_dp/p, &
                                      density(0, 0, 0, axis))
            end do
            do k = 1, N_DENSITY
               field(k) = 0.0_dp
            end do
            do k = fragment(FR_POINT, source) + 1, fragment(FR_POINT, source) + fragment(FR_NPOINT, source)
               call add_point(la + lb, p, centre_p, points(1, k), hermite, field)
            end do
            do mb = 1, nb
               nx = power(1, first_b + mb)
               ny = power(2, first_b + mb)
               nz = power(3, first_b + mb)
               do ma = 1, na
                  mx = power(1, first_a + ma)
                  my = power(2, first_a + ma)
                  mz = power(3, first_a + ma)
                  value = 0.0_dp
                  do tx = 0, mx + nx
                     ex = density(tx, mx, nx, 1)
                     do uy = 0, my + ny
                        exy = ex*density(uy, my, ny, 2)
                        do vz = 0, mz + nz
                           value = value + exy*density(vz, mz, nz, 3)*field(hermite_index(tx, uy, vz))
                        end do
                     end do
                  end do
                  matrix(ma, mb) = matrix(ma, mb) + factor*value
               end do
            end do
         end do
      end do

      start = job(JOB_AT, row) + q*job(JOB_STRIDE, row)
      at = start + shell(SH_AO, ish) + int(shell(SH_AO, jsh), int64)*nrow
      do mb = 1, nb
         do ma = 1, na
            ao(at + ma) = matrix(ma, mb)
         end do
         at = at + nrow
      end do
      if (left /= right .or. ish == jsh) return
      at = start + shell(SH_AO, jsh) + int(shell(SH_AO, ish), int64)*nrow
      do ma = 1, na
         do mb = 1, nb
            ao(at + mb) = matrix(ma, mb)
         end do
         at = at + nrow
      end do
   end subroutine potential_item

   pure subroutine hermite_expansion(la, lb, pa, pb, half, d)
      !! x_A^i x_B^j exp(..) = sum_t d(t, i, j) H_t, without the prefactor
      !$acc routine seq
      integer, intent(in) :: la, lb
      real(dp), intent(in) :: pa, pb, half
      real(dp), intent(inout) :: d(0:MAX_DENSITY, 0:EFP_LMAX, 0:EFP_LMAX)
      real(dp) :: x
      integer :: i, j, t
      d(0, 0, 0) = 1.0_dp
      do i = 1, la
         do t = 0, i
            x = 0.0_dp
            if (t > 0) x = half*d(t - 1, i - 1, 0)
            if (t < i) x = x + pa*d(t, i - 1, 0)
            if (t + 1 < i) x = x + real(t + 1, dp)*d(t + 1, i - 1, 0)
            d(t, i, 0) = x
         end do
      end do
      do j = 1, lb
         do i = 0, la
            do t = 0, i + j
               x = 0.0_dp
               if (t > 0) x = half*d(t - 1, i, j - 1)
               if (t < i + j) x = x + pb*d(t, i, j - 1)
               if (t + 1 < i + j) x = x + real(t + 1, dp)*d(t + 1, i, j - 1)
               d(t, i, j) = x
            end do
         end do
      end do
   end subroutine hermite_expansion

   pure subroutine add_point(order, p, centre, point, hermite, field)
      !! One point's charge, dipole and quadrupole on the Hermite functions of total order up to `order`, exponent p
      !!
      !! r(k) are the derivatives of F_0(p |P - C|^2) with respect to P. An electron's energy is
      !! -q r(k) + d.grad r(k) - 1/3 Q:grad grad r(k), the derivatives with respect to C changing the sign of the dipole, with
      !! the traceless Q = (3 M - tr M)/2 of the stored second moments M: a trace would add a contact term.
      !$acc routine seq
      integer, intent(in) :: order
      real(dp), intent(in) :: p
      real(dp), intent(in) :: centre(3), point(N_PT)
      integer, intent(in) :: hermite(N_STEP, N_HERMITE)
      real(dp), intent(inout) :: field(N_DENSITY)
      real(dp) :: third, scale
      real(dp) :: r(N_HERMITE), boys(0:MAX_HERMITE), d(3)
      integer :: top, m, k, n, x, y, z

      top = order + MAX_DERIVATIVE
      d(1) = centre(1) - point(PT_X)
      d(2) = centre(2) - point(PT_X + 1)
      d(3) = centre(3) - point(PT_X + 2)
      call boys_eval(top, p*(d(1)*d(1) + d(2)*d(2) + d(3)*d(3)), boys)
      scale = 1.0_dp
      do m = 0, top
         boys(m) = boys(m)*scale
         scale = -2.0_dp*p*scale
      end do
      ! Order n of auxiliary m needs orders n-1 and n-2 of m+1, so one array serves if the highest order goes first.
      r(1) = boys(top)
      do m = top - 1, 0, -1
         do n = top - m, 1, -1
            do k = (n*(n + 1)*(n + 2))/6 + 1, ((n + 1)*(n + 2)*(n + 3))/6
               r(k) = d(hermite(1, k))*r(hermite(2, k)) + real(hermite(4, k), dp)*r(hermite(3, k))
            end do
         end do
         r(1) = boys(m)
      end do

      third = (point(PT_QUAD) + point(PT_QUAD + 1) + point(PT_QUAD + 2))/3.0_dp
      do k = 1, ((order + 1)*(order + 2)*(order + 3))/6
         x = hermite(5, k)
         y = hermite(6, k)
         z = hermite(7, k)
         field(k) = field(k) - point(PT_Q)*r(k) + point(PT_D)*r(x) + point(PT_D + 1)*r(y) + point(PT_D + 2)*r(z) &
                    - 0.5_dp*((point(PT_QUAD) - third)*r(hermite(5, x)) + (point(PT_QUAD + 1) - third)*r(hermite(6, y)) &
                              + (point(PT_QUAD + 2) - third)*r(hermite(7, z))) &
                    - point(PT_QUAD + 3)*r(hermite(6, x)) - point(PT_QUAD + 4)*r(hermite(7, x)) &
                    - point(PT_QUAD + 5)*r(hermite(7, y))
      end do
   end subroutine add_point

   ! -------------------------------------------------------------------------------------------------- to orbitals

   subroutine block_to_orbitals(this, system)
      !! X^T M Y for every job, in two launches
      class(efp_pair_block_t), intent(inout) :: this
      type(trc_efp_system_t), intent(in) :: system
      call transform_launch(int(this%n_task(3)), int(this%n_task(4)), this%n_transform, this%transform, this%n_pairs, &
                            this%pair, system%n_fragments, system%orbital_at, size(system%orbitals, kind=int64), &
                            system%orbitals, size(this%ao, kind=int64), this%ao, size(this%half, kind=int64), this%half, &
                            size(this%mo, kind=int64), this%mo)
   end subroutine block_to_orbitals

   subroutine transform_launch(n_first, n_second, n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, &
                               n_ao, ao, n_half, half, n_mo, mo)
      integer, intent(in) :: n_first, n_second, n_job, n_pairs, n_fragments
      integer(int64), intent(in) :: n_orbitals, n_ao, n_half, n_mo
      integer(int64), intent(in) :: job(N_TR, n_job), orbital_at(2, n_fragments)
      integer, intent(in) :: pair(2, n_pairs)
      real(dp), intent(in) :: orbitals(n_orbitals), ao(n_ao)
      real(dp), intent(inout) :: half(n_half), mo(n_mo)
      integer :: t
      do concurrent(t=1:n_first)
         call left_item(TRC_DC_INDEX(t), n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, n_ao, ao, &
                        n_half, half)
      end do
      do concurrent(t=1:n_second)
         call right_item(TRC_DC_INDEX(t), n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, n_half, &
                         half, n_mo, mo)
      end do
   end subroutine transform_launch

   pure subroutine left_item(t, n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, n_ao, ao, n_half, &
                             half)
      !! half(nu, i) = sum_mu M(mu, nu) X(mu, i)
      !$acc routine seq
      integer, intent(in) :: t, n_job, n_pairs, n_fragments
      integer(int64), intent(in) :: n_orbitals, n_ao, n_half
      integer(int64), intent(in) :: job(N_TR, n_job), orbital_at(2, n_fragments)
      integer, intent(in) :: pair(2, n_pairs)
      real(dp), intent(in) :: orbitals(n_orbitals), ao(n_ao)
      real(dp), intent(inout) :: half(n_half)
      real(dp) :: value
      integer(int64) :: m_at, x_at, task, nu, i, q
      integer :: row, mu

      call find_job(t, N_TR, TR_BEFORE, n_job, job, row)
      task = t - 1 - job(TR_BEFORE, row)
      q = mod(task, job(TR_PAIRS, row))
      task = task/job(TR_PAIRS, row)
      nu = mod(task, job(TR_COLS, row))
      i = task/job(TR_COLS, row)
      m_at = job(TR_M, row) + q*job(TR_M_STRIDE, row) + nu*job(TR_ROWS, row)
      x_at = orbital_at(job(TR_LSET, row), pair(job(TR_LEFT, row), job(TR_FIRST, row) + q + 1)) &
             + (job(TR_LSKIP, row) + i)*job(TR_ROWS, row)
      value = 0.0_dp
      do mu = 1, int(job(TR_ROWS, row))
         value = value + ao(m_at + mu)*orbitals(x_at + mu)
      end do
      half(job(TR_HALF, row) + q*job(TR_HALF_STRIDE, row) + i*job(TR_COLS, row) + nu + 1) = value
   end subroutine left_item

   pure subroutine right_item(t, n_job, job, n_pairs, pair, n_fragments, orbital_at, n_orbitals, orbitals, n_half, half, &
                              n_mo, mo)
      !! mo(i, j) = sum_nu half(nu, i) Y(nu, j)
      !$acc routine seq
      integer, intent(in) :: t, n_job, n_pairs, n_fragments
      integer(int64), intent(in) :: n_orbitals, n_half, n_mo
      integer(int64), intent(in) :: job(N_TR, n_job), orbital_at(2, n_fragments)
      integer, intent(in) :: pair(2, n_pairs)
      real(dp), intent(in) :: orbitals(n_orbitals), half(n_half)
      real(dp), intent(inout) :: mo(n_mo)
      real(dp) :: value
      integer(int64) :: h_at, y_at, task, i, j, q
      integer :: row, nu

      call find_job(t, N_TR, TR_BEFORE2, n_job, job, row)
      task = t - 1 - job(TR_BEFORE2, row)
      q = mod(task, job(TR_PAIRS, row))
      task = task/job(TR_PAIRS, row)
      i = mod(task, job(TR_NL, row))
      j = task/job(TR_NL, row)
      h_at = job(TR_HALF, row) + q*job(TR_HALF_STRIDE, row) + i*job(TR_COLS, row)
      y_at = orbital_at(job(TR_RSET, row), pair(job(TR_RIGHT, row), job(TR_FIRST, row) + q + 1)) &
             + (job(TR_RSKIP, row) + j)*job(TR_COLS, row)
      value = 0.0_dp
      do nu = 1, int(job(TR_COLS, row))
         value = value + half(h_at + nu)*orbitals(y_at + nu)
      end do
      mo(job(TR_OUT, row) + q*job(TR_OUT_STRIDE, row) + j*job(TR_NL, row) + i + 1) = value
   end subroutine right_item

#include "inc/trc_boys_eval.inc"

end module trc_efp_integrals
