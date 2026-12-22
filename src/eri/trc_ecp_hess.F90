!
! The effective core potential's terms of the analytic Hessian: the second derivatives of Tr D U at fixed
! density, and the derivative matrices dU/dR of the coupled-perturbed equations.
!
! WHAT IS EVALUATED. The integrals are trc_ecp's own, over derivative shells: a first derivative of a
! contracted shell is a shell of l + 1 and one of l - 1 (as the gradient's), a second one of l + 2, l and
! l - 2. An ECP's own motion is minus the two shells' (translational invariance), so every derivative is
! one of the basis functions, and a shell on the ECP's atom contributes none. Tasks are (bra shell, ket
! shell, ECP atom) triples:
!    <dd i|U|j> over ordered shell pairs and <d i|U|d j> over unordered ones, for the Hessian;
!    <d i|U|j> over ordered pairs, for the matrices.
! Each contracts its block with the density in registers and adds nine numbers to four atom blocks of the
! Hessian, or adds the block itself to the matrices of its two atoms (inc/trc_ecp_hess_block.inc). Next
! to a block's radial quadrature (thousands of points a channel) those atomics cost nothing.
!
! THREE KERNEL MODULES, by block size: trc_ecp_hess_f, _g and _h. A basis up to d launches the first two.
!
! SCREEN. trc_ecp's three-centre bound, at the same threshold and over the derivative shells.
!
! MEMORY. The K1b factors of the (shell, channel group) columns some kept task reads, packed to each
! one's own angular momenta: about 40 KB for a p shell and 80 KB for a d one against a projected d
! channel. ECP atoms are taken in chunks if the device cannot hold them all, and one task of the largest
! kernel runs first, its result weighted by zero, so that the free memory the chunks are sized from
! already lacks the kernels' stack (trc_ecp's MEMORY).
!
! LIMITS. Basis functions up to f. The twice raised shell and a projected channel must stay within the
! angular tables, l + 2 + l_c <= ECP_ANG_LMAX: with f functions, projected channels up to f.
!
#include "inc/trc_dc_index.inc"

module trc_ecp_hess
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_basis_types, only: trc_basis_t
   use trc_cart, only: ncart => cart_ncart_of
   use trc_cart_perm, only: cart_perm_l2b
   use trc_device_memory, only: device_memory_free_bytes, device_memory_fits
   use trc_ecp, only: trc_ecp_check_rows, trc_ecp_channels_begin, trc_ecp_channels_end, trc_ecp_shell_bounds, &
                      trc_ecp_screen_stats_t, ECP_SCREEN_THRESH
   use trc_ecp_angular, only: ECP_ORB_LMAX, ECP_BRA_LMAX, ECP_BRA2_LMAX, CART_POW_Y, CART_POW_Z, ecp_type2_facs_ang
   use trc_ecp_grad_types, only: trc_ecp_channels_t, trc_ecp_deriv_basis_t
   use trc_ecp_hess_f, only: trc_ecp_hess_f_second, trc_ecp_hess_f_first
   use trc_ecp_hess_g, only: trc_ecp_hess_g_second, trc_ecp_hess_g_first
   use trc_ecp_hess_h, only: trc_ecp_hess_h_second, trc_ecp_hess_h_first
   use trc_ecp_hess_types, only: trc_ecp_hess_shells_t, trc_ecp_hess_tasks_t, trc_ecp_hess_cache_t, &
                                 ECP_HESS_TERMS, ECP_HESS_COMPONENTS
   use trc_ecp_quadrature, only: ECP_NRS
   use trc_ecp_radial, only: ecp_radial_type1_static_facs, ecp_radial_type2_facs_rad
   use trc_ecp_tables, only: ECP_ANG_LMAX
   use trc_ecp_types, only: trc_ecp_t
   use trc_error, only: error_t, ERROR_VALIDATION
   implicit none
   private
   public :: trc_ecp_hess_skeleton, trc_ecp_hess_matrices, trc_ecp_hess_refusal, trc_ecp_hess_bytes

   integer, parameter :: NPMAX = 16
   !! The block kernels' ceiling on primitives per shell (inc/trc_ecp_block_sizes.inc).
   integer, parameter :: MODULE_F = 1, MODULE_G = 2, MODULE_H = 3, NMODULE = 3
   integer, parameter :: NKEY = NMODULE*(ECP_BRA2_LMAX + 1)*(ECP_BRA_LMAX + 1)
   !! Classes of (kernel module, bra l, ket l), the order of a launch.
   integer(int64), parameter :: MARGIN_BYTES = 1024_int64**3
   !! Left free beside a chunk, as the gradient's GRAD_MARGIN_BYTES.
   integer(int64), parameter :: TASK_BYTES = 24
   !! trc_ecp_hess_tasks_t's six integers.
   integer(int64), parameter :: COLUMN_BYTES = 16
   !! A cache column's offset, shell and group.

   type :: job_t
      type(trc_ecp_channels_t) :: ch
      type(trc_ecp_deriv_basis_t) :: db
      !! The shell arrays only: real shells, then derivative shells of order 1, then of order 2.
      type(trc_ecp_hess_shells_t) :: sh
      integer :: last(0:2) = 0
      !! (order) the last shell of the order.
      logical :: second = .false.
      !! The Hessian's tasks; else the matrices'.
      integer :: nd = 1, nh = 1, nf = 1
      !! Extents of the density, the Hessian and the matrices; 1 for what the job does not touch.
      real(dp), allocatable :: sval(:, :)
      logical :: screen = .true.
      integer(int64), allocatable :: tasks(:, :)
      !! (class, ECP atom) kept tasks.
      logical, allocatable :: used(:, :)
      !! (shell, ECP atom) read by one of them.
      type(trc_ecp_screen_stats_t) :: stats
      integer :: nfail = 0
   end type job_t

contains

   function trc_ecp_hess_refusal(b, ecp) result(refusal)
      !! Why the ECP's Hessian terms do not cover this basis and ECP; zero-length when they do.
      type(trc_basis_t), intent(in) :: b
      type(trc_ecp_t), intent(in) :: ecp
      character(len=:), allocatable :: refusal
      integer :: lmax, lc
      refusal = ""
      if (.not. ecp%has_ecp .or. ecp%nrow == 0 .or. b%nshell == 0) return
      lmax = maxval(b%sh_l(1:b%nshell))
      lc = maxval(ecp%ecp_l(1:ecp%nrow))
      if (lmax > ECP_ORB_LMAX) then
         refusal = "the ECP term covers basis functions up to f"
      else if (lmax + 2 + lc > ECP_ANG_LMAX) then
         refusal = "the ECP term does not cover basis functions of l = "//to_string(lmax)// &
                   " with a projected channel of l = "//to_string(lc)//" (the angular tables end at l = "// &
                   to_string(ECP_ANG_LMAX)//")"
      else if (maxval(b%sh_np(1:b%nshell)) > NPMAX) then
         refusal = "the ECP term covers shells of up to "//to_string(NPMAX)//" primitives"
      end if
   end function trc_ecp_hess_refusal

   function trc_ecp_hess_bytes(b, ecp, order) result(bytes)
      !! Free device memory that lets the matrices (order 1) or the Hessian (order 2) run with one ECP
      !! atom at a time, whatever the screen drops. Zero without an ECP.
      type(trc_basis_t), intent(in) :: b
      type(trc_ecp_t), intent(in) :: ecp
      integer, intent(in) :: order
      integer(int64) :: bytes
      integer(int64), allocatable :: per_atom(:)
      integer :: i, k, l, r
      bytes = 0
      if (.not. ecp%has_ecp .or. ecp%nrow == 0) return
      allocate (per_atom(b%natm), source=0_int64)
      do r = 1, ecp%nrow
         if (r > 1) then
            ! Several rows of one channel share a column.
            if (ecp%ecp_at(r) == ecp%ecp_at(r - 1) .and. ecp%ecp_l(r) == ecp%ecp_l(r - 1)) cycle
         end if
         do i = 1, b%nshell
            do k = -order, order
               l = b%sh_l(i) + k
               if (l < 0) cycle
               per_atom(ecp%ecp_at(r)) = per_atom(ecp%ecp_at(r)) + 8*column_length(l, ecp%ecp_l(r)) + COLUMN_BYTES
               ! Order 2 has the shell itself twice, as the real one and with other coefficients.
               if (k == 0 .and. order == 2) per_atom(ecp%ecp_at(r)) = per_atom(ecp%ecp_at(r)) &
                                                                      + 8*column_length(l, ecp%ecp_l(r)) + COLUMN_BYTES
            end do
         end do
      end do
      bytes = maxval(per_atom) + MARGIN_BYTES + merge(2, 5, order == 1)*int(b%nshell, int64)**2*TASK_BYTES
   end function trc_ecp_hess_bytes

   subroutine trc_ecp_hess_skeleton(b, ecp, density, hess, error, screen, stats)
      !! The second derivatives of sum D(mu, nu) <mu|U|nu> at fixed D, half of them (H = hess +
      !! hess^T), added to `hess`. On an error `hess` must not be used.
      type(trc_basis_t), intent(in) :: b
      type(trc_ecp_t), intent(in) :: ecp
      real(dp), intent(in) :: density(b%nao, b%nao)
      !! Symmetric, over the Cartesian functions, device-resident.
      real(dp), intent(inout) :: hess(3, b%natm, 3, b%natm)
      !! Device-resident.
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: screen
      !! .false. runs every task.
      type(trc_ecp_screen_stats_t), intent(out), optional :: stats
      type(job_t) :: job
      real(dp) :: unused(1, 1, 3, 1)
      if (.not. ecp%has_ecp .or. ecp%nrow == 0) return
      if (present(screen)) job%screen = screen
      job%second = .true.
      job%nd = b%nao
      job%nh = b%natm
      allocate (job%sh%slot(b%natm), source=0)
      unused = 0.0_dp
      call run(b, ecp, job, density, hess, 1, unused, error)
      if (present(stats)) stats = job%stats
   end subroutine trc_ecp_hess_skeleton

   subroutine trc_ecp_hess_matrices(b, ecp, slot, ns, fx, error)
      !! The derivative matrices dU/dR of the atoms with slot(atom) = 1..ns, half of each (U^x = fx +
      !! fx^T), added to `fx`. On an error `fx` must not be used.
      type(trc_basis_t), intent(in) :: b
      type(trc_ecp_t), intent(in) :: ecp
      integer, intent(in) :: ns
      integer, intent(in) :: slot(b%natm)
      !! Host. 0 for an atom outside the batch.
      real(dp), intent(inout) :: fx(b%nao, b%nao, 3, ns)
      !! Device-resident, over the Cartesian functions.
      type(error_t), intent(inout) :: error
      type(job_t) :: job
      real(dp) :: no_density(1, 1), no_hess(3, 1, 3, 1)
      if (.not. ecp%has_ecp .or. ecp%nrow == 0) return
      job%nf = b%nao
      job%sh%nslot = ns
      allocate (job%sh%slot, source=slot)
      no_density = 0.0_dp
      no_hess = 0.0_dp
      call run(b, ecp, job, no_density, no_hess, ns, fx, error)
   end subroutine trc_ecp_hess_matrices

   subroutine run(b, ecp, job, density, hess, ns, fx, error)
      !! Shells, channels, screen, and the chunks of ECP atoms.
      type(trc_basis_t), intent(in) :: b
      type(trc_ecp_t), intent(in) :: ecp
      type(job_t), intent(inout) :: job
      integer, intent(in) :: ns
      real(dp), intent(in) :: density(job%nd, job%nd)
      real(dp), intent(inout) :: hess(3, job%nh, 3, job%nh), fx(job%nf, job%nf, 3, ns)
      type(error_t), intent(inout) :: error
      character(len=:), allocatable :: refusal
      integer(int64) :: reserve
      integer :: a, a0, a1

      call trc_ecp_check_rows("trc_ecp_hess", b%natm, ecp, error)
      if (error%has_error()) return
      refusal = trc_ecp_hess_refusal(b, ecp)
      if (any(b%sh_at(1:b%nshell) < 1) .or. any(b%sh_at(1:b%nshell) > b%natm)) refusal = "a shell sits on no atom"
      if (len(refusal) > 0) then
         call error%set(ERROR_VALIDATION, "trc_ecp_hess: "//refusal)
         return
      end if

      call trc_ecp_channels_begin(ecp, job%ch)
      if (job%ch%ngroup == 0) return
      call derivative_shells(b, merge(2, 1, job%second), job)
      associate (db => job%db, sh => job%sh)
         allocate (job%sval(db%nshell, job%ch%ngroup), source=0.0_dp)
         !$acc enter data copyin(db, db%l, db%np, db%e, db%c, db%r, db%at_r) &
         !$acc            copyin(sh%order, sh%at, sh%ao, sh%coef, sh%slot)
         if (job%screen) call trc_ecp_shell_bounds(db, job%ch, job%sval)

         allocate (job%tasks(NKEY, job%ch%natm_ecp), source=0_int64)
         allocate (job%used(db%nshell, job%ch%natm_ecp), source=.false.)
         do a = 1, job%ch%natm_ecp
            call count_tasks(job, a)
         end do
         job%stats%nkept = sum(job%tasks)

         call trial_launch(job, density, hess, ns, fx, error)
         a0 = 1
         do while (a0 <= job%ch%natm_ecp .and. .not. error%has_error())
            call choose_chunk(job, a0, a1, reserve, error)
            if (error%has_error()) exit
            call run_chunk(job, a0, a1, .false., density, hess, ns, fx)
            job%stats%nchunk = job%stats%nchunk + 1
            job%stats%chunk_reserve = reserve
            a0 = a1 + 1
         end do
         !$acc exit data delete(sh%order, sh%at, sh%ao, sh%coef, sh%slot) &
         !$acc           delete(db%l, db%np, db%e, db%c, db%r, db%at_r, db)
      end associate
      call trc_ecp_channels_end(job%ch)
      if (error%has_error()) return
      call global_logger%verbose("   ECP "//trim(merge("second derivatives", "derivative matrix ", job%second))// &
                                 ": kept "//to_string(job%stats%nkept)//" of "//to_string(job%stats%ntask)// &
                                 " (shell, shell, ECP atom) tasks, "//to_string(job%stats%nchunk)//" chunk(s)")
      if (job%nfail > 0) then
         call global_logger%verbose("   ECP radial quadrature: "//to_string(job%nfail)//" tasks kept the finest level")
      end if
   end subroutine run

   subroutine derivative_shells(b, order_max, job)
      !! The real shells and, up to `order_max`, their derivative shells, with each function's
      !! parents. d/dR of x^p exp(-a r^2) about R is 2a x^(p+1) - p x^(p-1): the exponent factor goes
      !! into the shell's coefficients, the powers into `coef`.
      type(trc_basis_t), intent(in) :: b
      integer, intent(in) :: order_max
      type(job_t), intent(inout) :: job
      integer :: order, raise, i, s, l

      associate (db => job%db, sh => job%sh)
         db%natm = b%natm
         db%nao = b%nao
         db%maxnp = b%maxnp
         db%nreal = b%nshell
         allocate (db%at_r(3, b%natm))
         db%at_r = b%at_r(:, 1:b%natm)
         s = 0
         do order = 0, order_max
            do i = 1, b%nshell
               do raise = order, -order, -2
                  if (b%sh_l(i) + raise >= 0) s = s + 1
               end do
            end do
            job%last(order) = s
         end do
         db%nshell = s
         sh%ns = s
         sh%natm = b%natm
         sh%nao = b%nao
         sh%nf = ncart(maxval(b%sh_l(1:b%nshell)) + order_max)
         allocate (db%l(s), db%np(s), db%e(b%maxnp, s), db%c(b%maxnp, s), db%r(3, s))
         allocate (sh%order(s), sh%at(s))
         allocate (sh%ao(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, sh%nf, s), source=1)
         allocate (sh%coef(ECP_HESS_TERMS, ECP_HESS_COMPONENTS, sh%nf, s), source=0.0_dp)
         s = 0
         do order = 0, order_max
            do i = 1, b%nshell
               do raise = order, -order, -2
                  l = b%sh_l(i) + raise
                  if (l < 0) cycle
                  s = s + 1
                  db%l(s) = l
                  db%np(s) = b%sh_np(i)
                  db%e(:, s) = b%sh_e(:, i)
                  ! One factor 2a per step up; (order + raise)/2 of them.
                  db%c(:, s) = b%sh_c(:, i)*(2.0_dp*b%sh_e(:, i))**((order + raise)/2)
                  db%r(:, s) = b%sh_r(:, i)
                  sh%order(s) = order
                  sh%at(s) = b%sh_at(i)
                  call set_parents(b, i, order, raise, sh%ao(:, :, :, s), sh%coef(:, :, :, s))
               end do
            end do
         end do
      end associate
   end subroutine derivative_shells

   subroutine set_parents(b, ish, order, raise, ao, coef)
      !! `ao` and `coef` of one derivative shell: every path of `order` steps from a function of real
      !! shell `ish`, each a power of one coordinate up (factor 1) or down (minus the power).
      type(trc_basis_t), intent(in) :: b
      integer, intent(in) :: ish, order, raise
      integer, intent(inout) :: ao(:, :, :)
      real(dp), intent(inout) :: coef(:, :, :)
      integer :: p(3), p1(3), p2(3)
      integer :: l, m, mu, x, y, c, s1, s2
      l = b%sh_l(ish)
      do m = 0, ncart(l) - 1
         p = [l - CART_POW_Y(m) - CART_POW_Z(m), CART_POW_Y(m), CART_POW_Z(m)]
         mu = b%sh_ao(ish) + cart_perm_l2b(l, m)
         select case (order)
         case (0)
            call add_parent(p, 1, mu, 1.0_dp, ao, coef)
         case (1)
            do x = 1, 3
               p1 = p
               p1(x) = p(x) + raise
               call add_parent(p1, x, mu, step(p(x), raise), ao, coef)
            end do
         case default
            c = 0
            do x = 1, 3
               do y = x, 3
                  c = c + 1
                  do s1 = -1, 1, 2
                     s2 = raise - s1
                     if (abs(s2) /= 1) cycle
                     p1 = p
                     p1(x) = p(x) + s1
                     p2 = p1
                     p2(y) = p1(y) + s2
                     call add_parent(p2, c, mu, step(p(x), s1)*step(p1(y), s2), ao, coef)
                  end do
               end do
            end do
         end select
      end do
   end subroutine set_parents

   pure real(dp) function step(power, raise) result(factor)
      integer, intent(in) :: power, raise
      factor = merge(1.0_dp, -real(power, dp), raise == 1)
   end function step

   subroutine add_parent(p, c, mu, factor, ao, coef)
      !! AO `mu`'s derivative component c has `factor` times the function of powers p.
      integer, intent(in) :: p(3)
      integer, intent(in) :: c, mu
      real(dp), intent(in) :: factor
      integer, intent(inout) :: ao(:, :, :)
      real(dp), intent(inout) :: coef(:, :, :)
      integer :: f, k
      if (factor == 0.0_dp) return
      f = (p(2) + p(3))*(p(2) + p(3) + 1)/2 + p(3) + 1
      do k = 1, ECP_HESS_TERMS
         if (coef(k, c, f) /= 0.0_dp .and. ao(k, c, f) /= mu) cycle
         ao(k, c, f) = mu
         coef(k, c, f) = coef(k, c, f) + factor
         return
      end do
      error stop "terco: trc_ecp_hess: a derivative function with more parents than ECP_HESS_TERMS"
   end subroutine add_parent

   subroutine count_tasks(job, a)
      !! ECP atom a's kept tasks by class, and the shells they read.
      type(job_t), intent(inout) :: job
      integer, intent(in) :: a
      type(trc_ecp_hess_tasks_t) :: none
      integer(int64) :: next(NKEY)
      integer :: no_column(0)
      next = 0
      call visit_tasks(job, a, .false., next, no_column, none)
      job%tasks(:, a) = next
   end subroutine count_tasks

   subroutine visit_tasks(job, a, fill, next, column, tk)
      !! Every kept task of ECP atom a: counted in `next` by class and its shells marked, or, with
      !! `fill`, written to place next(class) + 1.
      type(job_t), intent(inout) :: job
      integer, intent(in) :: a
      logical, intent(in) :: fill
      integer(int64), intent(inout) :: next(NKEY)
      integer, intent(in) :: column(:)
      type(trc_ecp_hess_tasks_t), intent(inout) :: tk
      real(dp) :: ceiling_real, ceiling_first
      !! Of the bound's ket factor, summed over the channels with the bra's below.
      real(dp), allocatable :: qmax(:, :)
      integer :: i, j, g, g0, g1, atom, nreal, nfirst

      associate (at => job%sh%at, q => job%sval)
         g0 = job%ch%atm_grp0(a)
         g1 = job%ch%atm_grp1(a)
         atom = job%ch%atm_ecp(a)
         nreal = job%last(0)
         nfirst = job%last(1)
         allocate (qmax(g0:g1, 2))
         do g = g0, g1
            qmax(g, 1) = maxval(q(1:nreal, g))
            qmax(g, 2) = maxval(q(nreal + 1:nfirst, g))
         end do
         ! With one derivative on each side; else both, or the only one, on the bra.
         if (job%second) then
            do i = nreal + 1, nfirst
               if (at(i) == atom) cycle
               ceiling_first = sum(q(i, g0:g1)*qmax(:, 2))
               if (.not. fill) job%stats%ntask = job%stats%ntask + count(at(nreal + 1:i) /= atom)
               if (job%screen .and. ceiling_first < ECP_SCREEN_THRESH) cycle
               do j = nreal + 1, i
                  if (at(j) == atom) cycle
                  if (job%db%l(j) > job%db%l(i)) then
                     call keep(j, i)
                  else
                     call keep(i, j)
                  end if
               end do
            end do
         end if
         do i = merge(nfirst, nreal, job%second) + 1, job%db%nshell
            if (at(i) == atom) cycle
            if (.not. job%second .and. job%sh%slot(at(i)) == 0 .and. job%sh%slot(atom) == 0) cycle
            ceiling_real = sum(q(i, g0:g1)*qmax(:, 1))
            if (.not. fill) job%stats%ntask = job%stats%ntask + nreal
            if (job%screen .and. ceiling_real < ECP_SCREEN_THRESH) cycle
            do j = 1, nreal
               call keep(i, j)
            end do
         end do
      end associate

   contains

      subroutine keep(bra, ket)
         integer, intent(in) :: bra, ket
         real(dp) :: bound
         integer :: key, k, n
         if (job%screen) then
            bound = 0.0_dp
            do k = g0, g1
               bound = bound + job%sval(bra, k)*job%sval(ket, k)
            end do
            if (bound < ECP_SCREEN_THRESH) return
         end if
         key = task_class(job%db%l(bra), job%db%l(ket))
         next(key) = next(key) + 1
         if (fill) then
            n = int(next(key))
            tk%bra(n) = bra
            tk%ket(n) = ket
            tk%atm(n) = a
            tk%ci(n) = column(bra)
            tk%cj(n) = column(ket)
         else
            job%used(bra, a) = .true.
            job%used(ket, a) = .true.
         end if
      end subroutine keep

   end subroutine visit_tasks

   pure integer function task_class(l_bra, l_ket) result(key)
      !! 1..NKEY, ascending in the kernel module.
      integer, intent(in) :: l_bra, l_ket
      integer :: which
      which = MODULE_F
      if (l_bra > ECP_ORB_LMAX) which = MODULE_G
      if (l_bra > ECP_BRA_LMAX .or. l_ket > ECP_ORB_LMAX) which = MODULE_H
      key = ((which - 1)*(ECP_BRA2_LMAX + 1) + l_bra)*(ECP_BRA_LMAX + 1) + l_ket + 1
   end function task_class

   pure integer(int64) function column_length(l, lc) result(n)
      !! Elements of a shell's K1b factors against a channel (trc_ecp_hess_cache_t).
      integer, intent(in) :: l, lc
      if (lc == -1) then
         n = int(ncart(l), int64)*(l + 1)**3
      else
         n = int(l + lc + 1, int64)*(ECP_NRS + (l + 1)*ncart(l)*(2*lc + 1))
      end if
   end function column_length

   pure integer(int64) function atom_bytes(job, a) result(bytes)
      !! Device memory of ECP atom a's share of a chunk.
      type(job_t), intent(in) :: job
      integer, intent(in) :: a
      integer :: i, g
      bytes = sum(job%tasks(:, a))*TASK_BYTES
      do i = 1, job%db%nshell
         if (.not. job%used(i, a)) cycle
         do g = job%ch%atm_grp0(a), job%ch%atm_grp1(a)
            bytes = bytes + 8*column_length(job%db%l(i), job%ch%grp_l(g)) + COLUMN_BYTES
         end do
      end do
   end function atom_bytes

   subroutine trial_launch(job, density, hess, ns, fx, error)
      !! One task of the largest kernel with weight zero, so that its stack is reserved before the
      !! chunks are sized: the ECP atom with the smallest caches among those that have one. Skipped
      !! where the free memory is unknown (the host build).
      type(job_t), intent(inout) :: job
      integer, intent(in) :: ns
      real(dp), intent(in) :: density(job%nd, job%nd)
      real(dp), intent(inout) :: hess(3, job%nh, 3, job%nh), fx(job%nf, job%nf, 3, ns)
      type(error_t), intent(inout) :: error
      integer :: a, best, which
      if (device_memory_free_bytes() < 0) return
      do which = NMODULE, 1, -1
         best = 0
         do a = 1, job%ch%natm_ecp
            if (module_tasks(job, a, which) == 0) cycle
            if (best > 0) then
               if (atom_bytes(job, a) >= atom_bytes(job, best)) cycle
            end if
            best = a
         end do
         if (best > 0) exit
      end do
      if (best == 0) return
      if (.not. device_memory_fits(error, "trc_ecp_hess: one ECP atom, with its caches,", &
                                   atom_bytes(job, best) + MARGIN_BYTES, &
                                   "use a smaller basis or a device with more memory")) return
      call run_chunk(job, best, best, .true., density, hess, ns, fx)
   end subroutine trial_launch

   pure integer(int64) function module_tasks(job, a, which) result(n)
      type(job_t), intent(in) :: job
      integer, intent(in) :: a, which
      n = sum(job%tasks((which - 1)*(NKEY/NMODULE) + 1:which*(NKEY/NMODULE), a))
   end function module_tasks

   subroutine choose_chunk(job, a0, a1, reserve, error)
      !! The last ECP atom of the chunk that starts at a0: as many as the free device memory holds, all
      !! of them on the host build. TERCO_ECP_GRAD_ATOM_CHUNK caps it, as the gradient's.
      type(job_t), intent(in) :: job
      integer, intent(in) :: a0
      integer, intent(out) :: a1
      integer(int64), intent(out) :: reserve
      type(error_t), intent(inout) :: error
      character(len=16) :: value
      integer(int64) :: free, need, more, ntask
      integer :: stat, cap
      cap = huge(cap)
      call get_environment_variable("TERCO_ECP_GRAD_ATOM_CHUNK", value, status=stat)
      if (stat == 0) then
         read (value, *, iostat=stat) cap
         if (stat /= 0 .or. cap < 1) cap = huge(cap)
      end if
      a1 = a0
      free = device_memory_free_bytes()
      reserve = MARGIN_BYTES
      need = atom_bytes(job, a0)
      ntask = sum(job%tasks(:, a0))
      if (ntask > int(huge(cap), int64)) then
         call error%set(ERROR_VALIDATION, "trc_ecp_hess: one ECP atom has more tasks than a default integer can index")
         return
      end if
      if (.not. device_memory_fits(error, "trc_ecp_hess: one ECP atom, with its caches,", need + reserve, &
                                   "use a smaller basis or a device with more memory")) return
      do while (a1 < job%ch%natm_ecp .and. a1 - a0 + 1 < cap)
         more = atom_bytes(job, a1 + 1)
         ntask = ntask + sum(job%tasks(:, a1 + 1))
         if (ntask > int(huge(cap), int64)) exit
         if (free >= 0 .and. need + more + reserve > free) exit
         need = need + more
         a1 = a1 + 1
      end do
   end subroutine choose_chunk

   subroutine run_chunk(job, a0, a1, trial, density, hess, ns, fx)
      !! ECP atoms a0..a1: the K1b factors, and the tasks, one launch per kernel module. A trial runs
      !! one task of the largest, with weight zero.
      type(job_t), intent(inout) :: job
      integer, intent(in) :: a0, a1, ns
      logical, intent(in) :: trial
      real(dp), intent(in) :: density(job%nd, job%nd)
      real(dp), intent(inout) :: hess(3, job%nh, 3, job%nh), fx(job%nf, job%nf, 3, ns)
      type(trc_ecp_hess_tasks_t) :: tk
      type(trc_ecp_hess_cache_t) :: cache
      integer, allocatable :: column(:, :)
      integer(int64) :: next(NKEY), total(NKEY)
      integer :: launch(2)
      integer :: a, key, which, t0

      total = sum(job%tasks(:, a0:a1), dim=2)
      tk%n = int(sum(total))
      if (tk%n == 0) return
      tk%weight = merge(0.0_dp, 1.0_dp, trial)
      allocate (tk%bra(tk%n), tk%ket(tk%n), tk%atm(tk%n), tk%ci(tk%n), tk%cj(tk%n))
      allocate (tk%failed(tk%n), source=0)
      next(1) = 0
      do key = 2, NKEY
         next(key) = next(key - 1) + total(key - 1)
      end do
      do which = 1, NMODULE
         t0 = int(next((which - 1)*(NKEY/NMODULE) + 1)) + 1
         tk%range(:, which) = [t0, t0 - 1 + int(sum(total((which - 1)*(NKEY/NMODULE) + 1:which*(NKEY/NMODULE))))]
      end do
      call lay_out_cache(job, a0, a1, cache, column)
      do a = a0, a1
         call visit_tasks(job, a, .true., next, column(:, a), tk)
      end do

      allocate (cache%x(cache%nx))
      !$acc enter data copyin(cache%off, cache%sh, cache%grp) create(cache%x)
      call fill_cache(job, cache)
      !$acc enter data copyin(tk%bra, tk%ket, tk%atm, tk%ci, tk%cj, tk%failed)
      do which = NMODULE, 1, -1
         launch = tk%range(:, which)
         if (launch(2) < launch(1)) cycle
         if (trial) launch(2) = launch(1)
         if (job%second) then
            select case (which)
            case (MODULE_F)
               call trc_ecp_hess_f_second(job%db, job%ch, job%sh, cache, tk, launch, density, hess)
            case (MODULE_G)
               call trc_ecp_hess_g_second(job%db, job%ch, job%sh, cache, tk, launch, density, hess)
            case default
               call trc_ecp_hess_h_second(job%db, job%ch, job%sh, cache, tk, launch, density, hess)
            end select
         else
            select case (which)
            case (MODULE_F)
               call trc_ecp_hess_f_first(job%db, job%ch, job%sh, cache, tk, launch, fx)
            case (MODULE_G)
               call trc_ecp_hess_g_first(job%db, job%ch, job%sh, cache, tk, launch, fx)
            case default
               call trc_ecp_hess_h_first(job%db, job%ch, job%sh, cache, tk, launch, fx)
            end select
         end if
         if (trial) exit
      end do
      !$acc update self(tk%failed)
      !$acc exit data delete(tk%bra, tk%ket, tk%atm, tk%ci, tk%cj, tk%failed)
      !$acc exit data delete(cache%off, cache%sh, cache%grp, cache%x)
      if (.not. trial) job%nfail = job%nfail + sum(tk%failed)
   end subroutine run_chunk

   subroutine lay_out_cache(job, a0, a1, cache, column)
      !! The chunk's columns, a shell's channel groups consecutive; column(shell, ECP atom) is the
      !! first of them.
      type(job_t), intent(in) :: job
      integer, intent(in) :: a0, a1
      type(trc_ecp_hess_cache_t), intent(inout) :: cache
      integer, allocatable, intent(out) :: column(:, :)
      integer(int64) :: longest, length
      integer :: a, i, g, n
      n = 0
      do a = a0, a1
         n = n + count(job%used(:, a))*(job%ch%atm_grp1(a) - job%ch%atm_grp0(a) + 1)
      end do
      cache%ncol = n
      allocate (cache%off(n), cache%sh(n), cache%grp(n))
      allocate (column(job%db%nshell, a0:a1), source=0)
      n = 0
      cache%nx = 0
      longest = 0
      do a = a0, a1
         do i = 1, job%db%nshell
            if (.not. job%used(i, a)) cycle
            column(i, a) = n + 1
            do g = job%ch%atm_grp0(a), job%ch%atm_grp1(a)
               n = n + 1
               cache%sh(n) = i
               cache%grp(n) = g
               cache%off(n) = cache%nx
               length = column_length(job%db%l(i), job%ch%grp_l(g))
               cache%nx = cache%nx + length
               longest = max(longest, length)
            end do
         end do
      end do
      ! The kernels' dummies claim up to their ceiling's length.
      cache%nx = cache%nx + column_length(ECP_BRA2_LMAX, ECP_ANG_LMAX - ECP_BRA2_LMAX) + longest
   end subroutine lay_out_cache

   subroutine fill_cache(job, cache)
      !! K1b over the columns.
      type(job_t), intent(in) :: job
      type(trc_ecp_hess_cache_t), intent(inout) :: cache
      call cache_kernel(cache%ncol, cache%sh, cache%grp, cache%off, cache%nx, cache%x, &
                        job%db%nshell, job%db%l, job%db%np, job%db%maxnp, job%db%e, job%db%c, job%db%r, &
                        job%db%natm, job%db%at_r, job%ch%ngroup, job%ch%grp_atom, job%ch%grp_l, job%ch%rs)
   end subroutine fill_cache

   subroutine cache_kernel(ncol, col_sh, col_grp, off, nx, x, nshell, sh_l, sh_np, maxnp, sh_e, sh_c, sh_r, &
                           natm, at_r, ngroup, grp_atom, grp_l, rs)
      integer, intent(in) :: ncol, nshell, maxnp, natm, ngroup
      integer, intent(in) :: col_sh(ncol), col_grp(ncol), sh_l(nshell), sh_np(nshell), grp_atom(ngroup), grp_l(ngroup)
      integer(int64), intent(in) :: off(ncol)
      integer(int64), intent(in) :: nx
      real(dp), intent(inout) :: x(nx)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), at_r(3, natm)
      real(dp), intent(in) :: rs(0:ECP_NRS - 1)
      integer :: k, i, g
      do concurrent(k=1:ncol) local(i, g)
         i = col_sh(k)
         g = col_grp(k)
         call cache_item(sh_l(i), sh_np(i), sh_e(:, i), sh_c(:, i), maxnp, sh_r(:, i), at_r(:, grp_atom(g)), &
                         grp_l(g), rs, off(k), nx, x)
      end do
   end subroutine cache_kernel

   pure subroutine cache_item(l, np, e, c, maxnp, r, r_ecp, lc, rs, off, nx, x)
      !! One shell's factors against one channel group, into its own column of `x`.
      !$acc routine seq
      integer, intent(in) :: l, np, maxnp, lc
      real(dp), intent(in) :: e(maxnp), c(maxnp), r(3), r_ecp(3), rs(0:ECP_NRS - 1)
      integer(int64), intent(in) :: off, nx
      real(dp), intent(inout) :: x(nx)
      real(dp) :: rca(3)
      rca = r_ecp - r
      if (lc == -1) then
         call ecp_radial_type1_static_facs(x(off + 1), l, rca)
      else
         call ecp_radial_type2_facs_rad(x(off + 1), l, np, e, c, lc, sqrt(sum(rca**2)), rs, 0, 1, ECP_NRS)
         call ecp_type2_facs_ang(x(off + 1 + ECP_NRS*(l + lc + 1)), l, lc, rca)
      end if
   end subroutine cache_item

end module trc_ecp_hess
