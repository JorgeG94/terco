module trc_cphf_shared
   !!
   !! The coupled-perturbed equations A U = R of many right-hand sides in one space of trial vectors.
   !!
   !! trc_cphf's conjugate gradients give each right-hand side a space of its own. The 3 natm
   !! perturbations of a nuclear Hessian have much in common, and here every product A v serves all of
   !! them: a round adds the open residuals over (e_a - e_i) to the space and projects every equation on
   !! it. Decaglycine/6-31G* (219 right-hand sides, HF) takes 2094 products one by one and 1234 here.
   !!
   !! The product is a Fock build, which the density screen makes cheap for a vector that is small and
   !! local. So A is applied to the preconditioned residuals as they are, each still the response to one
   !! atom's displacement, and only then are vector and product made A-orthonormal together:
   !!
   !!   v := z - V (AV)^T z,   Av := Az - AV (AV)^T z,   and v^T A v = 1 within the round.
   !!
   !! With V^T A V = 1 the projected solution of a residual r is V V^T r.
   !!
   !! The screen's error in Az is absolute, so it is relatively large for a small z. An element z_1.A.z_2 is
   !! therefore always taken from the product of the larger of the two. The other choice stalled at a
   !! residual of 1e-4 on a 123-atom silica slice (HF/6-31G, threshold 1e-10) that needs seven rounds.
   !!
   !! Not every residual is worth a product: of a round's, those are kept that a pivoted Cholesky
   !! decomposition finds independent of the space and of each other.
   !!
   use pic_types, only: dp, int64
   use trc_basis_types, only: trc_basis_t
   use trc_cphf, only: trc_cphf_problem_t, trc_cphf_options_t, trc_cphf_result_t, cphf_screen_scale
   use trc_eri, only: trc_eri_t
   use trc_linalg, only: trc_linalg_t
   implicit none
   private
   public :: trc_cphf_space_t, SCREEN_ERROR

   real(dp), parameter :: KEEP = 0.1_dp
   !! A residual is dropped once what it adds is this fraction of the round's largest.
   real(dp), parameter :: SCREEN_SHARE = 1.0e-5_dp
   !! With `checked`, the most the integral threshold may be of a vector's norm: about SCREEN_ERROR times
   !! this is what the screen leaves out of the product. 1e-6 takes as many products, and 4% longer.

   real(dp), parameter :: SCREEN_ERROR = 1.0e4_dp
   !! The norm of what the density screen leaves out of A v, for v of any size, over the integral threshold.
   !! HF, solved with integrals cut at 1e-8 and 1e-7, true residuals of 0.8e-4 and 5e-4 (Si8O12H8/6-31G*), 0.8e-4
   !! and 9e-4 (decaglycine/6-31G*), 1.0e-4 and 9e-4 (a 123-atom silica slice/6-31G).

   type :: trc_cphf_space_t
      !! The trial vectors and their products. `solve` may be called again for new right-hand sides of
      !! the same equations, and starts from the space it has.
      integer :: nov = 0, nrhs = 0
      integer :: size = 0, capacity = 0
      !! Vectors held, and at most. A full space is emptied; the solutions so far are kept.
      integer :: first = 1
      !! The latest round's first vector.
      type(trc_cphf_options_t) :: opts
      !! `solve`'s tolerance and rounds. The caller sets them, and `checked`.
      logical :: checked = .false.
      !! The caller checks the result with a tighter integral threshold, so a product only has to be
      !! as good as its vector is large (SCREEN_SHARE). Otherwise it is as good as cphf_screen_scale says.
      integer(int64) :: nproduct = 0
      !! Products formed.
      real(dp), allocatable :: v(:, :), av(:, :)
      !! (rotations, capacity), device-resident, as everything below.
      real(dp), allocatable :: z(:, :), w(:, :)
      !! (rotations, right-hand sides) the preconditioned residuals, and what they add to the space.
      real(dp), allocatable :: gap(:)
      !! e_a - e_i.
   contains
      procedure :: init => space_init
      procedure :: solve => space_solve
      procedure :: empty => space_empty
      procedure :: release => space_release
      procedure, private :: project => space_project
      procedure, private :: extend => space_extend
   end type trc_cphf_space_t

contains

   subroutine space_init(this, cp, nrhs, capacity)
      class(trc_cphf_space_t), intent(inout) :: this
      type(trc_cphf_problem_t), intent(in) :: cp
      !! With its orbitals.
      integer, intent(in) :: nrhs, capacity
      !! Right-hand sides at a time, and trial vectors: at least as many.
      integer :: s, i, a, n
      call this%release()
      this%nov = 0
      do s = 1, size(cp%orb)
         this%nov = this%nov + cp%orb(s)%nvirt*cp%orb(s)%nocc
      end do
      this%nrhs = nrhs
      this%capacity = capacity
      this%size = 0
      this%nproduct = 0
      allocate (this%v(this%nov, capacity), this%av(this%nov, capacity), this%z(this%nov, nrhs), &
                this%w(this%nov, nrhs), this%gap(this%nov))
      n = 0
      do s = 1, size(cp%orb)
         do i = 1, cp%orb(s)%nocc
            do a = 1, cp%orb(s)%nvirt
               n = n + 1
               this%gap(n) = cp%orb(s)%eps(cp%orb(s)%nocc + a) - cp%orb(s)%eps(i)
            end do
         end do
      end do
      !$acc enter data create(this%v, this%av, this%z, this%w) copyin(this%gap)
   end subroutine space_init

   subroutine space_release(this)
      class(trc_cphf_space_t), intent(inout) :: this
      if (.not. allocated(this%v)) return
      !$acc exit data delete(this%v, this%av, this%z, this%w, this%gap)
      deallocate (this%v, this%av, this%z, this%w, this%gap)
      this%size = 0
   end subroutine space_release

   subroutine space_empty(this)
      !! Forget the vectors, when their products are too rough for what comes next.
      class(trc_cphf_space_t), intent(inout) :: this
      this%size = 0
   end subroutine space_empty

   subroutine space_solve(this, b, eri, lp, cp, r, u, res)
      !! Add to u the solution of A x = r, and leave in r what remains of it.
      class(trc_cphf_space_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_cphf_problem_t), intent(inout) :: cp
      !! With its buffers made (`init`).
      real(dp), intent(inout), contiguous :: r(:, :), u(:, :)
      !! (rotations, right-hand sides), device-resident.
      type(trc_cphf_result_t), intent(out) :: res
      !! Every right-hand side has the rounds of all as its iterations.
      real(dp) :: norm(size(r, 2))
      integer :: n, k, round
      logical :: broke
      n = size(r, 2)
      allocate (res%iterations(n))
      res%iterations = 0
      res%converged = .false.
      res%message = ""
      call this%project(lp, 1, n, r, u)
      do round = 0, this%opts%max_iteration
         do k = 1, n
            norm(k) = sqrt(lp%dot(this%nov, r(:, k), r(:, k)))
         end do
         res%iterations = round
         ! Not `any(norm >= tol)`, which a NaN passes.
         res%converged = all(norm < this%opts%conv_residual)
         if (res%converged) return
         if (.not. all(norm <= huge(1.0_dp))) then
            res%message = "trc_cphf_shared: breakdown (a residual is not finite)"
            return
         end if
         if (round == this%opts%max_iteration) exit
         call this%extend(b, eri, lp, cp, r, norm, broke)
         if (broke) then
            res%message = "trc_cphf_shared: breakdown (the orbital Hessian is not positive definite)"
            return
         end if
         call this%project(lp, this%first, n, r, u)
      end do
      res%message = "trc_cphf_shared: a right-hand side did not converge"
   end subroutine space_solve

   subroutine space_project(this, lp, first, n, r, u)
      !! The equations' solution in the vectors from `first` on: u += V V^T r, r -= AV V^T r.
      class(trc_cphf_space_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: first, n
      real(dp), intent(inout) :: r(this%nov, n), u(this%nov, n)
      real(dp), allocatable :: c(:, :)
      integer :: m
      m = this%size - first + 1
      if (m < 1) return
      allocate (c(m, n))
      !$acc enter data create(c)
      call lp%gemm("T", "N", m, n, this%nov, 1.0_dp, this%v(1, first), this%nov, r, this%nov, 0.0_dp, c, m)
      call lp%gemm("N", "N", this%nov, n, m, 1.0_dp, this%v(1, first), this%nov, c, m, 1.0_dp, u, this%nov)
      call lp%gemm("N", "N", this%nov, n, m, -1.0_dp, this%av(1, first), this%nov, c, m, 1.0_dp, r, this%nov)
      call lp%sync()
      !$acc exit data delete(c)
   end subroutine space_project

   subroutine space_extend(this, b, eri, lp, cp, r, norm, broke)
      !! One round's new vectors, from `first` on: from the residuals still above the tolerance.
      class(trc_cphf_space_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_cphf_problem_t), intent(inout) :: cp
      real(dp), intent(in), contiguous :: r(:, :)
      real(dp), intent(in) :: norm(:)
      logical, intent(out) :: broke
      real(dp), allocatable :: g(:, :), h(:, :), scale(:)
      real(dp) :: size_v, tol
      integer, allocatable :: open_columns(:), kept(:)
      integer :: k, j, i, first, nopen, nkept, k0, nk, nov
      nov = this%nov
      tol = this%opts%conv_residual
      broke = .false.
      open_columns = pack([(k, k=1, size(norm))],.not. norm < tol)
      nopen = size(open_columns)
      do j = 1, nopen
         call divide(nov, r(:, open_columns(j)), this%gap, this%z(:, j))
      end do
      call copy_columns(nov, nopen, this%z, this%w)
      call remove_space(this, lp, this%size, nopen, this%w)
      call scale_rows(nov, nopen, this%gap, this%w)
      allocate (g(nopen, nopen))
      !$acc enter data create(g)
      call lp%gemm("T", "N", nopen, nopen, nov, 1.0_dp, this%w, nov, this%w, nov, 0.0_dp, g, nopen)
      call lp%sync()
      !$acc exit data copyout(g)
      call independent(nopen, g, kept)
      nkept = min(size(kept), this%capacity)
      if (nkept == 0) then
         broke = .true.
         return
      end if
      if (this%size + nkept > this%capacity) this%size = 0
      first = this%size + 1
      this%first = first

      do j = 1, nkept
         call copy_columns(nov, 1, this%z(1, kept(j)), this%v(1, first + j - 1))
      end do
      allocate (scale(nkept), source=1.0_dp)
      if (cp%density_screen .and. .not. allocated(cp%fit)) then
         do j = 1, nkept
            k = first + j - 1
            size_v = sqrt(lp%dot(nov, this%v(:, k), this%v(:, k)))
            if (this%checked) then
               scale(j) = min(1.0_dp, SCREEN_SHARE*size_v/eri%thresh)
            else
               scale(j) = cphf_screen_scale(size_v, eri%thresh, tol)
            end if
         end do
      end if
      do k0 = 0, nkept - 1, cp%nb
         nk = min(cp%nb, nkept - k0)
         call cp%apply(b, eri, lp, [(first + k0 + k - 1, k=1, nk)], scale(k0 + 1:k0 + nk), this%v, this%av)
      end do
      call add_gap(nov, nkept, this%gap, this%v(1, first), this%av(1, first))
      this%nproduct = this%nproduct + nkept

      ! Twice: once leaves what cancellation in the first pass lost.
      do i = 1, 2
         call remove_space(this, lp, first - 1, nkept, this%v(1, first), this%av(1, first))
      end do
      allocate (h(nkept, nkept))
      !$acc enter data create(h)
      call lp%gemm("T", "N", nkept, nkept, nov, 1.0_dp, this%v(1, first), nov, this%av(1, first), nov, 0.0_dp, h, nkept)
      call lp%sync()
      !$acc update self(h)
      call lower_factor(nkept, h, broke)
      if (.not. broke) then
         !$acc update device(h)
         call lp%trsm("R", "L", "T", nov, nkept, 1.0_dp, h, nkept, this%v(1, first), nov)
         call lp%trsm("R", "L", "T", nov, nkept, 1.0_dp, h, nkept, this%av(1, first), nov)
         call lp%sync()
         this%size = first + nkept - 1
      end if
      !$acc exit data delete(h)
   end subroutine space_extend

   subroutine remove_space(this, lp, m, n, x, ax)
      !! x -= V (AV)^T x over the first m vectors, and their products alike.
      type(trc_cphf_space_t), intent(in) :: this
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: m, n
      real(dp), intent(inout) :: x(this%nov, n)
      real(dp), intent(inout), optional :: ax(this%nov, n)
      real(dp), allocatable :: c(:, :)
      if (m < 1) return
      allocate (c(m, n))
      !$acc enter data create(c)
      call lp%gemm("T", "N", m, n, this%nov, 1.0_dp, this%av, this%nov, x, this%nov, 0.0_dp, c, m)
      call lp%gemm("N", "N", this%nov, n, m, -1.0_dp, this%v, this%nov, c, m, 1.0_dp, x, this%nov)
      if (present(ax)) call lp%gemm("N", "N", this%nov, n, m, -1.0_dp, this%av, this%nov, c, m, 1.0_dp, ax, this%nov)
      call lp%sync()
      !$acc exit data delete(c)
   end subroutine remove_space

   pure subroutine independent(n, g, kept)
      !! The columns a pivoted Cholesky decomposition of their Gram matrix takes before what is
      !! left of every other is below KEEP of the largest, in ascending order: neighbours in the
      !! list, atoms next to each other, share a Fock pass and its screen.
      integer, intent(in) :: n
      real(dp), intent(inout) :: g(n, n)
      integer, allocatable, intent(out) :: kept(:)
      logical :: taken(n)
      real(dp) :: left(n)
      real(dp) :: cut, piv, part
      integer :: p, i, j, step
      taken = .false.
      do i = 1, n
         left(i) = g(i, i)
      end do
      cut = KEEP**2*maxval(left)
      do step = 1, n
         p = maxloc(left, dim=1, mask=.not. taken)
         if (.not. (left(p) > 0.0_dp .and. left(p) >= cut)) exit
         taken(p) = .true.
         piv = left(p)
         do j = 1, n
            if (taken(j)) cycle
            ! Formed first: the update runs over row p too.
            part = g(p, j)/piv
            g(:, j) = g(:, j) - part*g(:, p)
            left(j) = g(j, j)
         end do
      end do
      kept = pack([(i, i=1, n)], taken)
   end subroutine independent

   pure subroutine lower_factor(n, h, broke)
      !! h = L L^T of the products h(i, j) = v_i.(A v_j), each element from the larger vector's
      !! product (this module's header). `broke`: not positive definite.
      integer, intent(in) :: n
      real(dp), intent(inout) :: h(n, n)
      logical, intent(out) :: broke
      integer :: i, j, k
      do j = 1, n
         do i = j + 1, n
            if (h(i, i) > h(j, j)) h(i, j) = h(j, i)
         end do
      end do
      broke = .true.
      do j = 1, n
         ! Not `<= 0`, which a NaN passes.
         if (.not. h(j, j) > 0.0_dp) return
         h(j:n, j) = h(j:n, j)/sqrt(h(j, j))
         do k = j + 1, n
            h(k:n, k) = h(k:n, k) - h(k:n, j)*h(k, j)
         end do
      end do
      broke = .false.
   end subroutine lower_factor

   subroutine divide(n, x, d, y)
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n), d(n)
      real(dp), intent(inout) :: y(n)
      integer :: i
      do concurrent(i=1:n)
         y(i) = x(i)/d(i)
      end do
   end subroutine divide

   subroutine copy_columns(n, ncol, x, y)
      integer, intent(in) :: n, ncol
      real(dp), intent(in) :: x(int(n, int64)*ncol)
      real(dp), intent(inout) :: y(int(n, int64)*ncol)
      integer(int64) :: i
      do concurrent(i=1:int(n, int64)*ncol)
         y(i) = x(i)
      end do
   end subroutine copy_columns

   subroutine scale_rows(n, ncol, d, x)
      !! x := sqrt(d) x, so that the Gram matrix of x is in the metric of the diagonal d.
      integer, intent(in) :: n, ncol
      real(dp), intent(in) :: d(n)
      real(dp), intent(inout) :: x(int(n, int64)*ncol)
      integer(int64) :: i
      do concurrent(i=1:int(n, int64)*ncol)
         x(i) = x(i)*sqrt(abs(d(int(mod(i - 1, int(n, int64))) + 1)))
      end do
   end subroutine scale_rows

   subroutine add_gap(n, ncol, d, x, y)
      integer, intent(in) :: n, ncol
      real(dp), intent(in) :: d(n), x(int(n, int64)*ncol)
      real(dp), intent(inout) :: y(int(n, int64)*ncol)
      integer(int64) :: i
      do concurrent(i=1:int(n, int64)*ncol)
         y(i) = y(i) + d(int(mod(i - 1, int(n, int64))) + 1)*x(i)
      end do
   end subroutine add_gap

end module trc_cphf_shared
