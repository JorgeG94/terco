module trc_imagfreq_iterative
   !!
   !! The imaginary-frequency linear systems of `trc_imagfreq` without the matrices A+B and A-B: the large-molecule
   !! backend, whose memory grows with nov = nocc nvir and not with its square. `trc_imagfreq` holds the physics,
   !! the refusals and the choice between this and `trc_imagfreq_dense`.
   !!
   !! Every drive k and every frequency v is one system (g = -2 h_k)
   !!
   !!     (A+B) S + v D = g,   v S - (A-B) D = 0,
   !!
   !! and all of them are solved in one common space. V holds orthonormal vectors, and (A+B) V and (A-B) V are kept
   !! beside it, so a new vector costs one application of the operator whatever the number of frequencies. In the
   !! space, S = V s and D = V d with
   !!
   !!     a = V^T (A+B) V,   b = V^T (A-B) V = L L^T,   (L^T a L + v^2) z = L^T V^T g,   s = L z,   d = v L^-T z,
   !!
   !! the dense solver's reduction on a matrix of a few hundred. The residuals of both equations, preconditioned with
   !! the orbital-energy differences, are what the space grows by. Vectors that are nearly dependent are dropped
   !! before the operator sees them (`KEEP`).
   !!
   !! Why not one Krylov recurrence per system, as metalquicha's matrix-free solve does (BiCGSTAB on
   !! (A-B)(A+B) + v^2): the answers at neighbouring frequencies are nearly parallel, and a recurrence per system
   !! cannot use that. Applications of the operator for 8 drives and 13 frequencies, formamide in 6-31G* (nov 468)
   !! to a residual of 1e-6: 1500 against 390. The equations and the quantities are the same.
   !!
   !! Restart: when the space is full, V is rotated onto the current solutions (at most `ncorr` vectors) and the
   !! products are rotated with it, which needs no application and changes no solution.
   !!
   !! Acceptance: the residuals r1, r2 of the pair of equations above, from the products themselves, for every system:
   !! sqrt(|r1|^2 + (q |r2|)^2) relative to |g|, with q = max(1, v/e), e the drive's mean orbital-energy difference. S
   !! falls off as e/v^2 while an error r2 enters it as r2/v, so without q the amplitudes at the highest
   !! frequencies would be the least accurate, relative to their size. A NaN fails it. Running out of iterations is an
   !! error. A matrix b or a that is not positive definite in the space proves the reference unstable. The reverse does
   !! not hold: a space can miss the unstable direction, so an answer from here is not a stability certificate, as the
   !! dense solver's is.
   !!
   !! Use, with the operator's products made between `begin` and `advance`:
   !!
   !!     call it%setup(size, opts);  call it%begin(la, de, h, freq, err)
   !!     do while (it%nnew > 0)
   !!        call it%apply_exact(b, eri, la, cmo)     ! or it%apply_fitted(la, dfx)
   !!        call it%advance(la, err)
   !!     end do
   !!     call it%finish();  call it%solution(la, s);  call it%release()
   !!
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_types, only: dp, int64, default_int
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t
   use trc_eri, only: trc_eri_t, trc_fock_options_t
   use trc_error, only: error_t, ERROR_GENERIC
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_progress, only: trc_progress_t
   use trc_step_table, only: step_table_t
   use trc_tddft_df, only: df_excitation_t
   implicit none
   private

   public :: imagfreq_iterative_t, imagfreq_iterative_size_t, imagfreq_iterative_options_t
   public :: imagfreq_iterative_bytes, imagfreq_iterative_min_space, imagfreq_iterative_space
   public :: ST_ITERATIVE_DRIVES, ST_ITERATIVE_ENGINE, ST_ITERATIVE_CONTRACT, ST_ITERATIVE_FITTED

   integer, parameter :: ST_ITERATIVE_DRIVES = 1, ST_ITERATIVE_ENGINE = 2, ST_ITERATIVE_FITTED = 3, ST_JK = 4, ST_K = 5, &
                         ST_TRANSFORM = 6, ST_PROJECT = 7, ST_SMALL = 8, ST_RESIDUAL = 9, ST_ORTHO = 10, &
                         ST_ITERATIVE_CONTRACT = 11, N_STEPS = 11
   !! The rows of `imagfreq_iterative_t%tbl`; `trc_imagfreq` fills the public ones, except that the fitted products are
   !! added here too.
   character(len=24), parameter :: STEP_NAMES(N_STEPS) = [character(len=24) :: "drives (moments)", &
                                                          "integral engine setup", "fitted blocks, products", &
                                                          "J and K builds (A+B)", "K builds (A-B)", &
                                                          "AO/MO transforms", "project the operator", &
                                                          "subspace solve (host)", "residuals", "orthonormalise", &
                                                          "contract tensors"]

   real(dp), parameter :: KEEP = 0.1_dp
   !! New directions are the principal axes of the preconditioned residuals; those shorter than this fraction of
   !! the longest wait for a later iteration. A smaller value takes fewer iterations and more applications.
   integer, parameter :: SPACE_DEFAULT = 1200
   !! Most vectors of the space when memory allows. A solve of 8 drives and 13 frequencies to 1e-7 used 435 at 468
   !! pairs, 498 at 1701 and 644 at 4450 (formamide, benzene, triglycine; double-zeta bases).
   integer, parameter :: MIN_ROOM = 6
   !! New vectors per drive that fit between two restarts at the least; it decides when only the static response is asked.
   real(dp), parameter :: NOISE = 1.0e-10_dp
   !! What is left of a vector, relative to its length, that counts as rounding when solutions are orthonormalised.

   type :: imagfreq_iterative_size_t
      !! The size of one problem.
      integer :: nocc = 0, nvir = 0, ndrive = 0
      integer :: nfreq = 0
      !! Frequencies beside the static one.
   end type imagfreq_iterative_size_t

   type :: imagfreq_iterative_options_t
      integer :: space = 0
      !! Vectors the space holds (`imagfreq_iterative_space`).
      integer :: batch = 1
      !! Vectors per pass over the integrals.
      integer :: max_iteration = 60
      real(dp) :: tolerance = 1.0e-7_dp
      !! Of the relative residual. metalquicha's matrix-free solve stops at the same figure.
      logical :: verbose = .false.
      !! A line per iteration, and progress lines inside a long one.
   end type imagfreq_iterative_options_t

   type :: imagfreq_iterative_t
      !! One solve. Every array is mapped on its own, never the object.
      type(imagfreq_iterative_size_t) :: dims
      type(imagfreq_iterative_options_t) :: opts
      integer :: nov = 0
      integer :: nsys = 0
      !! Systems: ndrive (1 + nfreq), the static ones first.
      integer :: ncorr = 0
      !! Columns of the residuals: `nsys` for the first equation, then those with v > 0 for the second.
      integer :: m = 0
      !! Vectors in the space whose products are known.
      integer :: nnew = 0
      !! Vectors after them that wait for their products; 0 once the solve is over, with or without an error.
      integer :: iterations = 0, applications = 0, restarts = 0
      real(dp) :: residual = 0.0_dp
      !! The largest relative residual of the last iteration.
      real(dp), allocatable :: v(:, :), ap(:, :), am(:, :)
      !! (nov, space) the space, (A+B) and (A-B) times it; device-resident, the host copies are not kept.
      real(dp), allocatable :: c(:, :)
      !! (nov, ncorr) residuals and corrections, and scratch; device-resident.
      real(dp), allocatable :: g(:, :), de(:)
      !! (nov, ndrive) -2 h, and (nov) e_a - e_i; device-resident.
      real(dp), allocatable :: a(:, :), b(:, :), vg(:, :)
      !! (space, space) the projected operators and (space, ndrive) V^T g; host.
      real(dp), allocatable :: cs(:, :), cd(:, :)
      !! (space, nsys) the coefficients s and v d; host.
      real(dp), allocatable :: freq(:), second(:), gnorm(:)
      !! (nsys) each system's frequency and the factor q of its second residual; (ndrive) |g|.
      type(timer_type) :: clock
      type(step_table_t) :: tbl
   contains
      procedure :: setup => iterative_setup
      procedure :: begin => iterative_begin
      procedure :: apply_exact => iterative_apply_exact
      procedure :: apply_fitted => iterative_apply_fitted
      procedure :: advance => iterative_advance
      procedure :: finish => iterative_finish
      procedure :: solution => iterative_solution
      procedure :: release => iterative_release
   end type imagfreq_iterative_t

contains

   ! ------------------------------------------------------------------ sizes

   pure function correction_count(dims) result(ncorr)
      !! `imagfreq_iterative_t%ncorr` of a problem: the solutions S of every system, and D where v > 0
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer :: ncorr
      ncorr = dims%ndrive*(1 + 2*dims%nfreq)
   end function correction_count

   pure function imagfreq_iterative_min_space(dims) result(space)
      !! The smallest space a solve is run in: the solutions a restart keeps and twice as many new vectors, at least
      !! `MIN_ROOM` per drive; or all pairs. With room for one or two expansions between restarts the solve stalls at a
      !! residual of 1e-3. Formamide and benzene (468 to 1701 pairs, 3 and 8 drives, 2 to 12 frequencies): as much room
      !! as solutions failed at 2 frequencies, twice as much took 10 to 15 iterations where no restart takes 9 to 12.
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer :: space
      space = min(correction_count(dims) + max(2*correction_count(dims), MIN_ROOM*dims%ndrive), dims%nocc*dims%nvir)
   end function imagfreq_iterative_min_space

   pure function imagfreq_iterative_bytes(dims, space, batch) result(bytes)
      !! Device bytes of a solve in a space of `space` vectors: 8 nov (3 space + ncorr + ndrive + 1), and for a pass of
      !! `batch` vectors the larger of the exact route's 8 batch (4 nao^2 + nocc nao) and the fitted one's 24 nov batch.
      !! The integral engine's scratch and a fit's blocks are not in it: both size themselves from what is left.
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer, intent(in) :: space, batch
      integer(int64) :: bytes
      integer(int64) :: nov, nao
      nov = int(dims%nocc, int64)*dims%nvir
      nao = dims%nocc + dims%nvir
      bytes = 8_int64*nov*(3_int64*space + correction_count(dims) + dims%ndrive + 1)
      bytes = bytes + 8_int64*batch*max(4_int64*nao*nao + dims%nocc*nao, 3_int64*nov)
   end function imagfreq_iterative_bytes

   pure function imagfreq_iterative_space(dims, limit, batch) result(space)
      !! The vectors to hold within `limit` bytes: `SPACE_DEFAULT` or all pairs if they fit, else what does, and never
      !! below `imagfreq_iterative_min_space`, which the caller has checked.
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer(int64), intent(in) :: limit
      integer, intent(in) :: batch
      integer :: space
      integer(int64) :: nov, fits
      nov = int(dims%nocc, int64)*dims%nvir
      fits = max(limit - imagfreq_iterative_bytes(dims, 0, batch), 0_int64)/(24_int64*nov)
      space = int(min(fits, int(SPACE_DEFAULT, int64), nov))
      space = max(space, imagfreq_iterative_min_space(dims))
   end function imagfreq_iterative_space

   ! ------------------------------------------------------------------ life

   subroutine iterative_setup(this, dims, opts)
      !! Allocate and map the vectors. The caller has checked `imagfreq_iterative_bytes` against its budget.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(imagfreq_iterative_size_t), intent(in) :: dims
      type(imagfreq_iterative_options_t), intent(in) :: opts
      integer :: n, space
      call this%release()
      this%dims = dims
      this%opts = opts
      this%nov = dims%nocc*dims%nvir
      this%opts%space = max(imagfreq_iterative_min_space(dims), min(opts%space, this%nov))
      this%opts%batch = max(opts%batch, 1)
      this%nsys = dims%ndrive*(1 + dims%nfreq)
      this%ncorr = correction_count(dims)
      this%m = 0
      this%nnew = 0
      this%iterations = 0
      this%applications = 0
      this%restarts = 0
      this%residual = 0.0_dp
      n = this%nov
      space = this%opts%space
      allocate (this%v(n, space), this%ap(n, space), this%am(n, space), this%c(n, this%ncorr))
      allocate (this%g(n, dims%ndrive), this%de(n))
      allocate (this%a(space, space), this%b(space, space), this%vg(space, dims%ndrive))
      allocate (this%cs(space, this%nsys), this%cd(space, this%nsys))
      allocate (this%freq(this%nsys), this%second(this%nsys), this%gnorm(dims%ndrive))
      !$acc enter data create(this%v, this%ap, this%am, this%c, this%g, this%de)
      call this%tbl%init("imagfreq", STEP_NAMES)
   end subroutine iterative_setup

   subroutine iterative_finish(this)
      !! Drop what `solution` does not read, before the caller makes room for the solution.
      class(imagfreq_iterative_t), intent(inout) :: this
      if (.not. allocated(this%ap)) return
      !$acc exit data delete(this%ap, this%am, this%c, this%g, this%de)
      deallocate (this%ap, this%am, this%c, this%g, this%de)
   end subroutine iterative_finish

   subroutine iterative_release(this)
      !! Unmap and free everything. The step table and the counters stay readable. Safe on an object never set up.
      class(imagfreq_iterative_t), intent(inout) :: this
      call this%finish()
      if (allocated(this%v)) then
         !$acc exit data delete(this%v)
         deallocate (this%v)
      end if
      if (allocated(this%a)) deallocate (this%a, this%b, this%vg, this%cs, this%cd, this%freq, this%second, this%gnorm)
      this%m = 0
      this%nnew = 0
   end subroutine iterative_release

   ! ------------------------------------------------------------------ iteration

   subroutine iterative_begin(this, la, de, h, freq, err)
      !! The systems for the drives `h` and the frequencies `freq`, freq(0) = 0 (all host), and the first vectors: the
      !! solutions without the two-electron part.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: de(this%nov), h(this%nov, this%dims%ndrive), freq(0:this%dims%nfreq)
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: weight(:)
      real(dp) :: mean
      integer :: f, k, sys
      type(timer_type) :: tc

      call this%clock%start()
      this%de = de
      this%g = -2.0_dp*h
      !$acc update device(this%de, this%g)
      do k = 1, this%dims%ndrive
         this%gnorm(k) = norm2(this%g(:, k))
      end do
      sys = 0
      do f = 0, this%dims%nfreq
         do k = 1, this%dims%ndrive
            sys = sys + 1
            this%freq(sys) = freq(f)
            this%second(sys) = 1.0_dp
            if (.not. this%gnorm(k) > 0.0_dp) cycle
            mean = dot_product(this%g(:, k), de*this%g(:, k))/this%gnorm(k)**2
            this%second(sys) = max(1.0_dp, freq(f)/mean)
         end do
      end do
      allocate (weight(this%nsys))
      call this%tbl%step_on(la, ST_RESIDUAL, tc)
      call start_residuals(this%nov, this%dims%ndrive, this%nsys, this%ncorr, this%g, this%c)
      call system_weights(this, spread(.true., 1, this%nsys), weight)
      call precondition(this, weight)
      call this%tbl%step_off(la, ST_RESIDUAL, tc)
      call extend_space(this, la, err)
      if (this%nnew == 0 .and. .not. err%has_error()) then
         ! No drive has an occupied-virtual element (it happens for a lone s shell): the response is zero.
         this%cs = 0.0_dp
         this%cd = 0.0_dp
      end if
   end subroutine iterative_begin

   subroutine iterative_advance(this, la, err)
      !! Take the products of the last `nnew` vectors into the projected systems, solve them, and set up the next
      !! vectors. `nnew` is 0 on return when every system is converged or `err` is set.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(error_t), intent(inout) :: err
      logical, allocatable :: pending(:)
      real(dp), allocatable :: weight(:)
      type(timer_type) :: tc
      integer :: added

      added = this%nnew
      call this%tbl%step_on(la, ST_PROJECT, tc)
      call project(this, la)
      call this%tbl%step_off(la, ST_PROJECT, tc)
      this%m = this%m + added
      this%applications = this%applications + added
      this%iterations = this%iterations + 1
      this%nnew = 0

      call this%tbl%step_on(la, ST_SMALL, tc)
      call solve_projected(this, err)
      call this%tbl%step_off(la, ST_SMALL, tc)
      if (err%has_error()) return

      allocate (pending(this%nsys), weight(this%nsys))
      call this%tbl%step_on(la, ST_RESIDUAL, tc)
      call residuals(this, la, pending)
      call this%tbl%step_off(la, ST_RESIDUAL, tc)
      if (this%opts%verbose) then
         call global_logger%info("  imagfreq:   iteration "//to_string(this%iterations)//": "//to_string(added)// &
                                 " new vectors, "//to_string(this%m)//" in the space, "//to_string(count(pending))//" of "// &
                                 to_string(this%nsys)//" systems open, largest residual "// &
                                 to_string(this%residual, "es8.1")//", "//to_string(nint(this%clock%get_elapsed_time()))//" s")
      end if
      if (.not. any(pending)) return
      if (this%iterations >= this%opts%max_iteration) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: the iterative response did not converge in "// &
                      to_string(this%iterations)//" iterations: "//to_string(count(pending))//" of "//to_string(this%nsys)// &
                      " systems are open, the largest relative residual is "//to_string(this%residual, "es9.2")// &
                      " against "//to_string(this%opts%tolerance, "es9.2"))
         return
      end if

      call this%tbl%step_on(la, ST_RESIDUAL, tc)
      call system_weights(this, pending, weight)
      call precondition(this, weight)
      call this%tbl%step_off(la, ST_RESIDUAL, tc)
      call extend_space(this, la, err)
      if (this%nnew == 0 .and. .not. err%has_error()) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: the iterative response stalled at a relative residual of "// &
                      to_string(this%residual, "es9.2")//" after "//to_string(this%iterations)// &
                      " iterations: the residuals add nothing to the space")
      end if
   end subroutine iterative_advance

   subroutine project(this, la)
      !! The new columns of a, b and V^T g. The matrices are symmetric: the new rows are the new columns' transpose.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), allocatable :: pa(:, :), pb(:, :), pg(:, :)
      integer :: n, mt, k, i, j, nd
      n = this%nov
      k = this%nnew
      nd = this%dims%ndrive
      mt = this%m + k
      allocate (pa(mt, k), pb(mt, k), pg(k, nd))
      !$acc enter data create(pa, pb, pg)
      call la%gemm("T", "N", mt, k, n, 1.0_dp, this%v, n, this%ap(1, this%m + 1), n, 0.0_dp, pa, mt)
      call la%gemm("T", "N", mt, k, n, 1.0_dp, this%v, n, this%am(1, this%m + 1), n, 0.0_dp, pb, mt)
      call la%gemm("T", "N", k, nd, n, 1.0_dp, this%v(1, this%m + 1), n, this%g, n, 0.0_dp, pg, k)
      !$acc exit data copyout(pa, pb, pg)
      call this%tbl%add_flop(ST_PROJECT, 2_int64*n*k*(2_int64*mt + nd))
      this%vg(this%m + 1:mt, :) = pg
      do j = 1, k
         do i = 1, this%m
            this%a(i, this%m + j) = pa(i, j)
            this%a(this%m + j, i) = pa(i, j)
            this%b(i, this%m + j) = pb(i, j)
            this%b(this%m + j, i) = pb(i, j)
         end do
         do i = 1, k
            this%a(this%m + i, this%m + j) = 0.5_dp*(pa(this%m + i, j) + pa(this%m + j, i))
            this%b(this%m + i, this%m + j) = 0.5_dp*(pb(this%m + i, j) + pb(this%m + j, i))
         end do
      end do
   end subroutine project

   subroutine solve_projected(this, err)
      !! `cs` = s and `cd` = v d of every system (module header), in host LAPACK: the matrices are a few hundred wide.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: l(:, :), w(:, :), t(:, :), u(:, :), y(:, :), z(:, :), x(:, :)
      integer :: m, nd, f, i, j, info, first, last
      real(dp) :: v2
      interface
         subroutine dpotrf(uplo, n, a, lda, info)
            import :: dp
            implicit none
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: info
         end subroutine dpotrf
         subroutine dtrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
            import :: dp
            implicit none
            character, intent(in) :: side, uplo, transa, diag
            integer, intent(in) :: m, n, lda, ldb
            real(dp), intent(in) :: alpha
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
         end subroutine dtrsm
      end interface

      m = this%m
      nd = this%dims%ndrive
      l = this%b(1:m, 1:m)
      call dpotrf("L", m, l, m, info)
      if (info /= 0) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: A-B is not positive definite, or not finite, in the space of the "// &
                      "iterative solver: the RHF reference is not a minimum (unstable towards complex "// &
                      "orbitals), so it has no polarisability")
         return
      end if
      do j = 2, m
         l(1:j - 1, j) = 0.0_dp
      end do
      allocate (t(m, m), w(m, m), y(m, nd), x(m, nd))
      call pic_gemm(this%a(1:m, 1:m), l, t)
      call pic_gemm(l, t, w, transa="T")
      call pic_gemm(l, this%vg(1:m, :), y, transa="T")
      do f = 0, this%dims%nfreq
         first = f*nd + 1
         last = first + nd - 1
         v2 = this%freq(first)**2
         u = w
         do i = 1, m
            u(i, i) = u(i, i) + v2
         end do
         call dpotrf("L", m, u, m, info)
         if (info /= 0) then
            call err%set(ERROR_GENERIC, "trc_imagfreq: A+B is not positive definite, or not finite, in the space of the "// &
                         "iterative solver: the RHF reference is not a minimum (it has a lower closed-shell "// &
                         "solution), so it has no polarisability")
            return
         end if
         z = y
         call dtrsm("L", "L", "N", "N", m, nd, 1.0_dp, u, m, z, m)
         call dtrsm("L", "L", "T", "N", m, nd, 1.0_dp, u, m, z, m)
         call pic_gemm(l, z, x)
         this%cs(1:m, first:last) = x
         call dtrsm("L", "L", "T", "N", m, nd, 1.0_dp, l, m, z, m)
         this%cd(1:m, first:last) = v2*z
      end do
   end subroutine solve_projected

   subroutine residuals(this, la, pending)
      !! c := r1 = g - (A+B) S - v D for every system, then r2 = v S - (A-B) D for those with v > 0, and which systems
      !! are not converged.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(out) :: pending(this%nsys)
      real(dp), allocatable :: p1(:, :), p2(:, :), p3(:, :), p4(:, :), norm(:)
      real(dp) :: rel, g
      integer :: n, m, nd, nsys, nlate, k, sys

      n = this%nov
      m = this%m
      nd = this%dims%ndrive
      nsys = this%nsys
      nlate = nsys - nd
      call start_residuals(n, nd, nsys, this%ncorr, this%g, this%c)
      allocate (p1(m, nsys), p2(m, nsys), p3(m, max(nlate, 1)), p4(m, max(nlate, 1)))
      p1 = this%cs(1:m, :)
      p2 = this%cd(1:m, :)
      do k = 1, nlate
         sys = nd + k
         p3(:, k) = this%freq(sys)*this%cs(1:m, sys)
         ! cd is v D. At a requested v = 0 both terms of r2 are zero.
         p4(:, k) = 0.0_dp
         if (this%freq(sys) > 0.0_dp) p4(:, k) = this%cd(1:m, sys)/this%freq(sys)
      end do
      !$acc enter data copyin(p1, p2, p3, p4)
      call la%gemm("N", "N", n, nsys, m, -1.0_dp, this%ap, n, p1, m, 1.0_dp, this%c, n)
      call la%gemm("N", "N", n, nsys, m, -1.0_dp, this%v, n, p2, m, 1.0_dp, this%c, n)
      if (nlate > 0) then
         call la%gemm("N", "N", n, nlate, m, 1.0_dp, this%v, n, p3, m, 1.0_dp, this%c(1, nsys + 1), n)
         call la%gemm("N", "N", n, nlate, m, -1.0_dp, this%am, n, p4, m, 1.0_dp, this%c(1, nsys + 1), n)
      end if
      !$acc exit data delete(p1, p2, p3, p4)
      call this%tbl%add_flop(ST_RESIDUAL, 4_int64*n*m*(nsys + nlate))

      allocate (norm(this%ncorr))
      call column_norms(this, la, norm)
      this%residual = 0.0_dp
      do sys = 1, nsys
         rel = norm(sys)**2
         if (sys > nd) rel = rel + (this%second(sys)*norm(sys + nlate))**2
         rel = sqrt(rel)
         g = this%gnorm(mod(sys - 1, nd) + 1)
         ! .not. (<=), so that a NaN is open; <=, so that a drive that is exactly zero is not.
         pending(sys) = .not. (rel <= this%opts%tolerance*g)
         if (g > 0.0_dp .and. .not. rel/max(g, tiny(g)) <= this%residual) this%residual = rel/g
      end do
   end subroutine residuals

   subroutine column_norms(this, la, norm)
      !! The lengths of the columns of c, from its Gram matrix: one product, where a reduction per column would be
      !! `ncorr` launches.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(out) :: norm(this%ncorr)
      real(dp), allocatable :: gram(:, :)
      integer :: k
      allocate (gram(this%ncorr, this%ncorr))
      call gram_matrix(la, this%nov, this%ncorr, this%c, gram)
      call this%tbl%add_flop(ST_RESIDUAL, 2_int64*this%nov*this%ncorr**2)
      do k = 1, this%ncorr
         norm(k) = sqrt(gram(k, k))
      end do
   end subroutine column_norms

   subroutine system_weights(this, pending, weight)
      !! q/|g| for a system that still grows the space, 0 for one that does not
      class(imagfreq_iterative_t), intent(in) :: this
      logical, intent(in) :: pending(this%nsys)
      real(dp), intent(out) :: weight(this%nsys)
      integer :: sys
      real(dp) :: g
      weight = 0.0_dp
      do sys = 1, this%nsys
         g = this%gnorm(mod(sys - 1, this%dims%ndrive) + 1)
         if (pending(sys) .and. g > 0.0_dp) weight(sys) = this%second(sys)/g
      end do
   end subroutine system_weights

   subroutine precondition(this, weight)
      !! c := the solution of the systems whose operator is the orbital-energy differences alone, for the residuals in c
      class(imagfreq_iterative_t), intent(inout) :: this
      real(dp), intent(in) :: weight(this%nsys)
      real(dp), allocatable :: freq(:), scale(:)
      freq = this%freq
      scale = weight
      !$acc enter data copyin(freq, scale)
      call apply_preconditioner(this%nov, this%nsys, this%dims%ndrive, this%ncorr, this%de, freq, scale, this%c)
      !$acc exit data delete(freq, scale)
   end subroutine precondition

   subroutine extend_space(this, la, err)
      !! The principal axes of c outside the space, orthonormal, as V(:, m+1 : m+nnew). Restarts the space first when
      !! it has no room for half of c.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(error_t), intent(inout) :: err
      type(timer_type) :: tc
      integer :: room, k

      call this%tbl%step_on(la, ST_ORTHO, tc)
      if (this%opts%space < this%nov .and. this%opts%space - this%m < this%ncorr/2) call restart(this, la)
      room = this%opts%space - this%m
      ! Twice: the second pass takes back what the first lost to cancellation.
      call project_out(this, la, this%ncorr, this%c)
      call project_out(this, la, this%ncorr, this%c)
      call principal_axes(this, la, this%ncorr, room, KEEP, k, err)
      if (k > 0 .and. .not. err%has_error()) then
         room = k
         call copy_columns(this%nov, room, this%v(1, this%m + 1), this%c)
         call project_out(this, la, room, this%c)
         call principal_axes(this, la, room, room, 0.0_dp, k, err)
      end if
      this%nnew = 0
      if (.not. err%has_error()) this%nnew = k
      call this%tbl%step_off(la, ST_ORTHO, tc)
   end subroutine extend_space

   subroutine project_out(this, la, k, x)
      !! x(:, 1:k) := (1 - V V^T) x
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: k
      real(dp), intent(inout) :: x(this%nov, k)
      real(dp), allocatable :: p(:, :)
      if (this%m == 0) return
      allocate (p(this%m, k))
      !$acc enter data create(p)
      call la%gemm("T", "N", this%m, k, this%nov, 1.0_dp, this%v, this%nov, x, this%nov, 0.0_dp, p, this%m)
      call la%gemm("N", "N", this%nov, k, this%m, -1.0_dp, this%v, this%nov, p, this%m, 1.0_dp, x, this%nov)
      !$acc exit data delete(p)
      call this%tbl%add_flop(ST_ORTHO, 4_int64*this%nov*this%m*k)
   end subroutine project_out

   subroutine principal_axes(this, la, ncol, room, cut, k, err)
      !! V(:, m+1 : m+k) := the orthonormal principal axes of c(:, 1:ncol), longest first: at most `room`, and none
      !! shorter than `cut` times the longest or than what rounding leaves of c.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: ncol, room
      real(dp), intent(in) :: cut
      integer, intent(out) :: k
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: gram(:, :), level(:), u(:, :)
      real(dp), parameter :: FLOOR = 1.0e-28_dp
      !! Squared length below which a direction is nothing: the columns of c are relative to |g|.
      integer(default_int) :: info
      integer :: j
      k = 0
      if (room < 1) return
      allocate (gram(ncol, ncol), level(ncol))
      call gram_matrix(la, this%nov, ncol, this%c, gram)
      call this%tbl%add_flop(ST_ORTHO, 2_int64*this%nov*ncol**2)
      if (.not. all(ieee_is_finite(gram))) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: the iterative response broke down: a residual is not finite")
         return
      end if
      gram = 0.5_dp*(gram + transpose(gram))
      call pic_syev(gram, level, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: the overlap of the new vectors could not be diagonalised")
         return
      end if
      allocate (u(ncol, min(ncol, room)))
      do j = ncol, 1, -1
         if (k == room) exit
         if (level(j) <= FLOOR .or. level(j) < cut**2*level(ncol)) exit
         k = k + 1
         u(:, k) = gram(:, j)/sqrt(level(j))
      end do
      if (k == 0) return
      !$acc enter data copyin(u)
      call la%gemm("N", "N", this%nov, k, ncol, 1.0_dp, this%c, this%nov, u, ncol, 0.0_dp, this%v(1, this%m + 1), this%nov)
      !$acc exit data delete(u)
      call this%tbl%add_flop(ST_ORTHO, 2_int64*this%nov*ncol*k)
   end subroutine principal_axes

   subroutine restart(this, la)
      !! Rotate V, its products and the projected matrices onto the span of the current solutions. c is kept: it
      !! passes through the host, the one array there is no second copy's room for.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), allocatable :: q(:, :), small(:, :), t(:, :)
      integer :: k, m, nd
      m = this%m
      nd = this%dims%ndrive
      allocate (q(m, this%ncorr))
      q(:, 1:this%nsys) = this%cs(1:m, :)
      q(:, this%nsys + 1:) = this%cd(1:m, nd + 1:)
      call orthonormal_columns(q, k)
      !$acc update self(this%c)
      !$acc enter data copyin(q)
      call rotate(this%v)
      call rotate(this%ap)
      call rotate(this%am)
      !$acc exit data delete(q)
      !$acc update device(this%c)
      allocate (t(m, k), small(k, k))
      call pic_gemm(this%a(1:m, 1:m), q(:, 1:k), t)
      call pic_gemm(q(:, 1:k), t, small, transa="T")
      this%a(1:k, 1:k) = small
      call pic_gemm(this%b(1:m, 1:m), q(:, 1:k), t)
      call pic_gemm(q(:, 1:k), t, small, transa="T")
      this%b(1:k, 1:k) = small
      deallocate (small)
      allocate (small(k, nd))
      call pic_gemm(q(:, 1:k), this%vg(1:m, :), small, transa="T")
      this%vg(1:k, :) = small
      this%m = k
      this%restarts = this%restarts + 1
      if (this%opts%verbose) call global_logger%info("  imagfreq:   the space is full: restarted with "//to_string(k)// &
                                                     " vectors")
   contains
      subroutine rotate(x)
         !! x(:, 1:k) := x(:, 1:m) q, by way of c
         real(dp), intent(inout) :: x(this%nov, *)
         call la%gemm("N", "N", this%nov, k, m, 1.0_dp, x, this%nov, q, m, 0.0_dp, this%c, this%nov)
         call copy_columns(this%nov, k, this%c, x)
         call this%tbl%add_flop(ST_ORTHO, 2_int64*this%nov*m*k)
      end subroutine rotate
   end subroutine restart

   subroutine orthonormal_columns(q, k)
      !! Modified Gram-Schmidt, twice per column, over the columns of q (host); the k independent ones come first.
      real(dp), intent(inout) :: q(:, :)
      integer, intent(out) :: k
      real(dp), allocatable :: x(:)
      real(dp) :: whole, left
      integer :: j, i, pass
      k = 0
      do j = 1, size(q, 2)
         if (k == size(q, 1)) exit
         x = q(:, j)
         whole = norm2(x)
         if (.not. whole > 0.0_dp) cycle
         do pass = 1, 2
            do i = 1, k
               x = x - dot_product(q(:, i), x)*q(:, i)
            end do
         end do
         left = norm2(x)
         if (.not. left > NOISE*whole) cycle
         k = k + 1
         q(:, k) = x/left
      end do
   end subroutine orthonormal_columns

   subroutine iterative_solution(this, la, s)
      !! s := the amplitudes S of every system, mapped by the caller and left on both sides. After `finish`.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(inout) :: s(this%nov, this%nsys)
      real(dp), allocatable :: p(:, :)
      if (this%m == 0) then
         s = 0.0_dp
         !$acc update device(s)
         return
      end if
      p = this%cs(1:this%m, :)
      !$acc enter data copyin(p)
      call la%gemm("N", "N", this%nov, this%nsys, this%m, 1.0_dp, this%v, this%nov, p, this%m, 0.0_dp, s, this%nov)
      !$acc exit data delete(p)
      !$acc update self(s)
   end subroutine iterative_solution

   ! ------------------------------------------------------------------ the operator

   subroutine iterative_apply_exact(this, b, eri, la, cmo)
      !! (A+B) x and (A-B) x of the new vectors from four-centre integrals. With T = C_occ x C_vir^T, its symmetric
      !! half feeds one J and K build (4 J - 2 K, the engine's scales 4 and 4) and its antisymmetric half one K build:
      !! trc_tddft's products, with everything on the device. The density screen is off: the operator must not
      !! depend on the vector it is applied to. `cmo` (nao, nocc + nvir) is device-resident, occupied orbitals first.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, this%dims%nocc + this%dims%nvir)
      real(dp), allocatable :: half(:, :, :), t(:, :, :), sym(:, :, :), anti(:, :, :)
      type(trc_gemm_batch_t) :: to_half, to_ao, from_ao, from_half
      type(timer_type) :: tc
      type(trc_progress_t) :: progress
      integer :: n, no, nv, nb, first, last, k
      integer(int64) :: n8, no8, flops

      n = b%nao
      no = this%dims%nocc
      nv = this%dims%nvir
      n8 = n
      no8 = no
      nb = min(this%opts%batch, this%nnew)
      allocate (half(no, n, nb), t(n, n, nb), sym(n, n, nb), anti(n, n, nb))
      !$acc enter data create(half, t, sym, anti)
      call progress%start("  imagfreq:   vectors applied", this%nnew, this%opts%verbose)
      do first = this%m + 1, this%m + this%nnew, nb
         last = min(first + nb - 1, this%m + this%nnew)
         k = last - first + 1
         to_half = trc_gemm_batch(no, n, nv, k, ldb=n, sb=0_int64, transb="T")
         to_ao = trc_gemm_batch(n, n, no, k, sa=0_int64)
         from_ao = trc_gemm_batch(no, n, n, k, sa=0_int64, transa="T")
         from_half = trc_gemm_batch(no, nv, n, k, sb=0_int64)
         flops = 2_int64*no8*n8*(nv + n8)*k

         call this%tbl%step_on(la, ST_TRANSFORM, tc)
         call la%gemm_batched(to_half, this%v(1, first), cmo(1, no + 1), half)
         call la%gemm_batched(to_ao, cmo, half, t)
         call split_densities(n, k, t, sym, anti)
         call this%tbl%step_off(la, ST_TRANSFORM, tc)
         call this%tbl%step_on(la, ST_JK, tc)
         call eri%fock_folded_many_lent(b, k, sym, t, trc_fock_options_t(j_scale=4.0_dp, k_scale=4.0_dp, &
                                                                         density_screen=.false.))
         call this%tbl%step_off(la, ST_JK, tc)
         call this%tbl%step_on(la, ST_K, tc)
         call eri%fock_folded_many_lent(b, k, anti, sym, trc_fock_options_t(j_scale=0.0_dp, k_scale=4.0_dp, &
                                                                            density_screen=.false.), antisymmetric=.true.)
         call this%tbl%step_off(la, ST_K, tc)
         call this%tbl%step_on(la, ST_TRANSFORM, tc)
         call la%gemm_batched(from_ao, cmo, t, half)
         call la%gemm_batched(from_half, half, cmo(1, no + 1), this%ap(1, first))
         call la%gemm_batched(from_ao, cmo, sym, half)
         call la%gemm_batched(from_half, half, cmo(1, no + 1), this%am(1, first))
         call add_diagonal(this%nov, k, this%de, this%v(1, first), this%ap(1, first), this%am(1, first))
         call this%tbl%step_off(la, ST_TRANSFORM, tc)
         call this%tbl%add_flop(ST_TRANSFORM, 3_int64*flops)
         call progress%update(last - this%m)
      end do
      !$acc exit data delete(half, t, sym, anti)
   end subroutine iterative_apply_exact

   subroutine iterative_apply_fitted(this, la, dfx)
      !! The same products from the fitted blocks `dfx`, set up with exchange and K2 for the same orbitals.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(df_excitation_t), intent(inout) :: dfx
      real(dp), allocatable :: jx(:, :), k1(:, :), k2(:, :)
      type(timer_type) :: tc
      type(trc_progress_t) :: progress
      integer :: nb, first, last, k

      nb = min(this%opts%batch, this%nnew)
      allocate (jx(this%nov, nb), k1(this%nov, nb), k2(this%nov, nb))
      !$acc enter data create(jx, k1, k2)
      call progress%start("  imagfreq:   vectors applied", this%nnew, this%opts%verbose)
      do first = this%m + 1, this%m + this%nnew, nb
         last = min(first + nb - 1, this%m + this%nnew)
         k = last - first + 1
         call this%tbl%step_on(la, ST_ITERATIVE_FITTED, tc)
         call dfx%apply(la, k, this%v(1, first), jx, k1, k2, .true.)
         call combine_fitted(this%nov, k, jx, k1, k2, this%ap(1, first), this%am(1, first))
         call add_diagonal(this%nov, k, this%de, this%v(1, first), this%ap(1, first), this%am(1, first))
         call this%tbl%step_off(la, ST_ITERATIVE_FITTED, tc)
         call progress%update(last - this%m)
      end do
      !$acc exit data delete(jx, k1, k2)
   end subroutine iterative_apply_fitted

   ! ------------------------------------------------------------------ kernels, one launch each

   subroutine gram_matrix(la, n, k, x, gram)
      !! gram := x^T x of the device-resident x, on the host
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: n, k
      real(dp), intent(in) :: x(n, k)
      real(dp), intent(out) :: gram(k, k)
      !$acc enter data create(gram)
      call la%gemm("T", "N", k, k, n, 1.0_dp, x, n, x, n, 0.0_dp, gram, k)
      !$acc exit data copyout(gram)
   end subroutine gram_matrix

   subroutine start_residuals(n, nd, nsys, ncorr, g, c)
      !! c := g in the first `nsys` columns, drives cycling fastest, and 0 in the rest: the residuals of zero vectors
      integer, intent(in) :: n, nd, nsys, ncorr
      real(dp), intent(in) :: g(n, nd)
      real(dp), intent(out) :: c(n, ncorr)
      integer(int64) :: t, n8
      integer :: i, k
      n8 = n
      do concurrent(t=0:n8*ncorr - 1) local(i, k)
         i = int(mod(t, n8)) + 1
         k = int(t/n8) + 1
         if (k <= nsys) then
            c(i, k) = g(i, mod(k - 1, nd) + 1)
         else
            c(i, k) = 0.0_dp
         end if
      end do
   end subroutine start_residuals

   subroutine apply_preconditioner(n, nsys, nd, ncorr, de, freq, scale, c)
      !! For each system the pair (r1, r2) of c becomes the solution of e x + v y = r1, v x - e y = -r2 times `scale`,
      !! e the orbital-energy difference. The first `nd` systems are static and have no r2.
      integer, intent(in) :: n, nsys, nd, ncorr
      real(dp), intent(in) :: de(n), freq(nsys), scale(nsys)
      real(dp), intent(inout) :: c(n, ncorr)
      integer(int64) :: t, n8
      integer :: i, k, late
      real(dp) :: r1, r2, factor
      n8 = n
      do concurrent(t=0:n8*nsys - 1) local(i, k, late, r1, r2, factor)
         i = int(mod(t, n8)) + 1
         k = int(t/n8) + 1
         if (k <= nd) then
            c(i, k) = scale(k)*c(i, k)/de(i)
         else
            late = k + nsys - nd
            r1 = c(i, k)
            r2 = c(i, late)
            factor = scale(k)/(de(i)**2 + freq(k)**2)
            c(i, k) = factor*(de(i)*r1 - freq(k)*r2)
            c(i, late) = factor*(freq(k)*r1 + de(i)*r2)
         end if
      end do
   end subroutine apply_preconditioner

   subroutine copy_columns(n, k, x, y)
      !! y := x
      integer, intent(in) :: n, k
      real(dp), intent(in) :: x(n, k)
      real(dp), intent(inout) :: y(n, k)
      integer(int64) :: t, n8
      integer :: i, j
      n8 = n
      do concurrent(t=0:n8*k - 1) local(i, j)
         i = int(mod(t, n8)) + 1
         j = int(t/n8) + 1
         y(i, j) = x(i, j)
      end do
   end subroutine copy_columns

   subroutine split_densities(n, k, t, sym, anti)
      !! sym := (T + T^T)/2 and anti := (T - T^T)/2 of k matrices, from the same ordered pair of elements on both sides
      !! of the diagonal, so that the symmetry the folded kernels need is exact.
      integer, intent(in) :: n, k
      real(dp), intent(in) :: t(n, n, k)
      real(dp), intent(out) :: sym(n, n, k), anti(n, n, k)
      integer(int64) :: q, n8
      integer :: i, j, d, lo, hi
      real(dp) :: below, above
      n8 = n
      do concurrent(q=0:n8*n8*k - 1) local(i, j, d, lo, hi, below, above)
         i = int(mod(q, n8)) + 1
         j = int(mod(q/n8, n8)) + 1
         d = int(q/(n8*n8)) + 1
         lo = min(i, j)
         hi = max(i, j)
         below = t(hi, lo, d)
         above = t(lo, hi, d)
         sym(i, j, d) = 0.5_dp*(below + above)
         if (i > j) then
            anti(i, j, d) = 0.5_dp*(below - above)
         else if (i < j) then
            anti(i, j, d) = -0.5_dp*(below - above)
         else
            anti(i, j, d) = 0.0_dp
         end if
      end do
   end subroutine split_densities

   subroutine combine_fitted(n, k, jx, k1, k2, ap, am)
      !! ap := 4 J - K1 - K2 and am := K2 - K1 (trc_tddft_df)
      integer, intent(in) :: n, k
      real(dp), intent(in) :: jx(n, k), k1(n, k), k2(n, k)
      real(dp), intent(out) :: ap(n, k), am(n, k)
      integer(int64) :: t, n8
      integer :: i, j
      n8 = n
      do concurrent(t=0:n8*k - 1) local(i, j)
         i = int(mod(t, n8)) + 1
         j = int(t/n8) + 1
         ap(i, j) = 4.0_dp*jx(i, j) - k1(i, j) - k2(i, j)
         am(i, j) = k2(i, j) - k1(i, j)
      end do
   end subroutine combine_fitted

   subroutine add_diagonal(n, k, de, x, ap, am)
      !! ap += e x and am += e x, e the orbital-energy differences
      integer, intent(in) :: n, k
      real(dp), intent(in) :: de(n), x(n, k)
      real(dp), intent(inout) :: ap(n, k), am(n, k)
      integer(int64) :: t, n8
      integer :: i, j
      n8 = n
      do concurrent(t=0:n8*k - 1) local(i, j)
         i = int(mod(t, n8)) + 1
         j = int(t/n8) + 1
         ap(i, j) = ap(i, j) + de(i)*x(i, j)
         am(i, j) = am(i, j) + de(i)*x(i, j)
      end do
   end subroutine add_diagonal

end module trc_imagfreq_iterative
