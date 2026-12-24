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
   !! and all of them are solved in common spaces. V holds orthonormal vectors for the S and U for the D, with
   !! (A+B) V and (A-B) U beside them, so a new vector costs one application whatever the number of frequencies.
   !! With S = V s and D = U d,
   !!
   !!     a = V^T (A+B) V,   b = U^T (A-B) U,   o = V^T U,
   !!     (a + v^2 o b^-1 o^T) s = V^T g,   d = v b^-1 o^T s,
   !!
   !! symmetric positive definite systems of a few hundred. The residuals of the first equation, preconditioned with the
   !! orbital-energy differences, are what V grows by, those of the second what U grows by. Vectors that are nearly
   !! dependent are dropped before the operator sees them (`KEEP_OWN`).
   !!
   !! Why two spaces: over four-centre integrals A+B is a J and K build and A-B a K build, with nothing shared, so a
   !! vector of one common space pays for both and only one of its two halves is needed much. 123 atoms (O41Si28H54) in
   !! 6-31G, 8 drives, 13 frequencies, to 1e-7: 798 vectors through both operators against 517 through A+B and 498
   !! through A-B. Over a fit both operators come from the same two exchange products, a second space saves nothing,
   !! and U = V (`imagfreq_iterative_size_t%shared`).
   !!
   !! Why not one Krylov recurrence per system, as metalquicha's matrix-free solve does (BiCGSTAB on
   !! (A-B)(A+B) + v^2): the answers at neighbouring frequencies are nearly parallel, and a recurrence per system
   !! cannot use that. Applications of the operator for 8 drives and 13 frequencies, formamide in 6-31G* (nov 468)
   !! to a residual of 1e-6: 1500 against 390 in one common space. The equations and the quantities are the same.
   !!
   !! Restart: a space that is full is rotated onto the current solutions (at most `ncorr` vectors) and its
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
   public :: imagfreq_exact_pass_t, imagfreq_iterative_exact, imagfreq_iterative_fitted, imagfreq_iterative_gram
   public :: ST_ITERATIVE_DRIVES, ST_ITERATIVE_ENGINE, ST_ITERATIVE_CONTRACT, ST_ITERATIVE_FITTED, ST_ITERATIVE_CORRECT

   integer, parameter :: ST_ITERATIVE_DRIVES = 1, ST_ITERATIVE_ENGINE = 2, ST_ITERATIVE_FITTED = 3, ST_JK = 4, ST_K = 5, &
                         ST_TRANSFORM = 6, ST_PROJECT = 7, ST_SMALL = 8, ST_RESIDUAL = 9, ST_ORTHO = 10, &
                         ST_ITERATIVE_CONTRACT = 11, ST_ITERATIVE_CORRECT = 12, N_STEPS = 12
   !! The rows of `imagfreq_iterative_t%tbl`; `trc_imagfreq` fills the public ones, except that the fitted products are
   !! added here too and the last is `trc_imagfreq_corrected`'s.
   character(len=24), parameter :: STEP_NAMES(N_STEPS) = [character(len=24) :: "drives (moments)", &
                                                          "integral engine setup", "fitted blocks, products", &
                                                          "J and K builds (A+B)", "K builds (A-B)", &
                                                          "AO/MO transforms", "project the operator", &
                                                          "subspace solve (host)", "residuals", "orthonormalise", &
                                                          "contract tensors", "correct the fit"]

   real(dp), parameter :: KEEP_OWN = 0.25_dp, KEEP_SHARED = 0.1_dp
   !! New directions are the principal axes of the preconditioned residuals; those shorter than this fraction of
   !! the longest wait for a later iteration. A smaller value takes fewer iterations and more applications. Two
   !! spaces, the molecule of the module header with a small fit in place of the integrals, A+B and A-B vectors
   !! (iterations): 0.1 551 and 657 (15), 0.25 530 and 518 (17), 0.5 514 and 464 (30, too few in each for a full launch).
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
      logical :: shared = .false.
      !! One space for S and D, every vector through both operators (module header).
   end type imagfreq_iterative_size_t

   type :: imagfreq_iterative_options_t
      integer :: space = 0
      !! Vectors each space holds (`imagfreq_iterative_space`).
      integer :: batch = 1
      !! Vectors per pass over the integrals.
      integer :: max_iteration = 60
      real(dp) :: tolerance = 1.0e-7_dp
      !! Of the relative residual. metalquicha's matrix-free solve stops at the same figure.
      logical :: verbose = .false.
      !! A line per iteration, and progress lines inside a long one.
   end type imagfreq_iterative_options_t

   type :: imagfreq_exact_pass_t
      !! Which exact products one pass over the integrals makes.
      logical :: plus = .true.
      !! A+B, or A-B.
      integer :: k = 0
      !! Vectors.
   end type imagfreq_exact_pass_t

   type :: imagfreq_iterative_t
      !! One solve. Every array is mapped on its own, never the object.
      type(imagfreq_iterative_size_t) :: dims
      type(imagfreq_iterative_options_t) :: opts
      integer :: nov = 0
      integer :: nsys = 0
      !! Systems: ndrive (1 + nfreq), the static ones first.
      integer :: ncorr = 0
      !! Columns of the residuals: `nsys` for the first equation, then those with v > 0 for the second.
      integer :: m(2) = 0
      !! Vectors in the spaces of S and of D whose products are known; equal when shared.
      integer :: fresh(2) = 0
      !! Vectors after them that wait for their products.
      integer :: nnew = 0
      !! The applications that wait, over both spaces; 0 once the solve is over, with or without an error.
      integer :: iterations = 0, restarts = 0
      integer :: applications = 0, applications_minus = 0
      !! Vectors A+B and A-B were applied to.
      real(dp) :: residual = 0.0_dp
      !! The largest relative residual of the last iteration.
      real(dp), allocatable :: v(:, :), ap(:, :)
      !! (nov, space) the space of S and (A+B) times it; device-resident, the host copies are not kept.
      real(dp), allocatable :: u(:, :), am(:, :)
      !! (nov, space) the space of D, not allocated when shared, and (A-B) times it; the same.
      real(dp), allocatable :: c(:, :)
      !! (nov, ncorr) residuals and corrections, and scratch; device-resident.
      real(dp), allocatable :: g(:, :), de(:)
      !! (nov, ndrive) -2 h, and (nov) e_a - e_i; device-resident.
      real(dp), allocatable :: a(:, :), b(:, :), o(:, :), vg(:, :)
      !! (space, space) the projected operators and V^T U (not allocated when shared: the unit matrix), and
      !! (space, ndrive) V^T g; host.
      real(dp), allocatable :: cs(:, :), cd(:, :)
      !! (space, nsys) the coefficients s and d; host.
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

   pure function space_arrays(dims) result(count)
      !! Arrays of (nov, space): the vectors and their products
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer(int64) :: count
      count = merge(3_int64, 4_int64, dims%shared)
   end function space_arrays

   pure function imagfreq_iterative_min_space(dims) result(space)
      !! The smallest space a solve is run in: the solutions a restart keeps and twice as many new vectors, at least
      !! `MIN_ROOM` per drive; or all pairs. With room for one or two expansions between restarts the solve stalls at a
      !! residual of 1e-3. Formamide and benzene (468 to 1701 pairs, 3 and 8 drives, 2 to 12 frequencies): as much room
      !! as solutions failed at 2 frequencies, twice as much took 10 to 15 iterations where no restart takes 9 to 12.
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer :: space, kept
      kept = merge(correction_count(dims), dims%ndrive*(1 + dims%nfreq), dims%shared)
      space = min(kept + max(2*kept, MIN_ROOM*dims%ndrive), dims%nocc*dims%nvir)
   end function imagfreq_iterative_min_space

   pure function imagfreq_iterative_bytes(dims, space, batch) result(bytes)
      !! Device bytes of a solve in spaces of `space` vectors: 8 nov (3 space + ncorr + ndrive + 1) for a shared one, with
      !! 4 for 3 for two; and for a pass of `batch` vectors 8 batch (5 nao^2 + nocc nao) on the exact route, the engine's
      !! operands included, or 24 nov batch on the fitted one (a shared space is never charged less than what the
      !! exact route's transforms need: it is what the choice of a solver is made from before the route is known).
      !! A fit's blocks are not in it: they are sized from what is left.
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer, intent(in) :: space, batch
      integer(int64) :: bytes
      integer(int64) :: nov, nao, pass
      nov = int(dims%nocc, int64)*dims%nvir
      nao = dims%nocc + dims%nvir
      bytes = 8_int64*nov*(space_arrays(dims)*space + correction_count(dims) + dims%ndrive + 1)
      pass = 5_int64*nao*nao + dims%nocc*nao
      if (dims%shared) pass = max(4_int64*nao*nao + dims%nocc*nao, 3_int64*nov)
      bytes = bytes + 8_int64*batch*pass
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
      fits = max(limit - imagfreq_iterative_bytes(dims, 0, batch), 0_int64)/(8_int64*space_arrays(dims)*nov)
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
      this%fresh = 0
      this%nnew = 0
      this%iterations = 0
      this%applications = 0
      this%applications_minus = 0
      this%restarts = 0
      this%residual = 0.0_dp
      n = this%nov
      space = this%opts%space
      allocate (this%v(n, space), this%ap(n, space), this%am(n, space), this%c(n, this%ncorr))
      if (.not. dims%shared) then
         allocate (this%u(n, space), this%o(space, space))
         !$acc enter data create(this%u)
      end if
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
      if (allocated(this%u)) then
         !$acc exit data delete(this%u)
         deallocate (this%u, this%o)
      end if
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
      this%fresh = 0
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
      call extend_spaces(this, la, err)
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
      integer :: added(2)

      added = this%fresh
      call this%tbl%step_on(la, ST_PROJECT, tc)
      if (this%dims%shared) then
         call project(this, la, this%v)
      else
         call project(this, la, this%u)
      end if
      call this%tbl%step_off(la, ST_PROJECT, tc)
      this%m = this%m + added
      this%applications = this%applications + added(1)
      this%applications_minus = this%applications_minus + added(2)
      this%iterations = this%iterations + 1
      this%fresh = 0
      this%nnew = 0

      call this%tbl%step_on(la, ST_SMALL, tc)
      call solve_projected(this, err)
      call this%tbl%step_off(la, ST_SMALL, tc)
      if (err%has_error()) return

      allocate (pending(this%nsys), weight(this%nsys))
      call this%tbl%step_on(la, ST_RESIDUAL, tc)
      if (this%dims%shared) then
         call residuals(this, la, this%v, pending)
      else
         call residuals(this, la, this%u, pending)
      end if
      call this%tbl%step_off(la, ST_RESIDUAL, tc)
      if (this%opts%verbose) then
         call global_logger%info("  imagfreq:   iteration "//to_string(this%iterations)//": "//vector_counts(this, added)// &
                                 " new vectors, "//vector_counts(this, this%m)//" in the space, "// &
                                 to_string(count(pending))//" of "// &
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
      call extend_spaces(this, la, err)
      if (this%nnew == 0 .and. .not. err%has_error()) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: the iterative response stalled at a relative residual of "// &
                      to_string(this%residual, "es9.2")//" after "//to_string(this%iterations)// &
                      " iterations: the residuals add nothing to the space")
      end if
   end subroutine iterative_advance

   pure function vector_counts(this, n) result(text)
      !! "n" of a shared space, "n+n" of S and D otherwise
      class(imagfreq_iterative_t), intent(in) :: this
      integer, intent(in) :: n(2)
      character(len=:), allocatable :: text
      text = to_string(n(1))
      if (.not. this%dims%shared) text = text//"+"//to_string(n(2))
   end function vector_counts

   subroutine project(this, la, u)
      !! The new rows and columns of a, b and o, and the new rows of V^T g.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: u(this%nov, this%opts%space)
      !! The space of D: `this%u`, or `this%v` when shared.
      real(dp), allocatable :: pg(:, :), po(:, :)
      integer :: n, nd, mv, mu
      n = this%nov
      nd = this%dims%ndrive
      mv = this%m(1) + this%fresh(1)
      mu = this%m(2) + this%fresh(2)
      call project_operator(this, la, this%v, this%ap, this%m(1), this%fresh(1), this%a)
      call project_operator(this, la, u, this%am, this%m(2), this%fresh(2), this%b)
      if (this%fresh(1) > 0) then
         allocate (pg(this%fresh(1), nd))
         !$acc enter data create(pg)
         call la%gemm("T", "N", this%fresh(1), nd, n, 1.0_dp, this%v(1, this%m(1) + 1), n, this%g, n, 0.0_dp, pg, &
                      this%fresh(1))
         !$acc exit data copyout(pg)
         this%vg(this%m(1) + 1:mv, :) = pg
      end if
      if (this%dims%shared) return
      if (this%fresh(1) > 0) then
         allocate (po(this%fresh(1), mu))
         !$acc enter data create(po)
         call la%gemm("T", "N", this%fresh(1), mu, n, 1.0_dp, this%v(1, this%m(1) + 1), n, u, n, 0.0_dp, po, this%fresh(1))
         !$acc exit data copyout(po)
         this%o(this%m(1) + 1:mv, 1:mu) = po
         deallocate (po)
      end if
      if (this%fresh(2) > 0 .and. this%m(1) > 0) then
         allocate (po(this%m(1), this%fresh(2)))
         !$acc enter data create(po)
         call la%gemm("T", "N", this%m(1), this%fresh(2), n, 1.0_dp, this%v, n, u(1, this%m(2) + 1), n, 0.0_dp, po, &
                      this%m(1))
         !$acc exit data copyout(po)
         this%o(1:this%m(1), this%m(2) + 1:mu) = po
      end if
      call this%tbl%add_flop(ST_PROJECT, 2_int64*n*(int(this%fresh(1), int64)*mu + int(this%m(1), int64)*this%fresh(2)))
   end subroutine project

   subroutine project_operator(this, la, x, ax, m, k, a)
      !! a := x^T ax for the k columns after the first m. The matrix is symmetric: the new rows are the new columns'
      !! transpose.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: x(this%nov, this%opts%space), ax(this%nov, this%opts%space)
      integer, intent(in) :: m, k
      real(dp), intent(inout) :: a(this%opts%space, this%opts%space)
      real(dp), allocatable :: p(:, :)
      integer :: i, j
      if (k < 1) return
      allocate (p(m + k, k))
      !$acc enter data create(p)
      call la%gemm("T", "N", m + k, k, this%nov, 1.0_dp, x, this%nov, ax(1, m + 1), this%nov, 0.0_dp, p, m + k)
      !$acc exit data copyout(p)
      call this%tbl%add_flop(ST_PROJECT, 2_int64*this%nov*k*(m + k))
      do j = 1, k
         do i = 1, m
            a(i, m + j) = p(i, j)
            a(m + j, i) = p(i, j)
         end do
         do i = 1, k
            a(m + i, m + j) = 0.5_dp*(p(m + i, j) + p(m + j, i))
         end do
      end do
   end subroutine project_operator

   subroutine solve_projected(this, err)
      !! `cs` = s and `cd` = d of every system (module header), in host LAPACK: the matrices are a few hundred wide.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: l(:, :), y(:, :), w(:, :), t(:, :), z(:, :), x(:, :)
      integer :: m, k, nd, f, info, first, last
      real(dp) :: v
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

      m = this%m(1)
      k = this%m(2)
      nd = this%dims%ndrive
      this%cs = 0.0_dp
      this%cd = 0.0_dp
      ! b = L L^T, y = L^-1 o^T and w = y^T y = o b^-1 o^T
      l = this%b(1:k, 1:k)
      if (k > 0) call dpotrf("L", k, l, k, info)
      if (k > 0 .and. info /= 0) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: A-B is not positive definite, or not finite, in the space of the "// &
                      "iterative solver: the RHF reference is not a minimum (unstable towards complex "// &
                      "orbitals), so it has no polarisability")
         return
      end if
      allocate (y(k, m), w(m, m), x(k, nd))
      w = 0.0_dp
      if (k > 0 .and. m > 0) then
         call overlap_transposed(this, k, m, y)
         call dtrsm("L", "L", "N", "N", k, m, 1.0_dp, l, k, y, k)
         call pic_gemm(y, y, w, transa="T")
      end if
      if (m == 0) return
      do f = 0, this%dims%nfreq
         first = f*nd + 1
         last = first + nd - 1
         v = this%freq(first)
         t = this%a(1:m, 1:m) + v**2*w
         call dpotrf("L", m, t, m, info)
         if (info /= 0) then
            call err%set(ERROR_GENERIC, "trc_imagfreq: A+B is not positive definite, or not finite, in the space of the "// &
                         "iterative solver: the RHF reference is not a minimum (it has a lower closed-shell "// &
                         "solution), so it has no polarisability")
            return
         end if
         z = this%vg(1:m, :)
         call dtrsm("L", "L", "N", "N", m, nd, 1.0_dp, t, m, z, m)
         call dtrsm("L", "L", "T", "N", m, nd, 1.0_dp, t, m, z, m)
         this%cs(1:m, first:last) = z
         if (k == 0) cycle
         call pic_gemm(y, z, x)
         call dtrsm("L", "L", "T", "N", k, nd, 1.0_dp, l, k, x, k)
         this%cd(1:k, first:last) = v*x
      end do
   end subroutine solve_projected

   pure subroutine overlap_transposed(this, k, m, y)
      !! y := o^T, the unit matrix of a shared space
      class(imagfreq_iterative_t), intent(in) :: this
      integer, intent(in) :: k, m
      real(dp), intent(out) :: y(k, m)
      integer :: i
      if (.not. this%dims%shared) then
         y = transpose(this%o(1:m, 1:k))
         return
      end if
      y = 0.0_dp
      do i = 1, min(k, m)
         y(i, i) = 1.0_dp
      end do
   end subroutine overlap_transposed

   subroutine residuals(this, la, u, pending)
      !! c := r1 = g - (A+B) S - v D for every system, then r2 = v S - (A-B) D for those with v > 0, and which systems
      !! are not converged.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: u(this%nov, this%opts%space)
      !! The space of D: `this%u`, or `this%v` when shared.
      logical, intent(out) :: pending(this%nsys)
      real(dp), allocatable :: ps(:, :), pvs(:, :), pd(:, :), pvd(:, :), norm(:)
      real(dp) :: rel, g, v
      integer :: n, m, mu, nd, nsys, nlate, k, sys

      n = this%nov
      m = this%m(1)
      mu = this%m(2)
      nd = this%dims%ndrive
      nsys = this%nsys
      nlate = nsys - nd
      call start_residuals(n, nd, nsys, this%ncorr, this%g, this%c)
      if (m > 0) then
         allocate (ps(m, nsys), pvs(m, max(nlate, 1)))
         ps = this%cs(1:m, :)
         do k = 1, nlate
            pvs(:, k) = this%freq(nd + k)*this%cs(1:m, nd + k)
         end do
         !$acc enter data copyin(ps, pvs)
         call la%gemm("N", "N", n, nsys, m, -1.0_dp, this%ap, n, ps, m, 1.0_dp, this%c, n)
         if (nlate > 0) call la%gemm("N", "N", n, nlate, m, 1.0_dp, this%v, n, pvs, m, 1.0_dp, this%c(1, nsys + 1), n)
         !$acc exit data delete(ps, pvs)
      end if
      if (mu > 0 .and. nlate > 0) then
         allocate (pd(mu, nlate), pvd(mu, nlate))
         do k = 1, nlate
            v = this%freq(nd + k)
            pd(:, k) = this%cd(1:mu, nd + k)
            pvd(:, k) = v*this%cd(1:mu, nd + k)
         end do
         !$acc enter data copyin(pd, pvd)
         call la%gemm("N", "N", n, nlate, mu, -1.0_dp, u, n, pvd, mu, 1.0_dp, this%c(1, nd + 1), n)
         call la%gemm("N", "N", n, nlate, mu, -1.0_dp, this%am, n, pd, mu, 1.0_dp, this%c(1, nsys + 1), n)
         !$acc exit data delete(pd, pvd)
      end if
      call this%tbl%add_flop(ST_RESIDUAL, 2_int64*n*(int(m, int64)*(nsys + nlate) + 2_int64*mu*nlate))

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
      call imagfreq_iterative_gram(la, this%nov, this%ncorr, this%c, gram)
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

   subroutine extend_spaces(this, la, err)
      !! The next vectors of both spaces, or of the shared one, from the corrections in c.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(error_t), intent(inout) :: err
      type(timer_type) :: tc
      integer :: nlate

      call this%tbl%step_on(la, ST_ORTHO, tc)
      this%fresh = 0
      if (this%dims%shared) then
         if (needs_restart(this, 1, this%ncorr)) call restart(this, la)
         call extend(this, la, 1, this%v, this%ncorr, this%c, KEEP_SHARED, err)
         this%fresh(2) = this%fresh(1)
      else
         nlate = this%ncorr - this%nsys
         if (needs_restart(this, 1, this%nsys) .or. needs_restart(this, 2, nlate)) call restart(this, la)
         call extend(this, la, 1, this%v, this%nsys, this%c, KEEP_OWN, err)
         if (nlate > 0 .and. .not. err%has_error()) then
            call extend(this, la, 2, this%u, nlate, this%c(1, this%nsys + 1), KEEP_OWN, err)
         end if
      end if
      if (err%has_error()) this%fresh = 0
      this%nnew = merge(this%fresh(1), sum(this%fresh), this%dims%shared)
      call this%tbl%step_off(la, ST_ORTHO, tc)
   end subroutine extend_spaces

   pure function needs_restart(this, side, ncol) result(full)
      !! Whether a space has no room for half of its `ncol` corrections
      class(imagfreq_iterative_t), intent(in) :: this
      integer, intent(in) :: side, ncol
      logical :: full
      full = this%opts%space < this%nov .and. this%opts%space - this%m(side) < ncol/2
   end function needs_restart

   subroutine extend(this, la, side, x, ncol, c, cut, err)
      !! The principal axes of the `ncol` columns of c outside the span of x, the space of S (`side` 1) or D (2) with its
      !! m = `this%m(side)` vectors, orthonormal, as the `this%fresh(side)` columns of x after them. c is overwritten.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(inout) :: x(this%nov, this%opts%space)
      integer, intent(in) :: side, ncol
      real(dp), intent(inout) :: c(this%nov, ncol)
      real(dp), intent(in) :: cut
      type(error_t), intent(inout) :: err
      integer :: k, m, room
      m = this%m(side)
      this%fresh(side) = 0
      k = min(this%opts%space - m, ncol)
      if (k < 1) return
      ! Twice: the second pass takes back what the first lost to cancellation.
      call project_out(this, la, x, m, ncol, c)
      call project_out(this, la, x, m, ncol, c)
      call principal_axes(this, la, ncol, c, cut, x(1, m + 1), k, err)
      if (k == 0 .or. err%has_error()) return
      room = k
      call copy_columns(this%nov, room, x(1, m + 1), c)
      call project_out(this, la, x, m, room, c)
      call principal_axes(this, la, room, c, 0.0_dp, x(1, m + 1), k, err)
      this%fresh(side) = k
   end subroutine extend

   subroutine project_out(this, la, v, m, k, x)
      !! x(:, 1:k) := (1 - V V^T) x for the first m columns of v
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: m, k
      real(dp), intent(in) :: v(this%nov, *)
      real(dp), intent(inout) :: x(this%nov, k)
      real(dp), allocatable :: p(:, :)
      if (m == 0) return
      allocate (p(m, k))
      !$acc enter data create(p)
      call la%gemm("T", "N", m, k, this%nov, 1.0_dp, v, this%nov, x, this%nov, 0.0_dp, p, m)
      call la%gemm("N", "N", this%nov, k, m, -1.0_dp, v, this%nov, p, m, 1.0_dp, x, this%nov)
      !$acc exit data delete(p)
      call this%tbl%add_flop(ST_ORTHO, 4_int64*this%nov*m*k)
   end subroutine project_out

   subroutine principal_axes(this, la, ncol, c, cut, axes, k, err)
      !! axes(:, 1:k) := the orthonormal principal axes of c, longest first: at most as many as `k` says on entry, and
      !! none shorter than `cut` times the longest or than what rounding leaves of c.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: ncol
      real(dp), intent(in) :: c(this%nov, ncol)
      real(dp), intent(in) :: cut
      integer, intent(inout) :: k
      real(dp), intent(inout) :: axes(this%nov, k)
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: gram(:, :), level(:), q(:, :)
      real(dp), parameter :: FLOOR = 1.0e-28_dp
      !! Squared length below which a direction is nothing: the columns of c are relative to |g|.
      integer(default_int) :: info
      integer :: j, room
      room = k
      k = 0
      allocate (gram(ncol, ncol), level(ncol))
      call imagfreq_iterative_gram(la, this%nov, ncol, c, gram)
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
      allocate (q(ncol, room))
      do j = ncol, 1, -1
         if (k == room) exit
         if (level(j) <= FLOOR .or. level(j) < cut**2*level(ncol)) exit
         k = k + 1
         q(:, k) = gram(:, j)/sqrt(level(j))
      end do
      if (k == 0) return
      !$acc enter data copyin(q)
      call la%gemm("N", "N", this%nov, k, ncol, 1.0_dp, c, this%nov, q, ncol, 0.0_dp, axes, this%nov)
      !$acc exit data delete(q)
      call this%tbl%add_flop(ST_ORTHO, 2_int64*this%nov*ncol*k)
   end subroutine principal_axes

   subroutine restart(this, la)
      !! Rotate the spaces, their products and the projected matrices onto the span of the current solutions. c is
      !! kept: it passes through the host, the one array there is no second copy's room for.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), allocatable :: q(:, :), qu(:, :), x(:, :)
      integer :: k(2)
      integer :: nd, nlate
      nd = this%dims%ndrive
      nlate = this%nsys - nd
      allocate (q(this%m(1), merge(this%ncorr, this%nsys, this%dims%shared)))
      q(:, 1:this%nsys) = this%cs(1:this%m(1), :)
      if (this%dims%shared) q(:, this%nsys + 1:) = this%cd(1:this%m(1), nd + 1:)
      call orthonormal_columns(q, k(1))
      k(2) = k(1)
      if (.not. this%dims%shared) then
         qu = this%cd(1:this%m(2), nd + 1:)
         call orthonormal_columns(qu, k(2))
      end if
      !$acc update self(this%c)
      call rotate(this, la, this%m(1), k(1), q, this%v)
      call rotate(this, la, this%m(1), k(1), q, this%ap)
      if (this%dims%shared) then
         call rotate(this, la, this%m(1), k(1), q, this%am)
      else if (k(2) > 0) then
         call rotate(this, la, this%m(2), k(2), qu, this%u)
         call rotate(this, la, this%m(2), k(2), qu, this%am)
      end if
      !$acc update device(this%c)
      call congruence(this%opts%space, this%m(1), k(1), q, this%a)
      if (this%dims%shared) then
         call congruence(this%opts%space, this%m(1), k(1), q, this%b)
      else
         call congruence(this%opts%space, this%m(2), k(2), qu, this%b)
         x = matmul(transpose(q(:, 1:k(1))), matmul(this%o(1:this%m(1), 1:this%m(2)), qu(:, 1:k(2))))
         this%o(1:k(1), 1:k(2)) = x
      end if
      x = matmul(transpose(q(:, 1:k(1))), this%vg(1:this%m(1), :))
      this%vg(1:k(1), :) = x
      this%m = k
      this%restarts = this%restarts + 1
      if (this%opts%verbose) call global_logger%info("  imagfreq:   the space is full: restarted with "// &
                                                     vector_counts(this, k)//" vectors")
   end subroutine restart

   subroutine rotate(this, la, m, k, q, x)
      !! x(:, 1:k) := x(:, 1:m) q(:, 1:k), by way of c
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: m, k
      real(dp), intent(in) :: q(m, k)
      real(dp), intent(inout) :: x(this%nov, this%opts%space)
      !$acc enter data copyin(q)
      call la%gemm("N", "N", this%nov, k, m, 1.0_dp, x, this%nov, q, m, 0.0_dp, this%c, this%nov)
      !$acc exit data delete(q)
      call copy_columns(this%nov, k, this%c, x)
      call this%tbl%add_flop(ST_ORTHO, 2_int64*this%nov*m*k)
   end subroutine rotate

   subroutine congruence(n, m, k, q, a)
      !! a(1:k, 1:k) := q^T a(1:m, 1:m) q (host)
      integer, intent(in) :: n, m, k
      real(dp), intent(in) :: q(m, k)
      real(dp), intent(inout) :: a(n, n)
      real(dp), allocatable :: t(:, :), small(:, :)
      if (k < 1) return
      allocate (t(m, k), small(k, k))
      call pic_gemm(a(1:m, 1:m), q, t)
      call pic_gemm(q, t, small, transa="T")
      a(1:k, 1:k) = small
   end subroutine congruence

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
      if (this%m(1) == 0) then
         s = 0.0_dp
         !$acc update device(s)
         return
      end if
      p = this%cs(1:this%m(1), :)
      !$acc enter data copyin(p)
      call la%gemm("N", "N", this%nov, this%nsys, this%m(1), 1.0_dp, this%v, this%nov, p, this%m(1), 0.0_dp, s, this%nov)
      !$acc exit data delete(p)
      !$acc update self(s)
   end subroutine iterative_solution

   ! ------------------------------------------------------------------ the operator

   subroutine iterative_apply_exact(this, b, eri, la, cmo)
      !! (A+B) x of the new vectors of S and (A-B) x of those of D from four-centre integrals. `cmo` (nao, nocc + nvir) is
      !! device-resident, occupied orbitals first.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, this%dims%nocc + this%dims%nvir)
      type(trc_progress_t) :: progress
      integer :: first, k, many_chunk

      if (this%dims%shared) error stop "trc_imagfreq_iterative: the exact products are made for two spaces"
      many_chunk = eri%many_chunk
      call progress%start("  imagfreq:   vectors applied", this%nnew, this%opts%verbose)
      do first = 1, this%fresh(1), this%opts%batch
         k = min(this%opts%batch, this%fresh(1) - first + 1)
         call imagfreq_iterative_exact(this, b, eri, la, cmo, imagfreq_exact_pass_t(.true., k), this%v(1, this%m(1) + first), &
                                        this%ap(1, this%m(1) + first))
         call progress%update(first + k - 1)
      end do
      do first = 1, this%fresh(2), this%opts%batch
         k = min(this%opts%batch, this%fresh(2) - first + 1)
         call imagfreq_iterative_exact(this, b, eri, la, cmo, imagfreq_exact_pass_t(.false., k), this%u(1, this%m(2) + first), &
                                        this%am(1, this%m(2) + first))
         call progress%update(this%fresh(1) + first + k - 1)
      end do
      eri%many_chunk = many_chunk
   end subroutine iterative_apply_exact

   subroutine imagfreq_iterative_exact(this, b, eri, la, cmo, pass, x, y)
      !! y := (A+B) x (`pass%plus`) or (A-B) x of `pass%k` vectors, one launch per integral class. With
      !! T = C_occ x C_vir^T, A+B is a J and K build (4 J - 2 K, the engine's scales 4 and 4) of its symmetric half and
      !! A-B a K build of its antisymmetric one: trc_tddft's products, with everything on the device. The density screen
      !! is off: the operator must not depend on the vector it is applied to.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, this%dims%nocc + this%dims%nvir)
      type(imagfreq_exact_pass_t), intent(in) :: pass
      real(dp), intent(in) :: x(this%nov, pass%k)
      real(dp), intent(inout) :: y(this%nov, pass%k)
      real(dp), allocatable :: half(:, :, :), t(:, :, :), d(:, :, :)
      type(trc_gemm_batch_t) :: gb
      type(timer_type) :: tc
      integer :: k, n, no, nv, step

      k = pass%k
      n = b%nao
      no = this%dims%nocc
      nv = this%dims%nvir
      allocate (half(no, n, k), t(n, n, k), d(n, n, k))
      !$acc enter data create(half, t, d)
      call this%tbl%step_on(la, ST_TRANSFORM, tc)
      gb = trc_gemm_batch(no, n, nv, k, ldb=n, sb=0_int64, transb="T")
      call la%gemm_batched(gb, x, cmo(1, no + 1), half)
      gb = trc_gemm_batch(n, n, no, k, sa=0_int64)
      call la%gemm_batched(gb, cmo, half, t)
      call half_density(n, k, merge(1.0_dp, -1.0_dp, pass%plus), t, d)
      call this%tbl%step_off(la, ST_TRANSFORM, tc)

      step = merge(ST_JK, ST_K, pass%plus)
      call this%tbl%step_on(la, step, tc)
      ! One launch for the pass, not the engine's rule of 24 MB: measured on GH200, see trc_imagfreq's BATCH_EXACT.
      eri%many_chunk = k
      call eri%fock_folded_many_lent(b, k, d, t, trc_fock_options_t(j_scale=merge(4.0_dp, 0.0_dp, pass%plus), k_scale=4.0_dp, &
                                                                    density_screen=.false.), antisymmetric=.not. pass%plus)
      call this%tbl%step_off(la, step, tc)

      call this%tbl%step_on(la, ST_TRANSFORM, tc)
      gb = trc_gemm_batch(no, n, n, k, sa=0_int64, transa="T")
      call la%gemm_batched(gb, cmo, t, half)
      gb = trc_gemm_batch(no, nv, n, k, sb=0_int64)
      call la%gemm_batched(gb, half, cmo(1, no + 1), y)
      call add_diagonal(this%nov, k, this%de, x, y)
      call this%tbl%step_off(la, ST_TRANSFORM, tc)
      call this%tbl%add_flop(ST_TRANSFORM, 4_int64*no*n*(nv + n)*k)
      !$acc exit data delete(half, t, d)
   end subroutine imagfreq_iterative_exact

   subroutine iterative_apply_fitted(this, la, dfx)
      !! The same products from the fitted blocks `dfx`, set up with exchange and K2 for the same orbitals.
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(df_excitation_t), intent(inout) :: dfx
      type(trc_progress_t) :: progress
      integer :: first, last, k

      if (.not. this%dims%shared) error stop "trc_imagfreq_iterative: the fitted products are made for a shared space"
      call progress%start("  imagfreq:   vectors applied", this%nnew, this%opts%verbose)
      last = this%m(1) + this%nnew
      do first = this%m(1) + 1, last, this%opts%batch
         k = min(this%opts%batch, last - first + 1)
         call imagfreq_iterative_fitted(this, la, dfx, k, this%v(1, first), this%ap(1, first), this%am(1, first))
         call progress%update(first + k - 1 - this%m(1))
      end do
   end subroutine iterative_apply_fitted

   subroutine imagfreq_iterative_fitted(this, la, dfx, k, x, yp, ym)
      !! yp := (A+B) x and ym := (A-B) x of k vectors, at most as many as `dfx` was set up for, over its fit
      class(imagfreq_iterative_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(df_excitation_t), intent(inout) :: dfx
      integer, intent(in) :: k
      real(dp), intent(in) :: x(this%nov, k)
      real(dp), intent(inout) :: yp(this%nov, k), ym(this%nov, k)
      real(dp), allocatable :: jx(:, :), k1(:, :), k2(:, :)
      type(timer_type) :: tc
      allocate (jx(this%nov, k), k1(this%nov, k), k2(this%nov, k))
      !$acc enter data create(jx, k1, k2)
      call this%tbl%step_on(la, ST_ITERATIVE_FITTED, tc)
      call dfx%apply(la, k, x, jx, k1, k2, .true.)
      call combine_fitted(this%nov, k, jx, k1, k2, yp, ym)
      call add_diagonal(this%nov, k, this%de, x, yp)
      call add_diagonal(this%nov, k, this%de, x, ym)
      call this%tbl%step_off(la, ST_ITERATIVE_FITTED, tc)
      !$acc exit data delete(jx, k1, k2)
   end subroutine imagfreq_iterative_fitted

   ! ------------------------------------------------------------------ kernels, one launch each

   subroutine imagfreq_iterative_gram(la, n, k, x, gram)
      !! gram := x^T x of the device-resident x, on the host
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: n, k
      real(dp), intent(in) :: x(n, k)
      real(dp), intent(out) :: gram(k, k)
      !$acc enter data create(gram)
      call la%gemm("T", "N", k, k, n, 1.0_dp, x, n, x, n, 0.0_dp, gram, k)
      !$acc exit data copyout(gram)
   end subroutine imagfreq_iterative_gram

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

   subroutine half_density(n, k, sgn, t, d)
      !! d := (T + sgn T^T)/2 of k matrices, from the same ordered pair of elements on both sides of the diagonal, so
      !! that the symmetry the folded kernels need is exact.
      integer, intent(in) :: n, k
      real(dp), intent(in) :: sgn
      real(dp), intent(in) :: t(n, n, k)
      real(dp), intent(out) :: d(n, n, k)
      integer(int64) :: q, n8
      integer :: i, j, l, lo, hi
      real(dp) :: below
      n8 = n
      do concurrent(q=0:n8*n8*k - 1) local(i, j, l, lo, hi, below)
         i = int(mod(q, n8)) + 1
         j = int(mod(q/n8, n8)) + 1
         l = int(q/(n8*n8)) + 1
         lo = min(i, j)
         hi = max(i, j)
         below = 0.5_dp*(t(hi, lo, l) + sgn*t(lo, hi, l))
         ! On the diagonal lo = hi: t or exactly zero.
         if (i < j) below = sgn*below
         d(i, j, l) = below
      end do
   end subroutine half_density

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

   subroutine add_diagonal(n, k, de, x, y)
      !! y += e x, e the orbital-energy differences
      integer, intent(in) :: n, k
      real(dp), intent(in) :: de(n), x(n, k)
      real(dp), intent(inout) :: y(n, k)
      integer(int64) :: t, n8
      integer :: i, j
      n8 = n
      do concurrent(t=0:n8*k - 1) local(i, j)
         i = int(mod(t, n8)) + 1
         j = int(t/n8) + 1
         y(i, j) = y(i, j) + de(i)*x(i, j)
      end do
   end subroutine add_diagonal

end module trc_imagfreq_iterative
