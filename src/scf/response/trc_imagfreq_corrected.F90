module trc_imagfreq_corrected
   !!
   !! The exact iterative response of `trc_imagfreq_iterative` with most of its work moved from four-centre integrals to
   !! a very small fit. The answer is that of the four-centre operators A+B and A-B, not the fit's.
   !!
   !! A is either operator and M a cheap stand-in for it: the fitted one over one s and one p function per atom
   !! (`imagfreq_corrected_fit_basis`), plus a correction of low rank,
   !!
   !!     M = M_fit + W P^T + P W^T,   P^T P = 1,   w = r - p (p^T r)/2,   r = (A - M_before) p,
   !!
   !! symmetric, and equal to A on the span of P. A round is
   !!
   !!  1. solve every system with M, all products from the fit;
   !!  2. of the solutions, each relative to its |g|, take the part outside P and its longest principal axes;
   !!  3. apply A to those few, extend P and W, and correct the products the space already holds, which takes only
   !!     matrix products.
   !!
   !! What M still gets wrong of a system is (A - M) x, x the part of its solution outside P. Its size is first estimated
   !! as the largest |(A - M_before) p| seen times |x|, and when that is small enough measured: with random signs s_k,
   !! |(A - M) sum_k s_k x_k|^2 has the mean sum_k |(A - M) x_k|^2, so `PROBES` exact products give the sum over all
   !! systems, which bounds the worst one. That, added to the residual of the systems solved with M, is what is
   !! compared with the tolerance and reported as the residual.
   !!
   !! O41Si28H54 in 6-31G (841 functions, 175698 pairs), 8 drives, 13 frequencies, to 1e-7 on a GH200: 320 vectors through
   !! A+B, 272 through A-B and 2100 through the fit, 92 s, against 517, 498 and 127 s for the plain solver. Small
   !! molecules lose (`SMALL_FIT_PAIRS` in `trc_imagfreq`).
   !!
   !! The integral threshold is fixed for the solve, as in `trc_imagfreq_iterative`.
   !!
   !! This is an accelerator only: when it cannot finish (out of directions, a stand-in that is not positive definite,
   !! too many rounds) it sets `err` and the caller runs the plain exact solver, whose verdict is the one reported.
   !!
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_types, only: dp, int64, default_int
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t
   use trc_constants, only: trc_covalent_radius
   use trc_eri, only: trc_eri_t
   use trc_error, only: error_t, ERROR_GENERIC
   use trc_imagfreq_iterative, only: imagfreq_iterative_t, imagfreq_iterative_size_t, imagfreq_iterative_options_t, &
                                     imagfreq_exact_pass_t, imagfreq_iterative_exact, imagfreq_iterative_fitted, &
                                     imagfreq_iterative_gram, ST_ITERATIVE_CORRECT
   use trc_linalg, only: trc_linalg_t
   use trc_tddft_df, only: df_excitation_t
   implicit none
   private

   public :: imagfreq_corrected_t, imagfreq_corrected_fit_basis, imagfreq_corrected_bytes

   integer, parameter, public :: DIRECTIONS_PER_ROUND = 16
   !! Vectors each exact operator is applied to per round.
   integer, parameter :: DIRECTIONS_MOST = 480
   !! Columns of P. 123 atoms (O41Si28H54, 6-31G), 8 drives and 13 frequencies to 1e-7, used under 300.
   integer, parameter :: PROBES = 4
   real(dp), parameter :: FIRST_TOLERANCE = 1.0e-2_dp
   !! Of the systems solved with the uncorrected fit, which is wrong by more.
   real(dp), parameter :: INNER_SHARE = 0.3_dp
   !! The systems are solved to this fraction of what M is estimated to get wrong.
   real(dp), parameter :: MODEL_SHARE = 0.5_dp
   !! Of the tolerance: where the estimate of what M gets wrong gives way to the measurement.
   real(dp), parameter :: INNER_LEAST = 0.2_dp
   !! Of the tolerance, the most the residual of the systems solved with M may take in the end. It costs fitted
   !! products only, and what it leaves is what the measurement may find.
   real(dp), parameter :: SIDE_SHARE = 0.35_dp
   !! An operator estimated below this fraction of the tolerance gets no more directions.
   real(dp), parameter :: THETA_S = 3.0_dp, THETA_P = 1.0_dp
   !! Exponents of the small fit, theta/R^2 with R the covalent radius. Error of the fitted A+B and A-B relative to the
   !! operator, on the same 16 vectors, 6-31G for the molecule above and 6-31G* for aspirin (C9H8O4):
   !!
   !!     s, p:       1.4, 1.4         2, 2             3, 3             4.5, 4.5         3, 1
   !!     O41Si28H54  7.5e-2, 1.6e-2   5.8e-2, 1.4e-2   4.5e-2, 1.2e-2   4.0e-2, 1.8e-2   4.0e-2, 1.2e-2
   !!     aspirin, A+B  8.4e-2         7.7e-2           7.1e-2           7.4e-2           6.3e-2
   real(dp), parameter :: SHORTEST = 1.0e-12_dp
   !! A part outside P shorter than this, relative to |g|, is rounding.

   type :: low_rank_t
      !! The correction W P^T + P W^T of one operator.
      logical :: is_plus = .true.
      !! Of A+B, or of A-B.
      integer :: k = 0
      real(dp) :: reach = 0.0_dp
      !! The largest |(A - M) p| when p joined.
      real(dp) :: left = 0.0_dp
      !! What M gets wrong along the shortest direction that joined this round, an estimate of what it gets wrong next.
      real(dp), allocatable :: p(:, :), w(:, :)
      !! (nov, directions) device-resident; the host copies are not kept.
   end type low_rank_t

   type :: imagfreq_corrected_t
      type(imagfreq_iterative_t) :: it
      !! The systems with M in one shared space; it also holds the step table.
      type(low_rank_t) :: plus, minus
      real(dp) :: goal = 0.0_dp
      real(dp) :: residual = huge(1.0_dp)
      !! What was accepted (module header); huge until then.
      integer :: launch = 1
      !! Vectors per exact launch.
      integer :: rounds = 0
      integer :: applications = 0, applications_minus = 0, applications_fitted = 0
      !! Vectors the exact A+B, the exact A-B and the fit were applied to.
   contains
      procedure :: setup => corrected_setup
      procedure :: solve => corrected_solve
      procedure :: release => corrected_release
   end type imagfreq_corrected_t

contains

   pure function direction_count(dims) result(count)
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer :: count
      count = min(DIRECTIONS_MOST, dims%nocc*dims%nvir)
   end function direction_count

   pure function imagfreq_corrected_bytes(dims) result(bytes)
      !! Device bytes of P and W of both operators, beside `imagfreq_iterative_bytes` of the shared space
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer(int64) :: bytes
      bytes = 32_int64*dims%nocc*dims%nvir*direction_count(dims)
   end function imagfreq_corrected_bytes

   subroutine imagfreq_corrected_fit_basis(b, aux, err)
      !! One s and one p function on every atom of `b`, exponents from its covalent radius (`THETA_S`, `THETA_P`); on the
      !! device. `err` for an element without a radius. The functions' lengths are left as they come: a fit does not
      !! depend on them.
      type(trc_basis_t), intent(in) :: b
      type(trc_basis_t), intent(inout) :: aux
      type(error_t), intent(inout) :: err
      integer, allocatable :: l(:), np(:)
      real(dp), allocatable :: e(:, :), c(:, :), r(:, :)
      real(dp) :: radius
      integer :: ia
      allocate (l(2*b%natm), np(2*b%natm), e(1, 2*b%natm), c(1, 2*b%natm), r(3, 2*b%natm))
      np = 1
      c = 1.0_dp
      do ia = 1, b%natm
         radius = trc_covalent_radius(b%at_elem(ia), err)
         if (err%has_error()) return
         l(2*ia - 1:2*ia) = [0, 1]
         e(1, 2*ia - 1:2*ia) = [THETA_S, THETA_P]/radius**2
         r(:, 2*ia - 1) = b%at_r(:, ia)
         r(:, 2*ia) = b%at_r(:, ia)
      end do
      call aux%build(2*b%natm, l, np, e, c, r, b%natm, b%at_z, b%at_r, 1, at_elem=b%at_elem)
      call aux%to_device()
   end subroutine imagfreq_corrected_fit_basis

   subroutine corrected_setup(this, dims, opts, launch)
      !! Allocate and map. `dims` must ask for the shared space; `launch` vectors go into one exact launch.
      class(imagfreq_corrected_t), intent(inout) :: this
      type(imagfreq_iterative_size_t), intent(in) :: dims
      type(imagfreq_iterative_options_t), intent(in) :: opts
      integer, intent(in) :: launch
      type(imagfreq_iterative_options_t) :: inner
      integer :: nov, most
      call this%release()
      inner = opts
      inner%verbose = .false.
      inner%tolerance = max(FIRST_TOLERANCE, opts%tolerance)
      call this%it%setup(dims, inner)
      this%goal = opts%tolerance
      this%launch = launch
      this%residual = huge(1.0_dp)
      this%rounds = 0
      this%applications = 0
      this%applications_minus = 0
      this%applications_fitted = 0
      this%plus%is_plus = .true.
      this%minus%is_plus = .false.
      nov = this%it%nov
      most = direction_count(dims)
      allocate (this%plus%p(nov, most), this%plus%w(nov, most), this%minus%p(nov, most), this%minus%w(nov, most))
      !$acc enter data create(this%plus%p, this%plus%w, this%minus%p, this%minus%w)
   end subroutine corrected_setup

   subroutine drop_corrections(this)
      !! Unmap and free P and W
      class(imagfreq_corrected_t), intent(inout) :: this
      this%plus%k = 0
      this%minus%k = 0
      this%plus%reach = 0.0_dp
      this%minus%reach = 0.0_dp
      if (.not. allocated(this%plus%p)) return
      !$acc exit data delete(this%plus%p, this%plus%w, this%minus%p, this%minus%w)
      deallocate (this%plus%p, this%plus%w, this%minus%p, this%minus%w)
   end subroutine drop_corrections

   subroutine corrected_release(this)
      !! Unmap and free everything. The counters and the step table stay readable. Safe on an object never set up.
      class(imagfreq_corrected_t), intent(inout) :: this
      call drop_corrections(this)
      call this%it%release()
   end subroutine corrected_release

   subroutine corrected_solve(this, b, eri, la, cmo, dfx, verbose, err)
      !! After `this%it%begin`: rounds until the answer is accepted or `err` is set. `dfx` is the small fit, set up with
      !! exchange and K2; `cmo` (nao, nocc + nvir) is device-resident. The solution is then `this%it`'s.
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, this%it%dims%nocc + this%it%dims%nvir)
      type(df_excitation_t), intent(inout) :: dfx
      logical, intent(in) :: verbose
      type(error_t), intent(inout) :: err
      integer :: many_chunk, max_rounds
      logical :: done
      many_chunk = eri%many_chunk
      max_rounds = this%it%opts%max_iteration
      done = .false.
      ! No vectors from the start: no drive has an occupied-virtual element, and the response is zero.
      if (this%it%nnew == 0 .and. .not. err%has_error()) then
         done = .true.
         this%residual = 0.0_dp
      end if
      do while (.not. (done .or. err%has_error()))
         this%it%iterations = 0
         do while (this%it%nnew > 0 .and. .not. err%has_error())
            call model_new_vectors(this, la, dfx)
            call this%it%advance(la, err)
         end do
         if (err%has_error()) exit
         call correct(this, b, eri, la, cmo, dfx, done, err)
         if (done .or. err%has_error()) exit
         this%rounds = this%rounds + 1
         if (verbose) call log_round(this)
         if (this%rounds >= max_rounds) then
            call err%set(ERROR_GENERIC, "trc_imagfreq: the corrected fit did not converge in "//to_string(this%rounds)//" rounds")
            exit
         end if
         ! Nothing new to apply: the corrected products give new solutions, residuals and vectors.
         call this%it%advance(la, err)
      end do
      eri%many_chunk = many_chunk
      call drop_corrections(this)
   end subroutine corrected_solve

   subroutine log_round(this)
      class(imagfreq_corrected_t), intent(in) :: this
      call global_logger%info("  imagfreq:   round "//to_string(this%rounds)//": exact products of "// &
                              to_string(this%applications)//"+"//to_string(this%applications_minus)//" vectors, fitted of "// &
                              to_string(this%applications_fitted)//", next to a residual of "// &
                              to_string(this%it%opts%tolerance, "es8.1")//", "// &
                              to_string(nint(this%it%clock%get_elapsed_time()))//" s")
   end subroutine log_round

   ! ------------------------------------------------------------------ the stand-in M

   subroutine model_new_vectors(this, la, dfx)
      !! M times the vectors of the space that wait for their products, for both operators
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(df_excitation_t), intent(inout) :: dfx
      integer :: first, k, last
      last = this%it%m(1) + this%it%fresh(1)
      do first = this%it%m(1) + 1, last, this%it%opts%batch
         k = min(this%it%opts%batch, last - first + 1)
         call model_products(this, la, dfx, k, this%it%v(1, first), this%it%ap(1, first), this%it%am(1, first))
      end do
   end subroutine model_new_vectors

   subroutine model_products(this, la, dfx, k, x, yp, ym)
      !! yp and ym := M x of A+B and of A-B
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(df_excitation_t), intent(inout) :: dfx
      integer, intent(in) :: k
      real(dp), intent(in) :: x(this%it%nov, k)
      real(dp), intent(inout) :: yp(this%it%nov, k), ym(this%it%nov, k)
      type(timer_type) :: tc
      call imagfreq_iterative_fitted(this%it, la, dfx, k, x, yp, ym)
      call this%it%tbl%step_on(la, ST_ITERATIVE_CORRECT, tc)
      call add_correction(la, this%it%nov, this%plus%k, this%plus%p, this%plus%w, k, x, yp)
      call add_correction(la, this%it%nov, this%minus%k, this%minus%p, this%minus%w, k, x, ym)
      call this%it%tbl%step_off(la, ST_ITERATIVE_CORRECT, tc)
      this%applications_fitted = this%applications_fitted + k
   end subroutine model_products

   subroutine add_correction(la, n, k, p, w, nx, x, y)
      !! y += (W P^T + P W^T) x over k columns of P and W
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: n, k, nx
      real(dp), intent(in) :: p(n, *), w(n, *), x(n, nx)
      real(dp), intent(inout) :: y(n, nx)
      real(dp), allocatable :: t(:, :)
      if (k < 1) return
      allocate (t(k, nx))
      !$acc enter data create(t)
      call la%gemm("T", "N", k, nx, n, 1.0_dp, p, n, x, n, 0.0_dp, t, k)
      call la%gemm("N", "N", n, nx, k, 1.0_dp, w, n, t, k, 1.0_dp, y, n)
      call la%gemm("T", "N", k, nx, n, 1.0_dp, w, n, x, n, 0.0_dp, t, k)
      call la%gemm("N", "N", n, nx, k, 1.0_dp, p, n, t, k, 1.0_dp, y, n)
      call la%sync()
      !$acc exit data delete(t)
   end subroutine add_correction

   subroutine exact_in_launches(this, b, eri, la, cmo, pass, x, y)
      !! y := A x from four-centre integrals
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, this%it%dims%nocc + this%it%dims%nvir)
      type(imagfreq_exact_pass_t), intent(in) :: pass
      real(dp), intent(in) :: x(this%it%nov, pass%k)
      real(dp), intent(inout) :: y(this%it%nov, pass%k)
      type(imagfreq_exact_pass_t) :: now
      integer :: first
      now = pass
      do first = 1, pass%k, this%launch
         now%k = min(this%launch, pass%k - first + 1)
         call imagfreq_iterative_exact(this%it, b, eri, la, cmo, now, x(1, first), y(1, first))
      end do
      if (pass%plus) then
         this%applications = this%applications + pass%k
      else
         this%applications_minus = this%applications_minus + pass%k
      end if
   end subroutine exact_in_launches

   ! ------------------------------------------------------------------ a round

   subroutine correct(this, b, eri, la, cmo, dfx, done, err)
      !! The systems are solved with M: accept the solutions, or give M more directions and set the tolerance the
      !! systems are solved to next.
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, this%it%dims%nocc + this%it%dims%nvir)
      type(df_excitation_t), intent(inout) :: dfx
      logical, intent(out) :: done
      type(error_t), intent(inout) :: err
      real(dp) :: wrong(2)
      !! What M is estimated to get wrong of the worst system, A+B and A-B
      real(dp) :: found(2)
      !! The same measured, over all systems
      integer :: nlate, before

      nlate = this%it%nsys - this%it%dims%ndrive
      done = .false.
      wrong = huge(1.0_dp)
      if (this%plus%k > 0) wrong(1) = this%plus%reach*longest_outside(this, la, this%plus, this%it%nsys)
      if (nlate == 0) then
         wrong(2) = 0.0_dp
      else if (this%minus%k > 0) then
         wrong(2) = this%minus%reach*longest_outside(this, la, this%minus, nlate)
      end if
      if (all(wrong < MODEL_SHARE*this%goal)) then
         if (.not. this%it%residual <= INNER_LEAST*this%goal) then
            this%it%opts%tolerance = INNER_LEAST*this%goal
            return
         end if
         found = 0.0_dp
         call probe(this, b, eri, la, cmo, dfx, this%plus, found(1))
         if (nlate > 0) call probe(this, b, eri, la, cmo, dfx, this%minus, found(2))
         this%residual = this%it%residual + norm2(found)
         done = this%residual <= this%goal
         if (done) return
         this%residual = huge(1.0_dp)
         ! The measurement sums over the systems and can fail where the estimate passed: the worse operator goes on.
         wrong(merge(1, 2, found(1) >= found(2))) = huge(1.0_dp)
      end if
      this%plus%left = 0.0_dp
      this%minus%left = 0.0_dp
      before = this%plus%k + this%minus%k
      if (.not. wrong(1) < SIDE_SHARE*this%goal) call add_directions(this, b, eri, la, cmo, dfx, this%plus, err)
      if (err%has_error()) return
      if (.not. wrong(2) < SIDE_SHARE*this%goal) call add_directions(this, b, eri, la, cmo, dfx, this%minus, err)
      if (err%has_error()) return
      if (this%plus%k + this%minus%k == before) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: the corrected fit ran out of directions")
         return
      end if
      this%it%opts%tolerance = max(INNER_LEAST*this%goal, min(INNER_SHARE*max(this%plus%left, this%minus%left), FIRST_TOLERANCE))
   end subroutine correct

   pure function solution_count(this, corr) result(ncol)
      !! The solutions `corr`'s operator acts on: S of every system for A+B, D of those with v > 0 for A-B
      class(imagfreq_corrected_t), intent(in) :: this
      type(low_rank_t), intent(in) :: corr
      integer :: ncol
      ncol = this%it%nsys
      if (.not. corr%is_plus) ncol = ncol - this%it%dims%ndrive
   end function solution_count

   subroutine outside(this, la, corr, ncol, gram)
      !! it%c(:, 1:ncol) := (1 - P P^T) of the solutions A+B acts on (S, `ncol` = nsys) or A-B does (D, those with v > 0),
      !! in units of their system's |g|, D with its residual's factor q; `gram` their overlap.
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(low_rank_t), intent(in) :: corr
      integer, intent(in) :: ncol
      real(dp), intent(out) :: gram(ncol, ncol)
      real(dp), allocatable :: coef(:, :), t(:, :)
      real(dp) :: g
      integer :: sys, off, j, pass, n, m
      n = this%it%nov
      m = this%it%m(1)
      off = this%it%nsys - ncol
      allocate (coef(m, ncol))
      coef = 0.0_dp
      do j = 1, ncol
         sys = off + j
         g = this%it%gnorm(mod(sys - 1, this%it%dims%ndrive) + 1)
         if (.not. g > 0.0_dp) cycle
         if (off == 0) then
            coef(:, j) = this%it%cs(1:m, sys)/g
         else
            coef(:, j) = this%it%cd(1:m, sys)*this%it%second(sys)/g
         end if
      end do
      !$acc enter data copyin(coef)
      call la%gemm("N", "N", n, ncol, m, 1.0_dp, this%it%v, n, coef, m, 0.0_dp, this%it%c, n)
      call la%sync()
      !$acc exit data delete(coef)
      if (corr%k > 0) then
         allocate (t(corr%k, ncol))
         !$acc enter data create(t)
         do pass = 1, 2
            call la%gemm("T", "N", corr%k, ncol, n, 1.0_dp, corr%p, n, this%it%c, n, 0.0_dp, t, corr%k)
            call la%gemm("N", "N", n, ncol, corr%k, -1.0_dp, corr%p, n, t, corr%k, 1.0_dp, this%it%c, n)
         end do
         call la%sync()
         !$acc exit data delete(t)
      end if
      call imagfreq_iterative_gram(la, n, ncol, this%it%c, gram)
      gram = 0.5_dp*(gram + transpose(gram))
   end subroutine outside

   function longest_outside(this, la, corr, ncol) result(length)
      !! The longest column of `outside`
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(low_rank_t), intent(in) :: corr
      integer, intent(in) :: ncol
      real(dp) :: length
      real(dp), allocatable :: gram(:, :)
      integer :: j
      allocate (gram(ncol, ncol))
      call outside(this, la, corr, ncol, gram)
      length = 0.0_dp
      do j = 1, ncol
         ! Not max(): a NaN has to come through.
         if (.not. sqrt(gram(j, j)) <= length) length = sqrt(gram(j, j))
      end do
   end function longest_outside

   subroutine add_directions(this, b, eri, la, cmo, dfx, corr, err)
      !! The longest principal axes of `outside` join the correction, and the products and the projected matrix of the
      !! space follow. `corr` is `this%plus` or `this%minus`.
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, this%it%dims%nocc + this%it%dims%nvir)
      type(df_excitation_t), intent(inout) :: dfx
      type(low_rank_t), intent(inout) :: corr
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: gram(:, :), level(:), q(:, :), x(:, :), yp(:, :), ym(:, :), t(:, :), h(:, :)
      type(timer_type) :: tc
      integer(default_int) :: info
      integer :: j, k, n, ncol, new, room

      n = this%it%nov
      ncol = solution_count(this, corr)
      room = min(DIRECTIONS_PER_ROUND, size(corr%p, 2) - corr%k, ncol)
      if (room < 1) return
      call this%it%tbl%step_on(la, ST_ITERATIVE_CORRECT, tc)
      allocate (gram(ncol, ncol), level(ncol), q(ncol, room))
      call outside(this, la, corr, ncol, gram)
      call this%it%tbl%step_off(la, ST_ITERATIVE_CORRECT, tc)
      if (.not. all(ieee_is_finite(gram))) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: the corrected fit broke down: a solution is not finite")
         return
      end if
      call pic_syev(gram, level, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: the overlap of the solutions could not be diagonalised")
         return
      end if
      k = 0
      do j = ncol, 1, -1
         if (k == room .or. level(j) <= SHORTEST**2) exit
         k = k + 1
         q(:, k) = gram(:, j)/sqrt(level(j))
      end do
      if (k == 0) return
      new = corr%k + 1
      call this%it%tbl%step_on(la, ST_ITERATIVE_CORRECT, tc)
      allocate (x(n, k), yp(n, k), ym(n, k), t(k, k), h(k, k))
      !$acc enter data copyin(q) create(x, yp, ym, t)
      call la%gemm("N", "N", n, k, ncol, 1.0_dp, this%it%c, n, q, ncol, 0.0_dp, x, n)
      call la%sync()
      call orthonormalise(la, n, corr%k, k, corr%p, x, corr%p(1, new), err)
      call this%it%tbl%step_off(la, ST_ITERATIVE_CORRECT, tc)
      if (.not. err%has_error()) then
         call model_products(this, la, dfx, k, corr%p(1, new), yp, ym)
         call exact_in_launches(this, b, eri, la, cmo, imagfreq_exact_pass_t(corr%is_plus, k), corr%p(1, new), corr%w(1, new))
         call this%it%tbl%step_on(la, ST_ITERATIVE_CORRECT, tc)
         if (corr%is_plus) then
            call subtract(n, k, yp, corr%w(1, new))
         else
            call subtract(n, k, ym, corr%w(1, new))
         end if
         call imagfreq_iterative_gram(la, n, k, corr%w(1, new), h)
         do j = 1, k
            corr%reach = max(corr%reach, sqrt(h(j, j)))
         end do
         corr%left = corr%reach*sqrt(level(ncol - k + 1))
         ! w := r - p (p^T r)/2
         call la%gemm("T", "N", k, k, n, 1.0_dp, corr%p(1, new), n, corr%w(1, new), n, 0.0_dp, t, k)
         call la%gemm("N", "N", n, k, k, -0.5_dp, corr%p(1, new), n, t, k, 1.0_dp, corr%w(1, new), n)
         call la%sync()
         if (corr%is_plus) then
            call correct_space(this, la, k, corr%p(1, new), corr%w(1, new), this%it%ap, this%it%a)
         else
            call correct_space(this, la, k, corr%p(1, new), corr%w(1, new), this%it%am, this%it%b)
         end if
         corr%k = corr%k + k
         call this%it%tbl%step_off(la, ST_ITERATIVE_CORRECT, tc)
      end if
      !$acc exit data delete(q, x, yp, ym, t)
   end subroutine add_directions

   subroutine correct_space(this, la, k, p, w, ax, a)
      !! The change (W P^T + P W^T) of one operator in its products `ax` with the space and in its projection `a`
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: k
      real(dp), intent(in) :: p(this%it%nov, k), w(this%it%nov, k)
      real(dp), intent(inout) :: ax(this%it%nov, this%it%opts%space), a(this%it%opts%space, this%it%opts%space)
      real(dp), allocatable :: vp(:, :), vw(:, :), da(:, :)
      integer :: n, m
      n = this%it%nov
      m = this%it%m(1)
      allocate (vp(m, k), vw(m, k), da(m, m))
      !$acc enter data create(vp, vw)
      call la%gemm("T", "N", m, k, n, 1.0_dp, this%it%v, n, p, n, 0.0_dp, vp, m)
      call la%gemm("T", "N", m, k, n, 1.0_dp, this%it%v, n, w, n, 0.0_dp, vw, m)
      call la%sync()
      !$acc exit data copyout(vp, vw)
      call pic_gemm(vp, vw, da, transb="T")
      a(1:m, 1:m) = a(1:m, 1:m) + da + transpose(da)
      call add_correction(la, n, k, p, w, m, this%it%v, ax)
   end subroutine correct_space

   subroutine orthonormalise(la, n, k0, k, p, x, axes, err)
      !! axes := the k nearly orthonormal columns of x made so to rounding, against the first k0 of p and each other
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: n, k0, k
      real(dp), intent(in) :: p(n, *)
      real(dp), intent(inout) :: x(n, k), axes(n, k)
      type(error_t), intent(inout) :: err
      real(dp), allocatable :: t(:, :), gram(:, :), level(:), q(:, :)
      real(dp), parameter :: LOST = 0.25_dp
      integer(default_int) :: info
      integer :: j
      if (k0 > 0) then
         allocate (t(k0, k))
         !$acc enter data create(t)
         call la%gemm("T", "N", k0, k, n, 1.0_dp, p, n, x, n, 0.0_dp, t, k0)
         call la%gemm("N", "N", n, k, k0, -1.0_dp, p, n, t, k0, 1.0_dp, x, n)
         call la%sync()
         !$acc exit data delete(t)
      end if
      allocate (gram(k, k), level(k), q(k, k))
      call imagfreq_iterative_gram(la, n, k, x, gram)
      gram = 0.5_dp*(gram + transpose(gram))
      call pic_syev(gram, level, jobz="V", uplo="U", info=info)
      if (info /= 0 .or. .not. level(1) > LOST) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: the corrected fit's new directions are not independent")
         return
      end if
      do j = 1, k
         q(:, j) = gram(:, j)/sqrt(level(j))
      end do
      !$acc enter data copyin(q)
      call la%gemm("N", "N", n, k, k, 1.0_dp, x, n, q, k, 0.0_dp, axes, n)
      call la%sync()
      !$acc exit data delete(q)
   end subroutine orthonormalise

   subroutine probe(this, b, eri, la, cmo, dfx, corr, found)
      !! sqrt(sum over the systems of |(A - M) x|^2), x the columns of `outside`, from random combinations (module header).
      !! The signs are the same in every run.
      class(imagfreq_corrected_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, this%it%dims%nocc + this%it%dims%nvir)
      type(df_excitation_t), intent(inout) :: dfx
      type(low_rank_t), intent(in) :: corr
      real(dp), intent(out) :: found
      real(dp), allocatable :: gram(:, :), s(:, :), x(:, :), yp(:, :), ym(:, :), z(:, :)
      real(dp) :: h(PROBES, PROBES)
      real(dp) :: whole
      integer(int64) :: draw
      integer :: i, j, n, ncol
      n = this%it%nov
      ncol = solution_count(this, corr)
      allocate (gram(ncol, ncol), s(ncol, PROBES))
      call outside(this, la, corr, ncol, gram)
      whole = 0.0_dp
      do j = 1, ncol
         whole = whole + gram(j, j)
      end do
      whole = sqrt(whole)
      found = 0.0_dp
      if (whole <= SHORTEST) return
      ! Unit length for the products: the integral threshold is absolute.
      draw = 12345_int64
      do j = 1, PROBES
         do i = 1, ncol
            draw = mod(draw*48271_int64, 2147483647_int64)
            s(i, j) = merge(1.0_dp, -1.0_dp, mod(draw/65536_int64, 2_int64) == 0_int64)/whole
         end do
      end do
      allocate (x(n, PROBES), yp(n, PROBES), ym(n, PROBES), z(n, PROBES))
      !$acc enter data copyin(s) create(x, yp, ym, z)
      call la%gemm("N", "N", n, PROBES, ncol, 1.0_dp, this%it%c, n, s, ncol, 0.0_dp, x, n)
      call la%sync()
      call model_products(this, la, dfx, PROBES, x, yp, ym)
      call exact_in_launches(this, b, eri, la, cmo, imagfreq_exact_pass_t(corr%is_plus, PROBES), x, z)
      if (corr%is_plus) then
         call subtract(n, PROBES, yp, z)
      else
         call subtract(n, PROBES, ym, z)
      end if
      call imagfreq_iterative_gram(la, n, PROBES, z, h)
      !$acc exit data delete(s, x, yp, ym, z)
      found = 0.0_dp
      do j = 1, PROBES
         found = found + h(j, j)
      end do
      found = whole*sqrt(found/PROBES)
   end subroutine probe

   subroutine subtract(n, k, x, y)
      !! y := y - x
      integer, intent(in) :: n, k
      real(dp), intent(in) :: x(n, k)
      real(dp), intent(inout) :: y(n, k)
      integer(int64) :: t, n8
      integer :: i, j
      n8 = n
      do concurrent(t=0:n8*k - 1) local(i, j)
         i = int(mod(t, n8)) + 1
         j = int(t/n8) + 1
         y(i, j) = y(i, j) - x(i, j)
      end do
   end subroutine subtract

end module trc_imagfreq_corrected
