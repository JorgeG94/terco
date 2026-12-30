module trc_imagfreq
   !!
   !! Static and imaginary-frequency response of a converged closed-shell Hartree-Fock reference to a uniform
   !! field and its gradient: the polarizabilities a dispersion potential is built from, and the occupied-virtual
   !! amplitudes behind them, which a caller can contract per localised orbital.
   !!
   !!     type(trc_imagfreq_options_t) :: opts
   !!     type(trc_imagfreq_result_t) :: res
   !!     call trc_scf_run(bas, nocc, nocc, sopts, scf)
   !!     call trc_imagfreq_solve(bas, la, scf, nocc, sopts, opts, res)
   !!     if (res%err%has_error()) ...
   !!     ! res%dd(:, :, 0) static, res%dd(:, :, k) at i res%freq(k)
   !!
   !! Equations, for a real drive h (matrix elements h_ia) and the response S(iv) that is even in v:
   !!
   !!     (A+B) S + v D = -2 h,   v S - (A-B) D = 0,   alpha_kl(iv) = -2 sum_ia h^k_ia S^l_ia
   !!
   !! At v = 0 this is the coupled-perturbed polarizability of trc_cphf. Every occupied orbital responds, cores
   !! included; dropping them is a choice for whoever distributes the amplitudes over orbitals.
   !!
   !! Drives: x, y, z and the traceless quadrupole Q_xx = (2 xx - yy - zz)/2, Q_xy = 3 xy/2, ..., positions taken
   !! from `origin` (the centre of mass by default, with average atomic masses). Q_zz = -Q_xx - Q_yy is not
   !! solved, its row and column are sums. The tensors have no other factor: a GAMESS potential file divides the
   !! quadrupole-quadrupole block by three on top of this.
   !!
   !! Frequencies: by default the 12 Gauss-Legendre nodes t mapped to v = 0.3 (1+t)/(1-t), with the weights of
   !! the integral over v from 0 to infinity (casimir_nodes). Slot 0 of every result is the static one, always
   !! solved because its matrix is the stability test of the reference.
   !!
   !! Methods, chosen by `opts%solver`. The dense matrices A+B and A-B (trc_imagfreq_dense) suit small molecules: memory
   !! grows as (nocc nvir)^2. The iterative solver (trc_imagfreq_iterative) applies them instead, and its memory grows as
   !! nocc nvir. The automatic choice is dense when that fits in the free device memory (`memory_limit`), iterative
   !! otherwise. Both solve the same equations with the same integrals; the iterative answer carries its tolerance.
   !!
   !! A density-fitted reference is solved over its own fit (`dfjk`), an exact one with exact integrals; mixing the
   !! two is refused, since the response would not be the derivative of the energy it came from.
   !!
   !! Refused in `res%err`, before any work: unrestricted and Kohn-Sham references, a continuum solvent, an
   !! unconverged SCF, spherical bases (a fragment potential is Cartesian by convention), functions above f (the
   !! moments stop there), functions dropped for linear dependence, effective core potentials, a gap that is not
   !! positive, unusable frequencies, a fit that does not match, and a molecule over the memory limit. An unstable
   !! reference is an error too, found when its matrix is factorised; the iterative solver finds it only if its space
   !! contains the unstable direction. Single rank: under MPI every rank that calls
   !! this does the whole solve.
   !!
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_casimir, only: casimir_nodes, CASIMIR_N
   use trc_constants, only: trc_atomic_mass_average
   use trc_decontract, only: trc_decontract_options_t, decontract_options_for_exchange, decontract_options_equal
   use trc_device_memory, only: device_memory_free_bytes
   use trc_eri, only: trc_eri_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_imagfreq_dense, only: imagfreq_dense_t, imagfreq_dense_bytes, ST_DRIVES, ST_FITTED, ST_CONTRACT, ST_ENGINE
   use trc_imagfreq_corrected, only: imagfreq_corrected_t, imagfreq_corrected_bytes, imagfreq_corrected_fit_basis
   use trc_imagfreq_iterative, only: imagfreq_iterative_t, imagfreq_iterative_size_t, imagfreq_iterative_options_t, &
                                     imagfreq_iterative_bytes, imagfreq_iterative_min_space, imagfreq_iterative_space, &
                                     ST_ITERATIVE_DRIVES, ST_ITERATIVE_ENGINE, ST_ITERATIVE_CONTRACT, ST_ITERATIVE_FITTED
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_moments, only: trc_ao_moments_t, trc_moments_build, moments_lmax_refusal, N_FIRST_MOMENTS, N_SECOND_MOMENTS
   use trc_scf_context, only: trc_pair_eri_cache_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_settings, only: trc_scf_options_t, trc_scf_result_t, scf_settings_eri_thresh_env
   use trc_tddft_df, only: df_excitation_t, df_request_t, DF_RESERVE
   implicit none
   private

   public :: trc_imagfreq_options_t, trc_imagfreq_result_t
   public :: trc_imagfreq_solve, trc_imagfreq_memory_bytes, trc_imagfreq_max_pairs
   public :: trc_imagfreq_refusal, trc_imagfreq_memory_refusal, trc_imagfreq_centre
   public :: TRC_IMAGFREQ_USE_AUTO, TRC_IMAGFREQ_USE_DENSE, TRC_IMAGFREQ_USE_ITERATIVE
   public :: trc_imagfreq_iterative_bytes
   public :: TRC_SMALL_FIT_AUTO, TRC_SMALL_FIT_OFF, TRC_SMALL_FIT_ON

   integer, parameter :: TRC_IMAGFREQ_USE_AUTO = 0
   !! Dense if it fits in memory, iterative if not.
   integer, parameter :: TRC_IMAGFREQ_USE_DENSE = 1
   !! The dense matrices, one Cholesky factorisation per frequency.
   integer, parameter :: TRC_IMAGFREQ_USE_ITERATIVE = 2
   !! Applications of the operator in one space shared by every drive and frequency.
   integer, parameter :: TRC_SMALL_FIT_AUTO = 0
   !! `trc_imagfreq_options_t%small_fit`: from `SMALL_FIT_PAIRS` pairs on, when it fits in memory.
   integer, parameter :: TRC_SMALL_FIT_OFF = 1, TRC_SMALL_FIT_ON = 2
   integer, parameter :: SMALL_FIT_PAIRS = 20000
   !! nocc nvir. GH200, tolerance 1e-7, the SCF's engine at 1e-12, s without and with the small fit: triglycine in 6-31G*
   !! (8350 pairs) 2.7 and 3.7, aspirin in 6-31G* (7708) 3.9 and 4.3, cholesterol in 6-31G (25488) 13.4 and 10.0,
   !! decaglycine in 6-31G (43090) 8.1 and 7.7.
   integer, parameter :: BATCH_EXACT = 16, BATCH_FITTED = 32
   !! Vectors per pass of the iterative solver when memory allows. An exact pass is one launch per integral class.
   !! GH200, 123 atoms in 6-31G (841 functions, 5.7 MB per density), s per vector in launches of 1, 4 (the engine's
   !! rule), 8 and 16: J and K 0.424, 0.242, 0.227, 0.222; K alone 0.362, 0.163, 0.138, 0.131. A fitted pass rebuilds
   !! the blocks that are not resident once.
   integer(int64), parameter :: LAUNCH_BYTES = 130000000_int64
   !! An exact pass holds fewer vectors when their densities (nao^2 doubles each) exceed this: the same atoms in
   !! 6-31G** (1417 functions, 16 MB per density), launches of 4, 8 and 16: J and K 0.940, 0.891, 0.912; K alone 0.588,
   !! 0.530, 0.543.
   integer, parameter :: BATCH_LEAST = 4
   !! Of an exact pass, whatever the size, while memory allows.
   real(dp), parameter :: THRESH_SHARE = 1.0e-3_dp
   !! The iterative solver's integral threshold is this fraction of its tolerance, or the SCF's if that is larger. It
   !! is a Schwarz bound alone and fixed for the solve, so the operator is one linear operator throughout.

   integer(int64), parameter :: FALLBACK_DEVICE_BYTES = 32000000000_int64
   integer(int64), parameter :: FALLBACK_RESIDENT_BYTES = 4000000000_int64
   !! When the free device memory is unknown (a host build): a 32 GB card less 4 GB for what the SCF and the
   !! integral engine keep resident. `memory_limit` overrides it.

   integer, parameter :: N_DRIVES = 8, N_SOLVED_QUAD = 5, N_QUAD = 6
   !! All drives, the quadrupoles among them, and the quadrupole components reported.

   type :: trc_imagfreq_options_t
      !! What to compute and how.
      integer :: solver = TRC_IMAGFREQ_USE_AUTO
      real(dp), allocatable :: freq(:)
      !! Imaginary frequencies v >= 0 in hartree. Not allocated: the 12 default nodes. Size 0: static only.
      logical :: quadrupole = .true.
      !! Solve the five quadrupole drives beside the three dipoles.
      real(dp), allocatable :: origin(:)
      !! (3) origin of the drives, bohr. Not allocated: the centre of mass.
      integer(int64) :: memory_limit = 0
      !! Device bytes the solve may use; 0 asks the device for what is free.
      integer :: host_max_pairs = 0
      !! Run the matrix algebra in host LAPACK when nocc nvir is at most this; 0 keeps all of it on the device.
      !! Provisional: the crossover has not been measured on a GPU. Results agree to round-off either way.
      integer :: coulomb_chunk = 0
      !! Densities per launch of the exact Coulomb builds; 0 takes the integral engine's rule. The results do not
      !! depend on it beyond round-off.
      real(dp) :: tolerance = 1.0e-7_dp
      !! Relative residual the iterative solver stops at. The molecule's tensors are second order in it, the shares of
      !! localised orbitals first order.
      integer :: max_iteration = 60
      !! Of the iterative solver; reaching it is an error.
      integer :: max_space = 0
      !! Vectors the iterative solver holds before it restarts; 0 takes what memory allows, up to its default.
      integer :: small_fit = TRC_SMALL_FIT_AUTO
      !! Whether the iterative solver over exact integrals does most of its work with a very small fit that exact
      !! products correct (`trc_imagfreq_corrected`). The answer is the exact operators' either way, to `tolerance`.
      !! Never with `max_space`.
      logical :: keep_on_device = .false.
      !! Leave `h` and `s` on the device for whoever contracts them next; the caller then calls the result's
      !! `release_device`. Without effect when the algebra ran on the host.
      logical :: verbose = .false.
      !! Log the size of the problem and a table of the time per step.
   end type trc_imagfreq_options_t

   type :: trc_imagfreq_result_t
      !! The response. Frequency slot 0 is static, slots 1.. are the requested ones in their order.
      type(error_t) :: err
      logical :: converged = .false.
      integer :: nocc = 0, nvir = 0
      integer :: ndrive = 0
      !! Drives solved: 8, or 3 without the quadrupoles.
      real(dp) :: origin(3) = 0.0_dp
      real(dp), allocatable :: freq(:)
      !! (0:nfreq) hartree.
      real(dp), allocatable :: weight(:)
      !! (0:nfreq) quadrature weights of the default nodes; zero in slot 0 and for frequencies the caller chose.
      real(dp), allocatable :: h(:, :, :)
      !! (nocc, nvir, ndrive) the drives <i|h|a>, in the order x y z Q_xx Q_yy Q_xy Q_xz Q_yz.
      real(dp), allocatable :: s(:, :, :, :)
      !! (nocc, nvir, ndrive, 0:nfreq) the amplitudes S of the module header, orbitals in the SCF's order.
      real(dp), allocatable :: dd(:, :, :)
      !! (3, 3, 0:nfreq) dipole-dipole polarizability, bohr^3.
      real(dp), allocatable :: dq(:, :, :)
      !! (3, 6, 0:nfreq) dipole-quadrupole, bohr^4; quadrupole order xx yy zz xy xz yz. Depends on the origin.
      real(dp), allocatable :: qq(:, :, :)
      !! (6, 6, 0:nfreq) quadrupole-quadrupole, bohr^5, without a GAMESS file's factor 1/3.
      real(dp) :: residual = 0.0_dp
      !! The largest residual of the equations relative to their right-hand side.
      integer :: solver = TRC_IMAGFREQ_USE_DENSE
      !! The solver that ran.
      integer :: iterations = 0, applications = 0, restarts = 0
      !! Of the iterative solver: applications counts the vectors A+B was applied to.
      integer :: applications_minus = 0
      !! Those A-B was applied to; the same vectors over a fit.
      integer :: fit_rounds = 0
      !! Rounds of the small fit's correction (`small_fit`), which `iterations` then counts too; 0 when it was not used
      !! or gave up. The applications are those of the exact operators.
      real(dp) :: seconds = 0.0_dp
      !! Wall time of the solve.
      logical :: on_device = .false.
      !! `h` and `s` are on the device too (`keep_on_device`).
      logical :: engine_reused = .false.
      !! The exact integrals came from the engine in `pair_eri_cache`.
   contains
      procedure :: release_device => result_release_device
   end type trc_imagfreq_result_t

contains

   subroutine result_release_device(this)
      !! Drop the device copies of `h` and `s`; the host ones stay. Safe when there are none.
      class(trc_imagfreq_result_t), intent(inout) :: this
      if (.not. this%on_device) return
      !$acc exit data delete(this%h, this%s)
      this%on_device = .false.
   end subroutine result_release_device

   subroutine trc_imagfreq_solve(b, la, scf, nocc, sopts, opts, res, dfjk, ao_moments, pair_eri_cache)
      !! The response of `scf`, the converged SCF of `nocc` doubly occupied orbitals with settings `sopts` in the
      !! basis `b` (on the device). `la` is initialised for `b%nao`. `dfjk` is the fit a density-fitted
      !! reference converged with; it is lent for the call and handed back. A failure is `res%err`, and the
      !! arrays of `res` are then unallocated.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(trc_imagfreq_result_t), intent(out) :: res
      type(df_jk_t), intent(inout), optional :: dfjk
      type(trc_ao_moments_t), intent(in), optional :: ao_moments
      !! The moment matrices of `b` about the drives' origin, already on the device: they are not computed again, and
      !! their origin takes the place of `opts%origin`.
      type(trc_pair_eri_cache_t), intent(inout), optional :: pair_eri_cache
      !! What the SCF kept (trc_scf_run's argument of that name). Its integral engine is used when it is the one this
      !! routine would build: same basis, geometry, threshold and split, without a point group.
      type(imagfreq_dense_t) :: dense
      type(imagfreq_iterative_t) :: iterative
      type(imagfreq_corrected_t) :: corrected
      type(timer_type) :: tm
      character(len=:), allocatable :: reason
      logical :: solved

      call tm%start()
      reason = trc_imagfreq_refusal(b, scf, nocc, sopts, opts, dfjk)
      if (len(reason) > 0) then
         call res%err%set(ERROR_VALIDATION, reason)
         return
      end if
      res%nocc = nocc
      res%nvir = b%nao - nocc
      res%ndrive = drive_count(opts)
      call set_frequencies(opts, res)
      if (present(ao_moments)) then
         res%origin = ao_moments%origin
      else if (allocated(opts%origin)) then
         res%origin = opts%origin
      else
         call trc_imagfreq_centre(b, res%origin, res%err)
      end if
      res%solver = chosen_solver(nocc, res%nvir, opts)
      if (.not. res%err%has_error()) then
         if (res%solver == TRC_IMAGFREQ_USE_ITERATIVE) then
            solved = .false.
            if (small_fit_applies(b%nao, b%natm, sopts, opts, res)) then
               call corrected_prepare(b, la, scf, sopts, opts, res, corrected, ao_moments)
               if (.not. res%err%has_error()) call corrected_iterate(b, la, scf%cmo(:, :, 1), sopts, opts, res, corrected, &
                                                                     pair_eri_cache)
               solved = .not. res%err%has_error()
               if (solved) then
                  call iterative_collect(la, opts, res, corrected%it)
               else
                  call corrected_undo(res, corrected)
               end if
            end if
            if (.not. (solved .or. res%err%has_error())) then
               call iterative_prepare(b, la, scf, sopts, opts, res, iterative, ao_moments)
               if (.not. res%err%has_error()) call iterative_iterate(b, la, scf%cmo(:, :, 1), sopts, res, iterative, dfjk, &
                                                                     pair_eri_cache)
               if (.not. res%err%has_error()) call iterative_collect(la, opts, res, iterative)
            end if
         else
            call dense_response(b, la, scf, scf%cmo(:, :, 1), sopts, opts, res, dense, dfjk, ao_moments, pair_eri_cache)
         end if
      end if
      call dense%release()
      call iterative%release()
      call corrected%release()
      call tm%stop()
      res%seconds = tm%get_elapsed_time()
      if (res%err%has_error()) then
         call res%release_device()
         if (allocated(res%h)) deallocate (res%h)
         if (allocated(res%s)) deallocate (res%s)
         return
      end if
      res%converged = .true.
      if (opts%verbose) then
         call global_logger%info("  imagfreq: largest relative residual "//to_string(res%residual, "es9.2"))
         if (res%fit_rounds > 0) then
            call corrected%it%tbl%report(res%seconds, 0, 1)
         else if (res%solver == TRC_IMAGFREQ_USE_ITERATIVE) then
            call iterative%tbl%report(res%seconds, 0, 1)
         else
            call dense%tbl%report(res%seconds, 0, 1)
         end if
      end if
   end subroutine trc_imagfreq_solve

   subroutine dense_response(b, la, scf, cmo, sopts, opts, res, dense, dfjk, ao_moments, pair_eri_cache)
      !! The dense route from checked input: drives, matrices, solve, tensors. Releases all it maps except `dense`,
      !! which is the caller's. `cmo`, the SCF's orbitals, is used where it is when it is on the device already.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      real(dp), intent(in) :: cmo(b%nao, b%nao)
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(trc_imagfreq_result_t), intent(inout) :: res
      type(imagfreq_dense_t), intent(inout) :: dense
      type(df_jk_t), intent(inout), optional :: dfjk
      type(trc_ao_moments_t), intent(in), optional :: ao_moments
      type(trc_pair_eri_cache_t), intent(inout), optional :: pair_eri_cache
      type(trc_eri_t) :: eri
      type(trc_decontract_options_t) :: policy
      type(df_excitation_t) :: dfx
      type(df_request_t) :: req
      type(timer_type) :: tc, tfit
      real(dp), allocatable :: de(:, :)
      real(dp) :: thresh
      integer :: no, nv

      no = res%nocc
      nv = res%nvir
      call energy_differences(scf, no, nv, de)
      if (sopts%df) then
         ! The fit first: it sizes its blocks by what the matrices will leave, and may refuse.
         req%exchange = .true.
         req%extra_bytes = trc_imagfreq_memory_bytes(no, nv, res%ndrive)
         call tfit%start()
         call dfx%setup(dfjk, la, cmo(:, 1:no), cmo(:, no + 1:), req, res%err)
         if (res%err%has_error()) return
         call la%sync()
         call tfit%stop()
      end if
      call dense%setup(no, nv, no*nv <= opts%host_max_pairs)
      dense%show_progress = opts%verbose
      dense%coulomb_chunk = opts%coulomb_chunk
      if (sopts%df) call dense%tbl%add_time(ST_FITTED, tfit%get_elapsed_time())
      if (opts%verbose) then
         call global_logger%info("  imagfreq: dense response, "//to_string(no)//" occupied x "//to_string(nv)// &
                                 " virtual = "//to_string(no*nv)//" pairs, "//to_string(res%ndrive)//" drives, "// &
                                 to_string(size(res%freq))//" frequencies, "// &
                                 gigabytes(trc_imagfreq_memory_bytes(no, nv, res%ndrive))//" GB, "// &
                                 trim(merge("exact ", "fitted", .not. sopts%df))//" integrals, algebra on the "// &
                                 merge("host  ", "device", dense%on_host))
      end if
      thresh = scf_settings_eri_thresh_env(sopts%eri_thresh)
      !$acc enter data copyin(cmo)

      call dense%tbl%step_on(la, ST_DRIVES, tc)
      call make_drives(b, la, cmo, thresh, res, ao_moments)
      call dense%tbl%step_off(la, ST_DRIVES, tc)

      if (sopts%df) then
         call dense%build_fitted(la, dfx)
         call dfx%restore(dfjk)
         call dfx%release()
      else
         policy = decontract_options_for_exchange(sopts%decontract, 1.0_dp, 0.0_dp)
         res%engine_reused = engine_matches(b, thresh, policy, pair_eri_cache)
         if (res%engine_reused) then
            call dense%build_exact(b, pair_eri_cache%eri, la, cmo)
         else
            call dense%tbl%step_on(la, ST_ENGINE, tc)
            call eri%build(b, thresh, decontract=policy)
            call dense%tbl%step_off(la, ST_ENGINE, tc)
            call dense%build_exact(b, eri, la, cmo)
            call eri%release()
         end if
      end if
      !$acc exit data delete(cmo)
      call dense%assemble(la, de)

      allocate (res%s(no, nv, res%ndrive, 0:ubound(res%freq, 1)))
      if (opts%keep_on_device .and. .not. dense%on_host) then
         ! Mapped here, one reference more than the solve's own: what it leaves on the device then stays.
         !$acc enter data copyin(res%h) create(res%s)
         res%on_device = .true.
      end if
      call dense%solve(la, res%ndrive, ubound(res%freq, 1), res%h, res%freq, res%s, res%err)
      res%residual = dense%residual
      if (res%err%has_error()) return
      call dense%tbl%step_on(la, ST_CONTRACT, tc)
      call contract_tensors(res)
      call dense%tbl%step_off(la, ST_CONTRACT, tc)
   end subroutine dense_response

   subroutine iterative_prepare(b, la, scf, sopts, opts, res, iterative, ao_moments)
      !! The iterative route up to the first vectors: the space, the drives (res%h) and the systems.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(trc_imagfreq_result_t), intent(inout) :: res
      type(imagfreq_iterative_t), intent(inout) :: iterative
      type(trc_ao_moments_t), intent(in), optional :: ao_moments
      type(imagfreq_iterative_size_t) :: dims
      type(imagfreq_iterative_options_t) :: plan
      type(timer_type) :: tc
      real(dp), allocatable :: de(:, :)

      dims = imagfreq_iterative_size_t(res%nocc, res%nvir, res%ndrive, ubound(res%freq, 1), shared=sopts%df)
      plan = iteration_plan(dims, sopts%df, opts)
      call energy_differences(scf, res%nocc, res%nvir, de)
      if (opts%verbose) then
         call global_logger%info("  imagfreq: iterative response, "//to_string(res%nocc)//" occupied x "// &
                                 to_string(res%nvir)//" virtual = "//to_string(res%nocc*res%nvir)//" pairs, "// &
                                 to_string(res%ndrive)//" drives, "//to_string(size(res%freq))//" frequencies, "// &
                                 gigabytes(imagfreq_iterative_bytes(dims, plan%space, plan%batch))//" GB for a space of "// &
                                 to_string(plan%space)//" vectors"//trim(merge("     ", " each", sopts%df))//", "// &
                                 trim(merge("exact ", "fitted", .not. sopts%df))// &
                                 " integrals")
      end if
      call iterative%setup(dims, plan)
      call iterative%tbl%step_on(la, ST_ITERATIVE_DRIVES, tc)
      call make_drives(b, la, scf%cmo(:, :, 1), scf_settings_eri_thresh_env(sopts%eri_thresh), res, ao_moments)
      call iterative%tbl%step_off(la, ST_ITERATIVE_DRIVES, tc)
      call iterative%begin(la, de, res%h, res%freq, res%err)
   end subroutine iterative_prepare

   subroutine iterative_iterate(b, la, cmo, sopts, res, iterative, dfjk, pair_eri_cache)
      !! Apply the operator and extend the space until the systems are solved or `res%err` is set. `cmo`, the SCF's
      !! orbitals, is used where it is when it is on the device already.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, b%nao)
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_imagfreq_result_t), intent(inout) :: res
      type(imagfreq_iterative_t), intent(inout) :: iterative
      type(df_jk_t), intent(inout), optional :: dfjk
      type(trc_pair_eri_cache_t), intent(inout), optional :: pair_eri_cache
      type(trc_eri_t) :: eri
      type(trc_decontract_options_t) :: policy
      type(df_excitation_t) :: dfx
      type(df_request_t) :: request
      type(timer_type) :: tc
      real(dp) :: thresh, loose, lent_thresh

      !$acc enter data copyin(cmo)
      if (sopts%df) then
         ! After the vectors are allocated: the fit sizes its blocks from what they left.
         call iterative%tbl%step_on(la, ST_ITERATIVE_FITTED, tc)
         request = df_request_t(exchange=.true., k2=.true., nvec_max=iterative%opts%batch, &
                                extra_bytes=fitted_pass_bytes(iterative%dims, iterative%opts%batch))
         call dfx%setup(dfjk, la, cmo(:, 1:res%nocc), cmo(:, res%nocc + 1:), request, res%err)
         call iterative%tbl%step_off(la, ST_ITERATIVE_FITTED, tc)
         do while (iterative%nnew > 0 .and. .not. res%err%has_error())
            call iterative%apply_fitted(la, dfx)
            call iterative%advance(la, res%err)
         end do
         call dfx%restore(dfjk)
      else
         thresh = scf_settings_eri_thresh_env(sopts%eri_thresh)
         policy = decontract_options_for_exchange(sopts%decontract, 1.0_dp, 0.0_dp)
         loose = max(thresh, THRESH_SHARE*iterative%opts%tolerance)
         res%engine_reused = engine_matches(b, thresh, policy, pair_eri_cache)
         if (res%engine_reused) then
            ! The SCF's pair list with the looser cut on quartets; the engine is handed back as it came.
            lent_thresh = pair_eri_cache%eri%thresh
            pair_eri_cache%eri%thresh = loose
         else
            call iterative%tbl%step_on(la, ST_ITERATIVE_ENGINE, tc)
            call eri%build(b, loose, decontract=policy)
            call iterative%tbl%step_off(la, ST_ITERATIVE_ENGINE, tc)
         end if
         do while (iterative%nnew > 0 .and. .not. res%err%has_error())
            if (res%engine_reused) then
               call iterative%apply_exact(b, pair_eri_cache%eri, la, cmo)
            else
               call iterative%apply_exact(b, eri, la, cmo)
            end if
            call iterative%advance(la, res%err)
         end do
         if (res%engine_reused) then
            pair_eri_cache%eri%thresh = lent_thresh
         else
            call eri%release()
         end if
      end if
      !$acc exit data delete(cmo)
      res%residual = iterative%residual
      res%iterations = iterative%iterations
      res%applications = iterative%applications
      res%applications_minus = iterative%applications_minus
      res%restarts = iterative%restarts
   end subroutine iterative_iterate

   function small_fit_applies(nao, natm, sopts, opts, res) result(use_it)
      !! Whether to try `trc_imagfreq_corrected`: exact integrals, a molecule large enough to gain, and memory for the
      !! smallest shared space, the corrections and the fit within the half of the budget an iterative solve may fill.
      integer, intent(in) :: nao, natm
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(trc_imagfreq_result_t), intent(in) :: res
      logical :: use_it
      type(imagfreq_iterative_size_t) :: dims
      integer(int64) :: needed
      use_it = .false.
      if (sopts%df .or. opts%max_space > 0 .or. opts%small_fit == TRC_SMALL_FIT_OFF) return
      if (opts%small_fit == TRC_SMALL_FIT_AUTO .and. res%nocc*res%nvir < SMALL_FIT_PAIRS) return
      dims = imagfreq_iterative_size_t(res%nocc, res%nvir, res%ndrive, ubound(res%freq, 1), shared=.true.)
      needed = imagfreq_iterative_bytes(dims, imagfreq_iterative_min_space(dims), BATCH_FITTED) + small_fit_bytes(dims, nao, natm)
      use_it = needed <= device_budget(opts)/2
   end function small_fit_applies

   pure function small_fit_bytes(dims, nao, natm) result(bytes)
      !! The corrections and the packed (mu nu|P) of four functions per atom
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer, intent(in) :: nao, natm
      integer(int64) :: bytes
      bytes = imagfreq_corrected_bytes(dims) + 16_int64*nao*(nao + 1_int64)*natm
   end function small_fit_bytes

   subroutine corrected_prepare(b, la, scf, sopts, opts, res, corrected, ao_moments)
      !! The exact response by way of the small fit, up to the first vectors: the space, the drives (res%h) and the
      !! systems.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(trc_imagfreq_result_t), intent(inout) :: res
      type(imagfreq_corrected_t), intent(inout) :: corrected
      type(trc_ao_moments_t), intent(in), optional :: ao_moments
      type(imagfreq_iterative_size_t) :: dims
      type(imagfreq_iterative_options_t) :: plan
      type(timer_type) :: tc
      real(dp), allocatable :: de(:, :)
      integer(int64) :: fit_bytes

      dims = imagfreq_iterative_size_t(res%nocc, res%nvir, res%ndrive, ubound(res%freq, 1), shared=.true.)
      fit_bytes = small_fit_bytes(dims, b%nao, b%natm)
      plan = imagfreq_iterative_options_t(space=imagfreq_iterative_space(dims, device_budget(opts)/2 - fit_bytes, &
                                                                         BATCH_FITTED), &
                                          batch=BATCH_FITTED, max_iteration=opts%max_iteration, tolerance=opts%tolerance)
      call corrected%setup(dims, plan, exact_batch(b%nao))
      if (opts%verbose) then
         call global_logger%info("  imagfreq: iterative response, "//to_string(res%nocc)//" occupied x "// &
                                 to_string(res%nvir)//" virtual = "//to_string(res%nocc*res%nvir)//" pairs, "// &
                                 to_string(res%ndrive)//" drives, "//to_string(size(res%freq))//" frequencies, exact "// &
                                 "integrals through a fit of an s and a p function per atom, "// &
                                 gigabytes(imagfreq_iterative_bytes(dims, plan%space, plan%batch) + fit_bytes)//" GB")
      end if
      call corrected%it%tbl%step_on(la, ST_ITERATIVE_DRIVES, tc)
      call make_drives(b, la, scf%cmo(:, :, 1), scf_settings_eri_thresh_env(sopts%eri_thresh), res, ao_moments)
      call corrected%it%tbl%step_off(la, ST_ITERATIVE_DRIVES, tc)
      call energy_differences(scf, res%nocc, res%nvir, de)
      call corrected%it%begin(la, de, res%h, res%freq, res%err)
   end subroutine corrected_prepare

   subroutine corrected_iterate(b, la, cmo, sopts, opts, res, corrected, pair_eri_cache)
      !! Rounds of the fitted and the exact operator until the systems are solved or `res%err` is set. `cmo`, the SCF's
      !! orbitals, is used where it is when it is on the device already.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, b%nao)
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(trc_imagfreq_result_t), intent(inout) :: res
      type(imagfreq_corrected_t), intent(inout) :: corrected
      type(trc_pair_eri_cache_t), intent(inout), optional :: pair_eri_cache
      type(trc_eri_t) :: eri
      type(trc_decontract_options_t) :: policy
      type(trc_basis_t) :: aux
      type(trc_pairlist_t) :: pl
      type(df_jk_t) :: fit
      type(df_excitation_t) :: dfx
      type(df_request_t) :: request
      type(timer_type) :: tc
      real(dp) :: thresh, loose, lent_thresh
      integer(int64) :: pass
      logical :: reused

      call imagfreq_corrected_fit_basis(b, aux, res%err)
      if (res%err%has_error()) return
      thresh = scf_settings_eri_thresh_env(sopts%eri_thresh)
      loose = max(thresh, THRESH_SHARE*opts%tolerance)
      !$acc enter data copyin(cmo)
      call corrected%it%tbl%step_on(la, ST_ITERATIVE_FITTED, tc)
      call pl%build(b, thresh)
      call pl%to_device()
      call fit%setup(b, aux, pl, la, res%err, nocc_hint=res%nocc)
      ! The blocks may not take what the exact products allocate later: their matrices and the engine's own.
      pass = 8_int64*exact_batch(b%nao)*(5_int64*b%nao*b%nao + res%nocc*b%nao)
      request = df_request_t(exchange=.true., k2=.true., nvec_max=BATCH_FITTED, &
                             extra_bytes=fitted_pass_bytes(corrected%it%dims, BATCH_FITTED) + 3*pass)
      if (.not. res%err%has_error()) call dfx%setup(fit, la, cmo(:, 1:res%nocc), cmo(:, res%nocc + 1:), request, res%err)
      call corrected%it%tbl%step_off(la, ST_ITERATIVE_FITTED, tc)
      reused = .false.
      if (.not. res%err%has_error()) then
         policy = decontract_options_for_exchange(sopts%decontract, 1.0_dp, 0.0_dp)
         reused = engine_matches(b, thresh, policy, pair_eri_cache)
         if (reused) then
            lent_thresh = pair_eri_cache%eri%thresh
            pair_eri_cache%eri%thresh = loose
            call corrected%solve(b, pair_eri_cache%eri, la, cmo, dfx, opts%verbose, res%err)
            pair_eri_cache%eri%thresh = lent_thresh
         else
            call corrected%it%tbl%step_on(la, ST_ITERATIVE_ENGINE, tc)
            call eri%build(b, loose, decontract=policy)
            call corrected%it%tbl%step_off(la, ST_ITERATIVE_ENGINE, tc)
            call corrected%solve(b, eri, la, cmo, dfx, opts%verbose, res%err)
            call eri%release()
         end if
      end if
      call dfx%restore(fit)
      call fit%release()
      call pl%release()
      call aux%release()
      !$acc exit data delete(cmo)
      if (res%err%has_error()) return
      res%engine_reused = reused
      res%residual = corrected%residual
      res%fit_rounds = corrected%rounds
      res%iterations = corrected%rounds
      res%applications = corrected%applications
      res%applications_minus = corrected%applications_minus
      res%restarts = corrected%it%restarts
   end subroutine corrected_iterate

   subroutine corrected_undo(res, corrected)
      !! After a small fit that did not work out: the plain solver starts afresh, and its verdict counts.
      type(trc_imagfreq_result_t), intent(inout) :: res
      type(imagfreq_corrected_t), intent(inout) :: corrected
      call global_logger%info("  imagfreq: starting over without the small fit ("//res%err%get_message()//")")
      call res%err%clear()
      call corrected%release()
      if (allocated(res%h)) deallocate (res%h)
   end subroutine corrected_undo

   subroutine iterative_collect(la, opts, res, iterative)
      !! The amplitudes and the tensors of a finished solve
      type(trc_linalg_t), intent(inout) :: la
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(trc_imagfreq_result_t), intent(inout) :: res
      type(imagfreq_iterative_t), intent(inout) :: iterative
      type(timer_type) :: tc
      call iterative%tbl%step_on(la, ST_ITERATIVE_CONTRACT, tc)
      call iterative%finish()
      allocate (res%s(res%nocc, res%nvir, res%ndrive, 0:ubound(res%freq, 1)))
      !$acc enter data create(res%s)
      call iterative%solution(la, res%s)
      if (opts%keep_on_device) then
         !$acc enter data copyin(res%h)
         res%on_device = .true.
      else
         !$acc exit data delete(res%s)
      end if
      call contract_tensors(res)
      call iterative%tbl%step_off(la, ST_ITERATIVE_CONTRACT, tc)
   end subroutine iterative_collect

   subroutine energy_differences(scf, no, nv, de)
      !! de(i, a) = e_a - e_i, host
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: no, nv
      real(dp), allocatable, intent(out) :: de(:, :)
      integer :: i, a
      allocate (de(no, nv))
      do a = 1, nv
         do i = 1, no
            de(i, a) = scf%eps(no + a, 1) - scf%eps(i, 1)
         end do
      end do
   end subroutine energy_differences

   subroutine make_drives(b, la, cmo, thresh, res, ao_moments)
      !! res%h, from the caller's moment matrices or from ones made here. `cmo` is used where it is when it is on the
      !! device already.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, b%nao)
      real(dp), intent(in) :: thresh
      type(trc_imagfreq_result_t), intent(inout) :: res
      type(trc_ao_moments_t), intent(in), optional :: ao_moments
      type(trc_pairlist_t) :: pl
      type(trc_ao_moments_t) :: own
      !$acc enter data copyin(cmo)
      if (present(ao_moments)) then
         call drive_elements(la, b%nao, cmo, ao_moments%values, res)
      else
         call pl%build(b, thresh)
         call pl%to_device()
         if (res%ndrive > N_FIRST_MOMENTS) then
            call own%build(b, pl, res%origin)
            call drive_elements(la, b%nao, cmo, own%values, res)
            call own%release()
         else
            call dipole_elements(b, pl, la, cmo, res)
         end if
         call pl%release()
      end if
      !$acc exit data delete(cmo)
   end subroutine make_drives

   function engine_matches(b, thresh, policy, pair_eri_cache) result(lent)
      !! Whether the SCF's integral engine is the one this module would build
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in) :: thresh
      type(trc_decontract_options_t), intent(in) :: policy
      type(trc_pair_eri_cache_t), intent(in), optional :: pair_eri_cache
      logical :: lent
      lent = present(pair_eri_cache)
      if (lent) lent = pair_eri_cache%matches(b, thresh) .and. pair_eri_cache%has_eri .and. &
                       .not. pair_eri_cache%orbits_built
      if (lent) lent = decontract_options_equal(pair_eri_cache%decontract_built, policy)
   end function engine_matches

   pure function fitted_pass_bytes(dims, batch) result(bytes)
      !! What a fitted pass allocates beside the blocks: J, K1 and K2 of `batch` vectors
      type(imagfreq_iterative_size_t), intent(in) :: dims
      integer, intent(in) :: batch
      integer(int64) :: bytes
      bytes = 24_int64*dims%nocc*dims%nvir*batch
   end function fitted_pass_bytes

   pure function exact_batch(nao) result(batch)
      !! Vectors per launch over four-centre integrals
      integer, intent(in) :: nao
      integer :: batch
      batch = int(min(int(BATCH_EXACT, int64), LAUNCH_BYTES/(8_int64*int(nao, int64)**2)))
      batch = max(batch, BATCH_LEAST)
   end function exact_batch

   function iteration_plan(dims, fitted, opts) result(plan)
      !! The space and the pass of an iterative solve. The space is offered half the budget: the rest is for the
      !! integral engine or, over a fit, for its blocks, which are rebuilt in every pass when they do not fit.
      type(imagfreq_iterative_size_t), intent(in) :: dims
      logical, intent(in) :: fitted
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(imagfreq_iterative_options_t) :: plan
      integer(int64) :: limit
      limit = device_budget(opts)/2
      plan%batch = BATCH_FITTED
      if (.not. fitted) plan%batch = exact_batch(dims%nocc + dims%nvir)
      do while (plan%batch > 1 .and. imagfreq_iterative_bytes(dims, imagfreq_iterative_min_space(dims), plan%batch) > limit)
         plan%batch = plan%batch/2
      end do
      plan%space = imagfreq_iterative_space(dims, limit, plan%batch)
      if (opts%max_space > 0) plan%space = opts%max_space
      plan%tolerance = opts%tolerance
      plan%max_iteration = opts%max_iteration
      plan%verbose = opts%verbose
   end function iteration_plan

   function chosen_solver(nocc, nvir, opts) result(solver)
      !! The caller's solver, or the automatic choice
      integer, intent(in) :: nocc, nvir
      type(trc_imagfreq_options_t), intent(in) :: opts
      integer :: solver
      solver = opts%solver
      if (solver /= TRC_IMAGFREQ_USE_AUTO) return
      solver = TRC_IMAGFREQ_USE_DENSE
      if (trc_imagfreq_memory_bytes(nocc, nvir, drive_count(opts)) > device_budget(opts)) solver = TRC_IMAGFREQ_USE_ITERATIVE
   end function chosen_solver

   pure function drive_count(opts) result(ndrive)
      type(trc_imagfreq_options_t), intent(in) :: opts
      integer :: ndrive
      ndrive = merge(N_DRIVES, N_FIRST_MOMENTS, opts%quadrupole)
   end function drive_count

   pure function frequency_count(opts) result(nfreq)
      !! Beside the static one
      type(trc_imagfreq_options_t), intent(in) :: opts
      integer :: nfreq
      nfreq = CASIMIR_N
      if (allocated(opts%freq)) nfreq = size(opts%freq)
   end function frequency_count

   pure function trc_imagfreq_iterative_bytes(nocc, nvir, opts) result(bytes)
      !! The least device bytes an iterative solve runs in, exact or fitted, whichever needs more: the smallest space,
      !! one vector per pass (`imagfreq_iterative_bytes`). What `memory_limit` is compared with.
      integer, intent(in) :: nocc, nvir
      type(trc_imagfreq_options_t), intent(in) :: opts
      integer(int64) :: bytes
      type(imagfreq_iterative_size_t) :: dims
      dims = imagfreq_iterative_size_t(nocc, nvir, drive_count(opts), frequency_count(opts))
      bytes = imagfreq_iterative_bytes(dims, imagfreq_iterative_min_space(dims), 1)
      dims%shared = .true.
      bytes = max(bytes, imagfreq_iterative_bytes(dims, imagfreq_iterative_min_space(dims), 1))
   end function trc_imagfreq_iterative_bytes

   pure function trc_imagfreq_memory_bytes(nocc, nvir, ndrive) result(bytes)
      !! Device bytes of the dense solver for `ndrive` drives, 8 (4 nov^2 + 6 nov ndrive) with nov = nocc nvir;
      !! what `memory_limit` is compared with. A fit's blocks and the integral batches come on top
      !! (imagfreq_dense_bytes).
      integer, intent(in) :: nocc, nvir, ndrive
      integer(int64) :: bytes
      bytes = imagfreq_dense_bytes(nocc, nvir, ndrive)
   end function trc_imagfreq_memory_bytes

   pure function trc_imagfreq_max_pairs(limit, ndrive) result(nov)
      !! The largest nocc nvir whose dense solve fits in `limit` bytes.
      integer(int64), intent(in) :: limit
      integer, intent(in) :: ndrive
      integer :: nov
      real(dp) :: half_b
      if (limit <= 0) then
         nov = 0
         return
      end if
      ! 4 nov^2 + 6 ndrive nov = limit/8; the loops take back what the square root rounded.
      half_b = 0.75_dp*ndrive
      nov = int(sqrt(half_b**2 + real(limit, dp)/32.0_dp) - half_b)
      do while (imagfreq_dense_bytes(1, nov + 1, ndrive) <= limit)
         nov = nov + 1
      end do
      do while (imagfreq_dense_bytes(1, nov, ndrive) > limit)
         nov = nov - 1
      end do
   end function trc_imagfreq_max_pairs

   subroutine set_frequencies(opts, res)
      !! Slot 0 static, then the caller's frequencies (no weights) or the default nodes.
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(trc_imagfreq_result_t), intent(inout) :: res
      integer :: nf
      nf = frequency_count(opts)
      allocate (res%freq(0:nf), res%weight(0:nf))
      res%freq = 0.0_dp
      res%weight = 0.0_dp
      if (allocated(opts%freq)) then
         if (nf > 0) res%freq(1:nf) = opts%freq
      else
         call casimir_nodes(nf, res%freq(1:nf), res%weight(1:nf))
      end if
   end subroutine set_frequencies

   subroutine trc_imagfreq_centre(b, origin, err)
      !! The default origin of the drives, the centre of mass. A ghost centre (no nuclear charge) weighs nothing.
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(out) :: origin(3)
      type(error_t), intent(inout) :: err
      real(dp) :: mass, total
      integer :: k
      origin = 0.0_dp
      total = 0.0_dp
      do k = 1, b%natm
         if (.not. abs(b%at_z(k)) > 0.0_dp) cycle
         mass = trc_atomic_mass_average(b%at_elem(k), err)
         if (err%has_error()) return
         total = total + mass
         origin = origin + mass*b%at_r(:, k)
      end do
      origin = origin/total
   end subroutine trc_imagfreq_centre

   subroutine dipole_elements(b, pl, la, cmo, res)
      !! `drive_elements` for the dipoles alone, which need three of the nine moment matrices. `cmo` is device-resident.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, b%nao)
      type(trc_imagfreq_result_t), intent(inout) :: res
      real(dp), allocatable :: ao(:, :, :)
      allocate (ao(b%nao, b%nao, N_FIRST_MOMENTS))
      !$acc enter data create(ao)
      call trc_moments_build(b, pl, res%origin, N_FIRST_MOMENTS, ao)
      call drive_elements(la, b%nao, cmo, ao, res)
      !$acc exit data delete(ao)
      deallocate (ao)
   end subroutine dipole_elements

   subroutine drive_elements(la, n, cmo, ao, res)
      !! res%h, the drives between occupied and virtual orbitals, from the moment matrices `ao` (the first three are the
      !! dipoles, which is all that is read without the quadrupoles). `cmo` and `ao` are device-resident.
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: n
      real(dp), intent(in) :: cmo(n, n), ao(n, n, *)
      type(trc_imagfreq_result_t), intent(inout) :: res
      real(dp), allocatable :: half(:, :, :), mo(:, :, :)
      type(trc_gemm_batch_t) :: gb
      integer :: no, nv, nm
      integer(int64) :: n8

      n8 = n
      no = res%nocc
      nv = res%nvir
      nm = merge(N_SECOND_MOMENTS, N_FIRST_MOMENTS, res%ndrive > 3)
      allocate (half(n, nv, nm), mo(no, nv, nm))
      !$acc enter data create(half, mo)
      gb = trc_gemm_batch(n, nv, n, nm, lda=n, ldb=n, ldc=n, sa=n8*n8, sb=0_int64, sc=n8*nv)
      call la%gemm_batched(gb, ao, cmo(1, no + 1), half)
      gb = trc_gemm_batch(no, nv, n, nm, lda=n, ldb=n, ldc=no, sa=0_int64, sb=n8*nv, sc=int(no, int64)*nv, transa="T")
      call la%gemm_batched(gb, cmo, half, mo)
      !$acc update self(mo)
      !$acc exit data delete(half, mo)
      allocate (res%h(no, nv, res%ndrive))
      res%h(:, :, 1:3) = mo(:, :, 1:3)
      if (res%ndrive > 3) then
         ! Q_ab = (3 r_a r_b - d_ab r^2)/2, from xx yy zz xy xz yz in slots 4 to 9
         res%h(:, :, 4) = mo(:, :, 4) - 0.5_dp*(mo(:, :, 5) + mo(:, :, 6))
         res%h(:, :, 5) = mo(:, :, 5) - 0.5_dp*(mo(:, :, 4) + mo(:, :, 6))
         res%h(:, :, 6:8) = 1.5_dp*mo(:, :, 7:9)
      end if
      deallocate (half, mo)
   end subroutine drive_elements

   subroutine contract_tensors(res)
      !! The tensors from h and S, on the host: at most 64 dot products of length nocc nvir per frequency, on
      !! amplitudes that come back to the host anyway.
      type(trc_imagfreq_result_t), intent(inout) :: res
      real(dp) :: raw(N_DRIVES, N_DRIVES)
      real(dp), parameter :: EXPAND(N_QUAD, N_SOLVED_QUAD) = reshape([1.0_dp, 0.0_dp, -1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                                     0.0_dp, 1.0_dp, -1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                                     0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
                                                     0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
                                                     0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [N_QUAD, N_SOLVED_QUAD])
      !! The six quadrupole components (xx yy zz xy xz yz) from the five solved (xx yy xy xz yz).
      integer :: f, k, l, nf

      nf = ubound(res%freq, 1)
      allocate (res%dd(3, 3, 0:nf), res%dq(3, 6, 0:nf), res%qq(6, 6, 0:nf))
      res%dq = 0.0_dp
      res%qq = 0.0_dp
      do f = 0, nf
         raw = 0.0_dp
         do l = 1, res%ndrive
            do k = 1, res%ndrive
               raw(k, l) = -2.0_dp*sum(res%h(:, :, k)*res%s(:, :, l, f))
            end do
         end do
         res%dd(:, :, f) = raw(1:3, 1:3)
         res%dq(:, :, f) = matmul(raw(1:3, 4:8), transpose(EXPAND))
         res%qq(:, :, f) = matmul(EXPAND, matmul(raw(4:8, 4:8), transpose(EXPAND)))
      end do
   end subroutine contract_tensors

   function device_budget(opts) result(bytes)
      !! The bytes the matrices may take: the caller's limit, else the device's free memory less the reserve the
      !! other response solvers keep for the libraries, else the fallback card.
      type(trc_imagfreq_options_t), intent(in) :: opts
      integer(int64) :: bytes
      if (opts%memory_limit > 0) then
         bytes = opts%memory_limit
         return
      end if
      bytes = device_memory_free_bytes()
      if (bytes >= 0) then
         bytes = max(bytes - DF_RESERVE, 0_int64)
      else
         bytes = FALLBACK_DEVICE_BYTES - FALLBACK_RESIDENT_BYTES
      end if
   end function device_budget

   function trc_imagfreq_refusal(b, scf, nocc, sopts, opts, dfjk) result(msg)
      !! Why `trc_imagfreq_solve` would refuse these arguments, or an empty string. Costs nothing: a caller with other
      !! work to do before the response asks here first.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(df_jk_t), intent(in), optional :: dfjk
      character(len=:), allocatable :: msg
      msg = reference_refusal(b, scf, nocc, sopts)
      if (len(msg) == 0) msg = option_refusal(opts)
      if (len(msg) == 0) msg = fit_refusal(b, sopts, dfjk)
      if (len(msg) == 0) msg = trc_imagfreq_memory_refusal(nocc, b%nao - nocc, opts)
   end function trc_imagfreq_refusal

   function trc_imagfreq_memory_refusal(nocc, nvir, opts) result(msg)
      !! Why the response of this many orbitals does not fit, or an empty string
      integer, intent(in) :: nocc, nvir
      type(trc_imagfreq_options_t), intent(in) :: opts
      character(len=:), allocatable :: msg
      integer(int64) :: limit, needed
      msg = ""
      limit = device_budget(opts)
      if (chosen_solver(nocc, nvir, opts) == TRC_IMAGFREQ_USE_ITERATIVE) then
         needed = trc_imagfreq_iterative_bytes(nocc, nvir, opts)
         if (needed <= limit) return
         msg = "trc_imagfreq: the iterative response of "//to_string(nocc)//" occupied and "//to_string(nvir)// &
               " virtual orbitals needs at least "//gigabytes(needed)//" GB against a limit of "//gigabytes(limit)//" GB"
      else
         needed = trc_imagfreq_memory_bytes(nocc, nvir, drive_count(opts))
         if (needed <= limit) return
         msg = "trc_imagfreq: the dense response of "//to_string(nocc)//" occupied and "//to_string(nvir)// &
               " virtual orbitals needs "//gigabytes(needed)//" GB against a limit of "//gigabytes(limit)// &
               " GB (largest nocc*nvir: "//to_string(trc_imagfreq_max_pairs(limit, drive_count(opts)))// &
               "); the iterative solver needs "//gigabytes(trc_imagfreq_iterative_bytes(nocc, nvir, opts))//" GB"
      end if
   end function trc_imagfreq_memory_refusal

   function reference_refusal(b, scf, nocc, sopts) result(msg)
      !! Why `scf` is not a reference this solver takes, or an empty string.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      character(len=:), allocatable :: msg

      msg = moments_lmax_refusal(b)
      if (len(msg) > 0) then
         msg = "trc_imagfreq: "//msg
      else if (scf%nspin /= 1) then
         msg = "trc_imagfreq: needs a restricted closed-shell reference; UHF and ROHF are not implemented"
      else if (len_trim(sopts%functional) > 0) then
         msg = "trc_imagfreq: needs a Hartree-Fock reference; the Kohn-Sham response ("//trim(sopts%functional)// &
               ") is not implemented"
      else if (len_trim(sopts%pcm_model) > 0) then
         msg = "trc_imagfreq: a continuum solvent has no response here"
      else if (.not. scf%converged) then
         msg = "trc_imagfreq: the SCF did not converge, so it has no response"
      else if (b%spherical) then
         msg = "trc_imagfreq: needs a Cartesian basis (load it with force_cart); spherical functions are not implemented"
      else if (scf%n_lindep /= 0) then
         msg = "trc_imagfreq: the reference dropped "//to_string(scf%n_lindep)//" functions for linear dependence, "// &
               "which is not implemented"
      else if (size(scf%cmo, 1) /= b%nao .or. size(scf%cmo, 2) /= b%nao) then
         msg = "trc_imagfreq: the reference's orbitals are not square in this basis ("//to_string(size(scf%cmo, 1))// &
               " x "//to_string(size(scf%cmo, 2))//", expected "//to_string(b%nao)//")"
      else if (nocc < 1 .or. nocc >= b%nao) then
         msg = "trc_imagfreq: "//to_string(nocc)//" occupied orbitals of "//to_string(b%nao)// &
               " leave no occupied-virtual pair to respond"
      else if (any(abs(b%at_z) > 0.0_dp .and. abs(b%at_z - real(b%at_elem, dp)) > 0.0_dp)) then
         msg = "trc_imagfreq: effective core potentials (or altered nuclear charges) are not supported yet"
      else if (.not. scf%eps(nocc + 1, 1) > maxval(scf%eps(1:nocc, 1))) then
         msg = "trc_imagfreq: the reference has no positive gap between its occupied and virtual orbitals"
      end if
   end function reference_refusal

   function option_refusal(opts) result(msg)
      !! Why these options cannot be honoured, or an empty string.
      type(trc_imagfreq_options_t), intent(in) :: opts
      character(len=:), allocatable :: msg
      msg = ""
      if (.not. any(opts%solver == [TRC_IMAGFREQ_USE_AUTO, TRC_IMAGFREQ_USE_DENSE, TRC_IMAGFREQ_USE_ITERATIVE])) then
         msg = "trc_imagfreq: unknown solver "//to_string(opts%solver)
      else if (.not. (opts%tolerance > 0.0_dp .and. opts%tolerance < 1.0_dp)) then
         msg = "trc_imagfreq: the tolerance must be between 0 and 1"
      else if (opts%max_iteration < 1) then
         msg = "trc_imagfreq: max_iteration must be at least 1"
      else if (opts%max_space < 0) then
         msg = "trc_imagfreq: max_space must not be negative"
      else if (.not. any(opts%small_fit == [TRC_SMALL_FIT_AUTO, TRC_SMALL_FIT_OFF, TRC_SMALL_FIT_ON])) then
         msg = "trc_imagfreq: unknown small_fit "//to_string(opts%small_fit)
      end if
      if (len(msg) > 0) return
      if (allocated(opts%freq)) then
         if (.not. all(ieee_is_finite(opts%freq) .and. opts%freq >= 0.0_dp)) then
            msg = "trc_imagfreq: imaginary frequencies must be finite and not negative"
            return
         end if
      end if
      if (allocated(opts%origin)) then
         if (size(opts%origin) /= 3) then
            msg = "trc_imagfreq: the origin needs three coordinates"
         else if (.not. all(ieee_is_finite(opts%origin))) then
            msg = "trc_imagfreq: the origin is not finite"
         end if
      end if
   end function option_refusal

   function fit_refusal(b, sopts, dfjk) result(msg)
      !! Why the fit and the reference do not belong together, or an empty string.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_options_t), intent(in) :: sopts
      type(df_jk_t), intent(in), optional :: dfjk
      character(len=:), allocatable :: msg
      integer :: nfit, naux, npack
      msg = ""
      if (.not. present(dfjk)) then
         if (sopts%df) msg = "trc_imagfreq: a density-fitted reference needs the fit its SCF converged with (dfjk)"
         return
      end if
      if (.not. sopts%df) then
         msg = "trc_imagfreq: a fit was given for a reference that is not density-fitted"
      else if (.not. dfjk%is_ready()) then
         msg = "trc_imagfreq: the fit of the density-fitted reference is gone (it was released)"
      else
         call dfjk%dims(nfit, naux, npack)
         if (nfit /= b%nao) msg = "trc_imagfreq: the fit was built for another basis ("//to_string(nfit)// &
                                  " functions against "//to_string(b%nao)//")"
      end if
   end function fit_refusal

   function gigabytes(bytes) result(text)
      !! `bytes` in units of 1e9, as text.
      integer(int64), intent(in) :: bytes
      character(len=:), allocatable :: text
      text = trim(adjustl(to_string(real(bytes, dp)/1.0e9_dp, "f12.3")))
   end function gigabytes

end module trc_imagfreq
