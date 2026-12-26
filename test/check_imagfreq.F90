module check_imagfreq_suite
   !!
   !! Static and imaginary-frequency dipole and quadrupole polarizabilities (trc_imagfreq_solve) of an RHF
   !! reference, one (molecule, basis, exact or fitted) per process:
   !!  1. nodes, weights and the tensors dd, dq, qq at v = 0 and the 12 default nodes against pyscf integrals and
   !!     an LU solution of the coupled equations (test/pyscf_refs/generate.py, `imagfreq_*`), at pyscf's centre of
   !!     mass, and the isotropic C6 from them;
   !!  2. the default origin against that centre of mass;
   !!  3. dd and qq symmetric (S of one drive against h of another, nothing imposes it), qq traceless;
   !!  4. high frequency: v^2 dd tends to 4 h (A-B) h of the same reference file;
   !!  5. the host-algebra route equals the device one, and a caller's frequency list equals the default nodes;
   !!  6. with a fit: chunks of auxiliary functions, resident, rebuilt and mixed, equal the unblocked matrices;
   !!  7. the iterative solver against the dense one: at two tolerances, in a space so small that it restarts, over a
   !!     fit whose blocks are rebuilt, at its memory limit, with the SCF's integral engine, which it must hand back
   !!     as it came; through the small fit that exact products correct, which must give the exact answer and leave the
   !!     verdict to the plain solver when it gives up; what it must report instead of an answer;
   !!  8. the refusals, by the words that name them, and the memory limit at the exact byte, where the automatic
   !!     choice changes solver.
   !! Mode "unstable" instead runs singlet O2 with (pi*_x)^2 occupied: its real RHF solution lies above the complex
   !! (pi*_+)^2 one, so A-B is not positive definite and the solve must fail, not return a number.
   !!
   !! Arguments: xyz basis.json aux.json|none reference.ref [mode]. Run from test/.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_constants, only: PI
   use trc_linalg, only: trc_linalg_t
   use trc_error, only: error_t
   use trc_scf_context, only: trc_pair_eri_cache_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_scf_df, only: df_jk_t
   use trc_tddft_df, only: tddft_df_set_blocks
   use trc_df_kernels, only: DF_LMAX_AUX
   use trc_imagfreq, only: trc_imagfreq_options_t, trc_imagfreq_result_t, trc_imagfreq_solve, trc_imagfreq_memory_bytes, &
                           trc_imagfreq_iterative_bytes, TRC_IMAGFREQ_USE_DENSE, TRC_IMAGFREQ_USE_ITERATIVE, TRC_SMALL_FIT_ON
   use trc_test_basis, only: read_xyz
   use trc_basis_json, only: trc_basis_from_json
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_vector, ref_read_matrix, ref_read_matrix3
   implicit none
   private
   public :: collect_imagfreq, collect_unstable, imagfreq_setup, imagfreq_teardown
   public :: xyz_arg, basis_arg, aux_arg, ref_arg

   character(len=256) :: xyz_arg = "", basis_arg = "", aux_arg = "none", ref_arg = ""

   real(dp), parameter :: TOL_TENSOR = 3.0e-8_dp
   !! Relative to the largest element of each block at each frequency. Ten times the largest difference measured
   !! (3.2e-9, both programs' SCF convergence, first order in the orbitals).
   real(dp), parameter :: TOL_SYMMETRY = 1.0e-12_dp
   !! 1.6e-15 measured on the host.
   real(dp), parameter :: TOL_ROUTE = 1.0e-11_dp
   !! The same matrices summed in another order: 1.1e-15 measured on the host.

   real(dp), parameter :: TOL_ITER = 1.0e-6_dp
   !! Amplitudes of the iterative solver at its default tolerance of 1e-7.
   real(dp), parameter :: TOL_ITER_TENSOR = 1.0e-10_dp
   !! Its tensors.

   type(trc_basis_t), save :: bas, aux
   type(trc_pairlist_t), save :: pl
   type(trc_linalg_t), save :: la
   type(df_jk_t), save :: dfjk
   type(trc_scf_options_t), save :: sopts
   type(trc_scf_result_t), save :: scf
   type(trc_imagfreq_result_t), save :: base
   integer, save :: nocc = 0
   real(dp), save :: e_ref, origin(3), dd_limit(3, 3)
   real(dp), save :: freq(12), weight(12), dd(3, 3, 0:12), dq(3, 6, 0:12), qq(6, 6, 0:12)

contains

   subroutine collect_imagfreq(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("tensors vs pyscf at zero and the 12 nodes", test_anchor), &
                  new_unittest("default origin", test_origin), &
                  new_unittest("symmetry and trace", test_symmetry), &
                  new_unittest("high-frequency limit", test_high), &
                  new_unittest("host algebra and explicit frequencies", test_routes), &
                  new_unittest("fit chunks", test_chunks), &
                  new_unittest("iterative against dense", test_iterative), &
                  new_unittest("iterative with restarts", test_restarts), &
                  new_unittest("iterative over fit chunks", test_iterative_chunks), &
                  new_unittest("iterative with the SCF's engine", test_iterative_lent), &
                  new_unittest("iterative through the small fit", test_small_fit), &
                  new_unittest("iterative failures and memory", test_iterative_limits), &
                  new_unittest("refusals and memory limit", test_refusals) &
                  ]
   end subroutine collect_imagfreq

   subroutine collect_unstable(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("an unstable reference is an error", test_unstable)]
   end subroutine collect_unstable

   function imagfreq_setup(unstable) result(skip)
      !! The basis, the SCF, the reference file and the solve every test reads. True: this build lacks the
      !! auxiliary basis's angular momentum.
      logical, intent(in) :: unstable
      logical :: skip
      type(error_t) :: err
      type(trc_imagfreq_options_t) :: opts
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)
      integer :: natm, dev, u

      skip = .false.
      dev = trc_bind_device(0)
      sopts%df = trim(aux_arg) /= "none"
      call read_xyz(trim(xyz_arg), natm, zint, at_r)
      if (sopts%df) then
         call trc_basis_from_json(trim(aux_arg), natm, zint, at_r, aux, err, force_cart=.true.)
         call stop_on(err)
         skip = maxval(aux%sh_l) > DF_LMAX_AUX
         if (skip) return
         call aux%to_device()
      end if
      call trc_basis_from_json(trim(basis_arg), natm, zint, at_r, bas, err, force_cart=.true.)
      call stop_on(err)
      call bas%to_device()
      call la%init(bas%nao)
      nocc = sum(zint)/2
      sopts%conv_energy = 1.0e-12_dp
      sopts%conv_density = 1.0e-10_dp
      sopts%conv_diis = 1.0e-10_dp
      sopts%max_iteration = 200
      if (sopts%df) then
         call pl%build(bas, 1.0e-12_dp)
         call pl%to_device()
         call dfjk%setup(bas, aux, pl, la, err, nocc_hint=nocc)
         call stop_on(err)
         call trc_scf_run(bas, nocc, nocc, sopts, scf, la=la, scf_dfjk=dfjk)
      else
         call trc_scf_run(bas, nocc, nocc, sopts, scf, la=la)
      end if
      if (.not. scf%converged) then
         call global_logger%error("check_imagfreq: the SCF did not converge")
         error stop 1
      end if
      if (unstable) return

      call ref_require(trim(ref_arg), u)
      call ref_read_real(u, "E_SCF", e_ref)
      call ref_read_vector(u, "ORIGIN", 3, origin)
      call ref_read_vector(u, "FREQ", 12, freq)
      call ref_read_vector(u, "WEIGHT", 12, weight)
      call ref_read_matrix3(u, "DD", 3, 3, 13, dd)
      call ref_read_matrix3(u, "DQ", 3, 6, 13, dq)
      call ref_read_matrix3(u, "QQ", 6, 6, 13, qq)
      call ref_read_matrix(u, "DD_LIMIT", 3, 3, dd_limit)
      call ref_close(u)
      opts%origin = origin
      opts%verbose = .true.
      call solve(opts, base)
      call stop_on(base%err)
   end function imagfreq_setup

   subroutine imagfreq_teardown()
      if (sopts%df) then
         call dfjk%release()
         call pl%release()
         call aux%release()
      end if
      call la%release()
      call bas%release()
   end subroutine imagfreq_teardown

   subroutine stop_on(err)
      type(error_t), intent(in) :: err
      if (.not. err%has_error()) return
      call global_logger%error("check_imagfreq: "//err%get_message())
      error stop 1
   end subroutine stop_on

   subroutine solve(opts, res)
      !! The solve with the fit when the reference has one.
      type(trc_imagfreq_options_t), intent(in) :: opts
      type(trc_imagfreq_result_t), intent(out) :: res
      if (sopts%df) then
         call trc_imagfreq_solve(bas, la, scf, nocc, sopts, opts, res, dfjk)
      else
         call trc_imagfreq_solve(bas, la, scf, nocc, sopts, opts, res)
      end if
   end subroutine solve

   subroutine test_anchor(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: d(3), worst(3), iso(12), iso_ref(12)
      integer :: f
      call check(error, abs(scf%energy - e_ref) < 1.0e-8_dp, "E_SCF vs pyscf "//to_string(scf%energy - e_ref, "es10.2"))
      if (allocated(error)) return
      call check(error, maxval(abs(base%freq(1:)/freq - 1.0_dp)) < 1.0e-12_dp, "nodes vs numpy")
      if (allocated(error)) return
      call check(error, maxval(abs(base%weight(1:)/weight - 1.0_dp)) < 1.0e-12_dp, "weights vs numpy")
      if (allocated(error)) return
      call check(error, base%ndrive == 8 .and. size(base%s) == size(base%h)*13, "shape of the amplitudes")
      if (allocated(error)) return
      worst = 0.0_dp
      do f = 0, 12
         d(1) = maxval(abs(base%dd(:, :, f) - dd(:, :, f)))/maxval(abs(dd(:, :, f)))
         d(2) = maxval(abs(base%dq(:, :, f) - dq(:, :, f)))/maxval(abs(dq(:, :, f)))
         d(3) = maxval(abs(base%qq(:, :, f) - qq(:, :, f)))/maxval(abs(qq(:, :, f)))
         worst = max(worst, d)
         if (f > 0) iso(f) = (base%dd(1, 1, f) + base%dd(2, 2, f) + base%dd(3, 3, f))/3.0_dp
         if (f > 0) iso_ref(f) = (dd(1, 1, f) + dd(2, 2, f) + dd(3, 3, f))/3.0_dp
      end do
      call global_logger%info("imagfreq "//trim(ref_arg)//": largest relative difference dd "//to_string(worst(1), "es9.2") &
                              //", dq "//to_string(worst(2), "es9.2")//", qq "//to_string(worst(3), "es9.2")// &
                              "; C6 "//to_string(3.0_dp/PI*sum(base%weight(1:)*iso**2), "f14.8")//" vs "// &
                              to_string(3.0_dp/PI*sum(weight*iso_ref**2), "f14.8"))
      do f = 1, 3
         call check(error, worst(f) < TOL_TENSOR, "block "//to_string(f)//" of dd, dq, qq vs pyscf: "// &
                    to_string(worst(f), "es10.2"))
         if (allocated(error)) return
      end do
   end subroutine test_anchor

   subroutine test_origin(error)
      !! The default origin is the centre of mass: terco's and pyscf's tables of average masses differ in the
      !! last published digits, which moves it by less than 1e-4 bohr. The dipole block must not notice.
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res
      allocate (opts%freq(0))
      call solve(opts, res)
      call check(error, res%converged, res%err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(res%origin - origin)) < 1.0e-4_dp, "default origin vs pyscf's centre of mass: "// &
                 to_string(maxval(abs(res%origin - origin)), "es10.2"))
      if (allocated(error)) return
      call check(error, ubound(res%dd, 3) == 0 .and. maxval(abs(res%dd(:, :, 0) - base%dd(:, :, 0))) < 1.0e-9_dp, &
                 "a static-only solve gives the static dipole polarizability")
   end subroutine test_origin

   subroutine test_symmetry(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: a_dd, a_qq, tr, worst
      integer :: f
      worst = 0.0_dp
      do f = 0, 12
         a_dd = maxval(abs(base%dd(:, :, f) - transpose(base%dd(:, :, f))))/maxval(abs(base%dd(:, :, f)))
         a_qq = maxval(abs(base%qq(:, :, f) - transpose(base%qq(:, :, f))))/maxval(abs(base%qq(:, :, f)))
         tr = maxval(abs(sum(base%qq(1:3, :, f), dim=1)))/maxval(abs(base%qq(:, :, f)))
         worst = max(worst, a_dd, a_qq, tr)
         call check(error, max(a_dd, a_qq, tr) < TOL_SYMMETRY, "slot "//to_string(f)//": dd "//to_string(a_dd, "es9.2")// &
                    ", qq "//to_string(a_qq, "es9.2")//", trace "//to_string(tr, "es9.2"))
         if (allocated(error)) return
      end do
      call global_logger%info("imagfreq symmetry and trace: largest relative violation "//to_string(worst, "es9.2"))
   end subroutine test_symmetry

   subroutine test_high(error)
      !! v^2 dd(v) = limit + O(1/v^2): close at v = 2000, and the error falls by four when v doubles.
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res
      real(dp) :: d(2)
      integer :: k
      opts%freq = [1000.0_dp, 2000.0_dp]
      opts%quadrupole = .false.
      call solve(opts, res)
      call check(error, res%converged, res%err%get_message())
      if (allocated(error)) return
      call check(error, res%ndrive == 3 .and. maxval(abs(res%qq)) <= 0.0_dp, "dipoles only")
      if (allocated(error)) return
      do k = 1, 2
         d(k) = maxval(abs(opts%freq(k)**2*res%dd(:, :, k) - dd_limit))/maxval(abs(dd_limit))
      end do
      call global_logger%info("imagfreq high frequency: relative distance to the limit "//to_string(d(1), "es9.2")// &
                              " at v = 1000, "//to_string(d(2), "es9.2")//" at 2000")
      call check(error, d(2) < 1.0e-3_dp, "v^2 dd vs 4 h (A-B) h: "//to_string(d(2), "es10.2"))
      if (allocated(error)) return
      call check(error, abs(d(1)/d(2) - 4.0_dp) < 0.1_dp, "second order in 1/v: ratio "//to_string(d(1)/d(2), "f8.4"))
   end subroutine test_high

   subroutine compare_base(error, res, what)
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_result_t), intent(in) :: res
      character(len=*), intent(in) :: what
      real(dp) :: d
      call check(error, res%converged, what//": "//res%err%get_message())
      if (allocated(error)) return
      d = maxval(abs(res%s - base%s))/maxval(abs(base%s))
      call global_logger%info("imagfreq "//what//": amplitudes differ by "//to_string(d, "es9.2"))
      call check(error, d < TOL_ROUTE, what//": amplitudes differ by "//to_string(d, "es10.2"))
   end subroutine compare_base

   subroutine test_routes(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res
      opts%origin = origin
      opts%freq = base%freq(1:)
      opts%host_max_pairs = huge(1)
      call solve(opts, res)
      call compare_base(error, res, "host algebra, caller's frequencies")
      if (allocated(error)) return
      call check(error, maxval(abs(res%weight)) <= 0.0_dp, "no weights for the caller's frequencies")
   end subroutine test_routes

   subroutine test_chunks(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res
      integer, parameter :: QBLK = 32
      integer, parameter :: RESIDENT(3) = [-1, 0, 3*QBLK]
      integer :: k
      if (.not. sopts%df) return
      call check(error, mod(aux%nao, QBLK) /= 0 .and. aux%nao > 3*QBLK, "the last chunk must be partial")
      if (allocated(error)) return
      opts%origin = origin
      do k = 1, size(RESIDENT)
         call tddft_df_set_blocks(QBLK, RESIDENT(k))
         call solve(opts, res)
         call tddft_df_set_blocks(0, -1)
         call compare_base(error, res, "chunks of 32, resident "//to_string(RESIDENT(k)))
         if (allocated(error)) return
      end do
   end subroutine test_chunks

   subroutine compare_amplitudes(error, res, dense, tol, what)
      !! The amplitudes at each frequency relative to the largest there: they span four orders of magnitude over the
      !! nodes, so one norm for all would not see the highest.
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_result_t), intent(in) :: res, dense
      real(dp), intent(in) :: tol
      character(len=*), intent(in) :: what
      real(dp) :: d
      integer :: f
      call check(error, res%converged .and. res%solver == TRC_IMAGFREQ_USE_ITERATIVE, what//": "//res%err%get_message())
      if (allocated(error)) return
      d = 0.0_dp
      do f = 0, ubound(dense%freq, 1)
         d = max(d, maxval(abs(res%s(:, :, :, f) - dense%s(:, :, :, f)))/maxval(abs(dense%s(:, :, :, f))))
      end do
      call global_logger%info("imagfreq "//what//": amplitudes differ by "//to_string(d, "es9.2")//", residual "// &
                              to_string(res%residual, "es9.2")//", "//to_string(res%applications)//" applications in "// &
                              to_string(res%iterations)//" iterations, "//to_string(res%restarts)//" restarts")
      call check(error, d < tol, what//": amplitudes differ by "//to_string(d, "es10.2"))
   end subroutine compare_amplitudes

   subroutine test_iterative(error)
      !! The default tolerance and one a thousand times tighter: the amplitudes follow it, the tensors its square.
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res
      real(dp) :: d
      integer :: f
      opts%origin = origin
      opts%solver = TRC_IMAGFREQ_USE_ITERATIVE
      call solve(opts, res)
      call compare_amplitudes(error, res, base, TOL_ITER, "iterative")
      if (allocated(error)) return
      call check(error, res%residual <= opts%tolerance .and. &
                 max(res%applications, res%applications_minus) <= size(base%h, 1)*size(base%h, 2) .and. &
                 min(res%applications, res%applications_minus) > 0, "residual and applications")
      if (allocated(error)) return
      d = 0.0_dp
      do f = 0, 12
         d = max(d, maxval(abs(res%dd(:, :, f) - base%dd(:, :, f)))/maxval(abs(base%dd(:, :, f))), &
                 maxval(abs(res%qq(:, :, f) - base%qq(:, :, f)))/maxval(abs(base%qq(:, :, f))))
      end do
      call global_logger%info("imagfreq iterative: tensors differ by "//to_string(d, "es9.2"))
      call check(error, d < TOL_ITER_TENSOR, "iterative tensors: "//to_string(d, "es10.2"))
      if (allocated(error)) return
      opts%tolerance = 1.0e-10_dp
      call solve(opts, res)
      call compare_amplitudes(error, res, base, 1.0e-3_dp*TOL_ITER, "iterative, tolerance 1e-10")
   end subroutine test_iterative

   subroutine test_restarts(error)
      !! Three drives and three frequencies, one of them zero, in the smallest space, 3 x 3 (1 + 2 x 3) vectors: it
      !! fills up long before the tolerance is met.
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res, dense
      opts%origin = origin
      opts%quadrupole = .false.
      opts%freq = [0.2_dp, 0.0_dp, 1.5_dp]
      call solve(opts, dense)
      call check(error, dense%converged .and. dense%solver == TRC_IMAGFREQ_USE_DENSE, "the dense solve")
      if (allocated(error)) return
      opts%solver = TRC_IMAGFREQ_USE_ITERATIVE
      opts%max_space = 1
      call solve(opts, res)
      call compare_amplitudes(error, res, dense, TOL_ITER, "iterative in 63 vectors")
      if (allocated(error)) return
      call check(error, res%restarts > 0, "the space must have filled up")
   end subroutine test_restarts

   subroutine test_iterative_chunks(error)
      !! Fitted blocks that are rebuilt in every pass
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res
      if (.not. sopts%df) return
      opts%origin = origin
      opts%solver = TRC_IMAGFREQ_USE_ITERATIVE
      call tddft_df_set_blocks(32, 0)
      call solve(opts, res)
      call tddft_df_set_blocks(0, -1)
      call compare_amplitudes(error, res, base, TOL_ITER, "iterative, no resident blocks")
   end subroutine test_iterative_chunks

   subroutine test_iterative_lent(error)
      !! The engine an SCF kept: the iterative solver screens with a looser threshold of its own and must put the
      !! SCF's back, or the next user of the engine would screen with the wrong one.
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res
      type(trc_scf_result_t) :: own
      type(trc_pair_eri_cache_t) :: cache
      real(dp) :: before, after
      if (sopts%df) return
      call trc_scf_run(bas, nocc, nocc, sopts, own, la=la, pair_eri_cache=cache)
      before = cache%eri%thresh
      opts%origin = origin
      opts%solver = TRC_IMAGFREQ_USE_ITERATIVE
      call trc_imagfreq_solve(bas, la, scf, nocc, sopts, opts, res, pair_eri_cache=cache)
      after = cache%eri%thresh
      call cache%release()
      call check(error, res%engine_reused, "the SCF's engine is used")
      if (allocated(error)) return
      call check(error, before == sopts%eri_thresh .and. after == before, "the engine's threshold is put back")
      if (allocated(error)) return
      call compare_amplitudes(error, res, base, TOL_ITER, "iterative, the SCF's engine")
   end subroutine test_iterative_lent

   subroutine test_small_fit(error)
      !! One s and one p function per atom stand in for the integrals, wrong by several percent: only the corrections
      !! make the answer the dense solver's. With the SCF's engine, whose threshold must come back; static only; and out
      !! of rounds, where the plain solver takes over and reports.
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res, dense
      type(trc_scf_result_t) :: own
      type(trc_pair_eri_cache_t) :: cache
      real(dp) :: after
      if (sopts%df) return
      opts%origin = origin
      opts%solver = TRC_IMAGFREQ_USE_ITERATIVE
      opts%small_fit = TRC_SMALL_FIT_ON
      call solve(opts, res)
      call compare_amplitudes(error, res, base, TOL_ITER, "small fit")
      if (allocated(error)) return
      call check(error, res%fit_rounds > 0 .and. res%residual <= opts%tolerance .and. &
                 min(res%applications, res%applications_minus) > 0, "the small fit was used and corrected")
      if (allocated(error)) return
      opts%tolerance = 1.0e-10_dp
      call solve(opts, res)
      call compare_amplitudes(error, res, base, 1.0e-3_dp*TOL_ITER, "small fit, tolerance 1e-10")
      if (allocated(error)) return
      call check(error, res%fit_rounds > 0, "the small fit was used at tolerance 1e-10")
      if (allocated(error)) return

      opts%tolerance = 1.0e-7_dp
      call trc_scf_run(bas, nocc, nocc, sopts, own, la=la, pair_eri_cache=cache)
      call trc_imagfreq_solve(bas, la, scf, nocc, sopts, opts, res, pair_eri_cache=cache)
      after = cache%eri%thresh
      call cache%release()
      call check(error, res%engine_reused .and. res%fit_rounds > 0 .and. after == sopts%eri_thresh, &
                 "the SCF's engine is used and its threshold put back")
      if (allocated(error)) return
      call compare_amplitudes(error, res, base, TOL_ITER, "small fit, the SCF's engine")
      if (allocated(error)) return

      allocate (opts%freq(0))
      opts%solver = TRC_IMAGFREQ_USE_DENSE
      call solve(opts, dense)
      opts%solver = TRC_IMAGFREQ_USE_ITERATIVE
      call solve(opts, res)
      call compare_amplitudes(error, res, dense, TOL_ITER, "small fit, static only")
      if (allocated(error)) return
      call check(error, res%fit_rounds > 0 .and. res%applications_minus == 0, "static: A-B is not needed")
      if (allocated(error)) return

      opts%max_iteration = 2
      call solve(opts, res)
      call expect_refusal(error, res, "the iterative response did not converge in 2 iterations")
   end subroutine test_small_fit

   subroutine test_iterative_limits(error)
      !! What the iterative solver must not return as an answer, and the memory it starts at
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res
      opts%origin = origin
      opts%quadrupole = .false.
      opts%freq = [0.3_dp]
      opts%solver = TRC_IMAGFREQ_USE_ITERATIVE
      opts%max_iteration = 2
      call solve(opts, res)
      call expect_refusal(error, res, "did not converge in 2 iterations")
      if (allocated(error)) return
      opts%max_iteration = 60
      opts%tolerance = 1.0e-25_dp
      call solve(opts, res)
      call expect_refusal(error, res, "stalled")
      if (allocated(error)) return
      opts%tolerance = 0.0_dp
      call solve(opts, res)
      call expect_refusal(error, res, "tolerance must be")
      if (allocated(error)) return
      opts%tolerance = 1.0e-7_dp
      opts%memory_limit = trc_imagfreq_iterative_bytes(nocc, bas%nao - nocc, opts) - 1
      call solve(opts, res)
      call expect_refusal(error, res, "needs at least")
      if (allocated(error)) return
      opts%memory_limit = opts%memory_limit + 1
      call solve(opts, res)
      call check(error, res%converged .and. res%solver == TRC_IMAGFREQ_USE_ITERATIVE, "a solve of exactly the limit runs: "// &
                 res%err%get_message())
   end subroutine test_iterative_limits

   subroutine expect_refusal(error, res, words)
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_result_t), intent(in) :: res
      character(len=*), intent(in) :: words
      call check(error, index(res%err%get_message(), words) > 0, "expected '"//words//"', got '"//res%err%get_message()//"'")
      if (allocated(error)) return
      call check(error, .not. (res%converged .or. allocated(res%s) .or. allocated(res%dd)), "a refusal carries no result")
   end subroutine expect_refusal

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_options_t) :: opts
      type(trc_imagfreq_result_t) :: res
      type(trc_scf_options_t) :: s
      type(trc_scf_result_t) :: r
      type(trc_basis_t) :: b
      integer(int64) :: need
      allocate (opts%freq(0))
      s = sopts
      s%functional = "pbe"
      call trc_imagfreq_solve(bas, la, scf, nocc, s, opts, res)
      call expect_refusal(error, res, "Kohn-Sham")
      if (allocated(error)) return
      s = sopts
      s%pcm_model = "iefpcm"
      call trc_imagfreq_solve(bas, la, scf, nocc, s, opts, res)
      call expect_refusal(error, res, "continuum solvent")
      if (allocated(error)) return
      r = scf
      r%nspin = 2
      call trc_imagfreq_solve(bas, la, r, nocc, sopts, opts, res)
      call expect_refusal(error, res, "restricted closed-shell")
      if (allocated(error)) return
      r = scf
      r%converged = .false.
      call trc_imagfreq_solve(bas, la, r, nocc, sopts, opts, res)
      call expect_refusal(error, res, "did not converge")
      if (allocated(error)) return
      r = scf
      r%n_lindep = 1
      call trc_imagfreq_solve(bas, la, r, nocc, sopts, opts, res)
      call expect_refusal(error, res, "linear dependence")
      if (allocated(error)) return
      r = scf
      r%eps(nocc + 1, 1) = r%eps(nocc, 1)
      call trc_imagfreq_solve(bas, la, r, nocc, sopts, opts, res)
      call expect_refusal(error, res, "no positive gap")
      if (allocated(error)) return
      b = bas
      b%spherical = .true.
      call trc_imagfreq_solve(b, la, scf, nocc, sopts, opts, res)
      call expect_refusal(error, res, "Cartesian")
      if (allocated(error)) return
      b = bas
      b%at_z(1) = b%at_z(1) - 2.0_dp
      call trc_imagfreq_solve(b, la, scf, nocc, sopts, opts, res)
      call expect_refusal(error, res, "effective core")
      if (allocated(error)) return
      b = bas
      b%sh_l(1) = 4
      call trc_imagfreq_solve(b, la, scf, nocc, sopts, opts, res)
      call expect_refusal(error, res, "stop at f")
      if (allocated(error)) return
      s = sopts
      s%df = .true.
      call trc_imagfreq_solve(bas, la, scf, nocc, s, opts, res)
      call expect_refusal(error, res, "needs the fit")
      if (allocated(error)) return
      s%df = .false.
      call trc_imagfreq_solve(bas, la, scf, nocc, s, opts, res, dfjk)
      call expect_refusal(error, res, "not density-fitted")
      if (allocated(error)) return
      opts%solver = 7
      call solve(opts, res)
      call expect_refusal(error, res, "unknown solver")
      if (allocated(error)) return
      opts%solver = 0
      opts%freq = [0.1_dp, -0.1_dp]
      call solve(opts, res)
      call expect_refusal(error, res, "not negative")
      if (allocated(error)) return
      opts%freq = [0.1_dp]
      need = trc_imagfreq_memory_bytes(nocc, bas%nao - nocc, 8)
      opts%memory_limit = need - 1
      opts%solver = TRC_IMAGFREQ_USE_DENSE
      call solve(opts, res)
      call expect_refusal(error, res, "against a limit of")
      if (allocated(error)) return
      opts%solver = 0
      call solve(opts, res)
      call check(error, res%converged .and. res%solver == TRC_IMAGFREQ_USE_ITERATIVE, "a byte short of dense is iterative: "// &
                 res%err%get_message())
      if (allocated(error)) return
      opts%memory_limit = need
      call solve(opts, res)
      call check(error, res%converged .and. res%solver == TRC_IMAGFREQ_USE_DENSE, "a solve of exactly the limit is dense: "// &
                 res%err%get_message())
   end subroutine test_refusals

   subroutine test_unstable(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_imagfreq_result_t) :: res
      type(trc_imagfreq_options_t) :: opts
      call solve(opts, res)
      call global_logger%info("imagfreq unstable reference: "//res%err%get_message())
      call expect_refusal(error, res, "A-B is not positive definite")
      if (allocated(error)) return
      opts%solver = TRC_IMAGFREQ_USE_ITERATIVE
      call solve(opts, res)
      call global_logger%info("imagfreq unstable reference, iterative: "//res%err%get_message())
      call expect_refusal(error, res, "A-B is not positive definite")
      if (allocated(error)) return
      ! The fit may or may not see the instability; the plain solver's word is what comes back.
      opts%small_fit = TRC_SMALL_FIT_ON
      call solve(opts, res)
      call expect_refusal(error, res, "A-B is not positive definite")
   end subroutine test_unstable

end module check_imagfreq_suite

program check_imagfreq
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use pic_logger, only: global_logger
   use check_imagfreq_suite, only: collect_imagfreq, collect_unstable, imagfreq_setup, imagfreq_teardown, &
                                   xyz_arg, basis_arg, aux_arg, ref_arg
   implicit none
   character(len=16) :: mode
   integer :: stat

   mode = "anchors"
   if (command_argument_count() < 4) then
      call global_logger%error("usage: check_imagfreq xyz basis.json aux.json|none reference.ref [anchors|unstable]")
      error stop 1
   end if
   call get_command_argument(1, xyz_arg)
   call get_command_argument(2, basis_arg)
   call get_command_argument(3, aux_arg)
   call get_command_argument(4, ref_arg)
   if (command_argument_count() >= 5) call get_command_argument(5, mode)
   if (imagfreq_setup(trim(mode) == "unstable")) then
      call global_logger%info("SKIP check_imagfreq: the auxiliary basis needs more angular momentum than DF_LMAX_AUX")
      stop 0
   end if
   stat = 0
   if (trim(mode) == "unstable") then
      call run_testsuite(collect_unstable, error_unit, stat, parallel=.false.)
   else
      call run_testsuite(collect_imagfreq, error_unit, stat, parallel=.false.)
   end if
   call imagfreq_teardown()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_imagfreq
