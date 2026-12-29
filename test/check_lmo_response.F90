module check_lmo_response_suite
   !!
   !! Localised orbitals (trc_localize_boys) and the static and imaginary-frequency polarizabilities distributed over
   !! them (trc_lmo_response_run), one (molecule, basis, exact or fitted) per process:
   !!  1. metalquicha's MAKEFP potential of the same molecule (test/pyscf_refs/generate.py, `lmo_response_*`), orbitals
   !!     matched by centroid: centroids, Fock matrix, static and dynamic dipole blocks at every frequency,
   !!     dipole-quadrupole and quadrupole-quadrupole at three of them;
   !!  2. the shares of the orbitals and the cores add up to the molecule's tensors of trc_imagfreq;
   !!  3. the orbitals: orthonormal, their centroids those of the AO coefficients, F the canonical energies rotated;
   !!  4. the host route, batches of frequencies down to one, and the memory limit at the exact byte;
   !!  5. the molecule turned and moved: the same orbitals in the same order, tensors turned with it;
   !!  6. a sweep limit is an error, and the refusals;
   !!  7. the drives about another origin give the same tensors at the centroids.
   !! `none` in place of the reference leaves out 1. `symmetric` leaves out 1 and 5: benzene has equivalent Kekule
   !! solutions, so its single orbitals are not defined.
   !!
   !! Arguments: xyz basis.json aux.json|none reference.ref|none|symmetric. Run from test/.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_df_kernels, only: DF_LMAX_AUX
   use trc_error, only: error_t
   use trc_imagfreq, only: trc_imagfreq_options_t, trc_imagfreq_result_t, trc_imagfreq_solve
   use trc_integrals, only: trc_1e
   use trc_linalg, only: trc_linalg_t
   use trc_lmo_response, only: trc_lmo_response_options_t, trc_lmo_response_t, trc_lmo_response_run, &
                               trc_lmo_response_memory_bytes
   use trc_localize, only: trc_localize_options_t, trc_lmo_t, trc_localize_boys
   use trc_moments, only: trc_moments_build, N_SECOND_MOMENTS
   use trc_scf_df, only: df_jk_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_test_basis, only: read_xyz
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_vector, ref_read_matrix, ref_read_matrix3
   implicit none
   private
   public :: collect_lmo_response, lmo_response_setup, lmo_response_teardown
   public :: xyz_arg, basis_arg, aux_arg, ref_arg

   character(len=256) :: xyz_arg = "", basis_arg = "", aux_arg = "none", ref_arg = "none"

   real(dp), parameter :: TOL_POINT = 1.0e-8_dp
   !! Centroids (bohr) and Fock matrix (hartree) against metalquicha: 1.1e-9 and 5.9e-10 measured. The file has ten
   !! decimals, the rest is the two SCFs' convergence, first order in the orbitals.
   real(dp), parameter :: TOL_TENSOR = 2.0e-7_dp
   !! Absolute, atomic units, for tensors of up to 7.7: 1.7e-8 measured, metalquicha's response tolerance included.
   real(dp), parameter :: TOL_SUM = 1.0e-12_dp
   !! Relative: 3.9e-15 measured on the host.
   real(dp), parameter :: TOL_ROUTE = 1.0e-12_dp
   !! Relative: the same sums in another order. On the host they are identical; a GPU adds them up differently.
   real(dp), parameter :: TOL_TURNED = 4.0e-7_dp
   !! Two SCFs: 3.8e-8 measured, in formamide, whose lone pairs turn easily about their axis.

   type :: reference_t
      !! One molecule with everything computed on it
      type(trc_basis_t) :: bas
      type(trc_scf_result_t) :: scf
      type(trc_imagfreq_result_t) :: response
      type(trc_lmo_t) :: lmo
      type(trc_lmo_response_t) :: res
   end type reference_t

   type(reference_t), save :: base
   type(trc_linalg_t), save :: la
   integer, allocatable, save :: zint(:)
   real(dp), allocatable, save :: at_r(:, :)
   integer, save :: nocc = 0

contains

   subroutine collect_lmo_response(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      integer :: n
      n = 7
      if (trim(ref_arg) == "none") n = 6
      if (trim(ref_arg) == "symmetric") n = 4
      ! One by one: nvfortran 26.9 crashes on `testsuite = [testsuite, new_unittest(...)]`.
      allocate (testsuite(n))
      testsuite(1) = new_unittest("orbitals and cores add up to the molecule", test_sums)
      testsuite(2) = new_unittest("orthonormal orbitals, centroids, Fock matrix", test_orbitals)
      testsuite(3) = new_unittest("host route, batches and memory limit", test_routes)
      testsuite(4) = new_unittest("refusals and the sweep limit", test_refusals)
      if (n >= 5) testsuite(5) = new_unittest("molecule turned and moved", test_turned)
      if (n >= 6) testsuite(6) = new_unittest("drives about another origin", test_origin)
      if (n >= 7) testsuite(7) = new_unittest("vs metalquicha's potential", test_anchor)
   end subroutine collect_lmo_response

   function lmo_response_setup() result(skip)
      !! The molecule and its potential. True: this build lacks the auxiliary basis's angular momentum.
      logical :: skip
      type(trc_basis_t) :: aux
      type(error_t) :: err
      integer :: natm, dev
      dev = trc_bind_device(0)
      call read_xyz(trim(xyz_arg), natm, zint, at_r)
      nocc = sum(zint)/2
      skip = .false.
      if (trim(aux_arg) /= "none") then
         call trc_basis_from_json(trim(aux_arg), natm, zint, at_r, aux, err, force_cart=.true.)
         call stop_on(err)
         skip = maxval(aux%sh_l) > DF_LMAX_AUX
      end if
      if (skip) return
      call trc_basis_from_json(trim(basis_arg), natm, zint, at_r, base%bas, err, force_cart=.true.)
      call stop_on(err)
      call la%init(base%bas%nao)
      call compute(at_r, .true., base)
   end function lmo_response_setup

   subroutine lmo_response_teardown()
      call base%bas%release()
      call la%release()
   end subroutine lmo_response_teardown

   subroutine stop_on(err)
      type(error_t), intent(in) :: err
      if (.not. err%has_error()) return
      call global_logger%error("check_lmo_response: "//err%get_message())
      error stop 1
   end subroutine stop_on

   subroutine compute(r, verbose, it, origin)
      !! SCF, response, localisation and distribution for the nuclei at `r`; `it%bas` stays on the device.
      !! `origin`: that of the drives, in place of the centre of mass
      real(dp), intent(in) :: r(:, :)
      logical, intent(in) :: verbose
      type(reference_t), intent(inout) :: it
      real(dp), intent(in), optional :: origin(3)
      type(trc_basis_t) :: aux
      type(trc_pairlist_t) :: pl
      type(df_jk_t) :: dfjk
      type(trc_scf_options_t) :: sopts
      type(trc_imagfreq_options_t) :: iopts
      type(trc_localize_options_t) :: lopts
      type(trc_lmo_response_options_t) :: ropts
      type(error_t) :: err
      sopts%df = trim(aux_arg) /= "none"
      sopts%conv_energy = 1.0e-12_dp
      sopts%conv_density = 1.0e-10_dp
      sopts%conv_diis = 1.0e-10_dp
      sopts%max_iteration = 200
      if (present(origin)) iopts%origin = origin
      call trc_basis_from_json(trim(basis_arg), size(zint), zint, r, it%bas, err, force_cart=.true.)
      call stop_on(err)
      call it%bas%to_device()
      if (sopts%df) then
         call trc_basis_from_json(trim(aux_arg), size(zint), zint, r, aux, err, force_cart=.true.)
         call stop_on(err)
         call aux%to_device()
         call pl%build(it%bas, 1.0e-12_dp)
         call pl%to_device()
         call dfjk%setup(it%bas, aux, pl, la, err, nocc_hint=nocc)
         call stop_on(err)
         call trc_scf_run(it%bas, nocc, nocc, sopts, it%scf, la=la, scf_dfjk=dfjk)
         call trc_imagfreq_solve(it%bas, la, it%scf, nocc, sopts, iopts, it%response, dfjk)
         call dfjk%release()
         call pl%release()
         call aux%release()
      else
         call trc_scf_run(it%bas, nocc, nocc, sopts, it%scf, la=la)
         call trc_imagfreq_solve(it%bas, la, it%scf, nocc, sopts, iopts, it%response)
      end if
      call stop_on(it%response%err)
      lopts%verbose = verbose
      call trc_localize_boys(it%bas, la, it%scf, nocc, lopts, it%lmo)
      call stop_on(it%lmo%err)
      ropts%verbose = verbose
      call trc_lmo_response_run(la, it%lmo, it%response, ropts, it%res)
      call stop_on(it%res%err)
   end subroutine compute

   subroutine test_anchor(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), allocatable :: centroid(:, :), fock(:, :), static(:, :, :), dynamic(:, :, :), dq(:, :, :), qq(:, :, :)
      integer, allocatable :: match(:)
      real(dp) :: slots(3), worst(6), signs
      integer :: u, n, i, j, k, f
      call ref_require(trim(ref_arg), u)
      call ref_read_int(u, "NLMO", n)
      call check(error, n == base%lmo%nlmo, "number of orbitals")
      if (allocated(error)) return
      allocate (centroid(3, n), fock(n, n), static(3, 3, n), dynamic(9, n, 12), dq(27, n, 3), qq(81, n, 3), match(n))
      call ref_read_vector(u, "SLOTS", 3, slots)
      call ref_read_matrix(u, "CENTROID", 3, n, centroid)
      call ref_read_matrix(u, "FOCK", n, n, fock)
      call ref_read_matrix3(u, "STATIC", 3, 3, n, static)
      call ref_read_matrix3(u, "DYNAMIC", 9, n, 12, dynamic)
      call ref_read_matrix3(u, "DIPQUAD", 27, n, 3, dq)
      call ref_read_matrix3(u, "QUADQUAD", 81, n, 3, qq)
      call ref_close(u)

      worst = 0.0_dp
      do i = 1, n
         match(i) = minloc([(norm2(centroid(:, i) - base%lmo%centroid(:, j)), j=1, n)], dim=1)
         worst(1) = max(worst(1), maxval(abs(centroid(:, i) - base%lmo%centroid(:, match(i)))))
      end do
      call check(error, all([(count(match == j) == 1, j=1, n)]), "every orbital has its own match")
      if (allocated(error)) return
      do i = 1, n
         do j = 1, n
            ! The signs of the orbitals are each program's own.
            worst(2) = max(worst(2), abs(abs(fock(i, j)) - abs(base%lmo%fock(match(i), match(j)))))
         end do
         worst(3) = max(worst(3), maxval(abs(static(:, :, i) - base%res%static_pol(:, :, match(i)))))
         do f = 1, 12
            worst(4) = max(worst(4), maxval(abs(dynamic(:, i, f) - &
                                                reshape(base%res%dynamic_pol(:, :, match(i), f), [9]))))
         end do
         do k = 1, 3
            f = nint(slots(k))
            worst(5) = max(worst(5), maxval(abs(dq(:, i, k) - reshape(base%res%dipquad(:, :, :, match(i), f), [27]))))
            worst(6) = max(worst(6), maxval(abs(qq(:, i, k) - reshape(base%res%quadquad(:, :, :, :, match(i), f), [81]))))
         end do
      end do
      ! What the signs cannot change: the product around a triangle of orbitals
      signs = 0.0_dp
      do i = 1, n - 2
         signs = max(signs, abs(fock(i, i + 1)*fock(i + 1, i + 2)*fock(i + 2, i) - &
                                base%lmo%fock(match(i), match(i + 1))*base%lmo%fock(match(i + 1), match(i + 2))* &
                                base%lmo%fock(match(i + 2), match(i))))
      end do
      call global_logger%info("lmo response "//trim(ref_arg)//", largest differences: centroid "// &
                              to_string(worst(1), "es8.1")//", Fock "//to_string(worst(2), "es8.1")//", static "// &
                              to_string(worst(3), "es8.1")//", dd "//to_string(worst(4), "es8.1")//", dq "// &
                              to_string(worst(5), "es8.1")//", qq "//to_string(worst(6), "es8.1")//"; largest values "// &
                              to_string(maxval(abs(static)), "f8.3")//to_string(maxval(abs(dq)), "f8.3")// &
                              to_string(maxval(abs(qq)), "f8.3"))
      call check(error, worst(1) < TOL_POINT, "centroids: "//to_string(worst(1), "es10.2"))
      if (allocated(error)) return
      call check(error, max(worst(2), signs) < TOL_POINT, "Fock matrix: "//to_string(worst(2), "es10.2")// &
                 to_string(signs, "es10.2"))
      if (allocated(error)) return
      do k = 3, 6
         call check(error, worst(k) < TOL_TENSOR, "tensor "//to_string(k - 2)//" of static, dd, dq, qq: "// &
                    to_string(worst(k), "es10.2"))
         if (allocated(error)) return
      end do
   end subroutine test_anchor

   subroutine test_sums(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: QUAD_SLOT(5) = [1, 2, 4, 5, 6]
      !! The solved drives among trc_imagfreq's xx yy zz xy xz yz
      real(dp) :: total(8, 8), d(3), worst(3), core
      integer :: f
      worst = 0.0_dp
      core = 0.0_dp
      do f = 0, ubound(base%res%share, 4)
         total = sum(base%res%share(:, :, :, f), dim=3) + base%res%core(:, :, f)
         core = max(core, maxval(abs(base%res%core(:, :, f)))/maxval(abs(total)))
         d(1) = maxval(abs(total(1:3, 1:3) - base%response%dd(:, :, f)))/maxval(abs(base%response%dd(:, :, f)))
         d(2) = maxval(abs(total(1:3, 4:8) - base%response%dq(:, QUAD_SLOT, f)))/maxval(abs(base%response%dd(:, :, f)))
         d(3) = maxval(abs(total(4:8, 4:8) - base%response%qq(QUAD_SLOT, QUAD_SLOT, f)))/ &
                maxval(abs(base%response%qq(:, :, f)))
         worst = max(worst, d)
      end do
      call global_logger%info("lmo response sums: relative differences dd "//to_string(worst(1), "es8.1")//", dq "// &
                              to_string(worst(2), "es8.1")//", qq "//to_string(worst(3), "es8.1")// &
                              "; the cores' part is at most "//to_string(core, "es8.1")//", static dipole block "// &
                              to_string(maxval(abs(base%res%core(1:3, 1:3, 0))), "es8.1"))
      call check(error, maxval(worst) < TOL_SUM, "sums over orbitals and cores: "//to_string(maxval(worst), "es10.2"))
   end subroutine test_sums

   subroutine test_orbitals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_pairlist_t) :: pl
      real(dp), allocatable :: s(:, :), t(:, :), v(:, :), r(:, :, :), unit(:, :), f(:, :)
      real(dp) :: worst, extent
      integer :: nao, n, i, j, k
      nao = base%bas%nao
      n = base%lmo%nlmo
      allocate (s(nao, nao), t(nao, nao), v(nao, nao), r(nao, nao, N_SECOND_MOMENTS), f(n, n))
      call pl%build(base%bas, 1.0e-14_dp)
      call pl%to_device()
      !$acc enter data create(s, t, v, r)
      call trc_1e(base%bas, pl, s, t, v)
      call trc_moments_build(base%bas, pl, [0.0_dp, 0.0_dp, 0.0_dp], N_SECOND_MOMENTS, r)
      !$acc update self(s, r)
      !$acc exit data delete(s, t, v, r)
      call pl%release()
      associate (c => base%lmo%coefficients, u => base%lmo%u)
         unit = matmul(transpose(c), matmul(s, c))
         worst = 0.0_dp
         extent = 0.0_dp
         do j = 1, n
            extent = extent + dot_product(c(:, j), matmul(sum(r(:, :, 4:6), dim=3), c(:, j))) - sum(base%lmo%centroid(:, j)**2)
            unit(j, j) = unit(j, j) - 1.0_dp
            do k = 1, 3
               worst = max(worst, abs(dot_product(c(:, j), matmul(r(:, :, k), c(:, j))) - base%lmo%centroid(k, j)))
            end do
            do i = 1, n
               f(i, j) = sum(u(:, i)*base%scf%eps(1:nocc, 1)*u(:, j))
            end do
         end do
         call check(error, maxval(abs(unit)) < 1.0e-11_dp, "C^T S C = 1: "//to_string(maxval(abs(unit)), "es10.2"))
         if (allocated(error)) return
         call check(error, worst < 1.0e-11_dp, "centroids from the coefficients: "//to_string(worst, "es10.2"))
         if (allocated(error)) return
         call check(error, abs(extent - base%lmo%spread) < 1.0e-9_dp, "spread from the coefficients: "// &
                    to_string(extent - base%lmo%spread, "es10.2"))
         if (allocated(error)) return
         call check(error, maxval(abs(f - base%lmo%fock)) < 1.0e-12_dp, "Fock matrix from U")
         if (allocated(error)) return
         call check(error, all(maxval(c, dim=1) >= (1.0_dp - 1.0e-5_dp)*maxval(abs(c), dim=1)), "signs")
         if (allocated(error)) return
         call check(error, maxval(abs(u(1:base%lmo%ncore, :))) <= 0.0_dp .and. &
                    base%lmo%ncore == count(zint > 2), "no core in the orbitals")
      end associate
   end subroutine test_orbitals

   subroutine compare_routes(error, res, what)
      type(error_type), allocatable, intent(out) :: error
      type(trc_lmo_response_t), intent(in) :: res
      character(len=*), intent(in) :: what
      real(dp) :: d
      call check(error, .not. res%err%has_error(), what//": "//res%err%get_message())
      if (allocated(error)) return
      d = max(maxval(abs(res%share - base%res%share))/maxval(abs(base%res%share)), &
              maxval(abs(res%quadquad - base%res%quadquad))/maxval(abs(base%res%quadquad)), &
              maxval(abs(res%dipquad - base%res%dipquad))/maxval(abs(base%res%dipquad)))
      call global_logger%info("lmo response "//what//": differs by "//to_string(d, "es8.1"))
      call check(error, d < TOL_ROUTE, what//" differs by "//to_string(d, "es10.2"))
   end subroutine compare_routes

   subroutine test_routes(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_lmo_response_options_t) :: opts
      type(trc_lmo_response_t) :: res
      integer, parameter :: PER_BATCH(3) = [1, 5, 12], BATCHES(3) = [13, 3, 2]
      integer :: k
      opts%host_max_pairs = huge(1)
      call trc_lmo_response_run(la, base%lmo, base%response, opts, res)
      call compare_routes(error, res, "host route")
      if (allocated(error)) return
      opts%host_max_pairs = 0
      do k = 1, 3
         opts%memory_limit = need(PER_BATCH(k))
         call trc_lmo_response_run(la, base%lmo, base%response, opts, res)
         call compare_routes(error, res, "batches of "//to_string(PER_BATCH(k)))
         if (allocated(error)) return
         call check(error, res%batches == BATCHES(k), "number of batches "//to_string(res%batches))
         if (allocated(error)) return
      end do
      opts%memory_limit = need(1) - 1_int64
      call trc_lmo_response_run(la, base%lmo, base%response, opts, res)
      call check(error, index(res%err%get_message(), "against a limit of") > 0 .and. .not. allocated(res%share), &
                 "one byte short of one frequency: "//res%err%get_message())
   end subroutine test_routes

   integer(int64) function need(nfreq)
      integer, intent(in) :: nfreq
      need = trc_lmo_response_memory_bytes(nocc, base%response%nvir, base%lmo%nlmo, 8, nfreq)
   end function need

   subroutine test_turned(error)
      !! A rotation R and a translation: centroids move with the molecule, <i|F|i> and the order stay (the energy comes
      !! before the position), every tensor index is turned by R. Where two orbitals tie in energy the position
      !! orders them, so orbitals are matched by centroid and the energies alone are compared in order.
      type(error_type), allocatable, intent(out) :: error
      type(reference_t) :: it
      real(dp), parameter :: SHIFT(3) = [1.5_dp, -2.0_dp, 0.7_dp]
      real(dp) :: turn(3, 3), worst(4), where_to(3)
      real(dp), allocatable :: r(:, :)
      integer :: i, j, k, n, f
      n = base%lmo%nlmo
      turn = rotation(0.4_dp, 1.1_dp, -0.8_dp)
      r = matmul(turn, at_r)
      do i = 1, size(r, 2)
         r(:, i) = r(:, i) + SHIFT
      end do
      call compute(r, .false., it)
      call it%bas%release()
      worst = 0.0_dp
      do i = 1, n
         where_to = matmul(turn, base%lmo%centroid(:, i)) + SHIFT
         j = minloc([(norm2(it%lmo%centroid(:, k) - where_to), k=1, n)], dim=1)
         worst(1) = max(worst(1), maxval(abs(it%lmo%centroid(:, j) - where_to)))
         worst(2) = max(worst(2), abs(it%lmo%fock(i, i) - base%lmo%fock(i, i)))
         do f = 1, size(base%res%freq), 5
            worst(3) = max(worst(3), maxval(abs(it%res%dipquad(:, :, :, j, f) - &
                                                turned3(turn, base%res%dipquad(:, :, :, i, f)))))
            worst(4) = max(worst(4), maxval(abs(it%res%quadquad(:, :, :, :, j, f) - &
                                                turned4(turn, base%res%quadquad(:, :, :, :, i, f)))))
         end do
      end do
      call global_logger%info("lmo response turned: centroid "//to_string(worst(1), "es8.1")//", <i|F|i> in order "// &
                              to_string(worst(2), "es8.1")//", dq "//to_string(worst(3), "es8.1")//", qq "// &
                              to_string(worst(4), "es8.1")//", spread "// &
                              to_string(it%lmo%spread - base%lmo%spread, "es8.1"))
      call check(error, maxval(worst) < TOL_TURNED, "largest difference after turning: "//to_string(maxval(worst), "es10.2"))
      if (allocated(error)) return
      call check(error, abs(it%lmo%spread - base%lmo%spread) < 1.0e-8_dp, "spread")
   end subroutine test_turned

   subroutine test_origin(error)
      !! An orbital's tensors about its centroid do not depend on where the drives' quadrupoles were taken. One orbital's
      !! polarizabilities are not symmetric, and a shift that forgets it fails here.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: AWAY(3) = [1.2_dp, -0.8_dp, 1.9_dp]
      type(reference_t) :: it
      real(dp) :: worst(2)
      call compute(at_r, .false., it, base%res%origin + AWAY)
      call it%bas%release()
      worst = [maxval(abs(it%res%dipquad - base%res%dipquad)), maxval(abs(it%res%quadquad - base%res%quadquad))]
      call global_logger%info("lmo response, drives about another origin: dq "//to_string(worst(1), "es8.1")//", qq "// &
                              to_string(worst(2), "es8.1"))
      call check(error, maxval(worst) < TOL_TURNED, "largest difference with another origin: "// &
                 to_string(maxval(worst), "es10.2"))
   end subroutine test_origin

   pure function rotation(a, b, c) result(t)
      real(dp), intent(in) :: a, b, c
      real(dp) :: t(3, 3)
      real(dp) :: x(3, 3), y(3, 3), z(3, 3)
      x = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, cos(a), sin(a), 0.0_dp, -sin(a), cos(a)], [3, 3])
      y = reshape([cos(b), 0.0_dp, -sin(b), 0.0_dp, 1.0_dp, 0.0_dp, sin(b), 0.0_dp, cos(b)], [3, 3])
      z = reshape([cos(c), sin(c), 0.0_dp, -sin(c), cos(c), 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      t = matmul(z, matmul(y, x))
   end function rotation

   pure function turned3(t, a) result(o)
      real(dp), intent(in) :: t(3, 3), a(3, 3, 3)
      real(dp) :: o(3, 3, 3)
      integer :: i
      do i = 1, 3
         o(:, :, i) = matmul(t, matmul(t(i, 1)*a(:, :, 1) + t(i, 2)*a(:, :, 2) + t(i, 3)*a(:, :, 3), transpose(t)))
      end do
   end function turned3

   pure function turned4(t, a) result(o)
      real(dp), intent(in) :: t(3, 3), a(3, 3, 3, 3)
      real(dp) :: o(3, 3, 3, 3)
      integer :: i, m
      o = 0.0_dp
      do i = 1, 3
         do m = 1, 3
            o(:, :, :, i) = o(:, :, :, i) + t(i, m)*turned3(t, a(:, :, :, m))
         end do
      end do
   end function turned4

   subroutine expect_refusal(error, lmo, words)
      type(error_type), allocatable, intent(out) :: error
      type(trc_lmo_t), intent(in) :: lmo
      character(len=*), intent(in) :: words
      call check(error, index(lmo%err%get_message(), words) > 0, "expected '"//words//"', got '"//lmo%err%get_message()//"'")
      if (allocated(error)) return
      call check(error, .not. (lmo%converged .or. allocated(lmo%u)), "a refusal carries no result")
   end subroutine expect_refusal

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_scf_result_t) :: s
      type(trc_basis_t) :: b
      type(trc_lmo_t) :: lmo
      type(trc_localize_options_t) :: defaults
      call trc_localize_boys(base%bas, la, base%scf, nocc, trc_localize_options_t(max_sweeps=1), lmo)
      call expect_refusal(error, lmo, "not converged after 1 sweeps")
      if (allocated(error)) return
      call trc_localize_boys(base%bas, la, base%scf, nocc, trc_localize_options_t(ncore=nocc), lmo)
      call expect_refusal(error, lmo, "no valence orbital")
      if (allocated(error)) return
      call trc_localize_boys(base%bas, la, base%scf, base%bas%nao + 1, defaults, lmo)
      call expect_refusal(error, lmo, "do not hold")
      if (allocated(error)) return
      s = base%scf
      s%nspin = 2
      call trc_localize_boys(base%bas, la, s, nocc, defaults, lmo)
      call expect_refusal(error, lmo, "restricted closed-shell")
      if (allocated(error)) return
      s = base%scf
      s%converged = .false.
      call trc_localize_boys(base%bas, la, s, nocc, defaults, lmo)
      call expect_refusal(error, lmo, "did not converge")
      if (allocated(error)) return
      b = base%bas
      b%spherical = .true.
      call trc_localize_boys(b, la, base%scf, nocc, defaults, lmo)
      call expect_refusal(error, lmo, "Cartesian")
      if (allocated(error)) return
      b = base%bas
      b%at_z(1) = b%at_z(1) - 2.0_dp
      call trc_localize_boys(b, la, base%scf, nocc, defaults, lmo)
      call expect_refusal(error, lmo, "effective core")
      if (allocated(error)) return
      b = base%bas
      b%sh_l(1) = 4
      call trc_localize_boys(b, la, base%scf, nocc, defaults, lmo)
      call expect_refusal(error, lmo, "stop at f")
   end subroutine test_refusals

end module check_lmo_response_suite

program check_lmo_response
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use pic_logger, only: global_logger
   use check_lmo_response_suite, only: collect_lmo_response, lmo_response_setup, lmo_response_teardown, &
                                       xyz_arg, basis_arg, aux_arg, ref_arg
   implicit none
   integer :: stat

   if (command_argument_count() /= 4) then
      call global_logger%error("usage: check_lmo_response xyz basis.json aux.json|none reference.ref|none|symmetric")
      error stop 1
   end if
   call get_command_argument(1, xyz_arg)
   call get_command_argument(2, basis_arg)
   call get_command_argument(3, aux_arg)
   call get_command_argument(4, ref_arg)
   if (lmo_response_setup()) then
      call global_logger%info("SKIP check_lmo_response: the auxiliary basis needs more angular momentum than DF_LMAX_AUX")
      stop 0
   end if
   stat = 0
   call run_testsuite(collect_lmo_response, error_unit, stat, parallel=.false.)
   call lmo_response_teardown()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_lmo_response
