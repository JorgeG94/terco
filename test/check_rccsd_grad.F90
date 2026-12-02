module check_rccsd_grad_suite
   !!
   !! The analytic RI-CCSD nuclear gradient (src/post_hf/ccsd/trc_rccsd_grad.F90, trc_rccsd_grad_fitted.F90),
   !! through the library: SCF, trc_rccsd_solve, trc_rccsd_gradient.
   !!
   !!   references    water distorted to C1, STO-3G (Cartesian) and cc-pVDZ (spherical), frozen core 0 and 1: every
   !!                 component against pyscf's DF-RCCSD gradient (test/pyscf_refs/ccsd_grad_water_*.ref, GRAD), no
   !!                 net force and no net torque, the energy rebuilt from the densities against the CCSD's
   !!   variants      the smallest auxiliary block and the active-active rotations switched on give the same gradient
   !!   degenerate    methane (Td: triply degenerate occupied and virtual orbitals), cc-pVDZ, one frozen orbital:
   !!                 against central differences of terco's own energy, and with the active-active rotations on
   !!   two frozen    H2O2 (C1), STO-3G, two frozen core orbitals (nearly degenerate O 1s): central differences
   !!   refusals      by message, no gradient, and the same state differentiates correctly afterwards
   !!
   !! Finite differences are the five-point stencil of check_ccsd_grad_fd (h = 0.01 Bohr) over energies from the C ABI
   !! (ccsd_grad_support, terco_energies). Without an argument each finite-difference case does one coordinate; with
   !! `long` it does every coordinate.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use trc_device_memory, only: device_memory_set_cap, device_memory_cap
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_grad, only: trc_rccsd_grad_t, trc_rccsd_grad_options_t, trc_rccsd_gradient
   use rccsd_test_support, only: run_scf, read_xyz_bohr
   use ccsd_grad_support, only: NCASE, CASE_REF, CASE_BASIS, CASE_NFROZEN, ccsd_grad_ref_t, read_ccsd_grad_ref, &
                                geometry, terco_energies
   implicit none
   private
   public :: collect_check_rccsd_grad, release_fixtures, long_run

   ! TOLERANCES, each about ten times the worst difference measured, which the run prints.
   real(dp), parameter :: TOL_REF = 2.0e-11_dp     !! analytic against pyscf, Eh/Bohr
   real(dp), parameter :: TOL_NET = 2.0e-11_dp     !! net force and net torque
   real(dp), parameter :: TOL_ENERGY = 1.0e-12_dp  !! energy of the densities against the CCSD's
   real(dp), parameter :: TOL_SAME = 1.0e-11_dp    !! another auxiliary block or the active rotations
   real(dp), parameter :: TOL_ASYM = 1.0e-11_dp    !! |X_pq - X_qp| of the active pairs at tight t and Lambda
   real(dp), parameter :: TOL_FD = 2.0e-8_dp       !! analytic against finite differences
   real(dp), parameter :: FD_STEP = 1.0e-2_dp
   real(dp), parameter :: CH4_H = 1.19_dp          !! Bohr, the |x| = |y| = |z| of methane's hydrogens

   type :: fixture_t
      !! One converged RI-CCSD and what it was built from
      logical :: built = .false.
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: scf
      type(trc_rccsd_state_t) :: cc
   end type fixture_t

   logical :: bound = .false.
   logical :: long_run = .false.  !! every coordinate of the finite-difference cases
   type(trc_linalg_t) :: la
   type(fixture_t) :: fix(NCASE)

contains

   subroutine collect_check_rccsd_grad(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("STO-3G, frozen core 0 and 1: the pyscf gradients", test_sto3g), &
                   new_unittest("cc-pVDZ, frozen core 0 and 1: the pyscf gradients", test_ccpvdz), &
                   new_unittest("smallest auxiliary block and the active rotations: the same gradient", test_variants), &
                   new_unittest("methane, degenerate orbitals: finite differences", test_methane), &
                   new_unittest("H2O2, two frozen orbitals: finite differences", test_peroxide), &
                   new_unittest("refusals", test_refusals), &
                   new_unittest("a device memory cap set by the caller survives", test_caller_cap)]
   end subroutine collect_check_rccsd_grad

   subroutine setup()
      integer :: dev

      if (bound) return
      bound = .true.
      dev = trc_bind_device(0)
      call la%init(2)
   end subroutine setup

   subroutine build_fixture(f, basis, nfrozen, zint, at_r, max_iterations)
      !! SCF and RI-CCSD at the tight thresholds of the references
      type(fixture_t), intent(inout) :: f
      character(len=*), intent(in) :: basis
      integer, intent(in) :: nfrozen, zint(:)
      real(dp), intent(in) :: at_r(:, :)
      integer, intent(in), optional :: max_iterations

      type(trc_rccsd_options_t) :: opts
      type(error_t) :: err
      integer :: nocc

      call setup()
      f%built = .true.
      nocc = sum(zint)/2
      call trc_basis_from_json("basis_sets/"//trim(basis)//".json", size(zint), zint, at_r, f%bas, err)
      if (err%has_error()) error stop "check_rccsd_grad: "//err%get_message()
      ! the auxiliary basis follows the orbital basis's convention, as through the C API
      call trc_basis_from_json("basis_sets/cc-pvdz-rifit.json", size(zint), zint, at_r, f%aux, err, &
                               force_cart=.not. f%bas%spherical)
      if (err%has_error()) error stop "check_rccsd_grad: "//err%get_message()
      call f%bas%to_device()
      call f%aux%to_device()
      call f%pl%build(f%bas, 1.0e-12_dp)
      call f%pl%to_device()
      call run_scf(f%bas, nocc, f%scf)
      opts%nocc = nocc
      opts%nfrozen = nfrozen
      opts%conv_energy = 1.0e-13_dp
      opts%conv_amplitude = 1.0e-11_dp
      if (present(max_iterations)) opts%max_iterations = max_iterations
      call trc_rccsd_solve(f%bas, f%aux, f%pl, f%scf%cmo(:, :, 1), f%scf%eps(:, 1), opts, la, f%cc)
   end subroutine build_fixture

   subroutine release_one(f)
      type(fixture_t), intent(inout) :: f

      if (.not. f%built) return
      call f%cc%release()
      call f%pl%release()
      call f%aux%release()
      call f%bas%release()
      f%built = .false.
   end subroutine release_one

   subroutine release_fixtures()
      integer :: n

      do n = 1, NCASE
         call release_one(fix(n))
      end do
      call la%release()
   end subroutine release_fixtures

   subroutine tight(job)
      !! The thresholds the comparisons are made at
      type(trc_rccsd_grad_t), intent(inout) :: job

      job%opts = trc_rccsd_grad_options_t()
      job%opts%lambda%conv_amplitude = 1.0e-11_dp
      job%opts%lambda%conv_norm = 1.0e-10_dp
      job%opts%cphf_residual = 1.0e-11_dp
   end subroutine tight

   subroutine differentiate(f, job)
      type(fixture_t), intent(in) :: f
      type(trc_rccsd_grad_t), intent(inout) :: job

      call trc_rccsd_gradient(f%bas, f%aux, f%pl, f%scf%cmo(:, :, 1), f%scf%eps(:, 1), f%cc, job, la)
   end subroutine differentiate

   subroutine ensure_case(ic, error)
      integer, intent(in) :: ic
      type(error_type), allocatable, intent(out) :: error

      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)
      integer :: natm

      if (.not. fix(ic)%built) then
         call geometry(natm, zint, at_r)
         call build_fixture(fix(ic), CASE_BASIS(ic), CASE_NFROZEN(ic), zint, at_r)
      end if
      call check(error, fix(ic)%cc%result%converged, trim(CASE_REF(ic))//": the CCSD did not converge")
   end subroutine ensure_case

   function net_force_and_torque(at_r, grad) result(worst)
      !! The largest component of sum_A g_A and of sum_A r_A x g_A
      real(dp), intent(in) :: at_r(:, :), grad(:, :)
      real(dp) :: worst(2)

      real(dp) :: torque(3)
      integer :: i

      torque = 0.0_dp
      do i = 1, size(grad, 2)
         torque(1) = torque(1) + at_r(2, i)*grad(3, i) - at_r(3, i)*grad(2, i)
         torque(2) = torque(2) + at_r(3, i)*grad(1, i) - at_r(1, i)*grad(3, i)
         torque(3) = torque(3) + at_r(1, i)*grad(2, i) - at_r(2, i)*grad(1, i)
      end do
      worst(1) = maxval(abs(sum(grad, dim=2)))
      worst(2) = maxval(abs(torque))
   end function net_force_and_torque

   subroutine test_sto3g(error)
      type(error_type), allocatable, intent(out) :: error
      call reference_case(error, 1)
      if (allocated(error)) return
      call reference_case(error, 2)
   end subroutine test_sto3g

   subroutine test_ccpvdz(error)
      type(error_type), allocatable, intent(out) :: error
      call reference_case(error, 3)
      if (allocated(error)) return
      call reference_case(error, 4)
   end subroutine test_ccpvdz

   subroutine reference_case(error, ic)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: ic

      type(ccsd_grad_ref_t) :: ref
      type(trc_rccsd_grad_t) :: job
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)
      real(dp) :: diff, d_e, net(2)
      integer :: natm

      call ensure_case(ic, error)
      if (allocated(error)) return
      call read_ccsd_grad_ref(trim(CASE_REF(ic)), ref)
      call geometry(natm, zint, at_r)
      call tight(job)
      call differentiate(fix(ic), job)
      call check(error, job%res%ok, trim(CASE_REF(ic))//": "//trim(job%res%message))
      if (allocated(error)) return
      diff = maxval(abs(job%grad - transpose(ref%grad(:, :, 1))))
      d_e = abs(job%res%e_from_densities - fix(ic)%cc%result%e_ccsd)
      net = net_force_and_torque(at_r, job%grad)
      print "(a,a,es9.2,a,es9.2,a,2es9.2,a,es9.2)", trim(CASE_REF(ic)), ": max |grad - pyscf| ", diff, &
         "  |E densities - E CCSD| ", d_e, "  net force, torque ", net, "  asym_active ", job%res%asym_active
      ! written so that a NaN fails
      call check(error, diff < TOL_REF, trim(CASE_REF(ic))//": the gradient differs from pyscf's by "// &
                 to_string(diff, "es9.2"))
      if (allocated(error)) return
      call check(error, d_e < TOL_ENERGY, trim(CASE_REF(ic))//": the densities do not give the CCSD energy: "// &
                 to_string(d_e, "es9.2"))
      if (allocated(error)) return
      call check(error, all(net < TOL_NET), trim(CASE_REF(ic))//": net force or torque "//to_string(maxval(net), "es9.2"))
      if (allocated(error)) return
      call check(error, job%res%asym_active < TOL_ASYM, trim(CASE_REF(ic))// &
                 ": X is not symmetric over the active pairs: "//to_string(job%res%asym_active, "es9.2"))
   end subroutine reference_case

   subroutine test_variants(error)
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_grad_t) :: job, other
      integer :: ic
      real(dp) :: d

      do ic = 2, 4, 2  ! STO-3G (Cartesian) and cc-pVDZ (spherical), frozen core 1
         call ensure_case(ic, error)
         if (allocated(error)) return
         call tight(job)
         call differentiate(fix(ic), job)
         call check(error, job%res%ok, trim(job%res%message))
         if (allocated(error)) return

         call tight(other)
         other%opts%aux_block = 1
         call differentiate(fix(ic), other)
         call check(error, other%res%ok, trim(other%res%message))
         if (allocated(error)) return
         d = maxval(abs(other%grad - job%grad))
         print "(a,a,i0,a,i0,a,es9.2)", trim(CASE_REF(ic)), ": auxiliary blocks of ", other%res%aux_block_used, &
            " against ", job%res%aux_block_used, ": max |difference| ", d
         call check(error, other%res%aux_block_used < job%res%aux_block_used, "aux_block = 1 did not chunk")
         if (allocated(error)) return
         call check(error, d < TOL_SAME, "the chunked gradient differs by "//to_string(d, "es9.2"))
         if (allocated(error)) return

         call tight(other)
         other%opts%canonical_rotations = .true.
         call differentiate(fix(ic), other)
         call check(error, other%res%ok, trim(other%res%message))
         if (allocated(error)) return
         d = maxval(abs(other%grad - job%grad))
         print "(a,a,es9.2)", trim(CASE_REF(ic)), ": with the active rotations: max |difference| ", d
         call check(error, d < TOL_SAME, "with the active rotations the gradient differs by "//to_string(d, "es9.2"))
         if (allocated(error)) return
      end do
   end subroutine test_variants

   subroutine fd_gradient(error, label, basis, nfrozen, zint, at_r, grad, coords)
      !! grad(axis, atom) against five-point differences of terco's RI-CCSD total energy at the flattened
      !! coordinates (atom - 1)*3 + axis of `coords`
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label, basis
      integer, intent(in) :: nfrozen, zint(:), coords(:)
      real(dp), intent(in) :: at_r(:, :), grad(:, :)

      real(dp), allocatable :: moved(:, :)
      real(dp) :: e_scf, e_corr, e_t, f(-2:2), fd, diff, worst
      integer :: k, atom, axis, j, rc

      worst = 0.0_dp
      do k = 1, size(coords)
         atom = (coords(k) - 1)/3 + 1
         axis = coords(k) - 3*(atom - 1)
         do j = -2, 2
            if (j == 0) cycle
            moved = at_r
            moved(axis, atom) = moved(axis, atom) + real(j, dp)*FD_STEP
            call terco_energies(basis, nfrozen, zint, moved, e_scf, e_corr, e_t, rc)
            call check(error, rc == 0, label//": the energy failed at a displaced geometry")
            if (allocated(error)) return
            f(j) = e_scf + e_corr
         end do
         fd = (f(-2) - 8.0_dp*f(-1) + 8.0_dp*f(1) - f(2))/(12.0_dp*FD_STEP)
         diff = abs(fd - grad(axis, atom))
         worst = max(worst, diff)
         call check(error, diff < TOL_FD, label//": atom "//to_string(atom)//" axis "//to_string(axis)// &
                    ": finite difference "//to_string(fd, "f14.9")//", analytic "//to_string(grad(axis, atom), "f14.9"))
         if (allocated(error)) return
      end do
      print "(a,a,i0,a,es9.2)", label, ": ", size(coords), " coordinates, worst |finite difference - analytic| ", worst
   end subroutine fd_gradient

   subroutine test_methane(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: Z(5) = [6, 1, 1, 1, 1]
      real(dp), parameter :: R(3, 5) = CH4_H*reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, &
                                                      1.0_dp, -1.0_dp, -1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp, &
                                                      -1.0_dp, -1.0_dp, 1.0_dp], [3, 5])
      type(fixture_t) :: f
      type(trc_rccsd_grad_t) :: job, other
      integer, allocatable :: coords(:)
      real(dp) :: radial(4), net(2), d
      integer :: i

      call build_fixture(f, "cc-pvdz", 1, Z, R)
      call check(error, f%cc%result%converged, "methane: the CCSD did not converge")
      if (allocated(error)) return
      ! the degeneracy this case is for
      call check(error, abs(f%scf%eps(3, 1) - f%scf%eps(5, 1)) < 1.0e-8_dp, "methane: no degenerate occupied orbitals")
      if (allocated(error)) return
      call tight(job)
      call differentiate(f, job)
      call check(error, job%res%ok, "methane: "//trim(job%res%message))
      if (allocated(error)) return
      ! Td: no force on the carbon, equal radial forces on the hydrogens
      do i = 1, 4
         radial(i) = dot_product(job%grad(:, i + 1), R(:, i + 1))/(CH4_H*sqrt(3.0_dp))
         d = maxval(abs(job%grad(:, i + 1) - radial(i)*R(:, i + 1)/(CH4_H*sqrt(3.0_dp))))
         call check(error, d < TOL_NET, "methane: a hydrogen force is not radial: "//to_string(d, "es9.2"))
         if (allocated(error)) return
      end do
      net = net_force_and_torque(R, job%grad)
      call check(error, maxval(abs(job%grad(:, 1))) < TOL_NET .and. maxval(radial) - minval(radial) < TOL_NET .and. &
                 all(net < TOL_NET) .and. abs(radial(1)) > 1.0e-4_dp, "methane: the gradient does not have Td symmetry")
      if (allocated(error)) return

      call tight(other)
      other%opts%canonical_rotations = .true.
      call differentiate(f, other)
      call check(error, other%res%ok, "methane, active rotations: "//trim(other%res%message))
      if (allocated(error)) return
      d = maxval(abs(other%grad - job%grad))
      print "(a,es9.2,a,es9.2)", "methane: with the active rotations max |difference| ", d, "  asym_active ", &
         job%res%asym_active
      call check(error, d < TOL_SAME, "methane: the active rotations change the gradient by "//to_string(d, "es9.2"))
      if (allocated(error)) return

      coords = [4]  ! the first hydrogen's x
      if (long_run) coords = [(i, i=1, 15)]
      call fd_gradient(error, "methane cc-pVDZ fc1", "cc-pvdz", 1, Z, R, job%grad, coords)
      call release_one(f)
   end subroutine test_methane

   subroutine test_peroxide(error)
      type(error_type), allocatable, intent(out) :: error

      type(fixture_t) :: f
      type(trc_rccsd_grad_t) :: job
      integer, allocatable :: zint(:), coords(:)
      real(dp), allocatable :: at_r(:, :)
      real(dp) :: net(2)
      integer :: natm, i

      call read_xyz_bohr("h2o2_c1.xyz", natm, zint, at_r)
      call build_fixture(f, "sto-3g", 2, zint, at_r)
      call check(error, f%cc%result%converged, "H2O2: the CCSD did not converge")
      if (allocated(error)) return
      call tight(job)
      call differentiate(f, job)
      call check(error, job%res%ok, "H2O2: "//trim(job%res%message))
      if (allocated(error)) return
      net = net_force_and_torque(at_r, job%grad)
      call check(error, all(net < TOL_NET), "H2O2: net force or torque "//to_string(maxval(net), "es9.2"))
      if (allocated(error)) return
      coords = [11]  ! the second hydrogen's y
      if (long_run) coords = [(i, i=1, 12)]
      call fd_gradient(error, "H2O2 STO-3G fc2", "sto-3g", 2, zint, at_r, job%grad, coords)
      call release_one(f)
   end subroutine test_peroxide

   subroutine refused(error, f, job, fragment, unconverged)
      !! The gradient of `f` with `job%opts` is refused with `fragment` in its message and leaves no gradient;
      !! `job%res%unconverged` is `unconverged` (default false: an iteration that did not converge says so)
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t), intent(in) :: f
      type(trc_rccsd_grad_t), intent(inout) :: job
      character(len=*), intent(in) :: fragment
      logical, intent(in), optional :: unconverged
      logical :: want

      want = .false.
      if (present(unconverged)) want = unconverged
      call differentiate(f, job)
      call check(error, .not. job%res%ok .and. index(job%res%message, fragment) > 0, &
                 "expected a refusal containing '"//fragment//"', got '"//trim(job%res%message)//"'")
      if (allocated(error)) return
      call check(error, .not. allocated(job%grad), "a refused gradient left a gradient allocated: "//fragment)
      if (allocated(error)) return
      call check(error, job%res%unconverged .eqv. want, &
                 "the non-convergence flag is wrong for the refusal: "//fragment)
      call tight(job)
   end subroutine refused

   subroutine test_caller_cap(error)
      !! The gradient sets a cap only when its options give one and puts the caller's back afterwards, on success
      !! and on a refusal. The caller's cap here is large, so it also lets the gradient run.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: IC = 2
      integer(int64), parameter :: CALLER = 40000000000_int64
      type(trc_rccsd_grad_t) :: job

      call ensure_case(IC, error)
      if (allocated(error)) return
      call device_memory_set_cap(CALLER)
      call tight(job)
      call differentiate(fix(IC), job)
      call check(error, device_memory_cap() == CALLER .and. job%res%ok, &
                 "after a gradient the caller's cap is "//to_string(device_memory_cap())//": "//trim(job%res%message))
      if (allocated(error)) then
         call device_memory_set_cap(0_int64)
         return
      end if
      job%opts%device_free_cap = 1000_int64
      call differentiate(fix(IC), job)
      call check(error, device_memory_cap() == CALLER .and. .not. job%res%ok, &
                 "after a refused gradient the caller's cap is "//to_string(device_memory_cap()))
      call device_memory_set_cap(0_int64)
   end subroutine test_caller_cap

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: IC = 2
      type(fixture_t) :: unconverged
      type(trc_rccsd_grad_t) :: job
      type(ccsd_grad_ref_t) :: ref
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :), eps(:), cmo(:, :), column(:)
      integer :: natm

      call ensure_case(IC, error)
      if (allocated(error)) return
      call geometry(natm, zint, at_r)
      associate (f => fix(IC))
         call tight(job)
         job%opts%has_ecp = .true.
         call refused(error, f, job, "an ECP is not supported")
         if (allocated(error)) return
         job%opts%has_pcm = .true.
         call refused(error, f, job, "a PCM reference")
         if (allocated(error)) return
         job%opts%kohn_sham = .true.
         call refused(error, f, job, "a DFT (Kohn-Sham) reference")
         if (allocated(error)) return
         job%opts%fitted_reference = .true.
         call refused(error, f, job, "a density-fitted SCF reference")
         if (allocated(error)) return
         job%opts%nbeta = 4
         call refused(error, f, job, "an open shell")
         if (allocated(error)) return
         job%opts%lambda%max_iterations = 2
         call refused(error, f, job, "the Lambda equations did not converge", unconverged=.true.)
         if (allocated(error)) return
         job%opts%device_free_cap = 1000_int64
         call refused(error, f, job, "GB are free")
         if (allocated(error)) return
         ! the Lambda and density stages given room: the three-index stage refuses on its own
         job%opts%device_free_cap = 1000_int64
         job%opts%lambda%device_free_cap = huge(0_int64)
         job%opts%density%device_free_cap = huge(0_int64)
         call refused(error, f, job, "the three-index gradient terms")
         if (allocated(error)) return
         ! every earlier stage given room: the four-centre engine refuses before it is built
         job%opts%relax_free_cap = 1000_int64
         call refused(error, f, job, "the four-centre engine")
         if (allocated(error)) return
         job%opts%cphf_max_iteration = 1
         call refused(error, f, job, "the Z-vector did not converge", unconverged=.true.)
         if (allocated(error)) return

         allocate (f%cc%rank_seconds(4, 2))
         ! the gradient's own wording: the Lambda solver refuses such a state too
         call refused(error, f, job, "the gradient is one rank only")
         deallocate (f%cc%rank_seconds)
         if (allocated(error)) return

         ! orbitals that are not the CCSD's: a virtual column of the other sign, an energy moved, a frozen
         ! energy equal to a correlated one
         cmo = f%scf%cmo(:, :, 1)
         eps = f%scf%eps(:, 1)
         column = cmo(:, 6)
         f%scf%cmo(:, 6, 1) = -column
         call refused(error, f, job, "the densities give")
         f%scf%cmo(:, :, 1) = cmo
         if (allocated(error)) return
         f%scf%eps(6, 1) = eps(6) + 1.0e-3_dp
         call refused(error, f, job, "the orbital energies are not the CCSD's")
         f%scf%eps(:, 1) = eps
         if (allocated(error)) return
         f%scf%eps(1, 1) = eps(2)
         call refused(error, f, job, "degenerate with a correlated one")
         f%scf%eps(:, 1) = eps
         if (allocated(error)) return

         ! and the same state still differentiates correctly
         call differentiate(f, job)
         call read_ccsd_grad_ref(trim(CASE_REF(IC)), ref)
         call check(error, job%res%ok, "after the refusals: "//trim(job%res%message))
         if (allocated(error)) return
         call check(error, maxval(abs(job%grad - transpose(ref%grad(:, :, 1)))) < TOL_REF, &
                    "after the refusals the gradient is not the reference's")
         if (allocated(error)) return
      end associate

      call build_fixture(unconverged, CASE_BASIS(IC), CASE_NFROZEN(IC), zint, at_r, max_iterations=3)
      call tight(job)
      call refused(error, unconverged, job, "the CCSD amplitudes did not converge", unconverged=.true.)
      if (allocated(error)) return
      call unconverged%cc%release()
      unconverged%cc%result%converged = .true.
      call refused(error, unconverged, job, "holds no integrals or amplitudes")
      call release_one(unconverged)
   end subroutine test_refusals

end module check_rccsd_grad_suite

program check_rccsd_grad
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_grad_suite, only: collect_check_rccsd_grad, release_fixtures, long_run
   use ccsd_grad_support, only: supported
   implicit none
   integer :: stat
   character(len=16) :: mode
   stat = 0
   if (.not. supported()) then
      print "(a)", "SKIP check_rccsd_grad: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
      stop 0
   end if
   call get_command_argument(1, mode)
   long_run = mode == "long"
   call run_testsuite(collect_check_rccsd_grad, error_unit, stat, parallel=.false.)
   call release_fixtures()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_grad
