module check_hessian_limits_suite
   !!
   !! What the analytic Hessians do at their limits, each case against terco's own Hessian of the
   !! same molecule: batches planned from a small device memory (`device_memory_set_cap`; the host
   !! reports none, so nothing else in CI runs the planner), the refusal below the reserve, and the
   !! CPHF's density screen of two spins at a threshold where its trial densities are rescaled.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_device_memory, only: device_memory_set_cap
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_scf_hess, only: trc_hess_options_t, trc_hess_result_t, trc_scf_hessian_rhf, trc_scf_hessian_uhf, &
                           SCF_HESS_MEMORY_SHARE, SCF_HESS_MEMORY_RESERVE
   implicit none
   private
   public :: collect_hessian_limits

   real(dp), parameter :: THRESH = 1.0e-13_dp

contains

   subroutine collect_hessian_limits(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("RHF: batches planned from a small device memory", test_rhf_planned), &
                  new_unittest("RHF: a device without room is refused", test_rhf_refused), &
                  new_unittest("UHF: the density screen at a loose threshold", test_uhf_screen) &
                  ]
   end subroutine collect_hessian_limits

   subroutine test_rhf_planned(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_result_t) :: whole, planned
      type(error_t) :: err
      real(dp) :: n, nmo, nocc, bytes
      call waters(2, 3.0_dp, "6-31gs", b)
      call converge(b, scf)
      call rhf_hessian(b, scf, whole, err)
      call check(error,.not. err%has_error(), "without a cap: "//err%get_message())
      if (allocated(error)) return
      ! Room for three and a half atoms by choose_batch's count: F and S in the working basis, five
      ! (nmo, nocc) matrices a perturbation, three (nao, nao + nmo).
      n = b%nao
      nmo = size(scf%eps, 1) - scf%n_lindep
      nocc = nint(sum(b%at_z))/2
      bytes = 8.0_dp*(3.0_dp*3.5_dp*(n**2 + 5.0_dp*nmo*nocc) + 3.0_dp*n*(n + nmo))
      call device_memory_set_cap(int((bytes + SCF_HESS_MEMORY_RESERVE)/SCF_HESS_MEMORY_SHARE, int64))
      call rhf_hessian(b, scf, planned, err)
      call device_memory_set_cap(0_int64)
      call check(error,.not. err%has_error(), "under the cap: "//err%get_message())
      if (allocated(error)) return
      call check(error, planned%atom_batch, 3, "the atoms the cap leaves room for")
      if (allocated(error)) return
      call same(error, whole, planned, 1.0e-10_dp)
      call b%release()
   end subroutine test_rhf_planned

   subroutine test_rhf_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_result_t) :: res
      type(error_t) :: err, again
      call waters(1, 0.0_dp, "sto-3g", b)
      call converge(b, scf)
      call device_memory_set_cap(int(SCF_HESS_MEMORY_RESERVE, int64))
      call rhf_hessian(b, scf, res, err)
      call device_memory_set_cap(0_int64)
      call check(error, err%has_error(), "a cap below the reserve was accepted")
      if (allocated(error)) return
      call check(error, err%get_code(), ERROR_VALIDATION, "the refusal is not a validation error")
      if (allocated(error)) return
      call check(error,.not. allocated(res%hess), "a refused run left a Hessian")
      if (allocated(error)) return
      call rhf_hessian(b, scf, res, again)
      call check(error,.not. again%has_error(), "after the refusal: "//again%get_message())
      call b%release()
   end subroutine test_rhf_refused

   subroutine test_uhf_screen(error)
      !! The water cation at an integral threshold of 1e-6, far above the residual target's share
      !! (trc_cphf's screen_scale): each spin's trial density is divided by a scale and its
      !! potential multiplied back.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: LOOSE = 1.0e-6_dp
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_result_t) :: screened, plain
      type(trc_hess_options_t) :: o
      type(trc_linalg_t) :: la
      type(error_t) :: err
      integer :: n
      call waters(1, 0.0_dp, "6-31gs", b)
      call converge(b, scf, 1)
      n = size(scf%eps, 1) - scf%n_lindep
      o%eri_thresh = LOOSE
      call la%init(b%nao)
      call trc_scf_hessian_uhf(b, la, [5, 4], scf%cmo(:, 1:n, :), scf%eps(1:n, :), o, screened, err)
      if (.not. err%has_error()) then
         o%density_screen = .false.
         call trc_scf_hessian_uhf(b, la, [5, 4], scf%cmo(:, 1:n, :), scf%eps(1:n, :), o, plain, err)
      end if
      call la%release()
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, screened%max_iterations <= plain%max_iterations + 1, "the screen slows the CPHF: "// &
                 to_string(screened%max_iterations)//" iterations, "//to_string(plain%max_iterations)//" without")
      if (allocated(error)) return
      call same(error, screened, plain, 1.0e-7_dp)
      call b%release()
   end subroutine test_uhf_screen

   subroutine same(error, a, c, tol)
      type(error_type), allocatable, intent(out) :: error
      type(trc_hess_result_t), intent(in) :: a, c
      real(dp), intent(in) :: tol
      call check(error, all(abs(a%hess - c%hess) < tol), "the Hessians differ by "// &
                 to_string(maxval(abs(a%hess - c%hess)), "es10.2"))
   end subroutine same

   subroutine waters(n, gap, basis, b)
      !! n waters in a row, `gap` Angstrom apart.
      integer, intent(in) :: n
      real(dp), intent(in) :: gap
      character(len=*), intent(in) :: basis
      type(trc_basis_t), intent(out) :: b
      real(dp), parameter :: ANG = 1.0_dp/0.529177210903_dp
      real(dp), parameter :: WATER(3, 3) = reshape([0.04_dp, -0.03_dp, 0.1173_dp, 0.31_dp, 0.71_dp, -0.41_dp, &
                                                    -0.42_dp, -0.63_dp, -0.48_dp], [3, 3])
      type(error_t) :: err
      integer :: z(3*n), i, dev
      real(dp) :: r(3, 3*n)
      do i = 1, n
         z(3*i - 2:3*i) = [8, 1, 1]
         r(:, 3*i - 2:3*i) = WATER*ANG
         r(1, 3*i - 2:3*i) = r(1, 3*i - 2:3*i) + gap*ANG*(i - 1)
      end do
      dev = trc_bind_device(0)
      call trc_basis_from_json("basis_sets/"//basis//".json", 3*n, z, r, b, err, force_cart=.true.)
      if (err%has_error()) error stop "check_hessian_limits: the basis did not load"
      call b%to_device()
   end subroutine waters

   subroutine converge(b, scf, charge)
      type(trc_basis_t), intent(inout) :: b
      type(trc_scf_result_t), intent(out) :: scf
      integer, intent(in), optional :: charge
      type(trc_scf_options_t) :: o
      integer :: nel
      nel = nint(sum(b%at_z))
      if (present(charge)) nel = nel - charge
      o%unrestricted = mod(nel, 2) /= 0
      o%conv_energy = 1.0e-12_dp
      o%conv_density = 1.0e-10_dp
      o%conv_diis = 1.0e-10_dp
      o%eri_thresh = THRESH
      o%max_iteration = 200
      call trc_scf_run(b, nel - nel/2, nel/2, o, scf)
      if (.not. scf%converged) error stop "check_hessian_limits: the SCF did not converge"
   end subroutine converge

   subroutine rhf_hessian(b, scf, res, err)
      type(trc_basis_t), intent(inout) :: b
      type(trc_scf_result_t), intent(in) :: scf
      type(trc_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: err
      type(trc_linalg_t) :: la
      type(trc_hess_options_t) :: o
      integer :: n
      o%eri_thresh = THRESH
      o%conv_residual = 1.0e-8_dp
      n = size(scf%eps, 1) - scf%n_lindep
      call la%init(b%nao)
      call trc_scf_hessian_rhf(b, la, nint(sum(b%at_z))/2, scf%cmo(:, 1:n, 1), scf%eps(1:n, 1), o, res, err)
      call la%release()
   end subroutine rhf_hessian

end module check_hessian_limits_suite

program check_hessian_limits
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_hessian_limits_suite, only: collect_hessian_limits
   implicit none
   integer :: stat
   stat = 0
   ! Serial: the cap is one number for the whole process.
   call run_testsuite(collect_hessian_limits, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_hessian_limits
