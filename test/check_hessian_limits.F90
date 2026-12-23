module check_hessian_limits_suite
   !!
   !! What the analytic Hessians do at their limits, each case against terco's own Hessian of the
   !! same molecule: batches planned from a small device memory (`device_memory_set_cap`; the host
   !! reports none, so nothing else in CI runs the planner), the refusal below the reserve, and the
   !! CPHF's density screen of two spins at a threshold where its trial densities are rescaled.
   !! The CPHF in one space against one by one, and with inner integrals too loose to converge on.
   !! Over a density fit: blocks shrunk until an atom fits beside them.
   !! RI-MP2: waters far apart, where the pair list drops shell pairs, and what it refuses.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_basis_types, only: trc_pairlist_t
   use trc_device_memory, only: device_memory_set_cap
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_rimp2_hess, only: trc_rimp2_hessian, trc_rimp2_hess_options_t, trc_rimp2_hess_result_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run, trc_grid_cache_t
   use trc_scf_hess, only: trc_hess_options_t, trc_hess_result_t, trc_hess_orbitals_t, trc_hess_fitted_t, &
                           trc_scf_hessian_rhf, trc_scf_hessian_uhf, trc_scf_hessian_fitted, &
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
                  new_unittest("UHF: the density screen at a loose threshold", test_uhf_screen), &
                  new_unittest("RHF: the CPHF in one space or one by one", test_shared_space), &
                  new_unittest("UHF: the CPHF in one space or one by one", test_shared_space_uhf), &
                  new_unittest("RHF: rough inner integrals do not reach the Hessian", test_inner_threshold), &
                  new_unittest("RHF over a density fit: blocks shrunk to fit", test_fitted_planned), &
                  new_unittest("RI-MP2: waters far apart, screened vs tighter", test_rimp2_separated), &
                  new_unittest("RI-MP2: no room, or orbitals missing, is refused", test_rimp2_refused) &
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

   subroutine test_shared_space(error)
      !! Two waters at the default thresholds.
      type(error_type), allocatable, intent(out) :: error
      call one_space_or_many(error, 2, 0)
   end subroutine test_shared_space

   subroutine test_shared_space_uhf(error)
      !! The water cation at the default thresholds: a column stacks two spins of different size.
      type(error_type), allocatable, intent(out) :: error
      call one_space_or_many(error, 1, 1)
   end subroutine test_shared_space_uhf

   subroutine one_space_or_many(error, nwater, charge)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: nwater, charge
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_result_t) :: one, many
      type(trc_hess_options_t) :: o
      type(error_t) :: err
      call waters(nwater, 3.0_dp, "6-31gs", b)
      call converge(b, scf, charge)
      call default_hessian(b, scf, charge, o, one, err)
      if (.not. err%has_error()) then
         o%shared_space = .false.
         call default_hessian(b, scf, charge, o, many, err)
      end if
      call b%release()
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, one%max_iterations < many%max_iterations, "one space takes no fewer iterations: "// &
                 to_string(one%max_iterations)//", one by one "//to_string(many%max_iterations))
      if (allocated(error)) return
      call same(error, one, many, 1.0e-8_dp)
   end subroutine one_space_or_many

   subroutine test_inner_threshold(error)
      !! CPHF iterations that start with integrals cut at 1e-6, whose error alone keeps the residual near 1e-2 and
      !! the Hessian 1e-5 or more off: the engine's own have to finish the solve and form what is assembled. And cut at
      !! 1e-4, where they cannot start at all.
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_result_t) :: tight, rough
      type(trc_hess_options_t) :: o
      type(error_t) :: err
      real(dp), parameter :: INNER(2) = [1.0e-6_dp, 1.0e-4_dp]
      integer :: i
      call waters(2, 3.0_dp, "6-31gs", b)
      call converge(b, scf)
      o%inner_threshold = 0.0_dp
      call default_hessian(b, scf, 0, o, tight, err)
      do i = 1, size(INNER)
         if (err%has_error()) exit
         o%inner_threshold = INNER(i)
         call default_hessian(b, scf, 0, o, rough, err)
         if (err%has_error()) exit
         call check(error, rough%first_threshold, INNER(i), "the inner threshold was not used")
         if (.not. allocated(error)) call same(error, tight, rough, 1.0e-8_dp)
         if (allocated(error)) exit
      end do
      call b%release()
      if (allocated(error)) return
      call check(error,.not. err%has_error(), err%get_message())
   end subroutine test_inner_threshold

   subroutine default_hessian(b, scf, charge, o, res, err)
      !! At the default thresholds.
      type(trc_basis_t), intent(inout) :: b
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: charge
      type(trc_hess_options_t), intent(in) :: o
      type(trc_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: err
      type(trc_linalg_t) :: la
      integer :: n, nelec
      n = size(scf%eps, 1) - scf%n_lindep
      nelec = nint(sum(b%at_z)) - charge
      call la%init(b%nao)
      if (charge == 0) then
         call trc_scf_hessian_rhf(b, la, nelec/2, scf%cmo(:, 1:n, 1), scf%eps(1:n, 1), o, res, err)
      else
         call trc_scf_hessian_uhf(b, la, [(nelec + 1)/2, nelec/2], scf%cmo(:, 1:n, :), scf%eps(1:n, :), o, res, err)
      end if
      call la%release()
   end subroutine default_hessian

   subroutine test_fitted_planned(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b, aux
      type(trc_pairlist_t) :: pl
      type(df_jk_t) :: dfjk
      type(trc_linalg_t) :: la
      type(trc_grid_cache_t) :: grids
      type(trc_scf_options_t) :: so
      type(trc_scf_result_t) :: scf
      type(trc_hess_options_t) :: o
      type(trc_hess_fitted_t) :: reference
      type(trc_hess_result_t) :: whole, planned
      type(error_t) :: err
      real(dp) :: n, nmo, nocc, bytes
      call waters(1, 0.0_dp, "6-31gs", b)
      call waters(1, 0.0_dp, "def2-svp-rifit", aux)
      call la%init(b%nao)
      call pl%build(b, THRESH)
      call pl%to_device()
      call dfjk%setup(b, aux, pl, la, err, nocc_hint=5)
      if (err%has_error()) error stop "check_hessian_limits: the density fit failed"
      so%df = .true.
      so%conv_energy = 1.0e-12_dp
      so%conv_diis = 1.0e-10_dp
      so%eri_thresh = THRESH
      call trc_scf_run(b, 5, 5, so, scf, la=la, scf_dfjk=dfjk, grid_cache=grids)
      reference%nocc = [5]
      reference%c = scf%cmo
      reference%eps = scf%eps
      reference%aux = aux
      o%eri_thresh = THRESH
      o%conv_residual = 1.0e-8_dp
      call trc_scf_hessian_fitted(b, la, dfjk, reference, grids, o, whole, err)
      call check(error,.not. err%has_error(), "without a cap: "//err%get_message())
      if (allocated(error)) return
      ! One atom and a half beside a block of 15 auxiliary functions (trc_df_hess's block_sizes);
      ! the whole basis in one block, which the free memory allows, is six times that.
      n = b%nao
      nmo = size(scf%eps, 1)
      nocc = 5.0_dp
      bytes = 8.0_dp*(15.0_dp*(13.0_dp*n**2 + 8.0_dp*n*nocc + 4.0_dp*nocc**2) + 3.0_dp*1.5_dp*(n**2 + 5.0_dp*nmo*nocc))
      call device_memory_set_cap(int((bytes + SCF_HESS_MEMORY_RESERVE)/SCF_HESS_MEMORY_SHARE, int64))
      call trc_scf_hessian_fitted(b, la, dfjk, reference, grids, o, planned, err)
      call device_memory_set_cap(0_int64)
      call check(error,.not. err%has_error(), "under the cap: "//err%get_message())
      if (allocated(error)) return
      call check(error, planned%atom_batch, 1, "the atoms the cap leaves room for")
      if (allocated(error)) return
      call same(error, whole, planned, 1.0e-10_dp)
      call dfjk%release()
      call pl%release()
      call la%release()
      call aux%release()
      call b%release()
   end subroutine test_fitted_planned

   subroutine test_rimp2_separated(error)
      !! Two waters 8 Angstrom apart: at 1e-10 the pair list drops every pair between them.
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b, aux
      type(trc_scf_result_t) :: scf
      type(trc_rimp2_hess_result_t) :: loose, tight
      type(error_t) :: err
      call waters(2, 8.0_dp, "6-31gs", b)
      call waters(2, 8.0_dp, "cc-pvdz-rifit", aux)
      call converge(b, scf)
      call rimp2_hessian(b, aux, scf, 1.0e-10_dp, 0, loose, err)
      if (.not. err%has_error()) call rimp2_hessian(b, aux, scf, 1.0e-14_dp, 0, tight, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, all(abs(loose%hess - tight%hess) < 1.0e-7_dp), "the screened Hessian is off by "// &
                 to_string(maxval(abs(loose%hess - tight%hess)), "es10.2"))
      call aux%release()
      call b%release()
   end subroutine test_rimp2_separated

   subroutine test_rimp2_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b, aux
      type(trc_scf_result_t) :: scf
      type(trc_rimp2_hess_result_t) :: res
      type(error_t) :: err, fewer
      call waters(1, 0.0_dp, "sto-3g", b)
      call waters(1, 0.0_dp, "cc-pvdz-rifit", aux)
      call converge(b, scf)
      call device_memory_set_cap(1000_int64)
      call rimp2_hessian(b, aux, scf, THRESH, 0, res, err)
      call device_memory_set_cap(0_int64)
      ! The reference's own planner would refuse this cap too: the amplitudes' message must come first.
      call check(error, index(err%get_message(), "amplitudes") > 0, "not refused for its amplitudes: "//err%get_message())
      if (allocated(error)) return
      call rimp2_hessian(b, aux, scf, THRESH, 1, res, fewer)
      call check(error, index(fewer%get_message(), "every basis function") > 0, "a missing orbital was accepted")
      call aux%release()
      call b%release()
   end subroutine test_rimp2_refused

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

   subroutine rimp2_hessian(b, aux, scf, thresh_eri, dropped, res, err)
      type(trc_basis_t), intent(inout) :: b, aux
      type(trc_scf_result_t), intent(in) :: scf
      real(dp), intent(in) :: thresh_eri
      integer, intent(in) :: dropped
      !! Orbitals to leave out, from the top.
      type(trc_rimp2_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: err
      type(trc_linalg_t) :: la
      type(trc_rimp2_hess_options_t) :: o
      type(trc_hess_orbitals_t) :: orbitals
      integer :: n
      o%eri_thresh = thresh_eri
      n = size(scf%eps, 1) - scf%n_lindep - dropped
      orbitals%nocc = [nint(sum(b%at_z))/2]
      orbitals%c = scf%cmo(:, 1:n, :)
      orbitals%eps = scf%eps(1:n, :)
      call la%init(b%nao)
      call trc_rimp2_hessian(b, aux, la, orbitals, o, res, err)
      call la%release()
   end subroutine rimp2_hessian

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
