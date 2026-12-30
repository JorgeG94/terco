module check_hessian_rhf_suite
   !!
   !! The analytic RHF Hessian (src/scf/hessian) at terco's own converged orbitals: against
   !! pyscf's analytic one (test/pyscf_refs/generate.py's gen_hessian_rhf) for one and two
   !! waters, Cartesian and spherical, segmented and general contractions (6-31G* and cc-pVDZ;
   !! cc-pVTZ, with f, where the build has kernels for it); in batches of one atom against one
   !! batch; and screened against a tighter threshold on waters far apart, where the screen
   !! drops most quartets.
   !!
   !! Tolerance: 1e-8 Eh/Bohr^2. Measured on the gfortran 15 host build, the worst element is
   !! printed on every run.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector, ref_read_matrix
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use trc_hess_integrals, only: TRC_HESS_LMAX
   use trc_linalg, only: trc_linalg_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_scf_hess, only: trc_hess_options_t, trc_hess_result_t, trc_scf_hessian_rhf
   implicit none
   private
   public :: collect_hessian_rhf

   real(dp), parameter :: TOL = 1.0e-8_dp

contains

   subroutine collect_hessian_rhf(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("water, 6-31G* Cartesian, vs pyscf", test_water_631gs), &
                  new_unittest("water, cc-pVDZ spherical, vs pyscf", test_water_ccpvdz), &
                  new_unittest("water, cc-pVTZ spherical (f), vs pyscf", test_water_ccpvtz), &
                  new_unittest("two waters, 6-31G* Cartesian, vs pyscf", test_water2), &
                  new_unittest("one atom at a time gives the one-batch Hessian", test_batches), &
                  new_unittest("separated waters, screened vs tighter", test_screening), &
                  new_unittest("the density screen at a loose threshold", test_density_screen), &
                  new_unittest("an unconverged CPHF is an error", test_noconv) &
                  ]
   end subroutine collect_hessian_rhf

   subroutine test_water_631gs(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water_6-31gs", "6-31gs", .true.)
   end subroutine test_water_631gs

   subroutine test_water_ccpvdz(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water_cc-pvdz", "cc-pvdz", .false.)
   end subroutine test_water_ccpvdz

   subroutine test_water_ccpvtz(error)
      type(error_type), allocatable, intent(out) :: error
      if (TRC_HESS_LMAX < 3) then
         call skip_test(error, "this build has no f Hessian kernels")
         return
      end if
      call against_pyscf(error, "water_cc-pvtz", "cc-pvtz", .false.)
   end subroutine test_water_ccpvtz

   subroutine test_water2(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water2_6-31gs", "6-31gs", .true.)
   end subroutine test_water2

   subroutine against_pyscf(error, case_name, basis, cart)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: case_name, basis
      logical, intent(in) :: cart
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :), h(:, :), href(:, :)
      real(dp) :: e_ref
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: hr
      character(len=:), allocatable :: msg
      call read_case(case_name, z, r, e_ref, href)
      call converge(z, r, basis, cart, 1.0e-13_dp, b, scf)
      call check(error, scf%converged, "the SCF did not converge")
      if (allocated(error)) return
      call check(error, abs(scf%energy - e_ref) < 1.0e-9_dp, "E_RHF is not pyscf's: "// &
                 to_string(abs(scf%energy - e_ref), "es10.2"))
      if (allocated(error)) return
      call hessian(b, scf, 1.0e-13_dp, defaults, h, hr, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      print '(a,es10.2,a,i0,a)', "  "//case_name//": worst |H - H_pyscf| ", maxval(abs(h - href)), &
         " Eh/Bohr^2, ", hr%max_iterations, " CPHF iterations"
      call check(error, all(abs(h - href) < TOL), "Hessian vs pyscf, worst "//to_string(maxval(abs(h - href)), "es10.2"))
      call b%release()
   end subroutine against_pyscf

   subroutine test_batches(error)
      type(error_type), allocatable, intent(out) :: error
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :), h(:, :), h1(:, :), href(:, :)
      real(dp) :: e_ref
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_result_t) :: hr
      type(trc_hess_options_t) :: o
      character(len=:), allocatable :: msg
      call read_case("water_cc-pvdz", z, r, e_ref, href)
      call converge(z, r, "cc-pvdz", .false., 1.0e-13_dp, b, scf)
      o%conv_residual = 1.0e-8_dp
      call hessian(b, scf, 1.0e-13_dp, o, h, hr, msg)
      call check(error, hr%atom_batch, size(z), "the default batch does not hold every atom")
      if (allocated(error)) return
      o%atom_batch = 1
      o%cphf_batch = 1
      call hessian(b, scf, 1.0e-13_dp, o, h1, hr, msg)
      call check(error, hr%atom_batch, 1, "the batch size asked for was not used")
      if (allocated(error)) return
      call check(error, all(abs(h - h1) < 1.0e-11_dp), "one atom per batch differs by "// &
                 to_string(maxval(abs(h - h1)), "es10.2"))
      call b%release()
   end subroutine test_batches

   subroutine test_screening(error)
      !! Four waters on a line, 8 Angstrom apart, at the default threshold 1e-10 and at 1e-14.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: WATER(3, 3) = reshape([0.04_dp, -0.03_dp, 0.1173_dp, 0.31_dp, 0.71_dp, -0.41_dp, &
                                                    -0.42_dp, -0.63_dp, -0.48_dp], [3, 3])
      real(dp), parameter :: ANG = 1.0_dp/0.529177210903_dp
      integer, parameter :: NW = 4
      integer :: z(3*NW), i, x, k
      real(dp) :: r(3, 3*NW), worst
      real(dp), allocatable :: h(:, :), h1(:, :)
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: loose, tight
      character(len=:), allocatable :: msg
      do i = 1, NW
         z(3*i - 2:3*i) = [8, 1, 1]
         r(:, 3*i - 2:3*i) = WATER*ANG
         r(1, 3*i - 2:3*i) = r(1, 3*i - 2:3*i) + 8.0_dp*ANG*(i - 1)
      end do
      call converge(z, r, "6-31gs", .true., 1.0e-14_dp, b, scf)
      call hessian(b, scf, 1.0e-10_dp, defaults, h, loose, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      call hessian(b, scf, 1.0e-14_dp, defaults, h1, tight, msg)
      print '(a,es10.2,a,i0,a,i0)', "  four waters: screening error ", maxval(abs(h - h1)), &
         " Eh/Bohr^2; second-derivative quartets ", loose%nkept_d2, " of ", tight%nkept_d2
      call check(error, all(abs(h - h1) < 1.0e-7_dp), "screening error "//to_string(maxval(abs(h - h1)), "es10.2"))
      if (allocated(error)) return
      call check(error, loose%nkept_d2 < tight%nkept_d2, "the looser threshold dropped nothing")
      if (allocated(error)) return
      ! Moving every atom together costs nothing.
      worst = 0.0_dp
      do k = 1, size(h1, 2)
         do x = 1, 3
            worst = max(worst, abs(sum(h1(x::3, k))))
         end do
      end do
      call check(error, worst < 1.0e-8_dp, "translational sum rule, "//to_string(worst, "es10.2"))
      call b%release()
   end subroutine test_screening

   subroutine test_density_screen(error)
      !! Water with diffuse functions at an integral threshold of 1e-6, where a CPHF screened by its
      !! search directions at their own shrinking size needs 41 iterations and is 1.5e-6 off.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: LOOSE = 1.0e-6_dp
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :), h(:, :), h1(:, :), href(:, :)
      real(dp) :: e_ref
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_result_t) :: screened, plain
      type(trc_hess_options_t) :: o
      character(len=:), allocatable :: msg
      call read_case("water_cc-pvdz", z, r, e_ref, href)
      call converge(z, r, "d-aug-cc-pvdz", .false., 1.0e-12_dp, b, scf)
      call hessian(b, scf, LOOSE, o, h, screened, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      o%density_screen = .false.
      call hessian(b, scf, LOOSE, o, h1, plain, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      print '(a,i0,a,i0,a,es10.2)', "  density screen: ", screened%max_iterations, " CPHF iterations, ", &
         plain%max_iterations, " without; Hessians differ by ", maxval(abs(h - h1))
      call check(error, screened%max_iterations <= plain%max_iterations + 1, "the density screen slows the CPHF: "// &
                 to_string(screened%max_iterations)//" iterations, "//to_string(plain%max_iterations)//" without")
      if (allocated(error)) return
      call check(error, all(abs(h - h1) < TOL), "the density screen moves the Hessian by "// &
                 to_string(maxval(abs(h - h1)), "es10.2"))
      call b%release()
   end subroutine test_density_screen

   subroutine test_noconv(error)
      type(error_type), allocatable, intent(out) :: error
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :), h(:, :), href(:, :)
      real(dp) :: e_ref
      type(trc_basis_t) :: b
      type(trc_scf_result_t) :: scf
      type(trc_hess_result_t) :: hr
      type(trc_hess_options_t) :: o
      character(len=:), allocatable :: msg
      call read_case("water_6-31gs", z, r, e_ref, href)
      call converge(z, r, "6-31gs", .true., 1.0e-12_dp, b, scf)
      o%max_iteration = 2
      call hessian(b, scf, 1.0e-12_dp, o, h, hr, msg)
      call check(error, index(msg, "did not converge") > 0, "two CPHF iterations passed as converged")
      if (allocated(error)) return
      call check(error, .not. allocated(h), "a failed Hessian returned numbers")
      call b%release()
   end subroutine test_noconv

   subroutine read_case(case_name, z, r, e_ref, href)
      character(len=*), intent(in) :: case_name
      integer, allocatable, intent(out) :: z(:)
      real(dp), allocatable, intent(out) :: r(:, :), href(:, :)
      real(dp), intent(out) :: e_ref
      real(dp), allocatable :: zr(:)
      integer :: u, natm
      call ref_require("hessian_rhf_"//case_name//".ref", u)
      call ref_read_int(u, "NAT", natm)
      allocate (zr(natm), r(3, natm), href(3*natm, 3*natm))
      call ref_read_vector(u, "Z", natm, zr)
      call ref_read_matrix(u, "COORDS", 3, natm, r)
      call ref_read_real(u, "E_SCF", e_ref)
      call ref_read_matrix(u, "HESS", 3*natm, 3*natm, href)
      call ref_close(u)
      z = nint(zr)
   end subroutine read_case

   subroutine converge(z, r, basis, cart, thresh, b, scf)
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: r(:, :), thresh
      character(len=*), intent(in) :: basis
      logical, intent(in) :: cart
      type(trc_basis_t), intent(out) :: b
      type(trc_scf_result_t), intent(out) :: scf
      type(trc_scf_options_t) :: o
      type(error_t) :: err
      integer :: dev
      dev = trc_bind_device(0)
      call trc_basis_from_json("basis_sets/"//basis//".json", size(z), z, r, b, err, force_cart=cart)
      if (err%has_error()) error stop "check_hessian_rhf: the basis did not load"
      b%spherical = .not. cart
      call b%to_device()
      o%conv_energy = 1.0e-12_dp
      o%conv_density = 1.0e-10_dp
      o%conv_diis = 1.0e-10_dp
      o%eri_thresh = thresh
      o%max_iteration = 200
      call trc_scf_run(b, sum(z)/2, sum(z)/2, o, scf)
   end subroutine converge

   subroutine hessian(b, scf, thresh, o, h, hr, msg)
      type(trc_basis_t), intent(inout) :: b
      type(trc_scf_result_t), intent(in) :: scf
      real(dp), intent(in) :: thresh
      type(trc_hess_options_t), intent(in) :: o
      real(dp), allocatable, intent(out) :: h(:, :)
      type(trc_hess_result_t), intent(out) :: hr
      character(len=:), allocatable, intent(out) :: msg
      type(trc_linalg_t) :: la
      type(error_t) :: err
      type(trc_hess_options_t) :: opts
      character(len=8) :: env
      integer :: st, n
      opts = o
      opts%eri_thresh = thresh
      call get_environment_variable("TERCO_VERBOSE", env, status=st)
      opts%verbose = st == 0
      n = size(scf%eps, 1) - scf%n_lindep
      call la%init(b%nao)
      call trc_scf_hessian_rhf(b, la, nint(sum(b%at_z))/2, scf%cmo(:, 1:n, 1), scf%eps(1:n, 1), opts, hr, err)
      call la%release()
      msg = ""
      if (err%has_error()) msg = err%get_message()
      if (allocated(hr%hess)) h = hr%hess
   end subroutine hessian

end module check_hessian_rhf_suite

program check_hessian_rhf
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_hessian_rhf_suite, only: collect_hessian_rhf
   implicit none
   integer :: stat
   stat = 0
   ! Serial: every case runs its own SCF on the one device.
   call run_testsuite(collect_hessian_rhf, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_hessian_rhf
