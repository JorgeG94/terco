module check_hessian_ecp_suite
   !!
   !! The effective core potential's terms of the analytic Hessian (trc_ecp_hess).
   !!
   !! The integrals, along one direction in which every atom moves, on a synthetic density: the second
   !! derivatives against a five-point difference of trc_ecp_gradient, all components at once, and the
   !! derivative matrices against one of trc_ecp_matrix_cart. HI and an HI dimer (two ECP atoms, so
   !! that a centre term on the wrong one shows) in def2-SVP, and HI over ecp-f-test.json's f shells,
   !! which run the largest kernels in every build: the ECP's do not depend on TERCO_LMAX. Screened
   !! against unscreened, and in chunks, on three ECP atoms.
   !!
   !! Whole Hessians at terco's converged orbitals against pyscf's analytic ones (generate.py's
   !! gen_hessian_ecp): RHF of HI, Cartesian TeH2 and an HI dimer, UHF of the HI cation, and, where
   !! the build has f kernels, RHF of HI in def2-TZVP. Through the C ABI, against differences of the
   !! analytic gradient, what shares those terms: Kohn-Sham, density-fitted and RI-MP2.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr, c_null_char, c_char
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector, ref_read_matrix
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json, trc_basis_json_overrides
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_aux_json, &
                               trc_set_df, trc_set_jkfit_json, trc_set_method, trc_set_convergence, trc_set_rimp2, &
                               trc_run_scf, trc_run_rimp2, trc_run_hessian, trc_hessian, trc_set_hessian_method, &
                               TRC_OK, TRC_ERR_UNSUPPORTED, TRC_HESSIAN_FD, TRC_HESSIAN_ANALYTIC
   use trc_device_memory, only: device_memory_set_cap
   use trc_ecp, only: trc_ecp_gradient, trc_ecp_matrix_cart, trc_ecp_screen_stats_t
   use trc_ecp_hess, only: trc_ecp_hess_skeleton, trc_ecp_hess_matrices, trc_ecp_hess_refusal
   use trc_ecp_json, only: trc_ecp_from_json
   use trc_ecp_types, only: trc_ecp_t
   use trc_error, only: error_t
   use trc_hess_integrals, only: TRC_HESS_LMAX
   use trc_linalg, only: trc_linalg_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_scf_hess, only: trc_hess_options_t, trc_hess_result_t, trc_scf_hessian_rhf, &
                           trc_scf_hessian_uhf
   implicit none
   private
   public :: collect_hessian_ecp

   real(dp), parameter :: TOL = 1.0e-8_dp
   !! Whole Hessians, Eh/Bohr^2.
   real(dp), parameter :: INT_TOL = 1.0e-8_dp
   !! Against five-point differences, a sum over every atom's displacement.
   character(len=*), parameter :: SVP = "basis_sets/def2-svp.json"
   character(len=*), parameter :: TZVP = "../basis_sets/def2-tzvp.json"
   character(len=*), parameter :: F_TEST = "basis_sets/ecp-f-test.json"
   real(dp), parameter :: HI(3, 2) = reshape([0.1_dp, -0.2_dp, 0.0_dp, 0.3_dp, 0.2_dp, 3.04_dp], [3, 2])
   real(dp), parameter :: DIMER(3, 4) = reshape([0.1_dp, -0.2_dp, 0.0_dp, 0.3_dp, 0.2_dp, 3.04_dp, &
                                                 4.6_dp, 1.1_dp, 0.9_dp, 4.9_dp, 4.0_dp, 1.9_dp], [3, 4])

   interface
      function c_setenv(name, value, overwrite) bind(c, name="setenv") result(r)
         import :: c_int, c_char
         character(kind=c_char), intent(in) :: name(*), value(*)
         integer(c_int), value :: overwrite
         integer(c_int) :: r
      end function c_setenv
      function c_unsetenv(name) bind(c, name="unsetenv") result(r)
         import :: c_int, c_char
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int) :: r
      end function c_unsetenv
   end interface

contains

   subroutine collect_hessian_ecp(testsuite)
      !! No argument: the integrals and the Hessians against pyscf. `capi`: the C ABI's.
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      character(len=8) :: arg
      arg = ""
      if (command_argument_count() >= 1) call get_command_argument(1, arg)
      if (arg == "capi") then
         testsuite = [ &
                     new_unittest("RI-MP2 of HI vs differences of the gradient", test_capi_rimp2), &
                     new_unittest("density-fitted HF of HI vs differences of the gradient", test_capi_df), &
                     new_unittest("PBE of HI vs differences of the gradient", test_capi_pbe), &
                     new_unittest("B2PLYP of HI vs differences of the gradient", test_capi_dh) &
                     ]
      else
         testsuite = [ &
                     new_unittest("ECP derivatives of HI vs differences", test_ints_hi), &
                     new_unittest("ECP derivatives of an HI dimer vs differences", test_ints_dimer), &
                     new_unittest("ECP derivatives over f functions vs differences", test_ints_f), &
                     new_unittest("three ECP atoms: screened, chunked and refused", test_screen_chunk), &
                     new_unittest("g functions, and f with a g projector, are refused", test_refusals), &
                     new_unittest("RHF of HI vs pyscf", test_rhf_hi), &
                     new_unittest("RHF of TeH2, Cartesian, vs pyscf", test_rhf_teh2), &
                     new_unittest("RHF of an HI dimer vs pyscf", test_rhf_dimer), &
                     new_unittest("UHF of the HI cation vs pyscf", test_uhf_hi), &
                     new_unittest("RHF of HI/def2-TZVP (f) vs pyscf", test_rhf_f) &
                     ]
      end if
   end subroutine collect_hessian_ecp

   subroutine load(basis, z, r, cart, b, ecp)
      character(len=*), intent(in) :: basis
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: r(:, :)
      logical, intent(in) :: cart
      type(trc_basis_t), intent(out) :: b
      type(trc_ecp_t), intent(out) :: ecp
      type(error_t) :: err
      integer :: dev
      dev = trc_bind_device(0)
      call trc_ecp_from_json(basis, size(z), z, ecp, err)
      if (err%has_error()) error stop "check_hessian_ecp: the ECP did not load"
      call trc_basis_from_json(basis, size(z), z, r, b, err, force_cart=cart, &
                               overrides=trc_basis_json_overrides(charges=real(z - ecp%at_ncore, dp), allow_ecp=.true.))
      if (err%has_error()) error stop "check_hessian_ecp: the basis did not load"
      b%spherical = .not. cart
   end subroutine load

   subroutine synthetic_density(dens)
      !! Symmetric and nowhere special.
      real(dp), intent(out) :: dens(:, :)
      integer :: j, k
      do j = 1, size(dens, 2)
         do k = 1, size(dens, 1)
            dens(k, j) = cos(0.37_dp*real(k + j, dp))/(1.0_dp + 0.05_dp*real(abs(k - j), dp))
         end do
      end do
   end subroutine synthetic_density

   subroutine skeleton(b, ecp, dens, hess, err, screen, stats)
      !! H = h + h^T, on the host.
      type(trc_basis_t), intent(in) :: b
      type(trc_ecp_t), intent(in) :: ecp
      real(dp), intent(in) :: dens(:, :)
      real(dp), allocatable, intent(out) :: hess(:, :)
      type(error_t), intent(inout) :: err
      logical, intent(in), optional :: screen
      type(trc_ecp_screen_stats_t), intent(out), optional :: stats
      real(dp), allocatable :: half(:, :, :, :)
      integer :: n
      n = 3*b%natm
      allocate (half(3, b%natm, 3, b%natm), source=0.0_dp)
      !$acc enter data copyin(half, dens)
      call trc_ecp_hess_skeleton(b, ecp, dens, half, err, screen, stats)
      !$acc exit data copyout(half) delete(dens)
      hess = reshape(half, [n, n])
      hess = hess + transpose(hess)
   end subroutine skeleton

   subroutine test_ints_hi(error)
      type(error_type), allocatable, intent(out) :: error
      call ints_case(error, "HI", SVP, [1, 53], HI)
   end subroutine test_ints_hi

   subroutine test_ints_dimer(error)
      type(error_type), allocatable, intent(out) :: error
      call ints_case(error, "HI dimer", SVP, [1, 53, 1, 53], DIMER)
   end subroutine test_ints_dimer

   subroutine test_ints_f(error)
      type(error_type), allocatable, intent(out) :: error
      call ints_case(error, "HI, f shells", F_TEST, [1, 53], HI)
   end subroutine test_ints_f

   subroutine ints_case(error, name, basis, z, r)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: name, basis
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: r(:, :)
      integer, parameter :: STEP(4) = [1, -1, 2, -2]
      real(dp), parameter :: H = 2.0e-3_dp
      real(dp), parameter :: WEIGHT(4) = [8.0_dp, -8.0_dp, -1.0_dp, 1.0_dp]/(12.0_dp*H)
      type(trc_basis_t) :: b
      type(trc_ecp_t) :: ecp
      type(error_t) :: err
      real(dp), allocatable :: v(:, :), dens(:, :), hess(:, :), g(:, :), dg(:, :), u(:, :), du(:, :), ux(:, :), fx(:, :, :, :)
      integer, allocatable :: slot(:)
      real(dp) :: worst_h, worst_u
      integer :: nat, a, c, k
      nat = size(z)
      allocate (v(3, nat), g(3, nat), dg(3, nat))
      do a = 1, nat
         do c = 1, 3
            v(c, a) = cos(1.3_dp*real(c, dp) + 2.1_dp*real(a, dp))
         end do
      end do
      dg = 0.0_dp
      do k = 1, 4
         call load(basis, z, r + STEP(k)*H*v, .true., b, ecp)
         if (k == 1) then
            allocate (dens(b%nao, b%nao))
            allocate (du(b%nao, b%nao), source=0.0_dp)
            call synthetic_density(dens)
         end if
         g = 0.0_dp
         call trc_ecp_gradient(b, ecp, dens, g, err)
         dg = dg + WEIGHT(k)*g
         call trc_ecp_matrix_cart(b, ecp, u, err)
         du = du + WEIGHT(k)*u
         call b%release()
      end do
      call check(error,.not. err%has_error(), name//": the differences: "//err%get_message())
      if (allocated(error)) return

      call load(basis, z, r, .true., b, ecp)
      call skeleton(b, ecp, dens, hess, err)
      call check(error,.not. err%has_error(), name//": the second derivatives: "//err%get_message())
      if (allocated(error)) return
      worst_h = maxval(abs(matmul(hess, reshape(v, [3*nat])) - reshape(dg, [3*nat])))

      ! The atoms in two batches, the first of them the last atom's.
      allocate (ux(b%nao, b%nao), source=0.0_dp)
      do k = 1, 2
         slot = merge([(a, a=1, nat)], 0, [(a < nat, a=1, nat)])
         if (k == 1) slot = merge(1, 0, [(a == nat, a=1, nat)])
         allocate (fx(b%nao, b%nao, 3, maxval(slot)), source=0.0_dp)
         !$acc enter data copyin(fx)
         call trc_ecp_hess_matrices(b, ecp, slot, maxval(slot), fx, err)
         !$acc exit data copyout(fx)
         do a = 1, nat
            if (slot(a) == 0) cycle
            do c = 1, 3
               ux = ux + v(c, a)*(fx(:, :, c, slot(a)) + transpose(fx(:, :, c, slot(a))))
            end do
         end do
         deallocate (fx)
      end do
      call check(error,.not. err%has_error(), name//": the derivative matrices: "//err%get_message())
      if (allocated(error)) return
      worst_u = maxval(abs(ux - du))
      print '(a,es9.2,a,es9.2,a,es9.2,a,es9.2)', "  "//name//": H.v off by ", worst_h, " of ", maxval(abs(dg)), &
         ", dU by ", worst_u, " of ", maxval(abs(du))
      call check(error, maxval(abs(dg)) > 1.0e-2_dp .and. maxval(abs(du)) > 1.0e-3_dp, name//": the test is blind")
      if (allocated(error)) return
      call check(error, worst_h < INT_TOL, name//": second derivatives vs the difference, "//to_string(worst_h, "es10.2"))
      if (allocated(error)) return
      call check(error, worst_u < INT_TOL, name//": derivative matrices vs the difference, "//to_string(worst_u, "es10.2"))
      call b%release()
   end subroutine ints_case

   subroutine test_screen_chunk(error)
      !! HI, an iodine 9 Bohr off and another 60: tasks the screen drops, one ECP atom at a time, and a
      !! device memory that forces chunks and then refuses.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: Z(4) = [1, 53, 53, 53]
      real(dp), parameter :: R(3, 4) = reshape([HI(:, 1), HI(:, 2), 9.0_dp, 1.0_dp, 2.0_dp, 60.0_dp, 0.5_dp, 1.0_dp], [3, 4])
      type(trc_basis_t) :: b
      type(trc_ecp_t) :: ecp
      type(error_t) :: err
      type(trc_ecp_screen_stats_t) :: st, st_all, st_chunk, st_fit
      real(dp), allocatable :: dens(:, :), h(:, :), h_all(:, :), h_chunk(:, :), h_fit(:, :)
      real(dp) :: sum_rule
      integer(int64) :: cap
      integer :: rc, k, x
      call load(F_TEST, Z, R, .true., b, ecp)
      allocate (dens(b%nao, b%nao))
      call synthetic_density(dens)
      call skeleton(b, ecp, dens, h, err, stats=st)
      call skeleton(b, ecp, dens, h_all, err, screen=.false., stats=st_all)
      rc = int(c_setenv("TERCO_ECP_GRAD_ATOM_CHUNK"//c_null_char, "1"//c_null_char, 1_c_int))
      call skeleton(b, ecp, dens, h_chunk, err, stats=st_chunk)
      rc = int(c_unsetenv("TERCO_ECP_GRAD_ATOM_CHUNK"//c_null_char))
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      print '(a,i0,a,i0,a,es9.2,a,es9.2)', "  three I: kept ", st%nkept, " of ", st%ntask, " tasks, screening error ", &
         maxval(abs(h - h_all)), ", chunked against whole ", maxval(abs(h - h_chunk))
      call check(error, st_all%nkept == st_all%ntask, "unscreened, every task must run")
      if (allocated(error)) return
      call check(error, st%nkept < st%ntask, "the screen dropped nothing")
      if (allocated(error)) return
      call check(error, st_chunk%nchunk == 3, "one ECP atom at a time must be three chunks")
      if (allocated(error)) return
      call check(error, all(abs(h - h_all) < 1.0e-12_dp), "the screen moved the second derivatives")
      if (allocated(error)) return
      call check(error, all(abs(h - h_chunk) < 1.0e-12_dp), "the chunks moved the second derivatives")
      if (allocated(error)) return
      sum_rule = 0.0_dp
      do k = 1, size(h, 2)
         do x = 1, 3
            sum_rule = max(sum_rule, abs(sum(h(x::3, k))))
         end do
      end do
      call check(error, sum_rule < 1.0e-10_dp, "translational sum rule, "//to_string(sum_rule, "es10.2"))
      if (allocated(error)) return

      ! The reserve and a little: with nothing else free, one atom does not fit.
      cap = 1024_int64**3 + 1024_int64**2
      call device_memory_set_cap(cap)
      call skeleton(b, ecp, dens, h_fit, err)
      call device_memory_set_cap(0_int64)
      call check(error, err%has_error(), "a device without room for one ECP atom must be refused")
      if (allocated(error)) return
      call err%clear()
      do k = 1, 20
         cap = 1024_int64**3 + k*1024_int64**2
         call device_memory_set_cap(cap)
         call err%clear()
         call skeleton(b, ecp, dens, h_fit, err, stats=st_fit)
         if (.not. err%has_error()) exit
      end do
      call device_memory_set_cap(0_int64)
      call check(error,.not. err%has_error(), "20 MB beside the reserve: "//err%get_message())
      if (allocated(error)) return
      print '(a,i0,a,i0,a)', "  three I with ", k, " MB beside the reserve: ", st_fit%nchunk, " chunks"
      call check(error, st_fit%nchunk > 1, "the least memory that is not refused must force chunks")
      if (allocated(error)) return
      call check(error, all(abs(h - h_fit) < 1.0e-12_dp), "a small device moved the second derivatives")
      call b%release()
   end subroutine test_screen_chunk

   subroutine test_refusals(error)
      !! CeH: g functions in def2-SVP; and in ecp-f-test.json f ones with a projected l = 4, past the
      !! angular tables for the twice raised shell. Both must refuse and add nothing.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: CEH(3, 2) = reshape([0.2_dp, -0.1_dp, 0.1_dp, 1.9_dp, 1.3_dp, 3.2_dp], [3, 2])
      type(trc_basis_t) :: b
      type(trc_ecp_t) :: ecp
      type(error_t) :: err
      real(dp), allocatable :: dens(:, :), h(:, :)
      call load(F_TEST, [58, 1], CEH, .true., b, ecp)
      b%sh_l(b%nshell) = 3
      call check(error, len(trc_ecp_hess_refusal(b, ecp)) > 0, "f functions with a g projector must be refused")
      if (allocated(error)) return
      allocate (dens(b%nao, b%nao))
      call synthetic_density(dens)
      call skeleton(b, ecp, dens, h, err)
      call check(error, err%has_error() .and. all(h == 0.0_dp), "a refused ECP must be an error and add nothing")
      if (allocated(error)) return
      b%sh_l(b%nshell) = 4
      call check(error, index(trc_ecp_hess_refusal(b, ecp), "up to f") > 0, "g functions must be refused")
      call b%release()
   end subroutine test_refusals

   subroutine test_rhf_hi(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "hi_def2-svp", SVP, .false.)
   end subroutine test_rhf_hi

   subroutine test_rhf_teh2(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "teh2_def2-svp", SVP, .true.)
   end subroutine test_rhf_teh2

   subroutine test_rhf_dimer(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "hi_dimer_def2-svp", SVP, .false.)
   end subroutine test_rhf_dimer

   subroutine test_uhf_hi(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "hi_cation_def2-svp", SVP, .false.)
   end subroutine test_uhf_hi

   subroutine test_rhf_f(error)
      type(error_type), allocatable, intent(out) :: error
      if (TRC_HESS_LMAX < 3) then
         call skip_test(error, "this build has no f Hessian kernels")
         return
      end if
      call against_pyscf(error, "hi_def2-tzvp", TZVP, .false.)
   end subroutine test_rhf_f

   subroutine against_pyscf(error, case_name, basis, cart)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: case_name, basis
      logical, intent(in) :: cart
      real(dp), allocatable :: zr(:), r(:, :), href(:, :)
      real(dp) :: e_ref, worst
      type(trc_basis_t) :: b
      type(trc_ecp_t) :: ecp
      type(trc_linalg_t) :: la
      type(trc_scf_options_t) :: o
      type(trc_scf_result_t) :: scf
      type(trc_hess_options_t) :: opts
      type(trc_hess_result_t) :: hr
      type(error_t) :: err
      integer :: u, natm, na, nb, n
      call ref_require("hessian_ecp_"//case_name//".ref", u)
      call ref_read_int(u, "NAT", natm)
      allocate (zr(natm), r(3, natm), href(3*natm, 3*natm))
      call ref_read_vector(u, "Z", natm, zr)
      call ref_read_matrix(u, "COORDS", 3, natm, r)
      call ref_read_int(u, "NALPHA", na)
      call ref_read_int(u, "NBETA", nb)
      call ref_read_real(u, "E_SCF", e_ref)
      call ref_read_matrix(u, "HESS", 3*natm, 3*natm, href)
      call ref_close(u)
      call load(basis, nint(zr), r, cart, b, ecp)
      call b%to_device()
      o%conv_energy = 1.0e-12_dp
      o%conv_density = 1.0e-10_dp
      o%conv_diis = 1.0e-10_dp
      o%eri_thresh = 1.0e-13_dp
      o%max_iteration = 200
      call trc_scf_run(b, na, nb, o, scf, ecp=ecp)
      call check(error, scf%converged .and. abs(scf%energy - e_ref) < 1.0e-9_dp, "E_SCF is not pyscf's: "// &
                 to_string(abs(scf%energy - e_ref), "es10.2"))
      if (allocated(error)) return
      opts%eri_thresh = o%eri_thresh
      opts%ecp = ecp
      n = size(scf%eps, 1) - scf%n_lindep
      call la%init(b%nao)
      if (na == nb) then
         call trc_scf_hessian_rhf(b, la, na, scf%cmo(:, 1:n, 1), scf%eps(1:n, 1), opts, hr, err)
      else
         call trc_scf_hessian_uhf(b, la, [na, nb], scf%cmo(:, 1:n, :), scf%eps(1:n, :), opts, hr, err)
      end if
      call la%release()
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      worst = maxval(abs(hr%hess - href))
      print '(a,es10.2,a,i0,a)', "  "//case_name//": worst |H - H_pyscf| ", worst, " Eh/Bohr^2, ", &
         hr%max_iterations, " CPHF iterations"
      call check(error, all(abs(hr%hess - href) < TOL), "Hessian vs pyscf, worst "//to_string(worst, "es10.2"))
      call b%release()
   end subroutine against_pyscf

   subroutine test_capi_rimp2(error)
      type(error_type), allocatable, intent(out) :: error
      call against_differences(error, "", .true., .false., 2.0e-5_dp)
   end subroutine test_capi_rimp2

   subroutine test_capi_df(error)
      type(error_type), allocatable, intent(out) :: error
      call against_differences(error, "", .false., .true., 2.0e-5_dp)
   end subroutine test_capi_df

   subroutine test_capi_pbe(error)
      type(error_type), allocatable, intent(out) :: error
      call against_differences(error, "pbe", .false., .false., 1.0e-4_dp)
   end subroutine test_capi_pbe

   subroutine test_capi_dh(error)
      type(error_type), allocatable, intent(out) :: error
      call against_differences(error, "b2plyp", .true., .false., 1.0e-4_dp)
   end subroutine test_capi_dh

   subroutine against_differences(error, functional, rimp2, fitted, tolerance)
      !! HI/def2-SVP both ways, every element for a method without a grid. The differences move the
      !! grid and the analytic Hessian does not, which shows in the iodine's own block (0.09 for PBE,
      !! where its core leaves the grid's shells): with a functional, the hydrogen's rows.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: functional
      logical, intent(in) :: rimp2, fitted
      real(dp), intent(in) :: tolerance
      type(c_ptr) :: h
      integer(c_int) :: rc
      real(c_double) :: ha(6, 6), hf(6, 6)
      integer :: n
      ha = 0.0_c_double
      hf = 1.0_c_double
      h = c_null_ptr
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, 2_c_int, [1.0_c_double, 53.0_c_double], &
                                              reshape(real(HI, c_double), [6]), 0_c_int, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, SVP//c_null_char)
      if (rc == TRC_OK .and. rimp2) rc = trc_set_aux_json(h, "basis_sets/def2-svp-rifit.json"//c_null_char)
      if (rc == TRC_OK) rc = trc_set_method(h, functional//c_null_char, 3_c_int)
      if (rc == TRC_OK .and. rimp2) rc = trc_set_rimp2(h, 0_c_int, 0_c_int)
      if (rc == TRC_OK .and. fitted) rc = trc_set_jkfit_json(h, "basis_sets/def2-svp-rifit.json"//c_null_char)
      if (rc == TRC_OK .and. fitted) rc = trc_set_df(h, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-11_c_double, 1.0e-9_c_double, 200_c_int, 8_c_int)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK .and. rimp2) rc = trc_run_rimp2(h)
      if (rc == TRC_OK) rc = trc_set_hessian_method(h, TRC_HESSIAN_ANALYTIC)
      if (rc == TRC_OK) rc = trc_run_hessian(h)
      if (rc == TRC_OK) rc = trc_hessian(h, ha)
      call check(error, rc == TRC_OK, "the analytic Hessian: status "//to_string(int(rc)))
      if (allocated(error)) return
      rc = trc_set_hessian_method(h, TRC_HESSIAN_FD)
      if (rc == TRC_OK) rc = trc_run_hessian(h)
      if (rc == TRC_OK) rc = trc_hessian(h, hf)
      call check(error, rc == TRC_OK, "the finite-difference Hessian: status "//to_string(int(rc)))
      if (allocated(error)) return
      n = merge(6, 3, len(functional) == 0)
      print '(a,es10.2)', "  worst |analytic - difference| ", maxval(abs(ha(:, :n) - hf(:, :n)))
      call check(error, all(abs(ha(:, :n) - hf(:, :n)) < tolerance), "analytic vs differences, worst "// &
                 to_string(real(maxval(abs(ha(:, :n) - hf(:, :n))), dp), "es10.2"))
      rc = trc_destroy(h)
   end subroutine against_differences

end module check_hessian_ecp_suite

program check_hessian_ecp
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_hessian_ecp_suite, only: collect_hessian_ecp
   implicit none
   integer :: stat
   stat = 0
   ! Serial: every case runs its own SCF on the one device.
   call run_testsuite(collect_hessian_ecp, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_hessian_ecp
