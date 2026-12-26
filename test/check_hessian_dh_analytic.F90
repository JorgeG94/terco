module check_hessian_dh_analytic_suite
   !!
   !! The analytic Hessian of a double hybrid, E = E_KS + c E_RI-MP2 (trc_rimp2_hess over a
   !! Kohn-Sham reference), for water off every axis.
   !!
   !! Against pyscf on terco's grid, its points and weights fixed as in the Hessian: its analytic
   !! Kohn-Sham Hessian and second differences of its RI-MP2 energy over the Kohn-Sham orbitals
   !! (test/pyscf_refs/generate.py's gen_hessian_dh). The correlation part must also come out
   !! symmetric, its two indices going through different equations. Then a small atom batch and
   !! grid chunk against the whole; the C ABI from a loose SCF, for a double hybrid and for
   !! RI-MP2 over PBE; and what is refused.
   !!
   !! `check_hessian_dh_analytic probe CASE` writes the case's molecule and grid for generate.py.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_char, c_null_char
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_matrix
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_aux_json, &
                               trc_set_force_cartesian, trc_set_method, trc_set_convergence, trc_set_rimp2, &
                               trc_run_scf, trc_run_rimp2, trc_run_hessian, trc_hessian, trc_set_hessian_method, &
                               TRC_OK, TRC_ERR_UNSUPPORTED, TRC_HESSIAN_ANALYTIC
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   use trc_rimp2_hess, only: trc_rimp2_hessian, trc_rimp2_hess_options_t, trc_rimp2_hess_result_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run, trc_grid_cache_t
   use trc_scf_hess, only: trc_hess_orbitals_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name, xc_is_double_hybrid
   implicit none
   private
   public :: collect_hessian_dh_analytic, probe

   real(dp), parameter :: TOL = 1.0e-7_dp
   real(dp), parameter :: OXYGEN_TOL = 1.0e-6_dp
   !! The oxygen's own block, where the reference's differences are at their worst: as the step goes
   !! to zero they approach terco's value with its square, down to their noise of a few 1e-7.
   real(dp), parameter :: SYMMETRY_TOL = 1.0e-8_dp
   real(dp), parameter :: CAPI_TOL = 2.0e-6_dp
   !! The C ABI's Hessian continues a loose SCF only to a commutator of 1e-7.
   real(dp), parameter :: ANG = 1.0_dp/0.529177210903_dp
   real(dp), parameter :: XYZ(3, 3) = ANG*reshape([0.04_dp, -0.03_dp, 0.1173_dp, 0.31_dp, 0.71_dp, -0.41_dp, &
                                                   -0.42_dp, -0.63_dp, -0.48_dp], [3, 3])

   type :: run_t
      !! One converged case, and what its Hessian needs.
      character(len=:), allocatable :: name
      integer :: nfrozen = 0
      type(trc_basis_t) :: b, aux
      type(trc_xc_functional_t) :: func
      type(trc_scf_result_t) :: scf
      type(trc_grid_cache_t) :: grids
   end type run_t

   interface
      integer(c_int) function setenv(name, value, overwrite) bind(c, name="setenv")
         import :: c_int, c_char
         implicit none
         character(kind=c_char), intent(in) :: name(*), value(*)
         integer(c_int), value :: overwrite
      end function setenv
   end interface

contains

   subroutine collect_hessian_dh_analytic(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("B2PLYP, Cartesian, all electrons, vs pyscf", test_b2plyp), &
                  new_unittest("mPW2PLYP, spherical, frozen core, vs pyscf", test_mpw2plyp), &
                  new_unittest("RI-MP2 over PBE, vs pyscf", test_pbe), &
                  new_unittest("small batches and grid chunks give the same", test_batches), &
                  new_unittest("the C ABI from a loose SCF, B2PLYP, vs pyscf", test_capi_b2plyp), &
                  new_unittest("the C ABI from a loose SCF, RI-MP2 over PBE, vs pyscf", test_capi_pbe), &
                  new_unittest("what it does not cover is refused", test_refusals) &
                  ]
   end subroutine collect_hessian_dh_analytic

   subroutine test_b2plyp(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "b2plyp_6-31gs")
   end subroutine test_b2plyp

   subroutine test_mpw2plyp(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "mpw2plyp_cc-pvdz")
   end subroutine test_mpw2plyp

   subroutine test_pbe(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "pbe_6-31gs")
   end subroutine test_pbe

   subroutine against_pyscf(error, name)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: name
      type(run_t) :: r
      type(trc_rimp2_hess_options_t) :: defaults
      type(trc_rimp2_hess_result_t) :: res
      character(len=:), allocatable :: msg
      real(dp) :: href(9, 9), e_scf, e_corr, worst, oxygen
      integer :: u
      call converge(name, r)
      call check(error, r%scf%converged, "the SCF did not converge")
      if (allocated(error)) return
      call hessian(r, defaults, res, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      print '(a,es9.2)', "  "//name//": asymmetry ", res%asymmetry
      call check(error, res%asymmetry < SYMMETRY_TOL, "asymmetry "//to_string(res%asymmetry, "es9.2"))
      if (allocated(error)) return
      call ref_require("hessian_dh_"//name//".ref", u)
      call ref_read_real(u, "E_SCF", e_scf)
      call ref_read_real(u, "E_CORR", e_corr)
      call ref_read_matrix(u, "HESS", 9, 9, href)
      call ref_close(u)
      call check(error, abs(r%scf%energy - e_scf) < 1.0e-9_dp .and. abs(res%e_corr - e_corr) < 1.0e-9_dp, &
                 "the energies are not pyscf's: "//to_string(abs(r%scf%energy - e_scf), "es9.2")//" and "// &
                 to_string(abs(res%e_corr - e_corr), "es9.2"))
      if (allocated(error)) return
      oxygen = maxval(abs(res%hess(1:3, 1:3) - href(1:3, 1:3)))
      worst = max(maxval(abs(res%hess(4:9, :) - href(4:9, :))), maxval(abs(res%hess(:, 4:9) - href(:, 4:9))))
      print '(2(a,es9.2),a)', "  "//name//": worst |H - H_pyscf| ", worst, ", in the oxygen's block ", oxygen, " Eh/Bohr^2"
      call check(error, worst < TOL .and. oxygen < OXYGEN_TOL, "Hessian vs pyscf, worst "//to_string(worst, "es9.2")// &
                 ", in the oxygen's block "//to_string(oxygen, "es9.2"))
      call finish(r)
   end subroutine against_pyscf

   subroutine test_batches(error)
      type(error_type), allocatable, intent(out) :: error
      type(run_t) :: r
      type(trc_rimp2_hess_options_t) :: o
      type(trc_rimp2_hess_result_t) :: whole, split
      character(len=:), allocatable :: msg
      integer(c_int) :: st
      call converge("mpw2plyp_cc-pvdz", r)
      call hessian(r, o, whole, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      call check(error, whole%atom_batch, 3, "the default batch does not hold every atom")
      if (allocated(error)) return
      o%atom_batch = 1
      o%aux_block = 40
      o%group_size = 3
      st = setenv("TRC_XC_HESS_TILE"//c_null_char, "100000"//c_null_char, 1_c_int)
      call hessian(r, o, split, msg)
      st = setenv("TRC_XC_HESS_TILE"//c_null_char, ""//c_null_char, 1_c_int)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      call check(error, all(abs(whole%hess - split%hess) < 1.0e-10_dp), "in pieces it differs by "// &
                 to_string(maxval(abs(whole%hess - split%hess)), "es9.2"))
      call finish(r)
   end subroutine test_batches

   subroutine test_capi_b2plyp(error)
      type(error_type), allocatable, intent(out) :: error
      call through_the_c_abi(error, "b2plyp")
   end subroutine test_capi_b2plyp

   subroutine test_capi_pbe(error)
      type(error_type), allocatable, intent(out) :: error
      call through_the_c_abi(error, "pbe")
   end subroutine test_capi_pbe

   subroutine through_the_c_abi(error, functional)
      !! An SCF looser than the Hessian needs, which continues it.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: functional
      type(c_ptr) :: h
      integer(c_int) :: rc
      integer :: u
      real(c_double) :: ha(9, 9)
      real(dp) :: href(9, 9), e
      call ref_require("hessian_dh_"//functional//"_6-31gs.ref", u)
      call ref_read_real(u, "E_SCF", e)
      call ref_read_real(u, "E_CORR", e)
      call ref_read_matrix(u, "HESS", 9, 9, href)
      call ref_close(u)
      call context(h, functional, 1_c_int, rc)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_rimp2(h)
      if (rc == TRC_OK) rc = trc_run_hessian(h)
      if (rc == TRC_OK) rc = trc_hessian(h, ha)
      print '(a,es9.2)', "  "//functional//" from a loose SCF: worst |H - H_pyscf| ", maxval(abs(ha - href))
      call check(error, rc == TRC_OK .and. all(abs(ha - href) < CAPI_TOL), functional//": status "//to_string(int(rc))// &
                 ", worst "//to_string(real(maxval(abs(ha - href)), dp), "es9.2"))
      rc = trc_destroy(h)
   end subroutine through_the_c_abi

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: FUNCTIONAL(4) = [character(len=7) :: "b2plyp", "tpss", "wb97x", "b2plyp"]
      type(c_ptr) :: h
      integer(c_int) :: rc
      integer :: k
      do k = 1, size(FUNCTIONAL)
         ! The last one without its RI-MP2; the first over an open shell.
         call context(h, trim(FUNCTIONAL(k)), merge(3_c_int, 1_c_int, k == 1), rc)
         if (rc == TRC_OK) rc = trc_run_scf(h)
         if (rc == TRC_OK .and. k < 4) rc = trc_run_rimp2(h)
         call check(error, rc == TRC_OK, trim(FUNCTIONAL(k))//": the energy, status "//to_string(int(rc)))
         if (.not. allocated(error)) then
            rc = trc_run_hessian(h)
            call check(error, rc == TRC_ERR_UNSUPPORTED, "case "//to_string(k)//" must be refused, status "// &
                       to_string(int(rc)))
         end if
         rc = trc_destroy(h)
         if (allocated(error)) return
      end do
   end subroutine test_refusals

   subroutine context(h, functional, multiplicity, rc)
      type(c_ptr), intent(out) :: h
      character(len=*), intent(in) :: functional
      integer(c_int), intent(in) :: multiplicity
      integer(c_int), intent(out) :: rc
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, 3_c_int, [8.0_c_double, 1.0_c_double, 1.0_c_double], &
                                              real(reshape(XYZ, [9]), c_double), 0_c_int, multiplicity)
      if (rc == TRC_OK) rc = trc_set_force_cartesian(h, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, "basis_sets/6-31gs.json"//c_null_char)
      if (rc == TRC_OK) rc = trc_set_aux_json(h, "basis_sets/cc-pvdz-rifit.json"//c_null_char)
      if (rc == TRC_OK) rc = trc_set_method(h, functional//c_null_char, 0_c_int)
      if (rc == TRC_OK) rc = trc_set_rimp2(h, 0_c_int, 0_c_int)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-8_c_double, 1.0e-4_c_double, 200_c_int, 8_c_int)
      if (rc == TRC_OK) rc = trc_set_hessian_method(h, TRC_HESSIAN_ANALYTIC)
   end subroutine context

   subroutine converge(name, r)
      !! Water with NAME = functional_basis.
      character(len=*), intent(in) :: name
      type(run_t), intent(out) :: r
      type(trc_scf_options_t) :: o
      character(len=:), allocatable :: functional, basis
      integer :: k, dev
      k = index(name, "_")
      functional = name(:k - 1)
      basis = name(k + 1:)
      r%name = name
      r%nfrozen = merge(0, 1, basis == "6-31gs")
      if (.not. xc_functional_by_name(functional, r%func)) error stop "check_hessian_dh_analytic: no such functional"
      dev = trc_bind_device(0)
      call load(basis, basis == "6-31gs", r%b)
      call load(merge("cc-pvdz-rifit", "cc-pvtz-rifit", basis == "6-31gs"), basis == "6-31gs", r%aux)
      o%functional = functional
      o%grid_level = 0
      o%conv_energy = 1.0e-12_dp
      o%conv_diis = 1.0e-10_dp
      o%eri_thresh = 1.0e-13_dp
      o%max_iteration = 200
      call trc_scf_run(r%b, 5, 5, o, r%scf, grid_cache=r%grids)
   end subroutine converge

   subroutine load(name, cart, b)
      character(len=*), intent(in) :: name
      logical, intent(in) :: cart
      type(trc_basis_t), intent(out) :: b
      type(error_t) :: err
      call trc_basis_from_json("basis_sets/"//name//".json", 3, [8, 1, 1], XYZ, b, err, force_cart=cart)
      if (err%has_error()) error stop "check_hessian_dh_analytic: a basis did not load"
      b%spherical = .not. cart
      call b%to_device()
   end subroutine load

   subroutine hessian(r, o, res, msg)
      type(run_t), intent(inout) :: r
      type(trc_rimp2_hess_options_t), intent(in) :: o
      type(trc_rimp2_hess_result_t), intent(out) :: res
      character(len=:), allocatable, intent(out) :: msg
      type(trc_linalg_t) :: la
      type(trc_rimp2_hess_options_t) :: opts
      type(trc_hess_orbitals_t) :: orbitals
      type(error_t) :: err
      integer :: n
      opts = o
      opts%eri_thresh = 1.0e-13_dp
      opts%conv_residual = 1.0e-9_dp
      opts%nfrozen = r%nfrozen
      opts%func = r%func
      if (xc_is_double_hybrid(r%func)) opts%scale = r%func%pt2_cos
      n = size(r%scf%eps, 1) - r%scf%n_lindep
      orbitals%nocc = [5]
      orbitals%c = r%scf%cmo(:, 1:n, :)
      orbitals%eps = r%scf%eps(1:n, :)
      call la%init(r%b%nao)
      call trc_rimp2_hessian(r%b, r%aux, la, orbitals, opts, res, err, r%grids)
      call la%release()
      msg = ""
      if (err%has_error()) msg = err%get_message()
   end subroutine hessian

   subroutine finish(r)
      type(run_t), intent(inout) :: r
      call r%grids%release()
      call r%aux%release()
      call r%b%release()
   end subroutine finish

   subroutine probe(case_name)
      character(len=*), intent(in) :: case_name
      type(run_t) :: r
      type(trc_rimp2_hess_options_t) :: defaults
      type(trc_rimp2_hess_result_t) :: res
      character(len=:), allocatable :: msg
      integer :: u
      call converge(case_name, r)
      call hessian(r, defaults, res, msg)
      if (len(msg) > 0) error stop "check_hessian_dh_analytic: the probe has no Hessian"
      open (newunit=u, file="hessian_dh_probe_"//case_name//".bin", access="stream", form="unformatted", status="replace")
      write (u) int(r%b%natm, int64), int(r%nfrozen, int64), merge(1_int64, 0_int64, r%b%spherical)
      write (u) nint(r%b%at_z, int64), r%b%at_r
      write (u) size(r%scf%grid_w, kind=int64), r%scf%grid_r, r%scf%grid_w
      write (u) r%scf%energy, res%e_corr, res%hess
      close (u)
      call finish(r)
   end subroutine probe

end module check_hessian_dh_analytic_suite

program check_hessian_dh_analytic
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_hessian_dh_analytic_suite, only: collect_hessian_dh_analytic, probe
   implicit none
   character(len=64) :: arg
   integer :: stat
   if (command_argument_count() == 2) then
      call get_command_argument(2, arg)
      call probe(trim(arg))
      stop
   end if
   stat = 0
   ! Serial: every case runs its own SCF on the one device.
   call run_testsuite(collect_hessian_dh_analytic, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_hessian_dh_analytic
