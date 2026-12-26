module check_hessian_df_suite
   !!
   !! The analytic Hessian over a density-fitted (--df) reference (trc_scf_hess with
   !! trc_df_hess) at terco's own converged orbitals, against pyscf's density-fitted one with
   !! the same auxiliary basis and grid (test/pyscf_refs/generate.py's gen_hessian_df): water off
   !! every axis with Hartree-Fock, a GGA, a hybrid and a meta-GGA, Cartesian and spherical. Then
   !! small blocks and one atom at a time against the whole, the fit intact afterwards, the C ABI from a loose SCF, and
   !! what is refused.
   !!
   !! `check_hessian_df probe CASE` writes the case's molecule, grid, energy and Hessian for generate.py.
   !!
   !! Tolerance: 1e-8 Eh/Bohr^2; the worst element is printed on every run.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr, c_null_char
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_matrix
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_bind_device, trc_pairlist_t
   use trc_basis_json, only: trc_basis_from_json
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_jkfit_json, &
                               trc_set_df, trc_set_force_cartesian, trc_set_method, trc_set_convergence, &
                               trc_run_scf, trc_run_hessian, trc_hessian, trc_set_hessian_method, &
                               TRC_OK, TRC_HESSIAN_ANALYTIC
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run, trc_grid_cache_t
   use trc_scf_hess, only: trc_hess_options_t, trc_hess_result_t, trc_hess_fitted_t, trc_scf_hessian_fitted
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name
   implicit none
   private
   public :: collect_hessian_df, probe

   real(dp), parameter :: TOL = 1.0e-8_dp
   real(dp), parameter :: CAPI_TOL = 1.0e-7_dp
   !! From an SCF continued to a commutator of 1e-7.
   real(dp), parameter :: ANG = 1.0_dp/0.529177210903_dp
   real(dp), parameter :: XYZ(3, 3) = reshape([0.04_dp, -0.03_dp, 0.1173_dp, 0.31_dp, 0.71_dp, -0.41_dp, &
                                               -0.42_dp, -0.63_dp, -0.48_dp], [3, 3])*ANG
   integer, parameter :: Z(3) = [8, 1, 1]
   integer, parameter :: NOCC = 5
   character(len=*), parameter :: AUX_CART = "basis_sets/def2-svp-rifit.json"
   !! Cartesian, def2-universal-jkfit's metric has an eigenvalue of 1.5e-9. pyscf's Hessian leaves
   !! out those below 1e-7, which its gradient does not, and is 4e-5 from its own finite difference.
   character(len=*), parameter :: AUX_SPH = "basis_sets/def2-universal-jkfit.json"

   type :: run_t
      !! One converged case, and what its Hessian needs.
      character(len=:), allocatable :: name
      type(trc_basis_t) :: b, aux
      type(df_jk_t) :: dfjk
      type(trc_linalg_t) :: la
      type(trc_xc_functional_t) :: func
      type(trc_scf_result_t) :: scf
      type(trc_grid_cache_t) :: grids
   end type run_t

contains

   subroutine collect_hessian_df(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("RHF, Cartesian", rhf_cartesian), &
                  new_unittest("RHF, spherical", rhf_spherical), &
                  new_unittest("GGA, Cartesian", gga_cartesian), &
                  new_unittest("GGA, spherical", gga_spherical), &
                  new_unittest("hybrid GGA, spherical", hybrid_spherical), &
                  new_unittest("meta-GGA, Cartesian", mgga_cartesian), &
                  new_unittest("hybrid meta-GGA, spherical", hybrid_mgga), &
                  new_unittest("small blocks and one atom at a time", test_blocks), &
                  new_unittest("C ABI, from a loose SCF", test_capi), &
                  new_unittest("two spins, or another geometry's fit, are refused", test_refusal) &
                  ]
   end subroutine collect_hessian_df

   subroutine rhf_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "6-31gs_hf")
   end subroutine rhf_cartesian

   subroutine rhf_spherical(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "cc-pvdz_hf")
   end subroutine rhf_spherical

   subroutine gga_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "6-31gs_pbe")
   end subroutine gga_cartesian

   subroutine gga_spherical(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "cc-pvdz_pbe")
   end subroutine gga_spherical

   subroutine hybrid_spherical(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "cc-pvdz_b3lyp")
   end subroutine hybrid_spherical

   subroutine mgga_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "6-31gs_r2scan")
   end subroutine mgga_cartesian

   subroutine hybrid_mgga(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "cc-pvdz_m062x")
   end subroutine hybrid_mgga

   subroutine reference(case_name, e_ref, href)
      character(len=*), intent(in) :: case_name
      real(dp), intent(out) :: e_ref, href(9, 9)
      integer :: u
      call ref_require("hessian_df_"//case_name//".ref", u)
      call ref_read_real(u, "E_SCF", e_ref)
      call ref_read_matrix(u, "HESS", 9, 9, href)
      call ref_close(u)
   end subroutine reference

   subroutine against_pyscf(error, case_name)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: case_name
      type(run_t) :: r
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: hr
      character(len=:), allocatable :: msg
      real(dp) :: e_ref, href(9, 9), worst
      call converge(case_name, r)
      call check(error, r%scf%converged, "the SCF did not converge")
      if (allocated(error)) return
      call reference(case_name, e_ref, href)
      call check(error, abs(r%scf%energy - e_ref) < 1.0e-8_dp, "the energy is not pyscf's: "// &
                 to_string(abs(r%scf%energy - e_ref), "es10.2"))
      if (allocated(error)) return
      call hessian(r, defaults, hr, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      worst = maxval(abs(hr%hess - href))
      print '(a,es10.2,a,i0,a)', "  "//r%name//": worst |H - H_pyscf| ", worst, " Eh/Bohr^2, ", hr%max_iterations, &
         " CPHF iterations"
      call check(error, all(abs(hr%hess - href) < TOL), "Hessian vs pyscf, worst "//to_string(worst, "es10.2"))
      call finish(r)
   end subroutine against_pyscf

   subroutine test_blocks(error)
      type(error_type), allocatable, intent(out) :: error
      type(run_t) :: r
      type(trc_hess_result_t) :: whole, pieces
      type(trc_hess_options_t) :: o
      character(len=:), allocatable :: msg
      call converge("cc-pvdz_b3lyp", r)
      o%conv_residual = 1.0e-8_dp
      call hessian(r, o, whole, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      o%atom_batch = 1
      o%cphf_batch = 2
      o%df_aux_block = 7
      o%df_occ_block = 2
      call hessian(r, o, pieces, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      call check(error, all(abs(whole%hess - pieces%hess) < 1.0e-10_dp), "in pieces it differs by "// &
                 to_string(maxval(abs(whole%hess - pieces%hess)), "es10.2"))
      call finish(r)
   end subroutine test_blocks

   subroutine test_capi(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      real(c_double) :: hess(9, 9)
      real(dp) :: e_ref, href(9, 9)
      integer(c_int) :: st
      call reference("6-31gs_hf", e_ref, href)
      h = c_null_ptr
      st = trc_create(h)
      if (st == TRC_OK) st = trc_set_force_cartesian(h, 1_c_int)
      if (st == TRC_OK) st = trc_set_molecule(h, 3_c_int, real(Z, c_double), reshape(XYZ, [9]), 0_c_int, 1_c_int)
      if (st == TRC_OK) st = trc_set_basis_json(h, "basis_sets/6-31gs.json"//c_null_char)
      if (st == TRC_OK) st = trc_set_jkfit_json(h, AUX_CART//c_null_char)
      if (st == TRC_OK) st = trc_set_method(h, c_null_char, 1_c_int)
      if (st == TRC_OK) st = trc_set_df(h, 1_c_int)
      if (st == TRC_OK) st = trc_set_convergence(h, 1.0e-6_c_double, 1.0e-4_c_double, 100_c_int, 8_c_int)
      if (st == TRC_OK) st = trc_run_scf(h)
      if (st == TRC_OK) st = trc_set_hessian_method(h, TRC_HESSIAN_ANALYTIC)
      if (st == TRC_OK) st = trc_run_hessian(h)
      if (st == TRC_OK) st = trc_hessian(h, hess)
      call check(error, st == TRC_OK, "the C ABI returned "//to_string(int(st)))
      st = trc_destroy(h)
      if (allocated(error)) return
      print '(a,es10.2)', "  C ABI: worst |H - H_pyscf| ", maxval(abs(hess - href))
      call check(error, all(abs(hess - href) < CAPI_TOL), "the C ABI's Hessian differs by "// &
                 to_string(maxval(abs(hess - href)), "es10.2"))
   end subroutine test_capi

   subroutine test_refusal(error)
      type(error_type), allocatable, intent(out) :: error
      type(run_t) :: r
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: hr
      type(trc_hess_fitted_t) :: fitted
      type(error_t) :: err
      call converge("6-31gs_hf", r)
      fitted = reference_of(r)
      fitted%nocc = [NOCC, NOCC]
      call trc_scf_hessian_fitted(r%b, r%la, r%dfjk, fitted, r%grids, defaults, hr, err)
      call check(error, err%has_error() .and. .not. allocated(hr%hess), "two spins over a density fit were not refused")
      if (allocated(error)) return
      fitted = reference_of(r)
      fitted%aux%at_r(1, 1) = fitted%aux%at_r(1, 1) + 0.1_dp
      call trc_scf_hessian_fitted(r%b, r%la, r%dfjk, fitted, r%grids, defaults, hr, err)
      call check(error, err%has_error() .and. .not. allocated(hr%hess), &
                 "a fitting basis of another geometry was not refused")
      if (allocated(error)) return
      call finish(r)
   end subroutine test_refusal

   subroutine converge(case_name, r)
      !! CASE is BASIS_FUNCTIONAL.
      character(len=*), intent(in) :: case_name
      type(run_t), intent(inout) :: r
      type(trc_scf_options_t) :: o
      type(trc_pairlist_t) :: pl
      type(error_t) :: err
      character(len=:), allocatable :: basis, functional, aux
      logical :: cart
      integer :: k, dev
      r%name = case_name
      k = index(case_name, "_")
      basis = case_name(1:k - 1)
      functional = case_name(k + 1:)
      cart = basis == "6-31gs"
      aux = AUX_SPH
      if (cart) aux = AUX_CART
      dev = trc_bind_device(0)
      call trc_basis_from_json("basis_sets/"//basis//".json", 3, Z, XYZ, r%b, err, force_cart=cart)
      if (.not. err%has_error()) call trc_basis_from_json(aux, 3, Z, XYZ, r%aux, err, force_cart=cart)
      if (err%has_error()) error stop "check_hessian_df: the basis did not load"
      r%b%spherical = .not. cart
      r%aux%spherical = .not. cart
      call r%b%to_device()
      call r%aux%to_device()
      o%df = .true.
      if (functional /= "hf") then
         if (.not. xc_functional_by_name(functional, r%func)) error stop "check_hessian_df: no such functional"
         o%functional = functional
      end if
      o%grid_level = 0
      o%conv_energy = 1.0e-12_dp
      o%conv_diis = 1.0e-10_dp
      o%eri_thresh = 1.0e-13_dp
      o%max_iteration = 200
      call r%la%init(r%b%nao)
      call pl%build(r%b, o%eri_thresh)
      call pl%to_device()
      call r%dfjk%setup(r%b, r%aux, pl, r%la, err, nocc_hint=NOCC)
      if (err%has_error()) error stop "check_hessian_df: the density fit failed"
      call trc_scf_run(r%b, NOCC, NOCC, o, r%scf, la=r%la, scf_dfjk=r%dfjk, grid_cache=r%grids)
      call pl%release()
   end subroutine converge

   function reference_of(r) result(fitted)
      type(run_t), intent(in) :: r
      type(trc_hess_fitted_t) :: fitted
      integer :: n
      n = size(r%scf%eps, 1) - r%scf%n_lindep
      fitted%nocc = [NOCC]
      fitted%c = r%scf%cmo(:, 1:n, :)
      fitted%eps = r%scf%eps(1:n, :)
      fitted%func = r%func
      fitted%aux = r%aux
   end function reference_of

   subroutine hessian(r, o, hr, msg)
      type(run_t), intent(inout) :: r
      type(trc_hess_options_t), intent(in) :: o
      type(trc_hess_result_t), intent(out) :: hr
      character(len=:), allocatable, intent(out) :: msg
      type(error_t) :: err
      type(trc_hess_options_t) :: opts
      character(len=8) :: env
      integer :: st
      opts = o
      opts%eri_thresh = 1.0e-13_dp
      call get_environment_variable("TERCO_VERBOSE", env, status=st)
      opts%verbose = st == 0
      call trc_scf_hessian_fitted(r%b, r%la, r%dfjk, reference_of(r), r%grids, opts, hr, err)
      msg = ""
      if (err%has_error()) msg = err%get_message()
   end subroutine hessian

   subroutine finish(r)
      type(run_t), intent(inout) :: r
      call r%grids%release()
      call r%dfjk%release()
      call r%aux%release()
      call r%b%release()
      call r%la%release()
   end subroutine finish

   subroutine probe(case_name)
      character(len=*), intent(in) :: case_name
      type(run_t) :: r
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: hr
      character(len=:), allocatable :: msg
      integer :: u
      call converge(case_name, r)
      open (newunit=u, file="hessian_df_probe_"//case_name//".bin", access="stream", form="unformatted", status="replace")
      write (u) r%b%at_r
      if (r%func%nk > 0) then
         write (u) size(r%scf%grid_w, kind=int64), r%scf%grid_r, r%scf%grid_w
      else
         write (u) 0_int64
      end if
      call hessian(r, defaults, hr, msg)
      if (len(msg) > 0) print '(a)', "  "//case_name//": "//msg
      write (u) r%scf%energy
      if (allocated(hr%hess)) write (u) hr%hess
      close (u)
      call finish(r)
   end subroutine probe

end module check_hessian_df_suite

program check_hessian_df
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_hessian_df_suite, only: collect_hessian_df, probe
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
   call run_testsuite(collect_hessian_df, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_hessian_df
