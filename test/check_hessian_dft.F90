module check_hessian_dft_suite
   !!
   !! The analytic RKS and UKS Hessian (trc_scf_hess, trc_xc_hess) at terco's own converged
   !! orbitals, against pyscf's on the same grid (test/pyscf_refs/generate.py's
   !! gen_hessian_dft): for water, its cation and its triplet with one functional of each kind
   !! (LDA, GGA, meta-GGA, global hybrids of them, range-separated, VV10); and pyscf's gradient differences
   !! at a frozen grid where it has no Hessian, for H2+ (no beta electron) and H3 (UKS with VV10). Then the grid cut into
   !! small chunks and one atom at a time against the whole, and what is refused.
   !!
   !! `check_hessian_dft probe CASE` writes the case's molecule, grid, energy and Hessian for generate.py.
   !!
   !! Tolerance: 1e-8 Eh/Bohr^2; the worst element is printed on every run.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_matrix
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run, trc_grid_cache_t
   use trc_scf_hess, only: trc_hess_options_t, trc_hess_result_t, trc_hess_orbitals_t, trc_scf_hessian_ks
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name
   implicit none
   private
   public :: collect_hessian_dft, probe

   real(dp), parameter :: TOL = 1.0e-8_dp
   real(dp), parameter :: ANG = 1.0_dp/0.529177210903_dp

   type :: run_t
      !! One converged case, and what its Hessian needs.
      character(len=:), allocatable :: name
      integer :: na = 0, nb = 0
      type(trc_basis_t) :: b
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

   subroutine collect_hessian_dft(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("RKS: LDA", rks_lda), &
                  new_unittest("RKS: GGA", rks_gga), &
                  new_unittest("RKS: global hybrid GGA", rks_hybrid), &
                  new_unittest("RKS: meta-GGA", rks_mgga), &
                  new_unittest("RKS: hybrid meta-GGA", rks_hybrid_mgga), &
                  new_unittest("RKS: range-separated GGA with VV10", rks_vv10), &
                  new_unittest("RKS: range-separated meta-GGA with VV10", rks_mgga_vv10), &
                  new_unittest("UKS: LDA", uks_lda), &
                  new_unittest("UKS: GGA, spherical basis", uks_gga), &
                  new_unittest("UKS: meta-GGA", uks_mgga), &
                  new_unittest("UKS: hybrid meta-GGA", uks_hybrid_mgga), &
                  new_unittest("UKS: range-separated GGA", uks_rsh), &
                  new_unittest("UKS: range-separated GGA with VV10", uks_vv10), &
                  new_unittest("UKS: no beta electron", uks_no_beta), &
                  new_unittest("small chunks and one atom at a time", test_chunks), &
                  new_unittest("VV10 over more atoms than one group holds", test_vv10_groups), &
                  new_unittest("a double hybrid is refused", test_refusal) &
                  ]
   end subroutine collect_hessian_dft

   subroutine rks_lda(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water", "svwn")
   end subroutine rks_lda

   subroutine rks_gga(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water", "pbe")
   end subroutine rks_gga

   subroutine rks_hybrid(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water", "b3lyp")
   end subroutine rks_hybrid

   subroutine rks_mgga(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water", "r2scan")
   end subroutine rks_mgga

   subroutine rks_hybrid_mgga(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water", "m062x")
   end subroutine rks_hybrid_mgga

   subroutine rks_vv10(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water", "wb97x-v")
   end subroutine rks_vv10

   subroutine rks_mgga_vv10(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "water", "wb97m-v")
   end subroutine rks_mgga_vv10

   subroutine uks_lda(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "cation", "svwn")
   end subroutine uks_lda

   subroutine uks_gga(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "triplet", "pbe")
   end subroutine uks_gga

   subroutine uks_mgga(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "cation", "tpss")
   end subroutine uks_mgga

   subroutine uks_hybrid_mgga(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "cation", "m062x")
   end subroutine uks_hybrid_mgga

   subroutine uks_rsh(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "cation", "wb97x")
   end subroutine uks_rsh

   subroutine uks_vv10(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "h3", "wb97x-v")
   end subroutine uks_vv10

   subroutine uks_no_beta(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "h2p", "tpss")
   end subroutine uks_no_beta

   subroutine against_pyscf(error, system, functional)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: system, functional
      type(run_t) :: r
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: hr
      character(len=:), allocatable :: msg
      real(dp), allocatable :: href(:, :)
      real(dp) :: e_ref, worst
      integer :: u, n
      call converge(system, functional, r)
      call check(error, r%scf%converged, "the SCF did not converge")
      if (allocated(error)) return
      n = 3*r%b%natm
      allocate (href(n, n))
      call ref_require("hessian_dft_"//r%name//".ref", u)
      call ref_read_real(u, "E_SCF", e_ref)
      call ref_read_matrix(u, "HESS", n, n, href)
      call ref_close(u)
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

   subroutine test_chunks(error)
      type(error_type), allocatable, intent(out) :: error
      type(run_t) :: r
      type(trc_hess_result_t) :: whole, pieces
      type(trc_hess_options_t) :: o
      character(len=:), allocatable :: msg
      integer(c_int) :: st
      call converge("cation", "wb97m-v", r)
      o%conv_residual = 1.0e-8_dp
      call hessian(r, o, whole, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      o%atom_batch = 1
      o%cphf_batch = 2
      st = setenv("TRC_XC_HESS_TILE"//c_null_char, "300000"//c_null_char, 1_c_int)
      call hessian(r, o, pieces, msg)
      st = setenv("TRC_XC_HESS_TILE"//c_null_char, ""//c_null_char, 1_c_int)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      call check(error, all(abs(whole%hess - pieces%hess) < 1.0e-10_dp), "in pieces it differs by "// &
                 to_string(maxval(abs(whole%hess - pieces%hess)), "es10.2"))
      call finish(r)
   end subroutine test_chunks

   subroutine test_vv10_groups(error)
      !! VV10's derivatives go VV10_COLUMNS/3 = 4 atoms at a time: six atoms in one batch take a
      !! second group, one atom a batch never does.
      type(error_type), allocatable, intent(out) :: error
      type(run_t) :: r
      type(trc_hess_result_t) :: whole, single
      type(trc_hess_options_t) :: o
      character(len=:), allocatable :: msg
      call converge("waters", "wb97x-v", r)
      o%conv_residual = 1.0e-8_dp
      call hessian(r, o, whole, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      o%atom_batch = 1
      call hessian(r, o, single, msg)
      call check(error, len(msg) == 0, msg)
      if (allocated(error)) return
      call check(error, all(abs(whole%hess - single%hess) < 1.0e-10_dp), "one atom a batch differs by "// &
                 to_string(maxval(abs(whole%hess - single%hess)), "es10.2"))
      call finish(r)
   end subroutine test_vv10_groups

   subroutine test_refusal(error)
      type(error_type), allocatable, intent(out) :: error
      type(run_t) :: r
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: hr
      character(len=:), allocatable :: msg
      logical :: ok
      call converge("water", "svwn", r)
      ok = xc_functional_by_name("b2plyp", r%func)
      call hessian(r, defaults, hr, msg)
      call check(error, ok .and. index(msg, "double hybrid") > 0, "a double hybrid's Hessian was not refused: "//msg)
      if (allocated(error)) return
      call check(error, .not. allocated(hr%hess), "a refused Hessian returned numbers")
      call finish(r)
   end subroutine test_refusal

   subroutine converge(system, functional, r)
      character(len=*), intent(in) :: system, functional
      type(run_t), intent(out) :: r
      type(trc_scf_options_t) :: o
      type(error_t) :: err
      character(len=:), allocatable :: basis
      integer, allocatable :: z(:)
      real(dp), allocatable :: xyz(:, :)
      integer :: dev
      r%name = system//"_"//functional
      basis = "6-31gs"
      z = [8, 1, 1]
      xyz = reshape([0.04_dp, -0.03_dp, 0.1173_dp, 0.31_dp, 0.71_dp, -0.41_dp, -0.42_dp, -0.63_dp, -0.48_dp], [3, 3])*ANG
      r%na = 5
      r%nb = 5
      select case (system)
      case ("water")
         continue
      case ("waters")
         z = [z, z]
         xyz = reshape([xyz, xyz], [3, 6])
         xyz(1, 4:6) = xyz(1, 4:6) + 3.0_dp*ANG
         r%na = 10
         r%nb = 10
      case ("cation")
         r%nb = 4
      case ("triplet")
         r%na = 6
         r%nb = 4
         basis = "cc-pvdz"
      case ("h2p")
         r%na = 1
         r%nb = 0
         basis = "cc-pvdz"
         z = [1, 1]
         xyz = reshape([0.1_dp, -0.2_dp, 0.05_dp, 0.5_dp, 0.4_dp, 0.8_dp], [3, 2])*ANG
      case ("h3")
         r%na = 2
         r%nb = 1
         basis = "cc-pvdz"
         z = [1, 1, 1]
         xyz = reshape([0.1_dp, -0.2_dp, 0.05_dp, 0.5_dp, 0.4_dp, 0.8_dp, 1.4_dp, 0.9_dp, 0.6_dp], [3, 3])*ANG
      case default
         error stop "check_hessian_dft: no such system"
      end select
      if (.not. xc_functional_by_name(functional, r%func)) error stop "check_hessian_dft: no such functional"
      dev = trc_bind_device(0)
      call trc_basis_from_json("basis_sets/"//basis//".json", size(z), z, xyz, r%b, err, force_cart=basis == "6-31gs")
      if (err%has_error()) error stop "check_hessian_dft: the basis did not load"
      r%b%spherical = basis /= "6-31gs"
      call r%b%to_device()
      o%functional = functional
      o%unrestricted = r%na /= r%nb
      o%grid_level = 0
      o%nlc_grid_level = 0
      o%conv_energy = 1.0e-12_dp
      o%conv_diis = 1.0e-10_dp
      o%eri_thresh = 1.0e-13_dp
      o%max_iteration = 200
      call trc_scf_run(r%b, r%na, r%nb, o, r%scf, grid_cache=r%grids)
   end subroutine converge

   subroutine hessian(r, o, hr, msg)
      type(run_t), intent(inout) :: r
      type(trc_hess_options_t), intent(in) :: o
      type(trc_hess_result_t), intent(out) :: hr
      character(len=:), allocatable, intent(out) :: msg
      type(trc_linalg_t) :: la
      type(error_t) :: err
      type(trc_hess_options_t) :: opts
      type(trc_hess_orbitals_t) :: orbitals
      character(len=8) :: env
      integer :: n, st
      opts = o
      opts%eri_thresh = 1.0e-13_dp
      call get_environment_variable("TERCO_VERBOSE", env, status=st)
      opts%verbose = st == 0
      n = size(r%scf%eps, 1) - r%scf%n_lindep
      orbitals%nocc = [r%na, r%nb]
      if (r%na == r%nb) orbitals%nocc = [r%na]
      orbitals%c = r%scf%cmo(:, 1:n, :)
      orbitals%eps = r%scf%eps(1:n, :)
      call la%init(r%b%nao)
      call trc_scf_hessian_ks(r%b, la, orbitals, r%func, r%grids, opts, hr, err)
      call la%release()
      msg = ""
      if (err%has_error()) msg = err%get_message()
   end subroutine hessian

   subroutine finish(r)
      type(run_t), intent(inout) :: r
      call r%grids%release()
      call r%b%release()
   end subroutine finish

   subroutine probe(case_name)
      character(len=*), intent(in) :: case_name
      type(run_t) :: r
      type(trc_hess_options_t) :: defaults
      type(trc_hess_result_t) :: hr
      character(len=:), allocatable :: msg
      integer :: u, k
      k = index(case_name, "_")
      call converge(case_name(1:k - 1), case_name(k + 1:), r)
      open (newunit=u, file="hessian_dft_probe_"//case_name//".bin", access="stream", form="unformatted", status="replace")
      write (u) int(r%b%natm, int64), int(r%na, int64), int(r%nb, int64), merge(1_int64, 0_int64, r%b%spherical)
      write (u) nint(r%b%at_z, int64), r%b%at_r
      write (u) size(r%scf%grid_w, kind=int64), r%scf%grid_r, r%scf%grid_w
      if (allocated(r%scf%grid_w_nlc)) then
         write (u) size(r%scf%grid_w_nlc, kind=int64), r%scf%grid_r_nlc, r%scf%grid_w_nlc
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

end module check_hessian_dft_suite

program check_hessian_dft
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_hessian_dft_suite, only: collect_hessian_dft, probe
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
   call run_testsuite(collect_hessian_dft, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_hessian_dft
