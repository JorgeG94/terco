module check_tddft_triplet_suite
   !!
   !! Triplet TDA and full-RPA excitation energies of a closed-shell RHF/RKS reference
   !! (`trc_tddft_run_options_t%spin`), over exact integrals and over a density-fitted reference:
   !!  1. the lowest three triplet roots of the four routes (TDA, RPA; four-centre, fitted) against the dense
   !!     eigenvalues of pyscf's `singlet=False` response matrix on terco's own grid (generate.py,
   !!     `tddft_triplet_*` cases);
   !!  2. their oscillator strengths and transition dipoles are exactly zero;
   !!  3. both manifolds in one call: the roots of the two separate solves merged in ascending order, each with
   !!     its spin and strength;
   !!  4. the triplet kernel by itself: the response of the alpha potential to a spin polarisation m is
   !!     f_xc^T m, so the action of `trc_xc_fxc_rks_apply` on a triplet cache must equal a central difference
   !!     of the UNRESTRICTED potential, (V_a - V_b)/2 at D_a = (D + s M)/2, D_b = (D - s M)/2;
   !!  5. a triplet-unstable reference is an error that names it: H2 at 1.5 angstrom (past the Coulson-Fischer
   !!     point) for the RPA, whose TDA roots are still positive, and at 2.5 angstrom for the TDA, while the
   !!     singlet solve of both references succeeds;
   !!  6. gradients of a triplet or of both manifolds are refused by name.
   !! Mode "anchors" runs 1-3 (and 4 for a functional), mode "extras" runs 5-6.
   !!
   !! Arguments: xyz basis.json aux.json molname space(cart|sph) funcname probe.bin [mode]. Run from test/.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_linalg, only: trc_linalg_t
   use trc_error, only: error_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_scf_df, only: df_jk_t
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name
   use trc_xc, only: trc_xc_fxc_cache_t, trc_xc_fxc_rks_apply, trc_xc_uks, trc_xc_result_t
   use trc_tddft_run, only: trc_tddft_run_options_t, trc_tddft_run_result_t, trc_tddft_run_solve, &
                            trc_tddft_run_solve_fitted, trc_tddft_run_gradient, TDDFT_SPIN_SINGLET, &
                            TDDFT_SPIN_TRIPLET, TDDFT_SPIN_BOTH
   use trc_test_basis, only: read_xyz
   use trc_basis_json, only: trc_basis_from_json
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_vector
   implicit none
   private
   public :: collect_check_tddft_triplet
   public :: xyz_arg, basis_arg, aux_arg, molname_arg, space_arg, funcname_arg, probe_arg, mode_arg

   real(dp), parameter :: TOL_OMEGA = 1.0e-8_dp
   !! Against pyscf's dense eigenvalues; measured 9e-10 at most (formaldehyde HF, RPA).
   real(dp), parameter :: TOL_MERGE = 1.0e-10_dp
   real(dp), parameter :: ANGSTROM = 1.0_dp/0.529177210903_dp
   real(dp), parameter :: THRESH = 1.0e-12_dp
   integer, parameter :: NROOTS = 3
   integer, parameter :: NROUTE = 4
   character(len=12), parameter :: ROUTE(NROUTE) = [character(len=12) :: "OMEGA_TDA", "OMEGA_RPA", "OMEGA_TDA_DF", &
                                                    "OMEGA_RPA_DF"]

   character(len=256) :: xyz_arg = "water.xyz"
   character(len=256) :: basis_arg = "basis_sets/6-31gs.json"
   character(len=256) :: aux_arg = "basis_sets/def2-universal-jkfit.json"
   character(len=16) :: molname_arg = "water"
   character(len=16) :: space_arg = "cart"
   character(len=16) :: funcname_arg = "hf"
   character(len=256) :: probe_arg = "tddft_triplet_probe.bin"
   character(len=16) :: mode_arg = "anchors"

   type :: fixture_t
      logical :: ready = .false.
      logical :: solved = .false.
      integer :: nocc = 0, natm = 0
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_linalg_t) :: la
      type(df_jk_t) :: dfjk
      type(trc_scf_options_t) :: sopts, dopts
      type(trc_scf_result_t) :: scf, dscf
      type(trc_tddft_run_result_t) :: roots(NROUTE)
   end type fixture_t

   type(fixture_t), save :: fx

contains

   subroutine collect_check_tddft_triplet(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      if (trim(mode_arg) == "extras") then
         testsuite = [ &
                     new_unittest("a triplet-unstable reference is named", test_unstable), &
                     new_unittest("triplet gradients are refused", test_gradient_refused), &
                     new_unittest("release", test_release) &
                     ]
      else if (trim(funcname_arg) == "hf") then
         testsuite = [ &
                     new_unittest("triplet roots vs pyscf", test_roots), &
                     new_unittest("both manifolds in one call", test_both), &
                     new_unittest("release", test_release) &
                     ]
      else
         testsuite = [ &
                     new_unittest("triplet kernel vs differences of the UKS potential", test_kernel), &
                     new_unittest("triplet roots vs pyscf", test_roots), &
                     new_unittest("both manifolds in one call", test_both), &
                     new_unittest("release", test_release) &
                     ]
      end if
   end subroutine collect_check_tddft_triplet

   subroutine scf_settings(sopts, df)
      type(trc_scf_options_t), intent(inout) :: sopts
      logical, intent(in) :: df
      sopts%conv_energy = 1.0e-12_dp
      sopts%conv_density = 1.0e-10_dp
      sopts%conv_diis = 1.0e-11_dp
      sopts%max_iteration = 200
      sopts%grid_level = 3
      sopts%df = df
      if (trim(funcname_arg) /= "hf") sopts%functional = trim(funcname_arg)
   end subroutine scf_settings

   subroutine solve_route(k, spin, res)
      !! Route `k` of ROUTE: odd the TDA, even the RPA; 3 and 4 over the fit.
      integer, intent(in) :: k, spin
      type(trc_tddft_run_result_t), intent(inout) :: res
      type(trc_tddft_run_options_t) :: o
      o%nroots = NROOTS
      o%conv_tol = 1.0e-10_dp
      o%tda = mod(k, 2) == 1
      o%spin = spin
      if (k > 2) then
         call trc_tddft_run_solve_fitted(fx%bas, fx%la, fx%dscf, fx%nocc, fx%dopts, o, res, fx%dfjk)
      else
         call trc_tddft_run_solve(fx%bas, fx%la, fx%scf, fx%nocc, fx%sopts, o, res)
      end if
   end subroutine solve_route

   subroutine fixture_build(error)
      !! The bases, the fit, an exact and a fitted SCF and the four triplet solves.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: at_r(:, :)
      integer, allocatable :: zint(:)
      logical :: cart
      integer :: dev, k

      if (fx%solved) return
      call check(error, .not. fx%ready, "fixture setup failed in an earlier test; nothing to compare")
      if (allocated(error)) return
      cart = trim(space_arg) == "cart"
      dev = trc_bind_device(0)
      call read_xyz(trim(xyz_arg), fx%natm, zint, at_r)
      call trc_basis_from_json(trim(basis_arg), fx%natm, zint, at_r, fx%bas, err, force_cart=cart)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call trc_basis_from_json(trim(aux_arg), fx%natm, zint, at_r, fx%aux, err, force_cart=cart)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call fx%bas%to_device()
      call fx%aux%to_device()
      call fx%pl%build(fx%bas, THRESH)
      call fx%pl%to_device()
      call fx%la%init(fx%bas%nao)
      fx%nocc = nint(sum(real(zint, dp)))/2
      call fx%dfjk%setup(fx%bas, fx%aux, fx%pl, fx%la, err, nocc_hint=fx%nocc)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      fx%ready = .true.
      call scf_settings(fx%sopts, .false.)
      call scf_settings(fx%dopts, .true.)
      call trc_scf_run(fx%bas, fx%nocc, fx%nocc, fx%sopts, fx%scf, la=fx%la)
      call check(error, fx%scf%converged, "the SCF did not converge")
      if (allocated(error)) return
      call trc_scf_run(fx%bas, fx%nocc, fx%nocc, fx%dopts, fx%dscf, la=fx%la, scf_dfjk=fx%dfjk)
      call check(error, fx%dscf%converged, "the fitted SCF did not converge")
      if (allocated(error)) return
      do k = 1, NROUTE
         call solve_route(k, TDDFT_SPIN_TRIPLET, fx%roots(k))
         call check(error, fx%roots(k)%converged, trim(ROUTE(k))//" solve failed: "//fx%roots(k)%err%get_message())
         if (allocated(error)) return
      end do
      fx%solved = .true.
      call write_probe()
   end subroutine fixture_build

   subroutine write_probe()
      !! Terco's numbers and its grid, for generate.py's tddft_triplet cases.
      integer :: unit, k
      open (newunit=unit, file=trim(probe_arg), access="stream", form="unformatted", status="replace")
      write (unit) int(merge(fx%bas%nao_sph, fx%bas%nao, fx%bas%spherical), int64), int(fx%natm, int64), &
         int(fx%nocc, int64), int(NROOTS, int64)
      write (unit) molname_arg, space_arg, funcname_arg
      write (unit) fx%scf%energy, fx%dscf%energy
      do k = 1, NROUTE
         write (unit) fx%roots(k)%omega
      end do
      if (allocated(fx%scf%grid_w)) then
         write (unit) int(size(fx%scf%grid_w), int64)
         write (unit) fx%scf%grid_r, fx%scf%grid_w
      else
         write (unit) 0_int64
      end if
      close (unit)
   end subroutine write_probe

   subroutine test_roots(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: om_ref(NROOTS, NROUTE), e_ref, e_ref_df, d
      integer :: u, k

      call fixture_build(error)
      if (allocated(error)) return
      call ref_require("tddft_triplet_"//trim(molname_arg)//"_"//trim(space_arg)//"_"//trim(funcname_arg)//".ref", u)
      call ref_read_real(u, "E_SCF", e_ref)
      call ref_read_real(u, "E_SCF_DF", e_ref_df)
      do k = 1, NROUTE
         call ref_read_vector(u, trim(ROUTE(k)), NROOTS, om_ref(:, k))
      end do
      call ref_close(u)
      call check(error, abs(fx%scf%energy - e_ref) < 1.0e-8_dp, "E_SCF vs pyscf, "// &
                 to_string(abs(fx%scf%energy - e_ref), "es10.2"))
      if (allocated(error)) return
      call check(error, abs(fx%dscf%energy - e_ref_df) < 1.0e-8_dp, "fitted E_SCF vs pyscf, "// &
                 to_string(abs(fx%dscf%energy - e_ref_df), "es10.2"))
      if (allocated(error)) return
      do k = 1, NROUTE
         d = maxval(abs(fx%roots(k)%omega - om_ref(:, k)))
         call global_logger%info("triplet "//trim(molname_arg)//"/"//trim(space_arg)//"/"//trim(funcname_arg)//" "// &
                                 trim(ROUTE(k))//": max|d omega| "//to_string(d, "es10.2"))
         call check(error, d < TOL_OMEGA, trim(ROUTE(k))//" vs pyscf, "//to_string(d, "es10.2"))
         if (allocated(error)) return
         call check(error, all(fx%roots(k)%spin == TDDFT_SPIN_TRIPLET), "the roots must be labelled triplets")
         if (allocated(error)) return
         call check(error, all(fx%roots(k)%osc == 0.0_dp) .and. all(fx%roots(k)%tdip == 0.0_dp), &
                    "a triplet has no transition dipole")
         if (allocated(error)) return
      end do
   end subroutine test_roots

   subroutine test_both(error)
      !! One call for both manifolds against the two separate solves, for the four-centre RPA and the fitted TDA.
      type(error_type), allocatable, intent(out) :: error
      type(trc_tddft_run_result_t) :: s, both
      integer, parameter :: ROUTES(2) = [2, 3]
      integer :: m, k, n, is, it

      call fixture_build(error)
      if (allocated(error)) return
      do m = 1, size(ROUTES)
         k = ROUTES(m)
         call solve_route(k, TDDFT_SPIN_SINGLET, s)
         call check(error, s%converged, "the singlet solve failed: "//s%err%get_message())
         if (allocated(error)) return
         call solve_route(k, TDDFT_SPIN_BOTH, both)
         call check(error, both%converged, "the solve of both failed: "//both%err%get_message())
         if (allocated(error)) return
         call check(error, both%nroots == 2*NROOTS .and. size(both%omega) == 2*NROOTS, "both: twice the roots")
         if (allocated(error)) return
         call check(error, all(both%omega(2:) >= both%omega(:2*NROOTS - 1)), "both: the roots must ascend")
         if (allocated(error)) return
         is = 0
         it = 0
         do n = 1, 2*NROOTS
            if (both%spin(n) == TDDFT_SPIN_SINGLET) then
               is = is + 1
               if (is > NROOTS) exit
               call check(error, abs(both%omega(n) - s%omega(is)) < TOL_MERGE .and. &
                          abs(both%osc(n) - s%osc(is)) < 1.0e-8_dp .and. both%hole(n) == s%hole(is), &
                          "both: singlet "//to_string(is)//" differs from the singlet solve's")
            else
               it = it + 1
               if (it > NROOTS) exit
               call check(error, abs(both%omega(n) - fx%roots(k)%omega(it)) < TOL_MERGE .and. both%osc(n) == 0.0_dp, &
                          "both: triplet "//to_string(it)//" differs from the triplet solve's")
            end if
            if (allocated(error)) return
         end do
         call check(error, is == NROOTS .and. it == NROOTS, "both: "//to_string(is)//" singlets and "//to_string(it)//" triplets")
         if (allocated(error)) return
      end do
   end subroutine test_both

   subroutine test_kernel(error)
      !! f_xc^T m against the central difference of (V_a - V_b)/2, m a symmetric perturbation built from the
      !! density itself with a sign pattern, so that it is localised where D is and has no spatial symmetry.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: H = 1.0e-3_dp, TOL_FD = 1.0e-5_dp, SGN(2) = [1.0_dp, -1.0_dp]
      type(trc_xc_functional_t) :: func
      type(trc_xc_grid_t) :: xg
      type(trc_xc_fxc_cache_t) :: cache
      type(trc_xc_result_t) :: xres
      real(dp), allocatable :: d(:, :), m(:, :), dab(:, :, :), vab(:, :, :), vd(:, :), vt(:, :)
      real(dp) :: diff, big
      integer :: n, i, j, k

      call fixture_build(error)
      if (allocated(error)) return
      if (fx%bas%spherical) return   ! the kernels are Cartesian; the Cartesian programs run this
      call check(error, xc_functional_by_name(trim(funcname_arg), func), "no functional "//trim(funcname_arg))
      if (allocated(error)) return
      call xg%build(size(fx%scf%grid_w), fx%scf%grid_r, fx%scf%grid_w, fx%bas)
      call xg%to_device()
      n = fx%bas%nao
      d = fx%scf%dmat(:, :, 1)
      allocate (m(n, n), dab(n, n, 2), vab(n, n, 2), vd(n, n), vt(n, n))
      do j = 1, n
         do i = 1, n
            m(i, j) = d(i, j)*cos(0.7_dp*real(i + j, dp))
         end do
      end do
      vd = 0.0_dp
      do k = 1, 2
         dab(:, :, 1) = 0.5_dp*(d + SGN(k)*H*m)
         dab(:, :, 2) = 0.5_dp*(d - SGN(k)*H*m)
         !$acc enter data copyin(dab) create(vab)
         call trc_xc_uks(fx%bas, xg, func, dab, vab, xres)
         !$acc exit data delete(dab) copyout(vab)
         vd = vd + SGN(k)*0.5_dp*(vab(:, :, 1) - vab(:, :, 2))/(2.0_dp*H)
      end do
      cache%triplet = .true.
      call cache%setup(fx%bas, xg, func, d)
      !$acc enter data copyin(m) create(vt)
      call trc_xc_fxc_rks_apply(fx%bas, xg, cache, m, vt)
      !$acc exit data delete(m) copyout(vt)
      diff = maxval(abs(vt - vd))
      big = maxval(abs(vt))
      call global_logger%info("triplet kernel "//trim(funcname_arg)//": max|d v| "//to_string(diff, "es10.2")//" of "// &
                              to_string(big, "es10.2"))
      call cache%release()
      call xg%release()
      call check(error, big > 1.0e-3_dp, "the perturbation gives no response")
      if (allocated(error)) return
      call check(error, diff < TOL_FD*big, "triplet kernel vs finite differences, "//to_string(diff, "es10.2"))
   end subroutine test_kernel

   subroutine h2_solve(error, r_ang, spin, tda, res)
      !! H2 at `r_ang` angstrom, RHF/6-31G*: one root of the given manifold.
      type(error_type), allocatable, intent(out) :: error
      real(dp), intent(in) :: r_ang
      integer, intent(in) :: spin
      logical, intent(in) :: tda
      type(trc_tddft_run_result_t), intent(out) :: res
      type(trc_basis_t) :: bas
      type(trc_linalg_t) :: la
      type(trc_scf_options_t) :: sopts
      type(trc_scf_result_t) :: scf
      type(trc_tddft_run_options_t) :: o
      type(error_t) :: err
      real(dp) :: r(3, 2)
      integer :: dev

      dev = trc_bind_device(0)
      r = 0.0_dp
      r(3, 2) = r_ang*ANGSTROM
      call trc_basis_from_json("basis_sets/6-31gs.json", 2, [1, 1], r, bas, err, force_cart=.true.)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call bas%to_device()
      call la%init(bas%nao)
      sopts%conv_energy = 1.0e-11_dp
      sopts%conv_density = 1.0e-9_dp
      call trc_scf_run(bas, 1, 1, sopts, scf, la=la)
      call check(error, scf%converged, "the H2 SCF did not converge")
      if (.not. allocated(error)) then
         o%nroots = 1
         o%tda = tda
         o%spin = spin
         call trc_tddft_run_solve(bas, la, scf, 1, sopts, o, res)
      end if
      call la%release()
      call bas%release()
   end subroutine h2_solve

   subroutine test_unstable(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_tddft_run_result_t) :: res

      ! Past the Coulson-Fischer point the RPA's A+B is not positive while the TDA's A still is.
      call h2_solve(error, 1.5_dp, TDDFT_SPIN_TRIPLET, .true., res)
      if (allocated(error)) return
      call check(error, res%converged, "H2 at 1.5 A: the triplet TDA is defined: "//res%err%get_message())
      if (allocated(error)) return
      call h2_solve(error, 1.5_dp, TDDFT_SPIN_TRIPLET, .false., res)
      if (allocated(error)) return
      call expect_unstable(error, res, "RPA")
      if (allocated(error)) return
      call h2_solve(error, 1.5_dp, TDDFT_SPIN_SINGLET, .false., res)
      if (allocated(error)) return
      call check(error, res%converged, "H2 at 1.5 A: the singlet RPA is defined: "//res%err%get_message())
      if (allocated(error)) return
      call h2_solve(error, 2.5_dp, TDDFT_SPIN_TRIPLET, .true., res)
      if (allocated(error)) return
      call expect_unstable(error, res, "TDA")
      if (allocated(error)) return
      call h2_solve(error, 2.5_dp, TDDFT_SPIN_BOTH, .true., res)
      if (allocated(error)) return
      call expect_unstable(error, res, "TDA, both manifolds")
   end subroutine test_unstable

   subroutine expect_unstable(error, res, what)
      type(error_type), allocatable, intent(out) :: error
      type(trc_tddft_run_result_t), intent(in) :: res
      character(len=*), intent(in) :: what
      call check(error, .not. res%converged .and. .not. allocated(res%omega), what//": an unstable reference gives no roots")
      if (allocated(error)) return
      call check(error, index(res%err%get_message(), "triplet-unstable") > 0 .and. &
                 index(res%err%get_message(), "converge an unrestricted reference") > 0, &
                 what//": the message says: "//res%err%get_message())
   end subroutine expect_unstable

   subroutine test_gradient_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_tddft_run_result_t) :: res
      type(trc_tddft_run_options_t) :: o
      integer, parameter :: SPINS(2) = [TDDFT_SPIN_TRIPLET, TDDFT_SPIN_BOTH]
      integer :: k

      call fixture_build(error)
      if (allocated(error)) return
      do k = 1, size(SPINS)
         call solve_route(1, SPINS(k), res)
         call check(error, res%converged, "the solve failed: "//res%err%get_message())
         if (allocated(error)) return
         o%nroots = NROOTS
         o%spin = SPINS(k)
         call trc_tddft_run_gradient(fx%bas, fx%la, fx%scf, fx%nocc, fx%sopts, o, res)
         call check(error, .not. allocated(res%grad) .and. index(res%err%get_message(), "singlets only") > 0, &
                    "the gradient was not refused: "//res%err%get_message())
         if (allocated(error)) return
      end do
      ! The options claim a singlet, the amplitudes are a triplet's: the gradient itself refuses.
      call solve_route(1, TDDFT_SPIN_TRIPLET, res)
      o%spin = TDDFT_SPIN_SINGLET
      call trc_tddft_run_gradient(fx%bas, fx%la, fx%scf, fx%nocc, fx%sopts, o, res)
      call check(error, .not. allocated(res%grad) .and. index(res%err%get_message(), "triplet state is refused") > 0, &
                 "a triplet's amplitudes were not refused: "//res%err%get_message())
   end subroutine test_gradient_refused

   subroutine test_release(error)
      type(error_type), allocatable, intent(out) :: error
      if (fx%ready) then
         call fx%dfjk%release()
         call fx%pl%release()
         call fx%la%release()
         call fx%aux%release()
         call fx%bas%release()
         fx%ready = .false.
         fx%solved = .false.
      end if
      call check(error, .not. fx%ready, "released")
   end subroutine test_release

end module check_tddft_triplet_suite

program check_tddft_triplet
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_tddft_triplet_suite, only: collect_check_tddft_triplet, xyz_arg, basis_arg, aux_arg, molname_arg, space_arg, &
                                        funcname_arg, probe_arg, mode_arg
   use pic_logger, only: global_logger
   use trc_df_kernels, only: DF_LMAX_AUX
   implicit none
   integer :: stat

   if (command_argument_count() >= 1) call get_command_argument(1, xyz_arg)
   if (command_argument_count() >= 2) call get_command_argument(2, basis_arg)
   if (command_argument_count() >= 3) call get_command_argument(3, aux_arg)
   if (command_argument_count() >= 4) call get_command_argument(4, molname_arg)
   if (command_argument_count() >= 5) call get_command_argument(5, space_arg)
   if (command_argument_count() >= 6) call get_command_argument(6, funcname_arg)
   if (command_argument_count() >= 7) call get_command_argument(7, probe_arg)
   if (command_argument_count() >= 8) call get_command_argument(8, mode_arg)
   stat = 0
   ! def2-universal-jkfit has g functions on C, N and O.
   if (DF_LMAX_AUX < 4) then
      call global_logger%info("SKIP check_tddft_triplet: the auxiliary basis needs DF_LMAX_AUX = 4")
      stop 0
   end if
   call run_testsuite(collect_check_tddft_triplet, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_tddft_triplet
