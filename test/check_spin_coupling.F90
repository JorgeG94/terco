module check_spin_coupling_suite
   !!
   !! The Fermi-contact spin-spin couplings (`trc_spin_coupling_run`, trc_spin_coupling.F90).
   !! Mode "anchors": every reduced coupling of the molecule against the formula of pyscf.prop.ssc's make_fc
   !! over pyscf's orbitals and its dense singlet=False response matrix on terco's own grid (generate.py,
   !! `spin_coupling_*` cases), for HF, LDA, GGA and a global hybrid, Cartesian and spherical.
   !! Mode "extras":
   !!  1. metalquicha's pinned water/6-31G couplings (HF and B3LYP) and its conversion to hertz and to 10^19 T^2/J;
   !!  2. one right-hand side per pass gives what all in one pass give;
   !!  3. a triplet-unstable reference (H2 at 2.5 angstrom) and an exhausted iteration limit are errors that say so;
   !!  4. what is refused, by name;
   !!  5. the same through the C ABI.
   !! Arguments: xyz basis.json molname space(cart|sph) funcname probe.bin [mode]. Run from test/.
   !!
   use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double, c_char, c_null_char
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_linalg, only: trc_linalg_t
   use trc_error, only: error_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_spin_coupling, only: trc_spin_coupling_options_t, trc_spin_coupling_result_t, trc_spin_coupling_run
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_convergence, &
                               trc_set_method, trc_run_scf, trc_message, trc_set_df, trc_set_unrestricted, &
                               trc_check_spin_coupling, trc_run_spin_coupling, trc_spin_coupling_matrices, &
                               trc_spin_coupling_isotopes, TRC_OK, TRC_ERR_STATE, TRC_ERR_UNSUPPORTED
   use trc_test_basis, only: read_xyz
   use trc_basis_json, only: trc_basis_from_json
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_matrix
   implicit none
   private
   public :: collect_check_spin_coupling
   public :: xyz_arg, basis_arg, molname_arg, space_arg, funcname_arg, probe_arg, mode_arg

   real(dp), parameter :: TOL_K = 2.0e-7_dp
   !! Largest |dK| relative to the largest coupling of the molecule; measured 2.3e-8 at most (formaldehyde HF).
   real(dp), parameter :: TOL_MQC = 1.0e-5_dp
   !! Relative, metalquicha's own gate on these numbers.
   real(dp), parameter :: BOHR = 1.8897261254578281_dp

   character(len=256) :: xyz_arg = "water.xyz"
   character(len=256) :: basis_arg = "basis_sets/6-31gs.json"
   character(len=16) :: molname_arg = "water"
   character(len=16) :: space_arg = "cart"
   character(len=16) :: funcname_arg = "hf"
   character(len=256) :: probe_arg = "spin_coupling_probe.bin"
   character(len=16) :: mode_arg = "anchors"

contains

   subroutine collect_check_spin_coupling(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      if (trim(mode_arg) == "extras") then
         testsuite = [ &
                     new_unittest("metalquicha's water couplings and units", test_mqc), &
                     new_unittest("one right-hand side per pass", test_batches), &
                     new_unittest("an unstable or unconverged response is named", test_failures), &
                     new_unittest("refusals", test_refusals), &
                     new_unittest("the C ABI", test_capi) &
                     ]
      else
         testsuite = [new_unittest("reduced couplings vs pyscf", test_anchors)]
      end if
   end subroutine collect_check_spin_coupling

   subroutine couplings(error, natm, z, r, basis, cart, sopts, opts, scf, res, nspin)
      !! An SCF and its couplings; `res%err` is left for the caller to judge.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: natm, z(natm)
      real(dp), intent(in) :: r(3, natm)
      character(len=*), intent(in) :: basis
      logical, intent(in) :: cart
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_spin_coupling_options_t), intent(in) :: opts
      type(trc_scf_result_t), intent(out) :: scf
      type(trc_spin_coupling_result_t), intent(out) :: res
      integer, intent(out), optional :: nspin
      type(trc_basis_t) :: bas
      type(trc_linalg_t) :: la
      type(trc_scf_options_t) :: tight
      type(error_t) :: err
      integer :: dev, nocc

      dev = trc_bind_device(0)
      call trc_basis_from_json(basis, natm, z, r, bas, err, force_cart=cart)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call bas%to_device()
      call la%init(bas%nao)
      tight = sopts
      tight%conv_energy = 1.0e-12_dp
      tight%conv_density = 1.0e-10_dp
      tight%conv_diis = 1.0e-11_dp
      tight%max_iteration = 200
      tight%grid_level = 3
      nocc = sum(z)/2
      call trc_scf_run(bas, nocc, nocc, tight, scf, la=la)
      call check(error, scf%converged, "the SCF did not converge")
      if (.not. allocated(error)) call trc_spin_coupling_run(bas, la, scf, nocc, tight, opts, res)
      if (present(nspin)) nspin = scf%nspin
      call la%release()
      call bas%release()
   end subroutine couplings

   subroutine test_anchors(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_scf_options_t) :: sopts
      type(trc_spin_coupling_options_t) :: opts
      type(trc_scf_result_t) :: scf
      type(trc_spin_coupling_result_t) :: res
      real(dp), allocatable :: r(:, :), k_ref(:, :)
      integer, allocatable :: z(:)
      real(dp) :: e_ref, big, worst
      integer :: natm, u

      call read_xyz(trim(xyz_arg), natm, z, r)
      if (trim(funcname_arg) /= "hf") sopts%functional = trim(funcname_arg)
      opts%conv_residual = 1.0e-10_dp
      call couplings(error, natm, z, r, trim(basis_arg), trim(space_arg) == "cart", sopts, opts, scf, res)
      if (allocated(error)) return
      call check(error, res%converged, "the couplings failed: "//res%err%get_message())
      if (allocated(error)) return
      call write_probe(natm, sum(z)/2, scf, res)
      allocate (k_ref(natm, natm))
      call ref_require("spin_coupling_"//trim(molname_arg)//"_"//trim(space_arg)//"_"//trim(funcname_arg)//".ref", u)
      call ref_read_real(u, "E_SCF", e_ref)
      call ref_read_matrix(u, "K_AU", natm, natm, k_ref)
      call ref_close(u)
      call check(error, abs(scf%energy - e_ref) < 1.0e-8_dp, "E_SCF vs pyscf, "//to_string(abs(scf%energy - e_ref), "es10.2"))
      if (allocated(error)) return
      big = maxval(abs(k_ref))
      worst = maxval(abs(res%k_au - k_ref))/big
      call global_logger%info("spin coupling "//trim(molname_arg)//"/"//trim(space_arg)//"/"//trim(funcname_arg)// &
                              ": max|dK|/max|K| "//to_string(worst, "es10.2")//", "//to_string(res%iterations)//" iterations")
      call check(error, worst < TOL_K, "K vs pyscf, relative "//to_string(worst, "es10.2"))
      if (allocated(error)) return
      call check(error, all(res%k_au == transpose(res%k_au)), "K must be symmetric")
   end subroutine test_anchors

   subroutine write_probe(natm, nocc, scf, res)
      !! Terco's numbers and its grid, for generate.py's spin_coupling cases.
      integer, intent(in) :: natm, nocc
      type(trc_scf_result_t), intent(in) :: scf
      type(trc_spin_coupling_result_t), intent(in) :: res
      integer :: unit
      open (newunit=unit, file=trim(probe_arg), access="stream", form="unformatted", status="replace")
      write (unit) int(natm, int64), int(nocc, int64)
      write (unit) molname_arg, space_arg, funcname_arg
      write (unit) scf%energy
      write (unit) res%k_au
      if (allocated(scf%grid_w)) then
         write (unit) int(size(scf%grid_w), int64)
         write (unit) scf%grid_r, scf%grid_w
      else
         write (unit) 0_int64
      end if
      close (unit)
   end subroutine write_probe

   subroutine mqc_water(z, r)
      !! The geometry metalquicha pins its couplings at.
      integer, intent(out) :: z(3)
      real(dp), intent(out) :: r(3, 3)
      z = [8, 1, 1]
      r(:, 1) = 0.0_dp
      r(:, 2) = [0.0_dp, 0.0_dp, 0.9584_dp]*BOHR
      r(:, 3) = [0.9268_dp, 0.0_dp, -0.2400_dp]*BOHR
   end subroutine mqc_water

   subroutine test_mqc(error)
      !! pyscf.prop.ssc's make_fc, as metalquicha's test holds it: O-H, O-H and H-H in atomic units.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: K_HF(3) = [3.587784200978e-8_dp, 3.594115077811e-8_dp, -1.579497529373e-9_dp]
      real(dp), parameter :: K_B3LYP(3) = [2.113607620152e-8_dp, 2.124488044674e-8_dp, -4.594923671731e-10_dp]
      real(dp), parameter :: J_OH = -74.067_dp, KSI_OH = 45.467_dp
      type(trc_scf_options_t) :: sopts
      type(trc_spin_coupling_options_t) :: opts
      type(trc_scf_result_t) :: scf
      type(trc_spin_coupling_result_t) :: res
      real(dp) :: r(3, 3), k(3), k_mqc(3), worst
      integer :: z(3), m

      call mqc_water(z, r)
      do m = 1, 2
         if (m == 2) sopts%functional = "b3lyp"
         k_mqc = merge(K_HF, K_B3LYP, m == 1)
         call couplings(error, 3, z, r, "basis_sets/6-31g.json", .true., sopts, opts, scf, res)
         if (allocated(error)) return
         call check(error, res%converged, "the couplings failed: "//res%err%get_message())
         if (allocated(error)) return
         k = [res%k_au(1, 2), res%k_au(1, 3), res%k_au(2, 3)]
         worst = maxval(abs(k/k_mqc - 1.0_dp))
         call global_logger%info("water/6-31G vs metalquicha: worst relative "//to_string(worst, "es10.2"))
         call check(error, worst < TOL_MQC, "K vs metalquicha's values, relative "//to_string(worst, "es10.2"))
         if (allocated(error)) return
         if (m == 2) exit
         call check(error, abs(res%j_hz(1, 2) - J_OH) < 1.0e-3_dp, "J(17O-1H) is "//to_string(res%j_hz(1, 2), "f12.4"))
         if (allocated(error)) return
         call check(error, abs(res%k_reduced(1, 2) - KSI_OH) < 1.0e-3_dp, &
                    "K(O-H) in 10^19 T^2/J is "//to_string(res%k_reduced(1, 2), "f12.4"))
         if (allocated(error)) return
         call check(error, all(res%mass == [17, 1, 1]) .and. res%k_au(2, 2) == 0.0_dp, "isotopes and diagonal")
         if (allocated(error)) return
      end do
   end subroutine test_mqc

   subroutine test_batches(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_scf_options_t) :: sopts
      type(trc_spin_coupling_options_t) :: opts
      type(trc_scf_result_t) :: scf
      type(trc_spin_coupling_result_t) :: res(3)
      real(dp) :: r(3, 3), diff
      integer :: z(3), m

      call mqc_water(z, r)
      sopts%functional = "pbe"
      opts%conv_residual = 1.0e-10_dp
      do m = 1, 3
         opts%max_batch = m
         call couplings(error, 3, z, r, "basis_sets/6-31g.json", .true., sopts, opts, scf, res(m))
         if (allocated(error)) return
         call check(error, res(m)%converged, "the couplings failed: "//res(m)%err%get_message())
         if (allocated(error)) return
      end do
      diff = max(maxval(abs(res(1)%k_au - res(3)%k_au)), maxval(abs(res(2)%k_au - res(3)%k_au)))/maxval(abs(res(3)%k_au))
      call check(error, diff < 1.0e-8_dp, "K depends on the batch, relative "//to_string(diff, "es10.2"))
   end subroutine test_batches

   subroutine test_failures(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_scf_options_t) :: sopts
      type(trc_spin_coupling_options_t) :: opts
      type(trc_scf_result_t) :: scf
      type(trc_spin_coupling_result_t) :: res
      real(dp) :: r(3, 3)
      integer :: z(3)

      r = 0.0_dp
      r(3, 2) = 2.5_dp*BOHR
      call couplings(error, 2, [1, 1], r(:, 1:2), "basis_sets/6-31gs.json", .true., sopts, opts, scf, res)
      if (allocated(error)) return
      call check(error, .not. res%converged .and. .not. allocated(res%j_hz) .and. &
                 index(res%err%get_message(), "triplet-unstable") > 0, "stretched H2 says: "//res%err%get_message())
      if (allocated(error)) return
      call mqc_water(z, r)
      opts%max_iteration = 2
      call couplings(error, 3, z, r, "basis_sets/6-31g.json", .true., sopts, opts, scf, res)
      if (allocated(error)) return
      call check(error, .not. res%converged .and. index(res%err%get_message(), "converge") > 0 .and. &
                 index(res%err%get_message(), "unstable") == 0, "two iterations say: "//res%err%get_message())
   end subroutine test_failures

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N = 4
      character(len=8), parameter :: FUNC(N) = [character(len=8) :: "tpss", "wb97x", "b2plyp", ""]
      character(len=16), parameter :: WORD(N) = [character(len=16) :: "meta-GGA", "range-separated", "double hybrid", &
                                                 "unrestricted"]
      type(trc_scf_options_t) :: sopts
      type(trc_spin_coupling_options_t) :: opts
      type(trc_scf_result_t) :: scf
      type(trc_spin_coupling_result_t) :: res
      real(dp) :: r(3, 2)
      integer :: k

      r = 0.0_dp
      r(3, 2) = 0.74_dp*BOHR
      do k = 1, N
         sopts%functional = FUNC(k)
         sopts%unrestricted = k == N
         call couplings(error, 2, [1, 1], r, "basis_sets/6-31g.json", .true., sopts, opts, scf, res)
         if (allocated(error)) return
         call check(error, .not. res%converged .and. index(res%err%get_message(), trim(WORD(k))) > 0, &
                    trim(WORD(k))//" is not refused by name: "//res%err%get_message())
         if (allocated(error)) return
      end do
   end subroutine test_refusals

   function message_of(handle) result(msg)
      type(c_ptr), intent(in) :: handle
      character(len=:), allocatable :: msg
      character(kind=c_char) :: buffer(512)
      integer(c_int) :: rc
      integer :: i
      rc = trc_message(handle, buffer, int(size(buffer), c_int))
      msg = ""
      do i = 1, size(buffer)
         if (buffer(i) == c_null_char) exit
         msg = msg//buffer(i)
      end do
   end function message_of

   subroutine test_capi(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_scf_options_t) :: sopts
      type(trc_spin_coupling_options_t) :: opts
      type(trc_scf_result_t) :: scf
      type(trc_spin_coupling_result_t) :: res
      type(c_ptr) :: h
      real(dp) :: r(3, 3)
      real(c_double) :: j(9), k(9), g(3)
      integer(c_int) :: rc, mass(3)
      integer :: z(3)

      call mqc_water(z, r)
      sopts%functional = "pbe"
      call couplings(error, 3, z, r, "basis_sets/6-31g.json", .true., sopts, opts, scf, res)
      if (allocated(error)) return
      rc = trc_create(h)
      steps: block
         rc = trc_check_spin_coupling(h)
         call check(error, rc == TRC_ERR_STATE, "the check needs a molecule and a basis")
         if (allocated(error)) exit steps
         rc = trc_set_molecule(h, 3_c_int, real(z, c_double), real(reshape(r, [9]), c_double), 0_c_int, 1_c_int)
         rc = trc_set_basis_json(h, "basis_sets/6-31g.json"//c_null_char)
         rc = trc_set_method(h, "pbe"//c_null_char, 3_c_int)
         rc = trc_set_convergence(h, 1.0e-11_c_double, 1.0e-9_c_double, 100_c_int, 8_c_int)
         call check(error, rc == TRC_OK, "set-up: "//message_of(h))
         if (allocated(error)) exit steps
         rc = trc_set_unrestricted(h, 1_c_int)
         rc = trc_check_spin_coupling(h)
         call check(error, rc == TRC_ERR_UNSUPPORTED .and. index(message_of(h), "restricted") > 0, &
                    "UKS is refused: "//message_of(h))
         if (allocated(error)) exit steps
         rc = trc_set_unrestricted(h, 0_c_int)
         rc = trc_check_spin_coupling(h)
         call check(error, rc == TRC_OK, "nothing to refuse: "//message_of(h))
         if (allocated(error)) exit steps
         rc = trc_run_spin_coupling(h)
         call check(error, rc == TRC_ERR_STATE, "no SCF yet")
         if (allocated(error)) exit steps
         rc = trc_run_scf(h)
         rc = trc_run_spin_coupling(h)
         call check(error, rc == TRC_OK, "trc_run_spin_coupling: "//message_of(h))
         if (allocated(error)) exit steps
         rc = trc_spin_coupling_matrices(h, j, k)
         call check(error, rc == TRC_OK .and. maxval(abs(reshape(j, [3, 3]) - res%j_hz)) < 1.0e-4_dp .and. &
                    maxval(abs(reshape(k, [3, 3]) - res%k_reduced)) < 1.0e-4_dp, "the matrices are the library's")
         if (allocated(error)) exit steps
         rc = trc_spin_coupling_isotopes(h, mass, g)
         call check(error, rc == TRC_OK .and. all(mass == [17, 1, 1]) .and. abs(g(2) - 5.5856946893_dp) < 1.0e-12_dp, &
                    "the isotopes")
         if (allocated(error)) exit steps
         ! A setting the SCF depended on drops the result.
         rc = trc_set_method(h, ""//c_null_char, 3_c_int)
         rc = trc_spin_coupling_matrices(h, j, k)
         call check(error, rc == TRC_ERR_STATE, "a changed setting drops the couplings")
      end block steps
      rc = trc_destroy(h)
   end subroutine test_capi

end module check_spin_coupling_suite

program check_spin_coupling
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_spin_coupling_suite, only: collect_check_spin_coupling, xyz_arg, basis_arg, molname_arg, space_arg, &
                                        funcname_arg, probe_arg, mode_arg
   implicit none
   integer :: stat

   if (command_argument_count() >= 1) call get_command_argument(1, xyz_arg)
   if (command_argument_count() >= 2) call get_command_argument(2, basis_arg)
   if (command_argument_count() >= 3) call get_command_argument(3, molname_arg)
   if (command_argument_count() >= 4) call get_command_argument(4, space_arg)
   if (command_argument_count() >= 5) call get_command_argument(5, funcname_arg)
   if (command_argument_count() >= 6) call get_command_argument(6, probe_arg)
   if (command_argument_count() >= 7) call get_command_argument(7, mode_arg)
   stat = 0
   call run_testsuite(collect_check_spin_coupling, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_spin_coupling
