module check_nmr_suite
   !! GIAO nuclear magnetic shieldings (trc_nmr) against pyscf.prop.nmr's equations, solved in the reference as one
   !! dense linear system (test/pyscf_refs/nmr_*.ref, generate.py's gen_nmr): Hartree-Fock, LDA, GGA and a global
   !! hybrid, a Cartesian and a spherical, generally contracted basis. A Kohn-Sham reference is evaluated on terco's
   !! own grid, which each case writes to a probe file with its result, so the quadrature is not in the comparison.
   !!
   !! ctest runs the suite a second time with TRC_NMR_BLOCK=40, which forces the nuclear-moment integrals through many
   !! small blocks: a molecule this size otherwise fits one.
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t
   use trc_linalg, only: trc_linalg_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_nmr, only: trc_nmr_options_t, trc_nmr_result_t, trc_nmr_run, trc_nmr_refusal, trc_nmr_summary
   use trc_test_basis, only: read_xyz
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_matrix3
   implicit none
   private
   public :: collect_nmr, probe_only

   real(dp), parameter :: TOL_PPM = 3.0e-5_dp
   !! On every element of the diamagnetic and paramagnetic tensors, ppm.

   logical :: probe_only = .false.
   !! Write each case's probe file and compare nothing: how generate.py runs this program.

contains

   subroutine collect_nmr(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("RHF, water, 6-31G* Cartesian", test_hf), &
                  new_unittest("SVWN, water", test_svwn), &
                  new_unittest("PBE, water", test_pbe), &
                  new_unittest("B3LYP, water", test_b3lyp), &
                  new_unittest("RHF, formaldehyde, cc-pVDZ spherical", test_hf_spherical), &
                  new_unittest("PBE, formaldehyde, cc-pVDZ spherical", test_pbe_spherical), &
                  new_unittest("translating the molecule changes nothing", test_translation), &
                  new_unittest("the isotropic value and the anisotropy of a known tensor", test_summary), &
                  new_unittest("what is not implemented is refused by name", test_refusals) &
                  ]
   end subroutine collect_nmr

   subroutine shieldings(molecule, basis, functional, cart, shift, scf, res, error)
      !! Converge the SCF of test/<molecule>.xyz moved by `shift` (Bohr) and run the shieldings.
      character(len=*), intent(in) :: molecule, basis, functional
      logical, intent(in) :: cart
      real(dp), intent(in) :: shift(3)
      type(trc_scf_result_t), intent(out) :: scf
      type(trc_nmr_result_t), intent(out) :: res
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      type(trc_linalg_t) :: la
      type(trc_scf_options_t) :: opts
      type(trc_nmr_options_t) :: nopts
      type(error_t) :: err
      integer :: natm, nocc, ia
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)
      call read_xyz(molecule//'.xyz', natm, zint, at_r)
      do ia = 1, natm
         at_r(:, ia) = at_r(:, ia) + shift
      end do
      call trc_basis_from_json('basis_sets/'//basis//'.json', natm, zint, at_r, b, err, force_cart=cart)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call b%to_device()
      call la%init(b%nao)
      nocc = sum(zint)/2
      opts%conv_energy = 1.0e-12_dp
      opts%conv_diis = 1.0e-10_dp
      opts%conv_density = 1.0e-10_dp
      opts%max_iteration = 200
      if (functional /= 'hf') opts%functional = functional
      opts%grid_level = 3
      call trc_scf_run(b, nocc, nocc, opts, scf)
      call check(error, scf%converged, "the SCF did not converge")
      if (.not. allocated(error)) then
         call trc_nmr_run(b, scf, nocc, opts, la, nopts, res, err)
         call check(error, .not. err%has_error() .and. res%converged, err%get_message())
      end if
      call la%release()
      call b%release()
   end subroutine shieldings

   subroutine compare(error, molecule, basis, functional, cart)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: molecule, basis, functional
      logical, intent(in) :: cart
      type(trc_scf_result_t) :: scf
      type(trc_nmr_result_t) :: res
      character(len=:), allocatable :: tag
      real(dp) :: e_ref
      real(dp), allocatable :: dia(:, :, :), para(:, :, :)
      integer :: u, natm
      call shieldings(molecule, basis, functional, cart, [0.0_dp, 0.0_dp, 0.0_dp], scf, res, error)
      if (allocated(error)) return
      tag = 'nmr_'//molecule//'_'//basis//'_'//functional
      natm = size(res%isotropic)
      open (newunit=u, file=tag//'_probe.bin', access='stream', form='unformatted', status='replace')
      write (u) int(natm, int64), res%sigma
      if (functional == 'hf') then
         write (u) 0_int64
      else
         write (u) int(size(scf%grid_w), int64), scf%grid_r, scf%grid_w
      end if
      close (u)
      if (probe_only) return
      allocate (dia(3, 3, natm), para(3, 3, natm))
      call ref_require(tag//'.ref', u)
      call ref_read_int(u, 'NATM', natm)
      call ref_read_real(u, 'E_SCF', e_ref)
      call ref_read_matrix3(u, 'DIA', 3, 3, natm, dia)
      call ref_read_matrix3(u, 'PARA', 3, 3, natm, para)
      call ref_close(u)
      call check(error, abs(scf%energy - e_ref) < 1.0e-9_dp, "the energy differs from pyscf's by "// &
                 to_string(abs(scf%energy - e_ref), "es10.2"))
      if (allocated(error)) return
      call check(error, all(abs(res%dia - dia) < TOL_PPM), "the diamagnetic part differs by "// &
                 to_string(maxval(abs(res%dia - dia)), "es10.2")//" ppm")
      if (allocated(error)) return
      call check(error, all(abs(res%para - para) < TOL_PPM), "the paramagnetic part differs by "// &
                 to_string(maxval(abs(res%para - para)), "es10.2")//" ppm")
      if (allocated(error)) return
      call check(error, all(abs(res%sigma - res%dia - res%para) < 1.0e-10_dp), "the tensor is not the sum of its parts")
   end subroutine compare

   subroutine test_hf(error)
      type(error_type), allocatable, intent(out) :: error
      call compare(error, 'water', '6-31gs', 'hf', .true.)
   end subroutine test_hf

   subroutine test_svwn(error)
      type(error_type), allocatable, intent(out) :: error
      call compare(error, 'water', '6-31gs', 'svwn', .true.)
   end subroutine test_svwn

   subroutine test_pbe(error)
      type(error_type), allocatable, intent(out) :: error
      call compare(error, 'water', '6-31gs', 'pbe', .true.)
   end subroutine test_pbe

   subroutine test_b3lyp(error)
      type(error_type), allocatable, intent(out) :: error
      call compare(error, 'water', '6-31gs', 'b3lyp', .true.)
   end subroutine test_b3lyp

   subroutine test_hf_spherical(error)
      type(error_type), allocatable, intent(out) :: error
      call compare(error, 'formaldehyde', 'cc-pvdz', 'hf', .false.)
   end subroutine test_hf_spherical

   subroutine test_pbe_spherical(error)
      type(error_type), allocatable, intent(out) :: error
      call compare(error, 'formaldehyde', 'cc-pvdz', 'pbe', .false.)
   end subroutine test_pbe_spherical

   subroutine test_translation(error)
      !! The gauge origin stays at (0, 0, 0), so a move changes both parts by hundreds of ppm and not their sum.
      type(error_type), allocatable, intent(out) :: error
      type(trc_scf_result_t) :: scf
      type(trc_nmr_result_t) :: here, there
      call shieldings('water', '6-31gs', 'b3lyp', .true., [0.0_dp, 0.0_dp, 0.0_dp], scf, here, error)
      if (allocated(error)) return
      call shieldings('water', '6-31gs', 'b3lyp', .true., [7.0_dp, -11.0_dp, 5.0_dp], scf, there, error)
      if (allocated(error)) return
      call check(error, all(abs(there%sigma - here%sigma) < 2.0e-4_dp), "the tensors change by up to "// &
                 to_string(maxval(abs(there%sigma - here%sigma)), "es10.2")//" ppm")
      if (allocated(error)) return
      call check(error, maxval(abs(there%dia - here%dia)) > 1.0_dp, "the parts did not move: the test tests nothing")
   end subroutine test_translation

   subroutine test_summary(error)
      !! Principal values 10, 20 and 60 rotated about z, with an antisymmetric part, which the invariants ignore:
      !! the isotropic value is 30 and the anisotropy 60 - (10 + 20)/2 = 45.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: C = 0.6_dp, S = 0.8_dp
      real(dp) :: turn(3, 3), sigma(3, 3), isotropic, anisotropy
      turn = reshape([C, S, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, S, -C, 0.0_dp], [3, 3])
      sigma = 0.0_dp
      sigma(1, 1) = 10.0_dp
      sigma(2, 2) = 60.0_dp
      sigma(3, 3) = 20.0_dp
      sigma = matmul(turn, matmul(sigma, transpose(turn)))
      sigma(1, 2) = sigma(1, 2) + 3.0_dp
      sigma(2, 1) = sigma(2, 1) - 3.0_dp
      call trc_nmr_summary(sigma, isotropic, anisotropy)
      call check(error, abs(isotropic - 30.0_dp) < 1.0e-10_dp, "isotropic "//to_string(isotropic))
      if (allocated(error)) return
      call check(error, abs(anisotropy - 45.0_dp) < 1.0e-10_dp, "anisotropy "//to_string(anisotropy))
   end subroutine test_summary

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      type(trc_scf_options_t) :: opts
      type(error_t) :: err
      integer :: natm, k
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)
      character(len=256) :: msg
      character(len=12), parameter :: NAMES(6) = [character(len=12) :: "r2scan", "wb97x", "wb97x-v", "b2plyp", "nonesuch", "pbe"]
      character(len=16), parameter :: WORDS(6) = [character(len=16) :: "meta-GGA", "range-separated", "range-separated", &
                                                  "double hybrid", "unknown", ""]
      call read_xyz('water.xyz', natm, zint, at_r)
      call trc_basis_from_json('basis_sets/6-31gs.json', natm, zint, at_r, b, err, force_cart=.true.)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      do k = 1, size(NAMES)
         opts%functional = trim(NAMES(k))
         msg = trc_nmr_refusal(b, sopts=opts)
         call check(error, (len_trim(msg) > 0) .eqv. (len_trim(WORDS(k)) > 0), trim(NAMES(k))//": '"//trim(msg)//"'")
         if (allocated(error)) return
         call check(error, index(msg, trim(WORDS(k))) > 0, trim(NAMES(k))//" is refused with '"//trim(msg)//"'")
         if (allocated(error)) return
      end do
      opts%functional = ''
      opts%df = .true.
      msg = trc_nmr_refusal(b, sopts=opts)
      call check(error, index(msg, "density fitting") > 0, "density fitting is not refused by name")
      if (allocated(error)) return
      opts%df = .false.
      opts%unrestricted = .true.
      msg = trc_nmr_refusal(b, sopts=opts)
      call check(error, index(msg, "closed-shell") > 0, "an unrestricted reference is not refused by name")
      if (allocated(error)) return
      opts%unrestricted = .false.
      opts%pcm_model = 'cpcm'
      msg = trc_nmr_refusal(b, sopts=opts)
      call check(error, index(msg, "PCM") > 0, "a continuum solvent is not refused by name")
   end subroutine test_refusals

end module check_nmr_suite

program check_nmr
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_nmr_suite, only: collect_nmr, probe_only
   implicit none
   integer :: stat
   stat = trc_bind_device(0)
   probe_only = command_argument_count() > 0
   stat = 0
   call run_testsuite(collect_nmr, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_nmr
