module check_dipole_grad_suite
   !!
   !! The two pieces of IR and Raman intensities that stand on their own, no SCF:
   !!  1. trc_dipole_gradient, Tr(P^m d r_k/dR) for several densities in one launch, against
   !!     five-point differences of trc_dipole_trace, whose integrals the
   !!     polarizability checks hold against pyscf. Arbitrary symmetric densities, water/cc-pVDZ
   !!     (s, p, d; every pair class), an origin that is not a symmetry centre;
   !!  2. trc_vib_intensities on closed forms: a diatomic stretch, an isotropic, a traceless and a
   !!     mixed Raman tensor, and the invariance of both intensities under a rotation of the molecule.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_constants, only: BOHR_TO_ANGSTROM
   use trc_dipole_grad, only: trc_dipole_gradient
   use trc_error, only: error_t
   use trc_integrals, only: trc_dipole_trace
   use trc_test_basis, only: read_xyz
   use trc_vib_intensities, only: trc_vib_ir_intensities, trc_vib_raman_activities, IR_AU_TO_KM_MOL
   implicit none
   private
   public :: collect_check_dipole_grad

   integer, parameter :: ND = 3
   real(dp), parameter :: ORIG(3) = [0.3_dp, -0.2_dp, 0.5_dp]

contains

   subroutine collect_check_dipole_grad(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("dipole-integral gradient vs finite differences", test_gradient), &
                   new_unittest("projection on modes: closed forms", test_closed_forms), &
                   new_unittest("intensities do not change when the molecule turns", test_rotation)]
   end subroutine collect_check_dipole_grad

   subroutine traces(zint, at_r, dmats, orig_, val, err)
      !! Tr(P^m r_k) of every density at one geometry.
      integer, intent(in) :: zint(:)
      real(dp), intent(in) :: at_r(:, :), dmats(:, :, :), orig_(3)
      real(dp), intent(out) :: val(3, ND)
      type(error_t), intent(inout) :: err
      type(trc_basis_t) :: b
      type(trc_pairlist_t) :: pl
      integer :: m, stat
      call trc_basis_from_json('basis_sets/cc-pvdz.json', size(zint), zint, at_r, b, err)
      if (err%has_error()) return
      call b%to_device()
      call pl%build(b, 1.0e-20_dp)
      call pl%to_device()
      do m = 1, ND
         call trc_dipole_trace(b, pl, orig_, dmats(:, :, m), val(:, m), stat)
      end do
      call pl%release()
      call b%release()
   end subroutine traces

   subroutine test_gradient(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      type(trc_pairlist_t) :: pl
      type(error_t) :: err
      real(dp), parameter :: H = 0.005_dp
      real(dp), parameter :: STEPS(4) = [H, 2.0_dp*H, -H, -2.0_dp*H]
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :), r(:, :), dmats(:, :, :), grad(:, :, :, :)
      real(dp) :: v(3, ND, 4), fd(3, ND), worst
      integer :: natm, n, i, j, m, iat, x, dev

      dev = trc_bind_device(0)
      call read_xyz('water.xyz', natm, zint, at_r)
      call trc_basis_from_json('basis_sets/cc-pvdz.json', natm, zint, at_r, b, err)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call b%to_device()
      call pl%build(b, 1.0e-20_dp)
      call pl%to_device()
      n = b%nao
      allocate (dmats(n, n, ND), grad(3, 3, ND, natm))
      do m = 1, ND
         do j = 1, n
            do i = 1, n
               dmats(i, j, m) = cos(real(m*(i + j), dp)) + sin(real(m*i*j, dp))
            end do
         end do
      end do
      !$acc enter data copyin(dmats)
      call trc_dipole_gradient(b, pl, ORIG, ND, dmats, grad)
      !$acc exit data delete(dmats)
      call pl%release()
      call b%release()

      worst = 0.0_dp
      do iat = 1, natm
         do x = 1, 3
            do i = 1, 4
               r = at_r
               r(x, iat) = r(x, iat) + STEPS(i)
               call traces(zint, r, dmats, ORIG, v(:, :, i), err)
               call check(error, .not. err%has_error(), err%get_message())
               if (allocated(error)) return
            end do
            fd = (8.0_dp*(v(:, :, 1) - v(:, :, 3)) - (v(:, :, 2) - v(:, :, 4)))/(12.0_dp*H)
            worst = max(worst, maxval(abs(fd - grad(x, :, :, iat))))
         end do
      end do
      call check(error, worst < 1.0e-8_dp, "worst deviation "//to_string(worst, "es10.2"))
   end subroutine test_gradient

   subroutine test_closed_forms(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp) :: dmu(3, 6), dalpha(6, 6), disp(3, 2, 1), mu
      real(dp), allocatable :: ir(:), act(:), rho(:)
      real(dp), parameter :: M1 = 1.0_dp, M2 = 19.0_dp, Q = 0.4_dp
      real(dp), parameter :: A4 = BOHR_TO_ANGSTROM**4

      ! The constant against the usual conversion, 42.2561 km/mol per (debye/angstrom)^2/amu (Gaussian's).
      call check(error, abs(IR_AU_TO_KM_MOL/(42.2561_dp*4.803204_dp**2) - 1.0_dp) < 1.0e-5_dp, &
                 "IR conversion: "//to_string(IR_AU_TO_KM_MOL, "f12.6"))
      if (allocated(error)) return

      ! A z-axis diatomic stretch: atoms move by mu/m, over sqrt(mu); charges +Q and -Q.
      mu = M1*M2/(M1 + M2)
      disp = 0.0_dp
      disp(3, 1, 1) = sqrt(mu)/M1
      disp(3, 2, 1) = -sqrt(mu)/M2
      dmu = 0.0_dp
      dmu(3, 3) = Q
      dmu(3, 6) = -Q
      call trc_vib_ir_intensities(dmu, disp, ir, err)
      call check(error, .not. err%has_error() .and. abs(ir(1)/(IR_AU_TO_KM_MOL*Q**2/mu) - 1.0_dp) < 1.0e-13_dp, &
                 "a diatomic's intensity is K q^2/mu")
      if (allocated(error)) return

      ! Atom 1 only, unit displacement along z: alpha' is column 3.
      disp = 0.0_dp
      disp(3, 1, 1) = 1.0_dp
      dalpha = 0.0_dp
      dalpha(1:3, 3) = 2.0_dp
      call trc_vib_raman_activities(dalpha, disp, act, rho, err)
      call check(error, abs(act(1) - 180.0_dp*A4) < 1.0e-12_dp .and. abs(rho(1)) < 1.0e-14_dp, &
                 "an isotropic tensor: 45 a^2, polarised")
      if (allocated(error)) return
      dalpha = 0.0_dp
      dalpha(4, 3) = 1.0_dp
      call trc_vib_raman_activities(dalpha, disp, act, rho, err)
      call check(error, abs(act(1) - 21.0_dp*A4) < 1.0e-12_dp .and. abs(rho(1) - 0.75_dp) < 1.0e-14_dp, &
                 "an off-diagonal tensor: 7 x 3, ratio 3/4")
      if (allocated(error)) return
      dalpha = 0.0_dp
      dalpha(3, 3) = 3.0_dp
      call trc_vib_raman_activities(dalpha, disp, act, rho, err)
      call check(error, abs(act(1) - 108.0_dp*A4) < 1.0e-12_dp .and. abs(rho(1) - 27.0_dp/81.0_dp) < 1.0e-14_dp, &
                 "a uniaxial tensor: 45 + 63, ratio 1/3")
      if (allocated(error)) return
      dalpha = 0.0_dp
      call trc_vib_raman_activities(dalpha, disp, act, rho, err)
      call check(error, act(1) <= 0.0_dp .and. abs(rho(1)) <= 0.0_dp, "an inactive mode: 0 and 0, not NaN")
      if (allocated(error)) return
      call trc_vib_ir_intensities(dmu(:, 1:3), disp, ir, err)
      call check(error, err%has_error(), "derivatives of another molecule are an error")
   end subroutine test_closed_forms

   subroutine test_rotation(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer, parameter :: PK(6) = [1, 2, 3, 1, 1, 2], PL(6) = [1, 2, 3, 2, 3, 3]
      real(dp) :: dmu(3, 6), dalpha(6, 6), disp(3, 2, 2), rot(3, 3), t(3, 3)
      real(dp) :: dmu2(3, 6), dalpha2(6, 6), disp2(3, 2, 2), aux(6, 6)
      real(dp), allocatable :: ir(:), act(:), rho(:), ir2(:), act2(:), rho2(:)
      integer :: i, j, a, m

      do j = 1, 6
         do i = 1, 6
            dalpha(i, j) = sin(real(3*i + 7*j, dp))
            if (i <= 3) dmu(i, j) = cos(real(5*i + 2*j, dp))
         end do
      end do
      disp = reshape([(sin(real(4*i + 1, dp)), i=1, 12)], [3, 2, 2])
      rot = matmul(reshape([0.8_dp, 0.6_dp, 0.0_dp, -0.6_dp, 0.8_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3]), &
                   reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.28_dp, 0.96_dp, 0.0_dp, -0.96_dp, 0.28_dp], [3, 3]))
      do m = 1, 2
         disp2(:, :, m) = matmul(rot, disp(:, :, m))
      end do
      dmu2 = matmul(rot, dmu)
      do j = 1, 6
         do m = 1, 6
            t(PK(m), PL(m)) = dalpha(m, j)
            t(PL(m), PK(m)) = dalpha(m, j)
         end do
         t = matmul(rot, matmul(t, transpose(rot)))
         do m = 1, 6
            aux(m, j) = t(PK(m), PL(m))
         end do
      end do
      do a = 1, 2
         dalpha2(:, 3*a - 2:3*a) = matmul(aux(:, 3*a - 2:3*a), transpose(rot))
         dmu2(:, 3*a - 2:3*a) = matmul(dmu2(:, 3*a - 2:3*a), transpose(rot))
      end do
      call trc_vib_ir_intensities(dmu, disp, ir, err)
      call trc_vib_ir_intensities(dmu2, disp2, ir2, err)
      call trc_vib_raman_activities(dalpha, disp, act, rho, err)
      call trc_vib_raman_activities(dalpha2, disp2, act2, rho2, err)
      call check(error, .not. err%has_error() .and. maxval(abs(ir2/ir - 1.0_dp)) < 1.0e-12_dp .and. &
                 maxval(abs(act2/act - 1.0_dp)) < 1.0e-12_dp .and. maxval(abs(rho2 - rho)) < 1.0e-12_dp, &
                 "a rotated molecule has the same intensities")
   end subroutine test_rotation

end module check_dipole_grad_suite

program check_dipole_grad
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_dipole_grad_suite, only: collect_check_dipole_grad
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_check_dipole_grad, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_dipole_grad
