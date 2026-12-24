module check_giao_ints_suite
   !! The integrals of the magnetic-field derivative over gauge-including orbitals (trc_giao, trc_giao_k), element by
   !! element against libcint's (test/pyscf_refs/giao_ints.ref, generate.py's gen_giao_ints). Three atoms off every
   !! axis with s, p and d shells, so that every class of the exchange kernels has quartets on distinct centres. The
   !! reference carries the basis as libcint's own tables and the two densities, which are random numbers: an element
   !! of a contracted integral that is wrong changes the contraction.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t
   use trc_eri, only: trc_eri_t
   use trc_mdj, only: trc_mdj_t
   use trc_decontract, only: trc_decontract_options_t
   use trc_giao, only: giao_pair_matrices, giao_nuclear, giao_coulomb, giao_moments
   use trc_giao_k, only: giao_k_exchange
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_vector, ref_read_matrix, ref_read_matrix3
   implicit none
   private
   public :: collect_giao_ints

   real(dp), parameter :: TOL = 1.0e-11_dp
   !! Relative to the largest element; measured 1e-14 to 1e-13.
   real(dp), parameter :: THRESH = 1.0e-14_dp

   type :: fixture_t
      !! What the reference file holds.
      type(trc_basis_t) :: b
      type(trc_pairlist_t) :: p
      integer :: n = 0
      real(dp), allocatable :: d(:, :), dfield(:, :, :)
      real(dp), allocatable :: angular(:, :, :), overlap(:, :, :), kinetic(:, :, :), nuclear(:, :, :)
      real(dp), allocatable :: coulomb(:, :, :), exchange(:, :, :), dia(:, :, :), para(:, :, :)
   end type fixture_t

contains

   subroutine collect_giao_ints(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("angular momentum, overlap and kinetic matrices", test_pairs), &
                  new_unittest("nuclear attraction", test_nuclear), &
                  new_unittest("Coulomb matrix of a density", test_coulomb), &
                  new_unittest("exchange matrix of a density", test_exchange), &
                  new_unittest("nuclear-moment integrals contracted with densities", test_moments) &
                  ]
   end subroutine collect_giao_ints

   subroutine load(f)
      type(fixture_t), intent(out) :: f
      integer :: u, natm, nbas, nenv
      real(dp), allocatable :: atm(:), bas(:), env(:)
      call ref_require('giao_ints.ref', u)
      call ref_read_int(u, 'NATM', natm)
      call ref_read_int(u, 'NBAS', nbas)
      call ref_read_int(u, 'NENV', nenv)
      call ref_read_int(u, 'NAO', f%n)
      allocate (atm(6*natm), bas(8*nbas), env(nenv))
      call ref_read_vector(u, 'ATM', 6*natm, atm)
      call ref_read_vector(u, 'BAS', 8*nbas, bas)
      call ref_read_vector(u, 'ENV', nenv, env)
      allocate (f%d(f%n, f%n), f%dfield(f%n, f%n, 3), f%angular(f%n, f%n, 3), f%overlap(f%n, f%n, 3))
      allocate (f%kinetic(f%n, f%n, 3), f%nuclear(f%n, f%n, 3), f%coulomb(f%n, f%n, 3), f%exchange(f%n, f%n, 3))
      allocate (f%dia(3, 3, natm), f%para(3, 3, natm))
      call ref_read_matrix(u, 'D', f%n, f%n, f%d)
      call ref_read_matrix3(u, 'DFIELD', f%n, f%n, 3, f%dfield)
      call ref_read_matrix3(u, 'ANGULAR', f%n, f%n, 3, f%angular)
      call ref_read_matrix3(u, 'OVERLAP', f%n, f%n, 3, f%overlap)
      call ref_read_matrix3(u, 'KINETIC', f%n, f%n, 3, f%kinetic)
      call ref_read_matrix3(u, 'NUCLEAR', f%n, f%n, 3, f%nuclear)
      call ref_read_matrix3(u, 'COULOMB', f%n, f%n, 3, f%coulomb)
      call ref_read_matrix3(u, 'EXCHANGE', f%n, f%n, 3, f%exchange)
      call ref_read_matrix3(u, 'DIA', 3, 3, natm, f%dia)
      call ref_read_matrix3(u, 'PARA', 3, 3, natm, f%para)
      call ref_close(u)
      call f%b%from_libcint(nint(atm), natm, nint(bas), nbas, env)
      call f%b%to_device()
      call f%p%build(f%b, THRESH)
      call f%p%to_device()
   end subroutine load

   subroutine release(f)
      type(fixture_t), intent(inout) :: f
      call f%p%release()
      call f%b%release()
   end subroutine release

   subroutine compare(error, what, a, ref)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: what
      real(dp), intent(in) :: a(:, :, :), ref(:, :, :)
      real(dp) :: worst
      worst = maxval(abs(a - ref))/maxval(abs(ref))
      ! all() per element: maxval skips a NaN.
      call check(error, all(abs(a - ref) < TOL*maxval(abs(ref))), &
                 what//" differs from libcint by "//to_string(worst, "es10.2")//" of its largest element")
   end subroutine compare

   subroutine test_pairs(error)
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: f
      real(dp), allocatable :: h(:, :, :), s(:, :, :)
      call load(f)
      allocate (h(f%n, f%n, 3), s(f%n, f%n, 3), source=0.0_dp)
      !$acc enter data copyin(h) create(s)
      call giao_pair_matrices(f%b, f%p, 1.0_dp, 0.0_dp, h, s)
      !$acc update self(h, s)
      call compare(error, "r x grad", h, f%angular)
      if (.not. allocated(error)) call compare(error, "the overlap derivative", s, f%overlap)
      h = 0.0_dp
      !$acc update device(h)
      call giao_pair_matrices(f%b, f%p, 0.0_dp, 1.0_dp, h, s)
      !$acc exit data copyout(h) delete(s)
      if (.not. allocated(error)) call compare(error, "the kinetic derivative", h, f%kinetic)
      call release(f)
   end subroutine test_pairs

   subroutine test_nuclear(error)
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: f
      real(dp), allocatable :: h(:, :, :)
      call load(f)
      allocate (h(f%n, f%n, 3), source=0.0_dp)
      !$acc enter data copyin(h)
      call giao_nuclear(f%b, f%p, 1.0_dp, h)
      !$acc exit data copyout(h)
      call compare(error, "the nuclear-attraction derivative", h, f%nuclear)
      call release(f)
   end subroutine test_nuclear

   subroutine test_coulomb(error)
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: f
      type(trc_eri_t) :: eri
      type(trc_mdj_t) :: md
      type(trc_decontract_options_t) :: unsplit
      real(dp), allocatable :: h(:, :, :), d(:, :)
      call load(f)
      d = f%d
      allocate (h(f%n, f%n, 3), source=0.0_dp)
      unsplit%diffuse = .false.
      call eri%build(f%b, THRESH, decontract=unsplit)
      call md%build(f%b, eri%bins, eri%thresh)
      !$acc enter data copyin(h, d)
      call giao_coulomb(md, f%n, d, 1.0_dp, h)
      !$acc exit data copyout(h) delete(d)
      call compare(error, "the Coulomb derivative", h, f%coulomb)
      call md%release()
      call eri%release()
      call release(f)
   end subroutine test_coulomb

   subroutine test_exchange(error)
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: f
      type(trc_eri_t) :: eri
      type(trc_decontract_options_t) :: unsplit
      real(dp), allocatable :: h(:, :, :), d(:, :)
      call load(f)
      d = f%d
      allocate (h(f%n, f%n, 3), source=0.0_dp)
      unsplit%diffuse = .false.
      call eri%build(f%b, THRESH, decontract=unsplit)
      !$acc enter data copyin(h, d)
      call giao_k_exchange(f%b, eri%bins, eri%pairs, THRESH, d, d, 1.0_dp, h)
      !$acc exit data copyout(h) delete(d)
      call compare(error, "the exchange derivative", h, f%exchange)
      call eri%release()
      call release(f)
   end subroutine test_exchange

   subroutine test_moments(error)
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: f
      real(dp), allocatable :: sigma(:, :, :), d(:, :, :), df(:, :, :)
      integer :: nlaunch
      call load(f)
      allocate (sigma, mold=f%dia)
      d = spread(f%d, 3, 1)
      df = f%dfield
      !$acc enter data copyin(d, df)
      call giao_moments(f%b, f%p, .false., 1, d, sigma, nlaunch)
      call compare(error, "the diamagnetic contraction", sigma, f%dia)
      call giao_moments(f%b, f%p, .true., 3, df, sigma, nlaunch)
      !$acc exit data delete(d, df)
      if (.not. allocated(error)) call compare(error, "the paramagnetic contraction", sigma, f%para)
      call release(f)
   end subroutine test_moments

end module check_giao_ints_suite

program check_giao_ints
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_giao_ints_suite, only: collect_giao_ints
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_giao_ints, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_giao_ints
