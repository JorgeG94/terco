module check_xc_cache_suite
   !!
   !! The resident basis values of trc_xc_chi_cache_t (src/xc/trc_xc.F90): an SCF's XC builds collocate once and
   !! reuse chi and grad chi. On water (6-31G*, a coarse grid cut into 64-point batches) each case compares the
   !! cached path with the uncached one to 1e-12 (E_xc, N, V_xc):
   !!  - two different densities through one cache: the first call builds it, the second and a repeat of the first
   !!    reuse it (GGA closed and open shell, meta-GGA);
   !!  - a cache split over several chunks by a memory cap, then used under another cap: the plan it was built
   !!    with is followed;
   !!  - a density whose screening keeps other batches than the first one's: the cache is rebuilt, not reused;
   !!  - a different grid through the same cache object: rebuilt, never the old tiles;
   !!  - a cache that does not fit its limit is not made, and the result is the plain one.
   !! Run from test/.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_error, only: error_t
   use trc_device_memory, only: device_memory_set_cap, device_memory_cap
   use trc_dft_grid, only: dft_grid_t, dft_grid_build
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name
   use trc_xc, only: trc_xc_rks, trc_xc_uks, trc_xc_options, trc_xc_options_t, trc_xc_result_t, trc_xc_resident_release, &
                     trc_xc_resident_chunks, trc_xc_resident_filled, trc_xc_resident_builds, trc_xc_resident_hits, XC_CHUNK_RESERVE
   use trc_basis_json, only: trc_basis_from_json
   use trc_test_basis, only: read_xyz
   implicit none
   private
   public :: collect_check_xc_cache

   real(dp), parameter :: TOL = 1.0e-12_dp

contains

   subroutine collect_check_xc_cache(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("two densities through one cache, GGA closed shell", test_gga_rks), &
                   new_unittest("two densities through one cache, GGA open shell", test_gga_uks), &
                   new_unittest("two densities through one cache, meta-GGA", test_mgga_rks), &
                   new_unittest("cache follows its chunk plan under another memory cap", test_chunk_plan), &
                   new_unittest("cache is rebuilt when the screened set or the grid changes", test_invalidate), &
                   new_unittest("cache over its limit is not made", test_limit), &
                   new_unittest("cache is given back when the memory falls below its plan", test_shrink)]
   end subroutine collect_check_xc_cache

   subroutine test_gga_rks(error)
      type(error_type), allocatable, intent(out) :: error
      call two_densities(error, "pbe", 1)
   end subroutine test_gga_rks

   subroutine test_gga_uks(error)
      type(error_type), allocatable, intent(out) :: error
      call two_densities(error, "pbe", 2)
   end subroutine test_gga_uks

   subroutine test_mgga_rks(error)
      type(error_type), allocatable, intent(out) :: error
      call two_densities(error, "tpss", 1)
   end subroutine test_mgga_rks

   subroutine setup(error, level, max_pts, fname, bas, grid, xg, func, dmat1, dmat2)
      !! Water, its grid cut into batches, the functional and two different positive semi-definite densities.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: level, max_pts
      character(len=*), intent(in) :: fname
      type(trc_basis_t), intent(out) :: bas
      type(dft_grid_t), intent(out) :: grid
      type(trc_xc_grid_t), intent(out) :: xg
      type(trc_xc_functional_t), intent(out) :: func
      real(dp), allocatable, intent(out) :: dmat1(:, :, :), dmat2(:, :, :)
      type(error_t) :: err
      integer, allocatable :: at_z(:)
      real(dp), allocatable :: r(:, :)
      integer :: nat, n, i, j, k, s, dev

      dev = trc_bind_device(0)
      call read_xyz("water.xyz", nat, at_z, r)
      call trc_basis_from_json("basis_sets/6-31gs.json", nat, at_z, r, bas, err, force_cart=.true.)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call bas%to_device()
      n = bas%nao
      call dft_grid_build(r, at_z, grid, err, level=level)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call xg%build(grid%n_points, grid%coords, grid%weights, bas, max_pts=max_pts, tol=1.0e-10_dp)
      call xg%to_device()
      call check(error, xc_functional_by_name(fname, func), "unknown functional "//fname)
      if (allocated(error)) return
      allocate (dmat1(n, n, 2), dmat2(n, n, 2))
      dmat1 = 0.0_dp
      dmat2 = 0.0_dp
      do s = 1, 2
         do k = 1, 5 - (s - 1)
            do j = 1, n
               do i = 1, n
                  dmat1(i, j, s) = dmat1(i, j, s) + 0.02_dp*sin(0.7_dp*real(i*k, dp) + 0.3_dp*real(s, dp)) &
                                   *sin(0.7_dp*real(j*k, dp) + 0.3_dp*real(s, dp))
                  dmat2(i, j, s) = dmat2(i, j, s) + 0.015_dp*cos(0.5_dp*real(i*k, dp) + 0.2_dp*real(s, dp)) &
                                   *cos(0.5_dp*real(j*k, dp) + 0.2_dp*real(s, dp))
               end do
            end do
         end do
      end do
   end subroutine setup

   subroutine teardown(bas, grid, xg)
      type(trc_basis_t), intent(inout) :: bas
      type(dft_grid_t), intent(inout) :: grid
      type(trc_xc_grid_t), intent(inout) :: xg
      call xg%release()
      call grid%destroy()
      call bas%release()
   end subroutine teardown

   subroutine xc_run(bas, xg, func, nspin, dmat, opt, result, v)
      !! One E_xc/V_xc, closed shell from the alpha density doubled.
      type(trc_basis_t), intent(in) :: bas
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      integer, intent(in) :: nspin
      real(dp), intent(in) :: dmat(:, :, :)
      type(trc_xc_options_t), intent(in) :: opt
      type(trc_xc_result_t), intent(out) :: result
      real(dp), intent(out) :: v(:, :, :)
      if (nspin == 1) then
         call trc_xc_rks(bas, xg, func, 2.0_dp*dmat(:, :, 1), v(:, :, 1), result, opt)
      else
         call trc_xc_uks(bas, xg, func, dmat, v, result, opt)
      end if
   end subroutine xc_run

   subroutine compare(error, ref, v_ref, res, v, what)
      type(error_type), allocatable, intent(inout) :: error
      type(trc_xc_result_t), intent(in) :: ref, res
      real(dp), intent(in) :: v_ref(:, :, :), v(:, :, :)
      character(len=*), intent(in) :: what
      real(dp) :: vmax
      vmax = maxval(abs(v_ref))
      call check(error, abs(res%exc - ref%exc) <= TOL*abs(ref%exc), what//": E_xc differs by "// &
                 to_string(abs(res%exc - ref%exc)))
      call check(error, abs(res%nelec - ref%nelec) <= TOL*abs(ref%nelec), what//": N differs")
      call check(error, maxval(abs(v - v_ref)) <= TOL*vmax, what//": V_xc differs by "//to_string(maxval(abs(v - v_ref))))
   end subroutine compare

   subroutine two_densities(error, fname, nspin)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: fname
      integer, intent(in) :: nspin
      type(trc_basis_t) :: bas
      type(dft_grid_t) :: grid
      type(trc_xc_grid_t) :: xg
      type(trc_xc_functional_t) :: func
      type(trc_xc_result_t) :: ref1, ref2, res
      real(dp), allocatable :: dmat1(:, :, :), dmat2(:, :, :), vr1(:, :, :), vr2(:, :, :), v(:, :, :)
      type(trc_xc_options_t) :: opt, optc
      integer :: n

      call setup(error, 1, 64, fname, bas, grid, xg, func, dmat1, dmat2)
      if (allocated(error)) return
      n = bas%nao
      allocate (vr1(n, n, nspin), vr2(n, n, nspin), v(n, n, nspin))
      opt = trc_xc_options(rho_tol=0.0_dp)
      optc = trc_xc_options(rho_tol=0.0_dp, resident=.true.)
      call xc_run(bas, xg, func, nspin, dmat1, opt, ref1, vr1)
      call xc_run(bas, xg, func, nspin, dmat2, opt, ref2, vr2)
      call check(error, maxval(abs(vr1 - vr2)) > 1.0e-4_dp*maxval(abs(vr1)), "the two densities give one potential")

      call xc_run(bas, xg, func, nspin, dmat1, optc, res, v)
      call check(error, trc_xc_resident_filled(), "the first call did not fill the cache")
      call compare(error, ref1, vr1, res, v, "cache build")
      call check(error, trc_xc_resident_builds() == 1 .and. trc_xc_resident_hits() == 0, "first call: not one build and no hit")
      call xc_run(bas, xg, func, nspin, dmat2, optc, res, v)
      call compare(error, ref2, vr2, res, v, "second density from the cache")
      call check(error, trc_xc_resident_builds() == 1 .and. trc_xc_resident_hits() == 1, "second call did not reuse the cache: "// &
                 to_string(trc_xc_resident_builds())//" builds, "//to_string(trc_xc_resident_hits())//" hits")
      call xc_run(bas, xg, func, nspin, dmat1, optc, res, v)
      call compare(error, ref1, vr1, res, v, "first density again from the cache")
      call check(error, trc_xc_resident_builds() == 1 .and. trc_xc_resident_hits() == 2, "third call did not reuse the cache")
      call trc_xc_resident_release()
      call check(error, .not. trc_xc_resident_filled() .and. trc_xc_resident_chunks() == 0, "release left the tiles")
      call teardown(bas, grid, xg)
   end subroutine two_densities

   subroutine test_chunk_plan(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: bas
      type(dft_grid_t) :: grid
      type(trc_xc_grid_t) :: xg
      type(trc_xc_functional_t) :: func
      type(trc_xc_result_t) :: ref1, ref2, res, res2
      real(dp), allocatable :: dmat1(:, :, :), dmat2(:, :, :), vr1(:, :, :), vr2(:, :, :), v(:, :, :)
      type(trc_xc_options_t) :: opt, optc
      integer(int64) :: prev_cap
      integer :: n

      call setup(error, 1, 64, "pbe", bas, grid, xg, func, dmat1, dmat2)
      if (allocated(error)) return
      n = bas%nao
      allocate (vr1(n, n, 1), vr2(n, n, 1), v(n, n, 1))
      opt = trc_xc_options(rho_tol=0.0_dp)
      optc = trc_xc_options(rho_tol=0.0_dp, resident=.true., resident_limit=1024_int64*1024*1024)
      prev_cap = device_memory_cap()
      call device_memory_set_cap(XC_CHUNK_RESERVE + 64_int64*1024*1024*1024)
      call xc_run(bas, xg, func, 1, dmat1, opt, ref1, vr1)
      call xc_run(bas, xg, func, 1, dmat2, opt, ref2, vr2)
      ! A cap that leaves room for a few batches' work arrays at a time: several chunks.
      call device_memory_set_cap(XC_CHUNK_RESERVE + 400_int64*1024)
      ! The cap plays the free memory, which a cache that size would never be offered; its own limit says yes.
      call xc_run(bas, xg, func, 1, dmat1, optc, res, v)
      call check(error, res%n_chunks > 2, "the cap does not split the cached build: "//to_string(res%n_chunks))
      call check(error, trc_xc_resident_chunks() == res%n_chunks, "the stored plan has "// &
                 to_string(trc_xc_resident_chunks())//" chunks, the build ran "//to_string(res%n_chunks))
      call compare(error, ref1, vr1, res, v, "chunked cache build")
      ! Ample memory now: the stored plan is still the plan.
      call device_memory_set_cap(XC_CHUNK_RESERVE + 64_int64*1024*1024*1024)
      call xc_run(bas, xg, func, 1, dmat2, optc, res2, v)
      call check(error, res2%n_chunks == res%n_chunks, "the cached call changed the chunking")
      call compare(error, ref2, vr2, res2, v, "chunked cache reuse")
      call device_memory_set_cap(prev_cap)
      call trc_xc_resident_release()
      call teardown(bas, grid, xg)
   end subroutine test_chunk_plan

   subroutine test_invalidate(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: bas
      type(dft_grid_t) :: grid
      type(trc_xc_grid_t) :: xg, xg2
      type(trc_xc_functional_t) :: func
      type(trc_xc_result_t) :: ref, res
      real(dp), allocatable :: dmat1(:, :, :), dmat2(:, :, :), vr(:, :, :), v(:, :, :)
      type(trc_xc_options_t) :: opt, optc
      type(error_t) :: err
      type(dft_grid_t) :: grid2
      integer, allocatable :: at_z(:)
      real(dp), allocatable :: r(:, :)
      integer :: n, nat, nskip1

      call setup(error, 1, 64, "pbe", bas, grid, xg, func, dmat1, dmat2)
      if (allocated(error)) return
      n = bas%nao
      allocate (vr(n, n, 1), v(n, n, 1))
      ! Screening on: the first call keeps most batches, the second (a looser tolerance) fewer.
      opt = trc_xc_options(rho_tol=1.0e-8_dp)
      optc = trc_xc_options(rho_tol=1.0e-8_dp, resident=.true.)
      call xc_run(bas, xg, func, 1, dmat1, optc, res, v)
      call check(error, trc_xc_resident_filled(), "no cache after the first call")
      nskip1 = res%n_skipped
      opt = trc_xc_options(rho_tol=1.0e-4_dp)
      optc = trc_xc_options(rho_tol=1.0e-4_dp, resident=.true.)
      call xc_run(bas, xg, func, 1, dmat1, opt, ref, vr)
      call xc_run(bas, xg, func, 1, dmat1, optc, res, v)
      call check(error, ref%n_skipped /= nskip1, "the looser tolerance kept the same batches: the case tests nothing")
      call check(error, res%n_skipped == ref%n_skipped, "the cached call kept other batches than the plain one")
      call compare(error, ref, vr, res, v, "other screened set")
      ! The same batches on points that moved a hair: only the grid's own sums tell it from the cached one.
      call read_xyz("water.xyz", nat, at_z, r)
      call dft_grid_build(r, at_z, grid2, err, level=1)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call xg2%build(grid2%n_points, grid2%coords, grid2%weights, bas, max_pts=64, tol=1.0e-10_dp)
      xg2%r = xg2%r*(1.0_dp + 1.0e-6_dp)
      call xg2%to_device()
      call check(error, xg2%nbatch == xg%nbatch .and. xg2%npts == xg%npts, "the moved grid changed shape: the case tests nothing")
      opt = trc_xc_options(rho_tol=0.0_dp)
      optc = trc_xc_options(rho_tol=0.0_dp, resident=.true.)
      call xc_run(bas, xg, func, 1, dmat2, optc, res, v)
      call xc_run(bas, xg2, func, 1, dmat2, opt, ref, vr)
      call xc_run(bas, xg2, func, 1, dmat2, optc, res, v)
      call compare(error, ref, vr, res, v, "moved grid, same shape")
      call xg2%release()
      call grid2%destroy()
      ! A different grid through the same cache object.
      call read_xyz("water.xyz", nat, at_z, r)
      call dft_grid_build(r, at_z, grid2, err, level=2)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call xg2%build(grid2%n_points, grid2%coords, grid2%weights, bas, max_pts=48, tol=1.0e-10_dp)
      call xg2%to_device()
      call check(error, xg2%nbatch /= xg%nbatch, "the second grid has as many batches as the first")
      opt = trc_xc_options(rho_tol=0.0_dp)
      optc = trc_xc_options(rho_tol=0.0_dp, resident=.true.)
      call xc_run(bas, xg2, func, 1, dmat2, opt, ref, vr)
      call xc_run(bas, xg2, func, 1, dmat2, optc, res, v)
      call compare(error, ref, vr, res, v, "other grid")
      call trc_xc_resident_release()
      call xg2%release()
      call grid2%destroy()
      call teardown(bas, grid, xg)
   end subroutine test_invalidate

   subroutine test_limit(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: bas
      type(dft_grid_t) :: grid
      type(trc_xc_grid_t) :: xg
      type(trc_xc_functional_t) :: func
      type(trc_xc_result_t) :: ref, res
      real(dp), allocatable :: dmat1(:, :, :), dmat2(:, :, :), vr(:, :, :), v(:, :, :)
      type(trc_xc_options_t) :: opt, optc
      integer :: n

      call setup(error, 1, 64, "pbe", bas, grid, xg, func, dmat1, dmat2)
      if (allocated(error)) return
      n = bas%nao
      allocate (vr(n, n, 1), v(n, n, 1))
      opt = trc_xc_options(rho_tol=0.0_dp)
      optc = trc_xc_options(rho_tol=0.0_dp, resident=.true., resident_limit=1024_int64)
      call xc_run(bas, xg, func, 1, dmat1, opt, ref, vr)
      call xc_run(bas, xg, func, 1, dmat1, optc, res, v)
      call check(error, trc_xc_resident_chunks() == 0 .and. .not. trc_xc_resident_filled(), "a cache over its limit was made")
      call compare(error, ref, vr, res, v, "cache over its limit")
      call teardown(bas, grid, xg)
   end subroutine test_limit

   subroutine test_shrink(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: bas
      type(dft_grid_t) :: grid
      type(trc_xc_grid_t) :: xg
      type(trc_xc_functional_t) :: func
      type(trc_xc_result_t) :: ref, res
      real(dp), allocatable :: dmat1(:, :, :), dmat2(:, :, :), vr(:, :, :), v(:, :, :)
      type(trc_xc_options_t) :: opt, optc
      integer(int64) :: prev_cap
      integer :: n

      call setup(error, 1, 64, "pbe", bas, grid, xg, func, dmat1, dmat2)
      if (allocated(error)) return
      n = bas%nao
      allocate (vr(n, n, 1), v(n, n, 1))
      opt = trc_xc_options(rho_tol=0.0_dp)
      optc = trc_xc_options(rho_tol=0.0_dp, resident=.true.)
      prev_cap = device_memory_cap()
      call device_memory_set_cap(XC_CHUNK_RESERVE + 64_int64*1024*1024*1024)
      call xc_run(bas, xg, func, 1, dmat1, opt, ref, vr)
      call xc_run(bas, xg, func, 1, dmat1, optc, res, v)
      call check(error, trc_xc_resident_filled() .and. res%n_chunks == 1, "the ample build is not one filled chunk")
      ! The memory the plan was sized for is gone: the next call must not replay it.
      call device_memory_set_cap(XC_CHUNK_RESERVE + 400_int64*1024)
      call xc_run(bas, xg, func, 1, dmat1, opt, ref, vr)
      call xc_run(bas, xg, func, 1, dmat1, optc, res, v)
      call check(error, .not. trc_xc_resident_filled(), "the cache was kept though the memory fell below its plan")
      call check(error, trc_xc_resident_hits() == 0, "the shrunk call counted as a reuse")
      call check(error, res%n_chunks > 1, "the shrunk call still ran one chunk: "//to_string(res%n_chunks))
      call compare(error, ref, vr, res, v, "after the memory shrank")
      call device_memory_set_cap(prev_cap)
      call trc_xc_resident_release()
      call teardown(bas, grid, xg)
   end subroutine test_shrink

end module check_xc_cache_suite

program check_xc_cache
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_xc_cache_suite, only: collect_check_xc_cache
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_xc_cache, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_xc_cache
