module check_xc_chunks_suite
   !!
   !! How xc_drive sizes its chunks (src/xc/trc_xc.F90). With no caller budget the chunk is cut to what the free
   !! device memory holds less the reserve (`device_memory_set_cap` plays the free memory), counting every
   !! per-chunk array. For a GGA and a meta-GGA, closed and open shell, on water (6-31G*, a coarse grid cut into
   !! 64-point batches, density screening off so every batch is active) each case checks that
   !!  - the chunk count equals the one a greedy fill of the cap gives, from the test's own count of the arrays
   !!    (chi, grad chi x3, X and Z per spin, Y x3 per spin for a meta-GGA, the pair tiles D and V, eg and ng);
   !!    forgetting a term makes the chunks too large and the count too small;
   !!  - the largest chunk's size is the one that greedy fill gives, to the byte, and within the cap; a smaller
   !!    cap gives more chunks, an ample one a single chunk;
   !!  - E_xc, N and V_xc are the same in every chunking, and the same as a one-batch-per-chunk run on an explicit
   !!    budget (a caller's `budget` still overrides the memory).
   !! A fourth case: the grid's per-function maxima (`b_amax`, built on the device one thread per batch and shell)
   !! against the serial walk over points and shells with the gradient-carrying `collocation_shell`, to 1e-13
   !! (the host's exp and the device's differ in the last bit; the host build agrees exactly).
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
   use trc_xc, only: trc_xc_rks, trc_xc_uks, trc_xc_options, trc_xc_options_t, trc_xc_result_t, &
                     XC_NP_PAD, XC_NL_PAD, XC_CHUNK_RESERVE
   use trc_basis_json, only: trc_basis_from_json
   use trc_collocation, only: collocation_shell, NCART_MAX
   use trc_test_basis, only: read_xyz
   implicit none
   private
   public :: collect_check_xc_chunks

   real(dp), parameter :: TOL = 1.0e-12_dp
   !! Chunked against unchunked, relative to max|V|: only the order of the sums over grid points changes.

contains

   subroutine collect_check_xc_chunks(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("chunks follow the memory cap, GGA closed shell", test_gga_rks), &
                   new_unittest("chunks follow the memory cap, GGA open shell", test_gga_uks), &
                   new_unittest("chunks follow the memory cap, meta-GGA closed shell", test_mgga_rks), &
                   new_unittest("grid per-function maxima equal the serial walk", test_amax)]
   end subroutine collect_check_xc_chunks

   subroutine test_gga_rks(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, "pbe", 1)
   end subroutine test_gga_rks

   subroutine test_gga_uks(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, "pbe", 2)
   end subroutine test_gga_uks

   subroutine test_mgga_rks(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, "tpss", 1)
   end subroutine test_mgga_rks

   subroutine test_amax(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: bas
      type(dft_grid_t) :: grid
      type(trc_xc_grid_t) :: xg
      type(error_t) :: err
      integer, allocatable :: at_z(:)
      real(dp), allocatable :: r(:, :), amax(:)
      real(dp) :: cs(NCART_MAX), gs(3, NCART_MAX), d(3)
      integer :: nat, dev, nbad, ib, g, k, ish, kk, m, nc

      dev = trc_bind_device(0)
      call read_xyz("water.xyz", nat, at_z, r)
      call trc_basis_from_json("basis_sets/6-31gs.json", nat, at_z, r, bas, err, force_cart=.true.)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call dft_grid_build(r, at_z, grid, err, level=1)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call xg%build(grid%n_points, grid%coords, grid%weights, bas, max_pts=64, tol=1.0e-10_dp)

      ! The walk batch_maxima used to do, on the host: per batch, every point, every shell, the gradient discarded.
      ! The device's exp can differ from the host's in the last bit, so the comparison is to 1e-13 relative; the
      ! old and new device kernels were compared bit for bit by a probe when this was written (see the commit).
      allocate (amax(size(xg%b_amax)))
      amax = 0.0_dp
      do ib = 1, xg%nbatch
         do g = xg%b_off(ib), xg%b_off(ib + 1) - 1
            kk = xg%b_aooff(ib)
            do k = xg%b_shoff(ib), xg%b_shoff(ib + 1) - 1
               ish = xg%b_sh(k)
               d = xg%r(:, g) - bas%sh_r(:, ish)
               call collocation_shell(bas%sh_l(ish), bas%sh_np(ish), bas%sh_e(1:bas%sh_np(ish), ish), &
                                      bas%sh_c(1:bas%sh_np(ish), ish), d, cs, gs)
               nc = (bas%sh_l(ish) + 1)*(bas%sh_l(ish) + 2)/2
               do m = 1, nc
                  amax(kk) = max(amax(kk), abs(cs(m)))
                  kk = kk + 1
               end do
            end do
         end do
      end do
      nbad = count(abs(amax - xg%b_amax) > 1.0e-13_dp*amax)
      call check(error, nbad == 0, to_string(nbad)//" of "//to_string(size(amax))//" per-function maxima differ")
      call check(error, any(xg%b_amax > 0.0_dp), "no function has a nonzero maximum")
      call xg%release()
      call grid%destroy()
      call bas%release()
   end subroutine test_amax

   subroutine run_case(error, fname, nspin)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: fname
      integer, intent(in) :: nspin
      type(trc_basis_t) :: bas
      type(dft_grid_t) :: grid
      type(trc_xc_grid_t) :: xg
      type(trc_xc_functional_t) :: func
      type(trc_xc_result_t) :: ref, res, res_small, res_one
      type(error_t) :: err
      integer, allocatable :: at_z(:)
      real(dp), allocatable :: r(:, :), dmat(:, :, :), v_ref(:, :, :), v(:, :, :)
      integer(int64) :: prev_cap, ample, cap_bytes, w_one(2), wmax_expect, third
      integer :: nat, n, i, j, k, s, dev, nchunk_expect
      logical :: mgga

      dev = trc_bind_device(0)
      call read_xyz("water.xyz", nat, at_z, r)
      call trc_basis_from_json("basis_sets/6-31gs.json", nat, at_z, r, bas, err, force_cart=.true.)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call bas%to_device()
      n = bas%nao
      call dft_grid_build(r, at_z, grid, err, level=1)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call xg%build(grid%n_points, grid%coords, grid%weights, bas, max_pts=64, tol=1.0e-10_dp)
      call xg%to_device()
      call check(error, xg%nbatch >= 6, "grid cut into too few batches: "//to_string(xg%nbatch))
      if (allocated(error)) return
      call check(error, xc_functional_by_name(fname, func), "unknown functional "//fname)
      if (allocated(error)) return
      mgga = fname == "tpss"

      ! A positive semi-definite density per spin, from a fixed smooth C.
      allocate (dmat(n, n, nspin), v_ref(n, n, nspin), v(n, n, nspin))
      dmat = 0.0_dp
      do s = 1, nspin
         do k = 1, 5 - (s - 1)
            do j = 1, n
               do i = 1, n
                  dmat(i, j, s) = dmat(i, j, s) + 0.02_dp*sin(0.7_dp*real(i*k, dp) + 0.3_dp*real(s, dp)) &
                                  *sin(0.7_dp*real(j*k, dp) + 0.3_dp*real(s, dp))
               end do
            end do
         end do
      end do

      prev_cap = device_memory_cap()
      ample = XC_CHUNK_RESERVE + 64_int64*1024*1024*1024
      ! The reference: memory ample, one chunk.
      call device_memory_set_cap(ample)
      call run(nspin, ref, v_ref, trc_xc_options(rho_tol=0.0_dp))
      call check(error, ref%n_chunks == 1, "ample memory should give one chunk, got "//to_string(ref%n_chunks))

      ! The cap holds exactly the first third of the batches: a miscount of any array moves a chunk boundary.
      w_one = batch_bytes_range(xg, nspin, mgga)
      third = 0_int64
      do i = 1, xg%nbatch/3
         third = third + batch_bytes(xg, i, nspin, mgga)
      end do
      cap_bytes = XC_CHUNK_RESERVE + third
      call device_memory_set_cap(cap_bytes)
      call run(nspin, res, v, trc_xc_options(rho_tol=0.0_dp))
      call expected_chunks(xg, nspin, mgga, third, nchunk_expect, wmax_expect)
      call check(error, nchunk_expect > 1, "test cap does not split the grid: "//to_string(nchunk_expect))
      call check(error, res%n_chunks == nchunk_expect, "chunks "//to_string(res%n_chunks)//", the memory cap gives "// &
                 to_string(nchunk_expect))
      call check(error, 8_int64*res%chunk_doubles == wmax_expect, "largest chunk "//to_string(8_int64*res%chunk_doubles)// &
                 " bytes, the arrays' count gives "//to_string(wmax_expect))
      call check(error, 8_int64*res%chunk_doubles <= third, "a chunk is larger than the cap")
      call compare(error, ref, v_ref, res, v, "capped vs one chunk")

      ! Half the room again: more chunks, and still the same answer.
      call device_memory_set_cap(XC_CHUNK_RESERVE + w_one(2))
      call run(nspin, res_small, v, trc_xc_options(rho_tol=0.0_dp))
      call expected_chunks(xg, nspin, mgga, w_one(2), nchunk_expect, wmax_expect)
      call check(error, res_small%n_chunks == nchunk_expect, "one-batch cap: chunks "//to_string(res_small%n_chunks))
      call check(error, 8_int64*res_small%chunk_doubles == wmax_expect, "one-batch cap: largest chunk differs")
      call check(error, res_small%n_chunks > res%n_chunks, "a smaller cap did not give more chunks")
      call compare(error, ref, v_ref, res_small, v, "one-batch cap vs one chunk")

      ! An explicit budget overrides the memory: one batch per chunk at budget 1, whatever the cap.
      call device_memory_set_cap(ample)
      call run(nspin, res_one, v, trc_xc_options(rho_tol=0.0_dp, budget=1_int64))
      call check(error, res_one%n_chunks == xg%nbatch, "budget 1 should give one chunk per batch, got "// &
                 to_string(res_one%n_chunks))
      call compare(error, ref, v_ref, res_one, v, "explicit budget vs one chunk")
      call device_memory_set_cap(prev_cap)

      call xg%release()
      call grid%destroy()
      call bas%release()

   contains

      subroutine run(ns, result, vout, opt)
         integer, intent(in) :: ns
         type(trc_xc_result_t), intent(out) :: result
         real(dp), intent(out) :: vout(:, :, :)
         type(trc_xc_options_t), intent(in) :: opt
         if (ns == 1) then
            call trc_xc_rks(bas, xg, func, 2.0_dp*dmat(:, :, 1), vout(:, :, 1), result, opt)
         else
            call trc_xc_uks(bas, xg, func, dmat, vout, result, opt)
         end if
      end subroutine run

   end subroutine run_case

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

   function batch_bytes_range(xg, nspin, mgga) result(w)
      !! The bytes of the lightest and the heaviest batch, (1) and (2), counted from the grid's own shapes.
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: nspin
      logical, intent(in) :: mgga
      integer(int64) :: w(2)
      integer :: ib
      w = [huge(1_int64), 0_int64]
      do ib = 1, xg%nbatch
         w(1) = min(w(1), batch_bytes(xg, ib, nspin, mgga))
         w(2) = max(w(2), batch_bytes(xg, ib, nspin, mgga))
      end do
   end function batch_bytes_range

   function batch_bytes(xg, ib, nspin, mgga) result(bytes)
      !! One batch's share of the per-chunk arrays xc_drive allocates, counted here from the declarations
      !! (chi, gchi(3), xt, zt per spin, yt(3) per spin for a meta-GGA; dloc, vloc per spin on nlp^2 pairs;
      !! eg, ng per point), in bytes.
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: ib, nspin
      logical, intent(in) :: mgga
      integer(int64) :: bytes
      integer(int64) :: npp, nlp, ntile, nmat
      npp = ((xg%b_off(ib + 1) - xg%b_off(ib) + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
      nlp = ((xg%b_aooff(ib + 1) - xg%b_aooff(ib) + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      nmat = 1 + 3 + 2*nspin
      if (mgga) nmat = nmat + 3*nspin
      ntile = nmat*npp*nlp
      bytes = 8_int64*(ntile + 2_int64*nspin*nlp*nlp + 2_int64*(xg%b_off(ib + 1) - xg%b_off(ib)))
   end function batch_bytes

   subroutine expected_chunks(xg, nspin, mgga, cap_bytes, nchunk, wmax)
      !! Greedy fill of `cap_bytes` in batch order, at least one batch per chunk: the chunk count and the
      !! largest chunk's bytes.
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: nspin
      logical, intent(in) :: mgga
      integer(int64), intent(in) :: cap_bytes
      integer, intent(out) :: nchunk
      integer(int64), intent(out) :: wmax
      integer(int64) :: used, w
      integer :: ib
      nchunk = 1
      used = 0
      wmax = 0
      do ib = 1, xg%nbatch
         w = batch_bytes(xg, ib, nspin, mgga)
         if (used + w > cap_bytes .and. used > 0) then
            nchunk = nchunk + 1
            used = 0
         end if
         used = used + w
         wmax = max(wmax, used)
      end do
   end subroutine expected_chunks

end module check_xc_chunks_suite

program check_xc_chunks
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_xc_chunks_suite, only: collect_check_xc_chunks
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_xc_chunks, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_xc_chunks
