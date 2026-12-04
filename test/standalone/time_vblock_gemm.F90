module vblock_gemm_probe_support
   !! The helpers of `time_vblock_gemm`: the environment, deterministic synthetic data, and the log line of one timed section
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   implicit none
   private
   public :: env_int, fill_synthetic, log_rate, log_energy

contains

   function env_int(name, default) result(value)
      !! The integer in the environment variable `name`, or `default` when it is unset, blank or not a positive integer
      character(len=*), intent(in) :: name
      integer, intent(in) :: default
      integer :: value

      character(len=64) :: buffer
      integer :: ios, parsed, length

      value = default
      call get_environment_variable(name, buffer, length, ios)
      if (ios /= 0 .or. length < 1) return
      read (buffer(1:min(length, len(buffer))), *, iostat=ios) parsed
      if (ios == 0 .and. parsed > 0) value = parsed
   end function env_int

   subroutine fill_synthetic(x)
      !! A deterministic array of values in (-0.5, 0.5) mixed enough that no GEMM sees a trivial operand. A plain host loop:
      !! the caller sends it with `enter data copyin`
      real(dp), intent(out) :: x(:)

      integer(int64) :: i

      do i = 1, size(x, kind=int64)
         x(i) = 1.0e-3_dp*real(mod(i*7919_int64, 1009_int64) - 504, dp)
      end do
   end subroutine fill_synthetic

   subroutine log_rate(name, dims, calls_seconds, flops)
      !! One line: the section, the shape, the best and the mean seconds of a call, GFLOP per call and TFLOP/s at the best time
      character(len=*), intent(in) :: name, dims
      real(dp), intent(in) :: calls_seconds(:)
      real(dp), intent(in) :: flops

      real(dp) :: best, mean
      character(len=400) :: line

      best = minval(calls_seconds)
      mean = sum(calls_seconds)/real(size(calls_seconds), dp)
      write (line, "(a,a,a,a,es10.3,a,es10.3,a,es10.3,a,f9.3,a)") trim(name), "  ", trim(dims), "  seconds best ", best, &
         " mean ", mean, "  GFLOP/call ", flops/1.0e9_dp, "  TFLOP/s ", flops/max(best, tiny(1.0_dp))/1.0e12_dp, " (at best)"
      call global_logger%info(trim(line))
   end subroutine log_rate

   subroutine log_energy(name, dims, calls_seconds, entries)
      !! One line for the energy kernel: the section, the shape, the best and the mean seconds and the entries per second at the
      !! best time (an entry is one (a, b, c, occupied triple) cell: 18 strided reads of Q and the V/D/R algebra)
      character(len=*), intent(in) :: name, dims
      real(dp), intent(in) :: calls_seconds(:)
      integer(int64), intent(in) :: entries

      real(dp) :: best, mean
      character(len=400) :: line

      best = minval(calls_seconds)
      mean = sum(calls_seconds)/real(size(calls_seconds), dp)
      write (line, "(a,a,a,a,es10.3,a,es10.3,a,es10.3,a,es10.3,a,f8.4)") trim(name), "  ", trim(dims), "  seconds best ", best, &
         " mean ", mean, "  entries ", real(entries, dp), "  entries/s ", real(entries, dp)/max(best, tiny(1.0_dp)), " (at best)  ns/entry ", &
         1.0e9_dp*best/real(max(entries, 1_int64), dp)
      call global_logger%info(trim(line))
   end subroutine log_energy

end module vblock_gemm_probe_support

program time_vblock_gemm
   !! The GEMM rates the vblock (T) (src/post_hf/ccsd/trc_rccsd_triples_vblock.F90) runs at, on synthetic data and the shapes
   !! and batching of the routine: not a test (nothing is asserted, ctest never runs it), a tool for the maintainer on a GPU
   !! build. One warm-up call and a device sync before each timed section, a sync after every call (`la%sync()`, as the
   !! routine's `lap`), each section timed `repeats` times.
   !!
   !!   env (defaults fit a 16 GB V100):  VBLOCK_O 42, VBLOCK_V 1590, VBLOCK_NAUX 3328, VBLOCK_M 16, VBLOCK_BO 4,
   !!                                      VBLOCK_REPEATS 3, VBLOCK_SQUARE 8192 (the reference DGEMM's n, the "square" section)
   !!   sections:
   !!     products  ONE strided batched GEMM of the T product: M = m^2, N = m bo, K = v + o, count = bo, A stride m^2 K,
   !!               B stride 0 (K x m bo, shared), C stride m^2 m bo (what block_products issues per r3)
   !!     slices    the slice build: (o m) x (v m) x naux, A = the b_ov rows of a tile out of the whole (o v, naux) array
   !!               (lda = o v), B the packed rows slot (v m, naux), as stage_slice
   !!     vmu       the (ov|ov) block of a unit: (3 o m) x (3 o m) x naux, A and B the same gathered rows (N, T)
   !!     square    one n x n x n DGEMM, the rate the others are read against
   !!     block triple  the routine's own `block_products` of one block triple of three distinct tiles and three distinct blocks:
   !!               the real sequence of 18 (1 + bo) strided batched products (the two terms of U: three frames, six kinds, 1 + bo products each) on arrays
   !!               at their slot offsets, issued back to back and synced ONCE, so the launch overhead of small calls shows
   !!               (0.21 GFLOP per call at m 16, bo 4). m and bo are clipped to nv/3 and no/3 for the three distinct tiles
   !!     energy    the routine's own two energy kernels (`block_energy`) on synthetic Q and vmu of the sizes of that block
   !!               triple: every one of the m^3 bo^3 cells reads 18 strided values of Q; seconds, entries per second and ns per entry
   !!   Run it directly on the device build, e.g. `CUDA_VISIBLE_DEVICES=1 VBLOCK_M=32 VBLOCK_BO=8 ./time_vblock_gemm`; on the
   !! host build it runs and the rates mean nothing.
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use pic_timer, only: timer_type
   use trc_api, only: trc_bind_device
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_rccsd_triples_vblock, only: rccsd_triples_vblock_probe, trc_rccsd_triples_vblock_probe_t
   use vblock_gemm_probe_support, only: env_int, fill_synthetic, log_rate, log_energy
   implicit none

   type(trc_linalg_t) :: la
   type(trc_gemm_batch_t) :: g
   type(timer_type) :: clock
   type(trc_rccsd_triples_vblock_probe_t) :: probe
   real(dp), allocatable :: a(:), b(:), c(:), seconds(:)
   integer :: no, nv, naux, m, bo, repeats, nsq, kd, dev, call_index
   integer(int64) :: n_a, n_b, n_c

   dev = trc_bind_device(0)
   no = env_int("VBLOCK_O", 42)
   nv = env_int("VBLOCK_V", 1590)
   naux = env_int("VBLOCK_NAUX", 3328)
   m = env_int("VBLOCK_M", 16)
   bo = env_int("VBLOCK_BO", 4)
   repeats = env_int("VBLOCK_REPEATS", 3)
   nsq = env_int("VBLOCK_SQUARE", 8192)
   m = min(m, nv)
   bo = min(bo, no)
   kd = nv + no
   call global_logger%info("time_vblock_gemm: o "//to_string(no)//" v "//to_string(nv)//" naux "//to_string(naux)//" m "// &
                           to_string(m)//" bo "//to_string(bo)//" repeats "//to_string(repeats))
   call la%init(1)
   allocate (seconds(repeats))

   ! the T product: count = bo slices of (m^2, K), one B of (K, m bo) shared, C of (m^2, m bo) per slice
   n_a = int(m, int64)*m*kd*bo
   n_b = int(kd, int64)*m*bo
   n_c = int(m, int64)*m*m*bo*bo
   allocate (a(n_a), b(n_b), c(n_c))
   call fill_synthetic(a)
   call fill_synthetic(b)
   c = 0.0_dp
   !$acc enter data copyin(a, b, c)
   g = trc_gemm_batch(m*m, m*bo, kd, bo, lda=m*m, ldb=kd, ldc=m*m, sa=int(m*m, int64)*kd, sb=0_int64, &
                      sc=int(m*m, int64)*m*bo)
   call la%gemm_batched(g, a, b, c)
   call la%sync()
   do call_index = 1, repeats
      call clock%start()
      call la%gemm_batched(g, a, b, c)
      call la%sync()
      seconds(call_index) = clock%get_elapsed_time()
   end do
   call log_rate("products", "M "//to_string(m*m)//" N "//to_string(m*bo)//" K "//to_string(kd)//" count "//to_string(bo), &
                 seconds, 2.0_dp*m*m*(m*bo)*kd*bo)
   !$acc exit data delete(a, b, c)
   deallocate (a, b, c)

   ! the slice build: C(o m, v m) = A(o m, naux) B(v m, naux)^T, A the rows of a tile of the whole b_ov (o v, naux)
   n_a = int(no, int64)*nv*naux
   n_b = int(nv, int64)*m*naux
   n_c = int(no, int64)*m*nv*m
   allocate (a(n_a), b(n_b), c(n_c))
   call fill_synthetic(a)
   call fill_synthetic(b)
   c = 0.0_dp
   !$acc enter data copyin(a, b, c)
   call la%gemm("N", "T", no*m, nv*m, naux, 1.0_dp, a, no*nv, b, nv*m, 0.0_dp, c, no*m)
   call la%sync()
   do call_index = 1, repeats
      call clock%start()
      call la%gemm("N", "T", no*m, nv*m, naux, 1.0_dp, a, no*nv, b, nv*m, 0.0_dp, c, no*m)
      call la%sync()
      seconds(call_index) = clock%get_elapsed_time()
   end do
   call log_rate("slices", "M "//to_string(no*m)//" N "//to_string(nv*m)//" K "//to_string(naux), seconds, &
                 2.0_dp*no*m*nv*m*naux)
   !$acc exit data delete(a, b, c)
   deallocate (a, b, c)

   ! vmu: C(3 o m, 3 o m) = B B^T with B the gathered rows (3 o m, naux)
   n_b = int(3, int64)*no*m*naux
   n_c = int(3*no*m, int64)*(3*no*m)
   allocate (b(n_b), c(n_c))
   call fill_synthetic(b)
   c = 0.0_dp
   !$acc enter data copyin(b, c)
   call la%gemm("N", "T", 3*no*m, 3*no*m, naux, 1.0_dp, b, 3*no*m, b, 3*no*m, 0.0_dp, c, 3*no*m)
   call la%sync()
   do call_index = 1, repeats
      call clock%start()
      call la%gemm("N", "T", 3*no*m, 3*no*m, naux, 1.0_dp, b, 3*no*m, b, 3*no*m, 0.0_dp, c, 3*no*m)
      call la%sync()
      seconds(call_index) = clock%get_elapsed_time()
   end do
   call log_rate("vmu", "M "//to_string(3*no*m)//" N "//to_string(3*no*m)//" K "//to_string(naux), seconds, &
                 2.0_dp*(3*no*m)*(3*no*m)*naux)
   !$acc exit data delete(b, c)
   deallocate (b, c)

   ! one block triple: the real sequence of batched products back to back, then the real energy kernels
   call rccsd_triples_vblock_probe(no, nv, m, bo, repeats, probe)
   if (len_trim(probe%refusal) > 0) then
      call global_logger%warning("block triple: not run: "//trim(probe%refusal))
   else
      call log_rate("block triple", to_string(probe%ngemm)//" batched products back to back (m "//to_string(probe%m)//", bo "// &
                    to_string(probe%bo)//"), one sync", probe%seconds_products, probe%flops_products)
      call log_energy("energy", "m^3 bo^3 cells, 18 reads of Q each (m "//to_string(probe%m)//", bo "//to_string(probe%bo)//")", &
                      probe%seconds_energy, probe%cells)
   end if

   ! the reference: one large square DGEMM
   n_a = int(nsq, int64)*nsq
   allocate (a(n_a), b(n_a), c(n_a))
   call fill_synthetic(a)
   call fill_synthetic(b)
   c = 0.0_dp
   !$acc enter data copyin(a, b, c)
   call la%gemm("N", "N", nsq, nsq, nsq, 1.0_dp, a, nsq, b, nsq, 0.0_dp, c, nsq)
   call la%sync()
   do call_index = 1, repeats
      call clock%start()
      call la%gemm("N", "N", nsq, nsq, nsq, 1.0_dp, a, nsq, b, nsq, 0.0_dp, c, nsq)
      call la%sync()
      seconds(call_index) = clock%get_elapsed_time()
   end do
   call log_rate("square", "n "//to_string(nsq), seconds, 2.0_dp*nsq*nsq*nsq)
   !$acc exit data delete(a, b, c)
   deallocate (a, b, c)

   call la%release()
end program time_vblock_gemm
