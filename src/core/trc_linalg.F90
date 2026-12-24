!!
!! Dense linear algebra on matrices that live on the device.
!!
!! The SCF keeps its nao x nao matrices resident across iterations. Diagonalising on the host
!! would copy them back each step: metalquicha measured 0.33 s of Fock against 0.92 s of host
!! LAPACK plus copies at 832 functions, and the gap grows with size. So the eigenproblem, the
!! products and the dot products go to cuSOLVER and cuBLAS, reached from OpenACC through
!! `host_data use_device` on arrays the caller has already put on the device.
!!
!! A host build sends the same calls to pic-blas on ordinary host arrays, and the directives are
!! comments. One source, two builds, the same numbers to rounding. Every array argument must be
!! present on the device in the OpenACC build. A host array passed under -acc is a segfault, not
!! a wrong number, so it cannot pass silently.
!!
module trc_linalg
   use, intrinsic :: iso_c_binding, only: c_int, c_size_t
   use pic_types, only: dp, int64, default_int
   use pic_blas_interfaces, only: pic_gemm, pic_dot
   use pic_lapack_interfaces, only: pic_syev
#if defined(TERCO_HIP)
   use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_associated, c_loc
   use omp_lib, only: omp_target_alloc, omp_target_free, omp_target_memcpy, &
                      omp_get_default_device, omp_get_initial_device
   use trc_hip
#elif defined(TRC_DEVICE)
   use cublas
   use cusolverdn
   use openacc, only: acc_get_cuda_stream, acc_async_sync
#endif
   implicit none
   private

   public :: trc_linalg_t
   public :: trc_gemm_batch_t
   public :: trc_gemm_batch
   public :: trc_release_local_mem_reservation

#ifdef TERCO_HIP
   ! The solvers' workspace and info, in device memory from omp_target_alloc
   ! (see trc_hip: rocSOLVER memsets its workspace, and hipMemset refuses the
   ! host address use_device_addr gives under unified shared memory). Shared
   ! by every trc_linalg_t, grown on need, freed with the last one's handles.
   ! Not `dwork`: that one is a mapped Fortran array the Fock build borrows.
   type(c_ptr), save :: hip_ws = c_null_ptr
   integer(int64), save :: hip_ws_n = 0
   type(c_ptr), save :: hip_info = c_null_ptr
   integer, save :: hip_users = 0
#elif defined(TRC_DEVICE)
   ! One cuBLAS and one cuSOLVER handle per process, made by the first
   ! linalg_init and kept until the process ends; every trc_linalg_t uses
   ! this pair. A caller that builds many contexts in one process (mqc runs
   ! each many-body term in a fresh context) would otherwise create and
   ! destroy a pair per context, and creating one needs device memory: late
   ! in a long run the OpenACC runtime's cache can hold so much of the device
   ! that cusolverDnCreate fails (an aVQZ (H2O)20 expansion, ~24 terms per
   ! process, stopped that way on its smallest terms).
   type(cublasHandle), save :: shared_hb
   type(cusolverDnHandle), save :: shared_hs
   logical, save :: shared_ready = .false.
#endif

   type :: trc_gemm_batch_t
    !! The shape and layout of `count` GEMMs of one shape, item i of A
    !! starting `(i-1)*sa` elements past the first, likewise B and C: the
    !! arguments cublasDgemmStridedBatched takes besides the arrays and
    !! the scalars. Build it with `trc_gemm_batch`, by assignment.
    !!
    !! Plain values only, and that is load-bearing: nvfortran 26.5
    !! miscompiles structure constructors of types with allocatable or
    !! pointer components, so nothing of the kind may ever be added here.
      character :: transa = "N"   !! "N" or "T": op(A) = A or A^T
      character :: transb = "N"   !! "N" or "T": op(B) = B or B^T
      integer :: m = 0            !! rows of op(A) and of C
      integer :: n = 0            !! columns of op(B) and of C
      integer :: k = 0            !! columns of op(A), rows of op(B)
      integer :: count = 0        !! GEMMs in the batch; fewer than 1 is a no-op
      integer :: lda = 1          !! leading dimension of each stored A
      integer :: ldb = 1          !! leading dimension of each stored B
      integer :: ldc = 1          !! leading dimension of each C
      integer(int64) :: sa = 0    !! elements between consecutive A items (0: shared)
      integer(int64) :: sb = 0    !! elements between consecutive B items (0: shared)
      integer(int64) :: sc = 0    !! elements between consecutive C items
   end type trc_gemm_batch_t

   type :: trc_linalg_t
    !! long lived object that on device enabled builds holds a buffer space and cublas and cusolver handles
      integer :: n = 0
      logical :: ready = .false.
      real(dp), allocatable :: dwork(:)
      !! The eigensolver's workspace on the device build, and scratch a
      !! caller may borrow between library calls once it has asked for
      !! enough of it (`reserve`): device-resident, contents undefined
      !! across calls. Both builds have it, so a borrower's code is the
      !! same in each; the host build's own eigensolver never reads it.
#if defined(TERCO_HIP)
      type(c_ptr) :: hb = c_null_ptr
      type(c_ptr) :: hs = c_null_ptr
      integer :: devinfo = 0
#elif defined(TRC_DEVICE)
      type(cublasHandle) :: hb
      type(cusolverDnHandle) :: hs
      integer :: devinfo = 0
#endif
   contains
      procedure :: init => linalg_init
      procedure :: reserve => linalg_reserve
      procedure :: release => linalg_release
      ! gemm and dot cannot be `generic ::` bindings. Call sites offset into larger arrays (a scalar
      ! element standing for a sub-matrix, or a higher-rank section fed to dot's flat x(*)), and
      ! that relies on sequence association. Generic resolution is by exact type, kind and rank,
      ! so gfortran and nvfortran reject such calls before they reach the specific. The raw forms
      ! keep their names, and the shape-inferred forms get their own. The batched form keeps flat
      ! `a(*)` dummies for the same reason and takes its shape from a trc_gemm_batch_t.
      procedure :: gemm => linalg_gemm_raw
      procedure :: gemm_mat => linalg_gemm_matrix
      procedure :: gemm_batched => linalg_gemm_batched
      procedure :: transpose => linalg_transpose
      procedure :: sym_from_upper => linalg_sym_from_upper
      procedure :: potrf => linalg_potrf
      procedure :: getrf => linalg_getrf
      procedure :: getrs => linalg_getrs
      procedure :: gemv => linalg_gemv
      procedure :: trsm => linalg_trsm
      ! syev has no such caller -- every existing call passes a plain,
      ! exactly-ranked array (never a scalar offset or a rank mismatch) --
      ! so it is safe to make it a real generic.
      procedure, private :: linalg_syev_raw
      procedure, private :: linalg_syev_matrix
      generic :: syev => linalg_syev_raw, linalg_syev_matrix
      procedure :: dot => linalg_dot_raw
      procedure :: dot_2d => linalg_dot_2d
      procedure :: dot_3d => linalg_dot_3d
      procedure :: density => linalg_density
      procedure :: sync => linalg_sync
   end type trc_linalg_t

contains

#ifdef TERCO_HIP
   ! hipBLAS and hipSOLVER launch on the default stream and return before
   ! their kernels finish, while the OpenMP runtime runs its target regions on
   ! its own streams: nothing orders one against the other. Waiting for the
   ! device after every library call is the conservative fix, correct before
   ! it is fast; replace it with a shared stream once the numbers are right.
   subroutine hip_sync()
      integer(c_int) :: st
      st = hipDeviceSynchronize()
      if (st /= 0) error stop "trc_linalg: hipDeviceSynchronize failed"
   end subroutine hip_sync

   function hip_workspace(lwork) result(p)
      !! At least lwork doubles of device workspace, grown (never shrunk) as
      !! the solves ask.
      integer, intent(in) :: lwork
      type(c_ptr) :: p
      integer(int64) :: need
      need = max(int(lwork, int64), 1_int64)
      if (need > hip_ws_n) then
         if (c_associated(hip_ws)) call omp_target_free(hip_ws, omp_get_default_device())
         hip_ws = omp_target_alloc(8_int64*need, omp_get_default_device())
         if (.not. c_associated(hip_ws)) error stop "trc_linalg: omp_target_alloc of the solver workspace failed"
         hip_ws_n = need
      end if
      p = hip_ws
   end function hip_workspace

   function hip_info_ptr() result(p)
      !! The solvers' device info int.
      type(c_ptr) :: p
      if (.not. c_associated(hip_info)) then
         hip_info = omp_target_alloc(8_int64, omp_get_default_device())
         if (.not. c_associated(hip_info)) error stop "trc_linalg: omp_target_alloc of the solver info failed"
      end if
      p = hip_info
   end function hip_info_ptr

   integer function hip_info_value() result(info)
      !! The last solve's info, copied back to the host (after hip_sync).
      integer(c_int), target :: h
      integer(c_int) :: st
      h = 0
      st = omp_target_memcpy(c_loc(h), hip_info, 4_c_size_t, 0_c_size_t, 0_c_size_t, &
                             omp_get_initial_device(), omp_get_default_device())
      if (st /= 0) error stop "trc_linalg: copying the solver info back failed"
      info = int(h)
   end function hip_info_value

   subroutine hip_free_scratch()
      if (c_associated(hip_ws)) call omp_target_free(hip_ws, omp_get_default_device())
      if (c_associated(hip_info)) call omp_target_free(hip_info, omp_get_default_device())
      hip_ws = c_null_ptr
      hip_info = c_null_ptr
      hip_ws_n = 0
   end subroutine hip_free_scratch
#endif

   subroutine linalg_init(this, n)
    !! Creates the handles and sets the library streams to the OpenACC synchronous queue, so a
    !! kernel that wrote a matrix has finished before cuBLAS reads it. `n` is the largest
    !! eigenproblem the caller will solve. Handles are created once: a second init keeps them, so
    !! one object can serve a whole calculation.
    !!
    !! The eigensolver workspace is not allocated here. `syev` grows `dwork` to its own n on first
    !! use. Allocating it at the full n early left 4 nao^2 of device memory idle.
      class(trc_linalg_t), intent(inout) :: this
      integer, intent(in) :: n
#ifdef TRC_DEVICE
      integer :: st
#endif
      if (.not. this%ready) then
#if defined(TERCO_HIP)
         st = hipblasCreate(this%hb)
         if (st /= 0) error stop "trc_linalg: hipblasCreate failed"
         st = hipsolverCreate(this%hs)
         if (st /= 0) error stop "trc_linalg: hipsolverCreate failed"
         hip_users = hip_users + 1
#elif defined(TRC_DEVICE)
         ! The process-wide pair (module header), made on first use. Both are
         ! bound to the OpenACC synchronous queue of the device current at that
         ! moment, which is the process's device: it is chosen once, before the
         ! first context.
         if (.not. shared_ready) then
            st = cublasCreate(shared_hb)
            if (st /= 0) error stop "trc_linalg: cublasCreate failed"
            st = cusolverDnCreate(shared_hs)
            if (st /= 0) error stop "trc_linalg: cusolverDnCreate failed"
            st = cublasSetStream(shared_hb, acc_get_cuda_stream(acc_async_sync))
            st = cusolverDnSetStream(shared_hs, acc_get_cuda_stream(acc_async_sync))
            shared_ready = .true.
         end if
         this%hb = shared_hb
         this%hs = shared_hs
         !$acc enter data create(this%devinfo)
#endif
         this%n = 0
         this%ready = .true.
      end if
      this%n = max(this%n, n)
   end subroutine linalg_init

   subroutine linalg_reserve(this, nelem)
    !! Grow `dwork` to at least `nelem` doubles (never shrinks it), so a
    !! caller can lend it out as scratch. ONE buffer for the eigensolver
    !! and the borrower: the SCF lends it to the Fock build
    !! (trc_eri's `fock_resident_lent`), whose scratch is dead whenever the
    !! eigensolver runs. Separately they were 4.0 + 5.0 nao^2 of device
    !! memory on gly20/cc-pVTZ (cuSOLVER's dsyevd asks 4 n^2 at every n);
    !! shared, 5.0. Call it before the first large eigensolve when the size
    !! is known up front: growing frees the old buffer into the OpenACC
    !! runtime's cache, which keeps that memory.
      class(trc_linalg_t), intent(inout) :: this
      integer(int64), intent(in) :: nelem
      if (allocated(this%dwork)) then
         if (size(this%dwork, kind=int64) >= nelem) return
         !$acc exit data delete(this%dwork)
         deallocate (this%dwork)
      end if
      allocate (this%dwork(nelem))
      !$acc enter data create(this%dwork)
   end subroutine linalg_reserve

   subroutine linalg_sync(this)
      !!
      !! Wait for everything this object's library calls queued on the device.
      !! cuBLAS and cuSOLVER return to the host before their kernels finish, so a
      !! host timer around them measures the launch; this is what a timer calls
      !! before it reads the clock. A no-op on the host build.
      !!
    !! GPU synchoronize, TODO(chore): abstract to its own type of procedure this does not belong here
      class(trc_linalg_t), intent(in) :: this
#if defined(TERCO_HIP)
      if (.not. this%ready) return
      call hip_sync()
#elif defined(TRC_DEVICE)
      interface
         function cudaDeviceSynchronize() result(res) bind(c, name="cudaDeviceSynchronize")
            import :: c_int
            implicit none
            integer(c_int) :: res
         end function cudaDeviceSynchronize
      end interface
      integer(c_int) :: st
      if (.not. this%ready) return
      st = cudaDeviceSynchronize()
#else
      if (.not. this%ready) return
#endif
   end subroutine linalg_sync

   subroutine linalg_release(this)
    !! Release what this object owns: its workspace and, on a device build, its
    !! info word. On the CUDA build the cuBLAS and cuSOLVER handles are the
    !! process-wide pair and stay alive; on the HIP build they are this
    !! object's and are destroyed.
      class(trc_linalg_t), intent(inout) :: this
#if defined(TERCO_HIP)
      integer :: st
      if (this%ready) then
         st = hipblasDestroy(this%hb)
         st = hipsolverDestroy(this%hs)
         hip_users = hip_users - 1
         if (hip_users == 0) call hip_free_scratch()
      end if
#elif defined(TRC_DEVICE)
      if (this%ready) then
         ! The handles are the process-wide pair (module header): left alive
         ! for the next context, not destroyed here.
         !$acc exit data delete(this%devinfo)
      end if
#endif
      ! `reserve` can run before `init`, so the workspace is released
      ! whether or not the handles were ever made.
      if (allocated(this%dwork)) then
         !$acc exit data delete(this%dwork)
         deallocate (this%dwork)
      end if
      this%ready = .false.
      this%n = 0
   end subroutine linalg_release

   subroutine linalg_gemm_raw(this, ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
   !! C = alpha op(A) op(B) + beta C, with 'N' or 'T' for each operand.
   !! if not a GPU enabled build, it will run on the host
      class(trc_linalg_t), intent(in) :: this
      character, intent(in) :: ta, tb
      integer, intent(in) :: m, n, k, lda, ldb, ldc
      real(dp), intent(in) :: alpha, beta
      real(dp), intent(in) :: a(lda, *), b(ldb, *)
      real(dp), intent(inout) :: c(ldc, *)
      logical :: tra, trb
      tra = ta == "T" .or. ta == "t"
      trb = tb == "T" .or. tb == "t"
#if defined(TERCO_HIP)
      block
         integer :: st, oa, ob
         oa = merge(HIP_OP_T, HIP_OP_N, tra)
         ob = merge(HIP_OP_T, HIP_OP_N, trb)
         !$omp target data use_device_addr(a, b, c)
         st = hipblasDgemm(this%hb, oa, ob, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         !$omp end target data
         call hip_sync()
         if (st /= 0) error stop "trc_linalg: hipblasDgemm failed"
      end block
#elif defined(TRC_DEVICE)
      block
         integer :: st, oa, ob
         oa = merge(CUBLAS_OP_T, CUBLAS_OP_N, tra)
         ob = merge(CUBLAS_OP_T, CUBLAS_OP_N, trb)
         !$acc host_data use_device(a, b, c)
         st = cublasDgemm_v2(this%hb, oa, ob, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         !$acc end host_data
         if (st /= 0) error stop "trc_linalg: cublasDgemm failed"
      end block
#else
      ! op(A) is m x k and op(B) is k x n; the stored block of a transposed
      ! operand has those extents the other way round.
      if (.not. tra .and. .not. trb) then
         call pic_gemm(a(1:m, 1:k), b(1:k, 1:n), c(1:m, 1:n), "N", "N", alpha, beta)
      else if (tra .and. .not. trb) then
         call pic_gemm(a(1:k, 1:m), b(1:k, 1:n), c(1:m, 1:n), "T", "N", alpha, beta)
      else if (.not. tra .and. trb) then
         call pic_gemm(a(1:m, 1:k), b(1:n, 1:k), c(1:m, 1:n), "N", "T", alpha, beta)
      else
         call pic_gemm(a(1:k, 1:m), b(1:n, 1:k), c(1:m, 1:n), "T", "T", alpha, beta)
      end if
#endif
   end subroutine linalg_gemm_raw

   subroutine linalg_transpose(this, m, n, a, lda, c, ldc)
      !! C = A^T, out of place: A is m x n, C is n x m. cuBLAS's geam does it at
      !! close to the device's bandwidth, which a `do concurrent` copy cannot:
      !! one side of a transpose is always strided across a warp, and only a
      !! tile staged through shared memory hides that.
      !!
    !! transpose using cublasDgeam can be done better, see the transpose in the tools/
    !! however that tranpose needs cuda and we are a do concurrent codebase
      class(trc_linalg_t), intent(in) :: this
      integer, intent(in) :: m, n, lda, ldc
      real(dp), intent(in) :: a(lda, *)
      real(dp), intent(inout) :: c(ldc, *)
#if defined(TERCO_HIP)
      integer :: st
      ! beta = 0 and B = C, as in the cuBLAS form below.
      !$omp target data use_device_addr(a, c)
      st = hipblasDgeam(this%hb, HIP_OP_T, HIP_OP_N, n, m, 1.0_dp, a, lda, 0.0_dp, c, ldc, c, ldc)
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipblasDgeam failed"
#elif defined(TRC_DEVICE)
      integer :: st
      ! beta = 0: the second operand is not read, but cuBLAS still checks
      ! its leading dimension against C's shape, so it is C itself -- the
      ! in-place form geam documents (B = C, ldb = ldc, transb = N).
      !$acc host_data use_device(a, c)
      st = cublasDgeam(this%hb, CUBLAS_OP_T, CUBLAS_OP_N, n, m, 1.0_dp, a, lda, 0.0_dp, c, ldc, c, ldc)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cublasDgeam failed"
#else
      integer :: i, j
      do j = 1, n
         do i = 1, m
            c(j, i) = a(i, j)
         end do
      end do
#endif
   end subroutine linalg_transpose

   subroutine linalg_sym_from_upper(this, n, s, lds, c, ldc)
      !!
      !! C = S + S^T at device bandwidth (cuBLAS geam, alpha = beta = 1). This unpacks a
      !! packed-triangular object (the K block in trc_scf_df.F90) after the caller has copied each
      !! packed column into S's upper triangle. The caller must handle S's diagonal: geam reads it
      !! from both operands, so a nonzero diagonal comes out doubled. Zero it in S first and add it
      !! back afterwards, or halve C's diagonal.
      !!
      class(trc_linalg_t), intent(in) :: this
      integer, intent(in) :: n, lds, ldc
      real(dp), intent(in) :: s(lds, *)
      real(dp), intent(inout) :: c(ldc, *)
#if defined(TERCO_HIP)
      integer :: st
      !$omp target data use_device_addr(s, c)
      st = hipblasDgeam(this%hb, HIP_OP_T, HIP_OP_N, n, n, 1.0_dp, s, lds, 1.0_dp, s, lds, c, ldc)
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipblasDgeam failed"
#elif defined(TRC_DEVICE)
      integer :: st
      !$acc host_data use_device(s, c)
      st = cublasDgeam(this%hb, CUBLAS_OP_T, CUBLAS_OP_N, n, n, 1.0_dp, s, lds, 1.0_dp, s, lds, c, ldc)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cublasDgeam failed"
#else
      integer :: i, j
      do concurrent(j=1:n, i=1:n)
         c(i, j) = s(i, j) + s(j, i)
      end do
#endif
   end subroutine linalg_sym_from_upper

   function trc_gemm_batch(m, n, k, count, lda, ldb, ldc, sa, sb, sc, transa, transb) result(g)
    !! A batch of `count` GEMMs, op(A) m x k times op(B) k x n into C m x n.
    !! Every layout argument defaults to TIGHT packing of the stored
    !! operand, consistent with the transposes: the leading dimension is
    !! the stored operand's row count (A is stored k x m when transa = "T",
    !! m x k otherwise; B is stored n x k when transb = "T", k x n
    !! otherwise) and the stride is that times its column count. Pass a
    !! leading dimension for an operand that is a block of a taller array,
    !! and `sa = 0_int64` / `sb = 0_int64` for one operand shared by every
    !! item.
      integer, intent(in) :: m, n, k, count
      integer, intent(in), optional :: lda, ldb, ldc
      integer(int64), intent(in), optional :: sa, sb, sc
      character, intent(in), optional :: transa, transb
      type(trc_gemm_batch_t) :: g
      integer :: arows, acols, brows, bcols

      g%transa = "N"
      if (present(transa)) g%transa = transa
      g%transb = "N"
      if (present(transb)) g%transb = transb
      g%m = m
      g%n = n
      g%k = k
      g%count = count
      if (g%transa == "T" .or. g%transa == "t") then
         arows = k
         acols = m
      else
         arows = m
         acols = k
      end if
      if (g%transb == "T" .or. g%transb == "t") then
         brows = n
         bcols = k
      else
         brows = k
         bcols = n
      end if
      g%lda = max(arows, 1)
      if (present(lda)) g%lda = lda
      g%ldb = max(brows, 1)
      if (present(ldb)) g%ldb = ldb
      g%ldc = max(m, 1)
      if (present(ldc)) g%ldc = ldc
      g%sa = int(g%lda, int64)*int(acols, int64)
      if (present(sa)) g%sa = sa
      g%sb = int(g%ldb, int64)*int(bcols, int64)
      if (present(sb)) g%sb = sb
      g%sc = int(g%ldc, int64)*int(n, int64)
      if (present(sc)) g%sc = sc
   end function trc_gemm_batch

   subroutine linalg_gemm_batched(this, g, a, b, c, alpha, beta)
    !! `g%count` GEMMs of one shape, C_i = alpha op(A_i) op(B_i) + beta C_i, with A_i at
    !! a(1 + (i-1) g%sa), likewise B and C. alpha and beta default to 1 and 0 as in gemm_mat.
    !! Device: cublasDgemmStridedBatched. Host: a loop of the raw gemm.
    !!
    !! The transposes live in `g`, because they fix the leading dimensions and strides that
    !! trc_gemm_batch computed. A transpose given here could disagree with that layout, which
    !! gives a wrong number, not an error. alpha and beta stay here because they change between
    !! calls on one shape (the meta-GGA V uses beta = 1 on the descriptor the plain V uses with
    !! beta = 0).
    !!
    !! The flat dummies let a caller pass the start of a tile inside a larger array,
    !! `chi(c_off(ib) + 1)`, by sequence association. Under `host_data use_device` that is the
    !! device address of that element, which is what cuBLAS needs.
      class(trc_linalg_t), intent(in) :: this
      type(trc_gemm_batch_t), intent(in) :: g
      real(dp), intent(in) :: a(*), b(*)
      real(dp), intent(inout) :: c(*)
      real(dp), intent(in), optional :: alpha, beta
      real(dp) :: al, be

      if (g%count < 1) return
      al = 1.0_dp
      if (present(alpha)) al = alpha
      be = 0.0_dp
      if (present(beta)) be = beta
#if defined(TERCO_HIP)
      block
         integer :: st, oa, ob
         oa = merge(HIP_OP_T, HIP_OP_N, g%transa == "T" .or. g%transa == "t")
         ob = merge(HIP_OP_T, HIP_OP_N, g%transb == "T" .or. g%transb == "t")
         !$omp target data use_device_addr(a, b, c)
         st = hipblasDgemmStridedBatched(this%hb, oa, ob, g%m, g%n, g%k, al, a, g%lda, g%sa, b, g%ldb, g%sb, &
                                         be, c, g%ldc, g%sc, g%count)
         !$omp end target data
         call hip_sync()
         if (st /= 0) error stop "trc_linalg: hipblasDgemmStridedBatched failed"
      end block
#elif defined(TRC_DEVICE)
      block
         integer :: st, oa, ob
         oa = merge(CUBLAS_OP_T, CUBLAS_OP_N, g%transa == "T" .or. g%transa == "t")
         ob = merge(CUBLAS_OP_T, CUBLAS_OP_N, g%transb == "T" .or. g%transb == "t")
         !$acc host_data use_device(a, b, c)
         st = cublasDgemmStridedBatched(this%hb, oa, ob, g%m, g%n, g%k, al, a, g%lda, g%sa, b, g%ldb, g%sb, &
                                        be, c, g%ldc, g%sc, g%count)
         !$acc end host_data
         if (st /= 0) error stop "trc_linalg: cublasDgemmStridedBatched failed"
      end block
#else
      block
         integer :: i
         integer(int64) :: oa, ob, oc
         do i = 1, g%count
            oa = int(i - 1, int64)*g%sa
            ob = int(i - 1, int64)*g%sb
            oc = int(i - 1, int64)*g%sc
            call this%gemm(g%transa, g%transb, g%m, g%n, g%k, al, a(oa + 1), g%lda, b(ob + 1), g%ldb, &
                           be, c(oc + 1), g%ldc)
         end do
      end block
#endif
   end subroutine linalg_gemm_batched

   subroutine linalg_potrf(this, n, a, lda, info)
      !! Cholesky factor of a symmetric positive definite A: the lower triangle
      !! is overwritten with L, A = L L^T. The upper triangle is left as it was.
      !!
      !! `info` as in `syev`: absent, a matrix that is not positive definite is an
      !! `error stop`; present, the caller gets the order of the first leading minor
      !! that is not (0 on success), to report it as its own error.
      class(trc_linalg_t), intent(inout) :: this
      integer, intent(in) :: n, lda
      real(dp), intent(inout) :: a(lda, *)
      integer, intent(out), optional :: info
#if defined(TERCO_HIP)
      integer :: st, lw, minor
      !$omp target data use_device_addr(a)
      st = hipsolverDpotrf_bufferSize(this%hs, HIP_FILL_LOWER, n, a, lda, lw)
      st = hipsolverDpotrf(this%hs, HIP_FILL_LOWER, n, a, lda, hip_workspace(lw), lw, hip_info_ptr())
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipsolverDpotrf failed"
      minor = hip_info_value()
      if (present(info)) then
         info = minor
      else if (minor /= 0) then
         error stop "trc_linalg: hipsolverDpotrf: matrix not positive definite"
      end if
#elif defined(TRC_DEVICE)
      integer :: st, lw, minor
      real(dp), allocatable :: work(:)
      !$acc host_data use_device(a)
      st = cusolverDnDpotrf_bufferSize(this%hs, CUBLAS_FILL_MODE_LOWER, n, a, lda, lw)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cusolverDnDpotrf_bufferSize failed"
      allocate (work(max(lw, 1)))
      !$acc data create(work)
      !$acc host_data use_device(a, work, this%devinfo)
      st = cusolverDnDpotrf(this%hs, CUBLAS_FILL_MODE_LOWER, n, a, lda, work, lw, this%devinfo)
      !$acc end host_data
      !$acc end data
      if (st /= 0) error stop "trc_linalg: cusolverDnDpotrf failed"
      !$acc update self(this%devinfo)
      minor = this%devinfo
      if (present(info)) then
         info = minor
      else if (minor /= 0) then
         error stop "trc_linalg: cusolverDnDpotrf: matrix not positive definite"
      end if
#else
      integer :: minor
      interface
         subroutine dpotrf(uplo, n, a, lda, info)
            import :: dp
            implicit none
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: info
         end subroutine dpotrf
      end interface
      call dpotrf("L", n, a, lda, minor)
      if (present(info)) then
         info = minor
      else if (minor /= 0) then
         error stop "trc_linalg: dpotrf: matrix not positive definite"
      end if
#endif
   end subroutine linalg_potrf

   subroutine linalg_getrf(this, n, a, lda, ipiv, info)
   !! LU factorisation with partial pivoting, A = P L U, in place; `ipiv` is
   !! LAPACK's (1-based rows). The pivots live where A does: on the device
   !! under the OpenACC build, so `ipiv` must be present there too.
      class(trc_linalg_t), intent(inout) :: this
      integer, intent(in) :: n, lda
      real(dp), intent(inout) :: a(lda, *)
      integer, intent(out) :: ipiv(*)
      integer, intent(out) :: info   !! 0, or the first zero pivot as LAPACK reports it
#if defined(TERCO_HIP)
      integer :: st, lw
      !$omp target data use_device_addr(a, ipiv)
      st = hipsolverDgetrf_bufferSize(this%hs, n, n, a, lda, lw)
      if (st == 0) st = hipsolverDgetrf(this%hs, n, n, a, lda, hip_workspace(lw), lw, ipiv, hip_info_ptr())
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipsolverDgetrf failed"
      info = hip_info_value()
#elif defined(TRC_DEVICE)
      integer :: st, lw
      real(dp), allocatable :: work(:)
      !$acc host_data use_device(a)
      st = cusolverDnDgetrf_bufferSize(this%hs, n, n, a, lda, lw)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cusolverDnDgetrf_bufferSize failed"
      allocate (work(max(lw, 1)))
      !$acc data create(work)
      !$acc host_data use_device(a, work, ipiv, this%devinfo)
      st = cusolverDnDgetrf(this%hs, n, n, a, lda, work, ipiv, this%devinfo)
      !$acc end host_data
      !$acc end data
      if (st /= 0) error stop "trc_linalg: cusolverDnDgetrf failed"
      !$acc update self(this%devinfo)
      info = this%devinfo
#else
      ! TODO(chore): should use pic_lapack_interfaces
      interface
         subroutine dgetrf(m, n, a, lda, ipiv, info)
            import :: dp
            implicit none
            integer, intent(in) :: m, n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: ipiv(*)
            integer, intent(out) :: info
         end subroutine dgetrf
      end interface
      call dgetrf(n, n, a, lda, ipiv, info)
#endif
   end subroutine linalg_getrf

   subroutine linalg_getrs(this, trans, n, nrhs, a, lda, ipiv, b, ldb)
      !! Solve op(A) X = B ('N' or 'T') from getrf's factors; B (n x nrhs) is
      !! overwritten with X.
      class(trc_linalg_t), intent(inout) :: this
      character, intent(in) :: trans
      integer, intent(in) :: n, nrhs, lda, ldb
      real(dp), intent(in) :: a(lda, *)
      integer, intent(in) :: ipiv(*)
      real(dp), intent(inout) :: b(ldb, *)
#if defined(TERCO_HIP)
      integer :: st, ct, lw
      ct = merge(HIP_OP_T, HIP_OP_N, trans == "T" .or. trans == "t")
      !$omp target data use_device_addr(a, ipiv, b)
      st = hipsolverDgetrs_bufferSize(this%hs, ct, n, nrhs, a, lda, ipiv, b, ldb, lw)
      if (st == 0) st = hipsolverDgetrs(this%hs, ct, n, nrhs, a, lda, ipiv, b, ldb, hip_workspace(lw), lw, &
                                        hip_info_ptr())
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipsolverDgetrs failed"
      if (hip_info_value() /= 0) error stop "trc_linalg: hipsolverDgetrs: illegal argument"
#elif defined(TRC_DEVICE)
      integer :: st, ct
      ct = merge(CUBLAS_OP_T, CUBLAS_OP_N, trans == "T" .or. trans == "t")
      !$acc host_data use_device(a, ipiv, b, this%devinfo)
      st = cusolverDnDgetrs(this%hs, ct, n, nrhs, a, lda, ipiv, b, ldb, this%devinfo)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cusolverDnDgetrs failed"
#else
      integer :: info
      interface
         subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            implicit none
            character, intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(in) :: a(lda, *)
            integer, intent(in) :: ipiv(*)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
         end subroutine dgetrs
      end interface
      call dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
      if (info /= 0) error stop "trc_linalg: dgetrs failed"
#endif
   end subroutine linalg_getrs

   subroutine linalg_gemv(this, trans, m, n, alpha, a, lda, x, beta, y)
      !! y = alpha op(A) x + beta y, A m x n, op 'N' or 'T'.
      class(trc_linalg_t), intent(in) :: this
      character, intent(in) :: trans
      integer, intent(in) :: m, n, lda
      real(dp), intent(in) :: alpha, beta
      real(dp), intent(in) :: a(lda, *), x(*)
      real(dp), intent(inout) :: y(*)
#if defined(TERCO_HIP)
      integer :: st, ct
      ct = merge(HIP_OP_T, HIP_OP_N, trans == "T" .or. trans == "t")
      !$omp target data use_device_addr(a, x, y)
      st = hipblasDgemv(this%hb, ct, m, n, alpha, a, lda, x, 1, beta, y, 1)
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipblasDgemv failed"
#elif defined(TRC_DEVICE)
      integer :: st, ct
      ct = merge(CUBLAS_OP_T, CUBLAS_OP_N, trans == "T" .or. trans == "t")
      !$acc host_data use_device(a, x, y)
      st = cublasDgemv_v2(this%hb, ct, m, n, alpha, a, lda, x, 1, beta, y, 1)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cublasDgemv failed"
#else
      interface
         subroutine dgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
            import :: dp
            implicit none
            character, intent(in) :: trans
            integer, intent(in) :: m, n, lda, incx, incy
            real(dp), intent(in) :: alpha, beta
            real(dp), intent(in) :: a(lda, *), x(*)
            real(dp), intent(inout) :: y(*)
         end subroutine dgemv
      end interface
      call dgemv(trans, m, n, alpha, a, lda, x, 1, beta, y, 1)
#endif
   end subroutine linalg_gemv

   subroutine linalg_trsm(this, side, uplo, trans, m, n, alpha, a, lda, b, ldb)
      !! Triangular solve: op(A) X = alpha B ('L') or X op(A) = alpha B ('R'),
      !! A lower ('L') or upper ('U') triangular, op 'N' or 'T', unit diagonal
      !! never. B (m x n) is overwritten with X.
      class(trc_linalg_t), intent(in) :: this
      character, intent(in) :: side, uplo, trans
      integer, intent(in) :: m, n, lda, ldb
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: a(lda, *)
      real(dp), intent(inout) :: b(ldb, *)
#if defined(TERCO_HIP)
      integer :: st, cs, cu, ct
      cs = merge(HIP_SIDE_RIGHT, HIP_SIDE_LEFT, side == "R" .or. side == "r")
      cu = merge(HIP_FILL_UPPER, HIP_FILL_LOWER, uplo == "U" .or. uplo == "u")
      ct = merge(HIP_OP_T, HIP_OP_N, trans == "T" .or. trans == "t")
      !$omp target data use_device_addr(a, b)
      st = hipblasDtrsm(this%hb, cs, cu, ct, HIP_DIAG_NON_UNIT, m, n, alpha, a, lda, b, ldb)
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipblasDtrsm failed"
#elif defined(TRC_DEVICE)
      integer :: st, cs, cu, ct
      cs = merge(CUBLAS_SIDE_RIGHT, CUBLAS_SIDE_LEFT, side == "R" .or. side == "r")
      cu = merge(CUBLAS_FILL_MODE_UPPER, CUBLAS_FILL_MODE_LOWER, uplo == "U" .or. uplo == "u")
      ct = merge(CUBLAS_OP_T, CUBLAS_OP_N, trans == "T" .or. trans == "t")
      !$acc host_data use_device(a, b)
      st = cublasDtrsm_v2(this%hb, cs, cu, ct, CUBLAS_DIAG_NON_UNIT, m, n, alpha, a, lda, b, ldb)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cublasDtrsm failed"
#else
      interface
         subroutine dtrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
            import :: dp
            implicit none
            character, intent(in) :: side, uplo, transa, diag
            integer, intent(in) :: m, n, lda, ldb
            real(dp), intent(in) :: alpha
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
         end subroutine dtrsm
      end interface
      call dtrsm(side, uplo, trans, "N", m, n, alpha, a, lda, b, ldb)
#endif
   end subroutine linalg_trsm

   subroutine linalg_syev_raw(this, n, a, lda, w, info)
      !! Symmetric eigenproblem: A is overwritten with its eigenvectors, W gets the eigenvalues
      !! ascending. The upper triangle is read.
      !!
      !! `info` is optional, so existing callers that never check it still compile. If absent, a
      !! failure is `error stop`, as before. If present, the caller gets the LAPACK or cuSOLVER
      !! info code back. The SCF callers use this to return an `error_t` instead of crashing, for
      !! example when a density read past an undersized buffer gives a malformed matrix.
      class(trc_linalg_t), intent(inout) :: this
      integer, intent(in) :: n, lda
      real(dp), intent(inout) :: a(lda, *)
      real(dp), intent(out) :: w(*)
      integer, intent(out), optional :: info
#if defined(TERCO_HIP)
      integer :: st, devinfo, lwork
      if (n > this%n) error stop "trc_linalg: eigenproblem larger than init's n"
      !$omp target data use_device_addr(a, w)
      st = hipsolverDsyevd_bufferSize(this%hs, HIP_EIG_VECTOR, HIP_FILL_UPPER, n, a, lda, w, lwork)
      !$omp end target data
      if (st /= 0) error stop "trc_linalg: hipsolverDsyevd_bufferSize failed"
      !$omp target data use_device_addr(a, w)
      st = hipsolverDsyevd(this%hs, HIP_EIG_VECTOR, HIP_FILL_UPPER, n, a, lda, w, hip_workspace(lwork), lwork, &
                           hip_info_ptr())
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipsolverDsyevd failed"
      ! Non-convergence is reported through the device int, not the status.
      devinfo = hip_info_value()
      if (present(info)) then
         info = devinfo
      else if (devinfo /= 0) then
         error stop "trc_linalg: hipsolverDsyevd did not converge"
      end if
#elif defined(TRC_DEVICE)
      integer :: st, devinfo, lwork
      if (n > this%n) error stop "trc_linalg: eigenproblem larger than init's n"
      ! The workspace this n needs (about 4 n^2 doubles at every n), grown
      ! on first need; see linalg_init.
      !$acc host_data use_device(a, w)
      st = cusolverDnDsyevd_bufferSize(this%hs, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER, n, a, lda, w, lwork)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cusolverDnDsyevd_bufferSize failed"
      call this%reserve(int(max(lwork, 1), int64))
      !$acc host_data use_device(a, w, this%dwork, this%devinfo)
      st = cusolverDnDsyevd(this%hs, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER, n, a, lda, w, &
                            this%dwork, lwork, this%devinfo)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cusolverDnDsyevd failed"
      ! Non-convergence is reported through the device int, not the status.
      !$acc update self(this%devinfo)
      devinfo = this%devinfo
      if (present(info)) then
         info = devinfo
      else if (devinfo /= 0) then
         error stop "trc_linalg: cusolverDnDsyevd did not converge"
      end if
#else
      integer(default_int) :: linfo
      call pic_syev(a(1:n, 1:n), w(1:n), "V", "U", linfo)
      if (present(info)) then
         info = int(linfo)
      else if (linfo /= 0) then
         error stop "trc_linalg: pic_syev failed"
      end if
#endif
   end subroutine linalg_syev_raw

   function linalg_dot_raw(this, n, x, y) result(r)
      !! x . y over n elements, returned to the host.
      class(trc_linalg_t), intent(in) :: this
      integer, intent(in) :: n
      real(dp), intent(in) :: x(*), y(*)
      real(dp) :: r
#if defined(TERCO_HIP)
      integer :: st
      !$omp target data use_device_addr(x, y)
      st = hipblasDdot(this%hb, n, x, 1, y, 1, r)
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipblasDdot failed"
#elif defined(TRC_DEVICE)
      integer :: st
      !$acc host_data use_device(x, y)
      st = cublasDdot_v2(this%hb, n, x, 1, y, 1, r)
      !$acc end host_data
      if (st /= 0) error stop "trc_linalg: cublasDdot failed"
#else
      r = pic_dot(x(1:n), y(1:n))
#endif
   end function linalg_dot_raw

   subroutine linalg_gemm_matrix(this, a, b, c, transa, transb, alpha, beta)
      !!
      !! Shape-inferred matrix product: C = alpha op(A) op(B) + beta C. transa and transb ("N" by
      !! default) say whether A and B are transposed. alpha and beta default to 1 and 0. m, n and k
      !! come from the shapes of A and B after the transpose, so a shape mismatch is an `error stop`
      !! and not a silent read past the end of an array.
      !!
      !! A, B and C must be `contiguous`. A non-contiguous actual argument makes the compiler copy
      !! it to a host temporary, and `host_data use_device` then hands cuBLAS a host address (a
      !! segfault). Pass whole matrices or contiguous sections such as `fock(:,:,s)`.
      !!
      !! This reaches the same entry point as the raw gemm (pic_gemm on the host, cublasDgemm_v2
      !! on the device), so the result is bitwise identical to the equivalent raw call.
      !!
      class(trc_linalg_t), intent(in) :: this
      real(dp), intent(in), contiguous :: a(:, :), b(:, :)
      real(dp), intent(inout), contiguous :: c(:, :)
      character, intent(in), optional :: transa, transb
      real(dp), intent(in), optional :: alpha, beta
      character :: ta, tb
      logical :: tra, trb
      integer :: m, n, k, lda, ldb, ldc
      real(dp) :: al, be

      ta = "N"
      if (present(transa)) ta = transa
      tb = "N"
      if (present(transb)) tb = transb
      al = 1.0_dp
      if (present(alpha)) al = alpha
      be = 0.0_dp
      if (present(beta)) be = beta
      tra = ta == "T" .or. ta == "t"
      trb = tb == "T" .or. tb == "t"

      ! op(A) is m x k; A is stored k x m when transposed, m x k otherwise.
      if (tra) then
         k = size(a, 1)
         m = size(a, 2)
      else
         m = size(a, 1)
         k = size(a, 2)
      end if
      ! op(B) is k x n; B is stored n x k when transposed, k x n otherwise.
      if (trb) then
         n = size(b, 1)
         if (size(b, 2) /= k) error stop "trc_linalg: gemm_mat: A and B do not conform"
      else
         n = size(b, 2)
         if (size(b, 1) /= k) error stop "trc_linalg: gemm_mat: A and B do not conform"
      end if
      if (size(c, 1) /= m .or. size(c, 2) /= n) error stop "trc_linalg: gemm_mat: C does not conform to A, B"

      lda = size(a, 1)
      ldb = size(b, 1)
      ldc = size(c, 1)
      call this%gemm(ta, tb, m, n, k, al, a, lda, b, ldb, be, c, ldc)
   end subroutine linalg_gemm_matrix

   function linalg_dot_2d(this, x, y) result(r)
      !!
      !! x . y over the whole of two same-shaped, contiguous rank-2 arrays,
      !! n = size(x). Same device/host path as the raw dot: the raw form's
      !! assumed-size dummies accept a contiguous array of any rank by
      !! sequence association, so this simply counts the elements and hands
      !! both arrays to it unchanged -- bitwise identical to calling the raw
      !! dot directly with n = size(x).
      !!
      class(trc_linalg_t), intent(in) :: this
      real(dp), intent(in), contiguous :: x(:, :), y(:, :)
      real(dp) :: r
      r = this%dot(size(x), x, y)
   end function linalg_dot_2d

   function linalg_dot_3d(this, x, y) result(r)
      !! As linalg_dot_2d, for contiguous rank-3 arrays -- e.g. a section of a
      !! rank-4 array such as `estore(:,:,:,k)`.
      class(trc_linalg_t), intent(in) :: this
      real(dp), intent(in), contiguous :: x(:, :, :), y(:, :, :)
      real(dp) :: r
      r = this%dot(size(x), x, y)
   end function linalg_dot_3d

   subroutine linalg_syev_matrix(this, a, w, info)
      !!
      !! Symmetric eigenproblem, shape-inferred: A is square and `contiguous`, n = size(a,1). A is
      !! overwritten with its eigenvectors and W gets the ascending eigenvalues, as the raw syev
      !! leaves them. Same result as the raw call. A non-contiguous argument would segfault for the
      !! reason given in the product routine above.
      !!
      class(trc_linalg_t), intent(inout) :: this
      real(dp), intent(inout), contiguous :: a(:, :)
      real(dp), intent(out), contiguous :: w(:)
      integer, intent(out), optional :: info
      integer :: n
      n = size(a, 1)
      call this%linalg_syev_raw(n, a, n, w, info)
   end subroutine linalg_syev_matrix

   subroutine linalg_density(this, c, k, occ, d)
      !!
      !! The density matrix built from the occupied columns of C: D = occ *
      !! C(:,1:k) C(:,1:k)^T, one GEMM with inner dimension k. For k <= 0
      !! (nothing occupied) D is zeroed by a `do concurrent` here instead --
      !! there is no GEMM that would do that, and the zeroing has to run on
      !! whatever device D already lives on, which `do concurrent` does on its
      !! own. C and D are contiguous; C need only have at least k columns.
      !!
      class(trc_linalg_t), intent(in) :: this
      real(dp), intent(in), contiguous :: c(:, :)
      integer, intent(in) :: k
      real(dp), intent(in) :: occ
      real(dp), intent(inout), contiguous :: d(:, :)
      integer :: n, i, j
      n = size(d, 1)
      if (k <= 0) then
         do concurrent(j=1:size(d, 2), i=1:n)
            d(i, j) = 0.0_dp
         end do
      else
         call this%gemm_mat(c(:, 1:k), c(:, 1:k), d, transb="T", alpha=occ)
      end if
   end subroutine linalg_density

   subroutine trc_release_local_mem_reservation()
      !!
      !! Reserves the CUDA per-thread stack for the whole device (every resident thread), the first
      !! time a kernel with a larger frame runs. The reservation is not released on its own. The
      !! largest frame here is `trc_pc_k2222_pcs2222` (59568 B, `cuobjdump -res-usage`). On a V100
      !! that is 163840 threads x 59568 B = 9.09 GiB, which is most of the free memory during the
      !! SAD guess. SAD needs that class even under `--df`, but nothing after the guess does, so
      !! the limit is shrunk to SMALL_STACK. A later kernel that needs more regrows it at its own
      !! launch, which is the failure SMALL_STACK avoids: regrowing late, with almost no free
      !! memory, is a crash rather than a reservation.
      !!
      !! A no-op on the host build, and on the AMD build, which sizes the scratch stack per launch.
      !!
      !!
#if defined(TRC_DEVICE) && !defined(TERCO_HIP)
      interface
         function cudadevicesetlimit(limit, lim_value) bind(c, name="cudaDeviceSetLimit") result(ierr)
            import :: c_int, c_size_t
            implicit none
            integer(c_int), value :: limit
            integer(c_size_t), value :: lim_value
            integer(c_int) :: ierr
         end function cudadevicesetlimit
      end interface
      integer(c_int), parameter :: CUDA_LIMIT_STACK_SIZE = 0
      integer(c_size_t), parameter :: SMALL_STACK = 32768_c_size_t
      !! NOT CUDA's 1 KiB default. The three-centre DF kernels (trc_df_3c_k223, 28784 B/thread, with
      !! larger classes possible) run after this reset. Dropping below their need only moves the
      !! regrowth to the point of least free memory, where it fails as a cuLaunchKernel OOM. With
      !! 1024 that happened in trc_df_3c_k223. 32 KiB covers every three-centre and two-centre DF
      !! kernel measured so far with margin, and still releases the four-centre classes' excess.
      integer(c_int) :: ierr
      ierr = cudadevicesetlimit(CUDA_LIMIT_STACK_SIZE, SMALL_STACK)
      if (ierr /= 0) error stop "trc_linalg: cudaDeviceSetLimit(cudaLimitStackSize) failed"
#endif
   end subroutine trc_release_local_mem_reservation

end module trc_linalg
