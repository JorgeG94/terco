!!
!! Dense linear algebra on matrices that live on the device.
!!
!! The SCF keeps its nao x nao matrices resident across iterations, and a
!! Fock build on the device is worth much less if the diagonalisation drags
!! them back every step: metalquicha measured 0.33 s of Fock against 0.92 s
!! of host LAPACK plus copies at 832 functions, and the ratio only worsens
!! with size since the eigenproblem is cubic. So the eigenproblem, the
!! products and the dot products are cuSOLVER and cuBLAS here, reached from
!! OpenACC through `host_data use_device` on arrays the caller has already
!! put on the device.
!!
!! Under a host build the same calls go to pic-blas on the same arrays,
!! which are then simply host arrays, and the directives are comments. One
!! source, two builds, the same numbers to rounding -- which is how every
!! terco driver is arranged, and the reason a CI runner without a GPU can
!! still validate the SCF. pic-blas rather than raw BLAS because its
!! wrappers carry explicit interfaces: nothing in terco is called through
!! an implicit one.
!!
!! Every array argument must be present on the device in the OpenACC build.
!! A host array passed here under -acc is a segfault, not a wrong number,
!! and that is by design: it cannot pass silently.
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
      ! gemm and dot CANNOT be made into true `generic ::` bindings: every
      ! existing call site that offsets into a larger array -- a scalar
      ! element standing for "the sub-matrix starting here"
      ! (trc_rimp2_driver's tens(1,1,q)), or a higher-rank section fed to
      ! dot's flat x(*) (estore(:,:,:,i), everywhere in the ADIIS code) --
      ! relies on sequence association, and Fortran resolves a GENERIC
      ! reference by exact type/kind/rank agreement only: sequence
      ! association is a property of a resolved reference to one specific
      ! procedure, not of overload resolution, so gfortran (and, by the
      ! same standard rule, nvfortran) rejects the call outright before it
      ! ever reaches the raw specific. Confirmed with a minimal reproducer
      ! (`call gemm('T', big(1,1,2), 3)` inside a two-specific generic
      ! fails to resolve even though only one candidate has the right
      ! first-argument type). So the raw forms keep their own plain names,
      ! and the shape-inferred forms get their OWN names alongside them --
      ! every existing `lp%gemm("N", ...)` / `lp%dot(n, x, y)` call is
      ! completely unaffected. The batched form keeps flat `a(*)` dummies
      ! for the same reason, and takes its shape from a trc_gemm_batch_t
      ! instead of seventeen positional arguments.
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
    !! Handles, and the library streams set to the OpenACC synchronous queue
    !! so a kernel that wrote a matrix has finished before cuBLAS reads it.
    !! `n` is the largest eigenproblem the caller will solve.
    !!
    !! CREATED ONCE. A second init on a ready object keeps its handles, so one
    !! object can be made at the start of a calculation and carried through
    !! all of it -- the SAD atoms, the SCF, the XC quadrature, RI-MP2 --
    !! instead of each of them creating and destroying cuBLAS and cuSOLVER.
    !!
    !! The eigensolver's workspace is NOT made here: `syev` grows `dwork` to
    !! what its own n needs, when it first needs it. Made here at the
    !! context's full n, before the SAD atoms, it sat in the OpenACC
    !! runtime's cache once the SCF's `reserve` replaced it with the larger
    !! buffer it shares with the Fock build: 4 nao^2 of device memory held
    !! for nothing.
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
      !! C = S + S^T, n x n, at the device's bandwidth (the same cuBLAS geam
      !! as `transpose`, alpha = beta = 1 instead of beta = 0): the unpack a
      !! packed-triangular object (trc_scf_df.F90's K block) needs, once the
      !! packed run for each column has already been copied into S's UPPER
      !! triangle (diagonal included, lower zeroed) by a plain, both-sides-
      !! contiguous copy -- see that caller's own comment for why the packed
      !! layout makes that copy trivial where the old (mu, nu) gather was not.
      !! The caller is responsible for S's diagonal: this geam reads it from
      !! BOTH operands (S and S^T agree there), so a non-zero diagonal comes
      !! out doubled -- zero it in S first and add it back after, or halve
      !! C's diagonal afterward; either is the caller's O(n) problem, not
      !! this routine's.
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
    !! `g%count` GEMMs of one shape, C_i = alpha op(A_i) op(B_i) + beta C_i,
    !! with A_i at a(1 + (i-1) g%sa), likewise B and C; alpha and beta
    !! default to 1 and 0 as in gemm_mat. cublasDgemmStridedBatched on
    !! the device, a loop of the raw gemm on the host.
    !!
    !! The transposes live in `g`, not in this call, because they decide
    !! the default leading dimensions and strides trc_gemm_batch computed:
    !! a transpose given here could disagree with the layout `g` was built
    !! for, and that is a wrong number, not an error. alpha and beta stay
    !! here because they change from call to call on one shape (the
    !! meta-GGA V accumulates with beta = 1 on the descriptor the plain
    !! V uses with beta = 0).
    !!
    !! The flat dummies are what lets a caller hand in the start of a tile
    !! inside a larger array, `chi(c_off(ib) + 1)`, by sequence
    !! association; under `host_data use_device` that is the device
    !! address of that element, exactly what cuBLAS needs.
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

   subroutine linalg_potrf(this, n, a, lda)
      !! Cholesky factor of a symmetric positive definite A: the lower triangle
      !! is overwritten with L, A = L L^T. The upper triangle is left as it was.
      class(trc_linalg_t), intent(inout) :: this
      integer, intent(in) :: n, lda
      real(dp), intent(inout) :: a(lda, *)
#if defined(TERCO_HIP)
      integer :: st, lw, info
      !$omp target data use_device_addr(a)
      st = hipsolverDpotrf_bufferSize(this%hs, HIP_FILL_LOWER, n, a, lda, lw)
      st = hipsolverDpotrf(this%hs, HIP_FILL_LOWER, n, a, lda, hip_workspace(lw), lw, hip_info_ptr())
      !$omp end target data
      call hip_sync()
      if (st /= 0) error stop "trc_linalg: hipsolverDpotrf failed"
      info = hip_info_value()
      if (info /= 0) error stop "trc_linalg: hipsolverDpotrf: matrix not positive definite"
#elif defined(TRC_DEVICE)
      integer :: st, lw, info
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
      info = this%devinfo
      if (info /= 0) error stop "trc_linalg: cusolverDnDpotrf: matrix not positive definite"
#else
      integer :: info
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
      call dpotrf("L", n, a, lda, info)
      if (info /= 0) error stop "trc_linalg: dpotrf: matrix not positive definite"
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
      !! Symmetric eigenproblem: A is overwritten with its eigenvectors, W gets
      !! the eigenvalues ascending. Upper triangle is read.
      !!
      !! `info` is optional so this stays source-compatible with every existing
      !! caller that never checks it (trc_scf_df.F90's own call among them):
      !! absent, a diagonalisation failure is still `error stop` (unchanged
      !! behaviour). Present, the caller gets LAPACK's/cuSOLVER's own info/
      !! devinfo code back instead of a crash -- the SCF's own two callers
      !! (trc_scf_context.F90%sym_orthog, trc_scf_driver.F90%orbitals_and_
      !! density) use this to report a clean `error_t`/non-convergence instead:
      !! a malformed input matrix (a density read past the end of an
      !! undersized buffer is one real cause) must not take the whole process
      !! down with it.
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
      !! Shape-inferred matrix product: C = alpha op(A) op(B) + beta C, where
      !! transa/transb ("N" by default) say whether A/B enter transposed and
      !! alpha/beta (1 and 0 by default) match BLAS's. m, n and k are read off
      !! the shapes of A and B after the requested transpose, not taken from
      !! the caller, so a conformant call needs nothing beyond the matrices
      !! themselves; a shape mismatch is an `error stop`, not a wrong number
      !! silently read past the end of an array.
      !!
      !! A, B and C must be `contiguous`. A non-contiguous actual argument
      !! (a strided section, or a section that is not a leading run of whole
      !! columns) makes the compiler materialise a HOST temporary for the
      !! dummy, and the `host_data use_device` below then hands cuBLAS a host
      !! address -- a segfault, not a wrong answer. Pass whole matrices, or a
      !! contiguous section such as `fock(:,:,s)` or `estore(:,:,:,k)`.
      !!
      !! Reaches the exact same library entry point as the raw gemm --
      !! pic_gemm on the host, cublasDgemm_v2 on the device -- with the shapes
      !! computed here, so the result is bitwise identical to the equivalent
      !! raw call.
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
      !! Symmetric eigenproblem, shape-inferred: A is square and `contiguous`,
      !! n = size(a,1). A is overwritten with its eigenvectors, W gets the
      !! eigenvalues ascending, exactly as the raw syev leaves them -- this
      !! only reads n and lda off A's shape before calling it, so the result
      !! is bitwise identical to the equivalent raw call.
      !!
      !! A non-contiguous actual argument would force a HOST temporary and
      !! then hand the GPU a host address under `host_data use_device` inside
      !! the raw call -- a segfault. Pass a whole matrix or a contiguous
      !! section.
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
      !! The CUDA driver's per-thread "local" stack, reserved across the WHOLE
      !! device (every resident thread the GPU could ever run concurrently, not
      !! what the kernel that triggered it actually launched) the first time any
      !! kernel with a frame bigger than the current limit runs -- and never
      !! given back on its own. Measured here: `trc_pc_k2222_pcs2222` (the
      !! (dd|dd) four-centre class) has the largest stack frame in this whole
      !! library, 59568 bytes (`cuobjdump -res-usage`); on a V100 (80 SMs x 2048
      !! threads/SM = 163840 resident threads) that reservation is
      !! 163840*59568 = 9.09 GiB, matching the ~8.9 GiB this branch measured for
      !! the SAD guess's first non-DF Fock build (SAD always needs this class --
      !! cc-pVDZ oxygen's own d shell against itself -- regardless of `--df`).
      !! Nothing after the guess launches that four-centre path under `--df`
      !! (scf_fock_build_g never calls `eri%fock_resident` there), so MOST of the
      !! reservation -- everything above what the DF path's own largest kernel
      !! still needs, see `SMALL_STACK` below -- is pure waste for the rest of
      !! a `--df` run. `cudaDeviceSetLimit` on `cudaLimitStackSize` shrinks it
      !! back down immediately to that smaller, still-sufficient size; a later
      !! kernel that genuinely needs a bigger frame than THAT grows it again on
      !! its own next launch, at that kernel's own one-time cost, not this
      !! one's -- which is exactly the failure this function's own SMALL_STACK
      !! choice has to avoid: regrowing at the worst possible moment, with
      !! almost no free memory left, is a crash instead of a reservation.
      !!
      !! A no-op on the host build (no device, nothing to reserve), and on the
      !! AMD build, which sizes the scratch stack per launch.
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
      !! NOT CUDA's 1 KiB default: the three-centre DF kernels
      !! (trc_df_3c_k223, measured 28784 B/thread -- the next generation
      !! above it, the def2-universal-jkfit g-function classes, could be
      !! larger still) run AFTER this reset, inside the very fit this
      !! reset is clearing room for, and dropping below their own need
      !! only moves the regrowth -- at a moment chosen to have the LEAST
      !! free memory of the whole run, right after the fit's own setup
      !! block has claimed everything scf_df_choose_setup_block thought was safe
      !! -- to a cuLaunchKernel OOM instead of a cuMemAlloc one (measured:
      !! it did, at trc_df_3c_k223, with 1024 here). 32 KiB clears every
      !! three-centre and two-centre DF kernel class measured so far with
      !! margin, while still giving back the four-centre classes' own
      !! excess (the next ones down from k2222's 59568 B are the other
      !! four-centre p/d combinations, all still well above 32 KiB).
      integer(c_int) :: ierr
      ierr = cudadevicesetlimit(CUDA_LIMIT_STACK_SIZE, SMALL_STACK)
      if (ierr /= 0) error stop "trc_linalg: cudaDeviceSetLimit(cudaLimitStackSize) failed"
#endif
   end subroutine trc_release_local_mem_reservation

end module trc_linalg
