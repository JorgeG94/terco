!
! Pulay's DIIS on the coupled-cluster amplitudes, and the size of an amplitude step,
! on the device.
!
! The history holds, for up to `size` iterations, the NEW amplitude vector that
! `update` produced and the ERROR vector, the step it took: e = new - old, over
! the concatenated (t1, t2). That is the choice of mqc (mqc_czt_rcc `pack_step`),
! of PySCF (lib.diis on the differences of successive vectors) and of the spin-orbital
! path of mqc: the step vanishes exactly at convergence. The B matrix is the table
! of dot products <e_i, e_j>, one new row and column per push, through the
! linear-algebra handle's dot (cuBLAS on the device) in a fixed order. The
! constrained system
!
!     [ B  -1 ] [c]   [ 0]
!     [-1^T 0 ] [l] = [-1]          sum_i c_i = 1,   x = sum_i c_i vec_i
!
! is solved on the host, assembled oldest entry first and scaled to O(1) as in mqc's
! `diis_coefficients` (an unscaled B of 1e-16 against the -1 border makes the weights
! noise), by Gaussian elimination with partial pivoting and the same pivot floor.
! trc_scf_diis has a `solve_diis` that does the same, but it is private to the
! SCF's own module. This module's solver is public (`rccsd_diis_solve`): the open-shell
! amplitudes (trc_uccsd_diis) use the same system on their own history.
!
! BREAKDOWN. A B matrix that is not finite, or whose elimination meets a pivot below
! the floor (two error vectors that are numerically parallel, which is what a
! converged or stagnated iteration produces), is never used: `next` RESTARTS the
! history (the entry just pushed is dropped too, the next push starts a new one),
! counts it in `restarts`, says so in `status`, and hands back the plain new
! amplitudes. A step that is itself not finite (a NaN or an infinity anywhere in the
! update) is not pushed: `push` sets `finite` to .false. and `status`, and the stored
! vectors, the overlap matrix and the count are unchanged. The bad step was measured in
! an error slot (the oldest entry's when the ring is full), and the next finite push
! overwrites that slot.
!
! PACKED HISTORY (`init(..., packed=.true.)`). The solver's amplitudes have t2(i,j,a,b) = t2(j,i,b,a): the MP2
! start has it, the update keeps it to round-off and a DIIS combination is linear. With p = (i,a) and q = (j,b)
! (n_ov = o v values each) t2 is then a symmetric matrix T(p,q), and the history keeps only p >= q, column by
! column: a stored vector is the t1 block, then n_ov (n_ov + 1)/2 elements of t2, np = o v + n_ov (n_ov + 1)/2
! in all instead of n = o v + n_ov^2. The amplitude vector holds (T(p,q) + T(q,p))/2 off the diagonal and
! T(p,p) on it; the extrapolation combines the packed vectors (a GEMM for t1, one kernel for t2) and writes
! both (p,q) and (q,p) of the result, which is therefore exactly pair-symmetric (the iterates move at
! round-off only). The error vector holds the symmetrised step with its off-diagonal elements multiplied by
! sqrt(2), so that the plain dot of two packed errors is the full dot of the two symmetric steps
! (sum_pq e f = sum_p e_pp f_pp + 2 sum_{p>q} e_pq f_pq): B, hence the weights, are the full history's to
! round-off, through the same dot on vectors half as long. Packing is the caller's decision and is valid only
! for pair-symmetric amplitudes: the driver asks for it exactly when its ladder is told the amplitudes have
! the symmetry (`tau_symmetric`), so a run started from amplitudes of the caller's that lack it keeps the
! full history. The default is the full history, unchanged.
!
! THE STEP. Every push, with or without a history, reports in `step_max` the
! largest |e_p| and in `step_norm2` the Euclidean norm ||e||_2, both over the FULL vector also when the
! history is packed (the scaled packed dot is ||e||_2 of a symmetric step; the maximum is taken from the old
! and new amplitudes themselves, not from the averaged and scaled half). PySCF's
! conv_tol_normt (default 1e-5) is on the norm of t1 and the PACKED lower triangle of t2 (each off-diagonal pair
! once) of t_new - t_old, before the extrapolation, so `step_norm2`, which counts every pair of the full t2, is not
! PySCF's number: normt <= step_norm2 <= sqrt(2) normt (trc_rccsd_driver, CONVERGENCE). `step_max` is the
! stricter-per-element quantity the driver tests (max |e_p| <= ||e||_2 <= sqrt(n) max |e_p|).
! `step_max` is the maximum of npart = ceil(n_full/CHUNK) fixed partials, partial p over
! the elements p, p + npart, p + 2 npart, ..., one thread each, then of the partials on the host: a maximum is
! exact in any order, so it does not depend on the thread count. Interleaved, neighbouring threads read
! neighbouring elements: with a contiguous run of 4096 elements a thread, the partials of a push took 0.83 ms
! at o 20, v 265 (GH200), interleaved over 512 0.14 ms.
!
! MEMORY, o = active occupied, v = virtual, 8 bytes a double, host and device each: 2 np size doubles of
! history packed (2 n size full; the vectors and the errors) and npart partials. With size <= 1 there is no
! history of vectors and one error slot. At o 40, v 530, size 8 (10 waters, cc-pVTZ): packed 28.8 GB, full
! 57.5 GB.
!
! RESIDENCY. The history exists on the host AND on the device (`enter data` in
! `init`, `exit data` in `release`, on the same `this%name` expression); the device
! copy is the one used, the host mirror is never read.
!
! HOST HISTORY (`init(..., host=.true.)`). `vec` and `err` live on the host, and a column (one slot) is on the
! device only while it is used (`enter data` on the section), instead of 2 n size doubles resident: at o 40,
! v 530, size 8 packed, at most three vectors (5.4 GB) on the device instead of 28.8 GB. A push maps the next
! slot's two columns, computes the step and the packed new amplitudes into them with the same kernels, copies them
! down and unmaps them; the new row of B is computed on the device, each older error column copied up in turn and
! dotted with cuBLAS. The extrapolation is one host GEMV over the contiguous columns into `comb`, copied up and
! unpacked by the same kernel with one vector of weight 1 (exact). No host-side copy of a vector and no host dot:
! on GH200 those run on one thread (14-20 GB/s) while the link moves 125-300 GB/s, and a version that copied into
! the ring and dotted on the host cost 0.8 s an iteration at (H2O)9
! cc-pVTZ against 0.02 for the device history. `step_max` and `step_norm2` are computed on the device as before,
! so they are bitwise those of the device history; B and the weights differ from it at round-off (cuBLAS dots on
! the same vectors, but an extrapolation summed by the host BLAS). The host buffers are zeroed in `init`: a copy
! into host memory never written runs at a fraction of the link's speed on GH200. A kernel gets an array only as
! an explicit-shape dummy of a `kernel_*` routine. The extrapolation writes straight into
! the device copy of the amplitudes the caller hands in; the coefficients go up through a
! small mapped array.
!
! PINNED. After zeroing, `init` page-locks `err`, `vec` and `comb` (`device_memory_pin`; `release` unpins). Zeroing
! alone did not keep the copies fast in a real run: at (H2O)6 aug-cc-pVQZ (o 24, v 1002, 39 GB of ring) on GH200,
! NVHPC 26.11, the first push's copy down of one 2.3 GB column spun inside libcuda for over an hour (no page faults,
! no system time), rewriting the slot just before the copy did not help, and a standalone push of this module at the
! same size took 0.04 s right after `init` but 293 s after a 150 s pause. A page-locked buffer is copied by DMA,
! without the pageable path. If registration fails the ring stays pageable, with a warning.
!
! A STORED vector is addressed with default integers: its length (np packed, n full, or a SEGMENT's) above 2^31-1 is
! refused by `init` (status). The whole packed vector, which only the pack, unpack and scatter of the distributed history
! see, and the full amplitudes are indexed with 64-bit integers: no limit but the segment's.
! No MPI call. Over several ranks either the first rank alone holds the history (trc_rccsd_driver, RANKS), or the
! history is DISTRIBUTED (SEGMENTS below).
!
! SEGMENTS (`init(..., seg_len=)`, packed only). A rank holds only its own positions of the packed vector, its
! compact segment of `seg_len` elements (trc_rccsd_layout, THE DIIS SEGMENTS; rank 0's carries the t1 block), and
! the caller moves them (trc_rccsd_dist_diis). A push is `seg_partial`, a sum over the ranks of `red` (the caller's
! allreduce), `seg_commit`; the extrapolation is `seg_next`, which leaves the combined segment in `sv`:
!
!     se, sv     the staged error and vector segments, written by the caller (the scatter)
!     seg_partial   red(1) = <se, se> of this rank, red(1 + s) = <se, err_s> over the entries held in slot s
!     (allreduce)   red summed over the ranks: red(1) = ee, red(1 + s) the whole inner products
!     seg_commit    ee finite? then the segments enter the ring and B gets its new row from `red`
!     seg_next      the weights from B (the same on every rank, B being the allreduced table), sv = sum_m c_m vec_m
!
! Every decision (finite, restart, weights) is made from `red` and B, which are the same on every rank, so no rank
! needs telling what the others decided. `step_max` is measured where the whole step is (`step_of`, on the first rank
! over its full amplitudes) and handed to `seg_commit` already maximised over the ranks. The partial sums add
! the segments' dots in another order than one dot over the whole vector does: B and the weights agree with the
! whole-vector history's to round-off, not bitwise. The public `rccsd_diis_pack`, `_pack_err` and `_unpack` are the
! kernels of `push` and `next` on whole vectors.
#include "inc/trc_dc_index.inc"

module trc_rccsd_diis
   use pic_types, only: dp, int64
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_linalg, only: trc_linalg_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use pic_strings, only: to_string
   use trc_device_memory, only: device_memory_fits, device_memory_pin, device_memory_unpin
   use pic_blas_interfaces, only: pic_gemv
   use pic_logger, only: global_logger
   implicit none
   private

   integer, parameter :: CHUNK = 512  !! elements per partial maximum of the step (every npart-th element)
   real(dp), parameter :: PIVOT_FLOOR = 1.0e-14_dp  !! mqc's: below this a pivot is singular
   real(dp), parameter :: SQRT2 = 1.4142135623730951_dp  !! off-diagonal weight of a packed error element

   public :: trc_rccsd_diis_t, SQRT2
   public :: rccsd_diis_history_bytes, rccsd_diis_pack, rccsd_diis_pack_err, rccsd_diis_unpack, rccsd_diis_packed_len
   public :: rccsd_diis_pair_position, rccsd_diis_solve

   real(dp), parameter, public :: RCCSD_DIIS_FREE_FRACTION = 0.7_dp
   !! a driver keeps the DIIS history on the device when it takes at most this share of the free device memory at its
   !! start; the rest is for what the iterations allocate after it. GH200, (H2O)9 cc-pVTZ: a history of 18.9 GB with
   !! 41.0 GB free, and the run peaked 3.3 GB above the two (17% of the history, 8% of the free memory); (H2O)10, a
   !! history of 28.8 GB with 14.0 GB free, goes to the host at 9.02 s an iteration and fits. The open-shell driver
   !! (trc_uccsd_driver) uses the same share


   type :: trc_rccsd_diis_t
      !! The amplitude history and the last step
      type(error_t) :: status  !! set by `init`, and by `push` and `next` on a breakdown (the run goes on)
      integer :: no = 0
      integer :: nv = 0
      integer :: n = 0            !! length of one STORED vector: o v + n_ov (n_ov + 1)/2 packed, o v + o^2 v^2 full
      integer(int64) :: nfull = 0  !! length of the full vector, o v + o^2 v^2
      logical :: packed = .false.  !! t2 kept as the unique half (pair-symmetric amplitudes only, see the header)
      logical :: host = .false.   !! the history lives on the host, a slot on the device only while used (header)
      logical :: pinned = .false.  !! err, vec and comb of the host ring are page-locked (`device_memory_pin`)
      logical :: segmented = .false.  !! the history is this rank's compact segment (header, SEGMENTS)
      integer :: slot_next = 1    !! segmented: the slot the pending push would fill (set by `seg_partial`)
      integer :: size = 0         !! history length asked for; below 2 there is no extrapolation
      integer :: nstored = 0      !! entries in the history
      integer :: newest = 0       !! slot of the newest entry
      integer :: restarts = 0     !! breakdowns so far
      integer :: npart = 0        !! partial maxima
      logical :: finite = .true.  !! the last pushed step was finite
      real(dp) :: step_max = 0.0_dp     !! max |e| of the last pushed step
      real(dp) :: step_norm2 = 0.0_dp   !! ||e||_2 of the last pushed step
      real(dp), allocatable :: vec(:, :)      !! (n, size) new amplitudes, only when size >= 2
      real(dp), allocatable :: err(:, :)      !! (n, max(size, 1)) steps new - old
      real(dp), allocatable :: part(:)        !! partial maxima of the last step
      real(dp), allocatable :: coef(:)        !! (max(size, 1)) extrapolation weights, by slot
      real(dp), allocatable :: overlap(:, :)  !! (size, size) host only: <e_i, e_j> by slot
      real(dp), allocatable :: comb(:)        !! (n) host history only: the extrapolation, host GEMV then up
      real(dp), allocatable :: unit(:)        !! (1) host history only: the weight 1 that writes `comb` out
      real(dp), allocatable :: se(:)          !! (n) segmented: the staged error segment of the push, device
      real(dp), allocatable :: sv(:)          !! (n) segmented: the staged vector segment, then the extrapolated one, device
      real(dp), allocatable :: red(:)         !! (size + 1) segmented, host only: the inner products to sum over the ranks
   contains
      procedure :: init => diis_init
      procedure :: release => diis_release
      procedure :: reset => diis_reset
      procedure :: push => diis_push
      procedure :: next => diis_next
      procedure :: step_of => diis_step_of
      procedure :: seg_partial => diis_seg_partial
      procedure :: seg_commit => diis_seg_commit
      procedure :: seg_next => diis_seg_next
   end type trc_rccsd_diis_t

contains

   pure function rccsd_diis_history_bytes(no, nv, size, packed, seg_len) result(bytes)
      !! Device bytes of the history kept on the device (`init` without `host`): 2 n size doubles, n the stored
      !! length (header, MEMORY); 0 below size 2, which keeps no vectors. With `seg_len` n is the segment's.
      integer, intent(in) :: no, nv, size
      logical, intent(in) :: packed
      integer(int64), intent(in), optional :: seg_len
      integer(int64) :: bytes
      integer(int64) :: nov, nstore

      bytes = 0
      if (size < 2) return
      nov = int(no, int64)*nv
      nstore = nov + nov*nov
      if (packed) nstore = nov + nov*(nov + 1)/2
      if (present(seg_len)) nstore = seg_len
      bytes = 16_int64*nstore*size
   end function rccsd_diis_history_bytes

   subroutine diis_init(this, no, nv, size, packed, host, seg_len)
      !! An empty history for amplitudes of these dimensions. size < 2 keeps no vectors: only the step is measured.
      !! `packed` (default false) stores t2 as its unique half: only for amplitudes with t2(i,j,a,b) = t2(j,i,b,a).
      !! `host` (default false) keeps the history on the host (header, HOST HISTORY). `seg_len` (needs `packed` and
      !! size >= 2) makes it a SEGMENT of that many elements (header, SEGMENTS): the staging `se` and `sv` and the
      !! inner products `red` are allocated, and the stored length is the segment's.
      class(trc_rccsd_diis_t), intent(inout) :: this
      integer, intent(in) :: no, nv, size
      logical, intent(in), optional :: packed
      logical, intent(in), optional :: host
      integer(int64), intent(in), optional :: seg_len

      integer(int64) :: nstore, nov, need, stage
      integer :: nslot
      logical :: ok

      call this%release()
      call this%status%clear()
      if (no < 1 .or. nv < 1 .or. size < 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: need positive orbital counts and a history length >= 0")
         return
      end if
      this%packed = .false.
      if (present(packed)) this%packed = packed
      nov = int(no, int64)*nv
      this%nfull = nov + nov*nov
      nstore = this%nfull
      if (this%packed) nstore = nov + nov*(nov + 1)/2
      this%segmented = .false.
      if (present(seg_len)) then
         if (.not. this%packed .or. size < 2 .or. seg_len < 0) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: a segment needs a packed history of length >= 2")
            return
         end if
         this%segmented = .true.
         nstore = seg_len
      end if
      if (nstore > int(huge(0), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: a stored amplitude vector would have "// &
                              to_string(nstore)//" elements, above the limit of 2^31-1 (o v + o v (o v + 1)/2 packed, "// &
                              "o v + o^2 v^2 full)")
         this%segmented = .false.
         return
      end if
      this%no = no
      this%nv = nv
      this%n = int(nstore)
      this%size = size
      this%npart = int((this%nfull + CHUNK - 1)/CHUNK)
      nslot = max(size, 1)
      this%host = .false.
      if (present(host)) this%host = host .and. size >= 2
      stage = 0
      if (this%segmented) stage = 2_int64*this%n
      ! what is mapped at once: the device history, or on the host ring the two columns a push holds (the error and
      ! the vector of the slot, or the new error and an older one) and the partials and weights
      if (this%host) then
         need = 8_int64*(2_int64*this%n + this%npart + nslot + 1 + stage)
      else
         need = 8_int64*(int(this%n, int64)*nslot + merge(int(this%n, int64)*size, 0_int64, size >= 2) + this%npart + nslot + &
                         stage)
      end if
      if (this%host) then
         ok = device_memory_fits(this%status, "trc_rccsd_diis: the DIIS history (o "//to_string(no)//", v "//to_string(nv)// &
                                 ", size "//to_string(size)//")", need)
      else
         ok = device_memory_fits(this%status, "trc_rccsd_diis: the DIIS history (o "//to_string(no)//", v "//to_string(nv)// &
                                 ", size "//to_string(size)//")", need, &
                                 hint="use a shorter history (--cc-diis) or keep the history on the host")
      end if
      if (.not. ok) then
         call this%release()
         return
      end if
      if (this%host) then
         ! the ring on the host, zeroed now (first touch); only the partials and the weights stay on the device
         allocate (this%err(this%n, nslot), this%vec(this%n, size), this%overlap(size, size))
         allocate (this%comb(this%n), this%part(this%npart), this%coef(nslot), this%unit(1))
         this%err = 0.0_dp
         this%vec = 0.0_dp
         this%comb = 0.0_dp
         this%overlap = 0.0_dp
         this%unit = 1.0_dp
         call pin_ring(this)
         !$acc enter data create(this%part, this%coef)
         !$acc enter data copyin(this%unit)
         call alloc_segment_staging(this)
         call this%reset()
         return
      end if
      allocate (this%err(this%n, nslot), this%part(this%npart), this%coef(nslot))
      !$acc enter data create(this%err, this%part, this%coef)
      if (size >= 2) then
         allocate (this%vec(this%n, size), this%overlap(size, size))
         !$acc enter data create(this%vec)
         this%overlap = 0.0_dp
      end if
      call alloc_segment_staging(this)
      call this%reset()
   end subroutine diis_init

   subroutine diis_release(this)
      !! Frees host and device copies; safe on an empty type
      class(trc_rccsd_diis_t), intent(inout) :: this

      if (this%host) then
         ! nothing of the ring is mapped between calls
         call unpin_ring(this)
         if (allocated(this%err)) deallocate (this%err)
         if (allocated(this%vec)) deallocate (this%vec)
         if (allocated(this%comb)) deallocate (this%comb)
         if (allocated(this%unit)) then
            !$acc exit data delete(this%unit)
            deallocate (this%unit)
         end if
      end if
      if (allocated(this%err)) then
         !$acc exit data delete(this%err)
         deallocate (this%err)
      end if
      if (allocated(this%part)) then
         !$acc exit data delete(this%part)
         deallocate (this%part)
      end if
      if (allocated(this%coef)) then
         !$acc exit data delete(this%coef)
         deallocate (this%coef)
      end if
      if (allocated(this%vec)) then
         !$acc exit data delete(this%vec)
         deallocate (this%vec)
      end if
      if (allocated(this%overlap)) deallocate (this%overlap)
      if (allocated(this%se)) then
         !$acc exit data delete(this%se)
         deallocate (this%se)
      end if
      if (allocated(this%sv)) then
         !$acc exit data delete(this%sv)
         deallocate (this%sv)
      end if
      if (allocated(this%red)) deallocate (this%red)
      this%segmented = .false.
      this%slot_next = 1
      this%no = 0
      this%nv = 0
      this%n = 0
      this%nfull = 0
      this%packed = .false.
      this%host = .false.
      this%size = 0
      this%nstored = 0
      this%newest = 0
      this%restarts = 0
      this%npart = 0
   end subroutine diis_release

   subroutine diis_reset(this)
      !! Forgets the history (the restart count and the last step stay)
      class(trc_rccsd_diis_t), intent(inout) :: this

      this%nstored = 0
      this%newest = 0
   end subroutine diis_reset

   function diis_ready(this, old, new) result(ok)
      !! True when the history and both amplitude sets have the same dimensions
      class(trc_rccsd_diis_t), intent(inout) :: this
      type(trc_rccsd_amps_t), intent(in) :: old, new
      logical :: ok

      ok = .false.
      if (.not. allocated(this%err)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: used before init")
         return
      end if
      if (.not. allocated(old%t1) .or. .not. allocated(new%t1) .or. .not. allocated(old%t2) .or. .not. allocated(new%t2)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: the amplitudes are not initialised")
         return
      end if
      if (old%no /= this%no .or. old%nv /= this%nv .or. new%no /= this%no .or. new%nv /= this%nv) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: (no, nv) of the amplitudes differ from the history's")
         return
      end if
      ok = .true.
   end function diis_ready

   subroutine diis_push(this, la, old, new, keep)
      !! Measures the step e = new - old (`step_max`, `step_norm2`, `finite`) and, when `keep` and the history exists,
      !! appends (new, e) to it. A step that is not finite is measured but never appended: the vectors, the
      !! overlaps and the count stay as they were, though the error slot the next push takes (the oldest entry's
      !! when the ring is full) may hold the bad step until that push overwrites it. Once `keep` has been true it
      !! must stay true: while it is false the step is measured in slot 1, which a non-empty history owns.
      class(trc_rccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_amps_t), intent(in) :: old, new
      logical, intent(in) :: keep

      integer :: slot, i, other, n1
      integer(int64) :: n2
      real(dp) :: ee, dot

      call this%status%clear()
      this%finite = .false.
      this%step_max = huge(1.0_dp)
      this%step_norm2 = huge(1.0_dp)
      if (.not. diis_ready(this, old, new)) return
      if (this%host) then
         call push_host(this, la, old, new, keep)
         return
      end if
      slot = 1
      if (keep .and. this%size >= 2) slot = modulo(this%newest, this%size) + 1
      n1 = this%no*this%nv
      n2 = this%nfull - n1
      if (this%packed) then
         call kernel_step_packed(this%no, this%nv, n2, int(this%n, int64), old%t1, old%t2, new%t1, new%t2, this%err(1, slot))
         ! the maximum of the full step, not of the averaged and sqrt(2)-scaled half
         call kernel_chunk_max_diff(n1, n2, this%npart, old%t1, old%t2, new%t1, new%t2, this%part)
      else
         call kernel_step(n1, this%n - n1, old%t1, old%t2, new%t1, new%t2, this%err(1, slot))
         call kernel_chunk_max(this%n, this%npart, this%err(1, slot), this%part)
      end if
      ee = la%dot(this%n, this%err(1, slot), this%err(1, slot))
      !$acc update self(this%part)
      ! A NaN makes `ee` NaN and an infinity or an overflow makes it huge: neither compares <= huge
      this%finite = ee <= huge(1.0_dp) .and. ee >= 0.0_dp
      if (.not. this%finite) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: the amplitude step is not finite")
         return
      end if
      this%step_norm2 = sqrt(ee)
      this%step_max = maxval(this%part)
      if (.not. keep .or. this%size < 2) return

      if (this%packed) then
         call kernel_pack_amps(this%no, this%nv, n2, int(this%n, int64), new%t1, new%t2, this%vec(1, slot))
      else
         call kernel_copy_amps(n1, this%n - n1, new%t1, new%t2, this%vec(1, slot))
      end if
      this%newest = slot
      if (this%nstored < this%size) this%nstored = this%nstored + 1
      ! the new row and column: <e_slot, e_j> for every entry held (the diagonal is `ee`)
      do i = 1, this%nstored
         other = slot_of_age(this, i)
         if (other == slot) then
            dot = ee
         else
            dot = la%dot(this%n, this%err(1, slot), this%err(1, other))
         end if
         this%overlap(slot, other) = dot
         this%overlap(other, slot) = dot
      end do
   end subroutine diis_push

   subroutine push_host(this, la, old, new, keep)
      !! `push` with the history on the host: the next slot's buffers are mapped, the step and the packed new
      !! amplitudes computed into them by the same kernels and measured there, copied down and unmapped; the new
      !! row of B is computed on the device, each older error mapped in turn
      class(trc_rccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_amps_t), intent(in) :: old, new
      logical, intent(in) :: keep

      integer :: slot, i, other, n1
      integer(int64) :: n2
      real(dp) :: ee, dot

      n1 = this%no*this%nv
      n2 = this%nfull - n1
      ! the slot the entry would take; before the first kept push it is free, after it `keep` stays true
      slot = modulo(this%newest, this%size) + 1
      !$acc enter data create(this%err(:, slot), this%vec(:, slot))
      if (this%packed) then
         call kernel_step_packed(this%no, this%nv, n2, int(this%n, int64), old%t1, old%t2, new%t1, new%t2, this%err(1, slot))
         call kernel_chunk_max_diff(n1, n2, this%npart, old%t1, old%t2, new%t1, new%t2, this%part)
      else
         call kernel_step(n1, this%n - n1, old%t1, old%t2, new%t1, new%t2, this%err(1, slot))
         call kernel_chunk_max(this%n, this%npart, this%err(1, slot), this%part)
      end if
      ee = la%dot(this%n, this%err(1, slot), this%err(1, slot))
      !$acc update self(this%part)
      this%finite = ee <= huge(1.0_dp) .and. ee >= 0.0_dp
      if (.not. this%finite .or. .not. keep) then
         ! the host buffers were not written: a refused or unkept step leaves the ring as it was
         !$acc exit data delete(this%err(:, slot), this%vec(:, slot))
         if (.not. this%finite) call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: the amplitude step is not finite")
         if (this%finite) then
            this%step_norm2 = sqrt(ee)
            this%step_max = maxval(this%part)
         end if
         return
      end if
      this%step_norm2 = sqrt(ee)
      this%step_max = maxval(this%part)
      if (this%packed) then
         call kernel_pack_amps(this%no, this%nv, n2, int(this%n, int64), new%t1, new%t2, this%vec(1, slot))
      else
         call kernel_copy_amps(n1, this%n - n1, new%t1, new%t2, this%vec(1, slot))
      end if
      !$acc exit data copyout(this%vec(:, slot))
      !$acc update self(this%err(:, slot))
      this%newest = slot
      if (this%nstored < this%size) this%nstored = this%nstored + 1
      ! the new row on the device: each older error up in turn, dotted with the new one where it already is
      do i = 1, this%nstored
         other = slot_of_age(this, i)
         if (other == slot) then
            dot = ee
         else
            !$acc enter data copyin(this%err(:, other))
            dot = la%dot(this%n, this%err(1, slot), this%err(1, other))
            !$acc exit data delete(this%err(:, other))
         end if
         this%overlap(slot, other) = dot
         this%overlap(other, slot) = dot
      end do
      !$acc exit data delete(this%err(:, slot))
   end subroutine push_host

   subroutine pin_ring(this)
      !! Page-locks err, vec and comb of a host ring (`device_memory_pin`: nothing on a host or HIP build). A failure
      !! is logged and the ring stays pageable, which works, slowly on GH200 (header, PINNED)
      type(trc_rccsd_diis_t), intent(inout), target :: this

      logical :: done(3)
      integer :: code(3)

      done = .false.
      code = 0
      if (allocated(this%err)) call device_memory_pin(this%err, size(this%err, kind=int64), done(1), code(1))
      if (allocated(this%vec)) call device_memory_pin(this%vec, size(this%vec, kind=int64), done(2), code(2))
      if (allocated(this%comb)) call device_memory_pin(this%comb, size(this%comb, kind=int64), done(3), code(3))
      this%pinned = all(done)
      if (.not. this%pinned) then
         if (any(code /= 0)) then
            call global_logger%warning("trc_rccsd_diis: page-locking the host DIIS history failed (status "// &
                                       to_string(maxval(abs(code)))//"); it stays pageable, and its copies can be slow")
         end if
         call unpin_ring(this, done)
      end if
   end subroutine pin_ring

   subroutine unpin_ring(this, registered)
      !! Undoes pin_ring; with `registered` (what each `device_memory_pin` reported) only what succeeded
      type(trc_rccsd_diis_t), intent(inout) :: this
      logical, intent(in), optional :: registered(3)

      logical :: done(3)

      if (present(registered)) then
         done = registered
      else
         done = this%pinned
      end if
      if (done(1) .and. allocated(this%err)) call device_memory_unpin(this%err)
      if (done(2) .and. allocated(this%vec)) call device_memory_unpin(this%vec)
      if (done(3) .and. allocated(this%comb)) call device_memory_unpin(this%comb)
      this%pinned = .false.
   end subroutine unpin_ring

   pure function slot_of_age(this, age) result(slot)
      !! Slot of the age-th oldest entry, age = 1 .. nstored (the history is a ring, nothing is shifted)
      class(trc_rccsd_diis_t), intent(in) :: this
      integer, intent(in) :: age
      integer :: slot

      slot = modulo(this%newest - this%nstored + age - 1, this%size) + 1
   end function slot_of_age

   subroutine diis_next(this, la, new, amps, extrapolated)
      !! The next iterate, into `amps`: the DIIS combination of the history when it holds two entries or more and
      !! its system is solvable, else a copy of `new`. A breakdown restarts the history (see the module header).
      !! `amps` may be the `old` of the last push (it is not read here).
      class(trc_rccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_amps_t), intent(in) :: new
      type(trc_rccsd_amps_t), intent(inout) :: amps
      logical, intent(out) :: extrapolated

      real(dp), allocatable :: weights(:)
      integer :: i, n1, n2
      logical :: ok

      extrapolated = .false.
      n1 = this%no*this%nv
      n2 = this%n - n1
      if (this%size >= 2 .and. this%nstored >= 2) then
         allocate (weights(this%nstored))
         call solve_weights(this, weights, ok)
         if (ok) then
            this%coef = 0.0_dp
            do i = 1, this%nstored
               this%coef(slot_of_age(this, i)) = weights(i)
            end do
            if (this%host) then
               call next_host(this, la, amps)
               extrapolated = .true.
               return
            end if
            !$acc update device(this%coef)
            ! slots 1..nstored are exactly the ones in use (a ring fills them in order before it wraps)
            call la%gemm("N", "N", n1, 1, this%nstored, 1.0_dp, this%vec(1, 1), this%n, this%coef, this%nstored, &
                         0.0_dp, amps%t1, n1)
            if (this%packed) then
               ! the half, combined and written to (i,j,a,b) and (j,i,b,a) in one pass: no packed scratch
               call kernel_extrapolate_unpack(this%no, this%nv, this%nfull - n1, int(this%n, int64), this%nstored, this%vec, &
                                              this%coef, amps%t2)
            else
               call la%gemm("N", "N", n2, 1, this%nstored, 1.0_dp, this%vec(n1 + 1, 1), this%n, this%coef, &
                            this%nstored, 0.0_dp, amps%t2, n2)
            end if
            extrapolated = .true.
         else
            this%restarts = this%restarts + 1
            call this%reset()
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: the DIIS system is singular or not finite; "// &
                                 "history restarted")
         end if
      end if
      if (.not. extrapolated) call kernel_copy_amps_out(n1, this%nfull - n1, new%t1, new%t2, amps%t1, amps%t2)
   end subroutine diis_next

   subroutine alloc_segment_staging(this)
      !! The staging segments of a segmented history, mapped, and the host table of inner products (header, SEGMENTS)
      type(trc_rccsd_diis_t), intent(inout) :: this

      if (.not. this%segmented) return
      allocate (this%se(this%n), this%sv(this%n), this%red(this%size + 1))
      this%red = 0.0_dp
      ! the staging is written by the scatter before anything reads it: not zeroed, the host copy is never touched
      !$acc enter data create(this%se, this%sv)
   end subroutine alloc_segment_staging

   function diis_step_of(this, old, new) result(smax)
      !! max |new - old| over the FULL concatenated (t1, t2), the maximum of the partials `push` measures, bitwise the
      !! same number. For a segmented history, whose first rank holds the whole amplitudes: the others do not call it.
      !! Needs `init` (the partials' array) and device-present amplitudes.
      class(trc_rccsd_diis_t), intent(inout) :: this
      type(trc_rccsd_amps_t), intent(in) :: old, new
      real(dp) :: smax

      integer :: n1
      integer(int64) :: n2

      smax = huge(1.0_dp)
      call this%status%clear()
      if (.not. diis_ready(this, old, new)) return
      n1 = this%no*this%nv
      n2 = this%nfull - n1
      call kernel_chunk_max_diff(n1, n2, this%npart, old%t1, old%t2, new%t1, new%t2, this%part)
      !$acc update self(this%part)
      smax = maxval(this%part)
   end function diis_step_of

   subroutine diis_seg_partial(this, la, keep)
      !! The rank's part of a push of the staged segments `se` (error) and `sv` (vector) into `red`: red(1) = <se, se>
      !! and, when `keep` and the history exists, red(1 + s) = <se, err_s> for every entry held in slot s other than the
      !! slot the push will fill. The caller sums `red` over the ranks. Nothing else changes (header, SEGMENTS).
      class(trc_rccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in) :: keep

      integer :: s

      call this%status%clear()
      this%slot_next = 1
      if (keep .and. this%size >= 2) this%slot_next = modulo(this%newest, this%size) + 1
      this%red = 0.0_dp
      if (.not. this%segmented) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: seg_partial on a history that is not segmented")
         return
      end if
      if (this%n > 0) this%red(1) = la%dot(this%n, this%se, this%se)
      if (.not. keep .or. this%size < 2 .or. this%n == 0) return
      do s = 1, this%nstored
         if (s == this%slot_next) cycle
         if (this%host) then
            !$acc enter data copyin(this%err(:, s))
            this%red(1 + s) = la%dot(this%n, this%se, this%err(1, s))
            !$acc exit data delete(this%err(:, s))
         else
            this%red(1 + s) = la%dot(this%n, this%se, this%err(1, s))
         end if
      end do
   end subroutine diis_seg_partial

   subroutine diis_seg_commit(this, keep, step_max)
      !! The push of the staged segments, after `red` was summed over the ranks: sets `finite`, `step_norm2` (from
      !! red(1), the whole <e, e>) and `step_max` (the caller's, already the maximum over the ranks), and, when `keep`
      !! and the history exists, appends the segments (`se` to the error ring, `sv` to the vector ring) with the new row
      !! of B from `red`. A step that is not finite is measured and not appended, as `push`.
      class(trc_rccsd_diis_t), intent(inout) :: this
      logical, intent(in) :: keep
      real(dp), intent(in) :: step_max

      integer :: slot, i, other
      real(dp) :: ee, dot

      call this%status%clear()
      this%finite = .false.
      this%step_max = huge(1.0_dp)
      this%step_norm2 = huge(1.0_dp)
      if (.not. this%segmented) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: seg_commit on a history that is not segmented")
         return
      end if
      ee = this%red(1)
      this%finite = ee <= huge(1.0_dp) .and. ee >= 0.0_dp
      if (.not. this%finite) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: the amplitude step is not finite")
         return
      end if
      this%step_norm2 = sqrt(ee)
      this%step_max = step_max
      if (.not. keep .or. this%size < 2) return
      slot = this%slot_next
      if (this%n > 0) then
         if (this%host) then
            ! the host ring: the staged segments come down into the slot's columns
            !$acc update self(this%se, this%sv)
            this%err(:, slot) = this%se
            this%vec(:, slot) = this%sv
         else
            call kernel_seg_copy(this%n, this%se, this%err(1, slot))
            call kernel_seg_copy(this%n, this%sv, this%vec(1, slot))
         end if
      end if
      this%newest = slot
      if (this%nstored < this%size) this%nstored = this%nstored + 1
      do i = 1, this%nstored
         other = slot_of_age(this, i)
         dot = merge(ee, this%red(1 + other), other == slot)
         this%overlap(slot, other) = dot
         this%overlap(other, slot) = dot
      end do
   end subroutine diis_seg_commit

   subroutine diis_seg_next(this, la, extrapolated)
      !! The extrapolated segment, into `sv`: the DIIS combination of the history when it holds two entries or more
      !! and its system is solvable, else `sv` stays the staged new segment. A breakdown restarts the history, as
      !! `next`; every rank solves the same B and reaches the same weights and the same restart.
      class(trc_rccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      logical, intent(out) :: extrapolated

      real(dp), allocatable :: weights(:)
      integer :: i
      logical :: ok

      extrapolated = .false.
      if (.not. this%segmented) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: seg_next on a history that is not segmented")
         return
      end if
      if (this%nstored < 2) return
      allocate (weights(this%nstored))
      call solve_weights(this, weights, ok)
      if (.not. ok) then
         this%restarts = this%restarts + 1
         call this%reset()
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_diis: the DIIS system is singular or not finite; "// &
                              "history restarted")
         return
      end if
      this%coef = 0.0_dp
      do i = 1, this%nstored
         this%coef(slot_of_age(this, i)) = weights(i)
      end do
      extrapolated = .true.
      if (this%n == 0) return
      if (this%host) then
         call pic_gemv(this%vec(:, 1:this%nstored), this%coef(1:this%nstored), this%comb, alpha=1.0_dp, beta=0.0_dp)
         this%sv = this%comb
         !$acc update device(this%sv)
      else
         !$acc update device(this%coef)
         call kernel_combine_seg(this%n, this%nstored, this%vec, this%coef, this%sv)
      end if
   end subroutine diis_seg_next

   subroutine next_host(this, la, amps)
      !! The extrapolation with the history on the host: comb = vec(:, 1:nstored) coef, one host GEMV over the
      !! contiguous columns (threaded where the host BLAS is), copied up and written to the amplitudes as one vector
      !! of weight 1, so the device side is a copy, exactly
      class(trc_rccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_amps_t), intent(inout) :: amps

      integer :: n1, n2

      n1 = this%no*this%nv
      n2 = this%n - n1
      ! slots 1..nstored are exactly the ones in use (a ring fills them in order before it wraps)
      call pic_gemv(this%vec(:, 1:this%nstored), this%coef(1:this%nstored), this%comb, alpha=1.0_dp, beta=0.0_dp)
      ! out through the unit weight: `coef` keeps the DIIS weights, by slot, as with the device history
      !$acc enter data copyin(this%comb)
      call la%gemm("N", "N", n1, 1, 1, 1.0_dp, this%comb, this%n, this%unit, 1, 0.0_dp, amps%t1, n1)
      if (this%packed) then
         call kernel_extrapolate_unpack(this%no, this%nv, this%nfull - n1, int(this%n, int64), 1, this%comb, this%unit, amps%t2)
      else
         call la%gemm("N", "N", n2, 1, 1, 1.0_dp, this%comb(n1 + 1), this%n, this%unit, 1, 0.0_dp, amps%t2, n2)
      end if
      !$acc exit data delete(this%comb)
   end subroutine next_host

   subroutine solve_weights(this, weights, ok)
      !! The DIIS weights, oldest entry first, from the cached overlaps; `ok` false on a non-finite B or a small pivot
      class(trc_rccsd_diis_t), intent(in) :: this
      real(dp), intent(out) :: weights(:)
      logical, intent(out) :: ok

      real(dp), allocatable :: b(:, :)
      integer :: m, i, j

      m = this%nstored
      allocate (b(m, m))
      do j = 1, m
         do i = 1, m
            b(i, j) = this%overlap(slot_of_age(this, i), slot_of_age(this, j))
         end do
      end do
      call rccsd_diis_solve(b, weights, ok)
   end subroutine solve_weights

   subroutine rccsd_diis_solve(b, weights, ok)
      !! The DIIS weights of the overlap table b(i,j) = <e_i, e_j> (any order; the weights come in the same), from the
      !! bordered system of the module header, scaled and eliminated as described there. `ok` is false on a b that is
      !! not finite, a pivot below the floor or weights that are not finite; `weights` is then 0. Shared by the
      !! open-shell solver (trc_uccsd_diis), whose history is laid out differently but whose system is this one.
      real(dp), intent(in) :: b(:, :)
      real(dp), intent(out) :: weights(:)
      logical, intent(out) :: ok

      real(dp), allocatable :: aug(:, :), coeffs(:)
      real(dp) :: scale
      integer :: m

      m = size(b, 1)
      allocate (aug(m + 1, m + 2), coeffs(m + 1))
      aug = 0.0_dp
      aug(1:m, 1:m) = b
      weights = 0.0_dp
      ok = all(abs(aug(1:m, 1:m)) <= huge(1.0_dp))
      if (.not. ok) return
      ! scale the error block to O(1) against the -1 border; the weights are invariant, the multiplier alone rescales
      scale = maxval(abs(aug(1:m, 1:m)))
      if (scale > 0.0_dp) aug(1:m, 1:m) = aug(1:m, 1:m)/scale
      aug(1:m, m + 1) = -1.0_dp
      aug(m + 1, 1:m) = -1.0_dp
      aug(m + 1, m + 2) = -1.0_dp
      call eliminate(m + 1, aug, coeffs, ok)
      if (ok) ok = all(abs(coeffs) <= huge(1.0_dp))
      if (ok) weights = coeffs(1:m)
   end subroutine rccsd_diis_solve

   subroutine eliminate(m, aug, x, ok)
      !! Gaussian elimination with partial pivoting of the m x m system in aug(:, 1:m) with right-hand side aug(:, m+1)
      integer, intent(in) :: m
      real(dp), intent(inout) :: aug(m, m + 1)
      real(dp), intent(out) :: x(m)
      logical, intent(out) :: ok

      integer :: i, j, p
      real(dp) :: pivot, factor

      ok = .true.
      x = 0.0_dp
      do i = 1, m
         p = i
         do j = i + 1, m
            if (abs(aug(j, i)) > abs(aug(p, i))) p = j
         end do
         if (p /= i) aug([i, p], :) = aug([p, i], :)
         pivot = aug(i, i)
         if (.not. (abs(pivot) >= PIVOT_FLOOR)) then
            ok = .false.
            return
         end if
         do j = i + 1, m
            factor = aug(j, i)/pivot
            aug(j, :) = aug(j, :) - factor*aug(i, :)
         end do
      end do
      do i = m, 1, -1
         x(i) = (aug(i, m + 1) - sum(aug(i, i + 1:m)*x(i + 1:m)))/aug(i, i)
      end do
   end subroutine eliminate

   ! ---------------------------------------------------------------------
   ! the kernels. Each takes its arrays as explicit-shape dummies and runs one
   ! `do concurrent` over ONE flattened index, whose body calls an item routine
   ! of this module. No `x%name` appears in any of them.
   ! ---------------------------------------------------------------------
   subroutine kernel_step(n1, n2, old1, old2, new1, new2, e)
      !! e = (new1 - old1, new2 - old2) as one vector
      integer, intent(in) :: n1, n2
      real(dp), intent(in) :: old1(n1), old2(n2), new1(n1), new2(n2)
      real(dp), intent(out) :: e(n1 + n2)
      integer :: t

      do concurrent(t=1:n1 + n2)
         e(t) = step_item(TRC_DC_INDEX(t), n1, n2, old1, old2, new1, new2)
      end do
   end subroutine kernel_step

   subroutine kernel_copy_amps(n1, n2, a1, a2, v)
      !! v = (a1, a2) as one vector
      integer, intent(in) :: n1, n2
      real(dp), intent(in) :: a1(n1), a2(n2)
      real(dp), intent(out) :: v(n1 + n2)
      integer :: t

      do concurrent(t=1:n1 + n2)
         v(t) = join_item(TRC_DC_INDEX(t), n1, n2, a1, a2)
      end do
   end subroutine kernel_copy_amps

   subroutine kernel_copy_amps_out(n1, n2, a1, a2, b1, b2)
      !! (b1, b2) = (a1, a2)
      integer, intent(in) :: n1
      integer(int64), intent(in) :: n2
      real(dp), intent(in) :: a1(n1), a2(n2)
      real(dp), intent(out) :: b1(n1), b2(n2)
      integer :: t
      integer(int64) :: s

      do concurrent(t=1:n1)
         b1(t) = a1(t)
      end do
      do concurrent(s=1:n2)
         b2(s) = a2(s)
      end do
   end subroutine kernel_copy_amps_out

   subroutine kernel_step_packed(no, nv, n2, nstore, old1, old2, new1, new2, e)
      !! e = (new1 - old1, the packed half of the symmetrised t2 step scaled by sqrt(2) off the diagonal)
      integer, intent(in) :: no, nv
      integer(int64), intent(in) :: nstore, n2
      real(dp), intent(in) :: old1(no*nv), old2(n2), new1(no*nv), new2(n2)
      real(dp), intent(out) :: e(nstore)
      integer :: t
      integer(int64) :: s, k, r

      do concurrent(t=1:no*nv)
         e(t) = new1(t) - old1(t)
      end do
      ! one thread per element of the FULL t2, in its storage order, the ones of the upper half idle: the partner
      ! (j,i,b,a) of a run over (i,j) lies in the one contiguous no x no block (b,a), so both reads stay local
      do concurrent(s=1:n2) local(k, r)
         call pair_indices(TRC_DC_INDEX(s), no, nv, k, r)
         if (k > 0) e(no*nv + k) = packed_step_item(TRC_DC_INDEX(s), TRC_DC_INDEX(r), n2, old2, new2)
      end do
   end subroutine kernel_step_packed

   pure function rccsd_diis_packed_len(no, nv) result(n)
      !! The length of the packed vector, o v + o v (o v + 1)/2, in 64 bits: o v (o v + 1) overflows 32 bits at
      !! o v > 46340, and the production class (o 24, v 2300) has o v = 55200
      integer, intent(in) :: no, nv
      integer(int64) :: n
      integer(int64) :: nov

      nov = int(no, int64)*nv
      n = nov + nov*(nov + 1)/2
   end function rccsd_diis_packed_len

   subroutine kernel_seg_copy(n, a, b)
      !! b = a over a segment
      integer, intent(in) :: n
      real(dp), intent(in) :: a(n)
      real(dp), intent(out) :: b(n)
      integer :: t

      do concurrent(t=1:n)
         b(t) = a(t)
      end do
   end subroutine kernel_seg_copy

   subroutine kernel_combine_seg(n, nuse, vec, coef, out)
      !! out(t) = sum_m coef(m) vec(t, m), m = 1 .. nuse in ascending order (the t2 order of the extrapolation)
      integer, intent(in) :: n, nuse
      real(dp), intent(in) :: vec(n, nuse), coef(nuse)
      real(dp), intent(out) :: out(n)
      integer :: t

      do concurrent(t=1:n)
         out(t) = combine_item(int(TRC_DC_INDEX(t), int64), int(n, int64), nuse, vec, coef)
      end do
   end subroutine kernel_combine_seg

   subroutine kernel_copy_t1(n, v, t1)
      !! t1 = the first n elements of v
      integer, intent(in) :: n
      real(dp), intent(in) :: v(n)
      real(dp), intent(out) :: t1(n)
      integer :: t

      do concurrent(t=1:n)
         t1(t) = v(t)
      end do
   end subroutine kernel_copy_t1

   subroutine rccsd_diis_pack(no, nv, a1, a2, v)
      !! The packed history vector of the amplitudes (a1, a2) as `push` stores it: a1, then the lower triangle of the
      !! pair-averaged t2. For the layout's DIIS segments to be tested against the real packing, and for the first rank
      !! of a distributed history to pack the vector it scatters. A kernel: on a device build the arrays must be
      !! device-present. The sizes and the indices are 64-bit (o v o v overflows 32 bits at o v > 46340, and the packed
      !! vector passes 2^31-1 elements at o v = 65536): no limit on the length.
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: a1(no*nv), a2(int(no, int64)*no*nv*nv)
      real(dp), intent(out) :: v(rccsd_diis_packed_len(no, nv))

      integer(int64) :: nov, np

      nov = int(no, int64)*nv
      np = rccsd_diis_packed_len(no, nv)
      call kernel_pack_amps(no, nv, nov*nov, np, a1, a2, v)
   end subroutine rccsd_diis_pack

   subroutine rccsd_diis_pack_err(no, nv, old1, old2, new1, new2, e)
      !! The packed ERROR vector of the step new - old as `push` stores it: new1 - old1, then the lower triangle of the
      !! pair-averaged t2 step, times sqrt(2) off the diagonal. 64-bit sizes as `rccsd_diis_pack`; a kernel.
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: old1(no*nv), new1(no*nv)
      real(dp), intent(in) :: old2(int(no, int64)*no*nv*nv), new2(int(no, int64)*no*nv*nv)
      real(dp), intent(out) :: e(rccsd_diis_packed_len(no, nv))

      integer(int64) :: nov, np

      nov = int(no, int64)*nv
      np = rccsd_diis_packed_len(no, nv)
      call kernel_step_packed(no, nv, nov*nov, np, old1, old2, new1, new2, e)
   end subroutine rccsd_diis_pack_err

   subroutine rccsd_diis_unpack(no, nv, v, unit, t1, t2)
      !! The amplitudes of a packed history vector `v`, as `next` writes them: t1 = the first o v elements and
      !! t2(i,j,a,b) = t2(j,i,b,a) = the packed element of the pair, exactly (one vector of weight 1, which is how the
      !! host history's extrapolation is written out). `unit` is one element holding 1.0, device-present on a device
      !! build (the history's `unit` of a host ring, or any mapped scalar of that value). A kernel; 64-bit sizes as
      !! `rccsd_diis_pack`.
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: v(rccsd_diis_packed_len(no, nv))
      real(dp), intent(in) :: unit(1)
      real(dp), intent(out) :: t1(no*nv)
      real(dp), intent(inout) :: t2(int(no, int64)*no*nv*nv)

      integer(int64) :: nov, np

      nov = int(no, int64)*nv
      np = rccsd_diis_packed_len(no, nv)
      call kernel_copy_t1(no*nv, v, t1)
      call kernel_extrapolate_unpack(no, nv, nov*nov, np, 1, v, unit, t2)
   end subroutine rccsd_diis_unpack

   pure subroutine rccsd_diis_pair_position(s, no, nv, k, r)
      !! The pack's own decoding of position s of t2(i,j,a,b), in 64 bits (o^2 v^2 passes 2^31-1): k, the position of the pair
      !! in the packed lower half (0 for p < q), r, the position of the partner t2(j,i,b,a). For the index checks
      integer(int64), intent(in) :: s
      integer, intent(in) :: no, nv
      integer(int64), intent(out) :: k, r

      call pair_indices(s, no, nv, k, r)
   end subroutine rccsd_diis_pair_position

   subroutine kernel_pack_amps(no, nv, n2, nstore, a1, a2, v)
      !! v = (a1, the packed half of (a2(i,j,a,b) + a2(j,i,b,a))/2)
      integer, intent(in) :: no, nv
      integer(int64), intent(in) :: nstore, n2
      real(dp), intent(in) :: a1(no*nv), a2(n2)
      real(dp), intent(out) :: v(nstore)
      integer :: t
      integer(int64) :: s, k, r

      do concurrent(t=1:no*nv)
         v(t) = a1(t)
      end do
      do concurrent(s=1:n2) local(k, r)
         call pair_indices(TRC_DC_INDEX(s), no, nv, k, r)
         if (k > 0) v(no*nv + k) = 0.5_dp*(a2(s) + a2(r))
      end do
   end subroutine kernel_pack_amps

   subroutine kernel_extrapolate_unpack(no, nv, n2, nstore, nuse, vec, coef, t2)
      !! t2(i,j,a,b) = t2(j,i,b,a) = sum_m coef(m) vec(o v + k, m), m = 1 .. nuse, k the packed position of the pair
      integer, intent(in) :: no, nv, nuse
      integer(int64), intent(in) :: nstore, n2
      real(dp), intent(in) :: vec(nstore, nuse), coef(nuse)
      real(dp), intent(inout) :: t2(n2)
      integer(int64) :: s, k, r
      real(dp) :: x

      do concurrent(s=1:n2) local(k, r, x)
         call pair_indices(TRC_DC_INDEX(s), no, nv, k, r)
         if (k > 0) then
            x = combine_item(no*nv + k, nstore, nuse, vec, coef)
            t2(s) = x
            t2(r) = x
         end if
      end do
   end subroutine kernel_extrapolate_unpack

   subroutine kernel_chunk_max_diff(n1, n2, npart, old1, old2, new1, new2, part)
      !! part(p) = max |new - old| over every npart-th element of the full concatenated vector, from the p-th
      integer, intent(in) :: n1, npart
      integer(int64), intent(in) :: n2
      real(dp), intent(in) :: old1(n1), old2(n2), new1(n1), new2(n2)
      real(dp), intent(out) :: part(npart)
      integer :: p

      do concurrent(p=1:npart)
         part(p) = chunk_max_diff_item(TRC_DC_INDEX(p), n1, n2, npart, old1, old2, new1, new2)
      end do
   end subroutine kernel_chunk_max_diff

   subroutine kernel_chunk_max(n, npart, e, part)
      !! part(p) = max |e| over every npart-th element, from the p-th
      integer, intent(in) :: n, npart
      real(dp), intent(in) :: e(n)
      real(dp), intent(out) :: part(npart)
      integer :: p

      do concurrent(p=1:npart)
         part(p) = chunk_max_item(TRC_DC_INDEX(p), n, npart, e)
      end do
   end subroutine kernel_chunk_max

   pure function step_item(t, n1, n2, old1, old2, new1, new2) result(v)
      !! A call in a `do concurrent` body passes the loop index through the TRC_DC_INDEX macro:
      !! see inc/trc_dc_index.inc (an ifx miscompilation of the plain variable).
      !! new - old at position t of the concatenated vector
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: n1, n2
      real(dp), intent(in) :: old1(n1), old2(n2), new1(n1), new2(n2)
      real(dp) :: v

      if (t <= n1) then
         v = new1(t) - old1(t)
      else
         v = new2(t - n1) - old2(t - n1)
      end if
   end function step_item

   pure function join_item(t, n1, n2, a1, a2) result(v)
      !! element t of the concatenation (a1, a2)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: n1, n2
      real(dp), intent(in) :: a1(n1), a2(n2)
      real(dp) :: v

      if (t <= n1) then
         v = a1(t)
      else
         v = a2(t - n1)
      end if
   end function join_item

   pure function chunk_max_item(p, n, npart, e) result(v)
      !! max |e| over elements p, p + npart, p + 2 npart, ... <= n: neighbouring partials read neighbouring elements
      !$acc routine seq
      integer, intent(in) :: p
      integer, intent(in) :: n, npart
      real(dp), intent(in) :: e(n)
      real(dp) :: v
      integer(int64) :: k

      v = 0.0_dp
      do k = p, n, npart
         v = max(v, abs(e(k)))
      end do
   end function chunk_max_item

   pure subroutine pair_indices(s, no, nv, k, r)
      !! For position s of t2(i,j,a,b) with p = (i,a), q = (j,b): k, the position of (p,q) in the packed lower half
      !! (column-major, p >= q), 0 for p < q; r, the position of the partner t2(j,i,b,a). One 64-bit division:
      !! the rest of the decoding fits default integers (o^2 and v^2 do).
      !$acc routine seq
      integer(int64), intent(in) :: s
      integer, intent(in) :: no, nv
      integer(int64), intent(out) :: k, r
      integer(int64) :: ab, p, q, nov
      integer :: ij, i, j, a, b

      ab = (s - 1)/(no*no)
      ij = int(s - 1 - ab*no*no)
      i = mod(ij, no)
      j = ij/no
      a = mod(int(ab), nv)
      b = int(ab)/nv
      nov = int(no, int64)*nv
      p = i + 1 + int(no, int64)*a
      q = j + 1 + int(no, int64)*b
      k = 0
      if (p >= q) k = p + (q - 1)*(2*nov - q)/2
      r = 1 + j + no*i + int(no*no, int64)*(b + int(nv, int64)*a)
   end subroutine pair_indices

   pure function packed_step_item(s, r, n2, old2, new2) result(v)
      !! (e(s) + e(r))/2 for e = new2 - old2 and r the pair partner of s, times sqrt(2) off the diagonal (r /= s)
      !$acc routine seq
      integer(int64), intent(in) :: s, r
      integer(int64), intent(in) :: n2
      real(dp), intent(in) :: old2(n2), new2(n2)
      real(dp) :: v

      v = 0.5_dp*((new2(s) - old2(s)) + (new2(r) - old2(r)))
      if (r /= s) v = SQRT2*v
   end function packed_step_item

   pure function combine_item(row, nstore, nuse, vec, coef) result(v)
      !! sum_m coef(m) vec(row, m), m = 1 .. nuse in ascending order
      !$acc routine seq
      integer(int64), intent(in) :: row, nstore
      integer, intent(in) :: nuse
      real(dp), intent(in) :: vec(nstore, nuse), coef(nuse)
      real(dp) :: v
      integer :: m

      v = 0.0_dp
      do m = 1, nuse
         v = v + coef(m)*vec(row, m)
      end do
   end function combine_item

   pure function chunk_max_diff_item(p, n1, n2, npart, old1, old2, new1, new2) result(v)
      !! max |new - old| over elements p, p + npart, p + 2 npart, ... of the concatenation (t1, t2)
      !$acc routine seq
      integer, intent(in) :: p
      integer, intent(in) :: n1, npart
      integer(int64), intent(in) :: n2
      real(dp), intent(in) :: old1(n1), old2(n2), new1(n1), new2(n2)
      real(dp) :: v
      integer(int64) :: k

      v = 0.0_dp
      do k = p, n1 + n2, npart
         if (k <= n1) then
            v = max(v, abs(new1(k) - old1(k)))
         else
            v = max(v, abs(new2(k - n1) - old2(k - n1)))
         end if
      end do
   end function chunk_max_diff_item

end module trc_rccsd_diis
