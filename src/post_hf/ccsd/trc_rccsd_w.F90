!
! The two-particle intermediates Woooo, Wvoov and Wvovo of a closed-shell
! RI-CCSD(T) calculation.
!
! Hirata, Podeszwa, Tobita and Bartlett, JCP 120, 2581 (2004), as
! pyscf/cc/rintermediates.py's cc_Woooo, cc_Wvoov and cc_Wvovo write them,
! ported from the same author's mqc_czt_rcc.f90 (cc_woooo, cc_wvoov, cc_wvovo,
! accumulate_wvoov, accumulate_wvovo). Wvvvv, the ladder and the amplitude
! update are not here. Chemists' notation, spatial orbitals, REAL orbitals
! (so (ia|jb) = (jb|ia) and (ij|ka) = (ka|ij)); the integral blocks and the
! amplitudes are those of trc_rccsd_ints and trc_rccsd_inter.
!
! LAYOUT, as in mqc (first index fastest), which is PySCF's index order for
! each of them, so no permutation is needed to compare:
!
!     Woooo(k,l,i,j)   Wklij
!     Wvoov(a,k,i,c)   Wakic
!     Wvovo(a,k,c,i)   Wakci
!
! THE TERMS (ovoo(l,c,k,i) = (lc|ki) = ooov(k,i,l,c); ovvo(k,c,a,i) = (kc|ai)
! = ovov(k,c,i,a); every integral below is written in the index order of the
! array that holds it here).
!
!   Woooo(k,l,i,j) = (ki|lj)                              oooo(k,i,l,j)
!     + sum_c ooov(k,i,l,c) t1(j,c)        einsum 'lcki,jc->klij'   (ovoo)
!     + sum_c ooov(l,j,k,c) t1(i,c)        einsum 'kclj,ic->klij'
!     + sum_cd ovov(k,c,l,d) tau(i,j,c,d)  einsum 'kcld,ijcd->klij' + 'kcld,ic,jd->klij'
!
!   Wvoov(a,k,i,c) =
!     + ovov(k,c,i,a)                                      eris.ovvo.transpose(2,0,3,1)
!     + sum_d ovvv(k,c,a,d) t1(i,d)                        'kcad,id->akic'
!     - sum_l ooov(l,i,k,c) t1(l,a)                        'kcli,la->akic'
!     - 1/2 sum_ld ovov(l,d,k,c) t2(i,l,d,a)               'ldkc,ilda->akic'
!     - 1/2 sum_ld ovov(l,c,k,d) t2(i,l,a,d)               'lckd,ilad->akic'
!     -     sum_ld ovov(l,d,k,c) t1(i,d) t1(l,a)           'ldkc,id,la->akic'
!     +     sum_ld ovov(l,d,k,c) t2(i,l,a,d)               'ldkc,ilad->akic'
!
!   Wvovo(a,k,c,i) =
!     + oovv(k,i,a,c)                                      eris.oovv.transpose(2,0,3,1)
!     + sum_d ovvv(k,d,a,c) t1(i,d)                        'kdac,id->akci'
!     - sum_l ooov(k,i,l,c) t1(l,a)                        'lcki,la->akci'
!     - 1/2 sum_ld ovov(l,c,k,d) t2(i,l,d,a)               'lckd,ilda->akci'
!     -     sum_ld ovov(l,c,k,d) t1(i,d) t1(l,a)           'lckd,id,la->akci'
!
! HOW EACH BECOMES GEMMS. The terms with the contracted index inside two
! compound pairs are the O(N^6) ones. The (ia|bc) t1 (o^2 v^2 naux) and ooov t1
! (o^3 v^2) terms are GEMMs too, into the scratch `r` (below), and the base kernel
! only permutes. A thread per element of W summing d itself read (ia|bc) with a stride
! of o v doubles between neighbouring threads (a different cache sector per
! lane), about 44 GB of traffic for each of Wvoov and Wvovo at o = 25, v = 130,
! against the 0.9 GB of reading (ia|bc) once for each. Measured on adenine
! cc-pVDZ (o = 25, v = 130, 15 iterations, one V100): the W step took 2.148 s
! that way and takes 0.811 s as GEMMs, with the same energy (-1.469113199066
! Eh); the ring GEMMs of the same shape run at 5.6 TFLOP/s and W now at 4.2
! (its count grew 3 % with the new GEMMs, so compare the times). Now the base
! kernels read contiguously, their index running over the FIRST index of what
! they read, and scatter the writes (each W element is written once).
!
! No (ia|bc) block exists (trc_rccsd_ints): its t1 terms are contracted from the
! factors, (kc|ad) = sum_P b_ov(kc,P) b_vv(ad,P), t1 first.
!
!   Wvoov   T(k,c,a,i) = sum_d (kc|ad) t1(i,d) - sum_l ooov(l,i,k,c) t1(l,a):
!             N1a(a,i;P) = sum_d b_vv(a,d;P) t1(i,d), a batch over P of GEMMs
!             "N","T" M = v, N = o, K = v (in `f1`), then ONE GEMM "N","T"
!             M = o v, N = v o, K = naux, b_ov against N1a (beta = 0),
!             then over i, a batch of o GEMMs "T","N" (the (l; k c) block
!             ooov(:,i,:,:) has column stride o^2, A item i starts at ooov(1,i,1,1),
!             stride o) M = o v, N = v, K = o into T(:,:,:,i), alpha = -1, beta = 1.
!             T lives in `r`; W(a,k,i,c) = ovov(k,c,i,a) + T(k,c,a,i) is the base
!             kernel (threads over (k,c,i,a), k fastest); T is dead after that
!             kernel, and the first big GEMM (beta = 0) replaces `r`.
!   Wvovo   T(k,i,a,c) = sum_d (kd|ac) t1(i,d) - sum_l ooov(k,i,l,c) t1(l,a):
!             O1(k,i;P) = sum_d b_ov(k,d;P) t1(i,d), a batch over P of GEMMs "N","T"
!             M = o, N = o, K = v (in `f1`), then ONE GEMM "N","T" M = o^2, N = v^2,
!             K = naux, O1 against b_vv (beta = 0); it replaces a batch of v^2 small
!             GEMMs over the (k; d) blocks of the dense (ia|bc). Then over
!             c, a batch of v GEMMs "N","N"
!             M = o^2, N = v, K = o on ooov(:,:,:,c) (stride o^3), alpha = -1,
!             beta = 1, into T(:,:,:,c). W(a,k,c,i) = oovv(k,i,a,c) + T(k,i,a,c).
!   The accumulate kernels read R(k,c,i,a) in storage order and scatter into W.
!
!   Woooo   the tau term is one GEMM, M = o^2, N = o^2, K = v^2 (o^4 v^2):
!             W(kl;ij) += akl(kl;cd) . tau(ij;cd)^T         akl(k,l,c,d) = ovov(k,c,l,d)
!           tau is already (ij;cd) in memory. The copy and the two t1 terms
!           (o^4 v) are the base kernel that runs first.
!   Wvoov   the four amplitude terms group by the integral ordering they carry
!           (mqc's grouping) into two products over the compound (l,d), both
!           accumulated in R((k,c),(i,a)) (M = N = K = o v, o^3 v^3):
!             R  = a1(kc;ld) . b1(ld;ia) + a2(kc;ld) . b2(ld;ia)
!             a1(k,c,l,d) = ovov(l,d,k,c)   (the stored block as a (ld;kc) matrix, so a1 is
!                                                            its transpose: the GEMM reads it with "T")
!             a2(k,c,l,d) = ovov(l,c,k,d)                   (a pack, built once)
!             b1(l,d,i,a) = -1/2 t2(i,l,d,a) - t1(i,d) t1(l,a) + t2(i,l,a,d)
!             b2(l,d,i,a) = -1/2 t2(i,l,a,d)
!           then Wvoov(a,k,i,c) += R(k,c,i,a). The base kernel (ovov, (ia|bc) t1, ooov t1)
!           runs first.
!   Wvovo   one product, a2(kc;ld) . b3(ld;ia) with b3 = -1/2 t2(i,l,d,a) - t1(i,d) t1(l,a)
!           (packed into the b1 buffer), then Wvovo(a,k,c,i) += R(k,c,i,a).
!
! DEVIATIONS FROM mqc, none of which changes a number beyond rounding:
!   - a1 is `ints%ovov` itself read with "T", not mqc's pack ovov(l,d,k,c) (no copy of
!     o^2 v^2 doubles; the stored block is symmetric only to rounding, which "T" respects);
!   - the packs akl and a2 are rebuilt from `ints%ovov` on every call, into a per-call
!     buffer that is dead at that point (b2 for akl, b1 then b2 for a2; SCRATCH below),
!     instead of being kept as two more o^2 v^2 arrays for the life of the integrals;
!   - the two Wvoov products are chained in one R (second GEMM with beta = 1) and
!     accumulated into W once, so W = base + (R1 + R2) where mqc has (base + R1) + R2;
!   - Woooo takes tau from `inter` (built by `rccsd_inter_build_tau`), as mqc takes
!     its `tau` argument.
!
! RESIDENCY. Every array of the types here exists on the host AND on the device
! (`enter data` in `init`, `exit data` in `release`, on the same `x%name`
! expression). The device copy is the one the kernels write; `pull` brings W
! back to the host, `push` sends the host copy up. Each component is mapped on
! its own and the parent type is never mapped, so a kernel gets an array only as
! an explicit-shape dummy of a `kernel_*` routine and never names `x%name` in a
! `do concurrent` body (an illegal address under mem:separate that the host
! build hides). The scratch's host copies of b1, b2, r are never read.
!
! SCRATCH, allocated once by `trc_rccsd_wscratch_t%init` (o = active occupied,
! v = virtual, 8 bytes each, host and device; no = 25, nv = 130 in the last column):
!
!     b1       o^2 v^2   b1 (Wvoov), then a2 for Wvoov's second GEMM, then b3 (Wvovo): per call
!     b2       o^2 v^2   akl (Woooo), then b2 (Wvoov), then a2 for Wvovo's GEMM: per call
!     r        o^2 v^2   T (the (ia|bc) t1 and ooov t1 terms) until the base kernel has read it,
!                        then the GEMM result R(kc;ia): per call
!     f1  max(o,v) o naux  N1a (Wvoov), then O1 (Wvovo): per call
!
! (`rccsd_w_wring`, what an iteration runs, uses them differently: b1 the same b1, b2 the pack L(k,c,l,d) =
! 2 (ld|kc) - (lc|kd), r the stage of Wvovo, then of Wvoov, then the one GEMM result; its `w%wvoov` holds
! D(a,i,k,c) = 2 Wvoov(a,k,i,c) - Wvovo(a,k,c,i), not Wvoov: see the routine.)
!
! and `trc_rccsd_w_t` holds Woooo (o^4), Wvoov, Wvovo (o^2 v^2 each). In all
! 5 o^2 v^2 + o^4 + max(o,v) o naux doubles: 425.6 MB + 16.4 MB (naux 630) a side
! at no = 25, nv = 130.
!
! akl(k,l,c,d) = ovov(k,c,l,d) and a2(k,c,l,d) = ovov(l,c,k,d) are packed where they are
! used, from `ints%ovov`, into whichever of b1 and b2 is dead then: Woooo runs first,
! with all three buffers free; Wvoov's first GEMM is the last reader of b1; Wvovo never
! reads b2. Keeping them for the life of the integrals cost two more o^2 v^2 (9.3 GB at
! o = 24, v = 1002), which is what a 96 GB device lacked at (H2O)6 aug-cc-pVQZ; the two
! extra pack kernels are one pass over o^2 v^2 each per call. cuBLAS runs on the OpenACC
! synchronous queue (trc_linalg), so a pack after a GEMM that read the same buffer waits
! for it. A block above
! 2^31-1 elements is refused by either `init` (the scratch's in `ws%status`, W's in
! `w%status`), not wrapped.
!
! STALE PACKS. `init` of the scratch records `ints%stamp`. After `ints%build` is called again (new geometry or
! orbitals, even with the same no and nv) every routine here refuses with a
! message and writes nothing: re-`init` the scratch after `ints%build`.
!
! Failures are reported in `ws%status` (a routine whose arguments differ in
! (no, nv), or are not built, sets it and returns without writing anything);
! none stops. No MPI call: over several ranks the first rank alone builds W (trc_rccsd_driver, RANKS).
#include "inc/trc_dc_index.inc"

module trc_rccsd_w
   use pic_types, only: dp, int32, int64
   use trc_rccsd_ints, only: trc_rccsd_ints_t, rccsd_ints_cols, rccsd_ints_ooov_cols
   use trc_rccsd_steps, only: rccsd_steps_gemm_flops
   use trc_rccsd_layout, only: trc_rccsd_dslab_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use pic_strings, only: to_string
   implicit none
   private

   character(len=*), parameter :: STALE_MSG = "trc_rccsd_w: the integrals were rebuilt after the scratch was "// &
                                              "initialised; re-init the scratch after ints%build"

   public :: trc_rccsd_w_t, trc_rccsd_wscratch_t
   public :: rccsd_w_woooo, rccsd_w_wvoov, rccsd_w_wvovo, rccsd_w_wring, rccsd_w_build, rccsd_w_build_d, rccsd_w_flops
   public :: rccsd_w_woooo_part, rccsd_w_woooo_part_flops, rccsd_w_woooo_base, rccsd_w_woooo_ooov_part
   public :: trc_rccsd_wrows_work_t, rccsd_w_wring_rows, rccsd_w_wring_rows_sizes, rccsd_w_wring_rows_flops
   public :: rccsd_w_slab_scratch_sizes

   type :: trc_rccsd_w_t
      !! Woooo, Wvoov and Wvovo on host and device, valid after the matching routine. `wvoov` holds one of TWO tensors of
      !! the same shape, by the routine that last wrote it: Wvoov(a,k,i,c) after `rccsd_w_wvoov` / `rccsd_w_build` (the
      !! reference routines), D(a,i,k,c) = 2 Wvoov(a,k,i,c) - Wvovo(a,k,c,i) after `rccsd_w_wring` / `rccsd_w_build_d`
      !! (what `step` and the slab rings run). No size check tells them apart: a reader must know which routine ran.
      type(error_t) :: status  !! set by `init`: a refusal leaves its message here and the type empty
      integer :: no = 0
      integer :: nv = 0
      real(dp), allocatable :: woooo(:, :, :, :)  !! Woooo(k,l,i,j)
      real(dp), allocatable :: wvoov(:, :, :, :)  !! Wvoov(a,k,i,c), or D(a,i,k,c) on the `rccsd_w_wring` path (above)
      real(dp), allocatable :: wvovo(:, :, :, :)  !! Wvovo(a,k,c,i)
   contains
      procedure :: init => w_init
      procedure :: release => w_release
      procedure :: push => w_push
      procedure :: pull => w_pull
   end type trc_rccsd_w_t

   type :: trc_rccsd_wscratch_t
      !! The work arrays of the routines below, sizes in the module header
      type(error_t) :: status  !! set by `init` and by every routine that refuses its arguments
      integer :: no = 0
      integer :: nv = 0
      integer :: stamp = 0  !! `ints%stamp` of the integrals `init` was given
      real(dp), allocatable :: b1(:)   !! o^2 v^2, b1(l,d,i,a) of Wvoov, then a2 of Wvoov, then b3 of Wvovo
      real(dp), allocatable :: b2(:)   !! o^2 v^2, akl of Woooo, then b2(l,d,i,a), then a2 of Wvovo
      real(dp), allocatable :: r(:)    !! o^2 v^2: the staged t1 terms T, then R(k,c,i,a)
      real(dp), allocatable :: f1(:)   !! max(o, v) o naux: N1a(a,i;P) (Wvoov), then O1(k,i;P) (Wvovo)
   contains
      procedure :: init => wscratch_init
      procedure :: release => wscratch_release
   end type trc_rccsd_wscratch_t

   type :: trc_rccsd_wrows_work_t
      !! The work arrays of `rccsd_w_wring_rows`, lent by the caller (`move_alloc`, so the device mapping goes with them), none
      !! larger than a slab o^2 v na (na = the owner's columns). Required sizes: `rccsd_w_wring_rows_sizes`
      type(error_t) :: status  !! set by `rccsd_w_wring_rows`: a refusal leaves its message here and writes nothing
      real(dp), allocatable :: f1(:)  !! max(o, na) o naux: O1(k,i;P), then N1a(a,i;P) for the rows a of the slab
      real(dp), allocatable :: r(:)   !! o^2 v na: the staged t1 terms, then the amplitude GEMM result R(k,c,i,a)
      real(dp), allocatable :: p1(:)  !! o v o na: the pack L (or a2) of one batch of the inner virtual d
      real(dp), allocatable :: p2(:)  !! o na o na: the matching rows of b1 (or b3), columns (i, a) of the slab
   end type trc_rccsd_wrows_work_t

contains

   subroutine w_init(this, no, nv, woooo_only)
      !! ---------------------------------------------------------------------
      !! the types
      !! ---------------------------------------------------------------------
      !! Zeroed W on host and device. A block above 2^31-1 elements (o^4 or o^2 v^2) is refused in `status`. With
      !! `woooo_only` Wvoov and Wvovo are not allocated (2 o^2 v^2 doubles that the first rank of the slab form of
      !! trc_rccsd_update never forms: every rank builds the rows of its own virtuals); `init` again without it gives
      !! the whole type.
      class(trc_rccsd_w_t), intent(inout) :: this
      integer, intent(in) :: no, nv
      logical, intent(in), optional :: woooo_only

      logical :: only4

      only4 = .false.
      if (present(woooo_only)) only4 = woooo_only

      call this%release()
      call this%status%clear()
      if (no < 0 .or. nv < 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_w: negative orbital count")
         return
      end if
      ! Woooo alone (the slab route) never indexes an o^2 v^2 array
      if ((.not. only4 .and. elements(no, no, nv, nv) > int(huge(0_int32), int64)) .or. &
          elements(no, no, no, no) > int(huge(0_int32), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_w: a block has more than 2^31-1 elements")
         return
      end if
      if (only4) then
         if (.not. device_memory_fits(this%status, "trc_rccsd_w: Woooo only (o "//to_string(no)//", v "// &
                                      to_string(nv)//")", 8_int64*elements(no, no, no, no))) return
      else
         if (.not. device_memory_fits(this%status, "trc_rccsd_w: Woooo, Wvoov and Wvovo (o "//to_string(no)//", v "// &
                                      to_string(nv)//")", &
                                      8_int64*(elements(no, no, no, no) + 2_int64*elements(no, no, nv, nv)))) return
      end if
      this%no = no
      this%nv = nv
      allocate (this%woooo(no, no, no, no))
      this%woooo = 0.0_dp
      !$acc enter data copyin(this%woooo)
      if (only4) return
      allocate (this%wvoov(nv, no, no, nv), this%wvovo(nv, no, nv, no))
      this%wvoov = 0.0_dp
      this%wvovo = 0.0_dp
      !$acc enter data copyin(this%wvoov, this%wvovo)
   end subroutine w_init

   subroutine w_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_w_t), intent(inout) :: this

      if (allocated(this%woooo)) then
         !$acc exit data delete(this%woooo)
         deallocate (this%woooo)
      end if
      if (allocated(this%wvoov)) then
         !$acc exit data delete(this%wvoov)
         deallocate (this%wvoov)
      end if
      if (allocated(this%wvovo)) then
         !$acc exit data delete(this%wvovo)
         deallocate (this%wvovo)
      end if
      this%no = 0
      this%nv = 0
   end subroutine w_release

   subroutine w_push(this)
      !! Host copy to device
      class(trc_rccsd_w_t), intent(inout) :: this

      if (.not. allocated(this%woooo)) return
      !$acc update device(this%woooo)
      if (allocated(this%wvoov)) then
         !$acc update device(this%wvoov, this%wvovo)
      end if
   end subroutine w_push

   subroutine w_pull(this)
      !! Device copy to host
      class(trc_rccsd_w_t), intent(inout) :: this

      if (.not. allocated(this%woooo)) return
      !$acc update self(this%woooo)
      if (allocated(this%wvoov)) then
         !$acc update self(this%wvoov, this%wvovo)
      end if
   end subroutine w_pull

   subroutine wscratch_init(this, ints)
      !! Allocates the work arrays for these integrals. Refusals go to `status`.
      class(trc_rccsd_wscratch_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints

      integer :: no, nv

      call this%release()
      call this%status%clear()
      if (.not. allocated(ints%ovov) .or. .not. allocated(ints%b_ov) .or. .not. ints%has_vv()) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_w: the integral blocks are not built")
         return
      end if
      no = ints%no
      nv = ints%nv
      if (elements(no, no, nv, nv) > int(huge(0_int32), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_w: a block has more than 2^31-1 elements")
         return
      end if
      ! 3 o^2 v^2 and f1: the arrays `enter data create` maps below, which is where a device that is too small aborts
      if (.not. device_memory_fits(this%status, "trc_rccsd_w: the W scratch (o "//to_string(no)//", v "//to_string(nv)// &
                                   ", naux "//to_string(ints%naux)//")", &
                                   8_int64*(3_int64*elements(no, no, nv, nv) + int(max(no, nv), int64)*no*ints%naux))) return
      this%no = no
      this%nv = nv
      this%stamp = ints%stamp
      allocate (this%b1(no*no*nv*nv), this%b2(no*no*nv*nv))
      allocate (this%r(no*no*nv*nv))
      allocate (this%f1(int(max(no, nv), int64)*no*ints%naux))
      !$acc enter data create(this%b1, this%b2, this%r, this%f1)
   end subroutine wscratch_init

   subroutine wscratch_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_wscratch_t), intent(inout) :: this

      if (allocated(this%b1)) then
         !$acc exit data delete(this%b1)
         deallocate (this%b1)
      end if
      if (allocated(this%b2)) then
         !$acc exit data delete(this%b2)
         deallocate (this%b2)
      end if
      if (allocated(this%r)) then
         !$acc exit data delete(this%r)
         deallocate (this%r)
      end if
      if (allocated(this%f1)) then
         !$acc exit data delete(this%f1)
         deallocate (this%f1)
      end if
      this%no = 0
      this%nv = 0
      this%stamp = 0
   end subroutine wscratch_release

   pure function elements(n1, n2, n3, n4) result(n)
      !! ---------------------------------------------------------------------
      !! size checks. A refusal sets ws%status and the caller returns before it
      !! writes anything.
      !! ---------------------------------------------------------------------
      !! n1 n2 n3 n4 as a 64-bit count
      integer, intent(in) :: n1, n2, n3, n4
      integer(int64) :: n

      n = int(n1, int64)*n2*n3*n4
   end function elements

   function ready(ints, amps, w, ws) result(ok)
      !! True when the integrals, amplitudes, W and the scratch are built, agree on (no, nv) and hold
      !! arrays of those sizes; else `ws%status` says which not
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_w_t), intent(in) :: w
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      logical :: ok

      integer :: no, nv

      ok = .false.
      if (.not. allocated(ints%oooo) .or. .not. allocated(ints%ooov) .or. .not. allocated(ints%oovv) .or. &
          .not. allocated(ints%ovov) .or. .not. allocated(ints%b_ov) .or. .not. ints%has_vv()) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: the integral blocks are not built")
         return
      end if
      if (.not. allocated(ws%b1) .or. .not. allocated(ws%b2) .or. .not. allocated(ws%r) .or. &
          .not. allocated(ws%f1)) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: the scratch is not initialised")
         return
      end if
      if (.not. allocated(amps%t1) .or. .not. allocated(amps%t2)) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: the amplitudes are not initialised")
         return
      end if
      if (.not. allocated(w%woooo) .or. .not. allocated(w%wvoov) .or. .not. allocated(w%wvovo)) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: the W arrays are not initialised")
         return
      end if
      no = ints%no
      nv = ints%nv
      if (amps%no /= no .or. amps%nv /= nv .or. w%no /= no .or. w%nv /= nv .or. ws%no /= no .or. ws%nv /= nv) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: (no, nv) differ between integrals, amplitudes, "// &
                            "W and scratch")
         return
      end if
      if (size(ints%oooo, kind=int64) /= elements(no, no, no, no) .or. &
          size(ints%ooov, kind=int64) /= elements(no, no, no, nv) .or. &
          size(ints%oovv, kind=int64) /= elements(no, no, nv, nv) .or. &
          size(ints%ovov, kind=int64) /= elements(no, no, nv, nv) .or. &
          size(ints%b_ov, kind=int64) /= elements(no, nv, ints%naux, 1) .or. &
          ints%vv_elements() /= elements(nv, nv, ints%naux, 1)) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: an integral block does not have the size (no, nv) says")
         return
      end if
      if (size(amps%t1, kind=int64) /= elements(no, nv, 1, 1) .or. size(amps%t2, kind=int64) /= elements(no, no, nv, nv) .or. &
          size(w%woooo, kind=int64) /= elements(no, no, no, no) .or. size(w%wvoov, kind=int64) /= elements(no, no, nv, nv) .or. &
          size(w%wvovo, kind=int64) /= elements(no, no, nv, nv)) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: an amplitude or W array does not have the size (no, nv) says")
         return
      end if
      if (size(ws%b1, kind=int64) /= elements(no, no, nv, nv) .or. size(ws%b2, kind=int64) /= elements(no, no, nv, nv) .or. &
          size(ws%r, kind=int64) /= elements(no, no, nv, nv) .or. &
          size(ws%f1, kind=int64) /= elements(max(no, nv), no, ints%naux, 1)) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: a scratch array does not have the size (no, nv) says")
         return
      end if
      if (ws%stamp /= ints%stamp) then
         call ws%status%set(ERROR_VALIDATION, STALE_MSG)
         return
      end if
      ok = .true.
   end function ready

   function ready_tau(ints, inter, ws) result(ok)
      !! True when `inter` holds a tau of the integrals' (no, nv); else `ws%status` says so
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      logical :: ok

      ok = .false.
      if (.not. allocated(inter%tau)) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: the intermediates (tau) are not initialised")
         return
      end if
      if (inter%own) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: tau is the rank's own slab; this path reads the whole tau")
         return
      end if
      if (inter%no /= ints%no .or. inter%nv /= ints%nv .or. &
          size(inter%tau, kind=int64) /= elements(ints%no, ints%no, ints%nv, ints%nv)) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: tau does not have the size (no, nv) says")
         return
      end if
      ok = .true.
   end function ready_tau

   subroutine rccsd_w_woooo(ints, amps, inter, w, ws, la, slab)
      !! ---------------------------------------------------------------------
      !! the intermediates
      !! ---------------------------------------------------------------------
      !! Woooo(k,l,i,j) = (ki|lj) + sum_c ooov(k,i,l,c) t1(j,c) + sum_c ooov(l,j,k,c) t1(i,c)
      !!                  + sum_cd ovov(k,c,l,d) tau(i,j,c,d)
      !!
      !! pyscf cc_Woooo: einsum('lcki,jc->klij', ovoo, t1) + einsum('kclj,ic->klij', ovoo, t1)
      !! + einsum('kcld,ijcd->klij', ovov, t2) + einsum('kcld,ic,jd->klij', ovov, t1, t1)
      !! + oooo.transpose(0,2,1,3); the last two ovov terms are the tau term. Needs
      !! `rccsd_inter_build_tau` at the current amplitudes. One base kernel, then one GEMM
      !! with K = nv nv (module header). With `slab` the tau term runs over those virtuals d alone, K = nv ncol: this rank's
      !! PARTIAL, added onto the base (`rccsd_w_woooo_part`); the ranks' sums of it are the whole Woooo.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_w_t), intent(inout) :: w
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_dslab_t), intent(in), optional :: slab

      integer :: no, nv

      call ws%status%clear()
      if (.not. ready(ints, amps, w, ws)) return
      if (.not. ready_tau(ints, inter, ws)) return
      no = ints%no
      nv = ints%nv
      call kernel_woooo_base(no, nv, ints%oooo, ints%ooov, amps%t1, w%woooo)
      ! akl into b2: Woooo runs before Wvoov and Wvovo, so no buffer of the scratch is live yet
      call rccsd_w_woooo_part(ints, inter%tau, merge_slab(nv, slab), ws%b2, w%woooo, 1.0_dp, la)
   end subroutine rccsd_w_woooo

   subroutine rccsd_w_woooo_base(ints, amps, w)
      !! The base of Woooo of the amplitudes `amps` into `w%woooo` (`kernel_woooo_base`: the oooo block and the two t1 terms), the
      !! part `rccsd_w_woooo` writes before its tau term, for a caller that has no W scratch (the first rank of the slab form of
      !! trc_rccsd_update) and adds the tau term itself with `rccsd_w_woooo_part` on its own pack. Only Woooo is needed in `w`.
      !! A refusal is in `w%status` and nothing is written.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_w_t), intent(inout) :: w

      call w%status%clear()
      if (.not. allocated(ints%oooo) .or. .not. allocated(ints%ooov)) then
         call w%status%set(ERROR_VALIDATION, "trc_rccsd_w: the integral blocks are not built")
         return
      end if
      if (.not. allocated(amps%t1) .or. .not. allocated(w%woooo)) then
         call w%status%set(ERROR_VALIDATION, "trc_rccsd_w: the amplitudes or Woooo are not initialised")
         return
      end if
      if (amps%no /= ints%no .or. amps%nv /= ints%nv .or. w%no /= ints%no .or. w%nv /= ints%nv .or. &
          size(w%woooo, kind=int64) /= elements(ints%no, ints%no, ints%no, ints%no) .or. &
          size(amps%t1, kind=int64) /= elements(ints%no, ints%nv, 1, 1) .or. &
          size(ints%oooo, kind=int64) /= elements(ints%no, ints%no, ints%no, ints%no) .or. &
          size(ints%ooov, kind=int64) /= elements(ints%no, ints%no, ints%no, ints%nv)) then
         call w%status%set(ERROR_VALIDATION, "trc_rccsd_w: (no, nv) differ between integrals, amplitudes and W")
         return
      end if
      call kernel_woooo_base(ints%no, ints%nv, ints%oooo, ints%ooov, amps%t1, w%woooo)
   end subroutine rccsd_w_woooo_base

   pure function merge_slab(nv, slab) result(s)
      !! `slab`, or every virtual when it is absent
      integer, intent(in) :: nv
      type(trc_rccsd_dslab_t), intent(in), optional :: slab
      type(trc_rccsd_dslab_t) :: s

      s%first1 = 1
      s%count1 = nv
      s%first2 = nv + 1
      s%count2 = 0
      s%ncol = nv
      if (present(slab)) s = slab
   end function merge_slab

   subroutine rccsd_w_woooo_part(ints, tau, slab, pack, buffer, beta, la, own_tau)
      !! buffer = beta buffer + sum_cd akl(k,l,c,d) tau(i,j,c,d) over the virtuals d of `slab` alone (the tau term of Woooo,
      !! module header). `pack` is the scratch the akl columns are packed to (o^2 v ncol doubles at least, any buffer; mapped),
      !! `buffer` the o^4 array Woooo(k,l,i,j) the partial goes into. A follower's call (no W): beta 0 and its own buffer; the
      !! first rank's beta 1 on its base. One GEMM per run of consecutive virtuals of the slab (a whole slab is one): K = nv
      !! count, on the akl columns of the slab and the tau columns d of the run (K is (c,d), d the slow index of both). No
      !! status: the sizes are the caller's (`update`'s agreed checks).
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, *)
      type(trc_rccsd_dslab_t), intent(in) :: slab
      real(dp), intent(inout) :: pack(*)
      real(dp), intent(inout) :: buffer(*)
      real(dp), intent(in) :: beta
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in), optional :: own_tau
      !! `tau` holds only the columns of `slab`, in its order (the slab form of the update): the run k starts at column col0(k) + 1

      integer :: nrun, k, no, nv, no2, f1, c1, f2, nvc
      integer :: vfirst(2), vcount(2), col0(2)
      logical :: own

      no = ints%no
      nv = ints%nv
      no2 = no*no
      own = .false.
      if (present(own_tau)) own = own_tau
      call slab%merged(nrun, vfirst, vcount, col0)
      if (nrun == 0) then
         if (beta == 0.0_dp) call kernel_zero(no2*no2, buffer)
         return
      end if
      call rccsd_ints_cols(ints, slab, f1, c1, f2, nvc)
      call kernel_pack_akl(no, nv, slab%ncol, f1, c1, f2, nvc, ints%ovov, pack)
      do k = 1, nrun
         call la%gemm("N", "T", no2, no2, nv*vcount(k), 1.0_dp, pack(1 + no2*nv*col0(k)), no2, &
                      tau(1, 1, 1, merge(col0(k) + 1, vfirst(k), own)), no2, &
                      merge(beta, 1.0_dp, k == 1), buffer, no2)
      end do
   end subroutine rccsd_w_woooo_part

   subroutine rccsd_w_woooo_ooov_part(ints, amps, slab, with_oooo, woooo, status)
      !! OVERWRITES woooo(k,l,i,j) with this rank's PARTIAL base of Woooo over the columns c of `slab` (the slab route, where
      !! ooov is not read at any other column):
      !!   [oooo(k,i,l,j) if `with_oooo`] + sum_(c in slab) [ooov(k,i,l,c) t1(j,c) + ooov(l,j,k,c) t1(i,c)].
      !! The ranks' sums are `rccsd_w_woooo_base` (oooo is added by one rank only, the first). The tau term follows on the
      !! same buffer (`rccsd_w_woooo_part`, beta 1). 4 o^4 ncol flops by one thread per element; a slab without columns
      !! gives the oooo block or zeros. A refusal is in `status` and nothing is written. `woooo` is the o^4 array, mapped.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: slab
      logical, intent(in) :: with_oooo
      real(dp), intent(inout) :: woooo(*)
      type(error_t), intent(inout) :: status

      integer :: f1, c1, f2, g1, h1, g2, nvc

      call status%clear()
      if (.not. allocated(ints%oooo) .or. .not. allocated(ints%ooov) .or. .not. allocated(amps%t1)) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_w: the integral blocks or the amplitudes are not built")
         return
      end if
      if (amps%no /= ints%no .or. amps%nv /= ints%nv .or. &
          size(amps%t1, kind=int64) /= elements(ints%no, ints%nv, 1, 1) .or. &
          size(ints%oooo, kind=int64) /= elements(ints%no, ints%no, ints%no, ints%no)) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_w: (no, nv) differ between integrals and amplitudes")
         return
      end if
      f1 = slab%first1
      c1 = slab%count1
      f2 = slab%first2
      call rccsd_ints_ooov_cols(ints, slab, g1, h1, g2, nvc)
      call kernel_woooo_ooov_part(ints%no, ints%nv, slab%ncol, f1, c1, f2, g1, h1, g2, nvc, with_oooo, ints%oooo, ints%ooov, &
                                  amps%t1, woooo)
   end subroutine rccsd_w_woooo_ooov_part

   pure function rccsd_w_woooo_part_flops(no, nv, ncol) result(flops)
      !! Flops of the tau term of Woooo over `ncol` virtuals d: (o o, o o, v ncol)
      integer, intent(in) :: no, nv, ncol
      integer(int64) :: flops

      flops = 0_int64
      if (ncol > 0) flops = rccsd_steps_gemm_flops(no*no, no*no, nv*ncol)
   end function rccsd_w_woooo_part_flops

   subroutine rccsd_w_wvoov(ints, amps, w, ws, la)
      !! Wvoov(a,k,i,c): the seven terms of the module header
      !!
      !! pyscf cc_Wvoov. The base kernel writes the first three, two GEMMs into one R the
      !! four amplitude terms, an accumulate kernel adds R. Needs the amplitudes on the device.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_w_t), intent(inout) :: w
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv, nov

      call ws%status%clear()
      if (.not. ready(ints, amps, w, ws)) return
      if (.not. ints%vv_check("trc_rccsd_w", ws%status)) return
      no = ints%no
      nv = ints%nv
      nov = no*nv
      call stage_voov(ints, amps, ws, la)
      call kernel_voov_base(no, nv, ints%ovov, ws%r, w%wvoov)
      call kernel_pack_b1(no, nv, amps%t1, amps%t2, ws%b1)
      call kernel_pack_b2(no, nv, amps%t2, ws%b2)
      call la%gemm("T", "N", nov, nov, nov, 1.0_dp, ints%ovov, nov, ws%b1, nov, 0.0_dp, ws%r, nov)
      ! that GEMM was the last reader of b1: a2 goes there (same queue, so the pack waits for it)
      call kernel_pack_a2(no, nv, ints%ovov, ws%b1)
      call la%gemm("N", "N", nov, nov, nov, 1.0_dp, ws%b1, nov, ws%b2, nov, 1.0_dp, ws%r, nov)
      call kernel_acc_voov(no, nv, ws%r, w%wvoov)
   end subroutine rccsd_w_wvoov

   subroutine rccsd_w_wring(ints, amps, w, ws, la)
      !! What the ring terms read, in two (o v)^3 GEMMs where `rccsd_w_wvoov` + `rccsd_w_wvovo` take three: Wvovo(a,k,c,i) in
      !! `w%wvovo` (as `rccsd_w_wvovo`) and D(a,i,k,c) = 2 Wvoov(a,k,i,c) - Wvovo(a,k,c,i) in `w%wvoov`, the buffer of Wvoov,
      !! which is never formed here. D comes in the (o v, o v) matrix layout (a,i;k,c) the ring GEMM takes without a pack.
      !!
      !! Both W share their base and their (ia|bc) t1, ooov t1 terms, which are one stage per W (not one per product). D is
      !! 2 (base_voov + stage_voov) - (base_vovo + stage_vovo) plus the amplitude terms 2 Wvoov_amp - Wvovo_amp, which are ONE
      !! product L(kc;ld) b1(ld;ia): L(k,c,l,d) = 2 (ld|kc) - (lc|kd) (packed from `ints%ovov` into b2, so a rank whose
      !! `scr%lov` holds only its own columns can call it), b1 the Wvoov pack of `rccsd_w_wvoov`, t2(i,l,a,d) - 1/2 t2(i,l,d,a)
      !! - t1(i,d) t1(l,a). Overwrites ws%b1, ws%b2, ws%r. Needs the amplitudes on the device.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_w_t), intent(inout) :: w
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv, nov

      call ws%status%clear()
      if (.not. ready(ints, amps, w, ws)) return
      if (.not. ints%vv_check("trc_rccsd_w", ws%status)) return
      no = ints%no
      nv = ints%nv
      nov = no*nv
      ! one stage of the vovo terms feeds Wvovo's base and D's -(base_vovo + stage_vovo)
      call stage_vovo(ints, amps, ws, la)
      call kernel_vovo_base(no, nv, ints%oovv, ws%r, w%wvovo)
      call kernel_d_vovo(no, nv, ints%oovv, ws%r, w%wvoov)
      ! + 2 (base_voov + stage_voov)
      call stage_voov(ints, amps, ws, la)
      call kernel_d_voov(no, nv, ints%ovov, ws%r, w%wvoov)
      ! + the amplitude terms of 2 Wvoov - Wvovo, one GEMM
      call kernel_pack_b1(no, nv, amps%t1, amps%t2, ws%b1)
      call kernel_pack_l(no, nv, ints%ovov, ws%b2)
      call la%gemm("N", "N", nov, nov, nov, 1.0_dp, ws%b2, nov, ws%b1, nov, 0.0_dp, ws%r, nov)
      call kernel_d_acc(no, nv, ws%r, w%wvoov)
      call wvovo_amplitude_terms(ints, amps, w, ws, la)
   end subroutine rccsd_w_wring

   subroutine wvovo_amplitude_terms(ints, amps, w, ws, la)
      !! Wvovo(a,k,c,i) += the two amplitude terms (module header), one GEMM, onto the base already in `w%wvovo`
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_w_t), intent(inout) :: w
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv, nov

      no = ints%no
      nv = ints%nv
      nov = no*nv
      call kernel_pack_b3(no, nv, amps%t1, amps%t2, ws%b1)
      ! b2 is not read here: a2 goes there
      call kernel_pack_a2(no, nv, ints%ovov, ws%b2)
      call la%gemm("N", "N", nov, nov, nov, 1.0_dp, ws%b2, nov, ws%b1, nov, 0.0_dp, ws%r, nov)
      call kernel_acc_vovo(no, nv, ws%r, w%wvovo)
   end subroutine wvovo_amplitude_terms

   subroutine rccsd_w_wvovo(ints, amps, w, ws, la)
      !! Wvovo(a,k,c,i): the five terms of the module header
      !!
      !! pyscf cc_Wvovo. The base kernel writes the first three, one GEMM the two amplitude
      !! terms, an accumulate kernel adds R. Overwrites the scratch b1 (with b3). Needs the
      !! amplitudes on the device (the caller pushes after any host edit).
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_w_t), intent(inout) :: w
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv

      call ws%status%clear()
      if (.not. ready(ints, amps, w, ws)) return
      if (.not. ints%vv_check("trc_rccsd_w", ws%status)) return
      no = ints%no
      nv = ints%nv
      call stage_vovo(ints, amps, ws, la)
      call kernel_vovo_base(no, nv, ints%oovv, ws%r, w%wvovo)
      call wvovo_amplitude_terms(ints, amps, w, ws, la)
   end subroutine rccsd_w_wvovo

   subroutine stage_voov(ints, amps, ws, la)
      !! ws%r(k,c,a,i) = sum_d (kc|ad) t1(i,d) - sum_l ooov(l,i,k,c) t1(l,a); shapes in the module header
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, nov, naux

      no = ints%no
      nv = ints%nv
      nov = no*nv
      naux = ints%naux
      ! N1a(a,i;P) = sum_d b_vv(a,d;P) t1(i,d), over P
      shape = trc_gemm_batch(nv, no, nv, naux, lda=nv, ldb=no, ldc=nv, &
                             sa=int(nv, int64)*nv, sb=0_int64, sc=int(nv, int64)*no, transa="N", transb="T")
      call la%gemm_batched(shape, ints%b_vv, amps%t1, ws%f1)
      ! r((k,c),(a,i)) = sum_P b_ov(kc,P) N1a(ai,P)
      call la%gemm("N", "T", nov, nv*no, naux, 1.0_dp, ints%b_ov, nov, ws%f1, nv*no, 0.0_dp, ws%r, nov)
      shape = trc_gemm_batch(nov, nv, no, no, lda=no*no, ldb=no, ldc=nov, &
                             sa=int(no, int64), sb=0_int64, sc=int(nov, int64)*nv, transa="T", transb="N")
      call la%gemm_batched(shape, ints%ooov, amps%t1, ws%r, -1.0_dp, 1.0_dp)
   end subroutine stage_voov

   subroutine stage_vovo(ints, amps, ws, la)
      !! ws%r(k,i,a,c) = sum_d (kd|ac) t1(i,d) - sum_l ooov(k,i,l,c) t1(l,a); shapes in the module header
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, no2, naux

      no = ints%no
      nv = ints%nv
      no2 = no*no
      naux = ints%naux
      ! O1(k,i;P) = sum_d b_ov(k,d;P) t1(i,d), over P
      shape = trc_gemm_batch(no, no, nv, naux, lda=no, ldb=no, ldc=no, &
                             sa=int(no, int64)*nv, sb=0_int64, sc=int(no2, int64), transa="N", transb="T")
      call la%gemm_batched(shape, ints%b_ov, amps%t1, ws%f1)
      ! r((k,i),(a,c)) = sum_P O1(ki,P) b_vv(ac,P)
      call la%gemm("N", "T", no2, nv*nv, naux, 1.0_dp, ws%f1, no2, ints%b_vv, nv*nv, 0.0_dp, ws%r, no2)
      shape = trc_gemm_batch(no2, nv, no, nv, lda=no2, ldb=no, ldc=no2, &
                             sa=int(no2, int64)*no, sb=0_int64, sc=int(no2, int64)*nv, transa="N", transb="N")
      call la%gemm_batched(shape, ints%ooov, amps%t1, ws%r, -1.0_dp, 1.0_dp)
   end subroutine stage_vovo

   pure function rccsd_w_flops(no, nv, naux) result(flops)
      !! Flops of one `rccsd_w_build_d` (what the iteration runs), 2 m n k of each of its GEMMs (the kernels are not counted):
      !!   Woooo  (o o, o o, v v)                        2 o^4 v^2
      !!   D      one (o v, o v, o v)                    2 (o v)^3
      !!          N1a, naux of (v, o, v)                 2 o v^2 naux
      !!          b_ov N1a^T (o v, v o, naux)            2 o^2 v^2 naux
      !!          ooov t1, o of (o v, v, o)              2 o^3 v^2
      !!   Wvovo  one (o v, o v, o v)                    2 (o v)^3
      !!          O1, naux of (o, o, v)                  2 o^2 v naux
      !!          O1 b_vv^T (o^2, v^2, naux)             2 o^2 v^2 naux
      !!          ooov t1, v of (o^2, v, o)              2 o^3 v^2
      integer, intent(in) :: no, nv, naux
      integer(int64) :: flops

      flops = rccsd_steps_gemm_flops(no*no, no*no, nv*nv) + 2_int64*rccsd_steps_gemm_flops(no*nv, no*nv, no*nv) + &
              rccsd_steps_gemm_flops(nv, no, nv, naux) + rccsd_steps_gemm_flops(no*nv, nv*no, naux) + &
              rccsd_steps_gemm_flops(no*nv, nv, no, no) + &
              rccsd_steps_gemm_flops(no, no, nv, naux) + rccsd_steps_gemm_flops(no*no, nv*nv, naux) + &
              rccsd_steps_gemm_flops(no*no, nv, no, nv)
   end function rccsd_w_flops

   subroutine rccsd_w_build(ints, amps, inter, w, ws, la)
      !! Woooo, Wvoov and Wvovo for the current amplitudes (`amps` on the device: `push` after a host
      !! edit; tau from `rccsd_inter_build_tau`). The first refusal stops the rest.
      !!
      !! All three W are built from the SAME input amplitudes, and tau must have been built from
      !! them. The iteration driver must therefore not overwrite `amps%t1` or `amps%t2` before this
      !! returns, and must rebuild tau after any update of them.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_w_t), intent(inout) :: w
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la

      call rccsd_w_woooo(ints, amps, inter, w, ws, la)
      if (ws%status%has_error()) return
      call rccsd_w_wvoov(ints, amps, w, ws, la)
      if (ws%status%has_error()) return
      call rccsd_w_wvovo(ints, amps, w, ws, la)
   end subroutine rccsd_w_build

   subroutine rccsd_w_build_d(ints, amps, inter, w, ws, la)
      !! What the iteration needs of the intermediates: Woooo, D (in `w%wvoov`) and Wvovo (`rccsd_w_wring`). Two (o v)^3
      !! GEMMs where `rccsd_w_build` takes three. Same input contract as `rccsd_w_build`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_w_t), intent(inout) :: w
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la

      call rccsd_w_woooo(ints, amps, inter, w, ws, la)
      if (ws%status%has_error()) return
      call rccsd_w_wring(ints, amps, w, ws, la)
   end subroutine rccsd_w_build_d

   pure subroutine rccsd_w_wring_rows_sizes(no, nv, naux, ncol, nf1, nr, np1, np2)
      !! The least sizes of the work arrays `f1`, `r`, `p1`, `p2` of `rccsd_w_wring_rows` for a slab of `ncol` columns (`f1`
      !! holds, besides the intermediates it is given for, the (naux, o ncol) sum of `amplitude_rows` and the permuted exchange
      !! panel of a batch behind it)
      integer, intent(in) :: no, nv, naux, ncol
      integer(int64), intent(out) :: nf1, nr, np1, np2

      nf1 = max(int(max(no, ncol), int64)*no*naux, int(ncol, int64)*no*naux + elements(no, nv, no, ncol))
      nr = elements(no, no, nv, ncol)
      np1 = elements(no, nv, no, ncol)
      np2 = elements(no, ncol, no, ncol)
   end subroutine rccsd_w_wring_rows_sizes

   pure subroutine rccsd_w_slab_scratch_sizes(no, nv, naux, ncol, n1len, n1plen)
      !! The doubles of `scr%n1` and `scr%n1p` on the slab route for a slab of `ncol` columns (at least 1 each). n1 holds N1 of
      !! the own columns, o ncol naux (term A of the T2 equation), and is p2 of `rccsd_w_wring_rows` (o^2 ncol^2) and w3 of the
      !! ring rows; n1p is Y of the T1 term, o ncol naux, and f1 of `rccsd_w_wring_rows` (`rccsd_w_wring_rows_sizes`). Each is
      !! the larger of its uses, where the whole form's o v naux each was sized for N1 of every column. A rank without columns
      !! reads neither (every routine that does returns at ncol = 0): size 1, kept mapped, not the o^2 naux the rows' formulas give
      integer, intent(in) :: no, nv, naux, ncol
      integer(int64), intent(out) :: n1len, n1plen

      integer(int64) :: nf1, nr, np1, np2, own

      if (ncol <= 0) then
         n1len = 1_int64
         n1plen = 1_int64
         return
      end if
      call rccsd_w_wring_rows_sizes(no, nv, naux, ncol, nf1, nr, np1, np2)
      own = int(no, int64)*max(ncol, 1)*naux
      n1len = max(own, np2, 1_int64)
      n1plen = max(own, nf1, 1_int64)
   end subroutine rccsd_w_slab_scratch_sizes

   pure function rccsd_w_wring_rows_flops(no, nv, naux, ncol) result(flops)
      !! Flops of one `rccsd_w_wring_rows` for a slab of `ncol` columns, 2 m n k of each GEMM (kernels not counted):
      !!   Wvovo stage  O1, naux of (o, o, v)               2 o^2 v naux
      !!                O1 b_vv^T (o^2, v na, naux)          2 o^2 v na naux
      !!                Z of b_ov t1, naux of (v, na, o)     2 o v na naux
      !!                b_oo Z^T (o^2, v na, naux)           2 o^2 v na naux      (the ooov t1 product, 2 o^3 v na)
      !!   Wvoov stage  N1a, naux of (na, o, v)              2 na o v naux
      !!                Z2 = t1 b_oo, naux of (na, o, o)     2 o^2 na naux        (the ooov t1 product, 2 o^3 v na)
      !!                b_ov N1a^T (o v, na o, naux)         2 o^2 v na naux
      !!   amplitudes   two (o v, o na, o v) GEMMs           4 o^3 v^2 na
      !!   (ov|ov)      the exchange panel (lc|kd) b_ov b_ov^T of every batch of d, formed once for L and a2: 2 o^2 v^2 naux,
      !!                the direct 2 (kc|ld) of L as b_ov (b_ov^T b1): 2 o^2 v na naux + 2 o^2 v na naux
      integer, intent(in) :: no, nv, naux, ncol
      integer(int64) :: flops

      flops = rccsd_steps_gemm_flops(no, no, nv, naux) + rccsd_steps_gemm_flops(no*no, nv*ncol, naux) + &
              rccsd_steps_gemm_flops(nv, ncol, no, naux) + rccsd_steps_gemm_flops(no*no, nv*ncol, naux) + &
              rccsd_steps_gemm_flops(ncol, no, nv, naux) + rccsd_steps_gemm_flops(no*nv, ncol*no, naux) + &
              rccsd_steps_gemm_flops(ncol, no, no, naux) + &
              2_int64*rccsd_steps_gemm_flops(no*nv, no*ncol, no*nv) + &
              rccsd_steps_gemm_flops(no*nv, no*nv, naux) + &
              rccsd_steps_gemm_flops(naux, no*ncol, no*nv) + rccsd_steps_gemm_flops(no*nv, no*ncol, naux)
   end function rccsd_w_wring_rows_flops

   subroutine rccsd_w_wring_rows(ints, amps, sl, wk, la, da, xa, vv_rows)
      !! The rows a of the slab `sl` (the virtuals this rank owns) of what `rccsd_w_wring` leaves, in the (o v, o v) matrix
      !! layout the ring GEMMs take, a local (the slab's column order) and fastest:
      !!   da(a,i,k,c) = D(a i; k c) = 2 Wvoov(a,k,i,c) - Wvovo(a,k,c,i)      (what `w%wvoov` holds after `rccsd_w_wring`)
      !!   xa(a,i,k,c) = Wvovo(a,k,c,i)                                       (`kernel_pack_ring_x` of `w%wvovo`)
      !! each o^2 v na doubles. Nothing of o^2 v^2 elements is formed: the stage terms are formed for the rows a only
      !! (b_vv is symmetric in its two virtuals, so the rows a of the vovo stage are the contiguous columns a of b_vv), and the
      !! amplitude products L(kc;ld) b1(ld;ia), a2(kc;ld) b3(ld;ia) run over the inner virtual d in batches of na, the packs
      !! of one batch only. Work arrays `wk` (sizes: `rccsd_w_wring_rows_sizes`), `da`, `xa` are on the device, mapped by the
      !! caller. A refusal (sizes, unbuilt blocks, a slab outside 1 .. v) sets `wk%status` and writes nothing.
      !! OWN-SLAB READS (the pair symmetries t2(i,l,a,d) = t2(l,i,d,a) and oovv(k,i,a,c) = oovv(k,i,c,a)): the vovo base reads
      !! oovv, the voov base ovov and the b packs t2 only in the last-index columns a of the slab. `amplitude_rows` needs (ov|ov)
      !! for EVERY d: it forms the panels it contracts from `ints%b_ov` instead of reading ovov, so on the slab route (`own_cols`)
      !! no whole o^2 v^2 array exists.
      !! With `vv_rows` (the slab's raw rows of b_vv, v ncol by naux, `rccsd_ints_keep_rows`, on the device) the two stages read
      !! those and `ints%b_vv` is not touched (and need not exist); without it they read the whole b_vv as before.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_wrows_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout), contiguous :: da(:), xa(:)
      real(dp), intent(in), optional :: vv_rows(ints%nv*sl%ncol, ints%naux)

      integer :: no, nv, na, f1, c1, f2, nvc

      call wk%status%clear()
      if (.not. rows_ready(ints, amps, sl, wk, da, xa, present(vv_rows))) return
      no = ints%no
      nv = ints%nv
      na = sl%ncol
      if (na <= 0) return
      ! Wvovo's base and stage, which are D's -(base_vovo + stage_vovo)
      call stage_vovo_rows(ints, amps, sl, wk, la, vv_rows)
      call rccsd_ints_cols(ints, sl, f1, c1, f2, nvc)
      call kernel_rows_vovo_base(no, nv, na, f1, c1, f2, nvc, ints%oovv, wk%r, da, xa)
      ! D += 2 (base_voov + stage_voov)
      call stage_voov_rows(ints, amps, sl, wk, la, vv_rows)
      call kernel_rows_d_voov(no, nv, na, f1, c1, f2, nvc, ints%ovov, wk%r, da)
      ! D += L b1; Wvovo += a2 b3
      call amplitude_rows(ints, amps, sl, wk, la, da, xa)
   end subroutine rccsd_w_wring_rows

   function rows_ready(ints, amps, sl, wk, da, xa, have_rows) result(ok)
      !! True when everything `rccsd_w_wring_rows` reads is built at the sizes (no, nv) say and the arrays it writes and works in
      !! are large enough; else `wk%status` says which not
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_wrows_work_t), intent(inout) :: wk
      real(dp), intent(in) :: da(:), xa(:)
      logical, intent(in) :: have_rows  !! the caller passed `vv_rows`: b_vv itself is not read
      logical :: ok

      integer :: no, nv
      integer(int64) :: nf1, nr, np1, np2

      ok = .false.
      if (.not. allocated(ints%oovv) .or. .not. allocated(ints%b_oo) .or. .not. allocated(ints%ovov) .or. &
          .not. allocated(ints%b_ov) .or. (.not. have_rows .and. .not. ints%has_vv())) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: the integral blocks are not built")
         return
      end if
      if (.not. have_rows) then
         ! without the raw rows the rows routines read b_vv itself, on the device
         if (.not. ints%vv_check("trc_rccsd_w", wk%status)) return
      end if
      if (.not. allocated(amps%t1) .or. (.not. allocated(amps%t2) .and. .not. allocated(amps%t2own))) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: the amplitudes are not initialised")
         return
      end if
      no = ints%no
      nv = ints%nv
      if (amps%no /= no .or. amps%nv /= nv) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: (no, nv) differ between integrals and amplitudes")
         return
      end if
      if (size(ints%b_oo, kind=int64) /= elements(no, no, ints%naux, 1) .or. &
          size(ints%oovv, kind=int64) /= elements(no, no, nv, merge(ints%own%ncol, nv, ints%own_cols)) .or. &
          size(ints%ovov, kind=int64) /= elements(no, no, nv, merge(ints%own%ncol, nv, ints%own_cols)) .or. &
          size(ints%b_ov, kind=int64) /= elements(no, nv, ints%naux, 1) .or. &
          size(amps%t1, kind=int64) /= elements(no, nv, 1, 1) .or. t2_wrong(amps, no, nv, sl%ncol)) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: an integral or amplitude block does not have the size "// &
                            "(no, nv) says")
         return
      end if
      if (.not. have_rows) then
         if (ints%vv_elements() /= elements(nv, nv, ints%naux, 1)) then
            call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: b_vv does not have the size (no, nv) says")
            return
         end if
      end if
      if (sl%count1 < 0 .or. sl%count2 < 0 .or. sl%ncol /= sl%count1 + sl%count2 .or. sl%ncol > nv) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: the slab is not a set of at most v virtuals")
         return
      end if
      if ((sl%count1 > 0 .and. (sl%first1 < 1 .or. sl%first1 + sl%count1 - 1 > nv)) .or. &
          (sl%count2 > 0 .and. (sl%first2 < 1 .or. sl%first2 + sl%count2 - 1 > nv))) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: a block of the slab lies outside 1 .. v")
         return
      end if
      call rccsd_w_wring_rows_sizes(no, nv, ints%naux, sl%ncol, nf1, nr, np1, np2)
      if (nr > int(huge(0_int32), int64) .or. nf1 > int(huge(0_int32), int64)) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: the slab has more than 2^31-1 elements")
         return
      end if
      if (size(da, kind=int64) < nr .or. size(xa, kind=int64) < nr) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: da or xa is smaller than o^2 v na")
         return
      end if
      if (.not. allocated(wk%f1) .or. .not. allocated(wk%r) .or. .not. allocated(wk%p1) .or. .not. allocated(wk%p2)) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: a work array is not allocated")
         return
      end if
      if (size(wk%f1, kind=int64) < nf1 .or. size(wk%r, kind=int64) < nr .or. size(wk%p1, kind=int64) < np1 .or. &
          size(wk%p2, kind=int64) < np2) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_w: rows: a work array is smaller than rccsd_w_wring_rows_sizes says")
         return
      end if
      ok = .true.
   end function rows_ready

   subroutine stage_vovo_rows(ints, amps, sl, wk, la, rows)
      !! wk%r(k,i,c,a) = sum_d (kd|ca) t1(i,d) - sum_l ooov(k,i,l,c) t1(l,a) for the local rows a: the vovo stage of the
      !! virtuals of the slab (the (a,c) of `stage_vovo`, with b_vv(a,c) = b_vv(c,a), so the columns c + v (a-1) are contiguous).
      !! With `rows` (v nc by naux, the slab's raw rows) the column block of a run is a section of it, at column col0 of the
      !! slab, and b_vv is not read. ooov is not read either: sum_l ooov(k,i,l,c) t1(l,a) = sum_P b_oo(ki,P) Z(c,a;P),
      !! Z(c,a;P) = sum_l b_ov(l,c;P) t1(l,a), formed for a chunk of P at a time in `wk%f1` (free once O1 has been used; a chunk
      !! is as many P as f1 holds Z columns of the run) and subtracted by one GEMM per chunk: 2 o v na naux + 2 o^2 v na naux
      !! flops where the ooov product was 2 o^3 v na.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_wrows_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(in), optional :: rows(ints%nv*sl%ncol, ints%naux)

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, no2, naux, k, nc, nrun, p0, np, pc
      integer(int64) :: nz
      integer :: vfirst(2), vcount(2), col0(2)

      call sl%merged(nrun, vfirst, vcount, col0)
      nc = sl%ncol
      no = ints%no
      nv = ints%nv
      no2 = no*no
      naux = ints%naux
      ! O1(k,i;P) = sum_d b_ov(k,d;P) t1(i,d), over P
      shape = trc_gemm_batch(no, no, nv, naux, lda=no, ldb=no, ldc=no, &
                             sa=int(no, int64)*nv, sb=0_int64, sc=int(no2, int64), transa="N", transb="T")
      call la%gemm_batched(shape, ints%b_ov, amps%t1, wk%f1)
      do k = 1, nrun
         if (present(rows)) then
            call la%gemm("N", "T", no2, nv*vcount(k), naux, 1.0_dp, wk%f1, no2, rows(1 + nv*col0(k), 1), nv*nc, &
                         0.0_dp, wk%r(1 + no2*nv*col0(k)), no2)
         else
            call la%gemm("N", "T", no2, nv*vcount(k), naux, 1.0_dp, wk%f1, no2, ints%b_vv(1 + nv*(vfirst(k) - 1), 1), nv*nv, &
                         0.0_dp, wk%r(1 + no2*nv*col0(k)), no2)
         end if
      end do
      ! - sum_P b_oo(ki,P) Z(c,a;P), the columns (c, a) of r; O1 is dead, so f1 holds Z
      do k = 1, nrun
         nz = int(nv, int64)*vcount(k)
         pc = int(max(1_int64, min(int(naux, int64), size(wk%f1, kind=int64)/nz)))
         do p0 = 1, naux, pc
            np = min(pc, naux - p0 + 1)
            shape = trc_gemm_batch(nv, vcount(k), no, np, lda=no, ldb=no, ldc=nv, &
                                   sa=int(no, int64)*nv, sb=0_int64, sc=nz, transa="T", transb="N")
            call la%gemm_batched(shape, ints%b_ov(1, p0), amps%t1(1, vfirst(k)), wk%f1)
            call la%gemm("N", "T", no2, int(nz), np, -1.0_dp, ints%b_oo(1, p0), no2, wk%f1, int(nz), 1.0_dp, &
                         wk%r(1 + no2*nv*col0(k)), no2)
         end do
      end do
   end subroutine stage_vovo_rows

   subroutine stage_voov_rows(ints, amps, sl, wk, la, rows)
      !! wk%r(k,c,a,i) = sum_d (kc|ad) t1(i,d) - sum_l ooov(l,i,k,c) t1(l,a) for the local rows a (`stage_voov` for those a).
      !! With `rows` (v na by naux) N1a reads b_vv(a,d) as b_vv(d,a) = rows(d + v (a'-1)): the same elements, the matrix of
      !! a run transposed (d fastest), and b_vv is not read. ooov is not read either: sum_l ooov(l,i,k,c) t1(l,a) =
      !! sum_P b_ov(kc,P) Z2(a,i;P), Z2(a,i;P) = sum_l b_oo(l,i;P) t1(l,a), subtracted from N1a in f1 before the one GEMM
      !! (2 o^2 na naux flops where the ooov product was 2 o^3 v na).
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_wrows_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(in), optional :: rows(ints%nv*sl%ncol, ints%naux)

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, nov, naux, k, na, nrun
      integer :: vfirst(2), vcount(2), col0(2)

      call sl%merged(nrun, vfirst, vcount, col0)
      na = sl%ncol
      no = ints%no
      nv = ints%nv
      nov = no*nv
      naux = ints%naux
      ! N1a(a,i;P) = sum_d b_vv(a,d;P) t1(i,d) for the rows a of each run, over P
      do k = 1, nrun
         if (present(rows)) then
            shape = trc_gemm_batch(vcount(k), no, nv, naux, lda=nv, ldb=no, ldc=na, &
                                   sa=int(nv, int64)*na, sb=0_int64, sc=int(na, int64)*no, transa="T", transb="T")
            call la%gemm_batched(shape, rows(1 + nv*col0(k), 1), amps%t1, wk%f1(1 + col0(k)))
         else
            shape = trc_gemm_batch(vcount(k), no, nv, naux, lda=nv, ldb=no, ldc=na, &
                                   sa=int(nv, int64)*nv, sb=0_int64, sc=int(na, int64)*no, transa="N", transb="T")
            call la%gemm_batched(shape, ints%b_vv(vfirst(k), 1), amps%t1, wk%f1(1 + col0(k)))
         end if
      end do
      ! N1a(a,i;P) -= Z2(a,i;P) = sum_l t1(l,a) b_oo(l,i;P)
      do k = 1, nrun
         shape = trc_gemm_batch(vcount(k), no, no, naux, lda=no, ldb=no, ldc=na, &
                                sa=0_int64, sb=int(no, int64)*no, sc=int(na, int64)*no, transa="T", transb="N")
         call la%gemm_batched(shape, amps%t1(1, vfirst(k)), ints%b_oo, wk%f1(1 + col0(k)), -1.0_dp, 1.0_dp)
      end do
      call la%gemm("N", "T", nov, na*no, naux, 1.0_dp, ints%b_ov, nov, wk%f1, na*no, 0.0_dp, wk%r, nov)
   end subroutine stage_voov_rows

   subroutine amplitude_rows(ints, amps, sl, wk, la, da, xa)
      !! da(al,i,k,c) += sum_{l d} L(k,c,l,d) b1(l,d,i,al) and xa(al,i,k,c) += sum_{l d} a2(k,c,l,d) b3(l,d,i,al) for the local
      !! columns al, the inner virtual d in batches of at most na (packs of one batch, o v x o nd and o nd x o na, never a whole
      !! o^2 v^2 array; every GEMM adds into da and xa, which are their transposed matrix ((al,i), (k,c))):
      !!   L = 2 (ld|kc) - (lc|kd),  b1 = t2(i,l,a,d) - 1/2 t2(i,l,d,a) - t1(i,d) t1(l,a)
      !!   a2 = (lc|kd),             b3 = -1/2 t2(i,l,d,a) - t1(i,d) t1(l,a)
      !! No (ov|ov) array is read: the sum over d needs the columns of ALL ranks and each rank holds its own, so the
      !! exchange panel (lc|kd) of a batch is formed from b_ov, G(l,c;k,dd) = b_ov b_ov(rows of the batch)^T (o^2 v nb naux
      !! flops, 2 o^2 v^2 naux over the batches, the same on every rank), and permuted to (k,c;l,dd). L and a2 share it: it is
      !! formed ONCE per batch and enters L with alpha -1 and a2 with alpha +1. The direct 2 (kc|ld) of L factorises:
      !! sum_ld (kc|ld) b1(ld;(al,i)) = b_ov (b_ov^T b1), `wk%f1` (naux, na o) holding the sum over the batches of
      !! b_ov(batch)^T b1, applied once at the end.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_wrows_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout), contiguous :: da(:), xa(:)

      integer :: no, nv, nov, na, d0, nb, naux
      integer(int64) :: nz
      real(dp) :: beta

      no = ints%no
      nv = ints%nv
      nov = no*nv
      na = sl%ncol
      naux = ints%naux
      nz = int(naux, int64)*no*na
      do d0 = 1, nv, na
         nb = min(na, nv - d0 + 1)
         ! G(l,c;k,dd) = (lc|kd), d = d0 + dd - 1: the rows (k,d) of b_ov of the batch are contiguous
         call la%gemm("N", "T", nov, no*nb, naux, 1.0_dp, ints%b_ov, nov, ints%b_ov(1 + no*(d0 - 1), 1), nov, 0.0_dp, wk%p1, nov)
         call kernel_perm_panel(no, nv, nb, 1.0_dp, wk%p1, wk%f1(1 + nz))
         call pack_b_batch(amps, sl, .true., d0, nb, wk%p2)
         call la%gemm("T", "T", na*no, nov, no*nb, -1.0_dp, wk%p2, no*nb, wk%f1(1 + nz), nov, 1.0_dp, da, na*no)
         beta = merge(0.0_dp, 1.0_dp, d0 == 1)
         call la%gemm("T", "N", naux, na*no, no*nb, 1.0_dp, ints%b_ov(1 + no*(d0 - 1), 1), nov, wk%p2, no*nb, beta, &
                      wk%f1, naux)
         call pack_b_batch(amps, sl, .false., d0, nb, wk%p2)
         call la%gemm("T", "T", na*no, nov, no*nb, 1.0_dp, wk%p2, no*nb, wk%f1(1 + nz), nov, 1.0_dp, xa, na*no)
      end do
      call la%gemm("T", "T", na*no, nov, naux, 2.0_dp, wk%f1, naux, ints%b_ov, nov, 1.0_dp, da, na*no)

   end subroutine amplitude_rows

   subroutine pack_b_batch(amps, sl, ring, d0, nb, b)
      !! b(l,dd,al,i) of the batch d0 .. d0 + nb - 1 (`kernel_pack_b_rows`, o nb na o doubles): b1 for `ring`, else b3, from the
      !! rank's own columns of t2 on the slab route (`t2own`), else from the whole t2
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: sl
      logical, intent(in) :: ring
      integer, intent(in) :: d0, nb
      real(dp), intent(inout) :: b(*)

      if (allocated(amps%t2own)) then
         call kernel_pack_b_rows(amps%no, amps%nv, sl%ncol, sl%first1, sl%count1, sl%first2, .true., ring, d0, nb, &
                                 size(amps%t2own, 4), amps%t1, amps%t2own, b)
      else
         call kernel_pack_b_rows(amps%no, amps%nv, sl%ncol, sl%first1, sl%count1, sl%first2, .false., ring, d0, nb, &
                                 size(amps%t2, 4), amps%t1, amps%t2, b)
      end if
   end subroutine pack_b_batch

   subroutine kernel_perm_panel(no, nv, nb, sgn, g, p)
      !! p(k,c,l,dd) = sgn g(l,c,k,dd): the exchange panel (lc|kd) of a batch as the left factor of the amplitude GEMM
      integer, intent(in) :: no, nv, nb
      real(dp), intent(in) :: sgn
      real(dp), intent(in) :: g(no*nv*no*nb)
      real(dp), intent(out) :: p(no*nv*no*nb)
      integer :: t

      do concurrent(t=1:no*nv*no*nb)
         p(t) = sgn*perm_panel_item(TRC_DC_INDEX(t), no, nv, g)
      end do
   end subroutine kernel_perm_panel

   subroutine kernel_rows_vovo_base(no, nv, na, f1, c1, f2, nvc, oovv, stage, da, xa)
      !! xa(al,i,k,c) = oovv(k,i,a,c) + stage(k,i,c,al), da = -xa, a the virtual of the slab's column al
      integer, intent(in) :: no, nv, na, f1, c1, f2, nvc
      real(dp), intent(in) :: oovv(no, no, nv, nvc), stage(no*no*nv*na)
      real(dp), intent(out) :: da(na*no*no*nv), xa(na*no*no*nv)
      integer :: t

      do concurrent(t=1:na*no*no*nv)
         xa(t) = rows_vovo_item(TRC_DC_INDEX(t), no, nv, na, f1, c1, f2, oovv, stage)
         da(t) = -rows_vovo_item(TRC_DC_INDEX(t), no, nv, na, f1, c1, f2, oovv, stage)
      end do
   end subroutine kernel_rows_vovo_base

   subroutine kernel_rows_d_voov(no, nv, na, f1, c1, f2, nvc, ovov, stage, da)
      !! da(al,i,k,c) += 2 (ovov(k,c,i,a) + stage(k,c,al,i))
      integer, intent(in) :: no, nv, na, f1, c1, f2, nvc
      real(dp), intent(in) :: ovov(no, nv, no, nvc), stage(no*nv*na*no)
      real(dp), intent(inout) :: da(na*no*no*nv)
      integer :: t

      do concurrent(t=1:na*no*no*nv)
         da(t) = da(t) + 2.0_dp*rows_voov_item(TRC_DC_INDEX(t), no, nv, na, f1, c1, f2, ovov, stage)
      end do
   end subroutine kernel_rows_d_voov

   subroutine kernel_pack_b_rows(no, nv, na, f1, c1, f2, own, ring, d0, nb, nt, t1, t2, b)
      !! b(l,dd,al,i) = [t2(i,l,a,d)] - 1/2 t2(i,l,d,a) - t1(i,d) t1(l,a), the first term for `ring` only (b1; else b3). With
      !! `own` t2 holds the slab's columns (its last index is al). `nt`: t2's last extent
      integer, intent(in) :: no, nv, na, f1, c1, f2, d0, nb, nt
      logical, intent(in) :: own, ring
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nt)
      real(dp), intent(out) :: b(no*nb*no*na)
      integer :: t

      do concurrent(t=1:no*nb*no*na)
         b(t) = b_rows_item(TRC_DC_INDEX(t), no, nv, na, f1, c1, f2, own, ring, d0, nb, t1, t2)
      end do
   end subroutine kernel_pack_b_rows

   subroutine kernel_zero(n, x)
      !! x = 0
      integer, intent(in) :: n
      real(dp), intent(out) :: x(n)
      integer :: t

      do concurrent(t=1:n)
         x(t) = 0.0_dp
      end do
   end subroutine kernel_zero

   subroutine kernel_pack_akl(no, nv, ncol, f1, c1, f2, nvc, ovov, akl)
      !! ---------------------------------------------------------------------
      !! the kernels. Each takes its arrays as explicit-shape dummies and runs one
      !! `do concurrent` over ONE flattened index, whose body calls an item routine
      !! of this module. No `x%name` appears in any of them.
      !! ---------------------------------------------------------------------
      !! akl(k,l,c,dl) = ovov(k,c,l,d), d the virtual of the slab's column dl
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nvc
      real(dp), intent(in) :: ovov(no, nv, no, nvc)
      real(dp), intent(out) :: akl(no*no*nv*ncol)
      integer :: t

      do concurrent(t=1:no*no*nv*ncol)
         akl(t) = akl_item(TRC_DC_INDEX(t), no, nv, f1, c1, f2, ovov)
      end do
   end subroutine kernel_pack_akl

   subroutine kernel_pack_a2(no, nv, ovov, a2)
      !! a2(k,c,l,d) = ovov(l,c,k,d)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp), intent(out) :: a2(no*nv*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         a2(t) = a2_item(TRC_DC_INDEX(t), no, nv, ovov)
      end do
   end subroutine kernel_pack_a2

   subroutine kernel_pack_b1(no, nv, t1, t2, b1)
      !! b1(l,d,i,a) = -1/2 t2(i,l,d,a) - t1(i,d) t1(l,a) + t2(i,l,a,d)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv)
      real(dp), intent(out) :: b1(no*nv*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         b1(t) = b1_item(TRC_DC_INDEX(t), no, nv, t1, t2)
      end do
   end subroutine kernel_pack_b1

   subroutine kernel_pack_b2(no, nv, t2, b2)
      !! b2(l,d,i,a) = -1/2 t2(i,l,a,d)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp), intent(out) :: b2(no*nv*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         b2(t) = b2_item(TRC_DC_INDEX(t), no, nv, t2)
      end do
   end subroutine kernel_pack_b2

   subroutine kernel_pack_b3(no, nv, t1, t2, b3)
      !! b3(l,d,i,a) = -1/2 t2(i,l,d,a) - t1(i,d) t1(l,a)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv)
      real(dp), intent(out) :: b3(no*nv*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         b3(t) = b3_item(TRC_DC_INDEX(t), no, nv, t1, t2)
      end do
   end subroutine kernel_pack_b3

   subroutine kernel_woooo_base(no, nv, oooo, ooov, t1, w)
      !! w(k,l,i,j) = oooo(k,i,l,j) + sum_c [ooov(k,i,l,c) t1(j,c) + ooov(l,j,k,c) t1(i,c)]
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: oooo(no, no, no, no), ooov(no, no, no, nv), t1(no, nv)
      real(dp), intent(out) :: w(no*no*no*no)
      integer :: t

      do concurrent(t=1:no*no*no*no)
         w(t) = woooo_item(TRC_DC_INDEX(t), no, nv, oooo, ooov, t1)
      end do
   end subroutine kernel_woooo_base

   subroutine kernel_woooo_ooov_part(no, nv, ncol, f1, c1, f2, g1, h1, g2, nvc, with_oooo, oooo, ooov, t1, w)
      !! w(k,l,i,j) = [oooo(k,i,l,j)] + sum_cl [ooov(k,i,l,c) t1(j,v) + ooov(l,j,k,c) t1(i,v)], v the virtual of the slab's
      !! column cl (f1, c1, f2) and c the column of ooov it is (g1, h1, g2; ooov's last extent is nvc)
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, g1, h1, g2, nvc
      logical, intent(in) :: with_oooo
      real(dp), intent(in) :: oooo(no, no, no, no), ooov(no, no, no, nvc), t1(no, nv)
      real(dp), intent(out) :: w(no*no*no*no)
      integer :: t

      do concurrent(t=1:no*no*no*no)
         w(t) = woooo_part_item(TRC_DC_INDEX(t), no, ncol, f1, c1, f2, g1, h1, g2, with_oooo, oooo, ooov, t1)
      end do
   end subroutine kernel_woooo_ooov_part

   subroutine kernel_voov_base(no, nv, ovov, stage, w)
      !! w(a,k,i,c) = ovov(k,c,i,a) + stage(k,c,a,i); threads over the source (k,c,i,a), k fastest
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no*nv*no*nv), stage(no*nv*nv*no)
      real(dp), intent(out) :: w(nv*no*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         w(voov_dst(TRC_DC_INDEX(t), no, nv)) = ovov(t) + stage(voov_stage(TRC_DC_INDEX(t), no, nv))
      end do
   end subroutine kernel_voov_base

   subroutine kernel_vovo_base(no, nv, oovv, stage, w)
      !! w(a,k,c,i) = oovv(k,i,a,c) + stage(k,i,a,c); threads over the source (k,i,a,c), k fastest
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: oovv(no*no*nv*nv), stage(no*no*nv*nv)
      real(dp), intent(out) :: w(nv*no*nv*no)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         w(vovo_dst_kiac(TRC_DC_INDEX(t), no, nv)) = oovv(t) + stage(t)
      end do
   end subroutine kernel_vovo_base

   subroutine kernel_pack_l(no, nv, ovov, l)
      !! l(k,c,l,d) = 2 ovov(l,d,k,c) - ovov(l,c,k,d)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp), intent(out) :: l(no*nv*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         l(t) = l_item(TRC_DC_INDEX(t), no, nv, ovov)
      end do
   end subroutine kernel_pack_l

   subroutine kernel_d_vovo(no, nv, oovv, stage, d)
      !! d(a,i,k,c) = -(oovv(k,i,a,c) + stage(k,i,a,c)); threads over the source (k,i,a,c), k fastest
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: oovv(no*no*nv*nv), stage(no*no*nv*nv)
      real(dp), intent(out) :: d(nv*no*no*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         d(d_dst_kiac(TRC_DC_INDEX(t), no, nv)) = -(oovv(t) + stage(t))
      end do
   end subroutine kernel_d_vovo

   subroutine kernel_d_voov(no, nv, ovov, stage, d)
      !! d(a,i,k,c) += 2 (ovov(k,c,i,a) + stage(k,c,a,i)); threads over the source (k,c,i,a), k fastest
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no*nv*no*nv), stage(no*nv*nv*no)
      real(dp), intent(inout) :: d(nv*no*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         d(d_dst_kcia(TRC_DC_INDEX(t), no, nv)) = d(d_dst_kcia(TRC_DC_INDEX(t), no, nv)) + &
                                                  2.0_dp*(ovov(t) + stage(voov_stage(TRC_DC_INDEX(t), no, nv)))
      end do
   end subroutine kernel_d_voov

   subroutine kernel_d_acc(no, nv, r, d)
      !! d(a,i,k,c) += R(k,c,i,a); threads over R in storage order
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: r(no*nv*no*nv)
      real(dp), intent(inout) :: d(nv*no*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         d(d_dst_kcia(TRC_DC_INDEX(t), no, nv)) = d(d_dst_kcia(TRC_DC_INDEX(t), no, nv)) + r(t)
      end do
   end subroutine kernel_d_acc

   subroutine kernel_acc_voov(no, nv, r, w)
      !! w(a,k,i,c) += R(k,c,i,a); threads over R in storage order
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: r(no*nv*no*nv)
      real(dp), intent(inout) :: w(nv*no*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         w(voov_dst(TRC_DC_INDEX(t), no, nv)) = w(voov_dst(TRC_DC_INDEX(t), no, nv)) + r(t)
      end do
   end subroutine kernel_acc_voov

   subroutine kernel_acc_vovo(no, nv, r, w)
      !! w(a,k,c,i) += R(k,c,i,a); threads over R in storage order
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: r(no*nv*no*nv)
      real(dp), intent(inout) :: w(nv*no*nv*no)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         w(vovo_dst_kcia(TRC_DC_INDEX(t), no, nv)) = w(vovo_dst_kcia(TRC_DC_INDEX(t), no, nv)) + r(t)
      end do
   end subroutine kernel_acc_vovo

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies, no
      !! arrays of their own. A flat 1-based index t is the position in the
      !! DESTINATION (first index fastest) for the packs, and in the SOURCE for
      !! the base, stage and accumulate maps (`*_dst`, `voov_stage`), which return
      !! where that element goes.
      !! A call in a `do concurrent` body passes the loop index through the TRC_DC_INDEX macro:
      !! see inc/trc_dc_index.inc (an ifx miscompilation of the plain variable).
      !! ---------------------------------------------------------------------
      !! t - 1 = (i1-1) + n1 ((i2-1) + n2 ((i3-1) + n3 (i4-1)))
      !$acc routine seq
      integer, intent(in) :: t, n1, n2, n3
      integer, intent(out) :: i1, i2, i3, i4
      integer :: q

      q = t - 1
      i1 = mod(q, n1) + 1
      q = q/n1
      i2 = mod(q, n2) + 1
      q = q/n2
      i3 = mod(q, n3) + 1
      i4 = q/n3 + 1
   end subroutine split4

   pure function akl_item(t, no, nv, f1, c1, f2, ovov) result(v)
      !! akl(k,l,c,dl) = ovov(k,c,l,d), position t of (no, no, nv, ncol)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      real(dp), intent(in) :: ovov(no, nv, no, *)
      real(dp) :: v
      integer :: k, l, c, dl, d

      call split4(t, no, no, nv, k, l, c, dl)
      if (dl <= c1) then
         d = f1 + dl - 1
      else
         d = f2 + (dl - c1) - 1
      end if
      v = ovov(k, c, l, d)
   end function akl_item

   pure function a2_item(t, no, nv, ovov) result(v)
      !! a2(k,c,l,d) = ovov(l,c,k,d), position t of (no, nv, no, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp) :: v
      integer :: k, c, l, d

      call split4(t, no, nv, no, k, c, l, d)
      v = ovov(l, c, k, d)
   end function a2_item

   pure function b1_item(t, no, nv, t1, t2) result(v)
      !! b1(l,d,i,a), position t of (no, nv, no, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv)
      real(dp) :: v
      integer :: l, d, i, a

      call split4(t, no, nv, no, l, d, i, a)
      v = -0.5_dp*t2(i, l, d, a) - t1(i, d)*t1(l, a) + t2(i, l, a, d)
   end function b1_item

   pure function b2_item(t, no, nv, t2) result(v)
      !! b2(l,d,i,a), position t of (no, nv, no, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp) :: v
      integer :: l, d, i, a

      call split4(t, no, nv, no, l, d, i, a)
      v = -0.5_dp*t2(i, l, a, d)
   end function b2_item

   pure function b3_item(t, no, nv, t1, t2) result(v)
      !! b3(l,d,i,a), position t of (no, nv, no, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv)
      real(dp) :: v
      integer :: l, d, i, a

      call split4(t, no, nv, no, l, d, i, a)
      v = -0.5_dp*t2(i, l, d, a) - t1(i, d)*t1(l, a)
   end function b3_item

   pure function l_item(t, no, nv, ovov) result(v)
      !! L(k,c,l,d) = 2 (ld|kc) - (lc|kd), position t of (no, nv, no, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp) :: v
      integer :: k, c, l, d

      call split4(t, no, nv, no, k, c, l, d)
      v = 2.0_dp*ovov(l, d, k, c) - ovov(l, c, k, d)
   end function l_item

   pure function woooo_item(t, no, nv, oooo, ooov, t1) result(v)
      !! The tau-free part of Woooo(k,l,i,j) at position t of (no, no, no, no); c ascending
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: oooo(no, no, no, no), ooov(no, no, no, nv), t1(no, nv)
      real(dp) :: v
      integer :: k, l, i, j, c

      call split4(t, no, no, no, k, l, i, j)
      v = oooo(k, i, l, j)
      do c = 1, nv
         v = v + ooov(k, i, l, c)*t1(j, c) + ooov(l, j, k, c)*t1(i, c)
      end do
   end function woooo_item

   pure function woooo_part_item(t, no, ncol, f1, c1, f2, g1, h1, g2, with_oooo, oooo, ooov, t1) result(v)
      !! The own-column part of Woooo(k,l,i,j) at position t of (no, no, no, no); the columns of the slab ascending
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, ncol, f1, c1, f2, g1, h1, g2
      logical, intent(in) :: with_oooo
      real(dp), intent(in) :: oooo(no, no, no, no), ooov(no, no, no, *), t1(no, *)
      real(dp) :: v
      integer :: k, l, i, j, cl, c, d

      call split4(t, no, no, no, k, l, i, j)
      v = 0.0_dp
      if (with_oooo) v = oooo(k, i, l, j)
      do cl = 1, ncol
         d = rows_virtual(cl, f1, c1, f2)
         c = rows_virtual(cl, g1, h1, g2)
         v = v + ooov(k, i, l, c)*t1(j, d) + ooov(l, j, k, c)*t1(i, d)
      end do
   end function woooo_part_item

   pure function voov_dst(t, no, nv) result(j)
      !! Position in Wvoov(a,k,i,c) of the element at position t of a (k,c,i,a) array (ovov, R)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      integer :: j
      integer :: a, k, i, c

      call split4(t, no, nv, no, k, c, i, a)
      j = a + nv*((k - 1) + no*((i - 1) + no*(c - 1)))
   end function voov_dst

   pure function voov_stage(t, no, nv) result(j)
      !! Position in the (k,c,a,i) array of the element at position t of a (k,c,i,a) array
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      integer :: j
      integer :: a, k, i, c

      call split4(t, no, nv, no, k, c, i, a)
      j = k + no*((c - 1) + nv*((a - 1) + nv*(i - 1)))
   end function voov_stage

   pure function d_dst_kcia(t, no, nv) result(j)
      !! Position in D(a,i,k,c) of the element at position t of a (k,c,i,a) array (ovov, R)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      integer :: j
      integer :: a, k, i, c

      call split4(t, no, nv, no, k, c, i, a)
      j = a + nv*((i - 1) + no*((k - 1) + no*(c - 1)))
   end function d_dst_kcia

   pure function d_dst_kiac(t, no, nv) result(j)
      !! Position in D(a,i,k,c) of the element at position t of a (k,i,a,c) array (oovv, stage)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      integer :: j
      integer :: a, k, c, i

      call split4(t, no, no, nv, k, i, a, c)
      j = a + nv*((i - 1) + no*((k - 1) + no*(c - 1)))
   end function d_dst_kiac

   pure function vovo_dst_kiac(t, no, nv) result(j)
      !! Position in Wvovo(a,k,c,i) of the element at position t of a (k,i,a,c) array (oovv, stage)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      integer :: j
      integer :: a, k, c, i

      call split4(t, no, no, nv, k, i, a, c)
      j = a + nv*((k - 1) + no*((c - 1) + nv*(i - 1)))
   end function vovo_dst_kiac

   pure function vovo_dst_kcia(t, no, nv) result(j)
      !! Position in Wvovo(a,k,c,i) of the element at position t of a (k,c,i,a) array (R)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      integer :: j
      integer :: a, k, c, i

      call split4(t, no, nv, no, k, c, i, a)
      j = a + nv*((k - 1) + no*((c - 1) + nv*(i - 1)))
   end function vovo_dst_kcia

   pure function rows_virtual(al, f1, c1, f2) result(d)
      !! The virtual of column al of a slab: the first block's f1 .. f1 + c1 - 1, then the second's from f2
      !$acc routine seq
      integer, intent(in) :: al, f1, c1, f2
      integer :: d

      if (al <= c1) then
         d = f1 + al - 1
      else
         d = f2 + (al - c1) - 1
      end if
   end function rows_virtual

   pure function rows_vovo_item(t, no, nv, na, f1, c1, f2, oovv, stage) result(v)
      !! oovv(k,i,a,c) + stage(k,i,c,al) at position t of (na, no, no, nv) = (al, i, k, c), the oovv read at (k,i,c,a), a column of
      !! its LAST index (the slab's own; (ki|ac) = (ki|ca))
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, na, f1, c1, f2
      real(dp), intent(in) :: oovv(no, no, nv, *), stage(no*no*nv*na)
      real(dp) :: v
      integer :: al, i, k, c

      call split4(t, na, no, no, al, i, k, c)
      v = oovv(k, i, c, rows_virtual(al, f1, c1, f2)) + stage(k + no*((i - 1) + no*((c - 1) + nv*(al - 1))))
   end function rows_vovo_item

   pure function rows_voov_item(t, no, nv, na, f1, c1, f2, ovov, stage) result(v)
      !! ovov(k,c,i,a) + stage(k,c,al,i) at position t of (na, no, no, nv) = (al, i, k, c)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, na, f1, c1, f2
      real(dp), intent(in) :: ovov(no, nv, no, *), stage(no*nv*na*no)
      real(dp) :: v
      integer :: al, i, k, c

      call split4(t, na, no, no, al, i, k, c)
      v = ovov(k, c, i, rows_virtual(al, f1, c1, f2)) + stage(k + no*((c - 1) + nv*((al - 1) + na*(i - 1))))
   end function rows_voov_item

   pure function perm_panel_item(t, no, nv, g) result(v)
      !! g(l,c,k,dd) at position t of (no[k], nv[c], no[l], nb[dd])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: g(no, nv, no, *)
      real(dp) :: v
      integer :: k, c, l, dd

      call split4(t, no, nv, no, k, c, l, dd)
      v = g(l, c, k, dd)
   end function perm_panel_item

   pure function b_rows_item(t, no, nv, na, f1, c1, f2, own, ring, d0, nb, t1, t2) result(v)
      !! b1 (`ring`) or b3 of (l,dd,al,i) at position t of (no, nb, na, no), d = d0 + dd - 1, a the virtual of column al. t2 is
      !! read in the last-index column a only (the slab's own): t2(i,l,a,d) = t2(l,i,d,a), the pair symmetry of t2. `own`: t2
      !! holds the slab's columns, so that column is al
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, na, f1, c1, f2, d0, nb
      logical, intent(in) :: own, ring
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, *)
      real(dp) :: v
      integer :: l, dd, i, al, d, a, ac

      call split4(t, no, nb, na, l, dd, al, i)
      d = d0 + dd - 1
      a = rows_virtual(al, f1, c1, f2)
      ac = merge(al, a, own)
      v = -0.5_dp*t2(i, l, d, ac) - t1(i, d)*t1(l, a)
      if (ring) v = v + t2(l, i, d, ac)
   end function b_rows_item

   function t2_wrong(amps, no, nv, ncol) result(wrong)
      !! The amplitudes' t2 is not o o v v (the whole array) or, on the slab route where only `t2own` is held, o o v ncol
      type(trc_rccsd_amps_t), intent(in) :: amps
      integer, intent(in) :: no, nv, ncol
      logical :: wrong

      if (allocated(amps%t2own)) then
         wrong = size(amps%t2own, kind=int64) /= elements(no, no, nv, ncol)
      else
         wrong = size(amps%t2, kind=int64) /= elements(no, no, nv, nv)
      end if
   end function t2_wrong

end module trc_rccsd_w
