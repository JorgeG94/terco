!
! The two-particle intermediates Woooo, Wvoov and Wvovo of a closed-shell RI-CCSD(T)
! calculation, after Hirata, Podeszwa, Tobita and Bartlett, JCP 120, 2581 (2004), as in
! pyscf's cc_Woooo, cc_Wvoov and cc_Wvovo. Chemists' notation, real spatial orbitals.
! Wvvvv, the ladder and the amplitude update live elsewhere.
!
! Layout (first index fastest, same as PySCF, so no permutation to compare):
!     Woooo(k,l,i,j), Wvoov(a,k,i,c), Wvovo(a,k,c,i)
!
! Terms, with each integral written in the index order of the array that holds it:
!   Woooo(k,l,i,j) = (ki|lj) + sum_c ooov(k,i,l,c) t1(j,c) + sum_c ooov(l,j,k,c) t1(i,c)
!                    + sum_cd ovov(k,c,l,d) tau(i,j,c,d)
!   Wvoov(a,k,i,c) = ovov(k,c,i,a) + sum_d ovvv(k,c,a,d) t1(i,d) - sum_l ooov(l,i,k,c) t1(l,a)
!                    - 1/2 sum_ld ovov(l,d,k,c) t2(i,l,d,a) - 1/2 sum_ld ovov(l,c,k,d) t2(i,l,a,d)
!                    - sum_ld ovov(l,d,k,c) t1(i,d) t1(l,a) + sum_ld ovov(l,d,k,c) t2(i,l,a,d)
!   Wvovo(a,k,c,i) = oovv(k,i,a,c) + sum_d ovvv(k,d,a,c) t1(i,d) - sum_l ooov(k,i,l,c) t1(l,a)
!                    - 1/2 sum_ld ovov(l,c,k,d) t2(i,l,d,a) - sum_ld ovov(l,c,k,d) t1(i,d) t1(l,a)
!
! GEMM mapping: the (ia|bc) t1 and ooov t1 terms are GEMMs into the scratch r, so the base
! kernels only permute and scatter. The old thread-per-element form read (ia|bc) with a stride
! of o*v doubles, about 44 GB of traffic per W term at o = 25, v = 130. Measured on adenine
! cc-pVDZ (o = 25, v = 130, 15 iterations, one V100) the W step went from 2.148 s to 0.811 s
! with the same energy (-1.469113199066 Eh). (ia|bc) is never built: (kc|ad) is contracted
! from the factors b_ov and b_vv, t1 first.
!
! Deviations from mqc, none of which changes a number beyond rounding: a1 is ints%ovov read
! with "T" (no copy); the packs akl and a2 are rebuilt per call into scratch buffers that are
! dead at that point, rather than kept for the life of the integrals (which cost 9.3 GB at
! o = 24, v = 1002); the two Wvoov products are chained into one R before being added to W.
!
! Residency: every array exists on host and device (enter data in init, exit data in release).
! Each component is mapped on its own and the parent type is never mapped. Kernels take
! explicit-shape dummies and never name x%name in a do concurrent body, because that is an
! illegal address under mem:separate that the host build hides.
!
! Scratch (trc_rccsd_wscratch_t%init, 8 bytes per element, host and device): b1, b2 and r are
! o^2 v^2, and f1 is max(o,v) o naux. Total 5 o^2 v^2 + o^4 + max(o,v) o naux doubles, which is
! about 425 MB + 16 MB at no = 25, nv = 130, naux = 630. A block above 2^31-1 elements is refused.
!
! Stale packs: init records ints%stamp. After ints%build runs again, every routine here refuses
! with a message, so re-init the scratch after ints%build. Failures go to ws%status and nothing
! is written. No MPI call: over several ranks, the first rank alone builds W.
#include "inc/trc_dc_index.inc"

module trc_rccsd_w
   use pic_types, only: dp, int32, int64
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_steps, only: rccsd_steps_gemm_flops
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
   public :: rccsd_w_woooo, rccsd_w_wvoov, rccsd_w_wvovo, rccsd_w_build, rccsd_w_flops

   type :: trc_rccsd_w_t
      !! Woooo, Wvoov and Wvovo on host and device, valid after the matching routine
      type(error_t) :: status  !! set by `init`: a refusal leaves its message here and the type empty
      integer :: no = 0
      integer :: nv = 0
      real(dp), allocatable :: woooo(:, :, :, :)  !! Woooo(k,l,i,j)
      real(dp), allocatable :: wvoov(:, :, :, :)  !! Wvoov(a,k,i,c)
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

contains

   subroutine w_init(this, no, nv)
      !! ---------------------------------------------------------------------
      !! the types
      !! ---------------------------------------------------------------------
      !! Zeroed W on host and device. A block above 2^31-1 elements (o^4 or o^2 v^2) is refused in `status`.
      class(trc_rccsd_w_t), intent(inout) :: this
      integer, intent(in) :: no, nv

      call this%release()
      call this%status%clear()
      if (no < 0 .or. nv < 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_w: negative orbital count")
         return
      end if
      if (elements(no, no, nv, nv) > int(huge(0_int32), int64) .or. elements(no, no, no, no) > int(huge(0_int32), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_w: a block has more than 2^31-1 elements")
         return
      end if
      if (.not. device_memory_fits(this%status, "trc_rccsd_w: Woooo, Wvoov and Wvovo (o "//to_string(no)//", v "// &
                                   to_string(nv)//")", &
                                   8_int64*(elements(no, no, no, no) + 2_int64*elements(no, no, nv, nv)))) return
      this%no = no
      this%nv = nv
      allocate (this%woooo(no, no, no, no), this%wvoov(nv, no, no, nv), this%wvovo(nv, no, nv, no))
      this%woooo = 0.0_dp
      this%wvoov = 0.0_dp
      this%wvovo = 0.0_dp
      !$acc enter data copyin(this%woooo, this%wvoov, this%wvovo)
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
      !$acc update device(this%woooo, this%wvoov, this%wvovo)
   end subroutine w_push

   subroutine w_pull(this)
      !! Device copy to host
      class(trc_rccsd_w_t), intent(inout) :: this

      if (.not. allocated(this%woooo)) return
      !$acc update self(this%woooo, this%wvoov, this%wvovo)
   end subroutine w_pull

   subroutine wscratch_init(this, ints)
      !! Allocates the work arrays for these integrals. Refusals go to `status`.
      class(trc_rccsd_wscratch_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints

      integer :: no, nv

      call this%release()
      call this%status%clear()
      if (.not. allocated(ints%ovov) .or. .not. allocated(ints%b_ov) .or. .not. allocated(ints%b_vv)) then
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
          .not. allocated(ints%ovov) .or. .not. allocated(ints%b_ov) .or. .not. allocated(ints%b_vv)) then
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
          size(ints%b_vv, kind=int64) /= elements(nv, nv, ints%naux, 1)) then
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
      if (inter%no /= ints%no .or. inter%nv /= ints%nv .or. &
          size(inter%tau, kind=int64) /= elements(ints%no, ints%no, ints%nv, ints%nv)) then
         call ws%status%set(ERROR_VALIDATION, "trc_rccsd_w: tau does not have the size (no, nv) says")
         return
      end if
      ok = .true.
   end function ready_tau

   subroutine rccsd_w_woooo(ints, amps, inter, w, ws, la)
      !! ---------------------------------------------------------------------
      !! the intermediates
      !! ---------------------------------------------------------------------
      !! Woooo(k,l,i,j) = (ki|lj) + sum_c ooov(k,i,l,c) t1(j,c) + sum_c ooov(l,j,k,c) t1(i,c)
      !!                  + sum_cd ovov(k,c,l,d) tau(i,j,c,d). The tau term is one GEMM with
      !! K = nv^2, after one base kernel. Needs rccsd_inter_build_tau at the current amplitudes.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_w_t), intent(inout) :: w
      type(trc_rccsd_wscratch_t), intent(inout) :: ws
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv

      call ws%status%clear()
      if (.not. ready(ints, amps, w, ws)) return
      if (.not. ready_tau(ints, inter, ws)) return
      no = ints%no
      nv = ints%nv
      call kernel_woooo_base(no, nv, ints%oooo, ints%ooov, amps%t1, w%woooo)
      ! akl into b2: Woooo runs before Wvoov and Wvovo, so no buffer of the scratch is live yet
      call kernel_pack_akl(no, nv, ints%ovov, ws%b2)
      call la%gemm("N", "T", no*no, no*no, nv*nv, 1.0_dp, ws%b2, no*no, inter%tau, no*no, 1.0_dp, w%woooo, no*no)
   end subroutine rccsd_w_woooo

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

      integer :: no, nv, nov

      call ws%status%clear()
      if (.not. ready(ints, amps, w, ws)) return
      no = ints%no
      nv = ints%nv
      nov = no*nv
      call stage_vovo(ints, amps, ws, la)
      call kernel_vovo_base(no, nv, ints%oovv, ws%r, w%wvovo)
      call kernel_pack_b3(no, nv, amps%t1, amps%t2, ws%b1)
      ! b2 is not read here: a2 goes there
      call kernel_pack_a2(no, nv, ints%ovov, ws%b2)
      call la%gemm("N", "N", nov, nov, nov, 1.0_dp, ws%b2, nov, ws%b1, nov, 0.0_dp, ws%r, nov)
      call kernel_acc_vovo(no, nv, ws%r, w%wvovo)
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
      !! Flops of one `rccsd_w_build`, 2 m n k of each of its GEMMs (the kernels are not counted):
      !!   Woooo  (o o, o o, v v)                        2 o^4 v^2
      !!   Wvoov  two (o v, o v, o v)                    4 (o v)^3
      !!          N1a, naux of (v, o, v)                 2 o v^2 naux
      !!          b_ov N1a^T (o v, v o, naux)            2 o^2 v^2 naux
      !!          ooov t1, o of (o v, v, o)              2 o^3 v^2
      !!   Wvovo  one (o v, o v, o v)                    2 (o v)^3
      !!          O1, naux of (o, o, v)                  2 o^2 v naux
      !!          O1 b_vv^T (o^2, v^2, naux)             2 o^2 v^2 naux
      !!          ooov t1, v of (o^2, v, o)              2 o^3 v^2
      integer, intent(in) :: no, nv, naux
      integer(int64) :: flops

      flops = rccsd_steps_gemm_flops(no*no, no*no, nv*nv) + 3_int64*rccsd_steps_gemm_flops(no*nv, no*nv, no*nv) + &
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

   subroutine kernel_pack_akl(no, nv, ovov, akl)
      !! ---------------------------------------------------------------------
      !! the kernels. Each takes its arrays as explicit-shape dummies and runs one
      !! `do concurrent` over ONE flattened index, whose body calls an item routine
      !! of this module. No `x%name` appears in any of them.
      !! ---------------------------------------------------------------------
      !! akl(k,l,c,d) = ovov(k,c,l,d)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp), intent(out) :: akl(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         akl(t) = akl_item(TRC_DC_INDEX(t), no, nv, ovov)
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

   pure function akl_item(t, no, nv, ovov) result(v)
      !! akl(k,l,c,d) = ovov(k,c,l,d), position t of (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp) :: v
      integer :: k, l, c, d

      call split4(t, no, no, nv, k, l, c, d)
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

end module trc_rccsd_w
