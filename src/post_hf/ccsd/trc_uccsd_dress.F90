!
! The T1 dressing of an open-shell (UHF reference) RI-CCSD amplitude update: the dressed three-index
! factors, the dressed Fock matrix, and what follows from them once the doubles' contraction X exists
! (the ring factor Ut, the one-particle intermediates and the T1 equation). Spin-generic: every
! routine here is called once per spin on that spin's data, with the other spin entering only through
! the Coulomb sum z.
!
! T1-DRESSED FACTORS. Per spin, with t(i,a) the singles, Lambda^p = 1 - t1^T and Lambda^h = 1 + t1
! (t1 the virtual-occupied block of an orbital-sized matrix), the dressed factor of an orbital pair is
! B~(p,q,P) = sum_rs Lambda^p(r,p) B(r,s,P) Lambda^h(s,q), (pq|rs)~ = sum_P B~(pq,P) B~(rs,P). Its blocks:
!
!     goo(i,k,P)  = sum_c b_ov(i,c,P) t(k,c)                     btoo = b_oo + goo   (B~ of (i,k))
!     B~(i,a)     = b_ov(i,a)                                     (unchanged)
!     B~(a,b)     = b_vv(a,b,P) - sum_k t(k,a) b_ov(k,b,P)        never stored whole: dressed per batch by its
!                                                                 consumers (trc_uccsd_ladder, trc_uccsd_update)
!     yT(i,a,P)   = sum_c t(i,c) b_vv(a,c,P)
!     btvo(i,a,P) = B~(a,i,P) = b_ov(i,a,P) + yT(i,a,P) - sum_k t(k,a) btoo(k,i,P)
!     gvo(k,a,P)  = sum_c B~(a,c,P) t(k,c) = yT(k,a,P) - sum_l t(l,a) goo(l,k,P)
!
! btvo is stored (i,a) like b_ov (i fastest), so that it combines with the doubles' X below.
!
! DRESSED FOCK. f~ = Lambda^p^T (diag(eps) + Delta) Lambda^h with Delta_rs = sum_kc t(k,c) [(rs|kc) - (rc|ks)],
! the Coulomb part summed over BOTH spins and the exchange over this one. In factor form, with
! z(P) = sum_kc t(k,c) b_ov(kc,P) per spin and Z = z_alpha + z_beta:
!
!     f~(k,c) = sum_P b_ov(kc,P) Z(P)  - sum_lP goo(k,l,P) b_ov(l,c,P)
!     f~(i,j) = sum_P btoo(ij,P) Z(P)  - sum_kP goo(i,k,P) btoo(k,j,P)               (+ eps_i delta_ij)
!     f~(a,b) = sum_P B~(ab,P) Z(P)    - sum_kP gvo(k,a,P) b_ov(k,b,P)               (+ eps_a delta_ab)
!     f~(a,i) = sum_P btvo(ia,P) Z(P)  - sum_kP gvo(k,a,P) btoo(k,i,P)               (+ (eps_a - eps_i) t(i,a))
!
! The eps terms in brackets are NOT held: the update is the Jacobi step t' = (residual without them)/D, which
! is t + R/D with the full residual R, and is how pyscf's update_amps writes it. The exchange part comes from
! (pk|kq)~ - Lambda(pk|kq) = sum_P [B~(p,k) - B(X_p, C_k)] B~(k,q): the bracket is goo for p occupied and gvo
! for p virtual. The reference Fock (exact integrals, the SCF's) is diag(eps); only the t1 part is fitted, as
! in pyscf's DF-UCCSD.
!
! AFTER X. trc_uccsd_update forms X(i,c,P) = sum_kd t2(i,k,c,d) b_ov(kd,P) + sum_KD t2ab b_ov(KD,P) (this
! spin's doubles against both spins' b_ov) into `x`, then `uccsd_dress_finish` makes
!
!     ut(i,a,P)    = btvo(i,a,P) + x(i,a,P)                       the ring factor: every Coulomb-type ring
!                                                                 term and <ab||ij>~ of the doubles is Ut Ut^T
!     fbar_vv(b,c) = f~(b,c) - sum_kP b_ov(k,c,P) x(k,b,P)        F_bc of the doubles
!     fbar_oo(k,j) = f~(k,j) + sum_cP b_ov(k,c,P) x(j,c,P)        F_kj of the doubles
!
! and `uccsd_dress_t1` adds the factor terms of the T1 equation and its denominator:
!
!     t1'(i,a) = [ f~(a,i) + sum_kc f~(k,c) t2(i,k,a,c) + sum_KC f~(K,C) t2ab(i,K,a,C)        (from the update)
!                + sum_cP B~(a,c,P) x(i,c,P) - sum_kP btoo(k,i,P) x(k,a,P) ] / (e_i - e_a)
!
! the B~(a,c) term as x b_vv^T - (x b_ov^T) t1, so the dressed b_vv is not needed here either.
!
! WORK, per spin (o, v this spin's active occupied and virtual counts, P the auxiliary functions), 8 bytes a
! double, host and device each: goo, btoo o^2 P; btvo, gvo, x, ut o v P; bovp (b_ov as (k,P,c), packed once
! by `init`) o v P; z P; the dressed Fock and the intermediates: bz_ov, fov, fvo 3 o v, foo, fbar_oo, m_oo
! 3 o^2, fvv, fbar_vv 2 v^2 (`uccsd_dress_bytes` counts exactly these, check_uccsd_run). Shared by the spins:
! pa, pb o P max(o, v) each, the (k,P,x) packs the Fock and T1 GEMMs need.
! In all about (2 o^2 + 5 o v) P per spin plus 2 o P max(o, v): small next to the amplitudes.
!
! RESIDENCY. Every array exists on the host AND on the device (`enter data` in `init`, `exit data` in
! `release`); the device copy is the one written, the host copies are never read. A kernel gets an array only
! as an explicit-shape dummy of a `kernel_*` routine.
#include "inc/trc_dc_index.inc"

module trc_uccsd_dress
   use pic_types, only: dp, int64
   use trc_uccsd_ints, only: trc_uccsd_ints_t, trc_uccsd_spin_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_rccsd_steps, only: rccsd_steps_gemm_flops
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use pic_strings, only: to_string
   implicit none
   private

   public :: trc_uccsd_dress_t, trc_uccsd_dspin_t, uccsd_dress_bytes
   public :: uccsd_dress_factors, uccsd_dress_fock, uccsd_dress_finish, uccsd_dress_t1

   type :: trc_uccsd_dspin_t
      !! The dressed factors, Fock matrix and intermediates of one spin (module header)
      integer :: no = 0
      integer :: nv = 0
      integer :: naux = 0
      integer(int64) :: flops = 0_int64
      !! 2 m n k of this spin's GEMMs here since the caller last zeroed it (the update does, per stage)
      real(dp), allocatable :: goo(:, :)      !! (o o, P) goo(i,k,P), i fastest
      real(dp), allocatable :: btoo(:, :)     !! (o o, P) B~(i,k,P)
      real(dp), allocatable :: btvo(:, :)     !! (o v, P) B~(a,i,P) at (i,a)
      real(dp), allocatable :: gvo(:, :)      !! (o v, P) gvo(k,a,P)
      real(dp), allocatable :: x(:, :)        !! (o v, P) the doubles' contraction X(i,a,P), written by the update
      real(dp), allocatable :: ut(:, :)       !! (o v, P) btvo + x
      real(dp), allocatable :: bovp(:)        !! (o P v) b_ov as (k,P,c), packed by `init`
      real(dp), allocatable :: z(:)           !! (P) sum_kc t(k,c) b_ov(kc,P)
      real(dp), allocatable :: bz_ov(:, :)    !! (o, v) sum_P b_ov(kc,P) Z(P)
      real(dp), allocatable :: fov(:, :)      !! (o, v) f~(k,c)
      real(dp), allocatable :: foo(:, :)      !! (o, o) f~(i,j) without eps
      real(dp), allocatable :: fvv(:, :)      !! (v, v) f~(a,b) without eps
      real(dp), allocatable :: fvo(:, :)      !! (o, v) f~(a,i) at (i,a), without (eps_a - eps_i) t(i,a)
      real(dp), allocatable :: fbar_oo(:, :)  !! (o, o) F_kj of the doubles, without eps
      real(dp), allocatable :: fbar_vv(:, :)  !! (v, v) F_bc of the doubles, without eps
      real(dp), allocatable :: m_oo(:, :)     !! (o, o) sum_cP x(i,c,P) b_ov(k,c,P), T1 scratch
   end type trc_uccsd_dspin_t

   type :: trc_uccsd_dress_t
      !! Both spins' dressing and the shared packs
      type(error_t) :: status  !! set by `init` (sizes, memory)
      type(trc_uccsd_dspin_t) :: spin(2)
      real(dp), allocatable :: ztot(:)  !! (P) z_alpha + z_beta
      real(dp), allocatable :: pa(:)    !! (o P max(o, v)) pack scratch, both spins
      real(dp), allocatable :: pb(:)    !! (o P max(o, v)) pack scratch, both spins
      integer :: stamp = 0              !! `ints%stamp` at `init`
   contains
      procedure :: init => dress_init
      procedure :: release => dress_release
   end type trc_uccsd_dress_t

contains

   pure function spin_bytes(no, nv, naux) result(n)
      !! Device bytes of one spin's arrays (module header, WORK)
      integer, intent(in) :: no, nv, naux
      integer(int64) :: n
      integer(int64) :: o, v, p

      o = no
      v = nv
      p = naux
      n = 8_int64*(2*o*o*p + 5*o*v*p + p + 3*o*v + 3*o*o + 2*v*v)
   end function spin_bytes

   pure function uccsd_dress_bytes(noa, nva, nob, nvb, naux) result(n)
      !! Device bytes `init` allocates for these sizes
      integer, intent(in) :: noa, nva, nob, nvb, naux
      integer(int64) :: n

      n = spin_bytes(noa, nva, naux) + spin_bytes(nob, nvb, naux) + 8_int64*naux + &
          16_int64*naux*max(int(noa, int64)*max(noa, nva), int(nob, int64)*max(nob, nvb))
   end function uccsd_dress_bytes

   subroutine dress_init(this, ints)
      !! The work arrays for built integrals, b_ov packed; `status` says why when they do not fit
      class(trc_uccsd_dress_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints

      integer :: s, npack

      call this%release()
      call this%status%clear()
      if (ints%stamp == 0) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_dress: init before the integrals were built")
         return
      end if
      associate (sa => ints%spin(UCCSD_ALPHA), sb => ints%spin(UCCSD_BETA))
         if (.not. device_memory_fits(this%status, "trc_uccsd_dress: the dressed factors (alpha o "//to_string(sa%no)// &
                                      " v "//to_string(sa%nv)//", beta o "//to_string(sb%no)//" v "//to_string(sb%nv)// &
                                      ", "//to_string(ints%naux)//" auxiliary functions)", &
                                      uccsd_dress_bytes(sa%no, sa%nv, sb%no, sb%nv, ints%naux))) return
         npack = max(sa%no*max(sa%no, sa%nv), sb%no*max(sb%no, sb%nv))*ints%naux
      end associate
      do s = 1, 2
         call spin_init(this%spin(s), ints%spin(s), ints%naux)
      end do
      allocate (this%ztot(ints%naux), this%pa(npack), this%pb(npack))
      this%ztot = 0.0_dp
      this%pa = 0.0_dp
      this%pb = 0.0_dp
      ! created, not copied: each is written on the device before it is read (the list at spin_init)
      !$acc enter data create(this%ztot, this%pa, this%pb)
      this%stamp = ints%stamp
   end subroutine dress_init

   subroutine spin_init(w, sp, naux)
      !! One spin's arrays, zeroed on both sides, and its packed b_ov
      type(trc_uccsd_dspin_t), intent(inout) :: w
      type(trc_uccsd_spin_t), intent(in) :: sp
      integer, intent(in) :: naux

      integer :: no, nv

      no = sp%no
      nv = sp%nv
      w%no = no
      w%nv = nv
      w%naux = naux
      allocate (w%goo(no*no, naux), w%btoo(no*no, naux), w%btvo(no*nv, naux), w%gvo(no*nv, naux))
      allocate (w%x(no*nv, naux), w%ut(no*nv, naux), w%bovp(no*naux*nv), w%z(naux), w%bz_ov(no, nv))
      allocate (w%fov(no, nv), w%foo(no, no), w%fvv(nv, nv), w%fvo(no, nv), w%fbar_oo(no, no), w%fbar_vv(nv, nv))
      allocate (w%m_oo(no, no))
      w%goo = 0.0_dp
      w%btoo = 0.0_dp
      w%btvo = 0.0_dp
      w%gvo = 0.0_dp
      w%x = 0.0_dp
      w%ut = 0.0_dp
      w%bovp = 0.0_dp
      w%z = 0.0_dp
      w%bz_ov = 0.0_dp
      w%fov = 0.0_dp
      w%foo = 0.0_dp
      w%fvv = 0.0_dp
      w%fvo = 0.0_dp
      w%fbar_oo = 0.0_dp
      w%fbar_vv = 0.0_dp
      w%m_oo = 0.0_dp
      ! Created, not copied: on the device every array is written before it is read, by a kernel that writes all of
      ! it or a GEMM / GEMV with beta 0 (bovp below; goo, btoo, gvo, btvo, z, ztot in uccsd_dress_factors; pa, pb,
      ! bz_ov, fov, foo, fvv, fvo in uccsd_dress_fock; x in the update's build_x; ut, fbar_vv, fbar_oo in
      ! uccsd_dress_finish; m_oo in uccsd_dress_t1). The host copies stay zeroed for the host build, which uses them.
      !$acc enter data create(w%goo, w%btoo, w%btvo, w%gvo, w%x, w%ut, w%bovp, w%z, w%bz_ov)
      !$acc enter data create(w%fov, w%foo, w%fvv, w%fvo, w%fbar_oo, w%fbar_vv, w%m_oo)
      call kernel_pack_kxp(no, nv, naux, sp%b_ov, w%bovp)
   end subroutine spin_init

   subroutine spin_release(w)
      !! Frees one spin's arrays, both copies
      type(trc_uccsd_dspin_t), intent(inout) :: w

      if (allocated(w%goo)) then
         !$acc exit data delete(w%goo, w%btoo, w%btvo, w%gvo, w%x, w%ut, w%bovp, w%z, w%bz_ov)
         !$acc exit data delete(w%fov, w%foo, w%fvv, w%fvo, w%fbar_oo, w%fbar_vv, w%m_oo)
         deallocate (w%goo, w%btoo, w%btvo, w%gvo, w%x, w%ut, w%bovp, w%z, w%bz_ov)
         deallocate (w%fov, w%foo, w%fvv, w%fvo, w%fbar_oo, w%fbar_vv, w%m_oo)
      end if
      w%no = 0
      w%nv = 0
      w%naux = 0
   end subroutine spin_release

   subroutine dress_release(this)
      !! Frees everything, both copies; safe on an empty type
      class(trc_uccsd_dress_t), intent(inout) :: this

      call spin_release(this%spin(1))
      call spin_release(this%spin(2))
      if (allocated(this%ztot)) then
         !$acc exit data delete(this%ztot, this%pa, this%pb)
         deallocate (this%ztot, this%pa, this%pb)
      end if
      this%stamp = 0
   end subroutine dress_release

   subroutine uccsd_dress_factors(d, ints, t1a, t1b, la)
      !! goo, btoo, btvo, gvo and z of both spins from the device singles, and Z = z_alpha + z_beta
      type(trc_uccsd_dress_t), intent(inout) :: d
      type(trc_uccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: t1a(ints%spin(UCCSD_ALPHA)%no, ints%spin(UCCSD_ALPHA)%nv)
      real(dp), intent(in) :: t1b(ints%spin(UCCSD_BETA)%no, ints%spin(UCCSD_BETA)%nv)
      type(trc_linalg_t), intent(in) :: la

      call spin_factors(d%spin(UCCSD_ALPHA), ints%spin(UCCSD_ALPHA), t1a, la)
      call spin_factors(d%spin(UCCSD_BETA), ints%spin(UCCSD_BETA), t1b, la)
      call kernel_add2(ints%naux, d%spin(UCCSD_ALPHA)%z, d%spin(UCCSD_BETA)%z, d%ztot)
   end subroutine uccsd_dress_factors

   subroutine spin_factors(w, sp, t1, la)
      !! The dressed factors of one spin (module header): four strided batches over P and two kernels
      type(trc_uccsd_dspin_t), intent(inout) :: w
      type(trc_uccsd_spin_t), intent(in) :: sp
      real(dp), intent(in) :: t1(sp%no, sp%nv)
      type(trc_linalg_t), intent(in) :: la

      type(trc_gemm_batch_t) :: g
      integer :: o, v, np

      o = sp%no
      v = sp%nv
      np = w%naux
      ! goo_P(i,k) = sum_c b_ov_P(i,c) t(k,c)
      g = trc_gemm_batch(o, o, v, np, lda=o, ldb=o, ldc=o, sa=int(o, int64)*v, sb=0_int64, sc=int(o, int64)*o, &
                         transb="T")
      call la%gemm_batched(g, sp%b_ov, t1, w%goo)
      w%flops = w%flops + rccsd_steps_gemm_flops(g%m, g%n, g%k, g%count)
      call kernel_add2(o*o*np, sp%b_oo, w%goo, w%btoo)
      ! yT_P(i,a) = sum_c t(i,c) b_vv_P(a,c), into gvo
      g = trc_gemm_batch(o, v, v, np, lda=o, ldb=v, ldc=o, sa=0_int64, sb=int(v, int64)*v, sc=int(o, int64)*v, &
                         transb="T")
      call la%gemm_batched(g, t1, sp%b_vv, w%gvo)
      w%flops = w%flops + rccsd_steps_gemm_flops(g%m, g%n, g%k, g%count)
      call kernel_add2(o*v*np, sp%b_ov, w%gvo, w%btvo)
      ! btvo_P(i,a) -= sum_k btoo_P(k,i) t(k,a);  gvo_P(k,a) -= sum_l goo_P(l,k) t(l,a)
      g = trc_gemm_batch(o, v, o, np, lda=o, ldb=o, ldc=o, sa=int(o, int64)*o, sb=0_int64, sc=int(o, int64)*v, &
                         transa="T")
      call la%gemm_batched(g, w%btoo, t1, w%btvo, alpha=-1.0_dp, beta=1.0_dp)
      w%flops = w%flops + rccsd_steps_gemm_flops(g%m, g%n, g%k, g%count)
      call la%gemm_batched(g, w%goo, t1, w%gvo, alpha=-1.0_dp, beta=1.0_dp)
      w%flops = w%flops + rccsd_steps_gemm_flops(g%m, g%n, g%k, g%count)
      call la%gemv("T", o*v, np, 1.0_dp, sp%b_ov, o*v, t1, 0.0_dp, w%z)
   end subroutine spin_factors

   subroutine uccsd_dress_fock(d, ints, t1a, t1b, la)
      !! The dressed Fock blocks of both spins (module header); `uccsd_dress_factors` first
      type(trc_uccsd_dress_t), intent(inout) :: d
      type(trc_uccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: t1a(ints%spin(UCCSD_ALPHA)%no, ints%spin(UCCSD_ALPHA)%nv)
      real(dp), intent(in) :: t1b(ints%spin(UCCSD_BETA)%no, ints%spin(UCCSD_BETA)%nv)
      type(trc_linalg_t), intent(in) :: la

      call spin_fock(d%spin(UCCSD_ALPHA), ints%spin(UCCSD_ALPHA), t1a, d%ztot, d%pa, d%pb, la)
      call spin_fock(d%spin(UCCSD_BETA), ints%spin(UCCSD_BETA), t1b, d%ztot, d%pa, d%pb, la)
   end subroutine uccsd_dress_fock

   subroutine spin_fock(w, sp, t1, ztot, pa, pb, la)
      !! f~ of one spin: Coulomb by GEMVs against Z, exchange by GEMMs over the packed (k,P) index
      type(trc_uccsd_dspin_t), intent(inout) :: w
      type(trc_uccsd_spin_t), intent(in) :: sp
      real(dp), intent(in) :: t1(sp%no, sp%nv)
      real(dp), intent(in) :: ztot(*)
      real(dp), intent(inout) :: pa(*), pb(*)
      type(trc_linalg_t), intent(in) :: la

      integer :: o, v, np

      o = sp%no
      v = sp%nv
      np = w%naux
      ! pa = btoo as (k,P,j), pb = gvo as (k,P,a)
      call kernel_pack_kxp(o, o, np, w%btoo, pa)
      call kernel_pack_kxp(o, v, np, w%gvo, pb)
      ! f~(k,c) = (b_ov Z)(k,c) - goo(k;(l,P)) b_ov((l,P);c)
      call la%gemv("N", o*v, np, 1.0_dp, sp%b_ov, o*v, ztot, 0.0_dp, w%bz_ov)
      call kernel_copy(o*v, w%bz_ov, w%fov)
      call la%gemm("N", "N", o, v, o*np, -1.0_dp, w%goo, o, w%bovp, o*np, 1.0_dp, w%fov, o)
      w%flops = w%flops + rccsd_steps_gemm_flops(o, v, o*np)
      ! f~(i,j) = (btoo Z)(i,j) - goo(i;(k,P)) btoo((k,P);j)
      call la%gemv("N", o*o, np, 1.0_dp, w%btoo, o*o, ztot, 0.0_dp, w%foo)
      call la%gemm("N", "N", o, o, o*np, -1.0_dp, w%goo, o, pa, o*np, 1.0_dp, w%foo, o)
      w%flops = w%flops + rccsd_steps_gemm_flops(o, o, o*np)
      ! f~(a,b) = (b_vv Z)(a,b) - sum_k t(k,a) (b_ov Z)(k,b) - gvo((k,P);a)^T b_ov((k,P);b)
      call la%gemv("N", v*v, np, 1.0_dp, sp%b_vv, v*v, ztot, 0.0_dp, w%fvv)
      call la%gemm("T", "N", v, v, o, -1.0_dp, t1, o, w%bz_ov, o, 1.0_dp, w%fvv, v)
      w%flops = w%flops + rccsd_steps_gemm_flops(v, v, o)
      call la%gemm("T", "N", v, v, o*np, -1.0_dp, pb, o*np, w%bovp, o*np, 1.0_dp, w%fvv, v)
      w%flops = w%flops + rccsd_steps_gemm_flops(v, v, o*np)
      ! f~(a,i) at (i,a) = (btvo Z)(i,a) - btoo((k,P);i)^T gvo((k,P);a)
      call la%gemv("N", o*v, np, 1.0_dp, w%btvo, o*v, ztot, 0.0_dp, w%fvo)
      call la%gemm("T", "N", o, v, o*np, -1.0_dp, pa, o*np, pb, o*np, 1.0_dp, w%fvo, o)
      w%flops = w%flops + rccsd_steps_gemm_flops(o, v, o*np)
   end subroutine spin_fock

   subroutine uccsd_dress_finish(d, ints, la)
      !! ut, fbar_vv and fbar_oo of both spins, once the update has written x
      type(trc_uccsd_dress_t), intent(inout) :: d
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_linalg_t), intent(in) :: la

      integer :: s, o, v, np

      do s = 1, 2
         associate (w => d%spin(s), sp => ints%spin(s))
            o = sp%no
            v = sp%nv
            np = w%naux
            call kernel_add2(o*v*np, w%btvo, w%x, w%ut)
            ! fbar_vv(b,c) = f~(b,c) - x((k,P);b)^T b_ov((k,P);c)
            call kernel_pack_kxp(o, v, np, w%x, d%pb)
            call kernel_copy(v*v, w%fvv, w%fbar_vv)
            call la%gemm("T", "N", v, v, o*np, -1.0_dp, d%pb, o*np, w%bovp, o*np, 1.0_dp, w%fbar_vv, v)
            w%flops = w%flops + rccsd_steps_gemm_flops(v, v, o*np)
            ! fbar_oo(k,j) = f~(k,j) + b_ov(k;(c,P)) x(j;(c,P))^T
            call kernel_copy(o*o, w%foo, w%fbar_oo)
            call la%gemm("N", "T", o, o, v*np, 1.0_dp, sp%b_ov, o, w%x, o, 1.0_dp, w%fbar_oo, o)
            w%flops = w%flops + rccsd_steps_gemm_flops(o, o, v*np)
         end associate
      end do
   end subroutine uccsd_dress_finish

   subroutine uccsd_dress_t1(d, ints, s, t1, t1n, la)
      !! Spin s: t1n += the factor terms of the T1 equation, then t1n /= e_i - e_a. On entry t1n holds f~(a,i) and
      !! the f~(k,c) t2 terms (trc_uccsd_update); `t1` is this spin's singles, read for the B~(a,c) term
      type(trc_uccsd_dress_t), intent(inout) :: d
      type(trc_uccsd_ints_t), intent(in) :: ints
      integer, intent(in) :: s
      real(dp), intent(in) :: t1(ints%spin(s)%no, ints%spin(s)%nv)
      real(dp), intent(inout) :: t1n(ints%spin(s)%no, ints%spin(s)%nv)
      type(trc_linalg_t), intent(in) :: la

      integer :: o, v, np

      associate (w => d%spin(s), sp => ints%spin(s))
         o = sp%no
         v = sp%nv
         np = w%naux
         ! + sum_cP b_vv(a,c,P) x(i,c,P) - sum_k [sum_cP x(i,c,P) b_ov(k,c,P)] t(k,a)
         call la%gemm("N", "T", o, v, v*np, 1.0_dp, w%x, o, sp%b_vv, v, 1.0_dp, t1n, o)
         w%flops = w%flops + rccsd_steps_gemm_flops(o, v, v*np)
         call la%gemm("N", "T", o, o, v*np, 1.0_dp, w%x, o, sp%b_ov, o, 0.0_dp, w%m_oo, o)
         w%flops = w%flops + rccsd_steps_gemm_flops(o, o, v*np)
         call la%gemm("N", "N", o, v, o, -1.0_dp, w%m_oo, o, t1, o, 1.0_dp, t1n, o)
         w%flops = w%flops + rccsd_steps_gemm_flops(o, v, o)
         ! - sum_kP btoo(k,i,P) x(k,a,P), both packed as (k,P,x)
         call kernel_pack_kxp(o, o, np, w%btoo, d%pa)
         call kernel_pack_kxp(o, v, np, w%x, d%pb)
         call la%gemm("T", "N", o, v, o*np, -1.0_dp, d%pa, o*np, d%pb, o*np, 1.0_dp, t1n, o)
         w%flops = w%flops + rccsd_steps_gemm_flops(o, v, o*np)
         call kernel_denominator_t1(o, v, sp%eps_o, sp%eps_v, t1n)
      end associate
   end subroutine uccsd_dress_t1

   subroutine kernel_add2(n, a, b, c)
      !! ---------------------------------------------------------------------
      !! the kernels: explicit-shape dummies, one `do concurrent` over ONE flattened
      !! index whose body calls an item routine of this module or an intrinsic
      !! ---------------------------------------------------------------------
      !! c = a + b
      integer, intent(in) :: n
      real(dp), intent(in) :: a(n), b(n)
      real(dp), intent(out) :: c(n)
      integer :: t

      do concurrent(t=1:n)
         c(t) = a(t) + b(t)
      end do
   end subroutine kernel_add2

   subroutine kernel_copy(n, a, c)
      !! c = a
      integer, intent(in) :: n
      real(dp), intent(in) :: a(n)
      real(dp), intent(out) :: c(n)
      integer :: t

      do concurrent(t=1:n)
         c(t) = a(t)
      end do
   end subroutine kernel_copy

   subroutine kernel_pack_kxp(no, nx, naux, src, dst)
      !! dst(k,P,x) = src(k,x,P)
      integer, intent(in) :: no, nx, naux
      real(dp), intent(in) :: src(no*nx*naux)
      real(dp), intent(out) :: dst(no*naux*nx)
      integer :: t

      do concurrent(t=1:no*naux*nx)
         dst(t) = src(kxp_source(TRC_DC_INDEX(t), no, nx, naux))
      end do
   end subroutine kernel_pack_kxp

   subroutine kernel_denominator_t1(no, nv, eps_o, eps_v, t1n)
      !! t1n(i,a) /= e_i - e_a
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      real(dp), intent(inout) :: t1n(no*nv)
      integer :: t

      do concurrent(t=1:no*nv)
         t1n(t) = t1n(t)/denominator1(TRC_DC_INDEX(t), no, nv, eps_o, eps_v)
      end do
   end subroutine kernel_denominator_t1

   pure function kxp_source(t, no, nx, naux) result(s)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies
      !! ---------------------------------------------------------------------
      !! The position in src(k,x,P) of dst position t of (no[k], naux[P], nx[x])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nx, naux
      integer :: s
      integer :: k, p, x, q

      q = t - 1
      k = mod(q, no)
      q = q/no
      p = mod(q, naux)
      x = q/naux
      s = k + no*(x + nx*p) + 1
   end function kxp_source

   pure function denominator1(t, no, nv, eps_o, eps_v) result(d)
      !! e_i - e_a at position t of (no, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      real(dp) :: d

      d = eps_o(mod(t - 1, no) + 1) - eps_v((t - 1)/no + 1)
   end function denominator1

end module trc_uccsd_dress
