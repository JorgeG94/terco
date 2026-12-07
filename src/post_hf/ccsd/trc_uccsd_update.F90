!
! The amplitude update of an open-shell (UHF reference) RI-CCSD calculation, (t1', t2') = update(t1, t2), for
! canonical UHF orbitals, as ONE Jacobi step: t' = t + R/D with R the CCSD residual, which is pyscf's
! uccsd.update_amps (checked against it, test/check_uccsd_run.F90).
!
! FORMULATION: T1-DRESSED FACTORS. t1 is folded into the three-index factors once per iteration
! (trc_uccsd_dress: B~ = Lambda^p B Lambda^h per spin, the dressed Fock f~), after which the doubles
! equations have the shape of CCD with dressed integrals <pq||rs>~ (from B~) and the undressed <kl||cd>
! (the ov factors do not change). In spin orbitals (sums over all spin orbitals; P(ij) X = X - X(i<->j)):
!
!   R_i^a  = f~_ai + sum_kc f~_kc t_ik^ac + 1/2 sum_kcd <ak||cd>~ t_ik^cd - 1/2 sum_klc <kl||ic>~ t_kl^ac
!   R_ij^ab = <ab||ij>~ + P(ab) sum_c F_bc t_ij^ac - P(ij) sum_k F_kj t_ik^ab + 1/2 sum_cd <ab||cd>~ t_ij^cd
!           + 1/2 sum_kl W_klij t_kl^ab + P(ij) P(ab) sum_kc W_kbcj t_ik^ac
!   F_bc = f~_bc - 1/2 sum_kld <kl||cd> t_kl^bd       F_kj = f~_kj + 1/2 sum_lcd <kl||cd> t_jl^cd
!   W_klij = <kl||ij>~ + 1/2 sum_cd <kl||cd> t_ij^cd    W_kbcj = <kb||cj>~ - 1/2 sum_ld <kl||cd> t_jl^db
!
! (W_kbcj's quadratic sign is the one that reproduces pyscf; with +1/2 every t2 block is off by 2e-3 on NH2).
!
! SPIN BLOCKS in the factor form actually computed (lower case alpha, upper case beta; same-spin written for
! alpha, beta is the same code with the spins swapped). With the doubles' contraction of b_ov
!
!     X(i,c,P) = sum_kd t2aa(i,k,c,d) b_ov(kd,P) + sum_KD t2ab(i,K,c,D) b_ov(KD,P)        (X of beta alike)
!
! and Ut = btvo + X (trc_uccsd_dress), every Coulomb-type ring term and <ab||ij>~ collapse into Ut Ut^T, the
! quadratic ring parts with them (the symmetric part of btvo X^T + X btvo^T + X X^T is what P(ij)P(ab) keeps).
! The matrices below are pairs of (occupied, virtual) indices, ((i,a),(k,c)) and so on:
!
!     Pt((i,a),(k,c))  = t2aa(i,k,a,c)          Pab((i,a),(K,C)) = t2ab(i,K,a,C)
!     Pov((k,c),(l,d)) = (kd|lc)                Ox((k,c),(j,b))  = (kj|bc)~ = sum_P btoo(kj,P) B~(bc,P)
!     A3((J,a),(k,C)) = t2ab(k,J,a,C)           A4((i,B),(K,c)) = t2ab(i,K,c,B)
!     Pab1((k,C),(L,d)) = (kd|LC)               Oab((k,C),(i,B)) = (ki|BC)~     Oba((K,c),(J,a)) = (KJ|ac)~
!
! (Pt and Pov are symmetric matrices.) Each same-spin block is accumulated into z and antisymmetrised once,
! R = z - z(j,i,a,b) - z(i,j,b,a) + z(j,i,b,a), so every term enters z with the factor that makes its P(ij)P(ab)
! image right (1/4 for a term already antisymmetric in both pairs, 1/2 in one):
!
!   aa ring:   z(i,j,a,b) += S(ia,jb),  S = 1/2 Ut Ut^T + Pt Wx - 1/2 Pab Q,
!              Wx = -Ox - 1/2 Pov Pt,   Q((K,C),(j,b)) = Pov_beta Pab^T              (beta: Pab^T for Pab)
!   aa others: z += 1/4 Wo(kl;ij)^T t2(kl;ab), Wo = (ki|lj)~ + 1/2 sum_cd (kc|ld) t2(i,j,c,d)
!              z += 1/2 sum_c t2(i,j,a,c) Fbar(b,c) - 1/2 sum_k t2(i,k,a,b) Fbar(k,j)
!              z += the same-spin ladder at i < j, a < b only (trc_uccsd_ladder)
!   ab:        R(i,J,a,B) = S_ab(ia,JB) + E3(Ja,iB) + E4(iB,Ja) + Wo_ab^T t2ab + the mixed ladder
!                         + sum_c Fbar_a(a,c) t2ab(iJcB) + sum_C Fbar_b(B,C) t2ab(iJaC)
!                         - sum_k Fbar_a(k,i) t2ab(kJaB) - sum_K Fbar_b(K,J) t2ab(iKaB)
!              S_ab = Ut_a Ut_b^T - Ox_a^T Pab - Pt_a (Pov_a Pab) - Pab Ox_b - (Pov_b Pab^T)^T Pt_b
!              E3 = A3 (-Oab + Pab1 A4^T),   E4 = -A4 Oba
!              Wo_ab(kL,iJ) = (ki|LJ)~ + sum_cD (kc|LD) t2ab(i,J,c,D)
!   T1 (trc_uccsd_dress): R_ia = f~_ai + Pt f~_ov + Pab f~_OV + sum_cP B~(a,c,P) X(i,c,P) - sum_kP btoo(k,i,P) X(k,a,P)
!
! with the Fbar of trc_uccsd_dress. Every eps-diagonal part of f~ and F is left out on both sides of the step, so
! t1' = R'/(e_i - e_a) and t2' = R'/(e_i + e_j - e_a - e_b) (pyscf's form; module trc_uccsd_dress). The
! derivation was checked term by term against a spin-orbital implementation (test/uccsd_oracle.F90) and that
! against pyscf.
!
! COST, o^3 v^3 GEMMs per iteration (m = n = k = o v of the blocks they read): the same-spin rings 4 each, the
! mixed rings 9 (Wx, Q1, Q2 and Ox are recomputed where the next ring needs them rather than kept: one fewer
! o^2 v^2 buffer), and the dressed oovv blocks (o^2 v^2 naux each, six). The ladders (trc_uccsd_ladder) are the
! o^2 v^4 part.
!
! BUFFERS. The update owns FOUR o^2 v^2 work buffers s1..s4 of `nbig` doubles, lent in turn to every stage:
! the packs of t2 and of the ovov blocks, the dressed oovv blocks and their t1 correction, the ring matrices,
! and s1 as the same-spin ladder's packed accumulator. No intermediate owns one; the doubles' accumulators are
! `newamps`'s own t2 blocks. nbig = max over the shapes that pass through them:
!     (oa va)^2, (ob vb)^2, (oa vb)^2, (ob va)^2, oa ob va vb, and the dressed-oovv corrections oa^3 va,
!     ob^3 vb, oa^2 ob vb, ob^2 oa va
! plus two o^4 buffers (nwo = max(oa, ob)^4) for Wo, the dressing (trc_uccsd_dress) and the ladder's blocks.
! `uccsd_update_bytes` is their sum.
!
! RESIDENCY. Every array here exists on the host AND on the device (`enter data` in `init`, `exit data` in
! `release`); the device copy is the one written. `step` reads `amps` and writes `newamps`, both on the device
! (it never writes `amps`; `newamps` must not be `amps`). A kernel gets an array only as an explicit-shape dummy.
!
! STALE. `init` records `ints%stamp`; `step` refuses (status, nothing written) after `ints%build` ran again.
#include "inc/trc_dc_index.inc"

module trc_uccsd_update
   use pic_types, only: dp, int64
   use pic_timer, only: timer_type
   use trc_uccsd_ints, only: trc_uccsd_ints_t, trc_uccsd_spin_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_uccsd_inter, only: trc_uccsd_amps_t
   use trc_uccsd_dress, only: trc_uccsd_dress_t, trc_uccsd_dspin_t, uccsd_dress_bytes, uccsd_dress_factors, &
                              uccsd_dress_fock, uccsd_dress_finish, uccsd_dress_t1
   use trc_uccsd_ladder, only: trc_uccsd_ladder_t, uccsd_ladder_bytes, uccsd_ladder_same, uccsd_ladder_mixed
   use trc_rccsd_steps, only: rccsd_steps_open, rccsd_steps_close, rccsd_steps_gemm_flops
   use trc_step_table, only: step_table_t
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use pic_strings, only: to_string
   implicit none
   private

   integer, parameter, public :: UCCSD_ST_DRESS = 1    !! the dressed factors and the dressed Fock matrix
   integer, parameter, public :: UCCSD_ST_T1 = 2       !! X, Ut, the one-particle intermediates and the T1 equation
   integer, parameter, public :: UCCSD_ST_RING = 3     !! the ring terms of the three doubles blocks (and <ab||ij>~)
   integer, parameter, public :: UCCSD_ST_T2 = 4       !! Wo, the Fbar terms and the denominators
   integer, parameter, public :: UCCSD_ST_LADDER = 5   !! the three ladders
   integer, parameter, public :: UCCSD_ST_DIIS = 6     !! the step measure, the history and the extrapolation
   integer, parameter, public :: UCCSD_ST_ENERGY = 7   !! the energy of the new amplitudes
   integer, parameter, public :: UCCSD_NSTEP = 7
   character(len=24), parameter, public :: UCCSD_STEP_NAME(UCCSD_NSTEP) = [character(len=24) :: &
      "dressing, Fock", "X, T1 equation", "T2 ring terms", "T2 other terms", "ladders", "DIIS", "energy"]

   public :: trc_uccsd_update_t, uccsd_update_bytes

   type :: trc_uccsd_update_t
      !! The work of the update (module header, BUFFERS)
      type(error_t) :: status  !! set by `init` and by a refused `step`
      integer :: stamp = 0
      integer :: nbig = 0      !! doubles in each of s1..s4
      integer :: nwo = 0       !! doubles in each of wo1, wo2
      type(trc_uccsd_dress_t) :: dr
      type(trc_uccsd_ladder_t) :: lad
      integer(int64) :: flops = 0_int64
      !! 2 m n k of this module's GEMMs since `step` last zeroed it: the count of the stage that is open
      real(dp), allocatable :: s1(:), s2(:), s3(:), s4(:)
      real(dp), allocatable :: wo1(:), wo2(:)
   contains
      procedure :: init => update_init
      procedure :: release => update_release
      procedure :: step => update_step
   end type trc_uccsd_update_t

contains

   pure function big_size(oa, va, ob, vb) result(n)
      !! nbig of the module header, as a 64-bit count
      integer, intent(in) :: oa, va, ob, vb
      integer(int64) :: n
      integer(int64) :: a, b, x, y

      a = oa
      b = ob
      x = va
      y = vb
      n = max((a*x)**2, (b*y)**2, (a*y)**2, (b*x)**2, a*b*x*y, a**3*x, b**3*y, a*a*b*y, b*b*a*x)
   end function big_size

   pure function uccsd_update_bytes(noa, nva, nob, nvb, naux, nch) result(n)
      !! Device bytes of the update's work at ladder chunk `nch`: four nbig buffers, two o^4, the dressing, the ladder
      integer, intent(in) :: noa, nva, nob, nvb, naux, nch
      integer(int64) :: n

      n = 32_int64*big_size(noa, nva, nob, nvb) + 16_int64*int(max(noa, nob), int64)**4 + &
          uccsd_dress_bytes(noa, nva, nob, nvb, naux) + uccsd_ladder_bytes(noa, nva, nob, nvb, naux, nch)
   end function uccsd_update_bytes

   subroutine update_init(this, ints, chunk, budget)
      !! The work for built integrals; `chunk` and `budget` go to the ladder (trc_uccsd_ladder). A refusal (sizes,
      !! memory) is in `status` with nothing allocated
      class(trc_uccsd_update_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints
      integer, intent(in) :: chunk
      integer(int64), intent(in) :: budget

      integer :: oa, va, ob, vb
      integer(int64) :: nbig, nwo

      call this%release()
      call this%status%clear()
      if (ints%stamp == 0) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_update: init before the integrals were built")
         return
      end if
      oa = ints%spin(UCCSD_ALPHA)%no
      va = ints%spin(UCCSD_ALPHA)%nv
      ob = ints%spin(UCCSD_BETA)%no
      vb = ints%spin(UCCSD_BETA)%nv
      nbig = big_size(oa, va, ob, vb)
      nwo = int(max(oa, ob), int64)**4
      if (nbig > int(huge(0), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_update: an o^2 v^2 block of "//to_string(nbig)// &
                              " elements exceeds 2^31-1")
         return
      end if
      ! nbig bounds o^4 only when v >= o; the Wo buffers and kernel_perm_wo's flat index are o^4 on their own
      if (nwo > int(huge(0), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_update: an o^4 block of "//to_string(nwo)// &
                              " elements (o = "//to_string(max(oa, ob))//") exceeds 2^31-1")
         return
      end if
      if (.not. device_memory_fits(this%status, "trc_uccsd_update: the update's work buffers (4 x "// &
                                   to_string(nbig)//" doubles)", 32_int64*nbig + 16_int64*nwo)) return
      allocate (this%s1(nbig), this%s2(nbig), this%s3(nbig), this%s4(nbig), this%wo1(nwo), this%wo2(nwo))
      this%s1 = 0.0_dp
      this%s2 = 0.0_dp
      this%s3 = 0.0_dp
      this%s4 = 0.0_dp
      this%wo1 = 0.0_dp
      this%wo2 = 0.0_dp
      !$acc enter data create(this%s1, this%s2, this%s3, this%s4, this%wo1, this%wo2)
      this%nbig = int(nbig)
      this%nwo = int(nwo)
      call this%dr%init(ints)
      if (this%dr%status%has_error()) then
         call this%status%set(ERROR_VALIDATION, this%dr%status%get_message())
         call this%release()
         return
      end if
      call this%lad%init(ints, chunk, budget)
      if (this%lad%status%has_error()) then
         call this%status%set(ERROR_VALIDATION, this%lad%status%get_message())
         call this%release()
         return
      end if
      this%stamp = ints%stamp
   end subroutine update_init

   subroutine update_release(this)
      !! Frees everything, both copies; safe on an empty type
      class(trc_uccsd_update_t), intent(inout) :: this

      if (allocated(this%s1)) then
         !$acc exit data delete(this%s1, this%s2, this%s3, this%s4, this%wo1, this%wo2)
         deallocate (this%s1, this%s2, this%s3, this%s4, this%wo1, this%wo2)
      end if
      call this%dr%release()
      call this%lad%release()
      this%nbig = 0
      this%nwo = 0
      this%stamp = 0
   end subroutine update_release

   function step_ready(this, ints, amps, newamps) result(ok)
      !! The work, the integrals and both amplitude sets belong together; else `status` says why
      type(trc_uccsd_update_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps, newamps
      logical :: ok

      ok = .false.
      if (this%stamp == 0) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_update: step before init")
      else if (ints%stamp /= this%stamp) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_update: the integrals were rebuilt after init; re-init")
      else if (.not. allocated(amps%t1a) .or. .not. allocated(newamps%t1a)) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_update: the amplitudes are not initialised")
      else if (amps%noa /= ints%spin(1)%no .or. amps%nva /= ints%spin(1)%nv .or. amps%nob /= ints%spin(2)%no .or. &
               amps%nvb /= ints%spin(2)%nv .or. newamps%noa /= amps%noa .or. newamps%nva /= amps%nva .or. &
               newamps%nob /= amps%nob .or. newamps%nvb /= amps%nvb) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_update: amplitudes and integrals differ in their orbital counts")
      else
         ok = .true.
      end if
   end function step_ready

   subroutine update_step(this, ints, amps, newamps, la, stab)
      !! newamps = the Jacobi step from amps (module header); every stage timed in `stab` when present
      class(trc_uccsd_update_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      type(trc_uccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab

      type(timer_type) :: tc
      integer :: oa, va, ob, vb, np

      call this%status%clear()
      if (.not. step_ready(this, ints, amps, newamps)) return
      oa = amps%noa
      va = amps%nva
      ob = amps%nob
      vb = amps%nvb
      np = ints%naux

      call stage_open(this, stab, la, UCCSD_ST_DRESS, tc)
      call uccsd_dress_factors(this%dr, ints, amps%t1a, amps%t1b, la)
      call uccsd_dress_fock(this%dr, ints, amps%t1a, amps%t1b, la)
      call rccsd_steps_close(stab, la, UCCSD_ST_DRESS, tc, stage_flops(this))

      call stage_open(this, stab, la, UCCSD_ST_T1, tc)
      call build_x(this, ints, amps, newamps, la)
      call uccsd_dress_finish(this%dr, ints, la)
      call uccsd_dress_t1(this%dr, ints, UCCSD_ALPHA, amps%t1a, newamps%t1a, la)
      call uccsd_dress_t1(this%dr, ints, UCCSD_BETA, amps%t1b, newamps%t1b, la)
      call rccsd_steps_close(stab, la, UCCSD_ST_T1, tc, stage_flops(this))

      call stage_open(this, stab, la, UCCSD_ST_RING, tc)
      call kernel_zero(oa*oa*va*va, newamps%t2aa)
      call kernel_zero(ob*ob*vb*vb, newamps%t2bb)
      call kernel_zero(oa*ob*va*vb, newamps%t2ab)
      call ring_same(this, ints, UCCSD_ALPHA, amps%t1a, amps%t2aa, amps%t2ab, newamps%t2aa, la)
      call ring_same(this, ints, UCCSD_BETA, amps%t1b, amps%t2bb, amps%t2ab, newamps%t2bb, la)
      call ring_mixed(this, ints, amps, newamps%t2ab, la)
      call rccsd_steps_close(stab, la, UCCSD_ST_RING, tc, stage_flops(this))

      call stage_open(this, stab, la, UCCSD_ST_T2, tc)
      call other_same(this, ints, UCCSD_ALPHA, amps%t2aa, newamps%t2aa, la)
      call other_same(this, ints, UCCSD_BETA, amps%t2bb, newamps%t2bb, la)
      call other_mixed(this, ints, amps%t2ab, newamps%t2ab, la)
      call rccsd_steps_close(stab, la, UCCSD_ST_T2, tc, stage_flops(this))

      call rccsd_steps_open(stab, la, UCCSD_ST_LADDER, tc)
      this%lad%flops = 0_int64
      call uccsd_ladder_same(this%lad, ints%spin(UCCSD_ALPHA), amps%t1a, amps%t2aa, this%s1, newamps%t2aa, la)
      call uccsd_ladder_same(this%lad, ints%spin(UCCSD_BETA), amps%t1b, amps%t2bb, this%s1, newamps%t2bb, la)
      call uccsd_ladder_mixed(this%lad, ints, amps%t1a, amps%t1b, amps%t2ab, newamps%t2ab, la)
      call rccsd_steps_close(stab, la, UCCSD_ST_LADDER, tc, this%lad%flops)

      call rccsd_steps_open(stab, la, UCCSD_ST_T2, tc)
      associate (sa => ints%spin(UCCSD_ALPHA), sb => ints%spin(UCCSD_BETA))
         call kernel_final_same(oa, va, sa%eps_o, sa%eps_v, newamps%t2aa)
         call kernel_final_same(ob, vb, sb%eps_o, sb%eps_v, newamps%t2bb)
         call kernel_final_mixed(oa, ob, va, vb, sa%eps_o, sa%eps_v, sb%eps_o, sb%eps_v, newamps%t2ab)
      end associate
      call rccsd_steps_close(stab, la, UCCSD_ST_T2, tc)
   end subroutine update_step

   subroutine stage_open(this, stab, la, k, tc)
      !! Opens step `k` with the GEMM counts of this module and of the dressing at zero, so that `stage_flops` at the
      !! close is the count of that stage alone
      type(trc_uccsd_update_t), intent(inout) :: this
      type(step_table_t), intent(inout), optional :: stab
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: k
      type(timer_type), intent(out) :: tc

      this%flops = 0_int64
      this%dr%spin(:)%flops = 0_int64
      call rccsd_steps_open(stab, la, k, tc)
   end subroutine stage_open

   pure function stage_flops(this) result(flops)
      !! 2 m n k of the GEMMs since `stage_open`: this module's and both spins' dressing (the kernels, the packs and
      !! the GEMVs are not counted, as in the restricted table)
      type(trc_uccsd_update_t), intent(in) :: this
      integer(int64) :: flops

      flops = this%flops + sum(this%dr%spin(:)%flops)
   end function stage_flops

   subroutine build_x(this, ints, amps, newamps, la)
      !! X of both spins from the packed doubles, and the f~(k,c) t2 terms of the T1 equation on top of f~(a,i)
      type(trc_uccsd_update_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      type(trc_uccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la

      integer :: oa, va, ob, vb, np, na, nb

      oa = amps%noa
      va = amps%nva
      ob = amps%nob
      vb = amps%nvb
      np = ints%naux
      na = oa*va
      nb = ob*vb
      associate (wa => this%dr%spin(UCCSD_ALPHA), wb => this%dr%spin(UCCSD_BETA), &
                 sa => ints%spin(UCCSD_ALPHA), sb => ints%spin(UCCSD_BETA))
         call kernel_copy(na, wa%fvo, newamps%t1a)
         call kernel_copy(nb, wb%fvo, newamps%t1b)
         call kernel_pack_pt(oa, va, amps%t2aa, this%s1)
         call la%gemm("N", "N", na, np, na, 1.0_dp, this%s1, na, sa%b_ov, na, 0.0_dp, wa%x, na)
         this%flops = this%flops + rccsd_steps_gemm_flops(na, np, na)
         call la%gemv("N", na, na, 1.0_dp, this%s1, na, wa%fov, 1.0_dp, newamps%t1a)
         call kernel_pack_pt(ob, vb, amps%t2bb, this%s1)
         call la%gemm("N", "N", nb, np, nb, 1.0_dp, this%s1, nb, sb%b_ov, nb, 0.0_dp, wb%x, nb)
         this%flops = this%flops + rccsd_steps_gemm_flops(nb, np, nb)
         call la%gemv("N", nb, nb, 1.0_dp, this%s1, nb, wb%fov, 1.0_dp, newamps%t1b)
         call kernel_pack_pab(oa, ob, va, vb, amps%t2ab, this%s1)
         call la%gemm("N", "N", na, np, nb, 1.0_dp, this%s1, na, sb%b_ov, nb, 1.0_dp, wa%x, na)
         this%flops = this%flops + rccsd_steps_gemm_flops(na, np, nb)
         call la%gemm("T", "N", nb, np, na, 1.0_dp, this%s1, na, sa%b_ov, na, 1.0_dp, wb%x, nb)
         this%flops = this%flops + rccsd_steps_gemm_flops(nb, np, na)
         call la%gemv("N", na, nb, 1.0_dp, this%s1, na, wb%fov, 1.0_dp, newamps%t1a)
         call la%gemv("T", na, nb, 1.0_dp, this%s1, na, wa%fov, 1.0_dp, newamps%t1b)
      end associate
   end subroutine build_x

   subroutine dressed_oovv(occ, sv, vir_t1, dst, spare, la, flops)
      !! dst(k,j,b,c) = (kj|bc)~ = sum_P btoo(kj,P) B~(bc,P), k, j of the spin of `occ` and b, c of the spin of `sv`
      !! (whose singles are `vir_t1`): btoo b_vv^T, less sum_l t(l,b) [btoo b_ov^T](kj,l,c), batched over c, `spare`
      !! holding the bracket
      type(trc_uccsd_dspin_t), intent(in) :: occ
      type(trc_uccsd_spin_t), intent(in) :: sv
      real(dp), intent(in) :: vir_t1(sv%no, sv%nv)
      real(dp), intent(inout) :: dst(*), spare(*)
      type(trc_linalg_t), intent(in) :: la
      integer(int64), intent(inout) :: flops
      !! 2 m n k of the three products is added to it

      type(trc_gemm_batch_t) :: g
      integer :: oo2, o, v, np

      oo2 = occ%no*occ%no
      o = sv%no
      v = sv%nv
      np = occ%naux
      call la%gemm("N", "T", oo2, v*v, np, 1.0_dp, occ%btoo, oo2, sv%b_vv, v*v, 0.0_dp, dst, oo2)
      flops = flops + rccsd_steps_gemm_flops(oo2, v*v, np)
      call la%gemm("N", "T", oo2, o*v, np, 1.0_dp, occ%btoo, oo2, sv%b_ov, o*v, 0.0_dp, spare, oo2)
      flops = flops + rccsd_steps_gemm_flops(oo2, o*v, np)
      g = trc_gemm_batch(oo2, v, o, v, lda=oo2, ldb=o, ldc=oo2, sa=int(oo2, int64)*o, sb=0_int64, &
                         sc=int(oo2, int64)*v)
      call la%gemm_batched(g, spare, vir_t1, dst, alpha=-1.0_dp, beta=1.0_dp)
      flops = flops + rccsd_steps_gemm_flops(g%m, g%n, g%k, g%count)
   end subroutine dressed_oovv


   subroutine ring_same(this, ints, s, t1, t2, t2ab, z, la)
      !! The ring terms (and <ab||ij>~) of the same-spin block of spin s into z (module header); s1..s4 in turn
      type(trc_uccsd_update_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints
      integer, intent(in) :: s
      real(dp), intent(in) :: t1(ints%spin(s)%no, ints%spin(s)%nv)
      real(dp), intent(in) :: t2(ints%spin(s)%no, ints%spin(s)%no, ints%spin(s)%nv, ints%spin(s)%nv)
      real(dp), intent(in) :: t2ab(ints%spin(UCCSD_ALPHA)%no, ints%spin(UCCSD_BETA)%no, ints%spin(UCCSD_ALPHA)%nv, &
                                   ints%spin(UCCSD_BETA)%nv)
      real(dp), intent(inout) :: z(ints%spin(s)%no, ints%spin(s)%no, ints%spin(s)%nv, ints%spin(s)%nv)
      type(trc_linalg_t), intent(in) :: la

      integer :: o, v, n, oa, va, ob, vb, na, nb, np

      o = ints%spin(s)%no
      v = ints%spin(s)%nv
      n = o*v
      oa = ints%spin(UCCSD_ALPHA)%no
      va = ints%spin(UCCSD_ALPHA)%nv
      ob = ints%spin(UCCSD_BETA)%no
      vb = ints%spin(UCCSD_BETA)%nv
      na = oa*va
      nb = ob*vb
      np = ints%naux
      associate (sp => ints%spin(s), so => ints%spin(3 - s), w => this%dr%spin(s))
         ! Wx = -Ox - 1/2 Pov Pt into s3
         call kernel_pack_pt(o, v, t2, this%s1)
         call dressed_oovv(w, sp, t1, this%s2, this%s3, la, this%flops)
         call kernel_perm_oovv(o, o, v, v, -1.0_dp, 0, this%s2, this%s3)
         call kernel_pack_pov(o, v, sp%ovov, this%s2)
         call la%gemm("N", "N", n, n, n, -0.5_dp, this%s2, n, this%s1, n, 1.0_dp, this%s3, n)
         this%flops = this%flops + rccsd_steps_gemm_flops(n, n, n)
         ! S = Pt Wx + 1/2 Ut Ut^T into s2
         call la%gemm("N", "N", n, n, n, 1.0_dp, this%s1, n, this%s3, n, 0.0_dp, this%s2, n)
         this%flops = this%flops + rccsd_steps_gemm_flops(n, n, n)
         call la%gemm("N", "T", n, n, np, 0.5_dp, w%ut, n, w%ut, n, 1.0_dp, this%s2, n)
         this%flops = this%flops + rccsd_steps_gemm_flops(n, n, np)
         ! S -= 1/2 Pab Q, Q = Pov_other Pab^T (alpha); Pab^T for Pab with beta
         call kernel_pack_pab(oa, ob, va, vb, t2ab, this%s1)
         call kernel_pack_pov(so%no, so%nv, so%ovov, this%s3)
         if (s == UCCSD_ALPHA) then
            call la%gemm("N", "T", nb, na, nb, 1.0_dp, this%s3, nb, this%s1, na, 0.0_dp, this%s4, nb)
            this%flops = this%flops + rccsd_steps_gemm_flops(nb, na, nb)
            call la%gemm("N", "N", na, na, nb, -0.5_dp, this%s1, na, this%s4, nb, 1.0_dp, this%s2, na)
            this%flops = this%flops + rccsd_steps_gemm_flops(na, na, nb)
         else
            call la%gemm("N", "N", na, nb, na, 1.0_dp, this%s3, na, this%s1, na, 0.0_dp, this%s4, na)
            this%flops = this%flops + rccsd_steps_gemm_flops(na, nb, na)
            call la%gemm("T", "N", nb, nb, na, -0.5_dp, this%s1, na, this%s4, na, 1.0_dp, this%s2, nb)
            this%flops = this%flops + rccsd_steps_gemm_flops(nb, nb, na)
         end if
         call kernel_add_iajb(o, o, v, v, this%s2, z)
      end associate
   end subroutine ring_same

   subroutine ring_mixed(this, ints, amps, z, la)
      !! The ring terms (and <aB||iJ>~) of the mixed block into z: S_ab, E3 and E4 of the module header
      type(trc_uccsd_update_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      real(dp), intent(inout) :: z(amps%noa, amps%nob, amps%nva, amps%nvb)
      type(trc_linalg_t), intent(in) :: la

      integer :: oa, va, ob, vb, na, nb, nx, ny, np

      oa = amps%noa
      va = amps%nva
      ob = amps%nob
      vb = amps%nvb
      na = oa*va
      nb = ob*vb
      nx = oa*vb
      ny = ob*va
      np = ints%naux
      associate (sa => ints%spin(UCCSD_ALPHA), sb => ints%spin(UCCSD_BETA), wa => this%dr%spin(UCCSD_ALPHA), &
                 wb => this%dr%spin(UCCSD_BETA))
         ! S_ab into s4
         call kernel_pack_pab(oa, ob, va, vb, amps%t2ab, this%s1)
         call la%gemm("N", "T", na, nb, np, 1.0_dp, wa%ut, na, wb%ut, nb, 0.0_dp, this%s4, na)
         this%flops = this%flops + rccsd_steps_gemm_flops(na, nb, np)
         call dressed_oovv(wa, sa, amps%t1a, this%s2, this%s3, la, this%flops)
         call kernel_perm_oovv(oa, oa, va, va, 1.0_dp, 0, this%s2, this%s3)
         call la%gemm("T", "N", na, nb, na, -1.0_dp, this%s3, na, this%s1, na, 1.0_dp, this%s4, na)
         this%flops = this%flops + rccsd_steps_gemm_flops(na, nb, na)
         call kernel_pack_pov(oa, va, sa%ovov, this%s3)
         call la%gemm("N", "N", na, nb, na, 1.0_dp, this%s3, na, this%s1, na, 0.0_dp, this%s2, na)
         this%flops = this%flops + rccsd_steps_gemm_flops(na, nb, na)
         call kernel_pack_pt(oa, va, amps%t2aa, this%s3)
         call la%gemm("N", "N", na, nb, na, -1.0_dp, this%s3, na, this%s2, na, 1.0_dp, this%s4, na)
         this%flops = this%flops + rccsd_steps_gemm_flops(na, nb, na)
         call dressed_oovv(wb, sb, amps%t1b, this%s2, this%s3, la, this%flops)
         call kernel_perm_oovv(ob, ob, vb, vb, 1.0_dp, 0, this%s2, this%s3)
         call la%gemm("N", "N", na, nb, nb, -1.0_dp, this%s1, na, this%s3, nb, 1.0_dp, this%s4, na)
         this%flops = this%flops + rccsd_steps_gemm_flops(na, nb, nb)
         call kernel_pack_pov(ob, vb, sb%ovov, this%s3)
         call la%gemm("N", "T", nb, na, nb, 1.0_dp, this%s3, nb, this%s1, na, 0.0_dp, this%s2, nb)
         this%flops = this%flops + rccsd_steps_gemm_flops(nb, na, nb)
         call kernel_pack_pt(ob, vb, amps%t2bb, this%s3)
         call la%gemm("T", "N", na, nb, nb, -1.0_dp, this%s2, nb, this%s3, nb, 1.0_dp, this%s4, na)
         this%flops = this%flops + rccsd_steps_gemm_flops(na, nb, nb)
         call kernel_add_iajb(oa, ob, va, vb, this%s4, z)
         ! E3 = A3 (-Oab + Pab1 A4^T) at (J,a,i,B)
         call kernel_pack_a4(oa, ob, va, vb, amps%t2ab, this%s1)
         call kernel_pack_pab1(oa, va, ob, vb, ints%ovov_ab, this%s2)
         call la%gemm("N", "T", nx, nx, ny, 1.0_dp, this%s2, nx, this%s1, nx, 0.0_dp, this%s3, nx)
         this%flops = this%flops + rccsd_steps_gemm_flops(nx, nx, ny)
         call dressed_oovv(wa, sb, amps%t1b, this%s2, this%s4, la, this%flops)
         call kernel_perm_oovv(oa, oa, vb, vb, -1.0_dp, 1, this%s2, this%s3)
         call kernel_pack_a3(oa, ob, va, vb, amps%t2ab, this%s2)
         call la%gemm("N", "N", ny, nx, nx, 1.0_dp, this%s2, ny, this%s3, nx, 0.0_dp, this%s4, ny)
         this%flops = this%flops + rccsd_steps_gemm_flops(ny, nx, nx)
         call kernel_add_jaib(oa, ob, va, vb, this%s4, z)
         ! E4 = -A4 Oba at (i,B,J,a)
         call dressed_oovv(wb, sa, amps%t1a, this%s2, this%s4, la, this%flops)
         call kernel_perm_oovv(ob, ob, va, va, 1.0_dp, 0, this%s2, this%s3)
         call la%gemm("N", "N", nx, ny, ny, -1.0_dp, this%s1, nx, this%s3, ny, 0.0_dp, this%s4, nx)
         this%flops = this%flops + rccsd_steps_gemm_flops(nx, ny, ny)
         call kernel_add_ibja(oa, ob, va, vb, this%s4, z)
      end associate
   end subroutine ring_mixed

   subroutine other_same(this, ints, s, t2, z, la)
      !! Wo and the Fbar terms of the same-spin block of spin s into z, with the factors of the module header
      type(trc_uccsd_update_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints
      integer, intent(in) :: s
      real(dp), intent(in) :: t2(ints%spin(s)%no, ints%spin(s)%no, ints%spin(s)%nv, ints%spin(s)%nv)
      real(dp), intent(inout) :: z(ints%spin(s)%no, ints%spin(s)%no, ints%spin(s)%nv, ints%spin(s)%nv)
      type(trc_linalg_t), intent(in) :: la

      type(trc_gemm_batch_t) :: g
      integer :: o, v, o2, v2, np

      o = ints%spin(s)%no
      v = ints%spin(s)%nv
      o2 = o*o
      v2 = v*v
      np = ints%naux
      associate (sp => ints%spin(s), w => this%dr%spin(s))
         ! Wo(kl;ij) = (ki|lj)~ + 1/2 sum_cd (kc|ld) t2(ij;cd); z(ij;ab) += 1/4 Wo^T t2(kl;ab)
         call la%gemm("N", "T", o2, o2, np, 1.0_dp, w%btoo, o2, w%btoo, o2, 0.0_dp, this%wo1, o2)
         this%flops = this%flops + rccsd_steps_gemm_flops(o2, o2, np)
         call kernel_perm_wo(o, o, this%wo1, this%wo2)
         call kernel_pack_kl(o, v, o, v, sp%ovov, this%s1)
         call la%gemm("N", "T", o2, o2, v2, 0.5_dp, this%s1, o2, t2, o2, 1.0_dp, this%wo2, o2)
         this%flops = this%flops + rccsd_steps_gemm_flops(o2, o2, v2)
         call la%gemm("T", "N", o2, v2, o2, 0.25_dp, this%wo2, o2, t2, o2, 1.0_dp, z, o2)
         this%flops = this%flops + rccsd_steps_gemm_flops(o2, v2, o2)
         ! z(ija;b) += 1/2 t2(ija;c) Fbar(b,c);  z(i,j,ab) -= 1/2 sum_k t2(i,k,ab) Fbar(k,j), batched over (a,b)
         call la%gemm("N", "T", o2*v, v, v, 0.5_dp, t2, o2*v, w%fbar_vv, v, 1.0_dp, z, o2*v)
         this%flops = this%flops + rccsd_steps_gemm_flops(o2*v, v, v)
         g = trc_gemm_batch(o, o, o, v2, lda=o, ldb=o, ldc=o, sa=int(o2, int64), sb=0_int64, sc=int(o2, int64))
         call la%gemm_batched(g, t2, w%fbar_oo, z, alpha=-0.5_dp, beta=1.0_dp)
         this%flops = this%flops + rccsd_steps_gemm_flops(g%m, g%n, g%k, g%count)
      end associate
   end subroutine other_same

   subroutine other_mixed(this, ints, t2ab, z, la)
      !! Wo_ab and the four Fbar terms of the mixed block into z
      type(trc_uccsd_update_t), intent(inout) :: this
      type(trc_uccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: t2ab(ints%spin(UCCSD_ALPHA)%no, ints%spin(UCCSD_BETA)%no, ints%spin(UCCSD_ALPHA)%nv, &
                                   ints%spin(UCCSD_BETA)%nv)
      real(dp), intent(inout) :: z(ints%spin(UCCSD_ALPHA)%no, ints%spin(UCCSD_BETA)%no, ints%spin(UCCSD_ALPHA)%nv, &
                                   ints%spin(UCCSD_BETA)%nv)
      type(trc_linalg_t), intent(in) :: la

      type(trc_gemm_batch_t) :: g
      integer :: oa, va, ob, vb, oo, np

      oa = ints%spin(UCCSD_ALPHA)%no
      va = ints%spin(UCCSD_ALPHA)%nv
      ob = ints%spin(UCCSD_BETA)%no
      vb = ints%spin(UCCSD_BETA)%nv
      oo = oa*ob
      np = ints%naux
      associate (wa => this%dr%spin(UCCSD_ALPHA), wb => this%dr%spin(UCCSD_BETA))
         ! Wo_ab(kL;iJ) = (ki|LJ)~ + sum_cD (kc|LD) t2ab(iJ;cD); z(iJ;aB) += Wo_ab^T t2ab(kL;aB)
         call la%gemm("N", "T", oa*oa, ob*ob, np, 1.0_dp, wa%btoo, oa*oa, wb%btoo, ob*ob, 0.0_dp, this%wo1, oa*oa)
         this%flops = this%flops + rccsd_steps_gemm_flops(oa*oa, ob*ob, np)
         call kernel_perm_wo(oa, ob, this%wo1, this%wo2)
         call kernel_pack_kl(oa, va, ob, vb, ints%ovov_ab, this%s1)
         call la%gemm("N", "T", oo, oo, va*vb, 1.0_dp, this%s1, oo, t2ab, oo, 1.0_dp, this%wo2, oo)
         this%flops = this%flops + rccsd_steps_gemm_flops(oo, oo, va*vb)
         call la%gemm("T", "N", oo, va*vb, oo, 1.0_dp, this%wo2, oo, t2ab, oo, 1.0_dp, z, oo)
         this%flops = this%flops + rccsd_steps_gemm_flops(oo, va*vb, oo)
         ! + sum_c Fbar_a(a,c) t2ab(iJ,c,B), batched over B
         g = trc_gemm_batch(oo, va, va, vb, lda=oo, ldb=va, ldc=oo, sa=int(oo, int64)*va, sb=0_int64, &
                            sc=int(oo, int64)*va, transb="T")
         call la%gemm_batched(g, t2ab, wa%fbar_vv, z, alpha=1.0_dp, beta=1.0_dp)
         this%flops = this%flops + rccsd_steps_gemm_flops(g%m, g%n, g%k, g%count)
         ! + sum_C t2ab(iJa;C) Fbar_b(B,C)
         call la%gemm("N", "T", oo*va, vb, vb, 1.0_dp, t2ab, oo*va, wb%fbar_vv, vb, 1.0_dp, z, oo*va)
         this%flops = this%flops + rccsd_steps_gemm_flops(oo*va, vb, vb)
         ! - sum_k Fbar_a(k,i) t2ab(k;JaB)
         call la%gemm("T", "N", oa, ob*va*vb, oa, -1.0_dp, wa%fbar_oo, oa, t2ab, oa, 1.0_dp, z, oa)
         this%flops = this%flops + rccsd_steps_gemm_flops(oa, ob*va*vb, oa)
         ! - sum_K t2ab(i,K,aB) Fbar_b(K,J), batched over (a,B)
         g = trc_gemm_batch(oa, ob, ob, va*vb, lda=oa, ldb=ob, ldc=oa, sa=int(oo, int64), sb=0_int64, sc=int(oo, int64))
         call la%gemm_batched(g, t2ab, wb%fbar_oo, z, alpha=-1.0_dp, beta=1.0_dp)
         this%flops = this%flops + rccsd_steps_gemm_flops(g%m, g%n, g%k, g%count)
      end associate
   end subroutine other_mixed

   subroutine kernel_zero(n, h)
      !! ---------------------------------------------------------------------
      !! the kernels: explicit-shape dummies, one `do concurrent` over ONE flattened
      !! index whose body calls an item routine of this module. A pack's index is
      !! the position in its DESTINATION, first index fastest.
      !! ---------------------------------------------------------------------
      !! h = 0
      integer, intent(in) :: n
      real(dp), intent(out) :: h(n)
      integer :: t

      do concurrent(t=1:n)
         h(t) = 0.0_dp
      end do
   end subroutine kernel_zero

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

   subroutine kernel_pack_pt(no, nv, t2, p)
      !! p(i,a,k,c) = t2(i,k,a,c)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp), intent(out) :: p(no*nv*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         p(t) = pt_item(TRC_DC_INDEX(t), no, nv, t2)
      end do
   end subroutine kernel_pack_pt

   subroutine kernel_pack_pab(oa, ob, va, vb, t2ab, p)
      !! p(i,a,K,C) = t2ab(i,K,a,C)
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: t2ab(oa, ob, va, vb)
      real(dp), intent(out) :: p(oa*va*ob*vb)
      integer :: t

      do concurrent(t=1:oa*va*ob*vb)
         p(t) = pab_item(TRC_DC_INDEX(t), oa, ob, va, vb, t2ab)
      end do
   end subroutine kernel_pack_pab

   subroutine kernel_pack_a3(oa, ob, va, vb, t2ab, p)
      !! p(J,a,k,C) = t2ab(k,J,a,C)
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: t2ab(oa, ob, va, vb)
      real(dp), intent(out) :: p(ob*va*oa*vb)
      integer :: t

      do concurrent(t=1:ob*va*oa*vb)
         p(t) = a3_item(TRC_DC_INDEX(t), oa, ob, va, vb, t2ab)
      end do
   end subroutine kernel_pack_a3

   subroutine kernel_pack_a4(oa, ob, va, vb, t2ab, p)
      !! p(i,B,K,c) = t2ab(i,K,c,B)
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: t2ab(oa, ob, va, vb)
      real(dp), intent(out) :: p(oa*vb*ob*va)
      integer :: t

      do concurrent(t=1:oa*vb*ob*va)
         p(t) = a4_item(TRC_DC_INDEX(t), oa, ob, va, vb, t2ab)
      end do
   end subroutine kernel_pack_a4

   subroutine kernel_pack_pov(no, nv, ovov, p)
      !! p(k,c,l,d) = ovov(k,d,l,c) = (kd|lc)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp), intent(out) :: p(no*nv*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         p(t) = pov_item(TRC_DC_INDEX(t), no, nv, ovov)
      end do
   end subroutine kernel_pack_pov

   subroutine kernel_pack_pab1(oa, va, ob, vb, ovov_ab, p)
      !! p(k,C,L,d) = ovov_ab(k,d,L,C) = (kd|LC)
      integer, intent(in) :: oa, va, ob, vb
      real(dp), intent(in) :: ovov_ab(oa, va, ob, vb)
      real(dp), intent(out) :: p(oa*vb*ob*va)
      integer :: t

      do concurrent(t=1:oa*vb*ob*va)
         p(t) = pab1_item(TRC_DC_INDEX(t), oa, va, ob, vb, ovov_ab)
      end do
   end subroutine kernel_pack_pab1

   subroutine kernel_pack_kl(o1, v1, o2, v2, ovov, p)
      !! p(k,L,c,D) = ovov(k,c,L,D)
      integer, intent(in) :: o1, v1, o2, v2
      real(dp), intent(in) :: ovov(o1, v1, o2, v2)
      real(dp), intent(out) :: p(o1*o2*v1*v2)
      integer :: t

      do concurrent(t=1:o1*o2*v1*v2)
         p(t) = kl_item(TRC_DC_INDEX(t), o1, v1, o2, v2, ovov)
      end do
   end subroutine kernel_pack_kl

   subroutine kernel_perm_oovv(o1, o2, v1, v2, f, acc, src, dst)
      !! dst(k,c,j,b) = f src(k,j,b,c) (acc = 0) or dst(k,c,j,b) += f src(k,j,b,c) (acc = 1); src (o1, o2, v1, v2)
      integer, intent(in) :: o1, o2, v1, v2, acc
      real(dp), intent(in) :: f
      real(dp), intent(in) :: src(o1, o2, v1, v2)
      real(dp), intent(inout) :: dst(o1*v2*o2*v1)
      integer :: t

      do concurrent(t=1:o1*v2*o2*v1)
         dst(t) = real(acc, dp)*dst(t) + f*oovv_item(TRC_DC_INDEX(t), o1, o2, v1, v2, src)
      end do
   end subroutine kernel_perm_oovv

   subroutine kernel_add_iajb(o1, o2, v1, v2, s, z)
      !! z(i,J,a,B) += s(i,a,J,B)
      integer, intent(in) :: o1, o2, v1, v2
      real(dp), intent(in) :: s(o1, v1, o2, v2)
      real(dp), intent(inout) :: z(o1*o2*v1*v2)
      integer :: t

      do concurrent(t=1:o1*o2*v1*v2)
         z(t) = z(t) + iajb_item(TRC_DC_INDEX(t), o1, o2, v1, v2, s)
      end do
   end subroutine kernel_add_iajb

   subroutine kernel_add_jaib(oa, ob, va, vb, s, z)
      !! z(i,J,a,B) += s(J,a,i,B)
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: s(ob, va, oa, vb)
      real(dp), intent(inout) :: z(oa*ob*va*vb)
      integer :: t

      do concurrent(t=1:oa*ob*va*vb)
         z(t) = z(t) + jaib_item(TRC_DC_INDEX(t), oa, ob, va, vb, s)
      end do
   end subroutine kernel_add_jaib

   subroutine kernel_add_ibja(oa, ob, va, vb, s, z)
      !! z(i,J,a,B) += s(i,B,J,a)
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: s(oa, vb, ob, va)
      real(dp), intent(inout) :: z(oa*ob*va*vb)
      integer :: t

      do concurrent(t=1:oa*ob*va*vb)
         z(t) = z(t) + ibja_item(TRC_DC_INDEX(t), oa, ob, va, vb, s)
      end do
   end subroutine kernel_add_ibja

   subroutine kernel_perm_wo(o1, o2, src, dst)
      !! dst(k,L,i,J) = src(k,i,L,J)
      integer, intent(in) :: o1, o2
      real(dp), intent(in) :: src(o1, o1, o2, o2)
      real(dp), intent(out) :: dst(o1*o2*o1*o2)
      integer :: t

      do concurrent(t=1:o1*o2*o1*o2)
         dst(t) = wo_item(TRC_DC_INDEX(t), o1, o2, src)
      end do
   end subroutine kernel_perm_wo

   subroutine kernel_final_same(no, nv, eps_o, eps_v, z)
      !! In place: z <- [z - z(j,i,a,b) - z(i,j,b,a) + z(j,i,b,a)] / (e_i + e_j - e_a - e_b). The thread of (i<j, a<b)
      !! reads and writes the four elements of its orbit; i = j or a = b is set to 0; no element has two writers
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      real(dp), intent(inout) :: z(no, no, nv, nv)
      integer :: t, i, j, a, b
      real(dp) :: r

      do concurrent(t=1:no*no*nv*nv) local(i, j, a, b, r)
         call split4(TRC_DC_INDEX(t), no, no, nv, i, j, a, b)
         if (i == j .or. a == b) then
            z(i, j, a, b) = 0.0_dp
         else if (i < j .and. a < b) then
            r = (z(i, j, a, b) - z(j, i, a, b) - z(i, j, b, a) + z(j, i, b, a))/ &
                (eps_o(i) + eps_o(j) - eps_v(a) - eps_v(b))
            z(i, j, a, b) = r
            z(j, i, a, b) = -r
            z(i, j, b, a) = -r
            z(j, i, b, a) = r
         end if
      end do
   end subroutine kernel_final_same

   subroutine kernel_final_mixed(oa, ob, va, vb, eps_oa, eps_va, eps_ob, eps_vb, z)
      !! z(i,J,a,B) /= e_i + e_J - e_a - e_B
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: eps_oa(oa), eps_va(va), eps_ob(ob), eps_vb(vb)
      real(dp), intent(inout) :: z(oa*ob*va*vb)
      integer :: t

      do concurrent(t=1:oa*ob*va*vb)
         z(t) = z(t)/mixed_denominator(TRC_DC_INDEX(t), oa, ob, va, vb, eps_oa, eps_va, eps_ob, eps_vb)
      end do
   end subroutine kernel_final_mixed

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies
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

   pure function pt_item(t, no, nv, t2) result(v)
      !! t2(i,k,a,c) at position t of (no[i], nv[a], no[k], nv[c])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp) :: v
      integer :: i, a, k, c

      call split4(t, no, nv, no, i, a, k, c)
      v = t2(i, k, a, c)
   end function pt_item

   pure function pab_item(t, oa, ob, va, vb, t2ab) result(v)
      !! t2ab(i,K,a,C) at position t of (oa[i], va[a], ob[K], vb[C])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: t2ab(oa, ob, va, vb)
      real(dp) :: v
      integer :: i, a, k, c

      call split4(t, oa, va, ob, i, a, k, c)
      v = t2ab(i, k, a, c)
   end function pab_item

   pure function a3_item(t, oa, ob, va, vb, t2ab) result(v)
      !! t2ab(k,J,a,C) at position t of (ob[J], va[a], oa[k], vb[C])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: t2ab(oa, ob, va, vb)
      real(dp) :: v
      integer :: j, a, k, c

      call split4(t, ob, va, oa, j, a, k, c)
      v = t2ab(k, j, a, c)
   end function a3_item

   pure function a4_item(t, oa, ob, va, vb, t2ab) result(v)
      !! t2ab(i,K,c,B) at position t of (oa[i], vb[B], ob[K], va[c])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: t2ab(oa, ob, va, vb)
      real(dp) :: v
      integer :: i, b, k, c

      call split4(t, oa, vb, ob, i, b, k, c)
      v = t2ab(i, k, c, b)
   end function a4_item

   pure function pov_item(t, no, nv, ovov) result(v)
      !! ovov(k,d,l,c) at position t of (no[k], nv[c], no[l], nv[d])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp) :: v
      integer :: k, c, l, d

      call split4(t, no, nv, no, k, c, l, d)
      v = ovov(k, d, l, c)
   end function pov_item

   pure function pab1_item(t, oa, va, ob, vb, ovov_ab) result(v)
      !! ovov_ab(k,d,L,C) at position t of (oa[k], vb[C], ob[L], va[d])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: oa, va, ob, vb
      real(dp), intent(in) :: ovov_ab(oa, va, ob, vb)
      real(dp) :: v
      integer :: k, c, l, d

      call split4(t, oa, vb, ob, k, c, l, d)
      v = ovov_ab(k, d, l, c)
   end function pab1_item

   pure function kl_item(t, o1, v1, o2, v2, ovov) result(v)
      !! ovov(k,c,L,D) at position t of (o1[k], o2[L], v1[c], v2[D])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: o1, v1, o2, v2
      real(dp), intent(in) :: ovov(o1, v1, o2, v2)
      real(dp) :: v
      integer :: k, l, c, d

      call split4(t, o1, o2, v1, k, l, c, d)
      v = ovov(k, c, l, d)
   end function kl_item

   pure function oovv_item(t, o1, o2, v1, v2, src) result(v)
      !! src(k,j,b,c) at position t of (o1[k], v2[c], o2[j], v1[b])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: o1, o2, v1, v2
      real(dp), intent(in) :: src(o1, o2, v1, v2)
      real(dp) :: v
      integer :: k, c, j, b

      call split4(t, o1, v2, o2, k, c, j, b)
      v = src(k, j, b, c)
   end function oovv_item

   pure function iajb_item(t, o1, o2, v1, v2, s) result(v)
      !! s(i,a,J,B) at position t of (o1[i], o2[J], v1[a], v2[B])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: o1, o2, v1, v2
      real(dp), intent(in) :: s(o1, v1, o2, v2)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, o1, o2, v1, i, j, a, b)
      v = s(i, a, j, b)
   end function iajb_item

   pure function jaib_item(t, oa, ob, va, vb, s) result(v)
      !! s(J,a,i,B) at position t of (oa[i], ob[J], va[a], vb[B])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: s(ob, va, oa, vb)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, oa, ob, va, i, j, a, b)
      v = s(j, a, i, b)
   end function jaib_item

   pure function ibja_item(t, oa, ob, va, vb, s) result(v)
      !! s(i,B,J,a) at position t of (oa[i], ob[J], va[a], vb[B])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: s(oa, vb, ob, va)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, oa, ob, va, i, j, a, b)
      v = s(i, b, j, a)
   end function ibja_item

   pure function wo_item(t, o1, o2, src) result(v)
      !! src(k,i,L,J) at position t of (o1[k], o2[L], o1[i], o2[J])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: o1, o2
      real(dp), intent(in) :: src(o1, o1, o2, o2)
      real(dp) :: v
      integer :: k, l, i, j

      call split4(t, o1, o2, o1, k, l, i, j)
      v = src(k, i, l, j)
   end function wo_item

   pure function mixed_denominator(t, oa, ob, va, vb, eps_oa, eps_va, eps_ob, eps_vb) result(d)
      !! e_i + e_J - e_a - e_B at position t of (oa, ob, va, vb)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: oa, ob, va, vb
      real(dp), intent(in) :: eps_oa(oa), eps_va(va), eps_ob(ob), eps_vb(vb)
      real(dp) :: d
      integer :: i, j, a, b

      call split4(t, oa, ob, va, i, j, a, b)
      d = eps_oa(i) + eps_ob(j) - eps_va(a) - eps_vb(b)
   end function mixed_denominator

end module trc_uccsd_update
