!
! The perturbative triples (T) of open-shell (UHF reference) RI-CCSD(T) on the DEVICE, driven by occupied triples:
! the same quantity as `uccsd_triples_reference` (trc_uccsd_triples, pyscf's uccsd_t_slow written out), in four spin
! cases, each a sum over occupied triples of GEMMs over the virtual space and one energy kernel per tile of triples.
! The sibling of trc_rccsd_triples_ijk (the closed-shell routine), whose slice cache, tiles and energy reduction it
! follows; the algebra is the spin-orbital one, so the code is new.
!
! NOTATION. Lower case alpha, upper case beta, as trc_uccsd_ints. In a MIXED case the spin holding two of the three
! occupied orbitals is the PAIR spin p (i < j, virtuals a, b), the other the SINGLE spin s (K, virtual C): aab has
! pair alpha, abb pair beta. t2pp is the pair spin's same-spin amplitude and
!
!     t2m(o,K,a,C) = t2ab(o,K,a,C)     (aab)        t2m(o,K,a,C) = t2ab(K,o,C,a)     (abb)
!
! CANONICAL ORBITALS. The f_ov terms of pyscf's V vanish (f_ov = 0 for canonical UHF orbitals, as trc_uccsd_inter
! and the restricted (T) assume): they are left out.
!
! THE ENERGY (an exact rewrite of uccsd_t_slow.kernel, derived below and checked against it on random tensors and
! against the host reference). pyscf writes E = 1/4 [sum P6(W+V) r6(W) / D] for a same-spin case and
! E = 1/4 [sum (W+V) (1 + P_jk,bc)(1 - P_jk) W / D] for a mixed one, every index running freely. P6 is the sum over the
! six simultaneous permutations of the occupied and virtual triples; it is self-adjoint and D is invariant under it,
! so P6 r6 W = A_o A_v W with A the unnormalised antisymmetriser of three indices (six terms with signs), and
! (1 + P_jk,bc)(1 - P_jk) = (1 - P_jk)(1 - P_bc). Both antisymmetrisers are self-adjoint and idempotent up to their
! order, so with X = W + V
!
!     E_same  = 1/4 sum_{i<j<k} sum_{a<b<c} (A_o A_v X)(A_o A_v W) / D
!     E_mixed = 1/4 sum_{i<j} sum_K sum_{a<b} sum_C ((1 - P_ij)(1 - P_ab) X)((1 - P_ij)(1 - P_ab) W) / D
!
! with D = e_i + e_j + e_k - e_a - e_b - e_c (the spins of each index). The occupied antisymmetriser is applied by the
! GEMMs, the virtual one by the energy kernel: per occupied triple an array Wt = A_o W (A_o = 1 - P_ij for a mixed
! case) over all virtuals, then Wa = A_v Wt and Va = A_v A_o V in the item. A term of Wt may be replaced by minus its
! virtual transpose (A_v P_ab = -A_v), which is how each product below lands in one storage frame.
!
! SAME SPIN (aaa, bbb; `same_spin_case`). With A_pq(a, K') = [t2(p,q,a,e) - t2(q,p,a,e) | -((pa|qm) - (qa|pm))] for p < q
! (nv x (nv + no), packed once for every pair as X_pq = A_pq^T, (nv + no) x nv) and the slice of orbital r,
! B_r((c,b), K') = [(rc|be) | t2(m,r,b,c)] (nv^2 x (nv + no)):
!
!     Qt((c,b),a) = B_k X_ij - B_j X_ik + B_i X_jk,          Wt(a,b,c) = Qt(c,b,a)
!     Wa = Wt(abc) - Wt(acb) - Wt(bac) + Wt(bca) + Wt(cab) - Wt(cba)
!     Va = 2 sum_{p in i,j,k} sum_{x in a,b,c} s_p s_x t1(p,x) [(qy|rz) - (qz|ry)]
!
! (q,r) and (y,z) the other two of each triple in order, s = +, -, + by position. The particle half of A_o W pairs the
! two arrangements of (p,q) sharing a third orbital (so t2's (i,j) antisymmetry is not assumed), the hole half keeps
! all six; (rc|be) = (rc|eb) uses the symmetry of the fitted b_vv, as the restricted slice does. Qt is the transpose of
! the product Q(a,(c,b)) = A_ij B_k^T - ..., written with the slices as the tall operand (TILES); the energy item reads
! Wt(x,y,z) at the storage position (x,z,y), which is Wt(y,z,x), a cyclic (even) permutation that A_v does not see.
!
! MIXED (aab, abb; `mixed_case`), three groups for the triple (i < j, K) that sum to Q(a,b,C):
!
!   G1  Q((a,b),C) += A1_i B1_jK - A1_j B1_iK      A1_o((a,b),K') = [(oa|be) | t2pp(o,m,a,b)]        (nvp^2 x (nvp+nop))
!                                                   B1_oK(K',C)    = [2 t2m(o,K,e,C) ; -(om|KC)]     ((nvp+nop) x nvs)
!   G2  Q(a,(b,C)) += A2_ij B2_K                    A2_ij(a,K')    = [t2pp(i,j,a,e) - t2pp(j,i,a,e) | 2((im|ja) - (jm|ia))]
!                                                   B2_K(K',(b,C)) = [(eb|KC) ; t2m(m,K,b,C)]        ((nvp+nop) x nvp nvs)
!   G3  Q(a,(b,C)) += A3_jK B3_i^T - A3_iK B3_j^T  A3_oK(a,K')    = [-2 t2m(o,K,a,E) | 2 (KM|oa)]   (nvp x (nvs+nos))
!                                                   B3_o((b,C),K') = [(ob|CE) | t2m(o,M,b,C)]        (nvp nvs x (nvs+nos))
!
! Each group is computed with its tall operand on the left (TILES), and that puts them in two frames: G1 in
! q1((a,b),C) as written, G2 and G3 transposed into q2((b,C),a) = B2_K^T A2_ij^T + B3_i A3_jK^T - B3_j A3_iK^T (B2_K is
! stored as its transpose, ((b,C),K'), and A2_ij as A2_ij^T). No single frame holds all three as tall products: G1
! needs a and b together in its rows, G2 and G3 b and C. So Q(a,b,C) = q1(a,b,C) + q2(b,C,a) and
!
!     Wa = Q(a,b,C) - Q(b,a,C)
!     Va = 2 [(ia|jb) - (ib|ja)] t1s(K,C) + 2 [t1p(i,a) (jb|KC) - t1p(j,a) (ib|KC) - t1p(i,b) (ja|KC) + t1p(j,b) (ia|KC)]
!
! G1 gathers pyscf's terms (kc|eb) t2ab and t2aa (KC|jm) (the first written as minus its a,b transpose), G2 the
! t2aa (KC|eb) and t2ab (jb|im) terms, G3 the t2ab (jb|EC) and t2ab (jb|KM) ones. abb is aab with the spins exchanged:
! the same routine with the pair and single arguments swapped, t2ab and (ia|JB) read transposed.
!
! SLICES. Nothing with three virtual indices is stored whole. The integral columns of B_r (same spin), A1_o and B3_o
! (mixed, held together in one PAIR slot per pair-spin orbital) and B2_K (one SINGLE slot per single-spin orbital) are
! built from the factors when first needed: one kernel gathers the strided rows b_ov(o,x;P) into bo(x,P), then ONE GEMM
! of bo against b_vv writes them (2 nv^3 naux flops; B2_K goes through a temporary nvp^2 nvs block, which one kernel
! transposes beside the t2 columns, ((b,C),K')). Kernels append the t2 columns. The slots form a cache under an explicit
! byte budget (`slice_bytes`, or 80% of the free device memory less the rest of the plan and never closer than 2 GiB to
! all of it). When every slice fits, each is built once. Otherwise the occupied orbitals are cut into blocks and the
! triples are visited block by block (block triples IB <= JB <= KB, same spin; block pairs IB <= JB of the pair spin
! times single-spin blocks KB, mixed): each block has its own run of slots (direct mapped), so the slices a block
! combination reads are all present while it runs and a slice is rebuilt only when its block's slots held another. Same
! spin: 3 blocks of nb = S/3 slices. Mixed: 2 blocks of pair slots, one block of single slots.
!
! TILES. The products of a triple go straight into the tile (Qt, nv^3 per triple same-spin; q1 and q2, 2 nvp^2 nvs
! mixed); the energy kernels run once per full tile. The triples are placed as RUNS of consecutive k (K) at one (i,j),
! cut at the end of the block KB or where the tile is full, and a tile takes runs until it is full, so every tile but
! the last of a case is full (tested). Per run, everything whose left operand is fixed along the run is ONE GEMM with
! the two terms concatenated along the contraction (k = 2 (nv + no)) and n = nv (nvs) times the run:
!
!   same spin  Qt = [B_i | B_j] [X_jk ; -X_ik]                  (nv^2, nv run, 2 (nv + no))
!   mixed      q1 = [A1_i | A1_j] [B1_jK ; -B1_iK]             (nvp^2, nvs run, 2 (nvp + nop))
!              q2 = [B3_i | B3_j] [A3_jK^T ; -A3_iK^T]         (nvp nvs, nvp run, 2 (nvs + nos))
!
! and the term whose left operand changes along the run is one strided batch over it (the slots of consecutive k are
! consecutive): + B_k X_ij same spin, + B2_K^T A2_ij^T into q2 mixed ((nv^2 or nvp nvs, nv or nvp, nv + no) each).
! The left operands [B_i | B_j], [A1_i | A1_j] and [B3_i | B3_j] are copies of the slots (each half copied when its
! orbital changes, so about once per pair); a kernel writes the run's right operand (2 (nv + no) x nv run).
! WHY: cuBLAS DGEMM rates on the GH200 depend on the shape, and the contraction length nv + no is short. Measured
! (TFLOP/s, no 34, nv 175, aspirin): 175 x 30625 x 209 (the short-m product of the first version, A_ij B_k^T, one call
! per term) 19.8; tall 30625 x 175 x 209 24.5, batched 26.7-27.0; tall and wide 30625 x 1750 x 209 29.4, x 4200 33.2;
! with k = 418 36.7 at n = 1750 and 875 alike; k = 627 35-42; short-m with k = 627 only 25. So the products are tall,
! the terms that share a left operand share the contraction, and only the varying-left term is a batch. aspirin
! cc-pVDZ, frozen core (no 34, nv 175 both spins, naux 840): aaa GEMMs 2.02 s at 19.9 TFLOP/s became 1.20 s at 33.6,
! aab 8.81 s at 24.3 became 5.89 s at 36.3 (the k = 418 GEMMs at 40, the batches at 27; nsys).
! `budget_bytes` (0: 2 GiB, raised to one triple) or `tile_triples` (tests) sets the capacity; one triple costs
! `uccsd_triples_dev_triple_bytes` of the budget (8 nv^3, or 16 nvp^2 nvs for the two mixed frames).
!
! ENERGY. Per tile the V blocks are gathered compactly (same spin: the three nv^2 matrices (qy|rz) - (qz|ry) and the
! three t1 rows; mixed: (ia|jb) - (ib|ja), (ix|KC), (jx|KC) and the t1 rows), then a `do concurrent` over the flattened
! (b, c, triple) or (b, C, triple) index loops over a < b and returns a row sum; two more `do concurrent` add the rows
! of each triple in index order. The loop over a takes two a per step and one division for both:
!
!     x1/d1 + x2/d2 = (x1 d2 + x2 d1)/(d1 d2)
!
! The FP64 division was 40% of the item (aspirin, a mixed tile of 24 triples: 1.54 ms with one division per a, 0.92
! per pair, 0.85 per four, 0.88 with none; aab energy 1.38 s -> 0.89 s). Blocking the item over 4x4 (a,b) blocks, to
! read whole 32-byte sectors of q1 and q2, bought 5% for 30% more registers: not kept. The per-triple energies come to
! the host, are stored at the triple's position (i,j,k) and summed in that fixed order whatever the blocks and tiles
! were. No atomics: the result does not depend on the tile size or the cache (tested).
!
! DEVICE MEMORY (bytes; each case maps its own arrays and frees them before the next, so the peak is the largest case):
!   same spin  8 [P nv (nv+no) + S nv^2 (nv+no) + 2 nv^2 (nv+no) + 2 R (nv+no) nv + nv naux
!                 + T (nv^3 + 4 nv^2 + 4 nv + 1)] + 12 T                                       R = min(T, no-2)
!   mixed      8 [(nvp+nop) nvs nop nos + nvp (nvs+nos) nop nos + Pp nvp (nvp+nop) + Sp (nvp^2 (nvp+nop)
!                 + nvp nvs (nvs+nos)) + Ss (nvp+nop) nvp nvs + nvp^2 nvs + max(nvp,nvs) naux
!                 + 2 (nvp^2 (nvp+nop) + nvp nvs (nvs+nos)) + 2 R ((nvp+nop) nvs + (nvs+nos) nvp)
!                 + T (2 nvp^2 nvs + nvp^2 + 3 nvp nvs + 2 nvp + 2 nvs + 1)] + 12 T            R = min(T, nos)
! P = no (no-1)/2 pairs, S the slices cached (3..no; mixed Sp 2..nop pair slots, Ss 1..nos single slots), T the triples
! of a tile, R the longest run; the 2 (..) terms are the fused products' left operands (two slots' worth) and the 2 R
! (..) terms their right operands. The slice cache is sized from what the rest leaves (SLICES). Each case checks its
! total with `device_memory_fits` before it allocates and refuses (a status) when it does not fit. The amplitudes and
! the dense blocks of trc_uccsd_ints are the caller's and already mapped.
!
! ZERO-SIZE CASES. aaa needs three active alpha occupied orbitals, bbb three beta, aab two alpha (and one beta), abb
! two beta: a case short of them contributes exactly zero, allocates nothing and launches nothing.
!
! RESIDENCY. `ints` and `amps` must be current on the device (as `ints%build` and `amps%push` leave them). Every array
! the routine maps (`enter data create`) is deleted before it returns, on every path.
!
! INDEX RANGES. Flat kernel indices and array positions are 64-bit; GEMM dimensions are 32-bit, nv^2 (nv + no) and the
! like are checked before the plan is made.
#include "inc/trc_dc_index.inc"

module trc_uccsd_triples_dev
   use pic_types, only: dp, int32, int64
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_si, only: si_string
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_free_bytes, device_memory_fits
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_uccsd_ints, only: trc_uccsd_ints_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_uccsd_inter, only: trc_uccsd_amps_t
   implicit none
   private

   public :: trc_uccsd_triples_dev_options_t, trc_uccsd_triples_stats_t
   public :: uccsd_triples_dev_run, uccsd_triples_dev_triple_bytes
   public :: UCCSD_T_AAA, UCCSD_T_BBB, UCCSD_T_AAB, UCCSD_T_ABB, UCCSD_T_NCASE, UCCSD_T_CASE_NAME

   integer, parameter :: UCCSD_T_AAA = 1   !! three alpha occupied orbitals
   integer, parameter :: UCCSD_T_BBB = 2   !! three beta
   integer, parameter :: UCCSD_T_AAB = 3   !! two alpha, one beta
   integer, parameter :: UCCSD_T_ABB = 4   !! one alpha, two beta
   integer, parameter :: UCCSD_T_NCASE = 4
   character(len=3), parameter :: UCCSD_T_CASE_NAME(UCCSD_T_NCASE) = ["aaa", "bbb", "aab", "abb"]

   integer(int64), parameter :: DEFAULT_BUDGET = 2147483648_int64  !! bytes of the Q tile when `budget_bytes` is 0
   integer(int64), parameter :: DEFAULT_SLICE_BYTES = 17179869184_int64
   !! bytes of cached slices when `slice_bytes` is 0 and the free device memory is unknown (the host build)
   real(dp), parameter :: SLICE_FREE_FRACTION = 0.8_dp
   !! share of the free device memory the whole plan may take when the cache is sized from it (trc_rccsd_triples_ijk)
   integer(int64), parameter :: SLICE_RESERVE = 2147483648_int64
   !! the least device memory left free when the cache is sized from free memory

   type :: trc_uccsd_triples_dev_options_t
      !! Plain values only
      integer(int64) :: budget_bytes = 0   !! bytes of the Q tile; 0 means 2 GiB (raised to one triple); below one triple refused
      integer(int64) :: tile_triples = 0   !! triples per tile; above 0 it replaces the budget (tests)
      integer(int64) :: slice_bytes = 0    !! bytes of cached slices; 0 sizes them from the free device memory (header)
      logical :: verbose = .false.         !! one summary line per spin case
   end type trc_uccsd_triples_dev_options_t

   type :: trc_uccsd_triples_stats_t
      !! What the last run did, per spin case (UCCSD_T_AAA..UCCSD_T_ABB); zeros for a case that contributes nothing
      real(dp) :: energy(UCCSD_T_NCASE) = 0.0_dp          !! E(T) of each case
      real(dp) :: seconds(UCCSD_T_NCASE) = 0.0_dp         !! device wall seconds of the case
      real(dp) :: seconds_pack(UCCSD_T_NCASE) = 0.0_dp    !! amplitude/integral packs
      real(dp) :: seconds_slices(UCCSD_T_NCASE) = 0.0_dp  !! slice builds (gathers, GEMMs from the factors, t2 columns)
      real(dp) :: seconds_gemm(UCCSD_T_NCASE) = 0.0_dp    !! the products of the triples
      real(dp) :: seconds_energy(UCCSD_T_NCASE) = 0.0_dp  !! V gathers and the energy kernels
      real(dp) :: seconds_operands(UCCSD_T_NCASE) = 0.0_dp  !! left operands of the fused products (slice copies)
      real(dp) :: flops_gemm(UCCSD_T_NCASE) = 0.0_dp      !! 2 m n k of the products
      integer(int64) :: ntriples(UCCSD_T_NCASE) = 0       !! occupied triples computed
      integer(int64) :: ntiles(UCCSD_T_NCASE) = 0         !! tiles (energy launches)
      integer(int64) :: nslices(UCCSD_T_NCASE) = 0        !! slices built
      integer(int64) :: ncap(UCCSD_T_NCASE) = 0           !! triples a tile holds
      integer(int64) :: bytes(UCCSD_T_NCASE) = 0          !! device bytes the case mapped (DEVICE MEMORY)
      integer :: nslot(UCCSD_T_NCASE) = 0                 !! slices cached (pair slots + single slots, mixed)
      integer :: nblock(UCCSD_T_NCASE) = 0                !! occupied orbitals per block (pair spin, mixed)
   end type trc_uccsd_triples_stats_t

contains

   subroutine uccsd_triples_dev_run(ints, amps, e_t, status, opts, stats)
      !! ---------------------------------------------------------------------
      !! the entry point
      !! ---------------------------------------------------------------------
      !! E(T) in Hartree from the DEVICE copies of `ints` and `amps`, the sum of the four spin cases (their parts in
      !! `stats%energy`). Refused, with `e_t` = 0 and the reason in `status`: unbuilt integrals, amplitudes missing or of
      !! other sizes, a budget below one triple, a plan that does not fit on the device, a GEMM dimension above
      !! 2^31-1, and a non-finite result.
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: e_t
      type(error_t), intent(out) :: status
      type(trc_uccsd_triples_dev_options_t), intent(in), optional :: opts
      type(trc_uccsd_triples_stats_t), intent(out), optional :: stats

      type(trc_uccsd_triples_dev_options_t) :: o
      type(trc_uccsd_triples_stats_t) :: st
      type(trc_linalg_t) :: la
      character(len=:), allocatable :: why
      integer :: noa, nob, nva, nvb, naux, c

      e_t = 0.0_dp
      if (present(opts)) o = opts
      why = inputs_refusal(ints, amps, o)
      if (len(why) > 0) then
         call status%set(ERROR_VALIDATION, "trc_uccsd_triples_dev: "//why)
         if (present(stats)) stats = st
         return
      end if
      noa = ints%spin(UCCSD_ALPHA)%no
      nva = ints%spin(UCCSD_ALPHA)%nv
      nob = ints%spin(UCCSD_BETA)%no
      nvb = ints%spin(UCCSD_BETA)%nv
      naux = ints%naux
      call la%init(1)
      associate (sa => ints%spin(UCCSD_ALPHA), sb => ints%spin(UCCSD_BETA))
         call same_spin_case(UCCSD_T_AAA, noa, nva, naux, sa%b_ov, sa%b_vv, sa%ooov, sa%ovov, amps%t1a, amps%t2aa, &
                             sa%eps_o, sa%eps_v, o, la, st, status)
         if (.not. status%has_error()) then
            call same_spin_case(UCCSD_T_BBB, nob, nvb, naux, sb%b_ov, sb%b_vv, sb%ooov, sb%ovov, amps%t1b, amps%t2bb, &
                                sb%eps_o, sb%eps_v, o, la, st, status)
         end if
         ! aab: pair alpha, single beta; (pair oo|single ov) = ooov_ab, (single oo|pair ov) = ooov_ba
         if (.not. status%has_error()) then
            call mixed_case(UCCSD_T_AAB, noa, nva, nob, nvb, naux, sa%b_ov, sa%b_vv, sa%ooov, sa%ovov, amps%t1a, &
                            amps%t2aa, sa%eps_o, sa%eps_v, sb%b_ov, sb%b_vv, amps%t1b, sb%eps_o, sb%eps_v, &
                            ints%ooov_ab, ints%ooov_ba, noa, nob, nva, nvb, amps%t2ab, ints%ovov_ab, .false., o, la, &
                            st, status)
         end if
         ! abb: pair beta, single alpha; t2ab and ovov_ab read transposed
         if (.not. status%has_error()) then
            call mixed_case(UCCSD_T_ABB, nob, nvb, noa, nva, naux, sb%b_ov, sb%b_vv, sb%ooov, sb%ovov, amps%t1b, &
                            amps%t2bb, sb%eps_o, sb%eps_v, sa%b_ov, sa%b_vv, amps%t1a, sa%eps_o, sa%eps_v, &
                            ints%ooov_ba, ints%ooov_ab, noa, nob, nva, nvb, amps%t2ab, ints%ovov_ab, .true., o, la, &
                            st, status)
         end if
      end associate
      call la%release()
      if (present(stats)) stats = st
      if (status%has_error()) return
      e_t = 0.0_dp
      do c = 1, UCCSD_T_NCASE
         e_t = e_t + st%energy(c)
      end do
      if (.not. abs(e_t) <= huge(1.0_dp)) then
         e_t = 0.0_dp
         call status%set(ERROR_VALIDATION, "trc_uccsd_triples_dev: E(T) is NaN or infinite (a zero denominator or a "// &
                         "non-finite amplitude or integral)")
         return
      end if
      if (o%verbose) call log_summary(st, e_t)
   end subroutine uccsd_triples_dev_run

   function inputs_refusal(ints, amps, o) result(why)
      !! Empty when the inputs can be used, else the reason
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      type(trc_uccsd_triples_dev_options_t), intent(in) :: o
      character(len=:), allocatable :: why

      why = ""
      if (ints%stamp == 0 .or. .not. allocated(ints%spin(UCCSD_ALPHA)%b_vv) .or. &
          .not. allocated(ints%spin(UCCSD_BETA)%b_vv) .or. .not. allocated(ints%ovov_ab)) then
         why = "the integral blocks are empty (no successful build)"
      else if (.not. allocated(amps%t1a) .or. .not. allocated(amps%t2ab)) then
         why = "the amplitudes are not allocated"
      else if (amps%noa /= ints%spin(UCCSD_ALPHA)%no .or. amps%nva /= ints%spin(UCCSD_ALPHA)%nv .or. &
               amps%nob /= ints%spin(UCCSD_BETA)%no .or. amps%nvb /= ints%spin(UCCSD_BETA)%nv) then
         why = "the amplitudes and the integrals differ in their orbital counts"
      else if (o%budget_bytes < 0 .or. o%tile_triples < 0 .or. o%slice_bytes < 0) then
         why = "a negative budget, tile or slice size"
      else if (too_wide(ints%spin(UCCSD_ALPHA)%no, ints%spin(UCCSD_ALPHA)%nv, ints%spin(UCCSD_BETA)%no, &
                        ints%spin(UCCSD_BETA)%nv)) then
         why = "a GEMM dimension would pass 2^31-1"
      end if
      if (len(why) > 0) why = trim(why)//" (alpha o "//to_string(ints%spin(UCCSD_ALPHA)%no)//" v "// &
                              to_string(ints%spin(UCCSD_ALPHA)%nv)//", beta o "//to_string(ints%spin(UCCSD_BETA)%no)// &
                              " v "//to_string(ints%spin(UCCSD_BETA)%nv)//")"
   end function inputs_refusal

   pure function too_wide(noa, nva, nob, nvb) result(wide)
      !! Whether a GEMM dimension or leading dimension (at most max(nv)^2 (max(nv) + max(no)) in 32 bits) passes 2^31-1
      integer, intent(in) :: noa, nva, nob, nvb
      logical :: wide
      integer(int64) :: v, n

      v = max(nva, nvb)
      n = max(noa, nob)
      wide = v*v*(v + n) > int(huge(0_int32), int64)
   end function too_wide

   function cache_bytes(requested, other) result(bytes)
      !! Bytes for the slice cache: `requested` when above 0; else SLICE_FREE_FRACTION of the free device memory (and
      !! never closer than SLICE_RESERVE to all of it) less `other`, the rest of the plan; DEFAULT_SLICE_BYTES when the
      !! free memory is unknown (trc_rccsd_triples_ijk's rule)
      integer(int64), intent(in) :: requested, other
      integer(int64) :: bytes
      integer(int64) :: free

      if (requested > 0) then
         bytes = requested
         return
      end if
      bytes = DEFAULT_SLICE_BYTES
      free = device_memory_free_bytes()
      if (free > 0) bytes = max(min(int(SLICE_FREE_FRACTION*real(free, dp), int64), free - SLICE_RESERVE) - other, 0_int64)
   end function cache_bytes

   function tile_capacity(o, per_triple, most, what, status) result(ncap)
      !! Triples a tile holds: `tile_triples`, else the budget over `per_triple`, at most `most`; 0 with `status` set when
      !! an explicit budget does not hold one triple
      type(trc_uccsd_triples_dev_options_t), intent(in) :: o
      integer(int64), intent(in) :: per_triple, most
      character(len=*), intent(in) :: what
      type(error_t), intent(inout) :: status
      integer(int64) :: ncap
      integer(int64) :: budget

      if (o%tile_triples > 0) then
         ncap = min(o%tile_triples, most)
         return
      end if
      budget = max(DEFAULT_BUDGET, per_triple)
      if (o%budget_bytes > 0) budget = o%budget_bytes
      ncap = min(budget/per_triple, most)
      if (ncap < 1) then
         call status%set(ERROR_VALIDATION, "trc_uccsd_triples_dev: "//what//": the budget of "//to_string(budget)// &
                         " bytes does not hold one occupied triple ("//to_string(per_triple)//" bytes)")
         ncap = 0
      end if
   end function tile_capacity

   pure function pair_index(p, q) result(n)
      !! The position of the pair p < q in the order q = 2..n, p = 1..q-1
      integer, intent(in) :: p, q
      integer(int64) :: n

      n = int(q - 1, int64)*(q - 2)/2 + p
   end function pair_index

   pure function uccsd_triples_dev_triple_bytes(icase, nva, nvb) result(b)
      !! Bytes one occupied triple of spin case `icase` costs in the tile budget (`budget_bytes`): 8 nv^3 for a same-spin
      !! case (the tile Q), 16 nvp^2 nvs for a mixed one (its two frames q1 and q2); the least budget that case accepts
      integer, intent(in) :: icase, nva, nvb   !! the spin case and the active alpha and beta virtual counts
      integer(int64) :: b

      select case (icase)
      case (UCCSD_T_AAA)
         b = 8_int64*int(nva, int64)**3
      case (UCCSD_T_BBB)
         b = 8_int64*int(nvb, int64)**3
      case (UCCSD_T_AAB)
         b = 16_int64*int(nva, int64)*nva*nvb
      case default
         b = 16_int64*int(nvb, int64)*nvb*nva
      end select
   end function uccsd_triples_dev_triple_bytes

   pure function pair_index_p(n, p, q) result(r)
      !! The position of the pair p < q in the order p = 1..n-1, q = p+1..n: the pairs of one p are consecutive in q
      !$acc routine seq
      integer, intent(in) :: n, p, q
      integer(int64) :: r

      r = int(p - 1, int64)*n - int(p - 1, int64)*p/2 + (q - p)
   end function pair_index_p

   pure function same_other_bytes(no, nv, naux, ncap) result(b)
      !! Bytes of a same-spin case less its slices (DEVICE MEMORY)
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(in) :: ncap
      integer(int64) :: b
      integer(int64) :: o8, v8

      o8 = no
      v8 = nv
      b = 8_int64*(o8*(o8 - 1)/2*v8*(v8 + o8) + 2_int64*v8*v8*(v8 + o8) + 2_int64*(v8 + o8)*v8*min(ncap, o8 - 2) + &
                   v8*naux + ncap*(v8**3 + 4_int64*v8*v8 + 4_int64*v8 + 1)) + 12_int64*ncap
   end function same_other_bytes

   pure function mixed_other_bytes(nop, nvp, nos, nvs, naux, ncap) result(b)
      !! Bytes of a mixed case less its slices (DEVICE MEMORY)
      integer, intent(in) :: nop, nvp, nos, nvs, naux
      integer(int64), intent(in) :: ncap
      integer(int64) :: b
      integer(int64) :: op, vp, os, vs

      op = nop
      vp = nvp
      os = nos
      vs = nvs
      b = 8_int64*((vp + op)*vs*os*op + vp*(vs + os)*op*os + op*(op - 1)/2*vp*(vp + op) + vp*vp*vs + max(vp, vs)*naux + &
                   2_int64*(vp*vp*(vp + op) + vp*vs*(vs + os)) + 2_int64*min(ncap, os)*((vp + op)*vs + (vs + os)*vp) + &
                   ncap*(2_int64*vp*vp*vs + vp*vp + 3_int64*vp*vs + 2_int64*vp + 2_int64*vs + 1)) + 12_int64*ncap
   end function mixed_other_bytes

   ! TODO(JORGE): fix: 16 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine same_spin_case(icase, no, nv, naux, b_ov, b_vv, ooov, ovov, t1, t2, eps_o, eps_v, o, la, st, status)
      !! ---------------------------------------------------------------------
      !! the same-spin case (aaa or bbb), module header SAME SPIN
      !! ---------------------------------------------------------------------
      integer, intent(in) :: icase, no, nv, naux
      real(dp), intent(in) :: b_ov(int(no, int64)*nv, naux), b_vv(int(nv, int64)*nv, naux)
      real(dp), intent(in) :: ooov(no, no, no, nv), ovov(no, nv, no, nv), t1(no, nv), t2(no, no, nv, nv)
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      type(trc_uccsd_triples_dev_options_t), intent(in) :: o
      type(trc_linalg_t), intent(in) :: la
      type(trc_uccsd_triples_stats_t), intent(inout) :: st
      type(error_t), intent(inout) :: status

      real(dp), allocatable :: xpack(:), gs(:), bo(:), q(:), lw(:), rw(:), vm(:), vt(:), part(:), col(:), etrip(:)
      real(dp), allocatable :: e3(:, :, :)
      integer, allocatable :: trip(:, :), slot_orb(:)
      integer(int64) :: nv3, slot, npair, ntot, ncap, nrun, other, avail, nfit, need
      integer :: nblock, nbl, nslot, ib, jb, kb, i, j, k, k0, klast, n, nt, pos, li, lj
      real(dp) :: e
      type(timer_type) :: clock, whole

      if (no < 3) return   ! no i < j < k: zero, and nothing is mapped or launched
      call la%sync()
      call whole%start()
      nv3 = int(nv, int64)**3
      slot = int(nv, int64)*nv*(nv + no)
      npair = int(no, int64)*(no - 1)/2
      ntot = int(no, int64)*(no - 1)*(no - 2)/6
      ncap = tile_capacity(o, uccsd_triples_dev_triple_bytes(icase, nv, nv), ntot, UCCSD_T_CASE_NAME(icase), status)
      if (ncap < 1) return
      nrun = min(ncap, int(no - 2, int64))   ! the longest run of k at one (i,j)
      other = same_other_bytes(no, nv, naux, ncap)
      avail = cache_bytes(o%slice_bytes, other)
      nfit = avail/(8_int64*slot)   ! slot counts elements, the budget bytes
      if (nfit >= no) then
         nblock = no
         nslot = no
      else
         nblock = int(max(1_int64, nfit/3))
         nslot = 3*nblock
      end if
      nbl = (no + nblock - 1)/nblock
      need = other + 8_int64*nslot*slot
      if (.not. device_memory_fits(status, "trc_uccsd_triples_dev: the "//UCCSD_T_CASE_NAME(icase)//" scratch (o "// &
                                   to_string(no)//", v "//to_string(nv)//", "//to_string(nslot)//" slices, "// &
                                   to_string(ncap)//" triples a tile)", need, &
                                   hint="lower the (T) tile budget or the slice cache")) return

      allocate (xpack(npair*nv*(nv + no)), gs(nslot*slot), bo(int(nv, int64)*naux), q(nv3*ncap), lw(2_int64*slot), &
                rw(2_int64*(nv + no)*nv*nrun))
      allocate (vm(3_int64*nv*nv*ncap), vt(3_int64*nv*ncap), part(int(nv, int64)*nv*ncap), col(nv*ncap), etrip(ncap))
      allocate (trip(3, ncap), slot_orb(nslot), e3(no, no, no))
      ! host mirrors that receive `update self` are touched first (gh200: an untouched page is a slow transfer)
      etrip = 0.0_dp
      trip = 0
      slot_orb = 0
      e3 = 0.0_dp
      !$acc enter data create(xpack, gs, bo, q, lw, rw, vm, vt, part, col, etrip, trip)
      st%bytes(icase) = need
      st%ncap(icase) = ncap
      st%nslot(icase) = nslot
      st%nblock(icase) = nblock

      call la%sync()
      call clock%start()
      call kernel_pack_same(no, nv, npair, t2, ooov, xpack)
      call la%sync()
      st%seconds_pack(icase) = st%seconds_pack(icase) + clock%get_elapsed_time()

      nt = 0
      li = 0
      lj = 0
      do ib = 1, nbl
         do jb = ib, nbl
            do kb = jb, nbl
               if (.not. same_blocks_have_triples(ib, jb, kb)) cycle
               ! every slice this block triple reads, in the slots of its block (a block repeated takes the first role)
               call la%sync()
               call clock%start()
               do i = 1, no
                  pos = same_slot(i, ib, jb, kb)
                  if (pos == 0) cycle
                  if (slot_orb(pos) == i) cycle
                  call build_same_slice(no, nv, naux, i, b_ov, b_vv, t2, bo, gs(1 + (pos - 1)*slot), la)
                  slot_orb(pos) = i
                  st%nslices(icase) = st%nslices(icase) + 1
               end do
               call la%sync()
               st%seconds_slices(icase) = st%seconds_slices(icase) + clock%get_elapsed_time()
               do i = block_first(ib), block_last(ib)
                  do j = max(i + 1, block_first(jb)), block_last(jb)
                     k0 = max(j + 1, block_first(kb))
                     klast = block_last(kb)
                     if (k0 > klast) cycle
                     ! [B_i | B_j], the left operand of the pair's fused product (a slice is the same in any slot)
                     call la%sync()
                     call clock%start()
                     if (li /= i) call kernel_copy(slot, gs(1 + (same_slot(i, ib, jb, kb) - 1)*slot), lw)
                     if (lj /= j) call kernel_copy(slot, gs(1 + (same_slot(j, ib, jb, kb) - 1)*slot), lw(1 + slot))
                     li = i
                     lj = j
                     call la%sync()
                     st%seconds_operands(icase) = st%seconds_operands(icase) + clock%get_elapsed_time()
                     ! runs of consecutive k, cut where the tile is full
                     do while (k0 <= klast)
                        n = int(min(int(klast - k0 + 1, int64), ncap - nt))
                        do k = 1, n
                           trip(:, nt + k) = [i, j, k0 + k - 1]
                        end do
                        call same_products(no, nv, i, j, k0, n, nt, xpack, gs, slot, same_slot(k0, ib, jb, kb), lw, &
                                           rw, q, la, st, icase)
                        nt = nt + n
                        k0 = k0 + n
                        if (nt == ncap) call same_flush()
                     end do
                  end do
               end do
            end do
         end do
      end do
      if (nt > 0) call same_flush()

      e = 0.0_dp
      do i = 1, no
         do j = i + 1, no
            do k = j + 1, no
               e = e + e3(i, j, k)
            end do
         end do
      end do
      st%energy(icase) = 0.25_dp*e
      !$acc exit data delete(xpack, gs, bo, q, lw, rw, vm, vt, part, col, etrip, trip)
      deallocate (xpack, gs, bo, q, lw, rw, vm, vt, part, col, etrip, trip, slot_orb, e3)
      call la%sync()
      st%seconds(icase) = whole%get_elapsed_time()

   contains

      subroutine same_flush()
         !! The energy of the `nt` triples of the tile, to e3 at (i,j,k)
         integer :: s

         call la%sync()
         call clock%start()
         !$acc update device(trip(1:3, 1:nt))
         call kernel_gather_v_same(no, nv, nt, ncap, ovov, t1, trip, vm, vt)
         call kernel_rows_same(no, nv, nt, ncap, q, vm, vt, eps_o, eps_v, trip, part)
         call kernel_run_sums(nv, int(nv, int64)*nt, int(nv, int64)*nv*ncap, part, int(nv, int64)*ncap, col)
         call kernel_run_sums(nv, int(nt, int64), int(nv, int64)*ncap, col, ncap, etrip)
         !$acc update self(etrip(1:nt))
         do s = 1, nt
            e3(trip(1, s), trip(2, s), trip(3, s)) = etrip(s)
         end do
         call la%sync()
         st%seconds_energy(icase) = st%seconds_energy(icase) + clock%get_elapsed_time()
         st%ntriples(icase) = st%ntriples(icase) + nt
         st%ntiles(icase) = st%ntiles(icase) + 1
         nt = 0
      end subroutine same_flush

      pure function block_first(b) result(n)
         integer, intent(in) :: b
         integer :: n
         n = (b - 1)*nblock + 1
      end function block_first

      pure function block_last(b) result(n)
         integer, intent(in) :: b
         integer :: n
         n = min(b*nblock, no)
      end function block_last

      pure function same_blocks_have_triples(ib, jb, kb) result(has)
         !! Whether some i < j < k has i in IB, j in JB and k in KB (IB <= JB <= KB)
         integer, intent(in) :: ib, jb, kb
         logical :: has
         integer :: jmin, kmin

         jmin = max(block_first(ib) + 1, block_first(jb))
         kmin = max(jmin + 1, block_first(kb))
         has = jmin <= block_last(jb) .and. kmin <= block_last(kb)
      end function same_blocks_have_triples

      pure function same_slot(orb, ib, jb, kb) result(pos)
         !! The slot of orbital `orb` while the block triple (ib,jb,kb) runs: its block's run of slots, the first role
         !! of a repeated block; 0 if the orbital is in none of the three blocks
         integer, intent(in) :: orb, ib, jb, kb
         integer :: pos
         integer :: ob, role

         ob = (orb - 1)/nblock + 1
         if (ob == ib) then
            role = 1
         else if (ob == jb) then
            role = 2
         else if (ob == kb) then
            role = 3
         else
            pos = 0
            return
         end if
         pos = (role - 1)*nblock + orb - block_first(ob) + 1
      end function same_slot

   end subroutine same_spin_case

   ! TODO(JORGE): fix: 10 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine build_same_slice(no, nv, naux, r, b_ov, b_vv, t2, bo, g, la)
      !! B_r((c,b),K') = [(rc|be) | t2(m,r,b,c)]: the integral columns are ONE GEMM of the gathered rows bo(c,P) =
      !! b_ov(r,c;P) against b_vv read in place, the t2 columns a gather
      integer, intent(in) :: no, nv, naux, r
      real(dp), intent(in) :: b_ov(int(no, int64)*nv*naux), b_vv(int(nv, int64)*nv*naux), t2(int(no, int64)*no*nv*nv)
      real(dp), intent(inout) :: bo(int(nv, int64)*naux)
      real(dp), intent(inout) :: g(int(nv, int64)*nv*(nv + no))
      type(trc_linalg_t), intent(in) :: la

      call kernel_gather_bo(no, nv, naux, r, b_ov, bo)
      call la%gemm("N", "T", nv, nv*nv, naux, 1.0_dp, bo, nv, b_vv, nv*nv, 0.0_dp, g, nv)
      call kernel_slice_t2_same(no, nv, r, t2, g)
   end subroutine build_same_slice

   ! TODO(JORGE): fix: 17 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine same_products(no, nv, i, j, k0, n, nt, xpack, gs, slot, sk0, lw, rw, q, la, st, icase)
      !! Qt of the run (i, j, k0..k0+n-1) at tile entries nt+1..nt+n: the fused product [B_i | B_j] [X_jk ; -X_ik] over
      !! the run (one GEMM, k = 2 (nv + no)), then + B_k X_ij, one strided batch over the run's slots (from `sk0`)
      integer, intent(in) :: no, nv, i, j, k0, n, nt, sk0, icase
      real(dp), intent(in) :: xpack(*), gs(*), lw(*)
      integer(int64), intent(in) :: slot
      real(dp), intent(inout) :: rw(*), q(*)
      type(trc_linalg_t), intent(in) :: la
      type(trc_uccsd_triples_stats_t), intent(inout) :: st

      type(timer_type) :: clock
      type(trc_gemm_batch_t) :: g
      integer(int64) :: qb, xblk, nv3
      integer :: kk

      kk = nv + no
      xblk = int(kk, int64)*nv
      nv3 = int(nv, int64)**3
      qb = 1 + int(nt, int64)*nv3
      call la%sync()
      call clock%start()
      call kernel_run_operand_same(no, nv, i, j, k0, n, xpack, rw)
      call la%gemm("N", "N", nv*nv, nv*n, 2*kk, 1.0_dp, lw, nv*nv, rw, 2*kk, 0.0_dp, q(qb), nv*nv)
      g = trc_gemm_batch(nv*nv, nv, kk, n, lda=nv*nv, ldb=kk, ldc=nv*nv, sa=slot, sb=0_int64, sc=nv3)
      call la%gemm_batched(g, gs(1 + (sk0 - 1)*slot), xpack(1 + (pair_index_p(no, i, j) - 1)*xblk), q(qb), beta=1.0_dp)
      call la%sync()
      st%seconds_gemm(icase) = st%seconds_gemm(icase) + clock%get_elapsed_time()
      st%flops_gemm(icase) = st%flops_gemm(icase) + 6.0_dp*real(nv, dp)**3*kk*n
   end subroutine same_products

   ! TODO(JORGE): fix: 32 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine mixed_case(icase, nop, nvp, nos, nvs, naux, b_ov_p, b_vv_p, ooov_p, ovov_p, t1p, t2pp, eps_op, eps_vp, &
                         b_ov_s, b_vv_s, t1s, eps_os, eps_vs, ooov_ps, ooov_sp, n1, n2, n3, n4, t2ab, ovov_ab, swap, &
                         o, la, st, status)
      !! ---------------------------------------------------------------------
      !! the mixed case (aab, or abb with the spins swapped), module header MIXED
      !! ---------------------------------------------------------------------
      !! (n1, n2, n3, n4) = (noa, nob, nva, nvb) whatever the case: the shapes of t2ab (noa, nob, nva, nvb) and of
      !! ovov_ab (noa, nva, nob, nvb), which `swap` (abb) reads transposed
      integer, intent(in) :: icase, nop, nvp, nos, nvs, naux, n1, n2, n3, n4
      real(dp), intent(in) :: b_ov_p(int(nop, int64)*nvp, naux), b_vv_p(int(nvp, int64)*nvp, naux)
      real(dp), intent(in) :: ooov_p(nop, nop, nop, nvp), ovov_p(nop, nvp, nop, nvp), t1p(nop, nvp)
      real(dp), intent(in) :: t2pp(nop, nop, nvp, nvp), eps_op(nop), eps_vp(nvp)
      real(dp), intent(in) :: b_ov_s(int(nos, int64)*nvs, naux), b_vv_s(int(nvs, int64)*nvs, naux)
      real(dp), intent(in) :: t1s(nos, nvs), eps_os(nos), eps_vs(nvs)
      real(dp), intent(in) :: ooov_ps(nop, nop, nos, nvs), ooov_sp(nos, nos, nop, nvp)
      real(dp), intent(in) :: t2ab(n1, n2, n3, n4), ovov_ab(n1, n3, n2, n4)
      logical, intent(in) :: swap
      type(trc_uccsd_triples_dev_options_t), intent(in) :: o
      type(trc_linalg_t), intent(in) :: la
      type(trc_uccsd_triples_stats_t), intent(inout) :: st
      type(error_t), intent(inout) :: status

      real(dp), allocatable :: b1(:), a3(:), a2(:), gp(:), gk(:), spare(:), bo(:), q1(:), q2(:), l1(:), l3(:), r1(:), r3(:)
      real(dp), allocatable :: vmm(:), vpc(:), vtp(:), vts(:), part(:), col(:), etrip(:), e3(:, :, :)
      integer, allocatable :: trip(:, :), pslot_orb(:), sslot_orb(:)
      integer(int64) :: sp, sk, npair, ncap, nrun, other, avail, need, per_q, per_t, np_fit, la1, lb3
      integer :: nbp, nbs, nblp, nbls, nslot_p, nslot_s, ib, jb, kb, i, j, k0, klast, n, nt, pos, li, lj, s
      real(dp) :: e
      type(timer_type) :: clock, whole

      if (nop < 2 .or. nos < 1) return   ! no pair i < j: zero, and nothing is mapped or launched
      call la%sync()
      call whole%start()
      la1 = int(nvp, int64)*nvp*(nvp + nop)   ! A1 of a pair slot
      lb3 = int(nvp, int64)*nvs*(nvs + nos)   ! B3 of a pair slot
      sp = la1 + lb3
      sk = int(nvp + nop, int64)*nvp*nvs
      npair = int(nop, int64)*(nop - 1)/2
      per_q = int(nvp, int64)*nvp*nvs
      per_t = uccsd_triples_dev_triple_bytes(icase, merge(nvs, nvp, swap), merge(nvp, nvs, swap))   ! abb: pair spin beta
      ncap = tile_capacity(o, per_t, npair*nos, UCCSD_T_CASE_NAME(icase), status)
      if (ncap < 1) return
      nrun = min(ncap, int(nos, int64))   ! the longest run of K at one (i,j)
      other = mixed_other_bytes(nop, nvp, nos, nvs, naux, ncap)
      avail = cache_bytes(o%slice_bytes, other)
      ! sp and sk count elements, the budget bytes
      if (8_int64*(nop*sp + sk) <= avail) then
         nbp = nop
         nbs = int(max(1_int64, min(int(nos, int64), (avail - 8_int64*nop*sp)/(8_int64*sk))))
      else
         nbs = int(max(1_int64, min(int(nos, int64), (avail/2)/(8_int64*sk))))
         np_fit = max(avail - 8_int64*nbs*sk, 0_int64)/(8_int64*sp)
         nbp = int(max(1_int64, min(int(nop - 1, int64), np_fit/2)))
      end if
      nblp = (nop + nbp - 1)/nbp
      nbls = (nos + nbs - 1)/nbs
      nslot_p = merge(nop, 2*nbp, nblp == 1)
      nslot_s = nbs
      need = other + 8_int64*(nslot_p*sp + nslot_s*sk)
      if (.not. device_memory_fits(status, "trc_uccsd_triples_dev: the "//UCCSD_T_CASE_NAME(icase)//" scratch (pair o "// &
                                   to_string(nop)//" v "//to_string(nvp)//", single o "//to_string(nos)//" v "// &
                                   to_string(nvs)//", "//to_string(nslot_p)//" + "//to_string(nslot_s)//" slices, "// &
                                   to_string(ncap)//" triples a tile)", need, &
                                   hint="lower the (T) tile budget or the slice cache")) return

      allocate (b1(int(nvp + nop, int64)*nvs*nos*nop), a3(int(nvp, int64)*(nvs + nos)*nop*nos), &
                a2(npair*nvp*(nvp + nop)), gp(nslot_p*sp), gk(nslot_s*sk), spare(per_q), &
                bo(int(max(nvp, nvs), int64)*naux), q1(per_q*ncap), q2(per_q*ncap), l1(2_int64*la1), l3(2_int64*lb3), &
                r1(2_int64*(nvp + nop)*nvs*nrun), r3(2_int64*(nvs + nos)*nvp*nrun))
      allocate (vmm(int(nvp, int64)*nvp*ncap), vpc(2_int64*nvp*nvs*ncap), vtp(2_int64*nvp*ncap), vts(nvs*ncap), &
                part(int(nvp, int64)*nvs*ncap), col(nvs*ncap), etrip(ncap))
      allocate (trip(3, ncap), pslot_orb(nslot_p), sslot_orb(nslot_s), e3(nop, nop, nos))
      etrip = 0.0_dp
      trip = 0
      pslot_orb = 0
      sslot_orb = 0
      e3 = 0.0_dp
      !$acc enter data create(b1, a3, a2, gp, gk, spare, bo, q1, q2, l1, l3, r1, r3, vmm, vpc, vtp, vts, part, col, etrip, trip)
      st%bytes(icase) = need
      st%ncap(icase) = ncap
      st%nslot(icase) = nslot_p + nslot_s
      st%nblock(icase) = nbp

      call la%sync()
      call clock%start()
      call kernel_pack_b1(nop, nvp, nos, nvs, n1, n2, n3, n4, t2ab, ooov_ps, swap, b1)
      call kernel_pack_a3(nop, nvp, nos, nvs, n1, n2, n3, n4, t2ab, ooov_sp, swap, a3)
      call kernel_pack_a2(nop, nvp, npair, t2pp, ooov_p, a2)
      call la%sync()
      st%seconds_pack(icase) = st%seconds_pack(icase) + clock%get_elapsed_time()

      nt = 0
      li = 0
      lj = 0
      do ib = 1, nblp
         do jb = ib, nblp
            if (max(pblock_first(ib) + 1, pblock_first(jb)) > pblock_last(jb)) cycle   ! no pair i < j here
            do kb = 1, nbls
               call la%sync()
               call clock%start()
               do i = 1, nop
                  pos = pair_slot(i, ib, jb)
                  if (pos == 0) cycle
                  if (pslot_orb(pos) == i) cycle
                  call build_pair_slice(nop, nvp, nos, nvs, naux, i, b_ov_p, b_vv_p, b_vv_s, t2pp, n1, n2, n3, n4, t2ab, &
                                        swap, bo, gp(1 + (pos - 1)*sp), la)
                  pslot_orb(pos) = i
                  st%nslices(icase) = st%nslices(icase) + 1
               end do
               do k0 = sblock_first(kb), sblock_last(kb)
                  pos = k0 - sblock_first(kb) + 1
                  if (sslot_orb(pos) == k0) cycle
                  call build_single_slice(nop, nvp, nos, nvs, naux, k0, b_vv_p, b_ov_s, n1, n2, n3, n4, t2ab, swap, bo, &
                                          spare, gk(1 + (pos - 1)*sk), la)
                  sslot_orb(pos) = k0
                  st%nslices(icase) = st%nslices(icase) + 1
               end do
               call la%sync()
               st%seconds_slices(icase) = st%seconds_slices(icase) + clock%get_elapsed_time()
               do i = pblock_first(ib), pblock_last(ib)
                  do j = max(i + 1, pblock_first(jb)), pblock_last(jb)
                     ! [A1_i | A1_j] and [B3_i | B3_j], the left operands of the pair's fused products
                     call la%sync()
                     call clock%start()
                     if (li /= i) then
                        pos = pair_slot(i, ib, jb)
                        call kernel_copy(la1, gp(1 + (pos - 1)*sp), l1)
                        call kernel_copy(lb3, gp(1 + (pos - 1)*sp + la1), l3)
                     end if
                     if (lj /= j) then
                        pos = pair_slot(j, ib, jb)
                        call kernel_copy(la1, gp(1 + (pos - 1)*sp), l1(1 + la1))
                        call kernel_copy(lb3, gp(1 + (pos - 1)*sp + la1), l3(1 + lb3))
                     end if
                     li = i
                     lj = j
                     call la%sync()
                     st%seconds_operands(icase) = st%seconds_operands(icase) + clock%get_elapsed_time()
                     ! runs of consecutive K at (i,j), cut at the end of the block KB or where the tile is full
                     k0 = sblock_first(kb)
                     klast = sblock_last(kb)
                     do while (k0 <= klast)
                        n = int(min(int(klast - k0 + 1, int64), ncap - nt))
                        do s = 1, n
                           trip(:, nt + s) = [i, j, k0 + s - 1]
                        end do
                        call mixed_products(nop, nvp, nos, nvs, i, j, k0, n, nt, b1, a3, a2, gk, sk, l1, l3, r1, r3, &
                                            k0 - sblock_first(kb) + 1, q1, q2, la, st, icase)
                        nt = nt + n
                        k0 = k0 + n
                        if (nt == ncap) call mixed_flush()
                     end do
                  end do
               end do
            end do
         end do
      end do
      if (nt > 0) call mixed_flush()

      e = 0.0_dp
      do k0 = 1, nos
         do i = 1, nop
            do j = i + 1, nop
               e = e + e3(i, j, k0)
            end do
         end do
      end do
      st%energy(icase) = 0.25_dp*e
      !$acc exit data delete(b1, a3, a2, gp, gk, spare, bo, q1, q2, l1, l3, r1, r3, vmm, vpc, vtp, vts, part, col, etrip, trip)
      deallocate (b1, a3, a2, gp, gk, spare, bo, q1, q2, l1, l3, r1, r3, vmm, vpc, vtp, vts, part, col, etrip, trip, &
                  pslot_orb, sslot_orb, e3)
      call la%sync()
      st%seconds(icase) = whole%get_elapsed_time()

   contains

      subroutine mixed_flush()
         !! The energy of the `nt` triples of the tile, to e3 at (i,j,K)
         integer :: t

         call la%sync()
         call clock%start()
         !$acc update device(trip(1:3, 1:nt))
         call kernel_gather_v_mixed(nop, nvp, nos, nvs, nt, ncap, ovov_p, n1, n2, n3, n4, ovov_ab, swap, t1p, t1s, trip, &
                                    vmm, vpc, vtp, vts)
         call kernel_rows_mixed(nop, nvp, nos, nvs, nt, ncap, q1, q2, vmm, vpc, vtp, vts, eps_op, eps_vp, eps_os, eps_vs, &
                                trip, part)
         call kernel_run_sums(nvp, int(nvs, int64)*nt, int(nvp, int64)*nvs*ncap, part, int(nvs, int64)*ncap, col)
         call kernel_run_sums(nvs, int(nt, int64), int(nvs, int64)*ncap, col, ncap, etrip)
         !$acc update self(etrip(1:nt))
         do t = 1, nt
            e3(trip(1, t), trip(2, t), trip(3, t)) = etrip(t)
         end do
         call la%sync()
         st%seconds_energy(icase) = st%seconds_energy(icase) + clock%get_elapsed_time()
         st%ntriples(icase) = st%ntriples(icase) + nt
         st%ntiles(icase) = st%ntiles(icase) + 1
         nt = 0
      end subroutine mixed_flush

      pure function pblock_first(b) result(n)
         integer, intent(in) :: b
         integer :: n
         n = (b - 1)*nbp + 1
      end function pblock_first

      pure function pblock_last(b) result(n)
         integer, intent(in) :: b
         integer :: n
         n = min(b*nbp, nop)
      end function pblock_last

      pure function sblock_first(b) result(n)
         integer, intent(in) :: b
         integer :: n
         n = (b - 1)*nbs + 1
      end function sblock_first

      pure function sblock_last(b) result(n)
         integer, intent(in) :: b
         integer :: n
         n = min(b*nbs, nos)
      end function sblock_last

      pure function pair_slot(orb, ib, jb) result(pos)
         !! The pair slot of orbital `orb` while the block pair (ib,jb) runs (first role of a repeated block); 0 if it is
         !! in neither block
         integer, intent(in) :: orb, ib, jb
         integer :: pos
         integer :: ob, role

         ob = (orb - 1)/nbp + 1
         if (ob == ib) then
            role = 1
         else if (ob == jb) then
            role = 2
         else
            pos = 0
            return
         end if
         pos = (role - 1)*nbp + orb - pblock_first(ob) + 1
      end function pair_slot

   end subroutine mixed_case

   ! TODO(JORGE): fix: 19 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine build_pair_slice(nop, nvp, nos, nvs, naux, orb, b_ov_p, b_vv_p, b_vv_s, t2pp, n1, n2, n3, n4, t2ab, swap, &
                               bo, g, la)
      !! The pair slot of pair-spin orbital `orb`: A1((a,b),K') = [(oa|be) | t2pp(o,m,a,b)] at the start, then
      !! B3((b,C),K') = [(ob|CE) | t2m(o,M,b,C)]; each integral block ONE GEMM of bo(x,P) = b_ov_p(o,x;P) against a b_vv
      integer, intent(in) :: nop, nvp, nos, nvs, naux, orb, n1, n2, n3, n4
      real(dp), intent(in) :: b_ov_p(int(nop, int64)*nvp*naux), b_vv_p(int(nvp, int64)*nvp*naux)
      real(dp), intent(in) :: b_vv_s(int(nvs, int64)*nvs*naux), t2pp(int(nop, int64)*nop*nvp*nvp)
      real(dp), intent(in) :: t2ab(int(n1, int64)*n2*n3*n4)
      logical, intent(in) :: swap
      real(dp), intent(inout) :: bo(*)
      real(dp), intent(inout) :: g(int(nvp, int64)*nvp*(nvp + nop) + int(nvp, int64)*nvs*(nvs + nos))
      type(trc_linalg_t), intent(in) :: la
      integer(int64) :: offb

      offb = int(nvp, int64)*nvp*(nvp + nop)
      call kernel_gather_bo(nop, nvp, naux, orb, b_ov_p, bo)
      call la%gemm("N", "T", nvp, nvp*nvp, naux, 1.0_dp, bo, nvp, b_vv_p, nvp*nvp, 0.0_dp, g, nvp)
      call la%gemm("N", "T", nvp, nvs*nvs, naux, 1.0_dp, bo, nvp, b_vv_s, nvs*nvs, 0.0_dp, g(1 + offb), nvp)
      call kernel_slice_t2_pair(nop, nvp, nos, nvs, orb, t2pp, n1, n2, n3, n4, t2ab, swap, g)
   end subroutine build_pair_slice

   ! TODO(JORGE): fix: 18 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine build_single_slice(nop, nvp, nos, nvs, naux, kor, b_vv_p, b_ov_s, n1, n2, n3, n4, t2ab, swap, bo, spare, g, la)
      !! The single slot of single-spin orbital `kor`: B2_K^T((b,C),K') = [(eb|KC) | t2m(m,K,b,C)], the integral block
      !! one GEMM into `spare` ((e,b),C), then one kernel that transposes it beside the t2 columns
      integer, intent(in) :: nop, nvp, nos, nvs, naux, kor, n1, n2, n3, n4
      real(dp), intent(in) :: b_vv_p(int(nvp, int64)*nvp*naux), b_ov_s(int(nos, int64)*nvs*naux)
      real(dp), intent(in) :: t2ab(int(n1, int64)*n2*n3*n4)
      logical, intent(in) :: swap
      real(dp), intent(inout) :: bo(*)
      real(dp), intent(inout) :: spare(int(nvp, int64)*nvp*nvs)
      real(dp), intent(inout) :: g(int(nvp + nop, int64)*nvp*nvs)
      type(trc_linalg_t), intent(in) :: la

      call kernel_gather_bo(nos, nvs, naux, kor, b_ov_s, bo)
      call la%gemm("N", "T", nvp*nvp, nvs, naux, 1.0_dp, b_vv_p, nvp*nvp, bo, nvs, 0.0_dp, spare, nvp*nvp)
      call kernel_slice_single(nop, nvp, nos, nvs, kor, spare, n1, n2, n3, n4, t2ab, swap, g)
   end subroutine build_single_slice

   ! TODO(JORGE): fix: 24 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine mixed_products(nop, nvp, nos, nvs, i, j, k0, n, nt, b1, a3, a2, gk, sk, l1, l3, r1, r3, sk0, q1, q2, la, st, &
                             icase)
      !! The run (i, j, k0..k0+n-1) at tile entries nt+1..nt+n: G1 = [A1_i | A1_j] [B1_jK ; -B1_iK] into q1 and
      !! G3 = [B3_i | B3_j] [A3_jK^T ; -A3_iK^T] into q2, one GEMM each over the run; then G2 += B2_K A2_ij^T into q2, a
      !! strided batch over the run's single slots (from `sk0`)
      integer, intent(in) :: nop, nvp, nos, nvs, i, j, k0, n, nt, sk0, icase
      real(dp), intent(in) :: b1(*), a3(*), a2(*), gk(*), l1(*), l3(*)
      integer(int64), intent(in) :: sk
      real(dp), intent(inout) :: r1(*), r3(*), q1(*), q2(*)
      type(trc_linalg_t), intent(in) :: la
      type(trc_uccsd_triples_stats_t), intent(inout) :: st

      type(timer_type) :: clock
      type(trc_gemm_batch_t) :: g
      integer(int64) :: qb, per_q, a2blk
      integer :: kp, ks

      kp = nvp + nop
      ks = nvs + nos
      per_q = int(nvp, int64)*nvp*nvs
      a2blk = int(nvp, int64)*kp
      qb = 1 + int(nt, int64)*per_q
      call la%sync()
      call clock%start()
      call kernel_run_operand_b1(nop, nvp, nos, nvs, i, j, k0, n, b1, r1)
      call kernel_run_operand_a3(nop, nvp, nos, nvs, i, j, k0, n, a3, r3)
      call la%gemm("N", "N", nvp*nvp, nvs*n, 2*kp, 1.0_dp, l1, nvp*nvp, r1, 2*kp, 0.0_dp, q1(qb), nvp*nvp)
      call la%gemm("N", "N", nvp*nvs, nvp*n, 2*ks, 1.0_dp, l3, nvp*nvs, r3, 2*ks, 0.0_dp, q2(qb), nvp*nvs)
      g = trc_gemm_batch(nvp*nvs, nvp, kp, n, lda=nvp*nvs, ldb=kp, ldc=nvp*nvs, sa=sk, sb=0_int64, sc=per_q)
      call la%gemm_batched(g, gk(1 + (sk0 - 1)*sk), a2(1 + (pair_index(i, j) - 1)*a2blk), q2(qb), beta=1.0_dp)
      call la%sync()
      st%seconds_gemm(icase) = st%seconds_gemm(icase) + clock%get_elapsed_time()
      st%flops_gemm(icase) = st%flops_gemm(icase) + real(n, dp)*2.0_dp*real(nvp, dp)*nvp*nvs*(3.0_dp*kp + 2.0_dp*ks)
   end subroutine mixed_products

   subroutine log_summary(st, e_t)
      !! The verbose lines: per case its energy, triples, tiles, slices and device seconds by stage
      type(trc_uccsd_triples_stats_t), intent(in) :: st
      real(dp), intent(in) :: e_t
      character(len=300) :: line
      integer :: c

      write (line, "(a,f20.12)") "  uccsd (T) device: E(T) ", e_t
      call global_logger%info(trim(line))
      do c = 1, UCCSD_T_NCASE
         if (st%ntriples(c) == 0) then
            call global_logger%info("    "//UCCSD_T_CASE_NAME(c)//": no triples (zero)")
            cycle
         end if
         write (line, "(a,a,a,f18.12,a,i0,a,i0,a,i0,a,i0,a,f9.1,a)") "    ", UCCSD_T_CASE_NAME(c), ": E ", st%energy(c), &
            "  ", st%ntriples(c), " triples in ", st%ntiles(c), " tiles, ", st%nslices(c), " slices built in ", &
            st%nslot(c), " slots, scratch ", real(st%bytes(c), dp)/1.0e6_dp, " MB"
         call global_logger%info(trim(line))
         write (line, "(a,f9.4,a,f9.4,a,f9.4,a,f9.4,a,f9.4,a,f9.4)") "      seconds: all ", st%seconds(c), &
            "  packs ", st%seconds_pack(c), "  slices ", st%seconds_slices(c), "  operands ", st%seconds_operands(c), &
            "  gemms ", st%seconds_gemm(c), "  energy ", st%seconds_energy(c)
         call global_logger%info(trim(line))
         call global_logger%info("      flops: gemms "//si_string(st%flops_gemm(c), "FLOP")//" (" &
                                 //si_string(st%flops_gemm(c)/max(st%seconds_gemm(c), tiny(1.0_dp)), "FLOP/s")//")")
      end do
      ! The rate of the whole (T): the GEMM flops of every case over all the device seconds, so the share the
      ! energy kernels and the packs take shows as the gap to the per-case GEMM rates.
      call global_logger%info("    flops: gemms "//si_string(sum(st%flops_gemm), "FLOP")//" (" &
                              //si_string(sum(st%flops_gemm)/max(sum(st%seconds_gemm), tiny(1.0_dp)), "FLOP/s") &
                              //" in the gemms, " &
                              //si_string(sum(st%flops_gemm)/max(sum(st%seconds), tiny(1.0_dp)), "FLOP/s")//" over all)")
   end subroutine log_summary

   subroutine kernel_pack_same(no, nv, npair, t2, ooov, xpack)
      !! ---------------------------------------------------------------------
      !! the kernels: explicit-shape dummies, one `do concurrent` over ONE flattened
      !! index whose body calls an item routine of this module
      !! ---------------------------------------------------------------------
      !! xpack(K',a,pq) = X_pq = A_pq^T for every pair p < q, pairs in `pair_index_p` order
      integer, intent(in) :: no, nv
      integer(int64), intent(in) :: npair
      real(dp), intent(in) :: t2(no, no, nv, nv), ooov(no, no, no, nv)
      real(dp), intent(out) :: xpack(int(nv, int64)*(nv + no)*npair)
      integer(int64) :: t, n

      n = int(nv, int64)*(nv + no)*npair
      do concurrent(t=1:n)
         xpack(t) = pack_same_item(TRC_DC_INDEX(t), no, nv, t2, ooov)
      end do
   end subroutine kernel_pack_same

   subroutine kernel_copy(n, x, y)
      !! y(1:n) = x(1:n)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: y(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         y(t) = x(t)
      end do
   end subroutine kernel_copy

   subroutine kernel_run_operand_same(no, nv, i, j, k0, n, xpack, rw)
      !! rw(K'',a,s) = [X_jk(K',a) ; -X_ik(K',a)], k = k0 + s - 1: the right operand of the fused same-spin product
      integer, intent(in) :: no, nv, i, j, k0, n
      real(dp), intent(in) :: xpack(int(nv + no, int64)*nv*no*(no - 1)/2)
      real(dp), intent(out) :: rw(2_int64*(nv + no)*nv*n)
      integer(int64) :: t, nn

      nn = 2_int64*(nv + no)*nv*n
      do concurrent(t=1:nn)
         rw(t) = run_same_item(TRC_DC_INDEX(t), no, nv, i, j, k0, xpack)
      end do
   end subroutine kernel_run_operand_same

   subroutine kernel_gather_bo(no, nv, naux, orb, b_ov, bo)
      !! bo(x,P) = b_ov(orb + no (x-1), P): one occupied orbital's strided rows, contiguous for the slice GEMM
      integer, intent(in) :: no, nv, naux, orb
      real(dp), intent(in) :: b_ov(int(no, int64)*nv*naux)
      real(dp), intent(out) :: bo(int(nv, int64)*naux)
      integer(int64) :: t, n

      n = int(nv, int64)*naux
      do concurrent(t=1:n)
         bo(t) = bo_item(TRC_DC_INDEX(t), no, nv, naux, orb, b_ov)
      end do
   end subroutine kernel_gather_bo

   subroutine kernel_slice_t2_same(no, nv, r, t2, g)
      !! The t2 columns of B_r: g((c,b), nv+m) = t2(m,r,b,c)
      integer, intent(in) :: no, nv, r
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp), intent(inout) :: g(int(nv, int64)*nv*(nv + no))
      integer(int64) :: t, n, off

      n = int(nv, int64)*nv*no
      off = int(nv, int64)*nv*nv
      do concurrent(t=1:n)
         g(off + t) = slice_t2_same_item(TRC_DC_INDEX(t), no, nv, r, t2)
      end do
   end subroutine kernel_slice_t2_same

   subroutine kernel_gather_v_same(no, nv, nt, ncap, ovov, t1, trip, vm, vt)
      !! vm(:,:,1..3,s) = (qy|rz) - (qz|ry) for (q,r) = (j,k), (i,k), (i,j); vt(:,1..3,s) = t1(i,:), t1(j,:), t1(k,:)
      integer, intent(in) :: no, nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: ovov(no, nv, no, nv), t1(no, nv)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(out) :: vm(int(nv, int64)*nv*3*ncap), vt(int(nv, int64)*3*ncap)
      integer(int64) :: t, n

      n = int(nv, int64)*nv*3*nt
      do concurrent(t=1:n)
         vm(t) = vm_same_item(TRC_DC_INDEX(t), no, nv, ncap, ovov, trip)
      end do
      n = int(nv, int64)*3*nt
      do concurrent(t=1:n)
         vt(t) = vt_same_item(TRC_DC_INDEX(t), no, nv, ncap, t1, trip)
      end do
   end subroutine kernel_gather_v_same

   subroutine kernel_rows_same(no, nv, nt, ncap, q, vm, vt, eps_o, eps_v, trip, part)
      !! part(b,c,s) = sum_{a<b} (Wa + Va) Wa / D of triple s, 0 for b >= c
      integer, intent(in) :: no, nv, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: q(int(nv, int64)*nv*nv*ncap)
      real(dp), intent(in) :: vm(nv, nv, 3, ncap), vt(nv, 3, ncap), eps_o(no), eps_v(nv)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(out) :: part(int(nv, int64)*nv*ncap)
      integer(int64) :: t, n

      n = int(nv, int64)*nv*nt
      do concurrent(t=1:n)
         part(t) = rows_same_item(TRC_DC_INDEX(t), no, nv, ncap, q, vm, vt, eps_o, eps_v, trip)
      end do
   end subroutine kernel_rows_same

   subroutine kernel_run_sums(len_run, nruns, nx, x, ny, y)
      !! y(r) = x((r-1) len_run + 1) + ... + x(r len_run), added in index order, r = 1..nruns
      integer, intent(in) :: len_run
      integer(int64), intent(in) :: nruns, nx, ny
      real(dp), intent(in) :: x(nx)
      real(dp), intent(inout) :: y(ny)
      integer(int64) :: r

      do concurrent(r=1:nruns)
         y(r) = run_sum_item(TRC_DC_INDEX(r), len_run, nx, x)
      end do
   end subroutine kernel_run_sums

   subroutine kernel_pack_b1(nop, nvp, nos, nvs, n1, n2, n3, n4, t2ab, ooov_ps, swap, b1)
      !! b1(K',C,K,o) = [2 t2m(o,K,e,C) ; -(om|KC)]
      integer, intent(in) :: nop, nvp, nos, nvs, n1, n2, n3, n4
      real(dp), intent(in) :: t2ab(n1, n2, n3, n4), ooov_ps(nop, nop, nos, nvs)
      logical, intent(in) :: swap
      real(dp), intent(out) :: b1(int(nvp + nop, int64)*nvs*nos*nop)
      integer(int64) :: t, n

      n = int(nvp + nop, int64)*nvs*nos*nop
      do concurrent(t=1:n)
         b1(t) = pack_b1_item(TRC_DC_INDEX(t), nop, nvp, nos, nvs, n1, n2, n3, n4, t2ab, ooov_ps, swap)
      end do
   end subroutine kernel_pack_b1

   subroutine kernel_pack_a3(nop, nvp, nos, nvs, n1, n2, n3, n4, t2ab, ooov_sp, swap, a3)
      !! a3(a,K',o,K) = [-2 t2m(o,K,a,E) | 2 (KM|oa)]
      integer, intent(in) :: nop, nvp, nos, nvs, n1, n2, n3, n4
      real(dp), intent(in) :: t2ab(n1, n2, n3, n4), ooov_sp(nos, nos, nop, nvp)
      logical, intent(in) :: swap
      real(dp), intent(out) :: a3(int(nvp, int64)*(nvs + nos)*nop*nos)
      integer(int64) :: t, n

      n = int(nvp, int64)*(nvs + nos)*nop*nos
      do concurrent(t=1:n)
         a3(t) = pack_a3_item(TRC_DC_INDEX(t), nop, nvp, nos, nvs, n1, n2, n3, n4, t2ab, ooov_sp, swap)
      end do
   end subroutine kernel_pack_a3

   subroutine kernel_pack_a2(nop, nvp, npair, t2pp, ooov_p, a2)
      !! a2(K',a,ij) = A2_ij^T, A2_ij(a,K') = [t2pp(i,j,a,e) - t2pp(j,i,a,e) | 2 ((im|ja) - (jm|ia))], every pair i < j
      integer, intent(in) :: nop, nvp
      integer(int64), intent(in) :: npair
      real(dp), intent(in) :: t2pp(nop, nop, nvp, nvp), ooov_p(nop, nop, nop, nvp)
      real(dp), intent(out) :: a2(int(nvp, int64)*(nvp + nop)*npair)
      integer(int64) :: t, n

      n = int(nvp, int64)*(nvp + nop)*npair
      do concurrent(t=1:n)
         a2(t) = pack_a2_item(TRC_DC_INDEX(t), nop, nvp, t2pp, ooov_p)
      end do
   end subroutine kernel_pack_a2

   subroutine kernel_run_operand_b1(nop, nvp, nos, nvs, i, j, k0, n, b1, r1)
      !! r1(K'',C,s) = [B1_jK(K',C) ; -B1_iK(K',C)], K = k0 + s - 1: the right operand of the fused G1
      integer, intent(in) :: nop, nvp, nos, nvs, i, j, k0, n
      real(dp), intent(in) :: b1(int(nvp + nop, int64)*nvs*nos*nop)
      real(dp), intent(out) :: r1(2_int64*(nvp + nop)*nvs*n)
      integer(int64) :: t, nn

      nn = 2_int64*(nvp + nop)*nvs*n
      do concurrent(t=1:nn)
         r1(t) = run_b1_item(TRC_DC_INDEX(t), nop, nvp, nos, nvs, i, j, k0, b1)
      end do
   end subroutine kernel_run_operand_b1

   subroutine kernel_run_operand_a3(nop, nvp, nos, nvs, i, j, k0, n, a3, r3)
      !! r3(E'',a,s) = [A3_jK(a,E)^T ; -A3_iK(a,E)^T], K = k0 + s - 1: the right operand of the fused G3
      integer, intent(in) :: nop, nvp, nos, nvs, i, j, k0, n
      real(dp), intent(in) :: a3(int(nvp, int64)*(nvs + nos)*nop*nos)
      real(dp), intent(out) :: r3(2_int64*(nvs + nos)*nvp*n)
      integer(int64) :: t, nn

      nn = 2_int64*(nvs + nos)*nvp*n
      do concurrent(t=1:nn)
         r3(t) = run_a3_item(TRC_DC_INDEX(t), nop, nvp, nos, nvs, i, j, k0, a3)
      end do
   end subroutine kernel_run_operand_a3

   subroutine kernel_slice_t2_pair(nop, nvp, nos, nvs, orb, t2pp, n1, n2, n3, n4, t2ab, swap, g)
      !! The t2 columns of a pair slot: A1((a,b), nvp+m) = t2pp(o,m,a,b), B3((b,C), nvs+M) = t2m(o,M,b,C)
      integer, intent(in) :: nop, nvp, nos, nvs, orb, n1, n2, n3, n4
      real(dp), intent(in) :: t2pp(nop, nop, nvp, nvp), t2ab(n1, n2, n3, n4)
      logical, intent(in) :: swap
      real(dp), intent(inout) :: g(int(nvp, int64)*nvp*(nvp + nop) + int(nvp, int64)*nvs*(nvs + nos))
      integer(int64) :: t, n, off

      n = int(nvp, int64)*nvp*nop
      off = int(nvp, int64)*nvp*nvp
      do concurrent(t=1:n)
         g(off + t) = slice_a1_item(TRC_DC_INDEX(t), nop, nvp, orb, t2pp)
      end do
      n = int(nvp, int64)*nvs*nos
      off = int(nvp, int64)*nvp*(nvp + nop) + int(nvp, int64)*nvs*nvs
      do concurrent(t=1:n)
         g(off + t) = slice_b3_item(TRC_DC_INDEX(t), nvp, nvs, nos, orb, n1, n2, n3, n4, t2ab, swap)
      end do
   end subroutine kernel_slice_t2_pair

   subroutine kernel_slice_single(nop, nvp, nos, nvs, kor, spare, n1, n2, n3, n4, t2ab, swap, g)
      !! B2(b,C,K') = spare(e,b,C) for K' = e <= nvp, t2m(m,K,b,C) for K' = nvp + m
      integer, intent(in) :: nop, nvp, nos, nvs, kor, n1, n2, n3, n4
      real(dp), intent(in) :: spare(int(nvp, int64)*nvp*nvs), t2ab(n1, n2, n3, n4)
      logical, intent(in) :: swap
      real(dp), intent(out) :: g(int(nvp + nop, int64)*nvp*nvs)
      integer(int64) :: t, n

      n = int(nvp + nop, int64)*nvp*nvs
      do concurrent(t=1:n)
         g(t) = slice_single_item(TRC_DC_INDEX(t), nop, nvp, nvs, kor, spare, n1, n2, n3, n4, t2ab, swap)
      end do
   end subroutine kernel_slice_single

   subroutine kernel_gather_v_mixed(nop, nvp, nos, nvs, nt, ncap, ovov_p, n1, n2, n3, n4, ovov_ab, swap, t1p, t1s, trip, &
                                    vmm, vpc, vtp, vts)
      !! Per triple s = (i,j,K): vmm(a,b) = (ia|jb) - (ib|ja); vpc(x,C,1) = (ix|KC), vpc(x,C,2) = (jx|KC);
      !! vtp(:,1) = t1p(i,:), vtp(:,2) = t1p(j,:); vts = t1s(K,:)
      integer, intent(in) :: nop, nvp, nos, nvs, nt, n1, n2, n3, n4
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: ovov_p(nop, nvp, nop, nvp), ovov_ab(n1, n3, n2, n4), t1p(nop, nvp), t1s(nos, nvs)
      logical, intent(in) :: swap
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(out) :: vmm(int(nvp, int64)*nvp*ncap), vpc(2_int64*nvp*nvs*ncap)
      real(dp), intent(out) :: vtp(2_int64*nvp*ncap), vts(int(nvs, int64)*ncap)
      integer(int64) :: t, n

      n = int(nvp, int64)*nvp*nt
      do concurrent(t=1:n)
         vmm(t) = vmm_item(TRC_DC_INDEX(t), nop, nvp, ncap, ovov_p, trip)
      end do
      n = 2_int64*nvp*nvs*nt
      do concurrent(t=1:n)
         vpc(t) = vpc_item(TRC_DC_INDEX(t), nvp, nvs, ncap, n1, n2, n3, n4, ovov_ab, swap, trip)
      end do
      n = 2_int64*nvp*nt
      do concurrent(t=1:n)
         vtp(t) = vtp_item(TRC_DC_INDEX(t), nop, nvp, ncap, t1p, trip)
      end do
      n = int(nvs, int64)*nt
      do concurrent(t=1:n)
         vts(t) = vts_item(TRC_DC_INDEX(t), nos, nvs, ncap, t1s, trip)
      end do
   end subroutine kernel_gather_v_mixed

   subroutine kernel_rows_mixed(nop, nvp, nos, nvs, nt, ncap, q1, q2, vmm, vpc, vtp, vts, eps_op, eps_vp, eps_os, eps_vs, trip, &
                                part)
      !! part(b,C,s) = sum_{a<b} (Wa + Va) Wa / D of triple s
      integer, intent(in) :: nop, nvp, nos, nvs, nt
      integer(int64), intent(in) :: ncap
      real(dp), intent(in) :: q1(int(nvp, int64)*nvp*nvs*ncap), q2(int(nvp, int64)*nvp*nvs*ncap)
      real(dp), intent(in) :: vmm(nvp, nvp, ncap), vpc(nvp, nvs, 2, ncap), vtp(nvp, 2, ncap), vts(nvs, ncap)
      real(dp), intent(in) :: eps_op(nop), eps_vp(nvp), eps_os(nos), eps_vs(nvs)
      integer, intent(in) :: trip(3, ncap)
      real(dp), intent(out) :: part(int(nvp, int64)*nvs*ncap)
      integer(int64) :: t, n

      n = int(nvp, int64)*nvs*nt
      do concurrent(t=1:n)
         part(t) = rows_mixed_item(TRC_DC_INDEX(t), nop, nvp, nos, nvs, ncap, q1, q2, vmm, vpc, vtp, vts, eps_op, eps_vp, &
                                   eps_os, eps_vs, trip)
      end do
   end subroutine kernel_rows_mixed

   pure subroutine split3(t, n1, n2, i1, i2, i3)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies, scalars
      !! only; a flat 1-based index t is the position in the array written, first
      !! index fastest
      !! ---------------------------------------------------------------------
      !! t - 1 = (i1-1) + n1 ((i2-1) + n2 (i3-1)), 64-bit t
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: n1, n2
      integer, intent(out) :: i1, i2, i3
      integer(int64) :: r

      r = t - 1
      i1 = int(mod(r, int(n1, int64))) + 1
      r = r/n1
      i2 = int(mod(r, int(n2, int64))) + 1
      i3 = int(r/n2) + 1
   end subroutine split3

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! t - 1 = (i1-1) + n1 ((i2-1) + n2 ((i3-1) + n3 (i4-1))), 64-bit t
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: n1, n2, n3
      integer, intent(out) :: i1, i2, i3, i4
      integer(int64) :: r

      r = t - 1
      i1 = int(mod(r, int(n1, int64))) + 1
      r = r/n1
      i2 = int(mod(r, int(n2, int64))) + 1
      r = r/n2
      i3 = int(mod(r, int(n3, int64))) + 1
      i4 = int(r/n3) + 1
   end subroutine split4

   pure subroutine pair_of(pr, p, q)
      !! The pair p < q at position pr of the order q = 2..n, p = 1..q-1 (`pair_index` inverted)
      !$acc routine seq
      integer, intent(in) :: pr
      integer, intent(out) :: p, q

      q = 2
      do while (q*(q - 1)/2 < pr)
         q = q + 1
      end do
      p = pr - (q - 1)*(q - 2)/2
   end subroutine pair_of

   pure function t2m_at(o, kor, a, c, n1, n2, n3, n4, t2ab, swap) result(v)
      !! t2m(o,K,a,C): t2ab(o,K,a,C) for aab, t2ab(K,o,C,a) for abb (`swap`)
      !$acc routine seq
      integer, intent(in) :: o, kor, a, c, n1, n2, n3, n4
      real(dp), intent(in) :: t2ab(n1, n2, n3, n4)
      logical, intent(in) :: swap
      real(dp) :: v

      if (swap) then
         v = t2ab(kor, o, c, a)
      else
         v = t2ab(o, kor, a, c)
      end if
   end function t2m_at

   pure subroutine pair_of_p(pr, n, p, q)
      !! The pair p < q at position pr of the order p = 1..n-1, q = p+1..n (`pair_index_p` inverted)
      !$acc routine seq
      integer, intent(in) :: pr, n
      integer, intent(out) :: p, q

      p = 1
      do while (pair_index_p(n, p, n) < pr)
         p = p + 1
      end do
      q = p + int(pr - pair_index_p(n, p, p + 1)) + 1
   end subroutine pair_of_p

   pure function pack_same_item(t, no, nv, t2, ooov) result(v)
      !! xpack(K',a,pq), position t of (nv + no, nv, npair): t2(p,q,a,e) - t2(q,p,a,e) at K' = e, -((pa|qm) - (qa|pm))
      !! at K' = nv + m
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(no, no, nv, nv), ooov(no, no, no, nv)
      real(dp) :: v
      integer :: a, kp, pr, p, q

      call split3(t, nv + no, nv, kp, a, pr)
      call pair_of_p(pr, no, p, q)
      if (kp <= nv) then
         v = t2(p, q, a, kp) - t2(q, p, a, kp)
      else
         ! -((pa|qm) - (qa|pm)), (pa|qm) = ooov(q,m,p,a)
         v = ooov(p, kp - nv, q, a) - ooov(q, kp - nv, p, a)
      end if
   end function pack_same_item

   pure function run_same_item(t, no, nv, i, j, k0, xpack) result(v)
      !! rw(K'',a,s), position t of (2 (nv + no), nv, n): X_jk(K'',a) for K'' <= nv + no, else -X_ik(K'' - nv - no, a)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, i, j, k0
      real(dp), intent(in) :: xpack(int(nv + no, int64)*nv*no*(no - 1)/2)
      real(dp) :: v
      integer :: r, a, s, kk

      kk = nv + no
      call split3(t, 2*kk, nv, r, a, s)
      if (r <= kk) then
         v = xpack(r + int(kk, int64)*(a - 1) + int(kk, int64)*nv*(pair_index_p(no, j, k0 + s - 1) - 1))
      else
         v = -xpack(r - kk + int(kk, int64)*(a - 1) + int(kk, int64)*nv*(pair_index_p(no, i, k0 + s - 1) - 1))
      end if
   end function run_same_item

   pure function bo_item(t, no, nv, naux, orb, b_ov) result(v)
      !! b_ov(orb + no (x-1), P) at position t of (nv, naux)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, naux, orb
      real(dp), intent(in) :: b_ov(int(no, int64)*nv*naux)
      real(dp) :: v
      integer(int64) :: x, p

      x = mod(t - 1, int(nv, int64)) + 1
      p = (t - 1)/nv + 1
      v = b_ov(orb + int(no, int64)*(x - 1) + int(no, int64)*nv*(p - 1))
   end function bo_item

   pure function slice_t2_same_item(t, no, nv, r, t2) result(v)
      !! t2(m,r,b,c) at position t of (nv[c], nv[b], no[m])
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, r
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp) :: v
      integer :: c, b, m

      call split3(t, nv, nv, c, b, m)
      v = t2(m, r, b, c)
   end function slice_t2_same_item

   pure function vm_same_item(t, no, nv, ncap, ovov, trip) result(v)
      !! vm(y,z,w,s), position t of (nv, nv, 3, nt): (qy|rz) - (qz|ry) for (q,r) = (j,k), (i,k), (i,j) at w = 1, 2, 3
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: v
      integer :: y, z, w, s, q, r

      call split4(t, nv, nv, 3, y, z, w, s)
      if (w == 1) then
         q = trip(2, s)
         r = trip(3, s)
      else if (w == 2) then
         q = trip(1, s)
         r = trip(3, s)
      else
         q = trip(1, s)
         r = trip(2, s)
      end if
      v = ovov(q, y, r, z) - ovov(q, z, r, y)
   end function vm_same_item

   pure function vt_same_item(t, no, nv, ncap, t1, trip) result(v)
      !! vt(x,w,s), position t of (nv, 3, nt): t1(o,x) for o the w-th orbital of triple s
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: v
      integer :: x, w, s

      call split3(t, nv, 3, x, w, s)
      v = t1(trip(w, s), x)
   end function vt_same_item

   pure function run_sum_item(r, len_run, nx, x) result(e)
      !! x((r-1) len_run + 1) + ... + x(r len_run), in index order
      !$acc routine seq
      integer(int64), intent(in) :: r
      integer, intent(in) :: len_run
      integer(int64), intent(in) :: nx
      real(dp), intent(in) :: x(nx)
      real(dp) :: e
      integer :: k

      e = 0.0_dp
      do k = 1, len_run
         e = e + x((r - 1)*len_run + k)
      end do
   end function run_sum_item

   pure function rows_same_item(t, no, nv, ncap, q, vm, vt, eps_o, eps_v, trip) result(e)
      !! sum_{a<b} (Wa + Va) Wa / D for the virtual pair b < c of tile triple s: position t of (nv[b], nv[c], nt)
      !!
      !! Wt(x,y,z) is read at the storage position (x,z,y) of Qt (SAME SPIN); Wa = A_v Wt and Va = A_v A_o V of the
      !! module header
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: q(int(nv, int64)*nv*nv*ncap)
      real(dp), intent(in) :: vm(nv, nv, 3, ncap), vt(nv, 3, ncap), eps_o(no), eps_v(nv)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: e
      integer :: a, a0, b, c, s, k
      integer(int64) :: qb, n1, n2
      real(dp) :: wa, va, eo
      real(dp) :: x(2), d(2)

      e = 0.0_dp
      call split3(t, nv, nv, b, c, s)
      if (b >= c) return
      n1 = int(nv, int64)
      n2 = n1*nv
      qb = int(s - 1, int64)*n2*nv
      eo = eps_o(trip(1, s)) + eps_o(trip(2, s)) + eps_o(trip(3, s)) - eps_v(b) - eps_v(c)
      ! two a per step share one division, as in rows_mixed_item
      do a0 = 1, b - 1, 2
         do k = 1, 2
            a = min(a0 + k - 1, b - 1)
            ! Wt(x,y,z) at qb + x + nv (z-1) + nv^2 (y-1)
            wa = q(qb + a + n1*(c - 1) + n2*(b - 1)) - q(qb + a + n1*(b - 1) + n2*(c - 1)) &
                 - q(qb + b + n1*(c - 1) + n2*(a - 1)) + q(qb + b + n1*(a - 1) + n2*(c - 1)) &
                 + q(qb + c + n1*(b - 1) + n2*(a - 1)) - q(qb + c + n1*(a - 1) + n2*(b - 1))
            va = vt(a, 1, s)*vm(b, c, 1, s) - vt(b, 1, s)*vm(a, c, 1, s) + vt(c, 1, s)*vm(a, b, 1, s) &
                 - vt(a, 2, s)*vm(b, c, 2, s) + vt(b, 2, s)*vm(a, c, 2, s) - vt(c, 2, s)*vm(a, b, 2, s) &
                 + vt(a, 3, s)*vm(b, c, 3, s) - vt(b, 3, s)*vm(a, c, 3, s) + vt(c, 3, s)*vm(a, b, 3, s)
            va = 2.0_dp*va
            x(k) = (wa + va)*wa
            d(k) = eo - eps_v(a)
         end do
         if (a0 + 1 > b - 1) x(2) = 0.0_dp   ! an odd count: the last a was read twice, counted once
         e = e + (x(1)*d(2) + x(2)*d(1))/(d(1)*d(2))
      end do
   end function rows_same_item

   pure function pack_b1_item(t, nop, nvp, nos, nvs, n1, n2, n3, n4, t2ab, ooov_ps, swap) result(v)
      !! b1(K',C,K,o), position t of (nvp + nop, nvs, nos, nop)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nop, nvp, nos, nvs, n1, n2, n3, n4
      real(dp), intent(in) :: t2ab(n1, n2, n3, n4), ooov_ps(nop, nop, nos, nvs)
      logical, intent(in) :: swap
      real(dp) :: v
      integer :: kp, c, kor, o

      call split4(t, nvp + nop, nvs, nos, kp, c, kor, o)
      if (kp <= nvp) then
         v = 2.0_dp*t2m_at(o, kor, kp, c, n1, n2, n3, n4, t2ab, swap)
      else
         v = -ooov_ps(o, kp - nvp, kor, c)
      end if
   end function pack_b1_item

   pure function pack_a3_item(t, nop, nvp, nos, nvs, n1, n2, n3, n4, t2ab, ooov_sp, swap) result(v)
      !! a3(a,K',o,K), position t of (nvp, nvs + nos, nop, nos)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nop, nvp, nos, nvs, n1, n2, n3, n4
      real(dp), intent(in) :: t2ab(n1, n2, n3, n4), ooov_sp(nos, nos, nop, nvp)
      logical, intent(in) :: swap
      real(dp) :: v
      integer :: a, kp, o, kor

      call split4(t, nvp, nvs + nos, nop, a, kp, o, kor)
      if (kp <= nvs) then
         v = -2.0_dp*t2m_at(o, kor, a, kp, n1, n2, n3, n4, t2ab, swap)
      else
         v = 2.0_dp*ooov_sp(kor, kp - nvs, o, a)
      end if
   end function pack_a3_item

   pure function pack_a2_item(t, nop, nvp, t2pp, ooov_p) result(v)
      !! a2(K',a,ij), position t of (nvp + nop, nvp, npair)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nop, nvp
      real(dp), intent(in) :: t2pp(nop, nop, nvp, nvp), ooov_p(nop, nop, nop, nvp)
      real(dp) :: v
      integer :: a, kp, pr, i, j

      call split3(t, nvp + nop, nvp, kp, a, pr)
      call pair_of(pr, i, j)
      if (kp <= nvp) then
         v = t2pp(i, j, a, kp) - t2pp(j, i, a, kp)
      else
         ! 2 ((im|ja) - (jm|ia)), (im|ja) = ooov(i,m,j,a)
         v = 2.0_dp*(ooov_p(i, kp - nvp, j, a) - ooov_p(j, kp - nvp, i, a))
      end if
   end function pack_a2_item

   pure function run_b1_item(t, nop, nvp, nos, nvs, i, j, k0, b1) result(v)
      !! r1(K'',C,s), position t of (2 (nvp + nop), nvs, n): b1(K'',C,K,j) for K'' <= nvp + nop, else -b1(K''-nvp-nop,C,K,i)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nop, nvp, nos, nvs, i, j, k0
      real(dp), intent(in) :: b1(int(nvp + nop, int64)*nvs*nos*nop)
      real(dp) :: v
      integer :: r, c, s, kp

      kp = nvp + nop
      call split3(t, 2*kp, nvs, r, c, s)
      if (r <= kp) then
         v = b1(r + int(kp, int64)*((c - 1) + int(nvs, int64)*((k0 + s - 2) + int(nos, int64)*(j - 1))))
      else
         v = -b1(r - kp + int(kp, int64)*((c - 1) + int(nvs, int64)*((k0 + s - 2) + int(nos, int64)*(i - 1))))
      end if
   end function run_b1_item

   pure function run_a3_item(t, nop, nvp, nos, nvs, i, j, k0, a3) result(v)
      !! r3(E'',a,s), position t of (2 (nvs + nos), nvp, n): a3(a,E'',j,K) for E'' <= nvs + nos, else -a3(a,E''-nvs-nos,i,K)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nop, nvp, nos, nvs, i, j, k0
      real(dp), intent(in) :: a3(int(nvp, int64)*(nvs + nos)*nop*nos)
      real(dp) :: v
      integer :: r, a, s, ks

      ks = nvs + nos
      call split3(t, 2*ks, nvp, r, a, s)
      if (r <= ks) then
         v = a3(a + int(nvp, int64)*((r - 1) + int(ks, int64)*((j - 1) + int(nop, int64)*(k0 + s - 2))))
      else
         v = -a3(a + int(nvp, int64)*((r - ks - 1) + int(ks, int64)*((i - 1) + int(nop, int64)*(k0 + s - 2))))
      end if
   end function run_a3_item

   pure function slice_a1_item(t, nop, nvp, orb, t2pp) result(v)
      !! t2pp(o,m,a,b) at position t of (nvp[a], nvp[b], nop[m])
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nop, nvp, orb
      real(dp), intent(in) :: t2pp(nop, nop, nvp, nvp)
      real(dp) :: v
      integer :: a, b, m

      call split3(t, nvp, nvp, a, b, m)
      v = t2pp(orb, m, a, b)
   end function slice_a1_item

   pure function slice_b3_item(t, nvp, nvs, nos, orb, n1, n2, n3, n4, t2ab, swap) result(v)
      !! t2m(o,M,b,C) at position t of (nvp[b], nvs[C], nos[M])
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nvp, nvs, nos, orb, n1, n2, n3, n4
      real(dp), intent(in) :: t2ab(n1, n2, n3, n4)
      logical, intent(in) :: swap
      real(dp) :: v
      integer :: b, c, m

      call split3(t, nvp, nvs, b, c, m)
      v = t2m_at(orb, m, b, c, n1, n2, n3, n4, t2ab, swap)
   end function slice_b3_item

   pure function slice_single_item(t, nop, nvp, nvs, kor, spare, n1, n2, n3, n4, t2ab, swap) result(v)
      !! B2(b,C,K') at position t of (nvp, nvs, nvp + nop): spare(e,b,C) at K' = e, t2m(m,K,b,C) at K' = nvp + m
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nop, nvp, nvs, kor, n1, n2, n3, n4
      real(dp), intent(in) :: spare(int(nvp, int64)*nvp*nvs), t2ab(n1, n2, n3, n4)
      logical, intent(in) :: swap
      real(dp) :: v
      integer :: kp, b, c

      call split3(t, nvp, nvs, b, c, kp)
      if (kp <= nvp) then
         v = spare(kp + int(nvp, int64)*(b - 1) + int(nvp, int64)*nvp*(c - 1))
      else
         v = t2m_at(kp - nvp, kor, b, c, n1, n2, n3, n4, t2ab, swap)
      end if
   end function slice_single_item

   pure function vmm_item(t, nop, nvp, ncap, ovov_p, trip) result(v)
      !! (ia|jb) - (ib|ja) at position t of (nvp[a], nvp[b], nt)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: nop, nvp
      real(dp), intent(in) :: ovov_p(nop, nvp, nop, nvp)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: v
      integer :: a, b, s

      call split3(t, nvp, nvp, a, b, s)
      v = ovov_p(trip(1, s), a, trip(2, s), b) - ovov_p(trip(1, s), b, trip(2, s), a)
   end function vmm_item

   pure function vpc_item(t, nvp, nvs, ncap, n1, n2, n3, n4, ovov_ab, swap, trip) result(v)
      !! (ox|KC) at position t of (nvp[x], nvs[C], 2[o = i, j], nt); ovov_ab read transposed for abb
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: nvp, nvs, n1, n2, n3, n4
      real(dp), intent(in) :: ovov_ab(n1, n3, n2, n4)
      logical, intent(in) :: swap
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: v
      integer :: x, c, w, s, o, kor

      call split4(t, nvp, nvs, 2, x, c, w, s)
      o = trip(w, s)
      kor = trip(3, s)
      if (swap) then
         v = ovov_ab(kor, c, o, x)
      else
         v = ovov_ab(o, x, kor, c)
      end if
   end function vpc_item

   pure function vtp_item(t, nop, nvp, ncap, t1p, trip) result(v)
      !! t1p(o,x) for o = i, j at position t of (nvp, 2, nt)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: nop, nvp
      real(dp), intent(in) :: t1p(nop, nvp)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: v
      integer :: x, w, s

      call split3(t, nvp, 2, x, w, s)
      v = t1p(trip(w, s), x)
   end function vtp_item

   pure function vts_item(t, nos, nvs, ncap, t1s, trip) result(v)
      !! t1s(K,C) at position t of (nvs, nt)
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: nos, nvs
      real(dp), intent(in) :: t1s(nos, nvs)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: v
      integer :: c, s, unused

      call split3(t, nvs, 1, c, unused, s)
      v = t1s(trip(3, s), c)
   end function vts_item

   pure function rows_mixed_item(t, nop, nvp, nos, nvs, ncap, q1, q2, vmm, vpc, vtp, vts, eps_op, eps_vp, eps_os, eps_vs, &
                                 trip) result(e)
      !! sum_{a<b} (Wa + Va) Wa / D for (b, C) of tile triple s: position t of (nvp[b], nvs[C], nt);
      !! W(a,b,C) = q1(a,b,C) + q2(b,C,a), the two frames of the module header
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer(int64), intent(in) :: ncap
      integer, intent(in) :: nop, nvp, nos, nvs
      real(dp), intent(in) :: q1(int(nvp, int64)*nvp*nvs*ncap), q2(int(nvp, int64)*nvp*nvs*ncap)
      real(dp), intent(in) :: vmm(nvp, nvp, ncap), vpc(nvp, nvs, 2, ncap), vtp(nvp, 2, ncap), vts(nvs, ncap)
      real(dp), intent(in) :: eps_op(nop), eps_vp(nvp), eps_os(nos), eps_vs(nvs)
      integer, intent(in) :: trip(3, ncap)
      real(dp) :: e
      integer :: a, a0, b, c, s, k
      integer(int64) :: qb1, qb2, n1, n2
      real(dp) :: wa, va, eo, tsc, vib, vjb, tib, tjb
      real(dp) :: x(2), d(2)

      call split3(t, nvp, nvs, b, c, s)
      e = 0.0_dp
      n1 = int(nvp, int64)
      n2 = n1*nvs
      qb1 = int(s - 1, int64)*n1*n1*nvs + n1*n1*(c - 1)   ! q1(a,b,C) at qb1 + a + nvp (b-1)
      qb2 = int(s - 1, int64)*n1*n1*nvs + n1*(c - 1)      ! q2(b,C,a) at qb2 + b + nvp nvs (a-1)
      eo = eps_op(trip(1, s)) + eps_op(trip(2, s)) + eps_os(trip(3, s)) - eps_vp(b) - eps_vs(c)
      tsc = vts(c, s)
      vib = vpc(b, c, 1, s)
      vjb = vpc(b, c, 2, s)
      tib = vtp(b, 1, s)
      tjb = vtp(b, 2, s)
      ! two a per step share one division, x1/d1 + x2/d2 = (x1 d2 + x2 d1)/(d1 d2): the FP64 division is the costliest
      ! part of the item (aspirin tile of 24 triples: 1.54 ms with a division per a, 0.91 ms per pair, 0.88 ms none)
      do a0 = 1, b - 1, 2
         do k = 1, 2
            a = min(a0 + k - 1, b - 1)
            wa = q1(qb1 + a + n1*(b - 1)) + q2(qb2 + b + n2*(a - 1)) - q1(qb1 + b + n1*(a - 1)) - q2(qb2 + a + n2*(b - 1))
            va = 2.0_dp*vmm(a, b, s)*tsc + 2.0_dp*(vtp(a, 1, s)*vjb - vtp(a, 2, s)*vib - tib*vpc(a, c, 2, s) + &
                                                   tjb*vpc(a, c, 1, s))
            x(k) = (wa + va)*wa
            d(k) = eo - eps_vp(a)
         end do
         if (a0 + 1 > b - 1) x(2) = 0.0_dp   ! an odd count: the last a was read twice, counted once
         e = e + (x(1)*d(2) + x(2)*d(1))/(d(1)*d(2))
      end do
   end function rows_mixed_item

end module trc_uccsd_triples_dev
