module trc_uccsd_ints
   !!
   !! The density-fitted integral blocks of an open-shell (UHF reference) RI-CCSD(T) calculation.
   !!
   !! The unrestricted sibling of trc_rccsd_ints: the same fit, (pq|rs) = sum_P B^P_pq B^P_rs with
   !! B = X L^-T and J = (P|Q) = L L^T, the same chemists' notation and the same first-index-fastest
   !! layout, now with two sets of orbitals. Lower case is alpha, upper case beta:
   !!
   !!     i, j, k, l   alpha active occupied (noa)    a, b   alpha virtual (nva)
   !!     I, J, K, L   beta active occupied (nob)     A, B   beta virtual (nvb)
   !!
   !! The same number `nfrozen` of lowest orbitals is left out of the correlation in each spin
   !! (pyscf's integer `frozen` for a UHF reference). Per spin s, `ints%spin(s)` holds
   !!
   !!     oooo(i,j,k,l) = (ij|kl)      ooov(i,j,k,a) = (ij|ka)
   !!     oovv(i,j,a,b) = (ij|ab)      ovov(i,a,j,b) = (ia|jb)
   !!     b_oo(i + (j-1) no, P)   b_ov(i + (a-1) no, P)   b_vv(a + (b-1) nv, P)
   !!     eps_o, eps_v
   !!
   !! and the mixed-spin blocks are components of the type, the suffix naming the spins of the first
   !! pair and then of the second (Fortran names cannot tell ooOV from ooov by case):
   !!
   !!     oooo_ab(i,j,K,L) = (ij|KL)   ooov_ab(i,j,K,A) = (ij|KA)   ooov_ba(I,J,k,a) = (IJ|ka)
   !!     oovv_ab(i,j,A,B) = (ij|AB)   oovv_ba(I,J,a,b) = (IJ|ab)   ovov_ab(i,a,J,B) = (ia|JB)
   !!
   !! (pyscf's ooOO, OVoo, ovOO, ooVV, OOvv and ovOV, the two mixed ooov blocks transposed to the
   !! (ij|ka) order.) Nothing with three or four virtual indices is formed: as in the restricted code,
   !! those contractions are to be done from b_ov and b_vv.
   !!
   !! WHICH BLOCKS. The solver (trc_uccsd_update, _inter, _dress, _ladder) and the (T) (trc_uccsd_triples, _dev)
   !! read the factors, ovov, ooov and the mixed ovov_ab, ooov_ab, ooov_ba only: they rebuild every dressed
   !! (ij|ab) and (ij|kl) from the factors each iteration. So by default `build` forms only those, and oooo, oovv,
   !! oooo_ab, oovv_ab and oovv_ba stay unallocated; `opts%all_blocks` forms them too (the checks probe them
   !! against pyscf). The four o^2 v^2 blocks left out are 4 of the 7 the type would hold: at luciferin cc-pVDZ
   !! (o 46, v 228 per spin, naux 1160) 3.5 GB of 8.2.
   !!
   !! PIPELINE. trc_rccsd_ints's `rccsd_ints_fit` with both spins: the metric, its Cholesky factor and every
   !! block of (mu nu|P) are made once, the half transform takes the active orbitals of both spins side
   !! by side (alpha columns first), and each spin's three factors come out of it by its own strided
   !! batches, then one triangular solve per factor. Every dense block is then one GEMM of two factors on
   !! the device: ten per-spin blocks and six mixed ones.
   !!
   !! RESIDENCY, as trc_rccsd_ints: after `build` every array exists on the host AND on the device and
   !! the two copies are equal. Each component is mapped on its own (the per-spin ones through the
   !! `spin(s)` element, which is a plain component of the parent), and neither the parent nor `spin` is
   !! ever mapped: a kernel gets a block only as an explicit-shape dummy argument.
   !!
   !! FEWER THAN TWO CORRELATED ELECTRONS (the H atom; Li or Na with a frozen core): every correlation energy is
   !! exactly zero (one electron has no partner to correlate with, and canonical orbitals make its singles vanish).
   !! `build` then forms nothing at all, not even the orbital energies: it records the spaces and the stamp, and
   !! `uncorrelated()` is true. The MP2 energy is 0, the solver (trc_uccsd_driver) returns a converged zero result
   !! without an iteration and the (T) (trc_uccsd_triples) a zero E(T); no device array of zero extent is made.
   !!
   !! LIMITS of this first unit. Otherwise a spin with no active occupied orbital (triplet H2, or a frozen core that
   !! empties the beta spin of a triplet) is refused: it would make zero-extent device arrays, which nothing here
   !! handles yet. f_ov = 0 is assumed downstream (canonical UHF orbitals), as in the restricted code.
   !!
   !! BUILD STAMP and RANKS as trc_rccsd_ints (the stamp comes from the same counter).
   use pic_types, only: dp, int64
   use pic_timer, only: timer_type
   use trc_rccsd_steps, only: RCCSD_ST_METRIC, RCCSD_ST_BLOCKS, rccsd_steps_gemm_flops
   use trc_rccsd_ints, only: rccsd_ints_fit, rccsd_ints_active_cart, rccsd_ints_fit_peak_bytes, rccsd_ints_piece_on, &
                             rccsd_ints_piece_off, rccsd_ints_next_stamp
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_df_kernels, only: DF_LMAX, DF_LMAX_AUX
   use trc_linalg, only: trc_linalg_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use pic_strings, only: to_string
   implicit none
   private

   integer, parameter, public :: UCCSD_ALPHA = 1  !! index of the alpha spin in `trc_uccsd_ints_t%spin`
   integer, parameter, public :: UCCSD_BETA = 2   !! index of the beta spin

   public :: trc_uccsd_ints_t, trc_uccsd_ints_options_t, trc_uccsd_spin_t

   type :: trc_uccsd_ints_options_t
      !! What `build` needs to know about the reference besides its orbitals. Plain values only.
      integer :: nalpha = 0     !! alpha electrons
      integer :: nbeta = 0      !! beta electrons
      integer :: nfrozen = 0    !! the lowest `nfrozen` orbitals OF EACH SPIN are left out of the correlation
      integer :: aux_block = 0  !! auxiliary functions per (mu nu|P) block; 0 means all at once (no number changes)
      logical :: has_ecp = .false.  !! the calculation carries an effective core potential: refused
      logical :: all_blocks = .false.
      !! also form oooo, oovv, oooo_ab, oovv_ab and oovv_ba, which neither the solver nor the (T) reads (module
      !! header, WHICH BLOCKS)
   end type trc_uccsd_ints_options_t

   type :: trc_uccsd_spin_t
      !! The blocks of one spin, in the restricted layout (see trc_rccsd_ints)
      integer :: no = 0  !! active occupied orbitals of this spin
      integer :: nv = 0  !! virtual orbitals of this spin
      real(dp), allocatable :: oooo(:, :, :, :)   !! (ij|kl)
      real(dp), allocatable :: ooov(:, :, :, :)   !! (ij|ka)
      real(dp), allocatable :: oovv(:, :, :, :)   !! (ij|ab)
      real(dp), allocatable :: ovov(:, :, :, :)   !! (ia|jb)
      real(dp), allocatable :: b_oo(:, :)         !! (ij, P), i fastest
      real(dp), allocatable :: b_ov(:, :)         !! (ia, P), i fastest
      real(dp), allocatable :: b_vv(:, :)         !! (ab, P), a fastest
      real(dp), allocatable :: eps_o(:)           !! active occupied orbital energies
      real(dp), allocatable :: eps_v(:)           !! virtual orbital energies
   end type trc_uccsd_spin_t

   type :: trc_uccsd_ints_t
      !! The fitted MO integral blocks of one UHF reference, see the module header
      type(error_t) :: status  !! set by `build`: a refusal leaves its message here and the type empty
      integer :: naux = 0     !! auxiliary functions (spherical count when the auxiliary basis is)
      integer :: nfrozen = 0  !! frozen orbitals per spin, the lowest by index
      integer :: stamp = 0    !! 0 when empty, else a new value per successful `build`
      type(trc_uccsd_spin_t) :: spin(2)  !! `spin(UCCSD_ALPHA)`, `spin(UCCSD_BETA)`
      real(dp), allocatable :: oooo_ab(:, :, :, :)  !! (ij|KL)
      real(dp), allocatable :: ooov_ab(:, :, :, :)  !! (ij|KA)
      real(dp), allocatable :: ooov_ba(:, :, :, :)  !! (IJ|ka)
      real(dp), allocatable :: oovv_ab(:, :, :, :)  !! (ij|AB)
      real(dp), allocatable :: oovv_ba(:, :, :, :)  !! (IJ|ab)
      real(dp), allocatable :: ovov_ab(:, :, :, :)  !! (ia|JB)
      real(dp) :: seconds(RCCSD_ST_METRIC:RCCSD_ST_BLOCKS) = 0.0_dp
      !! device seconds of the last `build` per piece, indexed by the RCCSD_ST_* row (trc_rccsd_steps) it fills
      integer(int64) :: flops(RCCSD_ST_METRIC:RCCSD_ST_BLOCKS) = 0_int64
      !! 2 m n k summed over the GEMMs (and the solves and the factorisation) that piece executed
   contains
      procedure :: build => uccsd_ints_build
      procedure :: release => uccsd_ints_release
      procedure :: mp2_energy => uccsd_ints_mp2_energy
      procedure :: uncorrelated => uccsd_ints_uncorrelated
   end type trc_uccsd_ints_t

contains

   subroutine spin_release(sp)
      !! Frees the host and device copies of one spin's arrays
      type(trc_uccsd_spin_t), intent(inout) :: sp

      if (allocated(sp%oooo)) then
         !$acc exit data delete(sp%oooo)
         deallocate (sp%oooo)
      end if
      if (allocated(sp%ooov)) then
         !$acc exit data delete(sp%ooov)
         deallocate (sp%ooov)
      end if
      if (allocated(sp%oovv)) then
         !$acc exit data delete(sp%oovv)
         deallocate (sp%oovv)
      end if
      if (allocated(sp%ovov)) then
         !$acc exit data delete(sp%ovov)
         deallocate (sp%ovov)
      end if
      if (allocated(sp%b_oo)) then
         !$acc exit data delete(sp%b_oo)
         deallocate (sp%b_oo)
      end if
      if (allocated(sp%b_ov)) then
         !$acc exit data delete(sp%b_ov)
         deallocate (sp%b_ov)
      end if
      if (allocated(sp%b_vv)) then
         !$acc exit data delete(sp%b_vv)
         deallocate (sp%b_vv)
      end if
      if (allocated(sp%eps_o)) then
         !$acc exit data delete(sp%eps_o)
         deallocate (sp%eps_o)
      end if
      if (allocated(sp%eps_v)) then
         !$acc exit data delete(sp%eps_v)
         deallocate (sp%eps_v)
      end if
      sp%no = 0
      sp%nv = 0
   end subroutine spin_release

   subroutine uccsd_ints_release(ints)
      !! Frees the host and device copies; safe on a type that holds nothing
      class(trc_uccsd_ints_t), intent(inout) :: ints

      call spin_release(ints%spin(UCCSD_ALPHA))
      call spin_release(ints%spin(UCCSD_BETA))
      if (allocated(ints%oooo_ab)) then
         !$acc exit data delete(ints%oooo_ab)
         deallocate (ints%oooo_ab)
      end if
      if (allocated(ints%ooov_ab)) then
         !$acc exit data delete(ints%ooov_ab)
         deallocate (ints%ooov_ab)
      end if
      if (allocated(ints%ooov_ba)) then
         !$acc exit data delete(ints%ooov_ba)
         deallocate (ints%ooov_ba)
      end if
      if (allocated(ints%oovv_ab)) then
         !$acc exit data delete(ints%oovv_ab)
         deallocate (ints%oovv_ab)
      end if
      if (allocated(ints%oovv_ba)) then
         !$acc exit data delete(ints%oovv_ba)
         deallocate (ints%oovv_ba)
      end if
      if (allocated(ints%ovov_ab)) then
         !$acc exit data delete(ints%ovov_ab)
         deallocate (ints%ovov_ab)
      end if
      ints%naux = 0
      ints%nfrozen = 0
      ints%stamp = 0
      ints%seconds = 0.0_dp
      ints%flops = 0_int64
   end subroutine uccsd_ints_release

   subroutine uccsd_ints_check(b, aux, cmo, eps, opts, error)
      !! Every refusal, before anything is allocated or mapped
      type(trc_basis_t), intent(in) :: b, aux
      real(dp), intent(in) :: cmo(:, :, :), eps(:, :)
      type(trc_uccsd_ints_options_t), intent(in) :: opts
      type(error_t), intent(inout) :: error

      integer :: nmo, nalpha, nbeta, nfrozen
      logical :: uncorrelated

      nmo = merge(b%nao_sph, b%nao, b%spherical)
      nalpha = opts%nalpha
      nbeta = opts%nbeta
      nfrozen = opts%nfrozen
      if (opts%has_ecp) then
         call error%set(ERROR_VALIDATION, "trc_uccsd_ints: an ECP is not supported")
         return
      end if
      if (nfrozen < 0 .or. nfrozen > min(nalpha, nbeta)) then
         call error%set(ERROR_VALIDATION, "trc_uccsd_ints: the frozen-core count must lie between 0 and the "// &
                        "occupied count of either spin")
         return
      end if
      ! Zero-extent device arrays (and kernels over them) are not handled yet: refused, not miscomputed. Fewer than
      ! two correlated electrons form nothing (module header), so neither spin is refused for it.
      uncorrelated = (nalpha - nfrozen) + (nbeta - nfrozen) < 2
      if (nalpha - nfrozen < 1 .and. .not. uncorrelated) then
         call error%set(ERROR_VALIDATION, "trc_uccsd_ints: the alpha spin has no active occupied orbital; "// &
                        "a spin without one is not supported yet")
         return
      end if
      if (nbeta - nfrozen < 1 .and. .not. uncorrelated) then
         call error%set(ERROR_VALIDATION, "trc_uccsd_ints: the beta spin has no active occupied orbital; "// &
                        "a spin without one is not supported yet")
         return
      end if
      if (nmo - max(nalpha, nbeta) < 1) then
         call error%set(ERROR_VALIDATION, "trc_uccsd_ints: no virtual orbital to correlate in one spin")
         return
      end if
      if (size(cmo, 1) /= nmo .or. size(cmo, 2) /= nmo .or. size(cmo, 3) /= 2 .or. size(eps, 1) /= nmo .or. &
          size(eps, 2) /= 2) then
         call error%set(ERROR_VALIDATION, "trc_uccsd_ints: the orbitals are not sized by the basis's own space "// &
                        "(nmo, nmo, 2) and (nmo, 2), the spherical count for a spherical basis")
         return
      end if
      if (maxval(b%sh_l) > DF_LMAX) then
         call error%set(ERROR_VALIDATION, "trc_uccsd_ints: the orbital basis carries angular momentum above "// &
                        "what the density-fitting kernels were generated for (gen_df.py --lmax)")
         return
      end if
      if (maxval(aux%sh_l) > DF_LMAX_AUX) then
         call error%set(ERROR_VALIDATION, "trc_uccsd_ints: the auxiliary basis carries angular momentum above "// &
                        "what the density-fitting kernels were generated for (gen_df.py --lmax-aux)")
         return
      end if
   end subroutine uccsd_ints_check

   pure function spin_block_bytes(no, nv, all_blocks) result(n)
      !! Bytes of one spin's dense blocks: ooov and ovov, and oooo and oovv with `all_blocks`
      integer, intent(in) :: no, nv
      logical, intent(in) :: all_blocks
      integer(int64) :: n
      integer(int64) :: o, v

      o = no
      v = nv
      n = 8_int64*(o**3*v + o*o*v*v)
      if (all_blocks) n = n + 8_int64*(o**4 + o*o*v*v)
   end function spin_block_bytes

   pure function mixed_block_bytes(noa, nva, nob, nvb, all_blocks) result(n)
      !! Bytes of the mixed blocks: (ij|KA), (IJ|ka), (ia|JB), and (ij|KL), (ij|AB), (IJ|ab) with `all_blocks`
      integer, intent(in) :: noa, nva, nob, nvb
      logical, intent(in) :: all_blocks
      integer(int64) :: n
      integer(int64) :: oa, va, ob, vb

      oa = noa
      va = nva
      ob = nob
      vb = nvb
      n = 8_int64*(oa*oa*ob*vb + ob*ob*oa*va + oa*va*ob*vb)
      if (all_blocks) n = n + 8_int64*(oa*oa*ob*ob + oa*oa*vb*vb + ob*ob*va*va)
   end function mixed_block_bytes

   subroutine spin_setup(sp, no, nv, naux, eps_o, eps_v)
      !! Allocates one spin's factors (zeroed host mirror, created on the device) and its orbital energies
      !! (copied in); the dense blocks come later, after the factors exist
      type(trc_uccsd_spin_t), intent(inout) :: sp
      integer, intent(in) :: no, nv, naux
      real(dp), intent(in) :: eps_o(no), eps_v(nv)

      sp%no = no
      sp%nv = nv
      allocate (sp%eps_o(no), sp%eps_v(nv))
      sp%eps_o = eps_o
      sp%eps_v = eps_v
      !$acc enter data copyin(sp%eps_o, sp%eps_v)
      allocate (sp%b_oo(no*no, naux), sp%b_ov(no*nv, naux), sp%b_vv(nv*nv, naux))
      ! Touch the host mirror before the closing `update self` writes it (trc_rccsd_ints: at the rank-four blocks).
      sp%b_oo = 0.0_dp
      sp%b_ov = 0.0_dp
      sp%b_vv = 0.0_dp
      !$acc enter data create(sp%b_oo, sp%b_ov, sp%b_vv)
   end subroutine spin_setup

   subroutine spin_blocks(sp, naux, la, all_blocks)
      !! One spin's dense blocks from its factors, one GEMM each on the device: ooov and ovov, and oooo and oovv with
      !! `all_blocks` (the caller times the piece and counts the flops, `spin_block_flops`)
      type(trc_uccsd_spin_t), intent(inout) :: sp
      integer, intent(in) :: naux
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(in) :: all_blocks

      integer :: no, nv

      no = sp%no
      nv = sp%nv
      allocate (sp%ooov(no, no, no, nv), sp%ovov(no, nv, no, nv))
      ! zeroed on the host before the `update self` (trc_rccsd_ints: at the rank-four blocks)
      sp%ooov = 0.0_dp
      sp%ovov = 0.0_dp
      !$acc enter data create(sp%ooov, sp%ovov)
      call la%gemm("N", "T", no*no, no*nv, naux, 1.0_dp, sp%b_oo, no*no, sp%b_ov, no*nv, 0.0_dp, sp%ooov, no*no)
      call la%gemm("N", "T", no*nv, no*nv, naux, 1.0_dp, sp%b_ov, no*nv, sp%b_ov, no*nv, 0.0_dp, sp%ovov, no*nv)
      !$acc update self(sp%ooov, sp%ovov)
      if (.not. all_blocks) return
      allocate (sp%oooo(no, no, no, no), sp%oovv(no, no, nv, nv))
      sp%oooo = 0.0_dp
      sp%oovv = 0.0_dp
      !$acc enter data create(sp%oooo, sp%oovv)
      call la%gemm("N", "T", no*no, no*no, naux, 1.0_dp, sp%b_oo, no*no, sp%b_oo, no*no, 0.0_dp, sp%oooo, no*no)
      call la%gemm("N", "T", no*no, nv*nv, naux, 1.0_dp, sp%b_oo, no*no, sp%b_vv, nv*nv, 0.0_dp, sp%oovv, no*no)
      !$acc update self(sp%oooo, sp%oovv)
   end subroutine spin_blocks

   subroutine spin_pull(sp)
      !! Host copies of one spin's factors from the device (the host pages were touched at allocation; `spin_blocks`
      !! brings its own blocks back)
      type(trc_uccsd_spin_t), intent(inout) :: sp

      !$acc update self(sp%b_oo, sp%b_ov, sp%b_vv)
   end subroutine spin_pull

   pure function spin_block_flops(no, nv, naux, all_blocks) result(f)
      !! 2 m n k of `spin_blocks`' GEMMs
      integer, intent(in) :: no, nv, naux
      logical, intent(in) :: all_blocks
      integer(int64) :: f

      f = rccsd_steps_gemm_flops(no*no, no*nv, naux) + rccsd_steps_gemm_flops(no*nv, no*nv, naux)
      if (all_blocks) f = f + rccsd_steps_gemm_flops(no*no, no*no, naux) + rccsd_steps_gemm_flops(no*no, nv*nv, naux)
   end function spin_block_flops

   subroutine uccsd_ints_build(ints, b, aux, pl, cmo, eps, la, opts)
      !! Builds every block from the UHF orbitals. `cmo` (nmo, nmo, 2) and `eps` (nmo, 2) are the SCF's, alpha in
      !! column/plane 1 and beta in 2 (trc_scf_result_t's layout), occupied first, in the space of the basis (the
      !! SPHERICAL count for a spherical basis). The basis and pair list are device-resident as the SCF leaves them;
      !! `la` belongs to the caller, who releases it. Success or refusal is reported in `ints%status` (a refusal
      !! leaves the type empty).
      class(trc_uccsd_ints_t), intent(inout) :: ints
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: cmo(:, :, :), eps(:, :)
      type(trc_linalg_t), intent(inout) :: la
      type(trc_uccsd_ints_options_t), intent(in) :: opts

      integer :: nalpha, nbeta, nfz, nmo, noa, nva, nob, nvb, nacta, nactb, naux, nblk
      integer(int64) :: fixed, factors, blocks, f
      real(dp), allocatable :: cin(:, :), cact(:, :)
      type(timer_type) :: tc

      call ints%release()
      call ints%status%clear()
      call uccsd_ints_check(b, aux, cmo, eps, opts, ints%status)
      if (ints%status%has_error()) return
      nalpha = opts%nalpha
      nbeta = opts%nbeta
      nfz = opts%nfrozen
      nmo = merge(b%nao_sph, b%nao, b%spherical)
      noa = nalpha - nfz
      nob = nbeta - nfz
      nva = nmo - nalpha
      nvb = nmo - nbeta
      nacta = noa + nva
      nactb = nob + nvb
      naux = merge(aux%nao_sph, aux%nao, aux%spherical)
      nblk = aux%nao
      if (opts%aux_block > 0) nblk = opts%aux_block
      if (noa + nob < 2) then
         ! fewer than two correlated electrons: the spaces and the stamp, no array (module header)
         ints%naux = naux
         ints%nfrozen = nfz
         ints%spin(UCCSD_ALPHA)%no = noa
         ints%spin(UCCSD_ALPHA)%nv = nva
         ints%spin(UCCSD_BETA)%no = nob
         ints%spin(UCCSD_BETA)%nv = nvb
         ints%stamp = rccsd_ints_next_stamp()
         return
      end if
      ! The largest set of arrays the build holds at once (rccsd_ints_fit_peak_bytes' stages) with both spins: their
      ! orbital energies, both spins' factors, both spins' active orbitals side by side, then every dense block.
      fixed = 8_int64*(nacta + nactb)
      factors = 8_int64*naux*(int(noa, int64)*noa + int(noa, int64)*nva + int(nva, int64)*nva + &
                              int(nob, int64)*nob + int(nob, int64)*nvb + int(nvb, int64)*nvb)
      blocks = spin_block_bytes(noa, nva, opts%all_blocks) + spin_block_bytes(nob, nvb, opts%all_blocks) + &
               mixed_block_bytes(noa, nva, nob, nvb, opts%all_blocks)
      if (.not. device_memory_fits(ints%status, "trc_uccsd_ints: the fitted integral blocks (alpha o "// &
                                   to_string(noa)//" v "//to_string(nva)//", beta o "//to_string(nob)//" v "// &
                                   to_string(nvb)//", "//to_string(naux)//" auxiliary functions)", &
                                   rccsd_ints_fit_peak_bytes(b, aux, nblk, nacta + nactb, fixed, factors, blocks))) return

      ! Nothing below can return early: every `enter data` has its `exit data` before the routine ends (or in
      ! `release`, for the components). The kernels and library calls stop the program on their own failures.
      ints%naux = naux
      ints%nfrozen = nfz
      call spin_setup(ints%spin(UCCSD_ALPHA), noa, nva, naux, eps(nfz + 1:nalpha, 1), eps(nalpha + 1:nmo, 1))
      call spin_setup(ints%spin(UCCSD_BETA), nob, nvb, naux, eps(nfz + 1:nbeta, 2), eps(nbeta + 1:nmo, 2))

      ! Both spins' active orbitals in the Cartesian AO space, side by side: alpha (occupied, virtual) in columns
      ! 1:nacta, beta after them.
      allocate (cin(nmo, nacta + nactb), cact(b%nao, nacta + nactb))
      cin(:, 1:nacta) = cmo(:, nfz + 1:nmo, 1)
      cin(:, nacta + 1:nacta + nactb) = cmo(:, nfz + 1:nmo, 2)
      call rccsd_ints_active_cart(b, nacta + nactb, cin, cact)
      deallocate (cin)
      call rccsd_ints_fit(b, aux, pl, la, nblk, nacta + nactb, cact, "uccsd", ints%seconds, ints%flops, &
                       noa, nva, ints%spin(UCCSD_ALPHA)%b_oo, ints%spin(UCCSD_ALPHA)%b_ov, ints%spin(UCCSD_ALPHA)%b_vv, &
                       nob, nvb, ints%spin(UCCSD_BETA)%b_oo, ints%spin(UCCSD_BETA)%b_ov, ints%spin(UCCSD_BETA)%b_vv)
      !$acc exit data delete(cact)
      deallocate (cact)

      call rccsd_ints_piece_on(la, "uccsd", RCCSD_ST_BLOCKS, tc)
      call spin_blocks(ints%spin(UCCSD_ALPHA), naux, la, opts%all_blocks)
      call spin_blocks(ints%spin(UCCSD_BETA), naux, la, opts%all_blocks)
      call mixed_blocks(ints, la, opts%all_blocks)
      f = spin_block_flops(noa, nva, naux, opts%all_blocks) + spin_block_flops(nob, nvb, naux, opts%all_blocks) + &
          rccsd_steps_gemm_flops(noa*noa, nob*nvb, naux) + rccsd_steps_gemm_flops(nob*nob, noa*nva, naux) + &
          rccsd_steps_gemm_flops(noa*nva, nob*nvb, naux)
      if (opts%all_blocks) f = f + rccsd_steps_gemm_flops(noa*noa, nob*nob, naux) + &
                               rccsd_steps_gemm_flops(noa*noa, nvb*nvb, naux) + rccsd_steps_gemm_flops(nob*nob, nva*nva, naux)
      call rccsd_ints_piece_off(ints%seconds, ints%flops, la, "uccsd", RCCSD_ST_BLOCKS, tc, f)
      call spin_pull(ints%spin(UCCSD_ALPHA))
      call spin_pull(ints%spin(UCCSD_BETA))
      ints%stamp = rccsd_ints_next_stamp()
   end subroutine uccsd_ints_build

   subroutine mixed_blocks(ints, la, all_blocks)
      !! The mixed-spin blocks, one GEMM of an alpha and a beta factor each, on the device, and their host copies:
      !! ooov_ab, ooov_ba and ovov_ab, and oooo_ab, oovv_ab and oovv_ba with `all_blocks`
      type(trc_uccsd_ints_t), intent(inout) :: ints
      type(trc_linalg_t), intent(inout) :: la
      logical, intent(in) :: all_blocks

      integer :: noa, nva, nob, nvb, naux

      associate (sa => ints%spin(UCCSD_ALPHA), sb => ints%spin(UCCSD_BETA))
         noa = sa%no
         nva = sa%nv
         nob = sb%no
         nvb = sb%nv
         naux = ints%naux
         allocate (ints%ooov_ab(noa, noa, nob, nvb), ints%ooov_ba(nob, nob, noa, nva), ints%ovov_ab(noa, nva, nob, nvb))
         ! zeroed on the host before the `update self` (trc_rccsd_ints: at the rank-four blocks)
         ints%ooov_ab = 0.0_dp
         ints%ooov_ba = 0.0_dp
         ints%ovov_ab = 0.0_dp
         !$acc enter data create(ints%ooov_ab, ints%ooov_ba, ints%ovov_ab)
         call la%gemm("N", "T", noa*noa, nob*nvb, naux, 1.0_dp, sa%b_oo, noa*noa, sb%b_ov, nob*nvb, 0.0_dp, &
                      ints%ooov_ab, noa*noa)
         call la%gemm("N", "T", nob*nob, noa*nva, naux, 1.0_dp, sb%b_oo, nob*nob, sa%b_ov, noa*nva, 0.0_dp, &
                      ints%ooov_ba, nob*nob)
         call la%gemm("N", "T", noa*nva, nob*nvb, naux, 1.0_dp, sa%b_ov, noa*nva, sb%b_ov, nob*nvb, 0.0_dp, &
                      ints%ovov_ab, noa*nva)
         !$acc update self(ints%ooov_ab, ints%ooov_ba, ints%ovov_ab)
         if (.not. all_blocks) return
         allocate (ints%oooo_ab(noa, noa, nob, nob), ints%oovv_ab(noa, noa, nvb, nvb), ints%oovv_ba(nob, nob, nva, nva))
         ints%oooo_ab = 0.0_dp
         ints%oovv_ab = 0.0_dp
         ints%oovv_ba = 0.0_dp
         !$acc enter data create(ints%oooo_ab, ints%oovv_ab, ints%oovv_ba)
         call la%gemm("N", "T", noa*noa, nob*nob, naux, 1.0_dp, sa%b_oo, noa*noa, sb%b_oo, nob*nob, 0.0_dp, &
                      ints%oooo_ab, noa*noa)
         call la%gemm("N", "T", noa*noa, nvb*nvb, naux, 1.0_dp, sa%b_oo, noa*noa, sb%b_vv, nvb*nvb, 0.0_dp, &
                      ints%oovv_ab, noa*noa)
         call la%gemm("N", "T", nob*nob, nva*nva, naux, 1.0_dp, sb%b_oo, nob*nob, sa%b_vv, nva*nva, 0.0_dp, &
                      ints%oovv_ba, nob*nob)
         !$acc update self(ints%oooo_ab, ints%oovv_ab, ints%oovv_ba)
      end associate
   end subroutine mixed_blocks

   subroutine uccsd_ints_mp2_energy(ints, e_aa, e_bb, e_ab)
      !! The UMP2 correlation energy from the host blocks, in its three spin parts:
      !!
      !!     e_aa = 1/2 sum_ijab (ia|jb) [(ia|jb) - (ib|ja)] / (e_i + e_j - e_a - e_b)   (every i, j, a, b)
      !!     e_bb   the same over the beta block
      !!     e_ab = sum_iaJB (ia|JB)^2 / (e_i + e_J - e_a - e_B)
      !!
      !! e_aa is 1/4 sum [(ia|jb) - (ib|ja)]^2 / D (pyscf's 0.25 t2aa . [ovov - ovov^T]) written with the
      !! symmetry of the square; e_aa + e_bb is the same-spin and e_ab the opposite-spin energy. Each sum runs in
      !! one fixed order (first index fastest), so the numbers do not depend on the thread count.
      class(trc_uccsd_ints_t), intent(in) :: ints
      real(dp), intent(out) :: e_aa, e_bb, e_ab

      integer :: i, j, a, b

      e_aa = 0.0_dp
      e_bb = 0.0_dp
      e_ab = 0.0_dp
      ! nothing to correlate, and no block formed (module header)
      if (ints%uncorrelated()) return
      e_aa = same_spin(ints%spin(UCCSD_ALPHA))
      e_bb = same_spin(ints%spin(UCCSD_BETA))
      associate (sa => ints%spin(UCCSD_ALPHA), sb => ints%spin(UCCSD_BETA))
         do b = 1, sb%nv
            do j = 1, sb%no
               do a = 1, sa%nv
                  do i = 1, sa%no
                     e_ab = e_ab + ints%ovov_ab(i, a, j, b)**2/(sa%eps_o(i) + sb%eps_o(j) - sa%eps_v(a) - sb%eps_v(b))
                  end do
               end do
            end do
         end do
      end associate

   end subroutine uccsd_ints_mp2_energy

   pure function uccsd_ints_uncorrelated(ints) result(uncorrelated)
      !! True for built integrals with fewer than two correlated electrons: every correlation energy is exactly zero and
      !! no block was formed (module header)
      class(trc_uccsd_ints_t), intent(in) :: ints
      logical :: uncorrelated

      uncorrelated = ints%stamp /= 0 .and. ints%spin(UCCSD_ALPHA)%no + ints%spin(UCCSD_BETA)%no < 2
   end function uccsd_ints_uncorrelated

   function same_spin(sp) result(e)
      !! 1/2 sum_ijab (ia|jb) [(ia|jb) - (ib|ja)] / D over one spin's host `ovov`, first index fastest
      type(trc_uccsd_spin_t), intent(in) :: sp
      real(dp) :: e

      integer :: i, j, a, b
      real(dp) :: iajb

      e = 0.0_dp
      do b = 1, sp%nv
         do j = 1, sp%no
            do a = 1, sp%nv
               do i = 1, sp%no
                  iajb = sp%ovov(i, a, j, b)
                  e = e + iajb*(iajb - sp%ovov(i, b, j, a))/(sp%eps_o(i) + sp%eps_o(j) - sp%eps_v(a) - sp%eps_v(b))
               end do
            end do
         end do
      end do
      e = 0.5_dp*e
   end function same_spin

end module trc_uccsd_ints
