#include "inc/trc_dc_index.inc"

module trc_rccsd_slab
   !!
   !! The new doubles amplitudes of RI-CCSD as SLABS owned by their last virtual index b (design:
   !! .claude/notes/RCCSD_DIST_AMPS_DESIGN.md, step 4c). No rank holds the whole new t2: rank r holds
   !! S(o, o, v, nb_r), the columns of the two blocks of trc_rccsd_layout it owns, in local order, and
   !!
   !!     t2n(:,:,:,B_r) = (S + S^T) / D,      S^T(i,j,a,b) = S(j,i,b,a)          (`rccsd_slab_finish`)
   !!
   !! with S^T from the transpose exchange of trc_rccsd_exch. Every term the amplitude update adds "symmetrised"
   !! (term(i,j,a,b) + term(j,i,b,a), trc_rccsd_update) enters S ONCE, unsymmetrised; a term that is symmetric by
   !! itself (the ovov base, the tau term of Woooo) enters with weight 1/2; the ladder enters as the upper triangle of
   !! its packed half, the diagonal weighted 1/2 (`rccsd_exch_packed_upper_add`). The owner of b and the owner of a then
   !! add the same two numbers in the two orders, so t2n(i,j,a,b) and t2n(j,i,b,a) are BITWISE equal ("pair-exact"),
   !! the denominator being the pair-symmetric (e_i + e_j) - (e_a + e_b) (`rccsd_slab_denominator`).
   !!
   !! WHAT IS HERE (no communication; the update and the checks drive them):
   !!   rccsd_slab_integral_terms  S of the terms formed from the integrals and t1: the ovov base (1/2), terms A and B of the
   !!                              T2 equation
   !!   rccsd_slab_dressed_terms   added to S: the tau term of Woooo (1/2), the Lvv and Loo terms
   !!   rccsd_slab_ring_terms      the slab of any owner's columns from the three ring terms of a whole W (`rccsd_w_wring`):
   !!                              the reference `rccsd_slab_ring_rows` is checked against; the update does not call it
   !!   rccsd_slab_ring_rows_panel the same for ONE last-index panel t2(:,:,:,a0:a0+nb-1) of the old amplitudes, which is all that
   !!                              the ring terms read of t2 (a later ring pass feeds it the panel it holds)
   !!   rccsd_slab_ring_rows       ADDS to this rank's own S the ring terms of its own rows (the rows D and Wvovo of
   !!                              `rccsd_w_wring_rows`), the term of a row a at the transposed place S^T would have it:
   !!                              no rank forms another's slab and no o^2 v^2 array exists; the update calls it on every
   !!                              rank, right after its terms and before its ladder passes (trc_rccsd_update, `slab_window`)
   !!   rccsd_slab_finish          (S + S^T)/D in place
   !!   rccsd_slab_step            the step new - old of the slab against the old t2's OWN columns (the DIIS error), and its max
   !!                              (`rccsd_slab_step_whole`: the same from the whole old t2)
   !! Each routine takes the arrays it reads as arguments and the columns as a `trc_rccsd_dslab_t`, so a check runs the
   !! ranks one after the other in one process. The work arrays travel in a `trc_rccsd_slab_work_t`, whose allocatables the
   !! caller fills with `move_alloc` from the arrays it lends (the same allocation, so the device mapping goes with it) and
   !! takes back after the call.
   !!
   use pic_types, only: dp, int32, int64
   use trc_rccsd_ints, only: trc_rccsd_ints_t, rccsd_ints_cols, rccsd_ints_ooov_cols
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t
   use trc_rccsd_w, only: trc_rccsd_w_t
   use trc_rccsd_layout, only: trc_rccsd_dslab_t, trc_rccsd_dims_t
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_rccsd_steps, only: rccsd_steps_gemm_flops
   implicit none
   private

   public :: trc_rccsd_slab_work_t, trc_rccsd_panel_t
   public :: rccsd_slab_integral_terms, rccsd_slab_dressed_terms, rccsd_slab_ring_terms, rccsd_slab_finish, rccsd_slab_step
   public :: rccsd_slab_axpy, rccsd_slab_ring_rows, rccsd_slab_ring_rows_panel, rccsd_slab_ring_rows_flops
   public :: rccsd_slab_step_whole
   public :: rccsd_slab_denominator, rccsd_slab_virtual, rccsd_slab_step_max

   type :: trc_rccsd_panel_t
      !! Which panel of t2 `rccsd_slab_ring_rows_panel` is handed: the last-index columns a0 .. a0 + nb - 1 of an o o v v array
      integer :: no = 0  !! o
      integer :: nv = 0  !! v
      integer :: a0 = 1  !! the first column virtual of the panel
      integer :: nb = 0  !! its width
   end type trc_rccsd_panel_t

   type :: trc_rccsd_slab_work_t
      !! The work arrays of the routines below, lent by the caller (module header); none is allocated here
      type(error_t) :: status  !! set by `rccsd_slab_ring_rows`: a refusal leaves its message here and writes nothing
      real(dp), allocatable :: w1(:)   !! o^2 v ncol or more: a term before it is added to S; the ring's X pack (o^2 v^2)
      real(dp), allocatable :: w2(:)   !! o^2 v ncol or more: R of term A; the ring Y pack
      real(dp), allocatable :: w3(:)   !! o^2 v ncol or more: the ring GEMM result
      real(dp), allocatable :: sm1(:)  !! o^3 ncol or more: U of term A, then x of term B
   end type trc_rccsd_slab_work_t

contains

   pure function rccsd_slab_denominator(eo_i, eo_j, ev_a, ev_b) result(d)
      !! (e_i + e_j) - (e_a + e_b): symmetric under (i,a) <-> (j,b) to the bit, as the sums are
      !$acc routine seq
      real(dp), intent(in) :: eo_i, eo_j, ev_a, ev_b
      real(dp) :: d

      d = (eo_i + eo_j) - (ev_a + ev_b)
   end function rccsd_slab_denominator

   pure function rccsd_slab_virtual(dl, f1, c1, f2) result(d)
      !! The virtual of column dl of a slab: the first block's f1 .. f1 + c1 - 1, then the second's from f2
      !$acc routine seq
      integer, intent(in) :: dl, f1, c1, f2
      integer :: d

      if (dl <= c1) then
         d = f1 + dl - 1
      else
         d = f2 + (dl - c1) - 1
      end if
   end function rccsd_slab_virtual

   subroutine rccsd_slab_integral_terms(ints, amps, n1, sl, wk, la, s)
      !! S(o,o,v,ncol) for the columns of `sl`, OVERWRITTEN with the terms of the T2 equation formed from the integrals and
      !! the amplitudes' t1 (module header): `amps` (t1 here; t2 is not read), N1 `n1` (o ncol naux, N1(j,b;P) of the
      !! slab's own columns b: `rccsd_inter_n1_rows`, in `scr%n1`):
      !!   1/2 ovov(i,a,j,b)                                                       the base
      !!   A:  R(i,a,j,b) - sum_k t1(k,a) U(k,i,j,b),  R = sum_P b_ov(ia,P) N1(jb,P),  U = sum_c oovv(k,i,c,b) t1(j,c)
      !!   B: -sum_k x(k,j,i,b) t1(k,a),  x(k,j,i,b) = sum_c ovov(k,c,j,b) t1(i,c) + ooov(i,k,j,b)
      !! the update's T2 terms with `kernel_add_sym` left to the transpose. Every read of oovv, ovov and ooov is in a column b
      !! of the LAST index, the slab's own: the oovv of term A is read at (k,i,c,b) for (k,i,b,c) (the virtuals of (ki|bc) are
      !! symmetric), and term B is formed at the TRANSPOSED place: the update's term B(i,j,a,b) = -sum_k x(k,i,j,a) t1(k,b) is
      !! summed over a, which no slab can read, so this rank adds B(j,i,b,a) at (i,j,a,b) instead, and S + S^T, the only thing
      !! ever used, is the same (x(k,j,i,b) is the update's x(k,i,j,a) with (i,a) <-> (j,b)). B's Y costs 2 o^3 v ncol flops
      !! (a batch of o ncol GEMMs (o,o,v)), 1/N of the 2 o^3 v^2 of the whole ovov, which is the `rccsd_update_t2_flops` x ncol/v
      !! share the update counts; the same Y from b_ov, O1(kj;P) b_ov(jb;P), would cost 2 o^3 ncol naux, more. Work arrays
      !! `wk%w1`, `wk%w2` (o^2 v ncol each), `wk%sm1` (o^3 ncol). All on the device; `la` runs the GEMMs.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(in) :: n1(*)
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_slab_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: s(*)

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, nov, no2, ncol, nrun, k, f1, c1, f2, nvc, c0
      integer :: vfirst(2), vcount(2), col0(2)
      integer(int64) :: n

      no = ints%no
      nv = ints%nv
      nov = no*nv
      no2 = no*no
      ncol = sl%ncol
      if (ncol <= 0) return
      n = int(no2, int64)*nv*ncol
      call sl%merged(nrun, vfirst, vcount, col0)
      ! the base
      call rccsd_ints_cols(ints, sl, f1, c1, f2, nvc)
      call kernel_slab_base(no, nv, ncol, f1, c1, f2, nvc, ints%ovov, s)
      ! A. R(i,a,j,bl) = sum_P b_ov(ia,P) N1(jb,P): rows (j,b) of N1 are contiguous per block of b
      do k = 1, nrun
         call la%gemm("N", "T", nov, no*vcount(k), ints%naux, 1.0_dp, ints%b_ov, nov, n1(1 + no*col0(k)), no*ncol, &
                      0.0_dp, wk%w2(1 + nov*no*col0(k)), nov)
      end do
      call kernel_perm_slab(no, nv, ncol, wk%w2, wk%w1)
      ! U(k,i,j,b) = sum_c oovv(k,i,c,b) t1(j,c), the batch over this block's b (the matrix (ki; c) of one b is contiguous), into
      ! sm1's local columns
      do k = 1, nrun
         c0 = merge(col0(k) + 1, vfirst(k), ints%own_cols)
         shape = trc_gemm_batch(no2, no, nv, vcount(k), lda=no2, ldb=no, ldc=no2, &
                                sa=int(no2, int64)*nv, sb=0_int64, sc=int(no2, int64)*no, transa="N", transb="T")
         call la%gemm_batched(shape, ints%oovv(1, 1, 1, c0), amps%t1, wk%sm1(1 + no2*no*col0(k)))
      end do
      ! term(ij,a,bl) -= sum_k U(k,ij,bl) t1(k,a), over the local columns
      shape = trc_gemm_batch(no2, nv, no, ncol, lda=no, ldb=no, ldc=no2, &
                             sa=int(no2, int64)*no, sb=0_int64, sc=int(no2, int64)*nv, transa="T", transb="N")
      call la%gemm_batched(shape, wk%sm1, amps%t1, wk%w1, -1.0_dp, 1.0_dp)
      call rccsd_slab_axpy(n, 1.0_dp, wk%w1, s)
      ! B at the transposed place: X(k,i,j,bl) = sum_c ovov(k,c,j,b) t1(i,c) + ooov(i,k,j,b), the batch over (j,b) of this run's
      ! contiguous (k,c) blocks of ovov, into sm1's local columns
      do k = 1, nrun
         c0 = merge(col0(k) + 1, vfirst(k), ints%own_cols)
         shape = trc_gemm_batch(no, no, nv, no*vcount(k), lda=no, ldb=no, ldc=no, &
                                sa=int(nov, int64), sb=0_int64, sc=int(no2, int64), transa="N", transb="T")
         call la%gemm_batched(shape, ints%ovov(1, 1, 1, c0), amps%t1, wk%sm1(1 + no2*no*col0(k)))
      end do
      call rccsd_ints_ooov_cols(ints, sl, f1, c1, f2, nvc)
      call kernel_add_ooov_b(no, ncol, f1, c1, f2, nvc, ints%ooov, wk%sm1)
      ! term(ij,a,bl) = -sum_k X(k,ij,bl) t1(k,a)
      shape = trc_gemm_batch(no2, nv, no, ncol, lda=no, ldb=no, ldc=no2, &
                             sa=int(no2, int64)*no, sb=0_int64, sc=int(no2, int64)*nv, transa="T", transb="N")
      call la%gemm_batched(shape, wk%sm1, amps%t1, wk%w1)
      call rccsd_slab_axpy(n, -1.0_dp, wk%w1, s)
   end subroutine rccsd_slab_integral_terms

   subroutine rccsd_slab_dressed_terms(amps, inter, woooo, sl, wk, la, s)
      !! ADDS to S(o,o,v,ncol) of the columns of `sl` the terms of the T2 equation formed from tau and the intermediates of the
      !! amplitudes (`inter`: tau, Loo, Lvv; `amps`: t2) and the whole Woooo `woooo` (o^4):
      !!   1/2 sum_kl Woooo(kl;ij) tau(k,l,a,b)       +sum_c t2(i,j,c,b) Lvv(a,c)       -sum_k Loo(k,i) t2(k,j,a,b)
      !! t2 is read in the slab's own columns only: `amps%t2own` when it is allocated (the slab route), else the whole `amps%t2`.
      !! Work array `wk%w1` (o^2 v ncol). On the device.
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      real(dp), intent(in) :: woooo(*)
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_slab_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: s(*)

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, no2, ncol, nrun, k
      integer :: vfirst(2), vcount(2), col0(2)
      integer(int64) :: n

      no = amps%no
      nv = amps%nv
      no2 = no*no
      ncol = sl%ncol
      if (ncol <= 0) return
      n = int(no2, int64)*nv*ncol
      call sl%merged(nrun, vfirst, vcount, col0)
      ! 1/2 Woooo(kl;ij) tau(kl;ab)
      do k = 1, nrun
         call la%gemm("T", "N", no2, nv*vcount(k), no2, 0.5_dp, woooo, no2, &
                      inter%tau(1, 1, 1, merge(col0(k) + 1, vfirst(k), inter%own)), no2, 1.0_dp, &
                      s(1 + no2*nv*col0(k)), no2)
      end do
      ! Lvv: term(ij,a,b) = sum_c t2(ij,c,b) Lvv(a,c), the batch over this block's b
      do k = 1, nrun
         shape = trc_gemm_batch(no2, nv, nv, vcount(k), lda=no2, ldb=nv, ldc=no2, &
                                sa=int(no2, int64)*nv, sb=0_int64, sc=int(no2, int64)*nv, transa="N", transb="T")
         if (allocated(amps%t2own)) then
            call la%gemm_batched(shape, amps%t2own(1, 1, 1, col0(k) + 1), inter%lvv, wk%w1(1 + no2*nv*col0(k)))
         else
            call la%gemm_batched(shape, amps%t2(1, 1, 1, vfirst(k)), inter%lvv, wk%w1(1 + no2*nv*col0(k)))
         end if
      end do
      call rccsd_slab_axpy(n, 1.0_dp, wk%w1, s)
      ! Loo: term(i;jab) = sum_k Loo(k,i) t2(k;jab)
      do k = 1, nrun
         if (allocated(amps%t2own)) then
            call la%gemm("T", "N", no, no*nv*vcount(k), no, 1.0_dp, inter%loo, no, amps%t2own(1, 1, 1, col0(k) + 1), no, &
                         0.0_dp, wk%w1(1 + no2*nv*col0(k)), no)
         else
            call la%gemm("T", "N", no, no*nv*vcount(k), no, 1.0_dp, inter%loo, no, amps%t2(1, 1, 1, vfirst(k)), no, 0.0_dp, &
                         wk%w1(1 + no2*nv*col0(k)), no)
         end if
      end do
      call rccsd_slab_axpy(n, -1.0_dp, wk%w1, s)
   end subroutine rccsd_slab_dressed_terms

   subroutine rccsd_slab_ring_terms(w, t2, sl, wk, la, c)
      !! The ring terms of the T2 equation, unsymmetrised, for the columns b of `sl`, OVERWRITING c(o,o,v,ncol):
      !!   +RD(ai;jb)         with RD = D(ai;kc) (t2(k,j,c,b) - 1/2 t2(k,j,b,c)),  D = 2 Wvoov - Wvovo
      !!   -1/2 Z(ai;jb)      with Z = Wvovo(ai;kc) t2(k,j,b,c)
      !!   -Z(bi;ja)          the same Z, rows (b,i)
      !! all at c(i,j,a,b); the three terms of the old form (2 Wvoov - Wvovo, Wvoov, Wvovo against two y packs) regrouped so
      !! Wvoov is never needed. `w%wvoov` holds D (`rccsd_w_wring`), not Wvoov. S + c holds what `t2_ring_terms` adds to t2n,
      !! before the symmetrisation, for those columns. The first rank (which holds W) calls it once per owner and sends the
      !! result. `wk%w1`, `wk%w2` are (o v)^2 packs, `wk%w3` holds the GEMM result (o^2 v ncol at least; it is read in the
      !! layouts the scatters of this module expect). Over the whole range (one run of every virtual) Z(bi;ja) is the product
      !! Z already formed, read at the swapped position: two GEMMs. A partial slab needs its own rows (b,i) of Z, a third GEMM.
      type(trc_rccsd_w_t), intent(in) :: w
      real(dp), intent(in) :: t2(*)
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_slab_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: c(*)

      integer :: no, nv, nov, ncol, nrun, k
      integer :: vfirst(2), vcount(2), col0(2)

      no = w%no
      nv = w%nv
      nov = no*nv
      ncol = sl%ncol
      if (ncol <= 0) return
      call sl%merged(nrun, vfirst, vcount, col0)
      call kernel_slab_zero(int(no, int64)*no*nv*ncol, c)
      ! RD: D is the (o v, o v) matrix as it stands
      call kernel_pack_ring_y(no, nv, 3, t2, wk%w2)
      do k = 1, nrun
         call la%gemm("N", "N", nov, no*vcount(k), nov, 1.0_dp, w%wvoov, nov, wk%w2(1 + nov*no*(vfirst(k) - 1)), nov, 0.0_dp, &
                      wk%w3(1 + nov*no*col0(k)), nov)
      end do
      call kernel_ring_scatter(no, nv, ncol, 1, 1.0_dp, wk%w3, c)
      ! Z(ai;jb) for the columns b of the slab
      call kernel_pack_ring_x(no, nv, w%wvovo, wk%w1)
      call kernel_pack_ring_y(no, nv, 2, t2, wk%w2)
      do k = 1, nrun
         call la%gemm("N", "N", nov, no*vcount(k), nov, 1.0_dp, wk%w1, nov, wk%w2(1 + nov*no*(vfirst(k) - 1)), nov, 0.0_dp, &
                      wk%w3(1 + nov*no*col0(k)), nov)
      end do
      call kernel_ring_scatter(no, nv, ncol, 1, -0.5_dp, wk%w3, c)
      if (nrun == 1 .and. vcount(1) == nv) then
         ! every column: the rows (b,i) of the same product
         call kernel_ring_scatter(no, nv, ncol, 2, -1.0_dp, wk%w3, c)
      else
         ! the rows (b,i) of this owner's, every column (a,j)
         call kernel_pack_ring_x3(no, nv, ncol, sl%first1, sl%count1, sl%first2, w%wvovo, wk%w1)
         call la%gemm("N", "N", ncol*no, nov, nov, 1.0_dp, wk%w1, ncol*no, wk%w2, nov, 0.0_dp, wk%w3, ncol*no)
         call kernel_ring_scatter(no, nv, ncol, 2, -1.0_dp, wk%w3, c)
      end if
   end subroutine rccsd_slab_ring_terms

   pure function rccsd_slab_ring_rows_flops(no, nv, ncol) result(flops)
      !! Flops of one `rccsd_slab_ring_rows` for a slab of `ncol` columns: two (o ncol, o v, o v) GEMMs, 2 m n k each
      integer, intent(in) :: no, nv, ncol
      integer(int64) :: flops

      flops = 2_int64*rccsd_steps_gemm_flops(no*ncol, no*nv, no*nv)
   end function rccsd_slab_ring_rows_flops

   subroutine rccsd_slab_ring_rows(dims, da, xa, t2, sl, wk, la, s)
      !! ADDS to this rank's slab s(o,o,v,ncol) (the array `rccsd_slab_integral_terms` writes) the ring terms of the rows b of
      !! `sl`, from the rows `da` = D(b i; k c) and `xa` = Wvovo(b,k,c,i) of the same slab (`rccsd_w_wring_rows`, (b,i) rows
      !! with b local and fastest, o^2 v ncol each), so that summed over the ranks of a layout and symmetrised S + S^T it
      !! equals the symmetrised ring terms of `rccsd_slab_ring_terms`, c(i,j,a,b) = RD(ai;jb) - 1/2 Z(ai;jb) - Z(bi;ja):
      !!   s(i,j,a,b) += -Z(b i; j a) + [RD - 1/2 Z](b j; i a),   RD = D Y3,  Z = Xr Y2
      !! The first is c's own -Z(bi;ja) at its place; the second is the term [RD - 1/2 Z](a i; j b) of the row a = b of this
      !! rank at the TRANSPOSED position (j,i,b,a): c^T(i,j,a,b) = c(j,i,b,a), and only S + S^T is ever used, so the owner of
      !! the row b adds it where S^T would have it. Y3(kc;ja) = t2(k,j,c,a) - 1/2 t2(k,j,a,c), Y2(kc;ja) = t2(k,j,a,c), and
      !! t2(k,j,a,c) = t2(j,k,c,a) (the pair symmetry of t2, which the slab form has), so both read ONE panel of t2 per batch of
      !! the column virtual a, the last-index columns t2(:,:,:,a0:a0+nb-1) (`rccsd_slab_ring_rows_panel`). The batches a0 are the
      !! OUTER loop and each panel is read once per call: the call is a loop over the panels of t2 and nothing else of t2 is read.
      !! The two GEMMs run over the column virtual a in batches of at most ncol, the pack of one batch of Y3 or Y2 (o v x o nb) in
      !! `wk%w1` (o^2 v ncol) and the product (ncol o x o nb) in `wk%w3` (o^2 ncol^2), scattered into s before the next. No
      !! array of o^2 v^2 elements. `da`, `xa`, `wk`, `t2`, `s` are on the device. A refusal (a work array or `da`, `xa` below
      !! the sizes above, an invalid slab) sets `wk%status` and writes nothing.
      type(trc_rccsd_dims_t), intent(in) :: dims  !! o and v
      real(dp), intent(in), contiguous :: da(:), xa(:)
      real(dp), intent(in) :: t2(*)
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_slab_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: s(*)

      integer :: no, nv, na, a0, nb

      call wk%status%clear()
      if (.not. ring_rows_ready(dims, da, xa, sl, wk)) return
      no = dims%no
      nv = dims%nv
      na = sl%ncol
      if (na <= 0) return
      do a0 = 1, nv, na
         nb = min(na, nv - a0 + 1)
         call ring_rows_batch(trc_rccsd_panel_t(no, nv, a0, nb), da, xa, t2(1 + int(no, int64)*no*nv*(a0 - 1)), sl, wk, la, s)
      end do
   end subroutine rccsd_slab_ring_rows

   subroutine rccsd_slab_ring_rows_panel(pn, da, xa, panel, sl, wk, la, s)
      !! The body of `rccsd_slab_ring_rows` for ONE batch: ADDS to s the ring terms of the rows of `sl` for the column virtuals
      !! a = pn%a0 .. pn%a0 + pn%nb - 1, from `panel` = the last-index columns t2(:,:,:,a0:a0+nb-1) of the old amplitudes
      !! (o o v nb), the only part of t2 it reads. Summed over a0 = 1, 1 + nb, ... with nb <= ncol (the batches of
      !! `rccsd_slab_ring_rows`) the calls are that routine; a ring pass that holds one panel at a time calls it for each. Same
      !! arguments and refusals; nb must be between 1 and ncol and a0 + nb - 1 at most v (`wk%status` otherwise)
      type(trc_rccsd_panel_t), intent(in) :: pn  !! o, v and the panel's columns
      real(dp), intent(in), contiguous :: da(:), xa(:)
      real(dp), intent(in) :: panel(*)  !! t2(:,:,:,a0:a0+nb-1), o o v nb
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_slab_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: s(*)

      call wk%status%clear()
      if (.not. ring_rows_ready(trc_rccsd_dims_t(pn%no, pn%nv), da, xa, sl, wk)) return
      if (sl%ncol <= 0) return
      if (pn%nb < 1 .or. pn%nb > sl%ncol .or. pn%a0 < 1 .or. pn%a0 + pn%nb - 1 > pn%nv) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_slab: ring rows: the panel is not 1 .. ncol columns of 1 .. v")
         return
      end if
      call ring_rows_batch(pn, da, xa, panel, sl, wk, la, s)
   end subroutine rccsd_slab_ring_rows_panel

   function ring_rows_ready(dims, da, xa, sl, wk) result(ok)
      !! True when the slab, `da`, `xa` and the work arrays have the sizes `rccsd_slab_ring_rows` needs; else `wk%status` says
      !! which not
      type(trc_rccsd_dims_t), intent(in) :: dims
      real(dp), intent(in), contiguous :: da(:), xa(:)
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_slab_work_t), intent(inout) :: wk
      logical :: ok

      integer :: no, nv, na
      integer(int64) :: nslab

      ok = .false.
      no = dims%no
      nv = dims%nv
      na = sl%ncol
      if (na <= 0) then
         ok = .true.
         return
      end if
      nslab = int(no, int64)*no*nv*na
      if (sl%count1 < 0 .or. sl%count2 < 0 .or. na /= sl%count1 + sl%count2 .or. na > nv .or. &
          nslab > int(huge(0_int32), int64)) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_slab: ring rows: the slab is not a set of at most v virtuals")
         return
      end if
      if (size(da, kind=int64) < nslab .or. size(xa, kind=int64) < nslab) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_slab: ring rows: da or xa is smaller than o^2 v ncol")
         return
      end if
      if (.not. allocated(wk%w1) .or. .not. allocated(wk%w3)) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_slab: ring rows: a work array is not allocated")
         return
      end if
      if (size(wk%w1, kind=int64) < nslab .or. size(wk%w3, kind=int64) < int(no, int64)*na*no*na) then
         call wk%status%set(ERROR_VALIDATION, "trc_rccsd_slab: ring rows: wk%w1 (o^2 v ncol) or wk%w3 (o^2 ncol^2) is too small")
         return
      end if
      ok = .true.
   end function ring_rows_ready

   subroutine ring_rows_batch(pn, da, xa, panel, sl, wk, la, s)
      !! The two GEMMs and scatters of one panel (`rccsd_slab_ring_rows_panel`, checks done)
      type(trc_rccsd_panel_t), intent(in) :: pn
      real(dp), intent(in), contiguous :: da(:), xa(:)
      real(dp), intent(in) :: panel(*)
      type(trc_rccsd_dslab_t), intent(in) :: sl
      type(trc_rccsd_slab_work_t), intent(inout) :: wk
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: s(*)

      integer :: no, nv, a0, nb, nov, na

      no = pn%no
      nv = pn%nv
      a0 = pn%a0
      nb = pn%nb
      nov = no*nv
      na = sl%ncol
      ! RD(bj; ia) = D Y3, added at (i,j,a,b)
      call kernel_pack_ring_yb(no, nv, 3, nb, panel, wk%w1)
      call la%gemm("N", "N", na*no, no*nb, nov, 1.0_dp, da, na*no, wk%w1, nov, 0.0_dp, wk%w3, na*no)
      call kernel_ring_rows_scatter(no, nv, na, a0, nb, 1, 1.0_dp, wk%w3, s)
      ! Z(bi; ja) = Xr Y2: the direct -Z(bi;ja), and the -1/2 Z(bj;ia) of the transposed term
      call kernel_pack_ring_yb(no, nv, 2, nb, panel, wk%w1)
      call la%gemm("N", "N", na*no, no*nb, nov, 1.0_dp, xa, na*no, wk%w1, nov, 0.0_dp, wk%w3, na*no)
      call kernel_ring_rows_scatter(no, nv, na, a0, nb, 2, -1.0_dp, wk%w3, s)
      call kernel_ring_rows_scatter(no, nv, na, a0, nb, 1, -0.5_dp, wk%w3, s)
   end subroutine ring_rows_batch

   subroutine rccsd_slab_finish(no, nv, eps_o, eps_v, sl, t, s)
      !! s(i,j,a,bl) = (s + t)/((e_i + e_j) - (e_a + e_b)) in place: `t` is S^T from the transpose exchange. The result is
      !! the new t2 of these columns, pair-exact (module header)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      type(trc_rccsd_dslab_t), intent(in) :: sl
      real(dp), intent(in) :: t(*)
      real(dp), intent(inout) :: s(*)

      if (sl%ncol <= 0) return
      call kernel_slab_finish(no, nv, sl%ncol, sl%first1, sl%count1, sl%first2, eps_o, eps_v, t, s)
   end subroutine rccsd_slab_finish

   subroutine rccsd_slab_step(no, nv, sl, new, old, d)
      !! d(i,j,a,bl) = new(i,j,a,bl) - old(i,j,a,bl) for the columns of `sl`: the step of the slab against the old t2's OWN
      !! columns `old` (o o v ncol, the slab's local column order, as `new` and `d`), the DIIS error before its packing. Every
      !! array is a slab; nothing else of the old t2 exists in the call
      integer, intent(in) :: no, nv
      type(trc_rccsd_dslab_t), intent(in) :: sl
      real(dp), intent(in) :: new(*)
      real(dp), intent(in) :: old(*)
      real(dp), intent(inout) :: d(*)

      if (sl%ncol <= 0) return
      call kernel_slab_step(int(no, int64)*no*nv*sl%ncol, new, old, d)
   end subroutine rccsd_slab_step

   subroutine rccsd_slab_step_whole(no, nv, sl, new, old, d)
      !! `rccsd_slab_step` for an old t2 that is still WHOLE (o o v v): each run of the slab's columns is a contiguous section
      !! of it, old(:,:,:,first:first+count-1), and that section is `rccsd_slab_step`'s own-columns argument. Only those
      !! columns are read
      integer, intent(in) :: no, nv
      type(trc_rccsd_dslab_t), intent(in) :: sl
      real(dp), intent(in) :: new(*)
      real(dp), intent(in) :: old(no, no, nv, nv)
      real(dp), intent(inout) :: d(*)

      integer :: nrun, k
      integer :: vfirst(2), vcount(2), col0(2)
      integer(int64) :: n0

      if (sl%ncol <= 0) return
      call sl%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         n0 = int(no, int64)*no*nv*col0(k)
         call kernel_slab_step(int(no, int64)*no*nv*vcount(k), new(1 + n0), old(1, 1, 1, vfirst(k)), d(1 + n0))
      end do
   end subroutine rccsd_slab_step_whole

   subroutine rccsd_slab_step_max(n, x, part, npart)
      !! part(1:npart) = the maxima of |x| over every npart-th element of x(1:n) (a kernel); the caller brings `part` to the
      !! host and takes its maximum
      integer, intent(in) :: n, npart
      real(dp), intent(in) :: x(*)
      real(dp), intent(inout) :: part(*)

      if (n <= 0 .or. npart <= 0) return
      call kernel_chunk_max(n, npart, x, part)
   end subroutine rccsd_slab_step_max

   subroutine rccsd_slab_axpy(n, f, x, y)
      !! y(1:n) += f x(1:n), a kernel
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: f
      real(dp), intent(in) :: x(*)
      real(dp), intent(inout) :: y(*)

      if (n <= 0) return
      call kernel_axpy(n, f, x, y)
   end subroutine rccsd_slab_axpy

   !
   ! the kernels: one flattened index each, items are pure `routine seq` with explicit-shape dummies
   !

   subroutine kernel_slab_zero(n, x)
      integer(int64), intent(in) :: n
      real(dp), intent(out) :: x(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         x(t) = 0.0_dp
      end do
   end subroutine kernel_slab_zero

   subroutine kernel_axpy(n, f, x, y)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: f
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         y(t) = y(t) + f*x(t)
      end do
   end subroutine kernel_axpy

   subroutine kernel_slab_base(no, nv, ncol, f1, c1, f2, nvc, ovov, s)
      !! s(i,j,a,bl) = ovov(i,a,j,b)/2, b the virtual of column bl (`rccsd_ints_cols`: f1, c1, f2 and ovov's last extent nvc)
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nvc
      real(dp), intent(in) :: ovov(no, nv, no, nvc)
      real(dp), intent(out) :: s(no*no*nv*ncol)
      integer :: t

      do concurrent(t=1:no*no*nv*ncol)
         s(t) = base_item(TRC_DC_INDEX(t), no, nv, f1, c1, f2, ovov)
      end do
   end subroutine kernel_slab_base

   subroutine kernel_perm_slab(no, nv, ncol, r1, term)
      !! term(i,j,a,bl) = r1(i,a,j,bl)
      integer, intent(in) :: no, nv, ncol
      real(dp), intent(in) :: r1(no, nv, no, ncol)
      real(dp), intent(out) :: term(no*no*nv*ncol)
      integer :: t

      do concurrent(t=1:no*no*nv*ncol)
         term(t) = perm_item(TRC_DC_INDEX(t), no, nv, r1)
      end do
   end subroutine kernel_perm_slab

   subroutine kernel_add_ooov_b(no, ncol, f1, c1, f2, nvc, ooov, x)
      !! x(k,i,j,bl) += ooov(i,k,j,b), b the column of ooov that the slab's column bl is (`rccsd_ints_ooov_cols`): the ooov half
      !! of term B at its own columns (x(k,i,j,a) = y(k,j,i,a) + ooov(j,k,i,a) of mqc's tmp2b, with (i,a) <-> (j,b))
      integer, intent(in) :: no, ncol, f1, c1, f2, nvc
      real(dp), intent(in) :: ooov(no, no, no, nvc)
      real(dp), intent(inout) :: x(no*no*no*ncol)
      integer :: t

      do concurrent(t=1:no*no*no*ncol)
         x(t) = x(t) + ooov_b_item(TRC_DC_INDEX(t), no, f1, c1, f2, ooov)
      end do
   end subroutine kernel_add_ooov_b

   subroutine kernel_pack_ring_x(no, nv, wvovo, x)
      !! x(a,i,k,c) = Wvovo(a,k,c,i)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: wvovo(nv, no, nv, no)
      real(dp), intent(out) :: x(nv*no*no*nv)
      integer :: t

      do concurrent(t=1:nv*no*no*nv)
         x(t) = ring_x_item(TRC_DC_INDEX(t), no, nv, wvovo)
      end do
   end subroutine kernel_pack_ring_x

   subroutine kernel_pack_ring_x3(no, nv, ncol, f1, c1, f2, wvovo, x)
      !! x(Al,i,k,c) = Wvovo(A,k,c,i), A the virtual of the owner's column Al: the rows (A,i) of the third ring's X
      integer, intent(in) :: no, nv, ncol, f1, c1, f2
      real(dp), intent(in) :: wvovo(nv, no, nv, no)
      real(dp), intent(out) :: x(ncol*no*no*nv)
      integer :: t

      do concurrent(t=1:ncol*no*no*nv)
         x(t) = ring_x3_item(TRC_DC_INDEX(t), no, nv, ncol, f1, c1, f2, wvovo)
      end do
   end subroutine kernel_pack_ring_x3

   subroutine kernel_pack_ring_y(no, nv, which, t2, y)
      !! y(k,c,j,b): which = 2: t2(k,j,b,c); 3: t2(k,j,c,b) - 1/2 t2(k,j,b,c)
      integer, intent(in) :: no, nv, which
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp), intent(out) :: y(no*nv*no*nv)
      integer :: t

      do concurrent(t=1:no*nv*no*nv)
         y(t) = ring_y_item(TRC_DC_INDEX(t), no, nv, which, t2)
      end do
   end subroutine kernel_pack_ring_y

   subroutine kernel_ring_scatter(no, nv, ncol, which, factor, r, c)
      !! c(i,j,a,bl) += factor r(.,.): which = 1 reads the (o v) x (o ncol) product r((i-1)v+a, (bl-1)o+j); which = 2 the
      !! (ncol o) x (o v) product of the rows (b,i), r((i-1) ncol + bl, (a-1)o+j)
      integer, intent(in) :: no, nv, ncol, which
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: r(no*nv*no*ncol)
      real(dp), intent(inout) :: c(no*no*nv*ncol)
      integer :: t

      do concurrent(t=1:no*no*nv*ncol)
         c(t) = c(t) + ring_scatter_item(TRC_DC_INDEX(t), no, nv, ncol, which, factor, r)
      end do
   end subroutine kernel_ring_scatter

   subroutine kernel_pack_ring_yb(no, nv, which, nb, panel, y)
      !! y(k,c,j,ap) of the panel p(.,.,.,ap) = t2(.,.,.,a), a = a0 + ap - 1, whose columns are the only ones read:
      !! which = 2: t2(k,j,a,c) = p(j,k,c,ap); 3: t2(k,j,c,a) - 1/2 t2(k,j,a,c) = p(k,j,c,ap) - 1/2 p(j,k,c,ap)
      integer, intent(in) :: no, nv, which, nb
      real(dp), intent(in) :: panel(no, no, nv, nb)
      real(dp), intent(out) :: y(no*nv*no*nb)
      integer :: t

      do concurrent(t=1:no*nv*no*nb)
         y(t) = ring_yb_item(TRC_DC_INDEX(t), no, nv, which, nb, panel)
      end do
   end subroutine kernel_pack_ring_yb

   subroutine kernel_ring_rows_scatter(no, nv, na, a0, nb, which, factor, r, s)
      !! s(i,j,a,bl) += factor r(.,.) for the batch of columns a = a0 + ap - 1 (each element of s once): which = 1 reads the
      !! (na o) x (o nb) product at (bl + na (j-1), i + o (ap-1)), which = 2 at (bl + na (i-1), j + o (ap-1))
      integer, intent(in) :: no, nv, na, a0, nb, which
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: r(na*no*no*nb)
      real(dp), intent(inout) :: s(no*no*nv*na)
      integer :: t

      do concurrent(t=1:no*no*nb*na)
         s(ring_rows_dst(TRC_DC_INDEX(t), no, nv, a0, nb)) = s(ring_rows_dst(TRC_DC_INDEX(t), no, nv, a0, nb)) + &
                                                             ring_rows_item(TRC_DC_INDEX(t), no, na, nb, which, factor, r)
      end do
   end subroutine kernel_ring_rows_scatter

   subroutine kernel_slab_finish(no, nv, ncol, f1, c1, f2, eps_o, eps_v, t, s)
      !! s = (s + t)/D
      integer, intent(in) :: no, nv, ncol, f1, c1, f2
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      real(dp), intent(in) :: t(no*no*nv*ncol)
      real(dp), intent(inout) :: s(no*no*nv*ncol)
      integer :: tt

      do concurrent(tt=1:no*no*nv*ncol)
         s(tt) = finish_item(TRC_DC_INDEX(tt), no, nv, f1, c1, f2, eps_o, eps_v, t, s)
      end do
   end subroutine kernel_slab_finish

   subroutine kernel_slab_step(n, new, old, d)
      !! d = new - old over n elements (columns of a slab and the same columns of the old t2)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: new(n)
      real(dp), intent(in) :: old(n)
      real(dp), intent(out) :: d(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         d(t) = new(t) - old(t)
      end do
   end subroutine kernel_slab_step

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

   !
   ! the items
   !

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! t - 1 = (i1-1) + n1 ((i2-1) + n2 ((i3-1) + n3 (i4-1))); see trc_rccsd_update's split4 for the macro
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

   pure function base_item(t, no, nv, f1, c1, f2, ovov) result(v)
      !! ovov(i,a,j,b)/2 at s(i,j,a,bl), position t of (no, no, nv, ncol)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      real(dp), intent(in) :: ovov(no, nv, no, *)
      real(dp) :: v
      integer :: i, j, a, bl

      call split4(t, no, no, nv, i, j, a, bl)
      v = 0.5_dp*ovov(i, a, j, rccsd_slab_virtual(bl, f1, c1, f2))
   end function base_item

   pure function perm_item(t, no, nv, r1) result(v)
      !! r1(i,a,j,bl) at term(i,j,a,bl), position t of (no, no, nv, ncol)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: r1(no, nv, no, *)
      real(dp) :: v
      integer :: i, j, a, bl

      call split4(t, no, no, nv, i, j, a, bl)
      v = r1(i, a, j, bl)
   end function perm_item

   pure function ooov_b_item(t, no, f1, c1, f2, ooov) result(v)
      !! ooov(i,k,j,b) at x(k,i,j,bl), position t of (no, no, no, ncol)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, f1, c1, f2
      real(dp), intent(in) :: ooov(no, no, no, *)
      real(dp) :: v
      integer :: k, i, j, bl

      call split4(t, no, no, no, k, i, j, bl)
      v = ooov(i, k, j, rccsd_slab_virtual(bl, f1, c1, f2))
   end function ooov_b_item

   pure function ring_x_item(t, no, nv, wvovo) result(v)
      !! x(a,i,k,c) = Wvovo(a,k,c,i) at position t of (nv, no, no, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: wvovo(nv, no, nv, no)
      real(dp) :: v
      integer :: a, i, k, c

      call split4(t, nv, no, no, a, i, k, c)
      v = wvovo(a, k, c, i)
   end function ring_x_item

   pure function ring_x3_item(t, no, nv, ncol, f1, c1, f2, wvovo) result(v)
      !! Wvovo(A,k,c,i) at x(Al,i,k,c), position t of (ncol, no, no, nv), A the virtual of column Al
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, ncol, f1, c1, f2
      real(dp), intent(in) :: wvovo(nv, no, nv, no)
      real(dp) :: v
      integer :: al, i, k, c

      call split4(t, ncol, no, no, al, i, k, c)
      v = wvovo(rccsd_slab_virtual(al, f1, c1, f2), k, c, i)
   end function ring_x3_item

   pure function ring_y_item(t, no, nv, which, t2) result(v)
      !! y(k,c,j,b) at position t of (no, nv, no, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, which
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp) :: v
      integer :: k, c, j, b

      call split4(t, no, nv, no, k, c, j, b)
      if (which == 3) then
         v = t2(k, j, c, b) - 0.5_dp*t2(k, j, b, c)
      else
         v = t2(k, j, b, c)
      end if
   end function ring_y_item

   pure function ring_scatter_item(t, no, nv, ncol, which, factor, r) result(v)
      !! factor r(...) at c(i,j,a,bl), position t of (no, no, nv, ncol)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, ncol, which
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: r(*)
      real(dp) :: v
      integer :: i, j, a, bl

      call split4(t, no, no, nv, i, j, a, bl)
      if (which == 1) then
         v = factor*r(((i - 1)*nv + a) + no*nv*(int(bl - 1, int64)*no + j - 1))
      else
         v = factor*r(((i - 1)*ncol + bl) + int(ncol, int64)*no*(int(a - 1, int64)*no + j - 1))
      end if
   end function ring_scatter_item

   pure function finish_item(t, no, nv, f1, c1, f2, eps_o, eps_v, tt, s) result(v)
      !! (s + t)/D at position t of (no, no, nv, ncol)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      real(dp), intent(in) :: tt(*), s(*)
      real(dp) :: v
      integer :: i, j, a, bl

      call split4(t, no, no, nv, i, j, a, bl)
      v = (s(t) + tt(t))/rccsd_slab_denominator(eps_o(i), eps_o(j), eps_v(a), eps_v(rccsd_slab_virtual(bl, f1, c1, f2)))
   end function finish_item

   pure function chunk_max_item(p, n, npart, e) result(v)
      !! max |e| over elements p, p + npart, p + 2 npart, ... <= n
      !$acc routine seq
      integer, intent(in) :: p
      integer, intent(in) :: n, npart
      real(dp), intent(in) :: e(n)
      real(dp) :: v
      integer :: k

      v = 0.0_dp
      do k = p, n, npart
         v = max(v, abs(e(k)))
      end do
   end function chunk_max_item

   pure function ring_yb_item(t, no, nv, which, nb, panel) result(v)
      !! y(k,c,j,ap) at position t of (no, nv, no, nb), from the panel alone: t2(k,j,a,c) is read as panel(j,k,c,ap)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, which, nb
      real(dp), intent(in) :: panel(no, no, nv, nb)
      real(dp) :: v
      integer :: k, c, j, ap

      call split4(t, no, nv, no, k, c, j, ap)
      if (which == 3) then
         v = panel(k, j, c, ap) - 0.5_dp*panel(j, k, c, ap)
      else
         v = panel(j, k, c, ap)
      end if
   end function ring_yb_item

   pure function ring_rows_dst(t, no, nv, a0, nb) result(p)
      !! Position in s(i,j,a,bl) of the element at position t of (no, no, nb, na) = (i, j, ap, bl), a = a0 + ap - 1
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, a0, nb
      integer :: p
      integer :: i, j, ap, bl

      call split4(t, no, no, nb, i, j, ap, bl)
      p = i + no*((j - 1) + no*((a0 + ap - 2) + nv*(bl - 1)))
   end function ring_rows_dst

   pure function ring_rows_item(t, no, na, nb, which, factor, r) result(v)
      !! factor r(...) at position t of (no, no, nb, na) = (i, j, ap, bl)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, na, nb, which
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: r(na*no*no*nb)
      real(dp) :: v
      integer :: i, j, ap, bl

      call split4(t, no, no, nb, i, j, ap, bl)
      if (which == 1) then
         v = factor*r(bl + na*((j - 1) + no*((i - 1) + no*(ap - 1))))
      else
         v = factor*r(bl + na*((i - 1) + no*((j - 1) + no*(ap - 1))))
      end if
   end function ring_rows_item

end module trc_rccsd_slab
