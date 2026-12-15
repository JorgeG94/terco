!
! The particle-particle ladder of the t2 equation of a closed-shell RI-CCSD(T)
! calculation, in its three forms, and the t1 dressing that goes with it.
!
! Ported from the same author's mqc_czt_rcc.f90 (ladder_accumulate,
! ri_ladder_pair, ri_ladder_direct, ladder_t1_dressing, the fitted branch of
! particle_ladder). Chemists' notation, spatial orbitals, REAL orbitals; the
! integral blocks, tau and the amplitudes are those of trc_rccsd_ints and
! trc_rccsd_inter.
!
! WHAT IS COMPUTED. With the fitted (ac|bd) = sum_P b_vv(a,c; P) b_vv(b,d; P)
! (b_vv(ab,P) has a fastest), mqc's ladder and its dressing add to the new t2,
! before any symmetrisation and before the denominators, exactly
!
!   ladder    L(i,j,a,b)  = sum_cd (ac|bd) tau(i,j,c,d)           einsum 'ijcd,acbd->ijab'
!   dressing  D(i,j,a,b)  = - sum_cd [ sum_k ovvv(k,d,a,c) t1(k,b)
!                                    + sum_k ovvv(k,c,b,d) t1(k,a) ] tau(i,j,c,d)
!   total     L + D       = sum_cd Wvvvv(a,b,c,d) tau(i,j,c,d)    einsum 'abcd,ijcd->ijab'
!
! with Wvvvv(a,b,c,d) = (ac|bd) - sum_k ovvv(k,d,a,c) t1(k,b) - sum_k ovvv(k,c,b,d) t1(k,a)
! (pyscf/cc/rintermediates.py cc_Wvvvv: einsum('kdac,kb->abcd', ovvv, -t1) and
! einsum('kcbd,ka->abcd', ovvv, t1) added to eris.vvvv.transpose(0,2,1,3)).
! So L + D is the `t2new += lib.einsum('abcd,ijcd->ijab', Wvvvv, tau)` line of
! pyscf/cc/rccsd.py update_amps: no factor, no symmetrisation. PySCF's
! `mycc._add_vvvv(t1, t2, eris)` (ccsd.py _add_vvvv_full, einsum
! 'ijcd,acbd->ijab' on tau = t2 + t1 t1) is only L, the UNDRESSED ladder: the
! ovvv terms are applied elsewhere in pyscf's update_amps. The test therefore
! compares L with the `ladder` probe, and L + D, D with two further probes
! (`ladder_w`, `dressing`) that generate.py writes from cc_Wvvvv.
!
! SYMMETRY. L, D and L + D satisfy R(i,j,a,b) = R(j,i,b,a) when tau does
! (tau(j,i,d,c) = tau(i,j,c,d), true for t2 = MP2 and every converged t2): for L
! swap the roles of c and d and use (bd|ac) = (ac|bd); the two terms of D are
! mapped into each other by the same swap.
!
! LAYOUT. Results are in mqc's (i,j,a,b) layout, first index fastest, in
! `trc_rccsd_ladder_t%h`. `rccsd_ladder_pp` OVERWRITES it with L,
! `rccsd_ladder_dressing` ADDS D to it (so on a freshly initialised, zeroed
! type it gives D alone), `rccsd_ladder_build` is the two in that order.
!
! THE THREE FORMS (o = active occupied, v = virtual, P = auxiliary functions; MACs
! are multiply-adds, flops are twice that). None ever holds (ab|cd) whole:
!
!   ASSEMBLED  for a batch of nb compound columns cd = c + v (d-1)
!                W(a,b,cd) = (ac|bd) = sum_P b_vv(a,c;P) b_vv(b,d;P)
!              is one strided batched GEMM per run of columns that share d
!              (m = n = v, k = naux, the c-th A item is the rows (c-1)v+1..c v of
!              b_vv, B is the rows of d for every item): the raw (ab|cd) = one GEMM
!              of b_vv against b_vv would give (ab|cd), not the (ac|bd) the ladder
!              needs, and re-sorting it would cost a pass over v^2 nb. Then
!                L(ij; ab) += tau(ij; cd-batch) . W(ab; cd-batch)^T
!              is ONE GEMM per batch (m = o^2, n = v^2, k = nb; tau and the
!              result are the matrices their memory already is).
!                MACs  naux v^4 + o^2 v^4     scratch  v^2 cd_batch
!              The default cd_batch is the largest the memory budget allows.
!   DIRECT     for each auxiliary function P: G_P(a,c) = b_vv(a,c;P),
!                L(ij; ab) += sum_P G_P tau_ij G_P^T,     tau_ij(c,d) = tau(i,j,c,d)
!              restructured for the GPU as three steps per batch of np auxiliary
!              functions instead of o^2 np small products:
!                1. taut(c, d ij) = tau(i,j,c,d) (once per call);
!                   Y(a, d ij; P) = sum_c G_P(a,c) taut(c, d ij): ONE strided
!                   batched GEMM over P with B shared (m = v, n = v o^2, k = v);
!                2. a permutation pack Y2(ij, a, d, P) = Y(a, d ij; P);
!                3. L(ij a; b) += sum_{d,P} Y2(ij a; d P) b_vv(b, d; P)
!                   -- ONE GEMM (m = o^2 v, n = v, k = v np), because b_vv's
!                   columns P..P+np-1 ARE the matrix (v; d P) with ld v.
!                MACs  2 naux o^2 v^3          scratch  taut + 2 o^2 v^2 np
!              (the pack moves o^2 v^2 np doubles twice per batch).
!   HALF       W(a,b,c,d) = (ac|bd) = W(b,a,d,c), so the c < d half of the sum is the
!              c > d half with (a,b) and the tau indices swapped. With w_cd = 1 for
!              c > d and 1/2 for c = d,
!                N(ij,ab)  = sum_{c>=d} w_cd W(a,b,c,d) tau(i,j,c,d)
!                N'(ij,ab) = sum_{c>=d} w_cd W(a,b,c,d) tau(i,j,d,c)
!                L(i,j,a,b) = N(i,j,a,b) + N'(i,j,b,a)              for any tau,
!              and when tau(i,j,d,c) = tau(j,i,c,d), N'(i,j,b,a) = N(j,i,b,a):
!                L(i,j,a,b) = N(i,j,a,b) + N(j,i,b,a)               one contraction.
!              Only the c >= d columns of W are built. Per pass of d = d0..d0+nd-1:
!                1. C((a,c'),(b,d')) = sum_P b_vv((a,c),P) b_vv((b,d),P), c = d0..v:
!                   ONE GEMM (m = v (v-d0+1), n = v nd, k = naux), both operands
!                   row ranges of b_vv read in place (lda = ldb = v^2). The rows
!                   d0 <= c < d are computed and dropped (6.6 % of the build at
!                   v 265, d_batch 8);
!                2. one kernel re-sorts the c >= d columns, weight folded in, to
!                   W2((a,b), col), and one gathers taus(ij, col) of tau;
!                3. N(ij; ab) += taus(ij; col) W2(ab; col)^T, ONE GEMM (m = o^2,
!                   n = v^2, k = ncol = the pass's c >= d columns, ~v nd).
!              After the last pass one kernel forms L from N (and N'). The
!              one-contraction path is taken only when the caller says tau has the
!              symmetry (`tau_symmetric`, default false); it gathers the symmetrised
!              (tau(i,j,c,d) + tau(j,i,d,c))/2, so for any tau it is the ladder of
!              that symmetrised tau. The general path gathers tau(i,j,d,c) as well
!              and runs a second contraction into N'. N accumulates in `taut`, which
!              the undressed ladder does not otherwise use (general path: N in the
!              result, N' in `taut`).
!                MACs  naux v^4 / 2 + o^2 v^4 / 2 (symmetric tau; general tau o^2 v^4)
!                scratch  v^3 nd (C) + v^2 ncol (W2) + 2 o^2 ncol (the tau gathers),
!                         ncol = nd v - nd (nd-1)/2 at d_batch; 299 MB per d at v 265
!              The first pass takes d_batch values of d; each later pass, having fewer
!              c rows, takes as many d as the same C and W2 hold (`half_pass_size`),
!              so the contraction's k stays near v d_batch instead of shrinking
!              through the tail (fewer, larger GEMMs; more dropped rows in the tail).
!              d_batch comes from its own default budget, 2.5 GiB, because the GEMMs
!              need n = v d_batch in the thousands (measurements at DEFAULT_HALF_BUDGET).
!              C and W2 are v^3 d_batch each at v 1002 (16 GB for the one d), so a pass is also cut in TILES of
!              c_tile rows c: for c0 = d0, d0 + c_tile, ... the tile c = c0..c1 repeats steps 1-3 on its rows with
!              the d <= c1 of the pass (the other d have no column in it), into the same N. The columns (c,d) of
!              different tiles are disjoint, so the tiles only regroup the sum over (c,d): round-off, as for a change
!              of d_batch. C and W2 are then v^2 c_tile d_batch (`half_plan`). Untiled (c_tile = v, the plan wherever one
!              d fits the half budget or, with the free memory known, the device) the code is the single tile
!              c0 = d0. A tile drops fewer rows than the untiled pass (only the c < d inside it), so the GEMM tally
!              falls with the tile and is exactly the column count at c_tile 1.
!              The tile size trades the contraction's k (<= c_tile d_batch; each tile rereads all of N) against memory,
!              and is unmeasured on a GPU. With the free device memory known (default budget) it is the largest whose
!              working set is at most DIRECT_FREE_FRACTION of it, never below what the half budget holds; with an
!              explicit budget, or the memory unknown, it is what the budget holds. AUTO with an explicit budget still
!              takes the half form only when one whole d fits the budget (unchanged); a forced half form with a budget
!              below one d tiles to fit it. No tile is above what a default-integer index holds per d.
!   OWNED FORM (the slab form of trc_rccsd_update; `rccsd_ladder_owned`, `_panel`, `_prepare`, `_correct`). The rank owns the
!              OUTPUT columns b of a slab (the last virtual index, trc_rccsd_layout) and meets the whole of the sum over (c,d),
!              one visiting panel tau(:,:,:,c0:c1) of the last index at a time, instead of a range of d. DERIVATION. The half form
!              above has, for a tau with tau(j,i,d,c) = tau(i,j,c,d) (taus = tau on that path),
!                N(i,j,a,b) = sum_{c >= d} w_cd W(a,b,c,d) tau(i,j,c,d),   w_cd = 1 (c > d), 1/2 (c = d),
!                L(i,j,a,b) = N(i,j,a,b) + N(j,i,b,a),                    W(a,b,c,d) = sum_P bt(a,c;P) bt(b,d;P)
!              and the slab form ends in (S + S^T)(i,j,a,b) = S(i,j,a,b) + S(j,i,b,a). So S += N, at weight 1 and the diagonal
!              weight w_cc = 1/2 INSIDE N, makes S + S^T = L: no triangle and no packed half. The rank forms N for its own b and
!              every a: S(i,j,a,bl) += sum_{c >= d} w_cd [sum_P bt(a,c;P) bt(b,d;P)] tau(j,i,d,c), tau(i,j,c,d)
!              read as tau(j,i,d,c) so that c is the LAST index (the visiting panel's column). The dressed rows of the own b,
!              bown(bl + ncol (d-1), P) = bt(b,d;P) for all d (`prepare`, once per iteration, from the slab's raw rows `vv_rows`
!              and t1), are the B operand; the rows c of bt come tile by tile from `fill_rows` + `dress_rows` as in the d-range
!              form (any `ls%vv_source`). Per tile of c_tile rows (c0t .. c1) and per pass d0 .. d0+nd-1 (d from 1 to c1, nd from
!              `half_pass_size`, c_eff = max(c0t, d0)): ONE GEMM C((a,c'),(bl,d')) = sum_P ctile(a,c';P) bown(bl,d;P) (m = v nct,
!              n = ncol nd, k = naux), a re-sort of the c >= d columns with their weight into W2((a,bl),col), a gather of
!              taus(ij;col) = panel(j,i,d,c), and ONE GEMM s(ij; a,bl) += taus(ij;col) W2(a,bl;col)^T (m = o^2, n = v ncol,
!              k = col) straight into S. The t1 t1 correction of the dressed build is X(ij;a,b) = sum_k G(ij,k;b) t1(k,a),
!              G = Y t1, and L + D = [passes] - (X + X^T)/2 (`kernel_sub_xsym`), so S -= X/2 on the own columns
!              (`rccsd_ladder_owned_correct`, batched GEMM into S with alpha = -1/2, from the whole Y every rank holds after
!              the front's allreduce). WORK: the build and contraction GEMMs of all ranks together are the d-range form's (the
!              pairs (c,d), c >= d, each against all a and all b; tallies equal at c_tile 1, d_batch 1, tile and pass sizes only
!              regroup), 2 (naux + o^2) v^2 per column (c,d), v (v + 1) / 2 columns, plus for a tile the rows c < d it computes
!              and drops. Each rank does ncol/v of it: the ranks differ only by the width of their slabs (blocks of the 2N-block
!              layout: at v 1590 on 16 ranks ncol is 99 or 100, 1 %); no zig-zag over c is needed, because every rank meets every
!              (c,d). G and X of the correction are shared by columns too. MEMORY: bown is
!              v ncol naux (one more copy of the raw rows: 4.2 GB at o 42, v 1590, naux 3328 on 16 ranks); the tile buffers are
!              those of the d-range plan (cbuf holds v nct ncol nd <= v^2 c_tile d_batch, W2 and taus the columns of a pass), so
!              `half_plan` bounds them. No array of o^2 v^2 elements is written: `taut`, `lad%h` and the packed stage are not
!              touched by the owned form. THE PANEL SOURCE: `rccsd_ladder_owned_panel` takes tau(:,:,:,c0:c1) as its only
!              tau argument; `rccsd_ladder_owned` is the loop of tiles over the whole tau, the one place the source is chosen.
!   DRESSED BUILD (`rccsd_ladder_build` with the half form). With the dressed factor
!                bt(a,c;P) = b_vv(a,c;P) - sum_k t1(k,a) b_ov(k,c;P)
!              sum_P bt(a,c;P) bt(b,d;P) = Wvvvv(a,b,c,d) + sum_kl t1(k,a) t1(l,b) ovov(k,c,l,d)
!              (the fitted (kc|bd) = ovvv(k,c,b,d) and (kc|ld) = ovov(k,c,l,d) of the
!              same factors), and this Wt keeps Wt(a,b,c,d) = Wt(b,a,d,c), the one
!              symmetry the half form uses (bt itself is not symmetric in (a,c)). So
!                L + D = [the half form on bt] - sum_kl t1(k,a) t1(l,b) Y(k,l,i,j),
!                Y(k,l,i,j) = sum_cd ovov(k,c,l,d) tau(i,j,c,d)
!              and the dressing's 2 o^3 v^3 MACs are not spent. bt is never formed whole: the passes take their two
!              operands in BLOCKS and TILES of rows, each a copy of the rows of b_vv (rows (a,c) of one c, a fastest)
!              dressed on arrival (`fill_rows`): `btd` holds the rows d of a block of `d_block` virtuals of the rank's
!              d range, `ctile` the rows c of a tile of `c_tile` rows, from the block's first d to v (where one tile holds the
!              block's rows d, `btd` is neither allocated nor filled and the GEMM reads `ctile` for both operands:
!              the untiled plan holds and dresses what the whole bt did), and a pass
!              of the block meets each tile (the tile's rows c >= d0 of the pass, `c0_eff = max(c0, d0)`; the columns
!              of different tiles are disjoint, so the tiles regroup the sum: round-off). Dressing a tile of part of the
!              rows is one strided batched GEMM over P (m = v, n = rows, k = o: b_ov of that P is no v numbers from the
!              next); all v rows are the one GEMM (m = v, n = v naux, k = o) over b_ov((k,c),P) as the matrix (k; (c,P)).
!              Where the rows come from is `ls%vv_source`: RCCSD_VV_RESIDENT gathers them on the device from the mapped
!              `ints%b_vv`; RCCSD_VV_HOST copies them on the host from the host (vv|P) (the node's shared window, or
!              `ints%b_vv`) and sends them with `update device` in column blocks of about 1 GB (the same numbers, bit for
!              bit). Untiled and in one block
!              (the default plan) the passes are the old whole-bt passes and, for a d range from 1, the numbers the old ones, bit
!              for bit on a host build; a share (d_lo > 1) dresses a part of the rows by the batched GEMM, which rounds a
!              last bit differently. Y is ONE GEMM (o^2, o^2, v^2) against ovov packed once by `init` as
!              ((k,l);(c,d)), then G(ij,k; b) = Y t1 (o^3, v, o) and X(ij; a,b) =
!              G_b t1 (o^2, v, o, batched over b), subtracted by one kernel (the
!              symmetric path subtracts the X of the symmetrised tau, matching its passes).
!                MACs  o v naux per dressed row + o^4 v^2 + o^4 v + o^3 v^2 on top of the passes. Untiled and in one block the
!                      dressed rows are the v - d_lo + 1 of the tile (v from d_lo = 1: the old o v^2 naux); tiled, each block
!                      dresses its own rows d and the rows c of all its tiles, v - b0 + 1 of them
!                scratch  ctile v c_tile naux and, tiled only, btd v d_block naux (each at most 2^31 - 1 elements),
!                         ovov pack o^2 v^2,
!                         Y o^4, G o^3 v. The old v^2 naux array bt (or its in-place form, `bt_in_place`, retired) is gone.
!              `rccsd_ladder_pp` (L) and `rccsd_ladder_dressing` (D) keep their own
!              routes; the other forms build L + D as pp then dressing.
!   The choice is mqc's between direct and the rest: on counted MACs, (naux + o^2) v^4
!   against 2 naux o^2 v^3 (`rccsd_ladder_prefers_direct`, unchanged), so direct wins
!   when v > 2 naux o^2 / (naux + o^2), about 2 o^2 for naux >> o^2. Otherwise AUTO
!   takes the half form when it fits, else the assembled one (`rccsd_ladder_auto_form`). It fits when one d of it
!   (16 v^3 + 16 o^2 v bytes) is within the half form's budget; with the default budget (not the caller's), also when
!   the half form's whole working set (`work_bytes`, d_batch 1 unless the caller asks for more; 14.3 GB at
!   o 24, v 660, naux 1452) is at most DIRECT_FREE_FRACTION of the free device
!   memory, d_batch then being 1. The default budget only sizes d_batch (the GEMMs need n = v d_batch in the
!   thousands, above) and is no reason to refuse the half form on a large device. Measured on one A100 80 GB, water
!   cluster o = 24 active, v = 660, naux = 1452, 14 CCSD iterations, the same energies to all digits: with the
!   2.5 GiB budget one d (4.6 GB) did not fit, AUTO took the assembled form and the ladder took
!   716.6 s (10.77 PFLOP, 15.03 TFLOP/s), its dressing 51.1 s (784 TFLOP), 816.7 s in all, 57.97 s per iteration.
!   On four A100 (several ranks force the half form) rank 0 ran the half form in 46.1 s (801 TFLOP, 17.37 TFLOP/s)
!   for 14.8% of the ladder, so about 5.4 PFLOP in all, half the assembled count, and its dressing 0.50 s
!   (4.65 TFLOP): 6.55 s per iteration, with 4.6 GB per d on each device.
!   The direct threshold was not re-measured against the half form, and `rccsd_ladder_prefers_direct` still compares
!   direct with the assembled MAC count while the half form (half the MACs) is the alternative: a follow-up.
!   AUTO also leaves the direct form when the direct form's work
!   arrays (2 o^2 v^2 per auxiliary function of a pass, one at least) are more than half
!   the free device memory: 14.3 GB against 5.0 at (H2O)6 aug-cc-pVQZ (o = 24, v = 1002). It then chooses again
!   between the other two (`no_direct`): the half form if its whole working set is within the same half of the
!   free memory, else the assembled one.
!   `options%form` forces any of the three.
!
!   The dressing (`rccsd_ladder_dressing`, and the build of the assembled and direct forms) is O(o^3 v^3):
!     Z1(k,a; ij) = sum_cd ovvv(k,d,a,c) tau(i,j,c,d)     D1(ij,a,b) = - sum_k Z1(k,a; ij) t1(k,b)
!     Z2(k,b; ij) = sum_cd ovvv(k,c,b,d) tau(i,j,c,d)     D2(ij,a,b) = - sum_k Z2(k,b; ij) t1(k,a)
!   Per virtual a (b) the pack pk(k; cd) = ovvv(k,d,a,c) (ovvv(k,c,b,d)) is
!   o v^2, then Z = pk . taut (m = o, n = o^2, k = v^2) and cmat(ij; b) =
!   Z^T t1 (m = o^2, n = v, k = o); `virtual_batch` virtuals go in one strided
!   batched GEMM each (B shared), and a scatter kernel subtracts cmat. No (ia|bc)
!   block exists (trc_rccsd_ints): the packs of a batch are ONE GEMM of the factors,
!   pk(k,x,y,w) = sum_P b_ov((k,x),P) b_vv((y,w),P) = (kx|wy) (m = o v, n = v nvb,
!   k = naux; the rows (y,w) of b_vv for the batch's w are contiguous because w is
!   its slow index). Half 2 reads it as (kc|bd) at (k,c,d,b), half 1 as (kd|ac) at
!   (k,d,c,a): the pair comes in the order (d,c), so half 1 contracts it with tau
!   packed as taut(x,y,ij) = tau(i,j,y,x), exact for any tau. A pack for all
!   virtuals at once would be an o v^3 array, which is why it is chunked.
!                MACs  2 o^3 v^3 + 2 o^3 v^2 + 2 o v^3 naux   (both halves)
!                scratch  taut + (o v^2 + o^3 + o^2 v) virtual_batch
!   Flops are twice the MACs: `rccsd_ladder_flops` for the undressed form that ran (its counter, `rccsd_ladder_macs`,
!   matches the GEMMs the assembled and direct forms call for any batch plan; `ls%flops_pp` tallies the calls to show
!   it) and `rccsd_ladder_dressing_flops` for the dressing, whose MACs `rccsd_ladder_macs` does not include. The half
!   form's tally exceeds its `rccsd_ladder_flops` by the rows its passes compute and drop, which depend on the batch
!   plan (the step table reports the tally); its dressed build tallies bt and the Y correction as the dressing.
!
! NUMBERS for no = 25, nv = 130, naux = 630 (default budget 512 MiB):
!     assembled   717 GFLOP (build 360 + contraction 357),  wbatch 3970 columns = 537 MB
!     direct     3460 GFLOP (4.8 x the assembled; the selector picks assembled),  np = 3: 2 * 254 MB
!     dressing    138 GFLOP (19 % of the assembled), virtual_batch 129 = 537 MB
!     taut        84.5 MB, the result 84.5 MB.
! MEASURED on GH200 (H100), water pentamer cc-pVTZ / cc-pVTZ-RIFIT, no = 20, nv = 265,
! naux = 705, one undressed ladder per CCSD iteration (synchronised timers, GPU otherwise idle):
!     assembled   0.336 s (10.9 TFLOP, 32 TFLOP/s)
!     half        0.150 s at d_batch 16, symmetric tau: build 0.080 s (46 TFLOP/s), re-sort and
!                 gather 0.014 s, contraction 0.056 s (35 TFLOP/s); 0.161 s at d_batch 8, 0.240 s at 1
!     (fixed passes of d_batch d; the adaptive passes of `half_pass_size` took 0.152 s at d_batch 8,
!     contraction 0.056 s, and 0.153 s at 14, contraction 0.054 s = 36 TFLOP/s against 35 fixed)
!     the ladder stage of the 14-iteration CCSD, ladder + dressing:
!     5.30 s assembled; 2.71 s half (pp + dressing, 0.043 s per iteration of it); 2.12 to 2.13 s
!     half dressed build (bt 0.6 ms and the Y correction 0.9 ms per iteration); energies unchanged
!     to the printed 1e-12.
!
! DETERMINISM. The batches are visited in ascending order and each GEMM
! accumulates into the result with beta = 1, the scatter kernels write each
! element once: on the device the order of every sum is fixed. On the host a
! threaded BLAS regroups the sums inside a GEMM, which changes round-off only
! (assembled against direct: 1.7e-17 on one thread, 2.1e-17 on four). Changing a
! batch size regroups the sums over cd (assembled), over (d,P) (direct) or over the
! c >= d columns (half) inside the GEMM: round-off only. The half form sums the two
! halves (c > d and c < d) in a different order from the other forms, also round-off
! only (3e-17 against the assembled one in the test), and its symmetric path gives a
! result with R(i,j,a,b) = R(j,i,b,a) exactly in the ladder part.
!
! RESIDENCY. Every array of the types here exists on the host AND on the device
! (`enter data` in `init`, `exit data` in `release`, on the same `x%name`
! expression). The device copy is the one the kernels write; `pull` brings the
! result back, `push` sends the host copy up. Each component is mapped on its own
! and the parent type is never mapped, so a kernel gets an array only as an
! explicit-shape dummy of a `kernel_*` routine and never names `x%name` in a
! `do concurrent` body (an illegal address under mem:separate that the host build
! hides). The host copies of the scratch are never read.
!
! STALE SCRATCH. The scratch holds no integral-derived data, but its sizes and
! batch plan are those of one `ints%build`: it records `ints%stamp` and every
! routine refuses (message in `ls%status`, nothing written) after the integrals
! were rebuilt. Re-`init` it.
!
! ANY TENSOR. `rccsd_ladder_tensor` runs the same routines on a caller's t(i,j,c,d) in place of tau:
!     R(i,j,a,b) = sum_cd (ac|bd) t(i,j,c,d)         without `amps`
!     R(i,j,a,b) = sum_cd Wvvvv(a,b,c,d) t(i,j,c,d)  with `amps`, whose t1 makes the dressing
! The CCSD Lambda equations need the first on l2 (undressed b_vv); by (ac|bd) = (ca|db) it is also
! sum_ab l2(i,j,a,b) (ac|bd) read at (i,j,c,d). Without `tau_symmetric` every form, dressed or not, is exact for
! ANY t. With it, the half form's one-contraction path and the dressed correction that goes with it contract
! (t(i,j,c,d) + t(j,i,d,c))/2: right for a t with t(j,i,d,c) = t(i,j,c,d), which l2 has. The assembled and direct
! forms have no such path, and this routine refuses the flag there (unlike `rccsd_ladder_pp`, which ignores it):
! AUTO picks the form by size and budget, so ignoring it would make the result of a t without the symmetry depend
! on the system and the memory. A caller of a symmetric t passes tau_symmetric = (ls%form == RCCSD_LADDER_HALF).
!
! TRANSPOSED DRESSING. `rccsd_ladder_transposed` runs the three forms on the factor
!     bT(a,c;P) = b_vv(a,c;P) - sum_k b_ov(k,a;P) t1(k,c),
! which is bt(c,a;P) of the dressed build: sum_P bT(a,c;P) bT(b,d;P) is the dressed build's Wt read as (cd|ab), what
! contracts a tensor's LOWER pair. It is not Wvvvv of anything and has no t1 t1 correction; it keeps the one symmetry
! the half form needs, (a,c) <-> (b,d), so all three forms and the one-contraction path apply. The CCSD Lambda
! equations use it on l2: with l2(j,i,b,a) = l2(i,j,a,b), t2 likewise and tau = t2 + t1 t1,
!     1/2 sum_cd (ac|bd) l2(ij;cd) + 1/2 sum_kl (ka|lb) [l2 tau](ij;kl) - sum_kc (kb|ac) sum_d l2(ij;cd) t1(k,d)
!   = 1/2 R(i,j,a,b) + 1/2 sum_kl (ka|lb) [l2 t2](ij;kl),      [l2 x](ij;kl) = sum_cd l2(ij;cd) x(kl;cd),
! after the symmetrisation (i,j,a,b) + (j,i,b,a), which the equations apply to it. The last term on the left,
! 2 o^3 v^3 + 2 o v^3 naux flops with an o v^2 slab per c, is then never formed.
! One V100, adenine cc-pVDZ (no 25, nv 130, naux 630), half form, symmetric: 0.068 s, against 0.071 s for the dressed
! CCSD ladder of the same tensor.
! The factor is formed whole in `ls%bt` (`rccsd_ladder_reserve_bt`: v^2 naux doubles, which no plan holds, so a caller that
! sizes a plan for it sets `options%bt_held`: the plan then sees the free memory less `bt`). The assembled and direct forms
! contract with `bt` as they do with b_vv; the half form gathers tiles from it (`fill_rows`), or, where the plan is untiled and
! `bt_held` (`ls%ctile_free`: no `ctile` is allocated), reads its rows in place, the tile being `bt` itself.
!
! SHARES (over the ranks of a run, trc_rccsd_driver RANKS). The half form's passes run over d = ls%d_lo..ls%d_hi
! (`init` sets 1..nv; an empty range, d_hi < d_lo, runs no pass), and the ladder is linear in that range: N, N' and the
! symmetrising or transposing kernel that finishes the passes (h = N + N^T) are linear in N, so the partial arrays of the
! ranks add to the whole one, and the t1 t1 correction, which uses only tau and t1, is subtracted once, from the sum.
! `rccsd_ladder_partial` is the bt and the passes of one rank's range (the symmetrising kernel included, before any sum, so
! a one-rank run, which has no sum, keeps its bits), `rccsd_ladder_correct` the correction;
! `rccsd_ladder_build` of the half form is the two in a row on the whole range. A pass never straddles two ranges: a
! range is cut into passes by `half_pass_size` from its own first d and each pass is capped at its last. Only the half
! form can be shared (`ready` refuses another form with a range other than 1..nv). Sums regrouped by a range boundary
! differ from the one-range sums by round-off, like a change of d_batch (TOL_BATCH in the check).
! Failures are reported in `ls%status` (a routine whose arguments differ in
! (no, nv, naux), are not built, or hold arrays of other sizes sets it and
! returns without writing anything); none stops. A block of more than 2^31-1
! elements is refused by `init`, not wrapped.
#include "inc/trc_dc_index.inc"

module trc_rccsd_ladder
   use pic_types, only: dp, int32, int64
   use trc_rccsd_ints, only: trc_rccsd_ints_t, rccsd_ints_cols
   use trc_rccsd_vvtile, only: rccsd_vvtile_columns
   use trc_rccsd_vvstore, only: rccsd_vvstore_columns
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t
   use trc_rccsd_layout, only: trc_rccsd_dslab_t
   use trc_rccsd_steps, only: RCCSD_ST_LADDER, RCCSD_ST_DRESSING, rccsd_steps_gemm_flops, rccsd_steps_open, rccsd_steps_close
   use pic_timer, only: timer_type
   use pic_strings, only: to_string
   use trc_step_table, only: step_table_t
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits, device_memory_free_bytes
   use pic_logger, only: global_logger
   implicit none
   private

   logical, save :: retired_logged = .false.  ! the bt_in_place notice is printed once per run
   character(len=*), parameter :: STALE_MSG = "trc_rccsd_ladder: the integrals were rebuilt after the scratch was "// &
                                              "initialised; re-init the scratch after ints%build"

   integer, parameter, public :: RCCSD_LADDER_AUTO = 0       !! `options%form`: pick by counted operations
   integer, parameter, public :: RCCSD_LADDER_ASSEMBLED = 1  !! `options%form`: build (ac|bd) in column batches
   integer, parameter, public :: RCCSD_LADDER_DIRECT = 2     !! `options%form`: contract G_P tau G_P^T, never form (ac|bd)
   integer, parameter, public :: RCCSD_LADDER_HALF = 3       !! `options%form`: build only the c >= d columns of (ac|bd)
   ! What the half form's tau gather reads for the column (c,d): tau(i,j,c,d), tau(i,j,d,c), or the symmetrised
   ! (tau(i,j,c,d) + tau(j,i,d,c))/2 of the one-contraction path
   integer, parameter :: HALF_TAU_CD = 0, HALF_TAU_DC = 1, HALF_TAU_SYM = 2
   integer(int64), parameter :: DEFAULT_BUDGET = 536870912_int64  !! bytes per working set when `budget_bytes` is 0
   ! The half form's C + W2 when `budget_bytes` is 0: its GEMMs are v^2 x v d_batch x naux and o^2 x v^2 x ~v d_batch.
   ! On GH200 (no 20, nv 265, naux 705, 299 MB per d) one dressed build with adaptive passes took 0.161 / 0.152 /
   ! 0.153 s at d_batch 4 / 8 / 14: 2.5 GiB gives d_batch 8 there, as fast as 14 in half the memory.
   integer(int64), parameter :: DEFAULT_HALF_BUDGET = 2684354560_int64
   ! AUTO keeps the direct form only while its work arrays are at most this share of the free device memory
   real(dp), parameter :: DIRECT_FREE_FRACTION = 0.5_dp
   integer, parameter, public :: RCCSD_VV_RESIDENT = 0
   !! `ls%vv_source`: tiles of (vv|P) are gathered on the device from the mapped `ints%b_vv`
   integer, parameter, public :: RCCSD_VV_HOST = 1
   !! `ls%vv_source`: tiles are gathered on the host from the host (vv|P) and sent to the device
   integer, parameter :: TILE_C = 1, TILE_D = 2          ! which buffer of the scratch `fill_rows` fills: ctile or btd
   integer(int64), parameter :: INDEX_MAX = int(huge(0_int32), int64)  ! the largest element count a kernel or GEMM index holds
   integer, parameter :: RCCSD_OWNED_NSIZE = 8
   !! the arrays of the owned scratch `rccsd_ladder_owned_sizes` counts
   character(len=6), parameter :: RCCSD_OWNED_NAMES(RCCSD_OWNED_NSIZE) = &
                                  ["ctile ", "cbuf  ", "w2    ", "taus  ", "ovovp ", "ymat  ", "gmat  ", "panel "]
   integer(int64), parameter :: OWNED_TILE_SHARE = 4_int64
   !! the dressed tile `ctile` and the visiting panel `panel` together may take this many half budgets (10 GiB at the default):
   !! a row c costs v naux doubles of the first and o^2 v of the second, and a tile is a reread of the contraction. UNMEASURED
   !! on a GPU
   integer(int64), public :: ladder_send_elements = 125000000_int64
   !! doubles per `update device` of a host tile (about 1 GB); a module variable so that a test can lower it and cross
   !! several column blocks on a small system

   public :: trc_rccsd_ladder_t, trc_rccsd_lscratch_t, trc_rccsd_ladder_options_t
   public :: rccsd_ladder_pp, rccsd_ladder_dressing, rccsd_ladder_build, rccsd_ladder_partial, rccsd_ladder_correct
   public :: rccsd_ladder_tensor, rccsd_ladder_transposed, rccsd_ladder_reserve_bt
   public :: rccsd_ladder_y_part, rccsd_ladder_y_part_flops
   public :: rccsd_ladder_column_flops, rccsd_ladder_correction_flops
   public :: rccsd_ladder_half_plan, rccsd_ladder_half_plan_options, rccsd_ladder_half_plan_bytes
   public :: rccsd_ladder_prefers_direct, rccsd_ladder_auto_form, rccsd_ladder_macs, rccsd_ladder_flops
   public :: rccsd_ladder_dressing_macs, rccsd_ladder_dressing_flops
   public :: rccsd_ladder_owned_plan, rccsd_ladder_owned_sizes, RCCSD_OWNED_NSIZE, RCCSD_OWNED_NAMES
   public :: trc_rccsd_ownpanel_t, rccsd_ladder_owned_prepare, rccsd_ladder_owned_panel, rccsd_ladder_owned
   public :: rccsd_ladder_owned_visiting
   public :: rccsd_ladder_owned_correct, rccsd_ladder_owned_alloc, rccsd_ladder_owned_free

   type :: trc_rccsd_ladder_options_t
      !! What `init` of the scratch needs to know besides the integrals. Plain values only. A zero is "choose".
      integer :: form = RCCSD_LADDER_AUTO  !! RCCSD_LADDER_AUTO, _ASSEMBLED, _DIRECT or _HALF
      integer :: cd_batch = 0              !! compound (cd) columns per pass of the assembled form
      integer :: d_batch = 0               !! virtuals d per pass of the half form
      integer :: c_tile = 0                !! rows c per tile of a half-form pass (0: all of them when one d fits the
                                           !! budget or the device, else as many as the half budget holds)
      integer :: p_batch = 0               !! auxiliary functions per pass of the direct form
      integer :: virtual_batch = 0         !! virtuals per pass of the dressing
      integer :: d_block = 0               !! virtuals d per block of the half form's d range, whose dressed rows `btd` holds
                                           !! (0: the whole own range, as far as an index holds nv d_block naux elements)
      integer :: bt_in_place = 0           !! retired: the dressed factor is never formed in place of b_vv (the tiles `ctile`
                                           !! and `btd` replace the v^2 naux array). Still accepted; a nonzero value is
                                           !! logged once as no longer needed
      integer(int64) :: budget_bytes = 0   !! bytes per working set (the form's, the dressing's); 0 means 512 MiB, 2.5 GiB
                                           !! for the half form's C + W2
      logical :: vv_host = .false.         !! the half form gathers its tiles of (vv|P) on the host and sends them
                                           !! (`ls%vv_source` RCCSD_VV_HOST: the stream of trc_rccsd_stream); AUTO then
                                           !! takes the half form, an explicit assembled or direct form is refused
      logical :: quiet = .false.           !! no line in the log about the plan: set on every rank but the first, whose
                                           !! line would otherwise be printed once per rank (16 identical lines on 16)
      logical :: owned = .false.           !! the scratch of the slab form only (module header, THE OWNED FORM): the half form
                                           !! with no `taut`, `taus2`, `btd` and dressing arrays, `ovovp` and `gmat` over the
                                           !! rank's own columns `owned_slab`, and a plan made for those columns
                                           !! (`rccsd_ladder_owned_plan`), the same on every call and independent of the free memory
      type(trc_rccsd_dslab_t) :: owned_slab  !! the columns the owned scratch is made for
      logical :: bt_held = .false.        !! the caller will reserve the whole dressed factor `ls%bt` (`rccsd_ladder_reserve_bt`,
                                           !! the transposed ladder of the Lambda solver): the plan sees the free memory less its
                                           !! v^2 naux doubles, and a half plan that is untiled plans no `ctile`: the transposed
                                           !! ladder reads its rows from `bt` itself
      integer(int64) :: tile_cap_bytes = 0   !! the owned plan only: at most this many bytes for the dressed tile `ctile` and the
                                             !! visiting panel `panel` together (0: none, the OWNED_TILE_SHARE half budgets). The
                                             !! update sets it from the free device memory the ranks agree on (the least of
                                             !! the ranks' free bytes after their other items). An explicit `c_tile` or
                                             !! `budget_bytes` wins over it
      integer(int64) :: reserve_bytes = 0  !! bytes the caller allocates on the device after `init`: AUTO and the plan see the
                                           !! free device memory less this (`plan_free`; the Lambda's bt is `bt_held` instead)
   end type trc_rccsd_ladder_options_t

   type :: trc_rccsd_ladder_t
      !! The ladder contribution on host and device, valid after the matching routine
      type(error_t) :: status  !! set by `init`: a refusal leaves its message here and the type empty
      integer :: no = 0
      integer :: nv = 0
      real(dp), allocatable :: h(:, :, :, :)  !! h(i,j,a,b), zeroed by `init`
   contains
      procedure :: init => ladder_init
      procedure :: init_device => ladder_init_device
      procedure :: release => ladder_release
      procedure :: push => ladder_push
      procedure :: pull => ladder_pull
   end type trc_rccsd_ladder_t

   type :: trc_rccsd_ownpanel_t
      !! The visiting panel of `rccsd_ladder_owned_panel`: tau(:,:,:,c0:c0+nc-1), the columns (last index) c0 .. c0 + nc - 1
      integer :: c0 = 1  !! its first virtual
      integer :: nc = 0  !! its width
   end type trc_rccsd_ownpanel_t

   type :: tile_rows_t
      !! Which buffer of the scratch `fill_rows` fills (TILE_C: ctile, TILE_D: btd) and with which rows of (vv|P)
      integer :: which = TILE_C
      integer :: row0 = 1   !! the first virtual of the rows
      integer :: nrow = 0   !! how many
   end type tile_rows_t

   type :: half_clock_t
      !! The ladder step's timer and the GEMM flops already booked to it, while `ladder_half` pauses it for the dressing
      type(timer_type) :: tl
      integer(int64) :: booked = 0_int64
   end type half_clock_t

   type :: trc_rccsd_lscratch_t
      !! The work arrays of the routines below, sizes in the module header
      type(error_t) :: status  !! set by `init` and by every routine that refuses its arguments
      integer :: no = 0
      integer :: nv = 0
      integer :: naux = 0
      integer :: stamp = 0          !! `ints%stamp` of the integrals `init` planned for
      logical :: taut_lent = .false.  !! `taut` is not allocated here: the caller lends it around each ladder routine
      integer :: form = 0           !! the form in use: RCCSD_LADDER_ASSEMBLED, _DIRECT or _HALF (never AUTO after `init`)
      integer :: cd_batch = 0       !! columns per pass, assembled form
      integer :: d_batch = 0        !! virtuals d per pass, half form
      integer :: c_tile = 0         !! rows c per tile of a half-form pass (nv: untiled)
      integer :: d_block = 0        !! virtuals d per block of the half form's d range: the rows of `btd`
      integer :: vv_source = RCCSD_VV_RESIDENT  !! where the half form gathers the tiles of (vv|P) from (module header)
      logical :: tau_symmetric = .false.  !! the call in progress takes the one-contraction path (set by its entry points)
      integer :: p_batch = 0        !! auxiliary functions per pass, direct form
      integer :: virtual_batch = 0  !! virtuals per pass, dressing
      integer :: owned_ncol = -1    !! >= 0: the scratch of the slab form (`options%owned`), made for that many own columns
      integer :: d_lo = 1           !! the half form runs the passes over d = d_lo..d_hi: this rank's SHARE of the ladder
      integer :: d_hi = 0           !! (module header, SHARES). `init` sets the whole range 1..nv; an empty range has d_hi < d_lo
      integer(int64) :: bytes = 0   !! bytes of the work arrays, host and device each
      integer(int64) :: flops_pp = 0        !! 2 m n k summed over the GEMMs the last undressed ladder called, batches counted
      integer(int64) :: flops_dressing = 0  !! the same for the last dressing: the tallies the step table reports
      real(dp), allocatable :: taut(:)    !! o^2 v^2, taut(c,d,ij) = tau(i,j,c,d), per call; the half form's N (or N')
      real(dp), allocatable :: ovpack(:)  !! o v^2 virtual_batch, (kx|wy) per virtual w of the batch (dressing)
      real(dp), allocatable :: zmat(:)    !! o^3 virtual_batch, Z(k; ij) per virtual
      real(dp), allocatable :: cmat(:)    !! o^2 v virtual_batch, Z^T t1 per virtual
      real(dp), allocatable :: wbatch(:)  !! v^2 cd_batch, (ac|bd) per column (assembled only)
      real(dp), allocatable :: gtau(:)    !! o^2 v^2 p_batch, Y(a, d ij; P) (direct only)
      real(dp), allocatable :: gpack(:)   !! o^2 v^2 p_batch, Y2(ij, a, d, P) (direct only)
      real(dp), allocatable :: cbuf(:)    !! v^2 c_tile d_batch, C(a,c',b,d') = (ac|bd) for one tile of c (half only)
      real(dp), allocatable :: w2(:)      !! v^2 ncol, w_cd (ac|bd) on the c >= d columns of a tile (half only)
      real(dp), allocatable :: taus(:)    !! o^2 ncol, tau gathered on the same columns (half only)
      real(dp), allocatable :: taus2(:)   !! o^2 ncol, tau(i,j,d,c) on the same columns, general tau (half only)
      real(dp), allocatable :: ctile(:)   !! v c_tile naux, rows c of the t1-dressed factor bt(a,c;P), the tile's (half only)
      real(dp), allocatable :: btd(:)     !! v d_block naux, rows d of bt, the block's (half only)
      logical :: ctile_free = .false.      !! the half plan is untiled and `options%bt_held`: no `ctile`, `fac` is the tile
      integer(int64) :: host_tile_bytes = 0   !! bytes of (vv|P) tiles `fill_rows` copied from the host in the last undressed ladder
      real(dp), allocatable :: bt(:)      !! v^2 naux, the dressed factor of `rccsd_ladder_transposed` alone
      real(dp), allocatable :: bown(:)    !! v ncol naux, bt(b,d;P) of the own columns b as bown(bl + ncol (d-1), P) (owned form)
      real(dp), allocatable :: panel(:)   !! o^2 v c_tile, the visiting panel tau(:,:,:,c0:c1) formed from t2 and t1 (owned form)
      type(trc_rccsd_dslab_t) :: own      !! the columns `bown` was prepared for (`rccsd_ladder_owned_prepare`)
      real(dp), allocatable :: ovovp(:)   !! o^2 v^2, ovov(k,c,l,d) as ((k,l);(c,d)), packed by `init` (half only)
      real(dp), allocatable :: ymat(:)    !! o^4, Y(ij; k,l) = sum_cd tau(i,j,c,d) ovov(k,c,l,d) (half only)
      real(dp), allocatable :: gmat(:)    !! o^3 v, G(ij,k; b) = sum_l Y(ij; k,l) t1(l,b) (half only)
      logical :: y_given = .false.
      !! `ymat` already holds the whole Y of these amplitudes (from the ranks' partial sums, `rccsd_ladder_y_part`):
      !! `rccsd_ladder_correct` then skips its Y GEMM, and clears this
   contains
      procedure :: init => lscratch_init
      procedure :: release => lscratch_release
   end type trc_rccsd_lscratch_t

contains

   ! ---------------------------------------------------------------------
   ! the types
   ! ---------------------------------------------------------------------
   subroutine ladder_init(this, no, nv, ncols)
      !! A zeroed result on host and device. A block above 2^31-1 elements is refused in `status`. With `ncols` the result
      !! is the o o v ncols slab of the slab form (the transpose target, the DIIS step and the rows of the rings), not o^2 v^2.
      class(trc_rccsd_ladder_t), intent(inout) :: this
      integer, intent(in) :: no, nv
      integer, intent(in), optional :: ncols

      call ladder_make(this, no, nv, .true., ncols)
   end subroutine ladder_init

   subroutine ladder_init_device(this, no, nv)
      !! As `init`, but only the device copy is zeroed: the host copy holds nothing until `pull`
      !! (`trc_rccsd_amps_t%init_device` says why)
      class(trc_rccsd_ladder_t), intent(inout) :: this
      integer, intent(in) :: no, nv

      call ladder_make(this, no, nv, .false.)
   end subroutine ladder_init_device

   subroutine ladder_make(this, no, nv, host_zero, ncols)
      !! `init` and `init_device`; `ncols` makes the result the o o v ncols slab
      class(trc_rccsd_ladder_t), intent(inout) :: this
      integer, intent(in) :: no, nv
      logical, intent(in) :: host_zero
      integer, intent(in), optional :: ncols

      integer :: nc

      call this%release()
      call this%status%clear()
      if (no < 0 .or. nv < 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: negative orbital count")
         return
      end if
      nc = nv
      if (present(ncols)) nc = ncols
      if (elements(no, no, nv, nc) > int(huge(0_int32), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: a block has more than 2^31-1 elements")
         return
      end if
      if (.not. device_memory_fits(this%status, "trc_rccsd_ladder: the ladder result (o "//to_string(no)//", v "// &
                                   to_string(nv)//")", 8_int64*elements(no, no, nv, nc))) return
      this%no = no
      this%nv = nv
      allocate (this%h(no, no, nv, nc))
      if (host_zero) then
         this%h = 0.0_dp
         !$acc enter data copyin(this%h)
      else
         !$acc enter data create(this%h)
         call kernel_zero(no*no*nv*nc, this%h)
      end if
   end subroutine ladder_make

   subroutine ladder_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_ladder_t), intent(inout) :: this

      if (allocated(this%h)) then
         !$acc exit data delete(this%h)
         deallocate (this%h)
      end if
      this%no = 0
      this%nv = 0
   end subroutine ladder_release

   subroutine ladder_push(this)
      !! Host copy to device
      class(trc_rccsd_ladder_t), intent(inout) :: this

      if (.not. allocated(this%h)) return
      !$acc update device(this%h)
   end subroutine ladder_push

   subroutine ladder_pull(this)
      !! Device copy to host
      class(trc_rccsd_ladder_t), intent(inout) :: this

      if (.not. allocated(this%h)) return
      !$acc update self(this%h)
   end subroutine ladder_pull

   pure function plan_batch(requested, budget, item_elements, upper) result(n)
      !! Items per pass: `requested` if positive, else as many as `budget` bytes hold; never above `upper`
      !! or above what a default-integer index addresses; 0 when not even one item fits
      integer, intent(in) :: requested, upper
      integer(int64), intent(in) :: budget, item_elements
      integer :: n

      integer(int64) :: cap

      cap = int(huge(0_int32), int64)/max(item_elements, 1_int64)
      if (requested > 0) then
         cap = min(cap, int(requested, int64))
      else
         cap = min(cap, max(1_int64, budget/(8_int64*max(item_elements, 1_int64))))
      end if
      cap = min(cap, int(upper, int64))
      n = int(cap)
      if (cap < 1) n = 0
   end function plan_batch

   subroutine lscratch_init(this, ints, options, taut_lent)
      !! Plans the batches and allocates the work arrays for these integrals. Refusals go to `status`.
      class(trc_rccsd_lscratch_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_ladder_options_t), intent(in), optional :: options
      logical, intent(in), optional :: taut_lent
      !! true: `taut` (o^2 v^2) is neither allocated nor counted. The caller lends a mapped o^2 v^2 buffer of its
      !! own as `taut` around each ladder routine: it is per-call scratch, written before it is read in every form

      type(trc_rccsd_ladder_options_t) :: opts
      integer :: no, nv, naux
      integer(int64) :: budget, no2, nv2, direct_bytes, free_plan

      call this%release()
      call this%status%clear()
      if (.not. ints%has_vv() .or. .not. allocated(ints%b_ov) .or. .not. allocated(ints%ovov)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the integral blocks are not built")
         return
      end if
      opts = trc_rccsd_ladder_options_t()
      if (present(options)) opts = options
      if (opts%form < RCCSD_LADDER_AUTO .or. opts%form > RCCSD_LADDER_HALF .or. opts%cd_batch < 0 .or. &
          opts%p_batch < 0 .or. opts%d_batch < 0 .or. opts%c_tile < 0 .or. opts%d_block < 0 .or. opts%virtual_batch < 0 .or. &
          opts%budget_bytes < 0 .or. opts%reserve_bytes < 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: an unknown form or a negative batch size or budget")
         return
      end if
      if (opts%vv_host) then
         ! only the half form takes its rows of (vv|P) a tile at a time: the other two read the whole array on the device
         if (opts%form == RCCSD_LADDER_AUTO) opts%form = RCCSD_LADDER_HALF
         if (opts%form /= RCCSD_LADDER_HALF) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the assembled and direct forms need (vv|P) whole on the "// &
                                 "device and cannot stream it from the host; use the half form (--cc-ladder auto) or "// &
                                 "switch the stream off")
            return
         end if
      end if
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      no2 = int(no, int64)*no
      nv2 = int(nv, int64)*nv
      if (no < 1 .or. nv < 1) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: no active occupied or no virtual orbitals")
         return
      end if
      ! the kernels of the whole forms index o^2 v^2 arrays (tau, the result, the packs) with default integers; the owned form
      ! (the slab route) holds o^2 v ncol slabs and o^2 v c_tile panels, refused where they are made (`update_init`, the plan)
      if (.not. opts%owned .and. no2*nv2 > int(huge(0_int32), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: an o^2 v^2 array has more than 2^31-1 elements "// &
                              "(default-integer kernel index)")
         return
      end if
      budget = merge(opts%budget_bytes, DEFAULT_BUDGET, opts%budget_bytes > 0)
      if (opts%form == RCCSD_LADDER_HALF .and. int(nv, int64)*naux > INDEX_MAX) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the half form needs a row of (vv|P) (v naux = "// &
                              to_string(int(nv, int64)*naux)//" numbers) below 2^31-1 for the default-integer kernel index")
         return
      end if
      this%no = no
      this%nv = nv
      this%naux = naux
      this%form = opts%form
      if (present(taut_lent)) this%taut_lent = taut_lent
      free_plan = plan_free(opts, device_memory_free_bytes(), nv, naux)
      if (this%form == RCCSD_LADDER_AUTO) then
         this%form = rccsd_ladder_auto_form(no, nv, naux, opts%budget_bytes, free_plan, opts)
      end if
      if (opts%owned) then
         call owned_init(this, ints, opts)
         return
      end if
      this%virtual_batch = plan_batch(opts%virtual_batch, budget, int(no, int64)*nv2 + no2*no + no2*nv, nv)
      if (this%form == RCCSD_LADDER_ASSEMBLED) then
         this%cd_batch = plan_batch(opts%cd_batch, budget, nv2, int(nv2))
      else if (this%form == RCCSD_LADDER_HALF) then
         call half_plan(no, nv, naux, opts, free_plan, this%c_tile, this%d_batch, this%d_block)
         this%d_batch = forced_d_batch(this%d_batch)
         this%ctile_free = opts%bt_held .and. this%c_tile >= nv
      else
         this%p_batch = plan_batch(opts%p_batch, budget, 2_int64*no2*nv2, naux)
      end if
      ! AUTO's direct choice is by operation count alone, and one pass of it holds 2 o^2 v^2 doubles per auxiliary
      ! function on top of taut: where that is more than DIRECT_FREE_FRACTION of the free device memory AUTO chooses
      ! again without the direct form (the half form when it fits, half the multiply-adds of the assembled one, else
      ! the assembled form with its v^2 cd_batch batch), rather than refusing a run that fits. The fraction leaves
      ! room for what is mapped after the ladder (the DIIS history's device slots); a forced form is left as asked.
      if (opts%form == RCCSD_LADDER_AUTO .and. this%form == RCCSD_LADDER_DIRECT .and. this%p_batch >= 1) then
         if (device_memory_free_bytes() > 0 .and. &
             real(work_bytes(this), dp) > DIRECT_FREE_FRACTION*real(free_plan, dp)) then
            direct_bytes = work_bytes(this)
            this%form = rccsd_ladder_auto_form(no, nv, naux, opts%budget_bytes, free_plan, opts, &
                                               no_direct=.true.)
            call global_logger%info("  rccsd: the direct ladder's work arrays ("// &
                                    to_string(real(direct_bytes, dp)/1.0e9_dp, "f0.1")//" GB) are more than "// &
                                    to_string(nint(100*DIRECT_FREE_FRACTION))//"% of the free device memory ("// &
                                    to_string(real(free_plan, dp)/1.0e9_dp, "f0.1")//" GB): the "// &
                                    trim(merge("half     ", "assembled", this%form == RCCSD_LADDER_HALF))// &
                                    " form instead")
            this%p_batch = 0
            if (this%form == RCCSD_LADDER_HALF) then
               call half_plan(no, nv, naux, opts, free_plan, this%c_tile, this%d_batch, this%d_block)
               this%d_batch = forced_d_batch(this%d_batch)
               this%ctile_free = opts%bt_held .and. this%c_tile >= nv
            else
               this%cd_batch = plan_batch(opts%cd_batch, budget, nv2, int(nv2))
            end if
         end if
      end if
      if (this%virtual_batch < 1 .or. (this%form == RCCSD_LADDER_ASSEMBLED .and. this%cd_batch < 1) .or. &
          (this%form == RCCSD_LADDER_DIRECT .and. this%p_batch < 1) .or. &
          (this%form == RCCSD_LADDER_HALF .and. (this%d_batch < 1 .or. this%c_tile < 1 .or. this%d_block < 1))) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: not even one batch item fits in a default integer index")
         call this%release()
         return
      end if
      this%stamp = ints%stamp
      this%d_lo = 1
      this%d_hi = nv
      this%vv_source = merge(RCCSD_VV_HOST, RCCSD_VV_RESIDENT, opts%vv_host)
      if (opts%bt_in_place /= 0 .and. this%form == RCCSD_LADDER_HALF .and. .not. opts%quiet) then
         if (.not. retired_logged) then
            retired_logged = .true.
            call global_logger%info("  rccsd: bt_in_place is no longer needed: the half form dresses tiles of (vv|P) "// &
                                    "(ctile, btd) and never forms the whole dressed factor")
         end if
      end if
      if (.not. device_memory_fits(this%status, "trc_rccsd_ladder: the ladder's work arrays (o "//to_string(no)//", v "// &
                            to_string(nv)//", naux "//to_string(naux)//")", work_bytes(this))) then
         call this%release()
         return
      end if
      call allocate_work(this)
      ! The dressed build's correction reads ovov as ((k,l);(c,d)): it depends on the integrals only, so once here.
      if (this%form == RCCSD_LADDER_HALF) call kernel_pack_ovov(no, nv, ints%ovov, this%ovovp)
   end subroutine lscratch_init

   subroutine owned_init(this, ints, opts)
      !! The owned scratch (module header, THE OWNED FORM; `options%owned`): the half form's arrays that the slab form reads,
      !! sized for the rank's own columns, and none of the others (no taut, taus2, btd, dressing arrays). `this%no`, `nv`,
      !! `naux` and `form` are set by the caller. A refusal goes to `status` and leaves the type empty.
      class(trc_rccsd_lscratch_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_ladder_options_t), intent(in) :: opts

      integer :: ct, db, k, f1, c1, f2, nvc
      integer(int64) :: n(RCCSD_OWNED_NSIZE)
      character(len=160) :: advice
      type(trc_rccsd_dslab_t) :: sl

      sl = opts%owned_slab
      if (this%form /= RCCSD_LADDER_HALF .or. sl%ncol < 0 .or. sl%ncol > this%nv .or. sl%ncol /= sl%count1 + sl%count2) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the owned scratch needs the half form and a slab of "// &
                              "the virtuals")
         call this%release()
         return
      end if
      call rccsd_ladder_owned_sizes(this%no, this%nv, this%naux, sl%ncol, opts, ct, db, n)
      do k = 1, RCCSD_OWNED_NSIZE
         if (n(k) > INDEX_MAX) then
            advice = "use more ranks"
            if (k == 8) advice = "one column of the visiting panel is o^2 v elements and does not depend on the rank count: "// &
                                 "this system is beyond the owned ladder"
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the owned scratch array "//trim(RCCSD_OWNED_NAMES(k))// &
                                 " would have "//to_string(n(k))//" elements, above 2^31-1 (default-integer kernel index): "// &
                                 trim(advice))
            call this%release()
            return
         end if
      end do
      this%c_tile = ct
      this%d_batch = db
      this%d_block = ct
      this%owned_ncol = sl%ncol
      this%stamp = ints%stamp
      this%d_lo = 1
      this%d_hi = this%nv
      this%vv_source = merge(RCCSD_VV_HOST, RCCSD_VV_RESIDENT, opts%vv_host)
      this%bytes = 8_int64*sum(n)
      if (.not. opts%quiet) then
         call global_logger%info("  rccsd: the owned ladder plan: c_tile "//to_string(ct)//", d_batch "//to_string(db)// &
                                 ", "//to_string(sl%ncol)//" own columns, "//to_string(real(this%bytes, dp)/1.0e9_dp, "f0.2")// &
                                 " GB of scratch")
      end if
      if (.not. device_memory_fits(this%status, "trc_rccsd_ladder: the owned ladder's work arrays (o "//to_string(this%no)// &
                                   ", v "//to_string(this%nv)//", naux "//to_string(this%naux)//", "//to_string(sl%ncol)// &
                                   " columns)", this%bytes)) then
         call this%release()
         return
      end if
      allocate (this%ctile(n(1)), this%cbuf(n(2)), this%w2(n(3)), this%taus(n(4)), this%ovovp(n(5)), this%ymat(n(6)), &
                this%gmat(n(7)), this%panel(n(8)))
      !$acc enter data create(this%ctile, this%cbuf, this%w2, this%taus, this%ovovp, this%ymat, this%gmat, this%panel)
      call rccsd_ints_cols(ints, sl, f1, c1, f2, nvc)
      call kernel_pack_ovov_own(this%no, this%nv, sl%ncol, f1, c1, f2, nvc, ints%ovov, this%ovovp)
   end subroutine owned_init

   function forced_d_batch(planned) result(n)
      !! `planned` capped by TERCO_RCCSD_LADDER_D_CHUNK when that is a positive integer (TESTING: forces several
      !! passes of the half form on a small molecule)
      integer, intent(in) :: planned
      integer :: n

      character(len=16) :: text
      integer :: stat, cap

      n = planned
      call get_environment_variable("TERCO_RCCSD_LADDER_D_CHUNK", text, status=stat)
      if (stat /= 0) return
      read (text, *, iostat=stat) cap
      if (stat == 0 .and. cap >= 1) n = min(planned, cap)
   end function forced_d_batch

   pure function rccsd_ladder_auto_form(no, nv, naux, budget_bytes, free_bytes, requested, no_direct) &
      result(form)
      !! The form AUTO takes: direct where the counts say so, else the half form when it fits, else the assembled one.
      !! `budget_bytes` is the caller's (0: none, the defaults), `free_bytes` the free device memory (0 or less:
      !! unknown, as on the host build, and only the budget decides). `requested` holds the caller's batches (d_batch,
      !! virtual_batch, c_tile, d_block; 0: planned; its other components are not read), so the fit is tested on the plan
      !! `lscratch_init` will allocate. A system
      !! with v naux above 2^31 - 1 has no half form (not even a one-row tile has an index): assembled.
      !! `no_direct` (default false) leaves the direct form out: the choice `lscratch_init` makes when the direct form's work
      !! arrays do not fit. The half form is then taken only if its whole working set fits the free device memory (within
      !! DIRECT_FREE_FRACTION of it), as leaving the direct form is a decision about memory. The plan counts `taut` whether
      !! `lscratch_init` is lent it or not: one o^2 v^2 array on the safe side of a rule that asks for half the free memory.
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(in) :: budget_bytes, free_bytes
      type(trc_rccsd_ladder_options_t), intent(in), optional :: requested
      logical, intent(in), optional :: no_direct
      integer :: form

      type(trc_rccsd_lscratch_t) :: plan
      type(trc_rccsd_ladder_options_t) :: opts
      integer(int64) :: no2, nv2
      logical :: direct_allowed, fits_free

      if (present(requested)) then
         opts%d_batch = requested%d_batch
         opts%virtual_batch = requested%virtual_batch
         opts%c_tile = requested%c_tile
         opts%d_block = requested%d_block
         opts%bt_held = requested%bt_held
      end if
      opts%budget_bytes = budget_bytes
      direct_allowed = .true.
      if (present(no_direct)) direct_allowed = .not. no_direct
      if (direct_allowed .and. rccsd_ladder_prefers_direct(no, nv, naux)) then
         form = RCCSD_LADDER_DIRECT
         return
      end if
      no2 = int(no, int64)*no
      nv2 = int(nv, int64)*nv
      form = RCCSD_LADDER_ASSEMBLED
      if (int(nv, int64)*naux > INDEX_MAX) return
      ! the plan `lscratch_init` makes for the half form (tiled only where the untiled plan does not fit; d_batch 1
      ! unless the caller asked for more), needed where the choice is about the device memory: One d is more than the
      ! d_batch sizing value (A100, v 660: 4.6 GB against 2.5 GiB) but may fit the device, and a c tile lets v 1002 fit it
      ! as well; and where the direct form is left out because it did not fit
      fits_free = .false.
      if (free_bytes > 0 .and. (budget_bytes <= 0 .or. .not. direct_allowed)) then
         plan%no = no
         plan%nv = nv
         plan%naux = naux
         plan%form = RCCSD_LADDER_HALF
         call half_plan(no, nv, naux, opts, free_bytes, plan%c_tile, plan%d_batch, plan%d_block)
         plan%ctile_free = opts%bt_held .and. plan%c_tile >= nv
         ! the dressing's batch of virtuals under the caller's budget, as `lscratch_init` plans it
         plan%virtual_batch = plan_batch(opts%virtual_batch, half_budget_default(opts), &
                                         int(no, int64)*nv2 + no2*no + no2*nv, nv)
         fits_free = plan%d_batch >= 1
         if (fits_free) fits_free = real(work_bytes(plan), dp) <= DIRECT_FREE_FRACTION*real(free_bytes, dp)
      end if
      if (8_int64*half_item_per_c(no, nv)*nv <= half_budget_of(budget_bytes)) then
         ! Leaving the direct form is a decision about memory, so the half form must then fit the device as a whole
         ! and not only one d of it in the budget: the assembled form is the one that always fits.
         if (direct_allowed .or. free_bytes <= 0 .or. fits_free) form = RCCSD_LADDER_HALF
      else if (budget_bytes <= 0 .and. fits_free) then
         form = RCCSD_LADDER_HALF
      end if
   end function rccsd_ladder_auto_form

   pure subroutine rccsd_ladder_half_plan(no, nv, naux, free_bytes, ct, db, dblk)
      !! The default-options plan of `half_plan` (tile rows, d per pass and, when asked for, d per block) at `free_bytes`
      !! of free device memory, for the tests and for callers that size a run
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(in) :: free_bytes
      integer, intent(out) :: ct, db
      integer, intent(out), optional :: dblk

      integer :: planned

      call half_plan(no, nv, naux, trc_rccsd_ladder_options_t(), free_bytes, ct, db, planned)
      if (present(dblk)) dblk = planned
   end subroutine rccsd_ladder_half_plan

   pure subroutine rccsd_ladder_half_plan_options(no, nv, naux, opts, free_bytes, ct, db, dblk)
      !! `rccsd_ladder_half_plan` with the caller's options (budget, d_batch, c_tile, d_block)
      integer, intent(in) :: no, nv, naux
      type(trc_rccsd_ladder_options_t), intent(in) :: opts
      integer(int64), intent(in) :: free_bytes
      integer, intent(out) :: ct, db
      integer, intent(out), optional :: dblk

      integer :: planned

      call half_plan(no, nv, naux, opts, plan_free(opts, free_bytes, nv, naux), ct, db, planned)
      if (present(dblk)) dblk = planned
   end subroutine rccsd_ladder_half_plan_options

   pure function rccsd_ladder_half_plan_bytes(no, nv, naux, opts, free_bytes) result(bytes)
      !! The bytes of the work arrays of the plan `half_plan` makes for these options at `free_bytes` free (what
      !! `lscratch_init` allocates, host and device each)
      integer, intent(in) :: no, nv, naux
      type(trc_rccsd_ladder_options_t), intent(in) :: opts
      integer(int64), intent(in) :: free_bytes
      integer(int64) :: bytes

      type(trc_rccsd_lscratch_t) :: plan
      integer(int64) :: no2, nv2

      no2 = int(no, int64)*no
      nv2 = int(nv, int64)*nv
      plan%no = no
      plan%nv = nv
      plan%naux = naux
      plan%form = RCCSD_LADDER_HALF
      call half_plan(no, nv, naux, opts, plan_free(opts, free_bytes, nv, naux), plan%c_tile, plan%d_batch, plan%d_block)
      plan%ctile_free = opts%bt_held .and. plan%c_tile >= nv
      plan%virtual_batch = plan_batch(opts%virtual_batch, half_budget_default(opts), &
                                      int(no, int64)*nv2 + no2*no + no2*nv, nv)
      bytes = work_bytes(plan)
   end function rccsd_ladder_half_plan_bytes

   pure function plan_free(opts, free_bytes, nv, naux) result(free)
      !! The free device memory a plan sees: less the caller's `opts%reserve_bytes` and, when `opts%bt_held`, the v^2 naux
      !! doubles of `ls%bt`; unknown (zero or less) stays unknown, and a device that holds less than that is a tiny positive
      !! amount, not unknown
      type(trc_rccsd_ladder_options_t), intent(in) :: opts
      integer(int64), intent(in) :: free_bytes
      integer, intent(in) :: nv, naux
      integer(int64) :: free

      free = free_bytes
      if (free_bytes <= 0) return
      free = free - opts%reserve_bytes
      if (opts%bt_held) free = free - 8_int64*nv*nv*naux
      free = max(1_int64, free)
   end function plan_free

   pure function half_budget_default(opts) result(b)
      !! The budget of the dressing's virtual batch: the caller's, else the default (as `lscratch_init` plans it)
      type(trc_rccsd_ladder_options_t), intent(in) :: opts
      integer(int64) :: b

      b = merge(opts%budget_bytes, DEFAULT_BUDGET, opts%budget_bytes > 0)
   end function half_budget_default

   pure function half_budget_of(budget_bytes) result(b)
      !! The half form's C + W2 budget in bytes: the caller's, else DEFAULT_HALF_BUDGET
      integer(int64), intent(in) :: budget_bytes
      integer(int64) :: b

      b = merge(budget_bytes, DEFAULT_HALF_BUDGET, budget_bytes > 0)
   end function half_budget_of

   pure subroutine rccsd_ladder_owned_plan(no, nv, naux, ncol, opts, ct, db)
      !! The tile and pass plan of the OWNED scratch (`options%owned`) of a rank with `ncol` own columns: `ct` rows c per tile
      !! and `db` virtuals d per pass. One pass holds C and W2 of v ncol doubles per column (c,d) and the gathered tau of o^2,
      !! so the half budget (`budget_bytes`, else 2.5 GiB) holds v/ncol times as many columns (c,d) as the d-range form's
      !! (which holds v^2 each); the plan spends that on c_tile d_batch, never on the dressed tile `ctile` (v ct naux) and the
      !! visiting panel (o^2 v ct) beyond OWNED_TILE_SHARE half budgets. A caller's c_tile and d_batch win. A function of
      !! the sizes and the options ONLY (`tile_cap_bytes` carries the free device memory the ranks agreed on): a ledger
      !! computed before the run gets the same numbers. Each array at most 2^31 - 1 elements.
      integer, intent(in) :: no, nv, naux, ncol
      type(trc_rccsd_ladder_options_t), intent(in) :: opts
      integer, intent(out) :: ct, db

      integer(int64) :: budget, item, pairs, n, ct64, db64, cap_ct

      n = max(int(ncol, int64), 1_int64)
      budget = half_budget_of(opts%budget_bytes)
      item = 2_int64*nv*n + int(no, int64)*no
      pairs = max(1_int64, budget/(8_int64*item))
      ! a row c of the two tile arrays costs v naux + o^2 v doubles
      cap_ct = huge(0_int64)
      if (opts%budget_bytes <= 0 .and. opts%tile_cap_bytes > 0) then
         cap_ct = max(1_int64, opts%tile_cap_bytes/(8_int64*nv*(max(naux, 1) + int(no, int64)*no)))
      end if
      if (opts%c_tile > 0) then
         ct64 = min(int(opts%c_tile, int64), int(nv, int64))
      else
         ct64 = min(int(nv, int64), pairs, cap_ct, &
                    max(1_int64, OWNED_TILE_SHARE*budget/(8_int64*nv*(max(naux, 1) + int(no, int64)*no))))
      end if
      ! ctile and cbuf columns: v ct naux and v ncol ct, at most an index each
      ! and the visiting panel o^2 v ct, which `kernel_tau_panel` indexes with a default integer
      ct64 = max(1_int64, min(ct64, INDEX_MAX/(int(nv, int64)*max(naux, 1)), INDEX_MAX/(int(nv, int64)*n), &
                              INDEX_MAX/item, INDEX_MAX/(int(no, int64)*no*nv)))
      if (opts%d_batch > 0) then
         db64 = int(opts%d_batch, int64)
      else
         db64 = max(1_int64, pairs/ct64)
      end if
      db64 = max(1_int64, min(db64, int(nv, int64), INDEX_MAX/(int(nv, int64)*n*ct64), INDEX_MAX/(item*ct64)))
      ct = int(ct64)
      db = int(db64)
   end subroutine rccsd_ladder_owned_plan

   pure subroutine rccsd_ladder_owned_sizes(no, nv, naux, ncol, opts, ct, db, n)
      !! The plan of `rccsd_ladder_owned_plan` and the doubles of each array of the owned scratch (`RCCSD_OWNED_NAMES`: the
      !! dressed tile, C, W2 and the gathered tau of a pass, ovov and G of the own columns, Y), host and device each
      integer, intent(in) :: no, nv, naux, ncol
      type(trc_rccsd_ladder_options_t), intent(in) :: opts
      integer, intent(out) :: ct, db
      integer(int64), intent(out) :: n(RCCSD_OWNED_NSIZE)

      integer(int64) :: no2, nc, ncw

      call rccsd_ladder_owned_plan(no, nv, naux, ncol, opts, ct, db)
      no2 = int(no, int64)*no
      nc = max(int(ncol, int64), 0_int64)
      ncw = w2_columns(db, ct, nv)
      n(1) = int(nv, int64)*ct*naux
      n(2) = int(nv, int64)*nc*ct*db
      n(3) = int(nv, int64)*nc*ncw
      n(4) = no2*ncw
      n(5) = no2*nv*nc
      n(6) = no2*no2
      n(7) = no2*no*nc
      n(8) = no2*nv*ct
   end subroutine rccsd_ladder_owned_sizes

   pure function half_item_per_c(no, nv) result(n)
      !! Doubles per (row c, virtual d) of a half-form pass: C and W2 (v^2 each, at most) and the two tau gathers
      !! (o^2 each); the half budget holds c_tile d_batch of them
      integer, intent(in) :: no, nv
      integer(int64) :: n

      n = 2_int64*nv*nv + 2_int64*no*no
   end function half_item_per_c

   pure subroutine half_plan(no, nv, naux, opts, free_bytes, ct, db, dblk)
      !! The half form's tile, block and pass plan: `ct` rows c per tile, `dblk` virtuals d per block and `db` virtuals d per
      !! pass. One pass holds C and W2 of v^2 ct db doubles each, and the dressed factor lives in `ctile` (v ct naux) and,
      !! tiled only, `btd` (v dblk naux): each at most 2^31 - 1 elements (`ct` and `dblk` are cut to that).
      !! UNTILED (ct = v) when the caller asked for a d_batch, when one d fits the half budget, or (default budget, free
      !! device memory known) when the untiled working set is a plan that can be built and is at most DIRECT_FREE_FRACTION of
      !! it. The untiled plan holds v^2 naux for the dressed factor, as the whole bt did (one tile holds the block's rows d
      !! too, so there is no btd), and it is taken whenever it fits.
      !! TILED otherwise. The tile is first sized as before (the most rows c one d of the half budget holds, or with the free
      !! memory known the most whose working set, bt counted, is at most that share of it, never fewer), which is the plan of
      !! the code that formed bt whole or in place; then `ct` is cut to the largest tile whose working set WITH ctile and btd
      !! is no larger than that plan's without bt (what the in-place form needed; the passes' d_batch is cut with the tile,
      !! never raised, as C and W2 would otherwise take the memory the tiles were cut to free), so a tiled run never needs
      !! more than the
      !! old in-place one did. d_block is the caller's, else `ct`: with ctile and btd of one size the memory buys the most
      !! tile fills' worth (the fills of a run are about (v / dblk) (v / ct) / 2 and ct + dblk is what is paid for, which
      !! is the smallest for ct = dblk). A caller's c_tile wins over all of it, and no tile exceeds what a
      !! default-integer index holds per d. Each rank plans from its own free memory, and a follower holds less than
      !! rank 0, so ranks may tile differently: the sum over tiles regroups, round-off only.
      integer, intent(in) :: no, nv, naux
      type(trc_rccsd_ladder_options_t), intent(in) :: opts
      integer(int64), intent(in) :: free_bytes
      integer, intent(out) :: ct, db, dblk

      type(trc_rccsd_lscratch_t) :: plan
      integer(int64) :: item_c, half_budget, no2, nv2, w1, rows, row_cap, target_bytes, old_bt
      integer :: ct_old, db_old, cand, db_cap
      real(dp) :: limit
      logical :: planned_tiles

      row_cap = max(1_int64, INDEX_MAX/(int(nv, int64)*max(naux, 1)))
      no2 = int(no, int64)*no
      nv2 = int(nv, int64)*nv
      item_c = half_item_per_c(no, nv)
      half_budget = half_budget_of(opts%budget_bytes)
      old_bt = 8_int64*nv2*naux   ! the whole bt of the code before the tiles, in the old accounting
      plan%no = no
      plan%nv = nv
      plan%naux = naux
      plan%form = RCCSD_LADDER_HALF
      plan%virtual_batch = plan_batch(opts%virtual_batch, half_budget_default(opts), int(no, int64)*nv2 + no2*no + no2*nv, nv)
      planned_tiles = .false.
      db_cap = huge(0)
      if (opts%c_tile > 0) then
         ct = min(opts%c_tile, nv)
      else if (opts%d_batch > 0 .or. 8_int64*item_c*nv <= half_budget) then
         ct = nv
      else
         ct = int(max(1_int64, min(int(nv, int64), half_budget/(8_int64*item_c))))
         planned_tiles = .true.
         if (opts%budget_bytes <= 0 .and. free_bytes > 0) then
            plan%d_batch = plan_batch(opts%d_batch, half_budget, item_c*nv, nv)
            limit = DIRECT_FREE_FRACTION*real(free_bytes, dp)
            plan%c_tile = int(min(int(nv, int64), row_cap))
            plan%d_block = int(min(int(nv, int64), row_cap))
            plan%ctile_free = opts%bt_held
            ! d_batch 0 is a plan that cannot be built (item above the default-integer index): it is not a fit,
            ! work_bytes of it counts no C and W2
            if (plan%d_batch >= 1 .and. plan%c_tile >= nv .and. real(work_bytes(plan), dp) <= limit) then
               ct = nv
               planned_tiles = .false.
            else
               ! The old plan's working set is linear in the tile, 8 item_c bytes per row at d_batch 1, and held bt whole:
               ! the most rows that fit the same share of the free memory, never fewer than the default budget's and
               ! never beyond what a default-integer index addresses. A tile's contraction has k = ncol <= c_tile d_batch
               ! and rereads all of N once, so a larger tile means fewer rereads; the trade is unmeasured on a GPU.
               plan%ctile_free = .false.
               plan%d_batch = 1
               plan%c_tile = 1
               plan%d_block = 1
               w1 = work_rest(plan) + old_bt
               if (real(w1, dp) <= limit) then
                  rows = 1_int64 + int((limit - real(w1, dp))/real(8_int64*item_c, dp), int64)
                  rows = min(rows, int(nv, int64), int(huge(0_int32), int64)/item_c)
                  ct = int(max(int(ct, int64), rows))
               end if
            end if
         end if
      end if
      ! a tile of more than 2^31 - 1 elements per d has no d_batch: whatever asked for it (a d_batch, a budget, a c_tile)
      ct = int(max(1_int64, min(int(ct, int64), int(huge(0_int32), int64)/item_c, row_cap)))
      if (planned_tiles .and. ct < nv) then
         ! the old plan's working set without bt, which the tiled plan must not exceed
         ct_old = ct
         db_old = plan_batch(opts%d_batch, half_budget, item_c*ct_old, nv)
         db_cap = db_old
         plan%d_batch = db_old
         plan%c_tile = ct_old
         plan%d_block = 0
         target_bytes = work_rest(plan)
         ct = 1
         do cand = ct_old, 1, -1
            plan%c_tile = cand
            plan%d_batch = min(db_old, plan_batch(opts%d_batch, half_budget, item_c*cand, nv))
            plan%d_block = merge(int(min(int(opts%d_block, int64), int(nv, int64), row_cap)), cand, opts%d_block > 0)
            if (plan%d_batch >= 1 .and. work_bytes(plan) <= target_bytes) then
               ct = cand
               exit
            end if
         end do
      end if
      db = min(db_cap, plan_batch(opts%d_batch, half_budget, item_c*ct, nv))
      if (opts%d_block > 0) then
         dblk = int(min(int(opts%d_block, int64), int(nv, int64), row_cap))
      else if (ct >= nv) then
         dblk = nv
      else
         dblk = int(min(int(ct, int64), row_cap))
      end if
   end subroutine half_plan

   pure function work_rest(this) result(bytes)
      !! `work_bytes` of the plan in `this` without the dressed factor's buffers (ctile and btd): what the code before the
      !! tiles held apart from bt
      type(trc_rccsd_lscratch_t), intent(in) :: this
      integer(int64) :: bytes

      bytes = work_bytes(this)
      if (this%form == RCCSD_LADDER_HALF) then
         bytes = bytes - 8_int64*this%nv*(merge(0_int64, int(this%c_tile, int64), this%ctile_free) + &
                                          btd_rows(this%c_tile, this%d_block, this%nv))*this%naux
      end if
   end function work_rest

   pure function work_bytes(this) result(bytes)
      !! Bytes of the work arrays of the plan in `this`, host and device each
      type(trc_rccsd_lscratch_t), intent(in) :: this
      integer(int64) :: bytes

      integer(int64) :: no, nv, no2, nv2, ncol

      no = this%no
      nv = this%nv
      no2 = no*no
      nv2 = nv*nv
      bytes = 8_int64*(no*nv2 + no2*no + no2*nv)*this%virtual_batch
      if (.not. this%taut_lent) bytes = bytes + 8_int64*no2*nv2
      if (this%form == RCCSD_LADDER_ASSEMBLED) then
         bytes = bytes + 8_int64*nv2*this%cd_batch
      else if (this%form == RCCSD_LADDER_HALF) then
         ncol = w2_columns(this%d_batch, this%c_tile, this%nv)
         bytes = bytes + 8_int64*(nv2*this%c_tile*this%d_batch + (nv2 + 2_int64*no2)*ncol + &
                                  no2*nv2 + no2*no2 + no2*no*nv)
         bytes = bytes + 8_int64*nv*(merge(0_int64, int(this%c_tile, int64), this%ctile_free) + &
                                     btd_rows(this%c_tile, this%d_block, this%nv))*this%naux
      else
         bytes = bytes + 16_int64*no2*nv2*this%p_batch
      end if
   end function work_bytes

   pure function btd_rows(c_tile, d_block, nv) result(rows)
      !! Rows d held by `btd`: none when one tile covers every row c (c_tile >= v), as then the tile is the B operand
      !! of every block; else d_block
      integer, intent(in) :: c_tile, d_block, nv
      integer :: rows

      rows = merge(0, d_block, c_tile >= nv)
   end function btd_rows

   subroutine allocate_work(this)
      !! The arrays of the plan in `this`, mapped to the device
      type(trc_rccsd_lscratch_t), intent(inout) :: this

      integer(int64) :: no, nv, no2, nv2, ncol

      no = this%no
      nv = this%nv
      no2 = no*no
      nv2 = nv*nv
      this%bytes = work_bytes(this)
      if (.not. this%taut_lent) then
         allocate (this%taut(no2*nv2))
         !$acc enter data create(this%taut)
      end if
      allocate (this%ovpack(no*nv2*this%virtual_batch), this%zmat(no2*no*this%virtual_batch), &
                this%cmat(no2*nv*this%virtual_batch))
      !$acc enter data create(this%ovpack, this%zmat, this%cmat)
      if (this%form == RCCSD_LADDER_ASSEMBLED) then
         allocate (this%wbatch(nv2*this%cd_batch))
         !$acc enter data create(this%wbatch)
      else if (this%form == RCCSD_LADDER_HALF) then
         ncol = w2_columns(this%d_batch, this%c_tile, this%nv)
         allocate (this%cbuf(nv2*this%c_tile*this%d_batch), this%w2(nv2*ncol), this%taus(no2*ncol), this%taus2(no2*ncol))
         allocate (this%ovovp(no2*nv2), this%ymat(no2*no2), this%gmat(no2*no*nv))
         !$acc enter data create(this%cbuf, this%w2, this%taus, this%taus2, this%ovovp, this%ymat, this%gmat)
         allocate (this%ctile(merge(0_int64, nv*this%c_tile*this%naux, this%ctile_free)), &
                   this%btd(nv*btd_rows(this%c_tile, this%d_block, this%nv)*this%naux))
         if (size(this%ctile) > 0) then
            !$acc enter data create(this%ctile)
         end if
         if (size(this%btd) > 0) then
            !$acc enter data create(this%btd)
         end if
      else
         allocate (this%gtau(no2*nv2*this%p_batch), this%gpack(no2*nv2*this%p_batch))
         !$acc enter data create(this%gtau, this%gpack)
      end if
   end subroutine allocate_work

   subroutine lscratch_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_lscratch_t), intent(inout) :: this

      if (allocated(this%taut)) then
         !$acc exit data delete(this%taut)
         deallocate (this%taut)
      end if
      if (allocated(this%ovpack)) then
         !$acc exit data delete(this%ovpack)
         deallocate (this%ovpack)
      end if
      if (allocated(this%zmat)) then
         !$acc exit data delete(this%zmat)
         deallocate (this%zmat)
      end if
      if (allocated(this%cmat)) then
         !$acc exit data delete(this%cmat)
         deallocate (this%cmat)
      end if
      if (allocated(this%wbatch)) then
         !$acc exit data delete(this%wbatch)
         deallocate (this%wbatch)
      end if
      if (allocated(this%gtau)) then
         !$acc exit data delete(this%gtau)
         deallocate (this%gtau)
      end if
      if (allocated(this%gpack)) then
         !$acc exit data delete(this%gpack)
         deallocate (this%gpack)
      end if
      if (allocated(this%cbuf)) then
         !$acc exit data delete(this%cbuf)
         deallocate (this%cbuf)
      end if
      if (allocated(this%w2)) then
         !$acc exit data delete(this%w2)
         deallocate (this%w2)
      end if
      if (allocated(this%taus)) then
         !$acc exit data delete(this%taus)
         deallocate (this%taus)
      end if
      if (allocated(this%taus2)) then
         !$acc exit data delete(this%taus2)
         deallocate (this%taus2)
      end if
      if (allocated(this%bt)) then
         !$acc exit data delete(this%bt)
         deallocate (this%bt)
      end if
      if (allocated(this%ctile)) then
         if (size(this%ctile) > 0) then
            !$acc exit data delete(this%ctile)
         end if
         deallocate (this%ctile)
      end if
      if (allocated(this%btd)) then
         if (size(this%btd) > 0) then
            !$acc exit data delete(this%btd)
         end if
         deallocate (this%btd)
      end if
      call rccsd_ladder_owned_free(this)
      if (allocated(this%ovovp)) then
         !$acc exit data delete(this%ovovp)
         deallocate (this%ovovp)
      end if
      if (allocated(this%ymat)) then
         !$acc exit data delete(this%ymat)
         deallocate (this%ymat)
      end if
      if (allocated(this%gmat)) then
         !$acc exit data delete(this%gmat)
         deallocate (this%gmat)
      end if
      if (allocated(this%panel)) then
         !$acc exit data delete(this%panel)
         deallocate (this%panel)
      end if
      this%no = 0
      this%nv = 0
      this%naux = 0
      this%stamp = 0
      this%form = 0
      this%cd_batch = 0
      this%d_batch = 0
      this%c_tile = 0
      this%d_block = 0
      this%vv_source = RCCSD_VV_RESIDENT
      this%p_batch = 0
      this%virtual_batch = 0
      this%owned_ncol = -1
      this%ctile_free = .false.
      this%host_tile_bytes = 0_int64
      this%d_lo = 1
      this%d_hi = 0
      this%bytes = 0
      this%taut_lent = .false.
      this%flops_pp = 0_int64
      this%flops_dressing = 0_int64
   end subroutine lscratch_release

   ! ---------------------------------------------------------------------
   ! cost model and size checks
   ! ---------------------------------------------------------------------
   pure function rccsd_ladder_macs(form, no, nv, naux) result(macs)
      !! Multiply-adds of one undressed ladder: assembled (naux + o^2) v^4, direct 2 naux o^2 v^3, half
      !! (naux + o^2) v^4 / 2 (symmetric tau; the rows a pass computes and drops and the second contraction of a
      !! general tau are not counted, module header); 0 for another form
      integer, intent(in) :: form, no, nv, naux
      real(dp) :: macs

      macs = 0.0_dp
      if (form == RCCSD_LADDER_ASSEMBLED) macs = (real(naux, dp) + real(no, dp)**2)*real(nv, dp)**4
      if (form == RCCSD_LADDER_DIRECT) macs = 2.0_dp*real(naux, dp)*real(nv, dp)**3*real(no, dp)**2
      if (form == RCCSD_LADDER_HALF) macs = 0.5_dp*(real(naux, dp) + real(no, dp)**2)*real(nv, dp)**4
   end function rccsd_ladder_macs

   pure function rccsd_ladder_flops(form, no, nv, naux) result(flops)
      !! Flops of one undressed ladder, twice `rccsd_ladder_macs`: every GEMM of the assembled and direct forms is
      !! counted in it (the build of (ac|bd) and its contraction, or the two products around the pack), and
      !! `ls%flops_pp` tallies the calls actually made, which agree for any batch plan. For the half form it is the
      !! useful work only; the tally adds the dropped rows of its passes. 0 for another form.
      integer, intent(in) :: form, no, nv, naux
      integer(int64) :: flops

      flops = nint(2.0_dp*rccsd_ladder_macs(form, no, nv, naux), int64)
   end function rccsd_ladder_flops

   pure function rccsd_ladder_dressing_macs(no, nv, naux) result(macs)
      !! Multiply-adds of the dressing, both halves: the pack pk = b_ov b_vv^T is o v * v * naux per virtual,
      !! Z = pk . taut o * o^2 * v^2 per virtual, cmat = Z^T t1 o^2 * v * o per virtual, for v virtuals each:
      !! 2 o v^3 naux + 2 o^3 v^3 + 2 o^3 v^2 (the macs the header quotes)
      integer, intent(in) :: no, nv, naux
      real(dp) :: macs

      macs = 2.0_dp*real(no, dp)*real(nv, dp)**3*real(naux, dp) + 2.0_dp*real(no, dp)**3*real(nv, dp)**3 + &
             2.0_dp*real(no, dp)**3*real(nv, dp)**2
   end function rccsd_ladder_dressing_macs

   pure function rccsd_ladder_dressing_flops(no, nv, naux) result(flops)
      !! Flops of one dressing, twice `rccsd_ladder_dressing_macs`; `ls%flops_dressing` tallies the calls actually made
      integer, intent(in) :: no, nv, naux
      integer(int64) :: flops

      flops = nint(2.0_dp*rccsd_ladder_dressing_macs(no, nv, naux), int64)
   end function rccsd_ladder_dressing_flops

   pure function rccsd_ladder_column_flops(no, nv, naux) result(flops)
      !! Flops of the half form per (c,d) column with c >= d, symmetric tau: the build of C and its contraction,
      !! 2 v^2 naux + 2 o^2 v^2. A virtual d has nv - d + 1 of them, so the passes d_lo..d_hi cost
      !! this times the number of their columns; all of them, v (v + 1) / 2 columns, are
      !! `rccsd_ladder_flops` of the half form times (v + 1) / v
      integer, intent(in) :: no, nv, naux
      real(dp) :: flops

      flops = 2.0_dp*real(nv, dp)**2*(real(naux, dp) + real(no, dp)**2)
   end function rccsd_ladder_column_flops

   pure function rccsd_ladder_correction_flops(no, nv) result(flops)
      !! Flops of the t1 t1 ovov correction of the dressed build (Y, G and X of `dressed_correction`), which only the
      !! rank holding the summed ladder does. The dressing of the factor's rows (2 o v naux flops per dressed row, in the
      !! passes: the rows
      !! of the block's tiles, v - d_lo + 1 of them untiled, and of its btd where tiled) is the rank's own and depends on its range
      !! and plan: it is not in it
      integer, intent(in) :: no, nv
      integer(int64) :: flops

      flops = rccsd_steps_gemm_flops(no*no, no*no, nv*nv) + rccsd_steps_gemm_flops(no*no*no, nv, no) + &
              rccsd_steps_gemm_flops(no*no, nv, no, nv)
   end function rccsd_ladder_correction_flops

   pure function half_pass_size(d_batch, c_tile, nv, d0) result(nd)
      !! Virtuals d in the half-form pass starting at d0: as many as the buffers planned for d_batch passes from d0 = 1
      !! hold. A tile of the pass has nct = min(c_tile, v - d0 + 1) rows c at most, its C holds v^2 nct nd and its
      !! W2 `w2_columns`, so a later pass, with fewer c rows, takes more d and the contraction's k stays near
      !! v d_batch through the tail instead of shrinking with the c rows. Untiled (c_tile = v) the W2 columns of the
      !! pass are the triangle of `half_ncol`, which caps nd as well; tiled, nd nct <= c_tile d_batch caps both.
      integer, intent(in) :: d_batch, c_tile, nv, d0
      integer :: nd
      integer :: nvc, nct

      nvc = nv - d0 + 1
      nct = min(c_tile, nvc)
      nd = int(min(int(nvc, int64), (int(c_tile, int64)*d_batch)/nct))
      if (c_tile >= nv) then
         do while (nd > 1 .and. half_ncol(nd, nv, d0) > half_ncol(d_batch, nv, 1))
            nd = nd - 1
         end do
      end if
      nd = max(nd, 1)
   end function half_pass_size

   pure function w2_columns(d_batch, c_tile, nv) result(n)
      !! Columns of the largest W2 of a pass planned for d_batch and c_tile: the triangle of the first pass untiled, and
      !! c_tile d_batch (a tile of nd <= d_batch d past the diagonal, c_tile rows each) when tiled
      integer, intent(in) :: d_batch, c_tile, nv
      integer(int64) :: n

      if (c_tile >= nv) then
         n = half_ncol(d_batch, nv, 1)
      else
         n = int(c_tile, int64)*d_batch
      end if
   end function w2_columns

   pure function half_ncol(nd, nv, d0) result(n)
      !! Columns (c,d) with c >= d of a half-form pass over d = d0..d0+nd-1: the sum over those d of nv - d + 1
      integer, intent(in) :: nd, nv, d0
      integer(int64) :: n

      n = int(nd, int64)*(nv - d0 + 1) - (int(nd, int64)*(nd - 1))/2
   end function half_ncol

   pure function tile_ncol(nd, c0, c1, d0) result(n)
      !! Columns (c,d) with c >= d of the tile c = c0..c1, d = d0..d0+nd-1 (nd <= c1 - d0 + 1, c0 >= d0): each d has
      !! c1 - c0 + 1 of them, less one more for each d past c0 (c runs from d there)
      integer, intent(in) :: nd, c0, c1, d0
      integer(int64) :: n
      integer(int64) :: k2

      k2 = max(0, d0 + nd - c0)
      n = int(nd, int64)*(c1 - c0 + 1) - (k2*(k2 - 1))/2
   end function tile_ncol

   pure function rccsd_ladder_prefers_direct(no, nv, naux) result(direct)
      !! Whether the direct form needs fewer multiply-adds than the assembled one (mqc's rule: counts only,
      !! because both forms are GEMMs of comparable shape, so the counts predict the order but not the constant)
      integer, intent(in) :: no, nv, naux
      logical :: direct

      direct = rccsd_ladder_macs(RCCSD_LADDER_DIRECT, no, nv, naux) < rccsd_ladder_macs(RCCSD_LADDER_ASSEMBLED, no, nv, naux)
   end function rccsd_ladder_prefers_direct

   pure function elements(n1, n2, n3, n4) result(n)
      !! n1 n2 n3 n4 as a 64-bit count
      integer, intent(in) :: n1, n2, n3, n4
      integer(int64) :: n

      n = int(n1, int64)*n2*n3*n4
   end function elements

   function ready(ints, lad, ls) result(ok)
      !! True when the integrals, the result and the scratch are built, agree on (no, nv, naux), hold arrays of
      !! those sizes and the scratch is not stale; else `ls%status` says which not
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_ladder_t), intent(in) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      logical :: ok

      integer :: no, nv
      integer(int64) :: no2, nv2
      character(len=200) :: text

      ok = .false.
      if (.not. ints%has_vv() .or. .not. allocated(ints%b_ov) .or. .not. allocated(ints%ovov)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the integral blocks are not built")
         return
      end if
      if (.not. allocated(lad%h)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the result is not initialised")
         return
      end if
      if (ls%owned_ncol < 0) then
         if (.not. allocated(ls%taut) .or. .not. allocated(ls%ovpack) .or. .not. allocated(ls%zmat) .or. &
             .not. allocated(ls%cmat)) then
            call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the scratch is not initialised")
            return
         end if
      end if
      ! every form but the half one with its tiles from the host reads (vv|P) on the device
      if (ls%form /= RCCSD_LADDER_HALF .or. ls%vv_source /= RCCSD_VV_HOST) then
         if (.not. ints%vv_check("trc_rccsd_ladder", ls%status)) return
      end if
      no = ints%no
      nv = ints%nv
      if (lad%no /= no .or. lad%nv /= nv .or. ls%no /= no .or. ls%nv /= nv .or. ls%naux /= ints%naux) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: (no, nv, naux) differ between integrals, result and scratch")
         return
      end if
      no2 = int(no, int64)*no
      nv2 = int(nv, int64)*nv
      if (ints%vv_elements() /= nv2*ints%naux .or. &
          size(ints%b_ov, kind=int64) /= int(no, int64)*nv*ints%naux .or. &
          size(ints%ovov, kind=int64) /= elements(no, nv, no, merge(ints%own%ncol, nv, ints%own_cols))) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: an integral block does not have the size (no, nv) says")
         return
      end if
      if (ls%owned_ncol < 0) then
         if (size(lad%h, kind=int64) /= no2*nv2) then
            call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the result does not have the size (no, nv) says")
            return
         end if
      else if (size(lad%h, kind=int64) < no2*nv*ls%owned_ncol) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the slab form's result is smaller than its own columns")
         return
      end if
      if (.not. scratch_sized(ls, no2, nv2)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: a scratch array does not have the size its plan says")
         return
      end if
      if (ls%stamp /= ints%stamp) then
         call ls%status%set(ERROR_VALIDATION, STALE_MSG)
         return
      end if
      if (ls%d_lo < 1 .or. ls%d_hi > nv .or. ls%d_hi < ls%d_lo - 1) then
         text = "trc_rccsd_ladder: the share d = "//to_string(ls%d_lo)//".."//to_string(ls%d_hi)// &
                " is not a range inside 1.."//to_string(nv)
         call ls%status%set(ERROR_VALIDATION, trim(text))
         return
      end if
      if (ls%form /= RCCSD_LADDER_HALF .and. (ls%d_lo /= 1 .or. ls%d_hi /= nv)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: a share of the ladder (d range) needs the half form")
         return
      end if
      ok = .true.
   end function ready

   function scratch_sized(ls, no2, nv2) result(ok)
      !! True when every array of the plan is allocated with the size the plan gives
      type(trc_rccsd_lscratch_t), intent(in) :: ls
      integer(int64), intent(in) :: no2, nv2
      logical :: ok

      integer(int64) :: no, vb, ncol
      integer(int64) :: ns(RCCSD_OWNED_NSIZE)
      integer :: ct, db

      if (ls%owned_ncol >= 0) then
         ! the owned scratch: the sizes `rccsd_ladder_owned_sizes` gives for the plan it was made with
         ok = allocated(ls%ctile) .and. allocated(ls%cbuf) .and. allocated(ls%w2) .and. allocated(ls%taus) .and. &
              allocated(ls%ovovp) .and. allocated(ls%ymat) .and. allocated(ls%gmat) .and. allocated(ls%panel) .and. &
              .not. allocated(ls%taut) .and. &
              .not. allocated(ls%btd) .and. .not. allocated(ls%taus2)
         if (ok) then
            call rccsd_ladder_owned_sizes(ls%no, ls%nv, ls%naux, ls%owned_ncol, trc_rccsd_ladder_options_t( &
                                          c_tile=ls%c_tile, d_batch=ls%d_batch), ct, db, ns)
            ok = size(ls%ctile, kind=int64) == ns(1) .and. size(ls%cbuf, kind=int64) == ns(2) .and. &
                 size(ls%w2, kind=int64) == ns(3) .and. size(ls%taus, kind=int64) == ns(4) .and. &
                 size(ls%ovovp, kind=int64) == ns(5) .and. size(ls%ymat, kind=int64) == ns(6) .and. &
                 size(ls%gmat, kind=int64) == ns(7) .and. size(ls%panel, kind=int64) == ns(8)
         end if
         return
      end if
      no = ls%no
      vb = ls%virtual_batch
      ok = size(ls%taut, kind=int64) == no2*nv2 .and. size(ls%ovpack, kind=int64) == no*nv2*vb .and. &
           size(ls%zmat, kind=int64) == no2*no*vb .and. size(ls%cmat, kind=int64) == no2*ls%nv*vb
      if (.not. ok) return
      if (ls%form == RCCSD_LADDER_ASSEMBLED) then
         ok = allocated(ls%wbatch)
         if (ok) ok = size(ls%wbatch, kind=int64) == nv2*ls%cd_batch
      else if (ls%form == RCCSD_LADDER_DIRECT) then
         ok = allocated(ls%gtau) .and. allocated(ls%gpack)
         if (ok) ok = size(ls%gtau, kind=int64) == no2*nv2*ls%p_batch .and. size(ls%gpack, kind=int64) == no2*nv2*ls%p_batch
      else if (ls%form == RCCSD_LADDER_HALF) then
         ncol = w2_columns(ls%d_batch, ls%c_tile, ls%nv)
         ok = allocated(ls%cbuf) .and. allocated(ls%w2) .and. allocated(ls%taus) .and. allocated(ls%taus2) .and. &
              allocated(ls%ctile) .and. allocated(ls%btd) .and. allocated(ls%ovovp) .and. allocated(ls%ymat) .and. &
              allocated(ls%gmat)
         if (ok) ok = size(ls%cbuf, kind=int64) == nv2*ls%c_tile*ls%d_batch .and. size(ls%w2, kind=int64) == nv2*ncol .and. &
                      size(ls%taus, kind=int64) == no2*ncol .and. size(ls%taus2, kind=int64) == no2*ncol .and. &
                      size(ls%ovovp, kind=int64) == no2*nv2 .and. &
                      size(ls%ymat, kind=int64) == no2*no2 .and. size(ls%gmat, kind=int64) == no2*no*ls%nv
         if (ok) ok = size(ls%ctile, kind=int64) == merge(0_int64, int(ls%nv, int64)*ls%c_tile*ls%naux, ls%ctile_free) .and. &
                      size(ls%btd, kind=int64) == int(ls%nv, int64)*btd_rows(ls%c_tile, ls%d_block, ls%nv)*ls%naux
      else
         ok = .false.
      end if
   end function scratch_sized

   function ready_tau(ints, inter, ls) result(ok)
      !! True when `inter` holds a tau of the integrals' (no, nv); else `ls%status` says so
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      logical :: ok

      ok = .false.
      if (.not. allocated(inter%tau)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the intermediates (tau) are not initialised")
         return
      end if
      if (inter%no /= ints%no .or. inter%nv /= ints%nv .or. &
          (.not. inter%own .and. size(inter%tau, kind=int64) /= elements(ints%no, ints%no, ints%nv, ints%nv))) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: tau does not have the size (no, nv) says")
         return
      end if
      ok = .true.
   end function ready_tau

   function ready_amps(ints, amps, ls) result(ok)
      !! True when `amps` holds a t1 of the integrals' (no, nv); else `ls%status` says so
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      logical :: ok

      ok = .false.
      if (.not. allocated(amps%t1)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the amplitudes are not initialised")
         return
      end if
      if (amps%no /= ints%no .or. amps%nv /= ints%nv .or. &
          size(amps%t1, kind=int64) /= elements(ints%no, ints%nv, 1, 1)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: t1 does not have the size (no, nv) says")
         return
      end if
      ok = .true.
   end function ready_amps

   ! ---------------------------------------------------------------------
   ! the ladder
   ! ---------------------------------------------------------------------
   subroutine rccsd_ladder_pp(ints, inter, lad, ls, la, tau_symmetric)
      !! L(i,j,a,b) = sum_cd (ac|bd) tau(i,j,c,d), overwriting `lad%h` (pyscf _add_vvvv, einsum 'ijcd,acbd->ijab')
      !!
      !! The form is `ls%form`. Needs tau at the current amplitudes (`rccsd_inter_build_tau`). `tau_symmetric`
      !! (default false) lets the half form take its one-contraction path, which computes the ladder of the
      !! symmetrised tau, (tau(i,j,c,d) + tau(j,i,d,c))/2: that is L only when tau(j,i,d,c) = tau(i,j,c,d), as
      !! for the tau = t2 + t1 t1 of a CCSD iteration. The other forms are exact for any tau and ignore it.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in), optional :: tau_symmetric

      logical :: sym

      sym = .false.
      if (present(tau_symmetric)) sym = tau_symmetric
      call ls%status%clear()
      if (.not. ready(ints, lad, ls)) return
      if (.not. ready_tau(ints, inter, ls)) return
      call ladder_pp_run(ints, inter%tau, lad, ls, la, sym)
   end subroutine rccsd_ladder_pp

   subroutine ladder_pp_run(ints, tau, lad, ls, la, tau_symmetric, fac)
      !! The undressed ladder after the checks. Here and below `tau` is whatever o^2 v^2 tensor is being contracted,
      !! present on the device. `fac`, when present, is the factor whose products sum_P fac(a,c;P) fac(b,d;P) it is
      !! contracted with, laid out as b_vv (a fastest) and whole on the device: the transposed dressed factor of
      !! `rccsd_ladder_transposed`. Absent, the factor is b_vv: the assembled and direct forms read `ints%b_vv` (`ready`
      !! has checked it is on the device) and the half form takes its tiles from `ls%vv_source`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, ints%nv)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in) :: tau_symmetric
      real(dp), intent(in), optional :: fac(ints%nv*ints%nv, ints%naux)

      ls%flops_pp = 0_int64
      ls%host_tile_bytes = 0_int64
      call kernel_zero(ints%no*ints%no*ints%nv*ints%nv, lad%h)
      if (ls%form == RCCSD_LADDER_ASSEMBLED) then
         if (present(fac)) then
            call ladder_assembled(ints, tau, lad, ls, la, fac)
         else
            call ladder_assembled(ints, tau, lad, ls, la, ints%b_vv)
         end if
      else if (ls%form == RCCSD_LADDER_HALF) then
         ls%tau_symmetric = tau_symmetric
         ! without `fac` the half form reads its tiles from where `ls%vv_source` says (the host rows, a node window)
         if (present(fac)) then
            call ladder_half(ints, tau, lad, ls, la, fac=fac)
         else
            call ladder_half(ints, tau, lad, ls, la)
         end if
      else
         if (present(fac)) then
            call ladder_direct(ints, tau, lad, ls, la, fac)
         else
            call ladder_direct(ints, tau, lad, ls, la, ints%b_vv)
         end if
      end if
   end subroutine ladder_pp_run

   subroutine ladder_assembled(ints, tau, lad, ls, la, fac)
      !! The assembled form (module header): per batch of cd columns, W by batched GEMMs, then one GEMM with tau.
      !! `fac` as in `ladder_pp_run`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, ints%nv)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(in) :: fac(ints%nv*ints%nv, ints%naux)

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, naux, nv2, cd0, cd1, cd, col, nb, c, d, nrun

      no = ints%no
      nv = ints%nv
      naux = ints%naux
      nv2 = nv*nv
      do cd0 = 1, nv2, ls%cd_batch
         cd1 = min(cd0 + ls%cd_batch - 1, nv2)
         nb = cd1 - cd0 + 1
         ! W(a,b,col) = (ac|bd) = sum_P b_vv(a,c;P) b_vv(b,d;P), one batched call per run of columns with the same d:
         ! item c reads the rows (c-1)v+1..c v of b_vv, B is the rows of d for all of them.
         cd = cd0
         col = 0
         do while (cd <= cd1)
            c = mod(cd - 1, nv) + 1
            d = (cd - 1)/nv + 1
            nrun = min(nv - c + 1, cd1 - cd + 1)
            shape = trc_gemm_batch(nv, nv, naux, nrun, lda=nv2, ldb=nv2, ldc=nv, &
                                   sa=int(nv, int64), sb=0_int64, sc=int(nv2, int64), transb="T")
            call la%gemm_batched(shape, fac((c - 1)*nv + 1, 1), fac((d - 1)*nv + 1, 1), ls%wbatch(col*nv2 + 1))
            ls%flops_pp = ls%flops_pp + rccsd_steps_gemm_flops(shape%m, shape%n, shape%k, shape%count)
            col = col + nrun
            cd = cd + nrun
         end do
         ! L(ij; ab) += tau(ij; cd-batch) W(ab; cd-batch)^T. tau is (o^2, v^2) in memory and the batch is a
         ! contiguous column range of it, starting at the (c,d) of cd0.
         c = mod(cd0 - 1, nv) + 1
         d = (cd0 - 1)/nv + 1
         call la%gemm("N", "T", no*no, nv2, nb, 1.0_dp, tau(1, 1, c, d), no*no, ls%wbatch, nv2, 1.0_dp, lad%h, no*no)
         ls%flops_pp = ls%flops_pp + rccsd_steps_gemm_flops(no*no, nv2, nb)
      end do
   end subroutine ladder_assembled

   subroutine ladder_half(ints, tau, lad, ls, la, t1, stab, fac)
      !! The half form (module header): the d range of this rank in blocks of d_block, in each block the rows c of bt in
      !! tiles of c_tile, and for each tile the passes of the block with a d inside it: per pass C by one GEMM of the tile
      !! (ctile, rows c) against the block (btd, rows d), its c >= d columns re-sorted with their weight into W2 and the tau
      !! columns gathered, then one GEMM with tau (two for a general tau).
      !! The factor whose products sum_P fac(a,c;P) fac(b,d;P) are contracted is gathered a tile at a time by `fill_rows`
      !! from b_vv (`t1` absent: the undressed ladder L) or, with `t1`, from the dressed bt = b_vv - t1^T b_ov (the
      !! dressed build). The host (vv|P) is read only where `ls%vv_source` is RCCSD_VV_HOST.
      !! With `stab` the passes are the RCCSD_ST_LADDER step and the dressing GEMMs of the tiles the RCCSD_ST_DRESSING step:
      !! the ladder step is closed (with the GEMM flops booked so far) and reopened around each dressing, so the two rows'
      !! times and rates are each their own work's.
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, ints%nv)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(in), optional :: t1(ints%no, ints%nv)
      type(step_table_t), intent(inout), optional :: stab
      real(dp), intent(in), optional :: fac(ints%nv*ints%nv, ints%naux)
      !! the factor to gather the tiles from, in place of b_vv and already dressed if it is to be (`ladder_pp_run`; whole on
      !! the device, so `vv_source` is not read); with it `t1` is absent

      type(half_clock_t) :: clock
      logical :: tau_symmetric
      integer :: no, nv, naux, no2, nv2, b0, b1, nblk, d0, nd, c0t, c1, c0_eff, nct, ndt, ncol, nctile
      logical :: one_tile, from_fac

      if (ls%ctile_free .and. .not. present(fac)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: this scratch plans no tile of (vv|P) (options%bt_held): "// &
                            "only the transposed ladder, which passes its own factor, can run on it")
         return
      end if
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      no2 = no*no
      nv2 = nv*nv
      ! N accumulates in taut, which nothing reads during the undressed ladder (the dressing repacks it). A
      ! general tau puts N in lad%h (zeroed by the caller) and N' in taut.
      call kernel_zero(no2*nv2, ls%taut)
      tau_symmetric = ls%tau_symmetric
      clock%booked = ls%flops_pp
      call rccsd_steps_open(stab, la, RCCSD_ST_LADDER, clock%tl)
      b0 = ls%d_lo
      do while (b0 <= ls%d_hi)
         b1 = min(b0 + ls%d_block - 1, ls%d_hi)
         nblk = b1 - b0 + 1
         ! One tile that holds the block's own rows d (it starts at b0 and reaches v) is also the B operand: btd is
         ! neither filled nor dressed then, and the GEMM below reads ctile at the row offset of the d rows (A and B are
         ! two read-only views of one array, C is cbuf), so the untiled plan costs what the whole bt did.
         one_tile = ls%c_tile >= nv - b0 + 1
         ! with `fac` the one tile is `fac` itself (the rows c >= b0 of the matrix the tile would copy), read in place
         from_fac = present(fac) .and. one_tile
         if (.not. one_tile) then
            call fill_rows(ints, ls, la, tile_rows_t(TILE_D, b0, nblk), fac)
            if (present(t1)) call dress_rows(ints, ls, la, tile_rows_t(TILE_D, b0, nblk), t1, stab, clock)
         end if
         ! The rows c of the block in tiles of c_tile from b0 (no row c < b0 pairs with a d of the block): the columns
         ! (c,d) of different tiles are disjoint and N sums over them, so the tiles only regroup the contraction
         ! (round-off). A pass of d0..d0+nd-1 meets the tile with the rows c >= d0 of it, and has no column for a d
         ! past the tile's last row.
         c0t = b0
         do while (c0t <= nv)
            c1 = min(c0t + ls%c_tile - 1, nv)
            nctile = c1 - c0t + 1
            if (.not. from_fac) call fill_rows(ints, ls, la, tile_rows_t(TILE_C, c0t, nctile), fac)
            if (present(t1)) call dress_rows(ints, ls, la, tile_rows_t(TILE_C, c0t, nctile), t1, stab, clock)
            d0 = b0
            do while (d0 <= b1 .and. d0 <= c1)
               ! a pass never reaches past the end of the block, so none straddles two blocks
               nd = min(half_pass_size(ls%d_batch, ls%c_tile, nv, d0), b1 - d0 + 1)
               ! the half_col and tile_ncol of this module need c0 >= d0
               c0_eff = max(c0t, d0)
               nct = c1 - c0_eff + 1
               ndt = min(nd, c1 - d0 + 1)
               ncol = int(tile_ncol(ndt, c0_eff, c1, d0))
               ! C((a,c'),(b,d')) = sum_P bt((a,c),P) bt((b,d),P), c = c0_eff..c1, d = d0..d0+ndt-1: the rows of the tile
               ! and of the block, each a contiguous row range of its buffer. The rows c < d are computed and dropped below.
               if (from_fac) then
                  call la%gemm("N", "T", nv*nct, nv*ndt, naux, 1.0_dp, fac(1 + (c0_eff - 1)*nv, 1), nv*nv, &
                               fac(1 + (d0 - 1)*nv, 1), nv*nv, 0.0_dp, ls%cbuf, nv*nct)
               else if (one_tile) then
                  call la%gemm("N", "T", nv*nct, nv*ndt, naux, 1.0_dp, ls%ctile(1 + (c0_eff - c0t)*nv), nv*nctile, &
                               ls%ctile(1 + (d0 - c0t)*nv), nv*nctile, 0.0_dp, ls%cbuf, nv*nct)
               else
                  call la%gemm("N", "T", nv*nct, nv*ndt, naux, 1.0_dp, ls%ctile(1 + (c0_eff - c0t)*nv), nv*nctile, &
                               ls%btd(1 + (d0 - b0)*nv), nv*nblk, 0.0_dp, ls%cbuf, nv*nct)
               end if
               ls%flops_pp = ls%flops_pp + rccsd_steps_gemm_flops(nv*nct, nv*ndt, naux)
               call kernel_half_resort(nv, nct, ndt, c0_eff, d0, c1, ncol, ls%cbuf, ls%w2)
               if (tau_symmetric) then
                  call kernel_half_gather(no, nv, nct, ndt, c0_eff, d0, c1, ncol, HALF_TAU_SYM, tau, ls%taus)
                  call la%gemm("N", "T", no2, nv2, ncol, 1.0_dp, ls%taus, no2, ls%w2, nv2, 1.0_dp, ls%taut, no2)
                  ls%flops_pp = ls%flops_pp + rccsd_steps_gemm_flops(no2, nv2, ncol)
               else
                  call kernel_half_gather(no, nv, nct, ndt, c0_eff, d0, c1, ncol, HALF_TAU_CD, tau, ls%taus)
                  call la%gemm("N", "T", no2, nv2, ncol, 1.0_dp, ls%taus, no2, ls%w2, nv2, 1.0_dp, lad%h, no2)
                  call kernel_half_gather(no, nv, nct, ndt, c0_eff, d0, c1, ncol, HALF_TAU_DC, tau, ls%taus2)
                  call la%gemm("N", "T", no2, nv2, ncol, 1.0_dp, ls%taus2, no2, ls%w2, nv2, 1.0_dp, ls%taut, no2)
                  ls%flops_pp = ls%flops_pp + 2_int64*rccsd_steps_gemm_flops(no2, nv2, ncol)
               end if
               d0 = d0 + nd
            end do
            c0t = c1 + 1
         end do
         b0 = b1 + 1
      end do
      if (tau_symmetric) then
         call kernel_half_sym(no, nv, ls%taut, lad%h)
      else
         call kernel_half_general(no, nv, ls%taut, lad%h)
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_LADDER, clock%tl, ls%flops_pp - clock%booked)
   end subroutine ladder_half

   subroutine rccsd_ladder_owned_prepare(ints, amps, slab, rows, ls, la, stab)
      !! The dressed rows of the OWN columns b of `slab`: bt(b,d;P) = b_vv(b,d;P) - sum_k t1(k,b) b_ov(k,d;P) for every d, in
      !! `ls%bown` as bown(bl + ncol (d-1), P) (the rows (b,d) of the matrix the passes' GEMM reads), from `rows` = the slab's raw
      !! rows of b_vv (v ncol by naux, bt's first term is b_vv(b,d) = b_vv(d,b)). Per iteration, before the panels. The slab and
      !! the arrays are on the device. Refusals in `ls%status`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: slab
      real(dp), intent(in) :: rows(ints%nv*slab%ncol, ints%naux)
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab

      type(timer_type) :: tc
      integer :: no, nv, naux, ncol, nrun, k
      integer :: vfirst(2), vcount(2), col0(2)

      call ls%status%clear()
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      ncol = slab%ncol
      if (ls%form /= RCCSD_LADDER_HALF .or. ls%no /= no .or. ls%nv /= nv .or. ls%naux /= naux .or. ls%stamp /= ints%stamp) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the owned form needs the half-form scratch of these integrals")
         return
      end if
      if (ncol <= 0) then
         ls%own = slab
         return
      end if
      if (.not. allocated(ls%bown)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the owned form's dressed own rows are not allocated")
         return
      end if
      if (size(ls%bown, kind=int64) < int(nv, int64)*ncol*naux .or. ncol > nv .or. ncol /= slab%count1 + slab%count2) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the owned form's own rows are smaller than v ncol naux")
         return
      end if
      ls%own = slab
      ! the dressing is the RCCSD_ST_DRESSING step, 2 o v ncol naux flops
      call rccsd_steps_open(stab, la, RCCSD_ST_DRESSING, tc)
      call kernel_owned_bown(nv, ncol, naux, rows, ls%bown)
      call slab%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         call la%gemm("T", "N", vcount(k), nv*naux, no, -1.0_dp, amps%t1(1, vfirst(k)), no, ints%b_ov, no, 1.0_dp, &
                      ls%bown(1 + col0(k)), ncol)
      end do
      ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(ncol, nv*naux, no)
      call rccsd_steps_close(stab, la, RCCSD_ST_DRESSING, tc, rccsd_steps_gemm_flops(ncol, nv*naux, no))
   end subroutine rccsd_ladder_owned_prepare

   subroutine rccsd_ladder_owned_alloc(ls, n, stat)
      !! Allocates and maps `ls%bown` (n doubles) under its own name; `stat` /= 0 when the allocation fails (nothing mapped)
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      integer(int64), intent(in) :: n
      integer, intent(out) :: stat

      stat = 0
      call rccsd_ladder_owned_free(ls)
      allocate (ls%bown(n), stat=stat)
      if (stat /= 0) return
      !$acc enter data create(ls%bown)
   end subroutine rccsd_ladder_owned_alloc

   subroutine rccsd_ladder_owned_free(ls)
      !! Unmaps and frees `ls%bown`; safe when it is not allocated
      class(trc_rccsd_lscratch_t), intent(inout) :: ls

      if (allocated(ls%bown)) then
         !$acc exit data delete(ls%bown)
         deallocate (ls%bown)
      end if
   end subroutine rccsd_ladder_owned_free

   subroutine rccsd_ladder_owned(ints, amps, tau, ls, la, s, stab)
      !! The owned half ladder over the whole tau: `rccsd_ladder_owned_panel` for each c-tile of tau, each tile (a last-index
      !! panel tau(:,:,:,c0:c1)) read once. The panel source is this loop; a ring pass hands the panels itself.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(in) :: tau(*)
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: s(*)
      type(step_table_t), intent(inout), optional :: stab

      integer :: c0, nc

      c0 = 1
      do while (c0 <= ints%nv)
         nc = min(ls%c_tile, ints%nv - c0 + 1)
         call rccsd_ladder_owned_panel(ints, amps, trc_rccsd_ownpanel_t(c0, nc), tau(1 + int(ints%no, int64)*ints%no*ints%nv &
                                                                                      *(c0 - 1)), ls, la, s, stab)
         if (ls%status%has_error()) return
         c0 = c0 + nc
      end do
   end subroutine rccsd_ladder_owned

   subroutine rccsd_ladder_owned_visiting(ints, amps, sv, t2v, ls, la, s, stab)
      !! THE PANEL SOURCE of the slab form, apart from the loop over tiles `rccsd_ladder_owned` makes of a whole tau: the t2
      !! columns of ONE slab of the ring pass (`sv` = the layout of the slab of the rank that holds them, `t2v` = its t2(o,o,v,nb)
      !! in that slab's local column order: the rank's own or a visiting one). Each run of consecutive virtuals of `sv` is cut in
      !! panels of at most c_tile columns, tau(i,j,a,c) = t2(i,j,a,c) + t1(i,a) t1(j,c) is formed into the owned scratch's
      !! `ls%panel` (o^2 v c_tile, `rccsd_ladder_owned_sizes`) and handed to `rccsd_ladder_owned_panel`. Over the N slabs of a
      !! ring pass every column c is a panel exactly once, and no tau of more than a panel and the rank's own slab exists.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: sv
      real(dp), intent(in) :: t2v(*)
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: s(*)
      type(step_table_t), intent(inout), optional :: stab

      integer :: nrun, k, off, nc
      integer :: vfirst(2), vcount(2), col0(2)
      integer(int64) :: col_elems

      call ls%status%clear()
      if (ls%own%ncol <= 0 .or. sv%ncol <= 0) return
      if (ls%owned_ncol < 0 .or. .not. allocated(ls%panel) .or. .not. allocated(amps%t1)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the panel source needs the owned scratch and t1")
         return
      end if
      col_elems = int(ints%no, int64)*ints%no*ints%nv
      call sv%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         off = 0
         do while (off < vcount(k))
            nc = min(ls%c_tile, vcount(k) - off)
            call kernel_tau_panel(ints%no, ints%nv, nc, vfirst(k) + off, amps%t1, t2v(1 + col_elems*(col0(k) + off)), ls%panel)
            call rccsd_ladder_owned_panel(ints, amps, trc_rccsd_ownpanel_t(vfirst(k) + off, nc), ls%panel, ls, la, s, stab)
            if (ls%status%has_error()) return
            off = off + nc
         end do
      end do
   end subroutine rccsd_ladder_owned_visiting

   subroutine kernel_tau_panel(no, nv, nc, c0, t1, t2, panel)
      !! panel(i,j,a,cl) = t2(i,j,a,cl) + t1(i,a) t1(j,c), c = c0 + cl - 1: the columns c0 .. c0 + nc - 1 of tau, t2 holding
      !! exactly those columns
      integer, intent(in) :: no, nv, nc, c0
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nc)
      real(dp), intent(out) :: panel(no*no*nv*nc)
      integer :: t

      do concurrent(t=1:no*no*nv*nc)
         panel(t) = tau_panel_item(TRC_DC_INDEX(t), no, nv, c0, t1, t2)
      end do
   end subroutine kernel_tau_panel

   pure function tau_panel_item(t, no, nv, c0, t1, t2) result(v)
      !! tau(i,j,a,c0+cl-1) at position t of (no, no, nv, nc), from t2 holding those columns
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, c0
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, *)
      real(dp) :: v
      integer :: i, j, a, cl, c

      call split4(t, no, no, nv, i, j, a, cl)
      c = c0 + cl - 1
      v = t2(i, j, a, cl) + t1(i, a)*t1(j, c)
   end function tau_panel_item

   subroutine rccsd_ladder_owned_panel(ints, amps, pn, panel, ls, la, s, stab)
      !! ADDS to the slab s(o,o,v,ncol) of the OWN columns b the part of the symmetric half ladder that the visiting panel
      !! `panel` = tau(:,:,:,c0:c0+nc-1) holds (module header, THE OWNED FORM): for the columns (c,d) with c in the panel and
      !! d <= c,
      !!     s(i,j,a,b) += sum_{c >= d} w_cd W(a,b,c,d) tau(j,i,d,c),     W(a,b,c,d) = sum_P bt(a,c;P) bt(b,d;P)
      !! with w_cd = 1 for c > d and 1/2 for c = d, tau(i,j,c,d) read as tau(j,i,d,c) (a column of the last index, c). Summed over
      !! all the panels of tau this is N(i,j,a,b) of the half form on the own columns b, and S + S^T is its ladder. Nothing of
      !! tau but the panel is read. The panel is cut in tiles of c_tile rows; for each tile the rows c of bt come from
      !! `fill_rows` and `dress_rows` (any `ls%vv_source`), and the passes of d = 1 .. its last row meet it in blocks of
      !! `half_pass_size` d: one GEMM builds C((a,c'),(b,d')) = sum_P bt(a,c;P) bown(b,d;P) for the own b, one kernel re-sorts the
      !! c >= d columns with their weight into W2((a,b),col), one gathers tau, and one GEMM adds taus(ij;col) W2(ab;col)^T
      !! into s. `rccsd_ladder_owned_prepare` came before. Refusals in `ls%status`; nothing is written then.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_ownpanel_t), intent(in) :: pn
      real(dp), intent(in) :: panel(*)
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: s(*)
      type(step_table_t), intent(inout), optional :: stab

      type(half_clock_t) :: clock
      integer :: no, nv, naux, no2, nown, cend, c0t, c1, nctile, d0, nd, ndt, c0_eff, nct, ncol

      call ls%status%clear()
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      no2 = no*no
      nown = ls%own%ncol
      if (nown <= 0) return
      if (ls%form /= RCCSD_LADDER_HALF .or. ls%no /= no .or. ls%nv /= nv .or. ls%naux /= naux .or. ls%stamp /= ints%stamp .or. &
          .not. allocated(ls%bown) .or. .not. allocated(ls%ctile) .or. .not. allocated(ls%cbuf) .or. &
          .not. allocated(ls%w2) .or. .not. allocated(ls%taus)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the owned form needs the half-form scratch and the prepared rows")
         return
      end if
      if (pn%nc < 1 .or. pn%c0 < 1 .or. pn%c0 + pn%nc - 1 > nv) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the visiting panel is not columns of 1 .. v")
         return
      end if
      if (ls%vv_source /= RCCSD_VV_HOST) then
         if (.not. ints%vv_check("trc_rccsd_ladder", ls%status)) return
      end if
      clock%booked = ls%flops_pp
      call rccsd_steps_open(stab, la, RCCSD_ST_LADDER, clock%tl)
      cend = pn%c0 + pn%nc - 1
      c0t = pn%c0
      do while (c0t <= cend)
         c1 = min(c0t + ls%c_tile - 1, cend)
         nctile = c1 - c0t + 1
         call fill_rows(ints, ls, la, tile_rows_t(TILE_C, c0t, nctile))
         call dress_rows(ints, ls, la, tile_rows_t(TILE_C, c0t, nctile), amps%t1, stab, clock)
         d0 = 1
         do while (d0 <= c1)
            nd = min(half_pass_size(ls%d_batch, ls%c_tile, nv, d0), c1 - d0 + 1)
            c0_eff = max(c0t, d0)
            nct = c1 - c0_eff + 1
            ndt = nd
            ncol = int(tile_ncol(ndt, c0_eff, c1, d0))
            ! C((a,c'),(b,d')) = sum_P bt((a,c),P) bown((b,d),P): the tile's rows c >= d0 against the own b of the rows d
            call la%gemm("N", "T", nv*nct, nown*ndt, naux, 1.0_dp, ls%ctile(1 + (c0_eff - c0t)*nv), nv*nctile, &
                         ls%bown(1 + nown*(d0 - 1)), nown*nv, 0.0_dp, ls%cbuf, nv*nct)
            ls%flops_pp = ls%flops_pp + rccsd_steps_gemm_flops(nv*nct, nown*ndt, naux)
            call kernel_owned_resort(nv, nown, nct, ndt, c0_eff, d0, c1, ncol, ls%cbuf, ls%w2)
            call kernel_owned_gather(no, nv, nct, ndt, c0_eff, d0, c1, ncol, pn%c0, pn%nc, panel, ls%taus)
            call la%gemm("N", "T", no2, nv*nown, ncol, 1.0_dp, ls%taus, no2, ls%w2, nv*nown, 1.0_dp, s, no2)
            ls%flops_pp = ls%flops_pp + rccsd_steps_gemm_flops(no2, nv*nown, ncol)
            d0 = d0 + nd
         end do
         c0t = c1 + 1
      end do
      call rccsd_steps_close(stab, la, RCCSD_ST_LADDER, clock%tl, ls%flops_pp - clock%booked)
   end subroutine rccsd_ladder_owned_panel

   subroutine rccsd_ladder_owned_correct(ints, amps, ls, la, s, stab)
      !! ADDS the t1 t1 ovov correction of the dressed build to the slab s of the own columns, at weight 1/2 (S + S^T then
      !! subtracts X/2 + X^T/2, the symmetrised correction the one-contraction path takes): s(i,j,a,b) -= 1/2 X(i,j,a,b),
      !! X(ij; a,b) = sum_k G(ij,k; b) t1(k,a), G(ij,k; b) = sum_l Y(ij,k; l) t1(l,b), for the own b only. `ls%ymat` holds the WHOLE
      !! Y (sum over the ranks' partial Y); G of the own columns is `ls%gmat` (o^3 ncol of its o^3 v).
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(inout) :: s(*)
      type(step_table_t), intent(inout), optional :: stab

      type(trc_gemm_batch_t) :: shape
      type(timer_type) :: tc
      integer :: no, nv, no2, ncol, nrun, k
      integer :: vfirst(2), vcount(2), col0(2)

      call ls%status%clear()
      no = ints%no
      nv = ints%nv
      no2 = no*no
      ncol = ls%own%ncol
      if (ncol <= 0) return
      if (.not. allocated(ls%ymat) .or. .not. allocated(ls%gmat)) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the owned correction needs ymat and gmat")
         return
      end if
      call rccsd_steps_open(stab, la, RCCSD_ST_DRESSING, tc)
      call ls%own%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         call la%gemm("N", "N", no2*no, vcount(k), no, 1.0_dp, ls%ymat, no2*no, amps%t1(1, vfirst(k)), no, 0.0_dp, &
                      ls%gmat(1 + no2*no*col0(k)), no2*no)
      end do
      shape = trc_gemm_batch(no2, nv, no, ncol, lda=no2, ldb=no, ldc=no2, &
                             sa=int(no2, int64)*no, sb=0_int64, sc=int(no2, int64)*nv)
      call la%gemm_batched(shape, ls%gmat, amps%t1, s, alpha=-0.5_dp, beta=1.0_dp)
      ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(no2*no, ncol, no) + &
                          rccsd_steps_gemm_flops(shape%m, shape%n, shape%k, shape%count)
      call rccsd_steps_close(stab, la, RCCSD_ST_DRESSING, tc, rccsd_steps_gemm_flops(no2*no, ncol, no) + &
                             rccsd_steps_gemm_flops(shape%m, shape%n, shape%k, shape%count))
   end subroutine rccsd_ladder_owned_correct

   subroutine fill_rows(ints, ls, la, rows, fac)
      !! Rows row0..row0+nrow-1 of (vv|P), as the matrix (v nrow, naux) packed tight in `ls%ctile` (TILE_C) or `ls%btd`
      !! (TILE_D): buf(a + v (r-1), P) = b_vv(a + v (row0+r-2), P). `dress_rows` dresses them.
      !! Where the rows come from is `ls%vv_source`: RCCSD_VV_RESIDENT gathers them on the device from the mapped
      !! `ints%b_vv`; RCCSD_VV_HOST copies them from the host (vv|P), the node's shared window (`ints%vv_store`) where it is
      !! open and this rank's private `ints%b_vv` otherwise, into the host mirror of the buffer and sends it with
      !! `update device` in column blocks of about 1 GB, so that the host array need not be on the device at all.
      !! Either way the buffer holds the same numbers, bit for bit.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      type(tile_rows_t), intent(in) :: rows
      real(dp), intent(in), optional :: fac(ints%nv*ints%nv, ints%naux)
      !! gather from this array (whole, on the device) instead of b_vv: the transposed dressed factor

      integer :: nv, naux, p0, p1, np, which, row0, nrow

      which = rows%which
      row0 = rows%row0
      nrow = rows%nrow
      nv = ints%nv
      naux = ints%naux
      if (present(fac)) then
         if (which == TILE_C) then
            call kernel_gather_rows(nv, nrow, row0, naux, fac, ls%ctile)
         else
            call kernel_gather_rows(nv, nrow, row0, naux, fac, ls%btd)
         end if
      else if (ls%vv_source == RCCSD_VV_HOST) then
         ls%host_tile_bytes = ls%host_tile_bytes + 8_int64*nv*nrow*naux
         np = int(max(1_int64, ladder_send_elements/(int(nv, int64)*nrow)))
         do p0 = 1, naux, np
            p1 = min(p0 + np - 1, naux)
            if (which == TILE_C) then
               if (ints%vv_store%is_open()) then
                  call rccsd_vvstore_columns(ints%vv_store, nrow, row0, p0, p1, ls%ctile)
               else
                  call rccsd_vvtile_columns(nv, nrow, row0, naux, p0, p1, ints%b_vv, ls%ctile)
               end if
               call la%sync()
               !$acc update device(ls%ctile(1 + nv*nrow*(p0 - 1):nv*nrow*p1))
            else
               if (ints%vv_store%is_open()) then
                  call rccsd_vvstore_columns(ints%vv_store, nrow, row0, p0, p1, ls%btd)
               else
                  call rccsd_vvtile_columns(nv, nrow, row0, naux, p0, p1, ints%b_vv, ls%btd)
               end if
               call la%sync()
               !$acc update device(ls%btd(1 + nv*nrow*(p0 - 1):nv*nrow*p1))
            end if
         end do
      else if (which == TILE_C) then
         call kernel_gather_rows(nv, nrow, row0, naux, ints%b_vv, ls%ctile)
      else
         call kernel_gather_rows(nv, nrow, row0, naux, ints%b_vv, ls%btd)
      end if
   end subroutine fill_rows

   subroutine dress_rows(ints, ls, la, rows, t1, stab, clock)
      !! bt = b_vv - t1^T b_ov on the rows `fill_rows` put in the buffer, counted in `ls%flops_dressing`: buf(a + v (r-1), P)
      !! -= sum_k t1(k,a) b_ov(k + o (row0+r-2), P). A part of the rows is dressed by one strided batched GEMM over P (A = t1^T,
      !! shared, B = the rows of b_ov of that P, C the tile's rows of that P); all v rows by the one GEMM over (c,P) the whole
      !! dressed factor took before it was tiled.
      !! With `stab` the dressing is the RCCSD_ST_DRESSING step: the passes' ladder step (`clock`) closes with the flops
      !! booked so far, the dressing opens and closes with its own flops, and the ladder step opens again.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      type(tile_rows_t), intent(in) :: rows
      real(dp), intent(in) :: t1(ints%no, ints%nv)
      type(step_table_t), intent(inout), optional :: stab
      type(half_clock_t), intent(inout) :: clock

      type(trc_gemm_batch_t) :: shape
      type(timer_type) :: td
      integer(int64) :: before
      integer :: no, nv, naux, which, row0, nrow

      which = rows%which
      row0 = rows%row0
      nrow = rows%nrow
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      before = ls%flops_dressing
      if (present(stab)) then
         call rccsd_steps_close(stab, la, RCCSD_ST_LADDER, clock%tl, ls%flops_pp - clock%booked)
         clock%booked = ls%flops_pp
         call rccsd_steps_open(stab, la, RCCSD_ST_DRESSING, td)
      end if
      if (row0 == 1 .and. nrow == nv) then
         ! all v rows: b_ov((k,c),P) is the matrix (k; (c,P)), ld o, and the dressing is ONE GEMM, the one the whole dressed
         ! factor took before it was tiled (same bits on a host build, where the batched shape below rounds differently)
         if (which == TILE_C) then
            call la%gemm("T", "N", nv, nv*naux, no, -1.0_dp, t1, no, ints%b_ov, no, 1.0_dp, ls%ctile, nv)
         else
            call la%gemm("T", "N", nv, nv*naux, no, -1.0_dp, t1, no, ints%b_ov, no, 1.0_dp, ls%btd, nv)
         end if
         ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(nv, nv*naux, no)
      else
         ! a part of the rows: b_ov of one P is no nv numbers apart from the next, so one strided batched GEMM over P
         shape = trc_gemm_batch(nv, nrow, no, naux, transa="T", lda=no, ldb=no, ldc=nv, &
                                sa=0_int64, sb=int(no, int64)*nv, sc=int(nv, int64)*nrow)
         if (which == TILE_C) then
            call la%gemm_batched(shape, t1, ints%b_ov(1 + no*(row0 - 1), 1), ls%ctile, alpha=-1.0_dp, beta=1.0_dp)
         else
            call la%gemm_batched(shape, t1, ints%b_ov(1 + no*(row0 - 1), 1), ls%btd, alpha=-1.0_dp, beta=1.0_dp)
         end if
         ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(shape%m, shape%n, shape%k, shape%count)
      end if
      if (present(stab)) then
         call rccsd_steps_close(stab, la, RCCSD_ST_DRESSING, td, ls%flops_dressing - before)
         call rccsd_steps_open(stab, la, RCCSD_ST_LADDER, clock%tl)
      end if
   end subroutine dress_rows

   subroutine ladder_direct(ints, tau, lad, ls, la, fac)
      !! The direct form (module header): per batch of auxiliary functions, GEMM against tau, a pack, GEMM against the
      !! factor. `fac` as in `ladder_pp_run`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, ints%nv)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(in) :: fac(ints%nv*ints%nv, ints%naux)

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, naux, p0, np

      no = ints%no
      nv = ints%nv
      naux = ints%naux
      call kernel_pack_taut(no, nv, tau, ls%taut)
      do p0 = 1, naux, ls%p_batch
         np = min(ls%p_batch, naux - p0 + 1)
         ! Y(a, d ij; P) = sum_c G_P(a,c) taut(c, d ij): G_P is the (v, v) column P of b_vv, taut is shared
         shape = trc_gemm_batch(nv, nv*no*no, nv, np, lda=nv, ldb=nv, ldc=nv, &
                                sa=int(nv, int64)*nv, sb=0_int64, sc=int(nv, int64)*nv*no*no)
         call la%gemm_batched(shape, fac(1, p0), ls%taut, ls%gtau)
         ls%flops_pp = ls%flops_pp + rccsd_steps_gemm_flops(shape%m, shape%n, shape%k, shape%count)
         call kernel_pack_y2(no, nv, np, ls%gtau, ls%gpack)
         ! L(ij a; b) += sum_{d,P} Y2(ij a; d P) b_vv(b, d; P): columns p0.. of b_vv are the matrix (v; d P), ld v
         call la%gemm("N", "T", no*no*nv, nv, nv*np, 1.0_dp, ls%gpack, no*no*nv, fac(1, p0), nv, 1.0_dp, lad%h, no*no*nv)
         ls%flops_pp = ls%flops_pp + rccsd_steps_gemm_flops(no*no*nv, nv, nv*np)
      end do
   end subroutine ladder_direct

   subroutine rccsd_ladder_dressing(ints, amps, inter, lad, ls, la)
      !! Adds D(i,j,a,b) = - sum_cd [sum_k ovvv(k,d,a,c) t1(k,b) + sum_k ovvv(k,c,b,d) t1(k,a)] tau(i,j,c,d) to `lad%h`
      !!
      !! pyscf cc_Wvvvv's einsum('kdac,kb->abcd', ovvv, -t1) and einsum('kcbd,ka->abcd', ovvv, t1), contracted with
      !! tau. Needs tau at the current amplitudes and `amps` on the device (the caller pushes after a host edit). It
      !! ADDS: call it on a zeroed result for D alone, or after `rccsd_ladder_pp` for the total.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la

      call ls%status%clear()
      if (.not. ready(ints, lad, ls)) return
      if (.not. ready_tau(ints, inter, ls)) return
      if (.not. ready_amps(ints, amps, ls)) return
      ! the dressing's packs are one GEMM of b_ov against rows of b_vv on the device, whatever the form and the tile source
      if (.not. ints%vv_check("trc_rccsd_ladder", ls%status)) return
      call ladder_dressing_run(ints, amps, inter%tau, lad, ls, la)
   end subroutine rccsd_ladder_dressing

   subroutine ladder_dressing_run(ints, amps, tau, lad, ls, la)
      !! `rccsd_ladder_dressing` after its checks
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, ints%nv)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la

      integer :: half

      ls%flops_dressing = 0_int64
      do half = 1, 2
         ! the pack of half 1 comes out with its (c,d) pair in the order (d,c): tau is packed to match
         if (half == 1) then
            call kernel_pack_taut_swapped(ints%no, ints%nv, tau, ls%taut)
         else
            call kernel_pack_taut(ints%no, ints%nv, tau, ls%taut)
         end if
         call dressing_half(half, ints, amps, lad, ls, la)
      end do
   end subroutine ladder_dressing_run

   subroutine dressing_half(half, ints, amps, lad, ls, la)
      !! half = 1: D1 (free virtual a is the first of the pair), 2: D2 (b is the second); virtual_batch at a time
      integer, intent(in) :: half
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la

      type(trc_gemm_batch_t) :: shape_z, shape_c
      integer :: no, nv, no2, nv2, nov, v0, nvb

      no = ints%no
      nv = ints%nv
      no2 = no*no
      nv2 = nv*nv
      nov = no*nv
      do v0 = 1, nv, ls%virtual_batch
         nvb = min(ls%virtual_batch, nv - v0 + 1)
         ! pk(k,x,y,w) = sum_P b_ov((k,x),P) b_vv((y,w),P) = (kx|wy) for the batch's w: the rows (y,w) of b_vv are
         ! contiguous because w is its SLOW index there. Half 2 reads it as (kc|bd) at (k,c,d,b); half 1 as
         ! (kd|ac) at (k,d,c,a), the pair in the order (d,c), against the tau packed to match
         call la%gemm("N", "T", nov, nv*nvb, ints%naux, 1.0_dp, ints%b_ov, nov, ints%b_vv(1 + nv*(v0 - 1), 1), nv2, &
                      0.0_dp, ls%ovpack, nov)
         ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(nov, nv*nvb, ints%naux)
         ! Z(k; ij) = sum_cd pk(k; cd) taut(cd; ij), one item per virtual, taut shared
         shape_z = trc_gemm_batch(no, no2, nv2, nvb, lda=no, ldb=nv2, ldc=no, &
                                  sa=int(no, int64)*nv2, sb=0_int64, sc=int(no, int64)*no2)
         call la%gemm_batched(shape_z, ls%ovpack, ls%taut, ls%zmat)
         ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(shape_z%m, shape_z%n, shape_z%k, shape_z%count)
         ! cmat(ij; x) = sum_k Z(k; ij) t1(k,x), t1 shared
         shape_c = trc_gemm_batch(no2, nv, no, nvb, transa="T", lda=no, ldb=no, ldc=no2, &
                                  sa=int(no, int64)*no2, sb=0_int64, sc=int(no2, int64)*nv)
         call la%gemm_batched(shape_c, ls%zmat, amps%t1, ls%cmat)
         ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(shape_c%m, shape_c%n, shape_c%k, shape_c%count)
         if (half == 1) then
            call kernel_sub_z1(no, nv, v0, nvb, ls%cmat, lad%h)
         else
            call kernel_sub_z2(no, nv, v0, nvb, ls%cmat, lad%h)
         end if
      end do
   end subroutine dressing_half

   subroutine rccsd_ladder_build(ints, amps, inter, lad, ls, la, stab, tau_symmetric)
      !! L + D = sum_cd Wvvvv(a,b,c,d) tau(i,j,c,d) in `lad%h`, overwriting it (pyscf rccsd.update_amps's
      !! einsum('abcd,ijcd->ijab', Wvvvv, tau)). Every check is made before the first write, so a refusal changes nothing.
      !! With `stab` the undressed ladder and the dressing are two steps of that table (RCCSD_ST_LADDER and
      !! RCCSD_ST_DRESSING), each with its counted flops; the half form's dressed build puts its passes in the ladder
      !! step and the dressing GEMMs of its tiles of bt (`dress_rows`), with the t1 t1 ovov correction, in the dressing
      !! step. `tau_symmetric` as for
      !! `rccsd_ladder_pp`; the dressing is exact for any tau.
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(in), optional :: tau_symmetric

      logical :: sym

      sym = .false.
      if (present(tau_symmetric)) sym = tau_symmetric
      call ls%status%clear()
      if (.not. ready(ints, lad, ls)) return
      if (.not. ready_tau(ints, inter, ls)) return
      if (.not. ready_amps(ints, amps, ls)) return
      call ladder_build_run(ints, amps, inter%tau, lad, ls, la, sym, stab)
   end subroutine rccsd_ladder_build

   subroutine ladder_build_run(ints, amps, tau, lad, ls, la, tau_symmetric, stab)
      !! `rccsd_ladder_build` after its checks
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, ints%nv)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in) :: tau_symmetric
      type(step_table_t), intent(inout), optional :: stab

      type(timer_type) :: tc

      if (ls%form == RCCSD_LADDER_HALF) then
         call ladder_build_dressed(ints, amps, tau, lad, ls, la, tau_symmetric, stab)
      else
         call rccsd_steps_open(stab, la, RCCSD_ST_LADDER, tc)
         call ladder_pp_run(ints, tau, lad, ls, la, tau_symmetric)
         ! The tallies of the GEMMs actually called, not the formulas: the table then stays right when the
         ! GEMMs change (the check compares the tallies with the formulas).
         call rccsd_steps_close(stab, la, RCCSD_ST_LADDER, tc, ls%flops_pp)
         call rccsd_steps_open(stab, la, RCCSD_ST_DRESSING, tc)
         call ladder_dressing_run(ints, amps, tau, lad, ls, la)
         call rccsd_steps_close(stab, la, RCCSD_ST_DRESSING, tc, ls%flops_dressing)
      end if
   end subroutine ladder_build_run

   subroutine rccsd_ladder_tensor(ints, t, lad, ls, la, amps, tau_symmetric)
      !! The ladder of an arbitrary o^2 v^2 tensor, overwriting `lad%h` (module header, ANY TENSOR):
      !! sum_cd (ac|bd) t(i,j,c,d), or with `amps` sum_cd Wvvvv(a,b,c,d) t(i,j,c,d), dressed by amps%t1.
      !!
      !! `t(i,j,a,b)` must be present on the device and current there, as must `amps` when given. Pass a whole
      !! array or a contiguous part of one: for anything else the compiler passes an unmapped temporary. It must not
      !! be `lad%h`: the routine zeroes `lad%h` before it reads t, and nothing checks this. `tau_symmetric`
      !! (default false) takes the half form's one-contraction path, which gives the ladder of
      !! (t(i,j,c,d) + t(j,i,d,c))/2, so set it only when t(j,i,d,c) = t(i,j,c,d); t itself is not checked. It is
      !! refused unless `ls%form` is RCCSD_LADDER_HALF (module header, ANY TENSOR). The whole ladder only: a scratch
      !! cut to a rank's share is refused.
      type(trc_rccsd_ints_t), intent(inout) :: ints
      real(dp), intent(in), contiguous :: t(:, :, :, :)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_amps_t), intent(in), optional :: amps
      logical, intent(in), optional :: tau_symmetric

      logical :: sym

      sym = .false.
      if (present(tau_symmetric)) sym = tau_symmetric
      call ls%status%clear()
      if (.not. ready_tensor(ints, shape(t), lad, ls, sym)) return
      if (present(amps)) then
         if (.not. ready_amps(ints, amps, ls)) return
         call ladder_build_run(ints, amps, t, lad, ls, la, sym)
      else
         call ladder_pp_run(ints, t, lad, ls, la, sym)
      end if
   end subroutine rccsd_ladder_tensor

   subroutine rccsd_ladder_transposed(ints, t, amps, lad, ls, la, tau_symmetric)
      !! The ladder of an arbitrary o^2 v^2 tensor with the TRANSPOSED t1 dressing, overwriting `lad%h` (module
      !! header, TRANSPOSED DRESSING):
      !!     R(i,j,a,b) = sum_cd sum_P bT(a,c;P) bT(b,d;P) t(i,j,c,d),   bT(a,c;P) = b_vv(a,c;P) - sum_k b_ov(k,a;P) t1(k,c)
      !!
      !! What the CCSD Lambda equations contract with l2. NOT `rccsd_ladder_tensor` with `amps`, which dresses the
      !! other index of each factor and subtracts nothing of this. `t`, `amps`, `lad%h` and `tau_symmetric` as for
      !! `rccsd_ladder_tensor`; every form. bt goes into `ls%bt`, which no plan holds: it is allocated at the first call
      !! (v^2 naux doubles, refused when it does not fit) and kept. The half form gathers its tiles from it
      !! (`ladder_half`'s `fac`).
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in), contiguous :: t(:, :, :, :)
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in), optional :: tau_symmetric

      type(trc_gemm_batch_t) :: per_p
      integer :: no, nv, naux, nv2
      logical :: sym

      sym = .false.
      if (present(tau_symmetric)) sym = tau_symmetric
      call ls%status%clear()
      if (.not. ready_tensor(ints, shape(t), lad, ls, sym)) return
      if (.not. ready_amps(ints, amps, ls)) return
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      nv2 = nv*nv
      call rccsd_ladder_reserve_bt(ints, ls)
      if (ls%status%has_error()) return
      ! bT(:,:,P) = b_vv(:,:,P) - B_P^T t1 with B_P(k,a) = b_ov(k,a;P), one item per P, t1 shared
      call kernel_copy(int(nv2, int64)*naux, ints%b_vv, ls%bt)
      per_p = trc_gemm_batch(nv, nv, no, naux, lda=no, ldb=no, ldc=nv, sa=int(no, int64)*nv, sb=0_int64, &
                             sc=int(nv2, int64), transa="T", transb="N")
      call la%gemm_batched(per_p, ints%b_ov, amps%t1, ls%bt, -1.0_dp, 1.0_dp)
      ls%flops_dressing = rccsd_steps_gemm_flops(per_p%m, per_p%n, per_p%k, per_p%count)
      call ladder_pp_run(ints, t, lad, ls, la, sym, ls%bt)
   end subroutine rccsd_ladder_transposed

   subroutine rccsd_ladder_reserve_bt(ints, ls)
      !! Allocates `ls%bt` (v^2 naux doubles, host and device), which no plan holds (the half form dresses tiles of (vv|P)
      !! and never forms the whole factor). A caller that sizes other arrays from the free device memory calls it
      !! first, so that the factor is in the count and a refusal comes with the setup (`ls%status`). Idempotent. Refused
      !! when the plan streams (vv|P) from the host (`vv_source`): the factor is formed from the device's whole b_vv.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_lscratch_t), intent(inout) :: ls

      integer(int64) :: need

      call ls%status%clear()
      if (allocated(ls%bt)) return
      if (.not. ints%vv_check("trc_rccsd_ladder", ls%status)) return
      if (ls%vv_source == RCCSD_VV_HOST) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the transposed ladder forms its dressed factor from (vv|P) "// &
                            "whole on the device; this scratch streams it from the host")
         return
      end if
      need = 8_int64*int(ints%nv, int64)*ints%nv*ints%naux
      if (.not. device_memory_fits(ls%status, "trc_rccsd_ladder: the dressed factor of the transposed ladder (v "// &
                                   to_string(ints%nv)//", naux "//to_string(ints%naux)//")", need)) return
      allocate (ls%bt(int(ints%nv, int64)*ints%nv*ints%naux))
      !$acc enter data create(ls%bt)
      ls%bytes = ls%bytes + need
   end subroutine rccsd_ladder_reserve_bt

   function ready_tensor(ints, extent, lad, ls, tau_symmetric) result(ok)
      !! `ready`, and what a call on a caller's tensor of shape `extent` needs besides; else `ls%status` says what
      type(trc_rccsd_ints_t), intent(in) :: ints
      integer, intent(in) :: extent(4)
      type(trc_rccsd_ladder_t), intent(in) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      logical, intent(in) :: tau_symmetric
      logical :: ok

      ok = .false.
      if (.not. ready(ints, lad, ls)) return
      if (any(extent /= [ints%no, ints%no, ints%nv, ints%nv])) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the tensor does not have the shape (no, no, nv, nv)")
         return
      end if
      if (ls%d_lo /= 1 .or. ls%d_hi /= ints%nv) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the ladder of a tensor takes no share of the d range")
         return
      end if
      if (tau_symmetric .and. ls%form /= RCCSD_LADDER_HALF) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: tau_symmetric on a tensor needs the half form")
         return
      end if
      ok = .true.
   end function ready_tensor

   subroutine rccsd_ladder_partial(ints, amps, inter, lad, ls, la, stab, tau_symmetric)
      !! The first half of the dressed half-form build, for a RANK'S SHARE of the ladder (module header, SHARES): the
      !! passes over d = ls%d_lo..ls%d_hi on tiles of the dressed factor bt (formed as the passes take them), finished by the
      !! symmetrising kernel, into
      !! `lad%h` (overwritten). That is sum over the share's d of Wt tau, linear in the d range, so the partial arrays of
      !! the ranks add up to the whole ladder of the half form on bt. The t1 t1 ovov correction is NOT in it:
      !! `rccsd_ladder_correct` subtracts it once, from the sum. Needs the half form. Steps and flops as `rccsd_ladder_build`.
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(in) :: tau_symmetric

      call ls%status%clear()
      if (.not. ready(ints, lad, ls)) return
      if (.not. ready_tau(ints, inter, ls)) return
      if (.not. ready_amps(ints, amps, ls)) return
      if (ls%form /= RCCSD_LADDER_HALF) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: a share of the ladder needs the half form")
         return
      end if
      call dressed_partial(ints, amps, inter%tau, lad, ls, la, tau_symmetric, stab)
   end subroutine rccsd_ladder_partial

   pure function rccsd_ladder_y_part_flops(no, nv, ncol) result(flops)
      !! Flops of the partial Y over `ncol` virtuals d: (o o, o o, v ncol)
      integer, intent(in) :: no, nv, ncol
      integer(int64) :: flops

      flops = 0_int64
      if (ncol > 0) flops = rccsd_steps_gemm_flops(no*no, no*no, nv*ncol)
   end function rccsd_ladder_y_part_flops

   subroutine rccsd_ladder_y_part(ints, inter, lad, ls, la, slab, stab)
      !! The Y of the t1 t1 correction, Y(ij; k,l) = sum_cd tau(i,j,c,d) ovov(k,c,l,d), summed over the virtuals d of
      !! `slab` ALONE into `ls%ymat` (the GEMM of `dressed_correction`, K = v count per run of consecutive virtuals; a
      !! whole slab is the one GEMM). The ranks' sums of it are the whole Y: the caller adds them (an allreduce) and
      !! sets `ls%y_given`, after which `rccsd_ladder_correct` computes G and X from it. Needs tau of the amplitudes
      !! and works on any rank that holds the half form's scratch (`ls`), the first rank or not; an empty slab gives zeros.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      type(trc_rccsd_dslab_t), intent(in) :: slab
      type(step_table_t), intent(inout), optional :: stab

      type(timer_type) :: tc
      integer :: no, nv, no2, nrun, k
      integer :: vfirst(2), vcount(2), col0(2)

      call ls%status%clear()
      if (.not. ready(ints, lad, ls)) return
      if (.not. ready_tau(ints, inter, ls)) return
      if (ls%form /= RCCSD_LADDER_HALF) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the partial Y needs the half form")
         return
      end if
      no = ints%no
      nv = ints%nv
      no2 = no*no
      call rccsd_steps_open(stab, la, RCCSD_ST_DRESSING, tc)
      call slab%merged(nrun, vfirst, vcount, col0)
      if (nrun == 0) call kernel_zero(no2*no2, ls%ymat)
      do k = 1, nrun
         ! tau(ij; c,d) and ovovp(kl; c,d) have d as their slow index: a run of d is a contiguous range of K. The owned
         ! scratch packs ovovp over the own columns only: the run starts at its slab column, not its virtual
         call la%gemm("N", "T", no2, no2, nv*vcount(k), 1.0_dp, &
                      inter%tau(1, 1, 1, merge(col0(k) + 1, vfirst(k), inter%own)), no2, &
                      ls%ovovp(1 + no2*nv*merge(col0(k), vfirst(k) - 1, ls%owned_ncol >= 0)), no2, &
                      merge(0.0_dp, 1.0_dp, k == 1), ls%ymat, no2)
      end do
      call rccsd_steps_close(stab, la, RCCSD_ST_DRESSING, tc, rccsd_ladder_y_part_flops(no, nv, slab%ncol))
   end subroutine rccsd_ladder_y_part

   subroutine rccsd_ladder_correct(ints, amps, inter, lad, ls, la, stab, tau_symmetric)
      !! The second half of the dressed build: subtracts the t1 t1 ovov correction from the summed ladder in `lad%h`
      !! (it uses only tau and t1, so it is done once, on the rank that holds the sum). Needs
      !! `rccsd_ladder_partial` of the same amplitudes (it leaves bt's flops in `ls%flops_dressing`, recorded
      !! by `dressed_partial`; only the correction's are recorded here).
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(in) :: tau_symmetric

      call ls%status%clear()
      if (.not. ready(ints, lad, ls)) return
      if (.not. ready_tau(ints, inter, ls)) return
      if (.not. ready_amps(ints, amps, ls)) return
      if (ls%form /= RCCSD_LADDER_HALF) then
         call ls%status%set(ERROR_VALIDATION, "trc_rccsd_ladder: the dressed correction needs the half form")
         return
      end if
      call dressed_correction(ints, amps, inter%tau, lad, ls, la, tau_symmetric, stab)
   end subroutine rccsd_ladder_correct

   subroutine ladder_build_dressed(ints, amps, tau, lad, ls, la, tau_symmetric, stab)
      !! L + D by the half form on the dressed factor (module header, DRESSED BUILD): the half form's passes on bt
      !! give sum_cd Wt tau, then the t1 t1 ovov part of Wt, which Wvvvv does not have, is subtracted
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, ints%nv)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in) :: tau_symmetric
      type(step_table_t), intent(inout), optional :: stab

      call dressed_partial(ints, amps, tau, lad, ls, la, tau_symmetric, stab)
      call dressed_correction(ints, amps, tau, lad, ls, la, tau_symmetric, stab)
   end subroutine ladder_build_dressed

   subroutine dressed_partial(ints, amps, tau, lad, ls, la, tau_symmetric, stab)
      !! The passes of the share `ls%d_lo..ls%d_hi` into `lad%h` (the whole range in a one-rank run), on tiles of bt dressed as
      !! they are taken
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, ints%nv)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in) :: tau_symmetric
      type(step_table_t), intent(inout), optional :: stab

      integer :: no, nv, no2, nv2

      ls%flops_pp = 0_int64
      ls%flops_dressing = 0_int64
      no = ints%no
      nv = ints%nv
      no2 = no*no
      nv2 = nv*nv
      ! bt(a; c,P) = b_vv(a; c,P) - sum_k t1(k,a) b_ov(k; c,P) is formed a tile at a time inside the passes (`fill_rows`):
      ! `ladder_half` times the passes as the ladder step and each dressing as the dressing step, with its flops, which
      ! `ls%flops_dressing` also keeps for `dressed_correction` (its own are added to them). A rank whose share is empty
      ! runs no pass and forms no bt; a follower, which never calls `dressed_correction`, has its bt in its tally.
      call kernel_zero(no2*nv2, lad%h)
      ls%tau_symmetric = tau_symmetric
      call ladder_half(ints, tau, lad, ls, la, amps%t1, stab)
   end subroutine dressed_partial

   subroutine dressed_correction(ints, amps, tau, lad, ls, la, tau_symmetric, stab)
      !! Y, G and X of the module header, subtracted from `lad%h`
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(in) :: tau(ints%no, ints%no, ints%nv, ints%nv)
      type(trc_rccsd_ladder_t), intent(inout) :: lad
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      type(trc_linalg_t), intent(in) :: la
      logical, intent(in) :: tau_symmetric
      type(step_table_t), intent(inout), optional :: stab

      type(trc_gemm_batch_t) :: shape
      type(timer_type) :: tc
      integer :: no, nv, no2, nv2
      integer(int64) :: flops_bt

      no = ints%no
      nv = ints%nv
      no2 = no*no
      nv2 = nv*nv
      flops_bt = ls%flops_dressing   ! bt's, recorded by `dressed_partial`: not twice
      call rccsd_steps_open(stab, la, RCCSD_ST_DRESSING, tc)
      ! Y(ij; k,l) = sum_cd tau(ij; cd) ovov(k,c,l,d); G(ij,k; b) = sum_l Y(ij,k; l) t1(l,b);
      ! X(ij; a, b) = sum_k G(ij; k, b) t1(k, a), one item per b, into taut (free once the passes are done)
      if (ls%y_given) then
         ls%y_given = .false.
      else
         call la%gemm("N", "T", no2, no2, nv2, 1.0_dp, tau, no2, ls%ovovp, no2, 0.0_dp, ls%ymat, no2)
         ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(no2, no2, nv2)
      end if
      call la%gemm("N", "N", no2*no, nv, no, 1.0_dp, ls%ymat, no2*no, amps%t1, no, 0.0_dp, ls%gmat, no2*no)
      ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(no2*no, nv, no)
      shape = trc_gemm_batch(no2, nv, no, nv, lda=no2, ldb=no, ldc=no2, &
                             sa=int(no2, int64)*no, sb=0_int64, sc=int(no2, int64)*nv)
      call la%gemm_batched(shape, ls%gmat, amps%t1, ls%taut)
      ls%flops_dressing = ls%flops_dressing + rccsd_steps_gemm_flops(shape%m, shape%n, shape%k, shape%count)
      if (tau_symmetric) then
         call kernel_sub_xsym(no, nv, ls%taut, lad%h)
      else
         call kernel_sub_x(no2*nv2, ls%taut, lad%h)
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_DRESSING, tc, ls%flops_dressing - flops_bt)
   end subroutine dressed_correction

   ! ---------------------------------------------------------------------
   ! the kernels. Each takes its arrays as explicit-shape dummies and runs one
   ! `do concurrent` over ONE flattened index, whose body calls an item routine
   ! of this module. No `x%name` appears in any of them.
   ! ---------------------------------------------------------------------
   subroutine kernel_zero(n, h)
      !! h = 0
      integer, intent(in) :: n
      real(dp), intent(out) :: h(n)
      integer :: t

      do concurrent(t=1:n)
         h(t) = 0.0_dp
      end do
   end subroutine kernel_zero

   subroutine kernel_gather_rows(nv, nrow, row0, naux, b_vv, tile)
      !! tile(a + nv (r-1), P) = b_vv(a + nv (row0+r-2), P): the rows row0..row0+nrow-1 of (vv|P) packed tight
      integer, intent(in) :: nv, nrow, row0, naux
      real(dp), intent(in) :: b_vv(nv*nv, naux)
      real(dp), intent(out) :: tile(nv*nrow*naux)
      integer :: t

      do concurrent(t=1:nv*nrow*naux)
         tile(t) = gather_rows_item(TRC_DC_INDEX(t), nv, nrow, row0, naux, b_vv)
      end do
   end subroutine kernel_gather_rows

   subroutine kernel_pack_taut(no, nv, tau, taut)
      !! taut(c,d,ij) = tau(i,j,c,d), ij = i + o (j-1)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: tau(no, no, nv, nv)
      real(dp), intent(out) :: taut(nv*nv*no*no)
      integer :: t

      do concurrent(t=1:nv*nv*no*no)
         taut(t) = taut_item(TRC_DC_INDEX(t), no, nv, tau)
      end do
   end subroutine kernel_pack_taut

   subroutine kernel_half_resort(nv, nct, nd, c0, d0, c1, ncol, cbuf, w2)
      !! w2(a,b,col(c,d)) = w_cd cbuf(a,c',b,d') for c >= d (w_cd = 1/2 on c = d, else 1); the rows c < d are skipped.
      !! The tile is c = c0..c1 (nct rows), d = d0..d0+nd-1
      integer, intent(in) :: nv, nct, nd, c0, d0, c1, ncol
      real(dp), intent(in) :: cbuf(nv*nct*nv*nd)
      real(dp), intent(out) :: w2(nv*nv*ncol)
      integer :: t, dest

      do concurrent(t=1:nv*nct*nv*nd) local(dest)
         dest = resort_dest(TRC_DC_INDEX(t), nv, nct, c0, d0, c1)
         if (dest > 0) w2(dest) = cbuf(t)
         if (dest < 0) w2(-dest) = 0.5_dp*cbuf(t)
      end do
   end subroutine kernel_half_resort

   subroutine kernel_half_gather(no, nv, nct, nd, c0, d0, c1, ncol, mode, tau, taus)
      !! taus(ij,col(c,d)) = tau(i,j,c,d), tau(i,j,d,c) or (tau(i,j,c,d) + tau(j,i,d,c))/2 by `mode`, for c >= d
      !! on the tile c = c0..c1 (nct rows), d = d0..d0+nd-1
      integer, intent(in) :: no, nv, nct, nd, c0, d0, c1, ncol, mode
      real(dp), intent(in) :: tau(no, no, nv, nv)
      real(dp), intent(out) :: taus(no*no*ncol)
      integer :: t, dest

      do concurrent(t=1:no*no*nct*nd) local(dest)
         dest = gather_dest(TRC_DC_INDEX(t), no, nct, c0, d0, c1)
         if (dest > 0) taus(dest) = gather_value(TRC_DC_INDEX(t), no, nv, nct, c0, d0, mode, tau)
      end do
   end subroutine kernel_half_gather

   subroutine kernel_owned_bown(nv, ncol, naux, rows, bown)
      !! bown(bl + ncol (d-1), P) = rows(d + v (bl-1), P) = b_vv(d,b;P) = b_vv(b,d;P) for the own column bl
      integer, intent(in) :: nv, ncol, naux
      real(dp), intent(in) :: rows(nv*ncol*naux)
      real(dp), intent(out) :: bown(ncol*nv*naux)
      integer(int64) :: t

      do concurrent(t=1:int(ncol, int64)*nv*naux)
         bown(t) = rows(owned_bown_src(TRC_DC_INDEX(t), nv, ncol))
      end do
   end subroutine kernel_owned_bown

   subroutine kernel_owned_resort(nv, nown, nct, nd, c0, d0, c1, ncol, cbuf, w2)
      !! w2(a,bl,col(c,d)) = w_cd cbuf(a,c',bl,d') for c >= d (w_cd = 1/2 on c = d); the rows c < d are skipped
      integer, intent(in) :: nv, nown, nct, nd, c0, d0, c1, ncol
      real(dp), intent(in) :: cbuf(nv*nct*nown*nd)
      real(dp), intent(out) :: w2(nv*nown*ncol)
      integer :: t, dest

      do concurrent(t=1:nv*nct*nown*nd) local(dest)
         dest = owned_resort_dest(TRC_DC_INDEX(t), nv, nct, nown, c0, d0, c1)
         if (dest > 0) w2(dest) = cbuf(t)
         if (dest < 0) w2(-dest) = 0.5_dp*cbuf(t)
      end do
   end subroutine kernel_owned_resort

   subroutine kernel_owned_gather(no, nv, nct, nd, c0, d0, c1, ncol, pc0, npan, panel, taus)
      !! taus(ij,col(c,d)) = tau(i,j,c,d) read as tau(j,i,d,c) = panel(j,i,d,c-pc0+1), for c >= d on the tile c = c0..c1
      integer, intent(in) :: no, nv, nct, nd, c0, d0, c1, ncol, pc0, npan
      real(dp), intent(in) :: panel(no, no, nv, npan)
      real(dp), intent(out) :: taus(no*no*ncol)
      integer :: t, dest

      do concurrent(t=1:no*no*nct*nd) local(dest)
         dest = gather_dest(TRC_DC_INDEX(t), no, nct, c0, d0, c1)
         if (dest > 0) taus(dest) = owned_gather_value(TRC_DC_INDEX(t), no, nv, nct, c0, d0, pc0, panel)
      end do
   end subroutine kernel_owned_gather

   subroutine kernel_half_sym(no, nv, nacc, h)
      !! h(i,j,a,b) = nacc(i,j,a,b) + nacc(j,i,b,a)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: nacc(no*no*nv*nv)
      real(dp), intent(out) :: h(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         h(t) = nacc(t) + nacc(swap_pair(TRC_DC_INDEX(t), no, nv))
      end do
   end subroutine kernel_half_sym

   subroutine kernel_half_general(no, nv, nprime, h)
      !! h(i,j,a,b) += nprime(i,j,b,a)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: nprime(no*no*nv*nv)
      real(dp), intent(inout) :: h(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         h(t) = h(t) + nprime(swap_ab(TRC_DC_INDEX(t), no, nv))
      end do
   end subroutine kernel_half_general

   subroutine kernel_copy(n, x, y)
      !! y = x. 64-bit count: v^2 naux can pass 2^31-1 while every o^2 v^2 array is still in range
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: y(n)
      integer(int64) :: t

      do concurrent(t=1_int64:n)
         y(t) = x(t)
      end do
   end subroutine kernel_copy

   subroutine kernel_pack_ovov(no, nv, ovov, ovovp)
      !! ovovp(k,l,c,d) = ovov(k,c,l,d)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp), intent(out) :: ovovp(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         ovovp(t) = ovovp_item(TRC_DC_INDEX(t), no, nv, ovov)
      end do
   end subroutine kernel_pack_ovov

   subroutine kernel_pack_ovov_own(no, nv, ncol, first1, count1, first2, nvc, ovov, ovovp)
      !! ovovp(k,l,c,dl) = ovov(k,c,l,d) for the own columns dl = 1 .. ncol, d the virtual of the slab column dl (the first
      !! block's, then the second's): `kernel_pack_ovov` over those d only
      integer, intent(in) :: no, nv, ncol, first1, count1, first2, nvc
      real(dp), intent(in) :: ovov(no, nv, no, nvc)
      real(dp), intent(out) :: ovovp(int(no, int64)*no*nv*ncol)
      integer(int64) :: t

      do concurrent(t=1:int(no, int64)*no*nv*ncol)
         ovovp(t) = ovovp_own_item(TRC_DC_INDEX(t), no, nv, first1, count1, first2, ovov)
      end do
   end subroutine kernel_pack_ovov_own

   subroutine kernel_sub_x(n, x, h)
      !! h -= x
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: h(n)
      integer :: t

      do concurrent(t=1:n)
         h(t) = h(t) - x(t)
      end do
   end subroutine kernel_sub_x

   subroutine kernel_sub_xsym(no, nv, x, h)
      !! h(i,j,a,b) -= (x(i,j,a,b) + x(j,i,b,a))/2: the correction of the symmetrised tau, which is what the symmetric
      !! path's passes contract
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: x(no*no*nv*nv)
      real(dp), intent(inout) :: h(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         h(t) = h(t) - 0.5_dp*(x(t) + x(swap_pair(TRC_DC_INDEX(t), no, nv)))
      end do
   end subroutine kernel_sub_xsym

   subroutine kernel_pack_y2(no, nv, np, y, y2)
      !! y2(ij,a,d,P) = y(a,d,ij,P)
      integer, intent(in) :: no, nv, np
      real(dp), intent(in) :: y(nv*nv*no*no*np)
      real(dp), intent(out) :: y2(no*no*nv*nv*np)
      integer :: t

      do concurrent(t=1:no*no*nv*nv*np)
         y2(t) = y2_item(TRC_DC_INDEX(t), no, nv, np, y)
      end do
   end subroutine kernel_pack_y2

   subroutine kernel_pack_taut_swapped(no, nv, tau, taut)
      !! taut(x,y,ij) = tau(i,j,y,x), ij = i + o (j-1): the pair in the order of the dressing's half-1 pack
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: tau(no, no, nv, nv)
      real(dp), intent(out) :: taut(nv*nv*no*no)
      integer :: t

      do concurrent(t=1:nv*nv*no*no)
         taut(t) = taut_swapped_item(TRC_DC_INDEX(t), no, nv, tau)
      end do
   end subroutine kernel_pack_taut_swapped

   subroutine kernel_sub_z1(no, nv, v0, nvb, cmat, h)
      !! h(i,j,a,b) -= cmat(ij; b, al), a = v0 + al - 1
      integer, intent(in) :: no, nv, v0, nvb
      real(dp), intent(in) :: cmat(no*no*nv*nvb)
      real(dp), intent(inout) :: h(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nvb)
         h(sub_z1_dest(TRC_DC_INDEX(t), no, nv, v0)) = h(sub_z1_dest(TRC_DC_INDEX(t), no, nv, v0)) - cmat(t)
      end do
   end subroutine kernel_sub_z1

   subroutine kernel_sub_z2(no, nv, v0, nvb, cmat, h)
      !! h(i,j,a,b) -= cmat(ij; a, bl), b = v0 + bl - 1
      integer, intent(in) :: no, nv, v0, nvb
      real(dp), intent(in) :: cmat(no*no*nv*nvb)
      real(dp), intent(inout) :: h(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nvb)
         h(sub_z2_dest(TRC_DC_INDEX(t), no, nv, v0)) = h(sub_z2_dest(TRC_DC_INDEX(t), no, nv, v0)) - cmat(t)
      end do
   end subroutine kernel_sub_z2

   ! ---------------------------------------------------------------------
   ! the item routines: pure, `routine seq`, explicit-shape dummies, no
   ! arrays of their own. A flat 1-based index t is the position in the
   ! array that is written (or, for the scatters, read), first index fastest.
   ! A call in a `do concurrent` body passes the loop index through the TRC_DC_INDEX macro:
   ! see inc/trc_dc_index.inc (an ifx miscompilation of the plain variable).
   ! ---------------------------------------------------------------------
   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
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

   pure function gather_rows_item(t, nv, nrow, row0, naux, b_vv) result(v)
      !! Position t of the packed (nv nrow, naux) rows of b_vv that start at the virtual row0
      !$acc routine seq
      integer, intent(in) :: t, nv, nrow, row0, naux
      real(dp), intent(in) :: b_vv(nv*nv, naux)
      real(dp) :: v
      integer :: x, p

      x = mod(t - 1, nv*nrow)
      p = (t - 1)/(nv*nrow) + 1
      v = b_vv(x + 1 + nv*(row0 - 1), p)
   end function gather_rows_item

   pure function taut_item(t, no, nv, tau) result(v)
      !! taut(c,d,ij) = tau(i,j,c,d), position t of (nv, nv, no, no)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: tau(no, no, nv, nv)
      real(dp) :: v
      integer :: c, d, i, j

      call split4(t, nv, nv, no, c, d, i, j)
      v = tau(i, j, c, d)
   end function taut_item

   pure function half_col(c, d, c0, c1, d0) result(col)
      !! Column of (c,d), c >= d, in the tile c0..c1 of a half-form pass from d0 (c0 >= d0): the blocks of d0..d-1
      !! (c1 - c0 + 1 columns each while d'' < c0, c1 - d'' + 1 after), then c - max(c0, d) + 1
      !$acc routine seq
      integer, intent(in) :: c, d, c0, c1, d0
      integer :: col
      integer :: k1, k2

      k1 = min(d, c0) - d0
      k2 = max(0, d - c0)
      col = (k1 + k2)*(c1 - c0 + 1) - (k2*(k2 - 1))/2 + (c - max(c0, d)) + 1
   end function half_col

   pure function resort_dest(t, nv, nct, c0, d0, c1) result(dest)
      !! Position in w2(nv, nv, ncol) of cbuf position t of (nv[a], nct[c - c0 + 1], nv[b], nd[d - d0 + 1]); 0 for
      !! c < d, negated for c = d (the columns of weight 1/2)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: nv, nct, c0, d0, c1
      integer :: dest
      integer :: a, cp, b, dq, c, d

      call split4(t, nv, nct, nv, a, cp, b, dq)
      c = c0 + cp - 1
      d = d0 + dq - 1
      dest = 0
      if (c < d) return
      dest = a + nv*(b - 1) + nv*nv*(half_col(c, d, c0, c1, d0) - 1)
      if (c == d) dest = -dest
   end function resort_dest

   pure function gather_dest(t, no, nct, c0, d0, c1) result(dest)
      !! Position in taus(no*no, ncol) of position t of (no[i], no[j], nct[c - c0 + 1], nd[d - d0 + 1]); 0 for c < d
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nct, c0, d0, c1
      integer :: dest
      integer :: i, j, cp, dq, c, d

      call split4(t, no, no, nct, i, j, cp, dq)
      c = c0 + cp - 1
      d = d0 + dq - 1
      dest = 0
      if (c < d) return
      dest = i + no*(j - 1) + no*no*(half_col(c, d, c0, c1, d0) - 1)
   end function gather_dest

   pure function gather_value(t, no, nv, nct, c0, d0, mode, tau) result(v)
      !! The tau value `kernel_half_gather` stores for position t of (no[i], no[j], nct[c - c0 + 1], nd[d - d0 + 1])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, nct, c0, d0, mode
      real(dp), intent(in) :: tau(no, no, nv, nv)
      real(dp) :: v
      integer :: i, j, cp, dq, c, d

      call split4(t, no, no, nct, i, j, cp, dq)
      c = c0 + cp - 1
      d = d0 + dq - 1
      if (mode == HALF_TAU_CD) then
         v = tau(i, j, c, d)
      else if (mode == HALF_TAU_DC) then
         v = tau(i, j, d, c)
      else
         v = 0.5_dp*(tau(i, j, c, d) + tau(j, i, d, c))
      end if
   end function gather_value

   pure function owned_bown_src(t, nv, ncol) result(p)
      !! Position in rows(d + v (bl-1), P) of position t of bown(bl + ncol (d-1) + ncol v (P-1))
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: nv, ncol
      integer(int64) :: p
      integer(int64) :: q, pp
      integer :: bl, d

      q = t - 1
      bl = int(mod(q, int(ncol, int64))) + 1
      q = q/ncol
      d = int(mod(q, int(nv, int64))) + 1
      pp = q/nv
      p = d + int(nv, int64)*(bl - 1) + int(nv, int64)*ncol*pp
   end function owned_bown_src

   pure function owned_resort_dest(t, nv, nct, nown, c0, d0, c1) result(dest)
      !! Position in w2(nv, nown, ncol) of cbuf position t of (nv[a], nct[c - c0 + 1], nown[bl], nd[d - d0 + 1]); 0 for c < d,
      !! negated for c = d (the columns of weight 1/2)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: nv, nct, nown, c0, d0, c1
      integer :: dest
      integer :: a, cp, bl, dq, c, d

      call split4(t, nv, nct, nown, a, cp, bl, dq)
      c = c0 + cp - 1
      d = d0 + dq - 1
      dest = 0
      if (c < d) return
      dest = a + nv*(bl - 1) + nv*nown*(half_col(c, d, c0, c1, d0) - 1)
      if (c == d) dest = -dest
   end function owned_resort_dest

   pure function owned_gather_value(t, no, nv, nct, c0, d0, pc0, panel) result(v)
      !! tau(j,i,d,c) = panel(j,i,d,c - pc0 + 1) for position t of (no[i], no[j], nct[c - c0 + 1], nd[d - d0 + 1])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, nct, c0, d0, pc0
      real(dp), intent(in) :: panel(no, no, nv, *)
      real(dp) :: v
      integer :: i, j, cp, dq, c, d

      call split4(t, no, no, nct, i, j, cp, dq)
      c = c0 + cp - 1
      d = d0 + dq - 1
      v = panel(j, i, d, c - pc0 + 1)
   end function owned_gather_value

   pure function ovovp_item(t, no, nv, ovov) result(v)
      !! ovov(k,c,l,d) at position t of (no[k], no[l], nv[c], nv[d])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp) :: v
      integer :: k, l, c, d

      call split4(t, no, no, nv, k, l, c, d)
      v = ovov(k, c, l, d)
   end function ovovp_item

   pure function ovovp_own_item(t, no, nv, first1, count1, first2, ovov) result(v)
      !! ovov(k,c,l,d) at position t of (no[k], no[l], nv[c], ncol[own d]), d the virtual of slab column dl
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv, first1, count1, first2
      real(dp), intent(in) :: ovov(no, nv, no, *)
      real(dp) :: v
      integer(int64) :: r
      integer :: k, l, c, dl, d

      r = t - 1
      k = int(mod(r, int(no, int64))) + 1
      r = r/no
      l = int(mod(r, int(no, int64))) + 1
      r = r/no
      c = int(mod(r, int(nv, int64))) + 1
      dl = int(r/nv) + 1
      d = merge(first1 + dl - 1, first2 + (dl - count1) - 1, dl <= count1)
      v = ovov(k, c, l, d)
   end function ovovp_own_item

   pure function swap_pair(t, no, nv) result(s)
      !! Position of (j,i,b,a) for position t of (i,j,a,b) in (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      integer :: s
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      s = j + no*(i - 1) + no*no*(b - 1) + no*no*nv*(a - 1)
   end function swap_pair

   pure function swap_ab(t, no, nv) result(s)
      !! Position of (i,j,b,a) for position t of (i,j,a,b) in (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      integer :: s
      integer :: ij, a, b, unused

      call split4(t, no*no, nv, nv, ij, a, b, unused)
      s = ij + no*no*(b - 1) + no*no*nv*(a - 1)
   end function swap_ab

   pure function y2_item(t, no, nv, np, y) result(v)
      !! y2(ij,a,d,P) = y(a,d,ij,P), position t of (no*no, nv, nv, np)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, np
      real(dp), intent(in) :: y(nv*nv*no*no*np)
      real(dp) :: v
      integer :: ij, a, d, p

      call split4(t, no*no, nv, nv, ij, a, d, p)
      v = y(a + nv*(d - 1) + nv*nv*(ij - 1) + nv*nv*no*no*(p - 1))
   end function y2_item

   pure function taut_swapped_item(t, no, nv, tau) result(v)
      !! taut(x,y,ij) = tau(i,j,y,x), position t of (nv, nv, no, no)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: tau(no, no, nv, nv)
      real(dp) :: v
      integer :: x, y, i, j

      call split4(t, nv, nv, no, x, y, i, j)
      v = tau(i, j, y, x)
   end function taut_swapped_item

   pure function sub_z1_dest(t, no, nv, v0) result(dest)
      !! Position in h(i,j,a,b) of cmat position t of (no*no, nv[b], nvb[a - v0 + 1])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, v0
      integer :: dest
      integer :: ij, b, al, unused

      call split4(t, no*no, nv, 1, ij, b, unused, al)
      dest = ij + no*no*(v0 + al - 2) + no*no*nv*(b - 1)
   end function sub_z1_dest

   pure function sub_z2_dest(t, no, nv, v0) result(dest)
      !! Position in h(i,j,a,b) of cmat position t of (no*no, nv[a], nvb[b - v0 + 1])
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, v0
      integer :: dest

      dest = t + no*no*nv*(v0 - 1)
   end function sub_z2_dest

end module trc_rccsd_ladder
