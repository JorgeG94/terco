!
! The amplitude update of a closed-shell RI-CCSD(T) calculation: one function of
! the amplitudes, (t1', t2') = update(t1, t2), for canonical RHF orbitals.
!
! Hirata, Podeszwa, Tobita and Bartlett, JCP 120, 2581 (2004), Eqs. (35) and (36),
! as pyscf/cc/rccsd.py `update_amps` writes them (the non-CC2 branch), ported from
! the same author's mqc_czt_rcc.f90 (`rccsd_iteration`, `add_symmetrised`,
! `scatter_ring`). Chemists' notation, spatial orbitals, REAL orbitals; the
! integral blocks, tau, the one- and two-particle intermediates and the ladder are
! those of trc_rccsd_ints, _inter, _w and _ladder, which this module drives.
!
! CANONICAL ORBITALS, f_ov = 0, the Fock diagonal is e_p. PySCF adds the bare
! diag(e) to Foo, Fvv, Loo, Lvv and subtracts it straight back out of the same
! arrays before using them; the intermediates here never carry it (trc_rccsd_inter),
! so the subtraction is already done. The denominators are the same diagonal, so a
! level shift would have to enter both.
!
! ALL INTERMEDIATES FROM THE SAME INPUT. `step` builds tau, the one-particle
! intermediates, the W and the ladder from `amps`, and only then forms the new
! amplitudes, into the SEPARATE arrays `newamps`. Nothing it computes reads
! `newamps`, and `amps` is never written.
!
! THE T1 EQUATION (Eq. 35; i,k,l occupied, a,c,d virtual; Foo, Fvv, Fov are
! the cc_F* of the inter module). Each line: PySCF einsum, then how it is computed.
!
!   'ac,ic->ia'  Fvv t1          t1n(i,a) +=  sum_c Fvv(a,c) t1(i,c)
!   '-ki,ka->ia' Foo t1          t1n(i,a) -=  sum_k Foo(k,i) t1(k,a)
!   '2 kc,kica->ia' - 'kc,ikca->ia' + 'kc,ic,ka->ia'          (fov = 0, so no -2 kc,ka,ic term)
!                                t1n(i,a) +=  sum_kc Fov(k,c) [2 t2(k,i,c,a) - t2(i,k,c,a) + t1(i,c) t1(k,a)]
!   '2 kcai,kc->ia' - 'kiac,kc->ia'
!                                t1n(i,a) +=  sum_kc [2 ovov(k,c,i,a) - oovv(k,i,a,c)] t1(k,c)
!     the four lines above are ONE kernel, one thread per (i,a), o v items of o v MACs
!   '2 kdac,ikcd->ia' - 'kcad,ikcd->ia' (+ the same pair with t2 -> t1 t1, together tau)
!                                t1n(i,a) +=  sum_kcd [2 (kd|ac) - (kc|ad)] tau(i,k,c,d)
!     no (ia|bc) block exists: with y(i,c,k,d) = 2 tau(i,k,c,d) - tau(i,k,d,c) the sum is sum_kcd (kd|ac) y(i,c,k,d),
!     so Y((i,c),P) = y((i,c),(k,d)) b_ov((k,d),P) is ONE GEMM (m = o v, n = naux, K = o v) and
!     t1n(i,a) += sum_(c,P) Y(i,(c,P)) b_vv(a,(c,P)) ONE more (m = o, n = v, K = v naux), both operands read in place
!   '-2 lcki,klac->ia' + 'kcli,klac->ia' (+ the same pair with t1 t1, together tau)
!                                t1n(i,a) -=  sum_klc lam(k,i,l,c) tau(k,l,a,c),  lam = 2 ooov(k,i,l,c) - ooov(l,i,k,c)
!     one GEMM, m = o, n = v, K = o^2 v, from the packs lamp(k,l,c; i) and taur(k,l,c; a)
!   t1n(i,a) /= e_i - e_a
!
! THE T2 EQUATION (Eq. 36), in mqc's order of accumulation into t2n:
!
!   'ovov.transpose(0,2,1,3)'    t2n(i,j,a,b)  = ovov(i,a,j,b)                                     kernel
!   A: term = tmp2 . t1, t2n += term + term.T      tmp2(a,b,i,c) = (ia|cb) - sum_k oovv(k,i,b,c) t1(k,a)
!        term(i,j,a,b) = sum_c (ia|cb) t1(j,c) - sum_k t1(k,a) [sum_c oovv(k,i,b,c) t1(j,c)]
!        'abic,jc->ijab': R(i,a,j,b) = sum_c (ia|cb) t1(j,c) = sum_P b_ov(ia,P) N1(jb,P) is ONE GEMM (m = n = o v,
!        K = naux; N1 = t1 b_vv from trc_rccsd_inter's Lvv, `scr%n1`) and a permutation; the oovv half is
!        U(k,i,j,b) = sum_c oovv(k,i,b,c) t1(j,c), a batch over b (m = o^2, n = o, K = v), then
!        term(ij;a,b) -= U_b(k;ij)^T t1(k;a), a batch over b (m = o^2, n = v, K = o). The regrouping of
!        mqc's tmp2 (an o v^3 array) changes the order of the sums, not the sums
!   B: term = tmp2b . t1, t2n -= term + term.T     tmp2b(a,k,i,j) = sum_c ovov(k,c,i,a) t1(j,c) + ooov(j,k,i,a)
!        'kcai,jc->akij' + 'ovoo.transpose(1,3,0,2)', then 'akij,kb->ijab'.
!        Y(k,j,i,a) = sum_c ovov(k,c,i,a) t1(j,c) is a batch over (i,a) (m = n = o, K = v), packed with
!        ooov into x(k,i,j,a) = tmp2b(a,k,i,j), and term(ij a; b) = x(k; ija)^T t1(k;b) is ONE GEMM
!        (m = o^2 v, n = v, K = o)
!   'klij,klab->ijab'            t2n(ij;ab) += Woooo(kl;ij)^T tau(kl;ab)              ONE GEMM (m = o^2, n = v^2, K = o^2)
!   'abcd,ijcd->ijab'            t2n += lad%h        the ladder and its t1 dressing (cc_Wvvvv . tau), unsymmetrised,
!                                coefficient +1; trc_rccsd_ladder's GEMMs. ADDED LAST, after the rings and just before
!                                the denominators (mqc adds it after Woooo): over ranks the ladder arrives from the other
!                                ranks and everything above is computed while it does; one rank takes the same order, so
!                                there is one code path. The sum of the terms is regrouped: round-off, nothing else
!   'ac,ijcb->ijab'              term(ij,a,b) = sum_c Lvv(a,c) t2(ij,c,b); t2n += term + term.T
!                                a batch over b, m = o^2, n = v, K = v
!   '-ki,kjab->ijab'             term(i;jab) = sum_k Loo(k,i) t2(k;jab); t2n -= term + term.T
!                                ONE GEMM (m = o, n = o v^2, K = o)
!   the three ring terms, regrouped into TWO GEMMs m = n = K = o v (O(o^3 v^3)); the PySCF lines are
!        '2 akic,kjcb->ijab' - 'akci,kjcb->ijab' - 'akic,kjbc->ijab' - 'bkci,kjac->ijab'
!        and with D(a,k,i,c) = 2 Wvoov(a,k,i,c) - Wvovo(a,k,c,i) (what `rccsd_w_wring` forms; Wvoov never exists) they are
!        sym[ RD(ai;jb) - 1/2 Z(ai;jb) - Z(bi;ja) ],   RD = D(ai;kc) . (t2(k,j,c,b) - 1/2 t2(k,j,b,c))(kc;jb),
!        Z = Wvovo(ai;kc) . t2(k,j,b,c)(kc;jb): the -Wvoov t2(k,j,b,c) term of the old form is -1/2 (2 Wvoov - Wvovo) t2(b,c)
!        - 1/2 Wvovo t2(b,c), and the first folds into RD. Z is read at two positions, (ai,jb) and (bi,ja)
!        x(a,i,k,c): D is stored as it is (the buffer of Wvoov), x3 = Wvovo(a,k,c,i) is packed. Each product is scattered to
!        (i,j,a,b) and added symmetrised in ONE kernel (the scatter and the symmetrisation of mqc fused: no intermediate
!        array; the Z product's one kernel reads Z at both positions)
!   t2n(i,j,a,b) /= e_i + e_j - e_a - e_b
! with `tmp + tmp.T` meaning tmp(i,j,a,b) + tmp(j,i,b,a) (`term` in the code, `tmp` in PySCF and mqc), the one
! symmetrisation of every PySCF line, written once in `kernel_add_sym`.
!
! Every O(N^5) and O(N^6) contraction above is a GEMM; the kernels that are not (the T1 small terms, the
! packs and scatters, the denominators) are O(o^2 v^2) per call except the T1 small kernel, whose o^2 v^2 MACs are
! the cost of one (kc) sum per element.
!
! BUFFERS. Nothing the size of o^2 v^2 is allocated here: `step` borrows the scratch of the modules it drives,
! each free once the module that owns it has returned. o = active occupied, v = virtual; 8 bytes a double, host and
! device each; "owner" is the type that allocates and releases it.
!
!   ws%b1  o^2 v^2   owner trc_rccsd_wscratch_t (W's b1). Free after rccsd_w_build_d. Here: the ycomb pack of the T1
!                    (ia|bc) term, then R(i,a,j,b) of term A, then the x pack of the rings. Written before it is read.
!   scr%n1p o v naux owner trc_rccsd_scratch_t. Per-call scratch of Lvv. Here: Y of the T1 (ia|bc) term.
!   scr%n1  o v naux owner trc_rccsd_scratch_t. N1 of these amplitudes, written by Lvv: read by term A.
!   ws%b2  o^2 v^2   owner trc_rccsd_wscratch_t (W's b2). Free after rccsd_w_build_d. Here: taur of the T1 ooov term,
!                    then the y pack of the rings.
!   ws%r   o^2 v^2   owner trc_rccsd_wscratch_t (W's r). Free after rccsd_w_build_d. Here: the ring GEMM result R.
!   scr%pack1 o^2 v^2 owner trc_rccsd_scratch_t. Per-call scratch of Foo/Fvv, free after rccsd_inter_one_particle.
!                    Here: `term` of the symmetrised terms.
!   sm1      o^3 v   owner this type (the whole form; o^3 ncol in the slab form, where sm2 is not used). U (term A) then Y (term B).
!   lamp     o^3 v   owner this type, built once by `init`: lam(k,i,l,c) as lamp(k,l,c,i); stamped like the packs of
!                    the modules above. (A follower over ranks lends it around its partial sums and rebuilds it from ooov
!                    each time: PARTIAL SUMS, FOLLOWER MEMORY.)
!   lad%h    o^2 v^2 owner trc_rccsd_ladder_t. The ladder, read once by `kernel_add_ladder`.
! so this module adds 3 o^3 v doubles. The ladder's own work arrays (`ls`) are not used after rccsd_ladder_build.
!
! LENT BUFFERS. Two o^2 v^2 arrays of the modules below are not kept; `init` frees them and `step` lends them a dead
! buffer of W's with `move_alloc` (same allocation, same host address, so the device mapping goes with it), handing it
! back right after the call on every path:
!   scr%lq   <- ws%b2 around rccsd_inter_one_particle, refilled from lov by rccsd_inter_pack_lq (W has not run yet,
!               and b2's last reader was the previous step's rings)
!   ls%taut  <- ws%b1 around the ladder build (and the lead rank's share): W is done and the T1/T2 terms not begun
! 9.3 GB at o = 24, v = 1002. A follower (`init(..., follower)`) has no W scratch; its `scr` is made `tau_only` (nothing
! allocated: it builds tau and never reads lov, pack1 or lq), so it keeps neither. The first rank of a run that goes to the
! slab form is `init(..., slab_route=.true.)`: no W scratch either, so nothing to lend from, and nothing is lent in the slab
! route at all (`whole` false; SLAB ROUTE).
!
! RESIDENCY. Every array this module allocates exists on the host AND on the device (`enter data` in `init`,
! `exit data` in `release`, on the same `this%name` expression). The device copy is the one the kernels write: `step`
! leaves `newamps` on the device (pull it to read the host copy). A kernel gets an array only as an explicit-shape
! dummy argument of a `kernel_*` routine and no `x%name` appears in a `do concurrent` body.
!
! STALE PACKS. `init` records `ints%stamp`; `step` refuses (status, nothing written) after `ints%build` ran again,
! as the modules it drives do for their own packs. Re-`init`.
!
! RANKS. With `set_share` the ladder is cut over the ranks of a communicator (trc_rccsd_driver, RANKS has the whole
! scheme): the first rank's `step` does tau, the one-particle intermediates and W (its part of the sums that every rank
! shares: PARTIAL SUMS below), its share of the ladder with the
! t1 t1 correction (linear, so it need not wait for the sum), the T1 equation, every T2 term but the ladder and the
! rings, and only then ONE agreement on failure and the partial ladders of the other ranks (added into `lad%h` on the
! device), after which it adds the ladder and applies the denominators. A rank that is not the first calls `follow` for
! the same iteration: tau of the amplitudes it was sent, its share, the same agreement, then its partial ladder to the
! first rank; it is initialised as a follower, without W and the packs of the T1 and T2 equations. A refusal on any
! rank before the transfers is agreed (`agreed_stop` on all of them, the reason from the lowest-numbered rank in
! `status`); no rank is left waiting. The iterations run on every rank (`step` on the first, `follow` on the others,
! inside the same loop of the driver): there is no control word. Without `set_share` the type behaves
! like a one-rank run and makes no MPI call.
!
! PARTIAL SUMS (over ranks). Every rank holds the whole t1 and t2
! and sums some terms over its OWN virtuals d, the two blocks of trc_rccsd_layout (`slab`), then the ranks add the sums:
! the first rank no longer builds the whole of them while the others wait. `init` is given the communicator, so the
! scratch of the intermediates holds this rank's columns of lov and lq only (a follower's `lean` scratch holds nothing
! else of the first rank's: no lam, N1, bovp), and every rank runs the same collective front, in this order:
!   1. `front_inter`: tau, the partial Foo, Fvv, Fov (K cut to the owned d; trc_rccsd_inter `rccsd_inter_part`),
!      ONE allreduce of o^2 + v^2 + o v doubles.
!   2. `front_terms`: the partial tau term of Woooo (K = v ncol; the first rank onto its base, a follower from zero),
!      the partial T1 terms ((kd|ac) tau over the owned d, the partial Y contracted at once with b_vv; lam tau over the
!      owned a; the first rank starts from the small terms of the whole Foo, Fvv, Fov) and the partial Y(ij;kl) of the
!      ladder's t1 t1 correction, ONE allreduce of 2 o^4 + o v doubles.
! The first rank then does Loo, Lvv, Wvoov, Wvovo, the ladder share, the rest of T1 (the denominators) and the T2 terms;
! the others go on to their ladder passes: the sums are done before W, so nothing waits for it. A one-rank run (no
! `set_share`) takes the code that existed (`step_front`, `t1_equation`), whose GEMMs are the unsplit ones, and a slab
! that is every virtual runs those same calls. Without the slab form the terms still the first rank's alone are Wvoov and
! Wvovo, the rings,
! the T2 equation and the ladder correction after the Y; in the slab form every rank forms the rows of W and of the rings of its
! own virtuals (SLABS). Every
! collective call is a statement of its own on every rank, in the same order whatever `ok` says: a refused rank adds
! zeros and the agreement of `ladder_over_ranks` stops them all. Round-off: the sums are added in the MPI library's order,
! so N ranks agree with one rank to round-off (the first rank's T1 and Woooo bases make a one-rank run's order the old one).
!
! FOLLOWER MEMORY, the ledger of the partial sums (doubles x 8 bytes; o = 24, v = 1002, naux = 2300, 4 ranks, ncol = 250
! columns: U = o^2 v^2 = 4.63 GB). A follower keeps, for them, lov (o^2 v ncol, 1.16 GB = U/N), Woooo's buffer (o^4, 2.7 MB), the T1
! sum (o v) and the energy partials; nothing else of its own. The arrays that are dead between the iterations' sums and
! its ladder passes are LENT (`lend_front`, `return_front`, the way the first rank lends W's b1 and b2): pack1 and lq (o^2 v
! ncol, 1.16 GB each, lq refilled from lov each time) and n1p (o v naux, 0.44 GB) and lamp (o^3 v, 0.11 GB, refilled from
! ooov) are moved in from the ladder scratch's idle taut (U), ctile (v c_tile naux: 18.5 GB where untiled, the old bt's size),
! cbuf, w2, gmat and the dressing's ovpack,
! zmat and cmat, the smallest that fits each (`donor`); one of its own is allocated only where none fits. Held the first way,
! before lending, a follower carried 4.03 GB for them; lent, 1.16 GB. The first rank holds, besides what it did, lov and lq over
! its columns instead of over all v (it lends lq's buffer from W's b2, or owns it when `init` was told `slab_route`).
!
! SLAB ROUTE. When the slab form is INTENDED (several ranks, pair-symmetric start, distributed DIIS wanted: the driver decides
! it once, before any large allocation, and agrees it over the ranks) every rank calls `init(..., slab_route=.true.)` and:
!   - NOTHING IS LENT. `may_lend` is false, so a follower's pack1, lq, n1p and lamp are its own arrays, and so are the exchange
!     buffers and its lam, n1, bovp, u and sm1 (`slab_enable`): every array is counted in the ledger below, with its size.
!   - the arrays only the whole form needs are NEVER allocated: the ladder's `taut`, `taus2`, `btd` and the dressing's `ovpack`,
!     `zmat`, `cmat` (the owned scratch, trc_rccsd_ladder, `options%owned`: its plan is a function of the sizes alone), `ovovp`
!     over the own columns (o^2 v ncol) and `gmat` over them (o^3 ncol), `lad%h` of two slabs (o^2 v 2 ncol: S^T and the DIIS
!     step, and da and xa of the ring rows), `sm1` of o^3 ncol and no `sm2`; on the first rank also W's Wvoov and Wvovo, its
!     scratch, and (the caller's) the whole `newamps%t2`.
!   - `init` first checks the LEDGER of the rank (trc_rccsd_ledger: every device array `init`, `set_share` and `slab_enable`
!     allocate, itemised, a pure function of (o, v, naux, ranks, rank, the ladder options)) against the free device memory and
!     refuses, naming the bytes needed and free, before it allocates anything. A refusal anywhere in the setup (`init`,
!     `slab_enable`) ENDS the run, agreed over the ranks (trc_rccsd_driver, SLAB ROUTE): there is no whole form to go back
!     to and nothing to regrow. The ledger is printed per rank at the verbose log level.
!   - TAU is the rank's own slab, tau(o, o, v, ncol) (`inter%own`): every reader of a rank (Foo, Fvv, the tau term of Woooo, the
!     T1 partials from the raw rows, the Y of the t1 t1 correction, the tau term of S) reads its own virtuals in the last index,
!     and the visiting panels of the owned ladder (c_tile columns of the last index) are formed from t2 and t1 on the fly into
!     `ls%panel` (`rccsd_ladder_owned_visiting`, fed by the RING PASS, SLABS below).
!   - t2 of the old amplitudes is the rank's own columns `amps%t2own` (the whole `amps%t2` is not allocated during the iterations;
!     the start is formed per slab, the DIIS writes `t2own`, and the converged slabs are gathered at the end where the whole
!     arrays can be used and held, `gather_t2`). No amplitudes are sent down (`xf%stage` is not allocated).
!   Nothing of o^3 v or o^2 v^2 elements is whole on a rank: `scr%lam` and `lamp` are o^3 ncol, and the integral blocks ovov,
!   oovv and ooov are the rank's own columns (`ints%own_cols`). Whole after the solve only where the gathered t2 is used
!   (the driver, `gather_decide`).
!
! SLABS (trc_rccsd_slab has the algebra). With the distributed DIIS history (tau has the pair symmetry), the driver
! calls `slab_enable` on every rank, agrees on it (its own agreement, apart from the history's: a refusal ends the run) and
! `slab_commit`: from then on the new t2 is never whole on any rank (the first rank has
! no `newamps%t2`, as the driver makes it). Each rank forms S(o, o, v, nb_r) for its own last
! virtual index b (the two blocks of
! trc_rccsd_layout it owns), and t2n(:,:,:,B_r) = (S + S^T)/D with S^T from the transpose exchange: the symmetrised terms of
! `t2_*_terms` enter S once, the symmetric ones (the ovov base, Woooo's tau term) at weight 1/2. Per iteration, on every rank,
! in this order (each collective call in a statement of its own, the same whatever `ok` was):
!   1. `front_inter`, `front_terms`: the two allreduces of the partial sums (above); now every rank that owns columns reads the
!      summed Foo, Fvv and Woooo (Loo and Lvv, N1 and the base terms of S are replicated work: o v^2 naux and o^3 v^2)
!   2. no communication, after Loo and Lvv (the first rank's `step_front_dist`, a follower's `follow`), `slab_window` on EVERY
!      rank that owns columns, before its ladder passes: S of the terms of
!      the T2 equation that need only data every rank holds (`slab_terms`: base, A, B, Woooo, Lvv, Loo), then the ring terms of
!      the rows of the rank's OWN virtuals:
!      `rccsd_w_wring_rows` forms D and Wvovo for those rows (da and xa, o^2 v nb each; no o^2 v^2 array of W exists) and
!      the ring pass (step 3) adds the ring terms of the rows to S, each at the place S^T has it, so no rank sends another its
!      columns. The window is before the ring pass because da and xa live in lad%h, which the transpose
!      overwrites later. Work arrays: r and w1 are pack1 (a slab), p1 is lq, f1 is n1p and p2, w3 are n1 (done with after the
!      slab terms) where each is large enough, else owned (`rows_plan`); da and xa are the two slabs of lad%h. A follower's lq
!      is its own array: the window overwrites it and refills it from lov at its end
!   3. `slab_ring_pass` (collective, every rank): the RING PASS. Each rank gives its own slab `amps%t2own` and then, after each
!      of the N - 1 shifts of `rccsd_exch_ring_shift` (two visiting buffers of the widest slab, `vis`), the slab it holds to BOTH
!      consumers before the next shift: the rows of the ring terms (`rccsd_slab_ring_rows_panel`) and the owned half ladder
!      (`rccsd_ladder_owned_visiting`). The ladder is the OWNED half ladder of the rank's columns added into S at weight 1 (the
!      dressed own rows, then each c-tile of tau once, then the t1 t1 correction at weight 1/2; trc_rccsd_ladder, THE OWNED
!      FORM), then the agreement of `ladder_over_ranks`. Per iteration a rank sends (N - 1) slabs of o^2 v nb doubles (the
!      slabs pass through it): nothing else is summed or sent for the ladder, which is S + S^T of the next step
!   4. `slab_exchange`: `rccsd_exch_transpose` (N - 1 steps of o^2 nb_r nb_q doubles) gives S^T; (S + S^T)/D in place
!   5. (the driver) the DIIS segments from the slab, no scatter (`rccsd_ddiis_push_slab`).
! `lad%h` (two slabs) is the transpose target and the DIIS step in its first nb columns (`lad%h(:, :, :, 1:nb)`), and holds da
! and xa of the rows before. Nothing of `lad%h` or `xf%stage` is an accumulator or a staging in the slab form.
! PAIR-EXACT: the owner of b and the owner of a add the same two numbers, S(i,j,a,b) and S(j,i,b,a), in the two orders, and the
! denominator (e_i + e_j) - (e_a + e_b) is symmetric to the bit, so t2n(i,j,a,b) == t2n(j,i,b,a) to the last bit with no averaging.
! ONE-RANK ROUND-OFF: the one-rank (unsplit) path keeps its own terms; its only change is the denominator's order, which was
! ((e_i + e_j) - e_a) - e_b: the quotient differs from before in the last bit of some elements (water: E_CCSD identical in all
! digits and 16 iterations as before; h2o2: 5.6e-16 and 24 iterations).
!
! MEMORY OF THE SLAB FORM: the ledger of trc_rccsd_ledger, per rank, device bytes (U = o^2 v^2). The one-slab arrays are
! o^2 v nb (the slab `t2s`, lov, lq, pack1, ovov over the own columns, two of lad%h), the own rows of (vv|P) are v nb naux
! (twice: the raw rows `vv_rows` and their dressed copy `ls%bown`, which the owned ladder reads), the exchange buffers are
! o^2 nb^2 and the largest packed block, the ring rows' work arrays f1 and p2 live in n1p and n1, which are sized to hold them
! (`rccsd_w_slab_scratch_sizes`: n1p the larger of o nb naux and f1, n1 the larger of o nb naux and p2). The o^3 v arrays are o^3 nb
! (`scr%lam`, `lamp`), there is no bovp and no transfer staging. What does not shrink with the ranks: o^4 (Woooo, its buffer),
! the one-row tile, the floors of n1 and n1p (o^2 naux). THE LADDER's tile arrays are the
! owned plan's: cbuf and W2 hold v nb values per column (c,d) of a pass, not v^2, so c_tile d_batch is v/nb times the d-range
! form's within the same half budget (`rccsd_ladder_owned_plan`). `rccsd_mpi fail` (2j, 2k) asserts that what a rank holds is
! the ledger, item by item, and that a cap one byte below it refuses.
! `newamps` must not be `amps` (no check can see an alias; the result would be wrong).
#include "inc/trc_dc_index.inc"

module trc_rccsd_update
   use pic_types, only: dp, int32, int64
   use pic_timer, only: timer_type
   use trc_rccsd_ints, only: trc_rccsd_ints_t, rccsd_ints_keep_rows, rccsd_ints_drop_rows, rccsd_ints_cols, &
                             rccsd_ints_ooov_cols
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t, trc_rccsd_scratch_t, rccsd_inter_one_particle, &
                              rccsd_inter_flops, rccsd_inter_build_tau, rccsd_inter_drop_lq, rccsd_inter_pack_lq, &
                              rccsd_inter_pack_lam, rccsd_inter_part, rccsd_inter_part_flops, &
                              rccsd_inter_loo_part, &
                              rccsd_inter_loo, rccsd_inter_lvv, rccsd_inter_n1_rows, rccsd_inter_lvv_part
   use trc_rccsd_w, only: trc_rccsd_w_t, trc_rccsd_wscratch_t, trc_rccsd_wrows_work_t, rccsd_w_build_d, rccsd_w_flops, &
                          rccsd_w_woooo, rccsd_w_woooo_part, rccsd_w_woooo_part_flops, rccsd_w_wring, rccsd_w_wring_rows, &
                          rccsd_w_woooo_base, rccsd_w_woooo_ooov_part, &
                          rccsd_w_wring_rows_sizes, rccsd_w_wring_rows_flops, rccsd_w_slab_scratch_sizes
   use trc_rccsd_ladder, only: trc_rccsd_ladder_t, trc_rccsd_lscratch_t, trc_rccsd_ladder_options_t, rccsd_ladder_build, &
                               rccsd_ladder_partial, rccsd_ladder_correct, RCCSD_LADDER_HALF, rccsd_ladder_drop_taut, &
                               rccsd_ladder_y_part, rccsd_ladder_owned_prepare, rccsd_ladder_owned, &
                               rccsd_ladder_owned_correct, rccsd_ladder_owned_alloc, rccsd_ladder_owned_free, &
                               rccsd_ladder_owned_visiting
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t, rccsd_layout_dslab_full, trc_rccsd_dims_t, &
                            trc_rccsd_split_t, rccsd_layout_ring_holder, rccsd_layout_min_slab_ranks
   use trc_rccsd_slab, only: trc_rccsd_slab_work_t, rccsd_slab_integral_terms, rccsd_slab_dressed_terms, &
                             rccsd_slab_ring_rows_panel, trc_rccsd_panel_t, rccsd_slab_ring_rows_flops, rccsd_slab_finish
   use trc_rccsd_exch, only: trc_rccsd_exch_t, rccsd_exch_transpose, rccsd_exch_packed_reduce, rccsd_exch_packed_upper_add, &
                             rccsd_exch_ring_shift
   use trc_rccsd_steps, only: RCCSD_ST_INTER, RCCSD_ST_W, RCCSD_ST_T1, RCCSD_ST_T2, RCCSD_ST_RING, RCCSD_ST_WAIT, &
                              RCCSD_ST_REDUCE, RCCSD_NSTEP_MULTI, rccsd_steps_gemm_flops, rccsd_steps_open, rccsd_steps_close
   use trc_rccsd_mpi, only: rccsd_mpi_agree_text, rccsd_mpi_sum, rccsd_mpi_min_value, RCCSD_MPI_TEXT_LEN
   use trc_rccsd_xfer, only: trc_rccsd_xfer_t, rccsd_xfer_ladder_up, rccsd_xfer_ladder_in, rccsd_xfer_ladder_bytes, &
                             rccsd_xfer_pack
   use pic_mpi_lib, only: comm_t
   use pic_strings, only: to_string
   use trc_step_table, only: step_table_t
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits, device_memory_free_bytes
   use trc_rccsd_ledger, only: trc_rccsd_ledger_spec_t, trc_rccsd_ledger_t, rccsd_ledger_slab, &
                                rccsd_ledger_refusal_advice, rccsd_ledger_rank_need, TILE_FREE_FRACTION
   use pic_logger, only: global_logger
   implicit none
   private

   character(len=*), parameter :: STALE_MSG = "trc_rccsd_update: the integrals were rebuilt after init; re-init"
   integer, parameter :: NDONOR = 8
   !! the arrays that can be lent while idle (`donor_sizes`)

   public :: rccsd_update_tile_cap, rccsd_update_tile_report, TILE_FREE_FRACTION
   public :: trc_rccsd_update_t, rccsd_update_t1_flops, rccsd_update_t2_flops, rccsd_update_ring_flops
   public :: rccsd_update_t1_part_flops, rccsd_update_t1_partial, rccsd_update_denominator_t2
   public :: rccsd_update_t1_small_own, rccsd_update_t1_small_whole

   type :: trc_rccsd_update_t
      !! Everything one amplitude update needs besides the integrals and the amplitudes
      type(error_t) :: status  !! set by `init` and `step`: a refusal leaves its message here and writes nothing
      integer :: no = 0
      integer :: nv = 0
      integer :: stamp = 0  !! `ints%stamp` of the integrals `init` packed from
      logical :: tau_symmetric = .true.
      !! `step` tells the ladder that tau(j,i,d,c) = tau(i,j,c,d). True for the MP2 start and everything the
      !! iteration makes of it; the driver clears it for a run that starts from amplitudes without that symmetry
      !! (the half ladder would otherwise return the ladder of the symmetrised tau)
      type(trc_rccsd_inter_t) :: inter     !! tau, Foo, Fvv, Fov, Loo, Lvv of the last `step`
      type(trc_rccsd_scratch_t) :: scr
      type(trc_rccsd_w_t) :: w
      !! Woooo; and, unless `whole` is false (the slab form: Woooo alone is allocated, and the rows of D and Wvovo are formed
      !! per rank), D = 2 Wvoov - Wvovo (in `w%wvoov`) and Wvovo of the last unsplit `step`
      type(trc_rccsd_wscratch_t) :: ws
      type(trc_rccsd_ladder_t) :: lad      !! the ladder of the last `step`
      type(trc_rccsd_lscratch_t) :: ls
      real(dp), allocatable :: lamp(:)
      !! o^3 v, lamp(k,l,c,i) = 2 ooov(k,i,l,c) - ooov(l,i,k,c); with `lamp_own` o^3 ncol, the columns c of `slab`
      logical :: lamp_own = .false.  !! `lamp` holds the slab's own columns c only (the slab route)
      real(dp), allocatable :: sm1(:)   !! o^3 v work
      real(dp), allocatable :: sm2(:)   !! o^3 v work
      logical :: follower_init = .false.  !! `init` was told this rank is a follower (`set_share` refuses `lead` then)
      logical :: whole = .true.
      !! W (Wvoov, Wvovo) and the W scratch `ws` exist: today's state of the first rank, and always the state of a one-rank run
      !! and of the non-slab form. False after `init(slab_route=.true.)`, for good: the first rank of the slab route owns none of
      !! them (nor `newamps%t2`), keeps its own `scr%lq`, and its pack1 is a slab (module header, SLAB ROUTE)
      type(trc_rccsd_ladder_options_t) :: lopts  !! the options `init` planned the ladder with (and the ledger of the slab route)
      logical :: distributed = .false.
      !! the ladder is cut over the ranks of `comm` (`set_share`): `step` runs this rank's share, agrees on failure and
      !! sums the partial ladders; module header, RANKS
      logical :: lead = .true.            !! this rank is the first of `comm`: it runs `step`; the others run `follow`
      logical :: agreed_stop = .false.
      !! set by `step` and `follow` when a failure was agreed by every rank of `comm`: then every rank has stopped the
      !! iterations (the driver's loop leaves on it, the same iteration on every rank)
      integer :: inject_at = 0
      !! TEST HOOK: above 0, this rank refuses in its `inject_at`-th `step` or `follow` (counted from `init`), as if its
      !! share failed, so the agreement and the stop of a run are reachable mid-run (module header, RANKS); 0 is never
      integer :: nagree = 0               !! the `step`s and `follow`s since `init`, for `inject_at`
      type(comm_t) :: comm                !! read only when `distributed`
      integer, allocatable :: range_lo(:), range_hi(:)
      !! every rank's d range (rank r at r + 1), the first rank's key to which followers send a partial ladder
      type(trc_rccsd_xfer_t) :: xf        !! the staging of the transfers (trc_rccsd_xfer); allocated by `set_share`
      type(trc_rccsd_layout_t) :: layout  !! the split of the virtuals over the ranks of the `comm` that `init` was given
      type(trc_rccsd_dslab_t) :: slab     !! this rank's virtuals d of it: the range of every partial sum below
      real(dp), allocatable :: wbuf(:)      !! (a follower) o^4, its partial Woooo, then the whole one after the allreduce
      real(dp), allocatable :: t1buf(:)     !! (a follower) o v, its partial T1 terms, then the sum
      real(dp), allocatable :: red(:)       !! host: what an allreduce of the partial sums carries
      integer :: donor(4) = 0
      !! (a follower over ranks) where pack1, lq, n1p and lamp live between the partial sums: 0 = an allocation of their own,
      !! else the idle array of the ladder scratch `lend_front` moves in (1 taut, 2 ctile, 3 cbuf, 4 w2, 5 gmat), chosen by size
      logical :: lent = .false.  !! the donors are lent now (between `lend_front` and `return_front`)
      logical :: slab_t2 = .false.
      !! the new t2 is formed as SLABS owned by the last virtual index (`slab_enable`, trc_rccsd_slab; module header, SLABS):
      !! `step` and `follow` leave this rank's columns of it in `t2s`, and `newamps%t2` is not written
      type(trc_rccsd_exch_t) :: ex            !! (slab_t2) the transpose and the packed reduce of this layout
      real(dp), allocatable :: t2s(:, :, :, :)  !! (slab_t2) o o v nb_r: S, then the new t2 of this rank's columns b
      real(dp), allocatable :: vis(:, :)
      !! (slab_t2) the visiting slabs of the ring pass (`slab_ring_pass`): two buffers, each sized for the widest slab
      type(trc_rccsd_slab_work_t) :: ring_wk  !! the ring rows' work arrays, lent for the length of a ring pass
      real(dp) :: ring_seconds = 0.0_dp  !! the seconds this rank spent in the shifts of the last ring pass, apart from compute
      integer(int64) :: ring_bytes = 0   !! the bytes this rank sent in the shifts of the last ring pass
      !! The slab form owns no second slab: S^T and the DIIS step are made in `lad%h`, which is idle
      !! once `slab_exchange` has packed it (module header, SLABS), as the section `lad%h(:, :, :, 1:nb)`.
      logical :: slab_route = .false.
      !! `init` was told the slab form is INTENDED (`init(..., slab_route=.true.)`, over several ranks): nothing is lent, the
      !! arrays only the whole form needs are never allocated and there is no way back to it (module header, SLAB ROUTE)
      logical :: may_lend = .true.
      !! `init`'s `lend`: false keeps every buffer a donor could lend in an allocation of its own (the partial sums' arrays
      !! of a follower). Always false in the slab route
      real(dp), allocatable :: rows_f1(:)
      !! (slab form) f1 of `rccsd_w_wring_rows` where scr%n1p is too small for it (max(o, ncol) o naux > o v naux); else scr%n1p
      real(dp), allocatable :: rows_p2(:)
      !! (slab form) p2 of `rccsd_w_wring_rows` and w3 of `rccsd_slab_ring_rows` (o^2 ncol^2) where scr%n1 is too small
      !! (o^2 ncol^2 > o v naux); else scr%n1
      real(dp), allocatable :: vv_rows(:, :)
      !! (slab form, a rank with columns) the raw rows of b_vv of this rank's own virtuals, v ncol by naux (8 v ncol naux bytes;
      !! `slab_enable` makes it, `release` frees it): the rows of W and of the rings, the T1 terms and the
      !! b_vv terms of Lvv read it, not the whole b_vv. Allocated exactly when the slab form is set up; the other paths
      !! never have it and read the whole b_vv
   contains
      procedure :: slab_enable => update_slab_enable
      procedure :: slab_commit => update_slab_commit
      procedure :: gather_t2 => update_gather_t2
      procedure :: set_ranges => update_set_ranges
      procedure :: lend_front => update_lend_front
      procedure :: return_front => update_return_front
      procedure :: init => update_init
      procedure :: release => update_release
      procedure :: step => update_step
      procedure :: follow => update_follow
      procedure :: set_share => update_set_share
   end type trc_rccsd_update_t

contains

   subroutine update_init(this, ints, ladder_options, follower, comm, split, lend, slab_route)
      !! ---------------------------------------------------------------------
      !! the type
      !! ---------------------------------------------------------------------
      !! Allocates and packs everything for these integrals. A refusal of any module goes to `status`
      !! and leaves the type empty. With `follower` only what a rank that runs its ladder share and nothing else needs:
      !! tau's scratch, the ladder and its scratch (not W, the rings' packs or the T1 packs). With `comm` (more than one
      !! rank; the communicator `set_share` is then given) the update is cut over the ranks (module header, PARTIAL
      !! SUMS): lov, lq and pack1 hold this rank's virtuals d alone, and a follower keeps, besides tau and the ladder, lov,
      !! the Woooo and T1 buffers and the energy partials; its pack1, lq, n1p and lamp are LENT from idle ladder arrays
      !! around the partial sums (`lend_front`; its own allocation only where none fits, or with `lend` false). A follower
      !! without `comm` is the older one (tau and the ladder only) and `set_share` refuses it.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_ladder_options_t), intent(in), optional :: ladder_options
      logical, intent(in), optional :: follower
      type(comm_t), intent(in), optional :: comm
      type(trc_rccsd_split_t), intent(in), optional :: split
      !! without `comm`, the split of the virtuals over `split%nranks` ranks as rank `split%rank` (0-based): for a check that
      !! runs the partial sums of several ranks one after the other in one process. A run over ranks passes `comm`.
      logical, intent(in), optional :: lend
      !! false: a follower allocates pack1, lq, n1p and lamp of its own instead of lending them (a test of that path)
      logical, intent(in), optional :: slab_route
      !! true, over several ranks, when the slab form of the new t2 is INTENDED (module header, SLAB ROUTE; the driver decides it
      !! before any large allocation, from what every rank agrees on): nothing is lent, no array only the whole form needs is
      !! allocated (the ladder's `taut`, `taus2`, `btd` and dressing arrays, `lad%h` beyond two slabs, W's Wvoov and Wvovo and
      !! its scratch, `newamps%t2` is the caller's), the ladder scratch is the owned form's, and a rank whose ledger
      !! (trc_rccsd_ledger) does not fit the free device memory REFUSES here, naming the bytes, before it allocates. The first rank
      !! (not a follower) is made without W's scratch, with pack1 a slab and `whole` false. Ignored for a rank that is not cut
      !! over ranks.

      logical :: only_ladder, cut, layout_ok, defer
      integer(int64) :: nred, total, slab_elems
      integer :: nr, myrank
      type(trc_rccsd_ladder_options_t) :: lopts_owned

      integer :: no, nv
      type(error_t) :: refusal

      call this%release()
      call this%status%clear()
      only_ladder = .false.
      if (present(follower)) only_ladder = follower
      this%follower_init = only_ladder
      this%whole = .true.
      this%lopts = trc_rccsd_ladder_options_t()
      if (present(ladder_options)) this%lopts = ladder_options
      this%may_lend = .true.
      if (present(lend)) this%may_lend = lend
      if (.not. allocated(ints%b_ov) .or. .not. ints%has_vv() .or. ints%stamp == 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the integral blocks are not built")
         return
      end if
      no = ints%no
      nv = ints%nv
      nr = 1
      myrank = 0
      if (present(comm)) then
         nr = comm%size()
         myrank = comm%rank()
      else if (present(split)) then
         nr = split%nranks
         myrank = split%rank
      end if
      cut = nr > 1
      defer = .false.
      if (present(slab_route)) this%slab_route = slab_route .and. cut
      if (this%slab_route) this%may_lend = .false.
      if (this%slab_route .and. .not. only_ladder) defer = .true.
      this%slab = rccsd_layout_dslab_full(nv)
      if (cut) then
         call this%layout%init(no, nv, nr, layout_ok)
         if (layout_ok) layout_ok = myrank >= 0 .and. myrank < nr
         if (.not. layout_ok) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the virtuals cannot be split over "// &
                                 to_string(nr)//" ranks as rank "//to_string(myrank))
            return
         end if
         this%slab = this%layout%dslab(myrank)
      end if
      if (this%slab_route) then
         ! the owned plan's cap on its tile arrays is `lopts%tile_cap_bytes`. Over `comm` it is the caller's, agreed over the
         ! ranks before any rank can refuse (`rccsd_update_tile_cap`; absent, the plan is the default one, a function of the
         ! sizes alone): no collective call here, a rank that refuses on a path of its own would leave the others in it. A split
         ! of one process has no other rank to agree with: its own free memory
         if (.not. present(comm) .and. this%lopts%tile_cap_bytes <= 0) then
            this%lopts%tile_cap_bytes = rccsd_update_tile_cap(ints, this%lopts, myrank, nr)
         end if
         ! the slab's kernels index o^2 v ncol (and the two slabs of `lad%h`) with default integers: the one limit that more
         ! ranks lift
         slab_elems = 2_int64*no*no*nv*this%slab%ncol
         if (slab_elems > int(huge(0_int32), int64)) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: a rank's two slabs of o^2 v ncol = "// &
                                 to_string(slab_elems)//" elements (o "//to_string(no)//", v "//to_string(nv)//", "// &
                                 to_string(this%slab%ncol)//" columns on "//to_string(nr)//" ranks) pass 2^31-1, the default-"// &
                                 "integer kernel index: use at least "//to_string(rccsd_layout_min_slab_ranks(no, nv))//" ranks")
            return
         end if
         if (.not. slab_fits(this, ints, myrank, nr, total)) return
      end if
      ! an older follower only builds tau: no lov, pack1, lq (3 o^2 v^2) or o v naux packs it never reads; one that is
      ! cut over ranks holds its slab of them (it runs its partial sums)
      if (only_ladder .and. .not. cut) then
         call this%scr%init(ints, tau_only=.true.)
      else if (cut) then
         call this%scr%init(ints, slab=this%slab, lean=only_ladder, borrowed=only_ladder, pack1_slab=defer, &
                            own_lam=this%slab_route)
      else
         call this%scr%init(ints)
      end if
      if (this%scr%status%has_error()) call fail(this, this%scr%status)
      if (this%status%has_error()) return
      if (.not. only_ladder) then
         ! the slab route: no W scratch and Woooo alone of W (there is no whole form to build them for)
         if (.not. defer) then
            call this%ws%init(ints)
            if (this%ws%status%has_error()) call fail(this, this%ws%status)
            if (this%status%has_error()) return
         end if
         call this%w%init(no, nv, woooo_only=defer)
         if (this%w%status%has_error()) call fail(this, this%w%status)
         if (this%status%has_error()) return
      end if
      if (this%slab_route) then
         ! two slabs: S^T and the DIIS step in the first, da and xa of the ring rows in the two together
         call this%lad%init(no, nv, ncols=2*this%slab%ncol)
      else
         call this%lad%init(no, nv)
      end if
      if (this%lad%status%has_error()) call fail(this, this%lad%status)
      if (this%status%has_error()) return
      if (this%slab_route) then
         lopts_owned = this%lopts
         lopts_owned%owned = .true.
         lopts_owned%owned_slab = this%slab
         call this%ls%init(ints, lopts_owned)
      else
         call this%ls%init(ints, ladder_options)
      end if
      if (this%ls%status%has_error()) call fail(this, this%ls%status)
      if (this%status%has_error()) return
      if (this%slab_route) then
         ! tau of the own columns alone: every reader of a rank reads its own virtuals in the last index, and the visiting
         ! panels of the owned ladder are formed on the fly (`rccsd_ladder_owned_visiting`)
         call this%inter%init(no, nv, ncols=this%slab%ncol)
      else
         call this%inter%init(no, nv)
      end if
      if (this%inter%status%has_error()) call fail(this, this%inter%status)
      if (this%status%has_error()) return
      this%no = no
      this%nv = nv
      this%stamp = ints%stamp
      this%lamp_own = this%slab_route
      if (cut) then
         ! the default-integer products of the partial sums' arrays, refused here and not wrapped
         ! (o^2 + 2 v^2 + o v: the slab form's front sum carries the partial b_vv terms of Lvv as well)
         nred = max(2_int64*no*no + 2_int64*nv*nv + int(no, int64)*nv, 2_int64*no*no*no*no + int(no, int64)*nv, &
                    2_int64*no*nv)
         if (int(no, int64)*no*no*nv > int(huge(0_int32), int64) .or. nred > int(huge(0_int32), int64)) then
            call fail_text(this, "trc_rccsd_update: an o^3 v, o^4 or v^2 array of the partial sums has more than 2^31-1 "// &
                           "elements (default-integer kernel index)")
            return
         end if
         allocate (this%red(nred))
      end if
      if (only_ladder) then
         if (.not. cut) return
         call follower_front_arrays(this, ints, refusal, this%may_lend)
         if (refusal%has_error()) call fail(this, refusal)
         return
      end if
      ! LENT BUFFERS: `scr%lq` and `ls%taut` (o^2 v^2 each) are not kept; `step` lends them W's b2 and b1 (module header).
      ! Deferred, there is no W scratch to lend from: the first rank keeps both, as a follower keeps its own arrays
      if (.not. defer) then
         call rccsd_inter_drop_lq(this%scr)
         call rccsd_ladder_drop_taut(this%ls)
      end if
      if (.not. device_memory_fits(refusal, "trc_rccsd_update: the o^3 v packs (o "//to_string(no)//", v "//to_string(nv)//")", &
                            8_int64*no*no*no*merge(2_int64*max(this%slab%ncol, 1), 3_int64*nv, this%lamp_own))) then
         call fail(this, refusal)
         return
      end if
      if (this%slab_route) then
         ! the slab terms' work array alone (o^3 ncol: term A's U and term B's x), no second one
         allocate (this%lamp(no*no*no*lamp_columns(this, nv)), this%sm1(int(no, int64)*no*no*max(this%slab%ncol, 1)))
         !$acc enter data create(this%lamp, this%sm1)
      else
         allocate (this%lamp(no*no*no*nv), this%sm1(no*no*no*nv), this%sm2(no*no*no*nv))
         !$acc enter data create(this%lamp, this%sm1, this%sm2)
      end if
      call kernel_pack_lamp(no, lamp_columns(this, nv), this%scr%lam, this%lamp)
      this%whole = .not. defer
   end subroutine update_init

   pure function lamp_columns(this, nv) result(n)
      !! The columns c `lamp` (and `scr%lam`) holds: the slab's own on the slab route, every virtual otherwise
      class(trc_rccsd_update_t), intent(in) :: this
      integer, intent(in) :: nv
      integer :: n

      n = merge(this%slab%ncol, nv, this%lamp_own)
   end function lamp_columns

   subroutine update_set_share(this, comm, lead, lo, hi)
      !! Cuts the ladder over the ranks of `comm`: rank r runs the passes d = lo(r+1)..hi(r+1) (an empty range has
      !! hi < lo). `lead` is the rank that holds the sum and runs `step`. Needs the half form; `init` first. The ranges
      !! are not checked here (the ladder checks its own, and a rank's refusal is agreed).
      class(trc_rccsd_update_t), intent(inout) :: this
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: lead
      integer, intent(in) :: lo(:), hi(:)

      logical :: fits

      call this%status%clear()
      if (this%stamp == 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: set_share before init")
         return
      end if
      if (lead .and. this%follower_init) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: set_share(lead) on an update initialised as a follower "// &
                              "(it has no W or T1/T2 packs)")
         return
      end if
      if (this%ls%form /= RCCSD_LADDER_HALF) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the ladder can be shared over ranks in the half form only")
         return
      end if
      if (this%layout%nranks /= comm%size() .or. .not. allocated(this%red)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: set_share needs the communicator given to init "// &
                              "(the partial sums are cut by it)")
         return
      end if
      if (size(lo) /= comm%size() .or. size(hi) /= comm%size()) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: set_share needs one range per rank")
         return
      end if
      ! the slab route sends no amplitudes down (the start is formed per slab and the DIIS gives every rank its own columns):
      ! no staging array of o v (o v + 1)/2 doubles
      if (.not. this%slab_route) then
         call this%xf%init(this%no, this%nv, fits)
         if (.not. fits .and. this%xf%status%has_error()) then
            call this%status%set(ERROR_VALIDATION, this%xf%status%get_message())
            return
         end if
         if (.not. fits) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the transfer staging array does not fit "// &
                                 "(bytes above the free device memory or 64 bits) or could not be allocated")
            return
         end if
      end if
      this%comm = comm
      this%lead = lead
      this%range_lo = lo
      this%range_hi = hi
      this%ls%d_lo = lo(comm%rank() + 1)
      this%ls%d_hi = hi(comm%rank() + 1)
      this%distributed = .true.
   end subroutine update_set_share

   subroutine update_set_ranges(this, lo, hi)
      !! Replaces every rank's d range of the ladder after `set_share`, with the ranges of the slab form (trc_rccsd_share, `rows`),
      !! which are known only once `slab_commit` has run. Not collective: every rank must give the same table, which is a function
      !! of data every rank holds. The ladder was planned over 1..nv by `init`, and nothing else is sized from a range (the
      !! history and the slabs are cut by the layout), so only the ranges and this rank's pass range change. Between iterations.
      class(trc_rccsd_update_t), intent(inout) :: this
      integer, intent(in) :: lo(:), hi(:)

      call this%status%clear()
      if (.not. this%distributed .or. .not. allocated(this%range_lo)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: set_ranges before set_share")
         return
      end if
      if (size(lo) /= size(this%range_lo) .or. size(hi) /= size(this%range_hi)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: set_ranges needs one range per rank")
         return
      end if
      this%range_lo = lo
      this%range_hi = hi
      this%ls%d_lo = lo(this%comm%rank() + 1)
      this%ls%d_hi = hi(this%comm%rank() + 1)
   end subroutine update_set_ranges

   subroutine update_slab_enable(this, ints, ok)
      !! The slab form of the new t2 (module header, SLABS), after `set_share`: the layout of the exchanges (the transpose), the
      !! exchange buffers, the one slab `t2s`, a follower's lam, n1, bovp, u and sm1, the work arrays of the ring rows no idle
      !! array holds, the raw rows of b_vv of the own virtuals and their dressed copy `ls%bown`. Every one is an allocation of
      !! its own (nothing is lent), counted in the ledger the update checked at `init` (trc_rccsd_ledger), so a refusal here is
      !! an allocation that failed in spite of it. NOT collective: a refusal (the reason in `status`; the arrays made so far are
      !! the update's, freed by `release`) is for the caller to agree across the ranks, which then END the run (there is no
      !! whole form to go back to). Needs `init(slab_route)`, `set_share`, the half form and a tau with the pair symmetry.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      logical, intent(out) :: ok

      integer :: no, nv, nb, stat
      logical :: okx, own_f1, own_p2
      integer(int64) :: nf1, nr, np2, need, n1len, n1plen

      ok = .false.
      call this%status%clear()
      if (this%slab_t2) then
         ok = .true.
         return
      end if
      if (.not. this%slab_route .or. .not. this%distributed .or. this%stamp == 0 .or. .not. this%tau_symmetric .or. &
          this%ls%form /= RCCSD_LADDER_HALF) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the slab form needs init(slab_route), set_share, the half "// &
                              "form and a pair-symmetric start")
         return
      end if
      no = this%no
      nv = this%nv
      nb = this%layout%nb(this%comm%rank())
      call this%ex%init(this%comm, no, nv, okx)
      if (.not. okx) then
         call this%status%set(ERROR_VALIDATION, this%ex%status%get_message())
         return
      end if
      ! Every device allocation below is preceded by this one fit check (a failed `enter data create` aborts under nvfortran, and
      ! between `init`'s ledger check and here the rank may have allocated what the ledger does not count): the arrays of this
      ! routine, as the ledger counts them, against the memory free NOW. The exchange buffers made by `ex%init` above have
      ! their own check.
      call rows_plan(this, ints, nf1, nr, np2, own_f1, own_p2)
      need = int(no, int64)*no*nv*nb + 2_int64*max(this%ex%max_slab, 1_int64)
      call rccsd_w_slab_scratch_sizes(no, nv, ints%naux, this%slab%ncol, n1len, n1plen)
      if (this%follower_init) then
         need = need + int(no, int64)*no*no*nv + n1len + ints%naux + int(no, int64)*no*no*this%slab%ncol
      else
         need = need + n1len + n1plen
      end if
      if (own_f1) need = need + nf1
      if (own_p2) need = need + np2
      if (this%slab%ncol > 0) need = need + 2_int64*nv*this%slab%ncol*ints%naux
      if (.not. device_memory_fits(this%status, "trc_rccsd_update: the slab form's arrays (the new t2 slab, visiting slabs, "// &
                                   "rows and their work arrays; o "//to_string(no)//", v "//to_string(nv)//", "// &
                                   to_string(this%slab%ncol)//" columns)", 8_int64*need)) return
      allocate (this%t2s(no, no, nv, nb), stat=stat)
      if (stat /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the new t2 slab could not be allocated")
         return
      end if
      !$acc enter data create(this%t2s)
      allocate (this%vis(max(this%ex%max_slab, 1_int64), 2), stat=stat)
      if (stat /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the visiting slabs of the ring pass could not be allocated")
         return
      end if
      !$acc enter data create(this%vis)
      if (this%follower_init) then
         call alloc_follower_slab(this, ints, stat)
         if (stat /= 0) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the follower's slab arrays could not be allocated")
            return
         end if
      else
         ! the first rank's N1 of its own columns and the T1 term's Y (its scratch holds neither on this route)
         call this%scr%alloc_front(5, n1len, stat)
         if (stat == 0) call this%scr%alloc_front(3, n1plen, stat)
         if (stat /= 0) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: N1 of the own columns could not be allocated")
            return
         end if
      end if
      call alloc_rows_own(this, own_f1, own_p2, nf1, np2, stat)
      if (stat /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the work arrays of the ring rows could not be allocated")
         return
      end if
      ! filled on the device from the whole b_vv where it is mapped (a streamed run maps it for the setups), else from the host copy
      call rccsd_ints_keep_rows(ints, this%slab, this%vv_rows, stat)
      if (stat /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the raw rows of b_vv of the slab could not be made")
         return
      end if
      ! the dressed copy of those rows, v ncol naux, which the owned ladder meets the visiting panels with
      if (this%slab%ncol > 0) then
         call rccsd_ladder_owned_alloc(this%ls, int(nv, int64)*this%slab%ncol*ints%naux, stat)
         if (stat /= 0) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the dressed own rows of the ladder could not be allocated")
            return
         end if
      end if
      ok = .true.
   end subroutine update_slab_enable

   subroutine rows_plan(this, ints, nf1, nr, np2, own_f1, own_p2)
      !! Which work arrays of the ring rows (`slab_window`) a rank must own, and their sizes: f1 (`nf1`) lives in scr%n1p and p2
      !! (`np2`) in scr%n1, which are sized to hold them (`rccsd_w_slab_scratch_sizes`), so none is owned;
      !! da and xa (`nr` each) are the two slabs of lad%h. The
      !! others are allocations of their own (`alloc_rows_own`). r and w1 are scr%pack1 (a slab), p1 is scr%lq (a follower, or
      !! the first rank of the slab form). Nothing for a rank without columns.
      class(trc_rccsd_update_t), intent(in) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      integer(int64), intent(out) :: nf1, nr, np2
      logical, intent(out) :: own_f1, own_p2

      integer(int64) :: np1, n1len, n1plen

      nf1 = 0_int64
      nr = 0_int64
      np2 = 0_int64
      own_f1 = .false.
      own_p2 = .false.
      if (this%slab%ncol <= 0) return
      call rccsd_w_wring_rows_sizes(this%no, this%nv, ints%naux, this%slab%ncol, nf1, nr, np1, np2)
      call rccsd_w_slab_scratch_sizes(this%no, this%nv, ints%naux, this%slab%ncol, n1len, n1plen)
      own_f1 = nf1 > n1plen
      own_p2 = np2 > n1len
   end subroutine rows_plan

   subroutine alloc_rows_own(this, own_f1, own_p2, nf1, np2, stat)
      !! The arrays `rows_plan` says this rank owns, allocated and mapped under their own names
      class(trc_rccsd_update_t), intent(inout) :: this
      logical, intent(in) :: own_f1, own_p2
      integer(int64), intent(in) :: nf1, np2
      integer, intent(out) :: stat

      stat = 0
      if (own_f1) then
         allocate (this%rows_f1(nf1), stat=stat)
         if (stat /= 0) return
         !$acc enter data create(this%rows_f1)
      end if
      if (own_p2) then
         allocate (this%rows_p2(np2), stat=stat)
         if (stat /= 0) return
         !$acc enter data create(this%rows_p2)
      end if
   end subroutine alloc_rows_own

   subroutine rows_free(this)
      !! Frees the ring rows' own work arrays and the raw rows of b_vv (host and device)
      class(trc_rccsd_update_t), intent(inout) :: this

      if (allocated(this%rows_f1)) then
         !$acc exit data delete(this%rows_f1)
         deallocate (this%rows_f1)
      end if
      if (allocated(this%rows_p2)) then
         !$acc exit data delete(this%rows_p2)
         deallocate (this%rows_p2)
      end if
      call rccsd_ints_drop_rows(this%vv_rows)
      call rccsd_ladder_owned_free(this%ls)
   end subroutine rows_free

   subroutine alloc_follower_slab(this, ints, stat)
      !! What a follower's slab terms read: lam, n1, u and sm1 (o^3 ncol), each an allocation of its own
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      integer, intent(out) :: stat

      integer :: no, nv
      integer(int64) :: n1len, n1plen, o3v

      stat = 0
      no = this%no
      nv = this%nv
      call rccsd_w_slab_scratch_sizes(no, nv, ints%naux, this%slab%ncol, n1len, n1plen)
      o3v = int(no, int64)*no*no*merge(this%slab%ncol, nv, this%scr%lam_own)
      call this%scr%alloc_front(4, o3v, stat)
      if (stat /= 0) return
      call rccsd_inter_pack_lam(ints, this%scr)
      call this%scr%alloc_front(5, n1len, stat)
      if (stat /= 0) return
      call this%scr%alloc_front(7, int(ints%naux, int64), stat)
      if (stat /= 0) return
      allocate (this%sm1(int(no, int64)*no*no*this%slab%ncol), stat=stat)
      if (stat /= 0) return
      !$acc enter data create(this%sm1)
   end subroutine alloc_follower_slab

   subroutine update_slab_commit(this)
      !! After every rank's `slab_enable` succeeded (agreed): the slab form is on. The first rank's pack1 is a slab (from
      !! `init` with `slab_route`); it no longer writes `newamps%t2` (module header, SLABS).
      class(trc_rccsd_update_t), intent(inout) :: this

      if (.not. allocated(this%t2s)) return
      this%slab_t2 = .true.
   end subroutine update_slab_commit

   function rccsd_update_tile_cap(ints, lopts, myrank, nranks, comm) result(cap)
      !! COLLECTIVE over `comm`, EVERY rank of the slab route, called by the driver before any rank sets up (a rank that
      !! refuses early must not leave the others in this call). Bounds the owned ladder's dressed tile and visiting panel
      !! (`tile_cap_bytes` of the ladder options) by the free device memory of the SLOWEST rank (`rccsd_update_tile_report`
      !! of each; the least is taken, one allreduce). The plan is then a function of the sizes, the options and that one
      !! number. The result is 0 (no cap) when the device memory is unknown (host build), or the caller chose the tile
      !! (`c_tile`) or a budget (`budget_bytes`): a rank that has nothing to report still takes part in the call. The caller
      !! puts it into the `tile_cap_bytes` of the options it gives `init`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_ladder_options_t), intent(in) :: lopts
      integer, intent(in) :: myrank, nranks
      type(comm_t), intent(in), optional :: comm
      integer(int64) :: cap

      real(dp) :: report

      report = rccsd_update_tile_report(ints%no, ints%nv, ints%naux, ints%own_cols, lopts, myrank, nranks, &
                                        device_memory_free_bytes())
      if (present(comm)) call rccsd_mpi_min_value(comm, report)
      cap = 0
      if (report < huge(0.0_dp)) cap = max(1_int64, int(report, int64))
   end function rccsd_update_tile_cap

   function rccsd_update_tile_report(no, nv, naux, own_cols, lopts, myrank, nranks, free) result(report)
      !! What this rank offers the tile arrays of the owned ladder, in bytes: TILE_FREE_FRACTION of the `free` device bytes
      !! its other ledger items leave (the tile arrays are the only ones the plan can shrink; the ledger's own `late` items
      !! are reserved too). `huge` when there is nothing to report: `free` unknown (negative), the tile or a budget chosen by
      !! the caller, or a ledger that cannot be made. Not collective
      integer, intent(in) :: no, nv, naux, myrank, nranks
      logical, intent(in) :: own_cols
      type(trc_rccsd_ladder_options_t), intent(in) :: lopts
      integer(int64), intent(in) :: free
      real(dp) :: report

      type(trc_rccsd_ledger_spec_t) :: spec
      type(trc_rccsd_ledger_t) :: led

      report = huge(0.0_dp)
      if (free >= 0 .and. lopts%c_tile <= 0 .and. lopts%budget_bytes <= 0) then
         spec = trc_rccsd_ledger_spec_t(no=no, nv=nv, naux=naux, nranks=nranks, rank=myrank, ints_own=own_cols, ladder=lopts)
         call rccsd_ledger_slab(spec, led)
         ! what is left for what no ledger item holds (the cuBLAS workspaces, the staging of a CUDA-aware transfer, the
         ! transient of the partial sums, the batched GEMMs' pointer arrays) is a failed device allocation otherwise, which
         ! aborts
         if (led%ok) report = TILE_FREE_FRACTION*real(max(free - (led%total + led%late - led%tile_bytes), 0_int64), dp)
      end if
   end function rccsd_update_tile_report

   function slab_fits(this, ints, myrank, nranks, total) result(fits)
      !! The slab route's one memory decision, before anything is allocated: this rank's ledger (trc_rccsd_ledger, every array
      !! `init`, `set_share` and `slab_enable` allocate) against the free device memory. False, with the reason in `status` (the
      !! update is released), when it does not fit: the bytes it needs and the bytes free, and what to run instead. There is no
      !! whole form to fall back to (module header, SLAB ROUTE). The ledger is logged at the verbose level by the first rank.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      integer, intent(in) :: myrank, nranks
      integer(int64), intent(out) :: total
      logical :: fits

      type(trc_rccsd_ledger_spec_t) :: spec
      type(trc_rccsd_ledger_t) :: led
      integer :: k
      integer(int64) :: free, need, need_row
      logical :: row_ok

      fits = .true.
      spec = trc_rccsd_ledger_spec_t(no=ints%no, nv=ints%nv, naux=ints%naux, nranks=nranks, rank=myrank, &
                                       ints_own=ints%own_cols, ladder=this%lopts)
      call rccsd_ledger_slab(spec, led)
      total = led%total
      if (.not. led%ok) return
      if (.not. this%lopts%quiet) then
         do k = 1, led%n
            call global_logger%verbose("  rccsd: slab ledger, rank "//to_string(myrank)//": "//trim(led%items(k)%name)//" "// &
                                       to_string(real(led%items(k)%bytes, dp)/1.0e9_dp, "f0.3")//" GB")
         end do
         call global_logger%verbose("  rccsd: slab ledger, rank "//to_string(myrank)//": total "// &
                                    to_string(real(total, dp)/1.0e9_dp, "f0.3")//" GB, plus "// &
                                    to_string(real(led%late, dp)/1.0e9_dp, "f0.3")//" GB the DIIS history takes after it")
      end if
      free = device_memory_free_bytes()
      ! what the plan needs as it is, and, where the agreed cap offers the tile (the caller chose neither c_tile nor a budget),
      ! the one rule of the refusal advice (`rccsd_ledger_rank_need`): the one-row tile within TILE_FREE_FRACTION of what the
      ! other items leave. The stricter of the two, so the reserve the cap keeps is kept
      need = total + led%late
      if (this%lopts%c_tile <= 0 .and. this%lopts%budget_bytes <= 0) then
         call rccsd_ledger_rank_need(spec, need_row, row_ok)
         if (row_ok) need = max(need, need_row - led%early)
      end if
      if (free < 0 .or. need <= free) return
      fits = .false.
      call fail_text(this, "trc_rccsd_update: the slab form of the update on rank "//to_string(myrank)//" of "// &
                     to_string(nranks)//" needs "//to_string(need)//" bytes ("// &
                     to_string(real(need, dp)/1.0e9_dp, "f0.3")// &
                     " GB) of device memory and "//to_string(free)//" bytes ("//to_string(real(free, dp)/1.0e9_dp, "f0.3")// &
                     " GB) are free."//rccsd_ledger_refusal_advice(spec, free))
   end function slab_fits

   subroutine fail_text(this, text)
      !! `fail` with a text
      class(trc_rccsd_update_t), intent(inout) :: this
      character(len=*), intent(in) :: text

      type(error_t) :: refusal

      call refusal%set(ERROR_VALIDATION, text)
      call fail(this, refusal)
   end subroutine fail_text

   subroutine donor_sizes(this, have)
      !! The sizes of the arrays that can be lent while they are idle: 1 taut, 2 ctile, 3 cbuf, 4 w2, 5 gmat, 6 ovpack, 7 zmat,
      !! 8 cmat of the ladder scratch (0 where not allocated). The transfer
      !! staging (`xf%stage`) is not one: `set_share` makes it, after `init` has sized the donors, so it never exists here
      class(trc_rccsd_update_t), intent(in) :: this
      integer(int64), intent(out) :: have(NDONOR)

      have = 0_int64
      if (allocated(this%ls%taut)) have(1) = size(this%ls%taut, kind=int64)
      if (allocated(this%ls%ctile)) have(2) = size(this%ls%ctile, kind=int64)
      if (allocated(this%ls%cbuf)) have(3) = size(this%ls%cbuf, kind=int64)
      if (allocated(this%ls%w2)) have(4) = size(this%ls%w2, kind=int64)
      if (allocated(this%ls%gmat)) have(5) = size(this%ls%gmat, kind=int64)
      if (allocated(this%ls%ovpack)) have(6) = size(this%ls%ovpack, kind=int64)
      if (allocated(this%ls%zmat)) have(7) = size(this%ls%zmat, kind=int64)
      if (allocated(this%ls%cmat)) have(8) = size(this%ls%cmat, kind=int64)
   end subroutine donor_sizes

   function best_fit(have, used, need) result(j)
      !! The unused donor with the fewest elements that still has `need` (0: none; `used` marks it)
      integer(int64), intent(in) :: have(NDONOR)
      logical, intent(inout) :: used(NDONOR)
      integer(int64), intent(in) :: need
      integer :: j

      integer :: k

      j = 0
      do k = 1, NDONOR
         if (used(k) .or. have(k) < need .or. have(k) == 0) cycle
         if (j == 0) then
            j = k
         else if (have(k) < have(j)) then
            j = k
         end if
      end do
      if (j > 0) used(j) = .true.
   end function best_fit

   subroutine follower_front_arrays(this, ints, refusal, may_lend)
      !! The arrays of a follower's partial sums that are not borrowed: Woooo's buffer and the T1 sum (small), and, for each
      !! of pack1 (o^2 v ncol), lq (the same), n1p (o v naux) and lamp (o^3 v), an allocation of its own only when no idle
      !! array of the ladder scratch is big enough to be lent it (`donor`): the idle ones are taut (o^2 v^2), ctile (v c_tile naux),
      !! cbuf, w2 and gmat (o^3 v), and the dressing's ovpack, zmat and cmat, dead between the iterations' partial sums and
      !! the ladder passes. The smallest that fits each, the largest need first, each donor lent once (`best_fit`): the big
      !! ones stay free for the slab form's arrays (`slab_enable`).
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(error_t), intent(out) :: refusal
      logical, intent(in) :: may_lend

      integer, parameter :: NNEED = 4
      integer(int64) :: own, n1len
      integer(int64) :: need(NNEED)
      integer(int64) :: have(NDONOR)
      logical :: used(NDONOR)
      integer :: no, nv, k, lf1, lc1, lf2, lnc

      no = this%no
      nv = this%nv
      need = [int(no, int64)*no*nv*this%slab%ncol, int(no, int64)*no*nv*this%slab%ncol, int(no, int64)*nv*ints%naux, &
              int(no, int64)*no*no*lamp_columns(this, nv)]
      if (this%slab_route) call rccsd_w_slab_scratch_sizes(no, nv, ints%naux, this%slab%ncol, n1len, need(3))
      call donor_sizes(this, have)
      used = .false.
      this%donor = 0
      own = int(no, int64)*no*no*no + int(no, int64)*nv
      do k = 1, NNEED
         if (may_lend) this%donor(k) = best_fit(have, used, need(k))
         if (this%donor(k) == 0) own = own + need(k)
      end do
      if (.not. device_memory_fits(refusal, "trc_rccsd_update: the follower's buffers of the partial sums (o "//to_string(no)// &
                                   ", v "//to_string(nv)//")", 8_int64*own)) return
      allocate (this%wbuf(no*no*no*no), this%t1buf(no*nv))
      !$acc enter data create(this%wbuf, this%t1buf)
      if (this%donor(1) == 0) call this%scr%alloc_front(1, need(1))
      if (this%donor(2) == 0) call this%scr%alloc_front(2, need(2))
      if (this%donor(3) == 0) call this%scr%alloc_front(3, need(3))
      if (this%donor(4) == 0) then
         allocate (this%lamp(need(4)))
         !$acc enter data create(this%lamp)
         call lamp_triple(this, ints, lf1, lc1, lf2, lnc)
         call kernel_pack_lamp_ooov(no, lamp_columns(this, nv), lf1, lc1, lf2, lnc, ints%ooov, this%lamp)
      end if
   end subroutine follower_front_arrays

   subroutine update_lend_front(this, ints, refill)
      !! A follower over ranks, outside the slab route: moves the idle ladder arrays chosen by `donor` in as pack1, lq, n1p and
      !! lamp (the same allocation, so its device mapping goes with it), and refills what they must hold: lq from lov, lamp from
      !! ooov (not with `refill` false). A rank without donors (every rank of the slab route, which lends nothing), or already
      !! lent, does nothing. `return_front` hands them back, on every path.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      logical, intent(in), optional :: refill

      logical :: fresh
      integer :: lf1, lc1, lf2, lnc

      if (this%lent .or. all(this%donor == 0)) return
      if (this%donor(1) > 0) call move_donor(this%ls, this%donor(1), this%scr%pack1, .true.)
      if (this%donor(2) > 0) call move_donor(this%ls, this%donor(2), this%scr%lq, .true.)
      if (this%donor(3) > 0) call move_donor(this%ls, this%donor(3), this%scr%n1p, .true.)
      if (this%donor(4) > 0) call move_donor(this%ls, this%donor(4), this%lamp, .true.)
      this%lent = .true.
      fresh = .true.
      if (present(refill)) fresh = refill
      ! the refills read the integrals: not when they were rebuilt or released since `init` (the iteration is refused, agreed,
      ! and the borrowed arrays go back unchanged)
      if (this%stamp == 0 .or. ints%stamp /= this%stamp .or. .not. allocated(ints%ooov)) return
      if (.not. fresh) return
      if (this%donor(2) > 0) call rccsd_inter_pack_lq(this%scr)
      if (this%donor(4) > 0) then
         call lamp_triple(this, ints, lf1, lc1, lf2, lnc)
         call kernel_pack_lamp_ooov(this%no, lamp_columns(this, this%nv), lf1, lc1, lf2, lnc, ints%ooov, this%lamp)
      end if
   end subroutine update_lend_front

   subroutine lamp_triple(this, ints, f1, c1, f2, nvc)
      !! How `kernel_pack_lamp_ooov` indexes ooov's last index for the columns `lamp` holds: the slab's own (read through
      !! `rccsd_ints_ooov_cols`) or every virtual
      class(trc_rccsd_update_t), intent(in) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      integer, intent(out) :: f1, c1, f2, nvc

      if (this%lamp_own) then
         call rccsd_ints_ooov_cols(ints, this%slab, f1, c1, f2, nvc)
      else
         f1 = 1
         c1 = this%nv
         f2 = this%nv + 1
         nvc = this%nv
      end if
   end subroutine lamp_triple

   subroutine update_return_front(this)
      !! Gives the lent arrays back to the ladder scratch (nothing when none is lent)
      class(trc_rccsd_update_t), intent(inout) :: this

      if (.not. this%lent) return
      if (this%donor(1) > 0) call move_donor(this%ls, this%donor(1), this%scr%pack1, .false.)
      if (this%donor(2) > 0) call move_donor(this%ls, this%donor(2), this%scr%lq, .false.)
      if (this%donor(3) > 0) call move_donor(this%ls, this%donor(3), this%scr%n1p, .false.)
      if (this%donor(4) > 0) call move_donor(this%ls, this%donor(4), this%lamp, .false.)
      this%lent = .false.
   end subroutine update_return_front

   subroutine move_donor(ls, which, tgt, forward)
      !! forward: the idle array `which` (1 taut, 2 ctile, 3 cbuf, 4 w2, 5 gmat, 6 ovpack, 7 zmat, 8 cmat of the ladder scratch)
      !! becomes `tgt`; else back
      type(trc_rccsd_lscratch_t), intent(inout) :: ls
      integer, intent(in) :: which
      real(dp), allocatable, intent(inout) :: tgt(:)
      logical, intent(in) :: forward

      select case (which)
      case (1)
         if (forward) then
            call move_alloc(ls%taut, tgt)
         else
            call move_alloc(tgt, ls%taut)
         end if
      case (2)
         if (forward) then
            call move_alloc(ls%ctile, tgt)
         else
            call move_alloc(tgt, ls%ctile)
         end if
      case (3)
         if (forward) then
            call move_alloc(ls%cbuf, tgt)
         else
            call move_alloc(tgt, ls%cbuf)
         end if
      case (4)
         if (forward) then
            call move_alloc(ls%w2, tgt)
         else
            call move_alloc(tgt, ls%w2)
         end if
      case (5)
         if (forward) then
            call move_alloc(ls%gmat, tgt)
         else
            call move_alloc(tgt, ls%gmat)
         end if
      case (6)
         if (forward) then
            call move_alloc(ls%ovpack, tgt)
         else
            call move_alloc(tgt, ls%ovpack)
         end if
      case (7)
         if (forward) then
            call move_alloc(ls%zmat, tgt)
         else
            call move_alloc(tgt, ls%zmat)
         end if
      case (8)
         if (forward) then
            call move_alloc(ls%cmat, tgt)
         else
            call move_alloc(tgt, ls%cmat)
         end if
      case default
         error stop "trc_rccsd_update: move_donor: no such donor"
      end select
   end subroutine move_donor

   subroutine fail(this, source)
      !! Copies a refusal into `this%status` and frees what `init` had allocated so far
      class(trc_rccsd_update_t), intent(inout) :: this
      type(error_t), intent(in) :: source

      character(len=:), allocatable :: text

      text = source%get_message()
      call this%release()
      call this%status%set(ERROR_VALIDATION, text)
   end subroutine fail

   subroutine update_release(this)
      !! Frees host and device copies of everything; safe on an empty type
      class(trc_rccsd_update_t), intent(inout) :: this

      call this%return_front()   ! lent arrays go back under their own names before anything is deleted
      if (allocated(this%t2s)) then
         !$acc exit data delete(this%t2s)
         deallocate (this%t2s)
      end if
      if (allocated(this%vis)) then
         !$acc exit data delete(this%vis)
         deallocate (this%vis)
      end if
      call this%ex%release()
      call rows_free(this)
      this%slab_t2 = .false.
      this%slab_route = .false.
      this%lamp_own = .false.
      this%may_lend = .true.
      if (allocated(this%lamp)) then
         !$acc exit data delete(this%lamp)
         deallocate (this%lamp)
      end if
      if (allocated(this%sm1)) then
         !$acc exit data delete(this%sm1)
         deallocate (this%sm1)
      end if
      if (allocated(this%sm2)) then
         !$acc exit data delete(this%sm2)
         deallocate (this%sm2)
      end if
      if (allocated(this%wbuf)) then
         !$acc exit data delete(this%wbuf)
         deallocate (this%wbuf)
      end if
      if (allocated(this%t1buf)) then
         !$acc exit data delete(this%t1buf)
         deallocate (this%t1buf)
      end if
      if (allocated(this%red)) deallocate (this%red)
      call this%inter%release()
      call this%scr%release()
      call this%w%release()
      call this%ws%release()
      call this%lad%release()
      call this%ls%release()
      call this%xf%release()
      if (allocated(this%range_lo)) deallocate (this%range_lo, this%range_hi)
      this%no = 0
      this%nv = 0
      this%stamp = 0
      this%distributed = .false.
      this%follower_init = .false.
      this%lead = .true.
      this%agreed_stop = .false.
      this%inject_at = 0
      this%nagree = 0
      this%layout = trc_rccsd_layout_t()
      this%donor = 0
      this%lent = .false.
      this%whole = .true.
      this%lopts = trc_rccsd_ladder_options_t()
      this%slab = trc_rccsd_dslab_t()
   end subroutine update_release

   function step_ready(this, ints, amps, newamps) result(ok)
      !! True when `init` ran for these integrals and the amplitudes have their sizes; else `this%status` says which not
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps, newamps
      logical :: ok

      ok = .false.
      if (this%stamp == 0 .or. .not. allocated(this%lamp)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: step before init")
         return
      end if
      if (.not. allocated(ints%b_ov) .or. .not. ints%has_vv() .or. ints%stamp == 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the integral blocks are not built")
         return
      end if
      if (ints%stamp /= this%stamp) then
         call this%status%set(ERROR_VALIDATION, STALE_MSG)
         return
      end if
      if (.not. this%whole .and. .not. this%slab_t2) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: initialised for the slab form (no W) and the slab form is "// &
                              "not on: slab_enable and slab_commit first")
         return
      end if
      ! the slab form never writes newamps%t2: its t1 is all it needs
      ! the amplitudes of the slab route are t1 and the rank's own columns `t2own`: there is no whole t2
      if (.not. allocated(amps%t1) .or. .not. allocated(newamps%t1) .or. &
          (.not. allocated(amps%t2) .and. .not. (this%slab_t2 .and. allocated(amps%t2own))) .or. &
          (.not. allocated(newamps%t2) .and. .not. this%slab_t2)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the amplitudes are not initialised")
         return
      end if
      if (amps%no /= ints%no .or. amps%nv /= ints%nv .or. newamps%no /= ints%no .or. newamps%nv /= ints%nv .or. &
          t2_size_wrong(this, amps, ints) .or. &
          size(amps%t1, kind=int64) /= int(ints%no, int64)*ints%nv .or. &
          size(newamps%t1, kind=int64) /= int(ints%no, int64)*ints%nv) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: (no, nv) differ between integrals and amplitudes")
         return
      end if
      if (allocated(newamps%t2)) then
         if (size(newamps%t2, kind=int64) /= int(ints%no, int64)*ints%no*ints%nv*ints%nv) then
            call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: (no, nv) differ between integrals and amplitudes")
            return
         end if
      end if
      ok = .true.
   end function step_ready

   function t2_size_wrong(this, amps, ints) result(wrong)
      !! The amplitudes' t2 has not the size the integrals say: the whole array (o o v v) off the slab route, `t2own` (o o v ncol)
      !! on it
      type(trc_rccsd_update_t), intent(in) :: this
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_ints_t), intent(in) :: ints
      logical :: wrong

      wrong = .false.
      if (this%slab_t2 .and. allocated(amps%t2own)) then
         wrong = size(amps%t2own, kind=int64) /= int(ints%no, int64)*ints%no*ints%nv*this%slab%ncol
      else
         wrong = size(amps%t2, kind=int64) /= int(ints%no, int64)*ints%no*ints%nv*ints%nv
      end if
   end function t2_size_wrong

   function sub_failed(this) result(failed)
      !! True, with `this%status` set, when a module `step` drives reported a refusal
      class(trc_rccsd_update_t), intent(inout) :: this
      logical :: failed

      failed = .true.
      if (this%scr%status%has_error()) then
         call this%status%set(ERROR_VALIDATION, this%scr%status%get_message())
      else if (this%ws%status%has_error()) then
         call this%status%set(ERROR_VALIDATION, this%ws%status%get_message())
      else if (this%ls%status%has_error()) then
         call this%status%set(ERROR_VALIDATION, this%ls%status%get_message())
      else
         failed = .false.
      end if
   end function sub_failed

   pure function rccsd_update_t1_flops(no, nv, naux) result(flops)
      !! ---------------------------------------------------------------------
      !! the update
      !! ---------------------------------------------------------------------
      !! Flops of the GEMMs of `t1_equation` (the small T1 kernel, the packs and the denominator are not counted):
      !!   Y = ycomb b_ov (o v, naux, o v)      2 o^2 v^2 naux    Y b_vv^T (o, v, v naux)   2 o v^2 naux
      !!   lam term (o, v, o o v)               2 o^3 v^2
      integer, intent(in) :: no, nv, naux
      integer(int64) :: flops

      flops = rccsd_steps_gemm_flops(no*nv, naux, no*nv) + rccsd_steps_gemm_flops(no, nv, nv*naux) + &
              rccsd_steps_gemm_flops(no, nv, no*no*nv)
   end function rccsd_update_t1_flops

   pure function rccsd_update_t2_flops(no, nv, naux) result(flops)
      !! Flops of the GEMMs of the T2 equation without its rings: `t2_base_terms`, `t2_woooo_term`,
      !! `t2_one_body_terms` (the ladder is `rccsd_ladder_flops`'s). Shapes (m, n, k) x batch count:
      !!   A: b_ov N1^T (o v, o v, naux)       2 o^2 v^2 naux  U: oovv t1 (o o, o, v) x v        2 o^3 v^2
      !!   A: term (o o, v, o) x v             2 o^3 v^2       B: ovov t1 (o, o, v) x o v        2 o^3 v^2
      !!   B: (o o v, v, o)                    2 o^3 v^2       Woooo tau (o o, v v, o o)         2 o^4 v^2
      !!   Lvv: (o o, v, v) x v                2 o^2 v^3       Loo: (o, o v v, o)                2 o^3 v^2
      integer, intent(in) :: no, nv, naux
      integer(int64) :: flops

      flops = rccsd_steps_gemm_flops(no*nv, no*nv, naux) + rccsd_steps_gemm_flops(no*no, no, nv, nv) + &
              rccsd_steps_gemm_flops(no*no, nv, no, nv) + rccsd_steps_gemm_flops(no, no, nv, no*nv) + &
              rccsd_steps_gemm_flops(no*no*nv, nv, no) + rccsd_steps_gemm_flops(no*no, nv*nv, no*no) + &
              rccsd_steps_gemm_flops(no*no, nv, nv, nv) + rccsd_steps_gemm_flops(no, no*nv*nv, no)
   end function rccsd_update_t2_flops

   pure function rccsd_update_ring_flops(no, nv) result(flops)
      !! Flops of the two ring GEMMs of `t2_ring_terms`, each (o v, o v, o v): 4 (o v)^3
      integer, intent(in) :: no, nv
      integer(int64) :: flops

      flops = 2_int64*rccsd_steps_gemm_flops(no*nv, no*nv, no*nv)
   end function rccsd_update_ring_flops

   subroutine update_step(this, ints, amps, newamps, la, stab)
      !! (newamps%t1, newamps%t2) = update(amps%t1, amps%t2), on the device (in the slab form `newamps%t2` is not written and
      !! may be absent: the new t2 is in the slabs `t2s`). `amps` must be on the device
      !! (`push` after a host edit) and is not written. A refusal is in `this%status` and nothing is written.
      !! With `stab` every stage is a step of that table (trc_rccsd_steps), timed at the same device syncs the
      !! stages always had, and its flops are added; without it nothing is timed or counted.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab

      type(timer_type) :: tc
      integer :: no, nv
      logical :: ok

      call clear_status(this)
      this%agreed_stop = .false.
      ok = step_ready(this, ints, amps, newamps)
      no = this%no
      nv = this%nv

      ! The three builders read `amps` and write only their own arrays; none of them is told about `newamps`. Over ranks
      ! the front is collective (the partial sums), so every rank takes it whatever `ok` says: a refused rank
      ! contributes zeros and the agreement below stops them all
      if (this%distributed) then
         call step_front_dist(this, ints, amps, newamps, la, stab, ok)
      else if (ok) then
         call step_front(this, ints, amps, la, stab, ok)
      end if
      ! THE LADDER IS ADDED LAST. Everything below up to the rings does not depend on it, and over ranks it is the
      ! part the other ranks compute: this rank does its own share and all of that meanwhile, and only then takes the
      ! sum. tau = t2 + t1 t1 has tau(j,i,d,c) = tau(i,j,c,d): the starting t2 (MP2) has it, every term of the t2
      ! equation keeps it and DIIS mixes such t2 linearly. Start amplitudes of the caller's may not: the driver checks
      ! them and clears the flag.
      ! the slab form's terms of this rank's own columns, the rows of W and of the rings among them, come BEFORE the ladder
      ! ladder (module header, SLABS): da and xa live in lad%h, which the transpose overwrites afterwards
      if (ok .and. this%slab_t2) call slab_window(this, ints, amps, la, stab, ok)
      ! the ring pass is collective: every rank takes it, whatever `ok` says
      if (this%slab_t2) call slab_ring_pass(this, ints, amps, la, stab, ok)
      if (ok) then
         if (this%slab_t2) then
            ok = .not. sub_failed(this)
         else if (this%distributed) then
            call own_share(this, ints, amps, la, stab, ok)
         else
            call move_alloc(this%ws%b1, this%ls%taut)
            call rccsd_ladder_build(ints, amps, this%inter, this%lad, this%ls, la, stab, tau_symmetric=this%tau_symmetric)
            call move_alloc(this%ls%taut, this%ws%b1)
            ok = .not. sub_failed(this)
         end if
      end if
      if (ok) then
         call step_amplitude_terms(this, ints, amps, newamps, la, stab)
         ok = .not. sub_failed(this)
      end if
      ! over ranks: the one agreement on failure and the partial ladders of the other ranks (every rank arrives here)
      if (this%distributed) call ladder_over_ranks(this, ints, la, stab, ok)
      if (.not. ok) return
      ! the slab form finished inside `ladder_over_ranks` (the ladder and the transpose reach the owners there)
      if (this%slab_t2) return
      call rccsd_steps_open(stab, la, RCCSD_ST_T2, tc)
      call kernel_add_ladder(no, nv, this%lad%h, newamps%t2)
      ! the denominators divide the finished sum, so they follow the ladder; they belong to the T2 equation
      call kernel_denominator_t2(no, nv, ints%eps_o, ints%eps_v, newamps%t2)
      call rccsd_steps_close(stab, la, RCCSD_ST_T2, tc)
   end subroutine update_step

   subroutine clear_status(this)
      !! The status of this type and of the modules `step` drives
      class(trc_rccsd_update_t), intent(inout) :: this

      call this%status%clear()
      call this%scr%status%clear()
      call this%ws%status%clear()
      call this%ls%status%clear()
   end subroutine clear_status

   subroutine step_front(this, ints, amps, la, stab, ok)
      !! tau with the one-particle intermediates, then W; `ok` false (the reason in `this%status`) after a refusal
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(out) :: ok

      type(timer_type) :: tc

      ok = .false.
      call rccsd_steps_open(stab, la, RCCSD_ST_INTER, tc)
      call move_alloc(this%ws%b2, this%scr%lq)
      call rccsd_inter_pack_lq(this%scr)
      call rccsd_inter_one_particle(ints, amps, this%inter, this%scr, la)
      call move_alloc(this%scr%lq, this%ws%b2)
      if (sub_failed(this)) then
         call rccsd_steps_close(stab, la, RCCSD_ST_INTER, tc)  ! a refusal still closes the NVTX range
         return
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_INTER, tc, rccsd_inter_flops(this%no, this%nv, ints%naux))
      call rccsd_steps_open(stab, la, RCCSD_ST_W, tc)
      call rccsd_w_build_d(ints, amps, this%inter, this%w, this%ws, la)
      if (sub_failed(this)) then
         call rccsd_steps_close(stab, la, RCCSD_ST_W, tc)  ! a refusal still closes the NVTX range
         return
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_W, tc, rccsd_w_flops(this%no, this%nv, ints%naux))
      ok = .true.
   end subroutine step_front

   subroutine slab_ring_pass(this, ints, amps, la, stab, ok)
      !! THE RING PASS of the slab form (module header, SLABS), COLLECTIVE: every rank calls it in the same place of the iteration,
      !! whatever `ok` says and whether it owns columns (a refused rank and a rank without columns take every shift). Each rank
      !! gives its own slab `amps%t2own` and then, after each of the N - 1 shifts of `rccsd_exch_ring_shift`, the slab of the
      !! rank `rccsd_layout_ring_holder` names, to BOTH consumers before the next shift: the rows of the ring terms
      !! (`rccsd_slab_ring_rows_panel`, added into `t2s`) and the owned half ladder (`rccsd_ladder_owned_visiting`, the dressed
      !! own rows first, the t1 t1 correction after the last slab), both added into `t2s`. So no rank reads t2 outside its own
      !! slab and the slab it holds at the moment. The seconds in the shifts and the bytes sent are `ring_seconds`, `ring_bytes`.
      !! A shift that refused (a function of arguments every rank shares) ends the pass on every rank alike.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(inout) :: ok

      type(trc_rccsd_dslab_t) :: sh
      type(error_t) :: st
      type(timer_type) :: ts
      integer :: step, cur, nranks, rank, holder
      logical :: p2_own, mine

      this%ring_seconds = 0.0_dp
      this%ring_bytes = 0
      if (.not. allocated(amps%t2own) .or. .not. allocated(this%vis)) then
         error stop "trc_rccsd_update: the ring pass needs amps%t2own and the visiting buffers"
      end if
      nranks = this%comm%size()
      rank = this%comm%rank()
      mine = this%slab%ncol > 0
      p2_own = allocated(this%rows_p2)
      if (ok .and. mine) then
         this%ls%flops_pp = 0_int64
         this%ls%flops_dressing = 0_int64
         call rccsd_ladder_owned_prepare(ints, amps, this%slab, this%vv_rows, this%ls, la, stab)
         ok = .not. sub_failed(this)
      end if
      ! the ring rows' work arrays are lent for the pass: w1 is pack1 (a slab), w3 is p2 (scr%n1 or `rows_p2`)
      if (mine) then
         call move_alloc(this%scr%pack1, this%ring_wk%w1)
         call rows_p2_move(this, this%ring_wk%w3, p2_own, .true.)
      end if
      if (ok) call ring_consume(this, ints, amps, la, stab, this%slab, amps%t2own, ok)
      cur = 1
      do step = 0, nranks - 2
         call la%sync()
         call ts%start()
         call rccsd_exch_ring_shift(this%comm, this%ex, amps%t2own, this%vis, cur, step, st)
         call la%sync()
         this%ring_seconds = this%ring_seconds + ts%get_elapsed_time()
         if (st%has_error()) then
            ok = .false.
            this%agreed_stop = .true.
            call this%status%set(ERROR_VALIDATION, st%get_message())
            exit
         end if
         holder = rccsd_layout_ring_holder(rank, nranks, step)
         this%ring_bytes = this%ring_bytes + 8_int64*this%ex%lay%slab_elems(holder)
         sh = this%ex%lay%dslab(rccsd_layout_ring_holder(rank, nranks, step + 1))
         if (ok) call ring_consume(this, ints, amps, la, stab, sh, this%vis(1, cur), ok)
      end do
      if (mine) then
         call rows_p2_move(this, this%ring_wk%w3, p2_own, .false.)
         call move_alloc(this%ring_wk%w1, this%scr%pack1)
      end if
      if (ok .and. mine) then
         call rccsd_ladder_owned_correct(ints, amps, this%ls, la, this%t2s, stab)
         ok = .not. sub_failed(this)
      end if
      if (present(stab)) then
         if (stab%n >= RCCSD_ST_REDUCE) then
            call stab%add_time(RCCSD_ST_REDUCE, this%ring_seconds)
            call stab%add_bytes(RCCSD_ST_REDUCE, this%ring_bytes)
         end if
      end if
   end subroutine slab_ring_pass

   subroutine update_gather_t2(this, amps, ok)
      !! THE RESULT of the slab route, COLLECTIVE (every rank calls it, in the same place): the converged slabs `amps%t2own` of
      !! all ranks into the whole HOST `amps%t2` on every rank, which (T), the properties and the C API read. The slabs go
      !! round the ring of the iterations (`rccsd_exch_ring_shift`, N - 1 shifts, the visiting buffers `vis`), and each rank
      !! puts every slab it meets, its own first, at that rank's columns. The whole array is allocated here, on the host only
      !! and not mapped (`amps%map_t2` puts it on the device once the update's arrays are given back). `ok` false (the same on
      !! every rank: it follows from the allocation of the whole array, which every rank agrees on through the shifts' status
      !! only when a rank cannot allocate; such a rank still takes every shift) when the host array could not be made. The host
      !! copy of `t2own` is refreshed from the device first: the device wrote it.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_amps_t), intent(inout) :: amps
      logical, intent(out) :: ok

      type(trc_rccsd_dslab_t) :: sh
      type(error_t) :: st
      integer :: no, nv, step, cur, nranks, rank, holder, stat
      integer(int64) :: nvis
      logical :: place

      ok = .true.
      if (.not. this%slab_t2) return
      no = this%no
      nv = this%nv
      nranks = this%comm%size()
      rank = this%comm%rank()
      if (allocated(amps%t2)) then
         call amps%unmap_t2()
         if (size(amps%t2, 1) /= no .or. size(amps%t2, 4) /= nv) deallocate (amps%t2)
      end if
      if (.not. allocated(amps%t2)) allocate (amps%t2(no, no, nv, nv), stat=stat)
      place = allocated(amps%t2)
      ok = place
      if (place .and. this%slab%ncol > 0) then
         !$acc update self(amps%t2own)
         call place_slab(amps%t2, this%slab, amps%t2own, no, nv)
      end if
      cur = 1
      do step = 0, nranks - 2
         call rccsd_exch_ring_shift(this%comm, this%ex, amps%t2own, this%vis, cur, step, st)
         if (st%has_error()) then
            ok = .false.
            place = .false.
         end if
         holder = rccsd_layout_ring_holder(rank, nranks, step + 1)
         sh = this%ex%lay%dslab(holder)
         if (place .and. sh%ncol > 0) then
            ! the bound is a local: nvfortran 26.9 drops the passed-object descriptor of a type-bound call inside a data clause
            nvis = this%ex%lay%slab_elems(holder)
            !$acc update self(this%vis(1:nvis, cur))
            call place_slab(amps%t2, sh, this%vis(:, cur), no, nv)
         end if
      end do
   end subroutine update_gather_t2

   subroutine place_slab(t2, sl, slab, no, nv)
      !! The columns of the slab `sl` (its t2(o, o, v, ncol), a flat array) into the whole host t2, run by run of consecutive
      !! virtuals (`sl%merged`)
      real(dp), intent(inout) :: t2(:, :, :, :)
      type(trc_rccsd_dslab_t), intent(in) :: sl
      real(dp), intent(in) :: slab(*)
      integer, intent(in) :: no, nv

      integer :: nrun, k, c
      integer :: vfirst(2), vcount(2), col0(2)
      integer(int64) :: n3, off

      n3 = int(no, int64)*no*nv
      call sl%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         do c = 1, vcount(k)
            off = n3*(col0(k) + c - 1)
            t2(:, :, :, vfirst(k) + c - 1) = reshape(slab(off + 1:off + n3), [no, no, nv])
         end do
      end do
   end subroutine place_slab

   subroutine ring_consume(this, ints, amps, la, stab, sh, t2v, ok)
      !! The two consumers of one slab of the ring pass (`slab_ring_pass`): the slab `sh` (the layout of the rank that holds it)
      !! with its t2(o,o,v,nb) `t2v`. The rows of the ring terms take it in batches of at most ncol columns of one run of
      !! consecutive virtuals, the ladder in panels of at most c_tile. Not collective; a rank without columns does nothing.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      type(trc_rccsd_dslab_t), intent(in) :: sh
      real(dp), intent(in) :: t2v(*)
      logical, intent(inout) :: ok

      type(timer_type) :: tc
      integer(int64) :: nslab

      if (this%slab%ncol <= 0 .or. sh%ncol <= 0) return
      nslab = int(this%no, int64)*this%no*this%nv*this%slab%ncol
      call rccsd_steps_open(stab, la, RCCSD_ST_RING, tc)
      call ring_rows_run(this, sh, t2v, this%lad%h(1, 1, 1, 1), this%lad%h(1, 1, 1, this%slab%ncol + 1), nslab, la)
      if (this%ring_wk%status%has_error()) then
         ok = .false.
         call this%status%set(ERROR_VALIDATION, this%ring_wk%status%get_message())
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_RING, tc, merge(rccsd_slab_ring_rows_flops(this%no, this%nv, this%slab%ncol)* &
                                                                sh%ncol/this%nv, 0_int64, ok))
      if (.not. ok) return
      call rccsd_ladder_owned_visiting(ints, amps, sh, t2v, this%ls, la, this%t2s, stab)
      ok = .not. sub_failed(this)
   end subroutine ring_consume

   subroutine ring_rows_run(this, sh, t2v, da, xa, nslab, la)
      !! `rccsd_slab_ring_rows_panel` for every batch of the slab `sh` (runs of consecutive virtuals, at most ncol columns at a
      !! time), added into `t2s`; da, xa are the rows of D and Wvovo (`lad%h`'s two slabs)
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_dslab_t), intent(in) :: sh
      real(dp), intent(in) :: t2v(*)
      real(dp), intent(in) :: da(*), xa(*)
      integer(int64), intent(in) :: nslab
      type(trc_linalg_t), intent(in) :: la

      integer :: nrun, k, off, nb
      integer :: vfirst(2), vcount(2), col0(2)
      integer(int64) :: col_elems

      col_elems = int(this%no, int64)*this%no*this%nv
      call sh%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         off = 0
         do while (off < vcount(k))
            nb = min(this%slab%ncol, vcount(k) - off)
            call rccsd_slab_ring_rows_panel(trc_rccsd_panel_t(this%no, this%nv, vfirst(k) + off, nb), da(1:nslab), xa(1:nslab), &
                                            t2v(1 + col_elems*(col0(k) + off)), this%slab, this%ring_wk, la, this%t2s)
            if (this%ring_wk%status%has_error()) return
            off = off + nb
         end do
      end do
   end subroutine ring_rows_run

   subroutine own_share(this, ints, amps, la, stab, ok)
      !! The first rank's own share of the ladder with the t1 t1 correction already subtracted (the correction is linear,
      !! so it need not wait for the sum); `ok` false, the reason in `status`, after a refusal
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(out) :: ok

      ! W's b1 is lent as taut; the first rank without W (`whole` false) owns its taut
      if (this%whole) call move_alloc(this%ws%b1, this%ls%taut)
      call rccsd_ladder_partial(ints, amps, this%inter, this%lad, this%ls, la, stab, this%tau_symmetric)
      ok = .not. sub_failed(this)
      if (ok) call rccsd_ladder_correct(ints, amps, this%inter, this%lad, this%ls, la, stab, this%tau_symmetric)
      if (this%whole) call move_alloc(this%ls%taut, this%ws%b1)
      ok = .not. sub_failed(this)
   end subroutine own_share

   subroutine step_amplitude_terms(this, ints, amps, newamps, la, stab)
      !! The T1 equation and every term of the T2 equation but the ladder: the base terms, Woooo, the one-body terms,
      !! the rings (not in the slab form, which formed its terms in `slab_window`: only the T1 denominators are left).
      !! Nothing here reads the ladder, so over ranks they run while the other ranks compute theirs.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab

      type(timer_type) :: tc

      call rccsd_steps_open(stab, la, RCCSD_ST_T1, tc)
      if (this%distributed) then
         ! the front summed the terms over the ranks into newamps%t1: only the denominators remain
         call kernel_denominator_t1(this%no, this%nv, ints%eps_o, ints%eps_v, newamps%t1)
         call rccsd_steps_close(stab, la, RCCSD_ST_T1, tc)
      else
         call t1_equation(this, ints, amps, newamps, la)
         call rccsd_steps_close(stab, la, RCCSD_ST_T1, tc, rccsd_update_t1_flops(this%no, this%nv, ints%naux))
         ! a refusal of the T1 equation (b_vv off the device) leaves nothing after it to run on stale data; the caller reads it
         if (this%scr%status%has_error()) return
      end if
      ! the slab form formed S and the ring rows of its own columns in `slab_window`, before the ladder; nothing is left
      if (this%slab_t2) return
      call rccsd_steps_open(stab, la, RCCSD_ST_T2, tc)
      call t2_base_terms(this, ints, amps, newamps, la)
      call t2_woooo_term(this, newamps, la)
      call t2_one_body_terms(this, amps, newamps, la)
      call rccsd_steps_close(stab, la, RCCSD_ST_T2, tc, rccsd_update_t2_flops(this%no, this%nv, ints%naux))
      call rccsd_steps_open(stab, la, RCCSD_ST_RING, tc)
      call t2_ring_terms(this, amps, newamps, la)
      call rccsd_steps_close(stab, la, RCCSD_ST_RING, tc, rccsd_update_ring_flops(this%no, this%nv))
   end subroutine step_amplitude_terms

   subroutine ladder_over_ranks(this, ints, la, stab, ok)
      !! Collective over `this%comm`, called by every rank in the same place with `ok` true when nothing it did so far
      !! refused: ONE agreement on failure (a rank that refused anywhere before, in its share or in the first rank's other
      !! work, gives its reason to all; every rank leaves with `ok` false, its status set to that reason and
      !! `agreed_stop`), then the partial ladders go to the first rank: each follower with a nonempty range sends its
      !! one, the first rank adds them to its own on the device (trc_rccsd_xfer). The agreement is also the barrier: the
      !! seconds a rank spends in it are the others' work still running (step RCCSD_ST_WAIT).
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(inout) :: ok

      character(len=RCCSD_MPI_TEXT_LEN) :: text
      character(len=:), allocatable :: reason
      type(timer_type) :: tc
      logical :: anyone, timed
      integer :: f

      ! the test hook: this rank refuses in this one call, whatever it did before
      this%nagree = this%nagree + 1
      if (this%inject_at > 0 .and. this%nagree == this%inject_at .and. ok) then
         ok = .false.
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the injected refusal of iteration "// &
                              to_string(this%nagree))
      end if
      ! a step table without the rows of the transfers (RCCSD_MULTI_STEP_NAME) is a misuse: refused, through the
      ! agreement, and not written to
      timed = present(stab)
      if (timed) timed = stab%n >= RCCSD_NSTEP_MULTI
      if (present(stab) .and. .not. timed .and. ok) then
         ok = .false.
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: the step table has no rows for the transfers over "// &
                              "ranks (initialise it with RCCSD_MULTI_STEP_NAME)")
      end if
      text = ""
      if (.not. ok) then
         reason = this%status%get_message()
         text = "rank "//to_string(this%comm%rank())//": "//reason
         if (len_trim(reason) == 0) text = "rank "//to_string(this%comm%rank())//": the amplitude update refused"
      end if
      if (timed) call rccsd_steps_open(stab, la, RCCSD_ST_WAIT, tc)
      ! the collective call in a statement of its own
      anyone = rccsd_mpi_agree_text(this%comm, text, .not. ok)
      if (timed) call rccsd_steps_close(stab, la, RCCSD_ST_WAIT, tc)
      if (anyone) then
         ok = .false.
         this%agreed_stop = .true.
         call this%status%set(ERROR_VALIDATION, trim(text))
         return
      end if
      if (this%slab_t2) then
         call slab_exchange(this, ints, la, stab, timed)
         return
      end if
      if (timed) call rccsd_steps_open(stab, la, RCCSD_ST_REDUCE, tc)
      if (this%lead) then
         do f = 2, this%comm%size()
            if (this%range_hi(f) < this%range_lo(f)) cycle
            call rccsd_xfer_ladder_in(this%comm, this%xf, this%lad%h, f - 1, this%tau_symmetric, this%ws%r)
            if (timed) call stab%add_bytes(RCCSD_ST_REDUCE, rccsd_xfer_ladder_bytes(this%no, this%nv, this%tau_symmetric))
         end do
      else if (this%ls%d_hi >= this%ls%d_lo) then
         call rccsd_xfer_ladder_up(this%comm, this%xf, this%lad%h, this%tau_symmetric)
      end if
      if (timed) call rccsd_steps_close(stab, la, RCCSD_ST_REDUCE, tc)
   end subroutine ladder_over_ranks

   subroutine update_follow(this, ints, amps, la, stab)
      !! The part of an iteration a rank other than the first runs (module header, RANKS): tau of `amps` (on the device),
      !! then this rank's share of the ladder, the agreement and the send of `ladder_over_ranks`. `amps` is not written.
      !! A refusal is agreed with the other ranks: `agreed_stop` and the reason in `status`.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab

      type(timer_type) :: tc
      logical :: ok, empty

      call clear_status(this)
      this%agreed_stop = .false.
      ok = this%stamp /= 0 .and. this%distributed .and. ints%stamp == this%stamp
      if (.not. ok) call this%status%set(ERROR_VALIDATION, "trc_rccsd_update: follow before init and set_share, or after "// &
                                         "the integrals were rebuilt")
      if (ok) ok = allocated(amps%t1) .and. (allocated(amps%t2) .or. (this%slab_t2 .and. allocated(amps%t2own)))
      if (ok) ok = amps%no == ints%no .and. amps%nv == ints%nv
      if (.not. ok .and. .not. this%status%has_error()) call this%status%set(ERROR_VALIDATION, &
                                                                             "trc_rccsd_update: the amplitudes are not sized")
      ! tau and the partial sums (the first collective calls; every rank takes them). A follower with no virtual d and
      ! no ladder range was sent no amplitudes (trc_rccsd_dist) and builds nothing: it contributes zeros
      empty = this%ls%d_hi < this%ls%d_lo
      if (allocated(this%wbuf)) then
         call front_inter(this, ints, amps, la, stab, ok)
         call front_terms(this, ints, amps, this%t1buf, la, stab, ok)
      end if
      ! the slab form: Loo and Lvv, then this rank's terms of S and the ring rows of its own virtuals (`slab_window`), before
      ! its ladder passes
      if (this%slab_t2 .and. allocated(this%wbuf)) then
         if (ok .and. this%slab%ncol > 0) then
            call rccsd_steps_open(stab, la, RCCSD_ST_INTER, tc)
            if (.not. this%scr%lam_own) call rccsd_inter_loo(ints, amps, this%inter, this%scr, la)
            if (.not. sub_failed(this)) call lvv_or_n1_rows(this, ints, amps, la)
            ok = .not. sub_failed(this)
            call rccsd_steps_close(stab, la, RCCSD_ST_INTER, tc, merge(rccsd_inter_flops(this%no, this%nv, ints%naux) - &
                                                                       rccsd_inter_part_flops(this%no, this%nv, this%nv), &
                                                                       0_int64, ok))
            if (ok) call slab_window(this, ints, amps, la, stab, ok)
         end if
      end if
      if (this%slab_t2) then
         call slab_ring_pass(this, ints, amps, la, stab, ok)
      else if (ok .and. .not. empty) then
         call rccsd_ladder_partial(ints, amps, this%inter, this%lad, this%ls, la, stab, this%tau_symmetric)
         ok = .not. sub_failed(this)
      end if
      call ladder_over_ranks(this, ints, la, stab, ok)
   end subroutine update_follow

   function slab_flops(this, ints, full) result(flops)
      !! The GEMM flops of `full` (the T2 equation's) that this rank's columns hold: its share of the columns
      class(trc_rccsd_update_t), intent(in) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      integer(int64), intent(in) :: full
      integer(int64) :: flops

      flops = int(real(full, dp)*real(this%slab%ncol, dp)/real(max(ints%nv, 1), dp), int64)
   end function slab_flops

   subroutine slab_terms(this, ints, amps, la)
      !! S of this rank's columns from the terms of the T2 equation that need only data every rank holds (trc_rccsd_slab,
      !! `rccsd_slab_integral_terms`, `rccsd_slab_dressed_terms`), into `t2s`: the base, A, B, Woooo's tau term, Lvv, Loo. The first
      !! rank works in its slab pack1 and its own lq, a follower in its own pack1 and lq; the arrays go to the work type with
      !! `move_alloc` (the same allocation, so the device mapping goes with it) and come back before this returns. Needs Loo,
      !! Lvv, N1 and Woooo of the amplitudes `amps`. Not collective.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la

      type(trc_rccsd_slab_work_t) :: wk
      logical :: first

      if (this%slab%ncol <= 0) return
      first = this%lead .and. .not. this%follower_init
      call move_alloc(this%scr%pack1, wk%w1)
      call move_alloc(this%scr%lq, wk%w2)
      call move_alloc(this%sm1, wk%sm1)
      call rccsd_slab_integral_terms(ints, amps, this%scr%n1, this%slab, wk, la, this%t2s)
      if (first) then
         call rccsd_slab_dressed_terms(amps, this%inter, this%w%woooo, this%slab, wk, la, this%t2s)
      else
         call rccsd_slab_dressed_terms(amps, this%inter, this%wbuf, this%slab, wk, la, this%t2s)
      end if
      call move_alloc(wk%sm1, this%sm1)
      call move_alloc(wk%w2, this%scr%lq)
      call move_alloc(wk%w1, this%scr%pack1)
   end subroutine slab_terms

   subroutine slab_window(this, ints, amps, la, stab, ok)
      !! What every rank that owns columns forms of S on its own (module header, SLABS), on the first rank and on a follower
      !! alike, before its ladder passes: `slab_terms` (step RCCSD_ST_T2), the rows a of this rank's own virtuals of D and Wvovo
      !! (`rccsd_w_wring_rows`, step RCCSD_ST_W) and the ring terms of those rows added into `t2s` (`rccsd_slab_ring_rows`, step
      !! RCCSD_ST_RING). Before the passes because lad%h, where da and xa live, is zeroed by the passes. A refusal of the rows
      !! or the rings is copied into `status` and clears `ok` (`sub_failed` does not see it). Not collective.
      !! A follower whose scr%lq is its own array (nothing lent) has it overwritten by the window, and refills it from lov at the
      !! end: the next iteration's partial Foo, Fvv, Fov read it.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(inout) :: ok

      type(timer_type) :: tc
      if (this%slab%ncol <= 0) return
      call rccsd_steps_open(stab, la, RCCSD_ST_T2, tc)
      call slab_terms(this, ints, amps, la)
      call rccsd_steps_close(stab, la, RCCSD_ST_T2, tc, slab_flops(this, ints, rccsd_update_t2_flops(this%no, this%nv, ints%naux)))
      ! da and xa are the two slabs of lad%h (made 2 ncol wide for them; the transpose overwrites it afterwards)
      call window_rows(this, ints, amps, la, stab, this%lad%h(1, 1, 1, 1), this%lad%h(1, 1, 1, this%slab%ncol + 1), ok)
      if (.not. (this%lead .and. .not. this%follower_init) .and. this%donor(2) == 0 .and. allocated(this%scr%lq) .and. &
          ints%stamp == this%stamp) call rccsd_inter_pack_lq(this%scr)
   end subroutine slab_window

   subroutine window_rows(this, ints, amps, la, stab, da, xa, ok)
      !! The rows of `slab_window`: `rccsd_w_wring_rows` into da and xa (the ring terms they feed are added by the ring pass,
      !! `slab_ring_pass`). Work arrays are lent to the work type with `move_alloc` (same allocation, same device mapping) and
      !! handed back before this returns, on every path: r is scr%pack1, p1 is scr%lq (a follower) or ws%b2 (the first rank,
      !! whole), f1 is scr%n1p unless `rows_f1`, p2 is scr%n1 (done with after `slab_terms`; Lvv writes it again next
      !! iteration) unless `rows_p2`.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      real(dp), intent(inout) :: da(*), xa(*)  !! o^2 v ncol each
      logical, intent(inout) :: ok

      type(trc_rccsd_wrows_work_t) :: ww
      type(timer_type) :: tc
      integer(int64) :: nslab
      logical :: f1_own, p2_own

      nslab = int(this%no, int64)*this%no*this%nv*this%slab%ncol
      f1_own = allocated(this%rows_f1)
      p2_own = allocated(this%rows_p2)
      call move_alloc(this%scr%pack1, ww%r)
      call move_alloc(this%scr%lq, ww%p1)
      if (f1_own) then
         call move_alloc(this%rows_f1, ww%f1)
      else
         call move_alloc(this%scr%n1p, ww%f1)
      end if
      call rows_p2_move(this, ww%p2, p2_own, .true.)
      call rccsd_steps_open(stab, la, RCCSD_ST_W, tc)
      call rccsd_w_wring_rows(ints, amps, this%slab, ww, la, da(1:nslab), xa(1:nslab), this%vv_rows)
      if (ww%status%has_error()) then
         ok = .false.
         call this%status%set(ERROR_VALIDATION, ww%status%get_message())
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_W, tc, merge(rccsd_w_wring_rows_flops(this%no, this%nv, ints%naux, &
                                                                                      this%slab%ncol), 0_int64, ok))
      call rows_p2_move(this, ww%p2, p2_own, .false.)
      call move_alloc(ww%r, this%scr%pack1)
      call move_alloc(ww%p1, this%scr%lq)
      if (f1_own) then
         call move_alloc(ww%f1, this%rows_f1)
      else
         call move_alloc(ww%f1, this%scr%n1p)
      end if
   end subroutine window_rows

   subroutine rows_p2_move(this, tgt, own, forward)
      !! forward: p2's array (`rows_p2` when `own`, else scr%n1) becomes `tgt`; else back
      class(trc_rccsd_update_t), intent(inout) :: this
      real(dp), allocatable, intent(inout) :: tgt(:)
      logical, intent(in) :: own, forward

      if (own) then
         if (forward) then
            call move_alloc(this%rows_p2, tgt)
         else
            call move_alloc(tgt, this%rows_p2)
         end if
      else
         if (forward) then
            call move_alloc(this%scr%n1, tgt)
         else
            call move_alloc(tgt, this%scr%n1)
         end if
      end if
   end subroutine rows_p2_move

   subroutine slab_exchange(this, ints, la, stab, timed)
      !! Collective, every rank in the same place of the iteration, after the agreement of `ladder_over_ranks` (the slab form's
      !! half of it): S^T of this rank's columns (`rccsd_exch_transpose`), then (S + S^T) / D into `t2s` (`rccsd_slab_finish`);
      !! see the module header, SLABS
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(in) :: timed

      type(timer_type) :: tc
      type(error_t) :: st
      integer :: no, nv, nb

      no = this%no
      nv = this%nv
      nb = this%slab%ncol
      ! the transpose
      if (timed) call rccsd_steps_open(stab, la, RCCSD_ST_REDUCE, tc)
      call rccsd_exch_transpose(this%comm, this%ex, this%t2s, this%lad%h(:, :, :, 1:nb), st)
      if (timed) then
         call rccsd_steps_close(stab, la, RCCSD_ST_REDUCE, tc)
         call stab%add_bytes(RCCSD_ST_REDUCE, 8_int64*no*no*nb*(nv - nb))
      end if
      if (exch_stop(this, st)) return
      ! (S + S^T)/D, the new t2 of these columns
      call rccsd_steps_open(stab, la, RCCSD_ST_T2, tc)
      call rccsd_slab_finish(no, nv, ints%eps_o, ints%eps_v, this%slab, this%lad%h, this%t2s)
      call rccsd_steps_close(stab, la, RCCSD_ST_T2, tc)
   end subroutine slab_exchange

   function exch_stop(this, st) result(stopped)
      !! True, with `agreed_stop` and the status set, when an exchange refused: the same on every rank (module header of
      !! trc_rccsd_exch, FAILURES), so every rank leaves `slab_exchange` here
      class(trc_rccsd_update_t), intent(inout) :: this
      type(error_t), intent(in) :: st
      logical :: stopped

      stopped = st%has_error()
      if (.not. stopped) return
      this%agreed_stop = .true.
      call this%status%set(ERROR_VALIDATION, st%get_message())
   end function exch_stop

   pure function rccsd_update_t1_part_flops(no, nv, naux, ncol) result(flops)
      !! Flops of one rank's partial T1 terms over `ncol` virtuals d (`front_terms`): the first Y GEMM with K cut to
      !! its d (o v, naux, o ncol), the second as the whole one (o, v, v naux: the partial Y is contracted before the sum)
      !! and the lam term on its a (o, ncol, o^2 v). Zero for an empty slab.
      integer, intent(in) :: no, nv, naux, ncol
      integer(int64) :: flops

      flops = 0_int64
      if (ncol <= 0) return
      flops = rccsd_steps_gemm_flops(no*nv, naux, no*ncol) + rccsd_steps_gemm_flops(no, nv, nv*naux) + &
              rccsd_steps_gemm_flops(no, ncol, no*no*nv)
   end function rccsd_update_t1_part_flops

   function reduce_timed(stab) result(timed)
      !! The step table has the rows of the transfers (RCCSD_MULTI_STEP_NAME): the allreduces of the partial sums are timed
      !! and counted in RCCSD_ST_REDUCE. A table without them is refused at the agreement, after these calls.
      type(step_table_t), intent(in), optional :: stab
      logical :: timed

      timed = present(stab)
      if (timed) timed = stab%n >= RCCSD_NSTEP_MULTI
   end function reduce_timed

   subroutine sum_over_ranks(this, la, stab, nvals)
      !! Collective: `this%red(1:nvals)` summed over the ranks. The one place of the partial sums where MPI is called.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      integer, intent(in) :: nvals

      type(timer_type) :: tc
      logical :: timed

      timed = reduce_timed(stab)
      if (timed) call rccsd_steps_open(stab, la, RCCSD_ST_REDUCE, tc)
      ! the collective call in a statement of its own
      call rccsd_mpi_sum(this%comm, this%red(1:nvals))
      if (timed) then
         call rccsd_steps_close(stab, la, RCCSD_ST_REDUCE, tc)
         call stab%add_bytes(RCCSD_ST_REDUCE, 8_int64*nvals)
      end if
   end subroutine sum_over_ranks

   subroutine front_inter(this, ints, amps, la, stab, ok)
      !! Collective, called by every rank of `comm` in the same place of the iteration (module header, PARTIAL SUMS).
      !! tau, then this rank's partial Foo, Fvv, Fov over its virtuals d, then ONE allreduce of the three
      !! (o^2 + v^2 + o v doubles): every rank leaves holding the whole intermediates. In the slab form the allreduce carries
      !! one more v^2: this rank's partial b_vv terms of Lvv from its raw rows (`rccsd_inter_lvv_part`), and Lvv = Fvv + their
      !! sum is formed here, so no rank reads the whole b_vv for it and no collective call is added. `ok` false (a refusal
      !! so far, or one here) makes this rank contribute zeros; the call is made all the same, and the agreement stops the
      !! iteration.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(inout) :: ok

      type(timer_type) :: tc
      real(dp), allocatable :: lvvb(:), loob(:)
      integer :: no, nv, n1, n2, n3, nvals, nloo
      logical :: have

      no = this%no
      nv = this%nv
      n1 = no*no
      n2 = nv*nv
      n3 = no*nv
      nvals = n1 + n2 + n3
      ! the slab form adds the partial b_vv terms of Lvv (from this rank's raw rows) to the sum, v^2 doubles: every rank takes
      ! the same call with the same size, as slab_commit is agreed
      if (this%slab_t2) nvals = nvals + n2
      ! lam holds the own columns (the slab route): the lam term of Loo is a partial sum too, o^2 more doubles at the end
      nloo = merge(n1, 0, this%scr%lam_own)
      nvals = nvals + nloo
      ! a rank with no virtual d and no ladder range was sent no amplitudes: no tau, zero partials. The first rank always has
      ! them
      have = this%lead .or. this%slab%ncol > 0 .or. this%ls%d_hi >= this%ls%d_lo
      ! a follower borrows pack1, lq, n1p and lamp from the ladder scratch until `front_terms` has done with them
      call this%lend_front(ints)
      call rccsd_steps_open(stab, la, RCCSD_ST_INTER, tc)
      if (ok .and. have) then
         call rccsd_inter_build_tau(ints, amps, this%inter, this%scr)
         ok = .not. sub_failed(this)
      end if
      if (ok) then
         call rccsd_inter_part(ints, amps, this%inter, this%scr, la)
         ok = .not. sub_failed(this)
      end if
      allocate (lvvb(n2), loob(max(nloo, 1)))
      lvvb = 0.0_dp
      loob = 0.0_dp
      if (ok .and. this%slab_t2 .and. this%slab%ncol > 0) then
         if (allocated(this%vv_rows)) then
            call rccsd_inter_lvv_part(ints, amps, this%scr, la, this%vv_rows, lvvb)
         else
            call this%scr%status%set(ERROR_VALIDATION, "trc_rccsd_update: the slab form without the raw rows of b_vv")
         end if
         ok = .not. sub_failed(this)
      end if
      if (ok .and. this%scr%lam_own .and. this%slab%ncol > 0) then
         call rccsd_inter_loo_part(ints, amps, this%scr, la, loob)
         ok = .not. sub_failed(this)
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_INTER, tc, merge(rccsd_inter_part_flops(no, nv, this%slab%ncol) + &
                                                                 2_int64*no*no*no*merge(this%slab%ncol, 0, this%scr%lam_own), &
                                                                 0_int64, ok))
      this%red(1:nvals) = 0.0_dp
      if (ok) then
         call pull_flat(n1, this%inter%foo)
         call pull_flat(n2, this%inter%fvv)
         call pull_flat(n3, this%inter%fov)
         this%red(1:n1) = reshape(this%inter%foo, [n1])
         this%red(n1 + 1:n1 + n2) = reshape(this%inter%fvv, [n2])
         this%red(n1 + n2 + 1:n1 + n2 + n3) = reshape(this%inter%fov, [n3])
         if (this%slab_t2) this%red(n1 + n2 + n3 + 1:nvals - nloo) = lvvb
         if (nloo > 0) this%red(nvals - nloo + 1:nvals) = loob
      end if
      deallocate (lvvb, loob)
      call sum_over_ranks(this, la, stab, nvals)
      ! only the first rank reads the sums (the others' own copies are not used again), unless the slab form's replicated
      ! terms (Loo, Lvv) need them on every rank that owns a column
      if (ok .and. (this%lead .or. (this%slab_t2 .and. have))) then
         this%inter%foo = reshape(this%red(1:n1), [no, no])
         this%inter%fvv = reshape(this%red(n1 + 1:n1 + n2), [nv, nv])
         this%inter%fov = reshape(this%red(n1 + n2 + 1:n1 + n2 + n3), [no, nv])
         call push_flat(n1, this%inter%foo)
         call push_flat(n2, this%inter%fvv)
         call push_flat(n3, this%inter%fov)
         if (this%slab_t2) then
            ! Lvv = Fvv + the ranks' b_vv terms, on the host (v^2 values), then to the device where the slab terms read it
            this%inter%lvv = this%inter%fvv + reshape(this%red(n1 + n2 + n3 + 1:nvals - nloo), [nv, nv])
            call push_flat(n2, this%inter%lvv)
         end if
         if (nloo > 0) then
            ! Loo = Foo + the ranks' lam terms, the same way
            this%inter%loo = this%inter%foo + reshape(this%red(nvals - nloo + 1:nvals), [no, no])
            call push_flat(n1, this%inter%loo)
         end if
      end if
   end subroutine front_inter

   subroutine front_terms(this, ints, amps, t1new, la, stab, ok)
      !! Collective, called by every rank in the same place, after `front_inter`. This rank's partial sums of
      !!   - the tau term of Woooo over its virtuals d (the first rank on its base, in `w%woooo`; a follower from zero, in
      !!     its buffer `wbuf`),
      !!   - the T1 terms (kd|ac) tau over its d (the partial Y contracted at once with b_vv) and lam tau over its a, into
      !!     `t1new` (the first rank on the small terms of its Foo, Fvv, Fov, which it computes here, the others from zero. In
      !!     the slab form every rank computes the small terms of its OWN virtuals a, from last-index columns a of t2, ovov
      !!     and oovv, and the first rank no more than the others),
      !!   - the Y of the ladder's t1 t1 correction over its d (`rccsd_ladder_y_part`),
      !! then ONE allreduce of the three (o^4, o^4, o v doubles). The first rank leaves holding the whole Woooo, Y and sum of
      !! the T1 terms (before the denominators, which it applies) and `ls%y_given` set; a follower with columns holds Woooo
      !! and Y.
      !! `ok` false makes this rank contribute zeros; the call is made all the same.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(inout) :: t1new(this%no*this%nv)
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(inout) :: ok

      type(timer_type) :: tc
      type(error_t) :: wst
      integer :: no, nv, naux, nov, no4, nvals, ncol

      no = this%no
      nv = this%nv
      naux = ints%naux
      nov = no*nv
      no4 = no*no*no*no
      nvals = 2*no4 + nov
      ncol = this%slab%ncol
      this%ls%y_given = .false.
      ! Woooo: the first rank adds its partial to the base; a follower's is the whole of its buffer
      call rccsd_steps_open(stab, la, RCCSD_ST_W, tc)
      if (ok .and. this%lead .and. this%whole) then
         call rccsd_w_woooo(ints, amps, this%inter, this%w, this%ws, la, this%slab)
         ok = .not. sub_failed(this)
      else if (ok .and. this%lamp_own) then
         ! the slab route: ooov is read at the rank's own columns c only, so the base (the first rank adds oooo) is this rank's
         ! partial like the tau term, written first; the tau term then adds onto it (beta 1)
         if (this%lead) then
            call rccsd_w_woooo_ooov_part(ints, amps, this%slab, .true., this%w%woooo, wst)
         else
            call rccsd_w_woooo_ooov_part(ints, amps, this%slab, .false., this%wbuf, wst)
         end if
         if (wst%has_error()) then
            ok = .false.
            call this%status%set(ERROR_VALIDATION, wst%get_message())
         else if (this%lead) then
            call rccsd_w_woooo_part(ints, this%inter%tau, this%slab, this%scr%pack1, this%w%woooo, 1.0_dp, la, this%inter%own)
         else
            call rccsd_w_woooo_part(ints, this%inter%tau, this%slab, this%scr%pack1, this%wbuf, 1.0_dp, la, this%inter%own)
         end if
      else if (ok .and. this%lead) then
         ! no W scratch: the base of Woooo, then the tau term on this rank's own pack1 (a slab), as a follower forms it
         call rccsd_w_woooo_base(ints, amps, this%w)
         if (this%w%status%has_error()) then
            ok = .false.
            call this%status%set(ERROR_VALIDATION, this%w%status%get_message())
         else
            call rccsd_w_woooo_part(ints, this%inter%tau, this%slab, this%scr%pack1, this%w%woooo, 1.0_dp, la, this%inter%own)
         end if
      else if (ok) then
         call rccsd_w_woooo_part(ints, this%inter%tau, this%slab, this%scr%pack1, this%wbuf, 0.0_dp, la, this%inter%own)
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_W, tc, merge(rccsd_w_woooo_part_flops(no, nv, ncol), 0_int64, ok))
      ! T1
      call rccsd_steps_open(stab, la, RCCSD_ST_T1, tc)
      if (ok) then
         if (this%slab_t2) then
            ! the slab form: the small T1 lines of this rank's own virtuals a only, read through the pair symmetry from the
            ! last-index columns a of t2, ovov and oovv (`t1_small_own_item`); the others are zero here and the allreduce below
            ! adds the ranks' disjoint columns. A rank without columns adds none
            call rccsd_update_t1_small_own(ints, amps, this%inter, this%slab, t1new)
         else if (this%lead) then
            call kernel_t1_small(no, nv, amps%t1, amps%t2, this%inter%fvv, this%inter%foo, this%inter%fov, ints%ovov, &
                                 ints%oovv, t1new)
         else
            call kernel_zero(nov, t1new)
         end if
         call rccsd_update_t1_partial(this, ints, t1new, la)
         ok = .not. sub_failed(this)
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_T1, tc, merge(rccsd_update_t1_part_flops(no, nv, naux, ncol), 0_int64, ok))
      ! the borrowed arrays are done with, and the ladder's Y below needs the whole ladder scratch (`ready`)
      call this%return_front()
      ! the ladder's Y (rank 0's taut is lent for the call: `ready` wants it)
      if (ok) then
         if (this%lead .and. this%whole) call move_alloc(this%ws%b1, this%ls%taut)
         call rccsd_ladder_y_part(ints, this%inter, this%lad, this%ls, la, this%slab, stab)
         if (this%lead .and. this%whole) call move_alloc(this%ls%taut, this%ws%b1)
         ok = .not. sub_failed(this)
      end if
      ! the three partial sums in one buffer: Woooo, Y, T1
      this%red(1:nvals) = 0.0_dp
      if (ok) then
         if (this%lead) then
            call pull_flat(no4, this%w%woooo)
            this%red(1:no4) = reshape(this%w%woooo, [no4])
         else
            call pull_flat(no4, this%wbuf)
            this%red(1:no4) = this%wbuf
         end if
         call pull_flat(no4, this%ls%ymat)
         call pull_flat(nov, t1new)
         this%red(no4 + 1:2*no4) = this%ls%ymat
         this%red(2*no4 + 1:nvals) = t1new
      end if
      call sum_over_ranks(this, la, stab, nvals)
      ! the first rank reads the sums (Woooo for T2, T1 for its denominators, Y for the correction) and sets `y_given`; a
      ! follower that owns columns reads Woooo and Y (the slab form's tau term and the correction of its own columns of the
      ! ladder) and leaves `y_given` false
      if (ok .and. this%lead) then
         this%w%woooo = reshape(this%red(1:no4), [no, no, no, no])
         call push_flat(no4, this%w%woooo)
         this%ls%ymat = this%red(no4 + 1:2*no4)
         t1new = this%red(2*no4 + 1:nvals)
         call push_flat(no4, this%ls%ymat)
         call push_flat(nov, t1new)
         this%ls%y_given = .true.
      else if (ok .and. this%slab_t2 .and. ncol > 0) then
         ! the slab form: every rank that owns columns reads the whole Woooo for its tau term and the whole Y for the t1 t1
         ! correction of its own columns of the ladder
         this%wbuf = this%red(1:no4)
         call push_flat(no4, this%wbuf)
         this%ls%ymat = this%red(no4 + 1:2*no4)
         call push_flat(no4, this%ls%ymat)
      end if
   end subroutine front_terms

   subroutine rccsd_update_t1_small_own(ints, amps, inter, sl, t1n)
      !! OVERWRITES t1n(i,a) with the four small T1 lines of the module header for the virtuals a of the slab `sl` and zero for
      !! every other a, from `amps` (t1, t2), `inter` (Foo, Fvv, Fov, the sums over the ranks) and the integrals' ovov and oovv,
      !! reading t2, ovov and oovv only in their last-index columns a (the slab's own; the pair symmetry of oovv:
      !! `t1_small_own_item`). The ranks' results are disjoint, so their sum is `rccsd_update_t1_small_whole`'s. All arrays are on
      !! the device; a slab without columns gives zeros.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_dslab_t), intent(in) :: sl
      real(dp), intent(inout) :: t1n(*)

      call kernel_zero(ints%no*ints%nv, t1n)
      if (sl%ncol <= 0) return
      if (allocated(amps%t2own)) then
         call kernel_t1_small_own(ints%no, ints%nv, sl%ncol, sl%first1, sl%count1, sl%first2, .true., ints%own_cols, &
                                  size(amps%t2own, 4), size(ints%ovov, 4), amps%t1, amps%t2own, inter%fvv, inter%foo, &
                                  inter%fov, ints%ovov, ints%oovv, t1n)
      else
         call kernel_t1_small_own(ints%no, ints%nv, sl%ncol, sl%first1, sl%count1, sl%first2, .false., ints%own_cols, &
                                  size(amps%t2, 4), size(ints%ovov, 4), amps%t1, amps%t2, inter%fvv, inter%foo, &
                                  inter%fov, ints%ovov, ints%oovv, t1n)
      end if
   end subroutine rccsd_update_t1_small_own

   subroutine rccsd_update_t1_small_whole(ints, amps, inter, t1n)
      !! OVERWRITES t1n(i,a) with the four small T1 lines of the module header for every a, reading the whole of t2, ovov and
      !! oovv (the one-rank path's, and the reference of `rccsd_update_t1_small_own`). On the device
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      real(dp), intent(inout) :: t1n(*)

      call kernel_t1_small(ints%no, ints%nv, amps%t1, amps%t2, inter%fvv, inter%foo, inter%fov, ints%ovov, ints%oovv, t1n)
   end subroutine rccsd_update_t1_small_whole

   subroutine rccsd_update_t1_partial(this, ints, t1new, la)
      !! ADDS to t1new(i,a) this rank's part of the two tau terms of the T1 equation (module header), over its virtuals:
      !!   sum_kcd [2 (kd|ac) - (kc|ad)] tau(i,k,c,d) on its d: Y((i,c),P) = sum_(k,d) y((i,c),(k,d)) b_ov((k,d),P), one GEMM
      !!   per run of consecutive d (K = (k,d), d slow, so a run is a contiguous range of b_ov's rows), then
      !!   C(i,a) += sum_(c,P) Y(i,(c,P)) b_vv(a,(c,P)) (linear in Y, so the partial Y is contracted at once), and
      !!   - sum_klc lam(k,i,l,c) tau(k,l,a,c) on its a, which touches only its columns of t1new.
      !! The ranks' sums of it are the two terms. Needs tau of the amplitudes (`this%inter`); not collective. A rank with no
      !! virtual adds nothing. With the raw rows of b_vv (`vv_rows`, the slab form) tau must be pair symmetric (`tau_symmetric`):
      !! the readers take its last-index columns only; otherwise `scr%status` carries the refusal and nothing is added.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(inout) :: t1new(this%no*this%nv)
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv, naux, nov, ncol, nrun, k
      integer :: vfirst(2), vcount(2), col0(2)

      no = this%no
      nv = this%nv
      naux = ints%naux
      nov = no*nv
      ncol = this%slab%ncol
      if (ncol <= 0) return
      call this%slab%merged(nrun, vfirst, vcount, col0)
      ! the raw rows are the slab form, whose tau readers (`kernel_pack_ycomb_rows`, `kernel_pack_taur` with `own_slab`) take
      ! tau(i,k,c,d) = tau(k,i,d,c): without that symmetry they would be wrong, so they are refused
      if (allocated(this%vv_rows) .and. .not. this%tau_symmetric) then
         call this%scr%status%set(ERROR_VALIDATION, "trc_rccsd_update: the T1 partials from the raw rows of b_vv need a "// &
                                  "pair-symmetric tau (tau_symmetric)")
         return
      end if
      ! an own tau (o^2 v ncol) is read by the raw-rows path only; a whole tau by the other (`kernel_pack_ycomb` would index
      ! the own slab as if it were whole)
      if (this%inter%own .and. .not. allocated(this%vv_rows)) then
         call this%scr%status%set(ERROR_VALIDATION, "trc_rccsd_update: the T1 partials of an own tau need the raw rows of b_vv")
         return
      end if
      ! without the raw rows (not the slab form) this reads b_vv itself, on the device
      if (.not. allocated(this%vv_rows)) then
         if (.not. ints%vv_check("trc_rccsd_update", this%scr%status)) return
      end if
      if (allocated(this%vv_rows)) then
         ! the slab form: the sum over c cut to this rank's own virtuals (rows c of b_vv, `vv_rows`) and the one over d whole, so
         ! no d range is needed and b_vv is not read: Y((i,c'),P) = sum_(k,d) y((i,c'),(k,d)) b_ov((k,d),P), one GEMM, then
         ! C(i,a) += sum_(c',P) Y(i,(c',P)) b_vv(a,(c',P)). The ranks' sums are the same two terms, and the second GEMM is
         ! v / ncol times smaller than with the whole b_vv
         call kernel_pack_ycomb_rows(no, nv, ncol, this%slab%first1, this%slab%count1, this%slab%first2, this%inter%own, &
                                     size(this%inter%tau, 4), this%inter%tau, this%scr%pack1)
         call la%gemm("N", "N", no*ncol, naux, nov, 1.0_dp, this%scr%pack1, no*ncol, ints%b_ov, nov, 0.0_dp, this%scr%n1p, &
                      no*ncol)
         call la%gemm("N", "T", no, nv, ncol*naux, 1.0_dp, this%scr%n1p, no, this%vv_rows, nv, 1.0_dp, t1new, no)
      else
         call kernel_pack_ycomb(no, nv, ncol, this%slab%first1, this%slab%count1, this%slab%first2, this%inter%tau, &
                                this%scr%pack1)
         do k = 1, nrun
            call la%gemm("N", "N", nov, naux, no*vcount(k), 1.0_dp, this%scr%pack1(1 + nov*no*col0(k)), nov, &
                         ints%b_ov(1 + no*(vfirst(k) - 1), 1), nov, merge(0.0_dp, 1.0_dp, k == 1), this%scr%n1p, nov)
         end do
         call la%gemm("N", "T", no, nv, nv*naux, 1.0_dp, this%scr%n1p, no, ints%b_vv, nv, 1.0_dp, t1new, no)
      end if
      if (this%lamp_own) then
         ! lamp holds the own columns c: tau(k,l,a,c) is read at its stored own columns for EVERY a, so this rank's sum over its
         ! c is a partial of the whole t1new, which the ranks' allreduce adds (no a-column of another rank's tau is needed):
         ! t1new(i,a) -= sum_(k,l,c own) lam(k,i,l,c) tau(k,l,a,c), one GEMM of K = o^2 ncol
         if (.not. this%inter%own) then
            call this%scr%status%set(ERROR_VALIDATION, "trc_rccsd_update: the own-column lam term needs the rank's own tau")
            return
         end if
         call kernel_pack_taur_own(no, nv, ncol, this%inter%tau, this%scr%pack1)
         call la%gemm("T", "N", no, nv, no*no*ncol, -1.0_dp, this%lamp, no*no*ncol, this%scr%pack1, no*no*ncol, 1.0_dp, &
                      t1new, no)
         return
      end if
      call kernel_pack_taur(no, nv, ncol, this%slab%first1, this%slab%count1, this%slab%first2, allocated(this%vv_rows), &
                            this%inter%own, size(this%inter%tau, 4), this%inter%tau, this%scr%pack1)
      do k = 1, nrun
         call la%gemm("T", "N", no, vcount(k), no*no*nv, -1.0_dp, this%lamp, no*no*nv, &
                      this%scr%pack1(1 + no*no*nv*col0(k)), no*no*nv, 1.0_dp, t1new(1 + no*(vfirst(k) - 1)), no)
      end do
   end subroutine rccsd_update_t1_partial

   subroutine pull_flat(n, x)
      !! The device copy of x to its host copy (a mapped array)
      integer, intent(in) :: n
      real(dp), intent(inout) :: x(n)

      !$acc update self(x)
   end subroutine pull_flat

   subroutine push_flat(n, x)
      !! The host copy of x to its device copy (a mapped array)
      integer, intent(in) :: n
      real(dp), intent(inout) :: x(n)

      !$acc update device(x)
   end subroutine push_flat

   subroutine lvv_or_n1_rows(this, ints, amps, la)
      !! Lvv and N1 after Loo, over ranks. Not in the slab form: `rccsd_inter_lvv`. In the slab form Lvv came with the front's sum
      !! (`front_inter`), so only N1 is left, for this rank's own columns from its raw rows (`rccsd_inter_n1_rows`), the
      !! ones the slab terms read; a rank without columns forms none. Not collective.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(in) :: la

      if (.not. this%slab_t2) then
         call rccsd_inter_lvv(ints, amps, this%inter, this%scr, la)
      else if (this%slab%ncol > 0) then
         if (allocated(this%vv_rows)) then
            call rccsd_inter_n1_rows(ints, amps, this%scr, la, this%vv_rows)
         else
            call this%scr%status%set(ERROR_VALIDATION, "trc_rccsd_update: the slab form without the raw rows of b_vv")
         end if
      end if
   end subroutine lvv_or_n1_rows

   subroutine step_front_dist(this, ints, amps, newamps, la, stab, ok)
      !! `step_front` over ranks, for the first rank: the collective front (`front_inter`, `front_terms`: tau, the partial
      !! Foo, Fvv, Fov, Woooo, T1 and Y and their two allreduces) first, so the other ranks, which stop there and run their
      !! ladder, are not kept waiting for W; then Loo and Lvv from the whole Foo and Fvv, then (not in the slab form, which
      !! forms the rows of D and Wvovo of its own virtuals in `slab_window`) Wvoov and Wvovo. Every rank takes the collective
      !! calls whatever `ok` is; `ok` false after a refusal.
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la
      type(step_table_t), intent(inout), optional :: stab
      logical, intent(inout) :: ok

      type(timer_type) :: tc
      integer :: no, nv, naux

      no = this%no
      nv = this%nv
      naux = ints%naux
      ! lq (Fvv's operand) is lent W's b2 for the partial sums, refilled from lov, and handed back. Without W (`whole` false)
      ! it is the rank's own array, which `slab_window` wrote over as its work: refilled all the same
      if (ok) then
         if (this%whole) call move_alloc(this%ws%b2, this%scr%lq)
         call rccsd_inter_pack_lq(this%scr)
      end if
      call front_inter(this, ints, amps, la, stab, ok)
      if (this%whole .and. allocated(this%scr%lq)) call move_alloc(this%scr%lq, this%ws%b2)
      call front_terms(this, ints, amps, newamps%t1, la, stab, ok)
      call rccsd_steps_open(stab, la, RCCSD_ST_INTER, tc)
      if (ok) then
         if (.not. this%scr%lam_own) call rccsd_inter_loo(ints, amps, this%inter, this%scr, la)
         if (.not. sub_failed(this)) call lvv_or_n1_rows(this, ints, amps, la)
         ok = .not. sub_failed(this)
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_INTER, tc, merge(rccsd_inter_flops(no, nv, naux) - &
                                                                 rccsd_inter_part_flops(no, nv, nv), 0_int64, ok))
      ! the slab form needs no whole D and Wvovo: every rank forms the rows of its own virtuals in `slab_window`
      if (this%slab_t2) return
      call rccsd_steps_open(stab, la, RCCSD_ST_W, tc)
      if (ok) then
         call rccsd_w_wring(ints, amps, this%w, this%ws, la)
         ok = .not. sub_failed(this)
      end if
      call rccsd_steps_close(stab, la, RCCSD_ST_W, tc, merge(rccsd_w_flops(no, nv, naux) - &
                                                             rccsd_w_woooo_part_flops(no, nv, nv), 0_int64, ok))
   end subroutine step_front_dist

   subroutine t1_equation(this, ints, amps, newamps, la)
      !! Eq. (35), the lines of the module header, into `newamps%t1`
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv, nov, naux

      no = this%no
      nv = this%nv
      nov = no*nv
      naux = ints%naux
      if (.not. ints%vv_check("trc_rccsd_update", this%scr%status)) return
      call kernel_t1_small(no, nv, amps%t1, amps%t2, this%inter%fvv, this%inter%foo, this%inter%fov, &
                           ints%ovov, ints%oovv, newamps%t1)
      ! sum_kcd [2 (kd|ac) - (kc|ad)] tau(i,k,c,d) = sum_kcd (kd|ac) y(i,c,k,d), y = 2 tau(i,k,c,d) - tau(i,k,d,c):
      ! Y((i,c),P) = sum_kd y((i,c),(k,d)) b_ov((k,d),P), then C(i,a) += sum_(c,P) Y(i,(c,P)) b_vv(a,(c,P))
      call kernel_pack_ycomb(no, nv, nv, 1, nv, nv + 1, this%inter%tau, this%ws%b1)
      call la%gemm("N", "N", nov, naux, nov, 1.0_dp, this%ws%b1, nov, ints%b_ov, nov, 0.0_dp, this%scr%n1p, nov)
      call la%gemm("N", "T", no, nv, nv*naux, 1.0_dp, this%scr%n1p, no, ints%b_vv, nv, 1.0_dp, newamps%t1, no)
      ! - lam(k,i,l,c) tau(k,l,a,c)
      call kernel_pack_taur(no, nv, nv, 1, nv, nv + 1, .false., .false., size(this%inter%tau, 4), this%inter%tau, this%ws%b2)
      call la%gemm("T", "N", no, nv, no*no*nv, -1.0_dp, this%lamp, no*no*nv, this%ws%b2, no*no*nv, 1.0_dp, &
                   newamps%t1, no)
      call kernel_denominator_t1(no, nv, ints%eps_o, ints%eps_v, newamps%t1)
   end subroutine t1_equation

   subroutine t2_base_terms(this, ints, amps, newamps, la)
      !! ovov, then the t1-dressed (ia|bc)/oovv term A and the ovov/ooov term B (each symmetrised)
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, nov, no2

      no = this%no
      nv = this%nv
      nov = no*nv
      no2 = no*no
      ! t2new = ovov.transpose(0,2,1,3)
      call kernel_t2_base(no, nv, ints%ovov, newamps%t2)

      ! A. R(i,a,j,b) = sum_c (ia|cb) t1(j,c) = sum_P b_ov(ia,P) N1(jb,P), N1 from `rccsd_inter_lvv` of these amplitudes
      call la%gemm("N", "T", nov, nov, ints%naux, 1.0_dp, ints%b_ov, nov, this%scr%n1, nov, 0.0_dp, this%ws%b1, nov)
      call kernel_perm_r1(no, nv, this%ws%b1, this%scr%pack1)
      ! U(k,i,j,b) = sum_c oovv(k,i,b,c) t1(j,c), over b
      shape = trc_gemm_batch(no2, no, nv, nv, lda=no2*nv, ldb=no, ldc=no2, &
                             sa=int(no2, int64), sb=0_int64, sc=int(no2, int64)*no, transa="N", transb="T")
      call la%gemm_batched(shape, ints%oovv, amps%t1, this%sm1)
      ! term(ij,a,b) -= sum_k U(k,ij,b) t1(k,a), over b
      shape = trc_gemm_batch(no2, nv, no, nv, lda=no, ldb=no, ldc=no2, &
                             sa=int(no2, int64)*no, sb=0_int64, sc=int(no2, int64)*nv, transa="T", transb="N")
      call la%gemm_batched(shape, this%sm1, amps%t1, this%scr%pack1, -1.0_dp, 1.0_dp)
      call kernel_add_sym(no, nv, 1.0_dp, this%scr%pack1, newamps%t2)

      ! B. Y(k,j,i,a) = sum_c ovov(k,c,i,a) t1(j,c), over (i,a)
      shape = trc_gemm_batch(no, no, nv, nov, lda=no, ldb=no, ldc=no, &
                             sa=int(nov, int64), sb=0_int64, sc=int(no2, int64), transa="N", transb="T")
      call la%gemm_batched(shape, ints%ovov, amps%t1, this%sm1)
      call kernel_pack_x_b(no, nv, this%sm1, ints%ooov, this%sm2)
      call la%gemm("T", "N", no2*nv, nv, no, 1.0_dp, this%sm2, no, amps%t1, no, 0.0_dp, this%scr%pack1, no2*nv)
      call kernel_add_sym(no, nv, -1.0_dp, this%scr%pack1, newamps%t2)
   end subroutine t2_base_terms

   subroutine t2_woooo_term(this, newamps, la)
      !! 'klij,klab->ijab', added without symmetrisation
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv, no2

      no = this%no
      nv = this%nv
      no2 = no*no
      ! t2n(ij;ab) += sum_kl Woooo(kl;ij) tau(kl;ab)
      call la%gemm("T", "N", no2, nv*nv, no2, 1.0_dp, this%w%woooo, no2, this%inter%tau, no2, 1.0_dp, newamps%t2, no2)
   end subroutine t2_woooo_term

   subroutine t2_one_body_terms(this, amps, newamps, la)
      !! 'ac,ijcb->ijab' and '-ki,kjab->ijab', each symmetrised, from the OLD t2
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, no2

      no = this%no
      nv = this%nv
      no2 = no*no
      ! term(ij,a,b) = sum_c t2(ij,c,b) Lvv(a,c), over b
      shape = trc_gemm_batch(no2, nv, nv, nv, lda=no2, ldb=nv, ldc=no2, &
                             sa=int(no2, int64)*nv, sb=0_int64, sc=int(no2, int64)*nv, transa="N", transb="T")
      call la%gemm_batched(shape, amps%t2, this%inter%lvv, this%scr%pack1)
      call kernel_add_sym(no, nv, 1.0_dp, this%scr%pack1, newamps%t2)
      ! term(i;jab) = sum_k Loo(k,i) t2(k;jab)
      call la%gemm("T", "N", no, no*nv*nv, no, 1.0_dp, this%inter%loo, no, amps%t2, no, 0.0_dp, this%scr%pack1, no)
      call kernel_add_sym(no, nv, -1.0_dp, this%scr%pack1, newamps%t2)
   end subroutine t2_one_body_terms

   subroutine t2_ring_terms(this, amps, newamps, la)
      !! The ring terms, from the OLD t2: two GEMMs, each a fused scatter/symmetrise kernel (the three terms of the PySCF
      !! lines regrouped, see `rccsd_slab_ring_terms`). `this%w%wvoov` holds D = 2 Wvoov - Wvovo (`rccsd_w_wring`):
      !!   RD(ai;jb) = D(ai;kc) (t2(k,j,c,b) - 1/2 t2(k,j,b,c)),   Z(ai;jb) = Wvovo(ai;kc) t2(k,j,b,c)
      !!   t2n += sym[RD(ai;jb) - 1/2 Z(ai;jb) - Z(bi;ja)]
      class(trc_rccsd_update_t), intent(inout) :: this
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_amps_t), intent(inout) :: newamps
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv, nov

      no = this%no
      nv = this%nv
      nov = no*nv
      call kernel_pack_ring_y(no, nv, 3, amps%t2, this%ws%b2)
      call la%gemm("N", "N", nov, nov, nov, 1.0_dp, this%w%wvoov, nov, this%ws%b2, nov, 0.0_dp, this%ws%r, nov)
      call kernel_add_ring(no, nv, 1, 1.0_dp, this%ws%r, newamps%t2)
      call kernel_pack_ring_x(no, nv, this%w%wvovo, this%ws%b1)
      call kernel_pack_ring_y(no, nv, 2, amps%t2, this%ws%b2)
      call la%gemm("N", "N", nov, nov, nov, 1.0_dp, this%ws%b1, nov, this%ws%b2, nov, 0.0_dp, this%ws%r, nov)
      call kernel_add_ring_z(no, nv, this%ws%r, newamps%t2)
   end subroutine t2_ring_terms

   subroutine kernel_zero(n, x)
      !! x = 0
      integer, intent(in) :: n
      real(dp), intent(out) :: x(n)
      integer :: t

      do concurrent(t=1:n)
         x(t) = 0.0_dp
      end do
   end subroutine kernel_zero

   subroutine kernel_pack_lamp_ooov(no, ncl, f1, c1, f2, nvc, ooov, lamp)
      !! lamp(k,l,cl,i) = 2 ooov(k,i,l,c) - ooov(l,i,k,c), c the column of ooov that the local column cl is (f1, c1, f2; whole:
      !! f1 = 1, c1 = v): the `lam` of trc_rccsd_inter packed as `kernel_pack_lamp` does, in one step, for a rank that holds no
      !! `lam`. ooov's last extent is nvc
      integer, intent(in) :: no, ncl, f1, c1, f2, nvc
      real(dp), intent(in) :: ooov(no, no, no, nvc)
      real(dp), intent(out) :: lamp(no*no*ncl*no)
      integer :: t

      do concurrent(t=1:no*no*ncl*no)
         lamp(t) = lamp_ooov_item(TRC_DC_INDEX(t), no, ncl, f1, c1, f2, ooov)
      end do
   end subroutine kernel_pack_lamp_ooov

   subroutine kernel_pack_lamp(no, ncl, lam, lamp)
      !! ---------------------------------------------------------------------
      !! the kernels. Each takes its arrays as explicit-shape dummies and runs one
      !! `do concurrent` over ONE flattened index, whose body calls an item routine
      !! of this module. No `x%name` appears in any of them.
      !! ---------------------------------------------------------------------
      !! lamp(k,l,cl,i) = lam(k,i,l,cl), over the ncl columns lam holds
      integer, intent(in) :: no, ncl
      real(dp), intent(in) :: lam(no, no, no, ncl)
      real(dp), intent(out) :: lamp(no*no*ncl*no)
      integer :: t

      do concurrent(t=1:no*no*ncl*no)
         lamp(t) = lamp_item(TRC_DC_INDEX(t), no, ncl, lam)
      end do
   end subroutine kernel_pack_lamp

   subroutine kernel_t1_small(no, nv, t1, t2, fvv, foo, fov, ovov, oovv, t1n)
      !! t1n(i,a) = the four small T1 lines of the module header, one thread per (i,a)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv), fvv(nv, nv), foo(no, no), fov(no, nv)
      real(dp), intent(in) :: ovov(no, nv, no, nv), oovv(no, no, nv, nv)
      real(dp), intent(out) :: t1n(no*nv)
      integer :: t

      do concurrent(t=1:no*nv)
         t1n(t) = t1_small_item(TRC_DC_INDEX(t), no, nv, t1, t2, fvv, foo, fov, ovov, oovv)
      end do
   end subroutine kernel_t1_small

   subroutine kernel_t1_small_own(no, nv, ncol, f1, c1, f2, own, iown, nt, nvc, t1, t2, fvv, foo, fov, ovov, oovv, t1n)
      !! t1n(i,a) of `kernel_t1_small` for the virtuals a of the slab's columns (f1, c1, f2: its first block's first virtual and
      !! width, its second block's first virtual) and nothing else: t1n must hold zeros elsewhere (one thread per (i, column)).
      !! With `own` t2 holds the slab's columns only, with `iown` so do ovov and oovv. `nt`, `nvc`: t2's and ovov's last extent
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nt, nvc
      logical, intent(in) :: own, iown
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nt), fvv(nv, nv), foo(no, no), fov(no, nv)
      real(dp), intent(in) :: ovov(no, nv, no, nvc), oovv(no, no, nv, nvc)
      real(dp), intent(inout) :: t1n(no*nv)
      integer :: t

      do concurrent(t=1:no*ncol)
         t1n(t1_small_own_dst(TRC_DC_INDEX(t), no, f1, c1, f2)) = &
            t1_small_own_item(TRC_DC_INDEX(t), no, nv, f1, c1, f2, own, iown, t1, t2, fvv, foo, fov, ovov, oovv)
      end do
   end subroutine kernel_t1_small_own

   subroutine kernel_pack_ycomb(no, nv, ncol, f1, c1, f2, tau, y)
      !! y(i,c,k,dl) = 2 tau(i,k,c,d) - tau(i,k,d,c), d the virtual of the slab's column dl (f1, c1, f2: its first block's
      !! first virtual and width, its second block's first virtual)
      integer, intent(in) :: no, nv, ncol, f1, c1, f2
      real(dp), intent(in) :: tau(no, no, nv, nv)
      real(dp), intent(out) :: y(no*nv*no*ncol)
      integer :: t

      do concurrent(t=1:no*nv*no*ncol)
         y(t) = ycomb_item(TRC_DC_INDEX(t), no, nv, f1, c1, f2, tau)
      end do
   end subroutine kernel_pack_ycomb

   subroutine kernel_pack_ycomb_rows(no, nv, ncol, f1, c1, f2, own, nt, tau, y)
      !! y(i,cl,k,d) = 2 tau(i,k,c,d) - tau(i,k,d,c), c the virtual of the slab's column cl (f1, c1, f2: its first block's
      !! first virtual and width, its second block's first virtual), d every virtual. `own`: tau holds the slab's columns alone,
      !! the column of c is cl (the slab form). `nt`: tau's last extent
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nt
      logical, intent(in) :: own
      real(dp), intent(in) :: tau(no, no, nv, nt)
      real(dp), intent(out) :: y(no*ncol*no*nv)
      integer :: t

      do concurrent(t=1:no*ncol*no*nv)
         y(t) = ycomb_rows_item(TRC_DC_INDEX(t), no, nv, ncol, f1, c1, f2, own, tau)
      end do
   end subroutine kernel_pack_ycomb_rows

   subroutine kernel_pack_taur(no, nv, ncol, f1, c1, f2, own_slab, own, nt, tau, taur)
      !! taur(k,l,c,al) = tau(k,l,a,c), a the virtual of the slab's column al. `own_slab` (tau has the pair symmetry: the slab
      !! form) reads it as tau(l,k,c,a), a column of the LAST index, the slab's own; else as written. `nt`: tau's last extent
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nt
      logical, intent(in) :: own_slab, own
      real(dp), intent(in) :: tau(no, no, nv, nt)
      real(dp), intent(out) :: taur(no*no*nv*ncol)
      integer :: t

      do concurrent(t=1:no*no*nv*ncol)
         taur(t) = taur_item(TRC_DC_INDEX(t), no, nv, f1, c1, f2, own_slab, own, tau)
      end do
   end subroutine kernel_pack_taur

   subroutine kernel_pack_taur_own(no, nv, ncol, tau, taur)
      !! taur(k,l,cl,a) = tau(k,l,a,cl): the rank's own columns cl of tau with the virtual a last, the operand that meets
      !! lamp(k,l,cl,i) in the own-column lam term of T1
      integer, intent(in) :: no, nv, ncol
      real(dp), intent(in) :: tau(no, no, nv, ncol)
      real(dp), intent(out) :: taur(no*no*ncol*nv)
      integer :: t

      do concurrent(t=1:no*no*ncol*nv)
         taur(t) = taur_own_item(TRC_DC_INDEX(t), no, nv, ncol, tau)
      end do
   end subroutine kernel_pack_taur_own

   subroutine kernel_denominator_t1(no, nv, eps_o, eps_v, t1n)
      !! t1n(i,a) /= e_i - e_a
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      real(dp), intent(inout) :: t1n(no*nv)
      integer :: t

      do concurrent(t=1:no*nv)
         t1n(t) = t1n(t)/(eps_o(mod(t - 1, no) + 1) - eps_v((t - 1)/no + 1))
      end do
   end subroutine kernel_denominator_t1

   subroutine kernel_t2_base(no, nv, ovov, t2n)
      !! t2n(i,j,a,b) = ovov(i,a,j,b)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp), intent(out) :: t2n(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         t2n(t) = base_item(TRC_DC_INDEX(t), no, nv, ovov)
      end do
   end subroutine kernel_t2_base

   subroutine kernel_perm_r1(no, nv, r1, term)
      !! term(i,j,a,b) = r1(i,a,j,b)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: r1(no, nv, no, nv)
      real(dp), intent(out) :: term(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         term(t) = perm_r1_item(TRC_DC_INDEX(t), no, nv, r1)
      end do
   end subroutine kernel_perm_r1

   subroutine kernel_pack_x_b(no, nv, y, ooov, x)
      !! x(k,i,j,a) = y(k,j,i,a) + ooov(j,k,i,a)     (tmp2b(a,k,i,j) of mqc)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: y(no, no, no, nv), ooov(no, no, no, nv)
      real(dp), intent(out) :: x(no*no*no*nv)
      integer :: t

      do concurrent(t=1:no*no*no*nv)
         x(t) = x_b_item(TRC_DC_INDEX(t), no, nv, y, ooov)
      end do
   end subroutine kernel_pack_x_b

   subroutine kernel_add_sym(no, nv, factor, term, t2n)
      !! t2n(i,j,a,b) += factor [term(i,j,a,b) + term(j,i,b,a)]: the `tmp + tmp.transpose(1,0,3,2)` of every PySCF line
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: term(no, no, nv, nv)
      real(dp), intent(inout) :: t2n(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         t2n(t) = t2n(t) + sym_item(TRC_DC_INDEX(t), no, nv, factor, term)
      end do
   end subroutine kernel_add_sym

   subroutine kernel_add_ladder(no, nv, h, t2n)
      !! t2n(i,j,a,b) += h(i,j,a,b)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: h(no, no, nv, nv)
      real(dp), intent(inout) :: t2n(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         t2n(t) = t2n(t) + ladder_item(TRC_DC_INDEX(t), no, nv, h)
      end do
   end subroutine kernel_add_ladder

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

   subroutine kernel_add_ring(no, nv, which, factor, r, t2n)
      !! t2n(i,j,a,b) += factor [S(i,j,a,b) + S(j,i,b,a)], S scattered from r(ai,jb): which = 1 reads
      !! r((i-1)v+a, (b-1)o+j), which = 2 (the swapped term) r((i-1)v+b, (a-1)o+j)
      integer, intent(in) :: no, nv, which
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: r(no*nv, no*nv)
      real(dp), intent(inout) :: t2n(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         t2n(t) = t2n(t) + ring_item(TRC_DC_INDEX(t), no, nv, which, factor, r)
      end do
   end subroutine kernel_add_ring

   subroutine kernel_add_ring_z(no, nv, r, t2n)
      !! t2n(i,j,a,b) += -1/2 [Z(ai;jb) + Z(bj;ia)] - [Z(bi;ja) + Z(aj;ib)], Z = r(ai,jb): the Z term of the rings, which reads
      !! the one product at both positions, each with its (j,i,b,a) image from the symmetrisation
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: r(no*nv, no*nv)
      real(dp), intent(inout) :: t2n(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         t2n(t) = t2n(t) + ring_z_item(TRC_DC_INDEX(t), no, nv, r)
      end do
   end subroutine kernel_add_ring_z

   subroutine rccsd_update_denominator_t2(no, nv, eps_o, eps_v, t2n)
      !! TEST ENTRY of the one-rank path's denominator: t2n(i,j,a,b) /= (e_i + e_j) - (e_a + e_b) through `kernel_denominator_t2`
      !! (the kernel `step` runs), on host arrays, mapped here for the call (check_rccsd_slab compares it with
      !! trc_rccsd_slab's `rccsd_slab_denominator` to the bit)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      real(dp), intent(inout) :: t2n(no*no*nv*nv)

      !$acc enter data copyin(eps_o, eps_v, t2n)
      call kernel_denominator_t2(no, nv, eps_o, eps_v, t2n)
      !$acc update self(t2n)
      !$acc exit data delete(eps_o, eps_v, t2n)
   end subroutine rccsd_update_denominator_t2

   subroutine kernel_denominator_t2(no, nv, eps_o, eps_v, t2n)
      !! t2n(i,j,a,b) /= (e_i + e_j) - (e_a + e_b)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      real(dp), intent(inout) :: t2n(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         t2n(t) = t2n(t)/denominator_item(TRC_DC_INDEX(t), no, nv, eps_o, eps_v)
      end do
   end subroutine kernel_denominator_t2

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies, no
      !! arrays of their own. A flat 1-based index t is the position in the
      !! DESTINATION, first index fastest.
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

   pure function lamp_ooov_item(t, no, ncl, f1, c1, f2, ooov) result(v)
      !! lamp(k,l,cl,i) = 2 ooov(k,i,l,c) - ooov(l,i,k,c), position t of (no, no, ncl, no)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, ncl, f1, c1, f2
      real(dp), intent(in) :: ooov(no, no, no, *)
      real(dp) :: v
      integer :: k, l, cl, c, i

      call split4(t, no, no, ncl, k, l, cl, i)
      c = slab_virtual(cl, f1, c1, f2)
      v = 2.0_dp*ooov(k, i, l, c) - ooov(l, i, k, c)
   end function lamp_ooov_item

   pure function lamp_item(t, no, nv, lam) result(v)
      !! lamp(k,l,c,i) = lam(k,i,l,c), position t of (no, no, nv, no)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: lam(no, no, no, nv)
      real(dp) :: v
      integer :: k, l, c, i

      call split4(t, no, no, nv, k, l, c, i)
      v = lam(k, i, l, c)
   end function lamp_item

   pure function t1_small_item(t, no, nv, t1, t2, fvv, foo, fov, ovov, oovv) result(v)
      !! The four small T1 lines at (i,a), position t of (no, nv); each in the order of the module header
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv), fvv(nv, nv), foo(no, no), fov(no, nv)
      real(dp), intent(in) :: ovov(no, nv, no, nv), oovv(no, no, nv, nv)
      real(dp) :: v
      integer :: i, a, c, k

      i = mod(t - 1, no) + 1
      a = (t - 1)/no + 1
      v = 0.0_dp
      ! 'ac,ic->ia' and '-ki,ka->ia'
      do c = 1, nv
         v = v + fvv(a, c)*t1(i, c)
      end do
      do k = 1, no
         v = v - foo(k, i)*t1(k, a)
      end do
      ! '2 kc,kica->ia', '-kc,ikca->ia', 'kc,ic,ka->ia'
      do c = 1, nv
         do k = 1, no
            v = v + fov(k, c)*(2.0_dp*t2(k, i, c, a) - t2(i, k, c, a)) + fov(k, c)*t1(i, c)*t1(k, a)
         end do
      end do
      ! '2 kcai,kc->ia' with (kc|ai) = ovov(k,c,i,a); '-kiac,kc->ia'
      do c = 1, nv
         do k = 1, no
            v = v + (2.0_dp*ovov(k, c, i, a) - oovv(k, i, a, c))*t1(k, c)
         end do
      end do
   end function t1_small_item

   pure function t1_small_own_dst(t, no, f1, c1, f2) result(p)
      !! Position in t1n(i,a) of the element at position t of (no, ncol) = (i, al), a the virtual of the column al
      !$acc routine seq
      integer, intent(in) :: t, no, f1, c1, f2
      integer :: p
      integer :: i, al

      i = mod(t - 1, no) + 1
      al = (t - 1)/no + 1
      p = i + no*(slab_virtual(al, f1, c1, f2) - 1)
   end function t1_small_own_dst

   pure function t1_small_own_item(t, no, nv, f1, c1, f2, own, iown, t1, t2, fvv, foo, fov, ovov, oovv) result(v)
      !! `t1_small_item` at (i,a), a the virtual of the column al, position t of (no, ncol), with every read of t2, ovov and
      !! oovv in a LAST-index column a (the slab's own): the pair symmetries t2(i,k,c,a) is read as is, and
      !!   oovv(k,i,a,c) = oovv(k,i,c,a)   ((ki|ac) = (ki|ca), the two virtuals of b_vv are symmetric)
      !! The t2 reads of `t1_small_item` were t2(k,i,c,a) and t2(i,k,c,a) (last slot a already) and ovov(k,c,i,a) (last slot a):
      !! only oovv's third slot changes. Equal to `t1_small_item` up to the rounding of the pair symmetry of oovv. With `own` t2
      !! holds the slab's columns, so its last index is the column al
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      logical, intent(in) :: own, iown   !! t2 holds only the slab's columns; ovov and oovv do
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, *), fvv(nv, nv), foo(no, no), fov(no, nv)
      real(dp), intent(in) :: ovov(no, nv, no, *), oovv(no, no, nv, *)
      real(dp) :: v
      integer :: i, a, c, k, al, ac, ai

      i = mod(t - 1, no) + 1
      al = (t - 1)/no + 1
      a = slab_virtual(al, f1, c1, f2)
      ac = merge(al, a, own)
      ai = merge(al, a, iown)
      v = 0.0_dp
      ! 'ac,ic->ia' and '-ki,ka->ia'
      do c = 1, nv
         v = v + fvv(a, c)*t1(i, c)
      end do
      do k = 1, no
         v = v - foo(k, i)*t1(k, a)
      end do
      ! '2 kc,kica->ia', '-kc,ikca->ia', 'kc,ic,ka->ia'
      do c = 1, nv
         do k = 1, no
            v = v + fov(k, c)*(2.0_dp*t2(k, i, c, ac) - t2(i, k, c, ac)) + fov(k, c)*t1(i, c)*t1(k, a)
         end do
      end do
      ! '2 kcai,kc->ia' with (kc|ai) = ovov(k,c,i,a); '-kiac,kc->ia' with oovv(k,i,a,c) read at (k,i,c,a)
      do c = 1, nv
         do k = 1, no
            v = v + (2.0_dp*ovov(k, c, i, ai) - oovv(k, i, c, ai))*t1(k, c)
         end do
      end do
   end function t1_small_own_item

   pure function slab_virtual(dl, f1, c1, f2) result(d)
      !! The virtual of column dl of a slab: the first block's f1 .. f1 + c1 - 1, then the second's from f2
      !$acc routine seq
      integer, intent(in) :: dl, f1, c1, f2
      integer :: d

      if (dl <= c1) then
         d = f1 + dl - 1
      else
         d = f2 + (dl - c1) - 1
      end if
   end function slab_virtual

   pure function ycomb_item(t, no, nv, f1, c1, f2, tau) result(v)
      !! y(i,c,k,dl) = 2 tau(i,k,c,d) - tau(i,k,d,c), position t of (no, nv, no, ncol)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      real(dp), intent(in) :: tau(no, no, nv, nv)
      real(dp) :: v
      integer :: i, c, k, dl, d

      call split4(t, no, nv, no, i, c, k, dl)
      d = slab_virtual(dl, f1, c1, f2)
      v = 2.0_dp*tau(i, k, c, d) - tau(i, k, d, c)
   end function ycomb_item

   pure function ycomb_rows_item(t, no, nv, ncol, f1, c1, f2, own, tau) result(v)
      !! y(i,cl,k,d) = 2 tau(i,k,c,d) - tau(i,k,d,c), position t of (no, ncol, no, nv), both read in a LAST-index column c (the
      !! slab's own): tau(i,k,c,d) = tau(k,i,d,c), the pair symmetry of tau. The slab form has it (`tau_symmetric`, checked by
      !! `rccsd_update_t1_partial`): t2 is pair-exact from the first DIIS unpack or finish on, and in iteration 1 on the first rank
      !! (the MP2 start) to rounding (3.5e-18 measured on water); tau - t2 = t1(i,c) t1(k,d) is symmetric to the bit
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, ncol, f1, c1, f2
      logical, intent(in) :: own
      real(dp), intent(in) :: tau(no, no, nv, *)
      real(dp) :: v
      integer :: i, cl, k, d, c

      call split4(t, no, ncol, no, i, cl, k, d)
      c = merge(cl, slab_virtual(cl, f1, c1, f2), own)
      v = 2.0_dp*tau(k, i, d, c) - tau(i, k, d, c)
   end function ycomb_rows_item

   pure function taur_item(t, no, nv, f1, c1, f2, own_slab, own, tau) result(v)
      !! taur(k,l,c,al) = tau(k,l,a,c), position t of (no, no, nv, ncol); with `own_slab` the pair-symmetric twin tau(l,k,c,a)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      logical, intent(in) :: own_slab, own
      real(dp), intent(in) :: tau(no, no, nv, *)
      real(dp) :: v
      integer :: k, l, c, al, a

      call split4(t, no, no, nv, k, l, c, al)
      a = merge(al, slab_virtual(al, f1, c1, f2), own)
      if (own_slab) then
         v = tau(l, k, c, a)
      else
         v = tau(k, l, a, c)
      end if
   end function taur_item

   pure function taur_own_item(t, no, nv, ncol, tau) result(v)
      !! taur(k,l,cl,a) = tau(k,l,a,cl), position t of (no, no, ncol, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, ncol
      real(dp), intent(in) :: tau(no, no, nv, *)
      real(dp) :: v
      integer :: k, l, cl, a

      call split4(t, no, no, ncol, k, l, cl, a)
      v = tau(k, l, a, cl)
   end function taur_own_item

   pure function base_item(t, no, nv, ovov) result(v)
      !! ovov(i,a,j,b) at t2n(i,j,a,b), position t of (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      v = ovov(i, a, j, b)
   end function base_item

   pure function perm_r1_item(t, no, nv, r1) result(v)
      !! r1(i,a,j,b) at term(i,j,a,b), position t of (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: r1(no, nv, no, nv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      v = r1(i, a, j, b)
   end function perm_r1_item

   pure function x_b_item(t, no, nv, y, ooov) result(v)
      !! x(k,i,j,a) = y(k,j,i,a) + ooov(j,k,i,a), position t of (no, no, no, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: y(no, no, no, nv), ooov(no, no, no, nv)
      real(dp) :: v
      integer :: k, i, j, a

      call split4(t, no, no, no, k, i, j, a)
      v = y(k, j, i, a) + ooov(j, k, i, a)
   end function x_b_item

   pure function sym_item(t, no, nv, factor, term) result(v)
      !! factor [term(i,j,a,b) + term(j,i,b,a)] at position t of (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: term(no, no, nv, nv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      v = factor*(term(i, j, a, b) + term(j, i, b, a))
   end function sym_item

   pure function ladder_item(t, no, nv, h) result(v)
      !! h(i,j,a,b) at position t of (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: h(no, no, nv, nv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      v = h(i, j, a, b)
   end function ladder_item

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

   pure function ring_item(t, no, nv, which, factor, r) result(v)
      !! factor [S(i,j,a,b) + S(j,i,b,a)] at position t of (no, no, nv, nv), S scattered from r as in `kernel_add_ring`
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, which
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: r(no*nv, no*nv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      if (which == 1) then
         v = factor*(r((i - 1)*nv + a, (b - 1)*no + j) + r((j - 1)*nv + b, (a - 1)*no + i))
      else
         v = factor*(r((i - 1)*nv + b, (a - 1)*no + j) + r((j - 1)*nv + a, (b - 1)*no + i))
      end if
   end function ring_item

   pure function ring_z_item(t, no, nv, r) result(v)
      !! -1/2 [S1(i,j,a,b) + S1(j,i,b,a)] - [S2(i,j,a,b) + S2(j,i,b,a)] at position t of (no, no, nv, nv), S1 and S2 the two
      !! reads of r in `ring_item` (which = 1 and 2)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: r(no*nv, no*nv)
      real(dp) :: v

      v = ring_item(t, no, nv, 1, -0.5_dp, r) + ring_item(t, no, nv, 2, -1.0_dp, r)
   end function ring_z_item

   pure function denominator_item(t, no, nv, eps_o, eps_v) result(v)
      !! (e_i + e_j) - (e_a + e_b) at position t of (no, no, nv, nv): the pair-symmetric order, the same expression as
      !! trc_rccsd_slab's `rccsd_slab_denominator` (written out here: an item routine called from a `do concurrent` body is
      !! of this module; check_rccsd_slab compares the two to the bit through `rccsd_update_denominator_t2`, which runs
      !! `kernel_denominator_t2`)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      v = (eps_o(i) + eps_o(j)) - (eps_v(a) + eps_v(b))
   end function denominator_item

end module trc_rccsd_update
