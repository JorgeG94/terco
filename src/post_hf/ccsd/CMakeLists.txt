target_sources(
  ${main_lib}
  PRIVATE
          trc_rccsd_steps.F90         # RI-CCSD(T): the step table's rows and the flop helpers every stage shares
          trc_rccsd_stream.F90        # RI-CCSD(T): whether the ladder streams (vv|P) from the host (option, environment, auto)
          trc_rccsd_vvtile.F90        # RI-CCSD(T): tiles of rows of (vv|P) between the host array and a packed tile
          trc_rccsd_vvstore.F90       # RI-CCSD(T): one host copy of (vv|P) per node, in an MPI shared-memory window
          trc_rccsd_t2store.F90       # RI-CCSD(T): one host copy of the converged t2 per node, pair-major, for the triples
          trc_rccsd_ints.F90          # RI-CCSD(T): the fitted MO integral blocks (oooo, ooov, oovv, ovov, ovvv, B)
          trc_rccsd_inter.F90         # RI-CCSD(T): tau, Foo/Fvv/Fov/Loo/Lvv, the energy functional, MP2 amplitudes
          trc_rccsd_w.F90             # RI-CCSD(T): the two-particle intermediates Woooo, Wvoov, Wvovo
          trc_rccsd_ladder.F90        # RI-CCSD(T): the particle-particle ladder (assembled and direct forms) and its t1 dressing
          trc_rccsd_slab.F90          # RI-CCSD(T): the new t2 as slabs by the last virtual index: terms, rings, pair-exact finish
          trc_rccsd_lambda_inter.F90   # RI-CCSD Lambda: the once-per-solve intermediates, no o v^3 or v^4 array
          trc_rccsd_update.F90        # RI-CCSD(T): the T1/T2 amplitude update (Hirata Eqs. 35-36) from the modules above
          trc_rccsd_diis.F90          # RI-CCSD(T): amplitude DIIS and the step measure, on the device
          trc_rccsd_mpi.F90             # RI-CCSD(T): the collective calls of the multi-rank run
          trc_rccsd_xfer.F90           # RI-CCSD(T): amplitudes and partial ladders between ranks, packed, host or device buffers
          trc_rccsd_layout.F90          # RI-CCSD(T): the split of the amplitudes by virtual index over the ranks (pure)
          trc_rccsd_exch.F90            # RI-CCSD(T): ring, transpose, packed reduce and allgather over that split
          trc_rccsd_ledger.F90          # RI-CCSD(T): the device bytes of the slab form of the update per rank, itemised (pure)
          trc_rccsd_ddiis.F90           # RI-CCSD(T): the DIIS history distributed over the ranks (segments scattered and gathered)
          trc_rccsd_share.F90           # RI-CCSD(T): the d ranges of the ladder over the ranks of a run
          trc_rccsd_dist.F90            # RI-CCSD(T): the top of an iteration over ranks, and a follower's loop
          trc_rccsd_report.F90        # RI-CCSD(T): the work, rate and per-GPU arithmetic of the multi-rank report
          trc_rccsd_driver.F90        # RI-CCSD(T): the iteration driver, convergence, result and handle
          trc_rccsd_lambda_update.F90  # RI-CCSD Lambda: one update of l1, l2, no o v^3 or v^4 array
          trc_rccsd_lambda.F90         # RI-CCSD Lambda: the iteration, DIIS, convergence, refusals
          trc_rccsd_density.F90        # RI-CCSD: the unrelaxed correlation densities for the gradient, no o v^3 or v^4 array
          trc_rccsd_grad_fitted.F90    # RI-CCSD gradient: orbital Lagrangian, 3c/2c derivative terms from g3
          trc_rccsd_grad.F90           # RI-CCSD gradient: Z-vector, relaxed densities, assembly; the entry point
          trc_rccsd_triples_dev.F90   # RI-CCSD(T): the (T) correction on the device, tiled gemms and one energy kernel
          trc_rccsd_triples_ijk.F90   # RI-CCSD(T): the (T) correction on the device, driven by occupied triples
          trc_rccsd_triples_vtile.F90 # RI-CCSD(T): the (T) correction on the device in tiles of virtuals, no nv^3 array
          trc_rccsd_triples_vblock.F90 # RI-CCSD(T): the (T) correction on the device in blocks of three virtual tiles
          trc_rccsd_triples.F90       # RI-CCSD(T): the (T) correction, host reference (Rendell-Lee-Komornicki)
          trc_rccsd_triples_response.F90  # RI-CCSD(T): the (T) response (adjoints, Lambda sources, g3, density), host reference
          trc_rccsd_triples_reverse.F90   # RI-CCSD(T): the (T) response on the device, one reverse pass over the occupied-driven (T)
          trc_uccsd_ints.F90          # open-shell RI-CCSD(T): the fitted MO integral blocks of a UHF reference, per spin and mixed
          trc_uccsd_inter.F90         # open-shell RI-CCSD(T): the amplitudes, the MP2 guess and the energy functional
          trc_uccsd_dress.F90         # open-shell RI-CCSD(T): the T1-dressed factors and Fock matrix, the T1 equation
          trc_uccsd_ladder.F90        # open-shell RI-CCSD(T): the three particle-particle ladders, chunked, b_vv dressed per chunk
          trc_uccsd_update.F90        # open-shell RI-CCSD(T): the amplitude update (rings, Wo, Fbar terms, denominators)
          trc_uccsd_diis.F90          # open-shell RI-CCSD(T): amplitude DIIS (same-spin doubles packed) and the step measure
          trc_uccsd_driver.F90        # open-shell RI-CCSD(T): the iteration driver, convergence, result and handle
          trc_uccsd_triples_dev.F90   # open-shell RI-CCSD(T): the (T) correction on the device, four spin cases
          trc_uccsd_triples.F90       # open-shell RI-CCSD(T): the (T) entry point and its host reference (uccsd_t_slow)
)
