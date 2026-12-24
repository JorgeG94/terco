target_sources(
  ${main_lib}
  PRIVATE
          trc_hess_integrals.F90      # launches of the generated Hessian kernels: 1e and 2e second derivatives, derivative Fock matrices
          trc_df_hess_integrals.F90   # derivative tensors and contracted second derivatives of (mu nu|P) and (P|Q)
          trc_df_hess.F90             # the density-fitted two-electron part: skeleton, derivative Fock matrices
          trc_scf_hess_pcm.F90        # the polarisable continuum: skeleton, derivative Fock matrices, response
          trc_xc_hess.F90             # a functional's part: skeleton, derivative potential matrices, response kernel
          trc_scf_hess.F90            # the analytic Hessian: skeleton terms, 3N right-hand sides, CPHF, assembly
)
