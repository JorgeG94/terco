target_sources(
  ${main_lib}
  PRIVATE
          trc_hess_integrals.F90      # launches of the generated Hessian kernels: 1e and 2e second derivatives, derivative Fock matrices
          trc_scf_hess.F90            # the analytic RHF Hessian: skeleton terms, 3N right-hand sides, CPHF, assembly
)
