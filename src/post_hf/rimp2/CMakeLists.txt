target_sources(
  ${main_lib}
  PRIVATE
          trc_rimp2_driver.F90       # RI-MP2 on the RHF reference, resident
          trc_rimp2_relax.F90        # the RI-MP2 gradient's fitted side: amplitudes, Lagrangian, 3c/2c terms
          trc_rimp2_grad.F90                 # the analytic RI-MP2 gradient: Z-vector, relaxed densities, assembly
          trc_df_hess_integrals.F90  # derivative tensors and contracted second derivatives of (mu nu|P) and (P|Q)
          trc_rimp2_hess.F90                 # the analytic RI-MP2 Hessian
)
