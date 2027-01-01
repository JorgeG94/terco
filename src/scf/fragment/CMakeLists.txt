target_sources(
  ${main_lib}
  PRIVATE
          trc_efp_density_fit.F90  # a fragment's density as Gaussians that reproduce its outer potential
          trc_efp_exchange_orbitals.F90 # a fragment's localised orbitals and what its Hartree-Fock operator makes of them
          trc_efp_quantum_pair.F90 # the Hartree-Fock interaction energy of a close fragment pair, from the frozen orbitals
          trc_efp_quantum.F90      # the energy of fragments with such pairs, a fitted dispersion and many-body induction
)
