target_sources(
  ${main_lib}
  PRIVATE
          trc_hirshfeld_data.F90  # the Hirshfeld proatom radial tables, loaded from a data file
          trc_hirshfeld.F90    # Hirshfeld atomic charges: stockholder partition of the molecular density
          trc_fukui.F90        # Hirshfeld-condensed Fukui indices: f+/f-/f0 from three states' charges
          trc_scf_properties.F90  # dipole moment and UHF <S^2> from the converged density
          trc_chelpg.F90       # CHELPG atomic charges: point charges fitted to the electrostatic potential on a grid
          trc_localize.F90     # Foster-Boys localised valence orbitals: rotation, coefficients, centroids, Fock matrix
          trc_dma_grid.F90     # its diffuse part: the share of diffuse primitive pairs, on a divided grid
          trc_dma.F90          # Stone's distributed multipoles, charge to octupole at atoms and bond midpoints
          trc_esp_damping.F90  # electrostatic damping exponents of a fragment potential (SCREEN, SCREEN2)
)
