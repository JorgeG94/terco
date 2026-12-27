target_sources(
  ${main_lib}
  PRIVATE
          trc_efp_potential.F90   # one effective fragment potential in memory
          trc_efp_read.F90        # a potential from a GAMESS MAKEFP (.efp) file
          trc_efp_system.F90      # many placed fragments as flat device arrays
          trc_efp_multipole.F90   # electrostatics and the induced dipoles
          trc_efp_density.F90     # electrostatics of fragments with fitted charge densities
          trc_efp_response.F90    # the induced dipoles and quadrupoles, damped, of --efp-quantum and --efp-refined
          trc_efp_multipole_grad.F90 # what those two terms exert on the points
          trc_efp_integrals.F90   # overlap, kinetic and multipole-potential blocks of close fragment pairs
          trc_efp_slopes.F90      # what a pair feels through those matrices, given the energy's derivatives with respect to them
          trc_efp_pair.F90        # exchange repulsion, dispersion and charge transfer
          trc_efp_pair_grad.F90   # those derivatives, and the slopes of the dispersion and of the centroids
          trc_efp_energy.F90      # the interaction energy: every term, timed
          trc_efp_gradient.F90    # its gradient: a shift and a turn of every fragment
          trc_efp_session.F90     # both, for one geometry after another without sending the potentials again
)
