target_sources(
  ${main_lib}
  PRIVATE
          trc_cphf_fit.F90            # the fitted (--df) response potential of several densities at once
          trc_cphf.F90                # coupled-perturbed HF: the orbital-response solve and the static polarizability
          trc_cphf_shared.F90         # the coupled-perturbed equations of many right-hand sides in one space of trial vectors
          trc_cpks.F90                # coupled-perturbed KS: trc_cphf plus the XC kernel response, RKS LDA/GGA
          trc_nmr.F90                 # nuclear magnetic shielding tensors over gauge-including orbitals
          trc_tddft_df.F90            # the fitted (--df) products J, (ij|ab), (ib|ja) of the TDA/RPA matvec: MO blocks over the auxiliary index, batched GEMMs, rebuilt when they do not fit
          trc_tddft.F90               # TDA/CIS (fock_split_many) and full-RPA (fock_nosym_many) singlet and triplet excitation energies, block Davidson over folded Fock builds + fxc_apply_many
          trc_tddft_grad.F90          # TDA/CIS excited-state nuclear gradients for several roots: Z-vector, one gradient_pairs sweep, XC response
          trc_tddft_rpa_grad.F90      # the same for the full RPA (TDHF / Casida TDDFT): X + Y and X - Y in the Z-vector and the derivative pairs
          trc_tddft_open.F90          # the unrestricted (UHF/UKS) operator and the collinear spin-flip TDA with <S^2>, over the same solver
          trc_tddft_run.F90           # the entry the C ABI and CLI call: energies and one root's gradient from a converged SCF, grid response on by default
          trc_triplet_response.F90    # the static response to a triplet perturbation: trc_cphf's CG over exchange plus the spin-difference kernel
          trc_nmr_isotopes.F90        # the observed isotopes' g factors and the units of a spin-spin coupling
          trc_spin_coupling.F90       # Fermi-contact spin-spin couplings: orbitals at the nuclei, one triplet response per nucleus
          trc_field_derivatives.F90   # d(dipole)/dR and d(polarizability)/dR from field responses only: IR and Raman
)
