module trc_api
   !!
   !! The consumer-facing API: a device-resident basis object and batched drivers.
   !!
   !! Everything below the kernels computes one shell block per `!$acc routine seq`
   !! call, which suits a generator but not a caller. This module is the boundary: the
   !! basis is handed over once and stays on the device, and each driver is one
   !! `do concurrent` over shell pairs. The basis is accepted in libcint's
   !! atm/bas/env layout and converted once to a structure-of-arrays container:
   !!
   !!     type(trc_basis_t) :: b
   !!     call b%from_libcint(atm, natm, bas, nshell, env)
   !!     call b%to_device()
   !!     call trc_1e(b, smat, tmat, vmat)      ! nao x nao each
   !!     call b%release()
   !!
   !! S, T and V are one call because they share the shell-pair quantities.
   !! One-electron drivers need no atomics: distinct shell pairs write disjoint blocks.
   !! The module re-exports trc_basis_types, trc_device_binding and trc_integrals.
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_scf_properties, only: scf_properties_dipole_moment, scf_properties_spin_square, scf_properties_multiplicity
   use trc_device_binding, only: trc_bind_device, trc_bind_device_env, trc_local_rank_env
   use trc_integrals, only: trc_1e, trc_1e_gradient, trc_multipoles, trc_df_2c, trc_df_3c, &
                            trc_pcm_potential, trc_pcm_fock, PCM_LMAX, TRC_NMULT, TRC_MAXL
   implicit none
   private
   public :: trc_basis_t, trc_pairlist_t
   public :: trc_1e, trc_1e_gradient, trc_multipoles, trc_df_2c, trc_df_3c
   public :: trc_pcm_potential, trc_pcm_fock, PCM_LMAX
   public :: trc_bind_device, trc_bind_device_env, trc_local_rank_env
   public :: TRC_NMULT, TRC_MAXL
   public :: scf_properties_dipole_moment, scf_properties_spin_square, scf_properties_multiplicity
end module trc_api
