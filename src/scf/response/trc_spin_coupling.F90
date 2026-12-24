#include "inc/trc_dc_index.inc"

module trc_spin_coupling
   !!
   !! Indirect nuclear spin-spin coupling constants of a closed-shell RHF/RKS reference, the FERMI-CONTACT TERM
   !! ONLY: the spin-dipole and the two spin-orbit terms of Ramsey's theory are not here. The contact term is most
   !! of a coupling that involves hydrogen; the others matter with fluorine or a multiple bond between heavy atoms.
   !!
   !!     type(trc_spin_coupling_options_t) :: opts
   !!     type(trc_spin_coupling_result_t) :: res
   !!     call trc_spin_coupling_run(bas, la, scf, nocc, sopts, opts, res)
   !!     ! res%j_hz(natm, natm), res%k_reduced, res%mass, res%g
   !!
   !! Method. The contact field of nucleus A has the occupied-virtual elements
   !!     h^A_ai = (4 pi/3) phi_a(R_A) phi_i(R_A),
   !! the orbitals' values at the nucleus. It polarises the two spins with opposite signs, so its response U^A is
   !! the triplet one (trc_triplet_response: no Coulomb term, the spin-difference kernel), one right-hand side per
   !! nucleus, solved `max_batch` at a time, and
   !!     K_AB = 4 alpha^4 sum_ai h^A_ai U^B_ai   (atomic units),
   !! with U the solution of H U = -h. The sum is formed from the orbital values without storing h of all the nuclei:
   !! device memory is that of `max_batch` right-hand sides plus (nmo + nao) natm. J_AB in hertz is K_AB times the
   !! nuclear magneton squared and the g factors of the observed isotopes (trc_nmr_isotopes); K_AB in
   !! 10^19 T^2/J belongs to no isotope. The matrices are symmetric with a zero diagonal.
   !!
   !! Refused, before any work: a density-fitted, unrestricted or solvated reference, an effective core potential
   !! (the density at such a nucleus is not the all-electron one; the C ABI and the command line check it, the basis
   !! does not carry it), and what trc_xc_response_refuse_reason lists: meta-GGAs, range-separated hybrids, VV10;
   !! double hybrids too. A triplet-unstable reference (common for Hartree-Fock) is an error that says so.
   !!
   !! Spherical bases run over the Cartesian image of their orbitals, as trc_tddft_run (whose reference, engine and
   !! grid set-up this module uses).
   !!
   use pic_types, only: dp
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_constants, only: PI
   use trc_basis_types, only: trc_basis_t
   use trc_collocation, only: collocation_shell, NCART_MAX
   use trc_error, only: error_t, ERROR_VALIDATION, ERROR_GENERIC
   use trc_linalg, only: trc_linalg_t
   use trc_xc, only: trc_xc_response_refuse_reason
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name
   use trc_scf_settings, only: trc_scf_options_t, trc_scf_result_t
   use trc_scf_context, only: trc_grid_cache_t
   use trc_cphf, only: trc_cphf_options_t, trc_cphf_result_t
   use trc_tddft_run, only: tddft_run_state_t, tddft_run_state_build, tddft_run_state_release
   use trc_triplet_response, only: trc_triplet_response_t
   use trc_nmr_isotopes, only: nmr_isotopes_lookup, nmr_isotopes_hertz, nmr_isotopes_si
   implicit none
   private

   public :: trc_spin_coupling_options_t, trc_spin_coupling_result_t, trc_spin_coupling_run, trc_spin_coupling_refusal

   real(dp), parameter :: FINE_STRUCTURE = 7.2973525693e-3_dp
   !! CODATA 2018.
   real(dp), parameter :: CONTACT = 4.0_dp*PI/3.0_dp

   type :: trc_spin_coupling_options_t
      real(dp) :: conv_residual = 1.0e-8_dp
      !! Residual norm of each nucleus's response.
      integer :: max_iteration = 100
      integer :: max_batch = 8
      !! Nuclei whose responses share a pass over the integrals and the grid.
      logical :: verbose = .false.
   end type trc_spin_coupling_options_t

   type :: trc_spin_coupling_result_t
      logical :: converged = .false.
      type(error_t) :: err
      real(dp), allocatable :: k_au(:, :)
      !! (natm, natm) reduced couplings, atomic units.
      real(dp), allocatable :: k_reduced(:, :)
      !! The same in 10^19 T^2/J.
      real(dp), allocatable :: j_hz(:, :)
      !! Hertz, for the isotopes `mass`; zero for an element without one in the table (beyond Cl).
      integer, allocatable :: mass(:)
      !! (natm) mass number of the isotope, 0 without one.
      real(dp), allocatable :: g(:)
      !! (natm) its g factor.
      integer :: iterations = 0
      !! The most CG iterations a nucleus took.
   end type trc_spin_coupling_result_t

contains

   function trc_spin_coupling_refusal(sopts) result(msg)
      !! Why this run cannot happen for the SCF's settings alone, or an empty string.
      type(trc_scf_options_t), intent(in) :: sopts
      character(len=256) :: msg
      type(trc_xc_functional_t) :: func

      msg = ""
      if (len_trim(sopts%functional) > 0) then
         if (.not. xc_functional_by_name(trim(sopts%functional), func)) then
            msg = "trc_spin_coupling: unknown functional '"//trim(sopts%functional)//"'"
         else if (func%pt2_cos /= 0.0_dp .or. func%pt2_css /= 0.0_dp) then
            msg = "trc_spin_coupling: a double hybrid's correlation has no response here"
         else
            msg = trc_xc_response_refuse_reason(func, "trc_spin_coupling")
         end if
      end if
      if (len_trim(msg) > 0) return
      if (sopts%df) then
         msg = "trc_spin_coupling: a density-fitted (--df) reference is not implemented; use exact integrals"
      else if (len_trim(sopts%pcm_model) > 0) then
         msg = "trc_spin_coupling: a continuum solvent is not implemented"
      end if
   end function trc_spin_coupling_refusal

   subroutine trc_spin_coupling_run(b, la, scf, nocc, sopts, opts, res, cache)
      !!
      !! The Fermi-contact couplings between all the nuclei of `b` at the converged restricted SCF `scf`
      !! (`nocc` doubly occupied orbitals, `sopts` the settings it ran with). `cache` is the SCF's own grid cache,
      !! to save rebuilding the grid. A refusal or a failed response is in `res%err`.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_spin_coupling_options_t), intent(in) :: opts
      type(trc_spin_coupling_result_t), intent(out) :: res
      type(trc_grid_cache_t), intent(inout), optional :: cache
      type(tddft_run_state_t) :: state
      character(len=256) :: reason
      integer :: natm, ia, ib

      reason = trc_spin_coupling_refusal(sopts)
      if (len_trim(reason) == 0) then
         if (scf%nspin /= 1) then
            reason = "trc_spin_coupling: needs a restricted reference (an unrestricted SCF is not implemented)"
         else if (nocc < 1 .or. nocc >= size(scf%cmo, 2)) then
            reason = "trc_spin_coupling: needs both occupied and virtual orbitals"
         else if (scf%n_lindep /= 0) then
            reason = "trc_spin_coupling: the reference dropped functions for linear dependence, which is not implemented"
         end if
      end if
      if (len_trim(reason) > 0) then
         call res%err%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      call tddft_run_state_build(b, scf, nocc, sopts, .false., state, res%err, cache)
      if (.not. res%err%has_error()) call contact_couplings(b, la, state, opts, res, cache)
      call tddft_run_state_release(state)
      if (res%err%has_error()) return

      natm = size(res%k_au, 1)
      allocate (res%mass(natm), res%g(natm), res%j_hz(natm, natm), res%k_reduced(natm, natm))
      ! A ghost centre has no nucleus: no isotope, so no coupling in hertz.
      call nmr_isotopes_lookup(merge(b%at_elem, 0, b%at_z > 0.0_dp), res%mass, res%g)
      do ib = 1, natm
         do ia = 1, natm
            res%j_hz(ia, ib) = nmr_isotopes_hertz(res%k_au(ia, ib), res%g(ia), res%g(ib))
            res%k_reduced(ia, ib) = nmr_isotopes_si(res%k_au(ia, ib))
         end do
      end do
      res%converged = .true.
   end subroutine trc_spin_coupling_run

   subroutine contact_couplings(b, la, state, opts, res, cache)
      !! res%k_au: the orbitals at the nuclei, then per group of nuclei the right-hand sides, their response and
      !! its contraction with every nucleus.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(tddft_run_state_t), intent(inout) :: state
      type(trc_spin_coupling_options_t), intent(in) :: opts
      type(trc_spin_coupling_result_t), intent(inout) :: res
      type(trc_grid_cache_t), intent(inout), optional :: cache
      type(trc_triplet_response_t) :: resp
      type(trc_cphf_options_t) :: copts
      type(trc_cphf_result_t) :: cres
      real(dp), allocatable :: chi(:, :), vocc(:, :), vvir(:, :), bvec(:, :, :), u(:, :, :), uocc(:, :), k(:, :)
      character(len=256) :: reason
      integer :: natm, nocc, nvir, a0, nb, ncol, c

      natm = size(b%at_r, 2)
      nb = max(1, min(opts%max_batch, natm))
      copts%conv_residual = opts%conv_residual
      copts%max_iteration = opts%max_iteration
      copts%verbose = opts%verbose
      if (state%from_cache) then
         call resp%setup(b, la, state%ref, copts, nb, reason, cache%xg)
      else
         call resp%setup(b, la, state%ref, copts, nb, reason, state%xg)
      end if
      if (len_trim(reason) > 0) then
         call res%err%set(ERROR_VALIDATION, trim(reason))
         return
      end if
      nocc = resp%nocc
      nvir = resp%nvir

      allocate (chi(b%nao, natm), vocc(nocc, natm), vvir(nvir, natm), bvec(nvir, nocc, nb), u(nvir, nocc, nb), &
                uocc(nvir, natm), k(natm, natm))
      !$acc enter data create(chi, vocc, vvir, bvec, u, uocc, k)
      call orbitals_at_nuclei(b%nshell, size(b%sh_e, 1), b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, b%sh_ao, b%nao, natm, &
                              b%at_r, chi)
      call la%gemm_mat(resp%cocc, chi, vocc, transa="T")
      call la%gemm_mat(resp%cvir, chi, vvir, transa="T")
      do a0 = 1, natm, nb
         ncol = min(nb, natm - a0 + 1)
         call contact_rhs(nvir, nocc, natm, a0, ncol, vocc, vvir, bvec)
         if (state%from_cache) then
            call resp%solve(b, state%eri, la, bvec(:, :, 1:ncol), u(:, :, 1:ncol), cres, cache%xg)
         else
            call resp%solve(b, state%eri, la, bvec(:, :, 1:ncol), u(:, :, 1:ncol), cres, state%xg)
         end if
         res%iterations = max(res%iterations, maxval(cres%iterations))
         if (.not. cres%converged) then
            call res%err%set(ERROR_GENERIC, "trc_spin_coupling: "//trim(cres%message))
            exit
         end if
         do c = 1, ncol
            call la%gemm_mat(u(:, :, c), vocc, uocc)
            call contract_nuclei(nvir, natm, vvir, uocc, k(:, a0 + c - 1))
         end do
         if (opts%verbose) then
            call global_logger%info("   spin-spin coupling: nuclei "//to_string(a0)//" to "//to_string(a0 + ncol - 1)// &
                                    " of "//to_string(natm)//", "//to_string(maxval(cres%iterations))//" iterations")
         end if
      end do
      if (.not. res%err%has_error()) then
         !$acc update self(k)
         do c = 1, natm
            k(c, c) = 0.0_dp
         end do
         ! Symmetric by the operator's symmetry: the triangles differ by the solves' residuals and are averaged.
         res%k_au = 4.0_dp*FINE_STRUCTURE**4*CONTACT*0.5_dp*(k + transpose(k))
      end if
      !$acc exit data delete(chi, vocc, vvir, bvec, u, uocc, k)
      call resp%release()
   end subroutine contact_couplings

   subroutine orbitals_at_nuclei(nbas, maxnp, sh_l, sh_np, sh_e, sh_c, sh_r, sh_ao, nao, natm, at_r, chi)
      !! chi(mu, A): every Cartesian AO at every nucleus.
      integer, intent(in) :: nbas, maxnp, nao, natm
      integer, intent(in) :: sh_l(nbas), sh_np(nbas), sh_ao(nbas)
      real(dp), intent(in) :: sh_e(maxnp, nbas), sh_c(maxnp, nbas), sh_r(3, nbas), at_r(3, natm)
      real(dp), intent(inout) :: chi(nao, natm)
      integer :: q
      !$acc enter data copyin(sh_l, sh_np, sh_e, sh_c, sh_r, sh_ao, at_r)
      do concurrent(q=1:nbas*natm)
         call shell_at_nucleus(TRC_DC_INDEX(q), nbas, maxnp, sh_l, sh_np, sh_e, sh_c, sh_r, sh_ao, nao, natm, at_r, chi)
      end do
      !$acc exit data delete(sh_l, sh_np, sh_e, sh_c, sh_r, sh_ao, at_r)
   end subroutine orbitals_at_nuclei

   pure subroutine shell_at_nucleus(q, nbas, maxnp, sh_l, sh_np, sh_e, sh_c, sh_r, sh_ao, nao, natm, at_r, chi)
      !! The AOs of one shell at one nucleus, q = (A - 1) nbas + shell.
      !$acc routine seq
      integer, intent(in) :: q, nbas, maxnp, nao, natm
      integer, intent(in) :: sh_l(nbas), sh_np(nbas), sh_ao(nbas)
      real(dp), intent(in) :: sh_e(maxnp, nbas), sh_c(maxnp, nbas), sh_r(3, nbas), at_r(3, natm)
      real(dp), intent(inout) :: chi(nao, natm)
      real(dp) :: cs(NCART_MAX), gs(3, NCART_MAX), d(3)
      integer :: ish, iat, m
      iat = (q - 1)/nbas + 1
      ish = q - (iat - 1)*nbas
      d(1) = at_r(1, iat) - sh_r(1, ish)
      d(2) = at_r(2, iat) - sh_r(2, ish)
      d(3) = at_r(3, iat) - sh_r(3, ish)
      call collocation_shell(sh_l(ish), sh_np(ish), sh_e(1:sh_np(ish), ish), sh_c(1:sh_np(ish), ish), d, cs, gs)
      do m = 1, (sh_l(ish) + 1)*(sh_l(ish) + 2)/2
         chi(sh_ao(ish) + m - 1, iat) = cs(m)
      end do
   end subroutine shell_at_nucleus

   subroutine contact_rhs(nvir, nocc, natm, a0, ncol, vocc, vvir, bvec)
      !! bvec(a, i, c) = (4 pi/3) phi_a(R) phi_i(R) at nucleus a0 + c - 1.
      integer, intent(in) :: nvir, nocc, natm, a0, ncol
      real(dp), intent(in) :: vocc(nocc, natm), vvir(nvir, natm)
      real(dp), intent(inout) :: bvec(nvir, nocc, ncol)
      integer :: a, i, c
      do concurrent(c=1:ncol, i=1:nocc, a=1:nvir)
         bvec(a, i, c) = CONTACT*vvir(a, a0 + c - 1)*vocc(i, a0 + c - 1)
      end do
   end subroutine contact_rhs

   subroutine contract_nuclei(nvir, natm, vvir, uocc, k)
      !! k(A) = sum_a phi_a(R_A) [U phi_occ(R_A)]_a for every nucleus A.
      integer, intent(in) :: nvir, natm
      real(dp), intent(in) :: vvir(nvir, natm), uocc(nvir, natm)
      real(dp), intent(inout) :: k(natm)
      integer :: iat, m
      real(dp) :: s
      do concurrent(iat=1:natm) local(s, m)
         s = 0.0_dp
         do m = 1, nvir
            s = s + vvir(m, iat)*uocc(m, iat)
         end do
         k(iat) = s
      end do
   end subroutine contract_nuclei

end module trc_spin_coupling
