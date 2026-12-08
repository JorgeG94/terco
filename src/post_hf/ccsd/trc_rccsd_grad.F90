module trc_rccsd_grad
   !!
   !! The analytic nuclear gradient of closed-shell RI-CCSD over an exact-ERI RHF reference, frozen core included:
   !! d(E_RHF + E_RI-CCSD)/dR, and with `opts%triples` d(E_RHF + E_RI-CCSD(T))/dR.
   !!
   !! THE CHAIN, from a converged trc_rccsd_solve:
   !!   trc_rccsd_lambda        (l1, l2)
   !!   trc_rccsd_density       gamma(p,q) and g3(pq,P) = sum_rs Gamma(pqrs) b(rs,P), active orbitals
   !!   trc_rccsd_grad_fitted   the two-electron orbital Lagrangian Y(t,p) = sum_qP b(tq,P) g3(pq,P) over every
   !!                           orbital t, and the three- and two-centre derivative terms
   !!   trc_rimp2_grad          the Z-vector, the relaxed and energy-weighted densities and the four-centre
   !!                           derivative: the RI-MP2 gradient's own routines, which take any correlation density
   !!                           and Lagrangian in the (dm1mo, imat) form below
   !!
   !! ORBITAL RELAXATION. With p, q active, t any orbital, e the orbital energies and G = J - K/2 the exact
   !! reference operator, the generalised Fock matrix of the correlation part is
   !!
   !!     X(t,p) = e_t gamma(t,p) + Y(t,p) + 2 G[gamma](t,p) (p occupied)
   !!
   !! (Y(t,p) = 0 and gamma(t,p) = 0 for a frozen p), and the relaxed density gamma + z makes X symmetric:
   !!
   !!   virtual-occupied pairs (frozen occupied included)  coupled through G: the Z-vector (CPHF);
   !!   frozen - active occupied pairs                     decoupled, z = -(X_pq - X_qp)/(e_p - e_q); the energy is
   !!                                                      not invariant to them;
   !!   active-active occupied and virtual-virtual         the CCSD energy IS invariant to these rotations, so
   !!                                                      X_pq - X_qp vanishes at converged t and l: they are left
   !!                                                      out, which also keeps a small gap from amplifying the
   !!                                                      convergence noise. `opts%canonical_rotations` solves them
   !!                                                      too (decoupled, same formula, pairs closer than DEG_GAP
   !!                                                      skipped), which (T) will need; `res%asym_active` reports
   !!                                                      the largest |X_pq - X_qp| of these pairs either way.
   !!
   !! In trc_rimp2_grad's form, which is then RI-MP2's own: dm1mo = the oo and vv blocks of gamma plus the decoupled
   !! blocks of z, and imat(t,p) = -Y(t,p). Its Z-vector right-hand side 2 G[dm1mo](a,i) + imat(i,a) - imat(a,i) is
   !! X(a,i) - X(i,a) without gamma(a,i), and its unknown is the whole relaxed virtual-occupied block. CCSD does have
   !! an unrelaxed one (l1 and the t1 terms), but only gamma(a,i) + z(a,i) appears anywhere: the reference's f(a,i)
   !! is zero, so gamma(a,i) is a shift of the multiplier and the solve absorbs it. The energy-weighted density is
   !! then W_HF + sym(C X_relaxed C^T), as relaxed_densities forms it.
   !!
   !! THE (T) TERMS (`opts%triples`, off by default: nothing below changes then, bit for bit). One reverse pass over the
   !! occupied-driven (T) (trc_rccsd_triples_reverse, the device routine) before the Lambda equations returns E(T), the
   !! Lambda sources, the (T) increment of g3 and the full oo and vv blocks of the (T) one-particle density:
   !!
   !!   the Lambda equations   solved with the sources added to every update (trc_rccsd_lambda_solve's `source`)
   !!   the densities          gamma_oo, gamma_vv and g3 of the CCSD plus those of (T), before anything uses them, so
   !!                          the fitted terms, the Lagrangian and the Z-vector see the CCSD(T) densities and nothing
   !!                          else changes. The oo and vv blocks are the full ones, off-diagonals included, so no
   !!                          active occupied or virtual rotation is solved for (T): `canonical_rotations` stays off
   !!                          and `res%asym_active` is a check of it, as it is for CCSD.
   !!   no gamma_ov            f(a,i) = 0 for the reference, so a (T) gamma(a,i) only shifts the Z-vector's unknown
   !!
   !! The reverse pass's E(T) is compared with the CCSD state's own (T) when it was run (`res%e_t_difference`).
   !!
   !! THE ENERGY CHECK. sum_p gamma(pp) e_p + 1/2 sum_p Y(p,p) is the CCSD correlation energy at converged t and l
   !! (with `opts%triples`, the CCSD(T) one).
   !! It uses the caller's orbitals, the metric factor rebuilt for the fitted terms and the densities together, so a
   !! mismatch (other orbitals than the CCSD's, a different auxiliary basis, another metric convention) is refused
   !! rather than turned into a gradient.
   !!
   !! SCOPE AND REFUSALS (message in `res%message`, `res%ok` false, no gradient): an open shell, an ECP, PCM, a
   !! Kohn-Sham or density-fitted reference (the caller says which, `opts`: the orbitals do not), a CCSD that was
   !! refused, did not converge, was released or ran over several ranks, a Lambda solve that did not converge,
   !! orbitals or an auxiliary basis that are not the CCSD's, a frozen orbital degenerate with a correlated one, a
   !! basis above the derivative kernels, a ghost shell, and device memory that does not fit. The Lambda, density and
   !! three-index stages check before they allocate; then the four-centre engine's build is checked here (engine_bytes)
   !! and the Z-vector and derivative stages in trc_rimp2_grad. The orbitals' Cartesian copy (nao^2 doubles) is not
   !! checked. One rank: no MPI call is made. A CCSD over several ranks is refused on every one of them.
   !!
   !! The CCSD state is read only; its integrals and amplitudes stay resident through the whole gradient.
   use pic_types, only: dp, int64
   use pic_timer, only: timer_type
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_integrals, only: trc_1e_gradient
   use trc_eri, only: trc_eri_t
   use trc_decontract, only: trc_decontract_options_t, decontract_options_for_exchange
   use trc_linalg, only: trc_linalg_t
   use trc_step_table, only: step_table_t
   use trc_device_memory, only: device_memory_set_cap, device_memory_cap, device_memory_fits
   use trc_error, only: error_t
   use trc_df_kernels, only: DF_LMAX, DF_LMAX_AUX
   use trc_df_grad_kernels, only: DFG_LMAX, DFG_LMAX_AUX
   use trc_scf_grad, only: scf_grad_nuclear_repulsion
   use trc_rccsd_driver, only: trc_rccsd_state_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_triples_response, only: trc_rccsd_triples_response_t
   use trc_rccsd_triples_reverse, only: trc_rccsd_triples_reverse_options_t, rccsd_triples_reverse_run
   use trc_rccsd_lambda, only: trc_rccsd_lambda_solve_options_t, trc_rccsd_lambda_state_t, trc_rccsd_lambda_solve
   use trc_rccsd_density, only: trc_rccsd_density_t, trc_rccsd_density_options_t, trc_rccsd_density_solve
   use trc_rccsd_grad_fitted, only: trc_rccsd_grad_fitted_t, rccsd_grad_fitted_terms
   use trc_rimp2_grad, only: trc_rimp2_grad_t, trc_rimp2_grad_options_t, rimp2_grad_work_t, rimp2_grad_refusal, &
                             rimp2_grad_cartesian_orbitals, rimp2_grad_z_vector, rimp2_grad_relaxed_densities, &
                             rimp2_grad_separable_two_electron
   implicit none
   private

   public :: trc_rccsd_grad_t, trc_rccsd_grad_options_t, trc_rccsd_grad_result_t, trc_rccsd_gradient
   public :: rccsd_grad_reference_refusal

   real(dp), parameter :: DEG_GAP = 1.0e-7_dp
   !! orbital energies closer than this are degenerate: no rotation of the pair is solved
   real(dp), parameter :: ENERGY_TOL = 1.0e-5_dp
   !! the energy of the densities against the CCSD's, relative to max(1, |E|). At the CCSD and Lambda default
   !! thresholds they differ by the residuals' contraction with the multipliers (below 1e-6); other orbitals or
   !! another metric factor change the first digits
   real(dp), parameter :: TRIPLES_TOL = 1.0e-9_dp
   !! the reverse pass's E(T) against the CCSD state's own, Eh: the two sum the same terms in another order
   real(dp), parameter :: ORBITAL_MATCH = 1.0e-10_dp  !! eps against the CCSD's own copy

   integer, parameter :: MESSAGE_LEN = 400
   integer, parameter :: ST_LAMBDA = 1, ST_DENSITY = 2, ST_FIT2 = 3, ST_FIT3 = 4, ST_ZVEC = 5, ST_RELAXED = 6, &
                         ST_GRAD4C = 7, ST_GRAD1E = 8, ST_TRIPLES = 9, NSTEP = 9
   character(len=24), parameter :: STEP_NAME(NSTEP) = [character(len=24) :: &
                                   "Lambda equations", "unrelaxed densities", "metric, 2c derivative", &
                                   "Lagrangian, 3c deriv.", "Z-vector (CPHF)", "relaxed densities", &
                                   "2e gradient (4c)", "1e gradient", "(T) response"]

   type :: trc_rccsd_grad_options_t
      !! Plain values only
      integer :: nbeta = -1
      !! beta electrons; -1 means as many as alpha (the CCSD's occupied count); anything else is refused
      logical :: has_ecp = .false.           !! the reference carries an ECP: refused
      logical :: has_pcm = .false.           !! the reference is solvated: refused
      logical :: kohn_sham = .false.         !! the reference is a Kohn-Sham one: refused
      logical :: fitted_reference = .false.  !! the reference SCF fitted J and K: refused
      type(trc_rccsd_lambda_solve_options_t) :: lambda = trc_rccsd_lambda_solve_options_t()  !! the Lambda solve's
      type(trc_rccsd_density_options_t) :: density = trc_rccsd_density_options_t()           !! the density build's
      integer :: aux_block = 0
      !! Cartesian auxiliary functions per (mu nu|Q) block of the three-index terms; 0 sizes it from the memory
      real(dp) :: eri_threshold = 1.0e-12_dp  !! the four-centre engine's Schwarz threshold (Z-vector, derivative)
      type(trc_decontract_options_t) :: decontract = trc_decontract_options_t()
      !! the reference SCF's split policy, as trc_rimp2_grad_options_t's
      real(dp) :: cphf_residual = 1.0e-9_dp  !! the Z-vector's residual norm
      integer :: cphf_max_iteration = 200
      logical :: triples = .false.
      !! differentiate E(T) too (module header, THE (T) TERMS); the CCSD gradient when false
      type(trc_rccsd_triples_reverse_options_t) :: triples_reverse = trc_rccsd_triples_reverse_options_t()
      !! the reverse pass's own options (tile, cache and direct-pair test hooks)
      logical :: canonical_rotations = .false.
      !! also solve the active occupied and virtual rotations (module header); zero to convergence noise for CCSD
      integer(int64) :: device_free_cap = 0_int64
      !! TEST HOOK, as trc_rccsd_options_t's: above 0, the free device memory every size check of the stages sees
      !! (`lambda` and `density` keep their own when set)
      integer(int64) :: relax_free_cap = 0_int64
      !! TEST HOOK: above 0, what the four-centre stages' checks see instead of `device_free_cap`
      logical :: verbose = .false.  !! the step tables
   end type trc_rccsd_grad_options_t

   type :: trc_rccsd_grad_result_t
      logical :: ok = .false.
      character(len=MESSAGE_LEN) :: message = ""  !! empty when `ok`; the refusal or the failure otherwise
      logical :: unconverged = .false.
      !! the failure was an iteration that did not converge (the CCSD's amplitudes, the Lambda equations or the
      !! Z-vector), not a refusal
      real(dp) :: e_from_densities = 0.0_dp  !! the correlation energy the densities and the Lagrangian give
      real(dp) :: e_triples = 0.0_dp         !! E(T) of the reverse pass; 0 unless `opts%triples`
      real(dp) :: e_t_difference = 0.0_dp
      !! |E(T) of the reverse pass - the CCSD state's|, 0 when the state holds none
      real(dp) :: asym_active = 0.0_dp       !! max |X_pq - X_qp| over the active occupied and virtual pairs
      integer :: lambda_iterations = 0
      integer :: cphf_iterations = 0
      integer :: aux_block_used = 0          !! the largest auxiliary block of the three-index pass
   end type trc_rccsd_grad_result_t

   type :: trc_rccsd_grad_t
      !! One RI-CCSD gradient: what to compute (`opts`), how it went (`res`) and, when `res%ok`, the gradient
      type(trc_rccsd_grad_options_t) :: opts
      type(trc_rccsd_grad_result_t) :: res
      type(step_table_t) :: steps  !! seconds per stage of the last call
      real(dp), allocatable :: grad(:, :)
      !! (3, natm), Eh/Bohr: d(E_RHF + E_RI-CCSD)/dR
   end type trc_rccsd_grad_t

   type :: correlation_t
      !! The correlation densities and the fitted terms, between their build and the relaxation
      type(trc_rccsd_density_t) :: den                          !! consumed by the fitted terms (g3)
      real(dp), allocatable :: goo(:, :), gvv(:, :)  !! gamma, active occupied and virtual blocks
      type(trc_rccsd_grad_fitted_t) :: fit
   end type correlation_t

contains

   subroutine trc_rccsd_gradient(b, aux, pl, cmo, eps, cc, job, la)
      !! dE(RHF + RI-CCSD)/dR, Eh/Bohr, into `job%grad`, from the converged `cc` of trc_rccsd_solve. `b`, `aux`,
      !! `pl`, `cmo` and `eps` are the arguments that solve was given (device-resident basis and pair list, the
      !! RHF orbitals in the basis's own space, occupied first). `job%res%ok` false: no gradient, and
      !! `job%res%message` says why. `la` belongs to the caller.
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in), contiguous :: cmo(:, :), eps(:)
      type(trc_rccsd_state_t), intent(in) :: cc
      type(trc_rccsd_grad_t), intent(inout) :: job
      type(trc_linalg_t), intent(inout) :: la

      type(rimp2_grad_work_t) :: w
      type(trc_rimp2_grad_options_t) :: shared
      type(correlation_t) :: corr
      type(timer_type) :: total
      character(len=:), allocatable :: why
      logical :: unconverged

      job%res = trc_rccsd_grad_result_t()
      if (allocated(job%grad)) deallocate (job%grad)
      call job%steps%init("rccsd gradient", STEP_NAME)
      why = refusal(b, aux, cmo, eps, cc, job%opts, unconverged)
      if (len(why) > 0) then
         call fail(job, why, unconverged)
         return
      end if
      shared%nocc = cc%ints%nfrozen + cc%ints%no
      shared%nfrozen = cc%ints%nfrozen
      call la%init(b%nao)
      call la%sync()
      call total%start()

      call correlation_densities(cc, job, la, corr)
      if (len_trim(job%res%message) > 0) return

      ! The orbitals in the Cartesian AO space the kernels run in (w%ccart, device-resident).
      call rimp2_grad_cartesian_orbitals(b, shared, cmo, eps, w)
      call fitted_terms(b, aux, pl, cc, job, la, w, corr)
      if (len_trim(job%res%message) == 0) call energy_check(cc, w, corr, job)
      if (len_trim(job%res%message) > 0) then
         !$acc exit data delete(w%ccart)
         return
      end if
      call relax_and_assemble(b, pl, job, la, w, corr)
      if (len_trim(job%res%message) > 0) return
      job%res%ok = .true.
      if (job%opts%verbose) then
         call la%sync()
         call job%steps%report(total%get_elapsed_time(), 0, 1)
      end if
   end subroutine trc_rccsd_gradient

   subroutine fail(job, why, unconverged)
      !! Leaves `job` without a gradient, with `why` in its message; `unconverged` marks an iteration that did not
      !! converge
      type(trc_rccsd_grad_t), intent(inout) :: job
      character(len=*), intent(in) :: why
      logical, intent(in), optional :: unconverged

      job%res%ok = .false.
      if (present(unconverged)) job%res%unconverged = unconverged
      job%res%message = "trc_rccsd_gradient: "//why
      if (allocated(job%grad)) deallocate (job%grad)
      call global_logger%warning(trim(job%res%message))
   end subroutine fail

   function refusal(b, aux, cmo, eps, cc, opts, unconverged) result(why)
      !! Why this gradient cannot run, or "": everything known before any work, nothing allocated
      type(trc_basis_t), intent(in) :: b, aux
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_state_t), intent(in) :: cc
      type(trc_rccsd_grad_options_t), intent(in) :: opts
      logical, intent(out) :: unconverged  !! the refusal is the CCSD's amplitudes not having converged
      character(len=:), allocatable :: why

      unconverged = .false.
      why = reference_refusal(opts)
      if (len(why) == 0) why = ccsd_refusal(cc, opts, unconverged)
      if (len(why) == 0) why = input_refusal(b, aux, cmo, eps, cc)
   end function refusal

   function reference_refusal(opts) result(why)
      !! The reference kinds without a gradient here, as the caller declares them
      type(trc_rccsd_grad_options_t), intent(in) :: opts
      character(len=:), allocatable :: why

      why = rccsd_grad_reference_refusal(opts%has_ecp, opts%has_pcm, opts%kohn_sham, opts%fitted_reference)
   end function reference_refusal

   pure function rccsd_grad_reference_refusal(has_ecp, has_pcm, kohn_sham, fitted_reference) result(why)
      !! Why the RI-CCSD gradient takes no reference of these kinds, or "". The one place the wording lives:
      !! trc_capi.F90 asks it from the context's settings before any SCF runs, so the check and the gradient give
      !! the same message.
      logical, intent(in) :: has_ecp, has_pcm, kohn_sham, fitted_reference
      character(len=:), allocatable :: why

      why = ""
      if (has_ecp) then
         why = "an ECP is not supported by the RI-CCSD gradient"
      else if (has_pcm) then
         why = "a PCM reference is not supported by the RI-CCSD gradient (no PCM response in the Z-vector)"
      else if (kohn_sham) then
         why = "a DFT (Kohn-Sham) reference is not supported by the RI-CCSD gradient"
      else if (fitted_reference) then
         why = "a density-fitted SCF reference is not supported by the RI-CCSD gradient yet; use the exact-ERI RHF"
      end if
   end function rccsd_grad_reference_refusal

   function ccsd_refusal(cc, opts, unconverged) result(why)
      !! Why `cc` cannot be differentiated: the gradient's identities hold at converged amplitudes only
      type(trc_rccsd_state_t), intent(in) :: cc
      type(trc_rccsd_grad_options_t), intent(in) :: opts
      logical, intent(out) :: unconverged
      character(len=:), allocatable :: why

      type(error_t) :: vv_status

      why = ""
      unconverged = .false.
      if (cc%result%refused) then
         why = "the CCSD was refused: "//trim(cc%result%message)
      else if (allocated(cc%rank_seconds)) then
         why = "the CCSD ran over several ranks: the gradient is one rank only"
      else if (.not. cc%result%converged) then
         why = "the CCSD amplitudes did not converge: no gradient from unconverged amplitudes"
         unconverged = .true.
      else if (.not. allocated(cc%ints%b_ov) .or. .not. allocated(cc%amps%t2)) then
         why = "the CCSD state holds no integrals or amplitudes (released?)"
      else if (.not. allocated(cc%ints%b_vv)) then
         why = "(vv|P) is in a node's shared window, not a private array: the gradient reads it whole on the device"
      else if (.not. cc%ints%vv_check("trc_rccsd_grad", vv_status)) then
         why = trim(vv_status%get_message())
      else if (opts%nbeta >= 0 .and. opts%nbeta /= cc%ints%nfrozen + cc%ints%no) then
         why = "an open shell is not supported by the RI-CCSD gradient (nalpha /= nbeta)"
      end if
   end function ccsd_refusal

   function input_refusal(b, aux, cmo, eps, cc) result(why)
      !! Why these bases and orbitals cannot be `cc`'s for a gradient. Only the sizes and the active orbital
      !! energies are compared with `cc`: that the frozen columns of `cmo` are the CCSD's own coefficients is the
      !! caller's responsibility (other coefficients with the same energies give a wrong frozen-active term).
      type(trc_basis_t), intent(in) :: b, aux
      real(dp), intent(in) :: cmo(:, :), eps(:)
      type(trc_rccsd_state_t), intent(in) :: cc
      character(len=:), allocatable :: why

      type(trc_rimp2_grad_options_t) :: shared
      integer :: nmo, nocc, nfz, i, p

      nmo = merge(b%nao_sph, b%nao, b%spherical)
      nfz = cc%ints%nfrozen
      nocc = nfz + cc%ints%no
      why = ""
      if (size(cmo, 1) /= nmo .or. size(cmo, 2) /= nmo .or. size(eps) /= nmo .or. nmo /= nocc + cc%ints%nv) then
         why = "the orbitals are not the CCSD's: expected "//to_string(nocc + cc%ints%nv)//" in the basis's own space"
      else if (merge(aux%nao_sph, aux%nao, aux%spherical) /= cc%ints%naux) then
         why = "the auxiliary basis is not the CCSD's: it has another number of functions"
      end if
      if (len(why) > 0) return
      shared%nocc = nocc
      shared%nfrozen = nfz
      why = rimp2_grad_refusal(b, aux, shared)
      if (len(why) > 0) return
      if (maxval(b%sh_l) > min(DF_LMAX, DFG_LMAX) .or. maxval(aux%sh_l) > min(DF_LMAX_AUX, DFG_LMAX_AUX)) then
         why = "a basis is above the density-fitting (derivative) kernels' ceiling (gen_df.py, gen_df_grad.py)"
      else if (maxval(abs(eps(nfz + 1:nocc) - cc%ints%eps_o)) > ORBITAL_MATCH .or. &
               maxval(abs(eps(nocc + 1:nmo) - cc%ints%eps_v)) > ORBITAL_MATCH) then
         why = "the orbital energies are not the CCSD's"
      end if
      if (len(why) > 0) return
      do i = nfz + 1, nocc
         do p = 1, nfz
            if (abs(eps(i) - eps(p)) < DEG_GAP) then
               why = "a frozen orbital is degenerate with a correlated one: change the frozen core"
               return
            end if
         end do
      end do
   end function input_refusal

   subroutine correlation_densities(cc, job, la, corr)
      !! (T) response when asked, Lambda, then the unrelaxed densities, into `corr`: gamma also on the host, the
      !! (T) terms added to gamma and g3. The multipliers are released before the fitted terms need the memory. A
      !! failure is in `job%res%message`.
      type(trc_rccsd_state_t), intent(in) :: cc
      type(trc_rccsd_grad_t), intent(inout) :: job
      type(trc_linalg_t), intent(inout) :: la
      type(correlation_t), intent(inout) :: corr

      type(trc_rccsd_lambda_solve_options_t) :: lopts
      type(trc_rccsd_lambda_state_t) :: lam
      type(trc_rccsd_density_options_t) :: dopts
      type(trc_rccsd_amps_t) :: source
      type(trc_rccsd_triples_response_t) :: tr
      !! the (T) response, host arrays; empty without `opts%triples`. Local, with what is not read again freed early:
      !! two of its arrays are o^2 v^2, and the stages after this routine are where the gradient peaks
      type(timer_type) :: tc

      lopts = job%opts%lambda
      dopts = job%opts%density
      ! a stage's own cap, when set, wins over the gradient's
      if (lopts%device_free_cap <= 0) lopts%device_free_cap = job%opts%device_free_cap
      if (dopts%device_free_cap <= 0) dopts%device_free_cap = job%opts%device_free_cap
      lopts%verbose = lopts%verbose .or. job%opts%verbose
      dopts%verbose = dopts%verbose .or. job%opts%verbose
      if (job%opts%triples) then
         call job%steps%step_on(la, ST_TRIPLES, tc)
         call triples_response(cc, job, tr)
         call job%steps%step_off(la, ST_TRIPLES, tc)
         if (len_trim(job%res%message) > 0) return
         ! the adjoints themselves: the gradient reads their sources, g3 and gamma only
         deallocate (tr%t1bar, tr%t2bar, tr%b_oo_bar, tr%b_ov_bar, tr%b_vv_bar)
         call lambda_source(tr, source)
         if (source%status%has_error()) then
            call fail(job, "the (T) Lambda source was refused: "//source%status%get_message())
            call source%release()
            return
         end if
         deallocate (tr%l1_source, tr%l2_source)
      end if
      call job%steps%step_on(la, ST_LAMBDA, tc)
      if (job%opts%triples) then
         call trc_rccsd_lambda_solve(cc, lopts, la, lam, source)
      else
         call trc_rccsd_lambda_solve(cc, lopts, la, lam)
      end if
      call job%steps%step_off(la, ST_LAMBDA, tc)
      call source%release()
      job%res%lambda_iterations = lam%result%iterations
      if (lam%result%refused) then
         call fail(job, "the Lambda equations were refused: "//trim(lam%result%message))
      else if (.not. lam%result%converged) then
         call fail(job, "the Lambda equations did not converge: no gradient from unconverged multipliers ("// &
                   trim(lam%result%message)//")", unconverged=.true.)
      end if
      if (len_trim(job%res%message) == 0) then
         call job%steps%step_on(la, ST_DENSITY, tc)
         call trc_rccsd_density_solve(cc, lam, dopts, la, corr%den)
         call job%steps%step_off(la, ST_DENSITY, tc)
         if (.not. corr%den%built) call fail(job, "the densities were refused: "//corr%den%status%get_message())
      end if
      call lam%release()
      if (len_trim(job%res%message) > 0) then
         call corr%den%release()
         return
      end if
      if (job%opts%triples) call add_triples_g3(corr, tr)
      !$acc update self(corr%den%gamma_oo, corr%den%gamma_vv)
      associate (den => corr%den)
         allocate (corr%goo(den%no, den%no), corr%gvv(den%nv, den%nv))
         corr%goo = den%gamma_oo
         corr%gvv = den%gamma_vv
      end associate
      if (job%opts%triples) then
         corr%goo = corr%goo + tr%gamma_oo
         corr%gvv = corr%gvv + tr%gamma_vv
      end if
   end subroutine correlation_densities

   subroutine triples_response(cc, job, tr)
      !! The reverse pass over (T) from the CCSD's device integrals and amplitudes into `tr` (host), and its
      !! E(T) against the CCSD state's. A failure is in `job%res%message`.
      type(trc_rccsd_state_t), intent(in) :: cc
      type(trc_rccsd_grad_t), intent(inout) :: job
      type(trc_rccsd_triples_response_t), intent(inout) :: tr

      type(trc_rccsd_triples_reverse_options_t) :: ropts
      type(error_t) :: status
      integer(int64) :: caller_cap

      ropts = job%opts%triples_reverse
      ropts%verbose = ropts%verbose .or. job%opts%verbose
      caller_cap = device_memory_cap()
      if (job%opts%device_free_cap > 0) call device_memory_set_cap(job%opts%device_free_cap)
      call rccsd_triples_reverse_run(cc%ints, cc%amps, tr, status, ropts)
      call device_memory_set_cap(caller_cap)
      if (status%has_error()) then
         call fail(job, "the (T) response was refused: "//status%get_message())
         return
      end if
      job%res%e_triples = tr%e_t
      if (cc%result%has_triples) then
         job%res%e_t_difference = abs(tr%e_t - cc%result%e_t)
         ! written so that a NaN fails
         if (.not. job%res%e_t_difference <= TRIPLES_TOL) then
            call fail(job, "the (T) response gives E(T) = "//to_string(tr%e_t, "f20.12")//" Eh against the CCSD "// &
                      "state's "//to_string(cc%result%e_t, "f20.12")//": the amplitudes or integrals it holds are not "// &
                      "those (T) was run on")
         end if
      end if
   end subroutine triples_response

   subroutine lambda_source(tr, source)
      !! The Lambda sources of `tr` on host and device, in the amplitude type (t1 holds l1's, t2 l2's)
      type(trc_rccsd_triples_response_t), intent(in) :: tr
      type(trc_rccsd_amps_t), intent(inout) :: source

      call source%init(tr%no, tr%nv)
      if (source%status%has_error()) return
      source%t1 = tr%l1_source
      source%t2 = tr%l2_source
      call source%push()
   end subroutine lambda_source

   subroutine add_triples_g3(corr, tr)
      !! g3 += the (T) increment, host and device (the fitted terms read the device copies)
      type(correlation_t), intent(inout) :: corr
      type(trc_rccsd_triples_response_t), intent(in) :: tr

      !$acc update self(corr%den%g3_oo, corr%den%g3_ov, corr%den%g3_vv)
      corr%den%g3_oo = corr%den%g3_oo + tr%g3_oo
      corr%den%g3_ov = corr%den%g3_ov + tr%g3_ov
      corr%den%g3_vv = corr%den%g3_vv + tr%g3_vv
      !$acc update device(corr%den%g3_oo, corr%den%g3_ov, corr%den%g3_vv)
   end subroutine add_triples_g3

   subroutine fitted_terms(b, aux, pl, cc, job, la, w, corr)
      !! The Lagrangian and the fitted derivative terms (trc_rccsd_grad_fitted), which consume the densities
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_rccsd_state_t), intent(in) :: cc
      type(trc_rccsd_grad_t), intent(inout) :: job
      type(trc_linalg_t), intent(inout) :: la
      type(rimp2_grad_work_t), intent(in) :: w
      type(correlation_t), intent(inout) :: corr
      integer(int64) :: caller_cap

      corr%fit%aux_block = job%opts%aux_block
      ! a cap the caller set stays unless the option gives one, and is put back after
      caller_cap = device_memory_cap()
      if (job%opts%device_free_cap > 0) call device_memory_set_cap(job%opts%device_free_cap)
      call rccsd_grad_fitted_terms(b, aux, pl, la, cc%ints, w%ccart, corr%den, corr%fit)
      call device_memory_set_cap(caller_cap)
      call job%steps%add_time(ST_FIT2, corr%fit%seconds(1))
      call job%steps%add_time(ST_FIT3, corr%fit%seconds(2))
      job%res%aux_block_used = corr%fit%block_used
      if (len_trim(corr%fit%message) > 0) call fail(job, trim(corr%fit%message))
   end subroutine fitted_terms

   subroutine energy_check(cc, w, corr, job)
      !! The module header's THE ENERGY CHECK
      type(trc_rccsd_state_t), intent(in) :: cc
      type(rimp2_grad_work_t), intent(in) :: w
      type(correlation_t), intent(in) :: corr
      type(trc_rccsd_grad_t), intent(inout) :: job

      integer :: i, a, no, nv, nfz
      real(dp) :: e, e_ref

      no = cc%ints%no
      nv = cc%ints%nv
      nfz = w%nfz
      e = 0.0_dp
      do i = 1, no
         e = e + corr%goo(i, i)*w%eps(nfz + i) + 0.5_dp*corr%fit%lagrangian(nfz + i, i)
      end do
      do a = 1, nv
         e = e + corr%gvv(a, a)*w%eps(w%nocc + a) + 0.5_dp*corr%fit%lagrangian(w%nocc + a, no + a)
      end do
      job%res%e_from_densities = e
      e_ref = cc%result%e_ccsd
      if (job%opts%triples) e_ref = e_ref + job%res%e_triples
      ! written so that a NaN fails
      if (.not. abs(e - e_ref) <= ENERGY_TOL*max(1.0_dp, abs(e_ref))) then
         call fail(job, "the densities give "//to_string(e, "f20.10")//" Eh for the correlation energy "// &
                   to_string(e_ref, "f20.10")//": the orbitals or the auxiliary basis are not the "// &
                   "CCSD's, or t and Lambda are not converged tightly enough")
      end if
   end subroutine energy_check

   subroutine unrelaxed_density(job, w, corr)
      !! w%dm1mo and w%imat in trc_rimp2_grad's layout (module header, ORBITAL RELAXATION), host
      type(trc_rccsd_grad_t), intent(inout) :: job
      type(rimp2_grad_work_t), intent(inout) :: w
      type(correlation_t), intent(in) :: corr

      integer :: nmo, nocc, nfz, i, p

      nmo = w%nmo
      nocc = w%nocc
      nfz = w%nfz
      allocate (w%dm1mo(nmo, nmo), w%imat(nmo, nmo))
      w%dm1mo = 0.0_dp
      w%dm1mo(nfz + 1:nocc, nfz + 1:nocc) = corr%goo
      w%dm1mo(nocc + 1:nmo, nocc + 1:nmo) = corr%gvv
      w%imat = 0.0_dp
      w%imat(:, nfz + 1:nmo) = -corr%fit%lagrangian
      ! frozen - active occupied: imat(i, p) = 0 (no Lagrangian in a frozen column)
      do i = nfz + 1, nocc
         do p = 1, nfz
            w%dm1mo(p, i) = w%imat(p, i)/(w%eps(p) - w%eps(i))
            w%dm1mo(i, p) = w%dm1mo(p, i)
         end do
      end do
      job%res%asym_active = 0.0_dp
      call canonical_block(job, w, corr, nfz + 1, nocc)
      call canonical_block(job, w, corr, nocc + 1, nmo)
   end subroutine unrelaxed_density

   subroutine canonical_block(job, w, corr, lo, hi)
      !! The pairs of one active block, orbitals lo..hi: the largest |X_pq - X_qp| into `job%res%asym_active`, and
      !! with `opts%canonical_rotations` their rotation added to w%dm1mo (G drops out of X_pq - X_qp here)
      type(trc_rccsd_grad_t), intent(inout) :: job
      type(rimp2_grad_work_t), intent(inout) :: w
      type(correlation_t), intent(in) :: corr
      integer, intent(in) :: lo, hi

      integer :: p, q, nfz
      real(dp) :: gap, asym, z

      nfz = w%nfz
      do q = lo, hi
         do p = q + 1, hi
            gap = w%eps(p) - w%eps(q)
            asym = gap*w%dm1mo(p, q) + corr%fit%lagrangian(p, q - nfz) - corr%fit%lagrangian(q, p - nfz)
            job%res%asym_active = max(job%res%asym_active, abs(asym))
            if (job%opts%canonical_rotations .and. abs(gap) > DEG_GAP) then
               z = w%dm1mo(p, q) - asym/gap
               w%dm1mo(p, q) = z
               w%dm1mo(q, p) = z
            end if
         end do
      end do
   end subroutine canonical_block

   subroutine relax_and_assemble(b, pl, job, la, w, corr)
      !! The Z-vector, the relaxed and energy-weighted densities and the assembly of trc_rimp2_grad's header with
      !! the CCSD's densities. Leaves nothing of `w` mapped.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_rccsd_grad_t), intent(inout) :: job
      type(trc_linalg_t), intent(inout) :: la
      type(rimp2_grad_work_t), intent(inout) :: w
      type(correlation_t), intent(in) :: corr

      type(trc_eri_t) :: eri
      type(trc_rimp2_grad_t) :: zjob
      type(timer_type) :: tc
      type(error_t) :: status
      integer(int64) :: caller_cap

      call unrelaxed_density(job, w, corr)
      caller_cap = device_memory_cap()
      if (job%opts%relax_free_cap > 0) then
         call device_memory_set_cap(job%opts%relax_free_cap)
      else if (job%opts%device_free_cap > 0) then
         call device_memory_set_cap(job%opts%device_free_cap)
      end if
      if (.not. device_memory_fits(status, "the four-centre engine of the Z-vector", engine_bytes(b), &
                                   "use a smaller basis or a device with more memory")) then
         call device_memory_set_cap(caller_cap)
         !$acc exit data delete(w%ccart)
         call fail(job, status%get_message())
         return
      end if
      call job%steps%step_on(la, ST_ZVEC, tc)
      call eri%build(b, job%opts%eri_threshold, &
                     decontract=decontract_options_for_exchange(job%opts%decontract, w%exx, 0.0_dp))
      zjob%opts%cphf_residual = job%opts%cphf_residual
      zjob%opts%cphf_max_iteration = job%opts%cphf_max_iteration
      zjob%opts%verbose = job%opts%verbose
      call rimp2_grad_z_vector(b, la, zjob, w, eri=eri)
      call device_memory_set_cap(caller_cap)
      call job%steps%step_off(la, ST_ZVEC, tc)
      job%res%cphf_iterations = zjob%res%cphf_iterations
      if (len_trim(zjob%res%message) > 0) then
         ! z_vector has released what it mapped, w%ccart included
         call eri%release()
         call fail(job, trim(zjob%res%message), zjob%res%unconverged)
         return
      end if
      call job%steps%step_on(la, ST_RELAXED, tc)
      call rimp2_grad_relaxed_densities(b, la, w, eri=eri)
      call job%steps%step_off(la, ST_RELAXED, tc)

      allocate (job%grad(3, b%natm))
      call job%steps%step_on(la, ST_GRAD4C, tc)
      call rimp2_grad_separable_two_electron(b, eri, w, job%grad)
      call job%steps%step_off(la, ST_GRAD4C, tc)
      call job%steps%step_on(la, ST_GRAD1E, tc)
      !$acc enter data copyin(job%grad)
      call trc_1e_gradient(b, pl, w%wao, w%dhf, job%grad)
      !$acc update self(job%grad)
      !$acc exit data delete(job%grad, w%ccart, w%pao, w%wao, w%dhf)
      call job%steps%step_off(la, ST_GRAD1E, tc)
      call scf_grad_nuclear_repulsion(b, job%grad)
      job%grad = job%grad + corr%fit%grad
      call eri%release()
   end subroutine relax_and_assemble

   pure function engine_bytes(b) result(bytes)
      !! A bound on the device memory of the four-centre engine's primitive pairs over `b`, from its primitive
      !! count P before any screening: 11 doubles for each of the P^2 ordered pairs and 12 for each of the
      !! bins' P^2/2
      type(trc_basis_t), intent(in) :: b
      integer(int64) :: bytes
      integer(int64) :: nprim

      nprim = sum(int(b%sh_np(1:b%nshell), int64))
      bytes = 8_int64*17_int64*nprim*nprim
   end function engine_bytes

end module trc_rccsd_grad
