#include "inc/trc_dc_index.inc"

module trc_efp_quantum
   !! The interaction energy of rigid fragments with the close pairs from Hartree-Fock theory in place of EFP2's expansions:
   !!
   !!     E = sum_close [ E_HF(AB) - E_HF(A) - E_HF(B) ] + sum_far E_multipole(AB)
   !!       + sum_all [ E_multipole(M_A', M_B') - E_multipole(M_A, M_B) ] + E_dispersion
   !!       + [ E_pol(all) - sum_close E_pol(AB) ]
   !!
   !! The fragments, their placement, orbitals, multipoles and response tensors are those of the EFP2 energy
   !! (`trc_efp_energy`), from the same potential files. The form is that of the effective fragment molecular orbital
   !! method (Steinmann, Fedorov and Jensen, J. Phys. Chem. A 114, 8705 (2010)) with a dispersion from the fragments' tensors.
   !!
   !! **Why.** EFP2 replaces the short range by expansions in the overlap and by multipoles whose errors cancel in part. The
   !! Hartree-Fock energy of a close pair, started from the frozen fragment orbitals, has none of them, and a few Fock
   !! builds a pair give it (`trc_efp_quantum_pair`).
   !!
   !! **Correlation** changes the fragments' own charge distributions, and with them the electrostatics of a pair: by 1
   !! kcal/mol for the formic acid dimer, since Hartree-Fock makes a carbonyl too polar. The second line has that change
   !! for all pairs, M being the potentials' multipoles and M' those of the fragments' PBE0 densities. The exchange
   !! repulsion changes as well, which this leaves out: `correlate_exchange` takes the change of the pair's whole
   !! first-order energy instead (`trc_efp_quantum_pair`). That is off, since it does not fit CCSD(T) better: with a1 and a2
   !! refitted to 112 dimers the error left out in cross-validation is 0.23 kcal/mol, 0.20 with the multipoles.
   !!
   !! **Far pairs** interact by their multipoles, dispersion and the induced moments; a pair is close when the shortest
   !! distance between its atoms is below `close_ratio` times the sum of their van der Waals radii.
   !!
   !! **Dispersion.** E6 with the full (not the averaged) tensors of every orbital pair and an isotropic E8, both damped in
   !! the rational form of Becke and Johnson, R^-n -> 1/(R^n + R0^n) with R0 = a1 sqrt(C8/C6) + a2. E7 is left out: with
   !! this damping it did not improve the fit.
   !!
   !! **Many-body induction** is that of dipoles and quadrupoles, damped (`trc_efp_response`); a dimer has none.
   !!
   !! **Three empirical numbers**, the same for every molecule. The damping of the induction was fitted to many-body
   !! Hartree-Fock energies of 22 clusters; a1 and a2 were fitted to CCSD(T)-level interaction
   !! energies of 131 small dimers (hydrogen-bonded, polar, dispersive and aromatic contacts of protein fragments, formic
   !! acid with formamide and formamidine; none of the S22 or S66 sets) with a mean absolute error of 0.15 kcal/mol, in
   !! def2-TZVPD, without a counterpoise correction, and with potentials of --make-efp-shift
   !! exact. With another basis or GAMESS's shift they are not the best ones.
   !!
   !! **Accuracy**, mean absolute error against CCSD(T) at the basis set limit, kcal/mol: 0.26 for the 20 S22 dimers without
   !! linear molecules (EFP2 with the same multipoles 0.86), 0.22 for 59 of S66. The worst are the stacked adenine-thymine
   !! dimer (-1.5) and the hydrogen-bonded uracil dimer (-0.8 to -1.1), bound too strongly. The
   !! many-body part is off by 0.1 to 0.2 on average for three to six molecules (`trc_efp_response`), 0.6 at worst. It
   !! needs potentials with diffuse functions: a 6-31G* water has little more than half the polarisability.
   !!
   !! Clusters with short hydrogen bonds are bound too strongly: 13 of three to six molecules (water, ammonia, formamide,
   !! formic acid) by 5% on average against CCSD(T), 0.1 to 3 kcal/mol. Most of it is the pairs' dispersion and correlation,
   !! and it grows as the bonds shorten: 0.02 kcal/mol for the three pairs of a water trimer with bonds of 2.0 Angstrom, 0.4
   !! with 1.9. For 31 hydrogen-bonded dimers with bonds of 1.75 and 2.05 Angstrom the energy is too low by 0.5 kcal/mol on
   !! average, 1.4 at worst. Refitting a1 and a2 with these included (0.748, 0.718) takes that to 0.1, but strengthens
   !! every dispersion energy: the error of S22 goes from 0.26 to 0.50 and that of S66 from 0.22 to 0.29, stacked
   !! aromatic dimers most. So the damping is not what is missing at short hydrogen bonds, and a1 and a2 stay.
   use pic_types, only: dp
   use pic_logger, only: logger => global_logger, performance_level
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_casimir, only: casimir_nodes, CASIMIR_N
   use trc_chelpg, only: trc_chelpg_vdw_radius
   use trc_constants, only: PI
   use trc_efp_multipole, only: efp_multipole_electrostatics, efp_multipole_tile
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_quantum_pair, only: efp_quantum_pair_energies, efp_quantum_pair_correlate, efp_quantum_pair_options_t, &
                                    PAIR_FROZEN, PAIR_RELAXED, PAIR_CHANGE, N_PAIR_ENERGY
   use trc_efp_response, only: efp_response_induction
   use trc_efp_system, only: trc_efp_system_t, trc_efp_system_build, FR_TYPE, FR_CENTRE, N_OP, N_DY, OP_CENTRE, DY_ISO, &
                             DY_ISO_QQ, DY_POL
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_step_table, only: step_table_t
   implicit none
   private

   public :: trc_efp_quantum_options_t, trc_efp_quantum_energy_t, trc_efp_quantum_parameters_t
   public :: trc_efp_quantum_compute

   type :: trc_efp_quantum_parameters_t
      !! Fitted as the module header says
      real(dp) :: a1 = 1.064_dp
      real(dp) :: a2 = -0.862_dp
         !! Bohr
      real(dp) :: induction = 1.7_dp
         !! The b of `trc_efp_response`; zero is no damping
   end type trc_efp_quantum_parameters_t

   type :: trc_efp_quantum_options_t
      type(efp_quantum_pair_options_t) :: pair
      type(trc_efp_quantum_parameters_t) :: parameters
      real(dp) :: induction_tolerance = 1.0e-10_dp
         !! Atomic units, on the last change of the induced moments
      integer :: induction_iterations = 200
      real(dp) :: close_ratio = 2.0_dp
      logical :: correlate_exchange = .false.
         !! Take the correlation of close pairs from their whole first-order energy, not from their multipoles alone. The
         !! damping parameters are not made for it.
      logical :: best_fit = .false.
         !! As for `trc_efp_energy_compute`
      logical :: timings = .true.
         !! Print the step table when the logger shows performance lines
   end type trc_efp_quantum_options_t

   type :: trc_efp_quantum_energy_t
      !! Hartree
      real(dp) :: first_order = 0.0_dp
         !! The frozen fragments of the close pairs: electrostatics, its penetration and the exchange
      real(dp) :: relaxation = 0.0_dp
         !! The rest of the close pairs' Hartree-Fock interaction energy
      real(dp) :: far_electrostatics = 0.0_dp
      real(dp) :: many_body = 0.0_dp
         !! The induced moments' energy beyond that of the close pairs
      real(dp) :: correlation = 0.0_dp
         !! The change of the electrostatics by the correlation within the fragments
      real(dp) :: dispersion = 0.0_dp
         !! The sum of the next two
      real(dp) :: dispersion_e6 = 0.0_dp, dispersion_e8 = 0.0_dp
      real(dp) :: total = 0.0_dp
      integer :: close_pairs = 0
      real(dp) :: worst_misfit = 0.0_dp, mean_misfit = 0.0_dp
         !! Of the placement, Bohr rms
   end type trc_efp_quantum_energy_t

   integer, parameter :: ST_PLACE = 1, ST_FAR = 2, ST_DISPERSION = 3, ST_PAIRS = 4, ST_PAIR_FAR = 5, ST_CORRELATION = 6, N_STEP = 6
   character(len=*), parameter :: STEP_NAMES(N_STEP) = [character(len=24) :: "placement", "multipoles, all", "dispersion", &
                                                        "SCF of close pairs", "multipoles, close pairs", &
                                                        "correlated multipoles"]
   integer, parameter :: P_E6 = 1, P_E8 = 2, N_PART = 2

contains

   subroutine trc_efp_quantum_compute(potentials, type_of, coordinates, energy, error, options)
      !! The arguments are those of `trc_efp_energy_compute`
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: coordinates(:, :)
      type(trc_efp_quantum_energy_t), intent(out) :: energy
      type(error_t), intent(inout) :: error
      type(trc_efp_quantum_options_t), intent(in), optional :: options

      type(trc_efp_quantum_options_t) :: opts
      type(trc_efp_potential_t), allocatable :: corrected(:)
      type(trc_efp_system_t) :: system, correlated
      type(trc_linalg_t) :: lp
      type(step_table_t) :: steps
      type(timer_type) :: whole, clock
      integer, allocatable :: pairs(:, :)
      real(dp), allocatable :: pair(:, :)
      integer :: level
      logical :: correlate, exchange

      if (error%has_error()) return
      if (present(options)) opts = options
      call whole%start()
      call steps%init("efp quantum", STEP_NAMES)
      call lp%init(1)
      call steps%step_on(lp, ST_PLACE, clock)
      call trc_efp_system_build(potentials, type_of, coordinates, system, error, opts%best_fit)
      call steps%step_off(lp, ST_PLACE, clock)
      if (.not. error%has_error() .and. .not. (system%has_static .and. system%has_dispersion .and. &
                                              system%has_dipquad .and. system%has_quadquad)) then
         call error%set(ERROR_VALIDATION, "quantum fragment pairs: a potential lacks its static or dynamic polarizabilities "// &
                        "(POLARIZABLE POINTS, DYNAMIC POLARIZABLE POINTS, DIPOLE-QUADRUPOLE DYNAMIC POLARIZABLE POINTS, "// &
                        "LMOQQPOL DYNAMIC POLARIZABLE POINTS)")
      end if
      if (.not. error%has_error() .and. system%n_fragments > 1) then
         energy%worst_misfit = system%worst_misfit
         energy%mean_misfit = system%mean_misfit
         call close_pairs(potentials, system, opts%close_ratio, pairs)
         energy%close_pairs = size(pairs, 2)
         allocate (pair(N_PAIR_ENERGY, size(pairs, 2)), source=0.0_dp)
         correlate = len_trim(opts%pair%functional) > 0
         exchange = correlate .and. opts%correlate_exchange
         call steps%step_on(lp, ST_CORRELATION, clock)
         if (correlate) then
            call efp_quantum_pair_correlate(potentials, opts%pair, corrected, error)
            if (.not. error%has_error()) call trc_efp_system_build(corrected, type_of, coordinates, correlated, error, &
                                                                   opts%best_fit)
         end if
         call steps%step_off(lp, ST_CORRELATION, clock)
         call steps%step_on(lp, ST_PAIRS, clock)
         if (.not. error%has_error()) then
            if (exchange) then
               call efp_quantum_pair_energies(potentials, system, pairs, opts%pair, pair, error, correlated)
            else
               call efp_quantum_pair_energies(potentials, system, pairs, opts%pair, pair, error)
            end if
         end if
         call steps%step_off(lp, ST_PAIRS, clock)
         energy%first_order = sum(pair(PAIR_FROZEN, :))
         energy%relaxation = sum(pair(PAIR_RELAXED, :)) - energy%first_order
         energy%correlation = sum(pair(PAIR_CHANGE, :))
         call steps%step_on(lp, ST_DISPERSION, clock)
         if (.not. error%has_error()) call dispersion(system, opts%parameters, energy)
         call steps%step_off(lp, ST_DISPERSION, clock)
         if (correlate .and. .not. exchange .and. .not. error%has_error()) then
            energy%correlation = electrostatic_change(system, correlated)
         end if
         ! Of two fragments that are a close pair nothing is left for the multipoles.
         if (.not. error%has_error() .and. .not. (system%n_fragments == 2 .and. size(pairs, 2) == 1)) then
            call steps%step_on(lp, ST_FAR, clock)
            call multipoles(system, lp, opts, energy%far_electrostatics, energy%many_body, error)
            if (exchange .and. .not. error%has_error()) energy%correlation = energy%correlation + &
                                                                             electrostatic_change(system, correlated)
            call steps%step_off(lp, ST_FAR, clock)
            call steps%step_on(lp, ST_PAIR_FAR, clock)
            call take_off_pairs(potentials, corrected, system, lp, opts, pairs, energy, error)
            call steps%step_off(lp, ST_PAIR_FAR, clock)
         end if
      end if
      energy%total = energy%first_order + energy%relaxation + energy%far_electrostatics + energy%many_body + &
                     energy%correlation + energy%dispersion
      if (.not. error%has_error() .and. .not. abs(energy%total) < huge(1.0_dp)) then
         call error%set(ERROR_VALIDATION, "quantum fragment pairs: the energy is not a number; two fragments may be in the "// &
                        "same place")
      end if
      call logger%configuration(level=level)
      if (opts%timings .and. level >= performance_level .and. .not. error%has_error()) then
         call logger%performance("  efp quantum: "//to_string(system%n_fragments)//" fragments, "// &
                                 to_string(energy%close_pairs)//" close pairs")
         call steps%report(whole%get_elapsed_time(), 0, 1)
      end if
      call correlated%release()
      call system%release()
      call lp%release()
   end subroutine trc_efp_quantum_compute

   function electrostatic_change(system, correlated) result(change)
      !! The multipoles' energy with the correlated fragments' multipoles less that with the potentials' own, of all pairs
      type(trc_efp_system_t), intent(inout) :: system, correlated
      real(dp) :: change
      logical :: screened
      ! The screening exponents belong to the potentials' own multipoles: neither energy has the penetration.
      correlated%has_screen = .false.
      screened = system%has_screen
      system%has_screen = .false.
      change = efp_multipole_electrostatics(correlated) - efp_multipole_electrostatics(system)
      system%has_screen = screened
   end function electrostatic_change

   subroutine close_pairs(potentials, system, ratio, pairs)
      !! The fragment pairs whose nearest atoms are within `ratio` times the sum of their van der Waals radii
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_system_t), intent(in) :: system
      real(dp), intent(in) :: ratio
      integer, allocatable, intent(out) :: pairs(:, :)
         !! (2, close pairs)
      integer, allocatable :: found(:, :)
      real(dp) :: reach
      integer :: a, b, i, j, n, pass
      logical :: near

      do pass = 1, 2
         n = 0
         do b = 2, system%n_fragments
            do a = 1, b - 1
               near = .false.
               associate (p => potentials(system%fragment(FR_TYPE, a)), q => potentials(system%fragment(FR_TYPE, b)), &
                          first_a => system%fragment(FR_CENTRE, a), first_b => system%fragment(FR_CENTRE, b))
                  atoms: do j = 1, q%n_atoms
                     do i = 1, p%n_atoms
                        reach = ratio*(radius_of(p%element(i)) + radius_of(q%element(j)))
                        near = sum((system%centre(:, first_a + i) - system%centre(:, first_b + j))**2) <= reach*reach
                        if (near) exit atoms
                     end do
                  end do atoms
               end associate
               if (.not. near) cycle
               n = n + 1
               if (pass == 2) found(:, n) = [a, b]
            end do
         end do
         if (pass == 1) allocate (found(2, n))
      end do
      call move_alloc(found, pairs)
   end subroutine close_pairs

   pure function radius_of(element) result(radius)
      !! The van der Waals radius, Bohr. An element without a tabulated one gets that of a heavy atom, so that its pairs are
      !! close rather than far.
      integer, intent(in) :: element
      real(dp) :: radius
      real(dp), parameter :: UNKNOWN = 4.5_dp
      radius = trc_chelpg_vdw_radius(element)
      if (radius <= 0.0_dp) radius = UNKNOWN
   end function radius_of

   subroutine multipoles(system, lp, options, electrostatics, polarization, error)
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(trc_efp_quantum_options_t), intent(in) :: options
      real(dp), intent(out) :: electrostatics, polarization
      type(error_t), intent(inout) :: error
      electrostatics = efp_multipole_electrostatics(system)
      call efp_response_induction(system, lp, options%parameters%induction, options%induction_tolerance, &
                                  options%induction_iterations, polarization, error)
   end subroutine multipoles

   subroutine take_off_pairs(potentials, corrected, system, lp, options, pairs, energy, error)
      !! The Hartree-Fock energies of the close pairs hold these pairs' electrostatics and induction already
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(trc_efp_potential_t), allocatable, intent(in) :: corrected(:)
         !! Those with the correlated multipoles; used with `correlate_exchange`
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(trc_efp_quantum_options_t), intent(in) :: options
      integer, intent(in) :: pairs(:, :)
      type(trc_efp_quantum_energy_t), intent(inout) :: energy
      type(error_t), intent(inout) :: error
      type(trc_efp_system_t) :: two, two_correlated
      real(dp), allocatable :: nuclei(:, :)
      real(dp) :: electrostatics, polarization
      integer :: types(2)
      integer :: k, first_a, first_b, n_a, n_b
      logical :: exchange

      exchange = options%correlate_exchange .and. allocated(corrected)
      do k = 1, size(pairs, 2)
         if (error%has_error()) return
         types = system%fragment(FR_TYPE, pairs(:, k))
         n_a = potentials(types(1))%n_atoms
         n_b = potentials(types(2))%n_atoms
         first_a = system%fragment(FR_CENTRE, pairs(1, k))
         first_b = system%fragment(FR_CENTRE, pairs(2, k))
         allocate (nuclei(3, n_a + n_b))
         nuclei(:, :n_a) = system%centre(:, first_a + 1:first_a + n_a)
         nuclei(:, n_a + 1:) = system%centre(:, first_b + 1:first_b + n_b)
         call trc_efp_system_build(potentials, types, nuclei, two, error)
         if (exchange .and. .not. error%has_error()) then
            call trc_efp_system_build(corrected, types, nuclei, two_correlated, error)
         end if
         deallocate (nuclei)
         if (.not. error%has_error()) then
            call multipoles(two, lp, options, electrostatics, polarization, error)
            energy%far_electrostatics = energy%far_electrostatics - electrostatics
            energy%many_body = energy%many_body - polarization
            if (exchange) energy%correlation = energy%correlation - electrostatic_change(two, two_correlated)
         end if
         call two_correlated%release()
         call two%release()
      end do
   end subroutine take_off_pairs

   ! ----------------------------------------------------------------------------------------------------- dispersion

   subroutine dispersion(system, parameters, energy)
      type(trc_efp_system_t), intent(in) :: system
      type(trc_efp_quantum_parameters_t), intent(in) :: parameters
      type(trc_efp_quantum_energy_t), intent(inout) :: energy
      real(dp), allocatable :: part(:, :)
      integer :: tile, n
      n = system%n_lmo
      if (n < 2) return
      tile = efp_multipole_tile(n, n/2)
      allocate (part(N_PART, n), source=0.0_dp)
      call dispersion_launch(n*((n/2 + tile - 1)/tile), tile, n, system%lmo, system%dynamic, system%lmo_owner, &
                             [parameters%a1, parameters%a2], part)
      energy%dispersion_e6 = sum(part(P_E6, :))
      energy%dispersion_e8 = sum(part(P_E8, :))
      energy%dispersion = energy%dispersion_e6 + energy%dispersion_e8
   end subroutine dispersion

   subroutine dispersion_launch(n_task, tile, n, lmo, dynamic, owner, radius, part)
      !! One item for an orbital and a run of partners
      integer, intent(in) :: n_task, tile, n
      real(dp), intent(in) :: lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n)
      integer, intent(in) :: owner(n)
      real(dp), intent(in) :: radius(2)
         !! a1 and a2
      real(dp), intent(inout) :: part(N_PART, n)
      real(dp) :: node(CASIMIR_N), weight(CASIMIR_N)
      integer :: t
      call casimir_nodes(CASIMIR_N, node, weight)
      !$acc enter data copyin(part, weight, radius)
      do concurrent(t=1:n_task)
         call dispersion_item(TRC_DC_INDEX(t), tile, n, lmo, dynamic, owner, weight, radius, part)
      end do
      !$acc update self(part)
      !$acc exit data delete(part, weight, radius)
   end subroutine dispersion_launch

   pure subroutine dispersion_item(t, tile, n, lmo, dynamic, owner, weight, radius, part)
      !! Orbital a with a run of the n/2 behind it, cyclically: every pair once
      !$acc routine seq
      integer, intent(in) :: t, tile, n
      real(dp), intent(in) :: lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n), weight(CASIMIR_N), radius(2)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: part(N_PART, n)
      real(dp) :: e6, e8, pair6, pair8
      integer :: a, b, k, first, last

      a = mod(t - 1, n) + 1
      first = ((t - 1)/n)*tile + 1
      last = min(first + tile - 1, n/2)
      if (mod(n, 2) == 0 .and. a > n/2) last = min(last, n/2 - 1)
      e6 = 0.0_dp
      e8 = 0.0_dp
      do k = first, last
         b = mod(a + k - 1, n) + 1
         if (owner(a) == owner(b)) cycle
         call damped_pair(lmo(OP_CENTRE, a), lmo(OP_CENTRE, b), dynamic(1, 1, a), dynamic(1, 1, b), weight, radius, &
                          pair6, pair8)
         e6 = e6 + pair6
         e8 = e8 + pair8
      end do
      !$acc atomic update
      part(P_E6, a) = part(P_E6, a) + e6
      !$acc atomic update
      part(P_E8, a) = part(P_E8, a) + e8
   end subroutine dispersion_item

   pure subroutine damped_pair(ra, rb, a, b, weight, radius, e6, e8)
      !! E6 = -(1/2 pi) sum_k w_k tr[alpha^A(k) T alpha^B(k) T], T = grad grad (1/R), and E8 = -C8/R^8 with
      !! C8 = (15/pi) sum_k w_k (a_i q_j + a_j q_i), each times R^n/(R^n + R0^n). R0 is from the isotropic coefficients.
      !$acc routine seq
      real(dp), intent(in) :: ra(3), rb(3), a(N_DY, CASIMIR_N), b(N_DY, CASIMIR_N), weight(CASIMIR_N), radius(2)
      real(dp), intent(out) :: e6, e8
      real(dp) :: r(3), u(3, 3), v(3, 3)
      real(dp) :: r2, r6, r0, r02, r06, c6, c8, trace, ar, br
      integer :: k, i, j

      r2 = 0.0_dp
      do i = 1, 3
         r(i) = ra(i) - rb(i)
         r2 = r2 + r(i)*r(i)
      end do
      c6 = 0.0_dp
      c8 = 0.0_dp
      trace = 0.0_dp
      do k = 1, CASIMIR_N
         c6 = c6 + weight(k)*a(DY_ISO, k)*b(DY_ISO, k)
         c8 = c8 + weight(k)*(a(DY_ISO, k)*b(DY_ISO_QQ, k) + b(DY_ISO, k)*a(DY_ISO_QQ, k))
         ! u = R^5 alpha^A T and v = R^5 alpha^B T, with R^5 T = 3 r r^T - r2
         do i = 1, 3
            ar = a(DY_POL - 1 + i, k)*r(1) + a(DY_POL + 2 + i, k)*r(2) + a(DY_POL + 5 + i, k)*r(3)
            br = b(DY_POL - 1 + i, k)*r(1) + b(DY_POL + 2 + i, k)*r(2) + b(DY_POL + 5 + i, k)*r(3)
            do j = 1, 3
               u(i, j) = 3.0_dp*ar*r(j) - r2*a(DY_POL - 1 + i + 3*(j - 1), k)
               v(i, j) = 3.0_dp*br*r(j) - r2*b(DY_POL - 1 + i + 3*(j - 1), k)
            end do
         end do
         do j = 1, 3
            do i = 1, 3
               trace = trace + weight(k)*u(i, j)*v(j, i)
            end do
         end do
      end do
      c6 = 3.0_dp/PI*c6
      c8 = 15.0_dp/PI*c8
      r0 = 0.0_dp
      ! An orbital's quadrupole response can be negative; without a root of the ratio nothing is damped.
      if (c6 > 0.0_dp .and. c8 > 0.0_dp) r0 = max(radius(1)*sqrt(c8/c6) + radius(2), 0.0_dp)
      r02 = r0*r0
      r06 = r02*r02*r02
      r6 = r2*r2*r2
      e6 = -trace/(2.0_dp*PI*r2*r2*(r6 + r06))
      e8 = -c8/(r6*r2 + r06*r02)
   end subroutine damped_pair

end module trc_efp_quantum
