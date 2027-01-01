!
! The pairwise terms of an EFP2 energy: exchange repulsion, dispersion and charge transfer.
!
! The formulas, their thresholds and conventions are metalquicha's (mqc_czt_efp_pair, MIT), which follow GAMESS; the papers
! are named at each term.
#include "inc/trc_dc_index.inc"

module trc_efp_pair
   !! Exchange repulsion, damped dispersion and charge transfer between placed fragments.
   !!
   !! **Near and far.** Exchange repulsion, charge transfer and the damping of the dispersion need orbital overlaps, and are
   !! computed for the close pairs (`trc_efp_integrals`), in blocks sized by the device memory. The dispersion itself
   !! reaches everywhere: `efp_pair_dispersion` sums it undamped over all orbital pairs, and the close pairs then add what
   !! the damping takes off, (F_n - 1) times the same coefficient.
   !!
   !! **Launches.** One for the undamped dispersion, and for each block the four of the integrals, one over its orbital
   !! pairs and one over its (occupied, virtual) pairs in both directions.
   !!
   !! **Not EFP2's.** `efp_pair_damped_dispersion` and `efp_pair_operator_exchange` are used by `trc_efp_quantum` and by the
   !! refined energy of `trc_efp_energy`.
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use trc_casimir, only: casimir_nodes, CASIMIR_N
   use trc_constants, only: PI
   use trc_efp_integrals, only: efp_pair_block_t, N_GROUP, GROUP_FIRST, GROUP_STRIDE, GROUP_MO, MO_S, MO_T, MO_S_ALL, &
                                MO_T_OCC_ALL, MO_T_ALL_OCC, MO_VB_AB, MO_VA_AB, MO_VB_AA, MO_VA_BB, MO_T_SELF
   use trc_efp_multipole, only: efp_multipole_tile
   use trc_efp_system, only: trc_efp_system_t, N_FR, N_TY, N_PT, N_OP, N_DY, FR_TYPE, FR_POINT, FR_NPOINT, FR_LMO, FR_NLMO, &
                             FR_NOCC, FR_NMO, TY_FOCK, TY_ENERGY, PT_X, PT_VALENCE, OP_X, OP_CENTRE, DY_ISO, DY_ISO_QQ, &
                             DY_POL, DY_DQ
   implicit none
   private

   public :: efp_pair_dispersion, efp_pair_damped_dispersion
   public :: efp_pair_overlap_terms
   public :: efp_pair_operator_exchange
   public :: efp_pair_transfer
   public :: E_REPULSION, E_DISP6, E_DISP7, E_DISP8, N_TERM
   public :: LOG_MIN_OVERLAP, DAMPING_MIN_OVERLAP

   ! What `efp_pair_overlap_terms` adds up
   integer, parameter :: E_REPULSION = 1, E_DISP6 = 2, E_DISP7 = 3, E_DISP8 = 4, N_TERM = 4

   real(dp), parameter :: LOG_MIN_OVERLAP = 1.0e-7_dp
      !! Overlap from which the sqrt(-ln|S|) term of the exchange repulsion counts, and
   real(dp), parameter :: DAMPING_MIN_OVERLAP = 1.0e-5_dp
      !! that from which the dispersion is damped: the published thresholds (Sattasathuchana et al., J. Chem. Theory Comput.
      !! 20, 2445 (2024))

contains

   ! ----------------------------------------------------------------------------------------------------- dispersion

   subroutine efp_pair_dispersion(system, energy)
      !! E6, E7 and E8 without damping, over every orbital pair of different fragments
      !!
      !! E6 = -C6/R^6, C6 = (3/pi) sum_k w_k a_i(k) a_j(k), and E8 = -C8/R^8, C8 = (15/pi) sum_k w_k (a_i q_j + a_j q_i),
      !! with the isotropic dipole and quadrupole polarisabilities a and q at the Casimir-Polder frequencies. E7 is Xu,
      !! Zahariev and Gordon's, J. Chem. Theory Comput. 10, 1576 (2014), see `pair_coefficients`.
      type(trc_efp_system_t), intent(in) :: system
      real(dp), intent(out) :: energy(N_TERM)
      real(dp), allocatable :: part(:, :)
      integer :: tile, n
      energy = 0.0_dp
      n = system%n_lmo
      if (n < 2) return
      tile = efp_multipole_tile(n, n/2)
      allocate (part(N_TERM, n), source=0.0_dp)
      call dispersion_launch(n*((n/2 + tile - 1)/tile), tile, n, system%lmo, system%dynamic, system%lmo_owner, part)
      energy = sum(part, dim=2)
   end subroutine efp_pair_dispersion

   subroutine dispersion_launch(n_task, tile, n, lmo, dynamic, owner, part)
      integer, intent(in) :: n_task, tile, n
      real(dp), intent(in) :: lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: part(N_TERM, n)
      real(dp) :: node(CASIMIR_N), weight(CASIMIR_N)
      integer :: t
      call casimir_nodes(CASIMIR_N, node, weight)
      !$acc enter data copyin(part, weight)
      do concurrent(t=1:n_task)
         call dispersion_item(TRC_DC_INDEX(t), tile, n, lmo, dynamic, owner, weight, part)
      end do
      !$acc update self(part)
      !$acc exit data delete(part, weight)
   end subroutine dispersion_launch

   pure subroutine dispersion_item(t, tile, n, lmo, dynamic, owner, weight, part)
      !! Orbital a with a run of the n/2 behind it, cyclically: every pair once, as the electrostatics does
      !$acc routine seq
      integer, intent(in) :: t, tile, n
      real(dp), intent(in) :: lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n), weight(CASIMIR_N)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: part(N_TERM, n)
      real(dp) :: e(N_TERM), pair(N_TERM)
      integer :: a, b, k, first, last, c

      a = mod(t - 1, n) + 1
      first = ((t - 1)/n)*tile + 1
      last = min(first + tile - 1, n/2)
      if (mod(n, 2) == 0 .and. a > n/2) last = min(last, n/2 - 1)
      do c = 1, N_TERM
         e(c) = 0.0_dp
      end do
      do k = first, last
         b = mod(a + k - 1, n) + 1
         if (owner(a) == owner(b)) cycle
         call undamped_pair(lmo(OP_CENTRE, a), lmo(OP_CENTRE, b), dynamic(1, 1, a), dynamic(1, 1, b), weight, pair)
         do c = E_DISP6, E_DISP8
            e(c) = e(c) + pair(c)
         end do
      end do
      do c = E_DISP6, E_DISP8
         !$acc atomic update
         part(c, a) = part(c, a) + e(c)
      end do
   end subroutine dispersion_item

   pure subroutine undamped_pair(ra, rb, a, b, weight, e)
      !! The three dispersion energies of an orbital pair
      !!
      !! E7 = -1/(3 pi) sum_k w_k sum T2_ab T3_cde [ alpha^A_ca A^B_b,de - alpha^B_eb A^A_a,cd ], with alpha (dipole, field)
      !! and A dipole index first; T2 = grad grad (1/R) and T3 = -grad grad grad (1/R) at R = A - B. The sign of R and that
      !! of T3 go together, and the polarisability of a localised orbital is not symmetric, so neither can be changed alone.
      !$acc routine seq
      real(dp), intent(in) :: ra(3), rb(3), a(N_DY, CASIMIR_N), b(N_DY, CASIMIR_N), weight(CASIMIR_N)
      real(dp), intent(out) :: e(N_TERM)
      real(dp) :: r(3), u(3), v(3)
      real(dp) :: c6, c7, c8, r2, i2, i6, r5, r7, first, second
      integer :: k, i, j

      r2 = 0.0_dp
      do i = 1, 3
         r(i) = ra(i) - rb(i)
         r2 = r2 + r(i)*r(i)
      end do
      i2 = 1.0_dp/r2
      i6 = i2*i2*i2
      r5 = i2*i2*sqrt(i2)
      r7 = r5*i2
      c6 = 0.0_dp
      c7 = 0.0_dp
      c8 = 0.0_dp
      do k = 1, CASIMIR_N
         c6 = c6 + weight(k)*a(DY_ISO, k)*b(DY_ISO, k)
         c8 = c8 + weight(k)*(a(DY_ISO, k)*b(DY_ISO_QQ, k) + b(DY_ISO, k)*a(DY_ISO_QQ, k))
         ! sum_bc [sum_a alpha^A_ca T2_ab] [sum_de T3_cde A^B_b,de]
         first = 0.0_dp
         do j = 1, 3
            do i = 1, 3
               u(i) = a(DY_POL - 1 + i, k)*r(1)*r(j) + a(DY_POL + 2 + i, k)*r(2)*r(j) + a(DY_POL + 5 + i, k)*r(3)*r(j)
               u(i) = (3.0_dp*u(i) - r2*a(DY_POL - 1 + i + 3*(j - 1), k))*r5
            end do
            call t3_times(b(DY_DQ + 9*(j - 1), k), r, r2, v)
            first = first + u(1)*v(1) + u(2)*v(2) + u(3)*v(3)
         end do
         ! sum_ae [sum_b alpha^B_eb T2_ab] [sum_cd T3_cde A^A_a,cd]
         second = 0.0_dp
         do j = 1, 3
            do i = 1, 3
               u(i) = b(DY_POL - 1 + i, k)*r(1)*r(j) + b(DY_POL + 2 + i, k)*r(2)*r(j) + b(DY_POL + 5 + i, k)*r(3)*r(j)
               u(i) = (3.0_dp*u(i) - r2*b(DY_POL - 1 + i + 3*(j - 1), k))*r5
            end do
            call t3_times(a(DY_DQ + 9*(j - 1), k), r, r2, v)
            second = second + u(1)*v(1) + u(2)*v(2) + u(3)*v(3)
         end do
         c7 = c7 + weight(k)*(first - second)*r7
      end do
      e(E_REPULSION) = 0.0_dp
      e(E_DISP6) = -c6*3.0_dp/PI*i6
      e(E_DISP7) = -c7/(3.0_dp*PI)
      e(E_DISP8) = -c8*15.0_dp/PI*i6*i2
   end subroutine undamped_pair

   pure subroutine t3_times(q, r, r2, v)
      !! v_c = R^7 sum_de T3_cde q_de; T3 is symmetric, so which two indices the matrix takes does not matter
      !$acc routine seq
      real(dp), intent(in) :: r2
      real(dp), intent(in) :: q(3, 3), r(3)
      real(dp), intent(out) :: v(3)
      real(dp) :: rqr, trace
      integer :: i
      rqr = 0.0_dp
      do i = 1, 3
         v(i) = (q(i, 1) + q(1, i))*r(1) + (q(i, 2) + q(2, i))*r(2) + (q(i, 3) + q(3, i))*r(3)
         rqr = rqr + 0.5_dp*r(i)*v(i)
      end do
      trace = q(1, 1) + q(2, 2) + q(3, 3)
      do i = 1, 3
         v(i) = 15.0_dp*rqr*r(i) - 3.0_dp*r2*(trace*r(i) + v(i))
      end do
   end subroutine t3_times

   pure subroutine overlap_damping(s, f)
      !! F_n - 1 = -S^2 sum_(k<=n) x^k/k!, x = sqrt(-2 ln|S|), for n = 6, 7, 8 (Slipchenko and Gordon, Mol. Phys. 107, 999
      !! (2009)). The series is in x, not in x^2.
      !$acc routine seq
      real(dp), intent(in) :: s
      real(dp), intent(out) :: f(N_TERM)
      real(dp) :: x, term, total
      integer :: k
      x = sqrt(-2.0_dp*log(min(1.0_dp, abs(s))))
      term = 1.0_dp
      total = 1.0_dp
      do k = 1, 8
         term = term*x/real(k, dp)
         total = total + term
         if (k == 6) f(E_DISP6) = -s*s*total
         if (k == 7) f(E_DISP7) = -s*s*total
      end do
      f(E_DISP8) = -s*s*total
      f(E_REPULSION) = 0.0_dp
   end subroutine overlap_damping

   subroutine efp_pair_damped_dispersion(system, radius, e6, e8)
      !! E6 with the whole polarisability tensors and E8 over every orbital pair of different fragments, damped by the
      !! distance alone (Becke and Johnson): R^n/(R^n + R0^n) with R0 = radius(1) sqrt(C8/C6) + radius(2)
      type(trc_efp_system_t), intent(in) :: system
      real(dp), intent(in) :: radius(2)
      real(dp), intent(out) :: e6, e8
      real(dp), allocatable :: part(:, :)
      integer :: tile, n
      e6 = 0.0_dp
      e8 = 0.0_dp
      n = system%n_lmo
      if (n < 2) return
      tile = efp_multipole_tile(n, n/2)
      allocate (part(N_TERM, n), source=0.0_dp)
      call damped_dispersion_launch(n*((n/2 + tile - 1)/tile), tile, n, system%lmo, system%dynamic, system%lmo_owner, &
                                    radius, part)
      e6 = sum(part(E_DISP6, :))
      e8 = sum(part(E_DISP8, :))
   end subroutine efp_pair_damped_dispersion

   subroutine damped_dispersion_launch(n_task, tile, n, lmo, dynamic, owner, radius, part)
      !! One item for an orbital and a run of partners, as for the undamped one
      integer, intent(in) :: n_task, tile, n
      real(dp), intent(in) :: lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n)
      integer, intent(in) :: owner(n)
      real(dp), intent(in) :: radius(2)
         !! a1 and a2
      real(dp), intent(inout) :: part(N_TERM, n)
      real(dp) :: node(CASIMIR_N), weight(CASIMIR_N)
      integer :: t
      call casimir_nodes(CASIMIR_N, node, weight)
      !$acc enter data copyin(part, weight, radius)
      do concurrent(t=1:n_task)
         call damped_dispersion_item(TRC_DC_INDEX(t), tile, n, lmo, dynamic, owner, weight, radius, part)
      end do
      !$acc update self(part)
      !$acc exit data delete(part, weight, radius)
   end subroutine damped_dispersion_launch

   pure subroutine damped_dispersion_item(t, tile, n, lmo, dynamic, owner, weight, radius, part)
      !! Orbital a with a run of the n/2 behind it, cyclically: every pair once
      !$acc routine seq
      integer, intent(in) :: t, tile, n
      real(dp), intent(in) :: lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n), weight(CASIMIR_N), radius(2)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: part(N_TERM, n)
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
      part(E_DISP6, a) = part(E_DISP6, a) + e6
      !$acc atomic update
      part(E_DISP8, a) = part(E_DISP8, a) + e8
   end subroutine damped_dispersion_item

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

   ! --------------------------------------------------------------------------- exchange repulsion and the damping

   subroutine efp_pair_overlap_terms(system, block, damped, energy)
      !! The exchange repulsion of a block's pairs and, with `damped`, what the damping changes in their dispersion
      !!
      !! Jensen and Gordon, Mol. Phys. 89, 1313 (1996) and J. Chem. Phys. 108, 4772 (1998). For orbital i of A and j of B,
      !!
      !!     E = -4 sqrt(2/pi) sqrt(-ln|S|) S^2/R - 2 S (sum_k F^A_ik S_kj + sum_l F^B_jl S_il - 2 T)
      !!         + 2 S^2 (V^B_i + V^A_j - 1/R)
      !!
      !! with V^B_i the potential at i's centroid of B's valence nuclear charges and of two electrons at each centroid of B.
      type(trc_efp_system_t), intent(in) :: system
      type(efp_pair_block_t), intent(in) :: block
      logical, intent(in) :: damped
      real(dp), intent(out) :: energy(N_TERM)
      real(dp), allocatable :: part(:, :)
      integer, allocatable :: before(:)
         !! Tasks before each group's
      integer :: g, n, pairs

      allocate (part(N_TERM, block%n_pairs), source=0.0_dp)
      allocate (before(block%n_groups))
      n = 0
      do g = 1, block%n_groups
         before(g) = n
         pairs = group_pairs(block, g)
         associate (pair => block%pair(:, int(block%group(GROUP_FIRST, g)) + 1))
            n = n + pairs*system%fragment(FR_NLMO, pair(1))*system%fragment(FR_NLMO, pair(2))
         end associate
      end do
      call overlap_terms_launch(n, damped, block%n_groups, before, block%group, block%n_pairs, block%pair, &
                                system%n_fragments, system%fragment, system%n_types, system%type_row, size(system%fock), &
                                system%fock, system%n_points, system%points, system%n_lmo, system%lmo, system%dynamic, &
                                size(block%mo, kind=int64), block%mo, part)
      energy = sum(part, dim=2)
   end subroutine efp_pair_overlap_terms

   pure function group_pairs(block, g) result(n)
      type(efp_pair_block_t), intent(in) :: block
      integer, intent(in) :: g
      integer :: n
      n = block%n_pairs
      if (g < block%n_groups) n = int(block%group(GROUP_FIRST, g + 1))
      n = n - int(block%group(GROUP_FIRST, g))
   end function group_pairs

   pure subroutine find_group(t, n_groups, before, g)
      !! The last group with fewer than t tasks before it
      !$acc routine seq
      integer, intent(in) :: t, n_groups
      integer, intent(in) :: before(n_groups)
      integer, intent(out) :: g
      integer :: high, middle
      g = 1
      high = n_groups
      do while (g < high)
         middle = (g + high + 1)/2
         if (before(middle) < t) then
            g = middle
         else
            high = middle - 1
         end if
      end do
   end subroutine find_group

   subroutine overlap_terms_launch(n_task, damped, n_groups, before, group, n_pairs, pair, n_fragments, fragment, n_types, &
                                   type_row, n_fock, fock, n_points, points, n_lmo, lmo, dynamic, n_mo, mo, part)
      integer, intent(in) :: n_task, n_groups, n_pairs, n_fragments, n_types, n_fock, n_points, n_lmo
      logical, intent(in) :: damped
      integer(int64), intent(in) :: n_mo
      integer(int64), intent(in) :: group(N_GROUP, n_groups)
      integer, intent(in) :: before(n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments), type_row(N_TY, n_types)
      real(dp), intent(in) :: fock(n_fock), points(N_PT, n_points), lmo(N_OP, n_lmo), dynamic(N_DY, CASIMIR_N, n_lmo)
      real(dp), intent(in) :: mo(n_mo)
      real(dp), intent(inout) :: part(N_TERM, n_pairs)
      real(dp) :: node(CASIMIR_N), weight(CASIMIR_N)
      integer :: t
      call casimir_nodes(CASIMIR_N, node, weight)
      !$acc enter data copyin(before, weight, part)
      do concurrent(t=1:n_task)
         call overlap_terms_item(TRC_DC_INDEX(t), damped, n_groups, before, group, n_pairs, pair, n_fragments, fragment, &
                                 n_types, type_row, n_fock, fock, n_points, points, n_lmo, lmo, dynamic, weight, n_mo, mo, &
                                 part)
      end do
      !$acc update self(part)
      !$acc exit data delete(before, weight, part)
   end subroutine overlap_terms_launch

   pure subroutine overlap_terms_item(t, damped, n_groups, before, group, n_pairs, pair, n_fragments, fragment, n_types, &
                                      type_row, n_fock, fock, n_points, points, n_lmo, lmo, dynamic, weight, n_mo, mo, part)
      !! One orbital pair of one fragment pair; the pair's slot is shared by its orbital pairs
      !$acc routine seq
      integer, intent(in) :: t, n_groups, n_pairs, n_fragments, n_types, n_fock, n_points, n_lmo
      logical, intent(in) :: damped
      integer(int64), intent(in) :: n_mo
      integer(int64), intent(in) :: group(N_GROUP, n_groups)
      integer, intent(in) :: before(n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments), type_row(N_TY, n_types)
      real(dp), intent(in) :: fock(n_fock), points(N_PT, n_points), lmo(N_OP, n_lmo), dynamic(N_DY, CASIMIR_N, n_lmo)
      real(dp), intent(in) :: weight(CASIMIR_N), mo(n_mo)
      real(dp), intent(inout) :: part(N_TERM, n_pairs)
      real(dp) :: s, r, fs, v, vb, va
      real(dp) :: e(N_TERM), f(N_TERM), undamped(N_TERM)
      integer(int64) :: s_at, t_at, mine
      integer :: g, task, q, fa, fb, na, nb, i, j, k, ia, jb, fock_a, fock_b

      call find_group(t, n_groups, before, g)
      task = t - 1 - before(g)
      fa = pair(1, int(group(GROUP_FIRST, g)) + 1)
      fb = pair(2, int(group(GROUP_FIRST, g)) + 1)
      na = fragment(FR_NLMO, fa)
      nb = fragment(FR_NLMO, fb)
      i = mod(task, na)
      task = task/na
      j = mod(task, nb)
      q = task/nb
      mine = q*group(GROUP_STRIDE, g)
      q = int(group(GROUP_FIRST, g)) + q + 1
      fa = pair(1, q)
      fb = pair(2, q)
      s_at = group(GROUP_MO + MO_S, g) + mine
      t_at = group(GROUP_MO + MO_T, g) + mine
      ia = fragment(FR_LMO, fa) + i + 1
      jb = fragment(FR_LMO, fb) + j + 1
      s = mo(s_at + int(j, int64)*na + i + 1)

      fock_a = type_row(TY_FOCK, fragment(FR_TYPE, fa)) + i*na
      fock_b = type_row(TY_FOCK, fragment(FR_TYPE, fb)) + j*nb
      fs = -2.0_dp*mo(t_at + int(j, int64)*na + i + 1)
      do k = 1, na
         fs = fs + fock(fock_a + k)*mo(s_at + int(j, int64)*na + k)
      end do
      do k = 1, nb
         fs = fs + fock(fock_b + k)*mo(s_at + int(k - 1, int64)*na + i + 1)
      end do
      call fragment_potential(lmo(OP_X, ia), fb, 1, n_fragments, fragment, n_points, points, n_lmo, lmo, vb)
      call fragment_potential(lmo(OP_X, jb), fa, 1, n_fragments, fragment, n_points, points, n_lmo, lmo, va)
      r = sqrt((lmo(OP_X, ia) - lmo(OP_X, jb))**2 + (lmo(OP_X + 1, ia) - lmo(OP_X + 1, jb))**2 &
               + (lmo(OP_X + 2, ia) - lmo(OP_X + 2, jb))**2)
      v = va + vb - 1.0_dp/r
      e(E_REPULSION) = -2.0_dp*s*fs + 2.0_dp*s*s*v
      if (abs(s) > LOG_MIN_OVERLAP) then
         e(E_REPULSION) = e(E_REPULSION) - 4.0_dp*sqrt(2.0_dp/PI)*sqrt(-log(min(1.0_dp, abs(s))))*s*s/r
      end if
      do k = E_DISP6, E_DISP8
         e(k) = 0.0_dp
      end do
      if (damped .and. abs(s) > DAMPING_MIN_OVERLAP) then
         call undamped_pair(lmo(OP_CENTRE, ia), lmo(OP_CENTRE, jb), dynamic(1, 1, ia), dynamic(1, 1, jb), weight, undamped)
         call overlap_damping(s, f)
         do k = E_DISP6, E_DISP8
            e(k) = f(k)*undamped(k)
         end do
      end if
      do k = 1, N_TERM
         !$acc atomic update
         part(k, q) = part(k, q) + e(k)
      end do
   end subroutine overlap_terms_item

   pure subroutine fragment_potential(at, f, sets, n_fragments, fragment, n_points, points, n_lmo, lmo, v)
      !! An electron's energy at a point from a fragment's valence charges and its doubly occupied orbitals at their
      !! centroids. The orbitals are the valence ones, so the core electrons screen their own nucleus.
      !$acc routine seq
      integer, intent(in) :: f, n_fragments, n_points, n_lmo
      integer, intent(in) :: sets
         !! Equally long sets of functions the fragment has; the occupied orbitals are the first
      real(dp), intent(in) :: at(3), points(N_PT, n_points), lmo(N_OP, n_lmo)
      integer, intent(in) :: fragment(N_FR, n_fragments)
      real(dp), intent(out) :: v
      integer :: k
      v = 0.0_dp
      do k = fragment(FR_POINT, f) + 1, fragment(FR_POINT, f) + fragment(FR_NPOINT, f)
         v = v - points(PT_VALENCE, k)/sqrt((at(1) - points(PT_X, k))**2 + (at(2) - points(PT_X + 1, k))**2 &
                                            + (at(3) - points(PT_X + 2, k))**2)
      end do
      do k = fragment(FR_LMO, f) + 1, fragment(FR_LMO, f) + fragment(FR_NLMO, f)/sets
         v = v + 2.0_dp/sqrt((at(1) - lmo(OP_X, k))**2 + (at(2) - lmo(OP_X + 1, k))**2 + (at(3) - lmo(OP_X + 2, k))**2)
      end do
   end subroutine fragment_potential

   ! ---------------------------------------------------------------------- exchange repulsion with the whole operator

   subroutine efp_pair_operator_exchange(system, block, linear, logarithmic)
      !! The parts of an exchange repulsion between correlated orbitals, for the pairs of a block
      !!
      !! For localised valence orbitals i of A and j of B, with S = <i|j> and F^X the Hartree-Fock operator of X's own
      !! density in X's own basis,
      !!
      !!     linear      = sum_ij -2 S (<i|F^A|j> + <i|F^B|j> - 2 T) + 2 S^2 (V^B_i + V^A_j - 1/R)
      !!     logarithmic = sum_ij 4 sqrt(2/pi) sqrt(-ln|S|) S^2/R
      !!
      !! `efp_pair_overlap_terms` is linear - logarithmic with F^A |i> cut down to A's localised valence orbitals, which
      !! for Hartree-Fock orbitals leaves out only what the virtual ones add. Here it is a function of its own,
      !! |F^A i> = sum of A's basis functions, and the orbitals need not be eigenfunctions of the operator: they may be a
      !! density functional's.
      !!
      !! `system` is of potentials with twice as many localised orbitals as electron pairs (`efp_charges_t%exchange`): the
      !! orbitals i, then the functions F^A |i> in the same order. `block` has their overlap and kinetic energy (WANT_LMO).
      type(trc_efp_system_t), intent(in) :: system
      type(efp_pair_block_t), intent(in) :: block
      real(dp), intent(out) :: linear, logarithmic
      real(dp), allocatable :: part(:, :)
      integer, allocatable :: before(:)
      integer :: g, n

      allocate (part(2, block%n_pairs), source=0.0_dp)
      allocate (before(block%n_groups))
      n = 0
      do g = 1, block%n_groups
         before(g) = n
         associate (pair => block%pair(:, int(block%group(GROUP_FIRST, g)) + 1))
            n = n + group_pairs(block, g)*(system%fragment(FR_NLMO, pair(1))/2)*(system%fragment(FR_NLMO, pair(2))/2)
         end associate
      end do
      call operator_exchange_launch(n, block%n_groups, before, block%group, block%n_pairs, block%pair, system%n_fragments, &
                                    system%fragment, system%n_points, system%points, system%n_lmo, system%lmo, &
                                    size(block%mo, kind=int64), block%mo, part)
      linear = sum(part(1, :))
      logarithmic = sum(part(2, :))
   end subroutine efp_pair_operator_exchange

   subroutine operator_exchange_launch(n_task, n_groups, before, group, n_pairs, pair, n_fragments, fragment, n_points, &
                                       points, n_lmo, lmo, n_mo, mo, part)
      integer, intent(in) :: n_task, n_groups, n_pairs, n_fragments, n_points, n_lmo
      integer(int64), intent(in) :: n_mo
      integer(int64), intent(in) :: group(N_GROUP, n_groups)
      integer, intent(in) :: before(n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments)
      real(dp), intent(in) :: points(N_PT, n_points), lmo(N_OP, n_lmo), mo(n_mo)
      real(dp), intent(inout) :: part(2, n_pairs)
      integer :: t
      !$acc enter data copyin(before, part)
      do concurrent(t=1:n_task)
         call operator_exchange_item(TRC_DC_INDEX(t), n_groups, before, group, n_pairs, pair, n_fragments, fragment, &
                                     n_points, points, n_lmo, lmo, n_mo, mo, part)
      end do
      !$acc update self(part)
      !$acc exit data delete(before, part)
   end subroutine operator_exchange_launch

   pure subroutine operator_exchange_item(t, n_groups, before, group, n_pairs, pair, n_fragments, fragment, n_points, &
                                          points, n_lmo, lmo, n_mo, mo, part)
      !! One orbital pair of one fragment pair; the pair's slot is shared by its orbital pairs
      !$acc routine seq
      integer, intent(in) :: t, n_groups, n_pairs, n_fragments, n_points, n_lmo
      integer(int64), intent(in) :: n_mo
      integer(int64), intent(in) :: group(N_GROUP, n_groups)
      integer, intent(in) :: before(n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments)
      real(dp), intent(in) :: points(N_PT, n_points), lmo(N_OP, n_lmo), mo(n_mo)
      real(dp), intent(inout) :: part(2, n_pairs)
      real(dp) :: s, kinetic, fock, r, vb, va, linear, logarithmic
      integer(int64) :: at, stride, s_at, t_at
      integer :: g, task, q, fa, fb, na, nb, i, j, ia, jb

      call find_group(t, n_groups, before, g)
      task = t - 1 - before(g)
      fa = pair(1, int(group(GROUP_FIRST, g)) + 1)
      fb = pair(2, int(group(GROUP_FIRST, g)) + 1)
      na = fragment(FR_NLMO, fa)/2
      nb = fragment(FR_NLMO, fb)/2
      i = mod(task, na)
      task = task/na
      j = mod(task, nb)
      q = task/nb
      s_at = group(GROUP_MO + MO_S, g) + q*group(GROUP_STRIDE, g)
      t_at = group(GROUP_MO + MO_T, g) + q*group(GROUP_STRIDE, g)
      q = int(group(GROUP_FIRST, g)) + q + 1
      fa = pair(1, q)
      fb = pair(2, q)
      ia = fragment(FR_LMO, fa) + i + 1
      jb = fragment(FR_LMO, fb) + j + 1
      ! The matrices have the 2 na functions of A in their columns.
      stride = 2*na
      at = j*stride + i + 1
      s = mo(s_at + at)
      kinetic = mo(t_at + at)
      fock = mo(s_at + at + na) + mo(s_at + at + nb*stride)
      call fragment_potential(lmo(OP_X, ia), fb, 2, n_fragments, fragment, n_points, points, n_lmo, lmo, vb)
      call fragment_potential(lmo(OP_X, jb), fa, 2, n_fragments, fragment, n_points, points, n_lmo, lmo, va)
      r = sqrt((lmo(OP_X, ia) - lmo(OP_X, jb))**2 + (lmo(OP_X + 1, ia) - lmo(OP_X + 1, jb))**2 &
               + (lmo(OP_X + 2, ia) - lmo(OP_X + 2, jb))**2)
      linear = -2.0_dp*s*(fock - 2.0_dp*kinetic) + 2.0_dp*s*s*(va + vb - 1.0_dp/r)
      logarithmic = 0.0_dp
      if (abs(s) > LOG_MIN_OVERLAP) then
         logarithmic = 4.0_dp*sqrt(2.0_dp/PI)*sqrt(-log(min(1.0_dp, abs(s))))*s*s/r
      end if
      !$acc atomic update
      part(1, q) = part(1, q) + linear
      !$acc atomic update
      part(2, q) = part(2, q) + logarithmic
   end subroutine operator_exchange_item

   ! ------------------------------------------------------------------------------------------------ charge transfer

   subroutine efp_pair_transfer(system, block, own, own_group, energy)
      !! Charge transfer between the pairs of a block, both ways
      !!
      !! Li, Gordon and Jensen, J. Chem. Phys. 124, 214108 (2006). For i occupied on the donor A, n virtual on the acceptor
      !! B made orthogonal to all orbitals m of A, |n~> = |n> - sum_m S_mn |m>, and j occupied on B,
      !!
      !!     E(A->B) = sum_in V_in~ (V_in~ + sum_j S_ij T_n~j) / ((1 - sum_m S_mn^2)(e_i - T_nn))
      !!
      !! with V the potential of B's multipoles. The energy is 2 E(A->B) + 2 E(B->A).
      type(trc_efp_system_t), intent(in) :: system
      type(efp_pair_block_t), intent(in) :: block
      type(efp_pair_block_t), intent(in) :: own
         !! The kinetic energy between a potential's own orbitals (MO_T_SELF), one group for each potential in use
      integer, intent(in) :: own_group(:)
         !! The group of each potential, on the host
      real(dp), intent(out) :: energy
      real(dp), allocatable :: part(:)
      integer, allocatable :: before(:)
      integer(int64), allocatable :: own_at(:)
      integer :: g, n, pairs, t, side

      allocate (part(block%n_pairs), source=0.0_dp)
      allocate (before(2*block%n_groups), own_at(system%n_types))
      do t = 1, system%n_types
         own_at(t) = 0
         if (own_group(t) > 0) own_at(t) = own%group(GROUP_MO + MO_T_SELF, own_group(t))
      end do
      ! Two rows a group: A to B, then B to A.
      n = 0
      do g = 1, block%n_groups
         pairs = group_pairs(block, g)
         associate (pair => block%pair(:, int(block%group(GROUP_FIRST, g)) + 1))
            do side = 1, 2
               before(2*(g - 1) + side) = n
               n = n + pairs*system%fragment(FR_NOCC, pair(side)) &
                   *(system%fragment(FR_NMO, pair(3 - side)) - system%fragment(FR_NOCC, pair(3 - side)))
            end do
         end associate
      end do
      call transfer_launch(n, block%n_groups, before, block%group, block%n_pairs, block%pair, system%n_fragments, &
                           system%fragment, system%n_types, system%type_row, own_at, size(system%energy), system%energy, &
                           size(own%mo, kind=int64), own%mo, size(block%mo, kind=int64), block%mo, part)
      energy = 2.0_dp*sum(part)
   end subroutine efp_pair_transfer

   subroutine transfer_launch(n_task, n_groups, before, group, n_pairs, pair, n_fragments, fragment, n_types, type_row, &
                              own_at, n_energy, energy, n_own, own, n_mo, mo, part)
      integer, intent(in) :: n_task, n_groups, n_pairs, n_fragments, n_types, n_energy
      integer(int64), intent(in) :: n_own, n_mo
      integer(int64), intent(in) :: group(N_GROUP, n_groups), own_at(n_types)
      integer, intent(in) :: before(2*n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments), type_row(N_TY, n_types)
      real(dp), intent(in) :: energy(n_energy), own(n_own), mo(n_mo)
      real(dp), intent(inout) :: part(n_pairs)
      integer :: t
      !$acc enter data copyin(before, own_at, part)
      do concurrent(t=1:n_task)
         call transfer_item(TRC_DC_INDEX(t), n_groups, before, group, n_pairs, pair, n_fragments, fragment, n_types, &
                            type_row, own_at, n_energy, energy, n_own, own, n_mo, mo, part)
      end do
      !$acc update self(part)
      !$acc exit data delete(before, own_at, part)
   end subroutine transfer_launch

   pure subroutine transfer_item(t, n_groups, before, group, n_pairs, pair, n_fragments, fragment, n_types, type_row, &
                                 own_at, n_energy, energy, n_own, own, n_mo, mo, part)
      !! One occupied orbital of the donor and one virtual of the acceptor. The matrices are stored (A, B); when B is the
      !! donor they are read the other way round, which is all that differs: a step to the donor's next orbital is
      !! `step_d` elements and to the acceptor's `step_a`.
      !$acc routine seq
      integer, intent(in) :: t, n_groups, n_pairs, n_fragments, n_types, n_energy
      integer(int64), intent(in) :: n_own, n_mo
      integer(int64), intent(in) :: group(N_GROUP, n_groups), own_at(n_types)
      integer, intent(in) :: before(2*n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments), type_row(N_TY, n_types)
      real(dp), intent(in) :: energy(n_energy), own(n_own), mo(n_mo)
      real(dp), intent(inout) :: part(n_pairs)
      real(dp) :: coupling, kinetic, norm, tnj, s_mn, level, value
      integer(int64) :: mine, s_at, t_at, v_at, w_at, self, s_d, s_a, t_d, t_a, v_d, v_a
      integer :: g, task, side, q, donor, acceptor, nocc_d, nocc_a, nmo_d, nmo_a, nvir_a, i, n, m, j

      call find_group(t, 2*n_groups, before, g)
      task = t - 1 - before(g)
      side = 2 - mod(g, 2)
      g = (g + 1)/2
      q = int(group(GROUP_FIRST, g)) + 1
      donor = pair(side, q)
      acceptor = pair(3 - side, q)
      nocc_d = fragment(FR_NOCC, donor)
      nocc_a = fragment(FR_NOCC, acceptor)
      nmo_d = fragment(FR_NMO, donor)
      nmo_a = fragment(FR_NMO, acceptor)
      nvir_a = nmo_a - nocc_a
      i = mod(task, nocc_d) + 1
      task = task/nocc_d
      n = mod(task, nvir_a) + 1
      q = task/nvir_a
      mine = q*group(GROUP_STRIDE, g)
      q = int(group(GROUP_FIRST, g)) + q + 1
      donor = pair(side, q)
      acceptor = pair(3 - side, q)

      s_at = group(GROUP_MO + MO_S_ALL, g) + mine + 1
      if (side == 1) then
         s_d = 1
         s_a = nmo_d
         t_at = group(GROUP_MO + MO_T_ALL_OCC, g) + mine + 1
         t_d = 1
         t_a = nmo_d
         v_at = group(GROUP_MO + MO_VB_AB, g) + mine + 1
         v_d = 1
         v_a = nocc_d
         w_at = group(GROUP_MO + MO_VB_AA, g) + mine + 1
      else
         s_d = nmo_a
         s_a = 1
         t_at = group(GROUP_MO + MO_T_OCC_ALL, g) + mine + 1
         t_d = nocc_a
         t_a = 1
         v_at = group(GROUP_MO + MO_VA_AB, g) + mine + 1
         v_d = nvir_a
         v_a = 1
         w_at = group(GROUP_MO + MO_VA_BB, g) + mine + 1
      end if
      self = own_at(fragment(FR_TYPE, acceptor)) + 1

      ! <i|V|n~> and the norm of n~
      coupling = mo(v_at + (i - 1)*v_d + (n - 1)*v_a)
      norm = 1.0_dp
      do m = 1, nmo_d
         s_mn = mo(s_at + (m - 1)*s_d + (nocc_a + n - 1)*s_a)
         norm = norm - s_mn*s_mn
         coupling = coupling - mo(w_at + i - 1 + int(m - 1, int64)*nocc_d)*s_mn
      end do
      ! sum_j S_ij <n~|T|j>
      kinetic = 0.0_dp
      do j = 1, nocc_a
         tnj = own(self + nocc_a + n - 1 + int(j - 1, int64)*nmo_a)
         do m = 1, nmo_d
            tnj = tnj - mo(s_at + (m - 1)*s_d + (nocc_a + n - 1)*s_a)*mo(t_at + (m - 1)*t_d + (j - 1)*t_a)
         end do
         kinetic = kinetic + mo(s_at + (i - 1)*s_d + (j - 1)*s_a)*tnj
      end do
      level = energy(type_row(TY_ENERGY, fragment(FR_TYPE, donor)) + i) &
              - own(self + int(nocc_a + n - 1, int64)*(nmo_a + 1))
      value = coupling*(coupling + kinetic)/(norm*level)
      !$acc atomic update
      part(q) = part(q) + value
   end subroutine transfer_item

end module trc_efp_pair
