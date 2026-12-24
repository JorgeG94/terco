!
! Derivatives of the pairwise terms of an EFP2 energy: exchange repulsion, dispersion and charge transfer.
!
! The scheme, dE/d(matrix) first and the geometry last, and the derivatives of the charge transfer are metalquicha's
! (mqc_czt_efp_overlap_gradient and mqc_czt_efp_transfer_gradient, MIT). The energies are those of trc_efp_pair.
#include "inc/trc_dc_index.inc"

module trc_efp_pair_grad
   !! What the terms of `trc_efp_pair` do when a fragment is moved.
   !!
   !! The dispersion of all orbital pairs, undamped, gives forces and torques at once. For the close pairs, exchange
   !! repulsion, damping and charge transfer give the weights `trc_efp_slopes` needs, dE/d(matrix), and what does not go
   !! through a matrix, the slopes at the centroids and nuclei, straight into its `feel`.
   !!
   !! **Launches.** One for the undamped dispersion; for a block one over its orbital pairs, and for the charge transfer one
   !! over the acceptors' virtual orbitals and one over the elements of the weights. A weight has one writer.
   use pic_types, only: dp, int64
   use trc_casimir, only: casimir_nodes, CASIMIR_N
   use trc_constants, only: PI
   use trc_efp_integrals, only: efp_pair_block_t, N_GROUP, GROUP_FIRST, GROUP_STRIDE, GROUP_MO, MO_S, MO_T, MO_S_ALL, &
                                MO_T_OCC_ALL, MO_T_ALL_OCC, MO_VB_AB, MO_VA_AB, MO_VB_AA, MO_VA_BB, MO_T_SELF
   use trc_efp_multipole, only: efp_multipole_tile
   use trc_efp_pair, only: E_DISP6, E_DISP7, E_DISP8, LOG_MIN_OVERLAP, DAMPING_MIN_OVERLAP
   use trc_efp_slopes, only: efp_pair_slopes_t, N_FEEL, N_PULL, PULL_REPULSION, PULL_DISPERSION, N_LAYOUT, LAYOUT_STRIDE, &
                             LAYOUT_W, W_S_REPULSION, W_T_REPULSION, W_S_DISPERSION, W_S_TRANSFER, W_T_ALL_OCC, &
                             W_T_OCC_ALL, W_V_DC, W_V_DD, W_KINETIC, W_T_VIRTUAL, W_X, W_NORM
   use trc_efp_system, only: trc_efp_system_t, N_FR, N_TY, N_PT, N_OP, N_DY, FR_TYPE, FR_POINT, FR_NPOINT, FR_LMO, FR_NLMO, &
                             FR_NOCC, FR_NMO, TY_FOCK, TY_ENERGY, PT_X, PT_VALENCE, OP_X, OP_CENTRE, DY_ISO, DY_ISO_QQ, &
                             DY_POL, DY_DQ
   implicit none
   private

   public :: efp_pair_grad_dispersion
   public :: efp_pair_grad_overlap
   public :: efp_pair_grad_transfer

   ! One direction of the charge transfer, donor to acceptor, as elements before the first (AT) of each matrix and steps from
   ! a donor's orbital to the next (_D) and from an acceptor's (_A).
   integer, parameter :: AD_S = 1, AD_S_D = 2, AD_S_A = 3, AD_T = 4, AD_T_D = 5, AD_T_A = 6, AD_V = 7, AD_V_D = 8, AD_V_A = 9, &
                         AD_W = 10, AD_K = 11, AD_L = 12, AD_TN = 13, AD_X = 14, AD_NORM = 15, N_AD = 15
   integer, parameter :: N_KIND = 5
      !! Weights of the charge transfer that take a sum: V_dd, T with donor A, then with B, and S

contains

   ! ----------------------------------------------------------------------------------------------------- dispersion

   subroutine efp_pair_grad_dispersion(system, origin, gradient)
      !! Adds to `gradient`, (N_FEEL, fragments), that of the undamped dispersion
      type(trc_efp_system_t), intent(in) :: system
      real(dp), intent(in), contiguous :: origin(:, :)
      real(dp), intent(inout) :: gradient(:, :)
      real(dp), allocatable :: feel(:, :)
      integer :: tile, n, i
      n = system%n_lmo
      if (n < 2) return
      tile = efp_multipole_tile(n, n/2)
      allocate (feel(N_FEEL, n), source=0.0_dp)
      call dispersion_launch(n*((n/2 + tile - 1)/tile), tile, n, system%lmo, system%dynamic, system%lmo_owner, &
                             system%has_dipquad, system%has_quadquad, system%n_fragments, origin, feel)
      do i = 1, n
         gradient(:, system%lmo_owner(i)) = gradient(:, system%lmo_owner(i)) + feel(:, i)
      end do
   end subroutine efp_pair_grad_dispersion

   subroutine dispersion_launch(n_task, tile, n, lmo, dynamic, owner, with_e7, with_e8, n_fragments, origin, feel)
      integer, intent(in) :: n_task, tile, n, n_fragments
      logical, intent(in) :: with_e7, with_e8
      real(dp), intent(in) :: lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n), origin(3, n_fragments)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: feel(N_FEEL, n)
      real(dp) :: node(CASIMIR_N), weight(CASIMIR_N)
      integer :: t
      call casimir_nodes(CASIMIR_N, node, weight)
      !$acc enter data copyin(feel, weight, origin)
      do concurrent(t=1:n_task)
         call dispersion_item(TRC_DC_INDEX(t), tile, n, lmo, dynamic, owner, with_e7, with_e8, weight, n_fragments, origin, &
                              feel)
      end do
      !$acc update self(feel)
      !$acc exit data delete(feel, weight, origin)
   end subroutine dispersion_launch

   pure subroutine dispersion_item(t, tile, n, lmo, dynamic, owner, with_e7, with_e8, weight, n_fragments, origin, feel)
      !! Orbital a with a run of the n/2 behind it, as in `trc_efp_pair`
      !$acc routine seq
      integer, intent(in) :: t, tile, n, n_fragments
      logical, intent(in) :: with_e7, with_e8
      real(dp), intent(in) :: lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n), weight(CASIMIR_N), origin(3, n_fragments)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: feel(N_FEEL, n)
      real(dp) :: scale(E_DISP6:E_DISP8), e(E_DISP6:E_DISP8), mine(N_FEEL), other(N_FEEL), slope(3), turn_a(3), turn_b(3)
      integer :: a, b, k, first, last, c

      a = mod(t - 1, n) + 1
      first = ((t - 1)/n)*tile + 1
      last = min(first + tile - 1, n/2)
      if (mod(n, 2) == 0 .and. a > n/2) last = min(last, n/2 - 1)
      scale(E_DISP6) = 1.0_dp
      scale(E_DISP7) = 0.0_dp
      scale(E_DISP8) = 0.0_dp
      if (with_e7) scale(E_DISP7) = 1.0_dp
      if (with_e8) scale(E_DISP8) = 1.0_dp
      do c = 1, N_FEEL
         mine(c) = 0.0_dp
      end do
      do k = first, last
         b = mod(a + k - 1, n) + 1
         if (owner(a) == owner(b)) cycle
         call undamped_slopes(lmo(OP_CENTRE, a), lmo(OP_CENTRE, b), dynamic(1, 1, a), dynamic(1, 1, b), weight, scale, e, &
                              slope, turn_a, turn_b)
         do c = 1, 3
            mine(c) = mine(c) + slope(c)
            mine(3 + c) = mine(3 + c) + turn_a(c)
            other(c) = -slope(c)
            other(3 + c) = turn_b(c)
         end do
         call add_arm(lmo(OP_CENTRE, b), origin(1, owner(b)), other, other(4))
         do c = 1, N_FEEL
            !$acc atomic update
            feel(c, b) = feel(c, b) + other(c)
         end do
      end do
      call add_arm(lmo(OP_CENTRE, a), origin(1, owner(a)), mine, mine(4))
      do c = 1, N_FEEL
         !$acc atomic update
         feel(c, a) = feel(c, a) + mine(c)
      end do
   end subroutine dispersion_item

   pure subroutine add_arm(at, origin, slope, turn)
      !! turn + (at - origin) x slope
      !$acc routine seq
      real(dp), intent(in) :: at(3), origin(3), slope(3)
      real(dp), intent(inout) :: turn(3)
      real(dp) :: x, y, z
      x = at(1) - origin(1)
      y = at(2) - origin(2)
      z = at(3) - origin(3)
      turn(1) = turn(1) + y*slope(3) - z*slope(2)
      turn(2) = turn(2) + z*slope(1) - x*slope(3)
      turn(3) = turn(3) + x*slope(2) - y*slope(1)
   end subroutine add_arm

   pure subroutine undamped_slopes(ra, rb, a, b, weight, scale, e, slope, turn_a, turn_b)
      !! The three undamped dispersion energies of an orbital pair, `e`, and of sum_n scale(n) e(n) the slope with respect to
      !! `ra` and the torques on the two orbitals' tensors
      !!
      !! E6 and E8 have isotropic coefficients. E7 = -1/(3 pi R^12) sum_k w_k [F(alpha^A, A^B) - F(alpha^B, A^A)], see
      !! `cross_term`. F does not change when r and both tensors turn together, so the torque on a dipole-quadrupole tensor
      !! follows from the slope and the torque on alpha.
      !$acc routine seq
      real(dp), intent(in) :: ra(3), rb(3), a(N_DY, CASIMIR_N), b(N_DY, CASIMIR_N), weight(CASIMIR_N)
      real(dp), intent(in) :: scale(E_DISP6:E_DISP8)
      real(dp), intent(out) :: e(E_DISP6:E_DISP8), slope(3), turn_a(3), turn_b(3)
      real(dp) :: f1, f2, f, c6, c8, r2, i2, i6, radial, factor
      real(dp) :: r(3), d1(3), d2(3), t1(3), t2(3), g1(3), g2(3), q1(3), q2(3)
      integer :: k, i

      r2 = 0.0_dp
      do i = 1, 3
         r(i) = ra(i) - rb(i)
         r2 = r2 + r(i)*r(i)
         g1(i) = 0.0_dp
         g2(i) = 0.0_dp
         q1(i) = 0.0_dp
         q2(i) = 0.0_dp
      end do
      i2 = 1.0_dp/r2
      i6 = i2*i2*i2
      c6 = 0.0_dp
      c8 = 0.0_dp
      f = 0.0_dp
      do k = 1, CASIMIR_N
         c6 = c6 + weight(k)*a(DY_ISO, k)*b(DY_ISO, k)
         c8 = c8 + weight(k)*(a(DY_ISO, k)*b(DY_ISO_QQ, k) + b(DY_ISO, k)*a(DY_ISO_QQ, k))
         if (abs(scale(E_DISP7)) <= 0.0_dp) cycle
         call cross_term(a(DY_POL, k), b(DY_DQ, k), r, r2, f1, d1, t1)
         call cross_term(b(DY_POL, k), a(DY_DQ, k), r, r2, f2, d2, t2)
         f = f + weight(k)*(f1 - f2)
         do i = 1, 3
            g1(i) = g1(i) + weight(k)*d1(i)
            g2(i) = g2(i) + weight(k)*d2(i)
            q1(i) = q1(i) + weight(k)*t1(i)
            q2(i) = q2(i) + weight(k)*t2(i)
         end do
      end do
      factor = -i6*i6/(3.0_dp*PI)
      e(E_DISP6) = -c6*3.0_dp/PI*i6
      e(E_DISP7) = factor*f
      e(E_DISP8) = -c8*15.0_dp/PI*i6*i2
      radial = -(6.0_dp*scale(E_DISP6)*e(E_DISP6) + 12.0_dp*scale(E_DISP7)*e(E_DISP7) + 8.0_dp*scale(E_DISP8)*e(E_DISP8))*i2
      factor = scale(E_DISP7)*factor
      do i = 1, 3
         slope(i) = radial*r(i) + factor*(g1(i) - g2(i))
      end do
      ! alpha^A and A^A = -(r x slope of the second) - alpha^B; the same for B
      turn_a(1) = factor*(q1(1) + q2(1) + r(2)*g2(3) - r(3)*g2(2))
      turn_a(2) = factor*(q1(2) + q2(2) + r(3)*g2(1) - r(1)*g2(3))
      turn_a(3) = factor*(q1(3) + q2(3) + r(1)*g2(2) - r(2)*g2(1))
      turn_b(1) = -factor*(q1(1) + q2(1) + r(2)*g1(3) - r(3)*g1(2))
      turn_b(2) = -factor*(q1(2) + q2(2) + r(3)*g1(1) - r(1)*g1(3))
      turn_b(3) = -factor*(q1(3) + q2(3) + r(1)*g1(2) - r(2)*g1(1))
   end subroutine undamped_slopes

   pure subroutine cross_term(alpha, q, r, r2, f, slope, turn)
      !! F = R^12 sum T2_ab T3_cde alpha_ca q_de,b, its slope with respect to r at fixed tensors, and the torque on alpha
      !!
      !! With h_b = 15 r.q_b r - 3 R^2 tr q_b and v_b = (q_b + q_b^T) r, both of T3 times q_b, and y = sum_b r_b v_b,
      !!
      !!     F = 3 (r.alpha r)(h.r) - R^2 r.alpha h - 9 R^2 (alpha r).y + 3 R^4 sum_b alpha_b.v_b
      !!
      !! which is linear in alpha.
      !$acc routine seq
      real(dp), intent(in) :: r2
      real(dp), intent(in) :: alpha(3, 3), q(3, 3, 3), r(3)
      real(dp), intent(out) :: f
      real(dp), intent(out) :: slope(3), turn(3)
      real(dp) :: v(3, 3), h(3), trace(3), p(3), l(3), y(3), s(3, 3), m(3, 3)
      real(dp) :: rar, eta, hl, py, av, trace_r, trace_l, x1, x2, x3, x4, qp, qa
      integer :: b, c, k

      do c = 1, 3
         p(c) = alpha(c, 1)*r(1) + alpha(c, 2)*r(2) + alpha(c, 3)*r(3)
         l(c) = alpha(1, c)*r(1) + alpha(2, c)*r(2) + alpha(3, c)*r(3)
      end do
      do b = 1, 3
         do c = 1, 3
            v(c, b) = (q(c, 1, b) + q(1, c, b))*r(1) + (q(c, 2, b) + q(2, c, b))*r(2) + (q(c, 3, b) + q(3, c, b))*r(3)
         end do
         trace(b) = q(1, 1, b) + q(2, 2, b) + q(3, 3, b)
         h(b) = 7.5_dp*(r(1)*v(1, b) + r(2)*v(2, b) + r(3)*v(3, b)) - 3.0_dp*r2*trace(b)
      end do
      rar = 0.0_dp
      eta = 0.0_dp
      hl = 0.0_dp
      py = 0.0_dp
      av = 0.0_dp
      trace_r = 0.0_dp
      trace_l = 0.0_dp
      do c = 1, 3
         y(c) = v(c, 1)*r(1) + v(c, 2)*r(2) + v(c, 3)*r(3)
         rar = rar + r(c)*p(c)
         eta = eta + r(c)*h(c)
         hl = hl + h(c)*l(c)
         py = py + p(c)*y(c)
         av = av + alpha(1, c)*v(1, c) + alpha(2, c)*v(2, c) + alpha(3, c)*v(3, c)
         trace_r = trace_r + trace(c)*r(c)
         trace_l = trace_l + trace(c)*l(c)
      end do
      f = 3.0_dp*rar*eta - r2*hl - 9.0_dp*r2*py + 3.0_dp*r2*r2*av

      do k = 1, 3
         ! d eta, d hl, d py and d av along k
         x1 = h(k) + 15.0_dp*y(k) - 6.0_dp*r(k)*trace_r
         x2 = 15.0_dp*(v(k, 1)*l(1) + v(k, 2)*l(2) + v(k, 3)*l(3)) - 6.0_dp*r(k)*trace_l &
              + alpha(k, 1)*h(1) + alpha(k, 2)*h(2) + alpha(k, 3)*h(3)
         x3 = alpha(1, k)*y(1) + alpha(2, k)*y(2) + alpha(3, k)*y(3) + p(1)*v(1, k) + p(2)*v(2, k) + p(3)*v(3, k)
         x4 = 0.0_dp
         do b = 1, 3
            qp = 0.0_dp
            qa = 0.0_dp
            do c = 1, 3
               qp = qp + (q(k, c, b) + q(c, k, b))*p(c)
               qa = qa + (q(k, c, b) + q(c, k, b))*alpha(c, b)
            end do
            x3 = x3 + r(b)*qp
            x4 = x4 + qa
         end do
         slope(k) = 3.0_dp*((p(k) + l(k))*eta + rar*x1) - 2.0_dp*r(k)*hl - r2*x2 - 18.0_dp*r(k)*py - 9.0_dp*r2*x3 &
                    + 12.0_dp*r2*r(k)*av + 3.0_dp*r2*r2*x4
      end do

      ! s = dF/d alpha; m(u, v): one index of alpha read at v where s has u
      do b = 1, 3
         do c = 1, 3
            s(c, b) = 3.0_dp*eta*r(c)*r(b) - r2*r(c)*h(b) - 9.0_dp*r2*y(c)*r(b) + 3.0_dp*r2*r2*v(c, b)
         end do
      end do
      do b = 1, 3
         do c = 1, 3
            m(c, b) = s(c, 1)*alpha(b, 1) + s(c, 2)*alpha(b, 2) + s(c, 3)*alpha(b, 3) &
                      + s(1, c)*alpha(1, b) + s(2, c)*alpha(2, b) + s(3, c)*alpha(3, b)
         end do
      end do
      turn(1) = m(3, 2) - m(2, 3)
      turn(2) = m(1, 3) - m(3, 1)
      turn(3) = m(2, 1) - m(1, 2)
   end subroutine cross_term

   pure subroutine damping_slopes(s, f, df)
      !! F_n - 1 of `trc_efp_pair` and its derivative with respect to the overlap, for n = 6, 7, 8. With x = sqrt(-2 ln|S|)
      !! and P_n the sum up to x^n/n!, F_n - 1 = -S^2 P_n and its derivative is S (P_(n-1)/x - 2 P_n).
      !$acc routine seq
      real(dp), intent(in) :: s
      real(dp), intent(out) :: f(E_DISP6:E_DISP8), df(E_DISP6:E_DISP8)
      real(dp) :: x, term, total, before
      integer :: k, c
      x = sqrt(-2.0_dp*log(min(1.0_dp, abs(s))))
      term = 1.0_dp
      total = 1.0_dp
      do k = 1, 8
         before = total
         term = term*x/real(k, dp)
         total = total + term
         if (k < 6) cycle
         c = E_DISP6 + k - 6
         f(c) = -s*s*total
         df(c) = -2.0_dp*s*total
         if (x > 0.0_dp) df(c) = df(c) + s*before/x
      end do
   end subroutine damping_slopes

   ! --------------------------------------------------------------------------- exchange repulsion and the damping

   subroutine efp_pair_grad_overlap(system, block, damped, origin, slopes)
      !! The weights W_S_REPULSION, W_T_REPULSION and W_S_DISPERSION of a block, and the slopes at A's centroids and nuclei
      type(trc_efp_system_t), intent(in) :: system
      type(efp_pair_block_t), intent(in) :: block
      logical, intent(in) :: damped
         !! Whether there is a dispersion
      real(dp), intent(in), contiguous :: origin(:, :)
      type(efp_pair_slopes_t), intent(inout) :: slopes
      integer, allocatable :: before(:)
      integer :: g, n
      allocate (before(block%n_groups))
      n = 0
      do g = 1, block%n_groups
         before(g) = n
         associate (pair => block%pair(:, int(block%group(GROUP_FIRST, g)) + 1))
            n = n + group_pairs(block, g)*system%fragment(FR_NLMO, pair(1))*system%fragment(FR_NLMO, pair(2))
         end associate
      end do
      call overlap_launch(n, damped, system%has_dipquad, system%has_quadquad, block%n_groups, before, block%group, &
                          slopes%layout, block%n_pairs, block%pair, system%n_fragments, system%fragment, origin, &
                          system%n_types, system%type_row, size(system%fock), system%fock, system%n_points, system%points, &
                          system%n_lmo, system%lmo, system%dynamic, size(block%mo, kind=int64), block%mo, &
                          size(slopes%weight, kind=int64), slopes%weight, slopes%feel)
   end subroutine efp_pair_grad_overlap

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

   subroutine overlap_launch(n_task, damped, with_e7, with_e8, n_groups, before, group, layout, n_pairs, pair, n_fragments, &
                             fragment, origin, n_types, type_row, n_fock, fock, n_points, points, n_lmo, lmo, dynamic, n_mo, &
                             mo, n_weight, weight, feel)
      integer, intent(in) :: n_task, n_groups, n_pairs, n_fragments, n_types, n_fock, n_points, n_lmo
      logical, intent(in) :: damped, with_e7, with_e8
      integer(int64), intent(in) :: n_mo, n_weight
      integer(int64), intent(in) :: group(N_GROUP, n_groups), layout(N_LAYOUT, n_groups)
      integer, intent(in) :: before(n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments), type_row(N_TY, n_types)
      real(dp), intent(in) :: origin(3, n_fragments), fock(n_fock), points(N_PT, n_points), lmo(N_OP, n_lmo)
      real(dp), intent(in) :: dynamic(N_DY, CASIMIR_N, n_lmo), mo(n_mo)
      real(dp), intent(inout) :: weight(n_weight), feel(N_FEEL, N_PULL, 2, n_pairs)
      real(dp) :: node(CASIMIR_N), casimir(CASIMIR_N)
      integer :: t
      call casimir_nodes(CASIMIR_N, node, casimir)
      !$acc enter data copyin(before, casimir, origin)
      do concurrent(t=1:n_task)
         call overlap_item(TRC_DC_INDEX(t), damped, with_e7, with_e8, n_groups, before, group, layout, n_pairs, pair, &
                           n_fragments, fragment, origin, n_types, type_row, n_fock, fock, n_points, points, n_lmo, lmo, &
                           dynamic, casimir, n_mo, mo, n_weight, weight, feel)
      end do
      !$acc exit data delete(before, casimir, origin)
   end subroutine overlap_launch

   pure subroutine overlap_item(t, damped, with_e7, with_e8, n_groups, before, group, layout, n_pairs, pair, n_fragments, &
                                fragment, origin, n_types, type_row, n_fock, fock, n_points, points, n_lmo, lmo, dynamic, &
                                casimir, n_mo, mo, n_weight, weight, feel)
      !! One orbital pair of one fragment pair: `overlap_terms_item` of `trc_efp_pair`, differentiated
      !$acc routine seq
      integer, intent(in) :: t, n_groups, n_pairs, n_fragments, n_types, n_fock, n_points, n_lmo
      logical, intent(in) :: damped, with_e7, with_e8
      integer(int64), intent(in) :: n_mo, n_weight
      integer(int64), intent(in) :: group(N_GROUP, n_groups), layout(N_LAYOUT, n_groups)
      integer, intent(in) :: before(n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments), type_row(N_TY, n_types)
      real(dp), intent(in) :: origin(3, n_fragments), fock(n_fock), points(N_PT, n_points), lmo(N_OP, n_lmo)
      real(dp), intent(in) :: dynamic(N_DY, CASIMIR_N, n_lmo), casimir(CASIMIR_N), mo(n_mo)
      real(dp), intent(inout) :: weight(n_weight), feel(N_FEEL, N_PULL, 2, n_pairs)
      real(dp), parameter :: LOG_FACTOR = -4.0_dp*sqrt(2.0_dp/PI)
      real(dp) :: s, r, fs, vb, va, w, root, radial
      real(dp) :: gb(3), ga(3), slope(3), turn_a(3), turn_b(3), mine(N_FEEL, PULL_REPULSION:PULL_DISPERSION)
      real(dp) :: f(E_DISP6:E_DISP8), df(E_DISP6:E_DISP8), e(E_DISP6:E_DISP8)
      integer(int64) :: s_at, at
      integer :: g, task, q, fa, fb, na, nb, i, j, k, c, ia, jb, fock_a, fock_b, element

      call find_group(t, n_groups, before, g)
      task = t - 1 - before(g)
      fa = pair(1, int(group(GROUP_FIRST, g)) + 1)
      fb = pair(2, int(group(GROUP_FIRST, g)) + 1)
      na = fragment(FR_NLMO, fa)
      nb = fragment(FR_NLMO, fb)
      i = mod(task, na)
      task = task/na
      j = mod(task, nb)
      k = task/nb
      q = int(group(GROUP_FIRST, g)) + k + 1
      fa = pair(1, q)
      fb = pair(2, q)
      ia = fragment(FR_LMO, fa) + i + 1
      jb = fragment(FR_LMO, fb) + j + 1
      element = j*na + i + 1
      s_at = group(GROUP_MO + MO_S, g) + k*group(GROUP_STRIDE, g)
      s = mo(s_at + element)
      fs = -2.0_dp*mo(group(GROUP_MO + MO_T, g) + k*group(GROUP_STRIDE, g) + element)
      at = k*layout(LAYOUT_STRIDE, g) + element

      fock_a = type_row(TY_FOCK, fragment(FR_TYPE, fa))
      fock_b = type_row(TY_FOCK, fragment(FR_TYPE, fb))
      do c = 1, na
         fs = fs + (fock(fock_a + i*na + c) + fock(fock_a + (c - 1)*na + i + 1))*mo(s_at + int(j, int64)*na + c)
      end do
      do c = 1, nb
         fs = fs + (fock(fock_b + j*nb + c) + fock(fock_b + (c - 1)*nb + j + 1))*mo(s_at + int(c - 1, int64)*na + i + 1)
      end do
      call potential_slope(lmo(OP_X, ia), fb, n_fragments, fragment, n_points, points, n_lmo, lmo, vb, gb)
      call potential_slope(lmo(OP_X, jb), fa, n_fragments, fragment, n_points, points, n_lmo, lmo, va, ga)
      do c = 1, 3
         slope(c) = lmo(OP_X - 1 + c, ia) - lmo(OP_X - 1 + c, jb)
      end do
      r = sqrt(slope(1)**2 + slope(2)**2 + slope(3)**2)

      ! -2 S (F S + S F - 2 T) + 2 S^2 (V^B_i + V^A_j - 1/R) - 4 sqrt(2/pi) S^2 sqrt(-ln|S|)/R
      w = -2.0_dp*fs + 4.0_dp*s*(va + vb - 1.0_dp/r)
      radial = 2.0_dp*s*s
      if (abs(s) > LOG_MIN_OVERLAP) then
         root = sqrt(-log(min(1.0_dp, abs(s))))
         w = w + LOG_FACTOR*2.0_dp*s*root/r
         if (root > 0.0_dp) w = w - LOG_FACTOR*0.5_dp*s/(root*r)
         radial = radial - LOG_FACTOR*s*s*root
      end if
      weight(layout(LAYOUT_W + W_S_REPULSION, g) + at) = w
      weight(layout(LAYOUT_W + W_T_REPULSION, g) + at) = 4.0_dp*s
      do k = PULL_REPULSION, PULL_DISPERSION
         do c = 1, N_FEEL
            mine(c, k) = 0.0_dp
         end do
      end do
      ! A carries centroid i, and the sources of V^A, whose slopes are all along lines through centroid j: together they
      ! are minus the slope of V^A, acting there.
      do c = 1, 3
         slope(c) = 2.0_dp*s*s*gb(c) + radial*slope(c)/r**3
         ga(c) = -2.0_dp*s*s*ga(c)
         mine(c, PULL_REPULSION) = slope(c) + ga(c)
      end do
      call add_arm(lmo(OP_X, ia), origin(1, fa), slope, mine(4, PULL_REPULSION))
      call add_arm(lmo(OP_X, jb), origin(1, fa), ga, mine(4, PULL_REPULSION))

      w = 0.0_dp
      if (damped .and. abs(s) > DAMPING_MIN_OVERLAP) then
         call damping_slopes(s, f, df)
         if (.not. with_e7) then
            f(E_DISP7) = 0.0_dp
            df(E_DISP7) = 0.0_dp
         end if
         if (.not. with_e8) then
            f(E_DISP8) = 0.0_dp
            df(E_DISP8) = 0.0_dp
         end if
         call undamped_slopes(lmo(OP_CENTRE, ia), lmo(OP_CENTRE, jb), dynamic(1, 1, ia), dynamic(1, 1, jb), casimir, f, e, &
                              slope, turn_a, turn_b)
         do k = E_DISP6, E_DISP8
            w = w + df(k)*e(k)
         end do
         do c = 1, 3
            mine(c, PULL_DISPERSION) = slope(c)
            mine(3 + c, PULL_DISPERSION) = turn_a(c)
         end do
         call add_arm(lmo(OP_CENTRE, ia), origin(1, fa), slope, mine(4, PULL_DISPERSION))
      end if
      weight(layout(LAYOUT_W + W_S_DISPERSION, g) + at) = w
      do k = PULL_REPULSION, PULL_DISPERSION
         do c = 1, N_FEEL
            !$acc atomic update
            feel(c, k, 1, q) = feel(c, k, 1, q) + mine(c, k)
         end do
      end do
   end subroutine overlap_item

   pure subroutine potential_slope(at, f, n_fragments, fragment, n_points, points, n_lmo, lmo, v, slope)
      !! `fragment_potential` of `trc_efp_pair` and its slope with respect to `at`
      !$acc routine seq
      integer, intent(in) :: f, n_fragments, n_points, n_lmo
      real(dp), intent(in) :: at(3), points(N_PT, n_points), lmo(N_OP, n_lmo)
      integer, intent(in) :: fragment(N_FR, n_fragments)
      real(dp), intent(out) :: v
      real(dp), intent(out) :: slope(3)
      integer :: k
      v = 0.0_dp
      slope(1) = 0.0_dp
      slope(2) = 0.0_dp
      slope(3) = 0.0_dp
      do k = fragment(FR_POINT, f) + 1, fragment(FR_POINT, f) + fragment(FR_NPOINT, f)
         call add_charge(at, points(PT_X, k), -points(PT_VALENCE, k), v, slope)
      end do
      do k = fragment(FR_LMO, f) + 1, fragment(FR_LMO, f) + fragment(FR_NLMO, f)
         call add_charge(at, lmo(OP_X, k), 2.0_dp, v, slope)
      end do
   end subroutine potential_slope

   pure subroutine add_charge(at, from, charge, v, slope)
      !$acc routine seq
      real(dp), intent(in) :: charge
      real(dp), intent(in) :: at(3), from(3)
      real(dp), intent(inout) :: v
      real(dp), intent(inout) :: slope(3)
      real(dp) :: x, y, z, i1, i3
      x = at(1) - from(1)
      y = at(2) - from(2)
      z = at(3) - from(3)
      i1 = 1.0_dp/sqrt(x*x + y*y + z*z)
      i3 = charge*i1*i1*i1
      v = v + charge*i1
      slope(1) = slope(1) - i3*x
      slope(2) = slope(2) - i3*y
      slope(3) = slope(3) - i3*z
   end subroutine add_charge

   ! ------------------------------------------------------------------------------------------------ charge transfer

   subroutine efp_pair_grad_transfer(system, block, own, own_group, slopes)
      !! The weights of the charge transfer of a block, both ways
      !!
      !! In the notation of `efp_pair_transfer`, with C = V_in~, L_in = sum_j S_ij T_n~j, N_n the norm of n~ and
      !! D = N_n (e_i - T_nn), the energy is 2 sum_in C (C + L)/D. The first launch makes dE/dC = 2 (2 C + L)/D,
      !! dE/dL = 2 C/D, dE/dN, T_n~j and X_jn = sum_i S_ij dE/dL_in; the second the weights they add up to:
      !!
      !!     dE/dV_in = dE/dC_in                      dE/dV_im = -sum_n dE/dC_in S_mn
      !!     dE/dT_mj = -sum_n S_mn X_jn              dE/dS_ij = sum_n dE/dL_in T_n~j
      !!     dE/dS_mn = -sum_i V_im dE/dC_in - sum_j T_mj X_jn - 2 S_mn dE/dN_n
      type(trc_efp_system_t), intent(in) :: system
      type(efp_pair_block_t), intent(in) :: block
      type(efp_pair_block_t), intent(in) :: own
         !! As for `efp_pair_transfer`, and
      integer, intent(in) :: own_group(:)
      type(efp_pair_slopes_t), intent(inout) :: slopes
      integer, allocatable :: before(:), before_sum(:)
      integer(int64), allocatable :: own_at(:)
      integer :: g, n, m, pairs, t, side, kind
      integer :: nocc(2), nmo(2)

      allocate (before(2*block%n_groups), before_sum(N_KIND*block%n_groups), own_at(system%n_types))
      do t = 1, system%n_types
         own_at(t) = 0
         if (own_group(t) > 0) own_at(t) = own%group(GROUP_MO + MO_T_SELF, own_group(t))
      end do
      n = 0
      m = 0
      do g = 1, block%n_groups
         pairs = group_pairs(block, g)
         nocc = system%fragment(FR_NOCC, block%pair(:, int(block%group(GROUP_FIRST, g)) + 1))
         nmo = system%fragment(FR_NMO, block%pair(:, int(block%group(GROUP_FIRST, g)) + 1))
         do side = 1, 2
            before(2*(g - 1) + side) = n
            n = n + pairs*(nmo(3 - side) - nocc(3 - side))
         end do
         do kind = 1, N_KIND
            before_sum(N_KIND*(g - 1) + kind) = m
            select case (kind)
            case (1, 2)
               m = m + pairs*nocc(kind)*nmo(kind)
            case (3, 4)
               m = m + pairs*nmo(kind - 2)*nocc(5 - kind)
            case default
               m = m + pairs*nmo(1)*nmo(2)
            end select
         end do
      end do
      call virtual_launch(n, block%n_groups, before, block%group, slopes%layout, block%n_pairs, block%pair, &
                          system%n_fragments, system%fragment, system%n_types, system%type_row, own_at, size(system%energy), &
                          system%energy, size(own%mo, kind=int64), own%mo, size(block%mo, kind=int64), block%mo, &
                          size(slopes%weight, kind=int64), slopes%weight)
      call sum_launch(m, block%n_groups, before_sum, block%group, slopes%layout, block%n_pairs, block%pair, &
                      system%n_fragments, system%fragment, size(block%mo, kind=int64), block%mo, &
                      size(slopes%weight, kind=int64), slopes%weight)
   end subroutine efp_pair_grad_transfer

   pure subroutine direction(side, k, nocc_d, nmo_d, nocc_a, nmo_a, group, layout, at)
      !! Where donor `side`'s matrices are for pair k (from zero) of a group. The integrals are stored (A, B).
      !$acc routine seq
      integer, intent(in) :: side, k, nocc_d, nmo_d, nocc_a, nmo_a
      integer(int64), intent(in) :: group(N_GROUP), layout(N_LAYOUT)
      integer(int64), intent(out) :: at(N_AD)
      integer(int64) :: mo, w
      mo = k*group(GROUP_STRIDE)
      w = k*layout(LAYOUT_STRIDE)
      at(AD_S) = group(GROUP_MO + MO_S_ALL) + mo + 1
      if (side == 1) then
         at(AD_S_D) = 1
         at(AD_S_A) = nmo_d
         at(AD_T) = group(GROUP_MO + MO_T_ALL_OCC) + mo + 1
         at(AD_T_D) = 1
         at(AD_T_A) = nmo_d
         at(AD_V) = group(GROUP_MO + MO_VB_AB) + mo + 1
         at(AD_V_D) = 1
         at(AD_V_A) = nocc_d
         at(AD_W) = group(GROUP_MO + MO_VB_AA) + mo + 1
      else
         at(AD_S_D) = nmo_a
         at(AD_S_A) = 1
         at(AD_T) = group(GROUP_MO + MO_T_OCC_ALL) + mo + 1
         at(AD_T_D) = nocc_a
         at(AD_T_A) = 1
         at(AD_V) = group(GROUP_MO + MO_VA_AB) + mo + 1
         at(AD_V_D) = nmo_a - nocc_a
         at(AD_V_A) = 1
         at(AD_W) = group(GROUP_MO + MO_VA_BB) + mo + 1
      end if
      at(AD_K) = layout(LAYOUT_W + W_V_DC + side) + w + 1
      at(AD_L) = layout(LAYOUT_W + W_KINETIC + side) + w + 1
      at(AD_TN) = layout(LAYOUT_W + W_T_VIRTUAL + side) + w + 1
      at(AD_X) = layout(LAYOUT_W + W_X + side) + w + 1
      at(AD_NORM) = layout(LAYOUT_W + W_NORM + side) + w + 1
   end subroutine direction

   subroutine virtual_launch(n_task, n_groups, before, group, layout, n_pairs, pair, n_fragments, fragment, n_types, &
                             type_row, own_at, n_energy, energy, n_own, own, n_mo, mo, n_weight, weight)
      integer, intent(in) :: n_task, n_groups, n_pairs, n_fragments, n_types, n_energy
      integer(int64), intent(in) :: n_own, n_mo, n_weight
      integer(int64), intent(in) :: group(N_GROUP, n_groups), layout(N_LAYOUT, n_groups), own_at(n_types)
      integer, intent(in) :: before(2*n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments), type_row(N_TY, n_types)
      real(dp), intent(in) :: energy(n_energy), own(n_own), mo(n_mo)
      real(dp), intent(inout) :: weight(n_weight)
      integer :: t
      !$acc enter data copyin(before, own_at)
      do concurrent(t=1:n_task)
         call virtual_item(TRC_DC_INDEX(t), n_groups, before, group, layout, n_pairs, pair, n_fragments, fragment, n_types, &
                           type_row, own_at, n_energy, energy, n_own, own, n_mo, mo, n_weight, weight)
      end do
      !$acc exit data delete(before, own_at)
   end subroutine virtual_launch

   pure subroutine virtual_item(t, n_groups, before, group, layout, n_pairs, pair, n_fragments, fragment, n_types, type_row, &
                                own_at, n_energy, energy, n_own, own, n_mo, mo, n_weight, weight)
      !! One virtual orbital n of the acceptor, with all occupied ones: column n of each of the five intermediates
      !$acc routine seq
      integer, intent(in) :: t, n_groups, n_pairs, n_fragments, n_types, n_energy
      integer(int64), intent(in) :: n_own, n_mo, n_weight
      integer(int64), intent(in) :: group(N_GROUP, n_groups), layout(N_LAYOUT, n_groups), own_at(n_types)
      integer, intent(in) :: before(2*n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments), type_row(N_TY, n_types)
      real(dp), intent(in) :: energy(n_energy), own(n_own), mo(n_mo)
      real(dp), intent(inout) :: weight(n_weight)
      real(dp) :: norm, norm_bar, coupling, kinetic, value, d, level
      integer(int64) :: self, s_n
      integer(int64) :: at(N_AD)
      integer :: g, side, task, k, donor, acceptor, nocc_d, nocc_a, nmo_d, nmo_a, n, m, i, j, occupied

      call find_group(t, 2*n_groups, before, g)
      task = t - 1 - before(g)
      side = 2 - mod(g, 2)
      g = (g + 1)/2
      donor = pair(side, int(group(GROUP_FIRST, g)) + 1)
      acceptor = pair(3 - side, int(group(GROUP_FIRST, g)) + 1)
      nocc_d = fragment(FR_NOCC, donor)
      nocc_a = fragment(FR_NOCC, acceptor)
      nmo_d = fragment(FR_NMO, donor)
      nmo_a = fragment(FR_NMO, acceptor)
      n = mod(task, nmo_a - nocc_a)
      k = task/(nmo_a - nocc_a)
      call direction(side, k, nocc_d, nmo_d, nocc_a, nmo_a, group(1, g), layout(1, g), at)
      self = own_at(fragment(FR_TYPE, acceptor)) + 1 + nocc_a + n
      occupied = type_row(TY_ENERGY, fragment(FR_TYPE, donor))
      s_n = at(AD_S) + (nocc_a + n)*at(AD_S_A)

      norm = 1.0_dp
      do m = 0, nmo_d - 1
         norm = norm - mo(s_n + m*at(AD_S_D))**2
      end do
      do j = 0, nocc_a - 1
         value = own(self + int(j, int64)*nmo_a)
         do m = 0, nmo_d - 1
            value = value - mo(s_n + m*at(AD_S_D))*mo(at(AD_T) + m*at(AD_T_D) + j*at(AD_T_A))
         end do
         weight(at(AD_TN) + int(n, int64)*nocc_a + j) = value
      end do
      norm_bar = 0.0_dp
      do i = 0, nocc_d - 1
         coupling = mo(at(AD_V) + i*at(AD_V_D) + n*at(AD_V_A))
         do m = 0, nmo_d - 1
            coupling = coupling - mo(at(AD_W) + i + int(m, int64)*nocc_d)*mo(s_n + m*at(AD_S_D))
         end do
         kinetic = 0.0_dp
         do j = 0, nocc_a - 1
            kinetic = kinetic + mo(at(AD_S) + i*at(AD_S_D) + j*at(AD_S_A))*weight(at(AD_TN) + int(n, int64)*nocc_a + j)
         end do
         level = energy(occupied + i + 1) - own(self + int(nocc_a + n, int64)*nmo_a)
         d = norm*level
         weight(at(AD_K) + int(n, int64)*nocc_d + i) = 2.0_dp*(2.0_dp*coupling + kinetic)/d
         weight(at(AD_L) + int(n, int64)*nocc_d + i) = 2.0_dp*coupling/d
         norm_bar = norm_bar - 2.0_dp*coupling*(coupling + kinetic)/(d*norm)
      end do
      weight(at(AD_NORM) + n) = norm_bar
      do j = 0, nocc_a - 1
         value = 0.0_dp
         do i = 0, nocc_d - 1
            value = value + mo(at(AD_S) + i*at(AD_S_D) + j*at(AD_S_A))*weight(at(AD_L) + int(n, int64)*nocc_d + i)
         end do
         weight(at(AD_X) + int(n, int64)*nocc_a + j) = value
      end do
   end subroutine virtual_item

   subroutine sum_launch(n_task, n_groups, before, group, layout, n_pairs, pair, n_fragments, fragment, n_mo, mo, n_weight, &
                         weight)
      integer, intent(in) :: n_task, n_groups, n_pairs, n_fragments
      integer(int64), intent(in) :: n_mo, n_weight
      integer(int64), intent(in) :: group(N_GROUP, n_groups), layout(N_LAYOUT, n_groups)
      integer, intent(in) :: before(N_KIND*n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments)
      real(dp), intent(in) :: mo(n_mo)
      real(dp), intent(inout) :: weight(n_weight)
      integer :: t
      !$acc enter data copyin(before)
      do concurrent(t=1:n_task)
         call sum_item(TRC_DC_INDEX(t), n_groups, before, group, layout, n_pairs, pair, n_fragments, fragment, n_mo, mo, &
                       n_weight, weight)
      end do
      !$acc exit data delete(before)
   end subroutine sum_launch

   pure subroutine sum_item(t, n_groups, before, group, layout, n_pairs, pair, n_fragments, fragment, n_mo, mo, n_weight, &
                            weight)
      !! One element of a weight. Those for S take both directions, the others one.
      !$acc routine seq
      integer, intent(in) :: t, n_groups, n_pairs, n_fragments
      integer(int64), intent(in) :: n_mo, n_weight
      integer(int64), intent(in) :: group(N_GROUP, n_groups), layout(N_LAYOUT, n_groups)
      integer, intent(in) :: before(N_KIND*n_groups), pair(2, n_pairs), fragment(N_FR, n_fragments)
      real(dp), intent(in) :: mo(n_mo)
      real(dp), intent(inout) :: weight(n_weight)
      real(dp) :: value
      integer(int64) :: out, s_m
      integer(int64) :: at(N_AD)
      integer :: g, kind, side, task, k, first, i, j, m, n, nvir
      integer :: nocc(2), nmo(2), donor(2)

      call find_group(t, N_KIND*n_groups, before, g)
      task = t - 1 - before(g)
      kind = mod(g - 1, N_KIND) + 1
      g = (g - 1)/N_KIND + 1
      first = int(group(GROUP_FIRST, g)) + 1
      do side = 1, 2
         nocc(side) = fragment(FR_NOCC, pair(side, first))
         nmo(side) = fragment(FR_NMO, pair(side, first))
      end do
      value = 0.0_dp
      if (kind <= 2) then
         side = kind
         i = mod(task, nocc(side))
         task = task/nocc(side)
         m = mod(task, nmo(side))
         k = task/nmo(side)
         call direction(side, k, nocc(side), nmo(side), nocc(3 - side), nmo(3 - side), group(1, g), layout(1, g), at)
         nvir = nmo(3 - side) - nocc(3 - side)
         s_m = at(AD_S) + m*at(AD_S_D) + nocc(3 - side)*at(AD_S_A)
         do n = 0, nvir - 1
            value = value - weight(at(AD_K) + int(n, int64)*nocc(side) + i)*mo(s_m + n*at(AD_S_A))
         end do
         out = layout(LAYOUT_W + W_V_DD + side, g) + int(m, int64)*nocc(side) + i
      else if (kind <= 4) then
         side = kind - 2
         m = mod(task, nmo(side))
         task = task/nmo(side)
         j = mod(task, nocc(3 - side))
         k = task/nocc(3 - side)
         call direction(side, k, nocc(side), nmo(side), nocc(3 - side), nmo(3 - side), group(1, g), layout(1, g), at)
         nvir = nmo(3 - side) - nocc(3 - side)
         s_m = at(AD_S) + m*at(AD_S_D) + nocc(3 - side)*at(AD_S_A)
         do n = 0, nvir - 1
            value = value - mo(s_m + n*at(AD_S_A))*weight(at(AD_X) + int(n, int64)*nocc(3 - side) + j)
         end do
         if (side == 1) then
            out = layout(LAYOUT_W + W_T_ALL_OCC, g) + int(j, int64)*nmo(1) + m
         else
            out = layout(LAYOUT_W + W_T_OCC_ALL, g) + int(m, int64)*nocc(1) + j
         end if
      else
         donor(1) = mod(task, nmo(1))
         task = task/nmo(1)
         donor(2) = mod(task, nmo(2))
         k = task/nmo(2)
         do side = 1, 2
            m = donor(side)
            n = donor(3 - side) - nocc(3 - side)
            nvir = nmo(3 - side) - nocc(3 - side)
            call direction(side, k, nocc(side), nmo(side), nocc(3 - side), nmo(3 - side), group(1, g), layout(1, g), at)
            if (n >= 0) then
               value = value - 2.0_dp*mo(at(AD_S) + m*at(AD_S_D) + (nocc(3 - side) + n)*at(AD_S_A))*weight(at(AD_NORM) + n)
               do i = 0, nocc(side) - 1
                  value = value - mo(at(AD_W) + i + int(m, int64)*nocc(side)) &
                          *weight(at(AD_K) + int(n, int64)*nocc(side) + i)
               end do
               do j = 0, nocc(3 - side) - 1
                  value = value - mo(at(AD_T) + m*at(AD_T_D) + j*at(AD_T_A)) &
                          *weight(at(AD_X) + int(n, int64)*nocc(3 - side) + j)
               end do
            else if (m < nocc(side)) then
               j = donor(3 - side)
               do n = 0, nvir - 1
                  value = value + weight(at(AD_L) + int(n, int64)*nocc(side) + m) &
                          *weight(at(AD_TN) + int(n, int64)*nocc(3 - side) + j)
               end do
            end if
         end do
         out = layout(LAYOUT_W + W_S_TRANSFER, g) + int(donor(2), int64)*nmo(1) + donor(1)
      end if
      weight(out + k*layout(LAYOUT_STRIDE, g) + 1) = value
   end subroutine sum_item

end module trc_efp_pair_grad
