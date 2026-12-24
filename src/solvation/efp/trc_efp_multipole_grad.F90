!
! What the electrostatic and polarisation energies of placed fragments exert on the points that carry them.
!
! The derivatives of the multipole terms and the second set of induced dipoles are metalquicha's
! (mqc_czt_efp_multipole_gradient, MIT).
#include "inc/trc_dc_index.inc"

module trc_efp_multipole_grad
   !! dE/dx and dE/dw at every multipole point and every polarisable point, for the two terms of `trc_efp_multipole`.
   !!
   !! **One kernel.** A target point feels a run of `tile` source points on other fragments. Every pair is computed from both
   !! ends, so an item writes to its own target only. The induced dipoles are points as well, with nothing but a dipole, and
   !! the polarisation gradient is four launches of the same kernel.
   !!
   !! **Polarisation.** With F the static field, T the dipole tensor and A the polarisabilities, E = -1/2 mu.F and
   !! mu = A (F + T mu). A is not symmetric, so E is not stationary in mu, and a second set nu = A^T (F + T nu) is needed:
   !!
   !!     dE = -1/2 [ (mu + nu).dF + nu.dT mu + (F + T nu).dA (F + T mu) ]
   !!
   !! The first two parts are interactions of dipoles held fixed. The last, A turning with its fragment, is the torque of
   !! those same interactions on the dipoles, so the kernel's own torque has it.
   !!
   !! The kernel turns a point's moments in place; `arm_launch` adds the arm of its slope, and `collect` sums by fragment.
   use pic_types, only: dp
   use trc_efp_multipole, only: efp_multipole_tile
   use trc_efp_potential, only: N_QUADRUPOLE, N_OCTUPOLE
   use trc_efp_system, only: trc_efp_system_t, N_PT, N_OP, PT_X, PT_Q, PT_QE, PT_QN, PT_ALPHA, PT_D, PT_QUAD, PT_OCT, OP_X
   implicit none
   private

   public :: efp_multipole_grad_electrostatics
   public :: efp_multipole_grad_polarization
   public :: N_FEEL

   integer, parameter :: N_FEEL = 6
      !! dE/dx, dE/dw
   real(dp), parameter :: CLOSE_EXPONENTS = 1.0e-5_dp, LARGEST_DAMPING = 2.0_dp
      !! As in `trc_efp_multipole`

contains

   subroutine efp_multipole_grad_electrostatics(system, origin, gradient)
      !! Adds to `gradient`, (N_FEEL, fragments): a shift, and a turn about `origin`, (3, fragments)
      type(trc_efp_system_t), intent(in) :: system
      real(dp), intent(in), contiguous :: origin(:, :)
      real(dp), intent(inout) :: gradient(:, :)
      real(dp), allocatable :: feel(:, :)
      integer :: n
      n = system%n_points
      allocate (feel(N_FEEL, n), source=0.0_dp)
      !$acc enter data copyin(feel)
      call feel_launch(1.0_dp, 0.0_dp, system%has_screen, n, system%points, system%point_owner, n, system%points, &
                       system%point_owner, feel)
      call arm_launch(n, N_PT, system%points, system%point_owner, system%n_fragments, origin, feel)
      !$acc update self(feel)
      !$acc exit data delete(feel)
      call collect(n, system%point_owner, feel, gradient)
   end subroutine efp_multipole_grad_electrostatics

   subroutine efp_multipole_grad_polarization(system, damping, mu, nu, origin, gradient)
      !! `mu` and `nu`, (3, n_lmo), are the converged dipoles of A and of its transpose, on the device
      type(trc_efp_system_t), intent(in) :: system
      real(dp), intent(in) :: damping
      real(dp), intent(in), contiguous :: mu(:, :), nu(:, :)
      real(dp), intent(in), contiguous :: origin(:, :)
      real(dp), intent(inout) :: gradient(:, :)
      real(dp), allocatable :: feel(:, :), feel_lmo(:, :), of_mu(:, :), of_nu(:, :), of_both(:, :)
      integer :: n, m
      n = system%n_points
      m = system%n_lmo
      allocate (feel(N_FEEL, n), feel_lmo(N_FEEL, m), source=0.0_dp)
      allocate (of_mu(N_PT, m), of_nu(N_PT, m), of_both(N_PT, m))
      !$acc enter data copyin(feel, feel_lmo) create(of_mu, of_nu, of_both)
      call dipole_points(m, system%lmo, 1.0_dp, mu, 0.0_dp, nu, of_mu)
      call dipole_points(m, system%lmo, 0.0_dp, mu, 1.0_dp, nu, of_nu)
      call dipole_points(m, system%lmo, 1.0_dp, mu, 1.0_dp, nu, of_both)
      call feel_launch(0.5_dp, damping, .false., n, system%points, system%point_owner, m, of_both, system%lmo_owner, feel)
      call feel_launch(0.5_dp, damping, .false., m, of_both, system%lmo_owner, n, system%points, system%point_owner, &
                       feel_lmo)
      call feel_launch(0.5_dp, damping, .false., m, of_nu, system%lmo_owner, m, of_mu, system%lmo_owner, feel_lmo)
      call feel_launch(0.5_dp, damping, .false., m, of_mu, system%lmo_owner, m, of_nu, system%lmo_owner, feel_lmo)
      call arm_launch(n, N_PT, system%points, system%point_owner, system%n_fragments, origin, feel)
      call arm_launch(m, N_OP, system%lmo, system%lmo_owner, system%n_fragments, origin, feel_lmo)
      !$acc update self(feel, feel_lmo)
      !$acc exit data delete(feel, feel_lmo, of_mu, of_nu, of_both)
      call collect(n, system%point_owner, feel, gradient)
      call collect(m, system%lmo_owner, feel_lmo, gradient)
   end subroutine efp_multipole_grad_polarization

   subroutine arm_launch(n, width, points, owner, n_fragments, origin, feel)
      !! Turning a fragment also moves its points: adds arm x slope to every point's turn. On the device, for the placed
      !! positions are there only.
      integer, intent(in) :: n, width, n_fragments
      real(dp), intent(in) :: points(width, n)
         !! A position in the first three rows (`PT_X` and `OP_X` are 1)
      integer, intent(in) :: owner(n)
      real(dp), intent(in) :: origin(3, n_fragments)
      real(dp), intent(inout) :: feel(N_FEEL, n)
      integer :: k
      !$acc enter data copyin(origin)
      do concurrent(k=1:n)
         call arm_item(TRC_DC_INDEX(k), n, width, points, owner, n_fragments, origin, feel)
      end do
      !$acc exit data delete(origin)
   end subroutine arm_launch

   pure subroutine arm_item(k, n, width, points, owner, n_fragments, origin, feel)
      !$acc routine seq
      integer, intent(in) :: k, n, width, n_fragments
      real(dp), intent(in) :: points(width, n)
      integer, intent(in) :: owner(n)
      real(dp), intent(in) :: origin(3, n_fragments)
      real(dp), intent(inout) :: feel(N_FEEL, n)
      real(dp) :: x, y, z
      x = points(1, k) - origin(1, owner(k))
      y = points(2, k) - origin(2, owner(k))
      z = points(3, k) - origin(3, owner(k))
      feel(4, k) = feel(4, k) + y*feel(3, k) - z*feel(2, k)
      feel(5, k) = feel(5, k) + z*feel(1, k) - x*feel(3, k)
      feel(6, k) = feel(6, k) + x*feel(2, k) - y*feel(1, k)
   end subroutine arm_item

   subroutine collect(n, owner, feel, gradient)
      !! The points' slopes and turns, as their fragments'. A few thousand additions: host.
      integer, intent(in) :: n
      integer, intent(in) :: owner(n)
      real(dp), intent(in) :: feel(N_FEEL, n)
      real(dp), intent(inout) :: gradient(:, :)
      integer :: k
      do k = 1, n
         gradient(:, owner(k)) = gradient(:, owner(k)) + feel(:, k)
      end do
   end subroutine collect

   subroutine dipole_points(n, lmo, x, mu, y, nu, points)
      !! x mu + y nu as expansion points
      integer, intent(in) :: n
      real(dp), intent(in) :: x, y
      real(dp), intent(in) :: lmo(N_OP, n), mu(3, n), nu(3, n)
      real(dp), intent(inout) :: points(N_PT, n)
      integer :: i, k
      do concurrent(i=1:n) local(k)
         do k = 1, N_PT
            points(k, i) = 0.0_dp
         end do
         do k = 1, 3
            points(PT_X - 1 + k, i) = lmo(OP_X - 1 + k, i)
            points(PT_D - 1 + k, i) = x*mu(k, i) + y*nu(k, i)
         end do
      end do
   end subroutine dipole_points

   subroutine feel_launch(scale, damping, screened, n, target, target_owner, m, source, source_owner, feel)
      real(dp), intent(in) :: scale, damping
      logical, intent(in) :: screened
      integer, intent(in) :: n, m
      real(dp), intent(in) :: target(N_PT, n), source(N_PT, m)
      integer, intent(in) :: target_owner(n), source_owner(m)
      real(dp), intent(inout) :: feel(N_FEEL, n)
      integer :: t, tile
      tile = efp_multipole_tile(n, m)
      do concurrent(t=1:n*((m + tile - 1)/tile))
         call feel_item(TRC_DC_INDEX(t), tile, scale, damping, screened, n, target, target_owner, m, source, source_owner, &
                        feel)
      end do
   end subroutine feel_launch

   pure subroutine feel_item(t, tile, scale, damping, screened, n, target, target_owner, m, source, source_owner, feel)
      !$acc routine seq
      integer, intent(in) :: t, tile, n, m
      real(dp), intent(in) :: scale, damping
      logical, intent(in) :: screened
      real(dp), intent(in) :: target(N_PT, n), source(N_PT, m)
      integer, intent(in) :: target_owner(n), source_owner(m)
      real(dp), intent(inout) :: feel(N_FEEL, n)
      real(dp) :: total(N_FEEL)
      integer :: a, b, c, first
      a = mod(t - 1, n) + 1
      first = ((t - 1)/n)*tile + 1
      do c = 1, N_FEEL
         total(c) = 0.0_dp
      end do
      do b = first, min(first + tile - 1, m)
         if (target_owner(a) == source_owner(b)) cycle
         ! In index order: of two nearly equal screening exponents the energy uses the first point's.
         call point_feel(target(1, a), source(1, b), screened, a < b, damping, total)
      end do
      do c = 1, N_FEEL
         !$acc atomic update
         feel(c, a) = feel(c, a) + scale*total(c)
      end do
   end subroutine feel_item

   pure subroutine point_feel(a, b, screened, a_first, damping, total)
      !! Adds dE/da and the turn of a's moments in place, for the energy of `trc_efp_multipole`'s `point_pair` times the
      !! induction damping
      !!
      !! The energy at a is its moments against the potential of b's, term by term p(r)/R^n with r = b - a, whose slope is
      !! dp/R^n - n p r/R^(n+2). A dipole d in the field g turns by d x g. A quadrupole Q against a matrix u v^T + v u^T
      !! turns by 2 (Q u x v + Q v x u).
      !$acc routine seq
      real(dp), intent(in) :: a(N_PT), b(N_PT)
      logical, intent(in) :: screened, a_first
      real(dp), intent(in) :: damping
      real(dp), intent(inout) :: total(N_FEEL)
      real(dp) :: r(3), s(3), g(3), v(3), w(3), qar(3), qbr(3), qav(3), qaqb(3), qbqa(3), qbda(3), qadb(3), oaa(3), obb(3), &
                  oat(3), obt(3)
      real(dp) :: r2, inv, inv2, inv3, inv5, inv7, inv9
      real(dp) :: ra, rb, dd, raar, rbbr, tra, trb, aqb, bqa, aabb, qq, oa, ob, e, p, along, c1, c2, x, damp, expo
      integer :: c

      r(1) = b(PT_X) - a(PT_X)
      r(2) = b(PT_X + 1) - a(PT_X + 1)
      r(3) = b(PT_X + 2) - a(PT_X + 2)
      r2 = r(1)*r(1) + r(2)*r(2) + r(3)*r(3)
      inv2 = 1.0_dp/r2
      inv = sqrt(inv2)
      inv3 = inv*inv2
      inv5 = inv3*inv2
      inv7 = inv5*inv2
      inv9 = inv7*inv2

      ra = r(1)*a(PT_D) + r(2)*a(PT_D + 1) + r(3)*a(PT_D + 2)
      rb = r(1)*b(PT_D) + r(2)*b(PT_D + 1) + r(3)*b(PT_D + 2)
      dd = a(PT_D)*b(PT_D) + a(PT_D + 1)*b(PT_D + 1) + a(PT_D + 2)*b(PT_D + 2)
      call matrix_times(a(PT_QUAD), r, qar)
      call matrix_times(b(PT_QUAD), r, qbr)
      call matrix_times(a(PT_QUAD), qbr, qaqb)
      call matrix_times(b(PT_QUAD), qar, qbqa)
      call matrix_times(b(PT_QUAD), a(PT_D), qbda)
      call matrix_times(a(PT_QUAD), b(PT_D), qadb)
      raar = r(1)*qar(1) + r(2)*qar(2) + r(3)*qar(3)
      rbbr = r(1)*qbr(1) + r(2)*qbr(2) + r(3)*qbr(3)
      tra = a(PT_QUAD) + a(PT_QUAD + 1) + a(PT_QUAD + 2)
      trb = b(PT_QUAD) + b(PT_QUAD + 1) + b(PT_QUAD + 2)
      aqb = a(PT_D)*qbr(1) + a(PT_D + 1)*qbr(2) + a(PT_D + 2)*qbr(3)
      bqa = b(PT_D)*qar(1) + b(PT_D + 1)*qar(2) + b(PT_D + 2)*qar(3)
      aabb = qar(1)*qbr(1) + qar(2)*qbr(2) + qar(3)*qbr(3)
      qq = a(PT_QUAD)*b(PT_QUAD) + a(PT_QUAD + 1)*b(PT_QUAD + 1) + a(PT_QUAD + 2)*b(PT_QUAD + 2) &
           + 2.0_dp*(a(PT_QUAD + 3)*b(PT_QUAD + 3) + a(PT_QUAD + 4)*b(PT_QUAD + 4) + a(PT_QUAD + 5)*b(PT_QUAD + 5))
      call octupole_parts(a(PT_OCT), r, oaa, oat)
      call octupole_parts(b(PT_OCT), r, obb, obt)
      oa = 2.5_dp*(oaa(1)*r(1) + oaa(2)*r(2) + oaa(3)*r(3)) - 1.5_dp*r2*(oat(1)*r(1) + oat(2)*r(2) + oat(3)*r(3))
      ob = 2.5_dp*(obb(1)*r(1) + obb(2)*r(2) + obb(3)*r(3)) - 1.5_dp*r2*(obt(1)*r(1) + obt(2)*r(2) + obt(3)*r(3))

      ! The energy, and `along`, the factor of r in its slope
      p = a(PT_Q)*b(PT_Q)
      e = p*inv
      along = -p*inv3
      p = b(PT_Q)*ra - a(PT_Q)*rb + dd
      e = e + p*inv3
      along = along - 3.0_dp*p*inv5
      p = -3.0_dp*ra*rb + 0.5_dp*(a(PT_Q)*(3.0_dp*rbbr - r2*trb) + b(PT_Q)*(3.0_dp*raar - r2*tra))
      e = e + p*inv5
      along = along - 5.0_dp*p*inv7 - (a(PT_Q)*trb + b(PT_Q)*tra)*inv5
      p = 7.5_dp*(ra*rbbr - rb*raar) - 1.5_dp*r2*(ra*trb - rb*tra + 2.0_dp*(aqb - bqa)) + b(PT_Q)*oa - a(PT_Q)*ob
      e = e + p*inv7
      along = along - 7.0_dp*p*inv9 &
              - 3.0_dp*(ra*trb - rb*tra + 2.0_dp*(aqb - bqa) + b(PT_Q)*(oat(1)*r(1) + oat(2)*r(2) + oat(3)*r(3)) &
                        - a(PT_Q)*(obt(1)*r(1) + obt(2)*r(2) + obt(3)*r(3)))*inv7
      x = raar*trb + tra*rbbr + 4.0_dp*aabb
      qq = tra*trb + 2.0_dp*qq
      p = 0.25_dp*(105.0_dp*raar*rbbr - 15.0_dp*r2*x + 3.0_dp*r2*r2*qq)
      e = e + p*inv9
      along = along - 9.0_dp*p*inv9*inv2 + (3.0_dp*r2*qq - 7.5_dp*x)*inv9
      if (screened) then
         ! The exponent of the first point serves for both when they are nearly equal.
         if (a_first) then
            call penetration_slope(a(PT_ALPHA), b(PT_ALPHA), a(PT_QE), a(PT_QN), b(PT_QE), b(PT_QN), r2*inv, inv, x)
         else
            call penetration_slope(b(PT_ALPHA), a(PT_ALPHA), b(PT_QE), b(PT_QN), a(PT_QE), a(PT_QN), r2*inv, inv, x)
         end if
         along = along + x
      end if

      ! The rest of the slope, and a's dipole in b's field
      do c = 1, 3
         s(c) = along*r(c) + (b(PT_Q)*a(PT_D - 1 + c) - a(PT_Q)*b(PT_D - 1 + c))*inv3 &
                + 3.0_dp*(a(PT_Q)*qbr(c) + b(PT_Q)*qar(c) - ra*b(PT_D - 1 + c) - rb*a(PT_D - 1 + c))*inv5 &
                + (7.5_dp*(rbbr*a(PT_D - 1 + c) + 2.0_dp*ra*qbr(c) - raar*b(PT_D - 1 + c) - 2.0_dp*rb*qar(c)) &
                   - 1.5_dp*r2*(trb*a(PT_D - 1 + c) + 2.0_dp*qbda(c) - tra*b(PT_D - 1 + c) - 2.0_dp*qadb(c)) &
                   + b(PT_Q)*(7.5_dp*oaa(c) - 1.5_dp*r2*oat(c)) - a(PT_Q)*(7.5_dp*obb(c) - 1.5_dp*r2*obt(c)))*inv7 &
                + (52.5_dp*(rbbr*qar(c) + raar*qbr(c)) &
                   - 7.5_dp*r2*(trb*qar(c) + tra*qbr(c) + 2.0_dp*(qaqb(c) + qbqa(c))))*inv9
         g(c) = b(PT_D - 1 + c)*inv3 - 3.0_dp*r2*qbr(c)*inv7 &
                + r(c)*(b(PT_Q)*inv3 - 3.0_dp*rb*inv5 + (7.5_dp*rbbr - 1.5_dp*r2*trb)*inv7)
         ! What stands against a's quadrupole: c1 r r^T + v r^T + r v^T + c2 Q_b. The octupole joins as a vector.
         v(c) = 1.5_dp*r2*inv7*b(PT_D - 1 + c) - 7.5_dp*r2*inv9*qbr(c)
      end do
      c1 = 1.5_dp*b(PT_Q)*inv5 - 7.5_dp*rb*inv7 + (26.25_dp*rbbr - 3.75_dp*r2*trb)*inv9
      c2 = 1.5_dp*r2*r2*inv9
      call matrix_times(a(PT_QUAD), v, qav)
      do c = 1, 3
         w(c) = 2.0_dp*(c1*qar(c) + qav(c)) + b(PT_Q)*inv7*(7.5_dp*oaa(c) - 1.5_dp*r2*oat(c))
         v(c) = 2.0_dp*v(c)
      end do

      damp = 1.0_dp
      if (damping > 0.0_dp .and. damping <= LARGEST_DAMPING) then
         expo = exp(-damping*r2)
         damp = 1.0_dp - (1.0_dp + damping*r2)*expo
         x = 2.0_dp*damping*damping*r2*expo*e
         do c = 1, 3
            s(c) = damp*s(c) + x*r(c)
         end do
      end if
      ! r = b - a
      total(1) = total(1) - s(1)
      total(2) = total(2) - s(2)
      total(3) = total(3) - s(3)
      call axial_product(a(PT_QUAD), b(PT_QUAD), s)
      total(4) = total(4) + damp*(a(PT_D + 1)*g(3) - a(PT_D + 2)*g(2) + w(2)*r(3) - w(3)*r(2) + qar(2)*v(3) - qar(3)*v(2) &
                                  + 2.0_dp*c2*s(1))
      total(5) = total(5) + damp*(a(PT_D + 2)*g(1) - a(PT_D)*g(3) + w(3)*r(1) - w(1)*r(3) + qar(3)*v(1) - qar(1)*v(3) &
                                  + 2.0_dp*c2*s(2))
      total(6) = total(6) + damp*(a(PT_D)*g(2) - a(PT_D + 1)*g(1) + w(1)*r(2) - w(2)*r(1) + qar(1)*v(2) - qar(2)*v(1) &
                                  + 2.0_dp*c2*s(3))
   end subroutine point_feel

   pure subroutine matrix_times(q, r, qr)
      !! XX YY ZZ XY XZ YZ times a vector
      !$acc routine seq
      real(dp), intent(in) :: q(N_QUADRUPOLE), r(3)
      real(dp), intent(out) :: qr(3)
      qr(1) = q(1)*r(1) + q(4)*r(2) + q(5)*r(3)
      qr(2) = q(4)*r(1) + q(2)*r(2) + q(6)*r(3)
      qr(3) = q(5)*r(1) + q(6)*r(2) + q(3)*r(3)
   end subroutine matrix_times

   pure subroutine axial_product(q, p, axis)
      !! (QP)_23 - (QP)_32 and its cyclic partners
      !$acc routine seq
      real(dp), intent(in) :: q(N_QUADRUPOLE), p(N_QUADRUPOLE)
      real(dp), intent(out) :: axis(3)
      axis(1) = (q(4)*p(5) + q(2)*p(6) + q(6)*p(3)) - (q(5)*p(4) + q(6)*p(2) + q(3)*p(6))
      axis(2) = (q(5)*p(1) + q(6)*p(4) + q(3)*p(5)) - (q(1)*p(5) + q(4)*p(6) + q(5)*p(3))
      axis(3) = (q(1)*p(4) + q(4)*p(2) + q(5)*p(6)) - (q(4)*p(1) + q(2)*p(4) + q(6)*p(5))
   end subroutine axial_product

   pure subroutine octupole_parts(o, r, orr, trace)
      !! O_ijk r_j r_k and O_ijj, for O in the order XXX YYY ZZZ XXY XXZ XYY YYZ XZZ YZZ XYZ
      !$acc routine seq
      real(dp), intent(in) :: o(N_OCTUPOLE), r(3)
      real(dp), intent(out) :: orr(3), trace(3)
      orr(1) = o(1)*r(1)*r(1) + o(6)*r(2)*r(2) + o(8)*r(3)*r(3) &
               + 2.0_dp*(o(4)*r(1)*r(2) + o(5)*r(1)*r(3) + o(10)*r(2)*r(3))
      orr(2) = o(4)*r(1)*r(1) + o(2)*r(2)*r(2) + o(9)*r(3)*r(3) &
               + 2.0_dp*(o(6)*r(1)*r(2) + o(10)*r(1)*r(3) + o(7)*r(2)*r(3))
      orr(3) = o(5)*r(1)*r(1) + o(7)*r(2)*r(2) + o(3)*r(3)*r(3) &
               + 2.0_dp*(o(10)*r(1)*r(2) + o(8)*r(1)*r(3) + o(9)*r(2)*r(3))
      trace(1) = o(1) + o(6) + o(8)
      trace(2) = o(4) + o(2) + o(9)
      trace(3) = o(5) + o(7) + o(3)
   end subroutine octupole_parts

   pure subroutine penetration_slope(x, y_own, qe_a, qn_a, qe_b, qn_b, r, inv, slope)
      !! (de/dr)/r of `trc_efp_multipole`'s `penetration`
      !$acc routine seq
      real(dp), intent(in) :: x, y_own, qe_a, qn_a, qe_b, qn_b, r, inv
      real(dp), intent(out) :: slope
      real(dp) :: y, ex, ey, both, dboth, e, de
      y = y_own
      if (abs(x - y) < CLOSE_EXPONENTS) y = x
      ex = exp(-x*r)
      ey = exp(-y*r)
      if (abs(x - y) < CLOSE_EXPONENTS) then
         both = -(1.0_dp + 0.5_dp*x*r)*ex
         dboth = 0.5_dp*x*(1.0_dp + x*r)*ex
      else
         both = -(y*y*ex - x*x*ey)/(y*y - x*x)
         dboth = x*y*(y*ex - x*ey)/(y*y - x*x)
      end if
      e = qe_a*qe_b*both - qe_a*qn_b*ex - qn_a*qe_b*ey
      de = qe_a*qe_b*dboth + qe_a*qn_b*x*ex + qn_a*qe_b*y*ey
      slope = (de - e*inv)*inv*inv
   end subroutine penetration_slope

end module trc_efp_multipole_grad
