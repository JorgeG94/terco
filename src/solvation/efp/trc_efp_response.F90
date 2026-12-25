! The induction of placed fragments by the field and its gradient, damped at short range.
#include "inc/trc_dc_index.inc"

module trc_efp_response
   !! The energy of the moments that fragments induce in each other, solved for all of them together: at every orbital
   !! centroid a dipole mu and a traceless quadrupole Theta, linear in the field F and its gradient G there,
   !!
   !!     mu = alpha F + (1/3) A : G,     Theta = (1/3) (F . A) + (1/3) C G,     E = -1/2 sum (mu . F0 + Theta : G0)
   !!
   !! with alpha the static polarisability of the potential, A its dipole-quadrupole and C its isotropic quadrupole one, both
   !! at the lowest of the frequencies the potential has them for (0.003 hartree); F0 and G0 are of the fragments' own
   !! charges, dipoles and quadrupoles.
   !!
   !! **Why not dipoles only** (`efp_multipole_induction`, what EFP2 has). Two fragments' Hartree-Fock energy holds their own
   !! induction, so with `trc_efp_quantum` this term is there for what three and more do to each other. Mean absolute errors
   !! against the many-body Hartree-Fock energy, def2-TZVPD, kcal/mol, of dipoles alone (damped as GAMESS does) and of this:
   !! 0.18 and 0.09 over 22 clusters of three and four small molecules, on which b below was fitted; 0.37 and 0.19 over 15
   !! others, among them pyridine and benzene with two waters and rings of five and six waters. No damping brings the
   !! dipoles alone below 0.15 on the first set.
   !!
   !! **Damping.** A derivative of 1/r of rank n is multiplied by 1 - exp(-u) sum_(k <= n) u^k/k! (Tang and Toennies), with
   !! u = b r/s and s the size of the orbital, the cube root of its mean polarisability; for two orbitals the geometric mean
   !! of theirs. Without it the quadrupoles overshoot by half.
   !!
   !! **Launches.** As in `trc_efp_multipole`: one item is one centroid and a run of sources.
   use pic_types, only: dp
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use trc_casimir, only: CASIMIR_N
   use trc_efp_multipole, only: efp_multipole_tile
   use trc_efp_system, only: trc_efp_system_t, N_PT, N_OP, N_DY, PT_X, PT_Q, PT_D, PT_QUAD, OP_X, OP_POL, DY_ISO, &
                             DY_ISO_QQ, DY_DQ
   use trc_error, only: error_t, ERROR_GENERIC
   use trc_linalg, only: trc_linalg_t
   implicit none
   private

   public :: efp_response_induction

   ! A source of field: position, charge, dipole, half its traceless quadrupole moment (or an induced Theta) as xx yy zz xy
   ! xz yz, and size^(-1/2); a size of zero stands for that of the orbital the field acts on.
   integer, parameter :: SR_X = 1, SR_Q = 4, SR_D = 5, SR_T = 8, SR_W = 14, N_SR = 14
   ! A field and its gradient, or a dipole and a quadrupole, the latter as above.
   integer, parameter :: N_FG = 9
   ! The response of one orbital: alpha (dipole fastest), A (quadrupole component fastest, symmetric) and C.
   integer, parameter :: RE_POL = 1, RE_DQ = 10, RE_QQ = 28, N_RE = 28
   real(dp), parameter :: SMALLEST_SIZE = 1.0e-6_dp
      !! Bohr^3, for an orbital without a polarisability

contains

   subroutine efp_response_induction(system, lp, damping, tolerance, max_iterations, energy, error)
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      real(dp), intent(in) :: damping
         !! The b above; zero is none
      real(dp), intent(in) :: tolerance
         !! Atomic units, on the norm of the last change of all moments
      integer, intent(in) :: max_iterations
      real(dp), intent(out) :: energy
      type(error_t), intent(inout) :: error
      real(dp), allocatable :: static(:, :), induced(:, :), response(:, :), outer(:, :), field(:, :), change(:, :)
      real(dp) :: norm
      integer :: n, n_points, tile, tile_static, iterations

      energy = 0.0_dp
      n = system%n_lmo
      n_points = system%n_points
      tile = efp_multipole_tile(n, n)
      tile_static = efp_multipole_tile(n, n_points)
      allocate (static(N_SR, n_points), induced(N_SR, n), response(N_RE, n), outer(N_FG, n), field(N_FG, n), change(N_FG, n))
      !$acc enter data create(static, induced, response, outer, field, change)
      call pack_launch(n_points, system%points, static, n, system%lmo, system%dynamic, induced, response, outer)
      call field_launch(n*((n_points + tile_static - 1)/tile_static), tile_static, damping, n_points, static, &
                        system%point_owner, n, induced, system%lmo_owner, outer)
      norm = huge(1.0_dp)
      iterations = 0
      do while (iterations < max_iterations)
         iterations = iterations + 1
         call copy_launch(N_FG*n, outer, field)
         call field_launch(n*((n + tile - 1)/tile), tile, damping, n, induced, system%lmo_owner, n, induced, system%lmo_owner, &
                           field)
         call update_launch(n, response, field, induced, change)
         norm = sqrt(lp%dot(N_FG*n, change, change))
         if (norm < tolerance) exit
         ! A NaN too: no further sweep can mend it.
         if (.not. norm < 1.0e10_dp) exit
      end do
      if (norm < tolerance) then
         call weigh_launch(n, induced, change)
         energy = -0.5_dp*lp%dot(N_FG*n, outer, change)
      else
         call error%set(ERROR_GENERIC, "fragment interaction: the induced moments did not converge in "// &
                        to_string(iterations)//" sweeps (last change "//to_string(norm)//")")
      end if
      !$acc exit data delete(static, induced, response, outer, field, change)
      call logger%verbose("  efp: induced moments in "//to_string(iterations)//" sweeps, last change "//to_string(norm))
   end subroutine efp_response_induction

   subroutine pack_launch(n_points, points, static, n, lmo, dynamic, induced, response, outer)
      !! The fragments' own moments, the orbitals' response, and no induced moments yet
      integer, intent(in) :: n_points, n
      real(dp), intent(in) :: points(N_PT, n_points), lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n)
      real(dp), intent(inout) :: static(N_SR, n_points), induced(N_SR, n), response(N_RE, n), outer(N_FG, n)
      integer :: k, i
      do concurrent(k=1:n_points)
         call pack_point_item(TRC_DC_INDEX(k), n_points, points, static)
      end do
      do concurrent(i=1:n)
         call pack_orbital_item(TRC_DC_INDEX(i), n, lmo, dynamic, induced, response, outer)
      end do
   end subroutine pack_launch

   pure subroutine pack_point_item(k, n_points, points, static)
      !$acc routine seq
      integer, intent(in) :: k, n_points
      real(dp), intent(in) :: points(N_PT, n_points)
      real(dp), intent(inout) :: static(N_SR, n_points)
      real(dp) :: third
      integer :: c
      third = (points(PT_QUAD, k) + points(PT_QUAD + 1, k) + points(PT_QUAD + 2, k))/3.0_dp
      do c = 1, 3
         static(SR_X - 1 + c, k) = points(PT_X - 1 + c, k)
         static(SR_D - 1 + c, k) = points(PT_D - 1 + c, k)
         static(SR_T - 1 + c, k) = 0.5_dp*(points(PT_QUAD - 1 + c, k) - third)
         static(SR_T + 2 + c, k) = 0.5_dp*points(PT_QUAD + 2 + c, k)
      end do
      static(SR_Q, k) = points(PT_Q, k)
      static(SR_W, k) = 0.0_dp
   end subroutine pack_point_item

   pure subroutine pack_orbital_item(i, n, lmo, dynamic, induced, response, outer)
      !$acc routine seq
      integer, intent(in) :: i, n
      real(dp), intent(in) :: lmo(N_OP, n), dynamic(N_DY, CASIMIR_N, n)
      real(dp), intent(inout) :: induced(N_SR, n), response(N_RE, n), outer(N_FG, n)
      real(dp) :: iso, trace
      integer :: c, w, lowest, at

      do c = 1, N_SR
         induced(c, i) = 0.0_dp
      end do
      do c = 1, N_FG
         outer(c, i) = 0.0_dp
      end do
      do c = 1, 3
         induced(SR_X - 1 + c, i) = lmo(OP_X - 1 + c, i)
      end do
      iso = (lmo(OP_POL, i) + lmo(OP_POL + 4, i) + lmo(OP_POL + 8, i))/3.0_dp
      induced(SR_W, i) = max(iso, SMALLEST_SIZE)**(-1.0_dp/6.0_dp)

      ! The polarisability falls with the frequency, and files run either way.
      lowest = 1
      do w = 2, CASIMIR_N
         if (dynamic(DY_ISO, w, i) > dynamic(DY_ISO, lowest, i)) lowest = w
      end do
      do c = 1, 9
         response(RE_POL - 1 + c, i) = lmo(OP_POL - 1 + c, i)
      end do
      do c = 1, 3
         at = DY_DQ + 9*(c - 1)
         trace = (dynamic(at, lowest, i) + dynamic(at + 4, lowest, i) + dynamic(at + 8, lowest, i))/3.0_dp
         response(RE_DQ + 6*(c - 1), i) = (dynamic(at, lowest, i) - trace)/3.0_dp
         response(RE_DQ + 6*(c - 1) + 1, i) = (dynamic(at + 4, lowest, i) - trace)/3.0_dp
         response(RE_DQ + 6*(c - 1) + 2, i) = (dynamic(at + 8, lowest, i) - trace)/3.0_dp
         response(RE_DQ + 6*(c - 1) + 3, i) = (dynamic(at + 1, lowest, i) + dynamic(at + 3, lowest, i))/6.0_dp
         response(RE_DQ + 6*(c - 1) + 4, i) = (dynamic(at + 2, lowest, i) + dynamic(at + 6, lowest, i))/6.0_dp
         response(RE_DQ + 6*(c - 1) + 5, i) = (dynamic(at + 5, lowest, i) + dynamic(at + 7, lowest, i))/6.0_dp
      end do
      response(RE_QQ, i) = dynamic(DY_ISO_QQ, lowest, i)/3.0_dp
   end subroutine pack_orbital_item

   subroutine copy_launch(n, from, to)
      integer, intent(in) :: n
      real(dp), intent(in) :: from(n)
      real(dp), intent(inout) :: to(n)
      integer :: i
      do concurrent(i=1:n)
         to(i) = from(i)
      end do
   end subroutine copy_launch

   subroutine field_launch(n_task, tile, damping, n_source, source, source_owner, n, target, owner, field)
      !! Adds the field and its gradient of the sources on other fragments
      integer, intent(in) :: n_task, tile, n_source, n
      real(dp), intent(in) :: damping
      real(dp), intent(in) :: source(N_SR, n_source), target(N_SR, n)
      integer, intent(in) :: source_owner(n_source), owner(n)
      real(dp), intent(inout) :: field(N_FG, n)
      integer :: t
      do concurrent(t=1:n_task)
         call field_item(TRC_DC_INDEX(t), tile, damping, n_source, source, source_owner, n, target, owner, field)
      end do
   end subroutine field_launch

   pure subroutine field_item(t, tile, damping, n_source, source, source_owner, n, target, owner, field)
      !$acc routine seq
      integer, intent(in) :: t, tile, n_source, n
      real(dp), intent(in) :: damping
      real(dp), intent(in) :: source(N_SR, n_source), target(N_SR, n)
      integer, intent(in) :: source_owner(n_source), owner(n)
      real(dp), intent(inout) :: field(N_FG, n)
      real(dp) :: f(N_FG), r(3), v(3), d(3), factor(4)
      real(dp) :: r2, inv2, inv3, inv5, inv7, inv9, dr, rv, q, w, along, diagonal, outer
      integer :: i, k, c, first

      i = mod(t - 1, n) + 1
      first = ((t - 1)/n)*tile + 1
      do c = 1, N_FG
         f(c) = 0.0_dp
      end do
      do k = first, min(first + tile - 1, n_source)
         if (source_owner(k) == owner(i)) cycle
         do c = 1, 3
            r(c) = target(SR_X - 1 + c, i) - source(SR_X - 1 + c, k)
            d(c) = source(SR_D - 1 + c, k)
         end do
         q = source(SR_Q, k)
         r2 = r(1)*r(1) + r(2)*r(2) + r(3)*r(3)
         w = source(SR_W, k)
         if (w <= 0.0_dp) w = target(SR_W, i)
         call damping_factors(damping*sqrt(r2)*w*target(SR_W, i), factor)
         ! The derivatives of 1/r of rank 1 to 4 lead with inv3, inv5, inv7, inv9.
         inv2 = 1.0_dp/r2
         inv3 = inv2*sqrt(inv2)
         inv5 = inv3*inv2
         inv7 = inv5*inv2
         inv9 = inv7*inv2
         v(1) = source(SR_T, k)*r(1) + source(SR_T + 3, k)*r(2) + source(SR_T + 4, k)*r(3)
         v(2) = source(SR_T + 3, k)*r(1) + source(SR_T + 1, k)*r(2) + source(SR_T + 5, k)*r(3)
         v(3) = source(SR_T + 4, k)*r(1) + source(SR_T + 5, k)*r(2) + source(SR_T + 2, k)*r(3)
         dr = d(1)*r(1) + d(2)*r(2) + d(3)*r(3)
         rv = r(1)*v(1) + r(2)*v(2) + r(3)*v(3)

         along = factor(1)*q*inv3 + factor(2)*3.0_dp*dr*inv5 + factor(3)*15.0_dp*rv*inv7
         do c = 1, 3
            f(c) = f(c) + along*r(c) - factor(2)*d(c)*inv3 - factor(3)*6.0_dp*v(c)*inv5
         end do

         outer = -3.0_dp*factor(2)*q*inv5 - 15.0_dp*factor(3)*dr*inv7 - 105.0_dp*factor(4)*rv*inv9
         diagonal = factor(2)*q*inv3 + 3.0_dp*factor(3)*dr*inv5 + 15.0_dp*factor(4)*rv*inv7
         do c = 1, 3
            ! 2 (r_c w_c), w the vector that r is multiplied with
            f(3 + c) = f(3 + c) + outer*r(c)*r(c) + diagonal - 6.0_dp*factor(4)*source(SR_T - 1 + c, k)*inv5 &
                       + 2.0_dp*r(c)*(3.0_dp*factor(3)*d(c)*inv5 + 30.0_dp*factor(4)*v(c)*inv7)
            v(c) = 3.0_dp*factor(3)*d(c)*inv5 + 30.0_dp*factor(4)*v(c)*inv7
         end do
         f(7) = f(7) + outer*r(1)*r(2) + r(1)*v(2) + r(2)*v(1) - 6.0_dp*factor(4)*source(SR_T + 3, k)*inv5
         f(8) = f(8) + outer*r(1)*r(3) + r(1)*v(3) + r(3)*v(1) - 6.0_dp*factor(4)*source(SR_T + 4, k)*inv5
         f(9) = f(9) + outer*r(2)*r(3) + r(2)*v(3) + r(3)*v(2) - 6.0_dp*factor(4)*source(SR_T + 5, k)*inv5
      end do
      do c = 1, N_FG
         !$acc atomic update
         field(c, i) = field(c, i) + f(c)
      end do
   end subroutine field_item

   pure subroutine damping_factors(u, factor)
      !! 1 - exp(-u) sum_(k <= n) u^k/k!, n = 1 to 4
      !$acc routine seq
      real(dp), intent(in) :: u
      real(dp), intent(out) :: factor(4)
      real(dp) :: term, series, decay
      integer :: k
      decay = 0.0_dp
      if (u > 0.0_dp) decay = exp(-u)
      term = 1.0_dp
      series = 1.0_dp
      do k = 1, 4
         term = term*u/k
         series = series + term
         factor(k) = 1.0_dp - decay*series
      end do
   end subroutine damping_factors

   subroutine update_launch(n, response, field, induced, change)
      integer, intent(in) :: n
      real(dp), intent(in) :: response(N_RE, n), field(N_FG, n)
      real(dp), intent(inout) :: induced(N_SR, n), change(N_FG, n)
      integer :: i
      do concurrent(i=1:n)
         call update_item(TRC_DC_INDEX(i), n, response, field, induced, change)
      end do
   end subroutine update_launch

   pure subroutine update_item(i, n, response, field, induced, change)
      !! The moments a field and its gradient induce. The tensor of a localised orbital is not symmetric; its columns are the
      !! field's components.
      !$acc routine seq
      integer, intent(in) :: i, n
      real(dp), intent(in) :: response(N_RE, n), field(N_FG, n)
      real(dp), intent(inout) :: induced(N_SR, n), change(N_FG, n)
      real(dp) :: new
      integer :: c, k, at
      do c = 1, 3
         at = RE_DQ + 6*(c - 1)
         new = 0.0_dp
         do k = 1, 3
            new = new + response(RE_POL - 1 + c + 3*(k - 1), i)*field(k, i) + response(at - 1 + k, i)*field(3 + k, i) &
                  + 2.0_dp*response(at + 2 + k, i)*field(6 + k, i)
         end do
         change(c, i) = new - induced(SR_D - 1 + c, i)
         induced(SR_D - 1 + c, i) = new
      end do
      do c = 1, 6
         new = response(RE_QQ, i)*field(3 + c, i)
         do k = 1, 3
            new = new + response(RE_DQ + 6*(k - 1) + c - 1, i)*field(k, i)
         end do
         change(3 + c, i) = new - induced(SR_T - 1 + c, i)
         induced(SR_T - 1 + c, i) = new
      end do
   end subroutine update_item

   subroutine weigh_launch(n, induced, weighed)
      !! The induced moments with the off-diagonal elements of the quadrupole twice, whose product with a field and its
      !! gradient is the sum over all elements
      integer, intent(in) :: n
      real(dp), intent(in) :: induced(N_SR, n)
      real(dp), intent(inout) :: weighed(N_FG, n)
      integer :: i
      do concurrent(i=1:n)
         weighed(1, i) = induced(SR_D, i)
         weighed(2, i) = induced(SR_D + 1, i)
         weighed(3, i) = induced(SR_D + 2, i)
         weighed(4, i) = induced(SR_T, i)
         weighed(5, i) = induced(SR_T + 1, i)
         weighed(6, i) = induced(SR_T + 2, i)
         weighed(7, i) = 2.0_dp*induced(SR_T + 3, i)
         weighed(8, i) = 2.0_dp*induced(SR_T + 4, i)
         weighed(9, i) = 2.0_dp*induced(SR_T + 5, i)
      end do
   end subroutine weigh_launch

end module trc_efp_response
