module trc_casimir
   !! The imaginary frequencies of a Casimir-Polder integral. A fragment potential is made at these nodes and its file does
   !! not carry their weights, so the code that makes one and the code that uses one take them from here.
   use pic_types, only: dp
   use trc_constants, only: PI
   implicit none
   private

   public :: casimir_nodes, CASIMIR_N

   integer, parameter :: CASIMIR_N = 12
      !! Nodes of a fragment potential, GAMESS's number
   real(dp), parameter :: NODE_SCALE = 0.3_dp

contains

   pure subroutine casimir_nodes(n, freq, weight)
      !! `n` imaginary frequencies, ascending, and the weights of the integral over [0, infinity): Gauss-Legendre
      !! t in (-1, 1) with v = v0 (1+t)/(1-t) and dv/dt = 2 v0/(1-t)^2, v0 = 0.3 hartree.
      integer, intent(in) :: n
      real(dp), intent(out) :: freq(n), weight(n)
      integer, parameter :: NEWTON_STEPS = 20
      !! From this start Newton converges quadratically; six steps reach round-off for any n used here.
      real(dp) :: t, dt, p0, p1, p2, dp1
      integer :: k, j, it

      do k = 1, n
         t = -cos(PI*(k - 0.25_dp)/(n + 0.5_dp))
         do it = 1, NEWTON_STEPS
            p0 = 1.0_dp
            p1 = t
            do j = 2, n
               p2 = ((2*j - 1)*t*p1 - (j - 1)*p0)/j
               p0 = p1
               p1 = p2
            end do
            dp1 = n*(t*p1 - p0)/(t*t - 1.0_dp)
            dt = p1/dp1
            t = t - dt
            if (abs(dt) <= 2.0_dp*epsilon(t)) exit
         end do
         freq(k) = NODE_SCALE*(1.0_dp + t)/(1.0_dp - t)
         weight(k) = 2.0_dp/((1.0_dp - t*t)*dp1**2)*2.0_dp*NODE_SCALE/(1.0_dp - t)**2
      end do
   end subroutine casimir_nodes

end module trc_casimir
