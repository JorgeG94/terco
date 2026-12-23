! Item routines of the integrals between fragments: Hermite functions and the potential of a multipole point on them.
!
! Included by trc_efp_integrals and trc_efp_slopes, because a `do concurrent` kernel calls routines of its own module only.
! The including module sets the sizes: MAX_BRA, the highest power on the left function (one more when it is differentiated),
! MAX_DENSITY = MAX_BRA + EFP_LMAX, MAX_HERMITE = MAX_DENSITY + MAX_DERIVATIVE, N_DENSITY and N_HERMITE, the numbers of
! Hermite functions up to those orders, and N_STEP.

   pure function hermite_index(t, u, v) result(k)
      !! Position of a Hermite function, by total order
      !$acc routine seq
      integer, intent(in) :: t, u, v
      integer :: k, n
      n = t + u + v
      k = (n*(n + 1)*(n + 2))/6 + ((u + v)*(u + v + 1))/2 + v + 1
   end function hermite_index

   subroutine hermite_steps(step)
      !! See N_STEP. An index is lowered along the first axis it has; the indices above the highest order are zero.
      integer, intent(out) :: step(N_STEP, N_HERMITE)
      integer :: n, u, v, t, k, axis
      integer :: one(3), low(3)
      step = 0
      do n = 0, MAX_HERMITE
         do t = 0, n
            do u = 0, n - t
               v = n - t - u
               k = hermite_index(t, u, v)
               if (n < MAX_HERMITE) then
                  step(5, k) = hermite_index(t + 1, u, v)
                  step(6, k) = hermite_index(t, u + 1, v)
                  step(7, k) = hermite_index(t, u, v + 1)
               end if
               if (n == 0) cycle
               axis = 3
               if (u > 0) axis = 2
               if (t > 0) axis = 1
               one = 0
               one(axis) = 1
               low = [t, u, v] - one
               step(1, k) = axis
               step(2, k) = hermite_index(low(1), low(2), low(3))
               step(3, k) = 1
               step(4, k) = low(axis)
               if (low(axis) == 0) cycle
               low = low - one
               step(3, k) = hermite_index(low(1), low(2), low(3))
            end do
         end do
      end do
   end subroutine hermite_steps

   pure subroutine find_job(e, stride, row, n_job, before, j)
      !! The last job with fewer than `e` tasks before it, row `row` of the table `before`, by bisection
      !$acc routine seq
      integer, intent(in) :: e, stride, row, n_job
      integer(int64), intent(in) :: before(stride, n_job)
      integer, intent(out) :: j
      integer :: high, middle
      j = 1
      high = n_job
      do while (j < high)
         middle = (j + high + 1)/2
         if (before(row, middle) < e) then
            j = middle
         else
            high = middle - 1
         end if
      end do
   end subroutine find_job

   pure subroutine hermite_expansion(la, lb, pa, pb, half, d)
      !! x_A^i x_B^j exp(..) = sum_t d(t, i, j) H_t, without the prefactor
      !$acc routine seq
      integer, intent(in) :: la, lb
      real(dp), intent(in) :: pa, pb, half
      real(dp), intent(inout) :: d(0:MAX_DENSITY, 0:MAX_BRA, 0:EFP_LMAX)
      real(dp) :: x
      integer :: i, j, t
      d(0, 0, 0) = 1.0_dp
      do i = 1, la
         do t = 0, i
            x = 0.0_dp
            if (t > 0) x = half*d(t - 1, i - 1, 0)
            if (t < i) x = x + pa*d(t, i - 1, 0)
            if (t + 1 < i) x = x + real(t + 1, dp)*d(t + 1, i - 1, 0)
            d(t, i, 0) = x
         end do
      end do
      do j = 1, lb
         do i = 0, la
            do t = 0, i + j
               x = 0.0_dp
               if (t > 0) x = half*d(t - 1, i, j - 1)
               if (t < i + j) x = x + pb*d(t, i, j - 1)
               if (t + 1 < i + j) x = x + real(t + 1, dp)*d(t + 1, i, j - 1)
               d(t, i, j) = x
            end do
         end do
      end do
   end subroutine hermite_expansion

   pure subroutine add_point(order, p, centre, point, hermite, field)
      !! One point's charge, dipole and quadrupole on the Hermite functions of total order up to `order`, exponent p
      !!
      !! r(k) are the derivatives of F_0(p |P - C|^2) with respect to P. An electron's energy is
      !! -q r(k) + d.grad r(k) - 1/3 Q:grad grad r(k), the derivatives with respect to C changing the sign of the dipole, with
      !! the traceless Q = (3 M - tr M)/2 of the stored second moments M: a trace would add a contact term.
      !$acc routine seq
      integer, intent(in) :: order
      real(dp), intent(in) :: p
      real(dp), intent(in) :: centre(3), point(N_PT)
      integer, intent(in) :: hermite(N_STEP, N_HERMITE)
      real(dp), intent(inout) :: field(N_DENSITY)
      real(dp) :: third, scale
      real(dp) :: r(N_HERMITE), boys(0:MAX_HERMITE), d(3)
      integer :: top, m, k, n, x, y, z

      top = order + MAX_DERIVATIVE
      d(1) = centre(1) - point(PT_X)
      d(2) = centre(2) - point(PT_X + 1)
      d(3) = centre(3) - point(PT_X + 2)
      call boys_eval(top, p*(d(1)*d(1) + d(2)*d(2) + d(3)*d(3)), boys)
      scale = 1.0_dp
      do m = 0, top
         boys(m) = boys(m)*scale
         scale = -2.0_dp*p*scale
      end do
      ! Order n of auxiliary m needs orders n-1 and n-2 of m+1, so one array serves if the highest order goes first.
      r(1) = boys(top)
      do m = top - 1, 0, -1
         do n = top - m, 1, -1
            do k = (n*(n + 1)*(n + 2))/6 + 1, ((n + 1)*(n + 2)*(n + 3))/6
               r(k) = d(hermite(1, k))*r(hermite(2, k)) + real(hermite(4, k), dp)*r(hermite(3, k))
            end do
         end do
         r(1) = boys(m)
      end do

      third = (point(PT_QUAD) + point(PT_QUAD + 1) + point(PT_QUAD + 2))/3.0_dp
      do k = 1, ((order + 1)*(order + 2)*(order + 3))/6
         x = hermite(5, k)
         y = hermite(6, k)
         z = hermite(7, k)
         field(k) = field(k) - point(PT_Q)*r(k) + point(PT_D)*r(x) + point(PT_D + 1)*r(y) + point(PT_D + 2)*r(z) &
                    - 0.5_dp*((point(PT_QUAD) - third)*r(hermite(5, x)) + (point(PT_QUAD + 1) - third)*r(hermite(6, y)) &
                              + (point(PT_QUAD + 2) - third)*r(hermite(7, z))) &
                    - point(PT_QUAD + 3)*r(hermite(6, x)) - point(PT_QUAD + 4)*r(hermite(7, x)) &
                    - point(PT_QUAD + 5)*r(hermite(7, y))
      end do
   end subroutine add_point
