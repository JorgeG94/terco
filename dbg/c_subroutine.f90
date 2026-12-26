module m
   implicit none
   integer, parameter :: dp = kind(1.0d0), NF = 6, NP = 3
   type :: s_t
      integer :: n_pairs = 0
      real(dp), allocatable :: feel(:, :, :, :)
   end type
contains
   subroutine collect(this, pair, origin, gradient)
      class(s_t), intent(inout) :: this
      integer, intent(in) :: pair(:, :)
      real(dp), intent(in) :: origin(:, :)
      real(dp), intent(inout) :: gradient(:, :, :)
      real(dp) :: arm(3), a(NF), b(NF)
      integer :: q, k
      do q = 1, this%n_pairs
         arm = origin(:, pair(1, q)) - origin(:, pair(2, q))
         do k = 1, NP
            a = this%feel(:, k, 1, q)
            b = this%feel(:, k, 2, q)
            a(:3) = a(:3) - b(:3)
            a(4:) = a(4:) - b(4:)
            call add_cross(1.0_dp, arm, b(1), a(4))
            b(:3) = -a(:3)
            b(4:) = -a(4:)
            call add_cross(-1.0_dp, arm, a(1), b(4))
            gradient(:, pair(1, q), k) = gradient(:, pair(1, q), k) + a
            gradient(:, pair(2, q), k) = gradient(:, pair(2, q), k) + b
         end do
      end do
   end subroutine
   pure subroutine add_cross(f, x, y, c)
      real(dp), intent(in) :: f, x(3), y(3)
      real(dp), intent(inout) :: c(3)
      c(1) = c(1) + f*(x(2)*y(3) - x(3)*y(2))
      c(2) = c(2) + f*(x(3)*y(1) - x(1)*y(3))
      c(3) = c(3) + f*(x(1)*y(2) - x(2)*y(1))
   end subroutine
   pure function cross(a, b) result(c)
      real(dp), intent(in) :: a(3), b(3)
      real(dp) :: c(3)
      c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
   end function
end module
program p
   use m
   type(s_t) :: s
   integer :: pair(2, 2), i, j, k, l
   real(dp) :: o(3, 3), g(NF, 3, NP)
   pair = reshape([1, 2, 1, 3], [2, 2])
   o = reshape([1.0_dp, 2.0_dp, 4.0_dp, -3.0_dp, 5.0_dp, 0.5_dp, 7.0_dp, -1.0_dp, 2.5_dp], [3, 3])
   s%n_pairs = 2
   allocate (s%feel(NF, NP, 2, 2))
   do l = 1, 2; do k = 1, 2; do j = 1, NP; do i = 1, NF
      s%feel(i, j, k, l) = real(mod(i*7 + j*5 + k*3 + l*11, 13), dp) - 6.0_dp
   end do; end do; end do; end do
   s%feel(:, 1, 2, :) = 0
   g = 0
   call collect(s, pair, o, g)
   do k = 1, NP; do j = 1, 3
      print '(a,2i3,6f12.5)', 'g', k, j, g(:, j, k)
   end do; end do
end program
