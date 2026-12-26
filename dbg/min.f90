module m
   implicit none
   integer, parameter :: dp = kind(1.0d0)
contains
   subroutine s1(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      a(:3) = a(:3) - b(:3)
      a(4:) = a(4:) - b(4:)
   end subroutine
   subroutine s2(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      b(:3) = -a(:3)
      b(4:) = -a(4:)
   end subroutine
   subroutine s3(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      a(4:) = a(4:) - b(4:) + arm
   end subroutine
   subroutine s4(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      b(4:) = -a(4:) - arm
   end subroutine
   subroutine s5(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      b(4:) = -a(4:)
   end subroutine
   subroutine s6(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      a(4:) = a(4:) - b(4:)
   end subroutine
   subroutine s7(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      a = a + b
   end subroutine
   subroutine s8(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      integer :: i
      do i = 4, 6
         b(i) = -a(i)
      end do
   end subroutine
   subroutine s9(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      b(1:3) = -a(1:3)
   end subroutine
   subroutine s10(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      b = -a
   end subroutine
   subroutine s11(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      b(4:6) = 0.0_dp - a(4:6)
   end subroutine
   subroutine s12(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      real(dp) :: t(6), u(6), v(3)
      t = a
      u = b
      t(:3) = t(:3) - u(:3)
      u(:3) = -t(:3)
      v = arm
      u(4:) = -t(4:) - v
      a = t
      b = u
   end subroutine
   subroutine s13(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      real(dp) :: t(6), u(6)
      t = a
      u = b
      t(:3) = t(:3) - u(:3)
      t(4:) = t(4:) - u(4:) + arm
      a = t
   end subroutine
   subroutine s14(a, b, arm)
      real(dp), intent(inout) :: a(6), b(6)
      real(dp), intent(in) :: arm(3)
      real(dp) :: t(6), u(6)
      integer :: i
      t = a
      u = b
      do i = 1, 3
         t(i) = t(i) - u(i)
         t(3 + i) = t(3 + i) - u(3 + i) + arm(i)
      end do
      do i = 1, 3
         u(i) = -t(i)
         u(3 + i) = -t(3 + i) - arm(i)
      end do
      a = t
      b = u
   end subroutine
end module
program p
   use m
   real(dp) :: a(6), b(6), c(3)
   call t(s1, 1); call t(s2, 2); call t(s3, 3); call t(s4, 4); call t(s5, 5); call t(s6, 6); call t(s7, 7); call t(s8, 8)
   call t(s9, 9); call t(s10, 10); call t(s11, 11); call t(s12, 12); call t(s13, 13); call t(s14, 14)
contains
   subroutine t(s, k)
      external :: s
      integer, intent(in) :: k
      a = [1, 2, 4, 8, 16, 32]
      b = [3, 5, 7, 11, 13, 17]
      c = [100, 200, 400]
      call s(a, b, c)
      print '(i3,12f8.1)', k, a, b
   end subroutine
end program
