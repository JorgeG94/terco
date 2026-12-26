module dbg_trace
   use pic_types, only: dp, int64
   implicit none
   interface tr
      module procedure trr, tri, trl
   end interface
contains
   subroutine trr(name, n, a)
      character(*), intent(in) :: name
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: a(n)
      real(dp) :: w
      integer(int64) :: i
      w = 0
      do i = 1, n
         w = w + real(mod(i, 997_int64), dp)*a(i)
      end do
      write (0, '(a,1x,a,i9,3es24.15)') 'DBG', name, n, sum(a), sum(abs(a)), w
   end subroutine
   subroutine tri(name, n, a)
      character(*), intent(in) :: name
      integer(int64), intent(in) :: n
      integer, intent(in) :: a(n)
      call trr(name, n, real(a, dp))
   end subroutine
   subroutine trl(name, n, a)
      character(*), intent(in) :: name
      integer(int64), intent(in) :: n
      integer(int64), intent(in) :: a(n)
      call trr(name, n, real(a, dp))
   end subroutine
end module
