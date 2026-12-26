program p
   implicit none
   type :: t
      real(8), allocatable :: a(:, :), v(:)
      integer, allocatable :: k(:)
   end type
   type(t) :: x, y
   real(8), allocatable :: a(:, :), s(:, :), v(:)
   allocate (s(6, 5)); s = 1
   a = s; a = s(1:5, :); print *, 'plain, section     5 5:', shape(a)
   a = s; a = 2*s(1:5, :); print *, 'plain, expression  5 5:', shape(a)
   a = s; a = s(:, 1:4); print *, 'plain, last dim    6 4:', shape(a)
   a = s(1:5, :); a = s; print *, 'plain, larger      6 5:', shape(a)
   v = s(:, 1); v = s(1:3, 1); print *, 'plain vector       3:', shape(v)
   x%a = s; x%a = s(1:5, :); print *, 'comp, section      5 5:', shape(x%a)
   x%a = s; x%a = 2*s(1:5, :); print *, 'comp, expression   5 5:', shape(x%a)
   x%a = s; x%a = s(:, 1:4); print *, 'comp, last dim     6 4:', shape(x%a)
   x%a = s; deallocate (x%a); x%a = s(1:5, :); print *, 'comp, dealloc      5 5:', shape(x%a)
   x%a = s(1:5, :); x%a = s; print *, 'comp, larger       6 5:', shape(x%a)
   x%a = s; x%a = reshape(s, [5, 6]); print *, 'comp, reshape      5 6:', shape(x%a)
   x%a = s(1:5, :); y%a = s; y = x; print *, 'whole object       5 5:', shape(y%a)
   y%a = s; y%a = x%a; print *, 'comp from comp     5 5:', shape(y%a)
   y%a = s; y%a = y%a(1:5, :); print *, 'comp from itself   5 5:', shape(y%a)
   x%v = s(:, 1); x%v = s(1:3, 1); print *, 'comp vector        3:', shape(x%v)
   x%v = s(:, 1); x%v = [1.d0, 2.d0]; print *, 'comp constructor   2:', shape(x%v)
   x%k = [1, 2, 3]; x%k = [1, 2]; print *, 'comp int           2:', shape(x%k)
   x%k = [1, 2, 3]; x%k = [x%k, 4]; print *, 'comp int append    4:', shape(x%k)
end program
