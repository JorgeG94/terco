program p
   implicit none
   type :: t
      real(8), allocatable :: a(:, :), v(:)
      character(len=:), allocatable :: name
   end type
   type(t) :: x, y
   real(8), allocatable :: s(:, :)
   allocate (s(6, 5)); s = 1
   y%a = s; y%v = s(:, 1)
   x%a = s; x%a = y%a(1:5, :); print *, 'other, section        5 5:', shape(x%a)
   x%a = s; x%a = (y%a(1:5, :)); print *, 'other, parentheses    5 5:', shape(x%a)
   x%a = s; x%a = y%a(:, 1:4); print *, 'other, last dim       6 4:', shape(x%a)
   x%a = s(1:5, :); x%a = y%a(:, :); print *, 'other, larger         6 5:', shape(x%a)
   x%v = s(:, 1); x%v = y%v(1:3); print *, 'other, vector           3:', shape(x%v)
   deallocate (x%a, x%v); x%a = y%a(1:5, :); print *, 'other, unallocated    5 5:', shape(x%a)
   x%v = y%v(1:3); print *, 'vector, unallocated     3:', shape(x%v)
   x%name = "$WATER"; x%name = x%name(2:); print *, 'name, itself        5 WATER:', len(x%name), x%name
end program
