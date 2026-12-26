module m
   implicit none
   integer, parameter :: dp = kind(1.0d0), NQ = 6
   type :: c_t
      real(dp), allocatable :: points(:, :), electronic(:), dipole(:, :), quadrupole(:, :)
   end type
contains
   subroutine chk(c)
      type(c_t), intent(in) :: c
      integer :: n
      logical :: complete, w(2)
      n = size(c%points, 2)
      print *, 'n', n, 'shape', shape(c%quadrupole), 'want', [NQ, n]
      w = shape(c%quadrupole) == [NQ, n]
      print *, 'elementwise', w, 'all', all(shape(c%quadrupole) == [NQ, n])
      complete = allocated(c%electronic) .and. allocated(c%dipole) .and. allocated(c%quadrupole)
      if (complete) complete = size(c%electronic) == n .and. all(shape(c%dipole) == [3, n]) .and. all(shape(c%quadrupole) == [NQ, n])
      print *, 'complete', complete
   end subroutine
end module
program p
   use m
   type(c_t) :: r, b
   allocate (r%points(3, 5), r%electronic(5), r%dipole(3, 5), r%quadrupole(6, 5))
   r%points = 1; r%electronic = 1; r%dipole = 1; r%quadrupole = 1
   b = r
   print *, 'good'; call chk(b)
   b%quadrupole = r%quadrupole(1:5, :)
   print *, 'bad'; call chk(b)
end program
