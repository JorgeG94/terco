module test_lcg
   !! The random test densities' generator: st <- mod(wrap64(st*A + C), 2**62), with A and C Knuth's MMIX
   !! constants and wrap64 the two's-complement wrap of a 64-bit product.
   !!
   !! The checks used to write that as `mod(st*A + C, 2_int64**62)` in int64. The product overflows, which Fortran
   !! does not define (F2023 10.1.5.2.4): gfortran wrapped and the checks were tuned on what that gave, nagfor stops
   !! on it. Here the same sequence comes from 16-bit limbs, so no operation leaves int64, and every compiler draws
   !! the densities the checks were validated with. The wrap leaves st negative about half the time, which is why
   !! the values span [-3, 1]*scale, not [-1, 1]*scale.
   use pic_types, only: int64
   implicit none
   private
   public :: lcg_seed, lcg_next

   integer(int64), parameter :: LIMB = 65536_int64
   integer(int64), parameter :: TWO62 = 4611686018427387904_int64
   integer(int64), parameter :: A(0:3) = [32557_int64, 19605_int64, 62509_int64, 22609_int64]
      !! 6364136223846793005, low limb first
   integer(int64), parameter :: C(0:3) = [33103_int64, 63335_int64, 31614_int64, 5125_int64]
      !! 1442695040888963407, low limb first

contains

   pure integer(int64) function lcg_seed(seed)
      !! The state a check's integer seed starts from.
      integer, intent(in) :: seed
      lcg_seed = int(seed, int64)*2654435761_int64 + 12345_int64
   end function lcg_seed

   pure integer(int64) function lcg_next(st)
      !! The state after `st`, both in (-2**62, 2**62).
      integer(int64), intent(in) :: st
      integer(int64) :: s(0:3), col(0:3), w, v, carry
      integer :: i, j
      ! st as an unsigned 64-bit value: st + 2**64 = 3*2**62 + (2**62 + st) when st < 0
      w = merge(st, TWO62 + st, st >= 0)
      do i = 0, 3
         s(i) = mod(w/LIMB**i, LIMB)
      end do
      if (st < 0) s(3) = s(3) + 3*2**14
      ! the low 64 bits of s*A + C, one 16-bit column at a time: each column stays below 2**35
      col = C
      do i = 0, 3
         do j = 0, 3 - i
            col(i + j) = col(i + j) + s(i)*A(j)
         end do
      end do
      carry = 0
      do i = 0, 3
         col(i) = col(i) + carry
         carry = col(i)/LIMB
         col(i) = mod(col(i), LIMB)
      end do
      ! the low 62 bits, then Fortran's mod of the signed value: bit 63 set means negative, and the result takes
      ! the dividend's sign
      v = col(0) + LIMB*(col(1) + LIMB*(col(2) + LIMB*mod(col(3), 2_int64**14)))
      if (col(3) >= 2_int64**15 .and. v > 0) then
         lcg_next = v - TWO62
      else if (col(3) >= 2_int64**15) then
         lcg_next = 0
      else
         lcg_next = v
      end if
   end function lcg_next

end module test_lcg
