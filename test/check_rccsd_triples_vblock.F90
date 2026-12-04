module check_rccsd_triples_vblock_suite
   !!
   !! The (T) by blocks of three virtual tiles (src/post_hf/ccsd/trc_rccsd_triples_vblock.F90).
   !!
   !! Units, kinds, deal and plan bytes (pure, no molecule):
   !!   - the kinds of all units cover nv^3 ordered virtual triples once, the cells a >= b >= c of all units cover
   !!     nv (nv + 1) (nv + 2) / 6 once (a brute-force count per unit), for nv 1, 7, 40 and m 1, 3, nv
   !!   - the deal gives every unit to one part, in contiguous ranges, with the largest load at most the mean plus the dearest
   !!     unit, for 1, 2, 3, 5 parts; a part is empty when there are more parts than units
   !!   - the plan bytes are the itemised formula of the module header
   !!
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_rccsd_triples_vblock, only: rccsd_triples_vblock_tile_count, rccsd_triples_vblock_tile_first, &
                                       rccsd_triples_vblock_tile_size, rccsd_triples_vblock_units, rccsd_triples_vblock_kinds, &
                                       rccsd_triples_vblock_unit_cells, rccsd_triples_vblock_unit_cost, &
                                       rccsd_triples_vblock_deal, rccsd_triples_vblock_plan_bytes
   implicit none
   private
   public :: collect_check_rccsd_triples_vblock

contains

   subroutine collect_check_rccsd_triples_vblock(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("units and kinds cover the cube and the cells a >= b >= c once", units_kinds), &
                  new_unittest("deal: every unit once, contiguous, balanced, empty parts", deal), &
                  new_unittest("plan bytes: the itemised formula, clipped", plan_bytes) &
                  ]
   end subroutine collect_check_rccsd_triples_vblock

   subroutine units_kinds(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NVS(3) = [1, 7, 40]
      integer, allocatable :: units(:, :)
      integer :: iv, im, nv, m, nt, u, nk, kinds(3, 6), k, a, b, c, want_kinds
      integer(int64) :: cube, cells, brute, nu
      logical :: ok_cube, ok_cells, ok_count, ok_order, ok_kinds
      character(len=200) :: why

      ok_cube = .true.
      ok_cells = .true.
      ok_count = .true.
      ok_order = .true.
      ok_kinds = .true.
      why = ""
      do iv = 1, size(NVS)
         nv = NVS(iv)
         do im = 1, 3
            m = merge(nv, 3, im == 3)
            if (im == 1) m = 1
            nt = rccsd_triples_vblock_tile_count(nv, m)
            call rccsd_triples_vblock_units(nv, m, units)
            nu = int(nt, int64)*(nt + 1)*(nt + 2)/6
            ok_count = ok_count .and. int(size(units, 2), int64) == nu
            cube = 0
            cells = 0
            do u = 1, size(units, 2)
               ! the canonical order: C ascending, then B, then A, and A >= B >= C
               ok_order = ok_order .and. units(1, u) >= units(2, u) .and. units(2, u) >= units(3, u)
               if (u > 1) ok_order = ok_order .and. lex_less(units(3:1:-1, u - 1), units(3:1:-1, u))
               call rccsd_triples_vblock_kinds(units(:, u), nk, kinds)
               want_kinds = 6
               if (units(1, u) == units(3, u)) then
                  want_kinds = 1
               else if (units(1, u) == units(2, u) .or. units(2, u) == units(3, u)) then
                  want_kinds = 3
               end if
               ok_kinds = ok_kinds .and. nk == want_kinds
               do k = 1, nk
                  cube = cube + int(rccsd_triples_vblock_tile_size(nv, m, kinds(1, k)), int64)* &
                         rccsd_triples_vblock_tile_size(nv, m, kinds(2, k))*rccsd_triples_vblock_tile_size(nv, m, kinds(3, k))
               end do
               cells = cells + rccsd_triples_vblock_unit_cells(nv, m, units(:, u))
               ! brute force: the cells a >= b >= c with a, b, c in the tiles of the unit
               brute = 0
               do c = rccsd_triples_vblock_tile_first(m, units(3, u)), &
                  rccsd_triples_vblock_tile_first(m, units(3, u)) + rccsd_triples_vblock_tile_size(nv, m, units(3, u)) - 1
                  do b = rccsd_triples_vblock_tile_first(m, units(2, u)), &
                     rccsd_triples_vblock_tile_first(m, units(2, u)) + rccsd_triples_vblock_tile_size(nv, m, units(2, u)) - 1
                     do a = rccsd_triples_vblock_tile_first(m, units(1, u)), &
                        rccsd_triples_vblock_tile_first(m, units(1, u)) + rccsd_triples_vblock_tile_size(nv, m, units(1, u)) - 1
                        if (a >= b .and. b >= c) brute = brute + 1
                     end do
                  end do
               end do
               if (brute /= rccsd_triples_vblock_unit_cells(nv, m, units(:, u))) ok_cells = .false.
            end do
            if (cube /= int(nv, int64)**3) then
               ok_cube = .false.
               why = "nv "//to_string(nv)//" m "//to_string(m)//": kinds cover "//to_string(cube)//" of "//to_string(nv**3)
            end if
            if (cells /= int(nv, int64)*(nv + 1)*(nv + 2)/6) ok_cells = .false.
            ok_count = ok_count .and. rccsd_triples_vblock_tile_first(m, nt) + rccsd_triples_vblock_tile_size(nv, m, nt) - 1 == nv
         end do
      end do
      call check(error, ok_cube .and. ok_cells .and. ok_count .and. ok_order .and. ok_kinds, &
                 "units and kinds: cube once "//yn(ok_cube)//", cells a >= b >= c once "//yn(ok_cells)//", unit count "// &
                 yn(ok_count)//", canonical order "//yn(ok_order)//", 6/3/1 kinds "//yn(ok_kinds)//" "//trim(why))
   end subroutine units_kinds

   pure function lex_less(p, q) result(less)
      !! p < q, compared by entries from the first
      integer, intent(in) :: p(3), q(3)
      logical :: less
      integer :: j

      less = .false.
      do j = 1, 3
         if (p(j) /= q(j)) then
            less = p(j) < q(j)
            return
         end if
      end do
   end function lex_less

   pure function yn(flag) result(s)
      logical, intent(in) :: flag
      character(len=3) :: s

      s = merge("yes", "no ", flag)
   end function yn

   subroutine deal(error)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: PARTS(4) = [1, 2, 3, 5]
      integer, parameter :: NVS(3) = [7, 40, 7]
      integer, parameter :: WIDTHS(3) = [3, 1, 7]
      integer, allocatable :: first(:), last(:), units(:, :), seen(:)
      real(dp), allocatable :: load(:)
      real(dp) :: dearest, worst, cost
      integer :: ic, ip, p, u, np, nv, m, nu, nempty
      logical :: once, contiguous, balanced, empty_ok

      once = .true.
      contiguous = .true.
      balanced = .true.
      empty_ok = .true.
      worst = 0.0_dp
      do ic = 1, 3
         nv = NVS(ic)
         m = WIDTHS(ic)
         call rccsd_triples_vblock_units(nv, m, units)
         nu = size(units, 2)
         dearest = 0.0_dp
         do u = 1, nu
            dearest = max(dearest, rccsd_triples_vblock_unit_cost(nv, m, units(:, u)))
         end do
         do ip = 1, size(PARTS)
            np = PARTS(ip)
            call rccsd_triples_vblock_deal(nv, m, np, first, last, load)
            allocate (seen(nu))
            seen = 0
            nempty = 0
            do p = 1, np
               if (last(p) >= first(p)) then
                  seen(first(p):last(p)) = seen(first(p):last(p)) + 1
               else
                  nempty = nempty + 1
               end if
               ! contiguous: each range starts where the one before ended (an empty one is first = last + 1)
               if (p == 1) contiguous = contiguous .and. first(p) == 1
               if (p > 1) contiguous = contiguous .and. first(p) == last(p - 1) + 1
               cost = 0.0_dp
               do u = first(p), last(p)
                  cost = cost + rccsd_triples_vblock_unit_cost(nv, m, units(:, u))
               end do
               contiguous = contiguous .and. abs(cost - load(p)) <= 1.0e-9_dp*max(cost, 1.0_dp)
            end do
            contiguous = contiguous .and. last(np) == nu
            once = once .and. all(seen == 1)
            balanced = balanced .and. maxval(load) <= sum(load)/np + dearest + 1.0e-9_dp
            worst = max(worst, (maxval(load) - sum(load)/np)/dearest)
            if (np > nu) empty_ok = empty_ok .and. nempty >= np - nu
            deallocate (seen)
         end do
      end do
      call check(error, once .and. contiguous .and. balanced .and. empty_ok, &
                 "deal over 1, 2, 3, 5 parts: every unit once "//yn(once)//", contiguous ranges "//yn(contiguous)// &
                 ", largest load within one unit of the mean "//yn(balanced)//" (worst excess "// &
                 to_string(worst, "f6.3")//" units), empty parts when parts > units "//yn(empty_ok))
   end subroutine deal

   subroutine plan_bytes(error)
      type(error_type), allocatable, intent(out) :: error

      integer(int64) :: o, v, x, k, m, b, want, got
      logical :: exact, clipped, grows
      integer :: ic
      integer, parameter :: CASES(5, 4) = reshape([3, 7, 10, 2, 2, 42, 1590, 3328, 16, 4, 42, 1590, 3328, 32, 8, 130, 858, 4431, 32, 8], [5, 4])

      exact = .true.
      do ic = 1, 4
         o = CASES(1, ic)
         v = CASES(2, ic)
         x = CASES(3, ic)
         m = CASES(4, ic)
         b = CASES(5, ic)
         k = v + o
         ! the arrays of the module header, one by one
         want = 8_int64*(o*o*v*m) + 8_int64*(3*k*m*o*o) + 8_int64*(3*v*m*x) + 8_int64*(6*o*m*m*k) + 8_int64*(o*v*m*m) + 8_int64*(3*o*m*x) + &
                8_int64*(9*o*o*m*m) + 8_int64*(36*b**3*m**3) + 8_int64*(m*m*b**3) + 8_int64*(b**3) + 4_int64*(3*b**3 + 128)
         got = rccsd_triples_vblock_plan_bytes(int(o), int(v), int(x), int(m), int(b))
         exact = exact .and. got == want
      end do
      ! m and bo above the sizes of the problem are clipped to them
      clipped = rccsd_triples_vblock_plan_bytes(3, 7, 10, 100, 100) == rccsd_triples_vblock_plan_bytes(3, 7, 10, 7, 3)
      grows = rccsd_triples_vblock_plan_bytes(42, 1590, 3328, 32, 8) > rccsd_triples_vblock_plan_bytes(42, 1590, 3328, 16, 4)
      call check(error, exact .and. clipped .and. grows, "plan bytes: itemised formula "//yn(exact)//", clipped "// &
                 yn(clipped)//", grows with (m, bo) "//yn(grows))
   end subroutine plan_bytes

end module check_rccsd_triples_vblock_suite

program check_rccsd_triples_vblock
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_triples_vblock_suite, only: collect_check_rccsd_triples_vblock
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_check_rccsd_triples_vblock, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_triples_vblock
