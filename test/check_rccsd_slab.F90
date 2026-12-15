module check_rccsd_slab_suite
   !!
   !! The new doubles amplitudes as SLABS owned by the last virtual index (src/post_hf/ccsd/trc_rccsd_slab.F90, step 4c of
   !! the distributed amplitudes). Every rank forms S of its own columns b; the ranks' slabs and their transposes make the
   !! new t2 as (S + S^T)/D. Run here with every rank one after the other in ONE process, for rank counts 1, 2, 3, 5 and
   !! 12 (v = 19 virtuals: with 12 ranks 5 of the 24 blocks are EMPTY), on water cc-pVDZ with cc-pVDZ-RIFIT (frozen core 1,
   !! o = 4, v = 19) and random pair-symmetric amplitudes:
   !!   1 S of every moved term (the base and Woooo's tau term at weight 1/2, terms A and B, Lvv, Loo:
   !!     `rccsd_slab_integral_terms`, `rccsd_slab_dressed_terms`;
   !!     the three rings: `rccsd_slab_ring_terms`; the ladder as the upper triangle of its packed half, the diagonal at 1/2),
   !!     assembled over the ranks and added to its transpose, divided by the denominator, against the new t2 of the whole
   !!     update (`step` on one rank), to 1e-13; and the result BITWISE pair-exact, t2n(i,j,a,b) == t2n(j,i,b,a). The terms are
   !!     checked as their sum: each is O(1e-2) and a wrong sign, weight or index of any one moves the sum by far more than 1e-13
   !!   2 the denominator is symmetric to the bit under (i,a) <-> (j,b), which the old order ((e_i + e_j) - e_a) - e_b is
   !!     not for every input
   !!   3 `rccsd_slab_step` (the old t2's OWN columns), `rccsd_slab_step_whole` (the whole old t2, every column outside the slab
   !!     overwritten by 1e30) and `rccsd_slab_step_max`: the step of a slab and its maximum, against loops
   !!   4 the OWN-SLAB READERS (each rank reads its own last-index columns only): `rccsd_slab_integral_terms` (the base, term A with oovv read at
   !!     (k,i,c,b), term B formed at the transposed place from ovov(k,c,j,b) and ooov(i,k,j,b)) with ovov, oovv, ooov and t2
   !!     overwritten by 1e30 outside the rank's last-index columns, against host loops of the update's whole terms
   !!     (S(i,j,a,b) = base + A(i,j,a,b) + B(j,i,b,a): term B is what the update adds at (j,i,b,a), and only S + S^T is used);
   !!     `rccsd_update_t1_small_own` summed over the ranks, with t2, ovov and oovv poisoned the same way, against the whole
   !!     `rccsd_update_t1_small_whole`
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_set_cap
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t, rccsd_ints_keep_rows
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t, trc_rccsd_scratch_t, rccsd_inter_loo_part, &
                              rccsd_inter_build_tau
   use trc_rccsd_w, only: rccsd_w_woooo_ooov_part, rccsd_w_slab_scratch_sizes
   use trc_error, only: error_t
   use trc_rccsd_layout, only: trc_rccsd_split_t
   use trc_rccsd_ladder, only: trc_rccsd_ladder_options_t, RCCSD_LADDER_HALF
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t
   use trc_rccsd_slab, only: trc_rccsd_slab_work_t, rccsd_slab_integral_terms, rccsd_slab_dressed_terms, &
                             rccsd_slab_ring_terms, rccsd_slab_finish, rccsd_slab_axpy, rccsd_slab_step, &
                             rccsd_slab_step_whole, rccsd_slab_step_max, rccsd_slab_denominator
   use trc_rccsd_update, only: trc_rccsd_update_t, rccsd_update_denominator_t2, rccsd_update_t1_small_own, &
                               rccsd_update_t1_partial, &
                               rccsd_update_t1_small_whole
   use rccsd_test_support, only: MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_slab

   integer, parameter :: WATER = 1
   integer, parameter :: KS(5) = [1, 2, 3, 5, 12]
   real(dp), parameter :: TOL = 1.0e-13_dp
   logical :: computed = .false.
   type(trc_basis_t) :: bas, aux
   type(trc_pairlist_t) :: pl
   type(trc_scf_result_t) :: res
   type(trc_linalg_t) :: la
   integer :: nocc = 0

contains

   subroutine collect_check_rccsd_slab(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("the denominator is pair-symmetric to the bit", test_denominator), &
                  new_unittest("S of the moved terms, summed over ranks, is the whole update's t2, pair-exact", test_slab_update), &
                  new_unittest("the step of a slab and its maximum", test_step), &
                  new_unittest("terms A and B read only the slab's own columns of oovv, ovov and ooov", test_own_terms), &
                  new_unittest("the small T1 terms of a rank's own virtuals sum to the whole", test_t1_small), &
                  new_unittest("Loo, the base of Woooo and the T1 lam term read ooov at the own columns only", test_ooov_readers) &
                  ]
   end subroutine collect_check_rccsd_slab

   subroutine ensure_computed()
      integer, allocatable :: zint(:)
      integer :: dev
      logical :: supported

      if (computed) return
      dev = trc_bind_device(0)
      call load_molecule(WATER, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_slab: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      call run_scf(bas, nocc, res)
      call la%init(2)
      computed = .true.
   end subroutine ensure_computed

   subroutine build_ints(ints, amps)
      !! The integrals and random amplitudes with the pair symmetry t2(i,j,a,b) = t2(j,i,b,a) to the bit (a start the way
      !! the iteration makes them), on the device
      type(trc_rccsd_ints_t), intent(out) :: ints
      type(trc_rccsd_amps_t), intent(out) :: amps

      type(trc_rccsd_ints_options_t) :: bopts
      real(dp), allocatable :: h(:, :, :, :)
      integer :: i, j, a, b

      bopts%nalpha = nocc
      bopts%nbeta = nocc
      bopts%nfrozen = MOL_NFROZEN(WATER)
      call device_memory_set_cap(0_int64)
      call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
      call amps%init(ints%no, ints%nv)
      call random_number(amps%t1)
      call random_number(amps%t2)
      amps%t1 = 0.2_dp*(amps%t1 - 0.5_dp)
      h = 0.1_dp*(amps%t2 - 0.5_dp)
      do b = 1, ints%nv
         do a = 1, ints%nv
            do j = 1, ints%no
               do i = 1, ints%no
                  amps%t2(i, j, a, b) = 0.5_dp*(h(i, j, a, b) + h(j, i, b, a))
               end do
            end do
         end do
      end do
      call amps%push()
   end subroutine build_ints

   subroutine test_denominator(error)
      !! The denominator is pair-symmetric to the bit and the old order is not. The sensitivity check (that the test can tell the
      !! two orders apart) does not lean on the random number generator's resolution: a generator that returns few mantissa
      !! bits makes every sum of the four energies exact, so (e_i + e_j) - (e_a + e_b) and ((e_i + e_j) - e_a) - e_b agree
      !! and a random-only check cannot see a difference (nvfortran's `random_number` did that on the GPU build). The inputs
      !! here are made to have 53 random bits, and one set is built so that the two orders differ in IEEE arithmetic: with
      !! eps = epsilon(1), (1 + 3 eps/4) rounds to 1 + eps, so (1 + 3 eps/4) - (1 + 3 eps/4) is 0 and
      !! ((1 + 3 eps/4) - 1) - 3 eps/4 is eps/4. The function must give exactly 0 there: a compiler that reassociated the
      !! denominator into the old order (nvfortran without -Kieee may rearrange expressions) would give eps/4 and the
      !! slabs of the two owners of a pair would no longer agree to the bit.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: e(4), r1(4), r2(4), r3(4), x, old, t, w(4)
      integer :: n, differs
      logical :: sym

      sym = .true.
      differs = 0
      do n = 1, 20000
         call random_number(r1)
         call random_number(r2)
         call random_number(r3)
         e = 4.0_dp*(r1 - 0.5_dp) + 2.0_dp**(-26)*(r2 - 0.5_dp) + 2.0_dp**(-52)*(r3 - 0.5_dp)
         x = rccsd_slab_denominator(e(1), e(2), e(3), e(4))
         sym = sym .and. x == rccsd_slab_denominator(e(2), e(1), e(4), e(3))
         t = e(1) + e(2)
         t = t - e(3)
         old = t - e(4)
         if (x /= old) differs = differs + 1
      end do
      call check(error, sym, "(e_i + e_j) - (e_a + e_b) is bitwise symmetric under the pair exchange")
      if (allocated(error)) return
      ! the set that differs in IEEE arithmetic, whatever the generator does
      w = [1.0_dp, 0.75_dp*epsilon(1.0_dp), 1.0_dp, 0.75_dp*epsilon(1.0_dp)]
      x = rccsd_slab_denominator(w(1), w(2), w(3), w(4))
      t = w(1) + w(2)
      t = t - w(3)
      old = t - w(4)
      call check(error, x == 0.0_dp, "the denominator of (1 + 3 eps/4) twice is exactly 0: it is not evaluated in the old order")
      if (allocated(error)) return
      call check(error, old /= x, "the old order differs from it on that set (so this test can tell the orders apart; if "// &
                 "this fails the compiler reassociates the reference expression)")
      if (allocated(error)) return
      call check(error, differs > 0, "the old order differs from it for some random inputs of 53 random bits")
      if (allocated(error)) return
      call check_update_kernel(error)
   end subroutine test_denominator

   subroutine check_update_kernel(error)
      !! The one-rank path's own denominator (trc_rccsd_update's `kernel_denominator_t2`, the one `step` runs, through its test
      !! entry) against `rccsd_slab_denominator`, to the bit, on 53-random-bit energies and on the set where the old order
      !! differs: the two copies of the expression cannot drift apart
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NO = 3, NV = 4
      real(dp) :: eo(NO), ev(NV), t2n(NO*NO*NV*NV), r(NV + NO), r2(NV + NO), want
      real(dp) :: lo(2), lv(2), t2s(16), eps
      integer :: i, j, a, b, t, nbad, nold

      call random_number(r)
      call random_number(r2)
      eo = 4.0_dp*(r(1:NO) - 0.5_dp) + 2.0_dp**(-26)*(r2(1:NO) - 0.5_dp)
      ev = 4.0_dp*(r(NO + 1:) - 0.5_dp) + 2.0_dp**(-26)*(r2(NO + 1:) - 0.5_dp)
      t2n = 1.0_dp
      call rccsd_update_denominator_t2(NO, NV, eo, ev, t2n)
      nbad = 0
      t = 0
      do b = 1, NV
         do a = 1, NV
            do j = 1, NO
               do i = 1, NO
                  t = i + NO*(j - 1 + NO*(a - 1 + NV*(b - 1)))
                  want = 1.0_dp/rccsd_slab_denominator(eo(i), eo(j), ev(a), ev(b))
                  if (t2n(t) /= want) nbad = nbad + 1
               end do
            end do
         end do
      end do
      call check(error, nbad == 0, "the update's denominator kernel equals rccsd_slab_denominator to the bit (random energies)")
      if (allocated(error)) return
      ! the set on which the two orders differ: e_i + e_j rounds to 1 + eps and e_a + e_b to 1 + 4 eps (the tie goes to even), so
      ! the pair order gives -3 eps and the old one -3.5 eps; no pair sum of lo equals one of lv (no zero denominator)
      eps = epsilon(1.0_dp)
      lo = [1.0_dp, 0.75_dp*eps]
      lv = [1.0_dp + 4.0_dp*eps, 0.5_dp*eps]
      t2s = 1.0_dp
      call rccsd_update_denominator_t2(2, 2, lo, lv, t2s)
      nbad = 0
      nold = 0
      t = 0
      do b = 1, 2
         do a = 1, 2
            do j = 1, 2
               do i = 1, 2
                  t = t + 1
                  if (t2s(t) /= 1.0_dp/rccsd_slab_denominator(lo(i), lo(j), lv(a), lv(b))) nbad = nbad + 1
                  if (t2s(t) /= 1.0_dp/(((lo(i) + lo(j)) - lv(a)) - lv(b))) nold = nold + 1
               end do
            end do
         end do
      end do
      call check(error, nbad == 0, "the update's denominator kernel equals rccsd_slab_denominator to the bit (the set where "// &
                 "the old order differs)")
      if (allocated(error)) return
      call check(error, nold > 0, "the old order would have differed on that set (the check can tell the orders apart)")
   end subroutine check_update_kernel

   subroutine test_slab_update(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps, newamps
      type(trc_rccsd_update_t) :: ref
      type(trc_rccsd_ladder_options_t) :: lopts
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      real(dp), allocatable :: s(:, :, :, :), c(:, :, :, :), t(:, :, :, :)
      type(trc_rccsd_slab_work_t) :: wk
      real(dp), allocatable :: sfull(:, :, :, :), tfull(:, :, :, :), t20(:, :, :, :)
      real(dp), allocatable :: n1l(:)
      integer :: ik, k, r, bl, b, i, j, a, no, nv, nb, nbad, pp
      integer(int64) :: p, q, n
      real(dp) :: gap
      logical :: ok, exact

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      lopts%form = RCCSD_LADDER_HALF
      call newamps%init(no, nv)
      call ref%init(ints, lopts)
      call check(error, .not. ref%status%has_error(), "init of the whole update")
      if (allocated(error)) return
      call ref%step(ints, amps, newamps, la)
      call check(error, .not. ref%status%has_error(), "step of the whole update: "//ref%status%get_message())
      if (allocated(error)) return
      call newamps%pull()
      call ref%lad%pull()
      !$acc update self(ref%scr%n1)
      allocate (sfull(no, no, nv, nv), tfull(no, no, nv, nv))
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         sfull = 0.0_dp
         ! S of every rank's columns
         do r = 0, k - 1
            sl = lay%dslab(r)
            nb = sl%ncol
            if (nb == 0) cycle
            allocate (s(no, no, nv, nb), c(no, no, nv, nb))
            ! the work arrays: the ring packs are (o v)^2, the others a slab or o^3 v
            allocate (wk%w1(no*no*nv*nv), wk%w2(no*no*nv*nv), wk%w3(no*no*nv*nv), wk%sm1(no*no*no*nv))
            !$acc enter data create(s, c, wk%w1, wk%w2, wk%w3, wk%sm1)
            ! N1 of the slab's own columns, (o, ncol, naux): the layout `rccsd_inter_n1_rows` leaves on the slab route
            allocate (n1l(no*nb*ints%naux))
            do bl = 1, nb
               do pp = 1, ints%naux
                  n1l(1 + no*(bl - 1) + no*nb*(pp - 1):no*bl + no*nb*(pp - 1)) = &
                     ref%scr%n1(1 + no*(sl%global(bl) - 1) + no*nv*(pp - 1):no*sl%global(bl) + no*nv*(pp - 1))
               end do
            end do
            !$acc enter data copyin(n1l)
            call rccsd_slab_integral_terms(ints, amps, n1l, sl, wk, la, s)
            !$acc exit data delete(n1l)
            deallocate (n1l)
            ! the slab route: t2 is read from `t2own`, the whole device t2 is poisoned in every column for the call
            call amps%own_init(nb, ok)
            call amps%own_from_host(sl)
            t20 = amps%t2
            amps%t2 = 1.0e30_dp
            !$acc update device(amps%t2)
            call rccsd_slab_dressed_terms(amps, ref%inter, ref%w%woooo, sl, wk, la, s)
            amps%t2 = t20
            !$acc update device(amps%t2)
            call amps%own_free()
            call rccsd_slab_ring_terms(ref%w, amps%t2, sl, wk, la, c)
            n = int(no, int64)*no*nv*nb
            call rccsd_slab_axpy(n, 1.0_dp, c, s)
            !$acc update self(s)
            ! the ladder: the upper triangle of its packed half, the diagonal at 1/2
            do bl = 1, nb
               b = sl%global(bl)
               do a = 1, nv
                  do j = 1, no
                     do i = 1, no
                        p = i + int(no, int64)*(a - 1)
                        q = j + int(no, int64)*(b - 1)
                        if (p < q) then
                           s(i, j, a, bl) = s(i, j, a, bl) + ref%lad%h(i, j, a, b)
                        else if (p == q) then
                           s(i, j, a, bl) = s(i, j, a, bl) + 0.5_dp*ref%lad%h(i, j, a, b)
                        end if
                     end do
                  end do
               end do
               sfull(:, :, :, b) = s(:, :, :, bl)
            end do
            !$acc exit data delete(s, c, wk%w1, wk%w2, wk%w3, wk%sm1)
            deallocate (s, c, wk%w1, wk%w2, wk%w3, wk%sm1)
         end do
         ! each rank's S + S^T, over the denominator
         tfull = 0.0_dp
         do r = 0, k - 1
            sl = lay%dslab(r)
            nb = sl%ncol
            if (nb == 0) cycle
            allocate (s(no, no, nv, nb), t(no, no, nv, nb))
            do bl = 1, nb
               b = sl%global(bl)
               s(:, :, :, bl) = sfull(:, :, :, b)
               do a = 1, nv
                  do j = 1, no
                     do i = 1, no
                        t(i, j, a, bl) = sfull(j, i, b, a)
                     end do
                  end do
               end do
            end do
            !$acc enter data copyin(s, t)
            call rccsd_slab_finish(no, nv, ints%eps_o, ints%eps_v, sl, t, s)
            !$acc update self(s)
            !$acc exit data delete(s, t)
            do bl = 1, nb
               tfull(:, :, :, sl%global(bl)) = s(:, :, :, bl)
            end do
            deallocate (s, t)
         end do
         gap = maxval(abs(tfull - newamps%t2))
         call check(error, gap < TOL, "the new t2 of "//to_string(k)//" ranks' slabs against the whole update's: "// &
                    to_string(gap, "es9.2"))
         if (allocated(error)) return
         nbad = 0
         exact = .true.
         do b = 1, nv
            do a = 1, nv
               do j = 1, no
                  do i = 1, no
                     if (tfull(i, j, a, b) /= tfull(j, i, b, a)) nbad = nbad + 1
                  end do
               end do
            end do
         end do
         exact = nbad == 0
         call check(error, exact, "the new t2 of "//to_string(k)//" ranks' slabs is bitwise pair-exact; elements that are not: "// &
                    to_string(nbad))
         if (allocated(error)) return
      end do
      call ref%release()
      call newamps%release()
      call amps%release()
      call ints%release()
   end subroutine test_slab_update

   subroutine poison_columns(sl, x)
      !! x(:,:,:,b) = 1e30 for every b outside the slab (the last index of the array)
      type(trc_rccsd_dslab_t), intent(in) :: sl
      real(dp), intent(inout) :: x(:, :, :, :)
      integer :: b

      do b = 1, size(x, 4)
         if (sl%local(b) == 0) x(:, :, :, b) = 1.0e30_dp
      end do
   end subroutine poison_columns

   subroutine test_step(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      real(dp), allocatable :: s(:, :, :, :), d(:, :, :, :), d2(:, :, :, :), part(:), h(:, :, :, :), own(:, :, :, :)
      real(dp), allocatable :: t20(:, :, :, :)
      integer, parameter :: KSTEP(3) = [2, 3, 5]
      integer :: ik, k, r, bl, no, nv, nb, np, i, j, a
      real(dp) :: want, got
      logical :: ok, exact

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      exact = .true.
      t20 = amps%t2
      do ik = 1, size(KSTEP)
         k = KSTEP(ik)
         call lay%init(no, nv, k, ok)
         do r = 0, k - 1
            sl = lay%dslab(r)
            nb = sl%ncol
            allocate (s(no, no, nv, nb), d(no, no, nv, nb), d2(no, no, nv, nb), h(no, no, nv, nb), own(no, no, nv, nb))
            call random_number(s)
            want = 0.0_dp
            do bl = 1, nb
               own(:, :, :, bl) = amps%t2(:, :, :, sl%global(bl))
               do a = 1, nv
                  do j = 1, no
                     do i = 1, no
                        h(i, j, a, bl) = s(i, j, a, bl) - amps%t2(i, j, a, sl%global(bl))
                        want = max(want, abs(h(i, j, a, bl)))
                     end do
                  end do
               end do
            end do
            !$acc enter data copyin(s, own) create(d, d2)
            ! the old t2's own columns
            call rccsd_slab_step(no, nv, sl, s, own, d)
            ! the whole old t2, which holds 1e30 outside the slab's columns for the call
            call poison_columns(sl, amps%t2)
            !$acc update device(amps%t2)
            call rccsd_slab_step_whole(no, nv, sl, s, amps%t2, d2)
            amps%t2 = t20
            !$acc update device(amps%t2)
            !$acc update self(d, d2)
            exact = exact .and. all(h == d) .and. all(h == d2)
            np = min(7, no*no*nv*nb)
            allocate (part(np))
            !$acc enter data create(part)
            call rccsd_slab_step_max(no*no*nv*nb, d, part, np)
            !$acc update self(part)
            got = maxval(part)
            exact = exact .and. got == want
            !$acc exit data delete(part)
            deallocate (part)
            !$acc exit data delete(s, own, d, d2)
            deallocate (s, d, d2, h, own)
         end do
      end do
      call check(error, exact, "the step of a slab from the own columns and from the whole old t2 poisoned outside them, and "// &
                 "its maximum, are the loops' numbers, bitwise")
      call amps%release()
      call ints%release()
   end subroutine test_step

   subroutine test_own_terms(error)
      !! `rccsd_slab_integral_terms` on ovov, oovv, ooov and t2 holding 1e30 in every last-index column outside the rank's slab
      !! (so nothing outside the slab is read) against host loops of the update's whole terms, ranks 1, 2, 3, 5, 12. N1 is random
      !! (the routine only contracts it). Rounding only: the two sides sum in other orders (TOL)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_slab_work_t) :: wk
      real(dp), allocatable :: n1(:), n1l(:), s(:, :, :, :), sref(:, :, :, :), ovov0(:, :, :, :), oovv0(:, :, :, :), ooov0(:, :, :, :)
      real(dp), allocatable :: t20(:, :, :, :), x(:, :, :, :), u(:, :, :, :)
      real(dp) :: gap, scale, acc
      integer :: ik, k, r, bl, b, a, i, j, c, kk, p, no, nv, nov, nb, naux
      logical :: ok

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      nov = no*nv
      naux = ints%naux
      allocate (n1(nov*naux))
      call random_number(n1)
      n1 = n1 - 0.5_dp
      !$acc enter data copyin(n1)
      ! the whole terms, from the definitions of the update: base, A, and B as the update adds it, at (i,j,a,b)
      allocate (sref(no, no, nv, nv), x(no, no, no, nv), u(no, no, no, nv))
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  acc = 0.5_dp*ints%ovov(i, a, j, b)
                  ! R(i,a,j,b) = sum_P b_ov(ia,P) N1(jb,P)
                  do p = 1, naux
                     acc = acc + ints%b_ov(i + no*(a - 1), p)*n1(j + no*(b - 1) + nov*(p - 1))
                  end do
                  ! - sum_k t1(k,a) U(k,i,j,b), U = sum_c oovv(k,i,b,c) t1(j,c)
                  do kk = 1, no
                     do c = 1, nv
                        acc = acc - amps%t1(kk, a)*ints%oovv(kk, i, b, c)*amps%t1(j, c)
                     end do
                  end do
                  sref(i, j, a, b) = acc
               end do
            end do
         end do
      end do
      ! B(i,j,a,b) = - sum_k x(k,i,j,a) t1(k,b), x(k,i,j,a) = sum_c ovov(k,c,i,a) t1(j,c) + ooov(j,k,i,a), added at (j,i,b,a)
      do a = 1, nv
         do j = 1, no
            do i = 1, no
               do kk = 1, no
                  acc = ints%ooov(j, kk, i, a)
                  do c = 1, nv
                     acc = acc + ints%ovov(kk, c, i, a)*amps%t1(j, c)
                  end do
                  x(kk, i, j, a) = acc
               end do
            end do
         end do
      end do
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  acc = 0.0_dp
                  do kk = 1, no
                     acc = acc + x(kk, j, i, b)*amps%t1(kk, a)
                  end do
                  ! B(j,i,b,a) = - sum_k x(k,j,i,b) t1(k,a)
                  sref(i, j, a, b) = sref(i, j, a, b) - acc
               end do
            end do
         end do
      end do
      scale = maxval(abs(sref))
      ovov0 = ints%ovov
      oovv0 = ints%oovv
      ooov0 = ints%ooov
      t20 = amps%t2
      gap = 0.0_dp
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         do r = 0, k - 1
            sl = lay%dslab(r)
            nb = sl%ncol
            if (nb == 0) cycle
            allocate (s(no, no, nv, nb))
            allocate (wk%w1(no*no*nv*nv), wk%w2(no*no*nv*nv), wk%w3(no*no*nv*nv), wk%sm1(no*no*no*nv))
            s = 0.0_dp
            call poison_columns(sl, ints%ovov)
            call poison_columns(sl, ints%oovv)
            call poison_columns(sl, ints%ooov)
            call poison_columns(sl, amps%t2)
            !$acc update device(ints%ovov, ints%oovv, ints%ooov, amps%t2)
            !$acc enter data copyin(s) create(wk%w1, wk%w2, wk%w3, wk%sm1)
            allocate (n1l(no*nb*naux))
            do bl = 1, nb
               do p = 1, naux
                  n1l(1 + no*(bl - 1) + no*nb*(p - 1):no*bl + no*nb*(p - 1)) = &
                     n1(1 + no*(sl%global(bl) - 1) + nov*(p - 1):no*sl%global(bl) + nov*(p - 1))
               end do
            end do
            !$acc enter data copyin(n1l)
            call rccsd_slab_integral_terms(ints, amps, n1l, sl, wk, la, s)
            !$acc exit data delete(n1l)
            deallocate (n1l)
            !$acc update self(s)
            !$acc exit data delete(s, wk%w1, wk%w2, wk%w3, wk%sm1)
            deallocate (wk%w1, wk%w2, wk%w3, wk%sm1)
            ints%ovov = ovov0
            ints%oovv = oovv0
            ints%ooov = ooov0
            amps%t2 = t20
            !$acc update device(ints%ovov, ints%oovv, ints%ooov, amps%t2)
            do bl = 1, nb
               gap = max(gap, maxval(abs(s(:, :, :, bl) - sref(:, :, :, sl%global(bl)))))
            end do
            deallocate (s)
         end do
      end do
      !$acc exit data delete(n1)
      call check(error, scale > 1.0e-2_dp .and. gap < TOL, "the base, A and B (transposed) of every rank's slab, from the "// &
                 "own columns alone, against the host loops of the whole terms: "//to_string(gap, "es9.2")// &
                 " (largest element "//to_string(scale, "es9.2")//")")
      call amps%release()
      call ints%release()
   end subroutine test_own_terms

   subroutine own_ooov(ints, sl, ooov0)
      !! `ints%ooov` replaced by the slab's columns only, in the slab's local order (`ooov_own`), as the slab route's build holds it
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_dslab_t), intent(in) :: sl
      real(dp), intent(in) :: ooov0(:, :, :, :)
      integer :: c

      !$acc exit data delete(ints%ooov)
      deallocate (ints%ooov)
      allocate (ints%ooov(ints%no, ints%no, ints%no, sl%ncol))
      do c = 1, sl%ncol
         ints%ooov(:, :, :, c) = ooov0(:, :, :, sl%global(c))
      end do
      ints%ooov_own = .true.
      !$acc enter data copyin(ints%ooov)
   end subroutine own_ooov

   subroutine whole_ooov(ints, ooov0)
      !! the whole `ints%ooov` back
      type(trc_rccsd_ints_t), intent(inout) :: ints
      real(dp), intent(in) :: ooov0(:, :, :, :)

      !$acc exit data delete(ints%ooov)
      deallocate (ints%ooov)
      allocate (ints%ooov(ints%no, ints%no, ints%no, ints%nv))
      ints%ooov = ooov0
      ints%ooov_own = .false.
      !$acc enter data copyin(ints%ooov)
   end subroutine whole_ooov

   subroutine test_ooov_readers(error)
      !! The three readers of ooov that sum over c (Loo's lam term, the base of Woooo, the lam term of T1) on the slab route are
      !! partial sums over the rank's own columns c. Each rank's partial is formed with ooov holding 1e30 in every last-index
      !! column outside its slab (`lam`, `lamp` are packed from it and the base reads it), and the ranks' sums, 1, 2, 3, 5 and 12
      !! ranks (12 leaves empty slabs), are compared with host loops of the definitions on the true arrays: Loo(k,i) =
      !! sum_lc [2 ooov(k,i,l,c) - ooov(l,i,k,c)] t1(l,c), Woooo(k,l,i,j) = oooo(k,i,l,j) + sum_c [ooov(k,i,l,c) t1(j,c) +
      !! ooov(l,j,k,c) t1(i,c)], and T1(i,a) = sum_klc [2 (kd|ac) - (kc|ad)] tau(i,k,c,d) - lam(k,i,l,c) tau(k,l,a,c). Rounding
      !! only (TOL): the partial sums regroup the sum over c, which the one-rank order does not
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_scratch_t) :: scr
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_ladder_options_t) :: lopts
      type(error_t) :: wst
      real(dp), allocatable :: ooov0(:, :, :, :), loo_ref(:), loo_sum(:), part(:), w_ref(:), w_sum(:), buf(:)
      real(dp), allocatable :: t1_ref(:), t1_sum(:), t1new(:), kdac(:, :, :, :)
      real(dp) :: gloo, gw, gt1, scale, lam
      integer :: ik, k, r, no, nv, i, j, l, kk, a, c, d, stat, mode
      integer(int64) :: n1len, n1plen
      logical :: ok, pass

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      ooov0 = ints%ooov
      allocate (loo_ref(no*no), loo_sum(no*no), part(no*no), w_ref(no**4), w_sum(no**4), buf(no**4))
      allocate (t1_ref(no*nv), t1_sum(no*nv), t1new(no*nv), kdac(no, nv, nv, nv))
      ! the references, from the definitions
      loo_ref = 0.0_dp
      do i = 1, no
         do kk = 1, no
            do c = 1, nv
               do l = 1, no
                  lam = 2.0_dp*ooov0(kk, i, l, c) - ooov0(l, i, kk, c)
                  loo_ref(kk + no*(i - 1)) = loo_ref(kk + no*(i - 1)) + lam*amps%t1(l, c)
               end do
            end do
         end do
      end do
      do j = 1, no
         do i = 1, no
            do l = 1, no
               do kk = 1, no
                  lam = ints%oooo(kk, i, l, j)
                  do c = 1, nv
                     lam = lam + ooov0(kk, i, l, c)*amps%t1(j, c) + ooov0(l, j, kk, c)*amps%t1(i, c)
                  end do
                  w_ref(kk + no*(l - 1 + no*(i - 1 + no*(j - 1)))) = lam
               end do
            end do
         end do
      end do
      do c = 1, nv
         do a = 1, nv
            do d = 1, nv
               do kk = 1, no
                  kdac(kk, d, a, c) = dot_product(ints%b_ov(kk + no*(d - 1), :), ints%b_vv(a + nv*(c - 1), :))
               end do
            end do
         end do
      end do
      t1_ref = 0.0_dp
      do a = 1, nv
         do i = 1, no
            do d = 1, nv
               do c = 1, nv
                  do kk = 1, no
                     t1_ref(i + no*(a - 1)) = t1_ref(i + no*(a - 1)) + kdac(kk, d, a, c)* &
                                              (2.0_dp*tau(i, kk, c, d) - tau(i, kk, d, c))
                  end do
               end do
            end do
            do c = 1, nv
               do l = 1, no
                  do kk = 1, no
                     lam = 2.0_dp*ooov0(kk, i, l, c) - ooov0(l, i, kk, c)
                     t1_ref(i + no*(a - 1)) = t1_ref(i + no*(a - 1)) - lam*tau(kk, l, a, c)
                  end do
               end do
            end do
         end do
      end do
      lopts%form = RCCSD_LADDER_HALF
      !$acc enter data create(buf, t1new)
      gloo = 0.0_dp
      gw = 0.0_dp
      gt1 = 0.0_dp
      scale = min(maxval(abs(loo_ref)), maxval(abs(w_ref)), maxval(abs(t1_ref)))
      pass = .true.
      ! mode 1: ooov whole, 1e30 outside the rank's columns; mode 2: ooov held as the rank's columns only (`ooov_own`)
      do mode = 1, 2
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         loo_sum = 0.0_dp
         w_sum = 0.0_dp
         t1_sum = 0.0_dp
         do r = 0, k - 1
            sl = lay%dslab(r)
            if (mode == 1) then
               call poison_columns(sl, ints%ooov)
               !$acc update device(ints%ooov)
            else
               call own_ooov(ints, sl, ooov0)
            end if
            ! Loo's partial from the own-column lam
            call scr%init(ints, slab=sl, own_lam=.true.)
            if (scr%status%has_error()) pass = .false.
            call rccsd_inter_loo_part(ints, amps, scr, la, part)
            if (scr%status%has_error()) pass = .false.
            loo_sum = loo_sum + part
            call scr%release()
            ! the base of Woooo (the first rank adds oooo)
            call rccsd_w_woooo_ooov_part(ints, amps, sl, r == 0, buf, wst)
            if (wst%has_error()) pass = .false.
            !$acc update self(buf)
            w_sum = w_sum + buf
            ! the T1 terms of the slab route: lamp from the own columns, the own tau, the raw rows
            call upd%init(ints, lopts, follower=r > 0, split=trc_rccsd_split_t(k, r), slab_route=.true.)
            if (upd%status%has_error()) then
               pass = .false.
            else
               call rccsd_ints_keep_rows(ints, upd%slab, upd%vv_rows, stat)
               if (stat /= 0) pass = .false.
               ! the first rank's Y of the T1 term is made by `slab_enable` (a follower's at `init`): the size it makes it at
               if (.not. allocated(upd%scr%n1p)) then
                  call rccsd_w_slab_scratch_sizes(ints%no, ints%nv, ints%naux, upd%slab%ncol, n1len, n1plen)
                  call upd%scr%alloc_front(3, n1plen)
               end if
               call rccsd_inter_build_tau(ints, amps, upd%inter, upd%scr)
               t1new = 0.0_dp
               !$acc update device(t1new)
               call rccsd_update_t1_partial(upd, ints, t1new, la)
               if (upd%scr%status%has_error()) pass = .false.
               !$acc update self(t1new)
               t1_sum = t1_sum + t1new
            end if
            call upd%release()
            if (mode == 1) then
               ints%ooov = ooov0
               !$acc update device(ints%ooov)
            else
               call whole_ooov(ints, ooov0)
            end if
         end do
         if (.not. pass) exit
         gloo = max(gloo, maxval(abs(loo_sum - loo_ref)))
         gw = max(gw, maxval(abs(w_sum - w_ref)))
         gt1 = max(gt1, maxval(abs(t1_sum - t1_ref)))
      end do
      end do
      !$acc exit data delete(buf, t1new)
      call check(error, pass .and. scale > 1.0e-4_dp .and. gloo < TOL .and. gw < TOL .and. gt1 < TOL, &
                 "partial sums over own columns of ooov (1e30 elsewhere, and held as own columns only) against the definitions, Loo "// &
                 to_string(gloo, "es9.2")//", Woooo "//to_string(gw, "es9.2")//", T1 "//to_string(gt1, "es9.2")// &
                 " (smallest reference element "//to_string(scale, "es9.2")//"; update: "//upd%status%get_message()//")")
      call amps%release()
      call ints%release()

   contains

      pure function tau(i, j, a, b) result(v)
         !! t2(i,j,a,b) + t1(i,a) t1(j,b) of the amplitudes of this test
         integer, intent(in) :: i, j, a, b
         real(dp) :: v

         v = amps%t2(i, j, a, b) + amps%t1(i, a)*amps%t1(j, b)
      end function tau

   end subroutine test_ooov_readers

   subroutine test_t1_small(error)
      !! `rccsd_update_t1_small_own` of every rank, on t2, ovov and oovv with 1e30 outside the rank's last-index columns, summed
      !! over the ranks, against `rccsd_update_t1_small_whole` on the true arrays. fvv, foo, fov are random
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_inter_t) :: inter
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      real(dp), allocatable :: whole(:), part(:), total(:), total2(:)
      real(dp), allocatable :: ovov0(:, :, :, :), oovv0(:, :, :, :), t20(:, :, :, :)
      real(dp) :: gap, scale
      integer :: ik, k, r, no, nv
      logical :: ok

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      allocate (whole(no*nv), part(no*nv), total(no*nv), total2(no*nv))
      call inter%init(no, nv)
      call random_number(inter%fvv)
      call random_number(inter%foo)
      call random_number(inter%fov)
      inter%fvv = inter%fvv - 0.5_dp
      inter%foo = inter%foo - 0.5_dp
      inter%fov = inter%fov - 0.5_dp
      !$acc update device(inter%fvv, inter%foo, inter%fov)
      !$acc enter data create(whole, part)
      call rccsd_update_t1_small_whole(ints, amps, inter, whole)
      !$acc update self(whole)
      scale = maxval(abs(whole))
      ovov0 = ints%ovov
      oovv0 = ints%oovv
      t20 = amps%t2
      gap = 0.0_dp
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         total = 0.0_dp
         total2 = 0.0_dp
         do r = 0, k - 1
            sl = lay%dslab(r)
            call poison_columns(sl, ints%ovov)
            call poison_columns(sl, ints%oovv)
            call poison_columns(sl, amps%t2)
            !$acc update device(ints%ovov, ints%oovv, amps%t2)
            call rccsd_update_t1_small_own(ints, amps, inter, sl, part)
            !$acc update self(part)
            ints%ovov = ovov0
            ints%oovv = oovv0
            amps%t2 = t20
            !$acc update device(ints%ovov, ints%oovv, amps%t2)
            total = total + part
            ! the slab route: t2 is read from `t2own` and the WHOLE device t2 is poisoned in every column
            call amps%own_init(sl%ncol, ok)
            call amps%own_from_host(sl)
            call poison_columns(sl, ints%ovov)
            call poison_columns(sl, ints%oovv)
            amps%t2 = 1.0e30_dp
            !$acc update device(ints%ovov, ints%oovv, amps%t2)
            call rccsd_update_t1_small_own(ints, amps, inter, sl, part)
            !$acc update self(part)
            ints%ovov = ovov0
            ints%oovv = oovv0
            amps%t2 = t20
            !$acc update device(ints%ovov, ints%oovv, amps%t2)
            call amps%own_free()
            total2 = total2 + part
         end do
         gap = max(gap, maxval(abs(total - whole)), maxval(abs(total2 - whole)))
      end do
      !$acc exit data delete(whole, part)
      call inter%release()
      call check(error, scale > 1.0e-2_dp .and. gap < TOL, "the small T1 terms of the ranks' own virtuals, from the own "// &
                 "columns alone, summed, against the whole: "//to_string(gap, "es9.2")//" (largest element "// &
                 to_string(scale, "es9.2")//")")
      call amps%release()
      call ints%release()
   end subroutine test_t1_small

end module check_rccsd_slab_suite

program check_rccsd_slab
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_slab_suite, only: collect_check_rccsd_slab
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_slab, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0,a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_slab
