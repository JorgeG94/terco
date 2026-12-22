module check_rccsd_diis_suite
   !!
   !! The packed DIIS kernels of the RI-CCSD solver (trc_rccsd_diis, `packed=.true.`) against plain loops over the
   !! (i,j,a,b) index, as a test-drive suite. The kernels pass values computed inside their `do concurrent` (the pair
   !! partner `r`, the packed row) to item routines through the TRC_DC_INDEX macro (src/inc/trc_dc_index.inc): ifx
   !! 2025/2026 at -O2 treats such a call as loop-invariant when it is handed the plain variable and every element gets
   !! the first one's result, which no energy check of a converged run need catch (the iteration still converges, to
   !! what the wrong DIIS lets it). Not reproduced at this size: the check passed with the unprotected call on ifx at -O2
   !! and -O3, so it pins the packed arithmetic, not the miscompilation. Checked on pair-symmetric amplitudes
   !! of no = 3, nv = 4:
   !!   - the stored error: (new1 - old1, then the symmetrised t2 step times sqrt(2) off the diagonal) at its packed place;
   !!   - the stored vector: (new1, (t2(s) + t2(r))/2) at its packed place;
   !!   - the step maxima and ||e||_2 over the full vector;
   !!   - after two pushes, `next`'s t2 is sum_m coef(m) vec(k,m) at BOTH (i,j,a,b) and (j,i,b,a) for every element.
   !!   - the public whole-vector kernels the distributed history is made of: `rccsd_diis_pack_err` is the error `push` stored
   !!     and `rccsd_diis_unpack` of `rccsd_diis_pack` is the pair average (t1 as it was), both bitwise, and the vector
   !!     length is 64-bit at the production class (o 24, v 2300: o v = 55200, which overflows 32 bits);
   !!   - SEGMENTS: the history cut over k = 1 .. 4 ranks by trc_rccsd_layout (rank r holds its DIIS segment only), the
   !!     ranks simulated in one process with the allreduce done by hand (the sum of every rank's `red`), against the
   !!     whole-vector history over six pushes of a ring of four (so it wraps): the weights to 1e-14, the overlap table
   !!     and the step norm to 1e-14 relative, the step maximum and the finite flag bitwise, the extrapolated
   !!     amplitudes to 1e-13; with k = 1 the table and the weights bitwise. On the device ring and on the host ring. A
   !!     step repeated makes B singular on both: the restart counts agree and the next amplitudes are the new ones.
   !! Tolerance 1e-14 (a sum of two pushed vectors with weights of O(1)); the first two are exact copies of the loops'
   !! arithmetic and are compared to 1e-15.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use pic_types, only: int64
   use trc_rccsd_diis, only: trc_rccsd_diis_t, rccsd_diis_pack, rccsd_diis_pack_err, rccsd_diis_unpack, rccsd_diis_packed_len, &
                             rccsd_diis_placement, RCCSD_DIIS_DEVICE, RCCSD_DIIS_LARGE, RCCSD_DIIS_CROWDS
   use trc_rccsd_layout, only: trc_rccsd_layout_t
   implicit none
   private
   public :: collect_rccsd_diis

   integer, parameter :: NO = 3, NV = 4
   real(dp), parameter :: SQRT2 = 1.4142135623730951_dp

contains

   subroutine collect_rccsd_diis(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("packed push and next against plain loops", test_packed), &
                   new_unittest("public pack, error pack and unpack against push", test_wrappers), &
                   new_unittest("the packed length is 64-bit", test_packed_len), &
                   new_unittest("segments of k ranks equal the whole-vector history", test_segments), &
                   new_unittest("segments with the history on the host ring", test_segments_host), &
                   new_unittest("segments restart together with the whole history", test_segments_restart), &
                   new_unittest("the history leaves room for what is made after it", test_placement)]
   end subroutine collect_rccsd_diis

   subroutine make_amps(amps, seed)
      !! Pair-symmetric amplitudes, t2(i,j,a,b) = t2(j,i,b,a), from a smooth function of the indices
      type(trc_rccsd_amps_t), intent(inout) :: amps
      real(dp), intent(in) :: seed
      integer :: i, j, a, b

      call amps%init(NO, NV)
      do a = 1, NV
         do i = 1, NO
            amps%t1(i, a) = sin(seed + 0.7_dp*i + 1.3_dp*a)
         end do
      end do
      do b = 1, NV
         do a = 1, NV
            do j = 1, NO
               do i = 1, NO
                  amps%t2(i, j, a, b) = cos(seed + 0.31_dp*(i*a + j*b) + 0.11_dp*(i + j)*(a + b) + 0.2_dp*i*j*a*b)
               end do
            end do
         end do
      end do
      amps%t2 = 0.5_dp*(amps%t2 + reshape([(((( &
                                              amps%t2(j, i, b, a), i=1, NO), j=1, NO), a=1, NV), b=1, NV)], shape(amps%t2)))
      !$acc update device(amps%t1, amps%t2)
   end subroutine make_amps

   subroutine test_packed_len(error)
      !! o v = 55200 (o 24, v 2300): o v (o v + 1) = 3.05e9 does not fit 32 bits; the length is 55200 + 55200 55201/2
      type(error_type), allocatable, intent(out) :: error
      integer(int64) :: want

      want = 55200_int64 + (55200_int64*55201_int64)/2
      call check(error, rccsd_diis_packed_len(24, 2300) == want, "packed length of (24, 2300) is "// &
                 to_string(rccsd_diis_packed_len(24, 2300))//", want "//to_string(want))
      if (allocated(error)) return
      ! the same number written out, so a 32-bit evaluation of either side is caught
      call check(error, want == 1523602800_int64, "the reference length "//to_string(want))
      if (allocated(error)) return
      call check(error, rccsd_diis_packed_len(NO, NV) == NO*NV + (NO*NV)*(NO*NV + 1)/2, "small packed length")
   end subroutine test_packed_len

   subroutine test_wrappers(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_linalg_t) :: la
      type(trc_rccsd_diis_t) :: diis
      type(trc_rccsd_amps_t) :: old, new, out
      real(dp), allocatable :: e(:), v(:), unit(:), x1(:), x2(:)
      integer :: np, i, j, a, b
      real(dp) :: d_t1, d_t2

      call make_amps(old, 0.1_dp)
      call make_amps(new, 0.9_dp)
      call out%init(NO, NV)
      call la%init(2)
      call diis%init(NO, NV, 4, packed=.true.)
      call diis%push(la, old, new, .true.)
      np = int(rccsd_diis_packed_len(NO, NV))
      allocate (e(np), v(np), unit(1), x1(NO*NV), x2(NO*NO*NV*NV))
      unit = 1.0_dp
      !$acc enter data create(e, v) copyin(unit)
      call rccsd_diis_pack_err(NO, NV, old%t1, old%t2, new%t1, new%t2, e)
      call rccsd_diis_pack(NO, NV, new%t1, new%t2, v)
      !$acc update self(e, v, diis%err, diis%vec)
      call check(error, all(e == diis%err(:, 1)), "the public error pack is not the error `push` stored")
      if (.not. allocated(error)) call check(error, all(v == diis%vec(:, 1)), "the public pack is not the vector `push` stored")
      ! unpack: t1 as it was, t2 the pair average, bitwise (one vector of weight 1)
      if (.not. allocated(error)) then
         !$acc enter data copyin(v)
         call rccsd_diis_unpack(NO, NV, v, unit, out%t1, out%t2)
         !$acc update self(out%t1, out%t2)
         d_t1 = maxval(abs(out%t1 - new%t1))
         d_t2 = 0.0_dp
         do b = 1, NV
            do a = 1, NV
               do j = 1, NO
                  do i = 1, NO
                     d_t2 = max(d_t2, abs(out%t2(i, j, a, b) - 0.5_dp*(new%t2(i, j, a, b) + new%t2(j, i, b, a))))
                  end do
               end do
            end do
         end do
         call check(error, d_t1 == 0.0_dp, "unpack: t1 differs by "//to_string(d_t1, "es9.2"))
         if (.not. allocated(error)) call check(error, d_t2 == 0.0_dp, "unpack: t2 is not the pair average, off by "// &
                                                to_string(d_t2, "es9.2"))
      end if
      !$acc exit data delete(e, v, unit)
      call diis%release()
      call la%release()
      call old%release()
      call new%release()
      call out%release()
   end subroutine test_wrappers

   subroutine seg_positions(lay, r, k, f, l)
      !! first and last position of rank r's k-th block of the DIIS vector
      type(trc_rccsd_layout_t), intent(in) :: lay
      integer, intent(in) :: r, k
      integer, intent(out) :: f, l

      f = int(lay%diis_first(r, k))
      l = int(lay%diis_last(r, k))
   end subroutine seg_positions

   subroutine cut_segment(lay, r, full, seg)
      !! rank r's compact segment of the whole DIIS vector
      type(trc_rccsd_layout_t), intent(in) :: lay
      integer, intent(in) :: r
      real(dp), intent(in) :: full(:)
      real(dp), intent(out) :: seg(:)

      integer :: k, f, l, c

      c = 0
      do k = 1, 2
         call seg_positions(lay, r, k, f, l)
         if (l >= f) seg(c + 1:c + l - f + 1) = full(f:l)
         c = c + max(l - f + 1, 0)
      end do
   end subroutine cut_segment

   subroutine place_segment(lay, r, seg, full)
      !! rank r's compact segment into the whole vector
      type(trc_rccsd_layout_t), intent(in) :: lay
      integer, intent(in) :: r
      real(dp), intent(in) :: seg(:)
      real(dp), intent(inout) :: full(:)

      integer :: k, f, l, c

      c = 0
      do k = 1, 2
         call seg_positions(lay, r, k, f, l)
         if (l >= f) full(f:l) = seg(c + 1:c + l - f + 1)
         c = c + max(l - f + 1, 0)
      end do
   end subroutine place_segment

   subroutine segment_run(error, nranks, host, repeat_step)
      !! `nranks` simulated ranks against the whole history over six pushes; with `repeat_step` the pushes are the
      !! same step again (a singular B: both restart)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: nranks
      logical, intent(in) :: host, repeat_step

      integer, parameter :: NPUSH = 6, SIZE_H = 4
      type(trc_linalg_t) :: la
      type(trc_rccsd_diis_t) :: ref
      type(trc_rccsd_diis_t), allocatable :: d(:)
      type(trc_rccsd_amps_t) :: amps(NPUSH + 1), out_ref, out_seg
      type(trc_rccsd_layout_t) :: lay
      real(dp), allocatable :: e(:), v(:), x(:), unit(:), red(:), seg(:)
      real(dp) :: smax, d_w, d_o, d_n, d_a
      integer :: np, it, r, i, j, m, lo, hi, n_extrap
      logical :: ok, extrapolated, x_ref, keep
      character(len=:), allocatable :: tag

      n_extrap = 0
      tag = " (k = "//to_string(nranks)
      if (host) then
         tag = tag//", host ring"
      else
         tag = tag//", device ring"
      end if
      if (repeat_step) tag = tag//", repeated step"
      tag = tag//")"
      do it = 1, NPUSH + 1
         call make_amps(amps(it), 0.1_dp + 0.83_dp*it)
      end do
      call out_ref%init(NO, NV)
      call out_seg%init(NO, NV)
      call la%init(2)
      call lay%init(NO, NV, nranks, ok)
      call check(error, ok, "layout"//tag)
      if (allocated(error)) return
      np = int(rccsd_diis_packed_len(NO, NV))
      allocate (e(np), v(np), x(np), unit(1), red(SIZE_H + 1))
      unit = 1.0_dp
      !$acc enter data create(e, v, x) copyin(unit)
      call ref%init(NO, NV, SIZE_H, packed=.true., host=host)
      allocate (d(0:nranks - 1))
      do r = 0, nranks - 1
         call d(r)%init(NO, NV, SIZE_H, packed=.true., host=host, seg_len=lay%diis_len(r))
         call check(error, .not. d(r)%status%has_error(), "init of a segment"//tag//": "//d(r)%status%get_message())
         if (allocated(error)) return
      end do
      do it = 1, NPUSH
         keep = .true.
         ! the step of each push: the next pair of the sequence, or the first pair again
         lo = merge(1, it, repeat_step)
         hi = lo + 1
         call ref%push(la, amps(lo), amps(hi), keep)
         ! the first rank's whole vectors, scattered by hand
         call rccsd_diis_pack_err(NO, NV, amps(lo)%t1, amps(lo)%t2, amps(hi)%t1, amps(hi)%t2, e)
         call rccsd_diis_pack(NO, NV, amps(hi)%t1, amps(hi)%t2, v)
         !$acc update self(e, v)
         smax = d(0)%step_of(amps(lo), amps(hi))
         red = 0.0_dp
         do r = 0, nranks - 1
            call cut_segment(lay, r, e, d(r)%se)
            call cut_segment(lay, r, v, d(r)%sv)
            !$acc update device(d(r)%se, d(r)%sv)
            call d(r)%seg_partial(la, keep)
            red = red + d(r)%red
         end do
         ! the allreduce
         do r = 0, nranks - 1
            d(r)%red = red
            call d(r)%seg_commit(keep, smax)
         end do
         call check(error, ref%finite .eqv. d(0)%finite, "finite flag"//tag)
         if (allocated(error)) return
         call check(error, ref%step_max == d(nranks - 1)%step_max, "step_max is not bitwise the whole history's"//tag)
         if (allocated(error)) return
         call check(error, abs(ref%step_norm2 - d(0)%step_norm2) <= 1.0e-14_dp*ref%step_norm2, "step_norm2"//tag)
         if (allocated(error)) return
         d_o = 0.0_dp
         do j = 1, ref%nstored
            do i = 1, ref%nstored
               d_o = max(d_o, abs(ref%overlap(i, j) - d(0)%overlap(i, j))/max(abs(ref%overlap(i, j)), tiny(1.0_dp)))
            end do
         end do
         call check(error, d_o <= 1.0e-14_dp, "overlap table differs by "//to_string(d_o, "es9.2")//" (relative)"//tag)
         if (allocated(error)) return
         if (nranks == 1) then
            call check(error, all(ref%overlap == d(0)%overlap), "with one segment the table is bitwise the whole history's"//tag)
            if (allocated(error)) return
         end if
         ! the extrapolation, per rank, and the whole vector put together
         call ref%next(la, amps(hi), out_ref, extrapolated)
         x_ref = extrapolated
         do r = 0, nranks - 1
            call d(r)%seg_next(la, extrapolated)
            call check(error, extrapolated .eqv. x_ref, "extrapolation decision"//tag)
            if (allocated(error)) return
            !$acc update self(d(r)%sv)
            allocate (seg(lay%diis_len(r)))
            seg = d(r)%sv
            call place_segment(lay, r, seg, x)
            deallocate (seg)
         end do
         call check(error, ref%restarts == d(nranks - 1)%restarts, "restart counts differ: "//to_string(ref%restarts)//" and "// &
                    to_string(d(nranks - 1)%restarts)//tag)
         if (allocated(error)) return
         call check(error, ref%nstored == d(0)%nstored, "entries held"//tag)
         if (allocated(error)) return
         if (x_ref) then
            n_extrap = n_extrap + 1
            d_w = 0.0_dp
            do m = 1, ref%nstored
               d_w = max(d_w, abs(ref%coef(m) - d(0)%coef(m)))
            end do
            call check(error, d_w <= 1.0e-14_dp, "weights differ by "//to_string(d_w, "es9.2")//tag)
            if (allocated(error)) return
            if (nranks == 1) then
               call check(error, all(ref%coef(1:ref%nstored) == d(0)%coef(1:ref%nstored)), "one segment: weights bitwise"//tag)
               if (allocated(error)) return
            end if
         end if
         !$acc update device(x)
         call rccsd_diis_unpack(NO, NV, x, unit, out_seg%t1, out_seg%t2)
         !$acc update self(out_seg%t1, out_seg%t2, out_ref%t1, out_ref%t2)
         if (.not. x_ref) then
            ! no extrapolation: the reference's `next` hands back the new amplitudes as they are; the segments' vector is
            ! their pair average, which a pair-symmetric new vector has to round-off (make_amps symmetrises)
            out_ref%t2 = amps(hi)%t2
         end if
         d_a = max(maxval(abs(out_seg%t1 - out_ref%t1)), maxval(abs(out_seg%t2 - out_ref%t2)))
         call check(error, d_a <= 1.0e-13_dp, "next amplitudes differ by "//to_string(d_a, "es9.2")//" at push "// &
                    to_string(it)//tag)
         if (allocated(error)) return
      end do
      ! the runs must have exercised what they claim: extrapolations in a plain run, a restart in a repeated one
      if (repeat_step) then
         call check(error, ref%restarts >= 1 .and. d(0)%restarts == ref%restarts, "the repeated step caused no restart"//tag)
      else
         call check(error, n_extrap >= 2, "too few extrapolations in the run: "//to_string(n_extrap)//", restarts "//to_string(ref%restarts)//tag)
      end if
      !$acc exit data delete(e, v, x, unit)
      do r = 0, nranks - 1
         call d(r)%release()
      end do
      call ref%release()
      do it = 1, NPUSH + 1
         call amps(it)%release()
      end do
      call out_ref%release()
      call out_seg%release()
      call la%release()
   end subroutine segment_run

   subroutine test_segments(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: k

      do k = 1, 4
         call segment_run(error, k, .false., .false.)
         if (allocated(error)) return
      end do
   end subroutine test_segments

   subroutine test_segments_host(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: k

      do k = 1, 3
         call segment_run(error, k, .true., .false.)
         if (allocated(error)) return
      end do
   end subroutine test_segments_host

   subroutine test_segments_restart(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: k

      do k = 1, 3
         call segment_run(error, k, .false., .true.)
         if (allocated(error)) return
      end do
   end subroutine test_segments_restart

   subroutine test_packed(error)
      !! Owns every resource, so each early return of `run_packed` still releases them
      type(error_type), allocatable, intent(out) :: error
      type(trc_linalg_t) :: la
      type(trc_rccsd_diis_t) :: diis
      type(trc_rccsd_amps_t) :: old, new, new2, out

      call make_amps(old, 0.1_dp)
      call make_amps(new, 0.9_dp)
      call make_amps(new2, 1.7_dp)
      call out%init(NO, NV)
      ! the handles of the device BLAS: the dot products of `push` need them (a host build ignores it)
      call la%init(2)
      call diis%init(NO, NV, 4, packed=.true.)
      call run_packed(error, la, diis, old, new, new2, out)
      call diis%release()
      call la%release()
      call old%release()
      call new%release()
      call new2%release()
      call out%release()
   end subroutine test_packed

   subroutine run_packed(error, la, diis, old, new, new2, out)
      type(error_type), allocatable, intent(out) :: error
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_diis_t), intent(inout) :: diis
      type(trc_rccsd_amps_t), intent(inout) :: old, new, new2, out
      real(dp), allocatable :: e(:), v(:)
      real(dp) :: dmax, d_e, d_v, d_max, d_norm, d_next, x, step, step_full
      integer :: i, j, a, b, p, q, k, n1, nov, ip, iq
      logical :: extrapolated

      call check(error, .not. diis%status%has_error(), "init: "//diis%status%get_message())
      if (allocated(error)) return
      call diis%push(la, old, new, .true.)
      call check(error, .not. diis%status%has_error() .and. diis%finite, "push: "//diis%status%get_message())
      if (allocated(error)) return
      n1 = NO*NV
      nov = n1
      allocate (e(diis%n), v(diis%n))
      !$acc update self(diis%err, diis%vec)
      e = diis%err(:, 1)
      v = diis%vec(:, 1)
      d_e = 0.0_dp
      d_v = 0.0_dp
      step_full = 0.0_dp
      step = 0.0_dp
      do a = 1, NV
         do i = 1, NO
            d_e = max(d_e, abs(e(i + NO*(a - 1)) - (new%t1(i, a) - old%t1(i, a))))
            d_v = max(d_v, abs(v(i + NO*(a - 1)) - new%t1(i, a)))
            step_full = step_full + (new%t1(i, a) - old%t1(i, a))**2
            step = max(step, abs(new%t1(i, a) - old%t1(i, a)))
         end do
      end do
      do b = 1, NV
         do a = 1, NV
            do j = 1, NO
               do i = 1, NO
                  x = new%t2(i, j, a, b) - old%t2(i, j, a, b)
                  step_full = step_full + x*x
                  step = max(step, abs(x))
                  ip = i + NO*(a - 1)
                  iq = j + NO*(b - 1)
                  if (ip >= iq) then
                     k = nov + ip + (iq - 1)*(2*nov - iq)/2
                     x = 0.5_dp*(x + (new%t2(j, i, b, a) - old%t2(j, i, b, a)))
                     if (ip /= iq) x = SQRT2*x
                     d_e = max(d_e, abs(e(k) - x))
                     x = 0.5_dp*(new%t2(i, j, a, b) + new%t2(j, i, b, a))
                     d_v = max(d_v, abs(v(k) - x))
                  end if
               end do
            end do
         end do
      end do
      call check(error, d_e < 1.0e-15_dp, "the packed error differs from the plain loop by "//to_string(d_e, "es9.2"))
      if (allocated(error)) return
      call check(error, d_v < 1.0e-15_dp, "the packed vector differs from the plain loop by "//to_string(d_v, "es9.2"))
      if (allocated(error)) return
      d_max = abs(diis%step_max - step)
      d_norm = abs(diis%step_norm2 - sqrt(step_full))
      call check(error, d_max < 1.0e-15_dp .and. d_norm < 1.0e-13_dp, "step_max off by "//to_string(d_max, "es9.2")// &
                 ", step_norm2 by "//to_string(d_norm, "es9.2"))
      if (allocated(error)) return

      ! a second entry, then the extrapolation
      call diis%push(la, new, new2, .true.)
      call check(error, .not. diis%status%has_error(), "second push: "//diis%status%get_message())
      if (allocated(error)) return
      call diis%next(la, new2, out, extrapolated)
      call check(error, extrapolated, "the extrapolation did not run: "//diis%status%get_message())
      if (allocated(error)) return
      !$acc update self(out%t1, out%t2, diis%vec, diis%coef)
      d_next = 0.0_dp
      do b = 1, NV
         do a = 1, NV
            do j = 1, NO
               do i = 1, NO
                  ip = i + NO*(a - 1)
                  iq = j + NO*(b - 1)
                  p = max(ip, iq)
                  q = min(ip, iq)
                  k = nov + p + (q - 1)*(2*nov - q)/2
                  x = 0.0_dp
                  do p = 1, diis%nstored
                     x = x + diis%coef(p)*diis%vec(k, p)
                  end do
                  d_next = max(d_next, abs(out%t2(i, j, a, b) - x))
               end do
            end do
         end do
      end do
      call check(error, d_next < 1.0e-14_dp, "the extrapolated t2 differs from the plain sum by "//to_string(d_next, "es9.2"))
      dmax = 0.0_dp
      do b = 1, NV
         do a = 1, NV
            do j = 1, NO
               do i = 1, NO
                  dmax = max(dmax, abs(out%t2(i, j, a, b) - out%t2(j, i, b, a)))
               end do
            end do
         end do
      end do
      if (.not. allocated(error)) call check(error, dmax == 0.0_dp, "the extrapolated t2 is not pair symmetric: "// &
                                             to_string(dmax, "es9.2"))
   end subroutine run_packed

   subroutine test_placement(error)
      !! The uracil dimer at aug-cc-pVQZ on 16 GPUs of 80 GB: a history of 19.9 GB is 61% of the free 32.6 GB, and the 17.6 GB
      !! of slab arrays made after it did not fit in what it left
      type(error_type), allocatable, intent(out) :: error
      integer(int64), parameter :: NEED = 19883000000_int64, LATER = 17561000000_int64, FREE = 32611000000_int64

      call check(error, rccsd_diis_placement(NEED, LATER, FREE), RCCSD_DIIS_CROWDS, "the slab arrays do not fit beside it")
      if (allocated(error)) return
      call check(error, rccsd_diis_placement(NEED, 0_int64, FREE), RCCSD_DIIS_DEVICE, "nothing after it: on the device")
      if (allocated(error)) return
      call check(error, rccsd_diis_placement(NEED, FREE - NEED, FREE), RCCSD_DIIS_DEVICE, "an exact fit is a fit")
      if (allocated(error)) return
      call check(error, rccsd_diis_placement(NEED, 0_int64, NEED + 1), RCCSD_DIIS_LARGE, "above the fraction by itself")
      if (allocated(error)) return
      call check(error, rccsd_diis_placement(NEED, LATER, 0_int64), RCCSD_DIIS_DEVICE, "free memory unknown (a host build)")
   end subroutine test_placement

end module check_rccsd_diis_suite

program check_rccsd_diis
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_diis_suite, only: collect_rccsd_diis
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_rccsd_diis, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_diis
