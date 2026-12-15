module check_rccsd_vv_rows_suite
   !!
   !! The raw rows of b_vv of a rank's own virtuals (`rccsd_ints_keep_rows`, `vv_rows` of trc_rccsd_update) and the readers that
   !! moved onto them in the slab form. Every rank is run one after the other in ONE process, for rank counts 1, 2, 3, 5 and 12
   !! (v = 19 virtuals: with 12 ranks 5 of the 24 blocks are EMPTY, and rank N-1 owns adjacent blocks), on water cc-pVDZ with
   !! cc-pVDZ-RIFIT (frozen core 1, o = 4, v = 19) and random amplitudes:
   !!   1 the rows equal the elements of b_vv bit for bit, filled on the device and filled from the host copy
   !!   2 `rccsd_w_wring_rows` with the rows equals it with the whole b_vv (D and Wvovo of every rank) to 1e-13
   !!   2b the amplitude terms of D and Wvovo (what t2 adds at t1 = 0: L b1 and a2 b3) equal a host loop over the whole (ov|ov)
   !!     made here from b_ov, to 1e-12: an exchange panel of one batch of d left out, or a sign of it, fails it
   !!   3 the T1 partials (`rccsd_update_t1_partial`, which reads the rows when the update owns them) summed over the ranks equal
   !!     the sum of the whole-b_vv partials to 1e-13
   !!      and, with every column of tau outside the rank's slab (its last index) overwritten by 1e30, the same sums: the
   !!      (kd|ac) tau term (`kernel_pack_ycomb_rows`) and the lam tau term (`kernel_pack_taur`) read tau in the slab's own
   !!      last-index columns only, through the pair symmetry of tau
   !!   4 the b_vv terms of Lvv (`rccsd_inter_lvv_part`) summed over the ranks plus Fvv equal `rccsd_inter_lvv`'s Lvv to 1e-13,
   !!     and N1 of the rows (`rccsd_inter_n1_rows`) equals N1 of the whole b_vv on the columns of the rank's slab
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_set_cap
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t, rccsd_ints_keep_rows, rccsd_ints_drop_rows
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t, trc_rccsd_scratch_t, rccsd_inter_build_tau, &
                              rccsd_inter_one_particle, rccsd_inter_n1_rows, rccsd_inter_lvv_part
   use trc_rccsd_ladder, only: trc_rccsd_ladder_options_t, RCCSD_LADDER_HALF
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t, rccsd_layout_dslab_full, trc_rccsd_split_t
   use trc_rccsd_w, only: trc_rccsd_wrows_work_t, rccsd_w_wring_rows, rccsd_w_wring_rows_sizes
   use trc_rccsd_update, only: trc_rccsd_update_t, rccsd_update_t1_partial
   use rccsd_test_support, only: MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_vv_rows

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

   subroutine collect_check_rccsd_vv_rows(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("the rows are the elements of b_vv, bit for bit, from the device and from the host", test_rows), &
                  new_unittest("the rows of D and Wvovo from the rows equal those from the whole b_vv", test_w_rows), &
                  new_unittest("the amplitude terms of D and Wvovo equal the host formula from the whole (ov|ov)", test_w_exchange), &
                  new_unittest("the T1 partials from the rows sum to those from the whole b_vv", test_t1), &
                  new_unittest("the T1 partials from the rows read only tau's own columns", test_t1_own_slab), &
                  new_unittest("the T1 partials from the rows refuse a tau without the pair symmetry", test_t1_needs_symmetry), &
                  new_unittest("the Lvv partials from the rows plus Fvv are Lvv, and N1 of the slab's columns", test_lvv) &
                  ]
   end subroutine collect_check_rccsd_vv_rows

   subroutine ensure_computed()
      integer, allocatable :: zint(:)
      integer :: dev
      logical :: supported

      if (computed) return
      dev = trc_bind_device(0)
      call load_molecule(WATER, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_vv_rows: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      call run_scf(bas, nocc, res)
      call la%init(2)
      computed = .true.
   end subroutine ensure_computed

   subroutine build_ints(ints, amps)
      !! The integrals and random amplitudes with the pair symmetry t2(i,j,a,b) = t2(j,i,b,a), on the device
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

   function rank_slab(lay, nv, k, r) result(sl)
      !! The slab of rank r of k ranks; one rank owns every virtual
      type(trc_rccsd_layout_t), intent(in) :: lay
      integer, intent(in) :: nv, k, r
      type(trc_rccsd_dslab_t) :: sl

      sl = lay%dslab(r)
      if (k == 1) sl = rccsd_layout_dslab_full(nv)
   end function rank_slab

   subroutine test_rows(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      real(dp), allocatable :: rows(:, :)
      integer :: ik, k, r, al, nv, nbad, stat, mode, nempty
      logical :: ok

      call ensure_computed()
      call build_ints(ints, amps)
      nv = ints%nv
      nbad = 0
      nempty = 0
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(ints%no, nv, k, ok)
         do r = 0, k - 1
            sl = rank_slab(lay, nv, k, r)
            do mode = 1, 2
               call rccsd_ints_keep_rows(ints, sl, rows, stat, from_host=mode == 2)
               if (stat /= 0) nbad = nbad + 1
               if (sl%ncol == 0) then
                  if (allocated(rows)) nbad = nbad + 1
                  nempty = nempty + 1
                  cycle
               end if
               if (.not. allocated(rows)) then
                  nbad = nbad + 1
                  cycle
               end if
               if (mode == 1) then
                  ! filled on the device: the host mirror was not written, bring it
                  !$acc update self(rows)
               else
                  ! filled from the host and sent: the device copy must hold it too (blank the host mirror, bring it back)
                  ! (only where the device memory is separate: with OpenACC inert the host array IS the device copy, and
                  ! blanking it would destroy what the call just filled)
#ifdef _OPENACC
                  rows = 0.0_dp
                  !$acc update self(rows)
#endif
               end if
               if (size(rows, 1) /= nv*sl%ncol .or. size(rows, 2) /= ints%naux) nbad = nbad + 1
               do al = 1, sl%ncol
                  if (any(rows(1 + nv*(al - 1):nv*al, :) /= ints%b_vv(1 + nv*(sl%global(al) - 1):nv*sl%global(al), :))) &
                     nbad = nbad + 1
               end do
            end do
            call rccsd_ints_drop_rows(rows)
         end do
      end do
      call check(error, nbad == 0 .and. nempty > 0 .and. .not. allocated(rows), &
                 "rows differ from b_vv in "//to_string(nbad)//" slabs; empty slabs seen: "//to_string(nempty))
      call amps%release()
      call ints%release()
   end subroutine test_rows

   subroutine test_w_rows(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_wrows_work_t) :: wk
      real(dp), allocatable :: rows(:, :), da(:), xa(:), db(:), xb(:), dc(:), xc(:), t20(:, :, :, :), dd(:), xd(:)
      type(trc_rccsd_ints_t) :: own
      type(trc_rccsd_ints_options_t) :: bopts
      real(dp) :: gap, gap_own
      logical :: whole_absent
      integer :: ik, k, r, no, nv, na, stat
      integer(int64) :: nf1, nr, np1, np2
      logical :: ok, refused

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      gap = 0.0_dp
      gap_own = 0.0_dp
      whole_absent = .true.
      refused = .false.
      bopts%nalpha = nocc
      bopts%nbeta = nocc
      bopts%nfrozen = MOL_NFROZEN(WATER)
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         do r = 0, k - 1
            sl = rank_slab(lay, nv, k, r)
            na = sl%ncol
            if (na == 0) cycle
            call rccsd_w_wring_rows_sizes(no, nv, ints%naux, na, nf1, nr, np1, np2)
            allocate (wk%f1(nf1), wk%r(nr), wk%p1(np1), wk%p2(np2), da(nr), xa(nr), db(nr), xb(nr), dc(nr), xc(nr))
            !$acc enter data create(wk%f1, wk%r, wk%p1, wk%p2, da, xa, db, xb, dc, xc)
            call rccsd_w_wring_rows(ints, amps, sl, wk, la, da, xa)
            refused = refused .or. wk%status%has_error()
            ! the slab route: the b packs read `t2own`; the whole device t2 is poisoned in every column for the call
            call amps%own_init(na, ok)
            call amps%own_from_host(sl)
            t20 = amps%t2
            amps%t2 = 1.0e30_dp
            !$acc update device(amps%t2)
            call rccsd_w_wring_rows(ints, amps, sl, wk, la, dc, xc)
            refused = refused .or. wk%status%has_error()
            amps%t2 = t20
            !$acc update device(amps%t2)
            call amps%own_free()
            call rccsd_ints_keep_rows(ints, sl, rows, stat)
            call rccsd_w_wring_rows(ints, amps, sl, wk, la, db, xb, rows)
            refused = refused .or. wk%status%has_error() .or. stat /= 0
            !$acc update self(da, xa, db, xb, dc, xc)
            gap = max(gap, maxval(abs(da - db)), maxval(abs(xa - xb)), maxval(abs(da - dc)), maxval(abs(xa - xc)))
            call rccsd_ints_drop_rows(rows)
            ! the slab route's integrals: ovov and oovv only as this rank's columns, so the (ov|ov) the sum over d needs for
            ! every d is formed from b_ov inside `amplitude_rows`; the rows are the whole form's
            bopts%own_cols = .true.
            bopts%own = sl
            call own%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
            refused = refused .or. own%status%has_error()
            whole_absent = whole_absent .and. own%own_cols .and. size(own%ovov, 4) == na .and. size(own%oovv, 4) == na
            allocate (dd(nr), xd(nr))
            !$acc enter data create(dd, xd)
            call amps%own_init(na, ok)
            call amps%own_from_host(sl)
            amps%t2 = 1.0e30_dp
            ! the stages read b_oo and b_ov, not ooov: poisoned whole for the call
            own%ooov = 1.0e30_dp
            !$acc update device(amps%t2, own%ooov)
            call rccsd_ints_keep_rows(own, sl, rows, stat)
            call rccsd_w_wring_rows(own, amps, sl, wk, la, dd, xd, rows)
            refused = refused .or. wk%status%has_error() .or. stat /= 0
            amps%t2 = t20
            !$acc update device(amps%t2)
            call amps%own_free()
            call rccsd_ints_drop_rows(rows)
            !$acc update self(dd, xd)
            gap_own = max(gap_own, maxval(abs(da - dd)), maxval(abs(xa - xd)))
            !$acc exit data delete(dd, xd)
            deallocate (dd, xd)
            call own%release()
            !$acc exit data delete(wk%f1, wk%r, wk%p1, wk%p2, da, xa, db, xb, dc, xc)
            deallocate (wk%f1, wk%r, wk%p1, wk%p2, da, xa, db, xb, dc, xc)
         end do
      end do
      call check(error, .not. refused .and. whole_absent .and. gap_own < TOL, "rows of D and Wvovo with ovov and oovv held "// &
                 "only as the rank's columns (no whole o^2 v^2 array; t2 and ooov poisoned) against the whole "// &
                 "form: "//to_string(gap_own, "es9.2"))
      if (allocated(error)) return
      call check(error, .not. refused .and. gap < TOL, "rows of D and Wvovo from vv_rows and from the own columns of t2 (the whole poisoned) against the whole b_vv: "// &
                 to_string(gap, "es9.2"))
      call amps%release()
      call ints%release()
   end subroutine test_w_rows

   subroutine test_w_exchange(error)
      !! At t1 = 0 the stage terms of the rows vanish, so D and Wvovo of t2 minus those of t2 = 0 are exactly
      !! D(al,i,k,c) = sum_{l d} [2 (ld|kc) - (lc|kd)] b1(l,d,i,a) and Wvovo(al,i,k,c) = sum_{l d} (lc|kd) b3(l,d,i,a), with
      !! b1 = t2(i,l,a,d) - 1/2 t2(i,l,d,a), b3 = -1/2 t2(i,l,d,a): a host loop over (ia|jb) = sum_P b_ov b_ov, independent of
      !! the panels `amplitude_rows` forms. Both branches of `pack_b_batch` are run: the whole t2, and the slab route's `t2own`
      !! with the whole t2 poisoned (device and host) for the call
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_wrows_work_t) :: wk
      real(dp), allocatable :: g(:, :, :, :), bov(:, :), da(:), xa(:), d0(:), x0(:), da2(:), xa2(:), t20(:, :, :, :), t10(:, :)
      real(dp) :: gap, scale, sd, sx, b1, b3
      integer :: ik, k, r, no, nv, na, al, a, i, kk, c, l, d, pos
      integer(int64) :: nf1, nr, np1, np2
      logical :: ok, refused

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      allocate (bov(no*nv, ints%naux))
      bov = reshape(ints%b_ov, [no*nv, ints%naux])
      allocate (g(no, nv, no, nv))
      g = reshape(matmul(bov, transpose(bov)), [no, nv, no, nv])
      t20 = amps%t2
      t10 = amps%t1
      gap = 0.0_dp
      scale = 0.0_dp
      refused = .false.
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         do r = 0, k - 1
            sl = rank_slab(lay, nv, k, r)
            na = sl%ncol
            if (na == 0) cycle
            call rccsd_w_wring_rows_sizes(no, nv, ints%naux, na, nf1, nr, np1, np2)
            allocate (wk%f1(nf1), wk%r(nr), wk%p1(np1), wk%p2(np2), da(nr), xa(nr), d0(nr), x0(nr), da2(nr), xa2(nr))
            !$acc enter data create(wk%f1, wk%r, wk%p1, wk%p2, da, xa, d0, x0, da2, xa2)
            amps%t1 = 0.0_dp
            amps%t2 = t20
            !$acc update device(amps%t1, amps%t2)
            call rccsd_w_wring_rows(ints, amps, sl, wk, la, da, xa)
            refused = refused .or. wk%status%has_error()
            amps%t2 = 0.0_dp
            !$acc update device(amps%t2)
            call rccsd_w_wring_rows(ints, amps, sl, wk, la, d0, x0)
            refused = refused .or. wk%status%has_error()
            ! the slab route: the b packs read `t2own`, the whole t2 is poisoned
            amps%t2 = t20
            call amps%own_init(na, ok)
            call amps%own_from_host(sl)
            amps%t2 = 1.0e30_dp
            !$acc update device(amps%t2)
            call rccsd_w_wring_rows(ints, amps, sl, wk, la, da2, xa2)
            refused = refused .or. wk%status%has_error() .or. .not. ok
            amps%t2 = t20
            !$acc update device(amps%t2)
            call amps%own_free()
            !$acc update self(da, xa, d0, x0, da2, xa2)
            do al = 1, na
               a = sl%global(al)
               do c = 1, nv
                  do kk = 1, no
                     do i = 1, no
                        sd = 0.0_dp
                        sx = 0.0_dp
                        do d = 1, nv
                           do l = 1, no
                              b1 = t20(i, l, a, d) - 0.5_dp*t20(i, l, d, a)
                              b3 = -0.5_dp*t20(i, l, d, a)
                              sd = sd + (2.0_dp*g(l, d, kk, c) - g(l, c, kk, d))*b1
                              sx = sx + g(l, c, kk, d)*b3
                           end do
                        end do
                        pos = al + na*((i - 1) + no*((kk - 1) + no*(c - 1)))
                        gap = max(gap, abs(da(pos) - d0(pos) - sd), abs(xa(pos) - x0(pos) - sx), &
                                 abs(da2(pos) - d0(pos) - sd), abs(xa2(pos) - x0(pos) - sx))
                        scale = max(scale, abs(sd), abs(sx))
                     end do
                  end do
               end do
            end do
            !$acc exit data delete(wk%f1, wk%r, wk%p1, wk%p2, da, xa, d0, x0, da2, xa2)
            deallocate (wk%f1, wk%r, wk%p1, wk%p2, da, xa, d0, x0, da2, xa2)
         end do
      end do
      amps%t1 = t10
      amps%t2 = t20
      !$acc update device(amps%t1, amps%t2)
      call check(error, .not. refused .and. scale > 1.0e-3_dp .and. gap < 1.0e-12_dp, "the amplitude terms of D and Wvovo "// &
                 "against the host formula over the whole (ov|ov): "//to_string(gap, "es9.2")//" (largest term "// &
                 to_string(scale, "es9.2")//")")
      call amps%release()
      call ints%release()
   end subroutine test_w_exchange

   subroutine test_t1(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_ladder_options_t) :: lopts
      real(dp), allocatable :: tw(:), tr(:), t1new(:)
      real(dp) :: gap, scale
      integer :: ik, k, r, no, nv, stat
      logical :: pass

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      lopts%form = RCCSD_LADDER_HALF
      allocate (tw(no*nv), tr(no*nv), t1new(no*nv))
      !$acc enter data create(t1new)
      gap = 0.0_dp
      scale = 0.0_dp
      pass = .true.
      do ik = 1, size(KS)
         k = KS(ik)
         tw = 0.0_dp
         tr = 0.0_dp
         do r = 0, k - 1
            call upd%init(ints, lopts, follower=r > 0, split=trc_rccsd_split_t(k, r), lend=.false.)
            if (upd%status%has_error()) then
               pass = .false.
               exit
            end if
            call rccsd_inter_build_tau(ints, amps, upd%inter, upd%scr)
            ! the whole-b_vv partial (no vv_rows yet)
            t1new = 0.0_dp
            !$acc update device(t1new)
            call rccsd_update_t1_partial(upd, ints, t1new, la)
            !$acc update self(t1new)
            tw = tw + t1new
            ! the same partial from the rows
            call rccsd_ints_keep_rows(ints, upd%slab, upd%vv_rows, stat)
            if (stat /= 0) pass = .false.
            t1new = 0.0_dp
            !$acc update device(t1new)
            call rccsd_update_t1_partial(upd, ints, t1new, la)
            !$acc update self(t1new)
            tr = tr + t1new
            call upd%release()
         end do
         if (.not. pass) exit
         gap = max(gap, maxval(abs(tw - tr)))
         scale = max(scale, maxval(abs(tw)))
      end do
      !$acc exit data delete(t1new)
      call check(error, pass .and. gap < TOL .and. scale > 1.0e-3_dp, "the T1 partials from the rows, summed over ranks, "// &
                 "against the whole b_vv: "//to_string(gap, "es9.2")//" (largest element "//to_string(scale, "es9.2")// &
                 "; a refused update: "//upd%status%get_message()//")")
      call amps%release()
      call ints%release()
   end subroutine test_t1

   subroutine test_t1_own_slab(error)
      !! Each rank's T1 partial from the rows, with tau's columns outside its slab overwritten by a huge number, summed over the
      !! ranks, against the sum of the whole-b_vv partials of the unpoisoned tau (which read the whole of tau): equal, so the rows
      !! form reads only the slab's own columns of tau. A read of another column moves the result by about 1e30
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_ladder_options_t) :: lopts
      real(dp), allocatable :: t1new(:), whole(:), rows(:), tau0(:, :, :, :)
      real(dp) :: gap, scale
      integer :: ik, k, r, no, nv, stat, b
      logical :: pass

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      lopts%form = RCCSD_LADDER_HALF
      allocate (t1new(no*nv), whole(no*nv), rows(no*nv), tau0(no, no, nv, nv))
      !$acc enter data create(t1new)
      gap = 0.0_dp
      scale = 0.0_dp
      pass = .true.
      do ik = 1, size(KS)
         k = KS(ik)
         whole = 0.0_dp
         rows = 0.0_dp
         do r = 0, k - 1
            call upd%init(ints, lopts, follower=r > 0, split=trc_rccsd_split_t(k, r), lend=.false.)
            if (upd%status%has_error()) then
               pass = .false.
               exit
            end if
            call rccsd_inter_build_tau(ints, amps, upd%inter, upd%scr)
            ! the whole-b_vv partial of the true tau
            t1new = 0.0_dp
            !$acc update device(t1new)
            call rccsd_update_t1_partial(upd, ints, t1new, la)
            !$acc update self(t1new)
            whole = whole + t1new
            ! the rows form on tau with the columns outside the slab destroyed
            call rccsd_ints_keep_rows(ints, upd%slab, upd%vv_rows, stat)
            if (stat /= 0) pass = .false.
            !$acc update self(upd%inter%tau)
            tau0 = upd%inter%tau
            do b = 1, nv
               if (upd%slab%local(b) == 0) upd%inter%tau(:, :, :, b) = 1.0e30_dp
            end do
            !$acc update device(upd%inter%tau)
            t1new = 0.0_dp
            !$acc update device(t1new)
            call rccsd_update_t1_partial(upd, ints, t1new, la)
            !$acc update self(t1new)
            upd%inter%tau = tau0
            !$acc update device(upd%inter%tau)
            rows = rows + t1new
            call upd%release()
         end do
         if (.not. pass) exit
         ! the ranks' partials cut the sums differently (rows c against d): only their sums over the ranks are the same
         gap = max(gap, maxval(abs(rows - whole)))
         scale = max(scale, maxval(abs(whole)))
      end do
      !$acc exit data delete(t1new)
      call check(error, pass .and. gap < TOL .and. scale > 1.0e-3_dp, "the T1 partials from the rows on a tau poisoned "// &
                 "outside the slab against the whole-b_vv partials: "//to_string(gap, "es9.2")//" (largest element "// &
                 to_string(scale, "es9.2")//"; a refused update: "//upd%status%get_message()//")")
      call amps%release()
      call ints%release()
   end subroutine test_t1_own_slab

   subroutine test_t1_needs_symmetry(error)
      !! The T1 partials from the raw rows read tau through its pair symmetry, so an update told its tau is not symmetric refuses
      !! them with a status and adds nothing
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_ladder_options_t) :: lopts
      real(dp), allocatable :: t1new(:)
      integer :: stat
      logical :: refused, untouched, accepted

      call ensure_computed()
      call build_ints(ints, amps)
      lopts%form = RCCSD_LADDER_HALF
      allocate (t1new(ints%no*ints%nv))
      !$acc enter data create(t1new)
      call upd%init(ints, lopts, follower=.true., split=trc_rccsd_split_t(2, 1), lend=.false.)
      call rccsd_inter_build_tau(ints, amps, upd%inter, upd%scr)
      call rccsd_ints_keep_rows(ints, upd%slab, upd%vv_rows, stat)
      t1new = 7.0_dp
      !$acc update device(t1new)
      upd%tau_symmetric = .false.
      call upd%scr%status%clear()
      call rccsd_update_t1_partial(upd, ints, t1new, la)
      refused = upd%scr%status%has_error()
      !$acc update self(t1new)
      untouched = all(t1new == 7.0_dp)
      upd%tau_symmetric = .true.
      call upd%scr%status%clear()
      call rccsd_update_t1_partial(upd, ints, t1new, la)
      accepted = .not. upd%scr%status%has_error()
      !$acc exit data delete(t1new)
      call check(error, stat == 0 .and. refused .and. untouched .and. accepted, "rows with tau_symmetric false are refused and "// &
                 "change nothing; with it true they run")
      call upd%release()
      call amps%release()
      call ints%release()
   end subroutine test_t1_needs_symmetry

   subroutine test_lvv(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_inter_t) :: inter
      type(trc_rccsd_scratch_t) :: whole, scr
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      real(dp), allocatable :: rows(:, :), part(:), part2(:), sum_part(:), n1w(:), n1r(:)
      real(dp) :: gap, gap_n1, gap_chunk
      integer :: ik, k, r, no, nv, naux, al, a, stat, nov, ip
      logical :: ok, refused

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      nov = no*nv
      call inter%init(no, nv)
      call whole%init(ints)
      call rccsd_inter_one_particle(ints, amps, inter, whole, la)
      call inter%pull()
      allocate (part(nv*nv), part2(nv*nv), sum_part(nv*nv), n1w(nov*naux), n1r(nov*naux))
      !$acc update self(whole%n1)
      n1w = whole%n1
      gap = 0.0_dp
      gap_n1 = 0.0_dp
      gap_chunk = 0.0_dp
      refused = .false.
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         sum_part = 0.0_dp
         do r = 0, k - 1
            sl = rank_slab(lay, nv, k, r)
            if (sl%ncol == 0) cycle
            call scr%init(ints, slab=sl)
            call rccsd_ints_keep_rows(ints, sl, rows, stat)
            refused = refused .or. stat /= 0 .or. scr%status%has_error()
            call rccsd_inter_lvv_part(ints, amps, scr, la, rows, part)
            refused = refused .or. scr%status%has_error()
            sum_part = sum_part + part
            ! b_ov packed in chunks of 3 columns c (here v = 19: one chunk of the default holds them all): the same partial
            call rccsd_inter_lvv_part(ints, amps, scr, la, rows, part2, chunk=3)
            refused = refused .or. scr%status%has_error()
            gap_chunk = max(gap_chunk, maxval(abs(part2 - part)))
            call rccsd_inter_n1_rows(ints, amps, scr, la, rows)
            refused = refused .or. scr%status%has_error()
            !$acc update self(scr%n1)
            n1r = scr%n1
            ! N1 of the own columns is (o, ncol, naux): column al of the slab is the whole N1's column a
            do al = 1, sl%ncol
               a = sl%global(al)
               do ip = 0, naux - 1
                  gap_n1 = max(gap_n1, maxval(abs(n1r(1 + no*(al - 1) + no*sl%ncol*ip:no*al + no*sl%ncol*ip) - &
                                                  n1w(1 + no*(a - 1) + nov*ip:no*a + nov*ip))))
               end do
            end do
            call rccsd_ints_drop_rows(rows)
            call scr%release()
         end do
         gap = max(gap, maxval(abs(reshape(inter%fvv, [nv*nv]) + sum_part - reshape(inter%lvv, [nv*nv]))))
      end do
      call check(error, .not. refused .and. gap < TOL .and. gap_n1 < TOL .and. gap_chunk < TOL, "Lvv = Fvv + sum of the partials from the rows: "// &
                 to_string(gap, "es9.2")//", N1 on the slab's columns: "//to_string(gap_n1, "es9.2")//", chunked: "//to_string(gap_chunk, "es9.2"))
      call inter%release()
      call whole%release()
      call amps%release()
      call ints%release()
   end subroutine test_lvv

end module check_rccsd_vv_rows_suite

program check_rccsd_vv_rows
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_vv_rows_suite, only: collect_check_rccsd_vv_rows
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_vv_rows, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0,a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_vv_rows
