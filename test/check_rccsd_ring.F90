module check_rccsd_ring_suite
   !!
   !! The ring terms of the RI-CCSD T2 equation in the regrouped form (two (o v)^3 GEMMs where the PySCF lines take three, and
   !! two for W where Wvoov and Wvovo took three), on water cc-pVDZ with cc-pVDZ-RIFIT (frozen core 1, o = 4, v = 19) and
   !! fixed amplitudes with NO pair symmetry (the identities of 1 and 2 do not need it; 3 reads the amplitudes through their pair
   !! symmetry t2(i,j,a,b) = t2(j,i,b,a), as the slab form does, and gets the symmetric ones):
   !!   1 `rccsd_w_wring`: its Wvovo equals `rccsd_w_wvovo`'s, and the buffer it leaves in `w%wvoov` is
   !!     D(a,i,k,c) = 2 Wvoov(a,k,i,c) - Wvovo(a,k,c,i) of the reference routines `rccsd_w_wvoov` and `rccsd_w_wvovo`
   !!   2 `rccsd_slab_ring_terms` fed that W equals the three-term ring sum of the PySCF lines, written out with host loops from
   !!     the reference Wvoov and Wvovo, over the whole range (the two-GEMM form) and over the slabs of 3 and 5 ranks (the
   !!     partial form)
   !!   3 `rccsd_w_wring_rows` and `rccsd_slab_ring_rows`, the per-rank form (no o^2 v^2 array): a slab's rows of D and Wvovo
   !!     equal the rows of the whole arrays, the ring terms of every rank's rows summed and symmetrised (S + S^T) equal c + c^T
   !!     of the three-term sum, and a work array one element short is refused with nothing written. The rows read t2 and oovv
   !!     in the slab's own last-index columns only (the b packs of `rccsd_w_wring_rows`, its vovo base), checked with those
   !!     columns outside the slab overwritten by 1e30. The ring rows read one last-index panel of t2 per batch of column
   !!     virtuals: `rccsd_slab_ring_rows_panel`, handed each panel alone (no whole t2 anywhere), summed equals the whole-t2
   !!     routine and a host loop of the unsymmetrised formula
   !! Rounding only (measured 1.1e-16 on the host, tolerance 1e-14 for 100x room): the two sides differ in the order of their sums. A wrong index or weight of any regrouped term moves the
   !! result at 1e-2 of its size.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_set_cap
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t, rccsd_layout_dslab_full, trc_rccsd_dims_t
   use trc_rccsd_slab, only: trc_rccsd_slab_work_t, rccsd_slab_ring_terms, rccsd_slab_ring_rows, &
                             rccsd_slab_ring_rows_panel, trc_rccsd_panel_t
   use trc_rccsd_w, only: trc_rccsd_w_t, trc_rccsd_wscratch_t, rccsd_w_wvoov, rccsd_w_wvovo, rccsd_w_wring, &
                          trc_rccsd_wrows_work_t, rccsd_w_wring_rows, rccsd_w_wring_rows_sizes
   use rccsd_test_support, only: MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_ring

   integer, parameter :: WATER = 1
   real(dp), parameter :: TOL = 1.0e-14_dp
   real(dp), parameter :: TOL_ROWS = 1.0e-13_dp  !! the rows and the per-rank rings sum in other orders (measured below)
   logical :: computed = .false.
   type(trc_basis_t) :: bas, aux
   type(trc_pairlist_t) :: pl
   type(trc_scf_result_t) :: res
   type(trc_linalg_t) :: la
   integer :: nocc = 0

contains

   subroutine collect_check_rccsd_ring(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("D = 2 Wvoov - Wvovo from one product, Wvovo unchanged", test_d_matrix), &
                  new_unittest("the regrouped rings equal the three-term sum of the PySCF lines", test_rings), &
                  new_unittest("the rows D and Wvovo of a slab equal the rows of the whole arrays", test_rows), &
                  new_unittest("the rings of the rows, summed over ranks and symmetrised, equal the whole", test_rows_rings), &
                  new_unittest("the ring rows read one last-index panel of t2 at a time", test_ring_panels), &
                  new_unittest("a work array one element short is refused and nothing is written", test_rows_refusal) &
                  ]
   end subroutine collect_check_rccsd_ring

   subroutine ensure_computed()
      integer, allocatable :: zint(:)
      integer :: dev
      logical :: supported

      if (computed) return
      dev = trc_bind_device(0)
      call load_molecule(WATER, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_ring: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      call run_scf(bas, nocc, res)
      call la%init(2)
      computed = .true.
   end subroutine ensure_computed

   subroutine build_system(ints, amps, ws, wref, wnew, symmetric)
      !! The integrals, fixed amplitudes on the device (non-symmetric unless `symmetric`: then t2(i,j,a,b) = t2(j,i,b,a) to the
      !! bit, as the slab form has them), the scratch, and W of the reference routines (`wref`) and of `rccsd_w_wring`
      !! (`wnew`), both pulled to the host
      type(trc_rccsd_ints_t), intent(out) :: ints
      type(trc_rccsd_amps_t), intent(out) :: amps
      type(trc_rccsd_wscratch_t), intent(out) :: ws
      type(trc_rccsd_w_t), intent(out) :: wref, wnew
      logical, intent(in), optional :: symmetric

      real(dp), allocatable :: h(:, :, :, :)

      type(trc_rccsd_ints_options_t) :: bopts
      integer :: i, j, a, b

      bopts%nalpha = nocc
      bopts%nbeta = nocc
      bopts%nfrozen = MOL_NFROZEN(WATER)
      call device_memory_set_cap(0_int64)
      call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
      call amps%init(ints%no, ints%nv)
      ! fixed amplitudes without the pair symmetry t2(i,j,a,b) = t2(j,i,b,a), the same on every run and compiler:
      ! incommensurate frequencies per index, so no two index permutations give the same value
      do a = 1, ints%nv
         do i = 1, ints%no
            amps%t1(i, a) = 0.1_dp*sin(1.3_dp*real(i, dp) + 0.7_dp*real(a, dp))
         end do
      end do
      do b = 1, ints%nv
         do a = 1, ints%nv
            do j = 1, ints%no
               do i = 1, ints%no
                  amps%t2(i, j, a, b) = 0.05_dp*sin(1.1_dp*real(i, dp) + 2.3_dp*real(j, dp) + 0.37_dp*real(a, dp) &
                                                    + 0.53_dp*real(b, dp))
               end do
            end do
         end do
      end do
      if (present(symmetric)) then
         if (symmetric) then
            h = amps%t2
            do b = 1, ints%nv
               do a = 1, ints%nv
                  do j = 1, ints%no
                     do i = 1, ints%no
                        amps%t2(i, j, a, b) = 0.5_dp*(h(i, j, a, b) + h(j, i, b, a))
                     end do
                  end do
               end do
            end do
         end if
      end if
      call amps%push()
      call ws%init(ints)
      if (ws%status%has_error()) error stop "check_rccsd_ring: W scratch: "//ws%status%get_message()
      call wref%init(ints%no, ints%nv)
      call wnew%init(ints%no, ints%nv)
      call rccsd_w_wvoov(ints, amps, wref, ws, la)
      if (ws%status%has_error()) error stop "check_rccsd_ring: wvoov: "//ws%status%get_message()
      call rccsd_w_wvovo(ints, amps, wref, ws, la)
      if (ws%status%has_error()) error stop "check_rccsd_ring: wvovo: "//ws%status%get_message()
      call rccsd_w_wring(ints, amps, wnew, ws, la)
      if (ws%status%has_error()) error stop "check_rccsd_ring: wring: "//ws%status%get_message()
      call wref%pull()
      call wnew%pull()
   end subroutine build_system

   subroutine three_term_sum(no, nv, wref, amps, cold)
      !! The three terms of the PySCF lines, unsymmetrised, c(i,j,a,b), from the reference Wvoov and Wvovo and the host t2
      integer, intent(in) :: no, nv
      type(trc_rccsd_w_t), intent(in) :: wref
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: cold(no, no, nv, nv)
      integer :: a, b, i, j, k, cc

      cold = 0.0_dp
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  do cc = 1, nv
                     do k = 1, no
                        cold(i, j, a, b) = cold(i, j, a, b) &
                                           + (2.0_dp*wref%wvoov(a, k, i, cc) - wref%wvovo(a, k, cc, i))*amps%t2(k, j, cc, b) &
                                           - wref%wvoov(a, k, i, cc)*amps%t2(k, j, b, cc) &
                                           - wref%wvovo(b, k, cc, i)*amps%t2(k, j, a, cc)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine three_term_sum

   subroutine rows_work_alloc(wk, no, nv, naux, na, short)
      !! The work arrays of `rccsd_w_wring_rows` for a slab of `na` columns, mapped; `short` = 1 .. 4 makes f1, r, p1 or p2
      !! one element too small
      type(trc_rccsd_wrows_work_t), intent(inout) :: wk
      integer, intent(in) :: no, nv, naux, na, short
      integer(int64) :: nf1, nr, np1, np2

      call rccsd_w_wring_rows_sizes(no, nv, naux, na, nf1, nr, np1, np2)
      allocate (wk%f1(nf1 - merge(1, 0, short == 1)), wk%r(nr - merge(1, 0, short == 2)))
      allocate (wk%p1(np1 - merge(1, 0, short == 3)), wk%p2(np2 - merge(1, 0, short == 4)))
      !$acc enter data create(wk%f1, wk%r, wk%p1, wk%p2)
   end subroutine rows_work_alloc

   subroutine rows_work_free(wk)
      type(trc_rccsd_wrows_work_t), intent(inout) :: wk

      if (allocated(wk%f1)) then
         !$acc exit data delete(wk%f1)
         deallocate (wk%f1)
      end if
      if (allocated(wk%r)) then
         !$acc exit data delete(wk%r)
         deallocate (wk%r)
      end if
      if (allocated(wk%p1)) then
         !$acc exit data delete(wk%p1)
         deallocate (wk%p1)
      end if
      if (allocated(wk%p2)) then
         !$acc exit data delete(wk%p2)
         deallocate (wk%p2)
      end if
   end subroutine rows_work_free

   subroutine ring_work_alloc(wk, no, nv, na, short)
      !! The ring's work arrays for a slab of `na` columns: w1 (o^2 v na), w3 (o^2 na^2), mapped
      type(trc_rccsd_slab_work_t), intent(inout) :: wk
      integer, intent(in) :: no, nv, na, short
      integer :: n1, n3

      n1 = no*no*nv*na
      n3 = no*no*na*na
      allocate (wk%w1(n1 - merge(1, 0, short == 1)), wk%w3(n3 - merge(1, 0, short == 3)))
      !$acc enter data create(wk%w1, wk%w3)
   end subroutine ring_work_alloc

   subroutine ring_work_free(wk)
      type(trc_rccsd_slab_work_t), intent(inout) :: wk

      if (allocated(wk%w1)) then
         !$acc exit data delete(wk%w1)
         deallocate (wk%w1)
      end if
      if (allocated(wk%w3)) then
         !$acc exit data delete(wk%w3)
         deallocate (wk%w3)
      end if
   end subroutine ring_work_free

   subroutine test_d_matrix(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_wscratch_t) :: ws
      type(trc_rccsd_w_t) :: wref, wnew
      real(dp) :: dd, dv, scale, want
      integer :: a, i, k, c, no, nv

      call ensure_computed()
      call build_system(ints, amps, ws, wref, wnew)
      no = ints%no
      nv = ints%nv
      dd = 0.0_dp
      scale = 0.0_dp
      do c = 1, nv
         do k = 1, no
            do i = 1, no
               do a = 1, nv
                  want = 2.0_dp*wref%wvoov(a, k, i, c) - wref%wvovo(a, k, c, i)
                  ! wnew%wvoov holds D(a,i,k,c) as the (nv, no, no, nv) array it is
                  dd = max(dd, abs(wnew%wvoov(a, i, k, c) - want))
                  scale = max(scale, abs(want))
               end do
            end do
         end do
      end do
      dv = maxval(abs(wnew%wvovo - wref%wvovo))
      ! the releases below run on every path: these types have no finalizer, and a mapping left behind by a failed
      ! check would be found "present" at a reused address by the next test
      call check(error, scale > 1.0e-3_dp, "D is not trivially small (max |D| "//to_string(scale, "es9.2")//")")
      if (.not. allocated(error)) then
         call check(error, dd < TOL, "D equals 2 Wvoov - Wvovo of the reference routines: max abs difference "// &
                    to_string(dd, "es9.2"))
      end if
      if (.not. allocated(error)) then
         call check(error, dv < TOL, "Wvovo of rccsd_w_wring equals rccsd_w_wvovo's: max abs difference "// &
                    to_string(dv, "es9.2"))
      end if
      call wref%release()
      call wnew%release()
      call ws%release()
      call amps%release()
      call ints%release()
   end subroutine test_d_matrix

   subroutine test_rings(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_wscratch_t) :: ws
      type(trc_rccsd_w_t) :: wref, wnew
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_slab_work_t) :: wk
      real(dp), allocatable :: cold(:, :, :, :), c(:, :, :, :)
      real(dp) :: gap, scale
      integer, parameter :: KS(3) = [1, 3, 5]
      integer :: ik, r, bl, b, a, i, j, k, cc, no, nv, nb
      logical :: ok

      call ensure_computed()
      call build_system(ints, amps, ws, wref, wnew)
      no = ints%no
      nv = ints%nv
      allocate (cold(no, no, nv, nv))
      call amps%pull()
      call three_term_sum(no, nv, wref, amps, cold)
      scale = maxval(abs(cold))
      call check(error, scale > 1.0e-4_dp, "the ring sum is not trivially small (max "//to_string(scale, "es9.2")//")")
      allocate (wk%w1(no*no*nv*nv), wk%w2(no*no*nv*nv), wk%w3(no*no*nv*nv))
      !$acc enter data create(wk%w1, wk%w2, wk%w3)
      do ik = 1, size(KS)
         ! a failed scale check skips the slabs and falls to the releases, which run on every path
         if (allocated(error)) exit
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         do r = 0, k - 1
            sl = lay%dslab(r)
            if (k == 1) sl = rccsd_layout_dslab_full(nv)
            nb = sl%ncol
            if (nb == 0) cycle
            allocate (c(no, no, nv, nb))
            !$acc enter data create(c)
            call rccsd_slab_ring_terms(wnew, amps%t2, sl, wk, la, c)
            !$acc update self(c)
            !$acc exit data delete(c)
            gap = 0.0_dp
            do bl = 1, nb
               b = sl%global(bl)
               gap = max(gap, maxval(abs(c(:, :, :, bl) - cold(:, :, :, b))))
            end do
            deallocate (c)
            call check(error, gap < TOL, "rings of slab "//to_string(r)//" of "//to_string(k)//" ranks against the "// &
                       "three-term sum: max abs difference "//to_string(gap, "es9.2")//" (max term "//to_string(scale, "es9.2")//")")
            if (allocated(error)) exit
         end do
         if (allocated(error)) exit
      end do
      !$acc exit data delete(wk%w1, wk%w2, wk%w3)
      deallocate (wk%w1, wk%w2, wk%w3)
      call wref%release()
      call wnew%release()
      call ws%release()
      call amps%release()
      call ints%release()
   end subroutine test_rings

   subroutine test_rows(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_wscratch_t) :: ws
      type(trc_rccsd_w_t) :: wref, wnew
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_wrows_work_t) :: wk
      real(dp), allocatable :: da(:), xa(:), oovv0(:, :, :, :), ooov0(:, :, :, :), t20(:, :, :, :)
      real(dp) :: gd, gx
      integer, parameter :: KS(3) = [1, 3, 5]
      integer :: ik, r, al, a, i, k, c, kk, no, nv, na, p, b
      logical :: ok

      call ensure_computed()
      call build_system(ints, amps, ws, wref, wnew, symmetric=.true.)
      no = ints%no
      nv = ints%nv
      ! the rows read oovv and t2 in the slab's own last-index columns only (the vovo base, the b packs): the others are
      ! overwritten by 1e30 for each rank's call and restored after it
      oovv0 = ints%oovv
      ooov0 = ints%ooov
      t20 = amps%t2
      do ik = 1, size(KS)
         if (allocated(error)) exit
         kk = KS(ik)
         call lay%init(no, nv, kk, ok)
         do r = 0, kk - 1
            sl = lay%dslab(r)
            if (kk == 1) sl = rccsd_layout_dslab_full(nv)
            na = sl%ncol
            if (na == 0) cycle
            allocate (da(no*no*nv*na), xa(no*no*nv*na))
            da = 0.0_dp
            xa = 0.0_dp
            call rows_work_alloc(wk, no, nv, ints%naux, na, 0)
            do b = 1, nv
               if (sl%local(b) == 0) then
                  ints%oovv(:, :, :, b) = 1.0e30_dp
                  amps%t2(:, :, :, b) = 1.0e30_dp
               end if
            end do
            ! ooov is not read at all (the stages use b_oo and b_ov)
            ints%ooov = 1.0e30_dp
            !$acc update device(ints%oovv, amps%t2, ints%ooov)
            !$acc enter data copyin(da, xa)
            call rccsd_w_wring_rows(ints, amps, sl, wk, la, da, xa)
            !$acc update self(da, xa)
            !$acc exit data delete(da, xa)
            ints%oovv = oovv0
            ints%ooov = ooov0
            amps%t2 = t20
            !$acc update device(ints%oovv, ints%ooov, amps%t2)
            gd = 0.0_dp
            gx = 0.0_dp
            do c = 1, nv
               do k = 1, no
                  do i = 1, no
                     do al = 1, na
                        a = sl%global(al)
                        p = al + na*((i - 1) + no*((k - 1) + no*(c - 1)))
                        gd = max(gd, abs(da(p) - wnew%wvoov(a, i, k, c)))
                        gx = max(gx, abs(xa(p) - wnew%wvovo(a, k, c, i)))
                     end do
                  end do
               end do
            end do
            if (wk%status%has_error()) then
               call check(error, .false., "rccsd_w_wring_rows refused: "//wk%status%get_message())
            else
               call check(error, gd < TOL_ROWS .and. gx < TOL_ROWS, "rows of slab "//to_string(r)//" of "//to_string(kk)// &
                          " ranks (oovv and t2 poisoned outside the slab, ooov everywhere) against the whole D and Wvovo: max abs difference "// &
                          to_string(gd, "es9.2")//" (D), "// &
                          to_string(gx, "es9.2")//" (Wvovo)")
            end if
            call rows_work_free(wk)
            deallocate (da, xa)
            if (allocated(error)) exit
         end do
      end do
      call wref%release()
      call wnew%release()
      call ws%release()
      call amps%release()
      call ints%release()
   end subroutine test_rows

   subroutine test_rows_rings(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_wscratch_t) :: ws
      type(trc_rccsd_w_t) :: wref, wnew
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_wrows_work_t) :: wk
      type(trc_rccsd_slab_work_t) :: rk
      real(dp), allocatable :: da(:), xa(:), cold(:, :, :, :), sfull(:, :, :, :), sl_s(:, :, :, :), t20(:, :, :, :)
      real(dp) :: gap, scale
      integer, parameter :: KS(3) = [1, 3, 5]
      integer :: ik, r, bl, b, a, i, j, kk, no, nv, na
      logical :: ok, bad

      call ensure_computed()
      call build_system(ints, amps, ws, wref, wnew, symmetric=.true.)
      no = ints%no
      nv = ints%nv
      allocate (cold(no, no, nv, nv), sfull(no, no, nv, nv))
      call amps%pull()
      call three_term_sum(no, nv, wref, amps, cold)
      ! c + c^T, c^T(i,j,a,b) = c(j,i,b,a): what the update adds once S + S^T is formed
      scale = 0.0_dp
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  scale = max(scale, abs(cold(i, j, a, b) + cold(j, i, b, a)))
               end do
            end do
         end do
      end do
      call check(error, scale > 1.0e-4_dp, "the symmetrised ring sum is not trivially small (max "// &
                 to_string(scale, "es9.2")//")")
      do ik = 1, size(KS)
         if (allocated(error)) exit
         kk = KS(ik)
         call lay%init(no, nv, kk, ok)
         sfull = 0.0_dp
         bad = .false.
         do r = 0, kk - 1
            sl = lay%dslab(r)
            if (kk == 1) sl = rccsd_layout_dslab_full(nv)
            na = sl%ncol
            if (na == 0) cycle
            allocate (da(no*no*nv*na), xa(no*no*nv*na), sl_s(no, no, nv, na))
            da = 0.0_dp
            xa = 0.0_dp
            sl_s = 0.0_dp
            call rows_work_alloc(wk, no, nv, ints%naux, na, 0)
            call ring_work_alloc(rk, no, nv, na, 0)
            !$acc enter data copyin(da, xa, sl_s)
            ! the rows of D and Wvovo read t2 in the own columns only (`t2own`): the whole device t2 is poisoned for that call
            call amps%own_init(na, ok)
            call amps%own_from_host(sl)
            t20 = amps%t2
            amps%t2 = 1.0e30_dp
            !$acc update device(amps%t2)
            call rccsd_w_wring_rows(ints, amps, sl, wk, la, da, xa)
            amps%t2 = t20
            !$acc update device(amps%t2)
            call amps%own_free()
            if (.not. wk%status%has_error()) call rccsd_slab_ring_rows(trc_rccsd_dims_t(no, nv), da, xa, amps%t2, sl, rk, la, sl_s)
            !$acc update self(sl_s)
            !$acc exit data delete(da, xa, sl_s)
            if (wk%status%has_error() .or. rk%status%has_error()) bad = .true.
            do bl = 1, na
               sfull(:, :, :, sl%global(bl)) = sl_s(:, :, :, bl)
            end do
            call ring_work_free(rk)
            call rows_work_free(wk)
            deallocate (da, xa, sl_s)
         end do
         if (bad) then
            call check(error, .false., "a rows routine refused for "//to_string(kk)//" ranks")
            exit
         end if
         gap = 0.0_dp
         do b = 1, nv
            do a = 1, nv
               do j = 1, no
                  do i = 1, no
                     gap = max(gap, abs((sfull(i, j, a, b) + sfull(j, i, b, a)) - (cold(i, j, a, b) + cold(j, i, b, a))))
                  end do
               end do
            end do
         end do
         call check(error, gap < TOL_ROWS, "S + S^T from the rows of "//to_string(kk)//" ranks against c + c^T of the "// &
                    "three-term sum: max abs difference "//to_string(gap, "es9.2")//" (max term "//to_string(scale, "es9.2")//")")
      end do
      deallocate (cold, sfull)
      call wref%release()
      call wnew%release()
      call ws%release()
      call amps%release()
      call ints%release()
   end subroutine test_rows_rings

   subroutine test_ring_panels(error)
      !! `rccsd_slab_ring_rows` (whole t2 on the device) and `rccsd_slab_ring_rows_panel` summed over the batches of column
      !! virtuals, each handed ITS PANEL t2(:,:,:,a0:a0+nb-1) ALONE (the whole t2 is not on the device then), against a host loop
      !! of the formula of the routine's header with the unsymmetrised t2 reads t2(k,i,c,a), t2(k,i,a,c), t2(k,j,a,c) (the pair
      !! symmetric t2 the routines assume). Random da, xa and t2 (o = 3, v = 8), one to three ranks
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NO = 3, NV = 8
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_slab_work_t) :: rk
      real(dp), allocatable :: t2(:, :, :, :), h(:, :, :, :), da(:), xa(:), want(:, :, :, :), s1(:, :, :, :), s2(:, :, :, :)
      real(dp), allocatable :: pan(:, :, :, :)
      real(dp) :: g1, g2, scale
      integer :: k, r, na, a0, nb, i, j, a, bl, kk, c, p, q, nrow
      logical :: ok

      call ensure_computed()
      allocate (t2(NO, NO, NV, NV), h(NO, NO, NV, NV))
      call random_number(h)
      h = 0.5_dp*(h - 0.5_dp)
      do a = 1, NV
         do c = 1, NV
            do j = 1, NO
               do i = 1, NO
                  t2(i, j, a, c) = 0.5_dp*(h(i, j, a, c) + h(j, i, c, a))
               end do
            end do
         end do
      end do
      do k = 1, 3
         call lay%init(NO, NV, k, ok)
         do r = 0, k - 1
            sl = lay%dslab(r)
            if (k == 1) sl = rccsd_layout_dslab_full(NV)
            na = sl%ncol
            if (na == 0) cycle
            nrow = NO*NO*NV*na
            allocate (da(nrow), xa(nrow), want(NO, NO, NV, na), s1(NO, NO, NV, na), s2(NO, NO, NV, na))
            call random_number(da)
            call random_number(xa)
            da = da - 0.5_dp
            xa = xa - 0.5_dp
            want = 0.0_dp
            do bl = 1, na
               do a = 1, NV
                  do j = 1, NO
                     do i = 1, NO
                        do kk = 1, NO
                           do c = 1, NV
                              p = bl + na*((j - 1) + NO*((kk - 1) + NO*(c - 1)))
                              q = bl + na*((i - 1) + NO*((kk - 1) + NO*(c - 1)))
                              want(i, j, a, bl) = want(i, j, a, bl) &
                                                  + da(p)*(t2(kk, i, c, a) - 0.5_dp*t2(kk, i, a, c)) &
                                                  - 0.5_dp*xa(p)*t2(kk, i, a, c) - xa(q)*t2(kk, j, a, c)
                           end do
                        end do
                     end do
                  end do
               end do
            end do
            scale = maxval(abs(want))
            s1 = 0.0_dp
            s2 = 0.0_dp
            call ring_work_alloc(rk, NO, NV, na, 0)
            !$acc enter data copyin(da, xa, s1, s2)
            ! the whole-t2 routine
            !$acc enter data copyin(t2)
            call rccsd_slab_ring_rows(trc_rccsd_dims_t(NO, NV), da, xa, t2, sl, rk, la, s1)
            !$acc exit data delete(t2)
            ! the panel routine: a panel alone on the device per batch
            do a0 = 1, NV, na
               nb = min(na, NV - a0 + 1)
               allocate (pan(NO, NO, NV, nb))
               pan = t2(:, :, :, a0:a0 + nb - 1)
               !$acc enter data copyin(pan)
               call rccsd_slab_ring_rows_panel(trc_rccsd_panel_t(NO, NV, a0, nb), da, xa, pan, sl, rk, la, s2)
               !$acc exit data delete(pan)
               deallocate (pan)
            end do
            !$acc update self(s1, s2)
            !$acc exit data delete(da, xa, s1, s2)
            ok = .not. rk%status%has_error()
            call ring_work_free(rk)
            g1 = maxval(abs(s1 - want))
            g2 = maxval(abs(s2 - want))
            call check(error, ok .and. scale > 1.0e-2_dp .and. g1 < TOL_ROWS .and. g2 < TOL_ROWS .and. maxval(abs(s1 - s2)) < TOL, &
                       "ring rows of slab "//to_string(r)//" of "//to_string(k)//" ranks, whole t2: "//to_string(g1, "es9.2")// &
                       ", panel by panel: "//to_string(g2, "es9.2")//" against the host loop (largest term "// &
                       to_string(scale, "es9.2")//")")
            deallocate (da, xa, want, s1, s2)
            if (allocated(error)) return
         end do
      end do
   end subroutine test_ring_panels

   subroutine test_rows_refusal(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_wscratch_t) :: ws
      type(trc_rccsd_w_t) :: wref, wnew
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      type(trc_rccsd_wrows_work_t) :: wk
      type(trc_rccsd_slab_work_t) :: rk
      real(dp), allocatable :: da(:), xa(:), sl_s(:, :, :, :)
      integer :: short, no, nv, na
      logical :: ok

      call ensure_computed()
      call build_system(ints, amps, ws, wref, wnew, symmetric=.true.)
      no = ints%no
      nv = ints%nv
      call lay%init(no, nv, 3, ok)
      sl = lay%dslab(0)
      na = sl%ncol
      allocate (da(no*no*nv*na), xa(no*no*nv*na), sl_s(no, no, nv, na))
      !$acc enter data create(da, xa, sl_s)
      do short = 1, 4
         da = 7.0_dp
         xa = 7.0_dp
         !$acc update device(da, xa)
         call rows_work_alloc(wk, no, nv, ints%naux, na, short)
         call rccsd_w_wring_rows(ints, amps, sl, wk, la, da, xa)
         !$acc update self(da, xa)
         call rows_work_free(wk)
         call check(error, wk%status%has_error(), "rccsd_w_wring_rows refuses a work array "//to_string(short)// &
                    " one element short")
         if (.not. allocated(error)) then
            call check(error, all(da == 7.0_dp) .and. all(xa == 7.0_dp), "and writes nothing (short array "// &
                       to_string(short)//")")
         end if
         if (allocated(error)) exit
      end do
      if (.not. allocated(error)) then
         do short = 1, 3, 2
            sl_s = 7.0_dp
            !$acc update device(sl_s)
            call ring_work_alloc(rk, no, nv, na, short)
            call rccsd_slab_ring_rows(trc_rccsd_dims_t(no, nv), da, xa, amps%t2, sl, rk, la, sl_s)
            !$acc update self(sl_s)
            call ring_work_free(rk)
            call check(error, rk%status%has_error(), "rccsd_slab_ring_rows refuses wk%w"//to_string(short)// &
                       " one element short")
            if (.not. allocated(error)) then
               call check(error, all(sl_s == 7.0_dp), "and writes nothing (short array w"//to_string(short)//")")
            end if
            if (allocated(error)) exit
         end do
      end if
      !$acc exit data delete(da, xa, sl_s)
      deallocate (da, xa, sl_s)
      call wref%release()
      call wnew%release()
      call ws%release()
      call amps%release()
      call ints%release()
   end subroutine test_rows_refusal

end module check_rccsd_ring_suite

program check_rccsd_ring
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_ring_suite, only: collect_check_rccsd_ring
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_ring, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0,a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_ring
