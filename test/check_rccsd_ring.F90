module check_rccsd_ring_suite
   !!
   !! The ring terms of the RI-CCSD T2 equation in the regrouped form (two (o v)^3 GEMMs where the PySCF lines take three, and
   !! two for W where Wvoov and Wvovo took three), on water cc-pVDZ with cc-pVDZ-RIFIT (frozen core 1, o = 4, v = 19) and
   !! random amplitudes with NO pair symmetry (the identities do not need it):
   !!   1 `rccsd_w_wring`: its Wvovo equals `rccsd_w_wvovo`'s, and the buffer it leaves in `w%wvoov` is
   !!     D(a,i,k,c) = 2 Wvoov(a,k,i,c) - Wvovo(a,k,c,i) of the reference routines `rccsd_w_wvoov` and `rccsd_w_wvovo`
   !!   2 `rccsd_slab_ring_terms` fed that W equals the three-term ring sum of the PySCF lines, written out with host loops from
   !!     the reference Wvoov and Wvovo, over the whole range (the two-GEMM form) and over the slabs of 3 and 5 ranks (the
   !!     partial form)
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
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t, rccsd_layout_dslab_full
   use trc_rccsd_slab, only: trc_rccsd_slab_work_t, rccsd_slab_ring_terms
   use trc_rccsd_w, only: trc_rccsd_w_t, trc_rccsd_wscratch_t, rccsd_w_wvoov, rccsd_w_wvovo, rccsd_w_wring
   use rccsd_test_support, only: MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_ring

   integer, parameter :: WATER = 1
   real(dp), parameter :: TOL = 1.0e-14_dp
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
                  new_unittest("the regrouped rings equal the three-term sum of the PySCF lines", test_rings) &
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

   subroutine build_system(ints, amps, ws, wref, wnew)
      !! The integrals, fixed non-symmetric amplitudes on the device, the scratch, and W of the reference routines (`wref`) and of
      !! `rccsd_w_wring` (`wnew`), both pulled to the host
      type(trc_rccsd_ints_t), intent(out) :: ints
      type(trc_rccsd_amps_t), intent(out) :: amps
      type(trc_rccsd_wscratch_t), intent(out) :: ws
      type(trc_rccsd_w_t), intent(out) :: wref, wnew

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
      ! the three terms of the PySCF lines, unsymmetrised, c(i,j,a,b)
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
