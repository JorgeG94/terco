module check_rccsd_bt_suite
   !!
   !! The half-form ladder with its dressed factor bt formed IN PLACE of the device copy of `ints%b_vv`
   !! (`trc_rccsd_ladder_options_t%bt_in_place`, src/post_hf/ccsd/trc_rccsd_ladder.F90), on water cc-pVDZ with cc-pVDZ-RIFIT
   !! (frozen core 1, o = 4, v = 19) and fixed amplitudes:
   !!   1 the scratch holds no bt and asks for v^2 naux doubles less
   !!   2 the dressed ladder equals the one built on a bt of the scratch's own (the same GEMMs on the same numbers in
   !!     another buffer: tolerance 1e-14, measured 0)
   !!   3 afterwards the device copy of b_vv is the host copy, bit for bit (it is restored by a copy), after a whole build
   !!     and after a share's partial build
   !! Check 3 is what a missing or partial restore fails; check 2 what a ladder run on the undressed block fails.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_set_cap
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t, trc_rccsd_scratch_t, rccsd_inter_build_tau
   use trc_rccsd_ladder, only: trc_rccsd_ladder_t, trc_rccsd_lscratch_t, trc_rccsd_ladder_options_t, RCCSD_LADDER_HALF, &
                               rccsd_ladder_build, rccsd_ladder_partial
   use rccsd_test_support, only: MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_bt

   integer, parameter :: WATER = 1
   real(dp), parameter :: TOL = 1.0e-14_dp
   logical :: computed = .false.
   type(trc_basis_t) :: bas, aux
   type(trc_pairlist_t) :: pl
   type(trc_scf_result_t) :: res
   type(trc_linalg_t) :: la
   integer :: nocc = 0

contains

   subroutine collect_check_rccsd_bt(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("the ladder on bt formed in place of b_vv, b_vv restored", test_in_place)]
   end subroutine collect_check_rccsd_bt

   subroutine ensure_computed()
      integer, allocatable :: zint(:)
      integer :: dev
      logical :: supported

      if (computed) return
      dev = trc_bind_device(0)
      call load_molecule(WATER, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_bt: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      call run_scf(bas, nocc, res)
      call la%init(2)
      computed = .true.
   end subroutine ensure_computed

   function device_differs(ints, keep) result(worst)
      !! max |device copy of b_vv - keep|: the device copy is read into the host array, which is then put back
      type(trc_rccsd_ints_t), intent(inout) :: ints
      real(dp), intent(in) :: keep(:, :)
      real(dp) :: worst

      !$acc update self(ints%b_vv)
      worst = maxval(abs(ints%b_vv - keep))
      ints%b_vv = keep
   end function device_differs

   subroutine test_in_place(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_inter_t) :: inter
      type(trc_rccsd_scratch_t) :: scr
      type(trc_rccsd_lscratch_t) :: ls_own, ls_in
      type(trc_rccsd_ladder_t) :: lad
      type(trc_rccsd_ints_options_t) :: bopts
      type(trc_rccsd_ladder_options_t) :: lopts
      real(dp), allocatable :: keep(:, :), h_own(:, :, :, :), p_own(:, :, :, :)
      real(dp) :: gap, pgap, dev1, dev2, scale
      integer(int64) :: saved
      integer :: i, j, a, b, no, nv
      logical :: no_bt, in_place

      call ensure_computed()
      bopts%nalpha = nocc
      bopts%nbeta = nocc
      bopts%nfrozen = MOL_NFROZEN(WATER)
      call device_memory_set_cap(0_int64)
      call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
      no = ints%no
      nv = ints%nv
      call amps%init(no, nv)
      do a = 1, nv
         do i = 1, no
            amps%t1(i, a) = 0.1_dp*sin(1.3_dp*real(i, dp) + 0.7_dp*real(a, dp))
         end do
      end do
      ! pair-symmetric t2, as every production tau is: t2(i,j,a,b) = t2(j,i,b,a)
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  amps%t2(i, j, a, b) = 0.05_dp*(sin(1.1_dp*real(i, dp) + 0.37_dp*real(a, dp))* &
                                                 sin(1.1_dp*real(j, dp) + 0.37_dp*real(b, dp)) + &
                                                 cos(0.9_dp*real(i + j, dp))*cos(0.23_dp*real(a + b, dp)))
               end do
            end do
         end do
      end do
      call amps%push()
      call inter%init(no, nv)
      call scr%init(ints, tau_only=.true.)
      call rccsd_inter_build_tau(ints, amps, inter, scr)
      if (scr%status%has_error()) error stop "check_rccsd_bt: tau: "//scr%status%get_message()
      keep = ints%b_vv

      lopts%form = RCCSD_LADDER_HALF
      lopts%d_batch = 2
      lopts%bt_in_place = -1
      call ls_own%init(ints, lopts)
      if (ls_own%status%has_error()) error stop "check_rccsd_bt: scratch: "//ls_own%status%get_message()
      lopts%bt_in_place = 1
      call ls_in%init(ints, lopts)
      if (ls_in%status%has_error()) error stop "check_rccsd_bt: scratch in place: "//ls_in%status%get_message()
      ! a host build has one copy of b_vv and keeps bt whatever is asked (trc_rccsd_ladder, `lscratch_init`): there the
      ! two scratches are the same and the checks below hold trivially, which is what such a build must do
      in_place = ls_in%bt_in_place
      if (in_place) then
         no_bt = .not. allocated(ls_in%bt) .and. allocated(ls_own%bt)
      else
         no_bt = allocated(ls_in%bt) .and. allocated(ls_own%bt)
      end if
      saved = ls_own%bytes - ls_in%bytes
      call lad%init(no, nv)

      ! the whole build, both ways
      call rccsd_ladder_build(ints, amps, inter, lad, ls_own, la, tau_symmetric=.true.)
      if (ls_own%status%has_error()) error stop "check_rccsd_bt: build: "//ls_own%status%get_message()
      call lad%pull()
      h_own = lad%h
      call rccsd_ladder_build(ints, amps, inter, lad, ls_in, la, tau_symmetric=.true.)
      if (ls_in%status%has_error()) error stop "check_rccsd_bt: build in place: "//ls_in%status%get_message()
      call lad%pull()
      gap = maxval(abs(lad%h - h_own))
      scale = maxval(abs(h_own))
      dev1 = device_differs(ints, keep)

      ! a share's partial build (what a rank runs), both ways
      ls_own%d_lo = 3
      ls_own%d_hi = nv - 2
      ls_in%d_lo = 3
      ls_in%d_hi = nv - 2
      call rccsd_ladder_partial(ints, amps, inter, lad, ls_own, la, tau_symmetric=.true.)
      if (ls_own%status%has_error()) error stop "check_rccsd_bt: partial: "//ls_own%status%get_message()
      call lad%pull()
      p_own = lad%h
      call rccsd_ladder_partial(ints, amps, inter, lad, ls_in, la, tau_symmetric=.true.)
      if (ls_in%status%has_error()) error stop "check_rccsd_bt: partial in place: "//ls_in%status%get_message()
      call lad%pull()
      pgap = maxval(abs(lad%h - p_own))
      dev2 = device_differs(ints, keep)

      ! the releases run on every path (no finalizers)
      call lad%release()
      call ls_in%release()
      call ls_own%release()
      call scr%release()
      call inter%release()
      call amps%release()
      call ints%release()

      call check(error, no_bt, "in place: the scratch holds no bt, the other one does (a host build: both do)")
      if (allocated(error)) return
      call check(error, saved == merge(8_int64*nv*nv*size(keep, 2, kind=int64), 0_int64, in_place), &
                 "in place: the scratch asks for v^2 naux doubles less ("//to_string(saved)//" bytes; none on a host build)")
      if (allocated(error)) return
      call check(error, scale > 1.0e-3_dp, "the ladder is not trivially small (max "//to_string(scale, "es9.2")//")")
      if (allocated(error)) return
      call check(error, gap <= TOL, "the dressed ladder in place equals the one on its own bt: max abs difference "// &
                 to_string(gap, "es9.2"))
      if (allocated(error)) return
      call check(error, pgap <= TOL, "a share's partial ladder in place equals the one on its own bt: max abs difference "// &
                 to_string(pgap, "es9.2"))
      if (allocated(error)) return
      call check(error, dev1 == 0.0_dp, "b_vv on the device is the host copy after the build: max abs difference "// &
                 to_string(dev1, "es9.2"))
      if (allocated(error)) return
      call check(error, dev2 == 0.0_dp, "b_vv on the device is the host copy after a partial build: max abs difference "// &
                 to_string(dev2, "es9.2"))
   end subroutine test_in_place

end module check_rccsd_bt_suite

program check_rccsd_bt
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_bt_suite, only: collect_check_rccsd_bt
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_bt, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0,a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_bt
