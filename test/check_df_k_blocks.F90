module check_df_k_blocks_suite
   !!
   !! The density-fitted K in blocks of auxiliary functions (`df_jk_t`, src/scf/trc_scf_df.F90): G = J - K/2 from
   !! `build` with the block cut short (`qb_limit`, so a partial last block) against the same build in one block.
   !! The blocks only regroup the sum over auxiliary functions, so the two must agree to round-off. Cases: a
   !! random symmetric (indefinite) density, a positive semi-definite one (no negative factor), and the indefinite
   !! one with `nocc_hint` 2, so `build` needs more factors than the workspace was sized for and `grow_yz`
   !! re-derives the block size and reallocates. Each case asserts the block size it ran at, so the comparison
   !! cannot pass by comparing one block with itself.
   !!
   !! Water, Cartesian 6-31G*, def2-universal-jkfit. Skips (success) when the build's DF_LMAX_AUX is below the
   !! fit's. Run from test/.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_linalg, only: trc_linalg_t
   use trc_error, only: error_t
   use trc_scf_df, only: df_jk_t
   use trc_df_kernels, only: DF_LMAX_AUX
   use trc_basis_json, only: trc_basis_from_json
   use trc_test_basis, only: read_xyz
   implicit none
   private
   public :: collect_check_df_k_blocks

   real(dp), parameter :: TOL = 1.0e-12_dp
   !! Blocked against one block, relative to max|G|: the same terms summed in another order (measured on the
   !! host build, gfortran 15: 5e-15 to 1.4e-14 at max|G| 26 to 91).
   integer, parameter :: QB_SHORT = 7

contains

   subroutine collect_check_df_k_blocks(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("blocked K equals one-block K, indefinite density", test_indefinite), &
                   new_unittest("blocked K equals one-block K, positive semi-definite density", test_psd), &
                   new_unittest("blocked K equals one-block K after the factor workspace grows", test_grow)]
   end subroutine collect_check_df_k_blocks

   subroutine test_indefinite(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, "indefinite", .false., 0)
   end subroutine test_indefinite

   subroutine test_psd(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, "psd", .true., 0)
   end subroutine test_psd

   subroutine test_grow(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, "grow", .false., 2)
   end subroutine test_grow

   subroutine run_case(error, label, psd, hint)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      logical, intent(in) :: psd
      integer, intent(in) :: hint   !! nocc_hint for both objects, 0 for n/2
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_linalg_t) :: lp
      type(df_jk_t) :: blocked, whole
      type(error_t) :: err
      integer, allocatable :: at_z(:)
      real(dp), allocatable :: r(:, :), d(:, :), g_blk(:, :), g_one(:, :), x(:, :)
      integer :: nat, n, i, j, k, dev, seed
      real(dp) :: gmax

      dev = trc_bind_device(0)
      call read_xyz("water.xyz", nat, at_z, r)
      call trc_basis_from_json("basis_sets/6-31gs.json", nat, at_z, r, bas, err, force_cart=.true.)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call trc_basis_from_json("basis_sets/def2-universal-jkfit.json", nat, at_z, r, aux, err, force_cart=.true.)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      if (maxval(aux%sh_l) > DF_LMAX_AUX) then
         call global_logger%info("check_df_k_blocks: SKIP, def2-universal-jkfit needs a higher DF_LMAX_AUX")
         call aux%release()
         call bas%release()
         return
      end if
      call bas%to_device()
      call aux%to_device()
      call pl%build(bas, 1.0e-12_dp)
      call pl%to_device()
      n = bas%nao
      call lp%init(n)

      ! A fixed pseudo-random symmetric matrix: x x^T (positive semi-definite, rank 5) or x + x^T (indefinite).
      allocate (x(n, n), d(n, n), g_blk(n, n), g_one(n, n))
      seed = 12345
      do j = 1, n
         do i = 1, n
            seed = mod(seed*1103515245 + 12345, 2147483647)
            x(i, j) = real(seed, dp)/2147483647.0_dp - 0.5_dp
         end do
      end do
      if (psd) then
         d = 0.0_dp
         do k = 1, 5
            do j = 1, n
               do i = 1, n
                  d(i, j) = d(i, j) + x(i, k)*x(j, k)
               end do
            end do
         end do
      else
         d = 0.5_dp*(x + transpose(x))
      end if

      blocked%qb_limit = QB_SHORT
      call blocked%setup(bas, aux, pl, lp, err, nocc_hint=merge(hint, n/2, hint > 0))
      call check(error, .not. err%has_error(), err%get_message())
      if (.not. allocated(error)) then
         call whole%setup(bas, aux, pl, lp, err, nocc_hint=merge(hint, n/2, hint > 0))
         call check(error, .not. err%has_error(), err%get_message())
      end if
      if (.not. allocated(error)) then
         !$acc enter data copyin(d) create(g_blk, g_one)
         call blocked%build(lp, d, g_blk, 1.0_dp, 1.0_dp)
         call whole%build(lp, d, g_one, 1.0_dp, 1.0_dp)
         !$acc update self(g_blk, g_one)
         !$acc exit data delete(d, g_blk, g_one)
         call check(error, blocked%k_block() <= QB_SHORT, label//": the block was not cut short, qb = "// &
                    to_string(blocked%k_block()))
         call check(error, whole%k_block() > QB_SHORT, label//": the reference did not run in one block, qb = "// &
                    to_string(whole%k_block()))
         gmax = max(1.0_dp, maxval(abs(g_one)))
         call check(error, maxval(abs(g_blk - g_one)) <= TOL*gmax, &
                    label//": max|G blocked - G one block| = "//to_string(maxval(abs(g_blk - g_one)), "es10.2")// &
                    " (max|G| "//to_string(maxval(abs(g_one)), "es10.2")//")")
      end if

      call blocked%release()
      call whole%release()
      call pl%release()
      call lp%release()
      call aux%release()
      call bas%release()
   end subroutine run_case

end module check_df_k_blocks_suite

program check_df_k_blocks
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_df_k_blocks_suite, only: collect_check_df_k_blocks
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_df_k_blocks, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_df_k_blocks
