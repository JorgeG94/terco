module check_vv10_grad_fixedd_fd_suite
   !!
   !! The VV10 gradient's own formula, isolated from the SCF entirely: a
   !! central finite difference of E_nlc[D] alone, with D the AO density
   !! matrix after ONE PBE Roothaan iteration (`max_iteration = 1`, so the
   !! SCF's damped mix, not an idempotent density) held FIXED (not
   !! reconverged) while the basis and the VV10 grid (points, weights, AND
   !! the Becke partition) are rebuilt at every displaced geometry. A fixed
   !! D is all a finite difference of E_nlc[D] needs: the same D goes into
   !! the energy and the analytic gradient, and it need not be converged.
   !!
   !! WHY THIS IS SHARPER THAN check_xc_grad_fd.F90's wB97X-V CASE. That
   !! program differences the FULLY RECONVERGED KS-DFT energy, so its finite
   !! difference is dE_SCF/dR = Pulay + grid response + the Hellmann-Feynman
   !! piece ALREADY folded in by self-consistency + whatever SCF/DIIS
   !! convergence noise a harder (RSH+NLC) SCF carries from one displaced
   !! geometry to the next. RESOLVED: that program's own case originally
   !! measured worst abs ON 4.27e-7, flat across grid levels 3 and 5, and
   !! Richardson only reached 2.90e-7, not the ~440x collapse a purely
   !! truncation-limited case gives (w3.xyz's own SVWN case there) -- which
   !! this program's own clean numbers below (built BEFORE that bug was
   !! found, by ruling out the SCF entirely rather than guessing at it) show
   !! was neither SCF noise nor a missing gradient term: `trc_scf_gradient`
   !! was never handed `nlc_grid_level`, so that comparison differenced an
   !! energy on the SCF's own (coarse) VV10 grid against an analytic
   !! gradient on a DIFFERENT (finer) one. Fixed there; its own floor is now
   !! 1.38e-7, matching the plain-GGA cases.
   !!
   !! Holding D fixed removes the SCF from the comparison ENTIRELY: with no
   !! reconvergence at any displaced geometry, there is no DIIS error, no
   !! orbital-rotation (energy-weighted-density/orthonormality) term, and no
   !! iteration-count sensitivity -- the only things left in dE_nlc[D]/dR are
   !! EXACTLY the two terms trc_vv10_grad%vv10_grad_add computes (Pulay +
   !! grid response), because E_nlc[D] = sum_g w_g(R) rho_D(g; R) [...] is a
   !! plain functional of the FIXED matrix D and the geometry R, evaluated
   !! the same way at every displaced point. If this comparison is NOT tight
   !! to truncation, the gradient formula itself is wrong, full stop -- see
   !! this program's own suspects list below, not a step-size or SCF excuse.
   !!
   !! SUSPECTS, if this comes back loose (the formulas trc_vv10_grad.F90's
   !! own header derives and cites):
   !!   - the weight-response coefficient dE/dw_i = beta + F (NOT beta + F/2,
   !!     which is what the ENERGY density eps_i carries -- a point's weight
   !!     enters the pair sum twice over, see vv10_grad_kernel_body's own
   !!     comment);
   !!   - the point's own explicit force fexp, in particular its sign and the
   !!     factor of 3 (not 1.5 -- the pair-sum symmetry that lets one pass
   !!     over the outer index capture both the point's own-point AND
   !!     every-other-point's-inner-point role at once);
   !!   - dft_partition_becke_derivatives's own dP/dR for the INNER grid (used
   !!     identically to the semilocal term's, but through a different
   !!     point set -- VV10's own, coarser grid).
   !!
   !! Four independent cases (RKS/UKS x two VV10 grid levels), each its own
   !! test-drive unittest so a failure in one does not hide the others.
   !!
   !! NO INTERNAL PROCEDURES, here or in the program, for check_xc_grad_fd.F90's
   !! reason: the SCFs below make collective MPI calls, and on NVHPC 26.5 +
   !! HPC-X a `contains`-ed procedure in such a unit corrupted a later
   !! collective Fock build (AGENTS.md's MPI rule). Every helper is a module
   !! procedure; keep it that way.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_vv10, only: trc_vv10_rks, trc_vv10_uks
   use trc_vv10_grad, only: vv10_grad_add
   use trc_xc_grad, only: xc_grad_options
   use trc_xc_functional, only: trc_xc_functional_t
   use trc_dft_grid, only: dft_grid_t, dft_grid_build
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_linalg, only: trc_linalg_t
   use trc_test_basis, only: read_xyz
   use trc_error, only: error_t
   implicit none
   private
   public :: collect_vv10_grad_fixedd_fd, pr_only

   logical :: pr_only = .false.
   !! Only the pull-request subset of cases (`check_vv10_grad_fixedd_fd short`); the
   !! full set is the LONG registration.

   real(dp), parameter :: VV10_B = 6.0_dp   !! wB97X-V's own b, C
   real(dp), parameter :: VV10_C = 0.01_dp
   type(trc_xc_functional_t), parameter :: VV10_FUNC = trc_xc_functional_t(nlc_b=VV10_B, nlc_c=VV10_C)
   !! Only its VV10 b and C are read.
   integer, parameter :: PR_CASES(*) = [1, 3]
   real(dp), parameter :: ABSTOL = 1.0e-10_dp
   !! Richardson gate -- see run_case's own header comment on why this is
   !! allowed to be far tighter than check_xc_grad_fd.F90's reconverged-SCF
   !! case: there is no SCF noise left to absorb here. MEASURED (CPU,
   !! gfortran, the one-iteration PBE density): worst abs 6.71e-13 (RKS L1),
   !! 4.50e-12 (RKS L2) -- ~20x headroom over the looser (L2) of the two,
   !! not a loosened gate (this case did not exist before this branch).
   real(dp), parameter :: INVTOL = 1.0e-14_dp
   !! MEASURED: at most 1.7e-16 over the four cases -- ~60x headroom.

contains

   subroutine collect_vv10_grad_fixedd_fd(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      type(unittest_type), allocatable :: full(:)
      integer :: k
      testsuite = [ &
                  new_unittest("RKS water/6-31G*, VV10 only, fixed one-iteration PBE D, L1", test_rks_l1), &
                  new_unittest("RKS water/6-31G*, VV10 only, fixed one-iteration PBE D, L2", test_rks_l2), &
                  new_unittest("UKS NH2/6-31G*, VV10 only, fixed one-iteration PBE D, L1", test_uks_l1), &
                  new_unittest("UKS NH2/6-31G*, VV10 only, fixed one-iteration PBE D, L2", test_uks_l2) &
                  ]
      if (pr_only) then
         full = testsuite
         deallocate (testsuite)
         allocate (testsuite(size(PR_CASES)))
         do k = 1, size(PR_CASES)
            testsuite(k) = full(PR_CASES(k))
         end do
      end if
   end subroutine collect_vv10_grad_fixedd_fd

   subroutine test_rks_l1(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 'water.xyz', 'basis_sets/6-31gs.json', 5, 5, 1, 1)
   end subroutine test_rks_l1

   subroutine test_rks_l2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 'water.xyz', 'basis_sets/6-31gs.json', 5, 5, 1, 2)
   end subroutine test_rks_l2

   subroutine test_uks_l1(error)
      !! UKS: NH2, alpha and beta densities held fixed SEPARATELY (not their
      !! sum) -- the only case in this suite that exercises
      !! vv10_grad_add's nspin=2 `dtot` branch and e_nlc_at's
      !! `trc_vv10_uks` path, neither reached by the RKS cases above.
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 'nh2.xyz', 'basis_sets/6-31gs.json', 5, 4, 2, 1)
   end subroutine test_uks_l1

   subroutine test_uks_l2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 'nh2.xyz', 'basis_sets/6-31gs.json', 5, 4, 2, 2)
   end subroutine test_uks_l2

   subroutine run_case(error, xyzfile, basis_json, nalpha, nbeta, nspin, grid_level)
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: xyzfile, basis_json
      integer, intent(in) :: nalpha, nbeta, nspin, grid_level
      !! `nspin` = 1 (RKS, `dens(:,:,1)` the total density) or 2 (UKS,
      !! `dens(:,:,1)`/`dens(:,:,2)` the FIXED alpha/beta densities
      !! separately -- the nspin = 2 branch of `vv10_grad_add`'s own
      !! `dtot` sum, and `e_nlc_at`'s own `trc_vv10_uks` path, are
      !! otherwise never exercised by this suite's RKS-only cases).

      integer :: nat, dev, a, d, nao
      integer, allocatable :: at_z(:)
      real(dp), allocatable :: r0(:, :), rtmp(:, :)
      real(dp), allocatable :: dens(:, :, :), grad_an(:, :)
      type(trc_basis_t) :: bas
      type(trc_scf_options_t) :: opts
      type(trc_scf_result_t) :: res
      type(trc_linalg_t) :: lp
      type(error_t) :: err
      real(dp) :: eplus, eminus, fd_h, fd_hh, fd_rich
      real(dp) :: worst_abs_h, worst_rel_h, worst_abs_rich, worst_rel_rich, denom
      real(dp) :: inv(3)
      real(dp), parameter :: H1 = 5.0e-4_dp, H2 = 2.5e-4_dp
      !! NOT the 1e-3/5e-4 pair check_xc_grad_fd.F90 uses -- measured (CPU,
      !! gfortran) on this program's own RKS L2 case: fd(H=1e-3) lands
      !! 7.37e-8 off the analytic gradient while fd(H=5e-4) and
      !! fd(H=2.5e-4) are both within ~2e-10, in a clean ~4x-per-halving
      !! ratio (textbook O(H^2) central-difference truncation, confirmed
      !! against the analytic value itself, not merely against each
      !! other). H=1e-3 at this denser grid is a genuine outlier, not the
      !! leading term of a smooth series. VERIFIED, not merely guessed:
      !! probing `vv10_density_tile`'s own survivor count (points with
      !! rho >= VV10_RHO_TOL) at the oxygen's z +/-1e-3 and +/-5e-4
      !! displacements with the SAME D (then wB97X-V's converged one, not re-measured
      !! for the one-iteration PBE density, which shows the same clean
      !! O(H^2) series at 5e-4/2.5e-4) measures 18970 at -1e-3
      !! against 18966 everywhere else (+1e-3, +/-5e-4, and undisplaced)
      !! -- a discrete active-set change specific to that one step, not
      !! present at the smaller one, consistent in sign and scale with an
      !! O(1e-8) jump in a quantity this size. Richardson from 5e-4/2.5e-4
      !! alone lands 4.50e-12 off the analytic value (one-iteration PBE D)
      !! -- essentially the FD/double-precision floor.

      dev = trc_bind_device(0)
      call read_xyz(xyzfile, nat, at_z, r0)
      call trc_basis_from_json(basis_json, nat, at_z, r0, bas, err, force_cart=.true.)
      call check(error, .not. err%has_error(), "basis build: "//err%get_message())
      if (allocated(error)) return
      call bas%to_device()
      nao = bas%nao

      ! The density this program holds fixed: one PBE Roothaan iteration at
      ! the UNDISPLACED geometry (the VV10 formula under test does not care
      ! which functional made D) -- `res%dmat(:,:,1:nspin)` directly
      ! (restricted holds the TOTAL density at nspin=1; unrestricted
      ! holds alpha/beta separately at nspin=2, trc_scf_driver.F90's own
      ! per-channel `guess_from` build), at the Cartesian `nao`
      ! `force_cart=.true.` put the basis in, so no spherical fold is
      ! needed either.
      opts%functional = 'pbe'
      opts%grid_level = 3
      opts%max_iteration = 1
      call trc_scf_run(bas, nalpha, nbeta, opts, res)

      allocate (dens(nao, nao, nspin))
      dens(:, :, 1:nspin) = res%dmat(:, :, 1:nspin)
      call lp%init(nao)

      allocate (grad_an(3, nat))
      grad_an = 0.0_dp
      !$acc enter data copyin(dens, grad_an)
      call vv10_grad_add(bas, lp, VV10_FUNC, nspin, dens, grad_an, &
                         xc_grad_options(grid_level=grid_level, grid_response=.true.))
      !$acc update self(grad_an)
      !$acc exit data delete(dens, grad_an)
      call lp%release()
      call bas%release()

      inv = sum(grad_an, dim=2)

      allocate (rtmp(3, nat))
      worst_abs_h = 0.0_dp; worst_rel_h = 0.0_dp
      worst_abs_rich = 0.0_dp; worst_rel_rich = 0.0_dp
      ! The pull-request run differences atoms 1 and 2 only (the heavy atom and
      ! one hydrogen, all three directions each). The analytic atom-3 column
      ! is still pinned: E_nlc[D;R] is invariant under a rigid translation
      ! (grid and basis move with the molecule), so the analytic sum over
      ! atoms is gated at INVTOL below, and with atoms 1 and 2 matched to the
      ! finite difference that fixes atom 3. (The y -> -y mirror relates the
      ! TRUE atom-3 gradient to atom 2's; it does not check the analytic
      ! column.) Differencing atom 3 adds 12 rebuilt grids and no new term.
      ! The LONG run differences every atom.
      do a = 1, merge(2, nat, pr_only)
         do d = 1, 3
            rtmp = r0; rtmp(d, a) = r0(d, a) + H1
            eplus = e_nlc_at(basis_json, nat, at_z, rtmp, nao, nspin, dens, grid_level)
            rtmp = r0; rtmp(d, a) = r0(d, a) - H1
            eminus = e_nlc_at(basis_json, nat, at_z, rtmp, nao, nspin, dens, grid_level)
            fd_h = (eplus - eminus)/(2.0_dp*H1)

            rtmp = r0; rtmp(d, a) = r0(d, a) + H2
            eplus = e_nlc_at(basis_json, nat, at_z, rtmp, nao, nspin, dens, grid_level)
            rtmp = r0; rtmp(d, a) = r0(d, a) - H2
            eminus = e_nlc_at(basis_json, nat, at_z, rtmp, nao, nspin, dens, grid_level)
            fd_hh = (eplus - eminus)/(2.0_dp*H2)

            ! Richardson, same combination check_xc_grad_fd.F90 uses
            ! (fd_h at step H1, fd_hh at step H2 = H1/2):
            fd_rich = (4.0_dp*fd_hh - fd_h)/3.0_dp

            denom = max(abs(grad_an(d, a)), abs(fd_h), 1.0e-10_dp)
            worst_abs_h = max(worst_abs_h, abs(grad_an(d, a) - fd_h))
            worst_rel_h = max(worst_rel_h, abs(grad_an(d, a) - fd_h)/denom)
            denom = max(abs(grad_an(d, a)), abs(fd_rich), 1.0e-10_dp)
            worst_abs_rich = max(worst_abs_rich, abs(grad_an(d, a) - fd_rich))
            worst_rel_rich = max(worst_rel_rich, abs(grad_an(d, a) - fd_rich)/denom)
         end do
      end do

      print '(a,es10.2,a,es10.2)', '    plain H=5e-4:      worst abs ', worst_abs_h, '  worst rel ', worst_rel_h
      print '(a,es10.2,a,es10.2)', '    Richardson(H,H/2): worst abs ', worst_abs_rich, '  worst rel ', worst_rel_rich
      print '(a,3es10.2)', '    translational-invariance residual: ', inv

      call check(error, worst_abs_rich <= ABSTOL, &
                 "Richardson worst abs "//to_string(worst_abs_rich, "es10.2")// &
                 " exceeds "//to_string(ABSTOL, "es10.2"))
      if (allocated(error)) then
         deallocate (at_z, r0, rtmp, dens, grad_an)
         return
      end if
      call check(error, all(abs(inv) <= INVTOL), &
                 "translational-invariance residual exceeds "//to_string(INVTOL, "es10.2"))
      deallocate (at_z, r0, rtmp, dens, grad_an)
   end subroutine run_case

   real(dp) function e_nlc_at(basis_json, nat, at_z, r, nao, nspin, dens, grid_level) result(e)
      !! E_nlc[D] at geometry `r`, D held fixed (the caller's own `dens`,
      !! in the SAME AO basis/order every geometry shares): rebuilds the
      !! basis and the VV10 grid at `r` alone, then one `trc_vv10_rks`
      !! (nspin=1) or `trc_vv10_uks` (nspin=2) call. No SCF, no potential
      !! matrix kept (`vmat`/`vmat_a`/`vmat_b` are scratch, discarded).
      character(*), intent(in) :: basis_json
      integer, intent(in) :: nat, at_z(nat), nao, nspin, grid_level
      real(dp), intent(in) :: r(3, nat)
      real(dp), intent(in) :: dens(nao, nao, nspin)
      type(trc_basis_t) :: b2
      type(dft_grid_t) :: grid
      type(trc_xc_grid_t) :: xg
      type(error_t) :: err
      real(dp), allocatable :: vmat(:, :, :)

      call trc_basis_from_json(basis_json, nat, at_z, r, b2, err, force_cart=.true.)
      if (err%has_error()) error stop 'check_vv10_grad_fixedd_fd: '//err%get_message()
      if (b2%nao /= nao) error stop 'check_vv10_grad_fixedd_fd: nao changed across geometries'
      call b2%to_device()

      call dft_grid_build(r, at_z, grid, err, level=grid_level)
      if (err%has_error()) error stop 'check_vv10_grad_fixedd_fd: '//err%get_message()
      call xg%build(grid%n_points, grid%coords, grid%weights, b2, max_pts=512)
      call xg%to_device()

      allocate (vmat(nao, nao, nspin))
      vmat = 0.0_dp
      if (nspin == 1) then
         call trc_vv10_rks(b2, xg, VV10_FUNC, dens(:, :, 1), e, vmat(:, :, 1))
      else
         call trc_vv10_uks(b2, xg, VV10_FUNC, dens, e, vmat)
      end if
      deallocate (vmat)

      call xg%release()
      call grid%destroy()
      call b2%release()
   end function e_nlc_at

end module check_vv10_grad_fixedd_fd_suite

program check_vv10_grad_fixedd_fd
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, run_selected
   use check_vv10_grad_fixedd_fd_suite, only: collect_vv10_grad_fixedd_fd, pr_only
   implicit none
   integer :: stat
   character(len=128) :: arg
   stat = 0
   ! `short`: the pull-request subset; any other argument names one case.
   if (command_argument_count() >= 1) then
      call get_command_argument(1, arg)
      if (trim(arg) == 'short') then
         pr_only = .true.
         call run_testsuite(collect_vv10_grad_fixedd_fd, error_unit, stat, parallel=.false.)
      else
         call run_selected(collect_vv10_grad_fixedd_fd, trim(arg), error_unit, stat)
      end if
      ! run_selected sets stat negative for an unknown name: fail on that too.
      if (stat /= 0) error stop 1
      stop
   end if
   ! Serial: every case builds device-resident objects and binds the device.
   call run_testsuite(collect_vv10_grad_fixedd_fd, error_unit, stat, parallel=.false.)
   if (stat /= 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_vv10_grad_fixedd_fd
