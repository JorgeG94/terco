!
! The exchange-correlation contribution to the nuclear gradient for LDA, GGA and
! meta-GGA, restricted and unrestricted. It is added into `grad(3,natm)`, the same
! convention as trc_1e_gradient and scf_grad_nuclear_repulsion (trc_scf_grad.F90).
!
! Pulay term. Only the basis functions centred on atom A move (the grid and its
! Becke weights are held fixed here; see GRID RESPONSE). For restricted densities:
!
!     dE_xc/dR_{A,k} = -2 sum_{u in A} sum_v D_uv sum_g w_g
!                      [ vrho_g dchi_u/dx_k chi_v
!                        + 2 vsigma_g ( chi_v (grad_rho_g . H_u)_k
!                                       + dchi_u/dx_k (grad_rho_g . grad_chi_v) ) ]
!
! H_u is the Hessian of chi_u. LDA is the same formula with vsigma = 0. The kernel
! already returns vsigma = 0, so LDA only skips the Hessian, for cost. Unrestricted
! uses the spin-resolved derivatives (va, vb, v_aa, v_ab, v_bb) and one density
! matrix per channel, checked term for term against metalquicha's
! accumulate_channel and accumulate_gga_channel (mqc_czt_gradient.f90).
!
! Meta-GGA. Each spin's kinetic-energy density is tau_s = 1/2 sum_uv D^s_uv
! grad chi_u . grad chi_v (D is the total density for RKS, the spin's own for UKS,
! as in trc_xc.F90). Moving atom A moves tau through grad chi_u:
!
!     dtau_s/dR_{A,k} = - sum_{u in A} sum_v D^s_uv (H_u . grad chi_v)_k
!
! so the bracket above gains, per spin, + 1/2 vtau_s (H_u . Y^s_u)_k with
! Y^s_j(g,u) = sum_v D^s_uv dchi_v/dx_j(g). Y and H are already formed by the
! meta-GGA energy and GGA paths, so no further chi derivatives are needed.
!
! Grid response, on by default (`grid_response`, default .true.). The quadrature
! grid moves with the nuclei, so E_xc = sum_g w_g rho_g eps_g depends on every
! nuclear position through three channels: (1) the basis functions (the Pulay term
! above); (2) the point r_g = R_owner(g) + Delta_g, which travels rigidly with the
! atom whose atomic grid produced it; (3) the Becke weight w_g = qw_g P_g({R_A}),
! which depends on all R_A and on r_g. Channels (2) and (3) split into three pieces:
!
!   A. Point motion at fixed weight, for g owned by B:
!
!          dE_xc/dR_{B,k} += sum_{g: owner(g)=B} w_g [ vrho_g drho_g/dx_k
!                             + vsigma_g dsigma_g/dx_k ],   dsigma_g/dx_k = 2 (H_rho(g) . grad_rho_g)_k
!
!      The same force density as the Pulay term, but summed over every local function
!      of the batch and landed on the point's owner (`xg%atom`), with the opposite sign.
!      It needs R D for GGA and runs in its own kernel (xc_grad_pointmotion), one thread
!      per point, after the Pulay contraction.
!
!   B. Partition weight at fixed r_g. `dft_partition_becke_derivatives`
!      (trc_dft_partition.F90) returns dP_g/dR_A for every (atom, point) pair. It
!      carries value and derivative through the Becke product together, not as a
!      log-derivative, since a cutoff factor can underflow to zero far from the
!      molecule. Use the bare quadrature weight `qw` (not `w`, to avoid double
!      counting the partition factor), for every atom A:
!
!          dE_xc/dR_{A,k} += sum_g qw_g (rho_g eps_g) dP_g/dR_{A,k}
!
!   C. Motion of the point itself. P_g depends only on differences r_g - R_i, so
!      grad_{r_g} P_g = - sum_A dP_g/dR_A. Since r_g moves with its owner:
!
!          dE_xc/dR_{B,k} -= sum_{g: owner(g)=B} qw_g (rho_g eps_g) sum_A dP_g/dR_{A,k}
!
!      B and C are computed together by dft_partition_becke_grad_contract on the
!      device, one point per thread, with no (3, natm, npts) array. Omitting C is a
!      silent error: on water it leaves a ~1 Hartree/Bohr residual instead of ~1e-7.
!      metalquicha's mqc_czt_gradient.f90 derives the same split.
!
! Partition scheme: Becke with three iterations and Treutler size adjustment
! (`trc_dft_grid.F90` defaults). These are pyscf's own defaults, term for term: the
! size adjustment a_ij and cutoff g + a_ij(1-g^2) map onto terco's shift(i,j) and
! nu = mu + shift(i,j)(1-mu^2). check_xc_grad_vs_pyscf's _gridresp_ cases test this.
!
! Validation (test/check_xc_grad_fd.F90, test/check_xc_grad_vs_pyscf.F90; exact
! numbers are in those tests' output):
!   - Central finite differences with the grid rebuilt at each displaced geometry.
!     Pulay only is ~1e-6 and shrinks with grid level, a quadrature artefact. With
!     grid response on, all six water and NH2 cases fall to ~1-2e-7 at levels 3 and 5 alike.
!   - Translational invariance: ~1e-13 to 1e-14 with grid response on, 1e-5 to 1e-7 off.
!   - Against pyscf's grid_response=True at the same orbitals (pyscf run on its own
!     Grids(mol) at the same level, since its grid cannot take terco's point list):
!     RKS water ~5e-13, UKS NH2/PBE ~2.5e-11.
!
! grid_response=.false. remains for callers matching a reference that omits the
! term (pyscf's default), or for isolating the Pulay term.
!
! Batching, as in the energy path (trc_xc.F90's xc_drive): tiles are padded to
! (XC_NP_PAD, XC_NL_PAD) and grouped by shape, so each run is one strided-batched
! GEMM, and the workspace is allocated once at the largest chunk. The Pulay term
! needs only X = chi D and, for GGA, R D (xc_grad_drive). Measured, def2-SVP PBE on
! a V100, w20: 1.5 s -> 0.18 s, excluding the grid build and partition response.
!
! Cartesian only: `b` and `dens` are exactly what trc_scf_grad.F90 passes in, with
! no spherical folding.
#include "inc/trc_dc_index.inc"

module trc_xc_grad
   use pic_types, only: dp, int64
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t
   use trc_cart, only: cart_ncart_of
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_eval_point, xc_eval_point_polar, &
                                 xc_eval_point_mgga, xc_eval_point_mgga_polar, &
                                 XC_FAMILY_LDA, XC_FAMILY_GGA, XC_FAMILY_MGGA, XC_MAX_KERNELS
   use trc_collocation, only: collocation_shell, collocation_shell_hessian, NCART_MAX, NHESS
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_xc, only: XC_NP_PAD, XC_NL_PAD, xc_sort_by_shape, trc_xc_grad_coef_t
   use trc_dft_grid, only: dft_grid_t, dft_grid_build, dft_grid_options_t, DEFAULT_GRID_LEVEL
   use trc_dft_partition, only: dft_partition_becke_grad_contract, dft_partition_options_t
   use trc_error, only: error_t
   use trc_step_table, only: step_table_t
   implicit none
   integer, parameter :: ROTATION_SIZE = 9
   !! A 3x3 rotation stored in column order (see the rotation components below).
   private

   public :: xc_grad_add, xc_grad_add_on_grid, XC_GRAD_RHO_TOL, xc_grad_drive, xc_grad_batch_active
   public :: xc_grad_drive_channels, XC_GRAD_TILE_CAP, XC_GRAD_LANES
   public :: xc_grad_options_t, xc_grad_options, xc_grad_point_io_t
   public :: XC_GRAD_NSTEP, xc_grad_step_names
   public :: ST_GRID, ST_POINTS, ST_PDERIV, ST_RESP
   integer, parameter :: XC_GRAD_NSTEP = 10
   !! Steps of the timing table `xc_grad_add` fills (see
   !! `xc_grad_step_names`); a caller's step_table_t is initialised with them.
   integer, parameter :: ST_GRID = 1, ST_SCREEN = 2, ST_ALLOC = 3, ST_COLLOC = 4, ST_GATHER = 5, &
                         ST_GEMM = 6, ST_POINTS = 7, ST_SCATTER = 8, ST_PDERIV = 9, ST_RESP = 10

   integer, parameter :: XC_GRAD_NPC = 14
   !! Per-point coefficients the force kernels read, at most (unrestricted
   !! meta-GGA): w, v_a, v_b, v_aa, v_ab, v_bb, grad rho_a, grad rho_b,
   !! vtau_a, vtau_b. Restricted uses 6 (w, v_rho, v_sigma, grad rho) and a
   !! restricted meta-GGA 7 (vtau last); an unrestricted LDA/GGA uses 12.
#ifdef TRC_DEVICE
   integer, parameter :: XC_GRAD_LANES = 32
#else
   integer, parameter :: XC_GRAD_LANES = 1
#endif
   !! Threads that share one function's Pulay sum on the device, adjacent
   !! threads adjacent points (xc_grad_forces); one on the host, which
   !! walks a column in one iteration.
#ifdef TRC_DEVICE
   integer(int64), parameter :: XC_GRAD_TILE_CAP = 8388608_int64
#else
   integer(int64), parameter :: XC_GRAD_TILE_CAP = 262144_int64
#endif
   !! Doubles in one tile of a chunk (chi, say); a GGA chunk holds about
   !! thirteen such tiles, so 64 MB here is about 0.8 GB of device memory.
   !! On the host, 2 MB, so a chunk's tiles stay in cache from one kernel
   !! to the next: each kernel is a pass over every tile it reads, and at
   !! 64 MB every pass went to memory (w20/def2-SVP PBE, one core:
   !! collocate 3.9 -> 3.0 s, points 1.6 -> 1.2 s).

   real(dp), parameter :: XC_GRAD_RHO_TOL = 1.0e-12_dp
   !! Same role and value as trc_xc.F90's XC_RHO_TOL: a batch whose bound on
   !! rho is below this contributes nothing and is skipped before any
   !! device work for it.
   integer, parameter :: XC_GRAD_DEFAULT_MAX_PTS = 512
   !! Points per batch of a grid this module builds itself; trc_scf_context
   !! uses the same for the SCF's grid.

   type :: xc_grad_options_t
      !! The settings of one gradient term (xc_grad_add, and vv10_grad_add,
      !! which reads all but `rho_tol`). Build it with `xc_grad_options`,
      !! whose absent arguments leave these defaults.
      integer :: grid_level = DEFAULT_GRID_LEVEL
      !! Level of the DFT grid built here when `grid`/`xg` are not given.
      integer :: grid_max_pts = XC_GRAD_DEFAULT_MAX_PTS
      !! Points per batch of that grid.
      real(dp) :: rho_tol = XC_GRAD_RHO_TOL
      !! Batch screen on the density bound. VV10 always screens at its own
      !! VV10_RHO_TOL (trc_vv10_grad's header) and ignores this.
      logical :: grid_response = .true.
      !! See this module's header, GRID RESPONSE. OFF recovers the
      !! Pulay-only gradient (what check_xc_grad_fixedgrid_fd isolates, and
      !! what pyscf's own `grid_response=False` default compares against).
      type(dft_partition_options_t) :: partition = dft_partition_options_t()
      !! The partition the grid was built with (`dft_grid_t%partition`),
      !! which the grid response differentiates. `xc_grad_add` sets it from
      !! the grid it builds; a caller of `xc_grad_add_on_grid` from its own.
      real(dp) :: grid_rotation(ROTATION_SIZE) = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
      !! `dft_grid_options_t%angular_rotation` of the grid built here, which
      !! must be the SCF's own (`trc_scf_options_t%grid_rotation`).
      !! Rank 1, the 3x3 matrix in column order: ifx 2025.0 rejects an empty
      !! structure constructor of a type with a rank-2 component default
      !! (error #6595).
   end type xc_grad_options_t

   type :: xc_grad_point_io_t
      !! What xc_grad_drive's point kernel exchanges with its caller, per
      !! point (per batch for `active`), and the screen settings it runs
      !! with. Either `fxc` is allocated, and the functional is evaluated
      !! and its rho*eps (no weight) written there for the partition
      !! response, left zero on a batch the screen skips; or `vrho` is, and
      !! a potential already in hand (VV10's, restricted GGA) is read from
      !! `grho`/`vrho`/`vsigma` on the device instead of evaluating the
      !! functional. The caller allocates the arrays here and maps each one
      !! itself (never the type).
      type(xc_grad_options_t) :: options
      !! `rho_tol` and `grid_response` are read; the grid settings are the
      !! caller's business.
      real(dp), allocatable :: fxc(:)
      !! (npts)
      integer, allocatable :: active(:)
      !! (nbatch): the caller's own batch screen (1 = keep) in place of
      !! the density bound; optional with either form.
      real(dp), allocatable :: grho(:, :)
      !! (3, npts)
      real(dp), allocatable :: vrho(:)
      !! (npts)
      real(dp), allocatable :: vsigma(:)
      !! (npts)
   end type xc_grad_point_io_t

   type :: xc_grad_work_t
      !! xc_grad_drive's workspace: the batch layout, the current chunk's
      !! storage order and offsets, and the tiles, allocated once at the
      !! largest chunk. Its arrays are mapped one by one, never the type
      !! (.claude/context/gpu-pitfalls.md), and reach the kernels as
      !! explicit-shape arguments.
      integer :: nspin = 1
      logical :: is_gga = .false.
      !! A GGA or a meta-GGA: the sigma terms, and the Hessian they need.
      logical :: is_mgga = .false.
      !! A meta-GGA: the tau terms as well (Y = (d chi/dx) D, vtau).
      integer :: npc = 6      !! point coefficients per point (pc's columns)
      integer :: nhs = 1      !! Hessian components collocated: NHESS for a GGA
      integer(int64) :: ldt = 1, ldh = 1, ldr = 1, ldx = 1, ldy = 1
      !! Leading dimensions of chi/gchi/xt, hchi, rt/rd, rdx, yt.
      integer :: ldd = 1, ldp = 1, ldf = 1, ldq = 1
      !! Leading dimensions of dloc, pc, fp, qp/eb.
      integer :: nb = 0, p0 = 1, np = 0, npairs = 0, nwork = 0, nmu = 0
      !! The current chunk: stored batches, first point, points, (u,v)
      !! pairs, collocation items, functions of its active batches.
      integer(int64) :: nchi = 1
      !! The current chunk's tile length.
      integer, allocatable :: ao_atom(:)   !! (nao): the atom each function sits on
      integer, allocatable :: active(:), npp(:), nlp(:), c_off(:), pr_off(:)
      !! Per batch: kept, padded points and functions, tile and pair offsets.
      integer, allocatable :: ord(:), pb_off(:), wk_off(:), mw_off(:)
      !! Per stored batch of the current chunk: storage order, and the pair,
      !! collocation and force work offsets.
      real(dp), allocatable :: chi(:), gchi(:, :), hchi(:, :), xt(:, :), rt(:, :), rd(:, :), rdx(:, :)
      real(dp), allocatable :: yt(:, :, :)
      !! (ldy, 3, nspin): Y_j = (d chi/dx_j) D per spin, a meta-GGA only.
      real(dp), allocatable :: dloc(:, :), pc(:, :), fp(:, :), qp(:, :), eb(:, :)
   end type xc_grad_work_t

contains

   function xc_grad_options(grid_level, grid_max_pts, rho_tol, grid_response, partition, grid_rotation) result(options)
      !!
      !! An xc_grad_options_t from the caller's own optional settings, passed
      !! straight through: an absent one keeps its default.
      !!
      integer, intent(in), optional :: grid_level, grid_max_pts
      real(dp), intent(in), optional :: grid_rotation(3, 3)
      real(dp), intent(in), optional :: rho_tol
      logical, intent(in), optional :: grid_response
      type(dft_partition_options_t), intent(in), optional :: partition
      type(xc_grad_options_t) :: options

      if (present(grid_level)) options%grid_level = grid_level
      if (present(grid_max_pts)) options%grid_max_pts = grid_max_pts
      if (present(rho_tol)) options%rho_tol = rho_tol
      if (present(grid_response)) options%grid_response = grid_response
      if (present(partition)) options%partition = partition
      if (present(grid_rotation)) options%grid_rotation = reshape(grid_rotation, [9])
   end function xc_grad_options

   pure function xc_grad_step_names() result(names)
      !! The step names of `xc_grad_add`'s timing table, in order.
      character(len=16) :: names(XC_GRAD_NSTEP)
      names = [character(len=16) :: "grid", "screen", "alloc", "collocate", "gather", &
               "gemm", "points", "scatter", "partition deriv", "response"]
   end function xc_grad_step_names

   recursive subroutine xc_grad_add(b, lp, func, nspin, density, grad, options, timing)
      !!
      !! The entry point that builds its own DFT quadrature at `b`'s geometry
      !! (trc_scf_run keeps neither its grid nor its functional alive past
      !! convergence, the same reason trc_scf_gradient rebuilds the pair list
      !! and the ERI engine), then runs `xc_grad_add_on_grid` on it. Refuses
      !! what it cannot do, and ADDS the result into `grad`.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_functional_t), intent(in) :: func
      integer, intent(in) :: nspin
      real(dp), intent(in) :: density(b%nao, b%nao, nspin)
      !! As `xc_grad_add_on_grid`'s.
      real(dp), intent(inout) :: grad(3, b%natm)
      !! ADDED into, device-resident, as `xc_grad_add_on_grid`'s.
      type(xc_grad_options_t), intent(in), optional :: options
      !! Grid, screen and grid response; absent, every default.
      type(step_table_t), intent(inout), optional :: timing
      !! Device-synced time per step, ADDED into; initialised by the caller
      !! with `xc_grad_step_names()`. Absent, a private table is kept and
      !! dropped (the recursive call below, with one).

      type(xc_grad_options_t) :: opts
      type(dft_grid_options_t) :: gopts   !! rotated like the SCF's grid
      type(dft_grid_t) :: grid_own
      type(trc_xc_grid_t) :: xg_own
      type(timer_type) :: tc
      type(error_t) :: err
      integer, allocatable :: at_elem(:)

      if (.not. present(timing)) then
         block
            type(step_table_t) :: timing_local
            call timing_local%init("xc grad", xc_grad_step_names())
            call xc_grad_add(b, lp, func, nspin, density, grad, options, timing_local)
         end block
         return
      end if
      if (present(options)) opts = options
      call timing%step_on(lp, ST_GRID, tc)
      allocate (at_elem(b%natm), source=b%at_elem)
      gopts%angular_rotation = opts%grid_rotation
      call dft_grid_build(b%at_r, at_elem, grid_own, err, level=opts%grid_level, options=gopts)
      if (err%has_error()) error stop "trc_xc_grad: "//trim(err%get_message())
      ! `atom`/`qw` are only ever read by the grid-response term
      ! (`build` leaves both unallocated; `build_from_grid` fills them);
      ! built unconditionally anyway -- they cost one more integer and one
      ! more real(dp) per point, next to the GEMMs a surviving batch pays for.
      call xg_own%build_from_grid(grid_own, b, max_pts=opts%grid_max_pts)
      call xg_own%to_device()
      opts%partition = grid_own%partition
      call timing%step_off(lp, ST_GRID, tc)
      call xc_grad_add_on_grid(b, lp, func, density, grad, opts, timing, xg_own)
      call xg_own%release()
      call grid_own%destroy()
      deallocate (at_elem)
   end subroutine xc_grad_add

   subroutine xc_grad_add_on_grid(b, lp, func, density, grad, options, timing, xg)
      !!
      !! The XC gradient term on a grid the caller already has at this exact
      !! geometry and settings, batched and device-resident (trc_capi.F90's
      !! `trc_run_gradient`, reusing the SCF's own grid cache: see
      !! trc_scf_context.F90's `trc_grid_cache_t`; or `xc_grad_add`'s own).
      !! No rebuild and no upload; `xg` stays the caller's. `options%partition`
      !! must be the partition `xg`'s grid was built with. ADDS into `grad`.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in), contiguous :: density(:, :, :)
      !! (b%nao, b%nao, nspin): the converged density, per spin channel.
      !! Present on both host and device: the GEMM pipeline below reads the
      !! device copy, the per-batch screen reads the host one
      !! (trc_scf_gradient's own convention -- see its own header -- keeps
      !! both valid at this point).
      real(dp), intent(inout) :: grad(3, b%natm)
      !! ADDED into; device-resident for the whole call, exactly as
      !! trc_1e_gradient and scf_grad_nuclear_repulsion require of their
      !! own `grad` argument.
      type(xc_grad_options_t), intent(in) :: options
      !! Screen, grid response and the grid's partition.
      type(step_table_t), intent(inout) :: timing
      !! As `xc_grad_add`'s.
      type(trc_xc_grid_t), intent(in) :: xg

      type(xc_grad_point_io_t) :: pio
      type(timer_type) :: tc
      type(error_t) :: err
      integer, allocatable :: at_elem(:)
      real(dp), allocatable :: grad_extra(:, :), pcoef(:)

      ! Scope. This routine handles the semilocal part only: LDA, GGA and
      ! meta-GGA, including double hybrids and range-separated hybrids, whose
      ! exact-exchange and erf(omega r)/r terms live in trc_scf_grad.F90. The
      ! RI-MP2 gradient is refused upstream (trc_capi.F90). VV10's nonlocal
      ! gradient is trc_vv10_grad%vv10_grad_add, called by trc_scf_gradient.
      ! `func%nlc_b`/`nlc_c` are not read here.
      !
      if (func%family /= XC_FAMILY_LDA .and. func%family /= XC_FAMILY_GGA .and. &
          func%family /= XC_FAMILY_MGGA) then
         error stop "trc_xc_grad: unknown functional family"
      end if

      allocate (at_elem(b%natm), source=b%at_elem)
      if (xg%npts > 0) then
         ! The weight-response and point-motion-of-the-weight terms (this
         ! module's header, GRID RESPONSE, B and C) go into their own
         ! array, merged into the device-resident `grad` once at the end.
         ! They need every point's rho*eps (`fxc`, filled by the drive's
         ! point kernel and left zero where the screen skips a batch).
         allocate (grad_extra(3, b%natm), pio%fxc(xg%npts))
         grad_extra = 0.0_dp
         pio%fxc = 0.0_dp
         !$acc enter data copyin(pio%fxc)

         pio%options = options
         call xc_grad_drive(b, lp, func, density, xg, grad, timing, pio)

         if (options%grid_response) then
            ! The partition's own response, both pieces at once and with
            ! no (3, natm, npts) array: dft_partition_becke_grad_contract takes
            ! the per-point factor qw*rho*eps (the quadrature weight alone,
            ! not w: the partition's own factor is what is differentiated).
            call timing%step_on(lp, ST_PDERIV, tc)
            allocate (pcoef(xg%npts), source=xg%qw)
            !$acc enter data copyin(pcoef)
            call xc_grad_weight_coef(xg%npts, pio%fxc, pcoef)
            call dft_partition_becke_grad_contract(xg%r, b%at_r, at_elem, xg%atom, pcoef, options%partition, &
                                                   grad_extra, err)
            if (err%has_error()) error stop "trc_xc_grad: "//trim(err%get_message())
            !$acc exit data delete(pcoef)
            deallocate (pcoef)
            call timing%step_off(lp, ST_PDERIV, tc)
            call timing%step_on(lp, ST_RESP, tc)
            !$acc update self(grad)
            grad = grad + grad_extra
            !$acc update device(grad)
            call timing%step_off(lp, ST_RESP, tc)
         end if
         !$acc exit data delete(pio%fxc)
         deallocate (grad_extra, pio%fxc)
      end if
      deallocate (at_elem)
   end subroutine xc_grad_add_on_grid

   subroutine xc_grad_drive(b, lp, func, density, xg, grad, timing, points)
      !!
      !! Batches are processed in chunks, as in the energy path (trc_xc.F90's
      !! xc_drive): tiles are padded and grouped by shape so each run is one
      !! strided-batched GEMM, and the workspace is sized once for the largest chunk.
      !!
      !! The Pulay term is F_k(mu) = sum_g [P_k(g,mu) X(g,mu) + Q_k(g,mu) RD(g,mu)],
      !! with X = chi D and RD = R D (D symmetric). This avoids the (3 nloc x nloc)
      !! GEMMs: P and Q are rebuilt per point from w, v_rho, v_sigma and grad rho.
      !! The point-motion term is the same product summed over functions instead.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_functional_t), intent(in) :: func
      !! LDA, GGA or meta-GGA; its kernels are evaluated unless `points`
      !! brings a potential (then only its family is read, and must be a
      !! GGA's).
      real(dp), intent(in), contiguous :: density(:, :, :)
      !! (b%nao, b%nao, nspin), on host and device.
      type(trc_xc_grid_t), intent(in) :: xg
      real(dp), intent(inout) :: grad(3, b%natm)
      type(step_table_t), intent(inout) :: timing
      !! ADDED into, as `xc_grad_add`'s.
      type(xc_grad_point_io_t), intent(inout) :: points
      !! `fxc`, when allocated, is written; everything else is read.

      type(xc_grad_work_t) :: work
      integer, allocatable :: ch_lo(:), ch_hi(:)
      integer(int64) :: need, nchi_max
      integer :: ib, npb, nloc, nch, ic, b0, b1, npairs, npairs_max, np_max, nb_max, nmu_c, nmu_max, nspin
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)
      logical :: is_gga, is_mgga, gresp
      type(timer_type) :: tc

      nspin = size(density, 3)
      is_mgga = func%family == XC_FAMILY_MGGA
      is_gga = func%family == XC_FAMILY_GGA .or. is_mgga
      if (is_mgga .and. allocated(points%vrho)) error stop "trc_xc_grad: an external potential has no tau term"
      kid = func%kid
      coef = func%coef
      gresp = points%options%grid_response

      ! --- screen: which batches carry density at all -------------------
      call timing%step_on(lp, ST_SCREEN, tc)
      allocate (work%active(xg%nbatch), work%npp(xg%nbatch), work%nlp(xg%nbatch))
      allocate (work%c_off(xg%nbatch + 1), work%pr_off(xg%nbatch + 1))
      do ib = 1, xg%nbatch
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         work%active(ib) = 0
         if (npb > 0 .and. nloc > 0) then
            if (allocated(points%active)) then
               work%active(ib) = points%active(ib)
            else if (xc_grad_batch_active(ib, xg, b%nao, nspin, density, points%options%rho_tol)) then
               work%active(ib) = 1
            end if
         end if
         work%npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         work%nlp(ib) = ((nloc*work%active(ib) + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      work%c_off = 0
      work%pr_off = 0

      ! The chunks, up front, so the workspace is allocated once at the
      ! largest one: as many batches as XC_GRAD_TILE_CAP doubles of one
      ! tile hold, and at least one.
      allocate (ch_lo(xg%nbatch), ch_hi(xg%nbatch))
      nch = 0
      nchi_max = 1
      npairs_max = 1
      np_max = 1
      nb_max = 1
      nmu_max = 1
      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         npairs = 0
         nmu_c = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(work%npp(ib), int64)*int(work%nlp(ib), int64) > XC_GRAD_TILE_CAP .and. ib > b0) exit
            need = need + int(work%npp(ib), int64)*int(work%nlp(ib), int64)
            npairs = npairs + work%nlp(ib)*work%nlp(ib)
            nmu_c = nmu_c + (xg%b_aooff(ib + 1) - xg%b_aooff(ib))*work%active(ib)
            b1 = ib
         end do
         nmu_max = max(nmu_max, nmu_c)
         nch = nch + 1
         ch_lo(nch) = b0
         ch_hi(nch) = b1
         nchi_max = max(nchi_max, need)
         npairs_max = max(npairs_max, npairs)
         np_max = max(np_max, xg%b_off(b1 + 1) - xg%b_off(b0))
         nb_max = max(nb_max, b1 - b0 + 1)
         b0 = b1 + 1
      end do
      call timing%step_off(lp, ST_SCREEN, tc)

      ! --- the workspace, once ------------------------------------------
      call timing%step_on(lp, ST_ALLOC, tc)
      work%nspin = nspin
      work%is_gga = is_gga
      work%is_mgga = is_mgga
      call xc_grad_work_alloc(work, b, nchi_max, npairs_max, np_max, nb_max, nmu_max)
      call timing%step_off(lp, ST_ALLOC, tc)

      do ic = 1, nch
         call xc_grad_work_layout(work, xg, ch_lo(ic), ch_hi(ic))
         if (work%nmu == 0) cycle

         ! Padding rows and columns of the GEMM inputs must be zero, not
         ! whatever the workspace last held: chi feeds X = chi D, R feeds
         ! RD = R D, and a meta-GGA's grad chi feeds Y = (d chi/dx) D. D's
         ! own padding is written as zero by the gather.
         call timing%step_on(lp, ST_COLLOC, tc)
         call xc_grad_zero(work%nchi, work%ldt, work%ldr, nspin, is_gga, is_mgga, work%chi, work%gchi, work%rt)
         call xc_grad_colloc_tiles(work%nwork, work%nb, work%ord, work%wk_off, b%maxnp, b%nshell, b%sh_l, &
                                   b%sh_np, b%sh_e, b%sh_c, b%sh_r, xg%npts, xg%r, xg%b_off, xg%b_shoff, &
                                   size(xg%b_sh), xg%b_sh, xg%b_shao, work%c_off, work%npp, xg%nbatch, work%ldt, &
                                   is_gga, work%ldh, work%nhs, work%chi, work%gchi, work%hchi)
         call timing%step_off(lp, ST_COLLOC, tc)

         call timing%step_on(lp, ST_GATHER, tc)
         call xc_grad_gather_tiles(work%npairs, work%nb, work%ord, work%pb_off, nspin, b%nao, density, &
                                   xg%b_aooff, size(xg%b_ao), xg%b_ao, work%nlp, xg%nbatch, work%ldd, work%dloc)
         call timing%step_off(lp, ST_GATHER, tc)

         ! X = chi D, per spin: one strided-batched GEMM per run of shape;
         ! a meta-GGA's Y_j = (d chi/dx_j) D as well.
         call timing%step_on(lp, ST_GEMM, tc)
         call xc_grad_gemm_x(lp, work)
         if (is_mgga) call xc_grad_gemm_y(lp, work)
         call timing%step_off(lp, ST_GEMM, tc)

         call timing%step_on(lp, ST_POINTS, tc)
         if (allocated(points%vrho)) then
            call xc_grad_points_ext(work%np, work%p0, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, &
                                    work%c_off, work%npp, work%active, xg%nbatch, work%ldt, work%ldr, work%ldp, &
                                    work%npc, work%gchi, points%grho, points%vrho, points%vsigma, work%rt, work%pc)
         else if (is_mgga) then
            call xc_grad_points_mgga(work%np, work%p0, nspin, xg%npts, xg%w, xg%batch_of, xg%b_off, &
                                     xg%b_aooff, work%c_off, work%npp, work%active, xg%nbatch, func%nk, kid, coef, &
                                     work%ldt, work%ldr, work%ldy, work%ldp, work%npc, work%chi, work%gchi, &
                                     work%xt, work%yt, work%rt, work%pc, points%fxc)
         else
            call xc_grad_points(work%np, work%p0, nspin, is_gga, xg%npts, xg%w, xg%batch_of, xg%b_off, &
                                xg%b_aooff, work%c_off, work%npp, work%active, xg%nbatch, func%nk, kid, coef, &
                                work%ldt, work%ldr, work%ldp, work%npc, work%chi, work%gchi, work%xt, work%rt, &
                                work%pc, points%fxc)
         end if
         call timing%step_off(lp, ST_POINTS, tc)

         ! RD = R D and, unrestricted, the cross-spin R_b D_a / R_a D_b.
         if (is_gga) then
            call timing%step_on(lp, ST_GEMM, tc)
            call xc_grad_gemm_rd(lp, work)
            call timing%step_off(lp, ST_GEMM, tc)
         end if

         ! The forces: Pulay onto each function's atom, point motion onto
         ! each point's owner.
         call timing%step_on(lp, ST_SCATTER, tc)
         call xc_grad_forces(work, b, xg, gresp, grad)
         call timing%step_off(lp, ST_SCATTER, tc)
      end do

      call timing%step_on(lp, ST_ALLOC, tc)
      call xc_grad_work_release(work)
      deallocate (ch_lo, ch_hi)
      call timing%step_off(lp, ST_ALLOC, tc)
   end subroutine xc_grad_drive

   subroutine xc_grad_work_alloc(work, b, nchi_max, npairs_max, np_max, nb_max, nmu_max)
      !!
      !! The workspace at the largest chunk (xc_grad_drive's chunk plan), and
      !! the AO -> atom map, built from the shell -> atom map `basis_build`
      !! already produced (sh_at), the same map the two-electron and
      !! one-electron gradients use. `work%nspin`/`is_gga` are set and
      !! `work%active`/`npp`/`nlp`/`c_off`/`pr_off` filled; everything goes to
      !! the device here, array by array.
      !!
      type(xc_grad_work_t), intent(inout) :: work
      type(trc_basis_t), intent(in) :: b
      integer(int64), intent(in) :: nchi_max
      integer, intent(in) :: npairs_max, np_max
      integer, intent(in) :: nb_max   !! stored batches in one chunk, at most
      integer, intent(in) :: nmu_max  !! local functions of active batches in one chunk, at most
      integer :: ish, i, nspin
      logical :: is_gga, is_mgga

      allocate (work%ao_atom(b%nao))
      do ish = 1, b%nshell
         do i = 0, cart_ncart_of(b%sh_l(ish)) - 1
            work%ao_atom(b%sh_ao(ish) + i) = b%sh_at(ish)
         end do
      end do

      nspin = work%nspin
      is_gga = work%is_gga
      is_mgga = work%is_mgga
      work%npc = merge(6, 12, nspin == 1)
      if (is_mgga) work%npc = work%npc + nspin
      work%nhs = merge(NHESS, 1, is_gga)
      allocate (work%chi(nchi_max), work%gchi(nchi_max, 3), work%hchi(merge(nchi_max, 1_int64, is_gga), work%nhs))
      allocate (work%xt(nchi_max, nspin))
      if (is_gga) then
         allocate (work%rt(nchi_max, nspin), work%rd(nchi_max, nspin))
         allocate (work%rdx(merge(nchi_max, 1_int64, nspin == 2), nspin))
      else
         allocate (work%rt(1, nspin), work%rd(1, nspin), work%rdx(1, nspin))
      end if
      allocate (work%yt(merge(nchi_max, 1_int64, is_mgga), 3, nspin))
      allocate (work%dloc(npairs_max, nspin), work%pc(np_max, work%npc))
      ! The force partials (xc_grad_forces): a row per (function, lane),
      ! and, on the host only, two rows per point.
      work%ldf = nmu_max*XC_GRAD_LANES
      work%ldq = merge(np_max, 1, XC_GRAD_LANES == 1)
      allocate (work%fp(work%ldf, 3), work%qp(work%ldq, 3), work%eb(work%ldq, 3))
      allocate (work%ord(nb_max), work%pb_off(nb_max + 1), work%wk_off(nb_max + 1), work%mw_off(nb_max + 1))
      work%ldt = nchi_max
      work%ldh = size(work%hchi, 1, int64)
      work%ldr = size(work%rt, 1, int64)
      work%ldx = size(work%rdx, 1, int64)
      work%ldy = size(work%yt, 1, int64)
      work%ldd = npairs_max
      work%ldp = np_max
      !$acc enter data copyin(work%ao_atom, work%active, work%npp, work%nlp, work%c_off, work%pr_off) &
      !$acc      create(work%chi, work%gchi, work%hchi, work%xt, work%rt, work%rd, work%rdx, work%dloc, work%pc) &
      !$acc      create(work%yt, work%fp, work%qp, work%eb, work%ord, work%pb_off, work%wk_off, work%mw_off)
   end subroutine xc_grad_work_alloc

   subroutine xc_grad_work_release(work)
      type(xc_grad_work_t), intent(inout) :: work
      !$acc exit data delete(work%ao_atom, work%active, work%npp, work%nlp, work%c_off, work%pr_off) &
      !$acc      delete(work%chi, work%gchi, work%hchi, work%xt, work%rt, work%rd, work%rdx, work%dloc, work%pc) &
      !$acc      delete(work%yt, work%fp, work%qp, work%eb, work%ord, work%pb_off, work%wk_off, work%mw_off)
      deallocate (work%ao_atom, work%active, work%npp, work%nlp, work%c_off, work%pr_off)
      deallocate (work%chi, work%gchi, work%hchi, work%xt, work%rt, work%rd, work%rdx, work%dloc, work%pc, work%yt)
      deallocate (work%fp, work%qp, work%eb, work%ord, work%pb_off, work%wk_off, work%mw_off)
   end subroutine xc_grad_work_release

   subroutine xc_grad_work_layout(work, xg, b0, b1)
      !!
      !! Chunk b0..b1: its storage order (by padded shape) and the offsets in
      !! that order -- tiles (point fastest), (u,v) pairs, collocation work
      !! (shell, point), and force work (function) -- on host and device.
      !!
      type(xc_grad_work_t), intent(inout) :: work
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: b0, b1
      integer(int64) :: need
      integer :: k, ib, nb

      nb = b1 - b0 + 1
      work%nb = nb
      work%p0 = xg%b_off(b0)
      work%np = xg%b_off(b1 + 1) - work%p0
      do k = 1, nb
         work%ord(k) = b0 + k - 1
      end do
      call xc_sort_by_shape(nb, work%npp, work%nlp, work%ord)
      need = 0
      work%npairs = 0
      work%nwork = 0
      work%nmu = 0
      work%pb_off(1) = 0
      work%wk_off(1) = 0
      work%mw_off(1) = 0
      do k = 1, nb
         ib = work%ord(k)
         work%c_off(ib) = int(need)
         work%pr_off(ib) = work%npairs
         need = need + int(work%npp(ib), int64)*int(work%nlp(ib), int64)
         work%npairs = work%npairs + work%nlp(ib)*work%nlp(ib)
         work%pb_off(k + 1) = work%npairs
         work%nwork = work%nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib)) &
                      *work%active(ib)
         work%wk_off(k + 1) = work%nwork
         work%nmu = work%nmu + (xg%b_aooff(ib + 1) - xg%b_aooff(ib))*work%active(ib)
         work%mw_off(k + 1) = work%nmu
      end do
      work%nchi = max(need, 1_int64)
      !$acc update device(work%c_off, work%pr_off, work%ord(1:nb), work%pb_off(1:nb+1), work%wk_off(1:nb+1)) &
      !$acc        device(work%mw_off(1:nb+1))
   end subroutine xc_grad_work_layout

   subroutine xc_grad_gemm_x(lp, work)
      !!
      !! X = chi D, per spin, for the current chunk: one strided-batched GEMM
      !! per run of equal padded shape.
      !!
      type(trc_linalg_t), intent(inout) :: lp
      type(xc_grad_work_t), intent(inout) :: work
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: k0, k1, ib, cnt, mp, ml, s

      k0 = 1
      do while (k0 <= work%nb)
         call shape_run(k0, work%nb, work%ord, work%npp, work%nlp, k1, mp, ml)
         ib = work%ord(k0)
         cnt = k1 - k0 + 1
         if (ml > 0) then
            gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
            do s = 1, work%nspin
               call lp%gemm_batched(gemm_shape, work%chi(work%c_off(ib) + 1), work%dloc(work%pr_off(ib) + 1, s), &
                                    work%xt(work%c_off(ib) + 1, s))
            end do
         end if
         k0 = k1 + 1
      end do
   end subroutine xc_grad_gemm_x

   subroutine xc_grad_gemm_y(lp, work)
      !!
      !! Y_j = (d chi/dx_j) D, per direction and spin, for the current chunk
      !! (a meta-GGA only): tau's partner, as trc_xc.F90's energy path forms it.
      !!
      type(trc_linalg_t), intent(inout) :: lp
      type(xc_grad_work_t), intent(inout) :: work
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: k0, k1, ib, cnt, mp, ml, s, j, co, po

      k0 = 1
      do while (k0 <= work%nb)
         call shape_run(k0, work%nb, work%ord, work%npp, work%nlp, k1, mp, ml)
         ib = work%ord(k0)
         cnt = k1 - k0 + 1
         if (ml > 0) then
            gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
            co = work%c_off(ib) + 1
            po = work%pr_off(ib) + 1
            do s = 1, work%nspin
               do j = 1, 3
                  call lp%gemm_batched(gemm_shape, work%gchi(co, j), work%dloc(po, s), work%yt(co, j, s))
               end do
            end do
         end if
         k0 = k1 + 1
      end do
   end subroutine xc_grad_gemm_y

   subroutine xc_grad_gemm_rd(lp, work)
      !!
      !! RD = R D and, unrestricted, the cross-spin R_b D_a / R_a D_b, for the
      !! current chunk (a GGA only).
      !!
      type(trc_linalg_t), intent(inout) :: lp
      type(xc_grad_work_t), intent(inout) :: work
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: k0, k1, ib, cnt, mp, ml, s, co, po

      k0 = 1
      do while (k0 <= work%nb)
         call shape_run(k0, work%nb, work%ord, work%npp, work%nlp, k1, mp, ml)
         ib = work%ord(k0)
         cnt = k1 - k0 + 1
         if (ml > 0) then
            gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
            co = work%c_off(ib) + 1
            po = work%pr_off(ib) + 1
            do s = 1, work%nspin
               call lp%gemm_batched(gemm_shape, work%rt(co, s), work%dloc(po, s), work%rd(co, s))
            end do
            if (work%nspin == 2) then
               call lp%gemm_batched(gemm_shape, work%rt(co, 2), work%dloc(po, 1), work%rdx(co, 1))
               call lp%gemm_batched(gemm_shape, work%rt(co, 1), work%dloc(po, 2), work%rdx(co, 2))
            end if
         end if
         k0 = k1 + 1
      end do
   end subroutine xc_grad_gemm_rd

   logical function xc_grad_batch_active(ib, xg, nao, nspin, density, rtol) result(active)
      !!
      !! Host-side density screen, bounding rho on a batch through the same
      !! per-function maxima (`xg%b_amax`) trc_xc.F90's xc_screen_body uses --
      !! plain Fortran, not a device kernel, because `dens`'s host copy already
      !! holds the right numbers (trc_scf_gradient's `!$acc update self(dens)`,
      !! before this is ever called) and nloc is small enough that this costs
      !! nothing next to the GEMMs a surviving batch pays for.
      !!
      integer, intent(in) :: ib, nao, nspin
      type(trc_xc_grid_t), intent(in) :: xg
      real(dp), intent(in) :: density(nao, nao, nspin)
      real(dp), intent(in) :: rtol
      real(dp) :: bound, su
      integer :: s, u, v, au, av
      bound = 0.0_dp
      do s = 1, nspin
         do u = xg%b_aooff(ib), xg%b_aooff(ib + 1) - 1
            au = xg%b_ao(u)
            su = 0.0_dp
            do v = xg%b_aooff(ib), xg%b_aooff(ib + 1) - 1
               av = xg%b_ao(v)
               su = su + abs(density(av, au, s))*xg%b_amax(v)
            end do
            bound = bound + su*xg%b_amax(u)
         end do
      end do
      active = bound > rtol
   end function xc_grad_batch_active

   subroutine shape_run(k0, nb, ord, npp, nlp, k1, mp, ml)
      !! The run of stored batches k0..k1 that share batch ord(k0)'s padded
      !! shape (mp, ml).
      integer, intent(in) :: k0, nb
      integer, intent(in) :: ord(:), npp(:), nlp(:)
      integer, intent(out) :: k1, mp, ml
      mp = npp(ord(k0))
      ml = nlp(ord(k0))
      k1 = k0
      do while (k1 < nb)
         if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
         k1 = k1 + 1
      end do
   end subroutine shape_run

   subroutine xc_grad_weight_coef(npts, fxc, coef)
      !!
      !! coef(g) = qw(g)*fxc(g): `coef` arrives holding qw, on the device.
      !!
      integer, intent(in) :: npts
      real(dp), intent(in) :: fxc(npts)
      real(dp), intent(inout) :: coef(npts)
      integer :: g
      do concurrent(g=1:npts)
         coef(g) = coef(g)*fxc(g)
      end do
   end subroutine xc_grad_weight_coef

   subroutine xc_grad_zero(nchi, ldt, ldr, nspin, is_gga, is_mgga, chi, gchi, rt)
      !! Zero the tiles whose padding a GEMM reads: chi, R for a GGA, and
      !! grad chi for a meta-GGA.
      integer(int64), intent(in) :: nchi, ldt, ldr
      integer, intent(in) :: nspin
      logical, intent(in) :: is_gga, is_mgga
      real(dp), intent(inout) :: chi(ldt), gchi(ldt, 3), rt(ldr, nspin)
      integer(int64) :: i
      integer :: s
      do concurrent(i=1:nchi)
         chi(i) = 0.0_dp
      end do
      if (is_mgga) then
         do concurrent(i=1:nchi)
            gchi(i, 1) = 0.0_dp
            gchi(i, 2) = 0.0_dp
            gchi(i, 3) = 0.0_dp
         end do
      end if
      if (is_gga) then
         do s = 1, nspin
            do concurrent(i=1:nchi)
               rt(i, s) = 0.0_dp
            end do
         end do
      end if
   end subroutine xc_grad_zero

   pure subroutine grad_item_batch(t, nb, off, k, tt)
      !!
      !! Which stored batch (1..nb, storage order) owns work item t: the last k
      !! with off(k) < t, and t's 0-based position inside it. trc_xc.F90's
      !! pair_batch, here because a `do concurrent` body calls only this
      !! module's own routines.
      !!
      !$acc routine seq
      integer, intent(in) :: t, nb
      integer, intent(in) :: off(nb + 1)
      integer, intent(out) :: k, tt
      integer :: lo, hi, mid
      lo = 1
      hi = nb
      do while (lo < hi)
         mid = (lo + hi + 1)/2
         if (off(mid) < t) then
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      k = lo
      tt = t - off(k) - 1
   end subroutine grad_item_batch

   subroutine xc_grad_colloc_tiles(nwork, nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, &
                                   npts, r, b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, ldt, &
                                   is_gga, ldh, nhs, chi, gchi, hchi)
      !!
      !! Collocation into the chunk's padded tiles: one thread per (shell,
      !! point) of every stored batch, point fastest, as trc_xc.F90's
      !! xc_collocate, with the Hessian for a GGA.
      !!
      integer, intent(in) :: nwork, nb, maxnp, nshell, npts, nbsh, nbatch, nhs
      integer, intent(in) :: ord(nb), wk_off(nb + 1)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      integer, intent(in) :: b_off(nbatch + 1), b_shoff(nbatch + 1), b_sh(nbsh), b_shao(nbsh)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: ldt, ldh
      logical, intent(in) :: is_gga
      real(dp), intent(inout) :: chi(ldt), gchi(ldt, 3), hchi(ldh, nhs)
      integer :: t

      if (is_gga) then
         do concurrent(t=1:nwork)
            call xc_grad_colloc_tile2_body(TRC_DC_INDEX(t), nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, &
                                           npts, r, b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, &
                                           ldt, chi, gchi, hchi)
         end do
      else
         do concurrent(t=1:nwork)
            call xc_grad_colloc_tile1_body(TRC_DC_INDEX(t), nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, &
                                           npts, r, b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, &
                                           ldt, chi, gchi)
         end do
      end if
   end subroutine xc_grad_colloc_tiles

   pure subroutine xc_grad_colloc_tile1_body(t, nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, &
                                             npts, r, b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, &
                                             ldt, chi, gchi)
      !$acc routine seq
      integer, intent(in) :: t, nb, maxnp, nshell, npts, nbsh, nbatch
      integer, intent(in) :: ord(nb), wk_off(nb + 1)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      integer, intent(in) :: b_off(nbatch + 1), b_shoff(nbatch + 1), b_sh(nbsh), b_shao(nbsh)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: ldt
      real(dp), intent(inout) :: chi(ldt), gchi(ldt, 3)
      integer :: k, ib, tt, npb, ks, gl, gg, ish, l, nc, m, ld, off, iao, i
      real(dp) :: d(3), cs(NCART_MAX), gs(3, NCART_MAX)

      call grad_item_batch(t, nb, wk_off, k, tt)
      ib = ord(k)
      npb = b_off(ib + 1) - b_off(ib)
      ks = tt/npb
      gl = tt - ks*npb
      gg = b_off(ib) + gl
      ish = b_sh(b_shoff(ib) + ks)
      iao = b_shao(b_shoff(ib) + ks)
      l = sh_l(ish)
      d(1) = r(1, gg) - sh_r(1, ish)
      d(2) = r(2, gg) - sh_r(2, ish)
      d(3) = r(3, gg) - sh_r(3, ish)
      call collocation_shell(l, sh_np(ish), sh_e(1:sh_np(ish), ish), sh_c(1:sh_np(ish), ish), d, cs, gs)
      nc = (l + 1)*(l + 2)/2
      ld = npp(ib)
      off = c_off(ib) + gl + 1
      do m = 1, nc
         i = off + (iao + m - 1)*ld
         chi(i) = cs(m)
         gchi(i, 1) = gs(1, m)
         gchi(i, 2) = gs(2, m)
         gchi(i, 3) = gs(3, m)
      end do
   end subroutine xc_grad_colloc_tile1_body

   pure subroutine xc_grad_colloc_tile2_body(t, nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, &
                                             npts, r, b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, &
                                             ldt, chi, gchi, hchi)
      !$acc routine seq
      integer, intent(in) :: t, nb, maxnp, nshell, npts, nbsh, nbatch
      integer, intent(in) :: ord(nb), wk_off(nb + 1)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      integer, intent(in) :: b_off(nbatch + 1), b_shoff(nbatch + 1), b_sh(nbsh), b_shao(nbsh)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: ldt
      real(dp), intent(inout) :: chi(ldt), gchi(ldt, 3), hchi(ldt, NHESS)
      integer :: k, ib, tt, npb, ks, gl, gg, ish, l, nc, m, ld, off, iao, i
      real(dp) :: d(3), cs(NCART_MAX), gs(3, NCART_MAX), hs(NHESS, NCART_MAX)

      call grad_item_batch(t, nb, wk_off, k, tt)
      ib = ord(k)
      npb = b_off(ib + 1) - b_off(ib)
      ks = tt/npb
      gl = tt - ks*npb
      gg = b_off(ib) + gl
      ish = b_sh(b_shoff(ib) + ks)
      iao = b_shao(b_shoff(ib) + ks)
      l = sh_l(ish)
      d(1) = r(1, gg) - sh_r(1, ish)
      d(2) = r(2, gg) - sh_r(2, ish)
      d(3) = r(3, gg) - sh_r(3, ish)
      call collocation_shell_hessian(l, sh_np(ish), sh_e(1:sh_np(ish), ish), sh_c(1:sh_np(ish), ish), d, cs, gs, hs)
      nc = (l + 1)*(l + 2)/2
      ld = npp(ib)
      off = c_off(ib) + gl + 1
      do m = 1, nc
         i = off + (iao + m - 1)*ld
         chi(i) = cs(m)
         gchi(i, 1) = gs(1, m)
         gchi(i, 2) = gs(2, m)
         gchi(i, 3) = gs(3, m)
         hchi(i, 1) = hs(1, m)
         hchi(i, 2) = hs(2, m)
         hchi(i, 3) = hs(3, m)
         hchi(i, 4) = hs(4, m)
         hchi(i, 5) = hs(5, m)
         hchi(i, 6) = hs(6, m)
      end do
   end subroutine xc_grad_colloc_tile2_body

   subroutine xc_grad_gather_tiles(npairs, nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, &
                                   nbatch, ldd, dloc)
      !!
      !! The density slice of every stored batch, one thread per (b, u, v),
      !! padding written as zero -- trc_xc.F90's xc_gather, with the leading
      !! dimension of the (once-allocated) workspace passed in.
      !!
      integer, intent(in) :: npairs, nb, nspin, nao, nbao, nbatch, ldd
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nspin)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(inout) :: dloc(ldd, nspin)
#ifdef TRC_DEVICE
      integer :: t
      do concurrent(t=1:npairs)
         call xc_grad_gather_tile_body(TRC_DC_INDEX(t), nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, &
                                       ldd, dloc)
      end do
#else
      ! On the host, a batch per iteration, its tile column by column: the
      ! flat form's search for each element's batch, and its mod and
      ! divide, cost several times the copy itself.
      integer :: k
      do concurrent(k=1:nb)
         call xc_grad_gather_batch(TRC_DC_INDEX(k), nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, ldd, &
                                   dloc)
      end do
#endif
   end subroutine xc_grad_gather_tiles

   pure subroutine xc_grad_gather_batch(k, nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, &
                                        ldd, dloc)
      !! Stored batch k's density tiles, as xc_grad_gather_tile_body writes
      !! them element by element.
      !$acc routine seq
      integer, intent(in) :: k, nb, nspin, nao, nbao, nbatch, ldd
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nspin)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(inout) :: dloc(ldd, nspin)
      integer :: ib, nloc, ld, a0, u, v, s, t

      ib = ord(k)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      a0 = b_aooff(ib) - 1
      do s = 1, nspin
         do v = 1, ld
            t = pb_off(k) + (v - 1)*ld
            if (v > nloc) then
               do u = 1, ld
                  dloc(t + u, s) = 0.0_dp
               end do
            else
               do u = 1, nloc
                  dloc(t + u, s) = dmat(b_ao(a0 + u), b_ao(a0 + v), s)
               end do
               do u = nloc + 1, ld
                  dloc(t + u, s) = 0.0_dp
               end do
            end if
         end do
      end do
   end subroutine xc_grad_gather_batch

   pure subroutine xc_grad_gather_tile_body(t, nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, &
                                            nbatch, ldd, dloc)
      !$acc routine seq
      integer, intent(in) :: t, nb, nspin, nao, nbao, nbatch, ldd
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nspin)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(inout) :: dloc(ldd, nspin)
      integer :: k, ib, tt, nloc, ld, u, v, s

      call grad_item_batch(t, nb, pb_off, k, tt)
      ib = ord(k)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      if (u > nloc .or. v > nloc) then
         do s = 1, nspin
            dloc(t, s) = 0.0_dp
         end do
      else
         do s = 1, nspin
            dloc(t, s) = dmat(b_ao(b_aooff(ib) + u - 1), b_ao(b_aooff(ib) + v - 1), s)
         end do
      end if
   end subroutine xc_grad_gather_tile_body

   subroutine xc_grad_points(np, p0, nspin, is_gga, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, &
                             nbatch, nk, kid, coef, ldt, ldr, ldp, npc, chi, gchi, xt, rt, pc, fxc)
      !!
      !! One thread per point of the chunk: rho and grad rho from X = chi D,
      !! the functional, the point's coefficients for the force kernels (`pc`:
      !! w, the potential's derivatives, grad rho per spin), its energy density
      !! for the partition response, and, for a GGA, its row of
      !! R_u = grad rho . grad chi_u, the tile R D is formed from.
      !!
      integer, intent(in) :: np, p0, nspin, npts, nbatch, nk, ldp, npc
      logical, intent(in) :: is_gga
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: ldt, ldr
      real(dp), intent(in) :: chi(ldt), gchi(ldt, 3), xt(ldt, nspin)
      real(dp), intent(inout) :: rt(ldr, nspin), pc(ldp, npc), fxc(npts)
      integer :: g
      do concurrent(g=1:np)
         call xc_grad_point_body(TRC_DC_INDEX(g), p0, nspin, is_gga, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, &
                                 nbatch, nk, kid, coef, ldt, ldr, ldp, npc, chi, gchi, xt, rt, pc, fxc)
      end do
   end subroutine xc_grad_points

   pure subroutine xc_grad_point_body(g, p0, nspin, is_gga, npts, w, batch_of, b_off, b_aooff, c_off, npp, &
                                      active, nbatch, nk, kid, coef, ldt, ldr, ldp, npc, chi, gchi, xt, rt, &
                                      pc, fxc)
      !$acc routine seq
      integer, intent(in) :: g, p0, nspin, npts, nbatch, nk, ldp, npc
      logical, intent(in) :: is_gga
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: ldt, ldr
      real(dp), intent(in) :: chi(ldt), gchi(ldt, 3), xt(ldt, nspin)
      real(dp), intent(inout) :: rt(ldr, nspin), pc(ldp, npc), fxc(npts)
      integer :: gg, ib, nloc, ld, off, s, u, i
      real(dp) :: rho(2), grho(3, 2)
      real(dp) :: sigma, eps, vrho, vsigma
      real(dp) :: va, vb, s_aa, s_ab, s_bb, v_aa, v_ab, v_bb, x

      gg = p0 + g - 1
      ib = batch_of(gg)
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      grho = 0.0_dp
      do s = 1, nspin
         do u = 1, nloc
            i = off + (u - 1)*ld
            x = xt(i, s)
            rho(s) = rho(s) + x*chi(i)
            grho(1, s) = grho(1, s) + 2.0_dp*x*gchi(i, 1)
            grho(2, s) = grho(2, s) + 2.0_dp*x*gchi(i, 2)
            grho(3, s) = grho(3, s) + 2.0_dp*x*gchi(i, 3)
         end do
      end do
      pc(g, 1) = w(gg)
      if (nspin == 1) then
         sigma = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         call xc_eval_point(nk, kid, coef, rho(1), sigma, eps, vrho, vsigma)
         pc(g, 2) = vrho
         pc(g, 3) = vsigma
         pc(g, 4) = grho(1, 1)
         pc(g, 5) = grho(2, 1)
         pc(g, 6) = grho(3, 1)
         fxc(gg) = rho(1)*eps
      else
         s_aa = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         s_bb = grho(1, 2)**2 + grho(2, 2)**2 + grho(3, 2)**2
         s_ab = grho(1, 1)*grho(1, 2) + grho(2, 1)*grho(2, 2) + grho(3, 1)*grho(3, 2)
         call xc_eval_point_polar(nk, kid, coef, rho(1), rho(2), s_aa, s_ab, s_bb, &
                                  eps, va, vb, v_aa, v_ab, v_bb)
         pc(g, 2) = va
         pc(g, 3) = vb
         pc(g, 4) = v_aa
         pc(g, 5) = v_ab
         pc(g, 6) = v_bb
         pc(g, 7) = grho(1, 1)
         pc(g, 8) = grho(2, 1)
         pc(g, 9) = grho(3, 1)
         pc(g, 10) = grho(1, 2)
         pc(g, 11) = grho(2, 2)
         pc(g, 12) = grho(3, 2)
         fxc(gg) = (rho(1) + rho(2))*eps
      end if
      if (is_gga) then
         do s = 1, nspin
            do u = 1, nloc
               i = off + (u - 1)*ld
               rt(i, s) = grho(1, s)*gchi(i, 1) + grho(2, s)*gchi(i, 2) + grho(3, s)*gchi(i, 3)
            end do
         end do
      end if
   end subroutine xc_grad_point_body

   subroutine xc_grad_points_mgga(np, p0, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                  nk, kid, coef, ldt, ldr, ldy, ldp, npc, chi, gchi, xt, yt, rt, pc, fxc)
      !!
      !! xc_grad_points for a meta-GGA: tau per spin from its row of Y_j =
      !! (d chi/dx_j) D, tau = 1/2 sum_u Y_u . grad chi_u (trc_xc.F90's
      !! xc_point_mgga_body), the functional with tau, and vtau appended to
      !! the point's coefficients (pc column 7 restricted, 13/14 unrestricted).
      !! A separate kernel, so the LDA/GGA one compiles to what it did.
      !!
      integer, intent(in) :: np, p0, nspin, npts, nbatch, nk, ldp, npc
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: ldt, ldr, ldy
      real(dp), intent(in) :: chi(ldt), gchi(ldt, 3), xt(ldt, nspin), yt(ldy, 3, nspin)
      real(dp), intent(inout) :: rt(ldr, nspin), pc(ldp, npc), fxc(npts)
      integer :: g
      do concurrent(g=1:np)
         call xc_grad_point_mgga_body(TRC_DC_INDEX(g), p0, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, &
                                      nbatch, nk, kid, coef, ldt, ldr, ldy, ldp, npc, chi, gchi, xt, yt, rt, pc, fxc)
      end do
   end subroutine xc_grad_points_mgga

   pure subroutine xc_grad_point_mgga_body(g, p0, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, &
                                           nbatch, nk, kid, coef, ldt, ldr, ldy, ldp, npc, chi, gchi, xt, yt, rt, &
                                           pc, fxc)
      !$acc routine seq
      integer, intent(in) :: g, p0, nspin, npts, nbatch, nk, ldp, npc
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: ldt, ldr, ldy
      real(dp), intent(in) :: chi(ldt), gchi(ldt, 3), xt(ldt, nspin), yt(ldy, 3, nspin)
      real(dp), intent(inout) :: rt(ldr, nspin), pc(ldp, npc), fxc(npts)
      integer :: gg, ib, nloc, ld, off, s, u, i
      real(dp) :: rho(2), grho(3, 2), tau(2), vtau(2)
      real(dp) :: sigma, eps, vrho, vsigma
      real(dp) :: va, vb, s_aa, s_ab, s_bb, v_aa, v_ab, v_bb, x

      gg = p0 + g - 1
      ib = batch_of(gg)
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      grho = 0.0_dp
      tau = 0.0_dp
      do s = 1, nspin
         do u = 1, nloc
            i = off + (u - 1)*ld
            x = xt(i, s)
            rho(s) = rho(s) + x*chi(i)
            grho(1, s) = grho(1, s) + 2.0_dp*x*gchi(i, 1)
            grho(2, s) = grho(2, s) + 2.0_dp*x*gchi(i, 2)
            grho(3, s) = grho(3, s) + 2.0_dp*x*gchi(i, 3)
            tau(s) = tau(s) + yt(i, 1, s)*gchi(i, 1) + yt(i, 2, s)*gchi(i, 2) + yt(i, 3, s)*gchi(i, 3)
         end do
         tau(s) = 0.5_dp*tau(s)
      end do
      vtau = 0.0_dp
      pc(g, 1) = w(gg)
      if (nspin == 1) then
         sigma = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         call xc_eval_point_mgga(nk, kid, coef, rho(1), sigma, tau(1), eps, vrho, vsigma, vtau(1))
         pc(g, 2) = vrho
         pc(g, 3) = vsigma
         pc(g, 4) = grho(1, 1)
         pc(g, 5) = grho(2, 1)
         pc(g, 6) = grho(3, 1)
         pc(g, 7) = vtau(1)
         fxc(gg) = rho(1)*eps
      else
         s_aa = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         s_bb = grho(1, 2)**2 + grho(2, 2)**2 + grho(3, 2)**2
         s_ab = grho(1, 1)*grho(1, 2) + grho(2, 1)*grho(2, 2) + grho(3, 1)*grho(3, 2)
         call xc_eval_point_mgga_polar(nk, kid, coef, rho(1), rho(2), s_aa, s_ab, s_bb, tau(1), tau(2), &
                                       eps, va, vb, v_aa, v_ab, v_bb, vtau(1), vtau(2))
         pc(g, 2) = va
         pc(g, 3) = vb
         pc(g, 4) = v_aa
         pc(g, 5) = v_ab
         pc(g, 6) = v_bb
         pc(g, 7) = grho(1, 1)
         pc(g, 8) = grho(2, 1)
         pc(g, 9) = grho(3, 1)
         pc(g, 10) = grho(1, 2)
         pc(g, 11) = grho(2, 2)
         pc(g, 12) = grho(3, 2)
         pc(g, 13) = vtau(1)
         pc(g, 14) = vtau(2)
         fxc(gg) = (rho(1) + rho(2))*eps
      end if
      do s = 1, nspin
         do u = 1, nloc
            i = off + (u - 1)*ld
            rt(i, s) = grho(1, s)*gchi(i, 1) + grho(2, s)*gchi(i, 2) + grho(3, s)*gchi(i, 3)
         end do
      end do
   end subroutine xc_grad_point_mgga_body

   subroutine xc_grad_points_ext(np, p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                 ldt, ldr, ldp, npc, gchi, grho, vrho, vsigma, rt, pc)
      !!
      !! As xc_grad_points for a potential already evaluated on the grid
      !! (restricted GGA): the point's coefficients copied from it, and its
      !! row of R_u = grad rho . grad chi_u.
      !!
      integer, intent(in) :: np, p0, npts, nbatch, ldp, npc
      real(dp), intent(in) :: w(npts), grho(3, npts), vrho(npts), vsigma(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch)
      integer(int64), intent(in) :: ldt, ldr
      real(dp), intent(in) :: gchi(ldt, 3)
      real(dp), intent(inout) :: rt(ldr, 1), pc(ldp, npc)
      integer :: g
      do concurrent(g=1:np)
         call xc_grad_point_ext_body(TRC_DC_INDEX(g), p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                     ldt, ldr, ldp, npc, gchi, grho, vrho, vsigma, rt, pc)
      end do
   end subroutine xc_grad_points_ext

   pure subroutine xc_grad_point_ext_body(g, p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                          ldt, ldr, ldp, npc, gchi, grho, vrho, vsigma, rt, pc)
      !$acc routine seq
      integer, intent(in) :: g, p0, npts, nbatch, ldp, npc
      real(dp), intent(in) :: w(npts), grho(3, npts), vrho(npts), vsigma(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch)
      integer(int64), intent(in) :: ldt, ldr
      real(dp), intent(in) :: gchi(ldt, 3)
      real(dp), intent(inout) :: rt(ldr, 1), pc(ldp, npc)
      integer :: gg, ib, nloc, ld, off, u, i
      real(dp) :: grx, gry, grz

      gg = p0 + g - 1
      ib = batch_of(gg)
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      grx = grho(1, gg)
      gry = grho(2, gg)
      grz = grho(3, gg)
      pc(g, 1) = w(gg)
      pc(g, 2) = vrho(gg)
      pc(g, 3) = vsigma(gg)
      pc(g, 4) = grx
      pc(g, 5) = gry
      pc(g, 6) = grz
      do u = 1, nloc
         i = off + (u - 1)*ld
         rt(i, 1) = grx*gchi(i, 1) + gry*gchi(i, 2) + grz*gchi(i, 3)
      end do
   end subroutine xc_grad_point_ext_body

   pure subroutine xc_grad_term(nspin, is_gga, is_mgga, pcv, gx, hx, x, rm, rx, y, e)
      !!
      !! Force density of one (point, function) pair: e_k = sum_s [P_sk X_s +
      !! Q1_sk RD_s + Q2_sk RDx_s]. For restricted densities P_k = w (v_rho dchi_k +
      !! 2 v_sigma (grad rho . H)_k) and Q1_k = w 2 v_sigma dchi_k. Unrestricted
      !! densities add the v_ab cross terms. H is packed xx, xy, xz, yy, yz, zz.
      !! A meta-GGA adds, per spin, w 1/2 vtau_s (H . Y_s)_k.
      !!
      !$acc routine seq
      integer, intent(in) :: nspin
      logical, intent(in) :: is_gga, is_mgga
      real(dp), intent(in) :: pcv(XC_GRAD_NPC), gx(3), hx(NHESS), x(2), rm(2), rx(2), y(3, 2)
      real(dp), intent(out) :: e(3)
      real(dp) :: hda(3), hdb(3)
      real(dp) :: wg, pa, pb, vt
      integer :: k, s

      wg = pcv(1)
      if (nspin == 1) then
         if (is_gga) then
            hda(1) = pcv(4)*hx(1) + pcv(5)*hx(2) + pcv(6)*hx(3)
            hda(2) = pcv(4)*hx(2) + pcv(5)*hx(4) + pcv(6)*hx(5)
            hda(3) = pcv(4)*hx(3) + pcv(5)*hx(5) + pcv(6)*hx(6)
            do k = 1, 3
               pa = wg*(pcv(2)*gx(k) + 2.0_dp*pcv(3)*hda(k))
               e(k) = pa*x(1) + wg*2.0_dp*pcv(3)*gx(k)*rm(1)
            end do
         else
            do k = 1, 3
               e(k) = wg*pcv(2)*gx(k)*x(1)
            end do
         end if
      else
         if (is_gga) then
            hda(1) = pcv(7)*hx(1) + pcv(8)*hx(2) + pcv(9)*hx(3)
            hda(2) = pcv(7)*hx(2) + pcv(8)*hx(4) + pcv(9)*hx(5)
            hda(3) = pcv(7)*hx(3) + pcv(8)*hx(5) + pcv(9)*hx(6)
            hdb(1) = pcv(10)*hx(1) + pcv(11)*hx(2) + pcv(12)*hx(3)
            hdb(2) = pcv(10)*hx(2) + pcv(11)*hx(4) + pcv(12)*hx(5)
            hdb(3) = pcv(10)*hx(3) + pcv(11)*hx(5) + pcv(12)*hx(6)
            do k = 1, 3
               pa = wg*(pcv(2)*gx(k) + 2.0_dp*pcv(4)*hda(k) + pcv(5)*hdb(k))
               pb = wg*(pcv(3)*gx(k) + 2.0_dp*pcv(6)*hdb(k) + pcv(5)*hda(k))
               e(k) = pa*x(1) + pb*x(2) &
                      + wg*2.0_dp*pcv(4)*gx(k)*rm(1) + wg*2.0_dp*pcv(6)*gx(k)*rm(2) &
                      + wg*pcv(5)*gx(k)*rx(1) + wg*pcv(5)*gx(k)*rx(2)
            end do
         else
            do k = 1, 3
               e(k) = wg*pcv(2)*gx(k)*x(1) + wg*pcv(3)*gx(k)*x(2)
            end do
         end if
      end if
      if (is_mgga) then
         do s = 1, nspin
            if (nspin == 1) then
               vt = 0.5_dp*wg*pcv(7)
            else
               vt = 0.5_dp*wg*pcv(12 + s)
            end if
            e(1) = e(1) + vt*(hx(1)*y(1, s) + hx(2)*y(2, s) + hx(3)*y(3, s))
            e(2) = e(2) + vt*(hx(2)*y(1, s) + hx(4)*y(2, s) + hx(5)*y(3, s))
            e(3) = e(3) + vt*(hx(3)*y(1, s) + hx(5)*y(2, s) + hx(6)*y(3, s))
         end do
      end if
   end subroutine xc_grad_term

   subroutine xc_grad_forces(work, b, xg, gresp, grad)
      !!
      !! Forces of one chunk: Pulay onto each function's atom and, with `gresp`,
      !! point motion onto each point's owner.
      !!
      !! DEVICE. The Pulay sum uses XC_GRAD_LANES threads per function, walking the
      !! tile column point-fastest so adjacent threads read adjacent points and loads
      !! coalesce. One thread per function was 470 ms -> 39 ms on w60/def2-SVP PBE
      !! (V100). A second kernel sums the lanes and scatters atomically, since
      !! functions of different batches share atoms.
      !!
      !! HOST. One pass per batch forms each (point, function) density once and adds
      !! it into both sums. The per-point device layout made this step 3.8 s at
      !! w20/def2-SVP PBE; now 0.5 s. Every sum runs in the device's lane order.
      !!
      type(xc_grad_work_t), intent(inout) :: work
      !! The current chunk, its X (xt), RD (rd, rdx) and point
      !! coefficients (pc) formed; fp/qp/eb are its scratch.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      logical, intent(in) :: gresp
      real(dp), intent(inout) :: grad(3, b%natm)
#ifdef TRC_DEVICE

      call xc_grad_pulay_lanes(work%nmu, work%nb, work%ord, work%mw_off, work%nspin, work%is_gga, work%is_mgga, &
                               work%p0, xg%b_off, work%c_off, work%npp, xg%nbatch, work%ldt, work%ldh, work%nhs, &
                               work%ldr, work%ldx, work%ldy, work%npc, work%gchi, work%hchi, work%xt, work%rd, &
                               work%rdx, work%yt, work%ldp, work%pc, work%ldf, work%fp)
      call xc_grad_pulay_scatter(work%nmu, work%nb, work%ord, work%mw_off, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                                 b%nao, work%ao_atom, xg%nbatch, work%ldf, work%fp, b%natm, grad)
      if (gresp) then
         call xc_grad_pointmotion(work%np, work%p0, work%nspin, work%is_gga, work%is_mgga, xg%npts, xg%atom, &
                                  xg%batch_of, xg%b_off, xg%b_aooff, work%c_off, work%npp, work%active, xg%nbatch, &
                                  work%ldt, work%ldh, work%nhs, work%ldr, work%ldx, work%ldy, work%npc, work%gchi, &
                                  work%hchi, work%xt, work%rd, work%rdx, work%yt, work%pc, work%ldp, b%natm, grad)
      end if
#else
      integer :: k, ib, mu, t, at, g, gg

      call xc_grad_force_batches(work%nb, work%ord, work%mw_off, work%nspin, work%is_gga, work%is_mgga, gresp, &
                                 work%p0, xg%b_off, work%c_off, work%npp, xg%nbatch, work%ldt, work%ldh, work%nhs, &
                                 work%ldr, work%ldx, work%ldy, work%npc, work%gchi, work%hchi, work%xt, work%rd, &
                                 work%rdx, work%yt, work%ldp, work%pc, work%ldf, work%fp, work%ldq, work%qp, work%eb)
      do k = 1, work%nb
         ib = work%ord(k)
         do mu = 1, work%mw_off(k + 1) - work%mw_off(k)
            t = work%mw_off(k) + mu
            at = work%ao_atom(xg%b_ao(xg%b_aooff(ib) + mu - 1))
            grad(1, at) = grad(1, at) + work%fp(t, 1)
            grad(2, at) = grad(2, at) + work%fp(t, 2)
            grad(3, at) = grad(3, at) + work%fp(t, 3)
         end do
      end do
      if (gresp) then
         do g = 1, work%np
            gg = work%p0 + g - 1
            if (work%active(xg%batch_of(gg)) == 0) cycle
            at = xg%atom(gg)
            if (at > 0) then
               grad(1, at) = grad(1, at) + work%qp(g, 1)
               grad(2, at) = grad(2, at) + work%qp(g, 2)
               grad(3, at) = grad(3, at) + work%qp(g, 3)
            end if
         end do
      end if
#endif
   end subroutine xc_grad_forces

#ifdef TRC_DEVICE
   subroutine xc_grad_pulay_lanes(nmu, nb, ord, mw_off, nspin, is_gga, is_mgga, p0, b_off, c_off, npp, nbatch, ldt, &
                                  ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, rd, rdx, yt, ldp, pc, ldf, fp)
      !!
      !! DEVICE, the Pulay sum's first kernel: one thread per (function, lane)
      !! into fp's row t.
      !!
      integer, intent(in) :: nmu, nb, nspin, p0, nbatch, nhs, npc, ldp, ldf
      logical, intent(in) :: is_gga, is_mgga
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_off(nbatch + 1), c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: ldt, ldh, ldr, ldx, ldy
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nspin), rd(ldr, nspin), rdx(ldx, nspin)
      real(dp), intent(in) :: yt(ldy, 3, nspin)
      real(dp), intent(in) :: pc(ldp, npc)
      real(dp), intent(inout) :: fp(ldf, 3)
      real(dp) :: f(3)
      integer :: t

      do concurrent(t=1:nmu*XC_GRAD_LANES) local(f)
         call xc_grad_pulay_lane(TRC_DC_INDEX(t), nb, ord, mw_off, nspin, is_gga, is_mgga, p0, b_off, c_off, npp, nbatch, &
                                 ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, rd, rdx, yt, ldp, pc, f)
         fp(t, 1) = f(1)
         fp(t, 2) = f(2)
         fp(t, 3) = f(3)
      end do
   end subroutine xc_grad_pulay_lanes

   subroutine xc_grad_pulay_scatter(nmu, nb, ord, mw_off, b_aooff, nbao, b_ao, nao, ao_atom, nbatch, ldf, fp, &
                                    natm, grad)
      !!
      !! DEVICE, the Pulay sum's second kernel: each function's lanes summed
      !! and added onto its atom, atomic -- functions of different batches
      !! share atoms.
      !!
      integer, intent(in) :: nmu, nb, nbao, nao, nbatch, ldf, natm
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_aooff(nbatch + 1), b_ao(nbao), ao_atom(nao)
      real(dp), intent(in) :: fp(ldf, 3)
      real(dp), intent(inout) :: grad(3, natm)
      real(dp) :: f(3)
      integer :: m, at

      do concurrent(m=1:nmu) local(f, at)
         call xc_grad_pulay_sum(TRC_DC_INDEX(m), nb, ord, mw_off, b_aooff, nbao, b_ao, nao, ao_atom, nbatch, ldf, fp, f, at)
         !$acc atomic update
         grad(1, at) = grad(1, at) + f(1)
         !$acc atomic update
         grad(2, at) = grad(2, at) + f(2)
         !$acc atomic update
         grad(3, at) = grad(3, at) + f(3)
      end do
   end subroutine xc_grad_pulay_scatter

#else
   subroutine xc_grad_force_batches(nb, ord, mw_off, nspin, is_gga, is_mgga, gresp, p0, b_off, c_off, npp, nbatch, &
                                    ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, rd, rdx, yt, ldp, pc, ldf, fp, &
                                    ldq, qp, eb)
      !!
      !! HOST, every stored batch's force partials (xc_grad_force_batch): the
      !! iterations write disjoint rows of fp, qp and eb.
      !!
      integer, intent(in) :: nb, nspin, p0, nbatch, nhs, npc, ldp, ldf, ldq
      logical, intent(in) :: is_gga, is_mgga, gresp
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_off(nbatch + 1), c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: ldt, ldh, ldr, ldx, ldy
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nspin), rd(ldr, nspin), rdx(ldx, nspin)
      real(dp), intent(in) :: yt(ldy, 3, nspin)
      real(dp), intent(in) :: pc(ldp, npc)
      real(dp), intent(inout) :: fp(ldf, 3), qp(ldq, 3), eb(ldq, 3)
      integer :: k

      do concurrent(k=1:nb)
         call xc_grad_force_batch(TRC_DC_INDEX(k), nb, ord, mw_off, nspin, is_gga, is_mgga, gresp, p0, b_off, c_off, npp, nbatch, &
                                  ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, rd, rdx, yt, ldp, pc, ldf, fp, &
                                  ldq, qp, eb)
      end do
   end subroutine xc_grad_force_batches
#endif

   pure subroutine xc_grad_pulay_lane(t, nb, ord, mw_off, nspin, is_gga, is_mgga, p0, b_off, c_off, npp, nbatch, ldt, &
                                      ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, rd, rdx, yt, ldp, pc, f)
      !!
      !! One (function, lane) of the device's Pulay sum: lane l of function m
      !! (t = (m-1) XC_GRAD_LANES + l) sums the force density over the points
      !! l, l + XC_GRAD_LANES, ... of m's batch.
      !!
      !$acc routine seq
      integer, intent(in) :: t, nb, nspin, p0, nbatch, nhs, npc, ldp
      logical, intent(in) :: is_gga, is_mgga
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_off(nbatch + 1), c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: ldt, ldh, ldr, ldx, ldy
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nspin), rd(ldr, nspin), rdx(ldx, nspin)
      real(dp), intent(in) :: yt(ldy, 3, nspin)
      real(dp), intent(in) :: pc(ldp, npc)
      real(dp), intent(out) :: f(3)
      integer :: k, ib, mu, m, lane, npb, lg0
      integer(int64) :: col

      m = (t - 1)/XC_GRAD_LANES + 1
      lane = t - (m - 1)*XC_GRAD_LANES
      call grad_item_batch(m, nb, mw_off, k, mu)
      ib = ord(k)
      npb = b_off(ib + 1) - b_off(ib)
      col = int(c_off(ib), int64) + int(mu, int64)*int(npp(ib), int64)
      lg0 = b_off(ib) - p0
      call xc_grad_column_sum(lane, XC_GRAD_LANES, npb, col, lg0, nspin, is_gga, is_mgga, ldt, ldh, nhs, ldr, ldx, &
                              ldy, npc, gchi, hchi, xt, rd, rdx, yt, ldp, pc, f)
   end subroutine xc_grad_pulay_lane

   pure subroutine xc_grad_pulay_sum(m, nb, ord, mw_off, b_aooff, nbao, b_ao, nao, ao_atom, nbatch, ldf, fp, &
                                     f, at)
      !!
      !! Function m's lanes summed, -2 x that, and the atom m sits on.
      !!
      !$acc routine seq
      integer, intent(in) :: m, nb, nbao, nao, nbatch, ldf
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_aooff(nbatch + 1), b_ao(nbao), ao_atom(nao)
      real(dp), intent(in) :: fp(ldf, 3)
      real(dp), intent(out) :: f(3)
      integer, intent(out) :: at
      integer :: k, mu, l, t0

      call grad_item_batch(m, nb, mw_off, k, mu)
      at = ao_atom(b_ao(b_aooff(ord(k)) + mu))
      t0 = (m - 1)*XC_GRAD_LANES
      f = 0.0_dp
      do l = 1, XC_GRAD_LANES
         f(1) = f(1) + fp(t0 + l, 1)
         f(2) = f(2) + fp(t0 + l, 2)
         f(3) = f(3) + fp(t0 + l, 3)
      end do
      f(1) = -2.0_dp*f(1)
      f(2) = -2.0_dp*f(2)
      f(3) = -2.0_dp*f(3)
   end subroutine xc_grad_pulay_sum

   pure subroutine xc_grad_column_sum(first, stride, npb, col, lg0, nspin, is_gga, is_mgga, ldt, ldh, nhs, ldr, ldx, &
                                      ldy, npc, gchi, hchi, xt, rd, rdx, yt, ldp, pc, f)
      !!
      !! The force density of one function, summed over the points
      !! first, first + stride, ... (1-based, at most npb) of its tile column,
      !! which starts after element `col`; point gl's coefficients are pc's row
      !! lg0 + gl.
      !!
      !$acc routine seq
      integer, intent(in) :: first, stride, npb, lg0, nspin, nhs, npc, ldp
      integer(int64), intent(in) :: col, ldt, ldh, ldr, ldx, ldy
      logical, intent(in) :: is_gga, is_mgga
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nspin), rd(ldr, nspin), rdx(ldx, nspin)
      real(dp), intent(in) :: yt(ldy, 3, nspin)
      real(dp), intent(in) :: pc(ldp, npc)
      real(dp), intent(out) :: f(3)
      real(dp) :: pcv(XC_GRAD_NPC), gx(3), hx(NHESS), x(2), rm(2), rx(2), y(3, 2), e(3)
      integer(int64) :: i
      integer :: gl

      pcv = 0.0_dp
      hx = 0.0_dp
      x = 0.0_dp
      rm = 0.0_dp
      rx = 0.0_dp
      y = 0.0_dp
      f = 0.0_dp
      do gl = first, npb, stride
         i = col + gl
         call xc_grad_load(i, lg0 + gl, nspin, is_gga, is_mgga, ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, &
                           xt, rd, rdx, yt, ldp, pc, pcv, gx, hx, x, rm, rx, y)
         call xc_grad_term(nspin, is_gga, is_mgga, pcv, gx, hx, x, rm, rx, y, e)
         f(1) = f(1) + e(1)
         f(2) = f(2) + e(2)
         f(3) = f(3) + e(3)
      end do
   end subroutine xc_grad_column_sum

   pure subroutine xc_grad_force_batch(k, nb, ord, mw_off, nspin, is_gga, is_mgga, gresp, p0, b_off, c_off, npp, &
                                       nbatch, ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, rd, rdx, yt, ldp, &
                                       pc, ldf, fp, ldq, qp, eb)
      !!
      !! The host's per-batch form (xc_grad_forces, HOST): batch k's functions
      !! into fp's rows mw_off(k) + 1.., -2 x their sums, and, with `gresp`,
      !! its points into qp's rows b_off - p0 + 1.., 2 x theirs. A column's
      !! densities go through eb's rows for those points first, so the loop
      !! that forms them carries no sum and vectorises.
      !!
      !$acc routine seq
      integer, intent(in) :: k, nb, nspin, p0, nbatch, nhs, npc, ldp, ldf, ldq
      logical, intent(in) :: is_gga, is_mgga, gresp
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_off(nbatch + 1), c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: ldt, ldh, ldr, ldx, ldy
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nspin), rd(ldr, nspin), rdx(ldx, nspin)
      real(dp), intent(in) :: yt(ldy, 3, nspin)
      real(dp), intent(in) :: pc(ldp, npc)
      real(dp), intent(inout) :: fp(ldf, 3), qp(ldq, 3), eb(ldq, 3)
      real(dp) :: f(3)
      integer(int64) :: col
      integer :: ib, mu, nloc, npb, lg0, gl, lg, t

      ib = ord(k)
      nloc = mw_off(k + 1) - mw_off(k)
      if (nloc == 0) return
      npb = b_off(ib + 1) - b_off(ib)
      lg0 = b_off(ib) - p0
      if (gresp) then
         do gl = 1, npb
            qp(lg0 + gl, 1) = 0.0_dp
            qp(lg0 + gl, 2) = 0.0_dp
            qp(lg0 + gl, 3) = 0.0_dp
         end do
      end if
      do mu = 1, nloc
         col = int(c_off(ib), int64) + int(mu - 1, int64)*int(npp(ib), int64)
         ! Literal nspin, is_gga and npc, so the inlined density has no
         ! branches left in it (a meta-GGA takes the general form).
         if (is_mgga) then
            call xc_grad_column(nspin, .true., .true., npc, npb, col, lg0, ldt, ldh, nhs, ldr, ldx, ldy, gchi, hchi, &
                                xt, rd, rdx, yt, ldp, pc, ldq, eb)
         else if (nspin == 1 .and. is_gga) then
            call xc_grad_column(1, .true., .false., 6, npb, col, lg0, ldt, ldh, nhs, ldr, ldx, ldy, gchi, hchi, xt, &
                                rd, rdx, yt, ldp, pc, ldq, eb)
         else if (nspin == 1) then
            call xc_grad_column(1, .false., .false., 6, npb, col, lg0, ldt, ldh, nhs, ldr, ldx, ldy, gchi, hchi, xt, &
                                rd, rdx, yt, ldp, pc, ldq, eb)
         else if (is_gga) then
            call xc_grad_column(2, .true., .false., 12, npb, col, lg0, ldt, ldh, nhs, ldr, ldx, ldy, gchi, hchi, xt, &
                                rd, rdx, yt, ldp, pc, ldq, eb)
         else
            call xc_grad_column(2, .false., .false., 12, npb, col, lg0, ldt, ldh, nhs, ldr, ldx, ldy, gchi, hchi, xt, &
                                rd, rdx, yt, ldp, pc, ldq, eb)
         end if
         f = 0.0_dp
         do gl = 1, npb
            lg = lg0 + gl
            f(1) = f(1) + eb(lg, 1)
            f(2) = f(2) + eb(lg, 2)
            f(3) = f(3) + eb(lg, 3)
         end do
         t = mw_off(k) + mu
         fp(t, 1) = -2.0_dp*f(1)
         fp(t, 2) = -2.0_dp*f(2)
         fp(t, 3) = -2.0_dp*f(3)
         if (gresp) then
            do gl = 1, npb
               lg = lg0 + gl
               qp(lg, 1) = qp(lg, 1) + eb(lg, 1)
               qp(lg, 2) = qp(lg, 2) + eb(lg, 2)
               qp(lg, 3) = qp(lg, 3) + eb(lg, 3)
            end do
         end if
      end do
      if (gresp) then
         do gl = 1, npb
            qp(lg0 + gl, 1) = 2.0_dp*qp(lg0 + gl, 1)
            qp(lg0 + gl, 2) = 2.0_dp*qp(lg0 + gl, 2)
            qp(lg0 + gl, 3) = 2.0_dp*qp(lg0 + gl, 3)
         end do
      end if
   end subroutine xc_grad_force_batch

   pure subroutine xc_grad_column(nspin, is_gga, is_mgga, npc, npb, col, lg0, ldt, ldh, nhs, ldr, ldx, ldy, gchi, &
                                  hchi, xt, rd, rdx, yt, ldp, pc, ldq, eb)
      !! One function's force density at each of its batch's npb points, into
      !! eb's rows lg0 + 1...
      !$acc routine seq
      integer, intent(in) :: nspin, npc, npb, lg0, nhs, ldp, ldq
      logical, intent(in) :: is_gga, is_mgga
      integer(int64), intent(in) :: col, ldt, ldh, ldr, ldx, ldy
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nspin), rd(ldr, nspin), rdx(ldx, nspin)
      real(dp), intent(in) :: yt(ldy, 3, nspin)
      real(dp), intent(in) :: pc(ldp, npc)
      real(dp), intent(inout) :: eb(ldq, 3)
      real(dp) :: pcv(XC_GRAD_NPC), gx(3), hx(NHESS), x(2), rm(2), rx(2), y(3, 2), e(3)
      real(dp) :: wg, h1, h2, h3, gk
      integer(int64) :: i
      integer :: gl, lg, kk

      if (nspin == 1 .and. .not. is_mgga) then
         ! xc_grad_term's restricted lines, term for term in its order.
         if (is_gga) then
            do gl = 1, npb
               i = col + gl
               lg = lg0 + gl
               wg = pc(lg, 1)
               h1 = pc(lg, 4)*hchi(i, 1) + pc(lg, 5)*hchi(i, 2) + pc(lg, 6)*hchi(i, 3)
               h2 = pc(lg, 4)*hchi(i, 2) + pc(lg, 5)*hchi(i, 4) + pc(lg, 6)*hchi(i, 5)
               h3 = pc(lg, 4)*hchi(i, 3) + pc(lg, 5)*hchi(i, 5) + pc(lg, 6)*hchi(i, 6)
               eb(lg, 1) = wg*(pc(lg, 2)*gchi(i, 1) + 2.0_dp*pc(lg, 3)*h1)*xt(i, 1) &
                           + wg*2.0_dp*pc(lg, 3)*gchi(i, 1)*rd(i, 1)
               eb(lg, 2) = wg*(pc(lg, 2)*gchi(i, 2) + 2.0_dp*pc(lg, 3)*h2)*xt(i, 1) &
                           + wg*2.0_dp*pc(lg, 3)*gchi(i, 2)*rd(i, 1)
               eb(lg, 3) = wg*(pc(lg, 2)*gchi(i, 3) + 2.0_dp*pc(lg, 3)*h3)*xt(i, 1) &
                           + wg*2.0_dp*pc(lg, 3)*gchi(i, 3)*rd(i, 1)
            end do
         else
            do gl = 1, npb
               i = col + gl
               lg = lg0 + gl
               do kk = 1, 3
                  gk = gchi(i, kk)
                  eb(lg, kk) = pc(lg, 1)*pc(lg, 2)*gk*xt(i, 1)
               end do
            end do
         end if
         return
      end if
      pcv = 0.0_dp
      hx = 0.0_dp
      x = 0.0_dp
      rm = 0.0_dp
      rx = 0.0_dp
      y = 0.0_dp
      do gl = 1, npb
         call xc_grad_load(col + gl, lg0 + gl, nspin, is_gga, is_mgga, ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, &
                           hchi, xt, rd, rdx, yt, ldp, pc, pcv, gx, hx, x, rm, rx, y)
         call xc_grad_term(nspin, is_gga, is_mgga, pcv, gx, hx, x, rm, rx, y, e)
         eb(lg0 + gl, 1) = e(1)
         eb(lg0 + gl, 2) = e(2)
         eb(lg0 + gl, 3) = e(3)
      end do
   end subroutine xc_grad_column

   pure subroutine xc_grad_load(i, lg, nspin, is_gga, is_mgga, ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, &
                                rd, rdx, yt, ldp, pc, pcv, gx, hx, x, rm, rx, y)
      !!
      !! What xc_grad_term reads for tile element i, point row lg of pc.
      !!
      !$acc routine seq
      integer(int64), intent(in) :: i, ldt, ldh, ldr, ldx, ldy
      integer, intent(in) :: lg, nspin, nhs, npc, ldp
      logical, intent(in) :: is_gga, is_mgga
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nspin), rd(ldr, nspin), rdx(ldx, nspin)
      real(dp), intent(in) :: yt(ldy, 3, nspin)
      real(dp), intent(in) :: pc(ldp, npc)
      real(dp), intent(inout) :: pcv(XC_GRAD_NPC), gx(3), hx(NHESS), x(2), rm(2), rx(2), y(3, 2)
      integer :: j, s

      do j = 1, npc
         pcv(j) = pc(lg, j)
      end do
      gx(1) = gchi(i, 1)
      gx(2) = gchi(i, 2)
      gx(3) = gchi(i, 3)
      if (is_gga) then
         do j = 1, NHESS
            hx(j) = hchi(i, j)
         end do
      end if
      do s = 1, nspin
         x(s) = xt(i, s)
         if (is_gga) rm(s) = rd(i, s)
         if (is_gga .and. nspin == 2) rx(s) = rdx(i, s)
         if (is_mgga) then
            y(1, s) = yt(i, 1, s)
            y(2, s) = yt(i, 2, s)
            y(3, s) = yt(i, 3, s)
         end if
      end do
   end subroutine xc_grad_load

   subroutine xc_grad_pointmotion(np, p0, nspin, is_gga, is_mgga, npts, g_atom, batch_of, b_off, b_aooff, c_off, npp, &
                                  active, nbatch, ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, rd, rdx, yt, pc, &
                                  ldp, natm, grad)
      !!
      !! GRID RESPONSE, point-motion piece (this module's header, A): the same
      !! force density summed over the point's local functions instead, +2 x
      !! that onto the atom that OWNS the point. One thread per point, atomic.
      !!
      integer, intent(in) :: np, p0, nspin, npts, nbatch, npc, ldp, natm, nhs
      logical, intent(in) :: is_gga, is_mgga
      integer, intent(in) :: g_atom(npts), batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch), active(nbatch)
      integer(int64), intent(in) :: ldt, ldh, ldr, ldx, ldy
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nspin), rd(ldr, nspin), rdx(ldx, nspin)
      real(dp), intent(in) :: yt(ldy, 3, nspin)
      real(dp), intent(in) :: pc(ldp, npc)
      real(dp), intent(inout) :: grad(3, natm)
      integer :: g, at
      real(dp) :: q(3)
#ifdef TRC_DEVICE
      do concurrent(g=1:np) local(q, at)
         call xc_grad_pointmotion_body(TRC_DC_INDEX(g), p0, nspin, is_gga, is_mgga, npts, g_atom, batch_of, b_off, b_aooff, c_off, &
                                       npp, active, nbatch, ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, rd, &
                                       rdx, yt, pc, ldp, q, at)
         if (at > 0) then
            !$acc atomic update
            grad(1, at) = grad(1, at) + q(1)
            !$acc atomic update
            grad(2, at) = grad(2, at) + q(2)
            !$acc atomic update
            grad(3, at) = grad(3, at) + q(3)
         end if
      end do
#else
      do g = 1, np
         call xc_grad_pointmotion_body(g, p0, nspin, is_gga, is_mgga, npts, g_atom, batch_of, b_off, b_aooff, c_off, &
                                       npp, active, nbatch, ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, xt, rd, &
                                       rdx, yt, pc, ldp, q, at)
         if (at > 0) then
            grad(1, at) = grad(1, at) + q(1)
            grad(2, at) = grad(2, at) + q(2)
            grad(3, at) = grad(3, at) + q(3)
         end if
      end do
#endif
   end subroutine xc_grad_pointmotion

   pure subroutine xc_grad_pointmotion_body(g, p0, nspin, is_gga, is_mgga, npts, g_atom, batch_of, b_off, b_aooff, &
                                            c_off, npp, active, nbatch, ldt, ldh, nhs, ldr, ldx, ldy, npc, gchi, hchi, &
                                            xt, rd, rdx, yt, pc, ldp, q, at)
      !$acc routine seq
      integer, intent(in) :: g, p0, nspin, npts, nbatch, npc, ldp, nhs
      logical, intent(in) :: is_gga, is_mgga
      integer, intent(in) :: g_atom(npts), batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch), active(nbatch)
      integer(int64), intent(in) :: ldt, ldh, ldr, ldx, ldy
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nspin), rd(ldr, nspin), rdx(ldx, nspin)
      real(dp), intent(in) :: yt(ldy, 3, nspin)
      real(dp), intent(in) :: pc(ldp, npc)
      real(dp), intent(out) :: q(3)
      integer, intent(out) :: at
      integer :: gg, ib, nloc, ld, u, s, j
      integer(int64) :: off, i
      real(dp) :: pcv(XC_GRAD_NPC), gx(3), hx(NHESS), x(2), rm(2), rx(2), y(3, 2), e(3)

      q = 0.0_dp
      at = 0
      gg = p0 + g - 1
      ib = batch_of(gg)
      if (active(ib) == 0) return
      at = g_atom(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = int(c_off(ib), int64) + int(gg - b_off(ib), int64) + 1_int64
      pcv = 0.0_dp
      do j = 1, npc
         pcv(j) = pc(g, j)
      end do
      hx = 0.0_dp
      x = 0.0_dp
      rm = 0.0_dp
      rx = 0.0_dp
      y = 0.0_dp
      do u = 1, nloc
         i = off + int(u - 1, int64)*int(ld, int64)
         gx(1) = gchi(i, 1)
         gx(2) = gchi(i, 2)
         gx(3) = gchi(i, 3)
         if (is_gga) then
            do j = 1, NHESS
               hx(j) = hchi(i, j)
            end do
         end if
         do s = 1, nspin
            x(s) = xt(i, s)
            if (is_gga) rm(s) = rd(i, s)
            if (is_gga .and. nspin == 2) rx(s) = rdx(i, s)
            if (is_mgga) then
               y(1, s) = yt(i, 1, s)
               y(2, s) = yt(i, 2, s)
               y(3, s) = yt(i, 3, s)
            end if
         end do
         call xc_grad_term(nspin, is_gga, is_mgga, pcv, gx, hx, x, rm, rx, y, e)
         q(1) = q(1) + e(1)
         q(2) = q(2) + e(2)
         q(3) = q(3) + e(3)
      end do
      q(1) = 2.0_dp*q(1)
      q(2) = 2.0_dp*q(2)
      q(3) = 2.0_dp*q(3)
   end subroutine xc_grad_pointmotion_body

   subroutine xc_grad_drive_channels(b, lp, xg, density, coef, gresp, grad, timing)
      !!
      !! Forces of ncol columns in one sweep of the grid: the nuclear derivative of
      !! sum_g w_g [a dRHO + b . dGRAD] at fixed AO matrices, summed over each
      !! column's three channels. Each channel is one density slot. Collocation and
      !! gathers are shared by all columns; only the GEMMs and force sums are per
      !! column. Pulay forces go to each function's atom, and with `gresp` the point
      !! motion goes to each point's owner. The partition response is the caller's.
      !!
      !! `coef%tcap` caps the doubles in one chunk tile; `coef%active` is the batch screen.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_grid_t), intent(in) :: xg
      real(dp), intent(in), contiguous :: density(:, :, :)
      !! (nao, nao, 1 + 2 ncol), symmetric slices, on host and device.
      type(trc_xc_grad_coef_t), intent(in) :: coef
      !! The channels' (a, b) per point (`coef%cf`, on the device, read at the
      !! point's own row; w_g is xg%w), `ncol`, the batch screen `active`
      !! (1 where kept, host) and the tile cap `tcap`.
      logical, intent(in) :: gresp
      real(dp), intent(inout) :: grad(3, b%natm, coef%ncol)
      !! ADDED into, device-resident.
      type(step_table_t), intent(inout) :: timing

      type(xc_grad_work_t) :: work
      integer, allocatable :: ch_lo(:), ch_hi(:)
      integer(int64) :: need, nchi_max, tcap
      integer :: ib, npb, nloc, nch, ic, b0, b1, npairs, npairs_max, nb_max, nmu_c, nmu_max, nslot, nchan, ncol
      type(timer_type) :: tc

      ncol = coef%ncol
      tcap = coef%tcap
      nslot = 1 + 2*ncol
      nchan = 3*ncol
      call timing%step_on(lp, ST_SCREEN, tc)
      allocate (work%active(xg%nbatch), work%npp(xg%nbatch), work%nlp(xg%nbatch))
      allocate (work%c_off(xg%nbatch + 1), work%pr_off(xg%nbatch + 1))
      do ib = 1, xg%nbatch
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         work%active(ib) = 0
         if (npb > 0 .and. nloc > 0) work%active(ib) = coef%active(ib)
         work%npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         work%nlp(ib) = ((nloc*work%active(ib) + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      work%c_off = 0
      work%pr_off = 0
      allocate (ch_lo(xg%nbatch), ch_hi(xg%nbatch))
      nch = 0
      nchi_max = 1
      npairs_max = 1
      nb_max = 1
      nmu_max = 1
      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         npairs = 0
         nmu_c = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(work%npp(ib), int64)*int(work%nlp(ib), int64) > tcap .and. ib > b0) exit
            need = need + int(work%npp(ib), int64)*int(work%nlp(ib), int64)
            npairs = npairs + work%nlp(ib)*work%nlp(ib)
            nmu_c = nmu_c + (xg%b_aooff(ib + 1) - xg%b_aooff(ib))*work%active(ib)
            b1 = ib
         end do
         nmu_max = max(nmu_max, nmu_c)
         nch = nch + 1
         ch_lo(nch) = b0
         ch_hi(nch) = b1
         nchi_max = max(nchi_max, need)
         npairs_max = max(npairs_max, npairs)
         nb_max = max(nb_max, b1 - b0 + 1)
         b0 = b1 + 1
      end do
      call timing%step_off(lp, ST_SCREEN, tc)

      call timing%step_on(lp, ST_ALLOC, tc)
      work%nspin = nslot
      work%is_gga = .true.
      call xc_grad_many_work_alloc(work, b, nchi_max, npairs_max, nb_max, nmu_max, ncol)
      call timing%step_off(lp, ST_ALLOC, tc)

      do ic = 1, nch
         call xc_grad_work_layout(work, xg, ch_lo(ic), ch_hi(ic))
         if (work%nmu == 0) cycle

         call timing%step_on(lp, ST_COLLOC, tc)
         call xc_grad_zero(work%nchi, work%ldt, work%ldr, nchan, .true., .false., work%chi, work%gchi, work%rt)
         call xc_grad_colloc_tiles(work%nwork, work%nb, work%ord, work%wk_off, b%maxnp, b%nshell, b%sh_l, &
                                   b%sh_np, b%sh_e, b%sh_c, b%sh_r, xg%npts, xg%r, xg%b_off, xg%b_shoff, &
                                   size(xg%b_sh), xg%b_sh, xg%b_shao, work%c_off, work%npp, xg%nbatch, work%ldt, &
                                   .true., work%ldh, work%nhs, work%chi, work%gchi, work%hchi)
         call timing%step_off(lp, ST_COLLOC, tc)

         call timing%step_on(lp, ST_GATHER, tc)
         call xc_grad_gather_tiles(work%npairs, work%nb, work%ord, work%pb_off, nslot, b%nao, density, &
                                   xg%b_aooff, size(xg%b_ao), xg%b_ao, work%nlp, xg%nbatch, work%ldd, work%dloc)
         call timing%step_off(lp, ST_GATHER, tc)

         call timing%step_on(lp, ST_GEMM, tc)
         call xc_grad_gemm_x(lp, work)
         call timing%step_off(lp, ST_GEMM, tc)

         call timing%step_on(lp, ST_POINTS, tc)
         call xc_grad_many_rtiles(work%np, work%p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, work%c_off, &
                                  work%npp, work%active, xg%nbatch, work%ldt, work%ldr, nchan, work%gchi, coef%cf, work%rt)
         call timing%step_off(lp, ST_POINTS, tc)

         call timing%step_on(lp, ST_GEMM, tc)
         call xc_grad_many_gemm_rd(lp, work, ncol)
         call timing%step_off(lp, ST_GEMM, tc)

         call timing%step_on(lp, ST_SCATTER, tc)
         call xc_grad_many_forces(work, b, xg, coef%cf, ncol, gresp, grad)
         call timing%step_off(lp, ST_SCATTER, tc)
      end do

      call timing%step_on(lp, ST_ALLOC, tc)
      call xc_grad_work_release(work)
      deallocate (ch_lo, ch_hi)
      call timing%step_off(lp, ST_ALLOC, tc)
   end subroutine xc_grad_drive_channels

   subroutine xc_grad_many_forces(work, b, xg, cf, ncol, gresp, grad)
      !!
      !! The forces of one chunk for every column: the Pulay partials per
      !! (function, column, lane), their sum onto each function's atom, and with
      !! `gresp` the point motion onto each point's owner. The chunk's tiles
      !! come from `work` (X, RD, grad chi, the Hessian, their leading
      !! dimensions); the kernels below take them as explicit-shape arrays.
      !!
      type(xc_grad_work_t), intent(inout) :: work
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: ncol
      real(dp), intent(in) :: cf(4, xg%npts, 3*ncol)
      logical, intent(in) :: gresp
      real(dp), intent(inout) :: grad(3, b%natm, ncol)

      call xc_grad_many_lanes(work%nmu, work%nb, work%ord, work%mw_off, ncol, 1 + 2*ncol, 3*ncol, xg%npts, xg%w, &
                              xg%b_off, work%c_off, work%npp, xg%nbatch, work%ldt, work%ldh, work%nhs, work%ldr, &
                              work%gchi, work%hchi, work%xt, work%rd, cf, work%ldf, work%fp)
      call xc_grad_many_scatter(work%nmu, work%nb, work%ord, work%mw_off, ncol, xg%b_aooff, size(xg%b_ao), &
                                xg%b_ao, b%nao, work%ao_atom, xg%nbatch, work%ldf, work%fp, b%natm, grad)
      if (gresp) then
         call xc_grad_many_pointmotion(work%np, work%p0, ncol, 1 + 2*ncol, 3*ncol, xg%npts, xg%w, xg%atom, &
                                       xg%batch_of, xg%b_off, xg%b_aooff, work%c_off, work%npp, work%active, &
                                       xg%nbatch, work%ldt, work%ldh, work%nhs, work%ldr, work%gchi, work%hchi, &
                                       work%xt, work%rd, cf, b%natm, grad)
      end if
   end subroutine xc_grad_many_forces

   subroutine xc_grad_many_work_alloc(work, b, nchi_max, npairs_max, nb_max, nmu_max, ncol)
      !!
      !! xc_grad_work_alloc for xc_grad_drive_channels: X per density slot, R
      !! and RD per channel, and nothing the other modes keep (the point
      !! coefficients, the host's partials, tau's tiles) beyond the unit-sized
      !! stand-ins xc_grad_work_release frees.
      !!
      type(xc_grad_work_t), intent(inout) :: work
      type(trc_basis_t), intent(in) :: b
      integer(int64), intent(in) :: nchi_max
      integer, intent(in) :: npairs_max, nb_max, nmu_max, ncol
      integer :: ish, i, nslot, nchan

      nslot = 1 + 2*ncol
      nchan = 3*ncol

      allocate (work%ao_atom(b%nao))
      do ish = 1, b%nshell
         do i = 0, cart_ncart_of(b%sh_l(ish)) - 1
            work%ao_atom(b%sh_ao(ish) + i) = b%sh_at(ish)
         end do
      end do
      work%npc = 1
      work%nhs = NHESS
      allocate (work%chi(nchi_max), work%gchi(nchi_max, 3), work%hchi(nchi_max, NHESS))
      allocate (work%xt(nchi_max, nslot), work%rt(nchi_max, nchan), work%rd(nchi_max, nchan))
      allocate (work%rdx(1, 1), work%yt(1, 3, 1), work%pc(1, 1), work%qp(1, 3), work%eb(1, 3))
      work%ldf = nmu_max*XC_GRAD_LANES*ncol
      allocate (work%fp(work%ldf, 3))
      allocate (work%dloc(npairs_max, nslot))
      allocate (work%ord(nb_max), work%pb_off(nb_max + 1), work%wk_off(nb_max + 1), work%mw_off(nb_max + 1))
      work%ldt = nchi_max
      work%ldh = nchi_max
      work%ldr = nchi_max
      work%ldx = 1
      work%ldy = 1
      work%ldd = npairs_max
      work%ldp = 1
      !$acc enter data copyin(work%ao_atom, work%active, work%npp, work%nlp, work%c_off, work%pr_off) &
      !$acc      create(work%chi, work%gchi, work%hchi, work%xt, work%rt, work%rd, work%rdx, work%dloc, work%pc) &
      !$acc      create(work%yt, work%fp, work%qp, work%eb, work%ord, work%pb_off, work%wk_off, work%mw_off)
   end subroutine xc_grad_many_work_alloc

   subroutine xc_grad_many_gemm_rd(lp, work, ncol)
      !! RD_c = R_c D_s(c) for every channel of the current chunk.
      type(trc_linalg_t), intent(inout) :: lp
      type(xc_grad_work_t), intent(inout) :: work
      integer, intent(in) :: ncol
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: k0, k1, ib, cnt, mp, ml, c, co, po, slot, icol, kind

      k0 = 1
      do while (k0 <= work%nb)
         call shape_run(k0, work%nb, work%ord, work%npp, work%nlp, k1, mp, ml)
         ib = work%ord(k0)
         cnt = k1 - k0 + 1
         if (ml > 0) then
            gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
            co = work%c_off(ib) + 1
            po = work%pr_off(ib) + 1
            do icol = 1, ncol
               do kind = 1, 3
                  c = 3*(icol - 1) + kind
                  slot = xc_grad_many_slot(kind, icol, ncol)
                  call lp%gemm_batched(gemm_shape, work%rt(co, c), work%dloc(po, slot), work%rd(co, c))
               end do
            end do
         end if
         k0 = k1 + 1
      end do
   end subroutine xc_grad_many_gemm_rd

   pure function xc_grad_many_slot(kind, icol, ncol) result(slot)
      !! The density slot channel (kind, icol) reads: 1 for the reference, 1 + icol
      !! for the column's P, 1 + ncol + icol for its T.
      !$acc routine seq
      integer, intent(in) :: kind, icol, ncol
      integer :: slot
      if (kind == 1) then
         slot = 1
      else if (kind == 2) then
         slot = 1 + icol
      else
         slot = 1 + ncol + icol
      end if
   end function xc_grad_many_slot

   subroutine xc_grad_many_rtiles(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, ldt, ldr, &
                                  nchan, gchi, cf, rt)
      !! One thread per point: R_c(i) = b_c . grad chi_u(i) for each channel c
      !! and local function u (xc_grad_point_ext_body's rt, per channel).
      integer, intent(in) :: np, p0, npts, nbatch, nchan
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch)
      integer(int64), intent(in) :: ldt, ldr
      real(dp), intent(in) :: gchi(ldt, 3), cf(4, npts, nchan)
      real(dp), intent(inout) :: rt(ldr, nchan)
      integer :: g
      do concurrent(g=1:np)
         call xc_grad_many_rtile_body(TRC_DC_INDEX(g), p0, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                      ldt, ldr, nchan, gchi, cf, rt)
      end do
   end subroutine xc_grad_many_rtiles

   pure subroutine xc_grad_many_rtile_body(g, p0, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, ldt, &
                                           ldr, nchan, gchi, cf, rt)
      !$acc routine seq
      integer, intent(in) :: g, p0, npts, nbatch, nchan
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch)
      integer(int64), intent(in) :: ldt, ldr
      real(dp), intent(in) :: gchi(ldt, 3), cf(4, npts, nchan)
      real(dp), intent(inout) :: rt(ldr, nchan)
      integer :: gg, ib, nloc, ld, off, u, i, c

      gg = p0 + g - 1
      ib = batch_of(gg)
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      do c = 1, nchan
         do u = 1, nloc
            i = off + (u - 1)*ld
            rt(i, c) = cf(2, gg, c)*gchi(i, 1) + cf(3, gg, c)*gchi(i, 2) + cf(4, gg, c)*gchi(i, 3)
         end do
      end do
   end subroutine xc_grad_many_rtile_body

   pure subroutine xc_grad_many_pair(i, gg, wg, icol, ncol, nslot, nchan, npts, ldt, ldh, nhs, ldr, gchi, hchi, xt, &
                                     rd, cf, e)
      !!
      !! The force density of one (point gg, function) pair, tile element i,
      !! summed over column icol's three channels: e_k = w sum_c [ (a_c dchi_k
      !! + (b_c . H)_k) X_s(c) + dchi_k RD_c ], xc_grad_term's restricted GGA
      !! line with vsigma = 1/2 and grad rho = b.
      !!
      !$acc routine seq
      integer(int64), intent(in) :: i, ldt, ldh, ldr
      integer, intent(in) :: gg, icol, ncol, nslot, nchan, npts, nhs
      real(dp), intent(in) :: wg
      real(dp), intent(in) :: gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nslot), rd(ldr, nchan), cf(4, npts, nchan)
      real(dp), intent(out) :: e(3)
      real(dp) :: a, x, rm
      real(dp) :: gx(3), hx(NHESS), hb(3)
      integer :: kind, c, s, j, k

      gx(1) = gchi(i, 1)
      gx(2) = gchi(i, 2)
      gx(3) = gchi(i, 3)
      do j = 1, NHESS
         hx(j) = hchi(i, j)
      end do
      e = 0.0_dp
      do kind = 1, 3
         c = 3*(icol - 1) + kind
         s = xc_grad_many_slot(kind, icol, ncol)
         a = cf(1, gg, c)
         hb(1) = cf(2, gg, c)*hx(1) + cf(3, gg, c)*hx(2) + cf(4, gg, c)*hx(3)
         hb(2) = cf(2, gg, c)*hx(2) + cf(3, gg, c)*hx(4) + cf(4, gg, c)*hx(5)
         hb(3) = cf(2, gg, c)*hx(3) + cf(3, gg, c)*hx(5) + cf(4, gg, c)*hx(6)
         x = xt(i, s)
         rm = rd(i, c)
         do k = 1, 3
            e(k) = e(k) + wg*((a*gx(k) + hb(k))*x + gx(k)*rm)
         end do
      end do
   end subroutine xc_grad_many_pair

   subroutine xc_grad_many_lanes(nmu, nb, ord, mw_off, ncol, nslot, nchan, npts, w, b_off, c_off, npp, nbatch, ldt, &
                                 ldh, nhs, ldr, gchi, hchi, xt, rd, cf, ldf, fp)
      !!
      !! The Pulay sum's first kernel: one thread per (function, column,
      !! lane), into fp's row t; lane l walks the function's tile column at a
      !! stride of XC_GRAD_LANES points (xc_grad_forces' DEVICE paragraph).
      !!
      integer, intent(in) :: nmu, nb, ncol, nslot, nchan, npts, nbatch, nhs, ldf
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_off(nbatch + 1), c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: ldt, ldh, ldr
      real(dp), intent(in) :: w(npts), gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nslot), rd(ldr, nchan), cf(4, npts, nchan)
      real(dp), intent(inout) :: fp(ldf, 3)
      real(dp) :: f(3)
      integer(int64) :: t

      do concurrent(t=1:int(nmu, int64)*XC_GRAD_LANES*ncol) local(f)
         call xc_grad_many_lane(TRC_DC_INDEX(t), nmu, nb, ord, mw_off, ncol, nslot, nchan, npts, w, b_off, c_off, npp, &
                                nbatch, ldt, ldh, nhs, ldr, gchi, hchi, xt, rd, cf, f)
         fp(t, 1) = f(1)
         fp(t, 2) = f(2)
         fp(t, 3) = f(3)
      end do
   end subroutine xc_grad_many_lanes

   pure subroutine xc_grad_many_lane(t, nmu, nb, ord, mw_off, ncol, nslot, nchan, npts, w, b_off, c_off, npp, nbatch, &
                                     ldt, ldh, nhs, ldr, gchi, hchi, xt, rd, cf, f)
      !$acc routine seq
      integer(int64), intent(in) :: t, ldt, ldh, ldr
      integer, intent(in) :: nmu, nb, ncol, nslot, nchan, npts, nbatch, nhs
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_off(nbatch + 1), c_off(nbatch + 1), npp(nbatch)
      real(dp), intent(in) :: w(npts), gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nslot), rd(ldr, nchan), cf(4, npts, nchan)
      real(dp), intent(out) :: f(3)
      integer(int64) :: r, per, i, col
      integer :: icol, m, lane, k, ib, mu, npb, gl, gg
      real(dp) :: e(3)

      per = int(nmu, int64)*XC_GRAD_LANES
      icol = int((t - 1_int64)/per) + 1
      r = t - int(icol - 1, int64)*per
      m = int((r - 1_int64)/XC_GRAD_LANES) + 1
      lane = int(r - int(m - 1, int64)*XC_GRAD_LANES)
      call grad_item_batch(m, nb, mw_off, k, mu)
      ib = ord(k)
      npb = b_off(ib + 1) - b_off(ib)
      col = int(c_off(ib), int64) + int(mu, int64)*int(npp(ib), int64)
      f = 0.0_dp
      do gl = lane, npb, XC_GRAD_LANES
         i = col + gl
         gg = b_off(ib) + gl - 1
         call xc_grad_many_pair(i, gg, w(gg), icol, ncol, nslot, nchan, npts, ldt, ldh, nhs, ldr, gchi, hchi, xt, rd, &
                                cf, e)
         f(1) = f(1) + e(1)
         f(2) = f(2) + e(2)
         f(3) = f(3) + e(3)
      end do
   end subroutine xc_grad_many_lane

   subroutine xc_grad_many_scatter(nmu, nb, ord, mw_off, ncol, b_aooff, nbao, b_ao, nao, ao_atom, nbatch, ldf, fp, &
                                   natm, grad)
      !!
      !! The Pulay sum's second kernel: each (function, column)'s lanes summed,
      !! -2 x that onto the function's atom, atomic on the device -- functions
      !! of different batches share atoms.
      !!
      integer, intent(in) :: nmu, nb, ncol, nbao, nao, nbatch, ldf, natm
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_aooff(nbatch + 1), b_ao(nbao), ao_atom(nao)
      real(dp), intent(in) :: fp(ldf, 3)
      real(dp), intent(inout) :: grad(3, natm, ncol)
      real(dp) :: f(3)
      integer :: tm, m, icol, at
      do concurrent(tm=1:nmu*ncol) local(f, at, m, icol)
         icol = (tm - 1)/nmu + 1
         m = tm - (icol - 1)*nmu
         call xc_grad_many_sum(TRC_DC_INDEX(m), TRC_DC_INDEX(icol), nmu, nb, ord, mw_off, b_aooff, nbao, b_ao, nao, &
                               ao_atom, nbatch, ldf, fp, f, at)
         !$acc atomic update
         grad(1, at, icol) = grad(1, at, icol) + f(1)
         !$acc atomic update
         grad(2, at, icol) = grad(2, at, icol) + f(2)
         !$acc atomic update
         grad(3, at, icol) = grad(3, at, icol) + f(3)
      end do
   end subroutine xc_grad_many_scatter

   pure subroutine xc_grad_many_sum(m, icol, nmu, nb, ord, mw_off, b_aooff, nbao, b_ao, nao, ao_atom, nbatch, ldf, &
                                    fp, f, at)
      !! Function m of column icol: its lanes summed, times -2, and its atom.
      !$acc routine seq
      integer, intent(in) :: m, icol, nmu, nb, nbao, nao, nbatch, ldf
      integer, intent(in) :: ord(nb), mw_off(nb + 1), b_aooff(nbatch + 1), b_ao(nbao), ao_atom(nao)
      real(dp), intent(in) :: fp(ldf, 3)
      real(dp), intent(out) :: f(3)
      integer, intent(out) :: at
      integer :: k, mu, l, t0

      call grad_item_batch(m, nb, mw_off, k, mu)
      at = ao_atom(b_ao(b_aooff(ord(k)) + mu))
      t0 = ((icol - 1)*nmu + (m - 1))*XC_GRAD_LANES
      f = 0.0_dp
      do l = 1, XC_GRAD_LANES
         f(1) = f(1) + fp(t0 + l, 1)
         f(2) = f(2) + fp(t0 + l, 2)
         f(3) = f(3) + fp(t0 + l, 3)
      end do
      f(1) = -2.0_dp*f(1)
      f(2) = -2.0_dp*f(2)
      f(3) = -2.0_dp*f(3)
   end subroutine xc_grad_many_sum

   subroutine xc_grad_many_pointmotion(np, p0, ncol, nslot, nchan, npts, w, g_atom, batch_of, b_off, b_aooff, c_off, &
                                       npp, active, nbatch, ldt, ldh, nhs, ldr, gchi, hchi, xt, rd, cf, natm, grad)
      !!
      !! GRID RESPONSE, point-motion piece (this module's header, A) for every
      !! column: +2 x the force density summed over the point's functions onto
      !! the atom that owns the point. One thread per (point, column).
      !!
      integer, intent(in) :: np, p0, ncol, nslot, nchan, npts, nbatch, natm, nhs
      integer, intent(in) :: g_atom(npts), batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch), active(nbatch)
      integer(int64), intent(in) :: ldt, ldh, ldr
      real(dp), intent(in) :: w(npts), gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nslot), rd(ldr, nchan), cf(4, npts, nchan)
      real(dp), intent(inout) :: grad(3, natm, ncol)
      integer :: tg, g, icol, at
      real(dp) :: q(3)
      do concurrent(tg=1:np*ncol) local(q, at, g, icol)
         icol = (tg - 1)/np + 1
         g = tg - (icol - 1)*np
         call xc_grad_many_pm_body(TRC_DC_INDEX(g), TRC_DC_INDEX(icol), p0, ncol, nslot, nchan, npts, w, g_atom, &
                                   batch_of, b_off, b_aooff, c_off, npp, active, nbatch, ldt, ldh, nhs, ldr, gchi, &
                                   hchi, xt, rd, cf, q, at)
         if (at > 0) then
            !$acc atomic update
            grad(1, at, icol) = grad(1, at, icol) + q(1)
            !$acc atomic update
            grad(2, at, icol) = grad(2, at, icol) + q(2)
            !$acc atomic update
            grad(3, at, icol) = grad(3, at, icol) + q(3)
         end if
      end do
   end subroutine xc_grad_many_pointmotion

   pure subroutine xc_grad_many_pm_body(g, icol, p0, ncol, nslot, nchan, npts, w, g_atom, batch_of, b_off, b_aooff, &
                                        c_off, npp, active, nbatch, ldt, ldh, nhs, ldr, gchi, hchi, xt, rd, cf, q, at)
      !$acc routine seq
      integer, intent(in) :: g, icol, p0, ncol, nslot, nchan, npts, nbatch, nhs
      integer, intent(in) :: g_atom(npts), batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch), active(nbatch)
      integer(int64), intent(in) :: ldt, ldh, ldr
      real(dp), intent(in) :: w(npts), gchi(ldt, 3), hchi(ldh, nhs), xt(ldt, nslot), rd(ldr, nchan), cf(4, npts, nchan)
      real(dp), intent(out) :: q(3)
      integer, intent(out) :: at
      integer :: gg, ib, nloc, ld, u
      integer(int64) :: off, i
      real(dp) :: e(3)

      q = 0.0_dp
      at = 0
      gg = p0 + g - 1
      ib = batch_of(gg)
      if (active(ib) == 0) return
      at = g_atom(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = int(c_off(ib), int64) + int(gg - b_off(ib), int64) + 1_int64
      do u = 1, nloc
         i = off + int(u - 1, int64)*int(ld, int64)
         call xc_grad_many_pair(i, gg, w(gg), icol, ncol, nslot, nchan, npts, ldt, ldh, nhs, ldr, gchi, hchi, xt, rd, &
                                cf, e)
         q(1) = q(1) + e(1)
         q(2) = q(2) + e(2)
         q(3) = q(3) + e(3)
      end do
      q(1) = 2.0_dp*q(1)
      q(2) = 2.0_dp*q(2)
      q(3) = 2.0_dp*q(3)
   end subroutine xc_grad_many_pm_body


end module trc_xc_grad
