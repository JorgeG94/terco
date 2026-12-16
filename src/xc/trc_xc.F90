!
! The exchange-correlation integrator: a density in, an energy and a
! potential matrix out, everything on the grid done inside `do concurrent`.
!
! For a closed-shell density D and a functional f(rho, sigma):
!
!     E_xc  = sum_g w_g rho_g eps(rho_g, sigma_g)
!     V_uv  = sum_g w_g [ v_rho chi_u chi_v
!                       + 2 v_sigma grad rho . (grad chi_u chi_v + chi_u grad chi_v) ]
!
! with rho_g = sum_uv D_uv chi_u chi_v and sigma = |grad rho|^2. The factor
! of two on the sigma term and the symmetrisation are the usual place a GGA
! goes wrong by a few millihartree while converging perfectly; check_xc_energy
! compares V_uv element by element against libxc for that reason.
!
! For a spin-polarised pair (D_a, D_b) the functional takes rho_a, rho_b
! and the three invariants sigma_aa, sigma_ab, sigma_bb, and the potential
! for spin a carries
!
!     2 v_aa grad rho_a + v_ab grad rho_b
!
! in place of 2 v_sigma grad rho, with a and b exchanged for spin b. The
! same two kernels serve both; `nspin` is the only difference.
!
! A meta-GGA also depends on the kinetic-energy density of each spin,
!
!     tau = 1/2 sum_i |grad psi_i|^2 = 1/2 sum_uv D_uv grad chi_u . grad chi_v
!
! with D the total density for RKS and the spin's own for UKS -- libxc's
! and pyscf's convention, so tau of a closed shell is the total and not
! half of it. Its potential adds
!
!     V_uv += sum_g w_g v_tau/2 grad chi_u . grad chi_v
!
! from d tau / d D_uv. Both come out of the gradient tiles a GGA already
! collocates: see THE PIPELINE PER CHUNK.
!
! THE PIPELINE PER CHUNK
! ----------------------
! Batched dense linear algebra, the "Batch Dense D" algorithm of Stocks
! and Barca (JCTC 2025, 21, 10263), which is also GauXC's. Per batch b of
! points with local basis of nloc functions, four kernels and two GEMMs:
!
!   1. collocate:  chi_b (npts x nloc) and its three gradient tiles,
!                  one thread per point, evaluated ONCE and reused below
!   2. gather:     D_b (nloc x nloc) sliced out of D through b_ao
!      GEMM:       X_b = chi_b D_b
!   3. points:     rho = sum_u X_gu chi_gu, grad rho = 2 sum_u X_gu grad chi_gu,
!                  the functional, and the scaled tile
!                  Z_gu = w (v_rho/2 chi_gu + 2 v_sigma grad rho . grad chi_gu)
!      GEMM:       V_b = chi_b^T Z_b
!   4. scatter:    V_uv += V_b(u,v) + V_b(v,u), one thread per (b, u, v),
!                  atomic because batches share global functions
!
! A meta-GGA adds three GEMMs per spin on each side, nothing else: before
! the point kernel Y_x = (d chi/dx)_b D_b, one per Cartesian direction, so
! that tau = 1/2 sum_x sum_u Y_x,gu (d chi/dx)_gu; and after it, in Y_x's own
! storage (each point thread reads its row of Y before overwriting it with
! W_x,gu = w v_tau/4 (d chi/dx)_gu),
!
!     V_b += sum_x (d chi/dx)_b^T W_x
!
! accumulated onto the chi^T Z product. W_x is symmetric under the
! scatter's V_b + V_b^T, hence the quarter. LDA and GGA functionals take
! none of this and run exactly the kernels they always did.
!
! The earlier form contracted D per point and summed the potential per
! pair in loop nests, their "Direct" algorithm, and on cholesterol that was
! 0.6 s per iteration where the GEMM form is expected under 0.1. The
! GEMMs are cuBLAS from OpenACC through trc_linalg, pic-blas on the host;
! nothing else on the path is a library.
!
! One cuBLAS call per batch cost 37 us each, three quarters of the time.
! So the tiles are padded -- points up to a multiple of XC_NP_PAD,
! functions up to a multiple of XC_NL_PAD, padding zero -- and the batches
! of a chunk are STORED in order of their padded shape, so that every run
! of equal shape is one strided-batched GEMM. The padding costs flops at
! the rate the shapes vary; the grouping removes the launches. Storage
! order is not batch order: c_off(ib) says where batch ib's tile is, and
! the pair kernels walk storage order through `ord`.
!
! The loop bodies live in `routine seq` procedures and the loops only call
! them. That is terco's pattern throughout, and it is not cosmetic: given
! the body inline, nvfortran parallelises the inner loops over the local
! basis across the threads of a block and hands each POINT a whole block,
! which is the wrong mapping by two orders of magnitude.
!
! CHUNKS
! ------
! The stored tiles are n_points x n_local per batch, which for a large
! system exceeds any device. Batches are therefore processed in chunks
! whose per-chunk arrays fit the device (xc_auto_chunk_doubles), or whose
! value tile fits an explicit `budget` in doubles (the whole set of tiles is
! about ten times that), and the pipeline runs once per chunk. A chunk is the
! unit of GEMM shape grouping, so fewer chunks mean fewer, larger batched
! GEMM launches. Blocking is designed in rather than retrofitted: retrofitting
! it is the coupled-cluster lesson metalquicha already paid for.
!
! DENSITY SCREENING
! -----------------
! Before the chunk loop, every batch is bounded: with m_u the largest
! value of local function u on the batch (recorded at batching time),
!
!     rho on the batch  <=  sum_uv |D_uv| m_u m_v
!
! and a batch whose bound is below `rho_tol` is skipped by both kernels
! and takes no storage. This is what turns the cost from every batch
! against every nearby function into every batch against the density
! that reaches it, and on a large molecule it is the difference in
! scaling rather than in constant. It costs one small matrix-vector per
! batch on the host per call.
!
! RANKS
! -----
! With a communicator the batches are split across ranks: sorted by their
! cost -- points times local functions times (4 + local functions), the
! point kernel plus the pair kernel -- and dealt round-robin, so each rank
! carries the same work to within one batch. A batch another rank owns is
! simply inactive here, the same flag the density screening uses, so the
! kernels never see it and it takes no storage. Afterwards V, E_xc and the
! electron count are summed across ranks, and V is broadcast from rank 0
! so every rank holds the identical matrix: an allreduce does not promise
! the same bits everywhere and the pair kernel's atomics do not either.
!
! WHAT RUNS ON THE HOST
! ---------------------
! The sums for E_xc and the electron count. `do concurrent` has no portable
! reduction -- gfortran took `reduce` after locality specifiers, and terco
! builds on the host with what a CI runner has -- so the per-point terms
! come back as arrays and are summed here. They are one double per point;
! the traffic is nothing next to the values.
#include "inc/trc_dc_index.inc"

module trc_xc
   use pic_types, only: dp, int64
   use trc_basis_types, only: trc_basis_t
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_eval_point, xc_eval_point_polar, &
      xc_eval_point_fxc, xc_eval_point_mgga, xc_eval_point_mgga_polar, XC_MAX_KERNELS, XC_FAMILY_MGGA
   use trc_collocation, only: collocation_shell, NCART_MAX
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_free_bytes
   use pic_mpi_lib, only: comm_t, allreduce, bcast, MPI_SUM
   implicit none
   private

   public :: trc_xc_rks, trc_xc_uks, trc_xc_fxc_rks, trc_xc_rho, XC_RHO_TOL
   public :: trc_xc_options_t, trc_xc_options, trc_xc_result_t
   public :: trc_xc_resident_release, trc_xc_resident_chunks, trc_xc_resident_filled
   public :: trc_xc_resident_builds, trc_xc_resident_hits
   public :: XC_NP_PAD, XC_NL_PAD, XC_CHUNK_RESERVE, xc_sort_by_shape
   public :: trc_xc_kernel_points_rks, trc_xc_kernel_points_t
   public :: trc_xc_fxc_cache_t, trc_xc_fxc_rks_apply, trc_xc_fxc_rks_apply_many, trc_xc_fxc_vec_chunk, trc_xc_fxc_vec_bytes
   public :: trc_xc_fxc_rks_apply_many_lent
   public :: trc_xc_kxc_rks_apply, trc_xc_kxc_refuse_reason, trc_xc_response_refuse_reason, XC_KXC_STEP
   public :: trc_xc_grad_coef_rks, trc_xc_grad_coef_t

   real(dp), parameter :: XC_RHO_TOL = 1.0e-12_dp
   !! A batch whose bound on rho is below this is skipped. The functionals'
   !! own density thresholds are 1e-12 to 1e-32; check_xc_energy measures
   !! what this value costs against an unscreened evaluation.
   integer, parameter :: XC_NP_PAD = 128   !! tile rows are padded to a multiple of this
   integer, parameter :: XC_NL_PAD = 32    !! and tile columns to a multiple of this
   integer(int64), parameter :: XC_BUDGET = 8388608_int64
   !! Default cap on the stored basis values per chunk, in doubles: 8M,
   !! 256 MB with the gradients.
   integer(int64), parameter :: XC_CHUNK_BYTES = 8192_int64*1024*1024
   !! Default cap on the device bytes of one xc_drive chunk (every per-chunk
   !! array, xc_chunk_doubles), before the free-memory cap. 8 GiB puts
   !! caffeine def2-TZVP in one chunk where the old 64 MB chi tile made 12
   !! (736 GEMM launches per iteration at ~1.6 TFLOP/s against 102 and
   !! ~3.9 TFLOP/s on a V100); a larger molecule gets what fits.
   integer(int64), parameter :: XC_CHUNK_RESERVE = 1024_int64*1024*1024
   !! Device memory kept back from the free-memory cap for the GEMM
   !! libraries' workspace and for what the SCF holds that the query does
   !! not see coming (density, Fock, DF factors are already counted as used).
   integer(int64), parameter :: XC_CHUNK_HOST_BYTES = 1024_int64*1024*1024
   !! The cap where free device memory is unknown (the host build): 1 GiB.
   integer(int64), parameter :: XC_RESIDENT_CAP = 16384_int64*1024*1024
   !! The most device bytes the resident basis values may take: 16 GiB, half of the 32 GB V100 (caffeine def2-TZVP
   !! needs 3.5 GB). Past it a molecule runs the plain path. It also bounds what NVHPC's pool (26.11, GH200,
   !! see SETUP_TENSOR_CAP in trc_scf_df.F90) keeps after the SCF frees the tiles, and leaves the memory for the
   !! persistent arrays a later SCF step maps (GDM, DF-K's workspace). On the host build the same cap is host RAM.
   real(dp), parameter :: XC_KXC_STEP = 1.0e-5_dp
   !! trc_xc_kxc_rks_apply's central-difference step: the largest relative
   !! change of rho or of |grad rho| along B. The deviation from pyscf's
   !! analytic kxc (water/6-31G*, test/check_xc_kxc.F90) is, by source:
   !!   FD truncation   about 0.6 step**2 (6e-11 at 1e-5, 6e-9 at 1e-4);
   !!   round-off       about 1.5e-16/step (1.5e-11 at 1e-5, visible by 1e-7);
   !!   input mismatch  a floor of about 1.4e-9: the AO overlap/mapping
   !!                   into pyscf's basis ~3e-10, and the SCF density's own
   !!                   noise (a 1e-9 relative change of D moves the trace
   !!                   1.2e-9 to 2e-9).
   !! 1e-5 sits where truncation and round-off are both well under that
   !! floor. A per-point cut at XC_RHO_TOL (dropped: trc_xc_fxc_rks has
   !! none) moved the B3LYP trace by 1.5e-9, most of its earlier floor.
   real(dp), parameter :: XC_KXC_TMAX = 1.0e30_dp
   !! Cap on the step t itself, so a denormal relative size of B (t of
   !! 1e300 or Inf) cannot make rho + t rho_B overflow into 0*Inf.
   real(dp), parameter :: XC_KXC_RHO_MIN = 1.0e-32_dp
   !! Densities at or under this give zero, where the kernels' own
   !! thresholds already do (and the relative step needs rho > 0).
   integer, parameter :: XC_CACHE_NFP = 6
   !! trc_xc_chi_cache_t's fingerprint length.
   integer, parameter :: XC_FXC_NCOEF = 7
   !! trc_xc_fxc_cache_t's coefp columns: grad rho(1:3), vsigma, v2rho2,
   !! v2rhosigma, v2sigma2.

   type :: trc_xc_options_t
      !! How trc_xc_rks/trc_xc_uks run; build it with `trc_xc_options`,
      !! whose absent arguments leave these defaults.
      integer(int64) :: budget = 0
      !! Zero (the default): size each chunk from the device memory, as many
      !! batches as fit XC_CHUNK_BYTES and the free memory less
      !! XC_CHUNK_RESERVE (xc_auto_chunk_doubles). Positive (trc_xc_options
      !! makes it at least 1): caps the chi tile of a chunk, in doubles, as
      !! before; the gradients take three times as much again, and a
      !! meta-GGA three more tiles per spin.
      real(dp) :: rho_tol = XC_RHO_TOL
      !! Density screening threshold on the per-batch bound of rho; zero
      !! screens nothing.
      type(comm_t) :: comm
      !! Split the batches over its ranks (RANKS in this module's header):
      !! a copy of the caller's handle, read only when `has_comm`.
      logical :: has_comm = .false.
      logical :: resident = .false.
      !! Keep the collocated basis values on the device across calls (trc_xc_chi_cache_t), for an SCF's
      !! repeated builds on one grid; the caller ends it with trc_xc_resident_release.
      integer(int64) :: resident_limit = -1
      !! Largest bytes of those values; negative: what the free device memory allows (a test sets it).
   end type trc_xc_options_t

   type :: trc_xc_kernel_points_t
      !! Per grid point, what d/dR Tr(P V_xc[D]) needs (trc_xc_grad_potential):
      !! the coefficients of the two densities' derivatives in the integrand
      !! G = sum_g w_g [v_rho rho_P + 2 v_sigma grad rho . grad rho_P], v at the
      !! reference density D. Filled by trc_xc_kernel_points_rks on the
      !! device, in xg's own point order, zero on a batch its `active` drops;
      !! each array mapped on its own, unmapped by `release`.
      integer :: npts = 0
      real(dp), allocatable :: coef_d(:)
      !! (npts): f_rr rho_P + 2 f_rs grad rho . grad rho_P, what multiplies d rho.
      real(dp), allocatable :: vec_d(:, :)
      !! (3, npts): 2 f_rs rho_P grad rho + 4 f_ss (grad rho . grad rho_P) grad rho
      !! + 2 v_sigma grad rho_P, what multiplies d grad rho.
      real(dp), allocatable :: vrho(:), vsigma(:)
      !! (npts): the potential at D, what multiplies d rho_P and (with grho) d grad rho_P.
      real(dp), allocatable :: grho(:, :)
      !! (3, npts): grad rho of D.
      real(dp), allocatable :: energy(:)
      !! (npts): the integrand itself, unweighted (the partition response's).
   contains
      procedure :: release => xc_kernel_points_release
   end type trc_xc_kernel_points_t

   type :: trc_xc_grad_coef_t
      !! Per grid point and channel, what trc_xc_grad_response_many's force
      !! sweep needs (trc_xc_grad_coef_rks fills it, on the device, in xg's own
      !! point order, zero on a batch its `active` drops). Column I of ncol has
      !! channels 3 (I - 1) + 1 .. 3 I: the reference density D, the column's
      !! P and its T. A channel's force is sum_g w_g [a drho_s + b . d grad rho_s]
      !! (unweighted a, b), s the density it reads.
      integer :: npts = 0
      integer :: ncol = 0
      !! Set by trc_xc_grad_coef_rks, from the density slots it is given.
      integer, allocatable :: active(:)
      !! (nbatch), set by the caller: 1 for a batch that is kept.
      integer(int64) :: tcap = XC_BUDGET
      !! Set by the caller: the most doubles one tile of a chunk may hold.
      logical :: no_kxc = .false.
      !! Set by the caller, a diagnostic: leave out the k_xc part of the D
      !! channel (what a gradient built on f_xc alone gives). The negative
      !! control of the tests.
      real(dp), allocatable :: cf(:, :, :)
      !! (4, npts, 3 ncol): a, then b(1:3).
      real(dp), allocatable :: energy(:, :)
      !! (npts, ncol): the column's integrand, unweighted -- Tr(P V) and
      !! 1/2 E''[T, T] per point -- which the partition's response needs.
   contains
      procedure :: release => xc_grad_coef_release
   end type trc_xc_grad_coef_t

   type :: trc_xc_fxc_cache_t
      !! Across one CPKS/Z-vector CG solve, f_xc[D_U] (trc_xc_fxc_rks's own
      !! header) is linear in a FIXED reference density `dmat`, so two
      !! things never change from one CG iteration to the next: the
      !! collocated chi/grad-chi tiles (geometry -- basis and grid only)
      !! and the ground state's rho/grad-rho and the kernel's second
      !! derivatives at `dmat` (what trc_xc_fxc_rks's own xc_resp_point_body
      !! computes from its "ground" half). `fxc_cache_setup` computes both
      !! ONCE; `trc_xc_fxc_rks_apply` reuses them every call and only redoes
      !! the trial density's gather, GEMM and point contraction.
      !!
      !! RESIDENCY: keeping chi/grad-chi for every batch would often not
      !! fit at once (the same reason trc_xc_fxc_rks itself chunks them,
      !! XC_BUDGET's own comment); this cache keeps batches 1..nres
      !! (the first nres in natural order; their tiles are stored in the
      !! global shape order, see `rpt`) resident -- as many as free device memory allows
      !! (fxc_cache_budget_bytes, trc_scf_df_response's cache_budget
      !! pattern) -- and recollocates the rest from scratch on every call,
      !! same cost as before for those, but still with no second rho/sigma
      !! pass: `coefp` already has the reference density's share for every
      !! batch, resident or not.
      logical :: ready = .false.
      logical :: mapped = .false.
      !! npp/nlp/c_off/coefp/rpt (and chi/gchi when nres_chi > 0) are on the
      !! device: false only for an empty grid, which fxc_cache_setup
      !! returns on before mapping anything.
      integer :: nbatch = 0, nres = 0
      integer, allocatable :: npp(:), nlp(:)
      !! (nbatch): padded point/function counts per batch, as in
      !! trc_xc_fxc_rks's own npp/nlp.
      integer, allocatable :: c_off(:)
      !! (nbatch+1): batch ib's offset into `chi`/`gchi` when ib <= nres
      !! (resident, global across the whole solve); -1 otherwise.
      integer(int64) :: nres_chi = 0
      real(dp), allocatable :: chi(:), gchi(:, :)
      !! (nres_chi), (nres_chi, 3): the resident batches' collocation.
      real(dp), allocatable :: coefp(:, :)
      !! (npts, 7): grad rho(1:3), vsigma, v2rho2, v2rhosigma, v2sigma2 at
      !! `dmat`, every point, resident or not.
      integer, allocatable :: rpt(:), rpt_off(:)
      !! The resident batches' points as ONE list, in the global shape order
      !! (`fxc_resident_order`), so that a run of resident batches is a
      !! contiguous slice of it: rpt(rpt_off(k) + 1 : rpt_off(k + 1)) are the
      !! global point indices of the k-th batch of that order. `rpt` (rpt_off(nres + 1)
      !! ints, 4 bytes a point against coefp's 56) is on the device for the
      !! cache's life, `rpt_off` (nres + 1) stays on the host: it only places
      !! a chunk's slice. Lets the point kernel launch once per chunk instead
      !! of once per batch. 40 waters, PBE, def2-SVP Cartesian, 5 roots TDA,
      !! V100, NVHPC 26.9: per batch the point kernel was 154,070 launches of
      !! 96 us (14.8 s of a 53.9 s excited-state phase, with 161,650
      !! host-to-device copies); per chunk it is 1,155 launches and 1.6 s (the
      !! phase 35.3 s, 4,400 copies), the same excitation energies.
   contains
      procedure :: setup => fxc_cache_setup
      procedure :: release => fxc_cache_release
   end type trc_xc_fxc_cache_t

   type :: trc_xc_chi_cache_t
      !! The collocated basis values (chi and its three gradient tiles) of one SCF, kept on the device so that
      !! every iteration after the first skips xc_zero and xc_collocate. They depend on the grid, the basis and
      !! which batches density screening keeps, never on the density; this holds all three except the screen's
      !! outcome, which it records (`active`) and compares each call. One lives in this module
      !! (`resident_cache`), used only by calls whose options say `resident`; the SCF loop releases it
      !! (trc_xc_resident_release) when its last XC build is done. `xc_drive` releases and rebuilds it on any
      !! mismatch, so a stale tile is never read: the key is the spin count, functional family, grid and basis
      !! sizes and sums, and the `active` mask. A cache that does not fit `limit` (or the free device memory
      !! less 3 XC_CHUNK_RESERVE), or over XC_RESIDENT_CAP, is never made and xc_drive runs as it always did.
      !! The host build holds up to XC_RESIDENT_CAP of host RAM from the first XC build to the end of the SCF.
      logical :: mapped = .false.
      !! chi/gchi are allocated, and on the device where there is one.
      logical :: filled = .false.
      !! chi/gchi hold the collocation of the stored plan (set after the build pass).
      integer :: nspin = 0, nbatch = 0, npts = 0, nao = 0, nchunk = 0
      logical :: mgga = .false.
      real(dp) :: fp(XC_CACHE_NFP) = 0.0_dp
      !! Sums over the grid points, weights, shell centres, exponents, coefficients and the batches' functions.
      integer(int64) :: limit = -1
      !! Largest bytes this cache may take; negative (the default): what the free device memory allows.
      integer(int64) :: total = 0
      integer(int64) :: maxw = 0
      !! The plan's largest chunk, in per-chunk doubles (xc_chunk_doubles): what a cached call needs the free memory to hold.
      integer, allocatable :: active(:), cend(:)
      !! (nbatch): the screen's outcome the tiles were built for; (nchunk): the last batch of each chunk.
      integer(int64), allocatable :: cbase(:)
      !! (nchunk): where the chunk's tile starts in `chi` (gchi's is three times that, in its own flat array).
      real(dp), allocatable :: chi(:), gchi(:)
   contains
      procedure :: release => chi_cache_release
      procedure :: alloc_tiles => chi_cache_alloc_tiles
   end type trc_xc_chi_cache_t

   type :: xc_fxc_apply_t
      !! How `fxc_apply_core` runs, bundled so the routine stays within the
      !! argument limit.
      integer(int64) :: budget = 0
      !! Chunk / vector-scratch cap in doubles; <= 0 is the default cap.
      logical :: symmetrize = .true.
      !! Symmetrise each density ((D + D^T)/2) before the gather; false only
      !! for a caller that guarantees a symmetric density.
      logical :: lent = .false.
      !! `v_resp` is already present on the device and stays there: it is
      !! zeroed by a kernel, never uploaded, and not copied back (a host
      !! caller's `v_resp` is zeroed on the host, uploaded and pulled back).
   end type xc_fxc_apply_t

   type, extends(trc_xc_options_t) :: xc_run_t
      !! What `xc_drive` runs with: the caller's options and the spin count.
      integer :: nspin = 1
   end type xc_run_t

   type :: trc_xc_result_t
      !! What trc_xc_rks/trc_xc_uks return besides the potential.
      real(dp) :: exc = 0.0_dp      !! E_xc
      real(dp) :: nelec = 0.0_dp    !! the electron count integrated on the grid
      real(dp) :: t_points = 0.0_dp
      !! Wall time in the point kernel, for the benchmark. A `do
      !! concurrent` under -stdpar returns when the device is done, so the
      !! clock around it is the kernel's.
      real(dp) :: t_pairs = 0.0_dp
      !! Wall time in the pair kernel, measured the same way.
      integer :: n_skipped = 0      !! batches the density screening removed
      integer :: n_chunks = 0       !! chunks the batches were processed in
      integer(int64) :: chunk_doubles = 0
      !! The largest chunk's per-chunk device arrays, in doubles
      !! (xc_chunk_doubles, what the cap is compared with)
   end type trc_xc_result_t

   type(trc_xc_chi_cache_t), save :: resident_cache
   integer, save :: resident_builds = 0, resident_hits = 0, resident_refused = 0
   integer(int64), save :: resident_bytes = 0, resident_need = 0
   logical, save :: resident_warned = .false.
   !! This SCF's tally of the resident cache (builds, reuses, refusals, the largest set made or refused), logged and
   !! cleared by trc_xc_resident_release.
   !! The one resident collocation (see the type), for calls whose options say `resident`.

contains

   function trc_xc_options(budget, rho_tol, comm, resident, resident_limit) result(options)
      !!
      !! A trc_xc_options_t from the caller's own optional settings, passed
      !! straight through: an absent one keeps its default. `comm` is copied
      !! (a communicator handle and its cached rank and size).
      !!
      integer(int64), intent(in), optional :: budget
      real(dp), intent(in), optional :: rho_tol
      type(comm_t), intent(in), optional :: comm
      logical, intent(in), optional :: resident
      integer(int64), intent(in), optional :: resident_limit
      type(trc_xc_options_t) :: options

      if (present(budget)) options%budget = max(budget, 1_int64)
      if (present(rho_tol)) options%rho_tol = rho_tol
      if (present(resident)) options%resident = resident
      if (present(resident_limit)) options%resident_limit = resident_limit
      if (present(comm)) then
         options%comm = comm
         options%has_comm = .true.
      end if
   end function trc_xc_options

   recursive subroutine trc_xc_rks(b, xg, func, dmat, vxc, result, options, la)
      !!
      !! E_xc, V_xc and the integrated electron count for a closed-shell density.
      !! `la` is the caller's GEMM handles; absent, the call makes a set and
      !! releases it (the recursive call below, with its own).
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao)
      real(dp), intent(out) :: vxc(b%nao, b%nao)
      type(trc_xc_result_t), intent(out) :: result
      type(trc_xc_options_t), intent(in), optional :: options   !! absent, every default
      type(trc_linalg_t), intent(inout), optional :: la
      type(xc_run_t) :: run

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_rks(b, xg, func, dmat, vxc, result, options, la_local)
            call la_local%release()
         end block
         return
      end if
      if (present(options)) run%trc_xc_options_t = options
      run%nspin = 1
      call xc_drive(b, xg, func, run, dmat, vxc, result, la)
   end subroutine trc_xc_rks

   recursive subroutine trc_xc_uks(b, xg, func, dmat, vxc, result, options, la)
      !!
      !! The same for a spin-polarised density: D(:,:,1) is alpha, D(:,:,2)
      !! beta, and the potentials come back in the same slots.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao, 2)
      real(dp), intent(out) :: vxc(b%nao, b%nao, 2)
      type(trc_xc_result_t), intent(out) :: result
      type(trc_xc_options_t), intent(in), optional :: options
      type(trc_linalg_t), intent(inout), optional :: la   !! as trc_xc_rks's
      type(xc_run_t) :: run

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_uks(b, xg, func, dmat, vxc, result, options, la_local)
            call la_local%release()
         end block
         return
      end if
      if (present(options)) run%trc_xc_options_t = options
      run%nspin = 2
      call xc_drive(b, xg, func, run, dmat, vxc, result, la)
   end subroutine trc_xc_uks

   recursive subroutine trc_xc_rho(b, xg, dmat, rho, budget, la)
      !!
      !! rho at every point of `xg`, in xg's own (permuted) order, for a density
      !! analysis that wants the values rather than a functional of them (the
      !! Hirshfeld partition). xc_drive's first half -- collocate, gather, X_b =
      !! chi_b D_b by batched GEMM -- then a point kernel that keeps rho = sum_u
      !! X_u chi_u. No density screening and no rank split: every point is
      !! asked for. `dmat` need not be symmetric-positive (a spin density is
      !! fine). `b` and `xg` must already be on the device, as for trc_xc_rks.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      real(dp), intent(in) :: dmat(b%nao, b%nao)
      real(dp), intent(out) :: rho(xg%npts)
      integer(int64), intent(in), optional :: budget
      !! chi-tile cap in doubles (default XC_BUDGET); unlike trc_xc_options_t's,
      !! 0 does not mean auto sizing
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer(int64) :: cap, need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, k, nb, k0, k1, cnt, mp, ml, nwork
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:)
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), zt(:, :), dloc(:, :)

      rho = 0.0_dp
      if (xg%npts == 0) return
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_rho(b, xg, dmat, rho, budget, la_local)
            call la_local%release()
         end block
         return
      end if
      cap = XC_BUDGET
      if (present(budget)) cap = max(budget, 1_int64)

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch))
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc enter data copyin(dmat, npp, nlp) create(rho)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = b0 + k - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, 1), zt(nchi, 1), dloc(max(npairs, 1), 1))
         !$acc enter data create(chi, gchi, xt, zt, dloc) copyin(c_off, pr_off, ord, pb_off, wk_off)
         ! Padding must be zero, as in xc_drive: it feeds the GEMM.
         call xc_zero(nchi, 1, chi, zt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, 1, b%nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, 1), xt(c_off(ib) + 1, 1))
            end if
            k0 = k1 + 1
         end do
         call xc_rho_points(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, xg%nbatch, &
                            nchi, chi, xt, rho)

         !$acc exit data delete(chi, gchi, xt, zt, dloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, zt, dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc update self(rho)
      !$acc exit data delete(dmat, npp, nlp, rho)
   end subroutine trc_xc_rho

   subroutine xc_rho_points(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, nchi, chi, xt, rho)
      integer, intent(in) :: np, p0, npts, nbatch
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), xt(nchi, 1)
      real(dp), intent(inout) :: rho(npts)
      integer :: g

      do concurrent(g=1:np)
         rho(p0 + g - 1) = xc_rho_point_body(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                             nchi, chi, xt)
      end do
   end subroutine xc_rho_points

   pure function xc_rho_point_body(gg, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, nchi, chi, xt) &
      result(rho)
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), xt(nchi, 1)
      real(dp) :: rho
      integer :: ib, nloc, ld, off, u, i

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         rho = rho + xt(i, 1)*chi(i)
      end do
   end function xc_rho_point_body

   pure function xc_chunk_doubles(npp, nlp, npb, nspin, mgga) result(w)
      !! Doubles one batch adds to xc_drive's per-chunk device arrays: chi,
      !! gchi (3), xt and zt per spin, and for a meta-GGA yt (3 per spin),
      !! each npp x nlp; the pair tiles dloc and vloc per spin, nlp x nlp;
      !! and eg, ng per point. Padding is in npp and nlp already.
      integer, intent(in) :: npp, nlp, npb, nspin
      logical, intent(in) :: mgga
      integer(int64) :: w
      integer(int64) :: per_tile
      per_tile = 4_int64 + 2_int64*nspin
      if (mgga) per_tile = per_tile + 3_int64*nspin
      w = per_tile*int(npp, int64)*int(nlp, int64) + 2_int64*nspin*int(nlp, int64)*int(nlp, int64) + 2_int64*npb
   end function xc_chunk_doubles

   function xc_chunk_end(b0, bmax, slots, wb, lim_s, lim_w) result(b1)
      !! The last batch of the chunk that starts at `b0` (at least one batch, at most through `bmax`): the chunk
      !! stops before a batch that would take its tile slots over `lim_s` or its per-chunk doubles over `lim_w`.
      integer, intent(in) :: b0, bmax
      integer(int64), intent(in) :: slots(:), wb(:)
      integer(int64), intent(in) :: lim_s, lim_w
      integer :: b1
      integer :: ib
      integer(int64) :: need, wneed
      need = 0
      wneed = 0
      b1 = b0 - 1
      do ib = b0, bmax
         if (ib > b0 .and. (need + slots(ib) > lim_s .or. wneed + wb(ib) > lim_w)) exit
         need = need + slots(ib)
         wneed = wneed + wb(ib)
         b1 = ib
      end do
   end function xc_chunk_end

   function xc_cache_fingerprint(b, xg) result(fp)
      !! Host sums that change with the grid or the basis (geometry, level, basis set), for trc_xc_chi_cache_t.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      real(dp) :: fp(XC_CACHE_NFP)
      fp(1) = sum(xg%r)
      fp(2) = sum(xg%w)
      fp(3) = sum(b%sh_r)
      fp(4) = sum(b%sh_e)
      fp(5) = sum(b%sh_c)
      fp(6) = real(sum(int(xg%b_ao, int64)), dp)
   end function xc_cache_fingerprint

   function xc_cache_matches(b, xg, nspin, mgga, active) result(ok)
      !! The resident cache holds the collocation of exactly this grid, basis, spin layout and screened batch set.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: nspin
      logical, intent(in) :: mgga
      integer, intent(in) :: active(:)
      logical :: ok
      ok = .false.
      if (.not. (resident_cache%mapped .and. resident_cache%filled)) return
      if (resident_cache%nspin /= nspin .or. resident_cache%mgga .neqv. mgga) return
      if (resident_cache%nbatch /= xg%nbatch .or. resident_cache%npts /= xg%npts .or. resident_cache%nao /= b%nao) return
      if (size(active) /= size(resident_cache%active)) return
      if (any(active /= resident_cache%active)) return
      ok = all(resident_cache%fp == xc_cache_fingerprint(b, xg))
   end function xc_cache_matches

   subroutine trc_xc_resident_release()
      !! End of an SCF's XC builds: unmap and free the resident basis values, and say once what the cache did
      !! (nothing is logged when no resident call ran). Safe when there are none.
      character(len=:), allocatable :: msg
      if (resident_builds + resident_hits + resident_refused > 0) then
         if (resident_builds > 0) then
            msg = "XC: basis values resident on the device, "//to_string(resident_bytes/1048576_int64)//" MiB; "// &
                  "reused in "//to_string(resident_hits)//" XC builds, collocated "//to_string(resident_builds)//" time(s)"
         else
            msg = "XC: basis values not kept on the device ("//to_string(resident_need/1048576_int64)// &
                  " MiB needed, over the cap or the free memory)"
         end if
         call global_logger%info(msg)
      end if
      call resident_cache%release()
      resident_builds = 0
      resident_hits = 0
      resident_refused = 0
      resident_bytes = 0
      resident_need = 0
      resident_warned = .false.
   end subroutine trc_xc_resident_release

   integer function trc_xc_resident_builds() result(n)
      !! Resident collocations made since the last trc_xc_resident_release.
      n = resident_builds
   end function trc_xc_resident_builds

   integer function trc_xc_resident_hits() result(n)
      !! XC builds that reused the resident collocation since the last trc_xc_resident_release.
      n = resident_hits
   end function trc_xc_resident_hits

   integer function trc_xc_resident_chunks() result(n)
      !! Chunks of the resident cache's plan; 0 when it holds nothing.
      n = 0
      if (resident_cache%mapped) n = resident_cache%nchunk
   end function trc_xc_resident_chunks

   logical function trc_xc_resident_filled() result(f)
      !! The resident cache holds a collocation.
      f = resident_cache%mapped .and. resident_cache%filled
   end function trc_xc_resident_filled

   subroutine chi_cache_release(this)
      !! Unmap and free the tiles; safe on a cache that never built, and idempotent.
      class(trc_xc_chi_cache_t), intent(inout) :: this
      if (this%mapped) then
         !$acc exit data delete(this%chi, this%gchi)
      end if
      if (allocated(this%chi)) deallocate (this%chi)
      if (allocated(this%gchi)) deallocate (this%gchi)
      this%maxw = 0
      if (allocated(this%active)) deallocate (this%active)
      if (allocated(this%cend)) deallocate (this%cend)
      if (allocated(this%cbase)) deallocate (this%cbase)
      this%mapped = .false.
      this%filled = .false.
      this%nchunk = 0
      this%total = 0
   end subroutine chi_cache_release

   subroutine chi_cache_alloc_tiles(this, n)
      !! (Re)allocate chi and the three gradient tiles for `n` slots and map them; enter and exit data are on the
      !! same `this%name` expressions, here and in `release`.
      class(trc_xc_chi_cache_t), intent(inout) :: this
      integer(int64), intent(in) :: n
      if (this%mapped) then
         !$acc exit data delete(this%chi, this%gchi)
      end if
      if (allocated(this%chi)) deallocate (this%chi)
      if (allocated(this%gchi)) deallocate (this%gchi)
      allocate (this%chi(n), this%gchi(3_int64*n))
      !$acc enter data create(this%chi, this%gchi)
      this%mapped = .true.
   end subroutine chi_cache_alloc_tiles

   subroutine xc_cache_plan(b, xg, run, mgga, active, slots, wb, cmode)
      !! Decide whether the whole collocation fits (4 doubles a padded slot), and if so allocate the resident
      !! cache and plan its chunks against the memory left, `cmode` 1; 0: no cache, run as before. The plan is
      !! stored and followed on every later call, whatever the memory does.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(xc_run_t), intent(in) :: run
      logical, intent(in) :: mgga
      integer, intent(in) :: active(:)
      integer(int64), intent(in) :: slots(:), wb(:)
      integer, intent(out) :: cmode
      integer(int64) :: nslot, bytes, free, lim_s, lim_w, tot
      integer :: b0, b1, nc, ib
      integer, allocatable :: cend(:)

      cmode = 0
      call resident_cache%release()
      nslot = sum(slots)
      bytes = 32_int64*max(nslot, 1_int64)
      resident_need = max(resident_need, bytes)
      if (run%resident_limit >= 0) then
         if (bytes > run%resident_limit) then
            resident_refused = resident_refused + 1
            return
         end if
      else
         free = device_memory_free_bytes()
         if (bytes > XC_RESIDENT_CAP .or. (free >= 0 .and. free - bytes < 3_int64*XC_CHUNK_RESERVE)) then
            resident_refused = resident_refused + 1
            return
         end if
      end if
      ! The chunks, against the memory the tiles leave: counted after they are allocated.
      call resident_cache%alloc_tiles(max(nslot, 1_int64))
      lim_s = huge(1_int64)
      lim_w = huge(1_int64)
      if (run%budget > 0) then
         lim_s = run%budget
      else
         lim_w = xc_auto_chunk_doubles()
      end if
      allocate (cend(xg%nbatch))
      nc = 0
      b0 = 1
      do while (b0 <= xg%nbatch)
         b1 = xc_chunk_end(b0, xg%nbatch, slots, wb, lim_s, lim_w)
         nc = nc + 1
         cend(nc) = b1
         b0 = b1 + 1
      end do
      allocate (resident_cache%cend(nc), resident_cache%cbase(nc), resident_cache%active(xg%nbatch))
      resident_cache%cend = cend(1:nc)
      resident_cache%nchunk = nc
      tot = 0
      b0 = 1
      do ib = 1, nc
         resident_cache%cbase(ib) = tot
         resident_cache%maxw = max(resident_cache%maxw, sum(wb(b0:cend(ib))))
         tot = tot + max(sum(slots(b0:cend(ib))), 1_int64)
         b0 = cend(ib) + 1
      end do
      ! A chunk with no active batch still takes a slot, so the plan can need a few more than the sum.
      if (tot > size(resident_cache%chi, kind=int64)) call resident_cache%alloc_tiles(tot)
      resident_cache%total = tot
      resident_cache%active = active
      resident_cache%nspin = run%nspin
      resident_cache%mgga = mgga
      resident_cache%nbatch = xg%nbatch
      resident_cache%npts = xg%npts
      resident_cache%nao = b%nao
      resident_cache%fp = xc_cache_fingerprint(b, xg)
      resident_builds = resident_builds + 1
      resident_bytes = max(resident_bytes, 32_int64*tot)
      resident_need = max(resident_need, 32_int64*tot)
      cmode = 1
   end subroutine xc_cache_plan

   function xc_auto_chunk_doubles(quiet) result(w)
      !! The chunk cap in doubles when the caller gave no budget:
      !! XC_CHUNK_BYTES, lowered to the free device memory less
      !! XC_CHUNK_RESERVE where that is known (as the DF-K block does,
      !! choose_qb in trc_scf_df.F90); the host build takes XC_CHUNK_HOST_BYTES.
      !! The query assumes dmat and vxc are already on the device, as the SCF
      !! keeps them; a caller passing host arrays needs the reserve to cover
      !! 2*nao**2*nspin more doubles.
      logical, intent(in), optional :: quiet
      !! Skip the shrink warning (a query, not a sizing).
      integer(int64) :: w
      integer(int64) :: free, bytes
      character(len=:), allocatable :: msg
      logical :: warn
      warn = .true.
      if (present(quiet)) warn = .not. quiet
      free = device_memory_free_bytes()
      if (free >= 0) then
         bytes = min(XC_CHUNK_BYTES, free - XC_CHUNK_RESERVE)
         if (bytes < XC_CHUNK_RESERVE .and. warn) then
            ! Joined into a local first: nvfortran 26.9 can pass a concatenated
            ! actual argument with the wrong length.
            msg = "XC: " // to_string(free/1048576_int64) // " MiB of device memory free; XC chunks shrink and run slower"
            call global_logger%warning(msg)
         end if
      else
         bytes = XC_CHUNK_HOST_BYTES
      end if
      w = max(bytes/8_int64, 1_int64)
   end function xc_auto_chunk_doubles

   subroutine xc_drive(b, xg, func, run, dmat, vxc, result, la)
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      type(xc_run_t), intent(in) :: run
      real(dp), intent(in) :: dmat(b%nao, b%nao, run%nspin)
      real(dp), intent(out) :: vxc(b%nao, b%nao, run%nspin)
      type(trc_xc_result_t), intent(out) :: result
      type(trc_linalg_t), intent(inout) :: la

      integer(int64) :: cap, wneed, wcap, base, gb, lim_s, lim_w
      integer(int64), allocatable :: slots(:), wbat(:)
      integer :: cmode, ic
      !! 0: chi and gchi are this call's own, per chunk; 1: the resident cache's, collocated here to stay; 2: the
      !! resident cache's, already filled
      type(trc_xc_chi_cache_t) :: store
      !! chi and gchi of the chunk at `base`: made per chunk (cmode 0), or the resident cache's arrays moved in
      !! for the call (move_alloc keeps their device mapping) and back at the end
      real(dp) :: exc, nelec, t_points, t_pairs, rho_tol
      integer(int64) :: need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, rank, nranks, k, s, nb, k0, k1, cnt, mp, ml, nspin
      integer, allocatable :: c_off(:), pr_off(:), active(:), order(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:)
      integer :: nwork
      real(dp), allocatable :: cost(:)
      real(dp) :: es(2)
      logical :: split
      real(dp), allocatable :: xt(:, :), zt(:, :), dloc(:, :), vloc(:, :), eg(:), ng(:)
      real(dp), allocatable :: yt(:, :, :)
      !! meta-GGA only: (d chi/dx) D per direction and spin, then the tau
      !! potential tile in the same storage (see the module header)
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)
      type(timer_type) :: tm
      logical :: mgga
      integer :: x

      nspin = run%nspin
      mgga = func%family == XC_FAMILY_MGGA
      kid = func%kid
      coef = func%coef
      cap = max(run%budget, 1_int64)
      ! No explicit budget: the cap is on every per-chunk array's bytes.
      wcap = huge(1_int64)
      rho_tol = run%rho_tol
      result%n_chunks = 0
      result%chunk_doubles = 0
      vxc = 0.0_dp
      exc = 0.0_dp
      nelec = 0.0_dp
      t_points = 0.0_dp
      t_pairs = 0.0_dp
      if (xg%npts == 0) return

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1), active(xg%nbatch))
      allocate (npp(xg%nbatch), nlp(xg%nbatch))

      ! Ranks: cost-sorted round-robin ownership. A batch another rank owns
      ! starts inactive here and is never even bounded.
      rank = 0
      nranks = 1
      split = .false.
      if (run%has_comm) then
         rank = run%comm%rank()
         nranks = run%comm%size()
         split = nranks > 1
      end if
      active = 1
      if (split) then
         allocate (cost(xg%nbatch), order(xg%nbatch))
         do ib = 1, xg%nbatch
            nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
            npb = xg%b_off(ib + 1) - xg%b_off(ib)
            cost(ib) = real(npb, dp)*real(nloc, dp)*real(4 + nloc, dp)
            order(ib) = ib
         end do
         call sort_desc(xg%nbatch, cost, order)
         do k = 1, xg%nbatch
            if (mod(k - 1, nranks) /= rank) active(order(k)) = 0
         end do
      end if

      !$acc data copyin(dmat, kid, coef) copy(active, vxc) create(npp, nlp)
      ! Density screening: bound rho on each owned batch, on the device where
      ! the density is, and drop what cannot reach the tolerance.
      call xc_screen(xg%nbatch, nspin, b%nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, xg%b_amax, &
                     rho_tol, active)
      !$acc update self(active)
      ! What the screen removed, not what the other ranks own.
      result%n_skipped = count(active == 0) - (xg%nbatch - n_owned(xg%nbatch, rank, nranks))

      ! A caller that keeps vxc resident (the SCF) has its device copy
      ! untouched by the host zeroing above; the accumulation must start
      ! from zero there too. Inside the region vxc is present either way.
      !$acc update device(vxc)
      ! Padded tile shape of every batch; inactive ones have no functions.
      do ib = 1, xg%nbatch
         nloc = (xg%b_aooff(ib + 1) - xg%b_aooff(ib))*active(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc update device(npp, nlp)
      ! The resident collocation: reused when the grid, basis, spin layout and screened set are the ones it was
      ! built for, else rebuilt (or not made, if it does not fit).
      allocate (slots(xg%nbatch), wbat(xg%nbatch))
      do ib = 1, xg%nbatch
         slots(ib) = int(npp(ib), int64)*int(nlp(ib), int64)
         wbat(ib) = xc_chunk_doubles(npp(ib), nlp(ib), xg%b_off(ib + 1) - xg%b_off(ib), nspin, mgga)
      end do
      cmode = 0
      if (run%resident) then
         if (xc_cache_matches(b, xg, nspin, mgga, active)) then
            cmode = 2
            ! The plan was sized for the memory then; if the device holds less now the old code would take smaller
            ! chunks, so do the same: give the cache back and run this call plain.
            if (run%budget <= 0) then
               if (xc_auto_chunk_doubles(quiet=.true.) < resident_cache%maxw) then
                  call resident_cache%release()
                  cmode = 0
                  if (.not. resident_warned) then
                     call global_logger%warning("XC: device memory fell below the resident cache's chunk plan; "// &
                                                "its basis values are given back and XC collocates every build")
                     resident_warned = .true.
                  end if
               end if
            end if
            if (cmode == 2) resident_hits = resident_hits + 1
         else
            call xc_cache_plan(b, xg, run, mgga, active, slots, wbat, cmode)
         end if
      end if
      lim_s = huge(1_int64)
      lim_w = huge(1_int64)
      if (run%budget > 0) then
         lim_s = cap
      else if (cmode == 0) then
         wcap = xc_auto_chunk_doubles()
         lim_w = wcap
      end if
      if (cmode > 0) then
         call move_alloc(resident_cache%chi, store%chi)
         call move_alloc(resident_cache%gchi, store%gchi)
      end if
      ic = 0
      b0 = 1
      do while (b0 <= xg%nbatch)
         ! The chunk: as many batches as the budget holds, and at least one; a resident cache's plan, as it was made.
         ic = ic + 1
         base = 0
         if (cmode > 0) then
            b1 = resident_cache%cend(ic)
            base = resident_cache%cbase(ic)
         else
            b1 = xc_chunk_end(b0, xg%nbatch, slots, wbat, lim_s, lim_w)
         end if
         gb = 3_int64*base
         need = sum(slots(b0:b1))
         wneed = sum(wbat(b0:b1))
         result%n_chunks = result%n_chunks + 1
         result%chunk_doubles = max(result%chunk_doubles, wneed)
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         ! Storage order: by padded shape, so equal shapes are contiguous.
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = b0 + k - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         ! Offsets in storage order: tiles (point fastest), and (u,v) pairs.
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k + 1) = npairs
            ! Collocation work items: (shell, point) of every active batch,
            ! point fastest, so a warp holds one shell at consecutive points.
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))*active(ib)
            wk_off(k + 1) = nwork
         end do

         if (cmode == 0) then
            allocate (store%chi(nchi), store%gchi(3_int64*nchi))
            !$acc enter data create(store%chi, store%gchi)
         end if
         allocate (xt(nchi, nspin), zt(nchi, nspin))
         allocate (dloc(max(npairs, 1), nspin), vloc(max(npairs, 1), nspin), eg(np), ng(np))
         !$acc enter data create(xt, zt, dloc, vloc, eg, ng) copyin(c_off, pr_off, ord, pb_off, wk_off)
         if (mgga) then
            allocate (yt(nchi, 3, nspin))
            !$acc enter data create(yt)
         end if

         call tm%start()
         ! Padding rows and columns must be zero, not whatever the allocation
         ! held: a NaN there would poison the GEMM. chi feeds both GEMMs, Z
         ! the second; X, D_b and V_b are written in full.
         if (cmode == 2) then
            ! The resident chi is whole, padding included: only Z is rebuilt.
            call xc_zero_zt(nchi*nspin, zt)
         else
            call xc_zero(nchi, nspin, store%chi(base + 1:base + nchi), zt)
            ! A meta-GGA's GEMMs read grad chi too, so its padding must be zero
            ! as well; Y and W then come out zero there without further help.
            if (mgga) call xc_zero_grad(nchi, store%gchi(gb + 1:gb + 3_int64*nchi))
            call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                              xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                              c_off, npp, xg%nbatch, nchi, store%chi(base + 1:base + nchi), &
                              store%gchi(gb + 1:gb + 3_int64*nchi))
         end if
         call xc_gather(npairs, nb, ord, pb_off, nspin, b%nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         ! X_b = chi_b D_b: one strided-batched GEMM per run of equal shape.
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, nspin
                  call la%gemm_batched(gemm_shape, store%chi(base + c_off(ib) + 1:), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
                  if (mgga) then
                     ! Y_x = (d chi/dx)_b D_b, for tau.
                     do x = 1, 3
                        call la%gemm_batched(gemm_shape, store%gchi(gb + (x - 1)*nchi + c_off(ib) + 1:), dloc(pr_off(ib) + 1, s), &
                                             yt(c_off(ib) + 1, x, s))
                     end do
                  end if
               end do
            end if
            k0 = k1 + 1
         end do
         if (mgga) then
            call xc_points_mgga(np, p0, nspin, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, &
                                active, xg%nbatch, func%nk, kid, coef, nchi, store%chi(base + 1:base + nchi), &
                                store%gchi(gb + 1:gb + 3_int64*nchi), xt, zt, yt, eg, ng)
         else
            call xc_points(np, p0, nspin, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, active, &
                           xg%nbatch, func%nk, kid, coef, nchi, store%chi(base + 1:base + nchi), &
                           store%gchi(gb + 1:gb + 3_int64*nchi), xt, zt, eg, ng)
         end if
         t_points = t_points + tm%get_elapsed_time()
         call tm%start()

         !$acc update self(eg, ng)
         exc = exc + sum(eg)
         nelec = nelec + sum(ng)

         ! V_b = chi_b^T Z_b, same grouping, then into V with its transpose.
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(ml, ml, mp, cnt, transa="T")
               do s = 1, nspin
                  call la%gemm_batched(gemm_shape, store%chi(base + c_off(ib) + 1:), zt(c_off(ib) + 1, s), vloc(pr_off(ib) + 1, s))
                  if (mgga) then
                     ! V_b += sum_x (d chi/dx)_b^T W_x, W_x in Y_x's storage.
                     do x = 1, 3
                        call la%gemm_batched(gemm_shape, store%gchi(gb + (x - 1)*nchi + c_off(ib) + 1:), yt(c_off(ib) + 1, x, s), &
                                             vloc(pr_off(ib) + 1, s), beta=1.0_dp)
                     end do
                  end if
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_scatter(npairs, nb, ord, pb_off, nspin, b%nao, vxc, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                         nlp, xg%nbatch, vloc)
         t_pairs = t_pairs + tm%get_elapsed_time()

         !$acc exit data delete(xt, zt, dloc, vloc, eg, ng, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (xt, zt, dloc, vloc, eg, ng, ord, pb_off, wk_off)
         if (cmode == 0) then
            !$acc exit data delete(store%chi, store%gchi)
            deallocate (store%chi, store%gchi)
         end if
         if (mgga) then
            !$acc exit data delete(yt)
            deallocate (yt)
         end if
         b0 = b1 + 1
      end do
      !$acc end data
      if (cmode > 0) then
         call move_alloc(store%chi, resident_cache%chi)
         call move_alloc(store%gchi, resident_cache%gchi)
         if (cmode == 1) resident_cache%filled = .true.
      end if

      ! Across ranks: sum, then rank 0's copy everywhere. A resident caller's
      ! V lives on the device and the data region above did not bring it
      ! back, so fetch it, reduce on the host, and put the result back.
      if (split) then
         !$acc update self(vxc) if_present
         call sum_ranks(run%comm, vxc, b%nao*b%nao*nspin)
         !$acc update device(vxc) if_present
         es = [exc, nelec]
         call sum_ranks(run%comm, es, 2)
         exc = es(1)
         nelec = es(2)
      end if
      result%exc = exc
      result%nelec = nelec
      result%t_points = t_points
      result%t_pairs = t_pairs
   end subroutine xc_drive

   recursive subroutine trc_xc_fxc_rks(b, xg, func, dmat, dmat_u, v_resp, budget, la)
      !!
      !! The CPKS XC kernel response, restricted: f_xc[D_U]_uv = integral
      !! phi_u phi_v (v2rho2 rho_U + v2rhosigma dsigma_U) for LDA, plus the GGA
      !! sigma-response terms through grad rho (ground state) and grad rho_U
      !! (trial) -- xc_resp_point_body below has the full per-point formula
      !! (trc_cpks's own header only names f_xc[D_U] as a term, it does not
      !! derive it). Same grid
      !! batches, same collocate-then-GEMM pipeline as `trc_xc_rks` (xc_drive's
      !! own header): the one difference is gathering TWO densities per batch
      !! (`dmat`, fixed for a whole CPKS solve, and `dmat_u`, rebuilt every CG
      !! iteration) instead of one, and a point kernel that evaluates the
      !! second derivatives instead of the first. No density screening and no
      !! rank splitting here -- unlike the energy path, every CPKS iteration
      !! needs the SAME linear operator, and the trial density is a CG
      !! iterate the solve drives towards zero as it converges, so screening
      !! on ITS magnitude would tighten from one matvec to the next and break
      !! that assumption -- see `eri_fock`'s own `density_screen` doc
      !! (trc_eri.F90) for the identical reason on the ERI side, where the
      !! coupled-perturbed equations have the same requirement. A later
      !! optimisation can screen on the GROUND density alone (fixed across
      !! the CG loop, unlike `dmat_u`).
      !!
      !! `dmat` and `dmat_u` are both already device-resident (same contract as
      !! trc_cphf's `cmo`/`D_U`): the caller copies `dmat` in once, before the
      !! CG loop starts, and keeps `dmat_u` resident from one matvec to the
      !! next. `v_resp` is written in full (not accumulated into); the caller
      !! adds it into its own Fock-response matrix.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao), dmat_u(b%nao, b%nao)
      real(dp), intent(out) :: v_resp(b%nao, b%nao)
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer :: nao
      integer(int64) :: need, nchi, cap
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, nb, k0, k1, cnt, mp, ml, s
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:)
      integer :: nwork
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), zt(:, :), dloc(:, :), vloc(:), dpack(:, :, :)
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)

      nao = b%nao
      kid = func%kid
      coef = func%coef
      v_resp = 0.0_dp
      if (xg%npts == 0) return
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_fxc_rks(b, xg, func, dmat, dmat_u, v_resp, budget, la_local)
            call la_local%release()
         end block
         return
      end if
      cap = XC_BUDGET
      if (present(budget)) cap = max(budget, 1_int64)

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch))
      allocate (dpack(nao, nao, 2))


      !$acc data copyin(dmat, dmat_u, kid, coef) copy(v_resp) create(npp, nlp, dpack)
      !$acc update device(v_resp)
      call xc_pack2(nao, dmat, dmat_u, dpack)
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc update device(npp, nlp)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k0 = 1, nb
            ord(k0) = b0 + k0 - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k0 = 1, nb
            ib = ord(k0)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k0 + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k0 + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, 2), zt(nchi, 1))
         allocate (dloc(max(npairs, 1), 2), vloc(max(npairs, 1)))
         !$acc enter data create(chi, gchi, xt, zt, dloc, vloc) copyin(c_off, pr_off, ord, pb_off, wk_off)

         call xc_zero(nchi, 1, chi, zt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, 2, nao, dpack, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, 2
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_resp_points(np, p0, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, &
                             xg%nbatch, func%nk, kid, coef, nchi, chi, gchi, xt, zt)

         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(ml, ml, mp, cnt, transa="T")
               call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), zt(c_off(ib) + 1, 1), vloc(pr_off(ib) + 1))
            end if
            k0 = k1 + 1
         end do
         call xc_resp_scatter(npairs, nb, ord, pb_off, nao, v_resp, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                              nlp, xg%nbatch, vloc)

         !$acc exit data delete(chi, gchi, xt, zt, dloc, vloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, zt, dloc, vloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc end data
   end subroutine trc_xc_fxc_rks

   integer(int64) function fxc_cache_budget_bytes() result(bytes)
      !! Device bytes free for trc_xc_fxc_cache_t's resident chi/grad-chi
      !! tiles: 48 bytes per padded (point, function) slot kept (chi, its
      !! three gradient tiles, and the largest tile `trc_xc_fxc_rks_apply`
      !! holds alongside them at once -- X = chi dmat_u and the response
      !! tile Z, one each), 1.5 GB held back for the libraries and a CG
      !! iteration's own small working chunk (trc_scf_df_response's
      !! cache_budget pattern). The host build keeps up to 2 GB, so the
      !! cached path is exercised there too, not only under -stdpar=gpu.
#ifdef TRC_DEVICE
      bytes = fxc_free_bytes() - 1536_int64*1024*1024
#else
      bytes = fxc_free_bytes()
#endif
      bytes = max(bytes, 0_int64)
   end function fxc_cache_budget_bytes

   integer(int64) function fxc_free_bytes() result(bytes)
      !! Free device bytes right now (a fixed 2 GB on the host build), the one
      !! place the response code asks the device: fxc_cache_budget_bytes
      !! (cache residency, at setup) and trc_xc_fxc_vec_chunk (vector scratch,
      !! at apply time, when the resident tiles are already counted out).
#ifdef TRC_DEVICE
#ifdef TERCO_HIP
      use trc_hip, only: acc_get_property => hip_get_property, acc_get_device_num => hip_get_device_num, &
                         acc_get_device_type => hip_get_device_type, acc_property_free_memory
#else
      use openacc, only: acc_get_property, acc_get_device_num, acc_get_device_type, &
                         acc_property_free_memory
#endif
      bytes = int(acc_get_property(acc_get_device_num(acc_get_device_type()), acc_get_device_type(), &
                                   acc_property_free_memory), int64)
#else
      bytes = 2_int64*1024*1024*1024
#endif
   end function fxc_free_bytes

   subroutine fxc_resident_order(nres, npp, nlp, sord)
      !! sord(1:nres) := 1..nres, shape-sorted (xc_sort_by_shape): the
      !! GLOBAL order a cache's resident chi/grad-chi are stored in, so
      !! that a strided batched GEMM over a run of matching (npp, nlp)
      !! never crosses a batch this run excludes, whatever per-call cap
      !! later splits the run into. Deterministic (an insertion sort on
      !! fixed inputs), so trc_xc_fxc_rks_apply recomputes the identical
      !! sequence from the same `cache%npp`/`cache%nlp` every call, rather
      !! than this type carrying a redundant field for it.
      integer, intent(in) :: nres
      integer, intent(in) :: npp(:), nlp(:)
      integer, intent(out) :: sord(nres)
      integer :: k
      do k = 1, nres
         sord(k) = k
      end do
      call xc_sort_by_shape(nres, npp, nlp, sord)
   end subroutine fxc_resident_order

   recursive subroutine fxc_cache_setup(this, b, xg, func, dmat, la, res_budget, chunk_cap)
      !! Collocate every batch once against `dmat` and fill `coefp`; keep
      !! chi/grad-chi resident for as many batches as fxc_cache_budget_bytes
      !! allows, this%nres of them. Their STORAGE order is the GLOBAL shape
      !! order (fxc_resident_order, over every candidate batch, not a
      !! chunk): a strided batched GEMM over several batches of the same
      !! padded shape needs them laid out back to back, and only a global
      !! sort guarantees that for any such run, wherever the per-call cap
      !! below happens to split it into sub-chunks. A chunk here is a run of
      !! the GLOBAL shape order, so its batches' points need not be contiguous
      !! in xg's own point order: the point kernel walks the chunk's slice of
      !! `rpt` (one launch per chunk), where an overflow chunk, still
      !! natural-order, is one contiguous range.
      !! `dmat` need not stay resident after this call; `la` absent, made
      !! and released here.
      !!
      !! `res_budget` (bytes, optional) replaces fxc_cache_budget_bytes as the
      !! residency limit: the first batches whose 48-byte-per-slot tiles fit
      !! stay resident, and a value too small for any leaves none (nres = 0,
      !! every batch recollocated per apply). It exists so a test can force
      !! the overflow path on a system small enough to fit entirely; absent,
      !! the device budget applies and batch 1 is always kept resident.
      !!
      !! `chunk_cap` (doubles, optional) replaces XC_BUDGET as the cap on one
      !! chunk's basis-value tile while the cache is built, so a test can split
      !! the resident region into several chunks on a system small enough to
      !! fit in one. The built cache does not depend on it.
      class(trc_xc_fxc_cache_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao)
      type(trc_linalg_t), intent(inout), optional :: la
      integer(int64), intent(in), optional :: res_budget
      integer(int64), intent(in), optional :: chunk_cap

      integer :: nao
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, nb, k0, k1, cnt, mp, ml, nwork, k, q0, g
      integer, allocatable :: pr_off(:), ord(:), pb_off(:), wk_off(:), sord(:)
      integer(int64) :: cap, need, nchi, resbytes
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), xt_res(:, :), dloc(:, :)
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call this%setup(b, xg, func, dmat, la_local, res_budget, chunk_cap)
            call la_local%release()
         end block
         return
      end if

      call this%release()
      nao = b%nao
      kid = func%kid
      coef = func%coef
      this%nbatch = xg%nbatch
      allocate (this%coefp(max(xg%npts, 1), XC_FXC_NCOEF))
      this%coefp = 0.0_dp
      allocate (this%npp(max(xg%nbatch, 1)), this%nlp(max(xg%nbatch, 1)), this%c_off(xg%nbatch + 1))
      this%c_off = -1
      allocate (this%rpt(1), this%rpt_off(1))
      this%rpt = 0
      this%rpt_off = 0
      this%nres = 0
      this%nres_chi = 0
      this%ready = .true.
      if (xg%nbatch == 0 .or. xg%npts == 0) return

      allocate (pr_off(xg%nbatch + 1))
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         this%npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         this%nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do

      if (present(res_budget)) then
         resbytes = max(res_budget, 0_int64)
      else
         resbytes = fxc_cache_budget_bytes()
      end if
      need = 0
      do ib = 1, xg%nbatch
         if (need + 48_int64*int(this%npp(ib), int64)*int(this%nlp(ib), int64) > resbytes &
             .and. (ib > 1 .or. present(res_budget))) exit
         need = need + 48_int64*int(this%npp(ib), int64)*int(this%nlp(ib), int64)
         this%nres = ib
      end do
      allocate (sord(max(this%nres, 1)))
      if (this%nres > 0) call fxc_resident_order(this%nres, this%npp, this%nlp, sord)
      do k = 1, this%nres
         ib = sord(k)
         this%c_off(ib) = int(this%nres_chi)
         this%nres_chi = this%nres_chi + int(this%npp(ib), int64)*int(this%nlp(ib), int64)
      end do
      if (this%nres_chi > 0) then
         allocate (this%chi(this%nres_chi), this%gchi(this%nres_chi, 3))
         !$acc enter data create(this%chi, this%gchi)
         call xc_zero_resident(this%nres_chi, this%chi, this%gchi)
      end if
      if (this%nres > 0) then
         deallocate (this%rpt, this%rpt_off)
         allocate (this%rpt_off(this%nres + 1))
         this%rpt_off(1) = 0
         do k = 1, this%nres
            ib = sord(k)
            this%rpt_off(k + 1) = this%rpt_off(k) + (xg%b_off(ib + 1) - xg%b_off(ib))
         end do
         allocate (this%rpt(max(this%rpt_off(this%nres + 1), 1)))
         do k = 1, this%nres
            ib = sord(k)
            do g = 1, xg%b_off(ib + 1) - xg%b_off(ib)
               this%rpt(this%rpt_off(k) + g) = xg%b_off(ib) + g - 1
            end do
         end do
      end if

      !$acc data copyin(dmat, kid, coef)
      !$acc enter data copyin(this%npp, this%nlp, this%c_off, this%rpt) create(this%coefp)
      this%mapped = .true.
      cap = XC_BUDGET
      if (present(chunk_cap)) cap = max(chunk_cap, 1_int64)
      if (this%nres_chi > 0) then
         ! One X = chi dmat tile, sized once over the WHOLE resident
         ! region (this%c_off's offsets span it, not a sub-chunk): every
         ! resident sub-chunk below writes and reads only its own slice,
         ! so this is one allocation for the whole setup, not one per
         ! sub-chunk.
         allocate (xt_res(this%nres_chi, 1))
         !$acc enter data create(xt_res)
      end if
      b0 = 1
      do while (b0 <= this%nres)
         ! Resident: a run of the GLOBAL shape order sord(b0:b1), grown by
         ! the per-call cap; chi/grad-chi written straight into
         ! this%chi/this%gchi at their already fixed offsets -- no local
         ! c_off, no reallocation, and sord(b0:b1) is already shape-sorted
         ! (a contiguous run of a sorted sequence), so no per-chunk re-sort.
         need = 0
         b1 = b0 - 1
         do k = b0, this%nres
            ib = sord(k)
            if (need + int(this%npp(ib), int64)*int(this%nlp(ib), int64) > cap .and. k > b0) exit
            need = need + int(this%npp(ib), int64)*int(this%nlp(ib), int64)
            b1 = k
         end do
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = sord(b0 + k - 1)
         end do
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            pr_off(ib) = npairs
            npairs = npairs + this%nlp(ib)*this%nlp(ib)
            pb_off(k + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k + 1) = nwork
         end do
         allocate (dloc(max(npairs, 1), 1))
         !$acc enter data create(dloc) copyin(ord, pb_off, wk_off)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           this%c_off, this%npp, xg%nbatch, this%nres_chi, this%chi, this%gchi)
         call xc_gather(npairs, nb, ord, pb_off, 1, nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        this%nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = this%npp(ib)
            ml = this%nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (this%npp(ord(k1 + 1)) /= mp .or. this%nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               call la%gemm_batched(gemm_shape, this%chi(this%c_off(ib) + 1), dloc(pr_off(ib) + 1, 1), &
                                    xt_res(this%c_off(ib) + 1, 1))
            end if
            k0 = k1 + 1
         end do
         ! One launch for the chunk: its points are a contiguous slice of rpt.
         q0 = this%rpt_off(b0)
         call xc_fxc_setup_listed(this%rpt_off(b1 + 1) - q0, q0, xg%npts, size(this%rpt), this%rpt, xg%batch_of, &
                                  xg%b_off, xg%b_aooff, this%c_off, this%npp, xg%nbatch, func%nk, kid, coef, &
                                  this%nres_chi, this%chi, this%gchi, xt_res, this%coefp)
         !$acc exit data delete(dloc, ord, pb_off, wk_off)
         deallocate (dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      if (this%nres_chi > 0) then
         !$acc exit data delete(xt_res)
         deallocate (xt_res)
      end if
      b0 = this%nres + 1
      do while (b0 <= xg%nbatch)
         ! Overflow: exactly trc_xc_fxc_rks's own chunking, one spin,
            ! chi/grad-chi transient (never kept).
            need = 0
            b1 = b0 - 1
            do ib = b0, xg%nbatch
               if (need + int(this%npp(ib), int64)*int(this%nlp(ib), int64) > cap .and. ib > b0) exit
               need = need + int(this%npp(ib), int64)*int(this%nlp(ib), int64)
               b1 = ib
            end do
            nchi = max(need, 1_int64)
            p0 = xg%b_off(b0)
            np = xg%b_off(b1 + 1) - p0
            nb = b1 - b0 + 1
            allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
            do k = 1, nb
               ord(k) = b0 + k - 1
            end do
            call xc_sort_by_shape(nb, this%npp, this%nlp, ord)
            need = 0
            npairs = 0
            nwork = 0
            pb_off(1) = 0
            wk_off(1) = 0
            do k = 1, nb
               ib = ord(k)
               this%c_off(ib) = int(need)
               pr_off(ib) = npairs
               need = need + int(this%npp(ib), int64)*int(this%nlp(ib), int64)
               npairs = npairs + this%nlp(ib)*this%nlp(ib)
               pb_off(k + 1) = npairs
               nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
               wk_off(k + 1) = nwork
            end do
            allocate (chi(nchi), gchi(nchi, 3), xt(nchi, 1), dloc(max(npairs, 1), 1))
            !$acc enter data create(chi, gchi, xt, dloc) copyin(ord, pb_off, wk_off)
            !$acc update device(this%c_off)
            call xc_zero_grad_only(nchi, chi)
            call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                              xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                              this%c_off, this%npp, xg%nbatch, nchi, chi, gchi)
            call xc_gather(npairs, nb, ord, pb_off, 1, nao, dmat, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                           this%nlp, xg%nbatch, dloc)
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = this%npp(ib)
               ml = this%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (this%npp(ord(k1 + 1)) /= mp .or. this%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
                  call la%gemm_batched(gemm_shape, chi(this%c_off(ib) + 1), dloc(pr_off(ib) + 1, 1), &
                                       xt(this%c_off(ib) + 1, 1))
               end if
               k0 = k1 + 1
            end do
            call xc_fxc_setup_points(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, this%c_off, this%npp, &
                                     xg%nbatch, func%nk, kid, coef, nchi, chi, gchi, xt, this%coefp)
            ! Reset to the "not resident" sentinel: this batch's local
            ! offset above has no meaning once this chunk is gone. Before
            ! `ord` is freed: reading it after the deallocate below was a
            ! use-after-free that small systems survived by luck and gly10
            ! (B2PLYP --df gradient) did not.
            do k = 1, nb
               this%c_off(ord(k)) = -1
            end do
            !$acc exit data delete(chi, gchi, xt, dloc, ord, pb_off, wk_off)
            deallocate (chi, gchi, xt, dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      ! The device copy still holds the last chunk's offsets; the apply
      ! reads the sentinel.
      !$acc update device(this%c_off)
      !$acc end data
      ! this%npp, this%nlp, this%c_off, this%coefp, this%rpt (and this%chi/this%gchi,
      ! entered above when nres_chi > 0) stay mapped for
      ! trc_xc_fxc_rks_apply's whole life; fxc_cache_release unmaps them.
   end subroutine fxc_cache_setup

   recursive subroutine trc_xc_fxc_rks_apply(b, xg, cache, dmat_u, v_resp, budget, la)
      !! v_resp := f_xc[dmat_u] at the reference density `cache` was built
      !! from (trc_xc_fxc_rks's own formula): the one-density case of
      !! `trc_xc_fxc_rks_apply_many`, which documents the pipeline. Identical
      !! to the former single-density code: `dmat_u` MUST be symmetric (to
      !! roundoff is enough, as the CPKS callers' densities are) and is used
      !! as is, with no symmetrising copy -- use `trc_xc_fxc_rks_apply_many`
      !! for a possibly non-symmetric density. `budget` <= 0 or absent is the
      !! default chunk cap. `dmat_u` is device-resident; `la` absent, made and
      !! released here.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      real(dp), intent(in) :: dmat_u(b%nao, b%nao)
      real(dp), intent(out) :: v_resp(b%nao, b%nao)
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la

      type(xc_fxc_apply_t) :: opts

      opts%symmetrize = .false.
      if (present(budget)) opts%budget = budget
      call fxc_apply_core(b, xg, cache, 1, dmat_u, v_resp, opts, la)
   end subroutine trc_xc_fxc_rks_apply

   function trc_xc_fxc_vec_bytes(b, xg, cache, budget) result(bytes)
      !! Device bytes ONE trial density in flight costs `trc_xc_fxc_rks_apply_many`: the quantity
      !! `trc_xc_fxc_vec_chunk` divides the free memory by (nao^2 + 2 T + 2 P doubles, its header has T and P). A
      !! caller that gives the rest of the device to something else leaves this much per vector it wants
      !! in one pass, and at least one; with none left the first call fails allocating the X and Z tiles. 0 for an
      !! empty cache.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer(int64), intent(in), optional :: budget
      integer(int64) :: bytes
      integer(int64) :: cap, need, pairs, tile, pmax, per_vec
      integer :: k, ib, b0
      integer, allocatable :: sord(:)
      logical :: given

      bytes = 0
      if (.not. cache%ready .or. xg%npts == 0) return
      given = .false.
      if (present(budget)) given = budget > 0
      cap = XC_BUDGET
      if (given) cap = budget

      tile = cache%nres_chi
      pmax = 0
      allocate (sord(max(cache%nres, 1)))
      if (cache%nres > 0) call fxc_resident_order(cache%nres, cache%npp, cache%nlp, sord)
      b0 = 1
      do while (b0 <= cache%nres)
         need = 0
         pairs = 0
         k = b0
         do while (k <= cache%nres)
            ib = sord(k)
            if (need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64) > cap .and. k > b0) exit
            need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
            pairs = pairs + int(cache%nlp(ib), int64)**2
            k = k + 1
         end do
         pmax = max(pmax, pairs)
         b0 = k
      end do
      deallocate (sord)
      b0 = cache%nres + 1
      do while (b0 <= xg%nbatch)
         need = 0
         pairs = 0
         ib = b0
         do while (ib <= xg%nbatch)
            if (need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
            pairs = pairs + int(cache%nlp(ib), int64)**2
            ib = ib + 1
         end do
         tile = max(tile, need)
         pmax = max(pmax, pairs)
         b0 = ib
      end do
      per_vec = int(b%nao, int64)**2 + 2_int64*tile + 2_int64*pmax
      bytes = 8_int64*per_vec
   end function trc_xc_fxc_vec_bytes

   function trc_xc_fxc_vec_chunk(b, xg, cache, nvec, budget) result(nvc)
      !! How many of `nvec` trial densities `trc_xc_fxc_rks_apply_many` takes
      !! per pass (>= 1; the last pass takes the remainder).
      !!
      !! One density in flight costs, in doubles: nao^2 (its symmetrised copy)
      !! + 2 T (X = chi D and the response tile Z, T the largest tile held at
      !! once: the whole resident region, or the biggest overflow chunk under
      !! `budget`) + 2 P (the gathered density slices and the pair tiles, P the
      !! largest chunk's sum of nlp^2). The cache's own residency reservation
      !! (fxc_cache_budget_bytes) already counts ONE X and ONE Z tile, so a
      !! second density is the first real extra cost. The cap on that scratch
      !! is `budget` doubles when given (> 0; <= 0 or absent means not given;
      !! the same knob that caps a chunk's basis tiles), else half the free device memory less 256 MB (a 2 GB
      !! allowance on the host build). v_resp itself (nao^2 per density) is
      !! the caller's. Water/6-31G* (19 AOs, 34k points, all batches resident)
      !! takes about 0.9 MB per density, so every realistic nvec is one pass;
      !! a 500-function molecule with a 1 GB resident region takes ~2 GB per
      !! density, which is what this exists to bound.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer, intent(in) :: nvec
      integer(int64), intent(in), optional :: budget
      integer :: nvc

      integer(int64) :: limit, per_vec
      logical :: given

      nvc = max(nvec, 1)
      if (.not. cache%ready .or. xg%npts == 0 .or. nvec <= 1) return
      given = .false.
      if (present(budget)) given = budget > 0
      per_vec = trc_xc_fxc_vec_bytes(b, xg, cache, budget)/8_int64
      if (given) then
         limit = budget
      else
         ! Half the free memory in doubles (bytes/16), less 256 MB (32M doubles).
         limit = max(fxc_free_bytes()/16_int64 - 33554432_int64, 0_int64)
      end if
      nvc = int(max(1_int64, min(int(nvec, int64), limit/max(per_vec, 1_int64))))
   end function trc_xc_fxc_vec_chunk

   recursive subroutine trc_xc_fxc_rks_apply_many(b, xg, cache, nvec, dmats_u, v_resp, budget, la)
      !! The many-trial-density f_xc response; see `fxc_apply_core` for the
      !! pipeline. Every density is symmetrised first, so a non-symmetric
      !! `dmats_u(:, :, k)` is fine. `budget` (doubles) caps both the
      !! basis-value chunk and the vector scratch; <= 0 or absent is the
      !! default cap (a present 0 is NOT a one-double cap). `la` absent, made
      !! and released here.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer, intent(in) :: nvec
      real(dp), intent(in) :: dmats_u(b%nao, b%nao, max(nvec, 1))
      real(dp), intent(out) :: v_resp(b%nao, b%nao, max(nvec, 1))
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la

      type(xc_fxc_apply_t) :: opts

      if (present(budget)) opts%budget = budget
      call fxc_apply_core(b, xg, cache, nvec, dmats_u, v_resp, opts, la)
   end subroutine trc_xc_fxc_rks_apply_many

   recursive subroutine trc_xc_fxc_rks_apply_many_lent(b, xg, cache, nvec, dmats_u, v_resp, budget, la)
      !! `trc_xc_fxc_rks_apply_many` for a `v_resp` that is already present on
      !! the device and stays there, as `dmats_u` is: the routine zeroes it
      !! with a kernel, so no nao^2 nvec of zeros goes up, and does not pull it
      !! down (the host copy is left stale). The host-array routine uploads the
      !! host zeros and copies the result back. The TDDFT matvecs take this
      !! one: on a V100 (40 waters, def2-SVP Cartesian, TDA, NVHPC 26.9) the
      !! upload and download were 40 to 56 MB each per Davidson iteration.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer, intent(in) :: nvec
      real(dp), intent(in) :: dmats_u(b%nao, b%nao, max(nvec, 1))
      !! Present on the device.
      real(dp), intent(out) :: v_resp(b%nao, b%nao, max(nvec, 1))
      !! Present on the device, written in full there; the host copy is stale.
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la

      type(xc_fxc_apply_t) :: opts

      opts%lent = .true.
      if (present(budget)) opts%budget = budget
      call fxc_apply_core(b, xg, cache, nvec, dmats_u, v_resp, opts, la)
   end subroutine trc_xc_fxc_rks_apply_many_lent

   recursive subroutine fxc_apply_core(b, xg, cache, nvec, dmats_u, v_resp, opts, la)
      !! v_resp(:, :, k) := f_xc[dmats_u(:, :, k)] for k = 1..nvec, at the
      !! reference density `cache` was built from, restricted, LDA and GGA
      !! (trc_xc_fxc_rks's own formula, `trc_xc_fxc_rks_apply`'s pipeline):
      !! the many-trial-density form of the TDDFT matvec. Per grid batch the
      !! cached chi/grad-chi are read (or, for a batch the cache does not hold
      !! resident, collocated) ONCE, and each density's gather, X = chi D
      !! GEMM, rho_k/grad rho_k contraction and V = chi^T Z GEMM run against
      !! them; the ground state's rho/grad rho/kernel coefficients come from
      !! `cache` for every k.
      !!
      !! With opts%symmetrize, `dmats_u` may be NON-symmetric (a TDDFT transition density
      !! X + Y or X C_v C_o^T has no reason to be): the response of the
      !! density rho_D = sum_uv D_uv chi_u chi_v depends on D only through
      !! (D + D^T)/2, and the point kernel's grad rho_k = 2 sum_uv D_uv
      !! chi_u grad chi_v is only correct for a symmetric D (it silently
      !! computes the gradient of D^T-mixed products otherwise). So each
      !! density is symmetrised explicitly (xc_symmetrize) before the gather;
      !! for an exactly symmetric input that is the identity bit for bit,
      !! and for one symmetric only to roundoff (trc_cpks's add_general) it
      !! changes the density by roundoff.
      !! The output is symmetric (xc_resp_scatter_vb adds V + V^T).
      !!
      !! `dmats_u` is device-resident like `trc_xc_fxc_rks_apply`'s; `v_resp`
      !! is written in full, not accumulated into. nvec <= 0 only zeroes it.
      !!
      !! Scratch beyond the cache: per density in flight nao^2 (symmetrised
      !! copy) + 2 T (X, Z; T the resident region or the largest overflow
      !! chunk) + 2 P (pair tiles), as `trc_xc_fxc_vec_chunk` derives; nvec
      !! larger than it admits runs in passes of that many densities, each
      !! pass re-collocating the batches the cache does not hold (resident
      !! batches cost nothing extra). opts%budget bounds both the basis-value
      !! chunk (as before) and that vector scratch; with opts%symmetrize
      !! false the density is read as is (no copy), the caller guaranteeing
      !! symmetry. `la` absent, made and released here.
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_fxc_cache_t), intent(in) :: cache
      integer, intent(in) :: nvec
      real(dp), intent(in) :: dmats_u(b%nao, b%nao, max(nvec, 1))
      real(dp), intent(out) :: v_resp(b%nao, b%nao, max(nvec, 1))
      type(xc_fxc_apply_t), intent(in) :: opts
      type(trc_linalg_t), intent(inout), optional :: la

      integer :: nao
      integer(int64) :: cap, need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, np, p0, npairs, nb, k0, k1, cnt, mp, ml, k, q0
      integer :: nvc, v0, nv
      integer, allocatable :: pr_off(:), ord(:), pb_off(:), sord(:), c_off_local(:)
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:), zt(:), dloc(:), vloc(:), dsym(:, :, :)
      real(dp), allocatable :: xt_res(:), zt_res(:)
      integer(int64) :: nv8
      integer :: nwork
      integer, allocatable :: wk_off(:)

      nao = b%nao
      if (nvec < 1) then
         call fxc_zero_resp(opts%lent, nao, max(nvec, 1), v_resp)
         return
      end if
      call fxc_zero_resp(opts%lent, nao, nvec, v_resp)
      if (xg%npts == 0 .or. .not. cache%ready) return
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call fxc_apply_core(b, xg, cache, nvec, dmats_u, v_resp, opts, la_local)
            call la_local%release()
         end block
         return
      end if
      cap = XC_BUDGET
      if (opts%budget > 0) cap = opts%budget
      nvc = trc_xc_fxc_vec_chunk(b, xg, cache, nvec, opts%budget)

      allocate (pr_off(xg%nbatch + 1))
      !$acc data copyin(dmats_u) copy(v_resp)
      if (.not. opts%lent) then
         !$acc update device(v_resp)
      end if
      allocate (sord(max(cache%nres, 1)))
      if (cache%nres > 0) call fxc_resident_order(cache%nres, cache%npp, cache%nlp, sord)

      do v0 = 1, nvec, nvc
         nv = min(nvc, nvec - v0 + 1)
         nv8 = nv
         if (opts%symmetrize) then
            allocate (dsym(nao, nao, nv))
            !$acc enter data create(dsym)
            call xc_symmetrize(nao, nvec, v0, nv, dmats_u, nv, 1, dsym)
         end if
         if (cache%nres_chi > 0) then
            ! X = chi D_k and the response tile Z_k, sized once over the
            ! WHOLE resident region (cache%c_off's offsets span it): every
            ! resident sub-chunk below writes and reads only its own slice,
            ! so this is one allocation per pass, not one per sub-chunk --
            ! the same reasoning fxc_cache_setup's own xt_res comment gives.
            allocate (xt_res(cache%nres_chi*nv), zt_res(cache%nres_chi*nv))
            !$acc enter data create(xt_res, zt_res)
         end if

         ! Resident: cache%c_off's offsets were assigned over the GLOBAL
         ! shape order of the resident batches (fxc_cache_setup's own
         ! comment), so every chunk here walks THAT order (sord, from
         ! fxc_resident_order) rather than a fresh per-chunk sort of a
         ! natural-order run -- the two need not agree, and a strided
         ! batched GEMM over a mismatched run reads and writes the wrong
         ! batches' slices. The GLOBAL order's batches need not be contiguous
         ! in xg's point order, so the point kernel walks the chunk's slice of
         ! cache%rpt, one launch per chunk.
         ! Zeroed once per pass for the whole resident region: the point
         ! kernel assigns every row it owns and never writes a batch's
         ! padding, so clearing it per chunk (a pass over all nres_chi
         ! entries each time) was quadratic in the resident size.
         if (cache%nres > 0) call xc_zero_zt(cache%nres_chi*int(nv, int64), zt_res)
         b0 = 1
         do while (b0 <= cache%nres)
            need = 0
            b1 = b0 - 1
            do k = b0, cache%nres
               ib = sord(k)
               if (need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64) > cap .and. k > b0) exit
               need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
               b1 = k
            end do
            nb = b1 - b0 + 1
            allocate (ord(nb), pb_off(nb + 1))
            do k = 1, nb
               ord(k) = sord(b0 + k - 1)
            end do
            npairs = 0
            pb_off(1) = 0
            do k = 1, nb
               ib = ord(k)
               pr_off(ib) = npairs
               npairs = npairs + cache%nlp(ib)*cache%nlp(ib)
               pb_off(k + 1) = npairs
            end do
            allocate (dloc(max(npairs, 1)*nv8), vloc(max(npairs, 1)*nv8))
            !$acc enter data create(dloc, vloc) copyin(ord, pb_off)
            if (opts%symmetrize) then
               call xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dsym, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                                 cache%nlp, xg%nbatch, dloc)
            else
               call xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dmats_u(:, :, v0:v0 + nv - 1), xg%b_aooff, &
                                 size(xg%b_ao), xg%b_ao, cache%nlp, xg%nbatch, dloc)
            end if
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = cache%npp(ib)
               ml = cache%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (cache%npp(ord(k1 + 1)) /= mp .or. cache%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(mp, ml*nv, ml, cnt, lda=mp, ldb=ml, ldc=mp, sa=int(mp, int64)*ml, &
                                              sb=int(ml, int64)*ml*nv, sc=int(mp, int64)*ml*nv)
                  call la%gemm_batched(gemm_shape, cache%chi(cache%c_off(ib) + 1), dloc(pr_off(ib)*nv8 + 1), &
                                       xt_res(cache%c_off(ib)*nv8 + 1))
               end if
               k0 = k1 + 1
            end do
            ! One launch for the whole chunk: its points are the contiguous
            ! slice cache%rpt(q0 + 1 : q0 + np), already on the device.
            q0 = cache%rpt_off(b0)
            np = cache%rpt_off(b1 + 1) - q0
            call xc_fxc_apply_listed_vb(np, nv, q0, xg%npts, size(cache%rpt), cache%rpt, xg%w, xg%batch_of, xg%b_off, &
                                        xg%b_aooff, cache%c_off, cache%npp, cache%nlp, xg%nbatch, cache%nres_chi, &
                                        cache%chi, cache%gchi, xt_res, cache%coefp, zt_res)
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = cache%npp(ib)
               ml = cache%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (cache%npp(ord(k1 + 1)) /= mp .or. cache%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(ml, ml*nv, mp, cnt, lda=mp, ldb=mp, ldc=ml, sa=int(mp, int64)*ml, &
                                              sb=int(mp, int64)*ml*nv, sc=int(ml, int64)*ml*nv, transa="T")
                  call la%gemm_batched(gemm_shape, cache%chi(cache%c_off(ib) + 1), &
                                       zt_res(cache%c_off(ib)*nv8 + 1), vloc(pr_off(ib)*nv8 + 1))
               end if
               k0 = k1 + 1
            end do
            call xc_resp_scatter_vb(npairs, nb, nv, v0, nvec, ord, pb_off, nao, v_resp, xg%b_aooff, &
                                    size(xg%b_ao), xg%b_ao, cache%nlp, xg%nbatch, vloc)
            !$acc exit data delete(dloc, vloc, ord, pb_off)
            deallocate (dloc, vloc, ord, pb_off)
            b0 = b1 + 1
         end do
         if (cache%nres_chi > 0) then
            !$acc exit data delete(xt_res, zt_res)
            deallocate (xt_res, zt_res)
         end if

         b0 = cache%nres + 1
         do while (b0 <= xg%nbatch)
            need = 0
            b1 = b0 - 1
            do ib = b0, xg%nbatch
               if (need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64) > cap .and. ib > b0) exit
               need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
               b1 = ib
            end do
            nchi = max(need, 1_int64)
            p0 = xg%b_off(b0)
            np = xg%b_off(b1 + 1) - p0
            nb = b1 - b0 + 1
            allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
            do k = 1, nb
               ord(k) = b0 + k - 1
            end do
            call xc_sort_by_shape(nb, cache%npp, cache%nlp, ord)
            need = 0
            npairs = 0
            nwork = 0
            pb_off(1) = 0
            wk_off(1) = 0
            allocate (c_off_local(xg%nbatch + 1))
            do k = 1, nb
               ib = ord(k)
               c_off_local(ib) = int(need)
               pr_off(ib) = npairs
               need = need + int(cache%npp(ib), int64)*int(cache%nlp(ib), int64)
               npairs = npairs + cache%nlp(ib)*cache%nlp(ib)
               pb_off(k + 1) = npairs
               nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
               wk_off(k + 1) = nwork
            end do
            allocate (chi(nchi), gchi(nchi, 3), xt(nchi*nv8), zt(nchi*nv8), dloc(max(npairs, 1)*nv8), &
                      vloc(max(npairs, 1)*nv8))
            !$acc enter data create(chi, gchi, xt, zt, dloc, vloc) copyin(c_off_local, ord, pb_off, wk_off)
            call xc_zero_grad_only(nchi, chi)
            call xc_zero_zt(nchi*int(nv, int64), zt)
            call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, &
                              b%sh_r, xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                              c_off_local, cache%npp, xg%nbatch, nchi, chi, gchi)
            if (opts%symmetrize) then
               call xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dsym, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                                 cache%nlp, xg%nbatch, dloc)
            else
               call xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dmats_u(:, :, v0:v0 + nv - 1), xg%b_aooff, &
                                 size(xg%b_ao), xg%b_ao, cache%nlp, xg%nbatch, dloc)
            end if
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = cache%npp(ib)
               ml = cache%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (cache%npp(ord(k1 + 1)) /= mp .or. cache%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(mp, ml*nv, ml, cnt, lda=mp, ldb=ml, ldc=mp, sa=int(mp, int64)*ml, &
                                              sb=int(ml, int64)*ml*nv, sc=int(mp, int64)*ml*nv)
                  call la%gemm_batched(gemm_shape, chi(c_off_local(ib) + 1), dloc(pr_off(ib)*nv8 + 1), &
                                       xt(c_off_local(ib)*nv8 + 1))
               end if
               k0 = k1 + 1
            end do
            call xc_fxc_apply_points_vb(np, nv, p0, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off_local, &
                                        cache%npp, cache%nlp, xg%nbatch, nchi, chi, gchi, xt, cache%coefp, zt)
            k0 = 1
            do while (k0 <= nb)
               ib = ord(k0)
               mp = cache%npp(ib)
               ml = cache%nlp(ib)
               k1 = k0
               do while (k1 < nb)
                  if (cache%npp(ord(k1 + 1)) /= mp .or. cache%nlp(ord(k1 + 1)) /= ml) exit
                  k1 = k1 + 1
               end do
               cnt = k1 - k0 + 1
               if (ml > 0) then
                  gemm_shape = trc_gemm_batch(ml, ml*nv, mp, cnt, lda=mp, ldb=mp, ldc=ml, sa=int(mp, int64)*ml, &
                                              sb=int(mp, int64)*ml*nv, sc=int(ml, int64)*ml*nv, transa="T")
                  call la%gemm_batched(gemm_shape, chi(c_off_local(ib) + 1), zt(c_off_local(ib)*nv8 + 1), &
                                       vloc(pr_off(ib)*nv8 + 1))
               end if
               k0 = k1 + 1
            end do
            call xc_resp_scatter_vb(npairs, nb, nv, v0, nvec, ord, pb_off, nao, v_resp, xg%b_aooff, &
                                    size(xg%b_ao), xg%b_ao, cache%nlp, xg%nbatch, vloc)
            !$acc exit data delete(chi, gchi, xt, zt, dloc, vloc, c_off_local, ord, pb_off, wk_off)
            deallocate (chi, gchi, xt, zt, dloc, vloc, c_off_local, ord, pb_off, wk_off)
            b0 = b1 + 1
         end do
         if (opts%symmetrize) then
            !$acc exit data delete(dsym)
            deallocate (dsym)
         end if
      end do
      if (.not. opts%lent) then
         !$acc update self(v_resp)
      end if
      !$acc end data
      deallocate (pr_off, sord)
   end subroutine fxc_apply_core

   subroutine fxc_zero_resp(lent, nao, nvec, v_resp)
      !! v_resp := 0: on the host, or for a `lent` (device-resident) result on
      !! the device, one density at a time.
      logical, intent(in) :: lent
      integer, intent(in) :: nao, nvec
      real(dp), intent(out) :: v_resp(nao, nao, nvec)
      integer :: k
      if (.not. lent) then
         v_resp = 0.0_dp
         return
      end if
      do k = 1, nvec
         call fxc_zero_square(nao, v_resp(:, :, k))
      end do
   end subroutine fxc_zero_resp

   subroutine fxc_zero_square(n, a)
      integer, intent(in) :: n
      real(dp), intent(out) :: a(n, n)
      integer :: i, j
      do concurrent(j=1:n, i=1:n)
         a(i, j) = 0.0_dp
      end do
   end subroutine fxc_zero_square

   subroutine fxc_cache_release(this)
      class(trc_xc_fxc_cache_t), intent(inout) :: this
      if (this%mapped) then
         if (this%nres_chi > 0) then
            !$acc exit data delete(this%chi, this%gchi)
         end if
         !$acc exit data delete(this%npp, this%nlp, this%c_off, this%coefp, this%rpt)
      end if
      if (allocated(this%npp)) deallocate (this%npp)
      if (allocated(this%nlp)) deallocate (this%nlp)
      if (allocated(this%c_off)) deallocate (this%c_off)
      if (allocated(this%chi)) deallocate (this%chi)
      if (allocated(this%gchi)) deallocate (this%gchi)
      if (allocated(this%coefp)) deallocate (this%coefp)
      if (allocated(this%rpt)) deallocate (this%rpt)
      if (allocated(this%rpt_off)) deallocate (this%rpt_off)
      this%ready = .false.
      this%mapped = .false.
      this%nbatch = 0
      this%nres = 0
      this%nres_chi = 0
   end subroutine fxc_cache_release

   subroutine xc_zero_resident(nchi, chi, gchi)
      !! The resident chi/grad-chi tiles' one-time zero, so that an
      !! overflow (never-resident) column's padding reads zero the one
      !! time a collocated resident neighbour's GEMM run folds it in.
      integer(int64), intent(in) :: nchi
      real(dp), intent(out) :: chi(nchi), gchi(nchi, 3)
      integer(int64) :: i
      integer :: x
      do concurrent(i=1:nchi)
         chi(i) = 0.0_dp
      end do
      do concurrent(i=1:nchi, x=1:3)
         gchi(i, x) = 0.0_dp
      end do
   end subroutine xc_zero_resident

   subroutine xc_zero_grad_only(nchi, chi)
      !! chi's padding only (an overflow chunk's own gchi is written in
      !! full by xc_collocate_body's padded columns too -- see
      !! xc_collocate_body: only chi needs a pre-zero before collocate for
      !! this cache's own setup pass, which never reads gchi's padding).
      integer(int64), intent(in) :: nchi
      real(dp), intent(out) :: chi(nchi)
      integer(int64) :: i
      do concurrent(i=1:nchi)
         chi(i) = 0.0_dp
      end do
   end subroutine xc_zero_grad_only

   subroutine xc_zero_zt(n, zt)
      !! zt's padding only, every apply call: unlike chi (resident, zeroed
      !! once at setup) zt is rebuilt from the trial densities every time.
      !! `zt` is the whole (nchi, nv) tile seen as one run of n = nchi*nv.
      integer(int64), intent(in) :: n
      real(dp), intent(out) :: zt(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         zt(i) = 0.0_dp
      end do
   end subroutine xc_zero_zt

   pure subroutine xc_fxc_setup_point_body(gg, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                           nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! coefp(gg, :) := grad rho(1:3), vsigma, v2rho2, v2rhosigma,
      !! v2sigma2 at the ground state, from xt = chi D (D the reference
      !! density) -- the "ground" half of trc_xc_fxc_rks's own
      !! xc_resp_point_body, split out so it runs once per cache instead
      !! of once per CG iteration.
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NCOEF)

      integer :: ib, nloc, ld, off, u, i
      real(dp) :: x, sigma, vsigma, v2rho2, v2rhosigma, v2sigma2, rho
      real(dp) :: grho(3)

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      grho = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         rho = rho + x*chi(i)
         grho(1) = grho(1) + 2.0_dp*x*gchi(i, 1)
         grho(2) = grho(2) + 2.0_dp*x*gchi(i, 2)
         grho(3) = grho(3) + 2.0_dp*x*gchi(i, 3)
      end do
      sigma = grho(1)**2 + grho(2)**2 + grho(3)**2
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vsigma, v2rho2, v2rhosigma, v2sigma2)
      coefp(gg, 1) = grho(1)
      coefp(gg, 2) = grho(2)
      coefp(gg, 3) = grho(3)
      coefp(gg, 4) = vsigma
      coefp(gg, 5) = v2rho2
      coefp(gg, 6) = v2rhosigma
      coefp(gg, XC_FXC_NCOEF) = v2sigma2
   end subroutine xc_fxc_setup_point_body

   subroutine xc_fxc_setup_points(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                  nk, kid, coef, nchi, chi, gchi, xt, coefp)
      integer, intent(in) :: np, p0, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NCOEF)
      integer :: g

      do concurrent(g=1:np)
         call xc_fxc_setup_point_body(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                      nk, kid, coef, nchi, chi, gchi, xt, coefp)
      end do
   end subroutine xc_fxc_setup_points

   subroutine xc_fxc_setup_listed(nq, q0, npts, nlist, plist, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                  nk, kid, coef, nchi, chi, gchi, xt, coefp)
      !! xc_fxc_setup_points over the points plist(q0 + 1 : q0 + nq) instead of
      !! a contiguous range: one launch for any set of batches, however their
      !! points are scattered in the grid's order.
      integer, intent(in) :: nq, q0, npts, nlist, nbatch, nk
      integer, intent(in) :: plist(nlist)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1)
      real(dp), intent(inout) :: coefp(npts, XC_FXC_NCOEF)
      integer :: q

      do concurrent(q=1:nq)
         call xc_fxc_setup_point_body(plist(q0 + q), npts, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                      nk, kid, coef, nchi, chi, gchi, xt, coefp)
      end do
   end subroutine xc_fxc_setup_listed

   pure subroutine xc_fxc_apply_point_body_vb(gg, nv, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, nbatch, &
                                              nchi, chi, gchi, xt, coefp, zt)
      !! zt(:, 1:nv) at point gg from the trial densities' xt = chi D_k and the ground state's coefp
      !! (fxc_cache_setup) -- the "trial" half of trc_xc_fxc_rks's xc_resp_point_body, once per trial density k; the
      !! point's kernel coefficients are read once, one thread per point. Layout of `fxc_apply_core`: batch ib's block of xt and
      !! zt starts at c_off(ib) nv and holds (point, function, vector) with the point fastest, so the vector k of
      !! function u at this point is element (u - 1) npp + (k - 1) npp nlp of the block (one GEMM per batch serves
      !! every vector).
      !$acc routine seq
      integer, intent(in) :: gg, nv, npts, nbatch
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), nlp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi*nv)
      real(dp), intent(in) :: coefp(npts, XC_FXC_NCOEF)
      real(dp), intent(inout) :: zt(nchi*nv)

      integer :: ib, nloc, ld, off, u, k
      integer(int64) :: i, j, kstride, base
      real(dp) :: wg, xu, dsig_u, vsigma, v2rho2, v2rhosigma, v2sigma2, rho_u, zg_r
      real(dp) :: grho(3), grho_u(3), zv_r(3)

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      kstride = int(ld, int64)*nlp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      base = int(c_off(ib), int64)*nv + (gg - b_off(ib))
      wg = w(gg)
      grho(1) = coefp(gg, 1)
      grho(2) = coefp(gg, 2)
      grho(3) = coefp(gg, 3)
      vsigma = coefp(gg, 4)
      v2rho2 = coefp(gg, 5)
      v2rhosigma = coefp(gg, 6)
      v2sigma2 = coefp(gg, XC_FXC_NCOEF)
      do k = 1, nv
         rho_u = 0.0_dp
         grho_u = 0.0_dp
         do u = 1, nloc
            i = off + int(u - 1, int64)*ld
            j = base + int(u - 1, int64)*ld + int(k - 1, int64)*kstride + 1
            xu = xt(j)
            rho_u = rho_u + xu*chi(i)
            grho_u(1) = grho_u(1) + 2.0_dp*xu*gchi(i, 1)
            grho_u(2) = grho_u(2) + 2.0_dp*xu*gchi(i, 2)
            grho_u(3) = grho_u(3) + 2.0_dp*xu*gchi(i, 3)
         end do
         dsig_u = 2.0_dp*(grho(1)*grho_u(1) + grho(2)*grho_u(2) + grho(3)*grho_u(3))
         zg_r = wg*(v2rho2*rho_u + v2rhosigma*dsig_u)
         zv_r(1) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(1) + wg*2.0_dp*vsigma*grho_u(1)
         zv_r(2) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(2) + wg*2.0_dp*vsigma*grho_u(2)
         zv_r(3) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(3) + wg*2.0_dp*vsigma*grho_u(3)
         do u = 1, nloc
            i = off + int(u - 1, int64)*ld
            j = base + int(u - 1, int64)*ld + int(k - 1, int64)*kstride + 1
            zt(j) = 0.5_dp*zg_r*chi(i) + zv_r(1)*gchi(i, 1) + zv_r(2)*gchi(i, 2) + zv_r(3)*gchi(i, 3)
         end do
      end do
   end subroutine xc_fxc_apply_point_body_vb

   subroutine xc_fxc_apply_points_vb(np, nv, p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, nbatch, &
                                     nchi, chi, gchi, xt, coefp, zt)
      !! The points p0 .. p0 + np - 1 through `xc_fxc_apply_point_body_vb`: one launch for an overflow chunk.
      integer, intent(in) :: np, nv, p0, npts, nbatch
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), nlp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi*nv)
      real(dp), intent(in) :: coefp(npts, XC_FXC_NCOEF)
      real(dp), intent(inout) :: zt(nchi*nv)
      integer :: g

      do concurrent(g=1:np)
         call xc_fxc_apply_point_body_vb(p0 + g - 1, nv, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, nbatch, &
                                         nchi, chi, gchi, xt, coefp, zt)
      end do
   end subroutine xc_fxc_apply_points_vb

   subroutine xc_fxc_apply_listed_vb(nq, nv, q0, npts, nlist, plist, w, batch_of, b_off, b_aooff, c_off, npp, nlp, &
                                     nbatch, nchi, chi, gchi, xt, coefp, zt)
      !! The points plist(q0 + 1 : q0 + nq) through `xc_fxc_apply_point_body_vb`: one launch for a whole chunk of batches;
      !! each point writes only its own rows of zt.
      integer, intent(in) :: nq, nv, q0, npts, nlist, nbatch
      integer, intent(in) :: plist(nlist)
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), nlp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi*nv)
      real(dp), intent(in) :: coefp(npts, XC_FXC_NCOEF)
      real(dp), intent(inout) :: zt(nchi*nv)
      integer :: q

      do concurrent(q=1:nq)
         call xc_fxc_apply_point_body_vb(plist(q0 + q), nv, npts, w, batch_of, b_off, b_aooff, c_off, npp, nlp, &
                                         nbatch, nchi, chi, gchi, xt, coefp, zt)
      end do
   end subroutine xc_fxc_apply_listed_vb

   subroutine xc_gather_vb(npairs, nb, ord, pb_off, nv, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, dloc)
      !! `xc_gather` for nv densities into the vector-inside layout of `fxc_apply_core`: batch kb's block starts at
      !! pb_off(kb) nv and holds (u, v, vector) with u fastest, padding written as zero. One thread per
      !! (batch, u, v), looping over the vectors.
      integer, intent(in) :: npairs, nb, nv, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nv)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(out) :: dloc(max(npairs, 1)*int(nv, int64))
      integer :: t

      do concurrent(t=1:npairs)
         call xc_gather_vb_body(TRC_DC_INDEX(t), nb, ord, pb_off, nv, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, &
                                npairs, dloc)
      end do
   end subroutine xc_gather_vb

   pure subroutine xc_gather_vb_body(t, nb, ord, pb_off, nv, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, npairs, dloc)
      !$acc routine seq
      integer, intent(in) :: t, nb, nv, nao, nbao, nbatch, npairs
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nv)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(inout) :: dloc(npairs*int(nv, int64))
      integer :: k, ib, tt, nloc, ld, u, v, s
      integer(int64) :: at

      call pair_batch(t, nb, pb_off, k, tt)
      ib = ord(k)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      at = int(pb_off(k), int64)*nv + tt + 1
      do s = 1, nv
         if (u > nloc .or. v > nloc) then
            dloc(at + int(s - 1, int64)*ld*ld) = 0.0_dp
         else
            dloc(at + int(s - 1, int64)*ld*ld) = dmat(b_ao(b_aooff(ib) + u - 1), b_ao(b_aooff(ib) + v - 1), s)
         end if
      end do
   end subroutine xc_gather_vb_body

   subroutine xc_resp_scatter_vb(npairs, nb, nv, v0, nvec, ord, pb_off, nao, vxc, b_aooff, nbao, b_ao, nlp, &
                                 nbatch, vloc)
      !! `xc_resp_scatter_many` over the vector-inside layout (`xc_gather_vb`): vxc(u, v, v0 + k - 1) += vloc(u, v, k) +
      !! vloc(v, u, k) for each of the nv pair tiles.
      integer, intent(in) :: npairs, nb, nv, v0, nvec, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(inout) :: vxc(nao, nao, nvec)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(max(npairs, 1)*int(nv, int64))
      integer(int64) :: tk
      integer :: t, k, au, av
      real(dp) :: acc_a

      if (npairs < 1) return
#ifdef TRC_DEVICE
      do concurrent(tk=1:int(npairs, int64)*nv) local(t, k, au, av, acc_a)
         t = int(mod(tk - 1_int64, int(npairs, int64))) + 1
         k = int((tk - 1_int64)/npairs) + 1
         call xc_resp_scatter_vb_body(TRC_DC_INDEX(t), TRC_DC_INDEX(k), nb, ord, pb_off, b_aooff, nbao, b_ao, &
                                      nlp, nbatch, npairs, nv, vloc, au, av, acc_a)
         if (au > 0) then
            !$acc atomic update
            vxc(au, av, v0 + k - 1) = vxc(au, av, v0 + k - 1) + acc_a
         end if
      end do
#else
      do tk = 1, int(npairs, int64)*nv
         t = int(mod(tk - 1_int64, int(npairs, int64))) + 1
         k = int((tk - 1_int64)/npairs) + 1
         call xc_resp_scatter_vb_body(t, k, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, nv, &
                                      vloc, au, av, acc_a)
         if (au > 0) vxc(au, av, v0 + k - 1) = vxc(au, av, v0 + k - 1) + acc_a
      end do
#endif
   end subroutine xc_resp_scatter_vb

   pure subroutine xc_resp_scatter_vb_body(t, k, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, nv, &
                                           vloc, au, av, acc_a)
      !$acc routine seq
      integer, intent(in) :: t, k, nb, nbao, nbatch, npairs, nv
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(npairs*int(nv, int64))
      integer, intent(out) :: au, av
      real(dp), intent(out) :: acc_a
      integer :: kb, ib, tt, nloc, ld, u, v
      integer(int64) :: at, tvu

      call pair_batch(t, nb, pb_off, kb, tt)
      ib = ord(kb)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      acc_a = 0.0_dp
      au = 0
      av = 0
      if (u > nloc .or. v > nloc) return
      at = int(pb_off(kb), int64)*nv + int(k - 1, int64)*ld*ld
      tvu = at + (u - 1)*ld + v
      acc_a = vloc(at + tt + 1) + vloc(tvu)
      au = b_ao(b_aooff(ib) + u - 1)
      av = b_ao(b_aooff(ib) + v - 1)
   end subroutine xc_resp_scatter_vb_body

   subroutine xc_symmetrize(nao, nvec, v0, nv, dmats, nd, d0, dsym)
      !! dsym(:, :, d0 + k - 1) := (D + D^T)/2 of dmats(:, :, v0 + k - 1), k = 1..nv.
      !! One thread per output element; for an exactly symmetric D the two
      !! halves are the same double, so the result is D bit for bit.
      integer, intent(in) :: nao, nvec, v0, nv, nd, d0
      real(dp), intent(in) :: dmats(nao, nao, nvec)
      real(dp), intent(inout) :: dsym(nao, nao, nd)
      integer(int64) :: t, nn
      integer :: i, j, k

      nn = int(nao, int64)*int(nao, int64)
      do concurrent(t=1:nn*int(nv, int64)) local(i, j, k)
         k = int((t - 1_int64)/nn) + 1
         j = int(mod(t - 1_int64, nn))/nao + 1
         i = mod(int(mod(t - 1_int64, nn)), nao) + 1
         dsym(i, j, d0 + k - 1) = 0.5_dp*(dmats(i, j, v0 + k - 1) + dmats(j, i, v0 + k - 1))
      end do
   end subroutine xc_symmetrize

   subroutine xc_resp_scatter_many(npairs, nb, nv, v0, nvec, ord, pb_off, nao, vxc, b_aooff, nbao, b_ao, nlp, &
                                   nbatch, vloc)
      !! xc_resp_scatter's twin for nv densities at once: vxc(u, v, v0 + k - 1)
      !! += vloc(u, v, k) + vloc(v, u, k) for each of the nv pair tiles.
      integer, intent(in) :: npairs, nb, nv, v0, nvec, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(inout) :: vxc(nao, nao, nvec)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(max(npairs, 1), nv)
      integer(int64) :: tk
      integer :: t, k, au, av
      real(dp) :: acc_a

      if (npairs < 1) return
#ifdef TRC_DEVICE
      do concurrent(tk=1:int(npairs, int64)*nv) local(t, k, au, av, acc_a)
         t = int(mod(tk - 1_int64, int(npairs, int64))) + 1
         k = int((tk - 1_int64)/npairs) + 1
         call xc_resp_scatter_many_body(TRC_DC_INDEX(t), TRC_DC_INDEX(k), nb, ord, pb_off, b_aooff, nbao, b_ao, &
                                        nlp, nbatch, npairs, nv, vloc, au, av, acc_a)
         if (au > 0) then
            !$acc atomic update
            vxc(au, av, v0 + k - 1) = vxc(au, av, v0 + k - 1) + acc_a
         end if
      end do
#else
      do tk = 1, int(npairs, int64)*nv
         t = int(mod(tk - 1_int64, int(npairs, int64))) + 1
         k = int((tk - 1_int64)/npairs) + 1
         call xc_resp_scatter_many_body(t, k, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, nv, &
                                        vloc, au, av, acc_a)
         if (au > 0) vxc(au, av, v0 + k - 1) = vxc(au, av, v0 + k - 1) + acc_a
      end do
#endif
   end subroutine xc_resp_scatter_many

   pure subroutine xc_resp_scatter_many_body(t, k, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, nv, &
                                             vloc, au, av, acc_a)
      !$acc routine seq
      integer, intent(in) :: t, k, nb, nbao, nbatch, npairs, nv
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(npairs, nv)
      integer, intent(out) :: au, av
      real(dp), intent(out) :: acc_a
      integer :: kb, ib, tt, nloc, ld, u, v, tvu

      call pair_batch(t, nb, pb_off, kb, tt)
      ib = ord(kb)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      acc_a = 0.0_dp
      au = 0
      av = 0
      if (u > nloc .or. v > nloc) return
      tvu = pb_off(kb) + (u - 1)*ld + v
      acc_a = vloc(t, k) + vloc(tvu, k)
      au = b_ao(b_aooff(ib) + u - 1)
      av = b_ao(b_aooff(ib) + v - 1)
   end subroutine xc_resp_scatter_many_body

   pure function trc_xc_response_refuse_reason(func, caller) result(msg)
      !! Why a response built on the functional's second or third
      !! derivatives (trc_cpks, trc_xc_kxc_rks_apply) cannot run `func`, or
      !! an empty string if it can: an unavailable functional, a
      !! range-separated hybrid, a meta-GGA or VV10. `caller` prefixes the
      !! message.
      type(trc_xc_functional_t), intent(in) :: func
      character(len=*), intent(in) :: caller
      character(len=256) :: msg
      msg = ""
      if (len_trim(func%missing) > 0) then
         msg = caller//": functional '"//trim(func%name)//"' is not available: "//trim(func%missing)
      else if (func%omega /= 0.0_dp .or. func%exx_lr /= 0.0_dp) then
         msg = caller//": range-separated hybrids are refused -- the response needs a second, " &
               //"short-range-screened exchange term ('"//trim(func%name)//"') that is not built"
      else if (func%family == XC_FAMILY_MGGA) then
         msg = caller//": meta-GGA ('"//trim(func%name)//"') has no response term here -- " &
               //"its higher derivatives (tau included) are not translated"
      else if (func%nlc_b /= 0.0_dp .or. func%nlc_c /= 0.0_dp) then
         msg = caller//": VV10 nonlocal correlation ('"//trim(func%name)//"') has no response " &
               //"term here -- its higher derivatives are not implemented"
      end if
   end function trc_xc_response_refuse_reason

   pure function trc_xc_kxc_refuse_reason(func) result(msg)
      !! trc_xc_response_refuse_reason for trc_xc_kxc_rks_apply.
      type(trc_xc_functional_t), intent(in) :: func
      character(len=256) :: msg
      msg = trc_xc_response_refuse_reason(func, "trc_xc_kxc")
   end function trc_xc_kxc_refuse_reason

   recursive subroutine trc_xc_kxc_rks_apply(b, xg, func, dmats, v_kxc, err, budget, la)
      !!
      !! The third functional derivative of E_xc contracted with two
      !! densities, restricted LDA/GGA, for `nvec` pairs at once:
      !! v_kxc(:,:,k)_uv = d/dt f_xc[D + t B_k](A_k)_uv at t = 0, so that
      !! Tr(C v_kxc(:,:,k)) = E_xc'''[A_k, B_k, C] for every symmetric C.
      !! This is the g_xc term of the TDDFT gradient's right-hand side
      !! (Furche and Ahlrichs 2002), with A_k, B_k the (X+Y) AO densities
      !! of root k.
      !!
      !! HOW: ExchCXX has no third derivatives, so the derivative along B
      !! is a central difference, point by point, of the ANALYTIC response
      !! trc_xc_fxc_rks forms (xc_kxc_zterms repeats its per-point formula,
      !! xc_resp_point_body's, rather than sharing it, so the fxc results
      !! stay bit for bit what they were): v = chi^T Z + transpose with Z
      !! built from
      !! f_xc[rho + t rho_B, grad rho + t grad rho_B] applied to
      !! (rho_A, grad rho_A). The step t is chosen per point so the
      !! largest relative change of rho or of |grad rho| is XC_KXC_STEP
      !! (its comment has the measured error). A point with rho at or
      !! under XC_KXC_RHO_MIN contributes zero: no per-point screen at
      !! XC_RHO_TOL, as in trc_xc_fxc_rks (xc_resp_point_body), whose
      !! kernels clamp at the same ~1e-32; a 1e-12 cut moved the B3LYP
      !! deviation from pyscf by 1.5e-9 relative.
      !! No density screen on the batch level, for the reason
      !! trc_xc_fxc_rks gives.
      !!
      !! `dmats(:, :, 1:2*nvec+1)` packs the densities: slice 1 is the
      !! ground-state density D, slices 2..nvec+1 the A_k and slices
      !! nvec+2..2*nvec+1 the B_k, with nvec = size(v_kxc, 3). Each is
      !! symmetrised on entry (xc_symmetrize, as
      !! trc_xc_fxc_rks_apply_many does), so a caller may pass an
      !! unsymmetrised matrix. A `dmats` of any other depth is refused in
      !! `err`. `budget` (doubles) caps the chunk; <= 0 or absent is the
      !! default cap, as in trc_xc_fxc_rks_apply_many. Same device contract
      !! as trc_xc_fxc_rks: `dmats` already resident or copied in; `v_kxc`
      !! is written in full. The ground-state gather and collocation are
      !! redone per call (the gradient calls this once per set of roots)
      !! and trc_xc_fxc_cache_t is not used: its coefp holds f_xc's
      !! derivatives AT the ground density, but the difference needs them
      !! at rho +- t rho_B, and it keeps no rho, so only the resident
      !! chi/grad-chi would be shared, at the price of a second
      !! resident/overflow pipeline. A CG solve is what the cache pays off
      !! across; this is called once.
      !! `err` carries trc_xc_kxc_refuse_reason when it is non-empty and
      !! `v_kxc` is then left zero.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmats(:, :, :)
      real(dp), intent(out) :: v_kxc(:, :, :)
      type(error_t), intent(out) :: err
      integer(int64), intent(in), optional :: budget
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer :: nao, ns, nvec
      integer(int64) :: need, nchi, cap
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, nb, k0, k1, cnt, mp, ml, s, kv
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:)
      integer :: nwork
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), zt(:, :), dloc(:, :), vloc(:, :), dpack(:, :, :)
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)
      character(len=256) :: why

      v_kxc = 0.0_dp
      why = trc_xc_kxc_refuse_reason(func)
      if (len_trim(why) > 0) then
         call err%set(ERROR_VALIDATION, trim(why))
         return
      end if
      nao = b%nao
      nvec = size(v_kxc, 3)
      if (size(v_kxc, 1) /= nao .or. size(v_kxc, 2) /= nao .or. size(dmats, 1) /= nao .or. size(dmats, 2) /= nao &
          .or. size(dmats, 3) /= 1 + 2*nvec) then
         call err%set(ERROR_VALIDATION, "trc_xc_kxc_rks_apply: dmats must be (nao, nao, 1 + 2 nvec) and v_kxc (nao, nao, nvec)")
         return
      end if
      kid = func%kid
      coef = func%coef
      if (xg%npts == 0 .or. nvec < 1) return
      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_kxc_rks_apply(b, xg, func, dmats, v_kxc, err, budget, la_local)
            call la_local%release()
         end block
         return
      end if
      ns = 1 + 2*nvec
      cap = XC_BUDGET
      if (present(budget)) then
         if (budget > 0) cap = budget
      end if
      ! trc_xc_fxc_rks sizes its chunk for 7 tiles (chi, three gradients,
      ! two X, one Z); this holds 4 + ns + nvec.
      cap = max((cap*7_int64)/int(4 + ns + nvec, int64), 1_int64)

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch))
      allocate (dpack(nao, nao, ns))

      !$acc data copyin(dmats, kid, coef) copy(v_kxc) create(npp, nlp, dpack)
      !$acc update device(v_kxc)
      ! Slot 1 = sym(D), 2..nvec+1 = sym(A_k), nvec+2..2 nvec+1 = sym(B_k).
      call xc_symmetrize(nao, ns, 1, ns, dmats, ns, 1, dpack)
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc update device(npp, nlp)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > cap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k0 = 1, nb
            ord(k0) = b0 + k0 - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k0 = 1, nb
            ib = ord(k0)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k0 + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k0 + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, ns), zt(nchi, nvec))
         allocate (dloc(max(npairs, 1), ns), vloc(max(npairs, 1), nvec))
         !$acc enter data create(chi, gchi, xt, zt, dloc, vloc) copyin(c_off, pr_off, ord, pb_off, wk_off)

         call xc_zero(nchi, nvec, chi, zt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, ns, nao, dpack, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, ns
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_kxc_points(np, p0, xg%npts, xg%w, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, &
                            xg%nbatch, func%nk, kid, coef, nvec, nchi, chi, gchi, xt, zt)

         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(ml, ml, mp, cnt, transa="T")
               do kv = 1, nvec
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), zt(c_off(ib) + 1, kv), vloc(pr_off(ib) + 1, kv))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_resp_scatter_many(npairs, nb, nvec, 1, nvec, ord, pb_off, nao, v_kxc, xg%b_aooff, size(xg%b_ao), &
                                   xg%b_ao, nlp, xg%nbatch, vloc)

         !$acc exit data delete(chi, gchi, xt, zt, dloc, vloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, zt, dloc, vloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc end data
   end subroutine trc_xc_kxc_rks_apply

   subroutine xc_kxc_points(np, p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                            nk, kid, coef, nvec, nchi, chi, gchi, xt, zt)
      !! One thread per point: xc_kxc_point_body.
      integer, intent(in) :: np, p0, npts, nbatch, nk, nvec
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1 + 2*nvec)
      real(dp), intent(inout) :: zt(nchi, nvec)
      integer :: g

      do concurrent(g=1:np)
         call xc_kxc_point_body(p0 + g - 1, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                nk, kid, coef, nvec, nchi, chi, gchi, xt, zt)
      end do
   end subroutine xc_kxc_points

   pure subroutine xc_kxc_zterms(nk, kid, coef, rho, grho, rho_u, grho_u, zg, zv)
      !! trc_xc_fxc_rks's per-point response, unweighted: the trial density
      !! (rho_u, grho_u) through f_xc at (rho, grho). Tr(C V) = sum_g w
      !! (zg rho_C + zv . grad rho_C), the formula in xc_resp_point_body.
      !$acc routine seq
      integer, intent(in) :: nk
      integer, intent(in) :: kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      real(dp), intent(in) :: rho, rho_u
      real(dp), intent(in) :: grho(3), grho_u(3)
      real(dp), intent(out) :: zg
      real(dp), intent(out) :: zv(3)
      real(dp) :: sigma, dsig_u, vsigma, v2rho2, v2rhosigma, v2sigma2, fac

      sigma = grho(1)**2 + grho(2)**2 + grho(3)**2
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vsigma, v2rho2, v2rhosigma, v2sigma2)
      dsig_u = 2.0_dp*(grho(1)*grho_u(1) + grho(2)*grho_u(2) + grho(3)*grho_u(3))
      zg = v2rho2*rho_u + v2rhosigma*dsig_u
      fac = 2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)
      zv(1) = fac*grho(1) + 2.0_dp*vsigma*grho_u(1)
      zv(2) = fac*grho(2) + 2.0_dp*vsigma*grho_u(2)
      zv(3) = fac*grho(3) + 2.0_dp*vsigma*grho_u(3)
   end subroutine xc_kxc_zterms

   pure subroutine xc_kxc_point_body(gg, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                     nk, kid, coef, nvec, nchi, chi, gchi, xt, zt)
      !! Point gg of trc_xc_kxc_rks_apply: the ground state's rho, grad rho
      !! from slot 1 of X, then for each pair k the central difference of
      !! xc_kxc_zterms along (rho_B, grad rho_B) with (rho_A, grad rho_A)
      !! fixed, written as the response tile zt(:, k) (same layout and the
      !! 0.5 on the rho part as xc_resp_point_body).
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk, nvec
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1 + 2*nvec)
      real(dp), intent(inout) :: zt(nchi, nvec)

      integer :: ib, nloc, ld, off, u, i, k
      real(dp) :: wg, x, xa, xb, sigma, rho, rho_a, rho_b, rel, t, gscale, zg_p, zg_m, dzg
      real(dp) :: grho(3), grho_a(3), grho_b(3), gp(3), gm(3), zv_p(3), zv_m(3), dzv(3)
      logical :: live

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      wg = w(gg)
      rho = 0.0_dp
      grho = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         rho = rho + x*chi(i)
         grho(1) = grho(1) + 2.0_dp*x*gchi(i, 1)
         grho(2) = grho(2) + 2.0_dp*x*gchi(i, 2)
         grho(3) = grho(3) + 2.0_dp*x*gchi(i, 3)
      end do
      sigma = grho(1)**2 + grho(2)**2 + grho(3)**2
      live = rho > XC_KXC_RHO_MIN
      gscale = sqrt(sigma)
      if (live) gscale = gscale + rho**(4.0_dp/3.0_dp)

      do k = 1, nvec
         rho_a = 0.0_dp
         rho_b = 0.0_dp
         grho_a = 0.0_dp
         grho_b = 0.0_dp
         do u = 1, nloc
            i = off + (u - 1)*ld
            xa = xt(i, 1 + k)
            xb = xt(i, 1 + nvec + k)
            rho_a = rho_a + xa*chi(i)
            rho_b = rho_b + xb*chi(i)
            grho_a(1) = grho_a(1) + 2.0_dp*xa*gchi(i, 1)
            grho_a(2) = grho_a(2) + 2.0_dp*xa*gchi(i, 2)
            grho_a(3) = grho_a(3) + 2.0_dp*xa*gchi(i, 3)
            grho_b(1) = grho_b(1) + 2.0_dp*xb*gchi(i, 1)
            grho_b(2) = grho_b(2) + 2.0_dp*xb*gchi(i, 2)
            grho_b(3) = grho_b(3) + 2.0_dp*xb*gchi(i, 3)
         end do
         dzg = 0.0_dp
         dzv = 0.0_dp
         if (live) then
            ! The step is relative to the local density and gradient (so the
            ! perturbed rho stays positive and sigma changes by a bounded
            ! fraction), not to B's absolute size.
            rel = max(abs(rho_b)/rho, sqrt(grho_b(1)**2 + grho_b(2)**2 + grho_b(3)**2)/gscale)
            if (rel > 0.0_dp) then
               t = min(XC_KXC_STEP/rel, XC_KXC_TMAX)
               gp = grho + t*grho_b
               gm = grho - t*grho_b
               call xc_kxc_zterms(nk, kid, coef, rho + t*rho_b, gp, rho_a, grho_a, zg_p, zv_p)
               call xc_kxc_zterms(nk, kid, coef, rho - t*rho_b, gm, rho_a, grho_a, zg_m, zv_m)
               dzg = (zg_p - zg_m)/(2.0_dp*t)
               dzv = (zv_p - zv_m)/(2.0_dp*t)
            end if
         end if
         do u = 1, nloc
            i = off + (u - 1)*ld
            zt(i, k) = wg*(0.5_dp*dzg*chi(i) + dzv(1)*gchi(i, 1) + dzv(2)*gchi(i, 2) + dzv(3)*gchi(i, 3))
         end do
      end do
   end subroutine xc_kxc_point_body

   recursive subroutine trc_xc_kernel_points_rks(b, xg, func, dmat, pmat, active, pts, la)
      !!
      !! trc_xc_kernel_points_t at every point of `xg` for the reference density
      !! `dmat` and a second, symmetric density `pmat` (a relaxed correlation
      !! density: indefinite, traceless), restricted. trc_xc_fxc_rks's front half
      !! -- collocate, gather both densities, X = chi D and chi P by batched GEMM
      !! -- then one thread per point evaluating the functional's first
      !! (xc_eval_point) and second (xc_eval_point_fxc) derivatives at D. Batches
      !! with active(ib) == 0 are left zero: the caller passes the screen the
      !! reference potential was built with, so the points that never carried
      !! V_xc[D] carry nothing here either. Both densities HOST arrays; `b` and
      !! `xg` on the device. `pts` is (re)allocated and mapped here.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dmat(b%nao, b%nao), pmat(b%nao, b%nao)
      integer, intent(in) :: active(xg%nbatch)
      type(trc_xc_kernel_points_t), intent(inout) :: pts
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer(int64) :: need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, k, nb, k0, k1, cnt, mp, ml, nwork, s
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:), act(:)
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), dloc(:, :), dpack(:, :, :)
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_kernel_points_rks(b, xg, func, dmat, pmat, active, pts, la_local)
            call la_local%release()
         end block
         return
      end if
      call pts%release()
      pts%npts = xg%npts
      allocate (pts%coef_d(max(xg%npts, 1)), pts%vec_d(3, max(xg%npts, 1)), pts%vrho(max(xg%npts, 1)), &
                pts%vsigma(max(xg%npts, 1)), pts%grho(3, max(xg%npts, 1)), pts%energy(max(xg%npts, 1)))
      pts%coef_d = 0.0_dp
      pts%vec_d = 0.0_dp
      pts%vrho = 0.0_dp
      pts%vsigma = 0.0_dp
      pts%grho = 0.0_dp
      pts%energy = 0.0_dp
      !$acc enter data copyin(pts%coef_d, pts%vec_d, pts%vrho, pts%vsigma, pts%grho, pts%energy)
      if (xg%npts == 0) return
      kid = func%kid
      coef = func%coef

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch), act(xg%nbatch), dpack(b%nao, b%nao, 2))
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         act(ib) = active(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc enter data copyin(dmat, pmat, npp, nlp, act, kid, coef) create(dpack)
      call xc_pack2(b%nao, dmat, pmat, dpack)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > XC_BUDGET .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = b0 + k - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))
            wk_off(k + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, 2), dloc(max(npairs, 1), 2))
         !$acc enter data create(chi, gchi, xt, dloc) copyin(c_off, pr_off, ord, pb_off, wk_off)
         ! Padding must be zero, as in xc_drive: it feeds the GEMM.
         call xc_zero(nchi, 1, chi, xt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, 2, b%nao, dpack, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, 2
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_kernel_points(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, act, xg%nbatch, &
                               func%nk, kid, coef, nchi, chi, gchi, xt, pts%coef_d, pts%vec_d, pts%vrho, &
                               pts%vsigma, pts%grho, pts%energy)

         !$acc exit data delete(chi, gchi, xt, dloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc exit data delete(dmat, pmat, npp, nlp, act, kid, coef, dpack)
   end subroutine trc_xc_kernel_points_rks

   subroutine xc_kernel_points_release(this)
      class(trc_xc_kernel_points_t), intent(inout) :: this
      if (allocated(this%coef_d)) then
         !$acc exit data delete(this%coef_d, this%vec_d, this%vrho, this%vsigma, this%grho, this%energy)
         deallocate (this%coef_d, this%vec_d, this%vrho, this%vsigma, this%grho, this%energy)
      end if
      this%npts = 0
   end subroutine xc_kernel_points_release

   subroutine xc_kernel_points(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, kid, &
                               coef, nchi, chi, gchi, xt, coef_d, vec_d, vrho, vsigma, grho, energy)
      !!
      !! The point kernel of trc_xc_kernel_points_rks: one thread per point of
      !! the chunk, reading its row of chi D (xt slot 1) and chi P (slot 2).
      !!
      integer, intent(in) :: np, p0, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: coef_d(npts), vec_d(3, npts), vrho(npts), vsigma(npts), grho(3, npts), &
                                 energy(npts)
      integer :: g

      do concurrent(g=1:np)
         call xc_kernel_point_body(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, &
                                   kid, coef, nchi, chi, gchi, xt, coef_d, vec_d, vrho, vsigma, grho, energy)
      end do
   end subroutine xc_kernel_points

   pure subroutine xc_kernel_point_body(gg, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, kid, &
                                        coef, nchi, chi, gchi, xt, coef_d, vec_d, vrho, vsigma, grho, energy)
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: coef_d(npts), vec_d(3, npts), vrho(npts), vsigma(npts), grho(3, npts), &
                                 energy(npts)
      integer :: ib, nloc, ld, off, u, i, k
      real(dp) :: x, xp, rho, rho_p, sigma, gdotp, eps, vr, vs, vs2, frr, frs, fss
      real(dp) :: gr(3), gp(3)

      ib = batch_of(gg)
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      rho_p = 0.0_dp
      gr = 0.0_dp
      gp = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         xp = xt(i, 2)
         rho = rho + x*chi(i)
         rho_p = rho_p + xp*chi(i)
         do k = 1, 3
            gr(k) = gr(k) + 2.0_dp*x*gchi(i, k)
            gp(k) = gp(k) + 2.0_dp*xp*gchi(i, k)
         end do
      end do
      sigma = gr(1)**2 + gr(2)**2 + gr(3)**2
      gdotp = gr(1)*gp(1) + gr(2)*gp(2) + gr(3)*gp(3)
      call xc_eval_point(nk, kid, coef, rho, sigma, eps, vr, vs)
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vs2, frr, frs, fss)
      coef_d(gg) = frr*rho_p + 2.0_dp*frs*gdotp
      do k = 1, 3
         vec_d(k, gg) = 2.0_dp*frs*rho_p*gr(k) + 4.0_dp*fss*gdotp*gr(k) + 2.0_dp*vs*gp(k)
         grho(k, gg) = gr(k)
      end do
      vrho(gg) = vr
      vsigma(gg) = vs
      energy(gg) = vr*rho_p + 2.0_dp*vs*gdotp
   end subroutine xc_kernel_point_body

   subroutine xc_grad_coef_release(this)
      class(trc_xc_grad_coef_t), intent(inout) :: this
      if (allocated(this%cf)) then
         !$acc exit data delete(this%cf, this%energy)
         deallocate (this%cf, this%energy)
      end if
      this%npts = 0
      this%ncol = 0
   end subroutine xc_grad_coef_release

   recursive subroutine trc_xc_grad_coef_rks(b, xg, func, dpack, pts, la)
      !!
      !! trc_xc_grad_coef_t at every point of `xg`, restricted LDA/GGA, for
      !! the reference density and the columns, each a relaxed density P_I
      !! and a transition density T_I. `dpack` (nao, nao, 1 + 2 ncol) holds the
      !! SYMMETRIC slices D, P_1..P_ncol, T_1..T_ncol, already on the device
      !! (the caller symmetrises: trc_xc_grad_response_many). One sweep of the
      !! grid for all columns: collocate once, X = chi D_s per slot, then one
      !! thread per point writes every column's channels.
      !!
      !! The channels of column I, with f the functional at D, rho_T and
      !! sigma' = 2 grad rho . grad rho_T:
      !!   P : a = v_rho,  b = 2 v_sigma grad rho
      !!   T : (a, b) = trc_xc_kxc_rks_apply's xc_kxc_zterms at (rho_T, grad rho_T),
      !!       the derivative of 1/2 E''[T, T] with respect to the density T
      !!   D : f_rr rho_P + 2 f_rs grad rho . grad rho_P and
      !!       2 f_rs rho_P grad rho + 4 f_ss (grad rho . grad rho_P) grad rho
      !!       + 2 v_sigma grad rho_P  (xc_kernel_point_body, the P term)
      !!       PLUS the derivative of Psi = 1/2 (rho_T zg + grad rho_T . zv) with
      !!       respect to rho and to each component of grad rho: a central
      !!       difference of Psi, whose evaluation is the analytic f_xc
      !!       (XC_KXC_STEP's comment: the same step rule as
      !!       trc_xc_kxc_rks_apply, relative to rho and to |grad rho| +
      !!       rho^(4/3)). Psi is skipped at a point where rho_T and grad rho_T
      !!       vanish and where rho <= XC_KXC_RHO_MIN.
      !! The column's energy is v_rho rho_P + 2 v_sigma grad rho . grad rho_P + Psi.
      !!
      !! Scratch per chunk of batches: chi, grad chi (4 tiles), 1 + 2 ncol
      !! X tiles and as many pair tiles, each tile at most `tcap` doubles.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: dpack(:, :, :)
      !! ncol = (size(dpack, 3) - 1)/2 columns.
      type(trc_xc_grad_coef_t), intent(inout) :: pts
      !! In: `active`, `tcap` and `no_kxc` (this type's comments). Out: `cf`
      !! and `energy`, device-resident, released by `pts%release()`.
      type(trc_linalg_t), intent(inout), optional :: la
      !! GEMM handles; absent, made and released for this call.

      integer(int64) :: need, nchi
      type(trc_gemm_batch_t) :: gemm_shape
      integer :: b0, b1, ib, nloc, npb, np, p0, npairs, k, nb, k0, k1, cnt, mp, ml, nwork, s, ns
      integer, allocatable :: c_off(:), pr_off(:), npp(:), nlp(:), ord(:), pb_off(:), wk_off(:), act(:)
      real(dp), allocatable :: chi(:), gchi(:, :), xt(:, :), dloc(:, :)
      logical :: kxc
      integer :: ncol
      integer(int64) :: tcap
      integer :: kid(XC_MAX_KERNELS)
      real(dp) :: coef(XC_MAX_KERNELS)

      if (.not. present(la)) then
         block
            type(trc_linalg_t) :: la_local
            call la_local%init(1)
            call trc_xc_grad_coef_rks(b, xg, func, dpack, pts, la_local)
            call la_local%release()
         end block
         return
      end if
      ncol = (size(dpack, 3) - 1)/2
      tcap = pts%tcap
      call pts%release()
      pts%npts = xg%npts
      pts%ncol = ncol
      allocate (pts%cf(4, max(xg%npts, 1), 3*ncol), pts%energy(max(xg%npts, 1), ncol))
      pts%cf = 0.0_dp
      pts%energy = 0.0_dp
      !$acc enter data copyin(pts%cf, pts%energy)
      if (xg%npts == 0) return
      kid = func%kid
      coef = func%coef
      ns = 1 + 2*ncol
      kxc = .not. pts%no_kxc

      allocate (c_off(xg%nbatch + 1), pr_off(xg%nbatch + 1))
      allocate (npp(xg%nbatch), nlp(xg%nbatch), act(xg%nbatch))
      do ib = 1, xg%nbatch
         nloc = xg%b_aooff(ib + 1) - xg%b_aooff(ib)
         npb = xg%b_off(ib + 1) - xg%b_off(ib)
         act(ib) = 0
         if (npb > 0 .and. nloc > 0) act(ib) = pts%active(ib)
         npp(ib) = ((npb + XC_NP_PAD - 1)/XC_NP_PAD)*XC_NP_PAD
         nlp(ib) = ((nloc*act(ib) + XC_NL_PAD - 1)/XC_NL_PAD)*XC_NL_PAD
      end do
      !$acc enter data copyin(npp, nlp, act, kid, coef)

      b0 = 1
      do while (b0 <= xg%nbatch)
         need = 0
         b1 = b0 - 1
         do ib = b0, xg%nbatch
            if (need + int(npp(ib), int64)*int(nlp(ib), int64) > tcap .and. ib > b0) exit
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            b1 = ib
         end do
         nchi = max(need, 1_int64)
         p0 = xg%b_off(b0)
         np = xg%b_off(b1 + 1) - p0
         nb = b1 - b0 + 1
         allocate (ord(nb), pb_off(nb + 1), wk_off(nb + 1))
         do k = 1, nb
            ord(k) = b0 + k - 1
         end do
         call xc_sort_by_shape(nb, npp, nlp, ord)
         need = 0
         npairs = 0
         nwork = 0
         pb_off(1) = 0
         wk_off(1) = 0
         do k = 1, nb
            ib = ord(k)
            c_off(ib) = int(need)
            pr_off(ib) = npairs
            need = need + int(npp(ib), int64)*int(nlp(ib), int64)
            npairs = npairs + nlp(ib)*nlp(ib)
            pb_off(k + 1) = npairs
            nwork = nwork + (xg%b_shoff(ib + 1) - xg%b_shoff(ib))*(xg%b_off(ib + 1) - xg%b_off(ib))*act(ib)
            wk_off(k + 1) = nwork
         end do

         allocate (chi(nchi), gchi(nchi, 3), xt(nchi, ns), dloc(max(npairs, 1), ns))
         !$acc enter data create(chi, gchi, xt, dloc) copyin(c_off, pr_off, ord, pb_off, wk_off)
         ! Padding must be zero, as in xc_drive: it feeds the GEMM.
         call xc_zero(nchi, 1, chi, xt)
         call xc_collocate(nwork, nb, ord, wk_off, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           xg%npts, xg%r, xg%b_off, xg%b_shoff, size(xg%b_sh), xg%b_sh, xg%b_shao, &
                           c_off, npp, xg%nbatch, nchi, chi, gchi)
         call xc_gather(npairs, nb, ord, pb_off, ns, b%nao, dpack, xg%b_aooff, size(xg%b_ao), xg%b_ao, &
                        nlp, xg%nbatch, dloc)
         k0 = 1
         do while (k0 <= nb)
            ib = ord(k0)
            mp = npp(ib)
            ml = nlp(ib)
            k1 = k0
            do while (k1 < nb)
               if (npp(ord(k1 + 1)) /= mp .or. nlp(ord(k1 + 1)) /= ml) exit
               k1 = k1 + 1
            end do
            cnt = k1 - k0 + 1
            if (ml > 0) then
               gemm_shape = trc_gemm_batch(mp, ml, ml, cnt)
               do s = 1, ns
                  call la%gemm_batched(gemm_shape, chi(c_off(ib) + 1), dloc(pr_off(ib) + 1, s), xt(c_off(ib) + 1, s))
               end do
            end if
            k0 = k1 + 1
         end do
         call xc_grad_coef_points(np, p0, xg%npts, xg%batch_of, xg%b_off, xg%b_aooff, c_off, npp, act, xg%nbatch, &
                                  func%nk, kid, coef, ncol, kxc, nchi, chi, gchi, xt, pts%cf, pts%energy)

         !$acc exit data delete(chi, gchi, xt, dloc, c_off, pr_off, ord, pb_off, wk_off)
         deallocate (chi, gchi, xt, dloc, ord, pb_off, wk_off)
         b0 = b1 + 1
      end do
      !$acc exit data delete(npp, nlp, act, kid, coef)
   end subroutine trc_xc_grad_coef_rks

   subroutine xc_grad_coef_points(np, p0, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, kid, coef, &
                                  ncol, kxc, nchi, chi, gchi, xt, cf, energy)
      !! One thread per point of the chunk: xc_grad_coef_point_body.
      integer, intent(in) :: np, p0, npts, nbatch, nk, ncol
      logical, intent(in) :: kxc
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1 + 2*ncol)
      real(dp), intent(inout) :: cf(4, npts, 3*ncol), energy(npts, ncol)
      integer :: g

      do concurrent(g=1:np)
         call xc_grad_coef_point_body(p0 + g - 1, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, &
                                      kid, coef, ncol, kxc, nchi, chi, gchi, xt, cf, energy)
      end do
   end subroutine xc_grad_coef_points

   pure subroutine xc_psi(nk, kid, coef, rho, grho, rho_t, grho_t, psi)
      !! Psi = 1/2 (rho_T zg + grad rho_T . zv): the integrand of 1/2 E''[T, T]
      !! at (rho, grad rho), from xc_kxc_zterms (so Tr(T f_xc[T]) = 2 sum w Psi).
      !$acc routine seq
      integer, intent(in) :: nk
      integer, intent(in) :: kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      real(dp), intent(in) :: rho, rho_t
      real(dp), intent(in) :: grho(3), grho_t(3)
      real(dp), intent(out) :: psi
      real(dp) :: zg
      real(dp) :: zv(3)

      call xc_kxc_zterms(nk, kid, coef, rho, grho, rho_t, grho_t, zg, zv)
      psi = 0.5_dp*(rho_t*zg + grho_t(1)*zv(1) + grho_t(2)*zv(2) + grho_t(3)*zv(3))
   end subroutine xc_psi

   pure subroutine xc_grad_coef_point_body(gg, npts, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, nk, kid, &
                                           coef, ncol, kxc, nchi, chi, gchi, xt, cf, energy)
      !! Point gg of trc_xc_grad_coef_rks (its header has the channels).
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk, ncol
      logical, intent(in) :: kxc
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 1 + 2*ncol)
      real(dp), intent(inout) :: cf(4, npts, 3*ncol), energy(npts, ncol)

      integer :: ib, nloc, ld, off, u, i, k, m, cd
      real(dp) :: x, xp, xq, rho, rho_p, rho_t, sigma, gdotp, eps, vr, vs, vs2, frr, frs, fss
      real(dp) :: zg, psi, psi_p, psi_m, gscale, h, hg, da, en, tnorm
      real(dp) :: zv(3)
      real(dp) :: gr(3), gp(3), gtv(3), gs(3), db(3)
      logical :: live

      ib = batch_of(gg)
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      rho = 0.0_dp
      gr = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         rho = rho + x*chi(i)
         gr(1) = gr(1) + 2.0_dp*x*gchi(i, 1)
         gr(2) = gr(2) + 2.0_dp*x*gchi(i, 2)
         gr(3) = gr(3) + 2.0_dp*x*gchi(i, 3)
      end do
      sigma = gr(1)**2 + gr(2)**2 + gr(3)**2
      call xc_eval_point(nk, kid, coef, rho, sigma, eps, vr, vs)
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vs2, frr, frs, fss)
      live = rho > XC_KXC_RHO_MIN
      gscale = sqrt(sigma)
      if (live) gscale = gscale + rho**(4.0_dp/3.0_dp)

      do k = 1, ncol
         rho_p = 0.0_dp
         rho_t = 0.0_dp
         gp = 0.0_dp
         gtv = 0.0_dp
         do u = 1, nloc
            i = off + (u - 1)*ld
            xp = xt(i, 1 + k)
            xq = xt(i, 1 + ncol + k)
            rho_p = rho_p + xp*chi(i)
            rho_t = rho_t + xq*chi(i)
            do m = 1, 3
               gp(m) = gp(m) + 2.0_dp*xp*gchi(i, m)
               gtv(m) = gtv(m) + 2.0_dp*xq*gchi(i, m)
            end do
         end do
         gdotp = gr(1)*gp(1) + gr(2)*gp(2) + gr(3)*gp(3)
         cd = 3*(k - 1) + 1

         ! The P term, xc_kernel_point_body's coefficients.
         da = frr*rho_p + 2.0_dp*frs*gdotp
         do m = 1, 3
            db(m) = 2.0_dp*frs*rho_p*gr(m) + 4.0_dp*fss*gdotp*gr(m) + 2.0_dp*vs*gp(m)
            cf(1 + m, gg, cd + 1) = 2.0_dp*vs*gr(m)
         end do
         cf(1, gg, cd + 1) = vr
         en = vr*rho_p + 2.0_dp*vs*gdotp

         ! The T term: its own channel is f_xc[T], and Psi's derivative with
         ! respect to rho and grad rho (T fixed) goes onto D's.
         call xc_kxc_zterms(nk, kid, coef, rho, gr, rho_t, gtv, zg, zv)
         cf(1, gg, cd + 2) = zg
         cf(2, gg, cd + 2) = zv(1)
         cf(3, gg, cd + 2) = zv(2)
         cf(4, gg, cd + 2) = zv(3)
         psi = 0.5_dp*(rho_t*zg + gtv(1)*zv(1) + gtv(2)*zv(2) + gtv(3)*zv(3))
         en = en + psi
         tnorm = abs(rho_t) + abs(gtv(1)) + abs(gtv(2)) + abs(gtv(3))
         if (kxc .and. live .and. tnorm > 0.0_dp) then
            h = XC_KXC_STEP*rho
            call xc_psi(nk, kid, coef, rho + h, gr, rho_t, gtv, psi_p)
            call xc_psi(nk, kid, coef, rho - h, gr, rho_t, gtv, psi_m)
            da = da + (psi_p - psi_m)/(2.0_dp*h)
            hg = XC_KXC_STEP*gscale
            do m = 1, 3
               gs = gr
               gs(m) = gr(m) + hg
               call xc_psi(nk, kid, coef, rho, gs, rho_t, gtv, psi_p)
               gs(m) = gr(m) - hg
               call xc_psi(nk, kid, coef, rho, gs, rho_t, gtv, psi_m)
               db(m) = db(m) + (psi_p - psi_m)/(2.0_dp*hg)
            end do
         end if
         cf(1, gg, cd) = da
         cf(2, gg, cd) = db(1)
         cf(3, gg, cd) = db(2)
         cf(4, gg, cd) = db(3)
         energy(gg, k) = en
      end do
   end subroutine xc_grad_coef_point_body

   subroutine xc_pack2(nao, a, bb, dpack)
      !! dpack(:,:,1) = a, dpack(:,:,2) = bb -- packs the ground and trial
      !! densities into one array so a single `xc_gather` call (nspin = 2)
      !! fetches both per-batch tiles, rather than two differently-shaped calls.
      integer, intent(in) :: nao
      real(dp), intent(in) :: a(nao, nao), bb(nao, nao)
      real(dp), intent(inout) :: dpack(nao, nao, 2)
      integer :: i, j
      do concurrent(j=1:nao, i=1:nao)
         dpack(i, j, 1) = a(i, j)
         dpack(i, j, 2) = bb(i, j)
      end do
   end subroutine xc_pack2

   subroutine xc_resp_points(np, p0, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                             nk, kid, coef, nchi, chi, gchi, xt, zt)
      !!
      !! Kernel 3 for the response pass: one thread per point, reading the
      !! ground state's row of X (slot 1) and the trial density's (slot 2),
      !! writing the single response tile `zt(:,1)`. See trc_xc_fxc_rks's own
      !! header for the formula.
      !!
      integer, intent(in) :: np, p0, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: zt(nchi, 1)
      integer :: g

      do concurrent(g=1:np)
         call xc_resp_point_body(p0 + g - 1, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                 nk, kid, coef, nchi, chi, gchi, xt, zt)
      end do
   end subroutine xc_resp_points

   pure subroutine xc_resp_point_body(gg, npts, w, batch_of, b_off, b_aooff, c_off, npp, nbatch, &
                                      nk, kid, coef, nchi, chi, gchi, xt, zt)
      !$acc routine seq
      integer, intent(in) :: gg, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, 2)
      real(dp), intent(inout) :: zt(nchi, 1)

      integer :: ib, nloc, ld, off, u, i
      real(dp) :: wg, x, xu, sigma, dsig_u, vsigma, v2rho2, v2rhosigma, v2sigma2
      real(dp) :: rho, rho_u, zg_r
      real(dp) :: grho(3), grho_u(3), zv_r(3)

      ib = batch_of(gg)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      wg = w(gg)
      rho = 0.0_dp
      grho = 0.0_dp
      rho_u = 0.0_dp
      grho_u = 0.0_dp
      do u = 1, nloc
         i = off + (u - 1)*ld
         x = xt(i, 1)
         xu = xt(i, 2)
         rho = rho + x*chi(i)
         rho_u = rho_u + xu*chi(i)
         grho(1) = grho(1) + 2.0_dp*x*gchi(i, 1)
         grho(2) = grho(2) + 2.0_dp*x*gchi(i, 2)
         grho(3) = grho(3) + 2.0_dp*x*gchi(i, 3)
         grho_u(1) = grho_u(1) + 2.0_dp*xu*gchi(i, 1)
         grho_u(2) = grho_u(2) + 2.0_dp*xu*gchi(i, 2)
         grho_u(3) = grho_u(3) + 2.0_dp*xu*gchi(i, 3)
      end do
      sigma = grho(1)**2 + grho(2)**2 + grho(3)**2
      call xc_eval_point_fxc(nk, kid, coef, rho, sigma, vsigma, v2rho2, v2rhosigma, v2sigma2)
      ! dsigma_U = 2 grad(rho).grad(rho_U) -- sigma's own response to the
      ! trial density, through the UNPERTURBED grad(rho) (ground state).
      dsig_u = 2.0_dp*(grho(1)*grho_u(1) + grho(2)*grho_u(2) + grho(3)*grho_u(3))
      zg_r = wg*(v2rho2*rho_u + v2rhosigma*dsig_u)
      ! The GGA term has two pieces: the second-derivative response
      ! multiplying the UNPERTURBED grad(rho) (vsigma's own value changes),
      ! plus vsigma (unperturbed) multiplying the TRIAL gradient directly
      ! (the explicit grad(rho) factor in the energy path's own vxc becomes
      ! grad(rho_U) here) -- trc_xc_fxc_rks's own header.
      zv_r(1) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(1) + wg*2.0_dp*vsigma*grho_u(1)
      zv_r(2) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(2) + wg*2.0_dp*vsigma*grho_u(2)
      zv_r(3) = wg*2.0_dp*(v2rhosigma*rho_u + v2sigma2*dsig_u)*grho(3) + wg*2.0_dp*vsigma*grho_u(3)
      do u = 1, nloc
         i = off + (u - 1)*ld
         zt(i, 1) = 0.5_dp*zg_r*chi(i) + zv_r(1)*gchi(i, 1) + zv_r(2)*gchi(i, 2) + zv_r(3)*gchi(i, 3)
      end do
   end subroutine xc_resp_point_body

   subroutine xc_resp_scatter(npairs, nb, ord, pb_off, nao, vxc, b_aooff, nbao, b_ao, nlp, nbatch, vloc)
      !!
      !! Kernel 4 for the response pass: V_resp(u,v) += V_b(u,v) + V_b(v,u),
      !! one output channel -- xc_scatter's own twin, duplicated rather than
      !! made generic over nspin because its `vxc` here is genuinely rank 2
      !! (trc_cpks has one response matrix, not a per-spin pair).
      !!
      integer, intent(in) :: npairs, nb, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(inout) :: vxc(nao, nao)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(max(npairs, 1))
      integer :: t, au, av
      real(dp) :: acc_a

#ifdef TRC_DEVICE
      do concurrent(t=1:npairs) local(au, av, acc_a)
         call xc_resp_scatter_body(TRC_DC_INDEX(t), nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                                   au, av, acc_a)
         if (au > 0) then
            !$acc atomic update
            vxc(au, av) = vxc(au, av) + acc_a
         end if
      end do
#else
      do t = 1, npairs
         call xc_resp_scatter_body(t, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                                   au, av, acc_a)
         if (au > 0) vxc(au, av) = vxc(au, av) + acc_a
      end do
#endif
   end subroutine xc_resp_scatter

   pure subroutine xc_resp_scatter_body(t, nb, ord, pb_off, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                                        au, av, acc_a)
      !$acc routine seq
      integer, intent(in) :: t, nb, nbao, nbatch, npairs
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(npairs)
      integer, intent(out) :: au, av
      real(dp), intent(out) :: acc_a
      integer :: k, ib, tt, nloc, ld, u, v, tvu

      call pair_batch(t, nb, pb_off, k, tt)
      ib = ord(k)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      acc_a = 0.0_dp
      au = 0
      av = 0
      if (u > nloc .or. v > nloc) return
      tvu = pb_off(k) + (u - 1)*ld + v
      acc_a = vloc(t) + vloc(tvu)
      au = b_ao(b_aooff(ib) + u - 1)
      av = b_ao(b_aooff(ib) + v - 1)
   end subroutine xc_resp_scatter_body

   subroutine sum_ranks(comm, g, n)
      !! Sum a contiguous array over the ranks, then rank 0's copy everywhere.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: n
      real(dp), intent(inout) :: g(n)
      call allreduce(comm, g, op=MPI_SUM)
      call bcast(comm, g, n, 0)
   end subroutine sum_ranks

   pure integer function n_owned(nbatch, rank, nranks) result(n)
      !! Batches a rank owns under the round-robin: the k with mod(k-1,nranks)=rank.
      integer, intent(in) :: nbatch, rank, nranks
      n = nbatch/nranks
      if (mod(nbatch, nranks) > rank) n = n + 1
   end function n_owned

   subroutine xc_screen(nbatch, nspin, nao, dmat, b_aooff, nbao, b_ao, b_amax, rho_tol, active)
      !!
      !! Density screen: one thread per batch bounds |rho| on it through the
      !! stored per-function maxima and clears its flag if the bound is under
      !! the tolerance. A batch already inactive (another rank's) is skipped.
      !!
      integer, intent(in) :: nbatch, nspin, nao, nbao
      real(dp), intent(in) :: rho_tol
      real(dp), intent(in) :: dmat(nao, nao, nspin), b_amax(nbao)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao)
      integer, intent(inout) :: active(nbatch)
      integer :: ib
      do concurrent(ib=1:nbatch)
         call xc_screen_body(TRC_DC_INDEX(ib), nbatch, nspin, nao, dmat, b_aooff, nbao, b_ao, b_amax, rho_tol, active(ib))
      end do
   end subroutine xc_screen

   pure subroutine xc_screen_body(ib, nbatch, nspin, nao, dmat, b_aooff, nbao, b_ao, b_amax, rho_tol, flag)
      !$acc routine seq
      integer, intent(in) :: ib, nbatch, nspin, nao, nbao
      real(dp), intent(in) :: rho_tol
      real(dp), intent(in) :: dmat(nao, nao, nspin), b_amax(nbao)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao)
      integer, intent(inout) :: flag
      integer :: s, u, v, au, av
      real(dp) :: bound, su
      if (flag == 0) return
      bound = 0.0_dp
      do s = 1, nspin
         do u = b_aooff(ib), b_aooff(ib + 1) - 1
            au = b_ao(u)
            su = 0.0_dp
            do v = b_aooff(ib), b_aooff(ib + 1) - 1
               av = b_ao(v)
               su = su + abs(dmat(av, au, s))*b_amax(v)
            end do
            bound = bound + su*b_amax(u)
            ! Every term is non-negative, so once the bound clears the
            ! tolerance the batch stays active: stop. One thread per batch
            ! walking nloc**2 gathered reads cost 17.6 ms per SCF iteration
            ! (caffeine def2-TZVP, V100) and dropped 4 of 983 batches; with
            ! this exit it is 0.17 ms. Written as .not.(<=) so a NaN bound keeps
            ! the batch and the NaN reaches E_xc instead of being screened out.
            if (.not. (bound <= rho_tol)) return
         end do
      end do
      flag = 0
   end subroutine xc_screen_body

   subroutine xc_sort_by_shape(n, npp, nlp, ord)
      !! Insertion sort of `ord` by (npp, nlp) ascending; a chunk's worth of batches.
      integer, intent(in) :: n
      integer, intent(in) :: npp(:), nlp(:)
      integer, intent(inout) :: ord(n)
      integer :: i, j, t
      do i = 2, n
         t = ord(i)
         j = i - 1
         do while (j >= 1)
            if (.not. later(ord(j), t)) exit
            ord(j + 1) = ord(j)
            j = j - 1
         end do
         ord(j + 1) = t
      end do
   contains
      pure logical function later(a, b) result(res)
         integer, intent(in) :: a, b
         res = npp(a) > npp(b) .or. (npp(a) == npp(b) .and. nlp(a) > nlp(b))
      end function later
   end subroutine xc_sort_by_shape

   subroutine sort_desc(n, cost, order)
      !! Insertion sort of `order` by descending `cost`; a few thousand batches.
      integer, intent(in) :: n
      real(dp), intent(in) :: cost(n)
      integer, intent(inout) :: order(n)
      integer :: i, j, t
      do i = 2, n
         t = order(i)
         j = i - 1
         do while (j >= 1)
            if (cost(order(j)) >= cost(t)) exit
            order(j + 1) = order(j)
            j = j - 1
         end do
         order(j + 1) = t
      end do
   end subroutine sort_desc

   pure subroutine pair_batch(t, nb, pb_off, k, tt)
      !!
      !! Which stored batch (1..nb, storage order) owns pair t: the last k with
      !! pb_off(k) < t.
      !!
      !$acc routine seq
      integer, intent(in) :: t, nb
      integer, intent(in) :: pb_off(nb + 1)
      integer, intent(out) :: k, tt
      integer :: lo, hi, mid
      lo = 1
      hi = nb
      do while (lo < hi)
         mid = (lo + hi + 1)/2
         if (pb_off(mid) < t) then
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      k = lo
      tt = t - pb_off(k) - 1
   end subroutine pair_batch

   subroutine xc_zero(nchi, nspin, chi, zt)
      !! Zero the tiles whose padding the GEMMs read.
      integer(int64), intent(in) :: nchi
      integer, intent(in) :: nspin
      real(dp), intent(out) :: chi(nchi), zt(nchi, nspin)
      integer(int64) :: i
      integer :: s
      do concurrent(i=1:nchi)
         chi(i) = 0.0_dp
      end do
      do concurrent(i=1:nchi, s=1:nspin)
         zt(i, s) = 0.0_dp
      end do
   end subroutine xc_zero

   subroutine xc_zero_grad(nchi, gchi)
      !! Zero the gradient tiles, whose padding only a meta-GGA's GEMMs read.
      !! One flattened index rather than (i, x): the outer extent is small.
      integer(int64), intent(in) :: nchi
      real(dp), intent(out) :: gchi(nchi*3)
      integer(int64) :: i
      do concurrent(i=1:3*nchi)
         gchi(i) = 0.0_dp
      end do
   end subroutine xc_zero_grad

   subroutine xc_collocate(nwork, nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, &
                           b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, nchi, chi, gchi)
      !!
      !! Kernel 1: collocation -- one thread per (shell, point), Algorithm 2 of
      !! Stocks and Barca. Work item t maps to a stored batch, then a shell of
      !! its local list and a point of its box, point fastest: the threads of a
      !! warp evaluate one shell -- one l, one contraction, no divergence -- at
      !! consecutive points, and write consecutive tile addresses. Tile layout
      !! is (points, functions), point fastest, the (npp x nlp) column-major
      !! matrix the GEMMs read.
      !!
      integer, intent(in) :: nwork, nb, maxnp, nshell, npts, nbsh, nbatch
      integer, intent(in) :: ord(nb), wk_off(nb + 1)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      integer, intent(in) :: b_off(nbatch + 1), b_shoff(nbatch + 1), b_sh(nbsh), b_shao(nbsh)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(inout) :: chi(nchi), gchi(nchi, 3)
      integer :: t

      do concurrent(t=1:nwork)
         call xc_collocate_body(TRC_DC_INDEX(t), nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, &
                                b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, nchi, chi, gchi)
      end do
   end subroutine xc_collocate

   pure subroutine xc_collocate_body(t, nb, ord, wk_off, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, &
                                     b_off, b_shoff, nbsh, b_sh, b_shao, c_off, npp, nbatch, nchi, chi, gchi)
      !$acc routine seq
      integer, intent(in) :: t, nb, maxnp, nshell, npts, nbsh, nbatch
      integer, intent(in) :: ord(nb), wk_off(nb + 1)
      integer, intent(in) :: sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      integer, intent(in) :: b_off(nbatch + 1), b_shoff(nbatch + 1), b_sh(nbsh), b_shao(nbsh)
      integer, intent(in) :: c_off(nbatch + 1), npp(nbatch)
      integer(int64), intent(in) :: nchi
      real(dp), intent(inout) :: chi(nchi), gchi(nchi, 3)
      integer :: k, ib, tt, npb, ks, gl, gg, ish, l, nc, m, ld, off, iao
      real(dp) :: d(3), cs(NCART_MAX), gs(3, NCART_MAX)

      call pair_batch(t, nb, wk_off, k, tt)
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
         chi(off + (iao + m - 1)*ld) = cs(m)
         gchi(off + (iao + m - 1)*ld, 1) = gs(1, m)
         gchi(off + (iao + m - 1)*ld, 2) = gs(2, m)
         gchi(off + (iao + m - 1)*ld, 3) = gs(3, m)
      end do
   end subroutine xc_collocate_body

   subroutine xc_gather(npairs, nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, dloc)
      !!
      !! Kernel 2: the density slice of every batch -- one thread per stored
      !! (b, u, v), padding included and written as zero.
      !!
      integer, intent(in) :: npairs, nb, nspin, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nspin)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(out) :: dloc(max(npairs, 1), nspin)
      integer :: t

      do concurrent(t=1:npairs)
         call xc_gather_body(TRC_DC_INDEX(t), nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, npairs, dloc)
      end do
   end subroutine xc_gather

   pure subroutine xc_gather_body(t, nb, ord, pb_off, nspin, nao, dmat, b_aooff, nbao, b_ao, nlp, nbatch, npairs, dloc)
      !$acc routine seq
      integer, intent(in) :: t, nb, nspin, nao, nbao, nbatch, npairs
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(in) :: dmat(nao, nao, nspin)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(inout) :: dloc(npairs, nspin)
      integer :: k, ib, tt, nloc, ld, u, v, s

      call pair_batch(t, nb, pb_off, k, tt)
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
   end subroutine xc_gather_body

   subroutine xc_points(np, p0, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                        nk, kid, coef, nchi, chi, gchi, xt, zt, eg, ng)
      !!
      !! Kernel 3: the functional -- one thread per point. Reads its row of
      !! chi, grad chi and X = chi D, writes its row of Z and its energy term.
      !!
      integer, intent(in) :: np, p0, nspin, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, nspin)
      real(dp), intent(inout) :: zt(nchi, nspin)
      real(dp), intent(out) :: eg(np), ng(np)
      integer :: g

      do concurrent(g=1:np)
         call xc_point_body(p0 + g - 1, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                            nk, kid, coef, nchi, chi, gchi, xt, zt, eg(g), ng(g))
      end do
   end subroutine xc_points

   pure subroutine xc_point_body(gg, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                 nk, kid, coef, nchi, chi, gchi, xt, zt, eg, ng)
      !$acc routine seq
      integer, intent(in) :: gg, nspin, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, nspin)
      real(dp), intent(inout) :: zt(nchi, nspin)
      real(dp), intent(out) :: eg, ng

      integer :: ib, nloc, ld, off, u, s, i
      real(dp) :: wg, x, sigma, eps, vrho, vsigma
      real(dp) :: rho(2), grho(3, 2), zg(2), zv(3, 2)
      real(dp) :: s_aa, s_ab, s_bb, va, vb, v_aa, v_ab, v_bb

      ib = batch_of(gg)
      eg = 0.0_dp
      ng = 0.0_dp
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      wg = w(gg)
      ! rho = sum_u X_u chi_u, grad rho = 2 sum_u X_u grad chi_u (D symmetric)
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
      if (nspin == 1) then
         sigma = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         call xc_eval_point(nk, kid, coef, rho(1), sigma, eps, vrho, vsigma)
         eg = wg*rho(1)*eps
         ng = wg*rho(1)
         zg(1) = wg*vrho
         zv(1, 1) = 2.0_dp*wg*vsigma*grho(1, 1)
         zv(2, 1) = 2.0_dp*wg*vsigma*grho(2, 1)
         zv(3, 1) = 2.0_dp*wg*vsigma*grho(3, 1)
      else
         s_aa = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         s_bb = grho(1, 2)**2 + grho(2, 2)**2 + grho(3, 2)**2
         s_ab = grho(1, 1)*grho(1, 2) + grho(2, 1)*grho(2, 2) + grho(3, 1)*grho(3, 2)
         call xc_eval_point_polar(nk, kid, coef, rho(1), rho(2), s_aa, s_ab, s_bb, &
                                  eps, va, vb, v_aa, v_ab, v_bb)
         eg = wg*(rho(1) + rho(2))*eps
         ng = wg*(rho(1) + rho(2))
         zg(1) = wg*va
         zg(2) = wg*vb
         zv(1, 1) = wg*(2.0_dp*v_aa*grho(1, 1) + v_ab*grho(1, 2))
         zv(2, 1) = wg*(2.0_dp*v_aa*grho(2, 1) + v_ab*grho(2, 2))
         zv(3, 1) = wg*(2.0_dp*v_aa*grho(3, 1) + v_ab*grho(3, 2))
         zv(1, 2) = wg*(2.0_dp*v_bb*grho(1, 2) + v_ab*grho(1, 1))
         zv(2, 2) = wg*(2.0_dp*v_bb*grho(2, 2) + v_ab*grho(2, 1))
         zv(3, 2) = wg*(2.0_dp*v_bb*grho(3, 2) + v_ab*grho(3, 1))
      end if
      ! Z_u = zg/2 chi_u + zv . grad chi_u: chi^T Z plus its transpose is
      ! sum_g zg chi_u chi_v + zv . (grad chi_u chi_v + chi_u grad chi_v).
      do s = 1, nspin
         do u = 1, nloc
            i = off + (u - 1)*ld
            zt(i, s) = 0.5_dp*zg(s)*chi(i) + zv(1, s)*gchi(i, 1) + zv(2, s)*gchi(i, 2) + zv(3, s)*gchi(i, 3)
         end do
      end do
   end subroutine xc_point_body

   subroutine xc_points_mgga(np, p0, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                             nk, kid, coef, nchi, chi, gchi, xt, zt, yt, eg, ng)
      !!
      !! Kernel 3 for a meta-GGA: xc_point_body plus tau. Reads its row of Y_x
      !! = (d chi/dx) D as well, and overwrites it with W_x = w v_tau/4 d chi/dx
      !! (the module header). A separate kernel rather than a branch in
      !! xc_point_body, so the LDA/GGA one compiles to exactly what it did.
      !!
      integer, intent(in) :: np, p0, nspin, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, nspin)
      real(dp), intent(inout) :: zt(nchi, nspin), yt(nchi, 3, nspin)
      real(dp), intent(out) :: eg(np), ng(np)
      integer :: g

      do concurrent(g=1:np)
         call xc_point_mgga_body(p0 + g - 1, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                 nk, kid, coef, nchi, chi, gchi, xt, zt, yt, eg(g), ng(g))
      end do
   end subroutine xc_points_mgga

   pure subroutine xc_point_mgga_body(gg, nspin, npts, w, batch_of, b_off, b_aooff, c_off, npp, active, nbatch, &
                                      nk, kid, coef, nchi, chi, gchi, xt, zt, yt, eg, ng)
      !$acc routine seq
      integer, intent(in) :: gg, nspin, npts, nbatch, nk
      real(dp), intent(in) :: w(npts)
      integer, intent(in) :: batch_of(npts), b_off(nbatch + 1), b_aooff(nbatch + 1), c_off(nbatch + 1)
      integer, intent(in) :: npp(nbatch), active(nbatch), kid(XC_MAX_KERNELS)
      real(dp), intent(in) :: coef(XC_MAX_KERNELS)
      integer(int64), intent(in) :: nchi
      real(dp), intent(in) :: chi(nchi), gchi(nchi, 3), xt(nchi, nspin)
      real(dp), intent(inout) :: zt(nchi, nspin), yt(nchi, 3, nspin)
      real(dp), intent(out) :: eg, ng

      integer :: ib, nloc, ld, off, u, s, i
      real(dp) :: wg, x, sigma, eps, vrho, vsigma
      real(dp) :: rho(2), grho(3, 2), tau(2), vtau(2), zg(2), zv(3, 2), zw(2)
      real(dp) :: s_aa, s_ab, s_bb, va, vb, v_aa, v_ab, v_bb

      ib = batch_of(gg)
      eg = 0.0_dp
      ng = 0.0_dp
      if (active(ib) == 0) return
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = npp(ib)
      off = c_off(ib) + (gg - b_off(ib)) + 1
      wg = w(gg)
      ! rho and grad rho as xc_point_body; tau = 1/2 sum_u Y_u . grad chi_u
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
      if (nspin == 1) then
         sigma = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         call xc_eval_point_mgga(nk, kid, coef, rho(1), sigma, tau(1), eps, vrho, vsigma, vtau(1))
         eg = wg*rho(1)*eps
         ng = wg*rho(1)
         zg(1) = wg*vrho
         zv(1, 1) = 2.0_dp*wg*vsigma*grho(1, 1)
         zv(2, 1) = 2.0_dp*wg*vsigma*grho(2, 1)
         zv(3, 1) = 2.0_dp*wg*vsigma*grho(3, 1)
      else
         s_aa = grho(1, 1)**2 + grho(2, 1)**2 + grho(3, 1)**2
         s_bb = grho(1, 2)**2 + grho(2, 2)**2 + grho(3, 2)**2
         s_ab = grho(1, 1)*grho(1, 2) + grho(2, 1)*grho(2, 2) + grho(3, 1)*grho(3, 2)
         call xc_eval_point_mgga_polar(nk, kid, coef, rho(1), rho(2), s_aa, s_ab, s_bb, tau(1), tau(2), &
                                       eps, va, vb, v_aa, v_ab, v_bb, vtau(1), vtau(2))
         eg = wg*(rho(1) + rho(2))*eps
         ng = wg*(rho(1) + rho(2))
         zg(1) = wg*va
         zg(2) = wg*vb
         zv(1, 1) = wg*(2.0_dp*v_aa*grho(1, 1) + v_ab*grho(1, 2))
         zv(2, 1) = wg*(2.0_dp*v_aa*grho(2, 1) + v_ab*grho(2, 2))
         zv(3, 1) = wg*(2.0_dp*v_aa*grho(3, 1) + v_ab*grho(3, 2))
         zv(1, 2) = wg*(2.0_dp*v_bb*grho(1, 2) + v_ab*grho(1, 1))
         zv(2, 2) = wg*(2.0_dp*v_bb*grho(2, 2) + v_ab*grho(2, 1))
         zv(3, 2) = wg*(2.0_dp*v_bb*grho(3, 2) + v_ab*grho(3, 1))
      end if
      ! W_x,u = w v_tau/4 d chi_u/dx: (d chi/dx)^T W plus its transpose is
      ! sum_g w v_tau/2 grad chi_u . grad chi_v.
      zw = 0.25_dp*wg*vtau
      do s = 1, nspin
         do u = 1, nloc
            i = off + (u - 1)*ld
            zt(i, s) = 0.5_dp*zg(s)*chi(i) + zv(1, s)*gchi(i, 1) + zv(2, s)*gchi(i, 2) + zv(3, s)*gchi(i, 3)
            yt(i, 1, s) = zw(s)*gchi(i, 1)
            yt(i, 2, s) = zw(s)*gchi(i, 2)
            yt(i, 3, s) = zw(s)*gchi(i, 3)
         end do
      end do
   end subroutine xc_point_mgga_body

   subroutine xc_scatter(npairs, nb, ord, pb_off, nspin, nao, vxc, b_aooff, nbao, b_ao, nlp, nbatch, vloc)
      !!
      !! Kernel 4: V_uv += V_b(u,v) + V_b(v,u) -- one thread per stored (b, u, v);
      !! a padding element has nothing to add and says so with au = 0.
      !!
      integer, intent(in) :: npairs, nb, nspin, nao, nbao, nbatch
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      real(dp), intent(inout) :: vxc(nao, nao, nspin)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(max(npairs, 1), nspin)
      integer :: t, au, av
      real(dp) :: acc_a, acc_b

      ! Two batches can share a global (u, v), so iterations write the same
      ! element: on the device the atomic makes that correct, but it is not
      ! what `do concurrent` promises, and a host compiler that takes the
      ! promise at its word -- ifx does -- reorders the read-modify-writes
      ! and the matrix comes out wrong while the energy, from the other
      ! kernel, is exact. So the concurrent form only under OpenACC, where
      ! the atomic exists; a plain loop otherwise. terco's Fock digestion
      ! is arranged the same way.
      ! Two complete loops rather than one with its header under #ifdef:
      ! the locality lint reads the source before the preprocessor does.
#ifdef TRC_DEVICE
      do concurrent(t=1:npairs) local(au, av, acc_a, acc_b)
         call xc_scatter_body(TRC_DC_INDEX(t), nb, ord, pb_off, nspin, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                              au, av, acc_a, acc_b)
         if (au > 0) then
            !$acc atomic update
            vxc(au, av, 1) = vxc(au, av, 1) + acc_a
            if (nspin == 2) then
               !$acc atomic update
               vxc(au, av, 2) = vxc(au, av, 2) + acc_b
            end if
         end if
      end do
#else
      do t = 1, npairs
         call xc_scatter_body(t, nb, ord, pb_off, nspin, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                              au, av, acc_a, acc_b)
         if (au > 0) then
            vxc(au, av, 1) = vxc(au, av, 1) + acc_a
            if (nspin == 2) vxc(au, av, 2) = vxc(au, av, 2) + acc_b
         end if
      end do
#endif
   end subroutine xc_scatter

   pure subroutine xc_scatter_body(t, nb, ord, pb_off, nspin, b_aooff, nbao, b_ao, nlp, nbatch, npairs, vloc, &
                                   au, av, acc_a, acc_b)
      !$acc routine seq
      integer, intent(in) :: t, nb, nspin, nbao, nbatch, npairs
      integer, intent(in) :: ord(nb), pb_off(nb + 1)
      integer, intent(in) :: b_aooff(nbatch + 1), b_ao(nbao), nlp(nbatch)
      real(dp), intent(in) :: vloc(npairs, nspin)
      integer, intent(out) :: au, av
      real(dp), intent(out) :: acc_a, acc_b
      integer :: k, ib, tt, nloc, ld, u, v, tvu

      call pair_batch(t, nb, pb_off, k, tt)
      ib = ord(k)
      nloc = b_aooff(ib + 1) - b_aooff(ib)
      ld = nlp(ib)
      u = mod(tt, ld) + 1
      v = tt/ld + 1
      acc_a = 0.0_dp
      acc_b = 0.0_dp
      au = 0
      av = 0
      if (u > nloc .or. v > nloc) return
      tvu = pb_off(k) + (u - 1)*ld + v   ! the (v, u) element
      acc_a = vloc(t, 1) + vloc(tvu, 1)
      if (nspin == 2) acc_b = vloc(t, 2) + vloc(tvu, 2)
      au = b_ao(b_aooff(ib) + u - 1)
      av = b_ao(b_aooff(ib) + v - 1)
   end subroutine xc_scatter_body

end module trc_xc
