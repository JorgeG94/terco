module trc_scf_hess
   !!
   !! The analytic nuclear Hessian of a converged restricted Hartree-Fock energy, with exact
   !! four-centre integrals. Pople, Krishnan, Schlegel and Binkley, Int. J. Quantum Chem.
   !! Symp. 13, 225 (1979); the working equations below are for real orbitals.
   !!
   !! With W the energy-weighted density, F^x the Fock matrix's derivative at fixed density,
   !! and G[X] = J[X] - K[X]/2:
   !!
   !!   E^xy = V_nn^xy + Tr D h^xy - Tr W S^xy + 1/2 Tr D G^xy[D]          (skeleton)
   !!        + 4 U^y.B^x - 2 S^y_oo.F^x_oo - 2 S^x_oo.(F^y + G[D^y])_oo
   !!        + 4 Tr S^x_oo e S^y_oo                                        (response)
   !!
   !!   D^x = -2 C_o S^x_oo C_o^T,   B^x_ai = F^x_ai - S^x_ai e_i + G[D^x]_ai,   A U^x = -B^x
   !!
   !! with A trc_cphf's orbital Hessian. The solver stops at a residual r^x = -B^x - A U^x that
   !! is not zero, and U.B is linear in it. Subtracting 4 U^x.r^y makes the result stationary in U, so
   !! the error is of second order: formamide/6-31G* is at 2e-8 Eh/Bohr^2 with residuals of
   !! 1e-4 and at 1e-9 with 1e-5, where the plain formula needs three to four decades more. The response
   !! then folds into two symmetrised products of one matrix of columns each,
   !!
   !!   R + R^T,  R^xy = 2 U^x.(B - r)^y - 2 S^x_oo.Q^y,
   !!   Q^y_ij = F^y_ij + G[D^y]_ij/2 - (e_i + e_j) S^y_ij/2.
   !!
   !! Work and memory. The perturbations are taken in batches of atoms. A batch holds its
   !! F^x (3 matrices per atom) on the device, transforms them, solves the CPHF equations for
   !! its columns and leaves U, B - r, S_oo and Q on the host: 2 nvirt nocc + 2 nocc^2 doubles
   !! per column, and nothing of size nao^2 per column outlives its batch. The batch follows
   !! from the free device memory (choose_batch).
   !!
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cphf, only: trc_cphf_options_t, trc_cphf_result_t, trc_cphf_solve_rhf
   use trc_decontract, only: trc_decontract_options_t, decon_t
   use trc_device_memory, only: device_memory_free_bytes
   use trc_eri, only: trc_eri_t, trc_fock_options_t
   use trc_error, only: error_t, ERROR_VALIDATION, ERROR_GENERIC
   use trc_hess_integrals, only: hess_integrals_one_electron, hess_integrals_two_electron, &
                                 hess_integrals_core_matrices, hess_integrals_fock_matrices, TRC_HESS_LMAX
   use trc_linalg, only: trc_linalg_t
   use trc_sph, only: sph_mo_to_cart
   use trc_step_table, only: step_table_t
   implicit none
   private
   public :: SCF_HESS_MEMORY_SHARE, SCF_HESS_MEMORY_RESERVE
   public :: trc_hess_options_t, trc_hess_result_t, trc_scf_hessian_rhf, scf_hess_nuclear_repulsion

   type :: trc_hess_options_t
      real(dp) :: eri_thresh = 1.0e-10_dp
      !! The SCF's integral threshold.
      type(trc_decontract_options_t) :: decontract
      !! The SCF's split policy for general contractions.
      real(dp) :: conv_residual = 1.0e-5_dp
      !! The CPHF residual norm each perturbation is solved to; the Hessian's error is
      !! quadratic in it (module header).
      integer :: max_iteration = 100
      integer :: atom_batch = 0
      !! Atoms whose derivative Fock matrices are held at once. 0: TRC_HESS_ATOM_BATCH if
      !! set, else what the device's free memory holds.
      integer :: cphf_batch = 0
      !! Densities per pass over the integrals, in the CPHF matvecs and in G[D^x]. 0: up to
      !! CPHF_BATCH_MAX, fewer if the device memory asks for it.
      logical :: verbose = .false.
      !! Log the timing table, at PERFORMANCE.
   end type trc_hess_options_t

   type :: trc_hess_result_t
      real(dp), allocatable :: hess(:, :)
      !! (3 natm, 3 natm) Eh/Bohr^2, x, y, z of atom 1 first. Not allocated after an error.
      integer :: atom_batch = 0
      !! The atoms per batch used.
      integer :: max_iterations = 0
      !! The slowest perturbation's CPHF iterations.
      integer(int64) :: nkept_d2 = 0, nkept_fx = 0
      !! Quartets evaluated for the second derivatives and, over all batches, for F^x.
   end type trc_hess_result_t

   integer, parameter :: CPHF_BATCH_MAX = 12
   !! About 4.5 nao^2 doubles each (trc_cphf). Eight is its own default; a Hessian has 3 natm
   !! right-hand sides to share a pass, and the gain per column flattens.

   real(dp), parameter :: SCF_HESS_MEMORY_SHARE = 0.8_dp
   !! Of the free device memory, what the batches may plan with.
   real(dp), parameter :: SCF_HESS_MEMORY_RESERVE = 1.0e9_dp
   !! Bytes kept for the quartet survivor lists (trc_hess_integrals' COMPACT_CAP) and small arrays.
   !! Not the kernels' private arrays: CUDA reserves local memory once for every resident thread, and the SCF's
   !! (dd|dd) Fock kernel (59568 B a thread, trc_linalg's trc_release_local_mem_reservation) took three times what
   !! the Hessian's largest d class declares (about 20 kB), before device_memory_free_bytes was asked.

   integer, parameter :: STEP_SETUP = 1, STEP_D2_1E = 2, STEP_D2_2E = 3, STEP_FX_1E = 4, STEP_FX_2E = 5, &
                         STEP_MO = 6, STEP_G = 7, STEP_CPHF = 8, STEP_ASSEMBLE = 9

   type :: column_store_t
      !! What every perturbation leaves on the host, one column each.
      real(dp), allocatable :: u(:, :), v(:, :)
      !! (nvirt*nocc, 3 natm) U and B - r.
      real(dp), allocatable :: s(:, :), q(:, :)
      !! (nocc*nocc, 3 natm) S_oo and Q.
   end type column_store_t

   type :: hess_job_t
      !! One Hessian's orbitals, settings and results so far. The arrays are mapped one by
      !! one, never the type.
      integer :: nocc = 0, nmo = 0, nw = 0
      !! Occupied orbitals, all orbitals, and the functions of the engine's working basis.
      real(dp), allocatable :: c(:, :), cw(:, :)
      !! Orbitals over the Cartesian functions the kernels work in, and over the working basis.
      real(dp), allocatable :: dw(:, :)
      !! The density over the working basis.
      real(dp), allocatable :: eps(:)
      type(trc_pairlist_t) :: pl
      integer :: nfock = 1
      !! Densities per Fock pass.
      type(trc_hess_options_t) :: opts
      type(trc_hess_result_t) :: res
      type(column_store_t) :: cols
      type(step_table_t) :: steps
   end type hess_job_t

contains

   subroutine trc_scf_hessian_rhf(b, lp, nocc, cmo, eps, opts, res, error)
      !! The Hessian of the RHF energy at converged orbitals, into res%hess.
      type(trc_basis_t), intent(inout) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: nocc
      !! Doubly occupied orbitals.
      real(dp), intent(in) :: cmo(:, :)
      !! (basis functions, orbitals) on the host, in the SCF's own space (spherical or Cartesian),
      !! ascending energies. Fewer orbitals than functions when the SCF dropped linear dependencies.
      real(dp), intent(in) :: eps(:)
      type(trc_hess_options_t), intent(in) :: opts
      type(trc_hess_result_t), intent(out) :: res
      type(error_t), intent(out) :: error

      type(hess_job_t) :: job
      type(trc_eri_t) :: eri
      type(timer_type) :: tc
      real(dp), allocatable :: cs(:, :), half(:, :), resp(:, :)
      integer :: ndof, a0, a1, nvirt

      job%opts = opts
      job%nocc = nocc
      job%nmo = size(eps)
      if (maxval(b%sh_l) > TRC_HESS_LMAX) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian has kernels up to l = "//to_string(TRC_HESS_LMAX)// &
                        " in this build; the basis has l = "//to_string(maxval(b%sh_l)))
         return
      end if
      if (any(b%sh_at(1:b%nshell) == 0)) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian: a shell centre matches no atom")
         return
      end if
      if (nocc < 1 .or. nocc > job%nmo .or. size(cmo, 2) /= job%nmo .or. &
          size(cmo, 1) /= merge(b%nao_sph, b%nao, b%spherical)) then
         call error%set(ERROR_VALIDATION, "the analytic Hessian: the orbitals do not fit the basis or the electrons")
         return
      end if
      nvirt = job%nmo - nocc
      ndof = 3*b%natm

      call job%steps%init("hessian", [character(len=20) :: "setup", "1e d2", "2e d2", "1e F^x, S^x", "2e F^x", &
                                      "MO transform", "G[D^x]", "CPHF", "assembly"])
      if (opts%verbose) call global_logger%info("  hessian: analytic RHF, "//to_string(ndof)//" perturbations, "// &
                                                to_string(b%nao)//" basis functions")
      call job%steps%step_on(lp, STEP_SETUP, tc)
      call b%to_device()
      call job%pl%build(b, opts%eri_thresh)
      call job%pl%to_device()
      call eri%build(b, opts%eri_thresh, decontract=opts%decontract)
      job%nw = eri%nao_w

      ! The densities follow from the orbitals, so nothing else is converted.
      allocate (job%c(b%nao, job%nmo), job%cw(job%nw, job%nmo), job%dw(job%nw, job%nw), half(ndof, ndof))
      allocate (job%eps, source=eps)
      half = 0.0_dp
      !$acc enter data create(job%c) copyin(half, job%eps)
      if (b%spherical) then
         allocate (cs, source=cmo)
         !$acc enter data copyin(cs)
         call sph_mo_to_cart(b, job%nmo, cs, job%c)
         !$acc exit data delete(cs)
         !$acc update self(job%c)
      else
         job%c = cmo
         !$acc update device(job%c)
      end if
      call expand_orbitals(eri%dec, b%nao, job%nw, job%nmo, job%c, job%cw)
      !$acc enter data copyin(job%cw) create(job%dw)
      call lp%gemm_mat(job%cw(:, 1:nocc), job%cw(:, 1:nocc), job%dw, transb="T", alpha=2.0_dp)
      call job%steps%step_off(lp, STEP_SETUP, tc)

      call skeleton(job, b, eri, lp, half)

      call choose_batch(job, b%natm, b%nao, error)
      if (.not. error%has_error()) then
         if (opts%verbose) call global_logger%info("  hessian: "//to_string(job%res%atom_batch)//" atoms per batch, "// &
                                                   to_string(job%nfock)//" densities per Fock pass")
         allocate (job%cols%u(nvirt*nocc, ndof), job%cols%v(nvirt*nocc, ndof))
         allocate (job%cols%s(nocc*nocc, ndof), job%cols%q(nocc*nocc, ndof))
         a0 = 1
         do while (a0 <= b%natm .and. .not. error%has_error())
            a1 = min(b%natm, a0 + job%res%atom_batch - 1)
            call perturb_batch(job, b, eri, lp, a0, a1, error)
            a0 = a1 + 1
         end do
      end if

      if (.not. error%has_error()) then
         call job%steps%step_on(lp, STEP_ASSEMBLE, tc)
         !$acc update self(half)
         allocate (resp(ndof, ndof))
         resp = 0.0_dp
         if (nvirt > 0) call column_products(lp, nvirt*nocc, ndof, 2.0_dp, job%cols%u, job%cols%v, resp)
         call column_products(lp, nocc*nocc, ndof, -2.0_dp, job%cols%s, job%cols%q, resp)
         resp = resp + half
         resp = resp + transpose(resp)
         call scf_hess_nuclear_repulsion(b, resp)
         call job%steps%step_off(lp, STEP_ASSEMBLE, tc)
         ! A NaN is unordered: only "every element is finite" catches it.
         if (all(abs(resp) <= huge(1.0_dp))) then
            call move_alloc(resp, job%res%hess)
         else
            call error%set(ERROR_GENERIC, "the analytic Hessian is not finite")
         end if
      end if

      !$acc exit data delete(job%cw, job%dw, job%c, job%eps, half)
      call job%pl%release()
      call eri%release()
      if (opts%verbose) call job%steps%report(sum(job%steps%t), 0, 1)
      res = job%res
   end subroutine trc_scf_hessian_rhf

   subroutine expand_orbitals(dec, nao, nw, nmo, c, cw)
      !! The orbitals over the engine's working basis (trc_decontract's expansion, one side).
      !! Host: once, nmo columns.
      type(decon_t), intent(in) :: dec
      integer, intent(in) :: nao, nw, nmo
      real(dp), intent(in) :: c(nao, nmo)
      real(dp), intent(out) :: cw(nw, nmo)
      integer :: i, p, k
      if (.not. dec%active) then
         cw = c
         return
      end if
      do i = 1, nmo
         do p = 1, nw
            cw(p, i) = 0.0_dp
            do k = dec%f_off(p), dec%f_off(p + 1) - 1
               cw(p, i) = cw(p, i) + dec%f_a(k)*c(dec%f_c(k), i)
            end do
         end do
      end do
   end subroutine expand_orbitals

   subroutine skeleton(job, b, eri, lp, half)
      !! The second derivatives of the integrals at fixed D and W, half of them, into `half`.
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(inout) :: half(3*b%natm, 3*b%natm)
      type(timer_type) :: tc
      real(dp), allocatable :: d(:, :), w(:, :), ce(:, :)
      integer :: i
      call job%steps%step_on(lp, STEP_D2_1E, tc)
      allocate (d(b%nao, b%nao), w(b%nao, b%nao), ce(b%nao, job%nocc))
      do i = 1, job%nocc
         ce(:, i) = job%c(:, i)*job%eps(i)
      end do
      !$acc enter data create(d, w) copyin(ce)
      call lp%gemm_mat(job%c(:, 1:job%nocc), job%c(:, 1:job%nocc), d, transb="T", alpha=2.0_dp)
      call lp%gemm_mat(job%c(:, 1:job%nocc), ce, w, transb="T", alpha=2.0_dp)
      call hess_integrals_one_electron(b, job%pl, w, d, half)
      !$acc exit data delete(d, w, ce)
      call job%steps%step_off(lp, STEP_D2_1E, tc)
      call job%steps%step_on(lp, STEP_D2_2E, tc)
      call hess_integrals_two_electron(eri, job%dw, b%natm, half, job%res%nkept_d2)
      call job%steps%step_off(lp, STEP_D2_2E, tc)
   end subroutine skeleton

   subroutine choose_batch(job, natm, nao, error)
      !! Atoms per batch and densities per Fock pass, from the free device memory. The two
      !! phases of a batch do not overlap: F^x (3 nw^2 an atom) is released before the CPHF
      !! solve allocates its Fock scratch (about 4.5 nw^2 a density).
      type(hess_job_t), intent(inout) :: job
      integer, intent(in) :: natm, nao
      type(error_t), intent(inout) :: error
      real(dp) :: free, sq, mo, fixed
      character(len=16) :: value
      integer :: stat, len_value, asked, na, nfock
      nfock = min(CPHF_BATCH_MAX, 3*natm)
      if (job%opts%cphf_batch > 0) nfock = min(job%opts%cphf_batch, 3*natm)
      asked = job%opts%atom_batch
      if (asked <= 0) then
         call get_environment_variable("TRC_HESS_ATOM_BATCH", value, len_value, stat)
         if (stat == 0 .and. len_value > 0) then
            read (value, *, iostat=stat) asked
            if (stat /= 0 .or. asked < 1) then
               call error%set(ERROR_VALIDATION, "TRC_HESS_ATOM_BATCH must be a positive integer, got '"//trim(value)//"'")
               return
            end if
         end if
      end if
      na = natm
      free = real(device_memory_free_bytes(), dp)
      if (free >= 0.0_dp) then
         free = SCF_HESS_MEMORY_SHARE*free - SCF_HESS_MEMORY_RESERVE
         sq = 8.0_dp*real(job%nw, dp)**2
         ! Per perturbation, over the whole batch: F, S, B, U and r in the MO basis.
         mo = 5.0_dp*8.0_dp*real(job%nmo, dp)*real(job%nocc, dp)
         fixed = 3.0_dp*8.0_dp*real(nao, dp)*real(nao + job%nmo, dp)
         do while (nfock > 1 .and. 4.5_dp*nfock*sq + 3.0_dp*mo > 0.5_dp*free)
            nfock = nfock - 1
         end do
         na = int(min((free - fixed)/(3.0_dp*(sq + mo)), (free - 4.5_dp*nfock*sq)/(3.0_dp*mo), real(natm, dp)))
         if (na < 1 .and. asked < 1) then
            call error%set(ERROR_VALIDATION, "the analytic Hessian needs room for one atom's derivative Fock matrices, "// &
                           to_string(nint((3.0_dp*(sq + mo) + fixed + SCF_HESS_MEMORY_RESERVE)/1.0e6_dp/SCF_HESS_MEMORY_SHARE))// &
                           " MB of free device memory")
            return
         end if
      end if
      if (asked > 0) na = min(asked, natm)
      job%res%atom_batch = na
      job%nfock = nfock
   end subroutine choose_batch

   subroutine perturb_batch(job, b, eri, lp, a0, a1, error)
      !! Atoms a0..a1: their derivative integrals in the MO basis, the right-hand sides, the
      !! CPHF solutions, and the columns the assembly reads.
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: a0, a1
      type(error_t), intent(inout) :: error

      type(trc_cphf_options_t) :: copts
      type(trc_cphf_result_t) :: cres
      type(timer_type) :: tc
      real(dp), allocatable :: fmo(:, :, :), smo(:, :, :), gmo(:, :, :), bv(:, :, :), u(:, :, :)
      real(dp), allocatable :: s_oo(:, :, :), q(:, :, :)
      integer :: ncol, nvirt, k0, nocc, nmo

      nocc = job%nocc
      nmo = job%nmo
      ncol = 3*(a1 - a0 + 1)
      nvirt = nmo - nocc
      k0 = 3*(a0 - 1)
      allocate (fmo(nmo, nocc, ncol), smo(nmo, nocc, ncol), source=0.0_dp)
      !$acc enter data copyin(fmo, smo)
      call derivative_matrices(job, b, eri, lp, a0, a1, fmo, smo)

      call job%steps%step_on(lp, STEP_G, tc)
      allocate (gmo(nmo, nocc, ncol))
      !$acc enter data create(gmo)
      call response_potential(job, b, eri, lp, ncol, smo, gmo)
      allocate (bv(nvirt, nocc, ncol), s_oo(nocc, nocc, ncol), q(nocc, nocc, ncol))
      !$acc enter data create(bv, s_oo, q)
      call right_hand_sides(nmo, nocc, nvirt, ncol, job%eps, fmo, smo, gmo, bv, s_oo, q)
      !$acc update self(s_oo, q)
      job%cols%s(:, k0 + 1:k0 + ncol) = reshape(s_oo, [nocc*nocc, ncol])
      job%cols%q(:, k0 + 1:k0 + ncol) = reshape(q, [nocc*nocc, ncol])
      !$acc exit data delete(fmo, smo, gmo, s_oo, q)
      deallocate (fmo, smo, gmo, s_oo, q)
      call job%steps%step_off(lp, STEP_G, tc)

      if (nvirt > 0) then
         call job%steps%step_on(lp, STEP_CPHF, tc)
         allocate (u(nvirt, nocc, ncol))
         !$acc enter data create(u)
         copts%conv_residual = job%opts%conv_residual
         copts%max_iteration = job%opts%max_iteration
         copts%max_batch = job%nfock
         copts%keep_residual = .true.
         call trc_cphf_solve_rhf(b, eri, lp, b%nao, nocc, nvirt, job%c, job%eps, ncol, bv, u, copts, cres)
         job%res%max_iterations = max(job%res%max_iterations, maxval(cres%iterations))
         if (.not. cres%converged) call error%set(ERROR_GENERIC, "the analytic Hessian: "//trim(cres%message))
         !$acc update self(u, bv)
         job%cols%u(:, k0 + 1:k0 + ncol) = reshape(u, [nvirt*nocc, ncol])
         job%cols%v(:, k0 + 1:k0 + ncol) = reshape(bv - cres%residual, [nvirt*nocc, ncol])
         !$acc exit data delete(u)
         call job%steps%step_off(lp, STEP_CPHF, tc)
      end if
      !$acc exit data delete(bv)
   end subroutine perturb_batch

   subroutine derivative_matrices(job, b, eri, lp, a0, a1, fmo, smo)
      !! F^x and S^x of atoms a0..a1 at fixed density, all orbitals by occupied:
      !! fmo, smo (nmo, nocc, 3 (a1-a0+1)), zero on entry.
      type(hess_job_t), intent(inout) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: a0, a1
      real(dp), intent(inout) :: fmo(job%nmo, job%nocc, 3*(a1 - a0 + 1)), smo(job%nmo, job%nocc, 3*(a1 - a0 + 1))
      type(timer_type) :: tc
      real(dp), allocatable :: fx(:, :, :, :), ds(:, :, :)
      integer :: slot(b%natm)
      integer :: ns, a, nw
      integer(int64) :: nkept
      logical :: split

      ns = a1 - a0 + 1
      nw = eri%nao_w
      ! The one-electron matrices are over b's functions, the two-electron ones over the
      ! engine's. The same functions unless the engine split a contraction; then one buffer
      ! and one transformation serve both.
      split = eri%dec%active
      slot = 0
      do a = a0, a1
         slot(a) = a - a0 + 1
      end do

      call job%steps%step_on(lp, STEP_FX_1E, tc)
      allocate (fx(b%nao, b%nao, 3, ns), ds(b%nao, b%nao, 3))
      !$acc enter data create(fx, ds)
      call clear(size(fx, kind=int64), fx)
      call clear(size(ds, kind=int64), ds)
      call hess_integrals_core_matrices(b, job%pl, slot, ns, fx, ds)
      call job%steps%step_off(lp, STEP_FX_1E, tc)
      call job%steps%step_on(lp, STEP_MO, tc)
      call overlap_to_mo(job, b, lp, ds, a0, a1, smo)
      !$acc exit data delete(ds)
      deallocate (ds)
      if (split) then
         call fold_to_mo(lp, b%nao, job%nocc, job%nmo, 3*ns, job%c, fx, fmo)
         !$acc exit data delete(fx)
         deallocate (fx)
         allocate (fx(nw, nw, 3, ns))
         !$acc enter data create(fx)
         call clear(size(fx, kind=int64), fx)
      end if
      call job%steps%step_off(lp, STEP_MO, tc)

      call job%steps%step_on(lp, STEP_FX_2E, tc)
      call hess_integrals_fock_matrices(eri, job%dw, b%natm, slot, ns, fx, nkept)
      job%res%nkept_fx = job%res%nkept_fx + nkept
      call job%steps%step_off(lp, STEP_FX_2E, tc)
      call job%steps%step_on(lp, STEP_MO, tc)
      call fold_to_mo(lp, nw, job%nocc, job%nmo, 3*ns, job%cw, fx, fmo)
      !$acc exit data delete(fx)
      deallocate (fx)
      call job%steps%step_off(lp, STEP_MO, tc)
   end subroutine derivative_matrices

   subroutine fold_to_mo(lp, n, nocc, nmo, ncol, c, fx, fmo)
      !! fmo(:, :, k) += C^T (M + M^T) C_occ for each half matrix M = fx(:, :, k).
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n, nocc, nmo, ncol
      real(dp), intent(in) :: c(n, nmo), fx(n, n, ncol)
      real(dp), intent(inout) :: fmo(nmo, nocc, ncol)
      real(dp), allocatable :: t(:, :)
      integer :: k
      allocate (t(n, nocc))
      !$acc enter data create(t)
      do k = 1, ncol
         call lp%gemm_mat(fx(:, :, k), c(:, 1:nocc), t)
         call lp%gemm_mat(fx(:, :, k), c(:, 1:nocc), t, transa="T", beta=1.0_dp)
         call lp%gemm_mat(c, t, fmo(:, :, k), transa="T", beta=1.0_dp)
      end do
      !$acc exit data delete(t)
   end subroutine fold_to_mo

   subroutine overlap_to_mo(job, b, lp, ds, a0, a1, smo)
      !! S^x of atoms a0..a1, C^T S^x C_occ. An atom's S^x is its rows of `ds` plus the
      !! transpose, so only those rows of C and of ds C enter: gathered into buffers of one
      !! size, zero below the atom's own count.
      type(hess_job_t), intent(in) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: a0, a1
      real(dp), intent(in) :: ds(b%nao, b%nao, 3)
      real(dp), intent(inout) :: smo(job%nmo, job%nocc, 3*(a1 - a0 + 1))
      real(dp), allocatable :: dsc(:, :, :), ca(:, :), da(:, :)
      integer, allocatable :: rows(:, :), nrow(:)
      integer :: a, x, k, sh, m, nr
      allocate (nrow(b%natm), source=0)
      do sh = 1, b%nshell
         nrow(b%sh_at(sh)) = nrow(b%sh_at(sh)) + (b%sh_l(sh) + 1)*(b%sh_l(sh) + 2)/2
      end do
      nr = max(1, maxval(nrow))
      allocate (rows(nr, b%natm), source=0)
      nrow = 0
      do sh = 1, b%nshell
         a = b%sh_at(sh)
         do m = 0, (b%sh_l(sh) + 1)*(b%sh_l(sh) + 2)/2 - 1
            nrow(a) = nrow(a) + 1
            rows(nrow(a), a) = b%sh_ao(sh) + m
         end do
      end do
      allocate (dsc(b%nao, job%nmo, 3), ca(nr, job%nmo), da(nr, job%nmo))
      !$acc enter data create(dsc, ca, da) copyin(rows)
      do x = 1, 3
         call lp%gemm_mat(ds(:, :, x), job%c, dsc(:, :, x))
      end do
      do a = a0, a1
         call gather_rows(b%nao, job%nmo, nr, rows(:, a), job%c, ca)
         do x = 1, 3
            k = 3*(a - a0) + x
            call gather_rows(b%nao, job%nmo, nr, rows(:, a), dsc(:, :, x), da)
            call lp%gemm_mat(ca, da(:, 1:job%nocc), smo(:, :, k), transa="T")
            call lp%gemm_mat(da, ca(:, 1:job%nocc), smo(:, :, k), transa="T", beta=1.0_dp)
         end do
      end do
      !$acc exit data delete(dsc, ca, da, rows)
   end subroutine overlap_to_mo

   subroutine response_potential(job, b, eri, lp, ncol, smo, gmo)
      !! gmo(:, :, k) = C^T G[D^x] C_occ, D^x = -2 C_o S^x_oo C_o^T the density the
      !! orthonormality of the moving basis imposes. Not a ground-state density, so it does
      !! not drive the screen (as in trc_cphf).
      type(hess_job_t), intent(in) :: job
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: ncol
      real(dp), intent(in) :: smo(job%nmo, job%nocc, ncol)
      real(dp), intent(inout) :: gmo(job%nmo, job%nocc, ncol)
      real(dp), allocatable :: d(:, :, :), g(:, :, :), t(:, :), work(:), soo(:, :)
      type(trc_fock_options_t) :: fopts
      integer :: k0, k, n, nmax, nocc
      nocc = job%nocc
      nmax = min(job%nfock, ncol)
      allocate (d(b%nao, b%nao, nmax), g(b%nao, b%nao, nmax), t(b%nao, nocc), work(eri%fock_work_size(nmax)), &
                soo(nocc, nocc))
      !$acc enter data create(d, g, t, work, soo)
      fopts = trc_fock_options_t(k_scale=1.0_dp, j_scale=1.0_dp, density_screen=.false.)
      do k0 = 0, ncol - 1, nmax
         n = min(nmax, ncol - k0)
         do k = 1, n
            call occupied_block(job%nmo, nocc, smo(:, :, k0 + k), soo)
            call lp%gemm_mat(job%c(:, 1:nocc), soo, t)
            call lp%gemm_mat(t, job%c(:, 1:nocc), d(:, :, k), transb="T", alpha=-2.0_dp)
         end do
         call eri%fock_resident_many_lent(b, n, d, g, fopts, work)
         do k = 1, n
            call lp%gemm_mat(g(:, :, k), job%c(:, 1:nocc), t)
            call lp%gemm_mat(job%c, t, gmo(:, :, k0 + k), transa="T")
         end do
      end do
      !$acc exit data delete(d, g, t, work, soo)
   end subroutine response_potential

   subroutine column_products(lp, m, ncol, alpha, a, b, p)
      !! p += alpha A^T B over host columns, on the device in square blocks of as many columns
      !! as its memory holds twice.
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: m, ncol
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: a(m, ncol), b(m, ncol)
      real(dp), intent(inout) :: p(ncol, ncol)
      real(dp), allocatable :: ablk(:, :), bblk(:, :), pblk(:, :)
      real(dp) :: free
      integer :: nb, i0, j0, ni, nj
      nb = ncol
      free = real(device_memory_free_bytes(), dp)
      if (free >= 0.0_dp) nb = int(max(1.0_dp, min(real(ncol, dp), SCF_HESS_MEMORY_SHARE*free/(2.0_dp*8.0_dp*(m + ncol)))))
      allocate (ablk(m, nb), bblk(m, nb), pblk(nb, nb))
      !$acc enter data create(ablk, bblk, pblk)
      do j0 = 0, ncol - 1, nb
         nj = min(nb, ncol - j0)
         bblk(:, 1:nj) = b(:, j0 + 1:j0 + nj)
         !$acc update device(bblk)
         do i0 = 0, ncol - 1, nb
            ni = min(nb, ncol - i0)
            ablk(:, 1:ni) = a(:, i0 + 1:i0 + ni)
            !$acc update device(ablk)
            call lp%gemm("T", "N", ni, nj, m, alpha, ablk, m, bblk, m, 0.0_dp, pblk, nb)
            !$acc update self(pblk)
            p(i0 + 1:i0 + ni, j0 + 1:j0 + nj) = p(i0 + 1:i0 + ni, j0 + 1:j0 + nj) + pblk(1:ni, 1:nj)
         end do
      end do
      !$acc exit data delete(ablk, bblk, pblk)
   end subroutine column_products

   subroutine scf_hess_nuclear_repulsion(b, h)
      !! The nuclear repulsion's second derivatives, added to h. Host.
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(inout) :: h(3*b%natm, 3*b%natm)
      integer :: i, j, x, y, ix, jy
      real(dp) :: d(3)
      real(dp) :: r, t
      do j = 1, b%natm
         do i = 1, b%natm
            if (i == j .or. b%at_z(i)*b%at_z(j) == 0.0_dp) cycle
            d = b%at_r(:, i) - b%at_r(:, j)
            r = norm2(d)
            do y = 1, 3
               jy = 3*(j - 1) + y
               do x = 1, 3
                  ix = 3*(i - 1) + x
                  t = 3.0_dp*d(x)*d(y)/r**5
                  if (x == y) t = t - 1.0_dp/r**3
                  t = t*b%at_z(i)*b%at_z(j)
                  h(ix, jy) = h(ix, jy) - t
                  h(ix, 3*(i - 1) + y) = h(ix, 3*(i - 1) + y) + t
               end do
            end do
         end do
      end do
   end subroutine scf_hess_nuclear_repulsion

   ! The elementwise device loops, each over explicit-shape dummies: a loop that names a
   ! derived type's component makes nvfortran map the whole object.

   subroutine clear(n, a)
      integer(int64), intent(in) :: n
      real(dp), intent(inout) :: a(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         a(i) = 0.0_dp
      end do
   end subroutine clear

   subroutine gather_rows(n, ncol, nr, rows, a, g)
      !! g(i, :) = a(rows(i), :), zero where rows(i) is 0.
      integer, intent(in) :: n, ncol, nr
      integer, intent(in) :: rows(nr)
      real(dp), intent(in) :: a(n, ncol)
      real(dp), intent(inout) :: g(nr, ncol)
      integer :: ij, i, j
      do concurrent(ij=0:nr*ncol - 1) local(i, j)
         j = ij/nr + 1
         i = ij - (j - 1)*nr + 1
         if (rows(i) > 0) then
            g(i, j) = a(rows(i), j)
         else
            g(i, j) = 0.0_dp
         end if
      end do
   end subroutine gather_rows

   subroutine occupied_block(nmo, nocc, s, soo)
      integer, intent(in) :: nmo, nocc
      real(dp), intent(in) :: s(nmo, nocc)
      real(dp), intent(inout) :: soo(nocc, nocc)
      integer :: ij, i, j
      do concurrent(ij=0:nocc*nocc - 1) local(i, j)
         j = ij/nocc + 1
         i = ij - (j - 1)*nocc + 1
         soo(i, j) = s(i, j)
      end do
   end subroutine occupied_block

   subroutine right_hand_sides(nmo, nocc, nvirt, ncol, eps, f, s, g, bv, s_oo, q)
      !! B, S_oo and Q (module header) from the three MO matrices.
      integer, intent(in) :: nmo, nocc, nvirt, ncol
      real(dp), intent(in) :: eps(nmo), f(nmo, nocc, ncol), s(nmo, nocc, ncol), g(nmo, nocc, ncol)
      real(dp), intent(inout) :: bv(nvirt, nocc, ncol), s_oo(nocc, nocc, ncol), q(nocc, nocc, ncol)
      integer(int64) :: flat
      integer :: p, i, k
      do concurrent(flat=0:int(nmo, int64)*nocc*ncol - 1) local(p, i, k)
         k = int(flat/(int(nmo, int64)*nocc)) + 1
         i = int(mod(flat/nmo, int(nocc, int64))) + 1
         p = int(mod(flat, int(nmo, int64))) + 1
         if (p > nocc) then
            bv(p - nocc, i, k) = f(p, i, k) - eps(i)*s(p, i, k) + g(p, i, k)
         else
            s_oo(p, i, k) = s(p, i, k)
            q(p, i, k) = f(p, i, k) + 0.5_dp*g(p, i, k) - 0.5_dp*(eps(p) + eps(i))*s(p, i, k)
         end if
      end do
   end subroutine right_hand_sides

end module trc_scf_hess
