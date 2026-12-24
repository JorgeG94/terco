module trc_hess_integrals
   !!
   !! The integral launches of the analytic Hessian, over the generated kernels
   !! (scripts/gen_hess.py). Two jobs, each for one- and two-electron integrals:
   !!
   !!   second derivatives contracted with the density, straight into the Hessian
   !!     (hess_integrals_one_electron, hess_integrals_two_electron), and
   !!   first derivatives digested into the derivative Fock matrices of a batch of atoms
   !!     (hess_integrals_core_matrices, hess_integrals_fock_matrices).
   !!
   !! Both write HALF of a symmetric result: the caller adds the transpose.
   !!
   !! Items and ownership. The two-electron item is a shell quartet, from the gradient's own
   !! launch plan (one launch per angular-momentum class, screened and compacted first). A
   !! quartet adds to 78 Hessian elements or to six Fock blocks per atom, with one atomic per
   !! element after folding privately. The one-electron item is a shell pair; it owns its block
   !! of every matrix, so the matrices need no atomics.
   !!
   !! Screening is the gradient's single-block test, Q_ab Q_cd max(4 D_ab, 4 D_cd, D_ac, D_ad,
   !! D_bc, D_bd) > thresh. For the derivative Fock matrices that is the right density factor.
   !! For the second derivatives, whose Gamma is a product of two blocks, it is conservative.
   !! The Schwarz product bounds the integrals and not their derivatives, so the bound is not
   !! rigorous: HESS_THRESH_MARGIN tightens it.
   !!
   use pic_types, only: dp, int32, int64
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_bins, only: trc_bin_plan_t
   use trc_eri, only: trc_eri_t
   use trc_hess_kernels, only: hess2_d2_dispatch, hess2_fx_dispatch, hess1_d2_dispatch, hess1_fx_dispatch, &
                               hessp_d2_dispatch, hessp_fx_dispatch, hessp_dv_dispatch, &
                               TRC_HESS_LMAX
   use trc_pcm, only: pcm_surface_t
   use trc_rys_select, only: rys_select_tables_init
   implicit none
   private
   public :: hess_integrals_one_electron, hess_integrals_two_electron
   public :: hess_integrals_core_matrices, hess_integrals_fock_matrices
   public :: hess_integrals_point_second, hess_integrals_point_matrices, hess_integrals_point_potential
   public :: hess_integrals_pair_classes, hess_integrals_pair_class
   public :: TRC_HESS_LMAX, HESS_THRESH_MARGIN, trc_hess_operator_t

   type :: trc_hess_operator_t
      !! What a two-electron launch is of: F = j J[D] - k K[D]/2 over erf(omega r12)/r12, or
      !! 1/r12 at omega = 0.
      real(dp) :: j = 1.0_dp, k = 1.0_dp, omega = 0.0_dp
   end type trc_hess_operator_t

   real(dp), parameter :: HESS_THRESH_MARGIN = 0.1_dp
   !! Multiplies the engine's threshold in the quartet screen and the primitive cut.

   integer, parameter :: CLASS_RADIX = 11
   !! trc_grad's GCLASS_RADIX, the radix of the plan's class key.

   integer(int64), parameter :: COMPACT_CAP = 2_int64**25
   !! Work items screened per batch: bounds the survivor list (three 4-byte integers each,
   !! about 400 MB), as trc_grad's GRAD_COMPACT_CAP.

   type :: survivors_t
      !! The quartets of one batch that pass the screens, by plan segment and
      !! position in its bra and ket pair lists. Device-resident.
      integer :: nmax = 0
      integer(int64) :: n = 0
      integer, allocatable :: seg(:), iab(:), icd(:)
   end type survivors_t

   type :: quartet_job_t
      !! What one walk over the quartets forms, and its cuts.
      logical :: second = .false.
      !! The second derivatives into the Hessian; else the derivative Fock matrices.
      integer :: natm = 0, ns = 1, nf = 1
      !! Atoms, atoms with a matrix, and the matrices' order.
      real(dp) :: jfac = 1.0_dp, kfac = 1.0_dp, omega = 0.0_dp
      !! trc_hess_operator_t's.
      real(dp) :: thresh = 0.0_dp, pcut = 0.0_dp
      !! The quartet screen and the primitive cut.
      integer, allocatable :: slot(:)
      !! (natm) the matrix each atom's derivatives go to, 0 for none.
   end type quartet_job_t

   integer, parameter :: RUNLEN = 32
   !! Work items one iteration of the screen takes: a warp's worth, one atomic per run (gen_rys_grad.py).

contains

   subroutine hess_integrals_two_electron(eri, dmat, natm, hess, nkept, op)
      !! The two-electron second derivatives at fixed density of 1/2 Tr D F[D], half of them
      !! (H = hess + hess^T), added to `hess`.
      type(trc_eri_t), intent(inout) :: eri
      real(dp), intent(in) :: dmat(eri%nao_w, eri%nao_w)
      !! The density in the engine's working basis, device-resident.
      integer, intent(in) :: natm
      real(dp), intent(inout) :: hess(3, natm, 3, natm)
      !! Device-resident.
      integer(int64), intent(out) :: nkept
      type(trc_hess_operator_t), intent(in) :: op
      type(quartet_job_t) :: job
      real(dp) :: unused(1, 1, 3, 1)
      job%second = .true.
      job%natm = natm
      job%jfac = op%j
      job%kfac = op%k
      job%omega = op%omega
      allocate (job%slot(natm), source=1)
      call walk_quartets(eri, dmat, job, hess, unused, nkept)
   end subroutine hess_integrals_two_electron

   subroutine hess_integrals_fock_matrices(eri, dmat, natm, slot, ns, fx, nkept, op)
      !! The derivative two-electron Fock matrices F^x at fixed density, half of each
      !! (F^x = fx + fx^T), added to `fx` for the atoms with slot(atom) = 1..ns.
      type(trc_eri_t), intent(inout) :: eri
      real(dp), intent(in) :: dmat(eri%nao_w, eri%nao_w)
      integer, intent(in) :: natm, ns
      integer, intent(in) :: slot(natm)
      !! Host. The matrix each atom's derivatives go to, 0 for an atom outside the batch.
      real(dp), intent(inout) :: fx(eri%nao_w, eri%nao_w, 3, ns)
      !! Device-resident, in the engine's working basis.
      integer(int64), intent(out) :: nkept
      type(trc_hess_operator_t), intent(in) :: op
      type(quartet_job_t) :: job
      real(dp) :: unused(3, 1, 3, 1)
      job%natm = natm
      job%jfac = op%j
      job%kfac = op%k
      job%omega = op%omega
      job%ns = ns
      job%nf = eri%nao_w
      allocate (job%slot, source=slot)
      call walk_quartets(eri, dmat, job, unused, fx, nkept)
   end subroutine hess_integrals_fock_matrices

   subroutine walk_quartets(eri, dmat, job, hess, fx, nkept)
      !! The gradient's walk (trc_grad's grad_classes): one plan sorted by class, and per class
      !! run batches of at most COMPACT_CAP work items, each screened into a survivor list the
      !! class kernel then runs over. `job%second` picks which of the two results is formed; the
      !! other one's array is a dummy the kernels never see.
      type(trc_eri_t), intent(inout) :: eri
      real(dp), intent(in) :: dmat(eri%nao_w, eri%nao_w)
      type(quartet_job_t), intent(inout) :: job
      real(dp), intent(inout) :: hess(3, *)
      real(dp), intent(inout) :: fx(job%nf, job%nf, 3, job%ns)
      integer(int64), intent(out) :: nkept

      type(trc_bin_plan_t) :: plan
      type(survivors_t) :: list
      integer :: c0, c1, key, b0, b1
      integer(int64) :: w0, w1, gend

      nkept = 0
      if (maxval(eri%pairs%sh_l) > TRC_HESS_LMAX) error stop &
         "terco: trc_hess_integrals: a shell above TRC_HESS_LMAX"
      if (any(eri%pairs%sh_at == 0)) error stop &
         "terco: trc_hess_integrals: a shell centre matches no atom coordinate exactly"
      if (eri%upair) error stop "terco: trc_hess_integrals: the engine must be built without a point group"
      job%thresh = eri%thresh*HESS_THRESH_MARGIN
      ! The kernels' primitive cut sits three decades below the quartet screen, as elsewhere.
      job%pcut = job%thresh*1.0e-3_dp*eri%pcut_scale
      ! The bins were formed at the engine's own threshold; a plan at a lower one admits more
      ! bin pairs, never pairs the bins do not hold.
      call plan%build(eri%bins, job%thresh, eri%quartets%bin_pbase, .false., canonical=.true.)
      if (plan%nwork == 0) then
         call plan%release()
         return
      end if
      call plan%sort_by_class(CLASS_RADIX)
      !$acc enter data copyin(plan%sA, plan%sOA, plan%sOB, plan%sPA, plan%sPB, plan%sSA, plan%sSB, plan%sD, plan%sOff)
      !$acc enter data copyin(job%slot)
      call shell_bound(eri%pairs%nbas, eri%nao_w, eri%pairs%sh_l, eri%pairs%ao_off, dmat, eri%dsh)

      c0 = 1
      do while (c0 <= plan%nseg)
         key = plan%class_key(c0, CLASS_RADIX)
         c1 = c0
         do while (c1 < plan%nseg)
            if (plan%class_key(c1 + 1, CLASS_RADIX) /= key) exit
            c1 = c1 + 1
         end do
         b0 = c0
         do while (b0 <= c1)
            b1 = b0
            do while (b1 < c1)
               if (plan%sOff(b1 + 2) - plan%sOff(b0) > COMPACT_CAP) exit
               b1 = b1 + 1
            end do
            w0 = plan%sOff(b0) + 1
            gend = plan%sOff(b1 + 1)
            ! More than one window only for a single segment above the cap.
            do while (w0 <= gend)
               w1 = min(gend, w0 + COMPACT_CAP - 1)
               call survivors_begin(list, int(w1 - w0 + 1))
               call screen_window(eri, plan, b0, b1, w0, w1, job, list)
               nkept = nkept + list%n
               if (list%n > 0) call launch_class(eri, plan, key, list, job, dmat, hess, fx)
               call survivors_end(list)
               w0 = w1 + 1
            end do
            b0 = b1 + 1
         end do
         c0 = c1 + 1
      end do

      !$acc exit data delete(job%slot)
      !$acc exit data delete(plan%sA, plan%sOA, plan%sOB, plan%sPA, plan%sPB, plan%sSA, plan%sSB, plan%sD, plan%sOff)
      call plan%release()
   end subroutine walk_quartets

   subroutine launch_class(eri, plan, key, list, job, dmat, hess, fx)
      !! One batch of survivors through its class kernel.
      type(trc_eri_t), intent(in) :: eri
      type(trc_bin_plan_t), intent(in) :: plan
      type(survivors_t), intent(in) :: list
      type(quartet_job_t), intent(in) :: job
      integer, intent(in) :: key
      real(dp), intent(in) :: dmat(eri%nao_w, eri%nao_w)
      real(dp), intent(inout) :: hess(3, *)
      real(dp), intent(inout) :: fx(job%nf, job%nf, 3, job%ns)
      if (job%second) then
         call hess2_d2_dispatch(key, list%n, list%seg, list%iab, list%icd, plan%nseg, plan%sOA, plan%sOB, &
                                plan%sPA, plan%sPB, plan%sSA, plan%sSB, plan%sD, &
                                eri%bins%npair, eri%bins%sp_i, eri%bins%sp_j, job%pcut, job%jfac, job%kfac, job%omega, &
                                eri%pairs%nbas, eri%nao_w, eri%pairs%ao_off, eri%pairs%sh_at, job%natm, &
                                eri%quartets%nqp, eri%quartets%z, eri%quartets%c, eri%quartets%a, &
                                eri%quartets%px, eri%quartets%py, eri%quartets%pz, &
                                eri%quartets%ax, eri%quartets%ay, eri%quartets%az, &
                                eri%quartets%abx, eri%quartets%aby, eri%quartets%abz, eri%quartets%n, dmat, hess)
      else
         call hess2_fx_dispatch(key, list%n, list%seg, list%iab, list%icd, plan%nseg, plan%sOA, plan%sOB, &
                                plan%sPA, plan%sPB, plan%sSA, plan%sSB, plan%sD, &
                                eri%bins%npair, eri%bins%sp_i, eri%bins%sp_j, job%pcut, job%jfac, job%kfac, job%omega, &
                                eri%pairs%nbas, eri%nao_w, eri%pairs%ao_off, eri%pairs%sh_at, job%natm, &
                                eri%quartets%nqp, eri%quartets%z, eri%quartets%c, eri%quartets%a, &
                                eri%quartets%px, eri%quartets%py, eri%quartets%pz, &
                                eri%quartets%ax, eri%quartets%ay, eri%quartets%az, &
                                eri%quartets%abx, eri%quartets%aby, eri%quartets%abz, eri%quartets%n, dmat, &
                                job%slot, job%ns, fx)
      end if
   end subroutine launch_class

   subroutine survivors_begin(list, nmax)
      type(survivors_t), intent(inout) :: list
      integer, intent(in) :: nmax
      list%nmax = nmax
      list%n = 0
      allocate (list%seg(nmax), list%iab(nmax), list%icd(nmax))
      !$acc enter data create(list%seg, list%iab, list%icd)
   end subroutine survivors_begin

   subroutine survivors_end(list)
      type(survivors_t), intent(inout) :: list
      !$acc exit data delete(list%seg, list%iab, list%icd)
      deallocate (list%seg, list%iab, list%icd)
   end subroutine survivors_end

   subroutine screen_window(eri, plan, lo, hi, w0, w1, job, list)
      !! Survivors of the work items w0..w1, which lie in segments lo..hi.
      type(trc_eri_t), intent(in) :: eri
      type(trc_bin_plan_t), intent(in) :: plan
      integer, intent(in) :: lo, hi
      integer(int64), intent(in) :: w0, w1
      type(quartet_job_t), intent(in) :: job
      type(survivors_t), intent(inout) :: list
      integer(int64) :: ctr(1)
      !! One element, not a scalar: see trc_grad's grad_classes on nvfortran's atomic capture.
      ctr(1) = 0_int64
      !$acc enter data copyin(ctr)
      call screen_launch(lo, hi, w0, w1, plan%nseg, plan%sOff, plan%sA, plan%sOA, plan%sOB, plan%sD, &
                         eri%bins%npair, eri%bins%sp_i, eri%bins%sp_j, eri%bins%sp_q, job%thresh, job%jfac, eri%dsh, &
                         eri%pairs%nbas, eri%pairs%sh_at, job%natm, job%slot, &
                         list%nmax, list%seg, list%iab, list%icd, ctr)
      !$acc update host(ctr)
      !$acc exit data delete(ctr)
      list%n = ctr(1)
   end subroutine screen_window

   subroutine screen_launch(lo, hi, w0, w1, nseg, sOff, sA, sOA, sOB, sD, npair, sp_i, sp_j, sp_q, thresh, jfac, dsh, &
                            nbas, sh_at, natm, slot, nmax, out_seg, out_iab, out_icd, ctr)
      integer, intent(in) :: lo, hi, nseg, npair, nbas, natm, nmax
      integer(int64), intent(in) :: w0, w1
      integer(int64), intent(in) :: sOff(nseg + 1)
      integer, intent(in) :: sA(nseg), sOA(nseg), sOB(nseg)
      logical, intent(in) :: sD(nseg)
      integer, intent(in) :: sp_i(npair), sp_j(npair), sh_at(nbas), slot(natm)
      real(dp), intent(in) :: sp_q(npair), dsh(nbas, nbas)
      real(dp), intent(in) :: thresh, jfac
      integer, intent(inout) :: out_seg(nmax), out_iab(nmax), out_icd(nmax)
      integer(int64), intent(inout) :: ctr(1)
      integer(int64) :: nchunks, c
      nchunks = (w1 - w0 + RUNLEN)/RUNLEN
      do concurrent(c=1:nchunks)
         call screen_chunk(w0 + (c - 1)*RUNLEN, min(w1, w0 + c*RUNLEN - 1), lo, hi, nseg, sOff, sA, sOA, sOB, sD, &
                           npair, sp_i, sp_j, sp_q, thresh, jfac, dsh, nbas, sh_at, natm, slot, &
                           nmax, out_seg, out_iab, out_icd, ctr)
      end do
   end subroutine screen_launch

   pure subroutine screen_chunk(g0, g1, lo, hi, nseg, sOff, sA, sOA, sOB, sD, npair, sp_i, sp_j, sp_q, thresh, jfac, dsh, &
                                nbas, sh_at, natm, slot, nmax, out_seg, out_iab, out_icd, ctr)
      !! The gradient's screen (rysgi*_screen_chunk in gen_rys_grad.py, whose decode this is),
      !! plus: a quartet with no atom in the batch is dropped.
      !$acc routine seq
      integer(int64), intent(in) :: g0, g1
      integer, intent(in) :: lo, hi, nseg, npair, nbas, natm, nmax
      integer(int64), intent(in) :: sOff(nseg + 1)
      integer, intent(in) :: sA(nseg), sOA(nseg), sOB(nseg)
      logical, intent(in) :: sD(nseg)
      integer, intent(in) :: sp_i(npair), sp_j(npair), sh_at(nbas), slot(natm)
      real(dp), intent(in) :: sp_q(npair), dsh(nbas, nbas)
      real(dp), intent(in) :: thresh, jfac
      integer, intent(inout) :: out_seg(nmax), out_iab(nmax), out_icd(nmax)
      integer(int64), intent(inout) :: ctr(1)
      integer :: p, q, mid, seg, iab, icd, si, sj, sk, sl, ia, ja, ka, la, nlocal, j
      integer :: loc_seg(RUNLEN), loc_iab(RUNLEN), loc_icd(RUNLEN)
      integer(int64) :: gt, u, nsa, kx, slot0
      real(dp) :: qcut, dmax
      nlocal = 0
      do gt = g0, g1
         p = lo
         q = hi
         do while (p < q)
            mid = (p + q + 1)/2
            if (sOff(mid) < gt) then
               p = mid
            else
               q = mid - 1
            end if
         end do
         seg = p
         u = gt - sOff(seg) - 1
         nsa = int(sA(seg), int64)
         if (sD(seg)) then
            kx = int((real(2*nsa + 1, dp) - sqrt(real(2*nsa + 1, dp)**2 - 8.0_dp*real(u, dp)))/2.0_dp, int64)
            if (kx < 0) kx = 0
            do while (kx > 0)
               if ((kx*(2*nsa + 1) - kx*kx)/2 <= u) exit
               kx = kx - 1
            end do
            do while (((kx + 1)*(2*nsa + 1) - (kx + 1)*(kx + 1))/2 <= u)
               kx = kx + 1
            end do
            icd = int(kx) + 1
            iab = icd + int(u - (kx*(2*nsa + 1) - kx*kx)/2)
         else
            icd = int(u/nsa) + 1
            iab = int(u - (icd - 1)*nsa) + 1
         end if
         qcut = sp_q(sOA(seg) + iab)*sp_q(sOB(seg) + icd)
         if (qcut <= thresh) cycle
         si = sp_i(sOA(seg) + iab)
         sj = sp_j(sOA(seg) + iab)
         sk = sp_i(sOB(seg) + icd)
         sl = sp_j(sOB(seg) + icd)
         dmax = max(4.0_dp*jfac*dsh(si, sj), 4.0_dp*jfac*dsh(sk, sl), dsh(si, sk), dsh(si, sl), dsh(sj, sk), dsh(sj, sl))
         if (qcut*dmax <= thresh) cycle
         ia = sh_at(si)
         ja = sh_at(sj)
         ka = sh_at(sk)
         la = sh_at(sl)
         ! One atom: translationally invariant on its own, every derivative is zero.
         if (ia == ja .and. ia == ka .and. ia == la) cycle
         if (slot(ia) == 0 .and. slot(ja) == 0 .and. slot(ka) == 0 .and. slot(la) == 0) cycle
         nlocal = nlocal + 1
         loc_seg(nlocal) = seg
         loc_iab(nlocal) = iab
         loc_icd(nlocal) = icd
      end do
      if (nlocal > 0) then
         !$acc atomic capture
         slot0 = ctr(1)
         ctr(1) = ctr(1) + nlocal
         !$acc end atomic
         do j = 1, nlocal
            out_seg(slot0 + j) = loc_seg(j)
            out_iab(slot0 + j) = loc_iab(j)
            out_icd(slot0 + j) = loc_icd(j)
         end do
      end if
   end subroutine screen_chunk

   subroutine shell_bound(nbas, nao, sh_l, ao_off, dmat, dsh)
      !! dsh(i, j) = max |D| over the block of shells i and j, on the device.
      integer, intent(in) :: nbas, nao
      integer, intent(in) :: sh_l(nbas), ao_off(nbas)
      real(dp), intent(in) :: dmat(nao, nao)
      real(dp), intent(inout) :: dsh(nbas, nbas)
      integer :: ij, i, j, mu, nu
      real(dp) :: d
      do concurrent(ij=0:nbas*nbas - 1) local(i, j, mu, nu, d)
         j = ij/nbas + 1
         i = ij - (j - 1)*nbas + 1
         d = 0.0_dp
         do nu = ao_off(j), ao_off(j) + (sh_l(j) + 1)*(sh_l(j) + 2)/2 - 1
            do mu = ao_off(i), ao_off(i) + (sh_l(i) + 1)*(sh_l(i) + 2)/2 - 1
               d = max(d, abs(dmat(mu, nu)))
            end do
         end do
         dsh(i, j) = d
      end do
   end subroutine shell_bound

   subroutine hess_integrals_one_electron(b, pl, wmat, dmat, hess)
      !! Second derivatives of Tr D (T + V) - Tr W S at fixed D and W, half of them
      !! (H = hess + hess^T), added to `hess`. Everything device-resident.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: wmat(b%nao, b%nao), dmat(b%nao, b%nao)
      real(dp), intent(inout) :: hess(3, b%natm, 3, b%natm)
      integer, allocatable :: pairs(:, :), off(:, :)
      integer :: la, lb, pair_class
      call hess_integrals_pair_classes(b, pl, pairs, off)
      !$acc enter data copyin(pairs)
      do la = 0, TRC_HESS_LMAX
         do lb = 0, la
            pair_class = hess_integrals_pair_class(la, lb)
            if (off(2, pair_class) == 0) cycle
            call hess1_d2_dispatch(la, lb, off(2, pair_class), pairs(1, off(1, pair_class) + 1), &
                                   b%nshell, b%nao, b%natm, b%maxnp, b%sh_np, b%sh_ao, b%sh_at, b%sh_e, b%sh_c, &
                                   b%sh_r, b%at_z, b%at_r, wmat, dmat, hess)
         end do
      end do
      !$acc exit data delete(pairs)
   end subroutine hess_integrals_one_electron

   subroutine hess_integrals_core_matrices(b, pl, slot, ns, fx, ds)
      !! The derivative core Hamiltonians (T + V)^x of the batch, half of each
      !! (h^x = fx + fx^T), added to `fx`, and the overlap's bra derivative
      !! ds(mu, nu, x) = d<mu|nu>/dR_x(centre of mu), written for the listed pairs
      !! only: the caller clears it. S^x of an atom is
      !! ds restricted to the atom's rows, plus the transpose.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      integer, intent(in) :: ns
      integer, intent(in) :: slot(b%natm)
      !! Host, as in hess_integrals_fock_matrices.
      real(dp), intent(inout) :: fx(b%nao, b%nao, 3, ns), ds(b%nao, b%nao, 3)
      !! Device-resident.
      integer, allocatable :: pairs(:, :), off(:, :)
      integer :: la, lb, pair_class
      call hess_integrals_pair_classes(b, pl, pairs, off)
      !$acc enter data copyin(pairs, slot)
      do la = 0, TRC_HESS_LMAX
         do lb = 0, la
            pair_class = hess_integrals_pair_class(la, lb)
            if (off(2, pair_class) == 0) cycle
            call hess1_fx_dispatch(la, lb, off(2, pair_class), pairs(1, off(1, pair_class) + 1), &
                                   b%nshell, b%nao, b%natm, b%maxnp, b%sh_np, b%sh_ao, b%sh_at, b%sh_e, b%sh_c, &
                                   b%sh_r, b%at_z, b%at_r, slot, ns, fx, ds)
         end do
      end do
      !$acc exit data delete(pairs, slot)
   end subroutine hess_integrals_core_matrices

   subroutine hess_integrals_point_second(b, pl, surface, pt_q, dmat, hess)
      !! Second derivatives of -sum_k pt_q(k) Tr D <erf(zeta_k r_k)/r_k> at fixed D and charges, half of them,
      !! added to `hess`. A point moves with its parent atom, whose points are consecutive.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(pcm_surface_t), intent(in) :: surface
      real(dp), intent(in) :: pt_q(surface%n_points), dmat(b%nao, b%nao)
      real(dp), intent(inout) :: hess(3, b%natm, 3, b%natm)
      integer, allocatable :: pairs(:, :), off(:, :)
      integer :: la, lb, pair_class
      call hess_integrals_pair_classes(b, pl, pairs, off)
      !$acc enter data copyin(pairs)
      do la = 0, TRC_HESS_LMAX
         do lb = 0, la
            pair_class = hess_integrals_pair_class(la, lb)
            if (off(2, pair_class) == 0) cycle
            call hessp_d2_dispatch(la, lb, off(2, pair_class), pairs(1, off(1, pair_class) + 1), &
                                   b%nshell, b%nao, b%natm, b%maxnp, b%sh_np, b%sh_ao, b%sh_at, b%sh_e, b%sh_c, &
                                   b%sh_r, surface%n_points, surface%coords, surface%zeta, surface%parent, pt_q, dmat, hess)
         end do
      end do
      !$acc exit data delete(pairs)
   end subroutine hess_integrals_point_second

   subroutine hess_integrals_point_matrices(b, pl, surface, pt_q, slot, ns, fx)
      !! First derivatives of the matrix -sum_k pt_q(k) <erf(zeta_k r_k)/r_k> at fixed charges, half of each,
      !! added to the batch's `fx`.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(pcm_surface_t), intent(in) :: surface
      real(dp), intent(in) :: pt_q(surface%n_points)
      integer, intent(in) :: ns
      integer, intent(in) :: slot(b%natm)
      !! Host, as in hess_integrals_fock_matrices.
      real(dp), intent(inout) :: fx(b%nao, b%nao, 3, ns)
      integer, allocatable :: pairs(:, :), off(:, :)
      integer :: la, lb, pair_class
      call hess_integrals_pair_classes(b, pl, pairs, off)
      !$acc enter data copyin(pairs, slot)
      do la = 0, TRC_HESS_LMAX
         do lb = 0, la
            pair_class = hess_integrals_pair_class(la, lb)
            if (off(2, pair_class) == 0) cycle
            call hessp_fx_dispatch(la, lb, off(2, pair_class), pairs(1, off(1, pair_class) + 1), &
                                   b%nshell, b%nao, b%natm, b%maxnp, b%sh_np, b%sh_ao, b%sh_at, b%sh_e, b%sh_c, &
                                   b%sh_r, surface%n_points, surface%coords, surface%zeta, surface%parent, pt_q, slot, ns, fx)
         end do
      end do
      !$acc exit data delete(pairs, slot)
   end subroutine hess_integrals_point_matrices

   subroutine hess_integrals_point_potential(b, pl, surface, dmat, dv)
      !! dv(k, x, atom) += the derivatives of the electrons' potential -Tr D <erf(zeta_k r_k)/r_k>.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(pcm_surface_t), intent(in) :: surface
      real(dp), intent(in) :: dmat(b%nao, b%nao)
      real(dp), intent(inout) :: dv(surface%n_points, 3, b%natm)
      integer, allocatable :: pairs(:, :), off(:, :)
      integer :: la, lb, pair_class
      call hess_integrals_pair_classes(b, pl, pairs, off)
      !$acc enter data copyin(pairs)
      do la = 0, TRC_HESS_LMAX
         do lb = 0, la
            pair_class = hess_integrals_pair_class(la, lb)
            if (off(2, pair_class) == 0) cycle
            call hessp_dv_dispatch(la, lb, off(2, pair_class), pairs(1, off(1, pair_class) + 1), &
                                   b%nshell, b%nao, b%natm, b%maxnp, b%sh_np, b%sh_ao, b%sh_at, b%sh_e, b%sh_c, &
                                   b%sh_r, surface%n_points, surface%coords, surface%zeta, surface%parent, dmat, dv)
         end do
      end do
      !$acc exit data delete(pairs)
   end subroutine hess_integrals_point_potential

   pure integer function hess_integrals_pair_class(la, lb) result(c)
      !! The class (la|lb), la >= lb, in hess_integrals_pair_classes' numbering.
      integer, intent(in) :: la, lb
      c = la*(la + 1)/2 + lb + 1
   end function hess_integrals_pair_class

   subroutine hess_integrals_pair_classes(b, pl, pairs, off)
      !! The pair list grouped by (la|lb), the higher-l shell first in each pair:
      !! pairs(1:2, off(1, c) + 1 : off(1, c) + off(2, c)) for class c.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      integer, allocatable, intent(out) :: pairs(:, :), off(:, :)
      integer :: ncls, p, i, j, c
      if (maxval(b%sh_l) > TRC_HESS_LMAX) error stop "terco: trc_hess_integrals: a shell above TRC_HESS_LMAX"
      if (any(b%sh_at(1:b%nshell) == 0)) error stop &
         "terco: trc_hess_integrals: a shell centre matches no atom coordinate exactly"
      ! The nuclear attraction kernels read the root tables too.
      call rys_select_tables_init()
      ncls = hess_integrals_pair_class(TRC_HESS_LMAX, TRC_HESS_LMAX)
      allocate (off(2, ncls), pairs(2, max(1, pl%npair)))
      off = 0
      do p = 1, pl%npair
         i = b%sh_l(pl%p_i(p))
         j = b%sh_l(pl%p_j(p))
         c = hess_integrals_pair_class(max(i, j), min(i, j))
         off(2, c) = off(2, c) + 1
      end do
      do c = 2, ncls
         off(1, c) = off(1, c - 1) + off(2, c - 1)
      end do
      off(2, :) = 0
      do p = 1, pl%npair
         i = pl%p_i(p)
         j = pl%p_j(p)
         if (b%sh_l(i) < b%sh_l(j)) then
            i = pl%p_j(p)
            j = pl%p_i(p)
         end if
         c = hess_integrals_pair_class(b%sh_l(i), b%sh_l(j))
         off(2, c) = off(2, c) + 1
         pairs(1, off(1, c) + off(2, c)) = i
         pairs(2, off(1, c) + off(2, c)) = j
      end do
   end subroutine hess_integrals_pair_classes

end module trc_hess_integrals
