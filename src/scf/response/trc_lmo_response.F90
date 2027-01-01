module trc_lmo_response
   !! The static and imaginary-frequency polarizabilities of `trc_imagfreq`, distributed over localised orbitals: one set
   !! of dipole-dipole, dipole-quadrupole and quadrupole-quadrupole tensors per bond and lone pair, at its centroid, in
   !! the form an effective fragment potential stores.
   !!
   !!     call trc_imagfreq_solve(b, la, scf, nocc, sopts, iopts, response)
   !!     call trc_localize_boys(b, la, scf, nocc, lopts, lmo)
   !!     call trc_lmo_response_run(la, lmo, response, opts, res)
   !!
   !! **The distribution.** alpha(k, m) = -2 sum_ia h^k_ia S^m_ia is a sum over occupied orbitals, and with S and h turned
   !! by the same U it is a sum over localised ones, so each orbital's part is
   !!
   !!     share(k, m, j) = -2 sum_a (U^T h^k)_ja (U^T S^m)_ja,
   !!
   !! k the operator that measures, m the one that drives. The shares are exact, not fitted: with those of the cores
   !! (`core`) they add up to the molecule's tensor. One share is NOT symmetric in k and m, because the projector on one
   !! orbital does not commute with the response; only the sum is. Nothing here is symmetrised.
   !! The cores respond (the amplitudes hold every occupied orbital) and are then dropped, as GAMESS and metalquicha do.
   !!
   !! **The shift to the centroids** is metalquicha's (`dipole_quadrupole_block`, `qq_shift`). With R the centroid from
   !! the drives' origin, the traceless quadrupole about it is Q + M mu + constant,
   !!
   !!     M(bc, d) = -(3/2) (R_b delta_cd + R_c delta_bd) + delta_bc R_d,
   !!
   !! and with A = <<mu; mu>>, D = <<Q; mu>> and C = <<Q; Q>> of one orbital, measuring operator first,
   !!
   !!     dipquad(a, bc) = D(bc, a) - (3/2) (R_b A(c, a) + R_c A(a, b)) + delta_bc sum_d R_d A(a, d)
   !!     quadquad(bc, de) = [C + D M^T + M D^T + M A M^T](bc, de)/3
   !!
   !! `dipquad` is GAMESS's. The `quadquad` GAMESS writes per orbital is not this one: for water the elements differ
   !! by up to 0.16 of 0.8, and only the sum over the orbitals, symmetrised between the two pairs, agrees (1e-4, the
   !! file's own convergence).
   !!
   !! Two details are the convention of the files and not what substituting Q + M mu gives, for one orbital's A is not
   !! symmetric: the R_c and delta_bc terms of `dipquad` read A transposed, and `quadquad` has D^T where <<mu; Q>> would
   !! stand. So these tensors depend, a little, on the origin of the drives, that is on the masses behind the centre
   !! of mass. The error of an orbital grows with its distance from there. `exact_shift` substitutes instead, with
   !! B = <<mu; Q>>,
   !!
   !!     dipquad(a, bc) = [D + M A](bc, a),    quadquad(bc, de) = [C + D M^T + M B + M A M^T](bc, de)/3,
   !!
   !! which no choice of the origin changes. The sum over the orbitals about one point is the same in both.
   !!
   !! **Launches.** Two sets of GEMMs (U^T h once, U^T S for all drives and a batch of frequencies) and one `do concurrent`
   !! over (k, m, j, frequency), each writing one element. The shifts are a few thousand operations per orbital
   !! and frequency, on the host. A batch holds every frequency unless `memory_limit` or the device's free memory says
   !! otherwise.
   !!
   !! **Memory.** With n_d drives and n_f frequencies in a batch the device holds
   !!     8 [ (nocc nvir + nvir nlmo) n_d (1 + n_f) + nocc nlmo + n_d^2 nlmo n_f ] bytes.
   !! For 250 atoms in 6-31G(d) (475 occupied, 350 localised, 1650 virtual) that is 1.2 GB for all 13 frequencies and
   !! 0.2 GB for one; in 6-311++G(3df,2p) (6400 virtual) 4.7 and 0.7 GB. The amplitudes themselves are the caller's,
   !! 0.7 and 2.5 GB of host memory.
   !!
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_device_memory, only: device_memory_free_bytes
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_imagfreq, only: trc_imagfreq_result_t
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_localize, only: trc_lmo_t
   use trc_step_table, only: step_table_t
   use trc_tddft_df, only: DF_RESERVE
   implicit none
   private

   public :: trc_lmo_response_options_t, trc_lmo_response_t
   public :: trc_lmo_response_run, trc_lmo_response_memory_bytes, lmo_response_shift

   integer, parameter :: N_DIPOLE = 3, N_QUAD_DRIVE = 5, N_DRIVE = N_DIPOLE + N_QUAD_DRIVE, N_PAIR = 9
   !! Drives of trc_imagfreq, and the Cartesian pairs (b, c) in the order (b - 1) 3 + c.
   real(dp), parameter :: QUAD_FACTOR = 1.0_dp/3.0_dp
   !! The factor of a potential file's quadrupole-quadrupole block.
   integer, parameter :: ST_COPY = 1, ST_ROTATE = 2, ST_CONTRACT = 3, ST_HOST = 4, N_STEP = 4
   character(len=24), parameter :: STEP_NAMES(N_STEP) = [character(len=24) :: "host/device copies", "rotate h and S", &
                                                         "contract", "cores and shifts (host)"]

   type :: trc_lmo_response_options_t
      integer(int64) :: memory_limit = 0
      !! Device bytes the contraction may use; 0 asks the device for what is free. Sizes the batch of frequencies.
      integer :: host_max_pairs = 0
      !! Contract on the host when nocc nvir is at most this, as trc_imagfreq's option of that name; 0 keeps it on the
      !! device. Provisional: the crossover has not been measured on a GPU. Results agree to round-off either way.
      logical :: exact_shift = .false.
      !! The quadrupole tensors that do not depend on the drives' origin, in place of the files' convention (module header)
      logical :: verbose = .false.
      !! Log a summary and a table of the time per step.
   end type trc_lmo_response_options_t

   type :: trc_lmo_response_t
      !! Tensors per localised orbital j, in the order of the `trc_lmo_t` they were made with. In every tensor the
      !! measuring operator's index comes before the driving one's. Component order and units are metalquicha's
      !! `efp_potential_t`: plain Cartesian indices, atomic units.
      type(error_t) :: err
      integer :: nlmo = 0
      logical :: quadrupole = .false.
      !! Whether the response held the quadrupole drives; without them `dipquad` and `quadquad` are not allocated.
      real(dp) :: origin(3) = 0.0_dp
      !! The point `share` and `core` are about, bohr.
      real(dp), allocatable :: centroid(:, :)
      !! (3, nlmo) the points the tensors belong to, bohr.
      real(dp), allocatable :: freq(:), weight(:)
      !! (nfreq) the imaginary frequencies, hartree, and their quadrature weights (`trc_imagfreq`).
      real(dp), allocatable :: static_pol(:, :, :)
      !! (3, 3, nlmo) <<mu_a; mu_b>> at zero frequency, bohr^3.
      real(dp), allocatable :: dynamic_pol(:, :, :, :)
      !! (3, 3, nlmo, nfreq), bohr^3.
      real(dp), allocatable :: dipquad(:, :, :, :, :)
      !! (a, b, c, nlmo, nfreq): the quadrupole (b, c) measured, the dipole a driving, about the centroid, bohr^4.
      real(dp), allocatable :: quadquad(:, :, :, :, :, :)
      !! (a, b, c, d, nlmo, nfreq): (a, b) measured, (c, d) driving, about the centroid, with the factor 1/3, bohr^5.
      real(dp), allocatable :: share(:, :, :, :)
      !! (ndrive, ndrive, nlmo, 0:nfreq) every orbital's share about `origin`, unshifted, drives in trc_imagfreq's
      !! order x y z Q_xx Q_yy Q_xy Q_xz Q_yz. Slot 0 is static.
      real(dp), allocatable :: core(:, :, :)
      !! (ndrive, ndrive, 0:nfreq) the cores' share, all together: what the orbital sums miss of the molecule.
      integer :: batches = 0
      !! Batches of frequencies the contraction took.
      real(dp) :: seconds = 0.0_dp
   end type trc_lmo_response_t

   type :: extent_t
      !! The sizes of one contraction
      integer :: nocc = 0, nvir = 0, nlmo = 0, nd = 0, nf = 0
   end type extent_t

contains

   subroutine trc_lmo_response_run(la, lmo, response, opts, res)
      !! Distribute `response` over the orbitals of `lmo`, both from the same SCF. `la` is initialised.
      type(trc_linalg_t), intent(inout) :: la
      type(trc_lmo_t), intent(in) :: lmo
      type(trc_imagfreq_result_t), intent(in) :: response
      type(trc_lmo_response_options_t), intent(in) :: opts
      type(trc_lmo_response_t), intent(out) :: res
      type(step_table_t) :: table
      type(timer_type) :: whole, clock
      type(extent_t) :: ext
      integer(int64) :: limit
      integer :: nf, per_batch, first, batch
      logical :: on_host

      call whole%start()
      call check_input(lmo, response, res%err)
      if (res%err%has_error()) return
      nf = ubound(response%freq, 1)
      ext = extent_t(response%nocc, response%nvir, lmo%nlmo, response%ndrive, nf + 1)
      on_host = response%nocc*response%nvir <= opts%host_max_pairs
      limit = device_budget(opts)
      per_batch = nf + 1
      if (.not. on_host) then
         do while (per_batch > 1 .and. extent_bytes(ext, per_batch) > limit)
            per_batch = per_batch - 1
         end do
         if (extent_bytes(ext, 1) > limit) then
            call res%err%set(ERROR_VALIDATION, "trc_lmo_response: distributing one frequency over "// &
                             to_string(lmo%nlmo)//" orbitals needs "//megabytes(extent_bytes(ext, 1))// &
                             " MB against a limit of "//megabytes(limit)//" MB")
            return
         end if
      end if

      call table%init("lmo response", STEP_NAMES)
      res%nlmo = lmo%nlmo
      res%quadrupole = ext%nd == N_DRIVE
      res%origin = response%origin
      res%centroid = lmo%centroid
      res%freq = response%freq(1:nf)
      res%weight = response%weight(1:nf)
      allocate (res%share(ext%nd, ext%nd, lmo%nlmo, 0:nf), res%core(ext%nd, ext%nd, 0:nf))
      if (on_host) then
         res%batches = 1
         call table%step_on(la, ST_CONTRACT, clock)
         call contract_host(ext, lmo%u, response%h, response%s, res%share)
         call table%step_off(la, ST_CONTRACT, clock)
      else
         first = 0
         do while (first <= nf)
            batch = min(per_batch, nf + 1 - first)
            ext%nf = batch
            call contract_device(la, ext, lmo%u, response%h, response%s(1, 1, 1, first), res%share(1, 1, 1, first), table)
            res%batches = res%batches + 1
            first = first + batch
         end do
         ext%nf = nf + 1
      end if

      call table%step_on(la, ST_HOST, clock)
      call core_share(ext, lmo%ncore, response%h, response%s, res%core)
      call shifted_tensors(nf, opts%exact_shift, res)
      call table%step_off(la, ST_HOST, clock)
      res%seconds = whole%get_elapsed_time()
      if (opts%verbose) then
         call global_logger%info("  lmo response: "//to_string(lmo%nlmo)//" orbitals, "//to_string(ext%nd)// &
                                 " drives, "//to_string(nf + 1)//" frequencies in "//to_string(res%batches)// &
                                 " batch(es), "//trim(merge("host  ", "device", on_host))//", "// &
                                 megabytes(extent_bytes(ext, per_batch))//" MB")
         call table%report(res%seconds, 0, 1)
      end if
   end subroutine trc_lmo_response_run

   pure function trc_lmo_response_memory_bytes(nocc, nvir, nlmo, ndrive, nfreq) result(bytes)
      !! Device bytes to distribute `nfreq` frequencies at once: the formula of the module header.
      integer, intent(in) :: nocc, nvir, nlmo, ndrive, nfreq
      integer(int64) :: bytes
      bytes = extent_bytes(extent_t(nocc, nvir, nlmo, ndrive, nfreq), nfreq)
   end function trc_lmo_response_memory_bytes

   pure function extent_bytes(ext, nf) result(bytes)
      !! `trc_lmo_response_memory_bytes` for `nf` frequencies of `ext`
      type(extent_t), intent(in) :: ext
      integer, intent(in) :: nf
      integer(int64) :: bytes
      integer(int64) :: columns
      columns = int(ext%nvir, int64)*(ext%nocc + ext%nlmo)*ext%nd
      bytes = 8_int64*(columns*(1 + nf) + int(ext%nocc, int64)*ext%nlmo + int(ext%nd, int64)**2*ext%nlmo*nf)
   end function extent_bytes

   subroutine contract_device(la, ext, u, h, s, share, table)
      !! share = -2 sum_a (U^T h)(U^T S) for the frequencies of one batch. The virtual index is made the leading one, so
      !! that the inner sum of the kernel runs over consecutive elements.
      type(trc_linalg_t), intent(inout) :: la
      type(extent_t), intent(in) :: ext
      real(dp), intent(in) :: u(ext%nocc, ext%nlmo), h(ext%nocc, ext%nvir, ext%nd)
      real(dp), intent(in) :: s(ext%nocc, ext%nvir, ext%nd, ext%nf)
      real(dp), intent(out) :: share(ext%nd, ext%nd, ext%nlmo, ext%nf)
      type(step_table_t), intent(inout) :: table
      real(dp), allocatable :: h_lmo(:, :, :), s_lmo(:, :, :, :)
      type(trc_gemm_batch_t) :: gb
      type(timer_type) :: clock
      integer(int64) :: nov, nvl

      nov = int(ext%nocc, int64)*ext%nvir
      nvl = int(ext%nvir, int64)*ext%nlmo
      allocate (h_lmo(ext%nvir, ext%nlmo, ext%nd), s_lmo(ext%nvir, ext%nlmo, ext%nd, ext%nf))
      call table%step_on(la, ST_COPY, clock)
      !$acc enter data copyin(u, h, s) create(h_lmo, s_lmo, share)
      call table%step_off(la, ST_COPY, clock)

      call table%step_on(la, ST_ROTATE, clock)
      gb = trc_gemm_batch(ext%nvir, ext%nlmo, ext%nocc, ext%nd, lda=ext%nocc, ldb=ext%nocc, ldc=ext%nvir, &
                          sa=nov, sb=0_int64, sc=nvl, transa="T")
      call la%gemm_batched(gb, h, u, h_lmo)
      gb = trc_gemm_batch(ext%nvir, ext%nlmo, ext%nocc, ext%nd*ext%nf, lda=ext%nocc, ldb=ext%nocc, ldc=ext%nvir, &
                          sa=nov, sb=0_int64, sc=nvl, transa="T")
      call la%gemm_batched(gb, s, u, s_lmo)
      call table%step_off(la, ST_ROTATE, clock)
      call table%add_flop(ST_ROTATE, 2_int64*nov*ext%nlmo*ext%nd*(1 + ext%nf))

      call table%step_on(la, ST_CONTRACT, clock)
      call contract_kernel(ext%nvir, ext%nlmo, ext%nd, ext%nf, h_lmo, s_lmo, share)
      call table%step_off(la, ST_CONTRACT, clock)
      call table%add_flop(ST_CONTRACT, 2_int64*nvl*ext%nd**2*ext%nf)

      call table%step_on(la, ST_COPY, clock)
      !$acc update self(share)
      !$acc exit data delete(u, h, s, h_lmo, s_lmo, share)
      call table%step_off(la, ST_COPY, clock)
      deallocate (h_lmo, s_lmo)
   end subroutine contract_device

   subroutine contract_kernel(nv, nl, nd, nf, h_lmo, s_lmo, share)
      !! One element of `share` per iteration, one flat index.
      integer, intent(in) :: nv, nl, nd, nf
      real(dp), intent(in) :: h_lmo(nv, nl, nd), s_lmo(nv, nl, nd, nf)
      real(dp), intent(inout) :: share(nd, nd, nl, nf)
      integer(int64) :: t, nd8, nl8
      integer :: k, m, j, f, a
      real(dp) :: total
      nd8 = nd
      nl8 = nl
      do concurrent(t=0:nd8*nd8*nl8*nf - 1) local(k, m, j, f, a, total)
         k = int(mod(t, nd8)) + 1
         m = int(mod(t/nd8, nd8)) + 1
         j = int(mod(t/(nd8*nd8), nl8)) + 1
         f = int(t/(nd8*nd8*nl8)) + 1
         total = 0.0_dp
         do a = 1, nv
            total = total + h_lmo(a, j, k)*s_lmo(a, j, m, f)
         end do
         share(k, m, j, f) = -2.0_dp*total
      end do
   end subroutine contract_kernel

   subroutine contract_host(ext, u, h, s, share)
      !! `contract_device` with host BLAS and plain loops, one drive at a time
      type(extent_t), intent(in) :: ext
      real(dp), intent(in) :: u(ext%nocc, ext%nlmo), h(ext%nocc, ext%nvir, ext%nd)
      real(dp), intent(in) :: s(ext%nocc, ext%nvir, ext%nd, ext%nf)
      real(dp), intent(out) :: share(ext%nd, ext%nd, ext%nlmo, ext%nf)
      real(dp), allocatable :: h_lmo(:, :, :), s_lmo(:, :)
      integer :: k, m, j, f

      allocate (h_lmo(ext%nvir, ext%nlmo, ext%nd), s_lmo(ext%nvir, ext%nlmo))
      do k = 1, ext%nd
         call pic_gemm(h(:, :, k), u, h_lmo(:, :, k), transa="T")
      end do
      do f = 1, ext%nf
         do m = 1, ext%nd
            call pic_gemm(s(:, :, m, f), u, s_lmo, transa="T")
            do j = 1, ext%nlmo
               do k = 1, ext%nd
                  share(k, m, j, f) = -2.0_dp*dot_product(h_lmo(:, j, k), s_lmo(:, j))
               end do
            end do
         end do
      end do
   end subroutine contract_host

   subroutine core_share(ext, ncore, h, s, core)
      !! The `ncore` lowest orbitals' share, summed. They are not localised, so their sum needs no rotation.
      type(extent_t), intent(in) :: ext
      integer, intent(in) :: ncore
      real(dp), intent(in) :: h(ext%nocc, ext%nvir, ext%nd), s(ext%nocc, ext%nvir, ext%nd, ext%nf)
      real(dp), intent(out) :: core(ext%nd, ext%nd, ext%nf)
      integer :: k, m, f
      do f = 1, ext%nf
         do m = 1, ext%nd
            do k = 1, ext%nd
               core(k, m, f) = -2.0_dp*sum(h(1:ncore, :, k)*s(1:ncore, :, m, f))
            end do
         end do
      end do
   end subroutine core_share

   subroutine shifted_tensors(nf, exact, res)
      !! The potential's tensors from `res%share`
      integer, intent(in) :: nf
      logical, intent(in) :: exact
      type(trc_lmo_response_t), intent(inout) :: res
      integer :: j, f
      allocate (res%static_pol(3, 3, res%nlmo), res%dynamic_pol(3, 3, res%nlmo, nf))
      res%static_pol = res%share(1:3, 1:3, :, 0)
      res%dynamic_pol = res%share(1:3, 1:3, :, 1:nf)
      if (.not. res%quadrupole) return
      allocate (res%dipquad(3, 3, 3, res%nlmo, nf), res%quadquad(3, 3, 3, 3, res%nlmo, nf))
      do f = 1, nf
         do j = 1, res%nlmo
            call lmo_response_shift(res%centroid(:, j) - res%origin, res%share(:, :, j, f), &
                                    res%dipquad(:, :, :, j, f), res%quadquad(:, :, :, :, j, f), exact)
         end do
      end do
   end subroutine shifted_tensors

   pure subroutine lmo_response_shift(r, share, dipquad, quadquad, exact)
      !! One orbital's dipole-quadrupole and quadrupole-quadrupole tensors about a point `r` from the origin of `share`
      !! (module header)
      real(dp), intent(in) :: r(3)
      real(dp), intent(in) :: share(N_DRIVE, N_DRIVE)
      real(dp), intent(out) :: dipquad(3, 3, 3), quadquad(3, 3, 3, 3)
      logical, intent(in) :: exact
         !! `exact_shift` of the options
      integer, parameter :: UNIT_PAIRS(N_PAIR, N_QUAD_DRIVE) = reshape([1, 0, 0, 0, 0, 0, 0, 0, -1, &
                                                                        0, 0, 0, 0, 1, 0, 0, 0, -1, &
                                                                        0, 1, 0, 1, 0, 0, 0, 0, 0, &
                                                                        0, 0, 1, 0, 0, 0, 1, 0, 0, &
                                                                        0, 0, 0, 0, 0, 1, 0, 1, 0], &
                                                                       [N_PAIR, N_QUAD_DRIVE])
      real(dp), parameter :: EXPAND(N_PAIR, N_QUAD_DRIVE) = real(UNIT_PAIRS, dp)
      !! The nine pairs xx xy xz yx yy yz zx zy zz from the drives Q_xx Q_yy Q_xy Q_xz Q_yz; Q_zz = -Q_xx - Q_yy.
      real(dp) :: dd(3, 3), qd(N_PAIR, 3), dq(3, N_PAIR), qq(N_PAIR, N_PAIR), map(N_PAIR, 3)
      integer :: a, b, c, d, e, bc

      dd = share(1:3, 1:3)
      qd = matmul(EXPAND, share(4:8, 1:3))
      qq = matmul(EXPAND, matmul(share(4:8, 4:8), transpose(EXPAND)))

      map = 0.0_dp
      do b = 1, 3
         do c = 1, 3
            bc = 3*(b - 1) + c
            map(bc, c) = map(bc, c) - 1.5_dp*r(b)
            map(bc, b) = map(bc, b) - 1.5_dp*r(c)
            if (b == c) map(bc, :) = map(bc, :) + r
         end do
      end do

      dq = transpose(qd)
      if (exact) dq = matmul(share(1:3, 4:8), transpose(EXPAND))
      qq = qq + matmul(qd, transpose(map)) + matmul(map, dq) + matmul(map, matmul(dd, transpose(map)))
      if (exact) qd = qd + matmul(map, dd)

      do c = 1, 3
         do b = 1, 3
            bc = 3*(b - 1) + c
            do a = 1, 3
               dipquad(a, b, c) = qd(bc, a)
               if (exact) cycle
               dipquad(a, b, c) = dipquad(a, b, c) - 1.5_dp*(r(b)*dd(c, a) + dd(a, b)*r(c))
               if (b == c) dipquad(a, b, c) = dipquad(a, b, c) + dot_product(r, dd(a, :))
            end do
            do e = 1, 3
               do d = 1, 3
                  quadquad(b, c, d, e) = QUAD_FACTOR*qq(bc, 3*(d - 1) + e)
               end do
            end do
         end do
      end do
   end subroutine lmo_response_shift

   subroutine check_input(lmo, response, err)
      !! Refuse what does not belong together
      type(trc_lmo_t), intent(in) :: lmo
      type(trc_imagfreq_result_t), intent(in) :: response
      type(error_t), intent(inout) :: err
      if (.not. (lmo%converged .and. allocated(lmo%u))) then
         call err%set(ERROR_VALIDATION, "trc_lmo_response: the orbitals are not localised")
      else if (.not. (response%converged .and. allocated(response%s) .and. allocated(response%h))) then
         call err%set(ERROR_VALIDATION, "trc_lmo_response: there is no converged response to distribute")
      else if (lmo%nocc /= response%nocc) then
         call err%set(ERROR_VALIDATION, "trc_lmo_response: the localised orbitals come from "//to_string(lmo%nocc)// &
                      " occupied orbitals and the response from "//to_string(response%nocc))
      end if
   end subroutine check_input

   function device_budget(opts) result(bytes)
      !! The caller's limit, else the free device memory less the libraries' reserve; no limit when that is unknown.
      type(trc_lmo_response_options_t), intent(in) :: opts
      integer(int64) :: bytes
      bytes = opts%memory_limit
      if (bytes > 0) return
      bytes = device_memory_free_bytes()
      if (bytes < 0) then
         bytes = huge(bytes)
      else
         bytes = max(bytes - DF_RESERVE, 0_int64)
      end if
   end function device_budget

   function megabytes(bytes) result(text)
      !! `bytes` in units of 1e6, as text
      integer(int64), intent(in) :: bytes
      character(len=:), allocatable :: text
      text = trim(adjustl(to_string(real(bytes, dp)/1.0e6_dp, "f14.3")))
   end function megabytes

end module trc_lmo_response
