module trc_imagfreq_dense
   !!
   !! The dense closed-shell orbital Hessian and its imaginary-frequency linear systems: the small-molecule
   !! backend of `trc_imagfreq`, which holds the physics, the refusals and the memory limit.
   !!
   !! Matrices, over the pairs (i, a) with i fastest:
   !!
   !!     (A+B)(ia, jb) = d(ia, jb) (e_a - e_i) + 4 (ia|jb) - (ij|ab) - (ib|ja)
   !!     (A-B)(ia, jb) = d(ia, jb) (e_a - e_i)             - (ij|ab) + (ib|ja)
   !!
   !! Both come from two integral blocks, coul(ia, jb) = (ia|jb), whose permuted read is (ib|ja), and
   !! exch(b, (i, j), a) = (ij|ab). `build_fitted` takes the blocks of a density fit (`df_excitation_t%mo_integrals`).
   !! `build_exact` makes them from Coulomb builds alone: J of the symmetrised product of orbitals p and q is
   !! (mu nu|pq), so nov + nocc (nocc + 1)/2 densities give everything, exchange included, and no exchange
   !! digestion is needed. Applying the RPA operator to nov unit vectors would take a J+K and a K-only pass per
   !! vector instead.
   !! Measured (host, one thread): 0.50 s against 2.8 s for water in d-aug-cc-pVDZ (nov 280) and 0.60 s
   !! against 2.5 s for formamide in 6-31G* (nov 468).
   !!
   !! Systems: (A+B) S + v D = g, v S - (A-B) D = 0 for each imaginary frequency v. With A-B = L L^T,
   !! S = L z and D = v L^-T z the pair becomes
   !!
   !!     (L^T (A+B) L + v^2) z = L^T g,
   !!
   !! one symmetric positive definite matrix W for every frequency, only its diagonal moving: one reduction, then
   !! one Cholesky factorisation per frequency. v = 0 is always factorised first, wanted or not: W is positive
   !! definite exactly when A+B is, and at v > 0 the shift could hide a reference that is not a minimum.
   !! One eigendecomposition of W would serve every frequency too, with the same residuals (1e-14 to 1e-13 either
   !! way). On one host thread it costs about as much as 13 factorisations (1.0 s against 1.4 s at nov 1701,
   !! 5.1 s against 4.9 s at 3000). The factorisation is used because it runs at matrix-multiply speed on a GPU, which
   !! a tridiagonal reduction does not, and needs no eigenvector or eigensolver workspace of order nov^2.
   !!
   !! Acceptance: the residual of the original pair, not of the reduced system, relative to |g| per right-hand
   !! side. A NaN fails it.
   !!
   !! Host or device: with `on_host` the integrals and the matrices are still built on the device, then the
   !! algebra runs in LAPACK on host copies. On a host build both routes run on the host, through different calls.
   !!
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t
   use trc_eri, only: trc_eri_t, trc_fock_options_t, eri_lent_chunk_size
   use trc_error, only: error_t, ERROR_GENERIC
   use trc_progress, only: trc_progress_t
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_step_table, only: step_table_t
   use trc_tddft_df, only: df_excitation_t
   implicit none
   private

   public :: imagfreq_dense_t, imagfreq_dense_bytes
   public :: ST_DRIVES, ST_FITTED, ST_CONTRACT, ST_ENGINE

   integer, parameter :: ST_DRIVES = 1, ST_COULOMB = 2, ST_TRANSFORM = 3, ST_FITTED = 4, ST_ASSEMBLE = 5, &
                         ST_REDUCE = 6, ST_FACTOR = 7, ST_SOLVE = 8, ST_CONTRACT = 9, ST_MOVE = 10, &
                         ST_ENGINE = 11, N_STEPS = 11
   !! The rows of `imagfreq_dense_t%tbl`; `trc_imagfreq` fills the public ones. ST_MOVE is the copies of the matrices and
   !! the amplitudes between host and device; those of the orbitals and the drives stay in the rows that use them.
   character(len=24), parameter :: STEP_NAMES(N_STEPS) = [character(len=24) :: "drives (moments)", &
                                                          "coulomb builds (exact)", "MO transform (exact)", &
                                                          "MO integrals (fitted)", "assemble A+B, A-B", &
                                                          "reduce to one matrix", "factorise per frequency", &
                                                          "solve and residual", "contract tensors", "host/device copies", &
                                                          "integral engine setup"]
   integer, parameter :: N_MATRICES = 4
   !! Matrices of nov^2 held at once: A+B, A-B (then its factor L), and the two integral blocks, whose storage
   !! becomes the reduced matrix and the factor of the current frequency.
   integer, parameter :: N_VECTOR_SETS = 6
   !! Sets of (nov, nrhs) vectors a frequency needs: h, L^T g, z, S, L^-T z and the residual.

   type :: imagfreq_dense_t
      !! The matrices and the timing of one solve. Every array is mapped on its own, never the object.
      integer :: nocc = 0, nvir = 0, nov = 0
      logical :: on_host = .false.
      !! Run the algebra in host LAPACK rather than on the device.
      real(dp), allocatable :: aplus(:, :), aminus(:, :)
      !! (nov, nov) A+B, and A-B, which `solve` overwrites with its Cholesky factor.
      real(dp), allocatable :: work1(:, :), work2(:, :)
      !! (nov, nov) coul and exch while building, the reduced matrix and its factor while solving.
      real(dp) :: residual = 0.0_dp
      !! The largest relative residual of the last `solve`.
      integer :: coulomb_chunk = 0
      !! Densities per launch of `build_exact`; 0 takes `eri_lent_chunk_size`'s rule.
      logical :: show_progress = .false.
      !! Log how far the Coulomb builds and the frequencies are while they run (trc_progress).
      type(step_table_t) :: tbl
   contains
      procedure :: setup => dense_setup
      procedure :: build_exact => dense_build_exact
      procedure :: build_fitted => dense_build_fitted
      procedure :: assemble => dense_assemble
      procedure :: solve => dense_solve
      procedure :: release => dense_release
   end type imagfreq_dense_t

   type :: route_t
      !! Where the matrix products run, and the order of the square matrices.
      logical :: host = .false.
      integer :: n = 0
   end type route_t

contains

   pure function imagfreq_dense_bytes(nocc, nvir, nrhs) result(bytes)
      !! Device bytes of a dense solve: 8 (4 nov^2 + 6 nov nrhs), nov = nocc nvir. The AO batches of the exact
      !! build are bounded by the integral engine's chunk rule (tens of megabytes) and the MO blocks of a fit size
      !! themselves from what is left, so neither is in the formula.
      integer, intent(in) :: nocc, nvir, nrhs
      integer(int64) :: bytes
      integer(int64) :: nov
      nov = int(nocc, int64)*nvir
      bytes = 8_int64*(N_MATRICES*nov*nov + N_VECTOR_SETS*nov*nrhs)
   end function imagfreq_dense_bytes

   subroutine dense_setup(this, nocc, nvir, on_host)
      !! Allocate and map the four matrices for `nocc` occupied and `nvir` virtual orbitals. The caller has
      !! checked `imagfreq_dense_bytes` against its budget.
      class(imagfreq_dense_t), intent(inout) :: this
      integer, intent(in) :: nocc, nvir
      logical, intent(in) :: on_host
      call this%release()
      this%nocc = nocc
      this%nvir = nvir
      this%nov = nocc*nvir
      this%on_host = on_host
      allocate (this%aplus(this%nov, this%nov), this%aminus(this%nov, this%nov))
      allocate (this%work1(this%nov, this%nov), this%work2(this%nov, this%nov))
      !$acc enter data create(this%aplus, this%aminus, this%work1, this%work2)
      call this%tbl%init("imagfreq", STEP_NAMES)
   end subroutine dense_setup

   subroutine dense_release(this)
      !! Unmap and free the matrices. The step table stays readable. Safe on an object never set up.
      class(imagfreq_dense_t), intent(inout) :: this
      if (allocated(this%aplus)) then
         !$acc exit data delete(this%aplus, this%aminus, this%work1, this%work2)
         deallocate (this%aplus, this%aminus, this%work1, this%work2)
      end if
      this%nov = 0
   end subroutine dense_release

   subroutine dense_build_exact(this, b, eri, la, cmo)
      !! The integral blocks from four-centre Coulomb builds (module header). `cmo` (nao, nocc + nvir) is
      !! device-resident, occupied orbitals first.
      !!
      !! One launch set per chunk of `eri_lent_chunk_size` densities, the engine's own rule, which is several
      !! hundred densities below about 100 functions. The density screen is off: the matrix must not depend on
      !! how the pairs were batched.
      class(imagfreq_dense_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cmo(b%nao, this%nocc + this%nvir)
      real(dp), allocatable :: density(:, :, :), gao(:, :, :), half(:, :, :), vv(:, :, :)
      integer, allocatable :: orb_p(:), orb_q(:)
      type(trc_gemm_batch_t) :: gb
      type(timer_type) :: tc
      type(trc_fock_options_t) :: fopts
      type(trc_progress_t) :: progress
      integer :: n, no, nv, nov, npair, nb, i, j, a, t, first, last, nd, many_chunk
      integer(int64) :: n8, nv8

      n = b%nao
      no = this%nocc
      nv = this%nvir
      nov = this%nov
      n8 = n
      nv8 = nv
      npair = nov + (no*(no + 1))/2
      allocate (orb_p(npair), orb_q(npair))
      t = 0
      do a = 1, nv
         do i = 1, no
            t = t + 1
            orb_p(t) = i
            orb_q(t) = no + a
         end do
      end do
      do j = 1, no
         do i = 1, j
            t = t + 1
            orb_p(t) = i
            orb_q(t) = j
         end do
      end do
      nb = eri_lent_chunk_size(eri%nao_w, npair)
      many_chunk = eri%many_chunk
      if (this%coulomb_chunk > 0) then
         nb = min(this%coulomb_chunk, npair)
         eri%many_chunk = nb
      end if
      fopts%k_scale = 0.0_dp
      fopts%density_screen = .false.
      allocate (density(n, n, nb), gao(n, n, nb), half(n, nv, nb), vv(nv, nv, nb))
      !$acc enter data copyin(orb_p, orb_q) create(density, gao, half, vv)
      call progress%start("  imagfreq:   coulomb builds", npair, this%show_progress)
      first = 1
      do while (first <= npair)
         ! A batch holds occupied-virtual or occupied-occupied pairs, not both: their transforms differ.
         last = min(first + nb - 1, merge(nov, npair, first <= nov))
         nd = last - first + 1
         call this%tbl%step_on(la, ST_COULOMB, tc)
         call pair_densities(n, no + nv, npair, first, nd, cmo, orb_p, orb_q, density)
         call eri%fock_folded_many_lent(b, nd, density, gao, fopts)
         call this%tbl%step_off(la, ST_COULOMB, tc)
         call this%tbl%step_on(la, ST_TRANSFORM, tc)
         gb = trc_gemm_batch(n, nv, n, nd, lda=n, ldb=n, ldc=n, sa=n8*n8, sb=0_int64, sc=n8*nv8)
         call la%gemm_batched(gb, gao, cmo(1, no + 1), half)
         call this%tbl%add_flop(ST_TRANSFORM, 2_int64*n8*n8*nv8*nd)
         if (first <= nov) then
            gb = trc_gemm_batch(no, nv, n, nd, lda=n, ldb=n, ldc=no, sa=0_int64, sb=n8*nv8, sc=int(nov, int64), transa="T")
            call la%gemm_batched(gb, cmo, half, this%work1(1, first))
            call this%tbl%add_flop(ST_TRANSFORM, 2_int64*n8*nov*nd)
         else
            gb = trc_gemm_batch(nv, nv, n, nd, lda=n, ldb=n, ldc=nv, sa=0_int64, sb=n8*nv8, sc=nv8*nv8, transa="T")
            call la%gemm_batched(gb, cmo(1, no + 1), half, vv)
            call scatter_occupied_pairs(no, nv, npair, first, nd, orb_p, orb_q, vv, this%work2)
            call this%tbl%add_flop(ST_TRANSFORM, 2_int64*n8*nv8*nv8*nd)
         end if
         call this%tbl%step_off(la, ST_TRANSFORM, tc)
         call progress%update(last)
         first = last + 1
      end do
      eri%many_chunk = many_chunk
      !$acc exit data delete(orb_p, orb_q, density, gao, half, vv)
      deallocate (orb_p, orb_q, density, gao, half, vv)
   end subroutine dense_build_exact

   subroutine dense_build_fitted(this, la, dfx)
      !! The integral blocks from the fit `dfx` holds, already set up with exchange for the same orbitals.
      class(imagfreq_dense_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      type(df_excitation_t), intent(inout) :: dfx
      type(timer_type) :: tc
      integer(int64) :: nov
      nov = this%nov
      call this%tbl%step_on(la, ST_FITTED, tc)
      call dfx%mo_integrals(la, this%work1, this%work2)
      call this%tbl%step_off(la, ST_FITTED, tc)
      call this%tbl%add_flop(ST_FITTED, 4_int64*nov*nov*dfx%naux)
   end subroutine dense_build_fitted

   subroutine dense_assemble(this, la, de)
      !! A+B and A-B from the integral blocks and `de`(i, a) = e_a - e_i (host).
      class(imagfreq_dense_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: de(this%nocc, this%nvir)
      type(timer_type) :: tc
      call this%tbl%step_on(la, ST_ASSEMBLE, tc)
      !$acc enter data copyin(de)
      call combine_blocks(this%nocc, this%nvir, this%nov, de, this%work1, this%work2, this%aplus, this%aminus)
      !$acc exit data delete(de)
      call this%tbl%step_off(la, ST_ASSEMBLE, tc)
   end subroutine dense_assemble

   subroutine dense_solve(this, la, nrhs, nfreq, h, freq, s, err)
      !! S(:, k, f) of the module header's systems with g = -2 h(:, k), for freq(0:nfreq), freq(0) = 0. All are
      !! host arrays: the amplitudes are few, at most 8 vectors per frequency. A-B is overwritten.
      !! `this%residual` is the largest relative residual. `err` is set, and neither is then a result, when
      !! A-B or A+B is not positive definite or a residual exceeds RESID_TOL.
      class(imagfreq_dense_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nrhs, nfreq
      real(dp), intent(in) :: h(this%nov, nrhs), freq(0:nfreq)
      real(dp), intent(out) :: s(this%nov, nrhs, 0:nfreq)
      type(error_t), intent(inout) :: err
      real(dp), parameter :: RESID_TOL = 1.0e-8_dp
      !! Far above the round-off of a sound solve (3e-15 to 1e-13 measured on molecules) and below what a tensor
      !! is compared at: a residual over it means a matrix too close to singular, not a loose solver.
      real(dp), allocatable :: y(:, :), z(:, :), v(:, :), r(:, :)
      type(timer_type) :: tc
      type(route_t) :: route
      real(dp) :: rel, gnorm
      type(trc_progress_t) :: progress
      integer :: n, k, f, info
      integer(int64) :: n8

      n = this%nov
      n8 = n
      route%host = this%on_host
      route%n = n
      s = 0.0_dp
      this%residual = 0.0_dp
      allocate (y(n, nrhs), z(n, nrhs), v(n, nrhs), r(n, nrhs))
      call this%tbl%step_on(la, ST_MOVE, tc)
      if (this%on_host) then
         !$acc update self(this%aplus, this%aminus)
      end if
      !$acc enter data copyin(h) create(s, y, z, v, r)
      call this%tbl%step_off(la, ST_MOVE, tc)

      ! A-B = L L^T, W = L^T (A+B) L, y = L^T h
      call this%tbl%step_on(la, ST_REDUCE, tc)
      call factorise(this%on_host, la, n, this%aminus, info)
      if (info /= 0) then
         call err%set(ERROR_GENERIC, "trc_imagfreq: A-B is not positive definite, or not finite (leading minor "// &
                      to_string(info)//" of "//to_string(n)//"): the RHF reference is not a minimum "// &
                      "(unstable towards complex orbitals), so it has no polarisability")
      else
         call clear_upper(this%on_host, n, this%aminus)
         call multiply(route, la, "N", n, this%aplus, this%aminus, 0.0_dp, this%work2)
         call multiply(route, la, "T", n, this%aminus, this%work2, 0.0_dp, this%work1)
         call multiply(route, la, "T", nrhs, this%aminus, h, 0.0_dp, y)
         call this%tbl%add_flop(ST_REDUCE, (n8*n8*n8)/3_int64 + 4_int64*n8*n8*n8 + 2_int64*n8*n8*nrhs)
      end if
      call this%tbl%step_off(la, ST_REDUCE, tc)

      call progress%start("  imagfreq:   frequencies", nfreq + 1, this%show_progress)
      do f = 0, nfreq
         if (err%has_error()) exit
         call this%tbl%step_on(la, ST_FACTOR, tc)
         call shift_diagonal(this%on_host, n, freq(f)**2, this%work1, this%work2)
         call factorise(this%on_host, la, n, this%work2, info)
         call this%tbl%step_off(la, ST_FACTOR, tc)
         call this%tbl%add_flop(ST_FACTOR, (n8*n8*n8)/3_int64)
         if (info /= 0) then
            call err%set(ERROR_GENERIC, "trc_imagfreq: A+B is not positive definite, or not finite (leading minor "// &
                         to_string(info)//" of "//to_string(n)//"): the RHF reference is not a "// &
                         "minimum (it has a lower closed-shell solution), so it has no polarisability")
            exit
         end if
         call this%tbl%step_on(la, ST_SOLVE, tc)
         call scale_vectors(this%on_host, n, nrhs, -2.0_dp, y, z)
         call solve_lower(this%on_host, la, "N", n, nrhs, this%work2, z)
         call solve_lower(this%on_host, la, "T", n, nrhs, this%work2, z)
         call multiply(route, la, "N", nrhs, this%aminus, z, 0.0_dp, s(1, 1, f))
         ! r = (A+B) S + v D + 2 h, with v D = v^2 L^-T z
         call scale_vectors(this%on_host, n, nrhs, freq(f)**2, z, v)
         call solve_lower(this%on_host, la, "T", n, nrhs, this%aminus, v)
         call residual_start(this%on_host, n, nrhs, v, h, r)
         call multiply(route, la, "N", nrhs, this%aplus, s(1, 1, f), 1.0_dp, r)
         call this%tbl%step_off(la, ST_SOLVE, tc)
         call this%tbl%add_flop(ST_SOLVE, 7_int64*n8*n8*nrhs)
         call this%tbl%step_on(la, ST_MOVE, tc)
         if (.not. this%on_host) then
            !$acc update self(r)
         end if
         call this%tbl%step_off(la, ST_MOVE, tc)
         do k = 1, nrhs
            gnorm = 2.0_dp*norm2(h(:, k))
            rel = norm2(r(:, k))
            ! .not. (<=), so that a NaN is a failure; <=, so that a drive that is exactly zero is not.
            if (.not. (rel <= RESID_TOL*gnorm)) then
               call err%set(ERROR_GENERIC, "trc_imagfreq: the response at imaginary frequency "// &
                            to_string(freq(f), "f10.6")//" does not satisfy its equations (residual "// &
                            to_string(rel, "es9.2")//" against a right-hand side of "//to_string(gnorm, "es9.2")// &
                            "): the orbital Hessian is singular or not finite")
               exit
            end if
            if (gnorm > 0.0_dp) this%residual = max(this%residual, rel/gnorm)
         end do
         call progress%update(f + 1)
      end do

      call this%tbl%step_on(la, ST_MOVE, tc)
      if (.not. (this%on_host .or. err%has_error())) then
         !$acc update self(s)
      end if
      !$acc exit data delete(h, s, y, z, v, r)
      call this%tbl%step_off(la, ST_MOVE, tc)
      deallocate (y, z, v, r)
   end subroutine dense_solve

   subroutine pair_densities(n, nmo, npair, first, nd, c, orb_p, orb_q, density)
      !! density(:, :, d) = (c_p c_q^T + c_q c_p^T)/2 for the pairs first .. first + nd - 1. Both triangles are
      !! evaluated from the same ordered indices, so the density is symmetric to the bit (the folded kernels
      !! need that) whatever fused multiply-adds the compiler makes.
      integer, intent(in) :: n, nmo, npair, first, nd
      real(dp), intent(in) :: c(n, nmo)
      integer, intent(in) :: orb_p(npair), orb_q(npair)
      real(dp), intent(out) :: density(n, n, nd)
      integer(int64) :: t, n8
      integer :: mu, nu, lo, hi, d, p, q
      n8 = n
      do concurrent(t=0:n8*n8*nd - 1) local(mu, nu, lo, hi, d, p, q)
         mu = int(mod(t, n8)) + 1
         nu = int(mod(t/n8, n8)) + 1
         d = int(t/(n8*n8)) + 1
         lo = min(mu, nu)
         hi = max(mu, nu)
         p = orb_p(first + d - 1)
         q = orb_q(first + d - 1)
         density(mu, nu, d) = 0.5_dp*(c(lo, p)*c(hi, q) + c(lo, q)*c(hi, p))
      end do
   end subroutine pair_densities

   subroutine scatter_occupied_pairs(no, nv, npair, first, nd, orb_p, orb_q, vv, exch)
      !! exch(b, (i, j), a) = exch(b, (j, i), a) = vv(b, a, d) for the occupied pairs d of a batch. Each pair is
      !! listed once, so no two iterations write the same element.
      integer, intent(in) :: no, nv, npair, first, nd
      integer, intent(in) :: orb_p(npair), orb_q(npair)
      real(dp), intent(in) :: vv(nv, nv, nd)
      real(dp), intent(inout) :: exch(nv, no, no, nv)
      integer(int64) :: t, nv8
      integer :: a, b, d, i, j
      nv8 = nv
      do concurrent(t=0:nv8*nv8*nd - 1) local(a, b, d, i, j)
         b = int(mod(t, nv8)) + 1
         a = int(mod(t/nv8, nv8)) + 1
         d = int(t/(nv8*nv8)) + 1
         i = orb_p(first + d - 1)
         j = orb_q(first + d - 1)
         exch(b, i, j, a) = vv(b, a, d)
         if (i /= j) exch(b, j, i, a) = vv(b, a, d)
      end do
   end subroutine scatter_occupied_pairs

   subroutine combine_blocks(no, nv, nov, de, coul, exch, aplus, aminus)
      !! A+B and A-B of the module header, one element of each per iteration.
      integer, intent(in) :: no, nv, nov
      real(dp), intent(in) :: de(no, nv)
      real(dp), intent(in) :: coul(nov, nov), exch(nv, no, no, nv)
      real(dp), intent(out) :: aplus(nov, nov), aminus(nov, nov)
      integer(int64) :: t, nov8
      integer :: row, col, i, a, j, b
      real(dp) :: ijab, ibja, gap
      nov8 = nov
      do concurrent(t=0:nov8*nov8 - 1) local(row, col, i, a, j, b, ijab, ibja, gap)
         row = int(mod(t, nov8)) + 1
         col = int(t/nov8) + 1
         i = mod(row - 1, no) + 1
         a = (row - 1)/no + 1
         j = mod(col - 1, no) + 1
         b = (col - 1)/no + 1
         ijab = exch(b, i, j, a)
         ibja = coul(i + (b - 1)*no, j + (a - 1)*no)
         gap = 0.0_dp
         if (row == col) gap = de(i, a)
         aplus(row, col) = gap + 4.0_dp*coul(row, col) - ijab - ibja
         aminus(row, col) = gap - ijab + ibja
      end do
   end subroutine combine_blocks

   ! The routines below take `host`: true runs ordinary loops and LAPACK on the host copies, false the device's
   ! `do concurrent` kernels and libraries on the device copies.

   subroutine clear_upper(host, n, a)
      !! Zero the strict upper triangle, which a Cholesky factorisation leaves as it was.
      logical, intent(in) :: host
      integer, intent(in) :: n
      real(dp), intent(inout) :: a(n, n)
      integer(int64) :: t, n8
      integer :: i, j
      if (host) then
         do j = 2, n
            a(1:j - 1, j) = 0.0_dp
         end do
         return
      end if
      n8 = n
      do concurrent(t=0:n8*n8 - 1) local(i, j)
         i = int(mod(t, n8)) + 1
         j = int(t/n8) + 1
         if (i < j) a(i, j) = 0.0_dp
      end do
   end subroutine clear_upper

   subroutine shift_diagonal(host, n, shift, w, a)
      !! a = w + shift 1
      logical, intent(in) :: host
      integer, intent(in) :: n
      real(dp), intent(in) :: shift
      real(dp), intent(in) :: w(n, n)
      real(dp), intent(out) :: a(n, n)
      integer(int64) :: t, n8
      integer :: i, j
      if (host) then
         do j = 1, n
            a(:, j) = w(:, j)
            a(j, j) = w(j, j) + shift
         end do
         return
      end if
      n8 = n
      do concurrent(t=0:n8*n8 - 1) local(i, j)
         i = int(mod(t, n8)) + 1
         j = int(t/n8) + 1
         a(i, j) = w(i, j)
         if (i == j) a(i, j) = w(i, j) + shift
      end do
   end subroutine shift_diagonal

   subroutine scale_vectors(host, n, m, factor, x, y)
      !! y = factor x
      logical, intent(in) :: host
      integer, intent(in) :: n, m
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: x(n, m)
      real(dp), intent(out) :: y(n, m)
      integer(int64) :: t, n8
      integer :: i, k
      if (host) then
         do k = 1, m
            y(:, k) = factor*x(:, k)
         end do
         return
      end if
      n8 = n
      do concurrent(t=0:n8*m - 1) local(i, k)
         i = int(mod(t, n8)) + 1
         k = int(t/n8) + 1
         y(i, k) = factor*x(i, k)
      end do
   end subroutine scale_vectors

   subroutine residual_start(host, n, m, v, h, r)
      !! r = v + 2 h
      logical, intent(in) :: host
      integer, intent(in) :: n, m
      real(dp), intent(in) :: v(n, m), h(n, m)
      real(dp), intent(out) :: r(n, m)
      integer(int64) :: t, n8
      integer :: i, k
      if (host) then
         do k = 1, m
            r(:, k) = v(:, k) + 2.0_dp*h(:, k)
         end do
         return
      end if
      n8 = n
      do concurrent(t=0:n8*m - 1) local(i, k)
         i = int(mod(t, n8)) + 1
         k = int(t/n8) + 1
         r(i, k) = v(i, k) + 2.0_dp*h(i, k)
      end do
   end subroutine residual_start

   subroutine factorise(host, la, n, a, info)
      !! Cholesky factor in the lower triangle; `info` as LAPACK's.
      logical, intent(in) :: host
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: n
      real(dp), intent(inout) :: a(n, n)
      integer, intent(out) :: info
      interface
         subroutine dpotrf(uplo, n, a, lda, info)
            import :: dp
            implicit none
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: info
         end subroutine dpotrf
      end interface
      if (host) then
         call dpotrf("L", n, a, n, info)
      else
         call la%potrf(n, a, n, info)
      end if
   end subroutine factorise

   subroutine solve_lower(host, la, trans, n, m, l, x)
      !! x := L^-1 x ("N") or L^-T x ("T")
      logical, intent(in) :: host
      type(trc_linalg_t), intent(inout) :: la
      character, intent(in) :: trans
      integer, intent(in) :: n, m
      real(dp), intent(in) :: l(n, n)
      real(dp), intent(inout) :: x(n, m)
      interface
         subroutine dtrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
            import :: dp
            implicit none
            character, intent(in) :: side, uplo, transa, diag
            integer, intent(in) :: m, n, lda, ldb
            real(dp), intent(in) :: alpha
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
         end subroutine dtrsm
      end interface
      if (host) then
         call dtrsm("L", "L", trans, "N", n, m, 1.0_dp, l, n, x, n)
      else
         call la%trsm("L", "L", trans, n, m, 1.0_dp, l, n, x, n)
      end if
   end subroutine solve_lower

   subroutine multiply(route, la, trans, m, a, x, beta, y)
      !! y := op(A) x + beta y, A (n, n), x and y (n, m), n the route's
      type(route_t), intent(in) :: route
      type(trc_linalg_t), intent(inout) :: la
      character, intent(in) :: trans
      integer, intent(in) :: m
      real(dp), intent(in) :: beta
      real(dp), intent(in) :: a(route%n, route%n), x(route%n, m)
      real(dp), intent(inout) :: y(route%n, m)
      if (route%host) then
         call pic_gemm(a, x, y, transa=trans, beta=beta)
      else
         call la%gemm(trans, "N", route%n, m, route%n, 1.0_dp, a, route%n, x, route%n, beta, y, route%n)
      end if
   end subroutine multiply

end module trc_imagfreq_dense
