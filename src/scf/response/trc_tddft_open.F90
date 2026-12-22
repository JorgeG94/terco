module trc_tddft_open
   !! Excitation energies of an unrestricted reference (UHF/UKS), by the block Davidson solver of trc_tddft:
   !!
   !! - spin-conserving roots, TDA or RPA (`trc_tddft_solve_uks`), with transition dipoles and oscillator strengths;
   !! - collinear spin flip, alpha to beta, in the TDA (`trc_tddft_solve_flip`), with <S^2> of every root.
   !!
   !! Unrestricted. One vector holds the alpha amplitudes, then the beta ones, normalised to
   !! sum_s (X_s.X_s - Y_s.Y_s) = 1. With T_s = C_occ,s X_s C_vir,s^T,
   !!
   !!     (A X)_s = (e_a - e_i) X_s + C_occ,s^T (J[T_a + T_b] - c_x K[T_s] + sum_t f_xc^st[T_t]) C_vir,s
   !!
   !! and, for the RPA, (A+B) has 2 J - 2 c_x K + 2 f_xc on the symmetric parts of T and (A-B) has -2 c_x K on the
   !! antisymmetric ones. The two-electron engine returns a mix of J and K at one scale for every density of a launch,
   !! so it is given S = T_a + T_b with J and K, and D = T_a - T_b with K alone: J once per vector, not twice, and
   !! F_a = G[S] + G[D], F_b = G[S] - G[D]. A pure functional takes S alone. The transition dipole is
   !! sum_s sum_ia (X + Y)_ia <i|r|a>, without the closed shell's sqrt(2). A UHF run of a closed shell gives its
   !! singlet and its triplet roots in one list.
   !!
   !! Such a root has no multiplicity: the reference is not an eigenfunction of S^2, nor is the excited state.
   !!
   !! Spin flip. The amplitudes run from the alpha occupied to the beta virtual orbitals, and a collinear functional
   !! leaves exact exchange as the only coupling:
   !!
   !!     A_ia,jb = delta_ij delta_ab (e_a^beta - e_i^alpha) - c_x (ij|ab)
   !!
   !! That is trc_tddft's operator without the Coulomb and f_xc terms, on other orbitals, so no operator is written
   !! for it (`flip_operator`). The roots are relative to the high-spin reference and can be negative. A pure
   !! functional has no coupling at all: its roots are the orbital differences, returned without a single integral.
   !!
   !! <S^2> of a root, with O = C_a^T S C_b and M = (n_a - n_b)/2 - 1:
   !!     M(M + 1) + (sum_ia O_ia X_ia)^2 + |X O_vv^T|^2 + |O_oo^T X|^2 + |O_vo|^2.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use pic_sorting, only: sort_index
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_integrals, only: trc_multipoles, trc_1e, TRC_NMULT, integrals_multipole_lmax_refusal
   use trc_eri, only: trc_eri_t, trc_fock_options_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t
   use trc_xc, only: trc_xc_fxc_rks_apply_many_lent
   use trc_tddft, only: trc_tddft_options_t, trc_tddft_result_t, trc_tddft_op_t, trc_tddft_refuse_reason, &
                        tddft_solve_core, tddft_fail, tddft_max_block, tddft_add_diag, tddft_add_diag_rpa, &
                        tddft_split_density, TDDFT_SPIN_UNRESTRICTED, TDDFT_SPIN_FLIP
   implicit none
   private

   public :: trc_tddft_open_reference_t, trc_tddft_open_op_t
   public :: trc_tddft_solve_uks, trc_tddft_solve_flip, trc_tddft_spin_square

   integer, parameter :: SLABS_SPIN = 1
   !! Order of the AO matrices of nvec vectors: k and nvec + k are vector k's alpha and beta (the integral engine's).
   integer, parameter :: SLABS_PAIRED = 2
   !! 2 k - 1 and 2 k are (the XC response's).
   integer, parameter :: SLABS_SHARED = 3
   !! k serves both spins.

   type :: trc_tddft_open_reference_t
      !! The unrestricted SCF reference (copied, host), as trc_tddft_reference_t holds the closed shell's.
      integer :: nocc(2) = 0
      !! Occupied alpha and beta orbitals.
      real(dp), allocatable :: cmo(:, :, :), eps(:, :), dmat(:, :, :)
      !! (nao, nmo, 2) orbitals, occupied first; (nmo, 2); (nao, nao, 2) the alpha and beta densities.
      logical :: dft = .false.
      type(trc_xc_functional_t) :: func
      logical :: has_budget = .false.
      integer(int64) :: budget = 0
      !! trc_xc_fxc_rks_apply_many_lent's cap in doubles; unused unless has_budget.
   contains
      procedure :: set => open_reference_set
   end type trc_tddft_open_reference_t

   type, extends(trc_tddft_op_t) :: trc_tddft_open_op_t
      !! The matvec of an unrestricted reference. To the solver it is an operator with nocc = the number of alpha and
      !! beta pairs and nvir = 1. `cocc` and `cvir` hold the alpha columns, then the beta ones.
      integer :: no(2) = 0, nv(2) = 0
      !! Occupied and virtual orbitals of each spin.
      integer :: first(2) = 0
      !! Pairs before each spin's block of a vector.
   contains
      procedure :: setup_open => open_op_setup
      procedure :: apply => open_op_apply
      procedure :: apply_rpa => open_op_apply_rpa
      procedure :: transition_dipoles => open_op_dipoles
   end type trc_tddft_open_op_t

contains

   subroutine open_reference_set(this, nocc, cmo, eps, dmat, func, budget)
      !! Copy an unrestricted SCF result in, host arrays with the spin last; `func` for Kohn-Sham, `budget` as in
      !! trc_tddft_reference_t's `set`.
      class(trc_tddft_open_reference_t), intent(inout) :: this
      integer, intent(in) :: nocc(2)
      real(dp), intent(in) :: cmo(:, :, :), eps(:, :), dmat(:, :, :)
      type(trc_xc_functional_t), intent(in), optional :: func
      integer(int64), intent(in), optional :: budget
      this%nocc = nocc
      this%cmo = cmo
      this%eps = eps
      this%dmat = dmat
      this%dft = present(func)
      if (present(func)) this%func = func
      this%has_budget = present(budget)
      if (present(budget)) this%budget = budget
   end subroutine open_reference_set

   function open_refusal(b, ref, opts) result(reason)
      !! Why this solve cannot run, or an empty string.
      type(trc_basis_t), intent(in) :: b
      type(trc_tddft_open_reference_t), intent(in) :: ref
      type(trc_tddft_options_t), intent(in) :: opts
      character(len=256) :: reason
      integer :: nmo

      if (ref%dft) then
         reason = trc_tddft_refuse_reason(opts, ref%func, nspin=2, lmax=maxval(b%sh_l))
      else
         reason = trc_tddft_refuse_reason(opts, nspin=2, lmax=maxval(b%sh_l))
      end if
      if (len_trim(reason) > 0) return
      nmo = 0
      if (allocated(ref%cmo)) nmo = size(ref%cmo, 2)
      if (nmo < 1) then
         reason = "trc_tddft: the unrestricted reference has no orbitals"
      else if (size(ref%cmo, 1) /= b%nao .or. size(ref%eps, 1) < nmo .or. any(ref%nocc < 0) .or. any(ref%nocc > nmo)) then
         reason = "trc_tddft: the unrestricted reference is not of the basis's size"
      else if (opts%spin == TDDFT_SPIN_FLIP .and. ref%nocc(1) <= ref%nocc(2)) then
         reason = "trc_tddft: spin flip needs a high-spin reference, more alpha than beta electrons ("// &
                  to_string(ref%nocc(1))//" and "//to_string(ref%nocc(2))//" here)"
      else if (opts%spin == TDDFT_SPIN_FLIP .and. ref%nocc(2) >= nmo) then
         reason = "trc_tddft: spin flip needs a beta virtual orbital"
      else if (opts%spin /= TDDFT_SPIN_FLIP) then
         reason = integrals_multipole_lmax_refusal(b)
         if (len_trim(reason) > 0) reason = "trc_tddft: "//trim(reason)
      end if
   end function open_refusal

   subroutine open_op_setup(this, b, la, ref, err, xg)
      !! Keep both spins' orbitals of `ref` on the device and, for a functional, build the spin-resolved f_xc cache on
      !! `xg`, the SCF's grid. `err` is set, and nothing is mapped, if there is no pair to excite, the occupation is not
      !! aufbau or the grid is missing.
      class(trc_tddft_open_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_open_reference_t), intent(in) :: ref
      type(error_t), intent(out) :: err
      type(trc_xc_grid_t), intent(in), optional :: xg
      integer :: n, nmo, s, i, a, io, iv, t

      call this%release()
      if (ref%dft .and. .not. present(xg)) then
         call err%set(ERROR_VALIDATION, "trc_tddft: a functional needs the SCF's xc grid")
         return
      end if
      n = size(ref%cmo, 1)
      nmo = size(ref%cmo, 2)
      this%no = ref%nocc
      this%nv = nmo - ref%nocc
      this%first = [0, this%no(1)*this%nv(1)]
      this%nao = n
      this%nocc = sum(this%no*this%nv)
      this%nvir = 1
      if (this%nocc < 1) then
         call err%set(ERROR_VALIDATION, "trc_tddft: needs at least one occupied and one virtual orbital of the same spin")
         return
      end if
      allocate (this%cocc(n, sum(this%no)), this%cvir(n, sum(this%nv)), this%de(this%nocc, 1))
      io = 0
      iv = 0
      t = 0
      do s = 1, 2
         this%cocc(:, io + 1:io + this%no(s)) = ref%cmo(:, 1:this%no(s), s)
         this%cvir(:, iv + 1:iv + this%nv(s)) = ref%cmo(:, this%no(s) + 1:nmo, s)
         io = io + this%no(s)
         iv = iv + this%nv(s)
         do a = this%no(s) + 1, nmo
            do i = 1, this%no(s)
               t = t + 1
               this%de(t, 1) = ref%eps(a, s) - ref%eps(i, s)
            end do
         end do
      end do
      if (minval(this%de) <= 0.0_dp) then
         call err%set(ERROR_VALIDATION, "trc_tddft: the unrestricted reference is not aufbau: a virtual orbital lies "// &
                      to_string(-minval(this%de), "es9.2")//" Eh below an occupied one of the same spin, so it is not "// &
                      "the lowest solution and its excitation energies mean nothing")
         return
      end if
      this%has_budget = ref%has_budget
      this%budget = ref%budget
      this%cx = 1.0_dp
      this%coulomb = .true.
      this%spin = TDDFT_SPIN_UNRESTRICTED
      this%dft = ref%dft
      if (this%dft) then
         this%func = ref%func
         this%cx = ref%func%exx
      end if
      !$acc enter data copyin(this%cocc, this%cvir, this%de)
      this%napply_screened = 0
      this%ready = .true.
      if (this%dft) call this%cache%setup_polar(b, xg, ref%func, ref%dmat, la)
   end subroutine open_op_setup

   subroutine open_zero(m, g)
      !! g := 0, on the device.
      integer(int64), intent(in) :: m
      real(dp), intent(out) :: g(m)
      integer(int64) :: i
      do concurrent(i=1:m)
         g(i) = 0.0_dp
      end do
   end subroutine open_zero

   subroutine open_sum_difference(m, g)
      !! (g(:, 1), g(:, 2)) := (g(:, 1) + g(:, 2), g(:, 1) - g(:, 2)), on the device: T_a, T_b to S, D, and the engine's
      !! G[S], G[D] to F_a, F_b.
      integer(int64), intent(in) :: m
      real(dp), intent(inout) :: g(m, 2)
      integer(int64) :: i
      real(dp) :: u, v
      do concurrent(i=1:m) local(u, v)
         u = g(i, 1)
         v = g(i, 2)
         g(i, 1) = u + v
         g(i, 2) = u - v
      end do
   end subroutine open_sum_difference

   subroutine open_ao_densities(this, la, nvec, x, order, half, t)
      !! The AO transition densities T_s = C_occ,s X_s C_vir,s^T of every vector, two batched GEMMs a spin. `order` says
      !! which slabs are vector k's (SLABS_SPIN, SLABS_PAIRED). A spin without pairs has zero slabs. All arrays device-resident.
      class(trc_tddft_open_op_t), intent(in) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc, nvec)
      integer, intent(in) :: order
      real(dp), intent(inout) :: half(*)
      real(dp), intent(out) :: t(this%nao, this%nao, 2*nvec)
      type(trc_gemm_batch_t) :: gb
      integer :: s, io, iv, slab
      integer(int64) :: n8, stride

      n8 = this%nao
      if (any(this%no*this%nv == 0)) call open_zero(n8*n8*2*nvec, t)
      io = 0
      iv = 0
      do s = 1, 2
         slab = merge(s, (s - 1)*nvec + 1, order == SLABS_PAIRED)
         stride = n8*n8*merge(2, 1, order == SLABS_PAIRED)
         if (this%no(s)*this%nv(s) > 0) then
            gb = trc_gemm_batch(this%nao, this%nv(s), this%no(s), nvec, lda=this%nao, ldb=this%no(s), ldc=this%nao, &
                                sa=0_int64, sb=int(this%nocc, int64), sc=n8*this%nv(s))
            call la%gemm_batched(gb, this%cocc(1, io + 1), x(this%first(s) + 1, 1), half)
            gb = trc_gemm_batch(this%nao, this%nao, this%nv(s), nvec, lda=this%nao, ldb=this%nao, ldc=this%nao, &
                                sa=n8*this%nv(s), sb=0_int64, sc=stride, transb="T")
            call la%gemm_batched(gb, half, this%cvir(1, iv + 1), t(1, 1, slab))
         end if
         io = io + this%no(s)
         iv = iv + this%nv(s)
      end do
   end subroutine open_ao_densities

   subroutine open_mo_blocks(this, la, nvec, g, order, alpha, half, ax)
      !! ax_s += alpha C_occ,s^T G_s C_vir,s for both spins of every vector; `order` says which slabs of
      !! `g` are vector k's. All arrays device-resident.
      class(trc_tddft_open_op_t), intent(in) :: this
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: g(this%nao, this%nao, *)
      integer, intent(in) :: order
      real(dp), intent(in) :: alpha
      real(dp), intent(inout) :: half(*)
      real(dp), intent(inout) :: ax(this%nocc, nvec)
      type(trc_gemm_batch_t) :: gb
      integer :: s, io, iv, slab
      integer(int64) :: n8, stride

      n8 = this%nao
      io = 0
      iv = 0
      do s = 1, 2
         slab = merge(s, (s - 1)*nvec + 1, order == SLABS_PAIRED)
         if (order == SLABS_SHARED) slab = 1
         stride = n8*n8*merge(2, 1, order == SLABS_PAIRED)
         if (this%no(s)*this%nv(s) > 0) then
            gb = trc_gemm_batch(this%nao, this%nv(s), this%nao, nvec, lda=this%nao, ldb=this%nao, ldc=this%nao, &
                                sa=stride, sb=0_int64, sc=n8*this%nv(s))
            call la%gemm_batched(gb, g(1, 1, slab), this%cvir(1, iv + 1), half)
            gb = trc_gemm_batch(this%no(s), this%nv(s), this%nao, nvec, lda=this%nao, ldb=this%nao, ldc=this%no(s), &
                                sa=0_int64, sb=n8*this%nv(s), sc=int(this%nocc, int64), transa="T")
            call la%gemm_batched(gb, this%cocc(1, io + 1), half, ax(this%first(s) + 1, 1), alpha=alpha, beta=1.0_dp)
         end if
         io = io + this%no(s)
         iv = iv + this%nv(s)
      end do
   end subroutine open_mo_blocks

   subroutine open_xc_response(this, b, la, xg, nvec, t, g)
      !! g := f_xc[t] in SLABS_PAIRED order, one pass over the grid for every vector and both spins; the response
      !! symmetrises the densities itself. Both arrays device-resident.
      class(trc_tddft_open_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: nvec
      real(dp), intent(inout) :: t(this%nao, this%nao, 2*nvec), g(this%nao, this%nao, 2*nvec)

      if (this%has_budget) then
         call trc_xc_fxc_rks_apply_many_lent(b, xg, this%cache, 2*nvec, t, g, this%budget, la)
      else
         call trc_xc_fxc_rks_apply_many_lent(b, xg, this%cache, 2*nvec, t, g, la=la)
      end if
   end subroutine open_xc_response

   subroutine open_op_apply(this, b, eri, la, nvec, x, ax, xg)
      !! ax(:, 1, k) := A x(:, 1, k), HOST arrays of the solver's shape (pairs of both spins, 1, nvec). The integrals of
      !! every vector take two launches of the engine (one for a pure functional) and the XC kernel one pass.
      class(trc_tddft_open_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc, this%nvir, nvec)
      real(dp), intent(out) :: ax(this%nocc, this%nvir, nvec)
      type(trc_xc_grid_t), intent(in), optional :: xg
      real(dp), allocatable :: tmat(:, :, :), gmat(:, :, :), half(:)
      integer :: n, nov
      integer(int64) :: n2v, nkept_sum
      logical :: exchange

      if (.not. this%ready) error stop "trc_tddft: operator used before setup"
      if (this%dft .and. .not. present(xg)) error stop "trc_tddft: a functional's matvec needs the xc grid"
      if (nvec < 1) return
      n = this%nao
      nov = this%nocc
      n2v = int(n, int64)*n*nvec
      exchange = this%cx /= 0.0_dp
      allocate (tmat(n, n, 2*nvec), gmat(n, n, 2*nvec), half(int(n, int64)*maxval(this%nv)*nvec))
      !$acc enter data copyin(x) create(ax, tmat, gmat, half)
      call open_zero(int(nov, int64)*nvec, ax)
      if (this%dft) then
         call open_ao_densities(this, la, nvec, x, SLABS_PAIRED, half, tmat)
         call open_xc_response(this, b, la, xg, nvec, tmat, gmat)
         call open_mo_blocks(this, la, nvec, gmat, SLABS_PAIRED, 1.0_dp, half, ax)
      end if

      call open_ao_densities(this, la, nvec, x, SLABS_SPIN, half, tmat)
      call open_sum_difference(n2v, tmat)
      call eri%fock_split_many_lent(b, nvec, tmat(:, :, 1:nvec), gmat(:, :, 1:nvec), &
                                    trc_fock_options_t(j_scale=1.0_dp, k_scale=this%cx, &
                                                      density_screen=this%density_screen, &
                                                      count_survivors=this%count_survivors))
      nkept_sum = eri%nkept
      if (exchange) then
         call eri%fock_split_many_lent(b, nvec, tmat(:, :, nvec + 1:2*nvec), gmat(:, :, nvec + 1:2*nvec), &
                                       trc_fock_options_t(j_scale=0.0_dp, k_scale=this%cx, &
                                                         density_screen=this%density_screen, &
                                                         count_survivors=this%count_survivors))
         eri%nkept = eri%nkept + nkept_sum
         call open_sum_difference(n2v, gmat)
      end if
      if (this%density_screen) this%napply_screened = this%napply_screened + 1
      call open_mo_blocks(this, la, nvec, gmat, merge(SLABS_SPIN, SLABS_SHARED, exchange), 1.0_dp, half, ax)

      call tddft_add_diag(nov, nvec, this%de, x, ax)
      !$acc update self(ax)
      !$acc exit data delete(x, ax, tmat, gmat, half)
      deallocate (tmat, gmat, half)
   end subroutine open_op_apply

   subroutine open_op_apply_rpa(this, b, eri, la, nvec, x, ax, xg)
      !! ax(:, 1, k, 1) := (A+B) x_k and ax(:, 1, k, 2) := (A-B) x_k, as `open_op_apply`. The symmetric parts take the
      !! engine's folded kernel as S and D, the antisymmetric ones (exact exchange only) as T_a and T_b in one launch.
      !! The three stages reuse one pair of scratch blocks, so the RPA holds no more AO matrices than the TDA.
      class(trc_tddft_open_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc, this%nvir, nvec)
      real(dp), intent(out) :: ax(this%nocc, this%nvir, nvec, 2)
      type(trc_xc_grid_t), intent(in), optional :: xg
      real(dp), allocatable :: tmat(:, :, :), gmat(:, :, :), half(:)
      integer :: n, nov
      integer(int64) :: n2v, nkept_sum
      logical :: exchange

      if (.not. this%ready) error stop "trc_tddft: operator used before setup"
      if (this%dft .and. .not. present(xg)) error stop "trc_tddft: a functional's matvec needs the xc grid"
      if (nvec < 1) return
      n = this%nao
      nov = this%nocc
      n2v = int(n, int64)*n*nvec
      exchange = this%cx /= 0.0_dp
      allocate (tmat(n, n, 2*nvec), gmat(n, n, 2*nvec), half(int(n, int64)*maxval(this%nv)*nvec))
      !$acc enter data copyin(x) create(ax, tmat, gmat, half)
      call open_zero(int(nov, int64)*nvec*2, ax)
      if (this%dft) then
         call open_ao_densities(this, la, nvec, x, SLABS_PAIRED, half, tmat)
         call open_xc_response(this, b, la, xg, nvec, tmat, gmat)
         call open_mo_blocks(this, la, nvec, gmat, SLABS_PAIRED, 2.0_dp, half, ax(:, :, :, 1))
      end if

      call open_ao_densities(this, la, nvec, x, SLABS_SPIN, half, tmat)
      call tddft_split_density(n, 2*nvec, .false., tmat)
      call open_sum_difference(n2v, tmat)
      call eri%fock_folded_many_lent(b, nvec, tmat(:, :, 1:nvec), gmat(:, :, 1:nvec), &
                                     trc_fock_options_t(j_scale=2.0_dp, k_scale=2.0_dp*this%cx, &
                                                       density_screen=this%density_screen, &
                                                       count_survivors=this%count_survivors))
      nkept_sum = eri%nkept
      if (exchange) then
         call eri%fock_folded_many_lent(b, nvec, tmat(:, :, nvec + 1:2*nvec), gmat(:, :, nvec + 1:2*nvec), &
                                        trc_fock_options_t(j_scale=0.0_dp, k_scale=2.0_dp*this%cx, &
                                                          density_screen=this%density_screen, &
                                                          count_survivors=this%count_survivors))
         nkept_sum = nkept_sum + eri%nkept
         call open_sum_difference(n2v, gmat)
      end if
      if (this%density_screen) this%napply_screened = this%napply_screened + 1
      call open_mo_blocks(this, la, nvec, gmat, merge(SLABS_SPIN, SLABS_SHARED, exchange), 1.0_dp, half, ax(:, :, :, 1))

      if (exchange) then
         call open_ao_densities(this, la, nvec, x, SLABS_SPIN, half, tmat)
         call open_antisymmetrise(n, 2*nvec, tmat)
         call eri%fock_folded_many_lent(b, 2*nvec, tmat, gmat, &
                                        trc_fock_options_t(j_scale=0.0_dp, k_scale=4.0_dp*this%cx, &
                                                          density_screen=this%density_screen, &
                                                          count_survivors=this%count_survivors), &
                                        antisymmetric=.true.)
         eri%nkept = eri%nkept + nkept_sum
         call open_mo_blocks(this, la, nvec, gmat, SLABS_SPIN, 1.0_dp, half, ax(:, :, :, 2))
      end if

      call tddft_add_diag_rpa(nov, nvec, this%de, x, ax)
      !$acc update self(ax)
      !$acc exit data delete(x, ax, tmat, gmat, half)
      deallocate (tmat, gmat, half)
   end subroutine open_op_apply_rpa

   subroutine open_antisymmetrise(n, ndens, t)
      !! t(:, :, k) := (t - t^T)/2 in place for every k, one launch: the iteration at (i, j, k), i > j, owns (i, j) and
      !! (j, i), and the diagonal's owns its zero.
      integer, intent(in) :: n, ndens
      real(dp), intent(inout) :: t(n, n, ndens)
      integer(int64) :: m
      integer :: i, j, k
      real(dp) :: u
      do concurrent(m=0:int(n, int64)*n*ndens - 1) local(i, j, k, u)
         i = int(mod(m, int(n, int64))) + 1
         j = int(mod(m/n, int(n, int64))) + 1
         k = int(m/(int(n, int64)*n)) + 1
         if (i >= j) then
            u = 0.5_dp*(t(i, j, k) - t(j, i, k))
            t(j, i, k) = -u
            t(i, j, k) = u
         end if
      end do
   end subroutine open_antisymmetrise

   subroutine open_op_dipoles(this, b, pl, la, nvec, x, tdip)
      !! tdip(:, k) = sum_s sum_ia x_s(i, a, k) <i|r|a>, x host in the solver's shape.
      class(trc_tddft_open_op_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nvec
      real(dp), intent(in) :: x(this%nocc, this%nvir, nvec)
      real(dp), intent(out) :: tdip(3, nvec)
      real(dp), allocatable :: mmat(:, :, :), dip(:, :, :), dmo(:, :), half(:)
      type(trc_gemm_batch_t) :: gb
      integer :: n, c, k

      if (.not. this%ready) error stop "trc_tddft: operator used before setup"
      n = this%nao
      ! All TRC_NMULT components for the 3 dipoles, as in trc_tddft's.
      allocate (mmat(n, n, TRC_NMULT))
      call trc_multipoles(b, pl, [0.0_dp, 0.0_dp, 0.0_dp], mmat)
      allocate (dip(n, n, 3), dmo(this%nocc, 3), half(int(n, int64)*maxval(this%nv)*3))
      dip = mmat(:, :, 1:3)
      deallocate (mmat)
      dmo = 0.0_dp
      !$acc enter data copyin(dip, dmo) create(half)
      ! The three components are three "vectors" whose matrix serves both spins.
      call open_mo_blocks(this, la, 3, dip, SLABS_SHARED, 1.0_dp, half, dmo)
      !$acc update self(dmo)
      !$acc exit data delete(dip, dmo, half)
      do k = 1, nvec
         do c = 1, 3
            tdip(c, k) = sum(x(:, 1, k)*dmo(:, c))
         end do
      end do
      deallocate (dip, dmo, half)
   end subroutine open_op_dipoles

   subroutine trc_tddft_solve_uks(b, pl, eri, la, ref, opts, res, xg)
      !! The lowest `opts%nroots` spin-conserving roots of the unrestricted reference `ref` (module header), TDA or RPA;
      !! `opts%spin` is TDDFT_SPIN_UNRESTRICTED. `res` as in trc_tddft's `trc_tddft_solve_rks`, with amplitudes of shape
      !! (pairs, 1, nroots): the alpha pairs (occupied orbital fastest), then the beta ones.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_open_reference_t), intent(in) :: ref
      type(trc_tddft_options_t), intent(in) :: opts
      type(trc_tddft_result_t), intent(out) :: res
      type(trc_xc_grid_t), intent(in), optional :: xg
      type(trc_tddft_open_op_t) :: op
      character(len=256) :: reason

      res%nroots = opts%nroots
      res%spin = opts%spin
      reason = open_refusal(b, ref, opts)
      if (len_trim(reason) == 0 .and. opts%spin /= TDDFT_SPIN_UNRESTRICTED) then
         reason = "trc_tddft: this solve takes the unrestricted roots only"
      end if
      if (len_trim(reason) > 0) then
         call tddft_fail(res, ERROR_VALIDATION, trim(reason))
         return
      end if
      call op%setup_open(b, la, ref, res%err, xg)
      if (res%err%has_error()) then
         call op%release()
         return
      end if
      call tddft_solve_core(b, pl, eri, la, op, opts, res, xg)
   end subroutine trc_tddft_solve_uks

   subroutine flip_operator(op, ref, nao)
      !! trc_tddft's operator with the alpha occupied and the beta virtual orbitals and neither a Coulomb nor an XC term:
      !! the spin-flip matrix of the module header.
      type(trc_tddft_op_t), intent(inout) :: op
      type(trc_tddft_open_reference_t), intent(in) :: ref
      integer, intent(in) :: nao
      integer :: nmo, i, a

      nmo = size(ref%cmo, 2)
      op%nao = nao
      op%nocc = ref%nocc(1)
      op%nvir = nmo - ref%nocc(2)
      op%cx = 1.0_dp
      if (ref%dft) op%cx = ref%func%exx
      op%spin = TDDFT_SPIN_FLIP
      op%signed = .true.
      op%coulomb = .false.
      op%cocc = ref%cmo(:, 1:op%nocc, 1)
      op%cvir = ref%cmo(:, ref%nocc(2) + 1:nmo, 2)
      allocate (op%de(op%nocc, op%nvir))
      do a = 1, op%nvir
         do i = 1, op%nocc
            op%de(i, a) = ref%eps(ref%nocc(2) + a, 2) - ref%eps(i, 1)
         end do
      end do
      !$acc enter data copyin(op%cocc, op%cvir, op%de)
      op%ready = .true.
   end subroutine flip_operator

   subroutine trc_tddft_solve_flip(b, pl, eri, la, ref, opts, res)
      !! The lowest `opts%nroots` collinear spin-flip roots (TDA, `opts%spin` = TDDFT_SPIN_FLIP) of the high-spin
      !! reference `ref`, relative to it and possibly negative, with `res%spin_square`. Amplitudes (alpha occupied, beta
      !! virtual, nroots); the transition dipoles and strengths are zero by spin. A pure functional's
      !! roots are orbital-energy differences, found without a matvec.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_open_reference_t), intent(in) :: ref
      type(trc_tddft_options_t), intent(in) :: opts
      type(trc_tddft_result_t), intent(out) :: res
      type(trc_tddft_op_t) :: op
      character(len=256) :: reason
      logical :: coupled

      res%nroots = opts%nroots
      res%spin = opts%spin
      reason = open_refusal(b, ref, opts)
      if (len_trim(reason) == 0 .and. opts%spin /= TDDFT_SPIN_FLIP) then
         reason = "trc_tddft: this solve takes the spin-flip roots only"
      end if
      if (len_trim(reason) > 0) then
         call tddft_fail(res, ERROR_VALIDATION, trim(reason))
         return
      end if
      coupled = .true.
      if (ref%dft) coupled = ref%func%exx /= 0.0_dp
      if (.not. coupled) then
         call flip_uncoupled(ref, opts, res)
      else
         op%nvec_max = tddft_max_block(opts, ref%nocc(1)*(size(ref%cmo, 2) - ref%nocc(2)))
         call flip_operator(op, ref, b%nao)
         call tddft_solve_core(b, pl, eri, la, op, opts, res)
      end if
      if (.not. res%converged) return
      allocate (res%spin_square(opts%nroots))
      call trc_tddft_spin_square(b, pl, la, ref, res%xamp, res%spin_square)
   end subroutine trc_tddft_solve_flip

   subroutine flip_uncoupled(ref, opts, res)
      !! The spin-flip roots of a pure functional: the lowest differences e_a^beta - e_i^alpha, each one pair.
      type(trc_tddft_open_reference_t), intent(in) :: ref
      type(trc_tddft_options_t), intent(in) :: opts
      type(trc_tddft_result_t), intent(inout) :: res
      real(dp), allocatable :: gap(:)
      integer, allocatable :: ord(:)
      integer :: nocc, nvir, nr, i, a, k

      nocc = ref%nocc(1)
      nvir = size(ref%cmo, 2) - ref%nocc(2)
      nr = opts%nroots
      if (nr > nocc*nvir) then
         call tddft_fail(res, ERROR_VALIDATION, "trc_tddft: nroots = "//to_string(nr)//" exceeds the "// &
                         to_string(nocc*nvir)//" occupied-virtual pairs")
         return
      end if
      call global_logger%warning("trc_tddft: '"//trim(ref%func%name)//"' has no exact exchange, so its collinear "// &
                                 "spin-flip roots do not couple: they are orbital-energy differences; use a hybrid "// &
                                 "with a large exact-exchange fraction, such as BHHLYP")
      allocate (gap(nocc*nvir), ord(nocc*nvir))
      do a = 1, nvir
         do i = 1, nocc
            gap(i + (a - 1)*nocc) = ref%eps(ref%nocc(2) + a, 2) - ref%eps(i, 1)
         end do
      end do
      call sort_index(gap, ord)
      allocate (res%omega(nr), res%resid(nr), res%osc(nr), res%tdip(3, nr), res%xamp(nocc, nvir, nr), res%yamp(nocc, nvir, nr))
      res%omega = gap(1:nr)
      res%resid = 0.0_dp
      res%osc = 0.0_dp
      res%tdip = 0.0_dp
      res%yamp = 0.0_dp
      res%xamp = 0.0_dp
      do k = 1, nr
         res%xamp(mod(ord(k) - 1, nocc) + 1, (ord(k) - 1)/nocc + 1, k) = 1.0_dp
      end do
      res%converged = .true.
   end subroutine flip_uncoupled

   subroutine trc_tddft_spin_square(b, pl, la, ref, x, s2)
      !! <S^2> of the spin-flip states with the normalised amplitudes x(alpha occupied, beta virtual, root), by the
      !! module header's formula. The overlap and its MO transform are made once, the terms of a root on the host.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_open_reference_t), intent(in) :: ref
      real(dp), intent(in) :: x(:, :, :)
      real(dp), intent(out) :: s2(:)
      real(dp), allocatable :: smat(:, :), tmat(:, :), vmat(:, :), ca(:, :), cb(:, :), half(:, :), omo(:, :)
      real(dp), allocatable :: oo(:, :), vv(:, :), xvv(:, :), oox(:, :)
      real(dp) :: m, fixed
      integer :: n, nmo, na, nb, k

      n = b%nao
      nmo = size(ref%cmo, 2)
      na = ref%nocc(1)
      nb = ref%nocc(2)
      allocate (smat(n, n), tmat(n, n), vmat(n, n), half(n, nmo), omo(nmo, nmo))
      call trc_1e(b, pl, smat, tmat, vmat)
      deallocate (tmat, vmat)
      ca = ref%cmo(:, :, 1)
      cb = ref%cmo(:, :, 2)
      !$acc enter data copyin(smat, ca, cb) create(half, omo)
      call la%gemm_mat(smat, cb, half)
      call la%gemm_mat(ca, half, omo, transa="T")
      !$acc update self(omo)
      !$acc exit data delete(smat, ca, cb, half, omo)

      m = 0.5_dp*real(na - nb, dp) - 1.0_dp
      fixed = m*(m + 1.0_dp) + sum(omo(na + 1:nmo, 1:nb)**2)
      oo = omo(1:na, 1:nb)
      vv = omo(na + 1:nmo, nb + 1:nmo)
      allocate (xvv(na, nmo - na), oox(nb, nmo - nb))
      do k = 1, size(s2)
         s2(k) = fixed + sum(omo(1:na, nb + 1:nmo)*x(:, :, k))**2
         if (nmo > na) then
            call pic_gemm(x(:, :, k), vv, xvv, "N", "T", 1.0_dp, 0.0_dp)
            s2(k) = s2(k) + sum(xvv**2)
         end if
         if (nb > 0) then
            call pic_gemm(oo, x(:, :, k), oox, "T", "N", 1.0_dp, 0.0_dp)
            s2(k) = s2(k) + sum(oox**2)
         end if
      end do
   end subroutine trc_tddft_spin_square

end module trc_tddft_open
