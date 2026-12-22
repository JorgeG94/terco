module trc_df_hess
   !!
   !! The two-electron part of the analytic Hessian over a density-fitted (--df) closed-shell
   !! reference, Hartree-Fock or Kohn-Sham: the second derivatives at fixed density and the
   !! derivative Fock matrices, for trc_scf_hess. The formulation follows metalquicha's
   !! mqc_czt_df_hessian (MIT, same author): one object per perturbation, U^X below, and exchange
   !! through the occupied orbitals with every sum over an atom's own functions.
   !!
   !! NOTATION. P, Q, R auxiliary, i, j occupied. T^P = (mu nu|P), M = (P|Q) = L L^T, C the
   !! occupied orbitals, D = 2 C C^T, k the exact-exchange fraction. c = M^-1 T, d_P = c^P . D,
   !! c^P C the half-transformed c, and per perturbation X (one atom's x, y or z)
   !!
   !!   U^X = T^X - M^X c.
   !!
   !! The energy is E = 1/2 (T.D) M^-1 (T.D) - k sum_ij T_ij M^-1 T_ij. Its second derivative is
   !!
   !!   sum Y.T^XY + sum Z.M^XY + (U^X.D) M^-1 (U^Y.D) - 2k sum_ij U^X_ij M^-1 U^Y_ij,
   !!   Y^P = d_P D - 2k C (C^T c^P C) C^T,   Z_PQ = -d_P d_Q/2 + k sum_ij c^P_ij c^Q_ij,
   !!
   !! and the derivative of G = J - (k/2) K at fixed density, as kx + kx^T for K,
   !!
   !!   J^X = sum_P d_P T^X_P + sum_P c^P (U^X.D)_P,
   !!   kx  = 2 sum_Pj (T^X C)_mu j,P (c^P C)_nu j - sum_PQj (c^P C)_mu j M^X_PQ (c^Q C)_nu j.
   !!
   !! COST. U^X_ij is nocc^2 naux numbers, and forming it for 3N perturbations is an order too
   !! many. It never is formed. T^X has X's rows and columns of da = d(mu nu|P)/dR(mu) and X's own
   !! P (trc_df_hess_integrals), so every product becomes one contraction over all functions
   !! followed by sums over atoms' rows. With dac = da C, `it` = dac L^-T, S = C C^T and
   !! V(mu, nu, Q) = sum_j it(mu, j, Q) C(nu, j), two orbital-centre terms are
   !!
   !!   2 sum_(mu on X, nu on Y) [S(mu, nu) sum_jQ it(mu, j, Q) it(nu, j, Q) + sum_Q V(mu, nu, Q) V(nu, mu, Q)]
   !!
   !! and the auxiliary-centre ones are products of naux^2 matrices. The whole is of the fourth order:
   !! some tens of exchange builds of the SCF. Without exchange (k = 0) what is left of it is
   !! J^X's last sum, one GEMM of the fit with the batch's perturbations (coulomb_response).
   !!
   !! MEMORY. The device holds the SCF's fit, a few naux^2 and n^2 matrices, and one block: of
   !! auxiliary functions (n^2 each) or of occupied orbitals (n naux each). The (n, nocc, naux)
   !! tensors stay on the host, four with exchange while the skeleton runs and one after it, and
   !! cross the bus a block at a time, once per pass; each block's contractions cost thousands of
   !! flops a double moved.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cart, only: ncart => cart_ncart_of
   use trc_device_memory, only: device_memory_free_bytes
   use trc_df_hess_integrals, only: df_hess_integrals_3c_first, df_hess_integrals_3c_second, &
                                    df_hess_integrals_2c_first, df_hess_integrals_2c_second, DFH_LMAX, DFH_LMAX_AUX
   use trc_cphf_fit, only: trc_cphf_fit_t
   use trc_error, only: error_t, ERROR_GENERIC
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch
   use trc_scf_df, only: df_jk_t
   use trc_scf_df_response, only: scf_df_response_unpack_columns
   use trc_sph, only: sph_metric_cart_to_sph, sph_aux3c_to_sph, sph_cols_sph_to_cart
   use trc_step_table, only: step_table_t
   implicit none
   private
   public :: trc_df_hess_t, trc_df_hess_refusal

   integer, parameter :: ST_SETUP = 1, ST_D1 = 2, ST_SUMS = 3, ST_D2 = 4, ST_METRIC = 5, ST_OCC = 6, ST_AUX = 7, &
                         ST_FX3 = 8, ST_FX2 = 9, ST_FXJ = 10, NSTEP = 10
   character(len=22), parameter :: STEP_NAME(NSTEP) = [character(len=22) :: &
                                   "fit, orbitals", "(mu nu|P)^x", "contractions", "(mu nu|P)^xy", "(P|Q)^xy", &
                                   "U^x U^y, occupied", "U^x U^y, auxiliary", "F^x: K, 3c", "F^x: K, 2c", "F^x: J"]

   integer, parameter :: AUX_BLOCK_MAX = 256
   !! Auxiliary functions per block when memory allows.
   real(dp), parameter :: MEMORY_SHARE = 0.25_dp
   !! Of the free device memory, what a block may take: the derivative Fock matrices of a batch
   !! of atoms are resident beside it.
   real(dp), parameter :: HOST_BUDGET = 1.0e9_dp
   !! Bytes a block plans with on the host build.

   type :: atom_functions_t
      !! The functions of each atom: list(off(a) + 1 : off(a + 1)). Host and device.
      integer, allocatable :: off(:), list(:)
      integer, allocatable :: at(:)
      !! The atom of each function. Host.
   end type atom_functions_t

   type :: atom_gram_t
      !! A matrix over the perturbations, summed on the host.
      real(dp), allocatable :: value(:, :)
      real(dp), allocatable :: t(:)
      !! One product summed over its rows' atoms, (atoms, column functions). Device-resident.
   end type atom_gram_t

   type :: atom_term_t
      !! value(X, Y) += alpha times a product, directions x and y; `both`: the same into value(Y, X).
      real(dp) :: alpha
      integer :: x, y
      logical :: both
   end type atom_term_t

   type :: aux_block_t
      !! Whole auxiliary shells s0..s1: `nc` Cartesian functions, and the fitted ones p0 + 1 .. p0 + np.
      integer :: s0 = 0, s1 = 0, nc = 0, p0 = 0, np = 0
      type(trc_basis_t) :: part
   end type aux_block_t

   type :: trc_df_hess_t
      private
      integer, public :: aux_block = 0, occ_block = 0
      !! Cartesian auxiliary functions and occupied orbitals per block. 0: from the memory.
      type(trc_basis_t) :: aux
      !! The fitting basis, this object's own copy.
      real(dp) :: k = 1.0_dp
      !! The exact-exchange fraction.
      integer :: n = 0, no = 0, nx = 0, nxc = 0, npack = 0, natm = 0
      !! Cartesian functions, occupied orbitals, fitting functions, Cartesian ones, packed pairs, atoms.
      integer :: nblk = 1, nocc_block = 1
      type(atom_functions_t) :: ao, ax
      ! Device-resident, each component mapped on its own:
      real(dp), allocatable :: c(:, :), density(:, :)
      real(dp), allocatable :: dq(:)
      !! d over the fitting functions.
      real(dp), allocatable :: ut(:, :)
      !! L^-1 (U^X.D), (nx, 3 natm).
      real(dp), allocatable :: dj(:, :, :)
      !! d(P|Q)/dR_x(P).
      real(dp), allocatable :: j1(:, :, :), g1(:, :, :)
      !! sum_P d_P da(mu, nu, P) and sum_Pj dac(mu, j, P) (c^P C)(nu, j).
      ! Host, allocated with exchange:
      real(dp), allocatable :: cc(:, :, :)
      !! (n, nocc, nx) c^P C.
      real(dp), allocatable :: dac(:, :, :, :)
      !! (n, nocc, nx, 3) da C, then `it`. Gone after the skeleton.
      real(dp), allocatable :: csx(:, :, :, :)
      !! (nocc, nocc, nx, 3) C^T (da + da^T) C. Gone after the skeleton.
      type(step_table_t), public :: steps
   contains
      procedure :: setup => df_hess_setup
      procedure :: skeleton => df_hess_skeleton
      procedure :: matrices => df_hess_matrices
      procedure :: block_bytes => df_hess_block_bytes
      procedure :: shrink => df_hess_shrink
      procedure :: release => df_hess_release
   end type trc_df_hess_t

contains

   function trc_df_hess_refusal(b, aux, dfjk) result(why)
      !! Why these bases have no fitted Hessian here, or "".
      type(trc_basis_t), intent(in) :: b
      type(trc_basis_t), intent(in) :: aux
      type(df_jk_t), intent(in) :: dfjk
      character(len=:), allocatable :: why
      integer :: n, naux, npack
      why = ""
      if (.not. dfjk%is_ready() .or. .not. allocated(aux%sh_l)) then
         why = "it needs the fitting basis and the density fit the SCF ran with"
      else if (aux%natm /= b%natm) then
         why = "the auxiliary basis is on a different number of atoms than the orbital basis"
      else if (maxval(abs(aux%at_r - b%at_r)) > 1.0e-10_dp) then
         why = "the auxiliary basis is on a different geometry than the orbital basis"
      else if (any(aux%sh_at(1:aux%nshell) == 0)) then
         why = "a shell centre of the auxiliary basis matches no atom"
      else if (maxval(b%sh_l) > DFH_LMAX .or. maxval(aux%sh_l) > DFH_LMAX_AUX) then
         why = "this build has kernels up to l = "//to_string(DFH_LMAX)//" for the orbital and l = "// &
               to_string(DFH_LMAX_AUX)//" for the auxiliary basis, which have l = "//to_string(maxval(b%sh_l))// &
               " and "//to_string(maxval(aux%sh_l))
      end if
      if (len(why) > 0) return
      call dfjk%dims(n, naux, npack)
      if (n /= b%nao .or. naux /= merge(aux%nao_sph, aux%nao, aux%spherical)) then
         why = "the density fit does not belong to these bases"
      end if
   end function trc_df_hess_refusal

   subroutine df_hess_setup(this, b, aux, fit, lp, c, error)
      !! The dimensions, the metric's derivative, d and, with exchange, c^P C.
      class(trc_df_hess_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_basis_t), intent(in) :: aux
      !! Read on the host alone.
      type(trc_cphf_fit_t), intent(in) :: fit
      !! Borrowed from the SCF, its `k_scale` set.
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in), contiguous :: c(:, :)
      !! (Cartesian functions, occupied orbitals), device-resident.
      type(error_t), intent(inout) :: error
      type(timer_type) :: tc
      real(dp), allocatable :: djc(:, :, :), dpk(:)
      integer :: x
      call this%steps%init("df hessian", STEP_NAME)
      call this%steps%step_on(lp, ST_SETUP, tc)
      ! The caller's basis is a host copy whose on_device says otherwise: only this one is mapped.
      call aux%subset(1, aux%nshell, this%aux)
      call this%aux%to_device()
      this%k = fit%k_scale
      this%n = fit%n
      this%nx = fit%naux
      this%npack = fit%npack
      this%no = size(c, 2)
      this%nxc = aux%nao
      this%natm = b%natm
      call atom_functions(b, this%n, .false., this%ao)
      call atom_functions(aux, this%nx, aux%spherical, this%ax)

      allocate (this%c(this%n, this%no), this%density(this%n, this%n), this%dq(this%nx), this%ut(this%nx, 3*this%natm))
      allocate (this%dj(this%nx, this%nx, 3), this%j1(this%n, this%n, 3), this%g1(this%n, this%n, 3))
      !$acc enter data create(this%c, this%density, this%dq, this%ut, this%dj, this%j1, this%g1)
      call copy(int(this%n, int64)*this%no, c, this%c)
      call lp%gemm("N", "T", this%n, this%n, this%no, 2.0_dp, this%c, this%n, this%c, this%n, 0.0_dp, this%density, this%n)

      if (aux%spherical) then
         allocate (djc(this%nxc, this%nxc, 3))
         !$acc enter data create(djc)
         call df_hess_integrals_2c_first(this%aux, djc)
         do x = 1, 3
            call sph_metric_cart_to_sph(this%aux, lp, djc(1, 1, x), this%dj(1, 1, x))
         end do
         !$acc exit data delete(djc)
      else
         call df_hess_integrals_2c_first(this%aux, this%dj)
      end if

      allocate (dpk(this%npack))
      !$acc enter data create(dpk)
      call pack_doubled(this%n, this%npack, this%density, dpk)
      call lp%gemv("T", this%npack, this%nx, 1.0_dp, fit%bpk, this%npack, dpk, 0.0_dp, this%dq)
      call lp%trsm("L", "L", "T", this%nx, 1, 1.0_dp, fit%chol, this%nx, this%dq, this%nx)
      !$acc update self(this%dq)
      !$acc exit data delete(dpk)

      call choose_blocks(this)
      if (this%k /= 0.0_dp) call half_transformed_fit(this, lp, fit, error)
      call this%steps%step_off(lp, ST_SETUP, tc)
   end subroutine df_hess_setup

   subroutine df_hess_release(this)
      class(trc_df_hess_t), intent(inout) :: this
      if (.not. allocated(this%c)) return
      call this%aux%release()
      !$acc exit data delete(this%c, this%density, this%dq, this%ut, this%dj, this%j1, this%g1)
      deallocate (this%c, this%density, this%dq, this%ut, this%dj, this%j1, this%g1)
      !$acc exit data delete(this%ao%off, this%ao%list, this%ax%off, this%ax%list)
      deallocate (this%ao%off, this%ao%list, this%ao%at, this%ax%off, this%ax%list, this%ax%at)
      if (allocated(this%cc)) deallocate (this%cc)
      if (allocated(this%dac)) deallocate (this%dac)
      if (allocated(this%csx)) deallocate (this%csx)
   end subroutine df_hess_release

   subroutine atom_functions(b, nf, spherical, f)
      type(trc_basis_t), intent(in) :: b
      integer, intent(in) :: nf
      logical, intent(in) :: spherical
      type(atom_functions_t), intent(inout) :: f
      integer :: sh, a, i, n
      allocate (f%off(b%natm + 1), f%list(nf), f%at(nf))
      do sh = 1, b%nshell
         if (spherical) then
            f%at(b%sh_ao_sph(sh):b%sh_ao_sph(sh) + 2*b%sh_l(sh)) = b%sh_at(sh)
         else
            f%at(b%sh_ao(sh):b%sh_ao(sh) + ncart(b%sh_l(sh)) - 1) = b%sh_at(sh)
         end if
      end do
      n = 0
      do a = 1, b%natm
         f%off(a) = n
         do i = 1, nf
            if (f%at(i) /= a) cycle
            n = n + 1
            f%list(n) = i
         end do
      end do
      f%off(b%natm + 1) = n
      !$acc enter data copyin(f%off, f%list)
   end subroutine atom_functions

   pure subroutine block_sizes(this, per_aux, per_occ)
      !! Device bytes per auxiliary function and per occupied orbital of a block.
      class(trc_df_hess_t), intent(in) :: this
      real(dp), intent(out) :: per_aux, per_occ
      real(dp) :: n, o
      n = this%n
      o = this%no
      ! Cartesian and spherical da (up to 1.67 to 1), Y twice; with exchange three (n, n), six (n, nocc) and more.
      per_aux = 8.0_dp*10.0_dp*n**2
      if (this%k /= 0.0_dp) per_aux = per_aux + 8.0_dp*(3.0_dp*n**2 + 8.0_dp*n*o + 4.0_dp*o**2)
      per_occ = 8.0_dp*real(this%nx, dp)*(8.0_dp*n + 5.0_dp*o)
   end subroutine block_sizes

   subroutine choose_blocks(this)
      class(trc_df_hess_t), intent(inout) :: this
      real(dp) :: budget, per_aux, per_occ
      budget = real(device_memory_free_bytes(), dp)
      if (budget < 0.0_dp) then
         budget = HOST_BUDGET
      else
         budget = MEMORY_SHARE*budget
      end if
      call block_sizes(this, per_aux, per_occ)
      this%nblk = max(1, int(min(real(min(AUX_BLOCK_MAX, this%nxc), dp), budget/per_aux)))
      if (this%aux_block > 0) this%nblk = this%aux_block
      this%nocc_block = max(1, int(min(real(this%no, dp), budget/per_occ)))
      if (this%occ_block > 0) this%nocc_block = min(this%no, this%occ_block)
   end subroutine choose_blocks

   logical function df_hess_shrink(this) result(smaller)
      !! Halves the blocks that were not asked for by size; false when nothing is left to halve.
      class(trc_df_hess_t), intent(inout) :: this
      smaller = .false.
      ! block_bytes counts a whole shell, up to 15 functions, however small the block.
      if (this%aux_block <= 0 .and. this%nblk > 15) then
         this%nblk = max(15, this%nblk/2)
         smaller = .true.
      end if
      if (this%occ_block <= 0 .and. this%nocc_block > 1) then
         this%nocc_block = this%nocc_block/2
         smaller = .true.
      end if
   end function df_hess_shrink

   pure real(dp) function df_hess_block_bytes(this) result(bytes)
      !! Device memory `matrices` needs beside its result.
      class(trc_df_hess_t), intent(in) :: this
      real(dp) :: per_aux, per_occ
      call block_sizes(this, per_aux, per_occ)
      ! A shell is never cut: at least a g one.
      bytes = per_aux*max(15, this%nblk)
      if (this%k /= 0.0_dp) bytes = max(bytes, per_occ*this%nocc_block)
   end function df_hess_block_bytes

   subroutine half_transformed_fit(this, lp, fit, error)
      !! c^P C = sum_Q (B^Q C) (L^-1)_QP, on the host.
      class(trc_df_hess_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_cphf_fit_t), intent(in) :: fit
      type(error_t), intent(inout) :: error
      real(dp), allocatable :: tens(:, :, :), half(:, :, :), rows(:, :, :)
      integer :: p0, np, j0, nj
      integer :: stat(3)
      allocate (this%cc(this%n, this%no, this%nx), stat=stat(1))
      allocate (this%dac(this%n, this%no, this%nx, 3), stat=stat(2))
      allocate (this%csx(this%no, this%no, this%nx, 3), stat=stat(3))
      if (any(stat /= 0)) then
         call error%set(ERROR_GENERIC, "the analytic Hessian over a density fit needs "// &
                        to_string(4.0e-9_dp*8.0_dp*this%n*real(this%no, dp)*this%nx, "f0.1")// &
                        " GB of host memory for its half-transformed integrals")
         return
      end if
      associate (n => this%n, no => this%no, nx => this%nx)
         allocate (tens(n, n, this%nblk), half(n, no, this%nblk))
         !$acc enter data create(tens, half)
         do p0 = 0, nx - 1, this%nblk
            np = min(this%nblk, nx - p0)
            call scf_df_response_unpack_columns(n, this%npack, nx, np, p0 + 1, fit%bpk, tens)
            call lp%gemm_batched(trc_gemm_batch(n, no, n, np, sb=0_int64), tens, this%c, half)
            call store_columns(n*no, np, half, this%cc(1, 1, p0 + 1))
         end do
         !$acc exit data delete(tens, half)
         allocate (rows(n, this%nocc_block, nx))
         !$acc enter data create(rows)
         do j0 = 0, no - 1, this%nocc_block
            nj = min(this%nocc_block, no - j0)
            call load_rows(n, no, nx, j0, nj, this%cc, rows)
            call lp%trsm("R", "L", "N", n*nj, nx, 1.0_dp, fit%chol, nx, rows, n*nj)
            call store_rows(n, no, nx, j0, nj, rows, this%cc)
         end do
         !$acc exit data delete(rows)
      end associate
   end subroutine half_transformed_fit

   subroutine next_block(this, s0, block)
      !! The whole auxiliary shells from s0 on that `nblk` Cartesian functions hold, at least one.
      class(trc_df_hess_t), intent(in) :: this
      integer, intent(in) :: s0
      type(aux_block_t), intent(inout) :: block
      integer :: sh
      associate (aux => this%aux)
         block%s0 = s0
         block%s1 = s0
         block%nc = ncart(aux%sh_l(s0))
         do sh = s0 + 1, aux%nshell
            if (block%nc + ncart(aux%sh_l(sh)) > this%nblk) exit
            block%nc = block%nc + ncart(aux%sh_l(sh))
            block%s1 = sh
         end do
         call aux%subset(s0, block%s1, block%part)
         call block%part%to_device()
         if (aux%spherical) then
            block%p0 = aux%sh_ao_sph(s0) - 1
            block%np = block%part%nao_sph
         else
            block%p0 = aux%sh_ao(s0) - 1
            block%np = block%nc
         end if
      end associate
   end subroutine next_block

   subroutine first_derivatives(this, b, pl, lp, block, da)
      !! da(mu, nu, P, x) = d(mu nu|P)/dR_x(mu) over the block's fitting functions.
      class(trc_df_hess_t), intent(in) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: lp
      type(aux_block_t), intent(in) :: block
      real(dp), intent(inout) :: da(this%n, this%n, block%np, 3)
      real(dp), allocatable :: cart(:, :, :, :)
      integer :: x
      if (.not. this%aux%spherical) then
         call df_hess_integrals_3c_first(b, pl, block%part, da)
         return
      end if
      allocate (cart(this%n, this%n, block%nc, 3))
      !$acc enter data create(cart)
      call df_hess_integrals_3c_first(b, pl, block%part, cart)
      do x = 1, 3
         call sph_aux3c_to_sph(block%part, this%n, cart(1, 1, 1, x), da(1, 1, 1, x), lp)
      end do
      !$acc exit data delete(cart)
   end subroutine first_derivatives

   subroutine df_hess_skeleton(this, b, pl, lp, fit, half)
      !! The fitted energy's second derivatives at fixed density, half of them into `half`, and what
      !! `matrices` reads.
      class(trc_df_hess_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_cphf_fit_t), intent(in) :: fit
      real(dp), intent(inout) :: half(3*this%natm, 3*this%natm)
      !! Device-resident.
      type(aux_block_t) :: block
      type(timer_type) :: tc
      real(dp), allocatable :: da(:, :, :, :), ubar(:, :)
      type(atom_gram_t) :: gram
      integer :: s0
      allocate (ubar(this%nx, 3*this%natm), source=0.0_dp)
      call clear(size(this%j1, kind=int64), this%j1)
      call clear(size(this%g1, kind=int64), this%g1)
      s0 = 1
      do while (s0 <= this%aux%nshell)
         call next_block(this, s0, block)
         allocate (da(this%n, this%n, block%np, 3))
         !$acc enter data create(da)
         call this%steps%step_on(lp, ST_D1, tc)
         call first_derivatives(this, b, pl, lp, block, da)
         call this%steps%step_off(lp, ST_D1, tc)
         call this%steps%step_on(lp, ST_SUMS, tc)
         call coulomb_block(this, lp, block, da, ubar)
         if (this%k /= 0.0_dp) call exchange_block(this, lp, block, da)
         call this%steps%step_off(lp, ST_SUMS, tc)
         !$acc exit data delete(da)
         deallocate (da)
         call this%steps%step_on(lp, ST_D2, tc)
         call second_derivatives(this, b, pl, lp, block, half)
         call this%steps%step_off(lp, ST_D2, tc)
         call block%part%release()
         s0 = block%s1 + 1
      end do

      call this%steps%step_on(lp, ST_METRIC, tc)
      call metric_response(this, lp, fit, ubar)
      call lp%gemm("T", "N", 3*this%natm, 3*this%natm, this%nx, 0.5_dp, this%ut, this%nx, this%ut, this%nx, 1.0_dp, &
                   half, 3*this%natm)
      call metric_second_derivatives(this, lp, half)
      call this%steps%step_off(lp, ST_METRIC, tc)
      if (this%k == 0.0_dp) return
      allocate (gram%value(3*this%natm, 3*this%natm), source=0.0_dp)
      allocate (gram%t(this%natm*max(this%n, this%nx)))
      !$acc enter data create(gram%t)
      call this%steps%step_on(lp, ST_OCC, tc)
      call products_by_occupied(this, lp, fit, gram)
      call this%steps%step_off(lp, ST_OCC, tc)
      call this%steps%step_on(lp, ST_AUX, tc)
      call products_by_auxiliary(this, lp, gram)
      call this%steps%step_off(lp, ST_AUX, tc)
      deallocate (this%dac, this%csx)
      !$acc enter data copyin(gram%value)
      call axpy(int(3*this%natm, int64)**2, -this%k, gram%value, half)
      !$acc exit data delete(gram%value, gram%t)
   end subroutine df_hess_skeleton

   subroutine coulomb_block(this, lp, block, da, ubar)
      !! A block's part of j1 and of T^X.D.
      class(trc_df_hess_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: lp
      type(aux_block_t), intent(in) :: block
      real(dp), intent(in) :: da(this%n, this%n, block%np, 3)
      real(dp), intent(inout) :: ubar(this%nx, 3*this%natm)
      real(dp), allocatable :: v(:, :)
      integer :: x, p, mu, k
      allocate (v(this%n, block%np))
      !$acc enter data create(v)
      do x = 1, 3
         call lp%gemv("N", this%n**2, block%np, 1.0_dp, da(1, 1, 1, x), this%n**2, this%dq(block%p0 + 1), 1.0_dp, &
                      this%j1(1, 1, x))
         call row_products(this%n, block%np, da(1, 1, 1, x), this%density, v)
         !$acc update self(v)
         do p = 1, block%np
            do mu = 1, this%n
               k = 3*(this%ao%at(mu) - 1) + x
               ubar(block%p0 + p, k) = ubar(block%p0 + p, k) + 2.0_dp*v(mu, p)
            end do
            k = 3*(this%ax%at(block%p0 + p) - 1) + x
            ubar(block%p0 + p, k) = ubar(block%p0 + p, k) - 2.0_dp*sum(v(:, p))
         end do
      end do
      !$acc exit data delete(v)
   end subroutine coulomb_block

   subroutine exchange_block(this, lp, block, da)
      !! A block's part of g1, and its columns of dac and csx.
      class(trc_df_hess_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: lp
      type(aux_block_t), intent(in) :: block
      real(dp), intent(in) :: da(this%n, this%n, block%np, 3)
      real(dp), allocatable :: cc(:, :, :), s(:, :, :), css(:, :, :)
      integer :: x
      associate (n => this%n, no => this%no, np => block%np, p1 => block%p0 + 1)
         allocate (cc(n, no, np), s(n, no, np), css(no, no, np))
         !$acc enter data create(cc, s, css)
         call load_columns(n*no, np, this%cc(1, 1, p1), cc)
         do x = 1, 3
            call lp%gemm_batched(trc_gemm_batch(n, no, n, np, sb=0_int64), da(1, 1, 1, x), this%c, s)
            call store_columns(n*no, np, s, this%dac(1, 1, p1, x))
            call lp%gemm("N", "T", n, n, no*np, 1.0_dp, s, n, cc, n, 1.0_dp, this%g1(1, 1, x), n)
            call lp%gemm_batched(trc_gemm_batch(n, no, n, np, sb=0_int64, transa="T"), da(1, 1, 1, x), this%c, s, &
                                 beta=1.0_dp)
            call lp%gemm("T", "N", no, no*np, n, 1.0_dp, this%c, n, s, n, 0.0_dp, css, no)
            call store_columns(no*no, np, css, this%csx(1, 1, p1, x))
         end do
         !$acc exit data delete(cc, s, css)
      end associate
   end subroutine exchange_block

   subroutine second_derivatives(this, b, pl, lp, block, half)
      !! sum Y.T^XY over a block.
      class(trc_df_hess_t), intent(in) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: lp
      type(aux_block_t), intent(in) :: block
      real(dp), intent(inout) :: half(3*this%natm, 3*this%natm)
      real(dp), allocatable :: y(:, :, :), ycart(:, :, :), cc(:, :, :), coo(:, :, :)
      associate (n => this%n, no => this%no, np => block%np)
         allocate (y(n, n, np))
         !$acc enter data create(y)
         call clear(size(y, kind=int64), y)
         if (this%k /= 0.0_dp) then
            allocate (cc(n, no, np), coo(no, no, np))
            !$acc enter data create(cc, coo)
            call load_columns(n*no, np, this%cc(1, 1, block%p0 + 1), cc)
            call lp%gemm("T", "N", no, no*np, n, 1.0_dp, this%c, n, cc, n, 0.0_dp, coo, no)
            call lp%gemm("N", "N", n, no*np, no, 1.0_dp, this%c, n, coo, no, 0.0_dp, cc, n)
            call lp%gemm_batched(trc_gemm_batch(n, n, no, np, sb=0_int64, transb="T"), cc, this%c, y, &
                                 alpha=-2.0_dp*this%k)
            !$acc exit data delete(cc, coo)
         end if
         call add_scaled_copies(n, np, this%dq(block%p0 + 1), this%density, y)
         if (this%aux%spherical) then
            allocate (ycart(n, n, block%nc))
            !$acc enter data create(ycart)
            call sph_cols_sph_to_cart(block%part, n*n, y, ycart)
            call df_hess_integrals_3c_second(b, pl, block%part, ycart, half)
            !$acc exit data delete(ycart)
         else
            call df_hess_integrals_3c_second(b, pl, block%part, y, half)
         end if
         !$acc exit data delete(y)
      end associate
   end subroutine second_derivatives

   subroutine metric_response(this, lp, fit, ubar)
      !! ut = L^-1 (T^X.D - M^X d) from T^X.D.
      class(trc_df_hess_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: lp
      type(trc_cphf_fit_t), intent(in) :: fit
      real(dp), intent(inout) :: ubar(this%nx, 3*this%natm)
      real(dp), allocatable :: v(:, :), t(:, :)
      integer :: x, a, p, ndof
      ndof = 3*this%natm
      allocate (v(this%nx, 1), t(this%natm, this%nx))
      !$acc enter data create(v, t)
      do x = 1, 3
         call lp%gemv("N", this%nx, this%nx, 1.0_dp, this%dj(1, 1, x), this%nx, this%dq, 0.0_dp, v)
         call atom_weighted_rows(this%nx, this%natm, this%ax%off, this%ax%list, this%dq, this%dj(1, 1, x), t)
         !$acc update self(v, t)
         do p = 1, this%nx
            do a = 1, this%natm
               ubar(p, 3*(a - 1) + x) = ubar(p, 3*(a - 1) + x) - t(a, p)
            end do
            a = this%ax%at(p)
            ubar(p, 3*(a - 1) + x) = ubar(p, 3*(a - 1) + x) - v(p, 1)
         end do
      end do
      !$acc exit data delete(v, t)
      this%ut = ubar
      !$acc update device(this%ut)
      call lp%trsm("L", "L", "N", this%nx, ndof, 1.0_dp, fit%chol, this%nx, this%ut, this%nx)
   end subroutine metric_response

   subroutine metric_second_derivatives(this, lp, half)
      !! sum Z.M^XY
      class(trc_df_hess_t), intent(in) :: this
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(inout) :: half(3*this%natm, 3*this%natm)
      real(dp), allocatable :: z(:, :), zc(:, :), h(:, :), ht(:, :), cc(:, :, :), coo(:, :, :)
      integer :: j0, nj
      associate (n => this%n, no => this%no, nx => this%nx, nxc => this%nxc, aux => this%aux)
         allocate (z(nx, nx))
         !$acc enter data create(z)
         call lp%gemm("N", "T", nx, nx, 1, -0.5_dp, this%dq, nx, this%dq, nx, 0.0_dp, z, nx)
         if (this%k /= 0.0_dp) then
            allocate (cc(n, this%nocc_block, nx), coo(no, this%nocc_block, nx))
            !$acc enter data create(cc, coo)
            do j0 = 0, no - 1, this%nocc_block
               nj = min(this%nocc_block, no - j0)
               call load_rows(n, no, nx, j0, nj, this%cc, cc)
               call lp%gemm("T", "N", no, nj*nx, n, 1.0_dp, this%c, n, cc, n, 0.0_dp, coo, no)
               call lp%gemm("T", "N", nx, nx, no*nj, this%k, coo, no*nj, coo, no*nj, 1.0_dp, z, nx)
            end do
            !$acc exit data delete(cc, coo)
         end if
         if (aux%spherical) then
            ! Z over the Cartesian functions, two column expansions around a transpose.
            allocate (zc(nxc, nxc), h(nx, nxc), ht(nxc, nx))
            !$acc enter data create(zc, h, ht)
            call sph_cols_sph_to_cart(aux, nx, z, h)
            call lp%transpose(nx, nxc, h, nx, ht, nxc)
            call sph_cols_sph_to_cart(aux, nxc, ht, zc)
            call df_hess_integrals_2c_second(aux, zc, half)
            !$acc exit data delete(zc, h, ht)
         else
            call df_hess_integrals_2c_second(aux, z, half)
         end if
         !$acc exit data delete(z)
      end associate
   end subroutine metric_second_derivatives

   subroutine products_by_occupied(this, lp, fit, gram)
      !! What of sum_ij U^X_ij M^-1 U^Y_ij is one sum over an occupied orbital, a block of them at a
      !! time: everything but the second orbital-centre term of the header. dac becomes `it`.
      !! With coo = C^T c C and foo(P) = -(csx(P) + sum_Q dj(P, Q) coo(Q)), the auxiliary part of U^X_ij,R is
      !!
      !!   foo(R) [R on X] - sum_(Q on X) dj(Q, R) coo(Q).
      class(trc_df_hess_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_cphf_fit_t), intent(in) :: fit
      type(atom_gram_t), intent(inout) :: gram
      real(dp), allocatable :: it(:, :, :, :), cc(:, :, :), coo(:, :, :), foo(:, :, :, :), w(:, :, :, :), s(:, :)
      real(dp), allocatable :: minv(:, :), mdj(:, :, :), dmd(:, :), pq(:, :), coo2(:, :)
      integer :: j0, nj, x, y
      associate (n => this%n, no => this%no, nx => this%nx, nb => this%nocc_block)
         allocate (minv(nx, nx), mdj(nx, nx, 3), dmd(nx, nx), pq(nx, nx), coo2(nx, nx))
         allocate (it(n, nb, nx, 3), cc(n, nb, nx), coo(no, nb, nx), foo(no, nb, nx, 3), w(n, n, 3, 3), s(n, n))
         !$acc enter data create(minv, mdj, dmd, pq, coo2, it, cc, coo, foo, w, s)
         call identity(nx, minv)
         call lp%trsm("L", "L", "N", nx, nx, 1.0_dp, fit%chol, nx, minv, nx)
         call lp%trsm("L", "L", "T", nx, nx, 1.0_dp, fit%chol, nx, minv, nx)
         do y = 1, 3
            call lp%gemm("N", "T", nx, nx, nx, 1.0_dp, minv, nx, this%dj(1, 1, y), nx, 0.0_dp, mdj(1, 1, y), nx)
         end do
         call clear(size(w, kind=int64), w)
         call clear(size(coo2, kind=int64), coo2)
         do j0 = 0, no - 1, nb
            nj = min(nb, no - j0)
            call load_rows(n, no, nx, j0, nj, this%cc, cc)
            call lp%gemm("T", "N", no, nj*nx, n, 1.0_dp, this%c, n, cc, n, 0.0_dp, coo, no)
            do x = 1, 3
               call load_rows(no, no, nx, j0, nj, this%csx(1, 1, 1, x), foo(1, 1, 1, x))
               call lp%gemm("N", "T", no*nj, nx, nx, -1.0_dp, coo, no*nj, this%dj(1, 1, x), nx, -1.0_dp, &
                            foo(1, 1, 1, x), no*nj)
               call load_rows(n, no, nx, j0, nj, this%dac(1, 1, 1, x), it(1, 1, 1, x))
               call lp%trsm("R", "L", "T", n*nj, nx, 1.0_dp, fit%chol, nx, it(1, 1, 1, x), n*nj)
               call store_rows(n, no, nx, j0, nj, it(1, 1, 1, x), this%dac(1, 1, 1, x))
            end do

            ! Both on auxiliary centres, the metric's derivative twice: summed over the blocks.
            call lp%gemm("T", "N", nx, nx, no*nj, 1.0_dp, coo, no*nj, coo, no*nj, 1.0_dp, coo2, nx)
            do x = 1, 3
               call lp%gemm("T", "N", nx, nx, no*nj, 1.0_dp, foo(1, 1, 1, x), no*nj, coo, no*nj, 0.0_dp, pq, nx)
               do y = 1, 3
                  call add_atom_products(this, gram, this%ax, this%ax, 1, mdj(1, 1, y), pq, atom_term_t(-1.0_dp, x, y, .true.))
               end do
               do y = x, 3
                  call lp%gemm("T", "N", nx, nx, no*nj, 1.0_dp, foo(1, 1, 1, x), no*nj, foo(1, 1, 1, y), no*nj, &
                               0.0_dp, pq, nx)
                  call add_atom_products(this, gram, this%ax, this%ax, 1, minv, pq, atom_term_t(1.0_dp, x, y, x /= y))
               end do
            end do

            ! Both on orbital centres, the first term: summed over the blocks.
            do y = 1, 3
               do x = 1, y
                  call lp%gemm("N", "T", n, n, nj*nx, 1.0_dp, it(1, 1, 1, x), n, it(1, 1, 1, y), n, 1.0_dp, w(1, 1, x, y), n)
               end do
            end do

            ! One of each.
            do x = 1, 3
               call lp%trsm("R", "L", "N", n*nj, nx, 1.0_dp, fit%chol, nx, it(1, 1, 1, x), n*nj)
            end do
            do y = 1, 3
               call lp%gemm("N", "N", n, nj*nx, no, 1.0_dp, this%c, n, foo(1, 1, 1, y), no, 0.0_dp, cc, n)
               do x = 1, 3
                  call add_atom_products(this, gram, this%ao, this%ax, nj, it(1, 1, 1, x), cc, &
                                         atom_term_t(2.0_dp, x, y, .true.))
               end do
            end do
            call lp%gemm("N", "N", n, nj*nx, no, 1.0_dp, this%c, n, coo, no, 0.0_dp, cc, n)
            call mixed_metric_products(this, lp, nj, it, cc, pq, gram)
         end do
         do y = 1, 3
            do x = 1, y
               call lp%gemm("N", "N", nx, nx, nx, 1.0_dp, this%dj(1, 1, x), nx, mdj(1, 1, y), nx, 0.0_dp, dmd, nx)
               call add_atom_products(this, gram, this%ax, this%ax, 1, dmd, coo2, atom_term_t(1.0_dp, x, y, x /= y))
            end do
         end do
         call lp%gemm("N", "T", n, n, no, 1.0_dp, this%c, n, this%c, n, 0.0_dp, s, n)
         do y = 1, 3
            do x = 1, y
               call add_atom_products(this, gram, this%ao, this%ao, 1, s, w(1, 1, x, y), atom_term_t(2.0_dp, x, y, x /= y))
            end do
         end do
         !$acc exit data delete(minv, mdj, dmd, pq, coo2, it, cc, coo, foo, w, s)
      end associate
   end subroutine products_by_occupied

   subroutine mixed_metric_products(this, lp, nj, itc, ccoo, pq, gram)
      !! -2 sum_(mu on X, j) sum_(Q on Y) [sum_R itc(mu, j, R) dj(Q, R)] ccoo(mu, j, Q), and its transpose.
      class(trc_df_hess_t), intent(in) :: this
      type(trc_linalg_t), intent(in) :: lp
      integer, intent(in) :: nj
      real(dp), intent(in) :: itc(this%n, this%nocc_block, this%nx, 3)
      !! dac M^-1, packed as (n, nj, nx) for each direction.
      real(dp), intent(in) :: ccoo(this%n, nj, this%nx)
      real(dp), intent(inout) :: pq(this%nx, this%nx)
      type(atom_gram_t), intent(inout) :: gram
      real(dp), allocatable :: ra(:, :), rb(:, :), v(:)
      integer :: a, na, nmax, x, y, k, l, q
      nmax = 0
      do a = 1, this%natm
         nmax = max(nmax, this%ao%off(a + 1) - this%ao%off(a))
      end do
      if (nmax == 0) return
      associate (n => this%n, nx => this%nx)
         allocate (ra(nmax*nj, nx), rb(nmax*nj, nx), v(nx))
         !$acc enter data create(ra, rb, v)
         do a = 1, this%natm
            na = this%ao%off(a + 1) - this%ao%off(a)
            if (na == 0) cycle
            call gather_rows(n, nj*nx, na, this%ao%list(this%ao%off(a) + 1), ccoo, rb)
            do x = 1, 3
               k = 3*(a - 1) + x
               call gather_rows(n, nj*nx, na, this%ao%list(this%ao%off(a) + 1), itc(1, 1, 1, x), ra)
               call lp%gemm("T", "N", nx, nx, na*nj, 1.0_dp, rb, na*nj, ra, na*nj, 0.0_dp, pq, nx)
               do y = 1, 3
                  call row_sums(nx, this%dj(1, 1, y), pq, v)
                  !$acc update self(v)
                  do q = 1, nx
                     l = 3*(this%ax%at(q) - 1) + y
                     gram%value(k, l) = gram%value(k, l) - 2.0_dp*v(q)
                     gram%value(l, k) = gram%value(l, k) - 2.0_dp*v(q)
                  end do
               end do
            end do
         end do
         !$acc exit data delete(ra, rb, v)
      end associate
   end subroutine mixed_metric_products

   subroutine products_by_auxiliary(this, lp, gram)
      !! 2 sum_(mu on X, nu on Y) sum_Q V_x(mu, nu, Q) V_y(nu, mu, Q), a block of Q at a time.
      class(trc_df_hess_t), intent(in) :: this
      type(trc_linalg_t), intent(in) :: lp
      type(atom_gram_t), intent(inout) :: gram
      real(dp), allocatable :: it(:, :, :), v(:, :, :, :), w(:, :, :, :), ones(:, :)
      integer :: p0, np, x, y
      associate (n => this%n, no => this%no, nb => this%nblk)
         allocate (it(n, no, nb), v(n, n, nb, 3), w(n, n, 3, 3), ones(n, n))
         ones = 1.0_dp
         !$acc enter data create(it, v, w) copyin(ones)
         call clear(size(w, kind=int64), w)
         do p0 = 0, this%nx - 1, nb
            np = min(nb, this%nx - p0)
            do x = 1, 3
               call load_columns(n*no, np, this%dac(1, 1, p0 + 1, x), it)
               call lp%gemm_batched(trc_gemm_batch(n, n, no, np, sb=0_int64, transb="T"), it, this%c, v(1, 1, 1, x))
            end do
            do y = 1, 3
               do x = 1, y
                  call add_transposed_products(n, np, v(1, 1, 1, x), v(1, 1, 1, y), w(1, 1, x, y))
               end do
            end do
         end do
         do y = 1, 3
            do x = 1, y
               call add_atom_products(this, gram, this%ao, this%ao, 1, ones, w(1, 1, x, y), atom_term_t(2.0_dp, x, y, x /= y))
            end do
         end do
         !$acc exit data delete(it, v, w, ones)
      end associate
   end subroutine products_by_auxiliary

   subroutine add_atom_products(this, gram, rows, cols, ncopy, a, b, term)
      !! sum_(r on X, c on Y) sum_j a(r, j, c) b(r, j, c) over the rows' and the columns' functions.
      class(trc_df_hess_t), intent(in) :: this
      type(atom_gram_t), intent(inout) :: gram
      type(atom_functions_t), intent(in) :: rows, cols
      integer, intent(in) :: ncopy
      real(dp), intent(in) :: a(size(rows%list), ncopy, size(cols%list)), b(size(rows%list), ncopy, size(cols%list))
      type(atom_term_t), intent(in) :: term
      real(dp) :: v
      integer :: c, ia, k, l
      call atom_row_products(size(rows%list), ncopy, size(cols%list), this%natm, rows%off, rows%list, a, b, gram%t)
      do c = 1, size(cols%list)
         l = 3*(cols%at(c) - 1) + term%y
         do ia = 1, this%natm
            k = 3*(ia - 1) + term%x
            v = term%alpha*gram%t((c - 1)*this%natm + ia)
            gram%value(k, l) = gram%value(k, l) + v
            if (term%both) gram%value(l, k) = gram%value(l, k) + v
         end do
      end do
   end subroutine add_atom_products

   subroutine df_hess_matrices(this, b, pl, lp, fit, slot, fx)
      !! fx(:, :, x, slot(a)) += half matrices, H + H^T = G^X[D], for the atoms with a slot.
      class(trc_df_hess_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_cphf_fit_t), intent(in) :: fit
      integer, intent(in) :: slot(this%natm)
      real(dp), intent(inout) :: fx(this%n, this%n, 3, maxval(slot))
      !! Device-resident.
      type(aux_block_t) :: block
      type(timer_type) :: tc
      real(dp), allocatable :: da(:, :, :, :)
      integer :: s0, a, x, na
      s0 = 1
      do while (s0 <= this%aux%nshell)
         call next_block(this, s0, block)
         if (this%k /= 0.0_dp .or. any(slot(this%ax%at(block%p0 + 1:block%p0 + block%np)) > 0)) then
            allocate (da(this%n, this%n, block%np, 3))
            !$acc enter data create(da)
            call this%steps%step_on(lp, ST_D1, tc)
            call first_derivatives(this, b, pl, lp, block, da)
            call this%steps%step_off(lp, ST_D1, tc)
            call this%steps%step_on(lp, ST_FXJ, tc)
            call coulomb_centres(this, lp, block, slot, da, fx)
            call this%steps%step_off(lp, ST_FXJ, tc)
            call this%steps%step_on(lp, ST_FX3, tc)
            if (this%k /= 0.0_dp) call exchange_matrices(this, lp, block, slot, da, fx)
            call this%steps%step_off(lp, ST_FX3, tc)
            !$acc exit data delete(da)
            deallocate (da)
         end if
         call block%part%release()
         s0 = block%s1 + 1
      end do
      if (this%k /= 0.0_dp) then
         call this%steps%step_on(lp, ST_FX2, tc)
         call metric_exchange(this, lp, slot, fx)
         call this%steps%step_off(lp, ST_FX2, tc)
      end if

      call this%steps%step_on(lp, ST_FXJ, tc)
      do a = 1, this%natm
         if (slot(a) == 0) cycle
         na = this%ao%off(a + 1) - this%ao%off(a)
         do x = 1, 3
            call add_rows(this%n, na, this%ao%list(this%ao%off(a) + 1), 1.0_dp, this%j1(1, 1, x), fx(1, 1, x, slot(a)))
            if (this%k /= 0.0_dp) call add_rows(this%n, na, this%ao%list(this%ao%off(a) + 1), -this%k, this%g1(1, 1, x), &
                                                fx(1, 1, x, slot(a)))
         end do
      end do
      call coulomb_response(this, lp, fit, slot, fx)
      call this%steps%step_off(lp, ST_FXJ, tc)
   end subroutine df_hess_matrices

   subroutine coulomb_response(this, lp, fit, slot, fx)
      !! Half of sum_P c^P (U^X.D)_P = B ut. B is read once for as many perturbations as fit where
      !! the integral block was, not once for each.
      class(trc_df_hess_t), intent(in) :: this
      type(trc_linalg_t), intent(in) :: lp
      type(trc_cphf_fit_t), intent(in) :: fit
      integer, intent(in) :: slot(this%natm)
      real(dp), intent(inout) :: fx(this%n, this%n, 3, maxval(slot))
      real(dp), allocatable :: jpk(:, :), ut(:, :)
      integer, allocatable :: cols(:)
      integer :: ncol, nk, k0, a, x
      ncol = 3*maxval(slot)
      if (ncol == 0) return
      allocate (cols(ncol))
      do a = 1, this%natm
         if (slot(a) == 0) cycle
         do x = 1, 3
            cols(3*(slot(a) - 1) + x) = 3*(a - 1) + x
         end do
      end do
      ! block_sizes counts ten (n, n) an auxiliary function: twenty of these columns.
      nk = min(ncol, 10*this%nblk)
      allocate (jpk(this%npack, nk), ut(this%nx, ncol))
      !$acc enter data copyin(cols) create(jpk, ut)
      call gather_columns(this%nx, ncol, cols, this%ut, ut)
      do k0 = 0, ncol - 1, nk
         a = min(nk, ncol - k0)
         call lp%gemm("N", "N", this%npack, a, this%nx, 1.0_dp, fit%bpk, this%npack, ut(1, k0 + 1), this%nx, 0.0_dp, &
                      jpk, this%npack)
         call add_packed(this%n, this%npack, a, 0.5_dp, jpk, fx(1, 1, mod(k0, 3) + 1, k0/3 + 1))
      end do
      !$acc exit data delete(cols, jpk, ut)
   end subroutine coulomb_response

   subroutine coulomb_centres(this, lp, block, slot, da, fx)
      !! -sum_(P on X) d_P da(:, :, P)
      class(trc_df_hess_t), intent(in) :: this
      type(trc_linalg_t), intent(in) :: lp
      type(aux_block_t), intent(in) :: block
      integer, intent(in) :: slot(this%natm)
      real(dp), intent(in) :: da(this%n, this%n, block%np, 3)
      real(dp), intent(inout) :: fx(this%n, this%n, 3, maxval(slot))
      real(dp), allocatable :: d(:)
      integer :: a, x
      allocate (d(block%np))
      !$acc enter data create(d)
      do a = 1, this%natm
         if (slot(a) == 0) cycle
         if (.not. any(this%ax%at(block%p0 + 1:block%p0 + block%np) == a)) cycle
         d = merge(this%dq(block%p0 + 1:block%p0 + block%np), 0.0_dp, this%ax%at(block%p0 + 1:block%p0 + block%np) == a)
         !$acc update device(d)
         do x = 1, 3
            call lp%gemv("N", this%n**2, block%np, -1.0_dp, da(1, 1, 1, x), this%n**2, d, 1.0_dp, fx(1, 1, x, slot(a)))
         end do
      end do
      !$acc exit data delete(d)
   end subroutine coulomb_centres

   subroutine exchange_matrices(this, lp, block, slot, da, fx)
      !! -(k/2) kx of a block, without the terms g1 and M^X:
      !!   kx = 2 sum_(lam on X, P) da(lam, mu, P) sum_j C(lam, j) cc(nu, j, P)
      !!      - 2 sum_(P on X, j) [(da + da^T) C](mu, j, P) cc(nu, j, P).
      class(trc_df_hess_t), intent(in) :: this
      type(trc_linalg_t), intent(in) :: lp
      type(aux_block_t), intent(in) :: block
      integer, intent(in) :: slot(this%natm)
      real(dp), intent(in) :: da(this%n, this%n, block%np, 3)
      real(dp), intent(inout) :: fx(this%n, this%n, 3, maxval(slot))
      real(dp), allocatable :: cc(:, :, :), e(:, :, :), s(:, :, :), ra(:, :), re(:, :), ccx(:, :), sx(:, :)
      integer, allocatable :: cols(:)
      integer :: a, x, na, nmax, npa, p
      logical :: centred
      associate (n => this%n, no => this%no, np => block%np)
         nmax = 0
         centred = .false.
         do a = 1, this%natm
            if (slot(a) == 0) cycle
            nmax = max(nmax, this%ao%off(a + 1) - this%ao%off(a))
            centred = centred .or. any(this%ax%at(block%p0 + 1:block%p0 + np) == a)
         end do
         allocate (cc(n, no, np), e(n, n, np), ra(nmax*np, n), re(nmax*np, n))
         !$acc enter data create(cc, e, ra, re)
         call load_columns(n*no, np, this%cc(1, 1, block%p0 + 1), cc)
         call lp%gemm_batched(trc_gemm_batch(n, n, no, np, sa=0_int64, transb="T"), this%c, cc, e)
         do a = 1, this%natm
            na = this%ao%off(a + 1) - this%ao%off(a)
            if (slot(a) == 0 .or. na == 0) cycle
            call gather_pairs(n, np, na, this%ao%list(this%ao%off(a) + 1), e, re)
            do x = 1, 3
               call gather_pairs(n, np, na, this%ao%list(this%ao%off(a) + 1), da(1, 1, 1, x), ra)
               call lp%gemm("T", "N", n, n, na*np, -this%k, ra, na*np, re, na*np, 1.0_dp, fx(1, 1, x, slot(a)), n)
            end do
         end do
         !$acc exit data delete(e, ra, re)
         deallocate (e, ra, re)
         if (centred) then
            allocate (s(n, no, np), ccx(n*no, np), sx(n*no, np))
            !$acc enter data create(s, ccx, sx)
            do x = 1, 3
               call lp%gemm_batched(trc_gemm_batch(n, no, n, np, sb=0_int64), da(1, 1, 1, x), this%c, s)
               call lp%gemm_batched(trc_gemm_batch(n, no, n, np, sb=0_int64, transa="T"), da(1, 1, 1, x), this%c, s, &
                                    beta=1.0_dp)
               do a = 1, this%natm
                  if (slot(a) == 0) cycle
                  cols = pack([(p, p=1, np)], this%ax%at(block%p0 + 1:block%p0 + np) == a)
                  npa = size(cols)
                  if (npa == 0) cycle
                  !$acc enter data copyin(cols)
                  call gather_columns(n*no, npa, cols, cc, ccx)
                  call gather_columns(n*no, npa, cols, s, sx)
                  !$acc exit data delete(cols)
                  call lp%gemm("N", "T", n, n, no*npa, this%k, sx, n, ccx, n, 1.0_dp, fx(1, 1, x, slot(a)), n)
               end do
            end do
            !$acc exit data delete(s, ccx, sx)
         end if
         !$acc exit data delete(cc)
      end associate
   end subroutine exchange_matrices

   subroutine metric_exchange(this, lp, slot, fx)
      !! -(k/2) kx for kx = -2 sum_(P on X, Qj) cc(mu, j, Q) dj(P, Q) cc(nu, j, P), whose symmetric
      !! part is the metric's term.
      class(trc_df_hess_t), intent(in) :: this
      type(trc_linalg_t), intent(in) :: lp
      integer, intent(in) :: slot(this%natm)
      real(dp), intent(inout) :: fx(this%n, this%n, 3, maxval(slot))
      real(dp), allocatable :: cc(:, :, :), ccx(:, :), t(:, :), djx(:, :)
      integer :: a, x, j0, nj, npa, nmax
      nmax = 0
      do a = 1, this%natm
         if (slot(a) > 0) nmax = max(nmax, this%ax%off(a + 1) - this%ax%off(a))
      end do
      if (nmax == 0) return
      associate (n => this%n, no => this%no, nx => this%nx, nb => this%nocc_block)
         allocate (cc(n, nb, nx), ccx(n*nb, nmax), t(n*nb, nmax), djx(nmax, nx))
         !$acc enter data create(cc, ccx, t, djx)
         do j0 = 0, no - 1, nb
            nj = min(nb, no - j0)
            call load_rows(n, no, nx, j0, nj, this%cc, cc)
            do a = 1, this%natm
               npa = this%ax%off(a + 1) - this%ax%off(a)
               if (slot(a) == 0 .or. npa == 0) cycle
               call gather_columns(n*nj, npa, this%ax%list(this%ax%off(a) + 1), cc, ccx)
               do x = 1, 3
                  call gather_rows(nx, nx, npa, this%ax%list(this%ax%off(a) + 1), this%dj(1, 1, x), djx)
                  call lp%gemm("N", "T", n*nj, npa, nx, 1.0_dp, cc, n*nj, djx, npa, 0.0_dp, t, n*nj)
                  call lp%gemm("N", "T", n, n, nj*npa, this%k, t, n, ccx, n, 1.0_dp, fx(1, 1, x, slot(a)), n)
               end do
            end do
         end do
         !$acc exit data delete(cc, ccx, t, djx)
      end associate
   end subroutine metric_exchange

   ! --- host tensors, a block at a time ------------------------------------

   subroutine load_columns(m, np, t, block)
      !! Host columns onto the device.
      integer, intent(in) :: m, np
      real(dp), intent(in) :: t(m, np)
      real(dp), intent(inout) :: block(m, np)
      block = t
      !$acc update device(block)
   end subroutine load_columns

   subroutine store_columns(m, np, block, t)
      integer, intent(in) :: m, np
      real(dp), intent(inout) :: block(m, np)
      real(dp), intent(inout) :: t(m, np)
      !$acc update self(block)
      t = block
   end subroutine store_columns

   subroutine load_rows(m, no, nx, j0, nj, t, block)
      !! The occupied orbitals j0 + 1 .. j0 + nj of a host tensor onto the device.
      integer, intent(in) :: m, no, nx, j0, nj
      real(dp), intent(in) :: t(m, no, nx)
      real(dp), intent(inout) :: block(m, nj, nx)
      block = t(:, j0 + 1:j0 + nj, :)
      !$acc update device(block)
   end subroutine load_rows

   subroutine store_rows(m, no, nx, j0, nj, block, t)
      integer, intent(in) :: m, no, nx, j0, nj
      real(dp), intent(inout) :: block(m, nj, nx)
      real(dp), intent(inout) :: t(m, no, nx)
      !$acc update self(block)
      t(:, j0 + 1:j0 + nj, :) = block
   end subroutine store_rows

   ! --- elementwise device loops, over explicit-shape dummies ---------------

   subroutine clear(n, a)
      integer(int64), intent(in) :: n
      real(dp), intent(inout) :: a(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         a(i) = 0.0_dp
      end do
   end subroutine clear

   subroutine copy(n, x, y)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         y(i) = x(i)
      end do
   end subroutine copy

   subroutine axpy(n, alpha, x, y)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         y(i) = y(i) + alpha*x(i)
      end do
   end subroutine axpy

   subroutine identity(n, a)
      integer, intent(in) :: n
      real(dp), intent(inout) :: a(n, n)
      integer :: i, j
      do concurrent(j=1:n, i=1:n)
         a(i, j) = merge(1.0_dp, 0.0_dp, i == j)
      end do
   end subroutine identity

   subroutine pack_doubled(n, npack, d, dpk)
      !! The lower triangle of a symmetric matrix, the off-diagonal elements doubled.
      integer, intent(in) :: n, npack
      real(dp), intent(in) :: d(n, n)
      real(dp), intent(inout) :: dpk(npack)
      integer :: t, mu, nu
      do concurrent(t=0:n*n - 1) local(mu, nu)
         nu = t/n + 1
         mu = t - (nu - 1)*n + 1
         if (mu >= nu) dpk(mu*(mu - 1)/2 + nu) = merge(1.0_dp, 2.0_dp, mu == nu)*d(mu, nu)
      end do
   end subroutine pack_doubled

   subroutine add_packed(n, npack, nd, alpha, xpk, x)
      !! x += alpha times symmetric matrices stored packed.
      integer, intent(in) :: n, npack, nd
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: xpk(npack, nd)
      real(dp), intent(inout) :: x(n, n, nd)
      integer(int64) :: t, n2
      integer :: r, k, mu, nu, hi, lo
      n2 = int(n, int64)**2
      do concurrent(t=0:n2*nd - 1) local(r, k, mu, nu, hi, lo)
         k = int(t/n2) + 1
         r = int(t - (k - 1)*n2)
         nu = r/n + 1
         mu = r - (nu - 1)*n + 1
         hi = max(mu, nu)
         lo = min(mu, nu)
         x(mu, nu, k) = x(mu, nu, k) + alpha*xpk(hi*(hi - 1)/2 + lo, k)
      end do
   end subroutine add_packed

   subroutine add_rows(n, na, rows, alpha, a, x)
      !! x(rows, :) += alpha a(rows, :)
      integer, intent(in) :: n, na
      integer, intent(in) :: rows(na)
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: a(n, n)
      real(dp), intent(inout) :: x(n, n)
      integer :: t, l, j
      do concurrent(t=0:na*n - 1) local(l, j)
         j = t/na + 1
         l = rows(t - (j - 1)*na + 1)
         x(l, j) = x(l, j) + alpha*a(l, j)
      end do
   end subroutine add_rows

   subroutine add_scaled_copies(n, np, d, a, y)
      !! y(:, :, P) += d(P) a
      integer, intent(in) :: n, np
      real(dp), intent(in) :: d(np), a(n, n)
      real(dp), intent(inout) :: y(n, n, np)
      integer(int64) :: t, n2
      integer :: p, r, mu, nu
      n2 = int(n, int64)**2
      do concurrent(t=0:n2*np - 1) local(p, r, mu, nu)
         p = int(t/n2) + 1
         r = int(t - (p - 1)*n2)
         nu = r/n + 1
         mu = r - (nu - 1)*n + 1
         y(mu, nu, p) = y(mu, nu, p) + d(p)*a(mu, nu)
      end do
   end subroutine add_scaled_copies

   subroutine row_products(n, np, a, d, v)
      !! v(mu, P) = sum_nu a(mu, nu, P) d(mu, nu)
      integer, intent(in) :: n, np
      real(dp), intent(in) :: a(n, n, np), d(n, n)
      real(dp), intent(inout) :: v(n, np)
      integer :: t, mu, nu, p
      real(dp) :: s
      do concurrent(t=0:n*np - 1) local(mu, nu, p, s)
         p = t/n + 1
         mu = t - (p - 1)*n + 1
         s = 0.0_dp
         do nu = 1, n
            s = s + a(mu, nu, p)*d(mu, nu)
         end do
         v(mu, p) = s
      end do
   end subroutine row_products

   subroutine row_sums(n, a, bt, v)
      !! v(q) = sum_r a(q, r) bt(q, r)
      integer, intent(in) :: n
      real(dp), intent(in) :: a(n, n), bt(n, n)
      real(dp), intent(inout) :: v(n)
      integer :: q, r
      real(dp) :: s
      do concurrent(q=1:n) local(r, s)
         s = 0.0_dp
         do r = 1, n
            s = s + a(q, r)*bt(q, r)
         end do
         v(q) = s
      end do
   end subroutine row_sums

   subroutine atom_weighted_rows(n, natm, off, list, d, a, t)
      !! t(atom, c) = sum_(r on atom) d(r) a(r, c)
      integer, intent(in) :: n, natm
      integer, intent(in) :: off(natm + 1), list(n)
      real(dp), intent(in) :: d(n), a(n, n)
      real(dp), intent(inout) :: t(natm, n)
      integer :: i, ia, c, l
      real(dp) :: s
      do concurrent(i=0:natm*n - 1) local(ia, c, l, s)
         c = i/natm + 1
         ia = i - (c - 1)*natm + 1
         s = 0.0_dp
         do l = off(ia) + 1, off(ia + 1)
            s = s + d(list(l))*a(list(l), c)
         end do
         t(ia, c) = s
      end do
   end subroutine atom_weighted_rows

   subroutine atom_row_products(m, ncopy, nf, natm, off, list, a, b, t)
      !! t(atom, f) = sum_(r on atom) sum_j a(r, j, f) b(r, j, f), on the host too.
      integer, intent(in) :: m, ncopy, nf, natm
      integer, intent(in) :: off(natm + 1), list(m)
      real(dp), intent(in) :: a(m, ncopy, nf), b(m, ncopy, nf)
      real(dp), intent(inout) :: t(natm, nf)
      integer :: i, ia, f, j, l
      real(dp) :: s
      do concurrent(i=0:natm*nf - 1) local(ia, f, j, l, s)
         f = i/natm + 1
         ia = i - (f - 1)*natm + 1
         s = 0.0_dp
         do j = 1, ncopy
            do l = off(ia) + 1, off(ia + 1)
               s = s + a(list(l), j, f)*b(list(l), j, f)
            end do
         end do
         t(ia, f) = s
      end do
      !$acc update self(t)
   end subroutine atom_row_products

   subroutine add_transposed_products(n, np, va, vb, w)
      !! w(mu, nu) += sum_Q va(mu, nu, Q) vb(nu, mu, Q)
      integer, intent(in) :: n, np
      real(dp), intent(in) :: va(n, n, np), vb(n, n, np)
      real(dp), intent(inout) :: w(n, n)
      integer :: t, mu, nu, q
      real(dp) :: s
      do concurrent(t=0:n*n - 1) local(mu, nu, q, s)
         nu = t/n + 1
         mu = t - (nu - 1)*n + 1
         s = 0.0_dp
         do q = 1, np
            s = s + va(mu, nu, q)*vb(nu, mu, q)
         end do
         w(mu, nu) = w(mu, nu) + s
      end do
   end subroutine add_transposed_products

   subroutine gather_rows(m, ncol, na, rows, a, g)
      !! g(l, c) = a(rows(l), c)
      integer, intent(in) :: m, ncol, na
      integer, intent(in) :: rows(na)
      real(dp), intent(in) :: a(m, ncol)
      real(dp), intent(inout) :: g(na, ncol)
      integer(int64) :: t
      integer :: l, c
      do concurrent(t=0:int(na, int64)*ncol - 1) local(l, c)
         c = int(t/na) + 1
         l = int(t - int(c - 1, int64)*na) + 1
         g(l, c) = a(rows(l), c)
      end do
   end subroutine gather_rows

   subroutine gather_columns(m, na, cols, a, g)
      !! g(:, l) = a(:, cols(l))
      integer, intent(in) :: m, na
      integer, intent(in) :: cols(na)
      real(dp), intent(in) :: a(m, *)
      real(dp), intent(inout) :: g(m, na)
      integer(int64) :: t
      integer :: l, r
      do concurrent(t=0:int(m, int64)*na - 1) local(l, r)
         l = int(t/m) + 1
         r = int(t - int(l - 1, int64)*m) + 1
         g(r, l) = a(r, cols(l))
      end do
   end subroutine gather_columns

   subroutine gather_pairs(n, np, na, rows, a, g)
      !! g(l, P, nu) = a(rows(l), nu, P)
      integer, intent(in) :: n, np, na
      integer, intent(in) :: rows(na)
      real(dp), intent(in) :: a(n, n, np)
      real(dp), intent(inout) :: g(na, np, n)
      integer(int64) :: t, nap
      integer :: l, p, nu, r
      nap = int(na, int64)*np
      do concurrent(t=0:nap*n - 1) local(l, p, nu, r)
         nu = int(t/nap) + 1
         r = int(t - (nu - 1)*nap)
         p = r/na + 1
         l = r - (p - 1)*na + 1
         g(l, p, nu) = a(rows(l), nu, p)
      end do
   end subroutine gather_pairs

end module trc_df_hess
