module trc_cphf_fit
   !!
   !! The density-fitted response potential of a closed shell, for several densities at once:
   !! the --df counterpart of the Fock pass in trc_cphf_problem_t.
   !!
   !! Every density a coupled-perturbed solve or a Hessian needs has the occupied orbitals on one
   !! side, X = Y C_o^T + C_o Y^T, and every use of its potential is G[X] C_o with
   !! G = J - (a_x/2) K. With B the fitted tensor (trc_scf_df), b^P = B^P C_o:
   !!
   !!   J[X]     = sum_P B^P (B^P . X)                            on the packed storage, two GEMMs,
   !!   K[X] C_o = sum_P B^P W^P,  W^P = Y (C_o^T b^P) + C_o (Y^T b^P).
   !!
   !! J goes to the caller's potential matrix, which the functional's kernel adds to as well, and
   !! K C_o to `kc`. A block of B is unpacked, and b^P formed, once for all the densities of a pass.
   !! Per density J is 4 npack naux flops and K 2 n^2 nocc naux + 6 n nocc^2 naux.
   !! trc_scf_df_response's df_rotation_t does the same for one density with the virtual-virtual
   !! block of B in memory.
   !!
   use pic_types, only: dp, int64
   use trc_device_memory, only: device_memory_free_bytes
   use trc_linalg, only: trc_linalg_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_df_response, only: scf_df_response_unpack_columns
   implicit none
   private
   public :: trc_cphf_fit_t

   real(dp), parameter :: BLOCK_BYTES = 2.0e9_dp
   !! At most, for a block of unpacked B and its half-transformed tensors.
   real(dp), parameter :: MEMORY_SHARE = 0.5_dp
   !! Of the free device memory, what a block may take.

   type :: trc_cphf_fit_t
      real(dp), allocatable :: bpk(:, :), chol(:, :)
      !! The SCF's B and Cholesky factor of the metric, moved here by `borrow` and back by
      !! `give_back`: a second copy of B would not fit beside the first.
      real(dp) :: k_scale = 1.0_dp
      !! a_x, one for Hartree-Fock. Zero: no exchange, and `kc` stays zero.
      integer :: aux_block = 0
      !! Auxiliary functions per block. 0: from the memory.
      integer :: n = 0, naux = 0, npack = 0, nocc = 0, np = 0
      real(dp), allocatable :: y(:, :, :)
      !! (n, nocc, densities) Y, the caller's to fill. Device-resident, as everything below.
      real(dp), allocatable :: kc(:, :, :)
      !! -(a_x/2) K C_o, the result.
      real(dp), allocatable :: xpk(:, :), t(:, :)
      !! Packed densities, off-diagonal doubled, then the packed J; and B^P . X.
      real(dp), allocatable :: tens(:, :, :), b(:, :, :), boo(:, :, :), w(:, :, :), m(:, :, :)
      !! (n, n, np) B; (n, np, nocc) b and W; (nocc, np, nocc) C_o^T b and Y^T b.
   contains
      procedure :: borrow => fit_borrow
      procedure :: give_back => fit_give_back
      procedure :: init => fit_init
      procedure :: build => fit_build
      procedure :: release => fit_release
      procedure :: column_bytes => fit_column_bytes
   end type trc_cphf_fit_t

contains

   subroutine fit_borrow(this, dfjk)
      !! Take the SCF's fit over; it is of no use to its owner before `give_back`. The device
      !! copies follow the host addresses, which move_alloc keeps.
      class(trc_cphf_fit_t), intent(inout) :: this
      type(df_jk_t), intent(inout) :: dfjk
      call dfjk%dims(this%n, this%naux, this%npack)
      call move_alloc(dfjk%bpk, this%bpk)
      call move_alloc(dfjk%chol, this%chol)
   end subroutine fit_borrow

   subroutine fit_give_back(this, dfjk)
      class(trc_cphf_fit_t), intent(inout) :: this
      type(df_jk_t), intent(inout) :: dfjk
      if (allocated(this%bpk)) call move_alloc(this%bpk, dfjk%bpk)
      if (allocated(this%chol)) call move_alloc(this%chol, dfjk%chol)
   end subroutine fit_give_back

   pure real(dp) function fit_column_bytes(this, nocc) result(bytes)
      !! Device memory per density of a pass, without the caller's own matrices.
      class(trc_cphf_fit_t), intent(in) :: this
      integer, intent(in) :: nocc
      bytes = 8.0_dp*(real(this%npack, dp) + real(this%naux, dp) + 2.0_dp*real(this%n, dp)*real(nocc, dp))
   end function fit_column_bytes

   subroutine fit_init(this, nocc, nb)
      class(trc_cphf_fit_t), intent(inout) :: this
      integer, intent(in) :: nocc
      integer, intent(in) :: nb
      !! Densities per pass.
      real(dp) :: per_aux, budget, free
      this%nocc = nocc
      allocate (this%y(this%n, nocc, nb), this%kc(this%n, nocc, nb), this%xpk(this%npack, nb), this%t(this%naux, nb))
      !$acc enter data create(this%y, this%kc, this%xpk, this%t)
      this%np = 0
      if (this%k_scale /= 0.0_dp) then
         per_aux = 8.0_dp*(real(this%n, dp)**2 + 2.0_dp*real(this%n, dp)*real(nocc, dp) + 2.0_dp*real(nocc, dp)**2)
         budget = BLOCK_BYTES
         free = real(device_memory_free_bytes(), dp)
         if (free >= 0.0_dp) budget = min(budget, MEMORY_SHARE*free)
         this%np = max(1, int(min(real(this%naux, dp), budget/per_aux)))
         if (this%aux_block > 0) this%np = min(this%aux_block, this%naux)
      end if
      allocate (this%tens(this%n, this%n, this%np), this%b(this%n, this%np, nocc), this%w(this%n, this%np, nocc), &
                this%boo(nocc, this%np, nocc), this%m(nocc, this%np, nocc))
      !$acc enter data create(this%tens, this%b, this%w, this%boo, this%m)
   end subroutine fit_init

   subroutine fit_release(this)
      class(trc_cphf_fit_t), intent(inout) :: this
      if (.not. allocated(this%y)) return
      !$acc exit data delete(this%y, this%kc, this%xpk, this%t, this%tens, this%b, this%w, this%boo, this%m)
      deallocate (this%y, this%kc, this%xpk, this%t, this%tens, this%b, this%w, this%boo, this%m)
   end subroutine fit_release

   subroutine fit_build(this, lp, c, nd, d, g)
      !! g := J[d], and `kc` from `y`, for the first nd densities d = y C_o^T + C_o y^T.
      class(trc_cphf_fit_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: lp
      real(dp), intent(in) :: c(this%n, this%nocc)
      !! The occupied orbitals, device-resident.
      integer, intent(in) :: nd
      real(dp), intent(in) :: d(this%n, this%n, nd)
      real(dp), intent(inout) :: g(this%n, this%n, nd)
      integer :: p0, np, k, n, no
      n = this%n
      no = this%nocc
      call pack_doubled(n, this%npack, nd, d, this%xpk)
      call lp%gemm("T", "N", this%naux, nd, this%npack, 1.0_dp, this%bpk, this%npack, this%xpk, this%npack, &
                   0.0_dp, this%t, this%naux)
      call lp%gemm("N", "N", this%npack, nd, this%naux, 1.0_dp, this%bpk, this%npack, this%t, this%naux, &
                   0.0_dp, this%xpk, this%npack)
      call unpack_symmetric(n, this%npack, nd, this%xpk, g)
      call clear(int(n, int64)*no*nd, this%kc)
      if (this%k_scale == 0.0_dp) return
      do p0 = 1, this%naux, this%np
         np = min(this%np, this%naux - p0 + 1)
         call scf_df_response_unpack_columns(n, this%npack, this%naux, np, p0, this%bpk, this%tens)
         call lp%gemm("T", "N", n*np, no, n, 1.0_dp, this%tens, n, c, n, 0.0_dp, this%b, n*np)
         call lp%gemm("T", "N", no, np*no, n, 1.0_dp, c, n, this%b, n, 0.0_dp, this%boo, no)
         do k = 1, nd
            call lp%gemm("T", "N", no, np*no, n, 1.0_dp, this%y(1, 1, k), n, this%b, n, 0.0_dp, this%m, no)
            call lp%gemm("N", "N", n, np*no, no, 1.0_dp, this%y(1, 1, k), n, this%boo, no, 0.0_dp, this%w, n)
            call lp%gemm("N", "N", n, np*no, no, 1.0_dp, c, n, this%m, no, 1.0_dp, this%w, n)
            call lp%gemm("N", "N", n, no, n*np, -0.5_dp*this%k_scale, this%tens, n, this%w, n*np, 1.0_dp, &
                         this%kc(1, 1, k), n)
         end do
      end do
   end subroutine fit_build

   subroutine pack_doubled(n, npack, nd, x, xpk)
      !! The lower triangles of symmetric matrices, the off-diagonal elements doubled.
      integer, intent(in) :: n, npack, nd
      real(dp), intent(in) :: x(n, n, nd)
      real(dp), intent(inout) :: xpk(npack, nd)
      integer(int64) :: t, n2
      integer :: mu, nu, k, r
      n2 = int(n, int64)**2
      do concurrent(t=0:n2*nd - 1) local(mu, nu, k, r)
         k = int(t/n2) + 1
         r = int(t - (k - 1)*n2)
         nu = r/n + 1
         mu = r - (nu - 1)*n + 1
         if (mu >= nu) xpk(mu*(mu - 1)/2 + nu, k) = merge(1.0_dp, 2.0_dp, mu == nu)*x(mu, nu, k)
      end do
   end subroutine pack_doubled

   subroutine unpack_symmetric(n, npack, nd, xpk, x)
      integer, intent(in) :: n, npack, nd
      real(dp), intent(in) :: xpk(npack, nd)
      real(dp), intent(inout) :: x(n, n, nd)
      integer(int64) :: t, n2
      integer :: mu, nu, k, r, hi, lo
      n2 = int(n, int64)**2
      do concurrent(t=0:n2*nd - 1) local(mu, nu, k, r, hi, lo)
         k = int(t/n2) + 1
         r = int(t - (k - 1)*n2)
         nu = r/n + 1
         mu = r - (nu - 1)*n + 1
         hi = max(mu, nu)
         lo = min(mu, nu)
         x(mu, nu, k) = xpk(hi*(hi - 1)/2 + lo, k)
      end do
   end subroutine unpack_symmetric

   subroutine clear(n, a)
      integer(int64), intent(in) :: n
      real(dp), intent(inout) :: a(n)
      integer(int64) :: i
      do concurrent(i=1:n)
         a(i) = 0.0_dp
      end do
   end subroutine clear

end module trc_cphf_fit
