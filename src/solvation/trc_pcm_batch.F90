!
! The continuum's operator and response for many charges and densities at once.
!
#include "inc/trc_dc_index.inc"

module trc_pcm_batch
   !!
   !! The coupled-perturbed equations and the analytic Hessian want the reaction field of hundreds of densities, and
   !! the operator of 3 natm sets of charges. With X(f, k) = <mu| erf(zeta_k r_k)/r_k |nu>, f running over the function
   !! pairs of the pair list and k over the surface,
   !!
   !!   the potential of D      v = X^T d,  d_f = D_mu,nu + D_nu,mu (once on a diagonal shell pair)
   !!   its charges             q = A v,    A = (K^-1 R + (K^-1 R)^T)/2, formed once
   !!   their operator          g = X q
   !!
   !! are three GEMMs. X stays on the device if a share of its free memory holds it; otherwise it is made again, a block
   !! of points at a time, for every `columns` densities.
   !!
   !! Why: a pass over the integrals for every density, as trc_pcm's operator makes, took two thirds of an RHF
   !! Hessian's coupled-perturbed solve (gly3/def2-SVP, V100).
   !!
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cart, only: ncart => cart_ncart_of
   use trc_device_memory, only: device_memory_free_bytes
   use trc_integrals, only: trc_pcm_matrix
   use trc_linalg, only: trc_linalg_t
   use trc_pcm, only: trc_pcm_t, PCM_MODEL_IEFPCM
   implicit none
   private
   public :: trc_pcm_batch_t

   real(dp), parameter :: MATRIX_SHARE = 0.3_dp, COLUMN_SHARE = 0.05_dp
   !! Of the free device memory: X, and the packed densities.
   real(dp), parameter :: HOST_BYTES = 4.0e9_dp
   !! The host build's stand-in for the free memory.
   real(dp), parameter :: MATRIX_BYTES_MAX = 1.6e10_dp
   !! 2^31 elements: X is indexed with default integers.
   integer, parameter :: COLUMN_MAX = 48

   type :: trc_pcm_batch_t
      integer :: n = 0
      !! Surface points.
      integer :: nf = 0
      !! Function pairs of the pair list.
      integer :: block = 0
      !! Points of X held at once.
      integer :: columns = 0
      !! Densities or sets of charges a pass takes.
      integer :: first = -1
      !! The points before those X holds, -1: none yet.
      integer, allocatable :: off(:), mu(:), nu(:), twice(:)
      !! Function pairs before each shell pair; and of each one its functions, and 1 off the diagonal shell pairs.
      real(dp), allocatable :: x(:, :), a(:, :), packed(:, :), v(:, :), q(:, :)
      !! X, A, and `columns` of packed matrices, potentials and charges.
   contains
      procedure :: build => batch_build
      procedure :: response => batch_response
      procedure :: half_operators => batch_half_operators
      procedure :: release => batch_release
   end type trc_pcm_batch_t

contains

   subroutine batch_build(this, lp, b, pl, pcm)
      !! For a built `pcm`, and `pl` of `b`, both on the device.
      class(trc_pcm_batch_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_pcm_t), intent(in) :: pcm
      real(dp) :: free
      this%n = pcm%surface%n_points
      call function_pairs(this, b, pl)
      free = real(device_memory_free_bytes(), dp)
      if (free < 0.0_dp) free = HOST_BYTES
      free = max(0.0_dp, free - 16.0_dp*real(this%n, dp)**2)
      this%columns = max(1, int(min(real(COLUMN_MAX, dp), COLUMN_SHARE*free/(8.0_dp*this%nf))))
      this%block = max(1, int(min(real(this%n, dp), min(MATRIX_SHARE*free, MATRIX_BYTES_MAX)/(8.0_dp*this%nf))))
      call forced_block(this%block)
      this%first = -1
      allocate (this%x(this%nf, this%block), this%a(this%n, this%n))
      allocate (this%packed(this%nf, this%columns), this%v(this%n, this%columns), this%q(this%n, this%columns))
      !$acc enter data copyin(this%off, this%mu, this%nu, this%twice)
      !$acc enter data create(this%x, this%a, this%packed, this%v, this%q)
      call response_matrix(lp, this%n, pcm, this%a)
   end subroutine batch_build

   subroutine forced_block(block)
      !! TRC_PCM_POINT_BLOCK caps the points held at once, for the tests: a small surface always fits.
      integer, intent(inout) :: block
      character(len=16) :: value
      integer :: asked, length, stat
      call get_environment_variable("TRC_PCM_POINT_BLOCK", value, length, stat)
      if (stat /= 0 .or. length == 0) return
      read (value, *, iostat=stat) asked
      if (stat == 0 .and. asked > 0) block = min(block, asked)
   end subroutine forced_block

   subroutine function_pairs(this, b, pl)
      type(trc_pcm_batch_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      integer :: ij, i, j, x, y, f
      allocate (this%off(pl%npair))
      this%nf = 0
      do ij = 1, pl%npair
         this%off(ij) = this%nf
         this%nf = this%nf + ncart(b%sh_l(pl%p_i(ij)))*ncart(b%sh_l(pl%p_j(ij)))
      end do
      allocate (this%mu(this%nf), this%nu(this%nf), this%twice(this%nf))
      f = 0
      do ij = 1, pl%npair
         i = pl%p_i(ij)
         j = pl%p_j(ij)
         do y = 0, ncart(b%sh_l(j)) - 1
            do x = 0, ncart(b%sh_l(i)) - 1
               f = f + 1
               this%mu(f) = b%sh_ao(i) + x
               this%nu(f) = b%sh_ao(j) + y
               this%twice(f) = merge(0, 1, i == j)
            end do
         end do
      end do
   end subroutine function_pairs

   subroutine response_matrix(lp, n, pcm, a)
      !! A, the symmetrised K^-1 R: `pcm`'s solve as a matrix.
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n
      type(trc_pcm_t), intent(in) :: pcm
      real(dp), intent(inout) :: a(n, n)
      real(dp), allocatable :: solved(:, :)
      real(dp) :: f
      integer :: i, k
      allocate (solved(n, n))
      !$acc enter data create(solved)
      if (pcm%model == PCM_MODEL_IEFPCM) then
         call copy(n, pcm%rmat, solved)
      else
         f = pcm%f_eps
         do concurrent(k=1:n, i=1:n)
            solved(i, k) = merge(-f, 0.0_dp, i == k)
         end do
      end if
      call lp%getrs("N", n, n, pcm%kmat, n, pcm%ipiv, solved, n)
      do concurrent(k=1:n, i=1:n)
         a(i, k) = 0.5_dp*(solved(i, k) + solved(k, i))
      end do
      !$acc exit data delete(solved)
   end subroutine response_matrix

   subroutine batch_response(this, lp, b, pl, pcm, nd, d, g)
      !! g(:, :, k, s) += the reaction field of sum_s d(:, :, k, s), k = 1..nd: trc_pcm's add_response for each. The
      !! electrons' potential is -v and the Fock matrix takes -q: the two signs cancel.
      class(trc_pcm_batch_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_pcm_t), intent(in) :: pcm
      integer, intent(in) :: nd
      real(dp), intent(in), contiguous :: d(:, :, :, :)
      real(dp), intent(inout), contiguous :: g(:, :, :, :)
      integer :: c0, k0, nc, nk, ns, s
      ns = size(d, 4)
      do c0 = 0, nd - 1, this%columns
         nc = min(this%columns, nd - c0)
         call clear(this%nf, nc, this%packed)
         do s = 1, ns
            call pack_add(b%nao, this%nf, nc, this%mu, this%nu, this%twice, d(:, :, c0 + 1:c0 + nc, s), this%packed)
         end do
         do k0 = 0, this%n - 1, this%block
            nk = min(this%block, this%n - k0)
            call hold(this, b, pl, pcm, k0, nk)
            call lp%gemm("T", "N", nk, nc, this%nf, 1.0_dp, this%x, this%nf, this%packed, this%nf, 0.0_dp, &
                         this%v(k0 + 1, 1), this%n)
         end do
         call lp%gemm("N", "N", this%n, nc, this%n, 1.0_dp, this%a, this%n, this%v, this%n, 0.0_dp, this%q, this%n)
         call charges_to_packed(this, lp, b, pl, pcm, nc)
         do s = 1, ns
            call unpack_add(b%nao, this%nf, nc, this%mu, this%nu, this%twice, this%packed, g(:, :, c0 + 1:c0 + nc, s))
         end do
      end do
   end subroutine batch_response

   subroutine batch_half_operators(this, lp, b, pl, pcm, nq, charges, g)
      !! g(:, :, k) -= sum_i charges(i, k) <erf(zeta_i r_i)/r_i>/2, k = 1..nq: half of the Fock matrix's term, as the
      !! Hessian holds its derivative matrices, V = g + g^T.
      class(trc_pcm_batch_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_pcm_t), intent(in) :: pcm
      integer, intent(in) :: nq
      real(dp), intent(in) :: charges(this%n, nq)
      real(dp), intent(inout) :: g(b%nao, b%nao, nq)
      integer :: c0, nc
      do c0 = 0, nq - 1, this%columns
         nc = min(this%columns, nq - c0)
         call scaled(this%n, nc, -0.5_dp, charges(1, c0 + 1), this%q)
         call charges_to_packed(this, lp, b, pl, pcm, nc)
         call unpack_add(b%nao, this%nf, nc, this%mu, this%nu, this%twice, this%packed, g(1, 1, c0 + 1))
      end do
   end subroutine batch_half_operators

   subroutine charges_to_packed(this, lp, b, pl, pcm, nc)
      !! packed = X q for the first `nc` columns, the last block of points first: it is the one X holds.
      type(trc_pcm_batch_t), intent(inout) :: this
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_pcm_t), intent(in) :: pcm
      integer, intent(in) :: nc
      integer :: k0, nk
      call clear(this%nf, nc, this%packed)
      do k0 = ((this%n - 1)/this%block)*this%block, 0, -this%block
         nk = min(this%block, this%n - k0)
         call hold(this, b, pl, pcm, k0, nk)
         call lp%gemm("N", "N", this%nf, nc, nk, 1.0_dp, this%x, this%nf, this%q(k0 + 1, 1), this%n, 1.0_dp, &
                      this%packed, this%nf)
      end do
   end subroutine charges_to_packed

   subroutine hold(this, b, pl, pcm, k0, nk)
      !! X of the points k0 + 1 .. k0 + nk, made unless it is there.
      type(trc_pcm_batch_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_pcm_t), intent(in) :: pcm
      integer, intent(in) :: k0, nk
      integer :: done, step
      if (this%first == k0) return
      ! (pair, point) items are counted with default integers.
      step = max(1, int(min(real(nk, dp), 1.0e9_dp/real(max(1, pl%npair), dp))))
      do done = 0, nk - 1, step
         call trc_pcm_matrix(b, pl, pcm%surface%coords, pcm%surface%zeta, this%off, k0 + done, &
                             this%x(:, done + 1:min(nk, done + step)))
      end do
      this%first = k0
   end subroutine hold

   subroutine batch_release(this)
      class(trc_pcm_batch_t), intent(inout) :: this
      if (.not. allocated(this%x)) return
      !$acc exit data delete(this%off, this%mu, this%nu, this%twice, this%x, this%a, this%packed, this%v, this%q)
      deallocate (this%off, this%mu, this%nu, this%twice, this%x, this%a, this%packed, this%v, this%q)
      this%first = -1
   end subroutine batch_release

   ! The device loops, over explicit-shape dummies: a loop that names a derived type's component makes nvfortran
   ! map the whole object.
   ! One flat index: with two and a small outer extent nvfortran 26.9 loses columns on the GPU, and the coupled-perturbed
   ! solve broke down (gpu-pitfalls.md).

   subroutine copy(n, x, y)
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n, n)
      real(dp), intent(inout) :: y(n, n)
      integer :: i, k
      do concurrent(k=1:n, i=1:n)
         y(i, k) = x(i, k)
      end do
   end subroutine copy

   subroutine scaled(n, m, alpha, x, y)
      !! y = alpha x
      integer, intent(in) :: n, m
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: x(n, m)
      real(dp), intent(inout) :: y(n, m)
      integer :: ik, i, k
      do concurrent(ik=1:n*m) local(i, k)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         y(i, k) = alpha*x(i, k)
      end do
   end subroutine scaled

   subroutine clear(n, m, x)
      integer, intent(in) :: n, m
      real(dp), intent(inout) :: x(n, m)
      integer :: ik, i, k
      do concurrent(ik=1:n*m) local(i, k)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         x(i, k) = 0.0_dp
      end do
   end subroutine clear

   subroutine pack_add(nao, nf, m, mu, nu, twice, d, packed)
      integer, intent(in) :: nao, nf, m
      integer, intent(in) :: mu(nf), nu(nf), twice(nf)
      real(dp), intent(in) :: d(nao, nao, m)
      real(dp), intent(inout) :: packed(nf, m)
      integer :: ik, f, k
      do concurrent(ik=1:nf*m) local(f, k)
         k = (ik - 1)/nf + 1
         f = ik - (k - 1)*nf
         packed(f, k) = packed(f, k) + d(mu(f), nu(f), k) + real(twice(f), dp)*d(nu(f), mu(f), k)
      end do
   end subroutine pack_add

   subroutine unpack_add(nao, nf, m, mu, nu, twice, packed, g)
      !! Every function pair is in the list once, so no two items share an element.
      integer, intent(in) :: nao, nf, m
      integer, intent(in) :: mu(nf), nu(nf), twice(nf)
      real(dp), intent(in) :: packed(nf, m)
      real(dp), intent(inout) :: g(nao, nao, m)
      integer :: ik, f, k
      do concurrent(ik=1:nf*m) local(f, k)
         k = (ik - 1)/nf + 1
         f = ik - (k - 1)*nf
         g(mu(f), nu(f), k) = g(mu(f), nu(f), k) + packed(f, k)
         if (twice(f) == 1) g(nu(f), mu(f), k) = g(nu(f), mu(f), k) + packed(f, k)
      end do
   end subroutine unpack_add

end module trc_pcm_batch
