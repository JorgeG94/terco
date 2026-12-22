! The exchange matrix differentiated through the gauge factor
#include "inc/trc_dc_index.inc"
module trc_giao_k
   !!
   !! The exchange half of the two-electron matrix's magnetic-field derivative, over
   !! gauge-including orbitals. With G = (1/2)(R_i - R_j) x r on the bra pair (trc_giao's
   !! convention) and D symmetric,
   !!
   !!     K_il = sum_jk (G ij|kl) D_jk,      and the first-order Fock matrix takes K - K^T.
   !!
   !! G changes sign with the bra pair, so one quartet serves both bra orders, and both ket
   !! orders: four blocks of K. The bra and the ket are not interchangeable (the field acts on
   !! the bra), so the quartets are the product of two pair lists, not a triangle.
   !!
   !! SCREENING. Schwarz times density, the bra bound carrying the size of G over the pair:
   !! Q_ij (1/2)|R_ij| (max(|R_i|, |R_j|) + GAUGE_EXTENT/sqrt(p_min)). Pairs on one centre have
   !! no gauge factor and are not in the list. For each class the bras are sorted by their
   !! bound and the kets by Q, so the quartets above the threshold are, for each bra, a prefix
   !! of the kets: one flat launch per class covers them, and the kernel applies the bound
   !! with the density blocks the quartet really touches.
   !!
   !! The kernels are Rys quadratures, one module per class (scripts/gen_giao.py).
   !!
   use pic_types, only: dp, int64
   use pic_sorting, only: sort_index
   use trc_basis_types, only: trc_basis_t
   use trc_eri_data, only: trc_shell_pairs_t
   use trc_bins, only: pair_bins_t
   use trc_giao_k_kernels, only: giao_k_dispatch, giao_k_items
   implicit none
   private
   public :: giao_k_exchange

   integer, parameter :: KLMAX = 2
   !! Highest shell with a kernel.
   real(dp), parameter :: GAUGE_EXTENT = 4.0_dp

   integer, parameter :: NCLASS = (KLMAX + 1)*(KLMAX + 2)/2
   !! Shell-pair classes (la >= lb); class la (la+1)/2 + lb + 1.

contains

   subroutine giao_k_exchange(b, bins, pairs, thresh, d, dmat, w, hmat)
      !! hmat += w (K - K^T), K_il = sum_jk (G ij|kl) D_jk for a symmetric D.
      !! `b` is the basis `bins` and `pairs` were built over (without symmetry); `d` is the
      !! density on the host, `dmat` the same on the device, `hmat` (nao, nao, 3) on the device.
      type(trc_basis_t),       intent(in) :: b
      type(pair_bins_t),       intent(in) :: bins
      type(trc_shell_pairs_t), intent(in) :: pairs
      real(dp), intent(in) :: thresh, w
      real(dp), intent(in) :: d(b%nao, b%nao), dmat(b%nao, b%nao)
      real(dp), intent(inout) :: hmat(b%nao, b%nao, 3)

      integer,  allocatable :: bra_i(:), bra_j(:), ket_i(:), ket_j(:)
      real(dp), allocatable :: bra_w(:), ket_w(:), dsh(:, :), kmat(:, :, :)
      integer(int64), allocatable :: off(:)
      integer :: bra0(NCLASS + 1), ket0(NCLASS + 1)
      integer :: la, lb, lc, ld, cb, ck, nb, nk, b0, k0, key, n, lo, hi, mid
      real(dp) :: dmax

      if (maxval(b%sh_l) > KLMAX) error stop "terco: the field-derivative exchange stops at d functions"
      allocate (dsh(b%nshell, b%nshell), kmat(b%nao, b%nao, 3))
      call shell_density_bound(b, d, dsh)
      dmax = maxval(dsh)
      call pair_list(b, bins, .true., bra0, bra_i, bra_j, bra_w)
      call pair_list(b, bins, .false., ket0, ket_i, ket_j, ket_w)
      allocate (off(size(bra_i) + 1))
      !$acc enter data copyin(dsh, bra_i, bra_j, bra_w, ket_i, ket_j, ket_w) create(kmat, off)
      call zero_matrix(b%nao*b%nao*3, kmat)
      do la = 0, KLMAX
         do lb = 0, la
            cb = la*(la + 1)/2 + lb + 1
            b0 = bra0(cb)
            nb = bra0(cb + 1) - b0
            if (nb == 0) cycle
            do lc = 0, KLMAX
               do ld = 0, lc
                  ck = lc*(lc + 1)/2 + ld + 1
                  k0 = ket0(ck)
                  nk = ket0(ck + 1) - k0
                  if (nk == 0) cycle
                  key = 1000*la + 100*lb + 10*lc + ld
                  off(1) = 0_int64
                  hi = nk
                  do n = 1, nb
                     ! Kets with w q dmax >= thresh: the count falls with n.
                     lo = 0
                     do while (lo < hi)
                        mid = (lo + hi + 1)/2
                        if (bra_w(b0 + n)*ket_w(k0 + mid)*dmax >= thresh) then
                           lo = mid
                        else
                           hi = mid - 1
                        end if
                     end do
                     off(n + 1) = off(n) + int(hi, int64)*giao_k_items(key)
                  end do
                  if (off(nb + 1) == 0_int64) cycle
                  !$acc update device(off(1:nb + 1))
                  call giao_k_dispatch(key, off(nb + 1), nb, bra_i(b0 + 1), bra_j(b0 + 1), bra_w(b0 + 1), off, &
                                       nk, ket_i(k0 + 1), ket_j(k0 + 1), ket_w(k0 + 1), &
                                       b%nshell, b%sh_ao, b%sh_r, pairs%npp, pairs%off, pairs%n, &
                                       pairs%p, pairs%r, pairs%c, thresh, dsh, b%nao, dmat, kmat)
               end do
            end do
         end do
      end do
      call add_antisymmetrized(b%nao, w, kmat, hmat)
      !$acc exit data delete(dsh, bra_i, bra_j, bra_w, ket_i, ket_j, ket_w, kmat, off)
   end subroutine giao_k_exchange

   subroutine shell_density_bound(b, d, dsh)
      !! Largest |D| of every shell block.
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in)  :: d(b%nao, b%nao)
      real(dp), intent(out) :: dsh(b%nshell, b%nshell)
      integer :: i, j, ni, nj
      do j = 1, b%nshell
         nj = (b%sh_l(j) + 1)*(b%sh_l(j) + 2)/2
         do i = 1, b%nshell
            ni = (b%sh_l(i) + 1)*(b%sh_l(i) + 2)/2
            dsh(i, j) = maxval(abs(d(b%sh_ao(i):b%sh_ao(i) + ni - 1, b%sh_ao(j):b%sh_ao(j) + nj - 1)))
         end do
      end do
   end subroutine shell_density_bound

   subroutine pair_list(b, bins, gauge, first, si, sj, w)
      !! `bins`' pairs grouped by class (first(c) + 1 .. first(c + 1)), the first shell of the
      !! higher l, sorted in each class by descending bound: Schwarz, times the gauge factor's
      !! size for the bra (gauge = .true., pairs on one centre dropped). Host only.
      type(trc_basis_t), intent(in) :: b
      type(pair_bins_t), intent(in) :: bins
      logical, intent(in) :: gauge
      integer, intent(out) :: first(NCLASS + 1)
      integer, allocatable, intent(out) :: si(:), sj(:)
      real(dp), allocatable, intent(out) :: w(:)
      integer :: c, n, i, j, k, m, nc
      integer(int64), allocatable :: order(:)
      real(dp), allocatable :: bound(:), sorted(:)
      real(dp) :: r, pmin
      allocate (bound(max(bins%npair, 1)))
      n = 0
      do k = 1, bins%npair
         i = bins%sp_i(k)
         j = bins%sp_j(k)
         bound(k) = bins%sp_q(k)
         if (gauge) then
            r = norm2(b%sh_r(:, i) - b%sh_r(:, j))
            pmin = minval(b%sh_e(1:b%sh_np(i), i)) + minval(b%sh_e(1:b%sh_np(j), j))
            bound(k) = bound(k)*0.5_dp*r*(max(norm2(b%sh_r(:, i)), norm2(b%sh_r(:, j))) + GAUGE_EXTENT/sqrt(pmin))
         end if
         if (bound(k) > 0.0_dp) n = n + 1
      end do
      allocate (si(n), sj(n), w(n))
      n = 0
      do c = 1, NCLASS
         first(c) = n
         do k = 1, bins%npair
            i = max(b%sh_l(bins%sp_i(k)), b%sh_l(bins%sp_j(k)))
            j = min(b%sh_l(bins%sp_i(k)), b%sh_l(bins%sp_j(k)))
            if (i*(i + 1)/2 + j + 1 /= c .or. .not. bound(k) > 0.0_dp) cycle
            n = n + 1
            si(n) = k
         end do
         nc = n - first(c)
         if (nc == 0) cycle
         allocate (sorted(nc), order(nc))
         do m = 1, nc
            sorted(m) = -bound(si(first(c) + m))
            sj(first(c) + m) = si(first(c) + m)
         end do
         call sort_index(sorted, order)
         do m = 1, nc
            k = sj(first(c) + int(order(m)))
            w(first(c) + m) = bound(k)
            si(first(c) + m) = k
         end do
         deallocate (sorted, order)
      end do
      first(NCLASS + 1) = n
      ! From bins' pair to the two shells, the higher l first.
      do m = 1, n
         k = si(m)
         i = bins%sp_i(k)
         j = bins%sp_j(k)
         si(m) = i
         sj(m) = j
         if (b%sh_l(i) < b%sh_l(j)) then
            si(m) = j
            sj(m) = i
         end if
      end do
   end subroutine pair_list

   subroutine zero_matrix(n, a)
      integer,  intent(in)    :: n
      real(dp), intent(inout) :: a(n)
      integer :: i
      do concurrent(i = 1:n)
         a(i) = 0.0_dp
      end do
   end subroutine zero_matrix

   subroutine add_antisymmetrized(n, w, kmat, hmat)
      !! hmat += w (kmat - kmat^T), per field direction.
      integer,  intent(in) :: n
      real(dp), intent(in) :: w
      real(dp), intent(in) :: kmat(n, n, 3)
      real(dp), intent(inout) :: hmat(n, n, 3)
      integer :: i, j, x
      do concurrent(x = 1:3, j = 1:n, i = 1:n)
         hmat(i, j, x) = hmat(i, j, x) + w*(kmat(i, j, x) - kmat(j, i, x))
      end do
   end subroutine add_antisymmetrized

end module trc_giao_k
