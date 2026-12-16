!
! The grid, batched and screened for the XC integrator.
!
! A molecular grid is tens of thousands of points, and a basis function has
! support on a small fraction of them. Evaluating every function at every
! point is the arithmetic the device does faster without getting anywhere:
! it scales as n_points x n_ao when the useful work scales as n_points x
! (functions nearby). This container is the difference between the two.
!
! The design is GauXC's (BSD; Williams-Young et al.), taken as a design and
! not as code:
!
!   1. cut the points into compact spatial BATCHES, by splitting the
!      bounding box along its longest axis at its midpoint until a box holds
!      at most `max_pts` points;
!   2. give every shell a CUTOFF RADIUS beyond which all its primitives are
!      below `tol`;
!   3. for each batch keep only the shells whose radius reaches its box.
!
! Everything downstream then works on a batch's LOCAL basis: `b_sh` lists
! its shells, `b_ao` the global AO index of each local function, and the
! kernels never see the rest.
!
! The points are stored PERMUTED, batch after batch, so that a batch is a
! contiguous range and a thread's neighbours in the launch are its
! neighbours in space. `batch_of` maps a point back to its batch.
#include "inc/trc_dc_index.inc"

module trc_xc_batch
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t
   use trc_cart, only: ncart => cart_ncart_of
   use trc_collocation, only: collocation_shell, NCART_MAX
   use trc_dft_grid, only: dft_grid_t
   implicit none
   private

   public :: trc_xc_grid_t

   type :: trc_xc_grid_t
      integer :: npts = 0, nbatch = 0, max_nloc = 0
      real(dp), allocatable :: r(:, :)      !! (3, npts), permuted
      real(dp), allocatable :: w(:)         !! (npts), permuted
      real(dp), allocatable :: qw(:)        !! (npts), permuted; the quadrature weight
                                             !! alone, before the Becke partition --
                                             !! trc_dft_grid_t's own `quad_weights`,
                                             !! carried through the SAME permutation/
                                             !! screen as `r`/`w`. Only trc_xc_grad's
                                             !! grid-response term reads it (the energy
                                             !! path has no use for the two weights
                                             !! separately); HOST-only, never mapped to
                                             !! the device, because the grid-response
                                             !! term's own partition-derivative call
                                             !! (trc_dft_partition's own, OpenMP, not
                                             !! OpenACC) is host code too.
      integer, allocatable :: atom(:)       !! (npts), permuted; the atom that OWNS the
                                             !! point (trc_dft_grid_t's own `atom`).
                                             !! Unlike `qw`, this IS mapped to the
                                             !! device: trc_xc_grad's grid-point-motion
                                             !! scatter needs it there, the same way
                                             !! `b_ao`/`ao_atom` already are for the
                                             !! Pulay scatter.
      integer, allocatable :: batch_of(:)   !! (npts)
      integer, allocatable :: b_off(:)      !! (nbatch+1): batch b is points b_off(b) .. b_off(b+1)-1
      integer, allocatable :: b_shoff(:)    !! (nbatch+1): its shells are b_sh(b_shoff(b) .. b_shoff(b+1)-1)
      integer, allocatable :: b_sh(:)
      integer, allocatable :: b_shao(:)     !! parallel to b_sh: the shell's first function within the batch's local basis, 0-based
      integer, allocatable :: b_aooff(:)    !! (nbatch+1): its AOs are b_ao(b_aooff(b) .. b_aooff(b+1)-1)
      integer, allocatable :: src(:)        !! (npts): the input point each stored point came from;
                                             !! HOST-only and short-lived: `build` drops it before
                                             !! returning unless `keep_src` is set, so the type is
                                             !! never mapped whole with it allocated.
      logical :: keep_src = .false.          !! `build_from_grid` sets it to read `src` once, then
                                             !! drops `src` itself.
      integer, allocatable :: b_ao(:)
      integer :: n_dropped = 0               !! points below w_tol, left out of npts
      real(dp), allocatable :: b_amax(:)    !! parallel to b_ao: max |chi| of that function over the batch
      logical :: on_device = .false.
   contains
      procedure :: build => xcgrid_build
      procedure :: build_from_grid => xcgrid_build_from_grid
      procedure :: to_device => xcgrid_to_device
      procedure :: release => xcgrid_release
   end type trc_xc_grid_t

contains

   pure function shell_cutoff(l, np, e, c, tol) result(rcut)
      !!
      !! Radius beyond which |c| r^l exp(-a r^2) < tol, for the primitive that
      !! reaches furthest. Found by bisection outward from the maximum of
      !! r^l exp(-a r^2), which sits at r^2 = l/(2a); a Gaussian is monotone
      !! past it, so the bracket is sound.
      !!
      integer, intent(in) :: l, np
      real(dp), intent(in) :: tol
      real(dp), intent(in) :: e(np), c(np)
      real(dp) :: rcut
      integer, parameter :: MAX_BISECT = 60   !! bisection cap; the 1e-6 bracket usually exits first
      real(dp) :: lo, hi, mid, f, ac
      integer :: p, it

      rcut = 0.0_dp
      do p = 1, np
         ac = abs(c(p))
         if (ac <= 0.0_dp) cycle
         lo = sqrt(real(l, dp)/(2.0_dp*e(p)))
         if (envelope(lo) < tol) cycle
         hi = lo + 1.0_dp
         do while (envelope(hi) >= tol)
            hi = 2.0_dp*hi + 1.0_dp
         end do
         do it = 1, MAX_BISECT
            mid = 0.5_dp*(lo + hi)
            f = envelope(mid)
            if (f >= tol) then
               lo = mid
            else
               hi = mid
            end if
            if (hi - lo < 1.0e-6_dp) exit
         end do
         rcut = max(rcut, hi)
      end do
   contains
      pure real(dp) function envelope(r) result(res)
         real(dp), intent(in) :: r
         res = ac*r**l*exp(-e(p)*r*r)
      end function envelope
   end function shell_cutoff

   subroutine xcgrid_build(this, npts, coords, weights, b, max_pts, tol, w_tol)
      !!
      !! Build from a grid and a basis.
      !!
      !! `tol` is the value below which a basis function is treated as zero on a
      !! batch. 1e-10 is what GauXC ships; the error it introduces in an energy
      !! is far below the grid's own, and check_xc_energy measures it against
      !! the unscreened evaluation rather than assuming.
      !!
      class(trc_xc_grid_t), intent(inout) :: this
      integer, intent(in) :: npts
      real(dp), intent(in) :: coords(3, npts), weights(npts)
      type(trc_basis_t), intent(in) :: b
      integer, intent(in), optional :: max_pts
      real(dp), intent(in), optional :: tol
      real(dp), intent(in), optional :: w_tol
      !! A point whose |weight| is below this is dropped before batching:
      !! after the partition a sizeable fraction of the grid carries
      !! nothing (Stocks and Barca drop 15-20% at 2e-15). Default 2e-15;
      !! pass 0 to keep every point.

      integer :: maxp, i, j, k, lo, hi, axis, top, nb, ib, ish, nsh_b, nao_b
      integer :: sh_in_batch
      integer, allocatable :: index(:), st_lo(:), st_hi(:), b_lo(:), b_hi(:)
      real(dp), allocatable :: rcut(:), bmin(:, :), bmax(:, :)
      real(dp) :: mid, d2, dd
      real(dp) :: lo3(3), hi3(3)
      real(dp) :: eps_tol, wtol
      integer :: n

      call this%release()
      maxp = 512
      if (present(max_pts)) maxp = max(1, max_pts)
      eps_tol = 1.0e-10_dp
      if (present(tol)) eps_tol = tol
      wtol = 2.0e-15_dp
      if (present(w_tol)) wtol = w_tol

      ! --- 0. the points that carry anything --------------------------------
      allocate (index(npts))
      n = 0
      do i = 1, npts
         if (abs(weights(i)) < wtol) cycle
         n = n + 1
         index(n) = i
      end do
      this%npts = n
      this%n_dropped = npts - n
      if (n == 0) return

      ! --- 1. spatial batches, by recursive midpoint bisection ---------------
      allocate (st_lo(64), st_hi(64))
      allocate (b_lo(n), b_hi(n))   ! at most n batches
      nb = 0
      top = 1
      st_lo(1) = 1
      st_hi(1) = n
      do while (top > 0)
         lo = st_lo(top)
         hi = st_hi(top)
         top = top - 1
         if (hi - lo + 1 <= maxp) then
            nb = nb + 1
            b_lo(nb) = lo
            b_hi(nb) = hi
            cycle
         end if
         lo3 = huge(1.0_dp)
         hi3 = -huge(1.0_dp)
         do k = lo, hi
            lo3 = min(lo3, coords(:, index(k)))
            hi3 = max(hi3, coords(:, index(k)))
         end do
         axis = maxloc(hi3 - lo3, dim=1)
         mid = 0.5_dp*(lo3(axis) + hi3(axis))
         ! Partition index(lo:hi): below the midpoint first.
         i = lo
         j = hi
         do while (i <= j)
            if (coords(axis, index(i)) < mid) then
               i = i + 1
            else
               k = index(i)
               index(i) = index(j)
               index(j) = k
               j = j - 1
            end if
         end do
         ! i is the first index at or above the midpoint. A box of coincident
         ! points cannot be split by value; split it by count instead.
         if (i <= lo .or. i > hi) i = (lo + hi)/2 + 1
         if (top + 2 > size(st_lo)) call grow_stack()
         top = top + 1
         st_lo(top) = lo
         st_hi(top) = i - 1
         top = top + 1
         st_lo(top) = i
         st_hi(top) = hi
      end do
      this%nbatch = nb

      allocate (this%r(3, n), this%w(n), this%batch_of(n), this%b_off(nb + 1), this%src(n))
      k = 0
      do ib = 1, nb
         this%b_off(ib) = k + 1
         do i = b_lo(ib), b_hi(ib)
            k = k + 1
            this%r(:, k) = coords(:, index(i))
            this%w(k) = weights(index(i))
            this%batch_of(k) = ib
            this%src(k) = index(i)
         end do
      end do
      this%b_off(nb + 1) = n + 1

      ! --- 2. shell cutoff radii --------------------------------------------
      allocate (rcut(b%nshell))
      do ish = 1, b%nshell
         rcut(ish) = shell_cutoff(b%sh_l(ish), b%sh_np(ish), b%sh_e(1:b%sh_np(ish), ish), &
                                  b%sh_c(1:b%sh_np(ish), ish), eps_tol)
      end do

      ! --- 3. the local basis of every batch ---------------------------------
      allocate (bmin(3, nb), bmax(3, nb))
      do ib = 1, nb
         bmin(:, ib) = huge(1.0_dp)
         bmax(:, ib) = -huge(1.0_dp)
         do k = this%b_off(ib), this%b_off(ib + 1) - 1
            bmin(:, ib) = min(bmin(:, ib), this%r(:, k))
            bmax(:, ib) = max(bmax(:, ib), this%r(:, k))
         end do
      end do
      allocate (this%b_shoff(nb + 1), this%b_aooff(nb + 1))
      ! Count, then fill.
      this%b_shoff(1) = 1
      this%b_aooff(1) = 1
      this%max_nloc = 0
      do ib = 1, nb
         nsh_b = 0
         nao_b = 0
         do ish = 1, b%nshell
            if (reaches(ish, ib)) then
               nsh_b = nsh_b + 1
               nao_b = nao_b + ncart(b%sh_l(ish))
            end if
         end do
         this%b_shoff(ib + 1) = this%b_shoff(ib) + nsh_b
         this%b_aooff(ib + 1) = this%b_aooff(ib) + nao_b
         this%max_nloc = max(this%max_nloc, nao_b)
      end do
      allocate (this%b_sh(this%b_shoff(nb + 1) - 1), this%b_shao(this%b_shoff(nb + 1) - 1))
      allocate (this%b_ao(this%b_aooff(nb + 1) - 1))
      allocate (this%b_amax(this%b_aooff(nb + 1) - 1))
      do ib = 1, nb
         sh_in_batch = this%b_shoff(ib)
         k = this%b_aooff(ib)
         do ish = 1, b%nshell
            if (reaches(ish, ib)) then
               this%b_sh(sh_in_batch) = ish
               this%b_shao(sh_in_batch) = k - this%b_aooff(ib)
               sh_in_batch = sh_in_batch + 1
               do i = 0, ncart(b%sh_l(ish)) - 1
                  this%b_ao(k) = b%sh_ao(ish) + i
                  k = k + 1
               end do
            end if
         end do
      end do


      ! --- 4. the largest value of every local function on its batch --------
      !
      ! What the integrator's density screening is built on: with these,
      ! max |D_uv| chi_u chi_v over a batch is bounded without evaluating a
      ! single point, and a batch the density cannot reach is skipped by
      ! both kernels. Computed once per grid, on the device, one thread per
      ! (batch, shell) walking the batch's points -- so the maximum is a plain
      ! running max with no atomics -- with the basis handed over as flat arrays
      ! the way the integrator does it. Four seconds of host time on cholesterol
      ! before this ran anywhere else.
      !
      this%b_amax = 0.0_dp
      call batch_maxima(nb, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, n, this%r, &
                        this%b_off, this%b_shoff, size(this%b_sh), this%b_sh, this%b_shao, this%b_aooff, &
                        size(this%b_ao), this%b_amax)
      if (.not. this%keep_src) deallocate (this%src)

   contains

      logical function reaches(ish, ib) result(res)
         integer, intent(in) :: ish, ib
         integer :: dim
         d2 = 0.0_dp
         do dim = 1, 3
            dd = max(0.0_dp, bmin(dim, ib) - b%sh_r(dim, ish), b%sh_r(dim, ish) - bmax(dim, ib))
            d2 = d2 + dd*dd
         end do
         res = d2 < rcut(ish)*rcut(ish)
      end function reaches

      subroutine grow_stack()
         integer, allocatable :: t(:)
         allocate (t(2*size(st_lo)))
         t(1:size(st_lo)) = st_lo
         call move_alloc(t, st_lo)
         allocate (t(2*size(st_hi)))
         t(1:size(st_hi)) = st_hi
         call move_alloc(t, st_hi)
      end subroutine grow_stack

   end subroutine xcgrid_build

   subroutine batch_maxima(nb, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, &
                           b_off, b_shoff, nbsh, b_sh, b_shao, b_aooff, nbao, b_amax)
      !! One thread per (batch, shell) slot of `b_sh`: it owns that shell's functions in `b_amax` outright, so the
      !! running maximum over the batch's points needs no atomics. Before, one thread per batch walked every point
      !! and every shell serially: a single 326 ms launch, most of caffeine def2-TZVP's 0.43 s grid build (V100),
      !! now 0.133 s. A maximum is exact, so `b_amax` is bit for bit what the serial walk gave (0 of 272758 differ
      !! on the V100, caffeine; check_xc_chunks compares the water grid). The values still come from
      !! `collocation_shell`, gradient and all: a value-only copy let the compiler fuse the radial sum into FMAs and
      !! moved 469 of water's 6056 maxima by an ulp, and keeping the gradient costs 16 ms of the grid build.
      integer, intent(in) :: nb, maxnp, nshell, npts, nbsh, nbao
      integer, intent(in) :: sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      integer, intent(in) :: b_off(nb + 1), b_shoff(nb + 1), b_sh(nbsh), b_shao(nbsh), b_aooff(nb + 1)
      real(dp), intent(inout) :: b_amax(nbao)
      integer :: k

      !$acc data copyin(sh_l, sh_np, sh_e, sh_c, sh_r, r, b_off, b_shoff, b_sh, b_shao, b_aooff) copy(b_amax)
      do concurrent(k=1:nbsh)
         call batch_maxima_body(TRC_DC_INDEX(k), nb, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, &
                                b_off, b_shoff, nbsh, b_sh, b_shao, b_aooff, nbao, b_amax)
      end do
      !$acc end data
   end subroutine batch_maxima

   pure subroutine batch_maxima_body(k, nb, maxnp, nshell, sh_l, sh_np, sh_e, sh_c, sh_r, npts, r, &
                                     b_off, b_shoff, nbsh, b_sh, b_shao, b_aooff, nbao, b_amax)
      !$acc routine seq
      integer, intent(in) :: k, nb, maxnp, nshell, npts, nbsh, nbao
      integer, intent(in) :: sh_l(nshell), sh_np(nshell)
      real(dp), intent(in) :: sh_e(maxnp, nshell), sh_c(maxnp, nshell), sh_r(3, nshell), r(3, npts)
      integer, intent(in) :: b_off(nb + 1), b_shoff(nb + 1), b_sh(nbsh), b_shao(nbsh), b_aooff(nb + 1)
      real(dp), intent(inout) :: b_amax(nbao)
      real(dp) :: cs(NCART_MAX), gs(3, NCART_MAX), mx(NCART_MAX), d(3)
      integer :: g, ib, ish, kk, m, nc, lo, hi, mid

      ! The batch owning slot k: the last ib with b_shoff(ib) <= k.
      lo = 1
      hi = nb
      do while (lo < hi)
         mid = (lo + hi + 1)/2
         if (b_shoff(mid) <= k) then
            lo = mid
         else
            hi = mid - 1
         end if
      end do
      ib = lo
      ish = b_sh(k)
      kk = b_aooff(ib) + b_shao(k)
      nc = (sh_l(ish) + 1)*(sh_l(ish) + 2)/2
      mx(1:nc) = 0.0_dp
      do g = b_off(ib), b_off(ib + 1) - 1
         d(1) = r(1, g) - sh_r(1, ish)
         d(2) = r(2, g) - sh_r(2, ish)
         d(3) = r(3, g) - sh_r(3, ish)
         call collocation_shell(sh_l(ish), sh_np(ish), sh_e(1:sh_np(ish), ish), sh_c(1:sh_np(ish), ish), d, cs, gs)
         do m = 1, nc
            mx(m) = max(mx(m), abs(cs(m)))
         end do
      end do
      do m = 1, nc
         b_amax(kk + m - 1) = max(b_amax(kk + m - 1), mx(m))
      end do
   end subroutine batch_maxima_body

   subroutine xcgrid_build_from_grid(this, grid, b, max_pts)
      !!
      !! Build from a DFT grid, keeping what the gradient's grid-response term
      !! needs and the energy path does not: each point's owning atom and its
      !! quadrature weight before the partition, through the same permutation
      !! and screen as `r`/`w`. trc_xc_grad, trc_vv10_grad and the SCF's grid
      !! cache build this way.
      !!
      class(trc_xc_grid_t), intent(inout) :: this
      type(dft_grid_t), intent(in) :: grid
      type(trc_basis_t), intent(in) :: b
      integer, intent(in), optional :: max_pts   !! as `build`'s
      integer :: k

      this%keep_src = .true.
      call this%build(grid%n_points, grid%coords, grid%weights, b, max_pts=max_pts)
      this%keep_src = .false.
      allocate (this%atom(this%npts), this%qw(this%npts))
      do k = 1, this%npts
         this%atom(k) = grid%atom(this%src(k))
         this%qw(k) = grid%quad_weights(this%src(k))
      end do
      if (allocated(this%src)) deallocate (this%src)
   end subroutine xcgrid_build_from_grid

   subroutine xcgrid_to_device(this)
      class(trc_xc_grid_t), intent(inout) :: this
      if (this%on_device .or. this%npts == 0) return
      !$acc enter data copyin(this)
      !$acc enter data copyin(this%r, this%w, this%batch_of, this%b_off, &
      !$acc                   this%b_shoff, this%b_sh, this%b_shao, this%b_aooff, this%b_ao, this%b_amax)
      ! `atom` only: trc_xc_grad's grid-point scatter reads it on the
      ! device. `qw` stays host-only -- see its own declaration comment.
      if (allocated(this%atom)) then
         !$acc enter data copyin(this%atom)
      end if
      this%on_device = .true.
   end subroutine xcgrid_to_device

   subroutine xcgrid_release(this)
      class(trc_xc_grid_t), intent(inout) :: this
      if (this%on_device) then
         !$acc exit data delete(this%r, this%w, this%batch_of, this%b_off, &
         !$acc                  this%b_shoff, this%b_sh, this%b_shao, this%b_aooff, this%b_ao, this%b_amax)
         if (allocated(this%atom)) then
            !$acc exit data delete(this%atom)
         end if
         !$acc exit data delete(this)
         this%on_device = .false.
      end if
      if (allocated(this%r)) deallocate (this%r)
      if (allocated(this%w)) deallocate (this%w)
      if (allocated(this%qw)) deallocate (this%qw)
      if (allocated(this%atom)) deallocate (this%atom)
      if (allocated(this%src)) deallocate (this%src)
      if (allocated(this%batch_of)) deallocate (this%batch_of)
      if (allocated(this%b_off)) deallocate (this%b_off)
      if (allocated(this%b_shoff)) deallocate (this%b_shoff)
      if (allocated(this%b_sh)) deallocate (this%b_sh)
      if (allocated(this%b_shao)) deallocate (this%b_shao)
      if (allocated(this%b_aooff)) deallocate (this%b_aooff)
      if (allocated(this%b_ao)) deallocate (this%b_ao)
      if (allocated(this%b_amax)) deallocate (this%b_amax)
      this%npts = 0
      this%nbatch = 0
      this%max_nloc = 0
   end subroutine xcgrid_release

end module trc_xc_batch
