module trc_scf_hess_pcm
   !!
   !! The polarisable continuum in the analytic Hessian: E_pcm[D] = v^T K^-1 R v/2 adds to
   !!
   !!   the skeleton, its second derivatives at a fixed density;
   !!   F^x, the derivatives of its operator V = -sum_k s_k <erf(z_k r_k)/r_k> at a fixed density, those of the
   !!     integrals with the charges s and those of the charges s^x with the integrals; and
   !!   the response potential G[D], the reaction field of D.
   !!
   !! The cavity and the charges are trc_pcm_hess's, the integrals the generated kernels' (trc_hess_integrals).
   !! s^x is held for every coordinate, 24 natm bytes a point.
   !!
   !! For a correlated Hessian, `along_*` are the derivatives of the first two along a second density P, the relaxed
   !! one: P.V^xy and V^x[P], the latter the reaction field of P alone. E_pcm is quadratic in the density, so half the
   !! difference of the passes at D + P and D - P is exact, and half their sum gives back the charges of D.
   !!
   !!
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cphf, only: trc_cphf_kernel_t
   use trc_error, only: error_t
   use trc_hess_integrals, only: hess_integrals_point_second, hess_integrals_point_matrices, hess_integrals_point_potential
   use trc_linalg, only: trc_linalg_t
   use trc_pcm, only: trc_pcm_t, pcm_model_from_name
   use trc_pcm_batch, only: trc_pcm_batch_t
   use trc_pcm_hess, only: pcm_hess_nuclear_potential, pcm_hess_charges
   implicit none
   private
   public :: trc_hess_continuum_t, trc_hess_pcm_t

   type :: trc_hess_continuum_t
      !! The SCF's continuum (trc_scf_options_t's pcm_*). A blank model: none.
      character(len=16) :: model = ""
      !! Fixed length: nvfortran 26.9 crashes on a constructor of the options that hold a deferred one.
      real(dp) :: eps = 0.0_dp
      integer :: lebedev = 0
      real(dp) :: radii_scale = 0.0_dp
      real(dp), allocatable :: radii_override(:)
   end type trc_hess_continuum_t

   type, extends(trc_cphf_kernel_t) :: trc_hess_pcm_t
      type(trc_pcm_t) :: pcm
      type(trc_pairlist_t) :: pl
      type(trc_pcm_batch_t) :: batch
      real(dp), allocatable :: dq(:, :)
      !! (points, 3 natm) the charges' derivatives, device-resident. After `skeleton`.
      real(dp), allocatable :: q_along(:), dq_along(:, :)
      !! The same of P, without the nuclei: the charges and their derivatives. After `along_skeleton`.
   contains
      procedure :: setup => hess_pcm_setup
      procedure :: skeleton => hess_pcm_skeleton
      procedure :: matrices => hess_pcm_matrices
      procedure :: along_bytes => hess_pcm_along_bytes
      procedure :: along_skeleton => hess_pcm_along_skeleton
      procedure :: along_matrices => hess_pcm_along_matrices
      procedure :: add => hess_pcm_add
      procedure :: release => hess_pcm_release
   end type trc_hess_pcm_t

contains

   subroutine hess_pcm_setup(this, b, lp, continuum, thresh, error)
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_hess_continuum_t), intent(in) :: continuum
      real(dp), intent(in) :: thresh
      !! The SCF's integral threshold, for the pair list.
      type(error_t), intent(inout) :: error
      call this%pcm%init(pcm_model_from_name(trim(continuum%model)), continuum%eps, error)
      if (error%has_error()) return
      if (allocated(continuum%radii_override)) then
         call this%pcm%build(lp, b, continuum%lebedev, continuum%radii_scale, error, &
                             radii_override=continuum%radii_override)
      else
         call this%pcm%build(lp, b, continuum%lebedev, continuum%radii_scale, error)
      end if
      if (error%has_error()) return
      call this%pl%build(b, thresh)
      call this%pl%to_device()
      call this%batch%build(lp, b, this%pl, this%pcm)
   end subroutine hess_pcm_setup

   subroutine hess_pcm_skeleton(this, b, lp, d, half)
      !! The second derivatives at the total density `d`, half of them, and the charges' derivatives.
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: d(b%nao, b%nao)
      real(dp), intent(inout) :: half(3*b%natm, 3*b%natm)
      real(dp), allocatable :: dv(:, :)
      integer :: ik, i, k, n, ndof
      n = this%pcm%surface%n_points
      ndof = 3*b%natm
      call this%pcm%charges(lp, b, this%pl, d)
      allocate (dv(n, ndof))
      !$acc enter data create(dv)
      if (.not. allocated(this%dq)) then
         allocate (this%dq(n, ndof))
         !$acc enter data create(this%dq)
      end if
      do concurrent(ik=1:n*ndof) local(i, k)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         dv(i, k) = 0.0_dp
      end do
      call hess_integrals_point_potential(b, this%pl, this%pcm%surface, d, dv)
      call pcm_hess_nuclear_potential(this%pcm, b%natm, b%at_z, b%at_r, dv, half)
      call pcm_hess_charges(this%pcm, lp, b%natm, b%at_r, dv, this%dq, half)
      call hess_integrals_point_second(b, this%pl, this%pcm%surface, this%pcm%q, d, half)
      !$acc exit data delete(dv)
   end subroutine hess_pcm_skeleton

   subroutine hess_pcm_matrices(this, b, lp, slot, ns, fx)
      !! The derivative operators of the atoms with slot(atom) > 0, half of each (V^x = fx + fx^T), added.
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: ns
      integer, intent(in) :: slot(b%natm)
      real(dp), intent(inout) :: fx(b%nao, b%nao, 3, ns)
      call operator_derivatives(this, b, lp, slot, ns, this%pcm%q, this%dq, fx)
   end subroutine hess_pcm_matrices

   pure real(dp) function hess_pcm_along_bytes(this, natm) result(bytes)
      !! What `along_skeleton` takes of the device: its two arrays, kept, and pcm_hess_charges' scratch.
      class(trc_hess_pcm_t), intent(in) :: this
      integer, intent(in) :: natm
      real(dp) :: n
      n = real(this%pcm%surface%n_points, dp)
      bytes = 8.0_dp*n*(2.0_dp*n + 15.0_dp*3.0_dp*real(natm, dp))
   end function hess_pcm_along_bytes

   subroutine hess_pcm_along_skeleton(this, b, lp, d, p, half)
      !! P.V^xy, half of it, into `half`, the charges of P with their derivatives, and those of `d` as
      !! `skeleton` leaves them.
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: d(b%nao, b%nao), p(b%nao, b%nao)
      real(dp), intent(inout) :: half(3*b%natm, 3*b%natm)
      real(dp), allocatable :: at(:, :), part(:, :)
      integer :: n, nao, ndof
      n = this%pcm%surface%n_points
      nao = b%nao
      ndof = 3*b%natm
      allocate (at(nao, nao), part(ndof, ndof))
      allocate (this%q_along(n), this%dq_along(n, ndof))
      !$acc enter data create(at, part, this%q_along, this%dq_along)
      call combine(nao, nao, 1.0_dp, d, 1.0_dp, p, at)
      call combine(ndof, ndof, 0.0_dp, half, 0.0_dp, half, part)
      call this%skeleton(b, lp, at, part)
      call accumulate(ndof, ndof, 0.5_dp, part, half)
      call combine(n, 1, 1.0_dp, this%pcm%q, 0.0_dp, this%pcm%q, this%q_along)
      call combine(n, ndof, 1.0_dp, this%dq, 0.0_dp, this%dq, this%dq_along)
      call combine(nao, nao, 1.0_dp, d, -1.0_dp, p, at)
      call combine(ndof, ndof, 0.0_dp, half, 0.0_dp, half, part)
      call this%skeleton(b, lp, at, part)
      call accumulate(ndof, ndof, -0.5_dp, part, half)
      call mean_and_half_difference(n, 1, this%q_along, this%pcm%q)
      call mean_and_half_difference(n, ndof, this%dq_along, this%dq)
      !$acc exit data delete(at, part)
   end subroutine hess_pcm_along_skeleton

   subroutine hess_pcm_along_matrices(this, b, lp, slot, ns, fx)
      !! `matrices` of the reaction field of P.
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: ns
      integer, intent(in) :: slot(b%natm)
      real(dp), intent(inout) :: fx(b%nao, b%nao, 3, ns)
      call operator_derivatives(this, b, lp, slot, ns, this%q_along, this%dq_along, fx)
   end subroutine hess_pcm_along_matrices

   subroutine operator_derivatives(this, b, lp, slot, ns, q, dq, fx)
      !! Half of the derivatives of -sum_k q_k <erf(z_k r_k)/r_k>, added.
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: ns
      integer, intent(in) :: slot(b%natm)
      real(dp), intent(in) :: q(this%pcm%surface%n_points), dq(this%pcm%surface%n_points, 3, b%natm)
      real(dp), intent(inout) :: fx(b%nao, b%nao, 3, ns)
      integer :: a, first
      call hess_integrals_point_matrices(b, this%pl, this%pcm%surface, q, slot, ns, fx)
      first = findloc(slot, 1, dim=1)
      if (all([(slot(first + a - 1) == a, a=1, min(ns, b%natm - first + 1))])) then
         ! Consecutive atoms, what the Hessians' batches are: one pass.
         call this%batch%half_operators(lp, b, this%pl, this%pcm, 3*ns, dq(1, 1, first), fx)
         return
      end if
      do a = 1, b%natm
         if (slot(a) > 0) call this%batch%half_operators(lp, b, this%pl, this%pcm, 3, dq(1, 1, a), fx(1, 1, 1, slot(a)))
      end do
   end subroutine operator_derivatives

   subroutine combine(n, m, alpha, x, beta, y, z)
      !! z = alpha x + beta y; zero for alpha = beta = 0, whatever x and y hold.
      integer, intent(in) :: n, m
      real(dp), intent(in) :: alpha, beta
      real(dp), intent(in) :: x(n, m), y(n, m)
      real(dp), intent(inout) :: z(n, m)
      logical :: clear
      integer :: ik, i, k
      clear = alpha == 0.0_dp .and. beta == 0.0_dp
      do concurrent(ik=1:n*m) local(i, k)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         if (clear) then
            z(i, k) = 0.0_dp
         else
            z(i, k) = alpha*x(i, k) + beta*y(i, k)
         end if
      end do
   end subroutine combine

   subroutine accumulate(n, m, alpha, x, y)
      !! y = y + alpha x
      integer, intent(in) :: n, m
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: x(n, m)
      real(dp), intent(inout) :: y(n, m)
      integer :: ik, i, k
      do concurrent(ik=1:n*m) local(i, k)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         y(i, k) = y(i, k) + alpha*x(i, k)
      end do
   end subroutine accumulate

   subroutine mean_and_half_difference(n, m, plus, minus)
      !! plus, minus = (plus - minus)/2, (plus + minus)/2
      integer, intent(in) :: n, m
      real(dp), intent(inout) :: plus(n, m), minus(n, m)
      real(dp) :: t
      integer :: ik, i, k
      do concurrent(ik=1:n*m) local(i, k, t)
         k = (ik - 1)/n + 1
         i = ik - (k - 1)*n
         t = 0.5_dp*(plus(i, k) + minus(i, k))
         plus(i, k) = 0.5_dp*(plus(i, k) - minus(i, k))
         minus(i, k) = t
      end do
   end subroutine mean_and_half_difference

   subroutine hess_pcm_add(this, b, lp, n, d, g)
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n
      real(dp), intent(in), contiguous :: d(:, :, :, :)
      real(dp), intent(inout), contiguous :: g(:, :, :, :)
      ! The field is of the total density and acts on both spins.
      call this%batch%response(lp, b, this%pl, this%pcm, n, d, g)
   end subroutine hess_pcm_add

   subroutine hess_pcm_release(this)
      class(trc_hess_pcm_t), intent(inout) :: this
      if (allocated(this%dq)) then
         !$acc exit data delete(this%dq)
         deallocate (this%dq)
      end if
      if (allocated(this%dq_along)) then
         !$acc exit data delete(this%q_along, this%dq_along)
         deallocate (this%q_along, this%dq_along)
      end if
      call this%batch%release()
      call this%pl%release()
      call this%pcm%release()
   end subroutine hess_pcm_release

end module trc_scf_hess_pcm
