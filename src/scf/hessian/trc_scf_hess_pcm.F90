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
   use pic_types, only: dp
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cphf, only: trc_cphf_kernel_t
   use trc_error, only: error_t
   use trc_hess_integrals, only: hess_integrals_point_second, hess_integrals_point_matrices, hess_integrals_point_potential
   use trc_integrals, only: trc_pcm_fock
   use trc_linalg, only: trc_linalg_t
   use trc_pcm, only: trc_pcm_t, pcm_model_from_name
   use trc_pcm_hess, only: pcm_hess_nuclear_potential, pcm_hess_charges
   implicit none
   private
   public :: trc_hess_continuum_t, trc_hess_pcm_t

   type :: trc_hess_continuum_t
      !! The SCF's continuum (trc_scf_options_t's pcm_*). No model: none.
      character(len=:), allocatable :: model
      real(dp) :: eps = 0.0_dp
      integer :: lebedev = 0
      real(dp) :: radii_scale = 0.0_dp
      real(dp), allocatable :: radii_override(:)
   end type trc_hess_continuum_t

   type, extends(trc_cphf_kernel_t) :: trc_hess_pcm_t
      type(trc_pcm_t) :: pcm
      type(trc_pairlist_t) :: pl
      real(dp), allocatable :: dq(:, :)
      !! (points, 3 natm) the charges' derivatives, device-resident. After `skeleton`.
   contains
      procedure :: setup => hess_pcm_setup
      procedure :: skeleton => hess_pcm_skeleton
      procedure :: matrices => hess_pcm_matrices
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
      call this%pcm%init(pcm_model_from_name(continuum%model), continuum%eps, error)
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
   end subroutine hess_pcm_setup

   subroutine hess_pcm_skeleton(this, b, lp, d, half)
      !! The second derivatives at the total density `d`, half of them, and the charges' derivatives.
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in) :: d(b%nao, b%nao)
      real(dp), intent(inout) :: half(3*b%natm, 3*b%natm)
      real(dp), allocatable :: dv(:, :)
      integer :: i, k, n, ndof
      n = this%pcm%surface%n_points
      ndof = 3*b%natm
      call this%pcm%charges(lp, b, this%pl, d)
      allocate (dv(n, ndof), this%dq(n, ndof))
      !$acc enter data create(dv, this%dq)
      do concurrent(k=1:ndof, i=1:n)
         dv(i, k) = 0.0_dp
      end do
      call hess_integrals_point_potential(b, this%pl, this%pcm%surface, d, dv)
      call pcm_hess_nuclear_potential(this%pcm, b%natm, b%at_z, b%at_r, dv, half)
      call pcm_hess_charges(this%pcm, lp, b%natm, b%at_r, dv, this%dq, half)
      call hess_integrals_point_second(b, this%pl, this%pcm%surface, this%pcm%q, d, half)
      !$acc exit data delete(dv)
   end subroutine hess_pcm_skeleton

   subroutine hess_pcm_matrices(this, b, slot, ns, fx)
      !! The derivative operators of the atoms with slot(atom) > 0, half of each (V^x = fx + fx^T), added.
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      integer, intent(in) :: ns
      integer, intent(in) :: slot(b%natm)
      real(dp), intent(inout) :: fx(b%nao, b%nao, 3, ns)
      real(dp), allocatable :: charge(:)
      integer :: a, i, k, n, x
      n = this%pcm%surface%n_points
      call hess_integrals_point_matrices(b, this%pl, this%pcm%surface, this%pcm%q, slot, ns, fx)
      allocate (charge(n))
      !$acc enter data create(charge)
      do a = 1, b%natm
         if (slot(a) == 0) cycle
         do x = 1, 3
            k = 3*(a - 1) + x
            do concurrent(i=1:n)
               charge(i) = -0.5_dp*this%dq(i, k)
            end do
            call trc_pcm_fock(b, this%pl, n, this%pcm%surface%coords, this%pcm%surface%zeta, charge, fx(:, :, x, slot(a)))
         end do
      end do
      !$acc exit data delete(charge)
   end subroutine hess_pcm_matrices

   subroutine hess_pcm_add(this, b, lp, n, d, g)
      class(trc_hess_pcm_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n
      real(dp), intent(in), contiguous :: d(:, :, :, :)
      real(dp), intent(inout), contiguous :: g(:, :, :, :)
      real(dp), allocatable :: total(:, :), field(:, :)
      integer :: i, j, k, nao
      if (size(d, 4) == 1) then
         do k = 1, n
            call this%pcm%add_response(lp, b, this%pl, d(:, :, k, 1), g(:, :, k, 1))
         end do
         return
      end if
      ! The field is of the total density and acts on both spins.
      nao = b%nao
      allocate (total(nao, nao), field(nao, nao))
      !$acc enter data create(total, field)
      do k = 1, n
         do concurrent(j=1:nao, i=1:nao)
            total(i, j) = d(i, j, k, 1) + d(i, j, k, 2)
            field(i, j) = 0.0_dp
         end do
         call this%pcm%add_response(lp, b, this%pl, total, field)
         do concurrent(j=1:nao, i=1:nao)
            g(i, j, k, 1) = g(i, j, k, 1) + field(i, j)
            g(i, j, k, 2) = g(i, j, k, 2) + field(i, j)
         end do
      end do
      !$acc exit data delete(total, field)
   end subroutine hess_pcm_add

   subroutine hess_pcm_release(this)
      class(trc_hess_pcm_t), intent(inout) :: this
      if (allocated(this%dq)) then
         !$acc exit data delete(this%dq)
         deallocate (this%dq)
      end if
      call this%pl%release()
      call this%pcm%release()
   end subroutine hess_pcm_release

end module trc_scf_hess_pcm
