module trc_xc_hess
   !!
   !! The exchange-correlation terms of the analytic nuclear Hessian (trc_scf_hess), for one or
   !! two spins: LDA, GGA, meta-GGA (tau) and VV10. With the energy E = sum_g w e(y) over the
   !! fields y a functional sees at a point, v = w de/dy and f = w d2e/dy2 (trc_xc_d2),
   !!
   !!   skeleton:       v . y^(xy) + y^(x) . f . y^(y), y^(x) the fields' change with the centres
   !!                   at a fixed density;
   !!   F^x:            the potential matrix's explicit derivative and that of dv = f y^(x);
   !!   the response:   the potential matrix of dv = f y[D^x], as a trc_cphf_kernel_t.
   !!
   !! VV10 is a second quadrature, over its own grid and the total density, whose f couples all
   !! pairs of points (trc_vv10_response).
   !!
   !! A double hybrid's perturbative part (trc_rimp2_hess) contracts the potential's derivatives with a
   !! relaxed density P. Those are the derivatives of the terms above along D + t P at t = 0
   !! (`along_*`): the fields are linear in the density, so v and f become v1 = f y[P] and
   !! f1 = f' y[P], and each y^(x) in turn that of P. Closed shells, LDA and GGA.
   !!
   !! The quadrature weights and points are held fixed: this is the Hessian of the energy on a
   !! frozen grid, as pyscf's, and it differs from a difference of gradients that include the
   !! grid's response by the grid's own error.
   !!
   !! Work. The step that grows fastest is the matrix of dv for every displacement of every atom: a dense
   !! product per batch of points and atom with a function there. A chunk of batches is limited
   !! to TILE_DOUBLES (environment TRC_XC_HESS_TILE, for the tests).
   !!
   use pic_types, only: dp, int64
   use trc_basis_types, only: trc_basis_t
   use trc_cphf, only: trc_cphf_kernel_t
   use trc_linalg, only: trc_linalg_t
   use trc_vv10_response, only: trc_vv10_state_t, vv10_response_build, vv10_response_release, vv10_response_respond, VV10_COLUMNS
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, XC_FAMILY_MGGA
   use trc_xc_d2, only: xc_d2_block_scatter, xc_d2_collocate, xc_d2_column_scatter, xc_d2_edge_rows, &
                        xc_d2_edge_scatter, xc_d2_fields, xc_d2_gather, xc_d2_kernel, xc_d2_kernel_along, xc_d2_moved_fields, &
                        xc_d2_moved_rows, xc_d2_moved_scatter, xc_d2_moved_store, xc_d2_pair_contract, &
                        xc_d2_potential_rows, xc_d2_respond, xc_d2_respond_blocks, xc_d2_same_atom, &
                        xc_d2_scatter_half, xc_d2_scatter_symmetric, TAB_ROWS, T_WORK, T_EL, T_SQ, T_PT, T_AN, &
                        T_A2, T_SH, T_NP, T_NL, T_G0, T_AO0, T_SH0, T_LA0, T_NAT, T_AT, TASK_ROWS, K_EL, K_SQ, &
                        K_BATCH, K_SLOT
   implicit none
   private
   public :: trc_xc_hess_t

   integer, parameter :: TILE_DOUBLES = 33554432
   !! Of one chunk's arrays, and again of its displaced atoms' ones.

   type :: part_t
      !! One quadrature of the energy.
      type(trc_xc_grid_t) :: xg
      !! A copy: the caller's may be released or rebuilt.
      logical :: nonlocal = .false.
      type(trc_vv10_state_t) :: vv
      integer :: ns = 1, nc = 4, ncx = 1
      !! Spins, fields a spin, and components in the potential's products.
      integer :: nf = 0, npk = 0
      integer :: tile = TILE_DOUBLES
      real(dp), allocatable :: v(:, :), f(:, :)
      !! (nf, npts), (npk, npts), device-resident; f a placeholder if nonlocal.
      real(dp), allocatable :: v1(:, :), f1(:, :)
      !! Their derivatives along along_setup's density.
      integer, allocatable :: at_off(:), at(:), fn_off(:), fn(:)
      !! Batch b's atoms are at(at_off(b) + 1 : at_off(b + 1)); atom j of that list has the
      !! batch's functions fn(fn_off(j) + 1 : fn_off(j + 1)), counted from 0.
      integer, allocatable :: ao_atom(:)
      !! The atom of every function.
   end type part_t

   type :: chunk_t
      integer :: nb = 0, np = 0, nel = 0, nsq = 0, nwork = 0, nan = 0, na2 = 0, nsh = 0, nats = 0
      !! Batches, and the sums of trc_xc_d2' table.
      integer, allocatable :: tab(:, :)
      real(dp), allocatable :: ao(:)
      integer :: ncomp = 0
   end type chunk_t

   type, extends(trc_cphf_kernel_t) :: trc_xc_hess_t
      type(part_t), allocatable :: part(:)
      !! The semilocal functional, then VV10 if it has it.
      integer :: nspin = 1
      integer :: tile = TILE_DOUBLES
   contains
      procedure :: setup => xc_hess_setup
      procedure :: skeleton => xc_hess_skeleton
      procedure :: matrices => xc_hess_matrices
      procedure :: add => xc_hess_add
      procedure :: scratch_bytes => xc_hess_scratch_bytes
      procedure :: along_bytes => xc_hess_along_bytes
      procedure :: along_setup => xc_hess_along_setup
      procedure :: along_skeleton => xc_hess_along_skeleton
      procedure :: along_matrices => xc_hess_along_matrices
      procedure :: along_add => xc_hess_along_add
      procedure :: release => xc_hess_release
   end type trc_xc_hess_t

contains

   subroutine xc_hess_setup(this, b, lp, func, xg, xg_nlc, d)
      !! The grids, and v and f of the ground state's density.
      class(trc_xc_hess_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_functional_t), intent(in) :: func
      type(trc_xc_grid_t), intent(in) :: xg, xg_nlc
      !! xg_nlc is read only for a functional with VV10.
      real(dp), intent(in), contiguous :: d(:, :, :)
      !! (nao, nao, spins), Cartesian, device-resident: the total density of a closed shell.
      character(len=16) :: value
      integer :: len_value, stat, asked
      call this%release()
      this%nspin = size(d, 3)
      this%tile = TILE_DOUBLES
      call get_environment_variable("TRC_XC_HESS_TILE", value, len_value, stat)
      if (stat == 0 .and. len_value > 0) then
         read (value, *, iostat=stat) asked
         if (stat == 0 .and. asked > 0) this%tile = asked
      end if
      allocate (this%part(merge(2, 1, func%nlc_b /= 0.0_dp)))
      associate (p => this%part(1))
         p%ns = this%nspin
         if (func%family == XC_FAMILY_MGGA) then
            p%nc = 5
            p%ncx = 4
         end if
      end associate
      this%part%tile = this%tile
      call part_setup(this%part(1), b, lp, xg, func, d)
      if (size(this%part) == 2) then
         this%part(2)%nonlocal = .true.
         call part_setup(this%part(2), b, lp, xg_nlc, func, d)
      end if
   end subroutine xc_hess_setup

   subroutine xc_hess_release(this)
      class(trc_xc_hess_t), intent(inout) :: this
      integer :: i
      if (.not. allocated(this%part)) return
      do i = 1, size(this%part)
         call part_release(this%part(i))
      end do
      deallocate (this%part)
   end subroutine xc_hess_release

   pure real(dp) function xc_hess_scratch_bytes(this, ncol) result(bytes)
      !! What a pass may take of the device at once, with ncol response densities.
      class(trc_xc_hess_t), intent(in) :: this
      integer, intent(in) :: ncol
      integer :: i
      ! A chunk, its displaced atoms' products, and the fields between them.
      bytes = 3.0_dp*8.0_dp*this%tile
      do i = 1, size(this%part)
         if (.not. this%part(i)%nonlocal) cycle
         bytes = bytes + 2.0_dp*8.0_dp*this%part(i)%nf*real(this%part(i)%xg%npts, dp)*max(ncol, VV10_COLUMNS)
      end do
   end function xc_hess_scratch_bytes

   subroutine part_setup(p, b, lp, xg, func, d)
      type(part_t), intent(inout) :: p
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_grid_t), intent(in) :: xg
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in), contiguous :: d(:, :, :)
      real(dp), allocatable :: y(:, :)
      integer :: sh
      p%xg = xg
      p%xg%on_device = .false.
      call p%xg%to_device()
      p%nf = p%nc*p%ns
      p%npk = merge(1, p%nf*(p%nf + 1)/2, p%nonlocal)
      call atom_lists(p, b)
      allocate (p%ao_atom(b%nao))
      do sh = 1, b%nshell
         p%ao_atom(b%sh_ao(sh):b%sh_ao(sh) + (b%sh_l(sh) + 1)*(b%sh_l(sh) + 2)/2 - 1) = b%sh_at(sh)
      end do
      allocate (p%v(p%nf, p%xg%npts), p%f(p%npk, merge(1, p%xg%npts, p%nonlocal)), y(p%nf, p%xg%npts))
      !$acc enter data copyin(p%at_off, p%at, p%fn_off, p%fn, p%ao_atom) create(p%v, p%f, y)
      call density_fields(p, b, lp, 1, 1, size(d, 3), d, y)
      if (p%nonlocal) then
         !$acc update self(y)
         call vv10_response_build(p%vv, p%xg%npts, p%xg%r, p%xg%w, y, func%nlc_b, func%nlc_c, p%v)
      else
         call xc_d2_kernel(p%xg%npts, p%xg%w, func%nk, func%kid, func%coef, p%nc, p%ns, p%npk, y, p%v, p%f)
      end if
      !$acc exit data delete(y)
   end subroutine part_setup

   subroutine part_release(p)
      type(part_t), intent(inout) :: p
      if (.not. allocated(p%v)) return
      if (allocated(p%v1)) then
         !$acc exit data delete(p%v1, p%f1)
         deallocate (p%v1, p%f1)
      end if
      call vv10_response_release(p%vv)
      !$acc exit data delete(p%at_off, p%at, p%fn_off, p%fn, p%ao_atom, p%v, p%f)
      deallocate (p%at_off, p%at, p%fn_off, p%fn, p%ao_atom, p%v, p%f)
      call p%xg%release()
   end subroutine part_release

   subroutine atom_lists(p, b)
      !! Each batch's atoms, and its functions sorted by atom.
      type(part_t), intent(inout) :: p
      type(trc_basis_t), intent(in) :: b
      integer, allocatable :: place(:), count_of(:), next(:), list(:)
      integer :: ib, k, a, n, nf, m, u
      associate (xg => p%xg)
         allocate (place(b%natm), count_of(b%natm), source=0)
         allocate (next(b%natm))
         allocate (p%at_off(xg%nbatch + 1), p%fn(size(xg%b_ao)), p%at(0), p%fn_off(1))
         p%at_off(1) = 0
         p%fn_off(1) = 0
         ! Count the atoms of every batch, then fill.
         n = 0
         do ib = 1, xg%nbatch
            do k = xg%b_shoff(ib), xg%b_shoff(ib + 1) - 1
               a = b%sh_at(xg%b_sh(k))
               if (place(a) == ib) cycle
               place(a) = ib
               n = n + 1
            end do
            p%at_off(ib + 1) = n
         end do
         deallocate (p%at, p%fn_off)
         allocate (p%at(max(1, n)), p%fn_off(n + 1), list(b%natm))
         p%at = 0
         p%fn_off(1) = 0
         place = 0
         do ib = 1, xg%nbatch
            n = 0
            do k = xg%b_shoff(ib), xg%b_shoff(ib + 1) - 1
               a = b%sh_at(xg%b_sh(k))
               if (place(a) /= ib) then
                  place(a) = ib
                  n = n + 1
                  list(n) = a
                  count_of(a) = 0
               end if
               count_of(a) = count_of(a) + (b%sh_l(xg%b_sh(k)) + 1)*(b%sh_l(xg%b_sh(k)) + 2)/2
            end do
            nf = p%fn_off(p%at_off(ib) + 1)
            do k = 1, n
               a = list(k)
               p%at(p%at_off(ib) + k) = a
               next(a) = nf
               nf = nf + count_of(a)
               p%fn_off(p%at_off(ib) + k + 1) = nf
            end do
            do k = xg%b_shoff(ib), xg%b_shoff(ib + 1) - 1
               a = b%sh_at(xg%b_sh(k))
               u = xg%b_shao(k)
               do m = 1, (b%sh_l(xg%b_sh(k)) + 1)*(b%sh_l(xg%b_sh(k)) + 2)/2
                  next(a) = next(a) + 1
                  p%fn(next(a)) = u + m - 1
               end do
            end do
         end do
      end associate
   end subroutine atom_lists

   ! --- Chunks --------------------------------------------------------------------------

   pure function batches_of(p, slot) result(list)
      !! The batches with a function on an atom that has a slot, or all of them that have any.
      type(part_t), intent(in) :: p
      integer, intent(in) :: slot(:)
      integer, allocatable :: list(:)
      integer :: ib, n
      allocate (list(p%xg%nbatch))
      n = 0
      do ib = 1, p%xg%nbatch
         if (.not. any(slot(p%at(p%at_off(ib) + 1:p%at_off(ib + 1))) > 0)) cycle
         n = n + 1
         list(n) = ib
      end do
      list = list(:n)
   end function batches_of

   subroutine chunk_open(ch, p, b, list, pos, ncomp, cost)
      !! The next chunk of the batches list(pos + 1 :), with its functions on the grid: as many
      !! as keep (ncomp + cost(1)) nel + cost(2) nsq + cost(3) nan under p%tile, one at least.
      type(chunk_t), intent(inout) :: ch
      type(part_t), intent(in) :: p
      type(trc_basis_t), intent(in) :: b
      integer, intent(in) :: list(:), cost(3)
      integer, intent(in) :: ncomp
      integer, intent(inout) :: pos
      integer :: k, ib, last
      real(dp) :: total, own
      total = 0.0_dp
      last = pos
      do k = pos + 1, size(list)
         ib = list(k)
         associate (np => real(p%xg%b_off(ib + 1) - p%xg%b_off(ib), dp), &
                    nl => real(p%xg%b_aooff(ib + 1) - p%xg%b_aooff(ib), dp), &
                    na => real(p%at_off(ib + 1) - p%at_off(ib), dp))
            own = (ncomp + cost(1))*np*nl + cost(2)*nl*nl + cost(3)*np*na
         end associate
         if (total + own > real(p%tile, dp) .and. k > pos + 1) exit
         total = total + own
         last = k
      end do
      if (total > real(huge(0), dp)) error stop "terco: trc_xc_hess: one batch of grid points is too large"
      ch%nb = last - pos
      ch%ncomp = ncomp
      allocate (ch%tab(TAB_ROWS, ch%nb + 1), source=0)
      do k = 1, ch%nb
         ib = list(pos + k)
         associate (t => ch%tab(:, k), u => ch%tab(:, k + 1))
            t(T_NP) = p%xg%b_off(ib + 1) - p%xg%b_off(ib)
            t(T_NL) = p%xg%b_aooff(ib + 1) - p%xg%b_aooff(ib)
            t(T_NAT) = p%at_off(ib + 1) - p%at_off(ib)
            t(T_G0) = p%xg%b_off(ib) - 1
            t(T_AO0) = p%xg%b_aooff(ib) - 1
            t(T_SH0) = p%xg%b_shoff(ib) - 1
            t(T_LA0) = p%at_off(ib)
            u(T_SH) = t(T_SH) + p%xg%b_shoff(ib + 1) - p%xg%b_shoff(ib)
            u(T_WORK) = t(T_WORK) + t(T_NP)*(p%xg%b_shoff(ib + 1) - p%xg%b_shoff(ib))
            u(T_EL) = t(T_EL) + t(T_NP)*t(T_NL)
            u(T_SQ) = t(T_SQ) + t(T_NL)**2
            u(T_PT) = t(T_PT) + t(T_NP)
            u(T_AN) = t(T_AN) + t(T_NP)*t(T_NAT)
            u(T_A2) = t(T_A2) + t(T_NAT)**2
            u(T_AT) = t(T_AT) + t(T_NAT)
         end associate
      end do
      pos = last
      associate (t => ch%tab(:, ch%nb + 1))
         ch%nwork = t(T_WORK)
         ch%nel = t(T_EL)
         ch%nsq = t(T_SQ)
         ch%np = t(T_PT)
         ch%nan = t(T_AN)
         ch%na2 = t(T_A2)
         ch%nsh = t(T_SH)
         ch%nats = t(T_AT)
      end associate
      allocate (ch%ao(ncomp*ch%nel))
      !$acc enter data copyin(ch%tab) create(ch%ao)
      call xc_d2_collocate(ch%nwork, ch%nb, ch%tab, ncomp, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, &
                           p%xg%npts, p%xg%r, size(p%xg%b_sh), p%xg%b_sh, p%xg%b_shao, size(ch%ao), ch%ao)
   end subroutine chunk_open

   subroutine chunk_close(ch)
      type(chunk_t), intent(inout) :: ch
      !$acc exit data delete(ch%tab, ch%ao)
      deallocate (ch%tab, ch%ao)
   end subroutine chunk_close

   subroutine half_transform(lp, ch, rows, ncomp, a, nd, dloc, x)
      !! x = a(rows) D for every batch: the first `rows` components of a's `ncomp`, nd densities.
      type(trc_linalg_t), intent(inout) :: lp
      type(chunk_t), intent(in) :: ch
      integer, intent(in) :: rows, ncomp, nd
      real(dp), intent(in) :: a(*), dloc(*)
      real(dp), intent(inout) :: x(*)
      integer :: k
      do k = 1, ch%nb
         associate (np => ch%tab(T_NP, k), nl => ch%tab(T_NL, k), el => ch%tab(T_EL, k))
            call lp%gemm("N", "N", rows*np, nl*nd, nl, 1.0_dp, a(el*ncomp + 1), ncomp*np, &
                         dloc(ch%tab(T_SQ, k)*nd + 1), nl, 0.0_dp, x(el*rows*nd + 1), rows*np)
         end associate
      end do
   end subroutine half_transform

   subroutine products(lp, ch, a, la, z, lz, scales, m)
      !! m = scales(1) a^T z + scales(2) m for every batch. a holds la(1) components by the
      !! functions by la(2) columns at a point, z likewise; the product runs over the components
      !! both have, the first ones.
      type(trc_linalg_t), intent(inout) :: lp
      type(chunk_t), intent(in) :: ch
      integer, intent(in) :: la(2), lz(2)
      real(dp), intent(in) :: a(*), z(*)
      real(dp), intent(in) :: scales(2)
      real(dp), intent(inout) :: m(*)
      integer :: k
      do k = 1, ch%nb
         associate (np => ch%tab(T_NP, k), nl => ch%tab(T_NL, k), el => ch%tab(T_EL, k))
            call lp%gemm("T", "N", nl*la(2), nl*lz(2), min(la(1), lz(1))*np, scales(1), a(el*la(1)*la(2) + 1), la(1)*np, &
                         z(el*lz(1)*lz(2) + 1), lz(1)*np, scales(2), m(ch%tab(T_SQ, k)*la(2)*lz(2) + 1), nl*la(2))
         end associate
      end do
   end subroutine products

   ! --- Densities in, potentials out ------------------------------------------------------

   subroutine density_fields(p, b, lp, nd, nmat, nds, d, y)
      !! The fields of nd densities at every point of the grid.
      type(part_t), intent(in) :: p
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: nd, nmat, nds
      real(dp), intent(in) :: d(b%nao, b%nao, nmat, nds)
      real(dp), intent(inout) :: y(p%nf, p%xg%npts, nd)
      type(chunk_t) :: ch
      real(dp), allocatable :: dloc(:), x(:)
      integer, allocatable :: list(:)
      integer :: pos, nc
      nc = nd*p%ns
      list = batches_of(p, spread(1, 1, b%natm))
      call clear(p%nf*p%xg%npts, nd, y)
      pos = 0
      do while (pos < size(list))
         call chunk_open(ch, p, b, list, pos, 4, [p%ncx*nc, nc, 0])
         allocate (dloc(ch%nsq*nc), x(ch%nel*p%ncx*nc))
         !$acc enter data create(dloc, x)
         call xc_d2_gather(ch%nsq, ch%nb, ch%tab, size(p%xg%b_ao), p%xg%b_ao, b%nao, nmat, p%ns, nd, nds, nds /= p%ns, d, &
                           size(dloc), dloc)
         call half_transform(lp, ch, p%ncx, 4, ch%ao, nc, dloc, x)
         call xc_d2_fields(ch%np, ch%nb, ch%tab, p%nc, p%ns, nd, p%ncx, .true., size(ch%ao), ch%ao, size(x), x, p%xg%npts, y)
         !$acc exit data delete(dloc, x)
         deallocate (dloc, x)
         call chunk_close(ch)
      end do
   end subroutine density_fields

   subroutine xc_hess_add(this, b, lp, n, d, g)
      !! trc_cphf_kernel_t's.
      class(trc_xc_hess_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n
      real(dp), intent(in), contiguous :: d(:, :, :, :)
      real(dp), intent(inout), contiguous :: g(:, :, :, :)
      integer :: i
      do i = 1, size(this%part)
         if (this%part(i)%nonlocal) then
            call nonlocal_response(this%part(i), b, lp, n, d, g)
         else
            call local_response(this%part(i), this%part(i)%f, b, lp, n, d, g)
         end if
      end do
   end subroutine xc_hess_add

   subroutine local_response(p, f, b, lp, n, d, g)
      !! The potentials of dv = f y[d].
      type(part_t), intent(in) :: p
      real(dp), intent(in) :: f(p%npk, p%xg%npts)
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n
      real(dp), intent(in), contiguous :: d(:, :, :, :)
      real(dp), intent(inout), contiguous :: g(:, :, :, :)
      type(chunk_t) :: ch
      real(dp), allocatable :: dloc(:), x(:), y(:), dv(:)
      integer, allocatable :: list(:)
      integer :: pos, nc, s
      nc = n*p%ns
      list = batches_of(p, spread(1, 1, b%natm))
      pos = 0
      do while (pos < size(list))
         call chunk_open(ch, p, b, list, pos, 4, [p%ncx*nc, nc, 2*p%nf*n])
         ! x is the densities' products, then the potentials' rows.
         allocate (dloc(ch%nsq*nc), x(ch%nel*p%ncx*nc), y(p%nf*ch%np*n), dv(p%nf*ch%np*n))
         !$acc enter data create(dloc, x, y, dv)
         call xc_d2_gather(ch%nsq, ch%nb, ch%tab, size(p%xg%b_ao), p%xg%b_ao, b%nao, size(d, 3), p%ns, n, size(d, 4), &
                           .false., d, size(dloc), dloc)
         call half_transform(lp, ch, p%ncx, 4, ch%ao, nc, dloc, x)
         call xc_d2_fields(ch%np, ch%nb, ch%tab, p%nc, p%ns, n, p%ncx, .false., size(ch%ao), ch%ao, size(x), x, ch%np, y)
         call xc_d2_respond(ch%np, ch%nb, ch%tab, p%nf, p%npk, p%xg%npts, f, n, y, dv)
         call xc_d2_potential_rows(ch%nel, ch%nb, ch%tab, p%nc, p%nf, 1, p%ns, n, p%ncx, 4, .false., size(ch%ao), ch%ao, &
                                   ch%np, dv, size(x), x)
         call products(lp, ch, ch%ao, [4, 1], x, [p%ncx, nc], [1.0_dp, 0.0_dp], dloc)
         do s = 1, p%ns
            call xc_d2_scatter_symmetric(ch%nsq, ch%nb, ch%tab, size(p%xg%b_ao), p%xg%b_ao, b%nao, n, p%ns, s, size(dloc), &
                                         dloc, size(g, 3), g(:, :, :, s))
         end do
         !$acc exit data delete(dloc, x, y, dv)
         deallocate (dloc, x, y, dv)
         call chunk_close(ch)
      end do
   end subroutine local_response

   subroutine nonlocal_response(p, b, lp, n, d, g)
      !! The total density's, one potential for both spins.
      type(part_t), intent(in) :: p
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n
      real(dp), intent(in), contiguous :: d(:, :, :, :)
      real(dp), intent(inout), contiguous :: g(:, :, :, :)
      type(chunk_t) :: ch
      real(dp), allocatable :: y(:, :, :), dv(:, :, :), z(:), m(:)
      integer, allocatable :: list(:)
      integer :: pos, s
      allocate (y(p%nf, p%xg%npts, n), dv(p%nf, p%xg%npts, n))
      !$acc enter data create(y, dv)
      call density_fields(p, b, lp, n, size(d, 3), size(d, 4), d, y)
      call vv10_response_respond(p%vv, p%xg%npts, n, y, dv)
      list = batches_of(p, spread(1, 1, b%natm))
      pos = 0
      do while (pos < size(list))
         call chunk_open(ch, p, b, list, pos, 4, [n, n, 0])
         allocate (z(ch%nel*n), m(ch%nsq*n))
         !$acc enter data create(z, m)
         call xc_d2_potential_rows(ch%nel, ch%nb, ch%tab, p%nc, p%nf, 1, 1, n, 1, 4, .true., size(ch%ao), ch%ao, p%xg%npts, &
                                   dv, size(z), z)
         call products(lp, ch, ch%ao, [4, 1], z, [1, n], [1.0_dp, 0.0_dp], m)
         do s = 1, size(g, 4)
            call xc_d2_scatter_symmetric(ch%nsq, ch%nb, ch%tab, size(p%xg%b_ao), p%xg%b_ao, b%nao, n, 1, 1, size(m), m, &
                                         size(g, 3), g(:, :, :, s))
         end do
         !$acc exit data delete(z, m)
         deallocate (z, m)
         call chunk_close(ch)
      end do
      !$acc exit data delete(y, dv)
   end subroutine nonlocal_response

   ! --- The nuclei's displacements ----------------------------------------------------------

   subroutine xc_hess_skeleton(this, b, lp, d, half)
      !! v . y^(xy) of every quadrature, half of it (H = half + half^T), added.
      class(trc_xc_hess_t), intent(in) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in), contiguous :: d(:, :, :)
      real(dp), intent(inout) :: half(3, b%natm, 3, b%natm)
      integer :: i, s
      do i = 1, size(this%part)
         if (this%part(i)%ns == this%nspin) then
            do s = 1, this%nspin
               call spin_skeleton(this%part(i), this%part(i)%v, b, lp, s, 1, d(:, :, s), half)
            end do
         else
            call spin_skeleton(this%part(i), this%part(i)%v, b, lp, 1, this%nspin, d, half)
         end if
      end do
   end subroutine xc_hess_skeleton

   subroutine spin_skeleton(p, v, b, lp, s, nds, d, half)
      type(part_t), intent(in) :: p
      real(dp), intent(in) :: v(p%nf, p%xg%npts)
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: s, nds
      !! The spin whose potential, and the spin densities to add for its density.
      real(dp), intent(in) :: d(b%nao, b%nao, 1, nds)
      real(dp), intent(inout) :: half(3, b%natm, 3, b%natm)
      type(chunk_t) :: ch
      real(dp), allocatable :: dloc(:), xphi(:), z(:), xz(:), pr(:), zr(:), w(:)
      integer, allocatable :: list(:)
      integer :: pos
      list = batches_of(p, spread(1, 1, b%natm))
      pos = 0
      do while (pos < size(list))
         call chunk_open(ch, p, b, list, pos, 10, [4 + 8*p%ncx, 10, 0])
         allocate (dloc(ch%nsq), xphi(4*ch%nel), z(p%ncx*ch%nel), xz(p%ncx*ch%nel))
         allocate (pr(3*p%ncx*ch%nel), zr(3*p%ncx*ch%nel), w(9*ch%nsq))
         !$acc enter data create(dloc, xphi, z, xz, pr, zr, w)
         call xc_d2_gather(ch%nsq, ch%nb, ch%tab, size(p%xg%b_ao), p%xg%b_ao, b%nao, 1, 1, 1, nds, nds > 1, d, size(dloc), dloc)
         call half_transform(lp, ch, 4, 10, ch%ao, 1, dloc, xphi)
         call xc_d2_potential_rows(ch%nel, ch%nb, ch%tab, p%nc, p%nf, s, 1, 1, p%ncx, 10, .true., size(ch%ao), ch%ao, &
                                   p%xg%npts, v, size(z), z)
         call half_transform(lp, ch, p%ncx, p%ncx, z, 1, dloc, xz)
         call xc_d2_same_atom(ch%nsh, ch%nb, ch%tab, p%nc, p%nf, s, p%ncx, b%maxnp, b%nshell, b%sh_l, b%sh_np, b%sh_e, &
                              b%sh_c, b%sh_r, b%sh_at, p%xg%npts, p%xg%r, v, size(p%xg%b_sh), p%xg%b_sh, p%xg%b_shao, &
                              size(xphi), xphi, size(xz), xz, b%natm, half)
         call xc_d2_edge_rows(ch%nel, ch%nb, ch%tab, p%nc, p%nf, s, p%ncx, size(ch%ao), ch%ao, p%xg%npts, v, size(pr), pr, zr)
         call products(lp, ch, pr, [p%ncx, 3], zr, [p%ncx, 3], [1.0_dp, 0.0_dp], w)
         call xc_d2_pair_contract(ch%na2, ch%nb, ch%tab, size(p%at), p%at, p%fn_off, size(p%fn), p%fn, size(dloc), dloc, &
                                  size(w), w, b%natm, half)
         !$acc exit data delete(dloc, xphi, z, xz, pr, zr, w)
         deallocate (dloc, xphi, z, xz, pr, zr, w)
         call chunk_close(ch)
      end do
   end subroutine spin_skeleton

   subroutine xc_hess_matrices(this, b, lp, d, slot, s, fx, half)
      !! For the atoms with a slot: half of the derivative potential matrices at a fixed density
      !! (V^x = fx + fx^T), added to fx(:, :, x, slot), and, once per atom, y^(x) . f . y^(y),
      !! half of it. s = 1..spins takes the semilocal functional's potential of that spin, s = 0
      !! VV10's, which is every spin's.
      class(trc_xc_hess_t), intent(in) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in), contiguous :: d(:, :, :)
      integer, intent(in) :: slot(b%natm)
      !! Host.
      integer, intent(in) :: s
      real(dp), intent(inout), contiguous :: fx(:, :, :, :)
      real(dp), intent(inout) :: half(3, b%natm, 3, b%natm)
      integer :: a0
      if (s > 0) then
         call displaced(this%part(1), b, lp, d, slot, s, fx, half)
      else if (size(this%part) == 2) then
         call displaced(this%part(2), b, lp, d, slot, 1, fx, half)
         do a0 = 1, maxval(slot), VV10_COLUMNS/3
            call nonlocal_displaced(this%part(2), b, lp, d, slot, a0, fx, half)
         end do
      end if
   end subroutine xc_hess_matrices

   subroutine displaced(p, b, lp, d, slot, s, fx, half)
      !! The explicit derivatives of the potential matrix's functions, and for a semilocal part
      !! the matrices of f y^(x) and the Hessian's term from it (at s = 1).
      type(part_t), intent(in) :: p
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in), contiguous :: d(:, :, :)
      integer, intent(in) :: slot(b%natm)
      integer, intent(in) :: s
      real(dp), intent(inout), contiguous :: fx(:, :, :, :)
      real(dp), intent(inout) :: half(3, b%natm, 3, b%natm)
      type(chunk_t) :: ch
      real(dp), allocatable :: y(:), dv(:)
      integer, allocatable :: list(:)
      integer :: pos
      list = batches_of(p, slot)
      !$acc enter data copyin(slot)
      pos = 0
      do while (pos < size(list))
         call chunk_open(ch, p, b, list, pos, 10, [max(4*p%ns, 7*p%ncx), 3, 6*p%nf])
         call edge_potentials(p, p%v, b, lp, ch, slot, s, fx)
         if (.not. p%nonlocal) then
            allocate (y(3*p%nf*ch%nan), dv(3*p%nf*ch%nan))
            !$acc enter data create(y, dv)
            call moved_fields(p, b, lp, ch, d, y)
            call xc_d2_respond_blocks(ch%nan, ch%nb, ch%tab, p%nf, p%npk, p%xg%npts, p%f, size(y), y, dv)
            if (s == 1) call moved_block(p, b, lp, ch, slot, y, dv, half)
            call moved_potentials(p, b, lp, ch, slot, s, dv, fx)
            !$acc exit data delete(y, dv)
            deallocate (y, dv)
         end if
         call chunk_close(ch)
      end do
      !$acc exit data delete(slot)
   end subroutine displaced

   subroutine edge_potentials(p, v, b, lp, ch, slot, s, fx)
      !! The derivatives of the functions in v's potential matrix.
      type(part_t), intent(in) :: p
      real(dp), intent(in) :: v(p%nf, p%xg%npts)
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(chunk_t), intent(in) :: ch
      integer, intent(in) :: slot(b%natm)
      integer, intent(in) :: s
      real(dp), intent(inout), contiguous :: fx(:, :, :, :)
      real(dp), allocatable :: z(:), pr(:), zr(:), m(:)
      allocate (z(p%ncx*ch%nel), pr(3*p%ncx*ch%nel), zr(3*p%ncx*ch%nel), m(3*ch%nsq))
      !$acc enter data create(z, pr, zr, m)
      call xc_d2_potential_rows(ch%nel, ch%nb, ch%tab, p%nc, p%nf, s, 1, 1, p%ncx, 10, .true., size(ch%ao), ch%ao, &
                                p%xg%npts, v, size(z), z)
      call xc_d2_edge_rows(ch%nel, ch%nb, ch%tab, p%nc, p%nf, s, p%ncx, size(ch%ao), ch%ao, p%xg%npts, v, size(pr), pr, zr)
      ! A centre moves against its functions' argument: the minus sign.
      call products(lp, ch, pr, [p%ncx, 3], z, [p%ncx, 1], [-1.0_dp, 0.0_dp], m)
      call products(lp, ch, zr, [p%ncx, 3], ch%ao, [10, 1], [-1.0_dp, 1.0_dp], m)
      call xc_d2_edge_scatter(ch%nsq, ch%nb, ch%tab, size(p%xg%b_ao), p%xg%b_ao, b%nao, p%ao_atom, b%natm, slot, size(m), &
                              m, size(fx, 4), fx)
      !$acc exit data delete(z, pr, zr, m)
      deallocate (z, pr, zr, m)
   end subroutine edge_potentials

   subroutine moved_block(p, b, lp, ch, slot, y, dv, half)
      !! y^(x) . dv^(y), half of it.
      type(part_t), intent(in) :: p
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(chunk_t), intent(in) :: ch
      integer, intent(in) :: slot(b%natm)
      real(dp), intent(in) :: y(3*p%nf*ch%nan), dv(3*p%nf*ch%nan)
      real(dp), intent(inout) :: half(3, b%natm, 3, b%natm)
      real(dp), allocatable :: m(:)
      integer :: k
      allocate (m(9*ch%na2))
      !$acc enter data create(m)
      do k = 1, ch%nb
         associate (nr => p%nf*ch%tab(T_NP, k), nat => 3*ch%tab(T_NAT, k), at => 3*p%nf*ch%tab(T_AN, k) + 1)
            call lp%gemm("T", "N", nat, nat, nr, 1.0_dp, y(at), nr, dv(at), nr, 0.0_dp, m(9*ch%tab(T_A2, k) + 1), nat)
         end associate
      end do
      call xc_d2_block_scatter(ch%na2, ch%nb, ch%tab, size(p%at), p%at, b%natm, slot, size(m), m, half)
      !$acc exit data delete(m)
      deallocate (m)
   end subroutine moved_block

   subroutine moved_fields(p, b, lp, ch, d, y)
      !! y^(x) of every atom of the chunk's batches.
      type(part_t), intent(in) :: p
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(chunk_t), intent(in) :: ch
      real(dp), intent(in), contiguous :: d(:, :, :)
      real(dp), intent(inout) :: y(3*p%nf*ch%nan)
      real(dp), allocatable :: dloc(:), x(:)
      allocate (dloc(ch%nsq*p%ns), x(4*ch%nel*p%ns))
      !$acc enter data create(dloc, x)
      call xc_d2_gather(ch%nsq, ch%nb, ch%tab, size(p%xg%b_ao), p%xg%b_ao, b%nao, 1, p%ns, 1, size(d, 3), size(d, 3) /= p%ns, &
                        d, size(dloc), dloc)
      call half_transform(lp, ch, 4, 10, ch%ao, p%ns, dloc, x)
      call xc_d2_moved_fields(ch%nan, ch%nb, ch%tab, p%nc, p%ns, size(p%at), p%fn_off, size(p%fn), p%fn, size(ch%ao), ch%ao, &
                              size(x), x, size(y), y)
      !$acc exit data delete(dloc, x)
   end subroutine moved_fields

   subroutine moved_potentials(p, b, lp, ch, slot, s, dv, fx)
      !! The matrices of dv, one task for each atom of a batch that has a slot, as many tasks at
      !! once as p%tile holds.
      type(part_t), intent(in) :: p
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(chunk_t), intent(in) :: ch
      integer, intent(in) :: slot(b%natm)
      integer, intent(in) :: s
      real(dp), intent(in) :: dv(3*p%nf*ch%nan)
      real(dp), intent(inout), contiguous :: fx(:, :, :, :)
      integer, allocatable :: all_tasks(:, :), task(:, :)
      real(dp), allocatable :: z(:), m(:)
      integer :: nall, n, k, la, i, i0, i1, nz, nm, own
      allocate (all_tasks(TASK_ROWS, ch%nats))
      nall = 0
      do k = 1, ch%nb
         do la = 0, ch%tab(T_NAT, k) - 1
            i = slot(p%at(ch%tab(T_LA0, k) + la + 1))
            if (i == 0) cycle
            nall = nall + 1
            all_tasks(:, nall) = [0, 0, k, la, i]
         end do
      end do
      i0 = 0
      do while (i0 < nall)
         allocate (task(TASK_ROWS, nall - i0 + 1), source=0)
         n = 0
         do i = i0 + 1, nall
            k = all_tasks(K_BATCH, i)
            nz = ch%tab(T_NP, k)*ch%tab(T_NL, k)
            nm = ch%tab(T_NL, k)**2
            own = 3*(p%ncx*(task(K_EL, n + 1) + nz) + task(K_SQ, n + 1) + nm)
            if (n > 0 .and. own > p%tile) exit
            n = n + 1
            task(K_BATCH:K_SLOT, n) = all_tasks(K_BATCH:K_SLOT, i)
            task(K_EL, n + 1) = task(K_EL, n) + nz
            task(K_SQ, n + 1) = task(K_SQ, n) + nm
         end do
         nz = task(K_EL, n + 1)
         nm = task(K_SQ, n + 1)
         allocate (z(3*p%ncx*nz), m(3*nm))
         !$acc enter data copyin(task) create(z, m)
         call xc_d2_moved_rows(nz, n, task, ch%nb, ch%tab, p%nc, p%ns, s, p%ncx, size(ch%ao), ch%ao, size(dv), dv, size(z), z)
         ! A batch's tasks are neighbours, and one product.
         i = 1
         do while (i <= n)
            k = task(K_BATCH, i)
            i1 = i
            do while (i1 < n)
               if (task(K_BATCH, i1 + 1) /= k) exit
               i1 = i1 + 1
            end do
            associate (np => ch%tab(T_NP, k), nl => ch%tab(T_NL, k))
               call lp%gemm("T", "N", nl, 3*nl*(i1 - i + 1), p%ncx*np, 1.0_dp, ch%ao(ch%tab(T_EL, k)*10 + 1), 10*np, &
                            z(3*p%ncx*task(K_EL, i) + 1), p%ncx*np, 0.0_dp, m(3*task(K_SQ, i) + 1), nl)
            end associate
            i = i1 + 1
         end do
         call xc_d2_moved_scatter(nm, n, task, ch%nb, ch%tab, size(p%xg%b_ao), p%xg%b_ao, b%nao, size(m), m, size(fx, 4), fx)
         !$acc exit data delete(task, z, m)
         deallocate (task, z, m)
         i0 = i0 + n
      end do
   end subroutine moved_potentials

   subroutine nonlocal_displaced(p, b, lp, d, slot, first, fx, half)
      !! The response part of xc_hess_matrices for VV10 and up to VV10_COLUMNS/3 atoms, from slot
      !! `first` on: their y^(x) over the whole grid, the pair kernel, then every batch.
      type(part_t), intent(in) :: p
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: first
      real(dp), intent(in), contiguous :: d(:, :, :)
      integer, intent(in) :: slot(b%natm)
      real(dp), intent(inout), contiguous :: fx(:, :, :, :)
      real(dp), intent(inout) :: half(3, b%natm, 3, b%natm)
      type(chunk_t) :: ch
      real(dp), allocatable :: yg(:, :, :), dvg(:, :, :), y(:), z(:), m(:)
      integer, allocatable :: list(:), own(:), atom_of(:)
      integer :: pos, a, k, nat, ncol, step
      nat = min(VV10_COLUMNS/3, maxval(slot) - first + 1)
      ncol = 3*nat
      allocate (own(b%natm), atom_of(nat), source=0)
      do a = 1, b%natm
         if (slot(a) < first .or. slot(a) >= first + nat) cycle
         own(a) = slot(a) - first + 1
         atom_of(own(a)) = a
      end do
      allocate (yg(p%nf, p%xg%npts, ncol), dvg(p%nf, p%xg%npts, ncol))
      !$acc enter data copyin(own, atom_of) create(yg, dvg)
      call clear(p%nf*p%xg%npts, ncol, yg)
      do step = 1, 2
         if (step == 1) then
            list = batches_of(p, own)
         else
            call vv10_response_respond(p%vv, p%xg%npts, ncol, yg, dvg)
            list = batches_of(p, spread(1, 1, b%natm))
         end if
         pos = 0
         do while (pos < size(list))
            call chunk_open(ch, p, b, list, pos, 10, [max(4, ncol), ncol, 3*p%nf + 3*ncol])
            allocate (y(3*p%nf*ch%nan))
            !$acc enter data create(y)
            call moved_fields(p, b, lp, ch, d, y)
            if (step == 1) then
               call xc_d2_moved_store(ch%nan, ch%nb, ch%tab, p%nf, size(p%at), p%at, b%natm, own, size(y), y, p%xg%npts, &
                                      ncol, yg)
            else
               allocate (m(3*ncol*ch%nats))
               !$acc enter data create(m)
               do k = 1, ch%nb
                  associate (nr => p%nf*ch%tab(T_NP, k), na => 3*ch%tab(T_NAT, k))
                     call lp%gemm("T", "N", na, ncol, nr, 1.0_dp, y(3*p%nf*ch%tab(T_AN, k) + 1), nr, &
                                  dvg(1, ch%tab(T_G0, k) + 1, 1), p%nf*p%xg%npts, 0.0_dp, m(3*ncol*ch%tab(T_AT, k) + 1), na)
                  end associate
               end do
               call xc_d2_column_scatter(ch%nats, ch%nb, ch%tab, size(p%at), p%at, ncol, atom_of, size(m), m, b%natm, half)
               !$acc exit data delete(m)
               deallocate (m)
               allocate (z(ch%nel*ncol), m(ch%nsq*ncol))
               !$acc enter data create(z, m)
               call xc_d2_potential_rows(ch%nel, ch%nb, ch%tab, p%nc, p%nf, 1, 1, ncol, 1, 10, .true., size(ch%ao), ch%ao, &
                                         p%xg%npts, dvg, size(z), z)
               call products(lp, ch, ch%ao, [10, 1], z, [1, ncol], [1.0_dp, 0.0_dp], m)
               call xc_d2_scatter_half(ch%nsq, ch%nb, ch%tab, size(p%xg%b_ao), p%xg%b_ao, b%nao, ncol, size(m), m, &
                                       fx(:, :, :, first:first + nat - 1))
               !$acc exit data delete(z, m)
               deallocate (z, m)
            end if
            !$acc exit data delete(y)
            deallocate (y)
            call chunk_close(ch)
         end do
      end do
      !$acc exit data delete(own, atom_of, yg, dvg)
   end subroutine nonlocal_displaced

   ! --- The derivatives along a second density ------------------------------------------------

   pure real(dp) function xc_hess_along_bytes(this) result(bytes)
      !! What the along_* passes take of the device at once, v1 and f1 included.
      class(trc_xc_hess_t), intent(in) :: this
      associate (p => this%part(1))
         bytes = 8.0_dp*(3.0_dp*this%tile + real(2*p%nf + p%npk, dp)*p%xg%npts)
      end associate
   end function xc_hess_along_bytes

   subroutine xc_hess_along_setup(this, b, lp, func, d, prel)
      !! v1 and f1 along `prel` at the ground state's density `d`, for a closed-shell LDA or GGA.
      class(trc_xc_hess_t), intent(inout) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      type(trc_xc_functional_t), intent(in) :: func
      !! `setup`'s.
      real(dp), intent(in), contiguous :: d(:, :, :), prel(:, :, :)
      !! (nao, nao, 1), Cartesian, device-resident, symmetric.
      real(dp), allocatable :: y(:, :), yp(:, :)
      associate (p => this%part(1))
         allocate (p%v1(p%nf, p%xg%npts), p%f1(p%npk, p%xg%npts), y(p%nf, p%xg%npts), yp(p%nf, p%xg%npts))
         !$acc enter data create(p%v1, p%f1, y, yp)
         call density_fields(p, b, lp, 1, 1, 1, d, y)
         call density_fields(p, b, lp, 1, 1, 1, prel, yp)
         call xc_d2_kernel_along(p%xg%npts, p%xg%w, func%nk, func%kid, func%coef, p%nc, p%npk, y, yp, p%f, p%v1, p%f1)
         !$acc exit data delete(y, yp)
      end associate
   end subroutine xc_hess_along_setup

   subroutine xc_hess_along_skeleton(this, b, lp, d, prel, half)
      !! The derivative of `skeleton`, v1 . y^(xy)[D] + v . y^(xy)[P].
      class(trc_xc_hess_t), intent(in) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in), contiguous :: d(:, :, :), prel(:, :, :)
      real(dp), intent(inout) :: half(3, b%natm, 3, b%natm)
      call spin_skeleton(this%part(1), this%part(1)%v1, b, lp, 1, 1, d, half)
      call spin_skeleton(this%part(1), this%part(1)%v, b, lp, 1, 1, prel, half)
   end subroutine xc_hess_along_skeleton

   subroutine xc_hess_along_matrices(this, b, lp, d, prel, slot, fx, half)
      !! The derivative of `matrices`: v1's edge terms and the matrices of f1 y^(x)[D] + f y^(x)[P]
      !! into fx, and y^(x)[D] . (f1 y^(y)[D] + 2 f y^(y)[P]) into half, whose transpose is added
      !! later, so the 2 stands for both orders.
      class(trc_xc_hess_t), intent(in) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      real(dp), intent(in), contiguous :: d(:, :, :), prel(:, :, :)
      integer, intent(in) :: slot(b%natm)
      !! Host.
      real(dp), intent(inout), contiguous :: fx(:, :, :, :)
      real(dp), intent(inout) :: half(3, b%natm, 3, b%natm)
      type(chunk_t) :: ch
      real(dp), allocatable :: y(:), dv(:), dvp(:)
      integer, allocatable :: list(:)
      integer :: pos
      associate (p => this%part(1))
         list = batches_of(p, slot)
         !$acc enter data copyin(slot)
         pos = 0
         do while (pos < size(list))
            call chunk_open(ch, p, b, list, pos, 10, [max(4, 7*p%ncx), 3, 9*p%nf])
            call edge_potentials(p, p%v1, b, lp, ch, slot, 1, fx)
            allocate (y(3*p%nf*ch%nan), dv(3*p%nf*ch%nan), dvp(3*p%nf*ch%nan))
            !$acc enter data create(y, dv, dvp)
            call moved_fields(p, b, lp, ch, prel, y)
            call xc_d2_respond_blocks(ch%nan, ch%nb, ch%tab, p%nf, p%npk, p%xg%npts, p%f, size(y), y, dvp)
            call moved_fields(p, b, lp, ch, d, y)
            call xc_d2_respond_blocks(ch%nan, ch%nb, ch%tab, p%nf, p%npk, p%xg%npts, p%f1, size(y), y, dv)
            call add(size(dv), dvp, dv)
            call moved_potentials(p, b, lp, ch, slot, 1, dv, fx)
            call add(size(dv), dvp, dv)
            call moved_block(p, b, lp, ch, slot, y, dv, half)
            !$acc exit data delete(y, dv, dvp)
            deallocate (y, dv, dvp)
            call chunk_close(ch)
         end do
         !$acc exit data delete(slot)
      end associate
   end subroutine xc_hess_along_matrices

   subroutine xc_hess_along_add(this, b, lp, n, d, g)
      !! The derivative of `add`: g += the potentials of f1 y[d].
      class(trc_xc_hess_t), intent(in) :: this
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: lp
      integer, intent(in) :: n
      real(dp), intent(in), contiguous :: d(:, :, :, :)
      real(dp), intent(inout), contiguous :: g(:, :, :, :)
      call local_response(this%part(1), this%part(1)%f1, b, lp, n, d, g)
   end subroutine xc_hess_along_add

   subroutine add(n, x, y)
      !! y += x
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer :: i
      do concurrent(i=1:n)
         y(i) = y(i) + x(i)
      end do
   end subroutine add

   subroutine clear(m, n, a)
      !! One flat index: n is a few columns, and nvfortran 26.5 has skipped the last outer slice
      !! of a two-index loop with a small outer extent.
      integer, intent(in) :: m, n
      real(dp), intent(inout) :: a(int(m, int64)*n)
      integer(int64) :: i
      do concurrent(i=1:int(m, int64)*n)
         a(i) = 0.0_dp
      end do
   end subroutine clear

end module trc_xc_hess
