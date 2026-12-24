! Nuclear magnetic shielding tensors over gauge-including orbitals
#include "inc/trc_dc_index.inc"
module trc_nmr
   !!
   !! The NMR shielding tensor of every nucleus for a closed-shell Hartree-Fock or Kohn-Sham
   !! (LDA, GGA and their global hybrids) reference, with gauge-including atomic orbitals, so
   !! the result does not depend on where the molecule sits.
   !!
   !! sigma_xy (x the field, y the nuclear moment) is the mixed second derivative of the energy:
   !! a diamagnetic part, the ground-state density contracted with the moment integrals, and a
   !! paramagnetic one, the density's first-order response to the field contracted with
   !! (r - C) x grad / |r - C|^3. The equations are metalquicha's mqc_czt_nmr, which are
   !! pyscf.prop.nmr's; the integrals and their signs are in trc_giao, trc_giao_k and trc_xc_giao.
   !!
   !! With G = (1/2)(R_i - R_j) x r on the first pair,
   !!
   !!    h1 = -(1/2) <i|(r - R_j) x grad|j> + G(T + V + J - (c/2) K + V_xc),  s1 = G(S),
   !!
   !! and the first-order orbitals U^x solve, for the virtual block,
   !!
   !!    (e_a - e_i) U_ai + W[U]_ai = -(h1 - e_i s1)_ai - W[-s1/2]_ai,
   !!    W[U] = C_vir^T (-(c/2) K[M - M^T]) C_occ,   M = 2 C U C_occ^T,
   !!
   !! with the occupied block fixed at -s1/2 by orthonormality. The field is an imaginary
   !! perturbation: the first-order density is antisymmetric, so it has no Coulomb or
   !! exchange-correlation response. Without exact exchange (c = 0) the equations are a division
   !! by the orbital-energy differences and no two-electron integral of the response is formed.
   !!
   !! The operator, the A - B matrix of the RPA, is the same for the three field directions, so
   !! they are solved in ONE subspace and share every integral pass. It is positive definite
   !! unless the reference is unstable, which the subspace matrix's Cholesky detects.
   !!
   !! MEMORY. On the device: about twenty matrices of nao^2, one block of moment
   !! coefficients (trc_giao, 1 GB at the most) and nine numbers per nucleus. On the host: the
   !! subspace, two vectors of nocc nvir per direction and iteration. COST. The moment
   !! integrals are primitive pairs times nuclei; the field-derivative Coulomb matrix is one MD
   !! Coulomb gradient; the exchange one costs a few exchange builds, and the response one
   !! exchange-only build of three densities per iteration.
   !!
   use pic_types, only: dp
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_eri, only: trc_eri_t, trc_fock_options_t
   use trc_mdj, only: trc_mdj_t
   use trc_giao, only: giao_pair_matrices, giao_nuclear, giao_coulomb, giao_moments, GIAO_LMAX
   use trc_giao_k, only: giao_k_exchange
   use trc_error, only: error_t, ERROR_VALIDATION, ERROR_GENERIC
   use trc_linalg, only: trc_linalg_t
   use trc_decontract, only: trc_decontract_options_t, decontract_options_for_exchange, decontract_expand, &
                             decontract_fold
   use trc_scf_settings, only: trc_scf_options_t, trc_scf_result_t, scf_settings_eri_thresh_env
   use trc_xc, only: trc_xc_response_refuse_reason
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name
   use trc_xc_giao, only: trc_xc_giao_rks
   use trc_dft_grid, only: dft_grid_t, dft_grid_build, dft_grid_options_t
   use trc_sph, only: sph_mo_to_cart, sph_sph_to_cart
   implicit none
   private
   public :: trc_nmr_options_t, trc_nmr_result_t, trc_nmr_run, trc_nmr_refusal, trc_nmr_summary

   real(dp), parameter :: FINE_STRUCTURE = 7.2973525693e-3_dp
   !! CODATA 2018.
   real(dp), parameter :: TO_PPM = FINE_STRUCTURE**2*1.0e6_dp
   real(dp), parameter :: PI = 3.14159265358979323846_dp
   real(dp), parameter :: GAUGE_ARM = 5.0_dp
   !! Bohr: half the separation of the most distant pair whose overlap still matters.
   real(dp), parameter :: LINDEP = 1.0e-10_dp
   !! A new direction this small after orthogonalisation, relative to itself before, is dropped.

   type :: trc_nmr_options_t
      real(dp) :: conv = 1.0e-8_dp
      !! Largest element of the preconditioned residual, in units of the first-order orbital
      !! coefficients. At 1e-8 water and formaldehyde (6-31G*, cc-pVDZ, def2-SVPD) are within
      !! 7e-6 ppm of the equations solved exactly, at 1e-7 within 1e-4 ppm.
      integer :: max_iteration = 60
      integer :: verbose = 0
   end type trc_nmr_options_t

   type :: trc_nmr_result_t
      !! Tensors in ppm, (field, moment, atom); sigma = dia + para. The split between the two
      !! depends on the gauge origin (the coordinate origin, as in pyscf), the sum does not.
      real(dp), allocatable :: sigma(:, :, :)
      real(dp), allocatable :: dia(:, :, :)
      real(dp), allocatable :: para(:, :, :)
      real(dp), allocatable :: isotropic(:)
      real(dp), allocatable :: anisotropy(:)
      logical  :: converged = .false.
      integer  :: iterations = 0
      !! Exchange passes of the response, 0 without exact exchange.
      real(dp) :: residual = 0.0_dp
      character(len=128) :: message = ""
      !! Why `converged` is false.
   end type trc_nmr_result_t

   type :: magnetic_operator_t
      !! gap + W of the module header: the reference it is built on, and its integrals. The
      !! orbital blocks are on the device, mapped on their own.
      real(dp) :: cx = 1.0_dp
      !! Exact-exchange fraction.
      real(dp) :: thresh = 0.0_dp
      type(trc_decontract_options_t) :: decontract
      integer :: nocc = 0
      real(dp), allocatable :: cocc(:, :), cvir(:, :), gap(:, :), eps(:)
      type(trc_eri_t) :: eri
   end type magnetic_operator_t

contains

   function trc_nmr_refusal(b, scf, sopts) result(msg)
      !! Why this reference has no shielding here, or an empty string. `scf` absent asks before
      !! the SCF, of the basis and the settings alone.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in), optional :: scf
      type(trc_scf_options_t), intent(in) :: sopts
      character(len=256) :: msg
      type(trc_xc_functional_t) :: func
      integer :: n

      msg = ""
      if (sopts%unrestricted .or. sopts%frac_occ) then
         msg = "nmr: needs a closed-shell restricted reference (an open shell is not implemented)"
      else if (sopts%df) then
         msg = "nmr: density fitting (--df) is not implemented; the shielding needs exact integrals"
      else if (len_trim(sopts%pcm_model) > 0) then
         msg = "nmr: a continuum solvent (PCM) is not implemented"
      else if (maxval(b%sh_l) > GIAO_LMAX) then
         msg = "nmr: the basis has shells of l = "//to_string(maxval(b%sh_l))//", the integrals stop at d"
      end if
      if (len_trim(msg) == 0 .and. len_trim(sopts%functional) > 0) then
         if (.not. xc_functional_by_name(trim(sopts%functional), func)) then
            msg = "nmr: unknown functional '"//trim(sopts%functional)//"'"
         else if (func%pt2_cos /= 0.0_dp .or. func%pt2_css /= 0.0_dp) then
            msg = "nmr: double hybrids ('"//trim(func%name)//"') are not implemented"
         else
            msg = trc_xc_response_refuse_reason(func, "nmr")
         end if
      end if
      if (len_trim(msg) > 0 .or. .not. present(scf)) return
      n = merge(b%nao_sph, b%nao, b%spherical)
      if (scf%nspin /= 1) then
         msg = "nmr: needs a closed-shell restricted reference (an open shell is not implemented)"
      else if (scf%n_lindep /= 0) then
         msg = "nmr: the reference dropped "//to_string(scf%n_lindep)//" functions for linear dependence, "// &
               "which is not implemented"
      else if (size(scf%cmo, 1) /= n .or. size(scf%cmo, 2) /= n) then
         msg = "nmr: the reference's orbitals are not square in this basis"
      end if
   end function trc_nmr_refusal

   subroutine trc_nmr_run(b, scf, nocc, sopts, la, opts, res, err)
      !! The shielding tensors of every atom of `b` at the converged closed-shell `scf`, whose
      !! doubly occupied orbitals are its first `nocc`. `b` is on the device, `la` initialised.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_linalg_t), intent(inout) :: la
      type(trc_nmr_options_t), intent(in) :: opts
      type(trc_nmr_result_t), intent(out) :: res
      type(error_t), intent(inout) :: err

      type(trc_pairlist_t) :: pl
      type(timer_type) :: clock
      character(len=256) :: msg
      real(dp), allocatable :: c(:, :), d(:, :), h1(:, :, :), s1(:, :, :), dm(:, :, :)
      type(magnetic_operator_t) :: op
      type(trc_xc_functional_t) :: func
      logical :: found
      integer :: ia, x

      msg = trc_nmr_refusal(b, scf, sopts)
      if (len_trim(msg) > 0) then
         call err%set(ERROR_VALIDATION, trim(msg))
         return
      end if
      op%thresh = scf_settings_eri_thresh_env(sopts%eri_thresh)
      op%decontract = sopts%decontract
      op%nocc = nocc
      op%eps = scf%eps(:, 1)
      if (len_trim(sopts%functional) > 0) then
         found = xc_functional_by_name(trim(sopts%functional), func)
         op%cx = func%exx
      end if
      call cartesian_reference(b, scf, c, d)
      call pl%build(b, op%thresh)
      call pl%to_device()
      allocate (h1(b%nao, b%nao, 3), s1(b%nao, b%nao, 3), dm(b%nao, b%nao, 3))
      allocate (res%sigma(3, 3, b%natm), res%dia(3, 3, b%natm), res%para(3, 3, b%natm))
      allocate (res%isotropic(b%natm), res%anisotropy(b%natm))
      !$acc enter data copyin(c, d) create(h1, s1, dm)

      call clock%start()
      call first_order_fock(b, pl, op%thresh, op%decontract, op%cx, d, h1, s1)
      if (len_trim(sopts%functional) > 0) then
         call potential_part(b, scf, sopts, func, d, h1, la, err)
      end if
      call stage_time(opts%verbose, "field-derivative Fock matrix", clock)

      call clock%start()
      op%cocc = c(:, 1:nocc)
      op%cvir = c(:, nocc + 1:)
      !$acc enter data copyin(op%cocc, op%cvir)
      if (.not. err%has_error()) call response_density(b, op, la, h1, s1, opts, dm, res)
      !$acc exit data delete(op%cocc, op%cvir)
      if (.not. res%converged .and. .not. err%has_error()) call err%set(ERROR_GENERIC, trim(res%message))
      call stage_time(opts%verbose, "orbital response ("//to_string(res%iterations)//" passes)", clock)

      if (res%converged) then
         call clock%start()
         call giao_moments(b, pl, .false., 1, d, res%dia)
         call giao_moments(b, pl, .true., 3, dm, res%para)
         call stage_time(opts%verbose, "nuclear-moment integrals", clock)
         do ia = 1, b%natm
            do x = 1, 3
               res%dia(:, x, ia) = TO_PPM*res%dia(:, x, ia)
               res%para(:, x, ia) = TO_PPM*res%para(:, x, ia)
               res%sigma(:, x, ia) = res%dia(:, x, ia) + res%para(:, x, ia)
            end do
            call trc_nmr_summary(res%sigma(:, :, ia), res%isotropic(ia), res%anisotropy(ia))
         end do
         if (any(res%sigma /= res%sigma)) then
            res%converged = .false.
            call err%set(ERROR_GENERIC, "nmr: the shielding tensors are not finite")
         end if
      end if
      !$acc exit data delete(c, d, h1, s1, dm)
      call pl%release()
   end subroutine trc_nmr_run

   subroutine stage_time(verbose, what, clock)
      integer, intent(in) :: verbose
      character(len=*), intent(in) :: what
      type(timer_type), intent(inout) :: clock
      character(len=24) :: text
      call clock%stop()
      if (verbose < 1) return
      write (text, "(f12.3)") clock%get_elapsed_time()
      call global_logger%performance("  nmr: "//what//" "//trim(adjustl(text))//" s")
   end subroutine stage_time

   subroutine cartesian_reference(b, scf, c, d)
      !! The orbitals and the total density over Cartesian functions, on the host. The whole
      !! calculation runs there, whichever functions the SCF used: C_cart = T C_sph.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in) :: scf
      real(dp), allocatable, intent(out) :: c(:, :), d(:, :)
      real(dp), allocatable :: csph(:, :), dsph(:, :)
      csph = scf%cmo(:, :, 1)
      dsph = scf%dmat(:, :, 1)
      if (.not. b%spherical) then
         call move_alloc(csph, c)
         call move_alloc(dsph, d)
         return
      end if
      allocate (c(b%nao, b%nao_sph), d(b%nao, b%nao))
      !$acc enter data copyin(csph, dsph) create(c, d)
      call sph_mo_to_cart(b, b%nao_sph, csph, c)
      call sph_sph_to_cart(b, dsph, d)
      !$acc update self(c, d)
      !$acc exit data delete(csph, dsph, c, d)
   end subroutine cartesian_reference

   ! ---- the first-order Fock matrix -------------------------------------------

   subroutine first_order_fock(b, pl, thresh, decontract, cx, d, h1, s1)
      !! h1 and s1 of the module header, (nao, nao, 3), all arguments on the device.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      real(dp), intent(in) :: thresh, cx
      type(trc_decontract_options_t), intent(in) :: decontract
      real(dp), intent(in) :: d(b%nao, b%nao)
      real(dp), intent(inout) :: h1(b%nao, b%nao, 3), s1(b%nao, b%nao, 3)
      type(trc_eri_t) :: eri
      real(dp) :: reach
      integer :: i

      call zero_vector(3*b%nao*b%nao, h1)
      call giao_pair_matrices(b, pl, -0.5_dp, 1.0_dp, h1, s1)
      call giao_nuclear(b, pl, 1.0_dp, h1)

      ! An engine of its own: its pair list must keep what matters once multiplied by the gauge
      ! factor, which grows with the distance from the origin; the response's need not.
      reach = 1.0_dp
      do i = 1, b%nshell
         reach = max(reach, GAUGE_ARM*(norm2(b%sh_r(:, i)) + GAUGE_ARM))
      end do
      call eri%build(b, thresh/reach, decontract=decontract_options_for_exchange(decontract, cx, 0.0_dp))
      if (eri%dec%active) then
         call split_basis_part()
      else
         call two_electron_part(b, eri, thresh, cx, d, h1)
      end if
      call eri%release()

   contains

      subroutine split_basis_part()
         !! The two-electron part over the engine's split basis, folded back.
         real(dp), allocatable :: dp_split(:, :), hp(:, :, :), one(:, :)
         integer :: x
         allocate (dp_split(eri%pb%nao, eri%pb%nao), hp(eri%pb%nao, eri%pb%nao, 3), one(b%nao, b%nao))
         !$acc enter data create(dp_split, hp, one)
         call decontract_expand(eri%dec, d, dp_split)
         !$acc update self(dp_split)
         call zero_vector(3*eri%pb%nao*eri%pb%nao, hp)
         call two_electron_part(eri%pb, eri, thresh, cx, dp_split, hp)
         do x = 1, 3
            call decontract_fold(eri%dec, hp(:, :, x), one)
            call add_vector(b%nao*b%nao, one, h1(:, :, x))
         end do
         !$acc exit data delete(dp_split, hp, one)
      end subroutine split_basis_part

   end subroutine first_order_fock

   subroutine two_electron_part(b, eri, thresh, cx, d, h)
      !! h += G(J) - (cx/2) (G(K) - G(K)^T) over the engine's working basis `b`.
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(in) :: eri
      real(dp), intent(in) :: thresh, cx
      real(dp), intent(in) :: d(b%nao, b%nao)
      !! On the device, its host copy current (the exchange's density bounds read it).
      real(dp), intent(inout) :: h(b%nao, b%nao, 3)
      type(trc_mdj_t) :: md
      call md%build(b, eri%bins, eri%thresh)
      call giao_coulomb(md, b%nao, d, 1.0_dp, h)
      call md%release()
      if (cx == 0.0_dp) return
      call giao_k_exchange(b, eri%bins, eri%pairs, thresh, d, d, -0.5_dp*cx, h)
   end subroutine two_electron_part

   subroutine potential_part(b, scf, sopts, func, d, h1, la, err)
      !! h1 += G(V_xc) on the SCF's own grid, rebuilt from the settings for a result read back
      !! from a file, which carries none. d and h1 are on the device.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in) :: scf
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_xc_functional_t), intent(in) :: func
      real(dp), intent(in) :: d(b%nao, b%nao)
      real(dp), intent(inout) :: h1(b%nao, b%nao, 3)
      type(trc_linalg_t), intent(inout) :: la
      type(error_t), intent(inout) :: err
      type(trc_xc_grid_t) :: xg
      type(dft_grid_t) :: grid
      type(dft_grid_options_t) :: gopts
      if (allocated(scf%grid_w)) then
         call xg%build(size(scf%grid_w), scf%grid_r, scf%grid_w, b, max_pts=sopts%grid_max_pts)
      else
         gopts%angular_rotation = sopts%grid_rotation
         call dft_grid_build(b%at_r, b%at_elem, grid, err, level=sopts%grid_level, options=gopts)
         if (err%has_error()) return
         call xg%build_from_grid(grid, b, max_pts=sopts%grid_max_pts)
      end if
      call xg%to_device()
      call trc_xc_giao_rks(b, xg, func, d, 1.0_dp, h1, la)
      call xg%release()
   end subroutine potential_part

   ! ---- the response ----------------------------------------------------------

   subroutine response_density(b, op, la, h1, s1, opts, dm, res)
      !! dm(:, :, x) = 2 C U^x C_occ^T, the generator of the first-order density, on the device.
      type(trc_basis_t), intent(in) :: b
      type(magnetic_operator_t), intent(inout) :: op
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: h1(b%nao, b%nao, 3), s1(b%nao, b%nao, 3)
      type(trc_nmr_options_t), intent(in) :: opts
      real(dp), intent(inout) :: dm(b%nao, b%nao, 3)
      type(trc_nmr_result_t), intent(inout) :: res

      real(dp), allocatable :: hvo(:, :, :), svo(:, :, :), uoo(:, :, :), rhs(:, :, :), u(:, :, :), w(:, :, :)
      integer :: nocc, nvir, i, a, x

      nocc = op%nocc
      nvir = size(op%cvir, 2)
      allocate (uoo(nocc, nocc, 3), hvo(nvir, nocc, 3), svo(nvir, nocc, 3))
      allocate (rhs(nvir, nocc, 3), u(nvir, nocc, 3), op%gap(nvir, nocc))
      call to_orbitals(la, op%cvir, op%cocc, h1, hvo)
      call to_orbitals(la, op%cvir, op%cocc, s1, svo)
      call to_orbitals(la, op%cocc, op%cocc, s1, uoo)
      uoo = -0.5_dp*uoo
      do i = 1, nocc
         do a = 1, nvir
            op%gap(a, i) = op%eps(nocc + a) - op%eps(i)
            do x = 1, 3
               rhs(a, i, x) = -(hvo(a, i, x) - op%eps(i)*svo(a, i, x))
            end do
         end do
      end do
      res%converged = .false.
      if (minval(op%gap) <= 0.0_dp) then
         res%message = "nmr: the reference has no gap between occupied and virtual orbitals"
         return
      end if
      if (op%cx == 0.0_dp .or. nvir == 0) then
         do x = 1, 3
            u(:, :, x) = rhs(:, :, x)/op%gap
         end do
         res%converged = .true.
      else
         call op%eri%build(b, op%thresh, decontract=decontract_options_for_exchange(op%decontract, op%cx, 0.0_dp))
         allocate (w(nvir, nocc, 3))
         call exchange_response(b, op, la, op%cocc, uoo, w)
         rhs = rhs - w
         call solve(b, op, la, rhs, opts, u, res)
         call op%eri%release()
      end if
      if (.not. res%converged) return
      do x = 1, 3
         call generator(b%nao, la, op%cocc, uoo(:, :, x), op%cocc, 0.0_dp, dm(:, :, x))
         if (nvir > 0) call generator(b%nao, la, op%cvir, u(:, :, x), op%cocc, 1.0_dp, dm(:, :, x))
      end do
   end subroutine response_density

   subroutine to_orbitals(la, cl, cr, m, out)
      !! out(:, :, x) = cl^T m(:, :, x) cr, m and the orbitals on the device, out on the host.
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cl(:, :), cr(:, :), m(:, :, :)
      real(dp), intent(out) :: out(size(cl, 2), size(cr, 2), size(m, 3))
      real(dp), allocatable :: half(:, :), full(:, :)
      integer :: x
      allocate (half(size(cl, 1), size(cr, 2)), full(size(cl, 2), size(cr, 2)))
      !$acc enter data create(half, full)
      do x = 1, size(m, 3)
         call la%gemm_mat(m(:, :, x), cr, half)
         call la%gemm_mat(cl, half, full, transa="T")
         !$acc update self(full)
         out(:, :, x) = full
      end do
      !$acc exit data delete(half, full)
   end subroutine to_orbitals

   subroutine generator(nao, la, cl, u, cocc, beta, dm)
      !! dm := 2 cl u C_occ^T + beta dm; the orbitals and dm on the device, u on the host.
      integer, intent(in) :: nao
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: beta
      real(dp), intent(in) :: cl(:, :), u(:, :), cocc(:, :)
      real(dp), intent(inout) :: dm(nao, nao)
      real(dp), allocatable :: one(:, :), half(:, :)
      one = u
      allocate (half(nao, size(cocc, 2)))
      !$acc enter data copyin(one) create(half)
      call la%gemm_mat(cl, one, half)
      call la%gemm_mat(half, cocc, dm, transb="T", alpha=2.0_dp, beta=beta)
      !$acc exit data delete(one, half)
   end subroutine generator

   subroutine exchange_response(b, op, la, cl, u, w)
      !! w(:, :, k) = C_vir^T (-(cx/2) K[M - M^T]) C_occ, M = 2 cl u(:, :, k) C_occ^T, for every
      !! vector in one integral pass; u and w on the host, cl one of `op`'s orbital blocks. No
      !! density screening: the solver's corrections shrink, and what a screen drops from them
      !! stays in the residual.
      type(trc_basis_t), intent(in) :: b
      type(magnetic_operator_t), intent(inout) :: op
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cl(:, :), u(:, :, :)
      real(dp), intent(out) :: w(:, :, :)
      real(dp), allocatable :: t(:, :, :), g(:, :, :)
      integer :: k, nv

      nv = size(u, 3)
      allocate (t(b%nao, b%nao, nv), g(b%nao, b%nao, nv))
      !$acc enter data create(t, g)
      do k = 1, nv
         call generator(b%nao, la, cl, u(:, :, k), op%cocc, 0.0_dp, t(:, :, k))
         call antisymmetrize(b%nao, t(:, :, k))
      end do
      call op%eri%fock_folded_many_lent(b, nv, t, g, &
                                        trc_fock_options_t(j_scale=0.0_dp, k_scale=op%cx, density_screen=.false.), &
                                        antisymmetric=.true.)
      call to_orbitals(la, op%cvir, op%cocc, g, w)
      !$acc exit data delete(t, g)
   end subroutine exchange_response

   subroutine antisymmetrize(n, a)
      !! a := a - a^T, exactly antisymmetric, on the device.
      integer,  intent(in) :: n
      real(dp), intent(inout) :: a(n, n)
      integer :: i, j, t
      real(dp) :: s
      ! One flat index over the square; the item with i <= j owns both elements.
      do concurrent(t = 0:n*n - 1) local(i, j, s)
         j = t/n + 1
         i = t - (j - 1)*n + 1
         if (i <= j) then
            s = a(i, j) - a(j, i)
            a(i, j) = s
            a(j, i) = -s
         end if
      end do
   end subroutine antisymmetrize

   subroutine zero_vector(n, a)
      integer,  intent(in) :: n
      real(dp), intent(inout) :: a(n)
      integer :: i
      do concurrent(i = 1:n)
         a(i) = 0.0_dp
      end do
   end subroutine zero_vector

   subroutine add_vector(n, a, c)
      integer,  intent(in) :: n
      real(dp), intent(in) :: a(n)
      real(dp), intent(inout) :: c(n)
      integer :: i
      do concurrent(i = 1:n)
         c(i) = c(i) + a(i)
      end do
   end subroutine add_vector

   subroutine solve(b, op, la, rhs, opts, u, res)
      !! (gap + W) u = rhs for the three directions in one Galerkin subspace, preconditioned by
      !! the gaps. Every iteration adds the directions of the vectors not converged yet and
      !! costs one integral pass.
      type(trc_basis_t), intent(in) :: b
      type(magnetic_operator_t), intent(inout) :: op
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: rhs(:, :, :)
      type(trc_nmr_options_t), intent(in) :: opts
      real(dp), intent(out) :: u(:, :, :)
      type(trc_nmr_result_t), intent(inout) :: res

      integer, parameter :: NDIR = 3
      real(dp), allocatable :: v(:, :, :), av(:, :, :), more(:, :, :), new(:, :, :), r(:, :)
      real(dp), allocatable :: a(:, :), y(:, :)
      real(dp) :: before, after
      real(dp) :: worst(NDIR)
      character(len=80) :: line
      logical :: ok
      integer :: it, m, k, x, j, nnew, pass

      allocate (new(size(op%gap, 1), size(op%gap, 2), NDIR), r(size(op%gap, 1), size(op%gap, 2)))
      allocate (v(size(op%gap, 1), size(op%gap, 2), 0), av(size(op%gap, 1), size(op%gap, 2), 0))
      res%converged = .false.
      u = 0.0_dp
      m = 0
      worst = huge(1.0_dp)
      do x = 1, NDIR
         new(:, :, x) = rhs(:, :, x)/op%gap
         worst(x) = maxval(abs(new(:, :, x)))
      end do
      if (all(worst == 0.0_dp)) then
         res%converged = .true.
         return
      end if
      do it = 1, opts%max_iteration
         ! The preconditioned residuals, orthonormalised (twice) against the subspace and each other.
         nnew = 0
         do x = 1, NDIR
            if (it > 1 .and. worst(x) < opts%conv) cycle
            r = new(:, :, x)
            before = norm2(r)
            if (.not. before > 0.0_dp) cycle
            do pass = 1, 2
               do k = 1, m
                  r = r - sum(v(:, :, k)*r)*v(:, :, k)
               end do
               do k = 1, nnew
                  r = r - sum(new(:, :, k)*r)*new(:, :, k)
               end do
            end do
            after = norm2(r)
            if (.not. after > LINDEP*before) cycle
            nnew = nnew + 1
            new(:, :, nnew) = r/after
         end do
         if (nnew == 0) exit

         allocate (more(size(op%gap, 1), size(op%gap, 2), m + nnew))
         more(:, :, 1:m) = v
         more(:, :, m + 1:m + nnew) = new(:, :, 1:nnew)
         call move_alloc(more, v)
         allocate (more(size(op%gap, 1), size(op%gap, 2), m + nnew))
         more(:, :, 1:m) = av
         call move_alloc(more, av)
         call exchange_response(b, op, la, op%cvir, v(:, :, m + 1:m + nnew), &
                                av(:, :, m + 1:m + nnew))
         do k = m + 1, m + nnew
            av(:, :, k) = av(:, :, k) + op%gap*v(:, :, k)
         end do
         m = m + nnew
         res%iterations = it

         if (allocated(a)) deallocate (a, y)
         allocate (a(m, m), y(m, NDIR))
         do j = 1, m
            do k = 1, m
               a(k, j) = 0.5_dp*(sum(v(:, :, k)*av(:, :, j)) + sum(v(:, :, j)*av(:, :, k)))
            end do
            do x = 1, NDIR
               y(j, x) = sum(v(:, :, j)*rhs(:, :, x))
            end do
         end do
         call cholesky_solve(m, NDIR, a, y, ok)
         if (.not. ok) then
            res%message = "nmr: the magnetic response matrix is not positive definite; the reference is unstable"
            return
         end if
         do x = 1, NDIR
            u(:, :, x) = 0.0_dp
            r = rhs(:, :, x)
            do k = 1, m
               u(:, :, x) = u(:, :, x) + y(k, x)*v(:, :, k)
               r = r - y(k, x)*av(:, :, k)
            end do
            new(:, :, x) = r/op%gap
            worst(x) = maxval(abs(new(:, :, x)))
            ! maxval drops a NaN; the norm keeps it, and a NaN is never converged.
            if (.not. norm2(r) < huge(1.0_dp)) worst(x) = huge(1.0_dp)
         end do
         res%residual = maxval(worst)
         if (opts%verbose > 1) then
            write (line, "('  nmr response ', i4, 3es12.3)") it, worst
            call global_logger%info(trim(line))
         end if
         if (all(worst < opts%conv)) then
            res%converged = .true.
            return
         end if
      end do
      write (res%message, "('nmr: the response did not converge, residual ', es10.2)") maxval(worst)
   end subroutine solve

   pure subroutine cholesky_solve(n, nrhs, a, y, ok)
      !! y := a^-1 y for a small symmetric positive definite matrix; ok = .false. when it is not
      !! one (a NaN included).
      integer,  intent(in) :: n, nrhs
      real(dp), intent(inout) :: a(n, n), y(n, nrhs)
      logical,  intent(out) :: ok
      integer :: i, j, x
      ok = .false.
      do j = 1, n
         a(j, j) = a(j, j) - sum(a(j, 1:j - 1)**2)
         if (.not. a(j, j) > 0.0_dp) return
         a(j, j) = sqrt(a(j, j))
         do i = j + 1, n
            a(i, j) = (a(i, j) - sum(a(i, 1:j - 1)*a(j, 1:j - 1)))/a(j, j)
         end do
      end do
      do x = 1, nrhs
         do i = 1, n
            y(i, x) = (y(i, x) - sum(a(i, 1:i - 1)*y(1:i - 1, x)))/a(i, i)
         end do
         do i = n, 1, -1
            y(i, x) = (y(i, x) - sum(a(i + 1:n, i)*y(i + 1:n, x)))/a(i, i)
         end do
      end do
      ok = .true.
   end subroutine cholesky_solve

   ! ---- the report's two numbers ----------------------------------------------

   pure subroutine trc_nmr_summary(sigma, isotropic, anisotropy)
      !! The isotropic shielding (a third of the trace) and the anisotropy s3 - (s1 + s2)/2 of
      !! the symmetrized tensor's principal values, s3 the one furthest from the isotropic
      !! value: metalquicha's convention, the magnitude of the Haeberlen anisotropy's sign kept.
      real(dp), intent(in)  :: sigma(3, 3)
      real(dp), intent(out) :: isotropic, anisotropy
      real(dp) :: q, scale, det, phi, far
      real(dp) :: s(3, 3), p(3)
      integer :: i
      s = 0.5_dp*(sigma + transpose(sigma))
      isotropic = (s(1, 1) + s(2, 2) + s(3, 3))/3.0_dp
      do i = 1, 3
         s(i, i) = s(i, i) - isotropic
      end do
      q = sum(s**2)
      anisotropy = 0.0_dp
      if (q < tiny(1.0_dp)) return
      ! The principal values of a traceless symmetric 3x3 matrix in closed form.
      scale = sqrt(q/6.0_dp)
      s = s/scale
      det = s(1, 1)*(s(2, 2)*s(3, 3) - s(2, 3)**2) - s(1, 2)*(s(1, 2)*s(3, 3) - s(2, 3)*s(1, 3)) &
            + s(1, 3)*(s(1, 2)*s(2, 3) - s(2, 2)*s(1, 3))
      phi = acos(max(-1.0_dp, min(1.0_dp, 0.5_dp*det)))/3.0_dp
      do i = 1, 3
         p(i) = 2.0_dp*scale*cos(phi + 2.0_dp*PI*real(i - 1, dp)/3.0_dp)
      end do
      far = p(maxloc(abs(p), dim=1))
      ! The three sum to zero, so -(s1 + s2)/2 is half of s3.
      anisotropy = 1.5_dp*far
   end subroutine trc_nmr_summary

end module trc_nmr
