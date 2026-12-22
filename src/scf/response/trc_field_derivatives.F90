#include "inc/trc_dc_index.inc"
module trc_field_derivatives
   !!
   !! Nuclear derivatives of the dipole moment and of the static polarizability of a closed-shell
   !! Hartree-Fock or Kohn-Sham reference (LDA, GGA, global hybrids), analytic: what infrared
   !! intensities and Raman activities are made of. Nothing here knows about a Hessian or normal
   !! modes (trc_vib_intensities projects these derivatives on them).
   !!
   !! Method: the derivatives of the energy gradient with respect to a uniform electric field, once
   !! (d mu/dR) and twice (d alpha/dR), after Rappoport and Furche, J. Chem. Phys. 126, 201104 (2007),
   !! in the form metalquicha uses. The field enters as + r.F. With D the total density, P = D/2,
   !! U^k the orbital response to r_k, F^k the first-order Fock matrix and G[D] = J - c_x K/2 + f_xc:
   !!
   !!     - d mu_k/dx    = Tr(D^k h^x) - Tr(W^k S^x) + Tr(D r_k^x) + [D^k, D] + d/dx Tr(D^k V_xc[D]) - Z delta
   !!     - d alpha_kl/dx = Tr(D^kl h^x) - Tr(W^kl S^x) + Tr(D^k r_l^x) + Tr(D^l r_k^x) + [D^kl, D] + [D^k, D^l]
   !!                       + d/dx { Tr(D^kl V_xc[D]) + E_xc''[D^k, D^l] }
   !!
   !! where [A, B] is the two-electron derivative Tr(A J^x[B]) - c_x/2 Tr(A K^x[B]) and W^k, W^kl are
   !! the first and second field derivatives of 2 P F P. No nuclear response is solved for: three
   !! first-order and, for Raman, six second-order field responses, whatever the number of atoms.
   !!
   !! Work: one batched CPHF/CPKS solve of 3 and one of 6 right-hand sides, one pass over the
   !! two-electron derivatives with 3 or 9 columns, one XC gradient-response call and one launch for
   !! the dipole derivatives. The one-electron gradient has one density per launch, so it runs 3 or 9
   !! times, a fixed number.
   !!
   !! Memory: about 30 nao^2 doubles on the device for Raman besides the Fock scratch (13 matrices of the
   !! working basis), 41 nao^2 for the moment integrals before the first solve, and 35 nao^2 on the host.
   !!
   !! Grid response is on by default, as in metalquicha: the points and partition weights move with
   !! the nuclei, which makes the result the exact derivative of terco's energy. Off, the XC terms are
   !! the Pulay ones only, pyscf's convention for second derivatives.
   !!
   !! Polarizability components are packed xx, yy, zz, xy, xz, yz.
   use pic_types, only: dp, int32, int64
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_integrals, only: trc_multipoles, trc_1e_gradient, integrals_multipole_lmax_refusal, TRC_NMULT
   use trc_dipole_grad, only: trc_dipole_gradient
   use trc_eri, only: trc_eri_t, trc_fock_options_t, trc_grad_pair_t, eri_grad_lmax_refusal
   use trc_error, only: error_t, ERROR_GENERIC, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name, xc_is_double_hybrid
   use trc_xc, only: trc_xc_fxc_cache_t, trc_xc_fxc_rks_apply_many_lent, trc_xc_kxc_rks_apply, trc_xc_response_refuse_reason
   use trc_xc_grad, only: xc_grad_options
   use trc_xc_grad_response, only: trc_xc_grad_response_many, trc_xc_grad_response_options_t
   use trc_dft_partition, only: dft_partition_options_t
   use trc_step_table, only: step_table_t
   use pic_timer, only: timer_type
   use trc_cphf, only: trc_cphf_options_t, trc_cphf_result_t, trc_cphf_solve_rhf
   use trc_cpks, only: trc_cpks_solve_rks
   use trc_scf_settings, only: trc_scf_options_t, trc_scf_result_t
   use trc_scf_context, only: trc_grid_cache_t
   use trc_tddft, only: trc_tddft_reference_t
   use trc_tddft_run, only: tddft_run_state_t, tddft_run_state_build, tddft_run_state_release
   implicit none
   private

   public :: trc_field_deriv_options_t, trc_field_deriv_result_t
   public :: trc_field_derivatives_run, trc_field_derivatives_rks, trc_field_derivatives_refusal

   integer, parameter :: NPAIR = 6
   integer, parameter, public :: FIELD_PAIR_K(NPAIR) = [1, 2, 3, 1, 1, 2]
   integer, parameter, public :: FIELD_PAIR_L(NPAIR) = [1, 2, 3, 2, 3, 3]
   !! The Cartesian components (k, l) of packed polarizability element 1..6: xx, yy, zz, xy, xz, yz.

   integer, parameter :: ST_INT = 1, ST_FIRST = 2, ST_SECOND = 3, ST_FOCK = 4, ST_ERI = 5, ST_XC = 6, ST_1E = 7
   character(len=24), parameter :: STEP_NAMES(ST_1E) = [character(len=24) :: "dipole integrals", "first-order response", &
                                                    "second-order response", "response Fock, algebra", &
                                                    "two-electron derivative", "xc derivative", "one-electron derivative"]

   type :: trc_field_deriv_options_t
      logical :: raman = .false.
      !! Also the polarizability derivatives. False: the dipole's only.
      logical :: grid_response = .true.
      !! Kohn-Sham only: the grid's points and partition weights follow the nuclei (module header).
      type(dft_partition_options_t) :: partition
      !! The partition the grid was built with, read only with `grid_response`; `trc_field_derivatives_run`
      !! fills it in.
      real(dp) :: conv_residual = 1.0e-9_dp
      !! Residual norm of the response equations.
      integer :: max_iteration = 100
      logical :: verbose = .false.
      !! Log the solver's iterations and the table of timed steps.
   end type trc_field_deriv_options_t

   type :: trc_field_deriv_result_t
      type(error_t) :: err
      !! A refusal or a failed solve; the arrays are then unallocated.
      logical :: has_raman = .false.
      real(dp) :: alpha(3, 3) = 0.0_dp
      !! The static polarizability, bohr^3.
      real(dp), allocatable :: dmu(:, :)
      !! (3, 3 natm): d mu_k/d x_j, atomic units (e); j = 3 (atom - 1) + x.
      real(dp), allocatable :: dalpha(:, :)
      !! (6, 3 natm): d alpha/d x_j, bohr^2, packed xx, yy, zz, xy, xz, yz. Only with `raman`.
      integer, allocatable :: iterations(:)
      !! CG iterations of the 3 first-order, then of the 6 second-order solves.
   end type trc_field_deriv_result_t

   type :: field_state_t
      !! What the steps share. Every array is device-resident while the state lives, mapped on its
      !! own, except the host's dmat; MO matrices are over all orbitals, occupied first.
      type(trc_field_deriv_options_t) :: opts
      type(trc_xc_functional_t) :: func               !! Kohn-Sham only, as `cache`
      type(trc_xc_fxc_cache_t) :: cache
      type(step_table_t) :: steps
      real(dp) :: orig(3) = 0.0_dp                    !! the origin of the dipole integrals
      real(dp), allocatable :: dmat(:, :)             !! (n, n) D, on the host
      integer :: n = 0, nmo = 0, nocc = 0, nvir = 0
      real(dp) :: cx = 1.0_dp
      logical :: dft = .false., raman = .false., mapped = .false.
      real(dp), allocatable :: cmo(:, :), eps(:)
      real(dp), allocatable :: rop(:, :, :)      !! (n, n, 3) the dipole integrals
      real(dp), allocatable :: dk(:, :, :)       !! (n, n, 3) D^k
      real(dp), allocatable :: pk(:, :, :)       !! (nmo, nmo, 3) P^k over the orbitals
      real(dp), allocatable :: fk(:, :, :)       !! (nmo, nmo, 3) F^k over the orbitals
      real(dp), allocatable :: dkl(:, :, :)      !! (n, n, 6) D^kl
      real(dp), allocatable :: pkl(:, :, :)      !! (nmo, nmo, 6) P^kl
      real(dp), allocatable :: gkl(:, :, :)      !! (n, n, 6) F^kl
      real(dp), allocatable :: t1(:, :), t2(:, :)     !! (n, nmo), (nmo, nmo) scratch
   end type field_state_t

contains

   function trc_field_derivatives_refusal(sopts, raman, b) result(msg)
      !! Why IR (or, with `raman`, Raman) derivatives cannot be computed for these settings, or "".
      !! Settings and basis only, so a caller can ask before the SCF.
      type(trc_scf_options_t), intent(in) :: sopts
      logical, intent(in) :: raman
      type(trc_basis_t), intent(in), optional :: b
      character(len=:), allocatable :: msg
      type(trc_xc_functional_t) :: func
      character(len=:), allocatable :: what

      what = merge("Raman activities: ", "IR intensities:   ", raman)
      what = trim(what)//" "
      msg = ""
      if (sopts%df) then
         msg = what//"a density-fitted (--df) reference is not implemented (exact integrals only)"
      else if (len_trim(sopts%pcm_model) > 0) then
         msg = what//"a continuum solvent (PCM) has no field response here"
      else if (len_trim(sopts%functional) > 0) then
         if (.not. xc_functional_by_name(trim(sopts%functional), func)) then
            msg = what//"unknown functional '"//trim(sopts%functional)//"'"
         else if (xc_is_double_hybrid(func)) then
            msg = what//"double hybrids ('"//trim(func%name)//"') are not implemented"
         else
            msg = trim(trc_xc_response_refuse_reason(func, trim(what(1:len_trim(what) - 1))))
         end if
      end if
      if (len(msg) > 0 .or. .not. present(b)) return
      if (.not. allocated(b%sh_l)) return
      msg = integrals_multipole_lmax_refusal(b)
      if (len(msg) == 0) msg = eri_grad_lmax_refusal(b)
      if (len(msg) > 0) msg = what//msg
   end function trc_field_derivatives_refusal

   subroutine trc_field_derivatives_run(b, la, scf, nocc, sopts, opts, res, cache)
      !!
      !! The derivatives of a converged restricted SCF: `scf` as `trc_scf_run` returned it for the
      !! device-resident basis `b` (Cartesian or spherical), `nocc` doubly occupied orbitals and
      !! `sopts` the settings it ran with. The pair list, the integral engine and, unless the SCF's
      !! `cache` is given, the grid are built here and released. The derivatives are first order in
      !! the error of the SCF density: converge it to 1e-9 or so.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_scf_options_t), intent(in) :: sopts
      type(trc_field_deriv_options_t), intent(in) :: opts
      type(trc_field_deriv_result_t), intent(out) :: res
      type(trc_grid_cache_t), intent(inout), optional :: cache
      type(trc_field_deriv_options_t) :: o
      type(tddft_run_state_t) :: state
      character(len=:), allocatable :: msg
      integer :: nsp

      msg = trc_field_derivatives_refusal(sopts, opts%raman, b)
      nsp = merge(b%nao_sph, b%nao, b%spherical)
      if (len(msg) == 0) then
         if (scf%nspin /= 1) then
            msg = "field derivatives: a restricted reference is needed (UHF/UKS is not implemented)"
         else if (scf%n_lindep /= 0) then
            msg = "field derivatives: the reference dropped "//to_string(scf%n_lindep)// &
                  " functions for linear dependence, which is not implemented"
         else if (size(scf%cmo, 1) /= nsp .or. size(scf%cmo, 2) /= nsp) then
            msg = "field derivatives: the reference's orbitals are not square in this basis"
         else if (nocc < 1 .or. nocc >= nsp) then
            msg = "field derivatives: at least one occupied and one virtual orbital are needed"
         end if
      end if
      if (len(msg) > 0) then
         call res%err%set(ERROR_VALIDATION, msg)
         return
      end if

      o = opts
      call tddft_run_state_build(b, scf, nocc, sopts, opts%grid_response, state, res%err, cache)
      if (.not. res%err%has_error()) then
         if (state%dft) o%partition = state%grid%partition
         if (.not. state%dft) then
            call trc_field_derivatives_rks(b, state%pl, state%eri, la, state%ref, o, res)
         else if (state%from_cache) then
            call trc_field_derivatives_rks(b, state%pl, state%eri, la, state%ref, o, res, cache%xg)
         else
            call trc_field_derivatives_rks(b, state%pl, state%eri, la, state%ref, o, res, state%xg)
         end if
      end if
      call tddft_run_state_release(state)
   end subroutine trc_field_derivatives_run

   subroutine trc_field_derivatives_rks(b, pl, eri, la, ref, opts, res, xg)
      !!
      !! The same from its parts: `b` and `pl` device-resident, `eri` built for `b`, `ref` the
      !! converged reference with Cartesian orbitals (nao, nmo), and for Kohn-Sham the SCF's grid
      !! `xg` (built with `build_from_grid` when `opts%grid_response`, with `opts%partition` set).
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_reference_t), intent(in) :: ref
      type(trc_field_deriv_options_t), intent(in) :: opts
      type(trc_field_deriv_result_t), intent(out) :: res
      type(trc_xc_grid_t), intent(in), optional :: xg
      type(field_state_t) :: st
      type(timer_type) :: total

      if (ref%dft .and. .not. present(xg)) then
         call res%err%set(ERROR_VALIDATION, "field derivatives: a functional needs the SCF's xc grid")
         return
      end if
      call total%start()
      call field_state_init(st, b, pl, la, ref, opts)
      if (st%dft) call st%cache%setup(b, xg, ref%func, ref%dmat, la)
      call field_first_order(st, b, eri, la, res, xg)
      if (st%raman .and. .not. res%err%has_error()) then
         call field_second_order(st, b, eri, la, res, xg)
      end if
      if (st%dft) call st%cache%release()
      if (.not. res%err%has_error()) call field_assemble(st, b, pl, eri, la, res, xg)
      call field_state_release(st)
      call total%stop()
      if (opts%verbose .and. .not. res%err%has_error()) call st%steps%report(total%get_elapsed_time(), 0, 1)
   end subroutine trc_field_derivatives_rks

   subroutine field_state_init(st, b, pl, la, ref, opts)
      !! The orbitals and the dipole integrals on the device, and room for the responses.
      type(field_state_t), intent(inout) :: st
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: la
      type(trc_tddft_reference_t), intent(in) :: ref
      type(trc_field_deriv_options_t), intent(in) :: opts
      type(timer_type) :: tc
      real(dp), allocatable :: mmat(:, :, :)
      integer :: npk

      st%n = size(ref%cmo, 1)
      st%nmo = size(ref%cmo, 2)
      st%nocc = ref%nocc
      st%nvir = st%nmo - st%nocc
      st%dft = ref%dft
      st%opts = opts
      st%raman = opts%raman
      st%cx = 1.0_dp
      if (ref%dft) then
         st%func = ref%func
         st%cx = ref%func%exx
      end if
      st%dmat = ref%dmat
      if (allocated(b%at_z) .and. b%natm > 0) then
         ! The results do not depend on the origin; the centroid keeps the moment integrals small.
         st%orig = sum(b%at_r(:, 1:b%natm), dim=2)/real(b%natm, dp)
      else
         st%orig = 0.0_dp
      end if
      call st%steps%init("field", STEP_NAMES)
      st%cmo = ref%cmo
      st%eps = ref%eps(1:st%nmo)
      npk = merge(NPAIR, 0, st%raman)
      allocate (st%rop(st%n, st%n, 3), st%dk(st%n, st%n, 3), st%pk(st%nmo, st%nmo, 3), st%fk(st%nmo, st%nmo, 3))
      allocate (st%dkl(st%n, st%n, npk), st%pkl(st%nmo, st%nmo, npk), st%gkl(st%n, st%n, npk))
      allocate (st%t1(st%n, st%nmo), st%t2(st%nmo, st%nmo))
      !$acc enter data copyin(st%cmo, st%eps) create(st%rop, st%dk, st%pk, st%fk, st%t1, st%t2)
      if (st%raman) then
         !$acc enter data create(st%dkl, st%pkl, st%gkl)
      end if
      st%mapped = .true.

      call st%steps%step_on(la, ST_INT, tc)
      allocate (mmat(st%n, st%n, TRC_NMULT))
      !$acc enter data create(mmat)
      call trc_multipoles(b, pl, st%orig, mmat)
      call field_copy(int(st%n, int64)**2*3, mmat, st%rop)
      !$acc exit data delete(mmat)
      deallocate (mmat)
      call st%steps%step_off(la, ST_INT, tc)
   end subroutine field_state_init

   subroutine field_state_release(st)
      type(field_state_t), intent(inout) :: st
      if (.not. st%mapped) return
      if (st%raman) then
         !$acc exit data delete(st%dkl, st%pkl, st%gkl)
      end if
      !$acc exit data delete(st%cmo, st%eps, st%rop, st%dk, st%pk, st%fk, st%t1, st%t2)
      st%mapped = .false.
   end subroutine field_state_release

   subroutine field_solve(st, b, eri, la, bvec, u, res, xg)
      !! (e_a - e_i) U + A U = -B for every column of `bvec`, in one batch. An unconverged or broken
      !! down solve is an error in `res%err`: its derivatives would look like numbers.
      type(field_state_t), intent(in) :: st
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_grid_t), intent(in), optional :: xg
      real(dp), intent(in), contiguous :: bvec(:, :, :)
      real(dp), intent(inout), contiguous :: u(:, :, :)
      type(trc_field_deriv_result_t), intent(inout) :: res
      type(trc_cphf_options_t) :: copts
      type(trc_cphf_result_t) :: cres
      character(len=:), allocatable :: label

      label = trim(merge("first-order ", "second-order", size(bvec, 3) == 3))
      copts%conv_residual = st%opts%conv_residual
      copts%max_iteration = st%opts%max_iteration
      copts%verbose = st%opts%verbose
      if (st%dft) then
         call trc_cpks_solve_rks(b, eri, la, xg, st%func, st%n, st%nocc, st%nvir, st%cmo, st%eps, st%dmat, &
                                 size(bvec, 3), bvec, u, copts, cres)
      else
         call trc_cphf_solve_rhf(b, eri, la, st%n, st%nocc, st%nvir, st%cmo, st%eps, size(bvec, 3), bvec, u, copts, cres)
      end if
      if (allocated(res%iterations)) then
         res%iterations = [res%iterations, cres%iterations]
      else
         res%iterations = cres%iterations
      end if
      if (.not. cres%converged) then
         call res%err%set(ERROR_GENERIC, "field derivatives: the "//label//" response failed: "//trim(cres%message))
      else
         call global_logger%info("field derivatives: "//label//" response converged in "// &
                                 to_string(maxval(cres%iterations))//" iterations ("//to_string(size(bvec, 3))// &
                                 " right-hand sides)")
      end if
   end subroutine field_solve

   subroutine field_fock(st, b, eri, la, nd, dmats, gmats, xg)
      !! gmats = J - c_x K/2 + f_xc of `nd` symmetric total densities, all device-resident.
      type(field_state_t), intent(in) :: st
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_grid_t), intent(in), optional :: xg
      integer, intent(in) :: nd
      real(dp), intent(in) :: dmats(b%nao, b%nao, nd)
      real(dp), intent(inout) :: gmats(b%nao, b%nao, nd)
      real(dp), allocatable :: work(:), vx(:, :, :)

      allocate (work(eri%fock_work_size(nd)))
      !$acc enter data create(work)
      ! A response density must not drive the screen (trc_cphf's header).
      call eri%fock_resident_many_lent(b, nd, dmats, gmats, &
                                       trc_fock_options_t(j_scale=1.0_dp, k_scale=st%cx, density_screen=.false.), work)
      !$acc exit data delete(work)
      deallocate (work)
      if (.not. st%dft) return
      allocate (vx(b%nao, b%nao, nd))
      !$acc enter data create(vx)
      call trc_xc_fxc_rks_apply_many_lent(b, xg, st%cache, nd, dmats, vx, la=la)
      call field_add(int(b%nao, int64)**2*nd, vx, gmats)
      !$acc exit data delete(vx)
      deallocate (vx)
   end subroutine field_fock

   subroutine field_first_order(st, b, eri, la, res, xg)
      !! U^k, D^k, F^k and the static polarizability.
      type(field_state_t), intent(inout) :: st
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_grid_t), intent(in), optional :: xg
      type(trc_field_deriv_result_t), intent(inout) :: res
      type(timer_type) :: tc
      real(dp), allocatable :: bvec(:, :, :), u(:, :, :), gk(:, :, :)
      integer :: k, l

      allocate (bvec(st%nvir, st%nocc, 3), u(st%nvir, st%nocc, 3))
      !$acc enter data create(bvec, u)
      call st%steps%step_on(la, ST_FIRST, tc)
      do k = 1, 3
         call la%gemm_mat(st%rop(:, :, k), st%cmo, st%t1)
         call la%gemm_mat(st%cmo, st%t1, st%t2, transa="T")
         call field_take_vo(st%nmo, st%nocc, st%nvir, st%t2, bvec(:, :, k))
      end do
      call field_solve(st, b, eri, la, bvec, u, res, xg)
      call st%steps%step_off(la, ST_FIRST, tc)
      if (.not. res%err%has_error()) then
         call st%steps%step_on(la, ST_FOCK, tc)
         do k = 1, 3
            call field_clear(int(st%nmo, int64)**2, st%pk(:, :, k))
            call field_put_vo(st%nmo, st%nocc, st%nvir, u(:, :, k), st%pk(:, :, k))
            call field_to_ao(la, st%cmo, st%pk(:, :, k), st%t1, st%dk(:, :, k))
         end do
         do l = 1, 3
            do k = 1, 3
               res%alpha(k, l) = -la%dot_2d(st%dk(:, :, l), st%rop(:, :, k))
            end do
         end do
         allocate (gk(st%n, st%n, 3))
         !$acc enter data create(gk)
         call field_fock(st, b, eri, la, 3, st%dk, gk, xg)
         call field_add(int(st%n, int64)**2*3, st%rop, gk)
         do k = 1, 3
            call la%gemm_mat(gk(:, :, k), st%cmo, st%t1)
            call la%gemm_mat(st%cmo, st%t1, st%fk(:, :, k), transa="T")
         end do
         !$acc exit data delete(gk)
         deallocate (gk)
         call st%steps%step_off(la, ST_FOCK, tc)
      end if
      !$acc exit data delete(bvec, u)
   end subroutine field_first_order

   subroutine field_second_order(st, b, eri, la, res, xg)
      !! P^kl, D^kl and F^kl. The occupied-occupied and virtual-virtual blocks of P^kl follow from
      !! idempotency, -/+ (P^k P^l + P^l P^k); their Fock response, the k_xc term and the commutators
      !! [F^k, P^l] + [F^l, P^k] drive the virtual-occupied block.
      type(field_state_t), intent(inout) :: st
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_grid_t), intent(in), optional :: xg
      type(trc_field_deriv_result_t), intent(inout) :: res
      type(timer_type) :: tc
      real(dp), allocatable :: bvec(:, :, :), u(:, :, :), dsol(:, :, :), gsol(:, :, :), dpack(:, :, :), vk(:, :, :)
      integer :: m, k, l

      allocate (bvec(st%nvir, st%nocc, NPAIR), u(st%nvir, st%nocc, NPAIR), dsol(st%n, st%n, NPAIR))
      !$acc enter data create(bvec, u, dsol)
      call st%steps%step_on(la, ST_FOCK, tc)
      do m = 1, NPAIR
         k = FIELD_PAIR_K(m)
         l = FIELD_PAIR_L(m)
         call la%gemm_mat(st%pk(:, :, k), st%pk(:, :, l), st%t2)
         call field_idempotent(st%nmo, st%nocc, st%t2, st%pkl(:, :, m))
         call field_to_ao(la, st%cmo, st%pkl(:, :, m), st%t1, st%dkl(:, :, m))
      end do
      call field_fock(st, b, eri, la, NPAIR, st%dkl, st%gkl, xg)
      if (st%dft) then
         ! E_xc'''[D^k, D^l, .], packed D, the D^k, the D^l.
         allocate (dpack(st%n, st%n, 1 + 2*NPAIR), vk(st%n, st%n, NPAIR))
         !$acc update self(st%dk)
         dpack(:, :, 1) = st%dmat
         do m = 1, NPAIR
            dpack(:, :, 1 + m) = st%dk(:, :, FIELD_PAIR_K(m))
            dpack(:, :, 1 + NPAIR + m) = st%dk(:, :, FIELD_PAIR_L(m))
         end do
         call trc_xc_kxc_rks_apply(b, xg, st%func, dpack, vk, res%err, la=la)
         !$acc enter data copyin(vk)
         call field_add(int(st%n, int64)**2*NPAIR, vk, st%gkl)
         !$acc exit data delete(vk)
         deallocate (dpack, vk)
      end if
      do m = 1, NPAIR
         k = FIELD_PAIR_K(m)
         l = FIELD_PAIR_L(m)
         call la%gemm_mat(st%gkl(:, :, m), st%cmo, st%t1)
         call la%gemm_mat(st%cmo, st%t1, st%t2, transa="T")
         call la%gemm_mat(st%fk(:, :, k), st%pk(:, :, l), st%t2, beta=1.0_dp)
         call la%gemm_mat(st%pk(:, :, l), st%fk(:, :, k), st%t2, alpha=-1.0_dp, beta=1.0_dp)
         call la%gemm_mat(st%fk(:, :, l), st%pk(:, :, k), st%t2, beta=1.0_dp)
         call la%gemm_mat(st%pk(:, :, k), st%fk(:, :, l), st%t2, alpha=-1.0_dp, beta=1.0_dp)
         call field_take_vo(st%nmo, st%nocc, st%nvir, st%t2, bvec(:, :, m))
      end do
      call st%steps%step_off(la, ST_FOCK, tc)
      if (.not. res%err%has_error()) then
         call st%steps%step_on(la, ST_SECOND, tc)
         call field_solve(st, b, eri, la, bvec, u, res, xg)
         call st%steps%step_off(la, ST_SECOND, tc)
      end if
      if (.not. res%err%has_error()) then
         call st%steps%step_on(la, ST_FOCK, tc)
         do m = 1, NPAIR
            call field_clear(int(st%nmo, int64)**2, st%t2)
            call field_put_vo(st%nmo, st%nocc, st%nvir, u(:, :, m), st%t2)
            call field_to_ao(la, st%cmo, st%t2, st%t1, dsol(:, :, m))
            call field_add(int(st%nmo, int64)**2, st%t2, st%pkl(:, :, m))
         end do
         call field_add(int(st%n, int64)**2*NPAIR, dsol, st%dkl)
         allocate (gsol(st%n, st%n, NPAIR))
         !$acc enter data create(gsol)
         call field_fock(st, b, eri, la, NPAIR, dsol, gsol, xg)
         call field_add(int(st%n, int64)**2*NPAIR, gsol, st%gkl)
         !$acc exit data delete(gsol)
         deallocate (gsol)
         call st%steps%step_off(la, ST_FOCK, tc)
      end if
      !$acc exit data delete(bvec, u, dsol)
   end subroutine field_second_order

   subroutine field_energy_weighted(st, la, m, w)
      !! `w` (device-resident) = the energy-weighted density of column m: W^k for m = 1..3, W^kl for
      !! m = 4..9. Both are field derivatives of 2 P F P. Writing X = P' eps_occ + P^k F^l + P^l F^k on the
      !! occupied columns (P' the column's own density response), W/2 = X + X^T + P F' P + P^k F P^l + P^l F P^k.
      type(field_state_t), intent(inout) :: st
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: m
      real(dp), intent(inout), contiguous :: w(:, :)
      real(dp), allocatable :: x(:, :), pe(:, :)
      integer :: k, l, j

      allocate (x(st%nmo, st%nmo))
      !$acc enter data create(x)
      if (m <= 3) then
         call field_scale_columns(st%nmo, st%nocc, st%eps, st%pk(:, :, m), x)
         call field_fold_occupied(st%nmo, st%nocc, x, st%fk(:, :, m), st%t2)
      else
         j = m - 3
         k = FIELD_PAIR_K(j)
         l = FIELD_PAIR_L(j)
         allocate (pe(st%nmo, st%nmo))
         !$acc enter data create(pe)
         call field_scale_columns(st%nmo, st%nocc, st%eps, st%pkl(:, :, j), x)
         call la%gemm_mat(st%pk(:, :, k), st%fk(:, :, l), x, beta=1.0_dp)
         call la%gemm_mat(st%pk(:, :, l), st%fk(:, :, k), x, beta=1.0_dp)
         call la%gemm_mat(st%gkl(:, :, j), st%cmo, st%t1)
         call la%gemm_mat(st%cmo, st%t1, pe, transa="T")
         call field_fold_occupied(st%nmo, st%nocc, x, pe, st%t2)
         call field_scale_columns(st%nmo, st%nmo, st%eps, st%pk(:, :, k), pe)
         call la%gemm_mat(pe, st%pk(:, :, l), st%t2, beta=1.0_dp)
         call field_scale_columns(st%nmo, st%nmo, st%eps, st%pk(:, :, l), pe)
         call la%gemm_mat(pe, st%pk(:, :, k), st%t2, beta=1.0_dp)
         !$acc exit data delete(pe)
         deallocate (pe)
      end if
      call field_to_ao(la, st%cmo, st%t2, st%t1, w)
      !$acc exit data delete(x)
   end subroutine field_energy_weighted

   subroutine field_assemble(st, b, pl, eri, la, res, xg)
      !! Contract every response with the derivative integrals. Columns 1..3 are the dipole's,
      !! 4..9 the polarizability's.
      type(field_state_t), intent(inout) :: st
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_eri_t), intent(inout) :: eri
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_grid_t), intent(in), optional :: xg
      type(trc_field_deriv_result_t), intent(inout) :: res
      type(timer_type) :: tc
      real(dp), allocatable :: pool(:, :, :), grad(:, :, :), gc(:, :, :), gdip(:, :, :, :), w(:, :)
      integer :: ncol, nd, m, k, l, iat, x

      ncol = merge(3 + NPAIR, 3, st%raman)
      nd = merge(4, 1, st%raman)
      allocate (pool(st%n, st%n, 1 + ncol), grad(3, b%natm, ncol), gc(3, b%natm, ncol))
      !$acc update self(st%dk)
      pool(:, :, 1) = st%dmat
      pool(:, :, 2:4) = st%dk
      if (st%raman) then
         !$acc update self(st%dkl)
         pool(:, :, 5:4 + NPAIR) = st%dkl
      end if
      ! gradient_pairs wants exact symmetry; the products are symmetric to round-off.
      do m = 1, 1 + ncol
         pool(:, :, m) = 0.5_dp*(pool(:, :, m) + transpose(pool(:, :, m)))
      end do

      call st%steps%step_on(la, ST_ERI, tc)
      call field_two_electron(st, b, eri, ncol, pool, grad, res%err)
      call st%steps%step_off(la, ST_ERI, tc)
      if (res%err%has_error()) return
      if (st%dft) then
         call st%steps%step_on(la, ST_XC, tc)
         call field_xc(st, b, la, xg, ncol, pool, gc, res%err)
         call st%steps%step_off(la, ST_XC, tc)
         if (res%err%has_error()) return
         grad = grad + gc
      end if

      call st%steps%step_on(la, ST_1E, tc)
      allocate (w(st%n, st%n), gdip(3, 3, nd, b%natm))
      gc = 0.0_dp
      !$acc enter data copyin(pool, gc) create(w)
      ! One launch per column, 3 or 9: the generated one-electron gradient kernels take one density.
      do m = 1, ncol
         call field_energy_weighted(st, la, m, w)
         call trc_1e_gradient(b, pl, w, pool(:, :, m + 1), gc(:, :, m))
      end do
      call trc_dipole_gradient(b, pl, st%orig, nd, pool(:, :, 1:nd), gdip)
      !$acc update self(gc)
      !$acc exit data delete(pool, gc, w)
      grad = grad + gc
      call st%steps%step_off(la, ST_1E, tc)

      allocate (res%dmu(3, 3*b%natm))
      do iat = 1, b%natm
         do x = 1, 3
            do k = 1, 3
               res%dmu(k, 3*(iat - 1) + x) = -grad(x, iat, k) - gdip(x, k, 1, iat)
            end do
            res%dmu(x, 3*(iat - 1) + x) = res%dmu(x, 3*(iat - 1) + x) + b%at_z(iat)
         end do
      end do
      if (.not. st%raman) return
      allocate (res%dalpha(NPAIR, 3*b%natm))
      do iat = 1, b%natm
         do x = 1, 3
            do m = 1, NPAIR
               k = FIELD_PAIR_K(m)
               l = FIELD_PAIR_L(m)
               res%dalpha(m, 3*(iat - 1) + x) = -grad(x, iat, 3 + m) - gdip(x, l, 1 + k, iat) - gdip(x, k, 1 + l, iat)
            end do
         end do
      end do
      res%has_raman = .true.
   end subroutine field_assemble

   subroutine field_two_electron(st, b, eri, ncol, pool, grad, err)
      !! [D^k, D] for the dipole's columns, [D^kl, D] + [D^k, D^l] for the polarizability's, in one
      !! pass over the derivative integrals. A cross pair counts both orderings, a pair of a density
      !! with itself one: hence the doubled weights of the diagonal [D^k, D^k].
      type(field_state_t), intent(in) :: st
      type(trc_basis_t), intent(in) :: b
      type(trc_eri_t), intent(inout) :: eri
      integer, intent(in) :: ncol
      real(dp), intent(in) :: pool(:, :, :)
      real(dp), intent(out) :: grad(:, :, :)
      type(error_t), intent(inout) :: err
      type(trc_grad_pair_t) :: pairs(3 + 2*NPAIR)
      real(dp) :: weight
      integer :: m, k, l, np

      do m = 1, ncol
         pairs(m) = trc_grad_pair_t(int(m + 1, int32), 1_int32, int(m, int32), 0.5_dp, 0.25_dp*st%cx)
      end do
      np = ncol
      if (st%raman) then
         do m = 1, NPAIR
            k = FIELD_PAIR_K(m)
            l = FIELD_PAIR_L(m)
            weight = merge(1.0_dp, 0.5_dp, k == l)
            np = np + 1
            pairs(np) = trc_grad_pair_t(int(k + 1, int32), int(l + 1, int32), int(3 + m, int32), &
                                        weight, 0.5_dp*weight*st%cx)
         end do
      end if
      call eri%gradient_pairs(b, pool, pairs(1:np), ncol, grad, err)
   end subroutine field_two_electron

   subroutine field_xc(st, b, la, xg, ncol, pool, grad, err)
      !! The XC terms of every column from one `trc_xc_grad_response_many` call, whose column is
      !! d/dR { Tr(P V_xc[D]) + E_xc''[T, T]/2 }. The mixed E_xc''[D^k, D^l] comes from polarisation:
      !! with T = D^k + D^l its square also holds the two diagonal terms, which columns kk and ll
      !! already carry; P^kl + (P^kk + P^ll)/2 makes the whole extra equal half their sum.
      type(field_state_t), intent(in) :: st
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_xc_grid_t), intent(in) :: xg
      integer, intent(in) :: ncol
      real(dp), intent(in) :: pool(:, :, :)
      real(dp), intent(out) :: grad(:, :, :)
      type(error_t), intent(inout) :: err
      type(trc_xc_grad_response_options_t) :: xo
      real(dp), allocatable :: columns(:, :, :, :)
      integer :: m, k, l

      allocate (columns(st%n, st%n, 2, ncol))
      do m = 1, 3
         columns(:, :, 1, m) = pool(:, :, m + 1)
         columns(:, :, 2, m) = 0.0_dp
      end do
      if (st%raman) then
         do m = 1, NPAIR
            k = FIELD_PAIR_K(m)
            l = FIELD_PAIR_L(m)
            if (k == l) then
               columns(:, :, 1, 3 + m) = pool(:, :, 4 + m)
               columns(:, :, 2, 3 + m) = sqrt(2.0_dp)*pool(:, :, 1 + k)
            else
               ! Packed elements 1..3 are xx, yy, zz: 4 + k is D^kk.
               columns(:, :, 1, 3 + m) = pool(:, :, 4 + m) + 0.5_dp*(pool(:, :, 4 + k) + pool(:, :, 4 + l))
               columns(:, :, 2, 3 + m) = pool(:, :, 1 + k) + pool(:, :, 1 + l)
            end if
         end do
      end if
      xo%gradient = xc_grad_options(grid_response=st%opts%grid_response, partition=st%opts%partition)
      grad = 0.0_dp
      !$acc enter data copyin(grad)
      call trc_xc_grad_response_many(b, la, st%func, xg, st%dmat, columns, grad, xo)
      !$acc update self(grad)
      !$acc exit data delete(grad)
      if (xo%err%has_error()) err = xo%err
      if (st%raman) then
         do m = 4, NPAIR
            k = FIELD_PAIR_K(m)
            l = FIELD_PAIR_L(m)
            grad(:, :, 3 + m) = grad(:, :, 3 + m) - 0.5_dp*(grad(:, :, 3 + k) + grad(:, :, 3 + l))
         end do
      end if
   end subroutine field_xc

   subroutine field_to_ao(la, cmo, p, half, d)
      !! d = 2 C p C^T, the total AO density of a per-spin MO matrix; `half` is (nao, nmo) scratch.
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in), contiguous :: cmo(:, :), p(:, :)
      real(dp), intent(inout), contiguous :: half(:, :), d(:, :)
      call la%gemm_mat(cmo, p, half, alpha=2.0_dp)
      call la%gemm_mat(half, cmo, d, transb="T")
   end subroutine field_to_ao

   ! The elementwise steps between the matrix products, on device-resident arrays.

   subroutine field_copy(n, x, y)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: y(n)
      integer(int64) :: i
      do concurrent(i=1_int64:n)
         y(i) = x(i)
      end do
   end subroutine field_copy

   subroutine field_clear(n, y)
      integer(int64), intent(in) :: n
      real(dp), intent(out) :: y(n)
      integer(int64) :: i
      do concurrent(i=1_int64:n)
         y(i) = 0.0_dp
      end do
   end subroutine field_clear

   subroutine field_add(n, x, y)
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)
      integer(int64) :: i
      do concurrent(i=1_int64:n)
         y(i) = y(i) + x(i)
      end do
   end subroutine field_add

   subroutine field_take_vo(nmo, nocc, nvir, a, v)
      !! The virtual-occupied block of an MO matrix.
      integer, intent(in) :: nmo, nocc, nvir
      real(dp), intent(in) :: a(nmo, nmo)
      real(dp), intent(out) :: v(nvir, nocc)
      integer :: i, j
      do concurrent(j=1:nocc, i=1:nvir)
         v(i, j) = a(nocc + i, j)
      end do
   end subroutine field_take_vo

   subroutine field_put_vo(nmo, nocc, nvir, v, a)
      !! Write `v` into the virtual-occupied block of `a` and its transpose into the other.
      integer, intent(in) :: nmo, nocc, nvir
      real(dp), intent(in) :: v(nvir, nocc)
      real(dp), intent(inout) :: a(nmo, nmo)
      integer :: i, j
      do concurrent(j=1:nocc, i=1:nvir)
         a(nocc + i, j) = v(i, j)
         a(j, nocc + i) = v(i, j)
      end do
   end subroutine field_put_vo

   subroutine field_idempotent(nmo, nocc, pp, a)
      !! a = -(pp + pp^T) on the occupied block, + on the virtual one, zero between them.
      integer, intent(in) :: nmo, nocc
      real(dp), intent(in) :: pp(nmo, nmo)
      real(dp), intent(out) :: a(nmo, nmo)
      integer :: i, j
      do concurrent(j=1:nmo, i=1:nmo)
         a(i, j) = merge(merge(-1.0_dp, 1.0_dp, i <= nocc)*(pp(i, j) + pp(j, i)), 0.0_dp, &
                         (i <= nocc) .eqv. (j <= nocc))
      end do
   end subroutine field_idempotent

   subroutine field_scale_columns(nmo, ncol, eps, p, x)
      !! x(:, j) = eps(j) p(:, j) for the first `ncol` columns, zero beyond them.
      integer, intent(in) :: nmo, ncol
      real(dp), intent(in) :: eps(nmo), p(nmo, nmo)
      real(dp), intent(out) :: x(nmo, nmo)
      integer :: i, j
      do concurrent(j=1:nmo, i=1:nmo)
         x(i, j) = merge(eps(j)*p(i, j), 0.0_dp, j <= ncol)
      end do
   end subroutine field_scale_columns

   subroutine field_fold_occupied(nmo, nocc, x, f, a)
      !! a = x P + P x^T + P f P, P the projector on the occupied orbitals.
      integer, intent(in) :: nmo, nocc
      real(dp), intent(in) :: x(nmo, nmo), f(nmo, nmo)
      real(dp), intent(out) :: a(nmo, nmo)
      integer :: i, j
      do concurrent(j=1:nmo, i=1:nmo)
         a(i, j) = merge(x(i, j), 0.0_dp, j <= nocc) + merge(x(j, i), 0.0_dp, i <= nocc) &
                   + merge(f(i, j), 0.0_dp, i <= nocc .and. j <= nocc)
      end do
   end subroutine field_fold_occupied

end module trc_field_derivatives
