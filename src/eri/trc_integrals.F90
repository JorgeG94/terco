module trc_integrals
   !!
   !! The batched one-electron, multipole, PCM and density-fitting integral
   !! drivers over a `trc_basis_t` and its `trc_pairlist_t`: the host-side entry
   !! points that check the build's angular-momentum ceilings and hand explicit
   !! arrays to the generated kernel drivers, each a single `do concurrent` over
   !! shell pairs. Every argument must already be device-resident.
   !!
   !! An eri-layer module, next to the generated kernels it launches, so that the
   !! SCF, PCM, RI-MP2 and the guesses can call it without depending on the API.
   !! `trc_api` re-exports every public name here.
   !!
   !! RYS ROOT TABLES. The density-fitting kernels read the Rys root tables
   !! (trc_rys_table1..9). Their `declare create` storage does not carry the host
   !! initialiser to the device, so trc_df_2c and trc_df_3c push them
   !! (rys_select_tables_init) before every launch: a few hundred kB of `update
   !! device`, nothing beside a 3c build, and correct whichever device is
   !! current at the time. A host build compiles the push away. The other
   !! drivers here read the Boys table only, which trc_basis_t's `build` pushes.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use trc_tables, only: LMAX
   use trc_rys_select, only: rys_select_tables_init
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_1e_kernels, only: one_e_driver, ONE_E_LMAX
   use trc_1e_grad_kernels, only: one_e_grad_driver, ONE_E_GRAD_LMAX
   use trc_mult_kernels, only: mult_driver, mult_dipole_driver, TRC_NMULT, MULT_LMAX
   use trc_df_kernels, only: df_2c_driver, df_3c_driver, DF_LMAX, DF_LMAX_AUX
   use trc_pcm_kernels, only: pcm_potential_driver, pcm_fock_driver, pcm_matrix_driver, PCM_LMAX, PCM_PAIR_CHUNK
   use trc_pcm_grad_kernels, only: pcm_grad_driver, PCM_GRAD_LMAX
   implicit none
   private
   public :: trc_1e, trc_1e_gradient, trc_multipoles, trc_dipole_trace, trc_df_2c, trc_df_3c
   public :: trc_pcm_potential, trc_pcm_fock, trc_pcm_matrix, PCM_LMAX, PCM_PAIR_CHUNK
   public :: trc_pcm_gradient, PCM_GRAD_LMAX
   public :: TRC_NMULT, MULT_LMAX, integrals_multipole_lmax_refusal

   !
   ! Angular-momentum limits, taken FROM THE GENERATORS rather than restated.
   !
   ! The four-centre ERIs and everything else have different ceilings on
   ! purpose. A four-centre class carries momentum on all four centres, so its
   ! kernels grow as L^4 and (dd|dd) is already 20k lines; the one-electron and
   ! density-fitting classes carry it on two or three, so f and g are
   ! affordable there while they would not be for the ERIs. Splitting the two
   ! is what lets the fitting basis outrank the orbital basis, which is how
   ! fitting bases are normally built.
   !
   ! TRC_MAXL is the limit for THIS module's paths (1e and DF). The
   ! four-centre limit is TRC_LMAX, a preprocessor symbol consumed by
   ! trc_binkernel and its generated kernels; the two do not have to agree.
   !
   integer, parameter, public :: TRC_MAXL = &
      max(ONE_E_LMAX, max(DF_LMAX, DF_LMAX_AUX))

   !
   ! COMPILE-TIME ASSERTION: the one-electron kernels must reach as high as the
   ! four-centre ones.
   !
   ! "The two do not have to agree" above is true only in the direction where
   ! 1e is HIGHER. The other direction is not a limitation, it is a wrong
   ! answer: a build whose four-centre path outranks ONE_E_LMAX accepts a basis
   ! it cannot do one-electron integrals for, and builds H from whatever
   ! one_e_dispatch returns for a key it has no case for. That is a converged
   ! SCF on a wrong Hamiltonian, with no diagnostic anywhere.
   !
   ! It holds today because both ceilings are 2. It is asserted so that raising
   ! one without the other stops the build instead of the science.
   !
   ! Against trc_tables' LMAX and not the TRC_LMAX preprocessor symbol: CMake
   ! defines TRC_LMAX and fpm does not, so referring to it here compiles under
   ! one build system and not the other. trc_tables already carries the
   ! `#ifndef TRC_LMAX / #define TRC_LMAX 2` default and exports the result as
   ! a parameter, which is the value both builds actually use.
   !
   ! Division rather than a zero-size array because a negative extent is legal
   ! Fortran and silently gives an empty array, whereas 1/0 in a constant
   ! expression is a hard error in gfortran, ifx and nvfortran alike.
   !
   integer, parameter, private :: ASSERT_1E_COVERS_ERI = &
      1/merge(1, 0, ONE_E_LMAX >= LMAX)
   ! The 1e, multipole and DF drivers and their per-item routines live in
   ! the four *_driver.inc files under src/inc, included into the kernel modules they dispatch
   ! into: called from here they crossed a module boundary, and stdpar only
   ! inlines within a translation unit.

contains

   subroutine trc_multipoles(b, p, orig, mmat)
      !!
      !! Cartesian multipole moments about `orig`, through the octupole.
      !!
      !! (nao, nao, 39): 3 dipole, 9 quadrupole, 27 octupole, full tensors in
      !! libcint's order with the last index fastest -- what makeEFP's distributed
      !! multipoles consume.
      !!
      !! A separate call from `trc_1e` even though the two share 1-D overlap
      !! tables. Fusing them was tried and put 39 components per class into one
      !! device routine, which NVVM chewed on for over thirty minutes at LMAX=2
      !! against two and a half apart. Both are computed once per geometry, so the
      !! shared tables were never worth it.
      !!
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(in)  :: orig(3)
      real(dp), intent(out) :: mmat(b%nao, b%nao, TRC_NMULT)
      if (maxval(b%sh_l) > MULT_LMAX) error stop &
         "terco: multipole integrals stop at d (MULT_LMAX); this basis has a higher shell"
      call mult_driver(b%nshell, b%nao, b%maxnp, b%sh_l, b%sh_np, b%sh_ao, &
                       b%sh_e, b%sh_c, b%sh_r, p%npair, p%p_i, p%p_j, orig, mmat)
   end subroutine trc_multipoles


   subroutine trc_dipole_trace(b, p, orig, dmat, trace, status)
      !! trace(c) = sum_mn D_mn <m|r_c|n> about `orig`, c = x, y, z, for a symmetric
      !! density, without forming any nao x nao integral array: the multipole
      !! item contracts each shell-pair block with D where it is made, so the
      !! memory is the density and three numbers per pair (`trc_multipoles`
      !! stores 39 nao^2 doubles, 32 GB host and device at nao = 10 000).
      !! `status` is nonzero when the scratch could not be allocated, and `trace`
      !! is then zero; the caller decides what that costs.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(in)  :: orig(3)
      real(dp), intent(in)  :: dmat(b%nao, b%nao)
      real(dp), intent(out) :: trace(3)
      integer, intent(out) :: status
      real(dp), allocatable :: psum(:, :)
      integer :: c
      trace = 0.0_dp
      if (maxval(b%sh_l) > MULT_LMAX) error stop &
         "terco: multipole integrals stop at d (MULT_LMAX); this basis has a higher shell"
      allocate (psum(3, max(p%npair, 1)), stat=status)
      if (status /= 0) return
      psum = 0.0_dp
      !$acc enter data copyin(psum, dmat)
      call mult_dipole_driver(b%nshell, b%nao, b%maxnp, b%sh_l, b%sh_np, b%sh_ao, &
                              b%sh_e, b%sh_c, b%sh_r, p%npair, p%p_i, p%p_j, orig, dmat, psum)
      !$acc update self(psum)
      !$acc exit data delete(psum, dmat)
      do c = 1, 3
         trace(c) = sum(psum(c, :))
      end do
      deallocate (psum)
   end subroutine trc_dipole_trace

   function integrals_multipole_lmax_refusal(b) result(msg)
      !! "" when this build's multipole kernels cover every shell of `b`;
      !! otherwise why not. The static polarizability (CPHF, CPKS) and TDDFT
      !! read the dipole integrals, so they ask this before they start rather
      !! than reaching `trc_multipoles`' `error stop`.
      type(trc_basis_t), intent(in) :: b
      character(len=:), allocatable :: msg
      character(len=*), parameter :: LNAME = "spdfghik"
      integer :: lb
      msg = ""
      if (b%nshell == 0) return
      lb = maxval(b%sh_l)
      if (lb <= MULT_LMAX) return
      msg = "the basis has "//LNAME(lb + 1:lb + 1)//" functions (l = "//to_string(lb)//"), but the multipole "// &
            "(dipole) integrals the response needs stop at "//LNAME(MULT_LMAX + 1:MULT_LMAX + 1)// &
            " (l = "//to_string(MULT_LMAX)//")"
   end function integrals_multipole_lmax_refusal

   subroutine trc_1e(b, p, smat, tmat, vmat)
      !! Overlap, kinetic and nuclear attraction, all three at once.
      type(trc_basis_t), intent(in)  :: b
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(out) :: smat(b%nao, b%nao)
      real(dp), intent(out) :: tmat(b%nao, b%nao)
      real(dp), intent(out) :: vmat(b%nao, b%nao)
      ! one_e_dispatch has no case above ONE_E_LMAX: an f shell in an LMAX=2
      ! build wrote past the driver's block (-fcheck=bounds, Xe/def2-SVP)
      ! and returned garbage S, T and V. The SCF never gets here with such a
      ! basis (it refuses above the four-centre LMAX first); a direct
      ! caller did.
      if (maxval(b%sh_l) > ONE_E_LMAX) error stop &
         "terco: trc_1e: basis above ONE_E_LMAX (rebuild with a higher TERCO_LMAX)"
      call one_e_driver(b%nshell, b%nao, b%natm, b%maxnp, b%sh_l, b%sh_np, &
                        b%sh_ao, b%sh_e, b%sh_c, b%sh_r, b%at_z, b%at_r, &
                        p%npair, p%p_i, p%p_j, smat, tmat, vmat)
   end subroutine trc_1e

   subroutine trc_1e_gradient(b, p, wmat, dmat, grad)
      !!
      !! The one-electron GRADIENT: -W:dS/dR + D:dT/dR + D:dV/dR (basis
      !! derivative on both centres, Hellmann-Feynman on every nucleus),
      !! ADDED into `grad` -- a caller assembling the full analytic gradient
      !! calls this after eri%gradient (which starts `grad` from zero; see its
      !! own header) and before the trivial nuclear-repulsion term, same
      !! convention as trc_scf_grad%trc_scf_gradient. `wmat`/`dmat`/`grad` must
      !! already be device-resident, same as trc_1e's own smat/tmat/vmat.
      !!
      type(trc_basis_t), intent(in)  :: b
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(in)    :: wmat(b%nao, b%nao)
      !! The energy-weighted density, W_mu,nu = sum_i n_i eps_i c_mu,i c_nu,i
      !! (trc_scf_grad.F90's scf_grad_energy_weighted_density builds it).
      real(dp), intent(in)    :: dmat(b%nao, b%nao)
      !! The ordinary density -- the TOTAL one (Da + Db for UHF): T and V
      !! are both linear in the density, so the spin split eri%gradient
      !! needs for its exchange term does not apply here.
      real(dp), intent(inout) :: grad(3, b%natm)
      if (maxval(b%sh_l) > ONE_E_GRAD_LMAX) error stop &
         "terco: trc_1e_gradient: basis above ONE_E_GRAD_LMAX (rebuild with a higher TERCO_LMAX)"
      call one_e_grad_driver(b%nshell, b%nao, b%natm, b%maxnp, b%sh_l, b%sh_np, &
                             b%sh_ao, b%sh_at, b%sh_e, b%sh_c, b%sh_r, b%at_z, b%at_r, &
                             p%npair, p%p_i, p%p_j, wmat, dmat, grad)
   end subroutine trc_1e_gradient

   subroutine trc_pcm_potential(b, p, npts, pts, zeta, dmat, v)
      !!
      !! The polarisable continuum's solute-surface integrals. A surface point
      !! is a normalised s Gaussian of exponent zeta_k**2 centred at pts(:,k);
      !! its potential is erf(zeta_k r)/r, so these are the nuclear-attraction
      !! integrals with that operator in place of 1/r (gen_1e.py's --pcm
      !! kernels). Both Cartesian, both device-resident like trc_1e: b, p, pts,
      !! zeta and the matrix/vector arguments must already be present.
      !!
      !! The pair list's primitive-pair data is what the kernels read, so `p`
      !! must have been built from `b`.
      !!
      !! `v(k) = sum_{mu nu} D_mu,nu <mu| erf(zeta_k|r - pts_k|)/|r - pts_k| |nu>`
      !!
      !! It allocates 8 npts ceil(npair/PCM_PAIR_CHUNK) bytes on the device for partial sums, 16 GB for a million
      !! points and half a million pairs: a caller with many points passes them in blocks sized from that.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      integer, intent(in) :: npts
      real(dp), intent(in)  :: pts(3, npts), zeta(npts)
      real(dp), intent(in)  :: dmat(b%nao, b%nao)
      real(dp), intent(out) :: v(npts)
      if (maxval(b%sh_l) > PCM_LMAX) error stop &
         "terco: trc_pcm_potential: basis above PCM_LMAX (gen_1e.py --pcm --lmax)"
      call pcm_potential_driver(b%nshell, b%nao, b%sh_l, b%sh_ao, b%sh_r, p%npair, p%npp, &
                                p%p_i, p%p_j, p%pp_off, p%pp_n, p%pp_z, p%pp_k, p%pp_p, p%pp_a, &
                                npts, pts, zeta, dmat, v)
   end subroutine trc_pcm_potential

   subroutine trc_pcm_fock(b, p, npts, pts, zeta, q, vmat)
      !! `vmat(mu,nu) += sum_k q_k <mu| erf(zeta_k|r - pts_k|)/|r - pts_k| |nu>` -- ADDS
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      integer, intent(in) :: npts
      real(dp), intent(in)    :: pts(3, npts), zeta(npts), q(npts)
      real(dp), intent(inout) :: vmat(b%nao, b%nao)
      if (maxval(b%sh_l) > PCM_LMAX) error stop &
         "terco: trc_pcm_fock: basis above PCM_LMAX (gen_1e.py --pcm --lmax)"
      call pcm_fock_driver(b%nshell, b%nao, b%sh_l, b%sh_ao, b%sh_r, p%npair, p%npp, &
                           p%p_i, p%p_j, p%pp_off, p%pp_n, p%pp_z, p%pp_k, p%pp_p, p%pp_a, &
                           npts, pts, zeta, q, vmat)
   end subroutine trc_pcm_fock

   subroutine trc_pcm_matrix(b, p, surface_r, zeta, off, k0, x)
      !! The integrals themselves at the points k0 + 1, k0 + 2, ... of `x`'s columns: a column holds the pair list's
      !! blocks one after another, pair ij's after off(ij) functions, the bra function fastest.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(in), contiguous :: surface_r(:, :), zeta(:)
      integer, intent(in) :: off(p%npair)
      integer, intent(in) :: k0
      real(dp), intent(inout), contiguous :: x(:, :)
      if (maxval(b%sh_l) > PCM_LMAX) error stop &
         "terco: trc_pcm_matrix: basis above PCM_LMAX (gen_1e.py --pcm --lmax)"
      call pcm_matrix_driver(b%nshell, b%sh_l, b%sh_r, p%npair, p%npp, &
                             p%p_i, p%p_j, p%pp_off, p%pp_n, p%pp_z, p%pp_k, p%pp_p, p%pp_a, &
                             size(zeta), surface_r, zeta, off, size(x, 1), k0, size(x, 2), x)
   end subroutine trc_pcm_matrix

   subroutine trc_pcm_gradient(b, p, pts, zeta, ptatm, q, dmat, grad)
      !!
      !! The polarisable continuum's surface-integral GRADIENT: +D:dV/dR of
      !! sum_k q_k erf(zeta_k|r - pts_k|)/|r - pts_k|, the basis-centre
      !! derivative (both A and B) and the Hellmann-Feynman-like derivative wrt
      !! each point's own position (bucketed to its parent atom, `ptatm`),
      !! ADDED into `grad` -- same convention as trc_1e_gradient. Needs the
      !! basis's raw primitive data (sh_e, sh_c), not the pair list's
      !! precombined pp_*: the bra/ket shift identity needs each primitive's
      !! own exponent (gen_1e.py's emit_pcm_grad_class).
      !!
      !! `npts` is not a dummy here (tools/archcheck.py's arg-count limit):
      !! `pts`/`zeta`/`ptatm`/`q` are assumed-shape, fine for a plain host
      !! dispatcher that is not itself `!$acc routine seq` -- `size(zeta)`
      !! supplies pcm_grad_driver's own explicit-shape `npts`, unchanged.
      type(trc_basis_t), intent(in) :: b
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(in) :: pts(:, :), zeta(:)
      integer, intent(in) :: ptatm(:)   !! the point's parent atom, 1-based
      real(dp), intent(in) :: q(:)      !! the surface charge at each point
      real(dp), intent(in) :: dmat(b%nao, b%nao)
      !! The ordinary (total) density; linear in V, same reason
      !! trc_1e_gradient's own dmat is the total one.
      real(dp), intent(inout) :: grad(3, b%natm)
      if (maxval(b%sh_l) > PCM_GRAD_LMAX) error stop &
         "terco: trc_pcm_gradient: basis above PCM_GRAD_LMAX (gen_1e.py --pcm-grad --lmax)"
      call pcm_grad_driver(b%nshell, b%nao, b%natm, b%maxnp, b%sh_l, b%sh_np, &
                           b%sh_ao, b%sh_at, b%sh_e, b%sh_c, b%sh_r, &
                           p%npair, p%p_i, p%p_j, size(zeta), pts, zeta, ptatm, q, dmat, grad)
   end subroutine trc_pcm_gradient

   subroutine trc_df_2c(aux, jmat)
      !!
      !! Explicit-shape dummies with the extents passed in, and the extents
      !! declared first. An assumed-shape dummy makes nvfortran walk a descriptor
      !! per launch; reaching through b%component inside the loop does the same.
      !!
      !! (P|Q) over an auxiliary basis.
      type(trc_basis_t), intent(in) :: aux
      real(dp), intent(out) :: jmat(aux%nao, aux%nao)
      ! The DF dispatchers have no case for a class above the ceilings they
      ! were generated for and would leave its block unwritten, silently.
      if (maxval(aux%sh_l) > DF_LMAX_AUX) error stop &
         "terco: trc_df_2c: auxiliary basis above DF_LMAX_AUX (gen_df.py --lmax-aux)"
      call rys_select_tables_init()
      call df_2c_driver(aux%nshell, aux%nao, aux%maxnp, aux%sh_l, aux%sh_np, &
                        aux%sh_ao, aux%sh_e, aux%sh_c, aux%sh_r, jmat)
   end subroutine trc_df_2c


   subroutine trc_df_3c(b, p, aux, tens)
      !! (mu nu|P), the three-index tensor density fitting is built on.
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: p
      real(dp), intent(out) :: tens(b%nao, b%nao, aux%nao)
      ! Same reason as trc_df_2c: no case means an unwritten block, not a stop.
      if (maxval(b%sh_l) > DF_LMAX) error stop &
         "terco: trc_df_3c: orbital basis above DF_LMAX (gen_df.py --lmax)"
      if (maxval(aux%sh_l) > DF_LMAX_AUX) error stop &
         "terco: trc_df_3c: auxiliary basis above DF_LMAX_AUX (gen_df.py --lmax-aux)"
      call rys_select_tables_init()
      call df_3c_driver(b%nshell, b%nao, b%maxnp, b%sh_l, b%sh_ao, b%sh_r, &
                        p%npair, p%npp, p%p_i, p%p_j, p%pp_off, p%pp_n, &
                        p%pp_z, p%pp_k, p%pp_p, p%pp_a, &
                        aux%nshell, aux%nao, aux%maxnp, aux%sh_l, aux%sh_np, &
                        aux%sh_ao, aux%sh_e, aux%sh_c, aux%sh_r, tens)
   end subroutine trc_df_3c

end module trc_integrals
