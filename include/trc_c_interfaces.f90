!
! The authoritative Fortran declaration of terco's C ABI -- GENERATED,
! do not edit by hand.
!
! terco is nvfortran and its callers usually are not, so they reach it
! through `bind(c)`. tools/gen_capi_headers.py parses src/api/trc_capi.F90's
! own `bind(c, name=...)` procedures and public TRC_* parameters and
! writes this file and include/terco.h from the same pass, so a Fortran
! caller, a C caller and the library itself cannot drift from each other.
! Regenerate with that script; do not edit the output.
!
! `test/link_gfortran.F90` compiles this file with the project compiler and asserts an
! SCF energy, so a drift anywhere in the chain is a wrong number in terco's
! own test suite before any host code sees it.
!
module trc_c_interfaces
   use, intrinsic :: iso_c_binding
   implicit none
   public

   integer(c_int), parameter :: TRC_OK = 0
   integer(c_int), parameter :: TRC_ERR_NULL = 1
   integer(c_int), parameter :: TRC_ERR_BADARG = 2
   integer(c_int), parameter :: TRC_ERR_UNSUPPORTED = 3
   integer(c_int), parameter :: TRC_ERR_NOCONV = 4
   integer(c_int), parameter :: TRC_ERR_STATE = 5
   integer(c_int), parameter :: TRC_GUESS_CORE = 0
   integer(c_int), parameter :: TRC_GUESS_GWH = 1
   integer(c_int), parameter :: TRC_GUESS_SAD = 2
   integer(c_int), parameter :: TRC_GUESS_GIVEN = 3
   integer(c_int), parameter :: TRC_GUESS_SADQ = 4
   integer(c_int), parameter :: TRC_GUESS_SAP = 5
   integer(c_int), parameter :: TRC_GUESS_PROJECTED = 6
   integer(c_int), parameter :: TRC_GUESS_MINAO = 7
   integer(c_int), parameter :: TRC_HESSIAN_FD = 0
   integer(c_int), parameter :: TRC_HESSIAN_ANALYTIC = 1
   integer(c_int), parameter :: TRC_AO_NORM_SHELL = 0
   integer(c_int), parameter :: TRC_AO_NORM_UNIT = 1
   integer(c_int), parameter :: TRC_TIMING_NAME_MAX = 64
   integer(c_int), parameter :: TRC_SCF_NEVENTS = 10
   integer(c_int), parameter :: TRC_NDIAGNOSTICS = 8
   integer(c_int), parameter :: TRC_ABI_MAJOR = 1
   integer(c_int), parameter :: TRC_ABI_MINOR = 51
   integer(c_int), parameter :: TRC_CONST_BOHR_TO_ANGSTROM = 0
   integer(c_int), parameter :: TRC_CONST_HARTREE_TO_EV = 1
   integer(c_int), parameter :: TRC_CONST_HARTREE_TO_KCALMOL = 2
   integer(c_int), parameter :: TRC_CONST_AMU_TO_ME = 3
   integer(c_int), parameter :: TRC_CONST_KB_SI = 4
   integer(c_int), parameter :: TRC_CONST_NA_SI = 5

   interface

      integer(c_int) function trc_basis_create(nshell, maxnp, l, nprim, exps, coefs, centres, natm, zatm, ratm, handle &
                                               ) bind(c) result(res)
         !!
         !! Build a basis from flat per-shell arrays.
         !!
         !! `centres` is (3, nshell) and `exps`/`coefs` are (maxnp, nshell), both in
         !! Fortran order -- which for C means column-major, i.e. the fastest index is
         !! the first. A C caller writing exps[shell][prim] has it transposed; the
         !! header comment says so rather than the library guessing.
         !!
         import :: c_double, c_int, c_ptr
         implicit none
         integer(c_int), value :: nshell
         integer(c_int), value :: maxnp
         integer(c_int), intent(in) :: l(nshell)
         integer(c_int), intent(in) :: nprim(nshell)
         real(c_double), intent(in) :: exps(maxnp, nshell)
         real(c_double), intent(in) :: coefs(maxnp, nshell)
         real(c_double), intent(in) :: centres(3, nshell)
         integer(c_int), value :: natm
         real(c_double), intent(in) :: zatm(natm)
         real(c_double), intent(in) :: ratm(3, natm)
         type(c_ptr), intent(out) :: handle
      end function trc_basis_create

      integer(c_int) function trc_basis_destroy(handle) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_basis_destroy

      integer(c_int) function trc_basis_nao(handle, nao) bind(c) result(res)
         !! Number of atomic orbitals, so a caller can size its own output buffers.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nao
      end function trc_basis_nao

      integer(c_int) function trc_pairs_create(basis, thresh, handle) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: basis
         real(c_double), value :: thresh
         type(c_ptr), intent(out) :: handle
      end function trc_pairs_create

      integer(c_int) function trc_pairs_destroy(handle) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_pairs_destroy

      integer(c_int) function trc_pairs_count(handle, npair) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: npair
      end function trc_pairs_count

      integer(c_int) function trc_compute_1e(basis, pairs, smat, tmat, vmat) bind(c) result(res)
         !!
         !! S, T and V into caller-provided host buffers of nao*nao each.
         !!
         !! The buffers are host memory and the library copies the result back. A
         !! device-pointer variant belongs here later for a caller already holding
         !! device memory; it is a second entry point, not a flag, because getting
         !! the two confused is a segfault rather than a wrong answer.
         !!
         !! COVARIANT under `basis`'s own ao_norm_kind (set through
         !! trc_set_ao_norm on a context that lent this handle via
         !! trc_context_basis; a raw trc_basis_create* handle is always
         !! TRC_AO_NORM_SHELL and this is then a no-op): S_out = N S N, same
         !! for T and V.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: basis
         type(c_ptr), value :: pairs
         real(c_double), intent(out) :: smat(*)
         real(c_double), intent(out) :: tmat(*)
         real(c_double), intent(out) :: vmat(*)
      end function trc_compute_1e

      integer(c_int) function trc_compute_df2c(aux, jmat) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: aux
         real(c_double), intent(out) :: jmat(*)
      end function trc_compute_df2c

      integer(c_int) function trc_compute_df3c(basis, pairs, aux, tens) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: basis
         type(c_ptr), value :: pairs
         type(c_ptr), value :: aux
         real(c_double), intent(out) :: tens(*)
      end function trc_compute_df3c

      integer(c_int) function trc_basis_create_libcint(atm, natm, bas, nshell, env, nenv, cartesian, handle) bind(c) result(res)
         !!
         !! Build a basis straight from libcint's packed `atm`/`bas`/`env`.
         !!
         !! THIS IS THE ONE A HOST CODE ACTUALLY WANTS. Anything with a libcint
         !! backend already holds these three arrays, so the alternative -- unpacking
         !! them into per-shell arrays on the caller's side and handing those to
         !! `trc_basis_create` -- is a conversion written twice, once here and once in
         !! every caller, with two chances to disagree about normalisation.
         !!
         !! CARTESIAN ONLY. libcint's `bas` carries the angular form in KAPPA_OF and
         !! terco has no spherical transform; a spherical basis silently reinterpreted
         !! as Cartesian gives wrong numbers rather than an error, so the caller is
         !! required to state it and is refused if it is not Cartesian.
         !!
         import :: c_double, c_int, c_ptr
         implicit none
         integer(c_int), intent(in) :: atm(*)
         integer(c_int), value :: natm
         integer(c_int), intent(in) :: bas(*)
         integer(c_int), value :: nshell
         real(c_double), intent(in) :: env(*)
         integer(c_int), value :: nenv
         integer(c_int), value :: cartesian
         type(c_ptr), intent(out) :: handle
      end function trc_basis_create_libcint

      integer(c_int) function trc_basis_maxl(handle, maxl) bind(c) result(res)
         !! Highest angular momentum in the basis, so a caller can decide whether to
         !! use this library at all before it builds anything expensive. The
         !! four-centre kernels stop at d and the caller has to fall back rather than
         !! get a wrong answer.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: maxl
      end function trc_basis_maxl

      integer(c_int) function trc_basis_shell_count(handle, nshell) bind(c) result(res)
         !!
         !! Shell-data accessors. A caller with its own basis-construction path can read back the
         !! shells this handle holds and compare them, so a conversion bug shows up as a wrong
         !! exponent or coefficient rather than a wrong energy later. They work on any basis handle.
         !! Size queries come first: trc_basis_shell_count gives NSHELL, and
         !! trc_basis_shell_max_primitives gives MAXNP.
         !!
         !! The count is of the basis as the caller (or trc_basis_from_json) built it, not split by
         !! decontraction (that split lives in trc_eri_t).
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nshell
      end function trc_basis_shell_count

      integer(c_int) function trc_basis_shell_max_primitives(handle, maxnp) bind(c) result(res)
         !! The second dimension trc_basis_shell_primitives' exps/coefs
         !! buffers need (MAXNP*NSHELL each): the widest shell's own
         !! primitive count, box%b%maxnp -- the same bound
         !! trc_basis_create's own `maxnp` argument sets on the way in.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: maxnp
      end function trc_basis_shell_max_primitives

      integer(c_int) function trc_basis_shell_info(handle, atom, l, nprim) bind(c) result(res)
         !! Per shell, into three caller buffers of trc_basis_shell_count's
         !! own NSHELL: ATOM is the 1-based index into trc_set_molecule's own
         !! atom order (0 for a shell on no atom -- a ghost/probe function;
         !! trc_api.F90's `sh_at`, matched by an exact coordinate hit against
         !! the atom list, same convention as every other 1-based index this
         !! library's own Fortran side uses, e.g. trc_pairlist_t's `p_i`/
         !! `p_j`). L is the angular momentum. NPRIM is the number of
         !! primitives actually retained: `basis_build` drops a primitive
         !! whose coefficient is exactly zero (a dead column of a general-
         !! contraction table) once, when the basis is built, so this is the
         !! count trc_basis_shell_primitives below actually fills, which can
         !! be smaller than whatever the caller's own input table listed for
         !! that shell.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: atom(*)
         integer(c_int), intent(out) :: l(*)
         integer(c_int), intent(out) :: nprim(*)
      end function trc_basis_shell_info

      integer(c_int) function trc_basis_shell_primitives(handle, exps, coefs) bind(c) result(res)
         !! Per-shell exponents and contraction coefficients, each (MAXNP, NSHELL) in column-major
         !! order (the layout trc_basis_create takes). Sized from trc_basis_shell_max_primitives and
         !! trc_basis_shell_count. Primitives past a shell's NPRIM are zero.
         !!
         !! Coefficients: `basis_build` folds libcint's common_fac_sp into the stored coefficient
         !! once (0.282094791773878143 for s, 0.488602511902919921 for p, 1 for l >= 2). This entry
         !! divides that factor back out, which is the exact inverse.
         !!
         !! What this recovers depends on how the basis was built. For trc_basis_create and
         !! trc_basis_create_libcint, the caller's coefficients go to `build` untouched, so the result
         !! is bit-for-bit the caller's input. For trc_set_basis_json, trc_basis_json.F90 first
         !! renormalises each shell to unit primitive and unit contraction self-overlap. Undoing only
         !! common_fac_sp then gives the renormalised coefficient, not the JSON file's literal number.
         !! Exponents are unchanged either way.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: exps(*)
         real(c_double), intent(out) :: coefs(*)
      end function trc_basis_shell_primitives

      integer(c_int) function trc_basis_is_spherical(handle, spherical) bind(c) result(res)
         !! Non-zero if this basis handle's shells are spherical rather than
         !! Cartesian -- box%b%spherical, set by trc_basis_from_json from a
         !! JSON basis's own function_type, the same field trc_is_spherical
         !! reads off a context's current basis (see that entry's own
         !! comment for what it changes downstream). This is the basis-
         !! handle-level answer, for a caller that holds the handle directly
         !! rather than the context it came from -- trc_context_basis hands
         !! out exactly that handle.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: spherical
      end function trc_basis_is_spherical

      integer(c_int) function trc_max_angular_momentum(eri_lmax, df_lmax, df_lmax_aux) bind(c) result(res)
         !! The angular-momentum ceilings THIS build was compiled for, so a host
         !! can check a basis against them instead of hard-coding them: the
         !! four-centre ERIs / SCF (TERCO_LMAX: 2 by default, 3 for f), and the
         !! density-fitting orbital and auxiliary bases (TERCO_DF_LMAX; the
         !! auxiliary one is one higher). Compare with trc_basis_maxl.
         import :: c_int
         implicit none
         integer(c_int), intent(out) :: eri_lmax
         integer(c_int), intent(out) :: df_lmax
         integer(c_int), intent(out) :: df_lmax_aux
      end function trc_max_angular_momentum

      integer(c_int) function trc_multipole_count() bind(c) result(res)
         !! Number of Cartesian multipole components, so a caller can size its buffer
         !! without hardcoding 39 and drifting when the operator order changes.
         !! Named for what it counts rather than `trc_nmult`, which collides with the
         !! parameter of that name it returns.
         import :: c_int
         implicit none
      end function trc_multipole_count

      integer(c_int) function trc_compute_multipoles(basis, pairs, origin, mmat) bind(c) result(res)
         !!
         !! Cartesian multipoles through the octupole about `origin`, into a caller
         !! buffer of nao*nao*trc_nmult(). Component index is slowest, matching the
         !! Fortran (nao, nao, ncomp).
         !!
         !! COVARIANT under `basis`'s own ao_norm_kind, one component at a
         !! time (see trc_compute_1e).
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: basis
         type(c_ptr), value :: pairs
         real(c_double), intent(in) :: origin(3)
         real(c_double), intent(out) :: mmat(*)
      end function trc_compute_multipoles

      integer(c_int) function trc_eri_create(basis, thresh, handle) bind(c) result(res)
         !!
         !! The four-centre ERI object: Schwarz bounds, the binned pair list and the
         !! primitive-pair data, built once per geometry and reused by every Fock
         !! build. This is the expensive handle -- creating one per SCF iteration
         !! would throw away the whole point of the container.
         !!
         !! The four-centre engine for `basis` at screening threshold `thresh`.
         !! TRC_ERR_UNSUPPORTED, and no handle, when the basis has a shell
         !! above this build's four-centre ceiling (trc_max_angular_momentum).
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: basis
         real(c_double), value :: thresh
         type(c_ptr), intent(out) :: handle
      end function trc_eri_create

      integer(c_int) function trc_eri_destroy(handle) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_eri_destroy

      integer(c_int) function trc_fock(eri, basis, dmat, gmat, jfac, kfac, dscreen, omega) bind(c) result(res)
         !!
         !! G = j*J - k*K/2 for one density. Host buffers of nao*nao each.
         !!
         !! `jfac` and `kfac` are passed by value and are NOT optional here: an
         !! optional argument has no C representation, and a caller that wants plain
         !! Hartree-Fock passes 1 and 1. Making them mandatory at the boundary also
         !! means a Kohn-Sham caller cannot forget them and silently get HF.
         !!
         !! CONTRAVARIANT in (dmat), COVARIANT out (gmat), under `basis`'s own
         !! ao_norm_kind: this is GAMESS's own main caller (its Fock/J/K
         !! build, run_Fockbuild's role in hpcchem_driver.src), so it is wired
         !! rather than left at TRC_AO_NORM_SHELL like the entries the "not
         !! wired" list below still names. See fock_scale_in/fock_scale_out
         !! for why SHELL mode still costs nothing extra.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: eri
         type(c_ptr), value :: basis
         real(c_double), intent(in) :: dmat(*)
         real(c_double), intent(out) :: gmat(*)
         real(c_double), value :: jfac
         real(c_double), value :: kfac
         integer(c_int), value :: dscreen
         real(c_double), value :: omega
      end function trc_fock

      integer(c_int) function trc_fock_many(eri, basis, ndens, dmats, gmats, jfac, kfac, dscreen, omega) bind(c) result(res)
         !!
         !! N densities in one pass over the integrals.
         !!
         !! `dmats` and `gmats` are (ndens, nao, nao) with the DENSITY INDEX FASTEST,
         !! which is the layout the kernel wants and not the one a C caller would
         !! guess. Phase 2 measured the alternative: with the density index slowest
         !! the N atomic updates for one (mu,nu) sit nao^2 apart and the batch stops
         !! paying past N = 4. The layout is part of the contract, so it is stated
         !! here rather than transposed silently.
         !!
         !! CONTRAVARIANT in, COVARIANT out, under `basis`'s own ao_norm_kind
         !! -- see capi_fock; the density-index-fastest layout means the
         !! UNIT-mode scaling here is its own small routines
         !! (fock_many_scale_in/out) rather than a reuse of fock_scale_in/out.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: eri
         type(c_ptr), value :: basis
         integer(c_int), value :: ndens
         real(c_double), intent(in) :: dmats(*)
         real(c_double), intent(out) :: gmats(*)
         real(c_double), value :: jfac
         real(c_double), value :: kfac
         integer(c_int), value :: dscreen
         real(c_double), value :: omega
      end function trc_fock_many

      integer(c_int) function trc_fock_nosym(eri, basis, dmat, gmat, dscreen) bind(c) result(res)
         !!
         !! The same build for a density that is NOT symmetric.
         !!
         !! A separate entry point rather than a flag on `trc_fock`, for the reason
         !! the Fortran side gives: the folded eight-fold digestion assumes
         !! D(mu,nu) = D(nu,mu), and a caller that passes an antisymmetric response
         !! density to the folded path gets a plausible wrong answer with no
         !! diagnostic. Two names cannot be confused by accident.
         !!
         !! CONTRAVARIANT in, COVARIANT out, exactly as capi_fock -- the
         !! diagonal congruence ao_norm_scale_cov/fock_scale_in apply does not
         !! care whether `dmat` is symmetric, so nothing here differs from
         !! the symmetric entry beyond which shared routines it reuses.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: eri
         type(c_ptr), value :: basis
         real(c_double), intent(in) :: dmat(*)
         real(c_double), intent(out) :: gmat(*)
         integer(c_int), value :: dscreen
      end function trc_fock_nosym

      integer(c_int) function trc_scf(basis, nalpha, nbeta, functional, grid_level, conv_energy, conv_density, max_iter, dguess, &
                                      verbose, energy, e_xc, dmat, eps, niter) bind(c) result(res)
         !!
         !! The whole SCF: Hartree-Fock when `functional` is empty, Kohn-Sham
         !! otherwise; restricted when nalpha == nbeta, unrestricted otherwise, so
         !! `nspin` is 1 or 2 accordingly and the caller sizes `dmat` and `eps` as
         !! (nao, nao, nspin) and (nao, nspin). `dguess` may be NULL for the core
         !! guess, or point at a (nao, nao, nspin) density -- for a restricted
         !! case the total density, for an unrestricted one alpha then beta.
         !!
         !! `functional` is a NUL-terminated C string; names are the ones
         !! trc_xc_functional knows. `grid_level` is 0 to 9 in metalquicha's sense.
         !! `verbose` non-zero prints one line per iteration -- energy, its change
         !! and the RMS density change -- to standard output, since the iteration
         !! is otherwise invisible to a caller that only sees the final energy.
         !! A non-converged SCF returns TRC_ERR_NOCONV with the last energy and
         !! density filled in, so the caller can decide what that is worth.
         !!
         import :: c_char, c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: basis
         integer(c_int), value :: nalpha
         integer(c_int), value :: nbeta
         character(kind=c_char), intent(in) :: functional(*)
         integer(c_int), value :: grid_level
         real(c_double), value :: conv_energy
         real(c_double), value :: conv_density
         integer(c_int), value :: max_iter
         type(c_ptr), value :: dguess
         integer(c_int), value :: verbose
         real(c_double), intent(out) :: energy
         real(c_double), intent(out) :: e_xc
         real(c_double), intent(out) :: dmat(*)
         real(c_double), intent(out) :: eps(*)
         integer(c_int), intent(out) :: niter
      end function trc_scf

      integer(c_int) function trc_scf_mpi(fcomm, basis, nalpha, nbeta, functional, grid_level, conv_energy, conv_density, &
                                          max_iter, dguess, verbose, energy, e_xc, dmat, eps, niter) bind(c) result(res)
         !!
         !! The same SCF run collectively over a communicator: the Fock build, XC batches and grid are
         !! split across ranks, and every rank returns the identical result. `fcomm` is the Fortran
         !! handle of the communicator, and every rank must call together. Each rank binds its own
         !! device. Any intra-communicator is accepted (see trc_build_comm). -1 is the one-rank SCF.
         !! Without MPI every handle is the single rank.
         !!
         import :: c_char, c_double, c_int, c_ptr
         implicit none
         integer(c_int), value :: fcomm
         type(c_ptr), value :: basis
         integer(c_int), value :: nalpha
         integer(c_int), value :: nbeta
         character(kind=c_char), intent(in) :: functional(*)
         integer(c_int), value :: grid_level
         real(c_double), value :: conv_energy
         real(c_double), value :: conv_density
         integer(c_int), value :: max_iter
         type(c_ptr), value :: dguess
         integer(c_int), value :: verbose
         real(c_double), intent(out) :: energy
         real(c_double), intent(out) :: e_xc
         real(c_double), intent(out) :: dmat(*)
         real(c_double), intent(out) :: eps(*)
         integer(c_int), intent(out) :: niter
      end function trc_scf_mpi

      integer(c_int) function trc_rimp2(fcomm, basis, aux, nfrozen, aux_block, e_os, e_ss) bind(c) result(res)
         !!
         !! RI-MP2 on the orbitals of the last trc_scf (or trc_scf_mpi) on
         !! `basis`, which must have been restricted. `aux` is the auxiliary basis,
         !! made like any other through trc_basis_create*; `nfrozen` doubly
         !! occupied orbitals are left out of the correlation; `aux_block` bounds
         !! the depth of the three-index tensor held at once (0 for all of it).
         !! E_os and E_ss come back separately: MP2 is their sum, SCS and SOS are
         !! weights on them. `fcomm` is ANY intra-communicator's Fortran handle
         !! (see capi_scf_mpi); the occupied orbitals are split over its ranks and
         !! every rank gets the same numbers. -1 runs on one rank in any build.
         !!
         import :: c_double, c_int, c_ptr
         implicit none
         integer(c_int), value :: fcomm
         type(c_ptr), value :: basis
         type(c_ptr), value :: aux
         integer(c_int), value :: nfrozen
         integer(c_int), value :: aux_block
         real(c_double), intent(out) :: e_os
         real(c_double), intent(out) :: e_ss
      end function trc_rimp2

      integer(c_int) function trc_create(handle) bind(c) result(res)
         !! ======================================================================
         !! The context surface
         !! ======================================================================
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), intent(out) :: handle
      end function trc_create

      integer(c_int) function trc_destroy(handle) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_destroy

      integer(c_int) function trc_set_molecule(handle, natm, z, xyz, charge, multiplicity) bind(c) result(res)
         !! Atoms in Bohr, nuclear charges as doubles, atom-major coordinates.
         !! Releases any effective core potential, and an orbital basis loaded
         !! with one attached (it is valence-only and was built for the reduced
         !! charges): load the basis again, which attaches the ECP for the new
         !! molecule. A basis loaded without an ECP is kept, and trc_run_scf
         !! refuses it (TRC_ERR_STATE) if it was built for other charges.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: natm
         real(c_double), intent(in) :: z(*)
         real(c_double), intent(in) :: xyz(*)
         integer(c_int), value :: charge
         integer(c_int), value :: multiplicity
      end function trc_set_molecule

      integer(c_int) function trc_set_elements(handle, natm, elements) bind(c) result(res)
         !! Places a GHOST atom: basis functions but no nucleus and no electrons. `elements(i)`
         !! (1..118) names the element whose basis and grid shape atom `i`. `z(i)` from
         !! trc_set_molecule still drives the physics. A ghost has `z(i) == 0` with `elements(i) >= 1`
         !! (for example a monomer run in its dimer's basis). A normal atom needs no call here, since
         !! trc_set_molecule defaults `elements` to nint(z).
         !!
         !! Call this after trc_set_molecule and before trc_set_basis_json, trc_set_aux_json and
         !! trc_set_jkfit_json, which look the basis up by element. Refused once any of them has run;
         !! call trc_set_molecule again (which resets `elements`) to start over.
         !!
         !! `natm` must match trc_set_molecule's count, in the same order. terco copies `elements`.
         !! Like trc_set_molecule, this invalidates the last result, resets a TRC_GUESS_GIVEN guess to
         !! SAD and releases any --df fit. trc_set_charge and trc_set_geometry keep `elements`.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: natm
         integer(c_int), intent(in) :: elements(*)
      end function trc_set_elements

      integer(c_int) function trc_set_charge(handle, charge, multiplicity) bind(c) result(res)
         !! Changes the electron count on the same molecule and bases. Unlike trc_set_molecule, this
         !! keeps the --df fit: the fit depends on geometry and bases, not on the electron count, so an
         !! ionisation series (N, N+1, N-1, ...) on one handle fits once. The multiplicity check is as
         !! in trc_set_molecule. Whether charge and multiplicity fit the electron count is checked by
         !! trc_run_scf.
         !!
         !! Invalidates the last result. A TRC_GUESS_GIVEN density belongs to the old electron count,
         !! so that guess resets to TRC_GUESS_SAD. Other guess kinds are left as set.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: charge
         integer(c_int), value :: multiplicity
      end function trc_set_charge

      integer(c_int) function trc_set_basis_libcint(handle, atm, natm, bas, nshell, env, nenv, cartesian) bind(c) result(res)
         !! The orbital basis from libcint's packed `atm`/`bas`/`env`.
         !! `cartesian` nonzero builds terco's own Cartesian AO space; zero
         !! tags it spherical (libcint/pyscf order, m = -l..l except p as x,
         !! y, z) -- trc_nao and every SCF-facing entry then size and index
         !! at nao_sph, exactly as for a spherical trc_set_basis_json. A
         !! mismatch against an already-set auxiliary or jkfit basis's own
         !! convention is refused, not coerced.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(in) :: atm(*)
         integer(c_int), value :: natm
         integer(c_int), intent(in) :: bas(*)
         integer(c_int), value :: nshell
         real(c_double), intent(in) :: env(*)
         integer(c_int), value :: nenv
         integer(c_int), value :: cartesian
      end function trc_set_basis_libcint

      integer(c_int) function trc_set_aux_libcint(handle, atm, natm, bas, nshell, env, nenv, cartesian) bind(c) result(res)
         !! The auxiliary (RI-MP2 rifit) basis, same layout and `cartesian`
         !! convention as trc_set_basis_libcint; refused rather than coerced
         !! if it disagrees with the orbital basis already set.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(in) :: atm(*)
         integer(c_int), value :: natm
         integer(c_int), intent(in) :: bas(*)
         integer(c_int), value :: nshell
         real(c_double), intent(in) :: env(*)
         integer(c_int), value :: nenv
         integer(c_int), value :: cartesian
      end function trc_set_aux_libcint

      integer(c_int) function trc_set_basis_arrays(handle, nshell, maxnp, l, nprim, exps, coefs, centres) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nshell
         integer(c_int), value :: maxnp
         integer(c_int), intent(in) :: l(*)
         integer(c_int), intent(in) :: nprim(*)
         real(c_double), intent(in) :: exps(*)
         real(c_double), intent(in) :: coefs(*)
         real(c_double), intent(in) :: centres(*)
      end function trc_set_basis_arrays

      integer(c_int) function trc_set_aux_arrays(handle, nshell, maxnp, l, nprim, exps, coefs, centres) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nshell
         integer(c_int), value :: maxnp
         integer(c_int), intent(in) :: l(*)
         integer(c_int), intent(in) :: nprim(*)
         real(c_double), intent(in) :: exps(*)
         real(c_double), intent(in) :: coefs(*)
         real(c_double), intent(in) :: centres(*)
      end function trc_set_aux_arrays

      integer(c_int) function trc_set_basis_json(handle, path) bind(c) result(res)
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: path(*)
      end function trc_set_basis_json

      integer(c_int) function trc_set_aux_json(handle, path) bind(c) result(res)
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: path(*)
      end function trc_set_aux_json

      integer(c_int) function trc_set_ecp_json(handle, path) bind(c) result(res)
         !! Sets an explicit ECP from a MolSSI BSE JSON file (`ecp_potentials`, `ecp_electrons`), in
         !! place of the one auto-attached from the orbital basis file. Call it before
         !! trc_set_basis_json, which does the attach once the elements are known. The caller still
         !! passes bare atomic numbers to trc_set_molecule. Reduction and electron counting are
         !! internal. trc_set_basis_json refuses (TRC_ERR_BADARG) a basis that is valence-only for an
         !! element without an ECP, or one with a different core count. While this path is set,
         !! trc_set_basis_arrays and trc_set_basis_libcint are refused. trc_set_molecule clears it.
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: path(*)
      end function trc_set_ecp_json

      integer(c_int) function trc_set_method(handle, functional, grid_level) bind(c) result(res)
         !! An empty functional name is Hartree-Fock.
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: functional(*)
         integer(c_int), value :: grid_level
      end function trc_set_method

      integer(c_int) function trc_set_unrestricted(handle, on) bind(c) result(res)
         !! Force UHF/UKS (two independent spin densities) even on a CLOSED
         !! shell (nalpha == nbeta), which otherwise runs restricted --
         !! `trc_scf_options_t%unrestricted`'s own comment, "forced; an open
         !! shell is unrestricted regardless": nalpha /= nbeta already gets
         !! nspin = 2 whether or not this is set, so this only changes
         !! anything on a singlet. `on` nonzero sets it; 0 (the default)
         !! restores restricted-when-closed-shell.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: on
      end function trc_set_unrestricted

      integer(c_int) function trc_set_nlc_grid(handle, grid_level) bind(c) result(res)
         !! Grid level for VV10's nonlocal correlation (default 1, coarser than
         !! the semilocal grid: VV10 is a double sum over its points). Only
         !! used by a functional with VV10, such as wB97X-V.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: grid_level
      end function trc_set_nlc_grid

      integer(c_int) function trc_set_pcm(handle, model, eps, lebedev, radii_scale) bind(c) result(res)
         !!
         !! A polarisable continuum around the molecule for every SCF this context
         !! runs from here on (trc_pcm): `model` is "cpcm" or "iefpcm", or an empty
         !! string to turn it off again. `eps` is the solvent's dielectric constant
         !! and is required (water: 78.3553); there is no solvent-name table, so
         !! nothing is assumed from a name. `lebedev` is the points per atomic
         !! sphere and `radii_scale` the van der Waals radius to cavity radius
         !! factor; 0 for either takes the default (302 and 1.2, pyscf's). Additive:
         !! a context that never calls this runs exactly as before.
         !!
         import :: c_char, c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: model(*)
         real(c_double), value :: eps
         integer(c_int), value :: lebedev
         real(c_double), value :: radii_scale
      end function trc_set_pcm

      integer(c_int) function trc_set_pcm_radii(handle, natm, radii) bind(c) result(res)
         !! Overrides the PCM cavity radii (trc_pcm_radii.F90) with explicit, final per-atom radii in
         !! bohr, in trc_set_molecule's atom order. Use it when a caller's reference used a different
         !! radius table or scale. For example, mqc uses plain Bondi times 1.2, which gives a different
         !! cavity from terco's default (water cpcm/PBE0: E_diel -0.011577 here against -0.010200
         !! there). natm = 0 or a NULL radii clears the override. Otherwise natm must match the atom
         !! count. It is kept across trc_set_charge and cleared by trc_set_molecule. An entry for a
         !! ghost atom is ignored, since a ghost has no PCM sphere.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: natm
         type(c_ptr), value :: radii
      end function trc_set_pcm_radii

      integer(c_int) function trc_pcm_energy(handle, e_diel, q_total, npoints) bind(c) result(res)
         !! The continuum's part of the last SCF: E_diel = q.v/2 (already in
         !! trc_energy's total), the total apparent surface charge, and the
         !! surface points the cavity kept. Zeros when no continuum was set.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: e_diel
         real(c_double), intent(out) :: q_total
         integer(c_int), intent(out) :: npoints
      end function trc_pcm_energy

      integer(c_int) function trc_set_convergence(handle, conv_energy, conv_diis, max_iter, ndiis) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), value :: conv_energy
         real(c_double), value :: conv_diis
         integer(c_int), value :: max_iter
         integer(c_int), value :: ndiis
      end function trc_set_convergence

      integer(c_int) function trc_set_lindep(handle, threshold) bind(c) result(res)
         !! Canonical orthogonalisation threshold: an eigenvalue of S, normalised
         !! to a unit diagonal first (pyscf's `remove_linear_dep_`/ORCA's own
         !! convention -- S itself is not unit-diagonal), below `threshold` is
         !! linear dependence and its direction is dropped from the SCF (and,
         !! for a positive threshold, from the minao guess's projection).
         !! Default 1e-8. A
         !! diffuse basis on a large molecule can need more: GPU4PySCF
         !! converges a def2-TZVPD nitrosamine anion only at 5e-6 (40 functions
         !! dropped). 0 means plain symmetric orthogonalisation in the SCF,
         !! which stops when S is not numerically positive definite; the minao
         !! guess's projection always keeps a floor, so at 0 it uses its own
         !! default (1e-8) rather than none. Takes effect at the next
         !! trc_run_scf.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), value :: threshold
      end function trc_set_lindep

      integer(c_int) function trc_set_screening(handle, thresh) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), value :: thresh
      end function trc_set_screening

      integer(c_int) function trc_set_incremental(handle, on) bind(c) result(res)
         !!
         !! Incremental Fock builds: after the first iteration, G is accumulated
         !! from the density DIFFERENCE, which screens far harder as the SCF
         !! converges (trc_scf_options_t%incremental has the measurements,
         !! trc_scf_incremental the schedule and its error argument; convergence
         !! is declared on a full build only). Nonzero on, the default of the
         !! library and of the terco CLI; 0 off. Not used under trc_set_df.
         !!
         !! Incremental Fock builds, on (nonzero, the default) or off (0): after the
         !! first iteration the two-electron matrix is built from the change in the
         !! density and accumulated, with a full build on the iteration convergence
         !! is declared on (see trc_scf_incremental.F90). Not used with
         !! trc_set_df, whose builds are always full. Takes effect at the next
         !! trc_run_scf.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: on
      end function trc_set_incremental

      integer(c_int) function trc_set_level_shift(handle, shift) bind(c) result(res)
         !! The virtual-orbital level shift, hartree; 0 turns it off.
         !! trc_scf_options_t%level_shift's own comment: F += mu (S - S D S
         !! / occ), applied ONLY WHILE DIIS (AND ADIIS) ARE OFF -- the
         !! damped start before either has engaged (trc_scf_driver.F90's own
         !! "level shift while DIIS and A/EDIIS are off" block). It is a
         !! CONVERGENCE AID for that early phase: once the commutator is
         !! small enough for CDIIS (or ADIIS takes over first), this stops
         !! being applied, however large `shift` is set. To keep the shift on
         !! through DIIS until the commutator falls below a threshold -- the
         !! sense a persistent level shift has in, for instance, a Fukui-ion
         !! deck's convergence recipe -- also set `level_shift_until` with
         !! trc_set_scf_stabilise.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), value :: shift
      end function trc_set_level_shift

      integer(c_int) function trc_set_scf_accel(handle, adiis, ndamp, damp, diis_start) bind(c) result(res)
         !! SCF convergence aids beyond trc_set_convergence and trc_set_level_shift (measurements are in
         !! trc_scf_options_t's comments). `adiis` 1 turns on ADIIS (Hu and Yang) between the damped
         !! start and CDIIS, which helps hard cases where CDIIS stalls near |FDS - SDF| = 1e-2. `ndamp`
         !! is the number of damped steps before DIIS (-1 chooses by spin: 0 closed shell, 4 open).
         !! `damp` is the new-density weight while damping, in (0, 1] (default 0.3). `diis_start` is the
         !! commutator norm below which DIIS may start (-1 by spin). Takes effect at the next trc_run_scf.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: adiis
         integer(c_int), value :: ndamp
         real(c_double), value :: damp
         real(c_double), value :: diis_start
      end function trc_set_scf_accel

      integer(c_int) function trc_set_soscf(handle, enable, soscf_start) bind(c) result(res)
         !! Second-order SCF (trc_scf_options_t%soscf's own comment): once
         !! DIIS brings |FDS - SDF| below `soscf_start`, hand over to a
         !! trust-region Newton step on the orbital rotations
         !! (trc_scf_soscf.F90, ported from metalquicha's mqc_czt_soscf).
         !! Restricted Hartree-Fock only -- refused at the next trc_run_scf
         !! with an open shell, a functional, a continuum solvent, --df or
         !! more than one rank, never run silently as plain DIIS.
         !!
         !!   enable       1 turns --soscf on; 0 off (the default).
         !!   soscf_start  commutator norm at which DIIS hands over; -1 (or
         !!                any value <= 0) for the library's own default
         !!                (1e-2).
         !!
         !! Takes effect at the next trc_run_scf, for every SCF the handle
         !! runs after it.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: enable
         real(c_double), value :: soscf_start
      end function trc_set_soscf

      integer(c_int) function trc_set_scf_stabilise(handle, mom, level_shift_until) bind(c) result(res)
         !! Two aids for small-gap SCFs (charged open shells, a Fukui ion) where CDIIS stalls with the
         !! occupation flipping. Both act on rank 0's eigenproblem alone, so they work with open shells,
         !! functionals, continuum solvents, --df and several ranks.
         !!
         !!   mom                1 occupies by maximum overlap with the previous density, once DIIS
         !!                      starts from a caller-chosen density or |FDS - SDF| < 0.1. 0 (default)
         !!                      is aufbau.
         !!   level_shift_until  keeps the level shift on through DIIS until |FDS - SDF| falls below
         !!                      this. 0 (default) drops it at DIIS start. The shift is dropped for the
         !!                      rest of the run if the commutator does not halve over 10 iterations.
         !!
         !! Takes effect at the next trc_run_scf. With `mom`, a symmetry request of on/auto runs in C1
         !! and a named group is refused. (ABI 1.26.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: mom
         real(c_double), value :: level_shift_until
      end function trc_set_scf_stabilise

      integer(c_int) function trc_set_gdm(handle, on, start, max_rotation) bind(c) result(res)
         !! Geometric direct minimisation (Van Voorhis and Head-Gordon, Mol. Phys. 100, 1713 (2002)),
         !! an L-BFGS minimisation over occupied-virtual rotations that takes over from DIIS once
         !! |FDS - SDF| < `start`. A step is accepted only if the energy does not rise.
         !!
         !!   on            1 turns GDM on; 0 (default) off.
         !!   start         commutator norm at which DIIS hands over; 0 means the default (0.1).
         !!   max_rotation  largest kappa element of one step; 0 means the default (0.2).
         !!
         !! Caveats: GDM keeps the starting occupation, so a poor early start can land on a higher
         !! state (the run warns if the final orbitals are not in aufbau order). It is about 1.8 times
         !! slower than DIIS where DIIS works, so it is an aid for stalled SCFs, not a default. A
         !! 39-atom open-shell cation (UKS wB97X-V/def2-SVP, IEF-PCM) that DIIS left unconverged after
         !! 100 iterations converged in 46, to the same energy on 1, 2 and 3 GPUs. Refused with
         !! fractional occupations and trc_set_soscf. With `on`, a symmetry request of on/auto runs
         !! in C1 and a named group is refused. (ABI 1.27.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: on
         real(c_double), value :: start
         real(c_double), value :: max_rotation
      end function trc_set_gdm

      integer(c_int) function trc_set_df(handle, on) bind(c) result(res)
         !!
         !! Density-fitted J and K (`--df`). Needs a jkfit basis too
         !! (`trc_set_jkfit_json`, separate from `trc_set_aux_json`'s rifit set
         !! because one run can do DF-SCF and RI-MP2 with two different auxiliary
         !! bases) before `trc_run_scf` -- `trc_run_scf` reports that, not this,
         !! since nothing here can tell whether one was already set by the time
         !! this is called.
         !!
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: on
      end function trc_set_df

      integer(c_int) function trc_set_jkfit_json(handle, path) bind(c) result(res)
         !!
         !! The fitting (jkfit) basis for `--df`, a MolSSI BSE JSON file, read for
         !! the molecule already set -- the same file format `trc_set_aux_json`
         !! reads, into a SEPARATE slot (`cx%jb`). Follows the orbital basis's
         !! own convention, exactly `basis_json`'s rule for the rifit (`aux`)
         !! set: Cartesian when the orbital basis is (`force_cartesian`, or an
         !! orbital basis already loaded that is not itself spherical), its own
         !! JSON tag otherwise (def2-universal-jkfit is spherical, matching a
         !! spherical orbital basis -- `trc_scf_df.F90`'s `df_jk_setup` folds it,
         !! see that module's own header). Clears any fit already built on the
         !! previous jkfit basis.
         !!
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: path(*)
      end function trc_set_jkfit_json

      integer(c_int) function trc_set_jkfit_libcint(handle, atm, natm, bas, nshell, env, nenv, cartesian) bind(c) result(res)
         !!
         !! The same fitting basis as `trc_set_jkfit_json`, from libcint's packed
         !! `atm`/`bas`/`env` instead of a JSON file -- the same shape
         !! `trc_set_aux_libcint` takes. `cartesian` zero tags it spherical,
         !! exactly as `basis_libcint` above; refused rather than coerced if it
         !! disagrees with the orbital basis already set (pyscf's `auxmol.cart =
         !! mol.cart`), since there is no file tag here to silently override.
         !!
         !! The --df fitting basis from libcint's packed arrays, the same
         !! shape and `cartesian` convention as trc_set_aux_libcint; refused
         !! rather than coerced if it disagrees with the orbital basis
         !! already set (pyscf's auxmol.cart = mol.cart rule).
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(in) :: atm(*)
         integer(c_int), value :: natm
         integer(c_int), intent(in) :: bas(*)
         integer(c_int), value :: nshell
         real(c_double), intent(in) :: env(*)
         integer(c_int), value :: nenv
         integer(c_int), value :: cartesian
      end function trc_set_jkfit_libcint

      integer(c_int) function trc_set_batching(handle, res) bind(c) result(res_)
         !!
         !! How finely the shell pairs are batched by their Schwarz bound: `res`
         !! buckets per decade. The pre-launch screen admits a pair of batches
         !! when their bounds multiply above the threshold, so a coarse bucket
         !! admits everything within its decade and leaves the rest to the test
         !! inside the kernel, where a rejected quartet has already cost a thread.
         !! Finer buckets catch more before the launch, at more and smaller
         !! batches. 1 is decades and is the default; 4 is the finest the bins are
         !! sized for. Rebuilds the ERI object, as a threshold change does.
         !!
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: res
      end function trc_set_batching

      integer(c_int) function trc_set_force_cartesian(handle, flag) bind(c) result(res)
         !! Force the Cartesian AO space on every basis this context loads
         !! from here on, regardless of what a JSON file's function_type says
         !! (trc_scf_options_t%force_cartesian). `flag` non-zero sets it.
         !!
         !! NOT RETROACTIVE: a basis already loaded (trc_set_basis_json) kept
         !! whichever space it was built in at that call -- the same way
         !! trc_set_ao_norm's own comment describes for a TRC_GUESS_GIVEN
         !! density already copied. Call this BEFORE trc_set_basis_json/
         !! trc_set_aux_json for it to take effect on that basis; a caller
         !! wanting it to also apply to a basis already loaded has to load
         !! the file again.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: flag
      end function trc_set_force_cartesian

      integer(c_int) function trc_set_guess(handle, kind, dguess, nspin) bind(c) result(res)
         !! `kind` one of TRC_GUESS_*. For TRC_GUESS_GIVEN, `dguess` is
         !! (nao, nao, nspin) column-major and is COPIED here; the caller's array
         !! is free afterwards. The basis must be set first for that copy.
         !!
         !! CONTRAVARIANT under trc_set_ao_norm: a density given in
         !! TRC_AO_NORM_UNIT is converted to terco's own shell-normalised
         !! convention here, once, at the copy -- D_terco = N D_given N (see
         !! trc_ao_norm.F90's header; this is the "guess coming IN" direction,
         !! the covariant congruence run forward). Everything downstream of
         !! this copy, including trc_run_scf's own iteration, only ever sees
         !! terco's native convention.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: kind
         type(c_ptr), value :: dguess
         integer(c_int), value :: nspin
      end function trc_set_guess

      integer(c_int) function trc_set_ao_norm(handle, kind) bind(c) result(res)
         !! How this context's AO-indexed C API entries normalise a Cartesian
         !! shell's components: TRC_AO_NORM_SHELL (0, the default -- terco's
         !! own convention, and libcint's) or TRC_AO_NORM_UNIT (1 -- every
         !! component individually normalised to 1, GAMESS's convention; see
         !! trc_ao_norm.F90's header for the closed form and which entries
         !! convert). Defaulting to SHELL means no caller that never calls
         !! this sees any difference from before this entry existed.
         !!
         !! Order-independent of trc_set_basis* and trc_set_aux*: settable before
         !! or after either, and takes effect on whichever basis is present now
         !! and on any set afterwards. NOT retroactive on an already-copied
         !! TRC_GUESS_GIVEN density, though -- that conversion happened once,
         !! at trc_set_guess's own call, under whatever mode was active then;
         !! call this before trc_set_guess if the two must agree.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: kind
      end function trc_set_ao_norm

      integer(c_int) function trc_get_ao_norm(handle, kind) bind(c) result(res)
         !! The AO normalisation this context is set to -- TRC_AO_NORM_SHELL
         !! unless trc_set_ao_norm was called with TRC_AO_NORM_UNIT.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: kind
      end function trc_get_ao_norm

      integer(c_int) function trc_set_comm(handle, fcomm) bind(c) result(res)
         !! `fcomm` is the Fortran handle of ANY intra-communicator the caller
         !! already has open and collective over -- MPI_Comm_c2f from C, or
         !! the integer a Fortran caller holds (mpi_f08's MPI_VAL, or the
         !! legacy `mpi` module's handle directly); -1 means one rank, no MPI.
         !! It need not be MPI_COMM_WORLD: GAMESS, for example, hands this
         !! DDI's compute communicator, whose data-server ranks are not part
         !! of it and never call trc_run_scf/trc_run_rimp2 at all. terco
         !! duplicates whatever `fcomm` names (MPI_Comm_dup) the first time a
         !! run needs it, so every rank of THAT communicator must reach the
         !! run together; the caller keeps ownership of its own communicator,
         !! since only terco's duplicate is ever freed.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: fcomm
      end function trc_set_comm

      integer(c_int) function trc_set_verbose(handle, level) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: level
      end function trc_set_verbose

      integer(c_int) function trc_set_rimp2(handle, nfrozen, aux_block) bind(c) result(res)
         !! `nfrozen` -1 counts the core from the elements; `aux_block` <= 0 is
         !! the whole auxiliary basis at once.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nfrozen
         integer(c_int), value :: aux_block
      end function trc_set_rimp2

      integer(c_int) function trc_set_rccsd(handle, triples, nfrozen, aux_block) bind(c) result(res)
         !! RI-CCSD, and with `triples` 1 the perturbative (T), for
         !! trc_run_rccsd (closed-shell or, on a UHF reference, open-shell); the auxiliary basis is trc_set_aux_json's,
         !! the one RI-MP2 reads. `nfrozen` is the number of frozen core orbitals (of each spin for an unrestricted
         !! reference); -1 counts the core from the elements, as trc_set_rimp2 does. `aux_block`
         !! is the auxiliary functions per three-index block while the integrals
         !! are built; 0 is the whole auxiliary basis at once, and the energy
         !! does not depend on it. These are this method's own settings: RI-MP2's
         !! (trc_set_rimp2) are left as they are. Clears a stored RI-CCSD result.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: triples
         integer(c_int), value :: nfrozen
         integer(c_int), value :: aux_block
      end function trc_set_rccsd

      integer(c_int) function trc_set_rccsd_convergence(handle, conv_energy, conv_amplitude, max_iterations, diis_size &
                                                        ) bind(c) result(res)
         !! The RI-CCSD iteration's stopping rule: it stops as converged when BOTH
         !! the change of the correlation energy between iterations is below
         !! `conv_energy` (Eh) and the largest change of any amplitude is below
         !! `conv_amplitude`. `max_iterations` caps the iterations and `diis_size`
         !! is the DIIS history length (1 switches DIIS off). Each 0 keeps the
         !! default: 1e-8, 1e-6, 100 and 8. A negative, NaN or infinite value is
         !! refused. A run that does not converge returns TRC_ERR_NOCONV.
         !! Clears a stored RI-CCSD result.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), value :: conv_energy
         real(c_double), value :: conv_amplitude
         integer(c_int), value :: max_iterations
         integer(c_int), value :: diis_size
      end function trc_set_rccsd_convergence

      integer(c_int) function trc_set_rccsd_algorithm(handle, ladder, triples_routine, triples_budget_mib) bind(c) result(res)
         !! Chooses the particle-particle ladder form and the (T) routine, and caps the tiled routine's
         !! memory. None of these changes the energy. `ladder`: 0 by operation count, 1 (ac|bd)
         !! integrals in column batches, 2 three-index factors contracted directly. `triples_routine`:
         !! 0 the build default (ijk on device, reference on host), 1 host reference, 2 tiled
         !! virtual-triples (device, slower), 3 ijk occupied-triples (device).
         !!
         !! `triples_budget_mib` is the working-tile size in MiB. The tiled routine takes 48 o^3 bytes
         !! per virtual triple, and ijk takes 24 v^3 bytes per occupied triple. Default 0 gives 1024 MiB
         !! (tiled) or 2048 MiB (ijk), raised to one triple if larger. A budget below one triple makes
         !! (T) refuse after the RI-CCSD converges (TRC_ERR_UNSUPPORTED; the RI-CCSD result stays).
         !! Repacked amplitudes and the ijk integral-slice cache are not governed by the budget. A
         !! negative, NaN, infinite or above-1e12 budget is refused.
         !!
         !! A UHF reference refuses `ladder` 1 or 2 and `triples_routine` 2 or 3. Its default tile is
         !! 2048 MiB, raised to one triple of about 16 v^3 bytes. Clears a stored RI-CCSD result.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: ladder
         integer(c_int), value :: triples_routine
         real(c_double), value :: triples_budget_mib
      end function trc_set_rccsd_algorithm

      integer(c_int) function trc_run_scf(handle) bind(c) result(res)
         !! Needs the molecule and the basis. Builds the guess it was asked for,
         !! runs, keeps everything in the context.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_scf

      integer(c_int) function trc_set_geometry(handle, xyz) bind(c) result(res)
         !! Moves every atom to a new geometry with the same molecule, atom order, charges and
         !! charge/multiplicity. This is the call a geometry optimiser needs between gradients. It
         !! moves the centres of the orbital, auxiliary and jkfit bases in place, then invalidates the
         !! last SCF, gradient, polarizability and Hessian results, the DFT grid cache and the --df fit.
         !!
         !! trc_set_molecule is not a substitute: it leaves already-built bases at their old centres,
         !! which is right only for a new molecule.
         !!
         !! `xyz` is atom-major Bohr (x1 y1 z1 x2 ...), length 3*natm. The caller decides whether a
         !! guess carries over. SAD is unaffected. A TRC_GUESS_GIVEN density or TRC_GUESS_PROJECTED
         !! orbitals are still valid at the new geometry, and projection is what TRC_GUESS_PROJECTED is
         !! for.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(in) :: xyz(*)
      end function trc_set_geometry

      integer(c_int) function trc_run_gradient(handle) bind(c) result(res)
         !! The analytic RHF/UHF nuclear gradient at the converged SCF (trc_scf_gradient). Reuses
         !! `cx%la`. Runs VV10, meta-GGA, LDA/GGA and hybrid functionals (`func` is looked up again with
         !! the SCF's grid settings, since the quadrature must match), PCM, and several ranks (rank 0
         !! computes and broadcasts). `cx%kgrid` is reused only when its settings match.
         !!
         !! Refused: a double hybrid on a meta-GGA base, and RI-MP2 except over a restricted RHF or
         !! LDA/GGA KS reference on one rank (gradient_capability_check).
         !!
         !! After a converged trc_run_rccsd this is the gradient of E_RHF + E_RI-CCSD(T), frozen core
         !! included (ABI 1.39 and 1.41). On water/cc-pVDZ it matches pyscf to within 1e-8 Eh/Bohr. It is
         !! refused (TRC_ERR_UNSUPPORTED, see trc_check_rccsd_gradient) for open shell, Kohn-Sham, ECP,
         !! PCM, an SCF loaded from file, ghost atoms, several ranks, or memory that does not fit. A --df
         !! reference is differentiated with its own fit, made again here (ABI 1.49).
         !!
         !! RI-MP2 and double hybrids: the gradient is that of E_ref + c E_RI-MP2, the energy trc_energy
         !! reports. A --df reference differentiates the fitted SCF. A later trc_run_scf clears the
         !! RI-MP2 result (ABI 1.15 and 1.34 lifted earlier refusals for double hybrids and spherical
         !! bases). PCM: the continuum is rebuilt with the same pcm_* settings, and its gradient terms are
         !! added; with RI-MP2 its charges are those of the reference density alone, and it responds in the
         !! Z-vector (ABI 1.48).
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_gradient

      integer(c_int) function trc_gradient(handle, grad) bind(c) result(res)
         !! (3, natm), Eh/Bohr, column-major (x, y, z fastest, then atom, the
         !! same atom order `trc_set_molecule` was given) -- after a
         !! successful `trc_run_gradient`. NOT AO-indexed data (see
         !! trc_capi.F90's own "AO NORMALISATION" header): a nuclear gradient
         !! is a derivative of the SCF energy, which does not depend on which
         !! AO normalisation convention computed it, so `trc_set_ao_norm`
         !! plays no role here.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: grad(*)
      end function trc_gradient

      integer(c_int) function trc_check_rccsd_gradient(handle) bind(c) result(res)
         !! Whether an RI-CCSD or RI-CCSD(T) gradient (trc_run_scf, trc_run_rccsd,
         !! trc_run_gradient) will be refused for this context's CURRENT
         !! settings, answered before any SCF runs: TRC_OK when nothing known up
         !! front refuses it, otherwise the status and message (trc_message) --
         !! TRC_ERR_STATE without a molecule, a basis or an auxiliary basis;
         !! TRC_ERR_UNSUPPORTED for an open shell or
         !! trc_set_unrestricted (with or without (T)), a functional, an effective core potential,
         !! PCM, an SCF loaded from a file,
         !! symmetry with a named group, l above the derivative kernels'
         !! ceilings (the jkfit basis included, with trc_set_df), a shell on no atom, a frozen core that leaves no
         !! correlated orbital, more than one rank. Collective over
         !! trc_set_comm's communicator. What only a finished run knows
         !! (convergence, dropped functions, the occupation, degeneracies,
         !! memory) is not checked. A geometry optimiser asks this before its
         !! first step (trc_opt_run with trc_opt_set_rccsd).
         !! (ABI 1.39; (T) accepted since 1.41; trc_set_df accepted since 1.49.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_check_rccsd_gradient

      integer(c_int) function trc_check_rimp2_gradient(handle) bind(c) result(res)
         !! Whether an RI-MP2/double-hybrid gradient (trc_run_scf, trc_run_rimp2,
         !! trc_run_gradient) will be refused for this context's CURRENT
         !! settings, answered from the settings alone, before any SCF runs:
         !! TRC_OK when nothing known up front refuses it, otherwise the status
         !! and message (trc_message) trc_run_rimp2 or trc_run_gradient would
         !! give -- no auxiliary basis, l above this build's kernels, a
         !! reference outside the gradient's scope (unrestricted, a
         !! spin-component-scaled double hybrid, a functional with no CPKS
         !! kernel), more than one rank. A geometry optimiser asks this before
         !! its first step (trc_opt_run with trc_opt_set_rimp2): a refusal
         !! there would otherwise reach DL-FIND, whose only answer to a failed
         !! evaluation is `error stop`. What only a finished SCF knows
         !! (functions dropped by canonical orthogonalisation, trc_set_lindep)
         !! is not, and cannot be, checked here.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_check_rimp2_gradient

      integer(c_int) function trc_set_hessian_step(handle, step) bind(c) result(res)
         !! The Cartesian displacement trc_run_hessian's central differences
         !! use, in Bohr; must be positive. Default 0.005: its truncation
         !! error, about 1e-5 Eh/Bohr^2 on water/STO-3G, sits well above the
         !! SCF noise trc_run_hessian's tightened convergence leaves.
         !! Unchanged until this is called. Invalidates the last
         !! trc_run_hessian result (a Hessian at the OLD step is not a
         !! Hessian at the new one), not the SCF/gradient it is built from.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), value :: step
      end function trc_set_hessian_step

      integer(c_int) function trc_hessian_step(handle, step) bind(c) result(res)
         !! The displacement trc_run_hessian would use (or last used) --
         !! trc_set_hessian_step's own default or override.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: step
      end function trc_hessian_step

      integer(c_int) function trc_set_hessian_method(handle, method) bind(c) result(res)
         !! How trc_run_hessian computes the Hessian: TRC_HESSIAN_FD (0, the default), central
         !! differences of the analytic gradient, for everything that has one; or
         !! TRC_HESSIAN_ANALYTIC (1), the coupled-perturbed equations, for Hartree-Fock and every
         !! functional, restricted or unrestricted, and RI-MP2 over a closed-shell reference with
         !! four-centre integrals: Hartree-Fock, or an LDA or GGA with or without global exact
         !! exchange, the double hybrids among them (after trc_run_rimp2). trc_set_df is covered for
         !! Hartree-Fock and Kohn-Sham without RI-MP2. An effective core potential is covered for basis
         !! functions up to f, over f ones with projected channels up to f; a PCM for all of these (ABI 1.48).
         !! One rank. Invalidates the last Hessian.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: method
      end function trc_set_hessian_method

      integer(c_int) function trc_hessian_method(handle, method) bind(c) result(res)
         !! The method trc_run_hessian would use (or last used), trc_set_hessian_method's.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: method
      end function trc_hessian_method

      integer(c_int) function trc_run_hessian(handle) bind(c) result(res)
         !! The Cartesian Hessian at the converged SCF, by the method trc_set_hessian_method chose.
         !! TRC_HESSIAN_ANALYTIC solves the coupled-perturbed equations (one rank; what it does
         !! not cover is TRC_ERR_UNSUPPORTED, never a silent fallback; so is a device without room
         !! for it, and a CPHF that stops short is TRC_ERR_NOCONV). A functional's
         !! integration grid is held fixed, as in most programs: the frequencies differ from the
         !! finite difference's, whose grid moves, by what the grid leaves unconverged. An SCF
         !! that stopped above a commutator of 1e-7, as the default conv_diis allows, is first continued
         !! from its own density: that replaces the energy, orbitals and density and drops the stored
         !! gradient. If it does not converge the status is trc_run_scf's and the context holds that run.
         !! The rest of this comment is about the default, TRC_HESSIAN_FD.
         !!
         !! Finite-difference Cartesian Hessian from the analytic gradient, central differences at
         !! trc_set_hessian_step's h (default 0.005 Bohr) around the converged SCF:
         !!
         !!   H[k,j] = (g_j(x + h e_k) - g_j(x - h e_k)) / (2h)     Eh/Bohr^2
         !!
         !! then symmetrised. This is 6N displaced SCF+gradient runs, plus one to restore the reference.
         !!
         !! Refused before any displacement: no converged SCF (TRC_ERR_STATE); several ranks (no rank
         !! split yet); anything trc_run_gradient would refuse, via the same check; a
         !! non-positive step. With PCM the cavity is rebuilt at every displacement.
         !!
         !! With an RI-MP2 result, every displaced SCF is followed by trc_run_rimp2, so the Hessian is
         !! that of E_ref + c E_RI-MP2. (ABI 1.19: this was refused before.)
         !!
         !! FD noise is about (gradient error)/(2h), so the displaced SCFs use the tighter of the
         !! caller's and HESSIAN_MAX_CONV_ENERGY / HESSIAN_MAX_CONV_DIIS. Those settings are restored
         !! afterwards. Each displaced SCF warm-starts from this run's converged density, so no drift
         !! builds up over 6N points. The guess kind and density are restored too.
         !!
         !! A failed displaced SCF or gradient stops the loop with its status and leaves the Hessian
         !! unset. The reference SCF is then re-run, so cx%res and cx%grad are as an ordinary
         !! trc_run_scf leaves them. trc_hessian reads the result out.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_hessian

      integer(c_int) function trc_hessian(handle, hess) bind(c) result(res)
         !! (3*natm, 3*natm), Eh/Bohr^2, column-major, row/column k =
         !! 3*(atom-1)+{x,y,z} (trc_set_molecule's own atom order) -- after a
         !! successful trc_run_hessian. NOT AO-indexed data, same as
         !! trc_gradient: a Hessian is a second derivative of the SCF
         !! energy, independent of any AO normalisation convention.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: hess(*)
      end function trc_hessian

      integer(c_int) function trc_run_polarizability(handle) bind(c) result(res)
         !! Static dipole polarizability at the converged SCF: CPHF for RHF or UHF (Hartree-Fock only),
         !! or CPKS for a restricted functional. CPKS uses the SCF's own grid, since a response on a
         !! different grid is not the derivative of the converged energy. Builds its own pair list and
         !! ERI engine at the context's screening threshold.
         !!
         !! Refused, as for trc_run_gradient: RI-MP2 or double-hybrid references, --df, PCM, several
         !! ranks, and unrestricted functionals (trc_cpks has no unrestricted entry).
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_polarizability

      integer(c_int) function trc_polarizability(handle, alpha) bind(c) result(res)
         !! The static dipole polarizability tensor `trc_run_polarizability`
         !! computed, a.u., column-major (3, 3).
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: alpha(*)
      end function trc_polarizability

      integer(c_int) function trc_check_spin_coupling(handle) bind(c) result(res)
         !! Whether trc_run_spin_coupling will be refused for this context's current settings, before any SCF runs:
         !! TRC_OK, or TRC_ERR_UNSUPPORTED with the message the run would give -- an unrestricted reference, --df, a
         !! continuum solvent, an effective core potential, a meta-GGA, range-separated, VV10 or double-hybrid
         !! functional, more than one rank, an RI-MP2 or RI-CCSD result held. TRC_ERR_STATE before the molecule and
         !! the basis. (ABI 1.44.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_check_spin_coupling

      integer(c_int) function trc_run_spin_coupling(handle) bind(c) result(res)
         !! The indirect nuclear spin-spin coupling constants at the converged closed-shell SCF, the FERMI-CONTACT TERM
         !! ONLY (no spin-dipole, no spin-orbit terms), for HF or an LDA/GGA/global-hybrid functional: one triplet
         !! coupled-perturbed solve per nucleus (see trc_spin_coupling.F90). Read the result with
         !! trc_spin_coupling_matrices and trc_spin_coupling_isotopes. The basis must describe the density at the
         !! nucleus: a standard valence basis does not converge a contact coupling.
         !!
         !! TRC_ERR_STATE with no converged SCF; TRC_ERR_UNSUPPORTED for the trc_check_spin_coupling list, a
         !! non-aufbau reference, functions dropped by canonical orthogonalisation, or non-lenient symmetry;
         !! TRC_ERR_NOCONV if a response fails, which for a triplet-unstable reference (common for Hartree-Fock) the
         !! message says. (ABI 1.44.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_spin_coupling

      integer(c_int) function trc_spin_coupling_matrices(handle, j_hz, k_reduced) bind(c) result(res)
         !! The couplings trc_run_spin_coupling computed, each natm*natm, symmetric with a zero diagonal, in terco's
         !! atom order: `j_hz` J in hertz between the isotopes trc_spin_coupling_isotopes names (zero for an element
         !! without one), `k_reduced` the reduced coupling in 10^19 T^2/J, which belongs to no isotope.
         !! TRC_ERR_STATE without a result. (ABI 1.44.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: j_hz(*)
         real(c_double), intent(out) :: k_reduced(*)
      end function trc_spin_coupling_matrices

      integer(c_int) function trc_spin_coupling_isotopes(handle, mass, g_factor) bind(c) result(res)
         !! The isotope trc_run_spin_coupling assumed for each atom (natm entries each): its mass number and its
         !! nuclear g factor, both 0 for a ghost or an element beyond Cl, whose couplings exist in reduced form only.
         !! TRC_ERR_STATE without a result. (ABI 1.44.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: mass(*)
         real(c_double), intent(out) :: g_factor(*)
      end function trc_spin_coupling_isotopes

      integer(c_int) function trc_check_field_derivatives(handle, raman) bind(c) result(res)
         !! Whether trc_run_field_derivatives will be refused for this context's current settings,
         !! answered before any SCF: TRC_OK, or TRC_ERR_UNSUPPORTED with the reason in trc_message --
         !! an unrestricted reference, --df, PCM, an ECP, a meta-GGA, range-separated, VV10 or
         !! double-hybrid functional, functions above the dipole or gradient integrals' ceiling, several
         !! ranks. TRC_ERR_STATE before the molecule and basis are set. (ABI 1.46.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: raman
      end function trc_check_field_derivatives

      integer(c_int) function trc_run_field_derivatives(handle, raman) bind(c) result(res)
         !! The nuclear derivatives of the dipole moment and, with `raman` non-zero, of the static
         !! polarizability, analytic, at the converged closed-shell SCF: HF, LDA, GGA and global
         !! hybrids, Cartesian or spherical basis (trc_field_derivatives.F90 has the method). For a
         !! functional the grid moves with the nuclei. trc_dipole_derivatives and
         !! trc_polarizability_derivatives read them; trc_polarizability then has the polarizability
         !! too. Projected on the normal modes they are the IR intensities and Raman activities.
         !!
         !! The error is first order in the SCF density's: converge it tightly (trc_run_hessian leaves
         !! the reference at 1e-9, so call this after it). A later SCF or change of setting drops the
         !! result.
         !!
         !! TRC_ERR_STATE without a converged SCF; TRC_ERR_UNSUPPORTED for what
         !! trc_check_field_derivatives lists, a non-aufbau reference, functions dropped for linear
         !! dependence, or an RI-MP2, RI-CCSD or TDDFT result held; TRC_ERR_NOCONV when a response solve
         !! fails. (ABI 1.46.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: raman
      end function trc_run_field_derivatives

      integer(c_int) function trc_dipole_derivatives(handle, dmu) bind(c) result(res)
         !! d mu_k / d x_j from trc_run_field_derivatives, atomic units (e): 9 natm doubles, the dipole
         !! component k running fastest, then x, y, z of atom 1, of atom 2, ... TRC_ERR_STATE without a
         !! result. (ABI 1.46.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: dmu(*)
      end function trc_dipole_derivatives

      integer(c_int) function trc_polarizability_derivatives(handle, dalpha) bind(c) result(res)
         !! d alpha / d x_j from trc_run_field_derivatives with `raman` set, bohr^2: 18 natm doubles, the
         !! components xx, yy, zz, xy, xz, yz running fastest, then x, y, z of atom 1, of atom 2, ...
         !! TRC_ERR_STATE without a Raman result. (ABI 1.46.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: dalpha(*)
      end function trc_polarizability_derivatives

      integer(c_int) function trc_check_nmr(handle) bind(c) result(res)
         !! Whether trc_run_nmr will be refused for this context's current settings, answered before
         !! any SCF: TRC_OK, or TRC_ERR_UNSUPPORTED with the message (trc_message) the run would give.
         !! Refused: an open shell, --df, PCM, an effective core potential, shells above d, a
         !! meta-GGA, range-separated, VV10 or double-hybrid functional, more than one rank. (ABI 1.47.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_check_nmr

      integer(c_int) function trc_run_nmr(handle) bind(c) result(res)
         !! Nuclear magnetic shielding tensors of every atom at the converged closed-shell SCF, with
         !! gauge-including atomic orbitals: Hartree-Fock, LDA, GGA and global hybrids, exact
         !! integrals, s, p and d shells, Cartesian or spherical. Read them with trc_nmr_shieldings.
         !!
         !! Refused (TRC_ERR_UNSUPPORTED) for the trc_check_nmr list, a non-aufbau reference, held
         !! RI-MP2 or RI-CCSD results, dropped linear dependencies, or non-lenient symmetry.
         !! TRC_ERR_STATE with no converged SCF; TRC_ERR_NOCONV if the response does not converge.
         !! A ghost atom has a shielding too. (ABI 1.47.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_nmr

      integer(c_int) function trc_nmr_shieldings(handle, natm, sigma, diamagnetic, paramagnetic, isotropic, anisotropy &
                                                 ) bind(c) result(res)
         !! The shieldings trc_run_nmr computed, ppm, in the atom order they were given. `natm` is the
         !! atoms the arrays hold; fewer than the molecule's is TRC_ERR_BADARG. The tensors are
         !! sigma[atom][moment][field] in C, sigma(field, moment, atom) in Fortran, not symmetric.
         !! The diamagnetic and paramagnetic parts sum to it; only the sum is independent of the
         !! gauge origin (0, 0, 0) they are split at. The anisotropy is s3 - (s1 + s2)/2 of the
         !! symmetrized tensor, s3 the principal value furthest from the isotropic one.
         !! TRC_ERR_STATE without a stored result. (ABI 1.47.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: natm
         real(c_double), intent(out) :: sigma(*)
         real(c_double), intent(out) :: diamagnetic(*)
         real(c_double), intent(out) :: paramagnetic(*)
         real(c_double), intent(out) :: isotropic(*)
         real(c_double), intent(out) :: anisotropy(*)
      end function trc_nmr_shieldings

      integer(c_int) function trc_set_makefp(handle, ncore, quadrupole, vdw_scale, screen_sweeps, memory_mib) bind(c) result(res)
         !! What trc_run_makefp computes (ABI 1.43). A context that never calls this has the defaults, which are
         !! GAMESS's and metalquicha's: `ncore` -1, the core orbitals that get no localised orbital, counted by element;
         !! `quadrupole` 1, the dipole-quadrupole and quadrupole-quadrupole tensors beside the dipole ones; `vdw_scale` 0.7,
         !! the innermost layer of the screening grid in van der Waals radii; `screen_sweeps` 12, the most sweeps of a
         !! screening fit (more change the exponents). `memory_mib` 0 lets the response use the free device memory, a
         !! positive value caps it. A zero `vdw_scale` or `screen_sweeps` is the default; a negative one is TRC_ERR_BADARG.
         !! Drops a stored potential.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: ncore
         integer(c_int), value :: quadrupole
         real(c_double), value :: vdw_scale
         integer(c_int), value :: screen_sweeps
         real(c_double), value :: memory_mib
      end function trc_set_makefp

      integer(c_int) function trc_set_makefp_response(handle, solver, tolerance, max_iteration) bind(c) result(res)
         !! How trc_run_makefp solves the response equations (ABI 1.43). `solver` 0 (the default) holds the dense matrices
         !! when they fit in the memory of trc_set_makefp and is iterative when they do not, 1 is dense, 2 iterative.
         !! `tolerance` is the relative residual the iterative solver stops at, `max_iteration` the iterations after
         !! which it is an error; zero is the default of either, 1e-7 and 60. TRC_ERR_BADARG for another solver, a
         !! negative value or a tolerance of 1 or more. Drops a stored potential.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: solver
         real(c_double), value :: tolerance
         integer(c_int), value :: max_iteration
      end function trc_set_makefp_response

      integer(c_int) function trc_set_makefp_multipoles(handle, diffuse_switch) bind(c) result(res)
         !! Where the distributed multipoles of trc_run_makefp come from (ABI 1.42). `diffuse_switch` 0 (the default) gives
         !! every pair of primitives to the expansion point nearest its centre, as GAMESS does; use it only without diffuse
         !! functions. A positive value, in 1/Bohr^2, moves the pairs whose exponents add up to less than about that to a grid
         !! divided between the points, which is stable with diffuse functions: 0.35 is the tested value. TRC_ERR_BADARG for a
         !! negative one or one above 100. Drops a stored potential.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), value :: diffuse_switch
      end function trc_set_makefp_multipoles

      integer(c_int) function trc_set_makefp_shift(handle, exact) bind(c) result(res)
         !! Which quadrupole tensors trc_run_makefp distributes (ABI 1.50): `exact` 0 (the default) moves them to the orbitals'
         !! centroids in the convention of GAMESS's files, which depends a little on the centre of mass; 1 by the exact
         !! transformation, which depends on no origin. The dipole tensors are the same. TRC_ERR_BADARG for another value. Drops a
         !! stored potential.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: exact
      end function trc_set_makefp_shift

      integer(c_int) function trc_check_makefp(handle) bind(c) result(res)
         !! Whether trc_run_makefp will be refused for this context's CURRENT settings, answered before any SCF runs:
         !! TRC_OK, TRC_ERR_STATE without a molecule or a basis, or TRC_ERR_UNSUPPORTED with the message (trc_message) the
         !! run would give: an open shell, a functional, a continuum solvent, a spherical basis, shells above f (or
         !! above the build's TERCO_LMAX), an effective core potential, a ghost atom, an element above krypton, no valence
         !! orbital left, a response over the memory limit, a named symmetry group, more than one rank. (ABI 1.43.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_check_makefp

      integer(c_int) function trc_run_makefp(handle) bind(c) result(res)
         !! Every number of an effective fragment potential (GAMESS MAKEFP) of the converged closed-shell Hartree-Fock SCF
         !! this context holds, exact or density-fitted (trc_set_df): distributed multipoles, screening exponents,
         !! localised orbitals and their static and imaginary-frequency polarizabilities. No file is written. Settings:
         !! trc_set_makefp. Results: trc_makefp_dimensions, then trc_makefp_points, _multipoles, _screening, _orbitals,
         !! _polarizabilities and _quadrupole_tensors. The charge-transfer data are the SCF's own: trc_mo_coefficients and
         !! trc_mo_energies. Stage times: trc_timing, "makefp.*". The SCF's integral engine is reused while the context
         !! still holds it. A later trc_run_scf or a changed setting drops the potential. (ABI 1.43.)
         !!
         !! Refused: TRC_ERR_STATE with no converged SCF or a dropped density fit; TRC_ERR_UNSUPPORTED for the
         !! trc_check_makefp list, a non-aufbau reference and functions dropped for linear dependence. TRC_ERR_NOCONV when
         !! the localisation does not converge or the reference is not a minimum.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_makefp

      integer(c_int) function trc_efp_add_potential(handle, path) bind(c) result(res)
         !! Read an effective fragment potential from a GAMESS MAKEFP file (.efp), for trc_run_efp. The first one added is
         !! potential 1. No molecule or basis is needed, and none is touched. Drops the fragments (trc_efp_set_fragments) and
         !! the last trc_run_efp result. A file that cannot be read is TRC_ERR_BADARG and changes nothing. (ABI 1.51.)
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: path(*)
      end function trc_efp_add_potential

      integer(c_int) function trc_efp_set_fragments(handle, nfragment, potential) bind(c) result(res)
         !! Which fragments trc_run_efp has: fragment i is a copy of potential `potential(i)`, counted from 1 in the order of
         !! trc_efp_add_potential. Drops the last trc_run_efp result. TRC_ERR_BADARG for no fragments or a potential that is
         !! not there, and then the fragments stay what they were. (ABI 1.51.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nfragment
         integer(c_int), intent(in) :: potential(*)
      end function trc_efp_set_fragments

      integer(c_int) function trc_set_efp(handle, damping, tolerance, max_iteration, overlap_cut, best_fit, memory_mib &
                                          ) bind(c) result(res)
         !! How trc_run_efp computes. A context that never calls this has the defaults. `damping` 0 (the default) damps no
         !! induction; a positive value, 1/Bohr^2, is the a of 1 - exp(-a r^2)(1 + a r^2) on every field between two fragments
         !! (GAMESS: 0.6). `tolerance`, e Bohr, on the last change of all induced dipoles, 0 for the default 1e-12;
         !! `max_iteration` the sweeps after which not converging is an error, 0 for 200. `overlap_cut`: a pair of fragments
         !! whose orbitals cannot overlap by more has no exchange repulsion, charge transfer or dispersion damping; negative
         !! for the default 1e-6, 0 for no cut. `best_fit` 0 refuses a fragment that is not its potential's rigid geometry, 1
         !! puts the potential where it fits best. `memory_mib` caps the device memory of one block of close pairs, 0 for a
         !! share of what is free. Drops the last result. TRC_ERR_BADARG for another value. (ABI 1.51.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), value :: damping
         real(c_double), value :: tolerance
         integer(c_int), value :: max_iteration
         real(c_double), value :: overlap_cut
         integer(c_int), value :: best_fit
         real(c_double), value :: memory_mib
      end function trc_set_efp

      integer(c_int) function trc_run_efp(handle, natm, xyz, want_gradient) bind(c) result(res)
         !! The EFP2 interaction energy of the fragments at one geometry, and with `want_gradient` 1 its gradient. `xyz`
         !! (3, natm), Bohr, has the atoms of the fragments one after another, each in its potential's order. Results:
         !! trc_efp_energies and trc_efp_fragment_gradient.
         !!
         !! Made to be called for every step of a trajectory: the first call puts the potentials and the fragments on the
         !! device, and the next ones send only the new positions. The result depends on the arguments alone, not on the calls
         !! before. All of it is on one device; there is no division over ranks.
         !!
         !! TRC_ERR_STATE without fragments, TRC_ERR_BADARG for a `natm` or a geometry that is not the fragments',
         !! TRC_ERR_NOCONV when the induced dipoles do not converge. An error leaves no result; the fragments stay. (ABI 1.51.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: natm
         real(c_double), intent(in) :: xyz(*)
         integer(c_int), value :: want_gradient
      end function trc_run_efp

      integer(c_int) function trc_efp_energies(handle, energies) bind(c) result(res)
         !! `energies` (6), Hartree, of the last trc_run_efp: electrostatics, polarization, exchange repulsion, dispersion,
         !! charge transfer and their sum. A term the potentials have no data for is zero. TRC_ERR_STATE without a result.
         !! (ABI 1.51.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: energies(*)
      end function trc_efp_energies

      integer(c_int) function trc_efp_fragment_gradient(handle, nfragment, shift, turn, origin) bind(c) result(res)
         !! The gradient of the last trc_run_efp with want_gradient, for moving each rigid fragment. `shift` (3, nfragment) is
         !! dE/dX, Hartree/Bohr; `turn` (3, nfragment) is dE/dw, Hartree/radian, for a right-handed turn v -> v + w x v about
         !! `origin` (3, nfragment), Bohr, the mean of the fragment's nuclei, with the axes fixed in space. The force and the
         !! torque are minus these. About another point p the turn is turn + (origin - p) x shift. TRC_ERR_STATE without a
         !! gradient, TRC_ERR_BADARG for another `nfragment`; nothing is written then. (ABI 1.51.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nfragment
         real(c_double), intent(out) :: shift(*)
         real(c_double), intent(out) :: turn(*)
         real(c_double), intent(out) :: origin(*)
      end function trc_efp_fragment_gradient

      integer(c_int) function trc_efp_clear(handle) bind(c) result(res)
         !! Drop the potentials, the fragments and the last result, and free their memory. The settings of trc_set_efp stay.
         !! trc_destroy does this too. (ABI 1.51.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_efp_clear

      integer(c_int) function trc_makefp_dimensions(handle, npoint, nlmo, ncore, nocc, nao, nfreq, quadrupole) bind(c) result(res)
         !! The sizes the trc_makefp_* getters need: expansion points, localised orbitals, core orbitals left out, all
         !! doubly occupied orbitals (nocc = ncore + nlmo), basis functions, imaginary frequencies, and whether the
         !! quadrupole tensors were made (1) or not (0). TRC_ERR_STATE without a potential. (ABI 1.43.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: npoint
         integer(c_int), intent(out) :: nlmo
         integer(c_int), intent(out) :: ncore
         integer(c_int), intent(out) :: nocc
         integer(c_int), intent(out) :: nao
         integer(c_int), intent(out) :: nfreq
         integer(c_int), intent(out) :: quadrupole
      end function trc_makefp_dimensions

      integer(c_int) function trc_makefp_points(handle, npoint, points, atoms, mass, nuclear) bind(c) result(res)
         !! The expansion points, the atoms in input order and then the midpoints of the bonds: `points` (3, npoint) in
         !! Bohr; `atoms` (2, npoint), 1-based, (i, 0) for atom i and (i, j) with i > j for the midpoint of atoms i and j;
         !! `mass` (npoint) in amu and `nuclear` (npoint) the nuclear charge, both zero at a midpoint. `npoint` is what the
         !! caller's arrays hold: fewer than trc_makefp_dimensions says is TRC_ERR_BADARG, and nothing is written. The
         !! same holds for every size argument of the getters below. (ABI 1.43.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: npoint
         real(c_double), intent(out) :: points(*)
         integer(c_int), intent(out) :: atoms(*)
         real(c_double), intent(out) :: mass(*)
         real(c_double), intent(out) :: nuclear(*)
      end function trc_makefp_points

      integer(c_int) function trc_makefp_multipoles(handle, npoint, electronic, dipole, quadrupole, octupole) bind(c) result(res)
         !! The electrons' multipoles at the expansion points, atomic units, positions from the point, raw (not
         !! traceless), with the electron's sign: `electronic` (npoint) is minus the electrons there; `dipole` (3, npoint)
         !! x y z; `quadrupole` (6, npoint) xx yy zz xy xz yz; `octupole` (10, npoint) xxx yyy zzz xxy xxz xyy yyz xzz yzz
         !! xyz. The nuclear charges are trc_makefp_points's. (ABI 1.43.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: npoint
         real(c_double), intent(out) :: electronic(*)
         real(c_double), intent(out) :: dipole(*)
         real(c_double), intent(out) :: quadrupole(*)
         real(c_double), intent(out) :: octupole(*)
      end function trc_makefp_multipoles

      integer(c_int) function trc_makefp_screening(handle, npoint, screen2, screen, rms, converged) bind(c) result(res)
         !! The charge-penetration exponents at the expansion points: `screen2` (npoint) of 1 - exp(-a r), 1/Bohr, and
         !! `screen` (npoint) of 1 - exp(-a r^2), 1/Bohr^2 (a potential file's SCREEN2 and SCREEN, whose first column is 1).
         !! `rms` (2) are the two fits' misfits in kcal/mol per unit charge and `converged` (2) whether each stopped before
         !! its last allowed sweep, screen2's first; not converged is the usual case and no error. (ABI 1.43.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: npoint
         real(c_double), intent(out) :: screen2(*)
         real(c_double), intent(out) :: screen(*)
         real(c_double), intent(out) :: rms(*)
         integer(c_int), intent(out) :: converged(*)
      end function trc_makefp_screening

      integer(c_int) function trc_makefp_orbitals(handle, nao, nlmo, centroid, coefficients, fock) bind(c) result(res)
         !! The localised valence orbitals, in ascending order of their Fock matrix element: `centroid` (3, nlmo) in Bohr;
         !! `coefficients` (nao, nlmo), AO index first; `fock` (nlmo, nlmo), hartree. The coefficients follow
         !! trc_cart_order and trc_set_ao_norm exactly as trc_mo_coefficients does: with TRC_AO_NORM_UNIT they are those of
         !! a GAMESS file but for the order of the components within a shell. The largest coefficient of each orbital is
         !! positive. They belong to the basis this context holds: trc_set_basis_json drops from a general contraction
         !! (cc-pVXZ) what another shell spans, so its coefficients are not the file's unless TRC_PRUNE_PRIMITIVES=0 is
         !! in the environment; the other trc_set_basis_* entries keep what they are given. (ABI 1.43.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nao
         integer(c_int), value :: nlmo
         real(c_double), intent(out) :: centroid(*)
         real(c_double), intent(out) :: coefficients(*)
         real(c_double), intent(out) :: fock(*)
      end function trc_makefp_orbitals

      integer(c_int) function trc_makefp_polarizabilities(handle, nlmo, nfreq, frequency, weight, static_pol, dynamic_pol &
                                                          ) bind(c) result(res)
         !! The dipole polarizabilities per localised orbital, Bohr^3: `static_pol` (3, 3, nlmo) and `dynamic_pol`
         !! (3, 3, nlmo, nfreq) at the imaginary frequencies `frequency` (nfreq), hartree, ascending, with the weights
         !! `weight` (nfreq) of the integral over them. Column-major; the measuring operator's index is the first, the
         !! field's the second (a single orbital's tensor is not symmetric). (ABI 1.43.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nlmo
         integer(c_int), value :: nfreq
         real(c_double), intent(out) :: frequency(*)
         real(c_double), intent(out) :: weight(*)
         real(c_double), intent(out) :: static_pol(*)
         real(c_double), intent(out) :: dynamic_pol(*)
      end function trc_makefp_polarizabilities

      integer(c_int) function trc_makefp_quadrupole_tensors(handle, nlmo, nfreq, dipquad, quadquad) bind(c) result(res)
         !! The higher dispersion tensors per localised orbital and imaginary frequency, about the orbital's centroid,
         !! column-major. `dipquad` (3, 3, 3, nlmo, nfreq), Bohr^4: element (a, b, c) is the traceless quadrupole (b, c) that
         !! a dipole field a induces. `quadquad` (3, 3, 3, 3, nlmo, nfreq), Bohr^5: (a, b) induced by the field gradient
         !! (c, d), with the factor 1/3 of a potential file. TRC_ERR_STATE when trc_set_makefp switched them off.
         !! (ABI 1.43.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nlmo
         integer(c_int), value :: nfreq
         real(c_double), intent(out) :: dipquad(*)
         real(c_double), intent(out) :: quadquad(*)
      end function trc_makefp_quadrupole_tensors

      integer(c_int) function trc_set_tddft(handle, nroots, tda, singlet, target_root, grid_response) bind(c) result(res)
         !! What trc_run_tddft computes: the lowest `nroots` roots (at least 1),
         !! in the Tamm-Dancoff approximation when `tda` is non-zero (CIS for
         !! Hartree-Fock) and the full RPA (TDHF, Casida) when it is zero;
         !! `singlet` is 1 for singlets, 0 for triplets and 2 for both manifolds
         !! (`nroots` of each, merged by energy: 2 nroots roots, whose spins
         !! trc_tddft_spins gives), and any other non-zero value but -2 means 1; there is
         !! no gradient unless it is 1 (0 and 2 since ABI 1.44). An unrestricted
         !! reference has neither singlets nor triplets: 1 gives its roots, 0 and 2
         !! are refused, and -2 is the collinear spin-flip TDA, alpha to beta, from
         !! a high-spin reference (ABI 1.45; needs `tda`). `target_root` is the root, 1-based and at most
         !! `nroots`, whose gradient trc_run_gradient returns and whose total
         !! energy trc_tddft_energy reports; `grid_response` (non-zero, the
         !! default of a context that never calls this) differentiates the
         !! Kohn-Sham grid's points and partition weights too, the exact
         !! derivative of this library's energy, and zero gives the Pulay-only
         !! gradient (pyscf's). Drops a stored TDDFT result.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nroots
         integer(c_int), value :: tda
         integer(c_int), value :: singlet
         integer(c_int), value :: target_root
         integer(c_int), value :: grid_response
      end function trc_set_tddft

      integer(c_int) function trc_set_tddft_convergence(handle, conv_tol, max_iteration, cpks_tol, cpks_max_iteration, &
                                                        roots_per_sweep) bind(c) result(res)
         !! The solver's settings; a zero resets that setting to its default (a call replaces all five). `conv_tol` (1e-8) is
         !! the Davidson residual norm of the excitation energies, `max_iteration`
         !! (50) its iteration limit, `cpks_tol` (1e-9) and `cpks_max_iteration`
         !! (100) the Z-vector's residual and iteration limit for the gradient,
         !! `roots_per_sweep` the trc_tddft_grad batching (a tuning knob that does
         !! not change the numbers). A tolerance must be finite and not negative, otherwise TRC_ERR_BADARG.
         !! Drops a stored TDDFT result.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), value :: conv_tol
         integer(c_int), value :: max_iteration
         real(c_double), value :: cpks_tol
         integer(c_int), value :: cpks_max_iteration
         integer(c_int), value :: roots_per_sweep
      end function trc_set_tddft_convergence

      integer(c_int) function trc_set_tddft_missed_root_iterations(handle, n) bind(c) result(res)
         !! The most Davidson iterations after the probe in which Ritz pairs beyond the
         !! buffer are still iterated, the guard against a missed root (default 0, which
         !! is what trc_set_tddft_convergence leaves alone; it was 24 before). 0 iterates
         !! none: the pairs that might hide a root are reported open (the window check and
         !! its warning) and the run needs fewer matvecs; a larger value, 24 for instance,
         !! trades matvecs against the missed-root guarantee. A negative `n` is TRC_ERR_BADARG.
         !! A caller that goes on to differentiate a root it followed by index (trc_run_gradient,
         !! trc_opt_set_tddft) should set 24: at 0 a missed candidate can make the returned root
         !! another state, and the gradient is then that state's. The terco CLI does so for
         !! --grad and --opt. Drops a stored TDDFT result. (ABI 1.31.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: n
      end function trc_set_tddft_missed_root_iterations

      integer(c_int) function trc_set_tddft_density_screen(handle, on) bind(c) result(res)
         !! Whether the excited-state matvec of trc_run_tddft screens its two-electron
         !! integrals by the trial densities (non-zero, the default) or not (zero).
         !! Screened, a quartet is dropped when its Schwarz bound times the largest
         !! density block of its launch is below the integral threshold, the SCF Fock
         !! build's criterion; the trial vectors are orthonormal, so the bound does not
         !! tighten as the solve converges. Unscreened is slower, and the run logs a
         !! warning that says so. The coupled-perturbed (Z-vector) solve of the
         !! gradient never screens this way. Drops a stored TDDFT result. (ABI 1.32.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: on
      end function trc_set_tddft_density_screen

      integer(c_int) function trc_check_tddft(handle, gradient) bind(c) result(res)
         !! Whether trc_run_tddft (and, when `gradient` is non-zero,
         !! trc_run_gradient after it) will be refused for this context's CURRENT
         !! settings, answered from the settings alone, before any SCF runs:
         !! TRC_OK, or TRC_ERR_UNSUPPORTED with the message (trc_message) the run
         !! would give -- a meta-GGA,
         !! range-separated, VV10 or double-hybrid functional, an f basis,
         !! an unrestricted reference with --df, a core potential,
         !! singlets and triplets or `gradient`, spin flip without one,
         !! a continuum solvent, more than one rank, an RI-MP2 or RI-CCSD
         !! result held, and with `gradient` a triplet or a --df reference (the excited-state gradient over a
         !! fit is not implemented yet; the energies are, ABI 1.36). A geometry optimiser asks this
         !! before its first step.
         !! What only a finished SCF knows (functions dropped by canonical
         !! orthogonalisation) is not, and cannot be, checked here.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: gradient
      end function trc_check_tddft

      integer(c_int) function trc_run_tddft(handle) bind(c) result(res)
         !! Excitation energies, oscillator strengths and (RPA) de-excitation weights of the lowest
         !! trc_set_tddft roots, at the converged SCF, closed-shell or unrestricted. TDA or full RPA, for HF or an
         !! LDA/GGA/global-hybrid functional (see trc_tddft_run.F90). Builds its own pair list and ERI
         !! engine at the context's screening threshold, and reuses the SCF's grid for Kohn-Sham when
         !! kept. Results are read by trc_tddft_nroots, trc_tddft_energies, trc_tddft_character and
         !! trc_tddft_energy. --df references are solved over the fit the SCF converged with (ABI 1.36).
         !!
         !! Afterwards, for a closed shell, trc_run_gradient gives the gradient of the target root (grid response included
         !! unless turned off). A later trc_run_scf drops the result. trc_run_hessian refuses.
         !!
         !! Refused: TRC_ERR_STATE with no converged SCF or a dropped --df fit; TRC_ERR_UNSUPPORTED
         !! for the trc_check_tddft list, a non-aufbau reference, held RI-MP2 or RI-CCSD results,
         !! several ranks, or non-lenient symmetry. TRC_ERR_NOCONV if the Davidson iteration fails.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_tddft

      integer(c_int) function trc_tddft_nroots(handle, nroots) bind(c) result(res)
         !! The number of roots trc_run_tddft solved: the length of the arrays
         !! trc_tddft_energies and trc_tddft_character fill (3 times it for the
         !! transition dipoles).
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nroots
      end function trc_tddft_nroots

      integer(c_int) function trc_tddft_window_open(handle, nopen) bind(c) result(res)
         !! The number of candidate Ritz pairs the missed-root check of the last trc_run_tddft
         !! left open (not iterated, cut short, or abandoned; 0 when the window is closed).
         !! Open candidates do not by themselves mean a root is missing: it is a root of a
         !! symmetry the guesses do not reach that they might hide. Iterate them with
         !! trc_set_tddft_missed_root_iterations. TRC_ERR_STATE when no TDDFT result is
         !! stored. (ABI 1.33.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nopen
      end function trc_tddft_window_open

      integer(c_int) function trc_tddft_energies(handle, n, omega, oscillator, ynorm, dipole) bind(c) result(res)
         !! The roots of the last trc_run_tddft, ascending: `omega` excitation
         !! energies (hartree), `oscillator` strengths (length gauge), `ynorm` the
         !! sum of Y squared of the normalised (X, Y) (X.X - Y.Y = 1; zero for the
         !! TDA) and `dipole` (3, nroots), column-major, the transition dipoles
         !! <0|r|n> in atomic units. Each array holds trc_tddft_nroots values (the
         !! last 3 times that); `n` is the number of roots the caller's arrays hold,
         !! and fewer than trc_tddft_nroots is TRC_ERR_BADARG (nothing is written).
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: n
         real(c_double), intent(out) :: omega(*)
         real(c_double), intent(out) :: oscillator(*)
         real(c_double), intent(out) :: ynorm(*)
         real(c_double), intent(out) :: dipole(*)
      end function trc_tddft_energies

      integer(c_int) function trc_tddft_spins(handle, n, spin) bind(c) result(res)
         !! The spin multiplicity of each root of the last trc_run_tddft, in the order of trc_tddft_energies: 1 for
         !! a singlet, 3 for a triplet (one entry per triplet, not per component), and codes for the roots without
         !! one: -1 for those of an unrestricted reference, -2 for spin-flip ones (trc_tddft_spin_squares). `spin`
         !! holds trc_tddft_nroots values; `n` is the number the caller's array holds, and fewer is TRC_ERR_BADARG
         !! (nothing is written). (ABI 1.44.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: n
         integer(c_int), intent(out) :: spin(*)
      end function trc_tddft_spins

      integer(c_int) function trc_tddft_spin_squares(handle, n, spin_square) bind(c) result(res)
         !! <S^2> of each spin-flip root of the last trc_run_tddft, in the order of trc_tddft_energies. `spin_square`
         !! holds trc_tddft_nroots values; `n` is the number the caller's array holds, and fewer is TRC_ERR_BADARG.
         !! TRC_ERR_UNSUPPORTED for roots of any other kind, whose <S^2> is not computed. (ABI 1.45.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: n
         real(c_double), intent(out) :: spin_square(*)
      end function trc_tddft_spin_squares

      integer(c_int) function trc_tddft_character_spins(handle, n, hole_spin, particle_spin) bind(c) result(res)
         !! The spins of the orbital pairs trc_tddft_character gives: 1 alpha, 2 beta, and 0 for a closed shell. Of an
         !! unrestricted reference `hole` and `particle` count from the frontier orbitals of these spins. `n` as there.
         !! (ABI 1.45.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: n
         integer(c_int), intent(out) :: hole_spin(*)
         integer(c_int), intent(out) :: particle_spin(*)
      end function trc_tddft_character_spins

      integer(c_int) function trc_tddft_character(handle, n, hole, particle, weight) bind(c) result(res)
         !! The dominant orbital pair of each root of the last trc_run_tddft:
         !! `hole`, the occupied orbital counted down from the HOMO (1 = HOMO),
         !! `particle`, the virtual counted up from the LUMO (1 = LUMO), and the
         !! pair's `weight`, its share of X^2 - Y^2. Orbital phases and the order
         !! within a degenerate pair do not enter, so the pair is comparable
         !! between geometries: an optimiser follows a state by it. Each array
         !! holds trc_tddft_nroots values; `n` is the number the caller's arrays
         !! hold, and fewer is TRC_ERR_BADARG (nothing is written).
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: n
         integer(c_int), intent(out) :: hole(*)
         integer(c_int), intent(out) :: particle(*)
         real(c_double), intent(out) :: weight(*)
      end function trc_tddft_character

      integer(c_int) function trc_tddft_target_root(handle, target_root, nroots) bind(c) result(res)
         !! The root trc_set_tddft named as the target (1-based) and the number of roots it asked for: what the
         !! gradient and trc_tddft_energy follow. It answers before any run, from the settings, so an optimiser reads the
         !! root from the context instead of holding a second copy.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: target_root
         integer(c_int), intent(out) :: nroots
      end function trc_tddft_target_root

      integer(c_int) function trc_tddft_energy(handle, energy) bind(c) result(res)
         !! The total energy of the target root (trc_set_tddft): the SCF energy
         !! plus its excitation energy, hartree. This is the energy
         !! trc_run_gradient differentiates after trc_run_tddft; trc_energy stays
         !! the ground state's.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: energy
      end function trc_tddft_energy

      integer(c_int) function trc_run_rimp2(handle) bind(c) result(res)
         !! Needs a converged SCF in the context (restricted, or unrestricted --
         !! UHF or UKS, cx%res%nspin == 2) and an auxiliary basis. An
         !! unrestricted reference refuses more than one rank below (see
         !! trc_urimp2_run's own header for why the restricted ring is not a
         !! clean generalisation here). The orbital basis may be spherical:
         !! `cx%res%cmo`/`eps` (at whatever space the SCF ran in) are folded
         !! into the Cartesian, zero-padded space `trc_rimp2_run`/
         !! `trc_urimp2_run` themselves run in by `rimp2_driver_mo_to_cart`
         !! (trc_rimp2_driver.F90's own header says why the pad is exact).
         !! On one rank with a closed-shell reference the pair energies are
         !! deferred: computed by the first trc_energy or trc_rimp2_energy, or
         !! taken from the amplitudes of a trc_run_gradient that comes first,
         !! which then runs no separate energy step. The numbers are the same
         !! either way (to round-off); only when the work happens moves.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_rimp2

      integer(c_int) function trc_run_rccsd(handle) bind(c) result(res)
         !! Fills in the RI-CCSD(T) run on the converged HF reference: the closed-shell solver for
         !! RHF (PySCF's rccsd/ccsd_t), or the open-shell solver for UHF (PySCF's uccsd/uccsd_t, on one
         !! rank). Refused with TRC_ERR_STATE (no converged SCF or no aux basis) or TRC_ERR_UNSUPPORTED
         !! (reason in trc_message: Kohn-Sham, ECP, non-aufbau, a (T) routine over several ranks, or a
         !! basis above the build's ceilings, plus UHF-specific limits). Each refusal is checked before
         !! any work.
         !!
         !! RI-MP2 and RI-CCSD share trc_energy, and the later run wins. TRC_ERR_NOCONV if the iteration
         !! fails: trc_rccsd_energy then holds the last energies with converged = 0. If CCSD converges
         !! but (T) fails, the status is the (T) one and the converged CCSD stays readable.
         !!
         !! Device memory is about 14.8 o^2 v^2 + (o^2 + o v + v^2) naux + 2 diis (o v + o^2 v^2) doubles
         !! plus about 1.2 GB of scratch, with o occupied, v virtual, naux and diis as in the code. The
         !! 14.8 is an old fit, so treat it as approximate. (T) needs a routine-dependent working set
         !! (docs/sphinx/cli.md).
         !!
         !! After a converged run, trc_run_gradient gives the RI-CCSD (or RI-CCSD(T)) gradient, and
         !! trc_run_hessian and trc_run_polarizability refuse. With trc_set_df the density fit is
         !! released before the solve, because the solver needs that device memory.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_rccsd

      integer(c_int) function trc_rccsd_energy(handle, e_mp2, e_ccsd, e_t, t1_diagnostic, iterations, converged, has_triples &
                                               ) bind(c) result(res)
         !! The last trc_run_rccsd, converged or not. All energies are
         !! CORRELATION energies in Hartree: `e_mp2` the RI-MP2 correlation of the
         !! same reference and frozen core, `e_ccsd` the RI-CCSD one (the last
         !! iterate when `converged` is 0), `e_t` the (T) correction (0 unless
         !! `has_triples` is 1). Add trc_energy's SCF part for totals: after a
         !! converged run trc_energy is already the CCSD (or CCSD(T)) total.
         !! `t1_diagnostic` is sqrt(|t1|^2 / (2 o)) (for an unrestricted reference
         !! sqrt((|t1a|^2 + |t1b|^2) / (2 (oa + ob))), the closed-shell one when the
         !! spins are equal); `iterations` the CCSD
         !! iterations run. TRC_ERR_STATE when no run has left a result.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: e_mp2
         real(c_double), intent(out) :: e_ccsd
         real(c_double), intent(out) :: e_t
         real(c_double), intent(out) :: t1_diagnostic
         integer(c_int), intent(out) :: iterations
         integer(c_int), intent(out) :: converged
         integer(c_int), intent(out) :: has_triples
      end function trc_rccsd_energy

      integer(c_int) function trc_rccsd_energy_parts(handle, e_singles, e_doubles) bind(c) result(res)
         !! The RI-CCSD correlation energy of the last trc_run_rccsd, converged or
         !! not, as the two parts of the energy functional, in Hartree. With
         !! L(i,a,j,b) = 2 (ia|jb) - (ib|ja) over the correlated occupied and the
         !! virtual orbitals, `e_doubles` is sum L t2(i,j,a,b), what t2 alone
         !! gives, and `e_singles` is sum L t1(i,a) t1(j,b), the t1 t1 part. Their
         !! sum is trc_rccsd_energy's `e_ccsd`. There is no f_ov t1 term: the
         !! reference is canonical Hartree-Fock. (T) is not in either;
         !! trc_rccsd_energy reports it. For an unrestricted reference the two are
         !! the t2 and the t1 t1 parts of the spin-orbital functional, summed over
         !! the spin blocks (trc_uccsd_inter). TRC_ERR_STATE when no run has left a
         !! result. (ABI 1.29.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: e_singles
         real(c_double), intent(out) :: e_doubles
      end function trc_rccsd_energy_parts

      integer(c_int) function trc_rccsd_dimensions(handle, nfrozen, nactive_occ, nvirtual, naux) bind(c) result(res)
         !! The orbital spaces of the last trc_run_rccsd, converged or not:
         !! `nfrozen` the frozen core orbitals actually used (the elements' own
         !! count when trc_set_rccsd asked for -1), `nactive_occ` the correlated
         !! occupied orbitals, `nvirtual` the virtual orbitals and `naux` the
         !! auxiliary functions. After an unrestricted run `nfrozen` is per spin and
         !! `nactive_occ` and `nvirtual` are the ALPHA spaces
         !! (trc_rccsd_spin_dimensions has both). TRC_ERR_STATE when no run has left a result.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nfrozen
         integer(c_int), intent(out) :: nactive_occ
         integer(c_int), intent(out) :: nvirtual
         integer(c_int), intent(out) :: naux
      end function trc_rccsd_dimensions

      integer(c_int) function trc_rccsd_spin_energies(handle, open_shell, e_mp2_aa, e_mp2_bb, e_mp2_ab, e_t_aaa, e_t_bbb, &
                                                      e_t_aab, e_t_abb) bind(c) result(res)
         !! The spin parts of the last trc_run_rccsd, converged or not, in Hartree. `open_shell` is 1 when the run took
         !! the unrestricted solver (a UHF reference), 0 for the closed-shell one, whose parts are all reported as 0.
         !! `e_mp2_aa`, `e_mp2_bb` and `e_mp2_ab` are the alpha-alpha, beta-beta and alpha-beta parts of the RI-MP2
         !! correlation energy (their sum is trc_rccsd_energy's `e_mp2`); `e_t_aaa`, `e_t_bbb`, `e_t_aab` and `e_t_abb`
         !! the four spin cases of (T), each with the 1/4 of its sum already in it (their sum is `e_t`; all 0 unless
         !! trc_rccsd_energy reports `has_triples` 1). TRC_ERR_STATE when no run has left a result. (ABI 1.40.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: open_shell
         real(c_double), intent(out) :: e_mp2_aa
         real(c_double), intent(out) :: e_mp2_bb
         real(c_double), intent(out) :: e_mp2_ab
         real(c_double), intent(out) :: e_t_aaa
         real(c_double), intent(out) :: e_t_bbb
         real(c_double), intent(out) :: e_t_aab
         real(c_double), intent(out) :: e_t_abb
      end function trc_rccsd_spin_energies

      integer(c_int) function trc_rccsd_spin_dimensions(handle, nactive_occ_alpha, nactive_occ_beta, nvirtual_alpha, nvirtual_beta &
                                                        ) bind(c) result(res)
         !! The orbital spaces of each spin of the last trc_run_rccsd, converged or not: the correlated occupied and the
         !! virtual orbitals of the alpha and of the beta spin (the frozen core, the same count in each spin, and the
         !! auxiliary functions are trc_rccsd_dimensions'). A closed-shell run reports its spaces for both spins.
         !! TRC_ERR_STATE when no run has left a result. (ABI 1.40.)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nactive_occ_alpha
         integer(c_int), intent(out) :: nactive_occ_beta
         integer(c_int), intent(out) :: nvirtual_alpha
         integer(c_int), intent(out) :: nvirtual_beta
      end function trc_rccsd_spin_dimensions

      integer(c_int) function trc_save_scf(handle, path) bind(c) result(res)
         !! Write the context's SCF result -- orbitals, orbital energies,
         !! density, energies -- to `path` (NUL-terminated), with the molecule,
         !! basis and method it belongs to; trc_load_scf reads it back. One
         !! rank is enough: every rank holds the same result.
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: path(*)
      end function trc_save_scf

      integer(c_int) function trc_load_scf(handle, path) bind(c) result(res)
         !! In place of trc_run_scf: take the SCF result from a file
         !! trc_save_scf wrote, so a correlated step (trc_run_rimp2) can follow
         !! without repeating the SCF. The molecule, basis, method and solvent
         !! must be set as for trc_run_scf, and must be the ones the file was
         !! made with; anything else is refused, naming the difference. Every
         !! rank reads the file itself. TRC_ERR_NOCONV if the saved SCF had not
         !! converged, as trc_run_scf would have said.
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: path(*)
      end function trc_load_scf

      integer(c_int) function trc_cart_order() bind(c) result(res)
         !! ---- read back ---------------------------------------------------------
         !! 0 (lexicographic) or 1 (gamess): the within-shell Cartesian order every
         !! AO-indexed array this API exchanges uses, fixed at compile time
         !! (TRC_CART_ORDER) and the same for every handle -- no handle argument,
         !! and it always succeeds.
         import :: c_int
         implicit none
      end function trc_cart_order

      integer(c_int) function trc_abi_version(major, minor) bind(c) result(res)
         !! This build's ABI version (TRC_ABI_MAJOR, TRC_ABI_MINOR above), so
         !! a host can compare it against the constants the header it
         !! compiled against carries before trusting any other entry point.
         !! Bump TRC_ABI_MINOR for an additive change (a new entry point, a
         !! new enum value appended at the end); bump TRC_ABI_MAJOR, and
         !! reset TRC_ABI_MINOR to 0, for anything that changes an existing
         !! signature or an existing enum value's meaning. No handle; always
         !! succeeds.
         import :: c_int
         implicit none
         integer(c_int), intent(out) :: major
         integer(c_int), intent(out) :: minor
      end function trc_abi_version

      integer(c_int) function trc_select_device(rank, dev) bind(c) result(res)
         !! Bind this process to a GPU by its node-local rank: device
         !! mod(rank, number of devices), what trc_api's trc_bind_device does
         !! for terco's own MPI runs. A host code that runs one single-rank
         !! context per process and never calls trc_set_comm (one fragment per
         !! rank, say) calls this once, before the first trc_create, or every
         !! rank lands on device 0. `dev` is the device chosen, -1 on a build
         !! without the GPU or a node without one. Process-wide; no handle;
         !! always succeeds.
         import :: c_int
         implicit none
         integer(c_int), value :: rank
         integer(c_int), intent(out) :: dev
      end function trc_select_device

      integer(c_int) function trc_select_device_env(dev) bind(c) result(res)
         !! trc_select_device by the node-local rank the launcher exports
         !! (OMPI_COMM_WORLD_LOCAL_RANK, PALS_LOCAL_RANKID, MPI_LOCALRANKID,
         !! MV2_COMM_WORLD_LOCAL_RANK, then SLURM_LOCALID), with no MPI needed.
         !! Call it BEFORE MPI_Init. A GPU-aware MPI records the current device
         !! there, and a process that switches devices later loses CUDA IPC
         !! between the node's ranks under Cray MPICH. trc_set_comm's own bind
         !! then picks the same device and leaves it alone. `dev` is the device
         !! chosen, -1 when no launcher variable is set (nothing is bound), on
         !! a build without the GPU, or on a node without one. Process-wide; no
         !! handle; always succeeds.
         import :: c_int
         implicit none
         integer(c_int), intent(out) :: dev
      end function trc_select_device_env

      integer(c_int) function trc_physical_constant(id, value) bind(c) result(res)
         !! Returns one of trc_constants' CODATA 2018 values, selected by TRC_CONST_*. Hosts can use it
         !! instead of carrying a second copy. Process-wide, no handle. An unknown `id` gives
         !! TRC_ERR_BADARG with `value` 0. The selectors are BOHR_TO_ANGSTROM, HARTREE_TO_EV,
         !! HARTREE_TO_KCALMOL (thermochemical kcal), AMU_TO_ME, KB_SI and NA_SI.
         import :: c_double, c_int
         implicit none
         integer(c_int), value :: id
         real(c_double), intent(out) :: value
      end function trc_physical_constant

      integer(c_int) function trc_functional_info(name, flags, exx, c_os, c_ss) bind(c) result(res)
         !! Looks up a functional by name (case-insensitive) without a context. `flags` is a bitmask:
         !! 1 known and runnable, 2 hybrid (exx or exx_lr nonzero), 4 range-separated (omega nonzero),
         !! 8 VV10 (nlc_b nonzero), 16 meta-GGA (tau; bit 1 is set unless it also needs the Laplacian,
         !! bit 64), 32 double hybrid, 64 listed but not runnable. For bit 64 the other outputs reflect
         !! only what the table set before giving up, so they may read zero. `exx` is the full-range
         !! exact-exchange fraction, and `c_os`/`c_ss` are the RI-MP2 weights a double hybrid adds (both
         !! 0 otherwise). An unknown name returns a non-OK status with flags = 0 and zeroed outputs.
         import :: c_char, c_double, c_int
         implicit none
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int), intent(out) :: flags
         real(c_double), intent(out) :: exx
         real(c_double), intent(out) :: c_os
         real(c_double), intent(out) :: c_ss
      end function trc_functional_info

      integer(c_int) function trc_functional_list(buf, buflen, reqlen) bind(c) result(res)
         !! XC_AVAILABLE_FUNCTIONALS -- every name trc_set_method/
         !! trc_functional_info can look up that terco can actually run today
         !! -- space-separated and NUL-terminated into `buf` (capacity
         !! `buflen` bytes, NUL included). `reqlen` is ALWAYS set to the
         !! number of bytes that call needed, NUL included, whether or not it
         !! fit: a caller queries it with `buflen = 0` (`buf` is never
         !! touched then) and allocates exactly `reqlen` bytes for a second,
         !! filling call. Returns TRC_ERR_BADARG, leaving `buf` untouched, if
         !! `buflen` is positive but smaller than `reqlen`.
         import :: c_char, c_int
         implicit none
         character(kind=c_char), intent(out) :: buf(*)
         integer(c_int), value :: buflen
         integer(c_int), intent(out) :: reqlen
      end function trc_functional_list

      integer(c_int) function trc_nao(handle, nao) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nao
      end function trc_nao

      integer(c_int) function trc_nmo(handle, nmo) bind(c) result(res)
         !! Molecular-orbital count: `trc_nao`'s own AO count minus whatever
         !! canonical orthogonalisation dropped as linearly dependent at the
         !! last `trc_run_scf` (`trc_scf_result_t%n_lindep` -- 0 for every
         !! compact basis, nonzero only for a diffuse one close to linear
         !! dependency). Before the first `trc_run_scf` that count is
         !! unknown, so `nmo` is `trc_nao`'s own number.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nmo
      end function trc_nmo

      integer(c_int) function trc_mo_occupations(handle, occ) bind(c) result(res)
         !! Occupation numbers, (nmo, nspin) column-major (`trc_nmo`'s own
         !! size), for the last converged `trc_run_scf`: 2.0 per orbital up
         !! to `nalpha` and restricted (nspin 1), or 1.0 up to `nalpha`/
         !! `nbeta` on each spin's own column (nspin 2); 0 above. REFUSED
         !! (TRC_ERR_UNSUPPORTED) if this context's guess used fractional
         !! occupation: that per-orbital Aufbau split is private to
         !! `trc_scf_run` (its own `frac_occupations`) and not re-derivable
         !! from the stored result alone -- unreachable through this C API
         !! today, since nothing here sets fractional occupation, but
         !! refused rather than silently wrong for a Fortran-driver-built
         !! context that did.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: occ(*)
      end function trc_mo_occupations

      integer(c_int) function trc_is_spherical(handle, flag) bind(c) result(res)
         !! Non-zero if the orbital basis this context holds is running in
         !! the spherical AO space (nao_sph of trc_nao, rather than the
         !! Cartesian nao) -- the basis's own JSON function_type unless
         !! force_cartesian overrode it. For a caller checking which space
         !! `trc_nao`'s number, and every AO-indexed array it sizes, is in.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: flag
      end function trc_is_spherical

      integer(c_int) function trc_nspin(handle, nspin) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nspin
      end function trc_nspin

      integer(c_int) function trc_energy(handle, energy) bind(c) result(res)
         !! The SCF total, plus the RI-MP2 correlation if that ran: the FULL
         !! E_os + E_ss for a plain post-SCF RI-MP2 (any functional, or
         !! Hartree-Fock), or c_os E_os + c_ss E_ss for a double hybrid --
         !! trc_rimp2_energy below always reports the raw, unscaled E_os/E_ss
         !! either way, so a caller after the PT2 part alone never sees this
         !! weighting. A caller asking for a double hybrid's total needs
         !! nothing beyond the ordinary trc_run_scf/trc_run_rimp2/trc_energy
         !! sequence any RI-MP2 run already uses -- the weighting is applied
         !! here, once, from the functional's own pt2_cos/pt2_css.
         !!
         !! After a CONVERGED trc_run_rccsd it is the SCF total plus the CCSD
         !! correlation energy, plus the (T) correction when the run asked for
         !! it: the CCSD or the CCSD(T) total. A CCSD that did not converge adds
         !! nothing here (trc_rccsd_energy has its last iterate).
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: energy
      end function trc_energy

      integer(c_int) function trc_energy_parts(handle, e_nuc, e_one, e_two, e_xc) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: e_nuc
         real(c_double), intent(out) :: e_one
         real(c_double), intent(out) :: e_two
         real(c_double), intent(out) :: e_xc
      end function trc_energy_parts

      integer(c_int) function trc_converged(handle, flag) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: flag
      end function trc_converged

      integer(c_int) function trc_iterations(handle, niter) bind(c) result(res)
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: niter
      end function trc_iterations

      integer(c_int) function trc_nelec_grid(handle, nelec) bind(c) result(res)
         !! The electron count the Kohn-Sham grid integrated the converged density to, the sanity check of a
         !! DFT run (it should sit within the quadrature error of the molecule's electron count). 0 for a
         !! Hartree-Fock run, which has no grid. A result loaded with trc_load_scf reports the count the saved
         !! run stored in the file (the history, events and diagnostics, which the file does not hold, are empty).
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: nelec
      end function trc_nelec_grid

      integer(c_int) function trc_scf_history_size(handle, nrows) bind(c) result(res)
         !! The rows of the last SCF's iteration table that trc_scf_history copies out: one per iteration the
         !! SCF printed, the second-order phase's included. 0 for a result loaded with trc_load_scf.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nrows
      end function trc_scf_history_size

      integer(c_int) function trc_scf_history(handle, nrows, energy, delta_e, rms_density, commutator, mode, flags &
                                              ) bind(c) result(res)
         !! The SCF's iteration table, `nrows` (trc_scf_history_size) entries of each array: the total energy, its
         !! change from the previous iteration (the first row's is the first energy itself: the table starts from 0),
         !! the density change sqrt(sum dD^2)/nao, summed over both spins of an unrestricted run (the table's RMS(D);
         !! -1 on a second-order step, which has none), the commutator norm sqrt(sum errv^2) of the orthogonalised
         !! errv = X^T (FDS - SDF) X, summed over both spins of an unrestricted run (the DIIS error that
         !! trc_set_convergence's conv_diis gates, not the AO-basis norm of FDS - SDF), the accelerator that stepped the orbitals
         !! (0 plain or damped, 1 CDIIS, 2 ADIIS, 3 the diagonalisation GDM hands over from, 4 a GDM step,
         !! 5 a second-order step) and the sum of the bits 1 (the Fock build was an increment), 2 (the level
         !! shift was applied) and 4 (MOM followed the density). What the run already decided; nothing is
         !! recomputed.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: nrows
         real(c_double), intent(out) :: energy(*)
         real(c_double), intent(out) :: delta_e(*)
         real(c_double), intent(out) :: rms_density(*)
         real(c_double), intent(out) :: commutator(*)
         integer(c_int), intent(out) :: mode(*)
         integer(c_int), intent(out) :: flags(*)
      end function trc_scf_history

      integer(c_int) function trc_scf_events(handle, events) bind(c) result(res)
         !! What the last SCF decided, TRC_SCF_NEVENTS (10) integers: (1) Fock builds taken as increments, (2) GDM steps (rejected
         !! trials included), (3) GDM trials rejected, (4) GDM's off-aufbau virtuals at the end, (5) GDM declined
         !! at the handover because MOM held a non-aufbau occupation, (6) the level-shift stall guard dropped
         !! the shift, (7) the DIIS iteration the second-order phase took over after (0 never), (8) the most
         !! orbitals MOM held above the aufbau set, (9) functions dropped as linearly dependent, (10) the
         !! symmetric run was declined and ran in C1. Flags are 0 or 1.
         !! After trc_load_scf all are 0 except (9), which the file restores.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: events(*)
      end function trc_scf_events

      integer(c_int) function trc_diagnostics(handle, values) bind(c) result(res)
         !! Counters the last SCF already holds, TRC_NDIAGNOSTICS (8) integers, 0 where the run had no such thing:
         !! (1) points of the Kohn-Sham grid, (2) points of VV10's grid, (3) the symmetric run used the skeleton Fock
         !! build, (4) atoms inequivalent under the symmetry group (the size rule's count), (5) functions of the
         !! RI-MP2/RI-CCSD auxiliary basis, (6) functions of the density-fitting J/K auxiliary basis, (7) Fock
         !! builds of the main loop, (8) an effective core potential is attached.
         !! After trc_load_scf, (1)-(4) and (7) are 0; (5), (6) and (8) describe the handle's setup (the auxiliary basis
         !! sets and the ECP set before the load), not the file's run.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: values(*)
      end function trc_diagnostics

      integer(c_int) function trc_set_gradient_grid_response(handle, flag) bind(c) result(res)
         !! Whether the Kohn-Sham ground-state gradient (trc_run_gradient, and the Hessian built from it)
         !! differentiates the grid's points and partition weights too. Non-zero, the default of a context that
         !! never calls this, is the exact derivative of this library's energy; zero gives the Pulay terms only,
         !! pyscf's default, which differs by about 1e-5 Eh/Bohr on water PBE. No effect for Hartree-Fock. The
         !! RI-MP2 and TDDFT gradients keep their own settings (trc_set_tddft). Drops the stored gradient.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: flag
      end function trc_set_gradient_grid_response

      integer(c_int) function trc_density(handle, dmat) bind(c) result(res)
         !! (nao, nao, nspin), column-major; restricted holds the total. After a
         !! symmetric run reported in the input frame, rotated back exactly
         !! (D_in = D D_std D^T, trc_sym_frame).
         !!
         !! CONTRAVARIANT under trc_set_ao_norm: D_out = N^-1 D_terco N^-1 per
         !! spin slice when UNIT. Scaled on a COPY -- `cx%res%dmat` itself
         !! stays in terco's own convention, because trc_run_rimp2 and a
         !! second trc_run_scf both read it as such internally.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: dmat(*)
      end function trc_density

      integer(c_int) function trc_hirshfeld_charges(handle, charges) bind(c) result(res)
         !! Hirshfeld atomic charges from the converged density, one per atom
         !! in `trc_set_molecule`'s own order -- `trc_hirshfeld.F90`'s
         !! stockholder partition (Hirshfeld, Theor. Chim. Acta 44, 129
         !! (1977)), with the free atoms H-Kr's fixed wB97X/def2-TZVP recipe.
         !! Works for RHF/UHF/RKS/UKS and with C-PCM/IEF-PCM (the charge
         !! analysis never touches the solvent operator, only the converged
         !! density). TRC_ERR_BADARG for an element outside H-Kr, or for an
         !! effective core potential attached (refused separately -- the
         !! free-atom reference is all-electron, state_hirshfeld_charges);
         !! TRC_ERR_STATE when the free-atom data file cannot be read (set
         !! TRC_HIRSHFELD_DATA).
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: charges(*)
      end function trc_hirshfeld_charges

      integer(c_int) function trc_dipole_moment(handle, mu) bind(c) result(res)
         !! The electric dipole moment of the converged SCF determinant (a MOM
         !! excited state when MOM held one), atomic units, x y z: mu = sum_A Z_A R_A - Tr(D r) with the TOTAL density D,
         !! origin at (0, 0, 0) of the frame the getters report (the input frame
         !! when the molecule was moved to a standard one; a named point group
         !! reports the standard frame). The vector of a charged molecule depends
         !! on that origin. Z_A is the charge the
         !! SCF used: 0 on a ghost, Z minus the core electrons on an ECP atom.
         !! A PCM run reports the polarised solute's own dipole, without the
         !! apparent surface charges. Works for RHF/UHF/RKS/UKS and any
         !! occupation. TRC_ERR_UNSUPPORTED when the basis has a shell above d
         !! (the dipole integrals stop there), or when host memory for the scratch
         !! cannot be had; a device out-of-memory cannot be caught. A pure
         !! function of the converged density: a Cartesian or spherical basis
         !! and either AO normalisation give the same vector. (ABI 1.38.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: mu(3)
      end function trc_dipole_moment

      integer(c_int) function trc_spin_square(handle, s2, multiplicity) bind(c) result(res)
         !! <S^2> of the converged unrestricted determinant (a MOM excited state's
         !! own, when MOM held one) and the multiplicity
         !! 2S + 1 = sqrt(4 <S^2> + 1) it implies, as pyscf's `spin_square`:
         !! Sz (Sz + 1) + N_beta - Tr(D_a S D_b S). Hartree-Fock and Kohn-Sham
         !! alike (the Kohn-Sham orbitals' determinant). TRC_ERR_UNSUPPORTED for a
         !! restricted run (nspin 1: the value would be zero by construction, ask
         !! only an unrestricted one) and for fractional occupations. A
         !! property of the density matrices and the overlap, so it does not
         !! depend on the report frame. (ABI 1.38.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: s2
         real(c_double), intent(out) :: multiplicity
      end function trc_spin_square

      integer(c_int) function trc_chelpg_charges(handle, charges) bind(c) result(res)
         !! CHELPG atomic charges from the converged density, one per atom in
         !! `trc_set_molecule`'s own order: point charges on the nuclei fitted
         !! to the molecule's electrostatic potential on Breneman and Wiberg's
         !! grid (J. Comput. Chem. 11, 361 (1990); 0.3 Angstrom spacing, 2.8
         !! Angstrom head space, Bondi radii), constrained to sum to the
         !! molecular charge -- `trc_chelpg.F90`, metalquicha's recipe. Works
         !! for RHF/UHF/RKS/UKS (the total density) and with C-PCM/IEF-PCM (the
         !! potential fitted is the solute's own, its nuclei and its polarised
         !! density, without the apparent surface charges). TRC_ERR_BADARG for a ghost
         !! atom, an element without a tabulated radius, or a basis above this
         !! build's potential-integral ceiling. Every rank of a multi-rank run
         !! computes the same charges (the analysis is replicated, like
         !! trc_hirshfeld_charges). (ABI 1.21.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: charges(*)
      end function trc_chelpg_charges

      integer(c_int) function trc_fukui_hirshfeld(handle, f_plus, f_minus, f_zero, q_n, q_np1, q_nm1) bind(c) result(res)
         !! Hirshfeld-condensed Fukui indices by finite difference in the electron count (the
         !! "hirshfeld" scheme of metalquicha's mqc_czt_fukui). Three SCFs run on this handle, the
         !! neutral plus N+1 and N-1 (both doublets), with f_A+ = q_A(N) - q_A(N+1) and
         !! f_A- = q_A(N-1) - q_A(N). All three use the same partition, basis and --df fit.
         !!
         !! Only for a closed-shell neutral (multiplicity 1, two or more electrons), as in mqc.
         !! Each ion runs unseeded from the handle's guess kind, with SAD becoming SADQ. A stored
         !! density belongs to the neutral, so the ions fall back to TRC_GUESS_GWH.
         !!
         !! The charge and multiplicity are restored afterwards, and the neutral SCF is re-run so
         !! cx%res matches them again, on success or failure.
         !!
         !! TRC_ERR_STATE: no converged SCF. TRC_ERR_BADARG: multiplicity not 1, fewer than two
         !! electrons, an element outside Hirshfeld's H-Kr recipe, or a failed sum rule.
         !! TRC_ERR_NOCONV: an ion did not converge. With several ranks every rank must call.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: f_plus(*)
         real(c_double), intent(out) :: f_minus(*)
         real(c_double), intent(out) :: f_zero(*)
         real(c_double), intent(out) :: q_n(*)
         real(c_double), intent(out) :: q_np1(*)
         real(c_double), intent(out) :: q_nm1(*)
      end function trc_fukui_hirshfeld

      integer(c_int) function trc_mo_coefficients(handle, cmo) bind(c) result(res)
         !! After a symmetric run reported in the input frame the orbitals are
         !! rotated back exactly (C_in = D C_std, trc_sym_frame).
         !!
         !! CONTRAVARIANT under trc_set_ao_norm, on the AO (row) index only:
         !! C_out = N^-1 C_terco per spin slice when UNIT -- see trc_density
         !! for why this scales a copy, not `cx%res%cmo` itself.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: cmo(*)
      end function trc_mo_coefficients

      integer(c_int) function trc_mo_energies(handle, eps) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: eps(*)
      end function trc_mo_energies

      integer(c_int) function trc_rimp2_energy(handle, e_os, e_ss) bind(c) result(res)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: e_os
         real(c_double), intent(out) :: e_ss
      end function trc_rimp2_energy

      integer(c_int) function trc_set_symmetry(handle, group, tol) bind(c) result(res)
         !! Abelian point-group symmetry for the SCF (ABI 1.23). Off by default. "on" or "auto" uses
         !! the largest Abelian group of the molecule (D2h or a subgroup), reports in the caller's
         !! input frame, and runs in C1 where the symmetric SCF does not apply. A group name is strict:
         !! it must be the detected group or a subgroup. `tol` is the geometry tolerance in Bohr (0
         !! means 1e-5). For a named group other than C1, the SCF and gradient run in the symmetrised
         !! standard frame, and the report functions use that frame (trc_set_symmetry_report_frame
         !! overrides). A named group is refused at the run for density fitting, PCM, fractional
         !! occupations, SOSCF, several ranks, given or projected guesses, RI-MP2, CPHF/CPKS, the
         !! Hessian, Fukui indices and restarts. An on/auto request falls back to C1 there instead.
         !! Requests longer than 32 characters are refused.
         import :: c_char, c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: group(*)
         real(c_double), value :: tol
      end function trc_set_symmetry

      integer(c_int) function trc_set_symmetry_skeleton(handle, on) bind(c) result(res)
         !! Under a symmetry request (trc_set_symmetry), force the Fock matrix
         !! AND the four-centre gradient to be built from the orbit
         !! representatives of the integral quartets and symmetrized (on = 1), or
         !! force the full builds and symmetrize those (on = 0); on = -1 hands the
         !! choice back to the size rule (trc_sym_run's sym_run_skeleton_size_rule),
         !! which is also the choice without this call. Any other value is refused
         !! (TRC_ERR_BADARG). TRC_SYM_SKELETON=0/1 in the environment overrides
         !! all three. One verdict covers both builds, because both grow rather
         !! than shrink on a molecule whose every pair orbit is a singleton. The
         !! same SCF and the same gradient either way, to round-off; only the
         !! number of integrals computed differs. No effect without a group other
         !! than C1, with density fitting or over more than one rank (those take
         !! the full build).
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: on
      end function trc_set_symmetry_skeleton

      integer(c_int) function trc_set_symmetry_report_frame(handle, frame) bind(c) result(res)
         !! The frame a symmetric run reports in: the geometry (trc_geometry), the
         !! gradient, the orbitals, the density and the borrowed basis/ERI handles
         !! (trc_context_basis/eri). 1 = the caller's input frame (the molecule
         !! symmetrised in it), 0 = the group's standard frame, -1 = the default:
         !! the input frame when the symmetry request is the default one, the
         !! standard frame when trc_set_symmetry asked for it. Energies, orbital
         !! energies, irrep labels, occupations and atomic charges do not depend
         !! on it.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: frame
      end function trc_set_symmetry_report_frame

      integer(c_int) function trc_symmetry_report_frame(handle, frame) bind(c) result(res)
         !! The frame the getters return now: 1 = the caller's input frame (every
         !! run without symmetry, and a symmetric run reported in it), 0 = the
         !! standard frame of the group the last run used. TRC_ERR_STATE before
         !! a successful run.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: frame
      end function trc_symmetry_report_frame

      integer(c_int) function trc_set_irrep_nelec(handle, spec) bind(c) result(res)
         !! Fix the electrons per irrep, as pyscf's irrep_nelec: "A'=6,A\"=2" for
         !! a restricted run (even counts), "A'=4/3,A\"=1/1" (alpha/beta) for an
         !! unrestricted one; irreps not listed hold none. An empty string
         !! restores the aufbau occupation. The labels are checked against the
         !! group when trc_run_scf runs. A gradient is refused for occupations
         !! that differ from the aufbau ones. Set, they make an on/auto request
         !! strict (refused, never run in C1, where symmetry is not supported),
         !! whether trc_set_symmetry comes before or after. A specification
         !! longer than 256 characters is refused.
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(in) :: spec(*)
      end function trc_set_irrep_nelec

      integer(c_int) function trc_symmetry_group(handle, buf, buflen) bind(c) result(res)
         !! The point group the last trc_run_scf used ("C1" when it ran without
         !! symmetry), NUL-terminated into `buf` of `buflen` chars. TRC_ERR_STATE
         !! unless a symmetry request ran.
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(out) :: buf(*)
         integer(c_int), value :: buflen
      end function trc_symmetry_group

      integer(c_int) function trc_symmetry_detected(handle, buf, buflen) bind(c) result(res)
         !! The largest point group found in the geometry, before the cap to the
         !! groups this build supports (so "C2v" for water while only Cs is used).
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(out) :: buf(*)
         integer(c_int), value :: buflen
      end function trc_symmetry_detected

      integer(c_int) function trc_symmetry_irrep_name(handle, irrep, buf, buflen) bind(c) result(res)
         !! The name of irrep `irrep` (1-based, the order of trc_mo_irreps) of the
         !! group used. TRC_ERR_STATE unless the last run was symmetric.
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: irrep
         character(kind=c_char), intent(out) :: buf(*)
         integer(c_int), value :: buflen
      end function trc_symmetry_irrep_name

      integer(c_int) function trc_symmetry_residual(handle, residual) bind(c) result(res)
         !! The largest displacement (Bohr) symmetrisation made to any atom of the
         !! input geometry; 0 for C1.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: residual
      end function trc_symmetry_residual

      integer(c_int) function trc_symmetry_frame(handle, rot, shift) bind(c) result(res)
         !! The orientation of the standard frame: x_std = rot (x - shift) for an
         !! input-frame point x (Bohr). `rot` is 9 doubles, row-major (rot[3*i+j]);
         !! `shift` is the centre of nuclear charge, 3 doubles. The identity and
         !! zero for C1.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: rot(*)
         real(c_double), intent(out) :: shift(*)
      end function trc_symmetry_frame

      integer(c_int) function trc_symmetry_nirrep(handle, nirrep) bind(c) result(res)
         !! The number of irreps of the group used. TRC_ERR_STATE unless the last
         !! run was symmetric (group other than C1).
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: nirrep
      end function trc_symmetry_nirrep

      integer(c_int) function trc_symmetry_irrep_dim(handle, dim) bind(c) result(res)
         !! The number of symmetry-adapted basis functions of each irrep
         !! (trc_symmetry_nirrep entries), summing to trc_nao.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: dim(*)
      end function trc_symmetry_irrep_dim

      integer(c_int) function trc_mo_irreps(handle, irreps) bind(c) result(res)
         !! The irrep of each molecular orbital, 1-based into the irrep order of
         !! trc_symmetry_irrep_name, laid out like trc_mo_energies ((nao, nspin),
         !! column-major); 0 for an orbital canonical orthogonalisation dropped.
         !! TRC_ERR_STATE unless the last run was symmetric.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: irreps(*)
      end function trc_mo_irreps

      integer(c_int) function trc_geometry(handle, xyz) bind(c) result(res)
         !! The geometry the context holds now, atom-major Bohr (3*natm): the
         !! input, or after a symmetric run the symmetrised geometry in the
         !! frame the results are reported in (trc_symmetry_report_frame): the
         !! caller's input frame by default, the group's standard frame under an
         !! explicit trc_set_symmetry request.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(out) :: xyz(*)
      end function trc_geometry

      integer(c_int) function trc_message(handle, buf, buflen) bind(c) result(res)
         !! The last message, NUL-terminated into `buf` of `buflen` chars.
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         character(kind=c_char), intent(out) :: buf(*)
         integer(c_int), value :: buflen
      end function trc_message

      integer(c_int) function trc_timing_count(handle, n) bind(c) result(res)
         !! The number of entries trc_timing lists for the context's last run,
         !! so a caller loops index = 0 .. n-1 and never has to read an error
         !! as the end of the list. TRC_ERR_STATE before any SCF has run
         !! (or after a setter invalidated it), TRC_ERR_UNSUPPORTED if the
         !! run has more entries than the library lists (never a shortened list).
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), intent(out) :: n
      end function trc_timing_count

      integer(c_int) function trc_timing(handle, index, name, name_len, value) bind(c) result(res)
         !! The stage times of the last run, one named value per call, in run order. `index` runs from
         !! 0 to trc_timing_count - 1. `name` gets a NUL-terminated dotted name ("scf.fock_first",
         !! "rimp2.step.cholesky"), and `value` gets seconds, or a count when the last component starts
         !! with "n_". A buffer of TRC_TIMING_NAME_MAX chars always suffices. A shorter one is refused
         !! with TRC_ERR_BADARG, never truncated. An index out of range is TRC_ERR_BADARG too. Only the
         !! stages the run had are listed (scf.*, dft.*, dfjk.*, pcm.*, rimp2.*, makefp.*). TRC_ERR_STATE before
         !! any SCF. Timers stop after a synchronous device call or an explicit device wait.
         import :: c_char, c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: index
         character(kind=c_char), intent(out) :: name(*)
         integer(c_int), value :: name_len
         real(c_double), intent(out) :: value
      end function trc_timing

      integer(c_int) function trc_context_basis(handle, basis) bind(c) result(res)
         !! ---- borrowed handles for the Fock family ------------------------------
         !! The basis handle inside the context: BORROWED, never destroyed by
         !! the caller, valid until the context is destroyed or the basis reset.
         !! After a symmetric run whose results are reported in the input frame
         !! (an on/auto request) it is a copy of the basis on the input-frame
         !! centres, so that it goes with trc_density, trc_mo_coefficients and
         !! trc_geometry; it is rebuilt after the geometry changes. A handle
         !! borrowed BEFORE such a run is the context's own basis, whose centres
         !! the run moved to the standard frame.
         !! Refused (TRC_ERR_STATE) while an effective core potential is
         !! attached: a basis handle cannot carry it, so trc_scf/trc_compute_1e
         !! on it would leave the core potential out.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         type(c_ptr), intent(out) :: basis
      end function trc_context_basis

      integer(c_int) function trc_context_eri(handle, eri) bind(c) result(res)
         !! The ERI context at the context's screening threshold, built on first
         !! use. BORROWED, as trc_context_basis.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         type(c_ptr), intent(out) :: eri
      end function trc_context_eri

   end interface

end module trc_c_interfaces
