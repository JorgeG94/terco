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
   integer(c_int), parameter :: TRC_AO_NORM_SHELL = 0
   integer(c_int), parameter :: TRC_AO_NORM_UNIT = 1
   integer(c_int), parameter :: TRC_TIMING_NAME_MAX = 64
   integer(c_int), parameter :: TRC_SCF_NEVENTS = 10
   integer(c_int), parameter :: TRC_NDIAGNOSTICS = 8
   integer(c_int), parameter :: TRC_ABI_MAJOR = 1
   integer(c_int), parameter :: TRC_ABI_MINOR = 43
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
         !! Shell-data accessors.
         !!
         !! A caller that already has its own basis-construction path (cyclone's
         !! GAMESS-to-terco converter is the motivating one) can otherwise check
         !! only the AO count and the final energy against its own input; these
         !! four let it read back the shells THIS handle actually holds, so a
         !! conversion bug shows up as a wrong exponent or coefficient instead of
         !! only a wrong energy several steps later. They work on ANY basis
         !! handle -- one built directly through trc_basis_create*/
         !! trc_basis_create_libcint, or borrowed from a context through
         !! trc_context_basis -- since both are the same `basis_box`.
         !!
         !! Caller-provided buffers with a size query first, as trc_hessian/
         !! trc_multipole_count already do: trc_basis_shell_count for NSHELL,
         !! then trc_basis_shell_info's three NSHELL-long buffers, and
         !! trc_basis_shell_max_primitives for MAXNP to size
         !! trc_basis_shell_primitives' two MAXNP*NSHELL buffers.
         !!
         !! Number of shells, so a caller can size trc_basis_shell_info's
         !! buffers. NOT split by decontraction (src/basis/trc_decontract.F90):
         !! that split lives inside trc_eri_t, built from a copy of this
         !! basis, and never touches the trc_basis_t this handle itself
         !! holds -- this is always the basis as the caller (or
         !! trc_basis_from_json) built it.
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
         !! Per-shell exponents and contraction coefficients, each
         !! (MAXNP, NSHELL) in Fortran column-major order -- the SAME layout
         !! trc_basis_create's own `exps`/`coefs` arguments take -- sized
         !! from trc_basis_shell_max_primitives and trc_basis_shell_count. A
         !! primitive past a shell's own NPRIM (trc_basis_shell_info) is
         !! zero, exactly as a caller building a basis would pad a shorter
         !! shell in the same buffer.
         !!
         !! COEFFICIENTS: `basis_build` folds libcint's common_fac_sp into the
         !! STORED coefficient exactly once, on the way in
         !! (0.282094791773878143 for an s shell, 0.488602511902919921 for a
         !! p shell, 1 for l >= 2 -- AGENTS.md's "libcint's common_fac_sp
         !! normalisation is applied exactly once, in basis construction");
         !! this entry divides that one factor back out before handing the
         !! coefficient back, the same exact inverse
         !! test/trc_test_basis.F90's `unpack_basis` already relies on.
         !!
         !! WHAT THAT RECOVERS DEPENDS ON HOW THIS BASIS WAS BUILT.
         !! trc_basis_create/trc_basis_create_libcint call `build` directly
         !! on the caller's own coefficients with NOTHING else done to them,
         !! so for a handle built either way this is EXACTLY the caller's own
         !! input, unchanged -- the case cyclone's GAMESS-to-terco conversion
         !! check (the motivating one) is in: it builds its own arrays and
         !! can compare them here bit for bit.
         !!
         !! trc_set_basis_json/trc_basis_from_json is NOT that case:
         !! trc_basis_json.F90's own `read_element` renormalises every
         !! shell's coefficients to unit primitive AND unit contraction
         !! self-overlap (its own `normalise`, BSE's/pyscf's own convention)
         !! BEFORE handing them to `build`, which folds common_fac_sp in on
         !! top of THAT. Undoing only the common_fac_sp fold then does not
         !! reach the JSON file's own literal number -- a caller on that path
         !! sees terco's fully renormalised coefficient instead (exponents
         !! are untouched either way, since `normalise` only rescales `c`).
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
         !! The same SCF run collectively by every rank of a communicator: the
         !! Fock build, the XC batches and the grid partition are split across
         !! the ranks and every rank returns the identical result. `fcomm` is the
         !! Fortran handle of the communicator (MPI_Comm_c2f from C, or the
         !! integer a Fortran caller holds), and every rank of it must call this
         !! together, because building terco's own communicator from it duplicates
         !! it. Each rank binds its own device before anything else -- the caller
         !! does not.
         !!
         !! ANY intra-communicator is accepted, not just MPI_COMM_WORLD: this is
         !! what lets GAMESS hand in DDI's compute communicator, whose data-server
         !! ranks never call here at all, and what lets a fragment method hand in
         !! a per-fragment sub-communicator later. -1 is trc_scf on one rank in
         !! any build; in a build without MPI every other handle is also the
         !! single rank there is, because that is what pic-mpi's serial backend's
         !! comm_from_handle gives back.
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
         !! Place a GHOST atom: one with basis functions but no nucleus and no
         !! electrons. `elements(i)` (1..118) names the element whose basis
         !! trc_set_basis_json looks up and whose shape every atom-driven piece
         !! (the DFT/NLC grid, SAD/SADQ/SAP) follows for atom `i`; `trc_set_molecule`'s
         !! own `z(i)` stays what drives the physics (nuclear repulsion and
         !! attraction, the electron count, PCM's nuclear potential, the
         !! Hellmann-Feynman gradient terms). A ghost is `z(i) == 0` with
         !! `elements(i) >= 1`: a monomer run in its dimer's basis, say,
         !! z(i) = 0 but elements(i) names the atom whose shells still sit
         !! there. A normal atom needs no call here -- trc_set_molecule
         !! already defaults `elements` to nint(z).
         !!
         !! Call this AFTER trc_set_molecule and BEFORE trc_set_basis_json/
         !! trc_set_aux_json/trc_set_jkfit_json: those look the basis up by
         !! element, so changing it after they ran would leave the loaded
         !! shells on the wrong atoms. Refused once any of the three has run;
         !! call trc_set_molecule again (which also resets `elements`) to
         !! start over.
         !!
         !! `natm` must equal trc_set_molecule's own count, in the same atom
         !! order; terco copies `elements`, the caller's array need not
         !! outlive this call. Invalidates the last SCF/gradient/
         !! polarizability result exactly as trc_set_molecule does, resets a
         !! TRC_GUESS_GIVEN guess to SAD (the old density's shape no longer
         !! has to match) and releases any --df fit.
         !!
         !! trc_set_charge and trc_set_geometry keep whatever `elements` this
         !! call (or trc_set_molecule's own default) last set -- neither
         !! changes the atom count or which element sits where.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: natm
         integer(c_int), intent(in) :: elements(*)
      end function trc_set_elements

      integer(c_int) function trc_set_charge(handle, charge, multiplicity) bind(c) result(res)
         !! Change the electron count on the SAME molecule, basis, auxiliary
         !! and jkfit bases -- unlike trc_set_molecule, which always
         !! releases any --df fit, this keeps `cx%dfjk`/`cx%df_fit_ok`: a
         !! fit depends on the geometry and the two bases (the metric, the
         !! three-centre tensor and its Cholesky factor -- see
         !! trc_scf_df.F90's `df_jk_setup`'s own header, "meant to survive
         !! across more than one trc_scf_run on the same geometry"), never
         !! on the electron count, so an ionisation series on one handle
         !! (N, N+1, N-1, ...) fits once and reuses it for every charge
         !! state instead of repeating the metric/Cholesky/3c/trsm for each.
         !!
         !! Same multiplicity check as trc_set_molecule (2S+1 >= 1); whether
         !! charge and multiplicity actually fit the electron count is
         !! trc_run_scf's own check, exactly as it is reached through
         !! trc_set_molecule.
         !!
         !! Invalidates the last SCF/gradient/polarizability result
         !! (invalidate_runs) and any TRC_GUESS_GIVEN density: a density
         !! from the OLD electron count's own occupation is not a guess for
         !! the new one, even where its shape happens to still match, so
         !! the guess kind resets to TRC_GUESS_SAD. Every other guess kind
         !! (CORE/GWH/SAD/SADQ/SAP) carries no state keyed to the old
         !! charge and is left as the caller set it.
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
         !! An explicit effective core potential, a MolSSI BSE JSON file's own
         !! `ecp_potentials`/`ecp_electrons` -- overriding auto-attach from the
         !! orbital basis file itself (ECP_DESIGN.md's DECIDED rule 2: a basis
         !! file that carries its own ecp_potentials attaches automatically
         !! when trc_set_basis_json loads it; this picks a DIFFERENT file
         !! instead). Call this BEFORE trc_set_basis_json: the attach itself
         !! happens there, once the molecule's elements are known, so a basis
         !! already loaded is refused (TRC_ERR_STATE) rather than left stale.
         !! A caller still passes the BARE atomic number to trc_set_molecule
         !! either way -- terco reduces it internally (at_z -= ncore per atom)
         !! and lowers the electron count by the same sum; nothing about
         !! trc_set_molecule or trc_set_charge changes.
         !!
         !! trc_set_basis_json refuses (TRC_ERR_BADARG) an orbital basis that is
         !! valence-only for an element this file has no ECP for, or one with
         !! another core count: every real atom whose basis entry carries
         !! ecp_potentials needs an ECP replacing exactly that many electrons.
         !! While this path is set, trc_set_basis_arrays and
         !! trc_set_basis_libcint are refused (TRC_ERR_STATE): neither can attach
         !! an ECP. trc_set_molecule clears it.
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
         !! Override the PCM cavity radii table (trc_pcm_radii.F90) with
         !! explicit, FINAL (already-scaled) per-atom radii in bohr,
         !! trc_set_molecule's own atom order -- for a caller whose own PCM
         !! reference used a different van der Waals table or scale than
         !! terco's default (pyscf's modified Bondi, radii_scale 1.2): mqc's
         !! own convention is plain Bondi (hydrogen 1.20 Angstrom, not
         !! terco's 1.10) times 1.2, which the two backends otherwise
         !! disagree on by construction (water cpcm/PBE0: E_diel -0.011577
         !! here against -0.010200 there, 556 against 566 kept surface
         !! points) -- not a bug in either, a different cavity. This makes
         !! them agree by construction instead.
         !!
         !! natm = 0, or a NULL radii, clears the override, back to the
         !! table and radii_scale; natm must otherwise equal the molecule's
         !! own atom count. Invalidates the last SCF result, as trc_set_pcm
         !! does. Kept across trc_set_charge (the molecule, and so the
         !! cavity's atoms, are unchanged); cleared by trc_set_molecule,
         !! which can change the atom count and order the override was
         !! given in.
         !!
         !! A GHOST atom (trc_set_elements) would get no PCM sphere, so an
         !! entry here for one is IGNORED, not refused: the override is only
         !! ever read for an atom that still has a sphere to place. (PCM with
         !! ghosts is refused at trc_run_scf for now; see elements_refusal.)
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
         !! The SCF's convergence aids beyond trc_set_convergence's DIIS size
         !! and trc_set_level_shift (trc_scf_options_t's own comments have the
         !! measurements behind each default):
         !!
         !!   adiis       1 turns on ADIIS (Hu & Yang) between the damped start
         !!               and CDIIS; 0 off (the default). It earns its keep on
         !!               hard cases -- small gaps, charged open shells -- where
         !!               CDIIS alone stalls with |FDS - SDF| stuck near 1e-2.
         !!   ndamp       damped steps before DIIS; -1 by spin (0 closed shell,
         !!               4 open shell), the default.
         !!   damp        weight of the new density while damping, (0, 1];
         !!               default 0.3.
         !!   diis_start  commutator norm below which DIIS may start; -1 by spin,
         !!               the default.
         !!
         !! Takes effect at the next trc_run_scf, for every SCF the handle runs
         !! after it (trc_fukui_hirshfeld's three included).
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
         !! Two aids for small-gap SCFs (charged open shells, a Fukui ion)
         !! where CDIIS stalls with the occupation flipping between iterations.
         !! Both act on the eigenproblem of rank 0 alone, so unlike trc_set_soscf
         !! they are not refused with an open shell, a functional, a continuum
         !! solvent, --df or more than one rank (O3+ 6-31G* with both aids gives
         !! the same energy and iteration count on one, two and three devices,
         !! with and without IEF-PCM):
         !!
         !!   mom                1 occupies by maximum overlap with the previous
         !!                      density, starting at the first iteration with
         !!                      DIIS on and either a starting density the caller
         !!                      chose (trc_set_guess GIVEN, PROJECTED) or
         !!                      |FDS - SDF| < 0.1, and staying on; aufbau before
         !!                      that. The guesses terco builds itself (SAD, SADQ,
         !!                      SAP, MINAO, GWH, core) wait for the 0.1 gate. 0
         !!                      aufbau throughout (the default).
         !!   level_shift_until  keep trc_set_level_shift's shift on through
         !!                      DIIS until |FDS - SDF| falls below this; 0 (the
         !!                      default) drops it when DIIS starts. An iteration
         !!                      that can converge is never shifted. A shift this
         !!                      keeps on is dropped for the rest of the run, with
         !!                      one message, once the commutator has not improved
         !!                      by a factor 2 over 10 such iterations: a
         !!                      threshold below where the shifted run parks must
         !!                      not stop a run from converging.
         !!
         !! Takes effect at the next trc_run_scf, for every SCF the handle runs
         !! after it (trc_fukui_hirshfeld's three included). With `mom` a symmetry
         !! request of on/auto runs in C1 and a named group is refused. (ABI 1.26.)
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: mom
         real(c_double), value :: level_shift_until
      end function trc_set_scf_stabilise

      integer(c_int) function trc_set_gdm(handle, on, start, max_rotation) bind(c) result(res)
         !! Geometric direct minimisation (Van Voorhis and Head-Gordon, Mol. Phys.
         !! 100, 1713 (2002)), an aid for SCFs that DIIS cannot converge: an
         !! L-BFGS minimisation over occupied-virtual orbital rotations that takes
         !! over from DIIS once |FDS - SDF| < `start`, and accepts a step only if
         !! the energy does not rise (trc_scf_options_t%gdm has the details).
         !!
         !!   on            1 turns GDM on; 0 off (the default).
         !!   start         commutator norm at which DIIS hands over; 0 for the
         !!                 library's default (0.1). Must be >= 0.
         !!   max_rotation  largest element of the orbital rotation (kappa) of one step; 0 for the
         !!                 library's default (0.2). Must be >= 0.
         !!
         !! Works with restricted and unrestricted references, functionals
         !! (VV10 included), continuum solvents, density fitting and several
         !! ranks; refused at the next trc_run_scf together with fractional
         !! occupations and with trc_set_soscf. Measured caveats: it keeps the
         !! occupation it starts from, so started too early from a poor guess it
         !! can land on a higher state (the run warns when the final orbitals are
         !! not in aufbau order); with trc_set_scf_stabilise's mom, a non-aufbau
         !! occupation held by MOM at the handover makes GDM decline and the run
         !! continues as a MOM run; and where DIIS works it is slower (about 1.8
         !! times the iterations on a flat mode), so it is an aid for stalled
         !! cases, not a default. A 39-atom open-shell cation (UKS
         !! wB97X-V/def2-SVP, IEF-PCM) that DIIS left unconverged after 100
         !! iterations converged in 46, to the same energy on 1, 2 and 3 GPUs.
         !!
         !! Takes effect at the next trc_run_scf, for every SCF the handle runs
         !! after it (trc_fukui_hirshfeld's three included). With `on` a symmetry
         !! request of on/auto runs in C1 and a named group is refused. (ABI 1.27.)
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
         !! How the particle-particle ladder is formed, which routine computes (T)
         !! and how much memory the tiled one may take; none of them changes the
         !! energy. `ladder` is 0 to choose by operation count, 1 to assemble the
         !! (ac|bd) integrals in column batches, 2 to contract the three-index
         !! factors directly and never form them. `triples_routine` is 0 for the
         !! build's default (the ijk routine in a device build, the reference
         !! one in a host build), 1 for the reference routine, which runs on the
         !! host from the host copies, 2 for the tiled routine, the device one
         !! over virtual triples, which also runs on the host, more slowly, 3 for
         !! the ijk routine, the device one over occupied triples, 4 for the vtile
         !! routine, the device one over occupied triples in tiles of virtuals, whose
         !! memory is set by the tile width and holds no array of v^3 (it shares the tiles over ranks; its
         !! budget is the whole plan, 0 sizes it from 80 % of the free device memory), 5 (ABI 1.42) for the vblock
         !! routine, the device one over blocks of three virtual tiles and blocks of occupied orbitals, whose device
         !! memory is set by the two widths alone (planned from the free device memory, or from the budget as the whole
         !! plan); it shares its units over ranks, and reads t2 from the node's amplitude store when
         !! `TERCO_RCCSD_T_STORE=on`. `auto` still picks ijk.
         !! `triples_budget_mib`
         !! is the memory, in MiB and not necessarily whole, of the working tile of
         !! the routine that runs: the tiled routine's W (6 o^3 doubles, 48 o^3
         !! bytes per triple of virtuals, o active occupied orbitals) or the ijk
         !! routine's Q (24 v^3 bytes per occupied triple, v virtual orbitals).
         !! 0 is the routine's default: 1024 MiB for the tiled routine, 2048 MiB
         !! for the ijk one. Only the ijk routine raises its default to one
         !! triple when that is more, so its default never refuses; the tiled
         !! routine does not, and its 1024 MiB default does not hold one triple
         !! from o = 282. The reference routine has no budget. A budget below one
         !! triple of the routine that runs (the default one counts: the ijk
         !! routine in a device build and over several ranks; 1024 MiB holds one
         !! ijk triple only up to v = 355) makes the (T) step refuse once the
         !! RI-CCSD has converged (trc_run_rccsd returns TRC_ERR_UNSUPPORTED, the
         !! converged RI-CCSD stays readable). The tile is not all of (T)'s
         !! memory: the tiled routine's repacked amplitudes come on top, and the
         !! ijk routine's cache of integral slices is sized by the code, not by
         !! the budget: on a device build from the free device memory as
         !! max(min(0.8 free, free - 2 GiB) - the rest of its plan, 0) bytes,
         !! never fewer than 4 slices (so it can exceed 80 % of the free memory)
         !! nor more than 2 o; in a host build, or when the free memory is
         !! unknown, 16 GiB under the same clamp. A
         !! negative, NaN or infinite budget, or one above 1e12 MiB, is refused.
         !! An unrestricted (UHF) reference has its own ladder and (T): trc_run_rccsd refuses `ladder` 1 or 2 and
         !! `triples_routine` 2 to 5 (tiled, ijk, vtile, vblock) for it; `triples_routine` 0 is its GEMM
         !! routine in every build (on the device in a device build, on the CPU in a host build), 1 its host
         !! reference (small systems only), and the budget is the
         !! GEMM routine's tile (2048 MiB by default, raised to one triple; a triple takes about 16 v^3 bytes, v the larger
         !! virtual count of the two spins: the two frames of a mixed-spin tile). An explicit budget below one triple makes
         !! the (T) refuse as above, and
         !! trc_run_rccsd warns of it before the iterations.
         !! Clears a stored RI-CCSD result.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: ladder
         integer(c_int), value :: triples_routine
         real(c_double), value :: triples_budget_mib
      end function trc_set_rccsd_algorithm

      integer(c_int) function trc_set_rccsd_gather(handle, mode) bind(c) result(res)
         !! Whether a multi-rank RI-CCSD solve that took the slab route gathers its converged t2 onto the ranks: 0 auto (the memory
         !! verdict of the node decides), -1 off (the solve ends slabs-only: only the vblock (T) reads the amplitudes, through the
         !! node's amplitude store). There is no "on": a gather the memory verdict refused cannot be forced, so any other value is
         !! refused. The energy does not change. A solve that did not take the slab route, or one rank, ignores it. Over ranks the
         !! worst setting wins, so every rank ends the same way. Clears a stored RI-CCSD result.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         integer(c_int), value :: mode
      end function trc_set_rccsd_gather

      integer(c_int) function trc_run_scf(handle) bind(c) result(res)
         !! Needs the molecule and the basis. Builds the guess it was asked for,
         !! runs, keeps everything in the context.
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
      end function trc_run_scf

      integer(c_int) function trc_set_geometry(handle, xyz) bind(c) result(res)
         !! Move every atom to a NEW geometry, same molecule and atom order
         !! `trc_set_molecule` built (same count, same nuclear charges, same
         !! charge/multiplicity) -- the one call a geometry optimiser's step
         !! loop needs between gradients. Built on `hessian_set_geometry`
         !! (trc_run_hessian's own displacement primitive, PRIVATE until now):
         !! moves the orbital basis's centres in place, and the auxiliary/
         !! jkfit bases' if present, then invalidates exactly as that routine
         !! does -- the last SCF/gradient/polarizability/Hessian result, the
         !! DFT grid cache and the --df fit, all geometry-dependent.
         !!
         !! `trc_set_molecule` is NOT a substitute for this: it replaces
         !! `cx%at_z`/`cx%at_r` and invalidates the same things, but it never
         !! touches a basis already built (`cx%bb`/`cx%ab`/`cx%jb`) -- the
         !! shells stay at their OLD centres, which is correct for setting up
         !! a NEW molecule before any basis exists, and wrong for moving the
         !! atoms of one that already has one. A caller wanting the latter
         !! (an optimiser, or trc_run_hessian's own displacements) uses this.
         !!
         !! `xyz` is atom-major Bohr (x1 y1 z1 x2 ...), the same convention
         !! `trc_set_molecule` takes and `trc_gradient` returns, length
         !! 3*natm. A guess density/orbitals carried across the move (SAD
         !! stays SAD; TRC_GUESS_GIVEN's density and TRC_GUESS_PROJECTED's
         !! "this context's last converged orbitals" are both still valid at
         !! the new geometry -- that overlap-reprojection is exactly what
         !! TRC_GUESS_PROJECTED is for) is a caller choice, not this call's.
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), value :: handle
         real(c_double), intent(in) :: xyz(*)
      end function trc_set_geometry

      integer(c_int) function trc_run_gradient(handle) bind(c) result(res)
         !! The full analytic RHF/UHF nuclear gradient at the converged SCF
         !! this context already holds (trc_scf_grad%trc_scf_gradient: the
         !! one-electron terms, eri%gradient's two-electron part, and nuclear
         !! repulsion -- see that module's own header for the assembly order
         !! and the factor of 1/2). When the orbital basis is spherical,
         !! `trc_scf_gradient` itself folds D and W to the Cartesian space the
         !! derivative kernels need (T D T^T) before touching an integral;
         !! nothing here has to know which case it is in.
         !!
         !! Reuses `cx%la` (initialised once per context by `trc_run_scf`,
         !! released only at `trc_destroy`) rather than a `trc_linalg_t` of
         !! its own: a second handle here would need its own release before
         !! going out of scope (trc_linalg_t has no finalizer), for no reason
         !! -- the gradient's GEMMs are the same size `cx%la` was already
         !! sized for.
         !!
         !! NOT refused any more: a functional with VV10 nonlocal correlation
         !! (wB97X-V). `trc_scf_gradient` adds trc_vv10_grad%vv10_grad_add's
         !! term on top of the semilocal one, on VV10's own grid
         !! (`cx%opts%nlc_grid_level`, the SAME level the SCF itself converged
         !! it on). Meta-GGAs run too (trc_xc_grad's tau term), wB97M-V
         !! included: a meta-GGA with VV10 and its own range-separated
         !! exchange, each piece the same one its GGA counterpart uses.
         !!
         !! REFUSED, clearly, rather than attempted:
         !!   - a double hybrid on a meta-GGA base (none is registered): its
         !!     relaxed gradient would need a meta-GGA CPKS kernel.
         !!   - RI-MP2 over anything but a restricted RHF or LDA/GGA KS
         !!     reference on one rank: an unrestricted one (UHF, UKS), a
         !!     meta-GGA, range-separated or VV10 functional, a
         !!     spin-component-scaled double hybrid (none is registered), a
         !!     multi-rank context, or dropped functions
         !!     (gradient_capability_check's own messages).
         !!
         !! RI-CCSD (ABI 1.39) AND RI-CCSD(T) (ABI 1.41). After a converged
         !! trc_run_rccsd this is d(E_RHF + E_RI-CCSD)/dR, or with (T)
         !! d(E_RHF + E_RI-CCSD(T))/dR, frozen core included, as the run's
         !! trc_set_rccsd had it (trc_rccsd_grad%trc_rccsd_gradient: with (T) a
         !! reverse pass over the triples, then Lambda, densities, Z-vector,
         !! derivative integrals). The (T) of the gradient is always the
         !! occupied-driven reverse pass with its own sizes: trc_set_rccsd_algorithm's
         !! `triples_routine` and budget choose how the energy's (T) is computed only.
         !! The integrals are rebuilt and the solver restarted from the amplitudes
         !! the run left on the host (one iteration on water/cc-pVDZ), so no device
         !! memory is held between the two calls. trc_set_rccsd_convergence's
         !! thresholds, iteration limit and DIIS size also drive the Lambda
         !! equations: the gradient is as converged as they are (water/cc-pVDZ with
         !! the SCF and amplitudes at their defaults: 1e-8 Eh/Bohr from pyscf, 1.2e-8
         !! with (T)).
         !! trc_set_rccsd's aux_block does not bound the gradient's own three-index
         !! blocks, which are sized from the free device memory. Refused,
         !! TRC_ERR_UNSUPPORTED (what the settings decide, trc_check_rccsd_gradient
         !! says before the SCF): an open shell (the open-shell RI-CCSD(T) has no
         !! gradient) or Kohn-Sham reference, an effective core potential, PCM, a
         !! --df reference, an SCF taken from a file (trc_load_scf), a basis above
         !! the derivative kernels' ceilings, ghost atoms, a frozen orbital
         !! degenerate with a correlated one, more than one rank, device memory
         !! that does not fit, and a run whose (T) failed after the RI-CCSD
         !! converged.
         !! TRC_ERR_NOCONV when the Lambda or Z-vector equations do not converge.
         !! After a RI-CCSD that did not converge the gradient is the SCF's, as
         !! trc_energy is. trc_run_hessian still refuses after RI-CCSD.
         !!
         !! RI-MP2 AND DOUBLE HYBRIDS. After a successful trc_run_rimp2 the
         !! energy this context reports (trc_energy) is E_ref + c E_RI-MP2 --
         !! E_ref the RHF or KS energy, c a double hybrid's PT2 fraction or one
         !! -- and this differentiates THAT: trc_rimp2_grad%trc_rimp2_gradient,
         !! with the same frozen core, pair-list threshold and (for a KS
         !! reference) functional and grid settings the energy used. A
         !! four-centre reference keeps its Z-vector against the exact orbital
         !! Hessian (CPHF, or CPKS with the XC kernel); a --df one
         !! (trc_set_df) differentiates the fitted SCF it converged, its
         !! Z-vector, potentials and two-electron derivative all over
         !! `cx%dfjk` (the XC kernel and potential derivative on the SCF's
         !! grid). A later trc_run_scf clears the RI-MP2 result, and the
         !! gradient is the SCF's again. (ABI 1.15: a double hybrid's
         !! gradient was refused before.)
         !!   - --df outside the DF-SCF's own scope (unrestricted,
         !!     range-separated -- the SCF refuses those first), or with the fit
         !!     gone. A --df gradient otherwise runs the FITTED J/K gradient
         !!     (trc_scf_grad_df.F90) over `cx%dfjk`, the fit the SCF used.
         !!     (ABI 1.34: a spherical orbital basis was refused before.)
         !!
         !! NOT refused any more: PCM (C-PCM/IEF-PCM). `trc_scf_run` releases
         !! its own continuum at the end of a run, the same as its pair list
         !! and ERI engine (trc_scf_grad.F90's own header), so this rebuilds
         !! one fresh, below, at `cx%opts%pcm_model`/`pcm_eps`/`pcm_lebedev`/
         !! `pcm_radii_scale`/`pcm_radii_override` -- the SAME settings
         !! `trc_run_scf` built its own continuum with, at a geometry
         !! `cx%scf_ok` already guarantees is unchanged. `trc_scf_gradient`
         !! solves it at this run's own density (one more triangular solve
         !! through the already-factored K) and adds grad_qv + grad_nuc +
         !! grad_solver (`trc_pcm_grad%pcm_grad_add`'s own header).
         !!
         !! A multi-rank context (`cx%fcomm /= -1`) is NOT refused: the
         !! gradient is not rank-split yet, so rank 0 computes it alone and
         !! broadcasts it, with a warning (see the comment at the call). Only
         !! rank 0's device rebuilds the full pair list, Schwarz screen and ERI
         !! structures for it, which is the memory a split SCF avoided; a real
         !! split is the follow-up. `eri%gradient` itself already supports one
         !! (`this%rank`/`this%nranks`, `sum_ranks`'s allreduce) once
         !! `trc_scf_gradient` passes its `eri%build` a `comm`.
         !!
         !! A plain LDA/GGA functional, a GLOBAL hybrid of one (b3lyp and
         !! friends), or a RANGE-SEPARATED hybrid (wb97x and friends: nonzero
         !! `func%omega`/`exx_lr`, `nlc_b`/`nlc_c` still zero) is NOT refused:
         !! `func` is looked up again here (same `xc_functional_by_name`
         !! trc_set_method already validated the name with) and handed to
         !! `trc_scf_gradient`, along with the SAME grid settings
         !! (`cx%opts%grid_level`, `grid_max_pts`, `rho_tol`) the SCF itself
         !! converged with -- the gradient's quadrature has to be the SCF's,
         !! or the two are not derivatives of the same energy.
         !! `trc_scf_gradient` itself builds the erf(omega r)/r long-range
         !! exchange term (a second eri%gradient pass, its own header) and
         !! trc_xc_grad%xc_grad_add computes the functional's semilocal
         !! GGA part exactly as for any other GGA -- see that module's own
         !! header on why `omega`/`exx_lr` do not affect it.
         !!
         !! GRID REUSE. `cx%kgrid`, the SCF's own grid(s) kept alive since
         !! `trc_run_scf` (`context_box%kgrid`'s own header), is handed
         !! straight to `trc_scf_gradient` when it is built AND matches
         !! every setting the gradient's quadrature has to match the SCF's
         !! on (`reuse_grid`/`reuse_nlc`, below) -- the same list this
         !! routine's own header already promises (grid level, max points
         !! per batch, rho_tol, nlc grid level); geometry and basis are
         !! covered for free, because ANY change to either would have
         !! cleared `cx%scf_ok` (`invalidate_runs`) before this point could
         !! ever be reached. Otherwise `trc_scf_gradient` rebuilds exactly as
         !! it always has -- this is a pure performance path, never a
         !! correctness one: `grid`/`xg` are read-only there, so a mismatch
         !! caught here is the only thing standing between "reuse" and
         !! "quietly wrong".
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
         !! PCM, density fitting (trc_set_df), an SCF loaded from a file,
         !! symmetry with a named group, l above the derivative kernels'
         !! ceilings, more than one rank. Collective over trc_set_comm's
         !! communicator. What only a finished run knows (convergence, dropped
         !! functions, the occupation, degeneracies, memory) is not checked.
         !! (ABI 1.39; (T) accepted since 1.41.)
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
         !! reference outside the gradient's scope (unrestricted, PCM, a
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

      integer(c_int) function trc_run_hessian(handle) bind(c) result(res)
         !! A finite-difference Cartesian Hessian from this context's own
         !! analytic gradient, central differences at trc_set_hessian_step's
         !! own h (default 0.005 Bohr) around the converged SCF this context
         !! already holds (trc_run_scf; trc_gradient's reference "run the
         !! SCF first" state requirement, same as trc_run_gradient):
         !!
         !!   H[k,j] = (g_j(x + h e_k) - g_j(x - h e_k)) / (2h)     Eh/Bohr^2
         !!
         !! k = 3*(atom-1)+{x,y,z}, 1-based, row = the displaced coordinate,
         !! then symmetrised, H <- (H + H^T)/2. 6N displaced SCF+gradient
         !! pairs plus one more to restore the reference state (below).
         !!
         !! REFUSED UP FRONT, before any displacement spends SCF time:
         !!   - no SCF yet, or one that did not converge (TRC_ERR_STATE);
         !!   - more than one rank (trc_set_comm): the loop below is already
         !!     written so a later split is "rank r takes k = r, r+P, ..."
         !!     plus a reduction over the gradients, but nothing here runs
         !!     that split yet (TRC_ERR_UNSUPPORTED);
         !!   - anything trc_run_gradient itself would refuse (an RI-MP2/
         !!     double-hybrid reference outside the RI-MP2 gradient's scope,
         !!     --df outside its own scope -- gradient_capability_check, the
         !!     SAME check trc_run_gradient makes, so the two can never
         !!     disagree about what runs);
         !!   - PCM: the analytic PCM gradient is validated, a finite
         !!     difference of it is not yet;
         !!   - a non-positive step (trc_set_hessian_step already refuses
         !!     one, so this is the backstop, not the primary gate).
         !!
         !! RI-MP2 AND DOUBLE HYBRIDS. When this context holds an RI-MP2
         !! result (trc_run_rimp2 after the reference SCF), every displaced
         !! SCF is followed by its own trc_run_rimp2, so each gradient is the
         !! correlated one trc_run_gradient returns there -- the derivative of
         !! E_ref + c E_RI-MP2, the energy trc_energy reports (c a double
         !! hybrid's PT2 fractions, or one) -- and the Hessian is that
         !! energy's. The restored reference gets its trc_run_rimp2 again too.
         !! (ABI 1.19: this was refused before.) Without an RI-MP2 result the
         !! Hessian is the SCF energy's, as trc_run_gradient's gradient is.
         !!
         !! SCF CONVERGENCE AT THE DISPLACED POINTS. FD noise is of order
         !! (gradient error)/(2h) = 100x the gradient error at h = 0.005, so
         !! the displaced SCFs need tighter convergence than a single point
         !! (water/STO-3G: HESSIAN_MAX_CONV_ENERGY/HESSIAN_MAX_CONV_DIIS
         !! below say how much). This context's OWN conv_energy/conv_diis (trc_set_
         !! convergence) are tightened to at least those floors for every
         !! displaced SCF -- never loosened, so a caller who already asked
         !! for tighter still gets it -- and restored to the caller's own
         !! values before this returns, success or failure.
         !!
         !! WARM START. Every displaced SCF starts from THIS run's own
         !! converged density (TRC_GUESS_GIVEN), not the previous
         !! displacement's -- no guess drift accumulates across 6N points.
         !! The reference density, this context's guess kind/density and
         !! conv_energy/conv_diis are all restored before returning.
         !!
         !! A displaced SCF that fails to converge, or a gradient that
         !! fails, stops the loop (TRC_ERR_NOCONV or whatever status that
         !! call returned) rather than filling the Hessian with whatever
         !! that point produced; the context is still restored to the
         !! reference geometry/density before returning, as on success.
         !!
         !! RESTORING THE REFERENCE STATE. After the loop (success or
         !! failure), the geometry goes back to the one this context held
         !! when trc_run_hessian was called, and the reference SCF is RE-RUN
         !! (warm-started from its own converged density, so it reconverges
         !! in very few iterations) rather than merely remembered -- cheap
         !! next to 6N displaced solves, and it leaves cx%res/cx%grad in
         !! whatever state an ordinary trc_run_scf leaves them (grad_ok
         !! false; call trc_run_gradient again for the reference gradient).
         !! This context's guess kind/density, as set before this call, are
         !! restored afterwards too, for the same reason the convergence
         !! settings are: trc_run_hessian's own internal warm start must not
         !! leak into what a caller sees after it returns.
         !!
         !! trc_hessian reads the result out; cx%hess is deallocated and
         !! hess_ok left false on any failure, so a caller cannot read a
         !! partial Hessian by mistake.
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
         !! The static dipole polarizability at the converged SCF this
         !! context already holds: CPHF (trc_cphf%trc_scf_polarizability)
         !! for RHF or UHF, Hartree-Fock only; CPKS
         !! (trc_cpks%trc_scf_polarizability_rks) when a functional is set --
         !! restricted only, trc_cpks has no unrestricted entry. Builds its
         !! own pair list and ERI engine at the context's own screening
         !! threshold, and (for CPKS) its own XC grid from `cx%res%grid_r`/
         !! `grid_w` -- the SAME quadrature `trc_run_scf` converged the
         !! density with, since a CPKS response built on a different grid is
         !! not a derivative of the energy that converged. All three are
         !! released before returning; `cx%la` is reused, as `trc_run_gradient`
         !! reuses it.
         !!
         !! REFUSED, as `trc_run_gradient` is and for the same reasons: a
         !! correlated (RI-MP2 or double-hybrid) reference, `--df`, PCM, or a
         !! multi-rank context. An unrestricted functional reference is
         !! refused here too (`trc_cpks` has nothing else to call). A
         !! meta-GGA or double-hybrid functional cannot reach this point at
         !! all -- `trc_set_method` already refused it.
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

      integer(c_int) function trc_set_tddft(handle, nroots, tda, singlet, target_root, grid_response) bind(c) result(res)
         !! What trc_run_tddft computes: the lowest `nroots` roots (at least 1),
         !! in the Tamm-Dancoff approximation when `tda` is non-zero (CIS for
         !! Hartree-Fock) and the full RPA (TDHF, Casida) when it is zero;
         !! `singlet` must be non-zero (triplets are not implemented and are
         !! TRC_ERR_UNSUPPORTED); `target_root` is the root, 1-based and at most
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
         !! would give -- a triplet, an unrestricted reference, a meta-GGA,
         !! range-separated, VV10 or double-hybrid functional, an f basis,
         !! a continuum solvent, more than one rank, an RI-MP2 or RI-CCSD
         !! result held, and with `gradient` a --df reference (the excited-state gradient over a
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
         !! The excitation energies, oscillator strengths and (RPA) de-excitation
         !! weights of the lowest trc_set_tddft roots at the converged
         !! closed-shell SCF this context holds, TDA or full RPA, Hartree-Fock or
         !! a LDA/GGA/global-hybrid functional (trc_tddft_run.F90's header has the
         !! method). Builds its own pair list and ERI engine at the context's
         !! screening threshold and, for Kohn-Sham, reuses the SCF's grid when the
         !! context kept it. Results: trc_tddft_nroots, trc_tddft_energies,
         !! trc_tddft_character, trc_tddft_energy. (ABI 1.35: a spherical orbital
         !! basis was refused before. ABI 1.36: a --df reference was refused before; it
         !! is now solved over the fit the SCF converged with, and the pair
         !! list is the transition dipoles' alone.)
         !!
         !! After it, trc_run_gradient is the gradient of the TARGET root's total
         !! energy (trc_set_tddft), grid response included unless it was turned
         !! off; a later trc_run_scf drops the result and the gradient is the
         !! SCF's again. trc_run_hessian refuses.
         !!
         !! Refused with TRC_ERR_STATE (no converged SCF, or a --df fit dropped
         !! since the SCF) or TRC_ERR_UNSUPPORTED (trc_check_tddft's list, and
         !! a non-aufbau reference, RI-MP2/RI-CCSD results held, more than one
         !! rank, symmetry that is not lenient);
         !! TRC_ERR_NOCONV when the Davidson iteration does not converge.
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
         !! RI-CCSD, and (T) when trc_set_rccsd asked for it, on the converged
         !! Hartree-Fock reference in the context, with the auxiliary basis
         !! trc_set_aux_json set. A restricted (RHF) reference runs the
         !! closed-shell solver, whose equations are those of the DF-CCSD and (T)
         !! of PySCF's rccsd/ccsd_t. An unrestricted (UHF) one, open-shell or a
         !! closed shell forced unrestricted (trc_set_unrestricted), runs the
         !! open-shell solver (PySCF's uccsd/uccsd_t, canonical UHF orbitals), on
         !! one rank; trc_rccsd_spin_energies and trc_rccsd_spin_dimensions give its
         !! spin parts and spaces (ABI 1.40: refused before).
         !!
         !! Refused, with TRC_ERR_STATE: no SCF has run, it did not converge, or
         !! no auxiliary basis was set. Refused, with TRC_ERR_UNSUPPORTED, each
         !! with its reason in trc_message: a Kohn-Sham reference, an effective core potential, linearly
         !! dependent functions dropped (the message names trc_set_lindep), a
         !! non-aufbau reference (an occupation kept by mom or reached by gdm, as
         !! for trc_run_rimp2), the (T) routine over several ranks (above), a basis
         !! above this build's density-fitting ceilings (TERCO_DF_LMAX,
         !! TERCO_DF_LMAX_AUX). A frozen core that leaves no
         !! occupied orbital is TRC_ERR_BADARG. A continuum solvent is not
         !! refused, as for RI-MP2: the correlation is computed on the orbitals of
         !! the solvated SCF without a solvent response of its own. For an
         !! unrestricted reference also TRC_ERR_UNSUPPORTED: more than one rank,
         !! the closed-shell ladder forms (trc_set_rccsd_algorithm ladder 1 or 2),
         !! the closed-shell (T) routines (triples_routine 2 to 5, with (T)), the streamed or node-shared
         !! (vv|P) set on (the Fortran-only trc_set_rccsd_vv_stream / trc_set_rccsd_vv_shared), a
         !! spin with no occupied orbital at all while the other has two or more
         !! (triplet H2; the integrals' message, passed on), and the open-shell
         !! solver's own refusals (device memory, with the sizes); and
         !! TRC_ERR_BADARG for a frozen core larger than either spin's occupied
         !! count or one that leaves a spin without an active occupied orbital
         !! while the other keeps two or more. Fewer than two correlated electrons
         !! in all (the H atom; Li or Na with its core frozen) is not refused: the
         !! run succeeds at once with every correlation energy exactly 0 (MP2,
         !! CCSD and (T)), converged with 0 iterations, and says so in the log.
         !!
         !! RI-MP2 and RI-CCSD share trc_energy, and the later run wins: a
         !! successful trc_run_rccsd drops a stored RI-MP2 result, and
         !! trc_run_rimp2 drops a stored RI-CCSD one. A refused run leaves the
         !! other method's result alone; it drops its own method's earlier one
         !! (as trc_run_rimp2 does), the result being that of the call just made.
         !!
         !! TRC_ERR_NOCONV when the iteration does not converge; the last
         !! energies are then in trc_rccsd_energy (converged = 0), (T) is not run
         !! and trc_energy is the SCF energy. When the CCSD converged but (T)
         !! failed (for example for device memory), the return is the (T) status
         !! (TRC_ERR_UNSUPPORTED) with its message; trc_rccsd_energy still gives
         !! the converged CCSD with has_triples = 0, and trc_energy is the CCSD
         !! total. Device memory, with o active occupied orbitals, v virtual
         !! orbitals, naux auxiliary functions and diis the DIIS size: the
         !! iterations hold 14.8 o^2 v^2 + (o^2 + o v + v^2) naux + 2 diis (o v +
         !! o^2 v^2) doubles plus about 1.2 GB of ladder scratch (the coefficient
         !! 14.8 was fitted before the dense (ia|bc) block of o v^3 doubles was
         !! removed and has not been re-derived since, so it may be off by an
         !! unknown amount). (T) adds, by routine: the ijk one (the default in a
         !! device build and over ranks) 2 o^2 v^2 + 2 o^3 v doubles, its tile of
         !! trc_set_rccsd_algorithm (2 GiB by default) and a cache of integral
         !! slices sized from the free device memory (16 GiB on a host); the
         !! tiled one 2 o^2 v^2 + o^3 v doubles, its tile (1 GiB by default) and
         !! a dense (ia|bc) copy of o v^3 doubles built on entry. docs/sphinx/cli.md has the details
         !! worked out. Over ranks (trc_set_comm, one rank per device, every rank
         !! calls this together): the integrals are built on every rank, the CCSD
         !! iterations run on the first and its result and amplitudes reach the
         !! others, and the (T) is shared (the ijk, vtile and vblock routines
         !! share it, and triples_routine 0 picks ijk over several ranks; 1 (reference) or 2 (tiled) is
         !! TRC_ERR_UNSUPPORTED there). Every rank returns the same status and
         !! energies. After a converged closed-shell run trc_run_gradient is the
         !! RI-CCSD gradient, or the RI-CCSD(T) one with (T) (its own header: only for the
         !! references it takes), and trc_run_hessian and trc_run_polarizability
         !! refuse; after an open-shell run all three refuse. When the gradient
         !! can follow, the converged amplitudes (o v + o^2 v^2 doubles) stay in
         !! host memory until the result is dropped. The device memory of the
         !! open-shell solver and of its (T) is set out in trc_uccsd_driver's and
         !! trc_uccsd_triples_dev's headers.
         !!
         !! On a handle with trc_set_df the call releases the SCF's density fit
         !! before the solve, converged or not (the solver fits its own integrals
         !! and the amplitudes need that device memory: 16 GB at (H2O)6
         !! aug-cc-pVQZ). Until trc_run_scf runs again, which fits anew,
         !! trc_run_tddft returns TRC_ERR_STATE, and trc_run_rimp2 fits its own
         !! integrals where it would have reused the SCF's (the same energy). The
         !! RI-CCSD gradient does not use the fit; where no RI-CCSD result is held
         !! (the run did not converge), a trc_run_gradient that needs the fit
         !! returns TRC_ERR_STATE until then.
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
         !! One of trc_constants' own CODATA 2018 values, by the TRC_CONST_*
         !! selector above, so a host that keeps its own copy of these (a
         !! GAMESS-input front end converting Angstrom to Bohr, say) can read
         !! terco's instead of carrying a second literal that can drift from
         !! this library's. Process-wide; no handle; TRC_ERR_BADARG and
         !! `value` left at 0 for an `id` this build does not know (an older
         !! caller asking for a selector a newer header added, or a typo).
         !!
         !!   TRC_CONST_BOHR_TO_ANGSTROM    Bohr radius, Angstrom
         !!   TRC_CONST_HARTREE_TO_EV       Hartree energy, eV
         !!   TRC_CONST_HARTREE_TO_KCALMOL  Hartree energy, kcal/mol (the
         !!                                 thermochemical calorie)
         !!   TRC_CONST_AMU_TO_ME           atomic mass unit, electron masses
         !!   TRC_CONST_KB_SI               Boltzmann constant, J/K
         !!   TRC_CONST_NA_SI               Avogadro constant, mol^-1
         import :: c_double, c_int
         implicit none
         integer(c_int), value :: id
         real(c_double), intent(out) :: value
      end function trc_physical_constant

      integer(c_int) function trc_functional_info(name, flags, exx, c_os, c_ss) bind(c) result(res)
         !! Look up a functional by name (case-insensitive, trc_xc_functional's
         !! own table) without a context: `flags` is a bitmask --
         !!
         !!   1  known      -- runnable today (trc_set_method would accept it)
         !!   2  hybrid     -- exx or exx_lr nonzero (some exact exchange)
         !!   4  range-separated -- omega nonzero
         !!   8  VV10       -- nlc_b nonzero (nonlocal correlation)
         !!   16 meta-GGA   -- depends on the kinetic-energy density tau; runs
         !!      (bit 1) unless it also needs the density Laplacian (r2SCAN-L),
         !!      which terco does not evaluate (bit 64)
         !!   32 double hybrid -- xc_is_double_hybrid (pt2_cos or pt2_css nonzero)
         !!   64 listed but not runnable -- trc_xc_functional_t%missing is set;
         !!      bit 1 is then NOT set, and `exx`/`c_os`/`c_ss`/the other bits
         !!      reflect only whatever the table's own entry set before
         !!      giving up (most "missing" entries set nothing at all, so
         !!      every other bit and output reads zero -- that is the table's
         !!      gap, not this entry's)
         !!
         !! `exx` is the fraction of ordinary (full-range) exact exchange;
         !! `c_os`/`c_ss` are the opposite-/same-spin RI-MP2 weights a double
         !! hybrid adds on top (both 0 for anything that is not one). An
         !! unknown name returns a non-OK status with flags = 0 and every
         !! output zeroed, rather than TRC_OK with nothing found.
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
         !! Hirshfeld-condensed Fukui indices by finite difference in the
         !! electron count, ported from metalquicha's mqc_czt_fukui
         !! (fukui_indices/fukui_from_states, "hirshfeld" scheme only): three
         !! SCFs on THIS handle -- the converged neutral already here, plus
         !! N+1 and N-1, both doublets --
         !!
         !!   f_A+ = q_A(N) - q_A(N+1)      f_A- = q_A(N-1) - q_A(N)
         !!
         !! condensed by trc_hirshfeld_populations, the SAME partition for all
         !! three states (mqc_czt_fukui.f90's own header: "the three
         !! calculations share one czt_molecule_t, so they see the same
         !! geometry and the same basis functions by construction" -- here,
         !! the same context_box, and trc_set_charge keeps the SAME basis and
         !! --df fit across all three, its own header).
         !!
         !! ONLY for a closed-shell neutral (multiplicity 1, at least two
         !! electrons): mqc's own fukui_indices refuses anything else,
         !! verbatim -- a radical's ions are not both doublets, and guessing
         !! what they should be is a caller decision this entry point does
         !! not make.
         !!
         !! Each ion runs UNSEEDED, from the handle's own guess kind (so
         !! `--guess minao` reaches the ions: a SAD guess stalls an NA-040-type
         !! nitrosamine anion that minao converges), except that SAD becomes
         !! SADQ, the charged-atom guess the CLI picks for any ion, and a guess
         !! that is a stored density (TRC_GUESS_GIVEN, TRC_GUESS_PROJECTED)
         !! belongs to the neutral, so the ions fall back to TRC_GUESS_GWH,
         !! mqc's own default when no neutral orbitals are offered. A caller wanting the
         !! neutral's orbitals to seed the ions instead (mqc's "neutral"
         !! mode) drives the three states by hand: trc_set_charge,
         !! trc_set_guess(TRC_GUESS_GIVEN, ...) and trc_run_scf, exactly what
         !! this function does internally but with its own density.
         !!
         !! Leaves the handle's charge and multiplicity as it found them:
         !! restored after the two ion SCFs, and the neutral SCF is RE-RUN
         !! (warm-started from its own converged density) before this
         !! returns, success or failure -- trc_run_hessian's own restore
         !! pattern (same file, below), because cx%res has to match
         !! cx%charge/cx%multiplicity again, not merely the two scalar
         !! fields.
         !!
         !! TRC_ERR_STATE: no converged SCF yet. TRC_ERR_BADARG: multiplicity
         !! is not 1, fewer than two electrons, an element outside
         !! Hirshfeld's H-Kr recipe, or the condensed indices failing their
         !! one-electron sum rule. TRC_ERR_NOCONV: an ion did not converge.
         !! With more than one rank (trc_set_comm) every rank must make this
         !! call, as for trc_run_scf: the three SCFs are collective, and the
         !! Hirshfeld analysis is replicated (every rank holds the same density
         !! and returns the same indices).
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
         !! Point-group symmetry for the SCF (ABI 1.23). Off by default: a fresh
         !! context's request is "off" ("default" is a name for it), so nothing
         !! changes until a caller asks. "on" (or "auto") asks for the largest
         !! Abelian group of the molecule, D2h or a subgroup (symmetric and
         !! spherical tops and linear molecules use their largest Abelian
         !! subgroup), reports in the caller's input frame and runs in C1, with
         !! one log line, where the symmetric SCF is not supported. A group name
         !! is strict, and must be the detected group
         !! or a subgroup of it (else trc_run_scf refuses). `tol` is the geometry
         !! tolerance in Bohr, or 0 for the default (1e-5). With a group other
         !! than C1, trc_run_scf moves the molecule to the symmetrised, oriented
         !! standard frame and runs the SCF, and any gradient, there; trc_geometry,
         !! trc_gradient, trc_mo_coefficients, trc_density and the borrowed
         !! handles report that frame for a named group and the input frame for
         !! "on"/"auto" (trc_set_symmetry_report_frame overrides).
         !! A named group is refused at the run, not here, for: density
         !! fitting, PCM, fractional occupations, SOSCF, more than one rank, a
         !! given or projected guess, RI-MP2, CPHF/CPKS, the Hessian, Fukui
         !! indices and restarts; an on/auto request falls back to C1 there.
         !! A request longer than 32 characters is refused.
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
         !! The stage times of the context's last run, one named value per call,
         !! in the order the stages ran: `index` counts from 0 up to
         !! trc_timing_count - 1, `name` receives a NUL-terminated dotted name
         !! ("scf.fock_first", "rimp2.step.cholesky", ...) in `name_len` chars,
         !! `value` the seconds, or a count when the last name component starts
         !! with "n_". A buffer of TRC_TIMING_NAME_MAX chars always suffices;
         !! a shorter one that cannot hold the name and its NUL is refused with
         !! TRC_ERR_BADARG (trc_message says the length needed), never cut.
         !! An index outside 0 .. n-1 is TRC_ERR_BADARG too. Only stages the run
         !! had are listed: "scf.*" after trc_run_scf, "dft.*" with a functional,
         !! "dfjk.*" with density fitting, "pcm.*" with a continuum, "rimp2.*"
         !! once the RI-MP2 energy step of the latest trc_run_rimp2 has run (not
         !! when a gradient took the pair energies from its amplitudes).
         !! TRC_ERR_STATE before any SCF. The times are the library's own timers
         !! (the ones the verbose tables print): each Fock, XC and step-table
         !! timer stops after a synchronous device call or an explicit device
         !! wait. A new method adds names under its own prefix; no existing name
         !! changes.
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
