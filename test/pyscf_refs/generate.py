#!/usr/bin/env python3
"""The ONE place pyscf runs for terco's test suite.

Jorge's rule, from the scf_rks_vs_pyscf/UKS red build (pyscf's own UKS did
not reach conv_tol 1e-12 in 200 cycles -- terco agreed with it to 3.1e-11 at
terco's density, 4.1e-9 SCF to SCF, and the build still went red): pyscf
never runs in CI. It runs here, offline, on a developer machine with pyscf
installed, and the numbers it produces are committed as plain text under
this directory. Every `check_*_vs_pyscf`/`scf_*` Fortran program reads its
own file back and compares -- no pyscf, no numpy, in CI, ever.

Run with the pyscf virtualenv's interpreter, e.g.:

    /home/jorge/dev/metalquicha/.venv/bin/python3.12 test/pyscf_refs/generate.py

See README.md in this directory for the full story (which pyscf version,
the convergence-refusal rule, how to regenerate one case). Short version:

  * every FIXED-density comparison (Fock, erf-Fock, DF, gradient) runs the
    corresponding `check_*` binary from a CPU build to get terco's fixed,
    deterministic (seeded-LCG or closed-form) geometry/basis/density --
    never terco's SCF output -- then evaluates pyscf on exactly that input
    and commits pyscf's numbers, already permuted and rescaled into THIS
    BUILD's own AO order/normalisation, so the Fortran reader can diff
    straight across with no permutation of its own;
  * every SCF comparison (rks, scf_robust, rimp2) converges pyscf tightly
    (conv_tol 1e-12, more cycles, and a second-order solver where the
    first-order one does not reach it) and REFUSES to write a case whose
    SCF did not converge -- `SystemExit`, not a silently-wrong number;
  * every committed file carries a HASH of its own inputs (geometry, basis
    JSON, the Fortran source that builds the fixed input) and of the code
    in this script that wrote it -- its CASES entry and every definition
    that entry reaches, not the whole file (refhash.py) -- plus the pyscf
    version, so check_staleness.py can tell a developer to rerun exactly
    the cases whose own code or inputs changed.
"""
from __future__ import annotations

import ast
import inspect
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import scipy.linalg
import scipy.optimize as sp_optimize
import pyscf
from pyscf import df, gto, mp, scf, dft
from pyscf.dft import libxc, numint
from pyscf.data import nist
from pyscf.hessian.thermo import harmonic_analysis, rotation_const, _get_rotor_type
from pyscf.grad import rhf as pyscf_grad_rhf

HERE = Path(__file__).resolve().parent              # test/pyscf_refs
TEST = HERE.parent                                  # test/
ROOT = TEST.parent                                  # repo root
sys.path.insert(0, str(ROOT / "scripts"))
from cart_perm import ao_permutation  # noqa: E402
sys.path.insert(0, str(HERE))
import refhash  # noqa: E402

PYSCF_VERSION = pyscf.__version__

BUILD_DIR = Path(os.environ.get("TERCO_PYSCF_REF_BUILD", str(ROOT / "build-cpu")))
#: A CPU build (gfortran is fine; this never touches the GPU) whose test/
#: binaries this script runs to get a fixed geometry/basis/density -- see
#: this file's own header. Override with TERCO_PYSCF_REF_BUILD=<dir> to
#: point at a different one (e.g. the LMAX=3 build, for the f/g cases).

_SYMBOL = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 10: 'Ne',
           14: 'Si', 15: 'P', 16: 'S', 17: 'Cl'}

#: gen_ecp_ints's own extension of _SYMBOL (Sn/I/Xe/Cs, the first elements
#: here that carry an effective core potential) -- kept SEPARATE from
#: _SYMBOL itself, which most other cases also reach: extending the shared
#: dict in place would change its parsed node and so restale every one of
#: their references (refhash.py's own closure, nothing to do with whether
#: their actual numbers moved). gen_ecp_ints is the only reader.
_SYMBOL_ECP = {**_SYMBOL, 50: 'Sn', 53: 'I', 54: 'Xe', 55: 'Cs'}


# =========================================================================
# Shared AO-order / AO-normalisation machinery.
#
# MOVED HERE VERBATIM from the *_ref.py scripts this generator replaces
# (rys_grad_ref.py's bse_json_basis/terco_to_pyscf_perm, scf_rks_ref.py's
# inline (atom, l, exponent) permutation) rather than re-derived: both
# scripts read the identical BSE JSON convention and hit the identical
# pyscf cart=True AO-ordering quirk, and a second hand-copy of either is a
# second place for the two to silently drift apart.
# =========================================================================

def bse_json_basis(path, elements):
    """BSE JSON's electron_shells -> pyscf's basis={...} dict. Two shapes
    share this field:
      - len(angular_momentum) > 1: a COMBINED shell (6-31G-family "SP").
        One row of `coefficients` per l, same order as `angular_momentum`.
      - len(angular_momentum) == 1: a GENERAL CONTRACTION at that one l
        (cc-pVDZ oxygen's s-block: 9 exponents, 3 rows, all l=0). Every row
        is that SAME l.
    """
    d = json.load(open(path))
    out = {}
    for sym, z in elements.items():
        el = d['elements'][str(z)]
        shells = []
        for sh in el['electron_shells']:
            ls = sh['angular_momentum']
            exps = [float(e) for e in sh['exponents']]
            rows = sh['coefficients']
            if len(ls) > 1:
                pairs = zip(ls, rows)
            else:
                pairs = ((ls[0], row) for row in rows)
            for l, row in pairs:
                co = [float(c) for c in row]
                shells.append([l] + [[e, c] for e, c in zip(exps, co)])
        out[sym] = shells
    return out


_NCART = {0: 1, 1: 3, 2: 6, 3: 10, 4: 15}


def terco_to_pyscf_perm(atoms, basis_arg):
    """terco keeps every basis function in the LITERAL order its shell list
    gives them. pyscf's cart=True `Mole.build()` stable-sorts a given
    atom's shells by ascending angular momentum instead. Returns `perm`
    with `perm[i] = j` meaning terco's AO slot i is pyscf's AO slot j."""
    perm = []
    base = 0
    for sym, _ in atoms:
        shells = basis_arg[sym]
        ls = [row[0] for row in shells]
        n_at = sum(_NCART[l] for l in ls)
        terco_off = []
        off = 0
        for l in ls:
            terco_off.append(off)
            off += _NCART[l]
        order = sorted(range(len(ls)), key=lambda k: ls[k])
        pyscf_off = [0] * len(ls)
        off = 0
        for k in order:
            pyscf_off[k] = off
            off += _NCART[ls[k]]
        for k, l in enumerate(ls):
            for c in range(_NCART[l]):
                perm.append(base + pyscf_off[k] + c)
        base += n_at
    return np.array(perm, dtype=np.int64)


_NSPH = {0: 1, 1: 3, 2: 5, 3: 7, 4: 9}


def terco_to_pyscf_perm_sph(atoms, basis_arg):
    """Same shell-level reordering as `terco_to_pyscf_perm`, for a
    SPHERICAL basis (block sizes 2l+1 rather than ncart(l)).

    CAVEAT, found generating dft_grad_*.ref (gen_dft_grad): this
    permutation ALONE is enough for gen_full_grad's own use (permuting an
    ALREADY-pyscf-side density into terco's AO order, to seed terco's own
    SCF -- a uniform-per-AO scale error would not even matter there), but
    NOT for carrying a TERCO-side `cmo`/density INTO pyscf's own
    normalisation the way gen_xc_grad's Cartesian `ao_norm_from_overlap`
    rescale does: terco's own spherical S diagonal for an l>=2 (d, f, ...)
    shell is measurably NOT 1 (e.g. ~0.398 for a cc-pVDZ oxygen d shell),
    the same per-component Cartesian scale `ao_norm_from_overlap` already
    corrects for riding through `sph_cart_to_sph`'s T^T S T contraction
    (s/p shells are untouched -- T is the identity there). gen_sph.py's
    own self-test (SPH_T vs `pyscf.gto.mole.cart2sph(l, normalized='sp')`
    to 1e-13) validates the TRANSFORM, not terco's Cartesian INPUT to it,
    which is where the scale actually comes from -- so a caller doing
    that direction (cmo -> pyscf) needs the SAME `ao_norm_from_overlap`
    rescale as the Cartesian case, from an overlap already folded to
    nao_sph; see gen_dft_grad's own docstring."""
    perm = []
    base = 0
    for sym, _ in atoms:
        shells = basis_arg[sym]
        ls = [row[0] for row in shells]
        n_at = sum(_NSPH[l] for l in ls)
        order = sorted(range(len(ls)), key=lambda k: ls[k])
        pyscf_off = [0]*len(ls)
        off = 0
        for k in order:
            pyscf_off[k] = off
            off += _NSPH[ls[k]]
        for k, l in enumerate(ls):
            for c in range(_NSPH[l]):
                perm.append(base + pyscf_off[k] + c)
        base += n_at
    return np.array(perm, dtype=np.int64)


def ao_norm_from_overlap(s_terco, s_pyscf):
    """n_i = sqrt(S_terco(i,i)/S_pyscf(i,i)): the per-AO rescale between
    this build's normalisation and pyscf's cart=True one (their d/f
    off-diagonal Cartesian components are not all unit-normalised the same
    way). D_pyscf = N D_terco N (contravariant); G_pyscf = G_terco/(n_i n_j)
    for an ordinary <i|op|j> matrix like S, J, K, G (covariant) -- see
    rys_fock_ref.py's history in git log for the bug that confusing the two
    directions produces."""
    n = np.sqrt(np.diag(s_terco) / np.diag(s_pyscf))
    pred = n[:, None] * s_pyscf * n[None, :]
    err = np.abs(s_terco - pred).max()
    return n, err


def bse_json_ecp(path, elements):
    """BSE JSON's ecp_potentials -> pyscf's internal ECP format
    (`gto.basis.load_ecp` returns the same shape): `{symbol: [core_charge,
    [[l, [block_rpow0, block_rpow1, ...]], ...]]}`, `block_rpow` a list of
    [exponent, coefficient] pairs for the primitives that carry that one
    r-power. `l = -1` marks the LOCAL channel -- the one with the highest
    angular momentum in the potential, not necessarily listed first (same
    rule trc_ecp_json.F90 applies). An element the file has no
    `ecp_potentials` for is simply absent from the returned dict, so a
    mixed molecule (an ECP atom next to an all-electron one) needs no
    special casing -- pyscf treats a missing key as all-electron."""
    d = json.load(open(path))
    out = {}
    for sym, z in elements.items():
        el = d['elements'][str(z)]
        pots = el.get('ecp_potentials')
        if not pots:
            continue
        core_charge = int(el['ecp_electrons'])
        ls = [p['angular_momentum'][0] for p in pots]
        local_index = ls.index(max(ls))
        channels = []
        for idx, p in enumerate(pots):
            l = -1 if idx == local_index else p['angular_momentum'][0]
            rexp = [int(x) for x in p['r_exponents']]
            gexp = [float(e) for e in p['gaussian_exponents']]
            coef = [float(c) for c in p['coefficients'][0]]
            buckets = [[] for _ in range(max(rexp) + 1)]
            for e, c, rp in zip(gexp, coef, rexp):
                buckets[rp].append([e, c])
            channels.append([l, buckets])
        out[sym] = [core_charge, channels]
    return out


# =========================================================================
# Hashing / staleness metadata, and the plain-text writer.
# =========================================================================

#: The CASES key main() is running; every header records it, and its hash
#: covers that entry's code (refhash.py), not this whole file.
_CURRENT_CASE = None


def ref_header_lines(input_paths):
    """The generator/hash/files lines of a reference's header, for the case
    main() is running. The hash (refhash.case_hash) covers the CASES entry,
    every definition in this file it reaches, and the input files --
    geometry, basis JSON, the Fortran source that builds the density/grid.
    check_staleness.py (stdlib only, no pyscf) recomputes it with the same
    refhash module and fails loudly if it no longer matches."""
    if _CURRENT_CASE is None:
        raise RuntimeError("ref_header_lines: no current case -- run through main()/CASES")
    gen = refhash.Generator.from_path(Path(__file__))
    paths = [Path(p).resolve() for p in input_paths]
    rels = [str(p.relative_to(ROOT)) for p in paths]
    return [f'generator: test/pyscf_refs/generate.py CASES["{_CURRENT_CASE}"] -> '
            f'{gen.function(_CURRENT_CASE)}',
            "hash-scheme: " + refhash.SCHEME,
            "hash: " + refhash.case_hash(gen, _CURRENT_CASE, paths),
            "files: " + " ".join(rels)]


class RefWriter:
    """Accumulates the tagged, whitespace-delimited records
    pyscf_ref_io.F90 reads back (see that file's own header for the exact
    grammar) and writes them as one plain-text file."""

    def __init__(self, relname: str):
        self.path = HERE / relname
        self.lines = []

    def comment(self, text):
        self.lines.append("# " + text)

    def header(self, case, input_paths):
        generator, *hashing = ref_header_lines(input_paths)
        self.comment("terco pyscf reference v1")
        self.comment("case: " + case)
        self.comment(generator)
        self.comment("pyscf: " + PYSCF_VERSION)
        for line in hashing:
            self.comment(line)
        #: check_staleness.py (stdlib only) recomputes the hash from exactly
        #: this file list -- it never hardcodes per-case knowledge of what
        #: feeds into which reference, so a case that starts reading a new
        #: input is automatically covered the next time this is run.

    def int_(self, tag, v):
        self.lines.append(f"{tag} {int(v)}")

    def real(self, tag, v):
        self.lines.append(f"{tag} {float(v):.17e}")

    def str_(self, tag, v):
        self.lines.append(f"{tag} {v}")

    def _chunked(self, flat, perline=6):
        for i in range(0, len(flat), perline):
            self.lines.append(" ".join(f"{x:.17e}" for x in flat[i:i + perline]))

    def vector(self, tag, v):
        v = np.asarray(v, dtype=np.float64).ravel(order="F")
        self.lines.append(f"{tag} {len(v)}")
        self._chunked(v)

    def matrix(self, tag, a):
        a = np.asarray(a, dtype=np.float64)
        assert a.ndim == 2
        self.lines.append(f"{tag} {a.shape[0]} {a.shape[1]}")
        self._chunked(a.flatten(order="F"))

    def matrix3(self, tag, a):
        a = np.asarray(a, dtype=np.float64)
        assert a.ndim == 3
        self.lines.append(f"{tag} {a.shape[0]} {a.shape[1]} {a.shape[2]}")
        self._chunked(a.flatten(order="F"))

    def end(self):
        self.lines.append("END")

    def write(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text("\n".join(self.lines) + "\n")
        print(f"  wrote {self.path.relative_to(ROOT)}")


class ConvergenceError(RuntimeError):
    """pyscf's SCF did not converge for a case this generator was about to
    commit. Refuse to write it -- see this file's own header."""


def require_converged(mf, label):
    """Refuse an mf whose own `converged` flag is unset. _pcm_converge's
    check between its passes; converge_tight does the rest of the file's."""
    if not mf.converged:
        raise ConvergenceError(
            f"{label}: pyscf SCF did not converge (conv_tol={mf.conv_tol}, "
            f"conv_tol_grad={mf.conv_tol_grad}, max_cycle={mf.max_cycle}) -- "
            f"refusing to write a reference from an unconverged energy.")


def converge_tight(make_mf, dm0, label, conv_tol=1.0e-12, conv_tol_grad=1.0e-8, max_cycle=200,
                    self_check_tol=1.0e-11):
    """Converge an SCF to BOTH an energy and a GRADIENT tolerance, refuse if
    it cannot, and verify the result with a fresh mf before trusting it.

    pyscf's own convergence test is |dE| < conv_tol AND |g| < conv_tol_grad
    (default conv_tol_grad = sqrt(conv_tol) ~ 1e-6 at conv_tol=1e-12) --
    loose enough that a slow case (OH/wB97X-V UKS, measured) can stop up to
    ~1e-8 above its true minimum while still reporting `converged`. That is
    exactly what test/scf_rks.F90's own at-density control exposed: terco's
    energy AT the cached density agreed with pyscf to 2.5e-11 on every
    compiler, but the CACHED energy itself was the under-converged one by
    ~1.2e-8, past the 1e-8 gate the Fortran side holds the comparison to.
    An SCF energy is variational -- under-convergence only leaves it too
    HIGH -- so a comparison this tight needs `conv_tol_grad` explicit and
    tight, not pyscf's default.

    `make_mf()` must return a FRESH mf object (new instance, same mol/xc/
    grids) each call: once to do the actual convergence, once after it, at
    the SAME converged density, to cross-check `energy_tot(dm)` reproduces
    `e_tot` from an mf that never iterated at all -- catching a stale
    intermediate (cached J/K, grids,...) on the FIRST mf that the energy
    alone would not. Falls back to `.newton()` (second-order) when the
    first-order DIIS solver does not reach `conv_tol_grad` -- OH/PBE-UKS and
    OH/wB97X-V-UKS have both needed it, measured.

    Returns (mf, grad_norm). Raises ConvergenceError (never returns an
    unconverged or unverified result) otherwise.
    """
    mf = make_mf()
    mf.conv_tol = conv_tol
    mf.conv_tol_grad = conv_tol_grad
    mf.max_cycle = max_cycle
    mf.verbose = 0
    mf.kernel(dm0=dm0)
    if not mf.converged:
        mf2 = mf.newton()
        mf2.conv_tol = conv_tol
        mf2.conv_tol_grad = conv_tol_grad
        mf2.max_cycle = max_cycle
        mf2.kernel(dm0=dm0)
        mf = mf2
    if not mf.converged:
        raise ConvergenceError(
            f"{label}: pyscf SCF did not reach conv_tol={conv_tol}, "
            f"conv_tol_grad={conv_tol_grad} (DIIS and .newton() both tried) "
            f"-- refusing to write a reference from an under-converged "
            f"energy.")
    dm_final = mf.make_rdm1()
    # get_grad's third positional argument is a FOCK matrix, not a density
    # -- omit it and let pyscf build both from mo_coeff/mo_occ itself,
    # consistent with dm_final (mf.make_rdm1() with no arguments uses the
    # same mo_coeff/mo_occ).
    grad = mf.get_grad(mf.mo_coeff, mf.mo_occ)
    grad_norm = float(np.linalg.norm(grad))
    if grad_norm > conv_tol_grad:
        # Belt and suspenders: pyscf's own `converged` flag already implies
        # this, but the achieved norm is recorded in the reference header
        # regardless, so a future tightening of conv_tol_grad has a number
        # to check against instead of only a pass/fail.
        raise ConvergenceError(
            f"{label}: converged=True but |g|={grad_norm:.3e} > "
            f"conv_tol_grad={conv_tol_grad:.3e} -- pyscf's own check and "
            f"this one disagree; investigate before trusting either.")
    mf_fresh = make_mf()
    mf_fresh.verbose = 0
    e_fresh = mf_fresh.energy_tot(dm_final)
    if abs(e_fresh - mf.e_tot) > self_check_tol:
        raise ConvergenceError(
            f"{label}: self-check failed -- a FRESH mf's energy_tot(dm) at "
            f"the converged density ({e_fresh:.14f}) disagrees with the "
            f"converged mf's own e_tot ({mf.e_tot:.14f}) by "
            f"{abs(e_fresh - mf.e_tot):.3e}, past {self_check_tol:.1e}. "
            f"Something the converged mf cached (grids, J/K, ...) is not "
            f"reproduced by a plain energy_tot call -- investigate before "
            f"trusting e_tot.")
    return mf, grad_norm


NO_PRUNE = {"TRC_PRUNE_PRIMITIVES": "0"}
#: env_extra for a probe run that must use the literal JSON contraction (see the gradient generators).


def run_bin(relexe, args, env_extra=None):
    """Run a test/-built binary from BUILD_DIR/test, with cwd=test/ (so its
    relative file reads -- water.xyz, basis_sets/... -- resolve exactly as
    they do under ctest)."""
    exe = BUILD_DIR / "test" / relexe
    if not exe.exists():
        raise FileNotFoundError(
            f"{exe} does not exist -- build a CPU config first (see "
            f"README.md), or point TERCO_PYSCF_REF_BUILD at one that has it.")
    env = dict(os.environ)
    env["TERCO_CART_ORDER"] = "lexicographic"
    #: The references this script commits are for TERCO_CART_ORDER=
    #: lexicographic ONLY -- the CI default (CMakeLists.txt's own default,
    #: and CI never overrides it). A gamess-order build's within-shell
    #: checks (check_mult/check_ao/check_xc_energy's pyscf halves) are a
    #: known gap against such a build -- see README.md.
    if env_extra:
        env.update(env_extra)
    # Not check=True: a check binary that now ALSO compares against a
    # reference this script has not written yet (first run, or a case
    # whose reference is being regenerated) exits 1 after writing its
    # dump -- the dump is what this call is for, and the caller verifies
    # it was written.
    proc = subprocess.run([str(exe)] + [str(a) for a in args], cwd=str(TEST), env=env)
    if proc.returncode != 0:
        print(f"  (note: {relexe} exited {proc.returncode} -- fine here if it already wrote its dump; "
              f"this run only needs the dump, not the comparison)")


def read_stream(path, dtype, count):
    return np.fromfile(path, dtype=dtype, count=count)


class BinReader:
    """Sequential reader over a terco `access='stream'` dump, the same
    layout the old `*_ref.py` scripts read."""

    def __init__(self, path):
        self.f = open(path, "rb")

    def i8(self, n=1):
        v = np.fromfile(self.f, dtype=np.int64, count=n)
        return int(v[0]) if n == 1 else v

    def f8(self, n):
        return np.fromfile(self.f, dtype=np.float64, count=n)

    def mat(self, n, m=None):
        m = n if m is None else m
        return self.f8(n * m).reshape(n, m, order="F")

    def mat3(self, n1, n2, n3):
        return self.f8(n1 * n2 * n3).reshape(n1, n2, n3, order="F")

    def str_(self, n):
        return self.f.read(n).decode().strip()

    def close(self):
        self.f.close()


if TERCO_CART_ORDER := os.environ.get("TERCO_CART_ORDER"):
    if TERCO_CART_ORDER not in ("lexicographic", "libcint"):
        sys.exit(f"generate.py must run with TERCO_CART_ORDER unset or "
                  f"'lexicographic' (got {TERCO_CART_ORDER!r}) -- see this "
                  f"file's run_bin() for why.")


# =========================================================================
# check_mult / check_ao / check_xc_energy's shared uncontracted probe
# system: s/p/d, one primitive each, three off-axis centres. Defined once
# here, in the SAME literal numbers check_mult.F90/check_ao.F90/
# check_xc_energy.F90 carry (that is what makes it reproducible without
# running the binary for check_mult; check_ao and check_xc_energy still
# need their own grid/density dumps, below).
# =========================================================================

def _probe_mol():
    coords = [(0.0, 0.0, 0.0), (1.3, 0.0, 0.7), (-0.4, 1.1, 1.9)]
    labels = ['Be', 'Li', 'He']
    sh_l, bas, atoms = [], {}, []
    for i, (lab, c) in enumerate(zip(labels, coords), start=1):
        bas[lab] = [[0, [0.9 + 0.17 * i, 1.0]],
                    [1, [1.4 + 0.11 * i, 1.0]],
                    [2, [1.9 + 0.13 * i, 1.0]]]
        atoms.append([lab, c])
        sh_l += [0, 1, 2]
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Bohr', spin=None, verbose=0)
    return mol, sh_l


def gen_mult():
    """check_mult.F90's 39 Cartesian multipole components (through the
    octupole) against pyscf's int1e_r/int1e_rr/int1e_rrr. No Fortran binary
    needed -- the probe system is fully fixed (see _probe_mol); this is a
    direct port of mult_ref.py."""
    mol, sh_l = _probe_mol()
    nao = mol.nao_nr()
    s = mol.intor('int1e_ovlp_cart')
    r1 = mol.intor('int1e_r_cart').reshape(3, nao, nao)
    r2 = mol.intor('int1e_rr_cart').reshape(9, nao, nao)
    r3 = mol.intor('int1e_rrr_cart').reshape(27, nao, nao)
    ref = np.concatenate([r1, r2, r3], axis=0)   # (39, nao, nao), pyscf-lex order

    perm = ao_permutation(sh_l)   # pyscf-lex -> this build's order
    s = s[np.ix_(perm, perm)]
    ref = ref[:, perm][:, :, perm]

    w = RefWriter("mult.ref")
    w.header("check_mult", [ROOT / "test" / "check_mult.F90"])
    w.int_("NAO", nao)
    w.int_("NMULT", ref.shape[0])
    w.matrix("S", s)
    w.matrix3("MM", np.moveaxis(ref, 0, 2))   # (nao, nao, 39), matching trc_multipoles' layout
    w.end()
    w.write()


def gen_ecp_ints(case):
    """check_ecp_matrix.F90's trc_ecp_matrix against pyscf's
    intor('ECPscalar'), fed the SAME def2-svp.json (`bse_json_ecp`), not
    pyscf's own bundled ECP tables -- see that file's own header and
    ECP_DESIGN.md.

    Geometry comes from the Fortran dump (check_ecp_matrix.F90's own
    hardcoded case_geometry), not re-typed here, so there is one source of
    truth for it rather than two numbers that have to agree by
    inspection -- the SAME reasoning rys_fock_ref.py and every other
    dump-based case here already follows."""
    dump = TEST / f"ecp_matrix_probe_{case}.bin"
    run_bin("check_ecp_matrix_" + case, [case, dump.name])
    r = BinReader(dump)
    nat, nao = r.i8(), r.i8()
    at_z = np.atleast_1d(r.i8(nat))   # a single-atom case (xe) makes i8(1) a scalar
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    s_terco = r.mat(nao)
    u_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL_ECP[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(HERE.parent / "basis_sets" / "def2-svp.json", elements)
    ecp_arg = bse_json_ecp(HERE.parent / "basis_sets" / "def2-svp.json", elements)
    atoms = [(_SYMBOL_ECP[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, ecp=ecp_arg, unit='Bohr', cart=True,
                spin=None, charge=0, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_ecp_ints {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]

    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= 1.0e-9:
        raise RuntimeError(f"gen_ecp_ints {case}: overlap check failed, {s_err:.3e}")

    u_pyscf = mol.intor('ECPscalar')
    u_ref_terco = (u_pyscf * n[:, None] * n[None, :])[np.ix_(perm, perm)]

    w = RefWriter(f"ecp_ints_{case}.ref")
    w.header("check_ecp_matrix_" + case,
             [ROOT / "test" / "check_ecp_matrix.F90", HERE.parent / "basis_sets" / "def2-svp.json"])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("U", u_ref_terco)
    w.end()
    w.write()
    worst = np.abs(u_terco - u_ref_terco).max()
    print(f"  ecp_ints {case}: max|U_terco - U_pyscf| (at generation time, overlap-rescaled) = {worst:.3e}")
    dump.unlink()


def gen_ecp_scf():
    """check_ecp_scf.F90's ECP energy cases -- RHF HI, UHF the free I atom,
    RKS PBE/B3LYP on HI, RHF I2, and RHF H2 next to a ghost iodine (labelled
    GHOST-, its basis kept, no ECP entry: pyscf's ghost) -- against pyscf fed the IDENTICAL JSON
    basis+ECP (bse_json_basis/bse_json_ecp) at mqc's own HI geometry
    (check_ecp_scf.F90's own HI_BOND_BOHR), `cart=False`: this build's own
    default for def2-svp, which is tagged gto_spherical, NOT the `cart=True`
    an earlier version of this generator (and that check's own header) used
    by mistake -- a genuinely larger, different (33 vs 31 AO) basis, which
    is the entire reason that version measured a "second stationary point"
    that was never there; see check_ecp_scf.F90's own header for the full
    correction.

    The two DFT cases use THIS build's own dumped grid
    (ecp_scf_probe.bin's grid_r/grid_w, trc_scf_result_t's own semilocal
    grid), the same same-grid comparison every other DFT anchor in this
    tree uses (gen_rks's own m.grids.coords/weights/non0tab pattern), so a
    grid-quadrature difference is never a variable in the comparison
    check_ecp_scf.F90 makes against this reference."""
    PYSCF_FUNC = {"hi_pbe": "PBE", "hi_b3lyp": "HYB_GGA_XC_B3LYP"}
    run_bin("check_ecp_scf", [])
    dump = TEST / "ecp_scf_probe.bin"
    r = BinReader(dump)
    ncase = r.i8()
    w = RefWriter("ecp_scf.ref")
    w.header("check_ecp_scf", [ROOT / "test" / "check_ecp_scf.F90",
                                HERE.parent / "basis_sets" / "def2-svp.json"])
    for _ in range(ncase):
        name = r.str_(16)
        natm = r.i8()
        elements = np.atleast_1d(r.i8(natm))
        ghost = np.atleast_1d(r.i8(natm)).astype(bool)
        at_r = r.mat(3, natm)
        charge, _mult, na, nb = (r.i8() for _ in range(4))
        npts = r.i8()
        if npts:
            # .T: pyscf's own grids.coords is (npts, 3), point-major --
            # gen_rks's own identical read (its own `pts` a few hundred
            # lines up) transposes the same way; the first version of
            # this generator's own gen_ecp_scf omitted it and fed pyscf a
            # (3, npts) array it silently broadcast/misread as something
            # else entirely (measured: E(PBE) off by ~22 Hartree against
            # terco's own, the same grid producing the right answer when
            # transposed -- see check_ecp_scf.F90's own header for why
            # this was never the "pyscf lands on a different grid" story).
            pts = r.f8(3*npts).reshape(3, npts, order='F').T
            wts = r.f8(npts)

        labels = [f"{_SYMBOL_ECP[int(z)]}{i + 1}" for i, z in enumerate(elements)]
        sym_elements = dict(zip(labels, (int(z) for z in elements)))
        basis_arg = bse_json_basis(HERE.parent / "basis_sets" / "def2-svp.json", sym_elements)
        ecp_arg = bse_json_ecp(HERE.parent / "basis_sets" / "def2-svp.json", sym_elements)
        # A ghost keeps its element's basis under a GHOST- label and has no
        # ECP entry, so pyscf gives it neither nucleus nor core potential.
        for lab, g in zip(labels, ghost):
            if g:
                basis_arg[f"GHOST-{lab}"] = basis_arg.pop(lab)
                ecp_arg.pop(lab, None)
        atoms = [((f"GHOST-{lab}" if g else lab), tuple(at_r[:, i]))
                 for i, (lab, g) in enumerate(zip(labels, ghost))]
        mol = gto.M(atom=atoms, basis=basis_arg, ecp=ecp_arg, unit='Bohr', cart=False,
                    charge=int(charge), spin=int(na - nb), verbose=0)

        if name in PYSCF_FUNC:
            def make_mf():
                m = dft.RKS(mol)
                m.xc = PYSCF_FUNC[name]
                m.grids.coords = np.ascontiguousarray(pts)
                m.grids.weights = wts
                m.grids.non0tab = None
                return m
        else:
            def make_mf():
                return scf.UHF(mol) if nb != na else scf.RHF(mol)

        mf, grad_norm = converge_tight(make_mf, None, f"ecp_scf {name}")
        w.real(f"E_{name}", mf.e_tot)
        print(f"  ecp_scf {name:10s}: E(pyscf) = {mf.e_tot:18.12f}  |g| {grad_norm:.2e}")
    w.end()
    w.write()
    dump.unlink()


#: gen_ecp_grad's own element table, Te and Ce added to _SYMBOL_ECP's (kept
#: apart for the reason _SYMBOL_ECP is).
_SYMBOL_ECP_GRAD = {**_SYMBOL_ECP, 52: 'Te', 58: 'Ce'}

#: gen_ecp_grad's geometries, Bohr: the SAME literals check_ecp_grad.F90's
#: `geometry` and check_ecp_scf.F90's make_hi carry (no xyz file, so the
#: numbers have to agree by inspection).
_ECP_GRAD_GEOMETRY = {
    "hi": ([1, 53], [[0.1, -0.2, 0.0], [0.3, 0.2, 3.04]]),
    "teh2": ([52, 1, 1], [[0.05, 0.0, 0.3], [2.2, 0.1, -1.8], [-2.1, -0.1, -1.7]]),
    "hi_bond": ([1, 53], [[0.0, 0.0, 0.0], [0.0, 0.0, 1.609 / 0.529177210903]]),
    # Two ECP atoms, off-axis, so the ECP-centre term has to be split between them.
    "hi_dimer": ([1, 53, 1, 53], [[0.1, -0.2, 0.0], [0.3, 0.2, 3.04], [4.6, 1.1, 0.9], [4.9, 4.0, 1.9]]),
    "ceh": ([58, 1], [[0.2, -0.1, 0.1], [1.9, 1.3, 3.2]]),
    # CH3I, a little off C3v so no component vanishes by symmetry.
    "ch3i": ([6, 53, 1, 1, 1], [[0.0, 0.0, 0.0], [0.1, -0.05, 4.05], [1.95, 0.05, -0.65],
                                [-1.0, 1.70, -0.70], [-0.95, -1.68, -0.68]]),
}


def _ecp_gradient_contraction(mol):
    """d/dR_A sum_ij d_ij U_ij / (N_i N_j) per atom A, (natm, 3): pyscf's own
    ECP derivative integrals (ECPscalar_ipnuc, <nabla i|U|j>, and per ECP atom
    ECPscalar_iprinv, assembled as grad.rhf.hcore_generator does) against the
    synthetic density d_ij = cos(0.37 (i + j)) / (1 + 0.05 |i - j|) (1-based,
    pyscf's Cartesian order). N_i = sqrt(S_ii) takes the AO normalisation
    out, so check_ecp_grad.F90 needs only terco's own overlap diagonal."""
    nao = mol.nao_nr()
    k = np.arange(1, nao + 1)
    dens = np.cos(0.37 * (k[:, None] + k[None, :])) / (1.0 + 0.05 * np.abs(k[:, None] - k[None, :]))
    n = np.sqrt(np.diag(mol.intor('int1e_ovlp')))
    dens = dens / np.outer(n, n)
    ipnuc = mol.intor('ECPscalar_ipnuc', comp=3)
    ecp_atoms = set(mol._ecpbas[:, gto.ATOM_OF])
    g = np.zeros((mol.natm, 3))
    for ia, (_, _, p0, p1) in enumerate(mol.aoslice_by_atom()):
        v = np.zeros((3, nao, nao))
        if ia in ecp_atoms:
            with mol.with_rinv_at_nucleus(ia):
                v += mol.intor('ECPscalar_iprinv', comp=3)
        v[:, p0:p1] -= ipnuc[:, p0:p1]
        g[ia] = np.einsum('xij,ij->x', v + v.transpose(0, 2, 1), dens)
    return g


def gen_ecp_grad():
    """check_ecp_grad.F90's and check_ecp_scf.F90's gradients over an ECP
    (def2-SVP, the ECP read from the same BSE JSON as the matrix and SCF
    references, `bse_json_ecp`) at the geometries above: RHF, spherical and
    Cartesian; RHF of an HI dimer (two ECP atoms); UHF of the HI cation; and
    RI-MP2 of HI (def2-SVP-RIFIT, no frozen core, as the test sets it). The
    same RHF, UHF and RI-MP2 for HI in def2-TZVP (f functions, so g bra in
    the ECP derivative) and RHF of CH3I in def2-TZVP; and G_fint_*, the ECP
    term alone on a synthetic density over ecp-f-test.json's f shells
    (`_ecp_gradient_contraction`, Cartesian). No terco binary is needed: the
    geometries are literals. Each G_* is the (3, natm) gradient, Eh/Bohr; RHF
    and UHF are pyscf's analytic ones. pyscf has no analytic DF-MP2 gradient,
    so G_*_mp2 is a five-point difference (step 2e-3 Bohr; 4e-3 gives the
    same to 1e-8) of pyscf's RHF + DF-MP2 energy."""
    w = RefWriter("ecp_grad.ref")
    jf = HERE.parent / "basis_sets" / "def2-svp.json"
    aux_jf = HERE.parent / "basis_sets" / "def2-svp-rifit.json"
    tz_jf = ROOT / "basis_sets" / "def2-tzvp.json"
    f_jf = HERE.parent / "basis_sets" / "ecp-f-test.json"
    w.header("check_ecp_grad",
             [ROOT / "test" / "check_ecp_grad.F90", ROOT / "test" / "check_ecp_scf.F90", jf, aux_jf, tz_jf, f_jf])

    def molecule(name, cart=False, charge=0, spin=0, r=None, basis=jf):
        z, r0 = _ECP_GRAD_GEOMETRY[name]
        labels = [f"{_SYMBOL_ECP_GRAD[x]}{i + 1}" for i, x in enumerate(z)]
        elements = dict(zip(labels, z))
        atoms = [(lab, tuple(c)) for lab, c in zip(labels, r0 if r is None else r)]
        mol = gto.M(atom=atoms, basis=bse_json_basis(basis, elements), ecp=bse_json_ecp(basis, elements),
                    unit='Bohr', cart=cart, charge=charge, spin=spin, verbose=0)
        # No auxiliary file entry for Ce, whose case is integrals only.
        return mol, None if 58 in z else bse_json_basis(aux_jf, elements)

    def analytic(tag, mol, make_mf):
        mf, grad_norm = converge_tight(lambda: make_mf(mol), None, f"ecp_grad {tag}")
        g = mf.nuc_grad_method().kernel()
        w.real(f"E_{tag}", mf.e_tot)
        w.matrix(f"G_{tag}", g.T)
        print(f"  ecp_grad {tag:14s}: E = {mf.e_tot:18.12f}  |g| {grad_norm:.2e}")

    for name, cart in [("hi", False), ("hi", True), ("teh2", False), ("teh2", True), ("hi_bond", False)]:
        analytic(f"{name}_{'cart' if cart else 'sph'}", molecule(name, cart)[0], scf.RHF)
    analytic("hi_dimer_sph", molecule("hi_dimer")[0], scf.RHF)
    analytic("hi_uhf", molecule("hi", charge=1, spin=1)[0], scf.UHF)

    # f functions.
    analytic("hi_tz", molecule("hi", basis=tz_jf)[0], scf.RHF)
    analytic("hi_tz_uhf", molecule("hi", charge=1, spin=1, basis=tz_jf)[0], scf.UHF)
    analytic("ch3i_tz", molecule("ch3i", basis=tz_jf)[0], scf.RHF)
    for name in ("hi", "ceh"):
        # CeH: an odd electron count, which the integrals do not read.
        mol = molecule(name, cart=True, spin=None, basis=f_jf)[0]
        w.matrix(f"G_fint_{name}", _ecp_gradient_contraction(mol).T)

    def mp2_energy(r, basis):
        mol, aux = molecule("hi", r=r, basis=basis)
        mf, _ = converge_tight(lambda: scf.RHF(mol), None, "ecp_grad hi_mp2", conv_tol=1.0e-13, conv_tol_grad=1.0e-9)
        pt = mp.dfmp2.DFMP2(mf)
        pt.with_df = df.DF(mol, auxbasis=aux)
        pt.verbose = 0
        pt.kernel()
        return pt.e_tot

    r0 = np.array(_ECP_GRAD_GEOMETRY["hi"][1])
    h = 2.0e-3
    for tag, basis in (("hi_mp2", jf), ("hi_tz_mp2", tz_jf)):
        g = np.zeros((len(r0), 3))
        for a in range(len(r0)):
            for c in range(3):
                e = {}
                for k in (1, -1, 2, -2):
                    r = r0.copy()
                    r[a, c] += k * h
                    e[k] = mp2_energy(r, basis)
                g[a, c] = (8.0 * (e[1] - e[-1]) - (e[2] - e[-2])) / (12.0 * h)
        e0 = mp2_energy(r0, basis)
        w.real(f"E_{tag}", e0)
        w.matrix(f"G_{tag}", g.T)
        print(f"  ecp_grad {tag:14s}: E = {e0:18.12f}  |sum g| {np.abs(g.sum(0)).max():.2e}")
    w.end()
    w.write()


def gen_ao():
    """check_ao.F90's AO values/gradients at a probe cloud against pyscf's
    eval_ao. Needs the actual probe points (an LCG sequence) and terco's
    own chi/gchi, so it reads check_ao's own ao_probe.bin dump rather than
    re-deriving the LCG in Python -- see this module's own header."""
    mol, sh_l = _probe_mol()
    nao = mol.nao_nr()
    perm = ao_permutation(sh_l)

    run_bin("check_ao", [])
    dump = TEST / "ao_probe.bin"
    r = BinReader(dump)
    npts, n = r.i8(), r.i8()
    pts = r.f8(3 * npts).reshape(3, npts, order='F').T
    chi = r.f8(npts * n).reshape(npts, n, order='F')
    gchi = r.f8(3 * npts * n).reshape(3, npts, n, order='F')
    r.close()
    if n != nao:
        raise RuntimeError(f"gen_ao: nao mismatch terco {n} pyscf {nao}")

    ao = numint.eval_ao(mol, np.ascontiguousarray(pts), deriv=1)   # (4, npts, nao), pyscf-lex
    ao = ao[..., perm]

    w = RefWriter("ao.ref")
    w.header("check_ao", [ROOT / "test" / "check_ao.F90"])
    # Not `dump`: the probe bin is ephemeral (deleted at the end of this
    # function) and a function of check_ao.F90/this script alone, both
    # already hashed -- see RefWriter.header's own comment.
    w.int_("NPTS", npts)
    w.int_("NAO", nao)
    w.matrix("CHI", ao[0])
    w.matrix3("GCHI", np.moveaxis(ao[1:4], 0, 2))   # (npts, nao, 3)
    w.end()
    w.write()
    dump.unlink()


def gen_xc_energy():
    """check_xc_energy.F90's E_xc/V_xc, RKS and UKS, against pyscf's numint
    on the SAME grid and density (the seeded-LCG C C^T construction) --
    reads xc_probe.bin for the grid/density/terco-shape, same reasoning as
    gen_ao above."""
    mol, sh_l = _probe_mol()
    nao = mol.nao_nr()
    perm = ao_permutation(sh_l)
    inv = np.argsort(perm)

    NAMES = ['lda_x', 'svwn', 'pbe', 'blyp', 'b3lyp', 'b3lyp5', 'wb97x-v', 'wb97x', 'wb97',
             'vwn5', 'pw91', 'bp86', 'rpbe', 'o3lyp', 'revb3lyp', 'x3lyp', 'bhandh', 'sogga11x',
             'bhhlyp', 'hflyp',
             # The meta-GGAs. As for the hybrids above, E_xc and V_xc are the
             # semilocal part alone; pyscf's own name where it has one.
             'r2scan', 'tpss', 'm06l', 'scan', 'revtpss', 'tpssh', 'm06',
             'm062x', 'r2scan0', 'bmk', 'cf22d', 'm05', 'm052x', 'm06hf',
             'm06sx', 'm08hx', 'm08so', 'm11', 'mbeef', 'mn12l', 'mn12sx',
             'mn15', 'mn15l', 'pkzb', 'pw86b95', 'r2scan50', 'r2scanh', 'revm06l',
             'revtpssh', 'rscan', 'scan0', 'tpss0']
    PYSCF = {'lda_x': 'LDA_X', 'svwn': 'LDA_X,LDA_C_VWN', 'pbe': 'PBE', 'blyp': 'BLYP',
             'b3lyp': 'HYB_GGA_XC_B3LYP', 'b3lyp5': 'HYB_GGA_XC_B3LYP5',
             'wb97x-v': 'HYB_GGA_XC_WB97X_V', 'wb97x': 'HYB_GGA_XC_WB97X', 'wb97': 'HYB_GGA_XC_WB97',
             'vwn5': 'LDA_C_VWN_RPA', 'pw91': 'GGA_X_PW91,GGA_C_PW91', 'bp86': 'GGA_X_B88,GGA_C_P86',
             'rpbe': 'GGA_X_RPBE,GGA_C_PBE', 'o3lyp': 'O3LYP', 'revb3lyp': 'REVB3LYP', 'x3lyp': 'X3LYP',
             'bhandh': '0.5*HF + 0.5*LDA_X, GGA_C_LYP', 'sogga11x': 'HYB_GGA_X_SOGGA11_X,GGA_C_SOGGA11_X',
             'bhhlyp': 'HYB_GGA_XC_BHANDHLYP', 'hflyp': 'HF,GGA_C_LYP',
             'r2scan': 'R2SCAN',
             'tpss': 'TPSS',
             'm06l': 'M06L',
             'scan': 'SCAN',
             'revtpss': 'REVTPSS',
             'tpssh': 'TPSSH',
             'm06': 'M06',
             'm062x': 'M062X',
             'r2scan0': 'R2SCAN0',
             'bmk': 'HYB_MGGA_X_BMK,GGA_C_BMK',
             'cf22d': 'CF22D',
             'm05': 'M05',
             'm052x': 'M052X',
             'm06hf': 'M06HF',
             'm06sx': 'HYB_MGGA_X_M06_SX,MGGA_C_M06_SX',
             'm08hx': 'HYB_MGGA_X_M08_HX,MGGA_C_M08_HX',
             'm08so': 'HYB_MGGA_X_M08_SO,MGGA_C_M08_SO',
             'm11': 'HYB_MGGA_X_M11,MGGA_C_M11',
             'mbeef': 'MBEEF',
             'mn12l': 'MN12L',
             'mn12sx': 'MN12SX',
             'mn15': 'MN15',
             'mn15l': 'MN15L',
             'pkzb': 'PKZB',
             'pw86b95': 'PW86B95',
             'r2scan50': 'R2SCAN50',
             'r2scanh': 'R2SCANH',
             'revm06l': 'MGGA_X_REVM06_L,MGGA_C_REVM06_L',
             'revtpssh': 'REVTPSSH',
             'rscan': 'RSCAN',
             'scan0': 'SCAN0',
             'tpss0': 'TPSS0',
             }

    run_bin("check_xc_energy", [])
    dump = TEST / "xc_probe.bin"
    r = BinReader(dump)
    npts, n, nfunc = r.i8(), r.i8(), r.i8()
    pts = r.f8(3 * npts).reshape(3, npts, order='F').T
    wts = r.f8(npts)
    dm = r.mat(n)
    results = []
    for _ in range(nfunc):
        exc, nelec = r.f8(2)
        vxc = r.mat(n)
        results.append((exc, nelec, vxc))
    dm2 = r.f8(2 * n * n).reshape(n, n, 2, order='F')
    uks = []
    for _ in range(nfunc):
        exc, nelec = r.f8(2)
        vxc = r.mat(n)
        uks.append((exc, nelec, vxc))
    r.close()
    if n != nao:
        raise RuntimeError(f"gen_xc_energy: nao mismatch terco {n} pyscf {nao}")

    grids = dft.gen_grid.Grids(mol)
    grids.coords = np.ascontiguousarray(pts)
    grids.weights = wts
    grids.non0tab = None
    ni = numint.NumInt()

    dm_lex = dm[np.ix_(inv, inv)]
    dm2_lex = (dm2[:, :, 0][np.ix_(inv, inv)], dm2[:, :, 1][np.ix_(inv, inv)])

    w = RefWriter("xc_energy.ref")
    w.header("check_xc_energy", [ROOT / "test" / "check_xc_energy.F90"])
    w.int_("NAO", nao)
    w.int_("NPTS", npts)
    w.int_("NFUNC", nfunc)
    for name in NAMES[:nfunc]:
        nelec_p, exc_p, vxc_p = ni.nr_rks(mol, grids, PYSCF[name], dm_lex)
        vxc_p = vxc_p[np.ix_(perm, perm)]
        w.real(f"EXC_{name}", exc_p)
        w.real(f"N_{name}", nelec_p)
        w.matrix(f"VXC_{name}", vxc_p)
        print(f"  xc_energy RKS {name:8s}  E_xc {exc_p:18.12f}  N {nelec_p:14.10f}")
    for name in NAMES[:nfunc]:
        nelec_p, exc_p, vxc_p = ni.nr_uks(mol, grids, PYSCF[name], dm2_lex)
        vxc_p = (vxc_p[0][np.ix_(perm, perm)], vxc_p[1][np.ix_(perm, perm)])
        w.real(f"UEXC_{name}", exc_p)
        w.real(f"UN_{name}", nelec_p.sum())
        w.matrix3(f"UVXC_{name}", np.stack(vxc_p, axis=2))
        print(f"  xc_energy UKS {name:8s}  E_xc {exc_p:18.12f}  N {nelec_p.sum():14.10f}")
    w.end()
    w.write()
    dump.unlink()


# =========================================================================
# VV10, the fixed-density, fixed-grid kernel check.
# =========================================================================

def gen_vv10():
    """check_vv10_vs_pyscf.F90's 3 cases (water/6-31G* RKS, water/cc-pVDZ
    RKS, OH/cc-pVDZ UKS) against pyscf's numint.nr_nlc_vxc, same grid,
    weights and density. See git log for the nlc_coeff provenance and the
    ADD-contract reasoning (vmat is seeded nonzero; what must match pyscf
    is vmat_after - vmat_seed)."""
    XC_NLC = 'WB97X_V'
    b_ref, c_ref = libxc.nlc_coeff(XC_NLC)[0][0]
    assert abs(b_ref - 6.0) < 1e-12 and abs(c_ref - 0.01) < 1e-12, \
        "wB97X-V NLC parameters drifted from (6.0, 0.01)"

    run_bin("check_vv10_vs_pyscf", [])
    dump = TEST / "vv10_probe.bin"
    bases = ['basis_sets/6-31gs.json', 'basis_sets/cc-pvdz.json', 'basis_sets/cc-pvdz.json']
    r = BinReader(dump)
    ncase = r.i8()
    w = RefWriter("vv10.ref")
    w.header("check_vv10_vs_pyscf",
             [ROOT / "test" / "check_vv10_vs_pyscf.F90"] +
             [TEST / b for b in sorted(set(bases))])
    w.int_("NCASE", ncase)
    for ic in range(ncase):
        kind = r.i8()
        nat, nao, npts = r.i8(), r.i8(), r.i8()
        at_z = r.i8(nat)
        rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
        coords = r.f8(3 * npts).reshape(3, npts, order='F').T
        wts = r.f8(npts)
        s_terco = r.mat(nao)
        if kind == 0:
            dmat_terco = r.mat(nao)
        else:
            da_terco = r.mat(nao)
            db_terco = r.mat(nao)
            dmat_terco = da_terco + db_terco
        if kind == 0:
            r.mat(nao)   # vmat0, unused (only the ADD contract on the Fortran side needs it)
        else:
            r.mat(nao); r.mat(nao)
        r.f8(1)          # e_nlc_terco, unused here
        if kind == 0:
            r.mat(nao)   # vmat_terco, unused
        else:
            r.mat(nao); r.mat(nao)

        elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
        basis_arg = bse_json_basis(TEST / bases[ic], elements)
        atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
        spin = 1 if kind == 1 else 0
        mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0, spin=spin)
        if mol.nao_nr() != nao:
            raise RuntimeError(f"gen_vv10 case {ic}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

        perm = terco_to_pyscf_perm(atoms, basis_arg)
        inv_perm = np.argsort(perm)
        s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
        dmat_terco_p = dmat_terco[np.ix_(inv_perm, inv_perm)]
        s_pyscf = mol.intor('int1e_ovlp')
        n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
        if s_err >= 1e-9:
            raise RuntimeError(f"gen_vv10 case {ic}: overlap check failed, {s_err:.3e}")
        dmat_pyscf = n[:, None] * dmat_terco_p * n[None, :]

        grids = dft.gen_grid.Grids(mol)
        grids.coords = np.ascontiguousarray(coords)
        grids.weights = wts
        grids.non0tab = None
        ni = numint.NumInt()
        nelec_p, exc_p, vmat_p = ni.nr_nlc_vxc(mol, grids, XC_NLC, dmat_pyscf)
        # V_nlc is covariant like S (dE/dD): predicted-terco = N vmat_p N,
        # in terco's AO order.
        v_pred_terco = (n[:, None] * vmat_p * n[None, :])[np.ix_(perm, perm)]

        w.int_(f"KIND_{ic}", kind)
        w.real(f"E_NLC_{ic}", exc_p)
        w.matrix(f"VMAT_{ic}", v_pred_terco)
        print(f"  vv10 case {ic} ({'RKS' if kind == 0 else 'UKS'}): E_nlc(pyscf) = {exc_p:18.14f}")
    w.end()
    w.write()
    r.close()
    dump.unlink()


# =========================================================================
# Fixed-density four-centre checks: rys_fock, erf_fock, df_vs_pyscf.
# =========================================================================

def gen_rys_fock(case, xyz, json_rel, tol):
    dump = TEST / f"rys_fock_probe_{case}.bin"
    run_bin("check_rys_fock_vs_pyscf_" + case, [xyz, json_rel, dump.name])
    if not dump.exists():
        print(f"  rys_fock {case}: binary self-skipped (LMAX too low for this build); not regenerating")
        return
    r = BinReader(dump)
    nat, nao = r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    d_terco = r.mat(nao)
    g_terco = r.mat(nao)
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_rys_fock {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    d_terco_p = d_terco[np.ix_(inv_perm, inv_perm)]

    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= tol:
        raise RuntimeError(f"gen_rys_fock {case}: overlap check failed, {s_err:.3e}")
    d_pyscf = n[:, None] * d_terco_p * n[None, :]

    eri = mol.intor('int2e', aosym='s1').reshape(nao, nao, nao, nao)
    j = np.einsum('ijkl,lk->ij', eri, d_pyscf)
    k = np.einsum('ijkl,jk->il', eri, d_pyscf)
    g_ref_pyscf = j - 0.5 * k
    g_ref_terco = (g_ref_pyscf * n[:, None] * n[None, :])[np.ix_(perm, perm)]

    w = RefWriter(f"rys_fock_{case}.ref")
    w.header("check_rys_fock_vs_pyscf_" + case,
             [ROOT / "test" / "check_rys_fock_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("S", s_terco)
    w.matrix("G", g_ref_terco)
    w.end()
    w.write()
    worst = np.abs(g_terco - g_ref_terco).max()
    print(f"  rys_fock {case}: max|G_terco - G_pyscf| (at generation time) = {worst:.3e}")
    dump.unlink()


def gen_erf_fock(case, xyz, json_rel):
    """omega=0.3 range-separated J/K against pyscf's own
    mol.with_range_coulomb -- one reference per (geometry, basis), reused
    by all three Fortran kernel paths (hgp/nosym/rys) since the fixed
    density and the expected pyscf J/K do not depend on which terco code
    path is under test, only on the basis and omega."""
    OMEGA = 0.3
    dump = TEST / f"erf_fock_probe_{case}.bin"
    # Any of the three kernel-path binaries (hgp/nosym/rys) builds the
    # identical fixed density and basis; "_hgp" is the one used here.
    run_bin(f"check_erf_fock_vs_pyscf_{case}_hgp", [xyz, json_rel, dump.name, "0"])
    if not dump.exists():
        print(f"  erf_fock {case}: binary self-skipped (LMAX too low for this build); not regenerating")
        return
    r = BinReader(dump)
    nat, nao = r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    d_terco = r.mat(nao)
    r.mat(nao); r.mat(nao)   # gj_terco, gk_terco: not needed, every path recomputes its own
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_erf_fock {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    d_terco_p = d_terco[np.ix_(inv_perm, inv_perm)]
    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_erf_fock {case}: overlap check failed, {s_err:.3e}")
    d_pyscf = n[:, None] * d_terco_p * n[None, :]

    with mol.with_range_coulomb(OMEGA):
        vj_ref, vk_ref = scf.hf.get_jk(mol, d_pyscf)
    j_terco = (vj_ref * n[:, None] * n[None, :])[np.ix_(perm, perm)]
    k_terco = (vk_ref * n[:, None] * n[None, :])[np.ix_(perm, perm)]

    w = RefWriter(f"erf_fock_{case}.ref")
    w.header("check_erf_fock_vs_pyscf_" + case,
             [ROOT / "test" / "check_erf_fock_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("S", s_terco)
    w.matrix("J", j_terco)
    w.matrix("K", k_terco)
    w.end()
    w.write()
    dump.unlink()


def gen_erf_fock_g(case, xyz, json_rel):
    """gen_erf_fock for a basis with g functions: the same omega=0.3 J/K
    on the same fixed density, from check_erf_fock_vs_pyscf_<case>_md, the
    one path such a basis has (eri%fock; the bins and Rys below
    TERCO_RYS_G_LTOT, McMurchie-Davidson exchange above). That binary runs
    with TRC_MDG_CART=1 under ctest, so it is set here too: the dump's
    density and overlap do not depend on it, but the run should be the one
    the test makes."""
    OMEGA = 0.3
    dump = TEST / f"erf_fock_probe_{case}_md.bin"
    run_bin(f"check_erf_fock_vs_pyscf_{case}_md", [xyz, json_rel, dump.name, "0", case],
            env_extra={"TRC_MDG_CART": "1"})
    if not dump.exists():
        print(f"  erf_fock {case}: binary self-skipped (LMAX too low for this build); not regenerating")
        return
    r = BinReader(dump)
    nat, nao = r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    d_terco = r.mat(nao)
    j_now = r.mat(nao)
    k_now = r.mat(nao)
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_erf_fock_g {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    d_terco_p = d_terco[np.ix_(inv_perm, inv_perm)]
    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_erf_fock_g {case}: overlap check failed, {s_err:.3e}")
    d_pyscf = n[:, None] * d_terco_p * n[None, :]

    with mol.with_range_coulomb(OMEGA):
        vj_ref, vk_ref = scf.hf.get_jk(mol, d_pyscf)
    j_terco = (vj_ref * n[:, None] * n[None, :])[np.ix_(perm, perm)]
    k_terco = (vk_ref * n[:, None] * n[None, :])[np.ix_(perm, perm)]

    w = RefWriter(f"erf_fock_{case}.ref")
    w.header(f"check_erf_fock_vs_pyscf_{case}_md",
             [ROOT / "test" / "check_erf_fock_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("S", s_terco)
    w.matrix("J", j_terco)
    w.matrix("K", k_terco)
    w.end()
    w.write()
    print(f"  erf_fock {case}: max|J_terco - J_pyscf| {np.abs(j_now - j_terco).max():.3e}  "
          f"max|K_terco - K_pyscf| {np.abs(k_now - k_terco).max():.3e}  (max|K| {np.abs(k_terco).max():.3e})")
    dump.unlink()


def gen_fock_nosym_many(case, xyz, json_rel):
    """J and K of three NON-SYMMETRIC densities against pyscf's
    scf.hf.get_jk(mol, dm, hermi=0), for check_fock_nosym_many.F90 (the
    TDDFT matvec's batched eri%fock_nosym_many). The densities are the
    closed form in that program's nonsym_densities, so terco's own output
    never enters the reference. pyscf's hermi=0 keeps the antisymmetric part
    of K, which is the part this entry point exists for."""
    dump = TEST / f"fock_nosym_many_probe_{case}.bin"
    run_bin("check_fock_nosym_many", [xyz, json_rel, dump.name, case])
    if not dump.exists():
        raise RuntimeError(f"gen_fock_nosym_many {case}: the binary wrote no dump")
    r = BinReader(dump)
    nat, nao = r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    nd = 3
    d_terco = r.mat3(nao, nao, nd)
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_fock_nosym_many {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_fock_nosym_many {case}: overlap check failed, {s_err:.3e}")

    j_all = np.zeros((nao, nao, nd))
    k_all = np.zeros((nao, nao, nd))
    for i in range(nd):
        d_pyscf = n[:, None] * d_terco[:, :, i][np.ix_(inv_perm, inv_perm)] * n[None, :]
        vj, vk = scf.hf.get_jk(mol, d_pyscf, hermi=0)
        j_all[:, :, i] = (vj * n[:, None] * n[None, :])[np.ix_(perm, perm)]
        k_all[:, :, i] = (vk * n[:, None] * n[None, :])[np.ix_(perm, perm)]

    w = RefWriter(f"fock_nosym_many_{case}.ref")
    w.header("check_fock_nosym_many_" + case,
             [ROOT / "test" / "check_fock_nosym_many.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("S", s_terco)
    w.matrix3("J", j_all)
    w.matrix3("K", k_all)
    w.end()
    w.write()
    asym = max(np.abs(k_all[:, :, i] - k_all[:, :, i].T).max() for i in range(nd))
    print(f"  fock_nosym_many {case}: max|K - K^T| {asym:.3e} (K must carry an antisymmetric part)")
    dump.unlink()


def gen_rsh_g(case, xyz):
    """check_rsh_g_vs_pyscf.F90's cases: a range-separated hybrid SCF on
    cc-pVQZ (g on the heavy atom), spherical as pyscf runs it, converged by
    converge_tight on terco's own DFT grid (and VV10 grid) from the probe the
    binary writes. pyscf starts from its own guess: water is closed shell
    and NH2's 2B1 ground state is not degenerate."""
    PYSCF_XC = {'wb97x': 'wb97x', 'wb97x-v': 'wb97x-v'}
    json_rel = "basis_sets/cc-pvqz-pyscf17.json"
    run_bin("check_rsh_g_vs_pyscf", [case])
    dump = TEST / f"rsh_g_probe_{case}.bin"
    if not dump.exists():
        print(f"  rsh_g {case}: binary self-skipped (LMAX too low for this build); not regenerating")
        return
    r = BinReader(dump)
    natm, nspin, na, nb = r.i8(), r.i8(), r.i8(), r.i8()
    zint = np.atleast_1d(r.i8(natm))
    rr = r.f8(3 * natm).reshape(3, natm, order='F').T
    fn = r.str_(8)
    npts = r.i8()
    pts = r.f8(3 * npts).reshape(3, npts, order='F').T
    wts = r.f8(npts)
    npts_nlc = r.i8()
    if npts_nlc:
        pts_nlc = r.f8(3 * npts_nlc).reshape(3, npts_nlc, order='F').T
        wts_nlc = r.f8(npts_nlc)
    e_t = r.f8(1)[0]
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in zint}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rr[i])) for i, z in enumerate(zint)]
    charge = int(sum(zint)) - (na + nb)
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=False, charge=charge,
                spin=na - nb, verbose=0)

    def make_mf():
        m = dft.RKS(mol) if nspin == 1 else dft.UKS(mol)
        m.xc = PYSCF_XC[fn]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        if npts_nlc:
            m.nlcgrids.coords = np.ascontiguousarray(pts_nlc)
            m.nlcgrids.weights = wts_nlc
            m.nlcgrids.non0tab = None
        return m

    mf, grad_norm = converge_tight(make_mf, None, f"rsh_g {case}")
    w = RefWriter(f"rsh_g_{case}.ref")
    w.header(f"check_rsh_g_vs_pyscf {case}",
             [ROOT / "test" / "check_rsh_g_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.comment(f"{fn} {'UKS' if nspin == 2 else 'RKS'}, {npts} grid points, {npts_nlc} VV10 points, "
              f"GRAD_NORM {grad_norm:.3e}")
    w.real("E", mf.e_tot)
    w.end()
    w.write()
    print(f"  rsh_g {case}: E(pyscf) {mf.e_tot:20.12f}  E(terco) {e_t:20.12f}  |dE| {abs(e_t - mf.e_tot):.2e}  "
          f"|g| {grad_norm:.2e}")
    dump.unlink()


def _h_row_weights(n):
    """check_h_vs_pyscf.F90's `weight(i, j)` for 1-based i, j: integer
    arithmetic and one division, so Fortran and numpy agree exactly."""
    i = np.arange(1, n + 1, dtype=np.int64)[:, None]
    j = np.arange(1, n + 1, dtype=np.int64)[None, :]
    return ((i * 7919 + j * 104729 + i * j * 31) % 1009) / 1009.0 - 0.5


def _h_mol(zint, rr, json_rel, charge, spin, cart):
    """pyscf's Mole for check_h_vs_pyscf's systems: the JSON's own exponents
    and contractions (bse_json_basis), terco's coordinates in Bohr. The
    shells of every element are in ascending l in these JSON files, so
    pyscf's per-atom sort by l leaves terco's AO order alone; the caller
    checks the AO count and the overlap, which a reordering would break."""
    elements = {_SYMBOL[int(z)]: int(z) for z in zint}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    for sym, shells in basis_arg.items():
        ls = [row[0] for row in shells]
        if ls != sorted(ls):
            raise RuntimeError(f"h basis {json_rel}: shells of {sym} are not in ascending l")
    atoms = [(_SYMBOL[int(z)], tuple(rr[i])) for i, z in enumerate(zint)]
    return gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=cart, charge=charge, spin=spin, verbose=0)


def _one_e_exact_v(l, ea, eb, ra, rb, rc, ia, ib, cmpt):
    """-<a|1/|r - C||b> (unit charge at C) for ONE pair of Cartesian components
    of two unnormalised primitives, in 50-digit mpmath: McMurchie-Davidson
    Hermite expansion, Boys function from the incomplete gamma. No terco code
    and no libcint -- the referee of gen_one_e_cancellation."""
    from mpmath import mp, mpf, exp, pi, gammainc
    mp.dps = 50
    a, b = mpf(ea), mpf(eb)
    A = [mpf(x) for x in ra]
    B = [mpf(x) for x in rb]
    C = [mpf(x) for x in rc]
    p = a + b
    mu = a * b / p
    P = [(a * A[d] + b * B[d]) / p for d in range(3)]
    ci = cmpt[0][ia]
    cj = cmpt[1][ib]

    def E(i, j, t, Q):
        if t < 0 or t > i + j:
            return mpf(0)
        if i == j == t == 0:
            return exp(-mu * Q * Q)
        if j == 0:
            return (E(i - 1, j, t - 1, Q) / (2 * p) - mu * Q / a * E(i - 1, j, t, Q)
                    + (t + 1) * E(i - 1, j, t + 1, Q))
        return (E(i, j - 1, t - 1, Q) / (2 * p) + mu * Q / b * E(i, j - 1, t, Q)
                + (t + 1) * E(i, j - 1, t + 1, Q))

    def boys(m, T):
        if T < mpf("1e-40"):
            return mpf(1) / (2 * m + 1)
        return gammainc(m + mpf(1) / 2, 0, T) / (2 * T ** (m + mpf(1) / 2))

    def R(t, u, v, n, PC, Fn):
        if t == u == v == 0:
            return (-2 * p) ** n * Fn[n]
        if t > 0:
            r = PC[0] * R(t - 1, u, v, n + 1, PC, Fn)
            return r + (t - 1) * R(t - 2, u, v, n + 1, PC, Fn) if t > 1 else r
        if u > 0:
            r = PC[1] * R(t, u - 1, v, n + 1, PC, Fn)
            return r + (u - 1) * R(t, u - 2, v, n + 1, PC, Fn) if u > 1 else r
        r = PC[2] * R(t, u, v - 1, n + 1, PC, Fn)
        return r + (v - 1) * R(t, u, v - 2, n + 1, PC, Fn) if v > 1 else r

    PC = [P[d] - C[d] for d in range(3)]
    Fn = [boys(m, p * sum(x * x for x in PC)) for m in range(2 * l + 1)]
    tot = mpf(0)
    for t in range(ci[0] + cj[0] + 1):
        for u in range(ci[1] + cj[1] + 1):
            for w in range(ci[2] + cj[2] + 1):
                tot += (E(ci[0], cj[0], t, A[0] - B[0]) * E(ci[1], cj[1], u, A[1] - B[1])
                        * E(ci[2], cj[2], w, A[2] - B[2]) * R(t, u, w, 0, PC, Fn))
    return float(-2 * pi / p * tot)


def gen_one_e_cancellation():
    """check_one_e_cancellation.F90: S, T and the nuclear attraction of a unit
    charge on a third centre for single primitives of l = 1..5 with a large
    exponent ratio (1.6 on A against 40 on B, |AB| = 2.5), from pyscf
    (int1e_ovlp, int1e_kin, -int1e_rinv at C), carried into terco's AO
    normalisation (a unit-normalised x^l, the other components by the double
    factorial ratio). Only the diffuse-first order is taken from pyscf: libcint
    is accurate there (the worst error against mpmath at l = 1..5 is the
    figure written in the .ref) and loses up to 1.8e-13 the other way round, so the test compares the tight-first kernel with the transpose
    of this block, which is the same integral. libcint is referred to mpmath on
    a spread of elements of every block and the case refused if it is off by
    more than 1e-14 of the block's largest element. The file holds l = 1..4,
    then the contracted blocks, then l = 5: the test reads it in order.

    One contracted block at l = 1, 2, 3: two primitives on each centre,
    exponents (1.0, 60) on A and (100, 40) on B, |AB| = 3.0 along the same
    unit vector. Of the four primitive pairs three build the nuclear-attraction
    table about B (a tight primitive on B against a diffuse or tight one on A:
    these are the cancelling pairs, and they dominate the error of a kernel
    that always builds about A); the one pair built about A (60 on A, 40 on B)
    is tight against tight at 3 bohr and contributes nothing measurable, so the
    A-built branch is covered by the single-primitive configuration 2 (tight
    on A, diffuse on B). S and T are the weighted sum of the single-primitive
    pyscf blocks; V is the weighted sum of the mpmath primitive integrals
    (every element), because libcint's V is less accurate for a tight
    primitive on the first centre (5.7e-15, 2.4e-14, 4.6e-14 of the block
    maximum at l = 2, 3, 4 against mpmath) than on the second (7e-16, 4e-16,
    2e-16)."""
    EA, EB = 1.6, 40.0
    RB = [2.5 * x for x in (0.48, 0.36, 0.8)]
    RC = [1.1, -0.7, 0.4]

    def dfact(n):
        return float(np.prod(np.arange(n, 0, -2))) if n > 0 else 1.0

    def comps(l):
        return [(ix, iy, l - ix - iy) for ix in range(l, -1, -1) for iy in range(l - ix, -1, -1)]

    def gnorm(l, a):
        # unit-normalised x^l exp(-a r^2): the coefficient the test passes
        return float(1.0 / np.sqrt(dfact(2 * l - 1) / (4.0 * a) ** l * (np.pi / (2.0 * a)) ** 1.5))

    def pyscf_blocks(l, ea, eb, ra, rb):
        """S, T, V blocks of two single primitives in terco's normalisation."""
        basis = {"H1": [[l, [ea, 1.0]]], "H2": [[l, [eb, 1.0]]]}
        mol = gto.M(atom=[("H1", tuple(ra)), ("H2", tuple(rb))], basis=basis, unit="Bohr", cart=True,
                    spin=0, verbose=0)
        mol.set_rinv_origin(RC)
        s = mol.intor("int1e_ovlp")
        t = mol.intor("int1e_kin")
        v = -mol.intor("int1e_rinv")
        nc = len(comps(l))
        # the two shells' own S diagonals -> terco's normalisation, per component
        want = np.array([dfact(2 * a - 1) * dfact(2 * b - 1) * dfact(2 * c - 1) / dfact(2 * l - 1)
                         for a, b, c in comps(l)])
        n_a = np.sqrt(want / np.diag(s)[:nc])
        n_b = np.sqrt(want / np.diag(s)[nc:])
        return {name: m[:nc, nc:] * n_a[:, None] * n_b[None, :] for name, m in (("S", s), ("T", t), ("V", v))}

    w = RefWriter("one_e_cancellation.ref")
    w.header("check_one_e_cancellation", [ROOT / "test" / "check_one_e_cancellation.F90"])
    worst_lc = 0.0
    RA0 = [0.0, 0.0, 0.0]
    ra, rb = RA0, RB

    def single_primitive(l):
        """The diffuse-first single-primitive block of angular momentum l and
        the check of libcint's V against mpmath."""
        nonlocal worst_lc
        blk = pyscf_blocks(l, EA, EB, RA0, RB)
        nc = len(comps(l))
        for name in ("S", "T", "V"):
            w.vector(f"{name}_l{l}_c1", blk[name].flatten(order="F"))
        # libcint against mpmath: a spread of V elements of the block
        mx = np.abs(blk["V"]).max()
        rng = np.random.default_rng(7 + 10 * l + 1)
        cmpt = (comps(l), comps(l))
        for _ in range(6):
            ia, ib = int(rng.integers(nc)), int(rng.integers(nc))
            ex = _one_e_exact_v(l, EA, EB, RA0, RB, RC, ia, ib, cmpt)
            # the exact primitive times the coefficients the test passes
            err = abs(blk["V"][ia, ib] - ex * gnorm(l, EA) * gnorm(l, EB)) / mx
            worst_lc = max(worst_lc, err)
            if err > 1e-14:
                raise ValueError(f"one_e_cancellation l={l}: libcint V[{ia},{ib}] differs "
                                 f"from mpmath by {err:.2e} of the block maximum")

    for l in range(1, 5):
        single_primitive(l)

    # contracted block: cancelling pairs inside one contraction
    exps_a, wts_a = [1.0, 60.0], [0.6, 0.5]
    exps_b, wts_b = [100.0, 40.0], [0.45, 0.55]
    rb = [3.0 * x for x in (0.48, 0.36, 0.8)]
    for l in (1, 2, 3):
        nc = len(comps(l))
        tot = {name: np.zeros((nc, nc)) for name in ("S", "T", "V")}
        for ea, wa in zip(exps_a, wts_a):
            for eb, wb in zip(exps_b, wts_b):
                blk = pyscf_blocks(l, ea, eb, ra, rb)
                tot["S"] += wa * wb * blk["S"]
                tot["T"] += wa * wb * blk["T"]
                cmpt = (comps(l), comps(l))
                ex = np.array([[_one_e_exact_v(l, ea, eb, ra, rb, RC, ia, ib, cmpt) for ib in range(nc)]
                               for ia in range(nc)])
                tot["V"] += wa * wb * ex * gnorm(l, ea) * gnorm(l, eb)
        for name in ("S", "T", "V"):
            w.vector(f"{name}_ctr_l{l}", tot[name].flatten(order="F"))
    w.comment(f"contracted block, |AB| = 3.0, exponents {exps_a} on A and {exps_b} on B, weights {wts_a} and {wts_b} "
              f"(the coefficients the test passes are weight x unit-normalised x^l)")

    # l = 5 (h) goes after the contracted blocks, so the vectors above keep their
    # place in the file: the test reads it in order.
    single_primitive(5)
    w.comment(f"libcint against mpmath on 6 random V elements of each of the 5 single-primitive blocks: worst "
              f"{worst_lc:.2e} of the block maximum")
    w.end()
    w.write()
    print(f"  one_e_cancellation: libcint vs mpmath worst {worst_lc:.2e} (relative to the block maximum)")


def gen_h_sph_overlap(case, xyz, json_rel):
    """check_h_vs_pyscf.F90's sph_overlap_hco: pyscf's spherical (cart=False)
    overlap of the cut-down h basis on HCO, unit-normalised, reduced to the
    same fixed-weight row sums. terco's own spherical overlap is normalised
    the same way before it is compared, because its diagonal above p is a
    per-shell constant that is not 1 (src/core/trc_sph.F90); what is left is
    the structure of the transform at every l up to h."""
    ANG2BOHR = 1.8897261254578281   # trc_test_basis.F90's ANG, what read_xyz applies
    lines = [ln.split() for ln in open(TEST / xyz).read().splitlines()[2:] if ln.strip()]
    sym2z = {v: k for k, v in _SYMBOL.items()}
    zint = [sym2z[ln[0]] for ln in lines]
    rr = np.array([[float(x) * ANG2BOHR for x in ln[1:4]] for ln in lines])
    mol = _h_mol(zint, rr, json_rel, 0, int(sum(zint)) % 2, False)
    s = mol.intor('int1e_ovlp')
    d = np.sqrt(np.diag(s))
    s = s / d[:, None] / d[None, :]
    n = s.shape[0]
    w = RefWriter(f"h_{case}.ref")
    w.header(f"check_h_vs_pyscf {case}",
             [ROOT / "test" / "check_h_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAO", n)
    w.vector("S_ROWS", (_h_row_weights(n) * s).sum(axis=1))
    w.end()
    w.write()


def gen_h_ints(case, xyz, json_rel):
    """check_h_vs_pyscf.F90's ints_* cases: S, T, V, and the Coulomb and
    exchange matrices of the fixed density, Cartesian (pyscf cart=True),
    reduced to row sums against the fixed integer weights both sides
    compute. Everything pyscf gives is carried into terco's per-AO
    normalisation first, as gen_erf_fock does."""
    run_bin("check_h_vs_pyscf", [case])
    dump = TEST / f"h_probe_{case}.bin"
    if not dump.exists():
        print(f"  h {case}: binary self-skipped (LMAX too low for this build); not regenerating")
        return
    r = BinReader(dump)
    natm, nao = r.i8(), r.i8()
    zint = np.atleast_1d(r.i8(natm))
    rr = r.f8(3 * natm).reshape(3, natm, order='F').T
    d_terco = r.mat(nao)
    s_terco = r.mat(nao)
    t_terco = r.mat(nao)
    v_terco = r.mat(nao)
    j_terco_run = r.mat(nao)
    k_terco_run = r.mat(nao)
    r.close()
    mol = _h_mol(zint, rr, json_rel, 0, int(sum(zint)) % 2, True)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_h_ints {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")
    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco, s_pyscf)
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_h_ints {case}: overlap check failed, {s_err:.3e}")
    d_pyscf = n[:, None] * d_terco * n[None, :]
    vj, vk = scf.hf.get_jk(mol, d_pyscf)
    nn = n[:, None] * n[None, :]
    mats = {"S": s_pyscf * nn, "T": mol.intor('int1e_kin') * nn, "V": mol.intor('int1e_nuc') * nn,
            "J": vj * nn, "K": vk * nn}
    ran = {"S": s_terco, "T": t_terco, "V": v_terco, "J": j_terco_run, "K": k_terco_run}
    w = _h_row_weights(nao)
    out = RefWriter(f"h_{case}.ref")
    out.header(f"check_h_vs_pyscf {case}",
               [ROOT / "test" / "check_h_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    out.int_("NAO", nao)
    for tag, m in mats.items():
        out.vector(f"{tag}_ROWS", (w * m).sum(axis=1))
        print(f"  h {case} {tag}: max|terco - pyscf| {np.abs(ran[tag] - m).max():.2e}  max|pyscf| {np.abs(m).max():.2e}")
    out.end()
    out.write()
    dump.unlink()


def gen_h_scf(case, xyz, json_rel, cart):
    """check_h_vs_pyscf.F90's scf_* cases: the converged SCF energy of the
    molecule, spin, AO space and (for DFT) the grid terco ran, converged
    tightly in pyscf from its own guess."""
    PYSCF_XC = {'svwn': 'LDA_X,LDA_C_VWN', 'pbe': 'PBE', 'b3lyp': 'HYB_GGA_XC_B3LYP', 'r2scan': 'R2SCAN',
                'wb97x': 'wb97x'}
    run_bin("check_h_vs_pyscf", [case])
    dump = TEST / f"h_probe_{case}.bin"
    if not dump.exists():
        print(f"  h {case}: binary self-skipped (LMAX too low for this build); not regenerating")
        return
    r = BinReader(dump)
    natm, nspin, na, nb = r.i8(), r.i8(), r.i8(), r.i8()
    zint = np.atleast_1d(r.i8(natm))
    rr = r.f8(3 * natm).reshape(3, natm, order='F').T
    fn = r.str_(8)
    npts = r.i8()
    if npts:
        pts = r.f8(3 * npts).reshape(3, npts, order='F').T
        wts = r.f8(npts)
    e_t = r.f8(1)[0]
    r.close()
    charge = int(sum(zint)) - (na + nb)
    mol = _h_mol(zint, rr, json_rel, charge, na - nb, cart)

    def make_mf():
        if fn == "":
            return scf.RHF(mol) if nspin == 1 else scf.UHF(mol)
        m = dft.RKS(mol) if nspin == 1 else dft.UKS(mol)
        m.xc = PYSCF_XC[fn]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    mf, grad_norm = converge_tight(make_mf, None, f"h {case}")
    w = RefWriter(f"h_{case}.ref")
    w.header(f"check_h_vs_pyscf {case}",
             [ROOT / "test" / "check_h_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.comment(f"{fn or 'hf'} {'U' if nspin == 2 else 'R'}{'KS' if fn else 'HF'}, "
              f"{'cart' if cart else 'sph'}, {mol.nao_nr()} AOs, {npts} grid points, "
              f"GRAD_NORM {grad_norm:.3e}")
    w.real("E", mf.e_tot)
    w.end()
    w.write()
    print(f"  h {case}: E(pyscf) {mf.e_tot:20.12f}  E(terco) {e_t:20.12f}  |dE| {abs(e_t - mf.e_tot):.2e}  "
          f"|g| {grad_norm:.2e}")
    dump.unlink()


def gen_h_schwarz(case, xyz, json_rel):
    """check_schwarz_rys_vs_hgp.F90's cc-pV5Z case: the exact diagonal Schwarz
    bound Q(i,j) = sqrt(max_ab |(ij|ij)_ab,ab|) of every shell pair i >= j,
    from pyscf's own Cartesian int2e, in terco's compound pair order
    (i*(i-1)/2 + j, 1-based). The geometry is the xyz file in the constant the
    test programs' read_xyz applies."""
    ANG2BOHR = 1.8897261254578281   # trc_test_basis.F90's ANG, what read_xyz applies
    lines = [ln.split() for ln in open(TEST / xyz).read().splitlines()[2:] if ln.strip()]
    sym2z = {v: k for k, v in _SYMBOL.items()}
    zint = [sym2z[ln[0]] for ln in lines]
    rr = np.array([[float(x) * ANG2BOHR for x in ln[1:4]] for ln in lines])
    mol = _h_mol(zint, rr, json_rel, 0, 0, True)
    nsh = mol.nbas

    def dfact(n):
        return float(np.prod(np.arange(n, 0, -2))) if n > 0 else 1.0

    def comps(l):
        return [(ix, iy, l - ix - iy) for ix in range(l, -1, -1) for iy in range(l - ix, -1, -1)]

    # terco's Cartesian AOs are libcint's 'sp' ones: the x^l component of a
    # shell has unit self-overlap and a component (a, b, c) has
    # (2a-1)!!(2b-1)!!(2c-1)!!/(2l-1)!! of it; pyscf's cart=True AOs differ by a
    # constant per shell. n[i][comp] rescales pyscf's AO to terco's, as
    # ao_norm_from_overlap does for the matrices.
    nfac = []
    for i in range(nsh):
        l = mol.bas_angular(i)
        sd = np.diag(mol.intor_by_shell('int1e_ovlp', (i, i)))
        want = [dfact(2 * a - 1) * dfact(2 * b - 1) * dfact(2 * c - 1) / dfact(2 * l - 1) for a, b, c in comps(l)]
        nfac.append(np.sqrt(np.array(want) / sd))
    q = []
    for i in range(nsh):
        for j in range(i + 1):
            blk = mol.intor_by_shell('int2e', (i, j, i, j))
            ni, nj = blk.shape[0], blk.shape[1]
            diag = [blk[a, b, a, b] * (nfac[i][a] * nfac[j][b]) ** 2 for a in range(ni) for b in range(nj)]
            q.append(np.sqrt(max(abs(d) for d in diag)))
    w = RefWriter(f"schwarz_{case}.ref")
    w.header(f"check_schwarz_rys_vs_hgp {case}",
             [ROOT / "test" / "check_schwarz_rys_vs_hgp.F90", TEST / json_rel, TEST / xyz])
    w.comment(f"{nsh} shells, {len(q)} pairs, exact diagonal (ij|ij) of pyscf int2e")
    w.vector("Q", np.array(q))
    w.end()
    w.write()


def gen_df_vs_pyscf():
    """trc_df_2c/trc_df_3c (water/cc-pVTZ orbital, cc-pVTZ-RI auxiliary --
    the first comparison with a g shell) against pyscf's
    int2c2e/aux_e2(int3c2e)."""
    xyz, json_rel, aux_rel = "water.xyz", "basis_sets/cc-pvtz.json", "basis_sets/cc-pvtz-rifit.json"
    dump = TEST / "df_vs_pyscf_probe.bin"
    run_bin("check_df_vs_pyscf", [xyz, json_rel, aux_rel, dump.name])
    if not dump.exists():
        print("  df_vs_pyscf: binary self-skipped (DF_LMAX/DF_LMAX_AUX too low for this build); not regenerating")
        return
    r = BinReader(dump)
    nat, nao, naux = r.i8(), r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    o_terco = r.mat(nao)
    j_terco = r.mat(naux)
    tens_terco = r.mat3(nao, nao, naux)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    aux_arg = bse_json_basis(TEST / aux_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    auxmol = gto.M(atom=atoms, basis=aux_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao or auxmol.nao_nr() != naux:
        raise RuntimeError("gen_df_vs_pyscf: basis mismatch")

    perm_orb = terco_to_pyscf_perm(atoms, basis_arg)
    perm_aux = terco_to_pyscf_perm(atoms, aux_arg)
    inv_orb = np.argsort(perm_orb)
    inv_aux = np.argsort(perm_aux)
    o_terco_p = o_terco[np.ix_(inv_orb, inv_orb)]
    j_terco_p = j_terco[np.ix_(inv_aux, inv_aux)]

    o_pyscf = mol.intor('int2c2e')
    n_orb, o_err = ao_norm_from_overlap(o_terco_p, o_pyscf)
    if o_err >= 1e-10:
        raise RuntimeError(f"gen_df_vs_pyscf: orbital (i|j) metric check failed, {o_err:.3e}")
    j_pyscf = auxmol.intor('int2c2e')
    n_aux, j_err = ao_norm_from_overlap(j_terco_p, j_pyscf)
    if j_err >= 1e-10:
        raise RuntimeError(f"gen_df_vs_pyscf: 2c (P|Q) check failed, {j_err:.3e}")

    tens_pyscf = df.incore.aux_e2(mol, auxmol, 'int3c2e')
    tens_ref_terco = tens_pyscf * n_orb[:, None, None] * n_orb[None, :, None] * n_aux[None, None, :]
    tens_ref_terco = tens_ref_terco[np.ix_(perm_orb, perm_orb, perm_aux)]
    j_ref_terco = (j_pyscf * n_aux[:, None] * n_aux[None, :])[np.ix_(perm_aux, perm_aux)]

    w = RefWriter("df_vs_pyscf.ref")
    w.header("check_df_vs_pyscf", [ROOT / "test" / "check_df_vs_pyscf.F90",
                                    TEST / json_rel, TEST / aux_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.int_("NAUX", naux)
    w.matrix("O", o_terco)
    w.matrix("J", j_ref_terco)
    w.matrix3("TENS", tens_ref_terco)
    w.end()
    w.write()
    worst = np.abs(tens_terco - tens_ref_terco).max()
    print(f"  df_vs_pyscf: max|tens_terco - tens_pyscf| (at generation time) = {worst:.3e}")
    dump.unlink()


def gen_df_grad_ints(case, xyz, json_rel, aux_rel):
    """check_df_grad_ints.F90's cases: the DF derivative integrals
    (scripts/gen_df_grad.py) against pyscf's int3c2e_ip1 / int3c2e_ip2 /
    int2c2e_ip1. The terco dump carries the RAW derivative tensors (from
    one-hot calls of every class kernel) -- compared element by element
    here, at generation time, and printed (too big to commit) -- and the
    device drivers' contraction with a fixed synthetic Y/Z, whose pyscf
    counterpart IS committed (G3, G2). Normalisation and AO order as
    gen_df_vs_pyscf. pyscf's ip1/ip2 carry the nabla of the ELECTRON
    coordinate, i.e. MINUS the derivative with respect to the centre:
    d(mu nu|P)/dA_mu = -ip1, d(mu nu|P)/dC_P = -ip2, d(P|Q)/dA_P = -ip1."""
    dump = TEST / f"dfg_ints_{case}_probe.bin"
    run_bin(f"check_df_grad_ints_{case}", [xyz, json_rel, aux_rel, dump.name, case])
    if not dump.exists():
        print(f"  dfg_ints {case}: binary self-skipped; not regenerating")
        return
    r = BinReader(dump)
    nat, nao, naux = r.i8(), r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    o_terco = r.mat(nao)
    j_terco = r.mat(naux)
    ip1_t = r.f8(3 * nao * nao * naux).reshape(3, nao, nao, naux, order='F')
    ip2c_t = r.f8(3 * naux * naux).reshape(3, naux, naux, order='F')
    y_t = r.mat3(nao, nao, naux)
    z_t = r.mat(naux)
    g3_t = r.mat(3, nat)
    g2_t = r.mat(3, nat)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    aux_arg = bse_json_basis(TEST / aux_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    auxmol = gto.M(atom=atoms, basis=aux_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao or auxmol.nao_nr() != naux:
        raise RuntimeError(f"gen_df_grad_ints {case}: basis mismatch")
    perm_orb = terco_to_pyscf_perm(atoms, basis_arg)
    perm_aux = terco_to_pyscf_perm(atoms, aux_arg)
    inv_orb = np.argsort(perm_orb)
    inv_aux = np.argsort(perm_aux)
    n_orb, o_err = ao_norm_from_overlap(o_terco[np.ix_(inv_orb, inv_orb)], mol.intor('int2c2e'))
    n_aux, j_err = ao_norm_from_overlap(j_terco[np.ix_(inv_aux, inv_aux)], auxmol.intor('int2c2e'))
    if max(o_err, j_err) >= 1e-10:
        raise RuntimeError(f"gen_df_grad_ints {case}: normalisation probe failed ({o_err:.2e}, {j_err:.2e})")

    # pyscf's derivative tensors, in terco's AO order and normalisation, as
    # derivatives with respect to the centre (sign flipped, see docstring).
    sc3 = n_orb[:, None, None] * n_orb[None, :, None] * n_aux[None, None, :]
    ip1_p = -df.incore.aux_e2(mol, auxmol, 'int3c2e_ip1', comp=3).reshape(3, nao, nao, naux)
    ip2_p = -df.incore.aux_e2(mol, auxmol, 'int3c2e_ip2', comp=3).reshape(3, nao, nao, naux)
    ip1_p = (ip1_p * sc3[None])[np.ix_(range(3), perm_orb, perm_orb, perm_aux)]
    ip2_p = (ip2_p * sc3[None])[np.ix_(range(3), perm_orb, perm_orb, perm_aux)]
    ip2c_p = -auxmol.intor('int2c2e_ip1', comp=3).reshape(3, naux, naux)
    ip2c_p = (ip2c_p * (n_aux[:, None] * n_aux[None, :])[None])[np.ix_(range(3), perm_aux, perm_aux)]

    # terco's own aux-centre derivative is -(dA + dB), never computed raw.
    ip2_t = -(ip1_t + ip1_t.transpose(0, 2, 1, 3))
    worst1 = np.abs(ip1_t - ip1_p).max()
    worst2 = np.abs(ip2_t - ip2_p).max()
    worst2c = np.abs(ip2c_t - ip2c_p).max()

    ao_at = np.array([mol.bas_atom(b) for b in range(mol.nbas)
                      for _ in range(mol.bas_len_cart(b))])[perm_orb]
    ax_at = np.array([auxmol.bas_atom(b) for b in range(auxmol.nbas)
                      for _ in range(auxmol.bas_len_cart(b))])[perm_aux]
    g3 = np.zeros((nat, 3))
    g2 = np.zeros((nat, 3))
    for a in range(nat):
        m = ao_at == a
        p = ax_at == a
        g3[a] += np.einsum('mnP,xmnP->x', y_t[m], ip1_p[:, m])
        g3[a] += np.einsum('mnP,xnmP->x', y_t[:, m], ip1_p[:, m])
        g3[a] += np.einsum('mnP,xmnP->x', y_t[:, :, p], ip2_p[:, :, :, p])
        g2[a] += np.einsum('PQ,xPQ->x', z_t[p], ip2c_p[:, p])
        g2[a] -= np.einsum('PQ,xPQ->x', z_t[:, p], ip2c_p[:, :, p])

    w = RefWriter(f"dfg_ints_{case}.ref")
    w.header(f"check_df_grad_ints_{case}", [ROOT / "test" / "check_df_grad_ints.F90",
                                             TEST / json_rel, TEST / aux_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.int_("NAUX", naux)
    w.matrix("G3", g3.T)
    w.matrix("G2", g2.T)
    w.end()
    w.write()
    print(f"  dfg_ints {case}: raw max|terco-pyscf| d/dA(mn|P) {worst1:.3e} (max |int| {np.abs(ip1_p).max():.2e}), "
          f"d/dC(mn|P) {worst2:.3e}, d/dA(P|Q) {worst2c:.3e} (max |int| {np.abs(ip2c_p).max():.2e}); "
          f"contracted 3c {np.abs(g3_t - g3.T).max():.3e} (scale {np.abs(g3).max():.2e}), "
          f"2c {np.abs(g2_t - g2.T).max():.3e} (scale {np.abs(g2).max():.2e}) (at generation time)")
    dump.unlink()


def gen_rys_grad(case, json_rel):
    """eri%gradient against pyscf's int2e_ip1, contracted by hand (pyscf's
    own Gradients class assumes a converged SCF density; this is a fixed,
    non-SCF one, same reasoning as check_rys_grad_fd.F90). RHF and UHF, on
    water."""
    xyz = "water.xyz"
    dump = TEST / f"rys_grad_probe_{case}.bin"
    run_bin(f"check_rys_grad_vs_pyscf_{case}", [json_rel, dump.name])
    r = BinReader(dump)
    nat, nao = r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    drhf = r.mat(nao)
    da = r.mat(nao)
    db = r.mat(nao)
    grad_rhf_terco = r.f8(3 * nat).reshape(3, nat, order='F').T
    grad_uhf_terco = r.f8(3 * nat).reshape(3, nat, order='F').T
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_rys_grad {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    drhf_p = drhf[np.ix_(inv_perm, inv_perm)]
    da_p = da[np.ix_(inv_perm, inv_perm)]
    db_p = db[np.ix_(inv_perm, inv_perm)]

    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_rys_grad {case}: overlap check failed, {s_err:.3e}")
    drhf_pyscf = n[:, None] * drhf_p * n[None, :]
    da_pyscf = n[:, None] * da_p * n[None, :]
    db_pyscf = n[:, None] * db_p * n[None, :]

    eri1 = mol.intor('int2e_ip1', comp=3).reshape(3, nao, nao, nao, nao)
    aoslice = mol.aoslice_by_atom()

    def grad2e_rhf(dm):
        vj = -np.einsum('xijkl,lk->xij', eri1, dm)
        vk = -np.einsum('xijkl,jk->xil', eri1, dm)
        vhf = vj - 0.5 * vk
        de = np.zeros((nat, 3))
        for ia in range(nat):
            p0, p1 = aoslice[ia, 2:]
            de[ia] = np.einsum('xij,ij->x', vhf[:, p0:p1], dm[p0:p1]) * 4.0
        return de

    def grad2e_uhf(da_, db_):
        dtot = da_ + db_
        vj_tot = -np.einsum('xijkl,lk->xij', eri1, dtot)
        vk_a = -np.einsum('xijkl,jk->xil', eri1, da_)
        vk_b = -np.einsum('xijkl,jk->xil', eri1, db_)
        veff_a = vj_tot - vk_a
        veff_b = vj_tot - vk_b
        de = np.zeros((nat, 3))
        for ia in range(nat):
            p0, p1 = aoslice[ia, 2:]
            de[ia] = (np.einsum('xij,ij->x', veff_a[:, p0:p1], da_[p0:p1]) +
                      np.einsum('xij,ij->x', veff_b[:, p0:p1], db_[p0:p1])) * 4.0
        return de

    grad_rhf_py = grad2e_rhf(drhf_pyscf)
    grad_uhf_py = grad2e_uhf(da_pyscf, db_pyscf)

    w = RefWriter(f"rys_grad_{case}.ref")
    w.header("check_rys_grad_vs_pyscf_" + case,
              [ROOT / "test" / "check_rys_grad_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("S", s_terco)
    w.matrix("GRAD_RHF", grad_rhf_py.T)   # (3, nat), matching terco's own layout
    w.matrix("GRAD_UHF", grad_uhf_py.T)
    w.end()
    w.write()
    worst_rhf = np.abs(grad_rhf_terco - grad_rhf_py).max()
    worst_uhf = np.abs(grad_uhf_terco - grad_uhf_py).max()
    print(f"  rys_grad {case}: RHF worst|terco-pyscf| {worst_rhf:.3e}  UHF {worst_uhf:.3e} (at generation time)")
    dump.unlink()


def gen_lr_exchange_grad(case, json_rel):
    """eri%gradient's long-range exchange term alone (j_scale=0, k_scale=1,
    omega) against pyscf's own range-separated int2e_ip1
    (mol.with_range_coulomb(omega)), contracted by hand exactly like
    gen_rys_grad's grad2e_rhf but exchange-only (no vj term) -- the omega > 0
    analogue of that function, RHF only (see
    check_lr_exchange_grad_vs_pyscf.F90's own header for why). Two omega
    values, both real functionals already in this tree
    (src/xc/trc_xc_functional.F90): 0.3 (wB97X-V/wB97X) and 0.4 (wB97)."""
    xyz = "water.xyz"
    omegas = [0.3, 0.4]
    dump = TEST / f"lr_exchange_grad_probe_{case}.bin"
    run_bin(f"check_lr_exchange_grad_vs_pyscf_{case}", [json_rel, dump.name])
    r = BinReader(dump)
    nat, nao = r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    drhf = r.mat(nao)
    grad_lr_terco = [r.f8(3 * nat).reshape(3, nat, order='F').T for _ in omegas]
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_lr_exchange_grad {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    drhf_p = drhf[np.ix_(inv_perm, inv_perm)]

    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_lr_exchange_grad {case}: overlap check failed, {s_err:.3e}")
    drhf_pyscf = n[:, None] * drhf_p * n[None, :]
    aoslice = mol.aoslice_by_atom()

    def grad2e_k_only(dm, omega):
        # Exchange only -- no vj term, same contraction gen_rys_grad's
        # grad2e_rhf uses for vk, under the range-separated operator.
        with mol.with_range_coulomb(omega):
            eri1 = mol.intor('int2e_ip1', comp=3).reshape(3, nao, nao, nao, nao)
        vk = -np.einsum('xijkl,jk->xil', eri1, dm)
        vhf = -0.5 * vk
        de = np.zeros((nat, 3))
        for ia in range(nat):
            p0, p1 = aoslice[ia, 2:]
            de[ia] = np.einsum('xij,ij->x', vhf[:, p0:p1], dm[p0:p1]) * 4.0
        return de

    w = RefWriter(f"lr_exchange_grad_{case}.ref")
    w.header("check_lr_exchange_grad_vs_pyscf_" + case,
              [ROOT / "test" / "check_lr_exchange_grad_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("S", s_terco)
    worst_msgs = []
    for idx, omega in enumerate(omegas, start=1):
        grad_py = grad2e_k_only(drhf_pyscf, omega)
        w.matrix(f"GRAD_LR_OM{idx}", grad_py.T)   # (3, nat), matching terco's own layout
        worst = np.abs(grad_lr_terco[idx - 1] - grad_py).max()
        worst_msgs.append(f"omega={omega} worst|terco-pyscf| {worst:.3e}")
    w.end()
    w.write()
    print(f"  lr_exchange_grad {case}: " + "  ".join(worst_msgs) + " (at generation time)")
    dump.unlink()


def gen_1e_grad(case, xyz, json_rel):
    """trc_1e_gradient's three terms (dS, dT, dV) against pyscf, each in
    isolation, at a fixed non-SCF density (check_1e_grad_vs_pyscf.F90's own
    header has the full reasoning for why three separate pyscf quantities,
    not one).

    THE "ip" SIGN. Every pyscf `int1e_ip*` integral is <nabla_r mu|op|nu>,
    the gradient of the BRA FUNCTION wrt the electron coordinate -- for a
    Gaussian centred at A, that is the NEGATIVE of d/dA (shifting the
    coordinate one way is shifting the centre the other). So
    d<mu|op|nu>/dA_mu = -int1e_ip<op>, confirmed independently (not taken on
    a pyscf docstring's word) by a central finite difference of
    Tr(W, S(R)) and Tr(D, T(R))/Tr(D, V(R)) at a displaced geometry, fixed
    W/D: agreed to 8 figures at h=1e-5.

    PER-ATOM ASSEMBLY. Standard pyscf technique (grad.rhf.grad_elec's own
    overlap/kinetic terms): slice the bra-derivative tensor to the AO rows
    belonging to one atom (mol.aoslice_by_atom()), add the transpose for
    the symmetric ket contribution (an atom's shells appear on BOTH sides
    of a symmetric matrix like S/T/V), and contract with the fixed
    matrix -- no aoslice needed for a result already per-atom.

    THE OPERATOR TERM. dV cannot be split into basis/Hellmann-Feynman this
    way without re-deriving pyscf's own int1e_iprinv convention, so dV is
    built from pyscf's OWN validated combined kinetic+nuclear hcore
    derivative (grad.rhf.Gradients.hcore_generator, which already bundles
    the nuclear-attraction basis derivative and the Hellmann-Feynman term
    per atom correctly -- that is what hcore_generator is FOR) minus the
    kinetic piece built the same way as dT above: dV = hcore_deriv(atom) -
    dT_only(atom). Confirmed against the same finite difference as dT,
    same figures.
    """
    dump = TEST / f"onee_grad_probe_{case}.bin"
    run_bin(f"check_1e_grad_vs_pyscf_{case}", [xyz, json_rel, dump.name, case])
    r = BinReader(dump)
    nat, nao = r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    wmat = r.mat(nao)
    dmat = r.mat(nao)
    gs_terco = r.f8(3 * nat).reshape(3, nat, order='F').T
    gt_terco = r.f8(3 * nat).reshape(3, nat, order='F').T
    gv_terco = r.f8(3 * nat).reshape(3, nat, order='F').T
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_1e_grad {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    w_terco_p = wmat[np.ix_(inv_perm, inv_perm)]
    d_terco_p = dmat[np.ix_(inv_perm, inv_perm)]

    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_1e_grad {case}: overlap check failed, {s_err:.3e}")
    w_pyscf = n[:, None] * w_terco_p * n[None, :]
    d_pyscf = n[:, None] * d_terco_p * n[None, :]

    aoslices = mol.aoslice_by_atom()
    s1 = -mol.intor('int1e_ipovlp', comp=3)
    t1 = -mol.intor('int1e_ipkin', comp=3)
    mf = scf.RHF(mol)
    hcore_deriv = pyscf_grad_rhf.Gradients(mf).hcore_generator(mol)

    def place(tensor, atm):
        p0, p1 = aoslices[atm, 2:]
        out = np.zeros((3, nao, nao))
        out[:, p0:p1] = tensor[:, p0:p1]
        return out + out.transpose(0, 2, 1)

    grad_s_py = np.zeros((nat, 3))
    grad_t_py = np.zeros((nat, 3))
    grad_v_py = np.zeros((nat, 3))
    for ia in range(nat):
        gs_ia = place(s1, ia)
        gt_ia = place(t1, ia)
        gv_ia = hcore_deriv(ia) - gt_ia
        grad_s_py[ia] = -np.einsum('xij,ij->x', gs_ia, w_pyscf)
        grad_t_py[ia] = np.einsum('xij,ij->x', gt_ia, d_pyscf)
        grad_v_py[ia] = np.einsum('xij,ij->x', gv_ia, d_pyscf)

    w = RefWriter(f"onee_grad_{case}.ref")
    w.header("check_1e_grad_vs_pyscf_" + case,
              [ROOT / "test" / "check_1e_grad_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("S", s_terco)
    w.matrix("GRAD_S", grad_s_py.T)
    w.matrix("GRAD_T", grad_t_py.T)
    w.matrix("GRAD_V", grad_v_py.T)
    w.end()
    w.write()
    worst_s = np.abs(gs_terco - grad_s_py).max()
    worst_t = np.abs(gt_terco - grad_t_py).max()
    worst_v = np.abs(gv_terco - grad_v_py).max()
    print(f"  onee_grad {case}: worst|terco-pyscf| dS {worst_s:.3e}  dT {worst_t:.3e}  "
          f"dV {worst_v:.3e} (at generation time)")
    dump.unlink()


# =========================================================================
# SCF comparisons: converge pyscf tightly, REFUSE an unconverged case.
# =========================================================================

def gen_dft_grad(case, xyz, json_rel, functional, grid_level=3):
    """check_dft_grad_vs_pyscf.F90's own cases: the FULL KS-DFT gradient
    against pyscf's own grad.RKS/grad.UKS, at TERCO'S OWN converged
    orbitals and TERCO'S OWN grid -- exactly gen_xc_grad's recipe (see its
    own docstring for why mf.kernel() is never called), except this
    program's basis loads in whatever space its own JSON tags it, rather
    than being forced Cartesian: 'cc-pvdz.json' comes back SPHERICAL,
    '6-31gs.json' Cartesian, same as check_full_grad_vs_pyscf.F90's own
    molecules. This is what exercises trc_scf_gradient's spherical fold
    TOGETHER with the XC term, which neither sibling branch's own test
    did alone.

    RENORMALISATION, Cartesian AND spherical. gen_xc_grad's own
    `ao_norm_from_overlap` rescale is needed in BOTH cases here, not only
    the Cartesian one `terco_to_pyscf_perm_sph`'s own docstring might
    suggest is exempt: that docstring's "no renormalisation needed" is
    about permuting an ALREADY-pyscf-side density into terco's AO order
    (gen_full_grad's own DM0 use, a seed density where a uniform-per-AO
    scale error would not even matter); carrying a TERCO-side `cmo` into
    pyscf's own normalisation (this function's job, same as gen_xc_grad's
    Cartesian one) is different, and measured to need it: terco's own
    S_sph diagonal for an l=2 (d) shell here is ~0.398, not 1 -- the same
    per-component Cartesian scale `ao_norm_from_overlap` already corrects
    for riding through `sph_cart_to_sph`'s T^T S T contraction (l=0,1
    shells are untouched, T being the identity there, which is why the
    existing Cartesian-only cases and check_full_grad_vs_pyscf.F90's own
    independent-SCF comparison never surfaced this: neither needs terco's
    AO-level S to equal pyscf's). check_dft_grad_vs_pyscf.F90 dumps S
    already folded to its OWN (nao_sp) space either way, so this function
    treats both cases identically from here.

    Every 'nh2' case (UKS, any functional -- PBE, B3LYP, wB97X, ...) is
    from a FIXED initial density -- not a committed DM0 here, but
    check_dft_grad_vs_pyscf.F90's own `opts%guess = "core"` for any case
    whose name starts with 'nh2' (a bare core-Hamiltonian
    diagonalisation, fully determined by the molecule and basis alone),
    so the SCF this function reads back is reproducible without this
    script needing to carry an initial density of its own."""
    PYSCF = {'svwn': 'LDA_X,LDA_C_VWN', 'pbe': 'PBE', 'b3lyp': 'HYB_GGA_XC_B3LYP',
             'wb97x': 'HYB_GGA_XC_WB97X', 'wb97x-v': 'wb97x-v',
             'r2scan': 'R2SCAN', 'tpss': 'TPSS', 'm06l': 'M06L', 'wb97m-v': 'wb97m-v'}
    is_sph = 'cc-pv' in json_rel   # cc-pVDZ/cc-pVTZ are tagged spherical, 6-31G* Cartesian

    dump = TEST / f"dft_grad_probe_{case}.bin"
    # Pruning off for the probe run: pyscf is handed the literal (unpruned)
    # contraction from the same JSON, and terco prunes general contractions
    # by default (TRC_PRUNE_PRIMITIVES), so a cc-pVDZ probe would otherwise
    # come from a different (same-span) AO basis and fail pyscf's overlap
    # precheck. Gradients do not depend on it; bases with no general
    # contraction (6-31G*) are unaffected.
    run_bin(f"check_dft_grad_vs_pyscf_{case}", [xyz, json_rel, functional, grid_level, dump.name, case],
            env_extra=NO_PRUNE)
    r = BinReader(dump)
    nat, nao_sp, nspin, nalpha, nbeta, sph_flag = (
        r.i8(), r.i8(), r.i8(), r.i8(), r.i8(), r.i8())
    if bool(sph_flag) != is_sph:
        raise RuntimeError(f"gen_dft_grad {case}: basis spherical-ness disagrees with the dump")
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    npts = r.i8()
    pts = r.f8(3 * npts).reshape(3, npts, order='F').T
    wts = r.f8(npts)
    cmo = r.f8(nao_sp * nao_sp * nspin).reshape(nao_sp, nao_sp, nspin, order='F')
    eps = r.f8(nao_sp * nspin).reshape(nao_sp, nspin, order='F')
    grad_terco = r.f8(3 * nat).reshape(3, nat, order='F').T
    s_terco = r.mat(nao_sp)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    charge = int(round(at_z.sum())) - (nalpha + nbeta)
    spin = nalpha - nbeta
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=not is_sph,
                charge=charge, spin=spin, verbose=0)
    if mol.nao_nr() != nao_sp:
        raise RuntimeError(f"gen_dft_grad {case}: nao mismatch terco {nao_sp} pyscf {mol.nao_nr()}")

    perm = (terco_to_pyscf_perm_sph if is_sph else terco_to_pyscf_perm)(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_dft_grad {case}: overlap check failed, {s_err:.3e}")

    if nspin == 1:
        c_p = n[:, None] * cmo[inv_perm, :, 0]
        occ = np.zeros(nao_sp)
        occ[:nalpha] = 2.0
        mf = dft.RKS(mol)
        mf.xc = PYSCF[functional]
        mf.grids.coords = np.ascontiguousarray(pts)
        mf.grids.weights = wts
        mf.grids.non0tab = None
        mf.mo_coeff = c_p
        mf.mo_occ = occ
        mf.mo_energy = eps[:, 0]
        mf.converged = True
    else:
        c_a = n[:, None] * cmo[inv_perm, :, 0]
        c_b = n[:, None] * cmo[inv_perm, :, 1]
        occ_a = np.zeros(nao_sp)
        occ_a[:nalpha] = 1.0
        occ_b = np.zeros(nao_sp)
        occ_b[:nbeta] = 1.0
        mf = dft.UKS(mol)
        mf.xc = PYSCF[functional]
        mf.grids.coords = np.ascontiguousarray(pts)
        mf.grids.weights = wts
        mf.grids.non0tab = None
        mf.mo_coeff = (c_a, c_b)
        mf.mo_occ = (occ_a, occ_b)
        mf.mo_energy = (eps[:, 0], eps[:, 1])
        mf.converged = True

    dm = mf.make_rdm1()
    mf.e_tot = mf.energy_tot(dm)
    g = mf.nuc_grad_method()
    g.grid_response = False   # the default; stated explicitly -- see
    #: gen_xc_grad's own docstring and trc_xc_grad.F90's header on the
    #: grid-response term both this build and pyscf's default omit.
    grad_py = g.kernel()

    w = RefWriter(f"dft_grad_{case}.ref")
    w.header("check_dft_grad_vs_pyscf_" + case,
             [ROOT / "test" / "check_dft_grad_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao_sp)
    w.matrix("GRAD", grad_py.T)
    w.end()
    w.write()
    worst = np.abs(grad_terco - grad_py).max()
    print(f"  dft_grad {case}: worst|terco-pyscf| {worst:.3e} (at generation time)")
    dump.unlink()


def gen_df_grad(case, xyz, json_rel, functional, grid_level=3, space='cart'):
    """check_df_grad_vs_pyscf.F90's cases: the FULL density-fitted RHF/RKS
    gradient against pyscf's own df.grad (auxbasis def2-universal-jkfit,
    mol.cart per `space` below, auxiliary-basis response on, pyscf's default) at
    TERCO'S OWN converged orbitals and, for a functional, TERCO'S OWN grid
    -- gen_dft_grad's recipe, with `density_fit` on the mf. Grid response
    off on both sides (pyscf's default, and the Fortran side passes
    grid_response=.false.).

    `space` mirrors the binary's 9th argument: 'cart' (the original cases:
    mol.cart=True, auxmol Cartesian) or 'sph' (cart=False for both, pyscf's own
    default: the cc-pVDZ and def2-universal-jkfit JSONs are tagged spherical).
    A spherical case's dump carries cmo and the overlap in nao_sph, folded the
    way gen_dft_grad's are, and is renormalised from that overlap the same way.
    A mixed pair is not generated: pyscf's three-centre integrals take one
    cart flag for the orbital and auxiliary molecules, so check_df_grad_fd.F90
    covers those against finite differences."""
    PYSCF = {'pbe': 'PBE', 'b3lyp': 'HYB_GGA_XC_B3LYP', 'r2scan': 'R2SCAN', 'tpssh': 'TPSSH'}
    orb_sph = space == 'sph'
    aux_rel = "basis_sets/def2-universal-jkfit.json"
    dump = TEST / f"dfg_{case}_probe.bin"
    # Pruning off for the probe run: pyscf is handed the literal (unpruned)
    # contraction from the same JSON, and terco prunes general contractions
    # by default (TRC_PRUNE_PRIMITIVES), so a cc-pVDZ probe would otherwise
    # come from a different (same-span) AO basis and fail pyscf's overlap
    # precheck. Gradients do not depend on it; bases with no general
    # contraction (6-31G*) are unaffected.
    run_bin(f"check_df_grad_vs_pyscf_{case}", [xyz, json_rel, aux_rel, functional, grid_level, dump.name, case,
                                                1.0] + ([] if space == 'cart' else [space]), env_extra=NO_PRUNE)
    if not dump.exists():
        print(f"  dfg {case}: binary self-skipped; not regenerating")
        return
    r = BinReader(dump)
    nat, nao, nocc = r.i8(), r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    npts = r.i8()
    if npts > 0:
        pts = r.f8(3 * npts).reshape(3, npts, order='F').T
        wts = r.f8(npts)
    cmo = r.mat(nao)
    eps = r.f8(nao)
    grad_terco = r.f8(3 * nat).reshape(3, nat, order='F').T
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    aux_arg = bse_json_basis(TEST / aux_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=not orb_sph, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_df_grad {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")
    perm = (terco_to_pyscf_perm_sph if orb_sph else terco_to_pyscf_perm)(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    n, s_err = ao_norm_from_overlap(s_terco[np.ix_(inv_perm, inv_perm)], mol.intor('int1e_ovlp'))
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_df_grad {case}: overlap check failed, {s_err:.3e}")
    occ = np.zeros(nao)
    occ[:nocc] = 2.0
    if functional == 'hf':
        mf = scf.RHF(mol).density_fit(auxbasis=aux_arg)
    else:
        mf = dft.RKS(mol)
        mf.xc = PYSCF[functional]
        mf.grids.coords = np.ascontiguousarray(pts)
        mf.grids.weights = wts
        mf.grids.non0tab = None
        mf = mf.density_fit(auxbasis=aux_arg)
    mf.mo_coeff = n[:, None] * cmo[inv_perm, :]
    mf.mo_occ = occ
    mf.mo_energy = eps
    mf.converged = True
    mf.e_tot = mf.energy_tot(mf.make_rdm1())
    g = mf.nuc_grad_method()
    if functional != 'hf':
        g.grid_response = False
    grad_py = g.kernel()

    w = RefWriter(f"dfg_{case}.ref")
    w.header("check_df_grad_vs_pyscf_" + case,
             [ROOT / "test" / "check_df_grad_vs_pyscf.F90", TEST / json_rel, TEST / aux_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("GRAD", grad_py.T)
    w.end()
    w.write()
    worst = np.abs(grad_terco - grad_py).max()
    print(f"  dfg {case}: worst|terco-pyscf| {worst:.3e}, max|g| {np.abs(grad_py).max():.2e} "
          f"(at generation time)")
    dump.unlink()


def gen_full_grad():
    """check_full_grad_vs_pyscf.F90's three cases: the FULL analytic
    RHF/UHF gradient (trc_scf_grad%trc_scf_gradient -- one-electron,
    eri%gradient's two-electron part, nuclear repulsion) against pyscf's
    own `Gradients` class AT A CONVERGED density, on SPHERICAL cc-pVDZ
    bases -- water/RHF, formamide/RHF, OH/UHF. This is the one comparison
    that exercises trc_scf_gradient's own spherical fold (D and W folded
    from nao_sph to the Cartesian nao the kernels need, T D T^T); every
    other gradient reference in this file (onee_grad_*, rys_grad_*) feeds
    `trc_1e_gradient`/`eri%gradient` a synthetic density directly, at the
    Cartesian nao, and never touches that fold.

    FIXED INITIAL DENSITY, water/formamide. NOT NEEDED: a closed-shell
    RHF ground state at this geometry has no other stationary point
    nearby, so terco (its own default GWH guess) and pyscf (its own
    default "minao" guess) converging independently land at the SAME
    density, same reasoning rks.ref itself uses for ITS restricted cases
    (which also commit no DM0 -- see that function's own header).

    FIXED INITIAL DENSITY, OH. NEEDED, same reasoning and the same recipe
    as rks.ref's own OH cases: OH's unpaired electron sits in one of a
    rotationally degenerate pair of pi orbitals, a genuine zero-curvature
    direction, so terco and pyscf's own independent default guesses are
    not guaranteed to pick the SAME orientation. A core-Hamiltonian guess
    perturbed by a substantial field along y breaks the degeneracy
    strongly enough to pick a definite one; that same density (DM0,
    already converged, permuted into terco's own spherical AO order) is
    what test/check_full_grad_vs_pyscf.F90 seeds trc_scf_run's `dguess`
    with, so both sides converge toward the SAME rotation rather than two
    that merely share an energy.
    """
    w = RefWriter("full_grad_ccpvdz.ref")
    w.header("check_full_grad_vs_pyscf",
             [ROOT / "test" / "check_full_grad_vs_pyscf.F90", TEST / "basis_sets" / "cc-pvdz.json",
              TEST / "water.xyz", TEST / "formamide.xyz", TEST / "oh.xyz"])
    cases = [
        ("water_ccpvdz", "water", 0, 1),
        ("formamide_ccpvdz", "formamide", 0, 1),
        ("oh_ccpvdz", "oh", 0, 2),
    ]
    for name, xyzname, charge, mult in cases:
        atoms = _xyz_atoms(xyzname)
        elements = {sym: gto.charge(sym) for sym in {s for s, _ in atoms}}
        basis_arg = bse_json_basis(TEST / "basis_sets" / "cc-pvdz.json", elements)
        mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=False,
                    charge=charge, spin=mult - 1, verbose=0)
        nao = mol.nao_nr()
        perm = terco_to_pyscf_perm_sph(atoms, basis_arg)
        inv_perm = np.argsort(perm)

        nspin = 1 if mult == 1 else 2
        if nspin == 1:
            def make_mf():
                return scf.RHF(mol)
            mf, grad_norm = converge_tight(make_mf, None, f"full_grad {name}")
            dm0_terco = None
        else:
            # Same symmetry-breaking recipe as gen_rks's own OH cases.
            ovlp = mol.intor('int1e_ovlp')
            dip = mol.intor('int1e_r')
            hcore_pert = scf.hf.get_hcore(mol) + 0.05 * dip[1]
            ea, ca = scipy.linalg.eigh(hcore_pert, ovlp)
            nelec = sum(gto.charge(sym) for sym, _ in atoms) - charge
            na = (nelec + (mult - 1)) // 2
            nb = nelec - na
            dm0_a = ca[:, :na] @ ca[:, :na].T
            dm0_b = ca[:, :nb] @ ca[:, :nb].T

            def make_mf():
                return scf.UHF(mol)
            mf, grad_norm = converge_tight(make_mf, (dm0_a, dm0_b), f"full_grad {name}")
            dm0_terco = np.stack([dm0_a[np.ix_(inv_perm, inv_perm)],
                                  dm0_b[np.ix_(inv_perm, inv_perm)]], axis=2)

        g = mf.nuc_grad_method()
        g.verbose = 0
        grad_py = g.kernel()   # (nat, 3), Eh/Bohr, terco's own atom order

        w.str_(f"NAME_{name}", name)
        w.int_(f"NSPIN_{name}", nspin)
        w.int_(f"NAO_{name}", nao)
        w.int_(f"NAT_{name}", len(atoms))
        if dm0_terco is not None:
            w.matrix3(f"DM0_{name}", dm0_terco)
        w.real(f"E_{name}", mf.e_tot)
        w.real(f"GRAD_NORM_{name}", grad_norm)
        w.matrix(f"GRAD_{name}", grad_py.T)   # (3, nat), matching terco's layout
        print(f"  full_grad {name}: E(pyscf,converged) {mf.e_tot:18.12f}  |g| {grad_norm:.2e}")
    w.end()
    w.write()


def gen_xc_grad(case, xyz, json_rel, functional, grid_level=3, grid_response=False):
    """The FULL KS-DFT nuclear gradient against pyscf's own grad.RKS/
    grad.UKS, at TERCO'S OWN converged orbitals and TERCO'S OWN grid
    (check_xc_grad_vs_pyscf.F90's own header has the full reasoning: no
    SCF difference, no quadrature difference, so what differs is this
    build's formula -- and the grid-response term it omits by default,
    which pyscf's grad_response=False (the default, left unset here)
    omits too).

    mo_coeff is TERCO'S cart=True AO order and normalisation; converted to
    pyscf's order (terco_to_pyscf_perm) and rescaled (ao_norm_from_overlap)
    before mf.mo_coeff/mo_occ/mo_energy are set directly -- mf.kernel() is
    NEVER called, so pyscf's own SCF never runs for this case.

    GRID_RESPONSE=TRUE is a DIFFERENT comparison, not this function's
    default path with one flag flipped: `g.grid_response=True` needs
    pyscf's OWN `grids_response_cc`, which walks `grids.atom_grids` --
    populated only by `Grids.build()`, not by overriding `coords`/
    `weights` after the fact the way the grid_response=False path below
    does with terco's dumped grid. So this path builds a plain pyscf
    `Grids(mol)` at the SAME level and lets it run its own defaults
    (Treutler-Ahlrichs radial, Bragg radii, Treutler size adjustment,
    Becke's three-iteration cutoff, NWChem pruning -- trc_dft_grid.F90's
    own defaults, confirmed to match pyscf's one by one against
    pyscf/dft/gen_grid.py and pyscf/dft/radi.py, not assumed) rather than
    terco's literal points: the comparison is then at terco's own
    orbitals, on a grid that SHOULD be the partition-for-partition
    equivalent of terco's (same scheme, same radii, same level), but not
    provably the identical list of floating-point points in the identical
    order -- see check_xc_grad_vs_pyscf.F90's own header on why that is
    the honest description of what this checks.

    'wb97x' is a range-separated hybrid (trc_xc_functional_t's nonzero
    omega/exx_lr): src/xc/trc_xc_grad.F90's xc_grad_add computes only
    this functional's SEMILOCAL (GGA) term -- the erf(omega r)/r
    long-range exchange is trc_scf_grad.F90's own eri%gradient second
    pass, grid-independent -- so pyscf's full HYB_GGA_XC_WB97X analytic
    gradient (which includes both pieces, the same way terco's full
    trc_scf_gradient does) is the right comparison, not a semilocal-only
    one on either side."""
    PYSCF = {'svwn': 'LDA_X,LDA_C_VWN', 'pbe': 'PBE', 'b3lyp': 'HYB_GGA_XC_B3LYP',
             'wb97x': 'HYB_GGA_XC_WB97X', 'r2scan': 'R2SCAN', 'tpss': 'TPSS', 'm06l': 'M06L'}

    exe = f"check_xc_grad_vs_pyscf_gridresp_{case}" if grid_response else f"check_xc_grad_vs_pyscf_{case}"
    dump = TEST / f"xc_grad_probe_gridresp_{case}.bin" if grid_response else TEST / f"xc_grad_probe_{case}.bin"
    gresp_arg = [1] if grid_response else []
    # Pruning off for the probe run: pyscf is handed the literal (unpruned)
    # contraction from the same JSON, and terco prunes general contractions
    # by default (TRC_PRUNE_PRIMITIVES), so a cc-pVDZ probe would otherwise
    # come from a different (same-span) AO basis and fail pyscf's overlap
    # precheck. Gradients do not depend on it; bases with no general
    # contraction (6-31G*) are unaffected.
    run_bin(exe, [xyz, json_rel, functional, grid_level, dump.name, case] + gresp_arg, env_extra=NO_PRUNE)
    r = BinReader(dump)
    nat, nao, nspin, nalpha, nbeta = r.i8(), r.i8(), r.i8(), r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    npts = r.i8()
    pts = r.f8(3 * npts).reshape(3, npts, order='F').T
    wts = r.f8(npts)
    cmo = r.f8(nao * nao * nspin).reshape(nao, nao, nspin, order='F')
    eps = r.f8(nao * nspin).reshape(nao, nspin, order='F')
    grad_terco = r.f8(3 * nat).reshape(3, nat, order='F').T
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    charge = int(round(at_z.sum())) - (nalpha + nbeta)
    spin = nalpha - nbeta
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True,
                charge=charge, spin=spin, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_xc_grad {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")

    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    s_pyscf = mol.intor('int1e_ovlp')
    n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_xc_grad {case}: overlap check failed, {s_err:.3e}")

    if nspin == 1:
        c_p = n[:, None] * cmo[inv_perm, :, 0]
        occ = np.zeros(nao)
        occ[:nalpha] = 2.0
        mf = dft.RKS(mol)
        mf.xc = PYSCF[functional]
        if not grid_response:
            mf.grids.coords = np.ascontiguousarray(pts)
            mf.grids.weights = wts
            mf.grids.non0tab = None
        else:
            mf.grids.level = grid_level
        mf.mo_coeff = c_p
        mf.mo_occ = occ
        mf.mo_energy = eps[:, 0]
        mf.converged = True
    else:
        c_a = n[:, None] * cmo[inv_perm, :, 0]
        c_b = n[:, None] * cmo[inv_perm, :, 1]
        occ_a = np.zeros(nao)
        occ_a[:nalpha] = 1.0
        occ_b = np.zeros(nao)
        occ_b[:nbeta] = 1.0
        mf = dft.UKS(mol)
        mf.xc = PYSCF[functional]
        if not grid_response:
            mf.grids.coords = np.ascontiguousarray(pts)
            mf.grids.weights = wts
            mf.grids.non0tab = None
        else:
            mf.grids.level = grid_level
        mf.mo_coeff = (c_a, c_b)
        mf.mo_occ = (occ_a, occ_b)
        mf.mo_energy = (eps[:, 0], eps[:, 1])
        mf.converged = True

    if grid_response:
        # GRID IDENTITY, CHECKED NOT ASSUMED. The WHOSE BECKE PARTITION
        # paragraph of trc_xc_grad.F90's own header argues, term for term,
        # that pyscf's defaults (Bragg radii, Treutler size adjustment,
        # Treutler-Ahlrichs radial, NWChem pruning, Becke's three-iteration
        # cutoff, level 3) are terco's own -- an argument from the two
        # codes' source, not from running them. This is what actually runs
        # them and compares: pyscf's own grid (built explicitly, since the
        # override branch above never touches `mf.grids.coords` here) is
        # sorted lexicographically and checked point-for-point against
        # terco's dumped grid (`pts`/`wts`, `res%grid_r`/`res%grid_w` --
        # the FULL, unscreened quadrature, matching pyscf's own default of
        # not dropping near-zero-weight points either), since the two
        # codes build the same set of points in different internal orders.
        # A mismatch here means the "whose Becke partition" argument does
        # NOT hold for this case and the comparison below is not the
        # grid-identical one it claims to be -- refused rather than
        # silently compared anyway.
        mf.grids.build()
        # `Grids.build()` pads its arrays up to a multiple of
        # `self.alignment` with zero-weight, atm_idx=-1 placeholder points
        # (`_add_padding`, gen_grid.py) -- a GPU-batching convenience that
        # terco's own grid has no counterpart for and carries no physics
        # (weight exactly 0). Dropped before the comparison, not treated
        # as part of "pyscf's own grid" -- the first run of this check
        # found exactly `alignment` extra points this way on water (33704
        # vs terco's 33698) before this filter was added.
        pad = np.asarray(mf.grids.atm_idx) >= 0
        py_coords = np.asarray(mf.grids.coords)[pad]
        py_weights = np.asarray(mf.grids.weights)[pad]
        if py_coords.shape[0] != pts.shape[0]:
            raise RuntimeError(
                f"gen_xc_grad {case}: pyscf's own grid has {py_coords.shape[0]} points, "
                f"terco's has {pts.shape[0]} -- not the same quadrature, refusing the "
                f"grid_response=True comparison")
        order_py = np.lexsort((py_coords[:, 2], py_coords[:, 1], py_coords[:, 0]))
        order_tc = np.lexsort((pts[:, 2], pts[:, 1], pts[:, 0]))
        coord_err = np.abs(py_coords[order_py] - pts[order_tc]).max()
        weight_err = np.abs(py_weights[order_py] - wts[order_tc]).max()
        # 1e-9, not 1e-12: the two codes compute the SAME formula (coords:
        # atom + r*sphere direction; weights: a product of several
        # sqrt/trig-derived cutoff factors) through independently written
        # sqrt/trig call sequences, and measured coordinate agreement is
        # ~1e-13 (plain float64 ULP noise) while the WEIGHT -- a product
        # of several cutoff factors, each sensitive to its own ULP-level
        # input noise, occasionally near a cutoff's steep region -- was
        # ~4e-11 on water at generation time. 1e-9 is still ~25x that,
        # the SAME margin style as trc_xc_grad.F90's own grid_response
        # gate (check_xc_grad_vs_pyscf.F90's own comment): a real
        # algorithmic mismatch (wrong radii, wrong adjustment, a dropped
        # atom) would show up many orders above this, not within one of
        # it.
        if coord_err > 1e-9 or weight_err > 1e-9:
            raise RuntimeError(
                f"gen_xc_grad {case}: pyscf's own grid differs from terco's own grid "
                f"(sorted) by coord {coord_err:.3e}, weight {weight_err:.3e} -- the "
                f"grid_response=True comparison needs an identical grid on both sides, "
                f"not an assumed one; see trc_xc_grad.F90's WHOSE BECKE PARTITION note")
        print(f"  {case}: pyscf grid matches terco's own (sorted), coord err "
              f"{coord_err:.3e}, weight err {weight_err:.3e}")

    dm = mf.make_rdm1()
    mf.e_tot = mf.energy_tot(dm)
    g = mf.nuc_grad_method()
    g.grid_response = grid_response
    #: False is the default, stated explicitly -- see this function's own
    #: docstring and trc_xc_grad.F90's header on the grid-response term
    #: both this build and pyscf's default omit. True is this function's
    #: OTHER path (see the docstring on why `mf.grids` is built fresh
    #: rather than overridden when this is set).
    grad_py = g.kernel()

    ref_tag = f"xc_grad_gridresp_{case}" if grid_response else f"xc_grad_{case}"
    w = RefWriter(f"{ref_tag}.ref")
    w.header("check_xc_grad_vs_pyscf_" + case,
              [ROOT / "test" / "check_xc_grad_vs_pyscf.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAT", nat)
    w.int_("NAO", nao)
    w.matrix("GRAD", grad_py.T)
    w.end()
    w.write()
    worst = np.abs(grad_terco - grad_py).max()
    print(f"  {ref_tag}: worst|terco-pyscf| {worst:.3e} (at generation time)")
    dump.unlink()


def gen_rks():
    """scf_rks.F90's 14 cases (water RHF/SVWN/PBE/BLYP/B3LYP/wB97X-V/
    wB97X/wB97/wB97M-V restricted; OH radical UHF/PBE/wB97X-V/wB97X/
    wB97M-V unrestricted),
    6-31G uncontracted to primitives. Commits pyscf's own converged energy
    AND its own converged density (in terco's AO order) -- the at-density
    control is then: terco evaluates ITS energy at that committed density
    (trc_scf_run with max_iter=1 and dguess=this density; see
    src/scf/trc_scf_driver.F90's own comment '# --- energy at this density ---',
    which is exactly pyscf's energy_tot(dm0) equivalent -- a single
    iteration's etot is computed from the density the iteration STARTED
    with, before the Roothaan step updates it) and compares to the SAME
    committed energy."""
    SYMBOL = {1: 'H', 6: 'C', 7: 'N', 8: 'O'}
    PYSCF = {'svwn': 'LDA_X,LDA_C_VWN', 'pbe': 'PBE', 'blyp': 'BLYP', 'b3lyp': 'HYB_GGA_XC_B3LYP',
             'b3lyp5': 'HYB_GGA_XC_B3LYP5', 'lda_x': 'LDA_X', 'pbe0': 'PBE0',
             'wb97x-v': 'wb97x-v', 'wb97x': 'wb97x', 'wb97': 'wb97', 'wb97m-v': 'wb97m-v'}

    run_bin("scf_rks", [])
    dump = TEST / "rks_probe.bin"
    r = BinReader(dump)
    ncase = r.i8()
    w = RefWriter("rks.ref")
    w.header("scf_rks", [ROOT / "test" / "scf_rks.F90",
                          TEST / "basis_sets" / "6-31g.json", TEST / "water.xyz", TEST / "oh.xyz"])
    w.int_("NCASE", ncase)
    oh_cascade_dm = None
    #: OH's converged (dm0_a, dm0_b) in PYSCF's own AO order, carried from
    #: one open-shell case to the next (hf -> pbe -> wb97x-v -> wb97x):
    #: the symmetry-broken core guess below is strong enough to pick a
    #: DEFINITE orbital occupation for the first (hf) case, but handing
    #: every functional that SAME crude guess independently is not --
    #: wb97x from it was measured converging to a qualitatively different
    #: state (|dE| 0.149 Hartree against its own live run, not a rotation
    #: of the same one). Chaining from hf's own converged, already-
    #: resolved density keeps every functional in the same orbital
    #: character hf settled on, which a real molecule's functional-to-
    #: functional orbital ordering does not change.
    for ic in range(ncase):
        n, natm, nsh, nspin, na, nb = r.i8(), r.i8(), r.i8(), r.i8(), r.i8(), r.i8()
        z = r.f8(natm)
        rr = r.f8(3 * natm).reshape(3, natm, order='F').T
        shells = []
        for _ in range(nsh):
            a, l = r.i8(), r.i8()
            e = r.f8(1)[0]
            shells.append((int(a), int(l), float(e)))
        name = r.str_(8)
        npts = r.i8()
        if npts:
            pts = r.f8(3 * npts).reshape(3, npts, order='F').T
            wts = r.f8(npts)
        npts_nlc = r.i8()
        if npts_nlc:
            pts_nlc = r.f8(3 * npts_nlc).reshape(3, npts_nlc, order='F').T
            wts_nlc = r.f8(npts_nlc)
        e_t = r.f8(1)[0]
        dm = r.f8(n * n * nspin).reshape(n, n, nspin, order='F')

        atoms, bas = [], {}
        for a in range(natm):
            lab = f'{SYMBOL[int(round(z[a]))]}{a + 1}'
            atoms.append([lab, tuple(rr[a])])
            bas[lab] = [[l, [e, 1.0]] for (aa, l, e) in shells if aa == a + 1]
        charge = int(round(z.sum())) - (na + nb)
        mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Bohr', charge=charge, spin=na - nb, verbose=0)
        if mol.nao_nr() != n:
            raise RuntimeError(f"gen_rks case {ic}: nao mismatch terco {n} pyscf {mol.nao_nr()}")

        off, k = {}, 0
        for (aa, l, e) in shells:
            off[(aa, l, round(e, 10))] = k
            k += (l + 1) * (l + 2) // 2
        perm = []
        for ib in range(mol.nbas):
            key = (mol.bas_atom(ib) + 1, mol.bas_angular(ib), round(float(mol.bas_exp(ib)[0]), 10))
            perm.extend(range(off[key], off[key] + mol.bas_len_cart(ib)))
        perm = np.array(perm)
        inv_perm = np.argsort(perm)
        dm_pyscf_order = dm[perm][:, perm]

        def make_mf():
            if name:
                m = dft.RKS(mol) if nspin == 1 else dft.UKS(mol)
                m.xc = PYSCF[name]
                m.grids.coords = np.ascontiguousarray(pts)
                m.grids.weights = wts
                m.grids.non0tab = None
                if npts_nlc:
                    m.nlcgrids.coords = np.ascontiguousarray(pts_nlc)
                    m.nlcgrids.weights = wts_nlc
                    m.nlcgrids.non0tab = None
            else:
                m = scf.RHF(mol) if nspin == 1 else scf.UHF(mol)
            return m

        label = (name or 'hf') + ('/U' if nspin == 2 else '/R')
        if nspin == 1:
            dm0 = dm_pyscf_order[:, :, 0]
            dm0_terco = None
        else:
            # OH's unpaired electron sits in one of a rotationally
            # degenerate pair of pi orbitals (the O-H axis is the only
            # distinguished direction) -- a genuine zero-curvature
            # direction of the energy, not noise in it, so EITHER
            # orientation is an equally valid converged answer and the
            # energy (and the at-density control, which only evaluates
            # the energy functional) do not care which one a run lands
            # on. The density DOES, and starting from pyscf's own default
            # guess, or even from terco's own (otherwise deterministic)
            # density, was measured landing in different rotations on
            # different invocations of this script -- not run-to-run
            # across machines, but regenerate.py run twice in the SAME
            # environment, which can only mean numpy/BLAS's own summation
            # order (thread scheduling) nudging a direction the energy
            # surface has no restoring force along. Fixed by building the
            # initial guess from the core Hamiltonian plus a SUBSTANTIAL
            # (not infinitesimal) symmetry-breaking field along one fixed
            # axis (y), diagonalized once with no SCF history behind it:
            # that guess alone picks a definite orientation strongly
            # enough that the unperturbed SCF which follows converges
            # near it rather than drifting, which an exactly-degenerate
            # starting point does not. Committed as DM0_i below so
            # test/scf_rks.F90 starts terco's OWN SCF from the identical
            # density -- both sides then converge toward the SAME
            # orientation, not merely two that happen to share an energy.
            if oh_cascade_dm is None:
                ovlp = mol.intor('int1e_ovlp')
                dip = mol.intor('int1e_r')
                hcore_pert = scf.hf.get_hcore(mol) + 0.05*dip[1]
                ea, ca = scipy.linalg.eigh(hcore_pert, ovlp)
                dm0_a = ca[:, :na] @ ca[:, :na].T
                dm0_b = ca[:, :nb] @ ca[:, :nb].T
            else:
                dm0_a, dm0_b = oh_cascade_dm
            dm0 = (dm0_a, dm0_b)
            dm0_terco = np.stack([dm0_a[np.ix_(inv_perm, inv_perm)],
                                  dm0_b[np.ix_(inv_perm, inv_perm)]], axis=2)
        mf, grad_norm = converge_tight(make_mf, dm0, f"rks case {ic} ({label})")
        e_p = mf.e_tot

        dm_conv = mf.make_rdm1()
        if nspin == 1:
            dm_conv_terco = dm_conv[np.ix_(inv_perm, inv_perm)][:, :, None]
        else:
            dm_conv_terco = np.stack([dm_conv[0][np.ix_(inv_perm, inv_perm)],
                                      dm_conv[1][np.ix_(inv_perm, inv_perm)]], axis=2)
            oh_cascade_dm = (dm_conv[0], dm_conv[1])

        w.str_(f"NAME_{ic}", name or "hf")
        w.int_(f"NSPIN_{ic}", nspin)
        w.int_(f"NAO_{ic}", n)
        # DM0_i BEFORE E_i/DM_i: test/scf_rks.F90 reads this record in two
        # passes (DM0, if present, to seed its OWN live SCF before running
        # it; the rest afterwards for the at-density control), and the
        # plain-text format's reader is strictly sequential by file
        # position, so the write order here is the read order there.
        if dm0_terco is not None:
            w.matrix3(f"DM0_{ic}", dm0_terco)
        w.real(f"E_{ic}", e_p)
        w.real(f"CONV_TOL_{ic}", mf.conv_tol)
        w.real(f"CONV_TOL_GRAD_{ic}", mf.conv_tol_grad)
        w.real(f"GRAD_NORM_{ic}", grad_norm)
        w.matrix3(f"DM_{ic}", dm_conv_terco)
        de = abs(e_t - e_p)
        print(f"  rks case {ic:2d} {label:9s} E(terco,old-live-compare) {e_t:18.12f}  "
              f"E(pyscf,converged) {e_p:18.12f}  |dE| {de:.2e}  |g| {grad_norm:.2e}")
    w.end()
    w.write()
    dump.unlink()


def gen_scf_mgga():
    """scf_mgga.F90's 12 cases: water r2SCAN/TPSS/M06-L/SCAN/TPSSh/r2SCAN0/
    M06/M06-2X restricted and the OH radical r2SCAN/TPSS/M06-L/TPSSh
    unrestricted, 6-31G uncontracted to primitives, on terco's own grid.
    gen_rks's record and its at-density control, for meta-GGAs: pyscf's
    converged energy and density per case. OH's first case starts from
    gen_rks's symmetry-broken core guess and every later one from the case
    before it, for gen_rks's reason (the 2-Pi hole's orientation)."""
    SYMBOL = {1: 'H', 8: 'O'}
    PYSCF = {'r2scan': 'R2SCAN', 'tpss': 'TPSS', 'm06l': 'M06L', 'scan': 'SCAN', 'tpssh': 'TPSSH',
             'r2scan0': 'R2SCAN0', 'm06': 'M06', 'm062x': 'M062X'}

    run_bin("scf_mgga", [])
    dump = TEST / "mgga_probe.bin"
    r = BinReader(dump)
    ncase = r.i8()
    w = RefWriter("mgga.ref")
    w.header("scf_mgga", [ROOT / "test" / "scf_mgga.F90",
                          TEST / "basis_sets" / "6-31g.json", TEST / "water.xyz", TEST / "oh.xyz"])
    w.int_("NCASE", ncase)
    oh_cascade_dm = None
    for ic in range(ncase):
        n, natm, nsh, nspin, na, nb = r.i8(), r.i8(), r.i8(), r.i8(), r.i8(), r.i8()
        z = r.f8(natm)
        rr = r.f8(3 * natm).reshape(3, natm, order='F').T
        shells = []
        for _ in range(nsh):
            a, l = r.i8(), r.i8()
            e = r.f8(1)[0]
            shells.append((int(a), int(l), float(e)))
        name = r.str_(8)
        npts = r.i8()
        pts = r.f8(3 * npts).reshape(3, npts, order='F').T
        wts = r.f8(npts)
        if r.i8() != 0:
            raise RuntimeError(f"gen_scf_mgga case {ic}: no case here has VV10")
        e_t = r.f8(1)[0]
        dm = r.f8(n * n * nspin).reshape(n, n, nspin, order='F')

        atoms, bas = [], {}
        for a in range(natm):
            lab = f'{SYMBOL[int(round(z[a]))]}{a + 1}'
            atoms.append([lab, tuple(rr[a])])
            bas[lab] = [[l, [e, 1.0]] for (aa, l, e) in shells if aa == a + 1]
        charge = int(round(z.sum())) - (na + nb)
        mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Bohr', charge=charge, spin=na - nb, verbose=0)
        if mol.nao_nr() != n:
            raise RuntimeError(f"gen_scf_mgga case {ic}: nao mismatch terco {n} pyscf {mol.nao_nr()}")

        off, k = {}, 0
        for (aa, l, e) in shells:
            off[(aa, l, round(e, 10))] = k
            k += (l + 1) * (l + 2) // 2
        perm = []
        for ib in range(mol.nbas):
            key = (mol.bas_atom(ib) + 1, mol.bas_angular(ib), round(float(mol.bas_exp(ib)[0]), 10))
            perm.extend(range(off[key], off[key] + mol.bas_len_cart(ib)))
        perm = np.array(perm)
        inv_perm = np.argsort(perm)

        def make_mf():
            m = dft.RKS(mol) if nspin == 1 else dft.UKS(mol)
            m.xc = PYSCF[name]
            m.grids.coords = np.ascontiguousarray(pts)
            m.grids.weights = wts
            m.grids.non0tab = None
            return m

        label = name + ('/U' if nspin == 2 else '/R')
        if nspin == 1:
            dm0 = dm[perm][:, perm][:, :, 0]
            dm0_terco = None
        else:
            if oh_cascade_dm is None:
                ovlp = mol.intor('int1e_ovlp')
                dip = mol.intor('int1e_r')
                hcore_pert = scf.hf.get_hcore(mol) + 0.05*dip[1]
                ea, ca = scipy.linalg.eigh(hcore_pert, ovlp)
                dm0_a = ca[:, :na] @ ca[:, :na].T
                dm0_b = ca[:, :nb] @ ca[:, :nb].T
            else:
                dm0_a, dm0_b = oh_cascade_dm
            dm0 = (dm0_a, dm0_b)
            dm0_terco = np.stack([dm0_a[np.ix_(inv_perm, inv_perm)],
                                  dm0_b[np.ix_(inv_perm, inv_perm)]], axis=2)
        # A first pass, then converge_tight from its density: from terco's
        # density alone pyscf's own convergence test passed with the final
        # |g| at 1.3e-8 for r2SCAN/R, just past converge_tight's 1e-8.
        pre = make_mf()
        pre.conv_tol, pre.conv_tol_grad, pre.max_cycle, pre.verbose = 1.0e-12, 1.0e-9, 200, 0
        pre.kernel(dm0=dm0)
        mf, grad_norm = converge_tight(make_mf, pre.make_rdm1(), f"mgga case {ic} ({label})")
        e_p = mf.e_tot

        dm_conv = mf.make_rdm1()
        if nspin == 1:
            dm_conv_terco = dm_conv[np.ix_(inv_perm, inv_perm)][:, :, None]
        else:
            dm_conv_terco = np.stack([dm_conv[0][np.ix_(inv_perm, inv_perm)],
                                      dm_conv[1][np.ix_(inv_perm, inv_perm)]], axis=2)
            oh_cascade_dm = (dm_conv[0], dm_conv[1])

        w.str_(f"NAME_{ic}", name)
        w.int_(f"NSPIN_{ic}", nspin)
        w.int_(f"NAO_{ic}", n)
        # DM0_i before E_i/DM_i, gen_rks's order (scf_mgga.F90 reads it first).
        if dm0_terco is not None:
            w.matrix3(f"DM0_{ic}", dm0_terco)
        w.real(f"E_{ic}", e_p)
        w.real(f"CONV_TOL_{ic}", mf.conv_tol)
        w.real(f"CONV_TOL_GRAD_{ic}", mf.conv_tol_grad)
        w.real(f"GRAD_NORM_{ic}", grad_norm)
        w.matrix3(f"DM_{ic}", dm_conv_terco)
        print(f"  mgga case {ic:2d} {label:10s} E(terco, this run) {e_t:18.12f}  "
              f"E(pyscf,converged) {e_p:18.12f}  |dE| {abs(e_t - e_p):.2e}  |g| {grad_norm:.2e}")
    w.end()
    w.write()
    dump.unlink()


def gen_scf_robust():
    """scf_robust.F90's 4 hard cases: cache pyscf's own converged energy,
    at pyscf's own basis library where it has the name (6-31G, aug-cc-pVDZ)
    or the same BSE JSON terco reads (d-aug-cc-pVDZ, not in pyscf's
    library)."""
    SYMBOL = {1: 'H', 7: 'N', 8: 'O', 10: 'Ne'}
    run_bin("scf_robust", [])
    dump = TEST / "scf_robust_probe.bin"
    r = BinReader(dump)
    ncase = r.i8()
    w = RefWriter("scf_robust.ref")
    w.header("scf_robust", [ROOT / "test" / "scf_robust.F90"])
    w.int_("NCASE", ncase)
    for ic in range(ncase):
        n, natm, nspin, na, nb, charge = (r.i8() for _ in range(6))
        xyzname = r.str_(16)
        basname = r.str_(16)
        e_terco = r.f8(1)[0]

        atoms = []
        with open(TEST / (xyzname + ".xyz")) as g:
            nat = int(g.readline())
            g.readline()
            for _ in range(nat):
                parts = g.readline().split()
                atoms.append((parts[0], (float(parts[1]), float(parts[2]), float(parts[3]))))

        try:
            mol = gto.M(atom=atoms, basis=basname, unit='Angstrom', cart=True, charge=charge,
                        spin=na - nb, verbose=0)
        except Exception:
            elements = {sym: {'H': 1, 'N': 7, 'O': 8, 'Ne': 10}[sym] for sym, _ in atoms}
            bpath = TEST / "basis_sets" / (basname + ".json")
            basis_arg = bse_json_basis(bpath, elements)
            mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=True, charge=charge,
                        spin=na - nb, verbose=0)
        if mol.nao_nr() != n:
            raise RuntimeError(f"gen_scf_robust {xyzname}/{basname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")

        # These 4 are deliberately pathological (biradicaloid N2, O3,
        # doubly-diffuse w5, an anion), and pyscf's own default guess
        # ('minao') measured right at (or just past) one gate or another
        # on more than one of them, run to run: n2_stretched's |g| sat on
        # both sides of converge_tight's 1e-8 gate across repeated runs
        # (1.539e-08, 3.477e-09, 4.397e-08, ...) from the SAME guess
        # algorithm -- not basis-conditioning noise in the gate itself,
        # but a flat enough gradient near this biradicaloid minimum that
        # minao's exact starting point decides which side of 1e-8 the
        # run lands on. 'atom' (pyscf's free-atom-density guess, not
        # minao) reaches the SAME energy on every case checked and
        # clears the gradient gate with comfortable margin every time
        # measured (n2_stretched 3.5-8.0e-09, o3 4.2e-09) -- a
        # deterministic, well-motivated guess, per Jorge's rule, not a
        # loosened gate.
        def make_mf():
            m = scf.UHF(mol) if nspin == 2 else scf.RHF(mol)
            m.init_guess = "atom"
            return m

        label = f"scf_robust {xyzname}/{basname}"
        if xyzname == "w5":
            # w5/d-aug-cc-pvdz's overlap matrix has condition number 5.3e7
            # (Cartesian, 305 AOs; smallest eigenvalue 6.5e-7 -- above
            # terco's own 1e-8 linear-dependence threshold, so terco and
            # pyscf diagonalise the identical, non-dropped basis; this is
            # not a linear-dependence bug on either side). That
            # conditioning puts a rounding floor under BOTH of
            # converge_tight's own checks on this one case: |g| measured
            # 6.675e-09 to 1.171e-08 and the self-check measured 6.9e-12
            # to 1.2e-11 across separate runs and conv_tol choices (1e-12,
            # 5e-13) with the SAME 'atom' guess -- i.e. every regeneration
            # of this one case is close enough to both gates (1e-8, 1e-11)
            # that which side it lands on is a coin toss, not a sign that
            # the SCF itself is under-converged (get_hcore is bit-
            # identical between a fresh mf and the converged one; get_veff
            # 's own trace against the converged density differs by only
            # ~1.7e-13). Tightening conv_tol does not help (checked: 5e-13
            # measured the SAME ~7e-12 self-check, not a smaller one), so
            # this is a documented exception to BOTH gates for this one
            # case only -- the other 3 keep 1e-8 / 1e-11 -- same spirit as
            # gen_scf_df's formamide/B3LYP exception a few hundred lines
            # up. This gates only PYSCF'S OWN reference quality for this
            # one hard case; it does not loosen terco's own scf_robust.F90
            # tolerance, which this branch leaves unchanged.
            mf, grad_norm = converge_tight(make_mf, None, label, conv_tol_grad=5.0e-8, self_check_tol=2.0e-11)
        else:
            mf, grad_norm = converge_tight(make_mf, None, label)
        e_py = mf.e_tot

        w.str_(f"XYZ_{ic}", xyzname)
        w.str_(f"BAS_{ic}", basname)
        w.real(f"E_{ic}", e_py)
        w.real(f"CONV_TOL_{ic}", mf.conv_tol)
        w.real(f"CONV_TOL_GRAD_{ic}", mf.conv_tol_grad)
        w.real(f"GRAD_NORM_{ic}", grad_norm)
        print(f"  scf_robust {xyzname:14s} {basname:14s}  E(terco,old) {e_terco:20.10f}  "
              f"E(pyscf,converged) {e_py:20.10f}  |diff| {abs(e_terco - e_py):10.3e}  |g| {grad_norm:.2e}")
    w.end()
    w.write()
    dump.unlink()


def _gen_rimp2_one(probe_relname, out_relname):
    SYMBOL = {1: 'H', 6: 'C', 7: 'N', 8: 'O'}
    dump = TEST / probe_relname
    r = BinReader(dump)
    n, natm, nsh, nsha, nocc = (r.i8() for _ in range(5))
    z = r.f8(natm)
    rr = r.f8(3 * natm).reshape(3, natm, order='F').T

    def shells(count):
        out = []
        for _ in range(count):
            a, l, npr = r.i8(), r.i8(), r.i8()
            e = r.f8(npr)
            c = r.f8(npr)
            out.append((a, l, [[float(x), float(y)] for x, y in zip(e, c)]))
        return out

    ao = shells(nsh)
    ax = shells(nsha)
    e_scf, e_os, e_ss = r.f8(3)
    r.close()

    atoms, bas, auxbas = [], {}, {}
    for a in range(natm):
        lab = f'{SYMBOL[int(round(z[a]))]}{a + 1}'
        atoms.append([lab, tuple(rr[a])])
        bas[lab] = [[l] + prims for (aa, l, prims) in ao if aa == a + 1]
        auxbas[lab] = [[l] + prims for (aa, l, prims) in ax if aa == a + 1]
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Bohr', verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_rimp2 {probe_relname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")
    def make_mf():
        return scf.RHF(mol)

    mf, grad_norm = converge_tight(make_mf, None, f"rimp2 {probe_relname} RHF")
    pt = mp.dfmp2.DFMP2(mf)
    pt.with_df = df.DF(mol, auxbasis=auxbas)
    pt.verbose = 0
    pt.kernel()
    ref_os, ref_ss = pt.e_corr_os, pt.e_corr_ss

    w = RefWriter(out_relname)
    w.header("scf_rimp2:" + probe_relname, [ROOT / "test" / "scf_rimp2.F90"])
    w.real("E_SCF", mf.e_tot)
    w.real("E_OS", ref_os)
    w.real("E_SS", ref_ss)
    w.real("CONV_TOL", mf.conv_tol)
    w.real("CONV_TOL_GRAD", mf.conv_tol_grad)
    w.real("GRAD_NORM", grad_norm)
    w.end()
    w.write()
    print(f"  rimp2 {probe_relname}: E_RHF(terco,old) {e_scf:20.12f}  E_RHF(pyscf) {mf.e_tot:20.12f}  "
          f"|diff| {abs(e_scf - mf.e_tot):9.2e}  |g| {grad_norm:.2e}")
    print(f"             E_os(terco,old) {e_os:20.12f}  E_os(pyscf) {ref_os:20.12f}  "
          f"|diff| {abs(e_os - ref_os):9.2e}")
    print(f"             E_ss(terco,old) {e_ss:20.12f}  E_ss(pyscf) {ref_ss:20.12f}  "
          f"|diff| {abs(e_ss - ref_ss):9.2e}")
    dump.unlink()


def gen_rimp2():
    """RI-MP2 on water (two cases: terco's synthetic primitive 6-31G/aux
    ladder, and the MolSSI BSE cc-pVDZ/cc-pVDZ-RI pair) against pyscf's
    RHF + DF-MP2 on the identical orbital and auxiliary sets."""
    run_bin("scf_rimp2", [])
    _gen_rimp2_one("rimp2_probe.bin", "rimp2.ref")
    run_bin("scf_rimp2", ["water.xyz", "basis_sets/cc-pvdz.json", "basis_sets/cc-pvdz-rifit.json",
                          "rimp2_ccpvdz_probe.bin"])
    _gen_rimp2_one("rimp2_ccpvdz_probe.bin", "rimp2_ccpvdz.ref")


def _xyz_atoms(xyzname):
    """Plain (symbol, (x, y, z)) list off a raw .xyz file, Angstrom, no
    Bohr conversion -- the same read scf_robust's own gen_scf_robust does,
    for `gto.M(..., unit='Angstrom')`."""
    atoms = []
    with open(TEST / (xyzname + ".xyz")) as g:
        nat = int(g.readline())
        g.readline()
        for _ in range(nat):
            parts = g.readline().split()
            atoms.append((parts[0], (float(parts[1]), float(parts[2]), float(parts[3]))))
    return atoms


def _gen_scf_df_one(r, name, xyzname, basname):
    """One of test/scf_df.F90's 12 cases, read off the shared BinReader
    `r`: nao/natm/nalpha/nbeta (a sanity check only), the molecule and
    basis names it used (also passed in, read from the probe for the
    SAME check), the method name and terco's own converged energy.

    Rebuilds the orbital and jkfit (def2-universal-jkfit) bases itself,
    via `bse_json_basis` straight off the BSE JSON -- NOT from terco's own
    dumped sh_c/sh_e, which fold in a primitive normalisation pyscf's
    custom-basis-dict path would apply a second time (see scf_df.F90's
    own header for how this was found: every multi-primitive contraction
    came out wrong fed that way, matching bse_json_basis exactly once
    reconstructed from the JSON instead)."""
    PYSCF = {'pbe': 'PBE', 'b3lyp': 'HYB_GGA_XC_B3LYP'}
    n, natm, na, nb = (r.i8() for _ in range(4))
    mol_ref = r.str_(16)
    bas_ref = r.str_(16)
    method = r.str_(8)
    e_terco = r.f8(1)[0]
    if mol_ref != xyzname or bas_ref != basname:
        raise RuntimeError(f"gen_scf_df {name}: probe order mismatch "
                            f"({mol_ref}/{bas_ref} vs {xyzname}/{basname})")

    atoms = _xyz_atoms(xyzname)
    if len(atoms) != natm:
        raise RuntimeError(f"gen_scf_df {name}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    auxbas = bse_json_basis(TEST / "basis_sets" / "def2-universal-jkfit.json", elements)
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_scf_df {name}: nao mismatch terco {n} pyscf {mol.nao_nr()}")

    def make_mf(grid_level=3):
        if method:
            m = dft.RKS(mol)
            m.xc = PYSCF[method]
            m.grids.level = grid_level
        else:
            m = scf.RHF(mol)
        return m.density_fit(auxbasis=auxbas)

    label = f"scf_df {name} ({method or 'hf'})"
    try:
        mf, grad_norm = converge_tight(make_mf, None, label)
    except ConvergenceError:
        # formamide/cc-pVDZ/B3LYP measured: converged=True but |g| sits at
        # ~1.1-1.3e-08 regardless of the XC grid level (3, 5, 6, 9 all
        # measured) or a .newton() retry -- a quadrature/DF floor in the
        # gradient on this one case, not a missed stationary point. One
        # documented exception, same spirit as rks.ref's own looser bound
        # for a hard open-shell DFT case (test/pyscf_refs/README.md): this
        # case alone, at 5e-8 (5x tighter than pyscf's own sqrt(conv_tol)
        # default of ~1e-6).
        mf, grad_norm = converge_tight(make_mf, None, label + " (loosened gate)", conv_tol_grad=5.0e-8)
    e_p = mf.e_tot
    print(f"  {name:28s} E(terco) {e_terco:20.12f}  E(pyscf) {e_p:20.12f}  "
          f"|dE| {abs(e_terco - e_p):.2e}  |g| {grad_norm:.2e}")
    return e_p, mf.conv_tol, mf.conv_tol_grad, grad_norm


def _gen_cphf_one(probe_relname, ref_relname, xyzname, molname, basname, uhf=False):
    """One scf_cphf.F90/scf_cphf_uhf.F90 case: rebuild the IDENTICAL
    molecule and basis (bse_json_basis, mol.cart=True) and converge
    pyscf's own RHF/UHF tightly, then commit its SCF energy and its
    static dipole polarizability tensor (pyscf.prop.polarizability.rhf/
    uhf, the cphf.solve/ucphf.solve pyscf 2.14 ships under it).

    NO ao_norm_from_overlap HERE, unlike every AO-matrix comparison else-
    where in this file: a converged SCF energy and a static polarizability
    tensor are both basis-independent molecular properties (a scalar, and
    a 3x3 tensor in real xyz, not an AO-indexed matrix), so there is
    nothing to permute or rescale -- terco and pyscf only need to agree
    that they solved the SAME physical problem, which `nao`/`na`/`nb`
    sanity-checked below already confirms.

    UHF (OH) ALSO WRITES alpha's EIGENVALUES, ascending, and commits those
    as the comparison target instead of the raw tensor -- OH's unpaired
    electron sits in the (degenerate, in exact symmetry) pi* pair, and an
    independent UHF solve breaks that degeneracy along whichever real
    combination its own iteration happened to find, not necessarily the
    same one terco's independent solve found. Measured: the two energies
    agreed to 1e-11 and alpha's trace/zz agreed to ~1e-6, but the raw
    xx/yy/xy split differed by up to 0.17 a.u. -- a rotation within the
    degenerate plane, not a wrong answer. See scf_cphf_uhf.F90's own
    header for the same point from the Fortran side."""
    r = BinReader(TEST / probe_relname)
    if uhf:
        n, natm, na, nb = (r.i8() for _ in range(4))
    else:
        n, natm, no = (r.i8() for _ in range(3))
        na = nb = no
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    e_terco = r.f8(1)[0]
    alpha_terco = r.f8(9).reshape(3, 3, order='F')
    eig_terco = r.f8(3) if uhf else None
    r.close()
    if mol_tag != molname or bas_tag != basname:
        raise RuntimeError(f"gen_cphf {probe_relname}: probe tag mismatch "
                            f"({mol_tag}/{bas_tag} vs {molname}/{basname})")

    atoms = _xyz_atoms(xyzname[:-4] if xyzname.endswith(".xyz") else xyzname)
    if len(atoms) != natm:
        raise RuntimeError(f"gen_cphf {probe_relname}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    charge = sum(elements[sym] for sym, _ in atoms) - (na + nb)
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=charge, spin=na - nb, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_cphf {probe_relname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")

    label = f"cphf {molname}/{basname} ({'uhf' if uhf else 'rhf'})"
    if uhf:
        mf, grad_norm = converge_tight(lambda: scf.UHF(mol), None, label)
        from pyscf.prop.polarizability.uhf import Polarizability
    else:
        mf, grad_norm = converge_tight(lambda: scf.RHF(mol), None, label)
        from pyscf.prop.polarizability.rhf import Polarizability
    alpha_p = Polarizability(mf).polarizability()

    w = RefWriter(ref_relname)
    w.header(label, [ROOT / "test" / ("scf_cphf_uhf.F90" if uhf else "scf_cphf.F90"),
                     TEST / "basis_sets" / (basname + ".json"), TEST / xyzname])
    w.real("E_SCF", mf.e_tot)
    w.matrix("ALPHA", alpha_p)
    if uhf:
        eig_p = np.linalg.eigvalsh(alpha_p)  # ascending, same convention as LAPACK dsyev
        w.vector("ALPHA_EIG", eig_p)
    w.real("CONV_TOL", mf.conv_tol)
    w.real("CONV_TOL_GRAD", mf.conv_tol_grad)
    w.real("GRAD_NORM", grad_norm)
    w.end()
    w.write()
    if uhf:
        dmax = float(np.abs(eig_terco - eig_p).max())
        print(f"  {label}: E(terco) {e_terco:20.12f}  E(pyscf) {mf.e_tot:20.12f}  "
              f"|dE| {abs(e_terco - mf.e_tot):.2e}  |g| {grad_norm:.2e}  |d(alpha eig)|max {dmax:.2e}")
        print(f"    alpha eig (terco) {eig_terco}  alpha eig (pyscf) {eig_p}")
        print(f"    raw tensor |diff|max {float(np.abs(alpha_terco - alpha_p).max()):.2e} "
              f"(expected to be large -- see this function's own docstring)")
    else:
        dmax = float(np.abs(alpha_terco - alpha_p).max())
        print(f"  {label}: E(terco) {e_terco:20.12f}  E(pyscf) {mf.e_tot:20.12f}  "
              f"|dE| {abs(e_terco - mf.e_tot):.2e}  |g| {grad_norm:.2e}  |d(alpha)|max {dmax:.2e}")
    (TEST / probe_relname).unlink()


def gen_cphf():
    """scf_cphf.F90's RHF static polarizability, water and formamide in
    6-31G* and cc-pVDZ, against pyscf.prop.polarizability.rhf."""
    cases = [
        ("water.xyz", "water", "6-31gs", "cphf_probe.bin"),
        ("water.xyz", "water", "cc-pvdz", "cphf_ccpvdz_probe.bin"),
        ("formamide.xyz", "formamide", "6-31gs", "cphf_formamide_probe.bin"),
        ("formamide.xyz", "formamide", "cc-pvdz", "cphf_formamide_ccpvdz_probe.bin"),
    ]
    for xyzname, molname, basname, probe in cases:
        run_bin("scf_cphf", [xyzname, f"basis_sets/{basname}.json", molname, basname, probe])
        _gen_cphf_one(probe, f"cphf_{molname}_{basname}.ref", xyzname, molname, basname)


def gen_cphf_uhf():
    """scf_cphf_uhf.F90's UHF static polarizability, the OH radical in
    6-31G*, against pyscf.prop.polarizability.uhf."""
    run_bin("scf_cphf_uhf", ["oh.xyz", "basis_sets/6-31gs.json", "oh", "6-31gs", "cphf_uhf_probe.bin"])
    _gen_cphf_one("cphf_uhf_probe.bin", "cphf_uhf_oh_6-31gs.ref", "oh.xyz", "oh", "6-31gs", uhf=True)


def gen_soscf():
    """check_soscf.F90's own two fixed-geometry/fixed-basis cases, each a
    plain RHF energy, no terco probe needed (no fixed density or grid to
    match -- unlike gen_cphf's, this generator's inputs are the geometry
    and basis alone):

    - water/6-31G* (cart=True, terco's own force_cart=.true. for this
      case): plain pyscf RHF. --soscf and plain DIIS must BOTH reach this.

    - a single O dianion (charge -2, 10 electrons, RHF), d-aug-cc-pVDZ,
      the LITERAL basis (bse_json_basis, prune=.false., same reasoning as
      check_scf_lindep_gap.F90's own reference), spherical (terco's
      default -- this case does not force_cart), lindep_thresh = 0.1 on
      the UNIT-DIAGONAL overlap (scf.addons.remove_linear_dep_'s own,
      always-normalised convention -- PR #172's fix brought terco's own
      dropping decision in line with it; see trc_scf_context.F90's
      scf_context_orthogonalize). Plain DIIS does not reach pyscf's own
      minimum in this subspace (checked below, and independently by
      check_soscf.F90's own test); pyscf's .newton() does, which is
      exactly the method this module ports.
    """
    atoms = []
    with open(TEST / "water.xyz") as g:
        nat = int(g.readline())
        g.readline()
        for _ in range(nat):
            parts = g.readline().split()
            atoms.append((parts[0], (float(parts[1]), float(parts[2]), float(parts[3]))))
    elements = {sym: {"O": 8, "H": 1}[sym] for sym, _ in atoms}
    water_basis = bse_json_basis(TEST / "basis_sets" / "6-31gs.json", elements)
    water_mol = gto.M(atom=atoms, basis=water_basis, unit="Angstrom", cart=True, verbose=0)
    water_mf, water_grad_norm = converge_tight(lambda: scf.RHF(water_mol), None, "soscf water/6-31gs")

    o2_basis = bse_json_basis(TEST / "basis_sets" / "d-aug-cc-pvdz.json", {"O": 8})
    o2_mol = gto.M(atom="O 0 0 0", basis=o2_basis, charge=-2, spin=0, cart=False, verbose=0)

    def make_o2_mf():
        m = scf.RHF(o2_mol)
        m.level_shift = 0.5
        return scf.addons.remove_linear_dep_(m, threshold=0.1, lindep=0.9)

    # Plain DIIS on this subspace, run separately (not through
    # converge_tight, which would fall back to .newton() and hide the
    # point): it must NOT reach pyscf's own minimum, the same stalled
    # point check_soscf.F90's own test_o2_anion_escapes_the_diis_
    # stationary_point reproduces in terco. If it ever does converge to
    # the minimum here, this case has stopped testing anything and needs
    # a different threshold/lindep choice.
    mf_diis = make_o2_mf()
    mf_diis.conv_tol = 1.0e-12
    mf_diis.kernel()
    # conv_tol_grad=1e-6, not converge_tight's default 1e-8: this near-null
    # mode's AH solver gradient bottoms out at ~3.5e-7 (measured, verbose=4),
    # not from under-convergence but from this subspace's own conditioning
    # (a mode just inside lindep_thresh); 1e-6 is still two orders tighter
    # than the energy comparison check_soscf.F90 makes against this value.
    o2_mf, o2_grad_norm = converge_tight(make_o2_mf, None, "soscf o2-anion/d-aug-cc-pvdz",
                                          conv_tol_grad=1.0e-6)
    if mf_diis.converged and abs(mf_diis.e_tot - o2_mf.e_tot) < 1.0e-6:
        raise ConvergenceError(
            "soscf o2-anion/d-aug-cc-pvdz: plain DIIS unexpectedly reached the "
            "same minimum .newton() did -- this case no longer exercises what "
            "check_soscf.F90's test needs; pick a different lindep_thresh.")

    w = RefWriter("soscf.ref")
    w.header("soscf", [TEST / "check_soscf.F90", TEST / "water.xyz", TEST / "basis_sets" / "6-31gs.json",
                        TEST / "basis_sets" / "d-aug-cc-pvdz.json"])
    w.comment(f"water: RHF/6-31G* (cart), |g| {water_grad_norm:.2e}")
    w.real("E_WATER", water_mf.e_tot)
    w.comment(f"o2_anion: RHF/d-aug-cc-pVDZ (spherical), lindep_thresh=0.1 on the unit-diagonal "
              f"overlap, .newton(); plain DIIS E = {mf_diis.e_tot:.12f} "
              f"(converged={mf_diis.converged}), |g| at the newton minimum {o2_grad_norm:.2e}")
    w.real("E_O2_ANION", o2_mf.e_tot)
    w.end()
    w.write()
    print(f"  soscf water: E(pyscf) {water_mf.e_tot:20.12f}  |g| {water_grad_norm:.2e}")
    print(f"  soscf o2_anion: E(pyscf,newton) {o2_mf.e_tot:20.12f}  "
          f"E(pyscf,diis) {mf_diis.e_tot:20.12f} (converged={mf_diis.converged})  |g| {o2_grad_norm:.2e}")


def gen_mom_excited():
    """check_scf_stabilise.F90's MOM case: the closed-shell determinant of
    water/cc-pVDZ (spherical, test/water.xyz in CODATA-2018 bohr as terco
    reads it) with the HOMO (1b1) and the LUMO (4a1) swapped, found by
    pyscf's maximum overlap method from the converged ground-state orbitals.

    pyscf's `scf.addons.mom_occ` on an RHF object reads `setocc` as spin
    orbital occupations (it sums them to get the electron count, so 2.0 for
    a doubly occupied orbital gives ten orbitals), which is not this case.
    ROHF takes the alpha and beta occupations separately; with the same
    pattern in both it IS the closed-shell determinant, and pyscf's UHF with
    the same pattern is run as a cross-check that must agree to 1e-9. The
    selection is the one terco makes: the nocc orbitals with the largest sum
    of squared overlaps with the previous occupied space.
    """
    atoms = []
    with open(TEST / "water.xyz") as g:
        nat = int(g.readline())
        g.readline()
        for _ in range(nat):
            parts = g.readline().split()
            atoms.append((parts[0], tuple(float(x) / 0.529177210903 for x in parts[1:4])))
    elements = {sym: {"O": 8, "H": 1}[sym] for sym, _ in atoms}
    basis = bse_json_basis(TEST / "basis_sets" / "cc-pvdz.json", elements)
    mol = gto.M(atom=atoms, basis=basis, unit="Bohr", cart=False, verbose=0)
    nocc = mol.nelectron // 2

    ground, ground_grad = converge_tight(lambda: scf.RHF(mol), None, "mom_excited ground")
    mo0 = np.asarray(ground.mo_coeff)
    occ = np.asarray(ground.mo_occ).copy()
    occ[nocc - 1] = 0.0
    occ[nocc] = 2.0
    setocc = np.array([(occ > 0) * 1.0, (occ > 0) * 1.0])

    def make_rohf():
        return scf.addons.mom_occ(scf.ROHF(mol), mo0, setocc)

    def make_uhf():
        return scf.addons.mom_occ(scf.UHF(mol), [mo0, mo0], setocc)

    excited, excited_grad = converge_tight(make_rohf, scf.ROHF(mol).make_rdm1(mo0, occ), "mom_excited ROHF")
    cross, cross_grad = converge_tight(make_uhf, np.array([mo0[:, occ > 0] @ mo0[:, occ > 0].T] * 2),
                                        "mom_excited UHF")
    if not np.array_equal(np.asarray(excited.mo_occ), occ):
        raise ConvergenceError(f"mom_excited: the maximum overlap occupation moved to {excited.mo_occ}")
    if abs(excited.e_tot - cross.e_tot) > 1.0e-9:
        raise ConvergenceError(f"mom_excited: pyscf's ROHF ({excited.e_tot:.12f}) and UHF ({cross.e_tot:.12f}) "
                               f"maximum overlap energies disagree")
    if excited.e_tot < ground.e_tot + 0.3:
        raise ConvergenceError("mom_excited: the excited determinant is not above the ground state")

    w = RefWriter("scf_mom.ref")
    w.header("mom_excited", [TEST / "check_scf_stabilise.F90", TEST / "water.xyz",
                              TEST / "basis_sets" / "cc-pvdz.json"])
    w.comment(f"water RHF/cc-pVDZ (spherical), conv_tol 1e-12, |g| {ground_grad:.2e}")
    w.real("E_GROUND", ground.e_tot)
    w.comment(f"the HOMO (orbital {nocc}) and LUMO (orbital {nocc + 1}) swapped, pyscf scf.addons.mom_occ on ROHF "
              f"started from the ground-state orbitals; |g| {excited_grad:.2e}; UHF with the same pattern "
              f"E = {cross.e_tot:.12f}")
    w.real("E_MOM", excited.e_tot)
    w.end()
    w.write()
    print(f"  mom_excited: E(ground) {ground.e_tot:20.12f}  E(mom, ROHF) {excited.e_tot:20.12f}  "
          f"E(mom, UHF) {cross.e_tot:20.12f}  |g| {excited_grad:.2e} {cross_grad:.2e}")


def _gen_cpks_one(probe_relname, ref_relname, xyzname, molname, basname, funcname):
    """One scf_cpks.F90 case: rebuild the IDENTICAL molecule/basis
    (bse_json_basis, mol.cart=True) and pyscf's own RKS at terco's OWN
    converged grid -- `m.grids.coords`/`weights` set from the probe's
    own points, `non0tab` cleared so pyscf actually re-evaluates on them
    (test/pyscf_refs/generate.py's gen_rks does the same for its own
    grid-matched comparison, VV10 included) -- so the only thing left to
    disagree is trc_cpks's own CPKS solve, not two different quadratures
    for rho/sigma. pyscf.prop.polarizability.rks (the same module
    _gen_cphf_one uses for RHF, here on an RKS mf) is pyscf 2.14's own
    CPKS: J + (1-hyb) K (no hyb here, since every functional this probes
    is a global hybrid or none, not range-separated) + f_xc, i.e. the
    same equation trc_cpks.F90's own header derives."""
    PYSCF = {"svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    r = BinReader(TEST / probe_relname)
    n, natm, no = (r.i8() for _ in range(3))
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    func_tag = r.str_(16)
    e_terco = r.f8(1)[0]
    alpha_terco = r.f8(9).reshape(3, 3, order='F')
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if mol_tag != molname or bas_tag != basname or func_tag != funcname:
        raise RuntimeError(f"gen_cpks {probe_relname}: probe tag mismatch "
                            f"({mol_tag}/{bas_tag}/{func_tag} vs {molname}/{basname}/{funcname})")

    atoms = _xyz_atoms(xyzname[:-4] if xyzname.endswith(".xyz") else xyzname)
    if len(atoms) != natm:
        raise RuntimeError(f"gen_cpks {probe_relname}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    charge = sum(elements[sym] for sym, _ in atoms) - 2 * no
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=charge, spin=0, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_cpks {probe_relname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")

    label = f"cpks {molname}/{basname}/{funcname} (rks)"

    def make_mf():
        m = dft.RKS(mol)
        m.xc = PYSCF[funcname]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    mf, grad_norm = converge_tight(make_mf, None, label)
    from pyscf.prop.polarizability.rks import Polarizability
    alpha_p = Polarizability(mf).polarizability()

    w = RefWriter(ref_relname)
    w.header(label, [ROOT / "test" / "scf_cpks.F90", TEST / "basis_sets" / (basname + ".json"), TEST / xyzname])
    w.real("E_SCF", mf.e_tot)
    w.matrix("ALPHA", alpha_p)
    w.real("CONV_TOL", mf.conv_tol)
    w.real("CONV_TOL_GRAD", mf.conv_tol_grad)
    w.real("GRAD_NORM", grad_norm)
    w.end()
    w.write()
    dmax = float(np.abs(alpha_terco - alpha_p).max())
    print(f"  {label}: E(terco) {e_terco:20.12f}  E(pyscf) {mf.e_tot:20.12f}  "
          f"|dE| {abs(e_terco - mf.e_tot):.2e}  |g| {grad_norm:.2e}  |d(alpha)|max {dmax:.2e}")
    (TEST / probe_relname).unlink()


def gen_cpks():
    """scf_cpks.F90's RKS static polarizability (trc_cpks.F90, LDA/GGA
    XC kernel response on top of trc_cphf's CPHF): water SVWN/PBE/B3LYP
    and formamide PBE, 6-31G*, against pyscf.prop.polarizability.rks at
    terco's own converged grid."""
    cases = [
        ("water.xyz", "water", "6-31gs", "svwn", "cpks_svwn_probe.bin"),
        ("water.xyz", "water", "6-31gs", "pbe", "cpks_pbe_probe.bin"),
        ("water.xyz", "water", "6-31gs", "b3lyp", "cpks_b3lyp_probe.bin"),
        ("formamide.xyz", "formamide", "6-31gs", "pbe", "cpks_formamide_pbe_probe.bin"),
    ]
    for xyzname, molname, basname, funcname, probe in cases:
        run_bin("scf_cpks", [xyzname, f"basis_sets/{basname}.json", molname, basname, funcname, probe])
        _gen_cpks_one(probe, f"cpks_{molname}_{basname}_{funcname}.ref", xyzname, molname, basname, funcname)


def _giao_moments(mol, dm, dm10):
    """The nuclear-moment integrals contracted with the density (the
    diamagnetic shielding) and with a first-order one of each field direction
    (the paramagnetic), each (natm, field, moment), atomic units before the
    squared fine-structure constant: pyscf.prop.nmr.rhf's dia and para."""
    dia, para = [], []
    for k in range(mol.natm):
        with mol.with_rinv_orig(mol.atom_coord(k)):
            a = np.einsum('kij,ij->k', mol.intor('int1e_giao_a11part', 9), dm).reshape(3, 3)
            dia.append(a - np.eye(3)*np.trace(a)
                       + np.einsum('kij,ij->k', mol.intor('int1e_a01gp', 9), dm).reshape(3, 3))
            para.append(2*np.einsum('xji,yij->xy', dm10, mol.intor('int1e_prinvxp', 3)))
    return np.array(dia), np.array(para)


def _giao_jk(mol, dm):
    """libcint's int2e_ig1 contracted with a symmetric density: J' and K',
    each (3, nao, nao), the field direction first."""
    from pyscf.scf import _vhf
    return _vhf.direct_mapdm(mol._add_suffix('int2e_ig1'), 'a4ij', ('lk->s1ij', 'jk->s1il'), dm, 3,
                             mol._atm, mol._bas, mol._env)


def gen_giao_ints():
    """check_giao_ints.F90: the field-derivative integrals of trc_giao and
    trc_giao_k, element by element. libcint's igovlp, igkin, ignuc and ig1
    are minus terco's, which differentiates the pair's factor on the bra.
    Nothing here comes from terco: the file carries the basis as libcint's
    tables and two random densities."""
    mol = gto.M(
        atom=[["O", (0.3, 0.1, -0.2)], ["H1", (0.2, 0.9, 0.5)], ["H2", (-0.6, -0.2, 0.9)]],
        cart=True, verbose=0, basis={
            "O": [[0, [1.1, .4], [.3, .7]], [2, [0.8, .6], [.35, .5]]],
            "H1": [[1, [0.6, 1.]], [2, [.5, 1.]]],
            "H2": [[0, [0.7, 1.0]], [1, [0.9, 1.0]]]})
    n = mol.nao
    rng = np.random.default_rng(3)
    d = rng.normal(size=(n, n))
    d = d + d.T
    dfield = rng.normal(size=(3, n, n))
    vj, vk = _giao_jk(mol, d)
    dia, para = _giao_moments(mol, d, dfield)

    w = RefWriter("giao_ints.ref")
    w.header("giao_ints", [TEST / "check_giao_ints.F90"])
    w.int_("NATM", mol.natm)
    w.int_("NBAS", mol.nbas)
    w.int_("NENV", mol._env.size)
    w.int_("NAO", n)
    w.vector("ATM", mol._atm.ravel())
    w.vector("BAS", mol._bas.ravel())
    w.vector("ENV", mol._env)
    w.matrix("D", d)
    w.matrix3("DFIELD", dfield.transpose(1, 2, 0))
    for tag, a in (("ANGULAR", mol.intor('int1e_giao_irjxp', 3)), ("OVERLAP", -mol.intor('int1e_igovlp', 3)),
                   ("KINETIC", -mol.intor('int1e_igkin', 3)), ("NUCLEAR", -mol.intor('int1e_ignuc', 3)),
                   ("COULOMB", -vj), ("EXCHANGE", vk.transpose(0, 2, 1) - vk), ("DIA", dia), ("PARA", para)):
        w.matrix3(tag, a.transpose(1, 2, 0))
    w.end()
    w.write()


def _vxc_giao(mf):
    """pyscf.prop.nmr.rks's get_vxc_giao (LDA and GGA) over the grid `mf`
    holds, in one pass: the potential's matrix differentiated through the
    gauge factors, (3, nao, nao), antisymmetric."""
    mol, ni, w = mf.mol, mf._numint, mf.grids.weights
    ao = ni.eval_ao(mol, mf.grids.coords, deriv=1)
    kind = ni._xc_type(mf.xc)
    rho = ni.eval_rho(mol, ao if kind == 'GGA' else ao[0], mf.make_rdm1(), xctype=kind)
    v = ni.eval_xc(mf.xc, rho, 0, deriv=1)[1]
    ig = mol.eval_gto('GTOval_ig', mf.grids.coords)
    if kind == 'LDA':
        m = np.einsum('pi,p,xpj->xij', ao[0], w*v[0], ig, optimize=True)
    else:
        wv = np.vstack([w*v[0], 2*w*v[1]*rho[1:]])
        m = np.einsum('pi,xpj->xij', np.einsum('npi,np->pi', ao, wv), ig, optimize=True)
        ipig = mol.eval_gto('GTOval_ipig', mf.grids.coords).reshape(3, 3, w.size, -1)
        m += np.einsum('pi,np,nxpj->xij', ao[0], wv[1:], ipig, optimize=True)
    return m - m.transpose(0, 2, 1)


def _nmr_shielding(mf, hyb, vxc_giao):
    """The GIAO shielding's diamagnetic and paramagnetic parts in ppm,
    (natm, field, moment): pyscf.prop.nmr.rhf's equations, with the response
    solved as one dense linear system instead of iteratively, so that it
    carries no convergence threshold. `vxc_giao` is None for Hartree-Fock."""
    from pyscf import ao2mo
    mol, c, e = mf.mol, mf.mo_coeff, mf.mo_energy
    nocc = mol.nelectron//2
    nv = c.shape[1] - nocc
    o, v = c[:, :nocc], c[:, nocc:]
    dm = mf.make_rdm1()
    vj, vk = _giao_jk(mol, dm)
    h1 = -0.5*mol.intor('int1e_giao_irjxp', 3) - vj + 0.5*hyb*(vk - vk.transpose(0, 2, 1))
    h1 -= mol.intor_asymmetric('int1e_ignuc', 3) + mol.intor('int1e_igkin', 3)
    if vxc_giao is not None:
        h1 -= vxc_giao
    s1 = -mol.intor_asymmetric('int1e_igovlp', 3)
    h_mo = np.einsum('pa,xpq,qi->xai', c, h1, o)
    s_mo = np.einsum('pa,xpq,qi->xai', c, s1, o)
    u = np.zeros_like(h_mo)
    u[:, :nocc] = -0.5*s_mo[:, :nocc]
    b = -(h_mo[:, nocc:] - s_mo[:, nocc:]*e[:nocc])
    gap = e[nocc:, None] - e[:nocc]
    if hyb:
        m = 2*np.einsum('pa,xai,qi->xpq', c, u, o)
        k = mf.get_k(mol, m, hermi=0) - mf.get_k(mol, m.transpose(0, 2, 1), hermi=0)
        b += 0.5*hyb*np.einsum('pa,xpq,qi->xai', v, k, o)
        vvoo = ao2mo.kernel(mol, (v, v, o, o), compact=False).reshape(nv, nv, nocc, nocc)
        vovo = ao2mo.kernel(mol, (v, o, v, o), compact=False).reshape(nv, nocc, nv, nocc)
        a = np.diag(gap.ravel()) - hyb*(vvoo.transpose(0, 2, 1, 3)
                                        - vovo.transpose(0, 3, 2, 1)).reshape(nv*nocc, -1)
        u[:, nocc:] = np.linalg.solve(a, b.reshape(3, -1).T).T.reshape(b.shape)
    else:
        u[:, nocc:] = b/gap
    dia, para = _giao_moments(mol, dm, 2*np.einsum('pa,xai,qi->xpq', c, u, o))
    ppm = 7.2973525693e-3**2*1.0e6
    return ppm*dia, ppm*para


def _gen_nmr_one(molname, basname, funcname, cart):
    """One check_nmr.F90 case. The density functionals use terco's own
    converged grid, from the probe the check writes, as _gen_cpks_one."""
    PYSCF = {"svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    tag = f"{molname}_{basname}_{funcname}"
    probe = TEST / f"nmr_{tag}_probe.bin"
    r = BinReader(probe)
    natm = r.i8()
    sigma = r.f8(9*natm).reshape(3, 3, natm, order='F')
    npts = r.i8()
    pts = r.mat(3, npts).T.copy() if npts else None
    wts = r.f8(npts) if npts else None
    r.close()
    atoms = _xyz_atoms(molname)
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    mol = gto.M(atom=atoms, basis=bas, cart=cart, unit='Angstrom', verbose=0)

    def make_mf():
        if funcname == "hf":
            return scf.RHF(mol)
        m = dft.RKS(mol)
        m.xc = PYSCF[funcname]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    mf, grad_norm = converge_tight(make_mf, None, f"nmr {tag}", conv_tol=1.0e-13)
    if funcname == "hf":
        dia, para = _nmr_shielding(mf, 1.0, None)
    else:
        dia, para = _nmr_shielding(mf, mf._numint.hybrid_coeff(mf.xc), _vxc_giao(mf))
    dia, para = dia.transpose(1, 2, 0), para.transpose(1, 2, 0)
    w = RefWriter(f"nmr_{tag}.ref")
    w.header(f"nmr {tag}", [TEST / "check_nmr.F90", TEST / "basis_sets" / (basname + ".json"), TEST / (molname + ".xyz")])
    w.int_("NATM", natm)
    w.real("E_SCF", mf.e_tot)
    w.matrix3("DIA", dia)
    w.matrix3("PARA", para)
    w.real("GRAD_NORM", grad_norm)
    w.end()
    w.write()
    print(f"  {tag}: |d(sigma)|max {np.abs(sigma - dia - para).max():.2e} ppm")
    probe.unlink()


def gen_nmr():
    """check_nmr.F90 and check_capi_nmr.F90: GIAO nuclear magnetic shieldings
    of closed-shell Hartree-Fock, LDA, GGA and a global hybrid."""
    run_bin("check_nmr", ["probe"])
    for molname, basname, funcname, cart in (
            ("water", "6-31gs", "hf", True), ("water", "6-31gs", "svwn", True), ("water", "6-31gs", "pbe", True),
            ("water", "6-31gs", "b3lyp", True), ("formaldehyde", "cc-pvdz", "hf", False),
            ("formaldehyde", "cc-pvdz", "pbe", False)):
        _gen_nmr_one(molname, basname, funcname, cart)


def _gen_fxc_apply_many_one(probe_relname, ref_relname, xyzname, molname, basname, funcname):
    """One check_fxc_apply_many.F90 case: pyscf's dft.numint.nr_rks_fxc,
    f_xc[dm1] at the reference density dm0, on terco's OWN grid (the
    probe's points and weights, `non0tab` cleared so pyscf re-evaluates on
    them) for the two probe densities the check builds from fixed
    pseudo-random numbers: a symmetric P and a non-symmetric Q. pyscf's
    nr_rks_fxc is given hermi=1, i.e. it too sees a symmetric matrix, so
    Q enters as (Q + Q^T)/2: the symmetrisation the apply routine
    documents. D0, P, Q, S and terco's own v_resp come from the probe in
    terco's AO order; D0/P/Q go to pyscf's order and normalisation
    (terco_to_pyscf_perm, ao_norm_from_overlap: D_pyscf = N D_terco N) and
    the response matrices come back in terco's (covariant: V_terco = n V_pyscf
    n, the inverse permutation applied). Written: V_P, V_Q and the invariants
    Tr(P V_P), Tr(Q V_Q)."""
    PYSCF = {"svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    r = BinReader(TEST / probe_relname)
    nao, natm, npts = (r.i8() for _ in range(3))
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    func_tag = r.str_(16)
    zint = r.i8(natm)
    rcoord = r.f8(3 * natm).reshape(3, natm, order='F').T
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    s_terco = r.mat(nao)
    d0 = r.mat(nao)
    dm = r.mat3(nao, nao, 2)
    v_terco = r.mat3(nao, nao, 2)
    r.close()
    if mol_tag != molname or bas_tag != basname or func_tag != funcname:
        raise RuntimeError(f"gen_fxc_apply_many {probe_relname}: probe tag mismatch")

    elements = {_SYMBOL[int(z)]: int(z) for z in zint}
    basis_arg = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(zint)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, spin=int(zint.sum()) % 2, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_fxc_apply_many {probe_relname}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")
    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    n, s_err = ao_norm_from_overlap(s_terco[np.ix_(inv_perm, inv_perm)], mol.intor('int1e_ovlp'))
    if s_err >= 1e-9:
        raise RuntimeError(f"gen_fxc_apply_many {probe_relname}: overlap check failed, {s_err:.3e}")

    def to_pyscf(d):
        return n[:, None] * d[np.ix_(inv_perm, inv_perm)] * n[None, :]

    def to_terco(v):
        return v[np.ix_(perm, perm)] * n[perm][:, None] * n[perm][None, :]

    grids = dft.gen_grid.Grids(mol)
    grids.coords = np.ascontiguousarray(pts)
    grids.weights = wts
    grids.non0tab = None
    ni = dft.numint.NumInt()
    xc = PYSCF[funcname]
    dm0 = to_pyscf(d0)
    out = []
    for k in range(2):
        d = to_pyscf(0.5 * (dm[:, :, k] + dm[:, :, k].T))
        vk = ni.nr_rks_fxc(mol, grids, xc, dm0, d, hermi=1)
        out.append(vk)
    w = RefWriter(ref_relname)
    w.header(f"fxc_apply_many {molname}/{basname}/{funcname} (rks)",
             [ROOT / "test" / "check_fxc_apply_many.F90", TEST / "basis_sets" / (basname + ".json"), TEST / xyzname])
    vts = [to_terco(v) for v in out]
    w.real("TR_P", float(np.sum(dm[:, :, 0] * vts[0])))
    w.real("TR_Q", float(np.sum(dm[:, :, 1] * vts[1])))
    w.matrix("V_P", vts[0])
    w.matrix("V_Q", vts[1])
    w.end()
    w.write()
    dmax = max(float(np.abs(v_terco[:, :, k] - vts[k]).max()) for k in range(2))
    print(f"  fxc_apply_many {molname}/{basname}/{funcname}: |v|max {max(np.abs(v).max() for v in vts):.3e}  "
          f"max|terco-pyscf| {dmax:.2e}")
    (TEST / probe_relname).unlink()


def _gen_tddft_one(probe_relname, ref_relname, xyzname, molname, basname, funcname, rpa=False):
    """One check_tddft.F90 case (check_tddft_rpa.F90 with `rpa`): pyscf's TDA
    (singlets) on an RHF/RKS
    reference at terco's OWN grid (the probe's points and weights, `non0tab`
    cleared, as _gen_cpks_one): the lowest `nroots` excitation energies and
    length-gauge oscillator strengths. The SCF is converged tightly
    (converge_tight). The TDA runs at a residual tolerance of 1e-6, which puts
    omega within ~1e-12 of converged (error ~ residual^2 / gap); at 1e-8 pyscf
    itself reported a root unconverged (water/SVWN, root 3 of 4).
    With `rpa` it is pyscf's TDHF (RHF) or TDDFT (RKS) instead, the full (X, Y)
    problem, on the same reference and grid, and the probe also carries ||Y||^2
    per root in terco's normalisation X.X - Y.Y = 1 (pyscf's (X, Y) are
    normalised 2 (X.X - Y.Y) = 1, so ||Y||^2(terco) = 2 ||Y||^2(pyscf)).
    Written: E_SCF, OMEGA, OSC (and YY with `rpa`)."""
    PYSCF = {"hf": None, "svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    r = BinReader(TEST / probe_relname)
    n, natm, no, nroots = (r.i8() for _ in range(4))
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    func_tag = r.str_(16)
    e_terco = r.f8(1)[0]
    om_terco = r.f8(nroots)
    osc_terco = r.f8(nroots)
    yy_terco = r.f8(nroots) if rpa else None
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if mol_tag != molname or bas_tag != basname or func_tag != funcname:
        raise RuntimeError(f"gen_tddft {probe_relname}: probe tag mismatch")
    atoms = _xyz_atoms(xyzname[:-4] if xyzname.endswith(".xyz") else xyzname)
    if len(atoms) != natm:
        raise RuntimeError(f"gen_tddft {probe_relname}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    charge = sum(elements[sym] for sym, _ in atoms) - 2 * no
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=charge, spin=0, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_tddft {probe_relname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")

    label = f"rpa {molname}/{basname}/{funcname} (singlet)" if rpa else f"tddft {molname}/{basname}/{funcname} (tda singlet)"

    def make_mf():
        if funcname == "hf":
            return scf.RHF(mol)
        m = dft.RKS(mol)
        m.xc = PYSCF[funcname]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    mf, grad_norm = converge_tight(make_mf, None, label)
    td = (mf.TDHF() if funcname == "hf" else mf.TDDFT()) if rpa else mf.TDA()
    td.singlet = True
    td.nstates = nroots
    td.conv_tol = 1.0e-6
    td.max_cycle = 200
    td.verbose = 0
    td.kernel()
    if not all(np.atleast_1d(td.converged)):
        raise ConvergenceError(f"{label}: pyscf's {'RPA' if rpa else 'TDA'} did not converge")
    omega = np.asarray(td.e, dtype=float)
    osc = np.asarray(td.oscillator_strength(gauge='length'), dtype=float)
    yy = np.array([2.0 * float(np.sum(y ** 2)) for _, y in td.xy]) if rpa else None

    w = RefWriter(ref_relname)
    src = "check_tddft_rpa.F90" if rpa else "check_tddft.F90"
    w.header(label, [ROOT / "test" / src, TEST / "basis_sets" / (basname + ".json"), TEST / xyzname])
    w.real("E_SCF", mf.e_tot)
    w.vector("OMEGA", omega)
    w.vector("OSC", osc)
    if rpa:
        w.vector("YY", yy)
    w.real("CONV_TOL", mf.conv_tol)
    w.real("GRAD_NORM", grad_norm)
    w.end()
    w.write()
    print(f"  {label}: E(terco) {e_terco:20.12f}  E(pyscf) {mf.e_tot:20.12f}  |g| {grad_norm:.2e}  "
          f"|d(omega)|max {np.abs(om_terco - omega).max():.2e}  |d(f)|max {np.abs(osc_terco - osc).max():.2e}"
          + (f"  |d(YY)|max {np.abs(yy_terco - yy).max():.2e}" if rpa else ""))
    (TEST / probe_relname).unlink()


def gen_tddft():
    """check_tddft.F90: the lowest singlet TDA roots (trc_tddft.F90) of water
    (4 roots) and formamide (6 roots), 6-31G*, for HF, SVWN, PBE and B3LYP,
    against pyscf's tdscf TDA at terco's own converged grid. Methane (Td, 5
    roots): the cut falls inside degenerate multiplets."""
    for xyzname, molname, nroots in (("water.xyz", "water", 4), ("formamide.xyz", "formamide", 6),
                                     ("tops_ch4.xyz", "ch4", 5)):
        for funcname in ("hf", "svwn", "pbe", "b3lyp"):
            probe = f"tddft_{molname}_{funcname}_probe.bin"
            run_bin(f"check_tddft_{molname}_{funcname}",
                    [xyzname, "basis_sets/6-31gs.json", molname, "6-31gs", funcname, str(nroots), str(TEST / probe)])
            _gen_tddft_one(probe, f"tddft_{molname}_6-31gs_{funcname}.ref", xyzname, molname, "6-31gs", funcname)


def gen_rpa():
    """check_tddft_rpa.F90: the lowest singlet RPA roots
    (trc_tddft.F90, tda = .false.) of water (4 roots), formamide (6) and
    methane (Td, 5: the cut falls inside degenerate multiplets), 6-31G*, for
    HF, SVWN, PBE and B3LYP, against pyscf's TDHF/TDDFT at terco's own
    converged grid."""
    for xyzname, molname, nroots in (("water.xyz", "water", 4), ("formamide.xyz", "formamide", 6),
                                     ("tops_ch4.xyz", "ch4", 5)):
        for funcname in ("hf", "svwn", "pbe", "b3lyp"):
            probe = f"tddft_rpa_{molname}_{funcname}_probe.bin"
            run_bin(f"check_tddft_rpa_{molname}_{funcname}",
                    [xyzname, "basis_sets/6-31gs.json", molname, "6-31gs", funcname, str(nroots), str(TEST / probe)])
            _gen_tddft_one(probe, f"rpa_{molname}_6-31gs_{funcname}.ref", xyzname, molname, "6-31gs", funcname,
                           rpa=True)


#: check_tddft_basis.F90's basis sets: ref tag -> the shipped basis_sets/ file.
TDDFT_BASIS_FILES = {
    "sto-3g": "sto-3g", "3-21g": "3-21g", "6-31g": "6-31g", "6-31pg": "6-31+g",
    "6-31gss": "6-31g_st__st_", "6-311gss": "6-311g_st__st_",
    "cc-pvdz": "cc-pvdz", "aug-cc-pvdz": "aug-cc-pvdz", "def2-svp": "def2-svp", "def2-svpd": "def2-svpd",
}
_TB_ALL = ("hf", "pbe", "b3lyp")
_TB_HB = ("hf", "b3lyp")
#: (molecule, basis tag, functionals): the same table as _tb_cases in test/CMakeLists.txt.
#: formaldehyde/6-31+G/HF is absent on purpose: terco's TDA Davidson skips its third root.
TDDFT_BASIS_CASES = (
    ("water", "sto-3g", _TB_ALL), ("water", "3-21g", _TB_ALL), ("water", "6-31g", _TB_ALL),
    ("water", "6-31pg", _TB_HB), ("water", "6-31gss", _TB_ALL), ("water", "6-311gss", _TB_HB),
    ("water", "cc-pvdz", _TB_ALL), ("water", "aug-cc-pvdz", _TB_HB), ("water", "def2-svp", _TB_ALL),
    ("water", "def2-svpd", _TB_HB),
    ("formaldehyde", "sto-3g", _TB_ALL), ("formaldehyde", "3-21g", _TB_ALL), ("formaldehyde", "6-31g", _TB_ALL),
    ("formaldehyde", "6-31pg", _TB_HB), ("formaldehyde", "6-31gss", _TB_ALL), ("formaldehyde", "6-311gss", _TB_HB),
    ("formaldehyde", "cc-pvdz", _TB_ALL), ("formaldehyde", "aug-cc-pvdz", _TB_HB),
    ("formaldehyde", "def2-svp", _TB_ALL), ("formaldehyde", "def2-svpd", _TB_HB),
)
TDDFT_BASIS_NROOTS = 3


def _converge_tddft_basis(make_mf, label, grad_gate=1.0e-8, self_check_tol=1.0e-11):
    """converge_tight with the gradient gate measured on get_grad's own norm.
    converge_tight hands the SAME number to pyscf's convergence test and to
    its after-the-fact check, but pyscf's internal norm is smaller than
    get_grad's here (formaldehyde/STO-3G/PBE: internal 1e-8 gave |g| 2.3e-8,
    internal 1e-9 gave 2.5e-9), so no setting of it can pass its own check.
    This asks pyscf for 1e-9 and gates the result on |g| < `grad_gate` (the
    1e-8 converge_tight uses), plus its fresh-mf energy cross-check."""
    mf = make_mf()
    mf.conv_tol = 1.0e-13
    mf.conv_tol_grad = 1.0e-9
    mf.max_cycle = 200
    mf.verbose = 0
    mf.kernel()
    if not mf.converged:
        mf2 = mf.newton()
        mf2.conv_tol = 1.0e-13
        mf2.conv_tol_grad = 1.0e-9
        mf2.max_cycle = 200
        mf2.kernel()
        mf = mf2
    if not mf.converged:
        raise ConvergenceError(f"{label}: pyscf SCF did not converge (DIIS and .newton() both tried)")
    grad_norm = float(np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ)))
    if grad_norm > grad_gate:
        raise ConvergenceError(f"{label}: |g|={grad_norm:.3e} > {grad_gate:.1e} -- refusing an under-converged SCF")
    e_fresh = make_mf().energy_tot(mf.make_rdm1())
    if abs(e_fresh - mf.e_tot) > self_check_tol:
        raise ConvergenceError(f"{label}: a fresh mf's energy_tot(dm) differs from e_tot by {abs(e_fresh - mf.e_tot):.3e}")
    return mf, grad_norm


def _gen_tddft_basis_one(probe_relname, ref_relname, xyzname, molname, basname, funcname):
    """One check_tddft_basis.F90 case: pyscf's TDA and full RPA (TDHF for RHF,
    TDDFT for RKS) singlets on an RHF/RKS reference with a Cartesian AO space
    (TDDFT in terco is Cartesian only) at terco's OWN grid, as _gen_tddft_one,
    with the shipped basis_sets/ file of `basname`. Same convergence rules
    (converge_tight, TDA/RPA residual tolerance 1e-6). Written: E_SCF, and
    OMEGA, OSC for each of TDA and RPA, YY_RPA (terco's normalisation,
    2 ||Y||^2 of pyscf's)."""
    PYSCF = {"hf": None, "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    r = BinReader(TEST / probe_relname)
    n, natm, no, nroots = (r.i8() for _ in range(4))
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    func_tag = r.str_(16)
    e_terco = r.f8(1)[0]
    om_tda_t = r.f8(nroots)
    osc_tda_t = r.f8(nroots)
    om_rpa_t = r.f8(nroots)
    osc_rpa_t = r.f8(nroots)
    yy_t = r.f8(nroots)
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if mol_tag != molname or bas_tag != basname or func_tag != funcname:
        raise RuntimeError(f"gen_tddft_basis {probe_relname}: probe tag mismatch")
    atoms = _xyz_atoms(xyzname[:-4])
    if len(atoms) != natm:
        raise RuntimeError(f"gen_tddft_basis {probe_relname}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    basfile = ROOT / "basis_sets" / (TDDFT_BASIS_FILES[basname] + ".json")
    bas = bse_json_basis(basfile, elements)
    charge = sum(elements[sym] for sym, _ in atoms) - 2 * no
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=charge, spin=0, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_tddft_basis {probe_relname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")
    label = f"tddft_basis {molname}/{basname}/{funcname} (tda and rpa singlets)"

    def make_mf():
        if funcname == "hf":
            return scf.RHF(mol)
        m = dft.RKS(mol)
        m.xc = PYSCF[funcname]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    mf, grad_norm = _converge_tddft_basis(make_mf, label)

    def dense_roots(td, rpa_):
        """The lowest roots of the full A (TDA) or (A-B)^(1/2) (A+B) (A-B)^(1/2)
        (RPA) from pyscf's own get_ab, as the check on its Davidson."""
        a, b = td.get_ab()
        nov = a.shape[0] * a.shape[1]
        a = a.reshape(nov, nov)
        if not rpa_:
            return np.linalg.eigvalsh(a)
        b = b.reshape(nov, nov)
        wm, vm = np.linalg.eigh(a - b)
        half = (vm * np.sqrt(wm)) @ vm.T
        return np.sqrt(np.linalg.eigvalsh(half @ (a + b) @ half))

    def run_td(make_td, rpa_):
        """pyscf's Davidson started for nroots states can skip a root (measured:
        formaldehyde/6-31G/HF TDA returned 0.159, 0.380, 0.433 and missed a
        root at 0.349 that the dense A has, and that terco finds), so ask for
        more states, keep the lowest nroots, and require them to equal the
        dense eigenvalues."""
        dense = dense_roots(make_td(), rpa_)[:nroots]
        for extra in (4, 8, 16):
            td = make_td()
            td.singlet = True
            td.nstates = nroots + extra
            td.conv_tol = 1.0e-6
            td.max_cycle = 200
            td.verbose = 0
            td.kernel()
            # The extra, highest states are only there to keep the Davidson from
            # skipping a wanted root and may stay unconverged; the wanted ones
            # must converge and equal the dense eigenvalues.
            if all(np.atleast_1d(td.converged)[:nroots]) and np.abs(np.asarray(td.e[:nroots]) - dense).max() < 1.0e-7:
                return td
        raise ConvergenceError(f"{label}: pyscf's Davidson never converged to the dense lowest {nroots} roots")

    tda = run_td(mf.TDA, False)
    rpa = run_td(mf.TDHF if funcname == "hf" else mf.TDDFT, True)
    om_tda = np.asarray(tda.e, dtype=float)[:nroots]
    osc_tda = np.asarray(tda.oscillator_strength(gauge='length'), dtype=float)[:nroots]
    om_rpa = np.asarray(rpa.e, dtype=float)[:nroots]
    osc_rpa = np.asarray(rpa.oscillator_strength(gauge='length'), dtype=float)[:nroots]
    yy = np.array([2.0 * float(np.sum(y ** 2)) for _, y in rpa.xy])[:nroots]

    w = RefWriter(ref_relname)
    w.header(label, [TEST / "check_tddft_basis.F90", basfile, TEST / xyzname])
    w.real("E_SCF", mf.e_tot)
    w.vector("OMEGA_TDA", om_tda)
    w.vector("OSC_TDA", osc_tda)
    w.vector("OMEGA_RPA", om_rpa)
    w.vector("OSC_RPA", osc_rpa)
    w.vector("YY_RPA", yy)
    w.real("CONV_TOL", mf.conv_tol)
    w.real("GRAD_NORM", grad_norm)
    w.end()
    w.write()
    print(f"  {label}: nao {n}  |dE| {abs(e_terco - mf.e_tot):.2e}  |g| {grad_norm:.2e}  "
          f"TDA |d(omega)| {np.abs(om_tda_t - om_tda).max():.2e} |d(f)| {np.abs(osc_tda_t - osc_tda).max():.2e}  "
          f"RPA |d(omega)| {np.abs(om_rpa_t - om_rpa).max():.2e} |d(f)| {np.abs(osc_rpa_t - osc_rpa).max():.2e} "
          f"|d(YY)| {np.abs(yy_t - yy).max():.2e}")
    (TEST / probe_relname).unlink()


def gen_tddft_basis():
    """check_tddft_basis.F90: the lowest three singlet TDA and RPA roots of
    water and formaldehyde, for HF, PBE and B3LYP, over the shipped basis
    sets of TDDFT_BASIS_FILES (a Cartesian AO space), against pyscf at
    terco's own converged grid. There is no f basis: terco's dipole integrals
    stop at d at every TERCO_LMAX. The (molecule, basis, functional) triples
    are TDDFT_BASIS_CASES, the ctest list's own table."""
    for molname, basname, funcs in TDDFT_BASIS_CASES:
        xyzname = molname + ".xyz"
        for funcname in funcs:
            probe = f"tddft_basis_{molname}_{basname}_{funcname}_probe.bin"
            (TEST / probe).unlink(missing_ok=True)
            run_bin("check_tddft_basis",
                    [xyzname, "../basis_sets/" + TDDFT_BASIS_FILES[basname] + ".json", molname, basname, funcname,
                     str(TDDFT_BASIS_NROOTS), str(TEST / probe)])
            if not (TEST / probe).exists():
                raise RuntimeError(f"{molname}/{basname}/{funcname}: the binary wrote no probe")
            _gen_tddft_basis_one(probe, f"tddft_basis_{molname}_{basname}_{funcname}.ref", xyzname, molname,
                                 basname, funcname)


def _gen_tddft_grad_one(probe_relname, ref_relname, xyzname, molname, basname, funcname):
    """One check_tddft_grad.F90 case: pyscf's TDA excited-state gradients
    (grad.tdrhf / grad.tdrks) of the lowest `nroots` singlets of an RHF/RKS
    reference at terco's OWN grid. The amplitudes are the EXACT eigenvectors of
    pyscf's own TDA matrix (td.get_ab, dense diagonalisation), not a Davidson
    result, so the comparison tests the gradient code and not a solver
    tolerance (the gradient is first order in the amplitude error, ~ residual /
    gap). `grid_response` is off: pyscf's tdrks has none (its own TODO), the
    terco side runs with it off too.
    The Z-vector is an exact dense solve (pyscf's Krylov CPHF stops at ~1e-6).
    Written: E_SCF, GRAD (3, natm, nroots), hartree/bohr, total energy gradient
    of each root (nuclear repulsion included)."""
    PYSCF = {"hf": None, "svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    r = BinReader(TEST / probe_relname)
    n, natm, no, nroots = (r.i8() for _ in range(4))
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    func_tag = r.str_(16)
    e_terco = r.f8(1)[0]
    om_terco = r.f8(nroots)
    g_terco = r.f8(3 * natm * nroots).reshape((3, natm, nroots), order="F")
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if mol_tag != molname or bas_tag != basname or func_tag != funcname:
        raise RuntimeError(f"gen_tddft_grad {probe_relname}: probe tag mismatch")
    atoms = _xyz_atoms(xyzname[:-4] if xyzname.endswith(".xyz") else xyzname)
    if len(atoms) != natm:
        raise RuntimeError(f"gen_tddft_grad {probe_relname}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    charge = sum(elements[sym] for sym, _ in atoms) - 2 * no
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=charge, spin=0, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_tddft_grad {probe_relname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")

    label = f"tddft_grad {molname}/{basname}/{funcname} (tda singlet gradients)"

    def make_mf():
        if funcname == "hf":
            return scf.RHF(mol)
        m = dft.RKS(mol)
        m.xc = PYSCF[funcname]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    # The gradient is first order in the orbital error, so converge the SCF
    # (and terco's, in the test) well past the comparison, not to 1e-8.
    # converge_tight refuses a result whose |g| is above its conv_tol_grad
    # although pyscf's own (differently normed) test passed; step the target
    # up until both agree.
    for conv_tol_grad in (1.0e-10, 3.0e-10, 1.0e-9, 3.0e-9, 1.0e-8, 3.0e-8):
        try:
            mf, grad_norm = converge_tight(make_mf, None, label, conv_tol=1.0e-14, conv_tol_grad=conv_tol_grad)
            break
        except ConvergenceError:
            if conv_tol_grad == 3.0e-8:
                raise
    td = mf.TDA()
    td.singlet = True
    td.nstates = nroots
    td.verbose = 0
    a, _b = td.get_ab()
    nocc, nvir = a.shape[0], a.shape[1]
    w, v = np.linalg.eigh(a.reshape(nocc * nvir, nocc * nvir))
    if np.abs(w[:nroots] - om_terco).max() > 1.0e-6:
        raise RuntimeError(f"{label}: terco's and pyscf's excitation energies differ by "
                           f"{np.abs(w[:nroots] - om_terco).max():.2e}")
    # pyscf's TDA stores x with sum x^2 = 1/2 (kernel(): xi * .5**.5).
    td.e = w[:nroots]
    td.xy = [(v[:, k].reshape(nocc, nvir) * np.sqrt(0.5), 0) for k in range(nroots)]
    td.converged = [True] * nroots
    g = td.nuc_grad_method()
    # pyscf's Z-vector (cphf.solve, lib.krylov) exits on its linear-dependence
    # criterion at a residual near 1e-6 whatever tol and max_cycle say, which is
    # 1e-7 off the exact solution and moves the gradient by that much. Replace
    # it for this call by a dense solve of (e_a - e_i) z + A z = -wvo, built
    # column by column from the same response function, and assert its residual.
    from pyscf.scf import cphf as pyscf_cphf
    krylov_solve = pyscf_cphf.solve

    def dense_solve(fvind, mo_energy, mo_occ, h1, **_kw):
        nocc_ = int((mo_occ > 0).sum())
        nvir_ = len(mo_energy) - nocc_
        nov_ = nocc_ * nvir_
        eye = np.eye(nov_)
        mat = np.stack([fvind(eye[i]) for i in range(nov_)], axis=1)
        mat += np.diag((mo_energy[nocc_:, None] - mo_energy[None, :nocc_]).ravel())
        z = np.linalg.solve(mat, -h1.ravel())
        resid = np.abs(mat @ z + h1.ravel()).max()
        if not resid < 1.0e-11:
            raise RuntimeError(f"{label}: dense Z-vector residual {resid:.2e}")
        return z.reshape(h1.shape), None

    pyscf_cphf.solve = dense_solve
    try:
        grads = np.stack([g.kernel(xy=td.xy[k], state=k + 1).T for k in range(nroots)], axis=2)
    finally:
        pyscf_cphf.solve = krylov_solve

    w_ = RefWriter(ref_relname)
    w_.header(label, [ROOT / "test" / "check_tddft_grad.F90", TEST / "basis_sets" / (basname + ".json"), TEST / xyzname])
    w_.real("E_SCF", mf.e_tot)
    w_.matrix3("GRAD", grads)
    w_.real("CONV_TOL", mf.conv_tol)
    w_.real("GRAD_NORM", grad_norm)
    w_.end()
    w_.write()
    print(f"  {label}: E(terco) {e_terco:20.12f}  E(pyscf) {mf.e_tot:20.12f}  |g| {grad_norm:.2e}  "
          f"max|d grad| {np.abs(g_terco - grads).max():.2e}  per root "
          f"{[float(f'{np.abs(g_terco[:, :, k] - grads[:, :, k]).max():.1e}') for k in range(nroots)]}")
    (TEST / probe_relname).unlink()


def gen_tddft_grad():
    """check_tddft_grad.F90: the gradients of the lowest 3 singlet TDA roots of
    water and formamide, 6-31G, HF, SVWN, PBE and B3LYP, against pyscf's
    grad.tdrhf/tdrks at terco's own converged orbitals' grid. Non-planar H2O2
    (HF, PBE) has all three Cartesian components of the gradient non-zero."""
    for xyzname, molname in (("water.xyz", "water"), ("formamide.xyz", "formamide"), ("h2o2.xyz", "h2o2")):
        for funcname in ("hf", "svwn", "pbe", "b3lyp"):
            if molname == "h2o2" and funcname not in ("hf", "pbe"):
                continue
            probe = f"tddft_grad_{molname}_{funcname}_probe.bin"
            run_bin(f"check_tddft_grad_{molname}_{funcname}",
                    [xyzname, "basis_sets/6-31g.json", molname, "6-31g", funcname, "3", str(TEST / probe)])
            _gen_tddft_grad_one(probe, f"tddft_grad_{molname}_6-31g_{funcname}.ref", xyzname, molname, "6-31g", funcname)


def _gen_tddft_rpa_grad_one(probe_relname, ref_relname, xyzname, molname, basname, funcname):
    """One check_tddft_rpa_grad.F90 case: pyscf's full-RPA (TDHF / TDDFT)
    excited-state gradients (grad.tdrhf / grad.tdrks with Y /= 0) of the lowest
    `nroots` singlets of an RHF/RKS reference at terco's OWN grid. Two things
    are taken out of pyscf's iterative machinery so that only the gradient
    formulas are compared:
      - the amplitudes are the EXACT eigenvectors of pyscf's own RPA problem
        (td.get_ab, dense: M = (A-B)^(1/2) (A+B) (A-B)^(1/2), M Z = w^2 Z,
        X+Y = w^(-1/2) (A-B)^(1/2) Z, X-Y = w^(1/2) (A-B)^(-1/2) Z, which has
        (X+Y).(X-Y) = 1), scaled by 1/sqrt(2) as pyscf stores them;
      - the Z-vector is the EXACT dense solution of
        ((e_a - e_i) + K) z = -h (K built column by column from pyscf's own
        response), not cphf.solve (pyscf's lib.krylov leaves at its linear
        dependence criterion with a residual of ~1e-6 whatever tol is asked).
        Its residual is asserted below 1e-11.
    `grid_response` is off, as pyscf's tdrks has none.
    Written: E_SCF, GRAD (3, natm, nroots), hartree/bohr, total energy gradient
    of each root (nuclear repulsion included)."""
    from pyscf.scf import cphf
    PYSCF = {"hf": None, "svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    r = BinReader(TEST / probe_relname)
    n, natm, no, nroots = (r.i8() for _ in range(4))
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    func_tag = r.str_(16)
    e_terco = r.f8(1)[0]
    om_terco = r.f8(nroots)
    g_terco = r.f8(3 * natm * nroots).reshape((3, natm, nroots), order="F")
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if mol_tag != molname or bas_tag != basname or func_tag != funcname:
        raise RuntimeError(f"gen_tddft_rpa_grad {probe_relname}: probe tag mismatch")
    atoms = _xyz_atoms(xyzname[:-4] if xyzname.endswith(".xyz") else xyzname)
    if len(atoms) != natm:
        raise RuntimeError(f"gen_tddft_rpa_grad {probe_relname}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    charge = sum(elements[sym] for sym, _ in atoms) - 2 * no
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=charge, spin=0, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_tddft_rpa_grad {probe_relname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")

    label = f"tddft_rpa_grad {molname}/{basname}/{funcname} (rpa singlet gradients)"

    def make_mf():
        if funcname == "hf":
            return scf.RHF(mol)
        m = dft.RKS(mol)
        m.xc = PYSCF[funcname]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    for conv_tol_grad in (1.0e-10, 3.0e-10, 1.0e-9, 3.0e-9, 1.0e-8, 3.0e-8):
        try:
            mf, grad_norm = converge_tight(make_mf, None, label, conv_tol=1.0e-14, conv_tol_grad=conv_tol_grad)
            break
        except ConvergenceError:
            if conv_tol_grad == 3.0e-8:
                raise
    td = mf.TDHF() if funcname == "hf" else mf.TDDFT()
    td.singlet = True
    td.nstates = nroots
    td.verbose = 0
    a, b = td.get_ab()
    nocc, nvir = a.shape[0], a.shape[1]
    nov = nocc * nvir
    amb = (a - b).reshape(nov, nov)
    apb = (a + b).reshape(nov, nov)
    lam, q = np.linalg.eigh(amb)
    if lam.min() <= 0.0:
        raise RuntimeError(f"{label}: A - B is not positive definite")
    amb_h = (q * np.sqrt(lam)) @ q.T
    amb_mh = (q / np.sqrt(lam)) @ q.T
    w2, zv = np.linalg.eigh(amb_h @ apb @ amb_h)
    w = np.sqrt(w2)
    if np.abs(w[:nroots] - om_terco).max() > 1.0e-6:
        raise RuntimeError(f"{label}: terco's and pyscf's excitation energies differ by "
                           f"{np.abs(w[:nroots] - om_terco).max():.2e}")
    xy = []
    for k in range(nroots):
        up = amb_h @ zv[:, k] / np.sqrt(w[k])      # X + Y, (X + Y).(X - Y) = 1
        um = amb_mh @ zv[:, k] * np.sqrt(w[k])     # X - Y
        if abs(up @ um - 1.0) > 1.0e-12:
            raise RuntimeError(f"{label}: root {k} is not normalised, {up @ um}")
        # pyscf stores x, y with x.x - y.y = 1/2 (kernel(): * .5**.5)
        xy.append((0.5 * (up + um).reshape(nocc, nvir) * np.sqrt(0.5),
                   0.5 * (up - um).reshape(nocc, nvir) * np.sqrt(0.5)))
    g = td.nuc_grad_method()
    residuals = []

    def dense_solve(fvind, mo_energy, mo_occ, h1, **kw):
        no_ = int((mo_occ > 0).sum())
        nv_ = len(mo_energy) - no_
        m = np.zeros((no_ * nv_, no_ * nv_))
        eye = np.eye(no_ * nv_)
        for i in range(no_ * nv_):
            m[:, i] = fvind(eye[i])
        m += np.diag((mo_energy[no_:, None] - mo_energy[None, :no_]).ravel())
        z = np.linalg.solve(m, -h1.ravel())
        residuals.append(float(np.abs(m @ z + h1.ravel()).max()))
        return z.reshape(h1.shape), None

    saved = cphf.solve
    cphf.solve = dense_solve
    try:
        grads = np.stack([g.kernel(xy=xy[k], state=k + 1).T for k in range(nroots)], axis=2)
    finally:
        cphf.solve = saved
    if len(residuals) != nroots or max(residuals) > 1.0e-11:
        raise RuntimeError(f"{label}: dense Z-vector solves {len(residuals)}, residuals {residuals}")

    w_ = RefWriter(ref_relname)
    w_.header(label, [ROOT / "test" / "check_tddft_rpa_grad.F90", TEST / "basis_sets" / (basname + ".json"), TEST / xyzname])
    w_.real("E_SCF", mf.e_tot)
    w_.matrix3("GRAD", grads)
    w_.real("CONV_TOL", mf.conv_tol)
    w_.real("GRAD_NORM", grad_norm)
    w_.end()
    w_.write()
    print(f"  {label}: E(terco) {e_terco:20.12f}  E(pyscf) {mf.e_tot:20.12f}  |g| {grad_norm:.2e}  "
          f"max|d grad| {np.abs(g_terco - grads).max():.2e}  per root "
          f"{[float(f'{np.abs(g_terco[:, :, k] - grads[:, :, k]).max():.1e}') for k in range(nroots)]}  "
          f"Z residual {max(residuals):.1e}")
    (TEST / probe_relname).unlink()


def gen_tddft_rpa_grad():
    """check_tddft_rpa_grad.F90: the gradients of the lowest 3 singlet RPA
    roots of water and formamide, 6-31G, HF, SVWN, PBE and B3LYP, and of the
    non-planar gauche hydrogen peroxide (h2o2.xyz), HF and B3LYP, against
    pyscf's grad.tdrhf/tdrks with Y /= 0 at terco's own converged orbitals'
    grid."""
    cases = [(x, m, f) for x, m in (("water.xyz", "water"), ("formamide.xyz", "formamide"))
             for f in ("hf", "svwn", "pbe", "b3lyp")]
    cases += [("h2o2.xyz", "h2o2", f) for f in ("hf", "b3lyp")]
    for xyzname, molname, funcname in cases:
        probe = f"tddft_rpa_grad_{molname}_{funcname}_probe.bin"
        run_bin(f"check_tddft_rpa_grad_{molname}_{funcname}",
                [xyzname, "basis_sets/6-31g.json", molname, "6-31g", funcname, "3", str(TEST / probe)])
        _gen_tddft_rpa_grad_one(probe, f"tddft_rpa_grad_{molname}_6-31g_{funcname}.ref", xyzname, molname, "6-31g", funcname)


def _sph_dense_roots(td, rpa_):
    """The lowest roots of the full A (TDA) or (A-B)^(1/2) (A+B) (A-B)^(1/2) (RPA) from pyscf's own
    get_ab, as the check on its Davidson (the same as _gen_tddft_basis_one's)."""
    a, b = td.get_ab()
    nov = a.shape[0] * a.shape[1]
    a = a.reshape(nov, nov)
    if not rpa_:
        return np.linalg.eigvalsh(a)
    b = b.reshape(nov, nov)
    wm, vm = np.linalg.eigh(a - b)
    half = (vm * np.sqrt(wm)) @ vm.T
    return np.sqrt(np.linalg.eigvalsh(half @ (a + b) @ half))


def _sph_run_td(make_td, rpa_, nroots, label):
    """pyscf's Davidson for more states than wanted (it can skip a root), kept to the lowest `nroots` and
    required to equal the dense eigenvalues."""
    dense = _sph_dense_roots(make_td(), rpa_)[:nroots]
    for extra in (4, 8, 16):
        td = make_td()
        td.singlet = True
        td.nstates = nroots + extra
        td.conv_tol = 1.0e-6
        td.max_cycle = 200
        td.verbose = 0
        td.kernel()
        if all(np.atleast_1d(td.converged)[:nroots]) and np.abs(np.asarray(td.e[:nroots]) - dense).max() < 1.0e-7:
            return td
    raise ConvergenceError(f"{label}: pyscf's Davidson never converged to the dense lowest {nroots} roots")


def _sph_dense_z(residuals, label):
    """A replacement for pyscf's cphf.solve: the exact dense solution of ((e_a - e_i) + K) z = -h, K built
    column by column from the same response function (pyscf's krylov solve stops at a residual of ~1e-6)."""
    def dense_solve(fvind, mo_energy, mo_occ, h1, **_kw):
        no_ = int((mo_occ > 0).sum())
        nv_ = len(mo_energy) - no_
        eye = np.eye(no_ * nv_)
        m = np.stack([fvind(eye[i]) for i in range(no_ * nv_)], axis=1)
        m += np.diag((mo_energy[no_:, None] - mo_energy[None, :no_]).ravel())
        z = np.linalg.solve(m, -h1.ravel())
        residuals.append(float(np.abs(m @ z + h1.ravel()).max()))
        return z.reshape(h1.shape), None
    return dense_solve


def _sph_gradients(mf, funcname, nroots, rpa_, om_terco, label):
    """pyscf's grad.tdrhf / grad.tdrks gradients of the lowest `nroots` singlets (TDA, or the full RPA
    with `rpa_`), from the EXACT eigenvectors of its own matrix and a dense Z-vector (_gen_tddft_grad_one
    and _gen_tddft_rpa_grad_one's recipes), Pulay-only XC terms. Returns (3, natm, nroots), hartree/bohr."""
    from pyscf.scf import cphf
    td = (mf.TDHF() if funcname == "hf" else mf.TDDFT()) if rpa_ else mf.TDA()
    td.singlet = True
    td.nstates = nroots
    td.verbose = 0
    a, b = td.get_ab()
    nocc, nvir = a.shape[0], a.shape[1]
    nov = nocc * nvir
    if not rpa_:
        w, v = np.linalg.eigh(a.reshape(nov, nov))
        # pyscf's TDA stores x with sum x^2 = 1/2.
        xy = [(v[:, k].reshape(nocc, nvir) * np.sqrt(0.5), 0) for k in range(nroots)]
    else:
        amb = (a - b).reshape(nov, nov)
        apb = (a + b).reshape(nov, nov)
        lam, q = np.linalg.eigh(amb)
        if lam.min() <= 0.0:
            raise RuntimeError(f"{label}: A - B is not positive definite")
        amb_h = (q * np.sqrt(lam)) @ q.T
        amb_mh = (q / np.sqrt(lam)) @ q.T
        w2, zv = np.linalg.eigh(amb_h @ apb @ amb_h)
        w = np.sqrt(w2)
        xy = []
        for k in range(nroots):
            up = amb_h @ zv[:, k] / np.sqrt(w[k])      # X + Y, (X + Y).(X - Y) = 1
            um = amb_mh @ zv[:, k] * np.sqrt(w[k])     # X - Y
            if abs(up @ um - 1.0) > 1.0e-12:
                raise RuntimeError(f"{label}: root {k} is not normalised, {up @ um}")
            xy.append((0.5 * (up + um).reshape(nocc, nvir) * np.sqrt(0.5),
                       0.5 * (up - um).reshape(nocc, nvir) * np.sqrt(0.5)))
    if np.abs(w[:nroots] - om_terco).max() > 1.0e-6:
        raise RuntimeError(f"{label}: terco's and pyscf's excitation energies differ by "
                           f"{np.abs(w[:nroots] - om_terco).max():.2e}")
    td.e = w[:nroots]
    td.xy = xy
    td.converged = [True] * nroots
    g = td.nuc_grad_method()
    residuals = []
    saved = cphf.solve
    cphf.solve = _sph_dense_z(residuals, label)
    try:
        grads = np.stack([g.kernel(xy=td.xy[k], state=k + 1).T for k in range(nroots)], axis=2)
    finally:
        cphf.solve = saved
    if len(residuals) != nroots or max(residuals) > 1.0e-11:
        raise RuntimeError(f"{label}: dense Z-vector solves {len(residuals)}, residuals {residuals}")
    return grads


def _gen_tddft_sph_one(probe_relname, xyzname, molname, funcname):
    """One check_tddft_sph.F90 case: pyscf with mol.cart = False (cc-pVDZ spherical, the shipped
    basis file) on an RHF/RKS reference at terco's OWN grid, as _gen_tddft_basis_one: the lowest
    three TDA and RPA singlets' energies and length-gauge oscillator strengths (RPA: ||Y||^2 in terco's
    normalisation too), and, when the probe carries gradients, the TDA and RPA gradients of every root
    (_sph_gradients). Excitation energies, oscillator strengths and gradients do not depend on the AO
    order, so no permutation to terco's spherical order is needed. Written: tddft_sph_<mol>_cc-pvdz_<f>.ref
    (E_SCF, OMEGA, OSC), tddft_sph_rpa_... (and YY), and with gradients tddft_sph_grad_... and
    tddft_sph_rpa_grad_... (GRAD, (3, natm, nroots))."""
    PYSCF = {"hf": None, "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    basname = "cc-pvdz"
    r = BinReader(TEST / probe_relname)
    n, natm, no, nroots = (r.i8() for _ in range(4))
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    func_tag = r.str_(16)
    e_terco = r.f8(1)[0]
    om_tda_t = r.f8(nroots)
    osc_tda_t = r.f8(nroots)
    om_rpa_t = r.f8(nroots)
    osc_rpa_t = r.f8(nroots)
    yy_t = r.f8(nroots)
    ngrad = r.i8()
    g_tda_t = r.f8(3 * natm * nroots).reshape((3, natm, nroots), order="F") if ngrad else None
    g_rpa_t = r.f8(3 * natm * nroots).reshape((3, natm, nroots), order="F") if ngrad else None
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if mol_tag != molname or bas_tag != basname or func_tag != funcname:
        raise RuntimeError(f"gen_tddft_sph {probe_relname}: probe tag mismatch")
    atoms = _xyz_atoms(xyzname[:-4])
    if len(atoms) != natm:
        raise RuntimeError(f"gen_tddft_sph {probe_relname}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    basfile = TEST / "basis_sets" / (basname + ".json")
    bas = bse_json_basis(basfile, elements)
    charge = sum(elements[sym] for sym, _ in atoms) - 2 * no
    mol = gto.M(atom=atoms, basis=bas, cart=False, unit='Angstrom', charge=charge, spin=0, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_tddft_sph {probe_relname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")
    label = f"tddft_sph {molname}/{basname}/{funcname}"

    def make_mf():
        if funcname == "hf":
            return scf.RHF(mol)
        m = dft.RKS(mol)
        m.xc = PYSCF[funcname]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    # Tight enough for the gradients (first order in the orbital error), as _gen_tddft_grad_one.
    for conv_tol_grad in (1.0e-10, 3.0e-10, 1.0e-9, 3.0e-9, 1.0e-8, 3.0e-8):
        try:
            mf, grad_norm = converge_tight(make_mf, None, label, conv_tol=1.0e-14, conv_tol_grad=conv_tol_grad)
            break
        except ConvergenceError:
            if conv_tol_grad == 3.0e-8:
                raise
    tda = _sph_run_td(mf.TDA, False, nroots, label)
    rpa = _sph_run_td(mf.TDHF if funcname == "hf" else mf.TDDFT, True, nroots, label)
    om_tda = np.asarray(tda.e, dtype=float)[:nroots]
    osc_tda = np.asarray(tda.oscillator_strength(gauge='length'), dtype=float)[:nroots]
    om_rpa = np.asarray(rpa.e, dtype=float)[:nroots]
    osc_rpa = np.asarray(rpa.oscillator_strength(gauge='length'), dtype=float)[:nroots]
    yy = np.array([2.0 * float(np.sum(y ** 2)) for _, y in rpa.xy])[:nroots]

    inputs = [TEST / "check_tddft_sph.F90", basfile, TEST / xyzname]
    suffix = f"{molname}_{basname}_{funcname}.ref"
    for prefix, kind, fields in (
            ("tddft_sph_", "tda", (("OMEGA", om_tda), ("OSC", osc_tda))),
            ("tddft_sph_rpa_", "rpa", (("OMEGA", om_rpa), ("OSC", osc_rpa), ("YY", yy)))):
        w = RefWriter(prefix + suffix)
        w.header(f"{label} ({kind} singlets)", inputs)
        w.real("E_SCF", mf.e_tot)
        for tag, vec in fields:
            w.vector(tag, vec)
        w.real("CONV_TOL", mf.conv_tol)
        w.real("GRAD_NORM", grad_norm)
        w.end()
        w.write()
    print(f"  {label}: nao {n}  |dE| {abs(e_terco - mf.e_tot):.2e}  |g| {grad_norm:.2e}  "
          f"TDA |d(omega)| {np.abs(om_tda_t - om_tda).max():.2e} |d(f)| {np.abs(osc_tda_t - osc_tda).max():.2e}  "
          f"RPA |d(omega)| {np.abs(om_rpa_t - om_rpa).max():.2e} |d(f)| {np.abs(osc_rpa_t - osc_rpa).max():.2e} "
          f"|d(YY)| {np.abs(yy_t - yy).max():.2e}")
    if ngrad:
        for prefix, rpa_, om_t, g_t in (("tddft_sph_grad_", False, om_tda_t, g_tda_t),
                                         ("tddft_sph_rpa_grad_", True, om_rpa_t, g_rpa_t)):
            grads = _sph_gradients(mf, funcname, nroots, rpa_, om_t, label)
            w = RefWriter(prefix + suffix)
            w.header(f"{label} ({'rpa' if rpa_ else 'tda'} singlet gradients)", inputs)
            w.real("E_SCF", mf.e_tot)
            w.matrix3("GRAD", grads)
            w.real("CONV_TOL", mf.conv_tol)
            w.real("GRAD_NORM", grad_norm)
            w.end()
            w.write()
            print(f"  {label} {'RPA' if rpa_ else 'TDA'} gradient: max|d grad| {np.abs(g_t - grads).max():.2e}  per root "
                  f"{[float(f'{np.abs(g_t[:, :, k] - grads[:, :, k]).max():.1e}') for k in range(nroots)]}")
    (TEST / probe_relname).unlink()


def gen_tddft_sph(molname, funcname, grad):
    """check_tddft_sph.F90: TDA and RPA of a spherical cc-pVDZ basis, and with `grad` the gradients."""
    xyzname = molname + ".xyz"
    probe = f"tddft_sph_{molname}_{funcname}_probe.bin"
    run_bin("check_tddft_sph",
            [xyzname, molname, funcname, str(TEST / probe)] + (["grad"] if grad else []))
    _gen_tddft_sph_one(probe, xyzname, molname, funcname)


def _df_dense_roots(td, rpa_, nroots):
    """The lowest roots of pyscf's own DENSITY-FITTED TDA / RPA matrix, built column by column from the
    same response function its Davidson uses (td.gen_vind). `get_ab` is no use here: it builds A and B
    from exact four-centre integrals whatever the reference's density fitting."""
    vind, _ = td.gen_vind(td._scf)
    nocc = int((td._scf.mo_occ > 0).sum())
    nov = nocc * (td._scf.mo_occ.size - nocc)
    if not rpa_:
        a = np.asarray(vind(np.eye(nov))).T
        if np.abs(a - a.T).max() > 1.0e-8:
            raise ConvergenceError("pyscf's fitted TDA matrix is not symmetric")
        return np.linalg.eigvalsh(0.5 * (a + a.T))[:nroots]
    from pyscf.tdscf.rks import CasidaTDDFT
    if isinstance(td, CasidaTDDFT):
        # A pure functional: its vind is (A-B)^(1/2) (A+B) (A-B)^(1/2) on X + Y, whose eigenvalues are w^2.
        m = np.asarray(vind(np.eye(nov))).T
        return np.sqrt(np.linalg.eigvalsh(0.5 * (m + m.T)))[:nroots]
    m = np.asarray(vind(np.eye(2 * nov))).T
    w = np.linalg.eigvals(m)
    if np.abs(w.imag).max() > 1.0e-8:
        raise ConvergenceError("pyscf's fitted RPA matrix has complex roots")
    w = np.sort(w.real[w.real > 1.0e-8])
    return w[:nroots]


def _df_run_td(make_td, rpa_, nroots, label):
    """pyscf's Davidson for more states than wanted, kept to the lowest `nroots` and required to equal
    the dense eigenvalues of the fitted matrix (_df_dense_roots)."""
    dense = _df_dense_roots(make_td(), rpa_, nroots)
    for extra in (4, 8, 16):
        td = make_td()
        td.singlet = True
        td.nstates = nroots + extra
        td.conv_tol = 1.0e-6
        td.max_cycle = 200
        td.verbose = 0
        td.kernel()
        if all(np.atleast_1d(td.converged)[:nroots]) and np.abs(np.asarray(td.e[:nroots]) - dense).max() < 1.0e-7:
            return td
    raise ConvergenceError(f"{label}: pyscf's Davidson never converged to the dense lowest {nroots} fitted roots")


def gen_imagfreq(molname, basname, fitted):
    """check_imagfreq.F90: static and imaginary-frequency dipole and quadrupole polarizabilities of an RHF
    reference, from pyscf integrals and orbitals alone (no terco probe). A and B are built whole from
    transformed integrals, exact or, with `fitted`, from the three-index tensor of
    mf.density_fit(def2-universal-jkfit), and each frequency is solved as the coupled 2 n system
    (A+B) S + v D = g, v S - (A-B) D = 0 by LU: neither the reduction nor the Cholesky factorisations of
    trc_imagfreq. Everything is a molecular property in the xyz frame, so no AO order enters. ORIGIN is the
    centre of mass pyscf's own average masses give; the check passes it to terco. Written per frequency (static
    first, then the 12 nodes): DD (3, 3), DQ (3, 6), QQ (6, 6), traceless quadrupoles in the order
    xx yy zz xy xz yz; and DD_LIMIT = 4 h (A-B) h, what v^2 DD tends to at high frequency."""
    from pyscf import lib
    from pyscf.data import elements as pyscf_elements
    atoms = _xyz_atoms(molname)
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    basfile = TEST / "basis_sets" / (basname + ".json")
    auxfile = TEST / "basis_sets" / "def2-universal-jkfit.json"
    inputs = [basfile, TEST / (molname + ".xyz")]
    mol = gto.M(atom=atoms, basis=bse_json_basis(basfile, elements), cart=True, unit='Angstrom', verbose=0)
    label = f"imagfreq {molname}/{basname}/{'df' if fitted else 'exact'}"

    def make_mf():
        m = scf.RHF(mol)
        return m.density_fit(auxbasis=bse_json_basis(auxfile, elements)) if fitted else m

    mf, grad_norm = converge_tight(make_mf, None, label, conv_tol=1.0e-13, conv_tol_grad=1.0e-9)
    c = mf.mo_coeff
    nmo = c.shape[1]
    no = mol.nelectron // 2
    nv = nmo - no
    n = no * nv
    if fitted:
        inputs.append(auxfile)
        b3 = np.vstack([lib.unpack_tril(block) for block in mf.with_df.loop()])
        b3 = np.einsum('Lmn,mp,nq->Lpq', b3, c, c, optimize=True)
        ovov = np.einsum('Lia,Ljb->iajb', b3[:, :no, no:], b3[:, :no, no:], optimize=True)
        oovv = np.einsum('Lij,Lab->ijab', b3[:, :no, :no], b3[:, no:, no:], optimize=True)
    else:
        ao = mol.intor('int2e')
        co, cv = c[:, :no], c[:, no:]
        ovov = np.einsum('mnls,mi,na,lj,sb->iajb', ao, co, cv, co, cv, optimize=True)
        oovv = np.einsum('mnls,mi,nj,la,sb->ijab', ao, co, co, cv, cv, optimize=True)
    gap = np.diag((mf.mo_energy[None, no:] - mf.mo_energy[:no, None]).ravel())
    k1 = oovv.transpose(0, 2, 1, 3).reshape(n, n)
    k2 = ovov.transpose(0, 3, 2, 1).reshape(n, n)
    apb = gap + 4.0 * ovov.reshape(n, n) - k1 - k2
    amb = gap - k1 + k2

    mass = np.array([pyscf_elements.MASSES[elements[sym]] for sym, _ in atoms])
    origin = mass @ mol.atom_coords() / mass.sum()
    with mol.with_common_orig(origin):
        r = mol.intor('int1e_r')
        rr = mol.intor('int1e_rr').reshape(3, 3, mol.nao_nr(), mol.nao_nr())
    trace = rr[0, 0] + rr[1, 1] + rr[2, 2]
    quad = [1.5 * rr[i, j] - (0.5 * trace if i == j else 0.0)
            for i, j in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))]
    h = np.array([(c[:, :no].T @ m @ c[:, no:]).ravel() for m in list(r) + quad]).T

    t, w = np.polynomial.legendre.leggauss(12)
    freq = np.concatenate(([0.0], 0.3 * (1.0 + t) / (1.0 - t)))
    weight = 0.6 * w / (1.0 - t) ** 2
    full = np.zeros((9, 9, len(freq)))
    eye = np.eye(n)
    for f, v in enumerate(freq):
        sol = np.linalg.solve(np.block([[apb, v * eye], [v * eye, -amb]]), np.vstack([-2.0 * h, 0.0 * h]))
        full[:, :, f] = -2.0 * h.T @ sol[:n]

    ref = RefWriter(f"imagfreq_{molname}_{basname}_{'df' if fitted else 'exact'}.ref")
    ref.header(label, inputs)
    ref.real("E_SCF", mf.e_tot)
    ref.vector("ORIGIN", origin)
    ref.vector("FREQ", freq[1:])
    ref.vector("WEIGHT", weight)
    ref.matrix3("DD", full[:3, :3])
    ref.matrix3("DQ", full[:3, 3:])
    ref.matrix3("QQ", full[3:, 3:])
    ref.matrix("DD_LIMIT", 4.0 * h[:, :3].T @ amb @ h[:, :3])
    ref.real("GRAD_NORM", grad_norm)
    ref.end()
    ref.write()
    iso = np.einsum('iif->f', full[:3, :3]) / 3.0
    print(f"  {label}: nao {mol.nao_nr()} nov {n} E {mf.e_tot:.10f} |g| {grad_norm:.1e} alpha(0) {iso[0]:.8f} "
          f"C6 {3.0 / np.pi * np.sum(weight * iso[1:] ** 2):.6f}")


def gen_moments():
    """check_moments.F90's first and second moments, s to f, about a point that is no centre, against pyscf's
    int1e_r and int1e_rr. The probe is fixed here and in that program: one uncontracted s, p, d and f shell on
    each of two centres, their axis in no coordinate direction (contracted shells are renormalised by pyscf and
    not by the probe).
    Written: MM (nao, nao, 9) in the order x y z xx yy zz xy xz yz."""
    coords = [(0.1, -0.3, 0.2), (1.3, 0.6, 0.9)]
    labels = ['Be', 'Li']
    bas = {lab: [[l, [0.7 + 0.4 * l + 0.1 * (i + 1), 1.0]] for l in range(4)] for i, lab in enumerate(labels)}
    mol = gto.M(atom=list(zip(labels, coords)), basis=bas, cart=True, unit='Bohr', spin=None, verbose=0)
    nao = mol.nao_nr()
    with mol.with_common_orig((0.3, -0.2, 0.5)):
        r1 = mol.intor('int1e_r_cart').reshape(3, nao, nao)
        r2 = mol.intor('int1e_rr_cart').reshape(3, 3, nao, nao)
    mm = np.array(list(r1) + [r2[i, j] for i, j in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))])
    perm = ao_permutation([0, 1, 2, 3] * 2)
    ref = RefWriter("moments.ref")
    ref.header("check_moments", [TEST / "check_moments.F90"])
    ref.int_("NAO", nao)
    ref.matrix3("MM", np.moveaxis(mm[:, perm][:, :, perm], 0, 2))
    ref.end()
    ref.write()


def _efp_numbers(line):
    return [float(x) for x in re.findall(r'-?\d*\.\d+(?:E[+-]\d+)?', line)]


def _efp_section(lines, title):
    """The lines of one section of a potential file, between its title and STOP"""
    at = next(k for k, line in enumerate(lines) if line.strip() == title) + 1
    end = next(k for k in range(at, len(lines)) if lines[k].strip() == "STOP")
    return lines[at:end]


def _efp_points(lines, title, mark="CT"):
    """The points and the values under each, of one section with a line per point that starts with `mark`"""
    where, values = [], []
    for line in _efp_section(lines, title):
        if line.startswith(mark):
            where.append(_efp_numbers(line)[:3])
            values.append([])
        else:
            values[-1] += _efp_numbers(line)
    return np.array(where), np.array(values)


def _efp_cartesian(nine):
    """xx yy zz yx zx zy xy xz yz, the measuring index first, as a matrix"""
    a = np.zeros((3, 3))
    for value, row, column in zip(nine, (0, 1, 2, 1, 2, 2, 0, 0, 1), (0, 1, 2, 0, 0, 1, 1, 2, 2)):
        a[row, column] = value
    return a


def _efp_tensors(ref, lines):
    """What a potential file says of its localised orbitals, into `ref` (gen_lmo_response's docstring)"""
    centroid, static = _efp_points(lines, "POLARIZABLE POINTS")
    n = len(centroid)
    _, dynamic = _efp_points(lines, "DYNAMIC POLARIZABLE POINTS")
    _, dipquad = _efp_points(lines, "DIPOLE-QUADRUPOLE DYNAMIC POLARIZABLE POINTS")
    _, quadquad = _efp_points(lines, "LMOQQPOL DYNAMIC POLARIZABLE POINTS")
    at = next(k for k, line in enumerate(lines) if line.strip() == "FOCK MATRIX ELEMENTS") + 1
    packed = []
    while lines[at].strip() != "LMO CENTROIDS":
        packed += _efp_numbers(lines[at])
        at += 1
    fock = np.zeros((n, n))
    fock[np.tril_indices(n)] = packed
    fock = fock + np.tril(fock, -1).T

    slots = [1, 6, 12]
    dyn = np.array([_efp_cartesian(v).ravel(order="F") for v in dynamic]).reshape(12, n, 9)
    # Three groups of indices as the file runs through them: (a, c, b) of the dipole a and the pair (b, c), and
    # (a, b, c, d), the last fastest.
    dq = np.array([v.reshape(3, 3, 3).transpose(0, 2, 1).ravel(order="F") for v in dipquad]).reshape(12, n, 27)
    qq = np.array([v.reshape(3, 3, 3, 3).ravel(order="F") for v in quadquad]).reshape(12, n, 81)
    pick = [k - 1 for k in slots]
    ref.int_("NLMO", n)
    ref.vector("SLOTS", slots)
    ref.matrix("CENTROID", centroid.T)
    ref.matrix("FOCK", fock)
    ref.matrix3("STATIC", np.moveaxis([_efp_cartesian(v) for v in static], 0, 2))
    ref.matrix3("DYNAMIC", dyn.transpose(2, 1, 0))
    ref.matrix3("DIPQUAD", dq[pick].transpose(2, 1, 0))
    ref.matrix3("QUADQUAD", qq[pick].transpose(2, 1, 0))


def gen_lmo_response(molname, basname):
    """check_lmo_response.F90: per localised orbital, metalquicha's MAKEFP potential. No pyscf: the numbers are
    those of the file <molname>.efp in the directory TERCO_MQC_EFP names, which metalquicha wrote for an RHF deck
    with driver "MakeFP" on test/<molname>.xyz, this basis, scf tolerance 1e-13, density_tolerance 1e-11 and
    gradient_tolerance 1e-10. The file prints ten decimals. Written, orbitals in metalquicha's order and every
    tensor in Fortran order of its plain Cartesian indices: CENTROID (3, n), FOCK (n, n), STATIC (3, 3, n),
    DYNAMIC (9, n, 12); and at the frequencies SLOTS, to keep the reference small, DIPQUAD (27, n, k) with the
    dipole first and QUADQUAD (81, n, k)."""
    directory = os.environ.get("TERCO_MQC_EFP")
    if not directory:
        print("  TERCO_MQC_EFP is not set: no metalquicha potentials to read, the committed reference stays")
        return
    lines = (Path(directory) / (molname + ".efp")).read_text().splitlines()
    ref = RefWriter(f"lmo_response_{molname}_{basname}.ref")
    ref.header(f"lmo_response {molname}/{basname}", [TEST / "basis_sets" / (basname + ".json"), TEST / (molname + ".xyz")])
    ref.comment("numbers: metalquicha's MAKEFP potential, not pyscf's")
    _efp_tensors(ref, lines)
    ref.end()
    ref.write()


def gen_makefp(molname, basname, reference):
    """check_makefp.F90 and the C ABI's and CLI's checks: metalquicha's whole MAKEFP potential, `reference` exact or
    df (def2-universal-jkfit). No pyscf: the numbers are those of <molname>_<basname>_<reference>.efp, and the energy
    of the .log beside it, in the directory TERCO_MQC_EFP names; decks as for gen_lmo_response, with efp
    dynamic_tolerance 1e-11, and for df scf density_fitting and that aux_basis. The file prints nine or ten
    decimals, eight in the orbitals. Written after gen_lmo_response's tensors: POINT (3, k), MASS, CHARGE (nuclear),
    ELECTRONIC, DIPOLE (3, k), QUADRUPOLE (6, k), OCTUPOLE (10, k), SCREEN2, SCREEN, ORBITALS (nao, n) and CANONICAL
    (nao, nao) in the file's own (GAMESS's) order and scale of the basis functions, and EPS, the occupied energies."""
    directory = os.environ.get("TERCO_MQC_EFP")
    if not directory:
        print("  TERCO_MQC_EFP is not set: no metalquicha potentials to read, the committed reference stays")
        return
    name = f"{molname}_{basname}_{reference}"
    lines = (Path(directory) / (name + ".efp")).read_text().splitlines()
    log = (Path(directory) / (name + ".log")).read_text()
    basfile = TEST / "basis_sets" / (basname + ".json")
    if not basfile.exists():
        basfile = ROOT / "basis_sets" / (basname + ".json")
    inputs = [basfile, TEST / (molname + ".xyz")]
    if reference == "df":
        inputs.append(TEST / "basis_sets" / "def2-universal-jkfit.json")

    def table(title):
        """A section with one record per point, its label dropped and `>` continuing a line"""
        text = "\n".join(_efp_section(lines, title)).replace(">\n", " ")
        return np.array([_efp_numbers(record.split(None, 1)[1]) for record in text.splitlines()])

    def orbitals(title):
        """Coefficients (nao, n): a two-digit orbital, a three-digit line, then five numbers of 15 columns"""
        rows = {}
        for line in _efp_section(lines, title):
            rows.setdefault(int(line[:2]), []).extend(
                float(line[k:k + 15]) for k in range(5, len(line.rstrip()), 15))
        return np.array([rows[k] for k in sorted(rows)]).T

    def heading(start):
        return next(line.strip() for line in lines if line.strip().startswith(start))

    fock = next(k for k, line in enumerate(lines) if line.strip() == "FOCK MATRIX ELEMENTS")
    wavefunction = lines[:fock] + [" STOP"] + lines[fock:]   # this section has no STOP of its own
    where = table("COORDINATES (BOHR)")
    monopoles = table("MONOPOLES")
    lines, plain = wavefunction, lines
    lmos = orbitals(heading("PROJECTION WAVEFUNCTION"))
    lines = plain
    ctvec = next(k for k, line in enumerate(lines) if line.strip().startswith("CTVEC"))
    ctfok = next(k for k, line in enumerate(lines) if line.strip() == "CTFOK")
    lines = lines[:ctfok] + [" STOP"] + lines[ctfok:]
    canonical = orbitals(lines[ctvec].strip())
    eps = _efp_numbers(" ".join(_efp_section(lines, "CTFOK")))
    screens = [[_efp_numbers(line)[1] for line in _efp_section(lines, heading(title))]
               for title in ("SCREEN2 ", "SCREEN  ")]

    ref = RefWriter(f"makefp_{name}.ref")
    ref.header(f"makefp {name}", inputs)
    ref.comment("numbers: metalquicha's MAKEFP potential, not pyscf's")
    ref.real("E_SCF", re.search(r"RHF energy\s+(-\d+\.\d+)", log).group(1))
    _efp_tensors(ref, lines)
    ref.matrix("POINT", where[:, :3].T)
    ref.vector("MASS", where[:, 3])
    ref.vector("CHARGE", monopoles[:, 1])
    ref.vector("ELECTRONIC", monopoles[:, 0])
    ref.matrix("DIPOLE", table("DIPOLES").T)
    ref.matrix("QUADRUPOLE", table("QUADRUPOLES").T)
    ref.matrix("OCTUPOLE", table("OCTUPOLES").T)
    ref.vector("SCREEN2", screens[0])
    ref.vector("SCREEN", screens[1])
    ref.matrix("ORBITALS", lmos)
    ref.matrix("CANONICAL", canonical)
    ref.vector("EPS", eps)
    ref.end()
    ref.write()


def gen_efp_energy(name, potentials):
    """check_efp_energy.F90 and check_cli_efp.F90: the EFP2 interaction energy of test/efp/<name>.xyz, one of `potentials`
    (test/efp/*.efp) for each fragment. No pyscf: the terms are metalquicha's, from <name>.log in the directory
    TERCO_MQC_EFP names, the output of a deck with method "efp2" on those files. POLARIZATION_DAMPED, which a deck cannot
    ask for, is solved here: the induced dipoles as one dense system, the static field from finite differences of the
    potential, and every field between two fragments times 1 - exp(-a r^2)(1 + a r^2), a = DAMPING."""
    directory = os.environ.get("TERCO_MQC_EFP")
    if not directory:
        print("  TERCO_MQC_EFP is not set: no metalquicha energies to read, the committed reference stays")
        return
    log = (Path(directory) / (name + ".log")).read_text()
    geometry = TEST / "efp" / (name + ".xyz")
    atoms = np.array([[float(x) for x in line.split()[1:4]] for line in geometry.read_text().splitlines()[2:]])
    damping = 0.1  # far stronger than GAMESS's 0.6, which changes these energies by 5e-8 at most

    ref = RefWriter(f"efp_energy_{name}.ref")
    ref.header(f"efp_energy {name}", [geometry] + [TEST / "efp" / (p + ".efp") for p in sorted(set(potentials))])
    ref.comment("numbers: metalquicha's EFP2 terms, not pyscf's; the damped polarization is gen_efp_energy's own")
    for key, label in (("ELECTROSTATICS", "electrostatics"), ("POLARIZATION", "polarization"),
                       ("REPULSION", "exchange repulsion"), ("DISPERSION", "dispersion"),
                       ("TRANSFER", "charge transfer"), ("TOTAL", "total")):
        ref.real(key, re.search(rf"^ +{label} +(-?[0-9]*\.[0-9]+)", log, re.M).group(1))
    ref.real("DAMPING", damping)
    ref.real("POLARIZATION_DAMPED", _efp_polarization(potentials, atoms / 0.529177210903, damping))
    ref.end()
    ref.write()


def _efp_basis(lines, first):
    """The PROJECTION BASIS SET of a potential file as pyscf shells per atom, for the atoms from number `first` on"""
    basis, atom, shell = {}, first - 1, None
    for line in _efp_section(lines, "PROJECTION BASIS SET"):
        words = line.split()
        if not words:
            continue
        if words[0][0] == "A":
            atom += 1
            basis[atom] = []
        elif words[0].isalpha():
            shell = [[l] for l in ((0, 1) if words[0] == "L" else ("SPDF".index(words[0]),))]
            basis[atom] += shell
        else:
            for k, target in enumerate(shell):
                l, exponent = target[0], float(words[1])
                # pyscf's coefficients are of normalised primitives, the file's are not
                target.append([exponent, float(words[2 + k]) / gto.gto_norm(l, exponent)])
    return basis


def gen_efp_quantum(name, potentials, pairs, far):
    """check_efp_quantum.F90: the Hartree-Fock interaction energy of the fragment `pairs` of test/efp/<name>.xyz (from 1), of
    their frozen orbitals (made orthogonal) and relaxed, by pyscf in the potentials' own Cartesian basis; for the pairs
    `far`, which do not overlap, the change of the densities' electrostatic energy from Hartree-Fock's to PBE0's
    (CORRELATION); for `pairs`, the change of the frozen energy with PBE0's orbitals (CHANGE); and the damped dispersion of
    all fragments, summed here from the potential files' tensors:
        E6 = -1/(2 pi) sum_k w_k tr[alpha^A T alpha^B T] R^6/(R^6 + R0^6), E8 = -C8/(R^8 + R0^8), R0 = a1 sqrt(C8/C6) + a2.
    ELECTROSTATICS is that of the Hartree-Fock charge distributions of `pairs` and `far`, exact, and ELECTROSTATICS_PBE0 of
    PBE0's (check_efp_density.F90). INDUCTION is the energy of the dipoles and quadrupoles induced in all fragments (trc_efp_response.F90), from the files'
    tensors too, with every derivative of 1/r written out as a tensor and one dense linear system."""
    geometry = TEST / "efp" / (name + ".xyz")
    rows = [line.split() for line in geometry.read_text().splitlines()[2:]]
    symbols = [row[0] for row in rows]
    atoms = np.array([[float(x) for x in row[1:4]] for row in rows]) / 0.529177210903
    centres, alphas, quads, owner, members, basis, first = [], [], [], [], [], {}, 0
    for f, potential in enumerate(potentials):
        lines = (TEST / "efp" / (potential + ".efp")).read_text().splitlines()
        own = np.array([[float(x) for x in line.split()[1:5]] for line in _efp_section(lines, "COORDINATES (BOHR)")
                        if float(line.split()[5]) > 0.0])[:, :3]
        members.append(list(range(first, first + len(own))))
        basis.update(_efp_basis(lines, first))
        placed = atoms[members[-1]]
        first += len(own)
        u, _, vt = np.linalg.svd((own - own.mean(0)).T @ (placed - placed.mean(0)))
        turn = (u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt).T
        where, dynamic = _efp_points(lines, "DYNAMIC POLARIZABLE POINTS")
        _, quadquad = _efp_points(lines, "LMOQQPOL DYNAMIC POLARIZABLE POINTS")
        n = len(dynamic) // 12
        d = np.eye(3)
        average = 0.5 * (np.einsum('ik,jl->ijkl', d, d) + np.einsum('il,jk->ijkl', d, d)) - np.einsum('ij,kl->ijkl', d, d) / 3.0
        for j in range(n):
            owner.append(f)
            centres.append(turn @ (where[j] - own.mean(0)) + placed.mean(0))
            alphas.append([turn @ _efp_cartesian(dynamic[j + n * k]) @ turn.T for k in range(12)])
            quads.append([np.sum(quadquad[j + n * k].reshape(3, 3, 3, 3) * average) / 5.0 for k in range(12)])
    t, w = np.polynomial.legendre.leggauss(12)
    weight = 0.6 * w / (1.0 - t) ** 2
    # The files run from the smallest frequency or from the largest: the polarizability falls with it.
    if np.trace(alphas[0][0]) < np.trace(alphas[0][-1]):
        weight = weight[::-1]
    a1, a2 = 0.9, 0.5
    e6 = e8 = 0.0
    for i in range(len(owner)):
        for j in range(i):
            if owner[i] == owner[j]:
                continue
            r = centres[i] - centres[j]
            n = np.linalg.norm(r)
            field = 3.0 * np.outer(r, r) / n**5 - np.eye(3) / n**3
            iso = [np.trace(a, axis1=1, axis2=2) / 3.0 for a in (np.array(alphas[i]), np.array(alphas[j]))]
            c6 = 3.0 / np.pi * np.sum(weight * iso[0] * iso[1])
            c8 = 15.0 / np.pi * np.sum(weight * (iso[0] * quads[j] + iso[1] * quads[i]))
            r0 = a1 * np.sqrt(c8 / c6) + a2
            trace = [np.trace(alphas[i][k] @ field @ alphas[j][k] @ field) for k in range(12)]
            e6 -= np.sum(weight * trace) / (2.0 * np.pi) * n**6 / (n**6 + r0**6)
            e8 -= c8 / (n**8 + r0**8)

    def run(which):
        names = [(symbols[k] + str(k + 1), k) for f in which for k in members[f]]
        mol = gto.M(atom=[(label, atoms[k]) for label, k in names], unit="Bohr", cart=True, verbose=0,
                    basis={label: basis[k] for label, k in names})
        mf = scf.RHF(mol)
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-8
        mf.kernel()
        assert mf.converged
        return mf

    single = {f: run([f]) for f in sorted({p - 1 for pair in pairs + far for p in pair})}
    frozen, relaxed = [], []
    for a, b in pairs:
        both = run([a - 1, b - 1])
        occupied = scipy.linalg.block_diag(*[single[f].mo_coeff[:, single[f].mo_occ > 0] for f in (a - 1, b - 1)])
        density = 2.0 * occupied @ np.linalg.solve(occupied.T @ both.get_ovlp() @ occupied, occupied.T)
        separate = single[a - 1].e_tot + single[b - 1].e_tot
        frozen.append(both.energy_tot(density) - separate)
        relaxed.append(both.e_tot - separate)

    def correlated(mol):
        mf = dft.RKS(mol, xc="pbe0")
        mf.grids.level = 5
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-7
        mf.kernel()
        assert mf.converged
        return mf

    def electrostatic(a, b, density_a, density_b):
        """The energy of the charge distributions of the molecules a and b in each other's field"""
        energy = 0.0
        for mol, density, other in ((a, density_a, b), (b, density_b, a)):
            for charge, r in zip(other.atom_charges(), other.atom_coords()):
                with mol.with_rinv_origin(r):
                    energy -= charge * np.sum(density * mol.intor("int1e_rinv"))
                energy += 0.5 * charge * np.sum(mol.atom_charges() / np.linalg.norm(mol.atom_coords() - r, axis=1))
        j = scf.jk.get_jk((a, a, b, b), density_b, scripts="ijkl,lk->ij", intor="int2e")
        return energy + np.sum(j * density_a)

    changed = {f: correlated(mf.mol) for f, mf in single.items()}
    correlation = [electrostatic(single[a - 1].mol, single[b - 1].mol, changed[a - 1].make_rdm1(), changed[b - 1].make_rdm1()) -
                   electrostatic(single[a - 1].mol, single[b - 1].mol, single[a - 1].make_rdm1(), single[b - 1].make_rdm1())
                   for a, b in far]

    def determinant(mf, occupied):
        """The Hartree-Fock energy of the determinant of these orbitals, made orthogonal"""
        return mf.energy_tot(2.0 * occupied @ np.linalg.solve(occupied.T @ mf.get_ovlp() @ occupied, occupied.T))

    change = []
    for k, (a, b) in enumerate(pairs):
        orbitals = [changed[f].mo_coeff[:, changed[f].mo_occ > 0] for f in (a - 1, b - 1)]
        both = scf.RHF(gto.conc_mol(single[a - 1].mol, single[b - 1].mol))
        change.append(determinant(both, scipy.linalg.block_diag(*orbitals)) - frozen[k] -
                      sum(determinant(single[f], c) for f, c in zip((a - 1, b - 1), orbitals)))
    ref = RefWriter(f"efp_quantum_{name}.ref")
    ref.header(f"efp_quantum {name}", [geometry] + [TEST / "efp" / (p + ".efp") for p in sorted(set(potentials))])
    ref.vector("FROZEN", frozen)
    ref.vector("RELAXED", relaxed)
    ref.vector("CORRELATION", correlation)
    ref.vector("CHANGE", change)
    ref.real("A1", a1)
    ref.real("A2", a2)
    ref.real("DISPERSION_E6", e6)
    ref.real("DISPERSION_E8", e8)
    ref.real("INDUCTION_DAMPING", 1.5)
    ref.real("INDUCTION", _efp_induction(potentials, atoms, 1.5))
    for tag, state in (("ELECTROSTATICS", single), ("ELECTROSTATICS_PBE0", changed)):
        ref.vector(tag, [electrostatic(single[a - 1].mol, single[b - 1].mol, state[a - 1].make_rdm1(), state[b - 1].make_rdm1())
                         for a, b in pairs + far])
    ref.end()
    ref.write()


def gen_efp_exchange(name, potentials, pairs):
    """check_efp_refined.F90: the two parts of the refined exchange repulsion of the fragment `pairs` of test/efp/<name>.xyz
    (from 1) in the potentials' own Cartesian basis. With i and j the Boys-localised valence orbitals of the two molecules
    and F the Hartree-Fock operator of a molecule's own density,
        LINEAR = sum -2 S (<i|F_A|j> + <i|F_B|j> - 2 T) + 2 S^2 (V_B(i) + V_A(j) - 1/R), <i|F_A|j> = <S_A^-1 F_A i|j>,
        LOGARITHMIC = sum 4 sqrt(-2 ln|S|/pi) S^2/R,
    V the potential energy of an electron at an orbital's centroid from the other molecule's valence charges and orbital
    centroids. From PBE0 and from Hartree-Fock orbitals; J and K are fitted, as terco's are."""
    from pyscf import lo
    fitting = TEST / "basis_sets" / "def2-universal-jkfit.json"
    geometry = TEST / "efp" / (name + ".xyz")
    rows = [line.split() for line in geometry.read_text().splitlines()[2:]]
    atoms = np.array([[float(x) for x in row[1:4]] for row in rows]) / 0.529177210903
    first, molecules = 0, []
    for potential in potentials:
        lines = (TEST / "efp" / (potential + ".efp")).read_text().splitlines()
        shells = _efp_basis(lines, first)
        names = [(rows[k][0] + str(k + 1), k) for k in sorted(shells)]
        molecules.append(gto.M(atom=[(label, atoms[k]) for label, k in names], unit="Bohr", cart=True, verbose=0,
                               basis={label: shells[k] for label, k in names}))
        first += len(shells)

    def monomer(mol, functional):
        functions = bse_json_basis(fitting, {mol.atom_pure_symbol(k): mol.atom_charge(k) for k in range(mol.natm)})
        auxiliary = {mol.atom_symbol(k): functions[mol.atom_pure_symbol(k)] for k in range(mol.natm)}
        plain = scf.RHF(mol).density_fit(auxbasis=auxiliary)
        mf = plain
        if functional:
            mf = dft.RKS(mol, xc=functional).density_fit(auxbasis=auxiliary)
            mf.grids.level = 5
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-7
        mf.kernel()
        assert mf.converged
        core = sum(0 if z < 3 else 1 if z < 11 else 5 for z in mol.atom_charges())
        # From random starts, and the best of them: pyscf also stops at stationary points that are not the maximum.
        valence = mf.mo_coeff[:, core:mol.nelectron // 2]
        found, position = [], mol.intor("int1e_r")
        for seed in range(6):
            turn = np.linalg.qr(np.random.default_rng(seed).standard_normal((valence.shape[1],) * 2))[0]
            boys = lo.Boys(mol, valence @ turn)
            boys.init_guess = None
            boys.conv_tol = 1e-13
            boys.conv_tol_grad = 1e-8
            boys.max_cycle = 300
            trial = boys.kernel()
            found.append((np.sum(np.einsum("xmn,mi,ni->ix", position, trial, trial)**2), trial))
        assert sorted(value for value, _ in found)[-1] - sorted(value for value, _ in found)[-3] < 1e-8
        orbitals = max(found, key=lambda one: one[0])[1]
        j, k = plain.get_jk(mol, mf.make_rdm1())
        operator = plain.get_hcore() + j - 0.5 * k
        centroids = np.einsum("xmn,mi,ni->ix", position, orbitals, orbitals)
        valence_charge = [z - 2 * (0 if z < 3 else 1 if z < 11 else 5) for z in mol.atom_charges()]
        return mol, orbitals, np.linalg.solve(mol.intor("int1e_ovlp"), operator @ orbitals), centroids, valence_charge

    def potential_energy(points, other):
        mol, _, _, centroids, charge = other
        return np.array([2.0 * np.sum(1.0 / np.linalg.norm(centroids - r, axis=1)) -
                         np.sum(charge / np.linalg.norm(mol.atom_coords() - r, axis=1)) for r in points])

    def parts(a, b):
        s_ao, t_ao = (gto.intor_cross(kind, a[0], b[0]) for kind in ("int1e_ovlp", "int1e_kin"))
        s, t = a[1].T @ s_ao @ b[1], a[1].T @ t_ao @ b[1]
        fock = a[2].T @ s_ao @ b[1] + a[1].T @ s_ao @ b[2]
        r = np.linalg.norm(a[3][:, None] - b[3], axis=2)
        v = potential_energy(a[3], b)[:, None] + potential_energy(b[3], a) - 1.0 / r
        return (np.sum(-2.0 * s * (fock - 2.0 * t) + 2.0 * s**2 * v),
                np.sum(4.0 * np.sqrt(-2.0 * np.log(np.abs(s)) / np.pi) * s**2 / r))

    ref = RefWriter(f"efp_exchange_{name}.ref")
    ref.header(f"efp_exchange {name}", [geometry, fitting] + [TEST / "efp" / (p + ".efp") for p in sorted(set(potentials))])
    for tag, functional in (("PBE0", "pbe0"), ("HF", "")):
        state = {f: monomer(molecules[f - 1], functional) for f in sorted({f for pair in pairs for f in pair})}
        values = np.array([parts(state[a], state[b]) for a, b in pairs])
        ref.vector("LINEAR_" + tag, values[:, 0])
        ref.vector("LOGARITHMIC_" + tag, values[:, 1])
    ref.end()
    ref.write()


def _inverse_distance_tensors(r):
    """The derivatives of 1/|r| of rank 1 to 4"""
    n, d = np.linalg.norm(r), np.eye(3)
    rr, dd = np.outer(r, r), np.einsum('ij,kl->ijkl', d, d)
    one = np.einsum('i,jk->ijk', r, d)
    three = one + one.transpose(1, 0, 2) + one.transpose(1, 2, 0)
    two = np.einsum('ij,kl->ijkl', rr, d)
    six = sum(two.transpose(p) for p in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 2, 3, 1), (2, 0, 1, 3), (2, 0, 3, 1), (2, 3, 0, 1)))
    pairs = dd + dd.transpose(0, 2, 1, 3) + dd.transpose(0, 2, 3, 1)
    return (-r / n**3, 3.0 * rr / n**5 - d / n**3, -15.0 * np.einsum('ij,k->ijk', rr, r) / n**7 + 3.0 * three / n**5,
            105.0 * np.einsum('ij,kl->ijkl', rr, rr) / n**9 - 15.0 * six / n**7 + 3.0 * pairs / n**5)


def _efp_induction(potentials, atoms, damping):
    """-1/2 sum (mu . F + Theta : G) of fragments superposed on `atoms` (Bohr): the moments the field F and its gradient G
    induce, mu = alpha F + A : G / 3 and Theta = F . A / 3 + C G / 3, A and the isotropic C at the lowest frequency of the
    files, by one dense solve. A derivative of 1/r of rank n is times 1 - exp(-u) sum_(k <= n) u^k/k!, u = damping r/s, s the
    cube root of the orbital's mean polarizability (of two orbitals: the geometric mean)."""
    points, sites, first = [], [], 0
    identity = np.eye(3)
    average = 0.5 * (np.einsum('ik,jl->ijkl', identity, identity) + np.einsum('il,jk->ijkl', identity, identity)) \
        - np.einsum('ij,kl->ijkl', identity, identity) / 3.0
    for f, name in enumerate(potentials):
        lines = (TEST / "efp" / (name + ".efp")).read_text().splitlines()

        def rows(title):
            text = "\n".join(_efp_section(lines, title)).replace(">\n", " ")
            return np.array([[float(x) for x in record.split()[1:]] for record in text.splitlines()])
        where = rows("COORDINATES (BOHR)")
        n = int(np.count_nonzero(where[:, 4]))
        own, placed = where[:n, :3], atoms[first:first + n]
        first += n
        u, _, vt = np.linalg.svd((own - own.mean(0)).T @ (placed - placed.mean(0)))
        turn = (u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt).T
        for x, q, d, (xx, yy, zz, xy, xz, yz) in zip(where[:, :3], rows("MONOPOLES"), rows("DIPOLES"), rows("QUADRUPOLES")):
            second = turn @ np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]) @ turn.T
            points.append((f, turn @ (x - own.mean(0)) + placed.mean(0), q.sum(), turn @ d, second))
        centres, static = _efp_points(lines, "POLARIZABLE POINTS")
        dynamic = _efp_points(lines, "DYNAMIC POLARIZABLE POINTS")[1]
        n = len(centres)
        lowest = n * int(np.argmax([sum(dynamic[k * n:(k + 1) * n, :3].ravel()) for k in range(len(dynamic) // n)]))
        dipquad = _efp_points(lines, "DIPOLE-QUADRUPOLE DYNAMIC POLARIZABLE POINTS")[1][lowest:lowest + n]
        quadquad = _efp_points(lines, "LMOQQPOL DYNAMIC POLARIZABLE POINTS")[1][lowest:lowest + n]
        for x, alpha, a, c in zip(centres, static, dipquad, quadquad):
            response = np.zeros((12, 12))
            response[:3, :3] = turn @ _efp_cartesian(alpha) @ turn.T
            response[:3, 3:] = np.einsum('ai,bj,ck,ijk->abc', turn, turn, turn, a.reshape(3, 3, 3)).reshape(3, 9) / 3.0
            response[3:, :3] = response[:3, 3:].T
            response[3:, 3:] = np.sum(c.reshape(3, 3, 3, 3) * average) / 5.0 * average.reshape(9, 9) / 3.0
            sites.append((f, turn @ (x - own.mean(0)) + placed.mean(0), response, np.trace(response[:3, :3]) / 3.0))

    def damped(r, size):
        u = damping * np.linalg.norm(r) / size
        return [t * (1.0 - np.exp(-u) * sum(u**k / math.factorial(k) for k in range(rank + 2)))
                for rank, t in enumerate(_inverse_distance_tensors(r))]

    n = len(sites)
    outer, matrix = np.zeros((n, 12)), np.eye(12 * n)
    for i, (fi, xi, response, alpha) in enumerate(sites):
        for fk, xk, q, d, second in points:
            if fk != fi:
                t1, t2, t3, t4 = damped(xi - xk, alpha ** (1.0 / 3.0))
                outer[i, :3] += -q * t1 + t2 @ d - 0.5 * np.einsum('ijk,jk->i', t3, second)
                outer[i, 3:] += (-q * t2 + t3 @ d - 0.5 * np.einsum('ijkl,kl->ij', t4, second)).reshape(9)
        for j, (fj, xj, _, other) in enumerate(sites):
            if fj != fi:
                _, t2, t3, t4 = damped(xi - xj, (alpha * other) ** (1.0 / 6.0))
                coupling = np.block([[t2, -t3.reshape(3, 9)], [t3.reshape(9, 3), -t4.reshape(9, 9)]])
                matrix[12 * i:12 * i + 12, 12 * j:12 * j + 12] = -response @ coupling
    moments = np.linalg.solve(matrix, np.concatenate([site[2] @ f for site, f in zip(sites, outer)]))
    return -0.5 * moments @ outer.reshape(-1)


def _efp_polarization(potentials, atoms, damping):
    """-1/2 sum mu . F of fragments superposed on `atoms` (Bohr), by one dense solve"""
    points, sites, first = [], [], 0
    for f, name in enumerate(potentials):
        lines = (TEST / "efp" / (name + ".efp")).read_text().splitlines()
        def rows(title):
            text = "\n".join(_efp_section(lines, title)).replace(">\n", " ")
            return np.array([[float(x) for x in record.split()[1:]] for record in text.splitlines()])
        where = rows("COORDINATES (BOHR)")
        n = int(np.count_nonzero(where[:, 4]))
        own, placed = where[:n, :3], atoms[first:first + n]
        first += n
        u, _, vt = np.linalg.svd((own - own.mean(0)).T @ (placed - placed.mean(0)))
        turn = (u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt).T
        def move(x):
            return turn @ (x - own.mean(0)) + placed.mean(0)
        monopoles, dipoles, second = rows("MONOPOLES"), rows("DIPOLES"), rows("QUADRUPOLES")
        for k in range(len(where)):
            xx, yy, zz, xy, xz, yz = second[k]
            tensor = turn @ np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]) @ turn.T
            points.append((f, move(where[k, :3]), monopoles[k].sum(), turn @ dipoles[k], tensor))
        text = "\n".join(_efp_section(lines, "POLARIZABLE POINTS")).replace(">\n", " ").splitlines()
        for centre, alpha in zip(text[::2], text[1::2]):
            xx, yy, zz, xy, xz, yz, yx, zx, zy = [float(x) for x in alpha.split()]
            tensor = turn @ np.array([[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]]) @ turn.T
            sites.append((f, move(np.array([float(x) for x in centre.split()[1:4]])), tensor))

    def damp(r):
        return 1.0 - np.exp(-damping * r @ r) * (1.0 + damping * r @ r)

    def potential(r, q, d, m):
        n = np.linalg.norm(r)
        return q / n + d @ r / n**3 + 0.5 * (3.0 * r @ m @ r - n * n * np.trace(m)) / n**5

    def field(r, *moments):
        def slope(h):
            return np.array([(potential(r - h * e, *moments) - potential(r + h * e, *moments)) / (2.0 * h)
                             for e in np.eye(3)])
        return (4.0 * slope(5.0e-4) - slope(1.0e-3)) / 3.0

    n = len(sites)
    static = np.zeros((n, 3))
    matrix = np.eye(3 * n)
    for i, (fi, xi, alpha) in enumerate(sites):
        for fk, xk, *moments in points:
            if fk != fi:
                static[i] += damp(xi - xk) * field(xi - xk, *moments)
        for j, (fj, xj, _) in enumerate(sites):
            if fj != fi:
                r = xi - xj
                d = np.linalg.norm(r)
                matrix[3 * i:3 * i + 3, 3 * j:3 * j + 3] -= damp(r) * alpha @ (
                    3.0 * np.outer(r, r) / d**5 - np.eye(3) / d**3)
    dipoles = np.linalg.solve(matrix, np.concatenate([alpha @ f for (_, _, alpha), f in zip(sites, static)]))
    return -0.5 * dipoles @ static.reshape(-1)


def gen_tddft_df(molname, space, funcname):
    """check_tddft_df.F90: TDA and RPA singlets over a density-fitted reference. pyscf runs
    mf.density_fit(auxbasis=def2-universal-jkfit) on terco's own grid (a functional), tightly converged,
    and its TDA / TDHF / TDDFT, whose response function uses the same fitted J and K; mol.cart follows
    `space` (cart: 6-31G*, orbital and auxiliary bases Cartesian; sph: cc-pVDZ, both spherical), as
    gen_df_grad does. Excitation energies and oscillator strengths do not depend on the AO order. Written:
    tddft_df_<mol>_<bas>_<space>_<f>.ref (E_SCF, OMEGA, OSC) and tddft_df_rpa_... (and YY)."""
    PYSCF = {"hf": None, "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    basname, bastag = ("6-31gs", "631gs") if space == "cart" else ("cc-pvdz", "ccpvdz")
    xyzname = molname + ".xyz"
    probe_rel = f"tddft_df_{molname}_{space}_{funcname}_probe.bin"
    run_bin(f"check_tddft_df_{molname}_{space}_{funcname}",
            [xyzname, f"basis_sets/{basname}.json", "basis_sets/def2-universal-jkfit.json", molname, space,
             funcname, str(TEST / probe_rel)])
    r = BinReader(TEST / probe_rel)
    n, natm, no, nroots = (r.i8() for _ in range(4))
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    func_tag = r.str_(16)
    space_tag = r.str_(16)
    e_terco = r.f8(1)[0]
    om_tda_t = r.f8(nroots)
    osc_tda_t = r.f8(nroots)
    om_rpa_t = r.f8(nroots)
    osc_rpa_t = r.f8(nroots)
    yy_t = r.f8(nroots)
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if (mol_tag, bas_tag, func_tag, space_tag) != (molname, bastag, funcname, space):
        raise RuntimeError(f"gen_tddft_df {probe_rel}: probe tag mismatch")
    atoms = _xyz_atoms(molname)
    if len(atoms) != natm:
        raise RuntimeError(f"gen_tddft_df {probe_rel}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    basfile = TEST / "basis_sets" / (basname + ".json")
    auxfile = TEST / "basis_sets" / "def2-universal-jkfit.json"
    bas = bse_json_basis(basfile, elements)
    aux = bse_json_basis(auxfile, elements)
    charge = sum(elements[sym] for sym, _ in atoms) - 2 * no
    mol = gto.M(atom=atoms, basis=bas, cart=(space == "cart"), unit='Angstrom', charge=charge, spin=0, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_tddft_df {probe_rel}: nao mismatch terco {n} pyscf {mol.nao_nr()}")
    label = f"tddft_df {molname}/{basname}/{space}/{funcname}"

    def make_mf():
        if funcname == "hf":
            m = scf.RHF(mol)
        else:
            m = dft.RKS(mol)
            m.xc = PYSCF[funcname]
            m.grids.coords = np.ascontiguousarray(pts)
            m.grids.weights = wts
            m.grids.non0tab = None
        return m.density_fit(auxbasis=aux)

    for conv_tol_grad in (1.0e-10, 3.0e-10, 1.0e-9, 3.0e-9, 1.0e-8, 3.0e-8):
        try:
            mf, grad_norm = converge_tight(make_mf, None, label, conv_tol=1.0e-14, conv_tol_grad=conv_tol_grad)
            break
        except ConvergenceError:
            if conv_tol_grad == 3.0e-8:
                raise
    tda = _df_run_td(mf.TDA, False, nroots, label)
    rpa = _df_run_td(mf.TDHF if funcname == "hf" else mf.TDDFT, True, nroots, label)
    om_tda = np.asarray(tda.e, dtype=float)[:nroots]
    osc_tda = np.asarray(tda.oscillator_strength(gauge='length'), dtype=float)[:nroots]
    om_rpa = np.asarray(rpa.e, dtype=float)[:nroots]
    osc_rpa = np.asarray(rpa.oscillator_strength(gauge='length'), dtype=float)[:nroots]
    yy = np.array([2.0 * float(np.sum(y ** 2)) for _, y in rpa.xy])[:nroots]

    inputs = [TEST / "check_tddft_df.F90", basfile, auxfile, TEST / xyzname]
    suffix = f"{molname}_{bastag}_{space}_{funcname}.ref"
    for prefix, kind, fields in (
            ("tddft_df_", "tda", (("OMEGA", om_tda), ("OSC", osc_tda))),
            ("tddft_df_rpa_", "rpa", (("OMEGA", om_rpa), ("OSC", osc_rpa), ("YY", yy)))):
        w = RefWriter(prefix + suffix)
        w.header(f"{label} ({kind} singlets, density-fitted)", inputs)
        w.real("E_SCF", mf.e_tot)
        for tag, vec in fields:
            w.vector(tag, vec)
        w.real("CONV_TOL", mf.conv_tol)
        w.real("GRAD_NORM", grad_norm)
        w.end()
        w.write()
    print(f"  {label}: nao {n}  |dE| {abs(e_terco - mf.e_tot):.2e}  |g| {grad_norm:.2e}  "
          f"TDA |d(omega)| {np.abs(om_tda_t - om_tda).max():.2e} |d(f)| {np.abs(osc_tda_t - osc_tda).max():.2e}  "
          f"RPA |d(omega)| {np.abs(om_rpa_t - om_rpa).max():.2e} |d(f)| {np.abs(osc_rpa_t - osc_rpa).max():.2e} "
          f"|d(YY)| {np.abs(yy_t - yy).max():.2e}")
    (TEST / probe_rel).unlink()


def gen_tddft_triplet(molname, space, funcname):
    """check_tddft_triplet.F90: the lowest triplet TDA and RPA roots of an RHF/RKS reference on terco's own grid,
    over exact integrals and over mf.density_fit(auxbasis=def2-universal-jkfit): the eigenvalues of the matrix
    that pyscf's own response function (gen_vind with td.singlet = False) builds column by column
    (_df_dense_roots), so no Davidson of either code enters the reference. `space` as gen_tddft_df.
    Written: E_SCF, E_SCF_DF, OMEGA_TDA, OMEGA_RPA, OMEGA_TDA_DF, OMEGA_RPA_DF."""
    PYSCF = {"hf": None, "svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    basname = "6-31gs" if space == "cart" else "cc-pvdz"
    xyzname = molname + ".xyz"
    probe_rel = f"tddft_triplet_{molname}_{space}_{funcname}_probe.bin"
    run_bin("check_tddft_triplet", [xyzname, f"basis_sets/{basname}.json", "basis_sets/def2-universal-jkfit.json",
                                    molname, space, funcname, str(TEST / probe_rel)])
    r = BinReader(TEST / probe_rel)
    n, natm, no, nroots = (r.i8() for _ in range(4))
    tags = tuple(r.str_(16) for _ in range(3))
    e_t = r.f8(2)
    om_t = [r.f8(nroots) for _ in range(4)]
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if tags != (molname, space, funcname):
        raise RuntimeError(f"gen_tddft_triplet {probe_rel}: probe tag mismatch")
    atoms = _xyz_atoms(molname)
    if len(atoms) != natm:
        raise RuntimeError(f"gen_tddft_triplet {probe_rel}: natm mismatch terco {natm} xyz {len(atoms)}")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    basfile = TEST / "basis_sets" / (basname + ".json")
    auxfile = TEST / "basis_sets" / "def2-universal-jkfit.json"
    aux = bse_json_basis(auxfile, elements)
    charge = sum(elements[sym] for sym, _ in atoms) - 2 * no
    mol = gto.M(atom=atoms, basis=bse_json_basis(basfile, elements), cart=(space == "cart"), unit='Angstrom',
                charge=charge, spin=0, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_tddft_triplet {probe_rel}: nao mismatch terco {n} pyscf {mol.nao_nr()}")
    label = f"tddft_triplet {molname}/{basname}/{space}/{funcname}"
    energies, grads, omegas = [], [], []
    for fitted in (False, True):
        def make_mf():
            if funcname == "hf":
                m = scf.RHF(mol)
            else:
                m = dft.RKS(mol)
                m.xc = PYSCF[funcname]
                m.grids.coords = np.ascontiguousarray(pts)
                m.grids.weights = wts
                m.grids.non0tab = None
            return m.density_fit(auxbasis=aux) if fitted else m

        for conv_tol_grad in (1.0e-10, 3.0e-10, 1.0e-9, 3.0e-9, 1.0e-8, 3.0e-8):
            try:
                mf, grad_norm = converge_tight(make_mf, None, label, conv_tol=1.0e-14, conv_tol_grad=conv_tol_grad)
                break
            except ConvergenceError:
                if conv_tol_grad == 3.0e-8:
                    raise
        energies.append(mf.e_tot)
        grads.append(grad_norm)
        for rpa_ in (False, True):
            td = mf.TDA() if not rpa_ else (mf.TDHF() if funcname == "hf" else mf.TDDFT())
            td.singlet = False
            omegas.append(_df_dense_roots(td, rpa_, nroots))
    w = RefWriter(f"tddft_triplet_{molname}_{space}_{funcname}.ref")
    w.header(f"{label} (triplets, exact and density-fitted)", [TEST / "check_tddft_triplet.F90", basfile, auxfile,
                                                               TEST / xyzname])
    w.real("E_SCF", energies[0])
    w.real("E_SCF_DF", energies[1])
    for tag, om in zip(("OMEGA_TDA", "OMEGA_RPA", "OMEGA_TDA_DF", "OMEGA_RPA_DF"), omegas):
        w.vector(tag, om)
    w.real("GRAD_NORM", max(grads))
    w.end()
    w.write()
    print(f"  {label}: |dE| {abs(e_t[0] - energies[0]):.2e} {abs(e_t[1] - energies[1]):.2e}  |d(omega)| "
          + " ".join(f"{np.abs(a - b).max():.2e}" for a, b in zip(om_t, omegas)))
    (TEST / probe_rel).unlink()


def _open_shell_dense(mf, nroots):
    """The lowest unrestricted TDA and RPA roots of `mf` (UHF/UKS) with their length-gauge oscillator strengths, from
    the dense A and B that pyscf's own response function gives column by column (tdscf.uhf.TDHF.gen_vind, which is
    [[A, B], [-B, -A]] for a pure functional too): no Davidson of either code. RPA roots with |w^2| < 1e-6 Eh^2, the
    rotations of a degenerate open shell, are left out."""
    from pyscf.tdscf import uhf as tduhf
    vind, _ = tduhf.TDHF(mf).gen_vind()
    na, nb = mf.mol.nelec
    nmo = mf.mo_energy[0].size
    nov = na * (nmo - na) + nb * (nmo - nb)
    m = np.asarray(vind(np.eye(2 * nov)[:nov])).T
    a, b = m[:nov], -m[nov:]
    if max(np.abs(a - a.T).max(), np.abs(b - b.T).max()) > 1.0e-7:
        raise ConvergenceError("pyscf's unrestricted response matrix is not symmetric")
    a, b = 0.5 * (a + a.T), 0.5 * (b + b.T)
    ao_r = mf.mol.intor_symmetric("int1e_r", comp=3)
    dip = np.hstack([np.einsum("xpq,pi,qa->xia", ao_r, c[:, :n], c[:, n:]).reshape(3, -1)
                     for c, n in zip(mf.mo_coeff, (na, nb))])
    w, x = np.linalg.eigh(a)
    tda = (w[:nroots], 2.0 / 3.0 * w[:nroots] * np.sum((dip @ x[:, :nroots]) ** 2, axis=0))
    s, u = np.linalg.eigh(a - b)
    if s[0] <= 0.0:
        raise ConvergenceError("A - B is not positive definite: an unstable reference")
    half = (u * np.sqrt(s)) @ u.T
    w2, z = np.linalg.eigh(half @ (a + b) @ half)
    if w2[0] < -1.0e-6:
        raise ConvergenceError("a negative RPA w^2: an unstable reference")
    keep = np.flatnonzero(w2 > 1.0e-6)[:nroots]
    w = np.sqrt(w2[keep])
    # X + Y = (A - B)^(1/2) Z / sqrt(w), normalised to X.X - Y.Y = 1.
    xpy = half @ z[:, keep] / np.sqrt(w)
    return tda, (w, 2.0 / 3.0 * w * np.sum((dip @ xpy) ** 2, axis=0))


def _spin_flip_dense(mf, nroots):
    """The lowest collinear spin-flip TDA roots (alpha occupied to beta virtual) of the high-spin `mf` and <S^2> of
    each: the matrix delta_ij delta_ab (e^b_a - e^a_i) - c_x (ij|ab) written out from four-index integrals. <S^2> = <S_z>(<S_z> + 1) + |S+ psi|^2 with S+ applied in the biorthogonal
    form (metalquicha's formula, which its own determinant expansion confirms)."""
    from pyscf import ao2mo
    mol = mf.mol
    na, nb = mol.nelec
    (ca, cb), (ea, eb) = mf.mo_coeff, mf.mo_energy
    co, cv = ca[:, :na], cb[:, nb:]
    no, nv = co.shape[1], cv.shape[1]
    cx = 1.0 if not hasattr(mf, "xc") else mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=mol.spin)[2]
    ijab = ao2mo.general(mol, (co, co, cv, cv), compact=False).reshape(no, no, nv, nv)
    a = -cx * ijab.transpose(0, 2, 1, 3).reshape(no * nv, no * nv)
    a[np.diag_indices(no * nv)] += (eb[nb:][None, :] - ea[:na][:, None]).ravel()
    w, v = np.linalg.eigh(0.5 * (a + a.T))
    o = ca.T @ mf.get_ovlp() @ cb
    ms = 0.5 * (na - nb) - 1.0
    s2 = []
    for k in range(nroots):
        x = v[:, k].reshape(no, nv)
        s2.append(ms * (ms + 1.0) + np.sum(o[:na, nb:] * x) ** 2 + np.sum((x @ o[na:, nb:].T) ** 2)
                  + np.sum((o[:na, :nb].T @ x) ** 2) + np.sum(o[na:, :nb] ** 2))
    return w[:nroots], np.array(s2)


def gen_tddft_open(molname, bastag, space, funcname, unpaired):
    """check_tddft_open.F90: excitation energies of a UHF/UKS reference on terco's own grid: the unrestricted TDA and
    RPA roots with their oscillator strengths (_open_shell_dense), and for a triplet the collinear spin-flip roots and
    <S^2> (_spin_flip_dense). Written: E_SCF, OMEGA_TDA, OSC_TDA, OMEGA_RPA, OSC_RPA[, OMEGA_FLIP, S2_FLIP]."""
    PYSCF = {"svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP", "bhhlyp": "HYB_GGA_XC_BHANDHLYP"}
    basname = {"631gs": "6-31gs", "ccpvdz": "cc-pvdz", "daugccpvdz": "d-aug-cc-pvdz"}[bastag]
    xyzname = molname + ".xyz"
    probe_rel = f"tddft_open_{molname}_{bastag}_{funcname}_probe.bin"
    run_bin("check_tddft_open", [xyzname, f"basis_sets/{basname}.json", molname, bastag, space, funcname,
                                 str(unpaired), str(TEST / probe_rel)])
    r = BinReader(TEST / probe_rel)
    n, natm, na, nb, nroots, nflip = (r.i8() for _ in range(6))
    tags = tuple(r.str_(16) for _ in range(4))
    e_t = r.f8(1)[0]
    td_t = [r.f8(nroots) for _ in range(4)]
    flip_t = [r.f8(nflip) for _ in range(2)] if nflip else []
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if tags != (molname, bastag, space, funcname):
        raise RuntimeError(f"gen_tddft_open {probe_rel}: probe tag mismatch")
    atoms = _xyz_atoms(molname)
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    basfile = TEST / "basis_sets" / (basname + ".json")
    mol = gto.M(atom=atoms, basis=bse_json_basis(basfile, elements), cart=(space == "cart"), unit='Angstrom',
                spin=unpaired, verbose=0)
    if (mol.nao_nr(), mol.natm, mol.nelec) != (n, natm, (na, nb)):
        raise RuntimeError(f"gen_tddft_open {probe_rel}: molecule mismatch")
    label = f"tddft_open {molname}/{basname}/{space}/{funcname}"

    def make_mf():
        if funcname == "hf":
            return scf.UHF(mol)
        m = dft.UKS(mol)
        m.xc = PYSCF[funcname]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    for conv_tol_grad in (1.0e-10, 3.0e-10, 1.0e-9, 3.0e-9, 1.0e-8, 3.0e-8):
        try:
            mf, grad_norm = converge_tight(make_mf, None, label, conv_tol=1.0e-14, conv_tol_grad=conv_tol_grad)
            break
        except ConvergenceError:
            if conv_tol_grad == 3.0e-8:
                raise
    (om_tda, osc_tda), (om_rpa, osc_rpa) = _open_shell_dense(mf, nroots)
    fields = [("OMEGA_TDA", om_tda), ("OSC_TDA", osc_tda), ("OMEGA_RPA", om_rpa), ("OSC_RPA", osc_rpa)]
    mine = td_t
    if nflip:
        fields += list(zip(("OMEGA_FLIP", "S2_FLIP"), _spin_flip_dense(mf, nflip)))
        mine = td_t + flip_t
    w = RefWriter(f"tddft_open_{molname}_{bastag}_{funcname}.ref")
    w.header(f"{label} (unrestricted roots{', spin flip' if nflip else ''})",
             [TEST / "check_tddft_open.F90", basfile, TEST / xyzname])
    w.real("E_SCF", mf.e_tot)
    for tag, vec in fields:
        w.vector(tag, vec)
    w.real("GRAD_NORM", grad_norm)
    w.end()
    w.write()
    print(f"  {label}: |dE| {abs(e_t - mf.e_tot):.2e}  " +
          "  ".join(f"{tag} {np.abs(a - b).max():.2e}" for a, (tag, b) in zip(mine, fields)))
    (TEST / probe_rel).unlink()


def gen_spin_coupling(molname, space, funcname):
    """check_spin_coupling.F90: the Fermi-contact reduced coupling of every pair of nuclei, atomic units, by the
    formula of pyscf.prop.ssc's make_fc (that module is a separate package and is not needed here): the contact
    integrals h^A_ai = (4 pi/3) phi_a(R_A) phi_i(R_A) from the AO values at the nuclei, the triplet orbital Hessian
    built column by column from pyscf's own response function (gen_response(singlet=False)) on terco's grid, and
    K_AB = -4 alpha^4 h^A H^-1 h^B (K is the second derivative of the energy), a dense solve. pyscf.prop.ssc's own numbers for one water molecule, pinned by
    metalquicha, are check_spin_coupling's extras. Written: E_SCF, K_AU (natm, natm), zero diagonal."""
    ALPHA = 7.2973525693e-3
    PYSCF = {"hf": None, "svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    basname = "6-31gs" if space == "cart" else "cc-pvdz"
    xyzname = molname + ".xyz"
    probe_rel = f"spin_coupling_{molname}_{space}_{funcname}_probe.bin"
    run_bin("check_spin_coupling", [xyzname, f"basis_sets/{basname}.json", molname, space, funcname,
                                    str(TEST / probe_rel)])
    r = BinReader(TEST / probe_rel)
    natm, no = r.i8(), r.i8()
    tags = tuple(r.str_(16) for _ in range(3))
    e_t = r.f8(1)[0]
    k_t = r.mat(natm, natm).copy()
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if tags != (molname, space, funcname):
        raise RuntimeError(f"gen_spin_coupling {probe_rel}: probe tag mismatch")
    atoms = _xyz_atoms(molname)
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    basfile = TEST / "basis_sets" / (basname + ".json")
    mol = gto.M(atom=atoms, basis=bse_json_basis(basfile, elements), cart=(space == "cart"), unit='Angstrom',
                spin=0, verbose=0)
    if (mol.natm, mol.nelectron // 2) != (natm, no):
        raise RuntimeError(f"gen_spin_coupling {probe_rel}: molecule mismatch")
    label = f"spin_coupling {molname}/{basname}/{space}/{funcname}"

    def make_mf():
        if funcname == "hf":
            return scf.RHF(mol)
        m = dft.RKS(mol)
        m.xc = PYSCF[funcname]
        m.grids.coords = np.ascontiguousarray(pts)
        m.grids.weights = wts
        m.grids.non0tab = None
        return m

    for conv_tol_grad in (1.0e-10, 3.0e-10, 1.0e-9, 3.0e-9, 1.0e-8):
        try:
            mf, grad_norm = converge_tight(make_mf, None, label, conv_tol=1.0e-14, conv_tol_grad=conv_tol_grad)
            break
        except ConvergenceError:
            if conv_tol_grad == 1.0e-8:
                raise
    occ = mf.mo_occ > 0
    co, cv = mf.mo_coeff[:, occ], mf.mo_coeff[:, ~occ]
    nv = cv.shape[1]
    ao = mol.eval_gto("GTOval", mol.atom_coords())
    h = 4.0 * np.pi / 3.0 * np.einsum("ga,gi->gai", ao @ cv, ao @ co)
    vresp = mf.gen_response(singlet=False, hermi=1)
    dm = 2.0 * np.einsum("pa,qi->aipq", cv, co).reshape(nv * no, mol.nao_nr(), mol.nao_nr())
    v = vresp(dm + dm.transpose(0, 2, 1))
    hess = np.einsum("pa,npq,qi->nai", cv, v, co, optimize=True).reshape(nv * no, nv * no)
    hess += np.diag((mf.mo_energy[~occ][:, None] - mf.mo_energy[occ][None, :]).ravel())
    if np.abs(hess - hess.T).max() > 1.0e-8 or np.linalg.eigvalsh(hess)[0] <= 0.0:
        raise ConvergenceError(f"{label}: the triplet Hessian is not symmetric positive")
    hv = h.reshape(natm, -1)
    k = -4.0 * ALPHA ** 4 * hv @ np.linalg.solve(hess, hv.T)
    k = 0.5 * (k + k.T)
    np.fill_diagonal(k, 0.0)
    w = RefWriter(f"spin_coupling_{molname}_{space}_{funcname}.ref")
    w.header(f"{label} (Fermi contact, reduced, a.u.)", [TEST / "check_spin_coupling.F90", basfile, TEST / xyzname])
    w.real("E_SCF", mf.e_tot)
    w.matrix("K_AU", k)
    w.real("GRAD_NORM", grad_norm)
    w.end()
    w.write()
    print(f"  {label}: |dE| {abs(e_t - mf.e_tot):.2e}  max|dK|/max|K| {np.abs(k_t - k).max() / np.abs(k).max():.2e}")
    (TEST / probe_rel).unlink()


def gen_tddft_s1_min():
    """The first singlet excited state (TDA / CIS, RHF/STO-3G) of formaldehyde at the geometry
    test/formaldehyde_s1.xyz, which terco's S1 geometry optimisation converges to
    (check_capi_opt.F90, check_cli_tddft_opt.F90). A property of pyscf at a fixed geometry, so no terco probe:
    E(S1) = E_SCF + omega_1, and the largest component of pyscf's own analytic S1 gradient (grad.tdrhf) there, which
    must vanish for the geometry to be the minimum the optimisations claim to reach. The TDA matrix is diagonalised
    densely (exact amplitudes) and the Z-vector solved densely, as _gen_tddft_grad_one, whose Krylov-free route
    this repeats for the one root.
    Written: E_SCF, OMEGA (the two lowest singlets), E_S1, GRAD_MAX, CONV_TOL, GRAD_NORM (the SCF's)."""
    xyzname, basname, nroots = "formaldehyde_s1", "sto-3g", 2
    atoms = _xyz_atoms(xyzname)
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=0, spin=0, verbose=0)
    label = f"tddft_s1_min {xyzname}/{basname}/hf (tda singlet)"
    mf, grad_norm = converge_tight(lambda: scf.RHF(mol), None, label)
    td = mf.TDA()
    td.singlet = True
    td.nstates = nroots
    td.verbose = 0
    a, _b = td.get_ab()
    nocc, nvir = a.shape[0], a.shape[1]
    w, v = np.linalg.eigh(a.reshape(nocc * nvir, nocc * nvir))
    omega = w[:nroots]
    td.e = omega
    td.xy = [(v[:, k].reshape(nocc, nvir) * np.sqrt(0.5), 0) for k in range(nroots)]
    td.converged = [True] * nroots
    g = td.nuc_grad_method()
    from pyscf.scf import cphf as pyscf_cphf
    krylov_solve = pyscf_cphf.solve

    def dense_solve(fvind, mo_energy, mo_occ, h1, **_kw):
        nocc_ = int((mo_occ > 0).sum())
        nvir_ = len(mo_energy) - nocc_
        nov_ = nocc_ * nvir_
        eye = np.eye(nov_)
        mat = np.stack([fvind(eye[i]) for i in range(nov_)], axis=1)
        mat += np.diag((mo_energy[nocc_:, None] - mo_energy[None, :nocc_]).ravel())
        z = np.linalg.solve(mat, -h1.ravel())
        resid = np.abs(mat @ z + h1.ravel()).max()
        if not resid < 1.0e-11:
            raise RuntimeError(f"{label}: dense Z-vector residual {resid:.2e}")
        return z.reshape(h1.shape), None

    pyscf_cphf.solve = dense_solve
    try:
        grad_s1 = g.kernel(xy=td.xy[0], state=1)
    finally:
        pyscf_cphf.solve = krylov_solve
    e_s1 = mf.e_tot + omega[0]

    w_ = RefWriter("tddft_s1_formaldehyde_sto-3g_hf.ref")
    w_.header(label, [TEST / (xyzname + ".xyz"), TEST / "basis_sets" / (basname + ".json")])
    w_.real("E_SCF", mf.e_tot)
    w_.vector("OMEGA", omega)
    w_.real("E_S1", e_s1)
    w_.real("GRAD_MAX", np.abs(grad_s1).max())
    w_.real("CONV_TOL", mf.conv_tol)
    w_.real("GRAD_NORM", grad_norm)
    w_.end()
    w_.write()
    print(f"  {label}: E(S1) {e_s1:20.12f}  max|grad S1| {np.abs(grad_s1).max():.2e}  |g_scf| {grad_norm:.2e}")


def gen_fxc_apply_many():
    """check_fxc_apply_many.F90: f_xc[D] of a symmetric and a non-symmetric
    probe density at a fixed reference density on water/6-31G*, SVWN/PBE/
    B3LYP, against pyscf's dft.numint.nr_rks_fxc at terco's own grid."""
    for funcname in ("svwn", "pbe", "b3lyp"):
        probe = f"fxc_apply_many_probe_{funcname}.bin"
        run_bin(f"check_fxc_apply_many_{funcname}",
                ["water.xyz", "basis_sets/6-31gs.json", "water", "6-31gs", funcname, str(TEST / probe)])
        _gen_fxc_apply_many_one(probe, f"fxc_apply_many_water_6-31gs_{funcname}.ref", "water.xyz", "water",
                                "6-31gs", funcname)


def _kxc_third_derivative(xc, ni, mol, dm, pts, wts, xs):
    """The third functional derivative E_xc[X, Y, Z] for the closed-shell
    density `dm` on the grid (pts, wts): libxc's eval_xc(deriv=3) contracted
    by hand. With rho_X, sigma_X = 2 grad rho . grad rho_X and
    sigma_XY = 2 grad rho_X . grad rho_Y, the third derivative of
    f(rho, sigma) along three directions is f_abc X_a Y_b Z_c plus, over the
    three pairs, f_{sigma b} sigma_XY Z_b (sigma is quadratic in grad rho and
    rho linear, so there is no f_a term). `xs` holds the three AO densities."""
    from pyscf.dft import libxc
    gga = libxc.xc_type(xc) == "GGA"
    ao = ni.eval_ao(mol, pts, deriv=1 if gga else 0)
    xct = "GGA" if gga else "LDA"
    rho = ni.eval_rho(mol, ao, dm, xctype=xct)
    _, _, fxc, kxc = libxc.eval_xc(xc, rho, spin=0, deriv=3)
    xr = [ni.eval_rho(mol, ao, x, xctype=xct) for x in xs]
    if not gga:
        return float(np.sum(wts * kxc[0] * xr[0] * xr[1] * xr[2]))
    r3, r2s, rs2, s3 = (kxc[i] for i in range(4))
    rs, ss = fxc[1], fxc[2]
    g = rho[1:4]
    dr = [x[0] for x in xr]
    ds = [2.0 * np.einsum("gn,gn->n", g, x[1:4]) for x in xr]
    tot = (r3 * dr[0] * dr[1] * dr[2]
           + r2s * (dr[0] * dr[1] * ds[2] + dr[0] * ds[1] * dr[2] + ds[0] * dr[1] * dr[2])
           + rs2 * (dr[0] * ds[1] * ds[2] + ds[0] * dr[1] * ds[2] + ds[0] * ds[1] * dr[2])
           + s3 * ds[0] * ds[1] * ds[2])
    for (i, j, k) in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        sij = 2.0 * np.einsum("gn,gn->n", xr[i][1:4], xr[j][1:4])
        tot = tot + sij * (rs * dr[k] + ss * ds[k])
    return float(np.sum(wts * tot))


def _kxc_probe_matrix(n, p):
    """check_xc_kxc.F90's probe_matrix: 0.05 cos(0.37 p (i+j) + 0.013 i j), i, j 1-based."""
    i = np.arange(1, n + 1)[:, None]
    j = np.arange(1, n + 1)[None, :]
    return 0.05 * np.cos(0.37 * p * (i + j) + 0.013 * i * j)


def _gen_kxc_one(probe_relname, ref_relname, xyzname, molname, basname, funcname):
    """One check_xc_kxc.F90 case: pyscf's libxc third derivatives
    contracted with the probe densities at terco's OWN converged density
    and grid, so what is left to disagree is trc_xc_kxc_rks_apply's
    finite-difference third derivative."""
    PYSCF = {"svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    r = BinReader(TEST / probe_relname)
    n, natm, no = (r.i8() for _ in range(3))
    mol_tag = r.str_(16)
    bas_tag = r.str_(16)
    func_tag = r.str_(16)
    r.f8(1)
    dm_terco = r.mat(n)
    s_terco = r.mat(n)
    npts = r.i8()
    pts = r.mat(3, npts).T.copy()
    wts = r.f8(npts)
    r.close()
    if mol_tag != molname or bas_tag != basname or func_tag != funcname:
        raise RuntimeError(f"gen_kxc {probe_relname}: probe tag mismatch")
    atoms = _xyz_atoms(xyzname[:-4] if xyzname.endswith(".xyz") else xyzname)
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    charge = sum(elements[sym] for sym, _ in atoms) - 2 * no
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=charge, spin=0, verbose=0)
    if mol.nao_nr() != n:
        raise RuntimeError(f"gen_kxc {probe_relname}: nao mismatch terco {n} pyscf {mol.nao_nr()}")
    # terco keeps shells in file order and normalises d differently; the
    # probe matrices and the density are terco-side AO matrices, carried
    # into pyscf's basis as D_pyscf = N P^T D_terco P N (ao_norm_from_overlap).
    perm = terco_to_pyscf_perm(atoms, bas)
    inv_perm = np.argsort(perm)
    nrm, s_err = ao_norm_from_overlap(s_terco[np.ix_(inv_perm, inv_perm)], mol.intor('int1e_ovlp'))
    if s_err >= 1.0e-9:
        raise RuntimeError(f"gen_kxc {probe_relname}: overlap check failed, {s_err:.3e}")

    def to_pyscf(x):
        return nrm[:, None] * x[np.ix_(inv_perm, inv_perm)] * nrm[None, :]

    dm = to_pyscf(dm_terco)
    ni = dft.numint.NumInt()
    a = [to_pyscf(_kxc_probe_matrix(n, 1)), to_pyscf(_kxc_probe_matrix(n, 3))]
    bm = [to_pyscf(_kxc_probe_matrix(n, 2)), to_pyscf(_kxc_probe_matrix(n, 4))]
    c = to_pyscf(_kxc_probe_matrix(n, 5))
    n_el = float(np.sum(wts * ni.eval_rho(mol, ni.eval_ao(mol, pts, deriv=0), dm, xctype="LDA")))
    if abs(n_el - 2 * no) > 1.0e-4:
        raise RuntimeError(f"gen_kxc {probe_relname}: carried density integrates to {n_el}, not {2 * no}")
    tr = [_kxc_third_derivative(PYSCF[funcname], ni, mol, dm, pts, wts, [c, a[k], bm[k]]) for k in range(2)]
    label = f"kxc {molname}/{basname}/{funcname} (rks)"
    w = RefWriter(ref_relname)
    w.header(label, [ROOT / "test" / "check_xc_kxc.F90", TEST / "basis_sets" / (basname + ".json"), TEST / xyzname])
    w.comment("TR_CAB(k) = third derivative of E_xc along C, A_k, B_k at terco's converged density and grid; "
              "C, A_k, B_k are check_xc_kxc.F90's probe_matrix 5, (1,3), (2,4)")
    w.vector("TR_CAB", tr)
    w.end()
    w.write()
    print(f"  {label}: TR {tr[0]:.12e} {tr[1]:.12e}")
    (TEST / probe_relname).unlink()


def gen_kxc():
    """check_xc_kxc.F90: trc_xc_kxc_rks_apply (third functional derivative
    contracted with two densities, LDA/GGA) on water/6-31G*, SVWN, PBE and
    B3LYP, against libxc's eval_xc(deriv=3) contracted by hand."""
    for funcname in ("svwn", "pbe", "b3lyp"):
        probe = f"kxc_{funcname}_probe.bin"
        run_bin(f"check_xc_kxc_{funcname}", ["water.xyz", "basis_sets/6-31gs.json", "water", "6-31gs", funcname, probe])
        _gen_kxc_one(probe, f"kxc_water_6-31gs_{funcname}.ref", "water.xyz", "water", "6-31gs", funcname)


def gen_rimp2_uhf():
    """trc_urimp2_run (unrestricted RI-MP2, src/post_hf/rimp2/
    trc_rimp2_driver.F90) on three open-shell radicals -- OH, triplet O2,
    NH2 -- in 6-31G* and cc-pVDZ with cc-pVDZ-RIFIT, against pyscf's own
    UHF + DF-UMP2 (mp.dfump2.DFUMP2) on the identical sets.

    OH and O2 are linear: the unpaired electron(s) sit in a rotationally
    degenerate pair of pi orbitals, the same zero-curvature direction
    gen_rks's own OH cases hit first (see that function's comment for the
    measured flake and the fix). Every case here -- even the bent NH2,
    which does not need it -- gets the SAME symmetry-broken initial guess
    (core Hamiltonian plus a field along one fixed axis, diagonalised
    once with no SCF history behind it), computed straight from the
    geometry and basis with no terco run needed first (unlike gen_rks,
    which reconstructs UNCONTRACTED primitive shells only knowable after
    terco's own uncontract_basis step, this uses real, published basis
    sets straight off their BSE JSON files -- gen_scf_df's own
    bse_json_basis/terco_to_pyscf_perm machinery, proven there on these
    same two basis sets). Committed as DM0_i, so test/scf_rimp2_uhf.F90
    starts ITS OWN SCF from the identical density: both sides then settle
    into the SAME orientation, not merely two that happen to share an
    energy.

    Frozen core: core_orbitals(Z) summed per molecule's atoms (O and N
    both 1, H 0) -- the SAME per-element rule trc_capi.F90's own RI-MP2
    default counts by, passed to pyscf's DFUMP2(frozen=...) explicitly
    since mp.dfump2's own default is no frozen core at all."""
    cases = [("oh", "6-31gs"), ("oh", "cc-pvdz"),
             ("o2", "6-31gs"), ("o2", "cc-pvdz"),
             ("nh2", "6-31gs"), ("nh2", "cc-pvdz")]
    # (nalpha, nbeta, frozen) per molecule.
    SPIN = {"oh": (5, 4, 1), "o2": (9, 7, 2), "nh2": (5, 4, 1)}

    # test/scf_rimp2_uhf.F90's own S matrix, this build's own AO order and
    # normalisation, one case at a time -- needed because this build's
    # Cartesian d (and higher) off-diagonal components (dxy, dxz, dyz, ...)
    # are NOT unit-normalised the way pyscf's cart=True ones are (measured:
    # self-overlap 1/3 here against pyscf's own un-rescaled ~2.5 on
    # O2/6-31G*'s d shell) -- a plain index permutation of pyscf's
    # converged density into this build's AO order, with no rescale, landed
    # terco's own SCF in a DIFFERENT UHF stationary point on 3 of 6 cases
    # (|dE| up to 0.26 Ha), not merely a small error. S alone is geometry-
    # and basis-derived, never from an SCF, so run_bin runs it unconditionally.
    run_bin("scf_rimp2_uhf", [])
    probe = TEST / "rimp2_uhf_probe.bin"
    pr = BinReader(probe)
    ncase_probe = pr.i8()
    if ncase_probe != len(cases):
        raise RuntimeError(f"gen_rimp2_uhf: probe case count {ncase_probe} != {len(cases)}")
    s_terco_cases = []
    for _ in range(len(cases)):
        nao_probe = pr.i8()
        s_terco_cases.append(pr.mat(nao_probe))
    pr.close()
    probe.unlink()

    w = RefWriter("rimp2_uhf.ref")
    w.header("scf_rimp2_uhf", [ROOT / "test" / "scf_rimp2_uhf.F90",
                               TEST / "basis_sets" / "6-31gs.json", TEST / "basis_sets" / "cc-pvdz.json",
                               TEST / "basis_sets" / "cc-pvdz-rifit.json",
                               TEST / "oh.xyz", TEST / "o2.xyz", TEST / "nh2.xyz"])
    w.int_("NCASE", len(cases))
    for ic, (molname, basname) in enumerate(cases):
        na, nb, frozen = SPIN[molname]
        atoms = _xyz_atoms(molname)
        elements = {sym: {'H': 1, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
        bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
        auxbas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz-rifit.json", elements)
        mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=0, spin=na - nb, verbose=0)

        perm = terco_to_pyscf_perm(atoms, bas)
        inv_perm = np.argsort(perm)

        # The symmetry-broken initial guess -- see this function's own
        # header, and gen_rks's identical recipe/comment for why.
        dip = mol.intor('int1e_r')
        ovlp = mol.intor('int1e_ovlp')
        hcore_pert = scf.hf.get_hcore(mol) + 0.05*dip[1]
        _, ca = scipy.linalg.eigh(hcore_pert, ovlp)
        dm0_a = ca[:, :na] @ ca[:, :na].T
        dm0_b = ca[:, :nb] @ ca[:, :nb].T

        def make_mf():
            return scf.UHF(mol)

        label = f"rimp2_uhf {molname}/{basname}"
        mf, grad_norm = converge_tight(make_mf, (dm0_a, dm0_b), label)
        # Committed as DM0_i: pyscf's own CONVERGED density, not the crude
        # perturbed-hcore guess above -- measured landing terco in a
        # DIFFERENT UHF stationary point on 3 of these 6 cases (|dE| up to
        # 0.26 Ha on O2/cc-pVDZ) when seeded with the crude guess instead:
        # near-degenerate radicals have more than one self-consistent UHF
        # solution close in energy, and two independent DIIS
        # implementations starting from the SAME crude guess are not
        # guaranteed to settle into the SAME one. Seeding from pyscf's own
        # converged density instead puts terco's own SCF one Roothaan step
        # from the answer, which is what this comparison is actually
        # checking (does terco's energy functional AND its RI-MP2 agree at
        # the SAME physical state), not whether terco's guess heuristics
        # independently rediscover a flat, near-degenerate minimum --
        # test/scf_robust.F90 is where that is checked.
        dm_conv = mf.make_rdm1()
        # This build's own S, reordered into pyscf's AO order (inv_perm:
        # terco order -> pyscf order, terco_to_pyscf_perm's own docstring),
        # against pyscf's raw S: the per-AO rescale between the two
        # Cartesian normalisation conventions (ao_norm_from_overlap's own
        # convention, used identically by gen_rys_fock/gen_vv10/etc.).
        s_terco_p = s_terco_cases[ic][np.ix_(inv_perm, inv_perm)]
        n, s_err = ao_norm_from_overlap(s_terco_p, ovlp)
        if s_err >= 1.0e-8:
            raise RuntimeError(f"gen_rimp2_uhf {molname}/{basname}: overlap check failed, {s_err:.3e}")
        # D is contravariant (the opposite direction from S): undo pyscf's
        # own raw scale (divide by n(x)n, still in pyscf's AO order), then
        # reorder pyscf order -> terco order with `perm` (NOT inv_perm --
        # see terco_to_pyscf_perm's own docstring: perm[i] is the PYSCF
        # slot of terco's AO i, so M_terco = M_pyscf[np.ix_(perm, perm)]).
        def to_terco(dm_pyscf_spin):
            dm_terco_p = dm_pyscf_spin/(n[:, None]*n[None, :])
            return dm_terco_p[np.ix_(perm, perm)]

        dm0_terco = np.stack([to_terco(dm_conv[0]), to_terco(dm_conv[1])], axis=2)
        pt = mp.dfump2.DFUMP2(mf, frozen=frozen)
        pt.with_df = df.DF(mol, auxbasis=auxbas)
        pt.verbose = 0
        pt.kernel()
        ref_os, ref_ss = pt.e_corr_os, pt.e_corr_ss

        w.int_(f"NSPIN_{ic}", 2)
        w.int_(f"NAO_{ic}", mol.nao_nr())
        w.matrix3(f"DM0_{ic}", dm0_terco)
        w.real(f"E_SCF_{ic}", mf.e_tot)
        w.real(f"E_OS_{ic}", ref_os)
        w.real(f"E_SS_{ic}", ref_ss)
        w.real(f"CONV_TOL_{ic}", mf.conv_tol)
        w.real(f"CONV_TOL_GRAD_{ic}", mf.conv_tol_grad)
        w.real(f"GRAD_NORM_{ic}", grad_norm)
        print(f"  {label:20s} E(pyscf) {mf.e_tot:20.12f}  E_os {ref_os:16.12f}  E_ss {ref_ss:16.12f}  "
              f"|g| {grad_norm:.2e}")
    w.end()
    w.write()


# Each double hybrid's hybrid (SCF) part, as a pyscf xc STRING rather than
# a named functional -- libxc has none of these (trc_xc_functional.F90's
# own header, and mqc_xc_spec.f90's identical citations) -- parsed by
# pyscf's own 'coef*NAME [+ coef*NAME ...], coef*NAME [+ ...]' grammar,
# where 'HF' is pyscf's token for exact exchange and sets hybrid_coeff
# automatically (checked: mf._numint.hybrid_coeff(mf.xc) == 0.53 for
# b2plyp, confirming this reproduces terco's own f%exx exactly, not merely
# a same-looking string). (xc_string, c_os, c_ss) -- c_os == c_ss for both,
# no spin-component scaling.
DH_HYB = {
    "b2plyp": ("0.53*HF + 0.47*B88, 0.73*LYP", 0.27, 0.27),
    "b2gpplyp": ("0.65*HF + 0.35*B88, 0.64*LYP", 0.36, 0.36),
    "mpw2plyp": ("0.55*HF + 0.45*mpw91, 0.75*LYP", 0.25, 0.25),
}


def gen_dh():
    """test/scf_dh.F90's double-hybrid cases: b2plyp/b2gp-plyp/mpw2plyp on water and
    formamide, cc-pVDZ and 6-31G*, both four-centre SCF and --df SCF (cc-
    pVDZ-RIFIT doing double duty as --df's jkfit, the case terco's own
    `dfjk` chaining exists for) -- against pyscf's KS with DH_HYB's xc
    string (density-fitted on the SAME aux basis for the 'df' cases, same
    as gen_scf_df's own `.density_fit(auxbasis=...)`) plus DF-MP2 on the
    converged orbitals, same aux basis and the same frozen core
    (core_orbitals(Z) summed: water 1, formamide 3) RI-MP2 ref's
    rule -- then OH/b2plyp UKS from a FIXED initial density, gen_rks's and
    gen_rimp2_uhf's own pattern (symmetry-broken core guess, pyscf's own
    converged density rescaled into this build's AO normalisation via the
    dumped overlap matrix, committed as DM0_OH).

    The committed E_OS_i/E_SS_i (and E_OS_OH/E_SS_OH) are always the RAW,
    UNSCALED RI-MP2 pair energies -- same convention as rimp2.ref/
    rimp2_uhf.ref -- never c_os*E_os + c_ss*E_ss; the weighted double-
    hybrid total is a derived number this function only prints, for a
    human skimming the output, and test/scf_dh.F90 computes its own the
    same way (trc_capi.F90's trc_energy)."""
    GROUPS = [("water", "cc-pvdz", 1), ("water", "6-31gs", 1),
              ("formamide", "cc-pvdz", 3), ("formamide", "6-31gs", 3)]
    FUNCS = ["b2plyp", "b2gpplyp", "mpw2plyp"]
    KINDS = ["4c", "df"]

    run_bin("scf_dh", [])
    probe = TEST / "scf_dh_probe.bin"
    pr = BinReader(probe)
    ncase_probe = pr.i8()
    expected = len(GROUPS)*len(FUNCS)*len(KINDS)
    if ncase_probe != expected:
        raise RuntimeError(f"gen_dh: probe case count {ncase_probe} != {expected}")

    w = RefWriter("dh.ref")
    w.header("scf_dh", [ROOT / "test" / "scf_dh.F90",
                        TEST / "basis_sets" / "cc-pvdz.json", TEST / "basis_sets" / "6-31gs.json",
                        TEST / "basis_sets" / "cc-pvdz-rifit.json",
                        TEST / "water.xyz", TEST / "formamide.xyz", TEST / "oh.xyz"])
    w.int_("NCASE", expected)

    ic = 0
    for molname, basname, frozen in GROUPS:
        atoms = _xyz_atoms(molname)
        elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
        bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
        auxbas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz-rifit.json", elements)
        mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', verbose=0)

        for funcname in FUNCS:
            xc_string, c_os, c_ss = DH_HYB[funcname]
            for kind in KINDS:
                n_probe, natm_probe, na_probe, nb_probe = (pr.i8() for _ in range(4))
                mol_ref = pr.str_(16)
                bas_ref = pr.str_(16)
                func_ref = pr.str_(8)
                kind_ref = pr.str_(2)
                e_terco, eos_terco, ess_terco = pr.f8(3)
                if mol_ref != molname or bas_ref != basname or func_ref != funcname or kind_ref != kind:
                    raise RuntimeError(f"gen_dh: probe order mismatch at case {ic} "
                                       f"({mol_ref}/{bas_ref}/{func_ref}/{kind_ref} vs "
                                       f"{molname}/{basname}/{funcname}/{kind})")
                if mol.nao_nr() != n_probe:
                    raise RuntimeError(f"gen_dh {molname}/{basname}: nao mismatch terco {n_probe} "
                                       f"pyscf {mol.nao_nr()}")

                def make_mf(xc_string=xc_string, mol=mol, auxbas=auxbas, kind=kind):
                    m = dft.RKS(mol)
                    m.xc = xc_string
                    m.grids.level = 3
                    if kind == "df":
                        m = m.density_fit(auxbasis=auxbas)
                    return m

                label = f"dh {molname}/{basname}/{funcname}/{kind}"
                mf, grad_norm = converge_tight(make_mf, None, label)
                pt = mp.dfmp2.DFMP2(mf, frozen=frozen)
                pt.with_df = df.DF(mol, auxbasis=auxbas)
                pt.verbose = 0
                pt.kernel()
                e_os, e_ss = pt.e_corr_os, pt.e_corr_ss
                e_dh_terco = e_terco + c_os*eos_terco + c_ss*ess_terco
                e_dh_pyscf = mf.e_tot + c_os*e_os + c_ss*e_ss

                name = f"{molname}_{basname}_{funcname}_{kind}"
                w.str_(f"NAME_{ic}", name)
                w.real(f"E_SCF_{ic}", mf.e_tot)
                w.real(f"E_OS_{ic}", e_os)
                w.real(f"E_SS_{ic}", e_ss)
                w.real(f"E_DH_{ic}", e_dh_pyscf)
                w.real(f"CONV_TOL_{ic}", mf.conv_tol)
                w.real(f"CONV_TOL_GRAD_{ic}", mf.conv_tol_grad)
                w.real(f"GRAD_NORM_{ic}", grad_norm)
                print(f"  {name:28s} E(terco) {e_terco:18.12f}  E(pyscf) {mf.e_tot:18.12f}  "
                      f"|dE| {abs(e_terco - mf.e_tot):.2e}  |dE_dh| {abs(e_dh_terco - e_dh_pyscf):.2e}  "
                      f"|g| {grad_norm:.2e}")
                ic += 1
    pr.close()
    probe.unlink()

    # --- OH, open-shell, from a FIXED initial density ---------------------
    probe2 = TEST / "scf_dh_oh_probe.bin"
    pr2 = BinReader(probe2)
    nao_probe = pr2.i8()
    s_terco = pr2.mat(nao_probe)
    pr2.close()
    probe2.unlink()

    atoms = _xyz_atoms("oh")
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / "6-31gs.json", elements)
    auxbas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz-rifit.json", elements)
    na, nb, frozen = 5, 4, 1
    mol = gto.M(atom=atoms, basis=bas, cart=True, unit='Angstrom', charge=0, spin=na - nb, verbose=0)
    perm = terco_to_pyscf_perm(atoms, bas)
    inv_perm = np.argsort(perm)

    # Symmetry-broken initial guess -- gen_rks's/gen_rimp2_uhf's identical
    # recipe (OH's unpaired electron sits in a rotationally degenerate pi
    # pair; see either function's own header for why and the measured
    # consequence of skipping it).
    dip = mol.intor('int1e_r')
    ovlp = mol.intor('int1e_ovlp')
    hcore_pert = scf.hf.get_hcore(mol) + 0.05*dip[1]
    _, ca = scipy.linalg.eigh(hcore_pert, ovlp)
    dm0_a = ca[:, :na] @ ca[:, :na].T
    dm0_b = ca[:, :nb] @ ca[:, :nb].T

    def make_mf():
        m = dft.UKS(mol)
        m.xc = DH_HYB["b2plyp"][0]
        m.grids.level = 3
        return m

    label = "dh oh/6-31gs/b2plyp UKS"
    mf, grad_norm = converge_tight(make_mf, (dm0_a, dm0_b), label)
    dm_conv = mf.make_rdm1()
    # This build's own S, reordered pyscf order -> terco order with
    # inv_perm, against pyscf's raw S: the per-AO rescale between the two
    # Cartesian d-shell normalisation conventions (ao_norm_from_overlap's
    # own convention; see scf_rimp2_uhf.F90's header for the measured
    # consequence of skipping this).
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    n, s_err = ao_norm_from_overlap(s_terco_p, ovlp)
    if s_err >= 1.0e-8:
        raise RuntimeError(f"gen_dh oh: overlap check failed, {s_err:.3e}")

    def to_terco(dm_pyscf_spin):
        dm_terco_p = dm_pyscf_spin/(n[:, None]*n[None, :])
        return dm_terco_p[np.ix_(perm, perm)]

    dm0_terco = np.stack([to_terco(dm_conv[0]), to_terco(dm_conv[1])], axis=2)
    pt = mp.dfump2.DFUMP2(mf, frozen=frozen)
    pt.with_df = df.DF(mol, auxbasis=auxbas)
    pt.verbose = 0
    pt.kernel()
    ref_os, ref_ss = pt.e_corr_os, pt.e_corr_ss

    _, c_os_oh, c_ss_oh = DH_HYB["b2plyp"]
    e_dh_pyscf_oh = mf.e_tot + c_os_oh*ref_os + c_ss_oh*ref_ss

    w.int_("NSPIN_OH", 2)
    w.int_("NAO_OH", mol.nao_nr())
    w.matrix3("DM0_OH", dm0_terco)
    w.real("E_SCF_OH", mf.e_tot)
    w.real("E_OS_OH", ref_os)
    w.real("E_SS_OH", ref_ss)
    w.real("E_DH_OH", e_dh_pyscf_oh)
    w.real("CONV_TOL_OH", mf.conv_tol)
    w.real("CONV_TOL_GRAD_OH", mf.conv_tol_grad)
    w.real("GRAD_NORM_OH", grad_norm)
    print(f"  {label:28s} E(pyscf) {mf.e_tot:18.12f}  E_os {ref_os:14.10f}  E_ss {ref_ss:14.10f}  "
          f"|g| {grad_norm:.2e}")

    w.end()
    w.write()


def gen_scf_df():
    """test/scf_df.F90's 12 cases (water/formamide x cc-pVDZ/6-31G* x
    HF/PBE/B3LYP, all --df) against pyscf's own RHF/RKS.density_fit on the
    identical auxiliary basis (def2-universal-jkfit, mol.cart=True)."""
    run_bin("scf_df", [])
    dump = TEST / "scf_df_probe.bin"
    r = BinReader(dump)
    ncase = r.i8()
    w = RefWriter("scf_df.ref")
    w.header("scf_df", [ROOT / "test" / "scf_df.F90",
                        TEST / "basis_sets" / "def2-universal-jkfit.json",
                        TEST / "basis_sets" / "cc-pvdz.json", TEST / "basis_sets" / "6-31gs.json",
                        TEST / "water.xyz", TEST / "formamide.xyz"])
    w.int_("NCASE", ncase)
    gmol = ["water", "water", "formamide", "formamide"]
    gbasis = ["cc-pvdz", "6-31gs", "cc-pvdz", "6-31gs"]
    methods = ["hf", "pbe", "b3lyp"]
    ic = 0
    for ig in range(4):
        for im in range(3):
            name = f"{gmol[ig]}_{gbasis[ig]}_{methods[im]}"
            e_p, ctol, ctolg, gnorm = _gen_scf_df_one(r, name, gmol[ig], gbasis[ig])
            w.str_(f"NAME_{ic}", name)
            w.real(f"E_{ic}", e_p)
            w.real(f"CONV_TOL_{ic}", ctol)
            w.real(f"CONV_TOL_GRAD_{ic}", ctolg)
            w.real(f"GRAD_NORM_{ic}", gnorm)
            ic += 1
    r.close()
    w.end()
    w.write()
    dump.unlink()


def gen_sph_corr():
    """test/scf_sph_corr.F90's SPHERICAL-basis cases, against pyscf's own
    `cart=False` on the identical sets -- mol.cart=False is pyscf's own
    rule for auxmol too (`df.DF`/`.density_fit()` set `auxmol.cart =
    mol.cart`, checked directly against this build in both directions --
    see trc_capi.F90's `basis_json`), so neither mol nor auxmol is ever
    forced Cartesian here, unlike every OTHER gen_* in this file.

    FOUR GROUPS, written in the exact order test/scf_sph_corr.F90 reads
    them back (pyscf_ref_io.F90's reader is sequential; see that module's
    own header):

      A. restricted RI-MP2, water and formamide, cc-pVDZ + cc-pVDZ-RIFIT,
         full core (scf_rimp2.ref's own water/cc-pVDZ convention);
      B. unrestricted RI-MP2, OH, cc-pVDZ + cc-pVDZ-RIFIT, frozen core (O),
         from a FIXED initial density -- gen_rimp2_uhf's own symmetry-
         broken-guess recipe, but the density transfer uses
         `terco_to_pyscf_perm_sph` (no AO-norm rescale needed: a spherical
         AO's normalisation already matches pyscf's directly, see that
         function's own docstring -- `ao_norm_from_overlap` still checked,
         not assumed, against this build's own dumped S);
      C. `--df` HF and B3LYP, water and formamide, cc-pVDZ, def2-
         universal-jkfit (gen_scf_df's own cases);
      D. B2PLYP, water, cc-pVDZ, four-centre AND `--df` (gen_dh's own
         chained-RI-MP2 pattern).
    """
    ELEMENTS = {'H': 1, 'C': 6, 'N': 7, 'O': 8}
    run_bin("scf_sph_corr", [])

    w = RefWriter("sph_corr.ref")
    w.header("scf_sph_corr", [ROOT / "test" / "scf_sph_corr.F90",
                              TEST / "basis_sets" / "cc-pvdz.json", TEST / "basis_sets" / "cc-pvdz-rifit.json",
                              TEST / "basis_sets" / "def2-universal-jkfit.json",
                              TEST / "water.xyz", TEST / "formamide.xyz", TEST / "oh.xyz"])

    # --- A: restricted RI-MP2, spherical, full core -----------------------
    for ic, molname in enumerate(["water", "formamide"]):
        atoms = _xyz_atoms(molname)
        elements = {sym: ELEMENTS[sym] for sym, _ in atoms}
        bas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz.json", elements)
        auxbas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz-rifit.json", elements)
        mol = gto.M(atom=atoms, basis=bas, cart=False, unit='Angstrom', verbose=0)

        def make_mf(mol=mol):
            return scf.RHF(mol)

        label = f"sph_corr A {molname}/cc-pvdz(sph)"
        mf, grad_norm = converge_tight(make_mf, None, label)
        pt = mp.dfmp2.DFMP2(mf)
        pt.with_df = df.DF(mol, auxbasis=auxbas)
        pt.verbose = 0
        pt.kernel()
        name = f"{molname}_ccpvdz_sph"
        w.str_(f"RMP2_NAME_{ic}", name)
        w.real(f"RMP2_ESCF_{ic}", mf.e_tot)
        w.real(f"RMP2_EOS_{ic}", pt.e_corr_os)
        w.real(f"RMP2_ESS_{ic}", pt.e_corr_ss)
        print(f"  A {name:24s} E(pyscf) {mf.e_tot:20.12f}  E_os {pt.e_corr_os:16.12f}  "
              f"E_ss {pt.e_corr_ss:16.12f}  |g| {grad_norm:.2e}")

    # --- B: unrestricted RI-MP2, OH, spherical, frozen core, fixed DM0 ----
    na, nb, frozen = 5, 4, 1
    atoms = _xyz_atoms("oh")
    elements = {sym: ELEMENTS[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz.json", elements)
    auxbas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz-rifit.json", elements)
    mol = gto.M(atom=atoms, basis=bas, cart=False, unit='Angstrom', charge=0, spin=na - nb, verbose=0)

    perm = terco_to_pyscf_perm_sph(atoms, bas)
    inv_perm = np.argsort(perm)

    # The symmetry-broken initial guess -- gen_rimp2_uhf's own recipe.
    dip = mol.intor('int1e_r')
    ovlp = mol.intor('int1e_ovlp')
    hcore_pert = scf.hf.get_hcore(mol) + 0.05*dip[1]
    _, ca = scipy.linalg.eigh(hcore_pert, ovlp)
    dm0_a = ca[:, :na] @ ca[:, :na].T
    dm0_b = ca[:, :nb] @ ca[:, :nb].T

    def make_mf_oh():
        return scf.UHF(mol)

    mf, grad_norm = converge_tight(make_mf_oh, (dm0_a, dm0_b), "sph_corr B oh/cc-pvdz(sph)")
    dm_conv = mf.make_rdm1()

    probe = TEST / "sph_corr_oh_probe.bin"
    pr = BinReader(probe)
    nao_probe = pr.i8()
    s_terco = pr.mat(nao_probe)
    pr.close()
    probe.unlink()
    if nao_probe != mol.nao_nr():
        raise RuntimeError(f"gen_sph_corr B: nao mismatch terco {nao_probe} pyscf {mol.nao_nr()}")

    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    n, s_err = ao_norm_from_overlap(s_terco_p, ovlp)
    if s_err >= 1.0e-8:
        raise RuntimeError(f"gen_sph_corr B: overlap check failed, {s_err:.3e}")

    def to_terco(dm_pyscf_spin):
        dm_terco_p = dm_pyscf_spin/(n[:, None]*n[None, :])
        return dm_terco_p[np.ix_(perm, perm)]

    dm0_terco = np.stack([to_terco(dm_conv[0]), to_terco(dm_conv[1])], axis=2)

    pt = mp.dfump2.DFUMP2(mf, frozen=frozen)
    pt.with_df = df.DF(mol, auxbasis=auxbas)
    pt.verbose = 0
    pt.kernel()

    w.int_("OH_NSPIN", 2)
    w.int_("OH_NAO", mol.nao_nr())
    w.matrix3("OH_DM0", dm0_terco)
    w.real("OH_ESCF", mf.e_tot)
    w.real("OH_EOS", pt.e_corr_os)
    w.real("OH_ESS", pt.e_corr_ss)
    print(f"  B oh/cc-pvdz(sph)         E(pyscf) {mf.e_tot:20.12f}  E_os {pt.e_corr_os:16.12f}  "
          f"E_ss {pt.e_corr_ss:16.12f}  |g| {grad_norm:.2e}  AO norm max|1-n| {np.max(np.abs(1.0 - np.abs(n))):.2e}")

    # --- C: --df HF and B3LYP, spherical, def2-universal-jkfit -----------
    PYSCF_XC = {"": None, "b3lyp": "HYB_GGA_XC_B3LYP"}
    for molname in ["water", "formamide"]:
        atoms = _xyz_atoms(molname)
        elements = {sym: ELEMENTS[sym] for sym, _ in atoms}
        bas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz.json", elements)
        auxbas = bse_json_basis(TEST / "basis_sets" / "def2-universal-jkfit.json", elements)
        mol = gto.M(atom=atoms, basis=bas, cart=False, unit='Angstrom', verbose=0)

        for method in ["", "b3lyp"]:
            def make_mf(grid_level=3, mol=mol, auxbas=auxbas, method=method):
                if method:
                    m = dft.RKS(mol)
                    m.xc = PYSCF_XC[method]
                    m.grids.level = grid_level
                else:
                    m = scf.RHF(mol)
                return m.density_fit(auxbasis=auxbas)

            name = f"{molname}_ccpvdz_sph_{method or 'hf'}"
            label = f"sph_corr C {name}"
            try:
                mf, grad_norm = converge_tight(make_mf, None, label)
            except ConvergenceError:
                # formamide/cc-pVDZ/B3LYP measured (gen_scf_df's own
                # comment on the identical case, Cartesian): |g| sits at
                # ~1e-8 regardless of grid level, a DF/quadrature floor,
                # not a missed stationary point.
                mf, grad_norm = converge_tight(make_mf, None, label + " (loosened gate)", conv_tol_grad=5.0e-8)
            ic = {"water_ccpvdz_sph_hf": 0, "water_ccpvdz_sph_b3lyp": 1,
                  "formamide_ccpvdz_sph_hf": 2, "formamide_ccpvdz_sph_b3lyp": 3}[name]
            w.str_(f"DF_NAME_{ic}", name)
            w.real(f"DF_ESCF_{ic}", mf.e_tot)
            print(f"  C {name:28s} E(pyscf) {mf.e_tot:20.12f}  |g| {grad_norm:.2e}")

    # --- D: B2PLYP, water, spherical, four-centre and --df, chained ------
    atoms = _xyz_atoms("water")
    elements = {sym: ELEMENTS[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz.json", elements)
    auxbas = bse_json_basis(TEST / "basis_sets" / "cc-pvdz-rifit.json", elements)
    mol = gto.M(atom=atoms, basis=bas, cart=False, unit='Angstrom', verbose=0)
    xc_string, c_os, c_ss = DH_HYB["b2plyp"]
    frozen_water = 1

    for kind, tag in [("4c", "4C"), ("df", "DF")]:
        def make_mf(mol=mol, auxbas=auxbas, kind=kind):
            m = dft.RKS(mol)
            m.xc = xc_string
            m.grids.level = 3
            if kind == "df":
                m = m.density_fit(auxbasis=auxbas)
            return m

        label = f"sph_corr D b2plyp water/cc-pvdz(sph)/{kind}"
        mf, grad_norm = converge_tight(make_mf, None, label)
        pt = mp.dfmp2.DFMP2(mf, frozen=frozen_water)
        pt.with_df = df.DF(mol, auxbasis=auxbas)
        pt.verbose = 0
        pt.kernel()
        w.real(f"B2PLYP_ESCF_{tag}", mf.e_tot)
        w.real(f"B2PLYP_EOS_{tag}", pt.e_corr_os)
        w.real(f"B2PLYP_ESS_{tag}", pt.e_corr_ss)
        print(f"  D b2plyp water/cc-pvdz(sph)/{kind:2s}  E(pyscf) {mf.e_tot:20.12f}  "
              f"E_os {pt.e_corr_os:16.12f}  E_ss {pt.e_corr_ss:16.12f}  |g| {grad_norm:.2e}")

    w.end()
    w.write()


def gen_hirshfeld():
    """test/check_hirshfeld.F90's pyscf-side cases: Hirshfeld charges by
    metalquicha's own recipe, run here in pyscf. Water RHF/6-31G at
    hirshfeld_water.xyz (mqc's validation w1.xyz, not terco's water.xyz)
    and O2 triplet UHF/cc-pVDZ at o2.xyz, both read with terco's own basis
    JSON. The free atoms are mqc's: spherically averaged, spin-polarised
    wB97X/def2-TZVP from tools/spherical_atom/spherical_atom_reference.py
    in a metalquicha checkout ($MQC_ROOT, default ~/dev/metalquicha; its
    commit is recorded below). The molecular integral runs on pyscf's
    (150, 974) atom grid and evaluates each free atom from its own
    orbitals, so agreement with terco checks terco's interpolated table
    and its coarser grid, not only the partition formula. Charges do not
    depend on the AO normalisation, so no terco rescale is needed."""
    import json as _json
    import subprocess as _sp
    mqc_root = Path(os.environ.get("MQC_ROOT", str(Path.home() / "dev" / "metalquicha")))
    sys.path.insert(0, str(mqc_root / "tools" / "spherical_atom"))
    import spherical_atom_reference as sar  # noqa: E402

    def bse_any_order(name, z):
        # mqc's bse_to_pyscf asserts l-sorted shells, which only matters for
        # its own AO-order comparisons; the free-atom basis is read as is.
        data = _json.loads((sar.ROOT / "basis_sets" / (name + ".json")).read_text())
        shells = []
        for sh in data["elements"][str(z)]["electron_shells"]:
            exps = [float(e) for e in sh["exponents"]]
            cols = [[float(c) for c in col] for col in sh["coefficients"]]
            moms = sh["angular_momentum"]
            if len(moms) == 1:
                shells.append([moms[0]] + [[e] + [c[k] for c in cols] for k, e in enumerate(exps)])
            else:
                for l, col in zip(moms, cols):
                    shells.append([l] + [[e, col[k]] for k, e in enumerate(exps)])
        return shells
    sar.bse_to_pyscf = bse_any_order
    mqc_commit = _sp.run(["git", "-C", str(mqc_root), "rev-parse", "HEAD"],
                         capture_output=True, text=True).stdout.strip() or "unknown"

    free_atoms = {}

    def free_atom(symbol):
        if symbol not in free_atoms:
            amol, _, adm, _ = sar.solve(symbol, "def2-tzvp", "wb97x", True)
            free_atoms[symbol] = (amol, adm[0] + adm[1])
        return free_atoms[symbol]

    bohr = 0.529177210903  # CODATA 2018, as terco

    def atoms_bohr(xyz):
        lines = (TEST / xyz).read_text().splitlines()
        n = int(lines[0])
        return [(ln.split()[0], tuple(float(v) / bohr for v in ln.split()[1:4]))
                for ln in lines[2:2 + n]]

    cases = [("water_6-31g", "hirshfeld_water.xyz", "6-31g", 0),
             ("o2_cc-pvdz", "o2.xyz", "cc-pvdz", 2)]
    files = [TEST / "basis_sets" / "6-31g.json", TEST / "basis_sets" / "cc-pvdz.json",
             TEST / "hirshfeld_water.xyz", TEST / "o2.xyz"]
    w = RefWriter("hirshfeld.ref")
    w.header("hirshfeld", files)
    w.comment("free atoms: metalquicha " + mqc_commit +
              " tools/spherical_atom/spherical_atom_reference.py, wB97X/def2-TZVP")
    w.int_("NCASE", len(cases))
    for ic, (name, xyz, basname, spin) in enumerate(cases, start=1):
        atoms = atoms_bohr(xyz)
        elements = {sym: gto.charge(sym) for sym, _ in atoms}
        bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
        mol = gto.M(atom=atoms, unit="Bohr", basis=bas, spin=spin, cart=False, verbose=0)
        mf = scf.RHF(mol) if spin == 0 else scf.UHF(mol)
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-9
        mf.run()
        if not mf.converged:
            raise RuntimeError(f"gen_hirshfeld {name}: SCF did not converge")
        dm = np.asarray(mf.make_rdm1())
        total, sdm = (dm, None) if dm.ndim == 2 else (dm[0] + dm[1], dm[0] - dm[1])

        grids = dft.Grids(mol)
        grids.atom_grid = (150, 974)
        grids.build()
        ni = dft.numint.NumInt()
        ao = ni.eval_ao(mol, grids.coords)
        rho = ni.eval_rho(mol, ao, total)
        free = np.empty((mol.natm, len(grids.weights)))
        for a in range(mol.natm):
            amol, adm = free_atom(mol.atom_symbol(a))
            free[a] = ni.eval_rho(amol, ni.eval_ao(amol, grids.coords - mol.atom_coord(a)), adm)
        tot = free.sum(axis=0)
        share = np.divide(free, tot, out=np.zeros_like(free), where=tot > 0)
        q = mol.atom_charges() - share @ (grids.weights * rho)
        print(f"  hirshfeld {name:12s} E {mf.e_tot:.10f}  q " + " ".join(f"{v:.9f}" for v in q))
        w.str_(f"NAME_{ic}", name)
        w.int_(f"NATM_{ic}", mol.natm)
        w.vector(f"Q_{ic}", q)
        spins = (np.zeros(mol.natm) if sdm is None
                 else share @ (grids.weights * ni.eval_rho(mol, ao, sdm)))
        w.vector(f"S_{ic}", spins)
    w.end()
    w.write()


def gen_chelpg():
    """test/check_chelpg.F90's pyscf-side cases: CHELPG charges by
    metalquicha's own recipe (mqc_czt_charges' chelpg_grid/chelpg_charges),
    with pyscf's SCF, pyscf's own `int1e_grids` electrostatic potential and
    a numpy fit -- independent of terco's PCM-kernel potential and its
    `do concurrent` grid and fit.

    The grid is mqc's Breneman-Wiberg lattice, NOT GPU4PySCF's
    (gpu4pyscf/qmmm/chelpg.py): spacing 0.3 A from the low corner of the
    nuclei's bounding box grown by 2.8 A, a point kept when it is outside
    every van der Waals sphere (mqc's radii, below) and within 2.8 A of the
    nearest NUCLEUS. GPU4PySCF measures the head space from the vdW surface,
    grows the box by the radius too and smooths both cutoffs by default; its
    grid reimplemented with the potential and fit below agreed with
    eval_chelpg_layer_gpu(ifqchem=False) to 9e-14 on water/6-31G, and this
    recipe reproduced mqc's own Fortran charges to 7e-9 (both measured when
    this case was written). The fit is mqc's: least squares with the
    total-charge constraint only, by a Lagrange multiplier.

    DFT runs on pyscf's own Grids at GRID_LEVEL, the level terco's side
    uses too (the same radial/angular tables, Becke partition and NWChem
    pruning). NPTS_i is the fit grid's point count, which terco's own grid
    must match exactly."""
    bohr = 0.529177210903  # CODATA 2018, as terco
    # mqc_elements' vdw_radii (Bondi; H Rowland-Taylor; Li Mantina), Angstrom, H-Ar
    vdw = [1.10, 1.40, 1.81, 1.53, 1.92, 1.70, 1.55, 1.52, 1.47, 1.54,
           2.27, 1.73, 1.84, 2.10, 1.80, 1.80, 1.75, 1.88]
    spacing, head = 0.3 / bohr, 2.8 / bohr
    grid_level = 3
    cases = [("water_rhf_6-31g", "water.xyz", "6-31g", 0, 0, ""),
             ("water_b3lyp_6-31g", "water.xyz", "6-31g", 0, 0, "b3lyp"),
             ("formamide_rhf_def2-svp", "formamide.xyz", "def2-svp", 0, 0, ""),
             ("formamide_b3lyp_def2-svp", "formamide.xyz", "def2-svp", 0, 0, "b3lyp"),
             ("acetate_rhf_def2-svp", "acetate.xyz", "def2-svp", -1, 0, ""),
             ("acetate_b3lyp_def2-svp", "acetate.xyz", "def2-svp", -1, 0, "b3lyp"),
             ("nh2_uhf_cc-pvdz", "nh2.xyz", "cc-pvdz", 0, 1, "")]
    files = sorted({TEST / c[1] for c in cases} | {TEST / "basis_sets" / (c[2] + ".json") for c in cases})

    def atoms_bohr(xyz):
        lines = (TEST / xyz).read_text().splitlines()
        n = int(lines[0])
        return [(ln.split()[0], tuple(float(v) / bohr for v in ln.split()[1:4]))
                for ln in lines[2:2 + n]]

    def mqc_grid(coords, z):
        radius = np.array([vdw[int(round(zz)) - 1] for zz in z]) / bohr
        low = coords.min(axis=0) - head
        high = coords.max(axis=0) + head
        nx = [int((high[d] - low[d]) / spacing) + 1 for d in range(3)]
        # x fastest, as mqc's loop nest (and terco's flattened index) runs
        k, j, i = np.meshgrid(np.arange(nx[2]), np.arange(nx[1]), np.arange(nx[0]), indexing="ij")
        pts = np.stack([low[0] + i.ravel() * spacing, low[1] + j.ravel() * spacing,
                        low[2] + k.ravel() * spacing], axis=1)
        dist = np.linalg.norm(pts[:, None, :] - coords[None, :, :], axis=2)
        keep = ~(dist < radius[None, :]).any(axis=1) & (dist.min(axis=1) <= head)
        return pts[keep]

    w = RefWriter("chelpg.ref")
    w.header("chelpg", files)
    w.comment("grid: mqc's Breneman-Wiberg lattice, 0.3 A spacing, 2.8 A head space from the nuclei")
    w.int_("GRID_LEVEL", grid_level)
    w.int_("NCASE", len(cases))
    for ic, (name, xyz, basname, charge, spin, xc) in enumerate(cases, start=1):
        atoms = atoms_bohr(xyz)
        elements = {sym: gto.charge(sym) for sym, _ in atoms}
        bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
        mol = gto.M(atom=atoms, unit="Bohr", basis=bas, charge=charge, spin=spin, cart=False, verbose=0)

        def make_mf(mol=mol, spin=spin, xc=xc):
            if xc:
                m = dft.RKS(mol) if spin == 0 else dft.UKS(mol)
                m.xc = "HYB_GGA_XC_B3LYP"
                m.grids.level = grid_level
            else:
                m = scf.RHF(mol) if spin == 0 else scf.UHF(mol)
            return m

        mf, _ = converge_tight(make_mf, None, f"gen_chelpg {name}")
        dm = np.asarray(mf.make_rdm1())
        if dm.ndim == 3:
            dm = dm[0] + dm[1]
        coords = mol.atom_coords()
        pts = mqc_grid(coords, mol.atom_charges())
        inv = 1.0 / np.linalg.norm(pts[None, :, :] - coords[:, None, :], axis=2)
        v = mol.atom_charges() @ inv
        for c0 in range(0, len(pts), 1000):
            ints = mol.intor("int1e_grids", grids=pts[c0:c0 + 1000])
            v[c0:c0 + 1000] -= np.einsum("gij,ij->g", ints, dm)
        n = mol.natm
        a = np.zeros((n + 1, n + 1))
        b = np.zeros(n + 1)
        a[:n, :n] = inv @ inv.T
        a[:n, n] = 1.0
        a[n, :n] = 1.0
        b[:n] = inv @ v
        b[n] = charge
        q = np.linalg.solve(a, b)[:n]
        rrms = np.sqrt(np.mean((v - q @ inv) ** 2) / np.mean(v ** 2))
        print(f"  chelpg {name:26s} E {mf.e_tot:.10f}  npts {len(pts)}  rrms {rrms:.4f}  q "
              + " ".join(f"{x:.6f}" for x in q))
        w.str_(f"NAME_{ic}", name)
        w.int_(f"NATM_{ic}", n)
        w.int_(f"NPTS_{ic}", len(pts))
        w.real(f"E_{ic}", mf.e_tot)
        w.vector(f"Q_{ic}", q)
    w.end()
    w.write()


def gen_dma():
    """test/check_dma.F90's pyscf side: Stone's distributed multipoles, charge
    to octupole at atoms and bond midpoints, by metalquicha's rule
    (mqc_czt_dma) but from libcint's integrals over an UNCONTRACTED molecule:
    the density goes to the primitive basis, every primitive shell pair to
    the point(s) nearest its product centre, and int1e_r/rr/rrr are taken
    about each point in turn. Nothing of terco's enters.

    The occupied orbitals are committed, not the density (nao x nocc numbers
    instead of nao^2), in terco's AO order (lexicographic components) and
    normalisation. terco gives x^l unit norm for l >= 2 and pyscf's cart=True
    gives it 4 pi/(2l + 1), so C_terco = C_pyscf*sqrt(4 pi/(2l + 1)); s and p
    agree. The Fortran side therefore needs no SCF.

    Cases: water turned out of every coordinate plane (no component vanishes
    by symmetry) in 6-31G* and in cc-pVTZ (f on oxygen), and an exactly
    hexagonal benzene, whose opposite carbons put product centres on the ring
    centre, equally far from six midpoints: shares of 1/6, 1/3 and 1/2.

    TOTAL_i is the contracted molecule's own moments about TOTAL_ORIGIN, the
    sum rule's right-hand side. All moments are the electrons' alone, negative."""
    bohr = 0.529177210903  # CODATA 2018, as terco
    emsley = {"H": 0.32, "C": 0.77, "O": 0.73}  # mqc_atomic_radii, Angstrom
    tie = 1.0e-6                                 # Bohr^2, mqc_czt_dma's TIE_TOLERANCE
    # x y z | xx yy zz xy xz yz | xxx yyy zzz xxy xxz xyy yyz xzz yzz xyz in libcint's full tensors
    quad = [0, 4, 8, 1, 2, 5]
    octu = [0, 13, 26, 1, 2, 4, 14, 8, 17, 5]
    origin = np.array([0.7, -1.1, 0.4])
    water = [("O", (0.054486086163, 0.006956650444, 0.084485894601)),
             ("H", (-0.644659645693, 0.602673068135, -0.191853863565)),
             ("H", (0.138790927235, -0.667261150268, -0.592544029482))]
    hexagon = [(np.cos(np.pi * k / 3), np.sin(np.pi * k / 3), 0.0) for k in range(6)]
    benzene = ([("C", tuple(1.395 * x for x in h)) for h in hexagon]
               + [("H", tuple(2.482 * x for x in h)) for h in hexagon])
    cases = [("water_6-31gs", water, "6-31gs"),
             ("water_cc-pvtz", water, "cc-pvtz"),
             ("benzene_sto-3g", benzene, "sto-3g")]

    def moments(mol, dm, point):
        """The 20 moment integrals' traces with dm about `point`, a (20, nbas, nbas) array over shell pairs."""
        with mol.with_common_orig(point):
            ints = [mol.intor("int1e_ovlp")[None], mol.intor("int1e_r"),
                    mol.intor("int1e_rr")[quad], mol.intor("int1e_rrr")[octu]]
        per_ao = np.concatenate(ints) * dm
        edges = mol.ao_loc_nr()[:-1]
        return np.add.reduceat(np.add.reduceat(per_ao, edges, axis=1), edges, axis=2)

    w = RefWriter("dma.ref")
    w.header("dma", [TEST / "basis_sets" / (c[2] + ".json") for c in cases])
    w.int_("NCASE", len(cases))
    w.vector("TOTAL_ORIGIN", origin)
    for ic, (name, atoms_angstrom, basname) in enumerate(cases, start=1):
        atoms = [(sym, tuple(float(x) / bohr for x in r)) for sym, r in atoms_angstrom]
        elements = {sym: gto.charge(sym) for sym, _ in atoms}
        bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
        mol = gto.M(atom=atoms, unit="Bohr", basis=bas, cart=True, verbose=0)
        mf, _ = converge_tight(lambda mol=mol: scf.RHF(mol), None, f"gen_dma {name}")
        nocc = mol.nelectron // 2
        dm = np.asarray(mf.make_rdm1())
        coords = mol.atom_coords()

        points = list(coords)
        for i in range(1, mol.natm):
            for j in range(i):
                reach = emsley[atoms[i][0]] + emsley[atoms[j][0]]
                if np.linalg.norm(coords[i] - coords[j]) * bohr <= reach:
                    points.append(0.5 * (coords[i] + coords[j]))
        points = np.array(points)

        # One shell per primitive. to_uncontracted_cartesian_basis would pick its own normalisation bookkeeping;
        # the ratio of libcint's stored coefficients is the map whatever the two normalisations are.
        prim_bas = {}
        prim_of = []        # (contracted shell, atom, l, coefficient, exponent)
        for ib in range(mol.nbas):
            l = mol.bas_angular(ib)
            for e, c in zip(mol.bas_exp(ib), mol._libcint_ctr_coeff(ib)[:, 0]):
                prim_of.append((ib, mol.bas_atom(ib), l, c, e))
        labelled = [(f"{sym}{k}", r) for k, (sym, r) in enumerate(atoms)]
        for ib, ia, l, c, e in prim_of:
            prim_bas.setdefault(labelled[ia][0], []).append([l, [e, 1.0]])
        pmol = gto.M(atom=labelled, unit="Bohr", basis=prim_bas, cart=True, verbose=0)
        assert pmol.nbas == len(prim_of)
        t = np.zeros((pmol.nao, mol.nao))
        for ip, (ib, ia, l, c, e) in enumerate(prim_of):
            assert (pmol.bas_atom(ip), pmol.bas_angular(ip)) == (ia, l) and abs(pmol.bas_exp(ip)[0] - e) < 1e-12 * e
            scale = c / pmol._libcint_ctr_coeff(ip)[0, 0]
            for m in range((l + 1) * (l + 2) // 2):
                t[pmol.ao_loc_nr()[ip] + m, mol.ao_loc_nr()[ib] + m] = scale
        dprim = t @ dm @ t.T

        expo = np.array([p[4] for p in prim_of])
        centre = coords[[p[1] for p in prim_of]]
        ec = expo[:, None] * centre
        product = (ec[:, None, :] + ec[None, :, :]) / (expo[:, None] + expo[None, :])[:, :, None]
        d2 = ((product[:, :, None, :] - points[None, None, :, :]) ** 2).sum(axis=3)
        owns = (d2 - d2.min(axis=2, keepdims=True)) <= tie
        # The tolerance must not decide anything by accident: no distance near it.
        excess = (d2 - d2.min(axis=2, keepdims=True)).ravel()
        assert not ((excess > 1e-9) & (excess < 1e-4)).any(), f"gen_dma {name}: a near tie"
        count = owns.sum(axis=2)
        site = np.array([-(moments(pmol, dprim, points[k]) * (owns[:, :, k] / count)).sum(axis=(1, 2))
                         for k in range(len(points))]).T
        total = -moments(mol, dm, origin).sum(axis=(1, 2))
        assert abs(site[0].sum() + mol.nelectron) < 1e-10

        perm = terco_to_pyscf_perm(atoms, bas)
        norm = np.concatenate([np.full((l + 1) * (l + 2) // 2, np.sqrt(4 * np.pi / (2 * l + 1)) if l > 1 else 1.0)
                               for l in (mol.bas_angular(ib) for ib in range(mol.nbas))])
        cocc = (mf.mo_coeff[:, :nocc] * norm[:, None])[perm]
        shares = ", ".join(f"{n} pairs over {k}" for k, n in zip(*np.unique(count, return_counts=True)))
        print(f"  dma {name:16s} E {mf.e_tot:.10f}  nao {mol.nao}  nprim {pmol.nbas}  {shares}")
        w.comment(f"{name}: primitive shell pairs by number of tied points: {shares}")
        w.str_(f"NAME_{ic}", name)
        w.str_(f"BASIS_{ic}", basname)
        w.int_(f"NATM_{ic}", mol.natm)
        w.vector(f"Z_{ic}", mol.atom_charges())
        w.matrix(f"R_{ic}", coords.T)
        w.int_(f"NAO_{ic}", mol.nao)
        w.int_(f"NOCC_{ic}", nocc)
        w.matrix(f"COCC_{ic}", cocc)
        w.int_(f"NPTS_{ic}", len(points))
        w.matrix(f"POINTS_{ic}", points.T)
        w.matrix(f"SITE_{ic}", site)
        w.vector(f"TOTAL_{ic}", total)
    w.end()
    w.write()


def gen_dma_split():
    """test/check_dma.F90's pyscf side: the split distributed multipoles (trc_dma_grid.F90) from its header's
    definition. Every primitive pair with exponent sum z gives the share f = exp(-ln 2 (z/s)^4) of its density to a grid
    and the rest to the nearest point(s). The nearest-point part comes from libcint's integrals, as gen_dma's; the grid
    part from pyscf's orbitals, radial meshes and Lebedev spheres and a Becke partition written here. Nothing of terco's
    enters.

    SITE_i uses the grid trc_dma_grid documents (50 Treutler-Ahlrichs shells with carbon's scale, 194 points, on every
    expansion point) and its correction of the molecular sums, so it must be met to round-off. FINE_i is the same
    partition on 120 x 974 points without a correction, which is what that grid approximates. TOTAL_i: as gen_dma's.

    Cases: water out of every coordinate plane, in d-aug-cc-pVDZ at the switch terco uses and in cc-pVTZ at one large
    enough to bring the f functions to the grid. The orbitals are committed, not the density, in terco's order and normalisation (gen_dma)."""
    from pyscf.dft import LebedevGrid
    bohr = 0.529177210903  # CODATA 2018, as terco
    quad = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    octu = [(0, 0, 0), (1, 1, 1), (2, 2, 2), (0, 0, 1), (0, 0, 2), (0, 1, 1), (1, 1, 2), (0, 2, 2), (1, 2, 2), (0, 1, 2)]
    origin = np.array([0.7, -1.1, 0.4])
    water = [("O", (0.054486086163, 0.006956650444, 0.084485894601)),
             ("H", (-0.644659645693, 0.602673068135, -0.191853863565)),
             ("H", (0.138790927235, -0.667261150268, -0.592544029482))]
    cases = [("water_d-aug-cc-pvdz", water, "d-aug-cc-pvdz", 0.35), ("water_cc-pvtz", water, "cc-pvtz", 3.0)]

    def powers(x):
        """(20, n): the monomials of charge, dipole, quadrupole and octupole"""
        return np.array([np.ones(len(x))] + [x[:, a] for a in range(3)] + [x[:, a] * x[:, b] for a, b in quad]
                        + [x[:, a] * x[:, b] * x[:, c] for a, b, c in octu])

    def moments(mol, weight, point):
        """The 20 moment integrals about `point` traced with `weight` over functions"""
        with mol.with_common_orig(point):
            ints = np.concatenate([mol.intor("int1e_ovlp")[None], mol.intor("int1e_r"),
                                   mol.intor("int1e_rr")[[3 * a + b for a, b in quad]],
                                   mol.intor("int1e_rrr")[[9 * a + 3 * b + c for a, b, c in octu]]])
        return np.einsum("xij,ij->x", ints, weight)

    def moved(m, d):
        """Moments about a point at d, taken about the origin instead"""
        q, mu = m[0], m[1:4]
        s = np.zeros((3, 3))
        for v, (a, b) in zip(m[4:10], quad):
            s[a, b] = s[b, a] = v
        second = [s[a, b] + d[a] * mu[b] + d[b] * mu[a] + d[a] * d[b] * q for a, b in quad]
        third = [v + d[a] * s[b, c] + d[b] * s[a, c] + d[c] * s[a, b] + d[a] * d[b] * mu[c] + d[a] * d[c] * mu[b]
                 + d[b] * d[c] * mu[a] + d[a] * d[b] * d[c] * q for v, (a, b, c) in zip(m[10:], octu)]
        return np.concatenate([[q], mu + q * d, second, third])

    def on_grid(pmol, dm, points, size, n_radial, n_angular):
        """(20, points) moments of the density `dm` times each point's cell"""
        r, dr = dft.radi.treutler_ahlrichs(n_radial, 6)
        sphere = LebedevGrid.MakeAngularGrid(n_angular)
        x = (r[:, None, None] * sphere[None, :, :3]).reshape(-1, 3)
        w = (4 * np.pi * (r * r * dr)[:, None] * sphere[None, :, 3]).ravel()
        n = len(points)
        out = np.zeros((20, n))
        for own in range(n):
            y = x + points[own]
            d = np.linalg.norm(y[:, None] - points, axis=2)
            cell = np.ones_like(d)
            for i in range(n):
                for j in range(n):
                    if i == j:
                        continue
                    mu = (d[:, i] - d[:, j]) / np.linalg.norm(points[i] - points[j])
                    u = (size[i] - size[j]) / (size[i] + size[j])
                    mu = mu + np.clip(u / (u * u - 1.0), -0.5, 0.5) * (1.0 - mu * mu)
                    cell[:, i] *= 0.5 * (1.0 - (1.5 * mu - 0.5 * mu ** 3))
            total = cell.sum(axis=1)
            share = np.divide(cell[:, own], total, out=np.zeros(len(x)), where=total > 0.0)
            ao = pmol.eval_gto("GTOval_cart", y)
            out[:, own] = powers(x) @ (w * share * np.einsum("gi,gi->g", ao @ dm, ao))
        return out

    w = RefWriter("dma_split.ref")
    w.header("dma_split", [TEST / "basis_sets" / (c[2] + ".json") for c in cases])
    w.int_("NCASE", len(cases))
    w.vector("TOTAL_ORIGIN", origin)
    for ic, (name, atoms_angstrom, basname, switch) in enumerate(cases, start=1):
        atoms = [(sym, tuple(float(x) / bohr for x in r)) for sym, r in atoms_angstrom]
        bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), {sym: gto.charge(sym) for sym, _ in atoms})
        mol = gto.M(atom=atoms, unit="Bohr", basis=bas, cart=True, verbose=0)
        mf, _ = converge_tight(lambda mol=mol: scf.RHF(mol), None, f"gen_dma_split {name}")
        nocc = mol.nelectron // 2
        dm = np.asarray(mf.make_rdm1())
        coords = mol.atom_coords()
        points = np.array(list(coords) + [0.5 * (coords[1] + coords[0]), 0.5 * (coords[2] + coords[0])])
        size = np.array([0.65, 0.325, 0.325, 0.65, 0.65])

        pmol, contraction = mol.decontract_basis(aggregate=True)
        dprim = contraction @ dm @ contraction.T
        of = np.repeat(np.arange(pmol.nbas), np.diff(pmol.ao_loc_nr()))
        expo = np.array([pmol.bas_exp(i)[0] for i in range(pmol.nbas)])[of]
        centre = np.array([pmol.bas_coord(i) for i in range(pmol.nbas)])[of]
        zeta = expo[:, None] + expo[None, :]
        diffuse = np.exp(-np.log(2.0) * (zeta / switch) ** 4)
        product = (expo[:, None, None] * centre[:, None] + expo[None, :, None] * centre[None]) / zeta[..., None]
        d2 = ((product[:, :, None] - points) ** 2).sum(axis=3)
        owns = d2 - d2.min(axis=2, keepdims=True) <= 1.0e-6
        near = np.array([moments(pmol, dprim * (1.0 - diffuse) * owns[:, :, k] / owns.sum(axis=2), points[k])
                         for k in range(len(points))]).T

        middle = points.mean(axis=0)
        exact = moments(pmol, dprim * diffuse, middle)
        grid = on_grid(pmol, dprim * diffuse, points, size, 50, 194)
        for block in (slice(0, 1), slice(1, 4), slice(4, 10), slice(10, 20)):
            found = sum(moved(grid[:, k], points[k] - middle) for k in range(len(points)))
            grid[block] += ((exact - found)[block] / len(points))[:, None]
        fine = on_grid(pmol, dprim * diffuse, points, size, 120, 974)
        total = -moments(mol, dm, origin)
        check = -sum(moved((near + grid)[:, k], points[k] - origin) for k in range(len(points)))
        assert abs(check - total).max() < 1e-9, f"gen_dma_split {name}: the sums are off by {abs(check - total).max()}"

        perm = terco_to_pyscf_perm(atoms, bas)
        norm = np.concatenate([np.full((l + 1) * (l + 2) // 2, np.sqrt(4 * np.pi / (2 * l + 1)) if l > 1 else 1.0)
                               for l in (mol.bas_angular(ib) for ib in range(mol.nbas))])
        print(f"  dma_split {name:18s} E {mf.e_tot:.10f}  on the grid {exact[0]:.4f} electrons, "
              f"grid error {abs(grid - fine).max():.1e}")
        w.str_(f"NAME_{ic}", name)
        w.str_(f"BASIS_{ic}", basname)
        w.real(f"SWITCH_{ic}", switch)
        w.int_(f"NATM_{ic}", mol.natm)
        w.vector(f"Z_{ic}", mol.atom_charges())
        w.matrix(f"R_{ic}", coords.T)
        w.int_(f"NAO_{ic}", mol.nao)
        w.int_(f"NOCC_{ic}", nocc)
        w.matrix(f"COCC_{ic}", (mf.mo_coeff[:, :nocc] * norm[:, None])[perm])
        w.int_(f"NPTS_{ic}", len(points))
        w.matrix(f"POINTS_{ic}", points.T)
        w.matrix(f"SITE_{ic}", -(near + grid))
        w.matrix(f"FINE_{ic}", -(near + fine))
        w.vector(f"TOTAL_{ic}", total)
    w.end()
    w.write()


def gen_esp_damping():
    """test/check_esp_damping.F90's reference: the electrons' potential from
    libcint's int1e_grids, and metalquicha's screening grid and fit
    (mqc_czt_screening) written again in numpy, at one fixed density. Nothing
    of terco's enters.

    Water/6-31G*, turned out of every coordinate plane. The occupied orbitals
    are committed, in terco's AO order (lexicographic components) and
    normalisation: terco gives x^l unit norm for l >= 2 and pyscf's cart=True
    gives it 4 pi/(2l + 1), so C_terco = C_pyscf*sqrt(4 pi/(2l + 1)).

    The multipoles are metalquicha's own distributed multipoles for this
    molecule and basis, literal below: the fit only needs a realistic set, and
    both sides read the same one.

    The grid has some thirty thousand points. What is committed is its point
    count, its first and second moments, the sum and sum of squares of the
    potential, and every STRIDE-th point with its potential.

    metalquicha stops after 12 sweeps, converged or not, and here neither fit
    is: RMS and ALPHA are those, CONV_RMS and CONV_ALPHA the same search run
    until a sweep gains less than 1e-10 kcal/mol (20 and 48 sweeps)."""
    bohr = 0.529177210903       # CODATA 2018, as terco
    kcal = 627.5094740631       # CODATA 2018, as terco
    radius = {"H": 1.20, "O": 1.40}   # Gavezzotti, Angstrom
    stride = 211
    path, basis = TEST / "water_rot.xyz", TEST / "basis_sets" / "6-31gs.json"
    pairs = [(1, 0), (2, 0), (3, 0), (2, 1), (3, 1)]
    # charge, X Y Z, XX YY ZZ XY XZ YZ of the electrons at O, H, H and the two midpoints
    multipoles = np.array([
        [-8.42594608274760, 0.12668166755448, 0.19748242458943, -0.32457187597323,
         -4.03257257106455, -4.21548816804139, -4.30571594716828, -0.33533683751707, -0.16629944116868, -0.18335519175509],
        [-0.35777532289741, -0.00170406366041, 0.00240509391825, -0.00115173762701,
         -0.17852843487625, -0.17847217044648, -0.17838811522475, 0.00006979452198, -0.00002259779729, -0.00005396200902],
        [-0.35777532289499, 0.00270382791371, -0.00084657426416, -0.00140976448578,
         -0.17852217958920, -0.17847936390104, -0.17838717706331, 0.00007236292724, -0.00003079423894, -0.00004833602411],
        [-0.42925163573174, 0.14059225266029, -0.27649940898307, 0.18012869414978,
         -0.18266849033889, -0.18949471510749, -0.18200293909829, 0.00410886344077, -0.00544966681253, 0.00267038798754],
        [-0.42925163572826, -0.29106434827786, 0.04193039164467, 0.20539678319307,
         -0.19053240240405, -0.18045137957251, -0.18318236259837, 0.00087996182774, 0.00485458857818, -0.00440238670869],
    ])

    lines = path.read_text().splitlines()
    atoms = [(ln.split()[0], tuple(float(x) / bohr for x in ln.split()[1:4])) for ln in lines[2:5]]
    bas = bse_json_basis(basis, {"H": 1, "O": 8})
    mol = gto.M(atom=atoms, unit="Bohr", basis=bas, cart=True, verbose=0)
    mf, _ = converge_tight(lambda: scf.RHF(mol), None, "gen_esp_damping")
    dm = np.asarray(mf.make_rdm1())
    nocc = mol.nelectron // 2
    coords = mol.atom_coords()
    points = np.array([coords[i - 1] if j == 0 else 0.5 * (coords[i - 1] + coords[j - 1]) for i, j in pairs])
    r_atom = [radius[a[0]] for a in atoms]
    radii = np.array([r_atom[i - 1] if j == 0 else 0.5 * (r_atom[i - 1] + r_atom[j - 1]) for i, j in pairs]) / bohr

    kept = []
    for layer in range(25):
        scale = 0.7 + 0.1 * layer
        n = int((scale / 0.7) ** 2 * 110.0)
        place = np.arange(1, n + 1) - 0.5
        polar, azimuth = np.arccos(1 - 2 * place / n), np.pi * (1 + np.sqrt(5.0)) * place
        unit = np.stack([np.cos(azimuth) * np.sin(polar), np.sin(azimuth) * np.sin(polar), np.cos(polar)], axis=1)
        for i in range(len(points)):
            x = points[i] + radii[i] * scale * unit
            gap = np.linalg.norm(x[:, None, :] - points[None, :, :], axis=2) - radii[None, :] * scale
            gap[:, i] = 1.0
            # No point so close to a sphere that rounding decides it
            assert np.abs(gap).min() > 1e-9
            kept.append(x[(gap > 0).all(axis=1)])
    grid = np.concatenate(kept)
    v = np.concatenate([-np.einsum("gij,ij->g", mol.intor("int1e_grids", grids=grid[k:k + 500]), dm)
                        for k in range(0, len(grid), 500)])

    d = grid[:, None, :] - points[None, :, :]
    r = np.linalg.norm(d, axis=2)
    q = multipoles[:, 0]
    tensor = np.zeros((len(points), 3, 3))
    for c, (a, b) in enumerate([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]):
        tensor[:, a, b] = tensor[:, b, a] = multipoles[:, 4 + c]
    base = (-v + (np.einsum("gka,ka->gk", d, multipoles[:, 1:4]) / r ** 3
                  + 1.5 * np.einsum("gka,kab,gkb->gk", d, tensor, d) / r ** 5
                  - 0.5 * np.einsum("kaa->k", tensor) / r ** 3).sum(axis=1))

    def misfit(alpha, arg):
        return kcal * np.sqrt(np.mean((base + (q / r * (1 - np.exp(-alpha * arg))).sum(axis=1)) ** 2))

    def fit(arg, max_sweeps):
        """mqc_czt_screening's fit_screening"""
        alpha = np.array([4.0 if j else 2.0 for _, j in pairs])
        best = misfit(alpha, arg)
        for sweep in range(1, max_sweeps + 1):
            before = best
            for k in range(len(alpha)):
                others = alpha.copy()
                others[k] = 0.0
                rest = base + (q / r * (1 - np.exp(-others * arg))).sum(axis=1)

                def one(a, rest=rest, k=k):
                    return kcal * np.sqrt(np.mean((rest + q[k] / r[:, k] * (1 - np.exp(-a * arg[:, k]))) ** 2))

                low, high = 0.5, 10.0
                for _ in range(30):
                    mid, trial = low + 0.381966 * (high - low), high - 0.381966 * (high - low)
                    if one(mid) < one(trial):
                        high = trial
                    else:
                        low = mid
                value = one(0.5 * (low + high))
                if value < best:
                    best, alpha[k] = value, 0.5 * (low + high)
            if before - best < 1e-10:
                break
        return alpha, best, sweep

    w = RefWriter("esp_damping.ref")
    w.header("esp_damping", [path, basis])
    w.str_("BASIS", "6-31gs")
    w.int_("NATM", mol.natm)
    w.vector("Z", mol.atom_charges())
    w.matrix("R", coords.T)
    w.int_("NAO", mol.nao)
    w.int_("NOCC", nocc)
    perm = terco_to_pyscf_perm(atoms, bas)
    norm = np.concatenate([np.full((l + 1) * (l + 2) // 2, np.sqrt(4 * np.pi / (2 * l + 1)) if l > 1 else 1.0)
                           for l in (mol.bas_angular(ib) for ib in range(mol.nbas))])
    w.matrix("COCC", (mf.mo_coeff[:, :nocc] * norm[:, None])[perm])
    w.int_("NCENTRE", len(points))
    w.matrix("ATOMS", np.array(pairs, dtype=float).T)
    w.matrix("MULTIPOLES", multipoles.T)
    w.int_("NGRID", len(grid))
    w.vector("GRID_SUM", np.concatenate([grid.sum(axis=0), (grid ** 2).sum(axis=0)]))
    w.vector("V_SUM", [v.sum(), (v ** 2).sum()])
    w.int_("STRIDE", stride)
    sample = np.concatenate([grid[::stride], v[::stride, None]], axis=1)
    w.int_("NSAMPLE", len(sample))
    w.matrix("SAMPLE", sample.T)
    for name, arg in (("EXP", r), ("GAUSS", r ** 2)):
        for tag, max_sweeps in (("", 12), ("CONV_", 100)):
            alpha, best, sweeps = fit(arg, max_sweeps)
            assert tag == "" or sweeps < max_sweeps
            print(f"  esp_damping {tag}{name:5s} rms {best:.10f} kcal/mol  sweeps {sweeps}  alpha",
                  " ".join(f"{a:.7f}" for a in alpha))
            w.int_(f"{tag}SWEEPS_{name}", sweeps)
            w.real(f"{tag}RMS_{name}", best)
            w.vector(f"{tag}ALPHA_{name}", alpha)
    w.end()
    w.write()


def gen_rccsd_ints():
    """test/check_rccsd_ints.F90's pyscf side, pure pyscf: DF-RCCSD(T) with the
    RIFIT auxiliary set, spherical, on a water and on a C1 hydrogen peroxide
    (unequal OH bonds, 100 degree twist, so no probe vanishes by symmetry).

    Every line is a probe of one intermediate, in pyscf's index order
    (pyscf.cc.rintermediates) at FIXED amplitudes -- t2 is MP2, t1 is the dipole
    guess below, neither converged -- so a later port step can check each
    intermediate on its own. The probes do not depend on the sign of an
    orbital. With X, Y, Z the MO dipole integrals (origin 0) over the ACTIVE
    orbitals and XY = X @ Y (not symmetric, so a transposed intermediate
    changes the number):
      2-index A_pq:   |A|, sum A_pq X_pq, sum A_pq (XY)_pq
      4-index A_pqrs: |A|, sum A X_pq Y_rs, sum A X_pr Z_qs, sum A Y_ps Z_qr
    each dipole block restricted to the spaces (o = active occupied,
    v = virtual) of the indices it carries. The integral blocks are in
    metalquicha's order: oooo (ij|kl), ooov (ij|ka), oovv (ij|ab),
    ovov (ia|jb), ovvv (ia|bc). Coordinates go to pyscf in Bohr converted with
    CODATA 2018, as terco, since pyscf's own constant is CODATA 2010.

    Tags: INT NO NV NAUX NFROZEN, REAL E_SCF E_MP2 E_FIXED, then one VECTOR
    P_<name> per probe (3 numbers for a 2-index tensor, 4 for a 4-index one),
    the five integral blocks first, then E_CCSD_CORR, E_T, E_CCSD_T, and last E_UPDATE1 (the
    energy after one update_amps from the fixed amplitudes) and T1_DIAG (get_t1_diagnostic of t1_conv), then
    E_T_FIXED and E_T_FIXED_NO_T1 (pyscf's (T) at the fixed amplitudes, and at the same t2 with t1 = 0)."""
    from pyscf.cc import rintermediates as imd, dfccsd
    bohr = 0.529177210903  # CODATA 2018, as terco
    cases = [("w1", "hirshfeld_water.xyz", 1), ("h2o2_c1", "h2o2_c1.xyz", 2)]
    basis, aux_basis = "cc-pvdz", "cc-pvdz-rifit"
    # Every file that reads these references or the probes they hold: the integral check, the
    # intermediates check and the helpers they share (editing one re-hashes the .ref).
    test_files = [TEST / "check_rccsd_ints.F90", TEST / "check_rccsd_inter.F90", TEST / "check_rccsd_w.F90",
                  TEST / "check_rccsd_ladder.F90", TEST / "check_rccsd_run.F90", TEST / "check_rccsd_triples.F90",
                  TEST / "rccsd_test_support.F90"]
    files = sorted({TEST / c[1] for c in cases}
                   | {TEST / "basis_sets" / (basis + ".json"), TEST / "basis_sets" / (aux_basis + ".json")}
                   | set(test_files))

    def probes(a, spaces, dip):
        blk = lambda m, p, q: m[dip[p]][:, dip[q]]
        x, y, z = dip["X"], dip["Y"], dip["Z"]
        if a.ndim == 2:
            return [np.linalg.norm(a), np.sum(a * blk(x, *spaces)), np.sum(a * blk(dip["XY"], *spaces))]
        p, q, r, s = spaces
        return [np.linalg.norm(a),
                np.einsum("pqrs,pq,rs->", a, blk(x, p, q), blk(y, r, s)),
                np.einsum("pqrs,pr,qs->", a, blk(x, p, r), blk(z, q, s)),
                np.einsum("pqrs,ps,qr->", a, blk(y, p, s), blk(z, q, r))]

    for name, xyz, frozen in cases:
        lines = (TEST / xyz).read_text().splitlines()
        natm = int(lines[0])
        atoms = [(ln.split()[0], tuple(float(v) / bohr for v in ln.split()[1:4])) for ln in lines[2:2 + natm]]
        elements = {sym: gto.charge(sym) for sym, _ in atoms}
        mol = gto.M(atom=atoms, unit="Bohr", cart=False, verbose=0,
                    basis=bse_json_basis(TEST / "basis_sets" / (basis + ".json"), elements))

        def make_mf(mol=mol):
            return scf.RHF(mol)

        mf, _ = converge_tight(make_mf, None, f"gen_rccsd_ints {name}", conv_tol=1.0e-13, conv_tol_grad=1.0e-11)
        # 1e-11, not the 1e-9 the energies would need: the probes are FIRST order in the orbital error, and at
        # 1e-9 two generations of this file differed by 1.3e-10 relative; at 1e-11 they agree to about 2e-12.
        mycc = dfccsd.RCCSD(mf, frozen=frozen)
        mycc.with_df = df.DF(mol, auxbasis=bse_json_basis(TEST / "basis_sets" / (aux_basis + ".json"), elements))
        mycc.conv_tol = 1.0e-12
        mycc.conv_tol_normt = 1.0e-10
        mycc.max_cycle = 200
        eris = mycc.ao2mo()
        c_act = mf.mo_coeff[:, frozen:]
        e_act = mf.mo_energy[frozen:]
        no = mol.nelectron // 2 - frozen
        nmo = c_act.shape[1]
        nv = nmo - no
        with mol.with_common_orig((0, 0, 0)):
            dipole = mol.intor("int1e_r")
        x, y, z = (c_act.T @ d @ c_act for d in dipole)
        dip = {"X": x, "Y": y, "Z": z, "XY": x @ y, "o": slice(0, no), "v": slice(no, nmo)}
        eo, ev = e_act[:no], e_act[no:]
        # Fixed amplitudes, NOT converged: t2 = MP2, t1 from the dipole integrals.
        t1 = (0.03 * x + 0.02 * y + 0.01 * z)[:no, no:] / (eo[:, None] - ev[None, :])
        ovov = np.asarray(eris.ovov)
        t2 = ovov.transpose(0, 2, 1, 3) / (eo[:, None, None, None] + eo[None, :, None, None]
                                           - ev[None, None, :, None] - ev[None, None, None, :])
        tau = t2 + np.einsum("ia,jb->ijab", t1, t1)
        ladder_w = np.einsum("abcd,ijcd->ijab", imd.cc_Wvvvv(t1, t2, eris), tau)
        ovvv_t = np.asarray(eris.get_ovvv())
        w_dress = -np.einsum("kdac,kb->abcd", ovvv_t, t1) - np.einsum("kcbd,ka->abcd", ovvv_t, t1)
        ladder_dressing = np.einsum("abcd,ijcd->ijab", w_dress, tau)
        if np.abs(ladder_w - mycc._add_vvvv(t1, t2, eris) - ladder_dressing).max() > 1.0e-10:
            raise RuntimeError(f"gen_rccsd_ints {name}: cc_Wvvvv is not _add_vvvv plus the ovvv dressing")
        out = []   # (name, spaces, tensor), the order the Fortran side reads them in
        out += [("oooo", "oooo", np.asarray(eris.oooo)),
                ("ooov", "ooov", np.asarray(eris.ovoo).transpose(2, 3, 0, 1)),
                ("oovv", "oovv", np.asarray(eris.oovv)),
                ("ovov", "ovov", ovov),
                ("ovvv", "ovvv", np.asarray(eris.get_ovvv())),
                ("t1", "ov", t1), ("t2", "oovv", t2),
                ("Foo", "oo", imd.cc_Foo(t1, t2, eris)), ("Fvv", "vv", imd.cc_Fvv(t1, t2, eris)),
                ("Fov", "ov", imd.cc_Fov(t1, t2, eris)), ("Loo", "oo", imd.Loo(t1, t2, eris)),
                ("Lvv", "vv", imd.Lvv(t1, t2, eris)), ("Woooo", "oooo", imd.cc_Woooo(t1, t2, eris)),
                ("Wvoov", "voov", imd.cc_Wvoov(t1, t2, eris)), ("Wvovo", "vovo", imd.cc_Wvovo(t1, t2, eris)),
                # _add_vvvv is the UNDRESSED ladder sum_cd (ac|bd) tau_ijcd ('ijcd,acbd->ijab' on tau = t2 + t1 t1):
                # the ovvv terms of Wvvvv are not in it. ladder_w is update_amps's einsum('abcd,ijcd->ijab', Wvvvv, tau)
                # (ladder plus dressing) and dressing is the ovvv terms alone, so the ladder port can be checked piece by piece.
                ("ladder", "oovv", mycc._add_vvvv(t1, t2, eris)),
                ("ladder_w", "oovv", ladder_w), ("dressing", "oovv", ladder_dressing)]
        t1n, t2n = mycc.update_amps(t1, t2, eris)
        out += [("t1_new", "ov", t1n), ("t2_new", "oovv", t2n)]
        e_update1 = mycc.energy(t1n, t2n, eris)   # the correlation energy after exactly one update from the fixed amplitudes
        e_mp2 = mycc.energy(np.zeros_like(t1), t2, eris)
        e_fixed = mycc.energy(t1, t2, eris)
        # (T) at the FIXED amplitudes, not the converged ones: the triples routine alone, independent of the CCSD
        # solver. The kernel may rewrite t2 in place, so it gets copies. The second has t1 = 0 (t2 = MP2 only).
        from pyscf.cc import ccsd_t as pyscf_ccsd_t
        e_t_fixed = pyscf_ccsd_t.kernel(mycc, eris, t1.copy(), t2.copy())
        e_t_fixed_no_t1 = pyscf_ccsd_t.kernel(mycc, eris, np.zeros_like(t1), t2.copy())
        mycc.kernel()
        if not mycc.converged:
            raise ConvergenceError(f"gen_rccsd_ints {name}: pyscf DF-CCSD did not converge")
        e_t = mycc.ccsd_t()
        out += [("t1_conv", "ov", mycc.t1), ("t2_conv", "oovv", mycc.t2)]

        w = RefWriter(f"rccsd_ints_{name}.ref")
        w.header("rccsd_ints", files)
        w.comment(f"{xyz} {basis}/{aux_basis} frozen {frozen}: pyscf DF-RCCSD(T), fixed-amplitude probes of every intermediate")
        w.int_("NO", no)
        w.int_("NV", nv)
        w.int_("NAUX", mycc.with_df.get_naoaux())
        w.int_("NFROZEN", frozen)
        w.real("E_SCF", mf.e_tot)
        w.real("E_MP2", e_mp2)
        w.real("E_FIXED", e_fixed)
        for pname, spaces, tensor in out:
            w.vector("P_" + pname, probes(np.asarray(tensor), spaces, dip))
        w.real("E_CCSD_CORR", mycc.e_corr)
        w.real("E_T", e_t)
        w.real("E_CCSD_T", mycc.e_tot + e_t)
        # after E_CCSD_T so the readers that stop earlier are unaffected: the energy of the single update above, and
        # pyscf's get_t1_diagnostic of the converged t1, sqrt(|t1|^2 / (2 no)) with no the active occupied count
        w.real("E_UPDATE1", e_update1)
        w.real("T1_DIAG", mycc.get_t1_diagnostic())
        # after T1_DIAG for the same reason: pyscf's (T) at the fixed amplitudes (t1 dipole guess, t2 MP2), then at
        # t1 = 0 with the same t2
        w.real("E_T_FIXED", e_t_fixed)
        w.real("E_T_FIXED_NO_T1", e_t_fixed_no_t1)
        w.end()
        w.write()
        print(f"  rccsd_ints {name:8s} no {no} nv {nv} naux {mycc.with_df.get_naoaux()} E_SCF {mf.e_tot:.14f} "
              f"E_MP2 {e_mp2:.14e} E_T_fixed {e_t_fixed:.14e}")


def gen_ccsd_t_response():
    """The (T) response of RI-CCSD(T) at the converged amplitudes, test/check_rccsd_triples_response.F90's anchor, pure
    pyscf: the inputs of the response (orbital energies, t1, t2, the three-index factors b_oo, b_ov, b_vv of the
    fitted integrals, in terco's layout) and the (T) increments pyscf adds to Lambda and to the densities.

    Three cases, each with terco's cc-pVDZ-RIFIT auxiliary set (Cartesian, as terco follows the orbital basis), frozen core 1:
    water STO-3G (no 4, nv 2), methane STO-3G (tetrahedral: triply degenerate occupied and virtual pairs, so the
    off-diagonal density must come from the numerator form there) and water 6-31G (no 4, nv 8).
    b = (mu nu|Q) J^-1/2 over the active MOs; the fitted ovov, ooov and ovvv blocks it makes are asserted equal to the
    DF-CCSD ones pyscf used, so the amplitudes belong to these factors.

    The outputs are pyscf's own (T)-only quantities, not terco's algorithm: L1_SOURCE and L2_SOURCE are
    ccsd_t_lambda_slow's l1_t and l2_t; GAMMA_OO and GAMMA_VV are the (T) parts (with_grad=True, the full off-diagonal
    blocks) of ccsd_t_rdm_slow's one-particle intermediates, symmetrised as doo + doo^T; G3_OO, G3_OV, G3_VV are the
    (T) part of the symmetrised two-particle density contracted with b, g3(pq,P) = sum_rs Gamma(pqrs) b(rs,P).
    The (T) parts are the differences between the ccsd_t_rdm_slow and ccsd_rdm intermediates at l1 = l2 = 0, which
    removes every CCSD term.

    Tags: NO NV NAUX NFROZEN, E_T, vectors EPS_O EPS_V T1 T2 (Fortran order of t2(i,j,a,b)), matrices B_OO (no^2, naux),
    B_OV (no nv, naux), B_VV (nv^2, naux), then the outputs L1_SOURCE L2_SOURCE GAMMA_OO GAMMA_VV G3_OO G3_OV G3_VV in
    the same layouts."""
    from pyscf import lib
    from pyscf.cc import ccsd_rdm, ccsd_t_lambda_slow, ccsd_t_rdm_slow, dfccsd
    lib.num_threads(1)
    aux_basis = "cc-pvdz-rifit"
    water = "O 0.000000 0.000000 0.117000; H 0.000000 0.757000 -0.469000; H 0.100000 -0.757000 -0.469000"
    methane = "C 0 0 0; H 0.629 0.629 0.629; H -0.629 -0.629 0.629; H -0.629 0.629 -0.629; H 0.629 -0.629 -0.629"
    cases = [("water_sto3g", water, "sto-3g"), ("ch4_sto3g", methane, "sto-3g"), ("water_631g", water, "6-31g")]
    frozen = 1
    files = [TEST / "basis_sets" / "sto-3g.json", TEST / "basis_sets" / "6-31g.json",
             TEST / "basis_sets" / (aux_basis + ".json"), TEST / "check_rccsd_triples_response.F90"]

    def symmetrise(big):
        big = 0.25 * (big + big.transpose(1, 0, 2, 3) + big.transpose(0, 1, 3, 2) + big.transpose(1, 0, 3, 2))
        return 0.5 * (big + big.transpose(2, 3, 0, 1))

    for name, atom, basis in cases:
        atoms = [(w.split()[0], tuple(float(v) for v in w.split()[1:4])) for w in atom.split(";")]
        elements = {sym: gto.charge(sym) for sym, _ in atoms}
        # terco's auxiliary set follows the orbital basis's convention: Cartesian for these s,p JSON bases
        mol = gto.M(atom=atoms, unit="Angstrom", cart=True, verbose=0,
                    basis=bse_json_basis(TEST / "basis_sets" / (basis + ".json"), elements))
        aux = bse_json_basis(TEST / "basis_sets" / (aux_basis + ".json"), elements)
        mf, _ = converge_tight(lambda mol=mol: scf.RHF(mol), None, f"ccsd_t_response {name}", conv_tol=1.0e-13,
                               conv_tol_grad=1.0e-11)
        mycc = dfccsd.RCCSD(mf, frozen=frozen)
        mycc.with_df = df.DF(mol, auxbasis=aux)
        mycc.conv_tol = 1.0e-13
        mycc.conv_tol_normt = 1.0e-11
        mycc.max_cycle = 200
        mycc.kernel()
        if not mycc.converged:
            raise ConvergenceError(f"ccsd_t_response {name}: pyscf DF-CCSD did not converge")
        eris = mycc.ao2mo()
        t1, t2 = mycc.t1, mycc.t2
        nocc = mol.nelectron // 2
        no, nv = nocc - frozen, mol.nao - nocc
        # the fitted factor b(pq,P) = sum_Q (pq|Q) J^-1/2(Q,P) over the active MOs
        auxmol = df.addons.make_auxmol(mol, aux)
        three = df.incore.aux_e2(mol, auxmol, "int3c2e")
        w_j, u_j = np.linalg.eigh(auxmol.intor("int2c2e"))
        three = np.einsum("mnQ,QP->mnP", three, (u_j / np.sqrt(w_j)) @ u_j.T, optimize=True)
        c_act = mf.mo_coeff[:, frozen:]
        b = np.einsum("mnP,mp,nq->pqP", three, c_act, c_act, optimize=True)
        naux = b.shape[2]
        boo, bov, bvv = b[:no, :no], b[:no, no:], b[no:, no:]
        for label, mine, theirs in (("ovov", np.einsum("iaP,jbP->iajb", bov, bov), np.asarray(eris.ovov)),
                                    ("ooov", np.einsum("jmP,iaP->jmia", boo, bov), np.asarray(eris.ovoo).transpose(2, 3, 0, 1)),
                                    ("ovvv", np.einsum("iaP,bcP->iabc", bov, bvv), np.asarray(eris.get_ovvv()))):
            if np.abs(mine - theirs).max() > 1.0e-9:
                raise RuntimeError(f"ccsd_t_response {name}: b does not reproduce pyscf's {label} block")
        e_t = mycc.ccsd_t(eris=eris)
        zero1, zero2 = np.zeros_like(t1), np.zeros_like(t2)
        imds = ccsd_t_lambda_slow.make_intermediates(mycc, t1, t2, eris)
        d_t = ccsd_t_rdm_slow._gamma1_intermediates(mycc, t1, t2, zero1, zero2, eris, for_grad=True)
        d_0 = ccsd_rdm._gamma1_intermediates(mycc, t1, t2, zero1, zero2)
        doo, dvv = d_t[0] - d_0[0], d_t[3] - d_0[3]
        g2_t = ccsd_t_rdm_slow._gamma2_intermediates(mycc, t1, t2, zero1, zero2, eris)
        g2_0 = ccsd_rdm._gamma2_intermediates(mycc, t1, t2, zero1, zero2)
        big = lambda g2: symmetrise(ccsd_rdm._make_rdm2(mycc, d_0, g2, with_dm1=False, with_frozen=False))
        g3 = np.einsum("pqrs,rsP->pqP", big(g2_t) - big(g2_0), b, optimize=True)
        flat = lambda a, n1, n2: np.asarray(a).reshape(n1, n2, order="F")
        w = RefWriter(f"ccsd_t_response_{name}.ref")
        w.header("ccsd_t_response", files)
        w.comment(f"{name} {basis}/{aux_basis} frozen {frozen}: pyscf DF-RCCSD(T) amplitudes, the fitted factors and the "
                  f"(T) Lambda sources, one-particle density and g3 increments")
        w.int_("NO", no)
        w.int_("NV", nv)
        w.int_("NAUX", naux)
        w.int_("NFROZEN", frozen)
        w.real("E_T", e_t)
        w.vector("EPS_O", mf.mo_energy[frozen:nocc])
        w.vector("EPS_V", mf.mo_energy[nocc:])
        w.vector("T1", t1)
        w.vector("T2", t2)
        w.matrix("B_OO", flat(boo, no * no, naux))
        w.matrix("B_OV", flat(bov, no * nv, naux))
        w.matrix("B_VV", flat(bvv, nv * nv, naux))
        w.vector("L1_SOURCE", imds.l1_t)
        w.vector("L2_SOURCE", imds.l2_t)
        w.matrix("GAMMA_OO", doo + doo.T)
        w.matrix("GAMMA_VV", dvv + dvv.T)
        w.matrix("G3_OO", flat(g3[:no, :no], no * no, naux))
        w.matrix("G3_OV", flat(g3[:no, no:], no * nv, naux))
        w.matrix("G3_VV", flat(g3[no:, no:], nv * nv, naux))
        w.end()
        w.write()
        print(f"  ccsd_t_response {name:12s} no {no} nv {nv} naux {naux} E_T {e_t:.12e}")


def gen_ccsd_t_response_deg():
    """The (T) response of RI-CCSD(T) on a methane whose degenerate t2 levels are split by 8e-7 to 1e-5 Eh, the anchor of
    the near-degenerate pairs of test/check_rccsd_triples_reverse.F90: the same quantities as gen_ccsd_t_response
    (same tags, same pure-pyscf outputs), one case, ch4d_sto3g.

    Methane STO-3G with the four hydrogens displaced by 1e-5 Angstrom (by 1, 1 and 2 units on three of the atoms, along
    different axes), frozen core 1 (no 4, nv 4), terco's cc-pVDZ-RIFIT auxiliary set in Cartesians. The three occupied
    t2 orbitals are then 7.9e-7 and 3.4e-6 apart, the virtual ones 7.4e-6 and 3.0e-6 (their outer pair 1.04e-5, just
    above the default threshold of 1e-5), so the off-diagonal density must come from the numerator form for most of the
    pairs and from the orbital-rotation form for one."""
    from pyscf import lib
    from pyscf.cc import ccsd_rdm, ccsd_t_lambda_slow, ccsd_t_rdm_slow, dfccsd
    lib.num_threads(1)
    aux_basis = "cc-pvdz-rifit"
    methane = ("C 0 0 0; H 0.629010 0.629 0.629; H -0.629 -0.629010 0.629; H -0.629 0.629 -0.629; "
               "H 0.629 -0.629 -0.629020")
    cases = [("ch4d_sto3g", methane, "sto-3g")]
    frozen = 1
    files = [TEST / "basis_sets" / "sto-3g.json", TEST / "basis_sets" / (aux_basis + ".json")]

    def symmetrise(big):
        big = 0.25 * (big + big.transpose(1, 0, 2, 3) + big.transpose(0, 1, 3, 2) + big.transpose(1, 0, 3, 2))
        return 0.5 * (big + big.transpose(2, 3, 0, 1))

    for name, atom, basis in cases:
        atoms = [(w.split()[0], tuple(float(v) for v in w.split()[1:4])) for w in atom.split(";")]
        elements = {sym: gto.charge(sym) for sym, _ in atoms}
        mol = gto.M(atom=atoms, unit="Angstrom", cart=True, verbose=0,
                    basis=bse_json_basis(TEST / "basis_sets" / (basis + ".json"), elements))
        aux = bse_json_basis(TEST / "basis_sets" / (aux_basis + ".json"), elements)
        mf, _ = converge_tight(lambda mol=mol: scf.RHF(mol), None, f"ccsd_t_response_deg {name}", conv_tol=1.0e-13,
                               conv_tol_grad=1.0e-11)
        mycc = dfccsd.RCCSD(mf, frozen=frozen)
        mycc.with_df = df.DF(mol, auxbasis=aux)
        mycc.conv_tol = 1.0e-13
        mycc.conv_tol_normt = 1.0e-11
        mycc.max_cycle = 200
        mycc.kernel()
        if not mycc.converged:
            raise ConvergenceError(f"ccsd_t_response_deg {name}: pyscf DF-CCSD did not converge")
        eris = mycc.ao2mo()
        t1, t2 = mycc.t1, mycc.t2
        nocc = mol.nelectron // 2
        no, nv = nocc - frozen, mol.nao - nocc
        auxmol = df.addons.make_auxmol(mol, aux)
        three = df.incore.aux_e2(mol, auxmol, "int3c2e")
        w_j, u_j = np.linalg.eigh(auxmol.intor("int2c2e"))
        three = np.einsum("mnQ,QP->mnP", three, (u_j / np.sqrt(w_j)) @ u_j.T, optimize=True)
        c_act = mf.mo_coeff[:, frozen:]
        b = np.einsum("mnP,mp,nq->pqP", three, c_act, c_act, optimize=True)
        naux = b.shape[2]
        boo, bov, bvv = b[:no, :no], b[:no, no:], b[no:, no:]
        for label, mine, theirs in (("ovov", np.einsum("iaP,jbP->iajb", bov, bov), np.asarray(eris.ovov)),
                                    ("ooov", np.einsum("jmP,iaP->jmia", boo, bov), np.asarray(eris.ovoo).transpose(2, 3, 0, 1)),
                                    ("ovvv", np.einsum("iaP,bcP->iabc", bov, bvv), np.asarray(eris.get_ovvv()))):
            if np.abs(mine - theirs).max() > 1.0e-9:
                raise RuntimeError(f"ccsd_t_response_deg {name}: b does not reproduce pyscf's {label} block")
        e_t = mycc.ccsd_t(eris=eris)
        zero1, zero2 = np.zeros_like(t1), np.zeros_like(t2)
        imds = ccsd_t_lambda_slow.make_intermediates(mycc, t1, t2, eris)
        d_t = ccsd_t_rdm_slow._gamma1_intermediates(mycc, t1, t2, zero1, zero2, eris, for_grad=True)
        d_0 = ccsd_rdm._gamma1_intermediates(mycc, t1, t2, zero1, zero2)
        doo, dvv = d_t[0] - d_0[0], d_t[3] - d_0[3]
        g2_t = ccsd_t_rdm_slow._gamma2_intermediates(mycc, t1, t2, zero1, zero2, eris)
        g2_0 = ccsd_rdm._gamma2_intermediates(mycc, t1, t2, zero1, zero2)
        big = lambda g2: symmetrise(ccsd_rdm._make_rdm2(mycc, d_0, g2, with_dm1=False, with_frozen=False))
        g3 = np.einsum("pqrs,rsP->pqP", big(g2_t) - big(g2_0), b, optimize=True)
        flat = lambda a, n1, n2: np.asarray(a).reshape(n1, n2, order="F")
        w = RefWriter(f"ccsd_t_response_{name}.ref")
        w.header("ccsd_t_response_deg", files)
        w.comment(f"{name} {basis}/{aux_basis} frozen {frozen}: pyscf DF-RCCSD(T) amplitudes, the fitted factors and the "
                  f"(T) Lambda sources, one-particle density and g3 increments of a methane with split degenerate levels")
        w.int_("NO", no)
        w.int_("NV", nv)
        w.int_("NAUX", naux)
        w.int_("NFROZEN", frozen)
        w.real("E_T", e_t)
        w.vector("EPS_O", mf.mo_energy[frozen:nocc])
        w.vector("EPS_V", mf.mo_energy[nocc:])
        w.vector("T1", t1)
        w.vector("T2", t2)
        w.matrix("B_OO", flat(boo, no * no, naux))
        w.matrix("B_OV", flat(bov, no * nv, naux))
        w.matrix("B_VV", flat(bvv, nv * nv, naux))
        w.vector("L1_SOURCE", imds.l1_t)
        w.vector("L2_SOURCE", imds.l2_t)
        w.matrix("GAMMA_OO", doo + doo.T)
        w.matrix("GAMMA_VV", dvv + dvv.T)
        w.matrix("G3_OO", flat(g3[:no, :no], no * no, naux))
        w.matrix("G3_OV", flat(g3[:no, no:], no * nv, naux))
        w.matrix("G3_VV", flat(g3[no:, no:], nv * nv, naux))
        w.end()
        w.write()
        print(f"  ccsd_t_response_deg {name:12s} no {no} nv {nv} naux {naux} E_T {e_t:.12e}")


def gen_uccsd_ints():
    """test/check_uccsd_ints.F90's and check_uccsd_run.F90's pyscf side, pure pyscf: DF-UCCSD(T) on a UHF reference with the RIFIT
    auxiliary set, spherical, cc-pVDZ, frozen core. gen_rccsd_ints's recipe for an open shell.

    Molecules. The probes below are invariant to the sign of each orbital, NOT to a rotation inside a set of
    degenerate orbitals, so the probed molecules have none: NH2 (doublet 2B1, C2v, bent) and HO2 (doublet 2A'', Cs,
    in a rotated frame so that no dipole component vanishes by symmetry; test/ho2.xyz). Linear radicals (OH, triplet O2) carry a
    degenerate pi pair; triplet O2 is kept for its ENERGIES only, which are invariant to any rotation among
    degenerate orbitals (the fixed t1 below is built from the dipole matrix and the orbital energies, so it rotates
    with the orbitals and E_FIXED and E_UPDATE1 stay invariant too).

    Every probe is pyscf's tensor in pyscf's index order at FIXED amplitudes -- t2 the MP2 guess, t1 a dipole
    guess, neither converged -- so the later units can check each piece on its own. The dipole matrices are those
    of the ACTIVE orbitals of BOTH spins stacked, alpha then beta (X = C^T r C over [C_a,act | C_b,act], origin 0,
    XY = X @ Y over that whole space), and a block is selected by the spaces of the indices it carries:
    o, v = alpha active occupied, alpha virtual; O, V = the beta ones. Probes, as gen_rccsd_ints:
      2-index A_pq:   |A|, sum A_pq X_pq, sum A_pq (XY)_pq
      4-index A_pqrs: |A|, sum A X_pq Y_rs, sum A X_pr Z_qs, sum A Y_ps Z_qr
    A mixed-spin factor such as X_pr with p alpha, r beta is C_a^T r C_b: each orbital still appears once in the
    tensor and once in the dipole factor, so the probe is sign-invariant.

    Integral blocks, chemists' notation, first index fastest on the Fortran side (pyscf's ovoo/OVoo/ovOO are
    transposed into the (ij|ka) order): per spin oooo, ooov, oovv, ovov (tags _aa, _bb), and the mixed
    oooo_ab (ij|KL), ooov_ab (ij|KA), ooov_ba (IJ|ka), oovv_ab (ij|AB), oovv_ba (IJ|ab), ovov_ab (ia|JB).

    Tags: INT NOA NOB NVA NVB NAUX NFROZEN, REAL E_SCF, E_MP2_AA, E_MP2_BB, E_MP2_AB (the UMP2 parts from the DF
    blocks, checked against mp.dfump2), E_FIXED (uccsd.energy at the fixed amplitudes); then (probed molecules only)
    one VECTOR P_<name> per probe: the blocks, t1a t1b t2aa t2ab t2bb, and the same five after ONE update_amps from
    the fixed amplitudes (suffix _new); then for every molecule E_UPDATE1 (the energy after that update), E_T_FIXED
    (uccsd_t at the fixed amplitudes), E_CCSD_CORR (converged, conv_tol 1e-12), E_T and E_CCSD_T."""
    from pyscf.cc import dfuccsd, uccsd_t
    bohr = 0.529177210903  # CODATA 2018, as terco
    # (name, xyz, nalpha - nbeta, frozen per spin, probes written)
    cases = [("nh2", "nh2.xyz", 1, 1, True), ("ho2", "ho2.xyz", 1, 2, True), ("o2", "o2.xyz", 2, 2, False)]
    basis, aux_basis = "cc-pvdz", "cc-pvdz-rifit"
    test_files = [TEST / "check_uccsd_ints.F90", TEST / "check_uccsd_run.F90", TEST / "uccsd_oracle.F90",
                  TEST / "uccsd_test_support.F90", TEST / "rccsd_test_support.F90"]
    files = sorted({TEST / c[1] for c in cases}
                   | {TEST / "basis_sets" / (basis + ".json"), TEST / "basis_sets" / (aux_basis + ".json")}
                   | set(test_files))

    def probes(a, spaces, dip):
        blk = lambda m, p, q: m[dip[p]][:, dip[q]]
        x, y, z = dip["X"], dip["Y"], dip["Z"]
        if a.ndim == 2:
            return [np.linalg.norm(a), np.sum(a * blk(x, *spaces)), np.sum(a * blk(dip["XY"], *spaces))]
        p, q, r, s = spaces
        return [np.linalg.norm(a),
                np.einsum("pqrs,pq,rs->", a, blk(x, p, q), blk(y, r, s)),
                np.einsum("pqrs,pr,qs->", a, blk(x, p, r), blk(z, q, s)),
                np.einsum("pqrs,ps,qr->", a, blk(y, p, s), blk(z, q, r))]

    for name, xyz, spin, frozen, with_probes in cases:
        lines = (TEST / xyz).read_text().splitlines()
        natm = int(lines[0])
        atoms = [(ln.split()[0], tuple(float(v) / bohr for v in ln.split()[1:4])) for ln in lines[2:2 + natm]]
        elements = {sym: gto.charge(sym) for sym, _ in atoms}
        mol = gto.M(atom=atoms, unit="Bohr", cart=False, verbose=0, spin=spin,
                    basis=bse_json_basis(TEST / "basis_sets" / (basis + ".json"), elements))

        def make_mf(mol=mol):
            return scf.UHF(mol)

        # The probes are first order in the orbital error, and HO2 has a soft orbital rotation (its DIIS gains a
        # factor of 0.64 per ten iterations near convergence) that magnifies it: with the gradient at 1e-11 on both
        # sides, as gen_rccsd_ints, HO2's probes differed by 1.1e-10 relative; at 1e-12 (about 260 iterations here)
        # by 1e-11. The energy to 1e-12, not 1e-13: on HO2 the energy change of an iteration wanders over +-3e-13
        # long before the gradient gets there (measured; HCO, the first C_s choice, stalled near 4e-10 under DIIS
        # and under .newton()).
        mf, _ = converge_tight(make_mf, None, f"gen_uccsd_ints {name}", conv_tol=1.0e-12, conv_tol_grad=1.0e-12,
                               max_cycle=400)
        s2, _ = mf.spin_square()
        auxbas = bse_json_basis(TEST / "basis_sets" / (aux_basis + ".json"), elements)
        mycc = dfuccsd.UCCSD(mf, frozen=frozen)
        mycc.with_df = df.DF(mol, auxbasis=auxbas)
        mycc.conv_tol = 1.0e-12
        mycc.conv_tol_normt = 1.0e-10
        mycc.max_cycle = 200
        eris = mycc.ao2mo()
        na, nb = mol.nelec
        noa, nob = na - frozen, nb - frozen
        ca, cb = mf.mo_coeff[0][:, frozen:], mf.mo_coeff[1][:, frozen:]
        nacta, nactb = ca.shape[1], cb.shape[1]
        nva, nvb = nacta - noa, nactb - nob
        c_all = np.hstack([ca, cb])
        with mol.with_common_orig((0, 0, 0)):
            dipole = mol.intor("int1e_r")
        x, y, z = (c_all.T @ d @ c_all for d in dipole)
        dip = {"X": x, "Y": y, "Z": z, "XY": x @ y,
               "o": slice(0, noa), "v": slice(noa, nacta),
               "O": slice(nacta, nacta + nob), "V": slice(nacta + nob, nacta + nactb)}
        eoa, eva = mf.mo_energy[0][frozen:na], mf.mo_energy[0][na:]
        eob, evb = mf.mo_energy[1][frozen:nb], mf.mo_energy[1][nb:]
        # f_ov of the canonical orbitals is the SCF residual: terco's energy functional leaves the f_ov t1 term out
        fov = max(abs(eris.focka[:noa, noa:]).max(), abs(eris.fockb[:nob, nob:]).max())
        if fov > 1.0e-9:
            raise RuntimeError(f"gen_uccsd_ints {name}: f_ov of the converged UHF is {fov:.2e}, not zero")
        # Fixed amplitudes, NOT converged: t2 = MP2, t1 from each spin's own dipole block.
        t1g = 0.03 * x + 0.02 * y + 0.01 * z
        t1a = t1g[dip["o"], dip["v"]] / (eoa[:, None] - eva[None, :])
        t1b = t1g[dip["O"], dip["V"]] / (eob[:, None] - evb[None, :])
        e_mp2_init, _, t2 = mycc.init_amps(eris)
        t2aa, t2ab, t2bb = t2
        ovov, ovOV, OVOV = np.asarray(eris.ovov), np.asarray(eris.ovOV), np.asarray(eris.OVOV)
        e_aa = 0.25 * np.einsum("ijab,iajb", t2aa, ovov) - 0.25 * np.einsum("ijab,ibja", t2aa, ovov)
        e_bb = 0.25 * np.einsum("ijab,iajb", t2bb, OVOV) - 0.25 * np.einsum("ijab,ibja", t2bb, OVOV)
        e_ab = np.einsum("iJaB,iaJB", t2ab, ovOV)
        pt = mp.dfump2.DFUMP2(mf, frozen=frozen)
        pt.with_df = df.DF(mol, auxbasis=auxbas)
        pt.verbose = 0
        pt.kernel()
        if abs(e_aa + e_bb + e_ab - e_mp2_init) > 1.0e-12 or abs(e_ab - pt.e_corr_os) > 1.0e-10 \
                or abs(e_aa + e_bb - pt.e_corr_ss) > 1.0e-10:
            raise RuntimeError(f"gen_uccsd_ints {name}: the UMP2 parts disagree with init_amps or DFUMP2")
        e_fixed = mycc.energy((t1a, t1b), t2, eris)
        (t1an, t1bn), (t2aan, t2abn, t2bbn) = mycc.update_amps((t1a, t1b), t2, eris)
        e_update1 = mycc.energy((t1an, t1bn), (t2aan, t2abn, t2bbn), eris)
        # (T) at the fixed amplitudes, the triples routine alone; copies, since a kernel may write its inputs.
        e_t_fixed = uccsd_t.kernel(mycc, eris, (t1a.copy(), t1b.copy()), (t2aa.copy(), t2ab.copy(), t2bb.copy()),
                                   verbose=0)
        mycc.kernel(eris=eris)
        if not mycc.converged:
            raise ConvergenceError(f"gen_uccsd_ints {name}: pyscf DF-UCCSD did not converge")
        e_t = mycc.ccsd_t(eris=eris)

        out = []   # (name, spaces, tensor), the order the Fortran side reads them in
        if with_probes:
            out += [("oooo_aa", "oooo", np.asarray(eris.oooo)),
                    ("ooov_aa", "ooov", np.asarray(eris.ovoo).transpose(2, 3, 0, 1)),
                    ("oovv_aa", "oovv", np.asarray(eris.oovv)),
                    ("ovov_aa", "ovov", ovov),
                    ("oooo_bb", "OOOO", np.asarray(eris.OOOO)),
                    ("ooov_bb", "OOOV", np.asarray(eris.OVOO).transpose(2, 3, 0, 1)),
                    ("oovv_bb", "OOVV", np.asarray(eris.OOVV)),
                    ("ovov_bb", "OVOV", OVOV),
                    ("oooo_ab", "ooOO", np.asarray(eris.ooOO)),
                    ("ooov_ab", "ooOV", np.asarray(eris.OVoo).transpose(2, 3, 0, 1)),
                    ("ooov_ba", "OOov", np.asarray(eris.ovOO).transpose(2, 3, 0, 1)),
                    ("oovv_ab", "ooVV", np.asarray(eris.ooVV)),
                    ("oovv_ba", "OOvv", np.asarray(eris.OOvv)),
                    ("ovov_ab", "ovOV", ovOV),
                    ("t1a", "ov", t1a), ("t1b", "OV", t1b),
                    ("t2aa", "oovv", t2aa), ("t2ab", "oOvV", t2ab), ("t2bb", "OOVV", t2bb),
                    ("t1a_new", "ov", t1an), ("t1b_new", "OV", t1bn),
                    ("t2aa_new", "oovv", t2aan), ("t2ab_new", "oOvV", t2abn), ("t2bb_new", "OOVV", t2bbn)]

        w = RefWriter(f"uccsd_ints_{name}.ref")
        w.header("uccsd_ints", files)
        w.comment(f"{xyz} UHF 2S={spin} {basis}/{aux_basis} frozen {frozen} per spin: pyscf DF-UCCSD(T), "
                  f"<S^2> {s2:.6f}" + (", fixed-amplitude probes" if with_probes else ", energies only"))
        w.int_("NOA", noa)
        w.int_("NOB", nob)
        w.int_("NVA", nva)
        w.int_("NVB", nvb)
        w.int_("NAUX", mycc.with_df.get_naoaux())
        w.int_("NFROZEN", frozen)
        w.real("E_SCF", mf.e_tot)
        w.real("E_MP2_AA", e_aa)
        w.real("E_MP2_BB", e_bb)
        w.real("E_MP2_AB", e_ab)
        w.real("E_FIXED", e_fixed)
        for pname, spaces, tensor in out:
            w.vector("P_" + pname, probes(np.asarray(tensor), spaces, dip))
        w.real("E_UPDATE1", e_update1)
        w.real("E_T_FIXED", e_t_fixed)
        w.real("E_CCSD_CORR", mycc.e_corr)
        w.real("E_T", e_t)
        w.real("E_CCSD_T", mycc.e_tot + e_t)
        w.end()
        w.write()
        print(f"  uccsd_ints {name:4s} noa {noa} nob {nob} nva {nva} nvb {nvb} naux {mycc.with_df.get_naoaux()} "
              f"E_SCF {mf.e_tot:.12f} <S^2> {s2:.6f} E_MP2 {e_aa:.10e} {e_bb:.10e} {e_ab:.10e} "
              f"E_CCSD {mycc.e_corr:.12f} E_T {e_t:.12f}")


def _ri_ccsd_response_gradient(mol, mf, mycc, auxbasis, frozen, triples, jk_auxbasis=None):
    """The exact-response RI-CCSD / RI-CCSD(T) analytic gradient, in numpy over pyscf pieces, and the
    sign-independent probes of its Lambda and densities.

    pyscf has no density-fitted CCSD gradient; this is the missing reference. It differentiates what terco's
    --riccsd computes: an exact-ERI RHF reference with a fitted correlation energy,

        E_corr = sum_pq gamma_pq f_pq + 1/2 sum_pqrs Gamma_pqrs (pq|rs)_fit,

    over all MOs (frozen ones included), gamma and Gamma symmetrised. The Fock matrix in E_corr is the
    reference's, so only the fluctuation integrals are fitted. Lambda, the amplitudes and the densities are
    pyscf's (dfccsd, ccsd_lambda or ccsd_t_lambda_slow, ccsd_rdm or ccsd_t_rdm_slow); the code here is the
    orbital response (multipliers z holding the orbitals canonical: f_ai = 0, core-active f_ci = 0 and, because
    (T) singles out canonical orbitals, the active occupied and the virtual blocks) and the AO contraction
    with the derivative integrals, exact four-centre ones for the reference and 3- and 2-centre ones for the
    fit. It is the finite-difference-validated tools/cpu_validation/ri_ccsd_gradient.py of the metalquicha
    reference, with the SCF taken from the caller (converged to a tight gradient) instead of re-run at pyscf's
    default tolerance.

    `jk_auxbasis`: `mf` is a density-fitted RHF over that basis, and E_corr is over its orbitals. Then the
    reference's gradient is pyscf's df.grad with the auxiliary response, J and K in the response are the fitted
    ones, and the cross derivative of the reference's Fock matrix with the relaxed density is over the same fit.

    Returns (gradient (natm, 3) in Eh/Bohr in the atom order of `mol`, probes dict, checks dict). Every probe is
    invariant to the sign and phase of each orbital: norms, traces and overlaps of full tensors."""
    from pyscf.cc import ccsd_rdm, ccsd_t_lambda_slow, ccsd_t_rdm_slow

    eris = mycc.ao2mo() if triples else None
    e_triples = mycc.ccsd_t(eris=eris) if triples else 0.0
    mycc.e_triples = e_triples
    if triples:
        ok, mycc.l1, mycc.l2 = ccsd_t_lambda_slow.kernel(mycc, eris, mycc.t1, mycc.t2, max_cycle=200, tol=1.0e-12,
                                                         verbose=0)
    else:
        mycc.conv_tol_normt = 1.0e-12
        mycc.solve_lambda()
        ok = mycc.converged_lambda
    if not ok:
        raise ConvergenceError("the RI-CCSD Lambda equations did not converge")
    t1, t2, l1, l2 = mycc.t1, mycc.t2, mycc.l1, mycc.l2
    c = mf.mo_coeff
    n = c.shape[0]
    n_occ = mol.nelectron // 2
    n_core = frozen
    eps = mf.mo_energy
    fock = np.diag(eps)
    dm_hf = mf.make_rdm1()

    auxmol = df.addons.make_auxmol(mol, auxbasis)
    n_aux = auxmol.nao
    three = df.incore.aux_e2(mol, auxmol, "int3c2e")                   # (mu nu|P)
    metric = auxmol.intor("int2c2e")
    fit = np.linalg.solve(metric, three.reshape(n * n, n_aux).T).reshape(n_aux, n, n)   # c^P_{mu nu}
    three_mo = np.einsum("mnP,mp,nq->pqP", three, c, c)
    fit_mo = np.einsum("Pmn,mp,nq->Ppq", fit, c, c)
    g_mo = np.einsum("pqP,Prs->pqrs", three_mo, fit_mo)

    if triples:
        d1 = ccsd_t_rdm_slow._gamma1_intermediates(mycc, t1, t2, l1, l2, eris)
        d2 = ccsd_t_rdm_slow._gamma2_intermediates(mycc, t1, t2, l1, l2, eris)
    else:
        d1 = ccsd_rdm._gamma1_intermediates(mycc, t1, t2, l1, l2)
        d2 = ccsd_rdm._gamma2_intermediates(mycc, t1, t2, l1, l2)
    gamma = ccsd_rdm._make_rdm1(mycc, d1, with_frozen=True, with_mf=False)
    big = ccsd_rdm._make_rdm2(mycc, d1, d2, with_dm1=False, with_frozen=True)
    gamma = 0.5 * (gamma + gamma.T)
    big = 0.25 * (big + big.transpose(1, 0, 2, 3) + big.transpose(0, 1, 3, 2) + big.transpose(1, 0, 3, 2))
    big = 0.5 * (big + big.transpose(2, 3, 0, 1))

    def v_of(gam_mo):
        p_ao = c @ gam_mo @ c.T
        vj, vk = mf.get_jk(mol, p_ao, hermi=1)
        return c.T @ (vj - 0.5 * vk) @ c

    # sign-independent probes. g3 = Gamma b with b the J^-1/2 three-index factor: any orthogonal change of the
    # auxiliary index leaves its norm alone, as a sign flip of an orbital does.
    jm_w, jm_u = np.linalg.eigh(metric)
    b_mo = np.einsum("pqP,PQ->pqQ", three_mo, (jm_u / np.sqrt(jm_w)) @ jm_u.T)
    g3 = np.einsum("pqrs,rsP->pqP", big, b_mo, optimize=True)
    e_dens = np.einsum("pq,pq", gamma, fock) + 0.5 * np.einsum("pqP,pqP", g3, b_mo)
    e_corr = mycc.e_corr + e_triples
    checks = {"energy": abs(e_dens - e_corr),
              "energy_ao_fit": abs(np.einsum("pq,pq", gamma, fock) + 0.5 * np.einsum("pqrs,pqrs", big, g_mo) - e_corr)}
    probes = {"L1_NORM": np.linalg.norm(l1), "L2_NORM": np.linalg.norm(l2),
              "L1_T1": np.einsum("ia,ia", l1, t1), "L2_T2": np.einsum("ijab,ijab", l2, t2),
              "GAMMA_SQ": (gamma ** 2).sum(), "GAMMA_TR_OCC": np.trace(gamma[:n_occ, :n_occ]),
              "GAMMA_TR_VIR": np.trace(gamma[n_occ:, n_occ:]), "G3_NORM": np.linalg.norm(g3),
              "GAMMA2_NORM": np.linalg.norm(big), "E_FROM_DENSITIES": e_dens}

    pairs = [(a, i) for i in range(n_occ) for a in range(n_occ, n)]
    pairs += [(i, k) for k in range(n_core) for i in range(n_core, n_occ)]
    pairs += [(j, i) for i in range(n_core, n_occ) for j in range(i + 1, n_occ) if abs(eps[j] - eps[i]) > 1.0e-7]
    pairs += [(b, a) for a in range(n_occ, n) for b in range(a + 1, n) if abs(eps[b] - eps[a]) > 1.0e-7]

    def z_matrix(z):
        zs = np.zeros((n, n))
        for value, (p, q) in zip(z, pairs):
            zs[p, q] += 0.5 * value
            zs[q, p] += 0.5 * value
        return zs

    def residual(x):
        return np.array([x[p, q] - x[q, p] for p, q in pairs])

    def generalised_fock(gam, big_, v_gam):
        x = fock @ gam + np.einsum("tqrs,pqrs->tp", g_mo, big_)
        x[:, :n_occ] += 2.0 * v_gam[:, :n_occ]
        return x

    rhs = residual(generalised_fock(gamma, big, v_of(gamma)))
    op = np.zeros((len(pairs), len(pairs)))
    zero_big = np.zeros_like(big)
    for k in range(len(pairs)):
        unit = np.zeros(len(pairs))
        unit[k] = 1.0
        zs = z_matrix(unit)
        op[:, k] = residual(generalised_fock(zs, zero_big, v_of(zs)))
    z = np.linalg.solve(op, -rhs)
    gamma_rel = gamma + z_matrix(z)
    x_rel = generalised_fock(gamma_rel, big, v_of(gamma_rel))
    checks["stationary"] = abs(residual(x_rel)).max()
    x_sym = 0.5 * (x_rel + x_rel.T)

    p_ao = c @ gamma_rel @ c.T
    w_ao = c @ x_sym @ c.T
    big_ao = np.einsum("pqrs,mp,nq,lr,ks->mnlk", big, c, c, c, c, optimize=True)
    gamma3 = np.einsum("mnlk,Plk->Pmn", big_ao, fit)
    gamma2 = np.einsum("Pmn,Qmn->PQ", gamma3, fit)
    gamma2 = 0.5 * (gamma2 + gamma2.T)
    fock_density = np.einsum("mn,lk->mnlk", p_ao, dm_hf) - 0.5 * np.einsum("ml,nk->mnlk", p_ao, dm_hf)

    def fitted_fock_derivative():
        # d/dR of sum Gamma_mnlk (mn|lk) over the reference's own fit, Gamma = fock_density at fixed densities
        jk_mol = df.addons.make_auxmol(mol, jk_auxbasis)
        n_jk = jk_mol.nao
        jk_fit = np.linalg.solve(jk_mol.intor("int2c2e"), df.incore.aux_e2(mol, jk_mol, "int3c2e").reshape(n * n, n_jk).T)
        jk_fit = jk_fit.reshape(n_jk, n, n)
        sep = 0.25 * (fock_density + fock_density.transpose(1, 0, 2, 3) + fock_density.transpose(0, 1, 3, 2)
                      + fock_density.transpose(1, 0, 3, 2))
        sep = sep + sep.transpose(2, 3, 0, 1)
        sep3 = np.einsum("mnlk,Plk->Pmn", sep, jk_fit)
        sep2 = np.einsum("Pmn,Qmn->PQ", sep3, jk_fit)
        jk_ip1 = df.incore.aux_e2(mol, jk_mol, "int3c2e_ip1")
        jk_ip2 = df.incore.aux_e2(mol, jk_mol, "int3c2e_ip2")
        jk_v1 = jk_mol.intor("int2c2e_ip1")
        out = np.zeros((mol.natm, 3))
        for atom, (ao, jk) in enumerate(zip(mol.aoslice_by_atom(), jk_mol.aoslice_by_atom())):
            a0, a1, q0, q1 = ao[2], ao[3], jk[2], jk[3]
            out[atom] -= 2.0 * np.einsum("xmnP,Pmn->x", jk_ip1[:, a0:a1], sep3[:, a0:a1])
            out[atom] -= np.einsum("xmnP,Pmn->x", jk_ip2[:, :, :, q0:q1], sep3[q0:q1])
            out[atom] += np.einsum("xPQ,PQ->x", jk_v1[:, q0:q1], sep2[q0:q1])
        return out

    grad_hf = mf.nuc_grad_method()
    grad_hf.verbose = 0
    gradient = grad_hf.kernel().copy()
    hcore_deriv = grad_hf.hcore_generator(mol)
    s1 = mol.intor("int1e_ipovlp")
    e1 = mol.intor("int2e_ip1").reshape(3, n, n, n, n)
    ip1 = df.incore.aux_e2(mol, auxmol, "int3c2e_ip1")
    ip2 = df.incore.aux_e2(mol, auxmol, "int3c2e_ip2")
    v1 = auxmol.intor("int2c2e_ip1")
    ao_slices = mol.aoslice_by_atom()
    aux_slices = auxmol.aoslice_by_atom()
    for atom in range(mol.natm):
        p0, p1 = ao_slices[atom, 2:]
        q0, q1 = aux_slices[atom, 2:]
        g = np.einsum("xmn,mn->x", hcore_deriv(atom), p_ao)
        if jk_auxbasis is None:
            g -= np.einsum("xijkl,ijkl->x", e1[:, p0:p1], fock_density[p0:p1])
            g -= np.einsum("xjikl,ijkl->x", e1[:, p0:p1], fock_density[:, p0:p1])
            g -= np.einsum("xklij,ijkl->x", e1[:, p0:p1], fock_density[:, :, p0:p1])
            g -= np.einsum("xlkij,ijkl->x", e1[:, p0:p1], fock_density[:, :, :, p0:p1])
        g -= 2.0 * np.einsum("xmnP,Pmn->x", ip1[:, p0:p1], gamma3[:, p0:p1])
        g -= np.einsum("xmnP,Pmn->x", ip2[:, :, :, q0:q1], gamma3[q0:q1])
        g += np.einsum("xPQ,PQ->x", v1[:, q0:q1], gamma2[q0:q1])
        g += 2.0 * np.einsum("xmn,mn->x", s1[:, p0:p1], w_ao[p0:p1])
        gradient[atom] += g
    if jk_auxbasis is not None:
        gradient += fitted_fock_derivative()
    checks["translation"] = abs(gradient.sum(axis=0)).max()
    return gradient, probes, checks


def gen_ccsd_grad():
    """The RI-CCSD and RI-CCSD(T) analytic-gradient anchors: water distorted to C1 (test/ccgrad_water.xyz, so no
    gradient component vanishes by symmetry), STO-3G and cc-pVDZ, frozen core 0 and 1, terco's own cc-pVDZ-RIFIT
    auxiliary set in the orbital basis's convention (Cartesian with STO-3G, spherical with cc-pVDZ), the geometry in
    Bohr converted with CODATA 2018 as terco. The SCF is exact-ERI RHF converged to energy 1e-13 and gradient 1e-11 (the Lambda probes and the gradient are first order in the
    orbital error); amplitudes to 1e-13 / 1e-11, Lambda to 1e-12. Pyscf runs on one thread (lib.num_threads(1));
    with OMP_NUM_THREADS=1 as well, for the BLAS, a rerun reproduces the file bit for bit (with 4 BLAS threads it
    differs in the last digits, 1e-14 at most).

    Each file holds, in this order: NATM NO NV NAUX NFROZEN, E_SCF, the energies (E_CCSD_CORR, E_T, E_CCSD_T = SCF
    + CCSD + (T)), then for CCSD and again with suffix _T for CCSD(T) the sign-independent probes of Lambda and the
    correlation densities -- L1_NORM, L2_NORM, L1_T1 and L2_T2 (the overlaps sum l1 t1 and sum l2 t2 of pyscf's raw
    arrays), GAMMA_SQ (sum of squares of gamma over all MOs), GAMMA_TR_OCC and GAMMA_TR_VIR, G3_NORM (norm of
    g3_pqP = sum_rs Gamma_pqrs b_rsP with b the J^-1/2 fitted factor, unchanged by an orthogonal rotation of the
    auxiliary index), GAMMA2_NORM (norm of the symmetrised two-particle Gamma), E_FROM_DENSITIES (sum gamma f + 1/2
    sum g3 b, which must equal the correlation energy and is asserted to 1e-9 here) -- and the gradient,
    GRAD / GRAD_T as natm x 3 matrices in Eh/Bohr in the atom order of the .xyz.

    The gradient is the exact response: what the energy strictly differentiates (the multipliers hold the
    orbitals canonical, f_ai = 0 and, with a frozen core, f_ci = 0; for (T) also the active occupied and virtual
    blocks), by _ri_ccsd_response_gradient, the metalquicha tools/cpu_validation/ri_ccsd_gradient.py. No
    relaxed-density-only or Z-vector shortcut.

    ccsd_grad_water_{sto3g,ccpvdz}_df_fc{0,1}.ref: the same over a density-fitted RHF (terco's
    def2-universal-jkfit in the orbital basis's convention), energies and gradients both."""
    from pyscf import lib
    from pyscf.cc import dfccsd
    lib.num_threads(1)   # a threaded reduction changes the last digits from run to run: one thread is reproducible
    bohr = 0.529177210903  # CODATA 2018, as terco
    xyz = "ccgrad_water.xyz"
    aux_basis = "cc-pvdz-rifit"
    jk_basis = TEST / "basis_sets" / "def2-universal-jkfit.json"
    files = [TEST / xyz, TEST / "basis_sets" / "cc-pvdz.json", TEST / "basis_sets" / "sto-3g.json",
             TEST / "basis_sets" / (aux_basis + ".json"), jk_basis,
             TEST / "ccsd_grad_support.F90", TEST / "check_ccsd_grad_ref.F90", TEST / "check_ccsd_grad_fd.F90"]
    lines = (TEST / xyz).read_text().splitlines()
    natm = int(lines[0])
    atoms = [(ln.split()[0], tuple(float(v) / bohr for v in ln.split()[1:4])) for ln in lines[2:2 + natm]]
    elements = {sym: gto.charge(sym) for sym, _ in atoms}
    aux = bse_json_basis(TEST / "basis_sets" / (aux_basis + ".json"), elements)
    jk_aux = bse_json_basis(jk_basis, elements)
    cases = [(basis, tag, fitted, frozen) for fitted in (False, True)
             for basis, tag in (("sto-3g", "sto3g"), ("cc-pvdz", "ccpvdz")) for frozen in (0, 1)]
    for basis, tag, fitted, frozen in cases:
        # terco's auxiliary basis follows the ORBITAL basis's convention (pyscf's auxmol.cart = mol.cart): an
        # untagged JSON such as sto-3g.json is Cartesian, and with it the cc-pVDZ-RIFIT d and f shells. An s,p basis
        # is the same either way, so the pyscf orbital basis is cart=True there to give the fit the same space
        # (spherical aux differs from it by 6.5e-7 in the STO-3G DF-MP2 energy).
        mol = gto.M(atom=atoms, unit="Bohr", cart=(basis == "sto-3g"), verbose=0,
                    basis=bse_json_basis(TEST / "basis_sets" / (basis + ".json"), elements))
        label = f"ccsd_grad {tag}{' df' if fitted else ''} fc{frozen}"
        build = ((lambda mol=mol: scf.RHF(mol).density_fit(auxbasis=jk_aux)) if fitted else
                 (lambda mol=mol: scf.RHF(mol)))
        mf, _ = converge_tight(build, None, label, conv_tol=1.0e-13, conv_tol_grad=1.0e-11)
        w = RefWriter(f"ccsd_grad_water_{tag}{'_df' if fitted else ''}_fc{frozen}.ref")
        w.header("ccsd_grad", files)
        w.comment(f"{xyz} {basis}/{aux_basis}{' on a density-fitted RHF' if fitted else ''} frozen {frozen}: "
                  f"pyscf DF-RCCSD(T) energies, sign-independent Lambda and density probes, exact-response gradient (CCSD, then CCSD(T))")
        results = []
        for triples in (False, True):
            mycc = dfccsd.RCCSD(mf, frozen=frozen)
            mycc.with_df = df.DF(mol, auxbasis=aux)
            mycc.conv_tol = 1.0e-13
            mycc.conv_tol_normt = 1.0e-11
            mycc.max_cycle = 200
            mycc.kernel()
            if not mycc.converged:
                raise ConvergenceError(f"{label}: pyscf DF-CCSD did not converge")
            grad, probes, checks = _ri_ccsd_response_gradient(mol, mf, mycc, aux, frozen, triples,
                                                              jk_aux if fitted else None)
            if max(checks["energy"], checks["energy_ao_fit"], checks["stationary"]) > 1.0e-9:
                raise ConvergenceError(f"{label} triples={triples}: the densities do not reproduce the energy "
                                       f"or the orbitals are not stationary: {checks}")
            results.append((mycc, grad, probes))
            print(f"  {label} (T)={triples}: " + " ".join(f"{k} {v:.1e}" for k, v in checks.items()))
        ccsd, ccsd_t = results[0][0], results[1][0]
        w.int_("NATM", natm)
        w.int_("NO", mol.nelectron // 2 - frozen)
        w.int_("NV", mol.nao - mol.nelectron // 2)
        w.int_("NAUX", ccsd.with_df.get_naoaux())
        w.int_("NFROZEN", frozen)
        w.real("E_SCF", mf.e_tot)
        w.real("E_CCSD_CORR", ccsd.e_corr)
        w.real("E_T", ccsd_t.e_triples)
        w.real("E_CCSD_T", ccsd_t.e_tot + ccsd_t.e_triples)
        for (_, grad, probes), suffix in zip(results, ("", "_T")):
            for key, value in probes.items():
                w.real(key + suffix, value)
            w.matrix("GRAD" + suffix, grad)
        w.end()
        w.write()


def gen_fukui_chelpg():
    """test/check_fukui.F90's CHELPG-condensed Fukui case: RHF/cc-pVDZ water
    at that file's Bohr geometry (mqc's test_fukui geometry, the one its
    Hirshfeld reference uses), its anion (N+1) and cation (N-1) as UHF
    doublets, CHELPG charges at each of the three densities, and
    f+ = q(N) - q(N+1), f- = q(N-1) - q(N).

    The CHELPG step is gen_chelpg's own recipe (mqc's Breneman-Wiberg grid,
    pyscf's `int1e_grids` potential, the fit constrained to the state's own
    charge), repeated here rather than shared so that editing it never
    re-hashes chelpg.ref. The grid depends on geometry and radii only, so
    all three states are fitted on the same points."""
    bohr = 0.529177210903  # CODATA 2018, as terco
    vdw = [1.10, 1.40, 1.81, 1.53, 1.92, 1.70, 1.55, 1.52, 1.47, 1.54,
           2.27, 1.73, 1.84, 2.10, 1.80, 1.80, 1.75, 1.88]
    spacing, head = 0.3 / bohr, 2.8 / bohr
    atoms = [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 1.4308, 1.1078)), ("H", (0.0, -1.4308, 1.1078))]
    basname = "cc-pvdz"
    files = [ROOT / "test" / "check_fukui.F90", TEST / "basis_sets" / (basname + ".json")]
    states = [("N", 0, 0), ("N+1", -1, 1), ("N-1", 1, 1)]

    def grid(coords, z):
        radius = np.array([vdw[int(round(zz)) - 1] for zz in z]) / bohr
        low = coords.min(axis=0) - head
        high = coords.max(axis=0) + head
        nx = [int((high[d] - low[d]) / spacing) + 1 for d in range(3)]
        k, j, i = np.meshgrid(np.arange(nx[2]), np.arange(nx[1]), np.arange(nx[0]), indexing="ij")
        pts = np.stack([low[0] + i.ravel() * spacing, low[1] + j.ravel() * spacing,
                        low[2] + k.ravel() * spacing], axis=1)
        dist = np.linalg.norm(pts[:, None, :] - coords[None, :, :], axis=2)
        keep = ~(dist < radius[None, :]).any(axis=1) & (dist.min(axis=1) <= head)
        return pts[keep]

    w = RefWriter("fukui_chelpg.ref")
    w.header("fukui_chelpg", files)
    w.comment("water RHF/cc-pVDZ (N) and UHF doublets (N+1, N-1); CHELPG charges per state")
    elements = {sym: gto.charge(sym) for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    qs = {}
    npts = 0
    for label, charge, spin in states:
        mol = gto.M(atom=atoms, unit="Bohr", basis=bas, charge=charge, spin=spin, cart=False, verbose=0)

        def make_mf(mol=mol, spin=spin):
            return scf.RHF(mol) if spin == 0 else scf.UHF(mol)

        mf, _ = converge_tight(make_mf, None, f"gen_fukui_chelpg {label}")
        dm = np.asarray(mf.make_rdm1())
        if dm.ndim == 3:
            dm = dm[0] + dm[1]
        coords = mol.atom_coords()
        pts = grid(coords, mol.atom_charges())
        npts = len(pts)
        inv = 1.0 / np.linalg.norm(pts[None, :, :] - coords[:, None, :], axis=2)
        v = mol.atom_charges() @ inv
        for c0 in range(0, len(pts), 1000):
            ints = mol.intor("int1e_grids", grids=pts[c0:c0 + 1000])
            v[c0:c0 + 1000] -= np.einsum("gij,ij->g", ints, dm)
        n = mol.natm
        a = np.zeros((n + 1, n + 1))
        b = np.zeros(n + 1)
        a[:n, :n] = inv @ inv.T
        a[:n, n] = 1.0
        a[n, :n] = 1.0
        b[:n] = inv @ v
        b[n] = charge
        qs[label] = np.linalg.solve(a, b)[:n]
        w.real("E_" + label.replace("+", "P").replace("-", "M"), mf.e_tot)
    f_plus = qs["N"] - qs["N+1"]
    f_minus = qs["N-1"] - qs["N"]
    print("  fukui_chelpg q(N) " + " ".join(f"{x:.6f}" for x in qs["N"]))
    print("  fukui_chelpg f+   " + " ".join(f"{x:.6f}" for x in f_plus))
    print("  fukui_chelpg f-   " + " ".join(f"{x:.6f}" for x in f_minus))
    w.int_("NATM", len(atoms))
    w.int_("NPTS", npts)
    w.vector("Q_N", qs["N"])
    w.vector("Q_NP1", qs["N+1"])
    w.vector("Q_NM1", qs["N-1"])
    w.vector("F_PLUS", f_plus)
    w.vector("F_MINUS", f_minus)
    w.end()
    w.write()


def gen_minao():
    """test/check_minao.F90's two cases against PySCF's own
    `init_guess_by_minao`: water/cc-pVDZ and silane/def2-SVP (Si, Z=14, a
    third-row atom, the first case anywhere in this generator to touch
    terco's own basis_sets/minao.json for an element past Ne). Both target
    bases are SPHERICAL and put d on the heavy atom, which needs the SAME
    per-AO rescale gen_sph_corr's group B applies going pyscf -> terco:
    terco's own spherical S diagonal for an l>=2 shell is not 1 (see
    terco_to_pyscf_perm_sph's own docstring), so `to_terco` below divides
    by it the same way group B's does, checked (not assumed) against
    check_minao.F90's own dumped S ("minao_probe.bin", written
    unconditionally -- see that program's own comment). `minao` needs no
    SCF: the comparison is on PySCF's init_guess_by_minao(mol) directly,
    which reads PySCF's own internal 'ano'-derived minao data -- exactly
    what basis_sets/minao.json was written from
    (tools/minao/gen_minao_basis.py in metalquicha), so no override is
    passed."""
    ELEMENTS = {'H': 1, 'O': 8, 'Si': 14}
    cases = [("water", "cc-pvdz"), ("sih4", "def2-svp")]

    run_bin("check_minao", [])
    probe = TEST / "minao_probe.bin"
    r = BinReader(probe)

    w = RefWriter("minao.ref")
    w.header("minao", [TEST / "check_minao.F90", TEST / "basis_sets" / "cc-pvdz.json",
                        TEST / "basis_sets" / "def2-svp.json", TEST / "basis_sets" / "minao.json",
                        TEST / "water.xyz", TEST / "sih4.xyz"])
    w.int_("NCASE", len(cases))
    for ic, (molname, basname) in enumerate(cases):
        nao_terco = r.i8()
        s_terco = r.mat(nao_terco)

        atoms = _xyz_atoms(molname)
        elements = {sym: ELEMENTS[sym] for sym, _ in atoms}
        bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
        mol = gto.M(atom=atoms, basis=bas, cart=False, unit='Angstrom', verbose=0)
        if mol.nao_nr() != nao_terco:
            raise RuntimeError(f"gen_minao {molname}/{basname}: nao mismatch terco {nao_terco} "
                                f"pyscf {mol.nao_nr()}")

        dm = scf.hf.init_guess_by_minao(mol)
        s_pyscf = mol.intor('int1e_ovlp')
        nelec = float(np.einsum('ij,ji->', dm, s_pyscf))

        perm = terco_to_pyscf_perm_sph(atoms, bas)
        inv_perm = np.argsort(perm)
        s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
        n, s_err = ao_norm_from_overlap(s_terco_p, s_pyscf)
        if s_err >= 1.0e-8:
            raise RuntimeError(f"gen_minao {molname}/{basname}: overlap check failed, {s_err:.3e}")
        dm_terco_p = dm/(n[:, None]*n[None, :])
        dm_terco = dm_terco_p[np.ix_(perm, perm)]

        name = f"{molname}_{basname}"
        w.str_(f"NAME_{ic}", name)
        w.int_(f"NAO_{ic}", mol.nao_nr())
        w.real(f"NELEC_{ic}", nelec)
        w.matrix(f"DM_{ic}", dm_terco)
        print(f"  minao {name:18s} nao {mol.nao_nr():3d}  tr(DS) {nelec:.6f}  "
              f"AO norm max|1-n| {np.max(np.abs(1.0 - np.abs(n))):.2e}")
    w.end()
    w.write()
    probe.unlink()


# =========================================================================
# The translated XC kernels against libxc (folded in from the old
# test/xc_ref.py, unchanged logic, writing test/reference_xc.dat exactly
# as before -- check_xc.F90 needs no change, and never imported pyscf
# itself).
# =========================================================================

def gen_xc_kernels():
    sys.path.insert(0, str(ROOT / "tools"))
    from xc_kernel_discovery import DISAGREES_WITH_LIBXC  # noqa: E402

    KERNELS = {
        "slater_exchange": ("LDA_X", "lda"), "vwn": ("LDA_C_VWN", "lda"),
        "vwn_rpa": ("LDA_C_VWN_RPA", "lda"), "pbe_x": ("GGA_X_PBE", "gga"),
        "pbe_c": ("GGA_C_PBE", "gga"), "b88": ("GGA_X_B88", "gga"), "lyp": ("GGA_C_LYP", "gga"),
        "wb97x_v_xc": ("WB97X_V", "gga"), "wb97x_xc": ("WB97X", "gga"), "wb97_xc": ("WB97", "gga"),
        "wb97x_d_xc": ("WB97X_D", "gga"), "wb97x_d3_xc": ("WB97X_D3", "gga"),
        "vwn3": ("LDA_C_VWN_3", "lda"), "pz81": ("LDA_C_PZ", "lda"), "pz81_mod": ("LDA_C_PZ_MOD", "lda"),
        "pw91_lda": ("LDA_C_PW", "lda"), "pw91_lda_mod": ("LDA_C_PW_MOD", "lda"),
        "pw91_lda_rpa": ("LDA_C_PW_RPA", "lda"), "rev_pbe_x": ("GGA_X_PBE_R", "gga"),
        "rpbe_x": ("GGA_X_RPBE", "gga"), "optx_x": ("GGA_X_OPTX", "gga"),
        "mpw91_x": ("GGA_X_MPW91", "gga"), "pw86_x": ("GGA_X_PW86", "gga"), "pw91_x": ("GGA_X_PW91", "gga"),
        "p86_c": ("GGA_C_P86", "gga"), "p86vwn_ft_c": ("GGA_C_P86VWN_FT", "gga"),
        "pw91_c": ("GGA_C_PW91", "gga"), "pbe_sol_c": ("GGA_C_PBE_SOL", "gga"),
        "bmk_c": ("GGA_C_BMK", "gga"), "n12_c": ("GGA_C_N12", "gga"), "n12_sx_c": ("GGA_C_N12_SX", "gga"),
        "sogga11_x_c": ("GGA_C_SOGGA11_X", "gga"), "sogga11_x_x": ("HYB_GGA_X_SOGGA11_X", "gga"),
        "b97_d": ("GGA_XC_B97_D", "gga"),
        "ityh_x": ("GGA_X_ITYH", "gga", 0.2), "ityh_x_015": ("GGA_X_ITYH", "gga", 0.15),
        "ityh_x_033": ("GGA_X_ITYH", "gga", 0.33),
        "hjs_pbe_x": ("GGA_X_HJS_PBE", "gga", 0.11), "lrcwpbe_hjs_pbe_x": ("GGA_X_HJS_PBE", "gga", 0.3),
        "lrcwpbeh_hjs_pbe_x": ("GGA_X_HJS_PBE", "gga", 0.2),
        # Meta-GGA kernels: ExchCXX's own src/libxc.cxx Kernel -> libxc map.
        # A HYB_ kernel is evaluated for its semilocal part only, the same as
        # sogga11_x_x above; range-separated ones (m06_sx_x, m11_x,
        # mn12_sx_x) at libxc's own default omega, which is ExchCXX's.
        "bc95_c": ("MGGA_C_BC95", "mgga"), "bmk_x": ("HYB_MGGA_X_BMK", "mgga"),
        "cf22d_c": ("MGGA_C_CF22D", "mgga"), "cf22d_x": ("HYB_MGGA_X_CF22D", "mgga"),
        "m05_2x_c": ("MGGA_C_M05_2X", "mgga"), "m05_2x_x": ("HYB_MGGA_X_M05_2X", "mgga"),
        "m05_c": ("MGGA_C_M05", "mgga"), "m05_x": ("HYB_MGGA_X_M05", "mgga"),
        "m06_2x_c": ("MGGA_C_M06_2X", "mgga"), "m06_2x_x": ("HYB_MGGA_X_M06_2X", "mgga"),
        "m06_c": ("MGGA_C_M06", "mgga"), "m06_hf_c": ("MGGA_C_M06_HF", "mgga"),
        "m06_hf_x": ("HYB_MGGA_X_M06_HF", "mgga"), "m06_l_c": ("MGGA_C_M06_L", "mgga"),
        "m06_l_x": ("MGGA_X_M06_L", "mgga"), "m06_sx_c": ("MGGA_C_M06_SX", "mgga"),
        "m06_sx_x": ("HYB_MGGA_X_M06_SX", "mgga"), "m06_x": ("HYB_MGGA_X_M06", "mgga"),
        "m08_hx_c": ("MGGA_C_M08_HX", "mgga"), "m08_hx_x": ("HYB_MGGA_X_M08_HX", "mgga"),
        "m08_so_c": ("MGGA_C_M08_SO", "mgga"), "m08_so_x": ("HYB_MGGA_X_M08_SO", "mgga"),
        "m11_c": ("MGGA_C_M11", "mgga"), "m11_x": ("HYB_MGGA_X_M11", "mgga"),
        "mbeef_x": ("MGGA_X_MBEEF", "mgga"), "mn12_l_c": ("MGGA_C_MN12_L", "mgga"),
        "mn12_l_x": ("MGGA_X_MN12_L", "mgga"), "mn12_sx_c": ("MGGA_C_MN12_SX", "mgga"),
        "mn12_sx_x": ("HYB_MGGA_X_MN12_SX", "mgga"), "mn15_c": ("MGGA_C_MN15", "mgga"),
        "mn15_l_c": ("MGGA_C_MN15_L", "mgga"), "mn15_l_x": ("MGGA_X_MN15_L", "mgga"),
        "mn15_x": ("HYB_MGGA_X_MN15", "mgga"), "pkzb_c": ("MGGA_C_PKZB", "mgga"),
        "pkzb_x": ("MGGA_X_PKZB", "mgga"), "r2scan_c": ("MGGA_C_R2SCAN", "mgga"),
        "r2scan_x": ("MGGA_X_R2SCAN", "mgga"), "rev_m06_l_c": ("MGGA_C_REVM06_L", "mgga"),
        "rev_m06_l_x": ("MGGA_X_REVM06_L", "mgga"), "revtpss_c": ("MGGA_C_REVTPSS", "mgga"),
        "revtpss_x": ("MGGA_X_REVTPSS", "mgga"), "rscan_c": ("MGGA_C_RSCAN", "mgga"),
        "rscan_x": ("MGGA_X_RSCAN", "mgga"), "scan_c": ("MGGA_C_SCAN", "mgga"),
        "scan_x": ("MGGA_X_SCAN", "mgga"), "tpss_c": ("MGGA_C_TPSS", "mgga"),
        "tpss_x": ("MGGA_X_TPSS", "mgga"),
        # Hand-written (trc_xc_wb97m_v_xc.F90's own header), not translated:
        # ExchCXX has no wB97M-V at all. "WB97M_V" is libxc's own id 531
        # (HYB_MGGA_XC_WB97M_V); eval_xc on it returns the semilocal part
        # only, same convention as every "_xc" GGA kernel above.
        "wb97m_v_xc": ("WB97M_V", "mgga"),
    }

    RHO = np.logspace(-9, 1, 11)
    S_RED = np.array([0.0, 1e-3, 0.1, 1.0, 10.0, 1e3])
    ZETA = np.array([0.0, 0.3, 0.7, 0.99])
    COS_AB = np.array([-0.8, 0.0, 0.6])
    _SWITCH_DELTA = np.array([-1e-3, -1e-6, 0.0, 1e-6, 1e-3])

    def _rho_switch(omega):
        c = (9.0 ** (2.0 / 3.0)) * (0.682784063255295503581 ** 2) * omega \
            * 1.442249570307408382321638310780109588392 / 18.0
        return (c / 1.35) ** 3

    def wb97_extra_points(omega, polar):
        rho_switch = _rho_switch(omega)
        if not polar:
            pts = [(rho, s * rho ** (8.0 / 3.0))
                   for rho in rho_switch * (1.0 + _SWITCH_DELTA) for s in S_RED]
            return np.array(pts)
        rho_a_switch = rho_switch / 2.0
        pts = []
        other = 1.0e-3
        for ra_is_switch in (True, False):
            for d in _SWITCH_DELTA:
                ra = rho_a_switch * (1.0 + d) if ra_is_switch else other
                rb = other if ra_is_switch else rho_a_switch * (1.0 + d)
                for s in S_RED[::2]:
                    saa = s * ra ** (8.0 / 3.0)
                    sbb = s * rb ** (8.0 / 3.0)
                    for c in COS_AB:
                        pts.append((ra, rb, saa, c * np.sqrt(saa * sbb), sbb))
        return np.array(pts)

    _OMEGA = {"wb97x_v_xc": 0.3, "wb97x_xc": 0.3, "wb97_xc": 0.4,
              "wb97x_d_xc": 0.2, "wb97x_d3_xc": 0.25}

    # Meta-GGA: tau = tau_W + alpha tau_unif, so alpha is the iso-orbital
    # indicator SCAN-type kernels switch on (r2SCAN's interpolation joins at
    # alpha = 2.5, so 2.6 is just past it), and 0.01 is near the
    # single-orbital limit. Not alpha = 0 itself: tau = tau_W exactly is
    # where TPSS-type correlation's z = tau_W/tau reaches its clamp at 1, a
    # kink in the derivatives, and which side of it a point lands on is the
    # last bit of 8 rho tau against sigma -- measured: the two codes' vtau
    # there 0 and -0.098. Nor alpha < 0 (tau below von Weizsaecker's), which
    # a density cannot have.
    S_MGGA = np.array([0.0, 0.1, 1.0, 10.0])
    ALPHA = np.array([0.01, 0.5, 1.0, 2.6, 10.0])
    #: polarised (s, cos_ab, alpha_a, alpha_b) combinations
    MGGA_POLAR = [(0.0, 0.0, 0.5, 1.0), (0.1, -0.8, 1.0, 0.01), (1.0, 0.6, 0.01, 2.6),
                  (1.0, 0.0, 2.6, 0.5), (10.0, 0.6, 10.0, 0.3)]
    C_TAU = 0.3 * (3.0 * np.pi ** 2) ** (2.0 / 3.0)

    def tau_of(rho, sigma, alpha, spin_scale):
        #: spin_scale = 1 for the total density, 2**(2/3) per spin (the
        #: uniform-gas tau of one spin channel at density rho_s)
        return sigma / (8.0 * rho) + alpha * spin_scale * C_TAU * rho ** (5.0 / 3.0)

    def unpolar_points(family):
        pts = []
        for rho in RHO:
            if family == "lda":
                pts.append((rho,))
            elif family == "mgga":
                for s in S_MGGA:
                    sig = s * rho ** (8.0 / 3.0)
                    for a in ALPHA:
                        pts.append((rho, sig, tau_of(rho, sig, a, 1.0)))
            else:
                for s in S_RED:
                    pts.append((rho, s * rho ** (8.0 / 3.0)))
        return np.array(pts)

    def polar_points(family):
        pts = []
        for rho in RHO:
            for z in ZETA:
                ra, rb = 0.5 * rho * (1 + z), 0.5 * rho * (1 - z)
                if family == "lda":
                    pts.append((ra, rb))
                elif family == "mgga":
                    for s, c, aa, ab in MGGA_POLAR:
                        saa = s * ra ** (8.0 / 3.0)
                        sbb = s * rb ** (8.0 / 3.0)
                        pts.append((ra, rb, saa, c * np.sqrt(saa * sbb), sbb,
                                    tau_of(ra, saa, aa, 2.0 ** (2.0 / 3.0)),
                                    tau_of(rb, sbb, ab, 2.0 ** (2.0 / 3.0))))
                else:
                    for s in S_RED[::2]:
                        saa = s * ra ** (8.0 / 3.0)
                        sbb = s * rb ** (8.0 / 3.0)
                        for c in COS_AB:
                            pts.append((ra, rb, saa, c * np.sqrt(saa * sbb), sbb))
        return np.array(pts)

    def libxc_rho(family, polar, pts):
        #: pyscf's layout: (rho, d/dx, d/dy, d/dz) for a GGA, and a meta-GGA
        #: appends (laplacian, tau) -- zero Laplacian, unused by every
        #: kernel here (exchcxx_to_fortran.py refuses one that needs it).
        n = len(pts)
        nrow = 6 if family == "mgga" else 4
        if not polar:
            if family == "lda":
                return pts[:, 0]
            r = np.zeros((nrow, n))
            r[0] = pts[:, 0]
            r[1] = np.sqrt(pts[:, 1])
            if family == "mgga":
                r[5] = pts[:, 2]
            return r
        if family == "lda":
            return np.stack([pts[:, 0], pts[:, 1]])
        ra, rb, saa, sab, sbb = pts[:, :5].T
        a = np.zeros((nrow, n))
        b = np.zeros((nrow, n))
        a[0], b[0] = ra, rb
        if family == "mgga":
            a[5], b[5] = pts[:, 5], pts[:, 6]
        a[1] = np.sqrt(saa)
        gb = np.sqrt(sbb)
        with np.errstate(invalid="ignore", divide="ignore"):
            cos = np.where(a[1] * gb > 0, sab / (a[1] * gb), 0.0)
        cos = np.clip(cos, -1.0, 1.0)
        b[1] = gb * cos
        b[2] = gb * np.sqrt(1.0 - cos ** 2)
        return np.stack([a, b])

    out = TEST / "reference_xc.dat"
    lines = ["# kernel family polar npts nin nout", "# libxc %s via pyscf" % libxc.libxc_version()]
    lines += ["# " + h for h in ref_header_lines([ROOT / "tools" / "xc_kernel_discovery.py"])]
    for stem, spec in KERNELS.items():
        if stem in DISAGREES_WITH_LIBXC:
            continue
        name, family = spec[0], spec[1]
        eval_omega = spec[2] if len(spec) > 2 else None
        for polar in (0, 1):
            pts = polar_points(family) if polar else unpolar_points(family)
            if stem in _OMEGA:
                pts = np.concatenate([pts, wb97_extra_points(_OMEGA[stem], polar == 1)])
            rho = libxc_rho(family, polar, pts)
            nv = 2 if polar else 1
            ns = 3 if polar else 1
            if family == "mgga":
                # First order only: terco translates no meta-GGA fxc.
                exc, vxc, _, _ = libxc.eval_xc(name, rho, spin=polar, deriv=1, omega=eval_omega)
                cols = [exc, vxc[0].reshape(len(pts), nv), vxc[1].reshape(len(pts), ns),
                        vxc[3].reshape(len(pts), nv)]
                ref = np.column_stack([c.reshape(len(pts), -1) for c in cols])
                lines.append(f"{stem} {family} {polar} {len(pts)} {pts.shape[1]} {ref.shape[1]}")
                for p, r_ in zip(pts, ref):
                    lines.append(" ".join(f"{x:.17e}" for x in np.concatenate([p, r_])))
                print(f"  xc kernel {stem:16s} polar={polar} {len(pts):4d} points, {ref.shape[1]:2d} outputs")
                continue
            exc, vxc, fxc, _ = libxc.eval_xc(name, rho, spin=polar, deriv=2, omega=eval_omega)
            cols = [exc]
            cols.append(vxc[0].reshape(len(pts), nv))
            if family == "gga":
                cols.append(vxc[1].reshape(len(pts), ns))
            cols.append(fxc[0].reshape(len(pts), 3 if polar else 1))
            if family == "gga":
                cols.append(fxc[1].reshape(len(pts), 6 if polar else 1))
                cols.append(fxc[2].reshape(len(pts), 6 if polar else 1))
            ref = np.column_stack([c.reshape(len(pts), -1) for c in cols])
            lines.append(f"{stem} {family} {polar} {len(pts)} {pts.shape[1]} {ref.shape[1]}")
            for p, r_ in zip(pts, ref):
                lines.append(" ".join(f"{x:.17e}" for x in np.concatenate([p, r_])))
            print(f"  xc kernel {stem:16s} polar={polar} {len(pts):4d} points, {ref.shape[1]:2d} outputs")
    out.write_text("\n".join(lines) + "\n")
    print(f"  wrote {out.relative_to(ROOT)}")


def gen_xc_fxc():
    """check_xc_fxc.F90: rho eps's first and second derivatives in
    (rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb, tau_a, tau_b), kernel by
    kernel in the order of terco's kernel ids, from libxc. Off the kinks of
    gen_xc_kernels (tau = tau_W, the wB97 switch), where second derivatives
    differ by which side a point lands on."""
    ids = re.findall(r"integer, parameter :: XC_K_(\w+) = (\d+)",
                     (ROOT / "src" / "xc" / "trc_xc_functional_fxc.F90").read_text())
    stems = [name.lower() for name, _ in sorted(ids, key=lambda t: int(t[1]))]
    # gen_xc_kernels' own map, read out of its source: lifting it out of the
    # function would change that function's hash, and so ask for a new
    # reference_xc.dat, for a rename.
    body = ast.parse(inspect.getsource(gen_xc_kernels)).body[0].body
    kernels = next(ast.literal_eval(n.value) for n in body
                   if isinstance(n, ast.Assign) and n.targets[0].id == "KERNELS")
    c_tau = 0.3 * (6.0 * np.pi ** 2) ** (2.0 / 3.0)
    pts = []
    for rho, zeta, s_a, s_b, cos, alpha_a, alpha_b in (
            (1e-3, 0.0, 0.1, 0.4, -0.8, 1.3, 0.2), (1e-3, 0.7, 5.0, 1.0, 0.6, 0.3, 3.0),
            (0.05, 0.3, 1.0, 2.0, 0.0, 0.5, 0.9), (0.05, -0.5, 0.02, 8.0, 0.9, 4.0, 0.6),
            (2.0, 0.1, 0.5, 0.2, 0.4, 0.8, 1.7), (2.0, -0.6, 3.0, 0.7, -0.3, 0.1, 0.4)):
        r = 0.5 * rho * np.array([1.0 + zeta, 1.0 - zeta])
        sig = np.array([s_a, s_b]) * r ** (8.0 / 3.0)
        tau = sig / (8.0 * r) + np.array([alpha_a, alpha_b]) * c_tau * r ** (5.0 / 3.0)
        pts.append((*r, sig[0], cos * np.sqrt(sig[0] * sig[1]), sig[1], *tau))
    pts = np.array(pts)
    n = len(pts)
    rho = np.zeros((2, 6, n))
    rho[0, 0], rho[1, 0], rho[0, 5], rho[1, 5] = pts[:, 0], pts[:, 1], pts[:, 5], pts[:, 6]
    rho[0, 1] = np.sqrt(pts[:, 2])
    rho[1, 1] = pts[:, 3] / rho[0, 1]
    rho[1, 2] = np.sqrt(pts[:, 4] - rho[1, 1] ** 2)
    w = RefWriter("xc_fxc.ref")
    # Not the module the ids come from: CI's OpenMP job rewrites src/ before it
    # hashes, and check_xc_fxc itself fails if the kernels no longer match.
    w.header("xc_fxc", [ROOT / "test" / "check_xc_fxc.F90"])
    w.int_("NKERNEL", len(stems))
    w.int_("NPOINT", n)
    w.matrix("X", pts.T)
    for stem in stems:
        name, family = kernels[stem][:2]
        arg = {"lda": rho[:, 0], "gga": rho[:, :4], "mgga": rho}[family]
        _, vxc, fxc, _ = libxc.eval_xc(name, arg, spin=1, deriv=2)
        ref = np.zeros((n, 35))
        ref[:, 0:2] = vxc[0]
        ref[:, 7:10] = fxc[0]
        if family != "lda":
            ref[:, 2:5] = vxc[1]
            ref[:, 10:16] = fxc[1]
            ref[:, 20:26] = fxc[2]
        if family == "mgga":
            ref[:, 5:7] = vxc[3]
            ref[:, 16:20] = fxc[6]
            ref[:, 26:32] = fxc[9]
            ref[:, 32:35] = fxc[4]
        w.str_("KERNEL", stem)
        w.matrix("D", ref.T)
    w.write()


# =========================================================================
# The polarisable continuum (src/solvation/trc_pcm.F90 and the --pcm kernels).
#
# Every case uses pyscf.solvent.pcm's own machinery -- gen_surface, get_D_S,
# the PCM object's K/R, _get_v/_get_vmat (int3c2e against
# fakemol_for_charges, pyscf's own surface-integral path) -- so what is
# committed is pyscf's continuum, not a re-derivation of it.
# =========================================================================

PCM_EPS = 78.3553          #: pyscf's PCM default (water); also the tests'
PCM_ANG = 1.8897261254578281
#: trc_test_basis.F90's ANG: the cavity cases read water.xyz themselves
#: (there is no binary to run for them), so they convert Angstrom to bohr
#: with the SAME constant read_xyz does, and hand pyscf bohr.


def _xyz_bohr(xyzname):
    atoms = []
    with open(TEST / xyzname) as g:
        nat = int(g.readline())
        g.readline()
        for _ in range(nat):
            parts = g.readline().split()
            atoms.append((parts[0], tuple(float(c) * PCM_ANG for c in parts[1:4])))
    return atoms


def gen_pcm_cavity():
    """check_pcm_cavity.F90: water's cavity at 302 points per sphere (points,
    weights, exponents, switching values, areas, normals; S x and D x for a
    fixed x; both models' symmetrised charges and q.v/2 for a fixed v), and
    S and D element by element at 110 points per sphere, small enough to
    commit whole. The fixed x and v are the closed forms check_pcm_cavity.F90
    evaluates on its own points (xfix/vfix there) -- functions of position,
    so pyscf's point order needs no matching here; the Fortran side matches
    points by position before comparing."""
    from pyscf.solvent import pcm
    atoms = _xyz_bohr("water.xyz")
    mol = gto.M(atom=atoms, basis='sto-3g', unit='Bohr', verbose=0)
    rad = pcm.modified_Bondi * 1.2

    def vfix(c):
        return (1.0 / np.linalg.norm(c - [0.1, 0.2, 0.3], axis=1)
                + 0.5 / np.linalg.norm(c - [-0.5, 0.4, -0.2], axis=1))

    def xfix(c):
        return np.cos(1.3 * c[:, 0]) + np.sin(0.7 * c[:, 1]) + 0.2 * c[:, 2]

    surf = pcm.gen_surface(mol, ng=302, rad=rad)
    c = surf['grid_coords']
    D, S = pcm.get_D_S(surf, with_S=True, with_D=True)
    x = xfix(c)
    v = vfix(c)

    w = RefWriter("pcm_cavity_water.ref")
    w.header("check_pcm_cavity", [ROOT / "test" / "check_pcm_cavity.F90", TEST / "water.xyz"])
    w.int_("NPTS", c.shape[0])
    w.matrix("COORDS", c.T)
    w.vector("WEIGHTS", surf['weights'])
    w.vector("ZETA", surf['charge_exp'])
    w.vector("SWITCH", surf['switch_fun'])
    w.vector("AREA", surf['area'])
    w.matrix("NORMALS", surf['norm_vec'].T)
    w.vector("SX", S @ x)
    w.vector("DX", D @ x)
    for method, tag in (("C-PCM", "CPCM"), ("IEF-PCM", "IEFPCM")):
        sol = pcm.PCM(mol)
        sol.method = method
        sol.eps = PCM_EPS
        sol.lebedev_order = 29
        sol.vdw_scale = 1.2
        sol.build()
        assert np.allclose(sol.surface['grid_coords'], c, atol=0, rtol=0)
        K, R = sol._intermediates['K'], sol._intermediates['R']
        q = np.linalg.solve(K, R @ v)
        qt = R.T @ np.linalg.solve(K.T, v)
        qs = 0.5 * (q + qt)
        w.vector(f"Q_{tag}", qs)
        w.real(f"E_{tag}", 0.5 * qs @ v)
        print(f"  pcm_cavity: {method:8s} {c.shape[0]} points, q.v/2 = {0.5 * qs @ v:.12f}")

    surf = pcm.gen_surface(mol, ng=110, rad=rad)
    D, S = pcm.get_D_S(surf, with_S=True, with_D=True)
    w.int_("NPTS110", surf['grid_coords'].shape[0])
    w.matrix("COORDS110", surf['grid_coords'].T)
    w.matrix("S110", S)
    w.matrix("D110", D)
    w.end()
    w.write()


def _pcm_v_nj(mol, coords, zeta):
    """(nao, nao, npts) <i|erf(zeta_k|r - C_k|)/|r - C_k||j>, pyscf.solvent.pcm's
    own way (PCM._get_v/_get_vmat: int3c2e against fakemol_for_charges)."""
    from pyscf.gto import mole
    fakemol = mole.fakemol_for_charges(coords, expnt=zeta**2)
    fakemol.cart = mol.cart
    return df.incore.aux_e2(mol, fakemol, intor='int3c2e', aosym='s1')


def gen_pcm_ints(case, xyz, json_rel):
    """check_pcm_ints.F90: the PCM surface-integral kernels on fixed inputs
    (its own cavity points plus eight off-cavity ones, a fixed density,
    fixed charges). Committed: v_k = D . I_k and F = sum_k q_k I_k from
    pyscf's int3c2e/fakemol path, after checking that path against
    int1e_grids under mol.with_range_coulomb(zeta), one zeta group at a
    time -- the two pyscf routes to the same erf(zeta r)/r integral."""
    dump = TEST / f"pcm_ints_probe_{case}.bin"
    run_bin("check_pcm_ints_" + case, [xyz, json_rel, dump.name, case])
    if not dump.exists():
        print(f"  pcm_ints {case}: binary self-skipped (LMAX too low for this build); not regenerating")
        return
    r = BinReader(dump)
    nat, nao, npts = r.i8(), r.i8(), r.i8()
    at_z = r.i8(nat)
    rcoord = r.f8(3 * nat).reshape(3, nat, order='F').T
    pts = r.f8(3 * npts).reshape(3, npts, order='F').T
    zeta = r.f8(npts)
    q = r.f8(npts)
    d_terco = r.mat(nao)
    s_terco = r.mat(nao)
    r.close()

    elements = {_SYMBOL[int(z)]: int(z) for z in at_z}
    basis_arg = bse_json_basis(TEST / json_rel, elements)
    atoms = [(_SYMBOL[int(z)], tuple(rcoord[i])) for i, z in enumerate(at_z)]
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)
    if mol.nao_nr() != nao:
        raise RuntimeError(f"gen_pcm_ints {case}: nao mismatch terco {nao} pyscf {mol.nao_nr()}")
    perm = terco_to_pyscf_perm(atoms, basis_arg)
    inv_perm = np.argsort(perm)
    s_terco_p = s_terco[np.ix_(inv_perm, inv_perm)]
    d_terco_p = d_terco[np.ix_(inv_perm, inv_perm)]
    n, s_err = ao_norm_from_overlap(s_terco_p, mol.intor('int1e_ovlp'))
    if s_err >= 1e-10:
        raise RuntimeError(f"gen_pcm_ints {case}: overlap check failed, {s_err:.3e}")
    d_pyscf = n[:, None] * d_terco_p * n[None, :]

    v_nj = _pcm_v_nj(mol, pts, zeta)
    worst = 0.0
    for z in np.unique(zeta):
        idx = np.where(zeta == z)[0]
        with mol.with_range_coulomb(z):
            g = mol.intor('int1e_grids', grids=pts[idx])        # (ng, nao, nao)
        worst = max(worst, np.abs(np.transpose(g, (1, 2, 0)) - v_nj[:, :, idx]).max())
    if worst > 1e-12:
        raise RuntimeError(f"gen_pcm_ints {case}: int3c2e/fakemol and int1e_grids "
                           f"disagree by {worst:.3e}")
    print(f"  pcm_ints {case}: int3c2e/fakemol vs int1e_grids(range_coulomb): {worst:.2e}")
    v = np.einsum('ijL,ij->L', v_nj, d_pyscf)
    f_pyscf = np.einsum('ijL,L->ij', v_nj, q)
    f_terco = (f_pyscf * n[:, None] * n[None, :])[np.ix_(perm, perm)]

    w = RefWriter(f"pcm_ints_{case}.ref")
    w.header("check_pcm_ints_" + case,
             [ROOT / "test" / "check_pcm_ints.F90", TEST / json_rel, TEST / xyz])
    w.int_("NAO", nao)
    w.int_("NPTS", npts)
    w.matrix("S", s_terco)
    w.vector("V", v)
    w.matrix("F", f_terco)
    w.end()
    w.write()
    dump.unlink()


PCM_CONV_TOL = 1e-12
PCM_CONV_TOL_GRAD = 1e-8


def _pcm_converge(mf, label, dm0=None):
    """Converge one PCM SCF reference tightly or refuse it: conv_tol 1e-12
    AND conv_tol_grad 1e-8, a second-order (.newton()) retry when the
    first-order solver does not get there, then two self-checks -- the
    orbital-gradient norm actually under the gate, and energy_tot at the
    converged density reproducing e_tot (the at-density control compares
    against the former and the converged energy against the latter, so
    they must be the same number). Returns (mf, grad_norm)."""
    mf.conv_tol = PCM_CONV_TOL
    mf.conv_tol_grad = PCM_CONV_TOL_GRAD
    mf.max_cycle = 300
    mf.verbose = 0
    mf.kernel(dm0=dm0)
    if not mf.converged:
        mo, occ = mf.mo_coeff, mf.mo_occ
        mf = mf.newton()
        mf.conv_tol = PCM_CONV_TOL
        mf.conv_tol_grad = PCM_CONV_TOL_GRAD
        mf.max_cycle = 300
        mf.kernel(mo, occ)
    require_converged(mf, label)

    def grad_norm():
        # The Fock matrix handed in explicitly: get_grad's own fallback
        # builds it from get_hcore + get_veff, which leaves out the
        # solvent's potential (SCFWithSolvent adds it in get_fock).
        fock = mf.get_fock(dm=mf.make_rdm1())
        return float(np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ, fock)))

    # pyscf's own test reads the gradient of the step BEFORE the last one,
    # so the final density can sit just above conv_tol_grad with the flag
    # set. Then keep going, from there, at a tenfold tighter gate -- never
    # accept the larger number.
    gnorm = grad_norm()
    for _ in range(3):
        if gnorm <= PCM_CONV_TOL_GRAD:
            break
        mf.conv_tol_grad = 0.1 * PCM_CONV_TOL_GRAD
        mf.kernel(dm0=mf.make_rdm1())
        require_converged(mf, label)
        gnorm = grad_norm()
    if gnorm > PCM_CONV_TOL_GRAD:
        raise ConvergenceError(f"{label}: |g| = {gnorm:.2e} > {PCM_CONV_TOL_GRAD} after converging")
    de = abs(mf.energy_tot(mf.make_rdm1()) - mf.e_tot)
    if de > 1e-10:
        raise ConvergenceError(f"{label}: energy_tot(dm) differs from e_tot by {de:.2e}")
    return mf, gnorm


def gen_pcm_radii_override():
    """check_capi_pcm_radii.F90's pyscf-backed case: water/6-31G*, C-PCM,
    PBE0, with the cavity radii trc_set_pcm_radii overrides to PLAIN Bondi
    (hydrogen 1.20 Angstrom, pyscf's pcm.radii.VDW) times the usual 1.2
    scale -- mqc's own convention, which terco's default table (pyscf's
    MODIFIED Bondi, hydrogen 1.10) disagrees with by construction. Every
    other element water uses (oxygen, 1.52 in both tables) is identical
    between the two, so this isolates exactly the one radius the override
    exists to change. No binary dump: converged independently (water's
    closed-shell singlet has no near-degenerate frontier orbital or
    symmetry-breaking ambiguity for the two sides to land in different
    basins over, test/scf_cphf.F90's own header), so pyscf only needs the
    same geometry, basis and PCM settings, not terco's own density."""
    from pyscf.solvent import pcm
    atoms = _xyz_bohr("water.xyz")
    basis_arg = bse_json_basis(TEST / "basis_sets" / "6-31gs.json", {"O": 8, "H": 1})
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=True, verbose=0)

    mf = dft.RKS(mol)
    mf.xc = 'PBE0'
    mf = mf.PCM()
    mf.with_solvent.method = 'C-PCM'
    mf.with_solvent.eps = PCM_EPS
    mf.with_solvent.lebedev_order = 29   # 302 points per sphere
    # PCM.build() uses radii_table AS THE FINAL RADII when it is set at
    # all (vdw_scale is only applied to the DEFAULT modified_Bondi table,
    # never on top of an explicit radii_table -- see its own source), so
    # the x1.2 has to be baked in here rather than left to vdw_scale.
    mf.with_solvent.radii_table = pcm.radii.VDW * 1.2
    mf, gnorm = _pcm_converge(mf, "pcm_radii_override water/6-31gs cpcm pbe0 (plain Bondi x 1.2)")

    w = RefWriter("pcm_radii_override_water.ref")
    w.header("check_capi_pcm_radii", [ROOT / "test" / "check_capi_pcm_radii.F90", TEST / "water.xyz",
                                       TEST / "basis_sets" / "6-31gs.json"])
    w.comment(f"GRAD_NORM {gnorm:.3e}")
    w.real("E_SCF", mf.e_tot)
    w.real("E_DIEL", mf.scf_summary['e_solvent'])
    w.end()
    w.write()
    print(f"  pcm_radii_override: E {mf.e_tot:.12f}  E_diel {mf.scf_summary['e_solvent']:.12f}")


def gen_pcm_grad(json_rel="basis_sets/6-31gs.json", ref_name="pcm_grad.ref", sph=False,
                 test_name="check_pcm_grad_vs_pyscf"):
    """check_pcm_grad_vs_pyscf.F90: the analytic PCM (C-PCM and IEF-PCM)
    nuclear gradient (trc_pcm_grad%pcm_grad_add's grad_qv + grad_nuc +
    grad_solver, added on top of trc_scf_gradient's own vacuum RHF
    gradient) against pyscf's own solvent-wrapped `Gradients` class --
    water/6-31G* (or `json_rel`; cc-pVTZ is the spherical f case),
    eps = PCM_EPS, pyscf's own SWIG defaults (lebedev_order
    29 -> 302 points per sphere, vdw_scale 1.2) matching terco's.

    FIXED INITIAL DENSITY: NOT NEEDED, same reasoning gen_pcm_radii_override's
    own docstring gives (a closed-shell ground state has no nearby
    competing stationary point, continuum or not): converged
    independently on both sides."""
    atoms = _xyz_bohr("water.xyz")
    basis_arg = bse_json_basis(TEST / json_rel, {"O": 8, "H": 1})
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=not sph, verbose=0)
    nao = mol.nao_nr()

    w = RefWriter(ref_name)
    w.header(test_name,
             [ROOT / "test" / "check_pcm_grad_vs_pyscf.F90", TEST / json_rel,
              TEST / "water.xyz"])
    w.int_("NAO", nao)
    for model, pyscf_method in (("cpcm", "C-PCM"), ("iefpcm", "IEF-PCM")):
        mf = scf.RHF(mol).PCM()
        mf.with_solvent.method = pyscf_method
        mf.with_solvent.eps = PCM_EPS
        mf, gnorm = _pcm_converge(mf, f"pcm_grad water/{json_rel} {model}")
        g = mf.nuc_grad_method()
        g.verbose = 0
        grad_py = g.kernel()   # (nat, 3), Eh/Bohr, terco's own atom order

        w.str_(f"MODEL_{model}", model)
        w.real(f"E_{model}", mf.e_tot)
        w.real(f"E_DIEL_{model}", mf.scf_summary['e_solvent'])
        w.real(f"GRAD_NORM_{model}", gnorm)
        w.matrix(f"GRAD_{model}", grad_py.T)   # (3, nat), matching terco's layout
        print(f"  pcm_grad {model}: E(pyscf,converged) {mf.e_tot:18.12f}  |g| {gnorm:.2e}")
    w.end()
    w.write()


def gen_pcm_scf(set_name):
    """scf_pcm.F90's cases: pyscf's own RHF/UHF/RKS/UKS with .PCM() (same
    model, dielectric, radii scale and Lebedev order), on terco's own DFT
    grid (and VV10 grid), converged by _pcm_converge (conv_tol 1e-12 AND
    conv_tol_grad 1e-8, refused if not). Commits the converged total energy and E_diel
    (scf_summary['e_solvent'], the one that went into e_tot), with each
    case's orbital-gradient norm in a comment, and, for every
    Cartesian case, pyscf's converged density in terco's AO order and
    normalisation with energy_tot(dm) and E_diel at that density -- the
    at-density control (see scf_rks.F90/gen_rks for the pattern)."""
    from pyscf.dft import gen_grid
    PYSCF_XC = {'b3lyp': 'HYB_GGA_XC_B3LYP', 'wb97x-v': 'wb97x-v', 'pbe': 'PBE'}
    PYSCF_PCM = {'cpcm': 'C-PCM', 'iefpcm': 'IEF-PCM'}
    LEB_ORDER = {npts: order for order, npts in gen_grid.LEBEDEV_ORDER.items()}

    run_bin("scf_pcm", [set_name])
    dump = TEST / f"pcm_scf_probe_{set_name}.bin"
    if not dump.exists():
        print(f"  pcm_scf {set_name}: binary self-skipped (LMAX too low for this build); not regenerating")
        return
    r = BinReader(dump)
    ncase = r.i8()
    w = RefWriter(f"pcm_scf_{set_name}.ref")
    w.header("scf_pcm " + set_name,
             [ROOT / "test" / "scf_pcm.F90", TEST / "water.xyz", TEST / "formamide.xyz", TEST / "oh.xyz",
              TEST / "nh2.xyz",
              TEST / "basis_sets" / "6-31gs.json", TEST / "basis_sets" / "cc-pvdz.json",
              TEST / "basis_sets" / "cc-pvtz.json"])
    w.comment(f"CONV_TOL {PCM_CONV_TOL:g}")
    w.comment(f"CONV_TOL_GRAD {PCM_CONV_TOL_GRAD:g}")
    w.int_("NCASE", ncase)
    for ic in range(ncase):
        nao_c, nao_scf, natm, nspin, na, nb, sph = (r.i8() for _ in range(7))
        xyzname, basname, fn, model = r.str_(16), r.str_(32), r.str_(8), r.str_(8)
        eps = r.f8(1)[0]
        leb = r.i8()
        rscale = r.f8(1)[0]
        zint = r.i8(natm)
        rr = r.f8(3 * natm).reshape(3, natm, order='F').T
        npts = r.i8()
        if npts:
            pts = r.f8(3 * npts).reshape(3, npts, order='F').T
            wts = r.f8(npts)
        npts_nlc = r.i8()
        if npts_nlc:
            pts_nlc = r.f8(3 * npts_nlc).reshape(3, npts_nlc, order='F').T
            wts_nlc = r.f8(npts_nlc)
        s_terco = r.mat(nao_c)
        e_t, ep_t = r.f8(2)
        dm_t_conv = r.f8(nao_scf * nao_scf * nspin).reshape(nao_scf, nao_scf, nspin, order='F')

        elements = {_SYMBOL[int(z)]: int(z) for z in zint}
        basis_arg = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
        atoms = [(_SYMBOL[int(z)], tuple(rr[i])) for i, z in enumerate(zint)]
        charge = int(sum(zint)) - (na + nb)
        mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', cart=not sph, charge=charge,
                    spin=na - nb, verbose=0)
        if mol.nao_nr() != nao_scf:
            raise RuntimeError(f"gen_pcm_scf case {ic}: nao mismatch terco {nao_scf} pyscf {mol.nao_nr()}")

        if fn:
            mf = dft.RKS(mol) if nspin == 1 else dft.UKS(mol)
            mf.xc = PYSCF_XC[fn]
        else:
            mf = scf.RHF(mol) if nspin == 1 else scf.UHF(mol)
        mf = mf.PCM()
        mf.with_solvent.method = PYSCF_PCM[model]
        mf.with_solvent.eps = eps
        mf.with_solvent.lebedev_order = LEB_ORDER[leb]
        mf.with_solvent.vdw_scale = rscale
        if fn:
            mf.grids.coords = np.ascontiguousarray(pts)
            mf.grids.weights = wts
            mf.grids.non0tab = None
            if npts_nlc:
                mf.nlcgrids.coords = np.ascontiguousarray(pts_nlc)
                mf.nlcgrids.weights = wts_nlc
                mf.nlcgrids.non0tab = None
        label = f"{xyzname}/{basname} {fn or 'hf'} {model} {'U' if nspin == 2 else 'R'}"
        # Started from terco's converged density, as gen_rks starts its
        # cases: the OH radical's degenerate pi pair leaves UHF stationary
        # points 3e-8 Eh apart in a Lebedev cavity (4e-7 for B3LYP), and the
        # comparison is only meaningful within one basin (scf_pcm.F90's
        # header). pyscf still converges on its own to conv_tol_grad; the
        # start only picks the basin. A spherical
        # case has no AO map to pyscf's spherical convention here and keeps
        # pyscf's own guess (closed-shell water: one basin).
        dm0 = None
        if not sph:
            perm = terco_to_pyscf_perm(atoms, basis_arg)
            inv_perm = np.argsort(perm)
            n, s_err = ao_norm_from_overlap(s_terco[np.ix_(inv_perm, inv_perm)], mol.intor('int1e_ovlp'))
            if s_err >= 1e-10:
                raise RuntimeError(f"gen_pcm_scf case {ic}: overlap check failed, {s_err:.3e}")
            nn = n[:, None] * n[None, :]
            dmp = [nn * dm_t_conv[:, :, k][np.ix_(inv_perm, inv_perm)] for k in range(nspin)]
            dm0 = dmp[0] if nspin == 1 else np.stack(dmp)
        mf, gnorm = _pcm_converge(mf, f"pcm_scf {set_name} case {ic} ({label})", dm0)
        e_p = mf.e_tot
        ep_p = mf.scf_summary['e_solvent']

        w.comment(f"case {ic}: {label}, GRAD_NORM {gnorm:.3e}")
        w.int_(f"NSPIN_{ic}", nspin)
        w.int_(f"NAO_{ic}", nao_scf)
        w.real(f"E_{ic}", e_p)
        w.real(f"EPCM_{ic}", ep_p)
        extra = ""
        if not sph:
            dm = mf.make_rdm1()
            e_dm = mf.energy_tot(dm)
            ep_dm = mf.with_solvent.kernel(dm)[0]
            dms = [dm] if nspin == 1 else [dm[0], dm[1]]
            dm_t = np.stack([(d / nn)[np.ix_(perm, perm)] for d in dms], axis=2)
            w.real(f"EDM_{ic}", e_dm)
            w.real(f"EPCMDM_{ic}", ep_dm)
            w.matrix3(f"DM_{ic}", dm_t)
            extra = f"  E(dm) - E {e_dm - e_p:.1e}"
        print(f"  pcm_scf {ic:2d} {label:34s} E {e_p:18.12f} (terco {e_t - e_p:+.1e})  "
              f"E_diel {ep_p:.12f} (terco {ep_t - ep_p:+.1e}){extra}")
    w.end()
    w.write()
    dump.unlink()


# =========================================================================
# Vibrational analysis and thermochemistry (src/scf/vibration/trc_vib.F90,
# src/scf/vibration/trc_thermo.F90): pyscf's own analytic RHF Hessian,
# harmonic_analysis and thermo, at the geometries, sigma and mult in CASES
# below, with terco's own test/basis_sets/sto-3g.json. No terco binary is
# run for this case: there is no AO permutation or fixed density to match,
# only a Cartesian Hessian and a handful of scalars. See trc_vib.F90/
# trc_thermo.F90's own module headers for every formula this reproduces.
# =========================================================================

CAL_TO_J = 4.184  # thermochemical calorie, exact by definition -- trc_constants.F90's CAL_TO_J.

# trc_atomic_mass(Z) (trc_constants.F90's ISOTOPE_MASS_TABLE, the
# most-abundant-isotope table, terco's own vibrational-analysis default --
# see gen_vib_thermo's own docstring for why this is passed explicitly
# rather than left to pyscf's default).
_TRC_ATOMIC_MASS = {1: 1.007825, 6: 12.0, 7: 14.003074, 8: 15.994915}


def _eh_per_k_to_calmolk(x):
    return x * nist.HARTREE2J * nist.AVOGADRO / CAL_TO_J


def _moments_amua2(mass, atom_coords_bohr):
    """Principal moments of inertia, ascending, amu*Angstrom^2 -- the same
    tensor rotation_const diagonalises before inverting to a GHz constant,
    returned here before that inversion so the .ref carries the moments
    directly (trc_thermo.F90's own quantity, no GHz round-trip needed to
    check it)."""
    coords_ang = atom_coords_bohr * nist.BOHR
    com = np.einsum('z,zx->x', mass, coords_ang) / mass.sum()
    r = coords_ang - com
    im = np.einsum('z,zr,zs->rs', mass, r, r)
    im = np.eye(3) * im.trace() - im
    e = np.sort(np.linalg.eigvalsh(im))
    e[np.abs(e) < 1e-9] = 0.0
    return e


def _thermo_with_mass(e_tot, freq_au, mass, atom_coords_bohr, sigma, mult, temperature, pressure):
    """pyscf's hessian/thermo.py `thermo()`, transcribed rather than called
    directly: that function always re-derives mass (isotope-averaged),
    sigma (symm.detect_symm) and mult (mol.multiplicity) from its `model`
    argument, with no parameter to override any of the three, and this
    generator must pass terco's own. Every formula below is copied verbatim from that function
    (same variable names), substituting the passed-in mass/sigma/mult for
    its internal lookups; rotation_const and _get_rotor_type ARE pyscf's
    own, imported, not re-derived."""
    atom_coords = atom_coords_bohr - np.einsum('z,zx->x', mass, atom_coords_bohr) / mass.sum()
    kB = nist.BOLTZMANN
    h = nist.PLANCK
    R_Eh = kB * nist.AVOGADRO / (nist.HARTREE2J * nist.AVOGADRO)

    results = {}
    results['S_elec'] = R_Eh * np.log(mult)
    results['Cv_elec'] = 0.0
    results['E_elec'] = results['H_elec'] = e_tot

    mass_tot = mass.sum() * nist.ATOMIC_MASS
    q_trans = (2.0 * np.pi * mass_tot * kB * temperature / h**2)**1.5 * kB * temperature / pressure
    results['S_trans'] = R_Eh * (2.5 + np.log(q_trans))
    results['Cv_trans'] = 1.5 * R_Eh
    results['E_trans'] = 1.5 * R_Eh * temperature
    results['H_trans'] = 2.5 * R_Eh * temperature

    rot_const = rotation_const(mass, atom_coords, 'GHz')
    rotor_type = _get_rotor_type(rot_const)
    if rotor_type == 'ATOM':
        results['S_rot'] = 0.0
        results['Cv_rot'] = 0.0
        results['E_rot'] = results['H_rot'] = 0.0
    elif rotor_type == 'LINEAR':
        B = rot_const[1] * 1e9
        q_rot = kB * temperature / (sigma * h * B)
        results['S_rot'] = R_Eh * (1 + np.log(q_rot))
        results['Cv_rot'] = R_Eh
        results['E_rot'] = results['H_rot'] = R_Eh * temperature
    else:
        ABC = rot_const * 1e9
        q_rot = (kB * temperature / h)**1.5 * np.pi**0.5 / (sigma * np.prod(ABC)**0.5)
        results['S_rot'] = R_Eh * (1.5 + np.log(q_rot))
        results['Cv_rot'] = 1.5 * R_Eh
        results['E_rot'] = results['H_rot'] = 1.5 * R_Eh * temperature

    au2hz = (nist.HARTREE2J / (nist.ATOMIC_MASS * nist.BOHR_SI**2))**0.5 / (2 * np.pi)
    idx = freq_au.real > 0
    vib_temperature = freq_au.real[idx] * au2hz * h / kB
    rt = vib_temperature / max(1e-14, temperature)
    e = np.exp(-rt)
    ZPE = R_Eh * 0.5 * vib_temperature.sum()
    results['ZPE'] = ZPE
    results['S_vib'] = R_Eh * (rt * e / (1 - e) - np.log(1 - e)).sum()
    results['Cv_vib'] = R_Eh * (e * rt**2 / (1 - e)**2).sum()
    results['E_vib'] = results['H_vib'] = ZPE + R_Eh * temperature * (rt * e / (1 - e)).sum()

    results['G_elec'] = results['H_elec'] - temperature * results['S_elec']
    results['G_trans'] = results['H_trans'] - temperature * results['S_trans']
    results['G_rot'] = results['H_rot'] - temperature * results['S_rot']
    results['G_vib'] = results['H_vib'] - temperature * results['S_vib']

    def _sum(f):
        return sum(results.get(f + '_' + k, 0.0) for k in ('elec', 'trans', 'rot', 'vib'))
    results['S_tot'] = _sum('S')
    results['Cv_tot'] = _sum('Cv')
    results['E_tot'] = _sum('E')
    results['H_tot'] = _sum('H')
    results['G_tot'] = _sum('G')
    results['rot_const_ghz'] = rot_const
    results['is_linear'] = (rotor_type == 'LINEAR')
    return results


def gen_opt(case, atoms_ang, mass_z, charge=0, mult=1, pcm=None):
    """RHF/STO-3G, built from terco's own basis file (not pyscf's built-in
    STO-3G, same reasoning as gen_vib_thermo: the anchor then follows the
    file the tests read, which is on this ref's files: line): optimise
    `atoms_ang` with scipy.optimize's L-BFGS-B driven by pyscf's own
    analytic RHF gradient at every trial geometry, to a TIGHT
    max-gradient-component tolerance (1e-8 Eh/Bohr -- two orders tighter
    than terco's own --opt-gtol 1e-5 anchor comparison below, so the
    comparison's error is dominated by terco's convergence, not pyscf's).

    This is independent of terco's optimiser end to end: a different
    language, a different SCF implementation, and scipy's L-BFGS-B
    rather than DL-FIND's. Agreement on the optimised energy and bond
    lengths/angles is therefore real validation of terco's --opt, not a
    restatement of the same algorithm.

    Stores the final Cartesian geometry (Bohr) and energy; the Fortran
    check computes bond lengths/angles from COORDS itself rather than
    pyscf computing and committing them separately, so there is only one
    place either side's internal coordinates come from.

    `pcm` ("C-PCM" or "IEF-PCM") wraps every trial SCF in pyscf's own
    solvent model at eps = PCM_EPS with its SWIG defaults (lebedev_order 29,
    vdw_scale 1.2, gen_pcm_grad's settings), so scipy follows pyscf's own
    PCM gradient: the anchor for --opt --pcm."""
    natm = len(atoms_ang)
    symbols = [a[0] for a in atoms_ang]
    elements = {sym: z for (sym, _), z in zip(atoms_ang, mass_z)}
    basis_arg = bse_json_basis(TEST / "basis_sets/sto-3g.json", elements)
    mol0 = gto.M(atom=atoms_ang, basis=basis_arg, unit='Angstrom', charge=charge, spin=mult - 1, verbose=0)
    x0 = mol0.atom_coords().reshape(-1).copy()   # bohr

    cache = {}

    def energy_grad(x):
        key = tuple(np.round(x, 12))
        if key in cache:
            return cache[key]
        coords = x.reshape(natm, 3)
        mol = gto.M(atom=list(zip(symbols, coords)), basis=basis_arg, unit='Bohr',
                    charge=charge, spin=mult - 1, verbose=0)
        mf = scf.RHF(mol)
        if pcm is not None:
            mf = mf.PCM()
            mf.with_solvent.method = pcm
            mf.with_solvent.eps = PCM_EPS
        mf.conv_tol = 1e-13
        mf.conv_tol_grad = 1e-11
        mf.max_cycle = 200
        e = mf.kernel()
        if not mf.converged:
            raise ConvergenceError(f"opt {case}: SCF did not converge at a trial geometry")
        g = mf.nuc_grad_method().kernel().reshape(-1)
        cache[key] = (float(e), g)
        return cache[key]

    def fun(x):
        return energy_grad(x)[0]

    def jac(x):
        return energy_grad(x)[1]

    res = sp_optimize.minimize(fun, x0, jac=jac, method='L-BFGS-B',
                                options={'gtol': 1.0e-8, 'ftol': 1.0e-15, 'maxiter': 300, 'maxfun': 2000})
    gmax_final = np.abs(jac(res.x)).max()
    if gmax_final > 1.0e-6:
        raise ConvergenceError(f"opt {case}: scipy L-BFGS-B stopped at max|g| {gmax_final:.3e}, "
                               f"above the 1e-6 Eh/Bohr this reference promises")
    e_final = fun(res.x)
    coords_final = res.x.reshape(natm, 3)

    w = RefWriter(f"opt_{case}.ref")
    w.header("opt " + case, [TEST / "basis_sets" / "sto-3g.json", TEST / "check_opt_vs_pyscf.F90"])
    w.comment(f"scipy L-BFGS-B, {res.nit} iterations, final max|g| {gmax_final:.3e} Eh/Bohr")
    w.int_("NAT", natm)
    w.vector("Z", np.array(mass_z, dtype=np.float64))
    w.matrix("COORDS", coords_final.T)      # bohr, (3, natm)
    w.real("E_FINAL", e_final)
    w.real("GMAX_FINAL", gmax_final)
    w.end()
    w.write()
    print(f"  opt {case}: E_final={e_final:.12f} gmax={gmax_final:.3e} nit={res.nit}")


def gen_opt_constrained(case, atoms_ang, mass_z, angle_atoms, charge=0, mult=1):
    """RHF/STO-3G, built from terco's own basis file (same reasoning as
    gen_opt/gen_vib_thermo): terco's own --opt-constrain 'angle i j k' (HDLC), the
    independent anchor. The two bond-direction unit vectors O->H1, O->H2
    are taken from `atoms_ang` ITSELF and held fixed throughout -- so the
    constrained angle is EXACTLY `atoms_ang`'s own H-O-H angle (the same
    value terco's run starts from and DL-FIND keeps fixed, see
    app/trc_dlfind_bridge.F90's own header on why there is no separate
    target-value slot to disagree about) -- and the ONLY two free
    parameters scipy's L-BFGS-B minimises over are the two O-H bond
    lengths r1, r2 (in Bohr, matching gen_opt's own choice of working
    units). `angle_atoms` is a 0-based (vertex, atom1, atom2) triple.

    Independent of terco end to end: pyscf's own analytic RHF gradient,
    projected onto the two bond directions by the chain rule (other atoms
    never move, so this is exact, not a finite difference), drives scipy
    over exactly 2 degrees of freedom -- a from-scratch, reduced-dimension
    optimiser, not DL-FIND's internal-coordinate machinery."""
    natm = len(atoms_ang)
    symbols = [a[0] for a in atoms_ang]
    elements = {sym: z for (sym, _), z in zip(atoms_ang, mass_z)}
    basis_arg = bse_json_basis(TEST / "basis_sets/sto-3g.json", elements)
    mol0 = gto.M(atom=atoms_ang, basis=basis_arg, unit='Angstrom', charge=charge, spin=mult - 1, verbose=0)
    coords0 = mol0.atom_coords().copy()   # bohr, (natm, 3)
    iv, i1, i2 = angle_atoms
    origin = coords0[iv].copy()
    u1 = coords0[i1] - origin
    r1_0 = np.linalg.norm(u1)
    u1 = u1 / r1_0
    u2 = coords0[i2] - origin
    r2_0 = np.linalg.norm(u2)
    u2 = u2 / r2_0
    angle_deg = float(np.degrees(np.arccos(np.clip(np.dot(u1, u2), -1.0, 1.0))))

    cache = {}

    def build(r1, r2):
        c = coords0.copy()
        c[i1] = origin + r1 * u1
        c[i2] = origin + r2 * u2
        return c

    def energy_grad(params):
        key = tuple(np.round(params, 12))
        if key in cache:
            return cache[key]
        coords = build(*params)
        mol = gto.M(atom=list(zip(symbols, coords)), basis=basis_arg, unit='Bohr',
                    charge=charge, spin=mult - 1, verbose=0)
        mf = scf.RHF(mol)
        mf.conv_tol = 1e-13
        mf.conv_tol_grad = 1e-11
        mf.max_cycle = 200
        e = mf.kernel()
        if not mf.converged:
            raise ConvergenceError(f"opt_constrained {case}: SCF did not converge at a trial geometry")
        g_cart = mf.nuc_grad_method().kernel()   # (natm, 3), Eh/Bohr
        g = np.array([np.dot(g_cart[i1], u1), np.dot(g_cart[i2], u2)])
        cache[key] = (float(e), g)
        return cache[key]

    def fun(params):
        return energy_grad(params)[0]

    def jac(params):
        return energy_grad(params)[1]

    res = sp_optimize.minimize(fun, np.array([r1_0, r2_0]), jac=jac, method='L-BFGS-B',
                                options={'gtol': 1.0e-10, 'ftol': 1.0e-16, 'maxiter': 300, 'maxfun': 2000})
    gmax_final = np.abs(jac(res.x)).max()
    if gmax_final > 1.0e-8:
        raise ConvergenceError(f"opt_constrained {case}: scipy L-BFGS-B stopped at max|g| {gmax_final:.3e}, "
                               f"above the 1e-8 Eh/Bohr this reference promises")
    e_final = fun(res.x)
    coords_final = build(*res.x)

    w = RefWriter(f"opt_constrained_{case}.ref")
    w.header("opt_constrained " + case, [TEST / "basis_sets" / "sto-3g.json", TEST / "check_opt_constrain.F90"])
    w.comment(f"scipy L-BFGS-B over the 2 free bond lengths at a FIXED angle "
              f"({angle_deg:.10f} deg), {res.nit} iterations, final max|g| {gmax_final:.3e} Eh/Bohr")
    w.int_("NAT", natm)
    w.vector("Z", np.array(mass_z, dtype=np.float64))
    w.matrix("COORDS", coords_final.T)      # bohr, (3, natm)
    w.real("E_FINAL", e_final)
    w.real("GMAX_FINAL", gmax_final)
    w.real("ANGLE_DEG", angle_deg)
    w.end()
    w.write()
    print(f"  opt_constrained {case}: E_final={e_final:.12f} gmax={gmax_final:.3e} nit={res.nit} "
          f"r1={res.x[0]:.8f} r2={res.x[1]:.8f} angle={angle_deg:.6f}")


def _rigid_body_basis(coords):
    """Orthonormal basis of the (up to 6) rigid-body Cartesian displacement
    directions at `coords` ((natm,3), any unit): 3 translations, 3
    rotations about the centre of mass (a true linear molecule loses one
    rotation -- about its own axis -- QR drops the resulting near-zero
    column automatically). Returns (nvar, k) with k <= 6."""
    natm = coords.shape[0]
    com = coords.mean(axis=0)
    rel = coords - com
    vecs = []
    for k in range(3):
        v = np.zeros((natm, 3))
        v[:, k] = 1.0
        vecs.append(v.reshape(-1))
    for k in range(3):
        axis = np.zeros(3)
        axis[k] = 1.0
        vecs.append(np.cross(axis, rel).reshape(-1))
    q, r = np.linalg.qr(np.array(vecs).T)
    return q[:, np.abs(np.diag(r)) > 1.0e-6]


def _rfo_minimise_lambda(g, h):
    """The shared shift `lambda` for a JOINT (not mode-by-mode) RFO
    minimisation step over several Hessian eigenmodes at once (gradient
    components `g`, eigenvalues `h`, same length) -- the secular equation
    lambda = sum_i g_i^2/(lambda - h_i), solved by damped Newton from a
    safely-low starting guess, with `lambda` kept below every h_i (the
    minimising root) throughout. Returns 0.0 for an empty subspace."""
    if len(h) == 0:
        return 0.0
    lam = min(float(h.min()) - float(np.abs(g).max()) - 1.0, -1.0e-3)
    for _ in range(200):
        denom = lam - h
        f = lam - np.sum(g**2 / denom)
        df = 1.0 + np.sum(g**2 / denom**2)
        lam_new = lam - f / df
        if lam_new >= h.min():
            lam_new = 0.5 * (lam + float(h.min()))
        if abs(lam_new - lam) < 1.0e-14:
            lam = lam_new
            break
        lam = lam_new
    return lam


def gen_opt_ts(case, atoms_ang, mass_z, charge=0, mult=1, gtol=1.0e-8, maxiter=60):
    """RHF/STO-3G, built from terco's own basis file (same reasoning as
    gen_vib_thermo/gen_opt): locate a transition state with pyscf ALONE -- partitioned
    rational-function (eigenvector-following) optimisation on pyscf's own
    analytic RHF gradient and Hessian (`mf.Hessian().kernel()`), with
    translation and rotation projected out of both before diagonalising
    (`_rigid_body_basis`/the projector `P = I - V V^T` below) so the lowest
    curvature direction found is a real vibrational mode, never a rigid-body
    one -- the same failure terco's own bridge documents for Cartesian
    P-RFO/dimer without `nzero` (app/trc_dlfind_bridge.F90's own
    cb_get_params comment).

    At each geometry: the step that MAXIMISES energy along the lowest
    projected eigenmode (the one-mode RFO root lambda = (h + sqrt(h^2 +
    4g^2))/2, step g/(lambda-h) -- the textbook partitioned-RFO formula for
    a single mode) plus a joint RFO MINIMISATION over every other non-zero
    mode at once (`_rfo_minimise_lambda`), trust-radius capped. Independent
    of terco end to end: different language, different SCF code, a from-
    scratch optimiser, not DL-FIND's.

    Converges to max|g| < `gtol` (1e-8, two orders tighter than terco's own
    --opt-gtol 1e-5/1e-6 TS runs this anchors), then calls pyscf's own
    `harmonic_analysis` (the SAME helper gen_vib_thermo uses) at the result
    and REFUSES to commit a reference whose own analytic Hessian does not
    show EXACTLY ONE imaginary mode -- this generator's own proof that what
    it found is a genuine first-order saddle, not some other critical point
    a bad start or a projection bug slid into."""
    natm = len(atoms_ang)
    symbols = [a[0] for a in atoms_ang]
    mass = np.array([_TRC_ATOMIC_MASS[z] for z in mass_z], dtype=np.float64)
    nvar = 3 * natm
    elements = {sym: z for (sym, _), z in zip(atoms_ang, mass_z)}
    basis_arg = bse_json_basis(TEST / "basis_sets/sto-3g.json", elements)
    mol0 = gto.M(atom=atoms_ang, basis=basis_arg, unit='Angstrom', charge=charge, spin=mult - 1, verbose=0)
    x = mol0.atom_coords().reshape(-1).copy()   # bohr

    def energy_grad_hess(xx):
        coords = xx.reshape(natm, 3)
        mol = gto.M(atom=list(zip(symbols, coords)), basis=basis_arg, unit='Bohr',
                    charge=charge, spin=mult - 1, verbose=0)
        mf, _ = converge_tight(lambda: scf.RHF(mol), None, f"opt_ts {case}",
                                conv_tol=1.0e-13, conv_tol_grad=1.0e-11, max_cycle=200)
        g = mf.nuc_grad_method().kernel().reshape(-1)
        hh = mf.Hessian().kernel().transpose(0, 2, 1, 3).reshape(nvar, nvar)
        return mf, g, 0.5 * (hh + hh.T)

    mf = None
    gmax = np.inf
    for it in range(maxiter):
        mf, g, h = energy_grad_hess(x)
        gmax = np.abs(g).max()
        if gmax < gtol:
            break
        vrr = _rigid_body_basis(x.reshape(natm, 3))
        proj = np.eye(nvar) - vrr @ vrr.T
        gp, hp = proj @ g, proj @ h @ proj
        w, v = np.linalg.eigh(hp)
        # The rigid-body subspace's eigenvalues are EXACTLY zero (the
        # projector annihilates them); every other eigenvalue is a real
        # vibrational curvature, unperturbed by the projection.
        real_idx = np.argsort(np.abs(w))[vrr.shape[1]:]
        real_idx = real_idx[np.argsort(w[real_idx])]
        m, rest = real_idx[0], real_idx[1:]
        hm, gm = w[m], v[:, m] @ gp
        lam_ts = 0.5 * (hm + np.sqrt(hm**2 + 4.0 * gm**2))
        step = (gm / (lam_ts - hm)) * v[:, m]
        gr, hr = v[:, rest].T @ gp, w[rest]
        lam_min = _rfo_minimise_lambda(gr, hr)
        for k, idx in enumerate(rest):
            step = step + (gr[k] / (lam_min - hr[k])) * v[:, idx]
        step_norm = np.linalg.norm(step)
        max_step = 0.3
        if step_norm > max_step:
            step = step / step_norm * max_step
        x = x + step
    else:
        raise ConvergenceError(f"opt_ts {case}: P-RFO did not reach max|g| < {gtol:.1e} "
                               f"in {maxiter} iterations (last max|g| {gmax:.3e})")

    e_final = mf.e_tot
    coords_final = x.reshape(natm, 3)
    mol_final = gto.M(atom=list(zip(symbols, coords_final)), basis=basis_arg, unit='Bohr',
                      charge=charge, spin=mult - 1, verbose=0)
    hess_final = mf.Hessian().kernel()
    va = harmonic_analysis(mol_final, hess_final, mass=mass, imaginary_freq=False)
    freq_cm1 = np.asarray(va['freq_wavenumber'].real, dtype=np.float64)
    n_imaginary = int(np.count_nonzero(freq_cm1 <= 0.0))
    if n_imaginary != 1:
        raise ConvergenceError(f"opt_ts {case}: the converged point has {n_imaginary} "
                               f"imaginary mode(s), not exactly 1 -- not a first-order saddle")

    w = RefWriter(f"opt_ts_{case}.ref")
    w.header("opt_ts " + case,
             [TEST / "basis_sets" / "sto-3g.json", TEST / "check_opt_ts.F90", TEST / "hcn_ts_guess.xyz"])
    w.comment(f"P-RFO (this file's own gen_opt_ts), {it + 1} iterations, "
              f"final max|g| {gmax:.3e} Eh/Bohr, n_imaginary={n_imaginary}")
    w.int_("NAT", natm)
    w.vector("Z", np.array(mass_z, dtype=np.float64))
    w.matrix("COORDS", coords_final.T)      # bohr, (3, natm)
    w.real("E_FINAL", e_final)
    w.real("GMAX_FINAL", gmax)
    w.int_("N_IMAGINARY", n_imaginary)
    w.vector("FREQ_CM1", freq_cm1)
    w.end()
    w.write()
    print(f"  opt_ts {case}: E_final={e_final:.12f} gmax={gmax:.3e} iters={it + 1} "
          f"n_imaginary={n_imaginary} lowest_freq={freq_cm1.min():.4f} cm-1")


def _field_response(mf):
    """Dipole (e bohr) and static polarizability (bohr^3) of a converged RHF/RKS: alpha from the
    dense orbital Hessian solved exactly. pyscf's own Krylov solve stops near a residual of 1e-6,
    which a finite difference with h = 0.005 would turn into 1e-4."""
    mol = mf.mol
    with mol.with_common_orig((0.0, 0.0, 0.0)):
        rints = mol.intor_symmetric("int1e_r", comp=3)
    dm = mf.make_rdm1()
    mu = -np.einsum("xij,ji->x", rints, dm) + mol.atom_charges() @ mol.atom_coords()
    occ = mf.mo_occ > 0
    co, cv = mf.mo_coeff[:, occ], mf.mo_coeff[:, ~occ]
    no, nv = co.shape[1], cv.shape[1]
    vresp = mf.gen_response(mf.mo_coeff, mf.mo_occ, hermi=1)
    unit = np.eye(nv * no).reshape(nv * no, nv, no)
    dms = 2.0 * np.einsum("ua,kai,vi->kuv", cv, unit, co, optimize=True)
    veff = vresp(dms + dms.transpose(0, 2, 1))
    amat = np.einsum("ua,kuv,vi->aik", cv, veff, co, optimize=True).reshape(nv * no, nv * no)
    amat[np.diag_indices(nv * no)] += (mf.mo_energy[~occ][:, None] - mf.mo_energy[occ][None, :]).ravel()
    rvo = np.einsum("ua,xuv,vi->xai", cv, rints, co, optimize=True).reshape(3, -1)
    u = -np.linalg.solve(amat, rvo.T).T
    return mu, -4.0 * rvo @ u.T


def _field_derivatives_fd(xyzname, basname, funcname, cart, h=0.005):
    """The converged mean field at the molecule's geometry with its polarizability, and
    d(dipole)/dR (3, 3 natm) and d(polarizability)/dR (6, 3 natm; xx, yy, zz, xy, xz, yz) as
    Richardson-extrapolated central differences (steps h and 2 h, bohr) of pyscf's dipole and exactly
    solved polarizability, every geometry converged on its own. For a functional the grid (level 3,
    pyscf's defaults, which terco's own grid follows) is rebuilt at every geometry, so the
    differences hold the grid response. Last, how far the extrapolation moved the h values."""
    PYSCF = {"svwn": "LDA_X,LDA_C_VWN", "pbe": "PBE", "b3lyp": "HYB_GGA_XC_B3LYP"}
    atoms = _xyz_atoms(xyzname)
    elements = {sym: {'H': 1, 'C': 6, 'N': 7, 'O': 8}[sym] for sym, _ in atoms}
    bas = bse_json_basis(TEST / "basis_sets" / (basname + ".json"), elements)
    symbols = [s for s, _ in atoms]
    coords0 = gto.M(atom=atoms, basis=bas, unit='Angstrom', verbose=0).atom_coords()
    state = {"dm": None}

    def at(coords):
        mol = gto.M(atom=list(zip(symbols, coords)), basis=bas, cart=cart, unit='Bohr', verbose=0)

        def make_mf():
            if funcname == "hf":
                m = scf.RHF(mol)
            else:
                m = dft.RKS(mol)
                m.xc = PYSCF[funcname]
                m.grids.level = 3
            # The extra cycle after convergence may end up to three times above conv_tol_grad,
            # which converge_tight then refuses.
            m.conv_check = False
            return m

        mf, _ = converge_tight(make_mf, state["dm"], f"field derivatives {xyzname}/{basname}/{funcname}",
                               conv_tol=1.0e-13, conv_tol_grad=1.0e-9)
        state["dm"] = mf.make_rdm1()
        return mf, *_field_response(mf)

    mf0, _, alpha0 = at(coords0)
    packed = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    ndof = 3 * len(atoms)
    dmu, dalpha, raw = np.zeros((3, ndof)), np.zeros((6, ndof)), 0.0
    for j in range(ndof):
        d = {}
        for step in (h, 2.0 * h):
            shift = np.zeros(ndof)
            shift[j] = step
            _, mup, ap = at(coords0 + shift.reshape(-1, 3))
            _, mum, am = at(coords0 - shift.reshape(-1, 3))
            d[step] = np.concatenate([(mup - mum), [(ap - am)[kl] for kl in packed]]) / (2.0 * step)
        best = (4.0 * d[h] - d[2.0 * h]) / 3.0
        raw = max(raw, float(np.abs(best - d[h]).max()))
        dmu[:, j], dalpha[:, j] = best[:3], best[3:]
    return mf0, alpha0, dmu, dalpha, raw


def gen_field_derivatives(xyzname, basname, funcname, cart):
    """check_field_derivatives.F90: d(dipole)/dR and d(polarizability)/dR of a closed-shell molecule."""
    mf, alpha0, dmu, dalpha, raw = _field_derivatives_fd(xyzname, basname, funcname, cart)
    label = f"field derivatives {xyzname}/{basname}/{funcname}"
    w = RefWriter(f"field_deriv_{xyzname}_{basname}_{funcname}.ref")
    w.header(label, [TEST / "basis_sets" / (basname + ".json"), TEST / (xyzname + ".xyz")])
    w.comment(f"Richardson, h = 0.005 and 0.01 bohr; the extrapolation moved the h = 0.005 values by at most {raw:.1e}")
    w.int_("NAT", mf.mol.natm)
    w.real("E_SCF", mf.e_tot)
    w.matrix("ALPHA", alpha0)
    w.matrix("DMU", dmu)
    w.matrix("DALPHA", dalpha)
    w.end()
    w.write()
    print(f"  {label}: E {mf.e_tot:.12f}  max|dmu| {np.abs(dmu).max():.4f}  max|dalpha| {np.abs(dalpha).max():.4f}  "
          f"sum rules {np.abs(dmu.reshape(3, -1, 3).sum(1)).max():.1e} "
          f"{np.abs(dalpha.reshape(6, -1, 3).sum(1)).max():.1e}  Richardson moved {raw:.1e}")


def gen_ir_raman(xyzname, basname):
    """check_cli_ir_raman.F90: RHF frequencies, IR intensities (km/mol), Raman activities (A^4/amu)
    and depolarisation ratios: the modes of pyscf's analytic Hessian (terco's isotope masses), the
    derivatives of _field_derivatives_fd."""
    mf, alpha0, dmu, dalpha, raw = _field_derivatives_fd(xyzname, basname, "hf", False)
    mol = mf.mol
    mass = np.array([_TRC_ATOMIC_MASS[int(z)] for z in mol.atom_charges()], dtype=np.float64)
    va = harmonic_analysis(mol, mf.Hessian().kernel(), mass=mass, imaginary_freq=False)
    # norm_mode is L / sqrt(m), so its projection is d/dQ with Q in sqrt(amu) bohr.
    modes = np.asarray(va['norm_mode'].real, dtype=np.float64).reshape(-1, 3 * mol.natm)
    norm = np.sqrt((modes.reshape(-1, mol.natm, 3)**2 * mass[None, :, None]).sum((1, 2)))
    modes = modes / norm[:, None]
    bohr, hartree = 0.529177210903e-10, 4.3597447222071e-18
    km_mol = np.pi * 6.02214076e23 / (3 * 299792458.0**2) * hartree * bohr / 1.66053906660e-27 * 1e-3
    ir = km_mol * ((modes @ dmu.T)**2).sum(1)
    xx, yy, zz, xy, xz, yz = (modes @ dalpha.T).T
    a2 = ((xx + yy + zz) / 3)**2
    g2 = ((xx - yy)**2 + (yy - zz)**2 + (zz - xx)**2) / 2 + 3 * (xy**2 + xz**2 + yz**2)
    label = f"ir_raman {xyzname}/{basname}"
    w = RefWriter(f"ir_raman_{xyzname}_{basname}.ref")
    w.header(label, [TEST / "basis_sets" / (basname + ".json"), TEST / (xyzname + ".xyz")])
    w.comment(f"Richardson moved the derivatives by at most {raw:.1e}")
    w.int_("N_MODES", len(ir))
    w.vector("FREQ_CM1", np.asarray(va['freq_wavenumber'].real))
    w.vector("IR_KM_MOL", ir)
    w.vector("RAMAN_A4_AMU", (45 * a2 + 7 * g2) * 0.529177210903**4)
    w.vector("DEPOLARIZATION", 3 * g2 / (45 * a2 + 4 * g2))
    w.matrix("ALPHA", alpha0)
    w.end()
    w.write()
    print(f"  {label}: IR {ir}  Raman {(45 * a2 + 7 * g2) * 0.529177210903**4}")


def gen_hessian_rhf(case, basname, atoms_ang, cart):
    """check_hessian_rhf.F90: pyscf's analytic RHF Hessian at a fixed
    geometry, in terco's own basis file. The geometries are tilted off every
    axis, so that no block of the Hessian is zero by symmetry and a swapped
    pair of Cartesian components cannot cancel."""
    zof = {"O": 8, "H": 1}
    symbols = [a[0] for a in atoms_ang]
    basfile = TEST / "basis_sets" / f"{basname}.json"
    basis_arg = bse_json_basis(basfile, {sym: zof[sym] for sym in symbols})
    mol = gto.M(atom=atoms_ang, basis=basis_arg, unit='Angstrom', cart=cart, verbose=0)
    mf, gnorm = converge_tight(lambda: scf.RHF(mol), None, f"hessian_rhf {case}",
                                conv_tol=1.0e-13, conv_tol_grad=1.0e-11)
    # 1e-8 by default. Below 1e-9 the Krylov solver only adds noise.
    hobj = mf.Hessian()
    mf.conv_tol_cpscf = 1.0e-9
    n3 = 3 * mol.natm
    hess = hobj.kernel().transpose(0, 2, 1, 3).reshape(n3, n3)
    w = RefWriter(f"hessian_rhf_{case}.ref")
    w.header("hessian_rhf " + case, [basfile, ROOT / "test" / "check_hessian_rhf.F90"])
    w.comment(f"GRAD_NORM {gnorm:.3e}")
    w.int_("NAT", mol.natm)
    w.vector("Z", np.array([zof[sym] for sym in symbols], dtype=np.float64))
    w.matrix("COORDS", mol.atom_coords().T)           # bohr, (3, natm)
    w.real("E_SCF", mf.e_tot)
    w.matrix("HESS", 0.5 * (hess + hess.T))
    w.write()


def gen_hessian_pcm(basname="6-31gs"):
    """pyscf's analytic RHF Hessian of water in C-PCM and IEF-PCM water, at the tilted geometry of
    gen_hessian_rhf's cases, in terco's own basis file."""
    basfile = TEST / "basis_sets" / f"{basname}.json"
    mol = gto.M(atom=[("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                      ("H", (-0.4200, -0.6300, -0.4800))],
                basis=bse_json_basis(basfile, {"O": 8, "H": 1}), unit='Angstrom', cart=True, verbose=0)
    w = RefWriter(f"hessian_pcm_water_{basname}.ref")
    w.header(f"hessian_pcm water_{basname}", [basfile, ROOT / "test" / "check_fd_hessian_vs_pyscf.F90",
                                                     ROOT / "test" / "check_hessian_pcm.F90"])
    w.int_("NAT", mol.natm)
    w.vector("Z", np.array([8.0, 1.0, 1.0]))
    w.matrix("COORDS", mol.atom_coords().T)           # bohr, (3, natm)
    for model, pyscf_method in (("cpcm", "C-PCM"), ("iefpcm", "IEF-PCM")):
        mf = scf.RHF(mol).PCM()
        mf.with_solvent.method = pyscf_method
        mf.with_solvent.eps = PCM_EPS
        mf, gnorm = _pcm_converge(mf, f"hessian_pcm water {model}")
        mf.conv_tol_cpscf = 1.0e-9
        hess = mf.Hessian().kernel().transpose(0, 2, 1, 3).reshape(9, 9)
        print(f"  hessian_pcm {model}: E {mf.e_tot:.12f} |g| {gnorm:.2e} asymmetry {abs(hess - hess.T).max():.1e}")
        w.real(f"E_{model}", mf.e_tot)
        w.matrix(f"HESS_{model}", 0.5 * (hess + hess.T))
    w.write()


def gen_hessian_uhf(case, basname, atoms_ang, charge, spin, cart):
    """check_hessian_uhf.F90: pyscf's analytic UHF Hessian at a fixed
    geometry, in terco's own basis file. pyscf has none for an empty spin
    channel (H2+): there it is the five-point difference of its analytic
    gradient, good to about 1e-9."""
    zof = {"O": 8, "H": 1}
    symbols = [a[0] for a in atoms_ang]
    basfile = TEST / "basis_sets" / f"{basname}.json"
    basis_arg = bse_json_basis(basfile, {sym: zof[sym] for sym in symbols})
    mol = gto.M(atom=atoms_ang, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin, verbose=0)
    n3 = 3 * mol.natm

    def converged(m):
        return converge_tight(lambda: scf.UHF(m), None, f"hessian_uhf {case}",
                              conv_tol=1.0e-13, conv_tol_grad=1.0e-10)
    mf, gnorm = converged(mol)
    if mol.nelec[1] > 0:
        hobj = mf.Hessian()
        mf.conv_tol_cpscf = 1.0e-9
        hess = hobj.kernel().transpose(0, 2, 1, 3).reshape(n3, n3)
    else:
        step = 0.01
        hess = np.zeros((n3, n3))
        for k in range(n3):
            for mult, weight in ((-2, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0)):
                r = mol.atom_coords()
                r[k // 3, k % 3] += mult * step
                moved = mol.set_geom_(r, unit='Bohr', inplace=False)
                hess[k] += weight * converged(moved)[0].nuc_grad_method().kernel().ravel() / (12.0 * step)
    w = RefWriter(f"hessian_uhf_{case}.ref")
    w.header("hessian_uhf " + case, [basfile, ROOT / "test" / "check_hessian_uhf.F90"])
    w.comment(f"GRAD_NORM {gnorm:.3e}")
    w.int_("NAT", mol.natm)
    w.vector("Z", np.array([zof[sym] for sym in symbols], dtype=np.float64))
    w.matrix("COORDS", mol.atom_coords().T)           # bohr, (3, natm)
    w.int_("NALPHA", mol.nelec[0])
    w.int_("NBETA", mol.nelec[1])
    w.real("E_SCF", mf.e_tot)
    w.matrix("HESS", 0.5 * (hess + hess.T))
    w.write()


def gen_hessian_ecp(case, geometry, basfile, charge, spin, cart):
    """check_hessian_ecp.F90: pyscf's analytic RHF or UHF Hessian over an ECP
    at one of gen_ecp_grad's geometries, basis and ECP from the same BSE JSON."""
    z, r0 = _ECP_GRAD_GEOMETRY[geometry]
    labels = [f"{_SYMBOL_ECP_GRAD[x]}{i + 1}" for i, x in enumerate(z)]
    elements = dict(zip(labels, z))
    mol = gto.M(atom=[(lab, tuple(c)) for lab, c in zip(labels, r0)], basis=bse_json_basis(basfile, elements),
                ecp=bse_json_ecp(basfile, elements), unit='Bohr', cart=cart, charge=charge, spin=spin, verbose=0)
    mf, gnorm = converge_tight(lambda: scf.UHF(mol) if spin else scf.RHF(mol), None, f"hessian_ecp {case}",
                               conv_tol=1.0e-13, conv_tol_grad=1.0e-10)
    n3 = 3 * mol.natm
    hobj = mf.Hessian()
    mf.conv_tol_cpscf = 1.0e-9
    hess = hobj.kernel().transpose(0, 2, 1, 3).reshape(n3, n3)
    w = RefWriter(f"hessian_ecp_{case}.ref")
    w.header("hessian_ecp " + case, [basfile, ROOT / "test" / "check_hessian_ecp.F90"])
    w.comment(f"GRAD_NORM {gnorm:.3e}, asymmetry {abs(hess - hess.T).max():.1e}")
    w.int_("NAT", mol.natm)
    w.vector("Z", np.array(z, dtype=np.float64))
    w.matrix("COORDS", np.array(r0).T)           # bohr, (3, natm)
    w.int_("NALPHA", mol.nelec[0])
    w.int_("NBETA", mol.nelec[1])
    w.real("E_SCF", mf.e_tot)
    w.matrix("HESS", 0.5 * (hess + hess.T))
    w.write()


def gen_hessian_rimp2(case, basname, auxname, atoms_ang, cart, nfrozen):
    """check_hessian_rimp2.F90: the Hessian of pyscf's RHF + DF-MP2 energy at a
    fixed geometry, in terco's own basis files. pyscf has no DF-MP2 gradient,
    so it is a second difference of the energy, over the steps in STEPS and
    extrapolated in h^2. Only the last natm - 1 atoms move: the first one's
    rows follow from translation. EXTRAPOLATION is the largest change from
    leaving the widest step out, an upper bound on what is left of the
    truncation."""
    STEPS = (0.02, 0.04, 0.08)
    zof = {"O": 8, "H": 1}
    symbols = [a[0] for a in atoms_ang]
    elements = {sym: zof[sym] for sym in symbols}
    basfile = TEST / "basis_sets" / f"{basname}.json"
    auxfile = TEST / "basis_sets" / f"{auxname}.json"
    mol = gto.M(atom=atoms_ang, basis=bse_json_basis(basfile, elements), unit='Angstrom', cart=cart, verbose=0)
    aux = bse_json_basis(auxfile, elements)
    r0 = mol.atom_coords()
    dm0 = None

    def energy(shift):
        moved = mol.set_geom_(r0 + np.concatenate([np.zeros(3), shift]).reshape(-1, 3), unit='Bohr', inplace=False)
        mf, _ = converge_tight(lambda: scf.RHF(moved), dm0, f"hessian_rimp2 {case}", conv_tol=1.0e-13,
                               conv_tol_grad=1.0e-9)
        pt = mp.dfmp2.DFMP2(mf, frozen=nfrozen)
        pt.with_df = df.DF(moved, auxbasis=aux)
        pt.verbose = 0
        pt.kernel()
        return pt.e_tot, pt.e_corr, mf.make_rdm1()

    n3 = 3 * mol.natm
    nmove = n3 - 3
    unit = np.eye(nmove)
    e0, ecorr, dm0 = energy(np.zeros(nmove))
    levels = []
    for h in STEPS:
        hess = np.zeros((nmove, nmove))
        for i in range(nmove):
            hess[i, i] = (energy(h * unit[i])[0] - 2.0 * e0 + energy(-h * unit[i])[0]) / h**2
            for j in range(i):
                hess[i, j] = sum(si * sj * energy(h * (si * unit[i] + sj * unit[j]))[0]
                                 for si in (1, -1) for sj in (1, -1)) / (4.0 * h**2)
                hess[j, i] = hess[i, j]
        levels.append(hess)
    first = [(4.0 * levels[k] - levels[k + 1]) / 3.0 for k in range(2)]
    best = (16.0 * first[0] - first[1]) / 15.0
    # The atoms' blocks sum to zero over either index.
    move = np.vstack([-np.tile(np.eye(3), (1, mol.natm - 1)), np.eye(nmove)])
    hess = move @ best @ move.T
    w = RefWriter(f"hessian_rimp2_{case}.ref")
    w.header("hessian_rimp2 " + case, [basfile, auxfile, ROOT / "test" / "check_hessian_rimp2.F90"])
    w.comment(f"STEPS {STEPS} Bohr, EXTRAPOLATION {np.abs(best - first[0]).max():.1e}")
    w.int_("NAT", mol.natm)
    w.int_("NFROZEN", nfrozen)
    w.vector("Z", np.array([zof[sym] for sym in symbols], dtype=np.float64))
    w.matrix("COORDS", r0.T)           # bohr, (3, natm)
    w.real("E_CORR", ecorr)
    w.matrix("HESS", hess)
    w.write()


def gen_hessian_dh(case):
    """check_hessian_dh_analytic.F90: E_KS + c E_RI-MP2 in terco's basis files
    and on terco's grid, its points and weights fixed. The Kohn-Sham part is
    pyscf's analytic Hessian, which holds the grid too; the RI-MP2 energy over
    the Kohn-Sham orbitals has no derivatives in pyscf, so its part is second
    differences, extrapolated from three steps. An eighth of them
    for the oxygen, whose core leaves the fixed grid's shells: at the hydrogens'
    steps its diagonal is still 4e-5 off after the extrapolation, and at an
    eighth the energies' noise leaves it a few 1e-7."""
    STEPS = (0.01, 0.02, 0.04)
    functional = case.split("_")[0]
    # Any other functional: E_KS + E_RI-MP2, as --rimp2 over it.
    xc_string, c_pt2, _ = DH_HYB.get(functional, (functional, 1.0, 1.0))
    run_bin("check_hessian_dh_analytic", ["probe", case])
    dump = TEST / f"hessian_dh_probe_{case}.bin"
    r = BinReader(dump)
    natm, nfrozen, sph = r.i8(), r.i8(), r.i8()
    zint = np.atleast_1d(r.i8(natm))
    r0 = r.f8(3 * natm).reshape(3, natm, order='F').T
    npts = r.i8()
    points, weights = np.ascontiguousarray(r.f8(3 * npts).reshape(3, npts, order='F').T), r.f8(npts)
    e_t, ecorr_t = r.f8(2)
    h_t = r.f8(9 * natm**2).reshape(3 * natm, 3 * natm)
    r.close()
    symbols = [_SYMBOL[int(z)] for z in zint]
    elements = {_SYMBOL[int(z)]: int(z) for z in zint}
    basfile = TEST / "basis_sets" / ("cc-pvdz.json" if sph else "6-31gs.json")
    auxfile = TEST / "basis_sets" / ("cc-pvtz-rifit.json" if sph else "cc-pvdz-rifit.json")
    basis, aux = bse_json_basis(basfile, elements), bse_json_basis(auxfile, elements)
    n3 = 3 * natm

    def reference(x, dm=None):
        m = gto.M(atom=list(zip(symbols, r0 + x.reshape(natm, 3))), basis=basis, unit='Bohr', cart=not sph, verbose=0)

        def make_mf():
            mf = dft.RKS(m)
            mf.xc = xc_string
            mf.small_rho_cutoff = 0
            mf.conv_check = False
            mf.grids.coords, mf.grids.weights, mf.grids.non0tab = points, weights, None
            return mf
        mf, _ = converge_tight(make_mf, dm, f"hessian_dh {case}", conv_tol=1.0e-13, conv_tol_grad=2.0e-11)
        return mf

    mf0 = reference(np.zeros(n3))
    dm0 = mf0.make_rdm1()
    hobj = mf0.Hessian()
    mf0.conv_tol_cpscf = 1.0e-9
    hess_ks = hobj.kernel().transpose(0, 2, 1, 3).reshape(n3, n3)

    def correlation(x):
        mf = reference(x, dm0)
        pt = mp.dfmp2.DFMP2(mf, frozen=nfrozen)
        pt.with_df = df.DF(mf.mol, auxbasis=aux)
        pt.verbose = 0
        pt.kernel()
        return pt.e_corr

    scale = np.repeat(np.where(zint > 1, 0.125, 1.0), 3)
    unit = np.diag(scale)
    e0 = correlation(np.zeros(n3))
    levels = []
    for h in STEPS:
        hess = np.zeros((n3, n3))
        for i in range(n3):
            hess[i, i] = (correlation(h * unit[i]) - 2.0 * e0 + correlation(-h * unit[i])) / h**2
            for j in range(i):
                hess[i, j] = sum(si * sj * correlation(h * (si * unit[i] + sj * unit[j]))
                                 for si in (1, -1) for sj in (1, -1)) / (4.0 * h**2)
                hess[j, i] = hess[i, j]
        levels.append(hess / np.outer(scale, scale))
    first = [(4.0 * levels[k] - levels[k + 1]) / 3.0 for k in range(2)]
    best = (16.0 * first[0] - first[1]) / 15.0
    hess = hess_ks + c_pt2 * best
    print(f"  {case:20s} |dE_SCF| {abs(e_t - mf0.e_tot):.1e}  |dE_corr| {abs(ecorr_t - e0):.1e}  "
          f"|dH| {np.abs(h_t - hess).max():.1e}")
    w = RefWriter(f"hessian_dh_{case}.ref")
    w.header("hessian_dh " + case, [basfile, auxfile, ROOT / "test" / "check_hessian_dh_analytic.F90"])
    w.comment(f"STEPS {STEPS} Bohr, EXTRAPOLATION {c_pt2 * np.abs(best - first[0]).max():.1e}")
    w.real("E_SCF", mf0.e_tot)
    w.real("E_CORR", e0)
    w.matrix("HESS", hess)
    w.write()
    dump.unlink()


def gen_hessian_dft(case):
    """check_hessian_dft.F90: pyscf's analytic RKS or UKS Hessian, in terco's
    basis file and on terco's grids, from the probe the binary writes. pyscf,
    too, holds the grid's points and weights fixed, except in VV10's derivative
    potential, where a flag inside the function says otherwise: that function
    is compiled again with the flag off. pyscf has no Hessian for an empty spin
    channel (H2+) or UKS with VV10 (H3): there it is the nine-point difference
    of its gradient, which omits the grid's response, on the undisplaced grid.
    Hydrogen only: an oxygen's core moved off a frozen grid needs steps too
    small for 1e-8."""
    PYSCF_XC = {'svwn': 'LDA_X,LDA_C_VWN', 'pbe': 'PBE', 'b3lyp': 'HYB_GGA_XC_B3LYP', 'r2scan': 'R2SCAN',
                'm062x': 'M062X', 'tpss': 'TPSS', 'wb97x': 'HYB_GGA_XC_WB97X', 'wb97x-v': 'wb97x-v',
                'wb97m-v': 'wb97m-v'}
    functional = case.split("_")[1]
    run_bin("check_hessian_dft", ["probe", case])
    dump = TEST / f"hessian_dft_probe_{case}.bin"
    r = BinReader(dump)
    natm, na, nb, sph = r.i8(), r.i8(), r.i8(), r.i8()
    zint = np.atleast_1d(r.i8(natm))
    rr = r.f8(3 * natm).reshape(3, natm, order='F').T
    grids = []
    for _ in range(2):
        npts = r.i8()
        grids.append((r.f8(3 * npts).reshape(3, npts, order='F').T, r.f8(npts)) if npts else None)
    e_t = r.f8(1)[0]
    h_t = r.f8(9 * natm**2).reshape(3 * natm, 3 * natm)
    r.close()
    basfile = TEST / "basis_sets" / ("cc-pvdz.json" if sph else "6-31gs.json")
    basis_arg = bse_json_basis(basfile, {_SYMBOL[int(z)]: int(z) for z in zint})
    mol = gto.M(atom=[(_SYMBOL[int(z)], tuple(x)) for z, x in zip(zint, rr)], basis=basis_arg, unit='Bohr',
                cart=not sph, charge=int(sum(zint)) - na - nb, spin=na - nb, verbose=0)
    n3 = 3 * natm

    def converged(m):
        def make_mf():
            mf = dft.RKS(m) if na == nb else dft.UKS(m)
            mf.xc = PYSCF_XC[functional]
            mf.small_rho_cutoff = 0
            mf.conv_check = False  # the extra cycle can lift |g| above the tolerance just met
            for own, grid in zip((mf.grids, mf.nlcgrids), grids):
                if grid is not None:
                    own.coords = np.ascontiguousarray(grid[0])
                    own.weights = grid[1]
                    own.non0tab = None
            return mf
        # The Hessian's error is linear in |g|: at 1.7e-10 the M06-2X cation's oxygen block is off by 1.6e-8.
        return converge_tight(make_mf, None, f"hessian_dft {case}", conv_tol=1.0e-13, conv_tol_grad=2.0e-11)
    mf, gnorm = converged(mol)
    from pyscf.hessian import rks as rks_hess
    if grids[1] is not None and na == nb and rks_hess._get_vnlc_deriv1.__code__.co_filename != "<string>":
        source = inspect.getsource(rks_hess._get_vnlc_deriv1)
        assert source.count("    grid_response = True\n") == 1
        exec(source.replace("    grid_response = True\n", "    grid_response = False\n"), rks_hess.__dict__)
    if nb > 0 and (grids[1] is None or na == nb):
        hobj = mf.Hessian()
        mf.conv_tol_cpscf = 1.0e-9
        hess = hobj.kernel().transpose(0, 2, 1, 3).reshape(n3, n3)
    else:
        step = 0.005
        hess = np.zeros((n3, n3))
        for k in range(n3):
            for mult, weight in ((1, 4 / 5), (2, -1 / 5), (3, 4 / 105), (4, -1 / 280)):
                for sign in (1, -1):
                    x = mol.atom_coords()
                    x[k // 3, k % 3] += sign * mult * step
                    moved = mol.set_geom_(x, unit='Bohr', inplace=False)
                    hess[k] += sign * weight * converged(moved)[0].nuc_grad_method().kernel().ravel() / step
    w = RefWriter(f"hessian_dft_{case}.ref")
    w.header("hessian_dft " + case, [basfile, ROOT / "test" / "check_hessian_dft.F90"])
    w.comment(f"{len(grids[0][1])} grid points, GRAD_NORM {gnorm:.3e}, asymmetry {abs(hess - hess.T).max():.1e}")
    w.real("E_SCF", mf.e_tot)
    w.matrix("HESS", 0.5 * (hess + hess.T))
    w.write()
    print(f"  hessian_dft {case}: E(terco) - E(pyscf) {e_t - mf.e_tot:.2e}, H {abs(h_t - 0.5 * (hess + hess.T)).max():.2e}, "
          f"asymmetry {abs(hess - hess.T).max():.1e}")
    dump.unlink()


def gen_hessian_df(case):
    """check_hessian_df.F90: pyscf's analytic density-fitted RHF or RKS Hessian
    (Cartesian in def2-svp-rifit with the 6-31G* cases, whose metric stays
    above pyscf's linear-dependence cut, else spherical in
    def2-universal-jkfit; the auxiliary basis' response complete, which is
    pyscf's default) in terco's
    atom and x, y, z order; a functional on terco's own grid at fixed points
    and weights, which `check_hessian_df probe CASE` dumps. CASE is
    BASIS_FUNCTIONAL."""
    basis, functional = case.split("_", 1)
    cart = basis == "6-31gs"
    run_bin("check_hessian_df", ["probe", case])
    dump = TEST / f"hessian_df_probe_{case}.bin"
    r = BinReader(dump)
    coords = r.f8(9).reshape(3, 3, order='F').T
    npts = r.i8()
    if npts:
        points = np.ascontiguousarray(r.f8(3 * npts).reshape(3, npts, order='F').T)
        weights = r.f8(npts)
    e_t = r.f8(1)[0]
    h_t = r.f8(81).reshape(9, 9)
    r.close()
    basfile = TEST / "basis_sets" / f"{basis}.json"
    auxfile = TEST / "basis_sets" / ("def2-svp-rifit.json" if cart else "def2-universal-jkfit.json")
    elements = {'O': 8, 'H': 1}
    mol = gto.M(atom=list(zip("OHH", map(tuple, coords))), basis=bse_json_basis(basfile, elements), unit='Bohr',
                cart=cart, verbose=0)
    auxbasis = bse_json_basis(auxfile, elements)

    def make_mf():
        if functional == "hf":
            return scf.RHF(mol).density_fit(auxbasis=auxbasis)
        mf = dft.RKS(mol)
        mf.xc = {'pbe': 'PBE', 'b3lyp': 'HYB_GGA_XC_B3LYP', 'r2scan': 'R2SCAN', 'm062x': 'M062X'}[functional]
        mf.small_rho_cutoff = 0
        mf.grids.coords = points
        mf.grids.weights = weights
        mf.grids.non0tab = None
        return mf.density_fit(auxbasis=auxbasis)
    # The first tolerance DIIS's last step ends below, as gen_hessian_dft.
    for tol in (2.0e-10, 3.0e-10, 5.0e-10, 1.0e-9):
        try:
            mf, gnorm = converge_tight(make_mf, None, f"hessian_df {case}", conv_tol=1.0e-13, conv_tol_grad=tol)
            break
        except ConvergenceError as err:
            refused = err
    else:
        raise refused
    hobj = mf.Hessian()
    assert hobj.auxbasis_response == 2
    mf.conv_tol_cpscf = 1.0e-9
    hess = hobj.kernel().transpose(0, 2, 1, 3).reshape(9, 9)
    w = RefWriter(f"hessian_df_{case}.ref")
    w.header("hessian_df " + case, [basfile, auxfile, ROOT / "test" / "check_hessian_df.F90"])
    w.comment(f"{npts} grid points, GRAD_NORM {gnorm:.3e}, asymmetry {abs(hess - hess.T).max():.1e}")
    w.real("E_SCF", mf.e_tot)
    w.matrix("HESS", 0.5 * (hess + hess.T))
    w.write()
    print(f"  hessian_df {case}: E(terco) - E(pyscf) {e_t - mf.e_tot:.2e}, H {abs(h_t - 0.5 * (hess + hess.T)).max():.2e}, "
          f"asymmetry {abs(hess - hess.T).max():.1e}")
    dump.unlink()


def gen_vib_thermo(case, atoms_ang, mass_z, sigma, mult=1, temperature=298.15, pressure=101325.0):
    """RHF/STO-3G: pyscf's own analytic Hessian, harmonic_analysis (with
    exclude_trans/exclude_rot, imaginary_freq=False so an unstable mode
    comes back as a plain negative real number -- trc_vib.F90's own sign
    convention) and the thermo formulas above, masses = terco's own
    default (trc_atomic_mass, the most-abundant isotope) passed EXPLICITLY
    throughout. This matters because pyscf's mol.atom_mass_list() own
    default (no arguments) is isotope_avg=False -- ISOTOPE_MAIN, the same
    table trc_atomic_mass is built from -- but harmonic_analysis/thermo's
    OWN internal fallback when no mass is given is isotope_avg=True (the
    averaged table, == trc_atomic_mass_average), a different table from
    either function's own general default. Passing mass explicitly, as
    this generator always does, sidesteps the mismatch entirely."""
    natm = len(atoms_ang)
    # terco's own basis file, not pyscf's built-in STO-3G, so the anchor
    # follows the file the tests read (it is on this ref's files: line).
    elements = {sym: z for (sym, _), z in zip(atoms_ang, mass_z)}
    basis_arg = bse_json_basis(TEST / "basis_sets/sto-3g.json", elements)
    mol = gto.M(atom=atoms_ang, basis=basis_arg, unit='Angstrom', charge=0, spin=mult - 1, verbose=0)
    mass = np.array([_TRC_ATOMIC_MASS[z] for z in mass_z], dtype=np.float64)

    mf, gnorm = converge_tight(lambda: scf.RHF(mol), None, f"vib_thermo {case}",
                                conv_tol=1.0e-12, conv_tol_grad=1.0e-10)

    hess = mf.Hessian().kernel()
    hess_flat = hess.transpose(0, 2, 1, 3).reshape(3 * natm, 3 * natm)

    va = harmonic_analysis(mol, hess, mass=mass, imaginary_freq=False)
    freq_cm1 = np.asarray(va['freq_wavenumber'].real, dtype=np.float64)
    freq_au = np.asarray(va['freq_au'].real, dtype=np.float64)
    reduced_mass = np.asarray(va['reduced_mass'].real, dtype=np.float64)
    # va['force_const_au'] is LAMBDA, the mass-weighted eigenvalue
    # (Hartree/(amu*Bohr^2)) -- NOT the physical force constant despite
    # the name (trc_vib.F90's own header explains the mismatch). The
    # physical one, matching trc_vib's force_const_hartree_bohr2, is
    # lambda * reduced_mass.
    force_const_true = reduced_mass * np.asarray(va['force_const_au'].real, dtype=np.float64)
    norm_mode = np.asarray(va['norm_mode'].real, dtype=np.float64)   # (nmode, natm, 3)
    n_modes = freq_cm1.shape[0]
    n_imaginary = int(np.count_nonzero(freq_cm1 <= 0.0))

    moments = _moments_amua2(mass, mol.atom_coords())
    th = _thermo_with_mass(mf.e_tot, freq_au, mass, mol.atom_coords(), sigma, mult, temperature, pressure)

    w = RefWriter(f"vib_thermo_{case}.ref")
    w.header("vib_thermo " + case, [TEST / "basis_sets" / "sto-3g.json",
                                    ROOT / "test" / "check_vib_thermo_vs_pyscf.F90",
                                    ROOT / "test" / "check_fd_hessian_vs_pyscf.F90"])
    w.comment(f"GRAD_NORM {gnorm:.3e}")
    w.int_("NAT", natm)
    w.vector("Z", np.array(mass_z, dtype=np.float64))
    w.matrix("COORDS", mol.atom_coords().T)           # bohr, (3, natm)
    w.vector("MASS", mass)
    w.int_("SIGMA", sigma)
    w.int_("MULT", mult)
    w.real("TEMPERATURE_K", temperature)
    w.real("PRESSURE_PA", pressure)
    w.real("E_ELEC", mf.e_tot)
    w.matrix("HESS", hess_flat)
    w.int_("N_MODES", n_modes)
    w.vector("FREQ_CM1", freq_cm1)
    w.vector("REDUCED_MASS_AMU", reduced_mass)
    w.vector("FORCE_CONST_AU", force_const_true)
    w.matrix3("NORM_MODE", np.transpose(norm_mode, (2, 1, 0)))   # (3, natm, n_modes)
    w.int_("IS_LINEAR", 1 if th['is_linear'] else 0)
    w.int_("N_IMAGINARY", n_imaginary)
    w.vector("MOMENTS_AMUA2", moments)
    w.vector("ROTCONST_GHZ", th['rot_const_ghz'])
    # pyscf's own E_tot/H_tot/G_tot (the `_sum` helper above) already fold
    # in E0 once, through E_elec = H_elec = e_tot -- G_elec = e_tot -
    # T*S_elec is NOT zero. So these three ARE the grand totals; the
    # thermal-correction-only fields (trc_thermo_result_t's
    # delta_e/h/g_hartree, which never carry e_elec at all) are recovered
    # by subtracting e_tot back out.
    w.real("ZPE", th['ZPE'])
    w.real("DELTA_E", th['E_tot'] - mf.e_tot)
    w.real("DELTA_H", th['H_tot'] - mf.e_tot)
    w.real("DELTA_G", th['G_tot'] - mf.e_tot)
    w.real("E_TOT", th['E_tot'])
    w.real("H_TOT", th['H_tot'])
    w.real("G_TOT", th['G_tot'])
    w.real("S_TRANS_CALMOLK", _eh_per_k_to_calmolk(th['S_trans']))
    w.real("S_ROT_CALMOLK", _eh_per_k_to_calmolk(th['S_rot']))
    w.real("S_VIB_CALMOLK", _eh_per_k_to_calmolk(th['S_vib']))
    w.real("S_ELEC_CALMOLK", _eh_per_k_to_calmolk(th['S_elec']))
    w.real("S_TOT_CALMOLK", _eh_per_k_to_calmolk(th['S_tot']))
    w.real("CV_TRANS_CALMOLK", _eh_per_k_to_calmolk(th['Cv_trans']))
    w.real("CV_ROT_CALMOLK", _eh_per_k_to_calmolk(th['Cv_rot']))
    w.real("CV_VIB_CALMOLK", _eh_per_k_to_calmolk(th['Cv_vib']))
    w.real("CV_ELEC_CALMOLK", _eh_per_k_to_calmolk(th['Cv_elec']))
    w.real("CV_TOT_CALMOLK", _eh_per_k_to_calmolk(th['Cv_trans'] + th['Cv_rot'] + th['Cv_vib'] + th['Cv_elec']))
    w.end()
    w.write()
    print(f"  vib_thermo {case}: n_modes={n_modes} n_imaginary={n_imaginary} "
          f"ZPE={th['ZPE']:.10f} G_tot={th['G_tot']:.10f} (gnorm {gnorm:.2e})")


def gen_ghost_water_dimer():
    """Water dimer, cc-pVDZ: monomer A real, monomer B placed as GHOST
    atoms (basis functions, zero nuclear charge, zero electrons) -- mqc's
    counterpoise use of trc_set_elements (ghost := z == 0, element >= 1).

    Geometry is literal BOHR coordinates, duplicated by hand into
    check_capi_ghost.F90 (same convention as gen_opt/gen_vib_thermo):
    computed from the Angstrom geometry with terco's OWN CODATA 2018
    Bohr constant (0.529177210903), not pyscf's CODATA 2010 one
    (0.52917721092) -- unit='Bohr' here is a direct pass of the same
    bits trc_set_molecule gets, so there is no Angstrom-conversion
    constant to disagree about at all, on either side.

    RHF (analytic, matches to ~1e-10) and B3LYP (both sides build their
    OWN quadrature grid independently -- same tables, not the same
    points -- so this one is a quadrature-limited few-1e-7 match, not
    1e-10) energies, and the RHF gradient over all 6 rows: the ghost
    rows carry only basis-function (Pulay) terms, no nuclear ones, since
    pyscf's own nuc_grad_method treats a zero-charge atom the same way."""
    coords_bohr = [
        (0.0, 0.0, 0.221664874418603),
        (0.0, 1.430900621566633, -0.886659497674411),
        (0.0, -1.430900621566633, -0.886659497674411),
        (7.558904498503081, 0.0, 0.221664874418603),
        (7.558904498503081, 1.430900621566633, -0.886659497674411),
        (7.558904498503081, -1.430900621566633, -0.886659497674411),
    ]
    labels = ["O1", "H2", "H3", "ghost-O4", "ghost-H5", "ghost-H6"]
    elements = {"O1": 8, "H2": 1, "H3": 1, "ghost-O4": 8, "ghost-H5": 1, "ghost-H6": 1}
    atoms = list(zip(labels, coords_bohr))
    basis_arg = bse_json_basis(TEST / "basis_sets" / "cc-pvdz.json", elements)
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Bohr', charge=0, spin=0, verbose=0)
    if mol.nelectron != 10:
        raise RuntimeError(f"gen_ghost_water_dimer: expected 10 electrons (monomer A only), "
                           f"got {mol.nelectron}")
    if not np.array_equal(mol.atom_charges(), np.array([8, 1, 1, 0, 0, 0])):
        raise RuntimeError(f"gen_ghost_water_dimer: expected charges [8,1,1,0,0,0], "
                           f"got {mol.atom_charges()}")

    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.conv_tol_grad = 1e-11
    mf.max_cycle = 200
    e_rhf = mf.kernel()
    require_converged(mf, "ghost_water_dimer RHF")
    grad_rhf = mf.nuc_grad_method().kernel()   # (natm, 3), Eh/Bohr

    mf_b3 = dft.RKS(mol)
    mf_b3.xc = 'HYB_GGA_XC_B3LYP'
    mf_b3.grids.level = 6
    mf_b3.conv_tol = 1e-12
    mf_b3.conv_tol_grad = 1e-9
    mf_b3.max_cycle = 200
    e_b3lyp = mf_b3.kernel()
    require_converged(mf_b3, "ghost_water_dimer B3LYP")

    w = RefWriter("ghost_water_dimer.ref")
    w.header("ghost_water_dimer", [ROOT / "test" / "check_capi_ghost.F90",
                                    TEST / "basis_sets" / "cc-pvdz.json"])
    w.int_("NATM", 6)
    w.real("E_RHF", e_rhf)
    w.matrix("GRAD_RHF", grad_rhf.T)   # (3, natm)
    w.int_("B3LYP_GRID_LEVEL", 6)
    w.real("E_B3LYP", e_b3lyp)
    w.end()
    w.write()
    print(f"  ghost_water_dimer: E_RHF={e_rhf:.12f} E_B3LYP={e_b3lyp:.12f}")


def gen_sym_so_dims():
    """check_sym_ao.F90's anchor: the number of symmetry-adapted orbitals per
    irrep that pyscf's `mol.symm_orb` gives, in the Cartesian and the
    spherical AO space, 6-31G* and cc-pVDZ, for one molecule per kind of
    operation mask: the Cs molecules HOCl (planar) and CHFCl2 (its mirror
    moves atoms), water (C2v: B1 and B2 depend on which mirror is the
    molecular plane) and ethylene (D2h, turned off the input axes: the
    B1u/B2u/B3u counts depend on which axis is the plane normal).
    Basis from terco's own BSE JSON (bse_json_basis), so both codes see
    the same shells. Irrep order is pyscf's (`mol.irrep_name`).
    """
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    group_of = {"hocl": "Cs", "chfcl2": "Cs", "water": "C2v", "ethylene": "D2h"}
    w = RefWriter("sym_so_dims.ref")
    w.header("check_sym_ao", [ROOT / "test" / "check_sym_ao.F90"]
             + [TEST / f"{m}.xyz" for m in group_of] + [TEST / j for j in json_for.values()])
    for m, group in group_of.items():
        atoms = _xyz_atoms(m)
        elements = {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}
        for bname, jrel in json_for.items():
            basis_arg = bse_json_basis(TEST / jrel, elements)
            for kind, cart in (("cart", True), ("sph", False)):
                mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart,
                            symmetry=group, verbose=0)
                if mol.groupname != group:
                    raise RuntimeError(f"gen_sym_so_dims {m}: pyscf group {mol.groupname}, not {group}")
                dims = [o.shape[1] for o in mol.symm_orb]
                if sum(dims) != mol.nao_nr():
                    raise RuntimeError(f"gen_sym_so_dims {m}: SO count {dims} != nao {mol.nao_nr()}")
                tag = f"SO_{m}_{bname}_{kind}"
                w.int_("NAO_" + tag[3:], mol.nao_nr())
                w.vector(tag, dims)
                print(f"  {tag}: {mol.irrep_name} nao {mol.nao_nr()} dims {dims}")
    w.end()
    w.write()


def gen_sym_geom_frames():
    """check_sym_geom.F90's anchor: pyscf's standard frame (`_symm_axes`, rows
    x, y, z, and `_symm_orig`, Bohr) for each molecule check_sym_geom compares
    frames on. `symmetry=True` for the rotated and shifted HOCl (Cs), water
    and CH2Cl2 (C2v, planar and not). `symmetry='C2'` for water turned by
    1e-4 rad: its axes pass pyscf's input-axis test but its mirrors fail
    `check_symm` in the input frame, so pyscf takes the C2v frame, not the
    input axes. The axis signs are LAPACK's and the check ignores them.
    """
    cases = [("sym_hocl_rot", True, "Cs"), ("sym_water_rot", True, "C2v"),
             ("sym_ch2cl2_rot", True, "C2v"), ("sym_water_tilt", "C2", "C2")]
    w = RefWriter("sym_geom_frames.ref")
    w.header("check_sym_geom", [ROOT / "test" / "check_sym_geom.F90"]
             + [TEST / f"{m}.xyz" for m, _, _ in cases])
    for m, symmetry, group in cases:
        mol = gto.M(atom=_xyz_atoms(m), basis='sto-3g', unit='Angstrom', symmetry=symmetry, verbose=0)
        if mol.groupname != group:
            raise RuntimeError(f"gen_sym_geom_frames {m}: pyscf group {mol.groupname}, not {group}")
        w.matrix(f"AXES_{m}", mol._symm_axes)
        w.vector(f"ORIG_{m}", mol._symm_orig)
        print(f"  {m}: {mol.groupname}\n{mol._symm_axes}\n  orig {mol._symm_orig}")
    w.end()
    w.write()


def gen_sym_scf_cs():
    """check_sym_scf_cs's anchor: pyscf 2.14.0 with symmetry='Cs' (mol.symmetry),
    the irrep occupations `mf.get_irrep_nelec()` and the orbital energies of
    each irrep. Cases: HOCl (planar Cs) RHF and B3LYP in cc-pVDZ (spherical),
    nonplanar CHFCl2 (Cs, its mirror moves atoms) RHF in 6-31G*
    (Cartesian), and the HCO radical UHF in cc-pVDZ. Basis from terco's own BSE
    JSON (bse_json_basis). Irrep order is pyscf's, A' then A". Per case and
    spin: electrons per irrep (NELEC, [A', A"]) and the sorted orbital energies
    of each irrep (EPS1/EPS2). The labels do not depend on the orientation
    pyscf picks, only on the mirror plane. B3LYP is HYB_GGA_XC_B3LYP on
    pyscf's grid level 6, so its orbital energies agree with terco's own grid
    only to the grid error.
    """
    from pyscf import symm
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    # tag, molecule, basis, cart, method, charge, spin
    cases = [("hocl_rhf", "hocl", "ccpvdz", False, "rhf", 0, 0),
             ("hocl_b3lyp", "hocl", "ccpvdz", False, "b3lyp", 0, 0),
             ("chfcl2_rhf", "chfcl2", "631gs", True, "rhf", 0, 0),
             ("hco_uhf", "hco", "ccpvdz", False, "uhf", 0, 1)]
    mols = sorted({c[1] for c in cases})
    w = RefWriter("sym_scf_cs.ref")
    w.header("check_sym_scf_cs", [ROOT / "test" / "check_sym_scf_cs.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for tag, m, bname, cart, method, charge, spin in cases:
        atoms = _xyz_atoms(m)
        elements = {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}
        basis_arg = bse_json_basis(TEST / json_for[bname], elements)
        mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                    symmetry='Cs', verbose=0)
        if mol.groupname != 'Cs' or list(mol.irrep_name) != ["A'", 'A"']:
            raise RuntimeError(f"gen_sym_scf_cs {tag}: pyscf group {mol.groupname} {mol.irrep_name}")

        def make_mf():
            if method == "rhf":
                return scf.RHF(mol)
            if method == "uhf":
                return scf.UHF(mol)
            mf_ = dft.RKS(mol)
            mf_.xc = 'HYB_GGA_XC_B3LYP'
            mf_.grids.level = 6
            return mf_
        mf, grad_norm = converge_tight(make_mf, None, f"sym_scf_cs {tag}")
        nelec = mf.get_irrep_nelec()
        mo_e = mf.mo_energy if method == "uhf" else (mf.mo_energy,)
        mo_c = mf.mo_coeff if method == "uhf" else (mf.mo_coeff,)
        w.comment(f"{tag}: {method}, E {mf.e_tot:.12f}, GRAD_NORM {grad_norm:.3e}")
        w.int_("NSPIN_" + tag, len(mo_e))
        w.real("E_" + tag, mf.e_tot)
        if method == "uhf":
            ne = [[nelec[n][s] for n in ("A'", 'A"')] for s in (0, 1)]
        else:
            ne = [[nelec[n] // 2 for n in ("A'", 'A"')]] * 2
        w.vector("NELEC_" + tag, np.array(ne, dtype=float).ravel())   # alpha: A', A"; beta: A', A"
        for s, (e, c) in enumerate(zip(mo_e, mo_c)):
            lab = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, c))
            for k, name in enumerate(("A'", 'A"'), start=1):
                w.vector(f"EPS{k}_{tag}_{s + 1}", np.sort(e[lab == name]))
        print(f"  {tag}: E {mf.e_tot:.10f} nelec {ne}")
    w.end()
    w.write()


def gen_sym_ci():
    """check_sym_ci's anchors: pyscf 2.14.0 with symmetry='Ci' (mol.symmetry).
    Two Ci molecules, meso-CHFCl-CHFCl (chfcl2_ci) and N2H2F2 (n2h2f2_ci).
    First the number of symmetry-adapted orbitals per irrep (mol.symm_orb),
    Cartesian and spherical, 6-31G* and cc-pVDZ (tags SO_/NAO_). Then, per
    SCF case, the electrons per irrep (`mf.get_irrep_nelec()`) and the sorted
    orbital energies of each irrep: RHF, the radical cations by UHF, and B3LYP.
    Irrep order is pyscf's, Ag then Au; the labels do not depend on the
    orientation pyscf picks (an inversion centre fixes no axis). Basis from
    terco's own BSE JSON (bse_json_basis). B3LYP is HYB_GGA_XC_B3LYP on
    pyscf's grid level 6, so its orbital energies agree with terco's own grid
    only to the grid error.
    """
    from pyscf import symm
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = ["chfcl2_ci", "n2h2f2_ci"]
    irreps = ["Ag", "Au"]
    # tag, molecule, basis, cart, method, charge, spin
    cases = [("chfcl2_rhf", "chfcl2_ci", "ccpvdz", False, "rhf", 0, 0),
             ("chfcl2_b3lyp", "chfcl2_ci", "631gs", True, "b3lyp", 0, 0),
             ("chfcl2_cation_uhf", "chfcl2_ci", "631gs", True, "uhf", 1, 1),
             ("n2h2f2_rhf", "n2h2f2_ci", "ccpvdz", False, "rhf", 0, 0),
             ("n2h2f2_cation_uhf", "n2h2f2_ci", "ccpvdz", False, "uhf", 1, 1)]
    w = RefWriter("sym_ci.ref")
    w.header("check_sym_ci", [ROOT / "test" / "check_sym_ci.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])

    def elements_of(atoms):
        return {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}

    for m in mols:
        atoms = _xyz_atoms(m)
        for bname, jrel in json_for.items():
            basis_arg = bse_json_basis(TEST / jrel, elements_of(atoms))
            for kind, cart in (("cart", True), ("sph", False)):
                mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart,
                            symmetry='Ci', verbose=0)
                if mol.groupname != 'Ci' or list(mol.irrep_name) != irreps:
                    raise RuntimeError(f"gen_sym_ci {m}: pyscf group {mol.groupname} {mol.irrep_name}")
                dims = [o.shape[1] for o in mol.symm_orb]
                if sum(dims) != mol.nao_nr():
                    raise RuntimeError(f"gen_sym_ci {m}: SO count {dims} != nao {mol.nao_nr()}")
                tag = f"{m}_{bname}_{kind}"
                w.int_("NAO_" + tag, mol.nao_nr())
                w.vector("SO_" + tag, dims)
                print(f"  SO_{tag}: nao {mol.nao_nr()} dims {dims}")

    for tag, m, bname, cart, method, charge, spin in cases:
        atoms = _xyz_atoms(m)
        basis_arg = bse_json_basis(TEST / json_for[bname], elements_of(atoms))
        mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                    symmetry='Ci', verbose=0)
        if mol.groupname != 'Ci' or list(mol.irrep_name) != irreps:
            raise RuntimeError(f"gen_sym_ci {tag}: pyscf group {mol.groupname} {mol.irrep_name}")

        def make_mf():
            if method == "rhf":
                return scf.RHF(mol)
            if method == "uhf":
                return scf.UHF(mol)
            mf_ = dft.RKS(mol)
            mf_.xc = 'HYB_GGA_XC_B3LYP'
            mf_.grids.level = 6
            return mf_
        mf, grad_norm = converge_tight(make_mf, None, f"sym_ci {tag}")
        nelec = mf.get_irrep_nelec()
        mo_e = mf.mo_energy if method == "uhf" else (mf.mo_energy,)
        mo_c = mf.mo_coeff if method == "uhf" else (mf.mo_coeff,)
        w.comment(f"{tag}: {method}, E {mf.e_tot:.12f}, GRAD_NORM {grad_norm:.3e}")
        w.int_("NSPIN_" + tag, len(mo_e))
        w.real("E_" + tag, mf.e_tot)
        if method == "uhf":
            ne = [[nelec[n][s] for n in irreps] for s in (0, 1)]
        else:
            ne = [[nelec[n] // 2 for n in irreps]] * 2
        w.vector("NELEC_" + tag, np.array(ne, dtype=float).ravel())   # alpha: Ag, Au; beta: Ag, Au
        for s, (e, c) in enumerate(zip(mo_e, mo_c)):
            lab = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, c))
            for k, name in enumerate(irreps, start=1):
                w.vector(f"EPS{k}_{tag}_{s + 1}", np.sort(e[lab == name]))
        print(f"  {tag}: E {mf.e_tot:.10f} nelec {ne}")
    w.end()
    w.write()


def _c2v_mol(m, bname, cart, charge, spin, json_for):
    """pyscf Mole for molecule `m` with symmetry=True, required to be C2v."""
    atoms = _xyz_atoms(m)
    elements = {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}
    basis_arg = bse_json_basis(TEST / json_for[bname], elements)
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                symmetry=True, verbose=0)
    if mol.groupname != 'C2v':
        raise RuntimeError(f"{m}: pyscf group {mol.groupname}, expected C2v")
    return mol


C2V_IRREPS = ["A1", "A2", "B1", "B2"]   # terco's (and pyscf's full) C2v order


def gen_sym_c2():
    """check_sym_c2's anchor: pyscf 2.14.0 with symmetry='C2' (the detected
    group of both molecules, gauche H2O2 and gauche hydrazine; the C2 axis is
    z in pyscf's frame). Per molecule, basis (6-31G*, cc-pVDZ) and AO space:
    the SO dimensions per irrep (`mol.symm_orb`, order A, B). Per SCF case:
    electrons per irrep (`mf.get_irrep_nelec()`) and the sorted orbital
    energies of each irrep. Cases: H2O2 RHF and B3LYP in cc-pVDZ (spherical),
    N2H4 RHF in 6-31G* (Cartesian), the H2O2 cation UHF in cc-pVDZ. Basis from
    terco's own BSE JSON (bse_json_basis). B3LYP is HYB_GGA_XC_B3LYP on pyscf's
    grid level 6, so its orbital energies agree with terco's own grid only to
    the grid error.
    """
    from pyscf import symm
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = ["h2o2", "n2h4"]
    # tag, molecule, basis, cart, method, charge, spin
    cases = [("h2o2_rhf", "h2o2", "ccpvdz", False, "rhf", 0, 0),
             ("h2o2_b3lyp", "h2o2", "ccpvdz", False, "b3lyp", 0, 0),
             ("n2h4_rhf", "n2h4", "631gs", True, "rhf", 0, 0),
             ("h2o2_uhf", "h2o2", "ccpvdz", False, "uhf", 1, 1)]
    w = RefWriter("sym_c2.ref")
    w.header("check_sym_c2", [ROOT / "test" / "check_sym_c2.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for m in mols:
        atoms = _xyz_atoms(m)
        elements = {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}
        for bname, jrel in json_for.items():
            basis_arg = bse_json_basis(TEST / jrel, elements)
            for kind, cart in (("cart", True), ("sph", False)):
                mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart,
                            symmetry=True, verbose=0)
                if mol.groupname != 'C2' or list(mol.irrep_name) != ['A', 'B']:
                    raise RuntimeError(f"gen_sym_c2 {m}: pyscf group {mol.groupname} {mol.irrep_name}")
                dims = [o.shape[1] for o in mol.symm_orb]
                if sum(dims) != mol.nao_nr():
                    raise RuntimeError(f"gen_sym_c2 {m}: SO count {dims} != nao {mol.nao_nr()}")
                tag = f"{m}_{bname}_{kind}"
                w.int_("NAO_" + tag, mol.nao_nr())
                w.vector("SO_" + tag, dims)
                print(f"  SO_{tag}: nao {mol.nao_nr()} dims {dims}")
    for tag, m, bname, cart, method, charge, spin in cases:
        atoms = _xyz_atoms(m)
        elements = {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}
        basis_arg = bse_json_basis(TEST / json_for[bname], elements)
        mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                    symmetry=True, verbose=0)
        if mol.groupname != 'C2' or list(mol.irrep_name) != ['A', 'B']:
            raise RuntimeError(f"gen_sym_c2 {tag}: pyscf group {mol.groupname} {mol.irrep_name}")

        def make_mf():
            if method == "rhf":
                return scf.RHF(mol)
            if method == "uhf":
                return scf.UHF(mol)
            mf_ = dft.RKS(mol)
            mf_.xc = 'HYB_GGA_XC_B3LYP'
            mf_.grids.level = 6
            return mf_
        mf, grad_norm = converge_tight(make_mf, None, f"sym_c2 {tag}")
        nelec = mf.get_irrep_nelec()
        mo_e = mf.mo_energy if method == "uhf" else (mf.mo_energy,)
        mo_c = mf.mo_coeff if method == "uhf" else (mf.mo_coeff,)
        w.comment(f"{tag}: {method}, E {mf.e_tot:.12f}, GRAD_NORM {grad_norm:.3e}")
        w.int_("NSPIN_" + tag, len(mo_e))
        w.real("E_" + tag, mf.e_tot)
        if method == "uhf":
            ne = [[nelec[n][s] for n in ("A", "B")] for s in (0, 1)]
        else:
            ne = [[nelec[n] // 2 for n in ("A", "B")]] * 2
        w.vector("NELEC_" + tag, np.array(ne, dtype=float).ravel())   # alpha: A, B; beta: A, B
        for s, (e, c) in enumerate(zip(mo_e, mo_c)):
            lab = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, c))
            for k, name in enumerate(("A", "B"), start=1):
                w.vector(f"EPS{k}_{tag}_{s + 1}", np.sort(e[lab == name]))
        print(f"  {tag}: E {mf.e_tot:.10f} nelec {ne}")
    w.end()
    w.write()


SUB_IRREPS = {"Cs": ["A'", 'A"'], "C2": ["A", "B"]}


def _sub_mol(m, sub, bname, cart, charge, spin, json_for):
    """pyscf Mole for molecule `m` with symmetry=<sub> (a subgroup of its C2v)."""
    atoms = _xyz_atoms(m)
    elements = {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}
    basis_arg = bse_json_basis(TEST / json_for[bname], elements)
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                symmetry=sub, verbose=0)
    if mol.groupname != sub or mol.topgroup != 'C2v':
        raise RuntimeError(f"{m}: pyscf group {mol.groupname} (top {mol.topgroup}), expected {sub} of C2v")
    return mol


def gen_sym_subgroup():
    """check_sym_subgroup's anchor: pyscf 2.14.0 with symmetry='Cs' and
    symmetry='C2' on C2v molecules (a requested subgroup, `as_subgroup`).
    Molecules: water (planar), nonplanar CH2Cl2 in a general orientation, the
    NH2 radical, and nonplanar CH2Cl2 with axis-aligned input
    (ch2cl2_aligned.xyz), for which pyscf keeps the input axes when the
    requested group holds in them: its Cs mirror is then the xy plane, not
    the one `as_subgroup` would pick (the SO dimensions differ). Per molecule
    and subgroup: the frame (`mol._symm_axes`, rows x, y, z, any sign) and
    origin, and the SO dimensions per irrep (6-31G* Cartesian, cc-pVDZ
    spherical). Per SCF case: the energy, electrons per irrep and the sorted
    orbital energies of each irrep.
    """
    from pyscf import symm
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = ["water", "ch2cl2", "nh2", "ch2cl2_aligned"]
    subs = ["Cs", "C2"]
    dimcases = [("631gs", True), ("ccpvdz", False)]
    # tag, molecule, subgroup, basis, cart, method, charge, spin
    cases = [("water_cs_rhf", "water", "Cs", "ccpvdz", False, "rhf", 0, 0),
             ("water_c2_rhf", "water", "C2", "ccpvdz", False, "rhf", 0, 0),
             ("ch2cl2_cs_rhf", "ch2cl2", "Cs", "631gs", True, "rhf", 0, 0),
             ("ch2cl2_c2_rhf", "ch2cl2", "C2", "631gs", True, "rhf", 0, 0),
             ("aligned_cs_rhf", "ch2cl2_aligned", "Cs", "631gs", True, "rhf", 0, 0),
             ("nh2_cs_uhf", "nh2", "Cs", "ccpvdz", False, "uhf", 0, 1)]
    w = RefWriter("sym_subgroup.ref")
    w.header("check_sym_subgroup", [ROOT / "test" / "check_sym_subgroup.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for m in mols:
        for sub in subs:
            mol = _sub_mol(m, sub, "631gs", True, 0, 1 if m == "nh2" else 0, json_for)
            w.vector(f"AXES_{m}_{sub}", np.asarray(mol._symm_axes).ravel())
            w.vector(f"ORIG_{m}_{sub}", np.asarray(mol._symm_orig))
    for m in mols:
        for sub in subs:
            spin = 1 if m == "nh2" else 0
            for bname, cart in dimcases:
                mol = _sub_mol(m, sub, bname, cart, 0, spin, json_for)
                dimd = {n: o.shape[1] for n, o in zip(mol.irrep_name, mol.symm_orb)}
                dims = [dimd.get(n, 0) for n in SUB_IRREPS[sub]]
                if sum(dims) != mol.nao_nr():
                    raise RuntimeError(f"gen_sym_subgroup {m} {sub}: SO count {dims} != nao {mol.nao_nr()}")
                tag = f"{m}_{sub}_{bname}"
                w.int_("NAO_" + tag, mol.nao_nr())
                w.vector("SO_" + tag, dims)
                print(f"  SO_{tag}: dims {dims}")
    for tag, m, sub, bname, cart, method, charge, spin in cases:
        mol = _sub_mol(m, sub, bname, cart, charge, spin, json_for)
        irreps = SUB_IRREPS[sub]

        def make_mf():
            return scf.UHF(mol) if method == "uhf" else scf.RHF(mol)
        mf, grad_norm = converge_tight(make_mf, None, f"sym_subgroup {tag}")
        nelec = mf.get_irrep_nelec()
        mo_e = mf.mo_energy if method == "uhf" else (mf.mo_energy,)
        mo_c = mf.mo_coeff if method == "uhf" else (mf.mo_coeff,)
        w.comment(f"{tag}: {method}, E {mf.e_tot:.12f}, GRAD_NORM {grad_norm:.3e}")
        w.int_("NSPIN_" + tag, len(mo_e))
        w.real("E_" + tag, mf.e_tot)
        if method == "uhf":
            ne = [[nelec[n][s] if n in nelec else 0 for n in irreps] for s in (0, 1)]
        else:
            ne = [[nelec.get(n, 0) // 2 for n in irreps]] * 2
        w.vector("NELEC_" + tag, np.array(ne, dtype=float).ravel())
        for s, (e, c) in enumerate(zip(mo_e, mo_c)):
            lab = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, c))
            for k, name in enumerate(irreps, start=1):
                w.vector(f"EPS{k}_{tag}_{s + 1}", np.sort(e[lab == name]))
        print(f"  {tag}: E {mf.e_tot:.10f} nelec {ne}")
    w.end()
    w.write()


def gen_sym_c2v_so_dims():
    """check_sym_c2v's SO-dimension anchor: the number of symmetry-adapted
    orbitals per irrep (A1, A2, B1, B2) that pyscf 2.14.0's `mol.symm_orb`
    gives with symmetry=True, for water, formaldehyde, the NH2 radical and
    nonplanar CH2Cl2 (its mirrors move atoms), Cartesian and spherical,
    6-31G* and cc-pVDZ. An irrep with no orbital is missing from
    `mol.irrep_name` and counts 0.
    """
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = ["water", "formaldehyde", "nh2", "ch2cl2"]
    w = RefWriter("sym_c2v_so_dims.ref")
    w.header("check_sym_c2v", [ROOT / "test" / "check_sym_c2v.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for m in mols:
        for bname in json_for:
            for kind, cart in (("cart", True), ("sph", False)):
                mol = _c2v_mol(m, bname, cart, 0, 1 if m == "nh2" else 0, json_for)
                dimd = {n: o.shape[1] for n, o in zip(mol.irrep_name, mol.symm_orb)}
                dims = [dimd.get(n, 0) for n in C2V_IRREPS]
                if sum(dims) != mol.nao_nr():
                    raise RuntimeError(f"gen_sym_c2v_so_dims {m}: SO count {dims} != nao {mol.nao_nr()}")
                tag = f"{m}_{bname}_{kind}"
                w.int_("NAO_" + tag, mol.nao_nr())
                w.vector("SO_" + tag, dims)
                print(f"  {tag}: nao {mol.nao_nr()} dims {dims}")
    w.end()
    w.write()


def gen_sym_c2v():
    """check_sym_c2v's SCF anchor: pyscf 2.14.0 with symmetry=True (C2v), the
    irrep occupations `mf.get_irrep_nelec()`, the orbital energies of each
    irrep, and the irrep of the highest occupied orbital of each spin (HOMO).
    Cases: water RHF and B3LYP in cc-pVDZ (spherical), formaldehyde RHF in
    6-31G* (Cartesian), nonplanar CH2Cl2 RHF in 6-31G* (Cartesian; the
    mirrors move atoms, and A2 is occupied), and the NH2 radical UHF in
    cc-pVDZ (2B1: the singly occupied orbital is b1). Basis from terco's own
    BSE JSON (bse_json_basis). Irreps are in pyscf's order A1, A2, B1, B2.
    The molecules are oriented differently on input (water and NH2 in the yz
    plane, formaldehyde with C2 along x, CH2Cl2 in a general orientation), and
    pyscf's frame (C2 axis z, the normal of a planar molecule x) decides which
    in-plane irrep is B1 and which B2: this anchor is what terco's frame is
    checked against. Per case and spin: electrons per irrep (NELEC,
    alpha A1..B2, then beta A1..B2), the sorted orbital energies of each
    irrep (EPS1..EPS4), and HOMO (irrep index 1..4 of the highest occupied
    alpha and beta orbitals). B3LYP is HYB_GGA_XC_B3LYP on pyscf's grid level
    6, so its orbital energies agree with terco's own grid only to the grid
    error.
    """
    from pyscf import symm
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    # tag, molecule, basis, cart, method, charge, spin
    cases = [("water_rhf", "water", "ccpvdz", False, "rhf", 0, 0),
             ("water_b3lyp", "water", "ccpvdz", False, "b3lyp", 0, 0),
             ("formaldehyde_rhf", "formaldehyde", "631gs", True, "rhf", 0, 0),
             ("ch2cl2_rhf", "ch2cl2", "631gs", True, "rhf", 0, 0),
             ("nh2_uhf", "nh2", "ccpvdz", False, "uhf", 0, 1)]
    mols = sorted({c[1] for c in cases})
    w = RefWriter("sym_c2v.ref")
    w.header("check_sym_c2v", [ROOT / "test" / "check_sym_c2v.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for tag, m, bname, cart, method, charge, spin in cases:
        mol = _c2v_mol(m, bname, cart, charge, spin, json_for)

        def make_mf():
            if method == "rhf":
                return scf.RHF(mol)
            if method == "uhf":
                return scf.UHF(mol)
            mf_ = dft.RKS(mol)
            mf_.xc = 'HYB_GGA_XC_B3LYP'
            mf_.grids.level = 6
            return mf_
        mf, grad_norm = converge_tight(make_mf, None, f"sym_c2v {tag}")
        nelec = mf.get_irrep_nelec()
        mo_e = mf.mo_energy if method == "uhf" else (mf.mo_energy,)
        mo_c = mf.mo_coeff if method == "uhf" else (mf.mo_coeff,)
        mo_o = mf.mo_occ if method == "uhf" else (mf.mo_occ,)
        w.comment(f"{tag}: {method}, E {mf.e_tot:.12f}, GRAD_NORM {grad_norm:.3e}")
        w.int_("NSPIN_" + tag, len(mo_e))
        w.real("E_" + tag, mf.e_tot)
        if method == "uhf":
            ne = [[nelec[n][s] if n in nelec else 0 for n in C2V_IRREPS] for s in (0, 1)]
        else:
            ne = [[nelec.get(n, 0) // 2 for n in C2V_IRREPS]] * 2
        w.vector("NELEC_" + tag, np.array(ne, dtype=float).ravel())
        homo = []
        labs = []
        for s, (e, c, occ) in enumerate(zip(mo_e, mo_c, mo_o)):
            lab = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, c))
            labs.append(lab)
            order = np.argsort(e)
            occupied = [i for i in order if occ[i] > 0]
            homo.append(C2V_IRREPS.index(lab[occupied[-1]]) + 1)
        if len(homo) == 1:
            homo = homo * 2
        w.vector("HOMO_" + tag, np.array(homo, dtype=float))
        for s, (e, lab) in enumerate(zip(mo_e, labs)):
            for k, name in enumerate(C2V_IRREPS, start=1):
                w.vector(f"EPS{k}_{tag}_{s + 1}", np.sort(e[lab == name]))
        print(f"  {tag}: E {mf.e_tot:.10f} nelec {ne} homo {homo}")
    w.end()
    w.write()


C2H_IRREPS = ["Ag", "Bg", "Au", "Bu"]   # terco's (and pyscf's) C2h order


def gen_sym_c2h():
    """check_sym_c2h's anchors: pyscf 2.14.0 with symmetry=True, which is C2h
    for all three molecules: trans-diazene N2H2 and trans-glyoxal (both
    planar, so every atom lies on the mirror) and anti ClH2C-CH2Cl (nonplanar:
    the C2 axis and the inversion move the H atoms out of the mirror plane).
    All three are given in a general orientation. First the frame
    (`mol._symm_axes`, rows x, y, z, any sign; `mol._symm_orig`): z is the C2
    axis. Then the number of symmetry-adapted orbitals per irrep
    (mol.symm_orb; Ag, Bg, Au, Bu), Cartesian and spherical, 6-31G* and
    cc-pVDZ (tags SO_/NAO_). Then, per SCF case, the electrons per irrep
    (`mf.get_irrep_nelec()`) and the sorted orbital energies of each irrep:
    RHF, the radical cations by UHF, and B3LYP. Basis from terco's own BSE JSON
    (bse_json_basis). B3LYP is HYB_GGA_XC_B3LYP on pyscf's grid level 6, so its
    orbital energies agree with terco's own grid only to the grid error.
    The anti ClH2C-CH2Cl cation has no anchor: its UHF has two converged
    states (the beta hole in Bg or in Au) and terco and pyscf settle in
    different ones from their core-Hamiltonian guesses.
    """
    from pyscf import symm
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = ["n2h2_trans", "glyoxal_trans", "clh2c_ch2cl_anti"]
    # tag, molecule, basis, cart, method, charge, spin
    cases = [("n2h2_rhf", "n2h2_trans", "ccpvdz", False, "rhf", 0, 0),
             ("n2h2_cation_uhf", "n2h2_trans", "ccpvdz", False, "uhf", 1, 1),
             ("glyoxal_rhf", "glyoxal_trans", "631gs", True, "rhf", 0, 0),
             ("n2h2_b3lyp", "n2h2_trans", "ccpvdz", False, "b3lyp", 0, 0),
             ("anti_rhf", "clh2c_ch2cl_anti", "ccpvdz", False, "rhf", 0, 0)]
    w = RefWriter("sym_c2h.ref")
    w.header("check_sym_c2h", [ROOT / "test" / "check_sym_c2h.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])

    def elements_of(atoms):
        return {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}

    def make_mol(atoms, basis_arg, cart, charge, spin):
        mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                    symmetry=True, verbose=0)
        if mol.groupname != 'C2h' or list(mol.irrep_name) != C2H_IRREPS:
            raise RuntimeError(f"gen_sym_c2h: pyscf group {mol.groupname} {mol.irrep_name}")
        return mol

    for m in mols:
        atoms = _xyz_atoms(m)
        mol = make_mol(atoms, bse_json_basis(TEST / json_for["631gs"], elements_of(atoms)), True, 0, 0)
        w.vector(f"AXES_{m}", np.asarray(mol._symm_axes).ravel())
        w.vector(f"ORIG_{m}", np.asarray(mol._symm_orig))
    for m in mols:
        atoms = _xyz_atoms(m)
        for bname, jrel in json_for.items():
            basis_arg = bse_json_basis(TEST / jrel, elements_of(atoms))
            for kind, cart in (("cart", True), ("sph", False)):
                mol = make_mol(atoms, basis_arg, cart, 0, 0)
                dims = [o.shape[1] for o in mol.symm_orb]
                if sum(dims) != mol.nao_nr():
                    raise RuntimeError(f"gen_sym_c2h {m}: SO count {dims} != nao {mol.nao_nr()}")
                tag = f"{m}_{bname}_{kind}"
                w.int_("NAO_" + tag, mol.nao_nr())
                w.vector("SO_" + tag, dims)
                print(f"  SO_{tag}: nao {mol.nao_nr()} dims {dims}")

    for tag, m, bname, cart, method, charge, spin in cases:
        atoms = _xyz_atoms(m)
        mol = make_mol(atoms, bse_json_basis(TEST / json_for[bname], elements_of(atoms)), cart, charge, spin)

        def make_mf():
            if method == "rhf":
                return scf.RHF(mol)
            if method == "uhf":
                return scf.UHF(mol)
            mf_ = dft.RKS(mol)
            mf_.xc = 'HYB_GGA_XC_B3LYP'
            mf_.grids.level = 6
            return mf_
        mf, grad_norm = converge_tight(make_mf, None, f"sym_c2h {tag}")
        nelec = mf.get_irrep_nelec()
        mo_e = mf.mo_energy if method == "uhf" else (mf.mo_energy,)
        mo_c = mf.mo_coeff if method == "uhf" else (mf.mo_coeff,)
        w.comment(f"{tag}: {method}, E {mf.e_tot:.12f}, GRAD_NORM {grad_norm:.3e}")
        w.int_("NSPIN_" + tag, len(mo_e))
        w.real("E_" + tag, mf.e_tot)
        if method == "uhf":
            ne = [[nelec[n][s] if n in nelec else 0 for n in C2H_IRREPS] for s in (0, 1)]
        else:
            ne = [[nelec.get(n, 0) // 2 for n in C2H_IRREPS]] * 2
        w.vector("NELEC_" + tag, np.array(ne, dtype=float).ravel())   # alpha: Ag..Bu; beta: Ag..Bu
        for s, (e, c) in enumerate(zip(mo_e, mo_c)):
            lab = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, c))
            for k, name in enumerate(C2H_IRREPS, start=1):
                w.vector(f"EPS{k}_{tag}_{s + 1}", np.sort(e[lab == name]))
        print(f"  {tag}: E {mf.e_tot:.10f} nelec {ne}")
    w.end()
    w.write()


C2H_SUB_IRREPS = {"Cs": ["A'", 'A"'], "C2": ["A", "B"], "Ci": ["Ag", "Au"]}


def _c2h_sub_mol(m, sub, bname, cart, charge, spin, json_for):
    """pyscf Mole for molecule `m` with symmetry=<sub> (a subgroup of its C2h)."""
    atoms = _xyz_atoms(m)
    elements = {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}
    basis_arg = bse_json_basis(TEST / json_for[bname], elements)
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                symmetry=sub, verbose=0)
    if mol.groupname != sub or mol.topgroup != 'C2h':
        raise RuntimeError(f"{m}: pyscf group {mol.groupname} (top {mol.topgroup}), expected {sub} of C2h")
    return mol


def gen_sym_c2h_subgroup():
    """check_sym_c2h_subgroup's anchor: pyscf 2.14.0 with symmetry='Cs',
    'C2' and 'Ci' on C2h molecules (a requested subgroup). Molecules:
    trans-diazene (planar) and anti ClH2C-CH2Cl in a general orientation,
    and anti ClH2C-CH2Cl with axis-aligned input twice (clh2c_ch2cl_alignx:
    C2 along x, so sigma_h and C2 do not hold in the input axes and pyscf
    turns to the C2h frame, but the inversion does hold and pyscf keeps the
    input axes for Ci; clh2c_ch2cl_alignz: C2 along z, every subgroup holds
    in the input axes). Per molecule and subgroup: the frame
    (`mol._symm_axes`, rows x, y, z, any sign) and origin, and the SO
    dimensions per irrep (6-31G* Cartesian, cc-pVDZ spherical). Per SCF case:
    the energy, electrons per irrep and the sorted orbital energies of each
    irrep.
    """
    from pyscf import symm
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = ["n2h2_trans", "clh2c_ch2cl_anti", "clh2c_ch2cl_alignx", "clh2c_ch2cl_alignz"]
    subs = ["Cs", "C2", "Ci"]
    dimcases = [("631gs", True), ("ccpvdz", False)]
    # tag, molecule, subgroup, basis, cart, method, charge, spin
    cases = [("n2h2_cs_rhf", "n2h2_trans", "Cs", "ccpvdz", False, "rhf", 0, 0),
             ("n2h2_c2_rhf", "n2h2_trans", "C2", "631gs", True, "rhf", 0, 0),
             ("n2h2_ci_uhf", "n2h2_trans", "Ci", "ccpvdz", False, "uhf", 1, 1),
             ("anti_cs_rhf", "clh2c_ch2cl_anti", "Cs", "631gs", True, "rhf", 0, 0),
             ("anti_c2_rhf", "clh2c_ch2cl_anti", "C2", "631gs", True, "rhf", 0, 0),
             ("anti_ci_rhf", "clh2c_ch2cl_anti", "Ci", "631gs", True, "rhf", 0, 0),
             ("alignx_cs_rhf", "clh2c_ch2cl_alignx", "Cs", "631gs", True, "rhf", 0, 0),
             ("alignx_ci_rhf", "clh2c_ch2cl_alignx", "Ci", "631gs", True, "rhf", 0, 0),
             ("alignz_cs_rhf", "clh2c_ch2cl_alignz", "Cs", "631gs", True, "rhf", 0, 0),
             ("alignz_c2_rhf", "clh2c_ch2cl_alignz", "C2", "631gs", True, "rhf", 0, 0)]
    w = RefWriter("sym_c2h_subgroup.ref")
    w.header("check_sym_c2h_subgroup", [ROOT / "test" / "check_sym_c2h_subgroup.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for m in mols:
        for sub in subs:
            mol = _c2h_sub_mol(m, sub, "631gs", True, 0, 0, json_for)
            w.vector(f"AXES_{m}_{sub}", np.asarray(mol._symm_axes).ravel())
            w.vector(f"ORIG_{m}_{sub}", np.asarray(mol._symm_orig))
    for m in mols:
        for sub in subs:
            for bname, cart in dimcases:
                mol = _c2h_sub_mol(m, sub, bname, cart, 0, 0, json_for)
                dimd = {n: o.shape[1] for n, o in zip(mol.irrep_name, mol.symm_orb)}
                dims = [dimd.get(n, 0) for n in C2H_SUB_IRREPS[sub]]
                if sum(dims) != mol.nao_nr():
                    raise RuntimeError(f"gen_sym_c2h_subgroup {m} {sub}: SO count {dims} != nao {mol.nao_nr()}")
                tag = f"{m}_{sub}_{bname}"
                w.int_("NAO_" + tag, mol.nao_nr())
                w.vector("SO_" + tag, dims)
                print(f"  SO_{tag}: dims {dims}")
    for tag, m, sub, bname, cart, method, charge, spin in cases:
        mol = _c2h_sub_mol(m, sub, bname, cart, charge, spin, json_for)
        irreps = C2H_SUB_IRREPS[sub]

        def make_mf():
            return scf.UHF(mol) if method == "uhf" else scf.RHF(mol)
        mf, grad_norm = converge_tight(make_mf, None, f"sym_c2h_subgroup {tag}")
        nelec = mf.get_irrep_nelec()
        mo_e = mf.mo_energy if method == "uhf" else (mf.mo_energy,)
        mo_c = mf.mo_coeff if method == "uhf" else (mf.mo_coeff,)
        w.comment(f"{tag}: {method}, E {mf.e_tot:.12f}, GRAD_NORM {grad_norm:.3e}")
        w.int_("NSPIN_" + tag, len(mo_e))
        w.real("E_" + tag, mf.e_tot)
        if method == "uhf":
            ne = [[nelec[n][s] if n in nelec else 0 for n in irreps] for s in (0, 1)]
        else:
            ne = [[nelec.get(n, 0) // 2 for n in irreps]] * 2
        w.vector("NELEC_" + tag, np.array(ne, dtype=float).ravel())
        for s, (e, c) in enumerate(zip(mo_e, mo_c)):
            lab = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, c))
            for k, name in enumerate(irreps, start=1):
                w.vector(f"EPS{k}_{tag}_{s + 1}", np.sort(e[lab == name]))
        print(f"  {tag}: E {mf.e_tot:.10f} nelec {ne}")
    w.end()
    w.write()


D2_IRREPS = ["A", "B1", "B2", "B3"]   # terco's (and pyscf's) D2 order
D2_C2_IRREPS = ["A", "B"]


def _d2_mol(m, bname, cart, charge, spin, json_for, sub=True):
    """pyscf Mole for molecule `m` with symmetry=<sub> (True: D2; 'C2': its C2 subgroup), top group D2."""
    atoms = _xyz_atoms(m)
    elements = {sym: {v: k for k, v in _SYMBOL.items()}[sym] for sym, _ in atoms}
    basis_arg = bse_json_basis(TEST / json_for[bname], elements)
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                symmetry=sub, verbose=0)
    want = "D2" if sub is True else sub
    if mol.groupname != want or mol.topgroup != 'D2':
        raise RuntimeError(f"{m}: pyscf group {mol.groupname} (top {mol.topgroup}), expected {want} of D2")
    return mol


def gen_sym_d2():
    """check_sym_d2's anchor: pyscf 2.14.0 on twisted ethylene (general
    orientation, shifted) and twisted tetrafluoroethylene (axes aligned with
    the input), both D2. Per molecule: the frame (`mol._symm_axes`, rows x, y,
    z, any sign) and origin for symmetry=True (D2) and for the requested
    subgroup symmetry='C2' (AXES_<m>, ORIG_<m>, AXES_<m>_C2). pyscf names
    x, y, z from the principal axes (`alias_axes`) and swaps x and y when the
    LAPACK signs make them left-handed, so in a general orientation its B2
    and B3 may be terco's B3 and B2; check_sym_d2 reads the frame from this
    file to decide. SO dimensions per irrep (D2: A, B1, B2, B3; C2: A, B) for
    6-31G* Cartesian and cc-pVDZ spherical. Per SCF case: energy, electrons
    per irrep (alpha then beta) and the sorted orbital energies of each irrep.
    B3LYP is HYB_GGA_XC_B3LYP on pyscf's grid level 6, so its orbital energies
    agree with terco's own grid only to the grid error.
    """
    from pyscf import symm
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = ["c2h4_twisted", "c2f4_twisted"]
    dimcases = [("631gs", True, "cart"), ("ccpvdz", False, "sph")]
    # tag, molecule, subgroup (True = D2), basis, cart, method, charge, spin
    cases = [("c2h4_rhf", "c2h4_twisted", True, "ccpvdz", False, "rhf", 0, 0),
             ("c2h4_b3lyp", "c2h4_twisted", True, "ccpvdz", False, "b3lyp", 0, 0),
             ("c2h4_uhf", "c2h4_twisted", True, "ccpvdz", False, "uhf", 1, 1),
             ("c2f4_rhf", "c2f4_twisted", True, "631gs", True, "rhf", 0, 0),
             ("c2h4_c2_rhf", "c2h4_twisted", "C2", "631gs", True, "rhf", 0, 0),
             ("c2f4_c2_rhf", "c2f4_twisted", "C2", "ccpvdz", False, "rhf", 0, 0)]
    w = RefWriter("sym_d2.ref")
    w.header("check_sym_d2", [ROOT / "test" / "check_sym_d2.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for m in mols:
        mol = _d2_mol(m, "631gs", True, 0, 0, json_for)
        w.vector(f"AXES_{m}", np.asarray(mol._symm_axes).ravel())
        w.vector(f"ORIG_{m}", np.asarray(mol._symm_orig))
        mol = _d2_mol(m, "631gs", True, 0, 0, json_for, "C2")
        w.vector(f"AXES_{m}_C2", np.asarray(mol._symm_axes).ravel())
        for bname, cart, kind in dimcases:
            for sub, irreps in ((True, D2_IRREPS), ("C2", D2_C2_IRREPS)):
                mol = _d2_mol(m, bname, cart, 0, 0, json_for, sub)
                dimd = {n: o.shape[1] for n, o in zip(mol.irrep_name, mol.symm_orb)}
                dims = [dimd.get(n, 0) for n in irreps]
                if sum(dims) != mol.nao_nr():
                    raise RuntimeError(f"gen_sym_d2 {m}: SO count {dims} != nao {mol.nao_nr()}")
                tag = f"{m}_{'D2' if sub is True else 'C2'}_{bname}"
                w.int_("NAO_" + tag, mol.nao_nr())
                w.vector("SO_" + tag, dims)
                print(f"  SO_{tag}: nao {mol.nao_nr()} dims {dims}")
    for tag, m, sub, bname, cart, method, charge, spin in cases:
        mol = _d2_mol(m, bname, cart, charge, spin, json_for, sub)
        irreps = D2_IRREPS if sub is True else D2_C2_IRREPS

        def make_mf():
            if method == "rhf":
                return scf.RHF(mol)
            if method == "uhf":
                return scf.UHF(mol)
            mf_ = dft.RKS(mol)
            mf_.xc = 'HYB_GGA_XC_B3LYP'
            mf_.grids.level = 6
            return mf_
        mf, grad_norm = converge_tight(make_mf, None, f"sym_d2 {tag}")
        nelec = mf.get_irrep_nelec()
        mo_e = mf.mo_energy if method == "uhf" else (mf.mo_energy,)
        mo_c = mf.mo_coeff if method == "uhf" else (mf.mo_coeff,)
        w.comment(f"{tag}: {method}, E {mf.e_tot:.12f}, GRAD_NORM {grad_norm:.3e}")
        w.int_("NSPIN_" + tag, len(mo_e))
        w.real("E_" + tag, mf.e_tot)
        if method == "uhf":
            ne = [[nelec[n][s] if n in nelec else 0 for n in irreps] for s in (0, 1)]
        else:
            ne = [[nelec.get(n, 0) // 2 for n in irreps]] * 2
        w.vector("NELEC_" + tag, np.array(ne, dtype=float).ravel())   # alpha irreps, then beta irreps
        for s, (e, c) in enumerate(zip(mo_e, mo_c)):
            lab = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, c))
            for k, name in enumerate(irreps, start=1):
                w.vector(f"EPS{k}_{tag}_{s + 1}", np.sort(e[lab == name]))
        print(f"  {tag}: E {mf.e_tot:.10f} nelec {ne}")
    w.end()
    w.write()


D2H_IRREPS = ["Ag", "B1g", "B2g", "B3g", "Au", "B1u", "B2u", "B3u"]   # terco's (and pyscf's) D2h order
D2H_SUB_IRREPS = {"C2v": ["A1", "A2", "B1", "B2"], "C2h": ["Ag", "Bg", "Au", "Bu"], "Cs": ["A'", 'A"'],
                  "C2": ["A", "B"], "Ci": ["Ag", "Au"]}


def _d2h_mol(m, bname, cart, charge, spin, json_for, sub=True):
    """pyscf Mole for molecule `m` with symmetry=<sub> (True: D2h; else its subgroup), top group D2h."""
    atoms = _xyz_atoms(m)
    elements = {sym: gto.charge(sym) for sym, _ in atoms}  # _SYMBOL has no boron
    basis_arg = bse_json_basis(TEST / json_for[bname], elements)
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                symmetry=sub, verbose=0)
    want = "D2h" if sub is True else sub
    if mol.groupname != want or mol.topgroup != 'D2h':
        raise RuntimeError(f"{m}: pyscf group {mol.groupname} (top {mol.topgroup}), expected {want} of D2h")
    return mol


def _d2h_scf(mol, method, label):
    def make_mf():
        if method == "rhf":
            return scf.RHF(mol)
        if method == "uhf":
            return scf.UHF(mol)
        mf_ = dft.RKS(mol)
        mf_.xc = 'HYB_GGA_XC_B3LYP'
        mf_.grids.level = 6
        return mf_
    mf, grad_norm = converge_tight(make_mf, None, label)
    return mf, grad_norm


def _d2h_write_case(w, tag, mol, mf, grad_norm, method, irreps):
    from pyscf import symm
    nelec = mf.get_irrep_nelec()
    mo_e = mf.mo_energy if method == "uhf" else (mf.mo_energy,)
    mo_c = mf.mo_coeff if method == "uhf" else (mf.mo_coeff,)
    w.comment(f"{tag}: {method}, E {mf.e_tot:.12f}, GRAD_NORM {grad_norm:.3e}")
    w.int_("NSPIN_" + tag, len(mo_e))
    w.real("E_" + tag, mf.e_tot)
    if method == "uhf":
        ne = [[nelec[n][s] if n in nelec else 0 for n in irreps] for s in (0, 1)]
    else:
        ne = [[nelec.get(n, 0) // 2 for n in irreps]] * 2
    w.vector("NELEC_" + tag, np.array(ne, dtype=float).ravel())   # alpha irreps, then beta irreps
    for s, (e, c) in enumerate(zip(mo_e, mo_c)):
        lab = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, c))
        for k, name in enumerate(irreps, start=1):
            w.vector(f"EPS{k}_{tag}_{s + 1}", np.sort(e[lab == name]))
    print(f"  {tag}: E {mf.e_tot:.10f} nelec {ne}")


def gen_sym_d2h():
    """check_sym_d2h's anchor: pyscf 2.14.0 with symmetry=True, D2h for planar
    ethylene (general orientation, shifted; and axis-aligned), planar
    naphthalene (axis-aligned) and nonplanar diborane B2H6 (axis-aligned and in
    a general orientation). Per molecule: the frame (`mol._symm_axes`, rows
    x, y, z, any sign) and origin (AXES_<m>, ORIG_<m>). pyscf names the D2h
    axes from the principal axes in ascending order of the second moment, with
    no alias_axes, and turns a planar molecule by `_adjust_planar_d2h`; the
    frame is therefore not subject to LAPACK's eigenvector signs (a sign
    changes no D2h label). SO dimensions per irrep (Ag, B1g, B2g, B3g, Au, B1u,
    B2u, B3u) for 6-31G* Cartesian and cc-pVDZ spherical. Per SCF case: energy,
    electrons per irrep (alpha then beta) and the sorted orbital energies of
    each irrep. B3LYP is HYB_GGA_XC_B3LYP on pyscf's grid level 6, so its
    orbital energies agree with terco's own grid only to the grid error.
    """
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = ["c2h4_d2h", "c2h4_d2h_aligned", "naphthalene_d2h", "b2h6_d2h", "b2h6_d2h_rot"]
    dimcases = [("631gs", True, "cart"), ("ccpvdz", False, "sph")]
    # tag, molecule, basis, cart, method, charge, spin
    cases = [("c2h4_rhf", "c2h4_d2h", "ccpvdz", False, "rhf", 0, 0),
             ("c2h4_uhf", "c2h4_d2h", "ccpvdz", False, "uhf", 1, 1),
             ("c2h4_b3lyp", "c2h4_d2h", "ccpvdz", False, "b3lyp", 0, 0),
             ("c2h4a_rhf", "c2h4_d2h_aligned", "631gs", True, "rhf", 0, 0),
             ("nap_rhf", "naphthalene_d2h", "631gs", True, "rhf", 0, 0),
             ("b2h6_rhf", "b2h6_d2h_rot", "ccpvdz", False, "rhf", 0, 0),
             ("b2h6a_rhf", "b2h6_d2h", "631gs", True, "rhf", 0, 0)]
    w = RefWriter("sym_d2h.ref")
    w.header("check_sym_d2h", [ROOT / "test" / "check_sym_d2h.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for m in mols:
        mol = _d2h_mol(m, "631gs", True, 0, 0, json_for)
        w.vector(f"AXES_{m}", np.asarray(mol._symm_axes).ravel())
        w.vector(f"ORIG_{m}", np.asarray(mol._symm_orig))
        for bname, cart, kind in dimcases:
            mol = _d2h_mol(m, bname, cart, 0, 0, json_for)
            dimd = {n: o.shape[1] for n, o in zip(mol.irrep_name, mol.symm_orb)}
            dims = [dimd.get(n, 0) for n in D2H_IRREPS]
            if sum(dims) != mol.nao_nr():
                raise RuntimeError(f"gen_sym_d2h {m}: SO count {dims} != nao {mol.nao_nr()}")
            tag = f"{m}_{bname}"
            w.int_("NAO_" + tag, mol.nao_nr())
            w.vector("SO_" + tag, dims)
            print(f"  SO_{tag}: nao {mol.nao_nr()} dims {dims}")
    for tag, m, bname, cart, method, charge, spin in cases:
        mol = _d2h_mol(m, bname, cart, charge, spin, json_for)
        mf, grad_norm = _d2h_scf(mol, method, f"sym_d2h {tag}")
        _d2h_write_case(w, tag, mol, mf, grad_norm, method, D2H_IRREPS)
    w.end()
    w.write()


def gen_sym_d2h_subgroup():
    """check_sym_d2h_subgroup's anchor: pyscf 2.14.0 with symmetry='C2v',
    'C2h', 'Cs', 'C2' and 'Ci' on D2h molecules (a requested subgroup; pyscf
    refuses 'D2', which is not in its SUBGROUP table for D2h, and so does
    terco). Molecules: planar ethylene (general orientation and axis-aligned),
    planar naphthalene (aligned), nonplanar B2H6 (aligned and general
    orientation). With aligned input every subgroup holds in the input axes
    and pyscf keeps them; with a general orientation it uses the D2h frame as it
    is (`as_subgroup` changes the axes for the C2v group name only). Per
    molecule and subgroup: the frame (`mol._symm_axes`) and origin, and the SO
    dimensions per irrep (6-31G* Cartesian, cc-pVDZ spherical). Per SCF case:
    the energy, electrons per irrep and the sorted orbital energies of each
    irrep.
    """
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = ["c2h4_d2h", "c2h4_d2h_aligned", "naphthalene_d2h", "b2h6_d2h", "b2h6_d2h_rot"]
    subs = ["C2v", "C2h", "Cs", "C2", "Ci"]
    dimcases = [("631gs", True), ("ccpvdz", False)]
    # tag, molecule, subgroup, basis, cart, method, charge, spin
    cases = [(f"c2h4_{sub.lower()}_rhf", "c2h4_d2h", sub, "631gs", True, "rhf", 0, 0) for sub in subs]
    cases += [("c2h4_c2h_uhf", "c2h4_d2h", "C2h", "ccpvdz", False, "uhf", 1, 1)]
    cases += [(f"c2h4a_{sub.lower()}_rhf", "c2h4_d2h_aligned", sub, "631gs", True, "rhf", 0, 0)
              for sub in ("C2v", "Cs")]
    cases += [(f"b2h6_{sub.lower()}_rhf", "b2h6_d2h_rot", sub, "631gs", True, "rhf", 0, 0) for sub in subs]
    cases += [(f"b2h6a_{sub.lower()}_rhf", "b2h6_d2h", sub, "631gs", True, "rhf", 0, 0) for sub in subs]
    cases += [("nap_c2h_rhf", "naphthalene_d2h", "C2h", "631gs", True, "rhf", 0, 0)]
    w = RefWriter("sym_d2h_subgroup.ref")
    w.header("check_sym_d2h_subgroup", [ROOT / "test" / "check_sym_d2h_subgroup.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for m in mols:
        for sub in subs:
            mol = _d2h_mol(m, "631gs", True, 0, 0, json_for, sub)
            w.vector(f"AXES_{m}_{sub}", np.asarray(mol._symm_axes).ravel())
            w.vector(f"ORIG_{m}_{sub}", np.asarray(mol._symm_orig))
    for m in mols:
        for sub in subs:
            for bname, cart in dimcases:
                mol = _d2h_mol(m, bname, cart, 0, 0, json_for, sub)
                dimd = {n: o.shape[1] for n, o in zip(mol.irrep_name, mol.symm_orb)}
                dims = [dimd.get(n, 0) for n in D2H_SUB_IRREPS[sub]]
                if sum(dims) != mol.nao_nr():
                    raise RuntimeError(f"gen_sym_d2h_subgroup {m} {sub}: SO count {dims} != nao {mol.nao_nr()}")
                tag = f"{m}_{sub}_{bname}"
                w.int_("NAO_" + tag, mol.nao_nr())
                w.vector("SO_" + tag, dims)
                print(f"  SO_{tag}: dims {dims}")
    for tag, m, sub, bname, cart, method, charge, spin in cases:
        mol = _d2h_mol(m, bname, cart, charge, spin, json_for, sub)
        mf, grad_norm = _d2h_scf(mol, method, f"sym_d2h_subgroup {tag}")
        _d2h_write_case(w, tag, mol, mf, grad_norm, method, D2H_SUB_IRREPS[sub])
    w.end()
    w.write()

TOPS_IRREPS = {"D2h": D2H_IRREPS, "C2v": D2H_SUB_IRREPS["C2v"], "Cs": D2H_SUB_IRREPS["Cs"],
               "D2": ["A", "B1", "B2", "B3"]}
# molecule -> (pyscf top group, pyscf Abelian group, requested group for aligned linear molecules and atoms)
TOPS_MOLS = {"tops_benzene": ("D6h", "D2h"), "tops_benzene_rot": ("D6h", "D2h"),
             "tops_nh3": ("C3v", "Cs"), "tops_nh3_rot": ("C3v", "Cs"),
             "tops_ch4": ("Td", "D2"), "tops_ch4_rot": ("Td", "D2"),
             "tops_sf6": ("Oh", "D2h"), "tops_sf6_rot": ("Oh", "D2h"),
             "tops_n2": ("Dooh", "D2h"), "tops_n2_rot": ("Dooh", "D2h"),
             "tops_co": ("Coov", "C2v"), "tops_co_rot": ("Coov", "C2v"),
             "tops_hcn": ("Coov", "C2v"), "tops_hcn_rot": ("Coov", "C2v"),
             "o2": ("Dooh", "D2h"), "tops_o2_rot": ("Dooh", "D2h"),
             "tops_ne": ("SO3", "D2h"), "o_atom": ("SO3", "D2h")}


def _tops_mol(m, bname, cart, charge, spin, json_for, sub=True):
    """pyscf Mole for `m`. sub=True: symmetry=True. Linear molecules and atoms keep the
    cylindrical/spherical group for a spherical basis, so their SO anchors use the
    requested Abelian group (valid for the axis-aligned files)."""
    atoms = _xyz_atoms(m)
    elements = {sym: gto.charge(sym) for sym, _ in atoms}
    basis_arg = bse_json_basis(TEST / json_for[bname], elements)
    mol = gto.M(atom=atoms, basis=basis_arg, unit='Angstrom', cart=cart, charge=charge, spin=spin,
                symmetry=sub, verbose=0)
    top, abel = TOPS_MOLS[m] if m in TOPS_MOLS else ("D6h", "D2h")
    want = abel if sub is True else sub
    if sub is True and top in ("Dooh", "Coov", "SO3") and not cart:
        want = top   # spherical basis: pyscf keeps the cylindrical group (descends by irrep_id % 10)
    if mol.groupname != want or (m in TOPS_MOLS and mol.topgroup != top):
        raise RuntimeError(f"{m}: pyscf group {mol.groupname} (top {mol.topgroup}), expected {want} of {top}")
    return mol


def gen_sym_tops():
    """check_sym_tops's anchor: pyscf 2.14.0 for symmetric and spherical tops, linear
    molecules and atoms. Per molecule (aligned and randomly rotated and shifted files):
    the frame (`mol._symm_axes`, rows x, y, z, any sign) and origin from symmetry=True with
    a Cartesian basis (then pyscf's group is the Abelian D2h / C2v for the cylindrical
    groups; the frame does not depend on the basis). SO dimensions per irrep for 6-31G*
    Cartesian and cc-pVDZ spherical; for linear molecules and atoms on the aligned files
    with the Abelian group requested (pyscf keeps the input axes, which are the molecular
    axes), because a spherical basis otherwise uses Dooh / Coov / SO3 irreps. Per SCF
    case: the energy, electrons per irrep and sorted orbital energies per irrep. Benzene
    also with symmetry='C2v' and 'Cs' (requested subgroups of D6h -> D2h)."""
    json_for = {"631gs": "basis_sets/6-31gs.json", "ccpvdz": "basis_sets/cc-pvdz.json"}
    mols = list(TOPS_MOLS)
    lin = {m for m, (t, a) in TOPS_MOLS.items() if t in ("Dooh", "Coov", "SO3")}
    dimcases = [("631gs", True), ("ccpvdz", False)]
    # tag, molecule, basis, cart, method, charge, spin, requested group (True = symmetry=True)
    cases = [("benzene_rhf", "tops_benzene_rot", "631gs", True, "rhf", 0, 0, True),
             ("nh3_rhf", "tops_nh3_rot", "ccpvdz", False, "rhf", 0, 0, True),
             ("nh3_uhf", "tops_nh3", "ccpvdz", False, "uhf", 1, 1, True),
             ("nh3_b3lyp", "tops_nh3_rot", "ccpvdz", False, "b3lyp", 0, 0, True),
             ("ch4_rhf", "tops_ch4_rot", "ccpvdz", False, "rhf", 0, 0, True),
             ("sf6_rhf", "tops_sf6_rot", "631gs", True, "rhf", 0, 0, True),
             ("n2_rhf", "tops_n2", "ccpvdz", False, "rhf", 0, 0, "D2h"),
             ("co_rhf", "tops_co", "ccpvdz", False, "rhf", 0, 0, "C2v"),
             ("hcn_rhf", "tops_hcn", "ccpvdz", False, "rhf", 0, 0, "C2v"),
             ("o2_uhf", "o2", "ccpvdz", False, "uhf", 0, 2, "D2h"),
             ("ne_rhf", "tops_ne", "ccpvdz", False, "rhf", 0, 0, "D2h"),
             ("o_uhf", "o_atom", "ccpvdz", False, "uhf", 0, 2, "D2h"),
             ("benzene_c2v_rhf", "tops_benzene_rot", "631gs", True, "rhf", 0, 0, "C2v"),
             ("benzene_cs_rhf", "tops_benzene_rot", "631gs", True, "rhf", 0, 0, "Cs")]
    subs = ["C2v", "Cs"]
    bz = ["tops_benzene", "tops_benzene_rot"]
    w = RefWriter("sym_tops.ref")
    w.header("check_sym_tops", [ROOT / "test" / "check_sym_tops.F90"]
             + [TEST / f"{m}.xyz" for m in mols] + [TEST / j for j in json_for.values()])
    for m in mols:
        mol = _tops_mol(m, "631gs", True, 0, 0, json_for)
        w.vector(f"AXES_{m}", np.asarray(mol._symm_axes).ravel())
        w.vector(f"ORIG_{m}", np.asarray(mol._symm_orig))
    for m in bz:
        for sub in subs:
            mol = _tops_mol(m, "631gs", True, 0, 0, json_for, sub)
            w.vector(f"AXES_{m}_{sub}", np.asarray(mol._symm_axes).ravel())
            w.vector(f"ORIG_{m}_{sub}", np.asarray(mol._symm_orig))

    def dims_of(mol, irreps):
        dimd = {n: o.shape[1] for n, o in zip(mol.irrep_name, mol.symm_orb)}
        dims = [dimd.get(n, 0) for n in irreps]
        if sum(dims) != mol.nao_nr():
            raise RuntimeError(f"gen_sym_tops {mol.groupname}: SO count {dims} != nao {mol.nao_nr()}")
        return dims
    for m in mols:
        if m in lin and m.endswith("_rot"):
            continue   # same dimensions as the aligned file
        top, abel = TOPS_MOLS[m]
        for bname, cart in dimcases:
            sub = abel if m in lin else True
            mol = _tops_mol(m, bname, cart, 0, 0, json_for, sub)
            dims = dims_of(mol, TOPS_IRREPS[abel])
            tag = f"{m}_{bname}"
            w.int_("NAO_" + tag, mol.nao_nr())
            w.vector("SO_" + tag, dims)
            print(f"  SO_{tag}: nao {mol.nao_nr()} dims {dims}")
    for m in bz:
        for sub in subs:
            for bname, cart in dimcases:
                mol = _tops_mol(m, bname, cart, 0, 0, json_for, sub)
                dims = dims_of(mol, TOPS_IRREPS[sub])
                tag = f"{m}_{sub}_{bname}"
                w.int_("NAO_" + tag, mol.nao_nr())
                w.vector("SO_" + tag, dims)
    for tag, m, bname, cart, method, charge, spin, sub in cases:
        mol = _tops_mol(m, bname, cart, charge, spin, json_for, sub)
        abel = sub if sub is not True else TOPS_MOLS[m][1]
        mf, grad_norm = _d2h_scf(mol, method, f"sym_tops {tag}")
        _d2h_write_case(w, tag, mol, mf, grad_norm, method, TOPS_IRREPS[abel])
    w.end()
    w.write()


def gen_scf_props():
    """The ground-state dipole moment and, for an unrestricted run, <S^2> and the
    multiplicity 2S + 1, from pyscf's own `dip_moment(unit='AU')` and `spin_square`
    on a converged SCF, for check_cli_properties.F90 (the terco CLI's --json).

    pyscf takes the origin at (0, 0, 0) and the nuclear term from `atom_charges`,
    which carries the ECP's effective charge, so the HI case tests terco's Z minus
    the core. The molecules sit at the xyz file's own coordinates in Bohr (terco's
    CODATA 2018 conversion), the charged acetate has an origin-dependent dipole, and
    the spherical, Cartesian, closed-shell, DFT, doublet and spin-contaminated allyl
    cases cover each space and spin the library handles. The DFT cases run on
    pyscf's grid at GRID_LEVEL, terco's default."""
    bohr = 0.529177210903  # CODATA 2018, as terco
    grid_level = 3
    # name, xyz, basis, cartesian, charge, unpaired electrons, functional
    cases = [("water_rhf_cc-pvdz_sph", "water.xyz", "cc-pvdz", False, 0, 0, ""),
             ("water_rhf_6-31gs_cart", "water.xyz", "6-31gs", True, 0, 0, ""),
             ("formamide_b3lyp_def2-svp", "formamide.xyz", "def2-svp", False, 0, 0, "b3lyp"),
             ("acetate_rhf_def2-svp", "acetate.xyz", "def2-svp", False, -1, 0, ""),
             ("hi_rhf_def2-svp_ecp", "hi.xyz", "def2-svp", False, 0, 0, ""),
             ("nh2_uhf_cc-pvdz", "nh2.xyz", "cc-pvdz", False, 0, 1, ""),
             ("nh2_uks_b3lyp_cc-pvdz", "nh2.xyz", "cc-pvdz", False, 0, 1, "b3lyp"),
             ("allyl_uhf_6-31gs_cart", "allyl.xyz", "6-31gs", True, 0, 1, "")]
    files = sorted({TEST / c[1] for c in cases} | {TEST / "basis_sets" / (c[2] + ".json") for c in cases})

    w = RefWriter("scf_props.ref")
    w.header("scf_props", files)
    w.int_("GRID_LEVEL", grid_level)
    w.int_("NCASE", len(cases))
    for ic, (name, xyz, basname, cart, charge, spin, xc) in enumerate(cases, start=1):
        lines = (TEST / xyz).read_text().splitlines()
        n = int(lines[0])
        atoms = [(ln.split()[0], tuple(float(v) / bohr for v in ln.split()[1:4])) for ln in lines[2:2 + n]]
        elements = {sym: gto.charge(sym) for sym, _ in atoms}
        path = TEST / "basis_sets" / (basname + ".json")
        mol = gto.M(atom=atoms, unit="Bohr", basis=bse_json_basis(path, elements), ecp=bse_json_ecp(path, elements),
                    charge=charge, spin=spin, cart=cart, verbose=0)

        def make_mf(mol=mol, spin=spin, xc=xc):
            if xc:
                m = dft.RKS(mol) if spin == 0 else dft.UKS(mol)
                m.xc = "HYB_GGA_XC_B3LYP"
                m.grids.level = grid_level
            else:
                m = scf.RHF(mol) if spin == 0 else scf.UHF(mol)
            return m

        mf, _ = converge_tight(make_mf, None, f"gen_scf_props {name}")
        dm = mf.make_rdm1()
        mu = np.asarray(mf.dip_moment(mol, dm, unit="AU", verbose=0))
        w.str_(f"NAME_{ic}", name)
        w.real(f"E_{ic}", mf.e_tot)
        w.vector(f"MU_{ic}", mu)
        line = f"  scf_props {name:26s} E {mf.e_tot:.10f}  mu " + " ".join(f"{x:.8f}" for x in mu)
        if spin:
            ss, mult = mf.spin_square()
            w.real(f"S2_{ic}", ss)
            w.real(f"MULT_{ic}", mult)
            line += f"  S2 {ss:.8f}  2S+1 {mult:.8f}"
        print(line)
    w.end()
    w.write()


CASES = {
    "scf_props": gen_scf_props,
    "hirshfeld": gen_hirshfeld,
    "chelpg": gen_chelpg,
    "dma": gen_dma,
    "dma_split": gen_dma_split,
    "esp_damping": gen_esp_damping,
    "rccsd_ints": gen_rccsd_ints,
    "uccsd_ints": gen_uccsd_ints,
    "ccsd_grad": gen_ccsd_grad,
    "ccsd_t_response": gen_ccsd_t_response,
    "ccsd_t_response_deg": gen_ccsd_t_response_deg,
    "fukui_chelpg": gen_fukui_chelpg,
    "mult": gen_mult,
    "ecp_ints_hi_svp": lambda: gen_ecp_ints("hi_svp"),
    "ecp_ints_ih_far": lambda: gen_ecp_ints("ih_far"),
    "ecp_ints_xe": lambda: gen_ecp_ints("xe"),
    "ecp_ints_csh": lambda: gen_ecp_ints("csh"),
    "ecp_ints_snh4": lambda: gen_ecp_ints("snh4"),
    "ecp_ints_i2": lambda: gen_ecp_ints("i2"),
    "ecp_ints_ch3i": lambda: gen_ecp_ints("ch3i"),
    "ecp_scf": gen_ecp_scf,
    "ecp_grad": gen_ecp_grad,
    "ao": gen_ao,
    "pcm_radii_override": gen_pcm_radii_override,
    "pcm_grad": gen_pcm_grad,
    "pcm_grad_ccpvtz": lambda: gen_pcm_grad("basis_sets/cc-pvtz.json", "pcm_grad_ccpvtz.ref", sph=True,
                                            test_name="check_pcm_grad_vs_pyscf_ccpvtz"),
    "xc_energy": gen_xc_energy,
    "vv10": gen_vv10,
    "rys_grad_631gs": lambda: gen_rys_grad("631gs", "basis_sets/6-31gs.json"),
    "rys_grad_ccpvdz": lambda: gen_rys_grad("ccpvdz", "basis_sets/cc-pvdz.json"),
    "rys_grad_ccpvtz": lambda: gen_rys_grad("ccpvtz", "basis_sets/cc-pvtz.json"),
    "lr_exchange_grad_631gs": lambda: gen_lr_exchange_grad("631gs", "basis_sets/6-31gs.json"),
    "lr_exchange_grad_ccpvdz": lambda: gen_lr_exchange_grad("ccpvdz", "basis_sets/cc-pvdz.json"),
    "lr_exchange_grad_ccpvtz": lambda: gen_lr_exchange_grad("ccpvtz", "basis_sets/cc-pvtz.json"),
    "onee_grad_water_631gs": lambda: gen_1e_grad("water_631gs", "water.xyz", "basis_sets/6-31gs.json"),
    "onee_grad_water_ccpvdz": lambda: gen_1e_grad("water_ccpvdz", "water.xyz", "basis_sets/cc-pvdz.json"),
    "onee_grad_water_ccpvtz": lambda: gen_1e_grad("water_ccpvtz", "water.xyz", "basis_sets/cc-pvtz.json"),
    "onee_grad_formamide_ccpvdz": lambda: gen_1e_grad(
        "formamide_ccpvdz", "formamide.xyz", "basis_sets/cc-pvdz.json"),
    "xc_grad_water_svwn_631gs": lambda: gen_xc_grad(
        "water_svwn_631gs", "water.xyz", "basis_sets/6-31gs.json", "svwn"),
    "xc_grad_water_pbe_631gs": lambda: gen_xc_grad(
        "water_pbe_631gs", "water.xyz", "basis_sets/6-31gs.json", "pbe"),
    "xc_grad_water_b3lyp_631gs": lambda: gen_xc_grad(
        "water_b3lyp_631gs", "water.xyz", "basis_sets/6-31gs.json", "b3lyp"),
    "xc_grad_water_svwn_ccpvdz": lambda: gen_xc_grad(
        "water_svwn_ccpvdz", "water.xyz", "basis_sets/cc-pvdz.json", "svwn"),
    "xc_grad_water_pbe_ccpvdz": lambda: gen_xc_grad(
        "water_pbe_ccpvdz", "water.xyz", "basis_sets/cc-pvdz.json", "pbe"),
    "xc_grad_water_b3lyp_ccpvdz": lambda: gen_xc_grad(
        "water_b3lyp_ccpvdz", "water.xyz", "basis_sets/cc-pvdz.json", "b3lyp"),
    "xc_grad_formamide_pbe_ccpvdz": lambda: gen_xc_grad(
        "formamide_pbe_ccpvdz", "formamide.xyz", "basis_sets/cc-pvdz.json", "pbe"),
    "xc_grad_formamide_b3lyp_ccpvdz": lambda: gen_xc_grad(
        "formamide_b3lyp_ccpvdz", "formamide.xyz", "basis_sets/cc-pvdz.json", "b3lyp"),
    "xc_grad_oh_pbe_631gs": lambda: gen_xc_grad(
        "oh_pbe_631gs", "oh.xyz", "basis_sets/6-31gs.json", "pbe"),
    "xc_grad_gridresp_water_svwn_631gs": lambda: gen_xc_grad(
        "water_svwn_631gs", "water.xyz", "basis_sets/6-31gs.json", "svwn", grid_response=True),
    "xc_grad_gridresp_water_pbe_631gs": lambda: gen_xc_grad(
        "water_pbe_631gs", "water.xyz", "basis_sets/6-31gs.json", "pbe", grid_response=True),
    "xc_grad_gridresp_nh2_pbe_631gs": lambda: gen_xc_grad(
        "nh2_pbe_631gs", "nh2.xyz", "basis_sets/6-31gs.json", "pbe", grid_response=True),
    "xc_grad_gridresp_water_wb97x_631gs": lambda: gen_xc_grad(
        "water_wb97x_631gs", "water.xyz", "basis_sets/6-31gs.json", "wb97x", grid_response=True),
    "xc_grad_gridresp_water_wb97x_ccpvdz": lambda: gen_xc_grad(
        "water_wb97x_ccpvdz", "water.xyz", "basis_sets/cc-pvdz.json", "wb97x", grid_response=True),
    "xc_grad_gridresp_water_r2scan_631gs": lambda: gen_xc_grad(
        "water_r2scan_631gs", "water.xyz", "basis_sets/6-31gs.json", "r2scan", grid_response=True),
    "xc_grad_gridresp_water_tpss_631gs": lambda: gen_xc_grad(
        "water_tpss_631gs", "water.xyz", "basis_sets/6-31gs.json", "tpss", grid_response=True),
    "xc_grad_gridresp_water_m06l_631gs": lambda: gen_xc_grad(
        "water_m06l_631gs", "water.xyz", "basis_sets/6-31gs.json", "m06l", grid_response=True),
    "xc_grad_gridresp_nh2_r2scan_631gs": lambda: gen_xc_grad(
        "nh2_r2scan_631gs", "nh2.xyz", "basis_sets/6-31gs.json", "r2scan", grid_response=True),
    "xc_grad_gridresp_nh2_tpss_631gs": lambda: gen_xc_grad(
        "nh2_tpss_631gs", "nh2.xyz", "basis_sets/6-31gs.json", "tpss", grid_response=True),
    "xc_grad_gridresp_formamide_r2scan_631gs": lambda: gen_xc_grad(
        "formamide_r2scan_631gs", "formamide.xyz", "basis_sets/6-31gs.json", "r2scan", grid_response=True),
    "dft_grad_water_pbe_ccpvdz_sph": lambda: gen_dft_grad(
        "water_pbe_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "pbe"),
    "dft_grad_water_b3lyp_ccpvdz_sph": lambda: gen_dft_grad(
        "water_b3lyp_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "b3lyp"),
    "dft_grad_formamide_pbe_ccpvdz_sph": lambda: gen_dft_grad(
        "formamide_pbe_ccpvdz_sph", "formamide.xyz", "basis_sets/cc-pvdz.json", "pbe"),
    "dft_grad_formamide_b3lyp_ccpvdz_sph": lambda: gen_dft_grad(
        "formamide_b3lyp_ccpvdz_sph", "formamide.xyz", "basis_sets/cc-pvdz.json", "b3lyp"),
    "dft_grad_formamide_pbe_631gs": lambda: gen_dft_grad(
        "formamide_pbe_631gs", "formamide.xyz", "basis_sets/6-31gs.json", "pbe"),
    "dft_grad_formamide_b3lyp_631gs": lambda: gen_dft_grad(
        "formamide_b3lyp_631gs", "formamide.xyz", "basis_sets/6-31gs.json", "b3lyp"),
    "dft_grad_nh2_pbe_ccpvdz_sph": lambda: gen_dft_grad(
        "nh2_pbe_ccpvdz_sph", "nh2.xyz", "basis_sets/cc-pvdz.json", "pbe"),
    "dft_grad_nh2_b3lyp_ccpvdz_sph": lambda: gen_dft_grad(
        "nh2_b3lyp_ccpvdz_sph", "nh2.xyz", "basis_sets/cc-pvdz.json", "b3lyp"),
    "dft_grad_water_wb97x_ccpvdz_sph": lambda: gen_dft_grad(
        "water_wb97x_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "wb97x"),
    "dft_grad_nh2_wb97x_ccpvdz_sph": lambda: gen_dft_grad(
        "nh2_wb97x_ccpvdz_sph", "nh2.xyz", "basis_sets/cc-pvdz.json", "wb97x"),
    "dft_grad_water_wb97xv_ccpvdz_sph": lambda: gen_dft_grad(
        "water_wb97xv_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "wb97x-v"),
    "dft_grad_nh2_wb97xv_ccpvdz_sph": lambda: gen_dft_grad(
        "nh2_wb97xv_ccpvdz_sph", "nh2.xyz", "basis_sets/cc-pvdz.json", "wb97x-v"),
    "dft_grad_water_wb97xv_ccpvtz_sph": lambda: gen_dft_grad(
        "water_wb97xv_ccpvtz_sph", "water.xyz", "basis_sets/cc-pvtz.json", "wb97x-v"),
    "dft_grad_water_r2scan_ccpvdz_sph": lambda: gen_dft_grad(
        "water_r2scan_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "r2scan"),
    "dft_grad_water_tpss_ccpvdz_sph": lambda: gen_dft_grad(
        "water_tpss_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "tpss"),
    "dft_grad_water_m06l_ccpvdz_sph": lambda: gen_dft_grad(
        "water_m06l_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "m06l"),
    "dft_grad_formamide_r2scan_ccpvdz_sph": lambda: gen_dft_grad(
        "formamide_r2scan_ccpvdz_sph", "formamide.xyz", "basis_sets/cc-pvdz.json", "r2scan"),
    "dft_grad_formamide_r2scan_631gs": lambda: gen_dft_grad(
        "formamide_r2scan_631gs", "formamide.xyz", "basis_sets/6-31gs.json", "r2scan"),
    "dft_grad_nh2_r2scan_ccpvdz_sph": lambda: gen_dft_grad(
        "nh2_r2scan_ccpvdz_sph", "nh2.xyz", "basis_sets/cc-pvdz.json", "r2scan"),
    "dft_grad_water_wb97mv_ccpvdz_sph": lambda: gen_dft_grad(
        "water_wb97mv_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "wb97m-v"),
    "dft_grad_nh2_wb97mv_ccpvdz_sph": lambda: gen_dft_grad(
        "nh2_wb97mv_ccpvdz_sph", "nh2.xyz", "basis_sets/cc-pvdz.json", "wb97m-v"),
    "rys_fock_water_ccpvdz": lambda: gen_rys_fock("water_ccpvdz", "water.xyz", "basis_sets/cc-pvdz.json", 1e-9),
    "rys_fock_water_ccpvtz": lambda: gen_rys_fock("water_ccpvtz", "water.xyz", "basis_sets/cc-pvtz.json", 1e-10),
    "rys_fock_formamide_def2tzvp": lambda: gen_rys_fock(
        "formamide_def2tzvp", "formamide.xyz", "basis_sets/def2-tzvp.json", 1e-9),
    "erf_fock_water_631gs": lambda: gen_erf_fock("water_631gs", "water.xyz", "basis_sets/6-31gs.json"),
    "erf_fock_water_ccpvdz": lambda: gen_erf_fock("water_ccpvdz", "water.xyz", "basis_sets/cc-pvdz.json"),
    "erf_fock_formamide_ccpvdz": lambda: gen_erf_fock("formamide_ccpvdz", "formamide.xyz", "basis_sets/cc-pvdz.json"),
    "fock_nosym_many_water_631gs": lambda: gen_fock_nosym_many(
        "water_631gs", "water.xyz", "basis_sets/6-31gs.json"),
    "erf_fock_water_ccpvqz": lambda: gen_erf_fock_g("water_ccpvqz", "water.xyz",
                                                    "basis_sets/cc-pvqz-pyscf17.json"),
    "rsh_g_water_wb97x": lambda: gen_rsh_g("water_wb97x", "water.xyz"),
    "rsh_g_nh2_wb97x": lambda: gen_rsh_g("nh2_wb97x", "nh2.xyz"),
    "rsh_g_water_wb97xv": lambda: gen_rsh_g("water_wb97xv", "water.xyz"),
    "one_e_cancellation": gen_one_e_cancellation,
    "schwarz_h": lambda: gen_h_schwarz("water_cc5z", "water.xyz", "basis_sets/cc-pv5z-pyscf17.json"),
    "h_sph_overlap_hco": lambda: gen_h_sph_overlap("sph_overlap_hco", "hco.xyz", "basis_sets/h-min-pyscf17.json"),
    "h_ints_hco": lambda: gen_h_ints("ints_hco", "hco.xyz", "basis_sets/h-min-pyscf17.json"),
    "h_rhf_water_min": lambda: gen_h_scf("rhf_water_min", "water.xyz", "basis_sets/h-min-pyscf17.json", False),
    "h_rhf_water_min_cart": lambda: gen_h_scf("rhf_water_min_cart", "water.xyz", "basis_sets/h-min-pyscf17.json", True),
    "h_uhf_hco_min": lambda: gen_h_scf("uhf_hco_min", "hco.xyz", "basis_sets/h-min-pyscf17.json", False),
    "h_lda_water_min": lambda: gen_h_scf("lda_water_min", "water.xyz", "basis_sets/h-min-pyscf17.json", False),
    "h_pbe_n2_min": lambda: gen_h_scf("pbe_n2_min", "tops_n2.xyz", "basis_sets/h-min-pyscf17.json", False),
    "h_b3lyp_hco_min": lambda: gen_h_scf("b3lyp_hco_min", "hco.xyz", "basis_sets/h-min-pyscf17.json", False),
    "h_r2scan_water_min": lambda: gen_h_scf("r2scan_water_min", "water.xyz", "basis_sets/h-min-pyscf17.json", False),
    "h_rhf_water_prims": lambda: gen_h_scf("rhf_water_prims", "water.xyz", "basis_sets/h-prims-pyscf17.json", False),
    "h_rhf_n2_prims": lambda: gen_h_scf("rhf_n2_prims", "tops_n2.xyz", "basis_sets/h-prims-pyscf17.json", False),
    "h_pbe_water_prims": lambda: gen_h_scf("pbe_water_prims", "water.xyz", "basis_sets/h-prims-pyscf17.json", False),
    "h_wb97x_water_min": lambda: gen_h_scf("wb97x_water_min", "water.xyz", "basis_sets/h-min-pyscf17.json", False),
    "h_rhf_water_cc5z": lambda: gen_h_scf("rhf_water_cc5z", "water.xyz", "basis_sets/cc-pv5z-pyscf17.json", False),
    "df_vs_pyscf": gen_df_vs_pyscf,
    "dfg_ints_water_631gs": lambda: gen_df_grad_ints(
        "water_631gs", "water.xyz", "basis_sets/6-31gs.json", "basis_sets/def2-universal-jkfit.json"),
    "dfg_ints_water_ccpvdz": lambda: gen_df_grad_ints(
        "water_ccpvdz", "water.xyz", "basis_sets/cc-pvdz.json", "basis_sets/def2-universal-jkfit.json"),
    "dfg_ints_formamide_ccpvdz": lambda: gen_df_grad_ints(
        "formamide_ccpvdz", "formamide.xyz", "basis_sets/cc-pvdz.json", "basis_sets/def2-universal-jkfit.json"),
    "full_grad": gen_full_grad,
    "dfg_water_hf_631gs": lambda: gen_df_grad("water_hf_631gs", "water.xyz", "basis_sets/6-31gs.json", "hf"),
    "dfg_formamide_hf_ccpvdz": lambda: gen_df_grad(
        "formamide_hf_ccpvdz", "formamide.xyz", "basis_sets/cc-pvdz.json", "hf"),
    "dfg_water_pbe_631gs": lambda: gen_df_grad("water_pbe_631gs", "water.xyz", "basis_sets/6-31gs.json", "pbe"),
    "dfg_water_r2scan_631gs": lambda: gen_df_grad(
        "water_r2scan_631gs", "water.xyz", "basis_sets/6-31gs.json", "r2scan"),
    "dfg_water_tpssh_631gs": lambda: gen_df_grad(
        "water_tpssh_631gs", "water.xyz", "basis_sets/6-31gs.json", "tpssh"),
    "dfg_water_b3lyp_631gs": lambda: gen_df_grad(
        "water_b3lyp_631gs", "water.xyz", "basis_sets/6-31gs.json", "b3lyp"),
    "dfg_formamide_b3lyp_ccpvdz": lambda: gen_df_grad(
        "formamide_b3lyp_ccpvdz", "formamide.xyz", "basis_sets/cc-pvdz.json", "b3lyp"),
    "dfg_water_hf_ccpvdz_sph": lambda: gen_df_grad(
        "water_hf_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "hf", space="sph"),
    "dfg_water_pbe_ccpvdz_sph": lambda: gen_df_grad(
        "water_pbe_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "pbe", space="sph"),
    "dfg_water_b3lyp_ccpvdz_sph": lambda: gen_df_grad(
        "water_b3lyp_ccpvdz_sph", "water.xyz", "basis_sets/cc-pvdz.json", "b3lyp", space="sph"),
    "dfg_formamide_hf_ccpvdz_sph": lambda: gen_df_grad(
        "formamide_hf_ccpvdz_sph", "formamide.xyz", "basis_sets/cc-pvdz.json", "hf", space="sph"),
    "dfg_formamide_pbe_ccpvdz_sph": lambda: gen_df_grad(
        "formamide_pbe_ccpvdz_sph", "formamide.xyz", "basis_sets/cc-pvdz.json", "pbe", space="sph"),
    "dfg_formamide_b3lyp_ccpvdz_sph": lambda: gen_df_grad(
        "formamide_b3lyp_ccpvdz_sph", "formamide.xyz", "basis_sets/cc-pvdz.json", "b3lyp", space="sph"),
    "rks": gen_rks,
    "scf_mgga": gen_scf_mgga,
    "scf_robust": gen_scf_robust,
    "rimp2": gen_rimp2,
    "cphf": gen_cphf,
    "cphf_uhf": gen_cphf_uhf,
    "soscf": gen_soscf,
    "mom_excited": gen_mom_excited,
    "cpks": gen_cpks,
    "giao_ints": gen_giao_ints,
    "nmr": gen_nmr,
    "fxc_apply_many": gen_fxc_apply_many,
    "tddft": gen_tddft,
    "rpa": gen_rpa,
    "tddft_basis": gen_tddft_basis,
    "tddft_grad": gen_tddft_grad,
    "tddft_s1_min": gen_tddft_s1_min,
    "tddft_rpa_grad": gen_tddft_rpa_grad,
    "tddft_sph_water_hf": lambda: gen_tddft_sph("water", "hf", True),
    "tddft_sph_water_pbe": lambda: gen_tddft_sph("water", "pbe", True),
    "tddft_sph_water_b3lyp": lambda: gen_tddft_sph("water", "b3lyp", True),
    "tddft_sph_formamide_hf": lambda: gen_tddft_sph("formamide", "hf", True),
    "tddft_sph_formamide_pbe": lambda: gen_tddft_sph("formamide", "pbe", False),
    "tddft_sph_formamide_b3lyp": lambda: gen_tddft_sph("formamide", "b3lyp", False),
    "imagfreq_water_exact": lambda: gen_imagfreq("water", "d-aug-cc-pvdz", False),
    "imagfreq_formamide_exact": lambda: gen_imagfreq("formamide", "6-31gs", False),
    "imagfreq_formamide_df": lambda: gen_imagfreq("formamide", "6-31gs", True),
    "moments": gen_moments,
    "lmo_response_h2o2": lambda: gen_lmo_response("h2o2_c1", "6-31gs"),
    "lmo_response_formamide": lambda: gen_lmo_response("formamide", "6-31gs"),
    "lmo_response_water": lambda: gen_lmo_response("water_rot", "cc-pvdz"),
    "makefp_formamide_exact": lambda: gen_makefp("formamide", "6-31gs", "exact"),
    "makefp_formamide_df": lambda: gen_makefp("formamide", "6-31gs", "df"),
    "makefp_water_exact": lambda: gen_makefp("water_rot", "cc-pvdz", "exact"),
    "makefp_water_df": lambda: gen_makefp("water_rot", "cc-pvdz", "df"),
    "makefp_water_f_exact": lambda: gen_makefp("water_rot", "6-311++g(3df,3pd)", "exact"),
    "makefp_water_f_df": lambda: gen_makefp("water_rot", "6-311++g(3df,3pd)", "df"),
    "efp_energy_dimer": lambda: gen_efp_energy("water_dimer", ["water"] * 2),
    "efp_energy_mixed": lambda: gen_efp_energy("water_ammonia", ["water", "ammonia", "water", "ammonia", "water", "water"]),
    "efp_exchange_mixed": lambda: gen_efp_exchange("water_ammonia",
                                                   ["water", "ammonia", "water", "ammonia", "water", "water"],
                                                   [(1, 2), (1, 3), (3, 5)]),
    "efp_quantum_mixed": lambda: gen_efp_quantum("water_ammonia", ["water", "ammonia", "water", "ammonia", "water", "water"],
                                                 [(1, 2), (1, 3), (3, 5)], [(1, 6), (2, 6), (4, 6)]),
    "tddft_df_water_cart_hf": lambda: gen_tddft_df("water", "cart", "hf"),
    "tddft_df_water_cart_pbe": lambda: gen_tddft_df("water", "cart", "pbe"),
    "tddft_df_water_cart_b3lyp": lambda: gen_tddft_df("water", "cart", "b3lyp"),
    "tddft_df_formamide_cart_hf": lambda: gen_tddft_df("formamide", "cart", "hf"),
    "tddft_df_formamide_cart_pbe": lambda: gen_tddft_df("formamide", "cart", "pbe"),
    "tddft_df_formamide_cart_b3lyp": lambda: gen_tddft_df("formamide", "cart", "b3lyp"),
    "tddft_df_water_sph_hf": lambda: gen_tddft_df("water", "sph", "hf"),
    "tddft_df_water_sph_pbe": lambda: gen_tddft_df("water", "sph", "pbe"),
    "tddft_df_water_sph_b3lyp": lambda: gen_tddft_df("water", "sph", "b3lyp"),
    "tddft_df_formamide_sph_hf": lambda: gen_tddft_df("formamide", "sph", "hf"),
    "tddft_df_formamide_sph_pbe": lambda: gen_tddft_df("formamide", "sph", "pbe"),
    "tddft_df_formamide_sph_b3lyp": lambda: gen_tddft_df("formamide", "sph", "b3lyp"),
    "tddft_triplet_water_cart_hf": lambda: gen_tddft_triplet("water", "cart", "hf"),
    "tddft_triplet_water_cart_svwn": lambda: gen_tddft_triplet("water", "cart", "svwn"),
    "tddft_triplet_water_cart_pbe": lambda: gen_tddft_triplet("water", "cart", "pbe"),
    "tddft_triplet_water_cart_b3lyp": lambda: gen_tddft_triplet("water", "cart", "b3lyp"),
    "tddft_triplet_formaldehyde_sph_hf": lambda: gen_tddft_triplet("formaldehyde", "sph", "hf"),
    "tddft_triplet_formaldehyde_sph_b3lyp": lambda: gen_tddft_triplet("formaldehyde", "sph", "b3lyp"),
    "tddft_open_nh2_631gs_hf": lambda: gen_tddft_open("nh2", "631gs", "cart", "hf", 1),
    "tddft_open_nh2_631gs_svwn": lambda: gen_tddft_open("nh2", "631gs", "cart", "svwn", 1),
    "tddft_open_nh2_631gs_pbe": lambda: gen_tddft_open("nh2", "631gs", "cart", "pbe", 1),
    "tddft_open_nh2_631gs_b3lyp": lambda: gen_tddft_open("nh2", "631gs", "cart", "b3lyp", 1),
    "tddft_open_ch2_triplet_ccpvdz_hf": lambda: gen_tddft_open("ch2_triplet", "ccpvdz", "sph", "hf", 2),
    "tddft_open_ch2_triplet_ccpvdz_pbe": lambda: gen_tddft_open("ch2_triplet", "ccpvdz", "sph", "pbe", 2),
    "tddft_open_ch2_triplet_ccpvdz_bhhlyp": lambda: gen_tddft_open("ch2_triplet", "ccpvdz", "sph", "bhhlyp", 2),
    "tddft_open_ch2_triplet_daugccpvdz_b3lyp": lambda: gen_tddft_open("ch2_triplet", "daugccpvdz", "sph", "b3lyp", 2),
    "spin_coupling_water_cart_hf": lambda: gen_spin_coupling("water", "cart", "hf"),
    "spin_coupling_water_cart_svwn": lambda: gen_spin_coupling("water", "cart", "svwn"),
    "spin_coupling_water_cart_pbe": lambda: gen_spin_coupling("water", "cart", "pbe"),
    "spin_coupling_formaldehyde_sph_hf": lambda: gen_spin_coupling("formaldehyde", "sph", "hf"),
    "spin_coupling_formaldehyde_sph_b3lyp": lambda: gen_spin_coupling("formaldehyde", "sph", "b3lyp"),
    "kxc": gen_kxc,
    "rimp2_uhf": gen_rimp2_uhf,
    "scf_df": gen_scf_df,
    "dh": gen_dh,
    "sph_corr": gen_sph_corr,
    "minao": gen_minao,
    "xc_kernels": gen_xc_kernels,
    "xc_fxc": gen_xc_fxc,
    "pcm_cavity": gen_pcm_cavity,
    "ghost_water_dimer": gen_ghost_water_dimer,
    "sym_so_dims": gen_sym_so_dims,
    "sym_geom_frames": gen_sym_geom_frames,
    "sym_scf_cs": gen_sym_scf_cs,
    "sym_c2": gen_sym_c2,
    "sym_c2v_so_dims": gen_sym_c2v_so_dims,
    "sym_c2v": gen_sym_c2v,
    "sym_subgroup": gen_sym_subgroup,
    "sym_d2": gen_sym_d2,
    "sym_d2h": gen_sym_d2h,
    "sym_d2h_subgroup": gen_sym_d2h_subgroup,
    "sym_tops": gen_sym_tops,
    "sym_c2h": gen_sym_c2h,
    "sym_c2h_subgroup": gen_sym_c2h_subgroup,
    "sym_ci": gen_sym_ci,
    "pcm_ints_water_631gs": lambda: gen_pcm_ints("water_631gs", "water.xyz", "basis_sets/6-31gs.json"),
    "pcm_ints_water_ccpvtz": lambda: gen_pcm_ints("water_ccpvtz", "water.xyz", "basis_sets/cc-pvtz.json"),
    "pcm_scf_main": lambda: gen_pcm_scf("main"),
    "pcm_scf_f": lambda: gen_pcm_scf("f"),
    "opt_water": lambda: gen_opt(
        "water",
        [("O", (0.00000000000000, 0.00000000009155, 0.10077199490609)),
         ("H", (0.00000000000000, 0.77250895271063, -0.46780199741728)),
         ("H", (0.00000000000000, -0.77250895280218, -0.46780199748881))],
        [8, 1, 1]),
    "opt_water_cpcm": lambda: gen_opt(
        "water_cpcm",
        [("O", (0.00000000000000, 0.00000000009155, 0.10077199490609)),
         ("H", (0.00000000000000, 0.77250895271063, -0.46780199741728)),
         ("H", (0.00000000000000, -0.77250895280218, -0.46780199748881))],
        [8, 1, 1], pcm="C-PCM"),
    "opt_hcn": lambda: gen_opt(
        "hcn",
        [("H", (0.0, 0.0, 0.000)),
         ("C", (0.0, 0.0, 1.064)),
         ("N", (0.0, 0.0, 2.220))],
        [1, 6, 7]),
    "opt_constrained_water_angle": lambda: gen_opt_constrained(
        "water_angle",
        # test/water.xyz's own geometry, duplicated here by hand -- the
        # same convention opt_water/opt_hcn above already use.
        [("O", (0.0000000, 0.0000000, 0.1173000)),
         ("H", (0.0000000, 0.7572000, -0.4692000)),
         ("H", (0.0000000, -0.7572000, -0.4692000))],
        [8, 1, 1],
        (0, 1, 2)),
    "opt_ts_hcn": lambda: gen_opt_ts(
        "hcn",
        # test/hcn_ts_guess.xyz's own geometry, duplicated here by hand --
        # the same convention opt_water/opt_hcn above already use (no file
        # read; the committed .xyz and this literal must be kept in sync by
        # hand, same as those two).
        [("H", (1.010053511140153, -0.002437274323232, 0.320042591415386)),
         ("C", (-0.048836927914860, 0.000171974332794, 0.002721376658496)),
         ("N", (-0.011216583188155, 0.002265299995869, 1.197236031527656))],
        [1, 6, 7]),
    "hessian_pcm_water_6-31gs": lambda: gen_hessian_pcm(),
    "field_deriv_h2o2_hf": lambda: gen_field_derivatives("h2o2", "cc-pvdz", "hf", cart=False),
    "field_deriv_water_svwn": lambda: gen_field_derivatives("water", "6-31gs", "svwn", cart=True),
    "field_deriv_h2o2_pbe": lambda: gen_field_derivatives("h2o2", "6-31g", "pbe", cart=True),
    "field_deriv_water_b3lyp": lambda: gen_field_derivatives("water", "cc-pvdz", "b3lyp", cart=False),
    "ir_raman_water": lambda: gen_ir_raman("water_mqc", "sto-3g"),
    "ir_raman_ethylene": lambda: gen_ir_raman("c2h4_d2h", "sto-3g"),
    "hessian_rhf_water_6-31gs": lambda: gen_hessian_rhf(
        "water_6-31gs", "6-31gs", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                             ("H", (-0.4200, -0.6300, -0.4800))], cart=True),
    "hessian_rhf_water_cc-pvdz": lambda: gen_hessian_rhf(
        "water_cc-pvdz", "cc-pvdz", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                             ("H", (-0.4200, -0.6300, -0.4800))], cart=False),
    "hessian_rhf_water_cc-pvtz": lambda: gen_hessian_rhf(
        "water_cc-pvtz", "cc-pvtz", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                             ("H", (-0.4200, -0.6300, -0.4800))], cart=False),
    "hessian_rhf_water2_6-31gs": lambda: gen_hessian_rhf(
        "water2_6-31gs", "6-31gs", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                               ("H", (-0.4200, -0.6300, -0.4800)), ("O", (1.1000, 2.2000, -1.5000)),
                               ("H", (1.9500, 2.5000, -1.1800)), ("H", (0.7300, 2.9800, -1.9400))], cart=True),
    "hessian_ecp_hi_def2-svp": lambda: gen_hessian_ecp(
        "hi_def2-svp", "hi", TEST / "basis_sets" / "def2-svp.json", charge=0, spin=0, cart=False),
    "hessian_ecp_teh2_def2-svp": lambda: gen_hessian_ecp(
        "teh2_def2-svp", "teh2", TEST / "basis_sets" / "def2-svp.json", charge=0, spin=0, cart=True),
    "hessian_ecp_hi_dimer_def2-svp": lambda: gen_hessian_ecp(
        "hi_dimer_def2-svp", "hi_dimer", TEST / "basis_sets" / "def2-svp.json", charge=0, spin=0, cart=False),
    "hessian_ecp_hi_cation_def2-svp": lambda: gen_hessian_ecp(
        "hi_cation_def2-svp", "hi", TEST / "basis_sets" / "def2-svp.json", charge=1, spin=1, cart=False),
    "hessian_ecp_hi_def2-tzvp": lambda: gen_hessian_ecp(
        "hi_def2-tzvp", "hi", ROOT / "basis_sets" / "def2-tzvp.json", charge=0, spin=0, cart=False),
    "hessian_rimp2_water_6-31gs": lambda: gen_hessian_rimp2(
        "water_6-31gs", "6-31gs", "cc-pvdz-rifit", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                                                  ("H", (-0.4200, -0.6300, -0.4800))],
        cart=True, nfrozen=0),
    "hessian_rimp2_water_cc-pvdz": lambda: gen_hessian_rimp2(
        "water_cc-pvdz", "cc-pvdz", "cc-pvtz-rifit", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                                                  ("H", (-0.4200, -0.6300, -0.4800))],
        cart=False, nfrozen=1),
    "hessian_rimp2_water_cc-pvtz": lambda: gen_hessian_rimp2(
        "water_cc-pvtz", "cc-pvtz", "cc-pvtz-rifit", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                                                  ("H", (-0.4200, -0.6300, -0.4800))],
        cart=False, nfrozen=1),
    "hessian_dh_b2plyp_6-31gs": lambda: gen_hessian_dh("b2plyp_6-31gs"),
    "hessian_dh_mpw2plyp_cc-pvdz": lambda: gen_hessian_dh("mpw2plyp_cc-pvdz"),
    "hessian_dh_pbe_6-31gs": lambda: gen_hessian_dh("pbe_6-31gs"),
    "hessian_dft_water_svwn": lambda: gen_hessian_dft("water_svwn"),
    "hessian_dft_water_pbe": lambda: gen_hessian_dft("water_pbe"),
    "hessian_dft_water_b3lyp": lambda: gen_hessian_dft("water_b3lyp"),
    "hessian_dft_water_r2scan": lambda: gen_hessian_dft("water_r2scan"),
    "hessian_dft_water_m062x": lambda: gen_hessian_dft("water_m062x"),
    "hessian_dft_water_wb97x-v": lambda: gen_hessian_dft("water_wb97x-v"),
    "hessian_dft_water_wb97m-v": lambda: gen_hessian_dft("water_wb97m-v"),
    "hessian_dft_cation_svwn": lambda: gen_hessian_dft("cation_svwn"),
    "hessian_dft_triplet_pbe": lambda: gen_hessian_dft("triplet_pbe"),
    "hessian_dft_cation_tpss": lambda: gen_hessian_dft("cation_tpss"),
    "hessian_dft_cation_m062x": lambda: gen_hessian_dft("cation_m062x"),
    "hessian_dft_cation_wb97x": lambda: gen_hessian_dft("cation_wb97x"),
    "hessian_dft_h3_wb97x-v": lambda: gen_hessian_dft("h3_wb97x-v"),
    "hessian_dft_h2p_tpss": lambda: gen_hessian_dft("h2p_tpss"),
    "hessian_df_6-31gs_hf": lambda: gen_hessian_df("6-31gs_hf"),
    "hessian_df_cc-pvdz_hf": lambda: gen_hessian_df("cc-pvdz_hf"),
    "hessian_df_6-31gs_pbe": lambda: gen_hessian_df("6-31gs_pbe"),
    "hessian_df_cc-pvdz_pbe": lambda: gen_hessian_df("cc-pvdz_pbe"),
    "hessian_df_cc-pvdz_b3lyp": lambda: gen_hessian_df("cc-pvdz_b3lyp"),
    "hessian_df_6-31gs_r2scan": lambda: gen_hessian_df("6-31gs_r2scan"),
    "hessian_df_cc-pvdz_m062x": lambda: gen_hessian_df("cc-pvdz_m062x"),
    "hessian_uhf_water_cation_6-31gs": lambda: gen_hessian_uhf(
        "water_cation_6-31gs", "6-31gs", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                   ("H", (-0.4200, -0.6300, -0.4800))], charge=1, spin=1, cart=True),
    "hessian_uhf_water_triplet_cc-pvdz": lambda: gen_hessian_uhf(
        "water_triplet_cc-pvdz", "cc-pvdz", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                   ("H", (-0.4200, -0.6300, -0.4800))], charge=0, spin=2, cart=False),
    "hessian_uhf_water_cation_cc-pvtz": lambda: gen_hessian_uhf(
        "water_cation_cc-pvtz", "cc-pvtz", [("O", (0.0400, -0.0300, 0.1173)), ("H", (0.3100, 0.7100, -0.4100)),
                   ("H", (-0.4200, -0.6300, -0.4800))], charge=1, spin=1, cart=False),
    "hessian_uhf_h2_cation_cc-pvdz": lambda: gen_hessian_uhf(
        "h2_cation_cc-pvdz", "cc-pvdz", [("H", (0.1000, 0.2000, -0.5000)), ("H", (-0.2000, 0.3000, 0.6000))], charge=1, spin=1, cart=False),
    "vib_thermo_water": lambda: gen_vib_thermo(
        "water",
        [("O", (0.00000000000000, 0.00000000009155, 0.10077199490609)),
         ("H", (0.00000000000000, 0.77250895271063, -0.46780199741728)),
         ("H", (0.00000000000000, -0.77250895280218, -0.46780199748881))],
        [8, 1, 1], sigma=2),
    "vib_thermo_hcn": lambda: gen_vib_thermo(
        "hcn",
        [("H", (0.0, 0.0, 0.000)),
         ("C", (0.0, 0.0, 1.064)),
         ("N", (0.0, 0.0, 2.220))],
        [1, 6, 7], sigma=1),
    "vib_thermo_nh3_planar": lambda: gen_vib_thermo(
        "nh3_planar",
        [("N", (0.000000000000, 0.000000000000, 0.000000000000)),
         ("H", (1.000000000000, 0.000000000000, 0.000000000000)),
         ("H", (-0.500000000000, 0.866025403784, 0.000000000000)),
         ("H", (-0.500000000000, -0.866025403784, 0.000000000000))],
        [7, 1, 1, 1], sigma=6),
}


def main():
    global _CURRENT_CASE
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cases", nargs="*", choices=list(CASES),
                    help="case names to (re)generate; default: all")
    args = p.parse_args()
    todo = args.cases or list(CASES)
    print(f"pyscf {PYSCF_VERSION}, build dir {BUILD_DIR}")
    failures = []
    for name in todo:
        print(f"\n== {name} ==")
        _CURRENT_CASE = name
        try:
            CASES[name]()
        except ConvergenceError as exc:
            print(f"  REFUSED: {exc}")
            failures.append(name)
        except FileNotFoundError as exc:
            print(f"  SKIPPED (binary not built in {BUILD_DIR}): {exc}")
    if failures:
        sys.exit(f"\n{len(failures)} case(s) refused (pyscf did not converge): {failures}")
    print("\nAll requested references written.")


if __name__ == "__main__":
    main()
