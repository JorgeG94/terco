# Command-line program

The CMake build also makes a `terco` program (`-DTERCO_BUILD_APP=OFF`
skips it). It reads an xyz file and runs an SCF, in the spirit of xtb; the
same run can also be written as a TOML file (see {doc}`input`).

```sh
terco --help               # every flag, grouped as below
terco --help opt           # the --opt-* geometry-optimisation flags
```

A basis name (`-b def2-svp`) is looked up as `<name>.json` in each
directory of `$TERCO_BASIS_PATH`, then in `share/terco/basis_sets` under
the install prefix. The exit status is 0 on success, 1 on an error or a
refused request, and 2 if the SCF, a `--riccsd` iteration or an `--opt` did not
converge.

Every flag below is `terco --help`'s own text, copied verbatim (the code
names are set in code font); the
examples were run against a CPU (gfortran) build with `test/`'s own
molecules and basis sets, and each one reproduced the output shown.

## Molecule and basis

| Flag | Meaning |
|---|---|
| `geometry` (positional) | molecule in xyz format, Angstrom (or a TOML input file) |
| `-b, --basis` | basis set: a BSE JSON file, or a name in `$TERCO_BASIS_PATH` then the installed basis sets (`def2-svp`) |
| `--ecp` | effective core potential, looked up like `--basis`; `--grad`, `--opt` and `--hessian` (finite differences of the analytic gradient) carry its derivative for HF, DFT and RI-MP2, for basis functions up to f (not g and higher), and an excited-state (TDDFT) gradient is refused |
| `-c, --chrg` | molecular charge (default: a `.CHRG` file here, else 0) |
| `-u, --uhf` | number of unpaired electrons (default: a `.UHF` file here, else 0 or 1 by electron count) |
| `--cart` | Cartesian AOs even when the basis is defined spherical |
| `--lindep` | linear-dependence threshold on the normalised overlap's eigenvalues (1e-8) |

```sh
terco water.xyz                              # RHF/def2-SVP from a SAD guess
```

## DFT

| Flag | Meaning |
|---|---|
| `-f, --func` | `hf` (default) or a functional name -- see `terco --help` for the full list, or {doc}`functionals` |
| `--grid` | DFT integration grid level (3) |
| `--nlc-grid` | grid level for VV10 nonlocal correlation, e.g. `wb97x-v` (1) |

```sh
terco water.xyz -b cc-pvdz -f pbe0           # RKS/PBE0
terco oh.xyz -u 1 -f b3lyp                   # UHF/B3LYP doublet
```

## SCF convergence

| Flag | Meaning |
|---|---|
| `--iterations` | maximum SCF iterations (100) |
| `--econv` | energy convergence, Eh (1e-10) |
| `--gconv` | convergence on the DIIS commutator norm \|FDS-SDF\| (1e-5) |
| `--diis` | DIIS subspace size (10) |
| `--adiis` | ADIIS before CDIIS, for an SCF stuck near 1e-2 |
| `--level-shift`, `--damp`, `--damp-steps`, `--diis-start` | the damped-start schedule before DIIS takes over |
| `--soscf`, `--soscf-start` | second-order SCF hand-off from DIIS (RHF only) |
| `--mom`, `--level-shift-until` | maximum overlap occupation; keep the level shift on through DIIS |
| `--gdm`, `--gdm-start`, `--gdm-max-rotation` | geometric direct minimisation (L-BFGS over orbital rotations) in place of DIIS near convergence, for stalled SCFs; refused with `--soscf` |
| `--thresh` | integral screening threshold (1e-12) |
| `--incremental` / `--no-incremental` | incremental Fock build (on by default; refused with `--df`) |

## Point-group symmetry

Off by default. See {doc}`theory` for the method and {doc}`output` for what a
symmetric run prints.

| Flag | Meaning |
|---|---|
| `--symmetry` | `off` (the default); `on` or `auto`: the largest Abelian group of the molecule (D2h or a subgroup; tops, linear molecules and atoms use their Abelian subgroup), results reported in your input frame, and a path the symmetric SCF does not support runs in C1 with one log line saying why; or a group name (`C2v`, `D2h`, ...), which must be the detected group or a subgroup of it, reports the standard frame of the group and refuses those paths |
| `--symmetry-tol` | geometry tolerance for the detection, Bohr (1e-5); an error with `--symmetry off` |
| `--irrep-nelec` | electrons per irrep, e.g. `A'=6,A"=4` (restricted: even counts) or `A'=4/3,A"=3/3` (alpha/beta); unlisted irreps hold none. Makes an `on`/`auto` request strict. A gradient is refused for occupations that are not the aufbau ones. Default: aufbau |
| `--sym-skeleton` / `--no-sym-skeleton` | force the skeleton build (Fock matrix and four-centre gradient from the orbit representatives of the integral quartets) or the full build; the result is the same to round-off. Without either, a size rule chooses: the skeleton build when the molecule has at least two atoms per symmetry-inequivalent atom. Needs a group other than C1; density fitting and several ranks take the full build |

`--opt`, `--hessian`, `--rimp2`, `--riccsd`/`--riccsd-t`, `--df`, `--pcm`, `--soscf`, `--mom`,
`--gdm`, `--fukui`, `--restart` and more than one MPI rank are not supported
with symmetry: `--symmetry on` runs them in C1, a named group refuses them.

```sh
terco water.xyz -b 6-31gs --symmetry on --grad       # C2v, input frame
terco water.xyz -b 6-31gs --symmetry C2v             # standard frame of C2v
```

## Density fitting

| Flag | Meaning |
|---|---|
| `--df` | density-fitted J and K (restricted; Cartesian or spherical, as the basis is tagged) |
| `--jkfit` | fitting basis for `--df` (`def2-universal-jkfit`) |

```sh
terco water.xyz -b def2-svp -f pbe0 --df --grad   # the DF gradient follows the basis' own spherical/Cartesian tag
```

## Gradients, Hessian, geometry optimisation

| Flag | Meaning |
|---|---|
| `--grad` | analytic nuclear gradient after the SCF |
| `--grad-grid-response`, `--no-grad-grid-response` | Kohn-Sham `--grad` with the grid response (the default: the exact derivative of terco's own energy, whose grid moves with the nuclei) or without it (Pulay terms only, pyscf's default; about 1e-5 Eh/Bohr away on water PBE). No effect for Hartree-Fock; a warning for the RI-MP2/double-hybrid gradient (it always differentiates the grid) and the TDDFT gradient (`--[no-]tddft-grid-response`); with `--opt` or `--hessian` the Pulay-only gradient is not the derivative of the energy, so leave it on there (warned). Giving both is refused |
| `--polarizability` | static dipole polarizability (CPHF, or CPKS for a restricted `--func`) at the converged SCF, written to `--json` under `"polarizability"` (the 3x3 tensor and its isotropic value, a.u.). Refused at input with a spherical basis (add `--cart`), `--rimp2` or a double hybrid, `--riccsd`, `--df`, `--pcm`, a named `--symmetry` group, an unrestricted functional or more than one rank |
| `--hessian` | finite-difference Cartesian Hessian, then harmonic frequencies and RRHO thermochemistry |
| `--step` | `--hessian`'s displacement, Bohr (0.005) |
| `--temperature`, `--pressure`, `--symmetry-number`, `--masses` | `--hessian`'s thermochemistry inputs |
| `--opt` | optimise the geometry with DL-FIND (needs a `-DTERCO_ENABLE_DLFIND=ON` build; see {doc}`install`) |
| `--opt-freq` | `--opt` followed by `--hessian` at the optimised geometry |

`--opt` and its `--opt-*` sub-options (coordinates, algorithm, constraints,
NEB, basin-hopping/genetic global search, ...) are listed by
`terco --help opt`; they are unchanged by this release and not duplicated
here.

```sh
terco water.xyz -b def2-svp -f wb97x-v --grad
```

## TDDFT / TDHF excited states

| Flag | Meaning |
|---|---|
| `--tddft` | singlet excitation energies, oscillator strengths and (RPA) \|\|Y\|\|^2 after the SCF (closed-shell RHF/RKS; LDA, GGA and global-hybrid functionals) |
| `--tddft-roots` | roots wanted (3) |
| `--tddft-root` | the root `--grad` and `--opt` follow, from 1 (1) |
| `--tddft-approx` | `tda` (the default; CIS for Hartree-Fock) or `rpa` (TDHF / Casida) |
| `--tddft-spin` | `singlet`; `triplet` is refused |
| `--tddft-tol`, `--tddft-iterations` | Davidson residual norm (1e-8) and iteration limit (50) |
| `--tddft-missed-root-iterations` | iterations after the probe that still iterate candidate Ritz pairs, the missed-root guard (0, the default: none is iterated and they are reported open, naming this option; 24 recovers a root the guesses miss, at about twice the wall time on 40 waters; `--grad` and `--opt`, which follow a root by index, use 24 unless this is given) |
| `--tddft-cpks-tol` | residual norm of the gradient's Z-vector (1e-9) |
| `--tddft-sweep` | roots sharing a pass over the integral derivatives (a tuning knob) |
| `--tddft-density-screen`, `--no-tddft-density-screen` | screen the excited-state matvec's integrals by the trial densities (the default), or not: the same roots to the integral threshold and a slower run, logged as a warning. The gradient's Z-vector never screens this way |
| `--tddft-grid-response`, `--no-tddft-grid-response` | Kohn-Sham gradient with (the default) or without the grid response |
| `--tddft-gap-warn` | `--opt` warning distance to another root, Eh (0.005; 0 switches it off) |
| `--tddft-strict-root` | `--opt` stops with an error when the followed root's dominant orbital pair changes, instead of warning |

If the log warns that the missed-root check left candidates not converged and
the result matters, rerun with `--tddft-missed-root-iterations 24`: it costs
about twice the wall time and recovers a root the starting guesses do not reach.
The input reference explains when this happens and what the warning means.

`--grad` with `--tddft` is the gradient of E_SCF + omega of the target root, and
`--opt` optimises that state's geometry. The grid response is on by default: the
exact derivative of terco's energy, whose grid moves with the nuclei. Without it
(`--no-tddft-grid-response`) the gradient is pyscf's, Pulay terms only. The
optimiser follows a root number: it warns when another root comes within
`--tddft-gap-warn` of it, or when its dominant orbital pair changes, since a
crossing would switch the surface (solve one root more than the one followed to
watch the one above it). With `--tddft-strict-root` a change of that pair stops the
run (the last accepted geometry is written) instead of warning; a swap of two
states with the same dominant pair is not seen either way. The JSON `optimization`
block counts both warnings (`tddft_state_changes`, `tddft_gap_warnings`).

`--opt-init-hessian terco` with `--opt-algorithm nr` or a P-RFO saddle search is
refused with `--tddft`: the excited-state gradient has no Hessian to difference.

Refused before the SCF, with the reason: triplets, an open shell, meta-GGAs,
range-separated hybrids, VV10, double hybrids, an f basis,
`--df` with `--grad` or `--opt` (the energies over a fit are implemented, the gradient
is not yet), `--pcm`, `--rimp2`, `--riccsd`, `--hessian` and more than one rank.

```sh
terco water.xyz -b 6-31gs -f pbe --tddft --tddft-roots 4                 # energies
terco water.xyz -b 6-31g -f pbe --tddft --tddft-root 2 --grad            # gradient of root 2
terco h2co.xyz -b 6-31g --tddft --tddft-root 1 --opt                     # S1 geometry (CIS)
```

## Fukui / charge analysis

| Flag | Meaning |
|---|---|
| `--charges` | atomic charge analysis: `hirshfeld`, `chelpg`, or both as `hirshfeld,chelpg` |
| `--fukui` | condensed Fukui indices (from `hirshfeld` or `chelpg` charges; needs a closed-shell neutral) |

```sh
terco water.xyz -b sto-3g --charges hirshfeld,chelpg
```

## PCM solvation

| Flag | Meaning |
|---|---|
| `--pcm` | `cpcm` or `iefpcm` |
| `--eps` | solvent dielectric constant, e.g. `78.3553` for water |

```sh
terco water.xyz -f b3lyp --pcm cpcm --eps 78.3553
```

## RI-MP2

| Flag | Meaning |
|---|---|
| `--rimp2` | RI-MP2 correlation energy after the SCF (restricted or unrestricted; unrestricted refuses more than one rank) |
| `--aux` | auxiliary basis for `--rimp2`, `--riccsd` and `--riccsd-t` (`cc-pvdz-rifit` whatever the orbital basis: give the RI fitting set that matches it) |
| `--frozen` | frozen core orbitals for `--rimp2`, `--riccsd` and `--riccsd-t`; -1, the default, counts them by element (1 per Li-Ne atom, 5 per Na-Ar, ...); 0 correlates all electrons |
| `--aux-block` | auxiliary functions per three-index block for `--rimp2`, `--riccsd` and `--riccsd-t` (default: as many as keep the block under 2 GB) |

```sh
terco water.xyz -b 6-31g --rimp2             # RHF + RI-MP2 (cc-pvdz-rifit)
```

## RI-CCSD and RI-CCSD(T)

The method is the density-fitted one throughout: every name of it, on the
command line, in the input file and in the output, says RI-CCSD.

| Flag | Meaning |
|---|---|
| `--riccsd` | RI-CCSD correlation energy after the SCF (Hartree-Fock, no ECP): a closed shell on RHF, whose ladder and (T) are shared over several ranks, or an open shell (`--uhf N` or an odd electron count) on UHF, on one rank; also reports the RI-MP2 correlation; cannot be combined with `--rimp2`, a functional or `--hessian`; `--grad` adds the gradient of a closed shell (with `--riccsd-t`, the RI-CCSD(T) gradient) and `--opt` optimises on it, below |
| `--riccsd-t` | `--riccsd` followed by the perturbative triples (T): RI-CCSD(T) |
| `--cc-econv` | `--riccsd` energy convergence: \|dE\| between iterations, Eh (1e-8) |
| `--cc-tconv` | `--riccsd` amplitude convergence: the largest amplitude change (1e-6) |
| `--cc-iterations` | maximum `--riccsd` iterations (100); a run that does not converge is reported as such and exits with status 2 |
| `--cc-diis` | `--riccsd` DIIS history length (8, at most 50); 1 switches DIIS off |
| `--cc-ladder` | how `--riccsd` forms the particle ladder: auto (by operation count), assembled or direct; the energy does not depend on it (auto); over several ranks only auto (the half form) is accepted; an open shell has its own chunked ladder and takes auto only |
| `--cc-vv-stream` | whether `--riccsd` streams the fitted (vv\|P) from the host to the device in tiles for the particle ladder: auto (when (vv\|P) is more than a quarter of the free device memory), on or off; on needs the half ladder form (an explicit assembled or direct one is refused) and also makes the vtile (T) stream (vv|P) from the host instead of reading it on the device, off makes it read it on the device; the environment variable `TERCO_RCCSD_VV_STREAM` stands in for auto (`on` only: it forces the streaming of the vtile (T) too); the energy does not depend on it; a closed-shell option: an open shell refuses on |
| `--cc-vv-shared` | whether `--riccsd` keeps ONE host copy of the streamed (vv\|P) per node, in an MPI shared-memory window mapped by the ranks of the node, instead of a private copy on every rank (8 v^2 naux bytes each): auto (when the stream is on and some node has more than one rank), on (needs the stream on and a communicator), split or off; split is on with the rows of the array divided over the nodes of the run: a node holds 8 v^2 naux / nodes bytes, reads the rows of the others with one-sided MPI (`MPI_Get`) as the ladder and the (T) stream them, and keeps the window for the iterations even where (vv\|P) would fit on the devices (on one node it is on); it needs the slab form of the iterations (several ranks, DIIS) and is refused before the build when a node cannot hold its part; auto splits, over several nodes, where a whole copy is more than a quarter of some node's available host memory (MemAvailable), and otherwise shares it, over several ranks of a node, where (vv\|P) does not fit on the device or where the node's host memory (MemAvailable) cannot hold a private copy per rank (a (vv\|P) that fits both is private and mapped before the setups, as without the option); private copies that no node can hold, with no node of several ranks to share one, are refused before the build, naming the bytes; with on, a window is copied out only when (vv\|P) still fits on every device after the build and the hosts hold the copies beside it, else it stays and the slab form reads it; the ranks of a node build it together and deal the work over themselves, and the device (T) copies it out into a private array per rank after a check of the host memory (refused, naming the bytes, where the node cannot hold the copies); Open MPI backs the window with a file in the node's /dev/shm, which must hold 8 v^2 naux bytes (not checked: an allocation the node cannot satisfy ends the run); on without the stream, or without a communicator, keeps a private copy and says so (only an explicit on with the stream explicitly off is refused); the environment variable `TERCO_RCCSD_VV_SHARED` stands in for auto; the energy does not depend on it; a closed-shell option: an open shell refuses on |
| `--cc-gather` | whether a `--riccsd` solve over several ranks that took the slab route gathers its converged t2 onto the ranks: auto (when the memory of every node holds it) or off (the solve ends slabs-only: only the vblock (T) reads the amplitudes); the energy does not depend on it (auto); closed-shell only (an open shell runs on one rank) |
| `--cc-triples` | which routine computes the (T) of `--riccsd-t`: auto (the ijk device routine in a GPU build, the host reference one otherwise; the ijk routine whenever there is more than one rank), reference (host, from the host copies; cross-checks a GPU build) tiled (the device routine over virtual triples, also on the host, slower there), ijk (the device routine over occupied triples, the default in a GPU build) or vtile (the device routine over occupied triples in tiles of virtuals: no array of `v^3`, its device memory is set by the tile width; over several ranks the tiles are dealt to the ranks; where (vv|P) is not on the device, or is in the shared host window, it streams it from the host) or vblock (the device routine over blocks of three virtual tiles and blocks of occupied orbitals: its device memory is set by the tile width `m` and the block width `bo` alone, nothing by the number of ranks, planned as the largest pair the free device memory holds; its units are dealt over the ranks; with `TERCO_RCCSD_T_STORE=on` it reads t2 from the node's amplitude store; for systems where ijk does not fit, and the routine `auto` will pick for them once it is the default there; `auto` still picks ijk, except for the slabs-only state of a slab-route solve, where vblock is the only routine that runs); the energy does not depend on it (auto); an open shell takes auto (its own GEMM routine, on the device in a GPU build and on the CPU otherwise) or reference (small systems) only, tiled, ijk, vtile and vblock being closed-shell routines, and its GEMM routine's tile is what `--cc-triples-budget` sets (2 GiB unset, raised to one triple) |
| `--cc-triples-budget` | memory for the working tile of the (T) routine of `--riccsd-t` that runs, GiB; any positive value. Unset it is 1 for the tiled routine and 2 for the ijk routine. One triple takes 48 o^3 bytes in the tiled routine (o active occupied orbitals) and 24 v^3 bytes in the ijk routine (v virtual orbitals). Only the ijk routine raises its default to one triple when that is more, so its default never refuses; the tiled routine does not, and its 1 GiB default does not hold one triple from o = 282. An explicit budget below one triple of the routine that runs (the ijk one by default in a GPU build and over several ranks; 1 GiB holds one only up to v = 355) makes the (T) step fail after the RI-CCSD has converged, with exit status 1, and the run warns before the iterations; no effect on the reference routine. The tiled routine's repacked amplitudes come on top of its tile. The ijk routine's slice cache is separate, sized by the code and not by the budget (see Memory below). An open shell's GEMM routine (the one auto runs, in every build) defaults to 2 GiB raised to one triple, about 16 v^3 bytes (v the larger virtual count of the two spins: the two frames of a mixed-spin tile); the same warning and failure apply to an explicit budget below one triple |

`--aux`, `--frozen` and `--aux-block` (above) apply to `--riccsd` and
`--riccsd-t` as to `--rimp2`. The auxiliary basis defaults to `cc-pvdz-rifit`
whatever the orbital basis, so give the RI fitting set that matches it
(`-b cc-pvtz --aux cc-pvtz-rifit`).

```sh
terco hirshfeld_water.xyz -b cc-pvdz --riccsd-t                 # RHF + RI-CCSD(T), cc-pvdz-rifit, core counted by element
terco hirshfeld_water.xyz -b cc-pvdz --riccsd --frozen 0        # all electrons correlated, RI-CCSD only
terco hirshfeld_water.xyz -b cc-pvdz --riccsd-t --cc-econv 1e-10 --cc-tconv 1e-8
terco nh2.xyz -b cc-pvdz --uhf 1 --riccsd-t                     # UHF + open-shell RI-CCSD(T), one rank
```

The same from an input file (see `docs/INPUT.md`): `[correlation]
method = "ri-ccsd(t)"`, and the solver settings in a `[riccsd]` table. The
plain names `ccsd` and `ccsd(t)` are refused.

Both criteria must hold for the iteration to stop: the change of the
correlation energy is below `--cc-econv` **and** the largest change of any
amplitude is below `--cc-tconv`. An RI-CCSD that does not converge in
`--cc-iterations` is not an error you can miss: the energy box prints
`RI-CCSD DID NOT CONVERGE` above the last iterate, the SUMMARY block says
`NOT CONVERGED`, `--json` has `"ri-ccsd converged": false` and carries no total
energies, (T) is not run, the library's message is printed, and the exit status
is 2. If the RI-CCSD converged and the (T) step then failed (for example for
device memory), the summary and the JSON keep the RI-CCSD energies, say that (T)
failed and why, and the exit status is 1.

`--riccsd --grad` prints the analytic nuclear gradient of E_RHF + E_RI-CCSD,
and `--riccsd-t --grad` that of E_RHF + E_RI-CCSD(T), frozen core included (the
JSON's `"gradient of"` says `scf energy + ri-ccsd correlation` or `scf energy +
ri-ccsd(t) correlation`). Both need a closed shell, an exact-ERI RHF reference
and one rank (the open-shell RI-CCSD(T) has no gradient), and are refused before
the SCF with `--uhf`, `--pcm`, `--df`,
`--restart` (a save file does not record whether J and K were fitted), more than
one rank and a basis above the derivative kernels' ceilings. Ghost atoms, a
frozen orbital degenerate with a correlated one and device memory that does not
fit are refused after the RI-CCSD. The gradient is as converged as the
amplitudes and the Lambda equations, which share `--cc-tconv`,
`--cc-iterations` and `--cc-diis`, so tighten `--cc-tconv` (and `--gconv`) when
it matters: on water/cc-pVDZ the gradient at the default thresholds is within
1e-8 Eh/Bohr of PySCF's (the (T) one within 1.2e-8).
The RI-CCSD integrals are built again for it and the solver restarts from the
converged amplitudes, which are kept in host memory (o v + o^2 v^2 doubles)
in between. `--aux-block` does not bound the gradient's own three-index blocks;
they are sized from the free device memory. A RI-CCSD that does not converge
gives no gradient, and neither does a `--riccsd-t` run whose (T) failed.

The (T) of the gradient is one reverse pass over the occupied triples, run
before the Lambda equations. `--cc-triples` and `--cc-triples-budget` choose how
the energy's (T) is computed and do not apply to it. It holds more device memory
than the (T) energy (a second copy of several of its arrays and the adjoints of
the integral factors; `trc_rccsd_triples_reverse`'s header lists them) and
refuses, by name, a plan that does not fit.

```sh
terco ccgrad_water.xyz -b cc-pvdz --riccsd --grad --cc-tconv 1e-9
terco ccgrad_water.xyz -b cc-pvdz --riccsd-t --grad --cc-tconv 1e-9
terco ccgrad_water.xyz -b cc-pvdz --riccsd-t --opt
```

`--opt` with `--riccsd` or `--riccsd-t` optimises the geometry on that same
energy and gradient: every step runs the SCF, the RI-CCSD (with its (T)) and the
gradient. It needs what `--grad` needs, checked before the first SCF. A P-RFO
saddle search or `--opt-algorithm nr` also needs `--opt-init-hessian dlfind`,
because terco's own finite-difference Hessian is not implemented for RI-CCSD
(`--hessian` and `--opt-freq` are refused for the same reason). A step whose
RI-CCSD does not converge or whose (T) fails stops the run, after writing the
last accepted geometry and the trajectory.

`--riccsd` is refused, before the SCF, together with `--rimp2` (the MP2
correlation energy is part of its own report), a functional (`-f`), `--grad` or `--opt` with an open shell (or with `--pcm`, `--df`, `--restart`, several ranks),
`--hessian`, a molecule with an effective core potential and a
frozen core (`--frozen`, or the default count by element) that leaves no correlated orbital. An
open shell (`--uhf N`, or an odd electron count) is also refused before the SCF over several ranks, with a
frozen core larger than the beta spin's occupied count, and when one spin would keep no active occupied
orbital while the other keeps two or more (triplet H2, not supported yet). Fewer than two correlated
electrons in all (the H atom; Li or Na with the core frozen) is not refused: every correlation energy is
exactly zero, the run says so in one log line and exits 0. The `--cc-*` options need
`--riccsd` or `--riccsd-t`, and `--cc-triples` and `--cc-triples-budget` need `--riccsd-t`. Over
several ranks `--cc-triples reference` and `tiled` are refused (see below). A named point group
(`--symmetry c2v`) is refused as well, as for `--rimp2`; `--symmetry on` runs in C1 with one line
saying so. A basis with linearly dependent functions
dropped by `--lindep` (`[basis] linear_dependence`) is refused after the SCF,
since the method needs every orbital of the basis: lower the threshold (0 drops
none) or remove the near-duplicate functions. Over a `--pcm` reference the
correlation is computed on the orbitals of the solvated SCF and has no solvent
response of its own (as `--rimp2`); terco warns.

### Several GPUs

`mpiexec -n 4 terco water.xyz -b cc-pvdz --riccsd-t` runs on four ranks, one
rank per GPU (terco binds each rank to its own device; do not put two ranks on
one GPU). Every rank builds the density-fitted integrals: the blocks with an
auxiliary index (`b_ov`, `b_oo`, and `(vv|P)` unless it is streamed) are
replicated, so each GPU holds them as a one-GPU run does; on the slab route below,
the blocks with a virtual pair (`ovov`, `oovv`, `ooov`) are only the rank's own
columns.

With several ranks, a DIIS history of two entries or more (`--cc-diis`, 8 by default) and a
pair-symmetric start (the MP2 start is), the iteration runs on the SLAB ROUTE.
Each rank owns the columns of the last virtual index b, a share of the virtuals
cut evenly, and holds its own columns of everything that has a virtual pair:
t2(i,j,a,b) (`t2own`), the new t2, tau, the DIIS history (each rank keeps its own
segment of the packed vector, so the history is spread over the ranks) and the
ladder's work arrays. No rank holds the whole t2 during the iterations: the
start is formed per rank from its own columns of (ia|jb) and the energy of the
start is summed over the ranks; the DIIS gives each rank its columns directly
(the segment's lower triangle plus its pair transpose, one exchange of o^2 nb nb'
blocks between each pair of ranks); t1 (o v numbers) is broadcast. A start
given by the caller is read from the whole array every rank holds, and the run is
refused, on every rank, if one rank has none or its start is not pair symmetric.

The ladder and the ring terms read the columns of the other ranks through a RING
PASS: each rank sends its own slab to the next rank and takes the previous
rank's, N - 1 times, and each slab it holds is consumed at once, by the rows of
the ring terms and by the half ladder of its own columns (dressed with the
integrals of the visiting slab's columns), before the next shift. Each rank
therefore sends and receives (N - 1) slabs of o^2 v v/N doubles per iteration,
about o^2 v^2 doubles whatever N is, point to point and straight between the
devices when the MPI library takes device buffers (the default on GPU builds
with MPI, `TERCO_MPI_DEVICE=0` forces the host path). `--logger verbose` prints
each rank's ring seconds, bytes and rate per iteration, its ledger of device
arrays at setup, and the step table gains the rows of the transfers (the ring
pass, the DIIS exchange, the sums over ranks) and `ladder wait (idle)`.

When the iterations are over every rank gathers the converged slabs into the
whole t2 on its host (the (T), the properties and the C API read it; the seconds
and bytes are logged), and puts it on its device where it fits. Where it does not
fit the run still succeeds, with the host copy current.

A run is REFUSED, on every rank at once and before the first iteration, when any
rank cannot hold its part: the message names the bytes the rank needs and has
free, the largest items of its ledger and what to do. More ranks shrink every
item that has a virtual pair (the slabs, tau, the history, the ladder's tile and
pass arrays, the visiting buffers, the o^3 v arrays and the integral blocks ovov,
oovv and ooov, which are the rank's own columns, and the o v naux work arrays,
which hold the own columns of N1 and the rows of W); they do not shrink the
replicated `b_ov` and `b_oo` (o v naux, o^2 naux), the o^4 arrays, the one-row
tile of the ladder, the floors of the two work arrays (o^2 naux) or the (vv|P)
rows of the rank (set `--cc-vv-stream` for that, shared on a node, and
`--cc-vv-shared split` to divide them over the nodes). A slab above 2^31-1 elements (two of them, o^2 v v/N
each) is refused with the number of ranks to use; one column of the visiting panel,
o^2 v elements, above it is refused whatever the rank count. `--cc-diis 1` (no DIIS)
selects the older scheme (the first rank holds the whole amplitudes, W, the T1 and
T2 equations and DIIS, and sends them to the others, which share the ladder), which
needs the whole o^2 v^2 arrays on the first rank.

The ladder is summed in another order than one rank sums it, so the RI-CCSD
energy over several ranks agrees with the one-rank value to rounding (about
1e-16 Eh in the checks), not bitwise, and the iteration count is the same. The
multi-rank SCF that precedes it in the CLI differs from a one-rank SCF at about
1e-14 Eh, and so does everything after it. The ladder is cut by its form: only
the half form can be shared, so over several ranks `--cc-ladder auto` ALWAYS takes
the half form, and an explicit `--cc-ladder assembled` or `direct` is refused,
with the reason, on every rank before any integral is built. The (T) energy is
the same on every rank. Output (tables, summary, JSON) comes from the first rank,
and with `--logger verbose` the (T) step lists each rank's triples and seconds.

Only the ijk, vtile and vblock (T) routines share the work. `--cc-triples auto` picks it whenever
there is more than one rank, in a host build too; an explicit `reference` or
`tiled` is refused over several ranks, before any work (`vtile` and `vblock` share the work too: their tiles of virtuals, or units of tile triples, are dealt to the ranks). A failure on one rank (an
allocation, a refused setting) stops all ranks with the reason of the
lowest-numbered rank that met it; it does not leave the others waiting.

### What it is, and what it is not yet

The method, its equations and its limits are described in {doc}`theory`.

Closed-shell RI-CCSD(T): the equations are those of PySCF's `rccsd` and
`ccsd_t` with density-fitted integrals, and the energies are validated against
PySCF's DF-CCSD(T) (water and hydrogen peroxide, cc-pVDZ with
cc-pVDZ-RIFIT: CCSD(T) total energies within 5e-12 Eh when run with
`--econv 1e-13 --gconv 1e-11 --cc-econv 1e-12 --cc-tconv 1e-10`; at the default
thresholds, 1e-8 and 1e-6, the agreement is about 1e-8 Eh).

Today it covers: a restricted Hartree-Fock reference with canonical orbitals,
one GPU per rank (on the slab route the ladder, W, the rings and DIIS of every iteration are shared over ranks, and so is the (T)), no effective core potential, a gradient only without (T) and on one rank (`--riccsd --grad`, above; so no
optimisation or Hessian), no restart of the RI-CCSD itself. The largest
integral array, the `(bc|P)` factors (`v^2 naux` doubles, replicated on every rank unless streamed), is what limits the system size for now.

After a slab-route solve the converged t2 is gathered onto every rank's host (and
the whole `(ia|jb)` and `(ij|ka)` formed) only where the whole arrays can be used and held: not
where o^2 v^2 passes 2^31-1 elements, and not where a node's available host memory does not hold
its ranks' copies. Where it is not gathered the solve still succeeds with its energies, the
amplitudes stay as the ranks' slabs (`t2own`) and rank 0 says so. The (T) of such a run is the vblock
routine only (`--cc-triples vblock`, which `auto` picks there): every rank writes its slab into its
node's one amplitude window (each node ends with `8 o^2 v^2` bytes of host shared memory, `/dev/shm`
under Open MPI, and the slabs travel between nodes in messages of at most 2^30 doubles), the window's
pair symmetry `t2(i,j,a,b) = t2(j,i,b,a)` is tested before it is used, and the (T) reads t2 from it
tile by tile; the `(ij|ka)` rows of a tile come from one GEMM of `b_oo` and `b_ov` on the device, so
no rank holds a whole `o^2 v^2` or `o^3 v` array. A node whose host memory does not hold the window
refuses the (T) on every rank, naming the bytes. The ijk, vtile, tiled and reference routines read the
whole arrays and are refused on that state, with a message that names `--cc-triples vblock`.

The shipped kernels stop at d functions in the orbital basis, so cc-pVTZ needs
`-DTERCO_LMAX=3` (the SCF itself needs it for f functions, and `TERCO_DF_LMAX`
follows it by default). The auxiliary ceiling `TERCO_DF_LMAX_AUX` defaults to
4, so cc-pVDZ with cc-pVDZ-RIFIT works in a default build. Otherwise the run is
refused with, for example, `the orbital basis has l = 3, above this build's
density-fitting ceiling 2 (TERCO_DF_LMAX)`.

Memory, with `o` the active (not frozen) occupied orbitals, `v` the virtual
orbitals and `naux` the auxiliary functions. The RI-CCSD iterations hold, on the
device, the three-index factors `(o^2 + o v + v^2) naux` doubles (`v^2 naux` is the
largest array), the four integral blocks (`oooo`, `ooov`, `oovv`, `ovov`), the
intermediates and the amplitude update, the DIIS history `2 diis (o v + o^2 v^2)`
doubles (`diis` is `--cc-diis`; half of it when the amplitudes are pair symmetric,
which they are in every production run) and about 1.2 GB of ladder scratch. They no
longer hold the dense `(ia|bc)` block (`o v^3` doubles). The total is
`14.8 o^2 v^2 + (o^2 + o v + v^2) naux + 2 diis (o v + o^2 v^2)` doubles plus the
ladder scratch, **with a gap: the coefficient 14.8 was fitted when the `o v^3` block
still existed and has not been re-derived since it was removed, so the formula
may be off by an unknown amount (the old formula with `+ o v^3` gave 4.4 GB for o 25,
v 130, naux 630)**. The (T) step adds, by routine:

- ijk (the default in a GPU build and over several ranks): `2 (v + o) v o^2` doubles
  (`tvb` and `tvb2`, that is `2 o^2 v^2 + 2 o^3 v`), the tile `Q` of
  `--cc-triples-budget` (2 GiB by default, `24 v^3` bytes per triple, a triple being
  a fixed occupied triple over all virtuals), a few small arrays that scale with
  the tile, and a cache of integral slices of `8 v^2 (v + o)` bytes each. The cache is not
  part of the budget. On a GPU build it is sized from the free device memory at the
  start of (T): `max(min(0.8 free, free - 2 GiB) - (everything else in this
  list), 0)` bytes, but never fewer than 4 slices and never more than `2 o` (all of
  them), so it can exceed 80 % of the free memory when 4 slices are bigger than
  that. When the free memory is unknown, and always in a host build (where `auto`
  also picks this routine over several ranks), the cache is 16 GiB, clamped to the
  same 4 to `2 o` slices. For o 25, v 130 that is 175 MB for `tvb` and `tvb2` and a
  2 GiB tile, which holds 40 of the 2925 triples.
- tiled: `2 o^2 v^2 + o^3 v` doubles for the repacked amplitudes and `ooov`, the tile
  `W` of `--cc-triples-budget` (1 GiB by default, `48 o^3` bytes per triple of
  virtuals) and a dense `(ia|bc)` copy of `o v^3` doubles that it builds from the
  factors on entry and frees on exit (439 MB at o 25, v 130).
- vtile: `(v + o) v o^2` doubles for `tvb`, `v naux o` for the occupied factor rows, `o^2 v naux m` for
  `Y` (the largest array, `m` the tile width in virtuals), `2 o v m (v + o)` for the integral slices,
  `9 v^2 m T` for the slabs of a group of `T` (24 by default) occupied triples and a few small ones: no array
  of `v^3`. `--cc-triples-budget` is the whole of it; unset, the largest `m` that fits 80 % of the free
  device memory (at least 2 GiB short of all of it; 16 GiB on the host) is taken. For o 24, v 1002, naux 1968
  that is 17.1 GB at `m = 1` and 28.5 GB at `m = 2`, against 66.6 GB for ijk.
- vblock: the device memory depends on the tile width `m` and the occupied block `bo` only, and on no
  number of ranks: `o^2 v m + 3 (v + o) m o^2 + 3 v m naux + 6 o m^2 (v + o) + o v m^2 + 3 o m naux + 9 o^2 m^2 +
  36 bo^3 m^3 + m^2 bo^3` doubles (`o^3 m` more on the store route), no array of `v^3`, `o^2 v^2` or `v^2 naux`.
  The planner takes the largest pair that fits 80 % of the free device memory (at least 2 GiB short of all of
  it) and maximises `min(m, 64)^2 min(bo, 16)`, because its product GEMMs run at a rate that grows with both
  (V100, o 42, v 1590, naux 3328: 0.74 TFLOP/s at `m, bo` = 16, 4; 2.47 at 24, 4; 3.08 at 32, 4; 5.97 at 32, 8; 7.1 for a
  large square DGEMM). That system takes 5.5 GB at 16, 4 and 35.6 GB at 48, 8.
  `--cc-triples-budget` is the whole plan and replaces the share of the free memory.
- reference (host only): no tile; it holds the host copy of the `(ia|bc)` block.

In a GPU build the host keeps a copy of the same arrays; in a host (CPU) build this
is all host memory.

One measured data point (adenine, cc-pVDZ with cc-pVDZ-RIFIT, frozen core: 25
active occupied, 130 virtual, 630 auxiliary functions; one V100, untuned): 0.43
s per RI-CCSD iteration, 15 iterations, 13.3 s for (T).

The (T) step has five routines. The ijk one (`--cc-triples ijk`) is the device routine over
occupied triples, the default in a GPU build; it, the vtile one and the vblock one share the work over ranks;
it also runs on the host. The tiled one (`tiled`) is the device routine over virtual triples; it also runs on
the host, more slowly there. `--cc-triples-budget` sizes the tile of either (their triples differ in
size, see the option). The reference one runs on the host from the host copies and has no budget; a
GPU build can be forced to it with `--cc-triples reference` to cross-check. The vtile one
(`--cc-triples vtile`) is the ijk routine's quantity computed in tiles of the smallest virtual index, so
that its memory is set by the tile width and not by `v^3`; it costs 2.1 times the flops of ijk at (H2O)12 cc-pVDZ (see its module header), shares
its tiles over ranks, reads (vv|P) on the device when it is there and otherwise (or with `--cc-vv-stream on`) streams it from the host copy or the node's shared window, and is never chosen by `auto`. The vblock one (`--cc-triples vblock`) computes the same quantity in
units of three virtual tiles and blocks of occupied orbitals: its device memory is a function of the two widths
(planned from the free device memory, see above) and of nothing else, it shares its units over ranks, takes (vv|P) from the
device when it is mapped and otherwise from the host array or the node's shared window, and with
`TERCO_RCCSD_T_STORE=on` reads t2 from the node's amplitude store (refused when the amplitudes are not
pair-symmetric). It is the routine for systems where ijk does not fit and will become the default for them; `auto` still
picks ijk, except after a slab-route solve that did not gather t2, where it picks vblock (the only routine
that reads the slabs).
By default (`--cc-triples auto`) a host (CPU) build uses the reference routine, except over several ranks.

`--cc-gather off` makes a solve over several ranks that took the slab route end slabs-only (the converged t2 stays as the
ranks' slabs, not gathered onto every rank; `--cc-triples auto` then picks vblock, the only routine that reads them) even
where the whole arrays would fit, to exercise that ending at an affordable size, for example
`mpiexec -np 2 terco water.xyz --riccsd-t --cc-gather off`. With `--cc-gather off` over several ranks an explicit `--cc-triples ijk` or `vtile` is refused at the command line (unless `--cc-diis 1`, where there is no slab route). Rank 0 logs a line when it forces the ending. `auto` (the default)
keeps the memory verdict; there is no `on`, since a gather the verdict refused cannot be forced, and any other word refuses the
run. With one rank it changes nothing; the energies do not depend on it.

The coupled-cluster work is mostly matrix products, so link a
threaded BLAS and set `OMP_NUM_THREADS`. With NVHPC, `-DTERCO_ENABLE_GPU=OFF
-DTERCO_ENABLE_MULTICORE=ON` builds the host version with `do concurrent`
running on CPU threads (`OMP_NUM_THREADS` or `ACC_NUM_CORES` sets the count).

The `TOTAL ENERGY` line of the energy box and the `"total energy"` key of the
JSON stay the SCF energy, as with `--rimp2`. The correlated totals are the
`TOTAL RI-CCSD ENERGY` and `TOTAL RI-CCSD(T) ENERGY` lines, and
`"ri-ccsd total energy"` and `"ri-ccsd triples total energy"` in the JSON.

## Output and restart

| Flag | Meaning |
|---|---|
| `--json` | also write a JSON summary (see {doc}`output`) |
| `--save-scf` | write the SCF result for a later `--restart` |
| `--restart` | read the SCF result from a `--save-scf` file (molecule, basis and method must match) |
| `-s, --silent` | only the summary: no SCF iterations, timings or guess details |
| `--logger` | log verbosity: `knowledge`, `error`, `warning`, `performance`, `info`, `large_info`, `verbose`, `debug` (`info`) |
| `--version` | print the version and stop |
| `-h, --help` | show the help |

```sh
terco water.xyz --json water.json            # also write a JSON summary
```
