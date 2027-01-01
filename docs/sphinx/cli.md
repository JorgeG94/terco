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
| `--ecp` | effective core potential, looked up like `--basis`; `--grad`, `--opt` and `--hessian` (either `--hessian-method`) carry its derivatives for HF, DFT and RI-MP2, for basis functions up to f (not g and higher), and an excited-state (TDDFT) gradient is refused |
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
| `--grad` | analytic nuclear gradient after the SCF; with `--pcm`, that of the energy in the continuum, also for `--rimp2` and the double hybrids (the charges are those of the reference density) |
| `--grad-grid-response`, `--no-grad-grid-response` | Kohn-Sham `--grad` with the grid response (the default: the exact derivative of terco's own energy, whose grid moves with the nuclei) or without it (Pulay terms only, pyscf's default; about 1e-5 Eh/Bohr away on water PBE). No effect for Hartree-Fock; a warning for the RI-MP2/double-hybrid gradient (it always differentiates the grid) and the TDDFT gradient (`--[no-]tddft-grid-response`); with `--opt` or `--hessian` the Pulay-only gradient is not the derivative of the energy, so leave it on there (warned). Giving both is refused |
| `--polarizability` | static dipole polarizability (CPHF, or CPKS for a restricted `--func`) at the converged SCF, written to `--json` under `"polarizability"` (the 3x3 tensor and its isotropic value, a.u.). Refused at input with a spherical basis (add `--cart`), `--rimp2` or a double hybrid, `--riccsd`, `--df`, `--pcm`, a named `--symmetry` group, an unrestricted functional or more than one rank |
| `--spin-spin-coupling` | indirect nuclear spin-spin coupling constants at the converged closed-shell SCF, **the Fermi-contact term only**, printed in Hz and written to `--json` as `"spin_spin_coupling"` (see [below](#spin-spin-couplings)) |
| `--nmr` | nuclear magnetic shielding tensors with gauge-including atomic orbitals (GIAO), closed-shell Hartree-Fock, LDA, GGA and global hybrids, exact integrals, s, p and d shells, Cartesian or spherical; a table of the isotropic shieldings and anisotropies, and the tensors in `--json` under `"nmr_shielding"` (ppm). Refused before the SCF: an open shell, a meta-GGA, range-separated, VV10 or double-hybrid functional, `--rimp2`, `--riccsd`, `--df`, `--pcm`, `--ecp`, f shells, a named `--symmetry` group, more than one rank |
| `--hessian` | Cartesian Hessian (`--hessian-method`), then harmonic frequencies and RRHO thermochemistry |
| `--ir` | infrared intensities (km/mol) of the harmonic modes; implies `--hessian`. Closed-shell Hartree-Fock and LDA, GGA or global-hybrid Kohn-Sham with exact integrals; anything else (`--uhf`, `--df`, `--pcm`, meta-GGA, range separation, VV10, `--rimp2`, ...) is refused before the SCF |
| `--raman` | static Raman activities (A^4/amu) and depolarisation ratios as well; implies `--ir`, with the same limits. Both go to `--json` under `"vibrational_analysis"` ({doc}`output`); the equations are in {doc}`theory` |
| `--hessian-method` | `fd` (the default): central differences of the analytic gradient, for everything that has one, `--pcm` included. `analytic`: the coupled-perturbed equations, for Hartree-Fock and every functional, restricted or unrestricted, and for the double hybrids and `--rimp2` over a closed-shell reference (Hartree-Fock, or an LDA or GGA with or without global exact exchange; frozen core included). Hartree-Fock and the functionals take `--df` (what the fitted SCF runs: closed shells, no range separation), RI-MP2 and the double hybrids only four-centre integrals. An effective core potential is covered (with f functions in the basis, projected channels up to f: not Ce or the other lanthanides), and so is `--pcm`, whose cavity moves with the atoms, for every method above; one rank (shells up to the build's `TERCO_LMAX`, at most f). With `--df` and exact exchange the host holds four (basis x occupied x auxiliary) tensors. With `--rimp2` or a double hybrid the amplitudes, 8 (active occupied x virtual)^2 bytes, stay on the device; a molecule for which they do not fit is refused. The integration grid is held fixed: against `fd`, whose grid moves, water, H2S and HBr frequencies differ by up to 0.3 cm-1 with PBE and 3 cm-1 with r2SCAN at `--grid 3`. It continues the SCF to a commutator of 1e-7 if it stopped above that. `TRC_HESS_ATOM_BATCH` sets how many atoms' derivative Fock matrices are held at once (default: what the device's free memory holds). The coupled-perturbed solve skips integrals by its trial densities as well; `TRC_HESS_DENSITY_SCREEN=0` turns that off |
| `--step` | `--hessian-method fd`'s displacement, Bohr (0.005) |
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
| `--make-efp` | every number of an effective fragment potential (GAMESS MAKEFP) after a closed-shell Hartree-Fock SCF, exact or `--df`, up to f functions; implies `--cart`, and `--gconv` defaults to 1e-7. `terco geom.xyz --make-efp` is a complete command. It writes `geom.efp` into the current directory, a GAMESS MAKEFP file laid out as metalquicha's, prints two tables and puts every number in `--json` under `"makefp"` |
| `--make-efp3` | the potential that `--efp3` needs: short for `--make-efp --basis def2-tzvpd --df --make-efp-multipoles split --make-efp-shift exact`. Another basis, multipoles or shift given beside it wins. `terco water.xyz --make-efp3` is a complete command; needs a build with f functions for most elements |
| `--make-efp-file` | the potential file's name. The default name replaces only a file that terco wrote; a name given here is always replaced |
| `--make-efp-dispersion` | the dynamic tensors: `all` (the default) or `dipole` (no dipole-quadrupole and quadrupole-quadrupole) |
| `--make-efp-vdw-scale` | innermost layer of the screening grid, in van der Waals radii (0.7) |
| `--make-efp-screen-sweeps` | most sweeps of a screening fit (12, as metalquicha; more change the exponents) |
| `--make-efp-memory` | device memory the response may use, GiB (what is free) |
| `--make-efp-solver` | how the response equations are solved: `auto` (the default) holds the dense matrices when they fit in that memory and is iterative when they do not; `dense` or `iterative` insists. Dense memory grows as (occupied × virtual)², iterative memory as occupied × virtual, so large molecules need the second |
| `--make-efp-tolerance` | relative residual the iterative response stops at (1e-7). The distributed polarizabilities are as accurate as this number; a factor of ten costs about a sixth of the solve |
| `--make-efp-iterations` | iterations after which the iterative response is an error (60) |
| `--make-efp-shift` | how the dipole-quadrupole and quadrupole-quadrupole tensors are moved to the orbitals' centroids. `gamess` (the default) keeps the convention of GAMESS's files, in which an orbital's tensors depend on its distance from the centre of mass. `exact` depends on no origin; `--efp-quantum` and `--efp-refined` were fitted with it |
| `--make-efp-multipoles` | where the distributed multipoles come from. `nearest` (the default) gives each pair of primitives to the expansion point nearest its centre, as GAMESS does. With diffuse functions that rule is unstable: charges of several electrons and useless electrostatics, and terco warns. `split` integrates the diffuse pairs on a grid divided between the points and leaves the rest as it is; use it for any basis with diffuse functions |
| `--efp` | the EFP2 interaction energy of rigid fragments, without an SCF: electrostatics with charge penetration, polarization, exchange repulsion, dispersion (E6, E7, E8) and charge transfer. Takes the potential files, separated by commas: `terco cluster.xyz --efp water.efp,ammonia.efp`. The geometry lists the fragments one after another, each with the atoms of one potential in its order; each must be that potential's own geometry, moved rigidly (to 1e-3 Bohr rms), unless `--efp-fit` is given. A term that a potential lacks the data for is left out for all fragments, with a warning. With `--grad`, also the analytic gradient of moving each rigid fragment (Hartree/Bohr) and of turning it about the mean of its nuclei (Hartree/radian); these are derivatives, the force and torque are minus them. Runs on one rank |
| `--efp-fit` | for molecular dynamics snapshots and other geometries that are not exactly rigid: put each potential where its atoms fit the fragment's best (least rms distance, every atom counting the same). The energy is that of the placed potentials, not of the distorted geometry; the largest and mean misfit are printed. More than 0.5 Bohr rms is refused: another conformer, or its mirror image, needs its own `.efp` file, and of several that match the best fit is taken |
| `--efp-damping` | damping of the induction field, the a of 1 - exp(-a r²)(1 + a r²) in 1/Bohr² (0, none; GAMESS uses 0.6 in clusters); not with `--efp-quantum` or `--efp-refined` |
| `--efp-memory` | device memory for one block of orbital matrices, GiB (a share of what is free). Smaller blocks give the same energy |
| `--efp-quantum` | with `--efp`: compute each close pair of fragments (nearest atoms within twice their van der Waals radii) with Hartree-Fock theory, started from the potentials' frozen orbitals, and add the rest from the potentials: electrostatics of the far pairs, the many-body part of the induction (dipoles and quadrupoles, damped), and a damped dispersion with two fitted numbers. The electrostatics are corrected for correlation with the multipoles of PBE0 densities. More accurate than EFP2 and dearer: a small SCF for each close pair and a Kohn-Sham SCF for each potential. The two numbers were fitted in def2-TZVPD with potentials of `--make-efp-multipoles split --make-efp-shift exact`; use the same. Neutral closed-shell fragments only, no gradient. The basis matters for the induction too: one without diffuse functions makes the fragments too little polarisable. `--efp-damping` does not go with it |
| `--efp-density` | with `--efp`: take the electrostatics from the charge densities of the molecules, fitted with Gaussians, in place of the potentials' multipoles and their fitted screening. The other terms are EFP2's. It needs one PBE0 SCF for each potential file, however many fragments there are; no SCF of a pair. Pairs that do not overlap interact by the multipoles of the same densities. Against CCSD(T), in def2-TZVPD with `--efp-damping 0.6`, the mean absolute error is 0.61 kcal/mol for S22 (0.86 without this option) and 0.55 for S66 (0.67): stacked and mixed dimers gain, hydrogen-bonded ones do not. Neutral closed-shell fragments only, no gradient, not with `--efp-quantum` |
| `--efp3` | the refined energy, short for `--efp files --efp-refined`: `terco cluster.xyz --efp3 water.efp,ammonia.efp`, with files of `--make-efp3` |
| `--efp-refined` | with `--efp`: a more accurate energy at EFP2's cost, still a sum over pairs without an SCF of any. The electrostatics are those of `--efp-density`; the exchange repulsion is between the molecules' PBE0 orbitals, with the whole Hartree-Fock operator of each; the induction has quadrupoles and a damping; the dispersion is damped by the distance. It needs one PBE0 SCF for each potential file. Against CCSD(T) the mean absolute error is 0.61 kcal/mol for S22 (0.86 with EFP2) and 0.32 for S66 (0.67), neither of them in the fit; cyclic dimers of carboxylic acids are 3 kcal/mol too weak. The energy has seven numbers fitted to CCSD(T) energies of other dimers in def2-TZVPD: make the potentials with `--make-efp3`, and terco warns of others; with GAMESS's shift the dispersion and the induction are not the ones fitted. In `"charge-transfer energy"` is also the induction that comes with the overlap. Neutral closed-shell fragments that are not linear, no gradient, not with `--efp-density` or `--efp-quantum` |
| `--efp-fitting-basis` | Coulomb-exchange fitting basis (Basis Set Exchange JSON): or the name of one: for the densities of `--efp-density` and `--efp-refined` (`def2-universal-jkfit` if not given), and for the Fock builds of `--efp-quantum`, several times faster; without it that computes the integrals directly. `def2-universal-jkfit` is the one tested |
| `--tddft` | excitation energies, oscillator strengths and (RPA) \|\|Y\|\|^2 after the SCF (RHF/RKS, and UHF/UKS with `--uhf`; LDA, GGA and global-hybrid functionals) |
| `--tddft-roots` | roots wanted (3) |
| `--tddft-root` | the root `--grad` and `--opt` follow, from 1 (1) |
| `--tddft-approx` | `tda` (the default; CIS for Hartree-Fock) or `rpa` (TDHF / Casida) |
| `--tddft-spin` | `singlet` (the default), `triplet`, `both`: `--tddft-roots` of each, merged by energy, or `flip`: spin-flip TDA from a `--uhf` high-spin reference. Energies only for the last three. The roots of an open shell need no value |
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

A triplet has no Coulomb term and the spin-difference exchange-correlation
kernel; its oscillator strength is zero by spin. If the closed shell is unstable
against spin polarisation (stretched bonds, diradicals; common for Hartree-Fock)
the triplet solve stops and says that the reference is triplet-unstable:
converge an unrestricted reference instead.

With `--uhf` the roots are the spin-conserving ones of the unrestricted
reference. Alpha and beta excitations mix, so a root has no multiplicity (the
spin column says `unrestricted`) and its dominant pair names the spins. The RPA
of a degenerate open shell such as OH has a root at zero, the rotation of the
hole inside the level; it is dropped and the log says so. An unstable reference
stops the solve by name.

`--tddft-spin flip` starts from the high-spin state (a triplet, `--uhf 2`) and
turns one alpha electron into a beta one, which reaches the low-spin states a
single determinant describes badly: open-shell singlets, diradicals, bond
breaking. Energies are relative to the high-spin reference and can be negative.
<S^2> is printed for every root, 0 for a singlet and 2 for the triplet's own
M = 0 component; values in between are spin-contaminated. The kernel is
collinear, so only exact exchange couples the excitations. Use a hybrid with
much of it (BHHLYP, 50%); for a pure functional the roots are orbital-energy
differences, with a warning.

Refused before the SCF, with the reason: `--grad` or `--opt` of a triplet or an open shell, meta-GGAs,
range-separated hybrids, VV10, double hybrids, an f basis,
`--df` with `--grad` or `--opt` (the energies over a fit are implemented, the gradient
is not yet) or with an open shell, core potentials with an open shell, `--pcm`, `--rimp2`, `--riccsd`, `--hessian` and more than one rank.

```sh
terco water.xyz -b 6-31gs -f pbe --tddft --tddft-roots 4                 # energies
terco water.xyz -b 6-31gs -f pbe --tddft --tddft-spin both               # singlets and triplets
terco oh.xyz -b cc-pvdz --uhf 1 --tddft --tddft-approx rpa               # open shell
terco ch2.xyz -b cc-pvdz -f bhhlyp --uhf 2 --tddft --tddft-spin flip     # spin flip from the triplet
terco water.xyz -b 6-31g -f pbe --tddft --tddft-root 2 --grad            # gradient of root 2
terco h2co.xyz -b 6-31g --tddft --tddft-root 1 --opt                     # S1 geometry (CIS)
```

## Spin-spin couplings

```sh
terco water.xyz -b 6-31gs -f b3lyp --spin-spin-coupling --json water.json
```

`--spin-spin-coupling` (TOML: `[driver] spin_spin_coupling = true`) computes the
coupling constant J between every pair of nuclei: one triplet coupled-perturbed solve per
nucleus over the converged closed-shell SCF, for Hartree-Fock and LDA, GGA and
global-hybrid functionals with exact integrals. Of Ramsey's four contributions it has
**the Fermi-contact term only**: most of a coupling that involves hydrogen, but the
missing spin-dipole and spin-orbit terms matter with fluorine or a multiple bond between
heavy atoms. An open shell, `--df`, `--pcm`, a correlated method, an ECP, a meta-GGA, a
range-separated hybrid, VV10, a named `--symmetry` group and more than one rank are
refused before the SCF.

- Use a functional. Hartree-Fock overestimates couplings badly and is often
  triplet-unstable, in which case the response has no solution and the run stops with
  that reason.
- The contact term reads the orbitals at the nucleus, where a standard contracted basis
  is at its worst. Use a basis made for couplings (pcJ-n, or s functions uncontracted
  with tight ones added); with a valence basis read the numbers as a pattern, not as
  widths.
- J in hertz belongs to a pair of isotopes: the ones an NMR experiment observes (1H, 13C,
  15N, 17O, 19F, ... through Cl), named in the output. The reduced coupling K, in
  10^19 T^2/J, belongs to none and is given for every element.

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
| `--riccsd` | RI-CCSD correlation energy after the SCF (Hartree-Fock, no ECP): a closed shell on RHF, whose ladder and (T) are shared over several ranks, or an open shell (`--uhf N` or an odd electron count) on UHF, on one rank; also reports the RI-MP2 correlation; cannot be combined with `--rimp2`, a functional or `--hessian`; `--grad` adds the gradient of a closed shell (with `--riccsd-t`, the RI-CCSD(T) gradient) and `--opt` optimises on it, below; a closed shell also runs on a `--df` reference |
| `--riccsd-t` | `--riccsd` followed by the perturbative triples (T): RI-CCSD(T) |
| `--cc-econv` | `--riccsd` energy convergence: \|dE\| between iterations, Eh (1e-8) |
| `--cc-tconv` | `--riccsd` amplitude convergence: the largest amplitude change (1e-6) |
| `--cc-iterations` | maximum `--riccsd` iterations (100); a run that does not converge is reported as such and exits with status 2 |
| `--cc-diis` | `--riccsd` DIIS history length (8, at most 50); 1 switches DIIS off |
| `--cc-ladder` | how `--riccsd` forms the particle ladder: auto (by operation count), assembled or direct; the energy does not depend on it (auto); over several ranks only auto (the half form) is accepted; an open shell has its own chunked ladder and takes auto only |
| `--cc-triples` | which routine computes the (T) of `--riccsd-t`: auto (the ijk device routine in a GPU build, the host reference one otherwise; the ijk routine whenever there is more than one rank), reference (host, from the host copies; cross-checks a GPU build) tiled (the device routine over virtual triples, also on the host, slower there) or ijk (the device routine over occupied triples, the default in a GPU build); the energy does not depend on it (auto); an open shell takes auto (its own GEMM routine, on the device in a GPU build and on the CPU otherwise) or reference (small systems) only, and its GEMM routine's tile is what `--cc-triples-budget` sets (2 GiB unset, raised to one triple) |
| `--cc-triples-budget` | memory for the working tile of the (T) routine of `--riccsd-t` that runs, GiB; any positive value. Unset it is 1 for the tiled routine and 2 for the ijk routine. One triple takes 48 o^3 bytes in the tiled routine (o active occupied orbitals) and 24 v^3 bytes in the ijk routine (v virtual orbitals). Only the ijk routine raises its default to one triple when that is more, so its default never refuses; the tiled routine does not, and its 1 GiB default does not hold one triple from o = 282. An explicit budget below one triple of the routine that runs (the ijk one by default in a GPU build and over several ranks; 1 GiB holds one only up to v = 355) makes the (T) step fail after the RI-CCSD has converged, with exit status 1, and the run warns before the iterations; no effect on the reference routine. The tiled routine's repacked amplitudes come on top of its tile. The ijk routine's slice cache is separate, sized by the code and not by the budget (see Memory below) An open shell's GEMM routine (the one auto runs, in every build) defaults to 2 GiB raised to one triple, about 16 v^3 bytes (v the larger virtual count of the two spins: the two frames of a mixed-spin tile); the same warning and failure apply to an explicit budget below one triple |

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
ri-ccsd(t) correlation`). Both need a closed shell
and one rank (the open-shell RI-CCSD(T) has no gradient), and are refused before
the SCF with `--uhf`, `--pcm`,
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
terco ccgrad_water.xyz -b cc-pvdz --riccsd-t --df --grad       # on a density-fitted SCF
```

With `--df` the SCF's J and K are fitted (`--jkfit`, not `--aux`, which stays the
correlation's own basis), and the energy, `--grad` and `--opt` are those of
E_DF-RHF plus the correlation on its orbitals. The gradient is the exact
derivative of that energy: its Z-vector and two-electron derivative use the same
fit and no four-centre integral. The fit's memory is released before the RI-CCSD
and the fit is made again for the gradient, after the RI-CCSD's memory is
released. An open shell with `--df` is refused by the SCF.

`--opt` with `--riccsd` or `--riccsd-t` optimises the geometry on that same
energy and gradient: every step runs the SCF, the RI-CCSD (with its (T)) and the
gradient. It needs what `--grad` needs, checked before the first SCF. A P-RFO
saddle search or `--opt-algorithm nr` also needs `--opt-init-hessian dlfind`,
because terco's own finite-difference Hessian is not implemented for RI-CCSD
(`--hessian` and `--opt-freq` are refused for the same reason). A step whose
RI-CCSD does not converge or whose (T) fails stops the run, after writing the
last accepted geometry and the trajectory.

`--riccsd` is refused, before the SCF, together with `--rimp2` (the MP2
correlation energy is part of its own report), a functional (`-f`), `--grad` or `--opt` with an open shell (or with `--pcm`, `--restart`, several ranks),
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
one GPU). Every rank builds the density-fitted integrals (replicated, so each
GPU needs the memory of a one-GPU run). What is distributed is the particle-particle
ladder of every CCSD iteration, which is 66 % of the counted flops of an
iteration at (H2O)9 cc-pVTZ, and the (T) correction. W, the ring terms, the T1
and T2 equations, DIIS and the energy run on the first rank.

Each iteration the first rank sends the current amplitudes to each other rank
(o^2 v^2 doubles, half of them when the amplitudes are pair symmetric, which they
are in every production run), every rank runs the ladder for its own range of
the virtual index d, and each other rank sends its partial ladder (again half) to
the first rank, which adds them on its device. The first rank does all its other
work (W, the T1 and T2 equations, the rings) while the others run their passes,
and adds the ladder last. The transfers are point to point and go straight
between the devices when the MPI library takes device buffers (the build's
default on GPU builds with MPI, `TERCO_MPI_DEVICE=0` forces the host path);
otherwise they go through the host. The ranges are cut from the counted flops: the first rank also
does everything that is not the ladder, so it gets the smaller share, and no
ladder at all when its other work alone is more than an equal share (adenine
cc-pVDZ, whose ladder is a third of an iteration, on any rank count). The cut is
a function of the problem size and the rank count only. `--logger verbose`
prints each rank's range, ladder seconds and, per iteration, the seconds it
computed, transferred and waited, and the step table gains three rows,
`amplitudes to ranks`, `ladder wait (idle)` and `ladder to first rank` (the two
transfers with their bytes and rate), so the transfers and the idle time of the
iteration are measured.

The ladder is summed in another order than one rank sums it (and is added to
t2 after the rings in every run), so the RI-CCSD energy over several ranks
agrees with the one-rank value to rounding (about 1e-16 Eh in the checks), not
bitwise, and the iteration count is the same. The
multi-rank SCF that precedes it in the CLI differs from a one-rank SCF at about
1e-14 Eh, and so does everything after it. The ladder is cut by its form: only
the half form can be shared, so over several ranks `--cc-ladder auto` ALWAYS takes
the half form (even where the operation count favours the direct form), and an
explicit `--cc-ladder assembled` or `direct` is refused, with the reason, on every
rank before any integral is built. The (T) energy is the same on every rank. Output (tables, summary, JSON)
comes from the first rank, and with `--logger verbose` the (T) step lists each
rank's triples and seconds.

How much an iteration gains levels off with the rank count: W, the ring terms, the
T1 and T2 equations and DIIS stay on the first rank and are not shared. The first
rank gets no ladder passes at all once its other work exceeds an equal share of
the iteration (adenine cc-pVDZ at any rank count; (H2O)9 cc-pVTZ from four ranks),
and the iteration then cannot get shorter than that work plus the transfers.
Measured on V100s: the CCSD iteration of adenine cc-pVDZ takes 0.183 s on one GPU
and 0.119 s on two; that of the water hexamer with aug-cc-pVDZ 0.748 s and 0.414 s;
the water hexamer with cc-pVTZ is 2.87 times faster on four GPUs than on one.

Only the ijk (T) routine shares the work. `--cc-triples auto` picks it whenever
there is more than one rank, in a host build too; an explicit `reference` or
`tiled` is refused over several ranks, before any work. A failure on one rank (an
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
one GPU per rank (the ladder of every iteration and the (T) are shared over ranks; W, the rings and DIIS are not yet), no effective core potential, **no gradients** (so no
optimisation or Hessian), no restart of the RI-CCSD itself. The largest
integral array, the `(bc|P)` factors (`v^2 naux` doubles, replicated on every rank), is what limits the system size for now.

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
- reference (host only): no tile; it holds the host copy of the `(ia|bc)` block.

In a GPU build the host keeps a copy of the same arrays; in a host (CPU) build this
is all host memory.

One measured data point (adenine, cc-pVDZ with cc-pVDZ-RIFIT, frozen core: 25
active occupied, 130 virtual, 630 auxiliary functions; one V100, untuned): 0.43
s per RI-CCSD iteration, 15 iterations, 13.3 s for (T).

The (T) step has three routines. The ijk one (`--cc-triples ijk`) is the device routine over
occupied triples, the default in a GPU build and the only one that shares the work over ranks; it also
runs on the host. The tiled one (`tiled`) is the device routine over virtual triples; it also runs on
the host, more slowly there. `--cc-triples-budget` sizes the tile of either (their triples differ in
size, see the option). The reference one runs on the host from the host copies and has no budget; a
GPU build can be forced to it with `--cc-triples reference` to cross-check.
By default (`--cc-triples auto`) a host (CPU) build uses the reference routine, except over several ranks.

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
