# Overview

Terco is a GPU accelerated quantum chemistry library written in standard Fortran.

The goal of terco is to showcase modern Fortran and GPU performance without writing
a single line of CUDA and relying on OpenACC/OpenMP for data transfers. The second goal
is to motivate compiler developers across the vendors to solidify `do concurrent` support
across hardware, since in theory, it should be portable.

## Why

Terco is a project born out of my stubborness and refusal to accept that something
cannot be done in plain old Fortran. The idea is simple: `do concurrent` is
standard Fortran and exposes parallelism nicely via a defined contract. 

Question: can we evaluate ERIs on the GPU just using do concurrent and 
have good performance? 

The question was partially answered by Melisa Alkan and collaborators
who used OpenMP target and do concurrent to parallelize the ERIs inside
GAMESS. See the [first paper](https://pubs.aip.org/aip/jcp/article/161/8/082501/3309322), 
the [second paper](https://pubs.aip.org/aip/jcp/article/164/21/214118/3393751) 
by Daniel del Angel who tested it for F functions, but limited himself to OpenMP target.

However, the algorithm used to evaluate the integrals relied on the more 
traditional per-shell-quartet approach which can quickly hit a bottleneck 
by starving the GPU a bit of work. Thus, I adopted here the batching idea
of preparing batches of shell pairs and distributing them to the device. 


Thus I think this is a novel-ish implementation which ended up being 
quite nice to work with and extend. 

The idea is simple, we use OpenACC to map the data between the host and 
the device (this wouldn't be needed in a unified memory environment), and 
rely exclusively on do concurrent to do the parallelization of the quartets.

## What v0.1.0 covers

- **Four-centre ERIs and Fock builds**: Head-Gordon-Pople through **d**,
  chunked Rys quadrature through **f** (`TERCO_LMAX=3`) and the low-angular-
  momentum **g** classes, and McMurchie-Davidson for the rest of **g**
  (`TERCO_LMAX=4`) and for the density-fitting J engine; **h**
  (`TERCO_LMAX=5`, energies only, checked against pyscf on the host and on a
  V100 but not built in CI) is McMurchie-Davidson throughout. Single density,
  batched over N densities in one integral pass, non-symmetric density, and
  a device-resident entry point; `j_scale`/`k_scale` so a hybrid functional
  or a response solve needs no second routine.
- **Screening**: Schwarz bounds, with optional density weighting, over a
  binned shell-pair container.
- **One-electron integrals**: overlap, kinetic, nuclear attraction.
- **Multipoles**: full Cartesian tensors through the octupole.
- **Density fitting**: two- and three-centre Coulomb integrals.
- **Kohn-Sham DFT**: LDA, GGA and meta-GGA (including tau-dependent
  functionals), global and range-separated hybrids, double hybrids, and
  VV10; restricted and unrestricted. Every kernel is checked against libxc
  -- see {doc}`functionals` for the full, generated list.
- **Correlation**: RI-MP2, and double-hybrid DFT energies; RI-CCSD and
  RI-CCSD(T) energies, for a closed shell on an RHF reference (on one GPU or
  over several with one MPI rank per GPU) or an open shell on a UHF
  reference (one GPU); an analytic gradient for the closed-shell RI-CCSD
  and RI-CCSD(T), one rank, on an exact or density-fitted RHF reference. Validated against PySCF's DF-CCSD(T) and
  DF-UCCSD(T). See {doc}`theory` for the method and its limits, and
  {doc}`cli` for the options.
- **Excited states**: closed-shell singlet and triplet TDA/CIS and full-RPA
  (TDHF, Casida) excitation energies and oscillator strengths, and the analytic
  gradient of a chosen singlet root, so excited-state geometry optimisation works;
  RHF or RKS with an LDA, GGA or global-hybrid functional, validated against
  pyscf's tdscf ({doc}`cli`).
- **Spin-spin couplings**: the Fermi-contact term of the nuclear coupling constants,
  closed-shell HF, LDA, GGA and global hybrids ({doc}`cli`).
- **Solvation**: C-PCM and IEF-PCM SCF energies, RKS and UKS, any
  functional, CPU and GPU.
- **Analytic gradients**: HF/UHF and KS-DFT (LDA/GGA/meta-GGA/hybrid/
  range-separated) with VV10, the density-fitted RHF/RKS gradient, RHF +
  RI-MP2, and double hybrids; four-centre or density-fitted reference;
  frozen core; Cartesian or spherical; restricted; single GPU.
- **Point-group symmetry** (opt-in, `--symmetry`): Abelian groups (D2h and
  subgroups) detected and symmetrised, an SCF blocked by irrep with orbital
  labels, and a skeleton Fock build and gradient from orbit representatives of
  the integral quartets; see {doc}`theory`.
- **Interfaces**: a Fortran API (`trc_api`), a `bind(c)` ABI for callers
  built with another compiler, and the `terco` command-line program.
- **Geometry optimization**: Through LIBDLFIND.

The library takes its basis from the caller: exponents, coefficients and
centres, or libcint's `atm`/`bas`/`env` layout directly, and builds the
basis object, the shell-pair container and the screening tables from that.
BSE-format JSON basis files and the QCSchema basis format are both read
directly, and the `terco` program ships a library of Basis Set Exchange sets
(see {doc}`install`).

## Notes on MPI

The Fock build is naively distributed, i.e. I did no galaxy brain techniques to reduce 
communication, optimize for size or anything, it is a good ol' every rank has a copy of
the Fock matrix, all reduce at the end of each iteraiton, and the diagonalization 
runs on a single GPU because ain't no-one is doing multi-GPU diagonalization because
it does not scale. Open issue: implement diag free approaches, I welcome pull requests.

## Caveats

- The code has not been tested on Intel GPUs. AMD GPUs run a generated
  OpenMP-offload copy of the source, tested on an MI250X ({doc}`install`).
- **g functions** need `TERCO_LMAX=4` and are for energies only (range-
  separated hybrids included): the non-symmetric Fock build and gradients
  refuse a g basis, and the multipole integrals stop at d.
- **RI-CCSD(T)** is Hartree-Fock only (RHF for a closed shell, UHF for an open
  shell, which runs on one rank), energies and the closed-shell gradient
  (one rank; no open-shell gradient, optimisation or Hessian), with no point-group
  symmetry (a named group is refused), no effective core potential and an aufbau
  reference; its size is bounded by the memory of one GPU ({doc}`theory`).
- `trc_basis_maxl` lets a host code check the highest angular momentum in a
  basis before it commits to building anything expensive with it.

## How it is put together

Most of the compiled lines come out of `scripts/`. That is the design: a
generated kernel has every index as a literal, no table loads and no branches,
and NVHPC budgets registers for one angular-momentum class rather than for the
worst class across all of them. `docs/GENERATORS.md` in the repository says
what each generator emits and how to extend them, and `docs/ARCHITECTURE.md`
covers the object model, the screening and binning design, and the
density-fitting plan.

The references this work builds on are in {doc}`citations`.
