# AGENTS.md

Guidance for AI coding agents (Claude Code, Codex, Copilot, ...) working on
terco. Humans are welcome to read it too. Keep it under 200 lines; put
anything longer under `.claude/` and link it from here.

## What terco is

A GPU electron-repulsion-integral and SCF library in **standard Fortran**.
Compute kernels are `do concurrent`, compiled by nvfortran with
`-stdpar=gpu -acc -gpu=mem:separate`. OpenACC is used only to move data.
The project's claim is that standard Fortran is competitive with hand-written
CUDA, so every change must keep two things true: **the numbers are right**,
and **the code stays portable standard Fortran**.

It covers HF and DFT (R/U), Fock builds over binned shell pairs, density
fitting, RI-MP2, PCM, VV10, analytic gradients and response (CPHF/CPKS), a
Fortran API, a `bind(c)` ABI and a `terco` CLI. See `README.md`.

## Layout

| Path | What lives there |
|---|---|
| `src/core/` | kinds glue, Boys, Cartesian/spherical tables, linalg, errors, MPI device binding |
| `src/basis/`, `src/grid/` | basis JSON reader, decontraction; DFT grids and Becke/Stratmann partitions |
| `src/eri/` | screening, shell-pair bins, HGP/Rys drivers, the McMurchie–Davidson J and exchange engines (`trc_mdj`, `trc_mdg`), Fock and gradient launchers |
| `src/scf/` | SCF driver, settings, state, Fock build, DIIS, DF-JK, SOSCF, restart; subdirectories `guess/` (SAD, SAP, minao, JSON), `gradient/`, `response/` (CPHF, CPKS), `hessian/` (analytic HF and KS), `analysis/` (Hirshfeld, CHELPG, Fukui), `vibration/` (harmonic analysis, thermochemistry) and `fragment/` (fragment energies with Hartree-Fock close pairs) |
| `src/xc/`, `src/post_hf/`, `src/solvation/` | XC integration and functionals, VV10; RI-MP2, RI-CCSD(T); PCM, and `efp/`, the EFP2 interaction energy of fragments |
| `src/api/` | `trc_api` (Fortran) and `trc_capi` (C ABI); `include/` holds the C interfaces |
| `src/opt/` | the geometry optimiser (DL-FIND via libdlfind), built as `libterco_opt` only with `-DTERCO_ENABLE_DLFIND=ON`; its own C ABI is `include/terco_opt.h` |
| `src/generated/` | **generator output: never edit by hand** |
| `scripts/` | the kernel generators (`gen_*.py`), see `docs/GENERATORS.md` |
| `tools/` | OpenMP converters, `pic_api.py`, XC registry and translators, lint helpers |
| `src/cli/`, `app/` | CLI support modules and build rules; `app/main.F90` is the entry point |
| `test/` | every test program (test-drive suites): `unit/` registers the ctest suite, `validation/` the checks `validation.sh` runs; `pyscf_refs/` (frozen anchors), `goldens/` (terco's own numbers); `standalone/` holds the plain programs (benchmarks, generators, demos, MPI) |

## Build and test

Host build (what CI runs, no GPU needed; gfortran 15 is the floor):

```sh
cmake -G Ninja -DCMAKE_BUILD_TYPE=Release -DTERCO_ENABLE_GPU=OFF -S . -B build
cmake --build build --parallel
# if on GPUs, -j N will just hammer GPU 0 with N processes, don't do this!
ctest --test-dir build --output-on-failure && test/validation.sh -B build
```

GPU build: `-DCMAKE_Fortran_COMPILER=nvfortran -DTERCO_GPU_ARCH=cc70` (or your
arch). `TERCO_LMAX=3` / `TERCO_DF_LMAX=3` build f functions and regenerate
kernels. The host build is a validation target and must give the same
numbers as the device build: code that is correct only on the GPU is a bug.
Debug on the CPU build first (faster, better diagnostics). Use the GPU build
to confirm and to measure. GPU-only failures and build gotchas:
`.claude/context/gpu-pitfalls.md`.

Before pushing, run what CI runs on the files you touched:

- `fortitude check` (fortitude-lint **0.9.2**; rules in `fpm.toml`; `test/`
  and `src/generated/` are excluded). Fix the code; don't add ignores.
- `python3 test/pyscf_refs/check_staleness.py` from `test/` if you touched
  anything a `.ref` lists (see below).
- The OpenMP port, if you touched `do concurrent` code or `!$omp`/`!$acc`
  directives. CI compiles it with `-fopenmp` and runs both suites at 4 threads.
  Reproduce it with `.claude/context/ci.md`.
- A performance-sensitive change: `python3 bench/regression/run.py --gpu N`
  on a GPU (never 0), table in the PR body (`bench/regression/README.md`).

## Non-negotiable rules

The full review checklist is `.claude/skills/pr-review/SKILL.md`. Read it
before any non-trivial change. The rules that most often break builds:

**Correctness**
- Energies and integrals change only with a reference that justifies the
  new number (pyscf, libcint or a stored value). "Converges" is not
  validation. Never loosen a tolerance or edit a reference literal to make
  a test pass.
- libcint's `common_fac_sp` normalisation is applied exactly once, in basis
  construction. Å→Bohr is CODATA 2018 (0.529177210903).
- CPHF, CPKS, Z-vector: `density_screen=.false.`; only unit-norm TDDFT and `trc_scf_hess` screen.
- Iterative solvers report non-convergence on a breakdown or NaN; never let
  a NaN fall through a `resid >= tol` loop test as "converged".

**GPU / `do concurrent`**
- No CUDA, no OpenACC compute constructs, no `async`. OpenACC is limited to
  `enter`/`exit data`, `update`, `host_data`, `routine seq` and `atomic`.
- Every `enter data` has an `exit data` on every path out, including
  error returns. Every array a kernel reads must be mapped: under
  `mem:separate` a missing mapping is a run-time illegal address, and the
  host build will not show it.
- A `do concurrent` body calls only intrinsics and same-module `pure`
  `!$acc routine seq` item routines, with explicit-shape dummies and
  per-thread scratch declared inside the item routine.
- Temporary, for an ifx bug (to be removed when ifx is fixed): a call in a
  `do concurrent` body passes its loop index, or a scalar the body computed,
  through the `TRC_DC_INDEX` macro, never to a `value` dummy. This holds in
  all of `src/` and in the generators (`gpu-pitfalls.md`, Codegen).
- A procedure or program, test programs included, that makes a collective
  MPI call must have no internal (`contains`) procedures (an NVHPC 26.5 +
  HPC-X defect). Put helpers in modules.
- Always `%release()` a `trc_linalg_t` before it goes out of scope (it has no
  finalizer). Prefer one flattened index over a multi-index `do concurrent`
  with a small run-time outer extent.
- A hand-written `!$omp parallel default(none)` must list every variable it
  reads. Only the OpenMP CI job compiles it, so check it yourself.

**Generated code**
- `src/generated/` comes from `scripts/`. Change the generator, rerun it and
  commit both. CI regenerates and diffs.
- Source the OpenMP converters don't scan (`walk()` in `tools/dc_to_omp.py`
  and `tools/acc_to_omp.py`) breaks the OpenMP job. Check any new file type.
- State the nvfortran compile-time cost of a generator change, per file at
  `TERCO_LMAX=3`: the host build does not show it (#248 added hours).
- A Rys class above d needs a measured chunk plan (`FOCK_CHUNK_PLAN` in
  `scripts/gen_rys.py`); the generator refuses one without. Race the shapes,
  don't guess. Read register spills from the linked `libterco.so`
  (`cuobjdump -res-usage`), never the `.o`: `-rdc` reports 0 there.

**Fortran conventions**
- Kinds come from `pic_types` (`dp`, `int32`, `int64`, ...). No
  `iso_fortran_env` kinds, no `real(8)`, no `1.0d0`, no `iso_c_binding` kinds
  away from the C boundary.
- Use pic instead of local copies: `pic_timer` (not `system_clock`),
  `pic_strings: to_string` (not `write(buf,"(i0)")`), `pic_sorting`,
  ... The list and the pinned tag are in `docs/pic_api.md`.
  Device-side `pure` helpers are exempt.
- No bare `print` or `write(*,...)` to the console: everything goes through
  `pic_logger`'s `global_logger` (`info`, `performance`, `warning`, ...).
  Format into a buffer with an internal `write` if you need a fixed layout.
- Docs are **FORD only, never Doxygen**. No `!>`, `!<` or `@param`. A `!!`
  block goes *after* its entity, after a declaration or indented under a
  procedure header. A `!!` block above a declaration documents the one
  before it. Executable lines get plain `!` comments, never `!!`.
- `trc_` module prefix, match the surrounding code, comments explain *why*
  (often with the measurement), not history.

## Tests and references

- New behaviour needs a check under `test/` that fails without the change,
  against an external reference where one exists. A test that only checks
  that a run completes is not a test.
- **Unit tests are units: small and fast, on the host and on a GPU.** One
  thing per test, smallest system, seconds, fixture built once (`test/unit/`).
  An SCF, the CLI, a C-ABI run, MPI, a golden or `LONG` makes it a check.
- **New checks use [test-drive](https://github.com/fortran-lang/test-drive)**
  (`cmake/modules/Findtest-drive.cmake`): a module whose `collect_*` routine
  returns `new_unittest` entries, each a `check` with a message, run by
  `run_testsuite`; link it with `test-drive::test-drive`. `test/check_si.F90`
  is the pattern. Every `test/*.F90` program is a suite; what cannot be one
  (benchmarks, generators, demos, MPI programs) lives in `test/standalone/`.
- **Two tiers** (`test/pyscf_refs/README.md`):
  - *Anchors*: `test/pyscf_refs/*.ref`, written offline by `generate.py`
    (pyscf never runs in CI). Each carries a per-case hash over its `CASES`
    entry, the `generate.py` code it reaches and every file on its `# files:`
    line; editing any of those fails `terco/check_pyscf_refs_fresh`. Re-stamp
    only if you can show the probe the test writes is unchanged; otherwise
    regenerate with `generate.py <case>`, never by hand.
  - *Goldens*: `test/goldens/*.gold`, terco's own numbers at tight, measured
    tolerances (`compare_goldens.py`). Regenerate with `regen_goldens.py`
    for an intended numerical change that still passes the anchors.
- Do not add tests that enforce bitwise reproducibility on the GPU.
- Performance claims state the system, basis, thresholds, GPU and baseline,
  and show unchanged energies. Per-class claims come from nsys/ncu, not wall
  time alone.

## Git and PR conventions

- Branch off `main`. Merge with merge commits, not squash. Never rewrite
  history someone else has pulled.
- Many PRs are stacked: base each one on the branch below it and say so in
  the body. Before merging, check overlap with the other open PRs. A clean
  textual merge can still fail to compile across a refactor. Details:
  `.claude/context/workflow.md`.
- No AI-session links in commits or PR bodies. A `Co-Authored-By:` trailer
  is fine. Commit messages say what changed and why. See SKILL.md section 9
  for the rest.
- Never merge without the maintainer's say-so.
- No plan or design documents in the repository: agent plans, briefs,
  progress logs, design notes or experiment write-ups (in `.claude/`,
  `docs/` or anywhere else). Keep them outside the tree. What a reader
  needs belongs in code comments (the why, with the measurement), the PR
  body and the user-facing docs.
- No local paths in committed files: nothing from your machine
  (`/Users/...`, `/home/...`, `/tmp/...`, scratchpad or log directories).
  Name the repository-relative file, or describe the run and its result.
- `AI_POLICY.md` applies to every contribution an agent drafts: disclose
  the tool, and leave review and merging to a human maintainer.

## More context

- `.claude/skills/pr-review/SKILL.md`: the full review checklist (`pr-review`).
- `.claude/skills/gpu-port/SKILL.md`: designing a new compute path (`gpu-port`).
- `.claude/context/ci.md`: each CI job and how to reproduce it locally.
- `.claude/context/workflow.md`: writing tests that can fail, refreshing
  pyscf references, stacked PRs, and running long jobs as an agent.
- `.claude/context/gpu-pitfalls.md`: nvfortran and `mem:separate` traps,
  MPI and build gotchas.
- `docs/GENERATORS.md`: what each generator emits and how to extend it.
- `docs/pic_api.md`: everything pic provides at the pinned tag.
- `docs/functionals.md`: every registered functional (generated).
- `test/pyscf_refs/README.md`: regenerating anchors and the per-case hash.
