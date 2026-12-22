# CI jobs and how to reproduce them

**Paused for now:** only `fortitude lint` (`lint.yml`) and the session-link check run on a
PR. The rest starts by hand (`workflow_dispatch`), so run what you touched locally before pushing.

When not paused, `.github/workflows/ci.yml` runs these on every PR. None has a GPU: every
job builds for the host, where `do concurrent` is a serial loop and OpenACC
directives are inert.

| Job | What it checks |
|---|---|
| `host gcc-15`, `host intel-2025.0`, `host nvidia-hpc-latest`, `host flang-23` | host build, the unit tests (ctest) and the checks (`test/validation.sh`), then the "Golden spread" report |
| `host gcc-15 (TERCO_LMAX=3)`, `(TERCO_DF_LMAX=3)` | the f-function and f/g-auxiliary builds; regenerates kernels at configure |
| `host gcc-15 (TERCO_LMAX=4, -O0)` | g functions: builds only the command line at -O0 (about a minute) and runs water/def2-QZVP against pyscf (`terco/cli_library_def2qzvp_g`) |
| `generated sources are up to date` | reruns the generators and requires no diff in `src/generated/` |
| `Rys root tables are up to date` | regenerates the Rys root tables (1..11 roots) and the Boys table with mpmath 1.3.0 |
| `OpenACC to OpenMP conversion` | converts the source to OpenMP, builds with `-fopenmp`, runs ctest and `test/validation.sh` at 4 threads |
| `fortitude lint` | `fortitude check`, fortitude-lint 0.9.2 |
| `style (system_clock, MPI, Doxygen, kinds, console output)` | `tools/check_style.py src app test` (and its pytest): no `system_clock`, no MPI outside pic-mpi (`use mpi`, `MPI_*(` calls), no Doxygen (`!>`, `!<`, `@param`), no `real(8)` or `1.0d0`, no bare `print`/`write(*, ...)` in `src/` and `app/`. Reproduce: `python3 tools/check_style.py src app test` |
| `no AI-session links in commits or the PR body` (own workflow, `session-links.yml`, so a body edit reruns only it) | pull requests only: `tools/check_session_links.py` fails on a `Claude-Session:` trailer or a claude.ai/code/session URL in the PR's commit messages or body. Reproduce: `python3 tools/check_session_links.py origin/main HEAD` |
| `fpm (gcc 15)` | the fpm build (often skipped) |

## Host build

```sh
cmake -G Ninja -DCMAKE_BUILD_TYPE=Release -DTERCO_ENABLE_GPU=OFF -S . -B build
cmake --build build --parallel
ctest --test-dir build --output-on-failure --parallel 2 --no-tests=error
test/validation.sh -B build --parallel 2 -LE LONG
python3 test/goldens/compare_goldens.py --report build/test/golden_out
```

Add `-DTERCO_LMAX=3` or `-DTERCO_DF_LMAX=3` for the f builds. They take far
longer to compile.

`ctest --test-dir build` runs only the unit tests (`test/unit/`); the
checks (`test/validation/`) run through `test/validation.sh`, a wrapper over
`ctest --test-dir build/test/validation` that takes ctest's own arguments.

Pull requests and pushes run the checks with `-LE LONG`. Checks labelled `LONG`
in `test/validation/CMakeLists.txt` (`check_xc_grad_fd`, over half the suite's time) run
only in the nightly scheduled run on main (13:00 UTC, midnight AEDT) and in a
run started by hand (`workflow_dispatch`). They are off by default
locally: `TERCO_LONG_TESTS` (OFF) registers them DISABLED, so a plain
`test/validation.sh` lists them as not run. Configure with `-DTERCO_LONG_TESTS=ON` and
run `test/validation.sh -L LONG` when you touch the XC gradient or another LONG check.

## RI-CCSD changes

A change under `src/post_hf/ccsd/` (or to a `do concurrent` call there) is
checked with the `rccsd` tests (`check_rccsd_*`, `check_capi_rccsd`,
`check_cli_rccsd`, and `rccsd_mpi_*` in an MPI build) on each compiler, not
on one: gfortran host, ifx host (Release, -O3), the nvfortran **host** build
(`-DCMAKE_Fortran_COMPILER=nvfortran -DTERCO_ENABLE_GPU=OFF`) and the device
build. The nvfortran host build caught `value` dummies in item routines that
gfortran, ifx and the device build all accepted, and ifx caught an index
passed by reference that the others did not
(`.claude/context/gpu-pitfalls.md`, Codegen). CI's `host intel-2025.0` and
`host nvidia-hpc-latest` jobs cover the two host cases on a pull request.

## Generators

```sh
python3 scripts/gen_perclass.py --lmax 2 --split src/generated
python3 scripts/gen_1e.py --lmax 2 --base-dir src/generated
python3 scripts/gen_1e.py --lmax 2 --multipole-dir src/generated
python3 scripts/gen_1e.py --lmax 2 --pcm src/generated/trc_pcm_kernels.F90
python3 scripts/gen_1e.py --lmax 2 --deriv-dir src/generated
python3 scripts/gen_1e.py --lmax 2 --pcm-grad-dir src/generated
python3 scripts/gen_df.py --lmax 2 --lmax-aux 4 --unroll-max-comp 81 --split src/generated
python3 scripts/gen_cartcomp.py && python3 scripts/gen_sph.py
git diff --exit-code src/generated
# the Rys root tables (1..11 roots) and the Boys table (orders 0..20) need mpmath 1.3.0:
python3 scripts/gen_boys_table.py --mmax 20 -o src/core/trc_boys.F90
```

The CI workflow is the source of truth if these drift.

## OpenMP port

This is the job most often red for reasons the host jobs don't see. Work on
a scratch copy or worktree, because the converters rewrite `src/` in place:

```sh
python3 tools/dc_locality_lint.py src
python3 -m pytest tools/test_acc_to_omp.py tools/test_dc_to_omp.py -q
python3 tools/dc_to_omp.py  --target cpu --write src
python3 tools/acc_to_omp.py --target cpu --translate-atomics --write src
cmake -G Ninja -DCMAKE_BUILD_TYPE=Release -DTERCO_ENABLE_GPU=OFF \
      -DCMAKE_Fortran_FLAGS=-fopenmp -S . -B build-omp
# The Rys and MD J/K kernels are generated into build-omp at configure time,
# after the conversion of src/, so convert them too.
python3 tools/dc_to_omp.py  --target cpu --write build-omp/generated_*
python3 tools/acc_to_omp.py --target cpu --translate-atomics --write build-omp/generated_*
cmake --build build-omp --parallel
OMP_NUM_THREADS=4 ctest --test-dir build-omp --output-on-failure
OMP_NUM_THREADS=4 test/validation.sh -B build-omp -LE LONG
git checkout -- src        # undo the conversion
```

The job uses the runner's stock gfortran, which may be older than the
toolchain used elsewhere. Things that have failed only here:

- Generated kernels in the build tree (`build-omp/generated_rys`,
  `generated_mdj`): the converters only see the paths they are given.
- A compiler with an nvptx offload plug-in (Gadi's gcc 15.1) fails at link
  time under `-fopenmp` ("referenced in offloaded code"); add
  `-foffload=disable`. The runner's stock gfortran does not need it.
- Source the converters didn't scan. `walk()` in both tools lists the file
  extensions it converts. `*.inc` is added by the gradient work (#83). Any
  other new extension holding `do concurrent` or `!$acc` code must be added
  to both tools.
- A hand-written `!$omp parallel default(none)` missing a variable, dummy
  arguments included.
- Races that are invisible on one thread. That is why the job runs at 4
  threads.

## fortitude

```sh
pip install fortitude-lint==0.9.2
fortitude check
```

Rules live in `fpm.toml` under `[extra.fortitude.check]`. `test/` and
`src/generated/` are excluded. The common hits are S082 (one statement per
line), S241 (double quotes), S262, S221 (`result()`) and C031 (named
constants for array sizes).

## pyscf references

```sh
cd test && python3 pyscf_refs/check_staleness.py
python3 pyscf_refs/test_refhash.py
```

Regenerating needs pyscf and a CPU build; see `test/pyscf_refs/README.md`.
