# The generators

Most of terco's compiled lines are emitted by Python in `scripts/`. This
document is what you need to change them.

---

## Why generate at all

The recurrences behind Gaussian integrals — Obara–Saika vertically, then
Head-Gordon–Pople horizontally — are loops over small, *compile-time known*
index sets. Written as loops they cost table lookups, bounds arithmetic and
branches on every trip. Written out, every index is a literal and the compiler
sees the whole dependency chain.

On a GPU that difference is larger than it is on a CPU, for three reasons that
were each measured rather than assumed:

1. **No branches in the inner loop.** One kernel per `(la,lb,lc,ld)` class
   means no `select case` on angular momentum at all.
2. **Register budgeting per class.** `ptxas` allocates for the code it is
   given. A single kernel covering every class is budgeted for `(dd|dd)`, and
   an `(ss|ss)` quartet then runs at that occupancy. Splitting the classes was
   worth more than any arithmetic change.
3. **Inlining does not cross a module boundary.** NVHPC will not inline an
   `!$acc routine seq` procedure from another module. The unrolled recurrence
   as separate procedures measured **2.4× slower** than the generic loop —
   `v` has to be materialised in memory to cross the call and 35 kB of spill
   appears. Pasted textually into the calling procedure, `v` stays a local.

That last point is why `trc_binkernel.F90` `#include`s a `.inc` of `case`
blocks instead of calling anything. It looks like a mistake and is the opposite.

---

## The generators

| Script | Emits | Used by |
|---|---|---|
| `gen_vrr.py` | Obara–Saika vertical recurrence | `gen_perclass`, and `--mode include` for the non-symmetric kernel |
| `gen_hrr.py` | horizontal transfer plus the digestion, as `case` blocks | the non-symmetric kernel (`one_bin_item_nosym`) |
| `gen_perclass.py` | one four-centre HGP Fock kernel per class, `--split` one module each | the four-centre path, s/p/d |
| `gen_rys.py` | one Rys-quadrature Fock kernel per class, spliced from `gen_perclass`'s prologue, CHUNKED per a measured plan (below) | f classes, seven heavy d classes, g classes up to total L `TERCO_RYS_G_LTOT` |
| `gen_rys_grad.py` | one Rys two-electron gradient module per class (`trc_pc_rysg{tag}.F90`: screen and compact passes), and per class and column width one pair-table module (`trc_pc_rysgp{tag}w{nc}.F90`, written beside it: the item routine and the `do concurrent` driver of `eri%gradient_pairs`; `PAIRS_RT_PLAN` gives a class its pair kernels in the run-time chunked form while its class file keeps its own, because the literal form of six classes took over 500 s to compile at some width). `--pair-widths CLASSES` prints which widths each class has, which CMake reads to name the files; `--pairs-cap` (CMake `TERCO_GRAD_PAIRS_CAP`) caps them per class, see below. `gen_rys_grad_dispatch.py` writes `trc_rys_grad_kernels` with the block walk and the narrowest-width choice | the analytic gradient (`grad_bins`), `eri%gradient_pairs` |
| `gen_md_j.py` | the McMurchie–Davidson J engine: ket, Hermite (per (la+lb, lc+ld), R batched and sieved, `md/rtree.py`) and bra stages | `trc_mdj`, J for every class when MD J is on (always for a g basis) |
| `gen_md_j_grad.py` | the McMurchie–Davidson Coulomb gradient d/dX Tr(D J[D]): the Hermite stage with the bra order raised by one (the energy generator's gather kernel `gen_r_module_gather(..., grad=True)`, `trc_mdjg_h<lp+1><lq>`), the per-shell-pair gradient bra and the derivative pair distribution's screening bound (`trc_mdjg_e<la><lb>`), and the dispatcher `trc_mdjg_kernels`; numpy oracle `md/reference_grad.py` (pyscf `int2e_ip1` to 1e-14). `--lmax` is the highest shell l (CMake passes `min(TERCO_LMAX, 3)`, the Rys gradient's validated ceiling). Compile cost at `TERCO_LMAX=2`: 32 modules, 27.8k lines against the energy MD J set's 22 modules and 17.9k, gfortran 21.8 s against 15.3 s of compile time summed over modules; at `TERCO_LMAX=3` (and 4: CMake passes 3, the generator itself refuses `--lmax` above 3) 60 files, 154k lines against 109k, the largest module `[7\|6]` 16.3k lines against the energy set's `[6\|6]` 22.0k. A from-scratch NVHPC 26.9 GPU build of the whole library at `TERCO_LMAX=2` with the gradient modules took 650 s on 20 cores (the increment over main was not measured separately); at `TERCO_LMAX=3` the gradient modules took 601 CPU-seconds of a 38,464 CPU-second build (1.6%), the slowest, `[7\|6]`, 80 s | `trc_mdj`'s `gradient`, behind `eri%grad_j_engine` / `TRC_MDJ_GRAD` (on by default, `TRC_MDJ_GRAD=0` selects the fused Rys gradient) |
| `gen_md_k.py` | McMurchie–Davidson exchange per class: R per primitive quartet, then S = PQ Hk^T and the integral rows fused, PQ never stored; E matrices per shell-pair type | `trc_mdg`, the g classes above `TERCO_RYS_G_LTOT` |
| `gen_hess.py` | the analytic Hessian's kernels, into the build tree (`TERCO_LMAX`, capped at 3). Per canonical two-electron class one module, `trc_hess2_{tag}`, with two item routines and their `do concurrent` launchers: `_d2`, the second derivatives contracted with the densities into the Hessian, and `_fx`, the first derivatives digested into the derivative Fock matrices F^x, each over 1/r or the long-range erf(omega r)/r by a run-time `omega`; per one-electron class `trc_hess1_{tag}` with the same pair for the overlap, kinetic and nuclear attraction, and `trc_hessp_{tag}` for the attraction of a PCM's Gaussian surface charges, with a third, `_dv`, the first derivatives of the potential at each point; and the dispatcher `trc_hess_kernels`. Rys quadrature with raised roots and loops over the 2-D tables, not unrolled, the ket walked in chunks so that a thread's private arrays stay within `D2_SCRATCH` and `FX_SCRATCH`. The two budgets and the loop form are not measured on a GPU, nor is the nvfortran compile time | `trc_hess_integrals`, behind `trc_scf_hess` |
| `gen_df_hess.py` | first and second derivatives of `(ab\|P)` and `(P\|Q)` for the RI-MP2 and density-fitted Hessians, into the build tree (the smaller of `TERCO_LMAX` and `TERCO_DF_LMAX`, capped at 3, and `TERCO_DF_LMAX_AUX`): one module per class, `trc_dfh_{tag}`, with a `do concurrent` launcher each for the first derivatives, stored for every function triple, and the second ones, contracted with a density into the Hessian; and the dispatcher `trc_df_hess_kernels`. The 2-D tables, loops and scratch budgets are `gen_hess.py`'s. 41 files and 20.8k lines at `TERCO_LMAX=2`, 56 and 28.5k at 3 (`gen_hess.py`: 46.4k there); the nvfortran compile time is not measured | `trc_df_hess_integrals`, behind `trc_rimp2_hess` and `trc_df_hess` |
| `gen_1e.py` | overlap, kinetic, nuclear attraction (`--base-dir`, one module per class plus the `trc_1e_kernels` driver); `--multipole-dir` for the Cartesian tensors (one module per class plus the `trc_mult_kernels` driver); `--pcm` for the PCM smeared-charge surface integrals; `--deriv`/`--deriv-dir` for the one-electron gradient; `--pcm-grad`/`--pcm-grad-dir` for the PCM surface-integral gradient | `trc_1e`, `trc_multipoles`, `trc_pcm_potential`/`trc_pcm_fock`/`trc_pcm_matrix`, `trc_1e_gradient`, `trc_pcm_gradient` |
| `gen_df.py` | two- and three-centre Coulomb, one module per class (`--split`, the only mode) | `trc_df_2c`, `trc_df_3c` |
| `gen_df_grad.py` | the two- and three-centre Coulomb nuclear derivatives, contracted with a coefficient block, Rys for every class, one module per class | the `--df` gradient (`trc_scf_grad_df`) |
| `gen_schwarz.py` | the Rys-quadrature diagonal Schwarz kernel, one module, no `TERCO_LMAX` dependence (`select case` over the 11 inlined Rys root counts, runtime loops otherwise; it reaches h pairs) | `trc_screen`'s `schwarz_bounds_rys` |
| `gen_giao.py` | the exchange kernels of the magnetic-field derivative over gauge-including orbitals: 36 classes to d, one thin module each around `src/inc/trc_giao_k_body.inc`, and their dispatcher; no `TERCO_LMAX` or Cartesian-order dependence | `trc_giao_k` |

`gen_df.py` reuses `gen_vrr.py`'s four-centre recurrence with `eta = gamma`,
`Q = C` and `K_cd = 1` — a three-centre integral is a four-centre one with a
degenerate ket, and writing a second recurrence for it would be a second thing
to get wrong.

---

## Shared conventions

Everything below is assumed by more than one generator. Breaking one of them
in isolation produces working code that disagrees with the rest of the library.

**Cartesian ordering is libcint's.** `cart(l)` yields `(nx,ny,nz)` in the order
libcint uses, so a block terco writes drops straight into a caller's matrix
with no permutation. Do not "tidy" it.

**Angular momentum indices are per class, not global.** Inside a class the VRR
workspace is addressed `x = ia + (ic-1)*nca`, where `nca = ncum(lab)` is the
*cumulative Cartesian count for that class* — never the global `NCUM` that
dimensions the array. The two coincide for some classes, which is exactly what
makes getting it wrong survive testing.

**The scratch array is two-buffered.** `v(:, 0:1)` with `cur`/`nxt` swapping as
the auxiliary index `m` walks down. A generator that emits into the wrong
buffer produces a result that is right for `lt = 0` and wrong above.

**Contraction coefficients arrive pre-multiplied** by the primitive norm, and
terco's `basis%build` additionally folds in libcint's per-shell
`common_fac_sp`. A generator never applies either.

**A launch passes its loop index through `TRC_DC_INDEX`.** A `do concurrent`
that hands its index (or a scalar it computed, like the warp-role `role`) to an
item routine writes `TRC_DC_INDEX(t)`, and the module `#include`s
`inc/trc_dc_index.inc` before `module`. It is a temporary workaround for an ifx
defect and expands to plain `t` for every other compiler
(`.claude/context/gpu-pitfalls.md`).

---

## Which four-centre engine runs which class

Measured, not modelled (V100, w20 water cluster in cc-pVQZ unless noted):

| classes | engine | the measurement behind it |
|---|---|---|
| s, p, most d | HGP, warp-role split for the d classes that spill (`ROLE_SPLITS`) | HGP beats Rys below d; the split is 1.1–4.5x where the scalar working set spills |
| seven heavy d (`FOCK_RYS_DEFAULT`), every f | chunked Rys | beat HGP on all six test systems |
| g, la+lb+lc+ld <= 9 | chunked Rys | MD lost 2.8–3.8x to GPU4PySCF's Rys there; best chunk shape per class 2.62 s against 6.90 s in MD |
| g, total L >= 10 | MD exchange (`trc_mdg`) | MD won 19 of the 25 classes at L 10–12 against every Rys shape |
| every class with an h shell (`TERCO_LMAX=5`) | MD exchange (`trc_mdg`) | not raced: no h Rys class has a chunk plan. Checked against pyscf on the host and on a V100 (`check_h_vs_pyscf`). The 22 low-L h classes (total L <= 9) are about 10% of an h Fock build (water hexamer, cc-pV5Z), so a Rys route for them can change the build by a few percent at most; it has not been raced |
| J, all classes, when MD J is on (a pure functional, a g basis, or `eri_mdj_size_rule` in `trc_eri`: extended or diffuse systems) | MD J (`trc_mdj`) | 2.5x over HGP/Rys J at cc-pVTZ; gly50 cc-pVDZ RHF 14.6 -> 5.5 s/build (V100) |

The crossover at total L 9 matches Palethorpe, Stocks and Barca's (H200,
HGP below 6 and MD above 9) on different hardware and with Rys rather than
HGP at low L. When MD J forms J the bin kernels run with `jfac = 0` and skip
their Coulomb half on a launch-uniform branch (w20 16.4 -> 13.2 s).

### Chunk plans are required above d

The array form of a Rys kernel holds a quartet's whole Cartesian block per
thread, which spills to local memory from f up. A chunk is every component
of the INSIDE shells for one component of each OUTER shell; each runs its own
primitive and root loops and digests on its own (`gen_rys.py`'s CHUNKED FOCK
PASS). The best shape per class is not predictable from a register model, so
every class is RACED over the nine outer sets in both forms (`--chunk-classes`,
`--chunk-outer`, `--chunk-form`) and the winner recorded in
`FOCK_CHUNK_PLAN` with its time. `gen_rys.py` refuses a canonical class
above d that has neither a plan nor a `FOCK_ARRAY_MEASURED` entry: adding a
class means racing it. Editing `gen_rys.py` reconfigures, which regenerates
from the plan, so add an entry before racing a shape through the build tree.

The chunked kernels still sit at 255 registers with 56–1256 B of spill per
thread; read that from the LINKED library (`cuobjdump -res-usage
libterco.so`): with `-rdc` the objects and CUPTI report 0.

### Capping the pair-kernel width (`TERCO_GRAD_PAIRS_CAP`)

`eri%gradient_pairs` runs the narrowest pair kernel that holds a block of
columns, and `gen_rys_grad.py` generates every width (1, 2, 4) whose Gamma
count fits `PAIRS_GM_BUDGET`. A wide kernel of a heavy class spills and costs
about a sweep per column, so it is no faster than repeated narrow ones, and
for several classes it is slower. `-DTERCO_GRAD_PAIRS_CAP=ON` (default OFF)
passes `--pairs-cap` to the three gradient generator runs that decide a class's
widths (the `--pair-widths` query, each class, the dispatcher), and each class
in `PAIRS_RULE` is then generated no wider than its entry, after the form
choice of `pairs_form()`. The table, with the measurement it comes from, is in
the generator; a class without an entry (among them every class with an f shell) is
unchanged. OFF leaves the generator's command lines, and so its output and the
generation stamps, unchanged. The option only removes kernels, so it never adds
compile time: today's table drops the width-4 kernel of six d classes, 6 of the
118 pair files at `TERCO_LMAX=3` (17-176 s each, 447 s together, nvfortran
26.9). The generator refuses an entry that names a class the pair bins
never launch, a width the class does not have, or its widest width (the entry
would do nothing), so a stale entry is an error rather than a silent no-op.

---

## Z variants: the parity skip

On a planar molecule under a point group, every centre of a launch can lie in
the z = 0 mirror plane. An integral component whose combined z power is odd is
then exactly zero, and so is every recurrence term that carries a factor of a
z displacement. A **z variant** (the "dead axis" is z) is the kernel of a class
that does not form those components. The measured coverage is in the comments above
`PARITY_HGP_TOP` and `PARITY_RYS_TOP` in `gen_perclass.py`; the launcher picks a variant at the class key
plus `CLASS_RADIX**4` and falls back to the unmasked kernel otherwise, which is
right for every quartet and only slower.

| Where | What it does |
|---|---|
| `gen_vrr.py`, `gen_hrr.py` | `dead` is a bit mask of the dead coordinates (z is 4). `gen_vrr.py` drops the first-order terms that carry PA/QC/WP/WQ in a dead direction and, with them, the nodes of odd parity; `gen_hrr.py` drops the odd-parity output components and the terms carrying AB or CD. `dead = 0` is the full text, unchanged. |
| `gen_perclass.py` | emits `pcs{tag}z` in `trc_pc_k{tag}z.F90` for each class in `parity_hgp_tags(lmax)`, built from the `dead` VRR and HRR; the digestion skips the odd components. The generated `pc_dispatch` module also carries `pc_has_variant(key)` (is there a variant at this key) and `pc_cost(key)` (modelled operations of one primitive quartet, 0 without a kernel), which the launcher uses to count the work a masked launch saves. |
| `gen_rys.py --dead z` | the same for a chunked Rys class: `trc_pc_rys{tag}z.F90`, `rys{tag}z`. The chunk body exists once per parity of the outer components' z power. It refuses (`SystemExit`) a class with no `FOCK_CHUNK_PLAN` entry, since only the chunked form has the per-chunk split. |
| `gen_rys_dispatch.py` | `--masked-classes` adds the `z` kernels to `rys_dispatch` and `rys_has_variant(key)`. |

The HGP z kernels are part of the committed set in `src/generated/`
(`trc_pc_k*z.F90`, refreshed with the rest by `-DTERCO_REGENERATE=ON`). The Rys
z kernels are not committed: CMake generates them into the build tree beside
the other Rys kernels, one `gen_rys.py {tag} --dead z` per tag in
`_rys_masked_classes`.

Which classes get a variant is a measured choice (the coverage and compile-cost
numbers are in the comment above `PARITY_HGP_TOP` in `gen_perclass.py`). The
exact HGP list is `parity_hgp_tags`; read it there rather than from this page.
Classes in `RYS_ROUTED` get their variant from `gen_rys.py`, not here, and the
swapped orderings in `PARITY_HGP_DROP` get none: `(dp|dd)` measures slower
masked than unmasked (-18 % on benzene, a 25 kB stack frame against 15.9 kB).

**Keep two lists in sync by hand.** `_rys_masked_classes` (in
`src/CMakeLists.txt`) and `PARITY_RYS_TOP` (in `scripts/gen_perclass.py`) name
the same Rys classes: CMake's decides which `gen_rys.py --dead z` kernels are
built, and `PARITY_RYS_TOP` decides which of those classes (plus their
bra/ket-swapped orderings, which production routes to HGP) `parity_hgp_tags`
covers. Nothing checks that they agree; keep these two in sync. If they drift,
nothing fails: a class in one list only loses part of its coverage, and its
launches fall back to the unmasked kernel.

---

## Adding a new integral type

Work outward from something that already exists rather than from the algebra.

1. **Find the closest existing generator.** Separable and multiplicative, like
   a multipole? Extend `gen_1e.py`. Coulomb-like with an auxiliary index?
   Start from `gen_df.py`, which is already a reduced `gen_vrr.py`.
2. **Emit one class first**, the simplest non-trivial one — `(p|s)` or
   `(p|p)`. Read the emitted Fortran. If you cannot check it by eye at that
   size, the generator is too clever.
3. **Give it its own module** unless you have a reason not to. See the
   compile-time trap below.
4. **Write the dispatcher last**, and key it on a formula that cannot drift —
   see the stale-include trap.
5. **Wire it into `src/eri/trc_integrals.F90`** (and re-export it from
   `trc_api.F90`), not into a caller. The wrappers there own the hand-off
   from the device-resident basis and pair list, the LMAX ceiling checks and
   any table pushes the kernel needs (the Rys root tables for the DF
   kernels); a kernel that reaches around them will work on the host and
   fail on the device.
6. **Validate against something outside terco** before believing anything. See
   *Oracle discipline*.

### Raising the angular momentum ceiling

For the **four-centre** kernels, `TERCO_LMAX` is the switch, and the cost is
`L⁴`. `TERCO_LMAX=4` builds g: HGP stops at d, Rys at f and the g classes up
to total L 9, MD exchange takes the rest and MD J forms J. `TERCO_LMAX=5`
builds h (energies only): every class with an h shell is MD exchange plus MD
J, because no h Rys class has a measured chunk plan and `gen_rys.py` refuses a
class without one. The one place that decides it is CMake's
`TERCO_RYS_H_CLASSES` (default empty): a canonical class tag listed there is
built as a Rys kernel instead and leaves the MD set, so a measurement that
finds Rys faster for some h class changes that list and the class's
`FOCK_CHUNK_PLAN` entry, nothing else. Every h class goes through the MD
engines. In a water hexamer in cc-pV5Z (1206 functions, nvfortran 26.9, V100)
a full Fock build takes 23.9 s: MD exchange 14.2 s over 145 classes, of which
the 111 classes with an h shell take 7.4 s (the 22 with total L <= 9: 2.3 s,
about 10% of the build) and the g classes without h 6.9 s; no class exceeds
0.41 s. On one small molecule (H2O2, cc-pV5Z, 292 functions, 0.8-1.0 s per
build) the time is launch overhead, about 2 ms per class launch whatever its
quartet count. The larger Boys table (order 20, per-thread scratch
`f(0:20)`) costs nothing measurable at `TERCO_LMAX` <= 4 (nvfortran 26.9,
`TERCO_LMAX=3`: water-40 cc-pVDZ, glycine-20 cc-pVTZ and water-40 def2-TZVP
per-iteration Fock times equal to the run-to-run spread, energies equal to
1e-11 Eh).

What h needed beyond the generators accepting `--lmax 5`:

| Table | Reach | Why |
|---|---|---|
| Boys (`gen_boys_table.py --mmax 20`) | orders 0..20 | `(hh|hh)` has L = 20. Regenerating reproduces every existing coefficient of orders 0..16 bit for bit; only the interval stride (`BOYS_MMAX + 1`) changes. `BOYS_TASYM` (the T from which the asymptotic form is exact to 1e-15) and the downward-recurrence reciprocals in `trc_boys_down.inc` were extended to 20 with the same mpmath criterion that produced the first 17 entries. |
| Rys roots (`gen_rys_roots.py -n 10, 11`) | 1..11 roots | The diagonal Schwarz kernel of an `(hh|` pair needs nroots = la + lb + 1 = 11, and an h Rys class of total L 20 would. Their asymptotic switchovers are X = 90 and 95, found the way 5..9 were (the weight error at a fixed X grows about two orders of magnitude per root). Only the Schwarz kernel of an h build reads them. |
| Diagonal Schwarz kernel (`gen_schwarz.py --lceil 5`) | l = 5 pairs | The committed kernel stops at g (`--lceil 4`, its own scratch sizes); an h build generates its own into the build tree. |
| Cartesian components (`gen_cartcomp.py --ceil`) and the spherical transform (`gen_sph.py --lmax`) | l = 4 shipped; 5 in an h build | h for the orbital basis: no path reads a table at l + 1 (the collocation, the AO permutation, the transform and the symmetry blocks take the l of a basis shell), and density fitting refuses an h orbital basis, so there is no i shell. They are PARAMETER arrays read in device kernels, so the shipped tables stay at l = 4. The gamess order stops at l = 4 (`cartorder.py` transcribes it no further), so `TERCO_LMAX=5` requires `TERCO_CART_ORDER=lexicographic`. |

The MD J Hermite stage of an h build is split: a module `trc_mdj_s<lp><lq>`
with lp >= 9 only calls one launcher per R batch, and each batch is its own
file `trc_mdj_s<lp><lq>b<n>` holding its `do concurrent` launcher and its
same-module `pure`, `routine seq` item routine, so the batches compile in
parallel (`SPLIT_LP`, `SPLIT_BATCHES` and `SPLIT_WEIGHT_EXP` in `gen_md_j.py`
carry the nvfortran measurements and the batch counts). Everything below
lp = 9, hence every LMAX<=4 module, is unchanged. The run-time effect of the
higher batch count (more launches, more repeated Boys work) is not measured on
a GPU.

The multipole, PCM, one-electron-gradient and density-fitting kernels keep
their own ceilings at `TERCO_LMAX=5` (g, f, g and g/g), so the generated
volume that grows with L is the MD set and the one-electron kernels only.

For **one-electron, multipole and density-fitting** kernels, momentum sits on
two or three centres, so they grow as `L²` or `L³` and f or g is affordable.
The multipoles are the exception: they stop at d whatever `TERCO_LMAX` is
(only the response code reads them, and their f and g classes were 20 and
41 minutes of nvfortran), and `trc_multipoles` stops on a basis above that.
They are generated at `--lmax 2` only because that is what the shipped set was
built with. The two ceilings are deliberately independent — a fitting basis
normally outranks the orbital basis, which is why `gen_df.py` defaults the
auxiliary ceiling to one above the orbital one (`--lmax 2` gives f on the
auxiliary shell, the shipped set) unless `--lmax-aux` says otherwise.

---

## Traps

Each of these cost real time. They are listed in the order they are likely to
bite.

### A stale generated file is a wrong number, not a failure

`gen_hrr.py` emits a dispatcher keyed on

```fortran
select case (((la*(LMAX + 1) + lb)*(LMAX + 1) + lc)*(LMAX + 1) + ld)
```

The key is built from `TRC_LMAX` **at compile time**; the `case` labels are
fixed **when the file is generated**. A file generated for `lmax 1` and
included in an `LMAX=2` build sends `(pp|pp)` to label 40 in a file whose
largest label is 15. There is no `case default`, so it falls through and
contributes nothing — while the classes where base 2 and base 3 coincide keep
working. Partly right is far worse than zero; a zero would have been noticed
immediately.

That happened, and it survived for a month because only the non-symmetric
Fock build reaches the generic kernel: every other check passes without
executing a line of it.

**Both generators now emit a guard:**

```fortran
#if TRC_LMAX != 1
#error "This .inc was generated for a different TRC_LMAX. Regenerate it."
#endif
```

**If you write a new generator whose output depends on a compile-time
constant, emit the same guard.** It converts an entire class of silent wrongness
into a compile error, and it is four lines.

### A transfer about the wrong centre cancels

The nuclear-attraction class kernel (`emit_class` in `gen_1e.py`) builds the
Obara-Saika table PER PRIMITIVE PAIR about the centre that keeps the transfer
benign. Building about A and moving all of b across the bond with
`C(b,p) AB^(b-p) [a+p|0]` cancels when A's primitive is diffuse and B's tight:
the product centre sits almost on B, the sum is a large alternating one, and the
loss grows like (exponent ratio x |AB|)^lb. Measured V relative error against
a quad-precision copy of the same kernel, ratio 25, |AB| = 2.5: 1.6e-12 at
l = 3 (f) and 1.8e-11 at l = 4 (g); with the choice below at most 2.2e-14.
Which shell is first changes nothing for la = lb; the exponents decide. When
beta > alpha the table is built about B and (a|b) is read from the mirrored
transfer `C(a,p) BA^(a-p) [0|b+p]`, otherwise about A. Both branches are in the
same `pure` item, with the same scratch. The per-primitive branch costs no
measurable time: at w172 cc-pVTZ on a V100 the one-electron step takes 1.79 s
with it and 1.78 s with the table always built about A (min of three, same
build otherwise). Overlap and kinetic (a different
recurrence) showed no such loss in the same scan (S 2e-14, T 1.2e-13 at ratio
60). The one-electron GRADIENT kernels (`--deriv-dir`) transfer about A: their
error, same scan, T+V total relative: d 7e-15 at ratio 25 and 1.2e-13 at 60, f
4e-13 and 5e-12, against 1e-14 when the tight primitive is on A. The PCM and
multipole kernels were not scanned. `check_one_e_cancellation` guards the base
kernels. The two-electron diagonal Schwarz kernel has the same kind of loss,
there fixed by building on the higher-l shell (`gen_schwarz.py`).

The base driver (`trc_1e_kernels`) launches one kernel per class and wraps the
whole call in one `enter data` / `exit data` pair for the three nao x nao
matrices and the shell arrays. Without it each launch maps the matrices
itself: at w172 cc-pVTZ every launch cost 0.47 s whatever the class held (a
376-pair class cost the same as a 275000-pair one), and the one-electron step
took 6.5 s against 1.8 s with the region.

### nvfortran treats a rank mismatch as a warning

```fortran
real(dp) :: jmat(ndens, nao, nao)
jmat(mu, nu) = ...          ! two subscripts. Compiles. Runs. Wrong.
```

This is `NVFORTRAN-W-0155`, a **warning**, in a build log with a hundred files
in it. It has bitten twice, on different arrays, and the second time only
surfaced because an unrelated change caused that block to be compiled for the
first time. When adding an index to an array — as batching did with `ndens` —
grep for every reference rather than trusting the compiler to find them.

### The compile-time wall is real and arrives suddenly

Two instances, both fixed by splitting rather than by optimising:

- **39 multipole components fused into the S/T/V kernel.** One
  `!$acc routine seq` body per class; NVVM ground for over **thirty minutes** at
  LMAX=2 without finishing. Split into its own module: **2m27s**. Both
  quantities are computed once per geometry, so sharing the 1-D tables saved
  nothing and cost everything.
- **The unrolled recurrence in the generic kernel at LMAX=2.** The old shared
  kernel held two copies (the non-symmetric one remains), so unrolling it put
  twice the entire per-class kernel set into one translation unit. Still compiling after twenty-five minutes. The unroll
  is now emitted only for `LMAX<=1`.

The rule that falls out: **one module per class, and never fuse two quantities
into one device routine because they share intermediates.** Sharing arithmetic
that is not hot is not an optimisation.

### Gill's generation-step sieve

`gen_vrr.py` implements the sieve, and it is what makes d functions compile at
all — `(dd|dd)` drops from 3683 VRR statements to 2179.

It is **not** dead-code elimination, and implementing it as such gives exactly
zero, because the compiler already does that. The sieve keeps the complete
auxiliary list and removes any node **every one of whose consumers can be
formed from something else still on the list**, then iterates to a fixed point.
The removed nodes are ones that were *reachable and useful* — they are simply
not the cheapest route to anything.

If you extend the sieve, the fixed-point iteration is the part to be careful
with: removing a node can make another removable, and stopping after one pass
leaves most of the win on the table.

---

## Porting the directives to OpenMP

There are two scripts and they run in a fixed order:

```sh
python3 tools/dc_to_omp.py  --target cpu --write src
python3 tools/acc_to_omp.py --target cpu --translate-atomics --write src
```

1. **`dc_to_omp.py`** rewrites `do concurrent` as OpenMP worksharing, maps
   `local(...)` to `private(...)`, and **strips `pure`** from every procedure
   that ends up holding a worksharing directive or an atomic — cascading to
   their pure callers, since a pure procedure may only call pure ones.
2. **`acc_to_omp.py`** then translates the data directives and, with
   `--translate-atomics`, the atomics. That flag is only legal *after* step 1,
   because OpenMP forbids an atomic in a `PURE` procedure and OpenACC does not.

Reversing the two produces source that does not compile. CI runs both, builds
the result, and validates it **on four threads**.

### Three traps this port walked into, all of them silent

**A `do concurrent` that does not name what it assigns becomes a race.** The
standard privatises a scalar assigned before it is read, so omitting
`local(...)` is correct as written — and the moment the construct becomes
`!$omp parallel do`, whose default is *shared*, that scalar is one variable
torn between every thread. `fock_all_nosym` had exactly one such loop and it
was wrong after conversion while everything else passed.
`tools/dc_locality_lint.py` now refuses one, and CI runs it.

**A directive behind a preprocessor macro is invisible to a line-based scan.**

```fortran
#define FG_ATOMIC !$acc atomic update
```

does not begin with `!$acc`, so the converter never saw it, and every use of
the macro expanded to OpenACC in a tree that was otherwise OpenMP. Under a
compiler without `-acc` that is an inert comment — for an *atomic*, a silent
race. `acc_to_omp.py` now transforms the replacement text of a `#define` too.

**A race is invisible on one thread.** Both of the above passed at
`OMP_NUM_THREADS=1` and failed at 8, with the enumerated digestion disagreeing
with the folded one by a factor of 0.94 on a symmetric density — where the two
are the same operator by construction. That is why the CI job sets a thread
count rather than trusting the runner's default, and why `check_nosym` exists
at all.

### What this port is, and is not

`--target cpu` gives host multicore. A genuine **offload** port would use
`--target gpu`, which emits `!$omp target teams distribute parallel do` — the
same scripts, and untested here because validating it needs a machine with
both a GPU and an OpenMP-offload toolchain. The pieces are in place: the
purity that blocked the atomics is removed by step 1, and the device routines
carry `!$omp declare target` from `!$acc routine seq`.

## Oracle discipline

A new comparison harness is untested code like any other.

**Validate the oracle on a quantity you already trust before letting it convict
anything.** The multipole checker dumps the *overlap* alongside the multipoles
and refuses to compare a single component until that agrees. That control was
written last and should have been written first: two days went into a
disagreement that was in the reference system, not the kernel — it had a
contracted shell, and pyscf renormalises contracted shells to unit self-overlap
where terco's reference did not. Two different basis sets, being compared.

Practical consequences for a new check:

- **Use uncontracted shells** when comparing against another program, unless
  you have verified both normalise contractions identically. One primitive has
  nothing to renormalise.
- **Put the centres off-axis and make them unequal.** A symmetric test system
  makes half the possible component-ordering errors invisible: with everything
  on `z`, the `x` and `y` moments coincide.
- **Prefer a control that must hold by construction** over a recorded number.
  The folded and enumerated digestions must agree on a symmetric density; that
  is a stronger statement than any tolerance against a stored file, and it is
  what found the stale-include bug.

When two outputs that are *generated from the same expression* disagree — `xy`
and `yx` of a Cartesian tensor, say — stop reading the kernel. Identical code
cannot produce different numbers. The fault is in the addressing, and that
realisation was available on day one of a hunt that took considerably longer.

---

## Regenerating

```sh
# in-tree, refreshing the committed LMAX=2 set
cmake -S . -B build -DCMAKE_Fortran_COMPILER=nvfortran -DTERCO_REGENERATE=ON

# a different ceiling, into the build tree only
cmake -S . -B build-l1 -DCMAKE_Fortran_COMPILER=nvfortran -DTERCO_LMAX=1
```

Or call them directly, which is what CMake does:

```sh
python3 scripts/gen_perclass.py --lmax 2 --split src/generated
python3 scripts/gen_1e.py --lmax 2 --base-dir src/generated
python3 scripts/gen_1e.py --lmax 2 --multipole-dir src/generated
python3 scripts/gen_1e.py --lmax 2 --pcm src/generated/trc_pcm_kernels.F90
python3 scripts/gen_1e.py --lmax 2 --pcm-grad-dir src/generated   # one module per class, what CMake calls
python3 scripts/gen_df.py --lmax 2 --lmax-aux 4 --unroll-max-comp 81 --split src/generated
python3 scripts/gen_df_grad.py --lmax 2 --lmax-aux 4 --unroll-max-comp 135 --unroll-roots-max-comp 0 \
    --split src/generated
```

`[1]` in the sources refers to the first reference in `docs/sphinx/citations.md`.

**After regenerating, run `ctest` and `test/validation.sh`.** The generators have no tests of their own;
the emitted code is what is tested, and it is tested against libfint and pyscf
rather than against a stored copy of its own output.

### Two nvfortran compile limits and one miscompile at LMAX=5

The two limits and the miscompile below are measured with nvfortran 26.5 (the miscompile also with 26.9) and the flags of a Release GPU build:
`-stdpar=gpu -acc -gpu=cc70,mem:separate -Mpreprocess -traceback -DTRC_DEVICE
-fast -O3 -fPIC` (`-gpu=cc70` is `TERCO_GPU_ARCH`).

The MD exchange dispatch (`trc_mdg_kernels`) `use`s every class module, and a
module-level `parameter` table is written into the `.mod` in full. With all
145 classes the imported `.mod` volume was 131 MB and fort1 stopped with
"too many ILIs to hash" (40 classes / 86 MB compile, 50 / 95 MB do not). A
class with an h shell (`local_tables` in `gen_md_k.py`) declares its
(p, q) -> r table and sign table inside the two item routines that read them,
so the `.mod` stays small (k5333: 1.26 MB to 98 KB) and ptxas resource usage
(registers, stack, spills, cmem) is unchanged. Classes up to g keep the text
they had. The tables are now per-thread locals of the item; whether the device
materialises them per call or places them in constant memory is unmeasured, so
time one (hh|hh) Fock build against the module-parameter form.

One-electron classes with an h shell (`split_class` in `gen_1e.py`) are emitted
as the class routine plus, per transfer direction, a recurrence routine and a
transfer routine and a driver routine over nuclei, all same-module `pure`
`!$acc routine seq`. Arithmetic and accumulation order are unchanged (S, T, V
are byte-identical on the host). It cuts the front end but not libnvvm, whose
time follows the straight-line volume of the transfer: k55 1753 s to 1244 s,
k53 205 s to 160 s. Flags (`-O1`, `-Mnoinline`, `-Mnovect`) change nothing.

The third thing is a miscompile, not a compile limit: at `-O3` nvfortran 26.5
(26.9 compiles the same routine correctly at `-fast -O3`) turns one generated MD J Hermite item (`[10|8]` batch 3 of 18) into a kernel
that reads `Dt()` through a garbage address on a V100. `O2_ITEMS` in
`gen_md_j.py` names the batch by its content and the generator emits
`!pgi$r opt=2` before that one item routine, inside `#ifdef
TRC_NVHPC_O3_ITEM_BUG`, which CMake defines for nvfortran older than 26.9
(26.9 is clean at `-O3`; 26.5 is affected; earlier versions untested and
treated as affected); the constant's comment has the
measurements and what is unknown (the run-time cost of the `-O2` item, which
also stays out of line, is not measured, and neither is whether the cure is
the lower level or the de-inlining). The generator fails if the key stops
matching exactly one batch. `.claude/context/gpu-pitfalls.md` has the smoke
test that any h build and any nvfortran upgrade must run on a device.
