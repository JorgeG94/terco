cmake_minimum_required(VERSION 3.28)

project(
  "TERCO"
  LANGUAGES Fortran
  VERSION 0.1.0
  DESCRIPTION "A GPU accelerated quantum chemistry package")
set(project_name terco)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# GNUInstallDirs picks lib or lib64 from the pointer size, which CMake takes
# from a language's ABI probe. NVHPC's Fortran probe (26.3, aarch64) leaves it
# unset, so GNUInstallDirs warns and cannot choose. terco is 64-bit only.
if(NOT CMAKE_SIZEOF_VOID_P)
  set(CMAKE_SIZEOF_VOID_P 8)
endif()
include(GNUInstallDirs)
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}/cmake/modules")
# Named for the project, not `print_status`: PIC ships a module by that name
# and does `include(print_status)` itself. With terco's module path searched
# first, a shared name means PIC includes OURS and then cannot find its own
# function.
include(terco_print_status)

# ---------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------

#
# The four-centre angular momentum ceiling.
#
# Not a preference. The four-centre kernels are generated one per (la,lb,lc,ld)
# class, so the count goes as L^4: LMAX=1 is 16 classes, LMAX=2 is 81 and
# (dd|dd) alone is twenty thousand lines. BOYS_MMAX caps la+lb+lc+ld at 16,
# which covers g (gg|gg needs 16), so f and g no longer need a larger Boys
# table -- the remaining obstacle past 2 is compile time.
#
# HGP stops at d. LMAX=3 keeps HGP's d set exactly as at LMAX=2 and builds
# every class with an f shell as a Rys kernel only (trc_rys_select.F90's
# HGP_LMAX).
#
# LMAX=5 adds h (energies only; the 16 check_h_vs_pyscf cases pass on the host
# and on a V100 with nvfortran 26.9; nvfortran older than 26.9 needs the
# Hermite-item -O2 workaround, which is switched on below. CI does not build
# it): every class
# with an h shell goes to the McMurchie-Davidson engine (src/CMakeLists.txt, TERCO_RYS_H_CLASSES
# lists the exceptions) and BOYS_MMAX = 20 covers (hh|hh). The density-fitting,
# PCM, multipole and gradient kernels keep their own ceilings (below and
# src/CMakeLists.txt) and refuse an h basis. TERCO_CART_ORDER=gamess stops at 4
# (cartorder.py transcribes that order through g only).
#
# 2 is the shipped configuration and the one whose generated sources are in the
# repository. Anything else is regenerated into the build tree, which needs
# Python 3.
#
set(TERCO_LMAX
    "2"
    CACHE STRING "Four-centre angular momentum ceiling (0=s, 1=p, 2=d, 3=f, 4=g, 5=h: g above TERCO_RYS_G_LTOT and every h class on the MD engine)")
set_property(CACHE TERCO_LMAX PROPERTY STRINGS 0 1 2 3 4 5)

#
# The density-fitting kernels' orbital ceiling (gen_df.py --lmax). Empty
# follows TERCO_LMAX. gen_df.py now emits one module per class
# (src/CMakeLists.txt's --split, same reason gen_perclass.py's does), but
# before that split, at TERCO_LMAX=3 nvfortran spent over two hours on the
# single monolithic file and had not finished, while nothing in the
# four-centre f path uses it -- raising this alone (src/CMakeLists.txt
# sends it to the build tree, never src/generated) is how the per-class
# split is exercised without pulling in TERCO_LMAX's unrelated Rys
# four-centre sweep. 2 keeps the shipped DF orbital set; RI-MP2 and the
# trc_df_* entry points then stop on an orbital basis above d.
#
set(TERCO_DF_LMAX
    ""
    CACHE STRING "Density-fitting orbital angular momentum ceiling (empty: TERCO_LMAX, at most 4)")

#
# The density-fitting kernels' AUXILIARY ceiling (gen_df.py --lmax-aux),
# separate from TERCO_DF_LMAX above: a fitting basis normally outranks the
# orbital basis by one, so this used to just follow TERCO_DF_LMAX + 1 (the
# shipped set was --lmax 2 --lmax-aux 3). Decoupled because the usual
# auxiliary sets (def2-universal-jkfit, cc-pVDZ-RIFIT) carry g shells on
# O/C/N regardless of how modest the ORBITAL basis is -- cc-pVDZ (d) is
# plenty for the orbital side, but its matching fit needs g on the
# auxiliary one. 4 (g) is now the shipped default: raising TERCO_DF_LMAX
# alone (an f orbital build) still gets --lmax-aux 4, not 5, unless this
# is raised too.
#
set(TERCO_DF_LMAX_AUX
    "4"
    CACHE STRING "Density-fitting auxiliary angular momentum ceiling (gen_df.py --lmax-aux)")

# The ceilings the generators and the kernels have been built and checked to.
# TERCO_LMAX stops at h: the Boys function a four-centre class needs has the
# order of its total angular momentum, 4*LMAX, and the tabulated one (BOYS_MMAX
# in src/core/trc_boys.F90) ends at 20; the Rys path is also capped by its 11
# root tables, which LMAX=6 (13 roots) exceeds. A higher ceiling cannot give
# right numbers.
# The density-fitting ceilings (orbital TERCO_DF_LMAX and auxiliary
# TERCO_DF_LMAX_AUX) go to h too: the kernels are generated, and the Cartesian
# and spherical tables are extended to l = 5 for either (src/CMakeLists.txt),
# but nothing past g has been compared with a reference (an h auxiliary basis
# has been, for the water RI-CCSD(T) energy). Above h they are refused: the
# tables stop at l = 5.
if(TERCO_LMAX GREATER 5)
  message(FATAL_ERROR "TERCO_LMAX=${TERCO_LMAX}: LMAX>5 is not currently supported, please open an issue")
endif()
if(NOT "${TERCO_DF_LMAX}" STREQUAL "" AND TERCO_DF_LMAX GREATER 5)
  message(FATAL_ERROR "TERCO_DF_LMAX=${TERCO_DF_LMAX}: the density-fitting orbital ceiling above 5 (h) is not "
                      "currently supported, please open an issue")
endif()
if(TERCO_DF_LMAX_AUX GREATER 5)
  message(FATAL_ERROR "TERCO_DF_LMAX_AUX=${TERCO_DF_LMAX_AUX}: the density-fitting auxiliary ceiling above 5 (h) "
                      "is not currently supported, please open an issue")
endif()
if(NOT "${TERCO_DF_LMAX}" STREQUAL "" AND TERCO_DF_LMAX GREATER 4)
  message(WARNING "TERCO_DF_LMAX=${TERCO_DF_LMAX}: density fitting with h orbital shells is built but no h "
                  "density-fitting number has been compared with a reference (through g it has); "
                  "TERCO_LMAX=5 is needed to run an h orbital basis through the four-centre path")
endif()

#
# TESTING ONLY -- never set by a shipped build. gen_df.py routes a class
# above gen_df.py's SHIPPED_L/SHIPPED_LA (la > 2, lb > 2 or lc > 3 for a
# three-centre class; la > 3 or lc > 3 for a two-centre one) to a Rys
# quadrature body instead of the written-out VRR+HRR -- see that script's
# module docstring. This forces the Rys body onto classes that would
# otherwise keep the VRR+HRR, so the two can be compared element-wise on
# exactly the same (shell pair, auxiliary shell): 'all' forces every class,
# or a comma-separated list of gen_df.py's own class-digit tags (--force-rys
# --help). Threaded straight through to gen_df.py --force-rys; empty means
# "don't pass the flag at all", which is what every normal configuration
# does.
#
set(TERCO_DF_FORCE_RYS
    ""
    CACHE STRING "TESTING ONLY: force gen_df.py's Rys body onto these classes ('' / 'all' / tag list)")
mark_as_advanced(TERCO_DF_FORCE_RYS)

#
# The within-shell Cartesian component order every AO-indexed quantity terco
# produces uses: Fock/J/K, the one-electron matrices, multipoles, DF tensors,
# AO values on the grid, and the density blocks read back in. ORDER ONLY --
# this does not apply GAMESS's per-component sqrt3/sqrt5 normalisation, which
# is a separate decision at the API boundary.
#
# lexicographic (the default) is libcint's own order -- the exponent triples
# in descending lexicographic order, x < y < z alphabetically on the labels
# -- and it is exactly today's behaviour: a lexicographic build needs no new
# -D flag anywhere (src/CMakeLists.txt), so the shipped src/generated and an
# `fpm build`, which passes none, are unaffected. gamess switches d and f
# (s and p are unchanged, being identical in both orders) to GAMESS's own
# order; see scripts/cartorder.py for both tables and their sourcing.
#
# "libcint" is accepted as an alias, same as cartorder.py's own ORDERS dict
# (src/CMakeLists.txt normalises it), so a command line written against the
# old name still works.
#
set(TERCO_CART_ORDER
    "lexicographic"
    CACHE STRING "Within-shell Cartesian component order (lexicographic, gamess)")
set_property(CACHE TERCO_CART_ORDER PROPERTY STRINGS lexicographic gamess libcint)

set(TERCO_GPU_ARCH
    "cc70"
    CACHE STRING "Target GPU architecture, as nvfortran spells it (cc70, cc80, ...)")

#
# The CUDA version the device code is built for, and with it the directory
# `-cudalib` takes cuBLAS and cuSOLVER from: nvfortran resolves
# `-cudalib=cublas,cusolver` to `$NVHPC_ROOT/math_libs/<version>/lib64`, and
# when its default version -- the driver's, or NVHPC_CUDA_HOME's -- has no
# such directory, the link fails with "cannot find -lcusolver" and no path
# named. Perlmutter's NVHPC 26.5 defaults to CUDA 13.2 and ships the math
# libraries for other versions. Empty leaves the compiler's default; a
# version, spelled as `ls $NVHPC_ROOT/math_libs` shows it (12.4, 12.9),
# becomes `-gpu=...,cudaX.Y`, which selects code generation and the math
# libraries together, so the two cannot disagree.
#
set(TERCO_CUDA_VERSION
    ""
    CACHE STRING "CUDA version to build against (empty: nvfortran's default), e.g. 12.9")

option(TERCO_ENABLE_TESTING "Build the correctness checks" ON)
# The checks labelled LONG (test/CMakeLists.txt) take most of the suite's
# time, check_xc_grad_fd alone ~35 min on a CPU build. OFF registers them
# DISABLED, so a plain `ctest` skips them; CI configures ON and picks them
# per run with -L/-LE LONG (.github/workflows/ci.yml).
option(TERCO_LONG_TESTS "Run the checks labelled LONG under a plain ctest" OFF)
option(TERCO_BUILD_APP "Build and install the terco command line program" ON)
#
# Ranks. The Fock build splits the sorted quartet list across ranks -- every
# nranks-th item from the rank -- and sums the result; one device per rank.
# OFF builds pic-mpi's single-rank backend behind the same API, so the code
# is identical either way and a build without MPI is rank 0 of 1.
#
option(TERCO_ENABLE_MPI "Split the Fock build over MPI ranks, one device each" OFF)
#
# Geometry optimisation, driven by DL-FIND through libdlfind (Kjell
# Jorner's C-API wrapper around J. Kaestner's DL-FIND). OFF by default for
# a licensing reason, not a size one: DL-FIND and libdlfind are
# LGPL-3.0-or-later, and this library is not, so pulling that code in is
# the builder's choice. With this ON, src/opt/CMakeLists.txt fetches
# libdlfind (cmake/modules/Findlibdlfind.cmake) and builds a SEPARATE
# shared library, libterco_opt (its own C ABI, include/terco_opt.h),
# linked by terco_cli (src/cli/CMakeLists.txt) and installed/exported
# alongside libterco for any other caller (terco::terco_opt) -- never
# linked into libterco itself, so the LGPL relink obligation and
# DL-FIND's `error stop` never reach the library. With this OFF, neither
# libterco_opt nor its header is built at all, and terco_cli's --opt is
# refused with a clear message (src/cli/trc_dlfind_stub.F90).
#
option(TERCO_ENABLE_DLFIND "Build the --opt geometry optimiser against libdlfind (LGPL-3.0-or-later)" OFF)
#
# Two different "regenerate" switches:
#
# TERCO_REGENERATE rewrites the COMMITTED kernels in src/generated in place,
# from the generators, so that a diff shows whether the committed set still
# reproduces. It always runs its generators.
#
# TERCO_FORCE_REGENERATE is about the BUILD tree. Every configure
# regenerates what it needs there (the Rys kernels; the whole kernel set
# when TERCO_LMAX, TERCO_DF_LMAX, TERCO_CART_ORDER or TERCO_DF_FORCE_RYS
# leave the shipped configuration) only when a generation stamp says the
# generators, their inputs or their options changed (src/CMakeLists.txt,
# GENERATION STAMPS). ON ignores the stamps for one configure and then
# turns itself back OFF. Editing a generator needs neither: the next build
# reconfigures and regenerates on its own.
#
option(TERCO_REGENERATE
       "Regenerate the committed kernels in-tree rather than using them" OFF)
option(TERCO_FORCE_REGENERATE
       "Regenerate the build-tree kernels once, ignoring the generation stamps" OFF)
#
# Rys quadrature is always built: it is the only source of the analytic
# two-electron gradient (eri%gradient), every class above d, and the Fock
# build of the heavy d classes gen_rys.py's FOCK_RYS_DEFAULT lists, where
# its chunked kernels beat HGP's; HGP stays the energy path for the rest,
# and TRC_RYS_CLASSES overrides either way at runtime (trc_rys_select.F90).
# Its cost is compile time --
# roughly 25 CPU-minutes of extra nvfortran GPU compilation, measured per
# object (the chunked heavy gradient classes run to 1-3 min each) -- and
# Python 3 at configure time, which generates the per-class kernels into
# the build tree.
#
# Unroll the Rys kernels' root and component loops (scripts/rys_inline.py's
# UNROLLED MODE) for every class whose Cartesian component count na*nb*nc*nd
# is at most this -- passed straight through to gen_rys.py/gen_rys_grad.py's
# --unroll-max-comp. A class above the threshold keeps today's array/loop
# form. "0" (not unrolling anything) is only useful as a measurement
# baseline; "inf"/"all" unrolls every class, including (dd|dd), which is a
# compile-time measurement point, not a build anyone should ship.
#
# 81 is MEASURED, not a guess (w172, 6-31G*, one GPU): the gradient drops
# from 14.74 s to 10.76 s at 1e-10 (-27%) and 30.59 s to 22.67 s at 1e-13
# (-26%) going from 0 to 81, every class below the threshold matching its
# own e31f06a timing exactly where it is NOT yet unrolled (a built-in
# regression check). Raising the ceiling to 243 unrolls three more classes
# ((dp|pp), (dp|ds), (ds|dd)) but changes the measured total NOT AT ALL
# (10.91 s / 22.89 s, within noise of 81's number) while costing 330-530 s
# of EXTRA serial compile time PER CLASS for those three alone -- compile
# cost that buys nothing. 81 is the point past which unrolling stops paying
# for itself.
#
set(TERCO_RYS_UNROLL_MAX
    "81"
    CACHE STRING "Unroll Rys classes with na*nb*nc*nd <= this ('inf'/'all': every class)")
#
# The --df gradient's derivative kernels (gen_df_grad.py) unroll their
# COMPONENTS for every class with na*nb*nc <= this, inside a run-time root
# loop (--unroll-roots-max-comp 0: one copy of the 2D/HRR/fold text, not
# nroots). MEASURED on a V100, gly10/cc-pVDZ, per class against the loop
# form: (pp|f) 5.8 -> 2.0 ms, (dp|d) 6.1 -> 3.1 ms, (dp|g) 2.9 -> 2.0 ms;
# the classes at or below 81 run the same as with their roots unrolled too
# (within 3%), in a third of the text. 135 takes (pp|f), (pp|g), (ds|g),
# (dp|d) and (dd|p) too; 270 would add (dp|f), (dp|g) and (dd|d) for 1-2%
# of the gradient (gly10 0.732 -> 0.721 s, w40 1.603 -> 1.575 s) at 65% more
# nvfortran compile (121 -> 199 s summed) and 31% more text; 81 would leave
# the five classes above in the loop form, 2-3x slower each. The shipped set
# is 25.2k lines (59.8k with the old 81-everything-unrolled rule).
#
set(TERCO_DFG_UNROLL_MAX
    "135"
    CACHE STRING "Unroll the DF-gradient kernels' components for classes with na*nb*nc <= this")
#
# Cap the widest pair-table kernel of each class (eri%gradient_pairs) at the
# width PAIRS_RULE in scripts/gen_rys_grad.py names. OFF: every width the
# Gamma budget allows, as the generator's default. ON removes kernels only,
# so it never adds compile time; it changes which widths the dispatcher
# runs, so the output is a different build tree (the committed
# src/generated is not involved). See docs/GENERATORS.md.
#
option(TERCO_GRAD_PAIRS_CAP
       "Generate each gradient pair-table kernel no wider than gen_rys_grad.py's PAIRS_RULE" OFF)
#
# Shared by default. The one consumer that matters, metalquicha, is built
# with gfortran and reaches terco through the C ABI, and a static libterco
# from nvfortran cannot be linked by another compiler: its device code, the
# OpenACC runtime and now cuBLAS and cuSOLVER all expect nvfortran's own
# link step. A shared library takes that step once, here, with the rpath
# baked in, and hands the consumer an ordinary .so with a C symbol table.
# OFF is for terco's own tests and nvfortran consumers, where either works.
#
option(TERCO_BUILD_SHARED
       "Build a shared library, for host codes built with another compiler" ON)

#
# The GPU build needs NVHPC: `-stdpar=gpu` is what turns `do concurrent` into
# device kernels, and no other compiler does that today.
#
# A CPU build is still worth having, and not as a fallback anyone should run
# production on. It is the only configuration a CI runner without a GPU can
# compile and VALIDATE, and validating on the host is what makes a green CI
# mean something: `do concurrent` is serial there, the OpenACC directives are
# inert comments, and the integrals must come out the same. A number that
# depends on the offload model is a bug in the offload model.
#
option(TERCO_ENABLE_GPU "Offload with -stdpar=gpu (needs NVHPC)" ON)
# the multicore build is not intended to be competitive against established packages
option(TERCO_ENABLE_MULTICORE
       "Host build with -stdpar=multicore -acc=multicore (needs NVHPC)" OFF)
if(TERCO_ENABLE_GPU AND TERCO_ENABLE_MULTICORE)
  message(FATAL_ERROR "TERCO_ENABLE_MULTICORE needs -DTERCO_ENABLE_GPU=OFF")
endif()
if(TERCO_ENABLE_MULTICORE AND NOT CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
  message(FATAL_ERROR "TERCO_ENABLE_MULTICORE requires the NVHPC Fortran compiler")
endif()
#
if(TERCO_ENABLE_GPU AND NOT CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
  message(
    FATAL_ERROR
      "TERCO_ENABLE_GPU=ON requires the NVHPC Fortran compiler (found "
      "'${CMAKE_Fortran_COMPILER_ID}'). Configure with "
      "-DCMAKE_Fortran_COMPILER=nvfortran, or -DTERCO_ENABLE_GPU=OFF for a "
      "host build.")
endif()

add_subdirectory(cmake)

#
# BEFORE anything creates a target, PIC included.
#
# CMake reads this when a target is CREATED, to initialise that target's
# POSITION_INDEPENDENT_CODE property -- so setting it after `find_package(pic)`
# leaves PIC's static library built without -fPIC, and linking it into a shared
# libterco.so then fails:
#
#     relocation R_X86_64_32 against `.rodata' can not be used when making a
#     shared object; recompile with -fPIC
#
# Which only shows up with TERCO_BUILD_SHARED=ON, i.e. exactly the
# configuration a host code built with another compiler needs.
#
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
# CMake 3.28 defines no PIC flag for the LLVMFlang compiler id (amdflang), so
# the property above silently adds nothing and libterco.so fails to link.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang" AND NOT CMAKE_Fortran_COMPILE_OPTIONS_PIC)
  set(CMAKE_Fortran_COMPILE_OPTIONS_PIC -fPIC)
endif()

set(PIC_ENABLE_TESTING
    OFF
    CACHE BOOL "" FORCE)
# NVTX ranges for Nsight Systems, through pic's profiler (pic_profiler):
# each RI-MP2 step is a named range on the timeline. Off by default; the
# calls are no-ops then. pic sets only its compile define, so the NVTX
# library is linked below, on terco's own target.
option(TERCO_NVTX "NVTX ranges for Nsight Systems (NVHPC builds)" OFF)
if(TERCO_NVTX)
  set(PIC_USE_NVTX
      ON
      CACHE BOOL "" FORCE)
endif()
find_package("pic" REQUIRED)

set(main_lib terco)
if(TERCO_BUILD_SHARED)
  add_library(${main_lib} SHARED)
else()
  add_library(${main_lib} STATIC)
endif()
add_library(terco::${project_name} ALIAS ${main_lib})

#
# TRC_FOCK6 folds the eight-fold permutational symmetry into six atomic
# updates per quartet. Not optional
# TODO(JORGE): should remove maybe and make it always a default 
#
target_compile_definitions(${main_lib} PRIVATE TRC_LMAX=${TERCO_LMAX}
                                               TRC_FOCK6)
#
# TRC_CART_ORDER: 0 = lexicographic, 1 = gamess. Defined ONLY for gamess, left
# UNDEFINED for the default: every guard this feature adds reads as
# `#if TRC_CART_ORDER != 0`, and the C preprocessor treats an undefined
# identifier in an `#if` as 0, so a lexicographic build -- fpm's included,
# which passes no -D flags at all -- needs no new define to pass every guard.
# The "libcint" alias is normalised here too (src/CMakeLists.txt does its own
# copy of this same normalisation, for the generator calls it makes below
# `add_subdirectory(src)`; both read the same TERCO_CART_ORDER cache entry).
#
if(TERCO_CART_ORDER STREQUAL "libcint")
  set(TERCO_CART_ORDER "lexicographic")
endif()
if(TERCO_CART_ORDER STREQUAL "gamess")
  target_compile_definitions(${main_lib} PRIVATE TRC_CART_ORDER=1)
elseif(NOT TERCO_CART_ORDER STREQUAL "lexicographic")
  message(FATAL_ERROR "TERCO_CART_ORDER must be lexicographic or gamess, "
                      "got '${TERCO_CART_ORDER}'")
endif()
#
# TRC_MPI_DEVICE: MPI is handed device buffers directly (a CUDA-aware MPI)
# rather than staged through the host. The default for a run; the
# environment variable TERCO_MPI_DEVICE=0/1 overrides it (trc_mpi_device).
# Defined only when on, like TRC_CART_ORDER: an undefined name reads as 0.
#
if(TERCO_ENABLE_GPU AND TERCO_ENABLE_MPI)
  set(_terco_mpi_device_default ON)
else()
  set(_terco_mpi_device_default OFF)
endif()
option(TERCO_MPI_DEVICE "Hand MPI device buffers directly (CUDA-aware MPI)"
       ${_terco_mpi_device_default})
if(TERCO_MPI_DEVICE)
  target_compile_definitions(${main_lib} PRIVATE TRC_MPI_DEVICE=1)
endif()
#
# The unrolled VRR/HRR go into the non-symmetric kernel (one_bin_item_nosym)
# only, and only at LMAX<=1: unrolling it at LMAX=2 puts the entire per-class
# recurrence set into one translation unit and nvfortran does not finish.
# Every SCF quartet goes through a per-class kernel that is unaffected, so
# the 2.4x the unroll is worth there buys nothing an SCF can see.
#
if(TERCO_LMAX LESS_EQUAL 1)
  target_compile_definitions(${main_lib} PRIVATE TRC_UNROLL_VRR TRC_UNROLL_HRR)
endif()

add_subdirectory(src)

# libterco_opt: the geometry optimiser, its own shared library (TERCO_
# ENABLE_DLFIND's own comment above, and src/opt/CMakeLists.txt for why
# it is separate from ${main_lib}). Added here, right after ${main_lib}
# itself exists and before test/ and app/, which both link it.
if(TERCO_ENABLE_DLFIND)
  add_subdirectory(src/opt)
endif()

#
# cuSOLVER and cuBLAS, for the SCF's eigenproblem and products
# (src/core/trc_linalg.F90). A LINK option on terco's own target, PUBLIC so that
# anything linking libterco with nvfortran gets it too -- and NOT in
# CMAKE_Fortran_FLAGS, where it reached every target in the tree: pic's own
# `app`, fetched as a dependency, was then asked to link CUDA math libraries
# it has no use for, and failed wherever the NVHPC install lacks them for
# the driver's CUDA version. The NVHPC modules the source `use`s come from
# the compiler's include path and need nothing at compile time.
#
if(TERCO_ENABLE_GPU)
  if(TERCO_NVTX)
    target_link_options(${main_lib} PUBLIC -cudalib=cublas,cusolver,nvtx)
  else()
    target_link_options(${main_lib} PUBLIC -cudalib=cublas,cusolver)
  endif()
endif()

#
# The AMD GPU build: the OpenMP-offload port of the source (tools/port_to_omp.sh
# runs tools/dc_to_omp.py then tools/acc_to_omp.py, `--target gpu`) compiled by
# amdflang, with hipBLAS and hipSOLVER in place of cuBLAS and cuSOLVER
# (src/core/trc_hip.F90 declares them as C interfaces, so hipfort is not
# needed). Exclusive with TERCO_ENABLE_GPU. The flags are PUBLIC so terco's
# tests and the CLI, which carry converted directives too, get them; pic and
# the other fetched dependencies do not link terco and are left alone.
#
option(TERCO_ENABLE_HIP "AMD GPU build: OpenMP offload plus hipBLAS/hipSOLVER" OFF)
set(TERCO_HIP_ARCH "gfx90a" CACHE STRING "AMD GPU architecture for --offload-arch (gfx90a: MI250X)")
if(TERCO_ENABLE_HIP)
  if(TERCO_ENABLE_GPU)
    message(FATAL_ERROR "TERCO_ENABLE_HIP and TERCO_ENABLE_GPU are exclusive: "
                        "the first is the AMD build, the second the NVHPC one.")
  endif()
  find_library(TERCO_HIPBLAS_LIBRARY hipblas
               HINTS $ENV{ROCM_PATH} /opt/rocm PATH_SUFFIXES lib REQUIRED)
  find_library(TERCO_HIPSOLVER_LIBRARY hipsolver
               HINTS $ENV{ROCM_PATH} /opt/rocm PATH_SUFFIXES lib REQUIRED)
  # hipDeviceSynchronize (trc_linalg's sync) lives in the HIP runtime, which
  # neither hipBLAS nor -fopenmp pulls in for a static libterco.
  find_library(TERCO_HIPRT_LIBRARY amdhip64
               HINTS $ENV{ROCM_PATH} /opt/rocm PATH_SUFFIXES lib REQUIRED)
  # TRC_DEVICE too: it selects the device algorithms (the `do concurrent`
  # scatters with atomics, the device memory budgets) over the serial host
  # loops, which would run on the host over device-mapped arrays. TERCO_HIP
  # then picks the HIP/OpenMP runtime over the NVHPC one wherever the two
  # differ (trc_linalg, trc_hip).
  target_compile_definitions(${main_lib} PUBLIC TERCO_HIP TRC_DEVICE)
  # Unified shared memory: the map clauses become no-ops and the GPU reads
  # host memory through XNACK page migration (run with HSA_XNACK=1). With
  # separate memory, amdflang's maps of terco's derived types collide
  # ("explicit extension not allowed": a member map's parent span grows over
  # an earlier one), and mapping the parent first leaves the scalars set
  # after it stale on the device, silently. A correctness build until the
  # maps are restructured; the first touch of each page migrates it.
  #
  # The -fatomic-* flags are not optional under USM. flang tags every atomic
  # `!amdgpu.no.fine.grained.memory !amdgpu.no.remote.memory` by default,
  # so the backend emits the hardware FP64 add, which on MI250X does nothing
  # to host (fine-grained) memory: a 10^6-update atomic sum came back 0, and
  # water/6-31G* converged to -233.45 Eh with a negative two-electron energy.
  # With them the add is a CAS loop and the sum is exact.
  option(TERCO_HIP_USM "AMD build: unified shared memory (gfx90a:xnack+, -fopenmp-force-usm)" OFF)
  set(_terco_hip_offload --offload-arch=${TERCO_HIP_ARCH})
  if(TERCO_HIP_USM)
    set(_terco_hip_offload --offload-arch=${TERCO_HIP_ARCH}:xnack+ -fopenmp-force-usm
                           -fatomic-fine-grained-memory -fatomic-remote-memory)
  endif()
  target_compile_options(
    ${main_lib}
    PUBLIC "$<$<COMPILE_LANGUAGE:Fortran>:-fopenmp;${_terco_hip_offload}>")
  target_link_options(${main_lib} PUBLIC -fopenmp ${_terco_hip_offload})
  # LLVM's OpenMPOpt pass is most of amdflang's device compile time on the
  # generated kernels: trc_pc_k2111 takes 22.7 s, 15.5 s of it in
  # OpenMPOptCGSCCPass + OpenMPOptPass (-ftime-report); 6.4 s with the pass
  # off, while -O2, -openmp-opt-disable-spmdization/-deglobalization and the
  # -fopenmp-assume-* flags change nothing. The converted loops are all
  # combined `target teams distribute parallel do` (SPMD already), where the
  # pass has the least to do. The link option reaches the device LTO through
  # clang-linker-wrapper's --device-linker, which runs the pass again.
  # amdflang always links device code by full LTO: every kernel of every
  # object is merged, optimised and code-generated for the GPU in ONE ld.lld
  # thread (measured: 99.8% CPU on a 120-core node while libterco links).
  # flang has no -fno-offload-lto. Partitions split the codegen half across
  # threads after the merged module is optimised, so inlining and the numbers
  # do not change. 0 leaves lld's default (one partition).
  set(TERCO_HIP_LTO_PARTITIONS "32" CACHE STRING "AMD build: device LTO codegen partitions (0: lld default)")
  if(TERCO_HIP_LTO_PARTITIONS GREATER 0)
    target_link_options(${main_lib} PUBLIC "SHELL:-Xoffload-linker --lto-partitions=${TERCO_HIP_LTO_PARTITIONS}")
  endif()
  option(TERCO_HIP_NO_OPENMP_OPT "AMD build: skip LLVM's OpenMPOpt (much faster device compile and link)" OFF)
  if(TERCO_HIP_NO_OPENMP_OPT)
    target_compile_options(${main_lib} PUBLIC "$<$<COMPILE_LANGUAGE:Fortran>:SHELL:-mllvm -openmp-opt-disable>")
    target_link_options(${main_lib} PUBLIC "SHELL:-mllvm -openmp-opt-disable")
  endif()
  target_link_libraries(${main_lib} PUBLIC ${TERCO_HIPBLAS_LIBRARY}
                                           ${TERCO_HIPSOLVER_LIBRARY}
                                           ${TERCO_HIPRT_LIBRARY})
endif()

# This is a genius, Claude hack:
# Check the device link after every link of libterco.so. A kernel reads its
# compiler constants -- double literals and `select case` jump tables -- from
# constant bank 2, which holds 64 KiB. When the constants one kernel can reach
# exceed that, CUDA 12.9's nvlink (the last toolkit for sm_70) folds every
# kernel's constants into one de-duplicated bank and leaves some jump-table
# offsets unpatched, without a word: the meta-GGA dispatch did this, and
# pcm_fock_driver then died with CUDA_ERROR_INVALID_PC (or, in another
# layout, the meta-GGA energies came out wrong). tools/check_device_cbank.py
# verifies every c[0x2] reference against the objects (3-4 s on the full
# library), prints the largest bank -- main's is trc_xc_*_points at 35808
# bytes, 55% -- and deletes the library when the check fails, so a broken
# libterco.so never reaches a test. A static library is device-linked into
# whatever links it, so there is nothing to check here.
#
if(TERCO_ENABLE_GPU AND TERCO_BUILD_SHARED)
  option(TERCO_CHECK_DEVICE_LINK "Verify libterco.so's constant-bank relocations after linking" ON)
  if(TERCO_CHECK_DEVICE_LINK)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    get_filename_component(_trc_nvhpc_root "${CMAKE_Fortran_COMPILER}" DIRECTORY)
    get_filename_component(_trc_nvhpc_root "${_trc_nvhpc_root}/../.." ABSOLUTE)
    find_program(
      TERCO_CUOBJDUMP cuobjdump
      HINTS "${_trc_nvhpc_root}/cuda/${TERCO_CUDA_VERSION}/bin" "${_trc_nvhpc_root}/cuda/bin"
      DOC "cuobjdump for the device-link check (tools/check_device_cbank.py)")
    if(NOT TERCO_CUOBJDUMP)
      message(FATAL_ERROR "TERCO_CHECK_DEVICE_LINK needs cuobjdump; set TERCO_CUOBJDUMP, or "
                          "-DTERCO_CHECK_DEVICE_LINK=OFF")
    endif()
    add_custom_command(
      TARGET ${main_lib}
      POST_BUILD
      COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_device_cbank.py --cuobjdump
              ${TERCO_CUOBJDUMP} --remove-on-failure $<TARGET_FILE:${main_lib}>
              "$<TARGET_OBJECTS:${main_lib}>"
      COMMAND_EXPAND_LISTS VERBATIM)
  endif()
endif()

#
# pic-blas, for explicit BLAS/LAPACK interfaces
#
# pic-blas's switch is the unprefixed ENABLE_TESTING; terco's own is
# TERCO_ENABLE_TESTING, so forcing this off costs nothing here.
set(ENABLE_TESTING
    OFF
    CACHE BOOL "" FORCE)
find_package("pic-blas" REQUIRED)
# Build-interface only. pic and pic-blas are static and end up inside
# libterco.so; an installed consumer links nothing else and the export set
# must not name targets that are not installed. terco's own tests, which
# `use pic_types`, get them through this build interface.
set(PIC_ENABLE_MPI
    ${TERCO_ENABLE_MPI}
    CACHE BOOL "" FORCE)
# Not forced: mpi_f08 is the default, but some MPIs need the legacy `mpi`
# module (Cray MPICH on Perlmutter: -DPIC_USE_LEGACY_MPI=ON
# -DPIC_MPICH_PERLMUTTER=ON), and the -D on the command line has to win.
set(PIC_USE_LEGACY_MPI
    OFF
    CACHE BOOL "Use pic-mpi's legacy mpi-module backend instead of mpi_f08")
find_package("pic-mpi" REQUIRED)
find_package("jsonfortran" REQUIRED)
if(DEFINED TERCO_HOST_NVHPC_OPTIONS)
  target_compile_options(${main_lib} PRIVATE ${TERCO_HOST_NVHPC_OPTIONS})
endif()
#
# The library itself no longer branches on whether MPI is present: every
# pic-mpi backend (mpi_f08, legacy MPI, and the single-rank serial stand-in
# PIC_ENABLE_MPI=OFF selects above) exports the same comm_from_handle, so
# trc_capi's communicator handling compiles and runs unchanged either way.
# The tests do not branch either: they get the Fortran handle they hand the
# C API from pic-mpi's comm_t%fortran_handle(), never from `use mpi_f08`,
# which some MPIs (Cray MPICH under nvfortran) do not provide.
#
target_link_libraries(${main_lib} PUBLIC $<BUILD_INTERFACE:pic::pic>
                                         $<BUILD_INTERFACE:pic-blas::pic-blas>
                                         $<BUILD_INTERFACE:pic-mpi::pic-mpi>
                                         $<BUILD_INTERFACE:jsonfortran::jsonfortran>)

set_target_properties(${main_lib} PROPERTIES Fortran_MODULE_DIRECTORY
                                             ${CMAKE_BINARY_DIR}/modules)
target_include_directories(
  ${main_lib} PUBLIC $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/modules>
                     $<INSTALL_INTERFACE:include/terco>)

if(TERCO_ENABLE_TESTING)
  # No enable_testing() here: test/unit and test/validation each enable their
  # own, so `ctest --test-dir build` would find neither. This file is what it
  # reads instead, and it names the unit tests alone; the checks run through
  # test/validation.sh (ctest --test-dir build/test/validation underneath).
  add_subdirectory(test)
  file(WRITE ${CMAKE_BINARY_DIR}/CTestTestfile.cmake
       "# Written by terco's CMakeLists.txt: the unit tests only (test/CMakeLists.txt).\n"
       "subdirs(\"test/unit\")\n")
endif()

# The `terco` command line program, installed alongside the library.
if(TERCO_BUILD_APP)
  add_subdirectory(src/cli app)
endif()

# ---------------------------------------------------------------------------
# Install and export
# ---------------------------------------------------------------------------

install(
  TARGETS ${main_lib}
  EXPORT tercoTargets
  ARCHIVE DESTINATION lib
  LIBRARY DESTINATION lib
  INCLUDES
  DESTINATION include/terco)

# terco's own modules only. The modules/ directory is shared with the
# fetched dependencies, whose .mod files are theirs to ship; and the test
# helper's module is not part of the library.
install(
  DIRECTORY ${CMAKE_BINARY_DIR}/modules/
  DESTINATION include/terco
  FILES_MATCHING
  PATTERN "trc_test_basis.mod" EXCLUDE
  PATTERN "trc_*.mod"
  PATTERN "bit_repro*.mod")

#
# The C ABI's Fortran declaration ships as SOURCE, not as a module, and its
# C header ships alongside it.
#
# A Fortran consumer built with another compiler cannot read terco's `.mod`
# files, so it compiles trc_c_interfaces.f90 itself and gets the interfaces
# from the same declaration terco's own tests use. Shipping a `.mod` instead
# would work for NVHPC callers only, which are the ones that do not need it.
# terco.h is the same ABI for a C or C++ consumer. Both files are generated
# by tools/gen_capi_headers.py from src/api/trc_capi.F90 and committed, not
# built here -- see that script's own header for why.
#
install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/include/trc_c_interfaces.f90
              ${CMAKE_CURRENT_SOURCE_DIR}/include/terco.h
        DESTINATION include/terco)

install(
  EXPORT tercoTargets
  FILE tercoTargets.cmake
  NAMESPACE terco::
  DESTINATION lib/cmake/terco)

include(CMakePackageConfigHelpers)

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/tercoConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/tercoConfig.cmake"
  INSTALL_DESTINATION lib/cmake/terco)

write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/tercoConfigVersion.cmake"
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY AnyNewerVersion)

install(FILES "${CMAKE_CURRENT_BINARY_DIR}/tercoConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/tercoConfigVersion.cmake"
        DESTINATION lib/cmake/terco)

print_terco_summary()
