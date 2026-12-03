#
# pic-mpi: one API over mpi_f08, the legacy MPI module and a single-rank
# serial backend, so terco depends on it unconditionally and TERCO_ENABLE_MPI
# only chooses the backend (through PIC_ENABLE_MPI). No #ifdef in terco.
#
# PIC_MPI_GIT_TAG is a cache variable rather than a literal below so the
# pinned revision can be switched from the CMake command line
# (-DPIC_MPI_GIT_TAG=...) without editing this file.
#
# The pin below is NOT the v0.6.8 these notes describe: it is a commit on top of pic-mpi's v0.6.9 release merge, which
# keeps everything v0.6.8 had. v0.6.8 has both directions between a plain Fortran communicator handle
# and comm_t (since v0.6.7): `comm_from_handle` (handle -> comm_t),
# which lets terco accept a caller's own communicator instead of only
# MPI_COMM_WORLD, and `comm_t%fortran_handle()` (comm_t -> handle), which
# app/main.F90 uses to hand its communicator to trc_set_comm. terco used to
# patch the second in locally; it is upstream now, so nothing is patched.
# v0.6.8 also prints the selected backend and PIC_MPICH_PERLMUTTER in its
# configure summary, so a log shows whether the Perlmutter flags took.
#
# The commit below is the tip of pic-mpi's branch feat/win-allocate-shared (win_allocate_shared and
# win_t%sync, the node-shared window of the RI-CCSD (vv|P) store), on top of the v0.6.9 release merge. It
# becomes a release tag when that pic-mpi PR is merged.
set(PIC_MPI_GIT_TAG
    "6ac2930c1b62f7428c9f0b7e052efe88d7b9dc4b"
    CACHE STRING "pic-mpi git ref (branch, tag or commit) to fetch")
#
set(_lib "pic-mpi")
set(_url "https://github.com/JorgeG94/pic-mpi/")
include("${CMAKE_CURRENT_LIST_DIR}/sample_utils.cmake")
my_fetch_package("${_lib}" "${_url}" "${PIC_MPI_GIT_TAG}")
unset(_lib)
unset(_url)

#
# pic-mpi deliberately writes its OWN .mod files to its own build tree
# (its CMakeLists' comment: PROJECT_BINARY_DIR, not CMAKE_BINARY_DIR, so it
# does not leak into a consumer's shared modules/), and exposes that
# directory to whoever links pic-mpi::pic-mpi. What it does not do is add
# `pic`'s own module directory to ITS OWN compile flags -- pic::pic here is
# the bare INTERFACE-IMPORTED alias sample_utils.cmake's my_fetch_package
# creates when nothing has published one already, and that alias carries
# no INTERFACE_INCLUDE_DIRECTORIES of its own. That is invisible in
# pic-mpi's own standalone build, where PROJECT_BINARY_DIR and
# CMAKE_BINARY_DIR coincide and `pic` writes its modules right where
# pic-mpi looks; it is not invisible here, where `pic` was already fetched
# (by pic-blas, above) into terco's shared modules/ before pic-mpi's
# CMakeLists ever runs. Without this, pic-mpi's own `use pic_types` fails
# to compile the first time TERCO_ENABLE_MPI is turned on.
if(TARGET pic-mpi AND TARGET pic)
  get_target_property(_pic_moddir pic Fortran_MODULE_DIRECTORY)
  if(_pic_moddir)
    target_include_directories(pic-mpi PRIVATE "${_pic_moddir}")
  endif()
  unset(_pic_moddir)
endif()
