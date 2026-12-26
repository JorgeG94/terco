if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE
      "Release"
      CACHE STRING "Build type to be used." FORCE)
  message(
    STATUS "Setting build type to '${CMAKE_BUILD_TYPE}' as none was specified.")
endif()

#
# The GPU flags, which are the build.
#
#   -stdpar=gpu   `do concurrent` becomes device kernels. This is the whole
#                 mechanism; without it the same source is a slow CPU library.
#   -acc          the OpenACC data directives and atomics that `do concurrent`
#                 cannot express -- residency, and the scatter into six
#                 overlapping blocks per quartet.
#   mem:separate  NOT managed memory. Host and device hold distinct copies and
#                 every array a kernel touches is mapped explicitly, so a
#                 missing map is a link-time or run-time failure rather than a
#                 silent page fault that costs an order of magnitude.
#   -Mpreprocess  the sources are .F90 and select on TRC_LMAX.
#
if(TERCO_ENABLE_GPU)
  set(TERCO_GPU_OPTS "${TERCO_GPU_ARCH},mem:separate")
  if(TERCO_CUDA_VERSION)
    set(TERCO_GPU_OPTS "${TERCO_GPU_OPTS},cuda${TERCO_CUDA_VERSION}")
  endif()
  # TRC_DEVICE, not _OPENACC, selects the cuBLAS/cuSOLVER/device-binding
  # paths: -acc=multicore defines _OPENACC too, with no GPU behind it.
  set(TERCO_FLAGS "-stdpar=gpu -acc -gpu=${TERCO_GPU_OPTS} -Mpreprocess -traceback -DTRC_DEVICE")
  # test/ links a C main against libterco and needs the SAME -gpu options,
  # so the device OpenACC runtime is selected rather than the host one.
  set(TERCO_GPU_OPTS "${TERCO_GPU_OPTS}" PARENT_SCOPE)
elseif(TERCO_ENABLE_MULTICORE)
  #
  # Threaded host build: `do concurrent` runs on CPU threads. `-acc=multicore`
  # is required next to -stdpar=multicore: without it the `!$acc atomic`
  # updates in the Fock scatter are inert comments and the threads race.
  # It defines _OPENACC, which is why the device-only code keys on
  # TRC_DEVICE (not defined here) and this build uses host BLAS/LAPACK.
  # Thread count: OMP_NUM_THREADS / ACC_NUM_CORES.
  #
  set(TERCO_FLAGS "-stdpar=multicore -acc=multicore -Mpreprocess -traceback")
  set(TERCO_HOST_NVHPC_OPTIONS "-Mnovect;-Mnounroll" PARENT_SCOPE)
else()
  #
  # Host build. No `-acc`, so every OpenACC directive is an inert comment, and
  # `do concurrent` is an ordinary loop -- which is exactly why the answers
  # must be unchanged. The atomics are comments too and cannot race, because
  # nothing is running concurrently.
  #
  # Only the preprocessor flag differs by compiler; the sources are otherwise
  # standard Fortran.
  #
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    # -Mnovect: nvfortran 26.5's vectoriser miscompiles an unrolled loop in
    # the (sd|..) four-centre kernels at -O2 and above ON THE HOST -- NaN in
    # the Fock matrix for any basis with d shells and long contractions
    # (cc-pVDZ water: 169 of them; -O1, -Mnovect or -Mnounroll all clean,
    # gfortran clean at every level). The device build compiles those loops
    # for the GPU and is unaffected, and this host build exists to check
    # numbers, not to be fast.
    # -Mnounroll: with -Mnovect alone, 26.9 and 26.11 get short unrolled
    # loops wrong at -O2 and above. The torques slopes_collect adds up in
    # trc_efp_slopes.F90 were off by 6e-4 Hartree/radian; without unrolling
    # they match finite differences.
    set(TERCO_FLAGS "-Mpreprocess -traceback")
    # As a target option, not here: CMake's own Release flags (-fast -O3)
    # come after these and -fast switches the vectoriser back on.
    set(TERCO_HOST_NVHPC_OPTIONS "-Mnovect;-Mnounroll" PARENT_SCOPE)
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    set(TERCO_FLAGS "-cpp -ffree-line-length-none -fbacktrace")
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
    set(TERCO_FLAGS "-fpp -traceback")
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES "LLVMFlang|Flang")
    set(TERCO_FLAGS "-cpp")
    # flang defaults to PIE, and CMake (through at least 4.2) defines no PIC
    # option for LLVMFlang, so a shared libterco would not link ("relocation
    # R_X86_64_PC32 ... can not be used when making a shared object").
    if(NOT CMAKE_Fortran_COMPILE_OPTIONS_PIC)
      set(CMAKE_Fortran_COMPILE_OPTIONS_PIC "-fPIC" PARENT_SCOPE)
    endif()
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES "LFortran" OR CMAKE_Fortran_COMPILER MATCHES "lfortran")
    # Not a validated compiler for terco: no CI job builds with it, and these
    # are the options one build was seen to need. `-cpp` would be parsed as
    # `-c -pp`, so the
    # preprocessor flag is `--cpp`. Array elements are passed to array
    # dummies (--legacy-array-sections), assignments reallocate
    # (--realloc-lhs-arrays), and without --separate-compilation every
    # object is empty and libterco.so has no symbols.
    set(TERCO_FLAGS "--cpp --legacy-array-sections --realloc-lhs-arrays --separate-compilation")
  else()
    message(
      WARNING
        "Unknown Fortran compiler '${CMAKE_Fortran_COMPILER_ID}'; assuming "
        "-cpp enables the preprocessor. Please add it here.")
    set(TERCO_FLAGS "-cpp")
  endif()
endif()

set(CMAKE_Fortran_FLAGS
    "${CMAKE_Fortran_FLAGS} ${TERCO_FLAGS}"
    PARENT_SCOPE)
