module trc_acc_shim
   !!
   !! A no-op `acc_register_library`, so terco can be loaded beside GNU libgomp.
   !!
   !! NVHPC's `libacchost.so` carries a WEAK undefined reference to `acc_register_library`, the OpenACC profiling
   !! registration hook. If nothing defines it, it resolves to null and the runtime skips it, which is the normal path in
   !! an all-NVHPC process. GNU libgomp DEFINES it, as a stub that prints "libgomp: TODO" and kills the process. So any
   !! program that also uses GNU OpenMP (any gfortran host code built with -fopenmp, mqc among them) dies at the first
   !! OpenACC call, before any integral is computed, with a message that names neither OpenACC nor terco.
   !!
   !! Defining the symbol in `libterco.so` wins, because terco is a direct dependency and the dynamic linker takes the first
   !! definition in DT_NEEDED order. The no-op is exactly the behaviour of the weak symbol resolving to null, which is what
   !! happens whenever libgomp is absent. The only thing given up is registration of a third-party OpenACC profiler through
   !! libgomp, whose version aborts anyway. It belongs in terco, because terco is what brings the NVHPC OpenACC runtime into
   !! a process that did not have it.
   use, intrinsic :: iso_c_binding, only: c_associated, c_ptr
   implicit none
   private
   public :: acc_shim_register_library

contains

   subroutine acc_shim_register_library(reg, unreg, lookup) &
      bind(c, name="acc_register_library")
      !! The OpenACC profiling registration hook, deliberately doing nothing.
      !! The Fortran name is `acc_shim_register_library`; the exported C
      !! symbol stays `acc_register_library` -- that exact name is mandated
      !! by the OpenACC profiling interface (see the module header), not
      !! ours to choose.
      !!
      !! The three arguments are the register, unregister and lookup callbacks
      !! the OpenACC profiling interface passes; they are taken by value as
      !! opaque pointers and ignored.
      type(c_ptr), value :: reg, unreg, lookup
      ! Reference them so no compiler warns about unused dummies while
      ! keeping the body genuinely empty.
      if (c_associated(reg) .and. c_associated(unreg) &
          .and. c_associated(lookup)) return
   end subroutine acc_shim_register_library

end module trc_acc_shim
