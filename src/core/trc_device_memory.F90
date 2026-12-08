! TRC_CUDA_PIN: a CUDA device build, where the host pinning below calls the CUDA runtime (not the HIP build)
#if defined(TRC_DEVICE) && !defined(TERCO_HIP)
#define TRC_CUDA_PIN
#endif
module trc_device_memory
   !!
   !! Does an allocation fit on the device now? One place for the free-memory query and the refusal text, so a
   !! module that is about to map a large array can refuse (a status) where the runtime would abort.
   !!
   !! The free memory is the OpenACC runtime's `acc_property_free_memory`, read at the time of the call; on a host
   !! build, or when the query gives nothing, it is -1 and every request fits. A caller asks about its OWN bytes
   !! before it maps them, and about the largest set of arrays it holds at once if it maps and frees in turn.
   !!
   !! POOL. The nvfortran runtime keeps memory it has freed in a pool. No margin is added for that here: the figure
   !! is exactly what the query returns. Measured (26.5, one 32 GB V100): naphthalene cc-pVTZ maps its (T) scratch
   !! of about 20 GB right after the CCSD work arrays are released and is not refused, so freed memory is reported
   !! free; caffeine cc-pVTZ, which aborted in CUDA before these checks, is refused at the W scratch.
   !!
   !! TEST HOOK. `device_memory_set_cap(n)` with n > 0 makes the query answer n instead of asking the device, so a
   !! host build can exercise every refusal. The RI-CCSD options (`trc_rccsd_options_t%device_free_cap`, and the
   !! triples options' `device_free_cap` of `trc_rccsd_triples`) set it for the duration of a call; 0 (the default)
   !! restores the real query. Not for production use: the value is never read from the environment.
   !! `device_memory_set_fit_cap(n)` is the same for `device_memory_fits` alone: the planners, which ask the free memory
   !! through `device_memory_free_bytes`, see the real value, and the request that follows is refused. It reaches the
   !! refusal of one rank's scratch after the plan accepted the rank.
   !!
   !! PINNING. `device_memory_pin` page-locks a host array for the device runtime (cudaHostRegister) and
   !! `device_memory_unpin` undoes it. This is the one place the CUDA runtime is called for it: a host build and the
   !! HIP build have nothing to register and both routines do nothing there (`locked` false, `code` 0), so a caller
   !! warns only on a non-zero `code`. libterco links libcudart already in a CUDA device build.
   use pic_types, only: dp, int64
   use pic_format, only: to_string_fixed
   use pic_logger, only: global_logger
   use trc_error, only: error_t, ERROR_VALIDATION
#ifdef TRC_CUDA_PIN
   use, intrinsic :: iso_c_binding, only: c_ptr, c_loc, c_size_t, c_int
#endif
   implicit none
   private

   public :: device_memory_free_bytes, device_memory_fits, device_memory_set_cap, device_memory_cap
   public :: device_memory_set_fit_cap
   public :: device_memory_pin, device_memory_unpin

#ifdef TRC_CUDA_PIN
   interface
      function cuda_host_register(p, bytes, flags) bind(c, name="cudaHostRegister") result(ierr)
         import :: c_ptr, c_size_t, c_int
         implicit none
         type(c_ptr), value :: p
         integer(c_size_t), value :: bytes
         integer(c_int), value :: flags
         integer(c_int) :: ierr
      end function cuda_host_register
      function cuda_host_unregister(p) bind(c, name="cudaHostUnregister") result(ierr)
         import :: c_ptr, c_int
         implicit none
         type(c_ptr), value :: p
         integer(c_int) :: ierr
      end function cuda_host_unregister
   end interface
#endif

   integer(int64), save :: free_cap = 0_int64  !! the test hook's answer, 0 for none
   integer(int64), save :: fit_cap = 0_int64   !! the test hook's free memory for `device_memory_fits` alone, 0 for none

contains

   subroutine device_memory_set_cap(bytes)
      !! The free device memory the query reports, for tests; 0 or less removes the cap
      integer(int64), intent(in) :: bytes

      free_cap = max(bytes, 0_int64)
   end subroutine device_memory_set_cap

   subroutine device_memory_set_fit_cap(bytes)
      !! The free device memory `device_memory_fits` answers with, for tests; 0 or less removes the cap
      integer(int64), intent(in) :: bytes

      fit_cap = max(bytes, 0_int64)
   end subroutine device_memory_set_fit_cap

   function device_memory_cap() result(bytes)
      !! The cap now in force, 0 for none, so a caller that sets its own can put the previous one back
      integer(int64) :: bytes

      bytes = free_cap
   end function device_memory_cap

   function device_memory_free_bytes() result(bytes)
      !! The free device memory now; -1 on the host build or when the query gives nothing (no device to fit).
      !! The test hook's cap when one is set.
#ifdef TRC_DEVICE
#ifdef TERCO_HIP
      use trc_hip, only: acc_get_property => hip_get_property, acc_get_device_num => hip_get_device_num, &
                         acc_get_device_type => hip_get_device_type, acc_property_free_memory
#else
      use openacc, only: acc_get_property, acc_get_device_num, acc_get_device_type, acc_property_free_memory
#endif
#endif
      integer(int64) :: bytes

      bytes = -1
#ifdef TRC_DEVICE
      bytes = int(acc_get_property(acc_get_device_num(acc_get_device_type()), acc_get_device_type(), &
                                   acc_property_free_memory), int64)
      if (bytes <= 0) bytes = -1
#endif
      if (free_cap > 0) bytes = free_cap
   end function device_memory_free_bytes

   subroutine device_memory_pin(a, n, locked, code)
      !! Page-locks the `n` doubles of `a` for the device runtime. `locked` says whether they are now; `code`
      !! is the runtime's status, 0 on success and where there is nothing to do (a host build, the HIP build, n < 1)
      real(dp), intent(in), target :: a(*)
      integer(int64), intent(in) :: n
      logical, intent(out) :: locked
      integer, intent(out) :: code

      locked = .false.
      code = 0
#ifdef TRC_CUDA_PIN
      if (n < 1) return
      code = int(cuda_host_register(c_loc(a), int(8_int64*n, c_size_t), 0_c_int))
      locked = code == 0
#endif
   end subroutine device_memory_pin

   subroutine device_memory_unpin(a)
      !! Undoes `device_memory_pin` of `a`; call it only for an array that routine reported locked
      real(dp), intent(in), target :: a(*)
#ifdef TRC_CUDA_PIN
      integer(c_int) :: ierr

      ierr = cuda_host_unregister(c_loc(a))
#endif
   end subroutine device_memory_unpin

   function device_memory_fits(status, what, need, hint) result(fits)
      !! True when `need` bytes fit in the free device memory (always when it is unknown). Otherwise false, and
      !! `status` carries a message that names `what` (start it with the module prefix), the bytes it needs and the
      !! bytes free, in GB, and a remedy: `hint`, one clause, or by default the general one.
      type(error_t), intent(inout) :: status
      character(len=*), intent(in) :: what
      integer(int64), intent(in) :: need
      character(len=*), intent(in), optional :: hint
      logical :: fits

      character(len=*), parameter :: DEFAULT_HINT = "use a smaller basis (or a larger frozen core), or a device with more memory"

      integer(int64) :: free
      character(len=:), allocatable :: remedy

      free = device_memory_free_bytes()
      if (fit_cap > 0) free = fit_cap
      fits = free < 0 .or. need <= free
      ! the ledger of a run: each request with what was free when it was made (--logger verbose)
      if (free >= 0) call global_logger%verbose("  device memory: "//gb(need)//" GB asked, "//gb(free)//" GB free: "//what)
      if (fits) return
      remedy = DEFAULT_HINT
      if (present(hint)) remedy = hint
      call status%set(ERROR_VALIDATION, what//" needs "//gb(need)//" GB of device memory and "//gb(free)// &
                      " GB are free: "//remedy)
   end function device_memory_fits

   function gb(bytes) result(text)
      !! `bytes` in GB (1e9), three decimals
      integer(int64), intent(in) :: bytes
      character(len=:), allocatable :: text

      text = to_string_fixed(real(bytes, dp)/1.0e9_dp, 3)
   end function gb

end module trc_device_memory
