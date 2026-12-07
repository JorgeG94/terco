!
! Pulay's DIIS on the open-shell (UHF reference) coupled-cluster amplitudes, and the size of an amplitude
! step, on the device: trc_rccsd_diis's scheme (the history of new vectors and of the steps e = new - old,
! B = <e_i, e_j> by cuBLAS dots in a fixed order, the bordered system solved on the host by the restricted
! module's `rccsd_diis_solve`, a breakdown restarting the history, a step that is not finite never pushed) on a
! vector of the five amplitude blocks.
!
! THE VECTOR. [t1a, t1b, t2aa packed, t2bb packed, t2ab]. The same-spin doubles are antisymmetric in (i,j) and
! in (a,b) (the update writes all four elements of an orbit and zeroes i = j and a = b, a DIIS combination is
! linear), so the history keeps one element per orbit, i < j and a < b, pair(i,j) fastest
! (pair(x,y) = x + (y-1)(y-2)/2): npo npv instead of o^2 v^2 for each spin, npo = o(o-1)/2, npv = v(v-1)/2. A
! stored amplitude is the antisymmetrised average (t(ijab) - t(jiab) - t(ijba) + t(jiba))/4, a stored error
! element twice that of the step, so that the plain dot of two packed errors is the dot of the full
! antisymmetric steps (four elements of equal magnitude per orbit): B, hence the weights, are the full
! vector's to round-off. The extrapolation is one GEMM into `comb` and one kernel per block that writes the
! full amplitudes back (all four elements of an orbit, the diagonals 0). t1 of both spins and t2ab, which has no
! symmetry, are stored whole. The working amplitudes are always full.
!
! THE STEP. Every push reports `step_max`, the largest |new - old| over the FULL five blocks (from the amplitudes
! themselves, as partial maxima of fixed interleaved runs per block, then on the host: exact in any order), and
! `step_norm2` = ||e||_2 of the full step (the packed dot above).
!
! MEMORY (o, v per spin as above, 8 bytes a double, host and device each): n = oa va + ob vb + npo_a npv_a +
! npo_b npv_b + oa ob va vb stored doubles a vector; 2 n size of history (vectors and errors) and n of `comb`
! when size >= 2, else one error slot; 5 npart partial maxima.
!
! RESIDENCY. Every array exists on the host AND on the device (`enter data` in `init`, `exit data` in
! `release`); the device copy is the one used, the host copy is never read. A kernel gets an array only as an
! explicit-shape dummy of a `kernel_*` routine. A stored vector is addressed with default integers: n above
! 2^31-1 is refused by `init`.
!
! HOST HISTORY (`init(..., host=.true.)`, size >= 2), trc_rccsd_diis's scheme on this vector: `vec`, `err` and
! `comb` live on the host, page-locked (`device_memory_pin`), and a column is on the device only while it is used. A
! push maps the next slot's error and vector columns, computes the step and the packed new amplitudes into them
! with the same kernels, copies them up and unmaps them; each older error column comes down in turn for its dot
! with the new one. The extrapolation is one host GEMV over the contiguous columns into `comb`, which goes down and
! is unpacked by the same kernels. Device bytes: two columns and the partials, 8 (2 n + 5 npart + size), instead
! of 8 ((2 size + 1) n + 5 npart + size). `step_max` and `step_norm2` are bitwise those of the device history; B
! and the weights are equal to round-off, and the extrapolated amplitudes differ at round-off (host GEMV against
! cuBLAS). The driver (trc_uccsd_driver) chooses it when the device history would take more than
! RCCSD_DIIS_FREE_FRACTION of the free device memory.
#include "inc/trc_dc_index.inc"

module trc_uccsd_diis
   use pic_types, only: dp, int64
   use trc_uccsd_inter, only: trc_uccsd_amps_t
   use trc_rccsd_diis, only: rccsd_diis_solve
   use pic_blas_interfaces, only: pic_gemv
   use pic_logger, only: global_logger
   use trc_linalg, only: trc_linalg_t
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits, device_memory_pin, device_memory_unpin
   use pic_strings, only: to_string
   implicit none
   private

   integer, parameter :: CHUNK = 512  !! elements per partial maximum of the step (every npart-th element of a block)
   integer, parameter :: NBLOCK = 5   !! t1a, t1b, t2aa, t2bb, t2ab

   public :: trc_uccsd_diis_t, uccsd_diis_history_bytes

   type :: trc_uccsd_diis_t
      !! The amplitude history and the last step
      type(error_t) :: status  !! set by `init`, and by `push` and `next` on a breakdown (the run goes on)
      integer :: noa = 0
      integer :: nob = 0
      integer :: nva = 0
      integer :: nvb = 0
      integer :: n = 0                 !! length of one stored vector (module header)
      integer :: off(NBLOCK) = 0       !! offset of each block in a stored vector
      integer :: size = 0              !! history length asked for; below 2 there is no extrapolation
      integer :: nstored = 0
      integer :: newest = 0
      integer :: restarts = 0
      integer :: npart = 0
      logical :: finite = .true.       !! the last pushed step was finite
      logical :: host = .false.        !! the history lives on the host, a column on the device only while used (header)
      logical :: pinned = .false.      !! err, vec and comb of a host history are page-locked
      real(dp) :: step_max = 0.0_dp    !! max |e| of the last pushed step, over the full blocks
      real(dp) :: step_norm2 = 0.0_dp  !! ||e||_2 of the last pushed step
      real(dp), allocatable :: vec(:, :)      !! (n, size) new amplitudes, only when size >= 2
      real(dp), allocatable :: err(:, :)      !! (n, max(size, 1)) steps new - old
      real(dp), allocatable :: comb(:)        !! (n) the extrapolation, only when size >= 2 (host history: on the host)
      real(dp), allocatable :: part(:, :)     !! (npart, NBLOCK) partial maxima of the last step
      real(dp), allocatable :: coef(:)        !! (max(size, 1)) extrapolation weights, by slot
      real(dp), allocatable :: overlap(:, :)  !! (size, size) host only: <e_i, e_j> by slot
   contains
      procedure :: init => diis_init
      procedure :: release => diis_release
      procedure :: reset => diis_reset
      procedure :: push => diis_push
      procedure :: next => diis_next
   end type trc_uccsd_diis_t

contains

   pure function stored_length(noa, nva, nob, nvb) result(n)
      !! n of the module header, 64-bit
      integer, intent(in) :: noa, nva, nob, nvb
      integer(int64) :: n
      integer(int64) :: oa, va, ob, vb

      oa = noa
      va = nva
      ob = nob
      vb = nvb
      n = oa*va + ob*vb + (oa*(oa - 1)/2)*(va*(va - 1)/2) + (ob*(ob - 1)/2)*(vb*(vb - 1)/2) + oa*ob*va*vb
   end function stored_length

   pure function uccsd_diis_history_bytes(noa, nva, nob, nvb, size, host) result(bytes)
      !! Device bytes of the history (MEMORY in the module header); with `host` (default false) those of the host
      !! history, which maps two columns at a time (HOST HISTORY)
      integer, intent(in) :: noa, nva, nob, nvb, size
      logical, intent(in), optional :: host
      integer(int64) :: bytes
      integer(int64) :: n, npart
      logical :: on_host

      on_host = .false.
      if (present(host)) on_host = host .and. size >= 2
      n = stored_length(noa, nva, nob, nvb)
      npart = max(1_int64, (max(int(noa, int64)*nob*nva*nvb, int(noa, int64)**2*nva**2, int(nob, int64)**2*nvb**2) + &
                            CHUNK - 1)/CHUNK)
      if (on_host) then
         bytes = 8_int64*(2*n + NBLOCK*npart + size)
      else if (size >= 2) then
         bytes = 8_int64*(2*n*size + n + NBLOCK*npart + size)
      else
         bytes = 8_int64*(n + NBLOCK*npart + 1)
      end if
   end function uccsd_diis_history_bytes

   subroutine diis_init(this, noa, nva, nob, nvb, size, host)
      !! A history of `size` entries for amplitudes of these dimensions; `status` says why when it does not fit.
      !! `host` (default false) keeps it on the host (HOST HISTORY in the module header); below size 2 it is ignored
      class(trc_uccsd_diis_t), intent(inout) :: this
      integer, intent(in) :: noa, nva, nob, nvb, size
      logical, intent(in), optional :: host

      integer(int64) :: n, nmax
      integer :: nslot
      integer :: lock_code(3)
      logical :: on_host
      logical :: locked(3)

      call this%release()
      call this%status%clear()
      n = stored_length(noa, nva, nob, nvb)
      if (n > int(huge(0), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_diis: a stored vector of "//to_string(n)// &
                              " elements exceeds 2^31-1")
         return
      end if
      on_host = .false.
      if (present(host)) on_host = host .and. size >= 2
      if (.not. device_memory_fits(this%status, "trc_uccsd_diis: the DIIS history ("//to_string(size)//" entries"// &
                                   trim(merge(", on the host", "             ", on_host))//")", &
                                   uccsd_diis_history_bytes(noa, nva, nob, nvb, size, on_host), &
                                   hint="ask for a shorter DIIS history (diis_size)")) return
      this%noa = noa
      this%nob = nob
      this%nva = nva
      this%nvb = nvb
      this%n = int(n)
      this%off(1) = 0
      this%off(2) = noa*nva
      this%off(3) = this%off(2) + nob*nvb
      this%off(4) = this%off(3) + (noa*(noa - 1)/2)*(nva*(nva - 1)/2)
      this%off(5) = this%off(4) + (nob*(nob - 1)/2)*(nvb*(nvb - 1)/2)
      nmax = max(int(noa, int64)*nob*nva*nvb, int(noa, int64)**2*nva**2, int(nob, int64)**2*nvb**2)
      this%npart = int(max(1_int64, (nmax + CHUNK - 1)/CHUNK))
      this%size = size
      nslot = max(size, 1)
      this%nstored = 0
      this%newest = 0
      this%restarts = 0
      this%host = on_host
      if (on_host) then
         ! the ring on the host, zeroed now (a copy into host memory never written is slow on GH200) and page-locked;
         ! only the partials and the weights stay mapped
         allocate (this%err(this%n, size), this%vec(this%n, size), this%comb(this%n), this%overlap(size, size))
         allocate (this%part(this%npart, NBLOCK), this%coef(size))
         this%err = 0.0_dp
         this%vec = 0.0_dp
         this%comb = 0.0_dp
         this%overlap = 0.0_dp
         this%part = 0.0_dp
         this%coef = 0.0_dp
         ! all three or none; a host or HIP build has nothing to lock (code 0) and says nothing
         lock_code = 0
         locked = .false.
         call device_memory_pin(this%err, n*size, locked(1), lock_code(1))
         if (locked(1)) call device_memory_pin(this%vec, n*size, locked(2), lock_code(2))
         if (locked(2)) call device_memory_pin(this%comb, n, locked(3), lock_code(3))
         this%pinned = all(locked)
         if (.not. this%pinned) then
            if (locked(2)) call device_memory_unpin(this%vec)
            if (locked(1)) call device_memory_unpin(this%err)
            if (any(lock_code /= 0)) then
               call global_logger%warning("trc_uccsd_diis: page-locking the host DIIS history failed (status "// &
                                          to_string(maxval(abs(lock_code)))// &
                                          "); it stays pageable, and its copies can be slow")
            end if
         end if
         ! nothing on the device is read before a kernel or a copy writes it: created, not copied
         !$acc enter data create(this%part, this%coef)
         return
      end if
      allocate (this%err(this%n, nslot), this%part(this%npart, NBLOCK), this%coef(nslot))
      this%err = 0.0_dp
      this%part = 0.0_dp
      this%coef = 0.0_dp
      ! Created, not copied: on the device an error column is written by `measure_step` before a dot reads it, a vector
      ! column by `pack_vector` before the GEMM reads it, `comb` by that GEMM (beta 0), `part` by the step kernels and
      ! `coef` by an `update device` before its GEMM. The host copies stay zeroed for the host build, where they are
      ! the arrays the kernels use.
      !$acc enter data create(this%err, this%part, this%coef)
      if (size >= 2) then
         allocate (this%vec(this%n, size), this%comb(this%n), this%overlap(size, size))
         this%vec = 0.0_dp
         this%comb = 0.0_dp
         this%overlap = 0.0_dp
         !$acc enter data create(this%vec, this%comb)
      end if
   end subroutine diis_init

   subroutine diis_release(this)
      !! Frees the history, both copies; safe on an empty type
      class(trc_uccsd_diis_t), intent(inout) :: this

      if (this%host) then
         ! nothing of the ring is mapped between calls
         if (this%pinned) then
            call device_memory_unpin(this%err)
            call device_memory_unpin(this%vec)
            call device_memory_unpin(this%comb)
         end if
         !$acc exit data delete(this%part, this%coef)
         deallocate (this%err, this%vec, this%comb, this%overlap, this%part, this%coef)
      end if
      if (allocated(this%vec)) then
         !$acc exit data delete(this%vec, this%comb)
         deallocate (this%vec, this%comb, this%overlap)
      end if
      if (allocated(this%err)) then
         !$acc exit data delete(this%err, this%part, this%coef)
         deallocate (this%err, this%part, this%coef)
      end if
      this%host = .false.
      this%pinned = .false.
      this%n = 0
      this%size = 0
      this%nstored = 0
      this%newest = 0
   end subroutine diis_release

   subroutine diis_reset(this)
      !! Forgets the history (the restart count and the last step stay)
      class(trc_uccsd_diis_t), intent(inout) :: this

      this%nstored = 0
      this%newest = 0
   end subroutine diis_reset

   function diis_ready(this, old, new) result(ok)
      !! True when the history and both amplitude sets have the same dimensions
      type(trc_uccsd_diis_t), intent(inout) :: this
      type(trc_uccsd_amps_t), intent(in) :: old, new
      logical :: ok

      ok = .false.
      if (.not. allocated(this%err)) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_diis: used before init")
      else if (.not. allocated(old%t1a) .or. .not. allocated(new%t1a)) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_diis: the amplitudes are not initialised")
      else if (old%noa /= this%noa .or. old%nob /= this%nob .or. old%nva /= this%nva .or. old%nvb /= this%nvb .or. &
               new%noa /= this%noa .or. new%nob /= this%nob .or. new%nva /= this%nva .or. new%nvb /= this%nvb) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_diis: the amplitudes' dimensions differ from the history's")
      else
         ok = .true.
      end if
   end function diis_ready

   pure function slot_of_age(this, age) result(slot)
      !! Slot of the age-th oldest entry, age = 1 .. nstored (a ring, nothing is shifted)
      type(trc_uccsd_diis_t), intent(in) :: this
      integer, intent(in) :: age
      integer :: slot

      slot = modulo(this%newest - this%nstored + age - 1, this%size) + 1
   end function slot_of_age

   subroutine diis_push(this, la, old, new, keep)
      !! Measures the step e = new - old (`step_max`, `step_norm2`, `finite`) and, when `keep` and the history exists,
      !! appends (new, e). A step that is not finite is measured but never appended (trc_rccsd_diis, `push`). Once
      !! `keep` has been true it must stay true: while it is false the step is measured in slot 1.
      class(trc_uccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      type(trc_uccsd_amps_t), intent(in) :: old, new
      logical, intent(in) :: keep

      integer :: slot, i, other
      real(dp) :: ee, dot

      call this%status%clear()
      this%finite = .false.
      this%step_max = huge(1.0_dp)
      this%step_norm2 = huge(1.0_dp)
      if (.not. diis_ready(this, old, new)) return
      if (this%host) then
         call push_host(this, la, old, new, keep)
         return
      end if
      slot = 1
      if (keep .and. this%size >= 2) slot = modulo(this%newest, this%size) + 1
      call measure_step(this, la, old, new, this%err(1, slot), ee)
      ! A NaN makes `ee` NaN and an infinity or an overflow makes it huge: neither compares <= huge
      this%finite = ee <= huge(1.0_dp) .and. ee >= 0.0_dp
      if (.not. this%finite) then
         call this%status%set(ERROR_VALIDATION, "trc_uccsd_diis: the amplitude step is not finite")
         return
      end if
      this%step_norm2 = sqrt(ee)
      this%step_max = maxval(this%part)
      if (.not. keep .or. this%size < 2) return

      call pack_vector(this, new, this%vec(1, slot))
      this%newest = slot
      if (this%nstored < this%size) this%nstored = this%nstored + 1
      do i = 1, this%nstored
         other = slot_of_age(this, i)
         if (other == slot) then
            dot = ee
         else
            dot = la%dot(this%n, this%err(1, slot), this%err(1, other))
         end if
         this%overlap(slot, other) = dot
         this%overlap(other, slot) = dot
      end do
   end subroutine diis_push

   subroutine measure_step(this, la, old, new, e, ee)
      !! e = the stored form of new - old (module header), the partial maxima of the full step and ee = <e, e>; `e` is
      !! one device-mapped column (its first element)
      type(trc_uccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      type(trc_uccsd_amps_t), intent(in) :: old, new
      real(dp), intent(inout) :: e(*)
      real(dp), intent(out) :: ee

      integer :: oa, ob, va, vb

      oa = this%noa
      ob = this%nob
      va = this%nva
      vb = this%nvb
      call kernel_diff(oa*va, old%t1a, new%t1a, e(this%off(1) + 1))
      call kernel_diff(ob*vb, old%t1b, new%t1b, e(this%off(2) + 1))
      call kernel_step_same(oa, va, old%t2aa, new%t2aa, e(this%off(3) + 1))
      call kernel_step_same(ob, vb, old%t2bb, new%t2bb, e(this%off(4) + 1))
      call kernel_diff(oa*ob*va*vb, old%t2ab, new%t2ab, e(this%off(5) + 1))
      call kernel_chunk_max_diff(oa*va, this%npart, old%t1a, new%t1a, this%part(1, 1))
      call kernel_chunk_max_diff(ob*vb, this%npart, old%t1b, new%t1b, this%part(1, 2))
      call kernel_chunk_max_diff(oa*oa*va*va, this%npart, old%t2aa, new%t2aa, this%part(1, 3))
      call kernel_chunk_max_diff(ob*ob*vb*vb, this%npart, old%t2bb, new%t2bb, this%part(1, 4))
      call kernel_chunk_max_diff(oa*ob*va*vb, this%npart, old%t2ab, new%t2ab, this%part(1, 5))
      ee = la%dot(this%n, e, e)
      !$acc update self(this%part)
   end subroutine measure_step

   subroutine pack_vector(this, new, v)
      !! v = the stored form of the amplitudes `new` (module header); `v` is one device-mapped column (its first element)
      type(trc_uccsd_diis_t), intent(in) :: this
      type(trc_uccsd_amps_t), intent(in) :: new
      real(dp), intent(inout) :: v(*)

      integer :: oa, ob, va, vb

      oa = this%noa
      ob = this%nob
      va = this%nva
      vb = this%nvb
      call kernel_copy(oa*va, new%t1a, v(this%off(1) + 1))
      call kernel_copy(ob*vb, new%t1b, v(this%off(2) + 1))
      call kernel_pack_same(oa, va, new%t2aa, v(this%off(3) + 1))
      call kernel_pack_same(ob, vb, new%t2bb, v(this%off(4) + 1))
      call kernel_copy(oa*ob*va*vb, new%t2ab, v(this%off(5) + 1))
   end subroutine pack_vector

   subroutine unpack_vector(this, v, amps)
      !! The amplitudes from a stored vector `v` (device-mapped), every element of the full blocks written
      type(trc_uccsd_diis_t), intent(in) :: this
      real(dp), intent(in) :: v(*)
      type(trc_uccsd_amps_t), intent(inout) :: amps

      integer :: oa, ob, va, vb

      oa = this%noa
      ob = this%nob
      va = this%nva
      vb = this%nvb
      call kernel_copy(oa*va, v(this%off(1) + 1), amps%t1a)
      call kernel_copy(ob*vb, v(this%off(2) + 1), amps%t1b)
      call kernel_unpack_same(oa, va, v(this%off(3) + 1), amps%t2aa)
      call kernel_unpack_same(ob, vb, v(this%off(4) + 1), amps%t2bb)
      call kernel_copy(oa*ob*va*vb, v(this%off(5) + 1), amps%t2ab)
   end subroutine unpack_vector

   subroutine push_host(this, la, old, new, keep)
      !! `push` with the history on the host (HOST HISTORY in the module header): the next slot's columns are mapped,
      !! filled and measured by the same kernels, copied up and unmapped; each older error comes down for its dot
      type(trc_uccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      type(trc_uccsd_amps_t), intent(in) :: old, new
      logical, intent(in) :: keep

      integer :: slot, i, other
      real(dp) :: ee, dot

      ! the slot the entry would take; before the first kept push it is free, after it `keep` stays true
      slot = modulo(this%newest, this%size) + 1
      !$acc enter data create(this%err(:, slot), this%vec(:, slot))
      call measure_step(this, la, old, new, this%err(1, slot), ee)
      this%finite = ee <= huge(1.0_dp) .and. ee >= 0.0_dp
      if (.not. this%finite .or. .not. keep) then
         ! the host columns were not written: a refused or unkept step leaves the ring as it was
         !$acc exit data delete(this%err(:, slot), this%vec(:, slot))
         if (.not. this%finite) then
            call this%status%set(ERROR_VALIDATION, "trc_uccsd_diis: the amplitude step is not finite")
         else
            this%step_norm2 = sqrt(ee)
            this%step_max = maxval(this%part)
         end if
         return
      end if
      this%step_norm2 = sqrt(ee)
      this%step_max = maxval(this%part)
      call pack_vector(this, new, this%vec(1, slot))
      !$acc exit data copyout(this%vec(:, slot))
      !$acc update self(this%err(:, slot))
      this%newest = slot
      if (this%nstored < this%size) this%nstored = this%nstored + 1
      do i = 1, this%nstored
         other = slot_of_age(this, i)
         if (other == slot) then
            dot = ee
         else
            !$acc enter data copyin(this%err(:, other))
            dot = la%dot(this%n, this%err(1, slot), this%err(1, other))
            !$acc exit data delete(this%err(:, other))
         end if
         this%overlap(slot, other) = dot
         this%overlap(other, slot) = dot
      end do
      !$acc exit data delete(this%err(:, slot))
   end subroutine push_host

   subroutine diis_next(this, la, new, amps, extrapolated)
      !! The next iterate, into `amps`: the DIIS combination of the history when it holds two entries or more and its
      !! system is solvable, else a copy of `new`. A breakdown restarts the history. `amps` may be the `old` of the
      !! last push.
      class(trc_uccsd_diis_t), intent(inout) :: this
      type(trc_linalg_t), intent(in) :: la
      type(trc_uccsd_amps_t), intent(in) :: new
      type(trc_uccsd_amps_t), intent(inout) :: amps
      logical, intent(out) :: extrapolated

      real(dp), allocatable :: weights(:), b(:, :)
      integer :: i, j, m, oa, ob, va, vb
      logical :: ok

      extrapolated = .false.
      oa = this%noa
      ob = this%nob
      va = this%nva
      vb = this%nvb
      if (this%size >= 2 .and. this%nstored >= 2) then
         m = this%nstored
         allocate (weights(m), b(m, m))
         do j = 1, m
            do i = 1, m
               b(i, j) = this%overlap(slot_of_age(this, i), slot_of_age(this, j))
            end do
         end do
         call rccsd_diis_solve(b, weights, ok)
         if (ok) then
            this%coef = 0.0_dp
            do i = 1, m
               this%coef(slot_of_age(this, i)) = weights(i)
            end do
            ! slots 1..nstored are exactly the ones in use (a ring fills them in order before it wraps)
            if (this%host) then
               ! one host GEMV over the contiguous columns (threaded where the host BLAS is), then down and unpacked
               call pic_gemv(this%vec(:, 1:m), this%coef(1:m), this%comb, alpha=1.0_dp, beta=0.0_dp)
               !$acc enter data copyin(this%comb)
               call unpack_vector(this, this%comb, amps)
               !$acc exit data delete(this%comb)
            else
               !$acc update device(this%coef)
               call la%gemm("N", "N", this%n, 1, m, 1.0_dp, this%vec, this%n, this%coef, m, 0.0_dp, this%comb, this%n)
               call unpack_vector(this, this%comb, amps)
            end if
            extrapolated = .true.
         else
            this%restarts = this%restarts + 1
            call this%reset()
            call this%status%set(ERROR_VALIDATION, "trc_uccsd_diis: the DIIS system is singular or not finite; "// &
                                 "history restarted")
         end if
      end if
      if (extrapolated) return
      call kernel_copy(oa*va, new%t1a, amps%t1a)
      call kernel_copy(ob*vb, new%t1b, amps%t1b)
      call kernel_copy(oa*oa*va*va, new%t2aa, amps%t2aa)
      call kernel_copy(ob*ob*vb*vb, new%t2bb, amps%t2bb)
      call kernel_copy(oa*ob*va*vb, new%t2ab, amps%t2ab)
   end subroutine diis_next

   subroutine kernel_copy(n, a, c)
      !! ---------------------------------------------------------------------
      !! the kernels: explicit-shape dummies, one `do concurrent` over ONE flattened
      !! index whose body calls an item routine of this module or an intrinsic
      !! ---------------------------------------------------------------------
      !! c = a
      integer, intent(in) :: n
      real(dp), intent(in) :: a(n)
      real(dp), intent(out) :: c(n)
      integer :: t

      do concurrent(t=1:n)
         c(t) = a(t)
      end do
   end subroutine kernel_copy

   subroutine kernel_diff(n, old, new, e)
      !! e = new - old
      integer, intent(in) :: n
      real(dp), intent(in) :: old(n), new(n)
      real(dp), intent(out) :: e(n)
      integer :: t

      do concurrent(t=1:n)
         e(t) = new(t) - old(t)
      end do
   end subroutine kernel_diff

   subroutine kernel_step_same(no, nv, old, new, e)
      !! e(pair(i,j), pair(a,b)) = 2 x the antisymmetrised average of new - old, i < j, a < b
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: old(no, no, nv, nv), new(no, no, nv, nv)
      real(dp), intent(out) :: e((no*(no - 1)/2)*(nv*(nv - 1)/2))
      integer :: t

      do concurrent(t=1:(no*(no - 1)/2)*(nv*(nv - 1)/2))
         e(t) = 2.0_dp*(orbit_average(TRC_DC_INDEX(t), no, nv, new) - orbit_average(TRC_DC_INDEX(t), no, nv, old))
      end do
   end subroutine kernel_step_same

   subroutine kernel_pack_same(no, nv, t2, v)
      !! v(pair(i,j), pair(a,b)) = the antisymmetrised average of t2, i < j, a < b
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp), intent(out) :: v((no*(no - 1)/2)*(nv*(nv - 1)/2))
      integer :: t

      do concurrent(t=1:(no*(no - 1)/2)*(nv*(nv - 1)/2))
         v(t) = orbit_average(TRC_DC_INDEX(t), no, nv, t2)
      end do
   end subroutine kernel_pack_same

   subroutine kernel_unpack_same(no, nv, v, t2)
      !! t2(i,j,a,b) = sign v(pair, pair) of its orbit, 0 for i = j or a = b
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: v((no*(no - 1)/2)*(nv*(nv - 1)/2))
      real(dp), intent(out) :: t2(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         t2(t) = unpack_item(TRC_DC_INDEX(t), no, nv, v)
      end do
   end subroutine kernel_unpack_same

   subroutine kernel_chunk_max_diff(n, npart, old, new, part)
      !! part(p) = max |new - old| over the elements p, p + npart, ... (0 when there are none)
      integer, intent(in) :: n, npart
      real(dp), intent(in) :: old(n), new(n)
      real(dp), intent(out) :: part(npart)
      integer :: p

      do concurrent(p=1:npart)
         part(p) = chunk_max_diff_item(TRC_DC_INDEX(p), n, npart, old, new)
      end do
   end subroutine kernel_chunk_max_diff

   pure function pair(x, y) result(p)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies
      !! ---------------------------------------------------------------------
      !! The 1-based index of the pair x < y, y slowest
      !$acc routine seq
      integer, intent(in) :: x, y
      integer :: p

      p = x + ((y - 1)*(y - 2))/2
   end function pair

   pure subroutine unpair(p, x, y)
      !! The pair x < y of index p (the inverse of `pair`)
      !$acc routine seq
      integer, intent(in) :: p
      integer, intent(out) :: x, y

      ! the largest y with (y-1)(y-2)/2 < p, from the root, then corrected for its rounding
      y = int(0.5_dp*(3.0_dp + sqrt(real(8*p - 7, dp))))
      do while (((y - 1)*(y - 2))/2 >= p)
         y = y - 1
      end do
      do while (((y - 1)*y)/2 < p)
         y = y + 1
      end do
      x = p - ((y - 1)*(y - 2))/2
   end subroutine unpair

   pure function orbit_average(t, no, nv, t2) result(v)
      !! (t2(i,j,a,b) - t2(j,i,a,b) - t2(i,j,b,a) + t2(j,i,b,a))/4 at packed position t of (pair(i,j), pair(a,b))
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t2(no, no, nv, nv)
      real(dp) :: v
      integer :: npo, i, j, a, b

      npo = (no*(no - 1))/2
      call unpair(mod(t - 1, npo) + 1, i, j)
      call unpair((t - 1)/npo + 1, a, b)
      v = 0.25_dp*(t2(i, j, a, b) - t2(j, i, a, b) - t2(i, j, b, a) + t2(j, i, b, a))
   end function orbit_average

   pure function unpack_item(t, no, nv, v) result(x)
      !! The full element at position t of (no, no, nv, nv) from the packed v
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: v((no*(no - 1)/2)*(nv*(nv - 1)/2))
      real(dp) :: x
      integer :: i, j, a, b, q
      real(dp) :: s

      q = t - 1
      i = mod(q, no) + 1
      q = q/no
      j = mod(q, no) + 1
      q = q/no
      a = mod(q, nv) + 1
      b = q/nv + 1
      x = 0.0_dp
      if (i == j .or. a == b) return
      s = 1.0_dp
      if (i > j) s = -s
      if (a > b) s = -s
      x = s*v(pair(min(i, j), max(i, j)) + ((no*(no - 1))/2)*(pair(min(a, b), max(a, b)) - 1))
   end function unpack_item

   pure function chunk_max_diff_item(p, n, npart, old, new) result(v)
      !! max |new - old| over the elements p, p + npart, ...
      !$acc routine seq
      integer, intent(in) :: p
      integer, intent(in) :: n, npart
      real(dp), intent(in) :: old(n), new(n)
      real(dp) :: v
      integer :: k

      v = 0.0_dp
      do k = p, n, npart
         v = max(v, abs(new(k) - old(k)))
      end do
   end function chunk_max_diff_item

end module trc_uccsd_diis
