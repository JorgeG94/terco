!
! The one-particle intermediates and the energy functional of a closed-shell
! RI-CCSD(T) calculation: tau, Foo, Fvv, Fov, Loo, Lvv, E(t1, t2) and the MP2
! starting amplitudes.
!
! Hirata, Podeszwa, Tobita and Bartlett, JCP 120, 2581 (2004), Eqs. (37)-(41),
! as pyscf/cc/rintermediates.py and rccsd.energy write them, ported from the
! same author's mqc_czt_rcc.f90 (build_tau, cc_foo, cc_fvv, cc_fov, cc_loo,
! cc_lvv, rccsd_correlation_energy, mp2_guess). Chemists' notation, spatial
! orbitals, REAL orbitals (so (ia|jb) = (jb|ia) and (ij|ka) = (ka|ij)).
!
! LAYOUT, as in mqc (first index fastest):
!
!     t1(i,a)   t2(i,j,a,b)   tau(i,j,a,b)   Foo(k,i)   Fvv(a,c)   Fov(k,c)
!     Loo(k,i)  Lvv(a,c)
!
! which is also PySCF's index order for each of them.
!
! CANONICAL ORBITALS are assumed: the Fock matrix is diagonal, f_ov = 0. The
! bare `foo`/`fvv` pyscf adds to Foo, Fvv (and so to Loo, Lvv) is therefore
! NOT in these arrays, exactly as in mqc: it is diag(eps_o), diag(eps_v), and
! update_amps subtracts the same diagonal straight back out. To compare with
! pyscf's cc_Foo, add eps_o on the diagonal. The `f_ov t1` terms of Loo, Lvv
! and the 2 f_ov t1 term of the energy are zero for the same reason. Leaving the
! diagonal out is exact only while the amplitude denominators are exactly the Fock
! diagonal (e_i - e_a, ...): a level shift would have to be added to the Fvv, Lvv
! diagonal (and the Foo, Loo one) here.
!
! The linear-algebra handle `la` is taken intent(in): the caller initialises it
! first (as `trc_rccsd_ints_t%build` does).
!
! How each becomes GEMMs (the work is O(o^3 v^2) for Foo, Fvv and O(o^2 v^2)
! or O(o v^2 naux) for the rest; only Foo and Fvv are O(N^5)):
!
!     L(k,c,l,d) = 2 (kc|ld) - (kd|lc)   built once (`init` of the scratch),
!                  it is the combination of Foo, Fvv, Fov and the energy
!     Foo  = L_(k;cld) . taup_(i;cld)^T         taup(i,c,l,d) = tau(i,l,c,d)
!     Fvv  = - taur_(kld;a)^T . lq_(kld;c)      taur(k,l,d,a) = tau(k,l,a,d)
!                                               lq(k,l,d,c)   = L(k,c,l,d)
!     Fov  = L_(kc;ld) . t1_(ld)                (a matrix-vector product)
!     Loo  = Foo + lam_(ki;lc) . t1_(lc)        lam = 2 (ki|lc) - (li|kc)
!     Lvv  = Fvv + sum_kd [2 (kd|ac) - (kc|ad)] t1(k,d), from the fitted factors
!            ((kd|ac) = sum_P b_ov(kd,P) b_vv(ac,P); no (ia|bc) block exists):
!              N1(k,a;P) = sum_d t1(k,d) b_vv(d,a;P)    ONE GEMM (o, v naux, v), kept
!                                                       in `n1` for the T2 equation
!              direct    2 b_vv(ac;P) u(P), u = b_ov^T t1   two matrix-vector products
!              exchange  - sum_(k,P) N1(k,a;P) b_ov(k,c;P)   ONE GEMM (v, v, o naux) of
!                        N1 and b_ov permuted to (k,P,.) (`n1p`; `bovp` is b_ov packed once on
!                        the whole form, in chunks of columns on the slab route);
!                        2 o v^2 naux flops, o times fewer than one GEMM into an
!                        o^2 v^2 R((k,c),(k',a)) followed by its trace over k = k'
!
! RESIDENCY. Every array of the three types here exists on the host AND on the
! device (`enter data` in `init`, `exit data` in `release`, on the same
! `x%name` expression). The device copy is the one the kernels use; `push`
! sends the host copy of the amplitudes, `pull` brings results back. Each
! component is mapped on its own and the parent type is never mapped, so a
! kernel gets an array only as an explicit-shape dummy argument of a
! `kernel_*` routine below and never names `x%name` in a `do concurrent`
! body (an illegal address under mem:separate that the host build hides).
! `trc_rccsd_ints_t` follows the same rule.
!
! DETERMINISM. The energy is summed from one partial per (j,b) in ascending
! order of that pair, on the host, so it does not depend on the thread count
! or on host against device. The GEMMs are the library's.
!
! SCRATCH, allocated once by `trc_rccsd_scratch_t%init` (o = active occupied,
! v = virtual, 8 bytes each, device and host):
!
!     lov      o^2 v^2    L(k,c,l,d), kept for the life of the integrals
!     pack1    o^2 v^2    taup (Foo), then taur (Fvv): the only per-call scratch
!     lq       o^2 v^2    lq(k,l,d,c), read by Fvv alone; not allocated when `init` is told it is lent
!     lam      o^3 v      Loo's combination, kept for the life of the integrals
!     part_s, part_d  o v   energy partials
!     n1       o v naux   N1(k,a;P), written by Lvv and read by the T2 equation (the slab route: o ncol naux, N1 of the own
!                         columns, at least the ring rows' p2)
!     n1p      o v naux   N1 as (k,P,a) for Lvv; per call, the T1 equation borrows it (the slab route: the larger of o ncol naux
!                         and the ring rows' f1, `rccsd_w_slab_scratch_sizes`)
!     bovp     o v naux   b_ov as (k,P,c), kept for the life of the integrals (not on the slab route)
!     u        naux
!
! Every block is addressed with a default integer: a block above 2^31-1
! elements is refused by `init` (status), not wrapped.
!
! STALE PACKS. `init` packs lov, lq and lam from the integrals once and records
! `ints%stamp`. After `ints%build` is called again (new geometry or orbitals,
! even with the same no and nv) the stamp differs and every routine that takes
! `ints` refuses with a message: re-`init` the scratch. `rccsd_inter_energy`
! takes no `ints`, so it cannot check; its caller keeps the scratch and the
! integrals in step.
!
! Failures are reported in `scratch%status` (a routine whose `ints`, `amps`, `inter`
! or `scr` differ in (no, nv), or are not built, sets it and returns without touching
! anything); none stops.
!
! SLAB. `init` can be given a `slab`, the virtuals d a rank owns (trc_rccsd_layout): lov and lq then hold those columns
! only, and Foo, Fvv, Fov (`rccsd_inter_part`) and the energy (`rccsd_inter_energy_part`) are the PARTIAL sums over them,
! which the ranks add (trc_rccsd_update, PARTIAL SUMS). Foo and Fvv are one GEMM over the slab's columns (a slab that is
! every virtual is the unsplit GEMM), Fov one GEMM per run of consecutive virtuals. `lean` makes a follower's scratch
! (lov, lq, pack1 over its columns, n1p, the energy partials). The energy partials of b the slab does not own are zero.
!
! RANKS. No MPI call here: every rank that holds the integrals can run these routines on its own device; the allreduce of
! the partial sums is trc_rccsd_update's and trc_rccsd_driver's (RANKS).
#include "inc/trc_dc_index.inc"

module trc_rccsd_inter
   use pic_types, only: dp, int32, int64
   use trc_rccsd_ints, only: trc_rccsd_ints_t, rccsd_ints_cols, rccsd_ints_ooov_cols
   use trc_rccsd_steps, only: rccsd_steps_gemm_flops
   use trc_rccsd_layout, only: trc_rccsd_dslab_t, rccsd_layout_dslab_full
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use pic_strings, only: to_string
   implicit none
   private

   character(len=*), parameter :: STALE_MSG = "trc_rccsd_inter: the integrals were rebuilt after the scratch was "// &
                                              "initialised; re-init the scratch after ints%build"

   public :: trc_rccsd_amps_t, trc_rccsd_inter_t, trc_rccsd_scratch_t
   public :: rccsd_inter_build_tau, rccsd_inter_foo, rccsd_inter_fvv, rccsd_inter_fov, rccsd_inter_loo, rccsd_inter_lvv
   public :: rccsd_inter_one_particle, rccsd_inter_energy, rccsd_inter_mp2_guess, rccsd_inter_mp2_own, rccsd_inter_flops
   public :: rccsd_inter_drop_lq, rccsd_inter_pack_lq, rccsd_inter_pack_lam, rccsd_inter_loo_part
   public :: rccsd_inter_part, rccsd_inter_part_flops, rccsd_inter_energy_ovov, rccsd_inter_energy_sum
   public :: rccsd_inter_energy_part, rccsd_inter_n1_rows, rccsd_inter_lvv_part

   type :: trc_rccsd_amps_t
      !! The amplitudes t1(i,a), t2(i,j,a,b) on host and device
      type(error_t) :: status  !! set by `init`: a refusal (they do not fit on the device) leaves the type empty
      integer :: no = 0  !! active occupied orbitals
      integer :: nv = 0  !! virtual orbitals
      real(dp), allocatable :: t1(:, :)        !! t1(i,a)
      real(dp), allocatable :: t2(:, :, :, :)  !! t2(i,j,a,b)
      real(dp), allocatable :: t2own(:, :, :, :)
      !! t2(i,j,a,bl) for the columns b of the rank's slab, in the slab's local column order, o o v ncol (the slab route of the
      !! update: the readers of a rank's own columns read this, and on the route the whole `t2` is not allocated during the
      !! iterations). Made by `own_init`, written by the MP2 start, `own_from_host`, the DIIS and the iterations' own slab
      logical :: t2own_mapped = .false.
      !! `t2own` is allocated AND present on the device (`own_init` sets it, `unmap_t2own` and `map_t2own` change it, `own_free`
      !! clears it); the host copy is kept either way. A (T) that reads the amplitudes from the node's store takes it off the
      !! device for the length of its run (the slab route's columns are o^2 v nb doubles per rank)
      logical :: t2_mapped = .false.
      !! `t2` is allocated AND present on the device (`init` sets it; `unmap_t2` and `map_t2` change it); the host copy is kept
      !! either way and is the truth while this is false: a store-fed (T) takes t2 off the device, and the slab route leaves it
      !! off when the gathered whole t2 does not fit. `push`, `pull` and `release` touch the device copy only when it is, and a
      !! device reader of the whole t2 (the resident (T) routines) needs it (`t2_check`)
   contains
      procedure :: init => amps_init
      procedure :: init_device => amps_init_device
      procedure :: release => amps_release
      procedure :: push => amps_push
      procedure :: push_t1 => amps_push_t1
      procedure :: pull => amps_pull
      procedure :: own_init => amps_own_init
      procedure :: own_from_host => amps_own_from_host
      procedure :: own_free => amps_own_free
      procedure :: unmap_t2own => amps_unmap_t2own
      procedure :: map_t2own => amps_map_t2own
      procedure :: unmap_t2 => amps_unmap_t2
      procedure :: map_t2 => amps_map_t2
      procedure :: t2_check => amps_t2_check
   end type trc_rccsd_amps_t

   type :: trc_rccsd_inter_t
      !! tau and the one-particle intermediates on host and device, valid after the matching routine
      type(error_t) :: status  !! set by `init`: a refusal (tau does not fit on the device) leaves the type empty
      integer :: no = 0
      integer :: nv = 0
      real(dp), allocatable :: tau(:, :, :, :)  !! t2(i,j,a,b) + t1(i,a) t1(j,b); with `own`, only the columns b of the slab
      logical :: own = .false.
      !! tau holds only the columns b of the rank's slab, tau(i,j,a,bl) for the slab's column bl (the slab form of the update: a
      !! rank's readers of tau all read its own virtuals in the last index; the visiting panels of the owned ladder are formed from
      !! t2 and t1 on the fly, `rccsd_ladder_owned_from_amps`). `init(ncols=)` makes it so
      real(dp), allocatable :: foo(:, :)        !! Foo(k,i), without the diagonal eps_o
      real(dp), allocatable :: fvv(:, :)        !! Fvv(a,c), without the diagonal eps_v
      real(dp), allocatable :: fov(:, :)        !! Fov(k,c)
      real(dp), allocatable :: loo(:, :)        !! Loo(k,i), without the diagonal eps_o
      real(dp), allocatable :: lvv(:, :)        !! Lvv(a,c), without the diagonal eps_v
   contains
      procedure :: init => inter_init
      procedure :: init_device => inter_init_device
      procedure :: release => inter_release
      procedure :: pull => inter_pull
   end type trc_rccsd_inter_t

   type :: trc_rccsd_scratch_t
      !! The work arrays of the routines below, sizes in the module header
      type(error_t) :: status  !! set by `init` and by every routine that refuses its arguments
      integer :: no = 0
      integer :: nv = 0
      integer :: stamp = 0  !! `ints%stamp` of the integrals `init` packed from
      type(trc_rccsd_dslab_t) :: slab
      !! the virtuals d that lov, lq and pack1 hold as columns, in local order (every virtual unless `init` was given a
      !! slab): Foo, Fvv, Fov and the energy then sum over these d alone, the PARTIAL sums the ranks add
      logical :: lean = .false.  !! `init` made the follower's scratch: the partials' arrays only (no lam, n1, bovp, u)
      real(dp), allocatable :: lov(:, :, :, :)  !! L(k,c,l,d) = 2 (kc|ld) - (kd|lc), o o v ncol: d = the slab's columns
      real(dp), allocatable :: pack1(:)         !! o^2 v^2; o^2 v ncol when lean; not allocated when borrowed (lent by the caller)
      real(dp), allocatable :: lq(:)            !! o o ncol v, lq(k,l,d,c) = L(k,c,l,d), built by `init` (borrowed: lent, refilled)
      real(dp), allocatable :: lam(:)
      !! o^3 v, lam(k,i,l,c) = 2 (ki|lc) - (li|kc), built by `init`; with `lam_own` o^3 ncol, the columns c of `slab`
      logical :: lam_own = .false.
      !! `lam` holds the slab's own columns c only (the integrals are the slab route's, `ints%own_cols`): Loo is then formed
      !! from the ranks' partial sums (`rccsd_inter_loo_part`) and `rccsd_inter_loo` refuses
      real(dp), allocatable :: part_s(:)        !! o v energy partials, singles part
      real(dp), allocatable :: part_d(:)        !! o v energy partials, doubles part
      real(dp), allocatable :: n1(:)            !! o v naux, N1(k,a;P) = sum_d t1(k,d) b_vv(d,a;P), from `rccsd_inter_lvv`
      real(dp), allocatable :: n1p(:)           !! o v naux, N1 permuted to (k,P,a) for Lvv: per-call scratch
      real(dp), allocatable :: bovp(:)          !! o v naux, b_ov permuted to (k,P,c), built by `init`
      real(dp), allocatable :: u(:)             !! naux, u(P) = sum_kd b_ov(kd,P) t1(k,d)
   contains
      procedure :: init => scratch_init
      procedure :: alloc_front => scratch_alloc_front
      procedure :: release => scratch_release
   end type trc_rccsd_scratch_t

contains

   ! ---------------------------------------------------------------------
   ! the types
   ! ---------------------------------------------------------------------
   subroutine amps_init(this, no, nv, t1_only)
      !! Zeroed amplitudes on host and device; `status` says so when they do not fit on the device (nothing is allocated).
      !! With `t1_only` t2 is left unallocated: the new amplitudes of the first rank in the slab form of the update, which
      !! never writes the whole t2 (trc_rccsd_update, SLABS). Calling `init` again without it gives the whole type.
      class(trc_rccsd_amps_t), intent(inout) :: this
      integer, intent(in) :: no, nv
      logical, intent(in), optional :: t1_only

      logical :: only1

      only1 = .false.
      if (present(t1_only)) only1 = t1_only
      call amps_make(this, no, nv, .true., only1)
   end subroutine amps_init

   subroutine amps_init_device(this, no, nv)
      !! As `init`, but only the device copy is zeroed: the host copy holds nothing until `pull`. For work arrays,
      !! whose host copy is not read: writing it is a page fault per 4 KiB page (54 ms for 85 MB, measured)
      class(trc_rccsd_amps_t), intent(inout) :: this
      integer, intent(in) :: no, nv

      call amps_make(this, no, nv, .false., .false.)
   end subroutine amps_init_device

   subroutine amps_make(this, no, nv, host_zero, only1)
      !! `init` and `init_device`; `only1` leaves t2 unallocated
      class(trc_rccsd_amps_t), intent(inout) :: this
      integer, intent(in) :: no, nv
      logical, intent(in) :: host_zero, only1

      call this%release()
      call this%status%clear()
      if (only1) then
         if (.not. device_memory_fits(this%status, "trc_rccsd_inter: the amplitudes, t1 only (o "//to_string(no)//", v "// &
                                      to_string(nv)//")", 8_int64*int(no, int64)*nv)) return
      else
         if (.not. device_memory_fits(this%status, "trc_rccsd_inter: the amplitudes (o "//to_string(no)//", v "// &
                                      to_string(nv)//")", 8_int64*(int(no, int64)*nv + int(no, int64)*no*nv*nv))) return
      end if
      this%no = no
      this%nv = nv
      allocate (this%t1(no, nv))
      if (host_zero) then
         this%t1 = 0.0_dp
         !$acc enter data copyin(this%t1)
      else
         !$acc enter data create(this%t1)
         call kernel_zero(int(no, int64)*nv, this%t1)
      end if
      if (only1) return
      allocate (this%t2(no, no, nv, nv))
      if (host_zero) then
         this%t2 = 0.0_dp
         !$acc enter data copyin(this%t2)
      else
         !$acc enter data create(this%t2)
         call kernel_zero(int(no, int64)*no*nv*nv, this%t2)
      end if
      this%t2_mapped = .true.
   end subroutine amps_make

   subroutine amps_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_amps_t), intent(inout) :: this

      call this%own_free()
      if (allocated(this%t1)) then
         !$acc exit data delete(this%t1)
         deallocate (this%t1)
      end if
      if (allocated(this%t2)) then
         if (this%t2_mapped) then
            !$acc exit data delete(this%t2)
         end if
         deallocate (this%t2)
      end if
      this%t2_mapped = .false.
      this%no = 0
      this%nv = 0
   end subroutine amps_release

   subroutine amps_own_init(this, ncol, ok)
      !! The own-columns array `t2own` (o o v ncol), zeroed, on host and device, for a slab of `ncol` columns. `ok` is false
      !! (nothing allocated) when the allocation fails
      class(trc_rccsd_amps_t), intent(inout) :: this
      integer, intent(in) :: ncol
      logical, intent(out) :: ok

      integer :: stat

      call this%own_free()
      ok = .false.
      if (this%no <= 0 .or. this%nv <= 0 .or. ncol < 0) return
      if (.not. device_memory_fits(this%status, "trc_rccsd_inter: the own columns of t2 (o "//to_string(this%no)//", v "// &
                                   to_string(this%nv)//", "//to_string(ncol)//" columns)", &
                                   8_int64*this%no*this%no*this%nv*ncol)) return
      allocate (this%t2own(this%no, this%no, this%nv, ncol), stat=stat)
      if (stat /= 0) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the own columns of t2 could not be allocated")
         return
      end if
      this%t2own = 0.0_dp
      !$acc enter data copyin(this%t2own)
      this%t2own_mapped = .true.
      ok = .true.
   end subroutine amps_own_init

   subroutine amps_own_free(this)
      !! Frees `t2own` (host and device); safe when it is not allocated
      class(trc_rccsd_amps_t), intent(inout) :: this

      if (allocated(this%t2own)) then
         if (this%t2own_mapped) then
            !$acc exit data delete(this%t2own)
         end if
         deallocate (this%t2own)
      end if
      this%t2own_mapped = .false.
   end subroutine amps_own_free

   subroutine amps_unmap_t2own(this)
      !! Takes `t2own` off the device (`exit data delete` on the name `own_init` entered it with) and keeps the host array,
      !! which is NOT refreshed from the device first: `keep_slabs` did, and a slabs-only state is not iterated again. A no-op
      !! when it is not allocated or not mapped
      class(trc_rccsd_amps_t), intent(inout) :: this

      if (.not. allocated(this%t2own) .or. .not. this%t2own_mapped) return
      !$acc exit data delete(this%t2own)
      this%t2own_mapped = .false.
   end subroutine amps_unmap_t2own

   subroutine amps_map_t2own(this, ok)
      !! The inverse of `unmap_t2own`: the host `t2own` onto the device (`enter data copyin`) when it fits; `ok` false, nothing
      !! mapped and the host copy untouched, when it does not or `t2own` is not allocated. A no-op with ok true when mapped
      class(trc_rccsd_amps_t), intent(inout) :: this
      logical, intent(out) :: ok

      type(error_t) :: fit

      ok = .false.
      if (.not. allocated(this%t2own)) return
      if (this%t2own_mapped) then
         ok = .true.
         return
      end if
      if (.not. device_memory_fits(fit, "trc_rccsd_inter: the own columns of t2 (o "//to_string(this%no)//", v "// &
                                   to_string(this%nv)//")", 8_int64*size(this%t2own, kind=int64))) return
      !$acc enter data copyin(this%t2own)
      this%t2own_mapped = .true.
      ok = .true.
   end subroutine amps_map_t2own

   subroutine amps_own_from_host(this, sl)
      !! t2own = the columns of the whole HOST `t2` that the slab `sl` holds, run by run (`sl%merged`), then to the device. The
      !! start a caller supplies (`use_start`): every rank holds the whole host array and takes its own columns from it. Needs
      !! `own_init` for a slab of `sl%ncol` columns
      class(trc_rccsd_amps_t), intent(inout) :: this
      type(trc_rccsd_dslab_t), intent(in) :: sl

      integer :: nrun, k
      integer :: vfirst(2), vcount(2), col0(2)

      if (sl%ncol <= 0 .or. .not. allocated(this%t2own) .or. .not. allocated(this%t2)) return
      call sl%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         this%t2own(:, :, :, col0(k) + 1:col0(k) + vcount(k)) = this%t2(:, :, :, vfirst(k):vfirst(k) + vcount(k) - 1)
      end do
      !$acc update device(this%t2own)
   end subroutine amps_own_from_host

   subroutine amps_unmap_t2(this)
      !! Takes the whole `t2` off the device (`exit data delete` on the name `init` entered it with) and keeps the host array:
      !! the slab route holds the amplitudes as `t2own` during the iterations, and a store-fed (T) reads t2 from the node's host
      !! store (t2 is the biggest array on the device after (vv|P)). The host copy is NOT refreshed from the device first: `pull`
      !! before it when the device is newer. A no-op when it is not mapped
      class(trc_rccsd_amps_t), intent(inout) :: this

      if (.not. allocated(this%t2) .or. .not. this%t2_mapped) return
      !$acc exit data delete(this%t2)
      this%t2_mapped = .false.
   end subroutine amps_unmap_t2

   subroutine amps_map_t2(this, ok, why)
      !! The inverse of `unmap_t2`: puts the host `t2` on the device (copy in) when it fits in the free device memory; `ok`
      !! false, with `why`, when it does not (the host copy stays current, nothing is mapped). A no-op with ok true when it is
      !! mapped already; ok false when `t2` is not allocated
      class(trc_rccsd_amps_t), intent(inout) :: this
      logical, intent(out) :: ok
      character(len=*), intent(out), optional :: why

      type(error_t) :: st

      if (present(why)) why = ""
      ok = .false.
      if (.not. allocated(this%t2)) then
         if (present(why)) why = "trc_rccsd_inter: map_t2: t2 is not allocated"
         return
      end if
      if (this%t2_mapped) then
         ok = .true.
         return
      end if
      if (.not. device_memory_fits(st, "trc_rccsd_inter: the whole t2 (o "//to_string(this%no)//", v "//to_string(this%nv)//")", &
                                   8_int64*size(this%t2, kind=int64))) then
         if (present(why)) why = st%get_message()
         return
      end if
      !$acc enter data copyin(this%t2)
      this%t2_mapped = .true.
      ok = .true.
   end subroutine amps_map_t2

   subroutine amps_t2_check(this, ok, why)
      !! `ok` when the whole `t2` is allocated and on the device (what the device readers of the whole array need, the resident
      !! (T) routines among them); else `why` says which, naming `map_t2`
      class(trc_rccsd_amps_t), intent(in) :: this
      logical, intent(out) :: ok
      character(len=*), intent(out) :: why

      ok = allocated(this%t2)
      why = ""
      if (.not. ok) then
         why = "trc_rccsd_inter: t2 is not allocated (nothing for map_t2 to put on the device)"
      else if (.not. this%t2_mapped) then
         ok = .false.
         why = "trc_rccsd_inter: t2 is not on the device (host copy only: a store-fed (T) took it off with unmap_t2, or "// &
               "the slab route's whole t2 did not fit): map_t2 puts it there"
      end if
   end subroutine amps_t2_check

   subroutine amps_push(this)
      !! Host copy to device (t2 too when it is held and on the device: an `update device` of an array that is not mapped is a
      !! run-time error, and while `t2_mapped` is false the host copy is the truth, so there is nothing to send)
      class(trc_rccsd_amps_t), intent(inout) :: this

      if (.not. allocated(this%t1)) return
      !$acc update device(this%t1)
      if (allocated(this%t2) .and. this%t2_mapped) then
         !$acc update device(this%t2)
      end if
   end subroutine amps_push

   subroutine amps_push_t1(this)
      !! t1 host copy to device, t2 left alone: for a t2 that `map_t2` has just copied in
      class(trc_rccsd_amps_t), intent(inout) :: this

      if (.not. allocated(this%t1)) return
      !$acc update device(this%t1)
   end subroutine amps_push_t1

   subroutine amps_pull(this)
      !! Device copy to host (t2 too when it is held and on the device: while `t2_mapped` is false the host copy is the truth,
      !! so there is nothing to fetch)
      class(trc_rccsd_amps_t), intent(inout) :: this

      if (.not. allocated(this%t1)) return
      !$acc update self(this%t1)
      if (allocated(this%t2) .and. this%t2_mapped) then
         !$acc update self(this%t2)
      end if
   end subroutine amps_pull

   subroutine inter_init(this, no, nv, ncols)
      !! Intermediates on host and device, zeroed; `status` says so when they do not fit on the device (nothing is allocated).
      !! With `ncols` tau is the slab of that many columns (`own`), o o v ncols, not o o v v
      class(trc_rccsd_inter_t), intent(inout) :: this
      integer, intent(in) :: no, nv
      integer, intent(in), optional :: ncols

      call inter_make(this, no, nv, .true., ncols)
   end subroutine inter_init

   subroutine inter_init_device(this, no, nv)
      !! As `init`, but only the device copies are zeroed: the host copies hold nothing until `pull`
      !! (`trc_rccsd_amps_t%init_device` says why)
      class(trc_rccsd_inter_t), intent(inout) :: this
      integer, intent(in) :: no, nv

      call inter_make(this, no, nv, .false.)
   end subroutine inter_init_device

   subroutine inter_make(this, no, nv, host_zero, ncols)
      !! `init` and `init_device`; `ncols` makes tau the slab of that many columns
      class(trc_rccsd_inter_t), intent(inout) :: this
      integer, intent(in) :: no, nv
      logical, intent(in) :: host_zero
      integer, intent(in), optional :: ncols

      integer :: nc

      call this%release()
      call this%status%clear()
      nc = nv
      if (present(ncols)) nc = ncols
      if (.not. device_memory_fits(this%status, "trc_rccsd_inter: tau and the one-particle intermediates (o "//to_string(no)// &
                            ", v "//to_string(nv)//")", &
                            8_int64*(int(no, int64)*no*nv*nc + 2_int64*no*no + 2_int64*nv*nv + int(no, int64)*nv))) return
      this%no = no
      this%nv = nv
      this%own = present(ncols)
      allocate (this%tau(no, no, nv, nc), this%foo(no, no), this%fvv(nv, nv), this%fov(no, nv))
      allocate (this%loo(no, no), this%lvv(nv, nv))
      if (host_zero) then
         this%tau = 0.0_dp
         this%foo = 0.0_dp
         this%fvv = 0.0_dp
         this%fov = 0.0_dp
         this%loo = 0.0_dp
         this%lvv = 0.0_dp
         !$acc enter data copyin(this%tau, this%foo, this%fvv, this%fov, this%loo, this%lvv)
      else
         !$acc enter data create(this%tau, this%foo, this%fvv, this%fov, this%loo, this%lvv)
         call kernel_zero(int(no, int64)*no*nv*nc, this%tau)
         call kernel_zero(int(no, int64)*no, this%foo)
         call kernel_zero(int(nv, int64)*nv, this%fvv)
         call kernel_zero(int(no, int64)*nv, this%fov)
         call kernel_zero(int(no, int64)*no, this%loo)
         call kernel_zero(int(nv, int64)*nv, this%lvv)
      end if
   end subroutine inter_make

   subroutine inter_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_inter_t), intent(inout) :: this

      if (allocated(this%tau)) then
         !$acc exit data delete(this%tau)
         deallocate (this%tau)
      end if
      if (allocated(this%foo)) then
         !$acc exit data delete(this%foo)
         deallocate (this%foo)
      end if
      if (allocated(this%fvv)) then
         !$acc exit data delete(this%fvv)
         deallocate (this%fvv)
      end if
      if (allocated(this%fov)) then
         !$acc exit data delete(this%fov)
         deallocate (this%fov)
      end if
      if (allocated(this%loo)) then
         !$acc exit data delete(this%loo)
         deallocate (this%loo)
      end if
      if (allocated(this%lvv)) then
         !$acc exit data delete(this%lvv)
         deallocate (this%lvv)
      end if
      this%no = 0
      this%nv = 0
      this%own = .false.
   end subroutine inter_release

   subroutine inter_pull(this)
      !! Device copy to host
      class(trc_rccsd_inter_t), intent(inout) :: this

      if (.not. allocated(this%tau)) return
      !$acc update self(this%tau, this%foo, this%fvv, this%fov, this%loo, this%lvv)
   end subroutine inter_pull

   subroutine scratch_init(this, ints, tau_only, slab, lean, pack1_slab, own_lam, lq_lent)
      !! Allocates the work arrays for these integrals and builds L(k,c,l,d). Refusals go to `status`. With `tau_only`
      !! nothing is allocated, only the sizes and the stamp: for a rank that builds tau (`rccsd_inter_build_tau`) and
      !! nothing else, which would otherwise hold lov, pack1 and lq (3 o^2 v^2) and the o v naux packs it never reads.
      !! With `slab` lov and lq hold only those virtuals d (o^2 v ncol each), and Foo, Fvv, Fov and the energy are the
      !! partial sums over them. With `lean` too, the scratch is a follower's: lov, lq, pack1 (o^2 v ncol), n1p (the T1
      !! term's Y) and the energy partials, nothing the first rank's Loo, Lvv and T2 terms read. With `lq_lent` too (a
      !! follower of trc_rccsd_update) pack1, lq and n1p are NOT allocated: they are dead between the iterations' partial
      !! sums, so the caller lends them buffers that are idle then (lq refilled by `rccsd_inter_pack_lq`), and only lov
      !! and the energy partials stay.
      !! With `pack1_slab` (not lean) pack1 holds o^2 v ncol doubles, as a follower's does, instead of o^2 v^2: the first
      !! rank of the slab form of the update never needs more (trc_rccsd_update, SLAB ROUTE).
      !! With `lq_lent` and not `lean` `lq` (o^2 v ncol) is neither allocated nor counted in the memory check: the caller lends a
      !! mapped buffer of its own as `lq` around `rccsd_inter_one_particle` and refills it with
      !! `rccsd_inter_pack_lq` first (`lq` is read by Fvv alone and is a pack of `lov`), so the peak of `init` does not
      !! hold it.
      class(trc_rccsd_scratch_t), intent(inout) :: this
      type(trc_rccsd_ints_t), intent(in) :: ints
      logical, intent(in), optional :: tau_only
      type(trc_rccsd_dslab_t), intent(in), optional :: slab
      logical, intent(in), optional :: lean
      logical, intent(in), optional :: pack1_slab
      logical, intent(in), optional :: own_lam
      !! `lam` holds the slab's own columns c only (o^3 ncol; the slab route), read through `rccsd_ints_ooov_cols`; Loo is then
      !! the sum of the ranks' partials. Default: every virtual
      logical, intent(in), optional :: lq_lent
      !! the buffers the caller lends are not allocated (see above: `lq`, and with `lean` also `pack1` and `n1p`)

      integer :: no, nv, naux, ncol, ncl, lf1, lc1, lf2, lnc
      logical :: small, lent, p1slab, own_lq
      integer :: f1, c1, f2, nvc

      own_lq = .true.
      if (present(lq_lent)) own_lq = .not. lq_lent
      call this%release()
      call this%status%clear()
      if (.not. allocated(ints%ovov) .or. .not. allocated(ints%ooov) .or. .not. allocated(ints%b_ov) .or. &
          .not. ints%has_vv()) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the integral blocks are not built")
         return
      end if
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      this%slab = rccsd_layout_dslab_full(nv)
      if (present(slab)) this%slab = slab
      this%lean = .false.
      if (present(lean)) this%lean = lean
      lent = .false.
      if (present(lq_lent)) lent = lq_lent .and. this%lean
      p1slab = .false.
      if (present(pack1_slab)) p1slab = pack1_slab
      ncol = this%slab%ncol
      this%lam_own = .false.
      if (present(own_lam)) this%lam_own = own_lam
      ncl = merge(ncol, nv, this%lam_own)
      if (present(tau_only)) then
         if (tau_only) then
            this%no = no
            this%nv = nv
            this%stamp = ints%stamp
            return
         end if
      end if
      if (this%slab%count1 < 0 .or. this%slab%count2 < 0 .or. this%slab%ncol /= this%slab%count1 + this%slab%count2 .or. &
          this%slab%ncol > nv) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the slab of virtuals is not a part of 1 .. nv")
         return
      end if
      ! the kernels index o^2 v^2 (o^2 v ncol), o^3 v and o v naux arrays with default integers
      small = this%lean
      if (merge(int(no, int64)*no*nv*ncol, int(no, int64)*no*nv*nv, small .or. p1slab) > int(huge(0_int32), int64) .or. &
          int(no, int64)*no*no*nv > int(huge(0_int32), int64) .or. &
          int(no, int64)*nv*naux > int(huge(0_int32), int64)) then
         call this%status%set(ERROR_VALIDATION, "trc_rccsd_inter: an o^2 v^2, o^3 v or o v naux array has more than "// &
                              "2^31-1 elements (default-integer kernel index)")
         return
      end if
      ! the arrays `enter data create` maps below: lov, lq (o^2 v ncol, unless lent), pack1 (o^2 v^2, or o^2 v ncol when
      ! lean), lam (o^3 v), two o v partials, three o v naux and u (naux); lean has no lam, n1, bovp, u
      if (small) then
         if (.not. device_memory_fits(this%status, "trc_rccsd_inter: the follower's work arrays (o "//to_string(no)// &
                                      ", v "//to_string(nv)//", naux "//to_string(naux)//", "//to_string(ncol)//" columns)", &
                                      8_int64*(merge(1_int64, 3_int64, lent)*no*no*nv*ncol + &
                                               2_int64*no*nv + &
                                               merge(0_int64, int(no, int64)*nv*naux, lent)))) return
      else
         if (.not. device_memory_fits(this%status, "trc_rccsd_inter: the intermediates' work arrays (o "//to_string(no)// &
                                      ", v "//to_string(nv)//", naux "//to_string(naux)//")", &
                                      8_int64*(int(no, int64)*no*nv*(merge(2_int64, 1_int64, own_lq)*ncol + &
                                                                     merge(int(ncol, int64), int(nv, int64), p1slab)) + &
                                               int(no, int64)*no*no*ncl + &
                                               2_int64*no*nv + merge(0_int64, 3_int64*no*nv*naux, this%lam_own) + naux))) return
      end if
      this%no = no
      this%nv = nv
      this%stamp = ints%stamp
      allocate (this%lov(no, nv, no, ncol))
      allocate (this%part_s(no*nv), this%part_d(no*nv))
      !$acc enter data create(this%lov, this%part_s, this%part_d)
      call rccsd_ints_cols(ints, this%slab, f1, c1, f2, nvc)
      call kernel_lov(no, nv, ncol, f1, c1, f2, nvc, ints%ovov, this%lov)
      if (lent) return
      allocate (this%pack1(merge(no*no*nv*ncol, no*no*nv*nv, small .or. p1slab)))
      !$acc enter data create(this%pack1)
      if (own_lq) then
         allocate (this%lq(no*no*ncol*nv))
         !$acc enter data create(this%lq)
         call kernel_pack_lq(no, nv, ncol, this%lov, this%lq)
      end if
      if (small) then
         allocate (this%n1p(no*nv*naux))
         !$acc enter data create(this%n1p)
         return
      end if
      allocate (this%lam(no*no*no*ncl))
      !$acc enter data create(this%lam)
      call lam_columns(ints, this, lf1, lc1, lf2, lnc)
      call kernel_pack_lam(no, ncl, lf1, lc1, lf2, lnc, ints%ooov, this%lam)
      if (this%lam_own) then
         ! the slab route: n1 and n1p are made by the update at the sizes its terms need (o ncol naux and the work arrays of the
         ! ring rows, `alloc_front`), and bovp is not held at all (Lvv packs b_ov in chunks, `rccsd_inter_lvv_part`)
         allocate (this%u(naux))
         !$acc enter data create(this%u)
         return
      end if
      allocate (this%n1(no*nv*naux), this%n1p(no*nv*naux), this%bovp(no*nv*naux), this%u(naux))
      !$acc enter data create(this%n1, this%n1p, this%bovp, this%u)
      call kernel_pack_kpa(no, nv, naux, ints%b_ov, this%bovp)
   end subroutine scratch_init

   subroutine scratch_alloc_front(this, which, n, stat)
      !! Allocates and maps, under the names `scratch_release` unmaps them by, one of the arrays a `borrowed` scratch left out:
      !! which = 1 pack1, 2 lq (filled from lov), 3 n1p; and, for the slab form (trc_rccsd_update, SLABS), 4 lam, 5 n1,
      !! 7 u (not filled: the caller fills lam); n doubles. For a follower of trc_rccsd_update that has
      !! no idle array to lend that size. With `stat` a failed allocation of 3 to 7 is reported there (0 when it worked, and the
      !! array stays unallocated) instead of aborting: the slab setup turns it into a refusal. Cases 1 and 2 still abort on a failed
      !! allocation.
      class(trc_rccsd_scratch_t), intent(inout) :: this
      integer, intent(in) :: which
      integer(int64), intent(in) :: n
      integer, intent(out), optional :: stat

      integer :: st

      st = 0

      select case (which)
      case (1)
         allocate (this%pack1(n))
         !$acc enter data create(this%pack1)
      case (2)
         allocate (this%lq(n))
         !$acc enter data create(this%lq)
         call kernel_pack_lq(this%no, this%nv, this%slab%ncol, this%lov, this%lq)
      case (3)
         allocate (this%n1p(n), stat=st)
         if (st == 0) then
            !$acc enter data create(this%n1p)
         end if
      case (4)
         allocate (this%lam(n), stat=st)
         if (st == 0) then
            !$acc enter data create(this%lam)
         end if
      case (5)
         allocate (this%n1(n), stat=st)
         if (st == 0) then
            !$acc enter data create(this%n1)
         end if
      case (7)
         allocate (this%u(n), stat=st)
         if (st == 0) then
            !$acc enter data create(this%u)
         end if
      case default
         error stop "trc_rccsd_inter: alloc_front: no such array"
      end select
      if (present(stat)) then
         stat = st
      else if (st /= 0) then
         error stop "trc_rccsd_inter: alloc_front: out of host memory"
      end if
   end subroutine scratch_alloc_front

   subroutine rccsd_inter_drop_lq(scr)
      !! Frees `scr%lq` (host and device), o^2 v^2, which only `rccsd_inter_one_particle` reads. A caller that has
      !! built its one-particle intermediates for good and keeps `scr` for the rest (the Lambda solver) gives the
      !! memory back; a later `rccsd_inter_one_particle` with this `scr` is refused until it is initialised again.
      type(trc_rccsd_scratch_t), intent(inout) :: scr

      if (allocated(scr%lq)) then
         !$acc exit data delete(scr%lq)
         deallocate (scr%lq)
      end if
   end subroutine rccsd_inter_drop_lq

   subroutine scratch_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_scratch_t), intent(inout) :: this

      if (allocated(this%lov)) then
         !$acc exit data delete(this%lov)
         deallocate (this%lov)
      end if
      if (allocated(this%pack1)) then
         !$acc exit data delete(this%pack1)
         deallocate (this%pack1)
      end if
      if (allocated(this%lq)) then
         !$acc exit data delete(this%lq)
         deallocate (this%lq)
      end if
      if (allocated(this%lam)) then
         !$acc exit data delete(this%lam)
         deallocate (this%lam)
      end if
      if (allocated(this%part_s)) then
         !$acc exit data delete(this%part_s)
         deallocate (this%part_s)
      end if
      if (allocated(this%part_d)) then
         !$acc exit data delete(this%part_d)
         deallocate (this%part_d)
      end if
      if (allocated(this%n1)) then
         !$acc exit data delete(this%n1)
         deallocate (this%n1)
      end if
      if (allocated(this%n1p)) then
         !$acc exit data delete(this%n1p)
         deallocate (this%n1p)
      end if
      if (allocated(this%bovp)) then
         !$acc exit data delete(this%bovp)
         deallocate (this%bovp)
      end if
      if (allocated(this%u)) then
         !$acc exit data delete(this%u)
         deallocate (this%u)
      end if
      this%no = 0
      this%nv = 0
      this%stamp = 0
      this%lean = .false.
      this%lam_own = .false.
      this%slab = rccsd_layout_dslab_full(0)
   end subroutine scratch_release

   subroutine rccsd_inter_pack_lam(ints, scr)
      !! Refills `scr%lam` (o^3 v) from the integrals, as `init` built it: for a follower of the slab form, whose lam is lent
      !! an idle array around the slab terms (trc_rccsd_update). Needs the integrals `init` was given.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_scratch_t), intent(inout) :: scr

      integer :: lf1, lc1, lf2, lnc

      if (.not. allocated(scr%lam) .or. .not. allocated(ints%ooov)) return
      call lam_columns(ints, scr, lf1, lc1, lf2, lnc)
      call kernel_pack_lam(scr%no, merge(scr%slab%ncol, scr%nv, scr%lam_own), lf1, lc1, lf2, lnc, ints%ooov, scr%lam)
   end subroutine rccsd_inter_pack_lam

   subroutine lam_columns(ints, scr, f1, c1, f2, nvc)
      !! How `kernel_pack_lam` indexes ooov's last index for the columns `scr%lam` holds: the slab's own (`lam_own`, read through
      !! `rccsd_ints_ooov_cols`) or every virtual
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_scratch_t), intent(in) :: scr
      integer, intent(out) :: f1, c1, f2, nvc

      if (scr%lam_own) then
         call rccsd_ints_ooov_cols(ints, scr%slab, f1, c1, f2, nvc)
      else
         f1 = 1
         c1 = ints%nv
         f2 = ints%nv + 1
         nvc = ints%nv
      end if
   end subroutine lam_columns

   subroutine rccsd_inter_pack_lq(scr)
      !! lq(k,l,d,c) = lov(k,c,l,d) again, on the device, into whatever `scr%lq` holds now (o^2 v^2, mapped)
      type(trc_rccsd_scratch_t), intent(inout) :: scr

      call kernel_pack_lq(scr%no, scr%nv, scr%slab%ncol, scr%lov, scr%lq)
   end subroutine rccsd_inter_pack_lq

   function ready_inter(ints, inter, scr) result(ok)
      !! True when ints, inter and scr are built and agree on (no, nv); else `scr%status` says so
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      logical :: ok

      ok = .false.
      if (.not. allocated(scr%lq) .or. .not. allocated(ints%ovov)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the scratch or the integrals are not initialised")
         return
      end if
      if (.not. allocated(inter%tau) .or. .not. allocated(inter%foo) .or. .not. allocated(inter%fvv)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the intermediates are not initialised")
         return
      end if
      if (inter%no /= ints%no .or. inter%nv /= ints%nv .or. scr%no /= ints%no .or. scr%nv /= ints%nv) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: (no, nv) differ between integrals, "// &
                             "intermediates and scratch")
         return
      end if
      if (scr%stamp /= ints%stamp) then
         call scr%status%set(ERROR_VALIDATION, STALE_MSG)
         return
      end if
      ok = .true.
   end function ready_inter

   function ready_tau(ints, amps, inter, scr) result(ok)
      !! `ready` for `rccsd_inter_build_tau`, which reads none of the scratch's arrays: the sizes and the stamp only,
      !! so a scratch made with `tau_only` passes
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      logical :: ok

      ok = .false.
      if (scr%stamp == 0 .or. .not. allocated(ints%ovov)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the scratch or the integrals are not initialised")
         return
      end if
      if (.not. allocated(amps%t1) .or. .not. allocated(inter%tau)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the amplitudes or the intermediates are not initialised")
         return
      end if
      if (amps%no /= ints%no .or. amps%nv /= ints%nv .or. inter%no /= ints%no .or. inter%nv /= ints%nv .or. &
          scr%no /= ints%no .or. scr%nv /= ints%nv) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: (no, nv) differ between integrals, amplitudes, "// &
                             "intermediates and scratch")
         return
      end if
      if (scr%stamp /= ints%stamp) then
         call scr%status%set(ERROR_VALIDATION, STALE_MSG)
         return
      end if
      ! the size: o^2 v ncol of the scratch's slab for an own tau, o^2 v^2 for a whole one
      if (size(inter%tau, kind=int64) /= int(ints%no, int64)*ints%no*ints%nv*merge(scr%slab%ncol, ints%nv, inter%own)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: tau does not have the size (no, nv) and the slab say")
         return
      end if
      ok = .true.
   end function ready_tau

   function ready(ints, amps, inter, scr) result(ok)
      !! True when the four agree on (no, nv) and are built; else `scr%status` says which not
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(in) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      logical :: ok

      ok = .false.
      ! (lq is Fvv's alone, and the first rank lends it a buffer only around the partial sums: not required here)
      if (.not. allocated(scr%lov) .or. .not. allocated(scr%lam) .or. &
          .not. allocated(scr%n1) .or. .not. allocated(ints%ovov)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the scratch or the integrals are not initialised")
         return
      end if
      if (.not. allocated(amps%t1) .or. .not. allocated(inter%tau)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the amplitudes or the intermediates are not initialised")
         return
      end if
      if (amps%no /= ints%no .or. amps%nv /= ints%nv .or. inter%no /= ints%no .or. inter%nv /= ints%nv .or. &
          scr%no /= ints%no .or. scr%nv /= ints%nv) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: (no, nv) differ between integrals, amplitudes, "// &
                             "intermediates and scratch")
         return
      end if
      if (scr%stamp /= ints%stamp) then
         call scr%status%set(ERROR_VALIDATION, STALE_MSG)
         return
      end if
      ! at least: a follower of the slab form lends N1 an idle array of its ladder scratch, which is larger
      if (size(scr%n1, kind=int64) < int(ints%no, int64)*ints%nv*ints%naux) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the scratch was sized for another auxiliary count")
         return
      end if
      ok = .true.
   end function ready

   subroutine rccsd_inter_build_tau(ints, amps, inter, scr)
      !! ---------------------------------------------------------------------
      !! the intermediates
      !! ---------------------------------------------------------------------
      !! tau(i,j,a,b) = t2(i,j,a,b) + t1(i,a) t1(j,b)       einsum 'ia,jb->ijab' + t2. With `inter%own` the columns b of the
      !! scratch's slab alone, into tau(i,j,a,bl)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr

      call scr%status%clear()
      if (.not. ready_tau(ints, amps, inter, scr)) return
      if (inter%own) then
         associate (s => scr%slab)
            if (s%ncol > 0) then
               ! the own columns when the slab route holds them (`t2own`); a whole t2 is read at the slab's global columns
               if (allocated(amps%t2own)) then
                  call kernel_tau_own(ints%no, ints%nv, s%ncol, s%first1, s%count1, s%first2, .true., &
                                      size(amps%t2own, 4), amps%t1, amps%t2own, inter%tau)
               else
                  call kernel_tau_own(ints%no, ints%nv, s%ncol, s%first1, s%count1, s%first2, .false., &
                                      size(amps%t2, 4), amps%t1, amps%t2, inter%tau)
               end if
            end if
         end associate
      else
         call kernel_tau(ints%no, ints%nv, amps%t1, amps%t2, inter%tau)
      end if
   end subroutine rccsd_inter_build_tau

   subroutine rccsd_inter_foo(ints, inter, scr, la)
      !! Foo(k,i) = sum_lcd [2 (kc|ld) - (kd|lc)] tau(i,l,c,d)
      !!
      !! pyscf cc_Foo: 2 einsum('kcld,ilcd->ki', ovov, t2) - einsum('kdlc,ilcd->ki', ovov, t2)
      !! + the same two with t1 t1, i.e. with tau, and without its `+ foo` (module header).
      !! One GEMM, K = nv o nv: L viewed as (k; c l d) against tau packed to (i; c l d).
      !! Needs `rccsd_inter_build_tau`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la

      call scr%status%clear()
      if (.not. ready_inter(ints, inter, scr)) return
      call foo_run(ints%no, ints%nv, scr, inter, la)
   end subroutine rccsd_inter_foo

   subroutine foo_run(no, nv, scr, inter, la)
      !! `rccsd_inter_foo` after its checks: the sum over the scratch's slab of d (all of them unless it was cut)
      integer, intent(in) :: no, nv
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_linalg_t), intent(in) :: la

      associate (s => scr%slab)
         if (s%ncol == 0) then
            call kernel_zero(int(no, int64)*no, inter%foo)
            return
         end if
         call kernel_pack_taup(no, nv, s%ncol, s%first1, s%count1, s%first2, inter%own, size(inter%tau, 4), inter%tau, &
                               scr%pack1)
         call la%gemm("N", "T", no, no, nv*no*s%ncol, 1.0_dp, scr%lov, no, scr%pack1, no, 0.0_dp, inter%foo, no)
      end associate
   end subroutine foo_run

   subroutine rccsd_inter_fvv(ints, inter, scr, la)
      !! Fvv(a,c) = - sum_kld [2 (kc|ld) - (kd|lc)] tau(k,l,a,d)
      !!
      !! pyscf cc_Fvv: -2 einsum('kcld,klad->ac', ovov, t2) + einsum('kdlc,klad->ac', ovov, t2)
      !! and the t1 t1 pair, without its `+ fvv`. One GEMM, K = o o v: tau packed to
      !! (k l d; a) against L packed to (k l d; c). Needs `rccsd_inter_build_tau`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la

      call scr%status%clear()
      if (.not. ready_inter(ints, inter, scr)) return
      call fvv_run(ints%no, ints%nv, scr, inter, la)
   end subroutine rccsd_inter_fvv

   subroutine fvv_run(no, nv, scr, inter, la)
      !! `rccsd_inter_fvv` after its checks: the sum over the scratch's slab of d
      integer, intent(in) :: no, nv
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_linalg_t), intent(in) :: la

      associate (s => scr%slab)
         if (s%ncol == 0) then
            call kernel_zero(int(nv, int64)*nv, inter%fvv)
            return
         end if
         call kernel_pack_taur(no, nv, s%ncol, s%first1, s%count1, s%first2, inter%own, size(inter%tau, 4), inter%tau, &
                               scr%pack1)
         call la%gemm("T", "N", nv, nv, no*no*s%ncol, -1.0_dp, scr%pack1, no*no*s%ncol, scr%lq, no*no*s%ncol, 0.0_dp, &
                      inter%fvv, nv)
      end associate
   end subroutine fvv_run

   subroutine rccsd_inter_fov(ints, amps, inter, scr, la)
      !! Fov(k,c) = sum_ld [2 (kc|ld) - (kd|lc)] t1(l,d)
      !!
      !! pyscf cc_Fov: 2 einsum('kcld,ld->kc', ovov, t1) - einsum('kdlc,ld->kc', ovov, t1),
      !! without its `+ fov` (zero for canonical orbitals). L as an (o v) x (o v) matrix times t1.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la

      call scr%status%clear()
      if (.not. ready(ints, amps, inter, scr)) return
      call fov_run(ints%no, ints%nv, amps, scr, inter, la)
   end subroutine rccsd_inter_fov

   subroutine fov_run(no, nv, amps, scr, inter, la)
      !! `rccsd_inter_fov` after its checks: the sum over the scratch's slab of d. t1(l,d) is the vector of the GEMM, so
      !! each RUN of consecutive virtuals of the slab is one call (a whole slab is one, as the unsplit code had)
      integer, intent(in) :: no, nv
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_linalg_t), intent(in) :: la

      integer :: ov, nrun, k
      integer :: vfirst(2), vcount(2), col0(2)

      ov = no*nv
      call scr%slab%merged(nrun, vfirst, vcount, col0)
      if (nrun == 0) then
         call kernel_zero(int(ov, int64), inter%fov)
         return
      end if
      do k = 1, nrun
         ! lov(:, :, :, col0 + 1 ..) is the matrix (k,c; l,d) at the columns l + no (d-1) of the run's virtuals
         call la%gemm("N", "N", ov, 1, no*vcount(k), 1.0_dp, scr%lov(1, 1, 1, col0(k) + 1), ov, amps%t1(1, vfirst(k)), &
                      no*vcount(k), merge(0.0_dp, 1.0_dp, k == 1), inter%fov, ov)
      end do
   end subroutine fov_run

   subroutine rccsd_inter_loo(ints, amps, inter, scr, la)
      !! Loo(k,i) = Foo(k,i) + sum_lc [2 (ki|lc) - (li|kc)] t1(l,c)
      !!
      !! pyscf Loo: Foo + 2 einsum('lcki,lc->ki', ovoo, t1) - einsum('kcli,lc->ki', ovoo, t1),
      !! with ovoo(l,c,k,i) = (lc|ki) = ooov(k,i,l,c) and ovoo(k,c,l,i) = ooov(l,i,k,c); the
      !! `fov t1` term is zero. Combination packed to (k i; l c), one matrix-vector product
      !! added onto a copy of Foo. Needs `rccsd_inter_foo`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv

      call scr%status%clear()
      if (.not. ready(ints, amps, inter, scr)) return
      if (scr%lam_own) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: lam holds the own columns only; Loo is the sum of the "// &
                             "ranks' rccsd_inter_loo_part")
         return
      end if
      no = ints%no
      nv = ints%nv
      call kernel_copy(no*no, inter%foo, inter%loo)
      call la%gemm("N", "N", no*no, 1, no*nv, 1.0_dp, scr%lam, no*no, amps%t1, no*nv, 1.0_dp, inter%loo, no*no)
   end subroutine rccsd_inter_loo

   subroutine rccsd_inter_loo_part(ints, amps, scr, la, part)
      !! This rank's PARTIAL sum of Loo's lam term, over the columns c of the slab `lam` holds (`lam_own`): the host array
      !! part(k,i) = sum_(l,c in slab) lam(k,i,l,c) t1(l,c), one matrix-vector product per run of consecutive virtuals
      !! (2 o^3 ncol flops). Loo = Foo + the sum of the ranks' `part`; no rank reads ooov's other columns. `part` is zero for a
      !! slab without columns. A refusal is in `scr%status`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(out) :: part(ints%no*ints%no)

      real(dp), allocatable :: lp(:)
      integer :: no, nrun, k, o2
      integer :: vfirst(2), vcount(2), col0(2)

      part = 0.0_dp
      call scr%status%clear()
      if (.not. rows_ready_inter(ints, amps, scr)) return
      if (.not. scr%lam_own .or. .not. allocated(scr%lam)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: loo_part: lam is not the own-column form")
         return
      end if
      if (scr%slab%ncol <= 0) return
      no = ints%no
      o2 = no*no
      allocate (lp(o2))
      !$acc enter data create(lp)
      call kernel_zero(int(o2, int64), lp)
      call scr%slab%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         ! lam(:, :, :, col0 + 1 ..) is the matrix (k,i; l,c) at the columns l + no (c-1) of the run's virtuals
         call la%gemm("N", "N", o2, 1, no*vcount(k), 1.0_dp, scr%lam(1 + no*o2*col0(k)), o2, amps%t1(1, vfirst(k)), &
                      no*vcount(k), 1.0_dp, lp, o2)
      end do
      !$acc update self(lp)
      part = lp
      !$acc exit data delete(lp)
      deallocate (lp)
   end subroutine rccsd_inter_loo_part

   subroutine rccsd_inter_lvv(ints, amps, inter, scr, la)
      !! Lvv(a,c) = Fvv(a,c) + sum_kd [2 (kd|ac) - (kc|ad)] t1(k,d), and N1 in `scr%n1`
      !!
      !! pyscf Lvv: Fvv + 2 einsum('kdac,kd->ac', ovvv, t1) - einsum('kcad,kd->ac', ovvv, t1),
      !! the `fov t1` term zero. From the factors, (kd|ac) = sum_P b_ov(kd,P) b_vv(ac,P) (module
      !! header): N1(k,a;P) = sum_d t1(k,d) b_vv(d,a;P) is ONE GEMM, the direct term 2 b_vv u
      !! (u = b_ov^T t1) two matrix-vector products, the exchange term one GEMM over (k,P) of N1
      !! and b_ov, both permuted to (k,P,.). N1 stays in `scr%n1` for the T2 equation of the same
      !! amplitudes (trc_rccsd_update). Needs `rccsd_inter_fvv`.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la

      integer :: no, nv, naux, nov, nv2

      call scr%status%clear()
      if (.not. ready(ints, amps, inter, scr)) return
      if (.not. ints%vv_check("trc_rccsd_inter", scr%status)) return
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      nov = no*nv
      nv2 = nv*nv
      ! N1(k,(a,P)) = sum_d t1(k,d) b_vv(d,(a,P)): b_vv is the matrix (d; (a,P)) with leading dimension nv
      call la%gemm("N", "N", no, nv*naux, nv, 1.0_dp, amps%t1, no, ints%b_vv, nv, 0.0_dp, scr%n1, no)
      call kernel_copy(nv2, inter%fvv, inter%lvv)
      ! + 2 sum_P b_vv(ac,P) u(P)
      call la%gemm("T", "N", naux, 1, nov, 1.0_dp, ints%b_ov, nov, amps%t1, nov, 0.0_dp, scr%u, naux)
      call la%gemm("N", "N", nv2, 1, naux, 2.0_dp, ints%b_vv, nv2, scr%u, naux, 1.0_dp, inter%lvv, nv2)
      ! - sum_(k,P) N1(k,a;P) b_ov(k,c;P), the (k,P) pair made contiguous in both
      call kernel_pack_kpa(no, nv, naux, scr%n1, scr%n1p)
      call la%gemm("T", "N", nv, nv, no*naux, -1.0_dp, scr%n1p, no*naux, scr%bovp, no*naux, 1.0_dp, inter%lvv, nv)
   end subroutine rccsd_inter_lvv

   subroutine rccsd_inter_n1_rows(ints, amps, scr, la, rows)
      !! The slab form's N1 (`scr%n1`, o ncol naux: N1(k,al;P), al the slab's own column) from the slab's raw rows of b_vv
      !! (`rows`, v ncol by naux; `rccsd_ints_keep_rows`): N1(k,a;P) = sum_d t1(k,d) b_vv(d,a;P), one batched GEMM per run of
      !! consecutive virtuals. These are the only columns the slab terms read (`rccsd_slab_integral_terms`); `rccsd_inter_lvv`
      !! of the whole form leaves o v naux. Lvv is not formed here (`rccsd_inter_lvv_part`).
      !! The whole b_vv is not read.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(in) :: rows(ints%nv*scr%slab%ncol, ints%naux)

      type(trc_gemm_batch_t) :: shape
      integer :: no, nv, naux, nrun, k, ncol
      integer :: vfirst(2), vcount(2), col0(2)

      call scr%status%clear()
      if (.not. rows_ready_inter(ints, amps, scr)) return
      if (.not. allocated(scr%n1)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: n1 rows: n1 is not allocated")
         return
      end if
      ncol = scr%slab%ncol
      if (size(scr%n1, kind=int64) < int(ints%no, int64)*max(ncol, 1)*ints%naux) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the scratch was sized for another auxiliary count")
         return
      end if
      if (ncol <= 0) return
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      call scr%slab%merged(nrun, vfirst, vcount, col0)
      do k = 1, nrun
         shape = trc_gemm_batch(no, vcount(k), nv, naux, lda=no, ldb=nv, ldc=no, &
                                sa=0_int64, sb=int(nv, int64)*ncol, sc=int(no, int64)*ncol, transa="N", transb="N")
         call la%gemm_batched(shape, amps%t1, rows(1 + nv*col0(k), 1), scr%n1(1 + no*col0(k)))
      end do
   end subroutine rccsd_inter_n1_rows

   function rows_ready_inter(ints, amps, scr) result(ok)
      !! `ready` for the routines that read the slab's rows of b_vv: the amplitudes' t1 and the sizes and the stamp, none of
      !! the arrays the whole-b_vv forms need
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      logical :: ok

      ok = .false.
      if (scr%stamp == 0 .or. .not. allocated(ints%b_ov) .or. .not. allocated(amps%t1)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: rows: the scratch, the integrals or the amplitudes are not "// &
                             "initialised")
         return
      end if
      if (amps%no /= ints%no .or. amps%nv /= ints%nv .or. scr%no /= ints%no .or. scr%nv /= ints%nv) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: (no, nv) differ between integrals, amplitudes and scratch")
         return
      end if
      if (scr%stamp /= ints%stamp) then
         call scr%status%set(ERROR_VALIDATION, STALE_MSG)
         return
      end if
      ok = .true.
   end function rows_ready_inter

   subroutine rccsd_inter_lvv_part(ints, amps, scr, la, rows, part, chunk)
      !! This rank's PARTIAL sum of the b_vv terms of Lvv, from the slab's raw rows of b_vv (`rows`, v ncol by naux) alone, into
      !! the host array `part(v, v)` (the whole b_vv is not read). Lvv(a,c) = Fvv(a,c) + sum_ranks part(a,c): the ranks add the
      !! partials (trc_rccsd_update, `front_inter`), the first rank adds Fvv. With c a virtual of the slab's column c',
      !!   part(a,c)  = 2 sum_P b_vv(a,c;P) u(P),   u = b_ov^T t1          (the direct term, for the columns c of the slab)
      !!   part(a,c) += - sum_(k,P) N1(k,a;P) b_ov(k,c;P)                  (the exchange term, for the rows a of the slab)
      !! so each (a,c) is formed by exactly one rank in each term. N1 for the slab's a is made here directly in the
      !! (k,P,a) order the GEMM wants, and b_ov permuted to (k,P,c): both, u and the partial are transients of this call
      !! (o ncol naux + o naux cw + naux + v^2 doubles, cw the columns c of a chunk of b_ov, `lvv_chunk`),
      !! mapped and unmapped inside it on every path. A refusal (the sizes, no
      !! room on the device) is in `scr%status` and `part` is zero. A slab without columns gives zeros.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la
      real(dp), intent(in) :: rows(ints%nv*scr%slab%ncol, ints%naux)
      real(dp), intent(out) :: part(ints%nv*ints%nv)
      integer, intent(in), optional :: chunk
      !! the columns c of a chunk of b_ov (default `lvv_chunk`): a test of the loop over chunks at sizes where one holds all

      type(trc_gemm_batch_t) :: shape
      real(dp), allocatable :: n1c(:), bovp(:), u(:), lv(:)
      integer :: no, nv, naux, nov, nv2, nrun, k, ncol, stat, cw, c0, nc
      integer :: vfirst(2), vcount(2), col0(2)

      part = 0.0_dp
      call scr%status%clear()
      if (.not. rows_ready_inter(ints, amps, scr)) return
      ncol = scr%slab%ncol
      if (ncol <= 0) return
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      nov = no*nv
      nv2 = nv*nv
      if (int(no, int64)*nv*naux > int(huge(0_int32), int64)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: an o v naux array has more than 2^31-1 elements")
         return
      end if
      cw = lvv_chunk(no, nv, naux, ncol)
      if (present(chunk)) cw = max(1, min(chunk, nv))
      if (.not. device_memory_fits(scr%status, "trc_rccsd_inter: the transients of the slab's Lvv terms (o "//to_string(no)// &
                                   ", v "//to_string(nv)//", naux "//to_string(naux)//", "//to_string(ncol)//" columns)", &
                                   8_int64*(int(no, int64)*naux*ncol + int(no, int64)*naux*cw + naux + int(nv2, int64)))) return
      allocate (n1c(no*naux*ncol), stat=stat)
      if (stat == 0) allocate (bovp(no*naux*cw), stat=stat)
      if (stat == 0) allocate (u(naux), stat=stat)
      if (stat == 0) allocate (lv(nv2), stat=stat)
      if (stat /= 0) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: the transients of the slab's Lvv terms could not be allocated")
         return
      end if
      !$acc enter data create(n1c, bovp, u, lv)
      call scr%slab%merged(nrun, vfirst, vcount, col0)
      call kernel_zero(int(nv2, int64), lv)
      ! N1(k,P,a') = sum_d t1(k,d) b_vv(d,a';P) over the slab's a', P batched: the output is already (k,P,a')
      do k = 1, nrun
         shape = trc_gemm_batch(no, vcount(k), nv, naux, lda=no, ldb=nv, ldc=no*naux, &
                                sa=0_int64, sb=int(nv, int64)*ncol, sc=int(no, int64), transa="N", transb="N")
         call la%gemm_batched(shape, amps%t1, rows(1 + nv*col0(k), 1), n1c(1 + no*naux*col0(k)))
      end do
      ! direct: the columns c of the slab, contiguous in part
      call la%gemm("T", "N", naux, 1, nov, 1.0_dp, ints%b_ov, nov, amps%t1, nov, 0.0_dp, u, naux)
      do k = 1, nrun
         call la%gemm("N", "N", nv*vcount(k), 1, naux, 2.0_dp, rows(1 + nv*col0(k), 1), nv*ncol, u, naux, 1.0_dp, &
                      lv(1 + nv*(vfirst(k) - 1)), nv*vcount(k))
      end do
      ! exchange: the rows a of the slab, against b_ov permuted to (k,P,c) for a chunk of `cw` columns c at a time
      do c0 = 1, nv, cw
         nc = min(cw, nv - c0 + 1)
         call kernel_pack_kpa_cols(no, nv, naux, c0, nc, ints%b_ov, bovp)
         do k = 1, nrun
            call la%gemm("T", "N", vcount(k), nc, no*naux, -1.0_dp, n1c(1 + no*naux*col0(k)), no*naux, bovp, no*naux, 1.0_dp, &
                         lv(vfirst(k) + nv*(c0 - 1)), nv)
         end do
      end do
      !$acc update self(lv)
      part = lv
      !$acc exit data delete(n1c, bovp, u, lv)
      deallocate (n1c, bovp, u, lv)
   end subroutine rccsd_inter_lvv_part

   pure function lvv_chunk(no, nv, naux, ncol) result(cw)
      !! The columns c of b_ov permuted to (k,P,c) the exchange term of `rccsd_inter_lvv_part` holds at a time: the slab's own
      !! number, or 64 where it has fewer (a GEMM of fewer columns than that is bound by reading N1 again), at most v. The
      !! chunk is o naux cw doubles, about the size of the o ncol naux N1 transient beside it, where the whole b_ov permuted
      !! was o v naux
      integer, intent(in) :: no, nv, naux, ncol
      integer :: cw

      cw = max(1, min(nv, max(ncol, 64)))
   end function lvv_chunk

   pure function rccsd_inter_flops(no, nv, naux) result(flops)
      !! Flops of one `rccsd_inter_one_particle`, 2 m n k of each of its GEMMs (the packs and tau are kernels, not counted):
      !!   Foo  (o, o, v o v)      2 o^3 v^2         Fvv  (v, v, o o v)      2 o^2 v^3
      !!   Fov  (o v, 1, o v)      2 o^2 v^2         Loo  (o o, 1, o v)      2 o^3 v
      !!   N1   (o, v naux, v)     2 o v^2 naux      Lvv  u (naux, 1, o v)   2 o v naux
      !!   Lvv  direct (v^2, 1, naux) 2 v^2 naux     Lvv  exchange (v, v, o naux)  2 o v^2 naux
      integer, intent(in) :: no, nv, naux
      integer(int64) :: flops

      flops = rccsd_steps_gemm_flops(no, no, nv*no*nv) + rccsd_steps_gemm_flops(nv, nv, no*no*nv) + &
              rccsd_steps_gemm_flops(no*nv, 1, no*nv) + rccsd_steps_gemm_flops(no*no, 1, no*nv) + &
              rccsd_steps_gemm_flops(no, nv*naux, nv) + rccsd_steps_gemm_flops(naux, 1, no*nv) + &
              rccsd_steps_gemm_flops(nv*nv, 1, naux) + rccsd_steps_gemm_flops(nv, nv, no*naux)
   end function rccsd_inter_flops

   pure function rccsd_inter_part_flops(no, nv, ncol) result(flops)
      !! Flops of the partial Foo, Fvv, Fov over `ncol` virtuals d (`rccsd_inter_part`): the three GEMMs of
      !! `rccsd_inter_flops` with their K cut to the columns, 2 m n k each:
      !!   Foo (o, o, v o ncol)   Fvv (v, v, o o ncol)   Fov (o v, 1, o ncol)
      integer, intent(in) :: no, nv, ncol
      integer(int64) :: flops

      flops = 0_int64
      if (ncol <= 0) return
      flops = rccsd_steps_gemm_flops(no, no, nv*no*ncol) + rccsd_steps_gemm_flops(nv, nv, no*no*ncol) + &
              rccsd_steps_gemm_flops(no*nv, 1, no*ncol)
   end function rccsd_inter_part_flops

   subroutine rccsd_inter_part(ints, amps, inter, scr, la)
      !! Foo, Fvv and Fov summed over the scratch's slab of virtuals d ALONE, for tau already built (`rccsd_inter_build_tau`).
      !! Over the ranks the sums of every rank's slab are the whole intermediates: the caller adds them (an allreduce).
      !! The three GEMMs are the ones of `rccsd_inter_foo`, `_fvv` and `_fov`, on the slab's columns; a scratch made
      !! `lean` is enough (these read lov, lq, pack1, tau and t1 only). An empty slab gives zeros.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la

      call scr%status%clear()
      if (.not. ready_inter(ints, inter, scr)) return
      if (.not. allocated(amps%t1) .or. .not. allocated(inter%fov)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: rccsd_inter_part before the amplitudes and intermediates exist")
         return
      end if
      call foo_run(ints%no, ints%nv, scr, inter, la)
      call fvv_run(ints%no, ints%nv, scr, inter, la)
      call fov_run(ints%no, ints%nv, amps, scr, inter, la)
   end subroutine rccsd_inter_part

   subroutine rccsd_inter_one_particle(ints, amps, inter, scr, la)
      !! tau, Foo, Fvv, Fov, Loo, Lvv for the current amplitudes (`amps` on the device: `push` after a host edit)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_inter_t), intent(inout) :: inter
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      type(trc_linalg_t), intent(in) :: la

      call rccsd_inter_build_tau(ints, amps, inter, scr)
      if (scr%status%has_error()) return
      call rccsd_inter_foo(ints, inter, scr, la)
      if (scr%status%has_error()) return
      call rccsd_inter_fvv(ints, inter, scr, la)
      if (scr%status%has_error()) return
      call rccsd_inter_fov(ints, amps, inter, scr, la)
      if (scr%status%has_error()) return
      call rccsd_inter_loo(ints, amps, inter, scr, la)
      if (scr%status%has_error()) return
      call rccsd_inter_lvv(ints, amps, inter, scr, la)
   end subroutine rccsd_inter_one_particle

   subroutine rccsd_inter_energy(amps, scr, e_singles, e_doubles)
      !! ---------------------------------------------------------------------
      !! the energy and the MP2 guess
      !! ---------------------------------------------------------------------
      !! E = sum_ijab [2 (ia|jb) - (ib|ja)] (t2(i,j,a,b) + t1(i,a) t1(j,b))
      !!
      !! rccsd.energy: 2 einsum('ijab,iajb', tau, ovov) - einsum('ijab,ibja', tau, ovov), its
      !! `2 f_ov t1` term zero. Split as mqc does: `e_doubles` is what t2 alone gives and
      !! `e_singles` the t1 t1 part. One partial per (j,b), added in ascending order on the host. With a scratch cut to a
      !! slab of d (b here) this is the partial energy of the slab: `rccsd_inter_energy_part` and the sum after an
      !! allreduce are what the ranks use.
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      real(dp), intent(out) :: e_singles, e_doubles

      e_singles = 0.0_dp
      e_doubles = 0.0_dp
      call rccsd_inter_energy_part(amps, scr)
      if (scr%status%has_error()) return
      call rccsd_inter_energy_sum(scr, e_singles, e_doubles)
   end subroutine rccsd_inter_energy

   subroutine rccsd_inter_energy_part(amps, scr)
      !! The partials per (j,b) of the scratch's slab of b into the HOST arrays `scr%part_s`, `scr%part_d` (the pairs of
      !! another b are zero). Not summed: over ranks the host arrays are added (allreduce) and `rccsd_inter_energy_sum` sums
      !! them.
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_scratch_t), intent(inout) :: scr

      call scr%status%clear()
      if (.not. allocated(scr%lov) .or. .not. allocated(amps%t1)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: rccsd_inter_energy before the scratch and amplitudes exist")
         return
      end if
      if (amps%no /= scr%no .or. amps%nv /= scr%nv) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: rccsd_inter_energy: amplitudes and scratch differ in (no, nv)")
         return
      end if
      if (allocated(amps%t2own)) then
         ! the slab route: the energy reads the rank's own columns only
         call kernel_energy(scr%no, scr%nv, scr%slab%ncol, scr%slab%first1, scr%slab%count1, scr%slab%first2, .true., &
                            size(amps%t2own, 4), scr%lov, amps%t1, amps%t2own, scr%part_s, scr%part_d)
      else
         call kernel_energy(scr%no, scr%nv, scr%slab%ncol, scr%slab%first1, scr%slab%count1, scr%slab%first2, .false., &
                            size(amps%t2, 4), scr%lov, amps%t1, amps%t2, scr%part_s, scr%part_d)
      end if
      !$acc update self(scr%part_s, scr%part_d)
   end subroutine rccsd_inter_energy_part

   subroutine rccsd_inter_energy_sum(scr, e_singles, e_doubles)
      !! The energy from the partials of the host copies `scr%part_s`, `scr%part_d` (one per (j,b), the pairs whose b the
      !! scratch's slab does not own being zero): added in ascending order of the pair. Over ranks every rank adds the
      !! same array after an allreduce of the disjoint partials (a sum with zeros is exact), so the energy is bitwise
      !! the same on every rank and independent of the rank count up to the amplitudes it is given.
      type(trc_rccsd_scratch_t), intent(in) :: scr
      real(dp), intent(out) :: e_singles, e_doubles

      integer :: p

      e_singles = 0.0_dp
      e_doubles = 0.0_dp
      do p = 1, scr%no*scr%nv
         e_singles = e_singles + scr%part_s(p)
         e_doubles = e_doubles + scr%part_d(p)
      end do
   end subroutine rccsd_inter_energy_sum

   subroutine rccsd_inter_energy_ovov(ints, amps, scr, e_singles, e_doubles)
      !! The energy of the WHOLE (t1, t2), whatever slab the scratch has: L(i,a,j,b) = 2 (ia|jb) - (ib|ja) is formed from
      !! `ints%ovov` item by item (the same two operations that build `lov`), the partials per (j,b) and their sum as
      !! `rccsd_inter_energy`. For the first rank's energy of the start amplitudes, which no other rank shares.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      real(dp), intent(out) :: e_singles, e_doubles

      e_singles = 0.0_dp
      e_doubles = 0.0_dp
      call scr%status%clear()
      if (.not. allocated(scr%part_s) .or. .not. allocated(amps%t1) .or. .not. allocated(ints%ovov)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: rccsd_inter_energy_ovov before the scratch, amplitudes "// &
                             "and integrals exist")
         return
      end if
      if (amps%no /= ints%no .or. amps%nv /= ints%nv .or. scr%no /= ints%no .or. scr%nv /= ints%nv) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: rccsd_inter_energy_ovov: (no, nv) differ")
         return
      end if
      call kernel_energy_ovov(ints%no, ints%nv, ints%ovov, amps%t1, amps%t2, scr%part_s, scr%part_d)
      !$acc update self(scr%part_s, scr%part_d)
      call rccsd_inter_energy_sum(scr, e_singles, e_doubles)
   end subroutine rccsd_inter_energy_ovov

   subroutine rccsd_inter_mp2_guess(ints, amps, scr, e_mp2)
      !! t1 = 0, t2(i,j,a,b) = (ia|jb) / (e_i + e_j - e_a - e_b), and the MP2 energy they give
      !!
      !! The energy is the doubles part of `rccsd_inter_energy` at these amplitudes. Leaves the host
      !! and device copies of `amps` equal.
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(inout) :: amps
      type(trc_rccsd_scratch_t), intent(inout) :: scr
      real(dp), intent(out) :: e_mp2

      real(dp) :: e_singles

      e_mp2 = 0.0_dp
      call scr%status%clear()
      if (.not. allocated(scr%lov) .or. .not. allocated(amps%t1) .or. .not. allocated(ints%ovov)) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: rccsd_inter_mp2_guess before the scratch, amplitudes "// &
                             "and integrals exist")
         return
      end if
      if (amps%no /= ints%no .or. amps%nv /= ints%nv .or. scr%no /= ints%no .or. scr%nv /= ints%nv) then
         call scr%status%set(ERROR_VALIDATION, "trc_rccsd_inter: rccsd_inter_mp2_guess: (no, nv) differ")
         return
      end if
      if (scr%stamp /= ints%stamp) then
         call scr%status%set(ERROR_VALIDATION, STALE_MSG)
         return
      end if
      call kernel_mp2(ints%no, ints%nv, ints%eps_o, ints%eps_v, ints%ovov, amps%t1, amps%t2)
      !$acc update self(amps%t1, amps%t2)
      ! of the whole t2 whatever slab the scratch has (the first rank alone computes the start)
      call rccsd_inter_energy_ovov(ints, amps, scr, e_singles, e_mp2)
   end subroutine rccsd_inter_mp2_guess

   subroutine rccsd_inter_mp2_own(ints, amps, sl)
      !! The MP2 start of the slab route: t1 = 0 and, in `amps%t2own`, t2(i,j,a,b) = (ia|jb) / (e_i + e_j - e_a - e_b) for the
      !! columns b of the slab `sl` only (the same expression per element as `rccsd_inter_mp2_guess`, so the columns are its
      !! columns bit for bit). Local; the whole t2 is never formed. Device and host copies of t1 are zero, `t2own` is on the
      !! device (its host copy is not refreshed)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(inout) :: amps
      type(trc_rccsd_dslab_t), intent(in) :: sl

      integer :: f1, c1, f2, nvc

      if (.not. allocated(amps%t2own) .or. .not. allocated(amps%t1) .or. .not. allocated(ints%ovov)) then
         call amps%status%set(ERROR_VALIDATION, "trc_rccsd_inter: rccsd_inter_mp2_own before the own columns, amplitudes "// &
                              "and integrals exist")
         return
      end if
      amps%t1 = 0.0_dp
      !$acc update device(amps%t1)
      if (sl%ncol <= 0) return
      call rccsd_ints_cols(ints, sl, f1, c1, f2, nvc)
      call kernel_mp2_own(ints%no, ints%nv, sl%ncol, sl%first1, sl%count1, sl%first2, ints%own_cols, nvc, ints%eps_o, &
                          ints%eps_v, ints%ovov, amps%t2own)
   end subroutine rccsd_inter_mp2_own

   subroutine kernel_mp2_own(no, nv, ncol, f1, c1, f2, iown, nvc, eps_o, eps_v, ovov, t2)
      !! t2(i,j,a,bl) = ovov(i,a,j,b) / (e_i + e_j - e_a - e_b), b the virtual of the slab's column bl (f1, c1, f2). `iown`:
      !! ovov holds the slab's columns only (its last extent nvc = ncol), so it is read at bl and eps_v at b
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nvc
      logical, intent(in) :: iown
      real(dp), intent(in) :: eps_o(no), eps_v(nv), ovov(no, nv, no, nvc)
      real(dp), intent(out) :: t2(no*no*nv*ncol)
      integer :: t

      do concurrent(t=1:no*no*nv*ncol)
         t2(t) = mp2_own_item(TRC_DC_INDEX(t), no, nv, f1, c1, f2, iown, eps_o, eps_v, ovov)
      end do
   end subroutine kernel_mp2_own

   subroutine kernel_zero(n, x)
      !! x = 0; the count is 64-bit, o^2 v^2 can pass 2^31-1 where only the byte check has looked
      integer(int64), intent(in) :: n
      real(dp), intent(out) :: x(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         x(t) = 0.0_dp
      end do
   end subroutine kernel_zero

   subroutine kernel_lov(no, nv, ncol, f1, c1, f2, nvc, ovov, lov)
      !! ---------------------------------------------------------------------
      !! the kernels. Each takes its arrays as explicit-shape dummies and runs one
      !! `do concurrent` over ONE flattened index, whose body calls an item routine
      !! of this module. No `x%name` appears in any of them.
      !! ---------------------------------------------------------------------
      !! lov(k,c,l,dl) = 2 ovov(k,c,l,d) - ovov(k,d,l,c), d the virtual of the slab's column dl (f1, c1, f2: the slab's
      !! first block's first virtual and width and the second's first virtual; every virtual for c1 = nv). Only ovov's last-index
      !! columns d are read: ovov(k,d,l,c) as ovov(l,c,k,d)
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nvc
      real(dp), intent(in) :: ovov(no, nv, no, nvc)
      real(dp), intent(out) :: lov(no*nv*no*ncol)
      integer :: t

      do concurrent(t=1:no*nv*no*ncol)
         lov(t) = lov_item(TRC_DC_INDEX(t), no, nv, f1, c1, f2, ovov)
      end do
   end subroutine kernel_lov

   subroutine kernel_tau(no, nv, t1, t2, tau)
      !! tau(i,j,a,b) = t2(i,j,a,b) + t1(i,a) t1(j,b)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv)
      real(dp), intent(out) :: tau(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*no*nv*nv)
         tau(t) = tau_item(TRC_DC_INDEX(t), no, nv, t1, t2)
      end do
   end subroutine kernel_tau

   subroutine kernel_tau_own(no, nv, ncol, f1, c1, f2, own, nt, t1, t2, tau)
      !! tau(i,j,a,bl) = t2(i,j,a,b) + t1(i,a) t1(j,b), b the virtual of the slab's column bl; with `own` t2 holds the slab's
      !! columns (t2(i,j,a,bl)), else every column. `nt`: t2's last extent
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nt
      logical, intent(in) :: own
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nt)
      real(dp), intent(out) :: tau(no*no*nv*ncol)
      integer :: t

      do concurrent(t=1:no*no*nv*ncol)
         tau(t) = tau_own_item(TRC_DC_INDEX(t), no, nv, f1, c1, f2, own, t1, t2)
      end do
   end subroutine kernel_tau_own

   subroutine kernel_pack_taup(no, nv, ncol, f1, c1, f2, own, nt, tau, taup)
      !! taup(i,c,l,dl) = tau(i,l,c,d), d the virtual of the slab's column dl (tau(i,l,c,dl) with `own`: the slab's columns alone)
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nt
      logical, intent(in) :: own
      real(dp), intent(in) :: tau(no, no, nv, nt)
      real(dp), intent(out) :: taup(no*nv*no*ncol)
      integer :: t

      do concurrent(t=1:no*nv*no*ncol)
         taup(t) = taup_item(TRC_DC_INDEX(t), no, nv, f1, c1, f2, own, tau)
      end do
   end subroutine kernel_pack_taup

   subroutine kernel_pack_taur(no, nv, ncol, f1, c1, f2, own, nt, tau, taur)
      !! taur(k,l,dl,a) = tau(k,l,a,d), d the virtual of the slab's column dl (tau(k,l,a,dl) with `own`: the slab's columns alone)
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nt
      logical, intent(in) :: own
      real(dp), intent(in) :: tau(no, no, nv, nt)
      real(dp), intent(out) :: taur(no*no*ncol*nv)
      integer :: t

      do concurrent(t=1:no*no*ncol*nv)
         taur(t) = taur_item(TRC_DC_INDEX(t), no, nv, ncol, f1, c1, f2, own, tau)
      end do
   end subroutine kernel_pack_taur

   subroutine kernel_pack_lq(no, nv, ncol, lov, lq)
      !! lq(k,l,dl,c) = lov(k,c,l,dl)
      integer, intent(in) :: no, nv, ncol
      real(dp), intent(in) :: lov(no, nv, no, ncol)
      real(dp), intent(out) :: lq(no*no*ncol*nv)
      integer :: t

      do concurrent(t=1:no*no*ncol*nv)
         lq(t) = lq_item(TRC_DC_INDEX(t), no, nv, ncol, lov)
      end do
   end subroutine kernel_pack_lq

   subroutine kernel_pack_lam(no, ncl, f1, c1, f2, nvc, ooov, lam)
      !! lam(k,i,l,cl) = 2 ooov(k,i,l,c) - ooov(l,i,k,c), c the column of ooov that the local column cl is (f1, c1, f2: the
      !! slab's first block's first column and width and the second's first column; a whole lam is f1 = 1, c1 = v). ooov's
      !! last extent is nvc
      integer, intent(in) :: no, ncl, f1, c1, f2, nvc
      real(dp), intent(in) :: ooov(no, no, no, nvc)
      real(dp), intent(out) :: lam(no*no*no*ncl)
      integer :: t

      do concurrent(t=1:no*no*no*ncl)
         lam(t) = lam_item(TRC_DC_INDEX(t), no, f1, c1, f2, ooov)
      end do
   end subroutine kernel_pack_lam

   subroutine kernel_copy(n, src, dst)
      !! dst = src
      integer, intent(in) :: n
      real(dp), intent(in) :: src(n)
      real(dp), intent(out) :: dst(n)
      integer :: t

      do concurrent(t=1:n)
         dst(t) = src(t)
      end do
   end subroutine kernel_copy

   subroutine kernel_pack_kpa(no, nv, naux, x, y)
      !! y(k,P,a) = x(k,a,P), for an (o v, naux) factor such as b_ov or N1
      integer, intent(in) :: no, nv, naux
      real(dp), intent(in) :: x(no, nv, naux)
      real(dp), intent(out) :: y(no*naux*nv)
      integer :: t

      do concurrent(t=1:no*naux*nv)
         y(t) = kpa_item(TRC_DC_INDEX(t), no, nv, naux, x)
      end do
   end subroutine kernel_pack_kpa

   subroutine kernel_pack_kpa_cols(no, nv, naux, c0, nc, x, y)
      !! y(k,P,c') = x(k,c0 + c' - 1,P) for the nc columns c' of a chunk of an (o v, naux) factor
      integer, intent(in) :: no, nv, naux, c0, nc
      real(dp), intent(in) :: x(no, nv, naux)
      real(dp), intent(out) :: y(no*naux*nc)
      integer :: t

      do concurrent(t=1:no*naux*nc)
         y(t) = kpa_cols_item(TRC_DC_INDEX(t), no, nv, naux, c0, nc, x)
      end do
   end subroutine kernel_pack_kpa_cols

   subroutine kernel_energy(no, nv, ncol, f1, c1, f2, own, nt, lov, t1, t2, part_s, part_d)
      !! one (singles, doubles) partial per (j,b), j fastest; zero for a b the slab does not own. With `own` t2 holds the slab's
      !! columns. `nt`: t2's last extent (ncol with `own`, else nv)
      integer, intent(in) :: no, nv, ncol, f1, c1, f2, nt
      logical, intent(in) :: own
      real(dp), intent(in) :: lov(no, nv, no, ncol), t1(no, nv), t2(no, no, nv, nt)
      real(dp), intent(out) :: part_s(no*nv), part_d(no*nv)
      integer :: t

      do concurrent(t=1:no*nv)
         call energy_item(TRC_DC_INDEX(t), no, nv, ncol, f1, c1, f2, own, lov, t1, t2, part_s(t), part_d(t))
      end do
   end subroutine kernel_energy

   subroutine kernel_energy_ovov(no, nv, ovov, t1, t2, part_s, part_d)
      !! the same partials of every b, with L(i,a,j,b) formed from ovov
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv), t1(no, nv), t2(no, no, nv, nv)
      real(dp), intent(out) :: part_s(no*nv), part_d(no*nv)
      integer :: t

      do concurrent(t=1:no*nv)
         call energy_ovov_item(TRC_DC_INDEX(t), no, nv, ovov, t1, t2, part_s(t), part_d(t))
      end do
   end subroutine kernel_energy_ovov

   subroutine kernel_mp2(no, nv, eps_o, eps_v, ovov, t1, t2)
      !! t1 = 0, t2(i,j,a,b) = ovov(i,a,j,b) / (e_i + e_j - e_a - e_b)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv), ovov(no, nv, no, nv)
      real(dp), intent(out) :: t1(no*nv), t2(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*nv)
         t1(t) = 0.0_dp
      end do
      do concurrent(t=1:no*no*nv*nv)
         t2(t) = mp2_item(TRC_DC_INDEX(t), no, nv, eps_o, eps_v, ovov)
      end do
   end subroutine kernel_mp2

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies, no
      !! arrays of their own. A flat 1-based index t is the position in the
      !! DESTINATION, first index fastest.
      !! A call in a `do concurrent` body passes the loop index through the TRC_DC_INDEX macro:
      !! see inc/trc_dc_index.inc (an ifx miscompilation of the plain variable).
      !! ---------------------------------------------------------------------
      !! t - 1 = (i1-1) + n1 ((i2-1) + n2 ((i3-1) + n3 (i4-1)))
      !$acc routine seq
      integer, intent(in) :: t, n1, n2, n3
      integer, intent(out) :: i1, i2, i3, i4
      integer :: q

      q = t - 1
      i1 = mod(q, n1) + 1
      q = q/n1
      i2 = mod(q, n2) + 1
      q = q/n2
      i3 = mod(q, n3) + 1
      i4 = q/n3 + 1
   end subroutine split4

   pure function slab_virtual(dl, f1, c1, f2) result(d)
      !! The virtual of column dl of a slab: the first block's f1 .. f1 + c1 - 1, then the second's from f2
      !$acc routine seq
      integer, intent(in) :: dl, f1, c1, f2
      integer :: d

      if (dl <= c1) then
         d = f1 + dl - 1
      else
         d = f2 + (dl - c1) - 1
      end if
   end function slab_virtual

   pure function slab_column(d, f1, c1, f2, c2) result(dl)
      !! The column of virtual d in the slab, 0 when it does not hold d
      !$acc routine seq
      integer, intent(in) :: d, f1, c1, f2, c2
      integer :: dl

      dl = 0
      if (d >= f1 .and. d < f1 + c1) then
         dl = d - f1 + 1
      else if (d >= f2 .and. d < f2 + c2) then
         dl = c1 + d - f2 + 1
      end if
   end function slab_column

   pure function lov_item(t, no, nv, f1, c1, f2, ovov) result(v)
      !! L(k,c,l,d) for the slab's column dl, at position t of (no, nv, no, ncol); ovov(k,d,l,c) is read as ovov(l,c,k,d)
      !! ((kd|lc) = (lc|kd)), a column of the last index, the slab's own. Always, the whole scratch too: the ranks' partial
      !! sums and the whole one then read the same elements (the energy's partials are bitwise the whole array)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      real(dp), intent(in) :: ovov(no, nv, no, *)
      real(dp) :: v
      integer :: k, c, l, dl, d

      call split4(t, no, nv, no, k, c, l, dl)
      d = slab_virtual(dl, f1, c1, f2)
      v = 2.0_dp*ovov(k, c, l, d) - ovov(l, c, k, d)
   end function lov_item

   pure function tau_item(t, no, nv, t1, t2) result(v)
      !! tau(i,j,a,b) at position t of (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      v = t2(i, j, a, b) + t1(i, a)*t1(j, b)
   end function tau_item

   pure function tau_own_item(t, no, nv, f1, c1, f2, own, t1, t2) result(v)
      !! tau(i,j,a,bl) at position t of (no, no, nv, ncol): t2(i,j,a,b) + t1(i,a) t1(j,b), b the virtual of the slab's column
      !! bl; `own`: t2 holds the slab's columns, so its column is bl
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      logical, intent(in) :: own
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, *)
      real(dp) :: v
      integer :: i, j, a, bl, b

      call split4(t, no, no, nv, i, j, a, bl)
      b = slab_virtual(bl, f1, c1, f2)
      v = t2(i, j, a, merge(bl, b, own)) + t1(i, a)*t1(j, b)
   end function tau_own_item

   pure function taup_item(t, no, nv, f1, c1, f2, own, tau) result(v)
      !! taup(i,c,l,dl) = tau(i,l,c,d), position t of (no, nv, no, ncol); `own`: tau holds the slab's columns, d is dl
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      logical, intent(in) :: own
      real(dp), intent(in) :: tau(no, no, nv, *)
      real(dp) :: v
      integer :: i, c, l, dl, d

      call split4(t, no, nv, no, i, c, l, dl)
      d = merge(dl, slab_virtual(dl, f1, c1, f2), own)
      v = tau(i, l, c, d)
   end function taup_item

   pure function taur_item(t, no, nv, ncol, f1, c1, f2, own, tau) result(v)
      !! taur(k,l,dl,a) = tau(k,l,a,d), position t of (no, no, ncol, nv); `own`: tau holds the slab's columns, d is dl
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, ncol, f1, c1, f2
      logical, intent(in) :: own
      real(dp), intent(in) :: tau(no, no, nv, *)
      real(dp) :: v
      integer :: k, l, dl, d, a

      call split4(t, no, no, ncol, k, l, dl, a)
      d = merge(dl, slab_virtual(dl, f1, c1, f2), own)
      v = tau(k, l, a, d)
   end function taur_item

   pure function lq_item(t, no, nv, ncol, lov) result(v)
      !! lq(k,l,dl,c) = L(k,c,l,dl), position t of (no, no, ncol, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, ncol
      real(dp), intent(in) :: lov(no, nv, no, ncol)
      real(dp) :: v
      integer :: k, l, d, c

      call split4(t, no, no, ncol, k, l, d, c)
      v = lov(k, c, l, d)
   end function lq_item

   pure function lam_item(t, no, f1, c1, f2, ooov) result(v)
      !! lam(k,i,l,cl) = 2 ooov(k,i,l,c) - ooov(l,i,k,c), position t of (no, no, no, ncl)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, f1, c1, f2
      real(dp), intent(in) :: ooov(no, no, no, *)
      real(dp) :: v
      integer :: k, i, l, cl, c

      call split4(t, no, no, no, k, i, l, cl)
      c = slab_virtual(cl, f1, c1, f2)
      v = 2.0_dp*ooov(k, i, l, c) - ooov(l, i, k, c)
   end function lam_item

   pure function kpa_item(t, no, nv, naux, x) result(v)
      !! x(k,a,P) at position t of (no, naux, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, naux
      real(dp), intent(in) :: x(no, nv, naux)
      real(dp) :: v
      integer :: k, p, a, unused

      call split4(t, no, naux, nv, k, p, a, unused)
      v = x(k, a, p)
   end function kpa_item

   pure function kpa_cols_item(t, no, nv, naux, c0, nc, x) result(v)
      !! x(k,c0 + c' - 1,P) at position t of (no, naux, nc)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, naux, c0, nc
      real(dp), intent(in) :: x(no, nv, naux)
      real(dp) :: v
      integer :: k, p, c, unused

      call split4(t, no, naux, nc, k, p, c, unused)
      v = x(k, c0 + c - 1, p)
   end function kpa_cols_item

   pure subroutine energy_item(t, no, nv, ncol, f1, c1, f2, own, lov, t1, t2, es, ed)
      !! The (singles, doubles) partial of the pair t = j + no (b-1); a outer, i inner. Zero for a b the slab does not
      !! hold (lov holds the slab's columns; so does t2 with `own`)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, ncol, f1, c1, f2
      logical, intent(in) :: own
      real(dp), intent(in) :: lov(no, nv, no, ncol), t1(no, nv), t2(no, no, nv, *)
      real(dp), intent(out) :: es, ed
      integer :: i, j, a, b, bl
      real(dp) :: l

      j = mod(t - 1, no) + 1
      b = (t - 1)/no + 1
      es = 0.0_dp
      ed = 0.0_dp
      bl = slab_column(b, f1, c1, f2, ncol - c1)
      if (bl == 0) return
      do a = 1, nv
         do i = 1, no
            l = lov(i, a, j, bl)
            ed = ed + l*t2(i, j, a, merge(bl, b, own))
            es = es + l*t1(i, a)*t1(j, b)
         end do
      end do
   end subroutine energy_item

   pure subroutine energy_ovov_item(t, no, nv, ovov, t1, t2, es, ed)
      !! `energy_item` of every b, with L(i,a,j,b) = 2 ovov(i,a,j,b) - ovov(i,b,j,a) formed here
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv), t1(no, nv), t2(no, no, nv, nv)
      real(dp), intent(out) :: es, ed
      integer :: i, j, a, b
      real(dp) :: l

      j = mod(t - 1, no) + 1
      b = (t - 1)/no + 1
      es = 0.0_dp
      ed = 0.0_dp
      do a = 1, nv
         do i = 1, no
            l = 2.0_dp*ovov(i, a, j, b) - ovov(i, b, j, a)
            ed = ed + l*t2(i, j, a, b)
            es = es + l*t1(i, a)*t1(j, b)
         end do
      end do
   end subroutine energy_ovov_item

   pure function mp2_item(t, no, nv, eps_o, eps_v, ovov) result(v)
      !! t2(i,j,a,b) at position t of (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv), ovov(no, nv, no, nv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      v = ovov(i, a, j, b)/(eps_o(i) + eps_o(j) - eps_v(a) - eps_v(b))
   end function mp2_item

   pure function mp2_own_item(t, no, nv, f1, c1, f2, iown, eps_o, eps_v, ovov) result(v)
      !! t2(i,j,a,bl) at position t of (no, no, nv, ncol)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv, f1, c1, f2
      logical, intent(in) :: iown
      real(dp), intent(in) :: eps_o(no), eps_v(nv), ovov(no, nv, no, *)
      real(dp) :: v
      integer :: i, j, a, bl, b

      call split4(t, no, no, nv, i, j, a, bl)
      b = slab_virtual(bl, f1, c1, f2)
      v = ovov(i, a, j, merge(bl, b, iown))/(eps_o(i) + eps_o(j) - eps_v(a) - eps_v(b))
   end function mp2_own_item

end module trc_rccsd_inter
