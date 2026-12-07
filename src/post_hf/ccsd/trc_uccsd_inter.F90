!
! The amplitudes, the MP2 starting guess and the energy functional of an open-shell (UHF
! reference) RI-CCSD(T) calculation; the intermediates of the amplitude update are to join them.
!
! LAYOUT, pyscf's (uccsd.py), first index fastest. Lower case alpha, upper case beta:
!
!     t1a(i,a)   t1b(I,A)   t2aa(i,j,a,b)   t2ab(i,J,a,B)   t2bb(I,J,A,B)
!
! held in full: t2aa and t2bb are antisymmetric in (i,j) and in (a,b), t2ab has no symmetry.
!
! ENERGY, pyscf's uccsd.energy for real orbitals:
!
!     E = 1/4 sum t2aa(i,j,a,b) [(ia|jb) - (ib|ja)] + 1/4 (the same for bb) + sum t2ab(i,J,a,B) (ia|JB)
!       + 1/2 sum t1a(i,a) t1a(j,b) [(ia|jb) - (ib|ja)] + 1/2 (the same for bb)
!       + sum t1a(i,a) t1b(J,B) (ia|JB)
!
! without pyscf's sum f_ov t1 terms. CANONICAL UHF ORBITALS are assumed: the Fock matrix of each spin
! is diagonal in its own orbitals, so f_ov is zero up to the SCF's convergence (generate.py's
! gen_uccsd_ints refuses a reference whose |f_ov| exceeds 1e-9, and at the commutator the anchors are
! converged to it is near 1e-11, times t1 below 1e-13 in E), exactly as trc_rccsd_inter assumes for the
! restricted case. A non-canonical reference (ROHF orbitals, a level shift) would need those terms.
!
! RESIDENCY as trc_rccsd_inter: every amplitude exists on the host AND on the device (`enter data` in
! `init`, `exit data` in `release`); `push` sends the host copy, `pull` brings the device one back. A
! kernel gets an array only as an explicit-shape dummy of a `kernel_*` routine.
!
! DETERMINISM. The energy is summed from one partial per (j,b) (per (J,B) for the mixed part) in
! ascending order on the host, so it does not depend on the thread count or on host against device.
#include "inc/trc_dc_index.inc"

module trc_uccsd_inter
   use pic_types, only: dp, int64
   use trc_uccsd_ints, only: trc_uccsd_ints_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_fits
   use pic_strings, only: to_string
   implicit none
   private

   public :: trc_uccsd_amps_t, trc_uccsd_escratch_t, uccsd_inter_energy, uccsd_inter_mp2_guess

   type :: trc_uccsd_amps_t
      !! The amplitudes of both spins on host and device, see the module header
      type(error_t) :: status  !! set by `init` (they do not fit on the device) and by the routines that refuse them
      integer :: noa = 0  !! alpha active occupied orbitals
      integer :: nob = 0  !! beta active occupied orbitals
      integer :: nva = 0  !! alpha virtual orbitals
      integer :: nvb = 0  !! beta virtual orbitals
      real(dp), allocatable :: t1a(:, :)          !! t1a(i,a)
      real(dp), allocatable :: t1b(:, :)          !! t1b(I,A)
      real(dp), allocatable :: t2aa(:, :, :, :)   !! t2aa(i,j,a,b)
      real(dp), allocatable :: t2ab(:, :, :, :)   !! t2ab(i,J,a,B)
      real(dp), allocatable :: t2bb(:, :, :, :)   !! t2bb(I,J,A,B)
   contains
      procedure :: init => amps_init
      procedure :: release => amps_release
      procedure :: push => amps_push
      procedure :: pull => amps_pull
   end type trc_uccsd_amps_t

   type :: trc_uccsd_escratch_t
      !! The partial sums of `uccsd_inter_energy`, one (singles, doubles) pair per (j,b) of each block (6 o v doubles),
      !! host and device, mapped once by `init` so that an iteration's energy maps nothing (trc_uccsd_driver owns one)
      integer :: noa = 0
      integer :: nob = 0
      integer :: nva = 0
      integer :: nvb = 0
      real(dp), allocatable :: ps_a(:), pd_a(:), ps_b(:), pd_b(:), ps_m(:), pd_m(:)
   contains
      procedure :: init => escratch_init
      procedure :: release => escratch_release
   end type trc_uccsd_escratch_t

contains

   subroutine escratch_init(this, noa, nob, nva, nvb)
      !! The partial sums for amplitudes of these sizes, zeroed on the host (each is written on the device before the
      !! `update self` that reads it)
      class(trc_uccsd_escratch_t), intent(inout) :: this
      integer, intent(in) :: noa, nob, nva, nvb

      call this%release()
      this%noa = noa
      this%nob = nob
      this%nva = nva
      this%nvb = nvb
      allocate (this%ps_a(noa*nva), this%pd_a(noa*nva), this%ps_b(nob*nvb), this%pd_b(nob*nvb), this%ps_m(nob*nvb), &
                this%pd_m(nob*nvb))
      this%ps_a = 0.0_dp
      this%pd_a = 0.0_dp
      this%ps_b = 0.0_dp
      this%pd_b = 0.0_dp
      this%ps_m = 0.0_dp
      this%pd_m = 0.0_dp
      !$acc enter data create(this%ps_a, this%pd_a, this%ps_b, this%pd_b, this%ps_m, this%pd_m)
   end subroutine escratch_init

   subroutine escratch_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_uccsd_escratch_t), intent(inout) :: this

      if (allocated(this%ps_a)) then
         !$acc exit data delete(this%ps_a, this%pd_a, this%ps_b, this%pd_b, this%ps_m, this%pd_m)
         deallocate (this%ps_a, this%pd_a, this%ps_b, this%pd_b, this%ps_m, this%pd_m)
      end if
      this%noa = 0
      this%nob = 0
      this%nva = 0
      this%nvb = 0
   end subroutine escratch_release

   subroutine amps_init(this, noa, nob, nva, nvb)
      !! Zeroed amplitudes on host and device; `status` says so when they do not fit on the device (nothing is
      !! allocated)
      class(trc_uccsd_amps_t), intent(inout) :: this
      integer, intent(in) :: noa, nob, nva, nvb

      integer(int64) :: oa, ob, va, vb

      call this%release()
      call this%status%clear()
      oa = noa
      ob = nob
      va = nva
      vb = nvb
      if (.not. device_memory_fits(this%status, "trc_uccsd_inter: the amplitudes (alpha o "//to_string(noa)//" v "// &
                                   to_string(nva)//", beta o "//to_string(nob)//" v "//to_string(nvb)//")", &
                                   8_int64*(oa*va + ob*vb + oa*oa*va*va + oa*ob*va*vb + ob*ob*vb*vb))) return
      this%noa = noa
      this%nob = nob
      this%nva = nva
      this%nvb = nvb
      allocate (this%t1a(noa, nva), this%t1b(nob, nvb), this%t2aa(noa, noa, nva, nva), this%t2ab(noa, nob, nva, nvb))
      allocate (this%t2bb(nob, nob, nvb, nvb))
      this%t1a = 0.0_dp
      this%t1b = 0.0_dp
      this%t2aa = 0.0_dp
      this%t2ab = 0.0_dp
      this%t2bb = 0.0_dp
      !$acc enter data copyin(this%t1a, this%t1b, this%t2aa, this%t2ab, this%t2bb)
   end subroutine amps_init

   subroutine amps_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_uccsd_amps_t), intent(inout) :: this

      if (allocated(this%t1a)) then
         !$acc exit data delete(this%t1a)
         deallocate (this%t1a)
      end if
      if (allocated(this%t1b)) then
         !$acc exit data delete(this%t1b)
         deallocate (this%t1b)
      end if
      if (allocated(this%t2aa)) then
         !$acc exit data delete(this%t2aa)
         deallocate (this%t2aa)
      end if
      if (allocated(this%t2ab)) then
         !$acc exit data delete(this%t2ab)
         deallocate (this%t2ab)
      end if
      if (allocated(this%t2bb)) then
         !$acc exit data delete(this%t2bb)
         deallocate (this%t2bb)
      end if
      this%noa = 0
      this%nob = 0
      this%nva = 0
      this%nvb = 0
   end subroutine amps_release

   subroutine amps_push(this)
      !! Host copy to device
      class(trc_uccsd_amps_t), intent(inout) :: this

      if (.not. allocated(this%t1a)) return
      !$acc update device(this%t1a, this%t1b, this%t2aa, this%t2ab, this%t2bb)
   end subroutine amps_push

   subroutine amps_pull(this)
      !! Device copy to host
      class(trc_uccsd_amps_t), intent(inout) :: this

      if (.not. allocated(this%t1a)) return
      !$acc update self(this%t1a, this%t1b, this%t2aa, this%t2ab, this%t2bb)
   end subroutine amps_pull

   function amps_match(ints, amps, what) result(ok)
      !! The integrals are built and the amplitudes allocated for the same sizes; otherwise `amps%status` says why
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(inout) :: amps
      character(len=*), intent(in) :: what
      logical :: ok

      ok = .false.
      if (ints%stamp == 0 .or. .not. allocated(amps%t1a)) then
         call amps%status%set(ERROR_VALIDATION, "trc_uccsd_inter: "//what//" before the integrals and amplitudes exist")
         return
      end if
      if (amps%noa /= ints%spin(UCCSD_ALPHA)%no .or. amps%nva /= ints%spin(UCCSD_ALPHA)%nv .or. &
          amps%nob /= ints%spin(UCCSD_BETA)%no .or. amps%nvb /= ints%spin(UCCSD_BETA)%nv) then
         call amps%status%set(ERROR_VALIDATION, "trc_uccsd_inter: "//what//": amplitudes and integrals differ in "// &
                              "their orbital counts")
         return
      end if
      ok = .true.
   end function amps_match

   subroutine uccsd_inter_energy(ints, amps, e_singles, e_doubles, scr)
      !! E(t1, t2) of the module header from the DEVICE copies of the amplitudes and of the three ovov blocks:
      !! `e_doubles` is the t2 part, `e_singles` the t1 t1 part, E = e_singles + e_doubles. A refusal (sizes, nothing
      !! built) sets `amps%status` and returns zeros. `scr`, initialised for the amplitudes' sizes, holds the partial
      !! sums; without it (or sized otherwise) they are made and mapped for the call.
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(inout) :: amps
      real(dp), intent(out) :: e_singles, e_doubles
      type(trc_uccsd_escratch_t), intent(inout), optional :: scr

      type(trc_uccsd_escratch_t) :: own

      e_singles = 0.0_dp
      e_doubles = 0.0_dp
      call amps%status%clear()
      if (.not. amps_match(ints, amps, "uccsd_inter_energy")) return
      if (present(scr)) then
         if (allocated(scr%ps_a) .and. scr%noa == amps%noa .and. scr%nob == amps%nob .and. scr%nva == amps%nva .and. &
             scr%nvb == amps%nvb) then
            call energy_sums(ints, amps, scr, e_singles, e_doubles)
            return
         end if
      end if
      call own%init(amps%noa, amps%nob, amps%nva, amps%nvb)
      call energy_sums(ints, amps, own, e_singles, e_doubles)
      call own%release()
   end subroutine uccsd_inter_energy

   subroutine energy_sums(ints, amps, scr, e_singles, e_doubles)
      !! The partials of each block into the mapped `scr`, then summed on the host in a fixed order (module header)
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      type(trc_uccsd_escratch_t), intent(inout) :: scr
      real(dp), intent(out) :: e_singles, e_doubles

      integer :: noa, nob, nva, nvb, p

      noa = amps%noa
      nob = amps%nob
      nva = amps%nva
      nvb = amps%nvb
      e_singles = 0.0_dp
      e_doubles = 0.0_dp
      call kernel_energy_same(noa, nva, ints%spin(UCCSD_ALPHA)%ovov, amps%t1a, amps%t2aa, scr%ps_a, scr%pd_a)
      call kernel_energy_same(nob, nvb, ints%spin(UCCSD_BETA)%ovov, amps%t1b, amps%t2bb, scr%ps_b, scr%pd_b)
      call kernel_energy_mixed(noa, nva, nob, nvb, ints%ovov_ab, amps%t1a, amps%t1b, amps%t2ab, scr%ps_m, scr%pd_m)
      !$acc update self(scr%ps_a, scr%pd_a, scr%ps_b, scr%pd_b, scr%ps_m, scr%pd_m)
      do p = 1, noa*nva
         e_singles = e_singles + scr%ps_a(p)
         e_doubles = e_doubles + scr%pd_a(p)
      end do
      do p = 1, nob*nvb
         e_singles = e_singles + scr%ps_b(p)
         e_doubles = e_doubles + scr%pd_b(p)
      end do
      do p = 1, nob*nvb
         e_singles = e_singles + scr%ps_m(p)
         e_doubles = e_doubles + scr%pd_m(p)
      end do
   end subroutine energy_sums

   subroutine uccsd_inter_mp2_guess(ints, amps, e_mp2)
      !! pyscf's UCCSD init_amps for canonical orbitals: t1a = t1b = 0,
      !!
      !!     t2aa(i,j,a,b) = [(ia|jb) - (ib|ja)] / (e_i + e_j - e_a - e_b)     (t2bb alike)
      !!     t2ab(i,J,a,B) = (ia|JB) / (e_i + e_J - e_a - e_B)
      !!
      !! built on the device, and the UMP2 energy they give (the doubles part of `uccsd_inter_energy`). Leaves the
      !! host and device copies of `amps` equal. A refusal sets `amps%status` and leaves `amps` alone.
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(inout) :: amps
      real(dp), intent(out) :: e_mp2

      real(dp) :: e_singles

      e_mp2 = 0.0_dp
      call amps%status%clear()
      if (.not. amps_match(ints, amps, "uccsd_inter_mp2_guess")) return
      associate (sa => ints%spin(UCCSD_ALPHA), sb => ints%spin(UCCSD_BETA))
         call kernel_mp2_same(sa%no, sa%nv, sa%eps_o, sa%eps_v, sa%ovov, amps%t1a, amps%t2aa)
         call kernel_mp2_same(sb%no, sb%nv, sb%eps_o, sb%eps_v, sb%ovov, amps%t1b, amps%t2bb)
         call kernel_mp2_mixed(sa%no, sa%nv, sb%no, sb%nv, sa%eps_o, sa%eps_v, sb%eps_o, sb%eps_v, ints%ovov_ab, &
                               amps%t2ab)
      end associate
      !$acc update self(amps%t1a, amps%t1b, amps%t2aa, amps%t2ab, amps%t2bb)
      call uccsd_inter_energy(ints, amps, e_singles, e_mp2)
   end subroutine uccsd_inter_mp2_guess

   subroutine kernel_energy_same(no, nv, ovov, t1, t2, part_s, part_d)
      !! ---------------------------------------------------------------------
      !! the kernels: explicit-shape dummies, one `do concurrent` over ONE flattened
      !! index whose body calls an item routine of this module
      !! ---------------------------------------------------------------------
      !! one (singles, doubles) partial of a same-spin block per (j,b), j fastest
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv), t1(no, nv), t2(no, no, nv, nv)
      real(dp), intent(out) :: part_s(no*nv), part_d(no*nv)
      integer :: t

      do concurrent(t=1:no*nv)
         call energy_same_item(TRC_DC_INDEX(t), no, nv, ovov, t1, t2, part_s(t), part_d(t))
      end do
   end subroutine kernel_energy_same

   subroutine kernel_energy_mixed(noa, nva, nob, nvb, ovov_ab, t1a, t1b, t2ab, part_s, part_d)
      !! one (singles, doubles) partial of the mixed block per (J,B), J fastest
      integer, intent(in) :: noa, nva, nob, nvb
      real(dp), intent(in) :: ovov_ab(noa, nva, nob, nvb), t1a(noa, nva), t1b(nob, nvb), t2ab(noa, nob, nva, nvb)
      real(dp), intent(out) :: part_s(nob*nvb), part_d(nob*nvb)
      integer :: t

      do concurrent(t=1:nob*nvb)
         call energy_mixed_item(TRC_DC_INDEX(t), noa, nva, nob, nvb, ovov_ab, t1a, t1b, t2ab, part_s(t), part_d(t))
      end do
   end subroutine kernel_energy_mixed

   subroutine kernel_mp2_same(no, nv, eps_o, eps_v, ovov, t1, t2)
      !! t1 = 0, t2(i,j,a,b) = [ovov(i,a,j,b) - ovov(i,b,j,a)] / (e_i + e_j - e_a - e_b)
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv), ovov(no, nv, no, nv)
      real(dp), intent(out) :: t1(no*nv), t2(no*no*nv*nv)
      integer :: t

      do concurrent(t=1:no*nv)
         t1(t) = 0.0_dp
      end do
      do concurrent(t=1:no*no*nv*nv)
         t2(t) = mp2_same_item(TRC_DC_INDEX(t), no, nv, eps_o, eps_v, ovov)
      end do
   end subroutine kernel_mp2_same

   subroutine kernel_mp2_mixed(noa, nva, nob, nvb, eps_oa, eps_va, eps_ob, eps_vb, ovov_ab, t2ab)
      !! t2ab(i,J,a,B) = ovov_ab(i,a,J,B) / (e_i + e_J - e_a - e_B)
      integer, intent(in) :: noa, nva, nob, nvb
      real(dp), intent(in) :: eps_oa(noa), eps_va(nva), eps_ob(nob), eps_vb(nvb), ovov_ab(noa, nva, nob, nvb)
      real(dp), intent(out) :: t2ab(noa*nob*nva*nvb)
      integer :: t

      do concurrent(t=1:noa*nob*nva*nvb)
         t2ab(t) = mp2_mixed_item(TRC_DC_INDEX(t), noa, nva, nob, nvb, eps_oa, eps_va, eps_ob, eps_vb, ovov_ab)
      end do
   end subroutine kernel_mp2_mixed

   pure subroutine split4(t, n1, n2, n3, i1, i2, i3, i4)
      !! ---------------------------------------------------------------------
      !! the item routines: pure, `routine seq`, explicit-shape dummies, no arrays of
      !! their own. A flat 1-based index t is the position in the DESTINATION, first
      !! index fastest; a call in a `do concurrent` body passes it through TRC_DC_INDEX.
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

   pure subroutine energy_same_item(t, no, nv, ovov, t1, t2, es, ed)
      !! The (singles, doubles) partial of the pair t = j + no (b-1) of a same-spin block, a outer, i inner:
      !! es = 1/2 sum_ia t1(i,a) t1(j,b) [(ia|jb) - (ib|ja)], ed = 1/4 sum_ia t2(i,j,a,b) [(ia|jb) - (ib|ja)]
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: ovov(no, nv, no, nv), t1(no, nv), t2(no, no, nv, nv)
      real(dp), intent(out) :: es, ed
      integer :: i, j, a, b
      real(dp) :: x

      j = mod(t - 1, no) + 1
      b = (t - 1)/no + 1
      es = 0.0_dp
      ed = 0.0_dp
      do a = 1, nv
         do i = 1, no
            x = ovov(i, a, j, b) - ovov(i, b, j, a)
            ed = ed + x*t2(i, j, a, b)
            es = es + x*t1(i, a)*t1(j, b)
         end do
      end do
      ed = 0.25_dp*ed
      es = 0.5_dp*es
   end subroutine energy_same_item

   pure subroutine energy_mixed_item(t, noa, nva, nob, nvb, ovov_ab, t1a, t1b, t2ab, es, ed)
      !! The (singles, doubles) partial of the pair t = J + nob (B-1) of the mixed block, a outer, i inner:
      !! es = sum_ia t1a(i,a) t1b(J,B) (ia|JB), ed = sum_ia t2ab(i,J,a,B) (ia|JB)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: noa, nva, nob, nvb
      real(dp), intent(in) :: ovov_ab(noa, nva, nob, nvb), t1a(noa, nva), t1b(nob, nvb), t2ab(noa, nob, nva, nvb)
      real(dp), intent(out) :: es, ed
      integer :: i, j, a, b
      real(dp) :: x

      j = mod(t - 1, nob) + 1
      b = (t - 1)/nob + 1
      es = 0.0_dp
      ed = 0.0_dp
      do a = 1, nva
         do i = 1, noa
            x = ovov_ab(i, a, j, b)
            ed = ed + x*t2ab(i, j, a, b)
            es = es + x*t1a(i, a)*t1b(j, b)
         end do
      end do
   end subroutine energy_mixed_item

   pure function mp2_same_item(t, no, nv, eps_o, eps_v, ovov) result(v)
      !! t2(i,j,a,b) of a same-spin block at position t of (no, no, nv, nv)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: eps_o(no), eps_v(nv), ovov(no, nv, no, nv)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, no, no, nv, i, j, a, b)
      v = (ovov(i, a, j, b) - ovov(i, b, j, a))/(eps_o(i) + eps_o(j) - eps_v(a) - eps_v(b))
   end function mp2_same_item

   pure function mp2_mixed_item(t, noa, nva, nob, nvb, eps_oa, eps_va, eps_ob, eps_vb, ovov_ab) result(v)
      !! t2ab(i,J,a,B) at position t of (noa, nob, nva, nvb)
      !$acc routine seq
      integer, intent(in) :: t
      integer, intent(in) :: noa, nva, nob, nvb
      real(dp), intent(in) :: eps_oa(noa), eps_va(nva), eps_ob(nob), eps_vb(nvb), ovov_ab(noa, nva, nob, nvb)
      real(dp) :: v
      integer :: i, j, a, b

      call split4(t, noa, nob, nva, i, j, a, b)
      v = ovov_ab(i, a, j, b)/(eps_oa(i) + eps_ob(j) - eps_va(a) - eps_vb(b))
   end function mp2_mixed_item

end module trc_uccsd_inter
