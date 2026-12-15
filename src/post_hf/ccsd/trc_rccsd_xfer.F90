!
! The two transfers of a CCSD iteration over ranks (trc_rccsd_driver, RANKS): the amplitudes from the first rank to
! each other rank, and each other rank's partial ladder to the first rank. Point to point, o^2 v^2 doubles at most,
! never an all-ranks reduction: a follower sends its partial once, the first rank receives it into a staging array
! and adds it to its own with a kernel on the device, nothing comes back, and a rank whose share is empty sends
! nothing.
!
! PAIR SYMMETRY HALVES THE DATA. When t2(i,j,a,b) = t2(j,i,b,a) (every production run: `tau_symmetric`, which the
! first rank sends once before the iterations) only the unique half is sent: with p = (i,a), q = (j,b), the
! N (N + 1) / 2 elements p <= q, N = o v, at the packed position p + q (q - 1) / 2. The ladder of the half form's
! one-contraction path has the
! same symmetry exactly (h = N + N^T, a sum that is the same in either order). trc_rccsd_diis has the same pairing
! but keeps its pack/unpack kernels private and averages the two halves, which a lossless transfer must not do, so the
! pair is written here. The unpacked amplitudes are symmetric to the bit; the ladder of the half form
! symmetrises tau when it gathers it, so a rank whose t2 was symmetric only to round-off computes the same
! ladder from the unpacked one. The general (non-symmetric) case sends the whole arrays, from the arrays themselves.
!
! TWO PATHS, ONE SWITCH. `trc_mpi_device_direct()` (trc_mpi_device: the build's default, TERCO_MPI_DEVICE=0/1 in the
! environment overrides it) decides, read once by `init`. Direct: the device array goes to MPI inside
! `host_data use_device`, by pic-mpi's specific names and in the chunks RI-MP2's ring uses (trc_rimp2_driver:
! comm_isend_real_dp_array_n, comm_recv_real_dp_array_n, MSG_CHUNK doubles), so nothing passes through the host.
! Host: `update self` before the send and `update device` after the receive, the generic calls. A build without a
! device has only the second, and its `update` and `host_data` lines are no-ops.
!
! The t1 (o v doubles) always goes through the host, in one message.
#include "inc/trc_dc_index.inc"

module trc_rccsd_xfer
   use pic_types, only: dp, int64
   use pic_mpi_lib, only: comm_t, isend, recv, request_t, waitall, comm_isend_real_dp_array_n, comm_recv_real_dp_array_n
   use trc_mpi_device, only: trc_mpi_device_direct
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_error, only: error_t
   use trc_device_memory, only: device_memory_fits
   use pic_strings, only: to_string
   implicit none
   private

   integer(int64), parameter :: MSG_CHUNK = 2_int64**30  !! doubles per message, as RI-MP2's ring (MPI counts are 32-bit)
   integer, parameter :: TAG_T2 = 31, TAG_T1 = 32, TAG_LADDER = 33

   public :: trc_rccsd_xfer_t
   public :: rccsd_xfer_amps_down, rccsd_xfer_ladder_up, rccsd_xfer_ladder_in
   public :: rccsd_xfer_amps_bytes, rccsd_xfer_ladder_bytes
   public :: rccsd_xfer_pack, rccsd_xfer_packed_position
   ! the message layer, shared with trc_rccsd_exch (the layout's exchanges): the same device-direct / host paths
   public :: rccsd_xfer_send_array, rccsd_xfer_post_array, rccsd_xfer_wait_array, rccsd_xfer_recv_array

   type :: trc_rccsd_xfer_t
      !! The staging array of the packed half, on the host and the device
      type(error_t) :: status          !! set by `init` when the array does not fit on the device (`ok` is then false)
      integer :: no = 0
      integer :: nv = 0
      integer(int64) :: nhalf = 0        !! N (N + 1) / 2, N = o v
      logical :: direct = .false.        !! MPI is handed device addresses (module header)
      real(dp), allocatable :: stage(:)  !! nhalf doubles
   contains
      procedure :: init => xfer_init
      procedure :: release => xfer_release
   end type trc_rccsd_xfer_t

contains

   subroutine xfer_init(this, no, nv, ok)
      !! Allocates the staging array for (no, nv) and reads the path switch; `ok` false when the
      !! array does not fit in the free device memory (`status` says so) or the allocation failed (nothing is
      !! left allocated). The kernels and the message counts are 64-bit: the packed half may pass 2^31-1 elements
      !! (o v above 65535)
      class(trc_rccsd_xfer_t), intent(inout) :: this
      integer, intent(in) :: no, nv
      logical, intent(out) :: ok

      integer(int64) :: n
      integer :: stat

      call this%release()
      call this%status%clear()
      ok = .false.
      n = int(no, int64)*nv
      ! the bytes of the staging, 4 N (N + 1), must be a 64-bit number (a layout holds N up to 2^31 - 1, whose square is)
      if (n > int(sqrt(real(huge(0_int64), dp)/4.0_dp), int64)) return
      if (.not. device_memory_fits(this%status, "trc_rccsd_xfer: the transfer staging array (o "//to_string(no)//", v "// &
                            to_string(nv)//")", 8_int64*(n*(n + 1)/2))) return
      this%no = no
      this%nv = nv
      this%nhalf = n*(n + 1)/2
      this%direct = trc_mpi_device_direct()
      allocate (this%stage(this%nhalf), stat=stat)
      if (stat /= 0) then
         call this%release()
         return
      end if
      !$acc enter data create(this%stage)
      ok = .true.
   end subroutine xfer_init

   subroutine xfer_release(this)
      !! Frees both copies; safe on an empty type
      class(trc_rccsd_xfer_t), intent(inout) :: this

      if (allocated(this%stage)) then
         !$acc exit data delete(this%stage)
         deallocate (this%stage)
      end if
      this%no = 0
      this%nv = 0
      this%nhalf = 0
   end subroutine xfer_release

   pure function rccsd_xfer_amps_bytes(no, nv, symmetric) result(bytes)
      !! Bytes of one copy of the amplitudes as sent (t1 whole, t2 whole or its unique half)
      integer, intent(in) :: no, nv
      logical, intent(in) :: symmetric
      integer(int64) :: bytes

      integer(int64) :: n

      n = int(no, int64)*nv
      bytes = 8_int64*(n + merge(n*(n + 1)/2, n*n, symmetric))
   end function rccsd_xfer_amps_bytes

   pure function rccsd_xfer_ladder_bytes(no, nv, symmetric) result(bytes)
      !! Bytes of one partial ladder as sent
      integer, intent(in) :: no, nv
      logical, intent(in) :: symmetric
      integer(int64) :: bytes

      integer(int64) :: n

      n = int(no, int64)*nv
      bytes = 8_int64*merge(n*(n + 1)/2, n*n, symmetric)
   end function rccsd_xfer_ladder_bytes

   subroutine rccsd_xfer_amps_down(comm, lead, xf, amps, symmetric, active)
      !! ---------------------------------------------------------------------
      !! the transfers
      !! ---------------------------------------------------------------------
      !! Collective over the ranks with `active` true. The first rank's amplitudes (on its device) to the device of every
      !! other active rank, in turn; the active others receive. A rank whose share of the ladder is empty is not active:
      !! it has no use for the amplitudes, is not sent them and does not call this. `symmetric` and `active` (one entry
      !! per rank, rank r at r + 1) must be the same on every rank that calls.
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: lead, symmetric
      logical, intent(in) :: active(:)
      type(trc_rccsd_xfer_t), intent(inout) :: xf
      type(trc_rccsd_amps_t), intent(inout) :: amps

      integer :: no, nv, f

      no = xf%no
      nv = xf%nv
      if (lead) then
         !$acc update self(amps%t1)
         if (symmetric) then
            call kernel_pack(no, nv, xf%nhalf, amps%t2, xf%stage)
            if (.not. xf%direct) then
               !$acc update self(xf%stage)
            end if
         else if (.not. xf%direct) then
            !$acc update self(amps%t2)
         end if
         do f = 1, comm%size() - 1
            if (.not. active(f + 1)) cycle
            call send_host(comm, size(amps%t1), amps%t1, f, TAG_T1)
            if (symmetric) then
               call rccsd_xfer_send_array(comm, xf%direct, xf%nhalf, xf%stage, f, TAG_T2)
            else
               call rccsd_xfer_send_array(comm, xf%direct, size(amps%t2, kind=int64), amps%t2, f, TAG_T2)
            end if
         end do
         return
      end if
      call recv_host(comm, size(amps%t1), amps%t1, 0, TAG_T1)
      !$acc update device(amps%t1)
      if (symmetric) then
         call rccsd_xfer_recv_array(comm, xf%direct, xf%nhalf, xf%stage, 0, TAG_T2)
         call kernel_unpack(no, nv, xf%nhalf, xf%stage, amps%t2)
      else
         call rccsd_xfer_recv_array(comm, xf%direct, size(amps%t2, kind=int64), amps%t2, 0, TAG_T2)
      end if
   end subroutine rccsd_xfer_amps_down

   subroutine rccsd_xfer_ladder_up(comm, xf, h, symmetric)
      !! A follower's partial ladder h(i,j,a,b) (on its device) to the first rank. Call `rccsd_xfer_ladder_in` there
      !! for the same follower.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_xfer_t), intent(inout) :: xf
      real(dp), intent(inout) :: h(:, :, :, :)
      logical, intent(in) :: symmetric

      if (symmetric) then
         call kernel_pack(xf%no, xf%nv, xf%nhalf, h, xf%stage)
         if (.not. xf%direct) then
            !$acc update self(xf%stage)
         end if
         call rccsd_xfer_send_array(comm, xf%direct, xf%nhalf, xf%stage, 0, TAG_LADDER)
      else
         if (.not. xf%direct) then
            !$acc update self(h)
         end if
         call rccsd_xfer_send_array(comm, xf%direct, size(h, kind=int64), h, 0, TAG_LADDER)
      end if
   end subroutine rccsd_xfer_ladder_up

   subroutine rccsd_xfer_ladder_in(comm, xf, h, source, symmetric, whole)
      !! The first rank: follower `source`'s partial ladder added to h on the device. `whole` is a device array of the
      !! size of h, used as the receive area of the general (non-symmetric) case only.
      type(comm_t), intent(in) :: comm
      type(trc_rccsd_xfer_t), intent(inout) :: xf
      real(dp), intent(inout) :: h(:, :, :, :)
      integer, intent(in) :: source
      logical, intent(in) :: symmetric
      real(dp), intent(inout) :: whole(:)

      if (symmetric) then
         call rccsd_xfer_recv_array(comm, xf%direct, xf%nhalf, xf%stage, source, TAG_LADDER)
         call kernel_unpack_add(xf%no, xf%nv, xf%nhalf, xf%stage, h)
      else
         call rccsd_xfer_recv_array(comm, xf%direct, size(h, kind=int64), whole, source, TAG_LADDER)
         call kernel_add(size(h, kind=int64), whole, h)
      end if
   end subroutine rccsd_xfer_ladder_in

   subroutine send_host(comm, n, x, dest, tag)
      !! ---------------------------------------------------------------------
      !! the messages. Module procedures, no internal ones: this module makes collective-style calls under NVHPC's MPI.
      !! ---------------------------------------------------------------------
      !! x(1:n), a host array, to `dest`
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: n, dest, tag
      real(dp), intent(inout), target :: x(n)

      type(request_t) :: req(1)

      call isend(comm, x, dest, tag, req(1))
      call waitall(req)
   end subroutine send_host

   subroutine recv_host(comm, n, x, source, tag)
      !! n doubles from `source` into the host array x
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: n, source, tag
      real(dp), intent(inout) :: x(n)

      call recv(comm, x, n, source, tag)
   end subroutine recv_host

   subroutine rccsd_xfer_send_array(comm, direct, n, x, dest, tag)
      !! x(1:n), already in the form the path needs (the device array when `direct`, else its host copy brought up to
      !! date by the caller), to `dest` in MSG_CHUNK pieces. The sends are posted non-blocking and waited for before
      !! returning, as RI-MP2's ring does.
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: direct
      integer(int64), intent(in) :: n
      integer, intent(in) :: dest, tag
      real(dp), intent(inout), target :: x(n)

      type(request_t), allocatable :: reqs(:)
      integer :: nreq

      call rccsd_xfer_post_array(comm, direct, n, x, dest, tag, reqs, nreq)
      call rccsd_xfer_wait_array(reqs, nreq)
   end subroutine rccsd_xfer_send_array

   subroutine rccsd_xfer_post_array(comm, direct, n, x, dest, tag, reqs, nreq)
      !! The posting half of `rccsd_xfer_send_array`: x(1:n) to `dest` in MSG_CHUNK pieces, non-blocking. `reqs(1:nreq)` are the
      !! requests; the caller receives (or does its other work) and then calls `rccsd_xfer_wait_array` before x is reused. A ring
      !! or an all-to-all step posts its send first, so no order of ranks can deadlock.
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: direct
      integer(int64), intent(in) :: n
      integer, intent(in) :: dest, tag
      real(dp), intent(in), target :: x(n)
      type(request_t), allocatable, intent(out) :: reqs(:)
      integer, intent(out) :: nreq

      nreq = int((n + MSG_CHUNK - 1)/MSG_CHUNK)
      allocate (reqs(max(nreq, 1)))
      ! nothing to send (a rank without columns): no `host_data use_device` of a zero-length section, no message
      if (n <= 0) return
      if (direct) then
         !$acc host_data use_device(x)
         call post_dev(comm, n, x, dest, tag, reqs)
         !$acc end host_data
      else
         call post_host(comm, n, x, dest, tag, reqs)
      end if
   end subroutine rccsd_xfer_post_array

   subroutine rccsd_xfer_wait_array(reqs, nreq)
      !! Waits for the nreq requests `rccsd_xfer_post_array` returned
      type(request_t), intent(inout) :: reqs(:)
      integer, intent(in) :: nreq

      if (nreq > 0) call waitall(reqs(1:nreq))
   end subroutine rccsd_xfer_wait_array

   subroutine rccsd_xfer_recv_array(comm, direct, n, x, source, tag)
      !! n doubles from `source` into the device array x (`direct`) or into its host copy, then to the device
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: direct
      integer(int64), intent(in) :: n
      integer, intent(in) :: source, tag
      real(dp), intent(inout), target :: x(n)

      if (n <= 0) return
      if (direct) then
         !$acc host_data use_device(x)
         call take_dev(comm, n, x, source, tag)
         !$acc end host_data
      else
         call take_host(comm, n, x, source, tag)
         !$acc update device(x)
      end if
   end subroutine rccsd_xfer_recv_array

   subroutine post_host(comm, n, x, dest, tag, reqs)
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: n
      integer, intent(in) :: dest, tag
      real(dp), intent(in), target :: x(n)
      type(request_t), intent(inout) :: reqs(:)

      integer(int64) :: k, m
      integer :: r

      k = 1
      r = 0
      do while (k <= n)
         m = min(MSG_CHUNK, n - k + 1)
         r = r + 1
         call isend(comm, x(k:k + m - 1), dest, tag, reqs(r))
         k = k + m
      end do
   end subroutine post_host

   subroutine take_host(comm, n, x, source, tag)
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: n
      integer, intent(in) :: source, tag
      real(dp), intent(inout) :: x(n)

      integer(int64) :: k, m

      k = 1
      do while (k <= n)
         m = min(MSG_CHUNK, n - k + 1)
         call recv(comm, x(k:k + m - 1), int(m), source, tag)
         k = k + m
      end do
   end subroutine take_host

   subroutine post_dev(comm, n, x, dest, tag, reqs)
      !! Called inside `host_data use_device`: pic-mpi's specific names, as RI-MP2's send_block_dev
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: n
      integer, intent(in) :: dest, tag
      real(dp), intent(in), target :: x(n)
      type(request_t), intent(inout) :: reqs(:)

      integer(int64) :: k, m
      integer :: r

      k = 1
      r = 0
      do while (k <= n)
         m = min(MSG_CHUNK, n - k + 1)
         r = r + 1
         call comm_isend_real_dp_array_n(comm, x(k:k + m - 1), int(m), dest, tag, reqs(r))
         k = k + m
      end do
   end subroutine post_dev

   subroutine take_dev(comm, n, x, source, tag)
      !! Called inside `host_data use_device`, as RI-MP2's recv_block_dev
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: n
      integer, intent(in) :: source, tag
      real(dp), intent(inout), target :: x(n)

      integer(int64) :: k, m

      k = 1
      do while (k <= n)
         m = min(MSG_CHUNK, n - k + 1)
         call comm_recv_real_dp_array_n(comm, x(k:k + m - 1), int(m), source, tag)
         k = k + m
      end do
   end subroutine take_dev

   subroutine rccsd_xfer_pack(no, nv, x, packed)
      !! The pack the transfers and the layout's packed segments use: packed(p + q (q - 1)/2) = x(i,j,a,b) for
      !! p = (i,a) <= q = (j,b), `packed` of N (N + 1)/2, N = o v. The one definition, so a test can compare the
      !! layout's segment offsets with the positions it writes. A `do concurrent` kernel: on a device build `x` and
      !! `packed` must be device-present (mapped by the caller).
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: x(int(no, int64)*no*nv*nv)
      real(dp), intent(out) :: packed(*)

      integer(int64) :: n

      n = int(no, int64)*nv
      call kernel_pack(no, nv, n*(n + 1)/2, x, packed)
   end subroutine rccsd_xfer_pack

   pure function rccsd_xfer_packed_position(t, no, nv) result(k)
      !! The packed position the pack gives position t of t2(i,j,a,b) (0 when p > q), in 64 bits, for the index checks
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv
      integer(int64) :: k

      k = pair_first(t, no, nv)
   end function rccsd_xfer_packed_position

   subroutine kernel_pack(no, nv, nhalf, x, packed)
      !! ---------------------------------------------------------------------
      !! the kernels: one flattened index each, items are pure `routine seq` with explicit-shape dummies
      !! ---------------------------------------------------------------------
      !! packed(p + q (q - 1) / 2) = x(i,j,a,b) for p = (i,a) <= q = (j,b)
      integer, intent(in) :: no, nv
      integer(int64), intent(in) :: nhalf
      real(dp), intent(in) :: x(int(no, int64)*no*nv*nv)
      real(dp), intent(out) :: packed(nhalf)
      integer(int64) :: t

      do concurrent(t=1:int(no, int64)*no*nv*nv)
         call pack_item(TRC_DC_INDEX(t), no, nv, nhalf, x, packed)
      end do
   end subroutine kernel_pack

   subroutine kernel_unpack(no, nv, nhalf, packed, x)
      !! x(i,j,a,b) = x(j,i,b,a) = the packed value of the pair
      integer, intent(in) :: no, nv
      integer(int64), intent(in) :: nhalf
      real(dp), intent(in) :: packed(nhalf)
      real(dp), intent(out) :: x(int(no, int64)*no*nv*nv)
      integer(int64) :: t

      do concurrent(t=1:int(no, int64)*no*nv*nv)
         x(t) = packed(pair_any(TRC_DC_INDEX(t), no, nv))
      end do
   end subroutine kernel_unpack

   subroutine kernel_unpack_add(no, nv, nhalf, packed, x)
      !! x(i,j,a,b) += the packed value of the pair (i,a),(j,b), for every element
      integer, intent(in) :: no, nv
      integer(int64), intent(in) :: nhalf
      real(dp), intent(in) :: packed(nhalf)
      real(dp), intent(inout) :: x(int(no, int64)*no*nv*nv)
      integer(int64) :: t

      do concurrent(t=1:int(no, int64)*no*nv*nv)
         x(t) = x(t) + packed(pair_any(TRC_DC_INDEX(t), no, nv))
      end do
   end subroutine kernel_unpack_add

   subroutine kernel_add(n, x, h)
      !! h += x
      integer(int64), intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: h(n)
      integer(int64) :: t

      do concurrent(t=1:n)
         h(t) = h(t) + x(t)
      end do
   end subroutine kernel_add

   pure subroutine pair_of(t, no, nv, p, q)
      !! p = (i,a) and q = (j,b) of position t of (no, no, nv, nv), each as i + no (a - 1). The position is 64-bit
      !! (o^2 v^2 passes 2^31-1), the decoding is not: after dividing by o^2 the rest is at most v^2
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv
      integer, intent(out) :: p, q
      integer(int64) :: r
      integer :: i, j, a, b

      r = t - 1
      i = int(mod(r, int(no, int64))) + 1
      r = r/no
      j = int(mod(r, int(no, int64))) + 1
      r = r/no
      a = int(mod(r, int(nv, int64))) + 1
      b = int(r/nv) + 1
      p = i + no*(a - 1)
      q = j + no*(b - 1)
   end subroutine pair_of

   pure function pair_first(t, no, nv) result(k)
      !! A call in a `do concurrent` body passes the loop index through the TRC_DC_INDEX macro:
      !! see inc/trc_dc_index.inc (an ifx miscompilation of the plain variable).
      !! The packed position of position t when p <= q, else 0
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv
      integer(int64) :: k
      integer :: p, q

      call pair_of(t, no, nv, p, q)
      k = 0
      if (p <= q) k = p + (int(q, int64)*(q - 1))/2
   end function pair_first

   pure subroutine pack_item(t, no, nv, nhalf, x, packed)
      !! Position t of x to its packed place when p <= q: the one thread that owns t writes one element, so no two
      !! threads write the same one
      !$acc routine seq
      integer(int64), intent(in) :: t, nhalf
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: x(int(no, int64)*no*nv*nv)
      real(dp), intent(inout) :: packed(nhalf)
      integer(int64) :: k

      k = pair_first(t, no, nv)
      if (k > 0) packed(k) = x(t)
   end subroutine pack_item

   pure function pair_any(t, no, nv) result(k)
      !! The packed position of the pair of position t, whichever of p, q is the larger
      !$acc routine seq
      integer(int64), intent(in) :: t
      integer, intent(in) :: no, nv
      integer(int64) :: k
      integer :: p, q

      call pair_of(t, no, nv, p, q)
      k = min(p, q) + (int(max(p, q), int64)*(max(p, q) - 1))/2
   end function pair_any

end module trc_rccsd_xfer
