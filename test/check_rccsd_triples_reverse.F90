module rccsd_reverse_problems
   !!
   !! The inputs of the device (T) response checks: random problems with the symmetries of real integrals, whose blocks
   !! are made from the three-index factors, and the pyscf problems of test/pyscf_refs/ccsd_t_response_*.ref. Both are
   !! mapped to the device (`to_device`), as `ints%build` and the CCSD solve leave them.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector, ref_read_matrix
   implicit none
   private
   public :: random_problem, read_problem, to_device, pyscf_expected_t

   type :: pyscf_expected_t
      !! What pyscf gives for the (T) response of one problem
      real(dp) :: e_t = 0.0_dp
      real(dp), allocatable :: l1(:, :), l2(:, :, :, :), gamma_oo(:, :), gamma_vv(:, :)
      real(dp), allocatable :: g3_oo(:, :), g3_ov(:, :), g3_vv(:, :)
   end type pyscf_expected_t

contains

   function lcg(seed) result(x)
      !! A uniform number in (-1, 1) from a linear congruential generator, reproducible on every compiler
      integer(int64), intent(inout) :: seed
      real(dp) :: x

      seed = mod(seed*1103515245_int64 + 12345_int64, 2147483648_int64)
      x = 2.0_dp*real(seed, dp)/2147483648.0_dp - 1.0_dp
   end function lcg

   subroutine rebuild_blocks(ints)
      !! (jm|ia) and (ia|jb) from the factors, the blocks the energy reads
      type(trc_rccsd_ints_t), intent(inout) :: ints

      real(dp), allocatable :: g(:, :)
      integer :: no, nv

      no = ints%no
      nv = ints%nv
      allocate (g(no*nv, no*nv))
      call pic_gemm(ints%b_ov, ints%b_ov, g, transb="T")
      ints%ovov = reshape(g, [no, nv, no, nv])
      deallocate (g)
      allocate (g(no*no, no*nv))
      call pic_gemm(ints%b_oo, ints%b_ov, g, transb="T")
      ints%ooov = reshape(g, [no, no, no, nv])
   end subroutine rebuild_blocks

   subroutine random_problem(no, nv, naux, seed, ints, amps)
      !! Random factors (b_oo and b_vv symmetric in the pair), t2(i,j,a,b) = t2(j,i,b,a), orbital energies in canonical
      !! order with no degeneracy, amplitudes small enough that (T) is a perturbation; on the host only
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(inout) :: seed
      type(trc_rccsd_ints_t), intent(out) :: ints
      type(trc_rccsd_amps_t), intent(out) :: amps

      integer :: i, j, a, b, p

      ints%no = no
      ints%nv = nv
      ints%naux = naux
      ints%stamp = 1
      allocate (ints%b_oo(no*no, naux), ints%b_ov(no*nv, naux), ints%b_vv(nv*nv, naux), ints%eps_o(no), ints%eps_v(nv))
      do p = 1, naux
         do j = 1, no
            do i = 1, j
               ints%b_oo(i + no*(j - 1), p) = 0.3_dp*lcg(seed)
               ints%b_oo(j + no*(i - 1), p) = ints%b_oo(i + no*(j - 1), p)
            end do
         end do
         do b = 1, nv
            do a = 1, b
               ints%b_vv(a + nv*(b - 1), p) = 0.3_dp*lcg(seed)
               ints%b_vv(b + nv*(a - 1), p) = ints%b_vv(a + nv*(b - 1), p)
            end do
         end do
         do i = 1, no*nv
            ints%b_ov(i, p) = 0.3_dp*lcg(seed)
         end do
      end do
      do i = 1, no
         ints%eps_o(i) = -3.0_dp + 2.0_dp*real(i - 1, dp)/real(max(no - 1, 1), dp) + 0.1_dp*lcg(seed)
      end do
      do a = 1, nv
         ints%eps_v(a) = 0.5_dp + 2.5_dp*real(a - 1, dp)/real(max(nv - 1, 1), dp) + 0.1_dp*lcg(seed)
      end do
      call rebuild_blocks(ints)
      call amps%init(no, nv)
      do a = 1, nv
         do i = 1, no
            amps%t1(i, a) = 0.1_dp*lcg(seed)
         end do
      end do
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  amps%t2(i, j, a, b) = 0.1_dp*lcg(seed)
               end do
            end do
         end do
      end do
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  if (j < i .or. (j == i .and. b < a)) amps%t2(i, j, a, b) = amps%t2(j, i, b, a)
               end do
            end do
         end do
      end do
   end subroutine random_problem

   subroutine read_problem(name, ints, amps, expected)
      !! The reference file test/pyscf_refs/<name>: pyscf's amplitudes, factors and orbital energies, then its outputs
      character(len=*), intent(in) :: name
      type(trc_rccsd_ints_t), intent(out) :: ints
      type(trc_rccsd_amps_t), intent(out) :: amps
      type(pyscf_expected_t), intent(out) :: expected

      integer :: u, no, nv, naux, nfrozen

      call ref_require(name, u)
      call ref_read_int(u, "NO", no)
      call ref_read_int(u, "NV", nv)
      call ref_read_int(u, "NAUX", naux)
      call ref_read_int(u, "NFROZEN", nfrozen)
      call ref_read_real(u, "E_T", expected%e_t)
      ints%no = no
      ints%nv = nv
      ints%naux = naux
      ints%nfrozen = nfrozen
      ints%stamp = 1
      allocate (ints%eps_o(no), ints%eps_v(nv), ints%b_oo(no*no, naux), ints%b_ov(no*nv, naux), ints%b_vv(nv*nv, naux))
      call amps%init(no, nv)
      call ref_read_vector(u, "EPS_O", no, ints%eps_o)
      call ref_read_vector(u, "EPS_V", nv, ints%eps_v)
      call ref_read_vector(u, "T1", no*nv, amps%t1)
      call ref_read_vector(u, "T2", no*no*nv*nv, amps%t2)
      call ref_read_matrix(u, "B_OO", no*no, naux, ints%b_oo)
      call ref_read_matrix(u, "B_OV", no*nv, naux, ints%b_ov)
      call ref_read_matrix(u, "B_VV", nv*nv, naux, ints%b_vv)
      allocate (expected%l1(no, nv), expected%l2(no, no, nv, nv), expected%gamma_oo(no, no), expected%gamma_vv(nv, nv))
      allocate (expected%g3_oo(no*no, naux), expected%g3_ov(no*nv, naux), expected%g3_vv(nv*nv, naux))
      call ref_read_vector(u, "L1_SOURCE", no*nv, expected%l1)
      call ref_read_vector(u, "L2_SOURCE", no*no*nv*nv, expected%l2)
      call ref_read_matrix(u, "GAMMA_OO", no, no, expected%gamma_oo)
      call ref_read_matrix(u, "GAMMA_VV", nv, nv, expected%gamma_vv)
      call ref_read_matrix(u, "G3_OO", no*no, naux, expected%g3_oo)
      call ref_read_matrix(u, "G3_OV", no*nv, naux, expected%g3_ov)
      call ref_read_matrix(u, "G3_VV", nv*nv, naux, expected%g3_vv)
      call ref_close(u)
      call rebuild_blocks(ints)
   end subroutine read_problem

   subroutine to_device(ints, amps)
      !! Sends the blocks the (T) reads and the amplitudes to the device (a no-op on the host build); `ints%release` and
      !! `amps%release` free them
      type(trc_rccsd_ints_t), intent(inout) :: ints
      type(trc_rccsd_amps_t), intent(inout) :: amps

      !$acc enter data copyin(ints%b_oo, ints%b_ov, ints%b_vv, ints%ooov, ints%ovov, ints%eps_o, ints%eps_v)
      call amps%push()
   end subroutine to_device

end module rccsd_reverse_problems

module check_rccsd_triples_reverse_suite
   !!
   !! The device reverse pass of the (T) response (src/post_hf/ccsd/trc_rccsd_triples_reverse.F90) against the host
   !! reference (trc_rccsd_triples_response), which is itself checked against finite differences of terco's E(T) and
   !! against pyscf. No SCF: random problems with the symmetries of real integrals, and pyscf's amplitudes and factors.
   !!
   !!   1 every field of the result equals the host reference's (E(T), t1bar, t2bar, the b adjoints, the Lambda sources,
   !!     g3, the full density with its off-diagonals), for no = 1..6 and nv above and below no
   !!   2 the same under tile sizes 1, 2, 3, 100 and slice caches of 4 to 2 no slots, which exercise eviction and the
   !!     flush of the slot adjoints; the number of flushes is the number of slice builds, and there are as many as
   !!     there are builds
   !!   3 E(T) of the response is the energy of the forward pass of the same plan
   !!   4 pyscf: E(T), the Lambda sources, the density and the g3 increments of three molecules (methane has degenerate
   !!     pairs: the elements of those pairs are not computed by this pass and are counted)
   !!   5 memory: a cap one byte below the least plan is refused by name and leaves nothing allocated; at the least
   !!     plan the run succeeds; a budget below one triple is refused
   !!   6 the int32 guard on every GEMM dimension, with sizes that are only counted, never allocated
   !!   7 refusals
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_error, only: error_t
   use trc_device_memory, only: device_memory_set_cap, device_memory_free_bytes
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_triples_ijk, only: rccsd_triples_ijk_run
   use trc_rccsd_triples_response, only: trc_rccsd_triples_response_t, rccsd_triples_response_run
   use trc_rccsd_triples_reverse, only: trc_rccsd_triples_reverse_options_t, trc_rccsd_triples_reverse_scratch_t, &
                                        rccsd_triples_reverse_run, rccsd_triples_reverse_run_scratch, &
                                        rccsd_triples_reverse_bytes, rccsd_triples_reverse_min_bytes, &
                                        rccsd_triples_reverse_gemm_limit, rccsd_triples_reverse_triple_bytes
   use rccsd_reverse_problems, only: random_problem, read_problem, to_device, pyscf_expected_t
   implicit none
   private
   public :: collect_check_rccsd_triples_reverse

   integer, parameter :: NREF = 3
   character(len=32), parameter :: REF_NAME(NREF) = [character(len=32) :: "ccsd_t_response_water_sto3g.ref", &
                                                      "ccsd_t_response_ch4_sto3g.ref", "ccsd_t_response_water_631g.ref"]
   integer, parameter :: NFIELD = 12
   character(len=12), parameter :: FIELD(NFIELD) = [character(len=12) :: "E(T)", "t1bar", "t2bar", "b_oo_bar", "b_ov_bar", &
                                                    "b_vv_bar", "l1_source", "l2_source", "g3_ov", "gamma_oo", "gamma_vv", &
                                                    "counts"]
   real(dp), parameter :: TOL_HOST = 1.0e-12_dp
   !! the device result against the host reference, per field the largest difference over the largest element of the
   !! reference (absolute where that is zero). Both do the same sums in another order (cuBLAS or the host BLAS in other
   !! shapes, the point sums by matrix-vector products, the flushes by slot): measured, see the header of each check
   real(dp), parameter :: TOL_PYSCF = 1.0e-13_dp
   !! the device result against pyscf, absolute, on arrays whose largest element is 1e-4 to 1e-3 (the host reference is
   !! held to the same bound)

contains

   subroutine collect_check_rccsd_triples_reverse(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("device pass equals the host reference, no 1..6", equals_host), &
                  new_unittest("tile size, slice cache and block size: same result, flushes counted", cache_independence), &
                  new_unittest("E(T) equals the forward pass's", energy_matches_forward), &
                  new_unittest("water STO-3G against pyscf", water_sto3g), &
                  new_unittest("methane STO-3G against pyscf (degenerate pairs counted)", methane_sto3g), &
                  new_unittest("water 6-31G, frozen core, against pyscf", water_631g), &
                  new_unittest("memory: named refusal, nothing allocated, runs at the least plan", memory_plan), &
                  new_unittest("int32 guard on every GEMM dimension", int32_guard), &
                  new_unittest("refusals", refusals) &
                  ]
   end subroutine collect_check_rccsd_triples_reverse

   subroutine host_reference(ints, amps, resp)
      !! The host reference on the host copies of the problem
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(out) :: resp

      type(error_t) :: status

      call rccsd_triples_response_run(ints, amps, resp, status)
      if (status%has_error()) error stop "check_rccsd_triples_reverse: host reference: "//status%get_message()
   end subroutine host_reference

   subroutine device_run(ints, amps, resp, opts, rs_nslot, rs_nblock, rs_nflush, rs_ngathers)
      !! The device pass with an explicit scratch, so the plan and the counters can be read
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(out) :: resp
      type(trc_rccsd_triples_reverse_options_t), intent(in), optional :: opts
      integer, intent(out), optional :: rs_nslot, rs_nblock
      integer(int64), intent(out), optional :: rs_nflush, rs_ngathers

      type(trc_rccsd_triples_reverse_options_t) :: o
      type(trc_rccsd_triples_reverse_scratch_t) :: rs
      type(trc_linalg_t) :: la
      type(error_t) :: status

      if (present(opts)) o = opts
      call la%init(1)
      call rs%init(ints, o)
      if (rs%status%has_error()) error stop "check_rccsd_triples_reverse: init: "//rs%status%get_message()
      call rccsd_triples_reverse_run_scratch(ints, amps, rs, la, resp, status)
      if (status%has_error()) error stop "check_rccsd_triples_reverse: run: "//status%get_message()
      if (present(rs_nslot)) rs_nslot = rs%ts%nslot
      if (present(rs_nblock)) rs_nblock = rs%ts%nblock
      if (present(rs_nflush)) rs_nflush = rs%nflush
      if (present(rs_ngathers)) rs_ngathers = rs%ts%ngathers
      call rs%release()
      call la%release()
   end subroutine device_run

   function rel_diff(a, b) result(d)
      !! max|a - b| over max|b|, absolute when b is zero
      real(dp), intent(in) :: a(:), b(:)
      real(dp) :: d

      real(dp) :: scale

      scale = maxval(abs(b))
      d = maxval(abs(a - b))
      if (scale > 0.0_dp) d = d/scale
   end function rel_diff

   function compare(dev, ref, skip_oo, skip_vv) result(d)
      !! The fields of the two results; pairs of the occupied and virtual blocks of the density that are masked by
      !! `skip_oo`, `skip_vv` (the pairs the device pass leaves out) are not compared
      type(trc_rccsd_triples_response_t), intent(in) :: dev, ref
      logical, intent(in), optional :: skip_oo(:, :), skip_vv(:, :)
      real(dp) :: d(NFIELD)

      real(dp), allocatable :: go(:, :), gv(:, :), ro(:, :), rv(:, :)

      d(1) = abs(dev%e_t - ref%e_t)/max(abs(ref%e_t), tiny(1.0_dp))
      d(2) = rel_diff(reshape(dev%t1bar, [size(dev%t1bar)]), reshape(ref%t1bar, [size(ref%t1bar)]))
      d(3) = rel_diff(reshape(dev%t2bar, [size(dev%t2bar)]), reshape(ref%t2bar, [size(ref%t2bar)]))
      d(4) = rel_diff(reshape(dev%b_oo_bar, [size(dev%b_oo_bar)]), reshape(ref%b_oo_bar, [size(ref%b_oo_bar)]))
      d(5) = rel_diff(reshape(dev%b_ov_bar, [size(dev%b_ov_bar)]), reshape(ref%b_ov_bar, [size(ref%b_ov_bar)]))
      d(6) = rel_diff(reshape(dev%b_vv_bar, [size(dev%b_vv_bar)]), reshape(ref%b_vv_bar, [size(ref%b_vv_bar)]))
      d(7) = rel_diff(reshape(dev%l1_source, [size(dev%l1_source)]), reshape(ref%l1_source, [size(ref%l1_source)]))
      d(8) = rel_diff(reshape(dev%l2_source, [size(dev%l2_source)]), reshape(ref%l2_source, [size(ref%l2_source)]))
      d(9) = rel_diff(reshape(dev%g3_ov, [size(dev%g3_ov)]), reshape(ref%g3_ov, [size(ref%g3_ov)]))
      go = dev%gamma_oo
      gv = dev%gamma_vv
      ro = ref%gamma_oo
      rv = ref%gamma_vv
      if (present(skip_oo)) then
         where (skip_oo)
            go = 0.0_dp
            ro = 0.0_dp
         end where
      end if
      if (present(skip_vv)) then
         where (skip_vv)
            gv = 0.0_dp
            rv = 0.0_dp
         end where
      end if
      d(10) = rel_diff(reshape(go, [size(go)]), reshape(ro, [size(ro)]))
      d(11) = rel_diff(reshape(gv, [size(gv)]), reshape(rv, [size(rv)]))
      d(12) = real(abs(dev%n_direct_oo - ref%n_direct_oo) + abs(dev%n_direct_vv - ref%n_direct_vv), dp)
   end function compare

   function worst_message(d, label) result(msg)
      real(dp), intent(in) :: d(NFIELD)
      character(len=*), intent(in) :: label
      character(len=:), allocatable :: msg

      integer :: n

      msg = label//": largest differences from the host reference"
      do n = 1, NFIELD - 1
         msg = msg//" "//trim(FIELD(n))//" "//to_string(d(n), "es9.2")
      end do
   end function worst_message

   subroutine equals_host(error)
      !! no = 1..6 with nv above and below no: every pattern of equal occupied indices (i = j, j = k) occurs. The
      !! default plan: one tile holds every triple, every slice is cached. Measured on the V100 and the host: worst 1.7e-14
      !! (the density off-diagonals, which divide by a gap of 0.2 to 0.5)
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NO_OF(6) = [1, 2, 3, 4, 5, 6], NV_OF(6) = [3, 3, 6, 4, 7, 5]
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: dev, ref
      integer(int64) :: seed
      real(dp) :: d(NFIELD), worst(NFIELD)
      integer :: n

      worst = 0.0_dp
      do n = 1, 6
         seed = 4242_int64 + n
         call random_problem(NO_OF(n), NV_OF(n), 9, seed, ints, amps)
         call host_reference(ints, amps, ref)
         call to_device(ints, amps)
         call device_run(ints, amps, dev)
         d = compare(dev, ref)
         worst = max(worst, d)
         call ints%release()
         call amps%release()
      end do
      call check(error, maxval(worst) < TOL_HOST, worst_message(worst, "worst over no 1..6"))
   end subroutine equals_host

   subroutine cache_independence(error)
      !! no = 5, nv = 6: tiles of 1, 2, 3 and 100 triples against slice caches of 4, 5, 8, 9 and 10 (= 2 no) slots. With
      !! fewer than 2 no slots the blocks are nslot/4 orbitals and slices are evicted: their adjoints are flushed when
      !! they are, and the flushes are exactly the builds. Measured worst difference 2.1e-14
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NCASE = 6
      integer(int64), parameter :: TILE(NCASE) = [1_int64, 2_int64, 3_int64, 100_int64, 1_int64, 7_int64]
      integer, parameter :: SLOTS(NCASE) = [4, 5, 8, 9, 10, 6]
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: dev, ref
      type(trc_rccsd_triples_reverse_options_t) :: opts
      integer(int64) :: seed, nflush, ngathers, slice
      integer :: n, nslot, nblock, no, nv
      real(dp) :: worst(NFIELD)
      logical :: counted, evicted

      no = 5
      nv = 6
      seed = 2718_int64
      call random_problem(no, nv, 8, seed, ints, amps)
      call host_reference(ints, amps, ref)
      call to_device(ints, amps)
      slice = 16_int64*nv*nv*(nv + no)
      worst = 0.0_dp
      counted = .true.
      evicted = .false.
      do n = 1, NCASE
         opts%tile_triples = TILE(n)
         opts%slice_bytes = SLOTS(n)*slice
         call device_run(ints, amps, dev, opts, nslot, nblock, nflush, ngathers)
         worst = max(worst, compare(dev, ref))
         counted = counted .and. nslot == SLOTS(n) .and. nflush == ngathers
         if (nslot < 2*no) evicted = evicted .or. ngathers > 2*no
         if (nslot == 2*no) counted = counted .and. nflush == 2*no
      end do
      call ints%release()
      call amps%release()
      call check(error, maxval(worst) < TOL_HOST .and. counted .and. evicted, &
                 worst_message(worst, "tile and cache sweep")//"; flushes equal builds and the planned slots held: "// &
                 merge("yes", "no ", counted)//"; slices were evicted and rebuilt: "//merge("yes", "no ", evicted))
   end subroutine cache_independence

   subroutine energy_matches_forward(error)
      !! E(T) of the response against `rccsd_triples_ijk_run` of the same device data. Measured 3e-16 relative
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: dev
      type(error_t) :: status
      integer(int64) :: seed
      real(dp) :: e_fwd, diff

      seed = 90210_int64
      call random_problem(5, 7, 10, seed, ints, amps)
      call to_device(ints, amps)
      call device_run(ints, amps, dev)
      call rccsd_triples_ijk_run(ints, amps, e_fwd, status)
      diff = abs(dev%e_t - e_fwd)/abs(e_fwd)
      call ints%release()
      call amps%release()
      call check(error, .not. status%has_error() .and. diff < 1.0e-13_dp, "E(T) of the response against the forward pass: "// &
                 to_string(diff, "es9.2")//" relative (E(T) "//to_string(e_fwd, "es12.4")//")")
   end subroutine energy_matches_forward

   function against_pyscf(name, expect_oo, expect_vv) result(msg)
      !! The device response of a pyscf problem against pyscf's outputs; empty when every difference is within TOL_PYSCF.
      !! The elements of the degenerate pairs are not computed by the device pass: they are left out of the comparison and
      !! the count of such pairs must be the expected one
      character(len=*), intent(in) :: name
      integer, intent(in) :: expect_oo, expect_vv
      character(len=:), allocatable :: msg

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(pyscf_expected_t) :: ex
      type(trc_rccsd_triples_response_t) :: dev
      real(dp) :: d(8)
      logical, allocatable :: skip_oo(:, :), skip_vv(:, :)
      integer :: p, q, no, nv

      call read_problem(name, ints, amps, ex)
      call to_device(ints, amps)
      call device_run(ints, amps, dev)
      no = ints%no
      nv = ints%nv
      allocate (skip_oo(no, no), skip_vv(nv, nv))
      skip_oo = .false.
      skip_vv = .false.
      do p = 1, no
         do q = 1, no
            if (p /= q .and. abs(ints%eps_o(p) - ints%eps_o(q)) < 1.0e-5_dp) skip_oo(p, q) = .true.
         end do
      end do
      do p = 1, nv
         do q = 1, nv
            if (p /= q .and. abs(ints%eps_v(p) - ints%eps_v(q)) < 1.0e-5_dp) skip_vv(p, q) = .true.
         end do
      end do
      d(1) = abs(dev%e_t - ex%e_t)
      d(2) = maxval(abs(dev%l1_source - ex%l1))
      d(3) = maxval(abs(dev%l2_source - ex%l2))
      d(4) = maxval(abs(merge(0.0_dp, dev%gamma_oo - ex%gamma_oo, skip_oo)))
      d(5) = maxval(abs(merge(0.0_dp, dev%gamma_vv - ex%gamma_vv, skip_vv)))
      d(6) = maxval(abs(dev%g3_oo - ex%g3_oo))
      d(7) = maxval(abs(dev%g3_ov - ex%g3_ov))
      d(8) = maxval(abs(dev%g3_vv - ex%g3_vv))
      msg = ""
      if (maxval(d) >= TOL_PYSCF) then
         msg = name//": differences from pyscf: E(T) "//to_string(d(1), "es9.2")//" l1 "//to_string(d(2), "es9.2")//" l2 "// &
               to_string(d(3), "es9.2")//" gamma_oo "//to_string(d(4), "es9.2")//" gamma_vv "//to_string(d(5), "es9.2")// &
               " g3_oo "//to_string(d(6), "es9.2")//" g3_ov "//to_string(d(7), "es9.2")//" g3_vv "//to_string(d(8), "es9.2")
      end if
      if (dev%n_direct_oo /= expect_oo .or. dev%n_direct_vv /= expect_vv) then
         msg = msg//" "//name//": pairs left out: oo "//to_string(dev%n_direct_oo)//" vv "//to_string(dev%n_direct_vv)// &
               " (expected "//to_string(expect_oo)//" and "//to_string(expect_vv)//")"
      end if
      if (maxval(abs(ex%gamma_oo)) < 1.0e-6_dp .or. maxval(abs(ex%l2)) < 1.0e-6_dp) msg = msg//" (reference is trivial)"
      call ints%release()
      call amps%release()
   end function against_pyscf

   subroutine water_sto3g(error)
      !! Measured worst difference from pyscf 4.1e-15 (the host reference: 4e-15)
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: msg

      msg = against_pyscf(trim(REF_NAME(1)), 0, 0)
      call check(error, len(msg) == 0, msg)
   end subroutine water_sto3g

   subroutine methane_sto3g(error)
      !! Three degenerate occupied and three degenerate virtual pairs: counted, their elements left out. Measured 5.3e-15
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: msg

      msg = against_pyscf(trim(REF_NAME(2)), 3, 3)
      call check(error, len(msg) == 0, msg)
   end subroutine methane_sto3g

   subroutine water_631g(error)
      !! Frozen core (the frozen orbital is not among the active ones). Measured 8.9e-15
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: msg

      msg = against_pyscf(trim(REF_NAME(3)), 0, 0)
      call check(error, len(msg) == 0, msg)
   end subroutine water_631g

   subroutine memory_plan(error)
      !! A cap one byte below the least plan: refused by name, the result empty, no array of the scratch allocated, and
      !! on a device the free memory unchanged. At the least plan (one triple a tile, 4 slots) the run succeeds and equals
      !! the host reference. A budget below one triple is refused by name
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: dev, ref
      type(trc_rccsd_triples_reverse_options_t) :: opts
      type(trc_rccsd_triples_reverse_scratch_t) :: rs
      type(error_t) :: status
      integer(int64) :: seed, need, free0, free1, biggest
      integer :: no, nv, naux
      logical :: refused, named, clean, nothing_mapped, ran, small_budget
      real(dp) :: d(NFIELD)

      no = 5
      nv = 6
      naux = 8
      seed = 1618_int64
      call random_problem(no, nv, naux, seed, ints, amps)
      call host_reference(ints, amps, ref)
      call to_device(ints, amps)
      need = rccsd_triples_reverse_min_bytes(no, nv, naux)
      opts%tile_triples = 1
      opts%slice_bytes = 1
      free0 = device_memory_free_bytes()
      call device_memory_set_cap(need - 1)
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      refused = status%has_error()
      named = index(status%get_message(), "device memory") > 0 .and. index(status%get_message(), "trc_rccsd_triples_reverse") > 0
      clean = .not. allocated(dev%t1bar) .and. .not. allocated(dev%b_vv_bar)
      call rs%init(ints, opts)
      nothing_mapped = rs%status%has_error() .and. .not. allocated(rs%abar) .and. .not. allocated(rs%ts%gs) .and. &
                       .not. allocated(rs%ts%tvb) .and. rs%stamp == 0
      call device_memory_set_cap(0_int64)
      free1 = device_memory_free_bytes()
      biggest = 64_int64*1024*1024
      if (free0 > 0) nothing_mapped = nothing_mapped .and. abs(free0 - free1) < biggest
      ! the least plan runs
      call device_memory_set_cap(need)
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      call device_memory_set_cap(0_int64)
      ran = .not. status%has_error()
      d = 1.0_dp
      if (ran) d = compare(dev, ref)
      ! a budget below one triple
      opts%tile_triples = 0
      opts%slice_bytes = 0
      opts%budget_bytes = rccsd_triples_reverse_triple_bytes(nv) - 1
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      small_budget = status%has_error() .and. index(status%get_message(), "does not hold one occupied triple") > 0
      call ints%release()
      call amps%release()
      call check(error, refused .and. named .and. clean .and. nothing_mapped .and. ran .and. maxval(d) < TOL_HOST .and. &
                 small_budget, "cap one byte below "//to_string(need)//" bytes: refused "//merge("yes", "no ", refused)// &
                 ", by name "//merge("yes", "no ", named)//", result empty "//merge("yes", "no ", clean)// &
                 ", nothing mapped "//merge("yes", "no ", nothing_mapped)//"; at the least plan: ran "// &
                 merge("yes", "no ", ran)//", difference "//to_string(maxval(d), "es9.2")//"; budget below a triple "// &
                 "refused by name "//merge("yes", "no ", small_budget))
   end subroutine memory_plan

   subroutine int32_guard(error)
      !! Sizes beyond 2^31 - 1 that are only counted: the plan and the guard are pure functions of the sizes, and `init`
      !! refuses a problem whose sizes say so before it looks at an array (a fake size on a small problem). The
      !! device bytes of such a plan are 64-bit arithmetic
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: dev
      type(trc_rccsd_triples_reverse_options_t) :: opts
      type(error_t) :: status
      integer(int64) :: seed, big
      logical :: ok(8)
      character(len=160) :: m(5)

      ok = .false.
      m = ""
      m(1) = rccsd_triples_reverse_gemm_limit(46340, 100, 700, 1_int64)
      ok(1) = len_trim(m(1)) == 0
      m(2) = rccsd_triples_reverse_gemm_limit(10, 46341, 700, 1_int64)
      ok(2) = index(m(2), "nv^2") > 0
      m(3) = rccsd_triples_reverse_gemm_limit(200, 14000, 700, 1_int64)
      ok(3) = index(m(3), "no nv^2") > 0
      m(4) = rccsd_triples_reverse_gemm_limit(30, 2000, 1073741824, 1_int64)
      ok(4) = index(m(4), "naux") > 0
      m(5) = rccsd_triples_reverse_gemm_limit(800000, 3000, 700, 800000_int64)
      ok(5) = index(m(5), "run of k") > 0
      ! the plan counts bytes in 64 bits: monotone in every size and well above 2^31 for such a problem
      big = rccsd_triples_reverse_bytes(40, 1500, 3000, 1_int64, 4)
      ok(6) = big > 2_int64**33 .and. big > rccsd_triples_reverse_bytes(40, 1500, 3000, 1_int64, 2) .and. &
              rccsd_triples_reverse_min_bytes(40, 1500, 3000) == big
      ! init: the sizes of the integrals say nv^2 passes 2^31 - 1; the arrays are small and never read
      seed = 7_int64
      call random_problem(2, 3, 4, seed, ints, amps)
      call to_device(ints, amps)
      ints%nv = 46341
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      ok(7) = status%has_error() .and. index(status%get_message(), "nv^2") > 0 .and. index(status%get_message(), "2^31") > 0 &
              .and. .not. allocated(dev%t2bar)
      ints%nv = 3
      ints%no = 1500000
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      ok(8) = status%has_error() .and. index(status%get_message(), "no^2") > 0
      ints%no = 2
      call ints%release()
      call amps%release()
      call check(error, all(ok), "guard messages and plan arithmetic: "//m(2)//" | "//m(3)//" | "//m(4)//" | "//m(5))
   end subroutine int32_guard

   subroutine refusals(error)
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints, empty
      type(trc_rccsd_amps_t) :: amps, wrong
      type(trc_rccsd_triples_response_t) :: dev
      type(trc_rccsd_triples_reverse_options_t) :: opts
      type(trc_rccsd_triples_reverse_scratch_t) :: rs
      type(trc_linalg_t) :: la
      type(error_t) :: status
      integer(int64) :: seed
      logical :: ok(7)

      seed = 99_int64
      call random_problem(3, 4, 6, seed, ints, amps)
      call to_device(ints, amps)
      call rccsd_triples_reverse_run(empty, amps, dev, status)
      ok(1) = status%has_error()
      call wrong%init(2, 4)
      call rccsd_triples_reverse_run(ints, wrong, dev, status)
      ok(2) = status%has_error()
      opts%direct_threshold = -1.0_dp
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      ok(3) = status%has_error()
      opts%direct_threshold = 1.0e-5_dp
      opts%tile_triples = -1
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      ok(4) = status%has_error()
      opts%tile_triples = 0
      ! a scratch planned for these integrals, run against the integrals of another size
      call la%init(1)
      call rs%init(ints, opts)
      call rccsd_triples_reverse_run_scratch(ints, wrong, rs, la, dev, status)
      ok(5) = status%has_error() .and. index(status%get_message(), "another size") > 0
      call rs%release()
      call la%release()
      ints%b_vv(1, 1) = ieee_value(1.0_dp, ieee_quiet_nan)
      !$acc update device(ints%b_vv)
      call rccsd_triples_reverse_run(ints, amps, dev, status)
      ok(6) = status%has_error() .and. .not. allocated(dev%t1bar) .and. .not. allocated(dev%gamma_oo)
      opts%direct_threshold = 0.0_dp
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      ok(7) = status%has_error() .and. index(status%get_message(), "direct_threshold") > 0
      call ints%release()
      call amps%release()
      call wrong%release()
      call check(error, all(ok), "refused: empty integrals, amplitudes of another size, a negative and a zero threshold, "// &
                 "a negative tile, a scratch against other sizes, a non-finite factor (with an empty result)")
   end subroutine refusals

end module check_rccsd_triples_reverse_suite

program check_rccsd_triples_reverse
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_triples_reverse_suite, only: collect_check_rccsd_triples_reverse
   implicit none

   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_triples_reverse, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_triples_reverse
