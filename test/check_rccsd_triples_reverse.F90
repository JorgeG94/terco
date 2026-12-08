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
   !!   4 pyscf: E(T), the Lambda sources, the density and the g3 increments of three molecules and of a methane split
   !!     by 1e-7 to 1e-5 Eh, in full. Methane has exactly degenerate occupied and virtual pairs: the pairs below the
   !!     threshold take their elements from the numerator form, on the device, and are counted
   !!   5 the near-degenerate pairs: every pair forced to the numerator form (`all_direct`) equals the host reference and
   !!     the invariance form; random problems with exactly and nearly degenerate orbitals equal the host reference,
   !!     counts included; the direct elements do not depend on the tile, the slice cache, the block or the group of orbitals
   !!   6 memory: a cap one byte below the least plan, with the arrays of the direct pairs, is refused by name and leaves
   !!     nothing allocated; at the least plan the run succeeds; a budget below one triple or below one orbital's cubes
   !!     is refused
   !!   7 the int32 guard on every GEMM dimension and on the dot-product length of the direct pass, with sizes that are
   !!     only counted, never allocated
   !!   8 refusals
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
   use trc_rccsd_triples_response, only: trc_rccsd_triples_response_t, trc_rccsd_triples_response_options_t, &
                                          rccsd_triples_response_run, RCCSD_TRIPLES_RESPONSE_MIN_GAP
   use trc_rccsd_triples_reverse, only: trc_rccsd_triples_reverse_options_t, trc_rccsd_triples_reverse_scratch_t, &
                                        trc_rccsd_triples_reverse_direct_plan_t, rccsd_triples_reverse_direct_plan, &
                                        rccsd_triples_reverse_run, rccsd_triples_reverse_run_scratch, &
                                        rccsd_triples_reverse_bytes, rccsd_triples_reverse_min_bytes, &
                                        rccsd_triples_reverse_gemm_limit, rccsd_triples_reverse_triple_bytes
   use rccsd_reverse_problems, only: random_problem, read_problem, to_device, pyscf_expected_t
   implicit none
   private
   public :: collect_check_rccsd_triples_reverse

   integer, parameter :: NREF = 4
   character(len=32), parameter :: REF_NAME(NREF) = [character(len=32) :: "ccsd_t_response_water_sto3g.ref", &
                                                      "ccsd_t_response_ch4_sto3g.ref", "ccsd_t_response_water_631g.ref", &
                                                      "ccsd_t_response_ch4d_sto3g.ref"]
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
                  new_unittest("methane STO-3G against pyscf, degenerate pairs in full", methane_sto3g), &
                  new_unittest("water 6-31G, frozen core, against pyscf", water_631g), &
                  new_unittest("split methane STO-3G (gaps 1e-7 to 1e-5) against pyscf, in full", methane_split), &
                  new_unittest("every pair forced to the numerator form: host reference, invariance form, pyscf", forced_direct), &
                  new_unittest("degenerate and nearly degenerate random problems equal the host reference", degenerate_random), &
                  new_unittest("direct elements: tile, slice cache, block and group independence", direct_independence), &
                  new_unittest("memory: named refusal, nothing allocated, runs at the least plan", memory_plan), &
                  new_unittest("memory: the arrays of the direct pairs are planned and refused by name", memory_direct), &
                  new_unittest("int32 guard on every GEMM dimension", int32_guard), &
                  new_unittest("int32 guard on the direct pass", int32_guard_direct), &
                  new_unittest("refusals", refusals) &
                  ]
   end subroutine collect_check_rccsd_triples_reverse

   subroutine host_reference(ints, amps, resp, opts)
      !! The host reference on the host copies of the problem
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(out) :: resp
      type(trc_rccsd_triples_response_options_t), intent(in), optional :: opts

      type(error_t) :: status

      call rccsd_triples_response_run(ints, amps, resp, status, opts)
      if (status%has_error()) error stop "check_rccsd_triples_reverse: host reference: "//status%get_message()
   end subroutine host_reference

   subroutine device_run(ints, amps, resp, opts, rs_nslot, rs_nblock, rs_nflush, rs_ngathers, rs_group)
      !! The device pass with an explicit scratch, so the plan and the counters can be read
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(out) :: resp
      type(trc_rccsd_triples_reverse_options_t), intent(in), optional :: opts
      integer, intent(out), optional :: rs_nslot, rs_nblock, rs_group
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
      if (present(rs_group)) rs_group = rs%dplan%group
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

   function compare(dev, ref) result(d)
      !! The fields of the two results
      type(trc_rccsd_triples_response_t), intent(in) :: dev, ref
      real(dp) :: d(NFIELD)

      d(1) = abs(dev%e_t - ref%e_t)/max(abs(ref%e_t), tiny(1.0_dp))
      d(2) = rel_diff(reshape(dev%t1bar, [size(dev%t1bar)]), reshape(ref%t1bar, [size(ref%t1bar)]))
      d(3) = rel_diff(reshape(dev%t2bar, [size(dev%t2bar)]), reshape(ref%t2bar, [size(ref%t2bar)]))
      d(4) = rel_diff(reshape(dev%b_oo_bar, [size(dev%b_oo_bar)]), reshape(ref%b_oo_bar, [size(ref%b_oo_bar)]))
      d(5) = rel_diff(reshape(dev%b_ov_bar, [size(dev%b_ov_bar)]), reshape(ref%b_ov_bar, [size(ref%b_ov_bar)]))
      d(6) = rel_diff(reshape(dev%b_vv_bar, [size(dev%b_vv_bar)]), reshape(ref%b_vv_bar, [size(ref%b_vv_bar)]))
      d(7) = rel_diff(reshape(dev%l1_source, [size(dev%l1_source)]), reshape(ref%l1_source, [size(ref%l1_source)]))
      d(8) = rel_diff(reshape(dev%l2_source, [size(dev%l2_source)]), reshape(ref%l2_source, [size(ref%l2_source)]))
      d(9) = rel_diff(reshape(dev%g3_ov, [size(dev%g3_ov)]), reshape(ref%g3_ov, [size(ref%g3_ov)]))
      d(10) = rel_diff(reshape(dev%gamma_oo, [size(dev%gamma_oo)]), reshape(ref%gamma_oo, [size(ref%gamma_oo)]))
      d(11) = rel_diff(reshape(dev%gamma_vv, [size(dev%gamma_vv)]), reshape(ref%gamma_vv, [size(ref%gamma_vv)]))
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

   function against_pyscf(name, expect_oo, expect_vv, all_direct, tol) result(msg)
      !! The device response of a pyscf problem against pyscf's outputs, in full (the pairs below the threshold, or every
      !! pair with `all_direct`, take their elements from the numerator form); empty when every difference is within `tol`
      !! (TOL_PYSCF by default) and the pairs below the threshold are the expected number
      character(len=*), intent(in) :: name
      integer, intent(in) :: expect_oo, expect_vv
      logical, intent(in), optional :: all_direct
      real(dp), intent(in), optional :: tol
      character(len=:), allocatable :: msg

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(pyscf_expected_t) :: ex
      type(trc_rccsd_triples_response_t) :: dev
      type(trc_rccsd_triples_reverse_options_t) :: opts
      real(dp) :: d(8), limit

      limit = TOL_PYSCF
      if (present(tol)) limit = tol
      if (present(all_direct)) opts%all_direct = all_direct
      call read_problem(name, ints, amps, ex)
      call to_device(ints, amps)
      call device_run(ints, amps, dev, opts)
      d(1) = abs(dev%e_t - ex%e_t)
      d(2) = maxval(abs(dev%l1_source - ex%l1))
      d(3) = maxval(abs(dev%l2_source - ex%l2))
      d(4) = maxval(abs(dev%gamma_oo - ex%gamma_oo))
      d(5) = maxval(abs(dev%gamma_vv - ex%gamma_vv))
      d(6) = maxval(abs(dev%g3_oo - ex%g3_oo))
      d(7) = maxval(abs(dev%g3_ov - ex%g3_ov))
      d(8) = maxval(abs(dev%g3_vv - ex%g3_vv))
      msg = ""
      if (maxval(d) >= limit) then
         msg = name//": differences from pyscf: E(T) "//to_string(d(1), "es9.2")//" l1 "//to_string(d(2), "es9.2")//" l2 "// &
               to_string(d(3), "es9.2")//" gamma_oo "//to_string(d(4), "es9.2")//" gamma_vv "//to_string(d(5), "es9.2")// &
               " g3_oo "//to_string(d(6), "es9.2")//" g3_ov "//to_string(d(7), "es9.2")//" g3_vv "//to_string(d(8), "es9.2")
      end if
      if (dev%n_direct_oo /= expect_oo .or. dev%n_direct_vv /= expect_vv) then
         msg = msg//" "//name//": pairs below the threshold: oo "//to_string(dev%n_direct_oo)//" vv "// &
               to_string(dev%n_direct_vv)//" (expected "//to_string(expect_oo)//" and "//to_string(expect_vv)//")"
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
      !! Three degenerate occupied and three degenerate virtual pairs (gaps of round-off size): their elements are the
      !! numerator form's, compared with pyscf in full, within 1e-13 (the masked comparison it replaces gave 5.3e-15)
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

   subroutine methane_split(error)
      !! Methane with the hydrogens moved by 1e-5 Angstrom: occupied gaps 7.9e-7, 3.4e-6 (and 4.2e-6 between the outer
      !! two), virtual gaps 7.4e-6, 3.0e-6 and 1.04e-5 between the outer two. At the default threshold of 1e-5 that is
      !! three occupied and two virtual pairs from the numerator form, the third virtual pair from the invariance form,
      !! whose division by a gap of 1e-5 gives gamma_vv a difference of 1.4e-12 (the other fields 3e-15 or less), hence
      !! the tolerance of 1e-11 here; with every pair forced (`forced_direct`) the difference is below 1e-13
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: msg

      msg = against_pyscf(trim(REF_NAME(4)), 3, 2, tol=1.0e-11_dp)
      call check(error, len(msg) == 0, msg)
   end subroutine methane_split

   subroutine forced_direct(error)
      !! Every pair of the three pyscf problems and the split methane from the numerator form (`all_direct`) against
      !! pyscf in full (the counts are of the pairs below the threshold), and on random problems against the host
      !! reference with the same option and against the invariance form: the device's own default run, from which
      !! `direct_vs_invariance` is also compared. Within TOL_HOST
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NO_OF(4) = [2, 3, 4, 5], NV_OF(4) = [4, 5, 6, 7]
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: dev, inv, ref
      type(trc_rccsd_triples_reverse_options_t) :: opts
      type(trc_rccsd_triples_response_options_t) :: hopts
      character(len=:), allocatable :: msg
      integer(int64) :: seed
      real(dp) :: worst(NFIELD), d(NFIELD), against_invariance, host_against_invariance
      integer :: n

      msg = ""
      msg = msg//against_pyscf(trim(REF_NAME(1)), 0, 0, .true.)
      msg = msg//against_pyscf(trim(REF_NAME(2)), 3, 3, .true.)
      msg = msg//against_pyscf(trim(REF_NAME(3)), 0, 0, .true.)
      msg = msg//against_pyscf(trim(REF_NAME(4)), 3, 2, .true.)
      opts%all_direct = .true.
      hopts%all_direct = .true.
      worst = 0.0_dp
      against_invariance = 0.0_dp
      host_against_invariance = 0.0_dp
      do n = 1, 4
         seed = 777_int64 + n
         call random_problem(NO_OF(n), NV_OF(n), 9, seed, ints, amps)
         call host_reference(ints, amps, ref, hopts)
         call to_device(ints, amps)
         call device_run(ints, amps, dev, opts)
         call device_run(ints, amps, inv)
         d = compare(dev, ref)
         worst = max(worst, d)
         ! the numerator form against the invariance form, the elements themselves
         against_invariance = max(against_invariance, maxval(abs(dev%gamma_oo - inv%gamma_oo)), &
                                  maxval(abs(dev%gamma_vv - inv%gamma_vv)))
         host_against_invariance = max(host_against_invariance, ref%direct_vs_invariance, dev%direct_vs_invariance)
         call ints%release()
         call amps%release()
      end do
      call check(error, len(msg) == 0 .and. maxval(worst) < TOL_HOST .and. against_invariance < 1.0e-11_dp .and. &
                 host_against_invariance < 1.0e-11_dp, msg//" random, forced numerator form against the host reference: "// &
                 worst_message(worst, "worst over no 2..5")//"; against the invariance form "// &
                 to_string(against_invariance, "es9.2")//", reported "//to_string(host_against_invariance, "es9.2"))
   end subroutine forced_direct

   subroutine split_energies(ints)
      !! Orbital energies with exactly and nearly degenerate pairs (no = 6, nv = 6): occupied (2,1) 2e-7 apart, (5,4)
      !! equal, (6,5) 8e-6 and so (6,4) 8e-6: four pairs among the orbitals 1, 2, 4, 5, 6 (not 3); virtual (3,2) 5e-6
      !! apart and (5,4) equal
      type(trc_rccsd_ints_t), intent(inout) :: ints

      ints%eps_o(2) = ints%eps_o(1) + 2.0e-7_dp
      ints%eps_o(5) = ints%eps_o(4)
      ints%eps_o(6) = ints%eps_o(5) + 8.0e-6_dp
      ints%eps_v(3) = ints%eps_v(2) + 5.0e-6_dp
      ints%eps_v(5) = ints%eps_v(4)
   end subroutine split_energies

   subroutine degenerate_random(error)
      !! no = 6, nv = 6 with the orbital energies of `split_energies`: the default threshold (four occupied and two
      !! virtual pairs counted), a threshold of 0.3 (many pairs, the nearest orbitals) equal the host
      !! reference with the same option, counts included, within TOL_HOST; the smallest accepted threshold counts only
      !! the exactly equal pair of each kind
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: dev, ref
      type(trc_rccsd_triples_reverse_options_t) :: opts
      type(trc_rccsd_triples_response_options_t) :: hopts
      integer(int64) :: seed
      integer, parameter :: NCASE = 3
      real(dp), parameter :: THRESHOLD(NCASE) = [1.0e-5_dp, 0.3_dp, RCCSD_TRIPLES_RESPONSE_MIN_GAP]
      real(dp) :: worst(NFIELD)
      integer :: n, counted_oo, counted_vv
      logical :: counts_ok

      seed = 31415_int64
      call random_problem(6, 6, 9, seed, ints, amps)
      call split_energies(ints)
      worst = 0.0_dp
      counts_ok = .true.
      counted_oo = 0
      counted_vv = 0
      call to_device(ints, amps)
      do n = 1, NCASE
         hopts%direct_threshold = THRESHOLD(n)
         opts%direct_threshold = THRESHOLD(n)
         call host_reference(ints, amps, ref, hopts)
         call device_run(ints, amps, dev, opts)
         ! at the smallest threshold the pair 2e-7 apart is divided by its gap, which amplifies round-off differently on
         ! the host and the device, so only the counts are checked for it
         if (n < 3) worst = max(worst, compare(dev, ref))
         if (n == 1) then
            counted_oo = dev%n_direct_oo
            counted_vv = dev%n_direct_vv
            counts_ok = counts_ok .and. dev%n_direct_oo == 4 .and. dev%n_direct_vv == 2
         end if
         if (n == 3) counts_ok = counts_ok .and. dev%n_direct_oo == 1 .and. dev%n_direct_vv == 1
      end do
      call ints%release()
      call amps%release()
      call check(error, maxval(worst) < TOL_HOST .and. counts_ok, worst_message(worst, "thresholds 1e-5, 0.3, 1e-8")// &
                 "; at the default: occupied "//to_string(counted_oo)//" (expected 4), virtual "//to_string(counted_vv)// &
                 " (expected 2)")
   end subroutine degenerate_random

   subroutine direct_independence(error)
      !! The problem of `split_energies` with every pair taken from the numerator form (`all_direct`) and with the default
      !! threshold: tiles of 1, 2, 3, 4 and 100 triples, slice caches of 4 to 12 (= 2 no) slots, orbitals in groups of
      !! 1, 2, 3, 5 and by budgets that give 2 and all of them, against the host reference. Fewer than 2 no slots rebuild
      !! slices in the occupied pass; a group below the orbitals involved runs pairs of groups. Within TOL_HOST
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NCASE = 8
      integer(int64), parameter :: TILE(NCASE) = [1_int64, 2_int64, 3_int64, 4_int64, 100_int64, 1_int64, 2_int64, 3_int64]
      integer, parameter :: SLOTS(NCASE) = [4, 5, 8, 6, 12, 12, 7, 9]
      integer, parameter :: GROUP_OF(NCASE) = [1, 2, 3, 5, 0, 1, 0, 0]
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: dev, ref_default, ref_all
      type(trc_rccsd_triples_reverse_options_t) :: opts
      type(trc_rccsd_triples_response_options_t) :: hopts
      integer(int64) :: seed, slice, per_orbital
      integer :: n, v, no, nv, nslot, group
      real(dp) :: worst(NFIELD)
      logical :: groups_ok, slots_ok

      no = 6
      nv = 6
      seed = 27182_int64
      call random_problem(no, nv, 9, seed, ints, amps)
      call split_energies(ints)
      call host_reference(ints, amps, ref_default)
      hopts%all_direct = .true.
      call host_reference(ints, amps, ref_all, hopts)
      call to_device(ints, amps)
      slice = 16_int64*nv*nv*(nv + no)
      per_orbital = 16_int64*nv*nv*nv
      worst = 0.0_dp
      groups_ok = .true.
      slots_ok = .true.
      do v = 1, 2
         opts%all_direct = v == 2
         do n = 1, NCASE
            opts%tile_triples = TILE(n)
            opts%slice_bytes = SLOTS(n)*slice
            opts%direct_group = GROUP_OF(n)
            call device_run(ints, amps, dev, opts, rs_nslot=nslot, rs_group=group)
            if (v == 1) then
               worst = max(worst, compare(dev, ref_default))
            else
               worst = max(worst, compare(dev, ref_all))
            end if
            slots_ok = slots_ok .and. nslot == SLOTS(n)
            if (GROUP_OF(n) > 0) groups_ok = groups_ok .and. group == min(GROUP_OF(n), merge(no, 5, v == 2))
         end do
      end do
      ! budgets: two orbitals' cubes in each of two sets, then every orbital in one set
      opts%tile_triples = 2
      opts%slice_bytes = 12*slice
      opts%direct_group = 0
      opts%all_direct = .false.
      opts%direct_budget_bytes = 4_int64*per_orbital
      call device_run(ints, amps, dev, opts, rs_group=group)
      worst = max(worst, compare(dev, ref_default))
      groups_ok = groups_ok .and. group == 2
      opts%direct_budget_bytes = 5_int64*per_orbital
      call device_run(ints, amps, dev, opts, rs_group=group)
      worst = max(worst, compare(dev, ref_default))
      groups_ok = groups_ok .and. group == 5
      call ints%release()
      call amps%release()
      call check(error, maxval(worst) < TOL_HOST .and. groups_ok .and. slots_ok, worst_message(worst, &
                 "tile, slots, groups (default threshold and all pairs)")//"; planned groups as asked: "// &
                 merge("yes", "no ", groups_ok)//", planned slots as asked: "//merge("yes", "no ", slots_ok))
   end subroutine direct_independence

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

   subroutine memory_direct(error)
      !! The arrays of the direct pairs (pair lists, partial sums, the cube sets, the Gram matrix) are part of the plan:
      !! with every pair forced and the orbitals in groups of one (two sets), a cap one byte below the least plan with them
      !! is refused by name, the result is empty and nothing is mapped; at that plan the run equals the host reference.
      !! Budgets that do not hold the cubes of one orbital (one set; two sets when the orbitals are cut) are refused by name
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: dev, ref
      type(trc_rccsd_triples_response_options_t) :: hopts
      type(trc_rccsd_triples_reverse_options_t) :: opts
      type(trc_rccsd_triples_reverse_scratch_t) :: rs
      type(trc_rccsd_triples_reverse_direct_plan_t) :: plan
      type(error_t) :: status
      integer(int64) :: seed, need, base, free0, free1, per_orbital
      integer :: no, nv, naux
      logical :: refused, named, clean, nothing_mapped, ran, counted, budget_one, budget_two, budget_ok
      real(dp) :: d(NFIELD)

      no = 5
      nv = 6
      naux = 8
      seed = 1414_int64
      call random_problem(no, nv, naux, seed, ints, amps)
      hopts%all_direct = .true.
      call host_reference(ints, amps, ref, hopts)
      call to_device(ints, amps)
      opts%all_direct = .true.
      opts%tile_triples = 1
      opts%slice_bytes = 1
      opts%direct_group = 1
      plan = rccsd_triples_reverse_direct_plan(no, nv, 1_int64, ints%eps_o, ints%eps_v, opts)
      base = rccsd_triples_reverse_min_bytes(no, nv, naux)
      need = rccsd_triples_reverse_min_bytes(no, nv, naux, plan%bytes)
      counted = plan%npair_vv == nv*(nv - 1)/2 .and. plan%npair_oo == no*(no - 1)/2 .and. plan%norb == no .and. &
                plan%nsets == 2 .and. plan%group == 1 .and. plan%bytes > 0 .and. need == base + plan%bytes
      free0 = device_memory_free_bytes()
      call device_memory_set_cap(need - 1)
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      refused = status%has_error()
      named = index(status%get_message(), "device memory") > 0 .and. index(status%get_message(), "direct pairs") > 0
      clean = .not. allocated(dev%t1bar) .and. .not. allocated(dev%b_vv_bar)
      call rs%init(ints, opts)
      nothing_mapped = rs%status%has_error() .and. .not. allocated(rs%abar) .and. .not. allocated(rs%xo) .and. &
                       .not. allocated(rs%vpair) .and. .not. allocated(rs%gram) .and. rs%stamp == 0
      call device_memory_set_cap(0_int64)
      free1 = device_memory_free_bytes()
      if (free0 > 0) nothing_mapped = nothing_mapped .and. abs(free0 - free1) < 64_int64*1024*1024
      call device_memory_set_cap(need)
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      call device_memory_set_cap(0_int64)
      ran = .not. status%has_error()
      d = 1.0_dp
      if (ran) d = compare(dev, ref)
      ! budgets of the cubes: below one orbital's two sets, below the orbitals in one set when no group is asked for
      per_orbital = 16_int64*nv*nv*nv
      opts%direct_group = 0
      opts%direct_budget_bytes = per_orbital
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      budget_one = status%has_error() .and. index(status%get_message(), "cubes of one orbital") > 0 .and. &
                   .not. allocated(dev%t2bar)
      opts%direct_budget_bytes = 2_int64*per_orbital - 1
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      budget_two = status%has_error() .and. index(status%get_message(), "cubes of one orbital") > 0
      opts%direct_budget_bytes = 2_int64*per_orbital
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      budget_ok = .not. status%has_error()
      call ints%release()
      call amps%release()
      call check(error, counted .and. refused .and. named .and. clean .and. nothing_mapped .and. ran .and. &
                 maxval(d) < TOL_HOST .and. budget_one .and. budget_two .and. budget_ok, "plan counted "// &
                 merge("yes", "no ", counted)//"; cap one byte below "//to_string(need)//" bytes: refused "// &
                 merge("yes", "no ", refused)//", by name "//merge("yes", "no ", named)//", result empty "// &
                 merge("yes", "no ", clean)//", nothing mapped "//merge("yes", "no ", nothing_mapped)//"; at the least "// &
                 "plan: ran "//merge("yes", "no ", ran)//", difference "//to_string(maxval(d), "es9.2")// &
                 "; budgets: below one orbital refused "//merge("yes", "no ", budget_one)//", below two "// &
                 merge("yes", "no ", budget_two)//", two orbitals' cubes accepted "//merge("yes", "no ", budget_ok))
   end subroutine memory_direct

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

   subroutine int32_guard_direct(error)
      !! The dot-product length of the occupied direct pass, nv^3, is the contraction of its Gram GEMM: counted from the
      !! sizes only (no array of that size is made), nv = 1291 (2.15e9) is refused by name and nv = 1290 (2.1467e9) is
      !! not; with no occupied pair near, the length does not matter. The bytes of the plan are 64-bit
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_triples_reverse_options_t) :: opts
      type(trc_rccsd_triples_reverse_direct_plan_t) :: refused, accepted, unused
      real(dp), allocatable :: eps_o(:), eps_v(:), eps_v2(:)
      integer :: a

      opts%direct_budget_bytes = 2_int64**60
      allocate (eps_o(3), eps_v(1291), eps_v2(1290))
      eps_o = [-2.0_dp, -2.0_dp + 1.0e-7_dp, -1.0_dp]
      do a = 1, 1291
         eps_v(a) = 0.5_dp + 1.0e-3_dp*real(a, dp)
      end do
      eps_v2 = eps_v(1:1290)
      refused = rccsd_triples_reverse_direct_plan(3, 1291, 1_int64, eps_o, eps_v, opts)
      accepted = rccsd_triples_reverse_direct_plan(3, 1290, 1_int64, eps_o, eps_v2, opts)
      ! the same sizes with no occupied pair below the threshold: nothing to refuse
      unused = rccsd_triples_reverse_direct_plan(3, 1291, 1_int64, [-3.0_dp, -2.0_dp, -1.0_dp], eps_v, opts)
      call check(error, index(refused%why, "nv^3") > 0 .and. index(refused%why, "2^31") > 0 .and. len(accepted%why) == 0 .and. &
                 accepted%bytes > 2_int64**33 .and. len(unused%why) == 0 .and. unused%norb == 0, &
                 "nv 1291: '"//refused%why//"'; nv 1290 accepted with "//to_string(accepted%bytes)//" bytes")
   end subroutine int32_guard_direct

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
      logical :: ok(9)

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
      opts%direct_group = -1
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      ok(7) = status%has_error()
      opts%direct_group = 0
      opts%direct_budget_bytes = -1
      call rccsd_triples_reverse_run(ints, amps, dev, status, opts)
      ok(8) = status%has_error()
      opts%direct_budget_bytes = 0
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
      ok(9) = status%has_error() .and. index(status%get_message(), "direct_threshold") > 0
      call ints%release()
      call amps%release()
      call wrong%release()
      call check(error, all(ok), "refused: empty integrals, amplitudes of another size, a negative and a zero threshold, "// &
                 "a negative tile, a negative group or direct budget, a scratch against other sizes, a non-finite "// &
                 "factor (with an empty result)")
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
