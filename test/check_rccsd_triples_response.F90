module rccsd_response_problems
   !!
   !! The inputs of the (T) response checks: random problems with the symmetries of real integrals, whose blocks are
   !! made from the three-index factors (so the energy and its derivative with respect to the factors are those of one
   !! function), and the pyscf problems of test/pyscf_refs/ccsd_t_response_*.ref with the outputs pyscf gives.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector, ref_read_matrix
   implicit none
   private
   public :: random_problem, rebuild_blocks, lcg, read_problem, pyscf_expected_t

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
      !! order with no degeneracy, amplitudes small enough that (T) is a perturbation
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

end module rccsd_response_problems

module check_rccsd_triples_response_suite
   !!
   !! The host reference of the (T) response (src/post_hf/ccsd/trc_rccsd_triples_response.F90). No SCF: the problems are
   !! random ones with the symmetries of real integrals, and pyscf's DF-CCSD(T) amplitudes and fitted factors read from
   !! test/pyscf_refs/ccsd_t_response_*.ref (generate.py's gen_ccsd_t_response).
   !!
   !!   1 E(T) of the response against terco's own `rccsd_triples_reference` (which builds (ia|bc) from the factors)
   !!   2 central finite differences of that same terco E(T): the directional derivative of t1bar, t2bar, b_oo_bar,
   !!     b_ov_bar and b_vv_bar, and the diagonal of the density against the derivative with respect to the orbital
   !!     energies
   !!   3 the off-diagonal density from the numerator form for every pair equals the invariance form (random problem)
   !!   4 pyscf: E(T), the Lambda sources, the full gamma_oo and gamma_vv and the g3 increments of three molecules
   !!   5 methane (degenerate occupied and virtual pairs): the default run takes those pairs from the numerator form
   !!     and the others from the invariance form; forcing every pair to the numerator form gives the same density
   !!   6 refusals
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_error, only: error_t
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_triples, only: rccsd_triples_reference
   use trc_rccsd_triples_response, only: trc_rccsd_triples_response_t, trc_rccsd_triples_response_options_t, &
                                         rccsd_triples_response_run
   use rccsd_response_problems, only: random_problem, rebuild_blocks, lcg, read_problem, pyscf_expected_t
   implicit none
   private
   public :: collect_check_rccsd_triples_response

   integer, parameter :: NREF = 3
   character(len=32), parameter :: REF_NAME(NREF) = [character(len=32) :: "ccsd_t_response_water_sto3g.ref", &
                                                      "ccsd_t_response_ch4_sto3g.ref", "ccsd_t_response_water_631g.ref"]
   real(dp), parameter :: TOL_ENERGY = 1.0e-13_dp
   !! relative: the response's E(T) against `rccsd_triples_reference` on the same random problem (the same sum in another
   !! order, |E| about 0.1) [4e-16]
   real(dp), parameter :: FD_STEP = 1.0e-5_dp
   real(dp), parameter :: TOL_FD = 1.0e-9_dp
   !! relative error of a directional derivative against the central difference of terco's energy; the difference has a
   !! truncation error of h^2 E''' /6 and a rounding error of 1e-16 |E| / h, both about 1e-11 here [largest 8e-11, the eps_o direction]
   real(dp), parameter :: TOL_DIRECT = 1.0e-13_dp
   !! the numerator form against the invariance form, absolute, on elements of 1e-3 to 1e-1 [1.3e-16 random, 6.6e-17 methane]
   real(dp), parameter :: TOL_PYSCF = 1.0e-13_dp
   !! the response against pyscf, absolute, on arrays whose largest element is 1e-4 to 1e-3 (the inputs are pyscf's own
   !! amplitudes and factors, so the difference is the arithmetic only) [largest 8.9e-15]

contains

   subroutine collect_check_rccsd_triples_response(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("E(T) equals terco's reference E(T)", energy_matches), &
                  new_unittest("finite differences of terco's E(T): adjoints and the diagonal density", finite_differences), &
                  new_unittest("numerator form equals invariance form on a random problem", direct_vs_invariance), &
                  new_unittest("water STO-3G against pyscf", water_sto3g), &
                  new_unittest("methane STO-3G against pyscf", methane_sto3g), &
                  new_unittest("water 6-31G against pyscf", water_631g), &
                  new_unittest("methane: forced numerator form equals the default", methane_forced_direct), &
                  new_unittest("refusals", refusals) &
                  ]
   end subroutine collect_check_rccsd_triples_response

   function terco_e_t(ints, amps) result(e)
      !! terco's own (T) energy of the blocks held by `ints`
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      real(dp) :: e

      type(error_t) :: status

      call rccsd_triples_reference(ints, amps, e, status)
      if (status%has_error()) error stop "check_rccsd_triples_response: "//status%get_message()
   end function terco_e_t

   subroutine run_response(ints, amps, resp, opts)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(out) :: resp
      type(trc_rccsd_triples_response_options_t), intent(in), optional :: opts

      type(error_t) :: status

      call rccsd_triples_response_run(ints, amps, resp, status, opts)
      if (status%has_error()) error stop "check_rccsd_triples_response: "//status%get_message()
   end subroutine run_response

   subroutine energy_matches(error)
      !! no = 2, 3, 4, 5 (a pair of equal orbitals only, distinct triples, many) and nv above and below no
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NO_OF(4) = [2, 3, 4, 5], NV_OF(4) = [3, 6, 4, 7]
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: resp
      integer(int64) :: seed
      real(dp) :: e_ref, worst
      integer :: n

      worst = 0.0_dp
      do n = 1, 4
         seed = 4242_int64 + n
         call random_problem(NO_OF(n), NV_OF(n), 9, seed, ints, amps)
         e_ref = terco_e_t(ints, amps)
         call run_response(ints, amps, resp)
         worst = max(worst, abs(resp%e_t - e_ref)/abs(e_ref))
         call amps%release()
      end do
      call check(error, worst < TOL_ENERGY, "largest relative difference "//to_string(worst, "es9.2")//" (E(T) is of order 0.1)")
   end subroutine energy_matches

   subroutine finite_differences(error)
      !! Every adjoint against the central difference of terco's E(T) along a random direction. The directions keep the
      !! symmetries the adjoints are defined on: t2(i,j,a,b) = t2(j,i,b,a), b_oo and b_vv symmetric in the pair
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: resp
      integer(int64) :: seed
      real(dp) :: rel(7), analytic(7), fd(7), scale
      integer :: no, nv, naux, which

      no = 4
      nv = 5
      naux = 9
      seed = 777_int64
      call random_problem(no, nv, naux, seed, ints, amps)
      call run_response(ints, amps, resp)
      do which = 1, 7
         call one_direction(which, ints, amps, resp, seed, analytic(which), fd(which))
         scale = max(abs(fd(which)), 1.0e-300_dp)
         rel(which) = abs(analytic(which) - fd(which))/scale
      end do
      call amps%release()
      call check(error, maxval(rel) < TOL_FD, "directional derivatives, relative error: t1 "//to_string(rel(1), "es9.2")// &
                 " t2 "//to_string(rel(2), "es9.2")//" b_oo "//to_string(rel(3), "es9.2")//" b_ov "// &
                 to_string(rel(4), "es9.2")//" b_vv "//to_string(rel(5), "es9.2")//" eps_o "//to_string(rel(6), "es9.2")// &
                 " eps_v "//to_string(rel(7), "es9.2"))
   end subroutine finite_differences

   subroutine one_direction(which, ints, amps, resp, seed, analytic, fd)
      !! d/dh E(T)(x + h dx) of terco's energy at h = 0, by central differences, against <dx, adjoint>; dx is random
      !! with the symmetry of `which` (1 t1, 2 t2, 3 b_oo, 4 b_ov, 5 b_vv, 6 eps_o, 7 eps_v)
      integer, intent(in) :: which
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(in) :: resp
      integer(int64), intent(inout) :: seed
      real(dp), intent(out) :: analytic, fd

      type(trc_rccsd_ints_t) :: ip, im
      type(trc_rccsd_amps_t) :: ap, am
      real(dp), allocatable :: dx1(:), dx2(:, :), dx4(:, :, :, :)
      real(dp) :: ep, em
      integer :: no, nv, i, a

      no = ints%no
      nv = ints%nv
      ip = ints
      im = ints
      call ap%init(no, nv)
      call am%init(no, nv)
      ap%t1 = amps%t1
      ap%t2 = amps%t2
      am%t1 = amps%t1
      am%t2 = amps%t2
      analytic = 0.0_dp
      select case (which)
      case (1)
         allocate (dx2(no, nv))
         call fill_random(dx2, seed)
         ap%t1 = ap%t1 + FD_STEP*dx2
         am%t1 = am%t1 - FD_STEP*dx2
         analytic = sum(dx2*resp%t1bar)
      case (2)
         allocate (dx4(no, no, nv, nv))
         call fill_random_4(dx4, seed)
         dx4 = dx4 + reshape(dx4, [no, no, nv, nv], order=[2, 1, 4, 3])
         ap%t2 = ap%t2 + FD_STEP*dx4
         am%t2 = am%t2 - FD_STEP*dx4
         analytic = sum(dx4*resp%t2bar)
      case (3)
         allocate (dx2(no*no, ints%naux))
         call fill_random(dx2, seed)
         dx2 = dx2 + pair_swapped(dx2, no)
         ip%b_oo = ip%b_oo + FD_STEP*dx2
         im%b_oo = im%b_oo - FD_STEP*dx2
         analytic = sum(dx2*resp%b_oo_bar)
      case (4)
         allocate (dx2(no*nv, ints%naux))
         call fill_random(dx2, seed)
         ip%b_ov = ip%b_ov + FD_STEP*dx2
         im%b_ov = im%b_ov - FD_STEP*dx2
         analytic = sum(dx2*resp%b_ov_bar)
      case (5)
         allocate (dx2(nv*nv, ints%naux))
         call fill_random(dx2, seed)
         dx2 = dx2 + pair_swapped(dx2, nv)
         ip%b_vv = ip%b_vv + FD_STEP*dx2
         im%b_vv = im%b_vv - FD_STEP*dx2
         analytic = sum(dx2*resp%b_vv_bar)
      case (6)
         allocate (dx1(no))
         call fill_random_1(dx1, seed)
         ip%eps_o = ip%eps_o + FD_STEP*dx1
         im%eps_o = im%eps_o - FD_STEP*dx1
         do i = 1, no
            analytic = analytic + dx1(i)*resp%gamma_oo(i, i)
         end do
      case default
         allocate (dx1(nv))
         call fill_random_1(dx1, seed)
         ip%eps_v = ip%eps_v + FD_STEP*dx1
         im%eps_v = im%eps_v - FD_STEP*dx1
         do a = 1, nv
            analytic = analytic + dx1(a)*resp%gamma_vv(a, a)
         end do
      end select
      call rebuild_blocks(ip)
      call rebuild_blocks(im)
      ep = terco_e_t(ip, ap)
      em = terco_e_t(im, am)
      fd = (ep - em)/(2.0_dp*FD_STEP)
      call ap%release()
      call am%release()
   end subroutine one_direction

   function pair_swapped(x, n) result(y)
      !! y(i + n (j-1), p) = x(j + n (i-1), p)
      real(dp), intent(in) :: x(:, :)
      integer, intent(in) :: n
      real(dp) :: y(size(x, 1), size(x, 2))

      integer :: i, j

      do j = 1, n
         do i = 1, n
            y(i + n*(j - 1), :) = x(j + n*(i - 1), :)
         end do
      end do
   end function pair_swapped

   subroutine fill_random(x, seed)
      real(dp), intent(out) :: x(:, :)
      integer(int64), intent(inout) :: seed
      integer :: i, j

      do j = 1, size(x, 2)
         do i = 1, size(x, 1)
            x(i, j) = lcg(seed)
         end do
      end do
   end subroutine fill_random

   subroutine fill_random_1(x, seed)
      real(dp), intent(out) :: x(:)
      integer(int64), intent(inout) :: seed
      integer :: i

      do i = 1, size(x)
         x(i) = lcg(seed)
      end do
   end subroutine fill_random_1

   subroutine fill_random_4(x, seed)
      real(dp), intent(out) :: x(:, :, :, :)
      integer(int64), intent(inout) :: seed
      integer :: i, j, a, b

      do b = 1, size(x, 4)
         do a = 1, size(x, 3)
            do j = 1, size(x, 2)
               do i = 1, size(x, 1)
                  x(i, j, a, b) = lcg(seed)
               end do
            end do
         end do
      end do
   end subroutine fill_random_4

   subroutine direct_vs_invariance(error)
      !! Every off-diagonal element from the numerator form, compared inside the run with the invariance form: the two are
      !! the same derivative of E(T) for any amplitudes, so they agree on a random problem
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_triples_response_t) :: resp, resp_default
      type(trc_rccsd_triples_response_options_t) :: opts
      integer(int64) :: seed
      real(dp) :: off, diff

      seed = 31415_int64
      call random_problem(4, 6, 10, seed, ints, amps)
      opts%all_direct = .true.
      call run_response(ints, amps, resp, opts)
      call run_response(ints, amps, resp_default)
      diff = max(maxval(abs(resp%gamma_oo - resp_default%gamma_oo)), maxval(abs(resp%gamma_vv - resp_default%gamma_vv)))
      off = max(maxval(abs(resp%gamma_oo)), maxval(abs(resp%gamma_vv)))
      call amps%release()
      call check(error, resp%direct_vs_invariance < TOL_DIRECT .and. diff < TOL_DIRECT .and. off > 1.0e-5_dp .and. &
                 resp_default%n_direct_oo == 0 .and. resp_default%n_direct_vv == 0, &
                 "numerator form against invariance form "//to_string(resp%direct_vs_invariance, "es9.2")// &
                 ", forced against default density "//to_string(diff, "es9.2")//" (largest element "// &
                 to_string(off, "es9.2")//")")
   end subroutine direct_vs_invariance

   function against_pyscf(name, resp_out) result(msg)
      !! The response of a pyscf problem against pyscf's outputs; the message is empty when every difference is within
      !! TOL_PYSCF
      character(len=*), intent(in) :: name
      type(trc_rccsd_triples_response_t), intent(out), optional :: resp_out
      character(len=:), allocatable :: msg

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(pyscf_expected_t) :: ex
      type(trc_rccsd_triples_response_t) :: resp
      real(dp) :: d(8), e_terco

      call read_problem(name, ints, amps, ex)
      call run_response(ints, amps, resp)
      e_terco = terco_e_t(ints, amps)
      d(1) = abs(resp%e_t - ex%e_t)
      d(2) = maxval(abs(resp%l1_source - ex%l1))
      d(3) = maxval(abs(resp%l2_source - ex%l2))
      d(4) = maxval(abs(resp%gamma_oo - ex%gamma_oo))
      d(5) = maxval(abs(resp%gamma_vv - ex%gamma_vv))
      d(6) = maxval(abs(resp%g3_oo - ex%g3_oo))
      d(7) = maxval(abs(resp%g3_ov - ex%g3_ov))
      d(8) = maxval(abs(resp%g3_vv - ex%g3_vv))
      msg = ""
      if (maxval(d) >= TOL_PYSCF .or. abs(resp%e_t - e_terco) >= TOL_PYSCF) then
         msg = name//": differences from pyscf: E(T) "//to_string(d(1), "es9.2")//" l1 "//to_string(d(2), "es9.2")//" l2 "// &
               to_string(d(3), "es9.2")//" gamma_oo "//to_string(d(4), "es9.2")//" gamma_vv "//to_string(d(5), "es9.2")// &
               " g3_oo "//to_string(d(6), "es9.2")//" g3_ov "//to_string(d(7), "es9.2")//" g3_vv "//to_string(d(8), "es9.2")// &
               "; terco E(T) "//to_string(abs(resp%e_t - e_terco), "es9.2")
      end if
      if (maxval(abs(ex%gamma_oo)) < 1.0e-6_dp .or. maxval(abs(ex%l2)) < 1.0e-6_dp) msg = msg//" (reference is trivial)"
      if (present(resp_out)) resp_out = resp
      call amps%release()
   end function against_pyscf

   subroutine water_sto3g(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: msg

      msg = against_pyscf(trim(REF_NAME(1)))
      call check(error, len(msg) == 0, msg)
   end subroutine water_sto3g

   subroutine methane_sto3g(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: msg

      msg = against_pyscf(trim(REF_NAME(2)))
      call check(error, len(msg) == 0, msg)
   end subroutine methane_sto3g

   subroutine water_631g(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: msg

      msg = against_pyscf(trim(REF_NAME(3)))
      call check(error, len(msg) == 0, msg)
   end subroutine water_631g

   subroutine methane_forced_direct(error)
      !! Methane: three degenerate occupied and three degenerate virtual orbitals. The default run takes exactly those
      !! pairs from the numerator form (the invariance form divides by a zero gap there); forcing every pair to it
      !! changes nothing
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(pyscf_expected_t) :: ex
      type(trc_rccsd_triples_response_t) :: resp, forced
      type(trc_rccsd_triples_response_options_t) :: opts
      real(dp) :: diff

      call read_problem(trim(REF_NAME(2)), ints, amps, ex)
      call run_response(ints, amps, resp)
      opts%all_direct = .true.
      call run_response(ints, amps, forced, opts)
      diff = max(maxval(abs(resp%gamma_oo - forced%gamma_oo)), maxval(abs(resp%gamma_vv - forced%gamma_vv)))
      call amps%release()
      call check(error, diff < TOL_DIRECT .and. resp%n_direct_oo == 3 .and. resp%n_direct_vv == 3 .and. &
                 forced%direct_vs_invariance < TOL_DIRECT .and. forced%n_direct_oo == 3 .and. forced%n_direct_vv == 3, &
                 "forced against default density "//to_string(diff, "es9.2")//", numerator form against invariance form "// &
                 to_string(forced%direct_vs_invariance, "es9.2")//"; degenerate pairs taken directly: oo "// &
                 to_string(resp%n_direct_oo)//" vv "//to_string(resp%n_direct_vv)//" (3 and 3 expected)")
   end subroutine methane_forced_direct

   subroutine refusals(error)
      type(error_type), allocatable, intent(out) :: error

      type(trc_rccsd_ints_t) :: ints, empty
      type(trc_rccsd_amps_t) :: amps, wrong
      type(trc_rccsd_triples_response_t) :: resp
      type(trc_rccsd_triples_response_options_t) :: opts
      type(error_t) :: status
      integer(int64) :: seed
      logical :: ok(9)
      real(dp), allocatable :: eps_v(:)

      seed = 99_int64
      call random_problem(3, 4, 6, seed, ints, amps)
      call rccsd_triples_response_run(empty, amps, resp, status)
      ok(1) = status%has_error()
      call wrong%init(2, 4)
      call rccsd_triples_response_run(ints, wrong, resp, status)
      ok(2) = status%has_error()
      opts%direct_threshold = -1.0_dp
      call rccsd_triples_response_run(ints, amps, resp, status, opts)
      ok(3) = status%has_error()
      opts%direct_threshold = 0.0_dp
      call rccsd_triples_response_run(ints, amps, resp, status, opts)
      ok(4) = status%has_error() .and. index(status%get_message(), "direct_threshold") > 0
      eps_v = ints%eps_v
      ints%eps_v = eps_v(1:3)
      call rccsd_triples_response_run(ints, amps, resp, status)
      ok(5) = status%has_error() .and. index(status%get_message(), "shapes") > 0
      ! a virtual orbital at the energy of an occupied one: l1_source divides by zero, and nothing is handed back
      ints%eps_v = eps_v
      ints%eps_v(1) = ints%eps_o(1)
      call rccsd_triples_response_run(ints, amps, resp, status)
      ok(6) = status%has_error() .and. index(status%get_message(), "zero denominator") > 0
      ok(7) = .not. allocated(resp%gamma_oo) .and. .not. allocated(resp%l2_source)
      ints%eps_v = eps_v
      amps%t1(1, 1) = ieee_value(1.0_dp, ieee_quiet_nan)
      call rccsd_triples_response_run(ints, amps, resp, status)
      ok(8) = status%has_error() .and. .not. allocated(resp%t1bar)
      call amps%release()
      ! one occupied orbital: no triples, E(T) = 0, and the NaN is still refused
      call random_problem(1, 3, 4, seed, ints, amps)
      amps%t1(1, 1) = ieee_value(1.0_dp, ieee_quiet_nan)
      call rccsd_triples_response_run(ints, amps, resp, status)
      ok(9) = status%has_error()
      call amps%release()
      call wrong%release()
      call check(error, all(ok), "refused: empty integrals, amplitudes of another size, a negative and a zero threshold, "// &
                 "orbital energies of another size, a zero denominator and non-finite amplitudes, each with an empty result")
   end subroutine refusals

end module check_rccsd_triples_response_suite

program check_rccsd_triples_response
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_triples_response_suite, only: collect_check_rccsd_triples_response
   implicit none

   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_triples_response, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_triples_response
