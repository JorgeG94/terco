program time_rccsd_triples_reverse
   !! Wall time of the (T) response (rccsd_triples_reverse_run) against the (T) energy of the same plan
   !! (rccsd_triples_ijk_run) on a random problem of the given size, and the GEMM rates of the reverse products.
   !! Not a ctest: it asserts nothing and is built as `time_rccsd_triples_reverse`.
   !!
   !!   time_rccsd_triples_reverse <no> <nv> <naux> [tile_triples=0] [slice_gib=0] [reps=1]
   !!
   !! The factors are random with the symmetries of real integrals and the amplitudes small, so the sizes of every array
   !! and the work are those of a real (T) with that no, nv and naux; the numbers are not chemistry. The default tile and
   !! the slice cache (0: sized from the free device memory) are the energy's own sizing. Both passes log their own summary
   !! (verbose), the response with its Abar and Bbar GEMM rates next to the forward ones; the last line is the ratio.
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use pic_blas_interfaces, only: pic_gemm
   use trc_error, only: error_t
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_dev_options_t
   use trc_rccsd_triples_ijk, only: rccsd_triples_ijk_run
   use trc_rccsd_triples_response, only: trc_rccsd_triples_response_t
   use trc_rccsd_triples_reverse, only: trc_rccsd_triples_reverse_options_t, rccsd_triples_reverse_run
   implicit none

   type(trc_rccsd_ints_t) :: ints
   type(trc_rccsd_amps_t) :: amps
   type(trc_rccsd_triples_response_t) :: resp
   type(trc_rccsd_triples_dev_options_t) :: fopts
   type(trc_rccsd_triples_reverse_options_t) :: ropts
   type(error_t) :: status
   character(len=64) :: arg
   integer(int64) :: seed
   integer :: no, nv, naux, reps, r
   real(dp) :: e_fwd, t_fwd, t_rev, t_fwd_best, t_rev_best

   if (command_argument_count() < 3) then
      call global_logger%error("usage: time_rccsd_triples_reverse <no> <nv> <naux> [tile_triples=0] [slice_gib=0] [reps=1]")
      error stop 1
   end if
   call get_command_argument(1, arg)
   read (arg, *) no
   call get_command_argument(2, arg)
   read (arg, *) nv
   call get_command_argument(3, arg)
   read (arg, *) naux
   reps = 1
   if (command_argument_count() >= 4) then
      call get_command_argument(4, arg)
      read (arg, *) fopts%tile_triples
      ropts%tile_triples = fopts%tile_triples
   end if
   if (command_argument_count() >= 5) then
      call get_command_argument(5, arg)
      read (arg, *) r
      fopts%slice_bytes = int(r, int64)*1073741824_int64
      ropts%slice_bytes = fopts%slice_bytes
   end if
   if (command_argument_count() >= 6) then
      call get_command_argument(6, arg)
      read (arg, *) reps
   end if
   fopts%verbose = .true.
   ropts%verbose = .true.
   seed = 12345_int64
   call make_problem(no, nv, naux, seed, ints, amps)
   !$acc enter data copyin(ints%b_oo, ints%b_ov, ints%b_vv, ints%ooov, ints%ovov, ints%eps_o, ints%eps_v)
   call amps%push()
   t_fwd_best = huge(1.0_dp)
   t_rev_best = huge(1.0_dp)
   do r = 1, reps
      call rccsd_triples_ijk_run(ints, amps, e_fwd, status, fopts, seconds=t_fwd)
      if (status%has_error()) error stop "energy: "//status%get_message()
      call rccsd_triples_reverse_run(ints, amps, resp, status, ropts, seconds=t_rev)
      if (status%has_error()) error stop "response: "//status%get_message()
      t_fwd_best = min(t_fwd_best, t_fwd)
      t_rev_best = min(t_rev_best, t_rev)
   end do
   call global_logger%info("no "//to_string(no)//" nv "//to_string(nv)//" naux "//to_string(naux)//": E(T) energy pass "// &
                           to_string(e_fwd, "f16.10")//", response pass "//to_string(resp%e_t, "f16.10")//"; best of "// &
                           to_string(reps)//": energy "//to_string(t_fwd_best, "f9.3")//" s, response "// &
                           to_string(t_rev_best, "f9.3")//" s, ratio "//to_string(t_rev_best/t_fwd_best, "f6.2"))
   call ints%release()
   call amps%release()

contains

   function lcg(s) result(x)
      integer(int64), intent(inout) :: s
      real(dp) :: x

      s = mod(s*1103515245_int64 + 12345_int64, 2147483648_int64)
      x = 2.0_dp*real(s, dp)/2147483648.0_dp - 1.0_dp
   end function lcg

   subroutine make_problem(no, nv, naux, seed, ints, amps)
      !! Random factors (b_oo and b_vv symmetric in the pair), t2(i,j,a,b) = t2(j,i,b,a), orbital energies in canonical order
      integer, intent(in) :: no, nv, naux
      integer(int64), intent(inout) :: seed
      type(trc_rccsd_ints_t), intent(out) :: ints
      type(trc_rccsd_amps_t), intent(out) :: amps

      real(dp), allocatable :: g(:, :)
      integer :: i, j, a, b, p

      ints%no = no
      ints%nv = nv
      ints%naux = naux
      ints%stamp = 1
      allocate (ints%b_oo(no*no, naux), ints%b_ov(no*nv, naux), ints%b_vv(nv*nv, naux), ints%eps_o(no), ints%eps_v(nv))
      do p = 1, naux
         do j = 1, no
            do i = 1, j
               ints%b_oo(i + no*(j - 1), p) = 0.05_dp*lcg(seed)
               ints%b_oo(j + no*(i - 1), p) = ints%b_oo(i + no*(j - 1), p)
            end do
         end do
         do b = 1, nv
            do a = 1, b
               ints%b_vv(a + nv*(b - 1), p) = 0.05_dp*lcg(seed)
               ints%b_vv(b + nv*(a - 1), p) = ints%b_vv(a + nv*(b - 1), p)
            end do
         end do
         do i = 1, no*nv
            ints%b_ov(i, p) = 0.05_dp*lcg(seed)
         end do
      end do
      do i = 1, no
         ints%eps_o(i) = -3.0_dp + 2.0_dp*real(i - 1, dp)/real(max(no - 1, 1), dp) + 0.01_dp*lcg(seed)
      end do
      do a = 1, nv
         ints%eps_v(a) = 0.5_dp + 6.0_dp*real(a - 1, dp)/real(max(nv - 1, 1), dp) + 0.01_dp*lcg(seed)
      end do
      allocate (g(no*nv, no*nv))
      call pic_gemm(ints%b_ov, ints%b_ov, g, transb="T")
      ints%ovov = reshape(g, [no, nv, no, nv])
      deallocate (g)
      allocate (g(no*no, no*nv))
      call pic_gemm(ints%b_oo, ints%b_ov, g, transb="T")
      ints%ooov = reshape(g, [no, no, no, nv])
      call amps%init(no, nv)
      do a = 1, nv
         do i = 1, no
            amps%t1(i, a) = 0.01_dp*lcg(seed)
         end do
      end do
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  amps%t2(i, j, a, b) = 0.01_dp*lcg(seed)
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
   end subroutine make_problem

end program time_rccsd_triples_reverse
